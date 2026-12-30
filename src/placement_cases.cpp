// Plan on the residual of older plans. Forward on the residual of older deliveries.
#include "netgraph/core/placement_cases.hpp"

#include <algorithm>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>

#include "netgraph/core/detail/forwarding.hpp"
#include "netgraph/core/detail/graph_access.hpp"
#include "netgraph/core/detail/parallel.hpp"
#include "netgraph/core/detail/program_data.hpp"
#include "netgraph/core/detail/priority_flow.hpp"
#include "netgraph/core/shortest_path_cache.hpp"
#include "netgraph/core/detail/private_hooks.hpp"
#include "netgraph/core/detail/search_detail.hpp"
#include "netgraph/core/detail/tunnel_setup.hpp"
#include "netgraph/core/route_structures.hpp"

namespace netgraph::core {
#if NETGRAPH_CORE_PRIVATE_HOOKS
std::atomic<std::size_t> detail::lsp_solves {0};
std::atomic<std::size_t> detail::earlier_turns {0};
#endif

namespace {

using Units = std::vector<Amount>;
using Readings = std::array<Units, 4>;

struct Shape {
  std::size_t rows{}, scopes{};
  bool ecmp{};
  detail::TunnelDistances distances{};
  bool controlled{};
  const detail::PriorityArcs* arcs{};
};

Shape validate(const Graph& g, const std::vector<CasePriority>& priorities, const std::vector<PlacementCase>& cases,
               std::span<const Amount> order) {
  Shape shape;
  Amount total = 0;
  bool headroom = false;
  if (order.size() != g.edge_capacity_units().size()) throw std::invalid_argument("order needs one rank per edge");
  for (std::size_t k = 0; k < priorities.size(); ++k) {
    const auto& priority = priorities[k];
    if (!priority.controlled.empty()) {
      if (!priority.ecmp.empty() || !priority.sets.empty()) throw std::invalid_argument("mixed controlled priority");
      shape.controlled = true;
      for (auto [a, b] : priority.controlled)
        if (a == b || a < 0 || a >= g.num_nodes() || b < 0 || b >= g.num_nodes())
          throw std::invalid_argument("expected two distinct controlled TE nodes of the graph");
    }
    for (std::size_t j = 0; j < priority.sets.size(); ++j) {
      const auto& set = priority.sets[j];
      const auto invalid = [&](const char* reason) {
        return std::invalid_argument("priority " + std::to_string(k) + " set " + std::to_string(j) + ": " + reason);
      };
      const auto* routing = std::get_if<CentralizedTE>(&set.routing);
      if (!routing || routing->source_allocation == SourceAllocation::Weighted || !routing->tunnel_count ||
          routing->support || routing->source_weights || routing->last_resort || routing->tunnel_count->per_head < 1 ||
          routing->tunnel_count->per_head > detail::kMaxTunnelCount)
        throw invalid("expected CentralizedTE with a tunnel count, without support, weights or marks");
      headroom |= routing->prefer_headroom;
      if (set.sources.size() != 1 || set.destinations.size() != 1 || set.sources.front() == set.destinations.front() ||
          set.sources.front() < 0 || set.sources.front() >= g.num_nodes() || set.destinations.front() < 0 ||
          set.destinations.front() >= g.num_nodes())
        throw invalid("expected two distinct nodes of the graph");
      if (set.eligibility && set.eligibility->graph_uid() != g.uid())
        throw invalid("LSP eligibility belongs to another graph");
    }
    if (!priority.ecmp.empty()) {
      if (!priority.sets.empty()) throw std::invalid_argument("ECMP and LSPs in the same priority");
      shape.ecmp = true;
      for (auto [a, b] : priority.ecmp)
        if (a == b || a < 0 || a >= g.num_nodes() || b < 0 || b >= g.num_nodes())
          throw std::invalid_argument("expected two distinct ECMP nodes of the graph");
    }
    shape.rows += priority.rows.size();
    for (const auto& row : priority.rows) {
      if (!priority.controlled.empty()) {
        if (row.set >= priority.controlled.size()) throw std::invalid_argument("unknown controlled TE pair");
      } else if (!priority.ecmp.empty()) {
        if (row.set >= priority.ecmp.size()) throw std::invalid_argument("unknown ECMP pair");
      } else if (row.set >= priority.sets.size()) throw std::invalid_argument("unknown LSP set");
      if (row.units < 0 || row.units >= kDomainLimit - total)
        throw std::invalid_argument("offers must total less than 2^62 units");
      total += row.units;
      if (row.scope == std::numeric_limits<std::size_t>::max()) throw std::invalid_argument("invalid scope");
      shape.scopes = std::max(shape.scopes, row.scope + 1);
    }
  }
  if (shape.controlled && std::ranges::any_of(priorities, [](const auto& p) { return p.controlled.empty(); }))
    throw std::invalid_argument("controlled TE requires an all-controlled batch");
  if (shape.scopes > shape.rows) throw std::invalid_argument("scope index exceeds row count");
  for (std::size_t i = 0; i < cases.size(); ++i) {
    const auto invalid = [i](const char* reason) {
      return std::invalid_argument("case " + std::to_string(i) + ": " + reason);
    };
    const auto& c = cases[i];
    if (shape.controlled && !c.marked.empty()) throw invalid("controlled TE does not accept marks");
    if (c.control > i || cases[c.control].control != c.control)
      throw invalid("a control must precede its cases and be its own control");
    for (auto v : c.nodes)
      if (v < 0 || v >= g.num_nodes()) throw invalid("invalid failed node");
    for (auto e : c.edges)
      if (e < 0 || e >= g.num_edges()) throw invalid("invalid failed edge");
    for (auto v : c.excused)
      if (std::find(c.nodes.begin(), c.nodes.end(), v) == c.nodes.end())
        throw invalid("invalid excused node");
    for (auto e : c.marked)
      if (e < 0 || e >= g.num_edges()) throw invalid("invalid marked edge");
    std::set<EdgeId> changed;
    for (auto [e, n] : c.capacities) {
      if (!changed.insert(e).second || e < 0 || e >= g.num_edges() || n < 0 || n > g.edge_capacity_units()[e])
        throw invalid("invalid reduced capacity");
      if (headroom && n && n != g.edge_capacity_units()[e])
        throw invalid("partial capacity with headroom requires a new graph");
    }
  }
  return shape;
}

// T2 admits heads on reachability, including zero-capacity edges. Share one reverse
// walk per target and mask. Omitting unreachable heads matters for up_to and marks.
class Roster {
 public:
  Roster(const Graph& g, const Eligibility& down) : graph(g), failed(down) {}
  const Eligibility& mask(const LspSet& s) {
    if (!s.eligibility || !s.eligibility->uid()) return failed;
    const auto id = s.eligibility->uid();
    if (auto it = masks.find(id); it != masks.end()) return it->second;
    return masks.emplace(id, Eligibility::intersect(failed, *s.eligibility)).first->second;
  }
  bool connected(NodeId head, NodeId tail, const Eligibility& allowed) {
    if (!allowed.allows_node(tail) || !allowed.allows_node(head)) return false;
    auto& seen = reaches[{allowed.uid(), tail}];
    if (seen.empty()) {
      seen.resize(graph.num_nodes());
      std::vector<NodeId> stack{tail};
      seen[tail] = 1;
      const auto off = graph.incoming_offsets();
      while (!stack.empty()) {
        const auto v = stack.back();
        stack.pop_back();
        for (auto i = off[v]; i < off[v + 1]; ++i) {
          const auto e = graph.incoming_edges()[i];
          const auto u = graph.edge_sources()[e];
          if (!seen[u] && allowed.allows_edge(e)) {
            seen[u] = 1;
            stack.push_back(u);
          }
        }
      }
    }
    return seen[head] != 0;
  }

 private:
  const Graph& graph;
  const Eligibility& failed;
  std::unordered_map<std::uint64_t, Eligibility> masks;
  std::map<std::pair<std::uint64_t, NodeId>, std::vector<unsigned char>> reaches;
};

struct Assignment {
  Amount offered{};
  std::size_t pair{};
  std::vector<const detail::TunnelSetupResult*> active;
};

// Unit x of the concatenated offers takes active slot x % n. Count positions
// in [first, first+units) without adding n to an amount near the upper bound.
template <class Visit>
void shares(const Assignment& set, Amount first, Amount units, Visit visit) {
  const auto n = static_cast<Amount>(set.active.size());
  for (Amount j = 0; j < n; ++j) {
    const auto before = [=](Amount x) { return x / n + (j < x % n); };
    const auto sent = before(first + units) - before(first);
    if (sent) visit(*set.active[j], sent);
  }
}

struct Solution {
  CaseResult result;
  Readings rows;
  Amount loss{};
};

void deliver(const Graph& g, const Eligibility& down, const CasePriority& p, const std::vector<Assignment>& sets,
             Units& available, std::vector<Units>& loads, Readings& rows, std::size_t start,
             CaseResult* first_case, CaseResult* costs) {
  const auto record = [&](std::size_t row, Cost cost, Amount units) {
    if (!units) return;
    auto& cells = costs->costs;
    const auto id = static_cast<Amount>(row);
    if (!cells.empty() && cells.back()[0] == id && cells.back()[1] == cost)
      cells.back()[2] += units;
    else
      cells.push_back({id, cost, units});
  };
  Units offered(available.size());
  for (const auto& set : sets) {
    shares(set, 0, set.offered, [&](const auto& tunnel, Amount n) {
      for (auto e : tunnel.edges) offered[e] += n;
    });
  }
  // With fixed paths, actual arrivals cannot exceed lossless arrivals.
  // Rows off every overfull edge have no claim at any possible loss point.
  std::vector<unsigned char> full(available.size());
  for (std::size_t e = 0; e < full.size(); ++e) full[e] = offered[e] > available[e];
  std::vector<ForwardingReplay> replays;
  std::vector<std::size_t> crossing;
  std::vector<Cost> route_costs;
  Units first(sets.size());
  for (std::size_t i = 0; i < p.rows.size(); ++i) {
    const auto& r = p.rows[i];
    const auto& set = sets[r.set];
    if (set.active.empty()) {
      rows[1][start + i] = r.units;
      continue;
    }
    bool hit = false;
    shares(set, first[r.set], r.units, [&](const auto& tunnel, Amount) {
      for (auto e : tunnel.edges)
        if (full[e]) hit = true;
    });
    if (hit) {
      const auto& spec = p.sets[r.set];
      const auto head = spec.sources.front();
      std::vector<RouteDefinition> routes;
      shares(set, first[r.set], r.units, [&](const auto& tunnel, Amount n) {
        std::vector<std::vector<EdgeId>> hops;
        for (auto e : tunnel.edges) hops.push_back({e});
        if (costs) route_costs.push_back(tunnel.path_cost);
        routes.push_back({head, std::make_shared<Path>(g, std::move(hops)), n});
        for (auto e : tunnel.edges) offered[e] -= n;
      });
      replays.push_back(
          {ForwardingProgram::from_routes(g, spec.sources, spec.destinations, routes), {{head, r.units}}, {}});
      crossing.push_back(i);
    } else {
      rows[0][start + i] = r.units;
      if (costs || !loads.empty())
        shares(set, first[r.set], r.units, [&](const auto& tunnel, Amount n) {
          if (costs) record(start + i, tunnel.path_cost, n);
          if (!loads.empty())
            for (auto e : tunnel.edges) loads[r.scope][e] += n;
        });
    }
    first[r.set] += r.units;
  }
  if (!crossing.empty()) {
    const auto results = replay_forwarding(g, replays, &down, {}, {}, std::span<const Amount>(available));
    std::size_t offset = 0;
    for (std::size_t k = 0; k < results.size(); ++k) {
      const auto& d = results[k];
      const auto i = crossing[k];
      if (costs) {
        for (const auto& t : d.by_tunnel)
          record(start + i, route_costs.at(offset + t.entry_id), t.delivered);
        offset += d.by_tunnel.size();
      }
      rows[0][start + i] = d.delivered;
      rows[1][start + i] = d.source_drops;
      for (auto [e, n] : d.edge_drops) {
        rows[2][start + i] += n;
        if (first_case) first_case->drops.push_back({static_cast<Amount>(start + i), e, n});
      }
      for (auto [e, n] : d.edge_flows) {
        offered[e] += n;
        if (!loads.empty()) loads[p.rows[i].scope][e] += n;
      }
    }
  }
  for (std::size_t e = 0; e < available.size(); ++e) {
    if (offered[e] > available[e]) throw std::logic_error("LSP forwarding exceeds remaining service");
    available[e] -= offered[e];
  }
}

void consider(CaseResult& out, std::span<const Amount> order, Amount e, Amount load, Amount capacity, Amount other) {
  if (!capacity) return;
  auto& [edge, used, cap, ties] = out.fullest;
  const auto a = detail::mul_u64(load, cap), b = detail::mul_u64(used, capacity);
  if (edge < 0 || a > b)
    out.fullest = {e, load, capacity, other};
  else if (a == b) {
    ties += 1 + other;
    if (std::tie(order[e], e) < std::tie(order[edge], edge)) out.fullest = {e, load, capacity, ties};
  }
}

struct EcmpRoute {
  std::shared_ptr<const ForwardingProgram> program;
  Units offered;  // Full load in forwarding member order, before any losses.

  template <typename Visit>
  void each(Visit visit) const {
    if (offered.empty()) return;
    const auto& data = detail::ProgramAccess::data(*program);
    const auto& edges = data.split_contexts.front().prepared_route->forwarding_edges;
    for (std::size_t i = 0; i < edges.size(); ++i)
      if (offered[i]) visit(edges[i], offered[i]);
  }
};

struct Plan {
  Units free;
  detail::T2Layout layout;
  std::vector<EcmpRoute> routes{};
  std::vector<std::pair<EdgeId, Amount>> offered{};
};
using Plans = std::vector<Plan>;

detail::T2Layout plan(const Graph& g, const CasePriority& p, Roster& roster, const Eligibility& marks, const Units& free,
                      std::vector<Assignment>& sets, const Plan* healthy, detail::TunnelDistances distances = {}) {
  for (const auto& r : p.rows) sets[r.set].offered += r.units;
  std::vector<detail::TunnelPair> pairs;
  for (std::size_t i = 0; i < p.sets.size(); ++i) {
    const auto& s = p.sets[i];
    const auto& mask = roster.mask(s);
    if (!roster.connected(s.sources.front(), s.destinations.front(), mask)) {
      sets[i].pair = p.sets.size();
      continue;
    }
    const auto& r = std::get<CentralizedTE>(s.routing);
    sets[i].pair = pairs.size();
    pairs.push_back({s.sources.front(), s.destinations, &mask, marks.uid() ? &marks : nullptr, *r.tunnel_count,
                     r.prefer_headroom, detail::wide_units(sets[i].offered)});
  }
  // A cut only removes reachable pairs, so equal counts imply the same
  // roster in the same order. Growth and last-resort choices are joint, and a
  // layout for shares was laid for other amounts.
  std::optional<detail::EarlierLayout> previous;
  if (healthy && !marks.uid() && !healthy->layout.shares && healthy->layout.pairs.size() == pairs.size() &&
      std::ranges::none_of(pairs, [](const auto& pair) { return pair.count.up_to; })) {
    previous.emplace(detail::EarlierLayout{healthy->layout, healthy->free});
  }
  return detail::t2_layout(g, pairs, free, previous ? &*previous : nullptr, distances);
}

// Deletions cannot create an equal or shorter route. Preserve the whole split
// including zero-flow branches, but never a delivery or residual capacity.
bool intact(const ForwardingProgram& program, const Eligibility& down) {
  const auto& data = detail::ProgramAccess::data(program);
  return data.entries.empty() ||
      std::ranges::all_of(*data.common_replay_support, [&](EdgeId e) { return down.allows_edge(e); });
}

// A single-source DAG has at most one entry, V routers, E members and
// two dependency arcs per member. If the joint replay could hit any
// size check, let it see all rows and issue its original diagnostic.
bool can_filter(const Graph& g, std::size_t rows) {
#if NETGRAPH_CORE_PRIVATE_HOOKS
  if (std::ranges::any_of(detail::thread_forwarding_limits(), [](auto n) { return n != 0; })) return false;
#endif
  const auto bound = 1ULL + g.num_nodes() + 2ULL * g.num_edges();
  return rows <= detail::kForwardingLimit / bound;
}

void forward_ecmp(const Graph& g, const CasePriority& p, const Eligibility& down, ShortestPathCache& dags,
                  const Plan* base, Plan* keep, Units& available, Units& free, std::vector<Units>& loads,
                  Solution& solution, std::size_t start, bool first, bool costs) {
  // Only an intact first case supplies a baseline. Each worker changes
  // its own copy of this priority's aggregate, never a previous delivery.
  if (base && (base->routes.empty() || !can_filter(g, p.rows.size()))) base = nullptr;
  const bool filter = base || (keep && can_filter(g, p.rows.size()));
  Units offered;
  if (filter) {
    offered.resize(available.size());
    if (base)
      for (auto [e, n] : base->offered) offered[e] = n;
  }
  std::vector<EcmpRoute> changed;
  changed.reserve(p.rows.size());
  std::vector<const EcmpRoute*> routes;
  routes.reserve(p.rows.size());
  for (const auto& row : p.rows) {
    const auto j = routes.size();
    if (base) {
      const auto& old = base->routes[j];
      if (intact(*old.program, down)) {
        routes.push_back(&old);
        continue;
      }
      old.each([&](EdgeId e, Amount n) { offered[e] -= n; });
    }
    const auto [a, b] = p.ends(row);
    const std::array target{b};
    auto dag = dags.lookup(g, target, Direction::Reverse, &down);
    auto& route = changed.emplace_back();
    route.program = ForwardingProgram::from_dag(g, std::array{a}, target, dag);
    if (dags.stats().bytes > 16 * 1024 * 1024) dags.clear();
    routes.push_back(&route);
    if (!filter) continue;
    const auto& data = detail::ProgramAccess::data(*route.program);
    if (data.entries.empty()) continue;
    const auto& plan = *data.split_contexts.front().prepared_route;
    route.offered.resize(plan.forwarding_edges.size());
    detail::allocate(plan, row.units, route.offered);
    route.each([&](EdgeId e, Amount n) { offered[e] += n; });
  }
  if (keep && filter) {
    keep->routes = std::move(changed);
    for (std::size_t e = 0; e < offered.size(); ++e)
      if (offered[e]) keep->offered.emplace_back(static_cast<EdgeId>(e), offered[e]);
  }

  // At equal splits losses only decrease each downstream share. All
  // possible contenders on an overfull edge enter replay in row order,
  // even when their own paths did not change.
  auto& out = solution.result;
  std::vector<ForwardingReplay> replays;
  std::vector<std::size_t> crossing;
  auto carry = [&](std::size_t j, EdgeId e, Amount n) {
    if (n > available[e]) throw std::logic_error("ECMP forwarding exceeds remaining service");
    available[e] -= n;
    free[e] = std::max<Amount>(0, free[e] - n);
    if (!loads.empty()) loads[p.rows[j].scope][e] += n;
  };
  auto deliver_row = [&](std::size_t j, Amount delivered, Amount lost) {
    solution.rows[0][start + j] = delivered;
    solution.rows[1][start + j] = lost;
    if (costs && delivered) {
      const auto& entry = detail::ProgramAccess::data(*routes[j]->program).entries.front();
      out.costs.push_back({static_cast<Amount>(start + j), entry.min_route_cost, delivered});
    }
  };
  for (std::size_t j = 0; j < routes.size(); ++j) {
    const auto& route = *routes[j];
    const auto& row = p.rows[j];
    bool hit = !filter;
    route.each([&](EdgeId e, Amount) { hit |= offered[e] > available[e]; });
    if (hit) {
      crossing.push_back(j);
      replays.push_back({route.program, {{p.ends(row).first, row.units}}, {}});
    } else {
      const bool no_path = detail::ProgramAccess::data(*route.program).entries.empty();
      deliver_row(j, no_path ? 0 : row.units, no_path ? row.units : 0);
      route.each([&](EdgeId e, Amount n) {
        offered[e] -= n;
        carry(j, e, n);
      });
    }
  }
  if (replays.empty()) return;
  const auto results = replay_forwarding(g, replays, &down, {}, {}, std::span<const Amount>(available));
  for (std::size_t i = 0; i < results.size(); ++i) {
    const auto& d = results[i];
    const auto j = crossing[i];
    deliver_row(j, d.delivered, d.source_drops);
    for (auto [e, n] : d.edge_drops) {
      solution.rows[2][start + j] += n;
      if (first) out.drops.push_back({static_cast<Amount>(start + j), e, n});
    }
    for (auto [e, n] : d.edge_flows) carry(j, e, n);
  }
}

// Single-ended centralized TE. A shortfall is either a missing path or
// exhausted capacity. Neither is a drop of already admitted traffic.
// The common controller reads only the reachable endpoints and source rule
// for this policy. Excluded edges already have zero available service. Keep
// topology reachability separate from service exhausted by older priorities.
void controlled_case(const Graph& g, const CasePriority& p, const Eligibility& down, Roster& roster,
                     const detail::PriorityArcs* arcs, Units& available, std::vector<Units>& loads,
                     Solution& solution, std::size_t start, bool costs) {
  std::optional<detail::PriorityArcs> local;
  if (!arcs) arcs = &local.emplace(g);
  FlowLedger ledger(std::shared_ptr<const Graph>(std::shared_ptr<const Graph>{}, &g));
  std::vector<detail::PolicyEngine> engines;
  std::vector<detail::PriorityFlow> flows;
  std::vector<detail::PriorityFlow*> controllers;
  Units offers;
  engines.reserve(p.rows.size());
  flows.reserve(p.rows.size());
  controllers.reserve(p.rows.size());
  offers.reserve(p.rows.size());
  for (const auto& row : p.rows) {
    const auto [a, b] = p.ends(row);
    auto& engine = engines.emplace_back(ledger, FlowPolicyConfig{CentralizedTE{SourceAllocation::Optimized},
                                                               Admission::Lossless});
    engine.graph = ledger.graph();
    engine.source_allocation = SourceAllocation::Optimized;
    if (down.allows_node(b)) engine.allowed_destinations.push_back(b);
    if (roster.connected(a, b, down)) engine.reachable_sources.push_back(a);
    controllers.push_back(&flows.emplace_back(engine, row.units, available, *arcs));
    offers.push_back(row.units);
  }
  const auto grants = detail::fill_free(controllers, offers, available);
  for (std::size_t j = 0; j < flows.size(); ++j) {
    const auto& row = p.rows[j];
    const auto i = start + j;
    const auto& flow = flows[j];
    solution.rows[0][i] = grants[j];
    solution.rows[flow.empty_outcome() == Termination::NoRoute ? 1 : 2][i] = row.units - grants[j];
    if (!grants[j]) continue;
    const auto carried = flow.carried();
    for (std::size_t e = 0; e < carried.size(); ++e) {
      if (!carried[e]) continue;
      if (carried[e] > available[e]) throw std::logic_error("priority controller exceeds entry service");
      available[e] -= carried[e];
      if (!loads.empty()) loads[row.scope][e] += carried[e];
    }
    if (!costs) continue;
    // The only destination withdraws the entire grant.
    const auto paths = detail::decompose(g, {}, Units(carried.begin(), carried.end()), engines[j].reachable_sources,
                                         engines[j].allowed_destinations);
    for (const auto& path : paths.paths) {
      Cost cost = 0;
      for (auto e : path.edges) cost += g.edge_costs()[e];
      auto& cells = solution.result.costs;
      const auto id = static_cast<Amount>(i);
      if (!cells.empty() && cells.back()[0] == id && cells.back()[1] == cost)
        cells.back()[2] += path.weight;
      else
        cells.push_back({id, cost, path.weight});
    }
  }
}

// Rethrow the current exception with the case in its message, as validate names it for invalid
// input. The class stays. Lack of memory concerns the whole batch and passes unchanged.
[[noreturn]] void rethrow_in_case(std::size_t i) {
  const auto named = [i](const std::exception& e) { return "case " + std::to_string(i) + ": " + e.what(); };
  try {
    throw;
  } catch (const std::invalid_argument& e) {
    throw std::invalid_argument(named(e));
  } catch (const std::logic_error& e) {
    throw std::logic_error(named(e));
  } catch (const std::runtime_error& e) {
    throw std::runtime_error(named(e));
  }
}

Solution solve(const Graph& g, const std::vector<CasePriority>& priorities, Shape shape, const PlacementCase& c,
               std::span<const Amount> order, bool paths, bool first_case, const Plans& healthy,
               Plans* capture = nullptr, const std::vector<EdgeId>* component = nullptr) {
#if NETGRAPH_CORE_PRIVATE_HOOKS
  detail::lsp_solves.fetch_add(1, std::memory_order_relaxed);
#endif
  Solution solution;
  auto& out = solution.result;
  for (auto& col : solution.rows) col.resize(shape.rows);
  out.totals.resize(shape.scopes + 1);
  auto edges = c.edges;
  Units capacity(g.edge_capacity_units().begin(), g.edge_capacity_units().end());
  for (auto [e, n] : c.capacities) {
    capacity[e] = n;
    if (!n) edges.push_back(e);
  }
  const auto down = g.eligibility(c.nodes, edges);
  for (EdgeId e = 0; e < g.num_edges(); ++e)
    if (!down.allows_edge(e)) capacity[e] = 0;
  auto marked = c.marked;
  std::erase_if(marked, [&](auto e) { return !down.allows_edge(e); });
  const auto marks = g.eligibility({}, marked);
  Roster roster(g, down);
  std::vector<unsigned char> excluded(g.num_nodes());
  for (auto v : c.excused) excluded[v] = 1;
  Units available = capacity, free = capacity;
  std::vector<Units> loads;
  if (c.keep || c.candidate) loads.resize(shape.scopes, Units(capacity.size()));
  std::size_t start = 0;
  std::optional<ShortestPathCache> dags;
  if (shape.ecmp) dags.emplace(g);
  for (std::size_t k = 0; k < priorities.size(); ++k) {
    const auto& p = priorities[k];
    const auto* base = k < healthy.size() ? &healthy[k] : nullptr;
    try {
      if (!p.controlled.empty()) {
        controlled_case(g, p, down, roster, shape.arcs, available, loads, solution, start, c.costs);
      } else if (!p.ecmp.empty()) {
        auto* keep = capture ? &capture->emplace_back() : nullptr;
        forward_ecmp(g, p, down, *dags, base, keep, available, free, loads, solution, start, first_case, c.costs);
      } else {
        std::vector<Assignment> sets(p.sets.size());
        auto layout = plan(g, p, roster, marks, free, sets, base, shape.distances);
        if (capture) capture->push_back({std::move(free), {}});
        free = std::move(layout.left);
        for (std::size_t i = 0; i < sets.size(); ++i) {
          auto& set = sets[i];
          if (set.pair >= layout.pairs.size()) continue;
          for (const auto& t : layout.pairs[set.pair].tunnels) {
            const bool up = t.status == TunnelStatus::Up;
            if (up) set.active.push_back(&t);
            if (paths) {
              out.tunnels.push_back({static_cast<Amount>(k), static_cast<Amount>(i), t.planned,
                                     static_cast<Amount>(out.paths.size()), up ? static_cast<Amount>(t.edges.size()) : -1});
              out.paths.insert(out.paths.end(), t.edges.begin(), t.edges.end());
            }
          }
        }
        if (capture) capture->back().layout = std::move(layout);
        deliver(g, down, p, sets, available, loads, solution.rows, start, first_case ? &out : nullptr,
                c.costs ? &out : nullptr);
      }
    } catch (const ForwardingConvergenceError& error) {
      out = {};
      out.failure = error;
      out.failed_priority = k;
      return solution;
    }
    for (const auto& row : p.rows) {
      const auto [a, b] = p.ends(row);
      const bool excuse = excluded[a] || excluded[b];
      if (excuse) solution.rows[3][start] = row.units;
      for (const auto pos : {row.scope, shape.scopes}) {
        auto& sum = out.totals[pos];
        if (excuse)
          sum[4] += row.units;
        else {
          sum[0] += row.units;
          for (std::size_t j = 0; j < 3; ++j) sum[j + 1] += solution.rows[j][start];
        }
      }
      ++start;
    }
  }
  solution.loss = out.totals.back()[0] - out.totals.back()[1];
  if (component) {
    for (auto e : *component) consider(out, order, e, capacity[e] - available[e], capacity[e], 0);
  } else {
    for (EdgeId e = 0; e < g.num_edges(); ++e) consider(out, order, e, capacity[e] - available[e], capacity[e], 0);
  }
  for (std::size_t s = 0; s < loads.size(); ++s)
    for (std::size_t e = 0; e < loads[s].size(); ++e)
      if (loads[s][e]) out.loads.push_back({static_cast<Amount>(s), static_cast<Amount>(e), loads[s][e]});
  return solution;
}

// Fixed counts and no marks: projecting the round order onto a weak
// component preserves every earlier debit of every edge in that component.
// Joining the two ends of even an unreachable set keeps excuses local too.
struct Components {
  std::vector<NodeId> parent;
  explicit Components(const Graph& g) : parent(g.num_nodes()) {
    std::iota(parent.begin(), parent.end(), 0);
    for (EdgeId e = 0; e < g.num_edges(); ++e) join(g.edge_sources()[e], g.edge_destinations()[e]);
  }
  NodeId find(NodeId a) {
    while (parent[a] != a) {
      parent[a] = parent[parent[a]];
      a = parent[a];
    }
    return a;
  }
  void join(NodeId a, NodeId b) { parent[find(a)] = find(b); }
};

struct Local {
  std::size_t first{}, last{};
  bool loads{}, costs{};
  Solution solved;
};

struct ByChanges {
  static auto key(const PlacementCase& c) { return std::tie(c.nodes, c.edges, c.excused, c.capacities); }
  bool operator()(const PlacementCase& a, const PlacementCase& b) const { return key(a) < key(b); }
};

struct Part {
  std::vector<CasePriority> priorities;
  std::vector<std::size_t> rows, scopes;  // local to global, in order of first use
  std::vector<NodeId> nodes;             // ascending graph ids
  std::vector<EdgeId> edges;
  std::size_t representative{};
  Plans healthy;
  std::map<PlacementCase, Local, ByChanges> jobs;
  std::vector<Local*> cases;
};

// A part keeps the graph's node and edge order, including parallel edges.
// No search for permutations: only corresponding positions can be twins.
template <class Id>
std::size_t position(const std::vector<Id>& ids, Id id) {
  const auto it = std::lower_bound(ids.begin(), ids.end(), id);
  if (it == ids.end() || *it != id) throw std::logic_error("id outside controller part");
  return static_cast<std::size_t>(it - ids.begin());
}

// The length of each variable field precedes its data. Equality compares
// every element. Components with local policy exclusions stay independent.
std::optional<Units> signature(const Graph& g, const Part& part, std::span<const Amount> order) {
  const auto node = [&](NodeId v) { return static_cast<Amount>(position(part.nodes, v)); };
  Units key{static_cast<Amount>(part.nodes.size()), static_cast<Amount>(part.edges.size())};
  for (auto e : part.edges) {
    key.insert(key.end(), {node(g.edge_sources()[e]), node(g.edge_destinations()[e]), g.edge_capacity_units()[e],
                           g.edge_costs()[e], detail::GraphAccess::headroom_exempt(g, e)});
  }
  // The fullest direction uses a separate public tie order.
  auto ranked = part.edges;
  std::ranges::sort(ranked, {}, [&](EdgeId e) { return std::pair{order[e], e}; });
  for (auto e : ranked) key.push_back(static_cast<Amount>(position(part.edges, e)));

  std::set<std::uint64_t> checked;
  for (const auto& priority : part.priorities) {
    // Controlled paths break ties by original input position. Only share
    // repeated masks of the same component, never across components.
    if (!priority.controlled.empty()) return {};
    key.push_back(static_cast<Amount>(priority.sets.size()));
    for (const auto& set : priority.sets) {
      const auto& mask = set.eligibility;
      if (mask && mask->uid() && checked.insert(mask->uid()).second) {
        for (auto v : part.nodes)
          if (!mask->allows_node(v)) return {};
        for (auto e : part.edges)
          if (!mask->allows_edge(e)) return {};
      }
      const auto& r = std::get<CentralizedTE>(set.routing);
      key.insert(key.end(), {node(set.sources.front()), node(set.destinations.front()), r.tunnel_count->per_head,
                             r.prefer_headroom, static_cast<Amount>(r.source_allocation)});
    }
    key.push_back(static_cast<Amount>(priority.rows.size()));
    for (const auto& row : priority.rows)
      key.insert(key.end(), {static_cast<Amount>(row.set), static_cast<Amount>(row.scope), row.units});
  }
  return key;
}

void find_twins(const Graph& g, std::vector<Part>& parts, std::span<const Amount> order) {
  std::map<Units, std::size_t> first;
  for (std::size_t p = 0; p < parts.size(); ++p) {
    auto& part = parts[p];
    std::map<std::size_t, std::size_t> scope;
    for (auto& priority : part.priorities)
      for (auto& row : priority.rows) {
        auto [it, fresh] = scope.try_emplace(row.scope, scope.size());
        if (fresh) part.scopes.push_back(row.scope);
        row.scope = it->second;
      }
    auto key = signature(g, part, order);
    part.representative = key ? first.try_emplace(std::move(*key), p).first->second : p;
  }
}

// Translate the projected failure before looking it up in the representative.
void translate(PlacementCase& c, const Part& from, const Part& to) {
  for (auto& v : c.nodes) v = to.nodes[position(from.nodes, v)];
  for (auto& v : c.excused) v = to.nodes[position(from.nodes, v)];
  for (auto& e : c.edges) e = to.edges[position(from.edges, e)];
  for (auto& item : c.capacities) item.first = to.edges[position(from.edges, item.first)];
}

// Keep idle components together, separate from the active signatures.
// Their edges can still participate in a zero-load tie.
std::vector<Part> split(const Graph& g, const std::vector<CasePriority>& priorities,
                        const std::vector<PlacementCase>& cases, std::span<const Amount> order) {
  if (cases.size() < 2 || std::ranges::any_of(cases, [](const auto& job) { return !job.marked.empty(); })) return {};
  Components ids(g);
  for (const auto& priority : priorities)
    for (auto [a, b] : priority.controlled) ids.join(a, b);
  for (const auto& priority : priorities)
    for (const auto& set : priority.sets) {
      if (std::get<CentralizedTE>(set.routing).tunnel_count->up_to) return {};
      ids.join(set.sources.front(), set.destinations.front());
    }
  std::map<NodeId, std::size_t> active;
  for (const auto& priority : priorities)
    for (const auto& set : priority.sets) active.try_emplace(ids.find(set.sources.front()), active.size());
  for (const auto& priority : priorities)
    for (auto [a, b] : priority.controlled) active.try_emplace(ids.find(a), active.size());
  if (active.size() < 2) return {};
  std::vector<Part> parts(active.size() + 1);
  auto owner = [&](NodeId node) {
    const auto it = active.find(ids.find(node));
    return it == active.end() ? active.size() : it->second;
  };
  for (NodeId v = 0; v < g.num_nodes(); ++v) parts[owner(v)].nodes.push_back(v);
  if (parts.back().nodes.empty()) parts.pop_back();
  auto edge_owner = [&](EdgeId e) { return owner(g.edge_sources()[e]); };
  for (EdgeId e = 0; e < g.num_edges(); ++e) parts[edge_owner(e)].edges.push_back(e);
  std::size_t row = 0;
  for (const auto& priority : priorities) {
    for (std::size_t p = 0; p < active.size(); ++p) parts[p].priorities.emplace_back();
    // Map each global set to its component and local turn within the priority.
    std::vector<std::pair<std::size_t, std::size_t>> index;
    for (const auto& set : priority.sets) {
      const auto p = owner(set.sources.front());
      auto& local = parts[p].priorities.back();
      index.emplace_back(p, local.sets.size());
      local.sets.push_back(set);
    }
    for (auto pair : priority.controlled) {
      const auto p = owner(pair.first);
      auto& local = parts[p].priorities.back();
      index.emplace_back(p, local.controlled.size());
      local.controlled.push_back(pair);
    }
    for (auto ask : priority.rows) {
      const auto [p, set] = index[ask.set];
      ask.set = set;
      parts[p].priorities.back().rows.push_back(ask);
      parts[p].rows.push_back(row++);
    }
  }
  find_twins(g, parts, order);
  for (std::size_t i = 0; i < cases.size(); ++i) {
    const auto& job = cases[i];
    std::vector<PlacementCase> projected(parts.size());
    for (auto v : job.nodes) projected[owner(v)].nodes.push_back(v);
    for (auto v : job.excused) projected[owner(v)].excused.push_back(v);
    for (auto e : job.edges) projected[edge_owner(e)].edges.push_back(e);
    for (auto item : job.capacities) projected[edge_owner(item.first)].capacities.push_back(item);
    for (std::size_t p = 0; p < parts.size(); ++p) {
      auto& key = projected[p];
      for (auto* v : {&key.nodes, &key.excused, &key.edges}) {
        std::ranges::sort(*v);
        v->erase(std::unique(v->begin(), v->end()), v->end());
      }
      std::ranges::sort(key.capacities);
      auto& source = parts[parts[p].representative];
      if (&source != &parts[p]) translate(key, parts[p], source);
      auto [it, added] = source.jobs.try_emplace(std::move(key));
      auto& task = it->second;
      if (added) task.first = i;
      task.last = i;
      task.costs |= job.costs;
      task.loads |= job.keep || job.candidate;
      parts[p].cases.push_back(&task);
    }
  }
  return parts;
}

// Pay for one search per node only with at least as many pair visits.
// The table belongs to this batch, with at most 1 MiB of costs across all workers.
std::vector<std::vector<Cost>> batch_distances(const Graph& g, const std::vector<CasePriority>& priorities,
                                               const std::vector<PlacementCase>& cases, const std::vector<Part>& parts,
                                               const std::function<void()>& checkpoint) {
  const auto nodes = static_cast<std::size_t>(g.num_nodes());
  if (cases.size() < 2 || !nodes || nodes > (1U << 20) / sizeof(Cost) / nodes) return {};
  // Projecting failures can collapse many scenarios into one job. Twins
  // have no jobs of their own. Marked searches use a different ordering.
  std::size_t needed = nodes;
  auto count = [&](const auto& groups, std::size_t jobs) {
    if (jobs < 2) return;
    for (const auto& p : groups)
      for (const auto& set : p.sets)
        if (!std::get<CentralizedTE>(set.routing).prefer_headroom) {
          if (jobs >= needed) {
            needed = 0;
            return;
          }
          needed -= jobs;
        }
  };
  if (parts.empty()) {
    count(priorities, std::ranges::count_if(cases, [](const auto& c) { return c.marked.empty(); }));
  } else {
    for (const auto& part : parts) count(part.priorities, part.jobs.size());
  }
  if (needed) return {};

  std::vector<std::vector<Cost>> distances;
  distances.reserve(nodes);
  for (NodeId v = 0; v < g.num_nodes(); ++v) {
    auto& row = distances.emplace_back(detail::static_distances_from(g, v));
    std::ranges::replace(row, kUnreachable, kDomainLimit);
    if (checkpoint && (v + 1) % 16 == 0) checkpoint();
  }
  return distances;
}

Solution combine(const std::vector<Part>& parts, std::size_t i, Shape shape, std::span<const Amount> order,
                 bool loads, bool costs) {
  Solution all;
  auto& out = all.result;
  for (auto& col : all.rows) col.resize(shape.rows);
  out.totals.resize(shape.scopes + 1);
  for (const auto& part : parts) {
    const auto& source = parts[part.representative];
    const auto edge = [&](EdgeId e) {
      return &source == &part || e < 0 ? e : part.edges[position(source.edges, e)];
    };
    const auto& task = *part.cases[i];
    const auto& local = task.solved;
    const auto& result = local.result;
    if (result.failure) {
      // The global ready queue merges independent streams by the least
      // ready barrier. The smaller maximum through the first failing SCC
      // wins: the other stream cannot pop its larger key before this error.
      const auto barrier = edge(result.failure->barrier_limit);
      if (!out.failure || std::tie(result.failed_priority, barrier) <
                              std::tie(out.failed_priority, out.failure->barrier_limit)) {
        out = {};
        out.failure = result.failure;
        out.failure->barrier_limit = barrier;
        for (auto& e : out.failure->edges) e = edge(e);
        out.failed_priority = result.failed_priority;
      }
    } else if (!out.failure) {
      for (std::size_t j = 0; j < all.rows.size(); ++j)
        for (std::size_t k = 0; k < part.rows.size(); ++k) all.rows[j][part.rows[k]] = local.rows[j][k];
      for (std::size_t s = 0; s < result.totals.size(); ++s) {
        auto& total = s == part.scopes.size() ? out.totals.back() : out.totals[part.scopes[s]];
        for (std::size_t k = 0; k < 5; ++k) total[k] += result.totals[s][k];
      }
      all.loss += local.loss;
      if (costs)
        for (auto cell : result.costs) {
          cell[0] = static_cast<Amount>(part.rows[cell[0]]);
          out.costs.push_back(cell);
        }
      if (loads)
        for (auto [scope, e, n] : result.loads)
          out.loads.push_back({static_cast<Amount>(part.scopes[scope]), edge(static_cast<EdgeId>(e)), n});
      if (i == 0)
        for (auto drop : result.drops) {
          drop[0] = static_cast<Amount>(part.rows[drop[0]]);
          drop[1] = edge(static_cast<EdgeId>(drop[1]));
          out.drops.push_back(drop);
        }
      const auto& [e, n, b, ties] = result.fullest;
      if (e >= 0) consider(out, order, edge(static_cast<EdgeId>(e)), n, b, ties);
    }
  }
  // The last case may itself use the same answer for several twins.
  for (const auto& part : parts)
    if (auto* task = part.cases[i]; i == task->last) task->solved = {};
  std::ranges::sort(out.loads);
  std::ranges::stable_sort(out.drops, {}, [](const auto& row) { return row[0]; });
  return all;
}

template <class Publish>
void run_parts(const Graph& g, std::vector<Part>& parts, Shape shape, const std::vector<PlacementCase>& cases,
               std::span<const Amount> order, std::int32_t workers, Publish publish,
               const std::function<void()>& checkpoint) {
  struct Work {
    Part* part;
    const PlacementCase* key;
    Local* local;
  };
  std::vector<Work> jobs;
  for (auto& part : parts) {
    if (part.priorities.empty() && part.edges.empty()) continue;
    for (auto& [key, local] : part.jobs) jobs.push_back({&part, &key, &local});
  }
  std::ranges::sort(jobs, {}, [](const Work& w) { return w.local->first; });
  const Plans empty;
  std::size_t next = 0;
  const auto window = 4 * detail::worker_threads(cases.size(), workers);
  for (std::size_t begin = 0; begin < cases.size();) {
    const auto end = begin == 0 ? 1 : std::min(begin + window, cases.size());
    const auto first = next;
    while (next < jobs.size() && jobs[next].local->first < end) ++next;
    detail::run_tasks(next - first, workers, [&](std::size_t k, std::size_t) {
      auto [part, key, local] = jobs[first + k];
      auto job = *key;
      job.keep = local->loads;
      job.costs = local->costs;
      const bool capture = begin == 0 && key->nodes.empty() && key->edges.empty() && key->capacities.empty();
      const Shape local_shape{part->rows.size(), part->scopes.size(), false, shape.distances, shape.controlled, shape.arcs};
      try {
        local->solved = solve(g, part->priorities, local_shape, job, order, false, begin == 0,
                              begin == 0 ? empty : part->healthy, capture ? &part->healthy : nullptr, &part->edges);
      } catch (...) {
        rethrow_in_case(local->first);  // several cases can share this failure of the part
      }
    });
    for (auto i = begin; i < end; ++i) {
      Solution solved;
      try {
        solved = combine(parts, i, shape, order, cases[i].keep || cases[i].candidate, cases[i].costs);
      } catch (...) {
        rethrow_in_case(i);
      }
      publish(i, solved);
    }
    if (checkpoint) checkpoint();
    begin = end;
  }
}

struct Maximum {
  Amount loss{};
  std::vector<std::size_t> keep;
};

}  // namespace

std::vector<LspPaths> lay_lsp_parts(const std::vector<LspPart>& parts) {
  std::vector<LspPaths> result;
  result.reserve(parts.size());
  for (const auto& part : parts) {
    if (!part.graph || part.older.size() != part.priorities.size())
      throw std::invalid_argument("expected one graph and loads for each priority");
    const auto& g = *part.graph;
    const auto caps = g.edge_capacity_units();
    if (validate(g, part.priorities, {}, caps).ecmp)
      throw std::invalid_argument("expected LSP sets for controller parts");
    auto& paths = result.emplace_back();
    const auto clear = g.eligibility({}, {});
    Roster roster(g, clear);
    Units planned(caps.size()), free(caps.size()), outside(caps.size());
    for (std::size_t k = 0; k < part.priorities.size(); ++k) {
      std::fill(outside.begin(), outside.end(), 0);
      for (const auto& [e, n] : part.older[k]) {
        if (e < 0 || e >= g.num_edges() || n <= 0 || n >= kDomainLimit || outside[e])
          throw std::invalid_argument("expected one positive load per edge");
        outside[e] = n;
      }
      for (std::size_t e = 0; e < caps.size(); ++e) free[e] = std::max<Amount>(0, caps[e] - planned[e] - outside[e]);
      const auto& p = part.priorities[k];
      std::vector<Assignment> sets(p.sets.size());
      auto layout = plan(g, p, roster, clear, free, sets, nullptr);
      for (std::size_t e = 0; e < caps.size(); ++e) planned[e] += free[e] - layout.left[e];
      for (const auto& set : sets) {
        auto& lanes = paths.emplace_back();
        if (set.pair < layout.pairs.size())
          for (auto& t : layout.pairs[set.pair].tunnels)
            if (t.status == TunnelStatus::Up) lanes.push_back(std::move(t.edges));
      }
    }
  }
  return result;
}

CaseBatch place_cases(const Graph& g, const std::vector<CasePriority>& priorities, const std::vector<PlacementCase>& cases,
                         std::span<const Amount> order, bool paths, std::int32_t workers,
                         const std::function<void()>& checkpoint) {
  if (workers < 1) throw std::invalid_argument("workers must be positive");
  auto shape = validate(g, priorities, cases, order);
  CaseBatch batch;
  batch.cases.resize(cases.size());
  std::map<Amount, Maximum> maxima;
  auto publish = [&](std::size_t i, Solution& solved) {
    const auto& job = cases[i];
    auto& out = batch.cases[i];
    out = std::move(solved.result);
    if (out.failure) return;
    std::ranges::stable_sort(out.costs, {}, [](const auto& cell) { return cell[0]; });
    for (std::size_t j = 0; j < out.columns.size(); ++j) {
      const auto control = batch.cases[job.control].columns[j];
      if (control >= 0 && batch.columns[control] == solved.rows[j])
        out.columns[j] = -2;
      else {
        out.columns[j] = static_cast<Amount>(batch.columns.size());
        batch.columns.push_back(std::move(solved.rows[j]));
      }
    }
    out.kept = job.keep;
    if (job.candidate && solved.loss) {
      auto& best = maxima[job.group];
      if (solved.loss > best.loss) {
        for (auto previous : best.keep) {
          auto& old = batch.cases[previous];
          old.kept = false;
          decltype(old.loads)().swap(old.loads);
        }
        best = {solved.loss, {}};
      }
      if (!job.keep && solved.loss == best.loss) {
        best.keep.push_back(i);
        out.kept = true;
      }
    }
    if (!out.kept) decltype(out.loads)().swap(out.loads);
  };

  std::vector<Part> parts;
  if (shape.controlled && paths) throw std::invalid_argument("controlled TE has no LSP sets");
  if (!paths && !shape.ecmp) parts = split(g, priorities, cases, order);
  const auto distances = batch_distances(g, priorities, cases, parts, checkpoint);
  shape.distances = distances;
  // Populate every possible source before sharing the lazy table with
  // workers. Over budget, use one local table per active priority instead.
  std::optional<detail::PriorityArcs> arcs;
  if (shape.controlled) {
    // At most eight controllers working on masks concurrently. Limit
    // their combined dense flow state to about 256 MiB or one mask.
    std::size_t width = 1;
    for (const auto& p : priorities) width = std::max(width, p.rows.size());
    const auto per_flow = 64ULL * g.num_edges() + 96ULL * g.num_nodes() + 1024;
    const auto budget = (256ULL << 20) / per_flow / width;
    workers = std::min(workers, static_cast<std::int32_t>(std::clamp<std::size_t>(budget, 1, 8)));
  }
  if (shape.controlled && cases.size() > 1) {
    std::set<NodeId> sources;
    for (const auto& p : priorities)
      for (const auto& row : p.rows) sources.insert(p.ends(row).first);
    if (sources.size() <= (1U << 20) / sizeof(Cost) / static_cast<std::size_t>(g.num_nodes())) {
      arcs.emplace(g);
      for (auto a : sources) {
        (void)arcs->source_prices(g, a);
        if (checkpoint) checkpoint();
      }
      shape.arcs = &*arcs;
    }
  }
  if (!parts.empty()) {
    run_parts(g, parts, shape, cases, order, workers, publish, checkpoint);
    return batch;
  }

  // Keep a bounded window even if every case is a candidate for loads. Only
  // publication reads controls or updates the maximum. Its order is fixed.
  Plans healthy;
  std::size_t first = 0;
  if (!cases.empty()) {
    const auto& base = cases.front();
    if (base.nodes.empty() && base.edges.empty() && base.capacities.empty() && base.marked.empty()) {
      Solution control;
      try {
        control = solve(g, priorities, shape, base, order, paths, true, {}, cases.size() > 1 ? &healthy : nullptr);
      } catch (...) {
        rethrow_in_case(0);
      }
      publish(0, control);
      if (checkpoint) checkpoint();
      first = 1;
    }
  }
  const auto window = 4 * detail::worker_threads(cases.size(), workers);
  for (std::size_t begin = first; begin < cases.size(); begin += window) {
    std::vector<Solution> pending(std::min(window, cases.size() - begin));
    detail::run_tasks(pending.size(), workers, [&](std::size_t k, std::size_t) {
      const auto i = begin + k;
      try {
        pending[k] = solve(g, priorities, shape, cases[i], order, paths, i == 0, healthy);
      } catch (...) {
        rethrow_in_case(i);
      }
    });
    for (std::size_t k = 0; k < pending.size(); ++k) publish(begin + k, pending[k]);
    if (checkpoint) checkpoint();
  }
  return batch;
}

}  // namespace netgraph::core
