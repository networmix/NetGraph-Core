// Plan on the residual of older plans. Forward on the residual of older deliveries.
#include "netgraph/core/lsp_cases.hpp"

#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "netgraph/core/detail/parallel.hpp"
#include "netgraph/core/detail/tunnel_setup.hpp"
#include "netgraph/core/route_structures.hpp"

namespace netgraph::core {
namespace {

using Units = std::vector<Amount>;
using Readings = std::array<Units, 4>;

struct Shape {
  std::size_t rows{}, scopes{};
};

Shape validate(const Graph& g, const std::vector<LspPriority>& priorities, const std::vector<LspCase>& cases,
               std::span<const Amount> order) {
  Shape shape;
  Amount total = 0;
  bool headroom = false;
  if (order.size() != g.edge_capacity_units().size()) throw std::invalid_argument("order needs one rank per edge");
  for (const auto& priority : priorities) {
    for (const auto& set : priority.sets) {
      const auto* routing = std::get_if<CentralizedTE>(&set.routing);
      if (!routing || routing->source_allocation == SourceAllocation::Weighted || !routing->tunnel_count ||
          routing->support || routing->source_weights || routing->last_resort || routing->tunnel_count->per_head < 1 ||
          routing->tunnel_count->per_head > 10000)
        throw std::invalid_argument("expected CentralizedTE with a tunnel count, without support, weights or marks");
      headroom |= routing->prefer_headroom;
      if (set.sources.size() != 1 || set.destinations.size() != 1 || set.sources.front() == set.destinations.front() ||
          set.sources.front() < 0 || set.sources.front() >= g.num_nodes() || set.destinations.front() < 0 ||
          set.destinations.front() >= g.num_nodes())
        throw std::invalid_argument("expected two distinct nodes of the graph");
      if (set.eligibility && set.eligibility->graph_uid() != g.uid())
        throw std::invalid_argument("LSP eligibility belongs to another graph");
    }
    shape.rows += priority.rows.size();
    for (const auto& row : priority.rows) {
      if (row.set >= priority.sets.size()) throw std::invalid_argument("unknown LSP set");
      if (row.units < 0 || row.units >= kDomainLimit - total)
        throw std::invalid_argument("offers must total less than 2^62 units");
      total += row.units;
      if (row.scope == std::numeric_limits<std::size_t>::max()) throw std::invalid_argument("invalid scope");
      shape.scopes = std::max(shape.scopes, row.scope + 1);
    }
  }
  if (shape.scopes > shape.rows) throw std::invalid_argument("scope index exceeds row count");
  for (std::size_t i = 0; i < cases.size(); ++i) {
    const auto& c = cases[i];
    if (c.control > i || cases[c.control].control != c.control)
      throw std::invalid_argument("a control must precede its cases and be its own control");
    for (auto v : c.excused)
      if (std::find(c.nodes.begin(), c.nodes.end(), v) == c.nodes.end())
        throw std::invalid_argument("invalid excused node");
    for (auto e : c.marked)
      if (e < 0 || e >= g.num_edges()) throw std::invalid_argument("invalid marked edge");
    std::set<EdgeId> changed;
    for (auto [e, n] : c.capacities) {
      if (!changed.insert(e).second || e < 0 || e >= g.num_edges() || n < 0 || n > g.edge_capacity_units()[e])
        throw std::invalid_argument("invalid reduced capacity");
      if (headroom && n && n != g.edge_capacity_units()[e])
        throw std::invalid_argument("partial capacity with headroom requires a new graph");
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
    if (sent) visit(set.active[j]->edges, sent);
  }
}

struct Solution {
  LspCaseResult result;
  Readings rows;
  Amount loss{};
};

void deliver(const Graph& g, const Eligibility& down, const LspPriority& p, const std::vector<Assignment>& sets,
             Units& available, std::vector<Units>& loads, Readings& rows, std::size_t start,
             LspCaseResult* first_case) {
  Units offered(available.size());
  for (const auto& set : sets) {
    shares(set, 0, set.offered, [&](const auto& path, Amount n) {
      for (auto e : path) offered[e] += n;
    });
  }
  // With fixed paths, actual arrivals cannot exceed lossless arrivals.
  // Rows off every overfull edge have no claim at any possible loss point.
  std::vector<unsigned char> full(available.size());
  for (std::size_t e = 0; e < full.size(); ++e) full[e] = offered[e] > available[e];
  std::vector<ForwardingReplay> replays;
  std::vector<std::size_t> crossing;
  Units first(sets.size());
  for (std::size_t i = 0; i < p.rows.size(); ++i) {
    const auto& r = p.rows[i];
    const auto& set = sets[r.set];
    if (set.active.empty()) {
      rows[1][start + i] = r.units;
      continue;
    }
    bool hit = false;
    shares(set, first[r.set], r.units, [&](const auto& path, Amount) {
      for (auto e : path)
        if (full[e]) hit = true;
    });
    if (hit) {
      const auto& spec = p.sets[r.set];
      const auto head = spec.sources.front();
      std::vector<RouteDefinition> routes;
      shares(set, first[r.set], r.units, [&](const auto& path, Amount n) {
        std::vector<std::vector<EdgeId>> hops;
        for (auto e : path) hops.push_back({e});
        routes.push_back({head, std::make_shared<Path>(g, std::move(hops)), n});
        for (auto e : path) offered[e] -= n;
      });
      replays.push_back(
          {ForwardingProgram::from_routes(g, spec.sources, spec.destinations, routes), {{head, r.units}}, {}});
      crossing.push_back(i);
    } else {
      rows[0][start + i] = r.units;
      if (!loads.empty())
        shares(set, first[r.set], r.units, [&](const auto& path, Amount n) {
          for (auto e : path) loads[r.scope][e] += n;
        });
    }
    first[r.set] += r.units;
  }
  if (!crossing.empty()) {
    const auto results = replay_forwarding(g, replays, &down, {}, {}, std::span<const Amount>(available));
    for (std::size_t k = 0; k < results.size(); ++k) {
      const auto& d = results[k];
      const auto i = crossing[k];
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
  for (std::size_t e = 0; e < available.size(); ++e) available[e] -= offered[e];
}

void peak(const Units& capacity, const Units& left, std::span<const Amount> order, LspCaseResult& out) {
  auto& [edge, used, cap, ties] = out.fullest;
  for (std::size_t e = 0; e < capacity.size(); ++e) {
    if (!capacity[e]) continue;
    const auto load = capacity[e] - left[e];
    const auto a = detail::mul_u64(load, cap), b = detail::mul_u64(used, capacity[e]);
    if (edge < 0 || a > b)
      out.fullest = {static_cast<Amount>(e), load, capacity[e], 0};
    else if (a == b) {
      ++ties;
      if (order[e] < order[edge]) out.fullest = {static_cast<Amount>(e), load, capacity[e], ties};
    }
  }
}

struct Plan {
  Units free;
  detail::T2Layout layout;
};
using Plans = std::vector<Plan>;

Solution solve(const Graph& g, const std::vector<LspPriority>& priorities, Shape shape, const LspCase& c,
               std::span<const Amount> order, bool paths, bool first_case, const Plans& healthy,
               Plans* capture = nullptr) {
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
  for (std::size_t k = 0; k < priorities.size(); ++k) {
    const auto& p = priorities[k];
    std::vector<Assignment> sets(p.sets.size());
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
    // roster in the same order. Growth and last-resort choices are joint.
    std::optional<detail::EarlierLayout> previous;
    if (k < healthy.size() && !marks.uid() && healthy[k].layout.pairs.size() == pairs.size() &&
        std::ranges::none_of(pairs, [](const auto& pair) { return pair.count.up_to; })) {
      previous.emplace(detail::EarlierLayout{healthy[k].layout, healthy[k].free});
    }
    auto layout = detail::t2_layout(g, pairs, free, previous ? &*previous : nullptr);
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
    try {
      deliver(g, down, p, sets, available, loads, solution.rows, start, first_case ? &out : nullptr);
    } catch (const ForwardingConvergenceError& error) {
      out = {};
      out.failure = error;
      out.failed_priority = k;
      return solution;
    }
    for (const auto& row : p.rows) {
      const auto& s = p.sets[row.set];
      const bool excuse = excluded[s.sources.front()] || excluded[s.destinations.front()];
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
  peak(capacity, available, order, out);
  for (std::size_t s = 0; s < loads.size(); ++s)
    for (std::size_t e = 0; e < loads[s].size(); ++e)
      if (loads[s][e]) out.loads.push_back({static_cast<Amount>(s), static_cast<Amount>(e), loads[s][e]});
  return solution;
}

struct Maximum {
  Amount loss{};
  std::vector<std::size_t> keep;
};

}  // namespace

LspBatch place_lsp_cases(const Graph& g, const std::vector<LspPriority>& priorities, const std::vector<LspCase>& cases,
                         std::span<const Amount> order, bool paths, std::int32_t workers) {
  if (workers < 1) throw std::invalid_argument("workers must be positive");
  const auto shape = validate(g, priorities, cases, order);
  LspBatch batch;
  batch.cases.resize(cases.size());
  std::map<Amount, Maximum> maxima;
  auto publish = [&](std::size_t i, Solution& solved) {
    const auto& job = cases[i];
    auto& out = batch.cases[i];
    out = std::move(solved.result);
    if (out.failure) return;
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

  // Keep a bounded window even if every case is a candidate for loads. Only
  // publication reads controls or updates the maximum. Its order is fixed.
  Plans healthy;
  std::size_t first = 0;
  if (!cases.empty()) {
    const auto& base = cases.front();
    if (base.nodes.empty() && base.edges.empty() && base.capacities.empty() && base.marked.empty()) {
      auto control = solve(g, priorities, shape, base, order, paths, true, {}, &healthy);
      publish(0, control);
      first = 1;
    }
  }
  const auto window = 4 * detail::worker_threads(cases.size(), workers);
  for (std::size_t begin = first; begin < cases.size(); begin += window) {
    std::vector<Solution> pending(std::min(window, cases.size() - begin));
    detail::run_tasks(pending.size(), workers, [&](std::size_t k, std::size_t) {
      const auto i = begin + k;
      pending[k] = solve(g, priorities, shape, cases[i], order, paths, i == 0, healthy);
    });
    for (std::size_t k = 0; k < pending.size(); ++k) publish(begin + k, pending[k]);
  }
  return batch;
}

}  // namespace netgraph::core
