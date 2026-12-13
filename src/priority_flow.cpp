#include "netgraph/core/detail/priority_flow.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <type_traits>

#include "netgraph/core/detail/min_cost_flow.hpp"
#include "netgraph/core/detail/program_data.hpp"
#include "netgraph/core/detail/route_builders.hpp"
#include "netgraph/core/detail/search_detail.hpp"

namespace netgraph::core::detail {
namespace {

Counter128 units(Amount value) noexcept { return {0, static_cast<std::uint64_t>(value)}; }

} // namespace

PriorityArcs::PriorityArcs(const Graph& g)
    : forward(static_cast<std::size_t>(g.num_edges())), reverse(g.incoming_edges().begin(), g.incoming_edges().end()),
      prices(static_cast<std::size_t>(g.num_nodes())) {
  std::iota(forward.begin(), forward.end(), EdgeId {0});
  const auto links = g.input_positions();
  auto order = [&](std::vector<EdgeId>& arcs, std::span<const std::int32_t> offsets, std::span<const NodeId> far) {
    auto key = [&](EdgeId e) {
      const auto i = static_cast<std::size_t>(e);
      return std::pair(far[i], links[i]);
    };
    for (std::size_t i = 1; i < offsets.size(); ++i) {
      std::sort(arcs.begin() + offsets[i - 1], arcs.begin() + offsets[i],
                [&](EdgeId a, EdgeId b) { return key(a) < key(b); });
    }
  };
  order(forward, g.outgoing_offsets(), g.edge_destinations());
  order(reverse, g.incoming_offsets(), g.edge_sources());
  narrow_prices = std::accumulate(g.edge_costs().begin(), g.edge_costs().end(), Cost {0}) < (Cost {1} << 59);
}

std::span<const Cost> PriorityArcs::source_prices(const Graph& graph, NodeId source) const {
  auto& table = prices[static_cast<std::size_t>(source)];
  if (!table.empty()) return table;
  table = static_distances_from(graph, source);
  Cost far = 0;
  for (Cost distance : table) if (distance != kUnreachable) far = std::max(far, distance);
  for (Cost& distance : table) if (distance == kUnreachable) distance = far;
  return table;
}

PriorityFlow::PriorityFlow(const PolicyEngine& pe, Amount offer, std::span<const Amount> service, const PriorityArcs& topology)
    : engine_(&pe), topology_(&topology), offer_(offer), source_rule_(pe.source_allocation) {
  const auto& g = *pe.graph;
  const auto N = static_cast<std::size_t>(g.num_nodes()), M = static_cast<std::size_t>(g.num_edges());
  (void)network_vertices(g.num_nodes(), M, pe.reachable_sources.size(), pe.allowed_destinations.size());
  if (std::holds_alternative<ShortestPaths>(pe.config.routing)) {
    const PriorityValues priorities {&g, pe.route_choice.tie_break, service};
    support_ = std::make_shared<const std::vector<EdgeId>>(shortest_path_routes(g, *pe.support,
        pe.reachable_sources, pe.allowed_destinations, pe.route_choice, PriorityReader::of(priorities)));
  } else {
    support_ = pe.centralized_te_support;
  }
  allowed_.assign(M, support_ ? 0 : 1);
  if (support_) for (EdgeId e : *support_) allowed_[static_cast<std::size_t>(e)] = 1;
  const auto tails = g.edge_sources(), heads = g.edge_destinations();
  for (std::size_t e = 0; pe.eligibility != nullptr && e < M; ++e) {
    if (!pe.eligibility->allows_edge(static_cast<EdgeId>(e)) ||
        !pe.eligibility->allows_node(tails[e]) || !pe.eligibility->allows_node(heads[e])) allowed_[e] = 0;
  }
  source_nodes_.assign(N, 0);
  target_nodes_.assign(N, 0);
  for (NodeId source : pe.reachable_sources) source_nodes_[static_cast<std::size_t>(source)] = 1;
  for (NodeId target : pe.allowed_destinations) target_nodes_[static_cast<std::size_t>(target)] = 1;
  flow_.assign(M, 0);
  peak_ = flow_;
  withdrawal_.assign(N, 0);
  potential_.assign(N, {});
  level_.assign(N, -1);
  next_arc_.assign(N, 0);
  const auto* gl = std::get_if<CentralizedTE>(&pe.config.routing);
  // With ordinary costs and optimized supply, source prices never rise.
  // The sink price is the ordinary marginal (bounded by the graph's cost
  // sum), and other prices are bounded by it plus their initial offset.
  // A residual label telescopes and adds at most one simple path's costs.
  narrow_ = topology.narrow_prices && source_rule_ == SourceAllocation::Optimized &&
      (gl == nullptr || !gl->last_resort || gl->last_resort->uid() == 0);
  if (source_rule_ == SourceAllocation::Weighted) {
    for (NodeId source : pe.reachable_sources) weights_.push_back((*gl->source_weights)[static_cast<std::size_t>(source)]);
  }
  price_.resize(M);
  const auto costs = g.edge_costs();
  for (std::size_t e = 0; e < M; ++e) {
    price_[e] = route_price(costs[e], gl != nullptr && gl->last_resort &&
                                      !gl->last_resort->allows_edge(static_cast<EdgeId>(e)));
  }
  reset_prices();
}

void PriorityFlow::reset_prices() {
  sink_price_ = {};
  std::ranges::fill(level_, -1);
  if (engine_->reachable_sources.size() == 1 && engine_->allowed_destinations.size() == 1) {
    // The search runs backwards from the terminals. Static forward
    // distances bias it toward the source, without excluding longer paths
    // needed after a failure or a reservation elsewhere in the priority.
    const auto bound = topology_->source_prices(*engine_->graph, engine_->reachable_sources.front());
    std::copy(bound.begin(), bound.end(), potential_.begin());
    sink_price_ = potential_[static_cast<std::size_t>(engine_->allowed_destinations.front())];
  } else {
    std::ranges::fill(potential_, I128 {});
  }
}

Termination PriorityFlow::empty_outcome() const noexcept {
  if (engine_->reachable_sources.empty()) return Termination::NoRoute;
  if (source_rule_ == SourceAllocation::Weighted &&
      std::ranges::all_of(weights_, [](Amount w) { return w == 0; })) return Termination::NoActiveWeight;
  return Termination::Exhausted;
}

std::optional<NodeId> PriorityFlow::next_source() const {
  const auto& sources = engine_->reachable_sources;
  if (source_rule_ == SourceAllocation::Optimized || sources.empty()) return std::nullopt;
  if (source_rule_ == SourceAllocation::Equal) {
    return sources[static_cast<std::size_t>(value_) % sources.size()];
  }
  std::vector<Amount> before(sources.size()), after(sources.size());
  highest_averages(value_, weights_, before);
  highest_averages(value_ + 1, weights_, after);
  for (std::size_t i = 0; i < before.size(); ++i) if (after[i] != before[i]) return sources[i];
  return std::nullopt;
}

bool PriorityFlow::source_enabled(NodeId source) const noexcept {
  return source_nodes_[static_cast<std::size_t>(source)] != 0;
}

Amount PriorityFlow::room(Arc arc, std::span<const Amount> spare) const noexcept {
  const auto e = static_cast<std::size_t>(arc.edge);
  return arc.reverse ? flow_[e] : allowed_[e] != 0 ? spare[e] + peak_[e] - flow_[e] : 0;
}

bool PriorityFlow::path_fits(std::span<const Amount> spare, std::optional<NodeId> source) const {
  return !path_.empty() && (!source || *source == from_) &&
      std::ranges::all_of(path_, [&](Arc arc) { return room(arc, spare) > 0; });
}

bool PriorityFlow::augmentable(std::span<const Amount> spare) const {
  if (empty_outcome() != Termination::Exhausted) return false;
  const auto source = next_source();
  const auto& g = *engine_->graph;
  const auto outgoing = g.outgoing_offsets(), incoming = g.incoming_offsets(), in_edge = g.incoming_edges();
  const auto tails = g.edge_sources(), heads = g.edge_destinations();
  std::vector<std::uint8_t> seen(source_nodes_.size(), 0);
  std::vector<NodeId> queue;
  auto visit = [&](NodeId v) {
    if (seen[static_cast<std::size_t>(v)] == 0) {
      seen[static_cast<std::size_t>(v)] = 1;
      queue.push_back(v);
    }
  };
  if (source) visit(*source);
  else for (NodeId s : engine_->reachable_sources) visit(s);
  for (std::size_t i = 0; i < queue.size(); ++i) {
    const auto u = static_cast<std::size_t>(queue[i]);
    if (target_nodes_[u] != 0) return true;
    for (EdgeId e = outgoing[u]; e < outgoing[u + 1]; ++e) {
      if (room({e, false}, spare) > 0) visit(heads[static_cast<std::size_t>(e)]);
    }
    for (auto k = incoming[u]; k < incoming[u + 1]; ++k) {
      const auto e = in_edge[static_cast<std::size_t>(k)];
      if (room({e, true}, spare) > 0) visit(tails[static_cast<std::size_t>(e)]);
    }
  }
  return false;
}

bool PriorityFlow::find_path(std::span<const Amount> spare, std::optional<NodeId> source) {
  return narrow_ ? search_path<Cost>(spare, source) : search_path<I128>(spare, source);
}

template <class Price>
bool PriorityFlow::search_path(std::span<const Amount> spare, std::optional<NodeId> source) {
  path_.clear();
  const auto& g = *engine_->graph;
  const auto outgoing = g.outgoing_offsets(), incoming = g.incoming_offsets(), in_edge = g.incoming_edges();
  const auto tails = g.edge_sources(), heads = g.edge_destinations();
  using Key = Label<Price>;
  using QueueEntry = std::pair<Key, NodeId>;
  struct Work {
    std::vector<Key> labels;
    std::vector<std::uint8_t> state;
    std::vector<QueueEntry> heap;
    std::vector<NodeId> settled;
  };
  thread_local Work work;
  work.state.assign(source_nodes_.size(), 0);
  work.labels.resize(work.state.size());
  work.heap.clear();
  work.settled.clear();
  const auto later = std::greater<QueueEntry> {};
  auto relax = [&](NodeId u, Key label) {
    const auto n = static_cast<std::size_t>(u);
    if (work.state[n] == 2 || (work.state[n] == 1 && !(label < work.labels[n]))) return;
    work.state[n] = 1;
    work.labels[n] = label;
    work.heap.emplace_back(label, u);
    std::push_heap(work.heap.begin(), work.heap.end(), later);
  };
  auto as_price = [](I128 price) -> Price {
    if constexpr (std::is_same_v<Price, Cost>) return std::bit_cast<Cost>(price.lo);
    else return price;
  };
  auto cost = [&](Arc a, std::size_t u, std::size_t v) -> Price {
    const auto price = price_[static_cast<std::size_t>(a.edge)];
    if constexpr (std::is_same_v<Price, Cost>) {
      return (a.reverse ? -as_price(price) : as_price(price)) + as_price(potential_[u]) - as_price(potential_[v]);
    } else {
      return (a.reverse ? I128 {} - price : price) + potential_[u] - potential_[v];
    }
  };
  for (NodeId v : engine_->allowed_destinations) relax(v, {as_price(potential_[static_cast<std::size_t>(v)]) - as_price(sink_price_), 1});
  from_ = -1;
  while (!work.heap.empty()) {
    std::pop_heap(work.heap.begin(), work.heap.end(), later);
    const auto [label, node] = work.heap.back();
    work.heap.pop_back();
    const auto u = static_cast<std::size_t>(node);
    if (work.state[u] == 2) continue;
    work.state[u] = 2;
    work.settled.push_back(node);
    // In the optimized case any source remains at its initial price: none
    // is strictly closer than the first source settled by the reverse search.
    if (source ? node == *source : source_enabled(node)) { from_ = node; break; }
    auto visit = [&](Arc arc, NodeId predecessor) {
      if (room(arc, spare) <= 0) return;
      relax(predecessor, {label.price + cost(arc, static_cast<std::size_t>(predecessor), u), label.hops + 1});
    };
    for (auto k = incoming[u]; k < incoming[u + 1]; ++k) {
      const auto e = in_edge[static_cast<std::size_t>(k)];
      visit({e, false}, tails[static_cast<std::size_t>(e)]);
    }
    for (EdgeId e = outgoing[u]; e < outgoing[u + 1]; ++e) visit({e, true}, heads[static_cast<std::size_t>(e)]);
  }
  if (from_ < 0) return false;
  const auto cutoff = work.labels[static_cast<std::size_t>(from_)].price;
  sink_price_ += cutoff;
  std::ranges::fill(level_, -1);
  std::ranges::fill(next_arc_, 0);
  for (NodeId v : work.settled) {
    const auto i = static_cast<std::size_t>(v);
    potential_[i] += cutoff - work.labels[i].price;
    level_[i] = work.labels[i].hops - 1;
  }
  phase_source_ = source;
  if (!walk_phase(spare, source)) throw std::logic_error("priority controller has no tight path after pricing");
  return true;
}

// A hop phase on the current zero-price arcs. No heap is needed for paths
// at the same metric tier. Saturation can raise the minimum hop count.
bool PriorityFlow::tight_phase(std::span<const Amount> spare, std::optional<NodeId> source) {
  const auto& g = *engine_->graph;
  const auto outgoing = g.outgoing_offsets(), incoming = g.incoming_offsets(), in_edge = g.incoming_edges();
  const auto tails = g.edge_sources(), heads = g.edge_destinations();
  thread_local std::vector<NodeId> queue;
  queue.clear();
  std::ranges::fill(level_, -1);
  std::ranges::fill(next_arc_, 0);
  phase_source_ = source;
  for (auto target : engine_->allowed_destinations) {
    const auto n = static_cast<std::size_t>(target);
    if (potential_[n] != sink_price_) continue;
    level_[n] = 0;
    queue.push_back(target);
  }
  auto limit = std::numeric_limits<std::int32_t>::max();
  for (std::size_t i = 0; i < queue.size(); ++i) {
    const auto node = queue[i];
    const auto u = static_cast<std::size_t>(node);
    if (level_[u] > limit) break;
    if (source ? node == *source : source_enabled(node)) limit = level_[u];
    if (level_[u] >= limit) continue;
    auto visit = [&](Arc arc, NodeId neighbor) {
      const auto v = static_cast<std::size_t>(neighbor);
      if (level_[v] >= 0 || room(arc, spare) == 0) return;
      const auto p = price_[static_cast<std::size_t>(arc.edge)];
      const bool tight = narrow_ ?
          ((arc.reverse ? 0 - p.lo : p.lo) + potential_[v].lo - potential_[u].lo == 0) :
          ((arc.reverse ? I128 {} - p : p) + potential_[v] - potential_[u] == I128 {});
      if (!tight) return;
      level_[v] = level_[u] + 1;
      queue.push_back(neighbor);
    };
    for (auto k = incoming[u]; k < incoming[u + 1]; ++k) {
      const auto e = in_edge[static_cast<std::size_t>(k)];
      visit({e, false}, tails[static_cast<std::size_t>(e)]);
    }
    for (auto e = outgoing[u]; e < outgoing[u + 1]; ++e) visit({e, true}, heads[static_cast<std::size_t>(e)]);
  }
  return limit != std::numeric_limits<std::int32_t>::max();
}

bool PriorityFlow::walk_phase(std::span<const Amount> spare, std::optional<NodeId> source) {
  const auto& g = *engine_->graph;
  const auto outgoing = g.outgoing_offsets(), incoming = g.incoming_offsets();
  const auto tails = g.edge_sources(), heads = g.edge_destinations();
  const auto costs = g.edge_costs();
  auto level = [&](NodeId v) { return level_[static_cast<std::size_t>(v)]; };
  auto best_hops = std::numeric_limits<std::int32_t>::max();
  if (source && level(*source) >= 0) best_hops = level(*source);
  else if (!source) {
    for (auto s : engine_->reachable_sources) if (level(s) >= 0) best_hops = std::min(best_hops, level(s));
  }
  for (auto start : engine_->reachable_sources) {
    if (level(start) != best_hops || (source && *source != start)) continue;
    path_.clear();
    NodeId current = start;
    for (;;) {
      const auto u = static_cast<std::size_t>(current);
      if (level_[u] == 0) {
        from_ = start;
        to_ = current;
        marginal_ = 0;
        for (auto arc : path_) {
          const auto metric = costs[static_cast<std::size_t>(arc.edge)];
          marginal_ += arc.reverse ? -metric : metric;
        }
        return !path_.empty();
      }
      const auto out = outgoing[u + 1] - outgoing[u];
      const auto total = static_cast<std::int64_t>(out) + incoming[u + 1] - incoming[u];
      auto& cursor = next_arc_[u];
      bool advanced = false;
      while (cursor < total) {
        const bool reverse = cursor >= out;
        const auto arc = reverse ? topology_->reverse[static_cast<std::size_t>(incoming[u] + (cursor - out))] :
                                   topology_->forward[static_cast<std::size_t>(outgoing[u] + cursor)];
        const auto e = static_cast<std::size_t>(arc);
        const NodeId neighbor = reverse ? tails[e] : heads[e];
        const auto v = static_cast<std::size_t>(neighbor);
        if (level_[v] + 1 == level_[u] && room({arc, reverse}, spare) > 0) {
          const auto arc_price = price_[e];
          const bool tight = narrow_ ?
              ((reverse ? 0 - arc_price.lo : arc_price.lo) + potential_[u].lo - potential_[v].lo == 0) :
              ((reverse ? I128 {} - arc_price : arc_price) + potential_[u] - potential_[v] == I128 {});
          if (tight) {
            path_.push_back({arc, reverse});
            current = neighbor;
            advanced = true;
            break;
          }
        }
        ++cursor;
      }
      if (advanced) continue;
      if (path_.empty()) break;
      const auto arc = path_.back();
      path_.pop_back();
      current = arc.reverse ? heads[static_cast<std::size_t>(arc.edge)] : tails[static_cast<std::size_t>(arc.edge)];
      ++next_arc_[static_cast<std::size_t>(current)];
    }
  }
  return false;
}

bool PriorityFlow::prepare(std::span<const Amount> spare) {
  if (value_ == offer_ || empty_outcome() != Termination::Exhausted) return false;
  const auto source = next_source();
  if (path_fits(spare, source)) return true;
  if (phase_source_ == source && walk_phase(spare, source)) return true;
  if (tight_phase(spare, source) && walk_phase(spare, source)) return true;
  return find_path(spare, source);
}

Amount PriorityFlow::own_path_room() const {
  Amount available = offer_ - value_;
  if (available != 0 && source_rule_ != SourceAllocation::Optimized && engine_->reachable_sources.size() > 1) {
    // The path of the unit just installed does not entitle the next source
    // to send through it. Schedule an immediate path event when they differ.
    const auto source = next_source();
    if (!source || *source != from_) return 0;
    available = std::min(available, Amount {1});
  }
  for (Arc arc : path_) {
    const auto e = static_cast<std::size_t>(arc.edge);
    if (arc.reverse) available = std::min(available, flow_[e]);
    else if (peak_[e] > flow_[e]) available = std::min(available, peak_[e] - flow_[e]);
  }
  return available;
}

void PriorityFlow::shared_path(std::vector<EdgeId>& out) const {
  out.clear();
  for (Arc arc : path_) {
    const auto e = static_cast<std::size_t>(arc.edge);
    if (!arc.reverse && peak_[e] == flow_[e]) out.push_back(arc.edge);
  }
}

void PriorityFlow::push(Amount amount, std::span<Amount> spare) {
  if (amount == 0) return;
  for (Arc arc : path_) {
    const auto e = static_cast<std::size_t>(arc.edge);
    flow_[e] += arc.reverse ? -amount : amount;
    if (flow_[e] > peak_[e]) {
      spare[e] -= flow_[e] - peak_[e];
      peak_[e] = flow_[e];
    }
    if (flow_[e] < 0 || spare[e] < 0) throw std::logic_error("priority controller exceeded its residual room");
  }
  withdrawal_[static_cast<std::size_t>(to_)] += amount;
  value_ += amount;
  if (!curve_.empty() && curve_.back().first == marginal_) curve_.back().second += amount;
  else curve_.emplace_back(marginal_, amount);
}

void PriorityFlow::release(std::span<Amount> spare) {
  for (std::size_t e = 0; e < flow_.size(); ++e) {
    spare[e] += peak_[e] - flow_[e];
    peak_[e] = flow_[e];
  }
  returning_ = value_ < offer_;
}

bool PriorityFlow::return_turn(std::span<Amount> spare) {
  if (!augmentable(spare)) return false;
  PriorityFlow candidate = *this;
  const auto old = value_;
  candidate.value_ = 0;
  candidate.returning_ = false;
  candidate.path_.clear();
  candidate.curve_.clear();
  candidate.reset_prices();
  std::fill(candidate.flow_.begin(), candidate.flow_.end(), 0);
  std::fill(candidate.withdrawal_.begin(), candidate.withdrawal_.end(), 0);
  std::fill(candidate.peak_.begin(), candidate.peak_.end(), 0);
  std::vector<Amount> budget(spare.begin(), spare.end());
  for (std::size_t e = 0; e < budget.size(); ++e) budget[e] += peak_[e];
  while (candidate.value_ < old) {
    if (!candidate.prepare(budget)) throw std::logic_error("priority controller lost a feasible incumbent on rebuild");
    Amount step = std::min(old - candidate.value_, candidate.own_path_room());
    for (Arc arc : candidate.path_) step = std::min(step, candidate.room(arc, budget));
    candidate.push(step, budget);
  }
  const auto rebuilt = candidate.flow_;
  for (std::size_t e = 0; e < budget.size(); ++e) {
    budget[e] += candidate.peak_[e] - rebuilt[e];
    candidate.peak_[e] = rebuilt[e];
  }
  if (!candidate.prepare(budget)) return false;
  candidate.push(1, budget);
  for (std::size_t e = 0; e < spare.size(); ++e) {
    candidate.peak_[e] = std::max(candidate.peak_[e], peak_[e]);
    spare[e] -= candidate.peak_[e] - peak_[e];
    if (spare[e] < 0) throw std::logic_error("priority controller exceeded the protected rebuild budget");
  }
  *this = std::move(candidate);
  return true;
}

PlacementResult PriorityFlow::result(const OutputOptions& outputs,
    std::span<const Amount> entry_service, std::span<const Amount> service_after) const {
  const auto& pe = *engine_;
  const auto& g = *pe.graph;
  const auto tails = g.edge_sources(), heads = g.edge_destinations();
  const auto costs = g.edge_costs();
  const auto links = g.input_positions();
  const auto offsets = g.outgoing_offsets();
  const auto& roster = pe.reachable_sources;
  const bool curve_applies = std::holds_alternative<CentralizedTE>(pe.config.routing) &&
      !support_ && source_rule_ == SourceAllocation::Optimized;
  PlacementResult result;
  result.call_delivered = result.delivered = result.delivery_delta = value_;
  result.requested = units(offer_);
  result.admitted = units(value_);
  result.call_undelivered = offer_ - value_;
  result.unadmitted = units(offer_ - value_);
  result.termination = value_ == offer_ ? Termination::Complete : empty_outcome();
  result.routes_changed = result.weights_changed = value_ != 0;
  if (curve_applies) result.marginal_cost_curve = curve_;
  if (outputs.edge_flows) result.edge_flows = flow_;
  if (outputs.edge_reservations) result.edge_reservations.emplace(flow_.size(), 0);
  if (outputs.residual) result.residual = std::vector<Amount>(service_after.begin(), service_after.end());
  U128 score {};
  std::vector<Amount> net(source_nodes_.size(), 0);
  for (std::size_t e = 0; e < flow_.size(); ++e) {
    if (flow_[e] == 0) continue;
    score = add(score, mul_u64(static_cast<std::uint64_t>(costs[e]), static_cast<std::uint64_t>(flow_[e])));
    net[static_cast<std::size_t>(tails[e])] += flow_[e];
    net[static_cast<std::size_t>(heads[e])] -= flow_[e];
  }
  result.total_cost = Counter128 {score.hi, score.lo};
  if (outputs.by_source) {
    result.by_source.emplace();
    for (NodeId source : pe.sources) {
      const auto x = net[static_cast<std::size_t>(source)];
      result.by_source->push_back({.source = source, .admitted = units(x), .delivered = x});
    }
  }
  // Peel positive paths in next-device/link order. The physical terminal's
  // actual withdrawal, not just its membership in the terminal set, ends a walk.
  std::vector<OptimizedFlowPath> paths;
  auto residual = flow_;
  auto withdrawals = withdrawal_;
  std::vector<Amount> supply;
  supply.reserve(roster.size());
  for (std::size_t s = 0; s < roster.size(); ++s) {
    const NodeId source = roster[s];
    Amount left = net[static_cast<std::size_t>(source)];
    supply.push_back(left);
    while (left > 0) {
      NodeId node = source;
      Amount amount = left;
      OptimizedFlowPath path;
      path.roster_index = static_cast<std::int32_t>(s);
      while (withdrawals[static_cast<std::size_t>(node)] == 0) {
        const auto n = static_cast<std::size_t>(node);
        std::optional<EdgeId> best;
        auto key = [&](EdgeId link) {
          const auto e = static_cast<std::size_t>(link);
          return std::pair(heads[e], links[e]);
        };
        for (auto e = offsets[n]; e < offsets[n + 1]; ++e) {
          if (residual[static_cast<std::size_t>(e)] > 0 && (!best || key(e) < key(*best))) best = e;
        }
        if (!best || path.edges.size() >= net.size()) throw std::logic_error("priority controller decomposition is incomplete");
        const auto e = static_cast<std::size_t>(*best);
        path.edges.push_back(*best);
        amount = std::min(amount, residual[e]);
        node = heads[e];
      }
      amount = std::min(amount, withdrawals[static_cast<std::size_t>(node)]);
      withdrawals[static_cast<std::size_t>(node)] -= amount;
      left -= amount;
      for (EdgeId e : path.edges) residual[static_cast<std::size_t>(e)] -= amount;
      path.weight = amount;
      result.by_tunnel.push_back({static_cast<std::int32_t>(paths.size()), source, TunnelStatus::Up, units(amount), amount, {}});
      paths.push_back(std::move(path));
    }
  }
  if (std::ranges::any_of(residual, [](Amount n) { return n != 0; }) ||
      std::ranges::any_of(withdrawals, [](Amount n) { return n != 0; })) {
    throw std::logic_error("priority controller paths did not reconstruct its flow");
  }
  if (outputs.program) {
    const auto weights = source_rule_ == SourceAllocation::Optimized ? std::span<const Amount>(supply) : std::span<const Amount>(weights_);
    result.program = optimized_flow_program(g, pe.sources, pe.destinations, roster, std::move(paths), weights,
        {.uses_topology_basis = !support_, .excluded_nodes = pe.excluded_nodes, .excluded_edges = pe.excluded_edges,
         .common_support = support_});
  }
  if (outputs.min_cut && curve_applies && offer_ != 0) {
    // The source-side closure on the physical view uses neither an unfinished
    // round's peaks nor a fresh cost optimization.
    const auto incoming = g.incoming_offsets(), in_edge = g.incoming_edges();
    std::vector<std::uint8_t> seen(net.size(), 0);
    std::vector<NodeId> queue;
    auto visit = [&](NodeId v) {
      if (seen[static_cast<std::size_t>(v)] == 0) {
        seen[static_cast<std::size_t>(v)] = 1;
        queue.push_back(v);
      }
    };
    for (NodeId source : roster) visit(source);
    for (std::size_t i = 0; i < queue.size(); ++i) {
      const auto u = static_cast<std::size_t>(queue[i]);
      for (auto e = offsets[u]; e < offsets[u + 1]; ++e) {
        const auto id = static_cast<std::size_t>(e);
        if (allowed_[id] != 0 && service_after[id] > 0) visit(heads[id]);
      }
      for (auto k = incoming[u]; k < incoming[u + 1]; ++k) {
        const auto e = static_cast<std::size_t>(in_edge[static_cast<std::size_t>(k)]);
        if (flow_[e] > 0) visit(tails[e]);
      }
    }
    const bool maximal = std::ranges::none_of(pe.allowed_destinations, [&](NodeId v) { return seen[static_cast<std::size_t>(v)] != 0; });
    if (!maximal && value_ < offer_) throw std::logic_error("priority controller is not closed on the physical remainder");
    if (maximal) {
      result.min_cut.emplace();
      Amount cut_capacity = 0;
      for (std::size_t e = 0; e < flow_.size(); ++e) {
        if (allowed_[e] != 0 && seen[static_cast<std::size_t>(tails[e])] != 0 &&
            seen[static_cast<std::size_t>(heads[e])] == 0) {
          if (service_after[e] > entry_service[e] - flow_[e]) throw std::logic_error("priority service is not conserved");
          cut_capacity += service_after[e] + flow_[e];
          result.min_cut->push_back(static_cast<EdgeId>(e));
        }
      }
      if (cut_capacity != value_) throw std::logic_error("priority controller cut does not match delivered service");
    }
  }
  return result;
}

} // namespace netgraph::core::detail
