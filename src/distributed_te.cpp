/*
  T1 setup: every head sets up its own strict tunnels, no controller.

  The design volume D is split RR(D, H, i) over the heads and each head's share RR(d, N, j) over
  its N tunnels, so tunnels of one head differ by at most one unit. The attempts run in round
  order (round j = 0..N-1, the heads ascending within a round), which is also the entry order
  j * H + i of the program; every attempt runs even after failures, on the reservation view U
  minus the requests of the tunnels already up in this setup. An attempt starts with CSPF
  (route_search): the allowed edges with U >= max(b, min_unreserved_bandwidth) (no filter at a
  threshold of 0), Collapse of parallel members on the filtered candidates, the canonical single
  path on static costs (cost, then the bottleneck score of a Higher* tie rule, fewer hops, the
  smaller EdgeId sequence), the scores reading U. Check the cost ceiling. If the path qualifies but uses marked
  edges, search again within that ceiling, minimizing marked traversals before cost. An up tunnel holds
  exactly b on every edge of its path; a down one holds nothing. There is no partial reservation,
  retry, growth or count reduction.

  Amounts: U[e] <= capacity < 2^62 and an up tunnel's request is at most U[e] on its edges, so U
  stays in [0, 2^62); the requests of one setup sum to D < 2^62.
*/
#include "netgraph/core/detail/tunnel_setup.hpp"

#include <algorithm>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "netgraph/core/detail/int128.hpp"
#include "netgraph/core/detail/route_kernels.hpp"
#include "netgraph/core/detail/search_detail.hpp"

namespace netgraph::core::detail {

namespace {

// Opt-in CSPF. Without a physical budget the lexicographic distance needs one label
// per vertex. A budget needs one per reached (vertex, mark count): a cheaper prefix
// with more marks can be the only one that completes within the ordinary ceiling.
SearchRoute marked_route(const Graph& graph, const SearchFilter& gate, const RouteChoice& choice,
                         NodeId source, std::span<const NodeId> destinations, const Eligibility& marks,
                         Cost ceiling, std::int32_t max_marks) {
  constexpr Cost max_path_cost = (Cost {1} << 62) - 1;
  const bool bounded = ceiling < max_path_cost;
  const auto offsets = graph.outgoing_offsets();
  const auto head = graph.edge_destinations();
  const auto cost = graph.edge_costs();
  const PriorityValues priorities {&graph, choice.tie_break, gate.residual};
  const bool score = choice.prefers_score();
  using Distance = std::pair<std::int32_t, Cost>;
  struct Predecessor { EdgeId edge; std::size_t label; };
  struct Label {
    NodeId node;
    Distance distance;
    std::vector<Predecessor> incoming {};
    std::optional<Priority> best {};
    std::int32_t hops {-1};
    EdgeId next {-1};
    std::size_t successor {0};
  };
  using Entry = std::pair<Distance, std::size_t>;
  std::priority_queue<Entry, std::vector<Entry>, std::greater<>> queue;
  std::unordered_map<std::uint64_t, std::size_t> positions;
  auto key = [&](NodeId v, std::int32_t count) {
    return (static_cast<std::uint64_t>(v) << 32) | static_cast<std::uint64_t>(bounded ? count : 0);
  };
  positions.emplace(key(source, 0), 0);
  std::vector<Label> labels {{source, {0, 0}}};
  queue.push({{0, 0}, 0});
  std::vector<std::size_t> order;
  std::optional<Distance> best;
  while (!queue.empty()) {
    const auto [distance, i] = queue.top();
    queue.pop();
    if (best && *best < distance) break;
    if (distance != labels[i].distance) continue;
    order.push_back(i);
    const NodeId u = labels[i].node;
    if (std::binary_search(destinations.begin(), destinations.end(), u)) {
      best = distance;
      labels[i].best = Priority {0, 1, true};
      labels[i].hops = 0;
      continue;
    }
    for (EdgeId e = offsets[static_cast<std::size_t>(u)]; e < offsets[static_cast<std::size_t>(u) + 1]; ++e) {
      const auto ei = static_cast<std::size_t>(e);
      if ((gate.eligibility != nullptr && !gate.eligibility->allows_edge(e)) || gate.residual[ei] < gate.min_residual) continue;
      const Distance next {distance.first + (marks.allows_edge(e) ? 0 : 1), distance.second + cost[ei]};
      if (next.first > max_marks || next.second > ceiling) continue;
      const NodeId v = head[ei];
      const auto [entry, inserted] = positions.try_emplace(key(v, next.first), labels.size());
      if (inserted) labels.push_back({v, next});
      auto& label = labels[entry->second];
      if (label.distance < next) continue;
      if (inserted || next < label.distance) {
        label.distance = next;
        label.incoming.clear();
        queue.push({next, entry->second});
      }
      if (!choice.parallel_edges && !label.incoming.empty() && label.incoming.back().label == i) {
        auto& current = label.incoming.back().edge;
        const int cmp = score ? compare(priorities.of(e), priorities.of(current)) : 0;
        if (cmp > 0 || (cmp == 0 && e < current)) current = e;
      } else {
        label.incoming.push_back({e, i});
      }
    }
  }
  if (!best) throw std::logic_error("marked CSPF: ordinary feasible path not reached");
  // Walk the tight labels backwards. First find the maximum bottleneck, then
  // the shortest path meeting that threshold and the least physical EdgeId sequence.
  if (score) {
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
      const auto& to = labels[*it];
      if (!to.best) continue;
      for (const auto& [e, i] : to.incoming) {
        const auto p = priorities.of(e);
        const auto bottleneck = compare(p, *to.best) < 0 ? p : *to.best;
        auto& from = labels[i].best;
        if (!from || compare(bottleneck, *from) > 0) from = bottleneck;
      }
    }
  }
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const auto& to = labels[*it];
    if (to.hops < 0) continue;
    for (const auto& [e, i] : to.incoming) {
      if (score && compare(priorities.of(e), *labels[0].best) < 0) continue;
      auto& from = labels[i];
      const auto hops = to.hops + 1;
      if (from.hops < 0 || hops < from.hops || (hops == from.hops && e < from.next)) {
        from.hops = hops;
        from.next = e;
        from.successor = *it;
      }
    }
  }
  SearchRoute result {{}, best->second};
  for (std::size_t i = 0; labels[i].next >= 0; i = labels[i].successor) result.edges.push_back(labels[i].next);
  return result;
}

Cost ordinary_ceiling(const std::optional<CostCeiling>& ceiling, Cost baseline) {
  constexpr Cost max_path_cost = (Cost {1} << 62) - 1;
  if (!ceiling) return max_path_cost;
  if (const auto* absolute = std::get_if<AbsoluteCost>(&*ceiling)) return std::min(max_path_cost, absolute->cost);
  const auto& stretch = std::get<CostStretch>(*ceiling);
  const auto denominator = static_cast<std::uint64_t>(stretch.denominator());
  const auto product = mul_u64(static_cast<std::uint64_t>(baseline), static_cast<std::uint64_t>(stretch.numerator()));
  if (!(product < mul_u64(static_cast<std::uint64_t>(max_path_cost), denominator))) return max_path_cost;
  return static_cast<Cost>(div_u128(product, denominator));
}

} // namespace

TunnelSetupResult setup_t1_slot(const Graph& graph, const Eligibility* eligibility,
    NodeId head, std::span<const NodeId> destinations, const DistributedTE& ca, Cost c0,
    Amount width, std::span<const Amount> unreserved, const Eligibility* last_resort) {
  const RouteChoice choice {ca.tie_break, false, ca.parallel_edges};
  TunnelSetupResult t;
  t.requested_bandwidth = width;
  const SearchFilter gate {eligibility, unreserved, std::max(width, ca.min_unreserved_bandwidth)};
  auto found = route_search(graph, gate, choice, head, destinations);
  if (!found.has_value()) {
    t.status = TunnelStatus::InsufficientBandwidth;
  } else if (ca.cost_ceiling.has_value() &&
             (std::holds_alternative<AbsoluteCost>(*ca.cost_ceiling)
                 ? found->cost > std::get<AbsoluteCost>(*ca.cost_ceiling).cost
                 : !stretch_le(found->cost, c0, std::get<CostStretch>(*ca.cost_ceiling).numerator(),
                               std::get<CostStretch>(*ca.cost_ceiling).denominator()))) {
    t.status = TunnelStatus::CostCeilingExceeded;
  } else {
    if (last_resort != nullptr && last_resort->uid() != 0) {
      const auto count = std::count_if(found->edges.begin(), found->edges.end(),
                                       [&](EdgeId e) { return !last_resort->allows_edge(e); });
      if (count != 0) {
        found = marked_route(graph, gate, choice, head, destinations, *last_resort,
                             ordinary_ceiling(ca.cost_ceiling, c0), static_cast<std::int32_t>(count));
      }
    }
    t.edges = std::move(found->edges);
    t.path_cost = found->cost;
  }
  return t;
}

std::vector<std::pair<NodeId, Amount>> design_by_head(std::span<const NodeId> reachable_sources, Amount D) {
  std::vector<std::pair<NodeId, Amount>> out;
  out.reserve(reachable_sources.size());
  const auto H = static_cast<std::int64_t>(reachable_sources.size());
  for (std::int64_t i = 0; i < H; ++i) {
    out.emplace_back(reachable_sources[static_cast<std::size_t>(i)], round_robin_share(D, H, i));
  }
  return out;
}

std::vector<TunnelSetupResult> setup_distributed_te_tunnels(const Graph& graph, const Eligibility* eligibility, std::span<const NodeId> reachable_sources,
                                  std::span<const NodeId> destinations, const DistributedTE& ca, Cost c0, Amount D,
                                  std::vector<Amount> U, const Eligibility* last_resort) {
  const auto H = static_cast<std::int64_t>(reachable_sources.size());
  const std::int64_t N = ca.tunnel_count.per_head;
  std::vector<TunnelSetupResult> out;
  out.reserve(static_cast<std::size_t>(H * N));
  for (std::int64_t j = 0; j < N; ++j) {
    for (std::int64_t i = 0; i < H; ++i) {
      const Amount width = round_robin_share(round_robin_share(D, H, i), N, j);
      auto t = setup_t1_slot(graph, eligibility, reachable_sources[static_cast<std::size_t>(i)],
                            destinations, ca, c0, width, U, last_resort);
      t.roster_index = static_cast<std::int32_t>(i);
      t.local_index = static_cast<std::int32_t>(j);
      for (EdgeId e : t.edges) U[static_cast<std::size_t>(e)] -= width;
      out.push_back(std::move(t));
    }
  }
  return out;
}

} // namespace netgraph::core::detail
