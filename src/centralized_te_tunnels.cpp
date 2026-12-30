/*
  T2 layout: a controller lays the tunnels of all the pairs that it plans together, on one
  remainder V. A pair is one head with its destinations, its own design demand, count, eligibility
  and marks. The pairs come in the order of their turns.

  A layout at given counts goes in rounds. In round j every pair with more than j tunnels lays its
  tunnel j. Its share is RR(design, count, j) whole units. The path is a constrained shortest path:
  over the allowed edges with V >= share, the least (marked edges, cost, headroom price, edges), then
  the smallest EdgeId sequence. If the share fits on no path, the tunnel is planned with the largest
  bandwidth that still has one (the widest path), and it stays down if that is 0. The planned
  bandwidth leaves V at once. A share of 0 uses every allowed edge and takes nothing. A pair with a
  positive design and no planned unit keeps no tunnel at all, so its tunnels of share 0 go down too.

  The headroom price of an edge is floor(2^32 (B - V + w) / B) for a tunnel of w units on capacity B:
  the used fraction after adding it; 2^32 at B = 0 and nothing on an exempt edge. An edge of a path
  adds at most 2^32, so a path stays below 2^63.

  Search: Dijkstra from the destinations backwards on those four numbers as one label, compared
  lexicographically. Each is a sum of nonnegative prices and the last one grows by 1 per edge, so
  labels grow strictly and the walk from the head may take, at each node, the smallest EdgeId whose
  prices close the labels exactly. An edge that leaves a destination is not used: a path stops at the
  first destination that it meets. In batches the queue can use the distance from the head on
  the intact graph as a potential. This changes neither the labels nor the choice of a tight edge.

  A pair repeats its last path without a search if the share is the same and still fits: V only
  falls, so the edges that fit were already fitting then and the least path among them is the same.
  This does not hold for the headroom price, which changes with V.

  A layout after a growth takes what it can from the one before. Both go through the same turns, and
  V is known for both at each of them. A pair whose count has not changed has the same share. If W
  units were planned then, on a path that still has them, the result is the same unless some edge
  has gained room that counts: then a path that was too narrow for W, or for more than W if the
  share did not fit whole, may be open now. For a whole unmarked share a newly wide edge can
  be ruled out if every path through it costs strictly more. With the headroom price, V must
  be the same on all edges.

  Counts "up to": such pairs start at one tunnel. After each layout, every pair below its limit that
  has less planned than its design, or whose tunnels use marked edges, gets one more, and the whole
  layout starts again. If there is no such pair but some pair is still short, the pairs in its way
  grow: those with planned bandwidth on an edge that leaves the set of nodes which the head reaches
  over edges with V >= its smallest share that did not fit. Every step adds a tunnel, so there are at
  most 1 + sum(limit - 1) layouts. The result is the layout with the most planned bandwidth in total,
  then the least on marked edges, then the fewest tunnels, then the earliest.

  Sharing: if some design does not fit in the end, or a claim can go to several pairs, the room is
  first shared among all claims in proportion to what they ask (share_room.cpp), and all of the above
  is done for the shares. So names decide only what cannot be divided.

  Marks: if a pair is short, the same is computed without marks, and that layout wins if it plans
  more in total.

  Amounts: the planned bandwidth of all tunnels is at most the sum of the capacities (each uses an
  edge), below 2^62, and so is the part on marked edges. Headroom sums are 128-bit.
*/
#include <algorithm>
#include <compare>
#include <limits>
#include <memory>
#include <optional>
#include <queue>
#include <stdexcept>
#include <utility>

#include "netgraph/core/detail/graph_access.hpp"
#include "netgraph/core/detail/int128.hpp"
#include "netgraph/core/detail/private_hooks.hpp"
#include "netgraph/core/detail/tunnel_setup.hpp"

namespace netgraph::core::detail {

namespace {

constexpr std::uint64_t kHeadroomScale = std::uint64_t {1} << 32;

struct Label {
  std::int32_t marks {0};
  Cost cost {0};
  std::uint64_t headroom {0};
  std::int32_t hops {0};
  friend auto operator<=>(const Label&, const Label&) = default;
  friend Label operator+(const Label& a, const Label& b) noexcept {
    return {a.marks + b.marks, a.cost + b.cost, a.headroom + b.headroom, a.hops + b.hops};
  }
};

struct FoundPath {
  std::vector<EdgeId> edges {};
  Cost cost {0};
};

std::uint64_t headroom_price(const Graph& g, std::size_t e, Amount left, Amount width) noexcept {
  if (GraphAccess::headroom_exempt(g, e)) return 0;
  const Amount capacity = g.edge_capacity_units()[e];
  if (capacity == 0) return kHeadroomScale;
  return div_u128(mul_u64(static_cast<std::uint64_t>(capacity - left + width), kHeadroomScale),
                  static_cast<std::uint64_t>(capacity));
}

// The searches of one layout. Per-node state is stamped, so a search touches only what it reaches.
class PathSearch {
public:
  PathSearch(const Graph& graph, TunnelDistances distances)
      : g_(graph), labels_(nodes()), widths_(nodes(), 0), seen_(nodes(), 0), done_(nodes(), 0), end_(nodes(), 0),
        distances_(distances) {}

  // Any newly possible path uses some newly wide edge. Equality can win
  // on hop count or EdgeId. Compare by subtraction to avoid adding three costs.
  bool costlier(const TunnelPair& pair, std::size_t e, Cost budget) const {
    if (distances_.empty() || pair.destinations.size() != 1) return false;
    const auto prefix = distances_[index(pair.head)][index(g_.edge_sources()[e])];
    if (prefix > budget) return true;
    budget -= prefix;
    const auto cost = g_.edge_costs()[e];
    return cost > budget ||
           distances_[index(g_.edge_destinations()[e])][index(pair.destinations.front())] > budget - cost;
  }

  // The least path of the pair over the edges with left >= width.
  std::optional<FoundPath> least(const TunnelPair& pair, std::span<const Amount> left, Amount width, bool marks) {
    start(pair);
    // Reverse A*: the physical distance from the head is consistent
    // under cuts. On a tight edge even equal queue costs put the shorter
    // suffix first by hop count. Reconstruction uses the original labels.
    const bool directed = !distances_.empty() && !marks && !pair.prefer_headroom;
    const auto key = [&](Label label, NodeId u) {
      // A simple path costs < 2^62, an unreachable prefix is capped at 2^62.
      if (directed) label.cost += distances_[index(pair.head)][index(u)];
      return label;
    };
    using Entry = std::pair<Label, NodeId>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> queue;
    for (NodeId d : pair.destinations) {
      if (!mark_seen(d)) continue;
      labels_[index(d)] = {};
      queue.push({key({}, d), d});
    }
    const auto price = [&](EdgeId e) {
      const auto i = static_cast<std::size_t>(e);
      return Label {marks && !pair.last_resort->allows_edge(e) ? 1 : 0, g_.edge_costs()[i],
                    pair.prefer_headroom ? headroom_price(g_, i, left[i], width) : 0, 1};
    };
    while (!queue.empty()) {
      const auto v = queue.top().second;
      queue.pop();
      if (done_[index(v)] == turn_) continue;
      const auto label = labels_[index(v)];
      done_[index(v)] = turn_;
      if (v == pair.head) break;
      for_edges_into(pair, v, [&](EdgeId e, NodeId u) {
        if (left[static_cast<std::size_t>(e)] < width || done_[index(u)] == turn_) return;
        const auto next = label + price(e);
        if (!mark_seen(u) && !(next < labels_[index(u)])) return;
        labels_[index(u)] = next;
        queue.push({key(next, u), u});
      });
    }
    if (done_[index(pair.head)] != turn_) return std::nullopt;
    FoundPath path {{}, labels_[index(pair.head)].cost};
    const auto out = g_.outgoing_offsets();
    const auto ends = g_.edge_destinations();
    for (NodeId u = pair.head; end_[index(u)] != turn_;) {
      EdgeId e = out[index(u)];
      for (;; ++e) {
        if (e == out[index(u) + 1]) throw std::logic_error("T2: the walk found no edge of a least path");
        const auto i = static_cast<std::size_t>(e);
        const NodeId v = ends[i];
        if (left[i] >= width && done_[index(v)] == turn_ && allowed(pair, e) &&
            labels_[index(v)] + price(e) == labels_[index(u)]) break;
      }
      path.edges.push_back(e);
      u = ends[static_cast<std::size_t>(e)];
    }
    return path;
  }

  // The largest bandwidth that one path of the pair has.
  Amount widest(const TunnelPair& pair, std::span<const Amount> left) {
    start(pair);
    std::priority_queue<std::pair<Amount, NodeId>> queue;
    for (NodeId d : pair.destinations) {
      if (mark_seen(d)) queue.push({widths_[index(d)] = std::numeric_limits<Amount>::max(), d});
    }
    while (!queue.empty()) {
      const auto [width, v] = queue.top();
      queue.pop();
      if (v == pair.head) return width;
      if (done_[index(v)] == turn_) continue;
      done_[index(v)] = turn_;
      for_edges_into(pair, v, [&](EdgeId e, NodeId u) {
        const Amount next = std::min(width, left[static_cast<std::size_t>(e)]);
        if (next == 0 || done_[index(u)] == turn_) return;
        if (!mark_seen(u) && next <= widths_[index(u)]) return;
        widths_[index(u)] = next;
        queue.push({next, u});
      });
    }
    return 0;
  }

  // Mark the edges that leave the nodes which the head reaches over edges with left >= width.
  void mark_blocking(const TunnelPair& pair, std::span<const Amount> left, Amount width, std::vector<std::uint8_t>& blocking) {
    start(pair);
    const auto out = g_.outgoing_offsets();
    const auto ends = g_.edge_destinations();
    std::vector<NodeId> reached {pair.head};
    mark_seen(pair.head);
    const auto each = [&](NodeId u, auto visit) {
      if (end_[index(u)] == turn_) return;
      for (EdgeId e = out[index(u)]; e < out[index(u) + 1]; ++e) {
        const NodeId v = ends[static_cast<std::size_t>(e)];
        if (allowed(pair, e)) visit(e, v);
      }
    };
    for (std::size_t i = 0; i < reached.size(); ++i) {
      each(reached[i], [&](EdgeId e, NodeId v) {
        if (left[static_cast<std::size_t>(e)] >= width && mark_seen(v)) reached.push_back(v);
      });
    }
    for (NodeId u : reached) {
      each(u, [&](EdgeId e, NodeId v) {
        if (seen_[index(v)] != turn_) blocking[static_cast<std::size_t>(e)] = 1;
      });
    }
  }

private:
  static std::size_t index(NodeId v) noexcept { return static_cast<std::size_t>(v); }
  [[nodiscard]] std::size_t nodes() const noexcept { return static_cast<std::size_t>(g_.num_nodes()); }

  void start(const TunnelPair& pair) {
    ++turn_;
    for (NodeId d : pair.destinations) end_[index(d)] = turn_;
  }

  // Whether this is the first time that this search meets the node.
  bool mark_seen(NodeId v) noexcept { return std::exchange(seen_[index(v)], turn_) != turn_; }

  [[nodiscard]] static bool allowed(const TunnelPair& pair, EdgeId e) {
    return pair.eligibility == nullptr || pair.eligibility->allows_edge(e);
  }

  template <class Visit>
  void for_edges_into(const TunnelPair& pair, NodeId v, Visit visit) const {
    const auto offsets = g_.incoming_offsets();
    const auto edges = g_.incoming_edges();
    const auto sources = g_.edge_sources();
    for (auto s = offsets[index(v)]; s < offsets[index(v) + 1]; ++s) {
      const EdgeId e = edges[static_cast<std::size_t>(s)];
      const NodeId u = sources[static_cast<std::size_t>(e)];
      if (end_[index(u)] != turn_ && allowed(pair, e)) visit(e, u);
    }
  }

  const Graph& g_;
  std::uint64_t turn_ {0};
  std::vector<Label> labels_;
  std::vector<Amount> widths_;
  std::vector<std::uint64_t> seen_, done_, end_;
  TunnelDistances distances_;
};

// What a layout leaves open for one pair.
struct Shortage {
  bool short_of_design {false};
  bool uses_marks {false};
  Amount smallest_missing {0};  // the smallest share that did not fit whole
};

struct Attempt {
  T2Layout layout {};
  std::vector<Shortage> shortages {};
  Amount planned {0};
  Amount marked {0};
  std::int64_t tunnels {0};

  [[nodiscard]] bool better_than(const Attempt& other) const noexcept {
    if (planned != other.planned) return planned > other.planned;
    if (marked != other.marked) return marked < other.marked;
    return tunnels < other.tunnels;
  }
};

// A share as an Amount; 2^62 stands for every larger or unlimited one and fits on no edge.
Amount share_of(const TunnelPair& pair, std::int64_t count, std::int64_t j) noexcept {
  if (!pair.design) return kDomainLimit;
  const auto share = design_share(*pair.design, static_cast<std::uint64_t>(count), static_cast<std::uint64_t>(j));
  return share < wide_units(kDomainLimit) ? static_cast<Amount>(share.lo) : kDomainLimit;
}

// Follow the layout before growth or before a failure beside the new one.
class Earlier {
public:
  Earlier(const EarlierLayout* earlier, std::span<const Amount> free)
      : layout_(earlier ? &earlier->layout : nullptr) {
    if (!earlier) return;
    left_.assign(earlier->free.begin(), earlier->free.end());
    listed_.assign(free.size(), 0);
    for (std::size_t e = 0; e < free.size(); ++e) {
      if (left_[e] != free[e]) note(static_cast<EdgeId>(e));
    }
  }

  // The tunnel j of pair i if the search for it would give the same again, else nullptr.
  const TunnelSetupResult* same(const TunnelPair& pair, std::size_t i, std::int64_t j, std::int64_t count, Amount share,
                                std::span<const Amount> left, const PathSearch& search, bool marks) {
    if (layout_ == nullptr) return nullptr;
    const auto& layout = layout_->pairs[i];
    if (std::ssize(layout.tunnels) != count) return nullptr;
    const auto& old = layout.tunnels[static_cast<std::size_t>(j)];
    // The tunnels of share 0 lose their paths if the pair has no planned unit.
    if (share == 0 && old.edges.empty()) return nullptr;
    const Amount width = old.planned;
    const Amount enough = width < share ? width + 1 : width;
    for (std::size_t k = 0; k < changed_.size();) {
      const auto e = static_cast<std::size_t>(changed_[k]);
      if (left[e] == left_[e]) {
        listed_[e] = 0;
        changed_[k] = changed_.back();
        changed_.pop_back();
        continue;
      }
      if (pair.prefer_headroom) return nullptr;
      if (left_[e] < enough && left[e] >= width && left[e] > left_[e]) {
        if (marks || width == 0 || width != share || !search.costlier(pair, e, old.path_cost)) return nullptr;
      }
      ++k;
    }
    // A cut can remove even an edge used at width zero. Any newly wide edge
    // is too costly. Price changes under headroom were excluded above.
    const bool fits = std::ranges::all_of(old.edges, [&](EdgeId e) {
      return (!pair.eligibility || pair.eligibility->allows_edge(e)) && left[static_cast<std::size_t>(e)] >= width;
    });
    return fits ? &old : nullptr;
  }

  // Both layouts have had turn j of pair i, and the new one planned this tunnel.
  void advance(std::size_t i, std::int64_t j, const TunnelSetupResult& planned) {
    if (layout_ == nullptr) return;
    for (EdgeId e : planned.edges) note(e);
    const auto& tunnels = layout_->pairs[i].tunnels;
    if (j >= std::ssize(tunnels)) return;
    const auto& old = tunnels[static_cast<std::size_t>(j)];
    for (EdgeId e : old.edges) note(e);
    for (EdgeId e : old.edges) left_[static_cast<std::size_t>(e)] -= old.planned;
  }

private:
  void note(EdgeId e) {
    if (std::exchange(listed_[static_cast<std::size_t>(e)], 1) == 0) changed_.push_back(e);
  }

  const T2Layout* layout_;
  std::vector<Amount> left_;
  std::vector<EdgeId> changed_;  // every edge on which the two may leave different room
  std::vector<std::uint8_t> listed_;
};

Attempt lay(const Graph& g, PathSearch& search, std::span<const TunnelPair> pairs, std::span<const Amount> free,
            std::span<const std::int64_t> counts, bool marks, const EarlierLayout* previous) {
  Attempt out;
  auto& left = out.layout.left;
  left.assign(free.begin(), free.end());
  out.layout.pairs.resize(pairs.size());
  out.shortages.resize(pairs.size());
  // What the last search of a pair found: the share and slot whose path it may repeat.
  struct Last {
    Amount share {-1};
    std::size_t slot {0};
    bool shrunk {false};
  };
  std::vector<Last> last(pairs.size());
  Earlier earlier(previous, free);
  std::int64_t rounds = 0;
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    out.layout.pairs[i].tunnels.reserve(static_cast<std::size_t>(counts[i]));
    rounds = std::max(rounds, counts[i]);
    out.tunnels += counts[i];
  }
  const auto fits = [&](const std::vector<EdgeId>& edges, Amount width) {
    return std::ranges::all_of(edges, [&](EdgeId e) { return left[static_cast<std::size_t>(e)] >= width; });
  };
  for (std::int64_t j = 0; j < rounds; ++j) {
    for (std::size_t i = 0; i < pairs.size(); ++i) {
      if (j >= counts[i]) continue;
      const auto& pair = pairs[i];
      const bool pair_marks = marks && pair.last_resort != nullptr;
      auto& to = out.layout.pairs[i];
      auto& before = last[i];
      const Amount share = share_of(pair, counts[i], j);
      TunnelSetupResult t;
      t.local_index = static_cast<std::int32_t>(j);
      t.planned = share;
      if (share == 0 && pair.rationed) {
        t.status = TunnelStatus::InsufficientBandwidth;
        to.tunnels.push_back(std::move(t));
        continue;
      }
      std::optional<FoundPath> path;
      const bool same = before.share == share;
      if (same && !before.shrunk && !pair.prefer_headroom && fits(to.tunnels[before.slot].edges, share)) {
        const auto& old = to.tunnels[before.slot];
        path = FoundPath {old.edges, old.path_cost};
      } else if (const auto* old = earlier.same(pair, i, j, counts[i], share, left, search, pair_marks)) {
#if NETGRAPH_CORE_PRIVATE_HOOKS
        earlier_turns.fetch_add(1, std::memory_order_relaxed);
#endif
        t.planned = old->planned;
        if (old->status != TunnelStatus::InsufficientBandwidth) path = FoundPath {old->edges, old->path_cost};
        before.shrunk = !path || t.planned < share;
      } else {
        // A share that did not fit before does not fit now.
        if (!(same && before.shrunk)) path = search.least(pair, left, share, pair_marks);
        before.shrunk = !path;
        if (!path && share > 0) {
          t.planned = search.widest(pair, left);
          if (t.planned > 0) path = search.least(pair, left, t.planned, pair_marks);
        }
      }
      before.share = share;
      before.slot = to.tunnels.size();
      if (!path) {
        t.planned = 0;
        t.status = TunnelStatus::InsufficientBandwidth;
      } else {
        for (EdgeId e : path->edges) {
          const auto at = static_cast<std::size_t>(e);
          if (pair.prefer_headroom) to.headroom_penalty = add(to.headroom_penalty, {0, headroom_price(g, at, left[at], t.planned)});
          left[at] -= t.planned;
          if (pair_marks && t.planned > 0 && !pair.last_resort->allows_edge(e)) {
            out.marked += t.planned;
            out.shortages[i].uses_marks = true;
          }
        }
        t.edges = std::move(path->edges);
        t.path_cost = path->cost;
      }
      if (t.planned < share) {
        auto& open = out.shortages[i];
        open.smallest_missing = open.short_of_design ? std::min(open.smallest_missing, share) : share;
        open.short_of_design = true;
      }
      to.planned += t.planned;
      earlier.advance(i, j, t);
      to.tunnels.push_back(std::move(t));
    }
  }
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    auto& to = out.layout.pairs[i];
    out.planned += to.planned;
    if (to.planned > 0 || !out.shortages[i].short_of_design) continue;
    to.headroom_penalty = {};
    for (auto& t : to.tunnels) {
      t.status = TunnelStatus::InsufficientBandwidth;
      t.edges.clear();
      t.path_cost = 0;
    }
  }
  return out;
}

Attempt grow(const Graph& g, PathSearch& search, std::span<const TunnelPair> pairs, std::span<const Amount> free, bool marks,
             const EarlierLayout* initial = nullptr) {
  std::vector<std::int64_t> counts;
  counts.reserve(pairs.size());
  for (const auto& pair : pairs) counts.push_back(pair.count.up_to ? 1 : pair.count.per_head);
  const auto can_grow = [&](std::size_t i) { return pairs[i].count.up_to && counts[i] < pairs[i].count.per_head; };
  std::shared_ptr<Attempt> best, previous;
  std::vector<std::uint8_t> blocking;
  for (;;) {
    std::optional<EarlierLayout> prior;
    if (previous) prior.emplace(EarlierLayout {previous->layout, free});
    auto attempt = std::make_shared<Attempt>(lay(g, search, pairs, free, counts, marks, prior ? &*prior : initial));
    std::vector<std::size_t> growing;
    bool short_of_design = false;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
      const auto& open = attempt->shortages[i];
      short_of_design |= open.short_of_design;
      if ((open.short_of_design || open.uses_marks) && can_grow(i)) growing.push_back(i);
    }
    if (growing.empty() && short_of_design) {
      blocking.assign(static_cast<std::size_t>(g.num_edges()), 0);
      for (std::size_t i = 0; i < pairs.size(); ++i) {
        const auto& open = attempt->shortages[i];
        if (open.short_of_design) search.mark_blocking(pairs[i], attempt->layout.left, open.smallest_missing, blocking);
      }
      for (std::size_t i = 0; i < pairs.size(); ++i) {
        if (can_grow(i) && std::ranges::any_of(attempt->layout.pairs[i].tunnels, [&](const TunnelSetupResult& t) {
              return t.planned > 0 && std::ranges::any_of(t.edges, [&](EdgeId e) { return blocking[static_cast<std::size_t>(e)] != 0; });
            })) growing.push_back(i);
      }
    }
    if (!best || attempt->better_than(*best)) best = attempt;
    if (growing.empty()) return std::move(*best);
    for (std::size_t i : growing) ++counts[i];
    previous = std::move(attempt);
  }
}

} // namespace

// Some node cannot send or receive what the pairs ask of it, so no layout holds every design.
static bool exceeds_a_node(const Graph& g, std::span<const TunnelPair> pairs, std::span<const Amount> free) {
  const auto n = static_cast<std::size_t>(g.num_nodes());
  std::vector<U128> out(n), in(n), asked_out(n), asked_in(n);
  for (std::size_t e = 0; e < free.size(); ++e) {
    auto& from = out[static_cast<std::size_t>(g.edge_sources()[e])];
    auto& to = in[static_cast<std::size_t>(g.edge_destinations()[e])];
    from = add(from, wide_units(free[e]));
    to = add(to, wide_units(free[e]));
  }
  for (const auto& pair : pairs) {
    if (!pair.design) return false;
    auto& from = asked_out[static_cast<std::size_t>(pair.head)];
    from = add(from, *pair.design);
    if (pair.destinations.size() != 1) continue;
    auto& to = asked_in[static_cast<std::size_t>(pair.destinations.front())];
    to = add(to, *pair.design);
  }
  for (std::size_t v = 0; v < n; ++v) if (asked_out[v] > out[v] || asked_in[v] > in[v]) return true;
  return false;
}

T2Layout t2_layout(const Graph& g, std::span<const TunnelPair> pairs, std::span<const Amount> free,
                   const EarlierLayout* earlier, TunnelDistances distances, std::span<const RoomClaim> choices) {
  if (pairs.empty()) return {{}, {free.begin(), free.end()}};
  PathSearch search(g, distances);
  const bool marks = std::ranges::any_of(pairs, [](const TunnelPair& p) { return p.last_resort != nullptr; });
  const auto choose = [&](std::span<const TunnelPair> laid, const EarlierLayout* before) {
    auto chosen = grow(g, search, laid, free, marks, before);
    if (marks && std::ranges::any_of(chosen.shortages, &Shortage::short_of_design)) {
      auto ordinary = grow(g, search, laid, free, false);
      if (ordinary.planned > chosen.planned) chosen = std::move(ordinary);
    }
    return chosen;
  };
  if (choices.empty() && !exceeds_a_node(g, pairs, free)) {
    auto chosen = choose(pairs, earlier);
    if (std::ranges::none_of(chosen.shortages, &Shortage::short_of_design) ||
        std::ranges::any_of(pairs, [](const TunnelPair& p) { return !p.design; })) return std::move(chosen.layout);
  }
  std::vector<RoomClaim> claims;
  claims.reserve(pairs.size() + choices.size());
  for (std::size_t i = 0; i < pairs.size(); ++i) claims.push_back({*pairs[i].design, {i}});
  claims.insert(claims.end(), choices.begin(), choices.end());
  auto shares = share_room(g, pairs, free, claims);
  std::vector<TunnelPair> rationed(pairs.begin(), pairs.end());
  std::vector<std::uint8_t> less(pairs.size(), 0);
  for (auto& pair : rationed) pair.design = U128 {};
  for (std::size_t c = 0; c < claims.size(); ++c) {
    U128 sum {};
    for (std::size_t k = 0; k < claims[c].pairs.size(); ++k) {
      auto& design = *rationed[claims[c].pairs[k]].design;
      design = add(design, wide_units(shares.units[c][k]));
      sum = add(sum, wide_units(shares.units[c][k]));
    }
    if (sum > claims[c].ask) throw std::logic_error("shares of the room exceed what a claim asks");
    if (sum < claims[c].ask) for (auto i : claims[c].pairs) less[i] = 1;
  }
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    rationed[i].rationed = less[i] != 0 && (shares.closed[i] != 0 || *rationed[i].design > U128 {});
  }
  auto layout = choose(rationed, nullptr).layout;
  layout.shares = std::move(shares);
  return layout;
}

} // namespace netgraph::core::detail
