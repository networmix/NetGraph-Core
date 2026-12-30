/*
  Shares of a controller's room, before any tunnel is laid.

  Every claim grows at a rate in proportion to what it asks, all from the same moment. A claim takes
  its cheapest open way, by marked edges and then by cost, to any of its pairs. Ways of one cost
  share it equally: pairs first, and then the least paths of a pair, which are also least in edges,
  at every node. An edge that is full closes for all claims, and those that used it go on over their
  next way. A pair takes no more than its tunnels can carry over its widest path. A claim ends with
  its whole ask or when no way is left.

  Growth is exact in integers. A claim that divides over n pairs grows by one integer part at each,
  its rate divided by n and rounded down, and the edges are charged with these same parts. So the share
  of a claim in all is the sum of its parts, also on an edge before they divide, and it never exceeds
  the ask. Inside a pair, a part that divides at a node is rounded up, so edges are not overfilled.

  Then whole units, which are rounded in one place. Every share in all is raised by 2^-12 of a unit,
  in equal amounts at the pairs that it uses, and then rounded down, in all and at every pair. So the
  whole parts at the pairs never add up to more than the whole part in all, and this never to more than
  the ask. The claim takes units until it has the whole part in all, and last the unit that it had
  begun, if a path has room for it. At a pair it never has more than one unit above the whole part.

  What a pair has above its whole part is taken back from the ways taken last. A claim takes the next
  unit at the pair where it is furthest below its share, or at such a pair of the last way if it had its
  whole ask. Turns go as in priority_turns.hpp, first the claims that had their whole ask. If no pair
  that is owed a unit has room, one unit of another claim can move out of the way, to a pair where that
  claim is below its share too. If that does not help either, only parts of units are left there. The
  claim keeps its share, and a tunnel may be planned smaller. The rest of an edge counts as a unit from
  2^-12 below it. This only chooses among ways and never changes a sum. So names decide about one unit
  of a claim in all, and about one at each of its pairs.

  Sizes: the level runs from 0 to 2^L, and one unit is 2^(22 + L), with L = 105 - T if all claims
  together ask less than 2^T, and 60 at most. Between two events, a claim loses less than ask / 2^L to
  the rounding of the level, and a part less than 2^-22 of a unit. For asks up to 10^12 that come to
  2^50 or less together, both stay far below 2^-12 of a unit.
*/
#include <algorithm>
#include <memory>
#include <optional>
#include <queue>
#include <tuple>
#include <utility>
#include <vector>

#include "netgraph/core/detail/graph_access.hpp"
#include "netgraph/core/detail/int128.hpp"
#include "netgraph/core/detail/priority_turns.hpp"
#include "netgraph/core/detail/tunnel_setup.hpp"

namespace netgraph::core::detail {
namespace {

constexpr int kRateBits = 22;  // of a unit for each ask of one, at the full level

constexpr std::size_t at(std::int64_t i) noexcept { return static_cast<std::size_t>(i); }

U128 times(U128 a, std::uint64_t b) noexcept { return add(mul_u64(a.lo, b), {a.hi * b, 0}); }
U128 shr(U128 v, int k) noexcept {
  if (k == 0) return v;
  if (k >= 64) return {0, v.hi >> (k - 64)};
  return {v.hi >> k, (v.lo >> k) | (v.hi << (64 - k))};
}
U128 part_up(U128 whole, std::size_t n) noexcept { return divmod_wide(add(whole, {0, n - 1}), n).first; }

struct Label {
  std::int64_t marks {0};
  Cost cost {0};
  std::int64_t hops {0};
  friend auto operator<=>(const Label&, const Label&) = default;
};

// The searches of all pairs with one head, mask and marks.
class Fan {
public:
  Fan(const Graph& g, const TunnelPair& pair)
      : g_(g), head_(pair.head), mask_(pair.eligibility), marks_(pair.last_resort), label_(at(g.num_nodes())),
        rank_(at(g.num_nodes()), -1), goal_(at(g.num_nodes()), 0), seen_(at(g.num_nodes()), 0),
        flow_(at(g.num_nodes())) {}

  [[nodiscard]] bool serves(const TunnelPair& p) const noexcept {
    return p.head == head_ && p.eligibility == mask_ && p.last_resort == marks_;
  }
  void expect(const TunnelPair& pair) {
    for (NodeId d : pair.destinations) goals_ += std::exchange(goal_[at(d)], 1) == 0;
  }

  // Largest bandwidth of one path from the head to every node.
  std::vector<Amount> widest(std::span<const Amount> free) const {
    std::vector<Amount> width(at(g_.num_nodes()), 0);
    std::vector<std::uint8_t> done(width.size(), 0);
    std::priority_queue<std::pair<Amount, NodeId>> queue;
    width[at(head_)] = kDomainLimit;
    queue.push({kDomainLimit, head_});
    while (!queue.empty()) {
      const auto [w, u] = queue.top();
      queue.pop();
      if (std::exchange(done[at(u)], 1) != 0) continue;
      each_out(u, [&](EdgeId e, NodeId v) {
        const auto next = std::min(w, free[at(e)]);
        if (next > width[at(v)]) queue.push({width[at(v)] = next, v});
      });
    }
    return width;
  }

  template <class Open>
  void search(Open open) {
    for (NodeId u : order_) rank_[at(u)] = -1;
    order_.clear();
    ++turn_;
    using Entry = std::pair<Label, NodeId>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> queue;
    seen_[at(head_)] = turn_;
    label_[at(head_)] = {};
    queue.push({{}, head_});
    for (auto left = goals_; !queue.empty() && left != 0;) {
      const auto u = queue.top().second;
      queue.pop();
      if (rank_[at(u)] >= 0) continue;
      rank_[at(u)] = std::ssize(order_);
      order_.push_back(u);
      left -= goal_[at(u)];
      each_out(u, [&](EdgeId e, NodeId v) {
        if (rank_[at(v)] >= 0 || !open(e)) return;
        const auto next = through(u, e);
        if (seen_[at(v)] == turn_ && !(next < label_[at(v)])) return;
        seen_[at(v)] = turn_;
        label_[at(v)] = next;
        queue.push({next, v});
      });
    }
  }

  // The label of the nearest destination, or null.
  [[nodiscard]] const Label* reach(const TunnelPair& pair) const {
    const Label* best = nullptr;
    for (NodeId d : pair.destinations) {
      if (rank_[at(d)] >= 0 && (best == nullptr || label_[at(d)] < *best)) best = &label_[at(d)];
    }
    return best;
  }

  // Split `whole` over the least paths of the pair, equally at every node and rounded up.
  template <class Open, class Use>
  void split(const TunnelPair& pair, Open open, U128 whole, Use use) {
    const auto nodes = on_way(pair, open);
    flow_[at(head_)] = whole;
    for (NodeId u : nodes) {
      const auto flow = std::exchange(flow_[at(u)], U128 {});
      std::size_t ways = 0;
      each_least(u, open, [&](EdgeId, NodeId) { ++ways; });
      if (ways == 0) continue;
      const auto part = part_up(flow, ways);
      each_least(u, open, [&](EdgeId e, NodeId v) {
        use(e, part);
        const auto sum = add(flow_[at(v)], part);
        flow_[at(v)] = sum > whole ? whole : sum;
      });
    }
  }

  // The first of the least paths by EdgeId.
  template <class Open, class Use>
  void first(const TunnelPair& pair, Open open, Use use) {
    const auto nodes = on_way(pair, open);
    for (NodeId u = head_;;) {
      NodeId next = -1;
      each_least(u, open, [&](EdgeId e, NodeId v) {
        if (next >= 0) return;
        use(e);
        next = v;
      });
      if (next < 0) return;
      u = next;
    }
  }

private:
  [[nodiscard]] Label through(NodeId u, EdgeId e) const {
    const auto& l = label_[at(u)];
    return {l.marks + (marks_ != nullptr && !marks_->allows_edge(e) ? 1 : 0), l.cost + g_.edge_costs()[at(e)], l.hops + 1};
  }
  template <class Visit>
  void each_out(NodeId u, Visit visit) const {
    const auto out = g_.outgoing_offsets();
    const auto ends = g_.edge_destinations();
    for (EdgeId e = out[at(u)]; e < out[at(u) + 1]; ++e) {
      if (mask_ == nullptr || mask_->allows_edge(e)) visit(e, ends[at(e)]);
    }
  }
  // The edges of least paths out of a node that on_way has marked.
  template <class Open, class Visit>
  void each_least(NodeId u, Open open, Visit visit) const {
    if (end_ == label_[at(u)] || label_[at(u)] > end_) return;
    each_out(u, [&](EdgeId e, NodeId v) {
      if (seen_[at(v)] == turn_ && rank_[at(v)] >= 0 && open(e) && through(u, e) == label_[at(v)]) visit(e, v);
    });
  }
  // The nodes on least paths of the pair, in the order of the search.
  template <class Open>
  std::vector<NodeId> on_way(const TunnelPair& pair, Open open) {
    end_ = *reach(pair);
    ++turn_;
    std::vector<NodeId> nodes;
    const auto meet = [&](NodeId v) {
      if (std::exchange(seen_[at(v)], turn_) != turn_) nodes.push_back(v);
    };
    for (NodeId d : pair.destinations) if (rank_[at(d)] >= 0 && label_[at(d)] == end_) meet(d);
    const auto offsets = g_.incoming_offsets();
    for (std::size_t i = 0; i < nodes.size(); ++i) {
      const auto v = nodes[i];
      for (auto s = offsets[at(v)]; s < offsets[at(v) + 1]; ++s) {
        const EdgeId e = g_.incoming_edges()[at(s)];
        const NodeId u = g_.edge_sources()[at(e)];
        if (rank_[at(u)] >= 0 && (mask_ == nullptr || mask_->allows_edge(e)) && open(e) && through(u, e) == label_[at(v)]) meet(u);
      }
    }
    std::ranges::sort(nodes, {}, [&](NodeId v) { return rank_[at(v)]; });
    return nodes;
  }

  const Graph& g_;
  NodeId head_;
  const Eligibility* mask_;
  const Eligibility* marks_;
  std::size_t goals_ {0};
  std::uint64_t turn_ {0};
  Label end_ {};
  std::vector<Label> label_;
  std::vector<std::int64_t> rank_;
  std::vector<std::uint8_t> goal_;
  std::vector<std::uint64_t> seen_;
  std::vector<U128> flow_;
  std::vector<NodeId> order_ {};
};

// How a claim grows with one step of the level: its part in each pair, and in all that this part uses.
struct Way {
  struct Use {
    std::size_t resource;
    U128 part;
  };
  struct Branch {
    std::size_t option;
    U128 part;
    std::vector<Use> uses {};
  };
  std::vector<Branch> branches {};
};

struct Growth {
  std::shared_ptr<const Way> way {};
  std::vector<U128> given {};  // by option
  std::vector<std::pair<std::uint64_t, std::shared_ptr<const Way>>> past {};
};

} // namespace

RoomShares share_room(const Graph& g, std::span<const TunnelPair> pairs, std::span<const Amount> free,
                      std::span<const RoomClaim> claims) {
  const auto E = free.size();
  U128 total {};
  for (const auto& claim : claims) total = add(total, claim.ask);
  const int levels = std::min(60, 105 - bits(total)), shift = kRateBits + levels;
  const std::uint64_t full = std::uint64_t {1} << levels;
  const auto whole_of = [&](U128 v) { return static_cast<Amount>(shr(v, shift).lo); };
  const U128 unit = shl({0, 1}, shift), nearly = shr(unit, 12), noise = shr(unit, 16);

  RoomShares out;
  std::vector<Fan> fans;
  std::vector<std::size_t> fan(pairs.size());
  for (std::size_t p = 0; p < pairs.size(); ++p) {
    auto found = std::ranges::find_if(fans, [&](const Fan& f) { return f.serves(pairs[p]); });
    fan[p] = static_cast<std::size_t>(found - fans.begin());
    if (found == fans.end()) fans.emplace_back(g, pairs[p]);
    fans[fan[p]].expect(pairs[p]);
  }

  // The room of every edge, then what the tunnels of every pair can carry.
  std::vector<U128> room(E + pairs.size());
  const auto set_room = [&](std::size_t r, U128 units) { room[r] = shl(std::min(units, total, [](U128 a, U128 b) { return a < b; }), shift); };
  for (std::size_t e = 0; e < E; ++e) set_room(e, wide_units(free[e]));
  std::vector<std::vector<Amount>> widths;
  widths.reserve(fans.size());
  for (const auto& f : fans) widths.push_back(f.widest(free));
  for (std::size_t p = 0; p < pairs.size(); ++p) {
    Amount width = 0;
    for (NodeId d : pairs[p].destinations) width = std::max(width, widths[fan[p]][at(d)]);
    out.closed.push_back(width == 0);
    set_room(E + p, times(wide_units(width), static_cast<std::uint64_t>(pairs[p].count.per_head)));
  }
  std::vector<std::uint8_t> open(room.size());
  for (std::size_t r = 0; r < room.size(); ++r) open[r] = room[r] > U128 {};
  std::vector<U128> rate(room.size());
  std::vector<std::uint64_t> searched(fans.size(), 0);
  std::uint64_t version = 1;
  const auto is_open = [&](EdgeId e) { return open[at(e)] != 0; };

  // The cheapest open way of a claim, and the options that it leads to.
  const auto cheapest = [&](const RoomClaim& claim, auto usable, auto look) {
    std::vector<std::size_t> best;
    std::pair<std::int64_t, Cost> price {};
    for (std::size_t k = 0; k < claim.pairs.size(); ++k) {
      const auto p = claim.pairs[k];
      if (!usable(k)) continue;
      look(fan[p]);
      const auto* label = fans[fan[p]].reach(pairs[p]);
      if (label == nullptr) continue;
      const std::pair next {label->marks, label->cost};
      if (best.empty() || next < price) {
        best.clear();
        price = next;
      }
      if (next == price) best.push_back(k);
    }
    return best;
  };
  const auto way_of = [&](const RoomClaim& claim) -> std::shared_ptr<const Way> {
    const auto options = cheapest(claim, [&](std::size_t k) { return open[E + claim.pairs[k]] != 0; }, [&](std::size_t f) {
      if (std::exchange(searched[f], version) != version) fans[f].search(is_open);
    });
    if (options.empty()) return nullptr;
    auto way = std::make_shared<Way>();
    for (auto k : options) {
      const auto p = claim.pairs[k];
      auto& branch = way->branches.emplace_back(k, divmod_wide(shl(claim.ask, kRateBits), options.size()).first);
      branch.uses.push_back({E + p, branch.part});
      fans[fan[p]].split(pairs[p], is_open, branch.part, [&](EdgeId e, U128 part) { branch.uses.push_back({at(e), part}); });
    }
    return way;
  };
  std::vector<Growth> growth(claims.size());
  std::vector<std::size_t> live;
  const auto start = [&](std::size_t c) {
    auto& own = growth[c];
    own.way = way_of(claims[c]);
    if (!own.way) return false;
    for (const auto& b : own.way->branches) for (const auto& u : b.uses) rate[u.resource] = add(rate[u.resource], u.part);
    return true;
  };
  for (std::size_t c = 0; c < claims.size(); ++c) {
    growth[c].given.resize(claims[c].pairs.size());
    if (claims[c].ask > U128 {} && start(c)) live.push_back(c);
  }
  U128 widest {};
  for (const auto& claim : claims) widest = std::max(widest, shl(claim.ask, kRateBits), [](U128 a, U128 b) { return a < b; });
  std::vector<std::uint8_t> hit(room.size(), 0);
  for (std::uint64_t level = 0; !live.empty();) {
    auto step = full - level;
    for (std::size_t r = 0; r < room.size(); ++r) {
      if (rate[r] > U128 {} && times(rate[r], step) > room[r]) step = div_u128(room[r], rate[r]);
    }
    level += step;
    for (std::size_t r = 0; step != 0 && r < room.size(); ++r) {
      if (rate[r] > U128 {}) room[r] = sub(room[r], times(rate[r], step));
    }
    for (std::size_t c : live) {
      auto& own = growth[c];
      if (step == 0) break;
      own.past.emplace_back(step, own.way);
      for (const auto& b : own.way->branches) own.given[b.option] = add(own.given[b.option], times(b.part, step));
    }
    if (times(widest, full - level) < noise) break;  // the claims that are left have their whole ask
    std::ranges::fill(hit, 0);
    for (std::size_t r = 0; r < room.size(); ++r) {
      if (rate[r] > U128 {} && (room[r] < noise || room[r] < times(rate[r], 4))) {
        hit[r] = 1;
        open[r] = 0;
      }
    }
    ++version;
    std::erase_if(live, [&](std::size_t c) {
      const auto& own = growth[c];
      const bool blocked = std::ranges::any_of(own.way->branches, [&](const Way::Branch& b) {
        return std::ranges::any_of(b.uses, [&](const Way::Use& u) { return hit[u.resource] != 0; });
      });
      if (!blocked) return false;
      for (const auto& b : own.way->branches) for (const auto& u : b.uses) rate[u.resource] = sub(rate[u.resource], u.part);
      return !start(c);
    });
  }

  // Whole units: rounded here, and only here.
  struct Turn {
    Amount units;
    std::size_t claim;
    Amount limit;
  };
  const auto ask_of = [&](std::size_t c) {
    return claims[c].ask < wide_units(kDomainLimit) ? static_cast<Amount>(claims[c].ask.lo) : kDomainLimit - 1;
  };
  const auto later = [&](const Turn& a, const Turn& b) {
    const int order = compare_turns(a.units, ask_of(a.claim), b.units, ask_of(b.claim));
    return order != 0 ? order > 0 : a.claim > b.claim;
  };
  std::vector<Turn> complete, others, begun;
  std::vector<std::uint8_t> to_the_end(claims.size(), 0);
  for (std::size_t c : live) to_the_end[c] = 1;
  // How far a claim is below its share at each pair, in 2^-12 of a unit. It starts from 0 to kUnit - 1,
  // and a unit takes kUnit from it. So it is negative exactly while the pair has the one unit that it
  // may get above its whole part, and a unit that moves away gives this right back.
  std::vector<std::vector<std::int64_t>> below(claims.size());
  constexpr std::int64_t kUnit = 1 << 12;
  out.units.resize(claims.size());
  for (std::size_t c = 0; c < claims.size(); ++c) {
    const auto& own = growth[c];
    auto& units = out.units[c];
    units.resize(own.given.size(), 0);
    below[c].resize(own.given.size(), 0);
    const auto used = static_cast<std::uint64_t>(std::ranges::count_if(own.given, [](U128 x) { return x > U128 {}; }));
    if (used == 0) continue;
    const auto raise = divmod_wide(nearly, used).first;
    U128 share {}, raised {};
    Amount whole = 0;
    for (std::size_t k = 0; k < units.size(); ++k) {
      const auto given = own.given[k];
      if (!(given > U128 {})) continue;
      share = add(share, given);
      raised = add(raised, add(given, raise));
      units[k] = whole_of(add(given, raise));
      whole += units[k];
      const auto kept = shl(wide_units(units[k]), shift);
      auto rest = given > kept ? sub(given, kept) : U128 {};
      below[c][k] = std::min(static_cast<std::int64_t>(shr(add(rest, shr(nearly, 1)), shift - 12).lo), kUnit - 1);
      for (auto it = own.past.rbegin(); it != own.past.rend() && rest > U128 {}; ++it) {
        for (const auto& b : it->second->branches) {
          if (b.option != k) continue;
          const auto back = times(b.part, it->first) > rest ? div_u128(rest, b.part) : it->first;
          for (const auto& u : b.uses) room[u.resource] = add(room[u.resource], times(u.part, back));
          rest = back < it->first ? U128 {} : sub(rest, times(b.part, back));
        }
      }
    }
    const auto due = to_the_end[c] != 0 ? ask_of(c) : whole_of(raised);
    if (whole < due) (to_the_end[c] != 0 ? complete : others).push_back({whole, c, due});
    if (due < ask_of(c) && share > add(shl(wide_units(due), shift), nearly)) begun.push_back({due, c, due + 1});
  }

  const auto has_unit = [&](std::size_t r) { return !(add(room[r], nearly) < unit); };
  const auto edge_has_unit = [&](EdgeId e) { return has_unit(at(e)); };
  ++version;
  const auto look = [&](std::size_t f) {
    if (std::exchange(searched[f], version) != version) fans[f].search(edge_has_unit);
  };
  using Path = std::vector<std::size_t>;
  const auto path_to = [&](std::size_t c, std::size_t k, auto usable) {
    const auto p = claims[c].pairs[k];
    Path path {E + p};
    fans[fan[p]].first(pairs[p], usable, [&](EdgeId e) { path.push_back(at(e)); });
    return path;
  };
  const auto take = [&](const Path& path) {
    for (auto r : path) room[r] = room[r] < unit ? U128 {} : sub(room[r], unit);
    ++version;
  };
  // Among the pairs that `may` allows, the one where the claim is furthest below its share.
  const auto furthest_below = [&](std::size_t c, auto may) {
    std::optional<std::size_t> best;
    for (std::size_t k = 0; k < below[c].size(); ++k) {
      if ((!best || below[c][k] > below[c][*best]) && may(k)) best = k;
    }
    return best;
  };
  // Others need the pairs that were full earlier, so the last way of a claim with its whole ask goes first.
  const auto with_room = [&](std::size_t c) {
    const auto fits = [&](std::size_t k) {
      const auto p = claims[c].pairs[k];
      if (below[c][k] <= 0 || !has_unit(E + p)) return false;
      look(fan[p]);
      return fans[fan[p]].reach(pairs[p]) != nullptr;
    };
    std::optional<std::size_t> to;
    if (to_the_end[c] != 0) {
      to = furthest_below(c, [&](std::size_t k) {
        return std::ranges::find(growth[c].way->branches, k, &Way::Branch::option) != growth[c].way->branches.end() && fits(k);
      });
    }
    return to ? to : furthest_below(c, fits);
  };

  // Units of claims that can choose, which may move to another pair.
  struct Movable {
    std::size_t claim, option;
    Path path;
  };
  std::vector<Movable> movable;
  std::vector<std::vector<std::size_t>> crossing(room.size());
  const auto enter = [&](std::size_t m) { for (auto r : movable[m].path) crossing[r].push_back(m); };
  // Move one unit that stops this claim to a pair where its own claim is below its share too.
  const auto make_room = [&](std::size_t c) -> std::optional<std::pair<std::size_t, Path>> {
    const auto could = [&](std::size_t r) { return has_unit(r) || !crossing[r].empty(); };
    const auto edge_could = [&](EdgeId e) { return could(at(e)); };
    for (std::size_t k = 0; k < below[c].size(); ++k) {
      const auto p = claims[c].pairs[k];
      if (below[c][k] <= 0 || !could(E + p)) continue;
      fans[fan[p]].search(edge_could);
      searched[fan[p]] = 0;
      if (fans[fan[p]].reach(pairs[p]) == nullptr) continue;
      const auto path = path_to(c, k, edge_could);
      const auto stop = std::ranges::find_if_not(path, has_unit);
      const auto candidates = stop == path.end() ? std::vector<std::size_t> {} : crossing[*stop];
      for (auto m : candidates) {
        auto& other = movable[m];
        if (other.claim == c || std::ranges::any_of(path, [&](std::size_t r) {
              return !has_unit(r) && std::ranges::find(other.path, r) == other.path.end();
            })) continue;
        std::vector<std::pair<std::size_t, U128>> before;
        for (const auto* p2 : {&std::as_const(path), &std::as_const(other.path)}) for (auto r : *p2) before.emplace_back(r, room[r]);
        for (auto r : other.path) room[r] = add(room[r], unit);
        take(path);
        if (const auto to = with_room(other.claim)) {
          for (auto r : other.path) std::erase(crossing[r], m);
          --out.units[other.claim][other.option];
          below[other.claim][other.option] += kUnit;
          other.option = *to;
          other.path = path_to(other.claim, *to, edge_has_unit);
          ++out.units[other.claim][*to];
          below[other.claim][*to] -= kUnit;
          take(other.path);
          enter(m);
          return std::pair {k, path};
        }
        for (const auto& [r, units] : before) room[r] = units;
        ++version;
      }
    }
    return std::nullopt;
  };

  const auto hand_out = [&](std::vector<Turn> given, bool is_due) {
    std::priority_queue<Turn, std::vector<Turn>, decltype(later)> turns(later, std::move(given));
    while (!turns.empty()) {
      auto turn = turns.top();
      turns.pop();
      const auto c = turn.claim;
      std::optional<std::size_t> to;
      if (is_due) to = with_room(c);
      else {
        const auto options = cheapest(claims[c], [&](std::size_t k) { return below[c][k] >= 0 && has_unit(E + claims[c].pairs[k]); }, look);
        to = furthest_below(c, [&](std::size_t k) { return std::ranges::find(options, k) != options.end(); });
        if (!to) continue;
      }
      Path path;
      if (to) {
        path = path_to(c, *to, edge_has_unit);
        take(path);
      } else if (auto made = make_room(c)) {
        to = made->first;
        path = std::move(made->second);
      } else {
        // Only parts of units are left. The claim keeps its share, and a tunnel may be planned smaller.
        to = furthest_below(c, [](std::size_t) { return true; });
      }
      ++out.units[c][*to];
      below[c][*to] -= kUnit;
      if (is_due && !path.empty() && claims[c].pairs.size() > 1) {
        movable.push_back({c, *to, std::move(path)});
        enter(movable.size() - 1);
      }
      if (++turn.units < turn.limit) turns.push(turn);
    }
  };
  hand_out(std::move(complete), true);
  hand_out(std::move(others), true);
  hand_out(std::move(begun), false);
  return out;
}

} // namespace netgraph::core::detail
