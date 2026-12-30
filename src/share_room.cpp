/*
  Shares of a controller's room, before any tunnel is laid.

  Every claim grows at a rate in proportion to what it asks, all from the same moment. A claim takes
  its cheapest open way, by marked edges and then by cost, to any of its pairs. Ways of one cost
  share it equally: pairs first, and then the least paths of a pair, which are also least in edges,
  at every node. An edge that is full closes for all claims, and those that used it go on over their
  next way. A pair takes no more than its tunnels can carry over its widest path. A claim ends with
  its whole ask or when no way is left.

  Then whole units. The share of a claim at a pair is rounded down, which gives back a part of a unit
  on the ways taken last. A claim then takes units until it has the whole part of its share in all,
  first the claims that had their whole ask. The others go on for the unit that they had begun, on
  the cheapest path that still has room for one. Turns of one unit go as in priority_turns.hpp. A
  unit goes to the pair where the claim is furthest below its share, or to such a pair of the last way
  if the claim had its whole ask. So a claim has at most one unit more than the whole part of its share
  at a pair. If no such pair has room, one unit of another claim can move
  out of the way, to a pair where that claim is below its share too. If that does not help either,
  only parts of units are left. The claim keeps its share, and a tunnel may be planned smaller. So
  names decide about one unit of a claim in all, and about one at each of its pairs.

  Arithmetic: the level runs from 0 to 2^48, a part of a claim is a multiple of 1 / kWhole, and one
  unit is kWhole * 2^48 / 2^s, where all claims together ask less than 2^(44 + s), and s <= 56. Sums of
  integers do not depend on their order, so equal claims get equal shares whatever their rank.
  What a claim uses is rounded up, and what it gets and the level are rounded down, so the shares fit
  and never exceed the ask. An amount that is less than 2^-12 of a unit below a whole one counts as
  whole. A level is worth more than a unit only to an ask above 2^48. Such a claim takes longer turns
  for the unit that it had begun, up to the levels that rounding may have cost it.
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

constexpr std::uint64_t kFull = std::uint64_t {1} << 48;
constexpr std::uint64_t kOdd = 14549535;  // 3 * 3 * 5 * 7 * 11 * 13 * 17 * 19: up to 22 equal parts are exact
constexpr std::uint64_t kWhole = kOdd << 8;

constexpr std::size_t at(std::int64_t i) noexcept { return static_cast<std::size_t>(i); }

U128 times(U128 a, std::uint64_t b) noexcept { return add(mul_u64(a.lo, b), {a.hi * b, 0}); }
U128 shr(U128 v, int k) noexcept {
  if (k == 0) return v;
  if (k >= 64) return {0, v.hi >> (k - 64)};
  return {v.hi >> k, (v.lo >> k) | (v.hi << (64 - k))};
}
U128 shr_up(U128 v, int k) noexcept { return shr(add(v, sub(shl({0, 1}, k), {0, 1})), k); }
std::uint64_t part_of(std::uint64_t whole, std::size_t n) noexcept { return (whole + n - 1) / n; }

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
        flow_(at(g.num_nodes()), 0) {}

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

  // Split `whole` over the least paths of the pair, equally at every node.
  template <class Open, class Use>
  void split(const TunnelPair& pair, Open open, std::uint64_t whole, Use use) {
    const auto nodes = on_way(pair, open);
    flow_[at(head_)] = whole;
    for (NodeId u : nodes) {
      const auto flow = std::exchange(flow_[at(u)], 0);
      std::size_t ways = 0;
      each_least(u, open, [&](EdgeId, NodeId) { ++ways; });
      if (ways == 0) continue;
      const auto part = part_of(flow, ways);
      each_least(u, open, [&](EdgeId e, NodeId v) {
        use(e, part);
        flow_[at(v)] = std::min(whole, flow_[at(v)] + part);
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
  std::vector<std::uint64_t> seen_, flow_;
  std::vector<NodeId> order_ {};
};

// How a claim grows between two events: its part in each pair, and in all that this part uses.
struct Way {
  struct Use {
    std::size_t resource;
    std::uint64_t part;
  };
  struct Branch {
    std::size_t option;
    std::uint64_t part;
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
  const int s = std::max(0, bits(total) - 44), shift = 56 - s;
  const auto wide = [&](U128 units) { return shl(times(units, kOdd), shift); };
  const auto whole_of = [&](U128 v) { return static_cast<Amount>(divmod_wide(shr(v, shift), kOdd).first.lo); };
  const U128 unit = wide({0, 1}), nearly = shr(unit, 12);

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
  const auto set_room = [&](std::size_t r, U128 units) { room[r] = wide(std::min(units, total, [](U128 a, U128 b) { return a < b; })); };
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
      auto& branch = way->branches.emplace_back(k, part_of(kWhole, options.size()));
      branch.uses.push_back({E + p, branch.part});
      fans[fan[p]].split(pairs[p], is_open, branch.part, [&](EdgeId e, std::uint64_t part) { branch.uses.push_back({at(e), part}); });
    }
    return way;
  };
  const auto rate_of = [&](const RoomClaim& claim, std::uint64_t part) { return shr_up(times(claim.ask, part), s); };
  // What a claim gets at each pair of its way while the level rises by `step`.
  const auto grown_by = [&](const RoomClaim& claim, std::uint64_t step, const Way& way) {
    return divmod_wide(times(shr(times(claim.ask, kWhole), s), step), way.branches.size()).first;
  };

  std::vector<Growth> growth(claims.size());
  std::vector<std::size_t> live;
  const auto start = [&](std::size_t c) {
    auto& own = growth[c];
    own.way = way_of(claims[c]);
    if (!own.way) return false;
    for (const auto& b : own.way->branches) for (const auto& u : b.uses) rate[u.resource] = add(rate[u.resource], rate_of(claims[c], u.part));
    return true;
  };
  for (std::size_t c = 0; c < claims.size(); ++c) {
    growth[c].given.resize(claims[c].pairs.size());
    if (claims[c].ask > U128 {} && start(c)) live.push_back(c);
  }
  std::vector<std::uint8_t> hit(room.size(), 0);
  for (std::uint64_t level = 0; !live.empty();) {
    auto step = kFull - level;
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
      const auto grown = grown_by(claims[c], step, *own.way);
      for (const auto& b : own.way->branches) own.given[b.option] = add(own.given[b.option], grown);
    }
    if (kFull - level < 4) break;  // what rounding may have left
    std::ranges::fill(hit, 0);
    for (std::size_t r = 0; r < room.size(); ++r) {
      if (rate[r] > U128 {} && room[r] < times(rate[r], 4)) {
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
      for (const auto& b : own.way->branches) for (const auto& u : b.uses) rate[u.resource] = sub(rate[u.resource], rate_of(claims[c], u.part));
      return !start(c);
    });
  }

  // Whole units.
  struct Turn {
    Amount units;
    std::size_t claim;
    Amount limit;
  };
  const auto ask_of = [&](std::size_t c) {
    return claims[c].ask < wide_units(kDomainLimit) ? static_cast<Amount>(claims[c].ask.lo) : kDomainLimit - 1;
  };
  const auto lost_to_levels = [&](std::size_t c) { return ask_of(c) >> 46; };
  const auto later = [&](const Turn& a, const Turn& b) {
    const int order = compare_turns(a.units, ask_of(a.claim), b.units, ask_of(b.claim));
    return order != 0 ? order > 0 : a.claim > b.claim;
  };
  std::vector<Turn> complete, others, begun;
  std::vector<std::uint8_t> to_the_end(claims.size(), 0);
  for (std::size_t c : live) to_the_end[c] = 1;
  // How far a claim is below its exact share at each pair, in 2^-12 of a unit.
  std::vector<std::vector<std::int64_t>> below(claims.size());
  constexpr std::int64_t kUnit = 1 << 12;
  out.units.resize(claims.size());
  for (std::size_t c = 0; c < claims.size(); ++c) {
    const auto& own = growth[c];
    auto& units = out.units[c];
    U128 sum {};
    Amount whole = 0;
    for (const auto& given : own.given) {
      units.push_back(std::min(whole_of(add(given, nearly)), ask_of(c) - whole));
      whole += units.back();
      sum = add(sum, given);
      const auto kept = wide(wide_units(units.back()));
      auto rest = given > kept ? sub(given, kept) : U128 {};
      below[c].push_back(static_cast<std::int64_t>(div_u128(add(times(rest, kUnit), shr(unit, 1)), unit)));
      const auto k = units.size() - 1;
      for (auto it = own.past.rbegin(); it != own.past.rend() && rest > U128 {}; ++it) {
        for (const auto& b : it->second->branches) {
          if (b.option != k) continue;
          const auto grown = grown_by(claims[c], it->first, *it->second);
          const auto back = grown < rest ? grown : rest;
          rest = sub(rest, back);
          for (const auto& u : b.uses) room[u.resource] = add(room[u.resource], divmod_wide(times(back, u.part), b.part).first);
        }
      }
    }
    if (own.past.empty()) continue;
    const auto due = to_the_end[c] != 0 ? ask_of(c) : std::min(whole_of(add(sum, nearly)), ask_of(c));
    if (whole < due) (to_the_end[c] != 0 ? complete : others).push_back({whole, c, due});
    const auto limit = std::min(whole_of(add(sum, sub(unit, nearly))) + lost_to_levels(c), ask_of(c));
    if (due < limit) begun.push_back({due, c, limit});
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
  const auto take = [&](const Path& path, Amount units) {
    const auto used = wide(wide_units(units));
    for (auto r : path) room[r] = room[r] < used ? U128 {} : sub(room[r], used);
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
        take(path, 1);
        if (const auto to = with_room(other.claim)) {
          for (auto r : other.path) std::erase(crossing[r], m);
          --out.units[other.claim][other.option];
          below[other.claim][other.option] += kUnit;
          other.option = *to;
          other.path = path_to(other.claim, *to, edge_has_unit);
          ++out.units[other.claim][*to];
          below[other.claim][*to] -= kUnit;
          take(other.path, 1);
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
      auto taken = is_due ? Amount {1} : std::min(turn.limit - turn.units, (ask_of(c) >> 44) + 1);
      std::optional<std::size_t> to;
      if (is_due) to = with_room(c);
      else {
        const auto over = lost_to_levels(c) * kUnit;
        const auto options = cheapest(claims[c], [&](std::size_t k) { return below[c][k] >= -over && has_unit(E + claims[c].pairs[k]); }, look);
        to = furthest_below(c, [&](std::size_t k) { return std::ranges::find(options, k) != options.end(); });
        if (!to) continue;
      }
      Path path;
      if (to) {
        path = path_to(c, *to, edge_has_unit);
        for (auto r : path) taken = std::min(taken, whole_of(add(room[r], nearly)));
        take(path, taken);
      } else if (auto made = make_room(c)) {
        to = made->first;
        path = std::move(made->second);
      } else {
        // Only parts of units are left. The claim keeps its share, and a tunnel may be planned smaller.
        to = furthest_below(c, [](std::size_t) { return true; });
      }
      out.units[c][*to] += taken;
      below[c][*to] -= taken * kUnit;
      if (is_due && !path.empty() && claims[c].pairs.size() > 1) {
        movable.push_back({c, *to, std::move(path)});
        enter(movable.size() - 1);
      }
      if ((turn.units += taken) < turn.limit) turns.push(turn);
    }
  };
  hand_out(std::move(complete), true);
  hand_out(std::move(others), true);
  hand_out(std::move(begun), false);
  return out;
}

} // namespace netgraph::core::detail
