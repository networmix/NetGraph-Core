/*
  Shares of a controller's room, before any tunnel is laid.

  Every claim grows at a rate in proportion to what it asks, all from the same moment. A claim takes
  its cheapest open way, by marked edges and then by cost, to any of its pairs. Ways of one cost
  share it equally: pairs first, and then the least paths of a pair, which are also least in edges,
  at every node. An edge that is full closes for all claims, and those that used it go on over their
  next way. A pair takes no more than its tunnels can carry over its widest path. A claim ends with
  its whole ask or when no way is left.

  Then whole units. Every share is rounded down at each pair, which gives back a part of a unit on
  the ways taken last. Claims that had their whole ask complete it first, at the pairs of their last
  way if these have room. The others then take turns of one unit as in priority_turns.hpp, each for
  at most the unit that its share had begun, on the cheapest path that still has room for one. So
  names decide only about the last unit of a share.

  Arithmetic: the level runs from 0 to 2^48, a part of a claim is a multiple of 2^-32, and an amount
  of units has 80 - s fraction bits, where all claims together ask less than 2^(44 + s). Sums of
  integers do not depend on their order, so equal claims get equal shares whatever their rank.
  Parts and rates are rounded up and levels down, so the shares fit. An amount that is less than
  2^-12 of a unit below a whole one counts as whole. A level is worth more than a unit only to an ask
  above 2^48. Such a claim takes longer turns, up to the levels that rounding may have cost it.
*/
#include <algorithm>
#include <memory>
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
constexpr std::uint64_t kWhole = std::uint64_t {1} << 32;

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
  const int s = std::max(0, bits(total) - 44), fraction = 80 - s;
  const U128 unit = shl({0, 1}, fraction), nearly = shl({0, 1}, fraction - 12);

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
  const auto set_room = [&](std::size_t r, U128 units) { room[r] = shl(std::min(units, total, [](U128 a, U128 b) { return a < b; }), fraction); };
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
      if (!usable(E + p)) continue;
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
    const auto options = cheapest(claim, [&](std::size_t r) { return open[r] != 0; }, [&](std::size_t f) {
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
      for (const auto& b : own.way->branches) own.given[b.option] = add(own.given[b.option], times(rate_of(claims[c], b.part), step));
    }
    if (level == kFull) break;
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
  const auto later = [&](const Turn& a, const Turn& b) {
    const int order = compare_turns(a.units, ask_of(a.claim), b.units, ask_of(b.claim));
    return order != 0 ? order > 0 : a.claim > b.claim;
  };
  std::vector<Turn> whole_asks, others;
  std::vector<std::uint8_t> complete(claims.size(), 0);
  for (std::size_t c : live) complete[c] = 1;
  out.units.resize(claims.size());
  for (std::size_t c = 0; c < claims.size(); ++c) {
    const auto& own = growth[c];
    auto& units = out.units[c];
    U128 sum {};
    Amount whole = 0;
    for (const auto& given : own.given) {
      units.push_back(static_cast<Amount>(shr(add(given, nearly), fraction).lo));
      whole += units.back();
      sum = add(sum, given);
    }
    if (own.past.empty()) continue;
    for (std::size_t k = 0; k < units.size(); ++k) {
      const auto kept = shl(wide_units(units[k]), fraction);
      if (!(own.given[k] > kept)) continue;
      auto rest = sub(own.given[k], kept);
      for (auto it = own.past.rbegin(); it != own.past.rend() && rest > U128 {}; ++it) {
        for (const auto& b : it->second->branches) {
          if (b.option != k) continue;
          const auto grown = times(rate_of(claims[c], b.part), it->first);
          const auto back = grown < rest ? grown : rest;
          rest = sub(rest, back);
          for (const auto& u : b.uses) room[u.resource] = add(room[u.resource], divmod_wide(times(back, u.part), b.part).first);
        }
      }
    }
    const auto begun = shr(add(sum, sub(unit, nearly)), fraction);
    const auto limit = std::min(static_cast<Amount>(begun.lo) + (ask_of(c) >> 46), ask_of(c));
    if (complete[c] != 0) {
      if (whole < ask_of(c)) whole_asks.push_back({whole, c, ask_of(c)});
    } else if (whole < limit) others.push_back({whole, c, limit});
  }
  const auto has_unit = [&](std::size_t r) { return !(add(room[r], nearly) < unit); };
  const auto edge_has_unit = [&](EdgeId e) { return has_unit(at(e)); };
  std::vector<std::size_t> path;
  ++version;
  const auto look = [&](std::size_t f) {
    if (std::exchange(searched[f], version) != version) fans[f].search(edge_has_unit);
  };
  const auto hand_out = [&](std::vector<Turn> given, bool on_last_way) {
    std::priority_queue<Turn, std::vector<Turn>, decltype(later)> turns(later, std::move(given));
    while (!turns.empty()) {
      auto turn = turns.top();
      turns.pop();
      const auto& claim = claims[turn.claim];
      auto& units = out.units[turn.claim];
      std::vector<std::size_t> options;
      if (on_last_way) {
        for (const auto& b : growth[turn.claim].way->branches) {
          const auto p = claim.pairs[b.option];
          look(fan[p]);
          if (has_unit(E + p) && fans[fan[p]].reach(pairs[p]) != nullptr) options.push_back(b.option);
        }
      }
      if (options.empty()) options = cheapest(claim, has_unit, look);
      // Pairs of one cost take their odd units in turn.
      const auto fewest = [&](std::size_t o) { return units[o]; };
      if (options.empty()) {
        // Only parts of units are left. The claim keeps its ask, and a tunnel will be planned smaller.
        if (on_last_way) units[growth[turn.claim].way->branches.front().option] += turn.limit - turn.units;
        continue;
      }
      const auto k = *std::ranges::min_element(options, {}, fewest);
      const auto p = claim.pairs[k];
      path = {E + p};
      fans[fan[p]].first(pairs[p], edge_has_unit, [&](EdgeId e) { path.push_back(at(e)); });
      auto taken = std::min(turn.limit - turn.units, (ask_of(turn.claim) >> 44) + 1);
      for (auto r : path) taken = std::min(taken, static_cast<Amount>(shr(add(room[r], nearly), fraction).lo));
      for (auto r : path) {
        const auto used = shl(wide_units(taken), fraction);
        room[r] = room[r] < used ? U128 {} : sub(room[r], used);
        if (r < E && !has_unit(r)) ++version;
      }
      units[k] += taken;
      if ((turn.units += taken) < turn.limit) turns.push(turn);
    }
  };
  hand_out(std::move(whole_asks), true);
  hand_out(std::move(others), false);
  return out;
}

} // namespace netgraph::core::detail
