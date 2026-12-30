/* The tunnel models' computations (internal). T1 (distributed_te.cpp): every head sets up its own
   tunnels by CSPF on the reservation view. T2 (centralized_te_tunnels.cpp): a controller lays the
   tunnels of all the pairs that it plans together, in rounds. Both programs are built
   by distributed_te_program (program_data.hpp) and forwarded by the forwarding engine like any other
   program. */
#pragma once

#include <optional>
#include <span>
#include <vector>

#include "netgraph/core/detail/int128.hpp"
#include "netgraph/core/detail/program_data.hpp"
#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/graph.hpp"
#include "netgraph/core/options.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core::detail {

struct PolicyEngine;

inline constexpr std::int64_t kMaxTunnelCount = 10000;

// An individual CSPF slot. The caller owns the setup view and any debit.
[[nodiscard]] TunnelSetupResult setup_t1_slot(const Graph& graph, const Eligibility* eligibility,
    NodeId head, std::span<const NodeId> destinations, const DistributedTE& routing, Cost baseline,
    Amount width, std::span<const Amount> unreserved, const Eligibility* marks);

// T1's setup for the design volume D (< 2^62) over the roster's H heads (ascending)
// with N = ca.tunnel_count.per_head tunnels each: head i's share RR(D, H, i), its tunnel j's request
// RR(share, N, j); the attempts in round order (round j, heads ascending), every one even after
// failures, each on `U` (dense, E entries: the unreserved capacity with this policy's own holds
// released, each entry in [0, capacity]) minus the requests of the tunnels already up in this
// setup. An attempt keeps the allowed edges (`eligibility`) with U >= max(request,
// min_unreserved_bandwidth) (a threshold of 0 keeps every allowed edge), collapses parallel edges
// (ca.parallel_edges = false) and takes the single path in the order of ca.tie_break on static
// costs toward the allowed `destinations` (its scores read U); then the ceiling:
// AbsoluteCost(c) inclusive, CostStretch(f) as cost <= f * c0 exactly (`c0`: the pool baseline, read only
// for CostStretch). Up: the request is subtracted from U on every edge of the path (U is consumed).
// With last_resort, choose by marked edges before the ordinary cost and ties, keeping the
// reservation and the ordinary ceiling. Null builds the ordinary setup. The tunnels come
// in round order (index = position: round * H + slot).
[[nodiscard]] std::vector<TunnelSetupResult> setup_distributed_te_tunnels(const Graph& graph, const Eligibility* eligibility, std::span<const NodeId> reachable_sources,
                                                std::span<const NodeId> destinations, const DistributedTE& ca, Cost c0, Amount D, std::vector<Amount> U,
                                                const Eligibility* last_resort);

// One head whose tunnels a controller lays together with those of other pairs: its allowed
// destinations (ascending), its own eligibility and marks (null without any) and its share of the
// design (nullopt: unlimited).
struct TunnelPair {
  NodeId head {0};
  std::span<const NodeId> destinations {};
  const Eligibility* eligibility {nullptr};
  const Eligibility* last_resort {nullptr};
  TunnelCount count {};
  bool prefer_headroom {false};
  std::optional<U128> design {};
  // Set for a share of what the pair asks: tunnels without a whole unit of it then stay down.
  bool rationed {false};
};

// What a claim asks of a controller, and the pairs that can carry it.
struct RoomClaim {
  U128 ask {};
  std::vector<std::size_t> pairs {};
};
struct RoomShares {
  std::vector<std::vector<Amount>> units {};  // by claim and its pairs
  std::vector<std::uint8_t> closed {};        // by pair: no path had any room
};
// Divide `free` among all claims in proportion to what they ask, before tunnels are laid
// (share_room.cpp). Every design is finite.
[[nodiscard]] RoomShares share_room(const Graph& g, std::span<const TunnelPair> pairs, std::span<const Amount> free,
                                    std::span<const RoomClaim> claims);

// The tunnels of the pairs, one list per pair in the order of its rounds: status Up with a path and
// the planned units, or InsufficientBandwidth. local_index is the round, and roster_index is left to
// the caller. headroom_penalty sums the headroom prices of the tunnels under prefer_headroom.
struct T2Layout {
  struct Pair {
    std::vector<TunnelSetupResult> tunnels {};
    Amount planned {0};
    U128 headroom_penalty {};
  };
  std::vector<Pair> pairs {};
  std::vector<Amount> left {};  // `free` minus what is planned
  // If the room was shared: the units of every pair's own design, then those of the choices.
  std::optional<RoomShares> shares {};
};
// Lay the tunnels of all pairs, in the order of their turns, on `free` (dense, E entries, each in
// [0, capacity]). If some design does not fit, or a claim has a choice of pairs, the room is first
// shared and each pair is laid for its share. A pair's design leaves out the choices.
// An earlier layout may be supplied for a fixed, unmarked roster, with the
// same graph, offers and order, when eligibility can only have shrunk.
struct EarlierLayout {
  const T2Layout& layout;
  std::span<const Amount> free;
};
// Optional all-pairs lower bounds on the intact graph, shared by a batch.
using TunnelDistances = std::span<const std::vector<Cost>>;
[[nodiscard]] T2Layout t2_layout(const Graph& g, std::span<const TunnelPair> pairs, std::span<const Amount> free,
                                 const EarlierLayout* earlier = nullptr, TunnelDistances distances = {},
                                 std::span<const RoomClaim> choices = {});

constexpr U128 wide_units(Amount value) noexcept { return {0, static_cast<std::uint64_t>(value)}; }

// T1 drops marks only for a strict improvement. A complete delivery already wins.
template <class Build, class Score>
auto choose_layout(const Eligibility* marks, std::optional<U128> target, Build build, Score score) {
  auto selected = build(marks);
  if (!marks || marks->uid() == 0 || target == U128 {}) return selected;
  const Amount delivered = score(selected);
  if (target && !(wide_units(delivered) < *target)) return selected;
  auto ordinary = build(nullptr);
  if (score(ordinary) > delivered) return ordinary;
  return selected;
}

inline U128 design_share(U128 total, std::uint64_t members, std::uint64_t rank) noexcept {
  const auto [q, r] = divmod_wide(total, members);
  return rank < r ? add(q, {0, 1}) : q;
}

[[nodiscard]] TunnelPlan distributed_te_plan(const PolicyEngine& pe, U128 design, const ForwardingProgram* program);
// The heads of a policy as pairs, and its tunnels and plan from their layouts.
[[nodiscard]] std::vector<TunnelPair> t2_pairs(const PolicyEngine& pe, std::optional<U128> design);
[[nodiscard]] std::vector<TunnelSetupResult> t2_tunnels(std::span<const T2Layout::Pair> heads);
[[nodiscard]] TunnelPlan t2_plan(const PolicyEngine& pe, std::optional<U128> design, std::span<const T2Layout::Pair> heads,
                                 Amount max_lossless_offer);

} // namespace netgraph::core::detail
