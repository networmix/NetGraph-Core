/* Forwarding of fixed traffic over installed programs after a failure. */
#pragma once

#include <optional>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "netgraph/core/priority_placement.hpp"

namespace netgraph::core {

// A replay of shared LSP sets cannot attribute a loss: a claim sends traffic through the
// destination of a set to another destination, and several claims compete for an edge on its way
// that drops traffic. The exception names the edge and the claims.
class ContendedThroughTailError : public std::invalid_argument {
public:
  ContendedThroughTailError(EdgeId edge, std::vector<ClaimId> claims)
      : std::invalid_argument("contended through-tail replay is not supported"),
        edge(edge), claims(std::move(claims)) {}

  ~ContendedThroughTailError() override;
  EdgeId edge;
  std::vector<ClaimId> claims;
};

// A program and the fixed traffic to send over it.
struct ForwardingReplay {
  std::shared_ptr<const ForwardingProgram> program {};
  // (source, units) pairs, with each source at most once. Sources that are left out send nothing.
  std::vector<std::pair<NodeId, Amount>> injections {};
  // If the program is one of tunnels from a single artificial source, the edges from it to the
  // physical sources. They lead to different sources, and every tunnel must start with one of
  // them; the injections then name the physical sources.
  std::vector<EdgeId> synthetic_ingress {};
};

// What was delivered and lost for one replay. source_drops counts all the losses outside edges,
// including those at a router whose next hops all have weight 0.
struct ForwardingDelivery {
  Amount delivered {0};
  Amount source_drops {0};
  // Positive amounts in ascending EdgeId.
  std::vector<std::pair<EdgeId, Amount>> edge_flows {}, edge_drops {};
  // The same traffic per physical source, in ascending NodeId, and per tunnel, in ascending
  // entry_id.
  std::vector<SourceFlow> by_source {};
  std::vector<TunnelFlow> by_tunnel {};
};

// Sends the traffic of all the replays at the same time and returns their results in the same
// order. No routes are computed and no bandwidth is held. Replays that meet on a full edge share
// it by highest averages, with ties in input order.
//
// down excludes the failed nodes and edges, which carry nothing. Only the listed devices react: a
// router in local_repair stops using its failed next hops as long as another one is left, and a
// head in switchover withdraws every tunnel that crosses a failed element, even its last.
// Everything else forwards as before and loses the traffic that reaches the failure.
//
// capacities gives the available units per edge, at most the capacity of the edge, which is the
// default. An edge that is only set to 0 there drops traffic, but no device reacts to it.
[[nodiscard]] std::vector<ForwardingDelivery> replay_forwarding(
    const Graph& graph, std::span<const ForwardingReplay> replays, const Eligibility* down = nullptr,
    std::span<const NodeId> local_repair = {}, std::span<const NodeId> switchover = {},
    std::optional<std::span<const Amount>> capacities = std::nullopt);

// Does the same for a priority that place_priority placed with OutputOptions::program, and returns
// the results in ascending ClaimId. The admitted traffic of each LSP set is divided once among its
// remaining tunnels and then attributed to the claims. Nothing is admitted or reserved again.
[[nodiscard]] std::vector<ForwardingDelivery> replay_forwarding(
    const Graph& graph, const PriorityPlacement& placement, const Eligibility* down = nullptr,
    std::span<const NodeId> local_repair = {}, std::span<const NodeId> switchover = {},
    std::optional<std::span<const Amount>> capacities = std::nullopt);

} // namespace netgraph::core
