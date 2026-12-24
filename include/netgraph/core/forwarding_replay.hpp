/* Deliver frozen forwarding through failures, with per-device reaction. */
#pragma once

#include <initializer_list>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "netgraph/core/priority_placement.hpp"

namespace netgraph::core {

class ContendedThroughTailError : public std::invalid_argument {
public:
  ContendedThroughTailError(EdgeId edge, std::vector<ClaimId> claims)
      : std::invalid_argument("contended through-tail replay is not supported"),
        edge(edge), claims(std::move(claims)) {}

  ~ContendedThroughTailError() override;
  EdgeId edge;
  std::vector<ClaimId> claims;
};

struct ForwardingReplay {
  std::shared_ptr<const ForwardingProgram> program {};
  // Fixed (physical source, units) pairs. An unlisted source injects zero.
  std::vector<std::pair<NodeId, Amount>> injections {};
  // Optional leading edges of a tunnel pool, from its sole synthetic head to distinct
  // physical sources. The first edge of every installed path must be listed.
  std::vector<EdgeId> synthetic_ingress {};
};

struct ForwardingDelivery {
  Amount delivered {0};
  Amount source_drops {0};
  // Sparse positive amounts in ascending EdgeId order.
  std::vector<std::pair<EdgeId, Amount>> edge_flows {}, edge_drops {};
  // All physical sources, in NodeId order, and all installed tunnels, in entry ID order.
  std::vector<SourceFlow> by_source {};
  std::vector<TunnelFlow> by_tunnel {};
};

// Deliver a batch together on the given capacities (empty: graph capacities), without changing
// the programs or booking holds. Rows share full links by highest averages, with ties in
// input order. Down nodes and edges never carry.
// A local_repair sender withdraws down group members only when that group has a remaining
// member. A switchover head withdraws a tunnel touching a down element, even its last tunnel.
// Zero capacity alone does not mark a member down. Results follow input row order.
[[nodiscard]] std::vector<ForwardingDelivery> replay_forwarding(
    const Graph& graph, std::span<const ForwardingReplay> replays, const Eligibility* down = nullptr,
    std::span<const NodeId> local_repair = {}, std::span<const NodeId> switchover = {},
    std::span<const Amount> capacities = {});

// Replay a captured priority in claim order. Each physical set redistributes
// the original entitlement on its surviving slots once, then attributes it
// to the member claims. The target case cannot create new holds or admission.
[[nodiscard]] std::vector<ForwardingDelivery> replay_forwarding(
    const Graph& graph, const PriorityPlacement& placement, const Eligibility* down = nullptr,
    std::span<const NodeId> local_repair = {}, std::span<const NodeId> switchover = {},
    std::span<const Amount> capacities = {});

// A brace-enclosed list (including {}) is a batch of replay rows.
[[nodiscard]] inline std::vector<ForwardingDelivery> replay_forwarding(
    const Graph& graph, std::initializer_list<ForwardingReplay> replays, const Eligibility* down = nullptr,
    std::span<const NodeId> local_repair = {}, std::span<const NodeId> switchover = {},
    std::span<const Amount> capacities = {}) {
  return replay_forwarding(graph, std::span<const ForwardingReplay>(replays.begin(), replays.size()),
                           down, local_repair, switchover, capacities);
}

} // namespace netgraph::core
