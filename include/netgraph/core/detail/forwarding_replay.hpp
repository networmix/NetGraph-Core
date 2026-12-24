#pragma once

#include <optional>

#include "netgraph/core/forwarding_replay.hpp"

// The static core is linked into the Python extension. Keep these shared inputs and
// entry points out of its exported symbols.
#if defined(__GNUC__) && !defined(_WIN32)
#define NETGRAPH_CORE_REPLAY_INTERNAL [[gnu::visibility("hidden")]]
#else
#define NETGRAPH_CORE_REPLAY_INTERNAL
#endif

namespace netgraph::core::detail {

// Validate the installed tunnel paths and return sorted physical sources.
NETGRAPH_CORE_REPLAY_INTERNAL std::vector<NodeId> ingress_sources(
    const Graph& graph, const ForwardingProgram& program, std::vector<EdgeId> ingress);

struct NETGRAPH_CORE_REPLAY_INTERNAL ReplayOptions {
  std::vector<NodeId> repair;
  std::vector<NodeId> switches;
  std::span<const Amount> capacities;
};

// An engaged capacity span supplies an override, including a zero-length one.
[[nodiscard]] NETGRAPH_CORE_REPLAY_INTERNAL ReplayOptions prepare_replay_options(
    const Graph& graph, const Eligibility* down, std::span<const NodeId> local_repair,
    std::span<const NodeId> switchover, std::optional<std::span<const Amount>> capacity_override);

struct NETGRAPH_CORE_REPLAY_INTERNAL PriorityReplay {
  [[nodiscard]] static std::vector<ForwardingDelivery> deliver(
      const Graph& graph, const PriorityPlacement& placement, const Eligibility* down,
      std::span<const NodeId> local_repair, std::span<const NodeId> switchover,
      std::optional<std::span<const Amount>> capacity_override);
};

} // namespace netgraph::core::detail

#undef NETGRAPH_CORE_REPLAY_INTERNAL
