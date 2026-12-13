/* Offered-size layout of one reserving set in a controlled priority. */
#pragma once

#include "netgraph/core/detail/policy_engine.hpp"
#include "netgraph/core/detail/tunnel_setup.hpp"

namespace netgraph::core::detail {

// Each set starts with a fresh copy of reservable. The planning shadow and the
// nominal service used to compare marked layouts carry over between sets.
[[nodiscard]] std::vector<TunnelSetupResult> plan_priority_t1(
    const PolicyEngine& policy, U128 design, std::span<const Amount> reservable,
    std::vector<Amount>& shadow, std::vector<Amount>& nominal_service);

} // namespace netgraph::core::detail
