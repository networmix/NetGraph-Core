/* Offered-size layout of one reserving set in a controlled priority. */
#pragma once

#include "netgraph/core/detail/policy_engine.hpp"
#include "netgraph/core/detail/tunnel_setup.hpp"

namespace netgraph::core::detail {

// U is the ordered planning shadow. V starts fresh for each set. Both
// mutable vectors are private to the placement, not publication budgets.
[[nodiscard]] std::vector<TunnelSetupResult> plan_priority_t1(
    const PolicyEngine& policy, U128 design, std::span<const Amount> reservable,
    std::vector<Amount>& shadow, std::vector<Amount>& nominal_service);

} // namespace netgraph::core::detail
