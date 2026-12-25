/* Core type aliases and the bounds of the units domain. */
#pragma once

#include <cstdint>
#include <limits>

namespace netgraph::core {

// Node and edge identifiers are signed 32-bit integers. An EdgeId is the rank of the edge in
// the stable order (source, cost, destination, input) of its graph; the input position of an
// edge is Graph::input_positions()[e].
using NodeId = std::int32_t;
using EdgeId = std::int32_t;
// Costs are integers and are not affected by the resolution. An edge cost is at least 1, so every
// path has a positive cost, and only the roots of a search have distance 0. kUnreachable (below)
// marks a missing path.
using Cost = std::int64_t;
// A number of units of the graph's resolution. Capacities, flows, free capacity and offers are all
// whole numbers of units.
using Amount = std::int64_t;

// Exclusive bound of the units domain: every capacity, the sum of all capacities and the sum of
// all edge costs stay below 2^62.
inline constexpr std::int64_t kDomainLimit = std::int64_t{1} << 62;

// The cost of an unreachable node or an empty route. Costs are positive and their sum is below
// 2^62, so no path has this cost. Python keeps the value in the array SpfResult.costs and shows a
// single unreachable cost (SpfResult.target_cost, FlowRecord.min_route_cost) as None.
inline constexpr Cost kUnreachable = std::numeric_limits<Cost>::max();

} // namespace netgraph::core
