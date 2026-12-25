/* An immutable directed graph that allows several edges between the same ordered node pair.
   Capacities use integer units. */
#pragma once

#include <cstdint>
#include <span>
#include <vector>

#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

namespace detail {
struct GraphAccess;
} // namespace detail

// Converts a physical value to units of the resolution q, rounding down. Throws
// std::invalid_argument for NaN, infinity, a negative value, a positive value below one unit, a
// result of 2^62 units or more, and a resolution that is not a power of two in [2^-32, 2^32].
[[nodiscard]] Amount to_units(double x, double resolution);
// Converts units to a physical value, x * q. The result is exact from -2^53 to 2^53 units and
// otherwise rounded to the nearest double.
[[nodiscard]] double as_float(Amount x, double resolution);

// The constructor sorts the edges by source, cost, destination and position in the input. The rank
// of an edge in this order is its public EdgeId, and input_positions() maps EdgeIds back to the
// input. Arrays with one entry per edge are in EdgeId order, so the out-edges of a node are a
// range of consecutive IDs. incoming_edges() lists the in-edges of each node in the order of cost,
// source and input position.
//
// The constructor throws std::invalid_argument for the first defect in this order: the resolution
// (a power of two in [2^-32, 2^32]); a capacity outside [0, 2^62); a negative num_nodes, arrays of
// different lengths or more than INT32_MAX edges; a cost below 1; a node ID outside [0,
// num_nodes); the sum of the capacities or of the costs reaching 2^62, so that no path cost can
// overflow; and a position outside [0, E) in headroom_exempt_input_positions. The two sums are
// added up edge by edge in input order, and at the same edge the capacities are reported first. A
// language binding checks in the same order before it narrows a value, so that the reported defect
// does not depend on how the input is represented.
//
// headroom_exempt_input_positions lists positions in the input arrays, not EdgeIds, and may repeat
// them. The marked edges cost nothing in T2's headroom objective but keep their cost, capacity and
// eligibility.
//
// Building a graph takes O(E + N) expected time if the number of distinct costs is bounded and O(N
// + E log(E + 1)) in the worst case. The graph keeps 36 bytes per edge, one more if any edge is
// marked as headroom-exempt, and 8 (N + 1) bytes of offsets.
//
// A copy is a new graph with the same IDs and a new uid. Uids come from one counter of the process
// and are never reused. A move transfers the arrays and the uid without allocating; the graph that
// was moved from keeps only its resolution and is otherwise an empty graph with uid 0.
class Graph {
public:
  Graph(std::int32_t num_nodes,
        std::span<const NodeId> edge_sources,
        std::span<const NodeId> edge_destinations,
        std::span<const Amount> edge_capacity_units,
        std::span<const Cost> edge_costs,
        double resolution,
        std::span<const std::int32_t> headroom_exempt_input_positions = {});
  Graph(const Graph& other);
  Graph(Graph&& other) noexcept;
  Graph& operator=(const Graph&) = delete;
  Graph& operator=(Graph&&) = delete;
  ~Graph() noexcept = default;

  [[nodiscard]] std::uint64_t uid() const noexcept { return uid_; }
  [[nodiscard]] double resolution() const noexcept { return resolution_; }
  [[nodiscard]] std::int32_t num_nodes() const noexcept { return num_nodes_; }
  [[nodiscard]] std::int32_t num_edges() const noexcept {
    return static_cast<std::int32_t>(edge_capacity_units_.size());
  }
  [[nodiscard]] std::span<const Amount> edge_capacity_units() const noexcept { return edge_capacity_units_; }
  [[nodiscard]] std::span<const Cost> edge_costs() const noexcept { return edge_costs_; }
  [[nodiscard]] std::span<const NodeId> edge_sources() const noexcept { return edge_sources_; }
  [[nodiscard]] std::span<const NodeId> edge_destinations() const noexcept { return edge_destinations_; }
  // The largest edge cost and the greatest common divisor of all edge costs; both are 0 for a
  // graph without edges.
  [[nodiscard]] Cost max_edge_cost() const noexcept { return max_edge_cost_; }
  [[nodiscard]] Cost edge_cost_gcd() const noexcept { return edge_cost_gcd_; }
  // The position of each edge in the input arrays.
  [[nodiscard]] std::span<const std::int32_t> input_positions() const noexcept { return input_positions_; }
  // N + 1 offsets: the out-edges of node u are the EdgeIds from outgoing_offsets()[u] to
  // outgoing_offsets()[u + 1] - 1.
  [[nodiscard]] std::span<const std::int32_t> outgoing_offsets() const noexcept { return offsets(outgoing_offsets_); }
  // The in-edges of node v are the entries of incoming_edges() from incoming_offsets()[v] to
  // incoming_offsets()[v + 1] - 1.
  [[nodiscard]] std::span<const std::int32_t> incoming_offsets() const noexcept { return offsets(incoming_offsets_); }
  [[nodiscard]] std::span<const EdgeId> incoming_edges() const noexcept { return incoming_edges_; }

  // An Eligibility that excludes the given nodes and edges, in any order and with repeats allowed.
  // IDs out of range throw std::invalid_argument, and empty lists allow everything (uid 0).
  [[nodiscard]] Eligibility eligibility(std::span<const NodeId> excluded_nodes = {},
                                        std::span<const EdgeId> excluded_edges = {}) const;

private:
  friend struct detail::GraphAccess;

  // The offsets of a moved-from graph (its vectors are empty): one zero.
  static constexpr std::int32_t kNoOffsets[1] {0};
  [[nodiscard]] static std::span<const std::int32_t> offsets(const std::vector<std::int32_t>& v) noexcept {
    return v.empty() ? std::span<const std::int32_t>(kNoOffsets) : std::span<const std::int32_t>(v);
  }

  std::uint64_t uid_ {0};
  double resolution_ {1.0};
  std::int32_t num_nodes_ {0};
  Cost max_edge_cost_ {0};
  Cost edge_cost_gcd_ {0};
  std::vector<Amount> edge_capacity_units_ {};
  std::vector<Cost> edge_costs_ {};
  std::vector<NodeId> edge_sources_ {};
  std::vector<NodeId> edge_destinations_ {};
  std::vector<std::int32_t> input_positions_ {};
  std::vector<std::int32_t> outgoing_offsets_ {};
  std::vector<std::int32_t> incoming_offsets_ {};
  std::vector<EdgeId> incoming_edges_ {};
  // The source of each reverse slot (edge_sources()[incoming_edges()[slot]]), stored for the
  // reverse search's locality; internal (detail::GraphAccess).
  std::vector<NodeId> incoming_edge_sources_ {};
  // Input order, so setting named input positions does not need an inverse permutation.
  std::vector<std::uint8_t> headroom_exempt_ {};
};

} // namespace netgraph::core
