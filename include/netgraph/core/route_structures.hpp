/* Route structures: the immutable predecessor DAG and the explicit Path. */
#pragma once

#include <cstdint>
#include <span>
#include <vector>

#include "netgraph/core/graph.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

namespace detail {
struct PredecessorDAGBuilder;
struct PathBuilder;
} // namespace detail

// An immutable set of routes through one graph, stored as a directed acyclic graph. For each node
// it lists the edges on which the routes arrive and the nodes they come from: the entries of node
// v are parents()[k] and via_edges()[k] for k from parent_offsets()[v] to parent_offsets()[v + 1]
// - 1, in ascending EdgeId. Two DAGs are equal if they belong to the same graph and have the same
// entries. Functions that take a DAG refuse one of another graph.
//
// Only nodes with entries are stored, so the size of a route does not depend on the size of the
// graph. parent_offsets() therefore builds its N + 1 offsets on each call, while parents() and
// via_edges() return the stored entries.
class PredecessorDAG {
public:
  // Throws std::invalid_argument for the first defect in this order: parent_offsets that do not
  // have N + 1 entries, start at 0, never decrease and end at the length of both parents and via;
  // a node or edge ID out of range; an edge that does not lead from its parent to its node; a
  // repeated entry; a cycle; and entries of a node that are not in ascending EdgeId.
  [[nodiscard]] static PredecessorDAG from_csr(const Graph& graph, std::span<const std::int32_t> parent_offsets,
                                        std::span<const NodeId> parents, std::span<const EdgeId> via);

  [[nodiscard]] std::uint64_t graph_uid() const noexcept { return graph_uid_; }
  // The offsets as from_csr takes them, built on each call.
  [[nodiscard]] std::vector<std::int32_t> parent_offsets() const;
  [[nodiscard]] std::span<const NodeId> parents() const noexcept { return parents_; }
  [[nodiscard]] std::span<const EdgeId> via_edges() const noexcept { return via_edges_; }

  friend bool operator==(const PredecessorDAG& a, const PredecessorDAG& b) noexcept {
    return a.graph_uid_ == b.graph_uid_ && a.num_nodes_ == b.num_nodes_ && a.nodes_ == b.nodes_ &&
           a.node_offsets_ == b.node_offsets_ && a.parents_ == b.parents_ && a.via_edges_ == b.via_edges_;
  }

private:
  friend struct detail::PredecessorDAGBuilder;
  PredecessorDAG() = default;
  std::uint64_t graph_uid_ {0};
  std::int32_t num_nodes_ {0};
  std::vector<NodeId> nodes_ {};                // nodes with entries, ascending
  std::vector<std::int32_t> node_offsets_ {0};  // nodes_.size() + 1: the entries of nodes_[i]
  std::vector<NodeId> parents_ {};
  std::vector<EdgeId> via_edges_ {};
  std::vector<EdgeId> edges_ {};  // via_edges_ in ascending EdgeId (derived once, at construction)
};

// A route that visits no node twice. Each hop holds one or more parallel edges between the same
// two nodes, in the order in which they were given. The cost counts the cheapest edge of each hop.
// A path over single edges is [[e1], [e2], ...].
class Path {
public:
  // Throws std::invalid_argument for the first defect in this order: an EdgeId out of range, a
  // repeated edge, no hops, an empty hop, edges of one hop between different nodes, hops that do
  // not connect, and a node visited twice.
  Path(const Graph& graph, std::vector<std::vector<EdgeId>> hops);

  [[nodiscard]] std::uint64_t graph_uid() const noexcept { return graph_uid_; }
  [[nodiscard]] const std::vector<std::vector<EdgeId>>& hops() const noexcept { return hops_; }
  [[nodiscard]] NodeId source() const noexcept { return nodes_.front(); }
  [[nodiscard]] NodeId destination() const noexcept { return nodes_.back(); }
  [[nodiscard]] Cost cost() const noexcept { return cost_; }
  // The PredecessorDAG with all the edges of the path.
  [[nodiscard]] PredecessorDAG to_dag() const;

  friend bool operator==(const Path& a, const Path& b) noexcept {
    return a.graph_uid_ == b.graph_uid_ && a.hops_ == b.hops_;
  }

private:
  friend struct detail::PathBuilder;
  Path() = default;
  std::uint64_t graph_uid_ {0};
  std::int32_t num_nodes_ {0};
  std::vector<std::vector<EdgeId>> hops_ {};
  std::vector<NodeId> nodes_ {};
  Cost cost_ {0};
};

} // namespace netgraph::core
