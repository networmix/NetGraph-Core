/* Eligibility: which nodes and edges of one graph may be used.
   Built only by Graph::eligibility(excluded_nodes, excluded_edges) (graph.hpp, which includes
   this header) and by intersect, which combines two values of one graph. */
#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "netgraph/core/types.hpp"

namespace netgraph::core {

class Graph;

// An immutable set of allowed nodes and edges of one graph. An edge is allowed if neither it nor
// one of its endpoints is excluded.
class Eligibility {
public:
  [[nodiscard]] std::uint64_t graph_uid() const noexcept { return graph_uid_; }
  // 0 if everything is allowed, otherwise a number that no other value has.
  [[nodiscard]] std::uint64_t uid() const noexcept { return uid_; }
  [[nodiscard]] std::span<const std::uint8_t> node_allowed() const noexcept { return node_allowed_; }
  [[nodiscard]] std::span<const std::uint8_t> edge_allowed() const noexcept { return edge_allowed_; }
  [[nodiscard]] bool allows_node(NodeId v) const noexcept {
    return node_allowed_[static_cast<std::size_t>(v)] != 0;
  }
  [[nodiscard]] bool allows_edge(EdgeId e) const noexcept {
    return edge_allowed_[static_cast<std::size_t>(e)] != 0;
  }
  // The nodes and edges that both values allow. If the result equals an operand (a is compared
  // first), that operand is returned with its uid, so results cached under the uid can be used
  // again. Otherwise the result is a new value with a new uid, even if an equal one was built
  // before. Throws std::invalid_argument for values of different graphs.
  [[nodiscard]] static Eligibility intersect(const Eligibility& a, const Eligibility& b);

private:
  friend class Graph;
  Eligibility() = default;
  std::uint64_t graph_uid_ {0};
  std::uint64_t uid_ {0};
  std::vector<std::uint8_t> node_allowed_ {};
  std::vector<std::uint8_t> edge_allowed_ {};
};

} // namespace netgraph::core
