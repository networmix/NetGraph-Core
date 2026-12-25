/* Searches: spf finds the shortest paths from or to a set of roots, ksp the K shortest paths
   between two nodes, and resolve_to_paths lists the paths in a DAG. */
#pragma once

#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "netgraph/core/graph.hpp"
#include "netgraph/core/options.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

// The priority queue of spf (C++ only), which holds the nodes whose shortest distance is not final
// yet. Auto uses distance buckets if max_edge_cost / max(1, edge_cost_gcd) + 1 <= 65,536 and a
// binary heap otherwise; the limit bounds the memory for the buckets. Heap always uses the binary
// heap. Both pop in (distance, node) order and give identical results.
enum class SpfQueue { Auto, Heap };

// The options of spf. The constructor takes the direction, and spf checks all the fields.
//
// With targets, the search stops at the nearest ones; without, it covers every node. multipath
// keeps every route of equal cost, and false, which needs targets, keeps one path. parallel_edges
// = false keeps one edge per pair of nodes. tie_break chooses among routes of equal cost, and a
// Higher* rule needs multipath or parallel_edges to be false, since otherwise there is nothing to
// choose.
//
// residual gives the free capacity per edge in EdgeId order, from 0 to the capacity of the edge,
// and is borrowed for the call. Edges below min_residual, which is at least 1, are left out, and
// the Higher* rules use the values. Without a residual no edge is left out for its capacity, not
// even one of capacity 0. The Eligibility applies in both cases.
struct SpfOptions {
  explicit SpfOptions(Direction direction_);
  Direction direction;
  std::optional<std::vector<NodeId>> targets {};
  RouteTieBreak tie_break {RouteTieBreak::FewerHops};
  bool multipath {true};
  bool parallel_edges {true};
  std::optional<std::span<const Amount>> residual {};
  Amount min_residual {1};
  const Eligibility* eligibility {nullptr};
};

// The result of spf. Without targets, costs has the distance of every node, or kUnreachable. With
// targets, target_cost is the distance of the nearest ones, or kUnreachable if none was reached.
// dag holds the shortest routes with the edges in their own direction: to every node without
// targets, to the nearest targets with them, and a single path if multipath is false.
struct SpfResult {
  std::optional<std::vector<Cost>> costs;
  PredecessorDAG dag;
  std::optional<Cost> target_cost;
};

// Throws std::invalid_argument for the first defect in this order: an enumeration value; the roots
// (none, or an ID out of range); the targets, likewise; a node in both sets; multipath = false
// without targets; a Higher* tie_break with multipath and parallel_edges both true; the length and
// then the entries of the residual; min_residual; and an Eligibility of another graph. Excluded
// roots and targets are skipped. If all the roots are excluded, the result is empty.
[[nodiscard]] SpfResult spf(const Graph& graph, std::span<const NodeId> roots, const SpfOptions& options,
                            SpfQueue queue = SpfQueue::Auto);

// The options of ksp. The constructor takes k, the number of paths, and ksp checks all the fields.
//
// With parallel_edges = true, paths over different parallel edges are different paths; with false,
// one edge per pair of nodes is used. tie_break orders paths of equal cost. cost_ceiling is
// inclusive, and the shortest cost of a CostStretch counts all allowed edges whatever their
// capacity or residual. residual works as for spf, with a minimum of one unit.
struct KspOptions {
  explicit KspOptions(std::int64_t k_);
  std::int64_t k;
  RouteTieBreak tie_break {RouteTieBreak::FewerHops};
  bool parallel_edges {true};
  std::optional<CostCeiling> cost_ceiling {};
  std::optional<std::span<const Amount>> residual {};
  const Eligibility* eligibility {nullptr};
};

// The K shortest paths from source to destination that visit no node twice. They are ordered by
// cost, then under a Higher* tie_break by the larger bottleneck, then by fewer hops, then by the
// smaller sequence of EdgeIds, and each hop is a single edge. The list is shorter than k if there
// are fewer paths within the ceiling, and empty if there are none or an endpoint is excluded.
//
// Throws std::invalid_argument for the first defect in this order: tie_break, source and
// destination out of range, source == destination, k below 1, the ceiling, the residual, and an
// Eligibility of another graph.
[[nodiscard]] std::vector<std::pair<Cost, Path>> ksp(const Graph& graph, NodeId source, NodeId destination, const KspOptions& options);

// The paths from source to destination in a DAG, ordered by cost, number of hops and sequence of
// EdgeIds. By default, parallel edges stay together in one hop, which counts with its cheapest
// cost and its lowest EdgeId. With split_parallel_edges, every combination of parallel edges is a
// separate path. max_paths keeps the first paths of the order. The list is empty if the DAG has no
// such path.
//
// Throws std::invalid_argument for a DAG of another graph, endpoints that are out of range or
// equal, and max_paths below 1.
[[nodiscard]] std::vector<Path> resolve_to_paths(const Graph& graph, const PredecessorDAG& dag, NodeId source, NodeId destination,
                                                 bool split_parallel_edges = false,
                                                 std::optional<std::int64_t> max_paths = std::nullopt);

} // namespace netgraph::core
