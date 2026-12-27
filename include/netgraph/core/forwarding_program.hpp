/* Forwarding programs: the routes and integer weights that a policy computes and forwards by. */
#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <variant>
#include <vector>

#include "netgraph/core/graph.hpp"
#include "netgraph/core/options.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

namespace detail {
struct ProgramData;
struct ProgramAccess;
struct ProgramBlock;
} // namespace detail

// The state of a tunnel. InsufficientBandwidth and CostCeilingExceeded mean that the setup of a T1
// tunnel found no path with enough unreserved bandwidth, or only paths above the cost ceiling. A T2
// tunnel is InsufficientBandwidth if the tunnels before it left no path with a free unit. Such a
// tunnel has no path and stays down wherever its program is used.
//
// Failed and Blackholed appear only in the by_tunnel rows of a forwarding with a failure. A Failed
// tunnel crosses a failed node or edge and has been withdrawn, so it gets no traffic. A Blackholed
// one is still used, and its traffic is lost at the first failed element.
enum class TunnelStatus { Up, InsufficientBandwidth, CostCeilingExceeded, Failed, Blackholed };

// One tunnel of a program. entry_id identifies it but is not an index into tunnels(), because the
// numbers can have gaps. For T1 and T2 it is j * H + i for tunnel j of the i-th of H heads,
// which leaves gaps if the heads have different counts. For a controller it is the position of the
// path in its solution, and for supplied routes the position in the list. local_index counts the
// entries of the same head, including routes that can branch.
//
// destination, edges and path_cost are absent for a tunnel that is down. requested_bandwidth
// and reserved_bandwidth are what a T1 tunnel asked for and what it holds on every link of its
// path. planned_bandwidth is what a T2 tunnel is planned with, which is never held. All three are 0 in
// other programs.
//
// weight is the weight in the split of the head's traffic. For T1 and T2 it is 1, or 0 for a
// tunnel that is down; for a path of a controller it is the solved amount.
struct Tunnel {
  std::int32_t entry_id {0};
  NodeId head {0};
  std::int32_t local_index {0};
  std::optional<NodeId> destination {};
  std::optional<std::vector<EdgeId>> edges {};
  std::optional<Cost> path_cost {};
  TunnelStatus status {TunnelStatus::Up};
  Amount requested_bandwidth {0};
  Amount reserved_bandwidth {0};
  Amount planned_bandwidth {0};
  Amount weight {0};
  friend bool operator==(const Tunnel&, const Tunnel&) = default;
};

// A route for ForwardingProgram::from_routes that starts at head. A Path with one edge per hop
// becomes a tunnel, and a PredecessorDAG becomes a route that can branch. The head divides its
// traffic among its routes by their weights; a route of weight 0 carries nothing.
struct RouteDefinition {
  NodeId head {0};
  std::variant<std::shared_ptr<const Path>, std::shared_ptr<const PredecessorDAG>> route {};
  Amount weight {1};
};

// How the routers of supplied PredecessorDAG routes split their traffic: Equal by default, or
// Weighted. For Weighted, weight_basis is Capacity by default; Explicit needs edge_weights, and
// ResidualSnapshot needs residual, the free capacity per edge.
struct RouteOptions {
  std::optional<RouteAllocation> allocation {};
  std::optional<WeightBasis> weight_basis {};
  std::optional<std::vector<Amount>> edge_weights {};
  std::optional<std::vector<Amount>> residual {};
};

// The routes and integer weights that a policy forwards by, as an immutable value that policies
// share. Its entries are tunnels, which tunnels() lists in ascending entry_id, and routes that can
// branch, which it does not list.
//
// Traffic is divided first among the sources of the roster and then by each source among its
// entries, by highest averages over their weights. The sources share equally unless
// source_weights() has a value. For T1 and T2 the roster includes heads without a usable tunnel,
// which lose their share. Identical routes stay separate entries.
//
// A program also keeps the topology it was computed for, or the supplied routes, so that a Pinned
// policy can determine under a failure which sources still reach a destination.
class ForwardingProgram {
public:
  // Builds a program from supplied routes, whose order and duplicates are kept. A path must start
  // at its head and end at the first destination it meets, and a PredecessorDAG must lead from its
  // head to a destination. Each PredecessorDAG splits its own traffic, even where several of them
  // meet at a router.
  //
  // Throws std::invalid_argument for the first defect in this order: the endpoint sets; no routes;
  // options although no route is a PredecessorDAG; the combination of the options; the entries of
  // edge_weights and residual; and then each route in the order of the list, a route of weight 0
  // included.
  [[nodiscard]] static std::shared_ptr<const ForwardingProgram> from_routes(const Graph& graph,
                                                                           std::span<const NodeId> sources,
                                                                           std::span<const NodeId> destinations,
                                                                           std::span<const RouteDefinition> routes,
                                                                           const RouteOptions& options = {});

  // Builds a program in which all the sources share the routes of one DAG. A router adds up the
  // traffic of all the sources that reach it and splits it once, as ShortestPaths does. The total
  // is divided equally among the sources that reach a destination in the DAG; there can be none.
  // Each route ends at the first destination it meets.
  //
  // Throws std::invalid_argument for the first defect in this order: the endpoint sets; a DAG of
  // another graph; the combination of the options; and the entries of edge_weights and residual.
  [[nodiscard]] static std::shared_ptr<const ForwardingProgram> from_dag(const Graph& graph, std::span<const NodeId> sources,
                                                                        std::span<const NodeId> destinations,
                                                                        const std::shared_ptr<const PredecessorDAG>& dag,
                                                                        const RouteOptions& options = {});

  ForwardingProgram(const ForwardingProgram&) = delete;
  ForwardingProgram& operator=(const ForwardingProgram&) = delete;
  ~ForwardingProgram();

  [[nodiscard]] std::uint64_t graph_uid() const noexcept;
  [[nodiscard]] std::span<const NodeId> sources() const noexcept;
  [[nodiscard]] std::span<const NodeId> destinations() const noexcept;
  [[nodiscard]] std::span<const Tunnel> tunnels() const noexcept;
  // The weights of all the roster sources, zeros included, in ascending NodeId: the solved amounts
  // if the source allocation is Optimized and the declared weights if it is Weighted. nullopt if
  // the sources share equally.
  [[nodiscard]] const std::optional<std::vector<std::pair<NodeId, Amount>>>& source_weights() const noexcept;

private:
  friend struct detail::ProgramAccess;
  friend struct detail::ProgramBlock;
  explicit ForwardingProgram(const detail::ProgramData* data) noexcept;
  // The program's data, in the same allocation as the program (detail::ProgramBlock): the
  // program's owner owns both.
  const detail::ProgramData* data_;
};

} // namespace netgraph::core
