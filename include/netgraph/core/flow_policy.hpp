/* The policy engine FlowPolicy. */
#pragma once

#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

#include "netgraph/core/shortest_path_cache.hpp"
#include "netgraph/core/flow_ledger.hpp"
#include "netgraph/core/flow_record.hpp"
#include "netgraph/core/graph.hpp"
#include "netgraph/core/options.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/forwarding_program.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

namespace detail {
struct TunnelRoster;
struct PolicyEngine;
struct PolicyAccess;
class FrozenCacheHitTally;
} // namespace detail

// Lossy forwarding found no steady state, because edges that drop traffic depend on each other in
// a cycle. The call changed nothing. edges holds the edges of that cycle, ascending.
class ForwardingConvergenceError : public std::runtime_error {
public:
  ForwardingConvergenceError(const char* what, std::vector<EdgeId> edges)
      : std::runtime_error(what), edges(std::move(edges)) {}

  ~ForwardingConvergenceError() override;
  std::vector<EdgeId> edges;
};

// The number of tunnels per head, from 1 to 10000. With up_to, which only T2 accepts, the
// controller chooses one count from 1 to per_head for all heads: the one whose tunnels carry the
// most of the design demand of the heads that have capacity, then the one with the fewest planned
// units on last-resort edges, then the smallest. The choice does not promise that the whole design
// fits. With last_resort, the offer decides whether the tunnels found with or without marks are
// used, and the two can have different counts.
struct TunnelCount {
  std::int64_t per_head {1};
  bool up_to {false};
  friend bool operator==(const TunnelCount&, const TunnelCount&) = default;
};

// Routing over shortest paths, as routers with an interior gateway protocol do it. Each source
// sends to its nearest destinations, and a router that several sources reach splits their traffic
// together. Capacity does not affect which routes are the shortest: an edge of capacity 0 stays in
// them. With multipath = false each source uses one path, and with parallel_edges = false one edge
// per pair of nodes. Optimized allocation is a controller that may use only these routes.
struct ShortestPaths {
  RouteAllocation allocation {RouteAllocation::Equal};
  std::optional<SourceAllocation> source_allocation {};
  std::optional<WeightBasis> weight_basis {};
  std::shared_ptr<const std::vector<Amount>> edge_weights {};
  RouteTieBreak tie_break {RouteTieBreak::FewerHops};
  bool multipath {true};
  bool parallel_edges {true};
};
// T1: tunnels that each source sets up for itself, like the head ends of RSVP-TE. The design
// demand is divided equally among the heads and then among the tunnels of each head, which gives
// the bandwidth that a tunnel requests. In turns, each head searches a path for its next tunnel
// over the links that have at least that much unreserved bandwidth, and at least
// min_unreserved_bandwidth. A tunnel that finds a path within cost_ceiling comes up and holds its
// request on every link; otherwise it stays down and holds nothing. For a CostStretch, the
// shortest cost is the smallest one of all the heads. The offer is divided equally among the heads
// and then among the tunnels of each head that are up, and a head without one loses its share.
struct DistributedTE {
  TunnelCount tunnel_count {};
  std::optional<CostCeiling> cost_ceiling {};
  Amount min_unreserved_bandwidth {0};
  RouteTieBreak tie_break {RouteTieBreak::FewerHops};
  bool parallel_edges {true};
  // Marks the edges that it excludes for use as a last resort; it may exclude only edges. A path
  // with fewer marked edges is preferred to a cheaper one, within the cost ceiling. If the
  // solution without marks admits more under Lossless, or delivers more under Lossy, a T1 or T2
  // policy uses that one.
  std::shared_ptr<const Eligibility> last_resort {};
};
// A controller that sees the whole network and can use any route, or only the edges of support.
//
// Without tunnel_count it finds the flow that delivers the most, up to the offer, at the lowest
// total cost. A place solves for the amount already delivered plus the new offer. The program
// contains one tunnel for each path of the solution, weighted by its amount.
//
// With tunnel_count (T2) it gives every head the same number of tunnels of one common size: the
// largest whole number of units at which all of them fit, or less if the design demand needs less.
// It then chooses the paths with the lowest total cost and, with prefer_headroom, the most even
// use of the links. A head without a path of free capacity gets no tunnels and loses its share.
// The planned size is never held.
//
// The source allocation has to be stated, so there is no default constructor.
struct CentralizedTE {
  explicit CentralizedTE(SourceAllocation source_allocation_) : source_allocation(source_allocation_) {}
  SourceAllocation source_allocation;
  bool prefer_headroom {false};
  // Required for Weighted and refused otherwise: one weight in [0, 2^62) per node of the graph.
  // Only those of the participating sources are used, but all are checked.
  std::shared_ptr<const std::vector<Amount>> source_weights {};
  std::shared_ptr<const PredecessorDAG> support {};
  std::optional<TunnelCount> tunnel_count {};
  std::shared_ptr<const Eligibility> last_resort {};  // as in DistributedTE
  friend bool operator==(const CentralizedTE&, const CentralizedTE&) = default;
};
// Forwards over a program that already exists and computes no routes. The policy must have the
// same sources and destinations as the program. The policy's Eligibility models a failure that the
// network has noticed: tunnels that touch an excluded element are withdrawn, branching routes lose
// their excluded edges, and a source that can no longer reach a destination leaves the roster.
// black_holes models a failure that nothing has reacted to: the program stays unchanged, and
// traffic that reaches an excluded element of this mask is lost there.
struct Pinned {
  std::shared_ptr<const ForwardingProgram> program {};
  std::shared_ptr<const Eligibility> black_holes {};
};
// CentralizedTE has no default constructor, so a Routing always names a model.
using Routing = std::variant<CentralizedTE, ShortestPaths, DistributedTE, Pinned>;

// The routing model of a demand, which holds all the options of the model, and its admission rule.
// The fields can be assigned, so a policy or an evaluator checks the combination when it uses the
// configuration:
//
// | model                      | source allocation             | admission | other settings             |
// | ShortestPaths, Equal       | Equal                         | both      | tie_break, multipath,      |
// |                            |                               |           | parallel_edges             |
// | ShortestPaths, Weighted    | Equal                         | both      | the same, and weight_basis |
// | ShortestPaths, Optimized   | Optimized (default) or Equal  | Lossless  | as for Equal               |
// | CentralizedTE              | any, always stated            | Lossless  | source_weights, support    |
// | DistributedTE (T1)         | Equal, not configurable       | both      | all of its fields          |
// | CentralizedTE with         | Equal, always stated;         | both      | prefer_headroom, support   |
// |   tunnel_count (T2)        | Optimized with one source     |           |                            |
// | Pinned                     | that of the program           | both      | black_holes                |
//
// CentralizedTE accepts last_resort with and without tunnels.
//
// A Higher* tie_break of ShortestPaths needs multipath or parallel_edges to be false, and several
// input sources with multipath = false need FewerHops. edge_weights, one integer in [0, 2^62) per
// edge, is given exactly when weight_basis is Explicit; configurations that are copied share it,
// and it must not change while a policy uses it. T1 and T2 accept at most 2^30 - 1 tunnels,
// counted as heads times the largest tunnel count.
//
// The checks run in this order: the enumeration values; source allocation; admission; the two
// rules for tie_break; prefer_headroom; the weights; a cache for a model that does not read one;
// the tunnel count; the cost ceiling; min_unreserved_bandwidth; the entries of the weight vectors;
// the number of tunnels; and the endpoints of a Pinned program. docs/semantics.md lists the error
// texts.
struct FlowPolicyConfig {
  FlowPolicyConfig(Routing routing, Admission admission = Admission::Lossless)
      : routing(std::move(routing)), admission(admission) {}

  Routing routing;
  Admission admission;
};

// Selects the fields of PlacementResult that cost extra time or memory. Each option requests the
// field with the same name, which is empty otherwise.
struct OutputOptions {
  bool edge_flows {false};
  bool residual {false};
  bool saturated_boundary_edges {false};
  bool min_cut {false};
  bool edge_reservations {false};
  bool program {false};
  bool by_source {false};
};

// How a call ended, the first of these that applies. Complete: the offer was 0. NoRoute: no source
// has a route to a destination, whatever the capacity. NoActiveWeight: the program has routes, but
// none can take traffic, because the weights that remain are 0 or every tunnel that was up has
// failed. This also covers a CentralizedTE whose sources all have weight 0, but not a T1 or T2
// program without any tunnel that is up. Complete: under Lossless the whole offer was admitted, or
// under Lossy a finite offer was sent, whether or not it arrived. Exhausted: less than the offer
// was admitted, or the offer was infinite.
enum class Termination { Complete, NoRoute, Exhausted, NoActiveWeight };

// The traffic of one input source in the epoch. Sources that do not take part have rows of zeros.
// offered is set only under Lossy, where offered = delivered + source_drops + total_edge_drops.
// admitted equals delivered under Lossless and offered under Lossy. source_drops counts the losses
// outside edges, at the source or at a router whose next hops all have weight 0.
struct SourceFlow {
  NodeId source {0};
  std::optional<Counter128> offered {};
  Counter128 admitted {};
  Amount delivered {0};
  Counter128 source_drops {};
  Counter128 total_edge_drops {};
  friend bool operator==(const SourceFlow&, const SourceFlow&) = default;
};

// The traffic of one tunnel in the epoch: a second view of the traffic that SourceFlow reports by
// source. assigned is what the head sent over the tunnel. status is Up, the reason why T1 could
// not set the tunnel up, or Failed or Blackholed in a forwarding with a failure.
struct TunnelFlow {
  std::int32_t entry_id {0};
  NodeId head {0};
  TunnelStatus status {TunnelStatus::Up};
  Counter128 assigned {};
  Amount delivered {0};
  Counter128 total_edge_drops {};
  friend bool operator==(const TunnelFlow&, const TunnelFlow&) = default;
};

// How T1 or T2 set up its tunnels. The plan describes the network at the time of the setup, and
// forward returns it unchanged. The fields that T1 does not have are nullopt.
struct TunnelPlan {
  // With up_to, the count that was chosen.
  std::int64_t tunnels_per_head {0};
  // nullopt if the design is unlimited; design_by_head, the share of each head in ascending
  // NodeId, is then empty.
  std::optional<Counter128> design_demand {};
  std::vector<std::pair<NodeId, Counter128>> design_by_head {};
  // The bandwidth held by T1 tunnels, each counted once; 0 for T2.
  Amount total_reserved_bandwidth {0};
  // T2 only, from here on. The heads that have a path of free capacity to a destination, in
  // ascending NodeId; the others get no tunnels.
  std::optional<std::vector<NodeId>> heads_with_capacity {};
  // There are such heads, but not one whole unit per tunnel fits, so there are no tunnels.
  std::optional<bool> insufficient_resolution {};
  // The largest common size as a reduced fraction, 0 / 1 without a head with capacity, and the
  // same in whole units.
  std::optional<std::pair<Amount, Amount>> max_fractional_bandwidth_per_tunnel {};
  std::optional<Amount> max_bandwidth_per_tunnel {};
  // The size at which the tunnels were laid out, and its sum over all tunnels.
  std::optional<Amount> planned_bandwidth_per_tunnel {};
  std::optional<Amount> total_planned_bandwidth {};
  // The sum of the path costs of all tunnels.
  std::optional<Counter128> total_tunnel_cost {};
  // With prefer_headroom only: the sum over all tunnels and links of the used fraction of the link
  // after adding the tunnel, scaled by 2^32 and rounded down for each tunnel. Links marked as
  // headroom-exempt are left out.
  std::optional<Counter128> headroom_penalty {};
  // The largest offer that the tunnels carry without loss; a head without tunnels limits it.
  std::optional<Amount> max_lossless_offer {};
  friend bool operator==(const TunnelPlan&, const TunnelPlan&) = default;
};

// The result of one call. The first group of fields describes the call. The second describes the
// demand after it, with sums over the epoch, and for evaluate the demand as it would be. The third
// holds optional outputs, which are nullopt unless requested.
//
// Under Lossless, requested = delivered + unadmitted for finite offers. Under Lossy, offered =
// delivered + source_drops + the sum of edge_drops. Lists per edge are in ascending EdgeId.
//
// The change flags compare the program with the one before the call, where no program counts as an
// empty one. A forward, a further place of ShortestPaths with Equal or Weighted allocation and an
// identical replace set none of them. A controller solves again at every positive place and can
// change its program.
struct PlacementResult {
  // The units delivered by this call; for replace, forward and evaluate, the whole new delivery.
  Amount call_delivered {0};
  // The offer minus call_delivered; nullopt for an infinite offer.
  std::optional<Amount> call_undelivered {};
  // The change in the delivery of the demand, which can be negative except for place.
  Amount delivery_delta {0};
  std::vector<std::pair<EdgeId, Amount>> call_edge_drops {};
  // The units lost at a source without a usable route. Losses at a router further along the route
  // whose next hops all have weight 0 appear only in source_drops.
  Amount call_source_drops {0};
  // In a priority placement, the units that Explicit weights of 0 would refuse even with unlimited
  // capacity.
  Amount call_path_refused {0};
  Termination termination {Termination::Complete};
  // The heads, paths and split tables, including their order and duplicates.
  bool routes_changed {false};
  // The weights of sources, tunnels and next hops; a missing entry counts as weight 0.
  bool weights_changed {false};
  // The bandwidth that T1 tunnels request or hold; a missing tunnel holds 0.
  bool reservations_changed {false};
  // On request: the program after the call, or the one that evaluate computed; null if no routes
  // have been prepared yet.
  std::shared_ptr<const ForwardingProgram> program {};
  // T1 and T2: the setup of the program. In a priority placement with captured programs: the plan
  // of the LSP set, if the claim uses exactly one.
  std::optional<TunnelPlan> plan {};
  // The sum of the offers; nullopt after an infinite one.
  std::optional<Counter128> requested {};
  // The units sent under Lossy; nullopt under Lossless.
  std::optional<Counter128> offered {};
  Counter128 admitted {};
  Amount delivered {0};
  // The units refused under Lossless, nullopt after an infinite offer; 0 under Lossy.
  std::optional<Counter128> unadmitted {};
  Counter128 source_drops {};
  std::vector<std::pair<EdgeId, Counter128>> edge_drops {};
  // On request: one row per input source, in ascending NodeId. The rows add up to the totals with
  // two exceptions under Lossy: if no source has a route, or all the source weights that remain
  // are 0, the whole offer is in source_drops and the rows are zero.
  std::optional<std::vector<SourceFlow>> by_source {};
  // One row per tunnel of the program, in ascending entry_id.
  std::vector<TunnelFlow> by_tunnel {};
  // CentralizedTE without a tunnel count and ShortestPaths with Optimized allocation: the sum of
  // cost times flow over the edges.
  std::optional<Counter128> total_cost {};
  // CentralizedTE with Optimized sources, without a support and a tunnel count: how much each
  // further unit adds to the total cost, as (cost, units), including the cost of rerouting earlier
  // units. With last_resort the cost can fall and even be negative. place(0) repeats the last
  // curve; forward solves nothing and reports none. If no source has a route, the curve is empty.
  std::optional<std::vector<std::pair<Cost, Amount>>> marginal_cost_curve {};
  std::optional<std::vector<Amount>> edge_flows {};
  std::optional<std::vector<Amount>> residual {};
  std::optional<std::vector<EdgeId>> saturated_boundary_edges {};
  std::optional<std::vector<Amount>> edge_reservations {};
  // On request, for CentralizedTE with Optimized sources, without a support and a tunnel count:
  // the edges of the minimum cut closest to the sources. Edges that had no free capacity before
  // the call are included, and excluded edges are not. nullopt after place(0). Otherwise empty if
  // no source has a route, and nullopt after forward and if the offer stopped the solve below the
  // maximum flow.
  std::optional<std::vector<EdgeId>> min_cut {};
};

// One demand on a ledger. Policies on the same ledger share its capacity.
//
// place adds an offer to the traffic of the demand. The first positive offer of an epoch prepares
// the routes, and later ones use them again, except that the controllers (CentralizedTE and
// ShortestPaths with Optimized allocation) solve again for the amount already delivered plus the
// offer. Under Lossless, as much of the offer is admitted as fits; under Lossy, only the new units
// are sent, over the capacity that is left. Units refused or lost earlier are not offered again.
// T1 and T2 do not support place.
//
// replace computes routes again, on the capacity that is free without the policy's own traffic and
// holds, and replaces the traffic of the demand with a whole new offer. evaluate returns what
// replace would, and changes nothing. forward sends a whole new offer over the installed program,
// computes no routes and keeps the plan and the holds of T1; black_holes excludes elements that
// lose the traffic reaching them during this call. remove takes the traffic and holds off the
// ledger and clears the program.
//
// An epoch, over which requests and traffic add up, begins at construction and at every replace,
// forward and remove. After an infinite place, a finite one is refused until the next epoch.
//
// design_demand is the demand for which T1 and T2 size their tunnels, by default the offer. T1
// needs a finite one, and T2 makes its tunnels as large as possible for an unlimited one. Other
// models refuse it.
//
// Every call computes on copies and publishes all its changes together. If it throws, the ledger
// and the policy are as before. One lock per ledger serializes the calls of all its policies and
// the reads of their state; config() needs no lock.
//
// The constructor throws std::invalid_argument for the first defect in this order: the endpoints
// (empty, out of range or overlapping); an Eligibility, program, support, cache or black-hole mask
// of another graph; a last_resort of another graph or one that excludes nodes; and the
// configuration, in the order given at FlowPolicyConfig.
//
// A call throws it for an operation that the model does not support, a finite offer outside
// [0, 2^62), an infinite Lossy offer (allowed only for place of ShortestPaths, where each source
// fills its first links), a wrong design demand, a black-hole mask of another graph, a
// forward without an installed program, and a network beyond the limits of the flow solver: more
// than INT32_MAX - 2 nodes, or more than 2^30 - 1 edges, sources and destinations together. Lossy
// forwarding throws ForwardingConvergenceError if it finds no steady state, and std::runtime_error
// if the check of an iterated result fails.
//
// The ledger and the Eligibility must outlive the policy. The cache is read only during
// construction, and the policy shares the support, the program and the black holes that its
// configuration holds. The roster is fixed at construction: the allowed sources that have a route
// to an allowed destination, whatever the capacity of its links, or for Pinned the sources whose
// entries in the program still reach one. A policy that is destroyed without remove() leaves its
// records and holds on the ledger.
class FlowPolicy {
public:
  FlowPolicy(FlowLedger& ledger, std::span<const NodeId> sources, std::span<const NodeId> destinations,
             FlowPolicyConfig config, const Eligibility* eligibility = nullptr, ShortestPathCache* cache = nullptr);
  FlowPolicy(const FlowPolicy&) = delete;
  FlowPolicy& operator=(const FlowPolicy&) = delete;
  FlowPolicy(FlowPolicy&&) = delete;
  FlowPolicy& operator=(FlowPolicy&&) = delete;
  ~FlowPolicy() noexcept;

  // An offer of nullopt is infinite. For design_demand, an empty outer value stands for the offer
  // and an empty inner value for infinity.
  PlacementResult place(std::optional<Amount> offer, const OutputOptions& outputs = {});
  [[nodiscard]] PlacementResult evaluate(std::optional<Amount> offer,
                                         const std::optional<std::optional<Amount>>& design_demand = std::nullopt,
                                         const OutputOptions& outputs = {}) const;
  PlacementResult replace(std::optional<Amount> offer,
                          const std::optional<std::optional<Amount>>& design_demand = std::nullopt,
                          const OutputOptions& outputs = {});
  // Pinned has its black holes in the configuration and refuses forward.
  PlacementResult forward(std::optional<Amount> offer, const Eligibility* black_holes = nullptr,
                          const OutputOptions& outputs = {});
  void remove();
  // The units that the demand delivers now.
  [[nodiscard]] Amount delivered() const;
  // The records of this policy, in FlowId order.
  [[nodiscard]] std::vector<FlowRecord> records() const;
  // Throws std::invalid_argument for a FlowId of another ledger or policy or of a record that does
  // not exist.
  [[nodiscard]] FlowRecord record(const FlowId& flow_id) const;
  // The installed program; null if no routes have been prepared yet or after remove().
  [[nodiscard]] std::shared_ptr<const ForwardingProgram> program() const;
  // The configuration, with the defaults of source_allocation and weight_basis filled in.
  [[nodiscard]] const FlowPolicyConfig& config() const noexcept;

private:
  friend struct detail::PolicyAccess;
  FlowPolicy() noexcept;
  // Construction inside another public call (an evaluator): a supplied frozen cache's hits are
  // recorded in that call's tally.
  FlowPolicy(FlowLedger& ledger, std::span<const NodeId> sources, std::span<const NodeId> destinations,
             FlowPolicyConfig config, const Eligibility* eligibility, ShortestPathCache* cache, detail::FrozenCacheHitTally& tally, const detail::TunnelRoster* roster);
  std::unique_ptr<detail::PolicyEngine> engine_;
  // A Python __new__ shell can be visible while __init__ is detached. The engine
  // stays at the same address after this release publication under its gate.
  std::atomic<bool> ready_ {false};
};

// ---------------------------------------------------------------- several demands at once

// How apply_actions runs its list. Ordered runs the actions one after another, each on the state
// that the earlier ones left. Simultaneous forwards all of them at the same time, and demands that
// meet on a full edge share it.
enum class BatchMode { Ordered, Simultaneous };

// The actions of a list, with offers and design demands as for the calls of FlowPolicy. They refer
// to the policy and the black holes without owning them, so both must outlive the call.
struct Place {
  std::reference_wrapper<FlowPolicy> policy;
  std::optional<Amount> offer;
};
struct Replace {
  std::reference_wrapper<FlowPolicy> policy;
  std::optional<Amount> offer;
  std::optional<std::optional<Amount>> design_demand {};
};
struct Forward {
  std::reference_wrapper<FlowPolicy> policy;
  std::optional<Amount> offer;
  const Eligibility* black_holes {nullptr};
};
using Action = std::variant<Place, Replace, Forward>;

// Runs actions of several policies of one ledger as one operation and returns their results in the
// order of the list. The changes are published together, so if the call throws, the ledger and all
// the policies are as before. Refused offers, losses and tunnels that stay down are ordinary
// results.
//
// Ordered runs the actions one after another, exactly as the single calls would. residual and
// saturated_boundary_edges describe the state after each action, and new records get their FlowIds
// in the order of the list.
//
// Simultaneous releases the old traffic of all the policies in the list and forwards the new
// offers at the same time. Demands that meet on a full edge divide it by highest averages over
// what they bring, with ties in the order in which the policies were created; within a demand the
// loss is divided among its sources and then its tunnels. Black holes apply only to the action
// that names them. residual and saturated_boundary_edges describe the state after the whole list.
// The mode accepts Replace for Pinned and for ShortestPaths with Equal or Weighted allocation, and
// Forward for every model except Pinned if a program is installed. All policies must be Lossy and
// all offers finite.
//
// Throws std::invalid_argument for the first defect in this order: the mode; then for each action
// a policy of another ledger, a policy that appears a second time, the rules of the mode and the
// arguments of the call. Checks that depend on the state of a policy follow for all actions,
// before anything is computed. A ledger that was moved from throws std::logic_error. The single
// calls' errors of computation apply to the whole list.
std::vector<PlacementResult> apply_actions(FlowLedger& ledger, std::span<const Action> actions,
                                           BatchMode mode = BatchMode::Ordered, const OutputOptions& outputs = {});

} // namespace netgraph::core
