/* Placement of several demands of one priority, unit by unit. */
#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "netgraph/core/flow_policy.hpp"

namespace netgraph::core {

namespace detail { struct PriorityCapture; }
struct ForwardingDelivery;

using ClaimId = std::int64_t;
using LspSetId = std::int64_t;

// One demand of a priority. The offer is finite, and the routing model comes without an admission
// rule, because a priority is always lossless. T1 and T2 routing belongs in an LspSet.
struct Claim {
  Claim(std::vector<NodeId> sources, std::vector<NodeId> destinations, Amount offer, Routing routing,
        std::shared_ptr<const Eligibility> eligibility = {},
        std::vector<std::pair<NodeId, std::vector<LspSetId>>> lsp_sets = {},
        std::vector<EdgeId> synthetic_ingress = {})
      : sources(std::move(sources)), destinations(std::move(destinations)), offer(offer),
        routing(std::move(routing)), eligibility(std::move(eligibility)),
        lsp_sets(std::move(lsp_sets)), synthetic_ingress(std::move(synthetic_ingress)) {}

  std::vector<NodeId> sources;
  std::vector<NodeId> destinations;
  Amount offer;
  Routing routing;
  std::shared_ptr<const Eligibility> eligibility;
  // For each source, the LSP sets that it may use.
  std::vector<std::pair<NodeId, std::vector<LspSetId>>> lsp_sets;
  // The edges from an artificial common source to the physical sources, if the claim has one.
  // Allowed only with LSP sets or a Pinned program of tunnels.
  std::vector<EdgeId> synthetic_ingress;
};

// T1 or T2 tunnels to one destination that several claims share. They avoid everything that the
// set or a claim using it excludes, and are planned for the offers that may use them.
// All T2 sets of a priority are laid together: in each round, every head of every set lays one
// tunnel, in the order of the set IDs, on what the tunnels before it have left. If not everything
// fits, or a claim can use several T2 sets, the room is first shared among all claims in proportion
// to their offers, and the tunnels are laid for the shares.
//
// With Pinned routing, a set has the tunnels of that program, which were laid before. Their planned_bandwidth is taken from plannable before the T2 sets are laid. A head must
// give its tunnels equal weights, and none may use an edge that the set or its claims exclude.
struct LspSet {
  LspSet(std::vector<NodeId> sources, std::vector<NodeId> destinations, Routing routing,
         std::shared_ptr<const Eligibility> eligibility = {})
      : sources(std::move(sources)), destinations(std::move(destinations)),
        routing(std::move(routing)), eligibility(std::move(eligibility)) {}

  std::vector<NodeId> sources;
  std::vector<NodeId> destinations;
  Routing routing;
  std::shared_ptr<const Eligibility> eligibility;
};

// The result of place_priority: a row per claim and a plan per LSP set, both in ascending ID, and
// the free capacity, the reservable bandwidth and the plannable bandwidth that remain for the next
// priority.
class PriorityPlacement {
public:
  [[nodiscard]] std::span<const std::pair<ClaimId, PlacementResult>> rows() const noexcept { return rows_; }
  // Empty unless OutputOptions::program was requested.
  // A set with Pinned routing has no plan here.
  [[nodiscard]] std::span<const std::pair<LspSetId, TunnelPlan>> lsp_plans() const noexcept;
  // The tunnels of each set, under the same condition. Pin them to use them again.
  [[nodiscard]] std::vector<std::pair<LspSetId, std::shared_ptr<const ForwardingProgram>>> lsp_programs() const;
  [[nodiscard]] std::span<const Amount> service() const noexcept { return service_; }
  [[nodiscard]] std::span<const Amount> reservable() const noexcept { return reservable_; }
  // What T2 sets of the next priority may plan on: minus the plans of T2 and Pinned sets, whatever
  // they carry, and minus the traffic of the other claims.
  [[nodiscard]] std::span<const Amount> plannable() const noexcept { return plannable_; }

private:
  friend PriorityPlacement place_priority(std::shared_ptr<const Graph>, std::span<const std::pair<ClaimId, Claim>>,
      std::span<const std::pair<LspSetId, LspSet>>,
      std::optional<std::span<const Amount>>, std::optional<std::span<const Amount>>, std::optional<std::span<const Amount>>, const OutputOptions&);
  friend std::vector<ForwardingDelivery> replay_forwarding(const Graph&, const PriorityPlacement&, const Eligibility*,
      std::span<const NodeId>, std::span<const NodeId>, std::optional<std::span<const Amount>>);

  std::shared_ptr<const Graph> graph_;
  std::vector<std::pair<ClaimId, PlacementResult>> rows_;
  std::vector<Amount> service_;
  std::vector<Amount> reservable_;
  std::vector<Amount> plannable_;
  std::shared_ptr<const detail::PriorityCapture> capture_;
};

// Places the claims of one priority in turns of one unit. The next turn goes to the claim with the
// smallest (2 x + 1) / (2 a), where x is what it has received and a is its offer, and ties go to
// the lower ClaimId. The IDs are nonnegative and express rank, so the pairs can be supplied in any
// order. If the room for T2 tunnels was shared, every claim on them first takes turns up to its
// share, and with several sets up to its share of each. Then the turns go on for what is left.
//
// service and reservable are the free capacity and the reservable bandwidth per EdgeId; each is by
// default the capacities of the graph. plannable is the bandwidth on which T2 sets are laid, by
// default the service. With OutputOptions::program the result also keeps the forwarding, which
// replay_forwarding needs.
[[nodiscard]] PriorityPlacement place_priority(
    std::shared_ptr<const Graph> graph, std::span<const std::pair<ClaimId, Claim>> claims,
    std::span<const std::pair<LspSetId, LspSet>> lsp_sets = {},
    std::optional<std::span<const Amount>> service = {}, std::optional<std::span<const Amount>> reservable = {},
    std::optional<std::span<const Amount>> plannable = {}, const OutputOptions& outputs = {});

struct PlacedLspSet {
  std::shared_ptr<const ForwardingProgram> program;
  TunnelPlan plan;
};

// A demand from one head that several T2 sets can carry.
struct LspChoice {
  Amount offer;
  std::vector<LspSetId> sets;
};

// The sets by ascending ID, and what their plans leave of plannable. divisions has a row for each
// choice: what the head sends over each of its sets, which adds up to the offer.
struct LspSetPlacement {
  std::vector<std::pair<LspSetId, PlacedLspSet>> sets {};
  std::vector<Amount> plannable {};
  std::vector<std::vector<Amount>> divisions {};
};

// Lays the T2 sets of one priority as place_priority does, for given designs and without claims.
// designs has one entry per set: units in [0, 2^62), or nullopt for as much as fits. choices are
// demands beside the designs. Their sets need one head each, and no design may then be nullopt. The
// part of an offer beyond its share is divided in proportion to the shares. service is only used for
// the max_lossless_offer of the plans.
[[nodiscard]] LspSetPlacement place_lsp_sets(
    std::shared_ptr<const Graph> graph, std::span<const std::pair<LspSetId, LspSet>> lsp_sets,
    std::span<const std::pair<LspSetId, std::optional<Amount>>> designs,
    std::optional<std::span<const Amount>> service = {}, std::optional<std::span<const Amount>> plannable = {},
    std::span<const LspChoice> choices = {});

} // namespace netgraph::core
