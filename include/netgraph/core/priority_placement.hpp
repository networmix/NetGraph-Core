/* Controlled placement of one already resolved priority. */
#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "netgraph/core/flow_policy.hpp"

namespace netgraph::core {

namespace detail { struct PriorityCapture; struct PriorityReplay; }
struct ForwardingDelivery;

using ClaimId = std::int64_t;
using LspSetId = std::int64_t;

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
  // The allowed physical sets for each physical ingress.
  std::vector<std::pair<NodeId, std::vector<LspSetId>>> lsp_sets;
  std::vector<EdgeId> synthetic_ingress;
};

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

class PriorityPlacement {
public:
  [[nodiscard]] std::span<const std::pair<ClaimId, PlacementResult>> rows() const noexcept { return rows_; }
  // Captured physical-set plans in ascending LspSetId order, empty without program capture.
  [[nodiscard]] std::span<const std::pair<LspSetId, TunnelPlan>> lsp_plans() const noexcept;
  [[nodiscard]] std::span<const Amount> service() const noexcept { return service_; }
  [[nodiscard]] std::span<const Amount> reservable() const noexcept { return reservable_; }

private:
  friend PriorityPlacement place_priority(std::shared_ptr<const Graph>, std::span<const std::pair<ClaimId, Claim>>,
      std::span<const std::pair<LspSetId, LspSet>>, std::optional<std::span<const Amount>>,
      std::optional<std::span<const Amount>>, const OutputOptions&);
  friend std::vector<ForwardingDelivery> replay_forwarding(const Graph&, const PriorityPlacement&, const Eligibility*,
      std::span<const NodeId>, std::span<const NodeId>, std::span<const Amount>);
  friend struct detail::PriorityReplay;

  std::shared_ptr<const Graph> graph_;
  std::vector<std::pair<ClaimId, PlacementResult>> rows_;
  std::vector<Amount> service_;
  std::vector<Amount> reservable_;
  std::shared_ptr<const detail::PriorityCapture> capture_;
};

// The maps are supplied as pairs, in any order. A nonnegative ID represents the
// rank of a semantic address. Budgets are independently optional and edge-aligned.
[[nodiscard]] PriorityPlacement place_priority(
    std::shared_ptr<const Graph> graph, std::span<const std::pair<ClaimId, Claim>> claims,
    std::span<const std::pair<LspSetId, LspSet>> lsp_sets = {},
    std::optional<std::span<const Amount>> service = {}, std::optional<std::span<const Amount>> reservable = {},
    const OutputOptions& outputs = {});

} // namespace netgraph::core
