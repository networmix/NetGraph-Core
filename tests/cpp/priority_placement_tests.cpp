#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <memory>
#include <type_traits>
#include <vector>

#include "netgraph/core/detail/priority_turns.hpp"
#include "netgraph/core/evaluators.hpp"
#include "netgraph/core/priority_placement.hpp"
#include "netgraph/core/placement_cases.hpp"
#include "test_utils.hpp"

using netgraph::core::Claim;
using netgraph::core::EvaluationOptions;
using netgraph::core::FlowPolicyConfig;
using netgraph::core::LspSet;
using netgraph::core::NodeId;
using netgraph::core::Amount;
using netgraph::core::Routing;
using netgraph::core::ShortestPaths;

static_assert(!std::is_constructible_v<Claim, std::vector<NodeId>, std::vector<NodeId>>);
static_assert(!std::is_constructible_v<Claim, std::vector<NodeId>, std::vector<NodeId>, Amount>);
static_assert(std::is_constructible_v<Claim, std::vector<NodeId>, std::vector<NodeId>, Amount, ShortestPaths>);
static_assert(!std::is_constructible_v<LspSet, std::vector<NodeId>, std::vector<NodeId>>);
static_assert(std::is_constructible_v<LspSet, std::vector<NodeId>, std::vector<NodeId>, ShortestPaths>);
static_assert(!std::is_default_constructible_v<Routing>);
static_assert(!std::is_default_constructible_v<FlowPolicyConfig>);
static_assert(std::is_constructible_v<FlowPolicyConfig, ShortestPaths>);
static_assert(!std::is_default_constructible_v<EvaluationOptions>);
static_assert(std::is_constructible_v<EvaluationOptions, FlowPolicyConfig>);
static_assert(!std::is_aggregate_v<Claim>);
static_assert(!std::is_aggregate_v<LspSet>);
static_assert(!std::is_aggregate_v<FlowPolicyConfig>);
static_assert(!std::is_aggregate_v<EvaluationOptions>);

using namespace netgraph::core;
using namespace netgraph::core::test;

namespace {

std::vector<Amount> amounts(const PriorityPlacement& placement) {
  std::vector<Amount> out;
  for (const auto& [id, row] : placement.rows()) out.push_back(row.delivered);
  return out;
}

Claim mesh(Amount offer, std::vector<NodeId> destinations, std::vector<LspSetId> sets) {
  return {{0}, std::move(destinations), offer, CentralizedTE {SourceAllocation::Optimized},
          {}, {{0, std::move(sets)}}, {}};
}

std::vector<Amount> one_link(Amount capacity, const std::vector<Amount>& asks) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, capacity, 1}}));
  std::vector<std::pair<ClaimId, Claim>> claims;
  for (std::size_t i = 0; i < asks.size(); ++i) {
    claims.emplace_back(2 * static_cast<ClaimId>(i), Claim {{0}, {1}, asks[i], ShortestPaths {}});
  }
  std::reverse(claims.begin(), claims.end());
  const OutputOptions options {.edge_flows = true, .residual = true, .edge_reservations = true, .by_source = true};
  const auto placement = place_priority(graph, claims, {}, {}, {}, {}, {}, options);
  Amount total = 0;
  for (const auto& [id, row] : placement.rows()) {
    total += row.delivered;
    EXPECT_EQ(row.call_delivered, row.delivered);
    EXPECT_EQ(row.call_undelivered, asks[static_cast<std::size_t>(id / 2)] - row.delivered);
    EXPECT_EQ(*row.edge_flows, (std::vector<Amount> {row.delivered}));
    EXPECT_EQ(*row.residual, (std::vector<Amount> {placement.service()[0]}));
    EXPECT_EQ(*row.edge_reservations, (std::vector<Amount> {0}));
    EXPECT_TRUE(row.by_source && row.by_source->size() == 1);
    if (row.by_source && !row.by_source->empty()) EXPECT_EQ(row.by_source->front().delivered, row.delivered);
  }
  EXPECT_EQ(total, capacity);
  EXPECT_EQ(vec(placement.service()), (std::vector<Amount> {0}));
  EXPECT_EQ(vec(placement.reservable()), (std::vector<Amount> {capacity}));
  return amounts(placement);
}

} // namespace

TEST(PriorityPlacement, SingleLinkWebsterPrefixes) {
  EXPECT_EQ(one_link(9, {10, 10}), (std::vector<Amount> {5, 4}));
  EXPECT_EQ(one_link(12, {16, 8}), (std::vector<Amount> {8, 4}));
  EXPECT_EQ(one_link(12, {4, 12}), (std::vector<Amount> {3, 9}));
  EXPECT_EQ(one_link(2, {100, 1, 1}), (std::vector<Amount> {2, 0, 0}));
  EXPECT_EQ(one_link(2, {2, 1}), (std::vector<Amount> {1, 1}));
  EXPECT_EQ(one_link(3, {1, 3, 3}), (std::vector<Amount> {1, 1, 1}));
  EXPECT_EQ(one_link(4, {1, 3, 3}), (std::vector<Amount> {1, 2, 1}));
  EXPECT_EQ(one_link(1, {(Amount {1} << 53) + 3, (Amount {1} << 53) + 4}), (std::vector<Amount> {0, 1}));
  EXPECT_EQ(one_link(9, {kDomainLimit - 1, kDomainLimit - 1, kDomainLimit - 1}), (std::vector<Amount> {3, 3, 3}));
  const Amount half = Amount {1} << 60;
  EXPECT_EQ(one_link(2 * half + 1, {kDomainLimit - 1, kDomainLimit - 1}), (std::vector<Amount> {half + 1, half}));
}

TEST(PriorityPlacement, FreeControllerTurnUpdatesOtherClaimsOnParallelLinks) {
  const Routing te = CentralizedTE {SourceAllocation::Optimized};
  const Routing shortest = ShortestPaths {.allocation = RouteAllocation::Optimized};
  for (const Amount second_cost : {1, 2}) {
    const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 1, 1}, {0, 1, 2, second_cost}}));
    const auto ids = id_of_input(*graph);
    for (const auto* routing : {&te, &shortest}) {
      // Only TE may leave shortest-path support for a more expensive link.
      if (routing == &shortest && second_cost != 1) continue;
      for (const bool zero_offer : {false, true}) {
        std::vector<std::pair<ClaimId, Claim>> claims {
            {9, {{0}, {1}, 2, *routing}}, {4, {{0}, {1}, 2, *routing}}};
        if (zero_offer) claims.emplace_back(12, Claim {{0}, {1}, 0, te});
        const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.edge_flows = true});
        EXPECT_EQ(amounts(p), zero_offer ? (std::vector<Amount> {2, 1, 0}) : (std::vector<Amount> {2, 1}));
        for (std::size_t row = 0; row < 2; ++row) {
          const auto& loads = *p.rows()[row].second.edge_flows;
          EXPECT_EQ(loads[static_cast<std::size_t>(ids[0])], row == 0 ? 1 : 0);
          EXPECT_EQ(loads[static_cast<std::size_t>(ids[1])], 1);
        }
        EXPECT_EQ(vec(p.service()), (std::vector<Amount> {0, 0}));
      }
    }
  }
}

TEST(PriorityPlacement, FreeControllersFindAFailingTurnFarFromTheEstimate) {
  // Both claims go 5 -> 2. The links out of 5 carry 1 + 4 and the links into 2 carry 3 + 2, so 5 units arrive
  // and offers of 10 and 15 share them 2 to 3. The estimate of the turn at which a shared link fills is too far
  // off here, and place_priority has to search for that turn. Other node numbers can choose other paths.
  const auto graph = std::make_shared<const Graph>(make_graph(6, {
      {0, 2, 3, 1}, {1, 2, 2, 1}, {3, 0, 3, 1}, {3, 1, 10, 1}, {4, 0, 1, 1}, {5, 4, 1, 1}, {5, 3, 4, 1}}));
  const auto ids = id_of_input(*graph);
  const CentralizedTE te {SourceAllocation::Optimized};
  const std::vector<std::pair<ClaimId, Claim>> claims {{0, {{5}, {2}, 10, te}}, {1, {{5}, {2}, 15, te}}};
  const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.edge_flows = true});
  EXPECT_EQ(amounts(p), (std::vector<Amount> {2, 3}));
  const auto service = vec(p.service());
  for (const std::size_t full : {0, 1, 5, 6}) EXPECT_EQ(service[static_cast<std::size_t>(ids[full])], 0);
}

TEST(PriorityPlacement, FreeControllerTieGoesToEarlierClaimRank) {
  const auto graph = std::make_shared<const Graph>(make_graph(4, {
      {3, 1, 1, 1}, {0, 2, 1, 1}, {1, 3, 1, 1}, {3, 0, 1, 1}, {1, 2, 1, 1}}));
  const auto ids = id_of_input(*graph);
  CentralizedTE te {SourceAllocation::Optimized};
  te.last_resort = std::make_shared<const Eligibility>(graph->eligibility({}, std::array {ids[4]}));
  // B takes the unmarked path 3-0-2 at key 1/6. Its next turn ties A
  // at 1/2, so the last unit through the marked link 1-2 belongs to A.
  const std::vector<std::pair<ClaimId, Claim>> claims {
      {9, {{3}, {2}, 3, te}}, {4, {{1}, {2}, 1, te}}};
  const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.edge_flows = true});
  EXPECT_EQ(p.rows()[0].first, 4);
  EXPECT_EQ(amounts(p), (std::vector<Amount> {1, 1}));
  const auto& a = *p.rows()[0].second.edge_flows;
  const auto& b = *p.rows()[1].second.edge_flows;
  EXPECT_EQ(a[static_cast<std::size_t>(ids[4])], 1);
  EXPECT_EQ(b[static_cast<std::size_t>(ids[4])], 0);
  EXPECT_EQ(b[static_cast<std::size_t>(ids[1])], 1);
  EXPECT_EQ(b[static_cast<std::size_t>(ids[3])], 1);
}

TEST(PriorityPlacement, OneTurnPerBucketAndExactOrderWithinIt) {
  // These adjacent rational priorities share a bucket but are not tied.
  const Amount a = kDomainLimit - 1, b = a - 1;
  EXPECT_EQ(detail::turn_bucket(0, a), detail::turn_bucket(0, b));
  EXPECT_LT(detail::compare_turns(0, a, 0, b), 0);
  for (const Amount offer : {Amount {1}, Amount {3}, Amount {1} << 53, a}) {
    for (const Amount x : {Amount {0}, offer / 2, offer - 1}) {
      const auto bucket = detail::turn_bucket(x, offer);
      EXPECT_EQ(detail::turns_before(bucket, offer), x);
      EXPECT_EQ(detail::turns_before(bucket + 1, offer), x + 1);
    }
    EXPECT_EQ(detail::turns_before(detail::kAfterAllTurns, offer), offer);
  }
}

TEST(PriorityPlacement, ChainAndNoRoute) {
  const auto graph = std::make_shared<const Graph>(make_graph(4, {{0, 1, 10, 1}, {1, 2, 10, 1}}));
  const std::vector<std::pair<ClaimId, Claim>> claims {
      {3, {{0}, {3}, 1, ShortestPaths {}}}, {2, {{1}, {2}, 10, ShortestPaths {}}},
      {1, {{0}, {2}, 10, ShortestPaths {}}}, {0, {{0}, {1}, 10, ShortestPaths {}}},
      {4, {{0}, {3}, 0, ShortestPaths {}}}};
  const auto placement = place_priority(graph, claims);
  EXPECT_EQ(amounts(placement), (std::vector<Amount> {5, 5, 5, 0, 0}));
  EXPECT_EQ(placement.rows()[3].second.termination, Termination::NoRoute);
  EXPECT_EQ(placement.rows()[4].second.termination, Termination::Complete);
  EXPECT_EQ(vec(placement.service()), (std::vector<Amount> {0, 0}));
}

TEST(PriorityPlacement, OrderedT1SpreadsThreeSetsAndKeepsOnlyActualHolds) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 10, 1}, {0, 1, 10, 2}}));
  const LspSet spec {{0}, {1}, DistributedTE {}};
  const std::vector<std::pair<LspSetId, LspSet>> sets {{12, spec}, {10, spec}, {11, spec}};
  const std::vector<std::pair<ClaimId, Claim>> claims {
      {2, mesh(10, {1}, {12})}, {0, mesh(10, {1}, {10})}, {1, mesh(10, {1}, {11})}};
  const auto p = place_priority(graph, claims, sets, {}, {}, {}, {}, {.edge_flows = true, .edge_reservations = true});
  EXPECT_EQ(amounts(p), (std::vector<Amount> {5, 10, 5}));
  EXPECT_EQ(vec(p.service()), (std::vector<Amount> {0, 0}));
  EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {0, 0}));
  for (std::size_t i = 0; i < p.rows().size(); ++i) {
    const auto& row = p.rows()[i].second;
    const std::vector<Amount> expected = i == 1 ? std::vector<Amount> {0, 10} : std::vector<Amount> {5, 0};
    EXPECT_EQ(*row.edge_flows, expected);
    EXPECT_EQ(*row.edge_reservations, expected);
  }
}

TEST(PriorityPlacement, ThresholdConsumesOnlyEarlierActualHolds) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 10, 1}}));
  DistributedTE routing;
  routing.min_unreserved_bandwidth = 8;
  const LspSet spec {{0}, {1}, routing};
  const std::vector<std::pair<LspSetId, LspSet>> sets {{10, spec}, {11, spec}};
  const std::vector<std::pair<ClaimId, Claim>> claims {{0, mesh(5, {1}, {10})}, {1, mesh(5, {1}, {11})}};
  const auto p = place_priority(graph, claims, sets, {}, {}, {}, {}, {.edge_reservations = true});
  EXPECT_EQ(amounts(p), (std::vector<Amount> {2, 5}));
  EXPECT_EQ(vec(p.service()), (std::vector<Amount> {3}));
  EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {3}));
  EXPECT_EQ(*p.rows()[0].second.edge_reservations, (std::vector<Amount> {2}));
  EXPECT_EQ(*p.rows()[1].second.edge_reservations, (std::vector<Amount> {5}));
}

TEST(PriorityPlacement, SharedSetSplitsOnceAndAttributesByClaimRank) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 1, 1}, {0, 1, 1, 2}}));
  const std::vector<std::pair<LspSetId, LspSet>> sets {
      {10, {{0}, {1}, DistributedTE {.tunnel_count = TunnelCount {2}}}}};
  const std::vector<std::pair<ClaimId, Claim>> claims {{4, mesh(1, {1}, {10})}, {2, mesh(1, {1}, {10})}};
  const auto p = place_priority(graph, claims, sets, {}, {}, {}, {},
      {.edge_flows = true, .edge_reservations = true, .program = true, .by_source = true});
  EXPECT_EQ(amounts(p), (std::vector<Amount> {1, 1}));
  EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {0, 0}));
  EXPECT_EQ(*p.rows()[0].second.edge_flows, (std::vector<Amount> {1, 0}));
  EXPECT_EQ(*p.rows()[1].second.edge_flows, (std::vector<Amount> {0, 1}));
  EXPECT_EQ(*p.rows()[0].second.edge_reservations, (std::vector<Amount> {1, 0}));
  EXPECT_EQ(*p.rows()[1].second.edge_reservations, (std::vector<Amount> {0, 1}));
  EXPECT_EQ(p.rows()[0].second.by_tunnel[0].delivered, 1);
  EXPECT_EQ(p.rows()[0].second.by_tunnel[1].delivered, 0);
  EXPECT_EQ(p.rows()[1].second.by_tunnel[0].delivered, 0);
  EXPECT_EQ(p.rows()[1].second.by_tunnel[1].delivered, 1);
  const auto& program = p.rows()[0].second.program;
  ASSERT_NE(program, nullptr);
  EXPECT_EQ(program, p.rows()[1].second.program);
  ASSERT_EQ(program->tunnels().size(), 2);
  for (const auto& tunnel : program->tunnels()) EXPECT_EQ(tunnel.reserved_bandwidth, 1);
  ASSERT_EQ(p.lsp_plans().size(), 1);
  const auto& [id, plan] = p.lsp_plans().front();
  EXPECT_EQ(id, 10);
  EXPECT_EQ(plan.total_reserved_bandwidth, 2);
  EXPECT_EQ(p.rows()[0].second.plan, plan);
  EXPECT_EQ(p.rows()[1].second.plan, plan);
}

TEST(PriorityPlacement, SharedSetUsesEveryMembersHardRestrictions) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 1, 1}, {0, 1, 1, 2}}));
  const std::vector<std::pair<LspSetId, LspSet>> sets {
      {10, {{0}, {1}, DistributedTE {.tunnel_count = TunnelCount {2}}}}};
  auto a = mesh(2, {1}, {10});
  const std::array<EdgeId, 1> cheap {0};
  a.eligibility = std::make_shared<const Eligibility>(graph->eligibility({}, cheap));
  // A has the later address but goes first by key. Both claims are eligible
  // only on the common path. The earlier inexpensive slot cannot exist.
  const std::vector<std::pair<ClaimId, Claim>> claims {{1, a}, {0, mesh(1, {1}, {10})}};
  const auto p = place_priority(graph, claims, sets, {}, {}, {}, {}, {.edge_flows = true, .edge_reservations = true});
  EXPECT_EQ(amounts(p), (std::vector<Amount> {0, 1}));
  EXPECT_EQ(vec(p.service()), (std::vector<Amount> {1, 0}));
  EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {1, 0}));
  EXPECT_EQ(*p.rows()[1].second.edge_flows, (std::vector<Amount> {0, 1}));
}

TEST(PriorityPlacement, TooWideSetDesignRemainsFiniteAndClips) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 9, 1}}));
  const std::vector<std::pair<LspSetId, LspSet>> sets {{10, {{0}, {1}, DistributedTE {}}}};
  std::vector<std::pair<ClaimId, Claim>> claims;
  for (ClaimId i = 0; i < 5; ++i) claims.emplace_back(i, mesh(kDomainLimit - 1, {1}, {10}));
  const auto p = place_priority(graph, claims, sets);
  EXPECT_EQ(amounts(p), (std::vector<Amount> {2, 2, 2, 2, 1}));
  EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {0}));
}

TEST(PriorityPlacement, AlternateTailsPreserveTheEarlierCheaperChoice) {
  const auto graph = std::make_shared<const Graph>(make_graph(3, {{0, 1, 1, 1}, {0, 2, 1, 2}}));
  for (const bool reserve : {false, true}) {
    CentralizedTE t2(SourceAllocation::Equal);
    t2.tunnel_count = TunnelCount {1};
    const Routing routing = reserve ? Routing {DistributedTE {}} : Routing {t2};
    const std::vector<std::pair<LspSetId, LspSet>> sets {{10, {{0}, {1}, routing}}, {11, {{0}, {2}, routing}}};
    const std::vector<std::pair<ClaimId, Claim>> claims {{0, mesh(1, {1, 2}, {11, 10})}, {1, mesh(1, {1}, {10})}};
    const auto p = place_priority(graph, claims, sets, {}, {}, {}, {}, {.edge_flows = true, .program = true});
    EXPECT_EQ(amounts(p), (std::vector<Amount> {1, 0}));
    EXPECT_EQ(vec(p.service()), (std::vector<Amount> {0, 1}));
    EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {reserve ? 0 : 1, 1}));
    const auto& program = p.rows()[0].second.program;
    ASSERT_NE(program, nullptr);
    ASSERT_EQ(program->tunnels().size(), 2);
    EXPECT_EQ(program->tunnels()[0].edges, std::vector<EdgeId> {0});
    EXPECT_EQ(program->tunnels()[1].edges, std::vector<EdgeId> {1});
    EXPECT_EQ(program->tunnels()[0].planned_bandwidth, reserve ? 0 : 1);
    EXPECT_EQ(program->tunnels()[1].planned_bandwidth, reserve ? 0 : 1);
    EXPECT_FALSE(p.rows()[0].second.plan);
    ASSERT_EQ(p.lsp_plans().size(), 2);
  }
}

TEST(PriorityPlacement, MarkedT1ChoosesTheDeliveringWholeLayout) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 10, 1}, {0, 1, 10, 2}}));
  DistributedTE routing;
  const std::array<EdgeId, 1> marked {0};
  routing.last_resort = std::make_shared<const Eligibility>(graph->eligibility({}, marked));
  const std::vector<std::pair<LspSetId, LspSet>> sets {{10, {{0}, {1}, routing}}};
  const std::vector<std::pair<ClaimId, Claim>> claims {{0, mesh(4, {1}, {10})}};
  const std::array<Amount, 2> service {10, 0};
  const auto p = place_priority(graph, claims, sets, {}, service);
  EXPECT_EQ(amounts(p), (std::vector<Amount> {4}));
  EXPECT_EQ(vec(p.service()), (std::vector<Amount> {6, 0}));
  EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {6, 10}));

  // The wide offer is larger than 2^64. It still compares full delivery
  // on the two paths, not the widths that the layout planned.
  std::vector<std::pair<ClaimId, Claim>> wide;
  for (ClaimId i = 0; i < 5; ++i) wide.emplace_back(i, mesh(kDomainLimit - 1, {1}, {10}));
  const auto huge = place_priority(graph, wide, sets, {}, service);
  EXPECT_EQ(amounts(huge), (std::vector<Amount> {2, 2, 2, 2, 2}));
  EXPECT_EQ(vec(huge.service()), (std::vector<Amount> {0, 0}));
  EXPECT_EQ(vec(huge.reservable()), (std::vector<Amount> {0, 10}));
}

TEST(PriorityPlacement, T2LaysOutOnEntryService) {
  for (const auto cap : {10, 16}) {
    const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, cap, 1}}));
    for (bool up_to : {false, true}) {
      CentralizedTE routing(SourceAllocation::Equal);
      routing.tunnel_count = TunnelCount {16, up_to};
      const std::vector<std::pair<LspSetId, LspSet>> sets {{10, {{0}, {1}, routing}}};
      const std::vector<std::pair<ClaimId, Claim>> claims {{0, mesh(5, {1}, {10})}};
      const auto p = place_priority(graph, claims, sets, {}, {}, {}, {}, {.program = true});
      EXPECT_EQ(amounts(p), (std::vector<Amount> {5}));
      EXPECT_EQ(vec(p.reservable()), (std::vector<Amount> {cap}));
      EXPECT_EQ(vec(p.plannable()), (std::vector<Amount> {cap - 5}));
      const std::int64_t count = up_to ? 1 : 16;  // eleven of the sixteen have a share of zero
      EXPECT_EQ(p.rows()[0].second.by_tunnel.size(), static_cast<std::size_t>(count));
      ASSERT_EQ(p.lsp_plans().size(), 1);
      EXPECT_EQ(p.lsp_plans()[0].second.by_head, (std::vector<HeadPlan> {{0, Counter128 {0, 5}, count, count, 5}}));
    }
  }
}

// Two sets on one link of 10. Without designs each is planned for the claim that may use both, and
// the first takes what the second would need. Designs give each its part.
TEST(PriorityPlacement, DesignsReplaceTheSumOfTheOffers) {
  const auto graph = std::make_shared<const Graph>(make_graph(4, {{0, 1, 10, 1}, {1, 2, 9, 1}, {1, 3, 9, 1}}));
  CentralizedTE routing(SourceAllocation::Equal);
  routing.tunnel_count = TunnelCount {1};
  const std::vector<std::pair<LspSetId, LspSet>> sets {{0, {{0}, {2}, routing}}, {1, {{0}, {3}, routing}}};
  const std::vector<std::pair<ClaimId, Claim>> claims {{0, mesh(8, {2}, {0})}, {1, mesh(2, {3}, {1})}};
  using Designs = std::vector<std::pair<LspSetId, std::optional<Amount>>>;
  const auto plans = [&](const Designs& designs) {
    const auto p = place_priority(graph, claims, sets, designs, {}, {}, {}, {.program = true});
    std::vector<std::pair<std::optional<Counter128>, std::optional<Amount>>> out;
    for (const auto& [id, plan] : p.lsp_plans()) out.emplace_back(plan.design_demand, plan.total_planned_bandwidth);
    return out;
  };
  const auto c = [](std::uint64_t x) { return Counter128 {0, x}; };
  EXPECT_EQ(plans({}), (decltype(plans({})) {{c(8), 8}, {c(2), 2}}));
  EXPECT_EQ(plans({{0, 3}}), (decltype(plans({})) {{c(3), 3}, {c(2), 2}}));
  EXPECT_EQ(plans({{0, std::nullopt}}), (decltype(plans({})) {{std::nullopt, 9}, {c(2), 1}}));
  EXPECT_THROW((void)plans({{2, 1}}), std::invalid_argument);
  EXPECT_THROW((void)plans({{0, -1}}), std::invalid_argument);
  EXPECT_THROW((void)plans({{0, 1}, {0, 2}}), std::invalid_argument);
  EXPECT_THROW((void)place_lsp_sets(graph, sets, Designs {{0, 1}}), std::invalid_argument);
}

// Three claims send 2, 1 and 1 units over two tunnels laid for 8. In one sequence, each tunnel gets
// 2 units, and the plan of 4 on each stays out of what the next priority can plan on.
TEST(PriorityPlacement, PinnedSetsShareLaidTunnels) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 5, 1}, {0, 1, 5, 2}}));
  CentralizedTE routing(SourceAllocation::Equal);
  routing.tunnel_count = TunnelCount {2};
  const std::vector<std::pair<LspSetId, LspSet>> planned {{3, {{0}, {1}, routing}}};
  const std::vector<std::pair<ClaimId, Claim>> design {{0, mesh(8, {1}, {3})}};
  const std::vector<std::pair<ClaimId, Claim>> claims {{0, mesh(2, {1}, {3})}, {1, mesh(1, {1}, {3})}, {2, mesh(1, {1}, {3})}};
  const auto first = place_priority(graph, design, planned, {}, {}, {}, {}, {.program = true});
  ASSERT_EQ(first.lsp_programs().size(), 1);
  const auto [id, program] = first.lsp_programs()[0];
  EXPECT_EQ(id, 3);

  const std::vector<std::pair<LspSetId, LspSet>> laid {{3, {{0}, {1}, Pinned {program}}}};
  const auto p = place_priority(graph, claims, laid, {}, {}, {}, {}, {.edge_flows = true, .program = true});
  const auto e = id_of_input(*graph);
  const auto flows = [&](std::size_t row) {
    const auto& x = *p.rows()[row].second.edge_flows;
    return std::pair(x[static_cast<std::size_t>(e[0])], x[static_cast<std::size_t>(e[1])]);
  };
  EXPECT_EQ(amounts(p), (std::vector<Amount> {2, 1, 1}));
  EXPECT_EQ(flows(0), (std::pair<Amount, Amount> {1, 1}));
  EXPECT_EQ(flows(1), (std::pair<Amount, Amount> {1, 0}));
  EXPECT_EQ(flows(2), (std::pair<Amount, Amount> {0, 1}));
  EXPECT_EQ(std::vector<Amount>(p.plannable().begin(), p.plannable().end()), (std::vector<Amount> {1, 1}));
  EXPECT_TRUE(p.lsp_plans().empty());
  EXPECT_EQ(p.rows()[0].second.program, program);

  using Designs = std::vector<std::pair<LspSetId, std::optional<Amount>>>;
  EXPECT_THROW((void)place_priority(graph, claims, laid, Designs {{3, 1}}), std::invalid_argument);
  EXPECT_THROW((void)place_lsp_sets(graph, laid, Designs {{3, 1}}), std::invalid_argument);
  const auto without = std::make_shared<const Eligibility>(graph->eligibility({}, std::array<EdgeId, 1> {e[0]}));
  const std::vector<std::pair<LspSetId, LspSet>> excluded {{3, {{0}, {1}, Pinned {program}, without}}};
  EXPECT_THROW((void)place_priority(graph, claims, excluded), std::invalid_argument);
}

TEST(PriorityPlacement, CapacityReturnRepricesOnlyASuccessfullyGrowingRow) {
  const Routing routing = CentralizedTE {SourceAllocation::Optimized};
  const std::vector<std::pair<ClaimId, Claim>> claims {
      {0, {{0}, {3}, 20, routing}}, {1, {{1}, {2}, 10, routing}}};
  for (Amount expensive : {Amount {0}, Amount {3}, Amount {10}}) {
    std::vector<InEdge> links {
        {0, 1, 10, 1}, {1, 2, 10, 1}, {2, 3, 10, 1}, {1, 3, 10, 5}, {0, 2, 10, 5}};
    if (expensive != 0) links.push_back({1, 2, expensive, 100});
    const auto graph = std::make_shared<const Graph>(make_graph(4, links));
    const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.edge_flows = true, .program = true, .by_source = true});
    ASSERT_EQ(amounts(p), (std::vector<Amount> {20, 10}));
    const auto& a = p.rows()[0].second;
    const auto& b = p.rows()[1].second;
    EXPECT_EQ(*a.marginal_cost_curve, (std::vector<std::pair<Cost, Amount>> {{3, 7}, {6, 6}, {9, 7}}));
    EXPECT_EQ(*a.total_cost, (Counter128 {0, 120}));
    EXPECT_EQ((*a.edge_flows)[static_cast<std::size_t>(id_of_input(*graph)[1])], 0);
    if (expensive == 10) {
      EXPECT_EQ(*b.marginal_cost_curve, (std::vector<std::pair<Cost, Amount>> {{1, 3}, {100, 7}}));
      EXPECT_EQ(*b.total_cost, (Counter128 {0, 703}));
    } else {
      EXPECT_EQ(*b.marginal_cost_curve, (std::vector<std::pair<Cost, Amount>> {{1, 10}}));
      EXPECT_EQ(*b.total_cost, (Counter128 {0, 10}));
      auto cheap_only = claims.back();
      if (expensive != 0) {
        cheap_only.second.eligibility = std::make_shared<const Eligibility>(
            graph->eligibility({}, std::array<EdgeId, 1> {id_of_input(*graph)[5]}));
      }
      const auto junior = place_priority(graph, std::span(&cheap_only, 1), {}, {}, p.service());
      EXPECT_EQ(amounts(junior), (std::vector<Amount> {0}));
    }
  }
}

TEST(PriorityPlacement, MixedRosterRetriesAfterRelease) {
  const auto graph = std::make_shared<const Graph>(make_graph(4, {
      {0, 1, 10, 1}, {1, 2, 10, 1}, {2, 3, 10, 1}, {1, 3, 10, 5}, {0, 2, 10, 5}}));
  const Routing te = CentralizedTE {SourceAllocation::Optimized};
  const std::vector<std::pair<ClaimId, Claim>> claims {
      {0, {{0}, {3}, 20, te}}, {1, {{1}, {2}, 10, te}}, {2, {{0}, {1}, 0, ShortestPaths {}}}};
  const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.edge_flows = true});
  // B can take three cheap units before A's reroute releases the other seven.
  ASSERT_EQ(amounts(p), (std::vector<Amount> {20, 10, 0}));
  const auto ids = id_of_input(*graph);
  const auto& b = p.rows()[1].second;
  EXPECT_EQ((*b.edge_flows)[static_cast<std::size_t>(ids[1])], 10);
  EXPECT_EQ(*b.marginal_cost_curve, (std::vector<std::pair<Cost, Amount>> {{1, 10}}));
}

TEST(PriorityPlacement, FailedReturningTurnKeepsFlowAndCurve) {
  const auto graph = std::make_shared<const Graph>(make_graph(5, {
      {0, 1, 10, 1}, {1, 2, 10, 1}, {2, 3, 10, 1}, {1, 3, 10, 5}, {0, 2, 10, 5},
      {1, 2, 3, 100}, {2, 4, 6, 1}}));
  const Routing routing = CentralizedTE {SourceAllocation::Optimized};
  std::vector<std::pair<ClaimId, Claim>> claims {
      {0, {{0}, {3}, 20, routing}}, {1, {{1}, {4}, 10, routing}}};
  const auto ids = id_of_input(*graph);
  for (const bool mixed : {false, true}) {
    if (mixed) claims.emplace_back(2, Claim {{0}, {1}, 0, ShortestPaths {}});
    const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.edge_flows = true, .min_cut = true, .program = true});
    EXPECT_EQ(amounts(p), mixed ? (std::vector<Amount> {20, 6, 0}) : (std::vector<Amount> {20, 6}));
    const auto& b = p.rows()[1].second;
    EXPECT_EQ(*b.marginal_cost_curve, (std::vector<std::pair<Cost, Amount>> {{2, 3}, {101, 3}}));
    EXPECT_EQ(*b.total_cost, (Counter128 {0, 309}));
    EXPECT_EQ((*b.edge_flows)[static_cast<std::size_t>(ids[1])], 3);
    EXPECT_EQ((*b.edge_flows)[static_cast<std::size_t>(ids[5])], 3);
    ASSERT_TRUE(b.min_cut);
    EXPECT_EQ(*b.min_cut, (std::vector<EdgeId> {ids[3], ids[2], ids[6]}));
  }
}

TEST(PriorityPlacement, MarginalsDifferFromInstalledPathCosts) {
  const auto graph = std::make_shared<const Graph>(make_graph(4, {
      {0, 1, 1, 1}, {1, 2, 1, 1}, {2, 3, 1, 1}, {0, 2, 1, 4}, {1, 3, 1, 4}}));
  const std::vector<std::pair<ClaimId, Claim>> claims {{0, {{0}, {3}, 2, CentralizedTE {SourceAllocation::Optimized}}}};
  const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.program = true});
  const auto& result = p.rows()[0].second;
  EXPECT_EQ(result.delivered, 2);
  EXPECT_EQ(*result.marginal_cost_curve, (std::vector<std::pair<Cost, Amount>> {{3, 1}, {7, 1}}));
  ASSERT_EQ(result.program->tunnels().size(), 2U);
  EXPECT_EQ(result.program->tunnels()[0].path_cost, 5);
  EXPECT_EQ(result.program->tunnels()[1].path_cost, 5);
}

TEST(PriorityPlacement, MarkedFirstCanDecreaseOrdinaryMarginal) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 1, 1}, {0, 1, 1, 10}}));
  CentralizedTE controller(SourceAllocation::Optimized);
  controller.last_resort = std::make_shared<const Eligibility>(graph->eligibility({}, std::array<EdgeId, 1> {0}));
  const std::vector<std::pair<ClaimId, Claim>> claims {{0, {{0}, {1}, 2, controller}}};
  const auto p = place_priority(graph, claims);
  EXPECT_EQ(amounts(p), (std::vector<Amount> {2}));
  EXPECT_EQ(*p.rows()[0].second.marginal_cost_curve, (std::vector<std::pair<Cost, Amount>> {{10, 1}, {1, 1}}));
}

TEST(PriorityPlacement, FixedAndFreeHaveOneAddressTie) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 1, 2}}));
  const std::vector<std::pair<ClaimId, Claim>> claims {
      {10, {{0}, {1}, 1, ShortestPaths {}}}, {2, {{0}, {1}, 1, CentralizedTE {SourceAllocation::Optimized}}}};
  EXPECT_EQ(amounts(place_priority(graph, claims)), (std::vector<Amount> {1, 0}));
}

TEST(PriorityPlacement, PrescribedSupplyAndThePhysicalCut) {
  const auto graph = std::make_shared<const Graph>(make_graph(3, {{0, 2, 1, 1}, {1, 2, 4, 2}}));
  for (auto supply : {SourceAllocation::Equal, SourceAllocation::Weighted, SourceAllocation::Optimized}) {
    CentralizedTE routing(supply);
    if (supply == SourceAllocation::Weighted) {
      routing.source_weights = std::make_shared<const std::vector<Amount>>(std::vector<Amount> {1, 3, 0});
    }
    const std::vector<std::pair<ClaimId, Claim>> claims {{0, {{0, 1}, {2}, 4, routing}}};
    const auto p = place_priority(graph, claims, {}, {}, {}, {}, {}, {.edge_flows = true, .min_cut = true, .by_source = true});
    EXPECT_EQ(amounts(p), (std::vector<Amount> {supply == SourceAllocation::Equal ? 2 : 4}));
    EXPECT_EQ(*p.rows()[0].second.edge_flows,
              (std::vector<Amount> {1, supply == SourceAllocation::Equal ? 1 : 3}));
    EXPECT_FALSE(p.rows()[0].second.min_cut);
    EXPECT_EQ(p.rows()[0].second.marginal_cost_curve.has_value(), supply == SourceAllocation::Optimized);
  }
  const std::vector<std::pair<ClaimId, Claim>> exact_cap {
      {0, {{0}, {2}, 1, CentralizedTE {SourceAllocation::Optimized}}}};
  const auto p = place_priority(graph, exact_cap, {}, {}, {}, {}, {}, {.min_cut = true});
  EXPECT_EQ(amounts(p), (std::vector<Amount> {1}));
  EXPECT_EQ(p.rows()[0].second.min_cut, (std::optional<std::vector<EdgeId>> {{0}}));
}

TEST(PriorityPlacement, SpindleByAddress) {
  std::vector<InEdge> links;
  for (NodeId hub : {0, 1}) for (NodeId spoke : {2, 3, 4}) {
    links.push_back({hub, spoke, 24, 1});
    links.push_back({spoke, hub, 24, 1});
  }
  const auto graph = std::make_shared<const Graph>(make_graph(5, links));
  const Routing routing = CentralizedTE {SourceAllocation::Optimized};
  std::vector<std::pair<ClaimId, Claim>> claims;
  for (auto [s, t] : {std::pair {0, 1}, {1, 0}, {2, 3}, {2, 4}, {3, 2}, {3, 4}, {4, 2}, {4, 3}}) {
    claims.emplace_back(static_cast<ClaimId>(claims.size()), Claim {{s}, {t}, 24, routing});
  }
  const auto p = place_priority(graph, claims);
  EXPECT_EQ(amounts(p), (std::vector<Amount> {16, 16, 16, 16, 16, 24, 16, 24}));
  EXPECT_EQ(vec(p.service()), std::vector<Amount>(12, 0));
}

TEST(PriorityPlacement, ControlledCasesUseTheSameTurnsAndResidualService) {
  const auto graph = std::make_shared<const Graph>(make_graph(2, {{0, 1, 3, 1}, {0, 1, 2, 4}}));
  const auto& g = *graph;
  CasePriority older, younger;
  older.controlled = {{0, 1}};
  older.rows = {{0, 0, 4}, {0, 1, 4}};
  younger.controlled = {{0, 1}};
  younger.rows = {{0, 1, 1}};
  std::vector<PlacementCase> jobs(40);
  for (std::size_t i = 0; i < jobs.size(); ++i) {
    auto& job = jobs[i];
    job.costs = job.keep = true;
    if (i % 4 == 1) job.edges = {1};
    if (i % 4 == 2) job.nodes = job.excused = {1};
    if (i % 4 == 3) job.capacities = {{0, 2}};
  }
  const std::vector<Amount> order{0, 1};
  const auto batch = place_cases(g, {older, younger}, jobs, order, false, 8);
  for (std::size_t i = 0; i < jobs.size(); ++i) {
    const auto& job = jobs[i];
    const auto& result = batch.cases[i];
    const auto mask = std::make_shared<const Eligibility>(g.eligibility(job.nodes, job.edges));
    std::vector<Amount> service{3, 2};
    for (auto [e, n] : job.capacities) service[e] = n;
    for (EdgeId e = 0; e < 2; ++e) if (!mask->allows_edge(e)) service[e] = 0;
    const auto claim = Claim{{0}, {1}, 4, CentralizedTE{SourceAllocation::Optimized}, mask};
    const std::vector<std::pair<ClaimId, Claim>> claims{{0, claim}, {1, claim}};
    const auto reference = place_priority(graph, claims, {}, {}, service, {}, {}, {});
    auto expected = amounts(reference);
    expected.push_back(0);
    const auto column = [&](std::size_t j) {
      auto id = result.columns[j];
      return batch.columns[id == -2 ? batch.cases.front().columns[j] : id];
    };
    EXPECT_EQ(column(0), expected);
    EXPECT_EQ(column(1), job.nodes.empty() ? std::vector<Amount>({0, 0, 0}) : std::vector<Amount>({4, 4, 1}));
    EXPECT_EQ(column(3), column(1));
    std::vector<std::uint64_t> costs(3);
    for (auto [row, cost, units] : result.costs) costs[row] += static_cast<std::uint64_t>(cost * units);
    for (const auto& [id, row] : reference.rows()) EXPECT_EQ(costs[id], row.total_cost->lo);
    EXPECT_EQ(costs[2], 0);
  }
  int calls = 0;
  EXPECT_THROW((void)place_cases(g, {older}, jobs, order, false, 4, [&] {
    if (++calls == 3) throw std::runtime_error("interrupted");
  }), std::runtime_error);
}
