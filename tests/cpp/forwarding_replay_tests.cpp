#include <gtest/gtest.h>

#include <array>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "netgraph/core/detail/route_builders.hpp"
#include "netgraph/core/forwarding_replay.hpp"
#include "netgraph/core/priority_placement.hpp"

using namespace netgraph::core;

namespace {

using Pairs = std::vector<std::pair<EdgeId, Amount>>;
using Source = std::tuple<NodeId, Amount, Amount, Amount, Amount>;
using Entry = std::tuple<std::int32_t, NodeId, TunnelStatus, Amount, Amount, Amount>;

Graph graph(std::int32_t n, std::initializer_list<std::tuple<NodeId, NodeId, Amount>> edges) {
  std::vector<NodeId> tails, heads;
  std::vector<Amount> capacities;
  for (const auto& [tail, head, cap] : edges) {
    tails.push_back(tail);
    heads.push_back(head);
    capacities.push_back(cap);
  }
  return Graph(n, tails, heads, capacities, std::vector<Cost>(edges.size(), 1), 1.0);
}

RouteDefinition tunnel(const Graph& g, NodeId head, std::initializer_list<EdgeId> edges, Amount weight = 1) {
  std::vector<std::vector<EdgeId>> hops;
  for (EdgeId e : edges) hops.push_back({e});
  return {head, std::make_shared<const Path>(g, hops), weight};
}

std::shared_ptr<const PredecessorDAG> dag(const Graph& g, std::initializer_list<EdgeId> edges) {
  return std::make_shared<const PredecessorDAG>(
      detail::PredecessorDAGBuilder::of_edges(g, std::span<const EdgeId>(edges.begin(), edges.size())));
}

std::vector<Source> sources(const ForwardingDelivery& r) {
  Amount delivered = 0, lost_at_source = 0, lost_at_edge = 0;
  std::vector<Source> rows;
  for (const auto& s : r.by_source) {
    EXPECT_TRUE(s.offered.has_value());
    EXPECT_EQ(s.offered, s.admitted);
    EXPECT_EQ(s.admitted.hi | s.source_drops.hi | s.total_edge_drops.hi, 0U);
    EXPECT_EQ(s.admitted.lo, s.delivered + s.source_drops.lo + s.total_edge_drops.lo);
    rows.emplace_back(s.source, s.admitted.lo, s.delivered, s.source_drops.lo, s.total_edge_drops.lo);
    delivered += s.delivered;
    lost_at_source += static_cast<Amount>(s.source_drops.lo);
    lost_at_edge += static_cast<Amount>(s.total_edge_drops.lo);
  }
  EXPECT_EQ(r.delivered, delivered);
  EXPECT_EQ(r.source_drops, lost_at_source);
  EXPECT_EQ(lost_at_edge, std::accumulate(r.edge_drops.begin(), r.edge_drops.end(), Amount {0},
                                          [](Amount x, const auto& d) { return x + d.second; }));
  return rows;
}

std::vector<Entry> entries(const ForwardingDelivery& r) {
  std::vector<Entry> rows;
  for (const auto& t : r.by_tunnel) {
    EXPECT_EQ(t.assigned.hi | t.total_edge_drops.hi, 0U);
    rows.emplace_back(t.entry_id, t.head, t.status, t.assigned.lo, t.delivered, t.total_edge_drops.lo);
  }
  return rows;
}

ForwardingDelivery one(const Graph& g, const ForwardingReplay& row, const Eligibility* down = nullptr,
                       std::span<const NodeId> repair = {}, std::span<const NodeId> sw = {},
                       std::optional<std::span<const Amount>> capacities = std::nullopt) {
  auto rows = replay_forwarding(g, std::span<const ForwardingReplay>(&row, 1), down, repair, sw, capacities);
  return std::move(rows.at(0));
}

using enum TunnelStatus;

TEST(ForwardingReplay, PoolDoesNotMoveTrafficBetweenPhysicalSources) {
  const auto g = graph(4, {{0, 1, 10}, {0, 2, 10}, {1, 3, 10}, {2, 3, 10}});
  const auto p = ForwardingProgram::from_routes(g, std::array {0}, std::array {3},
                                                std::array {tunnel(g, 0, {0, 2}), tunnel(g, 0, {1, 3})});
  const ForwardingReplay row {p, {{1, 8}, {2, 8}}, {1, 0}};
  const auto down = g.eligibility({}, std::array {2});
  const auto r = one(g, row, &down, {}, std::array {1});
  EXPECT_EQ(sources(r), (std::vector<Source> {{1, 8, 0, 8, 0}, {2, 8, 8, 0, 0}}));
  EXPECT_EQ(entries(r), (std::vector<Entry> {{0, 0, Failed, 0, 0, 0}, {1, 0, Up, 8, 8, 0}}));
  EXPECT_EQ(r.edge_flows, (Pairs {{1, 8}, {3, 8}}));
  EXPECT_TRUE(r.edge_drops.empty());
  const auto kept = one(g, row, &down, {}, std::array {0, 2});
  EXPECT_EQ(sources(kept), (std::vector<Source> {{1, 8, 0, 0, 8}, {2, 8, 8, 0, 0}}));
  EXPECT_EQ(entries(kept).at(0), (Entry {0, 0, Blackholed, 8, 0, 8}));
  EXPECT_EQ(kept.edge_flows, (Pairs {{0, 8}, {1, 8}, {3, 8}}));
  EXPECT_EQ(kept.edge_drops, (Pairs {{2, 8}}));
}

TEST(ForwardingReplay, OrdinaryHeadsDoNotInherit) {
  const auto g = graph(3, {{0, 2, 10}, {1, 2, 10}});
  const auto p = ForwardingProgram::from_routes(g, std::array {0, 1}, std::array {2},
                                                std::array {tunnel(g, 0, {0}), tunnel(g, 1, {1})});
  const auto down = g.eligibility({}, std::array {0});
  const auto r = one(g, {p, {{0, 5}, {1, 5}}}, &down, {}, std::array {0});
  EXPECT_EQ(sources(r), (std::vector<Source> {{0, 5, 0, 5, 0}, {1, 5, 5, 0, 0}}));
  EXPECT_EQ(entries(r), (std::vector<Entry> {{0, 0, Failed, 0, 0, 0}, {1, 1, Up, 5, 5, 0}}));
  EXPECT_EQ(r.edge_flows, (Pairs {{1, 5}}));
  EXPECT_TRUE(r.edge_drops.empty());
}

TEST(ForwardingReplay, EachInstalledContextAtATailKeepsItsOwnMembers) {
  const auto g = graph(3, {{0, 1, 12}, {1, 2, 12}, {1, 2, 12}});
  const auto p = ForwardingProgram::from_routes(g, std::array {0}, std::array {2},
      std::array {RouteDefinition {0, dag(g, {0, 1, 2})}, RouteDefinition {0, dag(g, {0, 1})}});
  const auto down = g.eligibility({}, std::array {1});
  const auto r = one(g, {p, {{0, 12}}}, &down, std::array {1});
  EXPECT_EQ(sources(r), (std::vector<Source> {{0, 12, 6, 0, 6}}));
  EXPECT_EQ(r.edge_flows, (Pairs {{0, 12}, {2, 6}}));
  EXPECT_EQ(r.edge_drops, (Pairs {{1, 6}}));
  EXPECT_TRUE(r.by_tunnel.empty());
}

TEST(ForwardingReplay, RemoteBreakMovesToTheHeadOnlyWithSwitchover) {
  const auto g = std::make_shared<const Graph>(graph(3, {{0, 1, 8}, {1, 2, 8}}));
  FlowLedger ledger(g);
  FlowPolicy policy(ledger, std::array {0}, std::array {2}, {DistributedTE {.tunnel_count = TunnelCount {1}}});
  const auto healthy = policy.replace(8, std::nullopt, {.edge_reservations = true, .program = true});
  ASSERT_EQ(healthy.edge_reservations, (std::vector<Amount> {8, 8}));
  const ForwardingReplay row {healthy.program, {{0, 8}}};
  const auto down = g->eligibility({}, std::array {1});
  const auto switched = one(*g, row, &down, {}, std::array {0});
  EXPECT_EQ(sources(switched), (std::vector<Source> {{0, 8, 0, 8, 0}}));
  EXPECT_EQ(entries(switched), (std::vector<Entry> {{0, 0, Failed, 0, 0, 0}}));
  EXPECT_TRUE(switched.edge_flows.empty() && switched.edge_drops.empty());
  const auto kept = one(*g, row, &down, std::array {0, 1}, std::array {1});
  EXPECT_EQ(sources(kept), (std::vector<Source> {{0, 8, 0, 0, 8}}));
  EXPECT_EQ(entries(kept), (std::vector<Entry> {{0, 0, Blackholed, 8, 0, 8}}));
  EXPECT_EQ(kept.edge_flows, (Pairs {{0, 8}}));
  EXPECT_EQ(kept.edge_drops, (Pairs {{1, 8}}));
  const auto zero = one(*g, row, nullptr, {}, std::array {0}, std::array<Amount, 2> {8, 0});
  EXPECT_EQ(entries(zero), (std::vector<Entry> {{0, 0, Up, 8, 0, 8}}));
  EXPECT_EQ(sources(zero), sources(kept));
  EXPECT_EQ(zero.edge_flows, kept.edge_flows);
  EXPECT_EQ(zero.edge_drops, kept.edge_drops);
  EXPECT_EQ(policy.program(), healthy.program);
  EXPECT_EQ(policy.program()->tunnels().front().status, Up);
  EXPECT_EQ(policy.records().at(0).edge_reservations, (Pairs {{0, 8}, {1, 8}}));
}

TEST(ForwardingReplay, NodeFailureWithdrawsTheAdjacentNextHop) {
  const auto g = graph(4, {{0, 1, 10}, {0, 2, 10}, {1, 3, 10}, {2, 3, 10}});
  const auto p = ForwardingProgram::from_dag(g, std::array {0}, std::array {3}, dag(g, {0, 1, 2, 3}));
  const ForwardingReplay row {p, {{0, 10}}};
  const auto down = g.eligibility(std::array {1}, {});
  const auto repaired = one(g, row, &down, std::array {0});
  EXPECT_EQ(repaired.edge_flows, (Pairs {{1, 10}, {3, 10}}));
  EXPECT_TRUE(repaired.edge_drops.empty());
  const auto kept = one(g, row, &down);
  EXPECT_EQ(kept.delivered, 5);
  EXPECT_EQ(kept.edge_drops, (Pairs {{0, 5}}));
}

TEST(ForwardingReplay, RemoteNodeFailureWithdrawsTheTunnelAtItsHead) {
  const auto g = graph(4, {{0, 1, 10}, {1, 2, 10}, {2, 3, 10}});
  const auto p = ForwardingProgram::from_routes(g, std::array {0}, std::array {3},
                                                std::array {tunnel(g, 0, {0, 1, 2})});
  const ForwardingReplay row {p, {{0, 8}}};
  const auto down = g.eligibility(std::array {2}, {});
  const auto switched = one(g, row, &down, {}, std::array {0});
  EXPECT_EQ(switched.source_drops, 8);
  EXPECT_TRUE(switched.edge_flows.empty() && switched.edge_drops.empty());
  EXPECT_EQ(entries(switched), (std::vector<Entry> {{0, 0, Failed, 0, 0, 0}}));
  const auto kept = one(g, row, &down);
  EXPECT_EQ(kept.edge_flows, (Pairs {{0, 8}}));
  EXPECT_EQ(kept.edge_drops, (Pairs {{1, 8}}));
  EXPECT_EQ(entries(kept), (std::vector<Entry> {{0, 0, Blackholed, 8, 0, 8}}));
}

TEST(ForwardingReplay, OnlyTheSendingRouterMovesTheTwoLinkDrop) {
  const auto g = std::make_shared<const Graph>(graph(2, {{0, 1, 2}, {0, 1, 10}}));
  FlowLedger ledger(g);
  FlowPolicy policy(ledger, std::array {0}, std::array {1}, {ShortestPaths {}});
  const auto healthy = policy.replace(12, std::nullopt, {.program = true, .by_source = true});
  ASSERT_EQ(healthy.admitted.lo, 4U);
  const ForwardingReplay row {healthy.program, {{0, static_cast<Amount>(healthy.by_source->front().admitted.lo)}}};
  const auto down = g->eligibility({}, std::array {1});
  for (NodeId enabled : {0, 1}) {
    const auto r = one(*g, row, &down, std::array {enabled}, std::array {0});
    EXPECT_EQ(sources(r), (std::vector<Source> {{0, 4, 2, 0, 2}}));
    EXPECT_EQ(r.edge_flows, (Pairs {{0, 2}}));
    EXPECT_EQ(r.edge_drops, (Pairs {{enabled, 2}}));
  }
}

TEST(ForwardingReplay, PoolPreservesOddBudgetsWithSurvivorsAtBothHeads) {
  const auto g = graph(4, {{0, 1, 11}, {0, 2, 11}, {1, 3, 11}, {1, 3, 11}, {2, 3, 11}});
  const auto p = ForwardingProgram::from_routes(g, std::array {0}, std::array {3},
      std::array {tunnel(g, 0, {0, 2}), tunnel(g, 0, {0, 3}), tunnel(g, 0, {1, 4})});
  const auto down = g.eligibility({}, std::array {2});
  const auto r = one(g, {p, {{2, 3}, {1, 8}}, {0, 1}}, &down, {}, std::array {1});
  EXPECT_EQ(sources(r), (std::vector<Source> {{1, 8, 8, 0, 0}, {2, 3, 3, 0, 0}}));
  EXPECT_EQ(entries(r), (std::vector<Entry> {{0, 0, Failed, 0, 0, 0}, {1, 0, Up, 8, 8, 0}, {2, 0, Up, 3, 3, 0}}));
  EXPECT_EQ(r.edge_flows, (Pairs {{0, 8}, {1, 3}, {3, 8}, {4, 3}}));
  EXPECT_TRUE(r.edge_drops.empty());
}

TEST(ForwardingReplay, WeightedTieAndZeroPositiveSurvivors) {
  const auto g = graph(2, {{0, 1, 10}, {0, 1, 10}, {0, 1, 10}});
  const auto down = g.eligibility({}, std::array {0});
  constexpr Amount large = kDomainLimit - 1;
  for (const auto& weights : {std::vector<Amount> {1, 2, 2}, {large, large, large}, {1, 0, 0}}) {
    const auto p = ForwardingProgram::from_dag(g, std::array {0}, std::array {1}, dag(g, {0, 1, 2}),
        {.allocation = RouteAllocation::Weighted, .weight_basis = WeightBasis::Explicit, .edge_weights = weights});
    const auto r = one(g, {p, {{0, 5}}}, &down, std::array {0});
    EXPECT_EQ(r.edge_flows, (weights.back() != 0 ? Pairs {{1, 3}, {2, 2}} : Pairs {}));
    EXPECT_EQ(r.edge_drops, (weights.back() != 0 ? Pairs {} : Pairs {{0, 5}}));
  }
}

TEST(ForwardingReplay, SharesWithinOneBatchAndKeepsNoSurvivorSplit) {
  const auto g = graph(2, {{0, 1, 10}, {0, 1, 10}});
  const auto p = ForwardingProgram::from_dag(g, std::array {0}, std::array {1}, dag(g, {0, 1}));
  const ForwardingReplay row {p, {{0, 8}}};
  const auto down = g.eligibility({}, std::array {1});
  const auto all = g.eligibility(std::array {1}, {});
  EXPECT_TRUE(replay_forwarding(g, std::span<const ForwardingReplay> {}).empty());
  for (const auto& r : replay_forwarding(g, std::array {row, row}, &down, std::array {0})) {
    EXPECT_EQ(sources(r), (std::vector<Source> {{0, 8, 5, 0, 3}}));
    EXPECT_EQ(r.edge_drops, (Pairs {{0, 3}}));
  }
  for (const auto& r : replay_forwarding(g, std::array {row, row}, &down)) EXPECT_EQ(r.delivered, 4);
  EXPECT_EQ(replay_forwarding(g, std::array {row}, &down, std::array {0}).at(0).delivered, 8);
  EXPECT_EQ(one(g, row, &down, std::array {0}, {}, std::array<Amount, 2> {2, 10}).delivered, 2);
  EXPECT_EQ(one(g, {p, {{0, 5}}}, &all, std::array {0}).edge_drops, (Pairs {{0, 3}, {1, 2}}));
  EXPECT_EQ(sources(one(g, {p, {}}, &all)), (std::vector<Source> {{0, 0, 0, 0, 0}}));
}

TEST(ForwardingReplay, UnusableInstalledEntriesDoNotTakeAnotherSourcesTraffic) {
  const auto g = std::make_shared<const Graph>(graph(3, {{0, 2, 10}, {1, 2, 0}}));
  FlowLedger ledger(g);
  FlowPolicy policy(ledger, std::array {0, 1}, std::array {2},
                    {DistributedTE {.tunnel_count = TunnelCount {1}, .min_unreserved_bandwidth = 1}});
  const auto installed = policy.replace(10, std::nullopt, {.program = true});
  const auto r = one(*g, {installed.program, {{0, 5}, {1, 5}}});
  EXPECT_EQ(sources(r), (std::vector<Source> {{0, 5, 5, 0, 0}, {1, 5, 0, 5, 0}}));
  EXPECT_EQ(entries(r), (std::vector<Entry> {{0, 0, Up, 5, 5, 0}, {1, 1, InsufficientBandwidth, 0, 0, 0}}));
  EXPECT_EQ(r.edge_flows, (Pairs {{0, 5}}));
  EXPECT_TRUE(r.edge_drops.empty());
}

TEST(ForwardingReplay, InvalidInputsAreRefusedBeforeDelivery) {
  const auto g = graph(3, {{0, 1, 10}, {1, 2, 10}});
  const auto other = graph(3, {{0, 1, 10}, {1, 2, 10}});
  const auto p = ForwardingProgram::from_dag(g, std::array {0}, std::array {2}, dag(g, {0, 1}));
  const auto foreign = other.eligibility();
  const ForwardingReplay row {p, {{0, 5}}};
  EXPECT_THROW(one(g, row, nullptr, {}, {}, std::vector<Amount> {}), std::invalid_argument);
  EXPECT_THROW(one(other, row), std::invalid_argument);
  EXPECT_THROW(one(g, row, &foreign), std::invalid_argument);
  EXPECT_THROW(one(g, {}), std::invalid_argument);
  EXPECT_THROW(one(g, row, nullptr, std::array {3}), std::invalid_argument);
  EXPECT_THROW(one(g, row, nullptr, {}, {}, std::array<Amount, 1> {10}), std::invalid_argument);
  EXPECT_THROW(one(g, row, nullptr, {}, {}, (std::array<Amount, 2> {10, 11})), std::invalid_argument);
  EXPECT_THROW((void)one(g, {p, {{0, -1}}}), std::invalid_argument);
  EXPECT_THROW((void)one(g, {p, {{1, 5}}}), std::invalid_argument);
  EXPECT_THROW((void)one(g, {p, {{0, 0}, {0, 5}}}), std::invalid_argument);
  EXPECT_THROW((void)one(g, {p, {}, {0}}), std::invalid_argument);
  EXPECT_EQ(one(g, row).edge_flows, (Pairs {{0, 5}, {1, 5}}));
}

TEST(ForwardingReplay, PriorityUsesInstalledCapacitiesOrNativeOverride) {
  const auto g = std::make_shared<const Graph>(graph(2, {{0, 1, 6}}));
  const std::array claims {std::pair {ClaimId {0}, Claim {{0}, {1}, 3, ShortestPaths {}}}};
  const auto priority = place_priority(g, claims, {}, {}, {}, {}, {}, OutputOptions {.program = true});
  EXPECT_THROW((void)replay_forwarding(*g, priority, nullptr, {}, {}, std::span<const Amount> {}), std::invalid_argument);
  const auto rows = replay_forwarding(*g, priority);
  ASSERT_EQ(rows.size(), 1U);
  EXPECT_EQ(rows[0].delivered, 3);
  EXPECT_EQ(rows[0].edge_flows, (Pairs {{0, 3}}));

  const auto limited = replay_forwarding(*g, priority, nullptr, {}, {}, std::array<Amount, 1> {1});
  ASSERT_EQ(limited.size(), 1U);
  EXPECT_EQ(limited[0].delivered, 1);
  EXPECT_EQ(limited[0].edge_flows, (Pairs {{0, 1}}));
  EXPECT_EQ(limited[0].edge_drops, (Pairs {{0, 2}}));
}

} // namespace
