// T2 (CentralizedTE(tunnel_count=TunnelCount(N)), TunnelCount(L, up_to)): a controller lays the tunnels of
// all heads in rounds (docs/semantics.md, "T2: tunnels of a controller"): order, ties, headroom,
// count selection, operations, programs, replays and stale forwarding, records, rows, flags and
// terminations, T2's evaluators, the numeric ranges of its sums, zero offers and everything masked.
// The worked examples are in contract_examples_tests.cpp. Every expected value is derived by hand
// from those rules, never from a build; the property test compares random small cases with
// t2_reference (test_utils.hpp), which enumerates the paths and calls none of the library's code.
#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <memory>
#include <numeric>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "netgraph/core/detail/ledger_access.hpp"
#include "netgraph/core/detail/policy_engine.hpp"
#include "netgraph/core/detail/private_hooks.hpp"
#include "netgraph/core/detail/tunnel_setup.hpp"
#include "netgraph/core/evaluators.hpp"
#include "netgraph/core/flow_ledger.hpp"
#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/forwarding_program.hpp"
#include "netgraph/core/placement_cases.hpp"
#include "netgraph/core/priority_placement.hpp"
#include "test_utils.hpp"

using namespace netgraph::core;
using namespace netgraph::core::test;

namespace {

constexpr Admission LOSSLESS = Admission::Lossless;
constexpr Admission LOSSY = Admission::Lossy;
constexpr TunnelStatus UP = TunnelStatus::Up;
constexpr TunnelStatus SMALL = TunnelStatus::InsufficientBandwidth;
constexpr TunnelStatus FAILED = TunnelStatus::Failed;
constexpr TunnelStatus BLACKHOLED = TunnelStatus::Blackholed;
const std::optional<Amount> INF;  // +inf
const std::optional<std::optional<Amount>> UNLIMITED {std::in_place, std::nullopt};  // design +inf

using Amounts = std::vector<Amount>;
using Edges = std::vector<EdgeId>;
using Pairs = std::vector<std::pair<EdgeId, Amount>>;
using SourceRow = std::tuple<NodeId, Amount, Amount, Amount, Amount, Amount>;

std::shared_ptr<const Graph> ordered(std::int32_t n, const std::vector<InEdge>& rows) {
  auto g = shared(make_graph(n, rows));
  for (std::size_t i = 0; i < rows.size(); ++i) EXPECT_EQ(g->input_positions()[i], static_cast<std::int32_t>(i));
  return g;
}

// T2: CentralizedTE with N tunnels per head (the equal source allocation unless given).
FlowPolicyConfig t2(std::int64_t n, Admission a = LOSSLESS, bool headroom = false, bool up_to = false,
                    SourceAllocation source = SourceAllocation::Equal) {
  return {centralized(source, {}, TunnelCount {n, up_to}, headroom), a};
}

Amount lo(const Counter128& c) {
  EXPECT_EQ(c.hi, 0U);
  return static_cast<Amount>(c.lo);
}
Amount lo(const std::optional<Counter128>& c) { return c.has_value() ? lo(*c) : -1; }
Int128 wide(const Counter128& c) { return int128_of(static_cast<std::int64_t>(c.hi), c.lo); }

std::vector<SourceRow> source_rows(const PlacementResult& r) {
  std::vector<SourceRow> out;
  for (const auto& s : r.by_source.value()) out.emplace_back(s.source, lo(s.offered), lo(s.admitted), s.delivered, lo(s.source_drops), lo(s.total_edge_drops));
  return out;
}
std::vector<Edges> routes(const ForwardingProgram& p) {
  std::vector<Edges> out;
  for (const auto& t : p.tunnels()) out.push_back(t.edges.value_or(Edges {}));
  return out;
}
std::vector<std::int32_t> indices(const ForwardingProgram& p) {
  std::vector<std::int32_t> out;
  for (const auto& t : p.tunnels()) out.push_back(t.entry_id);
  return out;
}
Amounts planned(const PlacementResult& r) {
  Amounts out;
  for (const auto& t : r.program->tunnels()) out.push_back(t.planned_bandwidth);
  return out;
}
std::vector<TunnelStatus> row_statuses(const PlacementResult& r) {
  std::vector<TunnelStatus> out;
  for (const auto& t : r.by_tunnel) out.push_back(t.status);
  return out;
}

struct Pol {
  std::shared_ptr<FlowLedger> ledger;
  std::unique_ptr<FlowPolicy> p;
  FlowPolicy* operator->() const { return p.get(); }
};
Pol make(const std::shared_ptr<const Graph>& g, std::vector<NodeId> s, std::vector<NodeId> d, const FlowPolicyConfig& c,
         const Eligibility* elig = nullptr, std::shared_ptr<FlowLedger> ledger = nullptr) {
  Pol out;
  out.ledger = ledger ? std::move(ledger) : std::make_shared<FlowLedger>(g);
  out.p = std::make_unique<FlowPolicy>(*out.ledger, s, d, c, elig);
  return out;
}

const std::vector<InEdge> kG1 = {{0, 1, 8192, 1}, {0, 2, 40960, 1}, {1, 3, 8192, 1}, {2, 3, 40960, 1}};
std::shared_ptr<const Graph> g1() { return ordered(4, kG1); }
std::shared_ptr<const Graph> one10() { return ordered(2, {{0, 1, 10, 1}}); }
std::shared_ptr<const Graph> twoh(Amount a, Amount b) { return ordered(3, {{0, 2, a, 1}, {1, 2, b, 1}}); }
// Sixteen tunnels of 3072 on G1 with prefer_headroom: thirteen fit the wide way and two the narrow
// one, where the last is planned with the 2048 that are left.
bool narrow(std::size_t tunnel) { return tunnel == 4 || tunnel == 10 || tunnel == 15; }
std::vector<Edges> g1_paths() {
  std::vector<Edges> out;
  for (std::size_t i = 0; i < 16; ++i) out.push_back(narrow(i) ? Edges {0, 2} : Edges {1, 3});
  return out;
}

// ---------------------------------------------------------------- order, ties and headroom

// The G1 call (G1 at q = 2^-12, N = 16, prefer_headroom, Lossy replace(49152)).
TEST(T2Layout, ContractCall) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16, LOSSY, true));
  const auto r = p->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  ASSERT_TRUE(r.plan.has_value());
  const auto& pl = *r.plan;
  EXPECT_EQ(pl.design_demand, (Counter128 {0, 49152}));
  EXPECT_EQ(pl.by_head, (std::vector<HeadPlan> {{0, Counter128 {0, 49152}, 16, 16, 48128}}));
  EXPECT_EQ(pl.total_reserved_bandwidth, 0);
  EXPECT_EQ(pl.total_planned_bandwidth, 48128);
  EXPECT_EQ(lo(pl.total_tunnel_cost), 32);
  EXPECT_EQ(lo(pl.headroom_penalty), 76879914588);
  EXPECT_EQ(pl.max_lossless_offer, 43695);  // 16 * 2730 + 15: the narrow way passes 2731 + 2731 + 2730
  EXPECT_EQ(r.call_delivered, 48128);
  EXPECT_EQ(routes(*r.program), g1_paths());
  Amounts delivered;
  for (std::size_t i = 0; i < 16; ++i) {
    if (narrow(i)) delivered.push_back(r.by_tunnel[i].delivered);
    else EXPECT_EQ(r.by_tunnel[i].delivered, 3072);
  }
  EXPECT_EQ(delivered, (Amounts {2731, 2731, 2730}));
  EXPECT_EQ(r.call_edge_drops, (Pairs {{0, 1024}}));
  EXPECT_FALSE(r.reservations_changed);
}

// A plan books nothing: no hold, no edge_reservations.
TEST(LedgerProjections, T2BooksNothing) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16, LOSSY, true));
  (void)p->replace(Amount {49152});
  EXPECT_EQ(p.ledger->reserved(), (Amounts {0, 0, 0, 0}));
  EXPECT_EQ(p.ledger->unreserved(), (Amounts {8192, 40960, 8192, 40960}));
  for (const auto& rec : p->records()) EXPECT_TRUE(rec.edge_reservations.empty());
  EXPECT_EQ(p->records().size(), 16U);
}

// Without prefer_headroom a cost tie goes to the smallest keys, as long as the share fits.
TEST(T2Layout, HeadroomOff) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16, LOSSY));
  const auto r = p->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  std::vector<Edges> want(2, Edges {0, 2});
  want.insert(want.end(), 13, Edges {1, 3});
  want.push_back({0, 2});
  EXPECT_EQ(routes(*r.program), want);
  EXPECT_EQ(r.plan->max_lossless_offer, 43695);
  EXPECT_EQ(r.call_delivered, 48128);
  EXPECT_FALSE(r.plan->headroom_penalty.has_value());
  auto q = make(g, {0}, {3}, t2(16));
  const auto s = q->replace(INF, Amount {8192}, OutputOptions {.program = true});
  EXPECT_EQ(planned(s), Amounts(16, 512));
  EXPECT_EQ(routes(*s.program), std::vector<Edges>(16, Edges {0, 2}));
  EXPECT_EQ(s.plan->max_lossless_offer, 8192);
  // Links of 4 and 12: the second tunnel leaves 2 / 12 in use on the wide one, less than 1 / 4.
  const auto par = ordered(2, {{0, 1, 4, 1}, {0, 1, 12, 1}});
  auto h = make(par, {0}, {1}, t2(2, LOSSLESS, true));
  const auto a = h->replace(INF, Amount {2}, OutputOptions {.program = true});
  EXPECT_EQ(routes(*a.program), (std::vector<Edges> {{1}, {1}}));
  EXPECT_EQ(a.plan->max_lossless_offer, 12);
  EXPECT_EQ(lo(a.plan->headroom_penalty), 357913941 + 715827882);
  auto c = make(par, {0}, {1}, t2(2));
  const auto b = c->replace(INF, Amount {2}, OutputOptions {.program = true});
  EXPECT_EQ(routes(*b.program), (std::vector<Edges> {{0}, {0}}));
  EXPECT_EQ(b.plan->max_lossless_offer, 4);
}

// A tunnel takes the cheapest way that is left for it and moves no earlier one: the first takes
// 0-1-2-3, which blocks both other ways. Used capacity counts for the headroom: one link of 10 with
// 6 units free and two tunnels of 2 is used by 6 / 10 and then 8 / 10.
TEST(T2Layout, EarlierTunnelsStay) {
  const auto g = ordered(4, {{0, 1, 1, 1}, {0, 2, 1, 5}, {1, 2, 1, 1}, {1, 3, 1, 5}, {2, 3, 1, 1}});
  auto p = make(g, {0}, {3}, t2(2));
  const auto r = p->replace(Amount {2}, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(planned(r), (Amounts {1, 0}));
  EXPECT_EQ(routes(*r.program), (std::vector<Edges> {{0, 2, 4}, {}}));
  EXPECT_EQ(lo(r.plan->total_tunnel_cost), 3);
  EXPECT_EQ(r.call_delivered, 1);
  const auto one = one10();
  const Amounts six {6};
  auto q = make(one, {0}, {1}, t2(2, LOSSLESS, true), nullptr, std::make_shared<FlowLedger>(one, six));
  const auto s = q->replace(INF, Amount {4}, OutputOptions {.program = true});
  EXPECT_EQ(planned(s), (Amounts {2, 2}));
  EXPECT_EQ(lo(s.plan->headroom_penalty), 2576980377 + 3435973836);
}

// Heads behind 3 and 8: the tunnels in round order, local indices 0, 0, 1, 1.
TEST(T2Layout, RoundIndices) {
  const auto g = ordered(3, {{0, 2, 3, 1}, {1, 2, 8, 1}});
  auto p = make(g, {0, 1}, {2}, t2(2));
  const auto r = p->replace(INF, Amount {6}, OutputOptions {.program = true});
  std::vector<std::tuple<std::int32_t, NodeId, std::int32_t, Edges>> got;
  for (const auto& t : r.program->tunnels()) got.emplace_back(t.entry_id, t.head, t.local_index, *t.edges);
  EXPECT_EQ(got, (std::vector<std::tuple<std::int32_t, NodeId, std::int32_t, Edges>> {
                     {0, 0, 0, {0}}, {1, 1, 0, {1}}, {2, 0, 1, {0}}, {3, 1, 1, {1}}}));
}

std::vector<std::pair<NodeId, Edges>> head_routes(const ForwardingProgram& p) {
  std::vector<std::pair<NodeId, Edges>> out;
  for (const auto& t : p.tunnels()) out.emplace_back(t.head, t.edges.value_or(Edges {}));
  return out;
}

// Equal ways of two links, one unit each: head 0 goes first and takes the one with the smallest
// EdgeId, and head 1 the one that is left.
TEST(T2Layout, HeadsTakeTurns) {
  const auto a = ordered(6, {{0, 2, 1, 1}, {0, 4, 1, 1}, {1, 2, 1, 1}, {1, 5, 1, 1}, {2, 3, 1, 1}, {4, 3, 1, 1}, {5, 3, 1, 1}});
  const auto b = ordered(6, {{0, 2, 1, 1}, {0, 5, 1, 1}, {1, 2, 1, 1}, {1, 4, 1, 1}, {2, 3, 1, 1}, {4, 3, 1, 1}, {5, 3, 1, 1}});
  for (const bool headroom : {false, true}) {
    auto p = make(a, {0, 1}, {3}, t2(1, LOSSLESS, headroom));
    EXPECT_EQ(head_routes(*p->replace(INF, std::nullopt, OutputOptions {.program = true}).program), (std::vector<std::pair<NodeId, Edges>> {{0, {0, 4}}, {1, {3, 6}}}));
    auto q = make(b, {0, 1}, {3}, t2(1, LOSSLESS, headroom));
    EXPECT_EQ(head_routes(*q->replace(INF, std::nullopt, OutputOptions {.program = true}).program), (std::vector<std::pair<NodeId, Edges>> {{0, {0, 4}}, {1, {3, 5}}}));
  }
}

// Of two ways of equal cost the one with fewer links goes first, before the smallest keys.
TEST(T2Layout, FewestLinksBeforeKeys) {
  auto p = make(ordered(3, {{0, 1, 1, 1}, {0, 2, 1, 2}, {1, 2, 1, 1}}), {0}, {2}, t2(1));
  EXPECT_EQ(routes(*p->replace(INF, std::nullopt, OutputOptions {.program = true}).program), (std::vector<Edges> {{1}}));
  auto q = make(ordered(4, {{0, 1, 1, 1}, {0, 3, 1, 3}, {1, 2, 1, 1}, {2, 3, 1, 1}}), {0}, {3}, t2(1));
  EXPECT_EQ(routes(*q->replace(INF, std::nullopt, OutputOptions {.program = true}).program), (std::vector<Edges> {{1}}));
}

// The route cost above 2^64 (WIDE: one link of 16 at cost 2^61 + 1, N = 16, D = 16).
TEST(T2Layout, WideRouteCost) {
  const auto g = ordered(2, {{0, 1, 16, (Cost {1} << 61) + 1}});
  auto p = make(g, {0}, {1}, t2(16));
  const auto r = p->replace(INF, Amount {16});
  ASSERT_TRUE(r.plan->total_tunnel_cost.has_value());
  EXPECT_EQ(wide(*r.plan->total_tunnel_cost), Int128(16) * Int128((std::int64_t {1} << 61) + 1));
  EXPECT_EQ(r.plan->total_tunnel_cost->hi, 2U);
}

// Ten tunnels of one unit on a link of 10: floor(2^32 j / 10) for j = 1..10, the last exactly 2^32.
// 55 * 2^32 / 10 minus the dropped fractions (0.6, 0.2, 0.8, 0.4, 0, 0.6, 0.2, 0.8, 0.4, 0: 4 in all).
TEST(T2Layout, PenaltyBound) {
  auto p = make(one10(), {0}, {1}, t2(10, LOSSLESS, true));
  const auto r = p->replace(INF, Amount {10});
  EXPECT_EQ(lo(r.plan->headroom_penalty), 23622320124);
}

// An edge whose headroom does not count is free for the penalty and keeps its cost, also in a copy
// and after a move of the graph, which owns the marks.
TEST(T2Layout, ExemptEdges) {
  const NodeId src[] {0, 1}, dst[] {1, 2};
  const Amount cap[] {8, 2};
  const Cost cost[] {3, 5};
  std::int32_t exempt[] {0};
  const Graph marked(3, src, dst, cap, cost, 1.0, exempt);
  exempt[0] = 1;
  Graph copy(marked);
  const auto moved = std::make_shared<const Graph>(std::move(copy));
  EXPECT_EQ(copy.num_edges(), 0);  // NOLINT(bugprone-use-after-move)
  for (const auto& g : {std::make_shared<const Graph>(marked), moved}) {
    auto p = make(g, {0}, {2}, t2(1, LOSSLESS, true));
    const auto r = p->replace(Amount {1});
    EXPECT_EQ(lo(r.plan->headroom_penalty), Amount {1} << 31);
    EXPECT_EQ(lo(r.plan->total_tunnel_cost), 8);
  }
}

// The older pair needs two units, so only 0-1-3 fits. Cutting its feeder
// frees 1-3. At equal cost the direct edge wins on hops. Even a dearer edge
// wins if the original tunnel did not fit its whole share.
TEST(T2Batch, NewlyWideEdgeMustBeStrictlyDearerAndTheOldShareWhole) {
  const auto routing = centralized(SourceAllocation::Equal, {}, TunnelCount {1, false});
  for (const Cost cost : {1, 2, 3}) {
    const auto g = ordered(4, {{0, 1, 2, 1}, {1, 2, 1, 1}, {1, 3, 2, cost}, {2, 3, 1, 1}});
    for (const Amount offer : {1, 2}) {
      const CasePriority older {{{{0}, {3}, routing}}, {{0, 0, 2}}};
      const CasePriority later {{{{1}, {3}, routing}}, {{0, 0, offer}}};
      std::vector<PlacementCase> jobs(3);
      jobs[1].edges = jobs[2].edges = {0};
#if NETGRAPH_CORE_PRIVATE_HOOKS
      detail::earlier_turns.store(0);
#endif
      const auto out = place_cases(*g, {older, later}, jobs, Amounts{0, 1, 2, 3}, true, 2);
      EXPECT_EQ(out.cases[0].paths, (Edges{0, 2, 1, 3}));
      const bool reuse = cost > 2 && offer == 1;
      for (const auto i : {1, 2}) {
        EXPECT_EQ(out.cases[i].paths, (reuse ? Edges{1, 3} : Edges{2}));
        EXPECT_EQ(out.cases[i].totals.back()[1], offer);
      }
#if NETGRAPH_CORE_PRIVATE_HOOKS
      EXPECT_EQ(detail::earlier_turns.load(), reuse ? 2U : 0U);
#endif
    }
  }
}

TEST(T2Batch, EqualQueueCostsSettleBothSuffixesBeforeChoosingTheFirstEdge) {
  // Both two-hop paths cost three. The first edge leads to the dearer
  // suffix. Node 4 can reach the tail but has no prefix from the head.
  const auto g = ordered(5, {{0, 1, 1, 1}, {0, 2, 1, 2}, {1, 3, 1, 2}, {2, 3, 1, 1}, {4, 3, 1, kL62 - 7}});
  const auto routing = centralized(SourceAllocation::Equal, {}, TunnelCount {1, false});
  const CasePriority priority {{{{0}, {3}, routing}}, {{0, 0, 1}}};
  std::vector<PlacementCase> jobs(5);
  jobs[1].edges = {2};
  jobs[2].edges = {3};
  jobs[3].edges = {0, 1};
  jobs[4].edges = {4};
  const auto out = place_cases(*g, {priority}, jobs, Amounts{0, 1, 2, 3, 4}, true, 4);
  EXPECT_EQ(out.cases[0].paths, (Edges{0, 2}));
  EXPECT_EQ(out.cases[1].paths, (Edges{1, 3}));
  EXPECT_EQ(out.cases[2].paths, (Edges{0, 2}));
  EXPECT_TRUE(out.cases[3].paths.empty());
  EXPECT_EQ(out.cases[4].paths, (Edges{0, 2}));
}

// ---------------------------------------------------------------- up to L

// A neighbour that already fits gets more tunnels when it is in the way. Links of 1 and 5 (dearer),
// demands of 2 and 4, up to 2 tunnels each: with one tunnel for head 0, one of the shares of head 1
// does not fit. Two for both fill 1 + 5.
TEST(T2UpTo, ANeighbourInTheWayGrows) {
  const auto g = ordered(4, {{0, 2, 9, 1}, {1, 2, 9, 1}, {2, 3, 1, 1}, {2, 3, 5, 2}});
  CentralizedTE routing(SourceAllocation::Equal);
  routing.tunnel_count = TunnelCount {2, true};
  const std::vector<std::pair<LspSetId, LspSet>> sets {{0, {{0}, {3}, routing}}, {1, {{1}, {3}, routing}}};
  const std::vector<std::pair<LspSetId, std::optional<Amount>>> designs {{0, 2}, {1, 4}};
  const auto r = place_lsp_sets(g, sets, designs);
  ASSERT_EQ(r.sets.size(), 2U);
  for (std::size_t i = 0; i < 2; ++i) {
    ASSERT_EQ(r.sets[i].second.plan.by_head.size(), 1U);
    EXPECT_EQ(r.sets[i].second.plan.by_head[0].tunnel_count, 2);
    EXPECT_EQ(r.sets[i].second.plan.by_head[0].bandwidth, designs[i].second);
  }
  EXPECT_EQ(r.plannable, (Amounts {7, 5, 0, 0}));
}

// Three parallel links of 6, 5 and 4, D = 11, up to 3: one tunnel plans 6, two have the shares 6 and 5.
TEST(T2UpTo, ReachesTheDesignExactly) {
  const auto g = ordered(2, {{0, 1, 6, 1}, {0, 1, 5, 1}, {0, 1, 4, 1}});
  auto p = make(g, {0}, {1}, t2(3, LOSSLESS, false, true));
  const auto r = p->replace(Amount {11}, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(planned(r), (Amounts {6, 5}));
  EXPECT_EQ(routes(*r.program), (std::vector<Edges> {{0}, {1}}));
  EXPECT_EQ(r.call_delivered, 11);
}

// As much as fits: the second tunnel of G1 takes all that is left, and a third would add nothing.
TEST(T2UpTo, Unlimited) {
  auto p = make(g1(), {0}, {3}, t2(6, LOSSLESS, true, true));
  const auto r = p->replace(INF, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(planned(r), (Amounts {40960, 8192}));
  EXPECT_EQ(r.call_delivered, 16385);
  EXPECT_EQ(r.plan->design_demand, std::nullopt);
  EXPECT_EQ(r.plan->by_head, (std::vector<HeadPlan> {{0, std::nullopt, 2, 2, 49152}}));
}

// ---------------------------------------------------------------- operations (U)

// An unlimited design (D = offer = +inf): two tunnels take everything, the others are not set up, and
// equal shares stop at the narrow way.
TEST(T2Operations, UnlimitedDesign) {
  auto p = make(g1(), {0}, {3}, t2(16, LOSSLESS, true));
  const auto r = p->replace(INF);
  EXPECT_EQ(r.plan->design_demand, std::nullopt);
  EXPECT_EQ(r.plan->by_head, (std::vector<HeadPlan> {{0, std::nullopt, 16, 2, 49152}}));
  EXPECT_EQ(r.call_delivered, 16385);
  EXPECT_EQ(r.termination, Termination::Exhausted);
}

// No head has capacity: every tunnel is down (one per head with "up to"), and the offer is lost at
// the heads (Lossy COMPLETE, Lossless EXHAUSTED).
TEST(T2Operations, NoCapacity) {
  const auto g = twoh(0, 0);
  for (const bool up : {false, true}) {
    for (const auto a : {LOSSY, LOSSLESS}) {
      auto p = make(g, {0, 1}, {2}, t2(up ? 3 : 2, a, false, up));
      const auto r = p->replace(Amount {10}, Amount {10}, OutputOptions {.program = true, .by_source = true});
      const auto& pl = *r.plan;
      const std::int64_t count = up ? 1 : 2;
      EXPECT_EQ(pl.by_head, (std::vector<HeadPlan> {{0, Counter128 {0, 5}, count, 0, 0}, {1, Counter128 {0, 5}, count, 0, 0}}));
      EXPECT_EQ(pl.total_planned_bandwidth, 0);
      EXPECT_EQ(lo(pl.total_tunnel_cost), 0);
      EXPECT_FALSE(pl.headroom_penalty.has_value());
      EXPECT_EQ(pl.max_lossless_offer, 0);
      EXPECT_EQ(r.program->tunnels().size(), static_cast<std::size_t>(2 * count));
      for (const auto& t : r.program->tunnels()) EXPECT_EQ(t.status, SMALL);
      EXPECT_EQ(r.call_delivered, 0);
      if (a == LOSSY) {
        EXPECT_EQ(r.call_source_drops, 10);
        EXPECT_EQ(r.termination, Termination::Complete);
        EXPECT_EQ(source_rows(r), (std::vector<SourceRow> {{0, 5, 5, 0, 5, 0}, {1, 5, 5, 0, 5, 0}}));
      } else {
        EXPECT_EQ(r.termination, Termination::Exhausted);
      }
    }
  }
}

// Head 0 has one unit for sixteen tunnels: the first tunnel takes it, and the head sends everything
// over that one. A forward keeps the tunnels and the plan.
TEST(T2Operations, MoreTunnelsThanUnits) {
  const auto g = twoh(1, 100);
  for (const auto a : {LOSSY, LOSSLESS}) {
    auto p = make(g, {0, 1}, {2}, t2(16, a));
    const auto r = p->replace(Amount {200}, Amount {200}, OutputOptions {.program = true, .by_source = true});
    EXPECT_EQ(r.plan->by_head,
              (std::vector<HeadPlan> {{0, Counter128 {0, 100}, 16, 1, 1}, {1, Counter128 {0, 100}, 16, 16, 100}}));
    ASSERT_NE(p->program(), nullptr);
    const auto f = p->forward(Amount {10}, nullptr, OutputOptions {.program = true, .by_source = true});
    if (a == LOSSY) {
      EXPECT_EQ(source_rows(r), (std::vector<SourceRow> {{0, 100, 100, 1, 0, 99}, {1, 100, 100, 100, 0, 0}}));
      EXPECT_EQ(source_rows(f), (std::vector<SourceRow> {{0, 5, 5, 1, 0, 4}, {1, 5, 5, 5, 0, 0}}));
      EXPECT_EQ(f.termination, Termination::Complete);
    } else {
      EXPECT_EQ(r.call_delivered, 2);
      EXPECT_EQ(r.termination, Termination::Exhausted);
      EXPECT_EQ(f.call_delivered, 2);
      EXPECT_EQ(f.termination, Termination::Exhausted);
    }
    EXPECT_EQ(f.plan, r.plan);
  }
}

// The tunnels of a head without capacity are down and keep their indices, rows and records.
TEST(T2Operations, HeadWithoutCapacity) {
  auto p = make(twoh(0, 10), {0, 1}, {2}, t2(2, LOSSY));
  const auto r = p->replace(Amount {10}, Amount {10}, OutputOptions {.program = true, .by_source = true});
  EXPECT_EQ(indices(*r.program), (std::vector<std::int32_t> {0, 1, 2, 3}));
  EXPECT_EQ(row_statuses(r), (std::vector<TunnelStatus> {SMALL, UP, SMALL, UP}));
  EXPECT_EQ(source_rows(r), (std::vector<SourceRow> {{0, 5, 5, 0, 5, 0}, {1, 5, 5, 5, 0, 0}}));
  std::vector<std::optional<std::int32_t>> entries;
  for (const auto& rec : p->records()) entries.push_back(rec.entry_id);
  std::sort(entries.begin(), entries.end());
  EXPECT_EQ(entries, (std::vector<std::optional<std::int32_t>> {0, 1, 2, 3}));
}

// OPTIMIZED with one source is the EQUAL calculation; equal sources.
TEST(T2Operations, OptimizedOneSource) {
  const auto g = g1();
  auto a = make(g, {0}, {3}, t2(16, LOSSY, true));
  auto b = make(g, {0}, {3}, t2(16, LOSSY, true, false, SourceAllocation::Optimized));
  const auto ra = a->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  const auto rb = b->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(ra.plan, rb.plan);
  EXPECT_EQ(routes(*ra.program), routes(*rb.program));
  EXPECT_EQ(ra.by_tunnel, rb.by_tunnel);
  EXPECT_EQ(ra.call_edge_drops, rb.call_edge_drops);
  EXPECT_EQ(std::get<CentralizedTE>(b->config().routing).source_allocation, SourceAllocation::Optimized);
  EXPECT_FALSE(rb.program->source_weights().has_value());
}

// Heads behind 2 and 10 with equal offers: head 0 limits both to 2, whatever is planned. Optimized
// CentralizedTE delivers 12 on the same network.
TEST(T2Operations, TwoHeadsEqualAgainstGlobal) {
  const auto g = twoh(2, 10);
  auto p = make(g, {0, 1}, {2}, t2(2));
  const auto r = p->replace(INF);
  EXPECT_EQ(r.plan->total_planned_bandwidth, 12);
  EXPECT_EQ(r.call_delivered, 4);
  EXPECT_EQ(evaluate_demand(*g, v({0, 1}), v({2}), EvaluationOptions {global_config()}).call_delivered, 12);
}

// An empty roster: NO_ROUTE, an empty program, a plan of zeros.
TEST(T2Operations, EmptyRoster) {
  const auto g = ordered(3, {{1, 2, 5, 1}});
  for (const auto a : {LOSSY, LOSSLESS}) {
    auto p = make(g, {0}, {2}, t2(2, a, true));
    const auto r = p->replace(Amount {5}, Amount {5}, OutputOptions {.program = true});
    EXPECT_EQ(r.termination, Termination::NoRoute);
    EXPECT_TRUE(r.program->tunnels().empty());
    EXPECT_TRUE(r.plan->by_head.empty());
    EXPECT_EQ(lo(r.plan->headroom_penalty), 0);
    EXPECT_EQ(r.plan->max_lossless_offer, 0);
  }
}

// A zero design: the tunnels are laid and planned with nothing.
TEST(T2Operations, ZeroDesign) {
  auto p = make(one10(), {0}, {1}, t2(2));
  const auto r = p->replace(Amount {0}, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(planned(r), (Amounts {0, 0}));
  EXPECT_EQ(routes(*r.program), (std::vector<Edges> {{0}, {0}}));
  EXPECT_EQ(r.call_delivered, 0);
  EXPECT_EQ(r.termination, Termination::Complete);
}

// Forward keeps the program and the plan, sets no flag.
TEST(T2Operations, Forward) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16, LOSSY, true));
  const auto first = p->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  const auto f = p->forward(Amount {32768}, nullptr, OutputOptions {.program = true});
  EXPECT_EQ(f.call_delivered, 32768);
  EXPECT_FALSE(f.routes_changed || f.weights_changed || f.reservations_changed);
  EXPECT_EQ(f.program, first.program);
  EXPECT_EQ(f.plan, first.plan);
  auto q = make(g, {0}, {3}, t2(16, LOSSLESS, true));
  (void)q->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(q->forward(INF, nullptr, OutputOptions {.program = true}).call_delivered, 43695);
}

// The same routes and weights with another plan: no flag (a plan is no reservation).
TEST(T2Operations, Flags) {
  const auto g = ordered(2, {{0, 1, 100, 1}, {0, 1, 100, 2}});
  auto p = make(g, {0}, {1}, t2(4, LOSSY, true));
  const auto a = p->replace(Amount {80});
  const auto b = p->replace(Amount {80}, Amount {8});
  EXPECT_FALSE(b.routes_changed || b.weights_changed || b.reservations_changed);
  EXPECT_EQ(a.plan->total_planned_bandwidth, 80);
  EXPECT_EQ(b.plan->total_planned_bandwidth, 8);
  // Shares of 30 fit the first link three times only.
  EXPECT_TRUE(p->replace(Amount {80}, Amount {120}).routes_changed);
}

// ---------------------------------------------------------------- validation (V)

// T2's row of the matrix, in order, at the policy and at an evaluator: the several-sources rule
// (OPTIMIZED with several input sources), counted before the mask; prefer_headroom without a tunnel
// count; then the cache (only ShortestPaths reads one). T2 accepts both admissions.
TEST(TunnelValidation, T2Matrix) {
  const auto g = twoh(10, 10);
  FlowLedger fg(g);
  const CentralizedTE tun = centralized(SourceAllocation::Equal, {}, TunnelCount {2});
  auto rejects = [&](FlowPolicyConfig c, const std::string& text, ShortestPathCache* cache = nullptr) {
    EXPECT_EQ(error_of([&] { FlowPolicy p(fg, v({0, 1}), v({2}), c, nullptr, cache); }), text);
    EXPECT_TRUE(detail::LedgerAccess::bound_policy_ids(fg).empty());
    if (cache == nullptr) EXPECT_EQ(error_of([&] { (void)evaluate_demand(*g, v({0, 1}), v({2}), EvaluationOptions {c}); }), text);
  };
  const std::string several = "CentralizedTE with tunnel_count and several sources requires source_allocation=EQUAL";
  const CentralizedTE optimized = centralized(SourceAllocation::Optimized, {}, TunnelCount {2});
  rejects({optimized}, several);
  rejects({centralized(SourceAllocation::Optimized, {}, TunnelCount {0})}, several);  // before the count
  rejects({centralized(SourceAllocation::Equal, {}, std::nullopt, true)}, "prefer_headroom requires tunnel_count");
  rejects({centralized(SourceAllocation::Equal, dag_of(*g, {0, 1}), std::nullopt, true)},
          "prefer_headroom requires tunnel_count");
  ShortestPathCache cache(*g);
  rejects({tun}, "CentralizedTE does not use ShortestPathCache", &cache);
  // The several-sources rule counts the input sources before the mask; one source with OPTIMIZED is
  // accepted (the same calculation).
  const auto mask = g->eligibility(std::vector<NodeId> {1}, {});
  EXPECT_EQ(error_of([&] { FlowPolicy p(fg, v({0, 1}), v({2}), {optimized}, &mask); }), several);
  EXPECT_EQ(error_of([&] { FlowPolicy p(fg, v({0, 0}), v({2}), {optimized}); }), "");
  // Accepted: both admissions, with and without prefer_headroom; the snapshot keeps the source
  // allocation as given.
  for (const auto a : {LOSSLESS, LOSSY}) {
    for (const bool h : {false, true}) EXPECT_EQ(error_of([&] { FlowPolicy p(fg, v({0, 1}), v({2}), t2(2, a, h)); }), "");
  }
  FlowPolicy p(fg, v({0, 1}), v({2}), FlowPolicyConfig {tun});
  EXPECT_EQ(std::get<CentralizedTE>(p.config().routing).source_allocation, SourceAllocation::Equal);
  EXPECT_EQ(std::string(detail::model_name(p.config().routing)), "CentralizedTE with tunnel_count");
}

// The count range for N and L; the tunnel limit with L for "up to".
TEST(TunnelValidation, T2CountAndLimit) {
  const auto g = one10();
  FlowLedger fg(g);
  for (const std::int64_t n : {0, 10001, -1}) {
    for (const bool up : {false, true}) {
      EXPECT_EQ(error_of([&] { FlowPolicy p(fg, v({0}), v({1}), t2(n, LOSSLESS, false, up)); }),
                "tunnel count must be in [1, 10000]");
    }
  }
  const auto fan = [](std::int32_t h) {
    std::vector<InEdge> rows;
    rows.reserve(static_cast<std::size_t>(h));
    for (std::int32_t i = 0; i < h; ++i) rows.push_back({i, h, 1, 1});
    return shared(make_graph(h + 1, rows));
  };
  const auto heads = [](std::int32_t h) {
    std::vector<NodeId> out(static_cast<std::size_t>(h));
    for (std::int32_t i = 0; i < h; ++i) out[static_cast<std::size_t>(i)] = i;
    return out;
  };
  const auto big = fan(107375);
  FlowLedger fb(big);
  for (const bool up : {false, true}) {
    EXPECT_EQ(error_of([&] { FlowPolicy p(fb, heads(107375), v({107375}), t2(10000, LOSSLESS, false, up)); }),
              "tunnel limit exceeded: 107375 heads x 10000 tunnels > 1073741823");
  }
  const auto ok = fan(107374);
  FlowLedger fo(ok);
  EXPECT_EQ(error_of([&] { FlowPolicy p(fo, heads(107374), v({107374}), t2(10000)); }), "");
}

// T2's operations and the design's domain, with their texts.
TEST(TunnelOperations, T2CallValidation) {
  auto p = make(one10(), {0}, {1}, t2(2));
  // The operation before the offer: also for an offer outside the domain.
  for (const Amount x : {Amount {5}, Amount {0}, Amount {-1}, kDomainLimit}) {
    EXPECT_EQ(error_of([&] { (void)p->place(x); }), "CentralizedTE with tunnel_count does not support incremental placement") << x;
  }
  EXPECT_EQ(error_of([&] { (void)p->forward(Amount {5}); }), "forward requires an installed program");
  for (const Amount d : {Amount {-1}, kL62}) {
    EXPECT_EQ(error_of([&] { (void)p->replace(Amount {5}, d); }),
              "design_demand must be an integer in [0, 2^62) or permitted +inf");
  }
  EXPECT_EQ(error_of([&] { (void)p->replace(Amount {-1}, Amount {-1}); }),
            "offer must be an integer in [0, 2^62) or permitted +inf");
  auto ly = make(one10(), {0}, {1}, t2(2, LOSSY));
  EXPECT_EQ(error_of([&] { (void)ly->replace(INF); }), "LOSSY forwarding requires a finite offer");
  EXPECT_EQ(error_of([&] { (void)p->replace(INF); }), "");
  EXPECT_EQ(error_of([&] { (void)p->evaluate(INF, UNLIMITED); }), "");
}

// No certificates; the plan only for the tunnel models.
TEST(TunnelOperations, T2NoCertificates) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16));
  const auto r = p->replace(INF, std::nullopt, result_outputs(OutputOptions {.min_cut = true}, true, false));
  EXPECT_FALSE(r.total_cost.has_value());
  EXPECT_FALSE(r.min_cut.has_value());
  EXPECT_FALSE(r.marginal_cost_curve.has_value());
  auto pin = make(g, {0}, {3}, FlowPolicyConfig {Pinned {r.program, nullptr}});
  EXPECT_FALSE(pin->replace(Amount {10}, std::nullopt, OutputOptions {.program = true}).plan.has_value());
  // An optimized-source-allocation T2 policy whose roster is empty (source 0 reaches nothing) reports no
  // certificate either, never an empty cut or curve: replace(5) is NO_ROUTE, replace(0) COMPLETE.
  auto empty = make(ordered(3, {{1, 2, 10, 1}}), {0}, {2}, t2(2, LOSSLESS, false, false, SourceAllocation::Optimized));
  for (const Amount offer : {Amount {5}, Amount {0}}) {
    SCOPED_TRACE(offer);
    const auto e = empty->replace(offer, std::nullopt, result_outputs(OutputOptions {.min_cut = true}, true, false));
    EXPECT_EQ(e.termination, offer > 0 ? Termination::NoRoute : Termination::Complete);
    EXPECT_EQ(e.call_delivered, 0);
    EXPECT_FALSE(e.total_cost.has_value());
    EXPECT_FALSE(e.min_cut.has_value());
    EXPECT_FALSE(e.marginal_cost_curve.has_value());
    ASSERT_TRUE(e.plan.has_value());
  }
}

// ---------------------------------------------------------------- programs (P)

// The masked-replay call: the G1 call's program replayed with e2 masked.
TEST(TunnelPrograms, T2Replay) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16, LOSSY, true));
  const auto base = p->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true}).program;
  const auto fail = g->eligibility({}, std::vector<EdgeId> {2});
  auto replay = make(g, {0}, {3}, FlowPolicyConfig {Pinned {base, nullptr}, LOSSY}, &fail);
  const auto r = replay->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  for (std::size_t i = 0; i < 16; ++i) EXPECT_EQ(r.by_tunnel[i].status, narrow(i) ? FAILED : UP);
  EXPECT_EQ(r.call_delivered, 40960);
  EXPECT_EQ(r.call_edge_drops, (Pairs {{1, 8192}}));
}

// The same program stale: e2 a black hole.
TEST(TunnelPrograms, T2Stale) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16, LOSSY, true));
  const auto base = p->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true}).program;
  const auto dark = std::make_shared<const Eligibility>(g->eligibility({}, std::vector<EdgeId> {2}));
  auto stale = make(g, {0}, {3}, FlowPolicyConfig {Pinned {base, dark}, LOSSY});
  const auto r = stale->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  for (std::size_t i = 0; i < 16; ++i) EXPECT_EQ(r.by_tunnel[i].status, narrow(i) ? BLACKHOLED : UP);
  EXPECT_EQ(r.call_edge_drops, (Pairs {{0, 1024}, {2, 8192}}));
  EXPECT_EQ(r.call_delivered, 39936);
  for (const auto& t : base->tunnels()) EXPECT_EQ(t.status, UP);
}

// The G1 call's tunnels: requested 0, reserved 0, planned, UP, weight 1; equal sources.
TEST(TunnelPrograms, T2Fields) {
  auto p = make(g1(), {0}, {3}, t2(16, LOSSY, true));
  const auto r = p->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  ASSERT_EQ(r.program->tunnels().size(), 16U);
  for (const auto& t : r.program->tunnels()) {
    EXPECT_EQ(t.requested_bandwidth, 0);
    EXPECT_EQ(t.reserved_bandwidth, 0);
    EXPECT_EQ(t.planned_bandwidth, t.entry_id < 15 ? 3072 : 2048);
    EXPECT_EQ(t.status, UP);
    EXPECT_EQ(t.weight, 1);
    EXPECT_EQ(t.destination, NodeId {3});
    EXPECT_EQ(t.path_cost, Cost {2});
  }
  EXPECT_FALSE(r.program->source_weights().has_value());
}

// The planned bandwidth is T2's alone: 0 on T1's tunnels, on a controller's paths (CentralizedTE,
// ShortestPaths Optimized) and on a supplied program's tunnels; Pinned over a T2 program keeps it.
TEST(TunnelPrograms, PlannedOnlyOnT2) {
  const auto g = twoh(2, 10);
  auto t1 = make(g, {0, 1}, {2}, FlowPolicyConfig {DistributedTE {.tunnel_count = TunnelCount {2}}, LOSSY});
  EXPECT_EQ(planned(t1->replace(12, 12, OutputOptions {.program = true})), (Amounts {0, 0, 0, 0}));
  auto global = make(g, {0, 1}, {2}, FlowPolicyConfig {centralized()});
  EXPECT_EQ(planned(global->place(12, OutputOptions {.program = true})), (Amounts {0, 0}));
  auto max_flow = make(g, {0, 1}, {2}, FlowPolicyConfig {shortest_paths(RouteAllocation::Optimized)});
  EXPECT_EQ(planned(max_flow->place(12, OutputOptions {.program = true})), (Amounts {0, 0}));
  const std::vector<NodeId> s {0, 1};
  const std::vector<NodeId> d {2};
  const std::vector<RouteDefinition> routes {{0, std::make_shared<const Path>(*g, std::vector<std::vector<EdgeId>> {{0}}), 1},
                                   {1, std::make_shared<const Path>(*g, std::vector<std::vector<EdgeId>> {{1}}), 1}};
  const auto supplied = ForwardingProgram::from_routes(*g, s, d, routes);
  auto pinned = make(g, {0, 1}, {2}, FlowPolicyConfig {Pinned {.program = supplied}, LOSSY});
  EXPECT_EQ(planned(pinned->replace(Amount {4}, std::nullopt, OutputOptions {.program = true})), (Amounts {0, 0}));
  auto tun = make(g, {0, 1}, {2}, t2(2));
  const auto laid = tun->replace(Amount {8}, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(planned(laid), (Amounts {1, 2, 1, 2}));
  auto replay = make(g, {0, 1}, {2}, FlowPolicyConfig {Pinned {.program = laid.program}, LOSSY});
  EXPECT_EQ(planned(replay->replace(Amount {4}, std::nullopt, OutputOptions {.program = true})), (Amounts {1, 2, 1, 2}));
}

// ---------------------------------------------------------------- evaluators (Q)

// The design rule of the evaluators (T2's design: the offer when finite, else unlimited);
// nothing shared between pairs.
TEST(TunnelEvaluators, T2Capacity) {
  const auto g = g1();
  auto err = [&](const EvaluationOptions& o) { return error_of([&] { (void)evaluate_demand(*g, v({0}), v({3}), o); }); };
  EvaluationOptions q {t2(16, LOSSLESS, true)};
  EXPECT_EQ(evaluate_demand(*g, v({0}), v({3}), q).call_delivered, 16385);
  q.design_demand = Amount {8192};
  EXPECT_EQ(evaluate_demand(*g, v({0}), v({3}), q).call_delivered, 46812);
  EvaluationOptions ly {t2(16, LOSSY, true)};
  ly.design_demand = Amount {49152};
  EXPECT_EQ(evaluate_demand(*g, v({0}), v({3}), ly).call_delivered, 48128);
  EvaluationOptions lo_ {t2(16, LOSSY, true)};
  lo_.offer = Amount {49152};
  EXPECT_EQ(evaluate_demand(*g, v({0}), v({3}), lo_).call_delivered, 48128);
  EXPECT_EQ(err(EvaluationOptions {t2(16, LOSSY, true)}), "CentralizedTE LOSSY evaluation requires a finite offer");
  EvaluationOptions unlimited {t2(16, LOSSY, true)};
  unlimited.design_demand = std::optional<Amount> {};
  EXPECT_EQ(err(unlimited), "CentralizedTE LOSSY evaluation requires a finite offer");
  // Lossless with a finite offer and no design: the design is the offer, the delivery up to it.
  EvaluationOptions offered {t2(16, LOSSLESS, true)};
  offered.offer = Amount {5};
  const auto r5 = evaluate_demand(*g, v({0}), v({3}), offered);
  EXPECT_EQ(r5.call_delivered, 5);
  EXPECT_EQ(r5.plan->design_demand, (Counter128 {0, 5}));
  const auto one = one10();
  const std::vector<std::pair<std::vector<NodeId>, std::vector<NodeId>>> pairs = {{v({0}), v({1})}, {v({0}), v({1})}};
  for (const std::int32_t workers : {1, 2}) {
    const auto rs = evaluate_pairs(*one, pairs, EvaluationOptions {t2(2)}, {}, workers);
    ASSERT_EQ(rs.size(), 2U);
    EXPECT_EQ(rs[0].call_delivered, 10);
    EXPECT_EQ(rs[1].call_delivered, 10);
  }
}

// T2 LOSSY's offer rule in all three evaluators: a finite offer is used as given, an absent
// one is the design if finite, and an explicit +inf is an error whatever the design (the offer's
// domain, checked before the design). One link of 10,
// N = 2: both tunnels share the link, so the Lossy delivery is min(offer, 10).
TEST(TunnelEvaluators, T2LossyOfferRule) {
  const auto g = one10();
  const std::optional<std::optional<Amount>> absent;
  const std::optional<std::optional<Amount>> inf {std::in_place, std::nullopt};
  const auto amount = [](Amount a) { return std::optional<std::optional<Amount>> {std::in_place, a}; };
  const std::string missing = "CentralizedTE LOSSY evaluation requires a finite offer";
  const std::string domain = "offer must be an integer in [0, 2^62)";
  struct Row {
    std::optional<std::optional<Amount>> design, offered;
    std::optional<Amount> delivered;  // nullopt: the error
    std::string text {};
  };
  const std::vector<Row> rows = {
      {absent, absent, {}, missing}, {amount(0), absent, 0},       {amount(4), absent, 4},       {inf, absent, {}, missing},
      {absent, inf, {}, domain},     {amount(0), inf, {}, domain}, {amount(4), inf, {}, domain}, {inf, inf, {}, domain},
      {absent, amount(0), 0},   {amount(4), amount(0), 0}, {inf, amount(0), 0},     {absent, amount(7), 7},
      {amount(0), amount(7), 7}, {amount(4), amount(7), 7}, {inf, amount(7), 7},
  };
  const std::vector<std::pair<std::vector<NodeId>, std::vector<NodeId>>> pairs = {{v({0}), v({1})}, {v({0}), v({1})}};
  for (const auto& row : rows) {
    EvaluationOptions q {t2(2, LOSSY)};
    q.design_demand = row.design;
    q.offer = row.offered;
    const std::string where = "design " + (row.design ? (*row.design ? std::to_string(**row.design) : "inf") : "absent") +
                              ", offered " +
                              (row.offered ? (*row.offered ? std::to_string(**row.offered) : "inf") : "absent");
    SCOPED_TRACE(where);
    if (!row.delivered) {
      EXPECT_EQ(error_of([&] { (void)evaluate_demand(*g, v({0}), v({1}), q); }), row.text);
      EXPECT_EQ(error_of([&] { (void)evaluate_pairs(*g, pairs, q, {}, 2); }), row.text);
      EXPECT_EQ(error_of([&] { (void)evaluate_edge_failures(*g, v({0}), v({1}), q, 2); }), row.text);
      continue;
    }
    EXPECT_EQ(evaluate_demand(*g, v({0}), v({1}), q).call_delivered, *row.delivered);
    const auto rs = evaluate_pairs(*g, pairs, q, {}, 2);
    ASSERT_EQ(rs.size(), 2U);
    EXPECT_EQ(rs[0].call_delivered, *row.delivered);
    EXPECT_EQ(rs[1].call_delivered, *row.delivered);
    EXPECT_EQ(evaluate_edge_failures(*g, v({0}), v({1}), q, 2).baseline.call_delivered, *row.delivered);
  }
}

// Deleting head 0's link without capacity removes it from the roster (loss -10);
// every allowed link is a candidate.
TEST(TunnelEvaluators, T2Sensitivity) {
  EvaluationOptions q {t2(2)};
  q.design_demand = Amount {10};
  for (const std::int32_t workers : {1, 2}) {
    const auto s = evaluate_edge_failures(*twoh(0, 10), v({0, 1}), v({2}), q, workers);
    EXPECT_EQ(s.baseline.call_delivered, 0);
    std::vector<std::pair<EdgeId, Amount>> got;
    for (const auto& e : s.entries) got.emplace_back(e.edge, e.delivery_reduction);
    EXPECT_EQ(got, (std::vector<std::pair<EdgeId, Amount>> {{0, -10}, {1, 0}}));
  }
  const auto g = ordered(3, {{0, 1, 10, 1}, {2, 1, 5, 1}});
  const auto s = evaluate_edge_failures(*g, v({0}), v({1}), EvaluationOptions {t2(2)}, 1);
  std::vector<std::pair<EdgeId, Amount>> got;
  for (const auto& e : s.entries) got.emplace_back(e.edge, e.delivery_reduction);
  EXPECT_EQ(got, (std::vector<std::pair<EdgeId, Amount>> {{0, 10}, {1, 0}}));
}

// ---------------------------------------------------------------- a supplied support

// SUP: three parallel links 0 -> 1 of (capacity, cost) (6, 1), (6, 1), (100, 2); the support holds
// the first two.
std::shared_ptr<const Graph> sup() { return ordered(2, {{0, 1, 6, 1}, {0, 1, 6, 1}, {0, 1, 100, 2}}); }
FlowPolicyConfig t2_on(const Graph& g, std::vector<EdgeId> support, Admission a = LOSSLESS, bool headroom = false) {
  return {centralized(SourceAllocation::Equal, dag_of(g, support), TunnelCount {2}, headroom), a};
}

// T2-support, -masked, -mask-outside: unlimited design, headroom off.
TEST(T2Support, Examples) {
  const auto g = sup();
  {
    auto p = make(g, {0}, {1}, t2_on(*g, {0, 1}));
    const auto r = p->replace(INF);
    EXPECT_EQ(r.plan->total_planned_bandwidth, 12);
    EXPECT_EQ(routes(*p->program()), (std::vector<Edges> {{0}, {1}}));
    EXPECT_EQ(r.plan->max_lossless_offer, 12);
    EXPECT_EQ(r.call_delivered, 12);
  }
  {
    const auto mask = g->eligibility({}, std::vector<EdgeId> {1});
    auto p = make(g, {0}, {1}, t2_on(*g, {0, 1}), &mask);
    const auto r = p->replace(INF);
    EXPECT_EQ(r.plan->total_planned_bandwidth, 6);
    EXPECT_EQ(routes(*p->program()), (std::vector<Edges> {{0}, {}}));
    EXPECT_EQ(indices(*p->program()), (std::vector<std::int32_t> {0, 1}));
    EXPECT_EQ(r.plan->max_lossless_offer, 6);
  }
  {
    const auto mask = g->eligibility({}, std::vector<EdgeId> {2});
    auto p = make(g, {0}, {1}, t2_on(*g, {0, 1}), &mask);
    const auto r = p->replace(INF);
    EXPECT_EQ(r.plan->total_planned_bandwidth, 12);
    EXPECT_EQ(routes(*p->program()), (std::vector<Edges> {{0}, {1}}));
    EXPECT_EQ(r.plan->max_lossless_offer, 12);
  }
}

// T2 on the support {e0, e1} equals T2 with a mask excluding e2: plans, tunnels, rows, deliveries,
// drops and flags, Lossless and Lossy at offers 6, 12 and 13.
TEST(T2Support, EqualsMask) {
  const auto g = sup();
  const auto outside = g->eligibility({}, std::vector<EdgeId> {2});
  for (const auto a : {LOSSLESS, LOSSY}) {
    for (const Amount offer : {6, 12, 13}) {
      auto on = make(g, {0}, {1}, t2_on(*g, {0, 1}, a));
      auto masked = make(g, {0}, {1}, t2(2, a), &outside);
      const auto x = on->replace(offer, std::nullopt, OutputOptions {.by_source = true});
      const auto y = masked->replace(offer, std::nullopt, OutputOptions {.by_source = true});
      const std::string where = std::to_string(static_cast<int>(a)) + "/" + std::to_string(offer);
      EXPECT_EQ(*x.plan, *y.plan) << where;
      const auto tx = on->program()->tunnels();
      const auto ty = masked->program()->tunnels();
      EXPECT_TRUE(std::ranges::equal(tx, ty)) << where;
      EXPECT_EQ(x.by_tunnel, y.by_tunnel) << where;
      EXPECT_EQ(source_rows(x), source_rows(y)) << where;
      EXPECT_EQ(x.call_delivered, y.call_delivered) << where;
      EXPECT_EQ(x.call_edge_drops, y.call_edge_drops) << where;
      EXPECT_EQ(x.termination, y.termination) << where;
      EXPECT_EQ(std::tuple(x.routes_changed, x.weights_changed, x.reservations_changed),
                std::tuple(y.routes_changed, y.weights_changed, y.reservations_changed))
          << where;
    }
  }
}

// ---------------------------------------------------------------- numeric ranges (W)

// ONEMAX, N = 1, prefer_headroom, unlimited: planned 2^62 - 1, Phi = 2^32.
TEST(TunnelRanges, T2OneMax) {
  const Amount max = kL62 - 1;
  auto p = make(ordered(2, {{0, 1, max, 1}}), {0}, {1}, t2(1, LOSSLESS, true));
  const auto r = p->replace(INF);
  EXPECT_EQ(r.plan->total_planned_bandwidth, max);
  EXPECT_EQ(lo(r.plan->headroom_penalty), Amount {1} << 32);
  EXPECT_EQ(r.plan->max_lossless_offer, max);
  EXPECT_EQ(r.call_delivered, max);
}

// FAN4MAX, N = 16, the largest design: shares of 2^60 for three heads and 2^60 - 1 for the last, each
// on 2^60 - 1.
TEST(TunnelRanges, T2ManyTunnels) {
  const Amount c = (Amount {1} << 60) - 1;
  auto p = make(ordered(5, {{0, 4, c, 1}, {1, 4, c, 1}, {2, 4, c, 1}, {3, 4, c, 1}}), {0, 1, 2, 3}, {4}, t2(16));
  const auto r = p->replace(INF, kL62 - 1);
  // Shares of the room can miss one unit for each 10^12 of such a design.
  for (Amount got : {*r.plan->total_planned_bandwidth, *r.plan->max_lossless_offer}) {
    EXPECT_LE(got, kL62 - 4);
    EXPECT_GE(got, kL62 - 4 - kL62 / 1'000'000'000'000);
  }
  EXPECT_EQ(p->replace(INF).plan->total_planned_bandwidth, kL62 - 4);
}

// A hundred heads without capacity and one with 2^61: one tunnel each, no lossless offer; Lossy
// replace(101) delivers 1 and loses 100 at the heads without capacity.
TEST(TunnelRanges, T2HeadsWithoutCapacity) {
  std::vector<InEdge> rows;
  for (std::int32_t h = 0; h < 100; ++h) rows.push_back({h, 101, 0, 1});
  rows.push_back({100, 101, Amount {1} << 61, 1});
  const auto g = ordered(102, rows);
  std::vector<NodeId> heads(101);
  for (std::int32_t h = 0; h < 101; ++h) heads[static_cast<std::size_t>(h)] = h;
  auto p = make(g, heads, {101}, t2(2, LOSSLESS, false, true));
  const auto r = p->replace(INF);
  ASSERT_EQ(r.plan->by_head.size(), 101U);
  EXPECT_EQ(r.plan->by_head.front(), (HeadPlan {0, std::nullopt, 1, 0, 0}));
  EXPECT_EQ(r.plan->by_head.back(), (HeadPlan {100, std::nullopt, 1, 1, Amount {1} << 61}));
  EXPECT_EQ(r.plan->max_lossless_offer, 0);
  auto q = make(g, heads, {101}, t2(1, LOSSY));
  const auto s = q->replace(Amount {101});
  EXPECT_EQ(s.call_delivered, 1);
  EXPECT_EQ(s.call_source_drops, 100);
}

// COSTMAX (one link of 10000 at cost 2^62 - 1), N = 10000, prefer_headroom, D = 10000:
// J = 10000 (2^62 - 1), Phi = sum over j of floor(2^32 j / 10000).
TEST(TunnelRanges, T2CostMax) {
  auto p = make(ordered(2, {{0, 1, 10000, kL62 - 1}}), {0}, {1}, t2(10000, LOSSLESS, true));
  const auto r = p->replace(INF, Amount {10000});
  EXPECT_EQ(r.plan->total_planned_bandwidth, 10000);
  EXPECT_EQ(wide(*r.plan->total_tunnel_cost), Int128(10000) * Int128(kL62 - 1));
  EXPECT_EQ(lo(r.plan->headroom_penalty), 21476983958656);
}

// ---------------------------------------------------------------- zero offers and masks (E)

// No capacity: zero offers COMPLETE; a positive offer Lossy COMPLETE, Lossless EXHAUSTED.
TEST(TunnelZero, T2NoCapacity) {
  for (const auto a : {LOSSY, LOSSLESS}) {
    auto p = make(twoh(0, 0), {0, 1}, {2}, t2(2, a));
    EXPECT_EQ(p->replace(Amount {0}, Amount {10}, OutputOptions {.program = true}).termination, Termination::Complete);
    EXPECT_EQ(p->evaluate(Amount {0}, Amount {10}, OutputOptions {.program = true}).termination, Termination::Complete);
    EXPECT_EQ(p->forward(Amount {0}, nullptr, OutputOptions {.program = true}).termination, Termination::Complete);
    const auto r = p->replace(Amount {10}, Amount {10}, OutputOptions {.program = true});
    EXPECT_EQ(r.termination, a == LOSSY ? Termination::Complete : Termination::Exhausted);
    EXPECT_EQ(row_statuses(r), std::vector<TunnelStatus>(4, SMALL));
    EXPECT_EQ(vec(r.program->sources()), v({0, 1}));
  }
}

// A design of zero lays every tunnel, also over the link of one unit: forward(10) sends 5 from each head.
TEST(TunnelZero, T2ZeroDesign) {
  auto p = make(twoh(1, 100), {0, 1}, {2}, t2(16, LOSSY));
  EXPECT_EQ(p->replace(Amount {0}, std::nullopt, OutputOptions {.by_source = true}).termination, Termination::Complete);
  EXPECT_EQ(p->forward(Amount {0}, nullptr, OutputOptions {.by_source = true}).termination, Termination::Complete);
  const auto f = p->forward(Amount {10}, nullptr, OutputOptions {.by_source = true});
  EXPECT_EQ(source_rows(f), (std::vector<SourceRow> {{0, 5, 5, 1, 0, 4}, {1, 5, 5, 5, 0, 0}}));
}

// ONE10, N = 2: zero calls COMPLETE; two tunnels; two zero records; evaluate
// publishes nothing.
TEST(TunnelZero, T2) {
  for (const auto a : {LOSSY, LOSSLESS}) {
    auto p = make(one10(), {0}, {1}, t2(2, a));
    const auto r = p->replace(Amount {0}, std::nullopt, OutputOptions {.program = true});
    EXPECT_EQ(r.termination, Termination::Complete);
    ASSERT_EQ(r.program->tunnels().size(), 2U);
    std::vector<FlowId> before;
    for (const auto& rec : p->records()) {
      EXPECT_EQ(rec.delivered, 0);
      before.push_back(rec.flow_id);
    }
    ASSERT_EQ(before.size(), 2U);
    EXPECT_EQ(p->evaluate(Amount {0}, std::nullopt, OutputOptions {.program = true}).termination, Termination::Complete);
    std::vector<FlowId> after;
    for (const auto& rec : p->records()) after.push_back(rec.flow_id);
    EXPECT_EQ(after, before);
    EXPECT_EQ(p->forward(Amount {0}, nullptr, OutputOptions {.program = true}).termination, Termination::Complete);
    EXPECT_EQ(p->records().size(), 2U);
  }
}

// The G1 call's program with e0 and e1 masked: no head reaches 3: NO_ROUTE, then COMPLETE;
// sixteen zero records.
TEST(TunnelZero, PinnedT2NoRoster) {
  const auto g = g1();
  auto p = make(g, {0}, {3}, t2(16, LOSSY, true));
  const auto base = p->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true}).program;
  const auto mask = g->eligibility({}, std::vector<EdgeId> {0, 1});
  auto pin = make(g, {0}, {3}, FlowPolicyConfig {Pinned {base, nullptr}, LOSSY}, &mask);
  const auto r = pin->replace(Amount {49152}, std::nullopt, OutputOptions {.program = true});
  EXPECT_EQ(r.termination, Termination::NoRoute);
  EXPECT_EQ(pin->records().size(), 16U);
  EXPECT_EQ(row_statuses(r), std::vector<TunnelStatus>(16, FAILED));
  EXPECT_EQ(pin->replace(Amount {0}, std::nullopt, OutputOptions {.program = true}).termination, Termination::Complete);
}

// A zero offered; an Eligibility that excludes every edge.
TEST(TunnelZero, T2Evaluators) {
  const auto g = g1();
  EvaluationOptions zero {t2(16, LOSSY, true)};
  zero.offer = Amount {0};
  const auto r = evaluate_demand(*g, v({0}), v({3}), zero);
  EXPECT_EQ(r.termination, Termination::Complete);
  EXPECT_EQ(r.call_delivered, 0);
  for (const auto& e : evaluate_edge_failures(*g, v({0}), v({3}), zero, 1).entries) EXPECT_EQ(e.delivery_reduction, 0);
  const auto t = twoh(10, 10);
  const auto none = t->eligibility({}, std::vector<EdgeId> {0, 1});
  const auto c = evaluate_demand(*t, v({0, 1}), v({2}), EvaluationOptions {t2(2), &none});
  EXPECT_EQ(c.termination, Termination::NoRoute);
  EXPECT_EQ(c.call_delivered, 0);
  const std::vector<std::pair<std::vector<NodeId>, std::vector<NodeId>>> pairs = {{v({0, 1}), v({2})}, {v({0}), v({2})}};
  for (const auto& x : evaluate_pairs(*t, pairs, EvaluationOptions {t2(2), &none}, {}, 1)) EXPECT_EQ(x.termination, Termination::NoRoute);
}

// ---------------------------------------------------------------- the property test

// The reference layout of a priority: if some design does not fit, it is laid for shares. They come
// from the library here, and tests/py/test_tunnel_rounds.py compares them with exact fractions.
std::vector<std::vector<t2_reference::Tunnel>> laid_for_shares(const Graph& g, const Eligibility* elig,
                                                               std::vector<t2_reference::Pair> pairs, Amounts& left, bool headroom) {
  const auto V = left;
  auto want = t2_reference::lay(g, elig, pairs, left, headroom);
  bool fits = true;
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    if (!pairs[i].design) return want;
    Amount planned = 0;
    for (const auto& t : want[i]) planned += t.planned;
    fits = fits && planned == *pairs[i].design;
  }
  if (fits) return want;
  std::vector<detail::TunnelPair> asked;
  std::vector<detail::RoomClaim> claims;
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    asked.push_back({pairs[i].head, std::span(&pairs[i].destination, 1), elig, nullptr, TunnelCount {pairs[i].count}});
    claims.push_back({detail::wide_units(*pairs[i].design), {i}});
  }
  const auto shares = detail::share_room(g, asked, V, claims);
  std::vector<bool> less;
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    less.push_back(shares.units[i][0] < *pairs[i].design && (shares.closed[i] != 0 || shares.units[i][0] > 0));
    pairs[i].design = shares.units[i][0];
  }
  left = V;
  want = t2_reference::lay(g, elig, pairs, left, headroom);
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    // A tunnel without a unit of a share that is less than what was asked stays down.
    for (auto& t : want[i]) if (less[i] && t.planned == 0) t = {};
  }
  return want;
}

// Random small graphs (nonuniform costs, masks, links without capacity, preloaded residuals, one or
// two heads): the planned units and the path of every tunnel against t2_reference, and the lossless
// maximum against the independent bound; several sets of one priority at once, and what they leave.
TEST(T2Property, AgainstTheReference) {
  std::mt19937 rng(20261019);
  int short_plans = 0;
  int together = 0;
  for (int trial = 0; trial < 400; ++trial) {
    SCOPED_TRACE(trial);
    const int n = 3 + static_cast<int>(rng() % 3);
    std::vector<InEdge> rows;
    const Amount capacities[] = {0, 1, 2, 3, 4, 6, 8};
    for (int i = 0; i + 1 < n; ++i) rows.push_back({i, i + 1, capacities[rng() % 7], 1 + static_cast<Cost>(rng() % 4)});
    for (int x = 0, extra = 1 + static_cast<int>(rng() % 5); x < extra; ++x) {
      const int a = static_cast<int>(rng() % static_cast<unsigned>(n));
      const int b = static_cast<int>(rng() % static_cast<unsigned>(n));
      if (a != b) rows.push_back({a, b, capacities[rng() % 7], 1 + static_cast<Cost>(rng() % 4)});
    }
    const auto g = shared(make_graph(n, rows));
    std::vector<NodeId> heads {0};
    if (n > 3 && rng() % 2 == 0) heads.push_back(1);
    std::optional<Eligibility> mask;
    if (rng() % 4 == 0) mask = g->eligibility({}, std::vector<EdgeId> {static_cast<EdgeId>(rng() % rows.size())});
    const Eligibility* elig = mask.has_value() ? &*mask : nullptr;
    Amounts V(static_cast<std::size_t>(g->num_edges()));
    for (std::size_t e = 0; e < V.size(); ++e) {
      const Amount c = g->edge_capacity_units()[e];
      V[e] = rng() % 3 == 0 ? static_cast<Amount>(rng() % static_cast<unsigned>(c + 1)) : c;
    }
    const bool hr = rng() % 2 == 0;
    const std::int64_t N = 1 + static_cast<std::int64_t>(rng() % 4);
    const std::optional<Amount> D = rng() % 4 == 0 ? std::nullopt : std::optional<Amount>(static_cast<Amount>(rng() % 15));
    auto p = make(g, heads, {n - 1}, t2(N, LOSSLESS, hr), elig, std::make_shared<FlowLedger>(g, V));
    const auto r = p->replace(INF, D ? std::optional<std::optional<Amount>>(D) : UNLIMITED, OutputOptions {.program = true});
    const auto& roster = detail::PolicyAccess::engine(*p.p).reachable_sources;
    const auto H = static_cast<std::int64_t>(roster.size());
    if (H == 0) continue;
    std::vector<t2_reference::Pair> pairs;
    for (std::int64_t i = 0; i < H; ++i) {
      pairs.push_back({roster[static_cast<std::size_t>(i)], n - 1, D ? std::optional(t1_reference::rr(*D, H, i)) : std::nullopt, N});
    }
    auto left = V;
    const auto want = laid_for_shares(*g, elig, pairs, left, hr);
    std::vector<t1_reference::RefTunnel> ref;
    ASSERT_EQ(r.program->tunnels().size(), static_cast<std::size_t>(N * H));
    Amount total = 0;
    for (std::size_t k = 0; k < static_cast<std::size_t>(N * H); ++k) {
      const auto& t = r.program->tunnels()[k];
      const auto slot = k % static_cast<std::size_t>(H);
      const auto& w = want[slot][k / static_cast<std::size_t>(H)];
      EXPECT_EQ(t.entry_id, static_cast<std::int32_t>(k));
      EXPECT_EQ(t.head, roster[slot]);
      EXPECT_EQ((t2_reference::Tunnel {t.planned_bandwidth, t.edges.value_or(Edges {})}), w);
      EXPECT_EQ(t.status, w.path.empty() ? SMALL : UP);
      total += w.planned;
      if (w.path.empty()) continue;
      auto& entry = ref.emplace_back();
      entry.head = t.head;
      entry.slot = slot;
      entry.path = w.path;
    }
    EXPECT_EQ(r.plan->total_planned_bandwidth, total);
    EXPECT_EQ(r.plan->max_lossless_offer, t1_reference::lossless_bound(roster.size(), ref, V));
    short_plans += D && total < *D;

    // Sets with other tails and counts, in one call.
    std::vector<std::pair<LspSetId, LspSet>> sets;
    std::vector<std::pair<LspSetId, std::optional<Amount>>> designs;
    pairs.clear();
    for (LspSetId id = 0; id < 3; ++id) {
      const auto head = static_cast<NodeId>(rng() % static_cast<unsigned>(n));
      const auto tail = static_cast<NodeId>(rng() % static_cast<unsigned>(n));
      if (head == tail || t2_reference::paths(*g, nullptr, head, tail).empty()) continue;
      const std::int64_t count = 1 + static_cast<std::int64_t>(rng() % 4);
      const auto design = static_cast<Amount>(rng() % 12);
      CentralizedTE routing(SourceAllocation::Equal);
      routing.tunnel_count = TunnelCount {count};
      routing.prefer_headroom = hr;
      sets.emplace_back(id, LspSet {{head}, {tail}, routing});
      designs.emplace_back(id, design);
      pairs.push_back({head, tail, design, count});
    }
    left = V;
    const auto layout = laid_for_shares(*g, nullptr, pairs, left, hr);
    const auto placed = place_lsp_sets(g, sets, designs, V);
    ASSERT_EQ(placed.sets.size(), sets.size());
    for (std::size_t i = 0; i < sets.size(); ++i) {
      std::vector<t2_reference::Tunnel> got;
      for (const auto& t : placed.sets[i].second.program->tunnels()) got.push_back({t.planned_bandwidth, t.edges.value_or(Edges {})});
      EXPECT_EQ(got, layout[i]);
    }
    EXPECT_EQ(placed.plannable, left);
    together += sets.size() > 1;
  }
  EXPECT_GT(short_plans, 100);
  EXPECT_GT(together, 100);
}

// ---------------------------------------------------------------- whole units of shares, without a reference

struct Room {
  int nodes {0};
  std::vector<InEdge> rows {};
  std::vector<std::pair<NodeId, NodeId>> pairs {};  // one tunnel each
  std::vector<std::pair<Amount, std::vector<std::size_t>>> claims {};
};
std::vector<Amounts> whole_shares(const Room& in, int count = 1) {
  const Graph g = make_graph(in.nodes, in.rows);
  std::vector<detail::TunnelPair> pairs;
  for (const auto& [head, tail] : in.pairs) pairs.push_back({head, std::span(&tail, 1), nullptr, nullptr, TunnelCount {count}});
  std::vector<detail::RoomClaim> claims;
  for (const auto& [ask, options] : in.claims) claims.push_back({detail::wide_units(ask), options});
  return detail::share_room(g, pairs, g.edge_capacity_units(), claims).units;
}
Amount sum_of(const Amounts& row) { return std::accumulate(row.begin(), row.end(), Amount {0}); }

// One claim on n equal tails, also where a third is no whole number: all of it, and one unit between
// any two tails at most.
TEST(WholeShares, EqualTailsDifferByOneUnitAtMost) {
  for (Amount ask : {Amount {5}, Amount {1'000'000'007}, Amount {10'000'000'000}, Amount {1'000'000'000'000}, Amount {1} << 55}) {
    for (int n : {2, 3, 7, 10, 23}) {
      for (bool tight : {false, true}) {
        SCOPED_TRACE(testing::Message() << ask << " over " << n << (tight ? ", tight" : ""));
        Room in {n + 1, {}, {}, {{ask, {}}}};
        for (int t = 1; t <= n; ++t) {
          in.rows.push_back({0, t, tight && n < 23 ? (ask + n - 1) / n : ask, 1});
          in.pairs.emplace_back(0, t);
          in.claims[0].second.push_back(static_cast<std::size_t>(n - t));
        }
        const auto row = whole_shares(in)[0];
        EXPECT_EQ(sum_of(row), ask);
        const auto [low, high] = std::ranges::minmax(row);
        EXPECT_LE(high - low, 1);
      }
    }
  }
}

// Five units over three tails with two links of one unit each: parts of 5/3, and no tail takes the
// rest alone. The same if one tail has room for more.
TEST(WholeShares, NoTailTakesTheWholeRest) {
  for (Amount first : {1, 5}) {
    const Room in {4, {{0, 1, first, 1}, {0, 1, first, 1}, {0, 2, 1, 1}, {0, 2, 1, 1}, {0, 3, 1, 1}, {0, 3, 1, 1}},
                   {{0, 1}, {0, 2}, {0, 3}}, {{5, {0, 1, 2}}}};
    auto row = whole_shares(in, 2)[0];
    std::ranges::sort(row);
    EXPECT_EQ(row, (Amounts {1, 2, 2})) << first;
  }
}

// One line leads to n equal tails, and every claim may use all of them. Its share is ask * line / asks,
// or its ask. Whatever the sizes and the order: every claim gets this without its fraction, or one unit
// more. Its tails differ by one unit at most, and the claims together fill the line.
void expect_a_shared_line(int n, Amount line, const Amounts& asks) {
  Room in {n + 2, {{0, 1, line, 1}}, {}, {}};
  std::vector<std::size_t> all;
  for (int t = 0; t < n; ++t) {
    in.rows.push_back({1, 2 + t, line, 1});
    in.pairs.emplace_back(0, 2 + t);
    all.push_back(static_cast<std::size_t>(t));
  }
  const Amount asked = sum_of(asks);
  for (bool turned : {false, true}) {
    SCOPED_TRACE(testing::Message() << n << " tails, line " << line << ", first ask " << asks[0] << (turned ? ", turned" : ""));
    in.claims.clear();
    for (Amount ask : asks) in.claims.push_back({ask, all});
    if (turned) {
      std::ranges::reverse(in.claims);
      for (auto& claim : in.claims) std::ranges::reverse(claim.second);
    }
    const auto units = whole_shares(in);
    Amount together = 0;
    for (std::size_t c = 0; c < units.size(); ++c) {
      const Amount ask = in.claims[c].first, got = sum_of(units[c]);
      const Amount least = asked <= line ? ask : static_cast<Amount>(detail::div_u128(detail::mul_u64(static_cast<std::uint64_t>(ask), static_cast<std::uint64_t>(line)), static_cast<std::uint64_t>(asked)));
      EXPECT_GE(got, least);
      EXPECT_LE(got, std::min(ask, least + 1));
      const auto [low, high] = std::ranges::minmax(units[c]);
      EXPECT_LE(high - low, 1);
      together += got;
    }
    EXPECT_EQ(together, std::min(line, asked));
  }
}
TEST(WholeShares, ALineBeforeTheForkAtEverySize) {
  for (int n = 1; n <= 64; ++n) {
    for (Amount size = 1; size <= 1'000'000'000'000; size *= 10) {
      expect_a_shared_line(n, size, {size});
      expect_a_shared_line(n, size + 7, {size, size + 3});
      expect_a_shared_line(n, size, {2, size, size});
      expect_a_shared_line(n, 2 * size - 1, {size, 1, 3 * size, 17});
    }
  }
  // Above 10^12 as long as the parts are no finer than the level.
  expect_a_shared_line(2, (Amount {1} << 50) + 6, {Amount {1} << 51, Amount {1} << 51});
}

// A claim of 2 has almost a whole unit at each of two tails, and its sum is further from a whole
// number than each part. Two claims of half a line at every tail stand beside it.
TEST(WholeShares, TwoPartsThatAreAlmostWhole) {
  for (Amount w : {4000, 5000, 10'000, 1'000'000}) {
    const Room in {3, {{0, 1, w, 1}, {0, 2, w, 1}}, {{0, 1}, {0, 2}, {0, 1}, {0, 2}, {0, 1}, {0, 2}},
                   {{2, {0, 1}}, {w / 2, {2}}, {w / 2, {3}}, {w / 2, {4}}, {w / 2, {5}}}};
    const auto units = whole_shares(in);
    EXPECT_GE(sum_of(units[0]), 1) << w;
    EXPECT_LE(sum_of(units[0]), 2) << w;
    EXPECT_LE(units[0][0] + units[2 - 1][0] + units[3][0], w) << w;
    EXPECT_LE(units[0][1] + units[2][0] + units[4][0], w) << w;
  }
}

// Six links of 2. A claim of t may use tail 0, or tails 4 and 5 at a higher cost, and others fill tails
// 0 to 3 at once. Its part at tail 0 is t / (t + 1), a little under a whole unit. Whether tail 0 comes
// first or last among its equals, it gets one unit for this part and no second one.
TEST(WholeShares, APartJustUnderAUnitGetsOneUnit) {
  for (Amount t = 6000; t <= 15'000; t += 2) {
    std::vector<Amounts> seen;
    for (const auto& order : {std::vector<std::size_t> {3, 4, 5, 6}, std::vector<std::size_t> {4, 5, 6, 3}}) {
      Room in {7, {}, {{0, 1}, {0, 5}, {0, 6}, {0, 1}, {0, 2}, {0, 3}, {0, 4}, {0, 5}, {0, 6}}, {{t, {0, 1, 2}}}};
      for (int tail = 0; tail < 6; ++tail) in.rows.push_back({0, tail + 1, 2, tail < 4 ? 1 : 2});
      for (int i = 0; i < 4; ++i) in.claims.push_back({t + 2, order});
      in.claims.push_back({3 * t, {4, 5, 6}});
      in.claims.push_back({3 * t / 2, {7}});
      in.claims.push_back({3 * t / 2, {8}});
      seen.push_back(whole_shares(in)[0]);
      EXPECT_LE(seen.back()[0], 1) << t;
    }
    EXPECT_LE(std::abs(sum_of(seen[0]) - sum_of(seen[1])), 1) << t;
    for (std::size_t k = 0; k < 3; ++k) EXPECT_LE(std::abs(seen[0][k] - seen[1][k]), 1) << t;
  }
}

// Two claims of 2^61 on one pair with paths of 2^59 and 3 * 2^58 use the whole room.
TEST(WholeShares, HugeClaimsUseTheWholeRoom) {
  const Room in {2, {{0, 1, Amount {1} << 59, 1}, {0, 1, Amount {3} << 58, 2}}, {{0, 1}}, {{Amount {1} << 61, {0}}, {Amount {1} << 61, {0}}}};
  const auto units = whole_shares(in, 8);
  EXPECT_EQ(sum_of(units[0]) + sum_of(units[1]), Amount {5} << 58);
}

// Claims of one unit choose between tails of group A and B, eight times. P asks for group A and Q for
// group B, and both have 4 in exact shares. The names of the nodes decide which tail a claim takes, and
// they may not take the share of P or Q.
TEST(WholeShares, OtherTiesDoNotTakeAShare) {
  for (int order : {0, 1, 2}) {
    constexpr int n = 8;
    Room in {4 * n + 1, {}, {}, {}};
    const auto tail = [&](int group, int i) {
      const bool first = order == 0 ? group == 0 : order == 1 ? group == 1 : (group == 0) == (i < n / 2);
      return static_cast<NodeId>(1 + (first ? i : n + i));
    };
    std::vector<std::size_t> groups[2];
    for (int i = 0; i < n; ++i) {
      const NodeId u = 1 + 2 * n + i, x = 1 + 3 * n + i;
      in.rows.push_back({x, u, 1, 1});
      in.rows.push_back({0, u, 2, 1});
      std::vector<std::size_t> own;
      for (int side : {0, 1}) {
        const int group = tail(0, i) < tail(1, i) ? side : 1 - side;
        in.rows.push_back({u, tail(group, i), 1, 1});
        own.push_back(in.pairs.size());
        in.pairs.emplace_back(x, tail(group, i));
        groups[group].push_back(in.pairs.size());
        in.pairs.emplace_back(0, tail(group, i));
      }
      in.claims.push_back({10, own});
    }
    for (const auto& group : groups) in.claims.push_back({n / 2 + 1, group});
    const auto units = whole_shares(in);
    for (int i = 0; i < n; ++i) EXPECT_EQ(sum_of(units[static_cast<std::size_t>(i)]), 1) << order;
    EXPECT_EQ(sum_of(units[n]), n / 2) << order;
    EXPECT_EQ(sum_of(units[n + 1]), n / 2) << order;
  }
}

// Random networks: no claim gets more than it asks, and new names for nodes, pairs and claims move at
// most one unit of a claim in all and one at each of its pairs.
TEST(WholeShares, NamesMoveOneUnitAtMost) {
  std::mt19937 rng(20261230);
  const auto below = [&](int n) { return static_cast<int>(rng() % static_cast<unsigned>(n)); };
  int moved = 0;
  for (int trial = 0; trial < 6000; ++trial) {
    SCOPED_TRACE(trial);
    // Half of the networks have capacities and asks of very different sizes, up to 2 * 10^12.
    const auto size = [&, wide = trial % 2 != 0](int most) {
      Amount x = 1 + below(most);
      for (int k = wide ? below(12) : 0; k > 0; --k) x = 10 * x + below(10);
      return x;
    };
    const int n = 4 + below(5);
    Room in {n, {}, {}, {}};
    for (int v = 1; v < n; ++v) in.rows.push_back({below(v), v, size(18), 1 + below(2)});
    for (int x = 2 + below(9); x > 0; --x) {
      const int a = below(n), b = below(n);
      if (a < b) in.rows.push_back({a, b, size(18), 1 + below(2)});
    }
    for (int v = 1; v < n; ++v) in.pairs.emplace_back(0, v);
    for (int c = 1 + below(6); c > 0; --c) {
      std::vector<std::size_t> options(in.pairs.size());
      std::iota(options.begin(), options.end(), 0);
      std::ranges::shuffle(options, rng);
      options.resize(1 + static_cast<std::size_t>(below(static_cast<int>(options.size()))));
      in.claims.push_back({size(24), options});
    }
    std::vector<NodeId> name(static_cast<std::size_t>(n));
    std::iota(name.begin(), name.end(), 0);
    std::ranges::shuffle(name, rng);
    std::vector<std::size_t> pair_at(in.pairs.size()), claim_at(in.claims.size());
    std::iota(pair_at.begin(), pair_at.end(), 0);
    std::ranges::shuffle(pair_at, rng);
    std::iota(claim_at.begin(), claim_at.end(), 0);
    std::ranges::shuffle(claim_at, rng);
    Room other {n, in.rows, in.pairs, in.claims};
    std::ranges::shuffle(other.rows, rng);
    for (auto& row : other.rows) {
      row.u = name[static_cast<std::size_t>(row.u)];
      row.v = name[static_cast<std::size_t>(row.v)];
    }
    for (std::size_t p = 0; p < in.pairs.size(); ++p) {
      other.pairs[pair_at[p]] = {name[static_cast<std::size_t>(in.pairs[p].first)], name[static_cast<std::size_t>(in.pairs[p].second)]};
    }
    for (std::size_t c = 0; c < in.claims.size(); ++c) {
      auto& to = other.claims[claim_at[c]];
      to = in.claims[c];
      for (auto& p : to.second) p = pair_at[p];
      std::ranges::reverse(to.second);
    }
    const int count = 1 << below(4);
    const auto a = whole_shares(in, count), b = whole_shares(other, count);
    for (std::size_t c = 0; c < a.size(); ++c) {
      const auto& back = b[claim_at[c]];
      EXPECT_LE(sum_of(a[c]), in.claims[c].first);
      EXPECT_LE(std::abs(sum_of(a[c]) - sum_of(back)), 1);
      for (std::size_t k = 0; k < a[c].size(); ++k) {
        EXPECT_LE(std::abs(a[c][k] - back[a[c].size() - 1 - k]), 1);
        moved += a[c][k] != back[a[c].size() - 1 - k];
      }
    }
  }
  EXPECT_GT(moved, 100);
}

} // namespace
