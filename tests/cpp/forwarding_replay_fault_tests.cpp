#include <array>
#include <thread>

#include "fault_injection.hpp"
#include "netgraph/core/forwarding_replay.hpp"

using namespace netgraph::core;
using namespace netgraph::core::test;

TEST(ForwardingReplayFaults, MixedBatchRetriesFromColdAndGrownScratch) {
  const auto g = make_graph(5, {{0, 1, 10, 1}, {0, 2, 10, 1}, {1, 4, 10, 1}, {1, 4, 10, 1}, {2, 4, 10, 1}});
  const auto split = ForwardingProgram::from_dag(g, std::array {1}, std::array {4}, dag_of(g, {2, 3}));
  const auto tunnel = [&](std::vector<std::vector<EdgeId>> hops) -> RouteDefinition {
    return {0, std::make_shared<const Path>(g, hops)};
  };
  const auto pool = ForwardingProgram::from_routes(g, std::array {0}, std::array {4},
      std::array {tunnel({{0}, {2}}), tunnel({{1}, {4}})});
  const std::array rows {ForwardingReplay {split, {{1, 8}}}, ForwardingReplay {pool, {{1, 5}, {2, 5}}, {0, 1}}};
  const auto down = g.eligibility({}, std::array {2});
  const auto call = [&] { return replay_forwarding(g, rows, &down, std::array {1}, std::array {1}); };
  const auto check = [&] {
    const auto r = call();
    ASSERT_EQ(r.size(), 2U);
    EXPECT_EQ(r[0].delivered, 8);
    EXPECT_EQ(r[1].delivered, 5);
    EXPECT_EQ(r[1].source_drops, 5);
    EXPECT_EQ(r[1].by_source.at(0).source_drops.lo, 5U);
    EXPECT_EQ(r[1].by_tunnel.at(0).status, TunnelStatus::Failed);
  };
  for (const bool warm : {false, true}) {
    long failures = 0;
    for (long i = 0; i < 500; ++i) {
      bool hit = false;
      const auto live = g_live.load();
      {
        std::thread worker([&] {
          if (warm) check();
          hit = fails_at(i, [&] { (void)call(); });
          check();
        });
        worker.join();
      }
      ASSERT_FALSE(::testing::Test::HasFailure());
      ASSERT_EQ(g_live.load(), live) << "attempt " << i << ", warm=" << warm;
      if (!hit) break;
      ++failures;
    }
    EXPECT_GT(failures, 0);
    EXPECT_LT(failures, 500);
  }
}
