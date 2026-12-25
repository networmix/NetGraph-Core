/* Flow identities, the 128-bit counter and the ledger records. */
#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

#include "netgraph/core/options.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

// The uid of the ledger and a number that the ledger assigns in order of creation and never
// reuses.
using FlowId = std::pair<std::uint64_t, std::int64_t>;

// A sum over many calls, which can exceed 64 bits: hi * 2^64 + lo, always below 2^127. Python
// returns it as an int.
struct Counter128 {
  std::uint64_t hi {0};
  std::uint64_t lo {0};
  friend bool operator==(const Counter128&, const Counter128&) = default;
  [[nodiscard]] bool is_zero() const noexcept { return hi == 0 && lo == 0; }
  // Adds a non-negative amount. If the sum would reach 2^127, returns false and changes nothing.
  bool add(Amount x) noexcept {
    const auto ux = static_cast<std::uint64_t>(x);
    const std::uint64_t lo2 = lo + ux;
    const std::uint64_t hi2 = hi + (lo2 < lo ? 1U : 0U);
    if (hi2 >= (std::uint64_t{1} << 63)) return false;
    hi = hi2;
    lo = lo2;
    return true;
  }
};

// A snapshot of the traffic of one source or of one program entry on a ledger. For ShortestPaths
// and for CentralizedTE without a tunnel count there is one record per participating source and no
// entry_id; for T1, T2 and Pinned there is one per entry of the program.
//
// min_route_cost is the cost of the cheapest path in the route, or kUnreachable if the route is
// empty. offered is set only under Lossy and counts the units before any loss. edge_flows is the
// carried traffic, and edge_reservations is what a T1 tunnel holds on each link of its path. The
// three edge lists contain positive amounts in ascending EdgeId, and offered, delivered and
// edge_drops are sums over the calls of the epoch.
struct FlowRecord {
  FlowId flow_id {};
  std::int64_t policy_id {0};
  std::vector<NodeId> sources {};
  std::vector<NodeId> destinations {};
  Admission admission {Admission::Lossless};
  std::optional<std::int32_t> entry_id {};
  std::shared_ptr<const PredecessorDAG> route {};
  Cost min_route_cost {kUnreachable};
  std::optional<Counter128> offered {};
  Amount delivered {0};
  std::vector<std::pair<EdgeId, Amount>> edge_flows {};
  std::vector<std::pair<EdgeId, Counter128>> edge_drops {};
  std::vector<std::pair<EdgeId, Amount>> edge_reservations {};
};

} // namespace netgraph::core
