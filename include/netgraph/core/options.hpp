/* Option types shared by the searches, the routing models and the evaluators. The configuration of
   a single component is declared in its own header. */
#pragma once

#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <variant>

#include "netgraph/core/types.hpp"

namespace netgraph::core {

// Forward follows the edges from the roots, and Reverse goes against them, toward the roots. The
// edges of the returned DAG keep their own direction in both cases.
enum class Direction { Forward, Reverse };

// The largest cost that a path may have. AbsoluteCost gives it directly and must be at least 0.
// CostStretch multiplies the shortest cost under the Eligibility by a factor n/d of at least 1, so
// a path of cost c is accepted if c * d <= n * shortest; the comparison is exact. Both values are
// checked where they are used.
struct AbsoluteCost {
  Cost cost {0};
  friend bool operator==(const AbsoluteCost&, const AbsoluteCost&) = default;
};

// The factor as a reduced fraction whose denominator is in [1, 2^63). A factor below 1 can be
// constructed and is refused where the ceiling is used.
class CostStretch {
 public:
  // Throws std::invalid_argument for a denominator below 1.
  explicit CostStretch(std::int64_t numerator, std::int64_t denominator = 1) : numerator_(numerator), denominator_(denominator) {
    if (denominator < 1) throw std::invalid_argument("CostStretch fraction denominator must be in [1, 2^63)");
    // The magnitude as unsigned: -2^63 has no int64 negation.
    const std::uint64_t magnitude =
        numerator < 0 ? std::uint64_t {0} - static_cast<std::uint64_t>(numerator) : static_cast<std::uint64_t>(numerator);
    const std::uint64_t g = std::gcd(magnitude, static_cast<std::uint64_t>(denominator));
    if (g > 1) {
      // g divides the denominator (< 2^63), so g < 2^63 and the quotients fit int64.
      numerator_ = numerator < 0 ? -static_cast<std::int64_t>(magnitude / g) : static_cast<std::int64_t>(magnitude / g);
      denominator_ = static_cast<std::int64_t>(static_cast<std::uint64_t>(denominator) / g);
    }
  }
  [[nodiscard]] std::int64_t numerator() const noexcept { return numerator_; }
  [[nodiscard]] std::int64_t denominator() const noexcept { return denominator_; }
  friend bool operator==(const CostStretch&, const CostStretch&) = default;

 private:
  std::int64_t numerator_;
  std::int64_t denominator_;
};
using CostCeiling = std::variant<AbsoluteCost, CostStretch>;

// The choice between routes of equal cost. FewerHops prefers fewer hops and then the
// lexicographically smaller sequence of EdgeIds. The other rules first prefer the route with the
// larger bottleneck, which is the smallest score of an edge on the route, and then decide as
// FewerHops does. HigherCapacity scores an edge by its capacity, HigherAvailableCapacity by its
// available capacity, and HigherHeadroom by the exact ratio of the two (0 for an edge of capacity
// 0).
//
// The available capacity is the supplied residual for spf and ksp, or the capacity without one;
// the free capacity including the policy's own traffic for ShortestPaths; and the unreserved
// bandwidth for DistributedTE.
//
// When parallel_edges is false, the same rule decides which of the cheapest edges between two
// nodes is kept. If DistributedTE has last_resort edges, their number is compared before the cost.
enum class RouteTieBreak { FewerHops, HigherCapacity, HigherAvailableCapacity, HigherHeadroom };

// How a router divides the traffic of a demand among its next hops. Equal gives one unit to each
// in turn. Weighted gives each next unit to the next hop with the largest w / (a + 1), where w is
// its weight and a what it has received. Both order next hops by destination NodeId and then by
// input position. Optimized is a controller that sends as much as the routes can carry at the
// lowest cost, on the capacity that is free without the policy's own traffic.
enum class RouteAllocation { Equal, Weighted, Optimized };

// Where the weights of a Weighted split come from. Capacity uses the capacity of each edge.
// Explicit uses edge_weights, one integer per edge, except that an edge of capacity 0 gets weight
// 0. ResidualSnapshot uses the free capacity at the moment the routes are prepared. The weights
// then stay fixed until the routes are prepared again.
//
// Capacity and ResidualSnapshot leave out edges of weight 0 and the branches that they leave
// without a way to a destination. An Explicit weight of 0 affects only its own router, so traffic
// can reach a router whose next hops all have weight 0 and is lost there.
enum class WeightBasis { Capacity, Explicit, ResidualSnapshot };

// Lossless admits the largest total that can be forwarded without any loss. Lossy sends the whole
// finite offer and records where it is lost. ShortestPaths with Optimized allocation and
// CentralizedTE without a tunnel count accept only Lossless.
enum class Admission { Lossless, Lossy };

// How the traffic of a demand is divided among its participating sources, the roster. Equal gives
// one unit to each source in turn, in ascending NodeId; a source that cannot send its share loses
// it and does not pass it on. Optimized lets a controller choose how much each source sends.
// Weighted, for CentralizedTE without a tunnel count, divides the total by highest averages over
// source_weights.
enum class SourceAllocation { Equal, Optimized, Weighted };

} // namespace netgraph::core
