/* Exact indexing of a Webster turn sequence. */
#pragma once

#include <cstdint>
#include <limits>

#include "netgraph/core/detail/int128.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core::detail {

// Each claim takes turns at (2x + 1)/(2a). A bucket is floor(key * 2^64).
// Since a < 2^62, two turns of one claim cannot land in the same bucket.
// The bucket is only a way to jump whole prefixes. Compare actual keys
// by cross-products inside a bucket, including ties on its boundaries.
inline constexpr auto kAfterAllTurns = std::numeric_limits<std::uint64_t>::max();

[[nodiscard]] inline std::uint64_t turn_bucket(Amount x, Amount a) noexcept {
  const auto numerator = static_cast<std::uint64_t>(2 * x + 1);
  return div_u128({numerator >> 1, numerator << 63}, static_cast<std::uint64_t>(a));
}

[[nodiscard]] inline Amount turns_before(std::uint64_t bucket, Amount a) noexcept {
  if (bucket == 0 || a == 0) return 0;
  // (2x+1) * 2^63 < bucket * a. Count the positive odd integers
  // no larger than floor((bucket * a - 1)/2^63).
  const auto upper = sub(mul_u64(bucket, static_cast<std::uint64_t>(a)), {0, 1});
  const auto n = (upper.hi << 1) | (upper.lo >> 63);
  return static_cast<Amount>((n + 1) / 2);
}

[[nodiscard]] inline int compare_turns(Amount x, Amount a, Amount y, Amount b) noexcept {
  const auto lhs = mul_u64(static_cast<std::uint64_t>(2 * x + 1), static_cast<std::uint64_t>(b));
  const auto rhs = mul_u64(static_cast<std::uint64_t>(2 * y + 1), static_cast<std::uint64_t>(a));
  return lhs < rhs ? -1 : rhs < lhs ? 1 : 0;
}

} // namespace netgraph::core::detail
