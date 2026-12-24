/* Bisection for the last integer that fits. */
#pragma once

#include <numeric>

namespace netgraph::core::detail {

// The largest value in [lo, hi) that fits, where lo fits, hi does not and every value below a fitting one
// fits. Neither end is tested. The last value tested need not be the answer, so state that `fits` leaves
// behind may belong to another value.
template <class T, class Fits>
[[nodiscard]] T last_fitting(T lo, T hi, Fits&& fits) {
  while (hi - lo > 1) {
    const T mid = std::midpoint(lo, hi);
    if (fits(mid)) lo = mid;
    else hi = mid;
  }
  return lo;
}

} // namespace netgraph::core::detail
