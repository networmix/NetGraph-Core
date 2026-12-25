// The enumerations: RouteAllocation, Admission, SourceAllocation, WeightBasis, RouteTieBreak and Direction.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <string>

#include "netgraph/core/options.hpp"

#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

void register_options(py::module_& m) {
  py::enum_<RouteAllocation>(m, "RouteAllocation",
                           "How a router divides the traffic of a demand among its next hops.\n"
                           "\n"
                           "EQUAL (equal-cost multipath, ECMP) gives one unit to each next hop in turn. WEIGHTED\n"
                           "(weighted-cost multipath, WCMP) gives each next unit to the next hop with the largest weight\n"
                           "/ (assigned + 1), the D'Hondt or highest averages rule, with integer weights chosen by\n"
                           "WeightBasis. Both order next hops by destination node ID and then by the position of the\n"
                           "link in the input. OPTIMIZED is a controller that sends as much as the routes can carry at\n"
                           "the lowest cost. It can move the policy's own earlier traffic but not that of other\n"
                           "policies.")
      .value("EQUAL", RouteAllocation::Equal)
      .value("WEIGHTED", RouteAllocation::Weighted)
      .value("OPTIMIZED", RouteAllocation::Optimized);

  py::enum_<Admission>(m, "Admission",
                       "What happens to traffic that does not fit.\n"
                       "\n"
                       "LOSSLESS admits the largest total that can be forwarded without any loss and leaves the rest\n"
                       "outside the network. LOSSY sends the whole offer and reports where it is lost. ShortestPaths\n"
                       "with OPTIMIZED allocation and CentralizedTE without a tunnel count accept only LOSSLESS.")
      .value("LOSSLESS", Admission::Lossless)
      .value("LOSSY", Admission::Lossy);

  py::enum_<SourceAllocation>(m, "SourceAllocation",
                    "How the traffic of a demand is divided among its participating sources, the roster.\n"
                    "\n"
                    "EQUAL gives one unit to each source in turn, in ascending node ID. No source takes over what\n"
                    "another one cannot send: LOSSY loses it, and LOSSLESS admits the largest total of which\n"
                    "every source can send its share. A source that can send nothing therefore stops the total\n"
                    "before its first turn. OPTIMIZED lets a controller choose how much each source sends.\n"
                    "WEIGHTED, for CentralizedTE without a tunnel count, divides the total by highest averages\n"
                    "over source_weights.")
      .value("EQUAL", SourceAllocation::Equal)
      .value("OPTIMIZED", SourceAllocation::Optimized)
      .value("WEIGHTED", SourceAllocation::Weighted);

  py::enum_<WeightBasis>(m, "WeightBasis",
                         "Where the weights of a WEIGHTED split come from.\n"
                         "\n"
                         "CAPACITY, the default, uses the capacity of each edge. EXPLICIT uses edge_weights, with one\n"
                         "integer per edge, except that an edge of capacity 0 always gets weight 0. RESIDUAL_SNAPSHOT\n"
                         "uses the free capacity at the moment the routes are prepared. The weights then stay fixed\n"
                         "until the routes are prepared again.\n"
                         "\n"
                         "CAPACITY and RESIDUAL_SNAPSHOT also leave out branches from which every way to the\n"
                         "destination has weight 0. An EXPLICIT weight affects only its own router, so traffic can\n"
                         "reach a router whose next hops all have weight 0 and is lost there.")
      .value("CAPACITY", WeightBasis::Capacity)
      .value("EXPLICIT", WeightBasis::Explicit)
      .value("RESIDUAL_SNAPSHOT", WeightBasis::ResidualSnapshot);

  py::enum_<RouteTieBreak>(m, "RouteTieBreak",
                           "The choice between routes of equal cost.\n"
                           "\n"
                           "FEWER_HOPS prefers fewer hops and then the smaller sequence of EdgeIds. The other rules\n"
                           "first prefer the route with the larger bottleneck, which is the smallest score of an edge on\n"
                           "the route: the capacity for HIGHER_CAPACITY, the available capacity for\n"
                           "HIGHER_AVAILABLE_CAPACITY, and the available capacity divided by the capacity for\n"
                           "HIGHER_HEADROOM (0 for an edge of capacity 0).\n"
                           "\n"
                           "The available capacity is the supplied residual for spf and ksp, or the capacity without\n"
                           "one; the free capacity including the policy's own traffic for ShortestPaths; and the\n"
                           "unreserved bandwidth for DistributedTE. When parallel_edges is False, the same rule decides\n"
                           "which of the cheapest edges between two nodes is kept.")
      .value("FEWER_HOPS", RouteTieBreak::FewerHops)
      .value("HIGHER_CAPACITY", RouteTieBreak::HigherCapacity)
      .value("HIGHER_AVAILABLE_CAPACITY", RouteTieBreak::HigherAvailableCapacity)
      .value("HIGHER_HEADROOM", RouteTieBreak::HigherHeadroom);

  py::enum_<Direction>(m, "Direction",
                       "The direction of a search: FORWARD follows the edges from the roots, and REVERSE goes\n"
                       "against them, toward the roots. The edges of the returned DAG keep their own direction in\n"
                       "both cases.")
      .value("FORWARD", Direction::Forward)
      .value("REVERSE", Direction::Reverse);

}

} // namespace netgraph::core::bindings
