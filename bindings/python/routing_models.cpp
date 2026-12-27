// The routing modes of a policy (ShortestPaths, DistributedTE, CentralizedTE, Pinned) and their parameters:
// the cost ceilings AbsoluteCost and CostStretch, the tunnel count TunnelCount, CentralizedTE's support and Pinned's
// program and black holes.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <variant>

#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/options.hpp"
#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/forwarding_program.hpp"
#include "integers.hpp"
#include "strict_bool.hpp"
#include "publication.hpp"
#include "registration.hpp"
#include "values.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

std::shared_ptr<const Eligibility> last_resort_of(const py::object& value) {
  if (value.is_none()) return nullptr;
  if (!py::isinstance<Eligibility>(value)) throw py::type_error("last_resort must be an Eligibility or None");
  return value.cast<std::shared_ptr<Eligibility>>();
}

// A RouteTieBreak as its repr spells it, without a Python object (a repr must not fail on its own
// allocations of an enum object).
const char* tie_break_repr(RouteTieBreak t) {
  switch (t) {
    case RouteTieBreak::FewerHops: return "RouteTieBreak.FEWER_HOPS";
    case RouteTieBreak::HigherCapacity: return "RouteTieBreak.HIGHER_CAPACITY";
    case RouteTieBreak::HigherAvailableCapacity: return "RouteTieBreak.HIGHER_AVAILABLE_CAPACITY";
    case RouteTieBreak::HigherHeadroom: return "RouteTieBreak.HIGHER_HEADROOM";
  }
  return "RouteTieBreak(?)";
}

// The other enumerations of the models as their reprs spell them (C++ tables, as tie_break_repr).
const char* allocation_repr(RouteAllocation a) {
  switch (a) {
    case RouteAllocation::Equal: return "RouteAllocation.EQUAL";
    case RouteAllocation::Weighted: return "RouteAllocation.WEIGHTED";
    case RouteAllocation::Optimized: return "RouteAllocation.OPTIMIZED";
  }
  return "RouteAllocation(?)";
}
const char* source_allocation_repr(SourceAllocation a) {
  switch (a) {
    case SourceAllocation::Equal: return "SourceAllocation.EQUAL";
    case SourceAllocation::Optimized: return "SourceAllocation.OPTIMIZED";
    case SourceAllocation::Weighted: return "SourceAllocation.WEIGHTED";
  }
  return "SourceAllocation(?)";
}
const char* weight_basis_repr(WeightBasis b) {
  switch (b) {
    case WeightBasis::Capacity: return "WeightBasis.CAPACITY";
    case WeightBasis::Explicit: return "WeightBasis.EXPLICIT";
    case WeightBasis::ResidualSnapshot: return "WeightBasis.RESIDUAL_SNAPSHOT";
  }
  return "WeightBasis(?)";
}

// Explicit edge or source weights, converted once and shared by policies built from the model.
// Scan all shape defects, then integer types, then int64 storage overflow (ValueError).
// The policy checks graph-sized length and the range [0, 2^62); only the diagnostic name differs.
std::shared_ptr<const std::vector<Amount>> weights_of(const py::object& weights, const char* name) {
  if (weights.is_none()) return {};
  (void)sequence_length(weights, name);
  const auto w = wide_integers(weights, name);
  for (std::size_t e = 0; e < w.size(); ++e) {
    if (w.sign(e) != 0) throw py::value_error(std::string(name) + "[" + std::to_string(e) + "] must be an integer in [0, 2^62)");
  }
  return std::make_shared<const std::vector<Amount>>(w.narrow<Amount>());
}

// A CostStretch factor as its one exact fraction, converted in this order: a bool (Python or
// numpy.bool_) raises TypeError; a fractions.Fraction is taken as it is; an integer (an object
// with __index__) is n/1; anything else raises TypeError.
// Then the reduced components: a numerator in [-2^63, 2^63), a denominator in [1, 2^63).
CostStretch cost_stretch_of(const py::object& factor) {
  const auto type_error = [&] {
    return py::type_error("CostStretch factor must be a Fraction or an integer (got " +
                          std::string(py::str(py::type::of(factor).attr("__name__"))) + ")");
  };
  if (is_bool(factor)) throw type_error();
  const py::object fraction_type = py::module_::import("fractions").attr("Fraction");
  py::object fraction;
  if (py::isinstance(factor, fraction_type)) {
    fraction = factor;
  } else if (PyIndex_Check(factor.ptr())) {
    fraction = fraction_type(python_int(factor, "CostStretch factor"));
  } else {
    throw type_error();
  }
  const auto component = [&](const char* name, std::int64_t lo, const char* text) {
    const py::object v = fraction.attr(name);
    int overflow = 0;
    const long long x = PyLong_AsLongLongAndOverflow(v.ptr(), &overflow);
    if (x == -1 && PyErr_Occurred() != nullptr) throw py::error_already_set();
    if (overflow != 0 || x < lo) throw py::value_error(text);
    return static_cast<std::int64_t>(x);
  };
  const auto n = component("numerator", std::numeric_limits<std::int64_t>::min(),
                           "CostStretch fraction numerator must be in [-2^63, 2^63)");
  const auto d = component("denominator", 1, "CostStretch fraction denominator must be in [1, 2^63)");
  return CostStretch(n, d);
}

} // namespace

void register_routing(py::module_& m) {
  py::class_<AbsoluteCost>(m, "AbsoluteCost", "A cost ceiling: paths that cost at most this amount are accepted.")
      .def(py::init([](const py::object& cost) {
             return AbsoluteCost {integer_value(cost, std::numeric_limits<Cost>::min(), std::numeric_limits<Cost>::max(),
                                             "AbsoluteCost cost")};
           }),
           py::arg("cost"), "cost is an integer. A negative one is refused where the ceiling is used.")
      .def_property_readonly("cost", int_reader(&AbsoluteCost::cost), "the largest cost that is accepted")
      .def("__eq__", [](const AbsoluteCost& a, const py::object& b) { return py::isinstance<AbsoluteCost>(b) && a == b.cast<AbsoluteCost>(); })
      .def("__hash__", [](const AbsoluteCost& a) { return hash_int(objects_tuple({str_object("AbsoluteCost"), int_object(a.cost)})); })
      .def("__repr__", [](const AbsoluteCost& a) { return "AbsoluteCost(" + std::to_string(a.cost) + ")"; });

  py::class_<CostStretch>(m, "CostStretch",
                      "A cost ceiling relative to the shortest path: paths that cost at most factor times the\n"
                      "shortest cost are accepted. The comparison is exact. The shortest cost counts all allowed\n"
                      "edges, including full ones and those of capacity 0. For DistributedTE it is the smallest one\n"
                      "of all the heads.")
      .def(py::init([](const py::object& factor) { return cost_stretch_of(factor); }), py::arg("factor"),
           "factor is an integer or a fractions.Fraction. A float raises TypeError: write Fraction(6, 5)\n"
           "for 1.2. The reduced numerator and denominator must fit in 64 bits. A factor below 1 is\n"
           "refused where the ceiling is used.")
      .def_property_readonly(
          "factor",
          [](const CostStretch& a) {
            return fraction_object(py::module_::import("fractions").attr("Fraction"), a.numerator(), a.denominator());
          },
          "the factor as a reduced fractions.Fraction")
      .def("__eq__", [](const CostStretch& a, const py::object& b) { return py::isinstance<CostStretch>(b) && a == b.cast<CostStretch>(); })
      .def("__hash__",
           [](const CostStretch& a) {
             return hash_int(fraction_object(py::module_::import("fractions").attr("Fraction"), a.numerator(), a.denominator()));
           })
      .def("__repr__", [](const CostStretch& a) {
        return "CostStretch(Fraction(" + std::to_string(a.numerator()) + ", " + std::to_string(a.denominator()) + "))";
      });

  py::class_<TunnelCount>(m, "TunnelCount",
                      "The number of tunnels per head, from 1 to 10000.\n"
                      "\n"
                      "With up_to=True, which only CentralizedTE accepts, the controller chooses a count from 1 to\n"
                      "per_head for each head. All start with one tunnel. While a head has less planned than its\n"
                      "design demand, or plans on last-resort edges, it gets one more and all tunnels are laid\n"
                      "again. If no such head can get more, the heads in the way of the short ones do. The layout\n"
                      "with the most planned bandwidth is used, then the one with the least of it on last-resort\n"
                      "edges, then the one with the fewest tunnels. The whole design demand may still not fit.")
      .def(py::init([](const py::object& count, StrictBool up_to) {
             return TunnelCount {integer_value(count, std::numeric_limits<std::int64_t>::min(),
                                            std::numeric_limits<std::int64_t>::max(), "TunnelCount per_head"),
                             up_to};
           }),
           py::arg("per_head"), py::kw_only(), py::arg("up_to") = StrictBool {false},
           "per_head is an integer. The range [1, 10000] is checked where the count is used.")
      .def_property_readonly("per_head", int_reader(&TunnelCount::per_head), "the number of tunnels per head, or the largest one with up_to")
      .def_readonly("up_to", &TunnelCount::up_to, "whether the controller may choose a smaller count, for each head")
      .def("__eq__", [](const TunnelCount& a, const py::object& b) { return py::isinstance<TunnelCount>(b) && a == b.cast<TunnelCount>(); })
      .def("__hash__", [](const TunnelCount& a) {
        return hash_int(objects_tuple({str_object("TunnelCount"), int_object(a.per_head), py::bool_(a.up_to)}));
      })
      .def("__repr__", [](const TunnelCount& a) {
        return "TunnelCount(" + std::to_string(a.per_head) + (a.up_to ? ", up_to=True)" : ")");
      });

  py::class_<ShortestPaths>(m, "ShortestPaths",
                       "Routing over shortest paths, as routers with an interior gateway protocol such as OSPF or\n"
                       "IS-IS do it. Each source sends to its nearest destinations.\n"
                       "\n"
                       "EQUAL allocation, the default, is ECMP and WEIGHTED is WCMP. Both divide the total equally\n"
                       "among the sources, and a router that several sources reach splits their traffic together.\n"
                       "OPTIMIZED is a controller that may use only these shortest routes.\n"
                       "\n"
                       "Capacity does not affect which routes are the shortest. EQUAL sends an edge of capacity 0\n"
                       "its share, which is lost or stops admission, and WEIGHTED gives such an edge weight 0. The\n"
                       "routes and weights are prepared by the first positive place of an epoch and by every replace\n"
                       "and evaluate. OPTIMIZED solves again within these routes at every positive place, so its\n"
                       "paths and their amounts can change.")
      .def(py::init([](RouteAllocation allocation, std::optional<SourceAllocation> source_allocation,
                       std::optional<WeightBasis> weight_basis, const py::object& edge_weights, RouteTieBreak tie_break,
                       StrictBool multipath, StrictBool parallel_edges) {
             ShortestPaths sp;
             sp.allocation = allocation;
             sp.source_allocation = source_allocation;
             sp.weight_basis = weight_basis;
             sp.edge_weights = weights_of(edge_weights, "edge_weights");
             sp.tie_break = tie_break;
             sp.multipath = multipath;
             sp.parallel_edges = parallel_edges;
             return sp;
           }),
           py::kw_only(), py::arg_v("allocation", RouteAllocation::Equal, "RouteAllocation.EQUAL"),
           py::arg("source_allocation") = py::none(), py::arg("weight_basis") = py::none(),
           py::arg("edge_weights") = py::none(), py::arg_v("tie_break", RouteTieBreak::FewerHops, "RouteTieBreak.FEWER_HOPS"),
           py::arg("multipath") = StrictBool {true}, py::arg("parallel_edges") = StrictBool {true},
           "ShortestPaths() without arguments is ECMP over all shortest paths.\n"
           "\n"
           "source_allocation is EQUAL for EQUAL and WEIGHTED allocation. For OPTIMIZED it is OPTIMIZED\n"
           "by default or EQUAL. weight_basis applies to WEIGHTED and is CAPACITY by default;\n"
           "edge_weights, one integer in [0, 2^62) per edge in EdgeId order, is required with EXPLICIT\n"
           "and refused otherwise.\n"
           "\n"
           "With multipath=False each source uses one path, and with parallel_edges=False one edge per\n"
           "pair of nodes. tie_break chooses among them. A HIGHER_* rule needs one of the two to be\n"
           "False, and several sources with multipath=False need FEWER_HOPS.\n"
           "\n"
           "A wrong type raises TypeError here. The combination is checked, with ValueError, when a\n"
           "policy or an evaluator uses the model.")
      .def_property_readonly("allocation", field_object(&ShortestPaths::allocation), "EQUAL, WEIGHTED or OPTIMIZED")
      .def_property_readonly("source_allocation", optional_field(&ShortestPaths::source_allocation),
                    "the source allocation, or None if it was not given; the config of a policy shows the default")
      .def_property_readonly("weight_basis", optional_field(&ShortestPaths::weight_basis),
                    "the source of the WEIGHTED weights, or None if it was not given; the config of a policy\n"
                    "shows the default")
      .def_property_readonly(
          "edge_weights",
          [](const ShortestPaths& sp) -> py::object {
            if (!sp.edge_weights) return py::none();
            return amounts_tuple(*sp.edge_weights);
          },
          "the EXPLICIT weights as a tuple with one integer per edge, or None")
      .def_property_readonly("tie_break", field_object(&ShortestPaths::tie_break), "the rule for choosing among routes of equal cost")
      .def_readonly("multipath", &ShortestPaths::multipath,
                    "True: use every route of equal cost; False: use one path per source")
      .def_readonly("parallel_edges", &ShortestPaths::parallel_edges,
                    "True: use all the parallel edges of a route; False: use one per pair of nodes, chosen by\n"
                    "cost and tie_break")
      .def("__repr__", [](const ShortestPaths& sp) {
        return "ShortestPaths(allocation=" + std::string(allocation_repr(sp.allocation)) + ", source_allocation=" +
               (sp.source_allocation ? source_allocation_repr(*sp.source_allocation) : "None") +
               ", weight_basis=" + (sp.weight_basis ? weight_basis_repr(*sp.weight_basis) : "None") +
               ", edge_weights=" + (sp.edge_weights ? "(...)" : "None") +
               ", tie_break=" + tie_break_repr(sp.tie_break) + ", multipath=" + (sp.multipath ? "True" : "False") +
               ", parallel_edges=" + (sp.parallel_edges ? "True" : "False") + ")";
      });

  py::class_<DistributedTE>(
      m, "DistributedTE",
      "Tunnels that each source sets up for itself, like the head ends of RSVP-TE. This model is\n"
      "called T1.\n"
      "\n"
      "The design demand is divided equally among the heads and then among the tunnels of each\n"
      "head, which gives the bandwidth that each tunnel requests. In turns, each head searches a\n"
      "path for its next tunnel over the links that have at least that much unreserved bandwidth,\n"
      "and at least min_unreserved_bandwidth. A tunnel that finds a path within cost_ceiling comes\n"
      "up and holds its request on every link. Otherwise it stays down and holds nothing until the\n"
      "tunnels are set up again.\n"
      "\n"
      "The offer is divided equally among the heads and then among the tunnels of each head that\n"
      "are up. A head without one loses its share. A tunnel can carry more than it holds, since\n"
      "holds only affect the setup of tunnels.\n"
      "\n"
      "With last_resort, a path with fewer marked edges is preferred to a cheaper one. If the\n"
      "tunnels found without marks admit more under LOSSLESS, or deliver more under LOSSY, they are\n"
      "used instead.")
      .def(py::init([](const TunnelCount& tunnels, const py::object& cost_ceiling, const py::object& min_unreserved,
                       RouteTieBreak tie_break, StrictBool parallel_edges, const py::object& last_resort) {
             DistributedTE ca;
             ca.tunnel_count = tunnels;
             ca.tie_break = tie_break;
             ca.parallel_edges = parallel_edges;
             ca.cost_ceiling = cost_ceiling_of(cost_ceiling);
             ca.min_unreserved_bandwidth = integer_value(min_unreserved, std::numeric_limits<Amount>::min(),
                                                          std::numeric_limits<Amount>::max(), "min_unreserved_bandwidth");
             ca.last_resort = last_resort_of(last_resort);
             return ca;
           }),
           py::arg("tunnel_count"), py::kw_only(), py::arg("cost_ceiling") = py::none(),
           py::arg("min_unreserved_bandwidth") = 0,
           py::arg_v("tie_break", RouteTieBreak::FewerHops, "RouteTieBreak.FEWER_HOPS"),
           py::arg("parallel_edges") = StrictBool {true}, py::arg("last_resort") = py::none(),
           "tunnel_count is a TunnelCount without up_to. cost_ceiling is an AbsoluteCost, a CostStretch\n"
           "or None. min_unreserved_bandwidth is a number of units in [0, 2^62) that a link must have\n"
           "free to be used; it is never held. tie_break and parallel_edges choose among paths of equal\n"
           "cost by the unreserved bandwidth. last_resort is an Eligibility that excludes only edges;\n"
           "these edges are used last and not forbidden.\n"
           "\n"
           "A wrong type raises TypeError here. The values are checked, with ValueError, when a policy\n"
           "or an evaluator uses the model.")
      .def_property_readonly("last_resort", [](const DistributedTE& ca) { return optional_shared(ca.last_resort); },
                             "the Eligibility whose excluded edges are used last, or None")
      .def_property_readonly(
          "tunnel_count", [](const DistributedTE& ca) { return typed_object(ca.tunnel_count); },
          "the number of tunnels per head")
      .def_property_readonly(
          "cost_ceiling",
          [](const DistributedTE& ca) -> py::object {
            if (!ca.cost_ceiling.has_value()) return py::none();
            return std::visit([](const auto& x) { return object_of(x); }, *ca.cost_ceiling);
          },
          "the AbsoluteCost or CostStretch that limits the cost of a path, or None")
      .def_property_readonly("min_unreserved_bandwidth", int_reader(&DistributedTE::min_unreserved_bandwidth),
                    "the unreserved units that a link needs to be considered, even if a tunnel requests less;\n"
                    "never held")
      .def_property_readonly("tie_break", field_object(&DistributedTE::tie_break), "the rule for choosing among paths of equal cost")
      .def_readonly("parallel_edges", &DistributedTE::parallel_edges,
                    "True: consider all parallel edges; False: consider one per pair of nodes, chosen by\n"
                    "last-resort mark, cost and tie_break")
      .def("__repr__", [](const DistributedTE& ca) {
        std::string ceiling = "None";
        if (ca.cost_ceiling.has_value()) {
          ceiling = std::visit([](const auto& x) { return own_repr(typed_object(x)); }, *ca.cost_ceiling);
        }
        return "DistributedTE(TunnelCount(" + std::to_string(ca.tunnel_count.per_head) + (ca.tunnel_count.up_to ? ", up_to=True)" : ")") +
               ", cost_ceiling=" + ceiling + ", min_unreserved_bandwidth=" + std::to_string(ca.min_unreserved_bandwidth) +
               ", tie_break=" + std::string(tie_break_repr(ca.tie_break)) +
               ", parallel_edges=" + (ca.parallel_edges ? "True" : "False") +
               (ca.last_resort ? ", last_resort=..." : "") + ")";
      });

  py::class_<CentralizedTE>(m, "CentralizedTE",
                     "A controller that sees the whole network and can use any route, or only the edges of\n"
                     "support.\n"
                     "\n"
                     "Without tunnel_count it finds the flow that delivers the most, up to the offer, at the\n"
                     "lowest total cost. It can move its own earlier traffic but not that of other policies.\n"
                     "source_allocation decides whether it may choose how much each source sends (OPTIMIZED) or\n"
                     "has to divide the total equally (EQUAL) or by source_weights (WEIGHTED). A place solves for\n"
                     "the amount already delivered plus the new offer. Its program contains one tunnel for each\n"
                     "path of the solution.\n"
                     "\n"
                     "With tunnel_count the model is called T2. The design demand is divided equally among the\n"
                     "heads and then among the tunnels of each head. The controller lays the tunnels in rounds, in\n"
                     "each one the next tunnel of every head in turn. A tunnel takes the cheapest path on which\n"
                     "all links have its share free. If no path has it, the tunnel is planned with the largest\n"
                     "bandwidth that one path still has, and it is down if there is none. With prefer_headroom,\n"
                     "the least used links decide among paths of equal cost. The planned bandwidth is never held.\n"
                     "\n"
                     "Traffic is divided equally among the heads and among the tunnels of each head that are up,\n"
                     "whatever their planned bandwidth. A head without a tunnel loses its share. A design demand\n"
                     "far above the capacity can therefore leave heads without a tunnel. For example, 12 heads\n"
                     "with 16 tunnels each share a link of 2560 units. For a design demand of 256000, a tunnel is\n"
                     "laid for 1334 units. The first two heads get 1334 and 1226, and the others nothing. LOSSLESS\n"
                     "then admits 2 units, since the third one would go to a head without a tunnel. With\n"
                     "design_demand=2560 all tunnels are up and 2560 units are admitted.\n"
                     "\n"
                     "last_resort marks edges to be used only when needed: the use of marked edges is minimized\n"
                     "before cost. If T2 plans less than the design demand, it also lays the tunnels without the\n"
                     "marks and uses them if they are planned with more in total.")
      .def(py::init([](SourceAllocation source_allocation, const py::object& source_weights, const py::object& support, const py::object& tunnels,
                       StrictBool prefer_headroom, const py::object& last_resort) {
             CentralizedTE gl(source_allocation);
             gl.source_weights = weights_of(source_weights, "source_weights");
             gl.prefer_headroom = prefer_headroom;
             if (!support.is_none()) {
               if (!py::isinstance<PredecessorDAG>(support)) throw py::type_error("CentralizedTE support must be a PredecessorDAG or None");
               gl.support = support.cast<std::shared_ptr<PredecessorDAG>>();
             }
             if (!tunnels.is_none()) {
               if (!py::isinstance<TunnelCount>(tunnels)) throw py::type_error("CentralizedTE tunnel_count must be a TunnelCount or None");
               gl.tunnel_count = tunnels.cast<TunnelCount>();
             }
             gl.last_resort = last_resort_of(last_resort);
             return gl;
           }),
           py::kw_only(), py::arg("source_allocation"), py::arg("source_weights") = py::none(), py::arg("support") = py::none(),
           py::arg("tunnel_count") = py::none(), py::arg("prefer_headroom") = StrictBool {false},
           py::arg("last_resort") = py::none(),
           "source_allocation is required. WEIGHTED needs source_weights, one integer in [0, 2^62) per\n"
           "node of the graph, of which only those of the sources are used. T2 with several sources\n"
           "needs EQUAL.\n"
           "\n"
           "support is a PredecessorDAG that restricts the controller to its edges. tunnel_count is a\n"
           "TunnelCount and selects T2. prefer_headroom applies only to T2. last_resort is an\n"
           "Eligibility that excludes only edges; these edges are used last and not forbidden.\n"
           "\n"
           "A wrong type raises TypeError here. The combination is checked, with ValueError, when a\n"
           "policy or an evaluator uses the model.")
      .def_property_readonly("last_resort", [](const CentralizedTE& gl) { return optional_shared(gl.last_resort); },
                             "the Eligibility whose excluded edges are used last, or None")
      .def_property_readonly("source_allocation", field_object(&CentralizedTE::source_allocation), "EQUAL, OPTIMIZED or WEIGHTED")
      .def_property_readonly("source_weights", [](const CentralizedTE& gl) -> py::object {
        if (!gl.source_weights) return py::none();
        return amounts_tuple(*gl.source_weights);
      }, "the declared weights as a tuple with one integer per node, or None")
      .def_property_readonly(
          "support",
          [](const CentralizedTE& gl) {
            return optional_shared(gl.support);
          },
          "the PredecessorDAG that limits the usable edges, or None")
      .def_property_readonly(
          "tunnel_count", [](const CentralizedTE& gl) { return optional_of(gl.tunnel_count); },
          "the number of tunnels per head for T2, or None")
      .def_readonly("prefer_headroom", &CentralizedTE::prefer_headroom,
                    "whether T2 spreads its tunnels over links of equal cost")
      .def("__repr__", [](const CentralizedTE& gl) {
        // The source allocation and every other field that is set.
        std::string out;
        const auto add = [&](const std::string& part) { out += (out.empty() ? "" : ", ") + part; };
        add("source_allocation=" + std::string(source_allocation_repr(gl.source_allocation)));
        if (gl.source_weights) add("source_weights=...");
        if (gl.support) add("support=...");
        if (gl.tunnel_count.has_value()) {
          add("tunnel_count=TunnelCount(" + std::to_string(gl.tunnel_count->per_head) + (gl.tunnel_count->up_to ? ", up_to=True)" : ")"));
        }
        if (gl.prefer_headroom) add("prefer_headroom=True");
        if (gl.last_resort) add("last_resort=...");
        return "CentralizedTE(" + out + ")";
      });

  py::class_<Pinned>(m, "Pinned",
                     "Forwards over a program that already exists and computes no routes. The policy must have the\n"
                     "same sources and destinations as the program.\n"
                     "\n"
                     "The policy's eligibility models a failure that the network has noticed. Tunnels that touch\n"
                     "an excluded node or edge are withdrawn, branching routes lose their excluded edges, and a\n"
                     "source that can no longer reach a destination leaves its share to the others. black_holes\n"
                     "models a failure that nothing has reacted to. The program stays unchanged, and traffic that\n"
                     "reaches an excluded element of this mask is lost there.")
      .def(py::init([](const std::shared_ptr<ForwardingProgram>& program, const std::shared_ptr<Eligibility>& black_holes) {
             if (!program) throw py::type_error("Pinned program must be a ForwardingProgram");
             Pinned p;
             p.program = program;
             p.black_holes = black_holes;
             return p;
           }),
           py::arg("program"), py::kw_only(), py::arg("black_holes") = nullptr,
           "program is a ForwardingProgram, and black_holes an Eligibility or None. Both must belong to\n"
           "the graph of the policy, which is checked when a policy or an evaluator uses the model.")
      .def_property_readonly(
          "program", [](const Pinned& p) { return typed_shared(p.program); },
          "the program that is forwarded")
      .def_property_readonly(
          "black_holes",
          [](const Pinned& p) {
            return optional_shared(p.black_holes);
          },
          "the Eligibility whose excluded nodes and edges lose the traffic that reaches them, or None")
      .def("__repr__", [](const Pinned& p) {
        return "Pinned(tunnels=" + std::to_string(p.program->tunnels().size()) + ")";
      });
}

} // namespace netgraph::core::bindings
