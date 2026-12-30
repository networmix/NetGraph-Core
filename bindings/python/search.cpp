// spf with SpfOptions and SpfResult, the public search, and UNREACHABLE.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "netgraph/core/detail/endpoints.hpp"
#include "netgraph/core/detail/enum_domain.hpp"
#include "netgraph/core/detail/search_detail.hpp"
#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/graph.hpp"
#include "netgraph/core/options.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/search.hpp"
#include "netgraph/core/types.hpp"
#include "integers.hpp"
#include "strict_bool.hpp"
#include "publication.hpp"
#include "values.hpp"
#include "registration.hpp"
#include "native_call.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

// The Python form of SpfOptions: the arguments as given (targets and residual are
// validated at the call, in spf's validation order, on their unnarrowed values); the Eligibility is
// held by reference count.
struct PySpfOptions {
  Direction direction;
  RouteTieBreak tie_break;
  bool multipath;
  bool parallel_edges;
  py::object targets;
  py::object residual;
  std::shared_ptr<Eligibility> eligibility;
};

// The Python form of SpfResult: every field already a Python object (made by the call through
// the checked allocations), so reading one allocates nothing.
struct PySpfResult {
  py::object costs;        // a read-only int64 array (full searches) or None
  py::object dag;          // PredecessorDAG
  py::object target_cost;  // an int, or None (no target reached, or a full search)
};

} // namespace

void register_search(py::module_& m) {
  m.attr("UNREACHABLE") = py::int_(kUnreachable);

  py::class_<PySpfOptions>(
      m, "SpfOptions",
      "The options of spf.\n"
      "\n"
      "targets is a node ID or a sequence of them. With targets, the search stops at the nearest\n"
      "ones; without, it covers every node. multipath=True keeps every route of equal cost, and\n"
      "False, which needs targets, keeps one path. With parallel_edges=False one edge per pair of\n"
      "nodes is used. tie_break chooses among routes of equal cost, and a HIGHER_* rule needs\n"
      "multipath or parallel_edges to be False.\n"
      "\n"
      "residual gives the free capacity per EdgeId, from 0 to the capacity. A zero excludes the\n"
      "edge. HIGHER_AVAILABLE_CAPACITY and HIGHER_HEADROOM use the free capacity to break ties.\n"
      "HIGHER_CAPACITY uses the full capacity. Without residual, every edge is eligible regardless\n"
      "of capacity, and its available capacity equals its capacity. spf checks the values.")
      .def(py::init([](Direction direction, const py::object& targets, RouteTieBreak tie_break, StrictBool multipath,
                       StrictBool parallel_edges, const py::object& residual,
                       const std::shared_ptr<Eligibility>& eligibility) {
             detail::check_member(direction, "direction");
             return PySpfOptions {direction, tie_break, multipath, parallel_edges, targets, residual, eligibility};
           }),
           py::arg("direction"), py::kw_only(), py::arg("targets") = py::none(),
           py::arg_v("tie_break", RouteTieBreak::FewerHops, "RouteTieBreak.FEWER_HOPS"),
           py::arg("multipath") = StrictBool {true}, py::arg("parallel_edges") = StrictBool {true},
           py::arg("residual") = py::none(), py::arg("eligibility") = nullptr)
      .def_property_readonly("direction", field_object(&PySpfOptions::direction), "FORWARD or REVERSE")
      .def_property_readonly("tie_break", field_object(&PySpfOptions::tie_break), "the rule for choosing among routes of equal cost")
      .def_readonly("multipath", &PySpfOptions::multipath,
                    "True: keep every route of equal cost; False: keep one path")
      .def_readonly("parallel_edges", &PySpfOptions::parallel_edges,
                    "True: keep all parallel edges; False: keep one per pair of nodes, chosen by cost and\n"
                    "tie_break")
      .def_readonly("targets", &PySpfOptions::targets, "the targets as given, or None for a search of every node")
      .def_readonly("residual", &PySpfOptions::residual,
                    "the free capacity per EdgeId as given, or None")
      .def_property_readonly("eligibility", shared_field(&PySpfOptions::eligibility), "the Eligibility, or None if everything is allowed");

  py::class_<PySpfResult>(m, "SpfResult",
                          "The result of spf: the distances without targets, the distance of the nearest target with\n"
                          "them, and in both cases the shortest routes as a PredecessorDAG.")
      .def_property_readonly(
          "costs", [](const PySpfResult& r) { return r.costs ? r.costs : py::object(py::none()); },
          "without targets: read-only int64[N], the distance of each node from the roots, or to the\n"
          "roots for REVERSE, with UNREACHABLE for nodes that were not reached; None with targets")
      .def_property_readonly(
          "dag", [](const PySpfResult& r) { return r.dag; },
          "the shortest routes, with edges in their own direction: to every node without targets, to\n"
          "the nearest targets with them, and the single path for multipath=False")
      .def_property_readonly(
          "target_cost", [](const PySpfResult& r) { return r.target_cost ? r.target_cost : py::object(py::none()); },
          "with targets: the distance of the nearest ones, or None if none was reached; None without\n"
          "targets")
      .def("__repr__", [](const PySpfResult& r) {
        std::string tc = r.target_cost && !r.target_cost.is_none() ? std::string(py::str(r.target_cost)) : "None";
        return "SpfResult(costs=" + std::string(r.costs ? "array" : "None") +
               ", dag_entries=" + std::to_string(r.dag.cast<const PredecessorDAG&>().via_edges().size()) +
               ", target_cost=" + tc + ")";
      });

  m.def(
      "spf",
      [](const std::shared_ptr<Graph>& graph, const py::object& roots, const py::object& opts) {
        if (!graph) throw py::type_error("graph must be a Graph");
        const auto o = options_of<PySpfOptions>(opts, "SpfOptions");
        const auto n = graph->num_nodes();
        // spf's validation order on unnarrowed values (Core repeats every check): the enumerations,
        // the roots, the targets, their overlap, a single path without targets, the ineffective tie
        // rule, the residual, then a foreign Eligibility.
        detail::check_member(o.direction, "direction");
        detail::check_member(o.tie_break, "tie_break");
        const auto r = node_ids(roots, n, "roots");
        std::optional<std::vector<NodeId>> t;
        if (!o.targets.is_none()) {
          t = node_ids(o.targets, n, "targets");
          detail::check_disjoint(detail::node_set(r, n, "roots"), detail::node_set(*t, n, "targets"), "roots",
                                 "targets");
        } else if (!o.multipath) {
          throw py::value_error("multipath = false requires targets (the single path joins a root to a target)");
        }
        if (detail::RouteChoice {o.tie_break, o.multipath, o.parallel_edges}.tie_is_ineffective()) {
          throw py::value_error("spf tie_break requires multipath=False or parallel_edges=False");
        }
        std::optional<std::vector<Amount>> res;
        if (!o.residual.is_none()) res = edge_units(o.residual, *graph, "residual");
        SpfOptions c(o.direction);
        c.tie_break = o.tie_break;
        c.multipath = o.multipath;
        c.parallel_edges = o.parallel_edges;
        c.targets = std::move(t);
        if (res.has_value()) c.residual = std::span<const Amount>(*res);
        c.eligibility = o.eligibility.get();
        if (c.eligibility && c.eligibility->graph_uid() != graph->uid()) {
          throw py::value_error("foreign Eligibility: built for another graph");
        }
        auto result = native_call([&] { return spf(*graph, r, c); });
        // The result's Python objects, each through a checked allocation: a failure raises.
        auto [obj, slot] = new_object<PySpfResult>();
        if (result.costs.has_value()) {
          py::array_t<std::int64_t> costs(static_cast<py::ssize_t>(result.costs->size()));
          std::copy(result.costs->begin(), result.costs->end(), costs.mutable_data());
          py::detail::array_proxy(costs.ptr())->flags &= ~py::detail::npy_api::NPY_ARRAY_WRITEABLE_;
          slot->costs = std::move(costs);
        }
        slot->dag = object_from<PredecessorDAG>(std::move(result.dag));
        if (result.target_cost.has_value() && *result.target_cost != kUnreachable) {
          slot->target_cost = int_object(*result.target_cost);
        }
        return std::move(obj);
      },
      py::arg("graph"), py::arg("roots"), py::arg("options"),
      "Finds the shortest paths from a set of roots, or to them with Direction.REVERSE. roots is a\n"
      "node ID or a sequence of them, all at distance 0.\n"
      "\n"
      "Without targets the result has the distance of every node and all the shortest routes. With\n"
      "targets the search stops at the nearest ones, and the result has their distance and the\n"
      "routes to them. With multipath=False it has a single path: the first by cost, then under a\n"
      "HIGHER_* tie_break by the larger bottleneck, then by fewer hops, then by the smaller\n"
      "sequence of EdgeIds.\n"
      "\n"
      "Excluded roots and targets are skipped, and if all the roots are excluded the result is\n"
      "empty. Raises TypeError for a wrong type and ValueError for any other invalid argument.");
}

} // namespace netgraph::core::bindings
