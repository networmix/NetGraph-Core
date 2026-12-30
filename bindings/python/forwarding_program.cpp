// Forwarding programs: TunnelStatus, Tunnel, RouteDefinition and ForwardingProgram with from_routes and from_dag.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "netgraph/core/detail/endpoints.hpp"
#include "netgraph/core/detail/program_data.hpp"
#include "netgraph/core/graph.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/forwarding_program.hpp"
#include "integers.hpp"
#include "values.hpp"
#include "native_call.hpp"
#include "publication.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

py::typing::Union<Path, PredecessorDAG> route_obj(const RouteDefinition& r) {
  py::object out = std::holds_alternative<std::shared_ptr<const Path>>(r.route)
                       ? shared_object(std::get<std::shared_ptr<const Path>>(r.route))
                       : shared_object(std::get<std::shared_ptr<const PredecessorDAG>>(r.route));
  return py::reinterpret_steal<py::typing::Union<Path, PredecessorDAG>>(out.release());
}


// A per-edge integer argument of from_routes read without narrowing (its type defects raise
// here); its values are checked later, in the order of the call's validation.
std::optional<CheckedIntegerVector> wide_or_none(const py::object& obj, const char* name) {
  if (obj.is_none()) return std::nullopt;
  (void)sequence_length(obj, name);
  return wide_integers(obj, name);
}

// Validate and narrow captured weights at the factory's weight-validation step.
std::vector<Amount> checked_edge_weights(const CheckedIntegerVector& weights, std::size_t num_edges) {
  if (weights.size() != num_edges) throw py::value_error("edge_weights: expected " + std::to_string(num_edges) + " entries");
  for (std::size_t e = 0; e < num_edges; ++e) {
    if (!weights.in(e, 0, kDomainLimit - 1)) {
      throw py::value_error("edge_weights[" + std::to_string(e) + "] must be an integer in [0, 2^62)");
    }
  }
  return weights.narrow<Amount>();
}

} // namespace

void register_program(py::module_& m) {
  py::enum_<TunnelStatus>(m, "TunnelStatus",
                          "The state of a tunnel.\n"
                          "\n"
                          "UP means the tunnel has a path. INSUFFICIENT_BANDWIDTH means T1 found no path with\n"
                          "enough unreserved bandwidth or T2 left the tunnel down for lack of planning capacity.\n"
                          "COST_CEILING_EXCEEDED means every path with enough bandwidth exceeded the T1 cost ceiling.\n"
                          "A tunnel that could not be set up has no path and stays down on replay.\n"
                          "\n"
                          "FAILED and BLACKHOLED appear only in the by_tunnel rows of a failure study. A FAILED tunnel\n"
                          "crosses a failed node or edge and has been withdrawn, so it gets no traffic. A BLACKHOLED\n"
                          "one is still used, and its traffic is lost at the first failed element.")
      .value("UP", TunnelStatus::Up)
      .value("INSUFFICIENT_BANDWIDTH", TunnelStatus::InsufficientBandwidth)
      .value("COST_CEILING_EXCEEDED", TunnelStatus::CostCeilingExceeded)
      .value("FAILED", TunnelStatus::Failed)
      .value("BLACKHOLED", TunnelStatus::Blackholed);

  py::class_<Tunnel>(m, "Tunnel",
                     "One tunnel of a ForwardingProgram (read-only).\n"
                     "\n"
                     "- entry_id identifies the tunnel in its program. The numbers can have gaps, so it is not an\n"
                     "  index into program.tunnels.\n"
                     "- head is its source, and local_index its position among the entries of that source.\n"
                     "- destination, edges and path_cost describe the path. All three are None if the tunnel\n"
                     "  could not be set up.\n"
                     "- status is UP, INSUFFICIENT_BANDWIDTH or COST_CEILING_EXCEEDED.\n"
                     "- weight is its weight in the split of the head's traffic. For T1 and T2 it is 1, or 0 for a\n"
                     "  tunnel that is down; for a path of a controller it is the solved amount; and for a\n"
                     "  supplied route it is the supplied weight.\n"
                     "- requested_bandwidth and reserved_bandwidth are what a T1 tunnel asked for and what it\n"
                     "  holds on every link of its path. They are 0 in other programs.\n"
                     "- planned_bandwidth is what a T2 tunnel is planned with, which is never held. It is 0 in other\n"
                     "  programs.")
      .def_property_readonly("entry_id", int_reader(&Tunnel::entry_id))
      .def_property_readonly("head", int_reader(&Tunnel::head))
      .def_property_readonly("local_index", int_reader(&Tunnel::local_index))
      .def_property_readonly("destination", optional_int_reader(&Tunnel::destination))
      .def_property_readonly(

          "edges",
          [](const Tunnel& t) -> py::object {
            return t.edges.has_value() ? py::object(ints_tuple(*t.edges)) : py::object(py::none());
          },
          "the EdgeIds of the path in order, or None for a tunnel that is down")
      .def_property_readonly("path_cost", optional_int_reader(&Tunnel::path_cost))
      .def_property_readonly("status", [](const Tunnel& t) { return typed_object(t.status); })
      .def_property_readonly("requested_bandwidth", int_reader(&Tunnel::requested_bandwidth))
      .def_property_readonly("reserved_bandwidth", int_reader(&Tunnel::reserved_bandwidth))
      .def_property_readonly("planned_bandwidth", int_reader(&Tunnel::planned_bandwidth))
      .def_property_readonly("weight", int_reader(&Tunnel::weight))
      .def("__repr__", [](const Tunnel& t) {
        return "Tunnel(entry_id=" + std::to_string(t.entry_id) + ", head=" + std::to_string(t.head) +
               ", weight=" + std::to_string(t.weight) + ")";
      });

  py::class_<RouteDefinition>(m, "RouteDefinition",
                    "A route for ForwardingProgram.from_routes. A Path with one edge per hop becomes a tunnel,\n"
                    "and a PredecessorDAG becomes a route that can branch. The head divides its traffic among its\n"
                    "routes by their weights; a route of weight 0 carries nothing.")
      .def(py::init([](const py::object& head, const py::object& route, const py::object& weight) {
             RouteDefinition r;
             r.head = static_cast<NodeId>(
                 integer_value(head, std::numeric_limits<NodeId>::min(), std::numeric_limits<NodeId>::max(), "head"));
             if (py::isinstance<Path>(route)) {
               r.route = std::shared_ptr<const Path>(route.cast<std::shared_ptr<Path>>());
             } else if (py::isinstance<PredecessorDAG>(route)) {
               r.route = std::shared_ptr<const PredecessorDAG>(route.cast<std::shared_ptr<PredecessorDAG>>());
             } else {
               throw py::type_error("RouteDefinition route must be a Path or a PredecessorDAG (got " +
                                    std::string(py::str(py::type::of(route).attr("__name__"))) + ")");
             }
             r.weight = integer_value(weight, std::numeric_limits<Amount>::min(), std::numeric_limits<Amount>::max(), "weight");
             return r;
           }),
           py::arg("head"), py::arg("route"), py::kw_only(), py::arg("weight") = 1,
           "head is the source node where the route starts. A route that is neither a Path nor a\n"
           "PredecessorDAG raises TypeError. from_routes checks the values, including the range [0,\n"
           "2^62) of the weight.")
      .def_property_readonly("head", int_reader(&RouteDefinition::head), "the source node where the route starts")
      .def_property_readonly("route", &route_obj, "the Path or the PredecessorDAG")
      .def_property_readonly("weight", int_reader(&RouteDefinition::weight), "the weight of the route among the routes of its head")
      .def("__repr__", [](const RouteDefinition& r) {
        return "RouteDefinition(head=" + std::to_string(r.head) + ", weight=" + std::to_string(r.weight) + ")";
      });

  py::class_<ForwardingProgram, std::shared_ptr<ForwardingProgram>>(
      m, "ForwardingProgram",
      "The routes and integer weights that a policy forwards by, as an immutable value.\n"
      "Pinned(program) uses it again on any ledger of the same graph, for example to study a\n"
      "failure.\n"
      "\n"
      "A policy provides its program as FlowPolicy.program, and a result contains one if\n"
      "OutputOptions(program=True) was requested. from_routes and from_dag build programs from your\n"
      "own routes.\n"
      "\n"
      "Traffic is divided first among the sources, equally or by source_weights, and then by each\n"
      "source among its entries by highest averages over their weights. Identical routes stay\n"
      "separate entries.")
      .def_property_readonly(

          "sources", [](const ForwardingProgram& p) { return ints_tuple(p.sources()); }, "the source nodes, ascending")
      .def_property_readonly(

          "destinations", [](const ForwardingProgram& p) { return ints_tuple(p.destinations()); },
          "the destination nodes, ascending")
      .def_property_readonly(

          "tunnels",
          [](const ForwardingProgram& p) {
            const auto t = p.tunnels();
            return tuple_of(std::vector<Tunnel>(t.begin(), t.end()));
          },
          "the tunnels in ascending entry_id; routes that can branch are not listed")
      .def_property_readonly(

          "source_weights",
          [](const ForwardingProgram& p) -> py::object {
            const auto& w = p.source_weights();
            if (!w.has_value()) return py::none();
            return pairs_tuple(*w);
          },
          "the weights of the sources as ((source, weight), ...), ascending, or None if the sources\n"
          "share equally; the program of a controller with OPTIMIZED sources keeps the amounts it\n"
          "solved for")
      .def_static(
          "from_routes",
          [](const std::shared_ptr<Graph>& graph, const py::object& sources, const py::object& destinations,
             const py::object& routes, std::optional<RouteAllocation> allocation, std::optional<WeightBasis> weight_basis,
             const py::object& edge_weights, const py::object& residual) {
            if (!graph) throw py::type_error("graph must be a Graph");
            // Conversion first (TypeError and integer type defects), then the validation order of
            // from_routes; the values beyond int64 are checked here in that order.
            if (is_invalid_sequence(routes)) throw py::type_error("routes must be a sequence of RouteDefinition");
            std::vector<RouteDefinition> rs;
            for (const auto& item : py::reinterpret_borrow<py::sequence>(routes)) {
              if (!py::isinstance<RouteDefinition>(item)) throw py::type_error("routes must be a sequence of RouteDefinition");
              rs.push_back(item.cast<RouteDefinition>());
            }
            const auto ew = wide_or_none(edge_weights, "edge_weights");
            const auto rw = wide_or_none(residual, "residual");
            const auto n = graph->num_nodes();
            const auto s = detail::node_set(node_ids(sources, n, "sources"), n, "sources");
            const auto d = detail::node_set(node_ids(destinations, n, "destinations"), n, "destinations");
            detail::check_disjoint(s, d, "sources", "destinations");
            if (rs.empty()) throw py::value_error("routes must not be empty");
            bool any_dag = false;
            for (const auto& r : rs) any_dag = any_dag || std::holds_alternative<std::shared_ptr<const PredecessorDAG>>(r.route);
            detail::check_route_options("from_routes", any_dag, allocation, weight_basis, ew.has_value(), rw.has_value());
            RouteOptions options;
            options.allocation = allocation;
            options.weight_basis = weight_basis;
            if (ew.has_value()) options.edge_weights = checked_edge_weights(*ew, static_cast<std::size_t>(graph->num_edges()));
            if (rw.has_value()) options.residual = edge_amounts(residual, *graph, "residual", "residual (units)").narrow<Amount>();
            auto checked = native_call<false>([&] { return detail::check_route_definitions(*graph, s, d, rs, options); });
            return typed_shared(native_call([&] {
              auto prepared = std::move(checked);
              return detail::ProgramAccess::from_checked_routes(s, d, rs, std::move(prepared));
            }));
          },
          py::arg("graph"), py::arg("sources"), py::arg("destinations"), py::arg("routes"), py::kw_only(),
          py::arg("allocation") = py::none(), py::arg("weight_basis") = py::none(), py::arg("edge_weights") = py::none(),
          py::arg("residual") = py::none(),
          "Builds a program from a list of RouteDefinition values. Their order and duplicates are kept,\n"
          "and the position in the list is the entry_id. The total is divided equally among the sources\n"
          "that have a route.\n"
          "\n"
          "A path must start at its head and end at the first destination it meets. A PredecessorDAG\n"
          "must lead from its head to a destination, and each one splits its own traffic, even where\n"
          "several of them meet at a router. For these routes, allocation is EQUAL (the default) or\n"
          "WEIGHTED, with weight_basis, edge_weights and residual as for from_dag; the options are\n"
          "refused if every route is a Path.\n"
          "\n"
          "Raises TypeError for a wrong type and ValueError for any other defect. The text for a\n"
          "defective route begins with its position, routes[i].")
      .def_static(
          "from_dag",
          [](const std::shared_ptr<Graph>& graph, const py::object& sources, const py::object& destinations,
             const py::object& dag, std::optional<RouteAllocation> allocation, std::optional<WeightBasis> weight_basis,
             const py::object& edge_weights, const py::object& residual) {
            if (!graph) throw py::type_error("graph must be a Graph");
            // Conversion first (TypeError and integer type defects), then the validation order of
            // from_dag; the values beyond int64 are checked here in that order.
            if (!py::isinstance<PredecessorDAG>(dag)) {
              throw py::type_error("dag must be a PredecessorDAG (got " + std::string(py::str(py::type::of(dag).attr("__name__"))) +
                                   ")");
            }
            const auto shared_dag = dag.cast<std::shared_ptr<PredecessorDAG>>();
            const auto ew = wide_or_none(edge_weights, "edge_weights");
            const auto rw = wide_or_none(residual, "residual");
            const auto n = graph->num_nodes();
            const auto s = detail::node_set(node_ids(sources, n, "sources"), n, "sources");
            const auto d = detail::node_set(node_ids(destinations, n, "destinations"), n, "destinations");
            detail::check_disjoint(s, d, "sources", "destinations");
            if (shared_dag->graph_uid() != graph->uid()) throw py::value_error("dag belongs to another graph");
            detail::check_route_options("from_dag", true, allocation, weight_basis, ew.has_value(), rw.has_value());
            RouteOptions options;
            options.allocation = allocation;
            options.weight_basis = weight_basis;
            if (ew.has_value()) options.edge_weights = checked_edge_weights(*ew, static_cast<std::size_t>(graph->num_edges()));
            if (rw.has_value()) options.residual = edge_amounts(residual, *graph, "residual", "residual (units)").narrow<Amount>();
            return typed_shared(native_call([&] { return ForwardingProgram::from_dag(*graph, s, d, shared_dag, options); }));
          },
          py::arg("graph"), py::arg("sources"), py::arg("destinations"), py::arg("dag"), py::kw_only(),
          py::arg("allocation") = py::none(), py::arg("weight_basis") = py::none(), py::arg("edge_weights") = py::none(),
          py::arg("residual") = py::none(),
          "Builds a program in which all the sources share the routes of one DAG. A router adds up the\n"
          "traffic of all the sources that reach it and splits it once, as ShortestPaths does. The\n"
          "total is divided equally among the sources that reach a destination in the DAG; the others\n"
          "do not take part.\n"
          "\n"
          "allocation is EQUAL (the default) or WEIGHTED. weight_basis selects the weights of a\n"
          "WEIGHTED split as for ShortestPaths. EXPLICIT needs edge_weights, and RESIDUAL_SNAPSHOT\n"
          "needs residual, the free capacity per edge in units. Raises TypeError for a wrong type and\n"
          "ValueError for any other defect.");
}

} // namespace netgraph::core::bindings
