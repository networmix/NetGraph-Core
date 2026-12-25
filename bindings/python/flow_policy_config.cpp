// FlowPolicyConfig and OutputOptions: the configuration of a placement.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/options.hpp"
#include "integers.hpp"
#include "strict_bool.hpp"
#include "publication.hpp"
#include "registration.hpp"
#include "values.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

Routing routing_of(const py::object& obj) {
  if (py::isinstance<ShortestPaths>(obj)) return obj.cast<ShortestPaths>();
  if (py::isinstance<DistributedTE>(obj)) return obj.cast<DistributedTE>();
  if (py::isinstance<CentralizedTE>(obj)) return obj.cast<CentralizedTE>();
  if (py::isinstance<Pinned>(obj)) return obj.cast<Pinned>();
  throw py::type_error("routing must be ShortestPaths, DistributedTE, CentralizedTE or Pinned (got " +
                       std::string(py::str(py::type::of(obj).attr("__name__"))) + ")");
}

namespace {

// The routing as a new Python object through the checked allocation (publication.hpp): a failed
// allocation raises instead of crashing.
py::object routing_obj(const Routing& r) {
  return std::visit([](const auto& x) { return object_of(x); }, r);
}

} // namespace

void register_policy_config(py::module_& m) {
  py::class_<FlowPolicyConfig>(
      m, "FlowPolicyConfig",
      "The routing model of a demand and its admission rule, LOSSLESS by default.\n"
      "\n"
      "The routing is a ShortestPaths, DistributedTE, CentralizedTE or Pinned value, which holds\n"
      "all the options of its model. A policy or an evaluator checks the combination and raises\n"
      "ValueError if the settings do not go together.")
      .def(py::init([](const py::object& routing, Admission admission) {
             return FlowPolicyConfig {routing_of(routing), admission};
           }),
           py::kw_only(), py::arg("routing"), py::arg_v("admission", Admission::Lossless, "Admission.LOSSLESS"))
      .def_property_readonly(
          "routing", [](const FlowPolicyConfig& c) { return routing_obj(c.routing); },
          "the ShortestPaths, DistributedTE, CentralizedTE or Pinned value")
      .def_property_readonly("admission", field_object(&FlowPolicyConfig::admission), "LOSSLESS or LOSSY")
      .def("__repr__", [](const FlowPolicyConfig& c) {
        std::string admission;
        switch (c.admission) {
          case Admission::Lossless: admission = "Admission.LOSSLESS"; break;
          case Admission::Lossy: admission = "Admission.LOSSY"; break;
          default: admission = "Admission(" + std::to_string(static_cast<int>(c.admission)) + ")"; break;
        }
        return "FlowPolicyConfig(routing=" + own_repr(routing_obj(c.routing)) + ", admission=" + admission + ")";
      });

  py::class_<OutputOptions>(m, "OutputOptions",
                            "Selects the result fields that cost extra time or memory. Each option requests the field of\n"
                            "PlacementResult with the same name, which is None otherwise.")
      .def(py::init([](StrictBool edge_flows, StrictBool residual, StrictBool saturated_boundary_edges, StrictBool edge_reservations,
                       StrictBool min_cut, StrictBool program, StrictBool by_source) {
             OutputOptions o;
             o.edge_flows = edge_flows;
             o.residual = residual;
             o.saturated_boundary_edges = saturated_boundary_edges;
             o.edge_reservations = edge_reservations;
             o.min_cut = min_cut;
             o.program = program;
             o.by_source = by_source;
             return o;
           }),
           py::kw_only(), py::arg("edge_flows") = StrictBool {false}, py::arg("residual") = StrictBool {false},
           py::arg("saturated_boundary_edges") = StrictBool {false}, py::arg("edge_reservations") = StrictBool {false},
           py::arg("min_cut") = StrictBool {false}, py::arg("program") = StrictBool {false},
           py::arg("by_source") = StrictBool {false})
      .def_readonly("edge_flows", &OutputOptions::edge_flows, "request PlacementResult.edge_flows")
      .def_readonly("residual", &OutputOptions::residual, "request PlacementResult.residual")
      .def_readonly("saturated_boundary_edges", &OutputOptions::saturated_boundary_edges, "request PlacementResult.saturated_boundary_edges")
      .def_readonly("edge_reservations", &OutputOptions::edge_reservations,
                    "request PlacementResult.edge_reservations")
      .def_readonly("min_cut", &OutputOptions::min_cut, "request PlacementResult.min_cut")
      .def_readonly("program", &OutputOptions::program, "request PlacementResult.program")
      .def_readonly("by_source", &OutputOptions::by_source, "request PlacementResult.by_source");
}

} // namespace netgraph::core::bindings
