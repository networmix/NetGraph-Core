// FlowRecord: one flow of a ledger, as a snapshot.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <memory>
#include <string>

#include "netgraph/core/flow_record.hpp"
#include "netgraph/core/route_structures.hpp"
#include "values.hpp"
#include "publication.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

py::object cost_or_none(Cost c) { return c == kUnreachable ? py::object(py::none()) : py::object(int_object(c)); }

} // namespace

void register_flow_record(py::module_& m) {
  py::class_<FlowRecord>(
      m, "FlowRecord",
      "A snapshot of the traffic of one source or of one program entry on a ledger. For\n"
      "ShortestPaths and for CentralizedTE without a tunnel count there is one record per\n"
      "participating source, and for T1, T2 and Pinned one per entry of the program.")
      .def_property_readonly(

          "flow_id", [](const FlowRecord& r) { return int_pair(r.flow_id.first, r.flow_id.second); },
          "the pair (ledger uid, id); an id is never reused within its ledger")
      .def_property_readonly("policy_id", int_reader(&FlowRecord::policy_id), "the number of the policy that created the record, unique within the ledger")
      .def_property_readonly(
          "sources", [](const FlowRecord& r) { return ints_list(std::span<const NodeId>(r.sources)); },
          "the source nodes, ascending")
      .def_property_readonly(
          "destinations", [](const FlowRecord& r) { return ints_list(std::span<const NodeId>(r.destinations)); },
          "the destination nodes, ascending")
      .def_property_readonly("admission", field_object(&FlowRecord::admission), "LOSSLESS or LOSSY")
      .def_property_readonly("entry_id", optional_int_reader(&FlowRecord::entry_id),
                    "the program entry that the record belongs to for T1, T2 and Pinned; otherwise None")
      .def_property_readonly(
          "route", [](const FlowRecord& r) { return typed_shared(r.route); },
          "the route as a PredecessorDAG; reading the same state again can return a different object\n"
          "with an equal value")
      .def_property_readonly(
          "min_route_cost", [](const FlowRecord& r) { return cost_or_none(r.min_route_cost); },
          "the cost of the cheapest path in the route, or None if the route is empty")
      .def_property_readonly(

          "offered",
          [](const FlowRecord& r) -> py::object {
            return r.offered.has_value() ? counter_int(*r.offered) : py::object(py::none());
          },
          "the units offered under LOSSY, summed over the calls of the epoch; None under LOSSLESS")
      .def_property_readonly("delivered", int_reader(&FlowRecord::delivered), "the units delivered to the destinations")
      .def_property_readonly(
          "edge_flows", [](const FlowRecord& r) { return pairs_list(r.edge_flows); },
          "the units carried on each edge as [(EdgeId, units)], ascending")
      .def_property_readonly(
          "edge_drops",
          [](const FlowRecord& r) { return pairs_list(r.edge_drops); },
          "the units dropped on each edge as [(EdgeId, units)], ascending and summed over the calls of\n"
          "the epoch; empty under LOSSLESS")
      .def_property_readonly(
          "edge_reservations", [](const FlowRecord& r) { return pairs_list(r.edge_reservations); },
          "the bandwidth that a T1 tunnel holds on each link of its path as [(EdgeId, units)],\n"
          "ascending; empty for other records")
      .def("__repr__", [](const FlowRecord& r) {
        return "FlowRecord(flow_id=(" + std::to_string(r.flow_id.first) + ", " + std::to_string(r.flow_id.second) +
               "), policy_id=" + std::to_string(r.policy_id) + ", delivered=" + std::to_string(r.delivered) + ")";
      });
}

} // namespace netgraph::core::bindings
