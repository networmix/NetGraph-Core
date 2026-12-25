// FlowLedger: the integer ledger of one graph.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <memory>

#include "netgraph/core/flow_ledger.hpp"
#include "netgraph/core/graph.hpp"
#include "integers.hpp"
#include "values.hpp"
#include "netgraph/core/detail/ledger_access.hpp"
#include "netgraph/core/detail/endpoints.hpp"
#include "native_call.hpp"
#include "publication.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

void register_flow_ledger(py::module_& m) {
  [[maybe_unused]] auto ledger_class = py::class_<FlowLedger, std::shared_ptr<FlowLedger>>(
      m, "FlowLedger",
      "The traffic and the tunnel reservations of all the policies on one graph.\n"
      "\n"
      "The two are accounted separately. Carried traffic reduces residual(), the capacity that\n"
      "forwarding uses. The bandwidth held by T1 tunnels reduces unreserved(), which only the setup\n"
      "of tunnels uses. Traffic may therefore use bandwidth that a tunnel holds.\n"
      "\n"
      "Policies place and remove the traffic. reset() replaces the baselines and clears what\n"
      "deleted policies left behind. It is refused while a policy is bound to the ledger.")
      .def(py::init([](const std::shared_ptr<Graph>& graph, const py::object& service_baseline, const py::object& reservation_baseline) {
             if (!graph) throw py::type_error("graph must be a Graph");
             const auto caps = graph->edge_capacity_units();
             const auto r = service_baseline.is_none() ? std::vector<Amount>(caps.begin(), caps.end())
                                               : edge_units(service_baseline, *graph, "service_baseline");
             const auto u = reservation_baseline.is_none() ? std::vector<Amount>(caps.begin(), caps.end())
                                                 : edge_units(reservation_baseline, *graph, "reservation_baseline");
             return native_call([&] { return std::make_shared<FlowLedger>(graph, r, u); });
           }),
           py::arg("graph"), py::arg("service_baseline") = py::none(), py::kw_only(), py::arg("reservation_baseline") = py::none(),
           "service_baseline and reservation_baseline give the free capacity and the reservable\n"
           "bandwidth at the start, in units per edge between 0 and the capacity of the edge. Without\n"
           "them, both start at the capacities. Use lower values for load from outside the library.\n"
           "Raises TypeError for a wrong type and ValueError for a wrong length or a value out of range.")
      .def(
          "graph", [](const FlowLedger& fg) { auto graph = native_call([&] { return std::shared_ptr<const Graph>(fg.graph()); }); return typed_shared(std::move(graph)); },
          "the graph of the ledger")
      .def(
          "residual", [](const FlowLedger& fg) { return int64_array(native_call([&] { return fg.residual(); })); },
          "int64[E] copy: the service baseline minus carried()")
      .def(
          "carried", [](const FlowLedger& fg) { return int64_array(native_call([&] { return fg.carried(); })); },
          "int64[E] copy: the units that all policies carry on each edge")
      .def(
          "reserved", [](const FlowLedger& fg) { return int64_array(native_call([&] { return fg.reserved(); })); },
          "int64[E] copy: the units that T1 tunnels hold on each edge")
      .def(
          "unreserved", [](const FlowLedger& fg) { return int64_array(native_call([&] { return fg.unreserved(); })); },
          "int64[E] copy: the reservation baseline minus reserved()")
      .def(
          "records", [](const FlowLedger& fg) { return list_of(native_call([&] { return fg.records(); })); },
          "All records as snapshots in FlowId order, including those left by policies that were deleted\n"
          "without remove().")
      .def(
          "record",
          [](const FlowLedger& fg, const py::object& flow_id) { const auto id = flow_id_of(flow_id); return typed_object(native_call([&] { return fg.record(id); })); },
          py::arg("flow_id"),
          "The record with this FlowId. Raises ValueError if it belongs to another ledger or no longer\n"
          "exists.")
      .def(
          "saturated_boundary_edges",
          [](const FlowLedger& fg, const py::object& sources, const std::shared_ptr<Eligibility>& elig) {
            const auto s = node_ids(sources, detail::LedgerAccess::graph(fg)->num_nodes(), "sources");
            if (elig && elig->graph_uid() != detail::LedgerAccess::graph(fg)->uid()) throw py::value_error("foreign Eligibility: built for another graph");
            return native_call([&] { return fg.saturated_boundary_edges(s, elig.get()); });
          },
          py::arg("sources"), py::arg("eligibility") = nullptr,
          "Reports where traffic from the sources meets full edges. The search follows allowed edges\n"
          "with free capacity from the allowed sources and returns the full ones that lead out of the\n"
          "area it reaches, in ascending EdgeId and without edges of capacity 0. It ignores\n"
          "destinations, so the result is not a cut between sources and destinations.")
      .def(
          "reset",
          [](FlowLedger& fg, const py::object& service_baseline, const py::object& reservation_baseline) {
            const auto& graph = detail::LedgerAccess::graph(fg);
            const auto caps = graph->edge_capacity_units();
            const auto r = service_baseline.is_none() ? std::vector<Amount>(caps.begin(), caps.end())
                                              : edge_units(service_baseline, *graph, "service_baseline");
            const auto u = reservation_baseline.is_none() ? std::vector<Amount>(caps.begin(), caps.end())
                                                : edge_units(reservation_baseline, *graph, "reservation_baseline");
            native_call([&] { fg.reset(r, u); });
          },
          py::arg("service_baseline") = py::none(), py::kw_only(), py::arg("reservation_baseline") = py::none(),
          "Clears the records and holds that deleted policies left behind and sets new baselines, by\n"
          "default the capacities. Raises ValueError while a policy is bound to the ledger.")
      .def(
          "__copy__", [](const FlowLedger& fg) { return native_call([&] { return std::make_shared<FlowLedger>(fg); }); },
          "An independent ledger with the same baselines, records and holds and a new uid. Raises\n"
          "ValueError while a policy is bound to the ledger.");
#if NETGRAPH_CORE_PRIVATE_HOOKS
  ledger_class
      .def(
          "_state",
          [](const FlowLedger& fg) {
            struct Snapshot {
              std::int64_t next;
              std::vector<std::int64_t> bound, orphans;
            };
            const auto state = native_call([&] {
              const auto gate = detail::LedgerAccess::lock(fg);
              return Snapshot {detail::LedgerAccess::next_record_counter(fg),
                  detail::LedgerAccess::bound_policy_ids(fg), detail::LedgerAccess::orphan_policy_ids(fg)};
            });
            py::dict out;
            out["next_flow_id"] = state.next;
            out["bound"] = state.bound;
            out["orphans"] = state.orphans;
            return out;
          },
          "private: {next_flow_id, bound, orphans} (owner ids)");
#endif
}

} // namespace netgraph::core::bindings
