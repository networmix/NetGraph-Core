// Termination, SourceFlow, TunnelFlow, TunnelPlan and PlacementResult: the outcome of one policy call.
#include <pybind11/pybind11.h>
#include <pybind11/gil_safe_call_once.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <limits>
#include <memory>
#include <optional>
#include <string>

#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/forwarding_program.hpp"
#include "values.hpp"
#include "publication.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

// A Termination's name, without a Python object (a repr must not fail on its own allocation of an
// enum object).
const char* termination_name(Termination t) {
  switch (t) {
    case Termination::Complete: return "COMPLETE";
    case Termination::NoRoute: return "NO_ROUTE";
    case Termination::Exhausted: return "EXHAUSTED";
    case Termination::NoActiveWeight: return "NO_ACTIVE_WEIGHT";
  }
  return "?";
}

template <class T>
py::object inf_or(const std::optional<T>& r) {
  return r.has_value() ? py::object(int_object(*r)) : py::object(float_object(std::numeric_limits<double>::infinity()));
}

py::object counter_or_none(const std::optional<Counter128>& c) {
  return c.has_value() ? counter_int(*c) : py::object(py::none());
}

// fractions.Fraction, imported once when the module is registered: TunnelPlan.max_fractional_bandwidth_per_tunnel only
// calls it (an import inside a getter can absorb a failed allocation and still succeed).
py::gil_safe_call_once_and_store<py::object>& fraction_class() {
  PYBIND11_CONSTINIT static py::gil_safe_call_once_and_store<py::object> storage;
  return storage;
}

} // namespace

void register_placement_result(py::module_& m) {
  fraction_class().call_once_and_store_result([] { return py::module_::import("fractions").attr("Fraction"); });
  py::enum_<Termination>(m, "Termination",
                         "How a call ended.\n"
                         "\n"
                         "COMPLETE: the offer was 0, the whole offer was admitted under LOSSLESS, or a finite offer\n"
                         "was sent under LOSSY. Under LOSSY some of the traffic may have been lost. NO_ROUTE: no\n"
                         "source has a route to a destination. NO_ACTIVE_WEIGHT: the program has routes, but none can\n"
                         "take traffic, because the weights that remain are 0 or every tunnel that was up has failed.\n"
                         "EXHAUSTED: less than the offer was admitted, or the offer was infinite.\n"
                         "\n"
                         "If several apply, the first counts in this order: an offer of 0, NO_ROUTE, NO_ACTIVE_WEIGHT,\n"
                         "then COMPLETE or EXHAUSTED.")
      .value("COMPLETE", Termination::Complete)
      .value("NO_ROUTE", Termination::NoRoute)
      .value("EXHAUSTED", Termination::Exhausted)
      .value("NO_ACTIVE_WEIGHT", Termination::NoActiveWeight);

  py::class_<SourceFlow>(m, "SourceFlow",
                         "The traffic of one input source in the current epoch. Sources that do not take part have\n"
                         "rows of zeros. Under LOSSY, offered = delivered + source_drops + total_edge_drops.")
      .def_property_readonly("source", int_reader(&SourceFlow::source), "the source node")
      .def_property_readonly(

          "offered", [](const SourceFlow& r) { return counter_or_none(r.offered); },
          "the units that the source sent under LOSSY; None under LOSSLESS")
      .def_property_readonly(

          "admitted", [](const SourceFlow& r) { return counter_int(r.admitted); },
          "the units that entered the network: delivered under LOSSLESS, offered under LOSSY")
      .def_property_readonly("delivered", int_reader(&SourceFlow::delivered), "the units delivered to the destinations")
      .def_property_readonly(
          "source_drops", [](const SourceFlow& r) { return counter_int(r.source_drops); },
          "the units lost outside edges, at the source or at a router whose next hops all have weight\n"
          "0; 0 under LOSSLESS")
      .def_property_readonly(
          "total_edge_drops", [](const SourceFlow& r) { return counter_int(r.total_edge_drops); },
          "the units dropped on edges; 0 under LOSSLESS")
      .def("__repr__", [](const SourceFlow& r) {
        return "SourceFlow(source=" + std::to_string(r.source) + ", delivered=" + std::to_string(r.delivered) + ")";
      });

  py::class_<TunnelFlow>(m, "TunnelFlow",
                         "The traffic of one tunnel in the current epoch. It is a second view of the traffic that\n"
                         "SourceFlow reports by source, so the two must not be added. What a head loses because it has\n"
                         "no usable tunnel appears only in its SourceFlow.")
      .def_property_readonly("entry_id", int_reader(&TunnelFlow::entry_id), "the entry_id of the tunnel in its program")
      .def_property_readonly("head", int_reader(&TunnelFlow::head), "the source node of the tunnel")
      .def_property_readonly("status", field_object(&TunnelFlow::status),
                    "the TunnelStatus: UP, the reason why T1 could not set the tunnel up, or FAILED or BLACKHOLED\n"
                    "in a failure study")
      .def_property_readonly(

          "assigned", [](const TunnelFlow& r) { return counter_int(r.assigned); },
          "the units that the head sent over the tunnel")
      .def_property_readonly("delivered", int_reader(&TunnelFlow::delivered), "the units that the tunnel delivered")
      .def_property_readonly(
          "total_edge_drops", [](const TunnelFlow& r) { return counter_int(r.total_edge_drops); }, "the units of the tunnel that were dropped on edges")
      .def("__repr__", [](const TunnelFlow& r) {
        return "TunnelFlow(entry_id=" + std::to_string(r.entry_id) + ", delivered=" + std::to_string(r.delivered) + ")";
      });

  py::class_<TunnelPlan>(m, "TunnelPlan",
                         "How T1 or T2 set up its tunnels: the design demand, the shares of the heads and, for T2, the\n"
                         "sizes and the capacity they leave. The fields that only T2 has are None for T1.\n"
                         "\n"
                         "The plan describes the network at the time of the setup. forward returns it unchanged, even\n"
                         "if capacity has been taken by others since.")
      .def_property_readonly("tunnels_per_head", int_reader(&TunnelPlan::tunnels_per_head), "the number of tunnels per head; with up_to, the count that was chosen")
      .def_property_readonly(

          "design_demand", [](const TunnelPlan& p) { return inf_or(p.design_demand); },
          "the demand for which the tunnels were sized, or float('inf') if it is unlimited")
      .def_property_readonly(
          "design_by_head", [](const TunnelPlan& p) { return pairs_tuple(p.design_by_head); },
          "the design demand of each head as ((head, units), ...), ascending; empty if the design is\n"
          "unlimited")
      .def_property_readonly("total_reserved_bandwidth", int_reader(&TunnelPlan::total_reserved_bandwidth),
                    "the bandwidth held by T1 tunnels, each counted once; 0 for T2")
      .def_property_readonly(
          "heads_with_capacity",
          [](const TunnelPlan& p) -> py::object {
            return p.heads_with_capacity.has_value() ? py::object(ints_tuple(*p.heads_with_capacity)) : py::object(py::none());
          },
          "T2: the heads that have a path of free capacity to a destination, ascending; the others get\n"
          "no tunnels")
      .def_readonly("insufficient_resolution", &TunnelPlan::insufficient_resolution,
                    "T2: True if some heads have a path of free capacity, but not one whole unit per tunnel fits,\n"
                    "so that there are no tunnels")
      .def_property_readonly(
          "max_fractional_bandwidth_per_tunnel",
          [](const TunnelPlan& p) -> py::object {
            if (!p.max_fractional_bandwidth_per_tunnel.has_value()) return py::none();
            const auto& [n, d] = *p.max_fractional_bandwidth_per_tunnel;
            return fraction_object(fraction_class().get_stored(), n, d);
          },
          "T2: the largest common size as an exact fractions.Fraction; 0 if no head has free capacity")
      .def_property_readonly("max_bandwidth_per_tunnel", optional_int_reader(&TunnelPlan::max_bandwidth_per_tunnel), "T2: the largest common size in whole units; 0 if there are no tunnels")
      .def_property_readonly("planned_bandwidth_per_tunnel", optional_int_reader(&TunnelPlan::planned_bandwidth_per_tunnel), "T2: the size at which the tunnels were laid out")
      .def_property_readonly("total_planned_bandwidth", optional_int_reader(&TunnelPlan::total_planned_bandwidth), "T2: the planned size summed over all tunnels")
      .def_property_readonly(
          "total_tunnel_cost",
          [](const TunnelPlan& p) -> py::object { return p.total_tunnel_cost.has_value() ? counter_int(*p.total_tunnel_cost) : py::none(); },
          "T2: the sum of the path costs of all tunnels")
      .def_property_readonly(

          "headroom_penalty",
          [](const TunnelPlan& p) -> py::object {
            return p.headroom_penalty.has_value() ? counter_int(*p.headroom_penalty) : py::none();
          },
          "T2 with prefer_headroom: the sum over all tunnels and links of the used fraction of the link\n"
          "after adding the tunnel, scaled by 2^32 and rounded down for each tunnel, without the\n"
          "headroom-exempt links; otherwise None")
      .def_property_readonly("max_lossless_offer", optional_int_reader(&TunnelPlan::max_lossless_offer),
                    "T2: the largest offer that the tunnels carry without loss; a head without tunnels limits it,\n"
                    "because it cannot carry its share")
      .def("__repr__", [](const TunnelPlan& p) {
        return "TunnelPlan(tunnels_per_head=" + std::to_string(p.tunnels_per_head) + ", total_reserved_bandwidth=" + std::to_string(p.total_reserved_bandwidth) + ")";
      });

  py::class_<PlacementResult>(
      m, "PlacementResult",
      "The result of one call, in whole units.\n"
      "\n"
      "The fields that begin with call_, delivery_delta, termination and the three change flags\n"
      "describe the call. The others describe the demand after the call, summed over the epoch,\n"
      "which starts again at every replace, forward and remove. For evaluate they describe the\n"
      "demand as it would be.\n"
      "\n"
      "Under LOSSLESS, requested = delivered + unadmitted for finite offers. Under LOSSY, offered =\n"
      "delivered + source_drops + the sum of edge_drops. Fields that depend on an OutputOptions\n"
      "flag are None unless requested.")
      .def_property_readonly("call_delivered", int_reader(&PlacementResult::call_delivered), "the units delivered by this call; for replace, forward and evaluate, the whole new delivery")
      .def_property_readonly(
          "call_undelivered", [](const PlacementResult& r) { return inf_or(r.call_undelivered); },
          "the offer minus call_delivered, or float('inf') for an infinite offer; a later call does not\n"
          "offer it again")
      .def_property_readonly("delivery_delta", int_reader(&PlacementResult::delivery_delta),
                    "the change in the delivery of the demand, which can be negative except for place")
      .def_property_readonly(
          "call_edge_drops", [](const PlacementResult& r) { return pairs_list(r.call_edge_drops); },
          "the units that this call lost on edges as [(EdgeId, units)], ascending")
      .def_property_readonly("call_source_drops", int_reader(&PlacementResult::call_source_drops),
                    "the units that this call lost at a source without a usable route; losses at a router further\n"
                    "along the route whose next hops all have weight 0 appear only in source_drops")
      .def_property_readonly("call_path_refused", int_reader(&PlacementResult::call_path_refused),
                    "in a priority placement, the units that EXPLICIT weights of 0 would refuse even with\n"
                    "unlimited capacity; otherwise 0")
      .def_property_readonly("termination", field_object(&PlacementResult::termination), "how the call ended")
      .def_readonly("routes_changed", &PlacementResult::routes_changed,
                    "whether the routes of the program changed, including their order and duplicates; the first\n"
                    "program always sets it if it has an entry")
      .def_readonly("weights_changed", &PlacementResult::weights_changed,
                    "whether a weight of a source, route or next hop changed; a missing entry counts as weight 0")
      .def_readonly("reservations_changed", &PlacementResult::reservations_changed,
                    "whether the bandwidth that a T1 tunnel requests or holds changed; only replace and evaluate\n"
                    "of T1 can set it")
      .def_property_readonly(

          "program",
          [](const PlacementResult& r) { return optional_shared(r.program); },
          "on request: the program after the call, or the one that evaluate computed; None if no routes\n"
          "have been prepared yet")
      .def_property_readonly(

          "plan", [](const PlacementResult& r) { return optional_of(r.plan); },
          "the TunnelPlan for T1 and T2, or None. In a priority placement with captured programs, the\n"
          "plan of the LSP set if the claim uses exactly one.")
      .def_property_readonly(

          "requested",
          [](const PlacementResult& r) -> py::object {
            return r.requested.has_value() ? counter_int(*r.requested)
                                           : py::object(float_object(std::numeric_limits<double>::infinity()));
          },
          "the sum of the offers, or float('inf') after an infinite one")
      .def_property_readonly(

          "offered", [](const PlacementResult& r) { return counter_or_none(r.offered); },
          "the units sent under LOSSY; None under LOSSLESS. After an infinite offer this is the finite\n"
          "amount that the sources sent.")
      .def_property_readonly(

          "admitted", [](const PlacementResult& r) { return counter_int(r.admitted); },
          "the units that entered the network: delivered under LOSSLESS, offered under LOSSY")
      .def_property_readonly("delivered", int_reader(&PlacementResult::delivered), "the units that the demand delivers")
      .def_property_readonly(

          "unadmitted", [](const PlacementResult& r) { return counter_or_none(r.unadmitted); },
          "the units refused under LOSSLESS, or None after an infinite offer; 0 under LOSSY")
      .def_property_readonly(
          "source_drops", [](const PlacementResult& r) { return counter_int(r.source_drops); },
          "the units lost outside edges in the epoch; 0 under LOSSLESS")
      .def_property_readonly(
          "edge_drops", [](const PlacementResult& r) { return pairs_list(r.edge_drops); },
          "the units lost on edges in the epoch as [(EdgeId, units)], ascending")
      .def_property_readonly(

          "by_source", [](const PlacementResult& r) -> py::object { return r.by_source ? py::object(tuple_of(*r.by_source)) : py::object(py::none()); },
          "on request: one SourceFlow per input source, ascending. The rows add up to the totals with\n"
          "two exceptions under LOSSY. If no source has a route, or all the source weights of a\n"
          "replayed controller program are 0, the whole offer is in source_drops and the rows are zero.")
      .def_property_readonly(

          "by_tunnel", [](const PlacementResult& r) { return tuple_of(r.by_tunnel); },
          "one TunnelFlow per tunnel of the program, in ascending entry_id")
      .def_property_readonly(

          "total_cost", [](const PlacementResult& r) { return counter_or_none(r.total_cost); },
          "for CentralizedTE without a tunnel count and ShortestPaths with OPTIMIZED allocation: the\n"
          "sum of cost times flow over the edges; otherwise None")
      .def_property_readonly(
          "marginal_cost_curve",
          [](const PlacementResult& r) {
            using Curve = py::typing::List<py::typing::Tuple<py::int_, py::int_>>;
            return py::reinterpret_steal<py::typing::Optional<Curve>>(
                r.marginal_cost_curve ? pairs_list<Curve>(*r.marginal_cost_curve).release() : py::none().release());
          },
                    "for CentralizedTE with OPTIMIZED sources, without a support and a tunnel count: how much\n"
                    "each further unit adds to the total cost, as [(cost, units)], including the cost of\n"
                    "rerouting earlier units. With last_resort the cost can fall and even be negative.\n"
                    "\n"
                    "place reports the curve of all the traffic of the policy, and place(0) repeats the last one.\n"
                    "forward solves nothing and reports None. If no source has a route, the curve is empty. For\n"
                    "all other models it is None.")
      .def_property_readonly(

          "edge_flows",
          [](const PlacementResult& r) -> py::object {
            return r.edge_flows ? py::object(int64_array(*r.edge_flows)) : py::object(py::none());
          },
          "on request: int64[E], the units that the policy carries on each edge")
      .def_property_readonly(

          "residual",
          [](const PlacementResult& r) -> py::object {
            return r.residual ? py::object(int64_array(*r.residual)) : py::object(py::none());
          },
          "on request: int64[E], the free capacity of the whole ledger after the call")
      .def_property_readonly(
          "edge_reservations",
          [](const PlacementResult& r) -> py::object {
            return r.edge_reservations ? py::object(int64_array(*r.edge_reservations)) : py::object(py::none());
          },
          "on request: int64[E], the units that the policy holds on each edge; zeros for models that\n"
          "hold nothing")
      .def_property_readonly(
          "saturated_boundary_edges",
          [](const PlacementResult& r) {
            return py::reinterpret_steal<py::typing::Optional<py::typing::List<py::int_>>>(
                r.saturated_boundary_edges ? ints_list(std::span<const EdgeId>(*r.saturated_boundary_edges)).release() : py::none().release());
          },
                    "on request: FlowLedger.saturated_boundary_edges for the sources and the eligibility of the\n"
                    "policy, after the call")
      .def_property_readonly(
          "min_cut",
          [](const PlacementResult& r) {
            return py::reinterpret_steal<py::typing::Optional<py::typing::List<py::int_>>>(
                r.min_cut ? ints_list(std::span<const EdgeId>(*r.min_cut)).release() : py::none().release());
          },
                    "on request, for CentralizedTE with OPTIMIZED sources, without a support and a tunnel count:\n"
                    "the EdgeIds of the minimum cut closest to the sources, ascending. Edges that had no free\n"
                    "capacity before are included. It is None after place(0). Otherwise it is empty if no source\n"
                    "has a route, and None after forward and if the offer stopped the solve below the maximum\n"
                    "flow.")
      .def("__repr__", [](const PlacementResult& r) {
        return "PlacementResult(call_delivered=" + std::to_string(r.call_delivered) + ", termination=" +
               termination_name(r.termination) + ")";
      });
}

} // namespace netgraph::core::bindings
