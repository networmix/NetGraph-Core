// One controlled priority: inputs and immutable result.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <vector>

#include "netgraph/core/priority_placement.hpp"
#include "integers.hpp"
#include "native_call.hpp"
#include "publication.hpp"
#include "registration.hpp"
#include "values.hpp"

namespace netgraph::core::bindings {
namespace {

template <class Rows>
py::object ranked_mapping(const Rows& items) {
  auto out = py::reinterpret_steal<py::dict>(checked(PyDict_New()).release());
  for (const auto& [id, row] : items) {
    const auto key = int_object(id);
    const auto value = object_of(row);
    if (PyDict_SetItem(out.ptr(), key.ptr(), value.ptr()) < 0) throw py::error_already_set();
  }
  return py::module_::import("types").attr("MappingProxyType")(out);
}

template <class F>
auto map_items(const py::object& object, const char* name, F convert) {
  using Pair = decltype(convert(py::object(), py::object()));
  std::vector<Pair> out;
  if (object.is_none()) return out;
  if (!PyMapping_Check(object.ptr()) || !py::hasattr(object, "keys")) {
    throw py::type_error(std::string(name) + " must be a mapping");
  }
  auto items = py::reinterpret_steal<py::list>(checked(PyMapping_Items(object.ptr())).release());
  out.reserve(items.size());
  for (const auto& item : items) {
    const auto pair = py::reinterpret_borrow<py::tuple>(item);
    out.push_back(convert(pair[0], pair[1]));
  }
  return out;
}

std::vector<NodeId> endpoints(const py::object& obj, const char* name) {
  return node_ids(obj, std::numeric_limits<NodeId>::max(), name);
}

std::int64_t rank(const py::object& obj, const char* who) {
  return integer_value(obj, 0, std::numeric_limits<std::int64_t>::max(), who);
}

} // namespace

void register_priority_placement(py::module_& m) {
  py::class_<Claim>(m, "Claim", "One demand of a priority that place_priority places.\n"
                                "\n"
                                "- sources, destinations and offer, a finite number of units, describe the demand.\n"
                                "- routing is a routing model without an admission rule, because a priority is always\n"
                                "  lossless. T1 and T2 routing belongs in an LspSet.\n"
                                "- eligibility excludes nodes and edges for this claim.\n"
                                "- lsp_sets maps a source to the ranks of the LspSet values that it may use.\n"
                                "- synthetic_ingress lists the EdgeIds that lead from an artificial common source to the\n"
                                "  physical sources. It works only with LSP sets or a Pinned tunnel program.")
      .def(py::init([](const py::object& sources, const py::object& destinations, const py::object& offer,
                     const py::object& routing, const std::shared_ptr<Eligibility>& eligibility,
                     const py::object& lsp_sets, const py::object& synthetic_ingress) {
        return Claim {endpoints(sources, "sources"), endpoints(destinations, "destinations"),
            integer_value(offer, 0, kDomainLimit - 1, "offer"), routing_of(routing), eligibility,
            map_items(lsp_sets, "lsp_sets", [](const py::object& source, const py::object& sets) {
              return std::pair(static_cast<NodeId>(integer_value(source, 0, std::numeric_limits<NodeId>::max(), "ingress source")),
                               integer_sequence<LspSetId>(sets, "LSP set ranks"));
            }), integer_sequence<EdgeId>(synthetic_ingress, "synthetic_ingress")};
      }), py::arg("sources"), py::arg("destinations"), py::arg("offer"), py::arg("routing"), py::kw_only(),
          py::arg("eligibility") = nullptr, py::arg("lsp_sets") = py::none(), py::arg("synthetic_ingress") = py::tuple());

  py::class_<LspSet>(m, "LspSet", "Tunnels to one destination that several claims of a priority share.\n"
                                  "\n"
                                  "routing is a DistributedTE or CentralizedTE model with a tunnel count. The tunnels avoid\n"
                                  "everything that this set or a claim using it excludes. They are planned for the sum of the\n"
                                  "offers that may use them.")
      .def(py::init([](const py::object& sources, const py::object& destinations,
                      const py::object& routing, const std::shared_ptr<Eligibility>& eligibility) {
        return LspSet {endpoints(sources, "sources"), endpoints(destinations, "destinations"), routing_of(routing), eligibility};
      }), py::arg("sources"), py::arg("destinations"), py::arg("routing"), py::kw_only(), py::arg("eligibility") = nullptr);

  py::class_<PriorityPlacement>(m, "PriorityPlacement", "The result of place_priority: one row per claim, and the capacity that is left for the next\n"
                                                        "priority.")
      .def_property_readonly("rows", [](const PriorityPlacement& placement) {
        return ranked_mapping(placement.rows());
      }, "The PlacementResult of each claim by rank (read-only).")
      .def_property_readonly("lsp_plans", [](const PriorityPlacement& placement) {
        return ranked_mapping(placement.lsp_plans());
      }, "The TunnelPlan of each LSP set by rank (read-only). It is empty unless\n"
         "OutputOptions(program=True) was requested.")
      .def_property_readonly("service", [](const py::object& self) {
        return readonly_view(self.cast<const PriorityPlacement&>().service(), self);
      }, "The free capacity that remains, in units per EdgeId. Pass it to the call for the next\n"
         "priority.")
      .def_property_readonly("reservable", [](const py::object& self) {
        return readonly_view(self.cast<const PriorityPlacement&>().reservable(), self);
      }, "The reservable bandwidth that remains, in units per EdgeId. Pass it to the call for the next\n"
         "priority.");

  m.def("place_priority", [](const std::shared_ptr<Graph>& graph, const py::object& claims, const py::object& lsp_sets,
                            const py::object& service, const py::object& reservable, const py::object& outputs) {
    if (claims.is_none()) throw py::type_error("claims must be a mapping");
    const auto rows = map_items(claims, "claims", [](const py::object& key, const py::object& item) {
      if (!py::isinstance<Claim>(item)) throw py::type_error("claims must map ranks to Claim values");
      return std::pair(rank(key, "claim rank"), item.cast<Claim>());
    });
    const auto sets = map_items(lsp_sets, "lsp_sets", [](const py::object& key, const py::object& item) {
      if (!py::isinstance<LspSet>(item)) throw py::type_error("lsp_sets must map ranks to LspSet values");
      return std::pair(rank(key, "LSP set rank"), item.cast<LspSet>());
    });
    const auto c = service.is_none() ? std::vector<Amount> {} : integer_sequence<Amount>(service, "service");
    const auto r = reservable.is_none() ? std::vector<Amount> {} : integer_sequence<Amount>(reservable, "reservable");
    const auto C = service.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(c);
    const auto R = reservable.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(r);
    const auto selected = outputs_of(outputs);
    return object_of(native_call([&] { return place_priority(graph, rows, sets, C, R, selected); }));
  }, py::arg("graph"), py::arg("claims"), py::kw_only(), py::arg("lsp_sets") = py::none(),
      py::arg("service") = py::none(), py::arg("reservable") = py::none(), py::arg("outputs") = py::none(),
      "Places the claims of one priority fairly, one unit at a time. The next unit goes to the\n"
      "claim with the smallest (2 * received + 1) / (2 * offer), so the claims fill in proportion\n"
      "to their offers until something limits them. Ties go to the lower rank.\n"
      "\n"
      "claims and lsp_sets map ranks, which are nonnegative integers, to Claim and LspSet values.\n"
      "service and reservable are the free capacity and the reservable bandwidth per EdgeId, by\n"
      "default the capacities of the graph. The result contains what remains of both; pass them to\n"
      "the call for the next priority.\n"
      "\n"
      "With OutputOptions(program=True) the result also keeps the forwarding, so that\n"
      "replay_forwarding can use it to study a failure.");
}

} // namespace netgraph::core::bindings
