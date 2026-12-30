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
    py::object value;
    if constexpr (requires { shared_object(row); }) value = shared_object(row);
    else value = object_of(row);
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
                                  "offers that may use them. All the sets of a priority with a controller are laid together: in\n"
                                  "each round, every head of every set lays one tunnel, in the order of the ranks. If not\n"
                                  "everything fits, or a claim can use several of these sets, the room is first shared among\n"
                                  "all claims in proportion to their offers, and the tunnels are laid for the shares.\n"
                                  "\n"
                                  "With Pinned routing, the set has the tunnels of that program, which were laid before. Their\n"
                                  "planned bandwidth is taken from what the other sets are laid on. A head must give its tunnels\n"
                                  "equal weights, and none may use an edge that the set or a claim excludes.")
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
         "OutputOptions(program=True) was requested. A set with Pinned routing has no plan here.")
      .def_property_readonly("lsp_programs", [](const PriorityPlacement& placement) {
        return ranked_mapping(placement.lsp_programs());
      }, "The ForwardingProgram with the tunnels of each LSP set by rank (read-only). It is empty\n"
         "unless OutputOptions(program=True) was requested. To use the tunnels for other offers, pin\n"
         "the program in an LspSet.")
      .def_property_readonly("service", [](const py::object& self) {
        return readonly_view(self.cast<const PriorityPlacement&>().service(), self);
      }, "The free capacity that remains, in units per EdgeId. Pass it to the call for the next\n"
         "priority.")
      .def_property_readonly("reservable", [](const py::object& self) {
        return readonly_view(self.cast<const PriorityPlacement&>().reservable(), self);
      }, "The reservable bandwidth that remains, in units per EdgeId. Pass it to the call for the next\n"
         "priority.")
      .def_property_readonly("plannable", [](const py::object& self) {
        return readonly_view(self.cast<const PriorityPlacement&>().plannable(), self);
      }, "What controllers of the next priority may plan their tunnels on, in units per EdgeId: minus\n"
         "the plans of the tunnels of a controller, whatever they carry, and minus the traffic of\n"
         "the other claims. Pass it to the call for the next priority.");

  py::class_<PlacedLspSet>(m, "PlacedLspSet", "The tunnels of one LSP set, from place_lsp_sets.")
      .def_readonly("program", &PlacedLspSet::program, "the ForwardingProgram with the tunnels")
      .def_readonly("plan", &PlacedLspSet::plan, "the TunnelPlan");

  py::class_<LspSetPlacement>(m, "LspSetPlacement", "The result of place_lsp_sets.")
      .def_property_readonly("sets", [](const LspSetPlacement& placement) {
        return ranked_mapping(placement.sets);
      }, "The PlacedLspSet of each set by rank (read-only).")
      .def_property_readonly("plannable", [](const py::object& self) {
        return readonly_view(std::span<const Amount>(self.cast<const LspSetPlacement&>().plannable), self);
      }, "What the plans leave of plannable, in units per EdgeId.")
      .def_property_readonly("divisions", [](const LspSetPlacement& placement) {
        py::tuple rows(placement.divisions.size());
        for (std::size_t i = 0; i < placement.divisions.size(); ++i) rows[i] = py::tuple(py::cast(placement.divisions[i]));
        return rows;
      }, "For each choice, the units that its head sends over each of its sets. They add up to the offer.");

  m.def("place_priority", [](const std::shared_ptr<Graph>& graph, const py::object& claims, const py::object& lsp_sets,
                            const py::object& service, const py::object& reservable, const py::object& plannable,
                            const py::object& outputs) {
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
    const auto p = plannable.is_none() ? std::vector<Amount> {} : integer_sequence<Amount>(plannable, "plannable");
    const auto P = plannable.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(p);
    const auto C = service.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(c);
    const auto R = reservable.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(r);
    const auto selected = outputs_of(outputs);
    return object_of(native_call([&] { return place_priority(graph, rows, sets, C, R, P, selected); }));
  }, py::arg("graph"), py::arg("claims"), py::kw_only(), py::arg("lsp_sets") = py::none(),
      py::arg("service") = py::none(), py::arg("reservable") = py::none(), py::arg("plannable") = py::none(),
      py::arg("outputs") = py::none(),
      "Places the claims of one priority fairly, one unit at a time. The next unit goes to the\n"
      "claim with the smallest (2 * received + 1) / (2 * offer), so the claims fill in proportion\n"
      "to their offers until something limits them. Ties go to the lower rank.\n"
      "\n"
      "claims and lsp_sets map ranks, which are nonnegative integers, to Claim and LspSet values.\n"
      "service and reservable are the free capacity and the reservable bandwidth per EdgeId, by\n"
      "default the capacities of the graph. plannable is the bandwidth on which the tunnels of a\n"
      "controller are laid, by default the service. The result contains what remains of all three;\n"
      "pass them to the call for the next priority.\n"
      "\n"
      "If the room for the tunnels of a controller had to be shared, each claim on them first gets up\n"
      "to its share, and with several sets up to its share of each. The turns then go on for what is\n"
      "left.\n"
      "\n"
      "With OutputOptions(program=True) the result also keeps the forwarding, so that\n"
      "replay_forwarding can use it to study a failure.");

  m.def("place_lsp_sets", [](const std::shared_ptr<Graph>& graph, const py::object& lsp_sets, const py::object& designs,
                            const py::object& service, const py::object& plannable, const py::object& choices) {
    const auto sets = map_items(lsp_sets, "lsp_sets", [](const py::object& key, const py::object& item) {
      if (!py::isinstance<LspSet>(item)) throw py::type_error("lsp_sets must map ranks to LspSet values");
      return std::pair(rank(key, "LSP set rank"), item.cast<LspSet>());
    });
    const auto amounts = map_items(designs, "designs", [](const py::object& key, const py::object& item) {
      return std::pair(rank(key, "design rank"), units_or_inf(item, "design"));
    });
    const auto c = service.is_none() ? std::vector<Amount> {} : integer_sequence<Amount>(service, "service");
    const auto p = plannable.is_none() ? std::vector<Amount> {} : integer_sequence<Amount>(plannable, "plannable");
    const auto C = service.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(c);
    const auto P = plannable.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(p);
    std::vector<LspChoice> demands;
    for (const auto& item : py::iter(choices)) {
      const auto pair = py::reinterpret_borrow<py::object>(item);
      if (!py::isinstance<py::tuple>(pair) || py::len(pair) != 2) throw py::type_error("choices must hold pairs (offer, ranks)");
      demands.push_back({integer_value(pair[py::int_(0)], 0, kDomainLimit - 1, "offer of a choice"),
                         integer_sequence<LspSetId>(pair[py::int_(1)], "LSP set ranks")});
    }
    return object_of(native_call([&] { return place_lsp_sets(graph, sets, amounts, C, P, demands); }));
  }, py::arg("graph"), py::arg("lsp_sets"), py::arg("designs"), py::kw_only(),
      py::arg("service") = py::none(), py::arg("plannable") = py::none(), py::arg("choices") = py::tuple(),
      "Lays the tunnels of one priority's controllers as place_priority does, without claims.\n"
      "\n"
      "lsp_sets maps ranks to LspSet values with CentralizedTE routing, and designs maps the same\n"
      "ranks to the demand for which each set is laid, in units, or float('inf') for as much as\n"
      "fits. plannable is the bandwidth on which the tunnels are laid, by default service, which\n"
      "is by default the capacities of the graph. service is only used for the\n"
      "max_lossless_offer of the plans.\n"
      "\n"
      "choices holds demands beside the designs that can use several sets, as pairs (offer, ranks).\n"
      "Each of these sets has one head, and no design may then be infinite. The result says in\n"
      "divisions what goes over each set.");
}

} // namespace netgraph::core::bindings
