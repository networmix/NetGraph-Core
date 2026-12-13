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

template <class T>
std::vector<T> integers(const py::object& object, const char* name) {
  const auto wide = wide_integers(object, name);
  for (std::size_t i = 0; i < wide.size(); ++i) {
    if (!wide.in(i, std::numeric_limits<T>::min(), std::numeric_limits<T>::max())) {
      throw py::value_error(std::string(name) + "[" + std::to_string(i) + "] is out of range");
    }
  }
  return wide.narrow<T>();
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
  py::class_<Claim>(m, "Claim", "A resolved claim in a controlled priority.")
      .def(py::init([](const py::object& sources, const py::object& destinations, const py::object& offer,
                     const py::object& routing, const std::shared_ptr<Eligibility>& eligibility,
                     const py::object& lsp_sets, const py::object& synthetic_ingress) {
        return Claim {endpoints(sources, "sources"), endpoints(destinations, "destinations"),
            integer_value(offer, 0, kDomainLimit - 1, "offer"), routing_of(routing), eligibility,
            map_items(lsp_sets, "lsp_sets", [](const py::object& source, const py::object& sets) {
              return std::pair(static_cast<NodeId>(integer_value(source, 0, std::numeric_limits<NodeId>::max(), "ingress source")),
                               integers<LspSetId>(sets, "LSP set ranks"));
            }), integers<EdgeId>(synthetic_ingress, "synthetic_ingress")};
      }), py::arg("sources"), py::arg("destinations"), py::arg("offer"), py::arg("routing"), py::kw_only(),
          py::arg("eligibility") = nullptr, py::arg("lsp_sets") = py::none(), py::arg("synthetic_ingress") = py::tuple());

  py::class_<LspSet>(m, "LspSet", "One physical set of tunnels shared by its member claims.")
      .def(py::init([](const py::object& sources, const py::object& destinations,
                      const py::object& routing, const std::shared_ptr<Eligibility>& eligibility) {
        return LspSet {endpoints(sources, "sources"), endpoints(destinations, "destinations"), routing_of(routing), eligibility};
      }), py::arg("sources"), py::arg("destinations"), py::arg("routing"), py::kw_only(), py::arg("eligibility") = nullptr);

  py::class_<PriorityPlacement>(m, "PriorityPlacement", "A completed controlled priority and its post-state.")
      .def_property_readonly("rows", [](const PriorityPlacement& placement) {
        auto out = py::reinterpret_steal<py::dict>(checked(PyDict_New()).release());
        for (const auto& [id, row] : placement.rows()) {
          const auto key = int_object(id);
          const auto value = object_of(row);
          if (PyDict_SetItem(out.ptr(), key.ptr(), value.ptr()) < 0) throw py::error_already_set();
        }
        return py::module_::import("types").attr("MappingProxyType")(out);
      }, "Read-only claim-ranked rows.")
      .def_property_readonly("lsp_plans", [](const PriorityPlacement& placement) {
        auto out = py::reinterpret_steal<py::dict>(checked(PyDict_New()).release());
        for (const auto& [id, plan] : placement.lsp_plans()) {
          const auto key = int_object(id);
          const auto value = object_of(plan);
          if (PyDict_SetItem(out.ptr(), key.ptr(), value.ptr()) < 0) throw py::error_already_set();
        }
        return py::module_::import("types").attr("MappingProxyType")(out);
      }, "Read-only tunnel plans by LSP set rank. Empty without program capture.")
      .def_property_readonly("service", [](const py::object& self) {
        return readonly_view(self.cast<const PriorityPlacement&>().service(), self);
      }, "Service remaining after actual carried loads, in EdgeId order.")
      .def_property_readonly("reservable", [](const py::object& self) {
        return readonly_view(self.cast<const PriorityPlacement&>().reservable(), self);
      }, "Reservable bandwidth remaining after actual holds, in EdgeId order.");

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
    const auto c = service.is_none() ? std::vector<Amount> {} : integers<Amount>(service, "service");
    const auto r = reservable.is_none() ? std::vector<Amount> {} : integers<Amount>(reservable, "reservable");
    const auto C = service.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(c);
    const auto R = reservable.is_none() ? std::nullopt : std::optional<std::span<const Amount>>(r);
    const auto selected = outputs_of(outputs);
    return object_of(native_call([&] { return place_priority(graph, rows, sets, C, R, selected); }));
  }, py::arg("graph"), py::arg("claims"), py::kw_only(), py::arg("lsp_sets") = py::none(),
      py::arg("service") = py::none(), py::arg("reservable") = py::none(), py::arg("outputs") = py::none(),
      "Place one resolved priority by whole-unit Webster turns. Graph-aligned service and reservable "
      "budgets default independently to graph capacities. Program capture exposes the installed tunnels "
      "and physical-set plans and retains forwarding for replay.");
}

} // namespace netgraph::core::bindings
