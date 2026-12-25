// Eligibility: the static node and edge flags of one graph.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <memory>
#include <utility>

#include "netgraph/core/eligibility.hpp"
#include "values.hpp"
#include "native_call.hpp"
#include "publication.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

void register_eligibility(py::module_& m) {
  py::class_<Eligibility, std::shared_ptr<Eligibility>>(
      m, "Eligibility",
      "Which nodes and edges of a graph may be used, for example during a failure or maintenance.\n"
      "The value is immutable and is built by Graph.eligibility or Eligibility.intersect.")
      .def("uid", &Eligibility::uid, "0 if everything is allowed, otherwise a number that no other value has")
      .def(
          "node_allowed",
          [](const py::object& self) {
            const auto& el = self.cast<const Eligibility&>();
            return readonly_view(el.node_allowed(), self, py::dtype("bool"));
          },
          "read-only bool[N]: whether each node is allowed")
      .def(
          "edge_allowed",
          [](const py::object& self) {
            const auto& el = self.cast<const Eligibility&>();
            return readonly_view(el.edge_allowed(), self, py::dtype("bool"));
          },
          "read-only bool[E]: whether each edge is allowed, that is, neither it nor one of its\n"
          "endpoints is excluded")
      .def_static(
          "intersect",
          [](const std::shared_ptr<Eligibility>& a, const std::shared_ptr<Eligibility>& b) {
            if (!a || !b) throw py::type_error("Eligibility.intersect takes two Eligibility values");
            if (a->graph_uid() != b->graph_uid()) throw py::value_error("Eligibility.intersect: the two values belong to different graphs");
            auto r = native_call([&] { return Eligibility::intersect(*a, *b); });
            if (r.uid() == a->uid()) return typed_shared(a);
            if (r.uid() == b->uid()) return typed_shared(b);
            return typed_shared(std::make_shared<Eligibility>(std::move(r)));
          },
          py::arg("a"), py::arg("b"),
          "The nodes and edges that both values allow. If the result equals one of the operands, that\n"
          "operand is returned; otherwise the result is a new value with a new uid. Raises ValueError\n"
          "if the values belong to different graphs.");
}

} // namespace netgraph::core::bindings
