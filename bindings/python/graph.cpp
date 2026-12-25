// Graph: the immutable graph on integer units and its validating constructor.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <cstdint>
#include <limits>
#include <memory>
#include <string>

#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/graph.hpp"
#include "integers.hpp"
#include "strict_float.hpp"
#include "values.hpp"
#include "native_call.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

// The unit-value step on the capacity argument whatever its shape (the shape step comes next):
// every integer entry it holds must lie in [0, 2^62). A NumPy array is read flattened; nested
// entries of a Python sequence and a non-integer non-sequence are left to the shape step.
void check_unit_values(const py::handle& edge_capacity_units) {
  const auto out_of_domain = [](const std::string& what, const std::string& value) {
    return py::value_error(what + " = " + value + " is outside the units domain [0, 2^62)");
  };
  if (py::isinstance<py::array>(edge_capacity_units)) {
    py::object flat = edge_capacity_units.attr("ravel")();
    const auto w = wide_integers(flat, "edge_capacity_units");
    for (std::size_t i = 0; i < w.size(); ++i) {
      if (!w.in(i, 0, kDomainLimit - 1)) throw out_of_domain("edge_capacity_units[" + std::to_string(i) + "]", w.text(i));
    }
    return;
  }
  if (!is_invalid_sequence(edge_capacity_units)) {
    auto seq = py::reinterpret_borrow<py::sequence>(edge_capacity_units);
    for (std::size_t i = 0; i < seq.size(); ++i) {
      py::object item = seq[i];
      if (is_nested(item)) continue;
      const std::string what = "edge_capacity_units[" + std::to_string(i) + "]";
      py::object idx = python_int(item, what);
      int overflow = 0;
      const long long v = PyLong_AsLongLongAndOverflow(idx.ptr(), &overflow);
      if (overflow != 0 || v < 0 || v >= kDomainLimit) throw out_of_domain(what, std::string(py::str(idx)));
    }
    return;
  }
  if (!is_bool(edge_capacity_units) && PyIndex_Check(edge_capacity_units.ptr())) {
    py::object idx = python_int(edge_capacity_units, "edge_capacity_units");
    int overflow = 0;
    const long long v = PyLong_AsLongLongAndOverflow(idx.ptr(), &overflow);
    if (overflow != 0 || v < 0 || v >= kDomainLimit) throw out_of_domain("edge_capacity_units", std::string(py::str(idx)));
  }
}

std::shared_ptr<Graph> make_graph(const py::object& num_nodes, const py::object& source,
                                  const py::object& destination, const py::object& edge_capacity_units,
                                  const py::object& cost, StrictFloat resolution,
                                  const py::object& headroom_exempt_input_positions) {
  // The constructor's validation order: the resolution, the unit values, the shapes, zero or
  // negative costs, the remaining bounds (ids in range, then the sums); every value is read
  // without narrowing, and the messages are the C++ constructor's, which re-checks the same order.
  (void)resolution_exponent(resolution);
  check_unit_values(edge_capacity_units);
  // The shapes: num_nodes, then every array argument rank 1 (in signature order), then equal
  // lengths; no entry of source, destination or cost is read before the cost step.
  const auto n = integer_value(num_nodes, 0, std::numeric_limits<std::int32_t>::max(), "num_nodes");
  const std::size_t m = sequence_length(source, "edge_sources");
  const std::size_t md = sequence_length(destination, "edge_destinations");
  const std::size_t mu = sequence_length(edge_capacity_units, "edge_capacity_units");
  const std::size_t mc = sequence_length(cost, "edge_costs");
  if (md != m || mu != m || mc != m) {
    throw py::value_error("edge_sources, edge_destinations, edge_capacity_units and edge_costs must have the same length (got " +
                          std::to_string(m) + ", " + std::to_string(md) + ", " + std::to_string(mu) + ", " +
                          std::to_string(mc) + ")");
  }
  const auto cap = wide_integers(edge_capacity_units, "edge_capacity_units");  // rank 1, values checked
  if (m > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
    throw py::value_error("the number of edges exceeds INT32_MAX (array length)");
  }
  const auto w = wide_integers(cost, "edge_costs");
  for (std::size_t i = 0; i < m; ++i) {
    if (w.sign(i) < 0 || (w.sign(i) == 0 && w.value[i] < 1)) {
      throw py::value_error("edge_costs[" + std::to_string(i) + "] = " + w.text(i) + ": costs must be positive (edge_costs >= 1)");
    }
  }
  const auto s = wide_integers(source, "edge_sources");
  const auto d = wide_integers(destination, "edge_destinations");
  for (std::size_t i = 0; i < m; ++i) {
    if (!s.in(i, 0, n - 1) || !d.in(i, 0, n - 1)) {
      throw py::value_error("edge " + std::to_string(i) + ": endpoint (" + s.text(i) + ", " + d.text(i) +
                            ") out of node range [0, " + std::to_string(n) + ")");
    }
  }
  constexpr auto kLimit = static_cast<std::uint64_t>(kDomainLimit);
  std::uint64_t cap_sum = 0;
  std::uint64_t cost_sum = 0;
  for (std::size_t i = 0; i < m; ++i) {
    cap_sum += static_cast<std::uint64_t>(cap.value[i]);  // each below 2^62: no wrap before the check
    if (cap_sum >= kLimit) {
      throw py::value_error("the sum of all capacities reaches the bound of the units domain (2^62 units)");
    }
    if (w.sign(i) > 0 || static_cast<std::uint64_t>(w.value[i]) >= kLimit - cost_sum) {
      throw py::value_error("the sum of all edge costs reaches the bound 2^62: path costs would overflow int64");
    }
    cost_sum += static_cast<std::uint64_t>(w.value[i]);
  }
  const auto exempt = wide_integers(headroom_exempt_input_positions, "headroom_exempt_input_positions");
  for (std::size_t i = 0; i < exempt.size(); ++i) {
    if (!exempt.in(i, 0, static_cast<std::int64_t>(m) - 1)) {
      throw py::value_error("headroom-exempt input position " + exempt.text(i) +
                            " out of edge input range [0, " + std::to_string(m) + ")");
    }
  }
  const auto exempt_v = exempt.narrow<std::int32_t>();
  auto cap_v = cap.narrow<Amount>();
  auto cost_v = w.narrow<Cost>();
  auto src_v = s.narrow<NodeId>();
  auto dst_v = d.narrow<NodeId>();
  return native_call([&] {
    return std::make_shared<Graph>(static_cast<std::int32_t>(n), src_v, dst_v, cap_v, cost_v, resolution, exempt_v);
  });
}

} // namespace

void register_graph(py::module_& m) {
  py::class_<Graph, std::shared_ptr<Graph>>(
      m, "Graph",
      "An immutable directed graph with integer capacities and costs. Parallel edges and self-loops\n"
      "are allowed.\n"
      "\n"
      "The graph sorts its edges by source, cost, destination and position in the input. The rank\n"
      "of an edge in this order is its EdgeId, which identifies it in masks, paths and results.\n"
      "input_positions() maps EdgeIds back to the input.\n"
      "\n"
      "Capacities are whole numbers of units, where one unit is the resolution q, a power of two in\n"
      "[2^-32, 2^32]. Use to_units to convert physical values. Costs are positive integers and do\n"
      "not depend on q.")
      .def(py::init(&make_graph), py::arg("num_nodes"), py::arg("edge_sources"), py::arg("edge_destinations"),
           py::arg("edge_capacity_units"), py::arg("edge_costs"), py::arg("resolution"), py::kw_only(),
           py::arg("headroom_exempt_input_positions") = py::tuple(),
           "Builds a graph from arrays with one entry per edge. Capacities are in units, each in [0,\n"
           "2^62), and costs are at least 1. The sum of the capacities and the sum of the costs must be\n"
           "below 2^62. headroom_exempt_input_positions lists positions in the input arrays, not\n"
           "EdgeIds, of edges that T2's headroom objective ignores.\n"
           "\n"
           "A wrong type, including a bool or a float in place of an integer, raises TypeError, and a\n"
           "value outside its range raises ValueError. If the input has several defects, the first is\n"
           "reported in this order: resolution, capacities, array shapes, costs below 1, node IDs, sums,\n"
           "headroom_exempt_input_positions.")
      .def("uid", &Graph::uid, "a number that identifies this graph in the process and is never reused")
      .def("resolution", &Graph::resolution, "the resolution q, the physical size of one unit")
      .def("num_nodes", &Graph::num_nodes, "the number of nodes N; node IDs run from 0 to N - 1")
      .def("num_edges", &Graph::num_edges, "the number of edges E; EdgeIds run from 0 to E - 1")
      .def(
          "edge_capacity_units", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.edge_capacity_units(), self);
          },
          "read-only int64[E]: the capacity of each edge in units, in EdgeId order")
      .def(
          "edge_costs", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.edge_costs(), self);
          },
          "read-only int64[E]: the cost of each edge, in EdgeId order")
      .def(
          "edge_sources", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.edge_sources(), self);
          },
          "read-only int32[E]: the source node of each edge, in EdgeId order")
      .def(
          "edge_destinations", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.edge_destinations(), self);
          },
          "read-only int32[E]: the destination node of each edge, in EdgeId order")
      .def(
          "input_positions", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.input_positions(), self);
          },
          "read-only int32[E]: the position of each edge in the input arrays, in EdgeId order")
      .def(
          "outgoing_offsets", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.outgoing_offsets(), self);
          },
          "read-only int32[N + 1]: the out-edges of node u are the EdgeIds from outgoing_offsets()[u]\n"
          "to outgoing_offsets()[u + 1] - 1")
      .def(
          "incoming_offsets", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.incoming_offsets(), self);
          },
          "read-only int32[N + 1]: the in-edges of node v are incoming_edges()[incoming_offsets()[v] :\n"
          "incoming_offsets()[v + 1]]")
      .def(
          "incoming_edges", [](const py::object& self) {
            const auto& g = self.cast<const Graph&>();
            return readonly_view(g.incoming_edges(), self);
          },
          "read-only int32[E]: the EdgeIds grouped by destination node; the in-edges of a node are in\n"
          "the order of cost, source and input position")
      .def(
          "eligibility",
          [](const Graph& g, const py::object& excluded_nodes, const py::object& excluded_edges) {
            // Nodes, then edges, each range-checked before narrowing (the constructor's order).
            const auto xn = wide_integers(excluded_nodes, "excluded_nodes");
            for (std::size_t i = 0; i < xn.size(); ++i) {
              if (!xn.in(i, 0, static_cast<std::int64_t>(g.num_nodes()) - 1)) {
                throw py::value_error("excluded node " + xn.text(i) + " out of node range [0, " +
                                      std::to_string(g.num_nodes()) + ")");
              }
            }
            const auto xe = wide_integers(excluded_edges, "excluded_edges");
            for (std::size_t i = 0; i < xe.size(); ++i) {
              if (!xe.in(i, 0, static_cast<std::int64_t>(g.num_edges()) - 1)) {
                throw py::value_error("excluded edge " + xe.text(i) + " out of edge range [0, " +
                                      std::to_string(g.num_edges()) + ")");
              }
            }
            const auto nodes = xn.narrow<NodeId>();
            const auto edges = xe.narrow<EdgeId>();
            return native_call([&] { return std::make_shared<Eligibility>(g.eligibility(nodes, edges)); });
          },
          py::arg("excluded_nodes") = py::tuple(), py::arg("excluded_edges") = py::tuple(),
          "An Eligibility that excludes the given nodes and EdgeIds, in any order and with repeats\n"
          "allowed. Excluding a node also excludes the edges that touch it. IDs out of range raise\n"
          "ValueError.");
}

} // namespace netgraph::core::bindings
