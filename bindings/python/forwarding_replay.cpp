#include "netgraph/core/detail/forwarding_replay.hpp"
#include "netgraph/core/priority_placement.hpp"

#include <limits>

#include "integers.hpp"
#include "native_call.hpp"
#include "publication.hpp"
#include "registration.hpp"
#include "values.hpp"

namespace netgraph::core::bindings {
namespace {

using Pair = py::typing::Tuple<py::int_, py::int_>;
template <class T>
using Tuple = py::typing::Tuple<T, py::ellipsis>;

template <class T>
std::vector<T> integer_sequence(const py::handle& obj, const char* name) {
  const auto values = wide_integers(obj, name);
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (!values.in(i, std::numeric_limits<T>::min(), std::numeric_limits<T>::max())) {
      throw py::value_error(std::string(name) + "[" + std::to_string(i) + "] is out of integer range");
    }
  }
  return values.narrow<T>();
}

py::sequence sequence(const py::object& obj, const char* error) {
  if (is_invalid_sequence(obj)) throw py::type_error(error);
  return py::reinterpret_borrow<py::sequence>(obj);
}

std::vector<std::pair<NodeId, Amount>> injections_of(const py::object& obj) {
  const auto pairs = sequence(obj, "injections must be a sequence of (source, amount) pairs");
  std::vector<std::pair<NodeId, Amount>> out;
  const auto size = pairs.size();
  out.reserve(size);
  for (std::size_t i = 0; i < size; ++i) {
    const auto item = checked(PySequence_GetItem(pairs.ptr(), static_cast<Py_ssize_t>(i)));
    const auto pair = sequence(item, "injections must be a sequence of (source, amount) pairs");
    if (pair.size() != 2) throw py::type_error("injections must be a sequence of (source, amount) pairs");
    const auto source = integer_value(checked(PySequence_GetItem(pair.ptr(), 0)),
                                      std::numeric_limits<NodeId>::min(), std::numeric_limits<NodeId>::max(), "injection source");
    const auto amount = integer_value(checked(PySequence_GetItem(pair.ptr(), 1)),
                                      std::numeric_limits<Amount>::min(), std::numeric_limits<Amount>::max(), "injection amount");
    out.emplace_back(static_cast<NodeId>(source), amount);
  }
  return out;
}

template <class T>
Tuple<T> typed_tuple(py::tuple value) { return py::reinterpret_steal<Tuple<T>>(value.release()); }

Tuple<ForwardingDelivery> delivery_tuple(std::vector<ForwardingDelivery> results) {
  const auto size = results.size();
  auto out = py::reinterpret_steal<py::tuple>(checked(PyTuple_New(static_cast<Py_ssize_t>(size))).release());
  for (std::size_t i = 0; i < size; ++i) {
    PyTuple_SET_ITEM(out.ptr(), static_cast<Py_ssize_t>(i), object_of(std::move(results[i])).release().ptr());
  }
  return typed_tuple<ForwardingDelivery>(std::move(out));
}

} // namespace

void register_forwarding_replay(py::module_& m) {
  py::class_<ForwardingReplay>(m, "ForwardingReplay", "An installed program and its fixed physical-source injections.")
      .def(py::init([](const std::shared_ptr<ForwardingProgram>& program, const py::object& injections,
                       const py::object& synthetic_ingress) {
        if (!program) throw py::type_error("program must be a ForwardingProgram");
        return ForwardingReplay {program, injections_of(injections), integer_sequence<EdgeId>(synthetic_ingress, "synthetic_ingress")};
      }), py::arg("program"), py::arg("injections"), py::kw_only(), py::arg("synthetic_ingress") = py::tuple())
      .def_property_readonly("program", [](const ForwardingReplay& r) { return typed_shared(r.program); })
      .def_property_readonly("injections", [](const ForwardingReplay& r) { return typed_tuple<Pair>(pairs_tuple(r.injections)); })
      .def_property_readonly("synthetic_ingress", [](const ForwardingReplay& r) {
        return typed_tuple<py::int_>(ints_tuple(std::span<const EdgeId>(r.synthetic_ingress)));
      });

  py::class_<ForwardingDelivery>(m, "ForwardingDelivery",
      "A replay row's delivered units, losses and carried loads. The aggregate\n"
      "`source_drops` includes all losses outside edges, including at downstream\n"
      "routers with no positive next-hop weight.")
      .def_property_readonly("delivered", int_reader(&ForwardingDelivery::delivered))
      .def_property_readonly("source_drops", int_reader(&ForwardingDelivery::source_drops))
      .def_property_readonly("edge_flows", [](const ForwardingDelivery& r) { return typed_tuple<Pair>(pairs_tuple(r.edge_flows)); })
      .def_property_readonly("edge_drops", [](const ForwardingDelivery& r) { return typed_tuple<Pair>(pairs_tuple(r.edge_drops)); })
      .def_property_readonly("by_source", [](const ForwardingDelivery& r) { return typed_tuple<SourceFlow>(tuple_of(r.by_source)); })
      .def_property_readonly("by_tunnel", [](const ForwardingDelivery& r) { return typed_tuple<TunnelFlow>(tuple_of(r.by_tunnel)); });

  py::exception<ContendedThroughTailError> contention(m, "ContendedThroughTailError", PyExc_ValueError);
  contention.attr("__doc__") = "A through-tail replay lost traffic on a shared edge. claims lists all participating ranks.";
  py::dict fields;
  fields["edge"] = "int";
  fields["claims"] = "tuple[int, ...]";
  contention.attr("__annotations__") = fields;
  m.def("replay_forwarding",
      [error_type = py::object(contention)](const std::shared_ptr<Graph>& graph, const py::object& replays, const std::shared_ptr<Eligibility>& down,
         const py::object& local_repair, const py::object& switchover, const py::object& capacities) {
        if (!graph) throw py::type_error("graph must be a Graph");
        const auto repairs = integer_sequence<NodeId>(local_repair, "local_repair");
        const auto switches = integer_sequence<NodeId>(switchover, "switchover");
        const auto provided = !capacities.is_none();
        const auto limits = provided ? integer_sequence<Amount>(capacities, "capacities") : std::vector<Amount> {};
        const auto capacity_override = provided ? std::optional<std::span<const Amount>>(limits) : std::nullopt;
        if (py::isinstance<PriorityPlacement>(replays)) {
          const auto& placement = replays.cast<const PriorityPlacement&>();
          try {
            return delivery_tuple(native_call([&] {
              return detail::PriorityReplay::deliver(*graph, placement, down.get(), repairs, switches, capacity_override);
            }));
          } catch (const ContendedThroughTailError& ex) {
            auto error = error_type(ex.what());
            error.attr("edge") = int_object(ex.edge);
            error.attr("claims") = amounts_tuple(ex.claims);
            PyErr_SetObject(error_type.ptr(), error.ptr());
            throw py::error_already_set();
          }
        }
        if (provided && limits.empty() && graph->num_edges() != 0) {
          // Keep the explicit empty override's error ahead of Python row conversion.
          (void)detail::prepare_replay_options(*graph, down.get(), repairs, switches, capacity_override);
        }
        const auto items = sequence(replays, "replays must be a sequence of ForwardingReplay");
        const auto size = items.size();
        std::vector<ForwardingReplay> rows;
        rows.reserve(size);
        for (std::size_t i = 0; i < size; ++i) {
          const auto row = checked(PySequence_GetItem(items.ptr(), static_cast<Py_ssize_t>(i)));
          if (!py::isinstance<ForwardingReplay>(row)) throw py::type_error("replays must be a sequence of ForwardingReplay");
          rows.push_back(row.cast<const ForwardingReplay&>());
        }
        return delivery_tuple(native_call([&] { return replay_forwarding(*graph, rows, down.get(), repairs, switches, limits); }));
      },
      py::arg("graph"), py::arg("replays"), py::kw_only(), py::arg("down") = nullptr,
      py::arg("local_repair") = py::tuple(), py::arg("switchover") = py::tuple(), py::arg("capacities") = py::none(),
      "Deliver fixed injections through installed programs without recomputation or reservations. Rows share a full link "
      "by highest averages, with ties in input order. Down is a graph Eligibility. local_repair and switchover list the enabled NodeIds. "
      "Capacities are available units in EdgeId order (None: graph capacities); zero alone triggers no reaction. "
      "A captured PriorityPlacement is also accepted. It delivers in claim rank order, splitting shared sets' "
      "original entitlements once.");
}

} // namespace netgraph::core::bindings
