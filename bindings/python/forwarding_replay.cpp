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

using InstalledBranch = py::typing::Tuple<py::int_, py::int_, py::int_, py::int_, py::int_, py::int_>;
using InstalledResult = py::typing::Tuple<py::int_, Tuple<InstalledBranch>>;
using InstalledResults = py::typing::Tuple<Tuple<py::int_>, Tuple<InstalledResult>>;

InstalledResults installed_results(const InstalledReplay& result) {
  py::tuple demands(result.demands.size());
  for (std::size_t i = 0; i < result.demands.size(); ++i) {
    const auto& d = result.demands[i];
    py::tuple branches(d.branches.size());
    for (std::size_t b = 0; b < d.branches.size(); ++b) {
      branches[b] = amounts_tuple(std::span<const Amount>(d.branches[b]));
    }
    demands[i] = py::make_tuple(d.delivered, std::move(branches));
  }
  return InstalledResults(py::make_tuple(amounts_tuple(result.remaining), std::move(demands)));
}

} // namespace

void register_forwarding_replay(py::module_& m) {
  py::class_<ForwardingReplay>(m, "ForwardingReplay", "A program and the fixed traffic to send over it with replay_forwarding.\n"
                                                      "\n"
                                                      "injections lists (source, units) pairs, with each source at most once. Sources that are left\n"
                                                      "out send nothing. If the program belongs to an artificial source that stands for several\n"
                                                      "physical ones, synthetic_ingress lists the EdgeIds from it to them, and the injections name\n"
                                                      "the physical sources.")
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
      "What replay_forwarding delivered and lost for one demand. edge_flows and edge_drops are\n"
      "tuples of (EdgeId, units) pairs in ascending EdgeId order. source_drops counts all losses\n"
      "outside edges, including those at a router whose next hops all have weight 0. by_source\n"
      "and by_tunnel show the traffic per physical source and per tunnel.")
      .def_property_readonly("delivered", int_reader(&ForwardingDelivery::delivered))
      .def_property_readonly("source_drops", int_reader(&ForwardingDelivery::source_drops))
      .def_property_readonly("edge_flows", [](const ForwardingDelivery& r) { return typed_tuple<Pair>(pairs_tuple(r.edge_flows)); })
      .def_property_readonly("edge_drops", [](const ForwardingDelivery& r) { return typed_tuple<Pair>(pairs_tuple(r.edge_drops)); })
      .def_property_readonly("by_source", [](const ForwardingDelivery& r) { return typed_tuple<SourceFlow>(tuple_of(r.by_source)); })
      .def_property_readonly("by_tunnel", [](const ForwardingDelivery& r) { return typed_tuple<TunnelFlow>(tuple_of(r.by_tunnel)); });

  py::exception<ContendedThroughTailError> contention(m, "ContendedThroughTailError", PyExc_ValueError);
  contention.attr("__doc__") = "A replay of shared LSP sets that cannot attribute a loss: a claim sends traffic through the\n"
                               "destination of a set to another destination, and several claims compete for an edge on its\n"
                               "way that drops traffic. edge is that EdgeId, and claims lists the ranks of the claims.";
  py::dict fields;
  fields["edge"] = "int";
  fields["claims"] = "tuple[int, ...]";
  contention.attr("__annotations__") = fields;
  m.def("replay_installed",
      [](const py::object& capacities, const py::object& programs, const py::object& demands) {
        const auto limits = integer_sequence<Amount>(capacities, "capacities");
        std::vector<InstalledForwarding> tables;
        const auto items = sequence(programs, "programs must be a sequence of forwarding tables");
        tables.reserve(items.size());
        for (const auto& item : items) {
          const auto columns = sequence(py::reinterpret_borrow<py::object>(item),
                                        "a program must contain five integer columns");
          if (columns.size() != 5) throw py::type_error("a program must contain five integer columns");
          InstalledForwarding table;
          table.nodes = integer_sequence<NodeId>(columns[0], "nodes");
          table.offsets = integer_sequence<std::int32_t>(columns[1], "offsets");
          table.edges = integer_sequence<EdgeId>(columns[2], "edges");
          table.successors = integer_sequence<std::int32_t>(columns[3], "successors");
          table.reasons = integer_sequence<std::int32_t>(columns[4], "reasons");
          tables.push_back(std::move(table));
        }
        const auto items_demand = sequence(demands, "demands must be a sequence of installed demands");
        std::vector<InstalledDemand> rows;
        rows.reserve(items_demand.size());
        for (const auto& item : items_demand) {
          const auto row = integer_sequence<Amount>(py::reinterpret_borrow<py::object>(item), "installed demand");
          if (row.size() != 4) throw py::type_error("an installed demand must have four integers");
          if (row[0] < 0 || !std::in_range<std::size_t>(row[0]) || !std::in_range<std::int32_t>(row[1])) {
            throw std::invalid_argument("invalid installed forwarding demand position");
          }
          rows.push_back({static_cast<std::size_t>(row[0]), static_cast<std::int32_t>(row[1]), row[2], row[3]});
        }
        return installed_results(native_call([&] { return replay_installed(limits, tables, rows); }));
      },
      py::arg("capacities"), py::arg("programs"), py::arg("demands"),
      "Replay caller-installed, acyclic, equal-split forwarding tables with integer capacities.\n"
      "Tables have columns (nodes, offsets, edges, successors, reasons). Demands are\n"
      "(program, source position, priority, units). See Installed forwarding replay\n"
      "in the Core semantics for table conventions and result columns.");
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
              return replay_forwarding(*graph, placement, down.get(), repairs, switches, capacity_override);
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
        return delivery_tuple(native_call([&] { return replay_forwarding(*graph, rows, down.get(), repairs, switches, capacity_override); }));
      },
      py::arg("graph"), py::arg("replays"), py::kw_only(), py::arg("down") = nullptr,
      py::arg("local_repair") = py::tuple(), py::arg("switchover") = py::tuple(), py::arg("capacities") = py::none(),
      "Sends fixed amounts of traffic over installed programs after a failure, without computing\n"
      "routes, admitting traffic again or changing a ledger. replays is a sequence of\n"
      "ForwardingReplay values or a PriorityPlacement that was captured with\n"
      "OutputOptions(program=True). Returns one ForwardingDelivery per replay, or per claim in rank\n"
      "order.\n"
      "\n"
      "down is an Eligibility that excludes the failed nodes and edges. Only the devices you name\n"
      "react. A router in local_repair stops using its failed next hops as long as another one is\n"
      "left, and a head in switchover withdraws its tunnels that cross a failed element. Everything\n"
      "else forwards as before and loses the traffic that reaches the failure.\n"
      "\n"
      "capacities gives the available units per EdgeId, at most the capacity of the edge, which is\n"
      "the default. An edge that is only set to 0 there drops traffic, but no device reacts to it.\n"
      "Replays that meet on a full edge share it by highest averages, with ties in the order of the\n"
      "replays.");
}

} // namespace netgraph::core::bindings
