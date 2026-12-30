// FlowPolicy: the one placement engine, bound to its ledger.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <cmath>
#include <initializer_list>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "netgraph/core/shortest_path_cache.hpp"
#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/flow_ledger.hpp"
#include "netgraph/core/detail/policy_engine.hpp"
#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/forwarding_program.hpp"
#include "integers.hpp"
#include "publication.hpp"
#include "values.hpp"
#include "native_call.hpp"
#include "policy_value.hpp"
#include "netgraph/core/detail/ledger_access.hpp"
#if NETGRAPH_CORE_PRIVATE_HOOKS
#include <functional>
#include <variant>

#include "netgraph/core/detail/route_builders.hpp"
#include "netgraph/core/detail/private_hooks.hpp"
#include "trace.hpp"
#endif
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

// Register all dependencies before binding the policy. This leaves no flag or
// incremented reference behind when
// a map/vector allocation fails. with_internals supplies pybind11's registry
// lock on a free-threaded interpreter; no Python callback runs inside it.
void pin_policy(py::detail::instance* nurse, std::initializer_list<py::handle> dependencies) {
  std::vector<PyObject*> pins;
  pins.reserve(dependencies.size());
  for (const auto dependency : dependencies) {
    if (!dependency.is_none()) pins.push_back(dependency.ptr());
  }
  py::detail::with_internals([&](py::detail::internals& internals) {
    const auto [it, inserted] = internals.patients.emplace(reinterpret_cast<PyObject*>(nurse), std::move(pins));
    (void)it;
    if (!inserted) throw std::logic_error("FlowPolicy dependencies already registered");
  });
  // Arguments still pin these objects. The remaining steps cannot fail and run
  // after the registry lock, before this shell can publish a bound policy.
  for (const auto dependency : dependencies) {
    if (!dependency.is_none()) Py_INCREF(dependency.ptr());
  }
  nurse->has_patients = true;
}

// A request or a full offer: units in [0, 2^62) or +inf (float('inf')); nullopt is +inf.
std::optional<Amount> request_units(const py::object& offer) {
  return units_or_inf(offer, "offer");
}

struct PlaceRequest {
  std::optional<Amount> offer;
  OutputOptions outputs;
};

// The checked arguments of place(). The operation comes before the offer (the call's order).
PlaceRequest place_request(const FlowPolicy& policy, const py::object& offer, const py::object& outputs) {
  const auto& engine = detail::PolicyAccess::engine(policy);
  detail::check_place_operation(engine);
  PlaceRequest request {request_units(offer), outputs_of(outputs)};
  detail::check_policy_arguments(engine, detail::PolicyOperation::Place, request.offer);
  return request;
}

// A design demand argument: None absent; float('inf') the inner nullopt; an integer passed on for
// the call's own checks in their order (one outside int64 as -1, outside the domain like it); any
// other value raises the domain text here (a conversion failure comes first).
std::optional<std::optional<Amount>> design_units(const py::object& design) {
  if (design.is_none()) return std::nullopt;
  if (is_bool(design) || !PyIndex_Check(design.ptr())) return units_or_inf(design, "design_demand");
  return units_at_use(python_int(design, "design_demand"));
}

#if NETGRAPH_CORE_PRIVATE_HOOKS

// The epoch state of a policy (roster, requested, +inf, per roster source the flows).
py::dict state_obj(const py::object& self) {
  const auto& policy = policy_value(self);
  const auto& pe = detail::PolicyAccess::engine(policy);
  struct Snapshot {
    std::vector<NodeId> roster;
    Counter128 requested;
    bool infinite;
    Amount delivered;
    std::vector<FlowRecord> records;
  };
  auto snapshot = native_call([&] {
    const auto gate = detail::LedgerAccess::lock(pe.ledger);
    const auto* entry = detail::LedgerAccess::entry(pe.ledger, pe.policy_id);
    return Snapshot {pe.reachable_sources, pe.epoch.requested, pe.epoch.infinite,
                     entry != nullptr ? entry->delivered : 0,
                     detail::LedgerAccess::records(pe.ledger, pe.policy_id)};
  });
  py::dict out;
  const auto& r = pe.config.routing;
  out["mode"] = detail::model_name(r);
  out["roster"] = snapshot.roster;
  out["requested"] = counter_int(snapshot.requested);
  out["infinite"] = snapshot.infinite;
  out["delivered"] = snapshot.delivered;
  py::dict cohorts;
  // Per roster source its flows (T1, T2 and Pinned: per program entry, keyed by its position).
  const auto* gl = std::get_if<CentralizedTE>(&r);
  const bool per_entry = std::holds_alternative<Pinned>(r) || std::holds_alternative<DistributedTE>(r) ||
                         (gl != nullptr && gl->tunnel_count.has_value());
  const auto groups = per_entry ? (std::holds_alternative<Pinned>(r) ? pe.view.data->entries.size() : snapshot.records.size())
                                : snapshot.roster.size();
  for (std::size_t i = 0; i < groups; ++i) {
    py::list flows;
    if (i < snapshot.records.size()) {
      const auto& rec = snapshot.records[i];
      py::dict f;
      f["flow_id"] = py::make_tuple(rec.flow_id.first, rec.flow_id.second);
      f["src"] = rec.sources.front();
      const auto edges = detail::PredecessorDAGBuilder::ascending(*rec.route);
      f["route"] = std::vector<EdgeId>(edges.begin(), edges.end());
      f["T"] = rec.delivered;
      f["delivered"] = rec.delivered;
      f["alloc"] = pairs_list(rec.edge_flows);
      f["entry"] = rec.entry_id ? py::object(py::int_(*rec.entry_id)) : py::object(py::none());
      flows.append(f);
    }
    cohorts[py::int_(per_entry ? static_cast<std::int64_t>(i) : static_cast<std::int64_t>(snapshot.roster[i]))] = flows;
  }
  out["cohorts"] = cohorts;
  return out;
}

#endif

} // namespace

// A policy's destructor waits for its ledger gate: it runs detached, as native work does.
struct DetachedDelete {
  void operator()(FlowPolicy* policy) const noexcept {
    const Detached detached;
    delete policy;
  }
};

void register_flow_policy(py::module_& m) {
  static py::handle convergence_error;
  py::exception<ForwardingConvergenceError> convergence(m, "ForwardingConvergenceError", PyExc_RuntimeError);
  convergence.attr("__doc__") =
      "Lossy forwarding found no steady state, because edges that drop traffic depend on each other\n"
      "in a cycle. edges lists the EdgeIds of that cycle, ascending. Nothing was published.\n"
      "reason is 'period-2' for an alternating cycle. Otherwise it is 'round-limit': the rounds repeat\n"
      "a longer series of states or ran out.";
  py::dict convergence_fields;
  convergence_fields["edges"] = "tuple[int, ...]";
  convergence_fields["reason"] =
      py::module_::import("typing").attr("Literal")[py::make_tuple("period-2", "round-limit")];
  convergence.attr("__annotations__") = convergence_fields;
  convergence_error = convergence.release();
  py::register_local_exception_translator([](std::exception_ptr raised) {
    try {
      if (raised) std::rethrow_exception(raised);
    } catch (const ForwardingConvergenceError& ex) {
      auto error = convergence_error(ex.what());
      error.attr("edges") = ints_tuple(ex.edges);
      error.attr("reason") =
          ex.reason == ForwardingConvergenceReason::PeriodTwo ? "period-2" : "round-limit";
      PyErr_SetObject(convergence_error.ptr(), error.ptr());
    }
  });
  [[maybe_unused]] auto flow_policy = py::class_<FlowPolicy, std::unique_ptr<FlowPolicy, DetachedDelete>>(
      m, "FlowPolicy", py::is_final(),
      "One demand on a ledger. Policies on the same ledger share its capacity.\n"
      "\n"
      "place adds traffic, replace computes routes again for a whole new offer, and forward sends a\n"
      "new offer over the installed routes. evaluate shows what replace would do and changes\n"
      "nothing. remove takes the traffic off the ledger. A call that raises an exception leaves the\n"
      "ledger and the policy as they were; the package docstring names two limits of this\n"
      "guarantee.\n"
      "\n"
      "The offers of place add up within an epoch, which begins when the policy is created and at\n"
      "every replace, forward and remove. If a policy is deleted without remove(), its records stay\n"
      "on the ledger until FlowLedger.reset().\n"
      "\n"
      "Calls on one ledger take effect one at a time and release the global interpreter lock while\n"
      "they compute.")
      .def("__init__", [](py::detail::value_and_holder& instance, const std::shared_ptr<FlowLedger>& ledger,
                       const py::object& sources, const py::object& destinations, const FlowPolicyConfig& config,
                       const std::shared_ptr<Eligibility>& elig, const std::shared_ptr<ShortestPathCache>& cache) {
             if (!ledger) throw py::type_error("ledger must be a FlowLedger");
             const auto n = detail::LedgerAccess::graph(*ledger)->num_nodes();
             const auto s = node_ids(sources, n, "sources");
             const auto d = node_ids(destinations, n, "destinations");
             auto prepared = detail::PolicyAccess::prepare(*ledger, s, d, config, elig.get(), cache.get(), nullptr, detached_argument_work);
             // Registration and holder construction can allocate. Complete them while the
             // shell is unbound; no Python work remains after native construction publishes.
             std::unique_ptr<FlowPolicy, DetachedDelete> holder(detail::PolicyAccess::shell().release());
             auto* policy = holder.get();
             instance.inst->owned = false;
             instance.value_ptr() = policy;
             try {
               instance.type->init_instance(instance.inst, &holder);
               instance.inst->owned = true;
             } catch (...) {
               instance.value_ptr() = nullptr;
               throw;
             }
             try {
               pin_policy(instance.inst, {py::cast(ledger), py::cast(elig), py::cast(cache)});
               native_call([&] { detail::PolicyAccess::construct(*policy, std::move(prepared), cache.get()); });
             } catch (...) {
               // A failed __init__ must leave no usable shell, including explicit __new__
               // followed by a caught constructor failure. Final classes also forbid a
               // subclass that swallows __init__'s exception.
               if (instance.instance_registered()) {
                 py::detail::deregister_instance(instance.inst, instance.value_ptr(), instance.type);
                 instance.set_instance_registered(false);
               }
               instance.type->dealloc(instance);
               if (instance.inst->has_patients) py::detail::clear_patients(reinterpret_cast<PyObject*>(instance.inst));
               throw;
             }
           }, py::detail::is_new_style_constructor(),
           py::arg("ledger"),
           py::arg("sources"), py::arg("destinations"), py::arg("config"), py::arg("eligibility") = nullptr,
           py::arg("cache") = nullptr,
           "sources and destinations are node IDs or sequences of them and must not overlap. eligibility\n"
           "excludes nodes and edges, and cache is a ShortestPathCache that only ShortestPaths accepts.\n"
           "The policy keeps the ledger, the eligibility and the cache alive.\n"
           "\n"
           "The sources that take part are determined here: the allowed ones that have a route to an\n"
           "allowed destination, whatever the capacity of its links. For Pinned they come from the\n"
           "program.\n"
           "\n"
           "The configuration is checked as well. Raises ValueError for endpoints, settings or objects\n"
           "of another graph that do not fit, and TypeError for wrong types.")
      .def(
          "place",
          [](const py::object& self, const py::object& offer, const py::object& outputs) {
            auto& p = policy_value(self);
            const auto request = place_request(p, offer, outputs);
            auto [obj, slot] = new_object<PlacementResult>();
            native_call([&] { *slot = p.place(request.offer, request.outputs); });
            return std::move(obj);
          },
          py::arg("offer"), py::arg("outputs") = py::none(),
          "Adds an offer, an integer in [0, 2^62) or float('inf'), to the traffic of the demand and\n"
          "never reduces its delivery. T1 and T2 do not support it; use replace. An offer of 0 changes\n"
          "nothing and reports the current state. The first positive offer of an epoch prepares the\n"
          "routes.\n"
          "\n"
          "Under LOSSLESS the call admits as much of the offer as fits on top of what is already\n"
          "delivered. Units refused earlier are not offered again. A controller solves again for the\n"
          "sum and can reroute its own traffic. Under LOSSY only the new units are sent, over the\n"
          "capacity that is left. An infinite LOSSY offer is allowed only for ShortestPaths; there,\n"
          "each source fills its first links. After an infinite offer, any finite one, even 0, is\n"
          "refused until the next epoch.\n"
          "\n"
          "outputs requests optional fields of the PlacementResult. Raises ValueError for an offer that\n"
          "is not allowed and for a network beyond the size limits of the flow solver, and\n"
          "ForwardingConvergenceError if lossy forwarding finds no steady state.")
      .def("remove", [](const py::object& self) { auto& p = policy_value(self); native_call([&] { p.remove(); }); },
           "Takes all the traffic and holds of the policy off the ledger, clears its program and begins\n"
           "a new epoch.")
      .def("delivered", [](const py::object& self) { auto& p = policy_value(self); return native_call([&] { return p.delivered(); }); }, "the units that the demand delivers now")
      .def(
          "records", [](const py::object& self) { auto& p = policy_value(self); return list_of(native_call([&] { return p.records(); })); },
          "the records of this policy as snapshots in FlowId order")
      .def(
          "record",
          [](const py::object& self, const py::object& flow_id) {
            auto& p = policy_value(self); const auto id = flow_id_of(flow_id); return typed_object(native_call([&] { return p.record(id); })); },
          py::arg("flow_id"),
          "The record of this policy with this FlowId. Raises ValueError if it belongs to another\n"
          "ledger or policy or no longer exists.")
      .def(
          "evaluate",
          [](const py::object& self, const py::object& offer, const py::object& design_demand, const py::object& outputs) {
            auto& p = policy_value(self);
            const auto v = request_units(offer);
            const auto d = design_units(design_demand);
            const auto o = outputs_of(outputs);
            detail::check_policy_arguments(detail::PolicyAccess::engine(p), detail::PolicyOperation::Evaluate, v, d);
            auto [obj, slot] = new_object<PlacementResult>();
            native_call([&] { *slot = p.evaluate(v, d, o); });
            return std::move(obj);
          },
          py::arg("offer"), py::kw_only(), py::arg("design_demand") = py::none(), py::arg("outputs") = py::none(),
          "Computes what replace(offer, design_demand=...) would return, without changing the ledger or\n"
          "the policy. The change flags are those that replace would set. Request the computed program\n"
          "with OutputOptions(program=True).")
      .def(
          "replace",
          [](const py::object& self, const py::object& offer, const py::object& design_demand, const py::object& outputs) {
            auto& p = policy_value(self);
            const auto v = request_units(offer);
            const auto d = design_units(design_demand);
            const auto o = outputs_of(outputs);
            detail::check_policy_arguments(detail::PolicyAccess::engine(p), detail::PolicyOperation::Replace, v, d);
            auto [obj, slot] = new_object<PlacementResult>();
            native_call([&] { *slot = p.replace(v, d, o); });
            return std::move(obj);
          },
          py::arg("offer"), py::kw_only(), py::arg("design_demand") = py::none(), py::arg("outputs") = py::none(),
          "Computes routes again and replaces the traffic of the demand with a whole new offer, on the\n"
          "capacity that is free without the policy's own traffic. T1 sets up its tunnels again and T2\n"
          "lays them out again. Pinned forwards its program. Delivery can go down; delivery_delta\n"
          "reports the change. The call begins a new epoch.\n"
          "\n"
          "design_demand is the demand for which T1 and T2 size their tunnels, by default the offer. T1\n"
          "needs a finite one, and with float('inf') T2 makes its tunnels as large as possible. Other\n"
          "models refuse it. Raises ValueError as place does.")
      .def(
          "forward",
          [](const py::object& self, const py::object& offer, const py::object& black_holes, const py::object& outputs) {
            auto& p = policy_value(self);
            // Only the immutable operation check precedes offer conversion.
            detail::check_forward_operation(detail::PolicyAccess::engine(p));
            const auto v = request_units(offer);
            const auto bh = eligibility_or_none(black_holes, "black_holes");
            const auto o = outputs_of(outputs);
            detail::check_policy_arguments(detail::PolicyAccess::engine(p), detail::PolicyOperation::Forward, v, {}, bh.get());
            auto [obj, slot] = new_object<PlacementResult>();
            native_call([&] { *slot = p.forward(v, bh.get(), o); });
            return std::move(obj);
          },
          py::arg("offer"), py::kw_only(), py::arg("black_holes") = py::none(), py::arg("outputs") = py::none(),
          "Sends a whole new offer over the installed program and replaces the traffic of the demand.\n"
          "No routes are computed and no tunnels are set up. T1 keeps its holds, and T1 and T2 keep\n"
          "their plan. The call begins a new epoch.\n"
          "\n"
          "black_holes is an Eligibility whose excluded nodes and edges lose the traffic that reaches\n"
          "them during this call, as after a failure that nothing has reacted to. Raises ValueError if\n"
          "no program is installed, if a LOSSY offer is infinite, or for Pinned, which uses replace.")
      .def_property_readonly(

          "program",
          [](const py::object& self) { auto& p = policy_value(self); return optional_shared(native_call([&] { return p.program(); })); },
          "the installed ForwardingProgram, or None if no routes have been prepared yet or after\n"
          "remove()")
      .def_property_readonly("config", [](const py::object& self) { auto& p = policy_value(self); return typed_object(p.config()); },
                             "the configuration, with the defaults of source_allocation and weight_basis filled in");
#if NETGRAPH_CORE_PRIVATE_HOOKS
  py::class_<detail::Trace>(m, "_PlacementTrace")
      .def("as_dict", [](const detail::Trace& trace) { return trace_obj(trace); },
           "private: convert the completed native trace to Python values");
  flow_policy
      .def("_seed_requested", [](const py::object& self, std::uint64_t hi, std::uint64_t lo) {
            auto& p = policy_value(self);
        if (hi >= (std::uint64_t{1} << 63)) throw py::value_error("requested seed reaches 2^127");
        native_call([&] {
          auto& engine = detail::PolicyAccess::engine(p);
          const auto gate = detail::LedgerAccess::lock(engine.ledger);
          engine.epoch.requested = Counter128 {hi, lo};
        });
      }, py::arg("hi"), py::arg("lo"), "private: seed the exact requested counter")
      .def(
          "_place_traced",
          [](const py::object& self, const py::object& offer, const py::object& outputs) {
            auto& p = policy_value(self);
            const auto request = place_request(p, offer, outputs);
            auto [obj, slot] = new_object<PlacementResult>();
            auto [trace_obj, trace] = new_object<detail::Trace>();
            auto pair = py::reinterpret_steal<py::tuple>(checked(PyTuple_New(2)).release());
            PyTuple_SET_ITEM(pair.ptr(), 0, obj.release().ptr());
            PyTuple_SET_ITEM(pair.ptr(), 1, trace_obj.release().ptr());
            native_call([&] { *slot = detail::place_traced(p, request.offer, request.outputs, *trace); });
            return pair;
          },
          py::arg("offer"), py::arg("outputs") = py::none(),
          "private: place() with the transaction's trace (the call's intermediate values, keyed as\n"
          "the tests' model of the policy keys them)")
      .def("_state", &state_obj, "private: the epoch state (roster, requested, +inf, records)")
      .def(
          "_owner", [](const py::object& self) { auto& p = policy_value(self); return detail::PolicyAccess::engine(p).policy_id; },
          "private: the ledger-local owner id (FlowRecord.policy_id)");
#endif
}

} // namespace netgraph::core::bindings
