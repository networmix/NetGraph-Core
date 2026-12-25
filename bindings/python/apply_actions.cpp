// Several demands at once: BatchMode, the actions Place, Replace and Forward, and apply_actions.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/flow_ledger.hpp"
#include "netgraph/core/flow_policy.hpp"
#include "integers.hpp"
#include "publication.hpp"
#include "native_call.hpp"
#include "policy_value.hpp"
#include "netgraph/core/detail/policy_engine.hpp"
#include "values.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

// The Python actions keep their arguments as given (the objects themselves, so an action keeps its
// policy and black holes alive); the call converts them.
struct PyPlace {
  py::object policy;
  py::object offer;
};
struct PyReplace {
  py::object policy;
  py::object offer;
  py::object design_demand;
};
struct PyForward {
  py::object policy;
  py::object offer;
  py::object black_holes;
};

std::string type_name(const py::handle& obj) { return std::string(py::str(py::type::of(obj).attr("__name__"))); }

py::object policy_arg(const py::object& policy) {
  const auto* type = py::detail::get_type_info(typeid(FlowPolicy), true);
  if (PyObject_TypeCheck(policy.ptr(), type->type) == 0) throw py::type_error("policy must be a FlowPolicy (got " + type_name(policy) + ")");
  (void)policy_value(policy);
  return policy;
}

// An offer: an int (an __index__ object is kept as its int) or a float, None refused.
py::object offer_arg(const py::object& offer) {
  if (offer.is_none()) throw py::type_error("offer must be an int or a float (got NoneType)");
  return units_as_given(offer, "offer");
}

py::object black_holes_arg(const py::object& black_holes) {
  (void)eligibility_or_none(black_holes, "black_holes");
  return black_holes;
}

// The offer of a converted action: +inf nullopt; any value outside the domain -1, so the call's
// own check raises the offer text in its place.
std::optional<Amount> offer_at_use(const py::object& offer) { return *units_at_use(offer); }

FlowPolicy& policy_at_use(const py::object& policy) { return policy_value(policy); }

// The native action of entry i, or the type error of an entry that is not an action.
Action action_of(const py::handle& item, std::size_t i) {
  if (py::isinstance<PyPlace>(item)) {
    const auto& a = item.cast<const PyPlace&>();
    return Place {policy_at_use(a.policy), offer_at_use(a.offer)};
  }
  if (py::isinstance<PyReplace>(item)) {
    const auto& a = item.cast<const PyReplace&>();
    return Replace {policy_at_use(a.policy), offer_at_use(a.offer), units_at_use(a.design_demand)};
  }
  if (py::isinstance<PyForward>(item)) {
    const auto& a = item.cast<const PyForward&>();
    const Eligibility* black_holes = a.black_holes.is_none() ? nullptr : a.black_holes.cast<const Eligibility*>();
    return Forward {policy_at_use(a.policy), offer_at_use(a.offer), black_holes};
  }
  throw py::type_error("actions[" + std::to_string(i) + "] must be a Place, Replace or Forward (got " + type_name(item) + ")");
}

} // namespace

void register_apply_actions(py::module_& m) {
  py::enum_<BatchMode>(m, "BatchMode",
                       "How apply_actions runs its list. ORDERED runs the actions one after another, each on the\n"
                       "state that the earlier ones left, so the first actions are served first. SIMULTANEOUS\n"
                       "forwards all of them at the same time, and demands that meet on a full edge share it.")
      .value("ORDERED", BatchMode::Ordered)
      .value("SIMULTANEOUS", BatchMode::Simultaneous);

  py::class_<PyPlace>(m, "Place",
                      "FlowPolicy.place(offer) as an action for apply_actions, in ORDERED mode only. The value is\n"
                      "immutable and keeps the policy alive. The offer is checked by apply_actions.")
      .def(py::init([](const py::object& policy, const py::object& offer) {
             return PyPlace {policy_arg(policy), offer_arg(offer)};
           }),
           py::arg("policy"), py::arg("offer"))
      .def_readonly("policy", &PyPlace::policy, "the FlowPolicy")
      .def_readonly("offer", &PyPlace::offer, "the offer as given");

  py::class_<PyReplace>(m, "Replace",
                        "FlowPolicy.replace(offer, design_demand=...) as an action for apply_actions. SIMULTANEOUS\n"
                        "mode accepts it for Pinned and for ShortestPaths with EQUAL or WEIGHTED allocation. The\n"
                        "value is immutable and keeps the policy alive. The offer and the design are checked by\n"
                        "apply_actions.")
      .def(py::init([](const py::object& policy, const py::object& offer, const py::object& design_demand) {
             return PyReplace {policy_arg(policy), offer_arg(offer), units_as_given(design_demand, "design_demand")};
           }),
           py::arg("policy"), py::arg("offer"), py::kw_only(), py::arg("design_demand") = py::none())
      .def_readonly("policy", &PyReplace::policy, "the FlowPolicy")
      .def_readonly("offer", &PyReplace::offer, "the offer as given")
      .def_readonly("design_demand", &PyReplace::design_demand, "the design demand as given, or None");

  py::class_<PyForward>(m, "Forward",
                        "FlowPolicy.forward(offer, black_holes=...) as an action for apply_actions. The value is\n"
                        "immutable and keeps the policy and the black holes alive. The offer is checked by\n"
                        "apply_actions.")
      .def(py::init([](const py::object& policy, const py::object& offer, const py::object& black_holes) {
             return PyForward {policy_arg(policy), offer_arg(offer), black_holes_arg(black_holes)};
           }),
           py::arg("policy"), py::arg("offer"), py::kw_only(), py::arg("black_holes") = py::none())
      .def_readonly("policy", &PyForward::policy, "the FlowPolicy")
      .def_readonly("offer", &PyForward::offer, "the offer as given")
      .def_readonly("black_holes", &PyForward::black_holes, "the Eligibility whose excluded nodes and edges lose the traffic that reaches them, or None");

  m.def(
      "apply_actions",
      [](const py::object& ledger, const py::object& actions, const py::object& mode, const py::object& outputs) {
        // The arguments' types in argument order, every entry included, before any native check.
        if (!py::isinstance<FlowLedger>(ledger)) throw py::type_error("ledger must be a FlowLedger");
        if (is_invalid_sequence(actions)) {
          throw py::type_error("actions must be a sequence of Place, Replace or Forward (got " + type_name(actions) + ")");
        }
        const auto items = py::reinterpret_borrow<py::sequence>(actions);
        const Py_ssize_t count = PySequence_Size(items.ptr());
        if (count < 0) throw py::error_already_set();
        const auto n = static_cast<std::size_t>(count);
        // The entries are held for the call: the actions borrow their policies and black holes.
        std::vector<py::object> held;
        held.reserve(n);
        std::vector<Action> native;
        native.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
          PyObject* raw = PySequence_GetItem(items.ptr(), static_cast<Py_ssize_t>(i));
          if (raw == nullptr) throw py::error_already_set();
          held.push_back(py::reinterpret_steal<py::object>(raw));
          native.push_back(action_of(held.back(), i));
        }
        if (!py::isinstance<BatchMode>(mode)) throw py::type_error("mode must be a BatchMode (got " + type_name(mode) + ")");
        const auto batch_mode = mode.cast<BatchMode>();
        const auto o = outputs_of(outputs);
        auto& target = ledger.cast<FlowLedger&>();
        detail::check_list_arguments(target, native, batch_mode, o);
        // The list and every result holder exist before the native transaction.
        auto out = py::reinterpret_steal<py::typing::List<PlacementResult>>(checked(PyList_New(count)).release());
        std::vector<PlacementResult*> slots(n);
        for (std::size_t i = 0; i < n; ++i) {
          auto [obj, slot] = new_object<PlacementResult>();
          slots[i] = slot;
          PyList_SET_ITEM(out.ptr(), static_cast<Py_ssize_t>(i), obj.release().ptr());
        }
        native_call([&] {
          auto results = apply_actions(target, native, batch_mode, o);
          for (std::size_t i = 0; i < results.size(); ++i) *slots[i] = std::move(results[i]);
        });
        return out;
      },
      py::arg("ledger"), py::arg("actions"), py::kw_only(), py::arg_v("mode", BatchMode::Ordered, "BatchMode.ORDERED"),
      py::arg("outputs") = py::none(),
      "Runs Place, Replace and Forward actions of several policies of one ledger as one operation\n"
      "and returns a PlacementResult for each, in the order of the list. If the call raises an\n"
      "exception, the ledger and all the policies are as before. Refused offers, losses and tunnels\n"
      "that stay down are ordinary results.\n"
      "\n"
      "ORDERED runs the actions one after another, each on the state that the earlier ones left.\n"
      "The first actions are served first, and a hold of a later policy does not protect its\n"
      "traffic.\n"
      "\n"
      "SIMULTANEOUS releases the old traffic of all the policies in the list and forwards the new\n"
      "offers at the same time. Demands that meet on a full edge divide it by highest averages over\n"
      "what they bring; ties go to the policy that was created first. The order of the list affects\n"
      "only the order of the results. The mode accepts Replace for Pinned and for ShortestPaths\n"
      "with EQUAL or WEIGHTED allocation, and Forward for every model except Pinned if a program is\n"
      "installed. All policies must be LOSSY and all offers finite.\n"
      "\n"
      "outputs applies to every result. With ORDERED, residual and saturated_boundary_edges\n"
      "describe the state after each action, and with SIMULTANEOUS the state after the whole list.\n"
      "\n"
      "Each policy can appear once and must belong to the ledger. The whole list is checked before\n"
      "anything is computed. Raises TypeError for wrong types and ValueError for everything else\n"
      "that is refused.");
}

} // namespace netgraph::core::bindings
