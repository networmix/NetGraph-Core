// evaluate_demand, evaluate_pairs and evaluate_edge_failures with their options and results. Each
// evaluator places on a new, empty ledger; a frozen ShortestPathCache counts its hits only when the whole Python
// call succeeds (detail::frozen_call).
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

#include "netgraph/core/shortest_path_cache.hpp"
#include "netgraph/core/detail/evaluator_checks.hpp"
#include "netgraph/core/eligibility.hpp"
#include "netgraph/core/evaluators.hpp"
#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/graph.hpp"
#include "integers.hpp"
#include "publication.hpp"
#include "native_call.hpp"
#include "values.hpp"
#include "registration.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

namespace {

// The Python form of EvaluationOptions: the Eligibility and the cache are held by reference count
// for the call (the C++ structs borrow raw pointers); design_demand and offer as given.
struct PyEvaluationOptions {
  FlowPolicyConfig config;
  std::shared_ptr<Eligibility> eligibility;
  std::shared_ptr<ShortestPathCache> cache;
  OutputOptions outputs;
  py::object design_demand;
  py::object offer;
  [[nodiscard]] EvaluationOptions native() const {
    return EvaluationOptions {config, eligibility.get(), cache.get(), outputs, units_at_use(design_demand), units_at_use(offer)};
  }
};

// workers: an explicit integer is passed through (validated by the evaluator); None takes the
// environment default, and 1 whenever a cache is supplied (a building
// cache has one writer; a frozen one is shared only when the caller asks for workers).
std::int32_t workers_of(const py::object& workers, bool edge_failures, bool cache_given) {
  if (!workers.is_none()) {
    return static_cast<std::int32_t>(integer_value(workers, std::numeric_limits<std::int32_t>::min(),
                                                   std::numeric_limits<std::int32_t>::max(), "workers"));
  }
  if (cache_given) return 1;
  const char* name = edge_failures ? "NGRAPH_CORE_SENSITIVITY_THREADS" : "NGRAPH_CORE_BATCH_THREADS";
  return detail::parse_worker_count(name, std::getenv(name));
}

} // namespace

void register_evaluators(py::module_& m) {
  py::class_<PyEvaluationOptions>(m, "EvaluationOptions",
                             "The options of evaluate_demand, evaluate_pairs and evaluate_edge_failures.\n"
                             "\n"
                             "offer is a finite number of units. Without it, LOSSLESS asks for as much as the routing can\n"
                             "deliver, and LOSSY ShortestPaths lets each source fill its first links. T1, T2 and Pinned\n"
                             "need an offer under LOSSY, except that T2 uses a finite design_demand in its place.\n"
                             "\n"
                             "design_demand is the demand for which T1 and T2 size their tunnels. T1 always needs a finite\n"
                             "one. For T2 it is by default the offer, or unlimited without one. Other models refuse it.\n"
                             "\n"
                             "Both values are kept as given and checked by the evaluator.")
      .def(py::init([](const FlowPolicyConfig& config, const std::shared_ptr<Eligibility>& elig,
                       const std::shared_ptr<ShortestPathCache>& cache, const py::object& outputs, const py::object& design_demand,
                       const py::object& offer) {
             auto d = units_as_given(design_demand, "design_demand");
             auto o = units_as_given(offer, "offer");
             return PyEvaluationOptions {config, elig, cache, outputs_of(outputs), std::move(d), std::move(o)};
           }),
           py::arg("config"), py::kw_only(), py::arg("eligibility") = nullptr, py::arg("cache") = nullptr,
           py::arg("outputs") = py::none(), py::arg("design_demand") = py::none(), py::arg("offer") = py::none())
      .def_property_readonly("config", field_object(&PyEvaluationOptions::config),
                    "the FlowPolicyConfig that is evaluated")
      .def_property_readonly("eligibility", shared_field(&PyEvaluationOptions::eligibility), "the Eligibility, or None if everything is allowed")
      .def_property_readonly("cache", shared_field(&PyEvaluationOptions::cache), "the ShortestPathCache to use, or None; only ShortestPaths accepts one")
      .def_property_readonly("outputs", field_object(&PyEvaluationOptions::outputs),
                    "the optional outputs of each result; in a failure study, of the baseline")
      .def_readonly("design_demand", &PyEvaluationOptions::design_demand,
                    "the design demand as given, or None")
      .def_readonly("offer", &PyEvaluationOptions::offer, "the offer as given, or None");

  py::class_<SensitivityEntry>(m, "SensitivityEntry",
                                "The effect of removing one edge. delivery_reduction is the delivery of the baseline minus\n"
                                "the delivery without the edge. It is negative if the network delivers more without it.")
      .def_property_readonly("edge", int_reader(&SensitivityEntry::edge))
      .def_property_readonly("delivery_reduction", int_reader(&SensitivityEntry::delivery_reduction));

  py::class_<SensitivityResult>(m, "SensitivityResult",
                                "The result of evaluate_edge_failures: the baseline as a PlacementResult, and the entries in\n"
                                "ascending EdgeId. An edge without an entry has reduction 0.")
      .def_property_readonly("baseline", field_object(&SensitivityResult::baseline))
      .def_property_readonly("entries", list_field(&SensitivityResult::entries));

  m.def(
      "evaluate_demand",
      [](const std::shared_ptr<Graph>& graph, const py::object& sources, const py::object& destinations,
         const py::object& opts) {
        if (!graph) throw py::type_error("graph must be a Graph");
        const auto o = options_of<PyEvaluationOptions>(opts, "EvaluationOptions");
        const auto s = node_ids(sources, graph->num_nodes(), "sources");
        const auto d = node_ids(destinations, graph->num_nodes(), "destinations");
        const EvaluationOptions c = o.native();
        const auto roster = detail::check_demand_arguments(*graph, s, d, c, detached_argument_work);
        auto [obj, slot] = new_object<PlacementResult>();
        native_call([&] {
          return detail::frozen_call(c.cache, [&](detail::FrozenCacheHitTally& tally) {
            *slot = detail::evaluate_demand_in_call(*graph, s, d, c, tally, roster ? &*roster : nullptr);
            return true;
          });
        });
        return std::move(obj);
      },
      py::arg("graph"), py::arg("sources"), py::arg("destinations"), py::arg("options"),
      "Places one demand on an otherwise empty network and returns its PlacementResult.\n"
      "EvaluationOptions describes the offer.\n"
      "\n"
      "For the maximum flow between two sets of nodes, use\n"
      "CentralizedTE(source_allocation=OPTIMIZED) without an offer. With EQUAL or WEIGHTED sources\n"
      "the same controller finds the largest total of which every source can send its share.\n"
      "\n"
      "Raises ValueError for options that do not go together and ShortestPathCacheMiss if a frozen\n"
      "cache has no entry for the search.");

  m.def(
      "evaluate_pairs",
      [](const std::shared_ptr<Graph>& graph, const py::object& pairs, const py::object& opts,
         const py::object& per_pair_eligibility, const py::object& workers) {
        if (!graph) throw py::type_error("graph must be a Graph");
        // The arguments first, then each pair completely and in pair order (the same two parts
        // as the C++ validation), so the lowest failing pair index is reported.
        const auto o = options_of<PyEvaluationOptions>(opts, "EvaluationOptions");
        const auto w = workers_of(workers, false, static_cast<bool>(o.cache));
        const EvaluationOptions c = o.native();
        detail::check_batch_arguments(*graph, c, w);
        if (is_invalid_sequence(pairs)) throw py::type_error("pairs must be a sequence of (sources, destinations)");
        const auto items = py::reinterpret_borrow<py::sequence>(pairs);
        const auto num_pairs = py::len(items);
        std::optional<py::sequence> eligs;
        if (!per_pair_eligibility.is_none()) {
          // An explicit sequence has one entry per pair (None entries allowed), also when empty.
          if (is_invalid_sequence(per_pair_eligibility)) throw py::type_error("per_pair_eligibility must be a sequence of Eligibility or None");
          eligs = py::reinterpret_borrow<py::sequence>(per_pair_eligibility);
          if (py::len(*eligs) != num_pairs) {
            throw py::value_error("per_pair_eligibility has " + std::to_string(py::len(*eligs)) + " entries for " +
                                  std::to_string(num_pairs) + " pairs");
          }
        }
        std::vector<std::pair<std::vector<NodeId>, std::vector<NodeId>>> ps;
        std::vector<std::shared_ptr<Eligibility>> keep;
        std::vector<const Eligibility*> per;
        std::exception_ptr pending;
        const auto n = graph->num_nodes();
        for (std::size_t i = 0; i < num_pairs; ++i) {
          try {
            const py::object item = items[i];
            // Not a sequence is a wrong type, a sequence of another length a wrong value: one text.
            if (is_invalid_sequence(item)) throw py::type_error("each pair must be (sources, destinations)");
            if (py::len(item) != 2) throw py::value_error("each pair must be (sources, destinations)");
            auto t = py::reinterpret_borrow<py::sequence>(item);
            auto src = node_ids(t[0], n, "sources");
            auto dst = node_ids(t[1], n, "destinations");
            const Eligibility* e = nullptr;
            if (eligs) {
              const py::object entry = (*eligs)[i];
              if (!entry.is_none()) {
                if (!py::isinstance<Eligibility>(entry)) throw py::type_error("per_pair_eligibility entries must be Eligibility or None");
                keep.push_back(entry.cast<std::shared_ptr<Eligibility>>());
                e = keep.back().get();
              }
              per.push_back(e);
            }
            detail::check_batch_pair(*graph, c.config, src, dst, e, i);
            ps.emplace_back(std::move(src), std::move(dst));
          } catch (...) {
            pending = std::current_exception();
            break;
          }
        }
        const auto rosters = detail::prepare_batch_rosters(*graph, ps, c, per, w, detached_argument_work);
        if (pending) std::rethrow_exception(pending);
        auto out = py::reinterpret_steal<py::list>(checked(PyList_New(static_cast<Py_ssize_t>(num_pairs))).release());
        std::vector<PlacementResult*> slots(num_pairs);
        for (std::size_t i = 0; i < num_pairs; ++i) {
          auto [obj, slot] = new_object<PlacementResult>();
          slots[i] = slot;
          PyList_SET_ITEM(out.ptr(), static_cast<Py_ssize_t>(i), obj.release().ptr());
        }
        native_call([&] {
          return detail::frozen_call(c.cache, [&](detail::FrozenCacheHitTally& tally) {
            auto rs = detail::evaluate_pairs_in_call(*graph, ps, c, per, w, tally, rosters);
            for (std::size_t i = 0; i < rs.size(); ++i) *slots[i] = std::move(rs[i]);
            return true;
          });
        });
        return out;
      },
      py::arg("graph"), py::arg("pairs"), py::arg("options"), py::arg("per_pair_eligibility") = py::none(),
      py::arg("workers") = py::none(),
      "Evaluates each (sources, destinations) pair on its own otherwise empty network and returns\n"
      "the results in the order of the pairs. Pinned is refused, because a program has fixed\n"
      "endpoints.\n"
      "\n"
      "per_pair_eligibility has one Eligibility or None per pair and is combined with\n"
      "options.eligibility. The combination can be a new value, which a frozen cache does not\n"
      "contain. With a frozen cache, combine the masks before you fill it and pass them here alone.\n"
      "\n"
      "workers is the number of threads. If it is None, the default is 1 with a supplied cache and\n"
      "otherwise the environment variable NGRAPH_CORE_BATCH_THREADS, an integer from 1 to 4096, or\n"
      "1. A building cache allows only one worker. If any pair fails, the call raises the error of\n"
      "the first one that failed and returns no partial result.");

  m.def(
      "evaluate_edge_failures",
      [](const std::shared_ptr<Graph>& graph, const py::object& sources, const py::object& destinations,
         const py::object& opts, const py::object& workers) {
        if (!graph) throw py::type_error("graph must be a Graph");
        const auto o = options_of<PyEvaluationOptions>(opts, "EvaluationOptions");
        const auto s = node_ids(sources, graph->num_nodes(), "sources");
        const auto d = node_ids(destinations, graph->num_nodes(), "destinations");
        const auto w = workers_of(workers, true, static_cast<bool>(o.cache));
        const EvaluationOptions c = o.native();
        const auto roster = detail::check_edge_failure_arguments(*graph, s, d, c, w, detached_argument_work);
        auto [obj, slot] = new_object<SensitivityResult>();
        native_call([&] {
          return detail::frozen_call(c.cache, [&](detail::FrozenCacheHitTally& tally) {
            *slot = detail::evaluate_edge_failures_in_call(*graph, s, d, c, w, tally, roster ? &*roster : nullptr);
            return true;
          });
        });
        return std::move(obj);
      },
      py::arg("graph"), py::arg("sources"), py::arg("destinations"), py::arg("options"), py::arg("workers") = py::none(),
      "Evaluates one demand on an otherwise empty network, and again without each edge that could\n"
      "matter. delivery_reduction is the baseline's delivery minus the delivery without the edge,\n"
      "at the same offer and design. It is not the load of the edge, because traffic can move, and\n"
      "it can be negative.\n"
      "\n"
      "For CentralizedTE with OPTIMIZED sources, without a support and a tunnel count, only edges\n"
      "that carry flow in the baseline have an entry; removing any other changes nothing. For all\n"
      "other configurations every allowed edge has one, including edges of capacity 0. Pinned\n"
      "replays its program without the edge, and all other models compute routes again.\n"
      "\n"
      "workers is the number of threads. If it is None, the default is 1 with a supplied cache and\n"
      "otherwise the environment variable NGRAPH_CORE_SENSITIVITY_THREADS, or 1. A frozen cache\n"
      "raises ShortestPathCacheMiss when routes have to be computed without an edge. If any\n"
      "evaluation fails, the call raises the error of the lowest EdgeId that failed and returns no\n"
      "partial result.");
}

} // namespace netgraph::core::bindings
