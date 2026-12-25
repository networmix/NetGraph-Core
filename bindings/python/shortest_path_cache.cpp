// ShortestPathCacheStats, ShortestPathCacheMiss and ShortestPathCache: the cache of static shortest-path DAGs.
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <memory>

#include "netgraph/core/shortest_path_cache.hpp"
#include "netgraph/core/graph.hpp"
#include "registration.hpp"
#include "native_call.hpp"
#include "values.hpp"

namespace py = pybind11;

namespace netgraph::core::bindings {

void register_shortest_path_cache(py::module_& m) {
  py::class_<ShortestPathCache::Stats>(m, "ShortestPathCacheStats",
                              "Counters of a ShortestPathCache. Each one is exact, but other threads can change the cache\n"
                              "between reading two of them.")
      .def_property_readonly("hits", int_reader(&ShortestPathCache::Stats::hits), "the number of lookups that found an entry; clear() does not reset it")
      .def_property_readonly("misses", int_reader(&ShortestPathCache::Stats::misses),
                    "the number of lookups that found no entry; clear() does not reset it")
      .def_property_readonly("entries", int_reader(&ShortestPathCache::Stats::entries), "the number of entries")
      .def_property_readonly("bytes", int_reader(&ShortestPathCache::Stats::bytes), "the size of the stored arrays")
      .def_property_readonly("live_values", int_reader(&ShortestPathCache::Stats::live_values), "the number of cached DAGs that are still in use anywhere, including those in the cache");

  py::register_exception<ShortestPathCacheMiss>(m, "ShortestPathCacheMiss", PyExc_Exception);
  m.attr("ShortestPathCacheMiss").attr("__doc__") =
      "A lookup in a frozen ShortestPathCache found no entry. This class is neither a ValueError\n"
      "nor a RuntimeError.";

  py::class_<ShortestPathCache, std::shared_ptr<ShortestPathCache>>(
      m, "ShortestPathCache",
      "Keeps the shortest-path DAGs of one graph for reuse by ShortestPaths policies and\n"
      "evaluators. The key of an entry is the set of nodes that the search started from (for\n"
      "routing, the destinations), its direction and the uid of the Eligibility. It does not depend\n"
      "on tie_break, multipath or parallel_edges, so demands with different choices share it.\n"
      "\n"
      "A new cache is building: a lookup that finds nothing searches and stores the result, and\n"
      "only one call at a time can use the cache, with a single worker. freeze() makes it\n"
      "read-only, so that many threads can share it, and a missing entry then raises\n"
      "ShortestPathCacheMiss. thaw() returns it to building. Both, and clear(), wait until active\n"
      "calls have finished.\n"
      "\n"
      "If a call fails, a building cache keeps the complete entries that were found before. They\n"
      "stay valid. A frozen cache counts a hit only for calls that succeed.")
      .def(py::init([](const std::shared_ptr<Graph>& graph) {
             if (!graph) throw py::type_error("graph must be a Graph");
             return std::make_shared<ShortestPathCache>(*graph);
           }),
           py::arg("graph"), "An empty cache for the graph, in building mode.")
      .def("graph_uid", &ShortestPathCache::graph_uid, "the uid() of the graph that the cache belongs to")
      .def("freeze", [](ShortestPathCache& cache) { native_call([&] { cache.freeze(); }); }, "Waits for active calls and makes the cache read-only.")
      .def("thaw", [](ShortestPathCache& cache) { native_call([&] { cache.thaw(); }); }, "Waits for active calls and returns the cache to building mode.")
      .def("clear", [](ShortestPathCache& cache) { native_call([&] { cache.clear(); }); }, "Empties a building cache. Raises ValueError if the cache is frozen.")
      .def("stats", &ShortestPathCache::stats, "the current ShortestPathCacheStats");
}

} // namespace netgraph::core::bindings
