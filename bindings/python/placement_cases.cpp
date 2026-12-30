// One conversion at each end of a batch. All the input arrays are copied before detaching.
#include "netgraph/core/placement_cases.hpp"

#include "integers.hpp"
#include "native_call.hpp"
#include "registration.hpp"

namespace netgraph::core::bindings {
namespace {

struct CaseColumns {
  py::array values, drops, index, fullest, kept, totals, loads, costs, tunnels, paths;
  py::dict failures;
};

std::vector<CasePriority> demands(const py::sequence& priorities) {
  std::vector<CasePriority> result;
  for (auto item : priorities) {
    auto [sets, values] = py::cast<std::pair<py::object, py::object>>(item);
    const auto rows = integer_sequence<Amount>(values, "rows");
    const bool controlled = py::isinstance<py::str>(sets) && sets.cast<std::string>() == "controlled";
    if (sets.is_none() || controlled) {
      if (controlled && (rows.empty() || rows.size() % 4))
        throw py::value_error("expected source, destination, scope and units per controlled TE row");
      if (rows.size() % 4) throw py::value_error("expected source, destination, scope and units per ECMP row");
      auto& p = result.emplace_back();
      auto& pairs = controlled ? p.controlled : p.ecmp;
      for (std::size_t j = 0; j < rows.size(); j += 4) {
        if (!std::in_range<NodeId>(rows[j]) || !std::in_range<NodeId>(rows[j + 1]) || rows[j + 2] < 0)
          throw py::value_error(controlled ? "invalid controlled TE node or scope" : "invalid ECMP node or scope");
        p.rows.push_back({pairs.size(), static_cast<std::size_t>(rows[j + 2]), rows[j + 3]});
        pairs.emplace_back(static_cast<NodeId>(rows[j]), static_cast<NodeId>(rows[j + 1]));
      }
      continue;
    }
    if (rows.size() % 3) throw py::value_error("expected triples of set, scope and units");
    CasePriority p{sets.cast<std::vector<LspSet>>(), {}};
    for (std::size_t j = 0; j < rows.size(); j += 3) {
      if (rows[j] < 0 || rows[j + 1] < 0) throw py::value_error("negative set or scope");
      p.rows.push_back({static_cast<std::size_t>(rows[j]), static_cast<std::size_t>(rows[j + 1]), rows[j + 2]});
    }
    result.push_back(std::move(p));
  }
  return result;
}

std::vector<Amount> selection_flags(const py::handle& values) {
  constexpr auto name = "load selection";
  if (py::isinstance<py::array>(values)) {
    const auto array = py::reinterpret_borrow<py::array>(values);
    if (array.dtype().kind() != 'b') return integer_sequence<Amount>(values, name);
    reject_missing(array, name);
  }
  std::vector<Amount> mask;
  mask.reserve(sequence_length(values, name));
  for (auto v : py::reinterpret_borrow<py::sequence>(values)) {
    if (is_bool(v))
      mask.push_back(py::cast<StrictBool>(v) ? 1 : 0);
    else
      mask.push_back(integer_value(v, 0, 1, name));
  }
  return mask;
}

std::vector<PlacementCase> failures(const py::tuple& input, const py::object& selection) {
  if (input.size() != 6) throw py::value_error("expected controls, nodes, edges, marks, excused nodes and capacities");
  const auto control = integer_sequence<Amount>(input[0], "controls");
  std::vector<PlacementCase> result(control.size());
  for (std::size_t j = 0; j < result.size(); ++j) {
    if (control[j] < 0) throw py::value_error("case " + std::to_string(j) + ": negative control");
    result[j].control = static_cast<std::size_t>(control[j]);
  }
  for (int k = 1; k < 6; ++k) {
    const auto data = integer_sequence<Amount>(input[k], "case changes");
    const std::size_t width = k == 5 ? 3 : 2;
    if (data.size() % width) throw py::value_error("incomplete case change");
    for (std::size_t j = 0; j < data.size(); j += width) {
      if (data[j] < 0 || std::cmp_greater_equal(data[j], result.size())) throw py::value_error("invalid case index " + std::to_string(data[j]));
      if (data[j + 1] < 0 || data[j + 1] > std::numeric_limits<EdgeId>::max())
        throw py::value_error("case " + std::to_string(data[j]) + ": invalid node or edge");
      const auto index = static_cast<EdgeId>(data[j + 1]);
      auto& c = result[data[j]];
      if (k == 1) c.nodes.push_back(index);
      if (k == 2) c.edges.push_back(index);
      if (k == 3) c.marked.push_back(index);
      if (k == 4) c.excused.push_back(index);
      if (k == 5) c.capacities.emplace_back(index, data[j + 2]);
    }
  }
  if (!selection.is_none()) {
    const auto selectors = selection.cast<py::tuple>();
    if (selectors.size() != 3) throw py::value_error("expected required, groups and candidates");
    for (int k = 0; k < 3; ++k) {
      const auto flags = k == 1 ? integer_sequence<Amount>(selectors[k], "load selection") : selection_flags(selectors[k]);
      if (flags.size() != result.size()) throw py::value_error("expected one selection per case");
      for (std::size_t j = 0; j < flags.size(); ++j) {
        if (flags[j] < 0 || (k != 1 && flags[j] > 1)) throw py::value_error("case " + std::to_string(j) + ": invalid load selection");
        if (k == 0) result[j].keep = flags[j] != 0;
        if (k == 1) result[j].group = flags[j];
        if (k == 2) result[j].candidate = flags[j] != 0;
      }
    }
  }
  return result;
}

CaseColumns columns(const CaseBatch& batch, std::size_t width) {
  const auto n = batch.cases.size();
  CaseColumns answer;
  const auto matrix = [](py::array& field, std::size_t height, std::size_t size) {
    py::array_t<Amount> data({height, size});
    auto* out = data.mutable_data();
    data.attr("setflags")(false);
    field = std::move(data);
    return out;
  };
  auto values = matrix(answer.values, batch.columns.size(), width);
  for (const auto& col : batch.columns) values = std::copy(col.begin(), col.end(), values);
  auto drops = matrix(answer.drops, n ? batch.cases.front().drops.size() : 0, 3);
  if (n)
    for (const auto& row : batch.cases.front().drops) drops = std::copy(row.begin(), row.end(), drops);
  auto index = matrix(answer.index, n, 4);
  auto fullest = matrix(answer.fullest, n, 4);
  auto kept = matrix(answer.kept, n, 1);
  std::size_t nt = 0, nl = 0, ns = 0, ne = 0, nc = 0;
  for (const auto& c : batch.cases) {
    nc += c.costs.size();
    nt += c.totals.size();
    nl += c.loads.size();
    ns += c.tunnels.size();
    ne += c.paths.size();
  }
  auto costs = matrix(answer.costs, nc, 4);
  auto totals = matrix(answer.totals, nt, 7);
  auto loads = matrix(answer.loads, nl, 4);
  auto tunnels = matrix(answer.tunnels, ns, 6);
  auto paths = matrix(answer.paths, ne, 1);
  py::dict errors;
  Amount offset = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto& c = batch.cases[i];
    index = std::copy(c.columns.begin(), c.columns.end(), index);
    fullest = std::copy(c.fullest.begin(), c.fullest.end(), fullest);
    *kept++ = c.kept;
    for (std::size_t k = 0; k < c.totals.size(); ++k) {
      *totals++ = static_cast<Amount>(i);
      *totals++ = k + 1 == c.totals.size() ? -1 : static_cast<Amount>(k);
      totals = std::copy(c.totals[k].begin(), c.totals[k].end(), totals);
    }
    for (const auto& row : c.costs) {
      *costs++ = static_cast<Amount>(i);
      costs = std::copy(row.begin(), row.end(), costs);
    }
    for (const auto& row : c.loads) {
      *loads++ = static_cast<Amount>(i);
      loads = std::copy(row.begin(), row.end(), loads);
    }
    for (auto row : c.tunnels) {
      row[3] += offset;
      *tunnels++ = static_cast<Amount>(i);
      tunnels = std::copy(row.begin(), row.end(), tunnels);
    }
    paths = std::copy(c.paths.begin(), c.paths.end(), paths);
    offset += static_cast<Amount>(c.paths.size());
    if (c.failure) {
      const auto& f = *c.failure;
      errors[py::int_(i)] =
          py::make_tuple(c.failed_priority, f.what(), f.edges,
                         f.reason == ForwardingConvergenceReason::PeriodTwo ? "period-2" : "round-limit");
    }
  }
  answer.failures = std::move(errors);
  return answer;
}

}  // namespace

void register_placement_cases(py::module_& m) {
  py::class_<CaseColumns>(m, "CaseColumns", "Results of place_cases. Each row of index locates the four readings of one case in values.\n"
      "A value of -2 reuses the control's reading and -1 means unavailable. totals gives amounts\n"
      "by scope and overall. failures records cases where forwarding did not converge.")
      .def_readonly("values", &CaseColumns::values)
      .def_readonly("drops", &CaseColumns::drops)
      .def_readonly("index", &CaseColumns::index)
      .def_readonly("fullest", &CaseColumns::fullest)
      .def_readonly("kept", &CaseColumns::kept)
      .def_readonly("totals", &CaseColumns::totals)
      .def_readonly("loads", &CaseColumns::loads)
      .def_readonly("costs", &CaseColumns::costs)
      .def_readonly("tunnels", &CaseColumns::tunnels)
      .def_readonly("paths", &CaseColumns::paths)
      .def_readonly("failures", &CaseColumns::failures);
  m.def(
      "lay_lsp_parts",
      [](const py::sequence& parts) {
        std::vector<LspPart> tasks;
        for (auto raw : parts) {
          auto [graph, groups] = py::cast<std::pair<std::shared_ptr<Graph>, py::sequence>>(raw);
          auto& task = tasks.emplace_back();
          task.graph = std::move(graph);
          for (auto group : groups) {
            auto [sets, offers, loads] = py::cast<std::tuple<std::vector<LspSet>, py::object, py::object>>(group);
            const auto values = integer_sequence<Amount>(offers, "offers");
            if (values.size() != sets.size()) throw py::value_error("expected one offer per set");
            auto& priority = task.priorities.emplace_back();
            priority.sets = std::move(sets);
            for (std::size_t i = 0; i < values.size(); ++i) priority.rows.push_back({i, 0, values[i]});
            const auto older = integer_sequence<Amount>(loads, "older loads");
            if (older.size() % 2) throw py::value_error("expected pairs of edge and load");
            auto& entries = task.older.emplace_back();
            for (std::size_t i = 0; i < older.size(); i += 2) {
              if (older[i] < 0 || older[i] > std::numeric_limits<EdgeId>::max()) throw py::value_error("invalid edge");
              entries.emplace_back(static_cast<EdgeId>(older[i]), older[i + 1]);
            }
          }
        }
        return native_call([&] { return lay_lsp_parts(tasks); });
      },
      py::arg("parts"),
      "Plans tunnels for independent controllers. Each part supplies a graph and priorities.\n"
      "Each priority gives sets, offers and flat (edge, units) pairs for the cumulative load\n"
      "outside the meshes from higher priorities. Returns working paths by part and by set\n"
      "in concatenated priority order.");
  m.def(
      "place_cases",
      [](const std::shared_ptr<Graph>& graph, const py::sequence& priorities, const py::tuple& cases,
         const py::object& order, const py::object& loads, StrictBool paths, StrictBool costs,
         const py::object& workers) {
        const auto count =
            static_cast<std::int32_t>(integer_value(workers, 1, std::numeric_limits<std::int32_t>::max(), "workers"));
        auto p = demands(priorities);
        auto c = failures(cases, loads);
        for (auto& job : c) job.costs = costs;
        auto rank = integer_sequence<Amount>(order, "order");
        std::size_t width = 0;
        for (const auto& group : p) width += group.rows.size();
        struct Interrupted {};
        const auto checkpoint = [state = PyThreadState_Get()] {
          if (Detached::interrupted(state)) throw Interrupted{};
        };
        try {
          auto result = native_call([&] { return place_cases(*graph, p, c, rank, paths, count, checkpoint); });
          return columns(result, width);
        } catch (const Interrupted&) {
          throw py::error_already_set();
        }
      },
      py::arg("graph").none(false), py::arg("priorities"), py::arg("cases"), py::kw_only(), py::arg("order"),
      py::arg("loads") = py::none(), py::arg("paths") = false,
      py::arg("costs") = false, py::arg("workers") = 1,
      "Places priorities under many failures. Each demand has one source and one destination.\n"
      "Give (sets, flat set/scope/units triples) for controller LSPs or (None, flat groups of\n"
      "source/destination/scope/units) for ECMP. Both send the full offers. For lossless\n"
      "centralized TE, use 'controlled' in place of None at every priority.\n"
      "\n"
      "cases holds controls, flat (case, index) pairs for failed nodes, failed edges, last-resort\n"
      "edges and excused nodes, then flat (case, edge, remaining capacity) triples. order ranks\n"
      "edges to break ties for the highest utilization. See docs/semantics.md for the CaseColumns\n"
      "result and how to select loads, paths and costs.");
}
}  // namespace netgraph::core::bindings
