/* Independent placements of the same single-ended controller demands. */
#pragma once

#include <array>
#include <functional>
#include <optional>
#include <vector>

#include "netgraph/core/forwarding_replay.hpp"

namespace netgraph::core {

struct LspOffer {
  std::size_t set, scope;
  Amount units;
};

struct LspCase {
  std::vector<NodeId> nodes, excused;
  std::vector<EdgeId> edges, marked;
  std::vector<std::pair<EdgeId, Amount>> capacities;
  std::size_t control{};
  bool keep{}, candidate{}, costs{};
  Amount group{};
};

struct LspPriority {
  std::vector<LspSet> sets;
  std::vector<LspOffer> rows;  // local set indices, sharing ties in row order
};

// A controller reading in one AS. Beside each priority, the cumulative
// measured non-mesh loads of strictly older priorities in graph order.
struct LspPart {
  std::shared_ptr<const Graph> graph;
  std::vector<LspPriority> priorities;
  std::vector<std::vector<std::pair<EdgeId, Amount>>> older;
};
using LspPaths = std::vector<std::vector<std::vector<EdgeId>>>;
[[nodiscard]] std::vector<LspPaths> lay_lsp_parts(const std::vector<LspPart>& parts);

struct LspCaseResult {
  // For each reading: -1 unavailable, -2 equal to this study's control, else
  // the index of a full column. Scope totals are always computed independently.
  using Totals = std::array<Amount, 5>;           // offered, delivered, source loss, edge loss, excused
  std::array<Amount, 4> columns{-1, -1, -1, -1};  // delivered, source loss, edge loss, excused
  std::vector<Totals> totals;
  std::array<Amount, 4> fullest{-1, 0, 0, 0};  // edge, units, capacity, other ties
  bool kept{false};
  std::vector<std::array<Amount, 3>> loads;    // nonzero (scope, edge, units)
  std::vector<std::array<Amount, 3>> costs;    // (row, path cost, delivered units)
  std::vector<std::array<Amount, 3>> drops;    // (row, edge, units) for the first case
  std::vector<std::array<Amount, 5>> tunnels;  // priority, set, planned, start, length (-1 down)
  std::vector<EdgeId> paths;
  std::optional<ForwardingConvergenceError> failure;
  std::size_t failed_priority{};
};

struct LspBatch {
  std::vector<LspCaseResult> cases;
  std::vector<std::vector<Amount>> columns;
};

[[nodiscard]] LspBatch place_lsp_cases(const Graph& graph, const std::vector<LspPriority>& priorities,
                                       const std::vector<LspCase>& cases, std::span<const Amount> order, bool paths,
                                       std::int32_t workers, const std::function<void()>& checkpoint = {});

}  // namespace netgraph::core
