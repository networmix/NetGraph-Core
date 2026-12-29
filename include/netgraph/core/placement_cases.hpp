/* Independent placements of the same single-ended demands. */
#pragma once

#include <array>
#include <functional>
#include <optional>
#include <vector>

#include "netgraph/core/forwarding_replay.hpp"

namespace netgraph::core {

struct CaseOffer {
  std::size_t set, scope;
  Amount units;
};

struct PlacementCase {
  std::vector<NodeId> nodes, excused;
  std::vector<EdgeId> edges, marked;
  std::vector<std::pair<EdgeId, Amount>> capacities;
  std::size_t control{};
  bool keep{}, candidate{}, costs{};
  Amount group{};
};

struct CasePriority {
  std::vector<LspSet> sets;
  std::vector<CaseOffer> rows;  // Local indices, sharing ties in row order.
  // Either one set per LSP group, or one (source, destination) per ECMP row.
  std::vector<std::pair<NodeId, NodeId>> ecmp{};
  // Controlled, unrestricted centralized TE. One source and one sink per row.
  std::vector<std::pair<NodeId, NodeId>> controlled{};
  [[nodiscard]] std::pair<NodeId, NodeId> ends(const CaseOffer& row) const {
    if (!controlled.empty()) return controlled[row.set];
    if (!ecmp.empty()) return ecmp[row.set];
    const auto& s = sets[row.set];
    return {s.sources.front(), s.destinations.front()};
  }
};

// A controller reading in one AS. Beside each priority, the cumulative
// measured non-mesh loads of strictly older priorities in graph order.
struct LspPart {
  std::shared_ptr<const Graph> graph;
  std::vector<CasePriority> priorities;
  std::vector<std::vector<std::pair<EdgeId, Amount>>> older;
};
using LspPaths = std::vector<std::vector<std::vector<EdgeId>>>;
[[nodiscard]] std::vector<LspPaths> lay_lsp_parts(const std::vector<LspPart>& parts);

struct CaseResult {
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

struct CaseBatch {
  std::vector<CaseResult> cases;
  std::vector<std::vector<Amount>> columns;
};

[[nodiscard]] CaseBatch place_cases(const Graph& graph, const std::vector<CasePriority>& priorities,
                                       const std::vector<PlacementCase>& cases, std::span<const Amount> order, bool paths,
                                       std::int32_t workers, const std::function<void()>& checkpoint = {});

}  // namespace netgraph::core
