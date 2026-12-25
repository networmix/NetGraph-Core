/* Evaluators, which place demands on an otherwise empty network: evaluate_demand for one demand,
   evaluate_pairs for many independent ones, and evaluate_edge_failures for one demand without each
   edge in turn. */
#pragma once

#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "netgraph/core/shortest_path_cache.hpp"
#include "netgraph/core/flow_policy.hpp"
#include "netgraph/core/graph.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

// The options of all the evaluators. offer is a finite number of units; without it, Lossless asks
// for as much as the routing can deliver. design_demand is the demand for which T1 and T2 size
// their tunnels; other models refuse it. An empty inner value means infinity, which is refused as
// an offer. The optional outputs apply to every result, and in evaluate_edge_failures to the
// baseline. The Eligibility and the cache must outlive the call.
//
// Under Lossless, every model accepts a missing offer. Under Lossy, T1 and Pinned need one, T2
// uses its design if that is finite, and ShortestPaths lets each source fill its first links. T1
// always needs a finite design. For T2 the design is by default the offer, or unlimited without
// one.
struct EvaluationOptions {
  EvaluationOptions(FlowPolicyConfig config, const Eligibility* eligibility = nullptr,
                    ShortestPathCache* cache = nullptr, OutputOptions outputs = {},
                    std::optional<std::optional<Amount>> design_demand = {},
                    std::optional<std::optional<Amount>> offer = {})
      : config(std::move(config)), eligibility(eligibility), cache(cache), outputs(outputs),
        design_demand(design_demand), offer(offer) {}

  FlowPolicyConfig config;
  const Eligibility* eligibility;
  ShortestPathCache* cache;
  OutputOptions outputs;
  std::optional<std::optional<Amount>> design_demand;
  std::optional<std::optional<Amount>> offer;
};

// The effect of removing one edge: call_delivered of the baseline minus call_delivered without the
// edge. It is negative if the network delivers more without it.
struct SensitivityEntry {
  EdgeId edge {0};
  Amount delivery_reduction {0};
};

struct SensitivityResult {
  PlacementResult baseline {};
  std::vector<SensitivityEntry> entries {};  // ascending EdgeId; an absent edge has delivery_reduction 0
};

// For the statistics of a frozen cache, each evaluator is one call: its hits count when it
// succeeds, and if it fails, only a miss that it throws is counted.

// Evaluates one demand on a ledger with the capacities of the graph, with place for most models
// and with evaluate for T1 and T2. For the maximum flow, use CentralizedTE with Optimized sources
// and no offer.
//
// Throws std::invalid_argument for the first defect in this order: the endpoints, objects and
// configuration, as the constructor of FlowPolicy does; an explicit offer outside [0, 2^62); the
// design demand; a missing design for T1; and a missing Lossy offer. docs/semantics.md lists the
// error texts.
[[nodiscard]] PlacementResult evaluate_demand(const Graph& graph, std::span<const NodeId> sources,
                                       std::span<const NodeId> destinations, const EvaluationOptions& options);

// Evaluates each pair on its own and returns the results in the order of the pairs.
// options.eligibility is combined with per_pair_eligibility[i], where null allows everything and
// an empty span supplies no masks. If the combination equals one of the two, it keeps that uid and
// finds the entries of a cache; otherwise it is a new value that a frozen cache does not contain.
// To use a frozen cache, combine the masks before you fill it and pass them per pair, without a
// common one.
//
// Everything is checked before a pair is evaluated: first the workers (at least 1), the graphs of
// the common mask and the cache, Pinned (refused, because a program has fixed endpoints), the
// graphs of the support and last_resort, the configuration, the offer and design, and the length
// of per_pair_eligibility; then each pair completely, in order; and last that a building cache has
// only one worker. Workers share a frozen cache, and without a cache each worker has its own.
//
// If the evaluation of a pair throws, the call throws the exception of the first such pair and
// returns no partial result.
[[nodiscard]] std::vector<PlacementResult> evaluate_pairs(
    const Graph& graph, const std::vector<std::pair<std::vector<NodeId>, std::vector<NodeId>>>& pairs,
    const EvaluationOptions& options, std::span<const Eligibility* const> per_pair_eligibility, std::int32_t workers);

// Evaluates one demand, and again without each candidate edge, with the same configuration, offer
// and design. For CentralizedTE with Optimized sources, without a support and a tunnel count, the
// candidates are the edges that carry flow in the baseline, since removing any other changes
// nothing. For all other configurations they are all the allowed edges, including those of
// capacity 0, whose removal can change the routes and the participating sources. Removing a source
// from the roster in this way can even raise the delivery. Pinned replays its program without the
// edge, and all other models compute routes again.
//
// Some reductions are derived without a new evaluation. ShortestPaths reports 0 for an edge that
// is on no shortest route of a participating source. If the CentralizedTE baseline above is a
// maximum flow and has no last_resort, the reduction of an edge is its flow minus what can be
// rerouted between its endpoints.
//
// Workers and caches follow the rules of evaluate_pairs. Every removal has a new Eligibility, so
// with a frozen cache ShortestPaths throws ShortestPathCacheMiss as soon as an edge has to be
// evaluated. If an evaluation throws, the call throws the exception of the lowest such EdgeId and
// returns no partial result.
[[nodiscard]] SensitivityResult evaluate_edge_failures(const Graph& graph, std::span<const NodeId> sources,
                                            std::span<const NodeId> destinations, const EvaluationOptions& options,
                                            std::int32_t workers);

} // namespace netgraph::core
