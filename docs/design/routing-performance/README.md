# Routing performance

This page explains how Core computes routes and placements, and what an optimization has to
preserve. The [semantics reference](../../semantics.md) defines the results. A faster version must
give the same routes, per-edge amounts, errors and state, and not only the same total delivery. The
[measurement guide](measuring.md) covers native calls and whole applications, and the
[roadmap](../../roadmap.md#deferred) lists proposed changes.

## Shortest paths

Core uses Dijkstra's algorithm for `spf`. Because costs are integers, the pending distances fit
in a ring of `max_edge_cost / max(1, edge_cost_gcd) + 1` buckets. The library uses buckets up to a
width of 65,536 and a binary heap above it, so that costs far apart do not waste space on empty
buckets.

A single predecessor per node would lose equal-cost routes. The
[shortest-path cache](../../semantics.md#the-shortest-path-cache) stores
the full static graph of shortest paths, including tied parallel links.
Each policy applies its own route choices and capacity scores to that graph.

[`ksp`](../../semantics.md#k-shortest-paths) uses Yen's algorithm with Lawler's
partition. It keeps the best pending alternative for each prefix region so it
can stop after the requested number of simple paths without listing all tied
paths. A tie can still affect which path comes last in the result.

## Placement

For a fixed forwarding program, adding one unit never reduces a member's share.
This makes lossless admission a search for the largest feasible integer total.
A fractional estimate chooses where to start. Exact integer splits decide whether
the total fits, including at a router where several branches merge.

An ordered [action list](../../semantics.md#several-demands-at-once) applies each
action to working totals and publishes once. Each result describes the state
at that action. A failure anywhere in the list must leave every policy and
the ledger unchanged. Traffic and tunnel holds have separate totals throughout.

## Controllers and failures

Core finds a minimum-cost flow by augmenting along shortest paths in the residual
network. Reverse arcs let the solver reroute earlier units. Within each cost tier,
Dinic's blocking flows send more units without repeating the cost search. The
tiers give the [marginal cost curve](../../semantics.md#cost-curve-and-minimum-cut) directly.

For unrestricted `CentralizedTE` with optimized sources, removing an edge that
carries no flow leaves the baseline feasible. [Edge sensitivity](../../semantics.md#interpreting-edge-failures)
can skip that solve because it reports only the delivery difference. The curve
can still change if an earlier tier used the edge. For `ShortestPaths` the safe
skip is an edge outside the shortest paths reachable from the participating
sources. Even an unused zero-capacity edge can affect who gets a share.

For unrestricted `CentralizedTE` with optimized sources and no marks, reversing
a pair preserves the flow value and its minimum cost if both directions get
the same offer and reverse edges match in cost, capacity and eligibility.
The chosen paths and the source-side cut can still differ.
On a chain of two identical bidirectional links, each direction reports the
link nearest its own source. Compute each direction separately for a full
`PlacementResult`.

## Constraints on search optimizations

With `multipath=True` and `parallel_edges=True`, `spf` must return every shortest route, including
tied parallel links, so an algorithm that yields only distances is not enough. Shortcuts computed
in advance can become invalid, because each call may bring its own mask. A replacement for the
controller's flow solver must also provide the marginal cost curve and the requested cut.
