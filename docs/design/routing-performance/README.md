# Routing performance

Use the [API contract](../../semantics.md) to decide which results an optimization
must preserve. Compare routes, per-edge amounts, errors and state as well as total
delivery. The [measurement guide](measuring.md) covers native calls and whole
applications. The [roadmap](../../roadmap.md#deferred) lists proposed changes.

## Shortest paths

Core uses Dijkstra's algorithm for `spf`. Integer costs let the pending
distances fit in a ring of `max_edge_cost / max(1, edge_cost_gcd) + 1` buckets. Automatic selection
uses buckets up to a width of 65,536 and a binary heap above it. This bounds the
space spent on empty buckets when costs are far apart.

A single predecessor per node would lose equal-cost routes. The
[shortest-path cache](../../semantics.md#9-the-shortest-path-cache) stores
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
the ledger unchanged. Keep traffic and tunnel holds separate throughout.

## Controllers and failures

Core finds a minimum-cost flow by augmenting along shortest paths in the residual
network. Reverse arcs let the solver reroute earlier units. Within each cost tier,
Dinic's blocking flows send more units without repeating the cost search. The
tiers give the [marginal cost curve](../../semantics.md#the-result) directly.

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

## Tried and rejected

These results apply to the [workloads listed in the measurement guide](measuring.md#choose-a-workload).

- **Replace Dijkstra with a single-source algorithm that beats the sorting bound.** Both implementations tested were slower than Dijkstra with a binary heap.
- **Remove the node sort within a distance bucket.** The full command showed no gain beyond noise on DC-BB, NSFNET or `backbone_clos`.
- **Parallelize one search.** Below about 4,000 nodes, parallelism across queries was faster.
- **Use A\*, landmarks or bidirectional search for `spf`.** These must preserve all ties, and the entire SPF phase accounts for at most 4.2% of Core time in NetGraph's `paths` workload.
- **Precompute contraction hierarchies (CH or CCH) or hub labels.** Per-call masks can invalidate shortcuts, and distance labels alone omit the tied routes needed for equal splits.
- **Memoize identical calls.** Exact repeats account for at most 2.5% of DC-BB's native time.
- **Replace Dinic with push-relabel, pseudoflow, Boykov–Kolmogorov or EIBFS.** All were slower in NSFNET's isolated maximum-flow phase. A maximum-flow value alone also omits the marginal cost curve.
- **Clear only written admission slots.** The extra bookkeeping gave no speedup on DC-BB.
- **Use reachability alone to build the controller roster.** The one-worker gain on `backbone_clos` fell below the 3% threshold.
- **Apply profile-guided optimization to the whole library.** Workloads outside the training set slowed down substantially.
