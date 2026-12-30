# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.16.0] - YYYY-MM-DD

A controller (`CentralizedTE`) with a tunnel count now lays its tunnels one at a time, and one without a
count combines links into paths by a different rule, so its results differ from those of 0.15.0. Claims
that share an LSP set put their units on other tunnels, which can change the delivery of a claim after a
failure by a unit for each tunnel. If you compare results across versions, calculate the old ones again.
NetGraph 0.29.0 requires `netgraph-core>=0.15.0,<0.16`, so upgrade NetGraph to 0.30.0 together with this
release.

### Changed

- **Losses that do not settle** are recognized much sooner. If edges drop traffic for each other in a cycle and the states repeat with a period above two, the calculation now stops soon after the first repeat and no longer runs to its limit of 64 rounds per edge. The error is the same, with the reason `"round-limit"`.
- **Admission on shared tunnels** is faster when links are full and each claim uses one source and one T2 or Pinned set with a single head. The speedup also applies when a failure cuts off a head. Results are unchanged.
- **Tunnels of a controller**: **BREAKING** `CentralizedTE` with a tunnel count now lays tunnels in rounds. Each head in turn lays its next tunnel for an equal share of its design demand, on the cheapest path that has this much left after the tunnels before it. If the share fits nowhere, the tunnel is planned with the largest bandwidth that fits. Before, all tunnels of all heads had one common size, which the weakest head limited, and equal tunnels could stay on a link that was too narrow for them while another path had room. For example, with links of 4 and 10, four tunnels and a demand of 14, the tunnels were planned with 3 each and are now planned with 4, 4, 3 and 3. See [tunnels of a controller](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#t2-tunnels-of-a-controller).
- **Tunnels of a controller when not everything fits**: **BREAKING** The controller now shares the room among all heads and claims of a priority in proportion to what they ask, before it lays a tunnel. The tunnels are laid for these shares, also with `up_to`. Node IDs and ranks can move one unit of a share, and decide the order in which whole tunnels are laid. If the demand in the example above is 16, only 14 units have room, and the tunnels are again planned with 4, 4, 3 and 3. See [sharing the room](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#sharing-the-room).
- **Claims with a choice of LSP sets**: **BREAKING** `place_priority` now plans each T2 set for its part of such a claim, where before it planned every set for the whole offer. Equally cheap sets get equal parts. Admission first gives each claim its share of each set and then hands out what is left. For example, one claim of 12 can use either of two links of 12, and another of 12 only the cheaper one: they get 12 and 6.
- **`TunnelCount(limit, up_to=True)`**: **BREAKING** Every head now gets its own count. Each head starts with one tunnel. Heads whose shares do not fit or whose tunnels use marked edges can get more, up to the limit. The controller can also increase the counts of heads blocking the others. Before, all heads had the same count.
- **`prefer_headroom`**: **BREAKING** The use of the links now decides between equal-cost paths of each tunnel in turn, and not between whole layouts.
- **Tunnels without a path**: **BREAKING** A controller now keeps a tunnel that it cannot set up in the program with status `INSUFFICIENT_BANDWIDTH` and `edges=None`. A head that cannot get any of its requested bandwidth used to have no entries. A tunnel planned for zero units can still be `UP` when the full design fits.
- **`last_resort` of a controller with tunnels**: **BREAKING** The layout without marks is now used if it plans more bandwidth in total. Before, the offer of each call decided. `DistributedTE` keeps that rule.
- **Unlimited design of a controller**: **BREAKING** With `design_demand=float('inf')`, or in an evaluator without a design and an offer, each tunnel in turn takes the largest bandwidth that is left on a path, so the first tunnels are the largest and later ones can stay down. For the traffic that equal tunnels can carry, give the design that they should be laid for.
- **`TunnelPlan`**: **BREAKING** `by_head` replaces `design_by_head`, `tunnels_per_head` and `heads_with_capacity`. Each `HeadPlan` has the design share of a head, its tunnel count, the tunnels that are up and their bandwidth. `max_bandwidth_per_tunnel`, `planned_bandwidth_per_tunnel`, `max_fractional_bandwidth_per_tunnel` and `insufficient_resolution` are gone, because tunnels no longer have a common size. Read `planned_bandwidth` of each tunnel in the program.
- **LSP sets of a controller in one priority**: **BREAKING** `place_priority` now lays all of them together, on one common remainder. Before, each set was laid as if it had the links to itself. In C++, `place_priority` takes `plannable` after `reservable`. If you pass `outputs` explicitly, supply the planning budget or `std::nullopt` before it.
- **Shared LSP sets**: **BREAKING** `place_priority` and the replay of its result now number the units that the claims of a set send from one head, claim after claim, and unit `x` takes tunnel `x mod n` of the `n` in use. Before, each tunnel was divided among the claims by highest averages. The totals of the tunnels do not change. See [shared LSP sets](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#shared-lsp-sets).
- **Paths of a controller without a tunnel count**: **BREAKING** When `CentralizedTE` cuts its flow into paths, it now follows links to the lowest next node ID first, and parallel links in the order of your input. Before, links of lower cost came first. This decides which links fail together, so delivery after a failure can change. For example, two paths cross the parallel links `a1` and `a2` and then `b1` and `b2`, and `a1` costs more than `a2`. The paths used to be `a1` with `b2` and `a2` with `b1`, and are now `a1` with `b1` and `a2` with `b2`. With an offer of 10 units, losing `a1` and `b1` used to stop all traffic and now leaves 5 units, while losing `a1` and `b2` used to leave 5 units and now stops all traffic. See [CentralizedTE](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#centralizedte).
- **Search in Python**: **BREAKING** `SpfOptions` no longer has `min_residual`. To leave out edges with little free capacity, set their entries in `residual` to zero.
- **Graph in Python**: **BREAKING** `Graph.max_edge_cost` and `Graph.edge_cost_gcd` are gone. Calculate them from the costs that you pass to `Graph`.
- **`ForwardingConvergenceError`**: **BREAKING** This exception is now a `RuntimeError` and no longer a `ValueError`, because the input is valid. Code that catches `ValueError` for it has to name the new class. Its `reason` is `"period-2"` for alternating states and `"round-limit"` for a longer repeating sequence or exhaustion of the round limit. Its `edges` lists the edges of the cycle whose losses did not settle. In C++ it derives from `std::runtime_error`, and its constructor takes a `ForwardingConvergenceReason` first and the edges second.
- **Replay in C++**: **BREAKING** To use the capacities of the graph, pass `std::nullopt` to `replay_forwarding` in place of an empty span. The overload for a braced list is gone, so put the rows into a `std::vector<ForwardingReplay>`.
- **Tunnel plans in C++**: **BREAKING** `design_demand` of `TunnelPlan` holds its amount as `Counter128`.
- **Replay of shared LSP sets**: When a replay is refused because several claims compete for a link behind a shared tunnel, the exception is now a `ContendedThroughTailError`. It is still a `ValueError`, and its `edge` and `claims` name the link and the ranks of the claims.

### Added

- **Many failure cases in one call**: [`place_cases`](docs/semantics.md#a-batch-of-placements) places the same priorities under many failures. It takes ECMP and the LSPs of a controller without admission, and controlled TE for claims with one source and one destination, with the same turns as `place_priority`. It reports the units refused for lack of a route or of capacity, and can keep the loads of chosen cases, including all that tie for the largest loss. The result is a `CaseColumns` object with one index row per case. By default the call uses one thread. For controlled TE it uses at most eight, and fewer if the flows need much memory.
- **Independent layouts in one call**: [`lay_lsp_parts`](docs/semantics.md#a-round-of-local-controller-layouts) lays the LSPs of several independent controllers, each for its own measured traffic and beside the older loads on its links.
- **Replay of your own forwarding tables**: [`replay_installed`](docs/semantics.md#installed-forwarding-replay) sends demands over tables that you supply and shares full links as `replay_forwarding` does. The tables may contain branches that end in a drop.
- **Plans across priorities**: `PriorityPlacement.plannable` is the bandwidth that the LSP sets of a controller have left for the next priority to plan on. It counts their plans and not the traffic that they carry. Pass it to `place_priority` as `plannable`.
- **`place_lsp_sets`**: lays the LSP sets of a controller for given designs, without claims. `choices` holds demands that can use several sets. The returned `LspSetPlacement` gives a `PlacedLspSet` with the program and plan for each set, and `divisions` gives the split of each choice.
- **LSP sets with laid tunnels**: an `LspSet` with `Pinned` routing sends claims over tunnels that were laid before, and `PriorityPlacement.lsp_programs` has the tunnels of each set. The claims share them like those of any other set.

### Fixed

- **Tunnels in priority placement**: `evaluate_demand` and `place_priority` could form different tunnels for the same flow and therefore deliver different amounts after the same failure. Both now use the same rule.
- **`synthetic_ingress` of a pinned claim**: A wrong edge was accepted unless you requested the program, and a repeated edge was always accepted. Both are now refused.
- **Large shared tunnel plans**: `place_priority` with `OutputOptions(program=True)` raised `OverflowError` if the claims of one LSP set asked for more than 2^63 - 1 units together. The plan now holds the exact amounts.
- **Losses of one call**: `PlacementResult.call_source_drops` now also counts the units that a call loses at a router further along the route whose next hops all have weight 0. Before, only `source_drops` counted them, so the losses of a call did not add up to `call_undelivered`.

## [0.15.0] - 2026-12-23

### Changed

- **Explicit next-hop weights**: **BREAKING** A router's weights now affect only that router. A branch with positive weight can lead to a downstream router whose outgoing weights are all zero. Lossy forwarding loses traffic there, and lossless admission stops before it sends any units there. Before, the router upstream moved that traffic to its other branches. A source splits 8 units 3:1 over two routers and the first has only zero weights: 8 units arrived, now 2. NetGraph 0.28 and earlier need NetGraph-Core 0.14.

### Fixed

- **Priority placement** reports the units refused by explicit zero-weight rows separately from other unadmitted units.
- **Failure replay** now checks a priority's graph ownership and capture, then `down`, `local_repair`, and `switchover` before reporting a capacity-length error for an explicitly empty Python capacity sequence on a graph with edges.

## [0.14.0] - 2026-12-13

### Added

- **Priorities**: `place_priority` shares one priority among `Claim` objects in deterministic whole-unit Webster turns and returns the budgets for the next priority. Use `LspSet` for shared tunnels. With `OutputOptions(program=True)`, the result captures forwarding for replay. `lsp_plans` holds the plans of physical LSP sets. Each claim bound to a single set also reports its plan. In C++, construct `Claim(sources, destinations, offer, routing)` and `LspSet(sources, destinations, routing)`.
- **Failure replay**: `replay_forwarding` delivers fixed per-source injections through a captured priority or `ForwardingReplay` rows on a failure case, without recomputing routes or booking holds. A router in `local_repair` drops a down member from its own group while another remains. A tunnel head in `switchover` withdraws a broken tunnel, even its last. Each `ForwardingDelivery` reports delivery and losses.
- **Traffic engineering**: `DistributedTE` and `CentralizedTE` accept an edge-only `last_resort` mask and prefer fewer crossings of marked edges before ordinary cost. Tunnel policies keep the ordinary layout if it admits more under `LOSSLESS` or delivers more under `LOSSY`. Graph metrics, cost ceilings and reported costs exclude the mark penalty. With `last_resort`, the ordinary costs in `marginal_cost_curve` can decrease or be negative.
- **Tunnel planning**: With `TunnelCount(limit, up_to=True)`, the controller breaks score ties by fewest marked planned units, then smallest count. `Graph`'s `headroom_exempt_input_positions` leaves synthetic links out of headroom scoring and the reported penalty. Their costs, capacities and eligibility still apply. By default every edge counts.
- **Forwarding errors**: Catch `ForwardingConvergenceError` for a two-state cycle or a round limit in lossy forwarding. Existing handlers for Python `ValueError` and C++ `std::invalid_argument` still work.
- **Installation**: `netgraph_core.import_files()` returns the absolute paths of the loaded Python package and native extension.

### Changed

- **Units**: **BREAKING** `to_units` rounds down. Choose a finer resolution if a positive input is smaller than one unit. Such inputs now raise `ValueError` in Python and `std::invalid_argument` in C++.
- **Cost ceilings**: **BREAKING** Pass an integer or `fractions.Fraction` to Python `CostStretch`. Replace `CostStretch(1.2)` with `CostStretch(fractions.Fraction(6, 5))`. Floats raise `TypeError`.
- **Worker counts**: **BREAKING** Set `NGRAPH_CORE_BATCH_THREADS` and `NGRAPH_CORE_SENSITIVITY_THREADS` to integers in `[1, 4096]` or unset them. Invalid values raise `ValueError` naming the variable when read. On Windows, assigning an empty string removes the variable, so the evaluator uses one worker. C++ evaluators take an explicit worker count.
- **C++ configuration**: **BREAKING** Use `FlowPolicyConfig(routing)` and `EvaluationOptions(config)` with optional trailing arguments. These types no longer support aggregate or designated initialization. Construct `Routing` with a model and select alternatives by type because the variant order changed.

### Removed

- **Packaging**: The source archive no longer includes the formal verification project for round robin.
- **Ledger capacity**: **BREAKING** Replace `ledger.edge_capacity_units()` with `ledger.graph().edge_capacity_units()` in Python and `ledger.graph()->edge_capacity_units()` in C++.
- **Python ledger copies**: **BREAKING** Use `copy.copy(ledger)` with no policies bound. The `copy()` method and deep copying are gone.
- **Python identifiers**: **BREAKING** `Eligibility.graph_uid()`, `Path.graph_uid()` and `FlowLedger.uid()` are gone. Keep the graph for `graph.uid()` and the ledger object for ledger identity.

### Fixed

- **Forwarding**: Equal and weighted next-hop splits now break ties by destination node ID, then link input order, in both placement and replay. First-hop cost no longer decides who gets the extra unit.
- **Python inputs**: Numeric readers reject masked NumPy entries with `TypeError`. `to_units` identifies invalid vector entries by index.
- **Python diagnostics**: `repr(FlowPolicyConfig(...))` shows the actual code of an unknown admission value.

## [0.13.0] - 2026-11-04

### Changed

- **Placement**: `ShortestPaths` with Equal or Weighted allocation builds one route graph and one split plan for all of a demand's sources and forwards in aggregate, so placing a many-source demand costs about as much as placing one source. Results are unchanged. In measured workloads against 0.12.0, one-source pooled placement takes about 3% longer, and reading pooled records (`records()`, `record()`) takes about 1.4–3.4 times as long because source records are computed when read.
- **Results**: **BREAKING** Completed `PlacementResult.program` and `PlacementResult.by_source` are absent by default (`None` in Python). Request them with `OutputOptions(program=True)` and `OutputOptions(by_source=True)`. In C++, `PlacementResult::by_source` is now `std::optional<std::vector<SourceFlow>>`, `program` is null unless requested, and `OutputOptions` gains the members `program` and `by_source`. The live policy's program and records remain available independently of result output options.
- **Records**: `ShortestPaths` with Equal or Weighted allocation, programs built by `ForwardingProgram.from_dag`, and `Pinned` replays of either derive source records when read. Repeated record reads of a fixed state produce equal route values in distinct immutable `PredecessorDAG` objects; carried traffic and delivery values are unchanged.
- **Placement**: Building a program from supplied routes or DAGs (`ForwardingProgram.from_routes`, `ForwardingProgram.from_dag`, `CentralizedTE` with `support`, replays under a mask), Weighted plans included, does less work per call. Results are unchanged.

### Fixed

- **Flow solving**: Prevent a process-dependent slowdown in `CentralizedTE` with or without `support` or `tunnel_count`, and in `ShortestPaths` with `OPTIMIZED` allocation. Results are unchanged.

## [0.12.0] - 2026-10-27

**BREAKING.** The Core is rebuilt and its whole API changes: the graph works on integer units, one
placement engine with four routing models takes the place of the 0.11 policy and algorithm
objects, and three evaluators take the place of the 0.11 max-flow, batch max-flow and sensitivity
calls. No 0.11 name survives as an alias or a warning. [docs/semantics.md](docs/semantics.md) states
the new behaviour exactly.

### Changed

- **BREAKING: amounts are integers.** Capacities, offers, deliveries and drops are whole units of a
  resolution `q` (a power of two in `[2^-32, 2^32]`) that each graph carries; `to_units` (rounding
  half up) and `as_float` convert physical values, and all arithmetic is exact, with no tolerance.
  0.11 used `float64` amounts.
- **BREAKING: costs are at least 1.** Edge costs are integers `>= 1`; 0.11 accepted a cost of 0.
- **BREAKING: edge numbering.** EdgeIds sort the edges by source, cost and destination, ties kept in
  input order, and `input_positions()` maps an EdgeId to its input position. 0.11 sorted by cost,
  source and destination and carried caller-supplied external ids.
- **BREAKING: zero-capacity edges stay in routing.** Searches and routes use an edge of capacity 0,
  a source that reaches a destination only over it still takes part, and an equal split sends it its
  share, which is lost: zero capacity alone never excludes an edge. 0.11's equal split left such
  edges out.
- **BREAKING: distances** are `int64`, with `UNREACHABLE` for a node not reached; 0.11 returned
  `float64` distances with `inf` by default.
- **BREAKING: failure sensitivity** (`evaluate_edge_failures`) reports, with its baseline, a signed
  and exact `delivery_reduction` for every candidate edge, zero and negative values included. 0.11
  tested only saturated edges and returned only the reductions above 1/4096.
- **Worker counts.** Without an explicit `workers`, `evaluate_pairs` and `evaluate_edge_failures`
  take their worker count from `NGRAPH_CORE_BATCH_THREADS` and `NGRAPH_CORE_SENSITIVITY_THREADS`,
  and use 1 when the variable is unset or invalid (0.11: the hardware concurrency); a supplied
  `ShortestPathCache` defaults to 1.

### Added

- **Graph and units**: `Graph`, `Eligibility` (the nodes and edges a call may use, built from
  excluded node and edge ids; a failure is an exclusion), `to_units`, `as_float`.
- **Routes and searches**: `PredecessorDAG` and `Path`; `spf` (forward or reverse, to every node or
  to the nearest targets, the structure containing every shortest route or one canonical path),
  `ksp` with exact cost ceilings (`AbsoluteCost`, `CostStretch`) and `resolve_to_paths`;
  `RouteTieBreak`, the one rule that orders equal-cost choices.
- **Ledger**: `FlowLedger`, which keeps the traffic each edge carries apart from the bandwidth T1
  tunnels reserve on it, and its `FlowRecord` snapshots.
- **Policies**: `FlowPolicy` and `FlowPolicyConfig` route one demand from source nodes to
  destination nodes with `LOSSLESS` or `LOSSY` admission. Choose `ShortestPaths` (ECMP, WCMP or a
  controller on shortest routes), `DistributedTE` (T1 in the docs: RSVP-TE-style tunnels set up by
  each source router), `CentralizedTE` (an ideal controller, optionally with equal-bandwidth
  tunnels, T2 in the docs) or `Pinned` (replay of a saved program).
- **Source allocation**: `EQUAL` splits the demand equally between its sources, `OPTIMIZED` lets
  the controller choose, and `WEIGHTED` follows declared weights.
- **Policy operations**: `place`, `evaluate`, `replace` and `forward` return a `PlacementResult`;
  `remove` takes the policy's traffic out.
- **Forwarding programs**: `ForwardingProgram`, produced by every computing model and built by
  `ForwardingProgram.from_routes` and `ForwardingProgram.from_dag`.
- **Several demands at once**: `apply_actions` with `Place`, `Replace` and `Forward` actions, one
  after another (`ORDERED`) or at the same time (`SIMULTANEOUS`) with the losses on shared links
  divided between the demands.
- **Shortest-path cache**: `ShortestPathCache`, building or frozen, shared by the evaluators'
  workers.
- **Evaluators**: `evaluate_demand`, `evaluate_pairs` and `evaluate_edge_failures`, with one
  `EvaluationOptions` and an optional finite offer, which every model accepts.
- **Guarantees**: every public call either completes or changes nothing, except that running out of
  memory inside pybind11's own object construction may crash the process, and a supplied
  shortest-path cache may keep completed entries and lookup statistics; native work releases the
  GIL, placements included, and calls on one ledger take effect one at a time.
- **Typing**: the package ships `py.typed` and a type stub that carries the docstrings.
- **C++**: the same API in self-contained headers under `netgraph/core/` (`types.hpp`, `graph.hpp`,
  `eligibility.hpp`, `options.hpp`, `route_structures.hpp`, `forwarding_program.hpp`, `search.hpp`,
  `flow_record.hpp`, `flow_ledger.hpp`, `flow_policy.hpp`, `shortest_path_cache.hpp`,
  `evaluators.hpp`).

### Removed

- **BREAKING:** the 0.11 Python API: `StrictMultiDiGraph`, `FlowGraph`, `FlowState`, `Algorithms`,
  `Backend` with its `Graph` handle, `EdgeSelection`, `EdgeTieBreak`, `FlowPlacement`, `PathAlg`,
  `PredDAG`, `FlowIndex`, `FlowSummary`, `MinCut`, the 0.11 forms of `FlowPolicy` and
  `FlowPolicyConfig`, and the profiling functions `profiling_enabled`, `profiling_dump` and
  `profiling_reset`.
- **BREAKING:** the 0.11 C++ headers `algorithms.hpp`, `backend.hpp`, `constants.hpp`, `flow.hpp`,
  `flow_graph.hpp`, `flow_state.hpp`, `k_shortest_paths.hpp`, `max_flow.hpp`, `profiling.hpp`,
  `shortest_paths.hpp` and `strict_multidigraph.hpp`, and the 0.11 contents of `flow_policy.hpp`,
  `options.hpp` and `types.hpp`.
- The environment variables `NGRAPH_CORE_PROFILE` and `NGRAPH_CORE_SPF_QUEUE`.

## [0.11.0] - 2026-10-02

### Changed

- **Shortest Paths**: `shortest_paths` / `shortest_paths_to` (and therefore `spf`, `spf_to`, max-flow, `FlowPolicy` and KSP spur searches) now run Dijkstra on a monotone bucket queue whenever the graph's edge costs fit 65,536 buckets (`max_cost / gcd(costs) + 1`), which covers unit, uniform and small-integer cost graphs including zero-cost pseudo attachments; wider or int64-offset costs keep the binary heap. The active bucket is ordered by the same `(-bottleneck, node)` key as the heap, so the pop order and every output (distances, predecessor order, single-path capacity ties, early exit) are bit-identical; a differential test in the C++ suite enforces this. Scratch arrays are now a thread-local workspace reset per search (only the touched nodes when few were touched), which removes the O(N) initialisation that dominated small destination-limited searches on large graphs. Measured sequentially on an M4 Max: 1.4–1.8x on weighted random graphs, 1.1–1.3x on unit-cost graphs, 2.4–3.0x on near-destination queries; path graphs (frontier of one node) are about 1.3x slower in absolute terms of a few microseconds, and graphs that fall back to the heap (`W > 65536`) are within a few percent of the previous heap on full-source searches while their small destination-limited searches are still about 2.8x faster. `StrictMultiDiGraph` exposes `max_cost()` / `cost_gcd()`; the C++ functions take an optional trailing `SpfQueue` for tests, and `NGRAPH_CORE_SPF_QUEUE=heap|bucket` overrides the choice process-wide. The search also skips settled neighbours before scanning their parallel edges and sizes the predecessor output from live per-node counts, which makes dense unit-cost fabrics about 1.3x faster; a frontier of one node is held inline, which halves the path-graph penalty.
- **Max-Flow**: `calc_max_flow` and `FlowState::place_max_flow` with `require_capacity=false` computed the identical cost-only shortest-path DAG on every tier; it is now computed once per call. Results are unchanged.
- **Internals**: `FlowPolicy` no longer copies the path DAG when returning a bundle, and the `spf` / `spf_to` bindings move the DAG into the Python result instead of copying it.

## [0.10.0] - 2026-09-13

### Fixed

- **Flow Placement**: `EQUAL_BALANCED` built its split set from the DAG edges that still had residual, so re-placing on a DAG that contained a member filled by an earlier placement silently re-hashed over the remaining members. A forwarding table does not react to load: the split set is now every DAG edge with capacity, and a full member drives the single admission scale to 0, so nothing more is admitted on that DAG. Progression past a full member comes from recomputing the DAG with a residual-aware SPF, which `place_max_flow` and `FlowPolicy` already do, so every documented path is unchanged. The one observable change is `place_max_flow` with `require_capacity=false` and `shortest_path=false`, which filled a cost-only DAG in several passes and now places once, the single-pass answer that cost-only routing is documented to give.

### Removed

- **BREAKING**: `EQUAL_BALANCED_FIXED`, added in 0.9.0 as a separate mode with the behaviour above. `EQUAL_BALANCED` now has that behaviour, so the value is gone; `EQUAL_BALANCED_LOSSY` is now value 3.

## [0.9.0] - 2026-09-13

### Added

- **Shortest Paths**: `shortest_paths_to(dst, ...)` / `Algorithms.spf_to` runs Dijkstra over the in-adjacency and returns distances *to* one destination plus a forward-oriented `PredDAG` valid for placement from any node toward it (the union of the per-source shortest-path DAGs). `fanout_edges` adds edges regardless of cost, for an origin whose first hop is a traffic split rather than a routing decision, such as a pseudo source whose demand originates evenly at every attached real source; a fan-out edge must leave a node with no incoming DAG entry, which keeps the result acyclic.
- **Flow Placement**: two equal-balanced modes for hop-by-hop ECMP with a load-blind forwarding table. `EQUAL_BALANCED_FIXED` takes the split set from the DAG edges with *capacity* rather than residual and keeps the single global admission scale, so a member filled since the DAG was computed drives the scale to 0 (lossless hash-ECMP admission; the existing `EQUAL_BALANCED` drops such members from the split, which is progressive/TE behaviour). `EQUAL_BALANCED_LOSSY` splits over the same set without a scale: each edge carries `min(share, residual)`, the excess is dropped, deficits propagate downstream, and the placed amount is what reaches the destination. `FlowGraph.place_with_drops` returns the dropped volume per edge; `FlowState::place_on_dag` gained an optional `drops` collector. On a 100/10 parallel pair offered 100 units, `EQUAL_BALANCED` and `EQUAL_BALANCED_FIXED` admit 20 and `EQUAL_BALANCED_LOSSY` delivers 60. `FlowPolicy` treats the new modes as equal-balanced except that the lossy mode skips the equalizing rebalance, so with pinned routes each LSP carries what fits and `placed` is the delivered total.

### Changed

- **Flow Policy**: a cost-only policy (`require_capacity=false`) no longer passes the residual to SPF when an equal-balanced per-flow target is set. A residual forces capacity-aware edge selection, so such policies silently routed around saturated edges instead of following costs; they now route on cost alone, and the per-flow target still bounds how much each flow requests.

- **Flow Policy**: `get_path_bundle` now memoizes raw SPF results keyed by the exact inputs that can vary per call (src, dst, residual content, residual-awareness). EqualBalanced placement and rebalance rounds re-request bundles against residual state that repeats -- 94% of SPF calls in a measured place/rebalance cycle were exact input repeats, largely remove+place round-trips restoring identical bytes -- and those calls are now elided. Matching is exact (FlowGraph state stamp fast path, full residual `memcmp` content path), so all outputs are bit-identical; a corpus hash over max-flow, SPF, KSP and policy outputs is unchanged. Measured on place/rebalance churn: 31-70% faster; single EqualBalanced placement: 6-26% faster; Proportional mode skips the memo (it measured 0% repeat inputs) and is unaffected. `FlowGraph` gained an internal monotonic state stamp to support this; no public API change.

## [0.8.0] - 2026-08-24

### Added

- **Flow Policy**: `set_static_paths(src, dst, paths)` pins a demand to explicit path bundles (MPLS-style routing), finishing a feature that was ported but never bound and whose port bound every flow to the first bundle. One flow per usable bundle, each bound to its own bundle in supply order; bundles are validated against the graph and pruned against the policy's masks, and a bundle with no surviving `src->dst` walk is down (no reroute). `EqualBalanced` spreads over the up bundles only. With static paths the policy neither grows its flow set nor reoptimizes; `max_path_cost`/`-factor`, `min_flow_count` and `reoptimize_flows_on_each_placement` are inert.
- **Shortest Paths**: `PredDAG.from_edges(graph, edges)` builds a single-path `PredDAG` from a contiguous edge-id sequence (`make_path_dag` in C++) -- the missing constructor for operator-defined explicit paths. Extracting it also deduplicates the two identical path-to-DAG conversion blocks in `k_shortest_paths` (outputs unchanged).

### Fixed

- **Max-Flow**: `calc_max_flow` could return less than the true maximum, since the tier loop augments only along forward SPF DAGs and never cancels an earlier placement (the reported `min_cut` then contradicted `total_flow`). Added a residual completion phase with reverse arcs. **This is the default configuration** of `max_flow`/`batch_max_flow` (`Proportional` + `require_capacity=True` + `shortest_path=False`), so recorded expected values, regression baselines and stored results must be regenerated: `total_flow` increases where the previous value was suboptimal, and `min_cut`, `edge_flows`, `residual_capacity` and `reachable_nodes` change with it. `sensitivity_analysis`, which is built on `calc_max_flow`, is affected too.
- **Shortest Paths**: Zero-cost edges produced a cyclic predecessor DAG, making `EqualBalanced` placement return 0 flow and `resolve_to_paths` hang. Equal-cost predecessors are now recorded only while a node is unsettled, and `resolve_to_paths` guards against cycles in caller-supplied DAGs. Side effect on graphs containing zero-cost edges: among nodes mutually reachable at equal distance the settle order now decides which alternatives are kept, so a `PredDAG` can hold fewer equal-cost predecessors than in 0.7.2 and ECMP fan-out narrows accordingly. Graphs with strictly positive costs are unaffected (verified bit-identical).
- **K-Shortest Paths**: Spur enumeration materialized every equal-cost path, exponential in ECMP fan-out (a 67-node ECMP ladder needed ~4 s and ~3.5 GiB for `k=3`, and a 73-node one ~19 s; both are now instant in ~34 MB). Enumeration is now bounded by the number of candidates still acceptable; tie-breaking among equal-cost paths may differ, but path counts and costs are unchanged.
- **Flow Policy**: `place_demand` silently routed a second `(src, dst)` pair over the first pair's paths, and neither `place_demand` nor `rebalance_demand` checked that the supplied `FlowGraph` wrapped the policy's own graph -- with equal edge counts that selected paths on one topology and placed flow on another. Both now raise `invalid_argument` (`ValueError` from Python); use one policy per demand, or call `remove_demand()` first to retarget it.
- **Graph Construction**: `from_arrays` now rejects a total edge cost at or above 2^62, which overflows the int64 path arithmetic in SPF and silently corrupts results. The bound is on the sum of all edge costs -- a conservative upper bound on any path -- so it can reject a graph whose individual paths could not actually overflow.
- **Flow State**: `compute_min_cut` and max-flow reachability derived placed flow from `capacity - residual`, overstating it for a `FlowState` built with a custom `residual_init`. Both now use `edge_flow`.
- **K-Shortest Paths**: `k_shortest_paths` read `paths.back()` on an empty vector when `max_cost_factor < 1.0` put the cost ceiling below the shortest path, crashing for `k > 1` (the `k == 1` early return masked it). All `k` now return no paths for such a factor.
- **Python Bindings**: `batch_max_flow` rejected a valid int32 `pairs` array on Windows, because the dtype check compared buffer format strings and NumPy spells int32 as `NPY_LONG` on LLP64 but `NPY_INT` on LP64. It now compares dtype equivalence, and rejects non-contiguous `pairs` rather than reading them as if packed.
- **Build**: `NETGRAPH_CORE_SANITIZE` passed its flags as one quoted string, so sanitizer builds never compiled, and the test target was missing them entirely. `make sanitize-test` also no longer sets `detect_leaks=1` on macOS, where it aborts.
- **Build**: Coverage builds now use `-fprofile-update=atomic` on GCC; the default non-atomic counters corrupt under the threads used by `batch_max_flow` and `sensitivity_analysis`.

### Changed

- **Max-Flow**: `FlowSummary.costs`/`flows` is now a cost-weighted breakdown of the total flow rather than a list of path costs. Entries added by the new completion phase are *marginal* costs -- the augmenting path's forward edge costs minus the cost of the flow it cancels -- so an entry need not correspond to any traversable `src->dst` path. Consumers that treat these as path costs (for example a cost-distribution report) should be reviewed.
- **Flow Policy**: `max_path_cost` no longer implies a relative factor of 1.0. Previously `max_path_cost_factor` defaulted to 1.0 whenever either limit was set, so setting `max_path_cost` alone also rejected every path costing more than the best path found -- making the absolute limit unreachable. The two limits are now independent, and a policy with only `max_path_cost` set admits every path up to that cost. (Found while fixing undefined behavior in the same expression: with an unreachable destination, `best_path_cost_` is the `INT64_MAX` sentinel and multiplying it by the factor overflowed the cast back to `int64`.)
- **Shortest Paths**: Replaced nested per-node predecessor vectors with flat intrusive lists, removing the allocation churn that dominated the hot path (~3-4x faster; output unchanged).
- **Flow Placement**: `place_on_dag` now rebuilds its `(parent, child)` edge groups into a reused arena instead of nested per-node vectors, which was ~70% of its runtime (~2-2.4x faster; output unchanged).
- **Max-Flow**: Parallelized `batch_max_flow` across source/destination pairs using `std::async`; workers claim pairs from a shared counter, so a batch whose costs are unevenly distributed still parallelizes. Thread count from `NGRAPH_CORE_BATCH_THREADS` env or hardware concurrency; set it to `1` when calling from your own worker pool to avoid oversubscription.
- **BREAKING** **C++ API**: `FlowPolicy::set_static_paths` changed signature from `(std::vector<std::tuple<NodeId, NodeId, PredDAG, Cost>>)` to `(NodeId src, NodeId dst, std::vector<PredDAG> bundles)`, and its behavior changed: the previous implementation handed every flow the first matching bundle instead of one bundle per flow. It was never bound to Python, so only C++ callers are affected.
- **Flow Policy**: `place_demand` computes one SPF when seeding initial flows instead of repeating an identical one per flow; seeding cost no longer scales with `min_flow_count`.
- **Flow Policy**: The `EqualBalanced` rebalance recursion (`place_demand` -> `rebalance_demand` -> `place_demand`) is now an iterative loop with numerically identical results (returned leftover may differ by ~1 ulp from floating-point summation order); with many pinned bundles of heterogeneous capacity the recursion depth grew like `U * ln(imbalance/kMinFlow)`, a stack-overflow risk on worker threads.
- **Python Bindings**: Three input errors now raise where they previously did not, or raise a different type -- adjust `except` clauses accordingly. `Algorithms.spf` raises `TypeError` (was `ValueError`) for a wrong `residual` length, matching every other length check; `batch_max_flow` raises `ValueError` for out-of-range node ids that previously produced a zero-flow summary absorbed silently into the batch; and `Algorithms.ksp` validates `dtype` up front, where an invalid value previously went unnoticed whenever the query returned no paths.
- **Python Bindings**: A wrong-typed `graph`/`algorithms` argument now raises `TypeError` instead of an opaque `RuntimeError: Unable to cast ... to C++ type '?'`.
- **Python Typing**: Corrected `_docs.py` (pybind11 enums and classes are not `enum.Enum`/`dataclass`, `MinCut.edges` is an `int32` array, removed a `Path` class that never existed, and added the constructors for `FlowIndex`, `FlowPolicyConfig` and the three enums) and widened the type-checking re-exports from 6 names to all 16, so `Algorithms`, `FlowPolicy`, `StrictMultiDiGraph` and friends are no longer `Unknown` to type checkers despite the shipped `py.typed`. A missing stub constructor is now worse than no stub, so a test asserts every stub constructor matches its binding.
- **Tests**: Several assertions could never fail and now do: a self-loop assertion sat inside `except Exception: pass`, a thread-safety test ended in `assert True` while its workers called `pytest.fail()` from a thread where it cannot fail the test, and two tautologies (`assert size >= 0`) were replaced with the properties actually under test.
- **Docs**: Corrected README/CONTRIBUTING (required CMake is 3.23 not 3.15, `make py-test` does not exist, `make test` does not collect coverage), the `sensitivity_analysis` description in README and `backend.hpp` (it measures flow *lost* on edge removal, not gain from relaxing capacity), the zero-copy and GIL claims, and header contracts for `from_arrays`, `PredDAG`, `FlowSummary.costs`, `calc_max_flow` and `FlowPolicy`.

### Removed

- **Dead code**: `.gcovr.cfg` (never read -- gcovr's default config name has no leading dot, and `make cov` passes every flag explicitly), the unreachable `FlowGraph` include and `expect_flow_conservation()` helper in the C++ test utilities, unused test helpers/fixtures, `_USE_MATH_DEFINES` (no `M_*` macro is used), and unused `<optional>`/`<stack>`/`<unordered_map>`/`<unordered_set>`/`<cmath>` includes across `src/` and `include/`.
- **BREAKING** **Python Bindings**: `Algorithms.build_graph_from_arrays`. Nothing used it (no test, and not NetGraph), and the `Graph` handle it returned could not be passed to `FlowGraph` or `FlowPolicy`, so it only ever served the stateless algorithms while looking like a peer of `build_graph`. Build the graph with `StrictMultiDiGraph.from_arrays()` and pass it to `Algorithms.build_graph()`.
- **BREAKING** **C++ API**: The `build_graph(std::shared_ptr<const StrictMultiDiGraph>)` overload on `Algorithms` and `Backend`, which existed solely to serve that binding. It was a pure virtual, so an out-of-tree `Backend` implementation must delete its now-dangling `override` to compile. Callers wanting the handle to own the graph construct it directly: `GraphHandle{my_shared_ptr}`.
- **BREAKING** **Python Bindings**: The `Flow` class (bound from `FlowRecord`). It was reachable only as `_netgraph_core.Flow`, never exported from `netgraph_core`, and no binding constructed or returned one, so nothing could obtain an instance; the name also collided with the C++ alias `using Flow = double`.

## [0.7.2] - 2026-03-26

### Fixed

- Added missing `<stdexcept>` include for MSVC compatibility

## [0.7.1] - 2026-03-26

### Added

- Windows AMD64 wheel builds in release workflow
- Windows test coverage in CI

## [0.7.0] - 2026-03-26

### Changed

- Relicensed from BSD-3-Clause to MIT
- Parallelized sensitivity analysis across candidate edges using `std::async`; thread count controlled by `NGRAPH_CORE_SENSITIVITY_THREADS` env or hardware concurrency
- Thread-local profiling stats to remove global mutex from the hot `record()` path; public API unchanged

## [0.6.0] - 2026-02-26

### Changed

- **License**: Relicensed from GPL-3.0-or-later to BSD-3-Clause.

## [0.5.0] - 2026-02-18

### Changed

- **License**: Relicensed from AGPL-3.0 to GPL-3.0.

## [0.4.1] - 2026-02-17

### Added

- **Build**: Add Linux ARM64 (aarch64) wheel builds using native GitHub ARM runners in the release workflow.

## [0.4.0] - 2026-02-17

### Added

- **Python 3.14**: Add support for Python 3.14 in CI tests, wheel builds, and packaging.
- **Free Threading**: Declare free-threading compatibility (`py::mod_gil_not_used`) for Python 3.13t/3.14t builds. Build and publish free-threaded (`cp314t`) wheels.

### Changed

- **CI**: Upgrade cibuildwheel from v2 to v3.3.1 for Python 3.14 wheel builds.

### Fixed

- **Python Bindings**: Fix object leak on Python 3.14 caused by pybind11 not clearing managed dicts during deallocation. Replace `dynamic_attr` + `_graph_ref` pattern with `py::keep_alive` for FlowState, FlowGraph, and FlowPolicy.

## [0.3.6] - 2026-02-17

### Fixed

- **Python Bindings**: Fix build failure with pybind11 3.x typed tuples by adding explicit `-> py::tuple` return type on the `spf` lambda.

### Changed

- **CI**: Add CentOS Stream 9 build and test jobs.

## [0.3.5] - 2026-02-08

### Fixed

- **K-Shortest Paths**: Fix off-by-one in Yen's prefix comparison and PredDAG CSR fill order. Paths visiting nodes out of numerical order (e.g., `[0,3,2]`) previously produced malformed predecessor DAGs.

## [0.3.4] - 2026-02-02

### Changed

- **Build**: Simplified version handling.

## [0.3.3] - 2026-02-02

### Fixed

- **License**: Replaced incomplete AGPLv3 LICENSE file with complete official text from GNU.

## [0.3.2] - 2025-12-12

### Fixed

- **Profiling**: Fix ODR violation that caused empty stats when profiling was enabled. Moved `profiling_enabled()` and `ProfilingStats::instance()` definitions from inline header to `profiling.cpp` to ensure a single instance when static library is linked into the Python module.

## [0.3.1] - 2025-12-08

### Added

- **Profiling**: Runtime profiling infrastructure for C++ hot paths (`shortest_paths_core`, `place_demand`, `place_on_dag`).
  - Enable via `NGRAPH_CORE_PROFILE=1` environment variable.
  - Python API: `profiling_enabled()`, `profiling_dump()`, `profiling_reset()`.
  - Minimal overhead when disabled (single static bool check per instrumented scope).
  - ~2% overhead when enabled.

### Changed

- **Build**: Default optimizations: LTO, loop unrolling, `-fno-math-errno`. Add `make install-native` for CPU-specific builds.

## [0.3.0] - 2025-12-06

### Changed

- **BREAKING**: Minimum Python version raised to 3.11 (was 3.9)

## [0.2.3] - 2025-12-06

### Changed

- **Python bindings**: `StrictMultiDiGraph.from_arrays` now requires `ext_edge_ids` so callers always supply stable external edge identifiers.
- **FlowPolicy**: construction is now config-only (via `FlowPolicyConfig`), dropping the parameter-heavy constructor.

### Fixed

- **FlowGraph**: `get_flow_path` now filters only below-`kEpsilon` noise so paths are reconstructed even when per-edge allocations are smaller than `kMinFlow`.

## [0.2.2] - 2025-12-05

### Fixed

- **Flow Placement**: EqualBalanced placement now correctly returns 0 when the shortest path has no capacity with `require_capacity=False`. Previously, flow could be incorrectly reported on partial paths that didn't reach the destination.

## [0.2.1] - 2025-12-01

### Fixed

- **Shortest Paths**: In single-path mode, ties between equal-cost paths are now broken by preferring higher bottleneck capacity. Improves flow placement when multiple equal-cost paths exist with different capacities.
- **Flow Placement**: Use epsilon threshold in `place_on_dag()` to fix placement of very small flow fractions in large fanout networks.

### Changed

- **Build**: Use `uv` build frontend for wheel builds.
- **Build**: Drop 32-bit Linux (i686) wheels.

## [0.2.0] - 2025-11-25

### Added

- **Sensitivity Analysis**: Added `shortest_path` parameter to `sensitivity_analysis()`.
  - `shortest_path=False` (default): Uses full max-flow; reports all saturated edges across all cost tiers.
  - `shortest_path=True`: Uses single-tier shortest-path flow; reports only edges used under ECMP routing.
- Python type stub documentation for `Algorithms.sensitivity_analysis()`.

## [0.1.0] - 2025-11-23

### Added

- **Core Library**: Initial release of C++ implementation for graph algorithms and flow tracking.
- **Graph Structures**:
  - `StrictMultiDiGraph`: Immutable directed multigraph using CSR (Compressed Sparse Row) adjacency.
  - `FlowGraph`: Manages flow state, per-flow edge allocations, and residual capacities.
- **Algorithms**:
  - Shortest paths (Dijkstra variant returning a DAG for ECMP; supports node/edge masking and residual-aware tie-breaking).
  - K-Shortest paths (Yen's algorithm).
  - Max-flow (Successive Shortest Path with ECMP/WCMP placement; supports capacity-aware (TE) and cost-only (IP) routing modes).
  - Sensitivity analysis (identifies bottlenecks).
- **Flow Policy**:
  - **Modeling**: Unified configuration for IP routing (cost-based ECMP) and Traffic Engineering (capacity-aware TE).
  - **Placement**: `Proportional` (WCMP) and `EqualBalanced` (ECMP) strategies.
  - **Lifecycle**: Manages demand placement, static/dynamic path selection, and re-optimization.
  - **Constraints**: Enforces limits on path cost, stretch factor, and flow counts.
- **Python Bindings**:
  - Python 3.9+ support via pybind11.
  - NumPy integration using zero-copy views where applicable.
  - Releases GIL during long-running graph algorithms.
- **Testing**:
  - Python and C++ test suites.
