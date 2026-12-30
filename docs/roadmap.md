# Roadmap

This page is for maintainers. It is the product's rolling roadmap and the only place that records planned and
deferred work and its state. The user documentation describes what the product does today; nothing on this page is
available until its row says so.

## Status values

**Contract**

- `pending`: the item needs a reviewed design before work starts; the link names the current source.
- `ready`: the linked design holds a reviewed contract for the item.
- `not needed`: the Work cell states the change completely.
- `—`: delivered before this roadmap; the code and user documentation define the behaviour.

**Implementation**

- `planned`: none of the item is in the product.
- `partly implemented`: part of it is; the evidence names which part.
- `implemented`: the item is in the product.

## Maintaining the roadmap

- One row per planned item. IDs never change and are never reused; a split gets new IDs and the old one leaves the
  table. A need in another repository is written `<repository>:<ID>`.
- A row changes in the commit that changes its item: its scope, its needs, its contract or its implementation. Its
  evidence names in-repository witnesses (tests, documents, reports); a row never names the commit that changes it.
- An implemented row may leave the table once a release has shipped it and no row needs it; the repository's changelog
  or its dated history reports keep it.
- Status words live only on this page. Designs state requirements; the changelog or the dated history reports say what
  shipped. When this page and a design disagree on order or needs, this page wins; on behaviour, the design wins.
- The page records product facts, not how the work is run: an effort's plans, reviews and CI results stay in its own
  records.
- An item moves from Deferred to Planned on the maintainer's decision, and gets its ID then.

## Planned

Nothing is scheduled yet.

| ID | Work | Needs | Contract | Implementation | Evidence |
|---|---|---|---|---|---|

## Deferred

Not scheduled. One entry per item: what it is, and why it is not scheduled or what would make it worth doing.

- **Per-call losses at a router without a weight** — `PlacementResult.call_source_drops`
  counts only units lost at a source. If the next hops of a router further along all have an
  `EXPLICIT` weight of 0, the units lost there appear in `source_drops` and in the total
  `call_undelivered`, but no `call_` field gives them a cause. For example, node 0 has edges to
  nodes 1 and 2, both lead to node 3, every capacity is 10, and the weights are 1 except for 0
  on the edge 1 -> 3. A `LOSSY` `place(8)` from 0 to 3 reports `call_delivered` 4,
  `call_undelivered` 4, `call_source_drops` 0 and no `call_edge_drops`, while `source_drops`
  is 4. Counting these units in `call_source_drops` would change what the field means, and a
  new field would extend the result, so either belongs in a release that may change the API.
- **Batch allocation across LSP exits** — If a claim may use LSP sets to different destinations,
  `place_priority` chooses between these exits one traffic unit at a time. In a four-node example
  with a million units per exit, version 0.16.0 took about 0.6 seconds for the claim alone and
  2.5 seconds beside a claim over shortest paths. Time grew linearly with the offer, making
  offers of 2⁵⁸ units impractical. Before batching turns, establish when the exit choice can be
  predicted without changing grant order, tie breaks or replay.
- **Unexplained macOS CI cancellation** — If unit or ThreadSanitizer jobs stop without useful
  logs, retain runner diagnostics to distinguish cancellation from test failure.
- **Daemon finalization crash** — A product fix needs a reproducible shutdown failure.
  If `test_daemon_exit_releases_native_resources` crashes on macOS with Python 3.12,
  retain the native thread stack and interpreter crash report.
- **libc++ hot-loop growth** — Profile per-element vector growth under different stack
  layouts. Change a hot loop only if page aliasing causes a measurable stall.
- **Offline Core setup** — `.superset/workspace.sh setup` downloads the Python tools, and a build
  that does not find pybind11 or googletest downloads their source. To set up a worktree and run
  the native checks offline, cache wheels of the versions in `.github/ci-constraints.txt` and
  both sources, and install from this cache.
- **GIL-build skip-guard control** — On a build with the GIL, `dev/pytest_guard.py on` must
  reject every skip, including one with the reason `GIL-proof-only`. No case in
  `dev/test_pytest_guard.py` covers this: its tests still pass if the guard allows the tests of
  `GIL_PROOF_SKIPS` to skip on every build. Add the case when the file next changes. The
  free-threaded build is covered.
- **One-allocation leak control** — Add a case with one tracked allocation left live to
  `tests/py/test_native_allocation.py` to catch a leak threshold relaxed from zero to one.
- **Small native fixed costs** — Profile short searches with and without residuals, path
  resolution and capacity-weighted placement when application profiles show their overhead matters.
- **Free-threaded allocation fault flake** — On Linux with free-threaded Python 3.14,
  `test_native_allocation_failure_raises_and_changes_nothing[spf.full]` was seen to report ten
  live allocations after a failed call, where it expects none. The cause is unknown. The hook in
  `bindings/python/hooks.cpp` counts only the calling thread, so allocations of other threads do
  not explain it. The test already accepts that a call can need one allocation more or less when
  pybind11 grows its instance registry, but that does not explain ten live ones. If it happens
  again, keep the JSON rows of the child process and find what stayed allocated before
  attributing the result to Core.
- **C++ tests once per system** — `make check-ci` builds and runs the C++ suite with hooks on and
  off in every Python job on Linux and macOS, although only the Python suite depends on the
  interpreter. Windows has one separate C++ job. When runner queues delay development, do the
  same for the other systems.
- **Coverage on demand** — `.github/workflows/tests.yml` runs `make cov` for every pull request.
  Schedule it or run it on demand if it delays CI and coverage drops do not need to block merges.
- **Ordered publication reuses its totals** — An ordered `apply_actions` list keeps running
  totals of carried and reserved units, and publication then adds up the same changes again.
  Passing the final totals on would save two passes. Each policy occurs at most once, so the
  totals already include each replacement exactly once. Preserve first-touch error order, check
  feasibility and swap only after the last operation that can fail. NetGraph 0.30 does not call
  `apply_actions`, so this waits for an application that places long lists with it. Require a
  gain for its whole command on a data-centre fabric with a backbone at one worker, and no
  slowdown at eight or in single calls, which share the publication code. Include one-owner
  lists, failures, retries and T1 holds.
- **Baseline route-program reuse (opt-in)** — [Capture a baseline and prune its routes](design/routing-performance/baseline-reuse.md)
  when failures leave surviving source distances unchanged. Within one call and without
  admission, `place_cases` already reuses the ECMP routes of its first case for demands whose
  routes a failure does not touch, if that case has no failures, reduced capacities or marks.
  The proposal covers lossless placement and also routes that lose some of their branches.
  Decide who owns the capture, how long it lives and how NetGraph schedules the baseline before
  adopting the API.
- **Pop-order sentence in `search.hpp`** — If a faster queue changes the order among
  equally distant nodes, update the guarantee in `include/netgraph/core/search.hpp`.
  State that order among equal distances is unspecified. Keep every tied route and
  the public path order.
- **Max-flow batch store** — NetGraph can repeat identical `evaluate_pairs` batches across
  capacity analyses. Scope reuse to one run and compare the whole command, including
  retention and copying costs, at one and eight workers.
- **Max-flow pair reduction (opt-in)** — On symmetric graphs, derive the reverse result
  only for the fields NetGraph exports. Require matching capacities, costs, masks and
  offers for unrestricted optimized flow without marks. Derive a requested reverse cut
  at maximum flow by finding the vertices that can reach the sink in the final residual.
  Take the reverse partners of eligible edges entering that set.
  Return `[]` for an empty roster with a requested cut and `None` for an unrequested
  cut or an offer below maximum. [Full results](design/routing-performance/README.md#controllers-and-failures)
  still need direction-specific paths.
- **Sink stop in controller solves** — For ordinary solves from zero, stop residual
  Dijkstra at the sink and raise unsettled potentials by the sink distance. Verify
  nonnegative reduced costs, tied augmentations, curves and cuts. Compare complete
  runs on a Clos network with a backbone at one worker and the normal parallel setting.
  Edge sensitivity reuses the final potentials. On the last unsuccessful search,
  skip the update or raise unreached vertices' potentials by the largest reached distance.
  Updating only reached vertices can leave negative reduced costs on arcs entering them.
- **A\* spur searches for `ksp`** — When a workload makes repeated `ksp` calls, reuse one
  reverse search per call as a potential. NetGraph 0.30 does not call `ksp`. Use strict cost
  bounds to preserve ties. Restrict the canonical suffix shortcut to `FEWER_HOPS` and check the
  whole suffix against the spur's exclusions.
- **Static potential for tunnel setup** — When T1 setup dominates a workload, reuse a
  reverse-distance potential across its attempts. Track unreachable nodes separately
  per request width. Exhaust the search before reporting insufficient bandwidth so a
  route above the cost ceiling keeps its distinct status.
- **One native call per failure batch** — [`place_cases`](semantics.md#a-batch-of-placements) takes
  flows with one source and one destination in three forms:
  - LSPs of a controller (`CentralizedTE` with a tunnel count) without admission, without
    `support`, source weights or a `last_resort` mask of their own;
  - ECMP over all shortest paths, without admission;
  - controlled TE: `CentralizedTE` with optimized sources and admission, without a tunnel count
    or restrictions on its routes. Then every priority of the batch must have this form, and no
    case may mark last-resort edges.

  One priority cannot mix LSPs and ECMP. All other placements need separate calls of
  `place_priority` or `FlowPolicy` for each failure, for example demands with several sources or
  destinations, `DistributedTE`, `Pinned` routing, weighted splits, and LSPs or shortest paths
  with admission. A case can take capacity away but not add any or change costs. The call places
  the offers once and has no search for the largest scale. NetGraph's `max_scale` uses it for
  single trials with ECMP, but with controlled admission it still places each trial and each
  failure separately. Before covering another form, measure the whole command, including mask
  conversion, demands and results. Of what remains, only the part spent outside the solver can
  be saved without changing the solver.
- **Failure case in internal errors of a batch** — `place_cases` names the case if its input is
  invalid (`case 1: invalid failed node`) and lists cases whose losses do not settle in
  `failures`. An internal error, such as `ECMP forwarding exceeds remaining service`, or a lack
  of memory that stops a task reaches the caller without the case, because `run_tasks` rethrows
  the exception of the failed task with the lowest index as it is. No input is known that
  raises such an internal error. If one appears in a report, add the case index to the text for
  `std::logic_error` and keep the exception types.
- **Reuse controlled TE results across identical network planes** — If a network consists of
  separate parts, `place_cases` can solve each part once per distinct failure. It does so for two
  or more cases and two or more parts with traffic, if the batch has no ECMP, no last-resort
  marks and no request for paths, and its LSPs have fixed tunnel counts. Identical parts then
  share results for LSPs, but not for controlled TE. In a trial build with sharing enabled there
  too, 109 of 364 random batches used it, and every answer equalled that of separate placements.
  The links and flows of identical parts had the same order. The trial did not measure how much
  work this saves. Before enabling it, prove that matching parts with the same failures and
  remaining capacities keep every priority turn and tie break, including those decided by input
  position. Then compare complete results, including loads, loss causes and path costs, also with
  reordered links or flows. It is worth doing for studies of networks with several equal planes.
- **Other unknown performance leads** — Use [workload measurements](design/routing-performance/measuring.md)
  to decide whether to reduce support construction or admission sweeps, return fewer
  failure fields, reuse workers, offer columnar results outside `place_cases`, specialize search
  queues or speed up exact weighted splits. Preserve integer ties and account for setup,
  output and retained memory.
- **Exact proportional shares inside loss cycles** — `LOSSY` forwarding divides whole units. If
  edges that drop traffic depend on each other in a cycle, there can be several steady states or
  none. The rounds then pick one by their procedure, or raise `ForwardingConvergenceError`. With
  exact proportional shares, fixed paths and fixed splits, one priority has exactly one steady
  state, and it does not depend on tie breaks or names. It would change amounts that are whole
  units today, and shares of a unit would reach later splits, lower priorities and thresholds such
  as no loss at all. For example, two demands of 1 that cross two edges of 1 in opposite orders
  deliver 1 and 0 now and would deliver (3 - √5)/2 each. The cost of a reliable solver is unknown:
  repeated substitution can alternate between two states although a single solution exists. Start
  with a solver that has an error bound, and rules for rounding that keep each flow whole.
