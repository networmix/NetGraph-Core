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
  `EXPLICIT` weight of 0, the units lost there appear in `source_drops` but in no `call_` loss
  field, so `call_delivered`, `call_edge_drops` and `call_source_drops` do not add up to the
  offer. For example, node 0 has edges to nodes 1 and 2, both lead to node 3, every capacity
  is 10, and the weights are 1 except for 0 on the edge 1 -> 3. A `LOSSY` `place(8)` from 0 to
  3 reports `call_delivered` 4, `call_source_drops` 0 and no `call_edge_drops`, while
  `source_drops` is 4. Counting these units in `call_source_drops` would change what the field
  means, and a new field would extend the result, so either belongs in a release that may
  change the API.
- **Batch allocation across LSP exits** — `place_priority` can choose between two LSP exits
  one traffic unit at a time. In a four-node example with a million units per exit, placement
  took about 2 seconds alone and 4 seconds alongside a shortest-path claim. Time grew linearly
  with the offer, making offers of 2⁵⁸ units impractical. Before batching turns, establish when
  the exit choice can be predicted without changing grant order, tie breaks or replay.
- **Unexplained macOS CI cancellation** — If unit or ThreadSanitizer jobs stop without useful
  logs, retain runner diagnostics to distinguish cancellation from test failure.
- **Daemon finalization crash** — A product fix needs a reproducible shutdown failure.
  If `test_daemon_exit_releases_native_resources` crashes on macOS with Python 3.12,
  retain the native thread stack and interpreter crash report.
- **libc++ hot-loop growth** — Profile per-element vector growth under different stack
  layouts. Change a hot loop only if page aliasing causes a measurable stall.
- **Offline Core setup** — Let `.superset/workspace.sh setup` cache the wheels pinned by CI
  and the pybind11 and googletest inputs needed to run native checks offline.
- **GIL-build skip-guard control** — When updating `dev/test_pytest_guard.py`, check that
  a GIL-enabled build rejects a `GIL-proof-only` skip and a free-threaded build accepts it.
- **One-allocation leak control** — Add a case with one tracked allocation left live to
  `tests/py/test_native_allocation.py` to catch a leak threshold relaxed from zero to one.
- **Small native fixed costs** — Profile short searches with and without residuals, path
  resolution and capacity-weighted placement when application profiles show their overhead matters.
- **Free-threaded allocation fault flake** — On Linux with free-threaded Python 3.14,
  `test_native_allocation_failure_raises_and_changes_nothing[spf.full]` can intermittently
  report ten live allocations. Check for concurrent allocations during fault tracking and
  make the test deterministic before attributing the result to Core.
- **C++ tests once per system** — When runner queues delay development, run the C++ suite
  with hooks on and off once per system. Only the Python suite needs the interpreter matrix.
- **Coverage on demand** — Schedule `make cov` or run it on demand if it delays CI and
  coverage drops do not need to block merges.
- **Ordered publication reuses its totals** — Pass the final carried and reserved totals
  from an ordered `apply_actions` list to publication to save two passes. Each policy occurs
  at most once, so the totals already include each replacement exactly once. Preserve
  first-touch error order, check feasibility and swap only after the last operation that
  can fail. Require a whole-command gain on a data-centre fabric with a backbone
  at one worker and no slowdown at eight or on shared publication paths. Include
  one-owner lists, failures, retries and T1 holds.
- **Baseline route-program reuse (opt-in)** — [Capture a baseline and prune its routes](design/routing-performance/baseline-reuse.md)
  when failures leave surviving source distances unchanged. Decide who owns the capture,
  how long it lives and how NetGraph schedules the baseline before adopting the API.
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
  reverse search per call as a potential. Use strict cost bounds to preserve ties.
  Restrict the canonical suffix shortcut to `FEWER_HOPS` and check the whole suffix
  against the spur's exclusions.
- **Static potential for tunnel setup** — When T1 setup dominates a workload, reuse a
  reverse-distance potential across its attempts. Track unreachable nodes separately
  per request width. Exhaust the search before reporting insufficient bandwidth so a
  route above the cost ceiling keeps its distinct status.
- **One native call per failure batch** — `place_cases` covers single-ended controller
  LSPs and plain ECMP without admission, and single-pair TE with controlled admission.
  Batches of T2 tunnels can share a bounded table of distances for directed searches and
  strict cost bounds. Measure other policies with mask conversion, demands and results
  included before moving more of NetGraph's case loop into Core.
- **Reuse controlled TE results across identical network planes** — With link and flow
  order preserved, enabling reuse produced no differences across 400 questions. The
  number of results actually reused was not measured. Before enabling reuse in
  `place_cases`, prove that matching planes with the same failures and remaining
  capacities preserves every priority turn and tie break, including those decided by
  input position. Count reuse and compare complete results, including loads, loss
  causes and path costs. Include cases with reordered links or flows.
- **Other unknown performance leads** — Use [workload measurements](design/routing-performance/measuring.md)
  to decide whether to reduce support construction or admission sweeps, return fewer
  failure fields, reuse workers, offer columnar results, specialize search queues,
  size tunnels by cut steps or speed up exact weighted splits. Preserve integer ties
  and account for setup, output and retained memory.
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
