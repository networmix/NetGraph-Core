# Reusing shortest-path programs after failures

NetGraph could reuse routes from a failure-free baseline when the same
demands run under many failure masks. Reuse saves a search and part of
program construction if every surviving source keeps its shortest distance.
[The roadmap](../../roadmap.md#deferred) tracks the proposal.

## Proposed API

None of the calls in this section exists yet.

1. `capture = ShortestPathsReuse(policies)` captures installed programs
   from a nonempty sequence on one ledger with the same effective `Eligibility`.
   The capture owns immutable graph and route data, so callers can remove
   the original policies.
2. `capture.prepare(mask)` returns one `ShortestPathsPreparation` or `None`
   per policy in input order. Re-enabling a baseline exclusion gives all
   `None`. A failed call leaves the capture and ledger unchanged.
3. `FlowPolicy(..., preparation=hint)` checks the graph, effective mask,
   endpoints and resolved configuration before using the hint. `None` selects
   ordinary construction. A supplied cache keeps its usual lookup
   and statistics, including misses in frozen mode.

## When a program can be reused

The first implementation should be limited to lossless `ShortestPaths` with equal source and route
allocation, `FEWER_HOPS`, and multipath and parallel edges enabled. Other configurations get `None`.
If only one parallel link is kept, for instance, the baseline does not contain the link that a
fresh search would select after that one fails.

Deleting edges cannot shorten a route. A surviving source keeps its distance
exactly when it still reaches an allowed destination along the original
shortest paths. Remove failed elements, prune branches without a destination
and keep only branches reachable from surviving sources. If any surviving
source loses every shortest path, recompute that demand. The positions of the sources have to be rebuilt, the order of next hops
preserved, and the change flags must equal those of a fresh computation, even for an empty roster.

Only the routes can be reused. The traffic has to be placed again in every case, because
delivery can change while the distance does not: with an offer of 20 on two parallel links of cost 1
and capacity 10, losing one link cuts delivery from 20 to 10. Demands placed earlier can also move
onto the links of a later one.

## Open decisions and recommendations

- **Adoption.** Offer reuse as an opt-in only if one capture lifetime improves
  a full [failure study](measuring.md#choose-a-workload) at eight workers without a slowdown at one.
- **Lifetime.** Start with one capture per placement question. For reuse across
  questions, define when to release the capture and measure retained memory.
- **Mixed policies.** Compare effective masks, since a support can make two policies with the same
  input mask incompatible. If this rule is documented, the capture need not keep a mask per policy.
- **Failure handling.** A preparation that fails must change nothing, so that it can be repeated.
  This includes a `MemoryError` while its result is built.
- **Python construction.** Document the existing [pybind11 allocation limit](../../semantics.md#failures-threads-and-lifetimes)
  for the capture constructor. A separate factory would need its own safety argument.
- **Diagnostics.** The new keyword will appear in the type errors of `FlowPolicy`. Avoiding that
  change is no reason for a second API.

## What changes in NetGraph

For a placement question that recomputes routes after failures, compare
the cost of capturing a failure-free baseline with the cost of computing
each case independently. Capture the policies before removing them. Pass
a hint for each policy in each case. Include the extra baseline in the
measurement when the question would otherwise skip it.

[Measure](measuring.md) the complete command including the extra baseline,
mask checks, pruning and release. Vary cases per capture, include small graphs
where preparation can cost more than a search, and check unchanged calls with
reuse off, especially the `concurrency.delivered` row.
