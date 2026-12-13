# Reusing shortest-path programs after failures

NetGraph could reuse routes from a failure-free baseline when the same
demands run under many failure masks. Reuse saves a search and part of
program construction if every surviving source keeps its shortest distance.
[The roadmap](../../roadmap.md#deferred) tracks the proposal.

## Proposed API

The following calls describe the proposed interface. They are unavailable in the current package.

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

Limit the first implementation to lossless `ShortestPaths` with equal source
and route allocation, `FEWER_HOPS`, multipath and parallel edges enabled.
Other configurations get `None`. Keeping only one parallel link, for instance,
can hide the very link a fresh search would select after a failure.

Deleting edges cannot shorten a route. A surviving source keeps its distance
exactly when it still reaches an allowed destination along the original
shortest paths. Remove failed elements, prune branches without a destination
and keep only branches reachable from surviving sources. If any surviving
source loses every shortest path, recompute that demand. Rebuild source
positions, preserve next-hop order and match fresh change flags even for an
empty roster.

Always place traffic again on the case ledger. Consider two parallel links of cost 1 and
capacity 10 each with an offer of 20. Losing one leaves the distance unchanged but
cuts delivery from 20 to 10. Earlier demands can also move onto a later
demand's links.

## Open decisions and recommendations

- **Adoption.** Offer reuse as an opt-in only if one capture lifetime improves
  the whole [DC-BB workload](measuring.md#choose-a-workload) at eight workers without a slowdown at one.
- **Lifetime.** Start with one capture per workflow step for clear ownership.
  Compare reuse across steps only with an explicit release point and a check
  of memory retained across scenarios.
- **Mixed policies.** Compare effective masks. A support restriction can make
  two policies with the same input mask incompatible. Document this rule to
  avoid retaining an extra mask per policy.
- **Failure handling.** Make preparation atomic and retryable. Include its
  result construction in the checked allocation paths to support retries after `MemoryError`.
- **Python construction.** Document the existing [pybind11 allocation limit](../../semantics.md#8-failures-threads-and-lifetimes)
  for the capture constructor. A separate factory would need its own safety argument.
- **Diagnostics.** Accept the added keyword in generated `FlowPolicy` type
  errors. Keeping a diagnostic unchanged alone does not justify a second API.

## What changes in NetGraph

For ordered, converged placements, compute the baseline before scheduling
failure cases, capture the policies before removing them and pass a hint for
each case and policy. This changes converged-only runs that otherwise skip the
baseline. With reuse disabled, continue to skip that baseline. A process
pool serving several scenarios must release captures at the chosen boundary.

[Measure](measuring.md) the complete command including the extra baseline,
mask checks, pruning and release. Vary cases per capture, include small graphs
where preparation can cost more than a search, and check unchanged calls with
reuse off, especially `concurrency.delivered`.
