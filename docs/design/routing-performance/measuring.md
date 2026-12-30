# Measuring a routing change

Use the [A/B/A tool](https://github.com/networmix/NetGraph-Core/blob/main/dev/perf/README.md#quick-start)
to compare native operations. For a claim about NetGraph or NetLab, also time the whole command
from process start to exit, because loading the model or exporting results can take most of the time
that a user sees.

## Choose a workload

Start with the call the change affects. Exercise both its common case and the
inputs that force a different path through the code.

For a small end-to-end check, run the models in the
[NetGraph test suite](https://github.com/networmix/NetGraph/tree/v0.30.0/tests).
Keep the model, questions and worker settings identical on both sides.

- `frontend/fixtures/documentation/questions.yaml` covers maximum flow, scaling and placement.
- `frontend/fixtures/documentation/failures.yaml` evaluates placement under link failures.
- `cli/mesh_readings.yaml` covers shared tunnels, reservations and failure replay.

For a performance comparison, also use a model at the target scale.

| Change | Workload | What to vary |
| --- | --- | --- |
| Search and cache | `spf.*`, `ksp.*`, `cache.*` | Target distance, ties, parallel edges, bucket width, cold and frozen caches |
| Placement and publication | A data-centre fabric with a backbone, `batch.*`, `ledger.*`, `kernel.*` | One and many sources, shared edges, reservations, ordered lists and simultaneous forwarding |
| Failure cases | Placement under link failures, `program.*`, `sens.*` | Failures outside the routes, loss of one tied path, loss of every shortest path, cases per baseline |
| Controller | All-pairs maximum flow, multiple controller demands, `maxflow.*` | Binding and nonbinding offers, cuts, rerouting and worker count |
| Tunnels | `t1.*`, `t2.*` | Setup and forwarding, exact and upper-bound counts, headroom and marked links where supported |

Include callers that share the changed code. For a consumer comparison use one
worker and the normal parallel setting. Record the actual worker count when
the application chooses it automatically.

## Prepare comparable builds

- Build the reference and candidate from separate clean source exports with the same compiler, SDK,
  target, flags and pinned build dependencies. For consumer runs, install each wheel in its own
  environment. Do not use editable builds, because they contain additional test hooks.
- Record the input, seed, masks, requested outputs, interpreter and thread
  settings. Use `netgraph_core.import_files()` to verify the loaded package
  and extension. Keep binary hashes with the measurement.
- Compare complete outputs before timing, including types, order, errors,
  ledger state and cache statistics. Exclude only the fields that hold times or identify the binary. Check that the comparison
  fails when a result is changed. For flows also check feasibility, conservation and optimality.

## Run and interpret the comparison

1. Use a quiet machine, and compare the reference with itself at each workload's scale to
   learn how large the noise is. Then run at least seven triples of reference, candidate and
   reference, each in a fresh process.
2. For each triple, the tool computes the relative change in time, `B / mean(A1, A2) - 1`,
   where `B` is the candidate time and `A1` and `A2` are the reference times. It reports the
   median change and a 95% bootstrap interval over whole triples. Investigate separate clusters
   of times for one build. Repeat a small effect with a build of the same source in a different
   link order, because the placement of the code alone can cause it.
3. If the reference drift, `median(abs(A1 / A2 - 1))`, exceeds the configured tolerance
   (default `0.03`), the time check is inconclusive. Otherwise it passes when the upper bound
   of the interval is at most the tolerance and fails when it is higher. With the default
   tolerance, an interval entirely above `0.03` indicates a slowdown of more than 3%, and
   one entirely below `-0.03` indicates a time saving of more than 3%.
4. Compare peak resident memory against `max(1.10 × reference, reference + 8 MiB)`.
   If objects outlive a call or a model, measure the memory they retain separately. The
   [protocol of the A/B/A tool](https://github.com/networmix/NetGraph-Core/blob/main/dev/perf/README.md#protocol)
   applies these rules to native rows and adds checks of digests, block length and allocator.

## Estimate the possible gain

If a phase takes fraction `f` of elapsed time, removing it entirely gives at
most `1 / (1 − f)` speedup when other costs stay fixed. A target speedup `B`
requires saving at least `1 − 1/B` of the original total after paying for the replacement.
Use the same total throughout, because a share of the time spent in Core says nothing about the
whole command unless Core's own share is known.

Calibrate timers at the worker count under test, and count overlapping calls only once when you
calculate elapsed time. Neither sampled stacks nor summed thread waits, which can exceed the
elapsed time, show which work holds up a parallel run. Report raw shares and shares corrected for
the overhead of the timers separately. If you replay calls outside the application, check that
they are the calls the application makes.
