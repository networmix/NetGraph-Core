# Measuring a routing change

Use the [A/B/A tool](../../../dev/perf/README.md#quick-start) to compare native
operations. For a claim about NetGraph or NetLab, also time the whole command
from process start to exit. Loading the scenario or exporting results can
dominate the time a user sees.

## Choose a workload

Start with the call the change affects. Exercise both its common case and the
inputs that force a different path through the code.

Use the following inputs from the [NetGraph `v0.27.0` source tree](https://github.com/networmix/NetGraph/tree/v0.27.0).
Keep the scenario and worker settings identical on both sides.

- **DC-BB** — Decompress `docs/design/perf-0.24-vs-0.26/inputs/dcbb96-0.26.0.yml.gz`.
  The 96-pod fabric and backbone carry two lossless ECMP demands. The workflow
  evaluates 2,460 distinct placement cases with eight workers by default.
- **NSFNET** — Use `scenarios/nsfnet.yaml` for all-pairs maximum flow.
- **`backbone_clos`** — Use `scenarios/backbone_clos.yml` for six controller-placed demands.

| Change | Workload | What to vary |
| --- | --- | --- |
| Search and cache | `spf.*`, `ksp.*`, `cache.*` | Target distance, ties, parallel edges, bucket width, cold and frozen caches |
| Placement and publication | Data-centre fabric with a backbone (DC-BB), `batch.*`, `ledger.*`, `kernel.*` | One and many sources, shared edges, reservations, ordered lists and simultaneous forwarding |
| Failure cases | DC-BB, `program.*`, `sens.*` | Failures outside the routes, loss of one tied path, loss of every shortest path, cases per baseline |
| Controller | NSFNET all-pairs flow, `backbone_clos`, `maxflow.*` | Binding and nonbinding offers, cuts, rerouting and worker count |
| Tunnels | `t1.*`, `t2.*` | Setup and forwarding, exact and upper-bound counts, headroom and marked links where supported |

Include callers that share the changed code. For a consumer comparison use one
worker and the normal parallel setting. Record the actual worker count when
the application chooses it automatically.

## Prepare comparable builds

- Build the reference and candidate from separate clean source exports. Use
  the same compiler, SDK, target, flags and pinned build dependencies. For
  consumer runs install each non-editable wheel in its own environment.
  Editable builds enable additional test hooks.
- Record the input, seed, masks, requested outputs, interpreter and thread
  settings. Use `netgraph_core.import_files()` to verify the loaded package
  and extension. Keep binary hashes with the measurement.
- Compare complete outputs before timing, including types, order, errors,
  ledger state and cache statistics. Exclude only declared timing and binary
  identity fields. Check that changing a result fails the comparison.
  For flows also check feasibility, conservation and optimality.

## Run and interpret the comparison

1. Use a quiet machine. Compare the reference with itself at each workload's
   scale to establish noise. Repeat the reference, candidate, reference sequence
   in fresh processes for at least seven triples.
2. Divide each candidate time by the mean of its two surrounding reference
   times. Report the median ratio and a 95% bootstrap interval over whole
   triples. Treat median absolute reference drift (`median(abs(A1/A2 − 1))`)
   above 3% as inconclusive. Here `A1` and `A2` are the two reference times.
   Investigate separate clusters and repeat small effects with a same-source
   build in a different link order to check for code placement effects.
   Link order alone can move some timings by about 10%. For `kernel.lossy.clos`,
   `kernel.eb.clos` and `kernel.weighted.clos` the shift can be 3–5%. Compare
   these rows against a same-source layout control before attributing a change
   to the code.
3. At a 3% tolerance, an upper bound below 0.97 shows a gain beyond noise.
   A lower bound above 1.03 shows a slowdown. An upper bound at most 1.03
   clears the slowdown check. An interval crossing 1.03 leaves that check open.
4. Compare peak resident memory against `max(1.10 × reference, reference + 8 MiB)`.
   Measure retained memory separately when objects survive calls or scenarios.
   For native rows follow the full [tool protocol](../../../dev/perf/README.md#protocol),
   including its digest, block length and allocator checks.

## Estimate the possible gain

If a phase takes fraction `f` of elapsed time, removing it entirely gives at
most `1 / (1 − f)` speedup when other costs stay fixed. A target speedup `B`
requires saving at least `1 − 1/B` of the original total after paying for the replacement.
Use the same denominator throughout. A share of Core time and a share of the
whole command answer different questions.

Calibrate timers at the worker count under test. Count overlapping call intervals
once for elapsed time. Sampled stacks describe where samples landed. Summed
thread waits can exceed wall time. Neither establishes the parallel critical
path. Report raw and overhead-corrected shares separately and validate any
replay against the application's own calls.
