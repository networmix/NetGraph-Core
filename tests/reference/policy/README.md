# Policy fixture reference

[The fixture data](../../data/policy_fixtures.json) gives expected results for
sequences of ledger and policy operations. The independent Python model in this
directory is frozen. Derive expected values by hand and review any data change
together with the rule it tests. Never use Core to generate its own expectations.

## Reproduce and check

From the repository root, use Python 3.11 or later with the standard library.

```bash
python3 -I -B tests/reference/policy/export_policy_fixtures.py --check
```

`make check-ci` runs this byte comparison. Success prints `policy fixture data: identical`.
A mismatch prints `policy fixture data: DIFFERS` and exits with status 1.
Use `--out` with a new path to inspect the generated JSON. Running the exporter
without either option overwrites the tracked file.

The [C++ replay](../../cpp/flow_policy_fixture_tests.cpp) and
[Python replay](../../py/test_flow_policy_fixtures.py) translate the reference
labels to Core names. They compare results and state after each operation,
including rejected calls. Traces require test hooks. Without hooks the C++ test
still checks the other fields and the Python replay skips. The source archive
contains the data and replay tests. Updating the reference requires a checkout.

## Exporter layout

The frozen model copies two directories from the independent reference.
`prototypes/p1_amount/` maps to `p1_amount/` for arithmetic, graphs and search.
`prototypes/p2_transaction/` maps to `p2_transaction/` for policies and fixtures.

| Files that differ from the originals | Reason |
| --- | --- |
| `p1_amount/search.py`, `kernels.py`, `flowcore.py`, `certify.py` | [Zero-capacity edges](#zero-capacity-links-stay-in-routing) participate in routing and cuts. Search and kernel helpers cover the pooled model. |
| `p1_amount/ledger.py` | A record stores its source's allocation. The policy owns the kernel selection. |
| `p1_amount/units.py` | The reference omits the per-call flow creation limit of [`CapacityAware`](#t1-replaces-capacityaware). |
| `p2_transaction/policy.py`, `fixtures.py` | The policies and hand-derived cases use [pooled sources](#pooled-sources-and-the-origin) and [programs](#programs-and-global-with-a-support). |
| `export_policy_fixtures.py` | The exporter uses the local layout and serializes the configuration, result, trace and state for the operations covered here. |

`equivalence/export_policy_fixtures.py` maps to `export_policy_fixtures.py` here.
It locates the repository three
levels above this directory and loads `p2_transaction` directly.
`_p1.py` adds the sibling `p1_amount`. The exporter removes its own directory
from the import path to avoid shadowing `recorder.py`, verifies the exact
file for every module in `CLOSURE` and rejects any import of Core.
Use the exporter, which calls `run_one`, to avoid writing local snapshots.

Keep the JSON `source` field intact. It identifies the original exporter and
is part of the byte comparison. For the original paths and SHA-256 pairs,
use `git log -p -G '^\| Copy .*sha256' -- tests/reference/policy/README.md`.

## Where the reference differs from Core

The fixtures use integer amounts. The helper in `p1_amount/units.py` rounds
half up, while [Core conversion](../../../docs/semantics.md#the-conversion-exactly)
rounds down. At a resolution of 1, the helper converts 1.5 to 2 and Core
converts it to 1. Supply capacities and offers in whole units.

The frozen split program orders outgoing members by EdgeId. Core resolves
[next-hop ties](../../../docs/semantics.md#which-link-gets-the-extra-unit)
by destination node and input position. When a new case depends on that
difference, test it in [the next-hop suite](../../py/test_next_hop_order.py).

## Zero-capacity links stay in routing

The copy keeps zero-capacity edges in static searches and source rosters.
`EqualBalanced` sends them a share they cannot carry. Capacity weighting gives
them zero weight. `flowcore.py` and `certify.py` include them in a cut when
they cross the residual boundary. Use an exclusion or a disconnected graph
to model a missing route. The zero-capacity diamond in `admission_zero_and_no_route`
has a route and reports `EXHAUSTED`. An empty roster reports `NO_ROUTE`.

## Pooled sources and the origin

The origin determines how traffic enters a demand. For `CostOnly` with
`EqualBalanced` or `Weighted`, `policy.py` splits the offer equally across
sources, combines their traffic at a shared router and splits it once.
The model uses highest averages to attribute traffic and drops back to sources.

`CostOnly` with `MaxFlow` optimizes source allocation on the union of shortest
routes. `Global` optimizes it on the allowed graph or its supplied support.
The reference has no origin selector. Use the [source allocation tests](../../py/test_source_allocation.py)
for other controller allocations.

## Programs and Global with a support

`Global(support=dag)` restricts the controller to walks through the supplied
graph from sources to destinations. Use it for an owner confined to a given
route. `Weighted` takes weights from capacity or the residual at preparation.
Change flags compare routes and weights across programs. Records identify the routes and amounts needed to check the split.

The reference has no `Pinned` model. Use the [program tests](../../py/test_programs.py)
for replay, duplicate entries and separate split contexts.

## T1 replaces CapacityAware

The reference covers `ledger`, `policy`, `place` and `remove`. It omits the
per-source flow creation, growth and reoptimization rules of `CapacityAware`.
T1 sets up fixed tunnel requests and uses whole offers. A `place` sequence
cannot represent this operation. Use the [T1 tests](../../py/test_distributed_te.py)
for setup, status and forwarding, [ledger projections](../../py/test_ledger_projections.py)
for holds, and [ledger tests](../../py/test_flow_ledger.py) for copy, reset and
orphaned records.
