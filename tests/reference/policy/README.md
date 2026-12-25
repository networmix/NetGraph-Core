# Policy fixture reference

[The fixture data](../../data/policy_fixtures.json) gives expected results for
sequences of ledger and policy operations. They come from the independent Python model in this
directory, which is frozen. Derive expected values by hand, and review any change of the data
together with the rule it tests. Core must never generate its own expectations.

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
[Python replay](../../py/test_flow_policy_fixtures.py) run these operations on Core and compare
results and state after each one, including rejected calls. The internal traces in the data can be
compared only in a build with the private test hooks. Without them the C++ test still checks the
other fields, and the Python replay is skipped. The source archive contains the data and the replay
tests, but not this model, so changing the data requires a checkout.

## Exporter layout

`network/` contains the arithmetic, the graphs and the searches of the model, and `policies/` the
policies and the fixtures. `export_policy_fixtures.py` loads both from fixed paths relative to the
repository. It checks that every module in its `CLOSURE` list came from the expected file and
refuses to run if anything imports Core. Always create the data with the exporter, because
`policies/run_fixtures.py` writes local snapshots instead.

## Where the reference differs from Core

The fixtures use integer amounts. The helper in `network/units.py` rounds
half up, while [Core conversion](../../../docs/semantics.md#the-conversion-exactly)
rounds down. At a resolution of 1, the helper converts 1.5 to 2 and Core
converts it to 1. Supply capacities and offers in whole units.

The frozen split program orders outgoing members by EdgeId. Core resolves
[next-hop ties](../../../docs/semantics.md#which-link-gets-the-extra-unit)
by destination node and input position. When a new case depends on that
difference, test it in [the next-hop suite](../../py/test_next_hop_order.py).

## Zero-capacity links stay in routing

The model keeps zero-capacity edges in static searches and source rosters.
`EQUAL` sends them a share they cannot carry. Capacity weighting gives
them zero weight. `flowcore.py` and `certify.py` include them in a cut when
they cross the residual boundary. Use an exclusion or a disconnected graph
to model a missing route. The zero-capacity diamond in `admission_zero_and_no_route`
has a route and reports `EXHAUSTED`. With the same positive request, an empty
roster reports `NO_ROUTE`.

## Pooled sources and the origin

The origin determines how traffic enters a demand. For `ShortestPaths` with
`EQUAL` or `WEIGHTED`, `policy.py` splits the offer equally across
sources, combines their traffic at a shared router and splits it once.
The model uses highest averages to attribute traffic and drops back to sources.

`ShortestPaths` with `OPTIMIZED` optimizes source allocation on the union of shortest
routes. `CentralizedTE` optimizes it on the allowed graph or its supplied support.
The reference has no origin selector. Use the [source allocation tests](../../py/test_source_allocation.py)
for other controller allocations.

## Programs and CentralizedTE with a support

`CentralizedTE(support=dag)` restricts the controller to walks through the supplied
graph from sources to destinations. Use it for an owner confined to a given
route. `WEIGHTED` takes weights from capacity or the residual at preparation.


The reference has no `Pinned` model. Use the [program tests](../../py/test_programs.py)
for replay, duplicate entries and separate split contexts.

## Tunnel setup

The reference covers `ledger`, `policy`, `place` and `remove`. It does not model tunnel setup,
because T1 takes whole offers and a sequence of `place` calls cannot represent it. Use the [T1 tests](../../py/test_distributed_te.py)
for setup, status and forwarding, [ledger projections](../../py/test_ledger_projections.py)
for holds, and [ledger tests](../../py/test_flow_ledger.py) for copy, reset and
orphaned records.
