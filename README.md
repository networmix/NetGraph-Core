# NetGraph-Core

NetGraph-Core is a C++ network flow engine with Python bindings. Use it to
calculate maximum flow, compare routing policies and measure link loads.

**How much spare capacity remains after a link fails?** Two data centres
connect through two points of presence (PoPs). Each directed link
below has a capacity of 100 Gb/s and a routing cost of 1. Once routes
converge, one path can carry the full 80 Gb/s from DC1 to DC2 with 20 Gb/s
to spare. A cut that takes out both exits leaves no path.

```text
 +--e0--> PoP1 --e2--+
 |                   v
DC1                 DC2
 |                   ^
 +--e1--> PoP2 --e3--+
```

## Installation

Install with Python 3.11 or later.

```bash
python -m pip install netgraph-core
```

Pip installs NumPy. If your platform has no matching wheel, building from source
requires a C++20 compiler and CMake 3.23 or later.

## Quick Start

Save this as `diamond.py` in an empty directory and run `python diamond.py`
with the same interpreter. Each capacity and traffic amount is a whole number
of units. Here `resolution=1.0` means one unit is 1 Gb/s.

```python
import netgraph_core as ngc

DC1, POP1, POP2, DC2 = range(4)
graph = ngc.Graph(
    num_nodes=4,
    edge_sources=[DC1, DC1, POP1, POP2],
    edge_destinations=[POP1, POP2, DC2, DC2],
    edge_capacity_units=[100, 100, 100, 100],
    edge_costs=[1, 1, 1, 1],
    resolution=1.0,
)

ecmp = ngc.FlowPolicyConfig(routing=ngc.ShortestPaths())
controller = ngc.FlowPolicyConfig(
    routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)
)


def report(failed_edges):
    available = graph.eligibility(excluded_edges=failed_edges)
    capacity = ngc.evaluate_demand(
        graph, DC1, DC2, ngc.EvaluationOptions(controller, eligibility=available)
    )
    demand = ngc.evaluate_demand(
        graph,
        DC1,
        DC2,
        ngc.EvaluationOptions(
            ecmp,
            eligibility=available,
            offer=80,
            outputs=ngc.OutputOptions(edge_flows=True),
        ),
    )
    first_hop_loads = demand.edge_flows[:2].tolist()
    return capacity.call_delivered, demand.call_delivered, first_hop_loads


print(report([]))  # (200, 80, [40, 40])
print(report([0]))  # (100, 80, [0, 80])
print(report([0, 1]))  # (0, 0, [0, 0])
```

Each row gives the maximum flow, how much of the 80 Gb/s demand reaches DC2,
and the loads on e0 and e1. Those are the first two edge IDs because the graph
orders these links by source, then by destination at equal cost.

Each call starts with the surviving links free. `ShortestPaths()` uses
equal-cost multipath (ECMP), which splits the intact demand evenly between the
two next hops. The default lossless admission accepts only what the selected
routes and split can carry without drops. The unrestricted `CentralizedTE`
controller with optimized source allocation and no offer computes the true
maximum flow on the surviving graph.

If the first 3 km of e0 and e1 share a duct, a cut there removes both exits
from DC1. Doubling the link capacities still leaves zero delivery. Routing
the second fibre through a separate duct leaves e1 available after the same
cut, so DC2 can receive 80 Gb/s again once routes converge.

## Next steps

- [See when a longer route raises delivery from 10 to 30 Gb/s](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#when-routing-limits-delivery).
- [Choose units, build a graph and model failures](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md).
- [Evaluate independent pairs or single-link failures](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#10-evaluators), or [share capacity between competing demands](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#7-policies).
- [Python signatures](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/python/netgraph_core/__init__.pyi) · [C++ headers](https://github.com/networmix/NetGraph-Core/tree/v0.16.0/include/netgraph/core) · [Release notes](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/CHANGELOG.md)
- [Contributing](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/CONTRIBUTING.md) · [MIT license](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/LICENSE)

Use [NetGraph](https://github.com/networmix/NetGraph/blob/v0.30.0/README.md)
to analyze a topology and failure scenarios from YAML or Python. Use
[NetLab](https://github.com/networmix/NetLab/blob/v0.12.0/README.md) to run
batches of scenarios and compare the results.
