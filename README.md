# NetGraph-Core

NetGraph-Core is a C++ library with Python bindings that calculates how much
traffic a network can carry and where that traffic goes. It works on a directed
graph whose links have a capacity and a routing cost. On that graph it finds
shortest paths and maximum flow, and it places demands over shortest paths, over
tunnels, or over routes chosen by a central controller. Traffic is counted in
whole units, so what is delivered, refused and lost always adds up exactly.

The library is the calculation engine of
[NetGraph](https://github.com/networmix/NetGraph/blob/v0.30.0/README.md). Use it
directly when your program already has the network as arrays of nodes and links.
For a topology and failures described in the YAML format of
[NetLab-Model](https://github.com/networmix/NetLab-Model/blob/v0.5.0/README.md),
use NetGraph to answer the questions in the file. To run batches of scenarios
and compare their results, use
[NetLab](https://github.com/networmix/NetLab/blob/v0.12.0/README.md).

## Installation

NetGraph-Core needs Python 3.11 or later and installs NumPy with it.

```bash
python -m pip install netgraph-core
```

Pip can install a prebuilt wheel without a C++ toolchain. If there is no wheel
for your platform, pip builds the library from source, which requires a C++20
compiler and CMake 3.23 or later.

## Quick Start

Data centres DC1 and DC2 are connected through two points of presence (PoPs), and
DC1 has to send 80 Gb/s to DC2. Each directed link below has a capacity of
100 Gb/s and a routing cost of 1.

```text
 +--e0--> PoP1 --e2--+
 |                   v
DC1                 DC2
 |                   ^
 +--e1--> PoP2 --e3--+
```

The program calculates the maximum flow from DC1 to DC2 and places the 80 Gb/s
demand, first on the whole network, then without e0, and then without both links
that leave DC1. Save it as `diamond.py` and run `python diamond.py`.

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

Each line shows the maximum flow, the part of the demand that reaches DC2, and
the loads on e0 and e1. With all links up, the network can carry 200 Gb/s and the
demand is split evenly between the two paths. When e0 fails, the other path takes
the full 80 Gb/s and still has 20 Gb/s to spare. When both links are down, DC1 has
no path to DC2 and nothing arrives.

The two calculations differ in who chooses the routes. `ShortestPaths()` forwards
as routers do after routing has converged on the remaining links: equal-cost
multipath (ECMP) divides the demand evenly between the next hops. By default a
demand is admitted only up to the amount that its routes can carry without loss.
The `CentralizedTE` controller, as configured here, may use any route and split
traffic in any proportion, so without an offer it finds the maximum flow. Every
evaluation is independent and starts with empty links.

Capacities and offers are whole numbers of units, and `resolution=1.0` makes one
unit 1 Gb/s here. If your amounts are not whole, choose a smaller power of two as
the resolution and convert them with `to_units`. Links are referred to by edge ID,
the number a link gets when the graph sorts its links by source, cost and
destination. In this example the IDs match the order of the input; in general,
`graph.input_positions()` gives the input position of each ID.

Both links that leave DC1 can fail together if their fibres share a duct and an
excavator cuts it. Doubling the capacity of every link would not help, because no
path remains. If one of the fibres runs through a separate duct, the same cut
leaves a path with room for all 80 Gb/s.

## Documentation

The [semantics reference](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md)
describes units, routing policies, results and errors, with examples that you can
run. These sections are good places to continue:

- [When routing limits delivery](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#when-routing-limits-delivery)
  compares shortest-path routing with a controller that also uses a longer route.
- [Evaluators](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#evaluators)
  cover calculations for many source and destination pairs and for the loss of each
  link in turn.
- [Policies](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#policies)
  explain how to place several demands that compete for the same capacity.
- [Failure studies](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#failure-studies)
  show how to model a failed network before its routers react, when only some of
  them react, and after routing has converged.
- [A batch of placements](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/docs/semantics.md#a-batch-of-placements)
  shows how to place the same demands under many failures in one call.

Python signatures are in the
[type stub](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/python/netgraph_core/__init__.pyi),
and the C++ API is in the
[public headers](https://github.com/networmix/NetGraph-Core/tree/v0.16.0/include/netgraph/core).
Changes between versions are listed in the
[changelog](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/CHANGELOG.md).

To build and test the library, see
[CONTRIBUTING](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/CONTRIBUTING.md).
NetGraph-Core is distributed under the
[MIT license](https://github.com/networmix/NetGraph-Core/blob/v0.16.0/LICENSE).
