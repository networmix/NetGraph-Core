# NetGraph-Core

NetGraph-Core is a C++ library with Python bindings for network flow analysis.
Use it to compare routing policies, find the maximum flow between sets of nodes
or measure how much traffic a link failure would disrupt.

## Installation

With Python 3.11 or later, run

```bash
python -m pip install netgraph-core
```

Pip installs NumPy. If your platform has no matching wheel, building from source
requires a C++20 compiler and CMake 3.23 or later.

## Quick Start

How much can A send to C? The direct link carries 10 Gbit/s. A second route
via B carries 20 Gbit/s. Each directed link costs 1, so only the direct route
is a shortest path.

```python
import netgraph_core as ngc

A, B, C = 0, 1, 2
graph = ngc.Graph(
    num_nodes=3,
    edge_sources=[A, A, B],
    edge_destinations=[C, B, C],
    edge_capacity_units=[10, 20, 20],
    edge_costs=[1, 1, 1],
    resolution=1.0,  # 1 Gbit/s per unit. Capacities are already in units.
)

def capacity(routing):
    config = ngc.FlowPolicyConfig(routing=routing)
    options = ngc.EvaluationOptions(config)
    return ngc.evaluate_demand(graph, A, C, options).call_delivered

controller = ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)
print(capacity(ngc.ShortestPaths()))  # 10
print(capacity(controller))  # 30
```

Each call starts with all links free. Without an offer, the default lossless
policy admits as much traffic as its routes allow. The controller can use both
routes, filling both links out of A. Their combined capacity of 30 Gbit/s is
the maximum possible flow.

## Next steps

- [Choose units, build a graph and model failures](https://github.com/networmix/NetGraph-Core/blob/v0.14.0/docs/semantics.md)
- [Share capacity between demands](https://github.com/networmix/NetGraph-Core/blob/v0.14.0/docs/semantics.md#7-policies) or [evaluate independent pairs](https://github.com/networmix/NetGraph-Core/blob/v0.14.0/docs/semantics.md#10-evaluators)
- [Python signatures](https://github.com/networmix/NetGraph-Core/blob/v0.14.0/python/netgraph_core/__init__.pyi) · [C++ headers](https://github.com/networmix/NetGraph-Core/tree/v0.14.0/include/netgraph/core) · [Release notes](https://github.com/networmix/NetGraph-Core/blob/v0.14.0/CHANGELOG.md)
- [Contributing](https://github.com/networmix/NetGraph-Core/blob/v0.14.0/CONTRIBUTING.md) · [MIT license](https://github.com/networmix/NetGraph-Core/blob/v0.14.0/LICENSE)

Use the [NetGraph CLI](https://github.com/networmix/NetGraph/blob/v0.28.0/docs/reference/cli.md)
to run NetLab-Model files and save the answers.
