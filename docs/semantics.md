# NetGraph-Core semantics

This page is the reference for what NetGraph-Core calculates: units and graphs, routing policies,
their results, and errors. For installation and a first calculation, start with the
[README](../README.md#installation).

The page begins with the network model and with calculations that each start from an empty network,
including link failures. It then covers demands that share capacity, tunnels and priorities. The
order in which arguments are checked, the error texts and the size limits come last, because they
matter only when a call is refused.

| Question | Where to look |
| --- | --- |
| How do I represent a link and its bandwidth? | [Units](#units), [the graph](#the-graph), [eligibility](#eligibility) |
| How much can I send, and what does each link failure cost? | [Evaluators](#evaluators) |
| Which routes can traffic take? | [Search](#search), [routing policies](#routing-policies) |
| How is traffic split, admitted or lost? | [Splitting and admission](#splitting-and-admission), [the result](#the-result) |
| What happens after a failure, before and after routing converges? | [Failure studies](#failure-studies) |
| How do I place the same demands under many failures? | [A batch of placements](#a-batch-of-placements) |
| How do demands share links? | [Shared capacity](#shared-capacity), [several demands at once](#several-demands-at-once), [priorities](#placing-one-controlled-priority) |
| How do I plan tunnels? | [T1](#t1-tunnels-set-up-by-their-heads), [T2](#t2-tunnels-of-a-controller), [shared LSP sets](#shared-lsp-sets) |
| Why was my call refused? | [Exceptions](#exception-classes), [validation order and error texts](#validation-order-and-error-texts) |
| How does this look in C++? | [C++ names](#c-names) |

## Overview

A **demand** sends traffic from one or more sources to one or more destinations over a directed
`Graph`. A `FlowPolicy` holds the routing configuration of one demand and places its traffic on a
`FlowLedger`, which records what all the policies of a network carry and reserve. When the question
is about one demand on an otherwise empty network, an [evaluator](#evaluators) creates the ledger
and the policy for you.

In the example below, node 0 has two equal-cost routes to node 3, and equal-cost multipath (ECMP)
splits the traffic between the two next hops. With `LOSSY` admission the policy sends all 10 units
and reports what is lost on the way.

```python
import netgraph_core as ngc

# Node 0 reaches node 3 over 0 -> 1 -> 3 (capacity 10) and 0 -> 2 -> 3 (capacity 2), every cost 1.
g = ngc.Graph(4, [0, 1, 0, 2], [1, 3, 2, 3], [10, 10, 2, 2], [1, 1, 1, 1], 1.0)
ledger = ngc.FlowLedger(g)
ecmp = ngc.FlowPolicyConfig(routing=ngc.ShortestPaths(), admission=ngc.Admission.LOSSY)
policy = ngc.FlowPolicy(ledger, 0, 3, ecmp)
r = policy.place(10)
print(r.call_delivered, r.call_edge_drops, r.termination.name)
print(ledger.carried().tolist(), ledger.residual().tolist())
```

```text
7 [(1, 3)] COMPLETE
[5, 2, 5, 2] [5, 0, 5, 0]
```

The graph numbers its edges [by source, cost and destination](#the-graph), so 0 -> 1 is edge 0,
0 -> 2 is edge 1, 1 -> 3 is edge 2 and 2 -> 3 is edge 3. Node 0 sends 5 units to each next hop. Edge
1 has room for 2 of its 5 units and drops 3, so 7 units arrive. The call is `COMPLETE` even though
traffic was lost, because `LOSSY` admission sends the whole offer. `LOSSLESS` admission would admit
only 5 units, the largest amount whose equal split overloads no edge.

### Terms

- An **offer** is the amount a call asks to send. **Admission** decides how much of it enters the
  network, and what enters is then delivered or, with `LOSSY` admission, partly lost.
- The **roster** is the set of sources that take part in a demand, in ascending node ID. [Source
  allocation](#source-allocation) divides the traffic among them, and [route
  allocation](#splitting-and-admission) divides it at the routers. A source at the start of its
  tunnels or routes is also called their **head**.
- A **program** is the forwarding state that a policy installs: its routes and their integer
  weights. It consists of **tunnels**, which follow one path each, and **split routes**, which can
  branch at routers.
- A **record** in the ledger describes the traffic of one source or of one program entry.
- **Residual** capacity is what carried traffic leaves free. The **service view** of a policy is the
  residual with the policy's own traffic given back, that is, the capacity it could use if it
  rearranged its traffic.
- A tunnel's **hold** is bandwidth reserved for its setup. Holds are accounted separately from
  carried traffic.
- An **epoch** is the series of incremental calls between two [resets](#epochs) of a policy.
- **T1** stands for tunnels set up independently by their heads (`DistributedTE`), and **T2** for
  tunnels laid out by a controller (`CentralizedTE` with a tunnel count). Their **design demand** is
  the volume the tunnels are sized for, which can differ from the offer.

### Example setup

The examples on this page run in order in one Python session. Most of them use these two helpers:

```python
import netgraph_core as ngc

def graph(num_nodes, edges, q=1.0):
    """edges: (source, destination, capacity units, cost) tuples in input order."""
    sources, destinations, capacities, costs = zip(*edges)
    return ngc.Graph(num_nodes, list(sources), list(destinations), list(capacities), list(costs), q)

def config(routing, admission=ngc.Admission.LOSSLESS):
    """A configuration: the routing model and the admission."""
    return ngc.FlowPolicyConfig(routing=routing, admission=admission)
```

Names that begin with an underscore are internal. `ngc.import_files()` returns the paths of the
package and of the native extension that Python loaded.

## The network model

### Units

All capacities and traffic amounts are whole numbers of units. The physical size of one unit is the
graph's **resolution** `q`, a power of two in `[2^-32, 2^32]` that you state when you build the
graph. With capacities in Gb/s, `q = 1` makes a unit 1 Gb/s, and `q = 1/4` makes it 250 Mb/s, which
lets traffic split more finely. The graph takes capacities that are already in units, so convert
physical values with `to_units` and results with `as_float`. Edge costs are positive integers and do
not depend on `q`.

```python
print(ngc.to_units([2.6, 0.375, 0.25, 0.0], 0.25).tolist())
print(ngc.as_float([10, 1], 0.25).tolist())
```

```text
[10, 1, 1, 0]
[2.5, 0.25]
```

At `q = 1/4`, a capacity of 2.6 is about 10.4 units and becomes 10, and 0.375 is exactly 1.5 units
and becomes 1. If a positive input is smaller than one unit, `to_units` refuses it; choose a smaller
`q` and convert all the amounts again.

### The conversion exactly

`to_units(x, resolution)` reads each input as a binary64 value `b` and returns `floor(b/q)`. NumPy
float32 values widen exactly, and integers become the nearest double, ties to even. A scalar or a
0-dimensional NumPy array gives an `int`, and a sequence or a 1-dimensional array gives an `int64`
array. NaN, infinity, negative values, positive values below `q` and results of `2^62` or more raise
`ValueError`, and a masked NumPy entry raises `TypeError`. An error in a single entry of a vector
names its index; a wrong type or shape of a whole NumPy array is reported without one.

`as_float(x, resolution)` multiplies a unit count, which can be any signed integer, by `q` and
rounds the product to the nearest double, ties to even. It is exact for every count from `-2^53` to
`2^53`. A product beyond the largest finite double raises `ValueError`. An integer gives a `float`
and a vector a `float64` array.

- A successful `to_units` result converts back exactly, so `as_float(to_units(b, q), q) - b` lies in
  `(-q, 0]`.
- In the other direction, `to_units(as_float(u, q), q) == u` for every `u` from 0 to `2^53`, and for
  a larger `u` below `2^62` only if `u` is itself a double. Negative counts and those from `2^62` on
  have no way back, because `to_units` refuses them.
- Rounding errors add up when parts are converted separately. With `q = 1`, two amounts of 1.5 give
  1 unit each, while their sum gives 3. Convert a demand once and split the units.

Every edge capacity and the sum of all capacities must be below `2^62` units, and so must the sum of
all edge costs. In Python, amounts are exact `int` values and per-edge arrays are NumPy `int64[E]`.
Counters that add up over many calls can exceed 64 bits and are still exact.

Because amounts are whole units, traffic is conserved exactly. At every node, what arrives plus what
the node injects equals what it sends on, delivers and loses there. An edge carries what it receives
minus what it drops, and the totals of a ledger equal the sums of its records.

```python
print(ngc.to_units([1.5, 2.5, 1.0, 0.0], 1.0).tolist())
print(ngc.to_units(10.0, 2.0**-12), ngc.as_float(40960, 2.0**-12))
```

```text
[1, 2, 1, 0]
40960 10.0
```

### Splitting whole units

When `I` units are split over `k` members, each member gets a whole number of units, and the fixed
order of the members decides who gets the remainder. A router orders its next hops by destination
node ID, and parallel links to the same node by their position in the input. The cost of a link and
its EdgeId play no part. Sources are ordered by node ID, and the tunnels of a head by their order in
the program. Placement and replay use the same orders.

**Round robin** is the rule of `EQUAL` splits. It gives one unit to each member in turn, so every
member gets `I // k` units and the first `I % k` members get one more. Ten units over three members
give `[4, 3, 3]`.

**Highest averages** (the D'Hondt rule) is the rule of `WEIGHTED` splits. It also hands out one unit
at a time, each to the member with the largest `w / (a + 1)`, where `w` is the member's weight and
`a` the number of units it already has. Ties go to the earlier member. With weights 2 and 1 the
units go as follows:

| Unit | `w / (a + 1)`: member 0, member 1 | Goes to | Counts after |
| --- | --- | --- | --- |
| 1 | 2/1, 1/1 | 0 | 1, 0 |
| 2 | 2/2, 1/1 (a tie) | 0 | 2, 0 |
| 3 | 2/3, 1/1 | 1 | 2, 1 |
| 4 | 2/3, 1/2 | 0 | 3, 1 |
| 5 | 2/4, 1/2 (a tie) | 0 | 4, 1 |
| 6 | 2/5, 1/2 | 1 | 4, 2 |

```python
# Three parallel links of 10 share 10 units by round robin; two links weighted 2:1 share 5, then 6.
g = graph(2, [(0, 1, 10, 1)] * 3)
ledger = ngc.FlowLedger(g)
ngc.FlowPolicy(ledger, 0, 1, config(ngc.ShortestPaths())).place(10)
print("RR(10, 3):", ledger.carried().tolist())
g = graph(2, [(0, 1, 100, 1), (0, 1, 100, 1)])
wcmp = ngc.ShortestPaths(allocation=ngc.RouteAllocation.WEIGHTED,
                         weight_basis=ngc.WeightBasis.EXPLICIT, edge_weights=[2, 1])
for x in (5, 6):
    ledger = ngc.FlowLedger(g)
    ngc.FlowPolicy(ledger, 0, 1, config(wcmp)).place(x)
    print(f"H({x}, [2, 1]):", ledger.carried().tolist())
```

```text
RR(10, 3): [4, 3, 3]
H(5, [2, 1]): [4, 1]
H(6, [2, 1]): [4, 2]
```

The rest of this page writes `RR(I, k)` for the vector of round-robin shares, `RR(I, k, i)` for the
share of member `i`, and `H(I, w)` for the vector of highest-averages shares. The shares add up to
`I`, except that nothing is assigned when all the weights are zero. Three properties follow from
handing out one unit at a time:

- When `I` grows, no share shrinks. [Lossless admission](#splitting-and-admission) relies on this.
- Equal positive weights give round robin: `H(I, [w] * k) = RR(I, k)`.
- In one split, a share differs from its exact proportion by less than `k` units, and by less than
  one unit when the positive weights are equal. The bound applies to each router separately. It does
  not bound the error of the traffic delivered end to end.

Highest averages favours large weights and is not the closest proportional rounding. Weights
`[100, 1, 1, 1]` and 50 units give `[50, 0, 0, 0]`, although `[49, 1, 0, 0]` would be closer to the
exact proportions.

### The graph

`Graph(num_nodes, edge_sources, edge_destinations, edge_capacity_units, edge_costs, resolution, *,
headroom_exempt_input_positions=())` builds an immutable directed graph. Parallel edges and
self-loops are allowed. A bidirectional link is two edges.

The graph sorts its edges by source, cost, destination and input position, and the rank of an edge
in that order is its **EdgeId**. Everything that names an edge or lists values per edge uses
EdgeIds: masks, paths, flows, drops and cuts. An input position is also a valid EdgeId, so confusing
the two can silently select a different link. `input_positions()[e]` gives the
input position of edge `e`. Index an input-ordered NumPy array by `input_positions()` to put it into
EdgeId order, and invert that map to find the EdgeId of an input edge.

```python
# Input positions 0, 1, 2 correspond to 1 -> 2, 0 -> 2, 0 -> 1.
g = ngc.Graph(3, [1, 0, 0], [2, 2, 1], [7, 8, 9], [1, 5, 1], 1.0)
print("sources", g.edge_sources().tolist(), "destinations", g.edge_destinations().tolist(), "costs", g.edge_costs().tolist())
print("input_positions", g.input_positions().tolist(), "outgoing_offsets", g.outgoing_offsets().tolist())
```

```text
sources [0, 0, 1] destinations [1, 2, 2] costs [1, 5, 1]
input_positions [2, 1, 0] outgoing_offsets [0, 2, 3, 3]
```

The three edges, sorted by source, cost and destination, are 0 -> 1 (cost 1), 0 -> 2 (cost 5) and
1 -> 2. They get EdgeIds 0, 1 and 2 and come from input positions 2, 1 and 0.

- `edge_sources()`, `edge_destinations()`, `edge_capacity_units()`, `edge_costs()` and
  `input_positions()` are read-only NumPy arrays in EdgeId order.
- The out-edges of node `u` are the EdgeIds from `outgoing_offsets()[u]` to
  `outgoing_offsets()[u + 1] - 1`. The in-edges of node `v` are
  `incoming_edges()[incoming_offsets()[v]:incoming_offsets()[v + 1]]`, in the order of cost, source
  and input position. Both offset arrays have `N + 1` entries.
- `num_nodes()`, `num_edges()` and `resolution()` give the sizes and the unit. `uid()` is a number
  that the process never uses for another graph.
- EdgeIds depend on all the edges of a graph. If you store results or compare graphs, use input
  positions or your own names for the links.
- Objects made for one graph, such as masks, paths, programs and ledgers, are refused by every other
  graph, including one built from equal arrays.
- `headroom_exempt_input_positions` lists input positions of edges that stand for no physical link,
  for example edges from an artificial node that pools several sources. The [headroom objective of
  T2](#t2-tunnels-of-a-controller) ignores them. Their costs, capacities and eligibility apply
  as usual.

Node IDs and EdgeIds are 32-bit, so a graph has at most `2^31 - 1` nodes and as many edges. A flow
solve has slightly [smaller limits](#limits-that-refuse-a-call).

### Eligibility

An `Eligibility` states which nodes and edges of a graph may be used, for example to model a failure
or maintenance. `graph.eligibility(excluded_nodes=(), excluded_edges=())` builds it from lists of
IDs, in any order and with repeats allowed. Excluding a node also excludes the edges that touch it.
`node_allowed()` and `edge_allowed()` return the result as read-only boolean arrays. Wherever an
`Eligibility` is optional, `None` allows everything.

```python
mask = g.eligibility(excluded_nodes=[2])
print(mask.node_allowed().tolist(), mask.edge_allowed().tolist(), mask.uid() != 0)
```

```text
[True, True, False] [True, False, False] True
```

Node 2 of the graph above is excluded, and with it both edges that lead to it.

`Eligibility.intersect(a, b)` allows what both values allow. Every value has a `uid()`, which is 0
when everything is allowed and new for every other value, even if it repeats an earlier list. Since
the [shortest-path cache](#the-shortest-path-cache) looks values up by `uid()`, build each failure
state once and reuse it. For the same reason, `intersect` returns one of its operands when the
result equals it.

Searches and policies skip excluded endpoints. If every source or every destination is excluded, the
result is empty and no error is raised.

### Which link gets the extra unit?

Both paths below cost 3. The link to node 2 is cheaper and has EdgeId 0, but the single unit goes to
node 1, which has the lower node ID, over EdgeId 1.

```python
g = graph(4, [(0, 1, 10, 2), (0, 2, 10, 1), (1, 3, 10, 1), (2, 3, 10, 2)])
opts = ngc.EvaluationOptions(config(ngc.ShortestPaths()), offer=1,
                             outputs=ngc.OutputOptions(edge_flows=True))
print(g.input_positions().tolist(), ngc.evaluate_demand(g, 0, 3, opts).edge_flows.tolist())
```

```text
[1, 0, 2, 3] [0, 1, 1, 0]
```

## Evaluators

An evaluator answers a question about a network that carries nothing else. Each evaluation starts
from the full capacity of the graph.

| Function | What it returns |
| --- | --- |
| `evaluate_demand(graph, sources, destinations, options)` | the placement of one demand |
| `evaluate_pairs(graph, pairs, options, per_pair_eligibility=None, workers=None)` | an independent placement for each `(sources, destinations)` pair, in input order |
| `evaluate_edge_failures(graph, sources, destinations, options, workers=None)` | the placement of one demand and the change in its delivery when each edge is removed |

For demands that compete for capacity, use [policies on one ledger](#shared-capacity). To evaluate a
demand on a network that already carries traffic, use
[`FlowPolicy.evaluate`](#operations-evaluate-replace-and-forward).

### When routing limits delivery

A can reach C directly on a 10 Gb/s link or through B on two 20 Gb/s links. Each link costs 1, so
the direct route is the only shortest path.

```python
import netgraph_core as ngc

A, B, C = 0, 1, 2
triangle = ngc.Graph(
    num_nodes=3,
    edge_sources=[A, A, B],
    edge_destinations=[C, B, C],
    edge_capacity_units=[10, 20, 20],
    edge_costs=[1, 1, 1],
    resolution=1.0,
)
controller = ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)
for routing in (ngc.ShortestPaths(), controller):
    options = ngc.EvaluationOptions(ngc.FlowPolicyConfig(routing=routing))
    result = ngc.evaluate_demand(triangle, A, C, options)
    print(result.call_delivered)
```

```text
10
30
```

Without an offer, each evaluation asks for as much as its routing can deliver. Shortest-path routing
delivers the 10 Gb/s of the direct link. The controller also uses the longer route and delivers 30
Gb/s, the whole capacity leaving A.

### Evaluation options

`EvaluationOptions(config, *, eligibility=None, cache=None, outputs=None, design_demand=None,
offer=None)` is used by all three evaluators. `config` selects the [routing](#routing-policies) and
the admission, `eligibility` excludes nodes and edges, and `outputs` requests [optional result
fields](#optional-outputs). `design_demand` sizes the tunnels of T1 and T2. A supplied
[`cache`](#the-shortest-path-cache) is read by `ShortestPaths` only.

`offer` is a finite number of units. In a batch it applies to every pair, and in a failure study to
the baseline and to every failed network. If you omit it, the meaning depends on the model:

| Model | Without `offer`, `LOSSLESS` | Without `offer`, `LOSSY` |
| --- | --- | --- |
| `ShortestPaths` `EQUAL` or `WEIGHTED` | the largest amount delivered without loss | the [first-hop experiment](#splitting-and-admission) |
| `ShortestPaths` `OPTIMIZED`, `CentralizedTE` without a tunnel count | the optimum | not supported |
| T1, which always needs a finite `design_demand` | the largest amount those tunnels carry without loss | an error |
| T2 | the same, for tunnels of the given design or, without a design, for [as much as fits](#t2-tunnels-of-a-controller) | the design demand is offered; without a finite one, an error |
| `Pinned` | the largest amount the program carries without loss | an error |

With T2, a missing `design_demand` means the offer if there is one. Pass no offer instead of
`float('inf')`, which the evaluators refuse.

For the **maximum flow** between two node sets, use
`CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)` without an offer. With
`OutputOptions(min_cut=True)` the result also contains a [minimum cut](#cost-curve-and-minimum-cut).
With `EQUAL` sources the same controller finds the largest total whose equal shares all fit.

`evaluate_pairs` combines `options.eligibility` with `per_pair_eligibility[i]`, where `None` adds no
exclusion. It does not accept `Pinned`, because a program has fixed endpoints.

### Interpreting edge failures

`evaluate_edge_failures` returns a `SensitivityResult`. Its `baseline` is the result of
`evaluate_demand`, and `entries` lists a `SensitivityEntry(edge, delivery_reduction)` per candidate
edge in ascending EdgeId. The reduction is the delivery of the baseline minus the delivery of a new
evaluation with that edge excluded and all other options unchanged. It is not the load of the edge,
since traffic can move to other routes, and it is negative when the network delivers more without
the edge.

```python
g = graph(4, [(0, 1, 10, 1), (1, 3, 10, 1), (0, 2, 2, 1), (2, 3, 2, 1)])
for name, cfg in (("ShortestPaths", config(ngc.ShortestPaths())),
                  ("CentralizedTE", ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)))):
    s = ngc.evaluate_edge_failures(g, 0, 3, ngc.EvaluationOptions(cfg))
    print(name, s.baseline.call_delivered, [(e.edge, e.delivery_reduction) for e in s.entries])
```

```text
ShortestPaths 5 [(0, 3), (1, -5), (2, 3), (3, -5)]
CentralizedTE 12 [(0, 10), (1, 2), (2, 10), (3, 2)]
```

Under equal splitting, the thin path over edges 1 and 3 limits the whole demand to 5 units. Without
it the wide path carries 10, so the reduction is -5. The controller loses exactly the capacity of
the path that fails.

An edge without an entry has reduction 0. For an unrestricted `CentralizedTE` with `OPTIMIZED`
sources the entries are the edges that carry flow in the baseline, because the baseline remains
possible without any other edge. All other configurations list every allowed edge, whatever its
capacity, since an edge of capacity 0 can still attract routes and keep a source in the roster.

Each deletion follows the model of the baseline. `ShortestPaths` and the controllers compute new
routes, T1 sets up its tunnels again for the same design, and T2 lays its
tunnels again. A supplied `support` stays fixed. `Pinned` [replays its program](#replay-under-a-failure)
without the edge, so a tunnel that used it fails.

The offer changes the question that a failure study asks. The next example uses ECMP with `LOSSY`
admission on two parallel links:

```python
lossy = config(ngc.ShortestPaths(), admission=ngc.Admission.LOSSY)
for capacities, offers in (((10, 10), (4, None)), ((4, 10), (None, 12))):
    g = graph(2, [(0, 1, c, 1) for c in capacities])
    for offer in offers:
        s = ngc.evaluate_edge_failures(g, 0, 1, ngc.EvaluationOptions(lossy, offer=offer))
        print(capacities, offer, s.baseline.call_delivered, [e.delivery_reduction for e in s.entries])
try:
    ngc.evaluate_demand(g, 0, 1, ngc.EvaluationOptions(lossy, offer=float("inf")))
except ValueError as error:
    print(error)
```

```text
(10, 10) 4 4 [0, 0]
(10, 10) None 20 [10, 10]
(4, 10) None 14 [4, 10]
(4, 10) 12 10 [0, 6]
offer must be an integer in [0, 2^62)
```

On links of 10 and 10, an offer of 4 is delivered in every network. Without an offer, the first-hop
experiment fills every remaining link, so it delivers 20 before a deletion and 10 after it. On links
of 4 and 10, an offer of 12 puts 6 units on each link. The smaller one drops 2, and the baseline
delivers 10. Deleting that link leaves delivery at 10, and deleting the other one reduces it to 4.

### Worker counts

`evaluate_pairs` and `evaluate_edge_failures` can use several threads. An explicit `workers` is a
positive integer up to `2^31 - 1`, and at most one worker per task is started. With `workers=None` the default is 1
if you supply a cache. Otherwise it is read from an environment variable, an integer from 1 to 4096,
or 1 if the variable is unset.

| Variable | Evaluator |
| --- | --- |
| `NGRAPH_CORE_BATCH_THREADS` | `evaluate_pairs` |
| `NGRAPH_CORE_SENSITIVITY_THREADS` | `evaluate_edge_failures` |

An invalid value raises `ValueError` with the name of the variable. On Windows, assigning an empty
string removes a variable. If any task fails, the call raises the error of the first failing pair or
edge and returns no partial result.

## Search

`spf` finds the shortest paths from a set of roots, either to every node or to the nearest of a set
of targets. `ksp` lists the K shortest simple paths between two nodes. A link's capacity never keeps
it out of a search, even if it is 0. To search only links with free capacity, supply a `residual`.

### Route values: PredecessorDAG and Path

A `PredecessorDAG` holds many routes at once, for example all the shortest ones. For each node it
lists the edges on which the routes arrive. The entries of node `v` are `parents()[k]` and
`via_edges()[k]` for `k` from `parent_offsets()[v]` to `parent_offsets()[v + 1] - 1`, in ascending
EdgeId. `PredecessorDAG.from_csr(graph, parent_offsets, parents, via_edges)` builds one from such
arrays. Two DAGs are equal if they belong to the same graph and have the same entries.

A `Path(graph, hops)` is one explicit route. Each hop is a list of parallel edges between the same
two nodes, so a path over single links is `[[e1], [e2], ...]`. A path visits no node twice. Its
`cost()` counts the cheapest edge of each hop, and `to_dag()` converts it to a DAG.

`resolve_to_paths(graph, dag, source, destination, split_parallel_edges=False, max_paths=None)`
lists the paths of a DAG in the order of cost, number of hops and EdgeId sequence. Parallel edges
stay together in one hop unless you ask for `split_parallel_edges`, which lists every combination as
a separate path. A hop of several edges is compared by its cheapest cost and its lowest EdgeId.
`max_paths` keeps the first paths of the order. If the DAG has no path between the two nodes, the
list is empty.

```python
g = graph(3, [(0, 1, 5, 1), (0, 1, 5, 3), (1, 2, 5, 1)])
path = ngc.Path(g, [[0, 1], [2]])
dag = ngc.PredecessorDAG.from_csr(g, [0, 0, 2, 3], [0, 0, 1], [0, 1, 2])
print(path.cost(), path.to_dag() == dag, dag.via_edges().tolist())
print([(p.cost(), p.hops()) for p in ngc.resolve_to_paths(g, dag, 0, 2)],
      [(p.cost(), p.hops()) for p in ngc.resolve_to_paths(g, dag, 0, 2, split_parallel_edges=True)])
```

```text
2 True [0, 1, 2]
[(2, [[0, 1], [2]])] [(2, [[0], [2]]), (4, [[1], [2]])]
```

Two parallel edges of costs 1 and 3 lead from 0 to 1, and one edge leads on to 2. The path that
keeps the parallel edges in one hop costs 1 + 1. Listed separately, the two paths cost 2 and 4.

### The route choice

`spf`, `ksp`, `ShortestPaths` and the path search of T1 share the same options for choosing among
routes of equal cost.

`multipath=True` keeps every equal-cost route and `False` keeps one canonical path. Only `spf` and
`ShortestPaths` have this option: a T1 tunnel is always one path, and `ksp` always returns separate
paths.

`parallel_edges=True` keeps all the parallel edges between two nodes. With `False`, each pair of
nodes is first reduced to one edge: the cheapest, then the one with the highest score under a
`HIGHER_*` rule, then the one with the lowest EdgeId. Routes are searched among the edges that
remain.

`tie_break` decides between routes of equal cost. `FEWER_HOPS`, the default, prefers fewer hops and
then the smaller EdgeId sequence. The three `HIGHER_*` rules first prefer the larger **bottleneck**,
which is the smallest score of an edge along the route:

| `tie_break` | Score of an edge |
| --- | --- |
| `HIGHER_CAPACITY` | its capacity |
| `HIGHER_AVAILABLE_CAPACITY` | its available capacity |
| `HIGHER_HEADROOM` | its available capacity divided by its capacity, compared exactly; 0 for an edge of capacity 0 |

What counts as available depends on the caller. For `spf` and `ksp` it is the supplied `residual`
or, without one, the capacity. `ShortestPaths` uses its service view at the moment it prepares its
routes. T1 uses the bandwidth that is [unreserved at each setup
attempt](#t1-tunnels-set-up-by-their-heads).

With `multipath=True` and `parallel_edges=True` everything is kept and a tie rule has nothing to
choose. `FEWER_HOPS` is accepted there, and in particular does not remove longer routes of equal
cost. A `HIGHER_*` rule is refused, because it would have no effect. Tie rules never influence the
weights of a `WEIGHTED` split.

### Shortest paths

`spf(graph, roots, options)` returns an `SpfResult`. The options are `SpfOptions(direction, *,
targets=None, tie_break=FEWER_HOPS, multipath=True, parallel_edges=True, residual=None,
eligibility=None)`. Roots and targets are node IDs or sequences of them, in which repeats are
ignored. Every root starts at distance 0.

- `FORWARD` searches from the roots along the edges, and `REVERSE` searches against the edges toward
  the roots. In both cases the edges of the returned DAG keep their own direction, so the walks of a
  reverse search lead to a root.
- Without targets, `costs` holds the distance of every node as an `int64[N]` array, with
  `UNREACHABLE` for nodes that were not reached. The DAG contains every **tight** edge, that is,
  every edge that lies on a shortest path in the direction of the search.
- With targets, the search stops at the nearest ones. `target_cost` is their distance, or `None` if
  no target can be reached. The DAG keeps only the walks that lead to a target at that distance, and
  `costs` is `None`.
- A `residual` is an `int64` array in EdgeId order with values between 0 and the capacity. Edges
  with a residual of 0 are left out of the search. The array is read during the call and must not
  change while it runs.

Since costs are positive, the full DAG is unique: it depends only on the edges that take part, the
roots, the targets and the direction. A forward search with targets and a reverse search with the
roles of roots and targets exchanged return the same DAG. Without targets they can differ, because
each search keeps the edges that are tight in its own direction.

### The canonical single path

With `multipath=False`, which requires targets, `spf` returns the first walk from a root to a target
in this order:

1. the lowest cost;
2. under a `HIGHER_*` rule, the largest bottleneck;
3. the fewest hops;
4. the lexicographically smallest sequence of EdgeIds.

The steps compare whole walks, so a walk with fewer hops wins even if its first EdgeId is larger. A
forward search, a reverse search with exchanged roles and `ksp` with `k=1` all return the same walk.

```python
F = ngc.Direction.FORWARD
# Two equal-cost walks 0->1->3 (capacity 1) and 0->2->3 (capacity 5).
g = graph(4, [(0, 1, 1, 1), (0, 2, 5, 1), (1, 3, 1, 1), (2, 3, 5, 1)])
for tie in (ngc.RouteTieBreak.FEWER_HOPS, ngc.RouteTieBreak.HIGHER_CAPACITY):
    r = ngc.spf(g, 0, ngc.SpfOptions(F, targets=3, tie_break=tie, multipath=False))
    print(tie.name, r.target_cost, r.dag.via_edges().tolist())

# Equal cost 2: the direct edge (EdgeId 1) against the two-hop walk [0, 2].
g = graph(3, [(0, 1, 1, 1), (1, 2, 1, 1), (0, 2, 1, 2)])
r = ngc.spf(g, 0, ngc.SpfOptions(F, targets=2, multipath=False))
print("fewest hops:", [p.hops() for p in ngc.resolve_to_paths(g, r.dag, 0, 2)])
full = ngc.spf(g, 0, ngc.SpfOptions(F))
print("costs", full.costs.tolist(), "dag", full.dag.via_edges().tolist())
```

```text
FEWER_HOPS 2 [0, 2]
HIGHER_CAPACITY 2 [1, 3]
fewest hops: [[[1]]]
costs [0, 1, 2] dag [0, 1, 2]
```

A bottleneck is also a property of the whole walk. Below, a direct link 0 -> 2 of capacity 3
competes with the route through node 1, which costs the same and starts with a link of capacity 10.
`HIGHER_CAPACITY` prefers the longer route when its second link has capacity 10 as well. When the
second link has capacity 1, that is the bottleneck, and every rule takes the direct link.

```python
for second in (10, 1):
    g = graph(3, [(0, 1, 10, 1), (1, 2, second, 1), (0, 2, 3, 2)])
    picks = []
    for tie in (ngc.RouteTieBreak.FEWER_HOPS, ngc.RouteTieBreak.HIGHER_CAPACITY):
        r = ngc.spf(g, 0, ngc.SpfOptions(F, targets=2, tie_break=tie, multipath=False))
        picks.append(r.dag.via_edges().tolist())
    print("second hop", second, picks)
```

```text
second hop 10 [[1], [0, 2]]
second hop 1 [[1], [1]]
```

### K shortest paths

`ksp(graph, source, destination, options)` returns a list of `(cost, Path)` pairs in the canonical
order above. The options are `KspOptions(k, *, tie_break=FEWER_HOPS, parallel_edges=True,
cost_ceiling=None, residual=None, eligibility=None)`. The paths visit no node twice, and each hop is
a single edge. With `parallel_edges=True`, paths over different parallel edges count as different
paths. `residual` works as in `spf`. If an endpoint is excluded or no path exists, the list is
empty.

```python
g = graph(3, [(0, 1, 3, 1), (0, 1, 5, 1), (1, 2, 9, 1)])   # parallel members 0 and 1
higher = ngc.RouteTieBreak.HIGHER_CAPACITY
for options in (ngc.KspOptions(5), ngc.KspOptions(5, tie_break=higher),
                ngc.KspOptions(5, tie_break=higher, parallel_edges=False)):
    print([(c, p.hops()) for c, p in ngc.ksp(g, 0, 2, options)])
r = ngc.spf(g, 0, ngc.SpfOptions(F, targets=2))
print([p.hops() for p in ngc.resolve_to_paths(g, r.dag, 0, 2)],
      [p.hops() for p in ngc.resolve_to_paths(g, r.dag, 0, 2, split_parallel_edges=True)])
```

```text
[(2, [[0], [2]]), (2, [[1], [2]])]
[(2, [[1], [2]]), (2, [[0], [2]])]
[(2, [[1], [2]])]
[[[0, 1], [2]]] [[[0], [2]], [[1], [2]]]
```

### Cost ceilings and the exact stretch

`ksp` and T1 accept a ceiling on the cost of a path. `AbsoluteCost(c)` admits costs up to and
including `c`. `CostStretch(f)` admits costs up to `f` times the shortest cost, where the shortest
cost is taken over all allowed edges, including full ones and those of capacity 0. For `ksp` this is
the shortest cost between the two nodes. T1 uses [one value for all the
heads](#t1-tunnels-set-up-by-their-heads).

The factor is an integer or a `fractions.Fraction` of at least 1. It is stored as a reduced fraction
and compared exactly, so a float such as 1.2 is refused: write `Fraction(6, 5)`.

```python
from fractions import Fraction
print(ngc.CostStretch(Fraction(6, 5)).factor, ngc.CostStretch(Fraction(2**64, 2**62)))
# Two links 0 -> 1 of cost 5 and 6: a stretch of 6/5 admits the cost-6 link at equality, 11/10 does not.
g = graph(2, [(0, 1, 1, 5), (0, 1, 1, 6)])
for factor in (Fraction(6, 5), Fraction(11, 10)):
    paths = ngc.ksp(g, 0, 1, ngc.KspOptions(2, cost_ceiling=ngc.CostStretch(factor)))
    print(factor, [cost for cost, _ in paths])
```

```text
6/5 CostStretch(Fraction(4, 1))
6/5 [5, 6]
11/10 [5]
```

The two links cost 5 and 6. A stretch of 6/5 admits a cost of exactly 6, and 11/10 does not.

## Routing policies

A `FlowPolicyConfig` combines a routing model with an admission rule. The same configuration works
in an evaluator and in a [policy on a shared ledger](#policies).

- `ShortestPaths` forwards over shortest paths, as routers with an interior gateway protocol do.
- `CentralizedTE` is a controller that may use any route, or only the edges of a `support`. With a
  tunnel count it is T2 and lays out tunnels.
- `DistributedTE` is T1: each head sets up its own tunnels.
- `Pinned` forwards over a program that already exists and computes no routes.

### Configuration

    FlowPolicyConfig(*, routing, admission=Admission.LOSSLESS)
    ShortestPaths(*, allocation=RouteAllocation.EQUAL, source_allocation=None, weight_basis=None,
                  edge_weights=None, tie_break=RouteTieBreak.FEWER_HOPS, multipath=True,
                  parallel_edges=True)
    CentralizedTE(*, source_allocation, source_weights=None, support=None, tunnel_count=None,
                  prefer_headroom=False, last_resort=None)
    DistributedTE(tunnel_count, *, cost_ceiling=None, min_unreserved_bandwidth=0,
                  tie_break=RouteTieBreak.FEWER_HOPS, parallel_edges=True,
                  last_resort=None)
    TunnelCount(per_head, *, up_to=False)
    Pinned(program, *, black_holes=None)

The table shows which settings go together.

| Model | Source allocation | Admission | Other settings |
| --- | --- | --- | --- |
| `ShortestPaths()` with `EQUAL` routes (ECMP) | `EQUAL` | both | `tie_break`, `multipath`, `parallel_edges` |
| `ShortestPaths(allocation=WEIGHTED)` (WCMP) | `EQUAL` | both | the same, and `weight_basis` |
| `ShortestPaths(allocation=OPTIMIZED)` | `OPTIMIZED` (default) or `EQUAL` | `LOSSLESS` | as for `EQUAL` routes |
| `CentralizedTE` | `EQUAL`, `OPTIMIZED` or `WEIGHTED`, always stated | `LOSSLESS` | `source_weights` with `WEIGHTED`, `support` |
| T1: `DistributedTE` | `EQUAL`, not configurable | both | `tie_break`, `parallel_edges`, `cost_ceiling`, `min_unreserved_bandwidth` |
| T2: `CentralizedTE` with `tunnel_count` | `EQUAL`, always stated; `OPTIMIZED` means the same with a single source | both | `prefer_headroom`, `support` |
| `Pinned` | that of its program | both | `black_holes` |

`CentralizedTE`, with and without tunnels, and `DistributedTE` also accept
[`last_resort`](#last-resort-te-edges).

All of these values are immutable, and sequences such as `edge_weights` are copied. A policy checks
the combination when it is built, and its `config` shows the defaults filled in. The [order of the
checks](#configuration-and-policies) is described at the end of the page.

### Splitting and admission

A **route allocation** decides how a router divides the traffic of a demand among its next hops.

- `EQUAL` splits by [round robin](#splitting-whole-units) over all the next hops of the route. A
  link of capacity 0 receives its share too, although it can carry none of it.
- `WEIGHTED` splits by highest averages over integer weights that are fixed when the route is
  prepared. A next hop of weight 0 receives nothing.
- `OPTIMIZED` is a controller. It sends as much as the edges of the route can carry, at the lowest
  total cost, and can use any proportions.

**Admission** decides what happens when the offer does not fit.

`LOSSLESS` admits the largest total that can be forwarded with no loss anywhere, and leaves the rest
outside the network. Shares never shrink when the total grows, so all totals up to some `T_max` fit
and none beyond it does. There is no safety margin: an edge that sets the limit is completely full.
A share that has no usable next hop also stops admission, even if every edge has room.

`LOSSY` sends the whole offer hop by hop, as routers do. Each edge carries what fits into its
residual capacity and drops the rest. Traffic that reaches a router with no usable next hop is lost
there. Dropped traffic is not sent again. If flows from several tunnels or demands meet on a full
edge, it is divided [between them](#losses-on-shared-edges). `OPTIMIZED` allocation and
`CentralizedTE` without a tunnel count never lose traffic and accept only `LOSSLESS`.

```python
g = graph(4, [(0, 1, 10, 1), (1, 3, 10, 1), (0, 2, 2, 1), (2, 3, 2, 1)])
allocations = ngc.RouteAllocation.EQUAL, ngc.RouteAllocation.WEIGHTED, ngc.RouteAllocation.OPTIMIZED
for allocation in allocations:
    ledger = ngc.FlowLedger(g)
    r = ngc.FlowPolicy(ledger, 0, 3, config(ngc.ShortestPaths(allocation=allocation))).place(100)
    print(allocation.name, r.call_delivered, r.call_undelivered, r.termination.name, ledger.carried().tolist())

ledger = ngc.FlowLedger(g)
pol = ngc.FlowPolicy(ledger, 0, 3, config(ngc.ShortestPaths(), admission=ngc.Admission.LOSSY))
r = pol.place(10)
print("LOSSY", r.call_delivered, r.call_undelivered, r.termination.name, "drops", r.call_edge_drops)
rec = pol.records()[0]
print("record", rec.offered, rec.delivered, rec.edge_drops)
```

```text
EQUAL 5 95 EXHAUSTED [3, 2, 3, 2]
WEIGHTED 12 88 EXHAUSTED [10, 2, 10, 2]
OPTIMIZED 12 88 EXHAUSTED [10, 2, 10, 2]
LOSSY 7 3 COMPLETE drops [(1, 3)]
record 10 7 [(1, 3)]
```

The diamond has one path of capacity 10 and one of capacity 2. An equal split stops at 5 units,
since `RR(5, 2) = (3, 2)` fits and `RR(6, 2) = (3, 3)` would put 3 units on the thin path. Weights
taken from the capacities and the optimizing controller both use the full 12. With `LOSSY` admission
and an offer of 10, the equal split puts 5 units on each path and loses 3.

**Weights.** With `allocation=WEIGHTED`, `weight_basis` selects where the weights come from.

| `weight_basis` | Weight of an edge |
| --- | --- |
| `CAPACITY` (default) | its capacity, regardless of what lies behind it |
| `EXPLICIT` | its entry in `edge_weights`, one integer in `[0, 2^62)` per edge in EdgeId order; an edge of capacity 0 always gets weight 0 |
| `RESIDUAL_SNAPSHOT` | its free capacity in the service view when the route is prepared |

Weights stay as they are until the route is prepared again, even if the free capacity changes.
`CAPACITY` and `RESIDUAL_SNAPSHOT` also remove a branch if all its ways to the destination have
weight 0. `EXPLICIT` weights affect only their own router. A router further up the route does not
see that all the weights of a next hop are zero and keeps sending it a share, which is lost there
under `LOSSY` and stops admission under `LOSSLESS`.

```python
g = graph(2, [(0, 1, 10, 1), (0, 1, 10, 1)])
W = ngc.RouteAllocation.WEIGHTED
for model in (ngc.ShortestPaths(allocation=W),
              ngc.ShortestPaths(allocation=W, weight_basis=ngc.WeightBasis.EXPLICIT, edge_weights=[1, 2])):
    ledger = ngc.FlowLedger(g)
    pol = ngc.FlowPolicy(ledger, 0, 1, config(model))
    print(pol.config.routing.weight_basis.name, pol.place(12).call_delivered, ledger.carried().tolist())
snapshot = ngc.ShortestPaths(allocation=W, weight_basis=ngc.WeightBasis.RESIDUAL_SNAPSHOT)
for model in (ngc.ShortestPaths(), snapshot):
    print(model.allocation.name, ngc.FlowPolicy(ngc.FlowLedger(g, [2, 10]), 0, 1, config(model)).place(12).call_delivered)
```

```text
CAPACITY 12 [6, 6]
EXPLICIT 12 [4, 8]
EQUAL 4
WEIGHTED 12
```

Two links of 10 share an offer of 12 as 6 and 6 by capacity, and as 4 and 8 with weights 1 and 2.
When only 2 units are free on the first link, an equal split admits 4, while weights taken from the
free capacity admit all 12.

**Links of capacity 0.** A shortest route stays the shortest route when one of its links has
capacity 0. No model restricted to shortest paths leaves it for a longer one. An unrestricted
controller does.

```python
# Edge 0: 0 -> 1 of capacity 0 (cost 1); the detour 0 -> 2 -> 1 (5 units, cost 2).
g = graph(3, [(0, 1, 0, 1), (0, 2, 5, 1), (2, 1, 5, 1)])
r = ngc.spf(g, 0, ngc.SpfOptions(F, targets=1))
print("spf", r.target_cost, r.dag.via_edges().tolist())
for allocation in (ngc.RouteAllocation.EQUAL, ngc.RouteAllocation.WEIGHTED):
    for admission in (ngc.Admission.LOSSLESS, ngc.Admission.LOSSY):
        cfg = config(ngc.ShortestPaths(allocation=allocation), admission=admission)
        r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 1, cfg).place(5)
        print(allocation.name, admission.name, r.call_delivered, r.call_edge_drops, r.call_source_drops,
              r.termination.name)
cfg = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED))
print("CentralizedTE", ngc.FlowPolicy(ngc.FlowLedger(g), 0, 1, cfg).place(5).call_delivered)
```

```text
spf 1 [0]
EQUAL LOSSLESS 0 [] 0 EXHAUSTED
EQUAL LOSSY 0 [(0, 5)] 0 COMPLETE
WEIGHTED LOSSLESS 0 [] 0 NO_ACTIVE_WEIGHT
WEIGHTED LOSSY 0 [] 5 NO_ACTIVE_WEIGHT
CentralizedTE 5
```

With `EQUAL` splitting the link receives the whole offer, so `LOSSLESS` admits nothing and `LOSSY`
drops everything on it. With `WEIGHTED` splitting the source has no next hop of positive weight. The
call ends `NO_ACTIVE_WEIGHT`, and a `LOSSY` offer is lost at the source.

**The first-hop experiment.** With `ShortestPaths` and `LOSSY` admission, `place(float("inf"))`
or an evaluation without an offer fills the first links of each source. Each source injects the
free capacity of every first edge in its forwarding split. A next hop with weight 0 gets nothing.
Forwarding continues as usual from the next node. The policy calls `evaluate`, `replace` and
`forward` require finite offers under `LOSSY`, as do all other routing models.

```python
# Two parallel links of 4 and 10. The experiment puts 4 on one and 10 on the other; an ECMP
# offer of the same 14 splits it 7 and 7 and drops 3 on the 4-unit link.
g = graph(2, [(0, 1, 4, 1), (0, 1, 10, 1)])
lossy = config(ngc.ShortestPaths(), admission=ngc.Admission.LOSSY)
for offer in (float("inf"), 14):
    r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 1, lossy).place(offer)
    print(offer, r.offered, r.call_delivered, r.call_edge_drops, r.termination.name)
```

```text
inf 14 14 [] EXHAUSTED
14 14 11 [(0, 3)] COMPLETE
```

Two parallel links of 4 and 10 receive 4 and 10 units in the experiment. An ordinary offer of the
same 14 units is split 7 and 7, and the smaller link drops 3.

### Sources and destinations

A demand can have several sources and several destinations, but no node can be both. Its traffic
ends at the first destination it reaches and never passes through one destination to another. It may
pass through other sources of the demand.

Only the sources in the **roster** receive a share of the traffic. The roster is fixed when the
policy is built and consists of the allowed sources that have a route to an allowed destination,
whatever the capacity of its links. A source whose only route crosses a link of capacity 0 is
therefore in the roster and keeps its share. With a `support`, the route has to lie inside it.
`Pinned` takes the roster [from its program](#replay-under-a-failure). If the roster is empty, a
positive offer ends `NO_ROUTE`.

`ShortestPaths` sends the traffic of each source to its nearest destinations, and a T1 tunnel leads
to the destination that its path search reaches first. The controllers optimize over all sources and
destinations together and may use a more expensive destination to deliver more. To find the traffic
delivered to one destination, add up the `edge_flows` of the edges that enter it.

#### Source allocation

- `EQUAL` divides a total `x` by round robin, `RR(x, k)`, over the `k` sources of the roster.
- `OPTIMIZED` lets a controller choose how much enters at each source. It maximizes delivery and
  then minimizes cost.
- `WEIGHTED`, available only for `CentralizedTE` without a tunnel count, divides the total by
  highest averages, `H(x, w)`. `source_weights` has one integer in `[0, 2^62)` for every node of the
  graph, and only those of the roster are used. A source of weight 0 sends nothing. If all the
  weights of the roster are 0, nothing is sent.

```python
S = ngc.SourceAllocation
g = graph(4, [(0, 3, 2, 1), (1, 2, 10, 1), (2, 3, 10, 2)])
for sa in (S.EQUAL, S.OPTIMIZED):
    r = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 3, config(ngc.CentralizedTE(source_allocation=sa))).place(12, outputs=ngc.OutputOptions(by_source=True))
    print(sa.name, r.call_delivered, r.total_cost, [(row.source, row.delivered) for row in r.by_source])
g = graph(4, [(0, 3, 4, 1), (1, 3, 4, 1), (2, 3, 4, 1)])
weighted = ngc.CentralizedTE(source_allocation=S.WEIGHTED, source_weights=[1, 1, 2, 0])
r = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1, 2], 3, config(weighted)).place(float("inf"), outputs=ngc.OutputOptions(by_source=True))
print("WEIGHTED", r.call_delivered, [(row.source, row.delivered) for row in r.by_source])
```

```text
EQUAL 4 8 [(0, 2), (1, 2)]
OPTIMIZED 12 32 [(0, 2), (1, 10)]
WEIGHTED 8 [(0, 2), (1, 2), (2, 4)]
```

Source 0 can send at most 2 units and source 1 at most 10. Equal shares stop at 2 each, for a cost
of 2 x 1 + 2 x 3 = 8. The optimizing controller sends 2 and 10, for a cost of 2 + 30 = 32. In the
last call, weights 1, 1 and 2 give `H(8, [1, 1, 2]) = [2, 2, 4]`, and a ninth unit would go to the
third source, whose link is already full.

#### Equal source allocation and a source that cannot pass anything

With `EQUAL` allocation a source that cannot send its share still takes its turn, and no other
source takes over the share. If a blocked source is at position `i` of the roster, counted from 0, a
lossless demand delivers at most `i` units, because the next one would belong to that source. Under
`LOSSY` the share is lost. Excluding the source, or its last route, removes it from the roster and
frees the others.

```python
# Source 0 reaches node 2 only over the 0-unit edge 0; source 1 over the 10-unit edge 1.
g = graph(3, [(0, 2, 0, 1), (1, 2, 10, 1)])
equal = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL))
optimized = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED))
for name, cfg in (("ShortestPaths", config(ngc.ShortestPaths())),
                  ("CentralizedTE EQUAL", equal),
                  ("CentralizedTE OPTIMIZED", optimized)):
    r = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 2, cfg).place(10)
    print(name, r.call_delivered, r.termination.name)
lossy = config(ngc.ShortestPaths(), admission=ngc.Admission.LOSSY)
r = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 2, lossy).place(10, outputs=ngc.OutputOptions(by_source=True))
print("LOSSY", r.call_delivered, r.call_edge_drops, [(row.source, row.total_edge_drops) for row in r.by_source])
r = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 2, config(ngc.ShortestPaths()),
                   g.eligibility(excluded_nodes=[0])).place(10)
print("source 0 excluded", r.call_delivered)
g = graph(3, [(0, 2, 10, 1), (1, 2, 0, 1)])   # now source 1 is the one behind the 0-unit edge
print("source 1 blocked", ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 2, config(ngc.ShortestPaths())).place(10).call_delivered)
```

```text
ShortestPaths 0 EXHAUSTED
CentralizedTE EQUAL 0 EXHAUSTED
CentralizedTE OPTIMIZED 10 COMPLETE
LOSSY 5 [(0, 5)] [(0, 5), (1, 0)]
source 0 excluded 10
source 1 blocked 1
```

Source 0 is behind a link of capacity 0. As the first in the roster it blocks everything; as the
second it would let one unit through. With `LOSSY` admission its 5 units are dropped and the other 5
arrive. The optimizing controller sends everything from source 1.

The same happens with `WEIGHTED` splitting, where the link of capacity 0 has weight 0 and the source
has no usable next hop:

```python
g = graph(3, [(0, 2, 0, 1), (1, 2, 10, 1)])
ledger = ngc.FlowLedger(g)
r = ngc.FlowPolicy(ledger, [0, 1], 2, config(ngc.ShortestPaths(allocation=W))).place(float("inf"))
print(r.call_delivered, r.termination.name, ledger.residual().tolist())
```

```text
0 EXHAUSTED [0, 10]
```

#### Pooled sources

The sources of a `ShortestPaths` demand are pooled at the routers they share: a router adds up the
traffic that arrives from all of them and splits it once. The result reports which part belongs to
which source by dividing the amount on each edge, by highest averages, over what each source still
has at that router. The reports of the sources add up exactly to the totals, and no source is shown
on an edge outside its own route.

```python
# Edges 0: 0 -> 2, 1: 1 -> 2, then the two members 2: 2 -> 3 and 3: 2 -> 3.
g = graph(4, [(0, 2, 5, 1), (1, 2, 5, 1), (2, 3, 1, 1), (2, 3, 1, 1)])
pol = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 3, config(ngc.ShortestPaths()))
r = pol.place(2, outputs=ngc.OutputOptions(by_source=True))
print(r.call_delivered, r.termination.name, [(row.source, row.delivered) for row in r.by_source])
print([(rec.sources, rec.edge_flows) for rec in pol.records()])
```

```text
2 COMPLETE [(0, 1), (1, 1)]
[([0], [(0, 1), (2, 1)]), ([1], [(1, 1), (3, 1)])]
```

Two sources send one unit each to node 2, which has two links to the destination. Node 2 splits the
two units once and puts one on each link. If each source were split separately, both units would go
to the first link.

### ShortestPaths

`ShortestPaths` with `EQUAL` or `WEIGHTED` splitting sends the traffic of each source over its
shortest paths to the nearest destinations. The routes, tie-breaks and weights are determined at the
first positive offer and stay the same for the whole [epoch](#epochs). Costs and exclusions are
static, so a policy depends on the current load only if it uses `HIGHER_AVAILABLE_CAPACITY`,
`HIGHER_HEADROOM` or `RESIDUAL_SNAPSHOT`.

With several sources and `multipath=False`, only `FEWER_HOPS` is accepted, because another tie rule
could choose different next hops for two sources at the same router.

With `OPTIMIZED` splitting the model is a controller like `CentralizedTE`, restricted to the union
of the shortest routes of its sources.

### CentralizedTE

`CentralizedTE` without a tunnel count solves a minimum-cost flow from its sources to its
destinations on its service view. It maximizes delivery up to the offer, then minimizes the use of
[last-resort edges](#last-resort-te-edges), then minimizes total cost. It can rearrange its own
earlier traffic, but it never moves the traffic of other policies.

A second `place` solves again for the amount already delivered plus the new offer. If the rest of
the network has not changed, `place(a)` followed by `place(b)` ends in the same allocation as
`place(a + b)`.

`support` restricts the controller to the edges of a `PredecessorDAG`, less those that lead from no
source or to no allowed destination.

After each solve the controller cuts its flow into paths, one tunnel per path, weighted by the
amount it carries. It takes the sources in node ID order. For each one it follows the remaining
flow, at every hop to the lowest next node ID and then to the lowest input position, until it
reaches a destination that still has flow to receive. The path takes as much as its edges, the
source and that destination allow, and the procedure repeats until no flow is left. The program
keeps the solved supply of each source, or the declared weights if the sources are `WEIGHTED`, so
forwarding the same total on the same service view reproduces the solution.

### Last-resort TE edges

Both traffic engineering (TE) models, `CentralizedTE` and `DistributedTE`, accept
`last_resort=g.eligibility(excluded_edges=...)`. It marks edges that should be used only when
needed, while the policy's own `eligibility` forbids edges altogether. The mask can mark only edges:
to discourage transit through a node, mark the edges that leave it. Mark both directions of a link
if both should be a last resort.

```python
g = graph(2, [(0, 1, 10, 1), (0, 1, 4, 2)])
cheap = g.eligibility(excluded_edges=[0])
for excluded, marked in [(None, None), (cheap, None), (None, cheap)]:
    model = ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED,
                              last_resort=marked)
    opts = ngc.EvaluationOptions(config(model), eligibility=excluded, offer=8,
                                 outputs=ngc.OutputOptions(edge_flows=True))
    r = ngc.evaluate_demand(g, 0, 1, opts)
    print(r.edge_flows.tolist(), r.total_cost, r.marginal_cost_curve)
```

```text
[8, 0] 8 [(1, 8)]
[0, 4] 8 [(2, 4)]
[4, 4] 12 [(2, 4), (1, 4)]
```

The cheap link alone can carry the offer of 8. Excluding it reduces delivery to 4. Marking it fills
the other link first and still delivers 8. The marginal cost then falls from 2 to 1, because the
first four units avoid the cheap link.

Every marked edge on a route counts once per unit of traffic for a controller without tunnels, and
once per tunnel for T1 and T2. The count is minimized before the ordinary cost, so a path with one
marked edge is preferred to a cheaper path with two. It never appears in reported costs or in cost
ceilings. Minimizing the total count does not maximize the number of routes that are free of marks:
one route with two marks and another with none count the same as two routes with one mark each, and
ordinary cost then decides.

Marks must not make tunnels worth less. If T1 with marks does not admit the whole offer, it also
computes its tunnels without them on the same state, and uses those if they admit more under
`LOSSLESS` or deliver more under `LOSSY`. If a tunnel of T2 with marks gets less than its share, the
controller also lays the tunnels without them, and uses those if they are planned with more in
total. No mixture of the two is tried. The choice of T2 follows the design and not the offer.

For example, T2 with `TunnelCount(2, up_to=True)` and a design of 8 on the two links above lays two
tunnels instead of one, because that puts 4 planned units on the marked link instead of 8.

## The result

`evaluate_demand` and the policy calls `place`, `evaluate`, `replace` and `forward` return a
`PlacementResult`. `evaluate_pairs` and [`apply_actions`](#several-demands-at-once) return a list of
them, and [`place_priority`](#placing-one-controlled-priority) returns one per claim. Some fields
describe the call itself, and others the state of the demand after it, summed over the current
[epoch](#epochs). An evaluation starts a new epoch, so there the two agree.

| Field | Meaning |
| --- | --- |
| `call_delivered` | units delivered by this call |
| `call_undelivered` | the offer minus `call_delivered`, or infinity for an infinite offer |
| `call_edge_drops` | units that this call lost on edges, as `[(EdgeId, units)]` |
| `call_source_drops` | units that this call lost outside edges: at a source without a usable route, or at a router further along the route whose next hops all have weight 0 |
| `delivery_delta` | the change in the demand's delivery, negative if it went down |
| `termination` | [how the call ended](#termination) |
| `routes_changed`, `weights_changed`, `reservations_changed` | [what changed in the installed program](#flags) |
| `requested` | the sum of the offers; infinity after an infinite one |
| `admitted`, `unadmitted` | how much of the request entered the network, and how much was refused; `unadmitted` is `None` after an infinite offer under `LOSSLESS` |
| `offered` | the traffic sent under `LOSSY`; `None` under `LOSSLESS` |
| `delivered` | units delivered to the destinations |
| `source_drops`, `edge_drops` | units lost outside edges, and per edge |
| `by_tunnel` | one `TunnelFlow` per tunnel of the program |
| `call_path_refused` | in a [priority](#placing-one-controlled-priority), the units that explicit weights refuse even with unlimited capacity |
| `plan` | the `TunnelPlan` of [T1](#t1-tunnels-set-up-by-their-heads) or [T2](#t2-tunnels-of-a-controller), including a single [shared set](#shared-lsp-sets) when captured, otherwise `None` |
| `total_cost` | for controllers without tunnels, the sum of cost times flow over the edges, otherwise `None` |
| `marginal_cost_curve` | for an unrestricted optimizing controller, [the cost of each further unit](#cost-curve-and-minimum-cut) |

Under `LOSSLESS` nothing is lost, so `admitted` equals `delivered`, and
`requested = delivered + unadmitted` for finite offers. Under `LOSSY` everything offered is
admitted, and `offered = delivered + source_drops + sum(edge_drops)`. `offered` equals `requested`
except in the first-hop experiment, where the request is infinite and the traffic sent is not.
`source_drops` counts all losses that happen on no edge, including those at a router further along
the route whose next hops all have weight 0.

`call_undelivered` is an amount and not a backlog: a later call does not retry it, and a `LOSSY`
call can be `COMPLETE` with some of its traffic undelivered.

A `TunnelFlow` has the tunnel's `entry_id`, `head` and `status`, the share of the traffic `assigned`
to it, what it `delivered` and its `total_edge_drops`. A tunnel with a path is `UP`. Both T1 and T2
report `INSUFFICIENT_BANDWIDTH` when they cannot set up a tunnel for lack of bandwidth. T1 can
also report `COST_CEILING_EXCEEDED`. In a [failure study](#failure-studies), a withdrawn tunnel
is `FAILED` and one still sending into a failure is `BLACKHOLED`.

### Optional outputs

Pass `OutputOptions` to request the fields that cost extra time or memory. They are `None` unless
requested.

| Option | Field |
| --- | --- |
| `edge_flows` | the policy's own traffic per edge |
| `edge_reservations` | the policy's own holds per edge; zeros for models that reserve nothing |
| `by_source` | one `SourceFlow` per input source in ascending node ID, including sources outside the roster |
| `program` | the installed [`ForwardingProgram`](#forwarding-programs), or the one that `evaluate` computed |
| `residual` | the free capacity of the whole ledger after the call |
| `saturated_boundary_edges` | the ledger's [saturation report](#the-ledger) for the policy's sources and mask |
| `min_cut` | a [minimum cut](#cost-curve-and-minimum-cut), if one is available |

To get the total traffic per edge, summed over all policies, use `ledger.carried()`. Adding up
`edge_flows` over the edges counts a unit once per hop and does not give the delivery.

A `SourceFlow` has `source`, `offered`, `admitted`, `delivered`, `source_drops` and
`total_edge_drops`. `by_source` and `by_tunnel` are two views of the same traffic, so do not add
them together. What a head loses because it has no usable tunnel appears in `by_source` only. The
rows of `by_source` add up to the totals with two exceptions, both under `LOSSY`: when the roster is
empty, and when all the remaining source weights of a replayed controller program are 0. In both
cases the whole offer is in the `source_drops` of the result, and the rows are zero.

### Termination

`termination` is the first of these that applies:

| Termination | When |
| --- | --- |
| `COMPLETE` | the offer is 0 |
| `NO_ROUTE` | the roster is empty |
| `NO_ACTIVE_WEIGHT` | the program has a usable route, but every weight that could send traffic is 0 |
| `COMPLETE` | under `LOSSY`, the whole finite offer was sent, whether or not it arrived; under `LOSSLESS`, the whole offer was admitted |
| `EXHAUSTED` | the network admitted less than the offer, or the offer was infinite |

`NO_ACTIVE_WEIGHT` covers `WEIGHTED` splits whose usable edges all have weight 0, programs in which
every route of positive weight has failed, and a `CentralizedTE` whose roster has only source
weights of 0. It does not cover a program without any usable tunnel, such as T1 with every tunnel
down. There each head loses its share, and the call ends `COMPLETE` under `LOSSY` or `EXHAUSTED`
under `LOSSLESS`.

```python
def show(r):
    print(r.call_delivered, r.termination.name, [(row.source, row.delivered) for row in r.by_source])

# Every tunnel down: five edges, the design 14 asks 7 per tunnel and no path has 7.
g = graph(4, [(0, 1, 6, 1), (0, 2, 6, 3), (1, 2, 4, 1), (1, 3, 6, 3), (2, 3, 6, 1)])
for admission in (ngc.Admission.LOSSY, ngc.Admission.LOSSLESS):
    all_down = ngc.FlowPolicyConfig(routing=ngc.DistributedTE(ngc.TunnelCount(2)), admission=admission)
    r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, all_down).replace(14, design_demand=14, outputs=ngc.OutputOptions(by_source=True))
    print(admission.name, [t.status.name for t in r.by_tunnel], r.call_source_drops, end=" ")
    show(r)

# One edge for source 1 to node 4.
g = graph(5, [(0, 2, 1, 1), (0, 3, 1, 1), (2, 4, 1, 1), (3, 4, 1, 1), (1, 4, 1, 1)])

# Weights from the residual where another demand holds the only edge: no positive weight.
ledger = ngc.FlowLedger(g)
ngc.FlowPolicy(ledger, 1, 4, config(ngc.ShortestPaths())).place(1)
weighted = ngc.FlowPolicyConfig(routing=ngc.ShortestPaths(allocation=ngc.RouteAllocation.WEIGHTED,
                                                          weight_basis=ngc.WeightBasis.RESIDUAL_SNAPSHOT))
show(ngc.FlowPolicy(ledger, 1, 4, weighted).place(1, outputs=ngc.OutputOptions(by_source=True)))
```

```text
LOSSY ['INSUFFICIENT_BANDWIDTH', 'INSUFFICIENT_BANDWIDTH'] 14 0 COMPLETE [(0, 0)]
LOSSLESS ['INSUFFICIENT_BANDWIDTH', 'INSUFFICIENT_BANDWIDTH'] 0 0 EXHAUSTED [(0, 0)]
0 NO_ACTIVE_WEIGHT [(1, 0)]
```

In the first two calls both T1 tunnels are down: each asks for 7 units, and no path has 7 free.
`LOSSY` sends the offer and loses it at the head, and `LOSSLESS` admits nothing. In the last call
another demand fills the only edge, so the weight taken from its free capacity is 0.

One case ends differently when it is replayed. A `CentralizedTE` with only zero source weights ends
`NO_ACTIVE_WEIGHT`, but a `Pinned` replay of its program, which contains no tunnel, ends `COMPLETE`
under `LOSSY` and `EXHAUSTED` under `LOSSLESS`.

### Flags

The three flags compare the program after the call with the one before it, where no program counts
as an empty one. `evaluate` reports what `replace` would change, and `place(0)` changes nothing.

| Flag | What it covers |
| --- | --- |
| `routes_changed` | the heads, tunnels and split routes, their order and their duplicates |
| `weights_changed` | the weights of sources, tunnels and next hops; a missing entry has weight 0 |
| `reservations_changed` | the bandwidth that T1 tunnels request or hold; a missing tunnel holds 0 |

They describe the program and not the amounts, so delivery and losses can change while all the flags
are false. A first program sets `routes_changed` even if it delivers nothing:

```python
# A first offer on a route whose only unit another demand holds.
g = graph(5, [(0, 2, 1, 1), (0, 3, 1, 1), (2, 4, 1, 1), (3, 4, 1, 1), (1, 4, 1, 1)])
ledger = ngc.FlowLedger(g)
ngc.FlowPolicy(ledger, 1, 4, config(ngc.ShortestPaths())).place(1)
pol = ngc.FlowPolicy(ledger, 1, 4, config(ngc.ShortestPaths()))
r = pol.place(1)
print(r.call_delivered, r.termination.name, r.routes_changed, r.weights_changed,
      [x.delivered for x in pol.records()])
```

```text
0 EXHAUSTED True True [0]
```

Similarly, a controller that moves traffic to other routes sets `routes_changed` even if it delivers
no more, and one that only changes the amount on a path sets `weights_changed`. When T2 changes the
planned bandwidth of its tunnels and nothing else, no flag is set. Of the policy calls, only `replace`
and `evaluate` of T1 can set `reservations_changed`.

### Cost curve and minimum cut

An unrestricted `CentralizedTE` with `OPTIMIZED` sources, that is, one without tunnels or a support,
also reports how expensive its traffic is and what limits it.

`marginal_cost_curve` lists `(cost, units)` pairs: how much each further unit adds to the total
cost, including the cost of rerouting earlier units. The sum of cost times units is `total_cost`.
With last-resort edges the pairs follow the order in which the units were added, without the marks,
so the cost can fall and even be negative.

`min_cut`, on request, lists the allowed edges of a minimum cut, the one closest to the sources, in
ascending EdgeId. Edges that were already full are included, although they add nothing to the value
of the cut. A cut exists only if the solve reached the maximum flow. If the offer stopped it
earlier, `min_cut` is `None`.

```python
g = graph(4, [(0, 1, 10, 1), (1, 3, 10, 1), (0, 2, 5, 2), (2, 3, 5, 2)])
ledger = ngc.FlowLedger(g)
pol = ngc.FlowPolicy(ledger, 0, 3, ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)))
want = ngc.OutputOptions(saturated_boundary_edges=True, min_cut=True)
r = pol.place(12, want)
print(r.call_delivered, r.marginal_cost_curve, r.min_cut, r.saturated_boundary_edges, r.termination.name)
r = pol.place(float("inf"), want)
print(r.call_delivered, r.marginal_cost_curve, r.min_cut, r.saturated_boundary_edges, r.termination.name)
print(r.requested, r.admitted, r.unadmitted, r.total_cost)
r = pol.forward(5, outputs=want)
print(r.call_delivered, r.total_cost, r.marginal_cost_curve, r.min_cut)
```

```text
12 [(2, 10), (4, 2)] None [0] COMPLETE
3 [(2, 10), (4, 5)] [0, 1] [0, 1] EXHAUSTED
inf 15 None 40
5 12 None None
```

The first 12 units fill the path of cost 2 and put 2 units on the path of cost 4, below the maximum,
so there is no cut. The second call adds 3 units and reaches the maximum of 15 for a total cost of
10 x 2 + 5 x 4 = 40. `forward(5)` sends 5 units over the installed paths by their weights,
`H(5, [10, 5]) = (4, 1)`, for a cost of 4 x 2 + 1 x 4 = 12. It solves nothing and reports neither a
curve nor a cut.

`place` reports the curve of everything the policy carries, and `evaluate` and `replace` that of
their own offer. `place(0)` repeats the curve that the last call left, which is `None` after a
`forward`, and reports no cut. If the roster is empty, all calls except `place(0)` report an empty
curve and an empty cut.

`saturated_boundary_edges` is available for every model and looks similar, but it is not a cut. It
is the [saturation report](#the-ledger) of the ledger, which ignores the destinations and can list
edges while the maximum has not been reached, as in the first call above.

## Programs and failures

### Failure studies

To study a failure, first decide how much of the network has reacted to it. Then either compute new
routes on the failed network or replay a program that was computed before the failure.

| Question | How to model it |
| --- | --- |
| What is lost before any router reacts? | `Pinned(program, black_holes=down)`, or `forward(offer, black_holes=down)` on a policy: [stale forwarding](#stale-forwarding-black-holes) |
| What if only some devices react, while every source keeps sending the same amount? | [`replay_forwarding`](#per-device-reaction-with-fixed-injection) with `local_repair` and `switchover` |
| What if my forwarding tables include branches that end in a drop? | [`replay_installed`](#installed-forwarding-replay) with the branch and drop columns of each table |
| What if every failed route is withdrawn, but no new one is computed? | `Pinned(program)` with the failure as the policy's `eligibility`: [replay](#replay-under-a-failure) |
| What if routing has converged? | evaluate the demand with the failure as `eligibility`, or use [`evaluate_edge_failures`](#interpreting-edge-failures) for each edge in turn |

Here `down = graph.eligibility(excluded_nodes=..., excluded_edges=...)` describes the failure.
Request the program with `OutputOptions(program=True)`, or read `policy.program`, before you model
the failure. On a shared ledger, remove the original policy before you place its replacement,
because a new policy is a separate demand.

### Forwarding programs

A `ForwardingProgram` is an immutable value that holds the routes and integer weights a policy
forwards by. It belongs to one graph and can be reused with `Pinned(program)` on any ledger of that
graph.

A total entering a program is first divided among its heads, equally or by captured source weights.
Each head then divides its share among its entries by highest averages over their weights. Entries
with identical routes stay separate and each take a share. A share that has no entry of positive
weight is lost at the head. Programs of `ShortestPaths`, T1, T2 and those built from routes divide
equally among the heads. Programs of controllers keep the source supplies that they solved for,
unless their sources are `EQUAL` or have declared weights.

`sources`, `destinations` and `source_weights` describe the input side, and `tunnels` lists the
tunnels. Split routes are not listed, so a program without tunnels can still carry traffic. Each
`Tunnel` has these fields:

| Field | Meaning |
| --- | --- |
| `entry_id` | its number in the program, also used by `FlowRecord` and `TunnelFlow` |
| `head`, `local_index` | its source, and its position among the entries of that source |
| `destination`, `edges`, `path_cost` | its path; `None` for a tunnel that could not be set up |
| `status` | `UP`, `INSUFFICIENT_BANDWIDTH` or `COST_CEILING_EXCEEDED` |
| `weight` | its weight in the split |
| `requested_bandwidth`, `reserved_bandwidth` | what a T1 tunnel asked for and what it holds; 0 in other programs |
| `planned_bandwidth` | what a T2 tunnel is planned with; 0 in other programs |

Entry numbers identify an entry within one program only. A program has no format for storing it or
sending it to another process.

To forward over your own routes, use `ForwardingProgram.from_routes(graph, sources, destinations,
routes, *, allocation=None, weight_basis=None, edge_weights=None,
residual=None)`. Each `RouteDefinition(head, route, *, weight=1)` gives a head a route and a weight.
A `Path` with one edge per hop becomes a tunnel, and a `PredecessorDAG` becomes a split route. Order
and duplicates are kept, and the position in the list is the `entry_id`. Sources without a route are
left out of the roster. For split routes, `allocation` can be `EQUAL` (the default) or `WEIGHTED`,
with the [weights](#splitting-and-admission) of `ShortestPaths`. `RESIDUAL_SNAPSHOT` needs the free
capacity in `residual`.

#### Supplied DAGs: from_dag

`ForwardingProgram.from_dag(graph, sources, destinations, dag, *, allocation=None,
weight_basis=None, edge_weights=None, residual=None)` builds one program in which all the sources
share the routes of one DAG. It pools the sources at common routers in the same way as
[`ShortestPaths`](#pooled-sources), while every split route given to `from_routes` splits its own
traffic separately. Sources that reach no destination in the DAG are left out of the roster.

```python
g = graph(4, [(0, 2, 10, 1), (1, 2, 10, 1), (2, 3, 1, 1), (2, 3, 1, 1)])
dag = ngc.PredecessorDAG.from_csr(g, [0, 0, 0, 2, 4], [0, 1, 2, 2], [0, 1, 2, 3])
pooled = ngc.ForwardingProgram.from_dag(g, [0, 1], 3, dag)
separate = ngc.ForwardingProgram.from_routes(g, [0, 1], 3, [ngc.RouteDefinition(0, dag), ngc.RouteDefinition(1, dag)])
for name, prog in (("from_dag", pooled), ("from_routes", separate)):
    cfg = ngc.FlowPolicyConfig(routing=ngc.Pinned(prog))
    print(name, prog.tunnels, ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 3, cfg).place(float("inf")).call_delivered)
sp = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 3, config(ngc.ShortestPaths())).place(float("inf"))
print("ShortestPaths", sp.call_delivered)
```

```text
from_dag () 2
from_routes () 1
ShortestPaths 2
```

Two sources meet at node 2, which has two links of 1 to the destination. `from_dag` splits the two
arriving units once, one per link. With separate routes, each unit goes to the first link, and only
one of them fits.

#### Replay under a failure

When a `Pinned` policy has an `eligibility`, everything the program loses is withdrawn, and nothing
new is computed:

- A tunnel that touches an excluded node or edge is `FAILED` and gets no traffic. A tunnel that
  was never set up stays down.
- A split route loses its excluded edges and the branches that no longer lead to a destination.
- A head that can no longer reach a destination leaves the roster, and with equal sources the others
  take over its share. A head that could still reach one, but has no surviving entry, keeps its
  share and loses it.

Whether a head can still reach a destination is judged on the routes that the original policy could
have used. For T1, T2 and `CentralizedTE` without a support this is the whole topology under that
policy's own exclusions. For `ShortestPaths`, supplied routes and controllers with a support it is
their routes or support.

Weights stay as they were. Lost capacity does not withdraw a route: a tunnel over a full edge stays
`UP`, and under `LOSSY` the edge drops its traffic.

If the heads that remain all have a captured source weight of 0, a positive offer is lost at the
sources and the call ends [`NO_ACTIVE_WEIGHT`](#termination).

#### Stale forwarding: black holes

`Pinned(program, black_holes=down)` and `forward(offer, black_holes=down)` leave the program
entirely unchanged and drop the traffic that reaches a failed node or edge. Every router still
splits over all its next hops. Traffic to a failed node is dropped on the edge that enters it, and a
failed source loses its own share. A tunnel that runs into a black hole is reported as `BLACKHOLED`.
On its way to the failure, the lost traffic uses capacity like any other traffic, so it can displace
traffic that would have arrived. It uses none on the failed edge and behind it. Under `LOSSLESS`,
only totals that put nothing on a black hole are admitted.

If an element is both excluded by the policy's `eligibility` and a black hole, the exclusion
applies.

```python
# Two parallel edges of 4 and 8: the duplicate tunnel takes its own share.
g = graph(2, [(0, 1, 4, 1), (0, 1, 8, 1)])
def tunnel(g, head, edges, weight=1):
    return ngc.RouteDefinition(head, ngc.Path(g, [[e] for e in edges]), weight=weight)
def pinned(program, admission=ngc.Admission.LOSSLESS, black_holes=None):
    return ngc.FlowPolicyConfig(routing=ngc.Pinned(program, black_holes=black_holes),
                                admission=admission)
for routes in ([tunnel(g, 0, [0]), tunnel(g, 0, [1]), tunnel(g, 0, [1])],
               [tunnel(g, 0, [0]), tunnel(g, 0, [1])]):
    prog = ngc.ForwardingProgram.from_routes(g, 0, 1, routes)
    r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 1, pinned(prog)).place(float("inf"))
    print(r.call_delivered, [(t.entry_id, t.assigned) for t in r.by_tunnel])

# Two tunnels 0 -> 1 -> 3 and 0 -> 2 -> 3, every edge 10: node 2 fails.
g = graph(4, [(0, 1, 10, 1), (0, 2, 10, 1), (1, 3, 10, 1), (2, 3, 10, 1)])
prog = ngc.ForwardingProgram.from_routes(g, 0, 3, [tunnel(g, 0, [0, 2]), tunnel(g, 0, [1, 3])])
down = g.eligibility(excluded_nodes=[2])
lossy = pinned(prog, ngc.Admission.LOSSY)
r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, lossy, down).replace(10)
print("repair", r.call_delivered, [(t.status.name, t.assigned) for t in r.by_tunnel])
r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, pinned(prog, ngc.Admission.LOSSY, down)).replace(10)
print("stale", r.call_delivered, r.call_edge_drops, [(t.status.name, t.assigned) for t in r.by_tunnel])
print("stale lossless", ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, pinned(prog, black_holes=down))
      .place(float("inf")).call_delivered)
```

```text
12 [(0, 4), (1, 4), (2, 4)]
8 [(0, 4), (1, 4)]
repair 10 [('UP', 10), ('FAILED', 0)]
stale 5 [(1, 5)] [('UP', 5), ('BLACKHOLED', 5)]
stale lossless 1
```

The first two lines show that duplicate tunnels are kept: with three tunnels over two links the
program carries 12 units, and with two it carries 8. In the second network, node 2 fails. After the
replay under a failure, the head sends all 10 units over the surviving tunnel. With stale forwarding
it still splits 5 and 5, and the second half is dropped on edge 1, which leads to node 2. A lossless
replay admits 1 unit, since a second one would go to the black hole.

The program of a controller can be replayed in the same way. The share of a failed tunnel moves to
the head's other tunnels:

```python
g = graph(4, [(0, 1, 2, 1), (0, 2, 10, 1), (1, 3, 2, 1), (2, 3, 10, 1)])
solved = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)))
prog = solved.replace(12, outputs=ngc.OutputOptions(program=True)).program
print([(t.entry_id, list(t.edges), t.weight) for t in prog.tunnels], prog.source_weights)
r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, pinned(prog, ngc.Admission.LOSSY),
                   g.eligibility(excluded_edges=[2])).replace(12)
print(r.call_delivered, r.call_edge_drops, [(t.status.name, t.assigned, t.delivered) for t in r.by_tunnel])
```

```text
[(0, [0, 2], 2), (1, [1, 3], 10)] ((0, 12),)
10 [(1, 2)] [('FAILED', 0, 0), ('UP', 12, 10)]
```

The head sends its 12 units over the second tunnel, which has room for 10 and drops 2.

#### Per-device reaction with fixed injection

`replay_forwarding(graph, replays, *, down=None, local_repair=(), switchover=(), capacities=None)`
sends fixed amounts of traffic over installed programs. It computes no routes, admits nothing again
and changes no ledger. Each `ForwardingReplay(program, injections, *, synthetic_ingress=())` gives
the `(source, amount)` pairs of one demand. Name each source at most once; sources you leave out
send nothing. The amounts of one demand must add up to less than `2^62`. You state separately which
devices react to the failure `down`:

- A router in `local_repair` removes failed next hops from each of its groups in which another next
  hop is left. The remaining ones keep their weights and order. If none is left, the router keeps
  the old split and loses the traffic. A router does not install alternatives and does not change
  the groups of other routers.
- A head in `switchover` withdraws the tunnels that cross a failed node or edge, which are then
  `FAILED`, and splits over the rest. If nothing is left, its traffic is lost at the source. At a
  head that does not switch over, the affected tunnels are `BLACKHOLED` and lose their traffic at
  the first failed element.
- A source that is itself down loses its own share.

`capacities` gives the available units per edge, up to the capacity of the graph, which is also the
default. A capacity of 0 models a loss that the devices do not notice: traffic is dropped there, and
no split or tunnel changes.

```python
g = graph(2, [(0, 1, 2, 1), (0, 1, 10, 1)])
opts = ngc.EvaluationOptions(config(ngc.ShortestPaths()), offer=4,
                             outputs=ngc.OutputOptions(program=True))
installed = ngc.evaluate_demand(g, 0, 1, opts).program
row = ngc.ForwardingReplay(installed, [(0, 4)])
down = g.eligibility(excluded_edges=[1])
for senders in ([], [0], [1]):
    delivery, = ngc.replay_forwarding(g, [row], down=down, local_repair=senders)
    print(senders, delivery.delivered, delivery.edge_drops)
```

```text
[] 2 ((1, 2),)
[0] 2 ((0, 2),)
[1] 2 ((1, 2),)
```

The second of two equal-cost links fails. While nothing reacts, the 2 units sent to it are lost.
When node 0 repairs its group, all 4 units go to the first link, which can carry only 2, so the loss
moves there. Repair at the receiving node 1 has no effect.

The result has one `ForwardingDelivery` per replay, in input order, with `delivered`, `edge_flows`,
`edge_drops`, `source_drops`, `by_source` and `by_tunnel`. A full link is shared among the replays
by highest averages, with ties in input order. To serve a lower priority afterwards, subtract the
loads of the first call from the capacities of the next.

If one artificial head pools several physical sources, `synthetic_ingress` lists the edges that lead
from it to them. The program then belongs to the artificial head, but every tunnel has to start on
one of these edges, and the physical source at its end decides about `switchover` and keeps its own
traffic.

#### Installed forwarding replay

`replay_installed(capacities, programs, demands)` runs a caller's installed forwarding tables
with the same capacity division as `replay_forwarding`. A route program represents ways to
reach a destination and omits branches that cannot reach it. An installed table can contain
those branches. Traffic uses capacity on every edge it traverses before a local drop.

Each table has five signed 32-bit integer columns `(nodes, offsets, edges, successors, reasons)`.
`nodes` gives the caller's nonnegative node identifier at each vertex, in topological order.
`offsets` has one more entry than `nodes`, starts with zero and never decreases. It ends at
the common length of `edges`, `successors` and `reasons`. The branches of vertex `v` occupy
`offsets[v]:offsets[v + 1]` in those three columns. Each nonnegative edge indexes `capacities`.
A vertex without branches delivers. At other vertices, whole units are divided equally among
the branches, with the first branches taking the remainder.

- Reason 0 means the branch uses an edge and continues at a later vertex. Each directed
  edge may appear as such a branch at most once in a table.
- A positive reason is a caller-defined drop. Its successor is `-1`. Its edge is the
  direction on which the units were offered, or `-1` for a drop at the node itself.
  Such branches consume no capacity.

A demand has four integers `(program, source_position, priority, units)`. Positions are numbered
from zero. The source position is a signed 32-bit integer and the priority a signed 64-bit integer.
Amounts and capacities are in `[0, 2^62)`. A program record with a different number of columns or
a demand record with a different number of integers raises `TypeError` in Python.
Lower numeric priorities take precedence.
Within a priority, full edges divide their capacity by highest averages, with ties in
demand input order.

The result is `(remaining, deliveries)`. For each demand, in input order,
`deliveries` gives `(delivered, branches)`. Each branch with a positive offer contributes
`(branch_index, edge, node, reason, offered, carried)`, in table order. The difference
between offered and carried is lost at that branch. Reason 0 attributes this difference to
capacity. The caller interprets every positive reason and node identifier.

Here node 0 has two branches. The first goes to node 1 over edge 0, which can carry two units.
The second drops traffic at node 0 with reason 1.

```python
table = ([0, 1], [0, 2, 2], [0, -1], [1, -1], [0, 1])
remaining, deliveries = ngc.replay_installed([2], [table], [(0, 0, 0, 7)])
print(remaining, deliveries)
```

```text
(0,) ((2, ((0, 0, 0, 0, 4, 2), (1, -1, 0, 1, 3, 0))),)
```

Of the four units offered to edge 0, two arrive and two are lost to capacity. The other three
units are dropped locally.

## Shared capacity

### The ledger

A `FlowLedger(graph, service_baseline=None, *, reservation_baseline=None)` keeps two separate
accounts per edge. Carried traffic reduces the **residual** capacity, which forwarding uses. The
holds of T1 tunnels reduce the **unreserved** bandwidth, which only tunnel setup uses. The two are
never added: a tunnel can carry more than it holds, and other traffic can use bandwidth that is
held. Nothing polices or preempts traffic.

Both accounts start at the capacities of the graph. To model load from outside the library, supply
lower baselines, as units per edge in EdgeId order.

```python
g = graph(2, [(0, 1, 10, 1)])
ledger = ngc.FlowLedger(g)
t1 = ngc.FlowPolicy(ledger, 0, 1, ngc.FlowPolicyConfig(routing=ngc.DistributedTE(ngc.TunnelCount(1))))
t1.replace(4, design_demand=6)
print(ledger.carried().tolist(), ledger.residual().tolist(),
      ledger.reserved().tolist(), ledger.unreserved().tolist())
print(ngc.FlowPolicy(ledger, 0, 1, config(ngc.ShortestPaths())).place(10).call_delivered)
```

```text
[4] [6] [6] [4]
6
```

The tunnel holds 6 units and carries 4 on a link of 10. This leaves a residual of 6 and unreserved
bandwidth of 4. The second demand is limited only by the residual and places 6.

- `carried()`, `residual()`, `reserved()` and `unreserved()` return copies as `int64[E]` arrays.
- `records()` lists the traffic on the ledger as `FlowRecord` snapshots, and `record(flow_id)`
  returns one of them or raises `ValueError` if it no longer exists. A FlowId is a pair of the
  ledger's number and a number within the ledger that is never used again.
- `saturated_boundary_edges(sources, eligibility=None)` reports where traffic from the sources meets
  full edges. It follows edges with free capacity from the sources and lists the full ones that lead
  out of the area it can reach, leaving out edges of capacity 0. Because it ignores destinations, it
  can be empty although the policy can place no more, and it can list edges while more traffic would
  still fit.
- `graph()` returns the graph.

For T1, T2 and `Pinned` there is one record per program entry, named by `entry_id`, and for the
other models one per roster source. Entries that carry nothing, such as a tunnel that is down, have
a record too. A record gives its `flow_id`, `policy_id`, `sources`, `destinations`, `admission`,
`route` as a `PredecessorDAG`, `min_route_cost` as the cost of the cheapest path in that route,
`offered` (under `LOSSY`), `delivered`, `edge_flows`, `edge_drops` and `edge_reservations`. The
route of a tunnel that is down is empty and has no cost. For `CentralizedTE` without tunnels, the
route consists of the edges that carry the source's share, so it is empty for a source that sends
nothing. For `ShortestPaths` splitting, T1 and T2, all the traffic of a record travels at
`min_route_cost`, so adding up `delivered` by that cost shows how much traffic travels at each cost.

Traffic is placed and removed by policies. If a policy object is deleted without calling `remove()`,
its traffic stays on the ledger as an **orphan** record that nobody can change.
`ledger.reset(service_baseline=None, *, reservation_baseline=None)` clears such records and sets new
baselines, and `copy.copy(ledger)` makes an independent ledger with the same records and holds. Both
are refused while a policy is bound to the ledger.

### Policies

`FlowPolicy(ledger, sources, destinations, config, eligibility=None, cache=None)` represents one
demand on a ledger. Sources and destinations are node IDs or sequences of them.

| Task | Call |
| --- | --- |
| Add traffic to what the demand already sends | [`place(offer)`](#the-placement-call), except for T1 and T2 |
| See what a new offer would deliver, without changing anything | [`evaluate(offer)`](#operations-evaluate-replace-and-forward) |
| Compute routes again and replace the demand's traffic | [`replace(offer)`](#operations-evaluate-replace-and-forward) |
| Send a new offer over the installed routes | [`forward(offer)`](#operations-evaluate-replace-and-forward) |
| Release the demand's traffic and holds | [`remove()`](#epochs) |
| Read the current state | `delivered()`, `records()`, `record(flow_id)`, `program`, `config` |

Every call either takes effect completely or raises an exception and [changes
nothing](#failures-threads-and-lifetimes).

### The placement call

`place(offer, outputs=None)` adds an offer, which is a number of units or `float('inf')`. An offer
of 0 changes nothing and reports the current state. The first positive offer of an epoch prepares
the program and creates the demand's records, even if nothing can be delivered yet. A `place` never
reduces what the demand delivers.

How repeated calls add up depends on the admission:

- **`LOSSLESS`** aims for the amount already delivered plus the new offer, and admits the largest
  total up to that which fits. Units refused earlier are not offered again. If nothing else on the
  ledger has changed, `place(a)` followed by `place(b)` gives the same allocation as `place(a + b)`.
- **`LOSSY`** sends only the new units, over the capacity that is left. The sources [continue their
  round robin](#continuing-round-robin-across-calls), and every router splits the new traffic on its
  own. Traffic lost earlier is not sent again, so two calls are not equivalent to one.

```python
g = graph(3, [(0, 2, 1, 1), (1, 2, 3, 1)])
for admission in (ngc.Admission.LOSSLESS, ngc.Admission.LOSSY):
    pol = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 2, config(ngc.ShortestPaths(), admission=admission))
    calls = [pol.place(v) for v in (3, 1)]
    print(admission.name, [(r.call_delivered, r.call_edge_drops) for r in calls], calls[-1].delivered)
```

```text
LOSSLESS [(2, []), (0, [])] 2
LOSSY [(2, [(0, 1)]), (1, [])] 3
```

Two sources have links of 1 and 3. Under `LOSSLESS`, 3 units would be split 2 and 1, which the first
link cannot carry, so only 2 are admitted. The next call aims for 2 + 1 = 3 units, meets the same
limit and delivers nothing. Under `LOSSY`, the first call sends 2 and 1 and drops one unit on the
first link. The second call sends one more unit, which belongs to source 1 and arrives.

After an infinite offer, a finite one is refused until the next epoch, because their sum has no
meaning.

### Epochs

An epoch begins when a policy is created and again at every `replace`, `forward` or `remove`. Within
an epoch the offers of `place` add up. The routes and weights of `ShortestPaths` with `EQUAL` or
`WEIGHTED` allocation stay as they were prepared, and a pinned program does not change. A
controller, including `ShortestPaths` with `OPTIMIZED` allocation, solves again at every positive
`place`, for the amount that it has already delivered plus the new offer, so its program can change
within an epoch. `remove()` also takes the demand's traffic and holds off the ledger and clears its
program, so the next offer computes new routes. New records get new numbers.

```python
g = graph(4, [(0, 1, 10, 1), (1, 3, 10, 1), (0, 2, 2, 1), (2, 3, 2, 1)])
ledger = ngc.FlowLedger(g)
pol = ngc.FlowPolicy(ledger, [0, 1], 3, config(ngc.ShortestPaths()))
for v in (1, 1, 0):
    r = pol.place(v)
    print(v, r.call_delivered, r.routes_changed, [(x.flow_id[1], x.delivered) for x in pol.records()])
pol.remove()
r = pol.place(1)
print(1, r.call_delivered, r.routes_changed, [(x.flow_id[1], x.delivered) for x in pol.records()])
```

```text
1 1 True [(0, 1), (1, 0)]
1 1 False [(0, 1), (1, 1)]
0 0 False [(0, 1), (1, 1)]
1 1 True [(2, 1), (3, 0)]
```

The first unit goes to source 0 and the second to source 1. Both records exist after the first call.
After `remove()` the round robin starts again at source 0, and the records have new numbers.

#### Continuing round robin across calls

Within an epoch, `LOSSY` offers continue the round robin over the sources where the previous one
stopped. For three sources, 5 units give `[2, 2, 1]`, and the sixth unit goes to the third source.
In general, `v` new units after `x` earlier ones add `RR(x + v, k) - RR(x, k)`, so the sources have
always received exactly the split of the cumulative offer. Captured source weights work in the same
way with `H` in place of `RR`.

### Operations: evaluate, replace and forward

These three calls take the whole offer of the demand instead of an increment. Each starts from the
ledger as it would be without the policy's own traffic and, for T1 setup, without its holds.

| Call | What it does |
| --- | --- |
| `evaluate(offer, *, design_demand=None, outputs=None)` | computes routes and forwards the offer, and publishes nothing |
| `replace(offer, *, design_demand=None, outputs=None)` | does the same, then installs the new program and replaces the demand's records and holds |
| `forward(offer, *, black_holes=None, outputs=None)` | sends the offer over the installed program without computing routes or setting up tunnels, then replaces the records; `black_holes` makes the forwarding [stale](#stale-forwarding-black-holes) for this call |

Delivery can go down, and `delivery_delta` reports the change. `replace` and `forward` begin a new
epoch, which a later `place` continues. `forward` needs an installed program. `Pinned`, whose
program never changes, uses `replace` instead.

`design_demand` applies to T1 and T2 only and defaults to the offer. T1 needs a finite design, while
T2 accepts `float('inf')` and then plans each tunnel with as much as still fits.

```python
g = graph(2, [(0, 1, 10, 1), (0, 1, 10, 1)])
ledger = ngc.FlowLedger(g)
pol = ngc.FlowPolicy(ledger, 0, 1, config(ngc.ShortestPaths()))
r = pol.replace(6)
print(r.call_delivered, [x.flow_id[1] for x in pol.records()])
r = pol.evaluate(12)
print(r.call_delivered, r.delivery_delta, ledger.carried().tolist())
r = pol.replace(4)
print(r.call_delivered, r.delivery_delta, [x.flow_id[1] for x in pol.records()])
r = pol.forward(7)
print(r.call_delivered, r.routes_changed, r.weights_changed, ledger.carried().tolist())
```

```text
6 [0]
12 6 [3, 3]
4 -2 [1]
7 False False [4, 3]
```

### Several demands at once

    apply_actions(ledger, actions, *, mode=BatchMode.ORDERED, outputs=None) -> list[PlacementResult]
    Place(policy, offer)
    Replace(policy, offer, *, design_demand=None)
    Forward(policy, offer, *, black_holes=None)

`apply_actions` runs calls of several policies of one ledger as one operation. Either all of them
take effect, or an exception leaves the ledger and every policy unchanged. Refused offers, losses
and tunnels that stay down are ordinary results and do not stop the list. Each policy can appear
once, and the results are in input order.

With **`BatchMode.ORDERED`** the actions run one after another, each on the state that the earlier
ones left. Policies later in the list keep their old traffic until their turn comes. The first
actions are therefore served first. A hold does not protect a later action, because it reserves
bandwidth for setup and not for traffic.

With **`BatchMode.SIMULTANEOUS`** all the traffic is forwarded at the same time. The old traffic of
all participants is released first, and demands that meet on a full edge [share
it](#losses-on-shared-edges). This mode forwards on fixed routes, so it accepts:

- `Replace` for `ShortestPaths` with `EQUAL` or `WEIGHTED` splitting and for `Pinned`;
- `Forward` for `ShortestPaths`, T1 and T2 policies that have an installed program.

Every policy must be `LOSSY` and every offer finite. A controller without tunnels is always
`LOSSLESS`, so give its program to a `LOSSY` `Pinned` policy to include it.

```python
# Two ECMP demands of 10 on one edge of 10, at the same time and one after the other.
g = graph(2, [(0, 1, 10, 1)])
ecmp = ngc.FlowPolicyConfig(routing=ngc.ShortestPaths(), admission=ngc.Admission.LOSSY)
for mode in (ngc.BatchMode.SIMULTANEOUS, ngc.BatchMode.ORDERED):
    led = ngc.FlowLedger(g)
    a = ngc.FlowPolicy(led, 0, 1, ecmp)
    b = ngc.FlowPolicy(led, 0, 1, ecmp)
    res = ngc.apply_actions(led, [ngc.Replace(a, 10), ngc.Replace(b, 10)], mode=mode)
    print(mode.name, [r.call_delivered for r in res], [r.call_edge_drops for r in res])

# Edges 0: 0 -> 2 of 5, 1: 1 -> 2 of 10, 2: 2 -> 3 of 10; a from 0 and b from 1, 5 each.
g = graph(4, [(0, 2, 5, 1), (1, 2, 10, 1), (2, 3, 10, 1)])
led = ngc.FlowLedger(g)
a, b = (ngc.FlowPolicy(led, s, 3, ecmp) for s in (0, 1))
out = ngc.OutputOptions(residual=True, saturated_boundary_edges=True)
for r in ngc.apply_actions(led, [ngc.Replace(a, 5), ngc.Replace(b, 5)],
                           mode=ngc.BatchMode.SIMULTANEOUS, outputs=out):
    print(r.call_delivered, r.residual.tolist(), r.saturated_boundary_edges)
```

```text
SIMULTANEOUS [5, 5] [[(0, 5)], [(0, 5)]]
ORDERED [10, 0] [[], [(0, 10)]]
5 [0, 5, 0] [0]
5 [0, 5, 0] [2]
```

Forwarded at the same time, the two demands share the edge equally. One after the other, the first
takes all of it. In the second list, both results show the residual after the whole list, but each
has its own saturated boundary. Demand a reaches nothing beyond its full first link, while demand b
reaches node 2, whose exit is full.

With `ORDERED`, `residual` and `saturated_boundary_edges` describe the state after each action. The
order of a `SIMULTANEOUS` list does not affect the outcome. Each participant's black holes affect
only its own traffic. When a participant is removed later, the others keep their traffic as it is
until they are forwarded again.

### Losses on shared edges

When `LOSSY` traffic exceeds the free capacity of an edge, the edge carries as much as it can. That
amount is divided by [highest averages](#splitting-whole-units) over what arrives, in three steps:
first among the demands, then among the sources of each demand, then among the tunnels of each
source. Dividing by demand first means that a demand gains nothing by spreading its traffic over
more tunnels. Ties go to the demand whose policy was created first, whatever its position in a list,
and within a demand to the lower source and then to the earlier tunnel.

```python
def at_once(capacity, offers):
    """One link 0 -> 1; each offer is its own ECMP demand, all forwarded at the same time."""
    g = graph(2, [(0, 1, capacity, 1)])
    ledger = ngc.FlowLedger(g)
    demands = [ngc.FlowPolicy(ledger, 0, 1, config(ngc.ShortestPaths(), admission=ngc.Admission.LOSSY))
               for _ in offers]
    results = ngc.apply_actions(ledger, [ngc.Replace(d, x) for d, x in zip(demands, offers)],
                                mode=ngc.BatchMode.SIMULTANEOUS)
    return [r.call_delivered for r in results]

print(at_once(9, [8, 4]), at_once(3, [5, 1, 1]))
g = graph(2, [(0, 1, 1, 1)])
ledger = ngc.FlowLedger(g)
a_program = ngc.ForwardingProgram.from_routes(g, 0, 1, [tunnel(g, 0, [0]), tunnel(g, 0, [0])])
b_program = ngc.ForwardingProgram.from_routes(g, 0, 1, [tunnel(g, 0, [0])])
a = ngc.FlowPolicy(ledger, 0, 1, pinned(a_program, ngc.Admission.LOSSY))   # created first
b = ngc.FlowPolicy(ledger, 0, 1, pinned(b_program, ngc.Admission.LOSSY))
rb, ra = ngc.apply_actions(ledger, [ngc.Replace(b, 2), ngc.Replace(a, 2)], mode=ngc.BatchMode.SIMULTANEOUS)
print(ra.call_delivered, [t.delivered for t in ra.by_tunnel], rb.call_delivered)
```

```text
[6, 3] [3, 0, 0]
1 [1, 0] 0
```

Demands of 8 and 4 on a link of 9 get `H(9, [8, 4]) = (6, 3)`. Demands of 5, 1 and 1 on a link of 3
get `(3, 0, 0)`, because even the third unit of the first demand has the quotient 5/3, above the 1
of the others. In the last case, two demands of 2 compete for one unit. The tie goes to demand a,
which was created first, and within it to its first tunnel.

An edge can only lose traffic that reaches it, so the edges are evaluated in the order in which
traffic flows through them. Two refinements make the result independent of irrelevant detail:

- A demand, tunnel or branch that carries nothing, because its share rounds to 0 or lies behind a
  black hole, takes no part in the calculation and cannot change the result of others.
- If the same traffic crosses several edges of equal free capacity in a row, with nothing joining,
  leaving or splitting in between, the loss is reported on the first of them. Dividing a link into
  two in series therefore changes nothing.

```python
# Only tunnel 0 crosses edge 2, which can carry two units.
g = graph(4, [(0, 1, 10, 1), (0, 2, 10, 1), (1, 3, 2, 1), (2, 3, 10, 1)])
prog = ngc.ForwardingProgram.from_routes(g, 0, 3, [tunnel(g, 0, [0, 2]), tunnel(g, 0, [1, 3])])
r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, pinned(prog, ngc.Admission.LOSSY)).place(12)
print(r.call_delivered, r.call_edge_drops, [(t.assigned, t.delivered, t.total_edge_drops) for t in r.by_tunnel])

# One edge of 9 shared by two tunnels of weights 2 and 1: the offer splits 8 and 4, the edge 6 and 3.
g = graph(2, [(0, 1, 9, 1)])
prog = ngc.ForwardingProgram.from_routes(g, 0, 1, [tunnel(g, 0, [0], 2), tunnel(g, 0, [0], 1)])
r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 1, pinned(prog, ngc.Admission.LOSSY)).place(12)
print(r.call_delivered, [(t.assigned, t.delivered, t.total_edge_drops) for t in r.by_tunnel])

# Two tunnels cross edges X (e0, 1 unit) and Y (e3, 2 units) in opposite orders, weights 1 and 2.
g = graph(6, [(0, 1, 1, 1), (1, 2, 1000, 1), (1, 5, 1000, 1), (2, 3, 2, 1), (3, 0, 1000, 1),
              (3, 5, 1000, 1), (4, 0, 1000, 1), (4, 2, 1000, 1)])
prog = ngc.ForwardingProgram.from_routes(
    g, 4, 5, [tunnel(g, 4, [6, 0, 1, 3, 5], 1), tunnel(g, 4, [7, 3, 4, 0, 2], 2)])
try:
    ngc.FlowPolicy(ngc.FlowLedger(g), 4, 5, pinned(prog, ngc.Admission.LOSSY)).place(3)
except ngc.ForwardingConvergenceError as error:
    print(error)
```

```text
8 [(2, 4)] [(6, 2, 4), (6, 6, 0)]
9 [(8, 6, 2), (4, 3, 1)]
lossy forwarding iteration entered a period-2 cycle
```

In the first program, one tunnel meets a second link of 2 and drops 4 of its 6 units there. In the
second, tunnels of weights 2 and 1 bring 8 and 4 units to a link of 9 and keep 6 and 3.

**Cycles.** The third program shows a case without a natural order. Tunnel 0 crosses edge X and then
Y, tunnel 1 crosses Y and then X, and both edges can drop traffic, so each waits for the other. The
library then calculates the affected edges in rounds. The first round starts from nothing carried,
and each round sends the full offers again and computes all these edges from what the previous round
carried. The calculation ends when a round repeats the one before it. Here that never happens:

| Round | Arriving at X from tunnels 0, 1 | X carries | Arriving at Y from tunnels 0, 1 | Y carries |
| --- | --- | --- | --- | --- |
| 1 | 1, 0 | 1, 0 | 0, 2 | 0, 2 |
| 2 | 1, 2 | 0, 1 | 1, 2 | 1, 1 |
| 3 | 1, 1 | 1, 0 | 0, 2 | 0, 2 |

Round 3 repeats round 1, so the rounds alternate between two states, and the call raises
`ForwardingConvergenceError` with `reason == "period-2"`. Its `edges` lists the edges of the
cycle. A `reason` of `"round-limit"` means that the rounds repeat a longer series of states, or that
they reached their limit of 64 per edge in the cycle. The error means that the iteration found no
answer, not that none exists.

An answer inside a cycle is the state that these rounds reach from nothing carried, and another
steady state can exist. Links share by whole units, so the order of the tunnels or claims decides ties,
and in a cycle a tie can decide more than one unit. In rare cases one order has an answer and another
raises the error. The error is therefore never replaced by a guess: what such a cycle loses is unknown. Let X carry 3 units, Y 2 and Z 1, and let three tunnels bring 3 units over Y,
Z, X, 1 over Z, Y, X and 3 over X, Z, Y, with ties decided in this order. The rounds end where
nothing is delivered. If the first tunnel delivers 1 unit, that state repeats itself as well.

The model divides steady traffic in whole units. It has no queues, buffers or retransmissions.

## Tunnels

T1 and T2 both give each head a number of tunnels, each of which follows one path. They differ in
who places the tunnels and whether bandwidth is held:

| | T1: `DistributedTE` | T2: `CentralizedTE` with `tunnel_count` |
| --- | --- | --- |
| Placement | each head finds paths for its own tunnels, one at a time | one controller finds the paths, one tunnel at a time, for all heads and all LSP sets of a priority |
| Target bandwidth of a tunnel | the head's design share divided by its tunnel count | the head's share of [available bandwidth](#sharing-the-room) divided by its tunnel count |
| What the network does with it | holds it on every link of the path | nothing: it is only planned |
| If it fits on no path | the tunnel stays down | the tunnel is planned with the largest bandwidth that fits |
| Tunnel count | given | given, or chosen for each head up to a limit |

In both models the offer is split equally among the heads of the roster, and each head's share
equally among its tunnels that are up. What one head cannot carry is never moved to another head:
`LOSSY` loses it, and `LOSSLESS` [stops
there](#equal-source-allocation-and-a-source-that-cannot-pass-anything). A tunnel can carry more
than its hold or planned bandwidth if there is capacity.

Both models set up their tunnels in `replace` and `evaluate`, for the `design_demand` or, without
one, for the offer. They have no incremental `place`. An offer of 0 still sets up the tunnels of a
given design. `forward` sends another offer over the existing tunnels and keeps their plan and
holds. There is one record per tunnel, and `result.plan` is a `TunnelPlan` that describes the setup.
A tunnel count is at most 10000, and tunnels of one head may share links or whole paths.

**An upper bound.** A tunnel delivers at most the smallest residual capacity on its path, whatever
it is planned with. A head therefore delivers at most its tunnel count times the capacity of its
widest path. Six demands with one head and one tunnel each, whose widest paths have 800 Gb/s,
deliver at most 4,800 Gb/s together. They can deliver less, because their paths may compete for the
same links. Excluding links only removes paths, so the bound also holds after a failure.

### T1: tunnels set up by their heads

`DistributedTE(TunnelCount(N))` models RSVP-TE without a controller. The design demand is divided
equally among the heads and each share equally among the N tunnels of the head, in whole units. The
result is the bandwidth that each tunnel requests. The heads then take turns: in each round, every
head in ascending node ID tries to set up its next tunnel.

One attempt is a constrained shortest path first (CSPF) search. It considers the links whose
unreserved bandwidth is at least the request, or at least `min_unreserved_bandwidth` if that is
larger, and takes the [canonical shortest path](#the-canonical-single-path) to a destination.
`tie_break` and `parallel_edges` apply as usual, with the unreserved bandwidth at that moment as the
available capacity. If a path is found, the tunnel is `UP` and holds its request on every link of
the path. Otherwise it stays down and holds nothing:

- `INSUFFICIENT_BANDWIDTH` means that no path has enough unreserved bandwidth;
- `COST_CEILING_EXCEEDED` means that the cheapest such path costs more than `cost_ceiling`.

There is no retry with a smaller request and no partial hold. `min_unreserved_bandwidth` only
filters links and is never held.

```python
g = graph(3, [(0, 2, 2, 1), (1, 2, 10, 1)])
ledger = ngc.FlowLedger(g)
lossy_t1 = ngc.FlowPolicyConfig(routing=ngc.DistributedTE(ngc.TunnelCount(2)),
                                admission=ngc.Admission.LOSSY)
pol = ngc.FlowPolicy(ledger, [0, 1], 2, lossy_t1)
r = pol.replace(12, design_demand=12, outputs=ngc.OutputOptions(program=True))
print([t.status.name for t in r.program.tunnels])
print([(t.entry_id, t.head, t.requested_bandwidth, t.reserved_bandwidth, t.edges) for t in r.program.tunnels])
print(r.call_delivered, r.call_source_drops, r.plan.total_reserved_bandwidth)
print(r.plan.by_head)
print(ledger.reserved().tolist(), ledger.unreserved().tolist(), ledger.residual().tolist())
r = pol.forward(8)
print(r.call_delivered, r.call_source_drops, r.reservations_changed, ledger.reserved().tolist())
```

```text
['INSUFFICIENT_BANDWIDTH', 'UP', 'INSUFFICIENT_BANDWIDTH', 'UP']
[(0, 0, 3, 0, None), (1, 1, 3, 3, (1,)), (2, 0, 3, 0, None), (3, 1, 3, 3, (1,))]
6 6 6
(HeadPlan(head=0, tunnel_count=2, tunnels_up=0, bandwidth=0), HeadPlan(head=1, tunnel_count=2, tunnels_up=2, bandwidth=6))
[0, 6] [2, 4] [2, 4]
4 4 False [0, 6]
```

Each head's share of the design is 6, so each tunnel requests 3. The link of head 0 has only 2
units, and both its tunnels stay down. Both tunnels of head 1 come up and hold 6 of its 10 units.
Head 0 loses its half of the traffic, and head 1 delivers the other half. `forward(8)` keeps the
tunnels and the holds and sends the smaller offer.

**The cost ceiling** can be absolute or a stretch. The baseline of a stretch is the shortest cost of
any head in the roster, including paths of capacity 0, and is fixed when the policy is built.

```python
g = graph(3, [(0, 2, 0, 1), (1, 2, 8, 3)])
for ceiling in (ngc.CostStretch(2), ngc.AbsoluteCost(3)):
    t1 = ngc.FlowPolicyConfig(routing=ngc.DistributedTE(ngc.TunnelCount(1), cost_ceiling=ceiling),
                              admission=ngc.Admission.LOSSY)
    r = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 2, t1).replace(4, design_demand=4, outputs=ngc.OutputOptions(program=True))
    print(repr(ceiling), [t.status.name for t in r.program.tunnels], r.call_delivered)
```

```text
CostStretch(Fraction(2, 1)) ['INSUFFICIENT_BANDWIDTH', 'COST_CEILING_EXCEEDED'] 0
AbsoluteCost(3) ['INSUFFICIENT_BANDWIDTH', 'UP'] 2
```

Head 0 has a route of cost 1 but capacity 0, and its tunnel cannot come up. This route still sets
the baseline, so `CostStretch(2)` allows a cost of 2 and refuses the path of head 1, which costs 3.
An absolute ceiling of 3 admits it.

Some details of setup matter in special cases:

- If a share is smaller than N units, some tunnels request 0. They come up without holding anything,
  and because 0 filters no links unless `min_unreserved_bandwidth` is positive, their paths can
  cross a link of capacity 0. With a design of 0 this holds for all tunnels.
- A larger design can bring fewer tunnels up, because every request grows. The offer does not affect
  the setup unless [last-resort edges](#last-resort-te-edges) are marked, where it can decide
  between the marked and the ordinary result.
- If all tunnels are up, the design demand itself is forwarded without loss, provided that no link
  has less residual capacity than unreserved bandwidth.
- With last-resort edges, each attempt prefers the path with the fewest marked edges within the cost
  ceiling, then the lowest cost. Even with `parallel_edges=False`, marked and unmarked edges
  between the same two nodes remain separate choices.

Tunnels are numbered in the order of setup, so tunnel `j` of the head at position `i` among `H`
heads has `entry_id` `j * H + i`. The plan contains `design_demand`, `total_reserved_bandwidth`,
where each tunnel counts once, and `by_head` with a `HeadPlan` per head: its share of the design as
`design_demand`, its `tunnel_count`, how many are up as `tunnels_up`, and the `bandwidth` that they
hold together.

A `Pinned` policy that replays a T1 program holds nothing.

### T2: tunnels of a controller

`CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL, tunnel_count=TunnelCount(N))` lays out
N tunnels for each head. The design demand is divided equally among the heads and each share equally
among the N tunnels of the head, in whole units. The heads take turns: in each round, every head in
ascending node ID lays its next tunnel. The controller remembers what is left of each link:

1. The tunnel takes the cheapest path on which every link has its share left.
2. If there is none, the tunnel is planned with the largest bandwidth that one path still has, on the
   cheapest path that has it. If nothing is left on any path, the tunnel stays down.
3. The controller subtracts what the tunnel is planned with from every link of the path.

An earlier tunnel is never moved, so the result can be less than the network could carry with other
paths. Several [LSP sets](#shared-lsp-sets) of one priority are laid in the same way, on one common
remainder. If not everything fits, the controller first [shares the room](#sharing-the-room) and lays
the tunnels for the shares.

```python
g = graph(4, [(0, 1, 4, 1), (0, 2, 10, 1), (1, 3, 4, 1), (2, 3, 10, 1)])
four = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL,
                                                      tunnel_count=ngc.TunnelCount(4)),
                            admission=ngc.Admission.LOSSY)
r = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, four).replace(16, outputs=ngc.OutputOptions(program=True))
print([(t.edges, t.planned_bandwidth) for t in r.program.tunnels])
print(r.plan.by_head, r.plan.max_lossless_offer)
print([row.assigned for row in r.by_tunnel], r.call_delivered, r.call_edge_drops)
```

```text
[((0, 2), 4), ((1, 3), 4), ((1, 3), 3), ((1, 3), 3)]
(HeadPlan(head=0, tunnel_count=4, tunnels_up=4, bandwidth=14),) 14
[4, 4, 4, 4] 14 [(1, 2)]
```

One head has four tunnels and two branches of capacity 4 and 10 for a design of 16. Only 14 units have
room, so the tunnels are laid for 14: two for 4 and two for 3. The first fills the narrow branch and
the others the wide one. The head still sends all 16 units and divides them equally among its tunnels:
the wide branch gets 12 units and drops 2.

**When less fits than is asked.** The plan shows the shortage. In `by_head`, `bandwidth` is what the
tunnels of a head are planned with together, and it is less than its `design_demand` if some share
did not fit. `design_demand` stays what was asked, also where the tunnels were laid for a smaller
share. This alone is not a loss: the head sends its whole traffic over the tunnels that are up,
and links lose only what exceeds their capacity. If no tunnel of a head with a positive design gets
a unit, all of them are down, the head keeps its share of the offer and loses it.

```python
lossy_t2 = lambda tunnel_count: ngc.FlowPolicyConfig(
    routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL, tunnel_count=tunnel_count),
    admission=ngc.Admission.LOSSY)
no_capacity = graph(3, [(0, 2, 0, 1), (1, 2, 10, 1)])
r = ngc.FlowPolicy(ngc.FlowLedger(no_capacity), [0, 1], 2, lossy_t2(ngc.TunnelCount(2))).replace(10, outputs=ngc.OutputOptions(program=True))
print([(t.entry_id, t.status.name, t.planned_bandwidth) for t in r.program.tunnels])
print(r.call_delivered, r.call_source_drops, r.plan.max_lossless_offer)
tiny = graph(3, [(0, 2, 1, 1), (1, 2, 100, 1)])
r = ngc.FlowPolicy(ngc.FlowLedger(tiny), [0, 1], 2, lossy_t2(ngc.TunnelCount(16))).replace(200)
print([(h.head, h.tunnels_up, h.bandwidth) for h in r.plan.by_head], r.call_delivered, r.call_edge_drops)
```

```text
[(0, 'INSUFFICIENT_BANDWIDTH', 0), (1, 'UP', 3), (2, 'INSUFFICIENT_BANDWIDTH', 0), (3, 'UP', 2)]
5 5 0
[(0, 1, 1), (1, 16, 100)] 101 [(0, 99)]
```

In the first call, head 0 has a link without capacity and loses its share of 5. Tunnels are numbered
as for T1. In the second, head 0 has a link of 1 for 16 tunnels. The first tunnel gets the unit and
the others are down, so the head sends its 100 units over one tunnel and 1 arrives. Head 1 is not
affected.

**Zero bandwidth.** When the whole design fits, a tunnel assigned zero units still gets a path
and uses no planning capacity. For example, with room for 3 units and 4 tunnels, the controller
plans 1, 1, 1 and 0, all `UP`. If the head's share is reduced to 1 unit, only the first tunnel
comes up. The other three have status `INSUFFICIENT_BANDWIDTH` and no path.

**Up to L tunnels.** With `TunnelCount(L, up_to=True)` the controller chooses the count of every head
by itself:

1. Every head starts with one tunnel, and the tunnels are laid.
2. If some share did not fit, every head with such a share gets one more tunnel, unless it is at its
   limit. If all of these are at their limits, the heads in their way get one more: those with planned
   bandwidth on a link that ends the search of a head for its smallest missing share. All tunnels are
   then laid again.
3. This repeats while some head can get another tunnel. Of all layouts tried, the controller uses the
   one with the most planned bandwidth in total, then the least of it on [last-resort
   edges](#last-resort-te-edges), then the fewest tunnels.

A head whose tunnels are planned on last-resort edges also gets more tunnels, since smaller ones may
fit elsewhere. Every step adds a tunnel, so `H` heads need at most `1 + H * (L - 1)` layouts.

```python
g = graph(4, [(0, 2, 6, 1), (1, 2, 3, 1), (1, 2, 3, 1), (2, 3, 20, 1)])
for limit in (1, 2):
    up_to = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL,
                                                           tunnel_count=ngc.TunnelCount(limit, up_to=True)))
    r = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 3, up_to).replace(12)
    print(limit, [(h.tunnel_count, h.bandwidth) for h in r.plan.by_head], r.call_delivered)
```

```text
1 [(1, 6), (1, 3)] 7
2 [(1, 6), (2, 6)] 12
```

Head 0 has one link of 6 and head 1 two links of 3, for a design of 12. With a limit of 1, head 1 can
use only one of its links, and the equal shares fit up to a total of 7. With a limit of 2, head 1 gets
its second tunnel and everything fits. Head 0 keeps one.

**An unlimited design.** With `design_demand=float('inf')`, or without a design and an offer in an
evaluator, each tunnel in turn is planned with the largest bandwidth that is left on a path. The first
tunnels therefore take the most, and later ones can stay down. This answers what the controller could
plan. It is not the largest equal division, so for the traffic that N equal tunnels can carry, give
the design that they should be laid for.

**Headroom.** With `prefer_headroom=True`, the controller breaks ties between paths of equal
cost by how heavily their links would be used after adding the tunnel. It multiplies each
link's used fraction by `2^32`, rounds down and chooses the path with the smallest sum. The
`headroom_penalty` of the plan adds these sums over the tunnels.

```python
par = graph(2, [(0, 1, 10, 1), (0, 1, 10, 1)])
for on in (False, True):
    cfg = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL,
                                                         tunnel_count=ngc.TunnelCount(2), prefer_headroom=on),
                               admission=ngc.Admission.LOSSY)
    r = ngc.FlowPolicy(ngc.FlowLedger(par), 0, 1, cfg).replace(12, design_demand=2, outputs=ngc.OutputOptions(program=True))
    print(on, [t.edges for t in r.program.tunnels], r.plan.headroom_penalty, r.plan.max_lossless_offer, r.call_delivered)
```

```text
False [(0,), (0,)] None 10 10
True [(0,), (1,)] 858993458 20 12
```

Two tunnels of 1 unit are planned on two links of 10. Without the objective, both go to the first
link, which then limits the traffic to 10. With it, a second tunnel on the first link would count
2/10 and one on the second link only 1/10, so they spread, and all 12 units arrive.

**The plan** has the fields of a T1 plan, with nothing reserved, and these:

| Field | Meaning |
| --- | --- |
| `total_planned_bandwidth` | the planned bandwidth of all tunnels |
| `total_tunnel_cost` | the sum of the path costs of all tunnels, whether or not they carry traffic |
| `headroom_penalty` | the penalty above, or `None` without `prefer_headroom` |
| `max_lossless_offer` | the largest offer that the program carries without loss |

With `up_to`, `tunnel_count` in `by_head` is the chosen count. `design_demand` is infinity for an
unlimited design. A head without tunnels limits `max_lossless_offer` to the few units that the round
robin gives to the heads before it.

The plan describes the network at the time of the layout. `forward` returns it unchanged, even if
other demands have used the capacity since:

```python
g = graph(2, [(0, 1, 10, 1)])
ledger = ngc.FlowLedger(g)
two = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL,
                                                     tunnel_count=ngc.TunnelCount(2)))
t2 = ngc.FlowPolicy(ledger, 0, 1, two)
print(t2.replace(0, design_demand=10).plan.max_lossless_offer)
ngc.FlowPolicy(ledger, 0, 1, config(ngc.ShortestPaths())).place(8)
r = t2.forward(10)
print(r.call_delivered, r.plan.max_lossless_offer)
```

```text
10
2 10
```

The next example uses a finer resolution, 16 tunnels, and a replay after a failure:

```python
q = 2.0 ** -12
g = ngc.Graph(4, edge_sources=[0, 0, 1, 2], edge_destinations=[1, 2, 3, 3], edge_capacity_units=ngc.to_units([2, 10, 2, 10], q),
              edge_costs=[1, 1, 1, 1], resolution=q)
te16 = ngc.FlowPolicyConfig(routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL,
                                                     tunnel_count=ngc.TunnelCount(16), prefer_headroom=True),
                            admission=ngc.Admission.LOSSY)
pol = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, te16)
r = pol.replace(49152, outputs=ngc.OutputOptions(program=True))
narrow = [t.entry_id for t in r.program.tunnels if t.edges == (0, 2)]
print(narrow, [t.planned_bandwidth for t in r.program.tunnels][-2:], r.plan.total_planned_bandwidth)
print(r.plan.max_lossless_offer, r.call_delivered, r.call_edge_drops)
fail = g.eligibility(excluded_edges=[2])
replay = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3,
                        ngc.FlowPolicyConfig(routing=ngc.Pinned(pol.program), admission=ngc.Admission.LOSSY),
                        eligibility=fail)
s = replay.replace(49152)
print([t.entry_id for t in s.by_tunnel if t.status.name == "FAILED"], s.call_delivered)
```

```text
[4, 10, 15] [3072, 2048] 48128
43695 48128 [(0, 1024)]
[4, 10, 15] 40960
```

The branches have capacities of 8192 and 40960 units, and each share is 3072. The objective spreads
the tunnels in proportion to the capacities. Thirteen fit on the wide branch and two on the narrow
one, and the last is planned with the 2048 units that are left there. The head gives it 3072 all the
same, so the narrow branch gets 9216 units and drops 1024. In the replay, the three tunnels of the
failed branch are `FAILED`, and the head sends everything over the other 13.

**A support** restricts every step to the edges of a `PredecessorDAG`, as if all the other edges
were excluded:

```python
sup = graph(2, [(0, 1, 6, 1), (0, 1, 6, 1), (0, 1, 100, 2)])
support = ngc.PredecessorDAG.from_csr(sup, [0, 0, 2], [0, 0], [0, 1])
on_support = ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL, support=support,
                               tunnel_count=ngc.TunnelCount(2))
for mask in (None, sup.eligibility(excluded_edges=[1])):
    pol = ngc.FlowPolicy(ngc.FlowLedger(sup), 0, 1, ngc.FlowPolicyConfig(routing=on_support), mask)
    r = pol.replace(10, outputs=ngc.OutputOptions(program=True))
    print([(t.edges, t.planned_bandwidth) for t in r.program.tunnels], r.call_delivered)
```

```text
[((0,), 5), ((1,), 5)] 10
[((0,), 3), ((0,), 3)] 6
```

The support contains the two cheap links. Each gets one tunnel, and when the second link is
excluded, both tunnels use the first. The third link is never used, although it has the most
capacity.

<a id="sharing-the-room"></a>
**Sharing the room.** When every claim uses a single set and the full designs fit, the controller
keeps that layout. Otherwise it divides the available capacity before laying out the tunnels.
Each head of a T2 set participates with its design demand. A demand that can use several T2 sets
participates once, with its offer.

1. All of them grow at the same time, each in proportion to what it asks, on the cheapest path that is
   still open. If several sets of a claim are equally cheap, by marked edges and then by cost, they get
   equal parts. Inside a set, the paths with the fewest marked edges, then the least cost, then the
   fewest edges are used, and every node on them divides equally among its next edges.
2. A link that is full closes for all. Those that used it go on over their next cheapest path.
3. A demand ends when it has all that it asks for or no path is left. A head gets no more in a set than
   its N tunnels could carry over its widest path.
4. To account for rounding during growth, the controller adds `2^-12` of a unit to a claim's total
   share, spread equally across the sets it used. It rounds down in each set and in total.
   It distributes the remaining units in [priority turns](#placing-one-controlled-priority),
   starting with claims whose full offer fit. First every claim gets the
   whole part of its share in all sets together, and then, if a path has room, the unit that it had
   begun. A unit goes to the set where the claim is furthest below its share. A claim that gets all it
   asks for prefers the sets that it reached last. If no set that still owes the claim a unit has a path
   with room for a whole one, one unit of another claim is moved to a set where that claim is below its
   share too. Chains of such moves are not tried.

The tunnels are then laid for the shares by the rules above. With `up_to`, the counts are found for the
same shares. A tunnel of a reduced share that gets no whole unit stays down.

If a move cannot free a whole path, the claim keeps its share and a tunnel may be smaller or
stay down. Node IDs and ranks can decide one unit of a claim's share in total and one in each
set. They also decide the order in which whole tunnels take capacity. If two tunnels can each
fit on a link but cannot fit together, the first can take much more than one extra unit.

The precision of the calculation depends on the total demand. For a positive total with `T`
binary digits the controller uses `L = min(60, 105 - T)` bits for the fraction of the requests
filled. Between successive changes of path, rounding that fraction costs a claim less than
`offer / 2^L` units. Dividing its growth among equally cheap sets rounds down by less than
`2^-22` units per set. For example, with offers up to `10^12` units and a total up to `2^50`,
both errors per step are below `2^-12` of a unit.

The controller does not look ahead. Let P go to T1 at low cost or to T2 at high cost and Q only to T1,
with 10 units each and links of 10. P and Q share the cheap link, and the shares are 10 and 5. If P
moved away, both could have 10. Nor is a second layout kept because it would deliver more.

An unlimited design has no share. If one head of a call has such a design, all tunnels are laid in
turn without sharing. Tunnels that are already laid, in a `Pinned` set, take no part either.

**Which links form a tunnel.** If several paths remain equal, the one with fewer links is used, and
then the one with the smallest sequence of EdgeIds. Parallel links of equal cost are thus used in the
order of the input. The paths decide which tunnels fail together:

```python
g = graph(3, [(0, 1, 5, 2), (0, 1, 5, 1), (1, 2, 5, 1), (1, 2, 5, 1)])
names = ["a1", "a2", "b1", "b2"]
links = [names[i] for i in g.input_positions()]
claim = ngc.Claim(0, 2, 10, two.routing, lsp_sets={0: [0]})
placed = ngc.place_priority(g, {0: claim}, lsp_sets={0: ngc.LspSet(0, 2, two.routing)},
                            outputs=ngc.OutputOptions(program=True))
print([[links[e] for e in t.edges] for t in placed.rows[0].program.tunnels])
for failed in [("a1", "b1"), ("a1", "b2")]:
    down = g.eligibility(excluded_edges=[links.index(name) for name in failed])
    print(ngc.replay_forwarding(g, placed, down=down)[0].delivered)
```

```text
[['a2', 'b1'], ['a1', 'b2']]
0
5
```

The first tunnel takes the cheaper `a2` and then `b1`, the first of two equal links. The second gets
`a1` and `b2`. If `a1` and `b1` fail, both tunnels are broken. If `a1` and `b2` fail, only one tunnel
is lost and half of the traffic arrives.

**The exact order of paths.** The paths on which every link has the bandwidth of the tunnel left are
compared by the number of [marked edges](#last-resort-te-edges), then the cost, then the headroom sum
if it is asked for, then the number of links, then the sequence of EdgeIds. For a tunnel of `u` units,
a link of capacity `B` with `V` units left counts `floor(2^32 * (B - V + u) / B)` in the headroom sum,
a link of capacity 0 counts `2^32`, and one marked as [headroom-exempt](#the-graph) counts nothing.

## Priorities

### Placing one controlled priority

`place_priority` places several demands of the same priority fairly, unit by unit. It works on a
graph with separate budgets for traffic, reservations and tunnel planning. It needs no ledger.

    Claim(sources, destinations, offer, routing, *, eligibility=None, lsp_sets=None,
          synthetic_ingress=())
    place_priority(graph, claims, *, lsp_sets=None, service=None, reservable=None, plannable=None,
                   outputs=None)

`claims` maps a rank, which is a nonnegative integer, to each `Claim`. A claim has a finite offer
and a routing model, which is passed directly without a `FlowPolicyConfig`, since a priority is
always lossless. T1 and T2 routing has to be put into [LSP sets](#shared-lsp-sets).

The claims take turns of one unit. The next turn goes to the claim with the smallest
`(2x + 1) / (2a)`, where `x` is what it has received and `a` is its offer (Webster's method), and
ties go to the lower rank. Claims thus fill in proportion to their offers until something limits
them.

```python
g = graph(2, [(0, 1, 9, 1)])
claims = {rank: ngc.Claim(0, 1, 10, ngc.ShortestPaths()) for rank in (3, 1)}
priority = ngc.place_priority(g, claims)
print([(rank, row.admitted) for rank, row in priority.rows.items()])
print(priority.service.tolist(), priority.reservable.tolist())
lower = ngc.place_priority(g, {0: ngc.Claim(0, 1, 2, ngc.ShortestPaths())},
                           service=priority.service, reservable=priority.reservable,
                           plannable=priority.plannable)
print(lower.rows[0].admitted)
```

```text
[(1, 5), (3, 4)]
[0] [9]
0
```

Two claims of 10 compete for a link of 9 and alternate until the claim of lower rank gets the ninth
unit.

`PriorityPlacement.rows` maps each rank to a `PlacementResult`. Pass all three remaining budgets
to the next priority. Traffic uses `service`, T1 reservations use `reservable`, and the controller
plans tunnels on `plannable`. The first two default independently to the graph's capacities and
`plannable` defaults to `service`. In the example the first priority used all the service, so the
lower priority gets nothing.

If a claim cannot use its turn, it stops for the current round while the others continue. At the end
of a round, all unfinished claims try again, and the call ends when every claim is satisfied or a
whole round grants nothing. A controller can reroute its own traffic to fit another unit. During a
round it keeps the capacity of the edges it has used, and at the end of the round it releases what
it no longer needs.

The turns share capacity fairly, but they do not maximize the total. Suppose that claim A can use
either of two links to different destinations, claim B only the cheaper one, and each link has room
for one unit. If A takes the cheaper link first, B receives nothing, although both could have been
served.

If `EXPLICIT` weights leave a router without a usable next hop, the row's `call_path_refused` counts
the units that the routes would refuse even with unlimited capacity. All other unadmitted units are
due to capacity or competition.

### Shared LSP sets

A label-switched path (LSP) is a tunnel. `LspSet(sources, destinations, routing, *,
eligibility=None)` describes tunnels to one destination that several claims share. A set can
use T1, T2 or a previously laid program with `Pinned` routing.
`place_priority` takes the sets by rank in `lsp_sets`, and each claim's own `lsp_sets` maps a source
to the ranks of the sets it uses. The destination of a set must be a destination of all its member
claims. A set avoids everything that it or any of its members excludes, so use separate sets for
claims with incompatible restrictions.

Core plans T1 sets in rank order, then lays out the T2 sets together. The design demand of
a T1 set is the sum of the offers that may use it. A T2 set gets the full offer from a source
that can use only that set and a share of each offer that can use several sets. With zero
design demand, a T1 set has no tunnels. A T2 set can still have tunnels planned for zero units.

- **T1 sets** hold only the traffic that their tunnels actually carry. The planned width only
  selects the paths. If the requested width does not fit beside the other sets, a set can plan the
  largest width that would fit on its own. Before a tunnel takes traffic, every link on its path
  must have unreserved bandwidth of at least the load and of at least `min_unreserved_bandwidth`,
  but only the load is held.
- **T2 sets** hold nothing and are [laid together](#t2-tunnels-of-a-controller): in each round,
  every head of every set lays its next tunnel, by the rank of the set and then the node ID, on what
  all tunnels before it have left. If not everything fits, or a claim can choose between sets, the
  room is [shared among the claims](#sharing-the-room) first. The `max_lossless_offer` of a plan refers
  to the capacity at the start of the priority.
- **Pinned sets** have tunnels that were laid before: `LspSet(sources, destinations,
  Pinned(program))`. They take no design and have no plan in the result. The `planned_bandwidth` of
  their tunnels is taken from `plannable` before the T2 sets are laid. A head must give its tunnels
  equal weights, and none may use an edge that the set or its claims exclude.

The controller deducts the plans of T2 and Pinned sets from `plannable`, whatever they carry.
For other claims it deducts the traffic they carry. A lower priority thus does not plan on bandwidth
that a higher one was planned with but does not use at the moment.

```python
g = graph(2, [(0, 1, 6, 1), (0, 1, 10, 2)])
one = ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL, tunnel_count=ngc.TunnelCount(1))
sets = {0: ngc.LspSet(0, 1, one), 1: ngc.LspSet(0, 1, one)}
claims = {i: ngc.Claim(0, 1, 5, ngc.ShortestPaths(), lsp_sets={0: [i]}) for i in range(2)}
p = ngc.place_priority(g, claims, lsp_sets=sets, outputs=ngc.OutputOptions(edge_flows=True))
print([row.edge_flows.tolist() for row in p.rows.values()], p.plannable.tolist())
```

```text
[[5, 0], [0, 5]] [1, 5]
```

The second set finds 1 unit left on the cheap link and takes the other.

If the room had to be shared, the claims first take their turns only up to their shares, and a claim
with several sets only up to its share of each. What is left then goes out in the usual turns. In the
next example, one claim of 12 can go to node 1 or, at a higher cost, to node 2, and another of 12 only
to node 1:

```python
g = graph(3, [(0, 1, 12, 1), (0, 2, 12, 3)])
sets = {0: ngc.LspSet(0, 1, one), 1: ngc.LspSet(0, 2, one)}
claims = {0: ngc.Claim(0, [1, 2], 12, ngc.ShortestPaths(), lsp_sets={0: [0, 1]}),
          1: ngc.Claim(0, 1, 12, ngc.ShortestPaths(), lsp_sets={0: [0]})}
p = ngc.place_priority(g, claims, lsp_sets=sets, outputs=ngc.OutputOptions(edge_flows=True))
print([row.edge_flows.tolist() for row in p.rows.values()])
```

```text
[[6, 6], [6, 0]]
```

Both take 6 units of the first link. Then it is full, and the first claim goes on over the second.

`place_lsp_sets(graph, lsp_sets, designs, *, service=None, plannable=None, choices=())` lays T2 sets
without admitting traffic. Give one design per set rank, in units or `float("inf")`. The result's
`sets` maps each rank to a `PlacedLspSet` with a `program` and a `plan`. The result also reports the
remaining `plannable`. The layouts use this budget and the plans report `max_lossless_offer`
against `service`.

Each additional demand in `choices` is a pair `(offer, ranks)`. Give at least one set rank,
without repeats, and one head per named set. All designs must then be finite.
Each row of `divisions` splits a whole offer in the order of its ranks. The sets keep their
whole-unit shares and divide any excess by highest averages using those shares as weights.
For example, over links of 2 and 6 an offer of 16 splits into 4 and 12. If no share reaches one
unit, the offer splits equally among the reachable sets that still have room, or among all
reachable sets if none has room. If no set is reachable, it splits equally among all the named
sets and the whole offer is lost.

The units that a source sends into a set are numbered from zero, claim after claim in rank order, and
unit `x` takes the usable tunnel at position `x mod n` of the `n` that the source has, in the order of
their `entry_id`. This holds each time the priority tries another unit, for its result, and for a
replay in which a source has fewer tunnels left.

For example, if several claims send 11 units over four usable tunnels, the loads are 3, 3, 3 and 2.
This lets admission test the total at each head when the whole priority uses T2 or Pinned sets with
at most one reachable head each and every claim has one source and at most one usable direct binding.
A claim with no way in can receive only zero. Each trial charges every link on every tunnel,
including links shared with other sets. Within that placement the last
successful and failed trials can be reused if every claim's tentative amount matches.

Ordinary traffic in the same priority, T1 reservations, several heads, weighted or pooled sources,
and choices between tails can require the individual contributions during a trial. The result always
accounts for each claim separately, including its link loads and the units to replay after failure.

```python
g = graph(2, [(0, 1, 1, 1), (0, 1, 1, 2), (0, 1, 1, 3)])
routing = ngc.DistributedTE(ngc.TunnelCount(3), min_unreserved_bandwidth=1)
sets = {0: ngc.LspSet(0, 1, routing)}
claim = ngc.Claim(0, 1, 1, ngc.ShortestPaths(), lsp_sets={0: [0]})
p = ngc.place_priority(g, {3: claim, 7: claim}, lsp_sets=sets,
                       outputs=ngc.OutputOptions(program=True))
print(p.lsp_plans[0].total_reserved_bandwidth, p.reservable.tolist())
down = g.eligibility(excluded_edges=[0])
print([r.edge_flows for r in ngc.replay_forwarding(g, p, down=down, switchover=[0])])
```

```text
2 [0, 0, 1]
[((1, 1),), ((2, 1),)]
```

Two claims of one unit share three tunnels over three links of 1. Each unit takes a tunnel of its
own, and the third stays free. When the first link fails, the head switches over to the other two
tunnels, and both units arrive: unit 0 of claim 3 now takes the first of them and unit 1 the second.

`OutputOptions(program=True)` captures the forwarding of the priority. `lsp_programs` then maps each
set to its tunnels, which you can pin in a set of another call to send other offers over them.
`lsp_plans` maps each T1 or T2 set to its plan, and a claim that uses a single such set also
has that plan in its row. Without capture, both mappings are empty. The hold shown for a shared
T1 tunnel is the whole hold, even for a claim that uses only part of it.

Pass the captured result to [`replay_forwarding`](#per-device-reaction-with-fixed-injection) on the
same graph to study a failure; its results then follow the claims in rank order. The replay
redistributes the traffic of each set over its remaining tunnels without admitting anything again.
One case is refused with `ContendedThroughTailError`: a claim sends traffic through the destination
of one of its active sets to another destination, and several claims compete for a link on its way
that drops traffic. Its `edge` is the link and `claims` lists the ranks involved.

If a claim's sources are pooled behind one artificial node, `synthetic_ingress` lists the edges from
that node to the physical sources. This works with LSP sets and with a pinned tunnel program, whose
tunnels must all start on these edges.

### A batch of placements

Use `place_cases(graph, priorities, cases, *, order, loads=None, paths=False, costs=False, workers=1)` for the
same traffic under many failures. Each case gives the same readings as a separate placement.
The batch determines how Core stores the columns, which loads it retains and which case supplies
the edge drops in `drops`.

Give priorities from highest to lowest and keep the sum of all offers below `2^62`. A scope
groups demands for totals and loads. Its index must be between zero and the total number of
demand rows minus one. For a single group, use scope 0 throughout.

Pass a worker count from 1 to `2^31 - 1`. For controlled TE, Core uses at most eight workers and
reduces concurrency when the estimated flow state for the largest priority would
exceed 256 MiB across workers. It always allows one worker, even for a larger priority.
Core processes cases in windows of up to four times the worker count. The estimate
covers flow state only. Inputs, scratch space and returned columns, including retained
loads and costs, also take memory.

Without admission, each priority can use controller LSPs or plain ECMP. For LSPs pass
`(sets, rows)`. List the sets in planning order. In `rows`, give a flat sequence of
triples (set index within this priority, scope index, offered units) in sharing order.
Each set has one physical head and one distinct tail, a T2 controller without support
or source weights, and optionally an eligibility mask. Give last-resort marks per case only.
Rows sharing a set take consecutive turns over its working tunnels. All offers are sent
without admission. Older plans reduce planning capacity and actual flows reduce service
capacity.

For plain ECMP pass `(None, rows)` instead. Each group of four integers in `rows`
gives a source, distinct destination, scope index and offered units, in sharing
order. Each hop splits equally among shortest next hops, counting parallel edges separately.
The routes use the live graph regardless of remaining bandwidth. Last-resort
marks affect LSPs only. ECMP consumes the actual traffic on each edge for
both planning and service. All rows of a priority share overloaded edges at
once, with earlier rows winning ties. For example, on a single edge 0 → 1 of
capacity 5, `[(None, [0, 1, 1, 4, 0, 1, 0, 4])]` delivers 3 and 2, in that order.

For controlled centralized TE pass `("controlled", rows)` at **every** priority.
Give a nonempty flat sequence of groups of four integers (source, distinct destination,
scope index, offered units) in sharing order. Each flow uses optimized source
allocation with no tunnel count or route restrictions. Offers compete by the same
whole-unit turns as in `place_priority`. Only actual loads reduce service for later
priorities. This form rejects last-resort marks and `paths=True`. With `costs=True`,
Core decomposes the final flows after all rerouting within each priority.

Pass `cases` as a tuple of six integer sequences. The first gives a control index per case.
The next four are flat lists of pairs. Give (case, node) for failed nodes, (case, edge) for
failed edges, (case, edge) for last-resort marks and (case, node) for failed endpoints whose
offers are excused. Every excused node must also appear among that case's failed nodes.
The final sequence contains flat triples (case, edge, remaining capacity), at most one per
edge in each case. The capacity must be between zero and the graph's capacity. Zero cuts the
edge. With `prefer_headroom`, a partial reduction requires a separate graph.

Give one rank per EdgeId in `order`. These ranks break ties for the highest utilization in
`fullest`. The lower rank wins, then the lower EdgeId. Ranks have no effect on routing.

The returned `CaseColumns` has named, read-only int64 matrices. Each case has
four entries in `answer.index`. A nonnegative entry selects a row of `values`,
with one amount per demand in concatenated priority and sharing order.

| Admission | First | Second | Third | Fourth |
|---|---|---|---|---|
| None | Delivered | Source drops | Edge drops | Excused |
| Controlled | Delivered | Refused, no route | Refused, insufficient capacity | Excused |

For controlled TE, delivered units equal admitted units. Refused units never enter
the network, so `drops` is empty. Here three cases offer 7 units on a link of capacity 5.
Case 0 is the control. Case 1 cuts the link and case 2 reduces its capacity to 4.

```python
g = graph(2, [(0, 1, 5, 1)])
cases = ([0, 0, 0], [], [1, 0], [], [], [2, 0, 4])
batch = ngc.place_cases(g, [("controlled", [0, 1, 0, 7])], cases, order=[0])
print(batch.index.tolist())
print([row.tolist() for row in batch.totals if row[1] == -1])
```

```text
[[0, 1, 2, 3], [4, 5, 6, -2], [7, -2, 8, -2]]
[[0, -1, 7, 5, 0, 2, 0], [1, -1, 7, 0, 7, 0, 0], [2, -1, 7, 4, 0, 3, 0]]
```

The control delivers 5 units and refuses 2 for lack of capacity. The cut leaves all 7
without a route. With reduced capacity, 4 arrive and 3 are refused for lack of capacity.

A control refers to itself in the input. A successful control has its own full columns.
A later case with the same reading uses `-2` for that column. For example, no case above
excuses any traffic, so the last column in both later cases refers back to the control.
An unavailable reading is `-1`.
Per-demand readings include excused offers. Each row of `totals` gives case,
scope (-1 for all), offered, delivered, the two causes in the same order as
above, and excused units. The first four amounts exclude excused offers.
Each row of `fullest` gives the edge with the highest load divided by capacity, its
load, capacity and the number of other edges tied with it. Only edges with positive
capacity qualify. If none qualify the edge is `-1`. Without admission, `drops` lists the
first case's edge drops as triples of row, edge and units. If forwarding fails to converge,
`failures` maps the case to priority index, message, edges and reason.

Any other error raised while a case is solved ends the call, and its message names the case, as
for invalid input: `case 1: invalid failed node`. If several cases share the failed work, it names
the first of them. A lack of memory raises `MemoryError` without a case.

Pass `loads=(required, groups, candidates)` with three integers per case in separate
sequences. Required and candidate flags are booleans or integers 0 and 1. Group numbers
are nonnegative integers. The `kept` column marks all required successful cases and all
successful candidates tied at their group's largest positive loss. Loss here is offered
minus delivered across all scopes, excluding excused offers. For each nonzero load in a
kept case, `loads` lists case, scope, edge and units. With `paths=True`, `tunnels` lists case, priority, set, planned units, offset into the edge
column `paths` and length (-1 for a down tunnel).
With `costs=True`, sum `costs` by case, row and path cost to obtain delivered units
per cost. The four columns are case, row, path cost and delivered units.
Requesting paths lays out the whole graph together and is slower on independent components.

### A round of local controller layouts

`lay_lsp_parts(parts)` takes one pair (graph, priorities) per independent controller
reading. Each priority gives its sets in planning order, one measured offer per set
and flat (edge, units) pairs for traffic outside the meshes. List each affected edge
once and include only positive units from strictly older priorities. Give their
cumulative measured amount at each priority. The controller also subtracts the
tunnels it has planned at older priorities. The result gives the paths of working
tunnels as edge IDs, by part, set in concatenated priority order and tunnel number.
Use the same single-ended sets as in `place_cases` and keep the total of the offers in each
part below `2^62`. Each part chooses its own counts for `up_to`.

For example, one controller has two sets on separate links. Each set has one tunnel. The
first priority has no earlier traffic, so its list of outside loads is empty.

```python
g = graph(3, [(0, 1, 2, 1), (0, 2, 6, 1)])
sets = {0: ngc.LspSet(0, 1, one), 1: ngc.LspSet(0, 2, one)}
layout = ngc.place_lsp_sets(g, sets, {0: 0, 1: 0}, choices=[(16, [0, 1])])
print(layout.divisions)
priority = ([sets[0], sets[1]], [2, 6], [])
print(ngc.lay_lsp_parts([(g, [priority])]))
```

```text
((4, 12),)
[[[[0]], [[1]]]]
```

The first call divides an offer of 16 between the sets in proportion to the 2 and 6 units
that fit. The second uses those two measured loads and returns one path per set, over edge 0
and edge 1 respectively.

## The shortest-path cache

A `ShortestPathCache(graph)` saves repeated searches when many `ShortestPaths` demands lead to the
same destinations. It stores the complete shortest-path DAG for a combination of destination set,
search direction and `Eligibility`. Each demand applies its own tie rule and parallel-edge choice to
it, so demands with different options share an entry. Use one cache for a series of calculations on
one graph and drop it afterwards.

`ShortestPaths` policies read the cache when they are built, and evaluators read it for each task.
Other models refuse a cache.

A new cache is **building**: a lookup that finds nothing searches and stores the result. Only one
call at a time can use a building cache, with a single worker. After `freeze()` the cache is
**frozen**. Many threads can read it, but a missing entry raises `ShortestPathCacheMiss`. `thaw()`
returns it to building, and `clear()` empties a building cache. These three calls wait until active
calls have finished.

```python
g = graph(5, [(0, 1, 10, 1), (1, 3, 10, 1), (0, 2, 2, 1), (2, 3, 2, 1), (3, 4, 9, 1)])
cache = ngc.ShortestPathCache(g)
opts = ngc.EvaluationOptions(config(ngc.ShortestPaths()), cache=cache)
rs = ngc.evaluate_pairs(g, [(0, 3), (1, 3)], opts)          # building: workers defaults to 1
print([r.call_delivered for r in rs], cache.stats().hits, cache.stats().misses)
cache.freeze()
rs = ngc.evaluate_pairs(g, [(0, 3), (1, 3)], opts, workers=2)  # frozen: shared by 2 workers
print([r.call_delivered for r in rs], cache.stats().hits, cache.stats().misses)
try:
    ngc.evaluate_demand(g, 0, 4, opts)                # destination 4: not in the cache
except ngc.ShortestPathCacheMiss:
    print("ShortestPathCacheMiss; misses =", cache.stats().misses)
```

```text
[5, 10] 1 1
[5, 10] 3 1
ShortestPathCacheMiss; misses = 2
```

Both pairs lead to node 3 and use the same entry. The first evaluation misses once and then hits.
After freezing, two workers hit it again. Node 4 has no entry, so the last call raises an exception.

`stats()` returns `hits`, `misses`, `entries`, `bytes` and `live_values`, the number of cached DAGs
that are still in use anywhere, including those in the cache. A frozen cache counts hits only for
calls that succeed.

An entry is found by the `uid()` of its `Eligibility`. When `evaluate_pairs` combines a common mask
with one for the pair, the result can be a new value, which a frozen cache cannot contain. Combine
the masks before you fill the cache, and pass them as `per_pair_eligibility` alone. For the same
reason `evaluate_edge_failures` cannot use a frozen cache for deletions that need new routes.

## Limits of the model

NetGraph-Core calculates steady traffic in whole units. It does not simulate packet queues,
policing, RSVP signalling or setup priorities with preemption, and it does not adjust tunnel counts
over time. T1 and T2 do not try to make tunnels disjoint or to avoid shared risks. No model finds a
joint optimum over several demands.

A program uses one kind of split at all its routers. To combine weighted splits at some routers with
equal splits at others, use `EXPLICIT` weights and give the next hops of an equal split the same
positive weight. This works as long as those links have capacity, since a link of capacity 0 gets
weight 0 while an `EQUAL` split would still send it a share.

## Failures, threads and lifetimes

A call that raises an exception leaves ledgers and policies as they were. Results are built before
anything is published, so running out of memory while building them also changes nothing. There are
two limits to this guarantee:

- **A supplied cache.** While it is building, it keeps the complete entries that were found before
  the call failed. They are valid and never change a later result. Once frozen, it only counts the
  miss that raised `ShortestPathCacheMiss`.
- **Memory exhaustion inside pybind11.** pybind11 does not check every allocation when it constructs
  a bound object, parses keyword arguments or wraps some returned values, for example those of
  `Graph.eligibility` and `PredecessorDAG.from_csr`. Running out of memory exactly there can crash
  the process. The library checks the allocations for the results of searches, policy calls,
  `apply_actions`, program construction and evaluators, and raises `MemoryError`.

```python
g = graph(4, [(0, 1, 10, 1), (1, 3, 10, 1), (0, 2, 2, 1), (2, 3, 2, 1)])
ledger = ngc.FlowLedger(g)
pol = ngc.FlowPolicy(ledger, 0, 3, config(ngc.ShortestPaths()))
print(pol.place(float("inf")).call_delivered)
try:
    pol.place(1)          # a finite offer after +inf in the same epoch
except ValueError:
    print("ValueError; unchanged:", pol.delivered(), ledger.carried().tolist())
```

```text
5
ValueError; unchanged: 5 [3, 2, 3, 2]
```

### Sharing state between threads

- Calls on one ledger and its policies, including reads, take effect one at a time. Different
  ledgers can be used in parallel.
- Graphs, masks, routes, programs and configurations are immutable. Threads can also read
  results concurrently. Keep returned containers such as the `CaseColumns.failures` dictionary
  unchanged while other threads read them.
- Searches, policy calls, evaluators and array conversions release the global interpreter lock while
  they compute or wait for a ledger or cache. The free-threaded build of Python 3.14 follows the
  same rules.
- Arguments are converted and copied before any lock is taken. Do not change an array or a list in
  another thread while a call is reading it.
- A policy keeps its graph, ledger, mask and cache alive. In C++ the [caller does](#c-names).

### Exception classes

An argument of an unsupported type raises `TypeError`, and a value outside its domain raises
`ValueError`. So do invalid combinations, objects of another graph and calls that the current state
does not allow.

| Input | Accepted | Refused |
| --- | --- | --- |
| Count, ID or integer amount | an integer or any object with `__index__`, such as a NumPy integer | `bool` and float: `TypeError` |
| Offer or design demand of a policy | integer units, or `float('inf')` where allowed | `bool`: `TypeError`; other floats, even whole ones: `ValueError` |
| Resolution | a Python or NumPy integer or float | an array: `TypeError`; a value that is not an allowed power of two: `ValueError` |
| Physical amount for `to_units` | Python and NumPy integers and floats, sequences of them, NumPy arrays of rank 0 or 1 | all other types, including `bool`, masked entries, `Decimal` and `Fraction`: `TypeError` |
| Integer vector | a flat sequence or a 1-dimensional integer array | other ranks, nested or non-integer entries: `TypeError`; wrong length: `ValueError` |
| Boolean option | `bool` or `numpy.bool_` | everything else, including 0, 1 and `None`: `TypeError` |

Other exceptions have specific meanings:

- `ForwardingConvergenceError`, a `RuntimeError`: [lossy forwarding](#losses-on-shared-edges) found
  no steady state. In Python, `reason` is `"period-2"` or `"round-limit"`, and `edges` lists
  the edges of the cycle. In C++, the constructor takes a `ForwardingConvergenceReason` first
  and the edges second. The text is `lossy forwarding iteration entered a period-2 cycle`
  or `lossy forwarding iteration did not reach a fixed point within the round limit`.
- `ContendedThroughTailError`, a `ValueError`: a [replay of shared LSP sets](#shared-lsp-sets)
  cannot attribute a loss.
- `ShortestPathCacheMiss`: a [frozen cache](#the-shortest-path-cache) has no entry for a search.
- `MemoryError`: an allocation failed.
- `RuntimeError`: an internal check failed, or a counter of identities is used up.

### Limits that refuse a call

| Limit | What it counts | Error |
| --- | --- | --- |
| Flow solve (`CentralizedTE`, `OPTIMIZED`) | at most `2^31 - 3` nodes, and at most `2^30 - 1` edges, sources and destinations together. `CentralizedTE` counts the nodes of the graph and its allowed edges, and `ShortestPaths` only those of its routes | `flow solver node limit exceeded`, `flow solver arc limit exceeded` |
| Lossy forwarding | at most `2^31 - 1` each of program entries, edge visits over all entries, routers of split routes, edges and routers that can interact, and dependencies between them; a simultaneous list counts as one network | `forwarding <counter> limit exceeded: <n> > 2147483647` |
| Tunnels | roster heads times tunnel count at most `2^30 - 1` | `tunnel limit exceeded: <H> heads x <N> tunnels > 1073741823` |
| Cumulative counters of an epoch | below `2^127` | `<counter> limit exceeded` |
| Identities | at most `2^63 - 1` policies and records in a ledger, and graphs, ledgers and masks in the process | `RuntimeError`: `<policy, record or object> identity limit exceeded` |

Except for the last row, these are `ValueError`s.

## Validation order and error texts

If an input has several defects, the first one in the order below is reported, before any work is
done. Most types are checked when a value is constructed. Values and combinations are checked when a
policy, a search or an evaluator uses them, even for an offer of 0. In the error texts, `<...>`
stands for a value.

### Graphs, routes and searches

- **`Graph`**: the resolution; the capacities, one by one; the shapes of the arrays; costs below 1;
  node IDs out of range; the sums of capacities and of costs, added in input order;
  `headroom_exempt_input_positions`.
- **`PredecessorDAG.from_csr`**: the offsets (`N + 1` entries, starting at 0, never decreasing,
  ending at the number of entries); the range of the IDs; edges that do not join their parent and
  node; repeated entries; cycles; the ascending order of the entries.
- **`Path`**: the range of the EdgeIds; repeated edges; an empty path; an empty hop; hops whose
  edges join different nodes; hops that do not connect; a repeated node.
- **`spf`**: the roots; the targets; a node in both; `multipath = false requires targets (the single
  path joins a root to a target)`; `spf tie_break requires multipath=False or parallel_edges=False`;
  the length and entries of `residual`; a mask of another graph.
- **`ksp`**: the range of the endpoints; `node <v> is in both endpoint sets: source and destination
  must not overlap`; `k must be >= 1 (got <k>)`; the ceiling; the residual; a mask of another graph.
  A ceiling is refused with `cost_ceiling must be AbsoluteCost, CostStretch or None` (`TypeError`),
  `cost_ceiling AbsoluteCost cost must be >= 0 (got <c>)` or `cost_ceiling CostStretch factor must
  be >= 1 (got <n>/<d>)`.
- **`resolve_to_paths`**: endpoints out of range or equal, a DAG of another graph, and `max_paths`
  below 1 raise `ValueError`.
- **`CostStretch`**: `CostStretch factor must be a Fraction or an integer (got <type>)`
  (`TypeError`), then the range of the reduced numerator, `[-2^63, 2^63)`, and denominator,
  `[1, 2^63)`.
- **`FlowLedger`**: `service_baseline`, then `reservation_baseline`, each with
  `<name> has length <n>, expected <E> (one entry per edge)` or `<name>[<e>] = <v> is outside [0,
  edge_capacity_units[<e>] = <c>]`.

### Supplied programs

`from_routes` checks, in this order:

1. the endpoints, then `routes must not be empty`;
2. `<option> applies only to PredecessorDAG routes`, if an option is given and every route is a
   `Path`;
3. `from_routes allocation must be EQUAL or WEIGHTED`;
4. `weight_basis requires allocation=WEIGHTED`, `weight_basis=EXPLICIT requires edge_weights`,
   `edge_weights require weight_basis=EXPLICIT`, `weight_basis=RESIDUAL_SNAPSHOT requires residual`,
   `residual requires weight_basis=RESIDUAL_SNAPSHOT`;
5. the lengths and entries of `edge_weights` and `residual`;
6. each route in turn, with the prefix `routes[<i>]: `. For every route:
   `route belongs to another graph`, `head <h> is not a source`. For a path:
   `a tunnel has one edge per hop`, `the path starts at <v>, not at head <h>`,
   `the path ends at <v>, not at a destination`, `the path meets destination <v> before its end`.
   For a DAG: `no walk from head <h> to a destination`. Then
   `weight must be an integer in [0, 2^62)`.

`from_dag` checks the endpoints, `dag belongs to another graph`,
`from_dag allocation must be EQUAL or WEIGHTED` and then the weights as above. A `dag` of another
type raises `TypeError`: `dag must be a PredecessorDAG (got <type>)`.

`replay_forwarding` first refuses a priority that was placed on another graph
(`priority belongs to another graph`) or not captured (`priority was not captured`). It then checks
`down`, `local_repair`, `switchover` and `capacities`.

### Configuration and policies

Constructors refuse unknown keywords, missing arguments and wrong types with `TypeError`. This
includes options of another model, such as `source_allocation` for `DistributedTE`. Integers beyond
64 bits raise `ValueError`. For the vectors `edge_weights` and `source_weights`, the shape is
checked before the type of the entries, and the type before their range.

`FlowPolicy` checks in this order:

1. The endpoints: empty sets, IDs out of range, a node in both sets.
2. Objects of another graph: `foreign Eligibility: built for another graph`,
   `program belongs to another graph`, `support belongs to another graph`,
   `foreign ShortestPathCache: bound to another graph`, `black_holes belongs to another graph`,
   `last_resort belongs to another graph`; then `last_resort must mark directed edges, not nodes`.
3. The combination of settings:
   - `<field>: <v> is not a value of <Enum>`;
   - `source_allocation=WEIGHTED requires CentralizedTE without tunnel_count`;
   - `ShortestPaths with EQUAL or WEIGHTED requires source_allocation=EQUAL`;
   - `CentralizedTE with tunnel_count and several sources requires source_allocation=EQUAL`;
   - `ShortestPaths OPTIMIZED requires admission=LOSSLESS`, `CentralizedTE without tunnel_count
     requires admission=LOSSLESS`;
   - `ShortestPaths tie_break requires multipath=False or parallel_edges=False`;
   - `ShortestPaths with multiple input sources requires tie_break=FEWER_HOPS when multipath=False`;
   - `prefer_headroom requires tunnel_count`;
   - `weight_basis requires allocation=WEIGHTED`, `weight_basis=EXPLICIT requires edge_weights`,
     `edge_weights require weight_basis=EXPLICIT`,
     `source_allocation=WEIGHTED requires source_weights`,
     `source_weights require source_allocation=WEIGHTED`;
   - `<model> does not use ShortestPathCache`.
4. The values: `tunnel count must be in [1, 10000]`; `DistributedTE requires an exact tunnel count`;
   the cost ceiling, as for `ksp`; `min_unreserved_bandwidth must be an integer in [0, 2^62)`; for
   `edge_weights`, and likewise for `source_weights` with one entry per node,
   `edge_weights: expected <E> entries` and `edge_weights[<i>] must be an integer in [0, 2^62)`.
5. The [tunnel limit](#limits-that-refuse-a-call).
6. `program endpoints do not match policy endpoints`.

Several input sources are counted after removing repeats and before applying the mask.

### Policy calls

- **`place`**: `<model> does not support incremental placement` for T1 and T2, with `DistributedTE`
  or `CentralizedTE with tunnel_count` as the model, even for an offer of 0;
  `offer must be an integer in [0, 2^62) or permitted +inf`;
  `LOSSY forwarding requires a finite offer`; `finite placement after infinite placement requires a
  new epoch`, also for an offer of 0.
- **`evaluate` and `replace`**: the offer, with the same two texts;
  `<model> does not accept design_demand`; `design_demand must be an integer in [0, 2^62) or
  permitted +inf`; `DistributedTE requires a finite design demand`, also for an infinite offer
  without a design.
- **`forward`**: `Pinned forwards with replace`; the offer; `black_holes belongs to another graph`;
  `forward requires an installed program`.

Checks that depend on the state of a policy, such as the last one of `place` and of `forward`,
always come after the checks of the arguments.

**`apply_actions`** checks the types (`ledger must be a FlowLedger`, `actions must be a sequence of
Place, Replace or Forward (got <type>)`, `actions[<i>] must be a Place, Replace or Forward (got
<type>)`, `mode must be a BatchMode (got <type>)`, `outputs must be an OutputOptions (got
<type>)`), and then `mode: <v> is not a value of BatchMode`. For each action in turn it checks `list
policy belongs to another ledger`, `duplicate policy in list`, the rules of the mode, and the
arguments of the call. The rules of the mode are `SIMULTANEOUS does not accept Place`, `SIMULTANEOUS
Replace requires ShortestPaths EQUAL or WEIGHTED, or Pinned`, `SIMULTANEOUS requires
admission=LOSSY` and `SIMULTANEOUS requires finite offers`. Checks that depend on state follow for
all actions, before anything is computed.

### Evaluator calls

`evaluate_demand` checks the configuration as `FlowPolicy` does and then:

1. an explicit offer: `offer must be an integer in [0, 2^62)`, which also refuses `float('inf')`;
2. the design: the same texts as for `replace`, then
   `DistributedTE evaluation requires design_demand`;
3. a missing `LOSSY` offer: `<DistributedTE, CentralizedTE or Pinned> LOSSY evaluation requires a
   finite offer`.

`evaluate_edge_failures` checks the worker count and the graphs of the mask and cache before that.

`evaluate_pairs` checks the worker count, the graphs of the common mask and cache,
`evaluate_pairs does not accept Pinned`, and the graphs of the support and last-resort mask. It
continues with the configuration, the offer, the design and the length of `per_pair_eligibility`,
and then checks each pair completely, in order. Finally, a building cache must have one worker.

## C++ names

The public headers are under `netgraph/core/`, and each can be included on its own. Names are in the
namespace `netgraph::core`.

| Header | Declares |
| --- | --- |
| `types.hpp` | `NodeId`, `EdgeId` (`int32`), `Cost`, `Amount` (`int64`), `kDomainLimit` (`2^62`), `kUnreachable` |
| `graph.hpp` | `Graph`, `to_units`, `as_float` |
| `eligibility.hpp` | `Eligibility` |
| `route_structures.hpp` | `PredecessorDAG`, `Path` |
| `options.hpp` | `Direction`, `AbsoluteCost`, `CostStretch`, `CostCeiling`, `RouteTieBreak`, `RouteAllocation`, `WeightBasis`, `Admission`, `SourceAllocation` |
| `search.hpp` | `spf`, `ksp`, `resolve_to_paths`, `SpfOptions`, `SpfResult`, `KspOptions`, `SpfQueue` |
| `forwarding_program.hpp` | `ForwardingProgram`, `Tunnel`, `TunnelStatus`, `RouteDefinition`, `RouteOptions` (the options of `from_routes` and `from_dag`) |
| `flow_record.hpp` | `FlowId`, `Counter128`, `FlowRecord` |
| `flow_ledger.hpp` | `FlowLedger` |
| `flow_policy.hpp` | `FlowPolicy`, its configuration and result types, `Termination`, `ForwardingConvergenceReason`, `ForwardingConvergenceError`, `apply_actions`, `BatchMode`, `Place`, `Replace`, `Forward`, `Action` |
| `placement_cases.hpp` | `CaseOffer`, `CasePriority`, `PlacementCase`, `CaseResult`, `CaseBatch`, `place_cases`, `LspPart`, `LspPaths`, `lay_lsp_parts` |
| `priority_placement.hpp` | `ClaimId`, `LspSetId`, `Claim`, `LspSet`, `PriorityPlacement`, `place_priority`, `PlacedLspSet`, `LspChoice`, `LspSetPlacement`, `place_lsp_sets` |
| `forwarding_replay.hpp` | `ForwardingReplay`, `ForwardingDelivery`, `replay_forwarding`, `ContendedThroughTailError`, `InstalledForwarding`, `InstalledDemand`, `InstalledDelivery`, `InstalledReplay`, `replay_installed` |
| `shortest_path_cache.hpp` | `ShortestPathCache`, `ShortestPathCacheMiss` |
| `evaluators.hpp` | `evaluate_demand`, `evaluate_pairs`, `evaluate_edge_failures`, `EvaluationOptions`, `SensitivityEntry`, `SensitivityResult` |

The rules on this page apply to both languages. The C++ interface differs from Python in these
points:

| Subject | C++ |
| --- | --- |
| Names of constants | enumerators are in PascalCase (`RouteTieBreak::FewerHops`) and constants have a `k` prefix |
| Required arguments | `Claim(sources, destinations, offer, routing)`, `LspSet(sources, destinations, routing)`, `FlowPolicyConfig(routing, admission)` with `Admission::Lossless` as the default, `EvaluationOptions(config)`; optional settings follow |
| Infinite offer | an empty `std::optional<Amount>`; the same in `requested` and `call_undelivered` |
| Design demand, and offer of an evaluator | `std::optional<std::optional<Amount>>`: an empty outer value omits it, and an empty inner value is infinity |
| Absent results | an empty `std::optional`, or a null `std::shared_ptr` for a program, support or black-hole mask |
| Unreachable cost | `kUnreachable` in `min_route_cost` and `target_cost` |
| Counters that can exceed 64 bits | `Counter128` |
| `CostStretch` | constructed from numerator and denominator |
| Weight vectors | `std::shared_ptr<const std::vector<Amount>>` |
| Replay capacities | `std::nullopt` for the capacities of the graph; a supplied span needs one entry per edge |
| Worker count | an argument, with environment variables read only by Python |
| Invalid input | `std::invalid_argument` |

Python keeps every object alive that another one needs. In C++, a ledger shares ownership of its
graph, but the ledger and the `Eligibility` must outlive the policies that use them. An `Action`
refers to its policy and black holes without owning them, so they must exist until `apply_actions`
returns. `SpfOptions` has an additional `min_residual`, and `spf` takes an optional `SpfQueue`,
which affects speed but not results.
