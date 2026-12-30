# Generated from the compiled module; do not edit.
"""NetGraph-Core: shortest paths, maximum flow and traffic placement on exact integer units.

Import everything from this package. Its main parts are:

- ``Graph`` holds the directed links with their capacities and costs. ``to_units`` and
  ``as_float`` convert between physical amounts and the graph's units, and an ``Eligibility`` made
  by ``Graph.eligibility`` excludes nodes and links, for example to model a failure.
- ``spf`` returns an ``SpfResult`` with distances and a ``PredecessorDAG``. Use ``resolve_to_paths``
  to list its paths, or ``ksp`` to find the k shortest simple paths as (cost, ``Path``) pairs.
- ``evaluate_demand``, ``evaluate_pairs`` and ``evaluate_edge_failures`` answer independent
  questions on an empty network: one demand, many pairs, or the effect of losing each link.
- ``FlowPolicy`` places one demand on a ``FlowLedger``, which keeps the traffic and reservations
  of all the policies that share the network. ``apply_actions`` changes several policies in one
  operation.
- ``FlowPolicyConfig`` selects how a demand is routed: ``ShortestPaths``, ``DistributedTE``
  (tunnels set up by each source), ``CentralizedTE`` (a controller, with or without tunnels) or
  ``Pinned``, which forwards over a given ``ForwardingProgram``. It also selects the
  ``Admission``: send only what arrives without loss, or send everything and report the losses.
- ``place_priority`` shares capacity among ``Claim`` values of one priority, which can use common
  tunnels through an ``LspSet``. ``place_lsp_sets`` plans the tunnels separately from admission,
  and ``lay_lsp_parts`` plans them for several independent controllers.
- ``place_cases`` places the same priorities under many failures and returns the results in
  ``CaseColumns``.
- ``replay_forwarding`` sends fixed amounts over installed programs after a failure without
  computing new routes. ``replay_installed`` takes your own forwarding tables, which can include
  branches that end in a drop.
- ``ShortestPathCache`` keeps shortest-path results for reuse between calls on one graph.

A call that raises an exception leaves graphs, ledgers and policies as they were. A
``ShortestPathCache`` passed to a failed call can still change: while it is being built it keeps
the entries completed before the failure, and once frozen it counts the miss that raised
``ShortestPathCacheMiss``. If memory runs out while pybind11 itself creates a Python object or
parses keyword arguments, the process may crash instead of raising ``MemoryError``.

docs/semantics.md in the source repository gives the exact rules. ``import_files()`` returns the
paths of the package and native extension that Python loaded."""

from __future__ import annotations

import collections.abc
import fractions
import pathlib
import typing

import numpy
import numpy.typing

__all__: list[str] = [
    "__version__",
    "import_files",
    "Graph",
    "Eligibility",
    "to_units",
    "as_float",
    "PredecessorDAG",
    "Path",
    "RouteTieBreak",
    "RouteAllocation",
    "Admission",
    "SourceAllocation",
    "WeightBasis",
    "FlowLedger",
    "FlowRecord",
    "TunnelStatus",
    "Tunnel",
    "RouteDefinition",
    "ForwardingProgram",
    "ContendedThroughTailError",
    "ForwardingConvergenceError",
    "ForwardingReplay",
    "ForwardingDelivery",
    "replay_forwarding",
    "replay_installed",
    "Claim",
    "CaseColumns",
    "LspSet",
    "PlacedLspSet",
    "LspSetPlacement",
    "PriorityPlacement",
    "lay_lsp_parts",
    "place_cases",
    "place_lsp_sets",
    "place_priority",
    "AbsoluteCost",
    "CostStretch",
    "TunnelCount",
    "ShortestPaths",
    "DistributedTE",
    "CentralizedTE",
    "Pinned",
    "FlowPolicyConfig",
    "OutputOptions",
    "Termination",
    "PlacementResult",
    "SourceFlow",
    "TunnelFlow",
    "HeadPlan",
    "TunnelPlan",
    "FlowPolicy",
    "Place",
    "Replace",
    "Forward",
    "BatchMode",
    "apply_actions",
    "ShortestPathCache",
    "ShortestPathCacheMiss",
    "ShortestPathCacheStats",
    "EvaluationOptions",
    "SensitivityEntry",
    "SensitivityResult",
    "evaluate_demand",
    "evaluate_pairs",
    "evaluate_edge_failures",
    "Direction",
    "SpfOptions",
    "SpfResult",
    "UNREACHABLE",
    "spf",
    "KspOptions",
    "ksp",
    "resolve_to_paths",
]
__version__: str

class RouteAllocation:
    """
    How a router divides the traffic of a demand among its next hops.

    EQUAL (equal-cost multipath, ECMP) gives one unit to each next hop in turn. WEIGHTED
    (weighted-cost multipath, WCMP) gives each next unit to the next hop with the largest weight
    / (assigned + 1), the D'Hondt or highest averages rule, with integer weights chosen by
    WeightBasis. Both order next hops by destination node ID and then by the position of the
    link in the input. OPTIMIZED is a controller that sends as much as the routes can carry at
    the lowest cost. It can move the policy's own earlier traffic but not that of other
    policies.

    Members:

      EQUAL

      WEIGHTED

      OPTIMIZED
    """

    EQUAL: typing.ClassVar[RouteAllocation]
    OPTIMIZED: typing.ClassVar[RouteAllocation]
    WEIGHTED: typing.ClassVar[RouteAllocation]
    __members__: typing.ClassVar[dict[str, RouteAllocation]]

    @typing.overload
    def __eq__(self, other: RouteAllocation, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: RouteAllocation, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class Admission:
    """
    What happens to traffic that does not fit.

    LOSSLESS admits the largest total that can be forwarded without any loss and leaves the rest
    outside the network. LOSSY sends the whole offer and reports where it is lost. ShortestPaths
    with OPTIMIZED allocation and CentralizedTE without a tunnel count accept only LOSSLESS.

    Members:

      LOSSLESS

      LOSSY
    """

    LOSSLESS: typing.ClassVar[Admission]
    LOSSY: typing.ClassVar[Admission]
    __members__: typing.ClassVar[dict[str, Admission]]

    @typing.overload
    def __eq__(self, other: Admission, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: Admission, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class SourceAllocation:
    """
    How the traffic of a demand is divided among its participating sources, the roster.

    EQUAL gives one unit to each source in turn, in ascending node ID. No source takes over what
    another one cannot send: LOSSY loses it, and LOSSLESS admits the largest total of which
    every source can send its share. A source that can send nothing therefore stops the total
    before its first turn. OPTIMIZED lets a controller choose how much each source sends.
    WEIGHTED, for CentralizedTE without a tunnel count, divides the total by highest averages
    over source_weights.

    Members:

      EQUAL

      OPTIMIZED

      WEIGHTED
    """

    EQUAL: typing.ClassVar[SourceAllocation]
    OPTIMIZED: typing.ClassVar[SourceAllocation]
    WEIGHTED: typing.ClassVar[SourceAllocation]
    __members__: typing.ClassVar[dict[str, SourceAllocation]]

    @typing.overload
    def __eq__(self, other: SourceAllocation, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: SourceAllocation, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class WeightBasis:
    """
    Where the weights of a WEIGHTED split come from.

    CAPACITY, the default, uses the capacity of each edge. EXPLICIT uses edge_weights, with one
    integer per edge, except that an edge of capacity 0 always gets weight 0. RESIDUAL_SNAPSHOT
    uses the free capacity at the moment the routes are prepared. The weights then stay fixed
    until the routes are prepared again.

    CAPACITY and RESIDUAL_SNAPSHOT also leave out branches from which every way to the
    destination has weight 0. An EXPLICIT weight affects only its own router, so traffic can
    reach a router whose next hops all have weight 0 and is lost there.

    Members:

      CAPACITY

      EXPLICIT

      RESIDUAL_SNAPSHOT
    """

    CAPACITY: typing.ClassVar[WeightBasis]
    EXPLICIT: typing.ClassVar[WeightBasis]
    RESIDUAL_SNAPSHOT: typing.ClassVar[WeightBasis]
    __members__: typing.ClassVar[dict[str, WeightBasis]]

    @typing.overload
    def __eq__(self, other: WeightBasis, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: WeightBasis, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class RouteTieBreak:
    """
    The choice between routes of equal cost.

    FEWER_HOPS prefers fewer hops and then the smaller sequence of EdgeIds. The other rules
    first prefer the route with the larger bottleneck, which is the smallest score of an edge on
    the route: the capacity for HIGHER_CAPACITY, the available capacity for
    HIGHER_AVAILABLE_CAPACITY, and the available capacity divided by the capacity for
    HIGHER_HEADROOM (0 for an edge of capacity 0).

    The available capacity is the supplied residual for spf and ksp, or the capacity without
    one; the free capacity including the policy's own traffic for ShortestPaths; and the
    unreserved bandwidth for DistributedTE. When parallel_edges is False, the same rule decides
    which of the cheapest edges between two nodes is kept.

    Members:

      FEWER_HOPS

      HIGHER_CAPACITY

      HIGHER_AVAILABLE_CAPACITY

      HIGHER_HEADROOM
    """

    FEWER_HOPS: typing.ClassVar[RouteTieBreak]
    HIGHER_AVAILABLE_CAPACITY: typing.ClassVar[RouteTieBreak]
    HIGHER_CAPACITY: typing.ClassVar[RouteTieBreak]
    HIGHER_HEADROOM: typing.ClassVar[RouteTieBreak]
    __members__: typing.ClassVar[dict[str, RouteTieBreak]]

    @typing.overload
    def __eq__(self, other: RouteTieBreak, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: RouteTieBreak, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class Direction:
    """
    The direction of a search: FORWARD follows the edges from the roots, and REVERSE goes
    against them, toward the roots. The edges of the returned DAG keep their own direction in
    both cases.

    Members:

      FORWARD

      REVERSE
    """

    FORWARD: typing.ClassVar[Direction]
    REVERSE: typing.ClassVar[Direction]
    __members__: typing.ClassVar[dict[str, Direction]]

    @typing.overload
    def __eq__(self, other: Direction, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: Direction, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class Eligibility:
    """
    Which nodes and edges of a graph may be used, for example during a failure or maintenance.
    The value is immutable and is built by Graph.eligibility or Eligibility.intersect.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @staticmethod
    def intersect(a: Eligibility, b: Eligibility) -> Eligibility:
        """
        The nodes and edges that both values allow. If the result equals one of the operands, that
        operand is returned; otherwise the result is a new value with a new uid. Raises ValueError
        if the values belong to different graphs.
        """

    def edge_allowed(self) -> numpy.typing.NDArray[numpy.bool_]:
        """
        read-only bool[E]: whether each edge is allowed, that is, neither it nor one of its
        endpoints is excluded
        """

    def node_allowed(self) -> numpy.typing.NDArray[numpy.bool_]:
        """
        read-only bool[N]: whether each node is allowed
        """

    def uid(self) -> int:
        """
        0 if everything is allowed, otherwise a number that no other value has
        """

class Graph:
    """
    An immutable directed graph with integer capacities and costs. Parallel edges and self-loops
    are allowed.

    The graph sorts its edges by source, cost, destination and position in the input. The rank
    of an edge in this order is its EdgeId, which identifies it in masks, paths and results.
    input_positions() maps EdgeIds back to the input.

    Capacities are whole numbers of units, where one unit is the resolution q, a power of two in
    [2^-32, 2^32]. Use to_units to convert physical values. Costs are positive integers and do
    not depend on q.
    """

    def __init__(
        self,
        num_nodes: typing.SupportsIndex,
        edge_sources: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        edge_destinations: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        edge_capacity_units: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        edge_costs: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        resolution: int | float | numpy.integer | numpy.floating,
        *,
        headroom_exempt_input_positions: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer] = (),
    ) -> None:
        """
        Builds a graph from arrays with one entry per edge. Capacities are in units, each in [0,
        2^62), and costs are at least 1. The sum of the capacities and the sum of the costs must be
        below 2^62. headroom_exempt_input_positions lists positions in the input arrays, not
        EdgeIds, of edges that T2's headroom objective ignores.

        A wrong type, including a bool or a float in place of an integer, raises TypeError, and a
        value outside its range raises ValueError. If the input has several defects, the first is
        reported in this order: resolution, capacities, array shapes, costs below 1, node IDs, sums,
        headroom_exempt_input_positions.
        """

    def edge_capacity_units(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        read-only int64[E]: the capacity of each edge in units, in EdgeId order
        """

    def edge_costs(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        read-only int64[E]: the cost of each edge, in EdgeId order
        """

    def edge_destinations(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32[E]: the destination node of each edge, in EdgeId order
        """

    def edge_sources(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32[E]: the source node of each edge, in EdgeId order
        """

    def eligibility(
        self,
        excluded_nodes: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer] = (),
        excluded_edges: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer] = (),
    ) -> Eligibility:
        """
        An Eligibility that excludes the given nodes and EdgeIds, in any order and with repeats
        allowed. Excluding a node also excludes the edges that touch it. IDs out of range raise
        ValueError.
        """

    def incoming_edges(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32[E]: the EdgeIds grouped by destination node; the in-edges of a node are in
        the order of cost, source and input position
        """

    def incoming_offsets(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32[N + 1]: the in-edges of node v are incoming_edges()[incoming_offsets()[v] :
        incoming_offsets()[v + 1]]
        """

    def input_positions(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32[E]: the position of each edge in the input arrays, in EdgeId order
        """

    def num_edges(self) -> int:
        """
        the number of edges E; EdgeIds run from 0 to E - 1
        """

    def num_nodes(self) -> int:
        """
        the number of nodes N; node IDs run from 0 to N - 1
        """

    def outgoing_offsets(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32[N + 1]: the out-edges of node u are the EdgeIds from outgoing_offsets()[u]
        to outgoing_offsets()[u + 1] - 1
        """

    def resolution(self) -> float:
        """
        the resolution q, the physical size of one unit
        """

    def uid(self) -> int:
        """
        a number that identifies this graph in the process and is never reused
        """

class PredecessorDAG:
    """
    An immutable set of routes through one graph, stored as a directed acyclic graph (DAG). For
    each node it lists the edges on which the routes arrive and the nodes they come from.

    The entries of node v are parents()[k] and via_edges()[k] for k from parent_offsets()[v] to
    parent_offsets()[v + 1] - 1, in ascending EdgeId. Two DAGs are equal if they belong to the
    same graph and have the same entries. Searches, Path.to_dag() and FlowRecord.route return
    such values, and from_csr builds one from arrays.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @staticmethod
    def from_csr(
        graph: Graph,
        parent_offsets: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        parents: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        via_edges: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
    ) -> PredecessorDAG:
        """
        Builds a DAG from arrays in the layout described for the class. parent_offsets has N + 1
        entries, starts at 0, never decreases and ends at the length of parents and via_edges. Each
        edge must lead from its parent to its node, the entries of a node must be in ascending
        EdgeId without repeats, and there must be no cycle. Raises TypeError for a wrong type and
        ValueError for any other defect.
        """

    def __eq__(self, arg0: typing.Any) -> bool: ...
    def __hash__(self) -> int: ...
    def __repr__(self) -> str: ...
    def graph_uid(self) -> int:
        """
        the uid() of the graph that the DAG belongs to
        """

    def parent_offsets(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32[N + 1]: the entries of node v are those from parent_offsets()[v] to
        parent_offsets()[v + 1] - 1; each call builds a new array
        """

    def parents(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32: the node that each entry comes from
        """

    def via_edges(self) -> numpy.typing.NDArray[numpy.int32]:
        """
        read-only int32: the EdgeId of each entry
        """

class Path:
    """
    An immutable route through one graph that visits no node twice. Each hop is a list of one or
    more parallel edges between the same two nodes. The cost of the path counts the cheapest
    edge of each hop.
    """

    def __eq__(self, arg0: typing.Any) -> bool: ...
    def __hash__(self) -> int: ...
    def __init__(
        self,
        graph: Graph,
        hops: collections.abc.Sequence[
            collections.abc.Sequence[typing.SupportsIndex]
            | numpy.typing.NDArray[numpy.integer]
        ]
        | numpy.typing.NDArray[numpy.integer],
    ) -> None:
        """
        Builds a path from a list of hops, each a non-empty list of EdgeIds. A path over single
        edges is [[e1], [e2], ...]. Raises ValueError if an EdgeId is out of range or repeated, the
        edges of a hop join different nodes, consecutive hops do not connect or a node is visited
        twice, and TypeError for a wrong type.
        """

    def __repr__(self) -> str: ...
    def cost(self) -> int:
        """
        the sum over the hops of the cost of the cheapest edge
        """

    def destination(self) -> int:
        """
        the last node of the path
        """

    def hops(self) -> list[list[int]]:
        """
        the hops as lists of EdgeIds, in the order in which they were given
        """

    def source(self) -> int:
        """
        the first node of the path
        """

    def to_dag(self) -> PredecessorDAG:
        """
        the PredecessorDAG with all the edges of the path
        """

class FlowRecord:
    """
    A snapshot of the traffic of one source or of one program entry on a ledger. For
    ShortestPaths and for CentralizedTE without a tunnel count there is one record per
    participating source, and for T1, T2 and Pinned one per entry of the program.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def admission(self) -> Admission:
        """
        LOSSLESS or LOSSY
        """

    @property
    def delivered(self) -> int:
        """
        the units delivered to the destinations
        """

    @property
    def destinations(self) -> list[int]:
        """
        the destination nodes, ascending
        """

    @property
    def edge_drops(self) -> list[tuple[int, int]]:
        """
        the units dropped on each edge as [(EdgeId, units)], ascending and summed over the calls of
        the epoch; empty under LOSSLESS
        """

    @property
    def edge_flows(self) -> list[tuple[int, int]]:
        """
        the units carried on each edge as [(EdgeId, units)], ascending
        """

    @property
    def edge_reservations(self) -> list[tuple[int, int]]:
        """
        the bandwidth that a T1 tunnel holds on each link of its path as [(EdgeId, units)],
        ascending; empty for other records
        """

    @property
    def entry_id(self) -> int | None:
        """
        the program entry that the record belongs to for T1, T2 and Pinned; otherwise None
        """

    @property
    def flow_id(self) -> tuple[int, int]:
        """
        the pair (ledger uid, id); an id is never reused within its ledger
        """

    @property
    def min_route_cost(self) -> int | None:
        """
        the cost of the cheapest path in the route, or None if the route is empty
        """

    @property
    def offered(self) -> int | None:
        """
        the units offered under LOSSY, summed over the calls of the epoch; None under LOSSLESS
        """

    @property
    def policy_id(self) -> int:
        """
        the number of the policy that created the record, unique within the ledger
        """

    @property
    def route(self) -> PredecessorDAG:
        """
        the route as a PredecessorDAG; reading the same state again can return a different object
        with an equal value
        """

    @property
    def sources(self) -> list[int]:
        """
        the source nodes, ascending
        """

class FlowLedger:
    """
    The traffic and the tunnel reservations of all the policies on one graph.

    The two are accounted separately. Carried traffic reduces residual(), the capacity that
    forwarding uses. The bandwidth held by T1 tunnels reduces unreserved(), which only the setup
    of tunnels uses. Traffic may therefore use bandwidth that a tunnel holds.

    Policies place and remove the traffic. reset() replaces the baselines and clears what
    deleted policies left behind. It is refused while a policy is bound to the ledger.
    """

    def __copy__(self) -> FlowLedger:
        """
        An independent ledger with the same baselines, records and holds and a new uid. Raises
        ValueError while a policy is bound to the ledger.
        """

    def __init__(
        self,
        graph: Graph,
        service_baseline: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        *,
        reservation_baseline: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
    ) -> None:
        """
        service_baseline and reservation_baseline give the free capacity and the reservable
        bandwidth at the start, in units per edge between 0 and the capacity of the edge. Without
        them, both start at the capacities. Use lower values for load from outside the library.
        Raises TypeError for a wrong type and ValueError for a wrong length or a value out of range.
        """

    def carried(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        int64[E] copy: the units that all policies carry on each edge
        """

    def graph(self) -> Graph:
        """
        the graph of the ledger
        """

    def record(
        self, flow_id: tuple[typing.SupportsIndex, typing.SupportsIndex]
    ) -> FlowRecord:
        """
        The record with this FlowId. Raises ValueError if it belongs to another ledger or no longer
        exists.
        """

    def records(self) -> list[FlowRecord]:
        """
        All records as snapshots in FlowId order, including those left by policies that were deleted
        without remove().
        """

    def reserved(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        int64[E] copy: the units that T1 tunnels hold on each edge
        """

    def reset(
        self,
        service_baseline: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        *,
        reservation_baseline: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
    ) -> None:
        """
        Clears the records and holds that deleted policies left behind and sets new baselines, by
        default the capacities. Raises ValueError while a policy is bound to the ledger.
        """

    def residual(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        int64[E] copy: the service baseline minus carried()
        """

    def saturated_boundary_edges(
        self,
        sources: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        eligibility: Eligibility | None = None,
    ) -> list[int]:
        """
        Reports where traffic from the sources meets full edges. The search follows allowed edges
        with free capacity from the allowed sources and returns the full ones that lead out of the
        area it reaches, in ascending EdgeId and without edges of capacity 0. It ignores
        destinations, so the result is not a cut between sources and destinations.
        """

    def unreserved(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        int64[E] copy: the reservation baseline minus reserved()
        """

class TunnelStatus:
    """
    The state of a tunnel.

    UP means the tunnel has a path. INSUFFICIENT_BANDWIDTH means T1 found no path with
    enough unreserved bandwidth or T2 left the tunnel down for lack of planning capacity.
    COST_CEILING_EXCEEDED means every path with enough bandwidth exceeded the T1 cost ceiling.
    A tunnel that could not be set up has no path and stays down on replay.

    FAILED and BLACKHOLED appear only in the by_tunnel rows of a failure study. A FAILED tunnel
    crosses a failed node or edge and has been withdrawn, so it gets no traffic. A BLACKHOLED
    one is still used, and its traffic is lost at the first failed element.

    Members:

      UP

      INSUFFICIENT_BANDWIDTH

      COST_CEILING_EXCEEDED

      FAILED

      BLACKHOLED
    """

    BLACKHOLED: typing.ClassVar[TunnelStatus]
    COST_CEILING_EXCEEDED: typing.ClassVar[TunnelStatus]
    FAILED: typing.ClassVar[TunnelStatus]
    INSUFFICIENT_BANDWIDTH: typing.ClassVar[TunnelStatus]
    UP: typing.ClassVar[TunnelStatus]
    __members__: typing.ClassVar[dict[str, TunnelStatus]]

    @typing.overload
    def __eq__(self, other: TunnelStatus, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: TunnelStatus, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class Tunnel:
    """
    One tunnel of a ForwardingProgram (read-only).

    - entry_id identifies the tunnel in its program. The numbers can have gaps, so it is not an
      index into program.tunnels.
    - head is its source, and local_index its position among the entries of that source.
    - destination, edges and path_cost describe the path. All three are None if the tunnel
      could not be set up.
    - status is UP, INSUFFICIENT_BANDWIDTH or COST_CEILING_EXCEEDED.
    - weight is its weight in the split of the head's traffic. For T1 and T2 it is 1, or 0 for a
      tunnel that is down; for a path of a controller it is the solved amount; and for a
      supplied route it is the supplied weight.
    - requested_bandwidth and reserved_bandwidth are what a T1 tunnel asked for and what it
      holds on every link of its path. They are 0 in other programs.
    - planned_bandwidth is what a T2 tunnel is planned with, which is never held. It is 0 in other
      programs.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def destination(self) -> int | None: ...
    @property
    def edges(self) -> tuple[int, ...] | None:
        """
        the EdgeIds of the path in order, or None for a tunnel that is down
        """

    @property
    def entry_id(self) -> int: ...
    @property
    def head(self) -> int: ...
    @property
    def local_index(self) -> int: ...
    @property
    def path_cost(self) -> int | None: ...
    @property
    def planned_bandwidth(self) -> int: ...
    @property
    def requested_bandwidth(self) -> int: ...
    @property
    def reserved_bandwidth(self) -> int: ...
    @property
    def status(self) -> TunnelStatus: ...
    @property
    def weight(self) -> int: ...

class RouteDefinition:
    """
    A route for ForwardingProgram.from_routes. A Path with one edge per hop becomes a tunnel,
    and a PredecessorDAG becomes a route that can branch. The head divides its traffic among its
    routes by their weights; a route of weight 0 carries nothing.
    """

    def __init__(
        self,
        head: typing.SupportsIndex,
        route: Path | PredecessorDAG,
        *,
        weight: typing.SupportsIndex = 1,
    ) -> None:
        """
        head is the source node where the route starts. A route that is neither a Path nor a
        PredecessorDAG raises TypeError. from_routes checks the values, including the range [0,
        2^62) of the weight.
        """

    def __repr__(self) -> str: ...
    @property
    def head(self) -> int:
        """
        the source node where the route starts
        """

    @property
    def route(self) -> Path | PredecessorDAG:
        """
        the Path or the PredecessorDAG
        """

    @property
    def weight(self) -> int:
        """
        the weight of the route among the routes of its head
        """

class ForwardingProgram:
    """
    The routes and integer weights that a policy forwards by, as an immutable value.
    Pinned(program) uses it again on any ledger of the same graph, for example to study a
    failure.

    A policy provides its program as FlowPolicy.program, and a result contains one if
    OutputOptions(program=True) was requested. from_routes and from_dag build programs from your
    own routes.

    Traffic is divided first among the sources, equally or by source_weights, and then by each
    source among its entries by highest averages over their weights. Identical routes stay
    separate entries.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @staticmethod
    def from_dag(
        graph: Graph,
        sources: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        destinations: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        dag: PredecessorDAG,
        *,
        allocation: RouteAllocation | None = None,
        weight_basis: WeightBasis | None = None,
        edge_weights: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        residual: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
    ) -> ForwardingProgram:
        """
        Builds a program in which all the sources share the routes of one DAG. A router adds up the
        traffic of all the sources that reach it and splits it once, as ShortestPaths does. The
        total is divided equally among the sources that reach a destination in the DAG; the others
        do not take part.

        allocation is EQUAL (the default) or WEIGHTED. weight_basis selects the weights of a
        WEIGHTED split as for ShortestPaths. EXPLICIT needs edge_weights, and RESIDUAL_SNAPSHOT
        needs residual, the free capacity per edge in units. Raises TypeError for a wrong type and
        ValueError for any other defect.
        """

    @staticmethod
    def from_routes(
        graph: Graph,
        sources: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        destinations: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        routes: collections.abc.Sequence[RouteDefinition],
        *,
        allocation: RouteAllocation | None = None,
        weight_basis: WeightBasis | None = None,
        edge_weights: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        residual: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
    ) -> ForwardingProgram:
        """
        Builds a program from a list of RouteDefinition values. Their order and duplicates are kept,
        and the position in the list is the entry_id. The total is divided equally among the sources
        that have a route.

        A path must start at its head and end at the first destination it meets. A PredecessorDAG
        must lead from its head to a destination, and each one splits its own traffic, even where
        several of them meet at a router. For these routes, allocation is EQUAL (the default) or
        WEIGHTED, with weight_basis, edge_weights and residual as for from_dag; the options are
        refused if every route is a Path.

        Raises TypeError for a wrong type and ValueError for any other defect. The text for a
        defective route begins with its position, routes[i].
        """

    @property
    def destinations(self) -> tuple[int, ...]:
        """
        the destination nodes, ascending
        """

    @property
    def source_weights(self) -> tuple[tuple[int, int], ...] | None:
        """
        the weights of the sources as ((source, weight), ...), ascending, or None if the sources
        share equally; the program of a controller with OPTIMIZED sources keeps the amounts it
        solved for
        """

    @property
    def sources(self) -> tuple[int, ...]:
        """
        the source nodes, ascending
        """

    @property
    def tunnels(self) -> tuple[Tunnel, ...]:
        """
        the tunnels in ascending entry_id; routes that can branch are not listed
        """

class AbsoluteCost:
    """
    A cost ceiling: paths that cost at most this amount are accepted.
    """

    def __eq__(self, arg0: typing.Any) -> bool: ...
    def __hash__(self) -> int: ...
    def __init__(self, cost: typing.SupportsIndex) -> None:
        """
        cost is an integer. A negative one is refused where the ceiling is used.
        """

    def __repr__(self) -> str: ...
    @property
    def cost(self) -> int:
        """
        the largest cost that is accepted
        """

class CostStretch:
    """
    A cost ceiling relative to the shortest path: paths that cost at most factor times the
    shortest cost are accepted. The comparison is exact. The shortest cost counts all allowed
    edges, including full ones and those of capacity 0. For DistributedTE it is the smallest one
    of all the heads.
    """

    def __eq__(self, arg0: typing.Any) -> bool: ...
    def __hash__(self) -> int: ...
    def __init__(self, factor: fractions.Fraction | typing.SupportsIndex) -> None:
        """
        factor is an integer or a fractions.Fraction. A float raises TypeError: write Fraction(6, 5)
        for 1.2. The reduced numerator and denominator must fit in 64 bits. A factor below 1 is
        refused where the ceiling is used.
        """

    def __repr__(self) -> str: ...
    @property
    def factor(self) -> fractions.Fraction:
        """
        the factor as a reduced fractions.Fraction
        """

class TunnelCount:
    """
    The number of tunnels per head, from 1 to 10000.

    With up_to=True, which only CentralizedTE accepts, the controller chooses a count from 1 to
    per_head for each head. All start with one tunnel. A head gets another if its current
    tunnels cannot fit its share of the available bandwidth or use last-resort edges. If no
    such head can grow and a share still does not fit, heads blocking it can get more tunnels.
    Each step lays all tunnels again. The controller prefers the layout with the most planned
    bandwidth, then the least of it on last-resort edges, then the fewest tunnels.
    """

    def __eq__(self, arg0: typing.Any) -> bool: ...
    def __hash__(self) -> int: ...
    def __init__(self, per_head: typing.SupportsIndex, *, up_to: bool = False) -> None:
        """
        per_head is an integer. The range [1, 10000] is checked where the count is used.
        """

    def __repr__(self) -> str: ...
    @property
    def per_head(self) -> int:
        """
        the number of tunnels per head, or the largest one with up_to
        """

    @property
    def up_to(self) -> bool:
        """
        whether the controller may choose a smaller count, for each head
        """

class ShortestPaths:
    """
    Routing over shortest paths, as routers with an interior gateway protocol such as OSPF or
    IS-IS do it. Each source sends to its nearest destinations.

    EQUAL allocation, the default, is ECMP and WEIGHTED is WCMP. Both divide the total equally
    among the sources, and a router that several sources reach splits their traffic together.
    OPTIMIZED is a controller that may use only these shortest routes.

    Capacity does not affect which routes are the shortest. EQUAL sends an edge of capacity 0
    its share, which is lost or stops admission, and WEIGHTED gives such an edge weight 0. The
    routes and weights are prepared by the first positive place of an epoch and by every replace
    and evaluate. OPTIMIZED solves again within these routes at every positive place, so its
    paths and their amounts can change.
    """

    def __init__(
        self,
        *,
        allocation: RouteAllocation = ...,
        source_allocation: SourceAllocation | None = None,
        weight_basis: WeightBasis | None = None,
        edge_weights: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        tie_break: RouteTieBreak = ...,
        multipath: bool = True,
        parallel_edges: bool = True,
    ) -> None:
        """
        ShortestPaths() without arguments is ECMP over all shortest paths.

        source_allocation is EQUAL for EQUAL and WEIGHTED allocation. For OPTIMIZED it is OPTIMIZED
        by default or EQUAL. weight_basis applies to WEIGHTED and is CAPACITY by default;
        edge_weights, one integer in [0, 2^62) per edge in EdgeId order, is required with EXPLICIT
        and refused otherwise.

        With multipath=False each source uses one path, and with parallel_edges=False one edge per
        pair of nodes. tie_break chooses among them. A HIGHER_* rule needs one of the two to be
        False, and several sources with multipath=False need FEWER_HOPS.

        A wrong type raises TypeError here. The combination is checked, with ValueError, when a
        policy or an evaluator uses the model.
        """

    def __repr__(self) -> str: ...
    @property
    def allocation(self) -> RouteAllocation:
        """
        EQUAL, WEIGHTED or OPTIMIZED
        """

    @property
    def edge_weights(self) -> tuple[int, ...] | None:
        """
        the EXPLICIT weights as a tuple with one integer per edge, or None
        """

    @property
    def multipath(self) -> bool:
        """
        True: use every route of equal cost; False: use one path per source
        """

    @property
    def parallel_edges(self) -> bool:
        """
        True: use all the parallel edges of a route; False: use one per pair of nodes, chosen by
        cost and tie_break
        """

    @property
    def source_allocation(self) -> SourceAllocation | None:
        """
        the source allocation, or None if it was not given; the config of a policy shows the default
        """

    @property
    def tie_break(self) -> RouteTieBreak:
        """
        the rule for choosing among routes of equal cost
        """

    @property
    def weight_basis(self) -> WeightBasis | None:
        """
        the source of the WEIGHTED weights, or None if it was not given; the config of a policy
        shows the default
        """

class DistributedTE:
    """
    Tunnels that each source sets up for itself, like the head ends of RSVP-TE. This model is
    called T1.

    The design demand is divided equally among the heads and then among the tunnels of each
    head, which gives the bandwidth that each tunnel requests. In turns, each head searches a
    path for its next tunnel over the links that have at least that much unreserved bandwidth,
    and at least min_unreserved_bandwidth. A tunnel that finds a path within cost_ceiling comes
    up and holds its request on every link. Otherwise it stays down and holds nothing until the
    tunnels are set up again.

    The offer is divided equally among the heads and then among the tunnels of each head that
    are up. A head without one loses its share. A tunnel can carry more than it holds, since
    holds only affect the setup of tunnels.

    With last_resort, a path with fewer marked edges is preferred to a cheaper one. If the
    tunnels found without marks admit more under LOSSLESS, or deliver more under LOSSY, they are
    used instead.
    """

    def __init__(
        self,
        tunnel_count: TunnelCount,
        *,
        cost_ceiling: AbsoluteCost | CostStretch | None = None,
        min_unreserved_bandwidth: typing.SupportsIndex = 0,
        tie_break: RouteTieBreak = ...,
        parallel_edges: bool = True,
        last_resort: Eligibility | None = None,
    ) -> None:
        """
        tunnel_count is a TunnelCount without up_to. cost_ceiling is an AbsoluteCost, a CostStretch
        or None. min_unreserved_bandwidth is a number of units in [0, 2^62) that a link must have
        free to be used; it is never held. tie_break and parallel_edges choose among paths of equal
        cost by the unreserved bandwidth. last_resort is an Eligibility that excludes only edges;
        these edges are used last and not forbidden.

        A wrong type raises TypeError here. The values are checked, with ValueError, when a policy
        or an evaluator uses the model.
        """

    def __repr__(self) -> str: ...
    @property
    def cost_ceiling(self) -> AbsoluteCost | CostStretch | None:
        """
        the AbsoluteCost or CostStretch that limits the cost of a path, or None
        """

    @property
    def last_resort(self) -> Eligibility | None:
        """
        the Eligibility whose excluded edges are used last, or None
        """

    @property
    def min_unreserved_bandwidth(self) -> int:
        """
        the unreserved units that a link needs to be considered, even if a tunnel requests less;
        never held
        """

    @property
    def parallel_edges(self) -> bool:
        """
        True: consider all parallel edges; False: consider one per pair of nodes, chosen by
        last-resort mark, cost and tie_break
        """

    @property
    def tie_break(self) -> RouteTieBreak:
        """
        the rule for choosing among paths of equal cost
        """

    @property
    def tunnel_count(self) -> TunnelCount:
        """
        the number of tunnels per head
        """

class CentralizedTE:
    """
    A controller that sees the whole network and can use any route, or only the edges of
    support.

    Without tunnel_count it finds the flow that delivers the most, up to the offer, at the
    lowest total cost. It can move its own earlier traffic but not that of other policies.
    source_allocation decides whether it may choose how much each source sends (OPTIMIZED) or
    has to divide the total equally (EQUAL) or by source_weights (WEIGHTED). A place solves for
    the amount already delivered plus the new offer. Its program contains one tunnel for each
    path of the solution.

    With tunnel_count the model is called T2. Each head asks for an equal part of the design
    demand. If the full design does not fit, the controller shares the available bandwidth
    among the heads in proportion to what they ask for. Each head divides its share equally
    among its tunnels. In each round every head lays one tunnel on the cheapest path that can
    carry its part. If no such path exists, the tunnel takes as much as fits on one path.
    With prefer_headroom, link use breaks ties between paths of equal cost.

    For example, 12 heads with 16 tunnels each share a link of 2560 units. For a design of
    256000 units the first four heads get 214 units each and the other eight get 213 each.
    All 192 tunnels come up and LOSSLESS admits 2560 units.

    Planned bandwidth is never reserved. Traffic splits equally among the heads and then
    among the tunnels of each head that are up, regardless of planned bandwidth. Under LOSSY
    a head with no working tunnel loses its share.

    With last_resort, fewer marked edges take precedence over lower cost. If marks leave
    a share short, T2 also tries a layout without marks and uses it if it plans more in total.
    """

    def __init__(
        self,
        *,
        source_allocation: SourceAllocation,
        source_weights: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        support: PredecessorDAG | None = None,
        tunnel_count: TunnelCount | None = None,
        prefer_headroom: bool = False,
        last_resort: Eligibility | None = None,
    ) -> None:
        """
        source_allocation is required. WEIGHTED needs source_weights, one integer in [0, 2^62) per
        node of the graph, of which only those of the sources are used. T2 with several sources
        needs EQUAL.

        support is a PredecessorDAG that restricts the controller to its edges. tunnel_count is a
        TunnelCount and selects T2. prefer_headroom applies only to T2. last_resort is an
        Eligibility that excludes only edges; these edges are used last and not forbidden.

        A wrong type raises TypeError here. The combination is checked, with ValueError, when a
        policy or an evaluator uses the model.
        """

    def __repr__(self) -> str: ...
    @property
    def last_resort(self) -> Eligibility | None:
        """
        the Eligibility whose excluded edges are used last, or None
        """

    @property
    def prefer_headroom(self) -> bool:
        """
        whether T2 prefers less heavily used paths among paths of equal cost
        """

    @property
    def source_allocation(self) -> SourceAllocation:
        """
        EQUAL, OPTIMIZED or WEIGHTED
        """

    @property
    def source_weights(self) -> tuple[int, ...] | None:
        """
        the declared weights as a tuple with one integer per node, or None
        """

    @property
    def support(self) -> PredecessorDAG | None:
        """
        the PredecessorDAG that limits the usable edges, or None
        """

    @property
    def tunnel_count(self) -> TunnelCount | None:
        """
        the number of tunnels per head for T2, or None
        """

class Pinned:
    """
    Forwards over a program that already exists and computes no routes. The policy must have the
    same sources and destinations as the program.

    The policy's eligibility models a failure that the network has noticed. Tunnels that touch
    an excluded node or edge are withdrawn, branching routes lose their excluded edges, and a
    source that can no longer reach a destination leaves its share to the others. black_holes
    models a failure that nothing has reacted to. The program stays unchanged, and traffic that
    reaches an excluded element of this mask is lost there.
    """

    def __init__(
        self, program: ForwardingProgram, *, black_holes: Eligibility | None = None
    ) -> None:
        """
        program is a ForwardingProgram, and black_holes an Eligibility or None. Both must belong to
        the graph of the policy, which is checked when a policy or an evaluator uses the model.
        """

    def __repr__(self) -> str: ...
    @property
    def black_holes(self) -> Eligibility | None:
        """
        the Eligibility whose excluded nodes and edges lose the traffic that reaches them, or None
        """

    @property
    def program(self) -> ForwardingProgram:
        """
        the program that is forwarded
        """

class FlowPolicyConfig:
    """
    The routing model of a demand and its admission rule, LOSSLESS by default.

    The routing is a ShortestPaths, DistributedTE, CentralizedTE or Pinned value, which holds
    all the options of its model. A policy or an evaluator checks the combination and raises
    ValueError if the settings do not go together.
    """

    def __init__(
        self,
        *,
        routing: ShortestPaths | DistributedTE | CentralizedTE | Pinned,
        admission: Admission = ...,
    ) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def admission(self) -> Admission:
        """
        LOSSLESS or LOSSY
        """

    @property
    def routing(self) -> ShortestPaths | DistributedTE | CentralizedTE | Pinned:
        """
        the ShortestPaths, DistributedTE, CentralizedTE or Pinned value
        """

class OutputOptions:
    """
    Selects the result fields that cost extra time or memory. Each option requests the field of
    PlacementResult with the same name, which is None otherwise.
    """

    def __init__(
        self,
        *,
        edge_flows: bool = False,
        residual: bool = False,
        saturated_boundary_edges: bool = False,
        edge_reservations: bool = False,
        min_cut: bool = False,
        program: bool = False,
        by_source: bool = False,
    ) -> None: ...
    @property
    def by_source(self) -> bool:
        """
        request PlacementResult.by_source
        """

    @property
    def edge_flows(self) -> bool:
        """
        request PlacementResult.edge_flows
        """

    @property
    def edge_reservations(self) -> bool:
        """
        request PlacementResult.edge_reservations
        """

    @property
    def min_cut(self) -> bool:
        """
        request PlacementResult.min_cut
        """

    @property
    def program(self) -> bool:
        """
        request PlacementResult.program
        """

    @property
    def residual(self) -> bool:
        """
        request PlacementResult.residual
        """

    @property
    def saturated_boundary_edges(self) -> bool:
        """
        request PlacementResult.saturated_boundary_edges
        """

class Termination:
    """
    How a call ended.

    COMPLETE: the offer was 0, the whole offer was admitted under LOSSLESS, or a finite offer
    was sent under LOSSY. Under LOSSY some of the traffic may have been lost. NO_ROUTE: no
    source has a route to a destination. NO_ACTIVE_WEIGHT: the program has routes, but none can
    take traffic, because the weights that remain are 0 or every tunnel that was up has failed.
    EXHAUSTED: less than the offer was admitted, or the offer was infinite.

    If several apply, the first counts in this order: an offer of 0, NO_ROUTE, NO_ACTIVE_WEIGHT,
    then COMPLETE or EXHAUSTED.

    Members:

      COMPLETE

      NO_ROUTE

      EXHAUSTED

      NO_ACTIVE_WEIGHT
    """

    COMPLETE: typing.ClassVar[Termination]
    EXHAUSTED: typing.ClassVar[Termination]
    NO_ACTIVE_WEIGHT: typing.ClassVar[Termination]
    NO_ROUTE: typing.ClassVar[Termination]
    __members__: typing.ClassVar[dict[str, Termination]]

    @typing.overload
    def __eq__(self, other: Termination, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: Termination, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class SourceFlow:
    """
    The traffic of one input source in the current epoch. Sources that do not take part have
    rows of zeros. Under LOSSY, offered = delivered + source_drops + total_edge_drops.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def admitted(self) -> int:
        """
        the units that entered the network: delivered under LOSSLESS, offered under LOSSY
        """

    @property
    def delivered(self) -> int:
        """
        the units delivered to the destinations
        """

    @property
    def offered(self) -> int | None:
        """
        the units that the source sent under LOSSY; None under LOSSLESS
        """

    @property
    def source(self) -> int:
        """
        the source node
        """

    @property
    def source_drops(self) -> int:
        """
        the units lost outside edges, at the source or at a router whose next hops all have weight
        0; 0 under LOSSLESS
        """

    @property
    def total_edge_drops(self) -> int:
        """
        the units dropped on edges; 0 under LOSSLESS
        """

class TunnelFlow:
    """
    The traffic of one tunnel in the current epoch. It is a second view of the traffic that
    SourceFlow reports by source, so the two must not be added. What a head loses because it has
    no usable tunnel appears only in its SourceFlow.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def assigned(self) -> int:
        """
        the units that the head sent over the tunnel
        """

    @property
    def delivered(self) -> int:
        """
        the units that the tunnel delivered
        """

    @property
    def entry_id(self) -> int:
        """
        the entry_id of the tunnel in its program
        """

    @property
    def head(self) -> int:
        """
        the source node of the tunnel
        """

    @property
    def status(self) -> TunnelStatus:
        """
        the TunnelStatus: UP, the reason why the tunnel is not set up, or FAILED or BLACKHOLED
        in a failure study
        """

    @property
    def total_edge_drops(self) -> int:
        """
        the units of the tunnel that were dropped on edges
        """

class HeadPlan:
    """
    The tunnels of one head in a TunnelPlan.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def bandwidth(self) -> int:
        """
        what its tunnels are planned with together, for T2, or hold, for T1; less than
        design_demand if some share does not fit
        """

    @property
    def design_demand(self) -> int | float:
        """
        the head's share of the design demand, or float('inf') if the design is unlimited
        """

    @property
    def head(self) -> int:
        """
        the source node of the tunnels
        """

    @property
    def tunnel_count(self) -> int:
        """
        the number of its tunnels; with up_to, the count that was chosen
        """

    @property
    def tunnels_up(self) -> int:
        """
        how many of them are up
        """

class TunnelPlan:
    """
    How T1 or T2 set up its tunnels: the design demand, and for each head its share, its
    tunnels and their bandwidth. The fields that only T2 has are None for T1.

    The plan describes the network at the time of the setup. forward returns it unchanged, even
    if capacity has been taken by others since.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def by_head(self) -> tuple[HeadPlan, ...]:
        """
        the HeadPlan of each head, in ascending node ID
        """

    @property
    def design_demand(self) -> int | float:
        """
        the demand for which the tunnels were set up, or float('inf') if it is unlimited
        """

    @property
    def headroom_penalty(self) -> int | None:
        """
        For T2 with prefer_headroom, sum the fraction of capacity in use on each link after each
        tunnel is added to it. Scale each term by 2^32 and round it down before summing. Exempt
        links contribute zero. Without this option the result is None.
        """

    @property
    def max_lossless_offer(self) -> int | None:
        """
        T2: the largest offer that the tunnels carry without loss; a head without tunnels limits it,
        because it cannot carry its share
        """

    @property
    def total_planned_bandwidth(self) -> int | None:
        """
        T2: the planned bandwidth of all tunnels
        """

    @property
    def total_reserved_bandwidth(self) -> int:
        """
        the bandwidth held by T1 tunnels, each counted once; 0 for T2
        """

    @property
    def total_tunnel_cost(self) -> int | None:
        """
        T2: the sum of the path costs of all tunnels
        """

class PlacementResult:
    """
    The result of one call, in whole units.

    The fields that begin with call_, delivery_delta, termination and the three change flags
    describe the call. The others describe the demand after the call, summed over the epoch,
    which starts again at every replace, forward and remove. For evaluate they describe the
    demand as it would be.

    Under LOSSLESS, requested = delivered + unadmitted for finite offers. Under LOSSY, offered =
    delivered + source_drops + the sum of edge_drops. Fields that depend on an OutputOptions
    flag are None unless requested.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def admitted(self) -> int:
        """
        the units that entered the network: delivered under LOSSLESS, offered under LOSSY
        """

    @property
    def by_source(self) -> tuple[SourceFlow, ...] | None:
        """
        on request: one SourceFlow per input source, ascending. The rows add up to the totals with
        two exceptions under LOSSY. If no source has a route, or all the source weights of a
        replayed controller program are 0, the whole offer is in source_drops and the rows are zero.
        """

    @property
    def by_tunnel(self) -> tuple[TunnelFlow, ...]:
        """
        one TunnelFlow per tunnel of the program, in ascending entry_id
        """

    @property
    def call_delivered(self) -> int:
        """
        the units delivered by this call; for replace, forward and evaluate, the whole new delivery
        """

    @property
    def call_edge_drops(self) -> list[tuple[int, int]]:
        """
        the units that this call lost on edges as [(EdgeId, units)], ascending
        """

    @property
    def call_path_refused(self) -> int:
        """
        in a priority placement, the units that EXPLICIT weights of 0 would refuse even with
        unlimited capacity; otherwise 0
        """

    @property
    def call_source_drops(self) -> int:
        """
        the units that this call lost outside edges: at a source without a usable route, or at a
        router further along the route whose next hops all have weight 0
        """

    @property
    def call_undelivered(self) -> int | float:
        """
        the offer minus call_delivered, or float('inf') for an infinite offer; a later call does not
        offer it again
        """

    @property
    def delivered(self) -> int:
        """
        the units that the demand delivers
        """

    @property
    def delivery_delta(self) -> int:
        """
        the change in the delivery of the demand, which can be negative except for place
        """

    @property
    def edge_drops(self) -> list[tuple[int, int]]:
        """
        the units lost on edges in the epoch as [(EdgeId, units)], ascending
        """

    @property
    def edge_flows(self) -> numpy.typing.NDArray[numpy.int64] | None:
        """
        on request: int64[E], the units that the policy carries on each edge
        """

    @property
    def edge_reservations(self) -> numpy.typing.NDArray[numpy.int64] | None:
        """
        on request: int64[E], the units that the policy holds on each edge; zeros for models that
        hold nothing
        """

    @property
    def marginal_cost_curve(self) -> list[tuple[int, int]] | None:
        """
        for CentralizedTE with OPTIMIZED sources, without a support and a tunnel count: how much
        each further unit adds to the total cost, as [(cost, units)], including the cost of
        rerouting earlier units. With last_resort the cost can fall and even be negative.

        place reports the curve of all the traffic of the policy, and place(0) repeats the last one.
        forward solves nothing and reports None. If no source has a route, the curve is empty. For
        all other models it is None.
        """

    @property
    def min_cut(self) -> list[int] | None:
        """
        on request, for CentralizedTE with OPTIMIZED sources, without a support and a tunnel count:
        the EdgeIds of the minimum cut closest to the sources, ascending. Edges that had no free
        capacity before are included. It is None after place(0). Otherwise it is empty if no source
        has a route, and None after forward and if the offer stopped the solve below the maximum
        flow.
        """

    @property
    def offered(self) -> int | None:
        """
        the units sent under LOSSY; None under LOSSLESS. After an infinite offer this is the finite
        amount that the sources sent.
        """

    @property
    def plan(self) -> TunnelPlan | None:
        """
        the TunnelPlan for T1 and T2, or None. In a priority placement with captured programs, the
        plan of the LSP set if the claim uses exactly one.
        """

    @property
    def program(self) -> ForwardingProgram | None:
        """
        on request: the program after the call, or the one that evaluate computed; None if no routes
        have been prepared yet
        """

    @property
    def requested(self) -> int | float:
        """
        the sum of the offers, or float('inf') after an infinite one
        """

    @property
    def reservations_changed(self) -> bool:
        """
        whether the bandwidth that a T1 tunnel requests or holds changed; only replace and evaluate
        of T1 can set it
        """

    @property
    def residual(self) -> numpy.typing.NDArray[numpy.int64] | None:
        """
        on request: int64[E], the free capacity of the whole ledger after the call
        """

    @property
    def routes_changed(self) -> bool:
        """
        whether the routes of the program changed, including their order and duplicates; the first
        program always sets it if it has an entry
        """

    @property
    def saturated_boundary_edges(self) -> list[int] | None:
        """
        on request: FlowLedger.saturated_boundary_edges for the sources and the eligibility of the
        policy, after the call
        """

    @property
    def source_drops(self) -> int:
        """
        the units lost outside edges in the epoch; 0 under LOSSLESS
        """

    @property
    def termination(self) -> Termination:
        """
        how the call ended
        """

    @property
    def total_cost(self) -> int | None:
        """
        for CentralizedTE without a tunnel count and ShortestPaths with OPTIMIZED allocation: the
        sum of cost times flow over the edges; otherwise None
        """

    @property
    def unadmitted(self) -> int | None:
        """
        the units refused under LOSSLESS, or None after an infinite offer; 0 under LOSSY
        """

    @property
    def weights_changed(self) -> bool:
        """
        whether a weight of a source, route or next hop changed; a missing entry counts as weight 0
        """

class Claim:
    """
    One demand of a priority that place_priority places.

    - sources, destinations and offer, a finite number of units, describe the demand.
    - routing is a routing model without an admission rule, because a priority is always
      lossless. T1 and T2 routing belongs in an LspSet.
    - eligibility excludes nodes and edges for this claim.
    - lsp_sets maps a source to the ranks of the LspSet values that it may use.
    - synthetic_ingress lists the EdgeIds that lead from an artificial common source to the
      physical sources. It works only with LSP sets or a Pinned tunnel program.
    """

    def __init__(
        self,
        sources: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        destinations: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        offer: typing.SupportsIndex,
        routing: ShortestPaths | DistributedTE | CentralizedTE | Pinned,
        *,
        eligibility: Eligibility | None = None,
        lsp_sets: collections.abc.Mapping[
            typing.SupportsIndex, collections.abc.Sequence[typing.SupportsIndex]
        ]
        | None = None,
        synthetic_ingress: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer] = (),
    ) -> None: ...

class LspSet:
    """
    Tunnels to one destination that several claims of a priority share.

    The tunnels avoid everything this set or its claims exclude. DistributedTE plans for the
    sum of the offers that can use the set. CentralizedTE with a tunnel count plans for each
    offer just once, dividing it among the sets that can carry it. If a claim has a choice of
    sets or the full designs do not fit, the controller shares capacity in proportion to the
    requests before laying tunnels. Each round visits sets by rank and heads by node ID.

    With Pinned routing, the set has the tunnels of that program, which were laid before. Their
    planned bandwidth is taken from what the other sets are laid on. A head must give its tunnels
    equal weights, and none may use an edge that the set or a claim excludes.
    """

    def __init__(
        self,
        sources: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        destinations: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        routing: DistributedTE | CentralizedTE | Pinned,
        *,
        eligibility: Eligibility | None = None,
    ) -> None: ...

class PriorityPlacement:
    """
    The result of place_priority: one row per claim, and the capacity that is left for the next
    priority.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def lsp_plans(self) -> collections.abc.Mapping[int, TunnelPlan]:
        """
        The TunnelPlan of each LSP set by rank (read-only). It is empty unless
        OutputOptions(program=True) was requested. A set with Pinned routing has no plan here.
        """

    @property
    def lsp_programs(self) -> collections.abc.Mapping[int, ForwardingProgram]:
        """
        The ForwardingProgram with the tunnels of each LSP set by rank (read-only). It is empty
        unless OutputOptions(program=True) was requested. To use the tunnels for other offers, pin
        the program in an LspSet.
        """

    @property
    def plannable(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        What controllers of the next priority may plan their tunnels on, in units per EdgeId: minus
        the plans of the tunnels of a controller, whatever they carry, and minus the traffic of
        the other claims. Pass it to the call for the next priority.
        """

    @property
    def reservable(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        The reservable bandwidth that remains, in units per EdgeId. Pass it to the call for the next
        priority.
        """

    @property
    def rows(self) -> collections.abc.Mapping[int, PlacementResult]:
        """
        The PlacementResult of each claim by rank (read-only).
        """

    @property
    def service(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        The free capacity that remains, in units per EdgeId. Pass it to the call for the next
        priority.
        """

class PlacedLspSet:
    """
    The tunnels of one LSP set, from place_lsp_sets.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def plan(self) -> TunnelPlan:
        """
        the TunnelPlan
        """

    @property
    def program(self) -> ForwardingProgram:
        """
        the ForwardingProgram with the tunnels
        """

class LspSetPlacement:
    """
    The result of place_lsp_sets.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def divisions(self) -> tuple[tuple[int, ...], ...]:
        """
        For each choice, the units that its head sends over each of its sets. They add up to the offer.
        """

    @property
    def plannable(self) -> numpy.typing.NDArray[numpy.int64]:
        """
        What the plans leave of plannable, in units per EdgeId.
        """

    @property
    def sets(self) -> collections.abc.Mapping[int, PlacedLspSet]:
        """
        The PlacedLspSet of each set by rank (read-only).
        """

class CaseColumns:
    """
    Results of place_cases. Each row of index locates the four readings of one case in values.
    A value of -2 reuses the control's reading and -1 means unavailable. totals gives amounts
    by scope and overall. failures records cases where forwarding did not converge.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def costs(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def drops(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def failures(self) -> dict[int, tuple[int, str, list[int], str]]: ...
    @property
    def fullest(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def index(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def kept(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def loads(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def paths(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def totals(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def tunnels(self) -> numpy.typing.NDArray[numpy.int64]: ...
    @property
    def values(self) -> numpy.typing.NDArray[numpy.int64]: ...

class ForwardingReplay:
    """
    A program and the fixed traffic to send over it with replay_forwarding.

    injections lists (source, units) pairs, with each source at most once. Sources that are left
    out send nothing. If the program belongs to an artificial source that stands for several
    physical ones, synthetic_ingress lists the EdgeIds from it to them, and the injections name
    the physical sources.
    """

    def __init__(
        self,
        program: ForwardingProgram,
        injections: collections.abc.Sequence[
            tuple[typing.SupportsIndex, typing.SupportsIndex]
        ],
        *,
        synthetic_ingress: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer] = (),
    ) -> None: ...
    @property
    def injections(self) -> tuple[tuple[int, int], ...]: ...
    @property
    def program(self) -> ForwardingProgram: ...
    @property
    def synthetic_ingress(self) -> tuple[int, ...]: ...

class ForwardingDelivery:
    """
    What replay_forwarding delivered and lost for one demand. edge_flows and edge_drops are
    tuples of (EdgeId, units) pairs in ascending EdgeId order. source_drops counts all losses
    outside edges, including those at a router whose next hops all have weight 0. by_source
    and by_tunnel show the traffic per physical source and per tunnel.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def by_source(self) -> tuple[SourceFlow, ...]: ...
    @property
    def by_tunnel(self) -> tuple[TunnelFlow, ...]: ...
    @property
    def delivered(self) -> int: ...
    @property
    def edge_drops(self) -> tuple[tuple[int, int], ...]: ...
    @property
    def edge_flows(self) -> tuple[tuple[int, int], ...]: ...
    @property
    def source_drops(self) -> int: ...

class ContendedThroughTailError(ValueError):
    """
    A replay of shared LSP sets that cannot attribute a loss: a claim sends traffic through the
    destination of a set to another destination, and several claims compete for an edge on its
    way that drops traffic. edge is that EdgeId, and claims lists the ranks of the claims.
    """

    edge: int
    claims: tuple[int, ...]

class ShortestPathCacheStats:
    """
    Counters of a ShortestPathCache. Each one is exact, but other threads can change the cache
    between reading two of them.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def bytes(self) -> int:
        """
        the size of the stored arrays
        """

    @property
    def entries(self) -> int:
        """
        the number of entries
        """

    @property
    def hits(self) -> int:
        """
        the number of lookups that found an entry; clear() does not reset it
        """

    @property
    def live_values(self) -> int:
        """
        the number of cached DAGs that are still in use anywhere, including those in the cache
        """

    @property
    def misses(self) -> int:
        """
        the number of lookups that found no entry; clear() does not reset it
        """

class ShortestPathCacheMiss(Exception):
    """
    A lookup in a frozen ShortestPathCache found no entry. This class is neither a ValueError
    nor a RuntimeError.
    """

class ShortestPathCache:
    """
    Keeps the shortest-path DAGs of one graph for reuse by ShortestPaths policies and
    evaluators. The key of an entry is the set of nodes that the search started from (for
    routing, the destinations), its direction and the uid of the Eligibility. It does not depend
    on tie_break, multipath or parallel_edges, so demands with different choices share it.

    A new cache is building: a lookup that finds nothing searches and stores the result, and
    only one call at a time can use the cache, with a single worker. freeze() makes it
    read-only, so that many threads can share it, and a missing entry then raises
    ShortestPathCacheMiss. thaw() returns it to building. Both, and clear(), wait until active
    calls have finished.

    If a call fails, a building cache keeps the complete entries that were found before. They
    stay valid. A frozen cache counts a hit only for calls that succeed.
    """

    def __init__(self, graph: Graph) -> None:
        """
        An empty cache for the graph, in building mode.
        """

    def clear(self) -> None:
        """
        Empties a building cache. Raises ValueError if the cache is frozen.
        """

    def freeze(self) -> None:
        """
        Waits for active calls and makes the cache read-only.
        """

    def graph_uid(self) -> int:
        """
        the uid() of the graph that the cache belongs to
        """

    def stats(self) -> ShortestPathCacheStats:
        """
        the current ShortestPathCacheStats
        """

    def thaw(self) -> None:
        """
        Waits for active calls and returns the cache to building mode.
        """

class ForwardingConvergenceError(RuntimeError):
    """
    Lossy forwarding found no steady state, because edges that drop traffic depend on each other
    in a cycle. edges lists the EdgeIds of that cycle, ascending. Nothing was published.
    reason is 'period-2' for an alternating cycle. Otherwise it is 'round-limit': the rounds repeat
    a longer series of states or ran out.
    """

    edges: tuple[int, ...]
    reason: typing.Literal["period-2", "round-limit"]

@typing.final
class FlowPolicy:
    """
    One demand on a ledger. Policies on the same ledger share its capacity.

    place adds traffic, replace computes routes again for a whole new offer, and forward sends a
    new offer over the installed routes. evaluate shows what replace would do and changes
    nothing. remove takes the traffic off the ledger. A call that raises an exception leaves the
    ledger and the policy as they were; the package docstring names two limits of this
    guarantee.

    The offers of place add up within an epoch, which begins when the policy is created and at
    every replace, forward and remove. If a policy is deleted without remove(), its records stay
    on the ledger until FlowLedger.reset().

    Calls on one ledger take effect one at a time and release the global interpreter lock while
    they compute.
    """

    def __init__(
        self,
        ledger: FlowLedger,
        sources: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        destinations: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        config: FlowPolicyConfig,
        eligibility: Eligibility | None = None,
        cache: ShortestPathCache | None = None,
    ) -> None:
        """
        sources and destinations are node IDs or sequences of them and must not overlap. eligibility
        excludes nodes and edges, and cache is a ShortestPathCache that only ShortestPaths accepts.
        The policy keeps the ledger, the eligibility and the cache alive.

        The sources that take part are determined here: the allowed ones that have a route to an
        allowed destination, whatever the capacity of its links. For Pinned they come from the
        program.

        The configuration is checked as well. Raises ValueError for endpoints, settings or objects
        of another graph that do not fit, and TypeError for wrong types.
        """

    def delivered(self) -> int:
        """
        the units that the demand delivers now
        """

    def evaluate(
        self,
        offer: typing.SupportsIndex | float | numpy.floating,
        *,
        design_demand: typing.SupportsIndex | float | numpy.floating | None = None,
        outputs: OutputOptions | None = None,
    ) -> PlacementResult:
        """
        Computes what replace(offer, design_demand=...) would return, without changing the ledger or
        the policy. The change flags are those that replace would set. Request the computed program
        with OutputOptions(program=True).
        """

    def forward(
        self,
        offer: typing.SupportsIndex | float | numpy.floating,
        *,
        black_holes: Eligibility | None = None,
        outputs: OutputOptions | None = None,
    ) -> PlacementResult:
        """
        Sends a whole new offer over the installed program and replaces the traffic of the demand.
        No routes are computed and no tunnels are set up. T1 keeps its holds, and T1 and T2 keep
        their plan. The call begins a new epoch.

        black_holes is an Eligibility whose excluded nodes and edges lose the traffic that reaches
        them during this call, as after a failure that nothing has reacted to. Raises ValueError if
        no program is installed, if a LOSSY offer is infinite, or for Pinned, which uses replace.
        """

    def place(
        self,
        offer: typing.SupportsIndex | float | numpy.floating,
        outputs: OutputOptions | None = None,
    ) -> PlacementResult:
        """
        Adds an offer, an integer in [0, 2^62) or float('inf'), to the traffic of the demand and
        never reduces its delivery. T1 and T2 do not support it; use replace. An offer of 0 changes
        nothing and reports the current state. The first positive offer of an epoch prepares the
        routes.

        Under LOSSLESS the call admits as much of the offer as fits on top of what is already
        delivered. Units refused earlier are not offered again. A controller solves again for the
        sum and can reroute its own traffic. Under LOSSY only the new units are sent, over the
        capacity that is left. An infinite LOSSY offer is allowed only for ShortestPaths; there,
        each source fills its first links. After an infinite offer, any finite one, even 0, is
        refused until the next epoch.

        outputs requests optional fields of the PlacementResult. Raises ValueError for an offer that
        is not allowed and for a network beyond the size limits of the flow solver, and
        ForwardingConvergenceError if lossy forwarding finds no steady state.
        """

    def record(
        self, flow_id: tuple[typing.SupportsIndex, typing.SupportsIndex]
    ) -> FlowRecord:
        """
        The record of this policy with this FlowId. Raises ValueError if it belongs to another
        ledger or policy or no longer exists.
        """

    def records(self) -> list[FlowRecord]:
        """
        the records of this policy as snapshots in FlowId order
        """

    def remove(self) -> None:
        """
        Takes all the traffic and holds of the policy off the ledger, clears its program and begins
        a new epoch.
        """

    def replace(
        self,
        offer: typing.SupportsIndex | float | numpy.floating,
        *,
        design_demand: typing.SupportsIndex | float | numpy.floating | None = None,
        outputs: OutputOptions | None = None,
    ) -> PlacementResult:
        """
        Computes routes again and replaces the traffic of the demand with a whole new offer, on the
        capacity that is free without the policy's own traffic. T1 sets up its tunnels again and T2
        lays them out again. Pinned forwards its program. Delivery can go down; delivery_delta
        reports the change. The call begins a new epoch.

        design_demand is the demand for which T1 and T2 size their tunnels, by default the offer. T1
        needs a finite one, and with float('inf') T2 makes its tunnels as large as possible. Other
        models refuse it. Raises ValueError as place does.
        """

    @property
    def config(self) -> FlowPolicyConfig:
        """
        the configuration, with the defaults of source_allocation and weight_basis filled in
        """

    @property
    def program(self) -> ForwardingProgram | None:
        """
        the installed ForwardingProgram, or None if no routes have been prepared yet or after
        remove()
        """

class BatchMode:
    """
    How apply_actions runs its list. ORDERED runs the actions one after another, each on the
    state that the earlier ones left, so the first actions are served first. SIMULTANEOUS
    forwards all of them at the same time, and demands that meet on a full edge share it.

    Members:

      ORDERED

      SIMULTANEOUS
    """

    ORDERED: typing.ClassVar[BatchMode]
    SIMULTANEOUS: typing.ClassVar[BatchMode]
    __members__: typing.ClassVar[dict[str, BatchMode]]

    @typing.overload
    def __eq__(self, other: BatchMode, /) -> bool: ...
    @typing.overload
    def __eq__(self, other: typing.Any, /) -> bool: ...
    def __getstate__(self) -> int: ...
    def __hash__(self) -> int: ...
    def __index__(self) -> int: ...
    def __init__(self, value: typing.SupportsInt | typing.SupportsIndex) -> None: ...
    def __int__(self) -> int: ...
    @typing.overload
    def __ne__(self, other: BatchMode, /) -> bool: ...
    @typing.overload
    def __ne__(self, other: typing.Any, /) -> bool: ...
    def __repr__(self) -> str: ...
    def __setstate__(
        self, state: typing.SupportsInt | typing.SupportsIndex, /
    ) -> None: ...
    def __str__(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def value(self) -> int: ...

class Place:
    """
    FlowPolicy.place(offer) as an action for apply_actions, in ORDERED mode only. The value is
    immutable and keeps the policy alive. The offer is checked by apply_actions.
    """

    def __init__(
        self, policy: FlowPolicy, offer: typing.SupportsIndex | float | numpy.floating
    ) -> None: ...
    @property
    def offer(self) -> int | float:
        """
        the offer as given
        """

    @property
    def policy(self) -> FlowPolicy:
        """
        the FlowPolicy
        """

class Replace:
    """
    FlowPolicy.replace(offer, design_demand=...) as an action for apply_actions. SIMULTANEOUS
    mode accepts it for Pinned and for ShortestPaths with EQUAL or WEIGHTED allocation. The
    value is immutable and keeps the policy alive. The offer and the design are checked by
    apply_actions.
    """

    def __init__(
        self,
        policy: FlowPolicy,
        offer: typing.SupportsIndex | float | numpy.floating,
        *,
        design_demand: typing.SupportsIndex | float | numpy.floating | None = None,
    ) -> None: ...
    @property
    def design_demand(self) -> int | float | None:
        """
        the design demand as given, or None
        """

    @property
    def offer(self) -> int | float:
        """
        the offer as given
        """

    @property
    def policy(self) -> FlowPolicy:
        """
        the FlowPolicy
        """

class Forward:
    """
    FlowPolicy.forward(offer, black_holes=...) as an action for apply_actions. The value is
    immutable and keeps the policy and the black holes alive. The offer is checked by
    apply_actions.
    """

    def __init__(
        self,
        policy: FlowPolicy,
        offer: typing.SupportsIndex | float | numpy.floating,
        *,
        black_holes: Eligibility | None = None,
    ) -> None: ...
    @property
    def black_holes(self) -> Eligibility | None:
        """
        the Eligibility whose excluded nodes and edges lose the traffic that reaches them, or None
        """

    @property
    def offer(self) -> int | float:
        """
        the offer as given
        """

    @property
    def policy(self) -> FlowPolicy:
        """
        the FlowPolicy
        """

class EvaluationOptions:
    """
    The options of evaluate_demand, evaluate_pairs and evaluate_edge_failures.

    offer is a finite number of units. Without it, LOSSLESS asks for as much as the routing can
    deliver, and LOSSY ShortestPaths lets each source fill its first links. T1, T2 and Pinned
    need an offer under LOSSY, except that T2 uses a finite design_demand in its place.

    design_demand is the demand for which T1 and T2 size their tunnels. T1 always needs a finite
    one. For T2 it is by default the offer, or unlimited without one. Other models refuse it.

    Both values are kept as given and checked by the evaluator.
    """

    def __init__(
        self,
        config: FlowPolicyConfig,
        *,
        eligibility: Eligibility | None = None,
        cache: ShortestPathCache | None = None,
        outputs: OutputOptions | None = None,
        design_demand: typing.SupportsIndex | float | numpy.floating | None = None,
        offer: typing.SupportsIndex | float | numpy.floating | None = None,
    ) -> None: ...
    @property
    def cache(self) -> ShortestPathCache | None:
        """
        the ShortestPathCache to use, or None; only ShortestPaths accepts one
        """

    @property
    def config(self) -> FlowPolicyConfig:
        """
        the FlowPolicyConfig that is evaluated
        """

    @property
    def design_demand(self) -> int | float | None:
        """
        the design demand as given, or None
        """

    @property
    def eligibility(self) -> Eligibility | None:
        """
        the Eligibility, or None if everything is allowed
        """

    @property
    def offer(self) -> int | float | None:
        """
        the offer as given, or None
        """

    @property
    def outputs(self) -> OutputOptions:
        """
        the optional outputs of each result; in a failure study, of the baseline
        """

class SensitivityEntry:
    """
    The effect of removing one edge. delivery_reduction is the delivery of the baseline minus
    the delivery without the edge. It is negative if the network delivers more without it.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def delivery_reduction(self) -> int: ...
    @property
    def edge(self) -> int: ...

class SensitivityResult:
    """
    The result of evaluate_edge_failures: the baseline as a PlacementResult, and the entries in
    ascending EdgeId. An edge without an entry has reduction 0.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    @property
    def baseline(self) -> PlacementResult: ...
    @property
    def entries(self) -> list[SensitivityEntry]: ...

class KspOptions:
    """
    The options of ksp.

    k is the number of paths. cost_ceiling is an AbsoluteCost, a CostStretch or None. With
    parallel_edges=True, paths over different parallel edges are different paths; with False,
    one edge per pair of nodes is used. tie_break orders paths of equal cost.

    residual gives the free capacity per EdgeId, from 0 to the capacity. A zero excludes the
    edge. HIGHER_AVAILABLE_CAPACITY and HIGHER_HEADROOM use the free capacity to break ties.
    HIGHER_CAPACITY uses the full capacity. Without residual, every edge is eligible regardless
    of capacity, and its available capacity equals its capacity. ksp checks the values.
    """

    def __init__(
        self,
        k: typing.SupportsIndex,
        *,
        tie_break: RouteTieBreak = ...,
        parallel_edges: bool = True,
        cost_ceiling: AbsoluteCost | CostStretch | None = None,
        residual: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        eligibility: Eligibility | None = None,
    ) -> None: ...
    @property
    def cost_ceiling(self) -> AbsoluteCost | CostStretch | None:
        """
        the AbsoluteCost or CostStretch that limits the cost of a path, or None
        """

    @property
    def eligibility(self) -> Eligibility | None:
        """
        the Eligibility, or None if everything is allowed
        """

    @property
    def k(self) -> typing.SupportsIndex:
        """
        the number of paths, as given
        """

    @property
    def parallel_edges(self) -> bool:
        """
        True: paths over different parallel edges are different paths; False: one edge per pair of
        nodes is used, chosen by cost and tie_break
        """

    @property
    def residual(
        self,
    ) -> (
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None
    ):
        """
        the free capacity per EdgeId as given, or None
        """

    @property
    def tie_break(self) -> RouteTieBreak:
        """
        the order of paths of equal cost
        """

class SpfOptions:
    """
    The options of spf.

    targets is a node ID or a sequence of them. With targets, the search stops at the nearest
    ones; without, it covers every node. multipath=True keeps every route of equal cost, and
    False, which needs targets, keeps one path. With parallel_edges=False one edge per pair of
    nodes is used. tie_break chooses among routes of equal cost, and a HIGHER_* rule needs
    multipath or parallel_edges to be False.

    residual gives the free capacity per EdgeId, from 0 to the capacity. A zero excludes the
    edge. HIGHER_AVAILABLE_CAPACITY and HIGHER_HEADROOM use the free capacity to break ties.
    HIGHER_CAPACITY uses the full capacity. Without residual, every edge is eligible regardless
    of capacity, and its available capacity equals its capacity. spf checks the values.
    """

    def __init__(
        self,
        direction: Direction,
        *,
        targets: typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        tie_break: RouteTieBreak = ...,
        multipath: bool = True,
        parallel_edges: bool = True,
        residual: collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None = None,
        eligibility: Eligibility | None = None,
    ) -> None: ...
    @property
    def direction(self) -> Direction:
        """
        FORWARD or REVERSE
        """

    @property
    def eligibility(self) -> Eligibility | None:
        """
        the Eligibility, or None if everything is allowed
        """

    @property
    def multipath(self) -> bool:
        """
        True: keep every route of equal cost; False: keep one path
        """

    @property
    def parallel_edges(self) -> bool:
        """
        True: keep all parallel edges; False: keep one per pair of nodes, chosen by cost and
        tie_break
        """

    @property
    def residual(
        self,
    ) -> (
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None
    ):
        """
        the free capacity per EdgeId as given, or None
        """

    @property
    def targets(
        self,
    ) -> (
        typing.SupportsIndex
        | collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
        | None
    ):
        """
        the targets as given, or None for a search of every node
        """

    @property
    def tie_break(self) -> RouteTieBreak:
        """
        the rule for choosing among routes of equal cost
        """

class SpfResult:
    """
    The result of spf: the distances without targets, the distance of the nearest target with
    them, and in both cases the shortest routes as a PredecessorDAG.
    """

    def __init__(self, _no_public_constructor: typing.Never, /) -> None: ...
    def __repr__(self) -> str: ...
    @property
    def costs(self) -> numpy.typing.NDArray[numpy.int64] | None:
        """
        without targets: read-only int64[N], the distance of each node from the roots, or to the
        roots for REVERSE, with UNREACHABLE for nodes that were not reached; None with targets
        """

    @property
    def dag(self) -> PredecessorDAG:
        """
        the shortest routes, with edges in their own direction: to every node without targets, to
        the nearest targets with them, and the single path for multipath=False
        """

    @property
    def target_cost(self) -> int | None:
        """
        with targets: the distance of the nearest ones, or None if none was reached; None without
        targets
        """

def apply_actions(
    ledger: FlowLedger,
    actions: collections.abc.Sequence[Place | Replace | Forward],
    *,
    mode: BatchMode = ...,
    outputs: OutputOptions | None = None,
) -> list[PlacementResult]:
    """
    Runs Place, Replace and Forward actions of several policies of one ledger as one operation
    and returns a PlacementResult for each, in the order of the list. If the call raises an
    exception, the ledger and all the policies are as before. Refused offers, losses and tunnels
    that stay down are ordinary results.

    ORDERED runs the actions one after another, each on the state that the earlier ones left.
    The first actions are served first, and a hold of a later policy does not protect its
    traffic.

    SIMULTANEOUS releases the old traffic of all the policies in the list and forwards the new
    offers at the same time. Demands that meet on a full edge divide it by highest averages over
    what they bring; ties go to the policy that was created first. The order of the list affects
    only the order of the results. The mode accepts Replace for Pinned and for ShortestPaths
    with EQUAL or WEIGHTED allocation, and Forward for every model except Pinned if a program is
    installed. All policies must be LOSSY and all offers finite.

    outputs applies to every result. With ORDERED, residual and saturated_boundary_edges
    describe the state after each action, and with SIMULTANEOUS the state after the whole list.

    Each policy can appear once and must belong to the ledger. The whole list is checked before
    anything is computed. Raises TypeError for wrong types and ValueError for everything else
    that is refused.
    """

@typing.overload
def as_float(
    x: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    resolution: int | float | numpy.integer | numpy.floating,
) -> numpy.typing.NDArray[numpy.float64]:
    """
    Converts units to physical values: the product of x and the resolution, rounded to the
    nearest float. x is an integer of either sign and any size, which gives a float, or a vector
    of them, which gives a float64 array.

    The result is exact for every count from -2^53 to 2^53, and for every value that to_units
    returned. Raises TypeError for a bool or another type that is not an integer, and ValueError
    if the product exceeds the largest finite float.
    """

@typing.overload
def as_float(
    x: int | numpy.integer, resolution: int | float | numpy.integer | numpy.floating
) -> float: ...
@typing.overload
def as_float(
    x: typing.SupportsIndex, resolution: int | float | numpy.integer | numpy.floating
) -> float | numpy.typing.NDArray[numpy.float64]: ...
def evaluate_demand(
    graph: Graph,
    sources: typing.SupportsIndex
    | collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    destinations: typing.SupportsIndex
    | collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    options: EvaluationOptions,
) -> PlacementResult:
    """
    Places one demand on an otherwise empty network and returns its PlacementResult.
    EvaluationOptions describes the offer.

    For the maximum flow between two sets of nodes, use
    CentralizedTE(source_allocation=OPTIMIZED) without an offer. With EQUAL or WEIGHTED sources
    the same controller finds the largest total of which every source can send its share.

    Raises ValueError for options that do not go together and ShortestPathCacheMiss if a frozen
    cache has no entry for the search.
    """

def evaluate_edge_failures(
    graph: Graph,
    sources: typing.SupportsIndex
    | collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    destinations: typing.SupportsIndex
    | collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    options: EvaluationOptions,
    workers: typing.SupportsIndex | None = None,
) -> SensitivityResult:
    """
    Evaluates one demand on an otherwise empty network, and again without each edge that could
    matter. delivery_reduction is the baseline's delivery minus the delivery without the edge,
    at the same offer and design. It is not the load of the edge, because traffic can move, and
    it can be negative.

    For CentralizedTE with OPTIMIZED sources, without a support and a tunnel count, only edges
    that carry flow in the baseline have an entry; removing any other changes nothing. For all
    other configurations every allowed edge has one, including edges of capacity 0. Pinned
    replays its program without the edge, and all other models compute routes again.

    workers is the number of threads. If it is None, the default is 1 with a supplied cache and
    otherwise the environment variable NGRAPH_CORE_SENSITIVITY_THREADS, or 1. A frozen cache
    raises ShortestPathCacheMiss when routes have to be computed without an edge. If any
    evaluation fails, the call raises the error of the lowest EdgeId that failed and returns no
    partial result.
    """

def evaluate_pairs(
    graph: Graph,
    pairs: collections.abc.Sequence[
        collections.abc.Sequence[
            typing.SupportsIndex
            | collections.abc.Sequence[typing.SupportsIndex]
            | numpy.typing.NDArray[numpy.integer]
        ]
        | numpy.typing.NDArray[numpy.integer]
    ]
    | numpy.typing.NDArray[numpy.integer],
    options: EvaluationOptions,
    per_pair_eligibility: collections.abc.Sequence[Eligibility | None] | None = None,
    workers: typing.SupportsIndex | None = None,
) -> list[PlacementResult]:
    """
    Evaluates each (sources, destinations) pair on its own otherwise empty network and returns
    the results in the order of the pairs. Pinned is refused, because a program has fixed
    endpoints.

    per_pair_eligibility has one Eligibility or None per pair and is combined with
    options.eligibility. The combination can be a new value, which a frozen cache does not
    contain. With a frozen cache, combine the masks before you fill it and pass them here alone.

    workers is the number of threads. If it is None, the default is 1 with a supplied cache and
    otherwise the environment variable NGRAPH_CORE_BATCH_THREADS, an integer from 1 to 4096, or
    1. A building cache allows only one worker. If any pair fails, the call raises the error of
    the first one that failed and returns no partial result.
    """

def ksp(
    graph: Graph,
    source: typing.SupportsIndex,
    destination: typing.SupportsIndex,
    options: KspOptions,
) -> list[tuple[int, Path]]:
    """
    The k shortest paths from source to destination that visit no node twice, as [(cost, Path)].
    Each hop is a single edge.

    The paths are ordered by cost, then under a HIGHER_* tie_break by the larger bottleneck,
    then by fewer hops, then by the smaller sequence of EdgeIds. The list is shorter than k if
    there are fewer paths within the cost ceiling, and empty if there are none or an endpoint is
    excluded. Raises TypeError for a wrong type and ValueError for any other invalid argument.
    """

def lay_lsp_parts(
    parts: collections.abc.Sequence[
        tuple[
            Graph,
            collections.abc.Sequence[
                tuple[
                    collections.abc.Sequence[LspSet],
                    collections.abc.Sequence[typing.SupportsIndex]
                    | numpy.typing.NDArray[numpy.integer],
                    collections.abc.Sequence[typing.SupportsIndex]
                    | numpy.typing.NDArray[numpy.integer],
                ]
            ],
        ]
    ],
) -> list[list[list[list[int]]]]:
    """
    Plans tunnels for independent controllers. Each part supplies a graph and priorities.
    Each priority gives sets, offers and flat (edge, units) pairs for the cumulative load
    outside the meshes from higher priorities. Returns working paths by part and by set
    in concatenated priority order.
    """

def place_cases(
    graph: Graph,
    priorities: collections.abc.Sequence[
        tuple[
            collections.abc.Sequence[LspSet] | typing.Literal["controlled"] | None,
            collections.abc.Sequence[typing.SupportsIndex]
            | numpy.typing.NDArray[numpy.integer],
        ]
    ],
    cases: tuple[
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
    ],
    *,
    order: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    loads: tuple[
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer | numpy.bool_],
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer],
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer | numpy.bool_],
    ]
    | None = None,
    paths: bool = False,
    costs: bool = False,
    workers: typing.SupportsIndex = 1,
) -> CaseColumns:
    """
    Places priorities under many failures. Each demand has one source and one destination.
    Give (sets, flat set/scope/units triples) for controller LSPs or (None, flat groups of
    source/destination/scope/units) for ECMP. Both send the full offers. For lossless
    centralized TE, use 'controlled' in place of None at every priority.

    cases holds controls, flat (case, index) pairs for failed nodes, failed edges, last-resort
    edges and excused nodes, then flat (case, edge, remaining capacity) triples. order ranks
    edges to break ties for the highest utilization. See docs/semantics.md for the CaseColumns
    result and how to select loads, paths and costs.
    """

def place_lsp_sets(
    graph: Graph,
    lsp_sets: collections.abc.Mapping[typing.SupportsIndex, LspSet],
    designs: collections.abc.Mapping[
        typing.SupportsIndex, typing.SupportsIndex | float | numpy.floating
    ],
    *,
    service: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer]
    | None = None,
    plannable: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer]
    | None = None,
    choices: collections.abc.Sequence[
        tuple[
            typing.SupportsIndex,
            collections.abc.Sequence[typing.SupportsIndex]
            | numpy.typing.NDArray[numpy.integer],
        ]
    ] = (),
) -> LspSetPlacement:
    """
    Lays the tunnels of one priority's controllers as place_priority does, without claims.

    lsp_sets maps ranks to LspSet values with CentralizedTE routing, and designs maps the same
    ranks to the demand for which each set is laid, in units, or float('inf') for as much as
    fits. plannable is the bandwidth on which the tunnels are laid, by default service, which
    is by default the capacities of the graph. service is only used for the
    max_lossless_offer of the plans.

    choices holds demands beside the designs that can use several sets, as pairs (offer, ranks).
    Each of these sets has one head, and no design may then be infinite. The result says in
    divisions what goes over each set.
    """

def place_priority(
    graph: Graph,
    claims: collections.abc.Mapping[typing.SupportsIndex, Claim],
    *,
    lsp_sets: collections.abc.Mapping[typing.SupportsIndex, LspSet] | None = None,
    service: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer]
    | None = None,
    reservable: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer]
    | None = None,
    plannable: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer]
    | None = None,
    outputs: OutputOptions | None = None,
) -> PriorityPlacement:
    """
    Places the claims of one priority fairly, one unit at a time. The next unit goes to the
    claim with the smallest (2 * received + 1) / (2 * offer), so the claims fill in proportion
    to their offers until something limits them. Ties go to the lower rank.

    claims and lsp_sets map ranks, which are nonnegative integers, to Claim and LspSet values.
    service and reservable are the free capacity and the reservable bandwidth per EdgeId, by
    default the capacities of the graph. plannable is the bandwidth on which the tunnels of a
    controller are laid, by default the service. The result contains what remains of all three;
    pass them to the call for the next priority.

    If the room for the tunnels of a controller had to be shared, each claim on them first gets up
    to its share, and with several sets up to its share of each. The turns then go on for what is
    left.

    With OutputOptions(program=True) the result also keeps the forwarding, so that
    replay_forwarding can use it to study a failure.
    """

def replay_forwarding(
    graph: Graph,
    replays: collections.abc.Sequence[ForwardingReplay] | PriorityPlacement,
    *,
    down: Eligibility | None = None,
    local_repair: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer] = (),
    switchover: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer] = (),
    capacities: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer]
    | None = None,
) -> tuple[ForwardingDelivery, ...]:
    """
    Sends fixed amounts of traffic over installed programs after a failure, without computing
    routes, admitting traffic again or changing a ledger. replays is a sequence of
    ForwardingReplay values or a PriorityPlacement that was captured with
    OutputOptions(program=True). Returns one ForwardingDelivery per replay, or per claim in rank
    order.

    down is an Eligibility that excludes the failed nodes and edges. Only the devices you name
    react. A router in local_repair stops using its failed next hops as long as another one is
    left, and a head in switchover withdraws its tunnels that cross a failed element. Everything
    else forwards as before and loses the traffic that reaches the failure.

    capacities gives the available units per EdgeId, at most the capacity of the edge, which is
    the default. An edge that is only set to 0 there drops traffic, but no device reacts to it.
    Replays that meet on a full edge share it by highest averages, with ties in the order of the
    replays.
    """

def replay_installed(
    capacities: collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    programs: collections.abc.Sequence[
        collections.abc.Sequence[
            collections.abc.Sequence[typing.SupportsIndex]
            | numpy.typing.NDArray[numpy.integer]
        ]
    ],
    demands: collections.abc.Sequence[
        collections.abc.Sequence[typing.SupportsIndex]
        | numpy.typing.NDArray[numpy.integer]
    ],
) -> tuple[
    tuple[int, ...],
    tuple[tuple[int, tuple[tuple[int, int, int, int, int, int], ...]], ...],
]:
    """
    Replay caller-installed, acyclic, equal-split forwarding tables with integer capacities.
    Tables have columns (nodes, offsets, edges, successors, reasons). Demands are
    (program, source position, priority, units). See Installed forwarding replay
    in the Core semantics for table conventions and result columns.
    """

def resolve_to_paths(
    graph: Graph,
    dag: PredecessorDAG,
    source: typing.SupportsIndex,
    destination: typing.SupportsIndex,
    split_parallel_edges: bool = False,
    max_paths: typing.SupportsIndex | None = None,
) -> list[Path]:
    """
    Lists the paths from source to destination in a DAG, ordered by cost, number of hops and
    sequence of EdgeIds.

    By default, parallel edges stay together in one hop, which counts with its cheapest cost and
    its lowest EdgeId. With split_parallel_edges=True every combination of parallel edges is a
    separate path. max_paths keeps the first paths of the order. The list is empty if the DAG
    has no such path. Raises ValueError for a DAG of another graph, endpoints that are out of
    range or equal, and max_paths below 1.
    """

def spf(
    graph: Graph,
    roots: typing.SupportsIndex
    | collections.abc.Sequence[typing.SupportsIndex]
    | numpy.typing.NDArray[numpy.integer],
    options: SpfOptions,
) -> SpfResult:
    """
    Finds the shortest paths from a set of roots, or to them with Direction.REVERSE. roots is a
    node ID or a sequence of them, all at distance 0.

    Without targets the result has the distance of every node and all the shortest routes. With
    targets the search stops at the nearest ones, and the result has their distance and the
    routes to them. With multipath=False it has a single path: the first by cost, then under a
    HIGHER_* tie_break by the larger bottleneck, then by fewer hops, then by the smaller
    sequence of EdgeIds.

    Excluded roots and targets are skipped, and if all the roots are excluded the result is
    empty. Raises TypeError for a wrong type and ValueError for any other invalid argument.
    """

@typing.overload
def to_units(
    x: int | float | numpy.floating | numpy.integer,
    resolution: int | float | numpy.integer | numpy.floating,
) -> int:
    """
    Converts physical values to whole units of the resolution, rounding down. A scalar gives an
    int, and a sequence or a 1-dimensional array gives an int64 array. Convert a demand once and
    split the units, because converting its parts separately rounds each of them down.

    Each input is read as a 64-bit float, so integers above 2^53 can change before they are
    divided. Raises ValueError for NaN, infinity, negative values, positive values smaller than
    one unit and results of 2^62 units or more, and TypeError for a bool, a masked entry or any
    type other than int, float and NumPy numbers. An error in a single entry of a vector names
    its index.

    resolution is a power of two in [2^-32, 2^32].
    """

@typing.overload
def to_units(
    x: collections.abc.Sequence[int | float | numpy.floating | numpy.integer],
    resolution: int | float | numpy.integer | numpy.floating,
) -> numpy.typing.NDArray[numpy.int64]: ...
@typing.overload
def to_units(
    x: numpy.typing.NDArray[numpy.floating | numpy.integer],
    resolution: int | float | numpy.integer | numpy.floating,
) -> int | numpy.typing.NDArray[numpy.int64]: ...

UNREACHABLE: int = 9223372036854775807

def import_files() -> tuple[pathlib.Path, ...]:
    """The absolute paths of the package and of the native extension that Python loaded, in this order."""
    ...
