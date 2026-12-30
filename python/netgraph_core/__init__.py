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
paths of the package and native extension that Python loaded.
"""

from importlib.metadata import version as _version
from pathlib import Path as _Path

import _netgraph_core as _native
from _netgraph_core import (
    UNREACHABLE,
    AbsoluteCost,
    Admission,
    BatchMode,
    CaseColumns,
    CentralizedTE,
    Claim,
    ContendedThroughTailError,
    CostStretch,
    Direction,
    DistributedTE,
    Eligibility,
    EvaluationOptions,
    FlowLedger,
    FlowPolicy,
    FlowPolicyConfig,
    FlowRecord,
    Forward,
    ForwardingConvergenceError,
    ForwardingDelivery,
    ForwardingProgram,
    ForwardingReplay,
    Graph,
    HeadPlan,
    KspOptions,
    LspSet,
    LspSetPlacement,
    OutputOptions,
    Path,
    Pinned,
    Place,
    PlacedLspSet,
    PlacementResult,
    PredecessorDAG,
    PriorityPlacement,
    Replace,
    RouteAllocation,
    RouteDefinition,
    RouteTieBreak,
    SensitivityEntry,
    SensitivityResult,
    ShortestPathCache,
    ShortestPathCacheMiss,
    ShortestPathCacheStats,
    ShortestPaths,
    SourceAllocation,
    SourceFlow,
    SpfOptions,
    SpfResult,
    Termination,
    Tunnel,
    TunnelCount,
    TunnelFlow,
    TunnelPlan,
    TunnelStatus,
    WeightBasis,
    apply_actions,
    as_float,
    evaluate_demand,
    evaluate_edge_failures,
    evaluate_pairs,
    ksp,
    lay_lsp_parts,
    place_cases,
    place_lsp_sets,
    place_priority,
    replay_forwarding,
    replay_installed,
    resolve_to_paths,
    spf,
    to_units,
)

__version__ = _version("netgraph-core")

_import_files = (_Path(__file__).absolute(), _Path(_native.__file__).absolute())


def import_files() -> tuple[_Path, ...]:
    """The absolute paths of the package and of the native extension that Python loaded, in this order."""
    return _import_files


__all__ = [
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
