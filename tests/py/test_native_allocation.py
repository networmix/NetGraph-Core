"""Native allocation failures in the staged result constructions and in FlowLedger.reset: the
k-th C++ allocation of spf, ksp, resolve_to_paths, ForwardingProgram.from_routes and from_dag, of the calls
whose result objects are made before anything is published (place, evaluate, replace, forward,
apply_actions in both modes, evaluate_demand, evaluate_pairs, evaluate_edge_failures) and of reset
fails,
for every k in turn (the private hook _fail_native_allocation). Every unabsorbed failure
raises MemoryError, never aborts, leaves nothing it allocated behind and the observable state as
it was. Standard-library optional buffers may absorb a failure; every successful call, including
such a fallback, must return the same value and leave the same state as a call without failure.

Each sweep runs in a child interpreter, so a crash (a double free) fails its test instead of
the whole session: python -B test_native_allocation.py SCENARIO EXTENSION loads the parent's
extension file and prints one JSON row per attempt."""

from __future__ import annotations

import gc
import importlib.util
import itertools
import json
import os
import subprocess
import sys

if (
    __name__ == "__main__"
):  # the child: the parent's extension, whatever the import path finds
    _spec = importlib.util.spec_from_file_location("_netgraph_core", sys.argv[2])
    sys.modules["_netgraph_core"] = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(sys.modules["_netgraph_core"])

import _netgraph_core as ext
import numpy as np
from helpers import (
    ALL_OUT,
    GLOBAL,
    SHORTEST_PATHS,
    build,
    full_ledger_state,
    plain,
    result_outputs,
    stats_of,
)

import netgraph_core as ngc

EDGES = [  # (u, v, capacity units, cost): unequal costs, parallel members, several routes
    (0, 1, 5, 1),
    (1, 3, 5, 1),
    (0, 2, 3, 2),
    (2, 3, 3, 2),
    (1, 2, 2, 1),
    (0, 1, 2, 1),
    (3, 4, 9, 1),
    (2, 4, 2, 4),
]


def graph():
    return build(5, EDGES)


POOLED_LOSSY = ngc.FlowPolicyConfig(
    routing=ngc.ShortestPaths(), admission=ngc.Admission.LOSSY
)
GLOBAL_EQUAL = ngc.FlowPolicyConfig(
    routing=ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.EQUAL)
)


def caps(g):
    return [int(c) for c in g.edge_capacity_units()]


def epoch_state(policy):
    """The policy's epoch (the requested total, the +inf flag, its flows), with each FlowId's
    local id only (the ledger uid differs between the scenario's fresh ledgers)."""
    state = policy._state()
    for flows in state["cohorts"].values():
        for flow in flows:
            flow["flow_id"] = flow["flow_id"][1]
    return state


# A scenario makes fresh state and returns (fn, args, snapshot): snapshot() is the observable
# state a failed call must leave as it was.
def stateless(call):
    def make():
        g = graph()
        fn, args = call(g)
        return fn, args, lambda: [caps(g), g.edge_costs().tolist()]

    return make


def placement(cfg, traced, sources=0):
    def make():
        g = graph()
        ledger = ngc.FlowLedger(g)
        policy = ngc.FlowPolicy(ledger, sources, 4, cfg)
        policy.place(
            2
        )  # an earlier call's flows in the same epoch: a failed call keeps them

        def snap():
            records = [(r.flow_id[1], r.delivered) for r in policy.records()]
            return [
                full_ledger_state(ledger),
                policy.delivered(),
                records,
                epoch_state(policy),
            ]

        return (policy._place_traced if traced else policy.place), (6, ALL_OUT), snap

    return make


def exported(g, cfg=None, sources=0):
    """A model's program on g (a CentralizedTE optimized one by default), for Pinned."""
    return (
        ngc.FlowPolicy(ngc.FlowLedger(g), sources, 4, cfg or GLOBAL)
        .place(6, outputs=ngc.OutputOptions(program=True))
        .program
    )


def operation(
    cfg_of,
    method,
    sources=0,
    prepare="place",
    make_graph=graph,
    destination=4,
    offer=6,
    **kw,
):
    """A call of `method` (offer, ALL_OUT, keywords kw of the graph) on a policy whose
    configuration is cfg_of(g), after `prepare(2)` when supplied; the snapshot adds the
    installed program."""

    def make():
        g = make_graph()
        ledger = ngc.FlowLedger(g)
        policy = ngc.FlowPolicy(ledger, sources, destination, cfg_of(g))
        if callable(prepare):
            prepare(policy)
        elif prepare is not None:
            getattr(policy, prepare)(2)
        extra = {name: value(g) for name, value in kw.items()}
        outputs = result_outputs(ALL_OUT, program=True, by_source=True)

        def call(offer):
            return getattr(policy, method)(
                offer,
                outputs=outputs,
                **extra,
            )

        def snap():
            records = [(r.flow_id[1], r.delivered) for r in policy.records()]
            return [
                full_ledger_state(ledger),
                policy.delivered(),
                records,
                epoch_state(policy),
                plain(policy.program),
            ]

        return call, (offer,), snap

    return make


def listed(mode):
    """One apply_actions list of `mode` (every output) over three policies that already hold
    records: a pooled LOSSY ShortestPaths demand of sources 0 and 1, a LOSSY Pinned one over an
    exported program with black holes, and a ShortestPaths one (LOSSLESS in an ORDERED list); the
    snapshot adds every policy's epoch and program."""

    def make():
        g = graph()
        ledger = ngc.FlowLedger(g)
        lossy = ngc.Admission.LOSSY
        pinned = pinned_cfg(
            exported, lossy, lambda g: g.eligibility(excluded_edges=[1])
        )
        policies = [
            ngc.FlowPolicy(ledger, [0, 1], 4, POOLED_LOSSY),
            ngc.FlowPolicy(ledger, 0, 4, pinned(g)),
            ngc.FlowPolicy(
                ledger, 0, 4, SHORTEST_PATHS if mode == "ORDERED" else POOLED_LOSSY
            ),
        ]
        for policy in policies:
            policy.replace(2)
        actions = [ngc.Replace(p, x) for p, x in zip(policies, (6, 4, 3), strict=True)]
        batch = getattr(ngc.BatchMode, mode)

        def call():
            return ngc.apply_actions(ledger, actions, mode=batch, outputs=ALL_OUT)

        def snap():
            return [
                full_ledger_state(ledger),
                [epoch_state(p) for p in policies],
                [plain(p.program) for p in policies],
            ]

        return call, (), snap

    return make


def pinned_cfg(program_of, admission=ngc.Admission.LOSSLESS, black_holes=None):
    return lambda g: ngc.FlowPolicyConfig(
        routing=ngc.Pinned(
            program_of(g), black_holes=None if black_holes is None else black_holes(g)
        ),
        admission=admission,
    )


def split_route_args(g):
    """from_routes' arguments for one WEIGHTED split route (a snapshot of half the capacity)
    and one tunnel; the inputs are made before the swept call (a failed allocation inside
    pybind11's registration of a new object escapes the hook: not this call's)."""
    dag = ngc.spf(g, 0, spf_opts()).dag
    tunnel = ngc.resolve_to_paths(g, dag, 0, 4, True)[0]

    def call(*args):
        return ngc.ForwardingProgram.from_routes(
            *args,
            allocation=ngc.RouteAllocation.WEIGHTED,
            weight_basis=ngc.WeightBasis.RESIDUAL_SNAPSHOT,
            residual=residual,
        )

    residual = half(g)
    return call, (
        g,
        0,
        4,
        [ngc.RouteDefinition(0, dag, weight=2), ngc.RouteDefinition(0, tunnel)],
    )


def split_route(g):
    call, args = split_route_args(g)
    return call(*args)


def getter(make_owner, read):
    """A getter that wraps a shared value in a new Python object (no wrapper exists yet):
    make_owner(g) builds the object that holds it, read(owner) reads it."""

    def make():
        g = graph()
        owner = make_owner(g)
        return read, (owner,), lambda: [caps(g)]

    return make


def frozen_cache_capacity():
    g = graph()
    cache = ngc.ShortestPathCache(g)
    ngc.evaluate_demand(g, 0, 4, ngc.EvaluationOptions(SHORTEST_PATHS, cache=cache))
    cache.freeze()
    opts = ngc.EvaluationOptions(SHORTEST_PATHS, cache=cache, outputs=ALL_OUT)
    return ngc.evaluate_demand, (g, 0, 4, opts), lambda: stats_of(cache)


def with_orphan(call):
    """A ledger holding an orphaned record (its policy destroyed without remove()); call(ledger)
    gives (fn, args), and the snapshot is the ledger's state. A successful reset can have a
    negative native live balance: it frees the old baseline and orphan records allocated before
    the hook was armed, while their deletions are counted inside the call."""

    def make():
        g = graph()
        ledger = ngc.FlowLedger(g)
        ngc.FlowPolicy(ledger, 0, 4, SHORTEST_PATHS).place(2)
        gc.collect()  # the policy is gone: its record is an orphan
        fn, args = call(ledger)
        return fn, args, lambda: full_ledger_state(ledger)

    return make


def pooled_dag_args(g):
    """from_dag's arguments: sources 0 and 1 pooled on the reverse shortest-path DAG to node 4,
    WEIGHTED with a snapshot of half the capacity; the DAG is made before the swept call."""
    dag = ngc.spf(g, 4, spf_opts(ngc.Direction.REVERSE)).dag

    def call(*args):
        return ngc.ForwardingProgram.from_dag(
            *args,
            allocation=ngc.RouteAllocation.WEIGHTED,
            weight_basis=ngc.WeightBasis.RESIDUAL_SNAPSHOT,
            residual=residual,
        )

    residual = half(g)
    return call, (g, [0, 1], 4, dag)


def half(g):
    return [c // 2 for c in caps(g)]


def spf_opts(direction=ngc.Direction.FORWARD, multipath=True, **kw):
    return ngc.SpfOptions(direction, multipath=multipath, **kw)


def tunnel_pairs(g, model):
    from helpers import dag_of

    routing = (
        ngc.DistributedTE(ngc.TunnelCount(2))
        if model == "t1"
        else ngc.CentralizedTE(
            source_allocation=ngc.SourceAllocation.EQUAL,
            tunnel_count=ngc.TunnelCount(2),
            support=dag_of(g, range(g.num_edges())) if model == "t2_support" else None,
        )
    )
    common = g.eligibility(excluded_edges=[0])
    extra = g.eligibility(excluded_edges=[g.num_edges() - 1])
    options = ngc.EvaluationOptions(
        ngc.FlowPolicyConfig(routing=routing),
        eligibility=common,
        outputs=ALL_OUT,
        design_demand=8,
        offer=6,
    )
    return ngc.evaluate_pairs, (
        g,
        [([0, 1], 4), (1, 3), (0, 4)],
        options,
        [extra] * 3,
        1,
    )


def marked_model(g):
    marks = g.eligibility(excluded_edges=list(range(g.num_edges())))
    return ngc.FlowPolicyConfig(
        routing=ngc.CentralizedTE(
            source_allocation=ngc.SourceAllocation.OPTIMIZED, last_resort=marks
        )
    )


def marked_fallback_model(g, distributed):
    # The cheap two-hop bypasses for T1, or the cheap last hop for T2.
    positions = {3, 4} if distributed else {1}
    marks = g.eligibility(
        excluded_edges=[
            e for e, pos in enumerate(g.input_positions()) if int(pos) in positions
        ]
    )
    count = ngc.TunnelCount(2)
    routing = (
        ngc.DistributedTE(count, last_resort=marks)
        if distributed
        else ngc.CentralizedTE(
            source_allocation=ngc.SourceAllocation.OPTIMIZED,
            tunnel_count=count,
            last_resort=marks,
        )
    )
    return ngc.FlowPolicyConfig(routing=routing)


def priority_args(g):
    route = ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)
    claims = {0: ngc.Claim(0, 4, 6, route), 2: ngc.Claim(1, 4, 5, route)}
    opts = ngc.OutputOptions(program=True, by_source=True, edge_flows=True)

    def captured(graph, entries):
        return ngc.place_priority(graph, entries, outputs=opts)

    return captured, (g, claims)


def priority_replay_args(g):
    run, args = priority_args(g)
    p = run(*args)
    return ngc.replay_forwarding, (g, p)


def priority_mesh_args(g):
    free = ngc.CentralizedTE(source_allocation=ngc.SourceAllocation.OPTIMIZED)
    reserving = ngc.DistributedTE(ngc.TunnelCount(2))
    counted = ngc.CentralizedTE(
        source_allocation=ngc.SourceAllocation.EQUAL, tunnel_count=ngc.TunnelCount(1)
    )
    claims = {0: ngc.Claim(0, [3, 4], 4, free, lsp_sets={0: [1, 2]})}
    sets = {1: ngc.LspSet(0, 3, reserving), 2: ngc.LspSet(0, 4, counted)}
    opts = ngc.OutputOptions(program=True, by_source=True)

    def captured(graph, entries):
        return ngc.place_priority(graph, entries, lsp_sets=sets, outputs=opts)

    return captured, (g, claims)


SCENARIOS = {
    "place_priority.capture": stateless(priority_args),
    "place_priority.mesh_capture": stateless(priority_mesh_args),
    "replay_forwarding.priority": stateless(priority_replay_args),
    "replace.next_hop_order": operation(
        lambda g: ngc.FlowPolicyConfig(
            routing=ngc.ShortestPaths(allocation=ngc.RouteAllocation.WEIGHTED)
        ),
        "replace",
        # Both routes cost three, but the first hop to the lower node id costs
        # more. Preparation allocates a different split order from EdgeId order.
        make_graph=lambda: build(
            4, [(0, 1, 10, 2), (0, 2, 10, 1), (1, 3, 10, 1), (2, 3, 10, 2)]
        ),
        destination=3,
        prepare=None,
        offer=1,
    ),
    "replace.marked_global": operation(marked_model, "replace"),
    "replace.marked_t1": operation(
        lambda g: marked_fallback_model(g, True),
        "replace",
        # A first admitted unit uses the marked layout and makes real holds. The
        # swept replacement starts on that state and must select the ordinary layout.
        prepare=lambda p: p.replace(1, design_demand=2),
        make_graph=lambda: build(
            4, [(0, 1, 1, 1), (1, 2, 1, 1), (2, 3, 1, 1), (0, 2, 1, 1), (1, 3, 1, 1)]
        ),
        destination=3,
        offer=2,
    ),
    "replace.marked_t2": operation(
        lambda g: marked_fallback_model(g, False),
        "replace",
        prepare=None,
        make_graph=lambda: build(3, [(0, 1, 5, 1), (1, 2, 5, 1), (1, 2, 4, 2)]),
        destination=2,
        offer=5,
    ),
    "evaluate_pairs.t1": stateless(lambda g: tunnel_pairs(g, "t1")),
    "evaluate_pairs.t2": stateless(lambda g: tunnel_pairs(g, "t2")),
    "evaluate_pairs.t2_support": stateless(lambda g: tunnel_pairs(g, "t2_support")),
    "spf.full": stateless(lambda g: (ngc.spf, (g, 0, spf_opts()))),
    "spf.targets_residual": stateless(
        lambda g: (
            ngc.spf,
            (g, [0, 1], spf_opts(ngc.Direction.REVERSE, targets=[4], residual=caps(g))),
        )
    ),
    "spf.single_path": stateless(
        lambda g: (ngc.spf, (g, 0, spf_opts(multipath=False, targets=4)))
    ),
    "ksp": stateless(
        lambda g: (ngc.ksp, (g, 0, 4, ngc.KspOptions(4, residual=caps(g))))
    ),
    "FlowLedger.reset": with_orphan(lambda fg: (fg.reset, (half(fg.graph()),))),
    # to_units' input converter: a list of numbers of every accepted type, read into one buffer.
    "to_units.list": stateless(
        lambda g: (ngc.to_units, ([1.5, 2, np.int64(3), np.float32(4.0)], 1.0))
    ),
    "resolve_to_paths": stateless(
        lambda g: (ngc.resolve_to_paths, (g, ngc.spf(g, 0, spf_opts()).dag, 0, 4, True))
    ),
    "place.shortest_paths": placement(SHORTEST_PATHS, traced=False),
    "place.global": placement(GLOBAL, traced=False),
    "place_traced.global": placement(GLOBAL, traced=True),
    # Two sources: the pooled program's attribution and per-source rows, Lossy accounting, and
    # the equal source allocation's bisection.
    "place.shortest_paths_pooled_lossy": placement(
        POOLED_LOSSY, traced=False, sources=[0, 1]
    ),
    "place.global_equal": placement(GLOBAL_EQUAL, traced=False, sources=[0, 1]),
    "evaluate_pairs.global_equal": stateless(
        lambda g: (
            ngc.evaluate_pairs,
            (g, [([0, 1], 4), (1, 3)], ngc.EvaluationOptions(GLOBAL_EQUAL), None, 1),
        )
    ),
    "capacity.global": stateless(
        lambda g: (
            ngc.evaluate_demand,
            (g, 0, 4, ngc.EvaluationOptions(GLOBAL, outputs=ALL_OUT)),
        )
    ),
    "capacity.frozen_cache": frozen_cache_capacity,
    "evaluate_pairs.global": stateless(
        lambda g: (
            ngc.evaluate_pairs,
            (g, [(0, 4), (1, 3)], ngc.EvaluationOptions(GLOBAL), None, 1),
        )
    ),
    "sensitivity.global": stateless(
        lambda g: (
            ngc.evaluate_edge_failures,
            (g, 0, 4, ngc.EvaluationOptions(GLOBAL), 1),
        )
    ),
    # Forwarding programs: building one, every operation over one, black holes, a
    # support, and the evaluators over Pinned.
    "from_routes": stateless(split_route_args),
    "from_dag": stateless(pooled_dag_args),
    "replace.pinned_tunnels_lossy": operation(
        pinned_cfg(
            exported, ngc.Admission.LOSSY, lambda g: g.eligibility(excluded_edges=[1])
        ),
        "replace",
    ),
    "place.pinned_split_route": operation(pinned_cfg(split_route), "place"),
    "apply_actions.ordered": listed("ORDERED"),
    "apply_actions.simultaneous": listed("SIMULTANEOUS"),
    "evaluate.global": operation(lambda g: GLOBAL, "evaluate"),
    "replace.global_support": operation(
        lambda g: ngc.FlowPolicyConfig(
            routing=ngc.CentralizedTE(
                source_allocation=ngc.SourceAllocation.OPTIMIZED,
                support=ngc.spf(g, 0, spf_opts()).dag,
            )
        ),
        "replace",
    ),
    "forward.shortest_paths_pooled_lossy_black_holes": operation(
        lambda g: POOLED_LOSSY,
        "forward",
        sources=[0, 1],
        prepare="replace",
        black_holes=lambda g: g.eligibility(excluded_edges=[0]),
    ),
    "capacity.pinned_lossy": stateless(
        lambda g: (
            ngc.evaluate_demand,
            (
                g,
                0,
                4,
                ngc.EvaluationOptions(
                    pinned_cfg(exported, ngc.Admission.LOSSY)(g),
                    offer=6,
                    outputs=ALL_OUT,
                ),
            ),
        )
    ),
    # The getters of shared values (a failed wrapper registration once freed the value twice).
    "PlacementResult.program": getter(
        lambda g: ngc.FlowPolicy(ngc.FlowLedger(g), 0, 4, GLOBAL).place(
            6, outputs=ngc.OutputOptions(program=True)
        ),
        lambda r: r.program,
    ),
    "FlowRecord.route": getter(
        lambda g: (lambda p: (p.place(6), p.records()[0])[1])(
            ngc.FlowPolicy(ngc.FlowLedger(g), 0, 4, SHORTEST_PATHS)
        ),
        lambda r: r.route,
    ),
    "Eligibility.intersect": getter(
        lambda g: (
            g.eligibility(excluded_edges=[0]),
            g.eligibility(excluded_edges=[1]),
        ),
        lambda pair: ngc.Eligibility.intersect(*pair),
    ),
    "sensitivity.pinned": stateless(
        lambda g: (
            ngc.evaluate_edge_failures,
            (g, 0, 4, ngc.EvaluationOptions(pinned_cfg(exported)(g)), 1),
        )
    ),
}


def absorbing(g):
    """A wrong call for the row checks' controls: it absorbs the injected failure."""

    def absorbs(o):
        try:
            return ngc.spf(g, 0, o)
        except MemoryError:
            return "absorbed"

    return absorbs, (spf_opts(),)


def changing():
    """A wrong call for the row checks' controls: it changes the observable state before the
    failure reaches it."""
    g = graph()
    log = []

    def changes(o):
        log.append(None)
        return ngc.spf(g, 0, o)

    return changes, (spf_opts(),), lambda: len(log)


def leaking():
    """A wrong call for the row checks' controls: it keeps a result it made before the failure
    reaches it (outside the snapshot), so that result's native allocations stay live."""
    g = graph()
    kept = []

    def leaks(o):
        kept.append(ngc.spf(g, 0, o))
        return ngc.spf(g, 0, o)

    return leaks, (spf_opts(),), lambda: [caps(g), g.edge_costs().tolist()]


def replacing(g):
    """A wrong call for the row checks' controls: it raises another exception in place of the
    injected failure."""

    def replaces(o):
        try:
            return ngc.spf(g, 0, o)
        except MemoryError:
            raise LookupError("replaced") from None

    return replaces, (spf_opts(),)


def exiting(status, after):
    """Wrong calls for the row checks' controls: the process ends with `status` when the failure
    of an attempt after the first `after` reaches the call (a crash, or an exit with status 0)."""

    def make():
        m = next(MADE)  # 0: the reference call
        g = graph()

        def exits(o):
            try:
                return ngc.spf(g, 0, o)
            except MemoryError:
                if m > after:
                    os._exit(status)
                raise

        return exits, (spf_opts(),), lambda: [caps(g), g.edge_costs().tolist()]

    return make


def walks():
    """A call for the row checks' controls that needs more attempts than the sweep makes: the
    walks of ten diamonds in a row (1,024 walks, far more than 5,000 native allocations)."""
    edges = []
    for i in range(10):
        a = 3 * i
        edges += [
            (a, a + 1, 1, 1),
            (a, a + 2, 1, 1),
            (a + 1, a + 3, 1, 1),
            (a + 2, a + 3, 1, 1),
        ]
    g = build(31, edges)
    dag = ngc.spf(g, 0, spf_opts()).dag
    return (
        ngc.resolve_to_paths,
        (g, dag, 0, 30, True),
        lambda: [caps(g), g.edge_costs().tolist()],
    )


def by_turn(call):
    """A wrong call for the row checks' controls whose completing call differs from the
    reference: call(m, g) gives the call of the m-th make() (m = 0: the reference call)."""

    def make():
        g = graph()
        return (
            call(next(MADE), g),
            (spf_opts(),),
            lambda: [caps(g), g.edge_costs().tolist()],
        )

    return make


def raises_after(m, g):
    """The completing call raises after its result (the reference call returns it)."""

    def raises(o):
        result = ngc.spf(g, 0, o)
        if m:
            raise LookupError("after its result")
        return result

    return raises


def appending():
    """A wrong call for the row checks' controls: the completing call adds two entries to the
    observable log where the reference call added one."""
    m = next(MADE)
    g = graph()
    log = []

    def appends(o):
        result = ngc.spf(g, 0, o)
        log.extend([None] * (2 if m else 1))
        return result

    return appends, (spf_opts(),), lambda: len(log)


def prebuilt(m, g):
    """After ten failures the call returns a result built beforehand: it completes with no native
    allocation, fewer than the failures before it."""
    built = ngc.spf(g, 0, spf_opts())

    def call(o):
        return built if m > 10 else ngc.spf(g, 0, o)

    return call


def discarding(m, g):
    """Keep the reference result, then discard it in each swept call. Comparing the returned
    value detects the discard even if thread-local scratch keeps native allocations live."""

    def discards(o):
        result = ngc.spf(g, 0, o)
        return 7 if m else result

    return discards


MADE = itertools.count()  # make() calls of a control in the child (each child runs one)

# Wrong calls that the row checks must reject (run by the controls, not by the sweep test), one
# per check. Their options are made before the call: a bound object constructed inside it would
# meet the failure in its constructor.
CONTROLS = {
    "control.absorbs": stateless(absorbing),
    "control.replaces": stateless(replacing),
    "control.leaks": leaking,
    "control.changes_state": changing,
    "control.crashes": exiting(3, 0),
    "control.never_completes": walks,
    "control.exits": exiting(0, 1),
    # A plain Python call makes exactly zero extension operator-new allocations on every
    # platform. A native operation's count (even reset's) depends on the standard library.
    "control.few": stateless(lambda g: (lambda: None, ())),
    "control.raises_when_done": by_turn(raises_after),
    "control.other_value": by_turn(lambda m, g: lambda o: ngc.spf(g, 1 if m else 0, o)),
    "control.other_state": appending,
    "control.fewer_allocations": by_turn(prebuilt),
    "control.discards": by_turn(discarding),
}


def sweep(name: str) -> None:
    """Attempts k = 0, 1, ... of one scenario until a call completes without reaching k; one
    ROW line per attempt, written before the next attempt starts."""
    make = {**SCENARIOS, **CONTROLS}[name]
    fn, args, snap = make()
    reference = plain(fn(*args))  # also the warm-up of lazily sized scratch
    reference_after = snap()
    gc.collect()
    gc.disable()  # no unrelated object is released inside an attempt
    for k in range(5000):
        fn, args, snap = make()
        before = snap()
        print(f"START {k}", flush=True)
        hit, seen, value, error, live = ext._fail_native_allocation(fn, args, k)
        row = {"k": k, "hit": hit, "seen": seen, "live": live}
        row["error"] = None if error is None else f"{type(error).__name__}: {error}"
        if error is None:
            row["returns"] = value is not None
            row["value_ok"] = plain(value) == reference
            row["state_ok"] = snap() == reference_after
        else:
            row["state_ok"] = snap() == before
        del value, error
        print("ROW " + json.dumps(row), flush=True)
        if not hit:
            return
    print("ROW " + json.dumps({"k": None}), flush=True)


def run_child(name):
    proc = subprocess.run(
        [sys.executable, "-B", __file__, name, ext.__file__],
        capture_output=True,
        text=True,
        timeout=600,
    )
    rows, started = [], None
    for line in proc.stdout.splitlines():
        if line.startswith("START "):
            started = int(line[6:])
        elif line.startswith("ROW "):
            rows.append(json.loads(line[4:]))
    return proc, rows, started


if __name__ != "__main__":
    import traceback

    import pytest
    from private_hooks import needs_hooks

    # The scenarios with fewer than ten native allocations, and at least how many they make:
    # reset converts the residual from Python, then builds the new baseline; a getter registers
    # its new wrapper (intersect first makes the new value); to_units reads its input into one
    # buffer.
    FEW = {
        "FlowLedger.reset": 3,
        "PlacementResult.program": 1,
        "FlowRecord.route": 1,
        "Eligibility.intersect": 4,
        "to_units.list": 1,
    }
    # The scenarios whose result is a plain Python value (no native object): their completing
    # call holds no native allocation.
    PLAIN_RESULTS = {"to_units.list"}

    def check(name, proc, rows, started):
        """The checks of one scenario's rows."""
        reached = [r for r in rows if r["k"] is not None and r["hit"]]
        for k, row in enumerate(reached):
            assert row["k"] == k and row["seen"] > k, row
            if row["error"] is None:
                # std::stable_partition's optional nothrow buffer may fail and fall back.
                # Absorption is valid only with exactly the reference result and state.
                assert row["value_ok"], row
                assert row["state_ok"], row
            else:
                assert row["error"].startswith("MemoryError"), row
                # A failed call may free a buffer the C++ library's own code allocated (libc++ 21
                # grows a long std::string inside libc++.dylib), which the hook counts only as a
                # deletion; an allocation the call left behind still counts as live > 0.
                assert row["live"] <= 0, row
                assert row["state_ok"], row
        assert proc.returncode == 0, (
            f"{name}: the child died (rc {proc.returncode}) in attempt {started}\n"
            f"{proc.stderr[-2000:]}"
        )
        assert rows and rows[-1]["k"] is not None, f"{name}: the call never completed"
        # Stop only when k is not reached; an absorbed failure still advances the sweep.
        # A child that ended early with status 0 leaves a reached failure last.
        assert len(reached) == len(rows) - 1, f"{name}: {len(reached)} attempts"
        assert len(reached) >= FEW.get(name, 10), f"{name}: {len(reached)} attempts"
        done = rows[-1]
        assert done["error"] is None, done
        assert done["value_ok"], done
        assert done["state_ok"], done
        # A result's address selects a pybind11 registry shard on free-threaded
        # Python. Growing its bucket table can cost an allocation on one attempt
        # but not the next. Every index of the completing call must have been hit.
        assert not done["hit"] and done["k"] == started == len(reached), done
        assert FEW.get(name, 10) <= done["seen"] <= done["k"], done
        for row in reached:
            if row["error"] is None:
                # A successful fallback holds exactly the result's native allocations,
                # not an extra temporary buffer or a leaked staged result.
                assert row["live"] == done["live"], row
        if name in PLAIN_RESULTS:
            assert done["live"] == 0, done
        elif done["returns"]:
            # The probe counts what the result object holds.
            assert done["live"] > 0, done

    def test_absorbed_rows_require_identical_success():
        # Exercise fallback acceptance on every platform, even when its standard library
        # does not request an optional buffer for this small graph.
        proc = subprocess.CompletedProcess([], 0, stderr="")
        rows = [
            {
                "k": k,
                "hit": True,
                "seen": k + 1,
                "live": 0,
                "error": "MemoryError: std::bad_alloc",
                "state_ok": True,
            }
            for k in range(10)
        ]
        rows[0].update(error=None, live=3, value_ok=True)
        rows.append(
            {
                "k": 10,
                "hit": False,
                "seen": 10,
                "live": 3,
                "error": None,
                "value_ok": True,
                "state_ok": True,
                "returns": True,
            }
        )
        check("fallback", proc, rows, 10)
        # One more allocation failed than the completing call needed. Keep
        # checking that extra attempt, and reject gaps and an untested tail.
        extra = dict(rows[1], k=10, seen=11)
        varied = [*rows[:-1], extra, dict(rows[-1], k=11)]
        check("fallback", proc, varied, 11)
        for index, field, wrong in (
            (-2, "state_ok", False),
            (-2, "k", 9),
            (-2, "seen", 10),
            (-1, "seen", 12),
        ):
            broken = [dict(row) for row in varied]
            broken[index][field] = wrong
            with pytest.raises(AssertionError):
                check("fallback", proc, broken, 11)
        for field, wrong in (("value_ok", False), ("state_ok", False), ("live", 4)):
            corrupted = [dict(row) for row in rows]
            corrupted[0][field] = wrong
            with pytest.raises(AssertionError) as info:
                check("fallback", proc, corrupted, 10)
            clause = (
                'assert row["live"] == done["live"], row'
                if field == "live"
                else f'assert row["{field}"], row'
            )
            assert traceback.extract_tb(info.tb)[-1].line == clause
        corrupted = [dict(row) for row in rows]
        corrupted[-1]["live"] = 0
        corrupted[0]["live"] = 0
        with pytest.raises(AssertionError) as info:
            check("fallback", proc, corrupted, 10)
        assert traceback.extract_tb(info.tb)[-1].line == 'assert done["live"] > 0, done'

    @needs_hooks
    def test_allocation_hooks_preserve_exception_identity():
        class MarkedError(Exception):
            pass

        for hook in (ext._fail_python_allocation, ext._fail_native_allocation):
            cause = LookupError("cause")
            expected = MarkedError("instance")
            expected.marker = object()

            def raises(expected=expected, cause=cause):
                raise expected from cause

            hit, _, value, error, *_ = hook(raises, (), -1)
            assert not hit
            assert value is None
            assert error is expected
            assert error.marker is expected.marker
            assert error.__cause__ is cause
            assert error.__traceback__.tb_frame.f_code is raises.__code__
            # The pending exception was cleared; another call returns normally.
            assert hook(lambda: 7, (), -1)[2:4] == (7, None)

    @needs_hooks
    def test_python_allocation_hook_runs_the_call_untraced():
        # A trace function's own allocations (a coverage tracer's) are not the call's: the hook
        # suspends the thread's trace function for the call and restores it, also after a raise.
        events = []

        def tracer(frame, event, arg):
            events.append(frame.f_code.co_name)
            return tracer

        def returns():
            return 7

        def raises():
            raise LookupError("raised")

        previous = sys.gettrace()
        sys.settrace(tracer)
        try:
            returns()  # the tracer sees a direct call
            seen_direct = "returns" in events
            events.clear()
            done = ext._fail_python_allocation(returns, (), -1)
            failed = ext._fail_python_allocation(raises, (), -1)
            after = sys.gettrace()
        finally:
            sys.settrace(previous)
        assert seen_direct
        assert done[2] == 7 and type(failed[3]) is LookupError
        assert "returns" not in events and "raises" not in events, events
        assert after is tracer

    @needs_hooks
    @pytest.mark.parametrize("name", list(SCENARIOS))
    def test_native_allocation_failure_raises_and_changes_nothing(name):
        check(name, *run_child(name))

    @needs_hooks
    def test_the_row_checks_reject_a_wrong_call():
        # Each row check rejects its wrong call: one that absorbs a failure with a wrong
        # result, raises another exception, leaks native allocations or changes the state;
        # one that crashes, outlasts its sweep, or exits with status 0 after a failure;
        # one with fewer allocations than the floor; and one whose completing call raises,
        # returns another value or state, makes no allocations despite the floor, or returns
        # a plain value in place of its result.
        attempts = (
            'assert len(reached) == len(rows) - 1, f"{name}: {len(reached)} attempts"'
        )
        for name, clause in (
            ("control.absorbs", 'assert row["value_ok"], row'),
            ("control.replaces", 'assert row["error"].startswith("MemoryError"), row'),
            ("control.leaks", 'assert row["live"] <= 0, row'),
            ("control.changes_state", 'assert row["state_ok"], row'),
            ("control.crashes", "assert proc.returncode == 0, ("),
            (
                "control.never_completes",
                'assert rows and rows[-1]["k"] is not None, f"{name}: the call never completed"',
            ),
            ("control.exits", attempts),
            (
                "control.few",
                'assert len(reached) >= FEW.get(name, 10), f"{name}: {len(reached)} attempts"',
            ),
            ("control.raises_when_done", 'assert done["error"] is None, done'),
            ("control.other_value", 'assert done["value_ok"], done'),
            ("control.other_state", 'assert done["state_ok"], done'),
            (
                "control.fewer_allocations",
                'assert FEW.get(name, 10) <= done["seen"] <= done["k"], done',
            ),
            ("control.discards", 'assert done["value_ok"], done'),
        ):
            proc, rows, started = run_child(name)
            try:
                check(name, proc, rows, started)
            except AssertionError as error:
                actual = traceback.extract_tb(error.__traceback__)[-1].line
                assert actual == clause, name
            else:
                pytest.fail(f"{name}: the planted bug passed; last row: {rows[-1:]}")

else:
    if ngc.spf is not ext.spf:  # the package binds to the loaded extension
        sys.exit("netgraph_core does not use the extension the parent passed")
    if not hasattr(ext, "_fail_native_allocation"):
        sys.exit("the extension lacks the private hooks")
    sweep(sys.argv[1])
