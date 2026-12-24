"""Export the independent policy fixtures for replay by the Core tests.

    python3 -I -B tests/reference/policy/export_policy_fixtures.py [--check] [--out PATH]

The frozen reference in ``policies/`` and ``network/`` computes the expected
values. See ``README.md`` here for differences from Core. The JSON ``source``
string is part of the byte comparison.

Before importing ``policies/fixtures.py``, the recorder replaces
``ledger.FlowLedger`` and ``policy.FlowPolicy`` with subclasses that log construction
and calls. Each fixture in ``tests/data/policy_fixtures.json`` contains

* ``graphs``: ``n``, ``q`` (the resolution), the edges in input coordinates
  ``[u, v, capacity units, cost]`` and the B' ``input_positions`` (the replay checks that the
  build ranks the edges the same way);
* ``ops`` in call order: ``ledger`` (graph, baseline in B' id order or null), ``policy``
  (ledger, sources and destinations as given, the full configuration with a CentralizedTE support as
  an ascending B' edge list and a WEIGHTED weight basis when given, the Eligibility as
  excluded node and edge ids, or ``error``), ``place`` (offer as an int or ``"inf"``, the
  output flags) and ``remove``. Ledger copies and resets and policy destruction are
  outside the fixture set.
* after every operation the reference's expected values (``expect``): the call's result
  (``to_json``: call_delivered, call_undelivered, termination, flags, edge_drops, the cost curve and the
  requested outputs), the ledger state (carried and residual in id order, every record
  field with the route as an ascending edge list, next FlowId, bound and orphaned owners),
  the policy state (roster, requested, +inf, placed demand, per source the flows' id, route,
  T (null for LOSSY), delivered and alloc) and the normalised trace
  (reference keys, FlowIds as ids, omitting flow-core ``counters`` and ledger uids).

An operation the reference rejects is recorded with ``"error": true`` (the build must raise
too; the messages differ) and the ledger state after it (unchanged). ``--check`` recomputes
the data and compares it with the file.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
POLICIES = HERE / "policies"
OUT = REPO / "tests" / "data" / "policy_fixtures.json"
# The modules of the reference: each must come from this route (policies/ or
# network/), never from an installed package of the same name.
CLOSURE = (
    ("_network", "fixtures", "policy", "recorder", "run_fixtures"),
    (
        "apportion",
        "certify",
        "flowcore",
        "graph",
        "kernels",
        "ledger",
        "search",
        "snap",
        "units",
    ),
)

# Keep the exporter's directory off the import path so it cannot shadow reference
# modules such as policies/recorder.py.
sys.path[:] = [p for p in sys.path if Path(p or ".").resolve() != HERE]
sys.path.insert(0, str(POLICIES))

import _network  # noqa: E402, F401  (network added to sys.path)
import ledger  # noqa: E402
from snap import jsonable  # noqa: E402
from units import ContractError  # noqa: E402

BaseFlowLedger = ledger.FlowLedger


class Recorder:
    def __init__(self) -> None:
        self.graphs: list[dict] = []
        self.graph_ids: dict[int, int] = {}
        self.ledgers: list[object] = []
        self.policies: list[object] = []
        self.ops: list[dict] = []

    def graph_id(self, g) -> int:
        got = self.graph_ids.get(g.uid)
        if got is not None:
            return got
        pos = g.input_positions()
        edges = [None] * g.num_edges
        for e in range(g.num_edges):
            edges[pos[e]] = [g.src[e], g.dst[e], g.capacity[e], g.cost[e]]
        self.graphs.append(
            {
                "n": g.num_nodes,
                "q": float(g.q),
                "edges": edges,
                "input_positions": list(pos),
            }
        )
        self.graph_ids[g.uid] = len(self.graphs) - 1
        return len(self.graphs) - 1

    def ledger_id(self, fg) -> int:
        for i, x in enumerate(self.ledgers):
            if x is fg:
                return i
        raise AssertionError("a ledger the recorder did not see")

    def policy_id(self, pol) -> int:
        for i, x in enumerate(self.policies):
            if x is pol:
                return i
        raise AssertionError("a policy the recorder did not see")


REC: Recorder | None = None


# ------------------------------------------------------------------ normalisation


def norm(x):
    """Drop process-dependent and operation-count fields; FlowIds to their id."""
    if isinstance(x, dict):
        out = {}
        for k, v in x.items():
            if k in ("ledger_uid", "counters"):
                continue
            if k in ("flow_id", "flow") and isinstance(v, list) and len(v) == 2:
                out[k] = v[1]
                continue
            out[k] = norm(v)
        return out
    if isinstance(x, list):
        return [norm(v) for v in x]
    return x


def ledger_state(fg) -> dict:
    return {
        "carried": list(fg.carried()),
        "residual": list(fg.residual()),
        "records": [
            {
                "flow_id": r.flow_id[1],
                "policy_id": r.policy_id,
                "sources": list(r.sources),
                "destinations": list(r.destinations),
                "admission": r.admission,
                "route": sorted(r.route),
                "min_route_cost": None
                if r.min_route_cost == sys.modules["units"].UNREACHABLE
                else r.min_route_cost,
                "offered": r.offered,
                "delivered": r.delivered,
                "edge_flows": [[e, x] for e, x in sorted(r.edge_flows.items()) if x],
                "edge_drops": [[e, x] for e, x in sorted(r.edge_drops.items()) if x],
            }
            for r in fg.records()
        ],
        "next_flow_id": fg.next_flow_id(),
        "bound": sorted(fg._bound),
        "orphans": sorted(fg._orphans),
    }


def policy_state(pol) -> dict:
    lossy = pol.admission == "LOSSY"
    cohorts = []
    for s in sorted(pol.cohorts):
        flows = pol.cohorts[s]
        if not flows:
            continue
        out = []
        for f in flows:
            out.append(
                {
                    "id": f.flow_id[1],
                    "route": list(f.route),
                    "T": None if lossy else f.T,
                    "delivered": f.delivered,
                    "alloc": [[e, x] for e, x in sorted(f.alloc.items()) if x],
                }
            )
        cohorts.append([s, out])
    return {
        "roster": list(pol.roster),
        "requested": pol.requested,
        "infinite": pol.infinite,
        "delivered": pol.delivered(),
        "cohorts": cohorts,
    }


def config_json(cfg) -> dict:
    r = cfg.routing
    kind = type(r).__name__
    routing: dict = {"kind": kind}
    if kind == "CentralizedTE" and r.support is not None:
        routing["support"] = sorted(r.support)
    if cfg.choice is not None:
        routing.update(
            allocation=cfg.allocation,
            multipath=cfg.choice.multipath,
            parallel_edges=cfg.choice.parallel_edges,
            tie_break=cfg.choice.tie_break,
            weight_basis=cfg.weight_basis,
        )
    return {"routing": routing, "admission": cfg.admission}


def elig_json(eligibility):
    if eligibility is None:
        return None
    return {
        "nodes": [v for v, ok in enumerate(eligibility.node_allowed) if not ok],
        "edges": [e for e, ok in enumerate(eligibility.edge_allowed) if not ok],
    }


# ------------------------------------------------------------------ the shim


class RecFlowLedger(BaseFlowLedger):
    def __init__(self, g, residual=None) -> None:
        op = {
            "op": "ledger",
            "graph": REC.graph_id(g),
            "baseline": None if residual is None else list(residual),
        }
        try:
            super().__init__(g, residual)
        except ContractError:
            REC.ops.append({**op, "error": True})
            raise
        REC.ledgers.append(self)
        REC.ops.append({**op, "id": len(REC.ledgers) - 1, "error": False})


def make_rec_policy(P):
    Base = P.FlowPolicy

    class RecPolicy(Base):
        def __init__(
            self, fg, sources, destinations, cfg, eligibility=None, cache=None
        ) -> None:
            op = {
                "op": "policy",
                "ledger": REC.ledger_id(fg),
                "sources": jsonable(sources),
                "destinations": jsonable(destinations),
                "config": config_json(cfg),
                "eligibility": elig_json(eligibility),
            }
            try:
                super().__init__(fg, sources, destinations, cfg, eligibility, cache)
            except ContractError:
                REC.ops.append({**op, "error": True})
                raise
            REC.policies.append(self)
            REC.ops.append(
                {
                    **op,
                    "id": len(REC.policies) - 1,
                    "error": False,
                    "expect": {"policy": policy_state(self)},
                }
            )

        def place(self, offer, outputs=None):
            op = {
                "op": "place",
                "policy": REC.policy_id(self),
                "offer": "inf"
                if isinstance(offer, float) and math.isinf(offer) and offer > 0
                else jsonable(offer),
                "outputs": None
                if outputs is None
                else [
                    outputs.edge_flows,
                    outputs.residual,
                    outputs.saturated_boundary_edges,
                    outputs.min_cut,
                ],
            }
            try:
                r = super().place(offer, outputs)
            except ContractError:
                REC.ops.append(
                    {**op, "error": True, "expect": {"ledger": ledger_state(self.fg)}}
                )
                raise
            REC.ops.append(
                {
                    **op,
                    "error": False,
                    "expect": {
                        "result": jsonable(r.to_json()),
                        "trace": norm(jsonable(r.trace)),
                        "ledger": ledger_state(self.fg),
                        "policy": policy_state(self),
                    },
                }
            )
            return r

        def remove(self) -> None:
            super().remove()
            REC.ops.append(
                {
                    "op": "remove",
                    "policy": REC.policy_id(self),
                    "error": False,
                    "expect": {
                        "ledger": ledger_state(self.fg),
                        "policy": policy_state(self),
                    },
                }
            )

    return RecPolicy


def export() -> dict:
    global REC
    ledger.FlowLedger = RecFlowLedger
    import policy as P

    P.FlowLedger = RecFlowLedger
    P.FlowPolicy = make_rec_policy(P)
    from fixtures import FIXTURES
    from run_fixtures import run_one

    for directory, names in zip((POLICIES, HERE / "network"), CLOSURE, strict=True):
        for name in names:
            origin = Path(sys.modules[name].__file__).resolve()
            if origin != directory / f"{name}.py":
                raise AssertionError(
                    f"{name} came from {origin}, outside the reference directories"
                )
    if any(m.split(".")[0] in ("netgraph_core", "_netgraph_core") for m in sys.modules):
        raise AssertionError("the reference imported the build")
    out = []
    for fx in FIXTURES:
        REC = Recorder()
        data = run_one(fx)
        if not data["passed"]:
            raise AssertionError(f"{fx.name}: the reference fails its own fixture")
        out.append({"name": fx.name, "graphs": REC.graphs, "ops": REC.ops})
    return {
        "format": "policy-fixtures/1",
        "fixtures": out,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args(argv)
    text = json.dumps(export(), separators=(",", ":"), sort_keys=False) + "\n"
    if args.check:
        same = args.out.exists() and args.out.read_text() == text
        print("policy fixture data:", "identical" if same else "DIFFERS")
        return 0 if same else 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(text)
    data = json.loads(text)
    n_ops = sum(len(f["ops"]) for f in data["fixtures"])
    print(
        f"wrote {args.out}: {len(data['fixtures'])} fixtures, {n_ops} operations, {len(text)} bytes"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
