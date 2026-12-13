"""The ledger's two projections through the binding: carried traffic
(carried, residual) and the strict holds of T1 tunnels (reserved, unreserved), never added;
their baselines, texts, removal, orphans, reset, copy, the policy's reservation output and
records, imported programs and the bottleneck report."""

from __future__ import annotations

from copy import copy

import numpy as np
import pytest
from helpers import (
    SHORTEST_PATHS,
    build,
    exact,
    ledger_state,
    result_outputs,
    t1_config,
)

import netgraph_core as ngc

LOSSY = ngc.Admission.LOSSY
HOLDS = ngc.OutputOptions(edge_reservations=True)


def one10():
    return build(2, [(0, 1, 10, 1)])


def twoh(a, b):
    return build(3, [(0, 2, a, 1), (1, 2, b, 1)])


def t1(ledger, sources, dest, n, admission=None):
    return ngc.FlowPolicy(ledger, sources, dest, t1_config(n, admission))


def test_two_projections_of_one_link():
    # Carried 4, held 6 on a link of 10: residual 6, unreserved 4; then replace(2,
    # 6): call_delivered 2, delivery_delta -2.
    fg = ngc.FlowLedger(one10())
    p = t1(fg, 0, 1, 1)
    p.replace(4, design_demand=6)
    assert [
        x.tolist()
        for x in (fg.carried(), fg.residual(), fg.reserved(), fg.unreserved())
    ] == [
        [4],
        [6],
        [6],
        [4],
    ]
    r = p.replace(2, design_demand=6)
    assert (r.call_delivered, r.delivery_delta) == (2, -2)


def test_holds_are_never_added_to_carried_load():
    # After the T1 call (carried 4, held 6) a ShortestPaths policy places the residual 6 (not 10 - 4 - 6).
    fg = ngc.FlowLedger(one10())
    t1(fg, 0, 1, 1).replace(4, design_demand=6)
    assert ngc.FlowPolicy(fg, 0, 1, SHORTEST_PATHS).place(10).call_delivered == 6


def test_unreserved_texts():
    # The reservation baseline is keyword-only, checked after the
    # residual's, with the residual baseline's messages under its own name.
    g = one10()
    fg = ngc.FlowLedger(g, reservation_baseline=[3])
    p = t1(fg, 0, 1, 1)
    r = p.replace(4, design_demand=4, outputs=ngc.OutputOptions(program=True))
    assert r.program.tunnels[0].status == ngc.TunnelStatus.INSUFFICIENT_BANDWIDTH
    assert (fg.residual().tolist(), fg.unreserved().tolist()) == ([10], [3])
    for bad, text in (
        ([3, 1], "reservation_baseline has length 2, expected 1 (one entry per edge)"),
        (
            [11],
            "reservation_baseline[0] = 11 is outside [0, edge_capacity_units[0] = 10]",
        ),
        (
            [-1],
            "reservation_baseline[0] = -1 is outside [0, edge_capacity_units[0] = 10]",
        ),
    ):
        with pytest.raises(ValueError, match=exact(text)):
            ngc.FlowLedger(g, reservation_baseline=bad)
    with pytest.raises(
        ValueError,
        match=exact(
            "service_baseline[0] = 11 is outside [0, edge_capacity_units[0] = 10]"
        ),
    ):
        ngc.FlowLedger(g, [11], reservation_baseline=[11])
    with pytest.raises(TypeError):
        ngc.FlowLedger(g, [10], [3])  # unreserved is keyword-only
    # The two-edge cases.
    two = build(2, [(0, 1, 10, 1), (0, 1, 10, 1)])
    with pytest.raises(
        ValueError,
        match=exact(
            "reservation_baseline has length 3, expected 2 (one entry per edge)"
        ),
    ):
        ngc.FlowLedger(two, reservation_baseline=[1, 2, 3])
    with pytest.raises(
        ValueError,
        match=exact(
            "reservation_baseline[1] = 11 is outside [0, edge_capacity_units[1] = 10]"
        ),
    ):
        ngc.FlowLedger(two, reservation_baseline=[5, 11])
    assert ngc.FlowLedger(two, reservation_baseline=[10, 0]).unreserved().tolist() == [
        10,
        0,
    ]


def test_snapshots_are_int64_copies():
    fg = ngc.FlowLedger(one10(), reservation_baseline=np.array([7], dtype=np.int64))
    for snap in (fg.reserved, fg.unreserved):
        a = snap()
        assert a.dtype == np.int64
        before = a.tolist()
        a[0] = 99
        assert snap().tolist() == before


def test_remove_releases_both():
    fg = ngc.FlowLedger(one10())
    p = t1(fg, 0, 1, 1)
    p.replace(4, design_demand=6, outputs=ngc.OutputOptions(program=True))
    p.remove()
    assert (fg.reserved().tolist(), fg.carried().tolist()) == ([0], [0])
    assert p.program is None and p.records() == []
    p.remove()
    assert fg.reserved().tolist() == [0]


def test_orphans_reset_and_copy():
    # Holds of a policy dropped without remove() stay as orphans, readable; reset() clears
    # them; reset(reservation_baseline=...) sets the reservation baseline; a copy keeps holds and records.
    g = one10()
    fg = ngc.FlowLedger(g)
    p = t1(fg, 0, 1, 1)
    p.replace(4, design_demand=6)
    with pytest.raises(ValueError, match="cannot be copied"):
        copy(fg)
    with pytest.raises(ValueError, match="rejected while a policy is bound"):
        fg.reset()
    del p
    assert fg.reserved().tolist() == [6]
    assert [r.edge_reservations for r in fg.records()] == [[(0, 6)]]
    cloned = copy(fg)
    assert cloned.records()[0].flow_id[0] != fg.records()[0].flow_id[0]
    assert ledger_state(cloned) == ledger_state(fg)
    fg.reset()
    assert (fg.reserved().tolist(), fg.records()) == ([0], [])
    assert cloned.reserved().tolist() == [6]
    fg.reset(reservation_baseline=[3])
    assert (fg.unreserved().tolist(), fg.residual().tolist()) == ([3], [10])
    fg.reset([7])
    assert (fg.unreserved().tolist(), fg.residual().tolist()) == ([10], [7])
    with pytest.raises(
        ValueError,
        match=exact(
            "reservation_baseline[0] = 11 is outside [0, edge_capacity_units[0] = 10]"
        ),
    ):
        fg.reset(reservation_baseline=[11])
    assert fg.residual().tolist() == [7]  # a failed reset changes nothing


def test_reservation_output_and_record_holds():
    # The TWOH call's policy's holds per edge [0, 6] and per record (tunnels 1 and 3 hold 3 on e1);
    # a ShortestPaths policy's reservation output is zeros.
    fg = ngc.FlowLedger(twoh(2, 10))
    p = t1(fg, [0, 1], 2, 2, LOSSY)
    r = p.replace(12, design_demand=12, outputs=HOLDS)
    assert r.edge_reservations.tolist() == [0, 6]
    assert r.edge_reservations.dtype == np.int64
    recs = p.records()
    assert [rec.edge_reservations for rec in recs] == [[], [(1, 3)], [], [(1, 3)]]
    held = [0, 0]
    for rec in recs:
        for e, x in rec.edge_reservations:
            held[e] += x
    assert held == fg.reserved().tolist()
    c = ngc.FlowPolicy(ngc.FlowLedger(twoh(2, 10)), [0, 1], 2, SHORTEST_PATHS)
    assert c.place(4, HOLDS).edge_reservations.tolist() == [0, 0]
    assert r.residual is None  # only what is requested
    assert p.replace(12, design_demand=12).edge_reservations is None


def test_imported_programs_book_nothing():
    # Pinned over T1's program forwards it without a hold.
    g = twoh(2, 10)
    prog = (
        t1(ngc.FlowLedger(g), [0, 1], 2, 2, LOSSY)
        .replace(12, design_demand=12, outputs=ngc.OutputOptions(program=True))
        .program
    )
    fg = ngc.FlowLedger(g)
    pin = ngc.FlowPolicy(
        fg, [0, 1], 2, ngc.FlowPolicyConfig(routing=ngc.Pinned(prog), admission=LOSSY)
    )
    r = pin.replace(12, outputs=result_outputs(HOLDS, program=True))
    assert (r.edge_reservations.tolist(), fg.reserved().tolist()) == (
        [0, 0],
        [0, 0],
    )
    assert all(rec.edge_reservations == [] for rec in pin.records())


def test_bottleneck_reads_the_service_view_only():
    # One link held whole (unreserved 0) carries nothing: no saturation is reported.
    fg = ngc.FlowLedger(one10())
    p = t1(fg, 0, 1, 1)
    r = p.replace(
        0, design_demand=10, outputs=ngc.OutputOptions(saturated_boundary_edges=True)
    )
    assert fg.unreserved().tolist() == [0]
    assert fg.saturated_boundary_edges(0) == [] and r.saturated_boundary_edges == []
