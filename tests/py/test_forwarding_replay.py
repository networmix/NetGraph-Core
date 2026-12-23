"""Fixed injection and the location of loss when installed groups react."""

import re

import numpy as np
import pytest
from private_hooks import needs_hooks
from test_programs import dag, graph, tunnels

import netgraph_core as ngc


def delivered(g, program, injections, *, synthetic_ingress=(), **case):
    (row,) = ngc.replay_forwarding(
        g,
        [
            ngc.ForwardingReplay(
                program, injections, synthetic_ingress=synthetic_ingress
            )
        ],
        **case,
    )
    assert row.delivered == sum(s.delivered for s in row.by_source)
    assert row.source_drops == sum(s.source_drops for s in row.by_source)
    assert sum(x for _, x in row.edge_drops) == sum(
        s.total_edge_drops for s in row.by_source
    )
    assert sum(x for _, x in injections) == sum(s.offered for s in row.by_source)
    for s in row.by_source:
        assert (
            s.admitted == s.offered == s.delivered + s.source_drops + s.total_edge_drops
        )
    return row


def sources(row):
    return [
        (s.source, s.offered, s.delivered, s.source_drops, s.total_edge_drops)
        for s in row.by_source
    ]


def entries(row):
    return [
        (t.entry_id, t.head, t.status, t.assigned, t.delivered, t.total_edge_drops)
        for t in row.by_tunnel
    ]


def test_pool_keeps_physical_source_budgets():
    g = graph(4, [(0, 1, 10), (0, 2, 10), (1, 3, 10), (2, 3, 10)])
    p = tunnels(g, [0], [3], [(0, [0, 2], 1), (0, [1, 3], 1)])
    args = (g, p, [(1, 8), (2, 8)])
    down = g.eligibility(excluded_edges=[2])
    r = delivered(*args, synthetic_ingress=[1, 0], down=down, switchover=[1])
    assert (r.delivered, r.source_drops, r.edge_flows, r.edge_drops) == (
        8,
        8,
        ((1, 8), (3, 8)),
        (),
    )
    assert sources(r) == [(1, 8, 0, 8, 0), (2, 8, 8, 0, 0)]
    assert entries(r) == [
        (0, 0, ngc.TunnelStatus.FAILED, 0, 0, 0),
        (1, 0, ngc.TunnelStatus.UP, 8, 8, 0),
    ]
    r = delivered(*args, synthetic_ingress=[0, 1], down=down, switchover=[0, 2])
    assert (r.edge_flows, r.edge_drops) == (((0, 8), (1, 8), (3, 8)), ((2, 8),))
    assert sources(r) == [(1, 8, 0, 0, 8), (2, 8, 8, 0, 0)]
    assert entries(r)[0] == (0, 0, ngc.TunnelStatus.BLACKHOLED, 8, 0, 8)


def test_two_ordinary_heads_do_not_inherit():
    g = graph(3, [(0, 2, 10), (1, 2, 10)])
    p = tunnels(g, [0, 1], [2], [(0, [0], 1), (1, [1], 1)])
    r = delivered(
        g, p, [(0, 5), (1, 5)], down=g.eligibility(excluded_edges=[0]), switchover=[0]
    )
    assert (r.delivered, r.source_drops, r.edge_flows, r.edge_drops) == (
        5,
        5,
        ((1, 5),),
        (),
    )
    assert sources(r) == [(0, 5, 0, 5, 0), (1, 5, 5, 0, 0)]
    assert entries(r) == [
        (0, 0, ngc.TunnelStatus.FAILED, 0, 0, 0),
        (1, 1, ngc.TunnelStatus.UP, 5, 5, 0),
    ]


@pytest.mark.parametrize("pooled", [False, True])
def test_shared_edges_in_opposite_order_allow_loss_at_a_zero_weight_router(pooled):
    # The split route and tunnel share edges 0 and 3 in opposite order.
    # At both edges the demand that starts there carries 4 and the other 2.
    g = graph(6, [(0, 1, 6), (1, 2, 20), (1, 5, 20), (2, 3, 6), (3, 0, 20), (3, 4, 20)])
    support = dag(g, [0, 1, 3, 5])
    weights = dict(
        allocation=ngc.RouteAllocation.WEIGHTED,
        weight_basis=ngc.WeightBasis.EXPLICIT,
        edge_weights=[1, 1, 1, 1, 1, 0],
    )
    if pooled:
        split = ngc.ForwardingProgram.from_dag(g, [0], [4], support, **weights)
    else:
        split = ngc.ForwardingProgram.from_routes(
            g, [0], [4], [ngc.RouteDefinition(0, support)], **weights
        )
    tunnel = tunnels(g, [2], [5], [(2, [3, 4, 0, 2], 1)])
    a, b = ngc.replay_forwarding(
        g,
        [ngc.ForwardingReplay(split, [(0, 6)]), ngc.ForwardingReplay(tunnel, [(2, 6)])],
    )
    assert (a.delivered, a.source_drops, a.edge_flows) == (
        0,
        2,
        ((0, 4), (1, 4), (3, 2)),
    )
    assert (b.delivered, b.source_drops, b.edge_flows) == (
        2,
        0,
        ((0, 2), (2, 2), (3, 4), (4, 4)),
    )
    assert a.edge_drops == b.edge_drops == ((0, 2), (3, 2))


def test_withdrawal_is_per_installed_context():
    g = graph(3, [(0, 1, 12), (1, 2, 12), (1, 2, 12)])
    p = ngc.ForwardingProgram.from_routes(
        g,
        [0],
        [2],
        [
            ngc.RouteDefinition(0, dag(g, [0, 1, 2])),
            ngc.RouteDefinition(0, dag(g, [0, 1])),
        ],
    )
    down = g.eligibility(excluded_edges=[1])
    r = delivered(g, p, [(0, 12)], down=down, local_repair=[1])
    assert (r.edge_flows, r.edge_drops, entries(r)) == (
        ((0, 12), (2, 6)),
        ((1, 6),),
        [],
    )
    assert sources(r) == [(0, 12, 6, 0, 6)]
    r = delivered(g, p, [(0, 12)], down=down)
    assert (r.edge_flows, r.edge_drops) == (((0, 12), (2, 3)), ((1, 9),))


def test_last_tunnel_switch_or_loss_at_remote_break():
    g = graph(3, [(0, 1, 8), (1, 2, 8)])
    ledger = ngc.FlowLedger(g)
    routing = ngc.DistributedTE(tunnel_count=ngc.TunnelCount(1))
    policy = ngc.FlowPolicy(ledger, [0], [2], ngc.FlowPolicyConfig(routing=routing))
    healthy = policy.replace(
        8, outputs=ngc.OutputOptions(program=True, edge_reservations=True)
    )
    p = healthy.program
    assert healthy.edge_reservations.tolist() == [8, 8]
    down = g.eligibility(excluded_edges=[1])
    r = delivered(g, p, [(0, 8)], down=down, switchover=[0])
    assert (r.edge_flows, r.edge_drops) == ((), ())
    assert sources(r) == [(0, 8, 0, 8, 0)]
    assert entries(r) == [(0, 0, ngc.TunnelStatus.FAILED, 0, 0, 0)]
    r = delivered(g, p, [(0, 8)], down=down, local_repair=[0, 1], switchover=[1])
    assert (r.edge_flows, r.edge_drops) == (((0, 8),), ((1, 8),))
    assert sources(r) == [(0, 8, 0, 0, 8)]
    assert entries(r) == [(0, 0, ngc.TunnelStatus.BLACKHOLED, 8, 0, 8)]
    r = delivered(g, p, [(0, 8)], switchover=[0], capacities=np.array([8, 0]))
    assert (r.edge_flows, r.edge_drops) == (((0, 8),), ((1, 8),))
    assert sources(r) == [(0, 8, 0, 0, 8)]
    assert entries(r) == [(0, 0, ngc.TunnelStatus.UP, 8, 0, 8)]
    assert p.tunnels[0].status == ngc.TunnelStatus.UP
    assert policy.program is p and policy.records()[0].edge_reservations == [
        (0, 8),
        (1, 8),
    ]


def test_node_failure_withdraws_the_adjacent_next_hop():
    g = graph(4, [(0, 1, 10), (0, 2, 10), (1, 3, 10), (2, 3, 10)])
    p = ngc.ForwardingProgram.from_dag(g, [0], [3], dag(g, [0, 1, 2, 3]))
    down = g.eligibility(excluded_nodes=[1])
    r = delivered(g, p, [(0, 10)], down=down, local_repair=[0])
    assert (r.edge_flows, r.edge_drops) == (((1, 10), (3, 10)), ())
    r = delivered(g, p, [(0, 10)], down=down)
    assert (r.delivered, r.edge_drops) == (5, ((0, 5),))


def test_remote_node_failure_withdraws_the_tunnel_at_its_head():
    g = graph(4, [(0, 1, 10), (1, 2, 10), (2, 3, 10)])
    p = tunnels(g, [0], [3], [(0, [0, 1, 2], 1)])
    down = g.eligibility(excluded_nodes=[2])
    r = delivered(g, p, [(0, 8)], down=down, switchover=[0])
    assert (r.source_drops, r.edge_flows, r.edge_drops) == (8, (), ())
    assert entries(r) == [(0, 0, ngc.TunnelStatus.FAILED, 0, 0, 0)]
    r = delivered(g, p, [(0, 8)], down=down)
    assert (r.edge_flows, r.edge_drops) == (((0, 8),), ((1, 8),))
    assert entries(r) == [(0, 0, ngc.TunnelStatus.BLACKHOLED, 8, 0, 8)]


def test_two_links_drop_moves_at_sending_router():
    g = graph(2, [(0, 1, 2), (0, 1, 10)])
    policy = ngc.FlowPolicy(
        ngc.FlowLedger(g), [0], [1], ngc.FlowPolicyConfig(routing=ngc.ShortestPaths())
    )
    healthy = policy.replace(
        12, outputs=ngc.OutputOptions(program=True, by_source=True)
    )
    assert healthy.admitted == 4
    args = (g, healthy.program, [(0, healthy.by_source[0].admitted)])
    down = g.eligibility(excluded_edges=[1])
    for device, edge in (((), 1), ([1], 1), ([0], 0)):
        r = delivered(*args, down=down, local_repair=device, switchover=[0])
        assert (r.edge_flows, r.edge_drops) == (((0, 2),), ((edge, 2),))
        assert sources(r) == [(0, 4, 2, 0, 2)]


def test_pool_keeps_odd_capture_when_both_groups_have_a_survivor():
    g = graph(4, [(0, 1, 11), (0, 2, 11), (1, 3, 11), (1, 3, 11), (2, 3, 11)])
    p = tunnels(g, [0], [3], [(0, [0, 2], 1), (0, [0, 3], 1), (0, [1, 4], 1)])
    r = delivered(
        g,
        p,
        [(2, 3), (1, 8)],
        synthetic_ingress=[0, 1],
        down=g.eligibility(excluded_edges=[2]),
        switchover=[1],
    )
    assert sources(r) == [(1, 8, 8, 0, 0), (2, 3, 3, 0, 0)]
    assert r.edge_flows == ((0, 8), (1, 3), (3, 8), (4, 3)) and not r.edge_drops
    assert [t.assigned for t in r.by_tunnel] == [0, 8, 3]


@pytest.mark.parametrize("weights", [(1, 2, 2), (2**62 - 1,) * 3, (1, 0, 0)])
def test_weighted_members_keep_order_and_weight(weights):
    g = graph(2, [(0, 1, 10)] * 3)
    p = ngc.ForwardingProgram.from_dag(
        g,
        [0],
        [1],
        dag(g, range(3)),
        allocation=ngc.RouteAllocation.WEIGHTED,
        weight_basis=ngc.WeightBasis.EXPLICIT,
        edge_weights=weights,
    )
    r = delivered(
        g, p, [(0, 5)], down=g.eligibility(excluded_edges=[0]), local_repair=[0]
    )
    if weights[-1]:
        assert (r.edge_flows, r.edge_drops) == (((1, 3), (2, 2)), ())
    else:
        assert (r.edge_flows, r.edge_drops) == ((), ((0, 5),))


def test_joint_delivery_and_all_members_down():
    g = graph(2, [(0, 1, 10)] * 2)
    p = ngc.ForwardingProgram.from_dag(g, [0], [1], dag(g, range(2)))
    down = g.eligibility(excluded_edges=[1])
    row = ngc.ForwardingReplay(p, [(0, 8)])
    assert ngc.replay_forwarding(g, []) == ()
    assert [
        r.delivered
        for r in ngc.replay_forwarding(g, [row] * 2, down=down, local_repair=[0])
    ] == [5, 5]
    assert [r.delivered for r in ngc.replay_forwarding(g, [row] * 2, down=down)] == [
        4,
        4,
    ]
    first = delivered(g, p, [(0, 8)], down=down, local_repair=[0])
    second = delivered(g, p, [(0, 8)], down=down, local_repair=[0], capacities=[2, 10])
    assert (first.delivered, second.delivered) == (8, 2)
    all_down = g.eligibility(excluded_nodes=[1])
    r = delivered(g, p, [(0, 5)], down=all_down, local_repair=[0])
    assert r.edge_drops == ((0, 3), (1, 2)) and r.source_drops == 0
    z = delivered(g, p, [], down=all_down)
    assert sources(z) == [(0, 0, 0, 0, 0)] and not z.edge_flows and not z.edge_drops


def test_setup_down_entry_keeps_its_status_and_source_loss():
    g = graph(3, [(0, 2, 10), (1, 2, 0)])
    routing = ngc.DistributedTE(
        tunnel_count=ngc.TunnelCount(1), min_unreserved_bandwidth=1
    )
    policy = ngc.FlowPolicy(
        ngc.FlowLedger(g), [0, 1], [2], ngc.FlowPolicyConfig(routing=routing)
    )
    installed = policy.replace(10, outputs=ngc.OutputOptions(program=True))
    r = delivered(g, installed.program, [(0, 5), (1, 5)])
    assert sources(r) == [(0, 5, 5, 0, 0), (1, 5, 0, 5, 0)]
    assert entries(r) == [
        (0, 0, ngc.TunnelStatus.UP, 5, 5, 0),
        (1, 1, ngc.TunnelStatus.INSUFFICIENT_BANDWIDTH, 0, 0, 0),
    ]
    assert r.edge_flows == ((0, 5),) and not r.edge_drops


def test_input_validation_and_retry():
    g = graph(4, [(0, 1, 10), (0, 2, 10), (1, 3, 10), (2, 3, 10)])
    p = tunnels(g, [0], [3], [(0, [0, 2], 1), (0, [1, 3], 1)])
    other = graph(4, [(0, 1, 10), (0, 2, 10), (1, 3, 10), (2, 3, 10)])
    base = ngc.ForwardingReplay(p, [(0, 4)])
    valid = ngc.replay_forwarding(g, [base])[0]
    assert valid.edge_flows == ((0, 2), (1, 2), (2, 2), (3, 2))
    for target, row, kw, message in [
        (other, base, {}, "program belongs to another graph"),
        (
            g,
            base,
            {"down": other.eligibility(), "local_repair": [4]},
            "down belongs to another graph",
        ),
        (
            g,
            base,
            {"down": other.eligibility(), "local_repair": [4], "capacities": []},
            "down belongs to another graph",
        ),
        (
            g,
            base,
            {"local_repair": [4]},
            "local_repair: node 4 out of node range [0, 4)",
        ),
        (
            g,
            base,
            {"local_repair": [4], "switchover": [-1]},
            "local_repair: node 4 out of node range [0, 4)",
        ),
        (g, base, {"capacities": []}, "capacities must have one amount per graph edge"),
        (
            g,
            base,
            {"capacities": [10, 11, 0, 0]},
            "capacities[1] is outside [0, installed capacity]",
        ),
        (
            g,
            ngc.ForwardingReplay(p, [(1, 4)]),
            {},
            "injection source is not a physical source of the program",
        ),
        (
            g,
            ngc.ForwardingReplay(p, [(0, 0), (0, 4)]),
            {},
            "duplicate injection source",
        ),
        (
            g,
            ngc.ForwardingReplay(p, [(0, -1)]),
            {},
            "injection amount must be in [0, 2^62)",
        ),
        (
            g,
            ngc.ForwardingReplay(p, [(1, 2**62 - 1), (2, 1)], synthetic_ingress=[0, 1]),
            {},
            "injection total must be below 2^62",
        ),
        (
            g,
            ngc.ForwardingReplay(p, [], synthetic_ingress=[0, 0]),
            {},
            "synthetic_ingress must have distinct physical sources",
        ),
        (
            g,
            ngc.ForwardingReplay(p, [], synthetic_ingress=[2]),
            {},
            "synthetic_ingress must lead from the program head to a physical source",
        ),
        (
            g,
            ngc.ForwardingReplay(p, [], synthetic_ingress=[1]),
            {},
            "tunnel path does not start on a listed synthetic_ingress edge",
        ),
    ]:
        with pytest.raises(ValueError, match=f"^{re.escape(message)}$"):
            ngc.replay_forwarding(target, [row], **kw)
    with pytest.raises(TypeError, match="injection amount must be an integer"):
        ngc.ForwardingReplay(p, [(0, True)])
    with pytest.raises(
        ValueError, match="^capacities must have one amount per graph edge$"
    ):
        ngc.replay_forwarding(g, [None], capacities=[])
    with pytest.raises(
        TypeError, match="^replays must be a sequence of ForwardingReplay$"
    ):
        ngc.replay_forwarding(g, [None], capacities=[10])
    assert ngc.replay_forwarding(g, [base])[0].edge_flows == valid.edge_flows


@needs_hooks
def test_replay_allocation_failure_publishes_no_partial_result():
    import _netgraph_core as native

    g = graph(2, [(0, 1, 10)])
    p = tunnels(g, [0], [1], [(0, [0], 1)])
    rows = [ngc.ForwardingReplay(p, [(0, 2)])] * 2

    def replay():
        return ngc.replay_forwarding(g, rows)

    hit, allocations, _, _, _ = native._fail_native_allocation(replay, (), -1)
    assert not hit and allocations > 0
    for at in range(allocations):
        hit, _, value, error, _ = native._fail_native_allocation(replay, (), at)
        assert hit and value is None and isinstance(error, MemoryError), (at, error)
        assert [r.delivered for r in replay()] == [2, 2]

    # The final two Python allocations construct the checked result objects. Earlier
    # allocations can belong to pybind11 argument parsing or to the interpreter's freelists.
    hit, allocations, _, error = native._fail_python_allocation(replay, (), -1)
    assert not hit and error is None and allocations >= 2
    for at in range(allocations - 2, allocations):
        hit, _, value, error = native._fail_python_allocation(replay, (), at)
        assert hit and value is None and isinstance(error, MemoryError), (at, error)
        assert [r.delivered for r in replay()] == [2, 2]
