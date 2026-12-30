"""Next-hop tie order is separate from cost-sorted EdgeIds."""

import pytest
from test_programs import dag

import netgraph_core as ngc

OUTPUTS = ngc.OutputOptions(edge_flows=True, by_source=True, program=True)


def graph(nodes, links, input_order):
    columns = zip(*(links[name] for name in input_order), strict=True)
    g = ngc.Graph(nodes, *columns, 1.0)
    ids = {input_order[pos]: e for e, pos in enumerate(g.input_positions())}
    return g, ids


def dense(ids, by_edge):
    return {link: by_edge[e] for link, e in ids.items()}


def sparse(ids, pairs):
    by_edge = dict(pairs)
    return {link: by_edge.get(e, 0) for link, e in ids.items()}


def install(g, targets, routing, admission, offer, *, sources=0, **kwargs):
    ledger = ngc.FlowLedger(g)
    cfg = ngc.FlowPolicyConfig(routing=routing, admission=admission)
    p = ngc.FlowPolicy(ledger, sources, targets, cfg, **kwargs)
    return p.replace(offer, outputs=OUTPUTS)


@pytest.mark.parametrize("kind", ["shortest", "dag", "routes"])
@pytest.mark.parametrize("admission", [ngc.Admission.LOSSLESS, ngc.Admission.LOSSY])
def test_downstream_zero_weight_keeps_the_upstream_split(kind, admission):
    links = {
        "sa": (0, 1, 10, 1),
        "sb": (0, 2, 10, 1),
        "at": (1, 3, 10, 1),
        "bt": (2, 3, 10, 1),
    }
    g, ids = graph(4, links, list(links))
    support = dag(g, ids.values())
    weights = [1] * 4
    weights[ids["bt"]] = 0
    options = dict(
        allocation=ngc.RouteAllocation.WEIGHTED,
        weight_basis=ngc.WeightBasis.EXPLICIT,
        edge_weights=weights,
    )
    if kind == "shortest":
        routing = ngc.ShortestPaths(**options)
    elif kind == "dag":
        routing = ngc.Pinned(
            ngc.ForwardingProgram.from_dag(g, 0, 3, support, **options)
        )
    else:
        routes = [ngc.RouteDefinition(0, support)]
        routing = ngc.Pinned(
            ngc.ForwardingProgram.from_routes(g, 0, 3, routes, **options)
        )

    result = install(g, 3, routing, admission, 8)
    lossy = admission == ngc.Admission.LOSSY
    expected = (
        {"sa": 4, "sb": 4, "at": 4, "bt": 0}
        if lossy
        else {
            "sa": 1,
            "sb": 0,
            "at": 1,
            "bt": 0,
        }
    )
    assert result.delivered == (4 if lossy else 1)
    assert result.source_drops == (4 if lossy else 0)
    assert result.call_source_drops == result.source_drops
    (source,) = result.by_source
    assert (source.source_drops, source.total_edge_drops) == (result.source_drops, 0)
    assert dense(ids, result.edge_flows) == expected

    (replay,) = ngc.replay_forwarding(
        g, [ngc.ForwardingReplay(result.program, [(0, 8)])]
    )
    # Replay groups losses outside edges in source_drops, including B's loss.
    assert replay.delivered == 4 and replay.source_drops == 4
    assert replay.edge_drops == ()
    assert sparse(ids, replay.edge_flows) == {"sa": 4, "sb": 4, "at": 4, "bt": 0}


@pytest.mark.parametrize("sources", [[0], [0, 1]])
def test_the_losses_of_every_call_add_up_to_what_it_sent(sources):
    """Router 3 has only a next hop of weight 0, and the edge behind router 4 is narrow, so a
    call loses units outside edges further along the route and on an edge."""
    links = {
        "s0x": (0, 2, 20, 1),
        "s1x": (1, 2, 20, 1),
        "xa": (2, 3, 20, 1),
        "xb": (2, 4, 20, 1),
        "at": (3, 5, 20, 1),
        "bt": (4, 5, 3, 1),
    }
    g, ids = graph(6, links, list(links))
    weights = [1] * len(links)
    weights[ids["at"]] = 0
    lossy = ngc.Admission.LOSSY
    shortest = ngc.ShortestPaths(
        allocation=ngc.RouteAllocation.WEIGHTED,
        weight_basis=ngc.WeightBasis.EXPLICIT,
        edge_weights=weights,
    )

    def policy(routing, ledger=None):
        cfg = ngc.FlowPolicyConfig(routing=routing, admission=lossy)
        return ngc.FlowPolicy(ledger or ngc.FlowLedger(g), sources, 5, cfg)

    def losses(r):
        return (
            r.call_delivered,
            r.call_source_drops,
            sum(n for _, n in r.call_edge_drops),
        )

    own = policy(shortest)
    first = own.place(10, outputs=OUTPUTS)
    pinned = policy(ngc.Pinned(first.program))
    # The second call reports only its own losses: the narrow edge is full by then.
    for r, again in (
        (first, own.place(6)),
        (pinned.place(10), pinned.place(6)),
    ):
        assert losses(r) == (3, 5, 2)
        assert losses(again) == (0, 3, 3)
        assert (again.source_drops, again.offered) == (8, 16)
    full = [own.evaluate(10), own.replace(10), own.forward(10), pinned.replace(10)]
    for mode in ngc.BatchMode.ORDERED, ngc.BatchMode.SIMULTANEOUS:
        ledger = ngc.FlowLedger(g)
        one = ngc.Replace(policy(shortest, ledger), 10)
        full += ngc.apply_actions(ledger, [one], mode=mode)
    assert [losses(r) for r in full] == [(3, 5, 2)] * len(full)


def test_pooled_source_rows_sum_epoch_losses_of_both_kinds():
    links = {
        "s0x": (0, 2, 20, 1),
        "s1x": (1, 2, 20, 1),
        "xa": (2, 3, 20, 1),
        "xb": (2, 4, 20, 1),
        "at": (3, 5, 2, 1),
        "bt": (4, 5, 20, 1),
    }
    g, ids = graph(6, links, list(links))
    weights = [1] * len(links)
    weights[ids["bt"]] = 0
    cfg = ngc.FlowPolicyConfig(
        routing=ngc.ShortestPaths(
            allocation=ngc.RouteAllocation.WEIGHTED,
            weight_basis=ngc.WeightBasis.EXPLICIT,
            edge_weights=weights,
        ),
        admission=ngc.Admission.LOSSY,
    )
    policy = ngc.FlowPolicy(ngc.FlowLedger(g), [0, 1], 5, cfg)
    policy.place(8)
    result = policy.place(8, outputs=OUTPUTS)
    rows = result.by_source
    assert (result.offered, result.delivered, result.source_drops) == (16, 2, 8)
    assert result.edge_drops == [(ids["at"], 6)]
    assert sum(row.source_drops for row in rows) == result.source_drops
    assert sum(row.total_edge_drops for row in rows) == 6
    for row, record in zip(rows, policy.records(), strict=True):
        assert row.total_edge_drops == sum(units for _, units in record.edge_drops)
        assert row.offered == row.delivered + row.source_drops + row.total_edge_drops


@pytest.mark.parametrize("kind", ["shortest", "dag", "routes"])
@pytest.mark.parametrize("all_zero", [False, True])
def test_priority_placement_distinguishes_path_refusal_from_capacity(kind, all_zero):
    links = {
        "sa": (0, 1, 10, 1),
        "sb": (0, 2, 10, 1),
        "at": (1, 3, 1, 1),
        "bt": (2, 3, 10, 1),
    }
    g, ids = graph(4, links, list(links))
    weights = [0 if all_zero else 1] * 4
    weights[ids["bt"]] = 0
    if not all_zero:
        weights[ids["sa"]] = 3
    options = dict(
        allocation=ngc.RouteAllocation.WEIGHTED,
        weight_basis=ngc.WeightBasis.EXPLICIT,
        edge_weights=weights,
    )
    support = dag(g, ids.values())
    if kind == "shortest":
        routing = ngc.ShortestPaths(**options)
    elif kind == "dag":
        routing = ngc.Pinned(
            ngc.ForwardingProgram.from_dag(g, 0, 3, support, **options)
        )
    else:
        routing = ngc.Pinned(
            ngc.ForwardingProgram.from_routes(
                g, 0, 3, [ngc.RouteDefinition(0, support)], **options
            )
        )
    result = ngc.place_priority(g, {0: ngc.Claim(0, 3, 8, routing)}).rows[0]
    assert (result.delivered, result.call_path_refused, result.unadmitted) == (
        (0, 8, 8) if all_zero else (1, 5, 7)
    )


def test_lossy_first_hop_experiment_includes_branch_with_downstream_zero_weight():
    links = {
        "sa": (0, 1, 10, 1),
        "sb": (0, 2, 10, 1),
        "at": (1, 3, 10, 1),
        "bt": (2, 3, 10, 1),
    }
    g, ids = graph(4, links, list(links))
    weights = [1] * 4
    weights[ids["bt"]] = 0
    cfg = ngc.FlowPolicyConfig(
        routing=ngc.ShortestPaths(
            allocation=ngc.RouteAllocation.WEIGHTED,
            weight_basis=ngc.WeightBasis.EXPLICIT,
            edge_weights=weights,
        ),
        admission=ngc.Admission.LOSSY,
    )
    policy = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 3, cfg)
    result = policy.place(float("inf"), outputs=OUTPUTS)
    assert (result.offered, result.delivered, result.source_drops) == (20, 10, 10)
    assert result.call_source_drops == 10
    assert dense(ids, result.edge_flows) == {"sa": 10, "sb": 10, "at": 10, "bt": 0}


def test_lossless_pinned_with_separate_entries_rejects_a_share_that_cannot_continue():
    links = {
        "sa": (0, 1, 10, 1),
        "sb": (0, 2, 10, 1),
        "at": (1, 3, 10, 1),
        "bt": (2, 3, 10, 1),
    }
    g, ids = graph(4, links, list(links))
    weights = [1] * 4
    weights[ids["bt"]] = 0
    program = ngc.ForwardingProgram.from_routes(
        g,
        0,
        3,
        [
            ngc.RouteDefinition(0, dag(g, ids.values())),
            ngc.RouteDefinition(0, dag(g, [ids["sa"], ids["at"]])),
        ],
        allocation=ngc.RouteAllocation.WEIGHTED,
        weight_basis=ngc.WeightBasis.EXPLICIT,
        edge_weights=weights,
    )
    result = install(g, 3, ngc.Pinned(program), ngc.Admission.LOSSLESS, 8)
    assert result.delivered == 2  # At 3 units the first entry sends one to B.
    assert dense(ids, result.edge_flows) == {"sa": 2, "sb": 0, "at": 2, "bt": 0}


@pytest.mark.parametrize("admission", [ngc.Admission.LOSSLESS, ngc.Admission.LOSSY])
@pytest.mark.parametrize("swap_metrics", [False, True])
@pytest.mark.parametrize("reverse_nodes", [False, True])
@pytest.mark.parametrize("reverse_links", [False, True])
def test_equal_cost_paths(admission, swap_metrics, reverse_nodes, reverse_links):
    # Map counted model addresses by numeric suffix, not by their lexical spelling.
    # Reversing the *node ranks* intentionally changes which peer wins. Link input
    # order only changes the winner among parallel members of the same peer.
    early, late = (2, 1) if reverse_nodes else (1, 2)  # x[2], x[10]
    x, y = (1, 2) if swap_metrics else (2, 1)
    links = {
        "early-a": (0, early, 10, x),
        "early-b": (0, early, 10, x),
        "late": (0, late, 10, y),
        "early-tail": (early, 3, 10, y),
        "late-tail": (late, 3, 10, x),
    }
    names = list(links)
    g, ids = graph(4, links, list(reversed(names)) if reverse_links else names)
    a, b = ("early-b", "early-a") if reverse_links else ("early-a", "early-b")
    slots = ["late", a, b] if reverse_nodes else [a, b, "late"]
    for offer in (1, 2, 3, 4):
        # The first three turns visit one slot each. The fourth revisits the first.
        assigned = slots[:offer] if offer <= 3 else [*slots, slots[0]]
        expected = {
            a: assigned.count(a),
            b: assigned.count(b),
            "late": assigned.count("late"),
        }
        expected["early-tail"] = expected[a] + expected[b]
        expected["late-tail"] = expected["late"]
        result = install(g, 3, ngc.ShortestPaths(), admission, offer)
        assert result.delivered == offer
        assert dense(ids, result.edge_flows) == expected
        (replay,) = ngc.replay_forwarding(
            g, [ngc.ForwardingReplay(result.program, [(0, offer)])]
        )
        assert replay.delivered == offer and replay.edge_drops == ()
        assert sparse(ids, replay.edge_flows) == expected


@pytest.mark.parametrize("admission", [ngc.Admission.LOSSLESS, ngc.Admission.LOSSY])
def test_weighted_quotient_tie_and_repair(admission):
    links = {
        "early-a": (0, 1, 10, 3),
        "early-b": (0, 1, 10, 2),
        "late": (0, 2, 10, 1),
        "early-tail": (1, 3, 10, 1),
        "late-tail": (2, 3, 10, 2),
    }
    # This supplied DAG can keep unequal metrics on parallel members. The complete
    # slot order is early-a, early-b, late, the reverse of the first-hop EdgeIds.
    # For weights 2/1/1 and offer 2, early-a wins at score 2 and again at score 1.
    g, ids = graph(4, links, list(links))
    basis = dag(g, ids.values())
    weights = [1] * 5
    weights[ids["early-a"]] = 2
    for program in (
        ngc.ForwardingProgram.from_dag(
            g,
            0,
            3,
            basis,
            allocation=ngc.RouteAllocation.WEIGHTED,
            weight_basis=ngc.WeightBasis.EXPLICIT,
            edge_weights=weights,
        ),
        ngc.ForwardingProgram.from_routes(
            g,
            0,
            3,
            [ngc.RouteDefinition(0, basis)],
            allocation=ngc.RouteAllocation.WEIGHTED,
            weight_basis=ngc.WeightBasis.EXPLICIT,
            edge_weights=weights,
        ),
    ):
        result = install(g, 3, ngc.Pinned(program), admission, 2)
        assert result.delivered == 2
        assert dense(ids, result.edge_flows) == dict(
            zip(links, (2, 0, 0, 2, 0), strict=True)
        )
        replay_row = ngc.ForwardingReplay(result.program, [(0, 2)])
        failure = g.eligibility(excluded_edges=[ids["early-a"]])
        (stale,) = ngc.replay_forwarding(g, [replay_row], down=failure)
        assert stale.delivered == 0
        assert sparse(ids, stale.edge_flows) == dict.fromkeys(links, 0)
        assert sparse(ids, stale.edge_drops) == dict(
            zip(links, (2, 0, 0, 0, 0), strict=True)
        )
        (repaired,) = ngc.replay_forwarding(
            g, [replay_row], down=failure, local_repair=[0]
        )
        assert repaired.delivered == 2 and repaired.edge_drops == ()
        assert sparse(ids, repaired.edge_flows) == dict(
            zip(links, (0, 1, 1, 1, 1), strict=True)
        )
        # Losing the earlier peer withdraws both of its first hops.
        (down_peer,) = ngc.replay_forwarding(
            g, [replay_row], down=g.eligibility(excluded_nodes=[1]), local_repair=[0]
        )
        assert down_peer.delivered == 2 and down_peer.edge_drops == ()
        assert sparse(ids, down_peer.edge_flows) == dict(
            zip(links, (0, 0, 2, 0, 2), strict=True)
        )


def test_joint_replay_uses_the_same_order_for_pooled_attribution():
    links = {
        "s0": (0, 2, 10, 1),
        "s1": (1, 2, 10, 1),
        "early": (2, 3, 10, 2),
        "late": (2, 4, 10, 1),
        "early-tail": (3, 5, 10, 1),
        "late-tail": (4, 5, 10, 2),
    }
    g, ids = graph(6, links, list(links))
    # Two equal pooled arrivals split once at node 2, one per path. The earlier
    # source owns the earlier member's share and loses it on a zero-capacity link.
    capacities = [10] * 6
    capacities[ids["early"]] = 0
    expected = dict(zip(links, (1, 1, 0, 1, 0, 1), strict=True))
    drops = dict(zip(links, (0, 0, 1, 0, 0, 0), strict=True))
    ledger = ngc.FlowLedger(g, capacities)
    cfg = ngc.FlowPolicyConfig(
        routing=ngc.ShortestPaths(), admission=ngc.Admission.LOSSY
    )
    policy = ngc.FlowPolicy(ledger, [0, 1], 5, cfg)
    (result,) = ngc.apply_actions(
        ledger,
        [ngc.Replace(policy, 2)],
        mode=ngc.BatchMode.SIMULTANEOUS,
        outputs=OUTPUTS,
    )
    assert result.delivered == 1
    assert dense(ids, result.edge_flows) == expected
    assert sparse(ids, result.call_edge_drops) == drops
    assert [(s.source, s.delivered, s.total_edge_drops) for s in result.by_source] == [
        (0, 0, 1),
        (1, 1, 0),
    ]
    (replay,) = ngc.replay_forwarding(
        g,
        [ngc.ForwardingReplay(result.program, [(0, 1), (1, 1)])],
        capacities=capacities,
    )
    assert (replay.delivered, replay.source_drops) == (1, 0)
    assert sparse(ids, replay.edge_flows) == expected
    assert sparse(ids, replay.edge_drops) == drops
    assert [(s.source, s.delivered, s.total_edge_drops) for s in replay.by_source] == [
        (0, 0, 1),
        (1, 1, 0),
    ]
