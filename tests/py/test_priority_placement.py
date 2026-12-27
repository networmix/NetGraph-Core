"""Public priority and replay, with an independent literal residual-turn oracle."""

import random

import pytest
from helpers import plain as plain_result
from priority_oracle import Pool, place
from test_programs import path, tunnels

import netgraph_core as core


def graph(n, edges):
    g = core.Graph(n, *zip(*(row[:4] for row in edges), strict=True), 1.0)
    inverse = {int(p): e for e, p in enumerate(g.input_positions())}
    return g, inverse


def as_input(g, amounts):
    return [
        int(amounts[e])
        for e in sorted(range(g.num_edges()), key=lambda e: int(g.input_positions()[e]))
    ]


@pytest.mark.parametrize(
    "routing",
    [
        core.CentralizedTE(source_allocation=core.SourceAllocation.OPTIMIZED),
        core.ShortestPaths(allocation=core.RouteAllocation.OPTIMIZED),
    ],
)
@pytest.mark.parametrize("zero_offer", [False, True])
def test_free_turn_debits_parallel_link(routing, zero_offer):
    g, _ = graph(2, [(0, 1, 1, 1), (0, 1, 2, 1)])
    claims = {9: core.Claim(0, 1, 2, routing), 4: core.Claim(0, 1, 2, routing)}
    if zero_offer:
        te = core.CentralizedTE(source_allocation=core.SourceAllocation.OPTIMIZED)
        claims[12] = core.Claim(0, 1, 0, te)
    p = core.place_priority(g, claims, outputs=core.OutputOptions(edge_flows=True))
    assert [r.admitted for r in p.rows.values()] == (
        [2, 1, 0] if zero_offer else [2, 1]
    )
    assert [as_input(g, p.rows[i].edge_flows) for i in [4, 9]] == [[1, 1], [0, 1]]
    assert as_input(g, p.service) == [0, 0]


def controller_claim(g, ids, src, dst, ask, allowed):
    te = core.CentralizedTE(source_allocation=core.SourceAllocation.OPTIMIZED)
    mask = g.eligibility(excluded_edges=[ids[e] for e in ids if e not in allowed])
    return core.Claim(src, dst, ask, te, eligibility=mask)


def assert_turn_rows(g, placement, asks, loads):
    assert [r.admitted for r in placement.rows.values()] == asks
    assert [as_input(g, r.edge_flows) for r in placement.rows.values()] == loads


@pytest.mark.parametrize("start", range(0, 1000, 50))
def test_free_parallel_random_matches_literal_turns_and_routed_twin(start):
    pairs = [(u, v) for u in range(5) for v in range(5) if u != v]
    opts = core.OutputOptions(edge_flows=True)
    for seed in range(start, start + 50):
        rng = random.Random(seed)
        links = rng.sample(pairs, 8)
        links.extend(rng.choices(links, k=3))
        rng.shuffle(links)
        # Distinct signed path costs isolate turn order from path tie-breaking.
        costs = rng.sample([3**i for i in range(len(links))], len(links))
        edges = [
            (*p, rng.randrange(1, 7), cost, False)
            for p, cost in zip(links, costs, strict=True)
        ]
        g, ids = graph(5, edges)
        given = []
        claims = {}
        for i, (src, dst) in enumerate(rng.choices(pairs, k=6)):
            allowed = {e for e in ids if rng.randrange(8) != 0}
            ask = rng.randrange(1, 13)
            given.append((src, dst, ask, allowed, None))
            claims[i] = controller_claim(g, ids, src, dst, ask, allowed)
        asks, loads, _ = place(edges, given)
        try:
            p = core.place_priority(g, claims, outputs=opts)
            assert_turn_rows(g, p, asks, loads)
            twin = {
                **claims,
                len(claims): core.Claim(0, 1, 0, core.ShortestPaths()),
            }
            q = core.place_priority(g, twin, outputs=opts)
            assert_turn_rows(g, q, [*asks, 0], [*loads, [0] * len(edges)])
            assert q.service.tolist() == p.service.tolist()
        except (AssertionError, RuntimeError) as exc:
            raise AssertionError(f"parallel controller seed {seed}") from exc


@pytest.mark.parametrize("start", range(0, 150, 25))
def test_mixed_random_matches_literal_turns_after_release(start):
    opts = core.OutputOptions(edge_flows=True)
    for seed in range(start, start + 25):
        rng = random.Random(seed)
        # A can route around the middle link by cancelling its earlier flow.
        # The positive pinned claim also consumes service on a parallel link.
        edges = [
            (u, v, rng.randrange(4, 13), cost, False)
            for u, v, cost in [(0, 1, 1), (1, 2, 2), (2, 3, 4), (1, 3, 16), (0, 2, 32)]
        ]
        edges.append((1, 2, rng.randrange(1, 5), 64, False))
        g, ids = graph(4, edges)
        allowed = set(ids)
        pin = len(edges) - 1
        program = core.ForwardingProgram.from_routes(
            g, [1], [2], [core.RouteDefinition(1, path(g, [ids[pin]]))]
        )
        given = [
            (0, 3, rng.randrange(8, 25), allowed, None),
            (1, 2, rng.randrange(3, 14), allowed, None),
            (1, 2, rng.randrange(1, 4), {pin}, pin),
        ]
        rng.shuffle(given)
        claims = {
            i: (
                controller_claim(g, ids, src, dst, ask, mask)
                if fixed is None
                else core.Claim(src, dst, ask, core.Pinned(program))
            )
            for i, (src, dst, ask, mask, fixed) in enumerate(given)
        }
        asks, loads, _ = place(edges, given)
        try:
            actual = core.place_priority(g, claims, outputs=opts)
            assert_turn_rows(g, actual, asks, loads)
        except (AssertionError, RuntimeError) as exc:
            raise AssertionError(f"mixed controller seed {seed}") from exc


@pytest.mark.parametrize("seed", range(80))
def test_priority_matches_literal_turns(seed):
    rng = random.Random(seed)
    n = 5
    pairs = [(u, v) for u in range(n) for v in range(n) if u != v]
    edges = [
        (*p, rng.randrange(1, 5), rng.randrange(1, 8), rng.randrange(6) == 0)
        for p in rng.sample(pairs, 9)
    ]
    g, ids = graph(n, edges)
    claims = {}
    given = []
    for i, (src, dst) in enumerate(rng.sample(pairs, 4)):
        ask = rng.randrange(8)
        allowed = {e for e in range(len(edges)) if (rng.randrange(8) != 0)}
        fixed = (
            next((e for e in allowed if edges[e][:2] == (src, dst)), None)
            if seed % 2
            else None
        )
        if fixed is not None:
            program = core.ForwardingProgram.from_routes(
                g, [src], [dst], [core.RouteDefinition(src, path(g, [ids[fixed]]))]
            )
            routing = core.Pinned(program)
        else:
            routing = core.CentralizedTE(
                source_allocation=core.SourceAllocation.OPTIMIZED,
                last_resort=g.eligibility(
                    excluded_edges=[ids[e] for e, info in enumerate(edges) if info[4]]
                ),
            )
        mask = g.eligibility(
            excluded_edges=[ids[e] for e in range(len(edges)) if e not in allowed]
        )
        claims[2 * i] = core.Claim([src], [dst], ask, routing, eligibility=mask)
        given.append((src, dst, ask, allowed, fixed))

    opts = core.OutputOptions(
        program=True, by_source=True, edge_flows=True, residual=True
    )
    p = core.place_priority(g, dict(reversed(list(claims.items()))), outputs=opts)
    asks, loads, curves = place(edges, given)
    assert list(p.rows) == list(claims)
    expected_spare = [e[2] - sum(row[j] for row in loads) for j, e in enumerate(edges)]
    assert as_input(g, p.service) == expected_spare
    assert as_input(g, p.reservable) == [e[2] for e in edges]
    for i, r in enumerate(p.rows.values()):
        assert (r.admitted, r.delivered, r.call_delivered) == (asks[i],) * 3
        assert r.call_undelivered == given[i][2] - asks[i]
        assert as_input(g, r.edge_flows) == loads[i]
        assert as_input(g, r.residual) == expected_spare
        assert r.by_source[0].delivered == asks[i]
        if given[i][-1] is None:
            assert r.marginal_cost_curve == curves[i]
            assert r.total_cost == sum(
                n * e[3] for n, e in zip(loads[i], edges, strict=True)
            )
            assert r.total_cost == sum(
                cost * units for cost, units in r.marginal_cost_curve
            )
    plain = core.place_priority(g, claims)
    assert [r.admitted for r in plain.rows.values()] == asks
    assert plain.service.tolist() == p.service.tolist()


@pytest.mark.parametrize("reserving", [True, False])
def test_shared_lsp_replay_uses_idle_original_slot(reserving):
    g, ids = graph(2, [(0, 1, 1, 1), (0, 1, 1, 2), (0, 1, 1, 3)])
    route = (
        core.DistributedTE(core.TunnelCount(3), min_unreserved_bandwidth=1)
        if reserving
        else core.CentralizedTE(
            source_allocation=core.SourceAllocation.EQUAL,
            tunnel_count=core.TunnelCount(3),
        )
    )
    sets = {0: core.LspSet(0, 1, route)}
    claim = core.Claim(0, 1, 1, core.ShortestPaths(), lsp_sets={0: [0]})
    idle = core.Claim(0, 1, 0, core.ShortestPaths(), lsp_sets={0: [0]})
    p = core.place_priority(
        g,
        {7: claim, 3: claim, 9: idle},
        lsp_sets=sets,
        outputs=core.OutputOptions(program=True),
    )
    reserved = [0, 0, 1] if reserving else [1, 1, 1]
    assert p.reservable.tolist() == reserved
    programs = [row.program for row in p.rows.values()]
    program = programs[0]
    assert program is not None and all(other is program for other in programs)
    # The third tunnel has no unit to carry. T1 finds the link that is left, and T2 the cheapest.
    ways = [0, 1, 2 if reserving else 0]
    assert [t.edges for t in program.tunnels] == [(ids[i],) for i in ways]
    assert [t.weight for t in program.tunnels] == [1, 1, 1]
    assert [t.reserved_bandwidth for t in program.tunnels] == (
        [1, 1, 0] if reserving else [0, 0, 0]
    )
    for row in p.rows.values():
        assert row.plan is not None
        assert row.plan.design_demand == 2
        assert row.plan.total_reserved_bandwidth == (2 if reserving else 0)
    result = core.replay_forwarding(
        g, p, down=g.eligibility(excluded_edges=[ids[0]]), switchover=[0]
    )
    if reserving:
        assert [r.delivered for r in result] == [1, 1, 0]
        assert [r.edge_flows for r in result] == [((ids[1], 1),), ((ids[2], 1),), ()]
        assert [r.edge_drops for r in result] == [(), (), ()]
    else:
        # Only the second tunnel is left, and its link has one unit.
        assert [r.delivered for r in result] == [1, 0, 0]
        assert [r.edge_drops for r in result] == [(), ((ids[1], 1),), ()]
    assert [r.source_drops for r in result] == [0, 0, 0]
    assert p.reservable.tolist() == reserved


@pytest.mark.parametrize("reserving", [True, False])
@pytest.mark.parametrize("offers", [(1, 3), (3, 1), (2, 5, 4), (0, 3, 1, 1)])
def test_claims_share_a_set_in_one_sequence_of_units(reserving, offers):
    """Unit x of all claims together takes tunnel x mod n of the n that are left."""
    width = 3
    room = -(-sum(offers) // width)
    # T2 lays every tunnel on the cheapest link with room, so each link holds one share.
    rooms = [
        room if reserving else sum(offers) // width + (k < sum(offers) % width)
        for k in range(width)
    ]
    g, ids = graph(2, [(0, 1, rooms[k], 1 + k) for k in range(width)])
    count = core.TunnelCount(width)
    route = (
        core.DistributedTE(count, min_unreserved_bandwidth=room)
        if reserving
        else core.CentralizedTE(
            source_allocation=core.SourceAllocation.EQUAL, tunnel_count=count
        )
    )
    claims = {
        rank: core.Claim(0, 1, offer, core.ShortestPaths(), lsp_sets={0: [0]})
        for rank, offer in enumerate(offers)
    }
    p = core.place_priority(
        g,
        claims,
        lsp_sets={0: core.LspSet(0, 1, route)},
        outputs=core.OutputOptions(program=True),
    )

    def expected(tunnels):
        owners = [rank for rank, offer in enumerate(offers) for _ in range(offer)]
        rows = [[0] * width for _ in offers]
        for unit, rank in enumerate(owners):
            rows[rank][tunnels[unit % len(tunnels)]] += 1
        return rows

    def units(row):
        return [int(t.assigned) for t in row.by_tunnel]

    assert [t.edges for t in p.rows[0].program.tunnels] == [(e,) for e in ids]
    assert [r.admitted for r in p.rows.values()] == list(offers)
    assert [units(r) for r in p.rows.values()] == expected([0, 1, 2])
    assert [units(r) for r in core.replay_forwarding(g, p)] == expected([0, 1, 2])
    for gone, left in ((0, [1, 2]), (1, [0, 2]), (2, [0, 1])):
        down = g.eligibility(excluded_edges=[ids[gone]])
        # A head that does not react loses what it sends into the broken tunnel.
        lost = core.replay_forwarding(g, p, down=down)
        assert [r.delivered for r in lost] == [
            sum(row) - row[gone] for row in expected([0, 1, 2])
        ]
        moved = core.replay_forwarding(g, p, down=down, switchover=[0])
        assert [units(r) for r in moved] == expected(left)


@pytest.mark.parametrize(
    ("source_rule", "weights"),
    [
        (core.SourceAllocation.OPTIMIZED, None),
        (core.SourceAllocation.EQUAL, (1, 1)),
        (core.SourceAllocation.WEIGHTED, (1, 3)),
    ],
)
def test_pooled_controllers_match_literal_turns(source_rule, weights):
    edges = [(0, 2, 1, 1, False), (1, 2, 4, 2, False)]
    g, _ = graph(3, edges)
    source_weights = (
        (*weights, 0)
        if weights is not None and source_rule == core.SourceAllocation.WEIGHTED
        else None
    )
    routing = core.CentralizedTE(
        source_allocation=source_rule, source_weights=source_weights
    )
    claims = {0: core.Claim([0, 1], 2, 4, routing)}
    p = core.place_priority(
        g, claims, outputs=core.OutputOptions(program=True, edge_flows=True)
    )
    expected, loads, _ = place(edges, [(Pool((0, 1), weights), 2, 4, {0, 1}, None)])
    assert [r.delivered for r in p.rows.values()] == expected
    assert p.rows[0].edge_flows.tolist() == loads[0]
    assert core.replay_forwarding(g, p)[0].delivered == expected[0]


def test_replay_does_not_infer_weights_from_equal_healthy_assignments():
    g, ids = graph(2, [(0, 1, 5, 1), (0, 1, 5, 1)])
    for weights, expected in (((3, 1), 1), ((1, 0), 0)):
        program = core.ForwardingProgram.from_routes(
            g,
            [0],
            [1],
            [
                core.RouteDefinition(0, path(g, [ids[i]]), weight=weight)
                for i, weight in enumerate(weights)
            ],
        )
        claim = core.Claim(0, 1, 1, core.Pinned(program))
        p = core.place_priority(
            g, {0: claim}, outputs=core.OutputOptions(program=True, edge_flows=True)
        )
        assert p.rows[0].edge_flows.tolist() == [1, 0]
        (row,) = core.replay_forwarding(
            g, p, down=g.eligibility(excluded_edges=[ids[0]]), switchover=[0]
        )
        assert (row.delivered, row.source_drops) == (expected, 1 - expected)
        assert row.edge_drops == ()
        assert row.edge_flows == (((ids[1], 1),) if expected else ())


def test_priority_budgets_and_capture_are_independent():
    g, _ = graph(2, [(0, 1, 5, 1)])
    empty = core.place_priority(g, {}, service=[2], reservable=[4])
    assert not empty.rows
    assert empty.service.tolist() == [2] and empty.reservable.tolist() == [4]
    with pytest.raises(TypeError):
        empty.rows[0] = None
    with pytest.raises(ValueError, match="not captured"):
        core.replay_forwarding(g, empty)
    captured = core.place_priority(g, {}, outputs=core.OutputOptions(program=True))
    assert core.replay_forwarding(g, captured) == ()
    other, _ = graph(2, [(0, 1, 5, 1)])
    with pytest.raises(ValueError, match="another graph"):
        core.replay_forwarding(other, captured)


@pytest.mark.parametrize("capacities", [[], [6, 6]], ids=["empty", "too-long"])
def test_priority_replay_checks_capture_before_options(capacities):
    g, _ = graph(2, [(0, 1, 6, 1)])
    other, _ = graph(2, [(0, 1, 6, 1)])
    claims = {0: core.Claim(0, 1, 3, core.ShortestPaths())}
    captured = core.place_priority(g, claims, outputs=core.OutputOptions(program=True))
    uncaptured = core.place_priority(g, claims)
    for target, priority, down, message in [
        (other, captured, g.eligibility(), "priority belongs to another graph"),
        (other, uncaptured, g.eligibility(), "priority belongs to another graph"),
        (g, uncaptured, other.eligibility(), "priority was not captured"),
    ]:
        with pytest.raises(ValueError) as error:
            core.replay_forwarding(target, priority, down=down, capacities=capacities)
        assert str(error.value) == message


@pytest.mark.parametrize("capacities", [[], [6, 6]], ids=["empty", "too-long"])
def test_priority_replay_checks_device_options_before_capacity_length(capacities):
    g, _ = graph(2, [(0, 1, 6, 1)])
    other, _ = graph(2, [(0, 1, 6, 1)])
    captured = core.place_priority(g, {}, outputs=core.OutputOptions(program=True))
    for down, repair, switch, message in [
        (other.eligibility(), [2], [-1], "down belongs to another graph"),
        (g.eligibility(), [2], [-1], "local_repair: node 2 out of node range [0, 2)"),
        (g.eligibility(), [0], [-1], "switchover: node -1 out of node range [0, 2)"),
    ]:
        with pytest.raises(ValueError) as error:
            core.replay_forwarding(
                g,
                captured,
                down=down,
                local_repair=repair,
                switchover=switch,
                capacities=capacities,
            )
        assert str(error.value) == message


def test_priority_replay_converts_python_options_before_engine_validation():
    g, _ = graph(2, [(0, 1, 6, 1)])
    other, _ = graph(2, [(0, 1, 6, 1)])
    uncaptured = core.place_priority(g, {})
    with pytest.raises(TypeError) as error:
        core.replay_forwarding(other, uncaptured, local_repair=[True], capacities=[])
    assert str(error.value) == "local_repair[0] must be an integer (got bool)"
    with pytest.raises(TypeError) as error:
        core.replay_forwarding(other, uncaptured, capacities=[2.5])
    assert str(error.value) == "capacities[0] must be an integer (got float)"
    with pytest.raises(ValueError) as error:
        core.replay_forwarding(g, uncaptured, capacities=[2**63])
    assert str(error.value) == "capacities[0] is out of integer range"


def test_priority_replay_capacity_values_and_retry():
    g, _ = graph(2, [(0, 1, 6, 1)])
    claims = {0: core.Claim(0, 1, 3, core.ShortestPaths())}
    captured = core.place_priority(g, claims, outputs=core.OutputOptions(program=True))
    length = "capacities must have one amount per graph edge"
    bounds = "capacities[0] is outside [0, installed capacity]"
    for limits, message in [
        ([], length),
        ([-1, 7], length),
        ([-1], bounds),
        ([7], bounds),
    ]:
        with pytest.raises(ValueError) as error:
            core.replay_forwarding(g, captured, capacities=limits)
        assert str(error.value) == message

    for options, delivered in [
        ({}, 3),
        ({"capacities": None}, 3),
        ({"capacities": [2]}, 2),
        ({"capacities": [0]}, 0),
    ]:
        (row,) = core.replay_forwarding(g, captured, **options)
        lost = 3 - delivered
        assert (row.delivered, row.source_drops, row.by_tunnel) == (delivered, 0, ())
        assert row.edge_flows == (((0, delivered),) if delivered else ())
        assert row.edge_drops == (((0, lost),) if lost else ())
        (source,) = row.by_source
        assert (source.source, source.offered, source.admitted) == (0, 3, 3)
        assert (source.delivered, source.source_drops, source.total_edge_drops) == (
            delivered,
            0,
            lost,
        )


def test_priority_replay_accepts_empty_capacities_on_a_graph_without_edges():
    g = core.Graph(2, [], [], [], [], 1.0)
    captured = core.place_priority(g, {}, outputs=core.OutputOptions(program=True))
    assert core.replay_forwarding(g, captured, capacities=None) == ()
    assert core.replay_forwarding(g, captured, capacities=[]) == ()
    with pytest.raises(ValueError) as error:
        core.replay_forwarding(g, captured, capacities=[0])
    assert str(error.value) == "capacities must have one amount per graph edge"


def test_contended_through_tail_replay_refusal():
    g, ids = graph(4, [(0, 2, 1, 1), (0, 1, 2, 1), (1, 2, 2, 1), (2, 3, 2, 1)])
    routing = core.DistributedTE(core.TunnelCount(1))
    sets = {
        0: core.LspSet(
            0, 2, routing, eligibility=g.eligibility(excluded_edges=[ids[1]])
        ),
        1: core.LspSet(
            0, 3, routing, eligibility=g.eligibility(excluded_edges=[ids[0]])
        ),
    }
    claim = core.Claim(
        0,
        [2, 3],
        2,
        core.CentralizedTE(source_allocation=core.SourceAllocation.OPTIMIZED),
        lsp_sets={0: [0, 1]},
    )
    ordinary = core.Claim(1, 3, 1, core.ShortestPaths())
    p = core.place_priority(
        g,
        {7: claim, 43: ordinary},
        lsp_sets=sets,
        outputs=core.OutputOptions(program=True),
    )
    assert [r.delivered for r in p.rows.values()] == [2, 1]
    mesh = p.rows[7]
    program = mesh.program
    assert program is not None and mesh.plan is None
    assert [(t.entry_id, t.edges) for t in program.tunnels] == [
        (0, (ids[0],)),
        (1, (ids[1], ids[2], ids[3])),
    ]
    assert [t.entry_id for t in mesh.by_tunnel] == [0, 1]
    assert list(p.lsp_plans) == [0, 1]
    assert [t.design_demand for t in p.lsp_plans.values()] == [2, 2]
    assert [t.total_reserved_bandwidth for t in p.lsp_plans.values()] == [1, 1]
    assert [r.delivered for r in core.replay_forwarding(g, p)] == [2, 1]
    capacities = g.edge_capacity_units().copy()
    capacities[ids[2]] = 1
    with pytest.raises(core.ContendedThroughTailError) as error:
        core.replay_forwarding(g, p, capacities=capacities)
    assert error.value.edge == ids[2]
    assert error.value.claims == (7, 43)


@pytest.mark.parametrize("reserving", [True, False])
def test_two_path_mesh_publication(reserving):
    g, ids = graph(2, [(0, 1, 6, 1), (0, 1, 4, 3)])
    route = (
        core.DistributedTE(core.TunnelCount(2))
        if reserving
        else core.CentralizedTE(
            source_allocation=core.SourceAllocation.EQUAL,
            tunnel_count=core.TunnelCount(2),
            prefer_headroom=True,
        )
    )
    claims = {4: core.Claim(0, 1, 12, route, lsp_sets={0: [17]})}
    sets = {17: core.LspSet(0, 1, route)}
    plain, captured = [
        core.place_priority(
            g,
            claims,
            lsp_sets=sets,
            outputs=core.OutputOptions(
                program=capture, by_source=True, edge_flows=True, edge_reservations=True
            ),
        )
        for capture in (False, True)
    ]
    assert not plain.lsp_plans and not plain.lsp_programs
    assert plain.rows[4].program is plain.rows[4].plan is None
    with pytest.raises(ValueError, match="not captured"):
        core.replay_forwarding(g, plain)
    before, after = map(plain_result, (plain, captured))
    for result in (before, after):
        del result["lsp_plans"], result["lsp_programs"]
        del result["rows"][4]["program"], result["rows"][4]["plan"]
    assert before == after
    for p in (plain, captured):
        row = p.rows[4]
        assert (row.requested, row.admitted, row.delivered, row.unadmitted) == (
            12,
            9,
            9,
            3,
        )
        assert row.by_source is not None
        assert [(s.source, s.admitted, s.delivered) for s in row.by_source] == [
            (0, 9, 9)
        ]
        assert [
            (t.entry_id, t.head, t.assigned, t.delivered) for t in row.by_tunnel
        ] == [(0, 0, 5, 5), (1, 0, 4, 4)]
        assert all(t.status == core.TunnelStatus.UP for t in row.by_tunnel)
        assert as_input(g, row.edge_flows) == [5, 4]
        assert as_input(g, row.edge_reservations) == ([5, 4] if reserving else [0, 0])
        assert as_input(g, p.service) == [1, 0]
        assert as_input(g, p.reservable) == ([1, 0] if reserving else [6, 4])

    row = captured.rows[4]
    program, plan = row.program, row.plan
    assert program is not None and plan is not None
    assert list(captured.lsp_plans) == [17]
    with pytest.raises(TypeError):
        captured.lsp_plans[17] = plan
    for p in (plan, captured.lsp_plans[17]):
        assert p.design_demand == 12
        (head,) = p.by_head
        assert (head.head, head.design_demand, head.tunnel_count) == (0, 12, 2)
        assert (head.tunnels_up, head.bandwidth) == (2, 9 if reserving else 10)
        assert p.total_reserved_bandwidth == (9 if reserving else 0)
        if reserving:
            assert p.total_planned_bandwidth is None
            assert p.max_lossless_offer is None
        else:
            # A share of 6 fits the first link only, so the second tunnel is planned with 4.
            assert p.total_planned_bandwidth == 10
            assert p.total_tunnel_cost == 4
            assert p.headroom_penalty == 2 << 32
            assert p.max_lossless_offer == 9
    for i, t in enumerate(program.tunnels):
        assert (t.entry_id, t.head, t.local_index, t.destination, t.path_cost) == (
            i,
            0,
            i,
            1,
            (1, 3)[i],
        )
        assert t.edges == (ids[i],)
        assert (t.status, t.weight) == (core.TunnelStatus.UP, 1)
        assert t.planned_bandwidth == (0 if reserving else (6, 4)[i])
        assert (
            t.requested_bandwidth
            == t.reserved_bandwidth
            == ((5, 4)[i] if reserving else 0)
        )
    (healthy,) = core.replay_forwarding(g, captured)
    assert healthy.delivered == plain.rows[4].delivered
    assert dict(healthy.edge_flows) == {ids[0]: 5, ids[1]: 4}
    down = g.eligibility(excluded_edges=[ids[0]])
    (failed,) = core.replay_forwarding(g, captured, down=down, switchover=[0])
    assert failed.delivered == 4
    assert failed.edge_flows == ((ids[1], 4),)

    minimal = core.place_priority(
        g, claims, lsp_sets=sets, outputs=core.OutputOptions(program=True)
    )
    (again,) = core.replay_forwarding(g, minimal, down=down, switchover=[0])
    assert (again.delivered, again.edge_flows) == (failed.delivered, failed.edge_flows)


@pytest.mark.parametrize("count", [3, 5])
@pytest.mark.parametrize("reserving", [True, False])
def test_mesh_plan_wide_design(count, reserving):
    g, _ = graph(3, [(0, 2, 5, 1), (1, 2, 5, 1)])
    route = (
        core.DistributedTE(core.TunnelCount(1))
        if reserving
        else core.CentralizedTE(
            source_allocation=core.SourceAllocation.EQUAL,
            tunnel_count=core.TunnelCount(1),
        )
    )
    sets = {0: core.LspSet([0, 1], 2, route)}
    offer = (1 << 62) - 1
    claim = core.Claim([0, 1], 2, offer, route, lsp_sets={0: [0], 1: [0]})
    claims = dict.fromkeys(range(count), claim)
    plain = core.place_priority(g, claims, lsp_sets=sets)
    p = core.place_priority(
        g, claims, lsp_sets=sets, outputs=core.OutputOptions(program=True)
    )
    assert [r.admitted for r in p.rows.values()] == [
        r.admitted for r in plain.rows.values()
    ]
    total = offer * count
    for plan in [p.lsp_plans[0], p.rows[0].plan]:
        assert plan.design_demand == total
        assert [(h.head, h.design_demand) for h in plan.by_head] == [
            (0, (total + 1) // 2),
            (1, total // 2),
        ]


@pytest.mark.parametrize("offer", [0, 3])
def test_t2_publication_keeps_the_slot_of_a_head_without_capacity(offer):
    g, ids = graph(3, [(0, 2, 5, 1), (1, 2, 5, 3)])
    route = core.CentralizedTE(
        source_allocation=core.SourceAllocation.EQUAL, tunnel_count=core.TunnelCount(1)
    )
    optimized = core.CentralizedTE(source_allocation=core.SourceAllocation.OPTIMIZED)
    claims = {0: core.Claim([0, 1], 2, offer, optimized, lsp_sets={0: [5], 1: [5]})}
    service = [0] * g.num_edges()
    service[ids[1]] = 5
    p = core.place_priority(
        g,
        claims,
        lsp_sets={5: core.LspSet([0, 1], 2, route)},
        service=service,
        outputs=core.OutputOptions(program=True),
    )
    row = p.rows[0]
    assert row.admitted == offer
    assert row.program is not None and row.plan is not None
    # The tunnel of head 0 is down, but one without demand finds a path without capacity.
    up = offer == 0
    assert [
        (t.entry_id, t.head, t.edges, t.planned_bandwidth) for t in row.program.tunnels
    ] == [(0, 0, (ids[0],) if up else None, 0), (1, 1, (ids[1],), offer // 2)]
    assert [
        (h.head, h.design_demand, h.tunnels_up, h.bandwidth) for h in row.plan.by_head
    ] == [(0, (offer + 1) // 2, int(up), 0), (1, offer // 2, 1, offer // 2)]
    assert [(t.entry_id, t.delivered) for t in row.by_tunnel] == [(0, 0), (1, offer)]
    # The set itself injects equally, and head 0 carries nothing.
    assert row.plan.max_lossless_offer == 0
    assert core.replay_forwarding(g, p)[0].delivered == offer


def test_t1_publication_keeps_down_slot_and_owns_program():
    g, ids = graph(2, [(0, 1, 1, 1)])
    route = core.DistributedTE(core.TunnelCount(2), min_unreserved_bandwidth=1)
    p = core.place_priority(
        g,
        {4: core.Claim(0, 1, 2, route, lsp_sets={0: [17]})},
        lsp_sets={17: core.LspSet(0, 1, route)},
        outputs=core.OutputOptions(program=True),
    )
    program = p.rows[4].program
    plan = p.lsp_plans[17]
    del p
    assert program is not None
    up, down = program.tunnels
    assert (up.status, up.edges, up.weight, up.reserved_bandwidth) == (
        core.TunnelStatus.UP,
        (ids[0],),
        1,
        1,
    )
    assert (down.status, down.edges, down.weight, down.reserved_bandwidth) == (
        core.TunnelStatus.INSUFFICIENT_BANDWIDTH,
        None,
        0,
        0,
    )
    assert (plan.design_demand, plan.total_reserved_bandwidth) == (2, 1)


def test_controller_paths_follow_next_node_then_input_position():
    # The cheaper first hop leads to node 2. At node 1 both paths
    # compete for the first parallel link. Their pairing affects replay.
    g, ids = graph(
        4,
        [
            (0, 3, 3, 3),
            (0, 2, 2, 1),
            (0, 1, 1, 2),
            (1, 3, 1, 1),
            (2, 1, 2, 3),
            (1, 3, 4, 1),
        ],
    )
    te = core.CentralizedTE(source_allocation=core.SourceAllocation.OPTIMIZED)
    outputs = core.OutputOptions(program=True, edge_flows=True)
    opts = core.EvaluationOptions(
        core.FlowPolicyConfig(routing=te), offer=5, outputs=outputs
    )
    for row in (
        core.evaluate_demand(g, 0, 3, opts),
        core.place_priority(g, {0: core.Claim(0, 3, 5, te)}, outputs=outputs).rows[0],
    ):
        assert as_input(g, row.edge_flows) == [3, 1, 1, 1, 1, 1]
        assert [(t.edges, t.weight) for t in row.program.tunnels] == [
            ((ids[2], ids[3]), 1),
            ((ids[1], ids[4], ids[5]), 1),
            ((ids[0],), 3),
        ]
        (failed,) = core.replay_forwarding(
            g,
            [core.ForwardingReplay(row.program, [(0, 5)])],
            down=g.eligibility(excluded_edges=[ids[0]]),
            switchover=[0],
        )
        assert failed.delivered == 3


@pytest.mark.parametrize("capture", [False, True])
@pytest.mark.parametrize("ingress", [[1], [0, 0], [0, 2], [3]])
def test_pinned_ingress_checked_before_placement(capture, ingress):
    g, _ = graph(4, [(0, 1, 6, 1), (0, 2, 6, 1), (1, 3, 6, 1)])
    pinned = core.Pinned(tunnels(g, [0], [3], [(0, [0, 2], 1)]))
    claim = core.Claim(0, 3, 6, pinned, synthetic_ingress=ingress)
    with pytest.raises(ValueError, match="synthetic_ingress"):
        core.place_priority(g, {0: claim}, outputs=core.OutputOptions(program=capture))


def test_shared_sets_compete_for_the_first_unit_of_each_round():
    """Only one of two sets alternates links. A failed turn leaves its slot to the next claim."""
    g, ids = graph(2, [(0, 1, 10, 1), (0, 1, 10, 1)])

    def pinned(*links):
        routes = [core.RouteDefinition(0, core.Path(g, ((ids[i],),))) for i in links]
        program = core.ForwardingProgram.from_routes(g, 0, 1, routes)
        return core.LspSet(0, 1, core.Pinned(program))

    sets = {7: pinned(0, 1), 9: pinned(0)}
    # The first trial exceeds even a signed 64-bit total.
    claims = {
        i: core.Claim(0, 1, (1 << 62) - 1, core.ShortestPaths(), lsp_sets={0: [s]})
        for i, s in enumerate((7, 7, 9))
    }
    for room, expected in [
        ([4, 10], [2, 2, 2]),
        ([5, 10], [3, 3, 2]),
        ([3, 0], [1, 0, 2]),
    ]:
        result = core.place_priority(
            g,
            claims,
            lsp_sets=sets,
            service=[room[int(i)] for i in g.input_positions()],
            outputs=core.OutputOptions(program=True, edge_flows=True),
        )
        assert [r.admitted for r in result.rows.values()] == expected
        assert [r.delivered for r in core.replay_forwarding(g, result)] == expected
        assert as_input(g, result.service) == [0, room[1] - sum(expected[:2]) // 2]


def test_cut_off_head_gets_nothing_while_other_claims_share_their_set():
    g, ids = graph(3, [(0, 2, 5, 1), (1, 2, 5, 1)])
    route = core.CentralizedTE(
        source_allocation=core.SourceAllocation.EQUAL, tunnel_count=core.TunnelCount(2)
    )
    sets = {
        0: core.LspSet(0, 2, route),
        1: core.LspSet(1, 2, route, eligibility=g.eligibility(excluded_edges=[ids[1]])),
    }
    claims = {
        i: core.Claim(head, 2, 5, route, lsp_sets={head: [head]})
        for i, head in enumerate((0, 1, 0))
    }
    result = core.place_priority(
        g, claims, lsp_sets=sets, outputs=core.OutputOptions(program=True)
    )
    assert result.rows[1].termination == core.Termination.NO_ROUTE
    assert [r.admitted for r in result.rows.values()] == [3, 0, 2]
    assert as_input(g, result.service) == [0, 5]
    assert [r.delivered for r in core.replay_forwarding(g, result)] == [3, 0, 2]


def test_same_grant_can_choose_another_tail():
    """The first unit prefers the second tail. The next one fits only on the first."""
    g, _ = graph(3, [(0, 1, 2, 3), (0, 2, 1, 1)])
    route = core.CentralizedTE(
        source_allocation=core.SourceAllocation.EQUAL, tunnel_count=core.TunnelCount(1)
    )
    sets = {i: core.LspSet(0, i, route) for i in [1, 2]}
    for offer, expected in [(1, [0, 1]), (2, [1, 1])]:
        claim = core.Claim(0, [1, 2], offer, route, lsp_sets={0: [1, 2]})
        result = core.place_priority(
            g, {0: claim}, lsp_sets=sets, outputs=core.OutputOptions(edge_flows=True)
        )
        assert as_input(g, result.rows[0].edge_flows) == expected
