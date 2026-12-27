"""The tunnels of a controller: one per head and round on a common remainder, against an
independent reference that enumerates the paths."""

import random
import re
from dataclasses import replace

import pytest
import tunnel_round_oracle as oracle
from tunnel_round_oracle import INF, Pair

import netgraph_core as ngc

SETUP = ngc.OutputOptions(program=True, edge_flows=True)
EQUAL = ngc.SourceAllocation.EQUAL


def graph(n, rows):
    """The graph of (source, destination, capacity, cost) rows and its edges in EdgeId order."""
    g = ngc.Graph(n, *zip(*rows, strict=True), 1.0)
    edges = [rows[int(row)] for row in g.input_positions()]
    return g, edges


def lines(*rows):
    """Links from node 0 to node 1."""
    return graph(2, [(0, 1, capacity, cost) for capacity, cost in rows])


def routing(g, pair):
    return ngc.CentralizedTE(
        source_allocation=EQUAL,
        tunnel_count=ngc.TunnelCount(pair.count, up_to=pair.up_to),
        prefer_headroom=pair.headroom,
        last_resort=g.eligibility(excluded_edges=sorted(pair.marked))
        if pair.marked
        else None,
    )


def place(g, pairs, service=None):
    """One claim on an LSP set of its own for every pair."""
    sets, claims = {}, {}
    for i, pair in enumerate(pairs):
        mask = g.eligibility(excluded_edges=sorted(pair.banned))
        sets[i] = ngc.LspSet(pair.head, pair.tail, routing(g, pair), eligibility=mask)
        claims[i] = ngc.Claim(
            pair.head,
            pair.tail,
            pair.demand,
            ngc.ShortestPaths(),
            eligibility=mask,
            lsp_sets={pair.head: [i]},
        )
    return ngc.place_priority(g, claims, lsp_sets=sets, service=service, outputs=SETUP)


def laid(program):
    return [
        (t.planned_bandwidth, t.edges if t.status == ngc.TunnelStatus.UP else None)
        for t in program.tunnels
    ]


def expected(layout, i):
    return [(lsp.planned, lsp.path) for lsp in layout.lsps[i]]


def check_plan(edges, plan, pair, want, i):
    (head,) = plan.by_head
    up = [lsp for lsp in want.lsps[i] if lsp.path is not None]
    assert (head.head, head.design_demand) == (pair.head, pair.demand)
    assert (head.tunnel_count, head.tunnels_up) == (len(want.lsps[i]), len(up))
    assert head.bandwidth == plan.total_planned_bandwidth == want.planned(i)
    assert plan.total_tunnel_cost == sum(edges[e][3] for lsp in up for e in lsp.path)
    assert plan.headroom_penalty == (want.penalties[i] if pair.headroom else None)


def check(g, edges, pairs, service=None):
    """Both ways to lay the tunnels of a priority give those of the reference."""
    free = [row[2] for row in edges] if service is None else service
    want = oracle.place(edges, free, pairs)
    got = place(g, pairs, service)
    alone = ngc.place_lsp_sets(
        g,
        {
            i: ngc.LspSet(
                pair.head,
                pair.tail,
                routing(g, pair),
                eligibility=g.eligibility(excluded_edges=sorted(pair.banned)),
            )
            for i, pair in enumerate(pairs)
        },
        {i: pair.demand for i, pair in enumerate(pairs)},
        plannable=service,
    )
    for i, pair in enumerate(pairs):
        assert laid(got.rows[i].program) == expected(want, i)
        assert laid(alone.sets[i].program) == expected(want, i)
        check_plan(edges, got.lsp_plans[i], pair, want, i)
        check_plan(edges, alone.sets[i].plan, pair, want, i)
    assert got.plannable.tolist() == alone.plannable.tolist() == want.left
    return got, want


def test_pairs_of_one_priority_see_each_others_lsps():
    # Nodes: S1, S2, A, T, M. Eight LSPs of one unit for each of two pairs. The short path takes
    # ten units, and the longer one the other six.
    g, edges = graph(
        5, [(0, 2, 100, 1), (1, 2, 100, 1), (2, 3, 10, 1), (2, 4, 10, 5), (4, 3, 10, 5)]
    )
    got, _ = check(g, edges, [Pair(0, 3, 8, 8), Pair(1, 3, 8, 8)])
    assert [got.rows[i].admitted for i in range(2)] == [8, 8]
    assert got.service.tolist().count(0) == 1


def test_two_sets_share_what_is_left():
    # A direct link of ten and a detour of ten.
    g, edges = graph(3, [(0, 1, 10, 1), (0, 2, 10, 1), (2, 1, 10, 1)])
    got, _ = check(g, edges, [Pair(0, 1, 6, 1), Pair(0, 1, 8, 1)])
    assert [got.rows[i].admitted for i in range(2)] == [6, 8]


@pytest.mark.parametrize(
    ("demand", "count", "planned"),
    [(14, 1, [10]), (24, 2, [10, 10]), (19, 3, [7, 6, 4]), (24, 8, [3] * 6 + [1, 1])],
)
def test_a_share_that_does_not_fit_is_planned_smaller(demand, count, planned):
    g, edges = lines((10, 1), (10, 2))
    got, want = check(g, edges, [Pair(0, 1, demand, count)])
    assert [units for units, _ in laid(got.rows[0].program)] == planned
    assert want.planned(0) == sum(planned)


@pytest.mark.parametrize(
    ("capacities", "demand", "count"),
    [((3, 3), 6, 2), ((2, 2, 2), 6, 3), ((4, 4), 9, 2), ((6, 6), 6, 1)],
)
def test_the_count_grows_until_every_share_fits(capacities, demand, count):
    g, edges = lines(*((capacity, 1) for capacity in capacities))
    got, _ = check(g, edges, [Pair(0, 1, demand, 3, up_to=True)])
    assert len(got.rows[0].program.tunnels) == count


def test_the_count_of_a_neighbour_grows_when_it_is_in_the_way():
    # The first pair fits with one LSP, which leaves the second one short at its limit. With two
    # LSPs for both, everything fits.
    g, edges = lines((1, 1), (5, 2))
    pairs = [Pair(0, 1, 2, 2, up_to=True), Pair(0, 1, 4, 2, up_to=True)]
    got, _ = check(g, edges, pairs)
    assert [len(got.rows[i].program.tunnels) for i in range(2)] == [2, 2]
    assert [got.rows[i].admitted for i in range(2)] == [2, 4]


def test_headroom_takes_the_emptier_of_equal_paths():
    g, edges = lines((1, 1), (4, 1))
    for headroom, link in ((False, 0), (True, 1)):
        got, _ = check(g, edges, [Pair(0, 1, 1, 1, headroom=headroom)])
        assert laid(got.rows[0].program) == [(1, (link,))]


def test_a_demand_of_zero_is_laid_and_takes_nothing():
    g, edges = lines((4, 1), (4, 2))
    got, _ = check(g, edges, [Pair(0, 1, 0, 2), Pair(0, 1, 4, 1)])
    assert laid(got.rows[0].program) == [(0, (0,)), (0, (0,))]
    assert got.rows[1].admitted == 4


def test_a_pair_without_capacity_has_no_lsp():
    # The second LSP has no unit to carry and would find a path.
    g, edges = lines((0, 1))
    got, _ = check(g, edges, [Pair(0, 1, 1, 2)])
    assert laid(got.rows[0].program) == [(0, None), (0, None)]
    assert got.rows[0].admitted == 0


def drawn(rng, counted=6):
    n = rng.randrange(3, 6)
    rows = []
    for v in range(1, n):
        u = rng.randrange(v)
        rows.append((u, v, rng.randrange(0, 12), rng.randrange(1, 4)))
        rows.append((v, u, rng.randrange(0, 12), rng.randrange(1, 4)))
    for _ in range(rng.randrange(1, 6)):
        u, v = rng.sample(range(n), 2)
        rows.append((u, v, rng.randrange(0, 12), rng.randrange(1, 4)))
    g, edges = graph(n, rows)
    links = range(len(edges))
    headroom, marks = rng.random() < 0.5, rng.random() < 0.3
    pairs = [
        Pair(
            *rng.sample(range(n), 2),
            demand=rng.randrange(0, 15),
            count=rng.randrange(1, counted),
            up_to=rng.random() < 0.6,
            headroom=headroom and rng.random() < 0.7,
            banned=frozenset(e for e in links if rng.random() < 0.1),
        )
        for _ in range(rng.randrange(1, 5))
    ]
    if marks:
        marked = frozenset(e for e in links if rng.random() < 0.3)
        for pair in pairs:
            pair.marked = marked
    service = [rng.randrange(0, row[2] + 1) for row in edges]
    return g, edges, pairs, service


@pytest.mark.parametrize("start", range(0, 2000, 200))
def test_random_priorities_match_the_reference(start):
    for seed in range(start, start + 200):
        g, edges, pairs, service = drawn(random.Random(seed))
        pairs = [
            p for p in pairs if oracle.simple_paths(edges, p)
        ]  # a set needs a route
        try:
            check(g, edges, pairs, service)
        except AssertionError as error:
            raise AssertionError(f"seed {seed}") from error


def test_an_unlimited_design_takes_the_widest_paths():
    g, edges = lines((10, 1), (4, 2), (6, 3))
    for count in (1, 2, 3, 4):
        pair = Pair(0, 1, INF, count)
        policy = ngc.FlowPolicyConfig(routing=routing(g, pair))
        got = ngc.FlowPolicy(ngc.FlowLedger(g), 0, 1, policy).evaluate(
            INF, outputs=SETUP
        )
        want = oracle.place(edges, [row[2] for row in edges], [pair])
        assert laid(got.program) == expected(want, 0)


@pytest.mark.parametrize("start", range(0, 400, 100))
def test_the_heads_of_one_policy_take_turns(start):
    for seed in range(start, start + 100):
        rng = random.Random(seed)
        g, edges, (first, *_), service = drawn(rng)
        first.demand = rng.randrange(0, 25)
        others = [node for node in range(g.num_nodes()) if node != first.tail]
        heads = sorted(rng.sample(others, rng.randrange(1, len(others) + 1)))
        heads = [h for h in heads if oracle.simple_paths(edges, replace(first, head=h))]
        if not heads:
            continue
        pairs = [
            replace(
                first,
                head=head,
                demand=first.demand // len(heads) + (i < first.demand % len(heads)),
            )
            for i, head in enumerate(heads)
        ]
        want = oracle.place(edges, service, pairs)
        got = ngc.FlowPolicy(
            ngc.FlowLedger(g, service),
            heads,
            first.tail,
            ngc.FlowPolicyConfig(
                routing=routing(g, first), admission=ngc.Admission.LOSSY
            ),
            g.eligibility(excluded_edges=sorted(first.banned)),
        ).evaluate(first.demand, outputs=SETUP)
        for i, head in enumerate(heads):
            mine = [t for t in got.program.tunnels if t.head == head]
            assert [t.entry_id for t in mine] == [
                j * len(heads) + i for j in range(len(mine))
            ], seed
            assert [(t.planned_bandwidth, t.edges) for t in mine] == expected(
                want, i
            ), seed
        assert [h.bandwidth for h in got.plan.by_head] == [
            want.planned(i) for i in range(len(heads))
        ]


def test_what_a_plan_leaves_is_not_what_traffic_leaves():
    # The tunnels carry what is admitted, which can be less than their plan and more than one of
    # them was planned with. The next priority plans on the remainder of the plan.
    g, _ = lines((10, 1), (4, 2))
    pair = Pair(0, 1, 14, 2)
    got = place(g, [pair])
    assert laid(got.rows[0].program) == [(7, (0,)), (4, (1,))]
    assert got.rows[0].admitted == 9
    assert (got.service.tolist(), got.plannable.tolist()) == ([5, 0], [3, 0])
    after = ngc.place_priority(
        g,
        {0: ngc.Claim(0, 1, 6, ngc.ShortestPaths(), lsp_sets={0: [0]})},
        lsp_sets={0: ngc.LspSet(0, 1, routing(g, Pair(0, 1, 6, 1)))},
        service=got.service,
        plannable=got.plannable,
        outputs=SETUP,
    )
    assert laid(after.rows[0].program) == [(3, (0,))]
    assert after.rows[0].admitted == 5


def claimed(designs=None):
    """Two sets on one link of 10, for the claims 8 and 2, and their plans."""
    g, _ = graph(4, [(0, 1, 10, 1), (1, 2, 9, 1), (1, 3, 9, 1)])
    te = ngc.CentralizedTE(source_allocation=EQUAL, tunnel_count=ngc.TunnelCount(1))
    result = ngc.place_priority(
        g,
        {
            i: ngc.Claim(0, i + 2, offer, ngc.ShortestPaths(), lsp_sets={0: [i]})
            for i, offer in enumerate((8, 2))
        },
        lsp_sets={i: ngc.LspSet(0, i + 2, te) for i in range(2)},
        outputs=ngc.OutputOptions(program=True),
        **({} if designs is None else {"designs": designs}),
    )
    return [
        (p.design_demand, p.total_planned_bandwidth)
        for p in dict(result.lsp_plans).values()
    ]


def test_a_design_replaces_the_sum_of_the_offers():
    assert claimed() == claimed({}) == [(8, 8), (2, 2)]
    assert claimed({0: 3}) == [(3, 3), (2, 2)]
    # Set 0 takes all that is left, and set 1 gets the rest.
    assert claimed({0: float("inf")}) == [(float("inf"), 9), (2, 1)]


def test_designs_are_checked():
    with pytest.raises(ValueError, match="a design must name an LSP set"):
        claimed({2: 1})
    with pytest.raises(
        ValueError, match=re.escape("design must be an integer in [0, 2^62)")
    ):
        claimed({0: -1})
    g, _ = graph(2, [(0, 1, 10, 1)])
    own = {0: ngc.LspSet(0, 1, ngc.DistributedTE(ngc.TunnelCount(1)))}
    with pytest.raises(ValueError, match="only a set of CentralizedTE takes a design"):
        ngc.place_priority(g, {}, lsp_sets=own, designs={0: 1})
    planned = {
        0: ngc.LspSet(
            0,
            1,
            ngc.CentralizedTE(source_allocation=EQUAL, tunnel_count=ngc.TunnelCount(1)),
        )
    }
    with pytest.raises(ValueError, match="every LSP set needs a design"):
        ngc.place_lsp_sets(g, planned, {})


def test_laid_tunnels_are_shared_like_new_ones():
    """Claims get the same over the tunnels of a set and over the same ones pinned."""
    outputs = ngc.OutputOptions(edge_flows=True, program=True)
    for seed in range(300):
        rng = random.Random(seed)
        nodes = rng.randint(3, 5)
        links = [
            (*rng.sample(range(nodes), 2), rng.randint(0, 9), rng.randint(1, 3))
            for _ in range(rng.randint(nodes, 10))
        ]
        g, _ = graph(nodes, links)
        ends = [rng.sample(range(nodes), 2) for _ in range(rng.randint(1, 3))]
        planned = {
            i: ngc.LspSet(
                *pair,
                ngc.CentralizedTE(
                    source_allocation=EQUAL,
                    tunnel_count=ngc.TunnelCount(rng.randint(1, 4)),
                ),
            )
            for i, pair in enumerate(ends)
        }
        members = [i for i in planned for _ in range(rng.randint(1, 3))]
        claims = {
            c: ngc.Claim(
                *ends[i],
                rng.randint(0, 7),
                ngc.ShortestPaths(),
                lsp_sets={ends[i][0]: [i]},
            )
            for c, i in enumerate(members)
        }
        down = g.eligibility(excluded_edges=[rng.randrange(len(links))])
        heads = [head for head, _ in ends] if rng.random() < 0.5 else []

        def outcome(sets, g=g, claims=claims, down=down, heads=heads):
            got = ngc.place_priority(g, claims, lsp_sets=sets, outputs=outputs)
            after = ngc.replay_forwarding(g, got, down=down, switchover=heads)
            return got, (
                [
                    (r.admitted, r.termination, r.edge_flows.tolist(), r.program)
                    for r in got.rows.values()
                ],
                got.plannable.tolist(),
                [(r.edge_flows, r.edge_drops, r.delivered) for r in after],
            )

        new, expected = outcome(planned)
        pinned = {
            i: ngc.LspSet(*pair, ngc.Pinned(new.lsp_programs[i]))
            for i, pair in enumerate(ends)
        }
        laid_before, got = outcome(pinned)
        assert got == expected, seed
        assert (
            not laid_before.lsp_plans and new.lsp_programs == laid_before.lsp_programs
        )


@pytest.mark.parametrize(
    ("weights", "message"),
    [((1, 2), "must have equal weights"), ((1, 0), "must have equal weights")],
)
def test_laid_tunnels_need_equal_weights(weights, message):
    g, _ = graph(2, [(0, 1, 5, 1), (0, 1, 5, 2)])
    routes = [
        ngc.RouteDefinition(0, ngc.Path(g, ((edge,),)), weight=weight)
        for edge, weight in zip(range(2), weights, strict=True)
    ]
    program = ngc.ForwardingProgram.from_routes(g, 0, 1, routes)
    claim = ngc.Claim(0, 1, 2, ngc.ShortestPaths(), lsp_sets={0: [0]})
    with pytest.raises(ValueError, match=message):
        ngc.place_priority(
            g, {0: claim}, lsp_sets={0: ngc.LspSet(0, 1, ngc.Pinned(program))}
        )
