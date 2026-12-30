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
    [
        (14, 1, [10]),
        (24, 2, [10, 10]),
        (19, 3, [7, 6, 4]),
        (24, 8, [3] * 4 + [2] * 3 + [1]),
    ],
)
def test_a_share_that_does_not_fit_is_planned_smaller(demand, count, planned):
    g, edges = lines((10, 1), (10, 2))
    got, want = check(g, edges, [Pair(0, 1, demand, count)])
    assert [units for units, _ in laid(got.rows[0].program)] == planned
    assert want.planned(0) == sum(planned)


@pytest.mark.parametrize(
    ("capacity", "demands", "shares"),
    [
        (10, (10, 10), [5, 5]),
        (9, (10, 10), [5, 4]),
        (10, (30, 10), [8, 2]),
        (10, (10, 30), [3, 7]),
        (12, (4, 30, 30), [1, 6, 5]),
        (2, (5, 5, 5), [1, 1, 0]),
    ],
)
@pytest.mark.parametrize(("count", "up_to"), [(1, False), (4, False), (16, True)])
def test_a_full_link_is_shared_in_proportion(capacity, demands, shares, count, up_to):
    """The order decides only about the last unit of a share."""
    g, edges = lines((capacity, 1))
    pairs = [Pair(0, 1, demand, count, up_to) for demand in demands]
    got, want = check(g, edges, pairs)
    assert [want.planned(i) for i in range(len(pairs))] == shares
    assert [row.admitted for row in got.rows.values()] == shares


def test_a_share_goes_on_over_the_next_path():
    """Two demands of 8 over links of 10 and 6: together they fit, in either order."""
    g, edges = lines((10, 1), (6, 3))
    for count, planned in ((1, [8, 6]), (16, [8, 8])):
        _, want = check(g, edges, [Pair(0, 1, 8, count, count > 1)] * 2)
        assert [want.planned(i) for i in range(2)] == planned


def test_small_demands_fill_every_path():
    """A hundred claims of one unit on links of 50 and 30: whole units fill both links."""
    g, edges = lines((50, 1), (30, 2))
    pairs = [Pair(0, 1, 1, 1)] * 100
    _, want = check(g, edges, pairs)
    assert [want.planned(i) for i in range(100)] == [1] * 80 + [0] * 20


def choose(g, edges, pairs, singles, choices, service=None):
    """Claims with one set, and claims with several sets, over the sets of all pairs."""
    sets = {
        i: ngc.LspSet(
            pair.head,
            pair.tail,
            routing(g, pair),
            eligibility=g.eligibility(excluded_edges=sorted(pair.banned)),
        )
        for i, pair in enumerate(pairs)
    }
    claims = {}
    asked = [(units, [i]) for i, units in enumerate(singles)] + choices
    for c, (units, ranks) in enumerate(asked):
        claims[c] = ngc.Claim(
            pairs[ranks[0]].head,
            sorted({pairs[i].tail for i in ranks}),
            units,
            ngc.ShortestPaths(),
            lsp_sets={pairs[ranks[0]].head: ranks},
        )
    placed = ngc.place_priority(
        g, claims, lsp_sets=sets, service=service, outputs=SETUP
    )
    alone = ngc.place_lsp_sets(
        g, sets, dict(enumerate(singles)), plannable=service, choices=choices
    )
    return placed, alone


def test_a_choice_avoids_the_link_that_others_need():
    """A link of 10 leads to A and B, and C has a link of its own. The claim on any of the
    three goes half to C when the shared link is full."""
    g, edges = graph(5, [(0, 1, 10, 1), (1, 2, 99, 1), (1, 3, 99, 1), (0, 4, 10, 2)])
    pairs = [Pair(0, tail, 0, 4) for tail in (2, 3, 4)]
    placed, alone = choose(g, edges, pairs, [0, 0, 0], [(20, [0, 1, 2])])
    assert placed.rows[3].admitted == 20
    assert alone.divisions == ((5, 5, 10),)


def test_admission_keeps_the_share_of_a_claim_at_a_tail():
    """P may use A or B and Q only A. The sums at A alone would let P take 10 there."""
    g, edges = graph(3, [(0, 1, 12, 1), (0, 2, 12, 3)])
    pairs = [Pair(0, tail, 0, 1) for tail in (1, 2)]
    for first in (0, 1):
        sets = {i: ngc.LspSet(0, p.tail, routing(g, p)) for i, p in enumerate(pairs)}
        p = ngc.Claim(0, [1, 2], 12, ngc.ShortestPaths(), lsp_sets={0: [0, 1]})
        q = ngc.Claim(0, 1, 12, ngc.ShortestPaths(), lsp_sets={0: [0]})
        got = ngc.place_priority(g, {first: p, 1 - first: q}, lsp_sets=sets)
        assert (got.rows[first].admitted, got.rows[1 - first].admitted) == (12, 6)


def test_equal_tails_share_a_branch_equally():
    """T1 and "T2 or T3" ask 10 each over a common link of 10, in either order."""
    g, edges = graph(5, [(0, 1, 10, 1), (1, 2, 99, 1), (1, 3, 99, 1), (1, 4, 99, 1)])
    for tails in ((2, 3, 4), (4, 2, 3)):
        pairs = [Pair(0, tail, 0, 1) for tail in tails]
        placed, alone = choose(g, edges, pairs, [10, 0, 0], [(10, [1, 2])])
        assert [r.admitted for r in placed.rows.values()] == [5, 0, 0, 5]
        plans = [s.plan.total_planned_bandwidth for s in alone.sets.values()]
        assert plans == [5, 3, 2]
        # Under no admission control the head sends everything, in proportion to the plan.
        assert alone.divisions == ((6, 4),)


@pytest.mark.parametrize("offer", [5, 10**10, 10**12, 2**59 + 1])
@pytest.mark.parametrize("ranks", [[0, 1, 2], [2, 1, 0]])
def test_the_parts_of_an_offer_add_up(offer, ranks):
    """A third is no whole number. Equal tails differ by one unit at most, and nothing is added."""
    g, edges = graph(4, [(0, tail, offer, 1) for tail in (1, 2, 3)])
    pairs = [Pair(0, tail, 0, 1) for tail in (1, 2, 3)]
    placed, alone = choose(g, edges, pairs, [0, 0, 0], [(offer, ranks)])
    (row,) = alone.divisions
    assert sum(row) == offer
    assert max(row) - min(row) <= 1
    assert placed.rows[3].admitted == offer


@pytest.mark.parametrize("width", [4000, 5000, 10000])
def test_two_parts_that_are_almost_whole_make_no_third_unit(width):
    """The claim of 2 has a share of 5000/5001 at each tail, which is a whole unit but for less
    than 2^-12, and the sum of both is further from 2 than that."""
    g, edges = graph(3, [(0, 1, width, 1), (0, 2, width, 1)])
    pairs = [Pair(0, tail, 0, 1) for tail in (1, 2, 1, 2, 1, 2)]
    singles = [0, 0] + [width // 2] * 4
    placed, alone = choose(g, edges, pairs, singles, [(2, [0, 1])])
    assert alone.divisions == ((1, 1),)
    assert placed.rows[6].admitted == 2


def test_a_marked_tail_gets_nothing_while_others_have_room():
    """Without a share, the tunnel to the drained tail stays up."""
    g, edges = graph(3, [(0, 1, 5, 1), (0, 2, 5, 1)])
    pairs = [Pair(0, tail, 0, 1, marked=frozenset({0})) for tail in (1, 2)]
    for asked, division in ((5, (0, 5)), (8, (3, 5))):
        _, alone = choose(g, edges, pairs, [0, 0], [(asked, [0, 1])])
        assert alone.divisions == (division,)
        tunnels = [s.program.tunnels[0] for s in alone.sets.values()]
        assert [t.status for t in tunnels] == [ngc.TunnelStatus.UP] * 2


@pytest.mark.parametrize("start", range(0, 1000, 200))
def test_random_choices_match_the_reference(start):
    for seed in range(start, start + 200):
        rng = random.Random(seed)
        g, edges, pairs, service = drawn(rng)
        pairs = [p for p in pairs if oracle.simple_paths(edges, p)]
        singles = [p.demand if rng.random() < 0.6 else 0 for p in pairs]
        by_head = {}
        for i, pair in enumerate(pairs):
            by_head.setdefault(pair.head, []).append(i)
        choices = [
            (
                rng.randrange(0, 15),
                sorted(rng.sample(options, rng.randint(2, len(options)))),
            )
            for options in by_head.values()
            if len(options) > 1
            for _ in range(rng.randint(1, 2))
        ]
        if not choices:
            continue
        placed, alone = choose(g, edges, pairs, singles, choices, service)
        want = oracle.place(
            edges,
            service,
            [replace(p, demand=units) for p, units in zip(pairs, singles, strict=True)],
            choices,
        )
        for i in range(len(pairs)):
            assert laid(alone.sets[i].program) == expected(want, i), seed
        assert alone.plannable.tolist() == placed.plannable.tolist() == want.left, seed
        for (units, _), row in zip(choices, alone.divisions, strict=True):
            assert sum(row) == units, seed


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


def test_designs_are_checked():
    g, _ = graph(2, [(0, 1, 10, 1)])
    te = ngc.CentralizedTE(source_allocation=EQUAL, tunnel_count=ngc.TunnelCount(1))
    planned = {0: ngc.LspSet(0, 1, te)}
    with pytest.raises(ValueError, match="every LSP set needs a design"):
        ngc.place_lsp_sets(g, planned, {})
    with pytest.raises(ValueError, match="a design must name an LSP set"):
        ngc.place_lsp_sets(g, planned, {2: 1})
    with pytest.raises(
        ValueError, match=re.escape("design must be an integer in [0, 2^62)")
    ):
        ngc.place_lsp_sets(g, planned, {0: -1})
    own = {0: ngc.LspSet(0, 1, ngc.DistributedTE(ngc.TunnelCount(1)))}
    with pytest.raises(ValueError, match="only a set of CentralizedTE takes a design"):
        ngc.place_lsp_sets(g, own, {0: 1})


def test_choices_are_checked():
    g, _ = graph(3, [(0, 2, 10, 1), (1, 2, 10, 1)])
    te = ngc.CentralizedTE(source_allocation=EQUAL, tunnel_count=ngc.TunnelCount(1))

    def lay(choice, heads=0, design=0):
        sets = {4: ngc.LspSet(heads, 2, te)}
        return ngc.place_lsp_sets(g, sets, {4: design}, choices=[choice])

    assert lay((3, [4])).divisions == ((3,),)
    for choice, message in [
        ((3, []), "a choice needs an LSP set"),
        ((3, [5]), "a choice must name an LSP set"),
        ((3, [4, 4]), "a choice must name each LSP set once"),
    ]:
        with pytest.raises(ValueError, match=message):
            lay(choice)
    with pytest.raises(ValueError, match="need one head each"):
        lay((3, [4]), heads=[0, 1])
    with pytest.raises(ValueError, match="cannot stand beside choices"):
        lay((3, [4]), design=INF)
    with pytest.raises(TypeError, match=re.escape("pairs (offer, ranks)")):
        lay(3)


def test_laid_tunnels_are_shared_like_new_ones():
    """Claims get the same over the tunnels of a set and over the same ones pinned, if the plans
    had room for all. Pinned tunnels know nothing of the shares that others were laid for."""
    outputs = ngc.OutputOptions(edge_flows=True, program=True)
    compared = 0
    for seed in range(800):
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
        if any(
            p.total_planned_bandwidth < p.design_demand for p in new.lsp_plans.values()
        ):
            continue
        compared += 1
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
