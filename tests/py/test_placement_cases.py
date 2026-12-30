"""Lossy controller placements compared with independent single-case calls."""

import random

import numpy as np
import pytest
from private_hooks import HOOKS, needs_hooks

import netgraph_core as ngc

FIELDS = {
    "costs",
    "loads",
    "index",
    "fullest",
    "tunnels",
    "paths",
    "failures",
    "values",
    "totals",
    "drops",
    "kept",
}


def policy(count=1, grow=False, headroom=False):
    return ngc.CentralizedTE(
        source_allocation=ngc.SourceAllocation.EQUAL,
        tunnel_count=ngc.TunnelCount(count, up_to=grow),
        prefer_headroom=headroom,
    )


def sets(g, ends, count=1, grow=False, headroom=False):
    return [ngc.LspSet(a, b, policy(count, grow, headroom)) for a, b in ends]


def batch(g, priorities, changes=((), (), (), (), ()), controls=(0,), loads=None, **kw):
    return ngc.place_cases(
        g,
        priorities,
        (controls, *changes),
        order=list(range(g.num_edges())),
        loads=loads,
        paths=True,
        **kw,
    )


def read(result, case, control=0):
    return [
        result.values[result.index[control, j] if i == -2 else i].tolist()
        for j, i in enumerate(result.index[case])
    ]


def test_same_component_is_solved_once_and_unchanged_tunnel_follows_control():
    import _netgraph_core as ext

    # The cut only removes a more expensive parallel edge in the first part.
    g = ngc.Graph(4, [0, 0, 2], [1, 1, 3], [9] * 3, [1, 2, 1], 1.0)
    pairs = sets(g, [(0, 1), (2, 3)])
    if HOOKS:
        ext._take_lsp_counts()
    out = ngc.place_cases(
        g,
        [(pairs, [0, 0, 3, 1, 0, 5])],
        ([0, 0], (), [1, 1], (), (), ()),
        order=[0, 1, 2],
    )
    assert read(out, 1)[0] == [3, 5]
    # Two healthy components and one changed component. A whole-graph
    # fallback would solve twice, missing local reuse would solve four times.
    if HOOKS:
        assert ext._take_lsp_counts() == (3, 1)


def test_up_to_scores_disconnected_components_together():
    capacities = [8, 4, 4, 8, 1, 4]
    g = ngc.Graph(4, [0] * 3 + [2] * 3, [1] * 3 + [3] * 3, capacities, [1] * 6, 1.0)
    pairs = sets(g, [(0, 1), (2, 3)], 4, True)
    planned = [
        batch(g, [(chosen, rows)]).tunnels[:, 3]
        for chosen, rows in (
            (pairs[:1], [0, 0, 14]),
            (pairs[1:], [0, 0, 17]),
            (pairs, [0, 0, 14, 1, 1, 17]),
        )
    ]
    assert [sum(units) for units in planned] == [14, 12, 25]


def test_shortage_can_drop_marks_in_another_component():
    g = ngc.Graph(4, [0, 0, 2, 2], [1, 1, 3, 3], [1] * 4, [1, 2, 1, 2], 1.0)
    pairs = sets(g, [(0, 1), (2, 3)])
    pairs.append(
        ngc.LspSet(2, 3, policy(), eligibility=g.eligibility(excluded_edges=[2]))
    )
    marked = ((), (), [0, 0, 0, 2], (), ())
    a = batch(g, [(pairs[:1], [0, 0, 1])], marked)
    ab = batch(g, [(pairs, [0, 0, 1, 1, 0, 1, 2, 0, 1])], marked)
    assert a.paths.ravel().tolist() == [1]
    assert ab.paths.ravel().tolist() == [0, 2, 3]


def test_full_columns_scope_ties_partial_capacity_and_excused_end():
    g = ngc.Graph(2, [0], [1], [6], [1], 1.0)
    p = [(sets(g, [(0, 1)], 2), [0, 0, 3, 0, 1, 5])]
    # Baseline loss 2. Cases 1 and 2 tie at 4. Case 3 loses its endpoint.
    # Case 4 is another control. Case 5 has zero weight and loses everything.
    out = batch(
        g,
        p,
        ([3, 1], [5, 0], (), [3, 1], [1, 0, 4, 2, 0, 4]),
        [0, 0, 0, 0, 4, 4],
        ([1, 0, 0, 0, 1, 0], [0] * 6, [1, 1, 1, 1, 1, 0]),
    )
    assert out.kept.ravel().tolist() == [1, 1, 1, 0, 1, 0]
    assert out.index[4].min() >= 0
    assert out.index[1, 1] == -2
    assert out.fullest.tolist() == [
        [0, 6, 6, 0],
        [0, 4, 4, 0],
        [0, 4, 4, 0],
        [-1, 0, 0, 0],
        [0, 6, 6, 0],
        [-1, 0, 0, 0],
    ]
    assert read(out, 3) == [[0, 0], [3, 5], [0, 0], [3, 5]]
    assert read(out, 5, 4) == [[0, 0], [3, 5], [0, 0], [0, 0]]
    assert out.totals[11].tolist() == [3, -1, 0, 0, 0, 0, 8]
    for i, cap in [(0, 6), (1, 4), (2, 4), (4, 6)]:
        assert sum(n for c, _, _, n in out.loads if c == i) == cap
    assert not out.values.flags.writeable


@pytest.mark.parametrize("seed", range(16))
def test_each_failure_matches_single_calls(seed):
    rng = random.Random(seed)
    n = 5
    ends = [(i, (i + 1) % n) for i in range(n)] + [
        tuple(rng.sample(range(n), 2)) for _ in range(9)
    ]
    g = ngc.Graph(
        n,
        *zip(*ends, strict=True),
        [rng.randrange(1, 11) for _ in ends],
        [rng.randrange(1, 4) for _ in ends],
        1.0,
    )
    pairs = [(i, (i + 2) % n) for i in range(n)]
    lsps = sets(g, pairs, 3, bool(seed & 1), bool(seed & 2))
    asks = [rng.randrange(14) for _ in pairs]
    changes = [x for e in range(len(ends)) for x in (e + 1, e)]
    jobs = len(ends) + 1
    result = batch(
        g,
        [(lsps, [v for i, a in enumerate(asks) for v in (i, 0, a)])],
        ((), changes, (), (), ()),
        [0] * jobs,
        ([1] * jobs, [0] * jobs, [0] * jobs),
    )
    for k in range(jobs):
        mask = g.eligibility(excluded_edges=[k - 1] if k else [])
        laid = ngc.place_lsp_sets(
            g,
            {
                i: ngc.LspSet(
                    h, t, policy(3, bool(seed & 1), bool(seed & 2)), eligibility=mask
                )
                for i, (h, t) in enumerate(pairs)
            },
            dict(enumerate(asks)),
        )
        replays, owners = [], []
        for i, (h, t) in enumerate(pairs):
            slots = laid.sets[i].program.tunnels
            actual = [r for r in result.tunnels if r[0] == k and r[2] == i]
            assert [
                (
                    r[3],
                    None if r[5] < 0 else tuple(result.paths[r[4] : r[4] + r[5], 0]),
                )
                for r in actual
            ] == [(slot.planned_bandwidth, slot.edges) for slot in slots]
            live = [s.edges for s in slots if s.edges]
            if not live or not asks[i]:
                continue
            routes = []
            for j, path in enumerate(live):
                sent = len(range(j, asks[i], len(live)))
                if sent:
                    routes.append(
                        ngc.RouteDefinition(
                            h, ngc.Path(g, [[e] for e in path]), weight=sent
                        )
                    )
            prog = ngc.ForwardingProgram.from_routes(g, [h], [t], routes)
            replays.append(ngc.ForwardingReplay(prog, [(h, asks[i])]))
            owners.append(i)
        delivered, source, edge = [0] * n, asks.copy(), [0] * n
        loads = {}
        for i, d in zip(
            owners,
            ngc.replay_forwarding(g, replays, down=mask, local_repair=list(range(n))),
            strict=True,
        ):
            delivered[i] = d.delivered
            source[i] = d.source_drops
            edge[i] = sum(v for _, v in d.edge_drops)
            for e, v in d.edge_flows:
                loads[e] = loads.get(e, 0) + v
        assert read(result, k) == [delivered, source, edge, [0] * n]
        assert {e: v for c, _, e, v in result.loads if c == k} == loads


def test_input_validation():
    g = ngc.Graph(2, [0], [1], [10], [1], 1.0)
    p = [(sets(g, [(0, 1)]), [0, 0, 1])]
    for changes in [
        ([1, 0], (), (), (), ()),
        ((), [-1, 1], (), (), ()),
        ((), (), [0, 1], (), ()),
        ((), (), (), (), [0, 0, 11]),
    ]:
        with pytest.raises(ValueError):
            batch(g, p, changes)
    with pytest.raises(ValueError):
        batch(g, p, controls=[1])
    with pytest.raises((TypeError, ValueError)):
        batch(g, p, controls=np.asarray([True]))


def test_threads_publish_in_order_across_windows():
    g = ngc.Graph(2, [0, 0], [1, 1], [6, 4], [1, 2], 1.0)
    pairs = sets(g, [(0, 1)], 3)
    p = [(pairs, [0, 0, 9, 0, 1, 7])]
    n = 43
    changes = ((), [x for i in range(1, n) for x in (i, i % 2)], (), (), ())
    selectors = ([1] + [0] * (n - 1), [i % 3 for i in range(n)], [1] * n)

    def place(workers):
        return batch(g, p, changes, [0] * n, selectors, workers=workers)

    baseline = place(1)
    for count in (2, 7):
        result = place(count)
        assert isinstance(result, ngc.CaseColumns)
        for name in FIELDS:
            np.testing.assert_equal(getattr(result, name), getattr(baseline, name))
    for count in (0, -1, True, 1.5):
        with pytest.raises((TypeError, ValueError)):
            place(count)


def test_zero_share_must_not_reuse_a_cut_edge():
    g = ngc.Graph(2, [0, 0], [1, 1], [9, 9], [1, 2], 1.0)
    # A share of zero has no capacity test, but still needs a living edge.
    p = [(sets(g, [(0, 1)], 3), [0, 0, 1])]
    result = batch(g, p, ((), [1, 0], (), (), ()), [0, 0])
    assert result.paths[:, 0].tolist() == [0, 0, 0, 1, 1, 1]


@pytest.mark.parametrize("seed", range(24))
def test_later_priority_with_changed_planning_capacity(seed):
    rng = random.Random(seed)
    n = 6
    edges = [(i, (i + 1) % n) for i in range(n)] + [
        tuple(rng.sample(range(n), 2)) for _ in range(10)
    ]
    g = ngc.Graph(
        n,
        *zip(*edges, strict=True),
        [rng.randrange(1, 17) for _ in edges],
        [rng.randint(1, 4) for _ in edges],
        1.0,
    )
    p = []
    for k in range(3):
        pairs = [tuple(rng.sample(range(n), 2)) for _ in range(5)]
        p.append(
            (
                sets(g, pairs, 4, False, k == 1 and seed % 2 == 0),
                [v for i in range(5) for v in (i, k, rng.randint(0, 15))],
            )
        )
    cuts = [x for i in range(len(edges)) for x in (i + 1, i)]
    multi = batch(g, p, ((), cuts, (), (), ()), [0] * (len(edges) + 1))
    for e in range(len(edges)):
        cold = batch(g, p, ((), [0, e], (), (), ()))
        assert read(multi, e + 1) == read(cold, 0)

        def plans(result, i):
            return [
                (k, s, w, n, result.paths[off : off + max(0, n), 0].tolist())
                for case, k, s, w, off, n in result.tunnels
                if case == i
            ]

        assert plans(multi, e + 1) == plans(cold, 0)


def test_two_failing_components_keep_the_same_first_diagnostic():
    # Two independent directed rings. The second ring's rows come first.
    g = ngc.Graph(
        14,
        list(range(14)),
        [1, 2, 3, 4, 5, 6, 0, 8, 9, 10, 11, 12, 13, 7],
        [7, 8, 4, 8, 2, 4, 3] * 2,
        [1] * 14,
        1.0,
    )
    pairs = [
        (h + b, t + b) for b in (7, 0) for h, t in [(4, 5), (2, 0), (0, 5), (5, 3)]
    ]
    p = [
        (sets(g, pairs), [x for i, n in enumerate([1, 4, 0, 6] * 2) for x in (i, 0, n)])
    ]
    cases = ([0] * 4, [], [1, 0, 2, 7, 3, 0, 3, 7], [], [], [])

    def place(paths):
        return ngc.place_cases(g, p, cases, order=list(range(14)), paths=paths)

    whole = place(True)
    assert whole.failures[0][2:] == ([2, 4, 5, 6], "round-limit")
    assert whole.failures[1][2:] == ([9, 11, 12, 13], "round-limit")
    assert 3 not in whole.failures
    split = place(False)
    assert split.failures == whole.failures
    # Failed controls have no readings. A later successful case must
    # supply all its columns even though its study control failed.
    assert split.index[:3].tolist() == [[-1] * 4] * 3
    assert (split.index[3] >= 0).all()
    assert split.totals[:, 0].tolist() == [3, 3]


@pytest.mark.parametrize("seed", range(8))
def test_unique_local_failures_match_whole_graph(seed):
    rng = random.Random(seed)
    n = 12
    edges = [(i, i // 4 * 4 + (i + 1) % 4) for i in range(n)]
    g = ngc.Graph(
        n,
        *zip(*edges, strict=True),
        [rng.randrange(2, 12) for _ in edges],
        [1] * n,
        1.0,
    )
    p = []
    for _ in range(2):
        pairs = [(i, i // 4 * 4 + (i + 2) % 4) for i in range(n)]
        rng.shuffle(pairs)
        p.append(
            (
                sets(g, pairs, 3),
                [x for i in range(n) for x in (i, i % 3, rng.randrange(15))],
            )
        )
    jobs = 24
    cases = (
        [0] * jobs,
        [2, 7],
        [1, 1, 3, 3, 3, 7, 4, 7, 4, 3],
        [],
        [2, 7],
        [5, 4, 1, 6, 4, 1, 6, 10, 1],
    )
    order = list(range(n))
    rng.shuffle(order)

    def place(paths):
        return ngc.place_cases(
            g,
            p,
            cases,
            order=order,
            paths=paths,
            workers=3 if not paths else 1,
            loads=([1] + [0] * (jobs - 1), [i % 2 for i in range(jobs)], [1] * jobs),
        )

    whole = place(True)
    split = place(False)
    for name in FIELDS - {"paths", "tunnels"}:
        np.testing.assert_equal(getattr(split, name), getattr(whole, name))


def test_one_round_with_older_traffic_and_zero_design():
    g = ngc.Graph(2, [0, 0], [1, 1], [9, 9], [1, 2], 1.0)
    pairs = sets(g, [(0, 1)])
    first = (pairs, [3], [])
    a = (g, [first, (pairs, [5], [])])
    b = (g, [first, (pairs, [5], [0, 2])])
    zero = (g, [(pairs, [0], [])])
    assert ngc.lay_lsp_parts([a, b, zero]) == [[[[0]], [[0]]], [[[0]], [[1]]], [[[0]]]]
    for wrong in [[0], [1, -1], [0, 1, 0, 1], [2, 1]]:
        with pytest.raises(ValueError):
            ngc.lay_lsp_parts([(g, [(pairs, [1], wrong)])])


def test_path_costs_count_only_units_that_arrive():
    g = ngc.Graph(2, [0, 0], [1, 1], [4, 3], [1, 4], 1.0)
    out = batch(g, [(sets(g, [(0, 1)], 2), [0, 0, 10])], costs=True)
    assert out.costs.tolist() == [[0, 0, 1, 4], [0, 0, 4, 3]]


def test_boolean_masks_and_invalid_last_case():
    g = ngc.Graph(2, [0], [1], [3], [1], 1.0)
    p = [(sets(g, [(0, 1)]), [0, 0, 5])]
    control = [0, 0]
    masks = ([True, False], [0, 0], np.array([False, True]))
    out = batch(g, p, controls=control, loads=masks)
    assert out.kept.tolist() == [[1], [1]]
    with pytest.raises(TypeError):
        batch(g, p, loads=([1.0], [0], [False]))
    with pytest.raises(TypeError):
        batch(g, p, loads=([True], [False], [True]))
    for changes in [[(), [1, 1], (), (), ()], [[1, 2], (), (), (), ()]]:
        with pytest.raises(ValueError, match="case 1: invalid failed"):
            batch(g, p, changes, control)
    with pytest.raises(ValueError, match="priority 0 set 0"):
        batch(g, [(sets(g, [(0, 0)]), [0, 0, 5])])


def test_invalid_last_case_is_rejected_before_solving_the_control():
    import _netgraph_core as ext

    g = ngc.Graph(2, [0], [1], [3], [1], 1.0)
    if HOOKS:
        ext._take_lsp_counts()
    with pytest.raises(ValueError, match="case 1: invalid failed edge"):
        batch(g, [], ((), [1, 1], (), (), ()), [0, 0])
    if HOOKS:
        assert ext._take_lsp_counts() == (0, 0)


@pytest.mark.parametrize(
    "difference", ["none", "turns", "ties", "mask", "metric", "offer"]
)
def test_twin_parts_translate_local_ids_and_require_equal_order(difference):
    import _netgraph_core as ext

    # Interleaved node IDs and offers. Keep the two scopes of each part
    # distinct even though the corresponding rows have identical readings.
    g = ngc.Graph(
        6,
        [0, 0, 1, 1, 2, 3],
        [2, 4, 3, 5, 4, 5],
        [4, 2, 4, 2, 4, 4],
        [1, 4, 1, 5 if difference == "metric" else 4, 1, 1],
        1.0,
    )
    a = sets(g, [(0, 4), (0, 2)], 2)
    b = sets(g, [(1, 5), (1, 3)], 2)
    if difference == "turns":
        b.reverse()
    if difference == "mask":
        b[0] = ngc.LspSet(
            1, 5, policy(2), eligibility=g.eligibility(excluded_edges=[3])
        )
    order = [4, 0, 5, 1, 2, 3]
    if difference == "ties":
        order[2], order[3] = order[3], order[2]
    first = int(difference == "turns")
    p = [
        (
            a + b,
            [
                0,
                2,
                9,
                2 + first,
                1,
                8 if difference == "offer" else 9,
                1,
                0,
                3,
                3 - first,
                3,
                3,
            ],
        )
    ]
    jobs = ([0] * 8, [3, 2, 4, 3], [1, 0, 2, 2], [], [3, 2, 4, 3], [5, 1, 1, 6, 3, 1])

    def solve(paths):
        return ngc.place_cases(
            g,
            p,
            jobs,
            order=order,
            paths=paths,
            costs=True,
            loads=([True] * 8, [0] * 8, [False] * 8),
        )

    whole = solve(True)
    if HOOKS:
        ext._take_lsp_counts()
    split = solve(False)
    if HOOKS:
        assert ext._take_lsp_counts()[0] == (4 if difference == "none" else 8)
    for name in FIELDS - {"paths", "tunnels"}:
        np.testing.assert_equal(getattr(split, name), getattr(whole, name))


def test_twins_with_a_cut_in_the_first_case_and_a_late_repetition():
    # Two distinct jobs for one representative in the initial window.
    # Only the uncut job may capture Earlier, and the next window may
    # read it. Both twins use the same answer in the last case.
    g = ngc.Graph(4, [0, 0, 1, 1], [2, 2, 3, 3], [4, 3, 4, 3], [1, 4, 1, 4], 1.0)
    p = [(sets(g, [(0, 2), (1, 3)], 2), [0, 1, 8, 1, 0, 8])]
    n = 29
    jobs = ([0] * n, [], [0, 0, 1, 3, 20, 1, 28, 0, 28, 2], [], [], [])

    def solve(paths, workers):
        return ngc.place_cases(
            g,
            p,
            jobs,
            order=[0, 1, 2, 3],
            paths=paths,
            workers=workers,
            costs=True,
            loads=([False] * (n - 1) + [True], [0] * n, [False] * n),
        )

    whole = solve(True, 1)
    for count in (1, 3):
        split = solve(False, count)
        for name in FIELDS - {"paths", "tunnels"}:
            np.testing.assert_equal(getattr(split, name), getattr(whole, name))


@pytest.mark.parametrize("idle_edge", [False, True])
def test_idle_nodes_preserve_twins_and_zero_load_ties(idle_edge):
    import _netgraph_core as ext

    size = 8
    n = size + int(idle_edge)
    g = ngc.Graph(
        2 * size + 2,
        list(range(0, 2 * n, 2)),
        list(range(1, 2 * n, 2)),
        [10] * n,
        [1] * n,
        1.0,
    )
    pairs = sets(g, [(2 * i, 2 * i + 1) for i in range(size)])
    p = [(pairs, [x for i in range(size) for x in (i, 0, 0)])]
    edges = [x for i in range(size) for x in (i + 1, i)]
    jobs = (
        [0] * (size + 3),
        [size + 1, 2 * size],
        edges,
        [],
        [],
        [size + 2, size, 1] if idle_edge else [],
    )

    def solve(paths):
        return ngc.place_cases(g, p, jobs, order=list(reversed(range(n))), paths=paths)

    whole = solve(True)
    if HOOKS:
        ext._take_lsp_counts()
    split = solve(False)
    if HOOKS:
        # Only the uncut and cut active layouts. An idle edge has three
        # availability states of its own, without any controller turns.
        assert ext._take_lsp_counts()[0] == (5 if idle_edge else 2)
    for name in FIELDS - {"paths", "tunnels"}:
        np.testing.assert_equal(getattr(split, name), getattr(whole, name))


@pytest.mark.parametrize("workers", [1, 4, 8])
def test_ecmp_shares_in_row_order_across_priorities_and_cuts(workers):
    g = ngc.Graph(3, [0, 0, 1], [1, 1, 2], [5, 5, 7], [1, 1, 2], 1.0)
    # The first row has the higher scope number. The second priority
    # still routes to a full edge instead of refusing the offer.
    p = [(None, [0, 2, 1, 5, 0, 2, 0, 5]), (None, [1, 2, 2, 1])]
    jobs = ([], [1, 0, 2, 2], [], [], [3, 2, 3])
    out = batch(g, p, jobs, [0] * 36, workers=workers, costs=True)
    assert read(out, 0) == [[4, 3, 0], [0, 0, 0], [1, 2, 1], [0, 0, 0]]
    assert read(out, 1)[0] == [3, 2, 1]
    assert read(out, 2)[1] == [5, 5, 1]
    assert read(out, 3)[0] == [2, 1, 0]
    assert read(out, 35) == read(out, 0)
    assert out.costs[:2].tolist() == [[0, 0, 3, 4], [0, 1, 3, 3]]
    with pytest.raises(ValueError, match="case 35: invalid failed edge"):
        batch(g, p, ([], [35, 3], [], [], []), [0] * 36, workers=workers)


def test_ecmp_input_checks_and_mixed_priorities():
    g = ngc.Graph(2, [0], [1], [5], [1], 1.0)
    for row in ([0], [0, 1, -1, 1], [0, 1, 0, -1], [0, 0, 0, 1], [0, 2**32, 0, 1]):
        with pytest.raises(ValueError):
            batch(g, [(None, row)])
    a = (None, [0, 1, 0, 3])
    b = (sets(g, [(0, 1)]), [0, 1, 4])
    assert read(batch(g, [a, b]), 0)[0] == [3, 2]
    assert read(batch(g, [b, a]), 0)[0] == [4, 1]


@pytest.mark.parametrize("workers", [1, 4, 8])
def test_ecmp_change_replays_unchanged_contenders_in_original_order(workers):
    # Edge 1 is the direct route from 0 to 3. Its failure adds a second
    # claimant to edge 2. A later priority competes only for what is left.
    g = ngc.Graph(4, [0, 0, 1, 2], [1, 3, 3, 1], [10, 10, 7, 5], [1, 1, 1, 1], 1)
    priorities = [(None, [1, 3, 1, 5, 2, 1, 0, 4, 0, 3, 0, 5]), (None, [1, 3, 0, 3])]
    changes = ([3, 1], [1, 1], [], [3, 1], [2, 2, 3, 4, 1, 0])
    out = batch(
        g,
        priorities,
        changes,
        [0] * 6,
        loads=([1] * 6, [0] * 6, [0] * 6),
        costs=True,
        workers=workers,
    )
    assert read(out, 0)[0] == [5, 4, 5, 2]
    assert read(out, 1)[0] == [4, 4, 3, 0]
    assert read(out, 1)[2] == [1, 0, 2, 3]
    assert read(out, 2)[0] == [3, 4, 5, 0]
    assert read(out, 3) == [[0, 0, 5, 0], [5, 4, 0, 3], [0] * 4, [5, 4, 0, 3]]
    assert read(out, 4) == read(out, 1)
    assert read(out, 5) == read(out, 0)
    assert out.drops.tolist() == [[3, 2, 1]]
    assert [(s, e, n) for c, s, e, n in out.loads if c == 1] == [
        (0, 0, 5),
        (0, 2, 3),
        (0, 3, 4),
        (1, 2, 4),
    ]
    assert [(i, cost, n) for c, i, cost, n in out.costs if c == 1] == [
        (0, 1, 4),
        (1, 1, 4),
        (2, 2, 3),
    ]


def test_ecmp_difference_preserves_split_order_and_recomputes_downstream_remainders():
    # Node 1 gets the extra unit before node 2, though the latter's edge
    # comes first by cost. Losing one unit upstream changes the next split.
    g = ngc.Graph(
        4, [0, 0, 1, 1, 2], [2, 1, 3, 3, 3], [9, 9, 1, 1, 9], [1, 2, 1, 1, 2], 1
    )
    priorities = [(None, [0, 3, 0, 5])]
    jobs = ([], [1, 0, 2, 2, 3, 3], [], [], [4, 1, 2])
    out = batch(g, priorities, jobs, [0] * 5, loads=([1] * 5, [0] * 5, [0] * 5))
    assert out.drops.tolist() == [[0, 2, 1]]
    assert [read(out, i)[0][0] for i in range(5)] == [4, 2, 3, 3, 4]
    for i in range(5):
        cut = [
            x
            for c, e in zip(jobs[1][::2], jobs[1][1::2], strict=True)
            if c == i
            for x in (0, e)
        ]
        reduced = [0, 1, 2] if i == 4 else []
        only = batch(g, priorities, ([], cut, [], [], reduced), loads=([1], [0], [0]))
        assert read(out, i) == read(only, 0)
        np.testing.assert_array_equal(
            out.loads[out.loads[:, 0] == i, 1:], only.loads[:, 1:]
        )


def test_controlled_component_reuse_and_refusals():
    import _netgraph_core as ext

    g = ngc.Graph(4, [0, 0, 2], [1, 1, 3], [3, 4, 5], [1, 3, 2], 1.0)
    priorities = [
        ("controlled", [0, 1, 0, 4, 2, 3, 1, 7]),
        ("controlled", [0, 1, 1, 5]),
    ]
    if HOOKS:
        ext._take_lsp_counts()
    out = ngc.place_cases(
        g,
        priorities,
        ([0, 0, 0], [2, 3], [1, 0], [], [2, 3], []),
        order=[0, 1, 2],
        costs=True,
        loads=([1, 1, 1], [0, 0, 0], [0, 0, 0]),
        workers=8,
    )
    if HOOKS:
        assert ext._take_lsp_counts()[0] == 4
    assert read(out, 0)[:3] == [[4, 5, 3], [0, 0, 0], [0, 2, 2]]
    assert read(out, 1)[:3] == [[4, 5, 0], [0, 0, 0], [0, 2, 5]]
    assert read(out, 2) == [[4, 0, 3], [0, 7, 0], [0, 0, 2], [0, 7, 0]]
    assert [r for r in out.costs.tolist() if r[0] == 1] == [
        [1, 0, 3, 4],
        [1, 1, 2, 5],
    ]
    assert [r for r in out.loads.tolist() if r[0] == 2] == [
        [2, 0, 0, 3],
        [2, 0, 1, 1],
        [2, 1, 1, 3],
    ]
    args = ([0], [], [], [], [], [])
    with pytest.raises(ValueError, match="all-controlled"):
        ngc.place_cases(g, [*priorities, (None, [0, 1, 0, 1])], args, order=[0, 1, 2])
    with pytest.raises(ValueError, match="marks"):
        ngc.place_cases(g, priorities, ([0], [], [], [0, 1], [], []), order=[0, 1, 2])
    with pytest.raises(ValueError, match="no LSP sets"):
        ngc.place_cases(g, priorities, args, order=[0, 1, 2], paths=True)


@needs_hooks
@pytest.mark.parametrize(
    "form, case, entries",
    [
        ("ecmp", 0, 4),
        ("lsp", 0, 2),
        ("lsp", 2, 2),
        ("parts", 0, 2),
        ("parts", 2, 2),
    ],
)
def test_an_error_inside_a_batch_names_its_case(form, case, entries):
    """The forwarding size limit is lowered, so the replay fails. The replay of LSPs starts only
    on a full link, and links are full only in the named case and in the last one."""
    import _netgraph_core as ext

    g = ngc.Graph(4, [0, 2], [1, 3], [8, 8], [1, 1], 1.0)
    if form == "ecmp":
        priority = (None, [0, 1, 0, 4, 0, 1, 0, 2, 2, 3, 0, 4, 2, 3, 0, 3])
    else:
        ends = sets(g, [(0, 1), (2, 3)])
        priority = (ends, [0, 0, 4, 0, 0, 2, 1, 0, 4, 1, 0, 3])

    def call():
        return ngc.place_cases(
            g,
            [priority],
            ([0] * 4, (), (), (), (), [case, 0, 2, 3, 0, 2]),
            order=[0, 1],
            paths=form == "lsp",
        )

    _, error, _ = ext._with_forwarding_limits(call, (), [1, 0, 0, 0, 0])
    assert type(error) is ValueError
    assert str(error) == f"case {case}: forwarding entry limit exceeded: {entries} > 1"
    assert ext._with_forwarding_limits(call, (), [0] * 5)[1] is None
