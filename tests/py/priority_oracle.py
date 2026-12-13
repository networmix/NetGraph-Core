"""Small literal Webster turns, independently enumerating simple residual paths."""

from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Pool:
    sources: tuple[int, ...]
    weights: tuple[int, ...] | None = None

    def next_sources(self, count):
        if self.weights is None:
            return self.sources
        given = dict.fromkeys(self.sources, 0)
        for _ in range(count + 1):
            last = min(
                zip(self.sources, self.weights, strict=True),
                key=lambda item: (-Fraction(item[1], given[item[0]] + 1), item[0]),
            )[0]
            given[last] += 1
        return (last,)


def paths(edges, source, target, flow, budget, allowed):
    def walks(node, visited):
        if node == target:
            yield (), 0, 0
            return
        for e, (tail, head, _, cost, marked) in enumerate(edges):
            if e not in allowed:
                continue
            for reverse, a, b, room in (
                (False, tail, head, budget[e] - flow[e]),
                (True, head, tail, flow[e]),
            ):
                if node != a or b in visited or room <= 0:
                    continue
                sign = -1 if reverse else 1
                for walk, mark_cost, metric in walks(b, visited | {b}):
                    yield (
                        ((reverse, b, e), *walk),
                        mark_cost + sign * marked,
                        metric + sign * cost,
                    )

    return min(
        walks(source, {source}),
        key=lambda item: (item[1], item[2], len(item[0]), item[0]),
        default=None,
    )


def append_turn(edges, source, target, flow, budget, allowed, bins):
    count = sum(n for _, n in bins)
    starts = source.next_sources(count) if isinstance(source, Pool) else (source,)
    attempts = [
        (s, choice)
        for s in starts
        if (choice := paths(edges, s, target, flow, budget, allowed)) is not None
    ]
    if not attempts:
        return False
    _, choice = min(
        attempts, key=lambda a: (a[1][1], a[1][2], len(a[1][0]), a[0], a[1][0])
    )
    walk, _, metric = choice
    for reverse, _, edge in walk:
        flow[edge] += -1 if reverse else 1
    if bins and bins[-1][0] == metric:
        bins[-1] = (metric, bins[-1][1] + 1)
    else:
        bins.append((metric, 1))
    return True


def place(edges, claims):
    """Claim tuples are (source, target, ask, allowed input positions, fixed edge or None)."""
    physical = [capacity for _, _, capacity, _, _ in edges]
    grants = [0 for _ in claims]
    rows = [[0] * len(edges) for _ in claims]
    curves = [[] for _ in claims]
    rounds = []
    while True:
        peaks = [row.copy() for row in rows]
        active = {i for i, (_, _, ask, _, _) in enumerate(claims) if grants[i] < ask}
        if not active:
            break
        returning = active.copy() if rounds else set()
        gains = 0
        while active:
            i = min(
                active, key=lambda j: (Fraction(2 * grants[j] + 1, 2 * claims[j][2]), j)
            )
            source, target, ask, allowed, fixed = claims[i]
            budget = [
                cap - sum(p[e] for j, p in enumerate(peaks) if j != i)
                for e, cap in enumerate(physical)
            ]
            before = rows[i].copy()
            flow = before.copy()
            curve = curves[i].copy()
            if fixed is not None:
                ok = budget[fixed] > flow[fixed]
                if ok:
                    flow[fixed] += 1
            else:
                if i in returning:
                    returning.remove(i)
                    flow = [0] * len(edges)
                    curve = []
                    for _ in range(grants[i]):
                        assert append_turn(
                            edges, source, target, flow, budget, allowed, curve
                        )
                    before = list(map(max, before, flow))
                ok = append_turn(edges, source, target, flow, budget, allowed, curve)
            if ok:
                rows[i] = flow
                peaks[i] = list(map(max, peaks[i], before, flow))
                curves[i] = curve
                grants[i] += 1
                gains += 1
            if not ok or grants[i] == ask:
                active.remove(i)
        rounds.append(tuple(grants))
        if not gains:
            break
    return grants, rows, curves
