"""An independent reference for the tunnels that a controller lays in rounds (T2 of
docs/semantics.md). It restates the rules in plain Python, finds every path by enumerating the
simple paths, and calls nothing of the library.

A graph is a list of edges (u, v, capacity, cost) in EdgeId order. A pair is one head with its
tail and its own demand, count and restrictions, and the pairs come in the order of their turns."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from fractions import Fraction
from math import ceil, floor

INF = float("inf")


@dataclass
class Pair:
    head: int
    tail: int
    demand: float
    count: int
    up_to: bool = False
    headroom: bool = False
    banned: frozenset = frozenset()
    marked: frozenset = frozenset()
    rationed: bool = False


@dataclass
class Lsp:
    share: float
    planned: int
    path: tuple | None


@dataclass
class Layout:
    counts: list
    lsps: list
    left: list
    penalties: list = field(default_factory=list)

    def planned(self, i):
        return sum(lsp.planned for lsp in self.lsps[i])


def simple_paths(edges, pair):
    out = {}
    for e, (u, _, _, _) in enumerate(edges):
        if e not in pair.banned:
            out.setdefault(u, []).append(e)

    def walk(node, seen, path):
        if node == pair.tail:
            yield tuple(path)
            return
        for e in out.get(node, ()):
            end = edges[e][1]
            if end not in seen:
                yield from walk(end, seen | {end}, [*path, e])

    return list(walk(pair.head, {pair.head}, []))


def penalty(edges, left, path, width):
    """The used fraction of every link after adding the LSP, scaled by 2^32 and rounded down."""
    total = 0
    for e in path:
        capacity = edges[e][2]
        used = capacity - left[e] + width
        total += (used << 32) // capacity if capacity else 1 << 32
    return total


def best_path(edges, left, pair, paths, width):
    fits = [p for p in paths if all(left[e] >= width for e in p)]
    return min(
        fits,
        key=lambda p: (
            sum(e in pair.marked for e in p),
            sum(edges[e][3] for e in p),
            penalty(edges, left, p, width) if pair.headroom else 0,
            len(p),
            p,
        ),
        default=None,
    )


def lay(edges, free, pairs, counts, paths):
    """Lay one LSP of every pair per round, all on one remainder."""
    left = list(free)
    lsps = [[] for _ in pairs]
    penalties = [0] * len(pairs)
    for j in range(max(counts, default=0)):
        for i, pair in enumerate(pairs):
            if j >= counts[i]:
                continue
            share = (
                INF
                if pair.demand == INF
                else pair.demand // counts[i] + (j < pair.demand % counts[i])
            )
            if not share and pair.rationed:
                lsps[i].append(Lsp(share, 0, None))
                continue
            room = max((min(left[e] for e in p) for p in paths[i]), default=0)
            width = min(share, room)
            path = (
                best_path(edges, left, pair, paths[i], width)
                if width or not share
                else None
            )
            lsps[i].append(Lsp(share, width if path else 0, path))
            if path:
                penalties[i] += penalty(edges, left, path, width)
                for e in path:
                    left[e] -= width
    for i, pair in enumerate(pairs):
        if pair.demand and not any(lsp.planned for lsp in lsps[i]):
            penalties[i] = 0
            for lsp in lsps[i]:
                lsp.path = None
    return Layout(list(counts), lsps, left, penalties)


def in_the_way(edges, pairs, layout, i):
    """The pairs with an LSP on a link that stops a share of pair i from leaving the nodes that
    the whole share can reach on what is left."""
    width = min(lsp.share for lsp in layout.lsps[i] if lsp.planned < lsp.share)
    pair = pairs[i]
    reach = {pair.head}
    grown = True
    while grown:
        grown = False
        for e, (u, v, _, _) in enumerate(edges):
            if (
                e not in pair.banned
                and u in reach
                and v not in reach
                and layout.left[e] >= width
            ):
                reach.add(v)
                grown = True
    cut = {
        e
        for e, (u, v, _, _) in enumerate(edges)
        if e not in pair.banned and u in reach and v not in reach
    }
    return {
        k
        for k, lsps in enumerate(layout.lsps)
        if any(lsp.planned and lsp.path and cut & set(lsp.path) for lsp in lsps)
    }


def price(edges, pair, path):
    """What a tail costs, and what decides between the paths to it."""
    marks = sum(e in pair.marked for e in path)
    return (marks, sum(edges[e][3] for e in path)), len(path)


def split(paths, edges, pair, part):
    """Divide a part over the least paths, equally at every node."""
    flow = {pair.head: part}
    uses = {}
    longest = max(map(len, paths))
    for hop in range(longest):
        nexts = {}
        for path in paths:
            nexts.setdefault(edges[path[hop]][0], set()).add(path[hop])
        for node, out in nexts.items():
            for e in out:
                uses[e] = uses.get(e, 0) + flow[node] / len(out)
        for _, out in nexts.items():
            for e in out:
                flow[edges[e][1]] = 0
        for _, out in nexts.items():
            for e in out:
                flow[edges[e][1]] += uses[e]
    return uses


def share_room(edges, free, pairs, claims):
    """Units by claim and pair. `claims` has (ask, [pairs]) in the order that settles ties.

    All claims grow together in exact fractions, each on its cheapest open way."""
    paths = [simple_paths(edges, pair) for pair in pairs]
    room = {e: Fraction(units) for e, units in enumerate(free)}
    for i, pair in enumerate(pairs):
        widest = max((min(free[e] for e in p) for p in paths[i]), default=0)
        room["pair", i] = Fraction(widest * pair.count)

    def ways(claim, need, may=lambda k: True):
        """The least paths by option, and only those of the least cost."""
        found = {}
        for k, i in enumerate(claims[claim][1]):
            if not may(k):
                continue
            fits = [
                p
                for p in paths[i]
                if min(room["pair", i], *(room[e] for e in p)) >= need
            ]
            if fits:
                least = min(price(edges, pairs[i], p) for p in fits)
                found[k] = (
                    least,
                    [p for p in fits if price(edges, pairs[i], p) == least],
                )
        cost = min((least[0] for least, _ in found.values()), default=None)
        return {k: fits for k, (least, fits) in found.items() if least[0] == cost}

    tiny = Fraction(1, 10**9)  # room is never this small unless it is zero
    given = [dict.fromkeys(range(len(options)), Fraction(0)) for _, options in claims]
    past = [[] for _ in claims]
    level = Fraction(0)
    live = {}
    for c, (ask, _) in enumerate(claims):
        if ask:
            live[c] = None
    while True:
        for c in list(live):
            best = ways(c, tiny)
            if not best:
                del live[c]
                continue
            live[c] = {}
            for k, fits in best.items():
                i = claims[c][1][k]
                part = Fraction(1, len(best))
                live[c][k] = (
                    part,
                    {
                        ("pair", i): part,
                        **split(fits, edges, pairs[i], part),
                    },
                )
        if not live:
            break
        rate = {}
        for c, way in live.items():
            for _, uses in way.values():
                for r, part in uses.items():
                    rate[r] = rate.get(r, 0) + part * claims[c][0]
        step = min([1 - level, *(room[r] / x for r, x in rate.items())])
        level += step
        for r, x in rate.items():
            room[r] -= step * x
        for c, way in live.items():
            for k, (part, uses) in way.items():
                given[c][k] += step * part * claims[c][0]
                past[c].append((k, step * part * claims[c][0], part, uses))
        if level == 1:
            break
    units = [{k: floor(x) for k, x in shares.items()} for shares in given]
    for c, shares in enumerate(given):
        for k, x in shares.items():
            rest = x - units[c][k]
            for option, amount, part, uses in reversed(past[c]):
                if option == k and rest:
                    back = min(rest, amount)
                    rest -= back
                    for r, used in uses.items():
                        room[r] += back * used / part
    # Every claim gets the whole part of its share, and then the unit that it had begun. A unit
    # goes to the pair where the claim is furthest below its share.
    moved = {}  # units of claims that can choose: (claim, pair) and path

    def below(c, k):
        return given[c][k] - units[c][k]

    def put(c, k, path):
        units[c][k] += 1
        for r in path:
            room[r] -= 1
        if len(units[c]) > 1:
            moved[object()] = (c, k, path)

    def least(c, k, usable):
        i = claims[c][1][k]
        fits = [p for p in paths[i] if all(map(usable, (("pair", i), *p)))]
        best = min(fits, key=lambda p: (price(edges, pairs[i], p), p), default=None)
        return best and (("pair", i), *best)

    def whole(r):
        return room[r] >= 1

    def with_room(c):
        """The pair and path of the next unit."""
        found = {k: least(c, k, whole) for k in units[c] if below(c, k) > 0}
        last = live.get(c, ())  # others need the pairs that were full earlier
        k = max(
            (k for k in found if found[k]),
            key=lambda k: (k in last, below(c, k)),
            default=None,
        )
        return None if k is None else (k, found[k])

    def make_room(c):
        """Move one unit that is in the way to a pair where its claim is below its share too."""
        crossed = {r for _, _, path in moved.values() for r in path}
        for k in units[c]:
            path = below(c, k) > 0 and least(c, k, lambda r: whole(r) or r in crossed)
            if not path:
                continue
            full = {r for r in path if not whole(r)}
            for key, (other, option, old) in list(moved.items()):
                if other == c or not full or not full <= set(old):
                    continue
                for r in old:
                    room[r] += 1
                for r in path:
                    room[r] -= 1
                to = with_room(other)
                for r in path:
                    room[r] += 1
                if to:
                    del moved[key]
                    units[other][option] -= 1
                    put(other, *to)
                    return k, path
                for r in old:
                    room[r] -= 1
        return None

    def in_turn(limits):
        """Turns of one unit, smallest (2 * units + 1) / (2 * ask) first."""
        while turns := [c for c in limits if sum(units[c].values()) < limits[c]]:
            c = min(
                turns,
                key=lambda c: (
                    Fraction(2 * sum(units[c].values()) + 1, 2 * claims[c][0]),
                    c,
                ),
            )
            yield c

    ends = [floor(sum(shares.values())) for shares in given]
    for some in (live, [c for c in range(len(claims)) if c not in live]):
        for c in in_turn({c: ends[c] for c in some}):
            to = with_room(c) or make_room(c)
            if to:
                put(c, *to)
            else:  # Only parts of units are left. A tunnel may be planned smaller.
                units[c][max(units[c], key=lambda k: below(c, k))] += 1
    limits = {c: ceil(sum(shares.values())) for c, shares in enumerate(given)}
    for c in in_turn(limits):
        best = ways(c, 1, lambda k, c=c: below(c, k) >= 0)
        if not best:
            del limits[c]
            continue
        k = max(best, key=lambda k: below(c, k))
        put(c, k, (("pair", claims[c][1][k]), *min(best[k])))
    return [list(shares.values()) for shares in units]


def place(edges, free, pairs, choices=()):
    """The layout of a priority. If something does not fit, it is laid for shares of the room."""
    if not choices:
        layout = place_designs(edges, free, pairs)
        if INF in [pair.demand for pair in pairs] or all(
            layout.planned(i) >= pair.demand for i, pair in enumerate(pairs)
        ):
            return layout
    claims = [(pair.demand, [i]) for i, pair in enumerate(pairs)]
    claims += choices
    shares = share_room(edges, free, pairs, claims)
    rationed = []
    for i, pair in enumerate(pairs):
        demand = sum(
            units
            for (_, options), row in zip(claims, shares, strict=True)
            for k, units in zip(options, row, strict=True)
            if k == i
        )
        less = any(
            i in options and sum(row) < ask
            for (ask, options), row in zip(claims, shares, strict=True)
        )
        paths = simple_paths(edges, pair)
        closed = not any(min(free[e] for e in p) for p in paths)
        rationed.append(
            replace(pair, demand=demand, rationed=less and (closed or demand > 0))
        )
    return place_designs(edges, free, rationed)


def place_designs(edges, free, pairs):
    """The layout for given designs. Marks may not cost planned bandwidth."""
    layout = grow_counts(edges, free, pairs)[0]
    units = range(len(pairs))
    if any(p.marked for p in pairs) and any(
        layout.planned(i) < pairs[i].demand for i in units
    ):
        plain = grow_counts(
            edges, free, [replace(p, marked=frozenset()) for p in pairs]
        )[0]
        if sum(map(plain.planned, units)) > sum(map(layout.planned, units)):
            return plain
    return layout


def grow_counts(edges, free, pairs):
    """The layout that the growth of the counts keeps, and all those that it tries."""
    paths = [simple_paths(edges, pair) for pair in pairs]
    counts = [1 if pair.up_to else pair.count for pair in pairs]
    tried, best = [], None
    while True:
        layout = lay(edges, free, pairs, counts, paths)
        tried.append(layout)
        marked = [
            sum(lsp.planned * len(pair.marked & set(lsp.path or ())) for lsp in lsps)
            for pair, lsps in zip(pairs, layout.lsps, strict=True)
        ]
        planned = sum(layout.planned(i) for i in range(len(pairs)))
        score = planned, -sum(marked), -sum(counts)
        if best is None or score > best[0]:
            best = score, layout
        short = [i for i, p in enumerate(pairs) if layout.planned(i) < p.demand]
        room = {i for i, p in enumerate(pairs) if p.up_to and counts[i] < p.count}
        grow = room & {*short, *(i for i, units in enumerate(marked) if units)}
        if not grow:
            for i in short:
                grow |= room & in_the_way(edges, pairs, layout, i)
        if not grow:
            return best[1], tried
        for i in grow:
            counts[i] += 1
