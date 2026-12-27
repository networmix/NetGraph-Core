"""An independent reference for the tunnels that a controller lays in rounds (T2 of
docs/semantics.md). It restates the rules in plain Python, finds every path by enumerating the
simple paths, and calls nothing of the library.

A graph is a list of edges (u, v, capacity, cost) in EdgeId order. A pair is one head with its
tail and its own demand, count and restrictions, and the pairs come in the order of their turns."""

from __future__ import annotations

from dataclasses import dataclass, field, replace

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


def place(edges, free, pairs):
    """The layout of a priority. Marks may not cost planned bandwidth."""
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
