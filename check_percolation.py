"""Exact geometric checks for percolation.md. Python 3.9+, uses check.py."""

from collections import Counter, defaultdict
from heapq import heappop, heappush
from pathlib import Path
from runpy import run_path


circuit = run_path(str(Path(__file__).with_name("check.py")))["circuit"]


def geometry(length, time):
    g, ends, rotation, left, _, top = circuit(length, time, False)
    star, = left
    gates = [(x, time-s) for s in range(1, time+1)
             for x in range(1 if s % 2 else 2, length, 2)]
    assert len(gates) == g
    slots = {}
    primal = set()

    def add(first, last):
        key = tuple(sorted((first, last)))
        assert key not in primal
        assert abs(first[0]-last[0]) == abs(first[1]-last[1]) == 1
        primal.add(key)

    for e, (start, stop) in ends.items():
        if e == star:
            continue
        x, y = gates[start]
        slots[e] = y - gates[stop][1] if stop < g else y+1
        assert slots[e] in (1, 2)
        if stop < g:
            if slots[e] == 1:
                add((x, y), gates[stop])
            else:
                assert x in (1, length-1)
                middle = (0 if x == 1 else length, y-1)
                add((x, y), middle)
                add(middle, gates[stop])
    assert sum(slots.values()) == length*time

    # Recover the untriangulated faces directly from the cyclic orders.
    unseen = {(u, e) for u, order in rotation.items() for e in order}
    faces = set()
    incidence = defaultdict(list)
    while unseen:
        u, e = next(iter(unseen))
        vertices, edges = [], []
        while (u, e) in unseen:
            unseen.remove((u, e))
            vertices.append(u)
            edges.append(e)
            i, j = ends[e]
            u = j if u == i else i
            order = rotation[u]
            e = order[(order.index(e)+1) % len(order)]
        assert (u, e) == (vertices[0], edges[0])
        if top[0] in edges and top[-1] in edges:
            continue
        terminal = [i+1 for i, t in enumerate(top) if t in edges]
        if terminal:
            x, right = terminal
            assert right == x+1
            y = -1 if x % 2 == time % 2 else 0
        else:
            xs, ys = zip(*(gates[v] for v in vertices))
            x = Counter(xs).most_common(1)[0][0]
            y = (min(ys)+max(ys))//2
        face = (x, y)
        assert face not in faces
        faces.add(face)
        for e in edges:
            incidence[e].append(face)
    assert faces == {(x, y) for x in range(1, length) for y in range(-1, time-1)
                     if (x+y-time) % 2 == 1}

    origin, = incidence.pop(star)
    assert origin[0] == length//2 and origin[1] in (-1, 0)
    outside = (-10, -10)
    exits, dual, graph = set(), set(), defaultdict(list)
    for e, pair in incidence.items():
        f = pair[0]
        if len(pair) == 1:
            exits.add(f)
            h = outside
        else:
            _, h = pair
            key = tuple(sorted((f, h)))
            assert key not in dual and slots[e] == 1
            dual.add(key)
        graph[f].append((h, e))
        graph[h].append((f, e))
    assert set(incidence) == set(slots)
    assert dual == {((x, y), (x+1, y+dy)) for x, y in faces for dy in (-1, 1)
                    if (x+1, y+dy) in faces}
    assert exits == {(x, y) for x, y in faces if x in (1, length-1) or y == time-2}
    return g, ends, star, graph, origin, outside


def compare_cuts():
    g, ends, star, graph, origin, outside = geometry(4, 4)
    cuts = []
    for bits in range(1 << g):
        labels = bits | (1 << g)
        cuts.append(sum(1 << e for e, (i, j) in ends.items()
                        if e != star and ((labels >> i) ^ (labels >> j)) & 1))
    for mask in range(1 << (2*g)):
        minimum = min(bin(cut & mask).count("1") for cut in cuts)
        queue, seen = [(0, origin)], set()
        while queue:
            cost, face = heappop(queue)
            if face in seen:
                continue
            if face == outside:
                break
            seen.add(face)
            for other, edge in graph[face]:
                heappush(queue, (cost+((mask >> edge) & 1), other))
        assert face == outside and cost == minimum
    print(f"L=t=4: {len(cuts)} cuts vs dual distances on all {1 << (2*g)} edge masks")


if __name__ == "__main__":
    count = 0
    for length in (4, 6, 8, 10, 12, 16, 24, 32):
        for time in (length, length+1, 2*length+3):
            geometry(length, time)
            count += 1
    print(f"{count} exact checks of dual boxes, gate links, side slots and exits")
    compare_cuts()
