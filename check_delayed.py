"""Exact finite checks for all-dimensions.md and delayed.md. Python 3.9+."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd


def weyl(q):
    # The y-sum in (X^x Z^y) tensor its conjugate has exponent y(j-l).
    # If j != l then the residues traverse a full orbit of nontrivial
    # roots with equal multiplicity, giving zero by the geometric sum.
    phases = {}
    for diff in range(q):
        counts = Counter(y*diff % q for y in range(q))
        step = gcd(diff, q)
        assert counts == {j: step for j in range(0, q, step)}
        phases[diff] = q if diff == 0 else 0
    size = 0
    for i, j, k, l in product(range(q), repeat=4):
        # The shift x is forced by the first pair and must match the second.
        total = phases[(j-l) % q] if (i-j) % q == (k-l) % q else 0
        assert total == q * int(i == k and j == l)
        size += 1
    overlap = F(1, q)
    assert (1+overlap**2) * F(q, q*q+1) == overlap
    assert F(q, q*q+1) <= F(2, 5)
    assert (1+overlap)/(1-overlap**2) <= 2
    assert 1-overlap**2 >= F(3, 4)
    return size


def graph(w, height):
    rows = [[(z, h) for z in range(-w, w+1) if (z-h) % 2 == 0]
            for h in range(height+1)]
    triangles = []
    for h in range(height):
        for row, other in [(rows[h], rows[h+1]), (rows[h+1], rows[h])]:
            for p, q in zip(row, row[1:]):
                r, = [v for v in other if v[0] == p[0]+1]
                triangles.append(tuple(tuple(sorted(edge)) for edge in [(p, q), (p, r), (q, r)]))
    arcs = [[tuple(sorted((x[j], y[j]))) for x, y in zip(rows, rows[1:])]
            for j in (0, -1)]
    return rows, triangles, arcs


def wires(rows, b):
    height = len(rows)-1
    gates = {}
    for row in rows:
        for z, h in row:
            for u, v in product(range(b), repeat=2):
                x = b*z+u-v
                s = 2-b + b*h+u+v
                if 1 <= s <= height*b+1:
                    assert (x-s-b) % 2 == 0
                    assert (x, s) not in gates
                    gates[x, s] = (z, h)
    joins, down, up = Counter(), Counter(), Counter()
    for (x, s), p in gates.items():
        down[p] += 2*(s == 1)
        up[p] += 2*(s == height*b+1)
        for dx in (-1, 1):
            q = gates.get((x+dx, s+1))
            if q is not None and q != p:
                joins[p, q] += 1
    for p in rows[0]:
        assert down[p] == 2*b
    for p in rows[-1]:
        assert up[p] == 2*b
    expected = {(p, q): b for x, y in zip(rows, rows[1:])
                for p in x for q in y if abs(p[0]-q[0]) == 1}
    assert joins == expected
    for row in rows[1:-1]:
        for z, h in row:
            p = (z, h)
            assert (p, (z+1, h+1)) in joins or (p, (z-1, h+1)) in joins


def check(w, height):
    rows, faces, (left, right) = graph(w, height)
    for b in (2, 3, 4):
        wires(rows, b)
    cells = [p for row in rows[1:-1] for p in row]
    labels = {p: 0 for p in rows[0]}
    labels.update({p: 1 for p in rows[-1]})
    counts, certs = Counter(), {}
    max_simultaneous = 0
    for bits in product((0, 1), repeat=len(cells)):
        labels.update(zip(cells, bits))
        links = defaultdict(list)
        for face in faces:
            hit = [edge for edge in face if labels[edge[0]] != labels[edge[1]]]
            if hit:
                e, f = hit
                links[e].append(f)
                links[f].append(e)
        signed = number = 0
        for edge in left:
            if edge not in links:
                continue
            path = [edge]
            while True:
                nxt = [u for u in links[path[-1]] if len(path) == 1 or u != path[-2]]
                if not nxt:
                    break
                u, = nxt
                assert u not in path
                path.append(u)
            if path[-1] in left:
                continue
            assert path[-1] in right
            start, end = sorted(edge, key=lambda x: x[1])
            sign = labels[end] - labels[start]
            key = sign, tuple(path)
            fixed = {v: labels[v] for e in path for v in e if 0 < v[1] < height}
            assert certs.setdefault(key, fixed) == fixed
            number += 1
            signed += sign
            counts[key] += 1
        assert signed == 1
        max_simultaneous = max(number, max_simultaneous)
    by_length = Counter()
    for key, times in counts.items():
        path = key[1]
        n = sum(p[1] != q[1] for p, q in path)
        assert 2*n >= w and len(path) <= 2*n-1
        assert times == 2**(len(cells)-len(certs[key]))
        by_length[n] += 1
    for n, count in by_length.items():
        assert count <= 2*height*4**n
    print(f"w={w} H={height}: {2**len(cells)} labelings, {len(counts)} paths, "
          f"min n={min(by_length)}, max simultaneous={max_simultaneous}")


if __name__ == "__main__":
    print(f"Weyl Bell entries for q=2,...,16: {sum(weyl(q) for q in range(2, 17))}")
    for width, h in [(4, 2), (5, 3), (4, 4)]:
        check(width, h)
