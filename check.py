"""Finite checks of proof.md and purification.md, Python 3.9+."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product


def circuit(length, time, mixed):
    """Build the physical wires and clockwise rotation at each vertex."""
    gates = [(s, x) for s in range(1, time+1)
             for x in range(1 if s % 2 else 2, length, 2)]
    g = len(gates)
    a, c = g, g+1
    ends = {}
    rotation = {}
    tips = [None] * length
    left, right = [], []
    if mixed:
        refs = list(range(2*g, 2*g+length))
        rotation[c] = refs
        tips = [(c, e) for e in refs]
    for v, (_, x) in enumerate(gates):
        previous = tips[x-1:x+1]
        rotation[v] = [2*v, 2*v+1]
        for tip in reversed(previous):
            if tip is not None:
                source, e = tip
                ends[e] = (source, v)
                rotation[v].append(e)
        if mixed and x == 1:
            left.append(previous[0][1])
        if mixed and x == length-1:
            right.append(previous[1][1])
        tips[x-1:x+1] = [(v, 2*v), (v, 2*v+1)]
    for site, (source, e) in enumerate(tips):
        ends[e] = (source, a if mixed or site < length//2 else c)
    top = [e for _, e in tips]
    if mixed:
        rotation[a] = top[::-1]
        left.append(top[0])
        right.append(top[-1])
        assert len(left) == len(right) == (time+1)//2+1
    else:
        star = 2*g
        ends[star] = (c, a)
        rotation[a] = [star] + top[:length//2][::-1]
        rotation[c] = [star] + top[length//2:][::-1]
        left = [star]
    return g, ends, rotation, left, right, top


def triangulate(ends, rotation, left, right, top):
    """Find faces by cyclic edge order, then subdivide with fans."""
    unseen = {(u, e) for u, order in rotation.items() for e in order}
    faces = []
    while unseen:
        u, e = min(unseen)
        face = []
        while (u, e) in unseen:
            unseen.remove((u, e))
            face.append((u, e))
            x, y = ends[e]
            u = y if u == x else x
            order = rotation[u]
            e = order[(order.index(e)+1) % len(order)]
        assert face[0] == (u, e)
        faces.append(face)
    assert len(rotation) - len(ends) + len(faces) == 2

    outer = 0
    pieces = []
    for face in faces:
        vertices, edges = zip(*face)
        if top[0] in edges and top[-1] in edges:
            assert set(left+right) <= set(edges)
            outer += 1
            continue
        limit = 5 if not right and left[0] in edges else 4
        assert 2 <= len(face) <= limit
        assert len(set(vertices)) == len(vertices)
        incoming = edges[0]
        for j in range(1, len(face)-2):
            new = len(ends)
            ends[new] = (vertices[0], vertices[j+1])
            pieces.append((incoming, edges[j], new))
            incoming = new
        pieces.append((incoming,) + edges[max(1, len(face)-2):])
    assert outer == 1
    return pieces


def check_graph(length, time, mixed):
    g, ends, rotation, left, right, top = circuit(length, time, mixed)
    physical = 2*g + (length if mixed else 0)
    faces = triangulate(ends, rotation, left, right, top)
    counts, fixed_bits = Counter(), {}
    max_paths = 0
    for assignment in range(1 << g):
        bits = assignment | (1 << g)  # A is 1, C is 0.
        cut = {e for e, (u, v) in ends.items() if ((bits >> u) ^ (bits >> v)) & 1}
        links = defaultdict(list)
        for face in faces:
            crossings = [e for e in face if e in cut]
            if crossings:
                e, f = crossings
                links[e].append(f)
                links[f].append(e)
        total, paths = 0, 0
        for start in left:
            if start not in cut:
                continue
            path = [start]
            while True:
                onward = [e for e in links[path[-1]] if len(path) == 1 or e != path[-2]]
                if not onward:
                    break
                edge, = onward
                assert edge not in path
                path.append(edge)
            if mixed and path[-1] not in right:
                assert path[-1] in left
                continue
            u, v = ends[start]
            sign = ((bits >> v) & 1) - ((bits >> u) & 1)
            total += sign
            paths += 1
            key = sign, tuple(path)
            counts[key] += 1
            fixed = {u for e in path for u in ends[e] if u < g}
            mask = sum(1 << u for u in fixed)
            fixed_bits.setdefault(key, bits & mask)
            assert fixed_bits[key] == bits & mask
        assert total == 1
        max_paths = max(max_paths, paths)

    by_length = Counter()
    for key, times in counts.items():
        _, path = key
        n = sum(e < physical for e in path)
        fixed = {u for e in path for u in ends[e] if u < g}
        assert times == 2**(g-len(fixed))
        assert n >= (length if mixed else length//2)
        assert bin(fixed_bits[key]).count("1") <= 2*n + (-1 if mixed else 1)
        by_length[n] += 1
    for n, count in by_length.items():
        assert count <= (2*time if mixed else 4)*3**(n-1)
    kind = "mixed" if mixed else "half"
    print(f"{kind:5s} L={length} t={time}: {2**g} assignments, "
          f"{len(counts)} paths, min n={min(by_length)}, max simultaneous={max_paths}")


def check_gate_covariance():
    # Compare all matrix entries of (4) with the Haar fourth moment
    # at d=4, multiplying both expressions by d^2-1. The first
    # matrix unit has ket indices a,b and bra indices c,d0.
    size = 4
    for a, b, c, d0, e, f, g, h in product(range(size), repeat=8):
        in_direct = int(a == c and e == g)
        out_direct = int(b == d0 and f == h)
        in_swap = int(a == e and c == g)
        out_swap = int(b == f and d0 == h)
        moment = size**2 * (in_direct*out_direct + in_swap*out_swap)
        moment -= size * (in_direct*out_swap + in_swap*out_direct)
        centered = moment - (size**2-1)*in_direct*out_direct
        projected = (size*in_swap-in_direct)*(size*out_swap-out_direct)
        assert centered == projected
    print(f"Gate covariance at d={size}: {size**8} exact matrix entries")


if __name__ == "__main__":
    check_gate_covariance()
    for length, time in [(4, 4), (4, 9), (6, 6)]:
        check_graph(length, time, False)
    for length, time in [(4, 2), (4, 9), (6, 6)]:
        check_graph(length, time, True)
    beta = 3 * (Fraction(1, 4) + 2*Fraction(1, 32)) / (1 - Fraction(1, 16**4))
    assert beta < 1
    print(f"q=16, p0=1/32: beta0={beta} < 1")
