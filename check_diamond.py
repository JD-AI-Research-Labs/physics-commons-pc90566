"""Exact square and path checks for the monitored-qubit argument, Python 3.9+."""

from collections import Counter, defaultdict
from fractions import Fraction


def size(x):
    return bin(x).count("1")


def subsets(mask):
    original = mask
    while True:
        yield mask
        if not mask:
            break
        mask = (mask-1) & original


def walls(x, n):
    return (x ^ (x >> 1)) & ((1 << (n-1))-1)


def cost(x, n):
    j = walls(x, n)
    return sum(min(i, n-i) for i in range(1, n) if j & (1 << (i-1)))


def apply_kernel(values, n, same, other):
    """Apply a tensor power of a symmetric two-by-two matrix."""
    a = values[:]
    for j in range(n):
        bit = 1 << j
        for x in range(1 << n):
            if not (x & bit):
                u, v = a[x], a[x | bit]
                a[x] = same*u + other*v
                a[x | bit] = other*u + same*v
    return a


def square(b):
    n = 2*b
    indices = range(1 << n)
    gates = sorted((u+v-1, b+u-v) for u in range(1, b+1) for v in range(1, b+1))
    for j in range(1, n):
        steps = [s for s, i in gates if i == j]
        assert steps == list(range(1+abs(j-b), 2*b-abs(j-b), 2))
    transfers = [[0 for x in indices] for t in indices]
    h = [cost(x, n) for x in indices]
    center = 1 << (b-1)
    for x in indices:
        assert size(walls(x, n))**2 <= 4*h[x]
        assert (n-size(x) if x & center else size(x)) <= h[x]
        # Integer weights have common denominator 5**(b*b).
        active = {(x, 0): 1}
        for step, j in gates:
            nxt = Counter()
            pair = 3 << (j-1)
            for (y, paid), value in active.items():
                if y & pair in (0, pair):
                    nxt[y, paid] += 5*value
                else:
                    nxt[y | pair, paid+1] += 2*value
                    nxt[y & ~pair, paid+1] += 2*value
            active = nxt
        for (t, paid), value in active.items():
            assert paid >= max(h[t], size(t ^ x))
            transfers[t][x] += value
        assert sum(active.values()) <= 5**(b*b)

    # A=C K^{-1}. K denotes the spin Gram matrix. All powers of 3
    # from the inverse are held in the common denominator.
    A = [apply_kernel(row, n, 4, -2) for row in transfers]
    den = 5**(b*b)*3**n
    for t in indices:
        assert A[t] == [A[s][t] for s in indices]
        assert apply_kernel(A[t], n, 2, 1) == [6**n*z for z in transfers[t]]

    for s in indices:
        w = walls(s, n)
        mark = center | w | (w << 1)
        xs = [(s ^ f, (-2)**size(f)*4**(size(mark)-size(f)) *
               3**(n-size(mark))) for f in subsets(mark)]
        extra = []
        for y in indices:
            if y != s and not (y ^ s) & mark:
                assert walls(y, n) & w == w and walls(y, n) != w
                extra.append((y, 1 << (n-size(y ^ s))))
        for t in indices:
            direct = sum(transfers[t][x]*a for x, a in xs)
            error = sum(A[t][y]*q for y, q in extra)
            assert A[t][s]*(1 << n) == (direct << n) - error
    norm = Fraction(sum(abs(a) for row in A for a in row), den)
    print(f"Square b={b}: {len(indices)**2} exact recursion tests, absolute sum {norm}")

def path_check(m):
    def edge(p, q):
        return tuple(sorted((p, q)))

    def diagonal(e):
        p, q = e
        return p[0] != q[0] and p[1] != q[1]

    cells = [(i, j) for i in range(m) for j in range(m-i)]
    full = [p for p in cells if sum(p) < m-1]
    top = {p: int(p[0] < m//2) for p in cells if p not in full}
    triangles = []
    for i, j in full:
        a, c, d = (i, j), (i+1, j), (i, j+1)
        triangles.append((edge(a, c), edge(a, d), edge(c, d)))
        if i+j < m-2:
            z = (i+1, j+1)
            triangles.append((edge(z, c), edge(z, d), edge(c, d)))
    start = edge((m//2-1, m//2), (m//2, m//2-1))
    paths = Counter()
    certificates = {}
    for mask in range(1 << len(full)):
        labels = dict(top)
        labels.update({p: (mask >> k) & 1 for k, p in enumerate(full)})
        neighbors = defaultdict(list)
        for tri in triangles:
            crossed = [e for e in tri if labels[e[0]] != labels[e[1]]]
            if crossed:
                u, v = crossed
                neighbors[u].append(v)
                neighbors[v].append(u)
        path = [start]
        while True:
            nxt = [u for u in neighbors[path[-1]] if len(path) == 1 or u != path[-2]]
            if not nxt:
                break
            u, = nxt
            assert u not in path
            path.append(u)
        key = tuple(path)
        cert = {p: labels[p] for e in path for p in e if p in full}
        assert certificates.setdefault(key, cert) == cert
        paths[key] += 1
    counts = Counter()
    for path, number in paths.items():
        assert number == 1 << (len(full)-len(certificates[path]))
        n = sum(not diagonal(e) for e in path)
        assert 8*n >= m and len(path) <= 2*n+1
        counts[n] += 1
    for n, count in counts.items():
        assert count <= 2**(2*n+1)
    print(f"Triangle m={m}: {1 << len(full)} assignments, {len(paths)} paths, min n={min(counts)}")


if __name__ == "__main__":
    for side in range(1, 5):
        square(side)
    for count in (4, 6):
        path_check(count)
