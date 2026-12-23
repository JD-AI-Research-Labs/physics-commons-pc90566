"""Direct two-copy tests of the qubit edge-filter network. Python 3.9+."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb

# Three gates on sites 0,1 then 1,2 then 0,1. Site 3 is an exterior A leg.
# The first filter tests both outputs of gate 1. The second tests the
# output on site 1 of gate 2. At the end sites 0,2,3 go to A, site 1 to C.
GATES = (3, 6, 3)
GROUPS = (3, 2, 0)
ALL = 15
A = 13
C = 2


def pop(x):
    return bin(x).count("1")


def subsets(mask):
    return [x for x in range(16) if x & mask == x]


def initial():
    # A mixed boundary state with coherences involving the exterior qubit.
    u = {0: 1, 3: -2, 5: 1, 11: 2, 14: 3}
    v = {0: 1, 4: 2, 6: -1, 9: 2, 15: 1}
    rho = {(i, j): 3*u.get(i, 0)*u.get(j, 0) + v.get(i, 0)*v.get(j, 0)
           for i, j in product(range(16), repeat=2)}
    return {ij: x for ij, x in rho.items() if x}, sum(rho[i, i] for i in range(16))


# Method 1. Evolve two copies of the physical density in the computational
# basis. Entries are integer numerators indexed by row i,j and column k,l.
def twirl(state, pair):
    # Haar projection onto I,F with the two spectator indices left intact.
    traces = defaultdict(lambda: [0, 0])
    for (i, j, k, l), value in state.items():
        key = tuple(x & ~pair for x in (i, j, k, l))
        if not ((i ^ k) | (j ^ l)) & pair:
            traces[key][0] += value
        if not ((i ^ l) | (j ^ k)) & pair:
            traces[key][1] += value
    out = defaultdict(int)
    for (i, j, k, l), (t, s) in traces.items():
        for x, y in product(subsets(pair), repeat=2):
            out[i+x, j+y, k+x, l+y] += 4*t-s
            out[i+x, j+y, k+y, l+x] += 4*s-t
    return {a: v for a, v in out.items() if v}  # common denominator 60


def apply_filter(state, group, high, copy):
    # For b = 1 or 2, label zero keeps just the identity on the group,
    # hence is the depolarizing map. Label one is its complement.
    out = defaultdict(int)
    basis = subsets(group)
    for key, value in state.items():
        if high:
            out[key] += len(basis)*value
        if (key[copy] ^ key[copy+2]) & group:
            continue
        for word in basis:
            target = list(key)
            for i in (copy, copy+2):
                target[i] = (key[i] & ~group) | word
            out[tuple(target)] += -value if high else value
    return {a: v for a, v in out.items() if v}  # denominator len(basis)


def physical(rho, trace, masks, outcomes, labels):
    state = {(i, j, k, l): v*w for (i, k), v in rho.items() for (j, l), w in rho.items()}
    denominator = trace**2
    for gate, group, deleted, word, label in zip(GATES, GROUPS, masks, outcomes, labels):
        state = twirl(state, gate)
        denominator *= 60
        if deleted:
            # Two copies, conditional density factor 2 per measured edge.
            state = {key: value * 4**pop(deleted) for key, value in state.items()
                     if all(x & deleted == word for x in key)}
        if label is not None:
            if deleted & group:
                if label:
                    return F(0)
            else:
                for copy in (0, 1):
                    state = apply_filter(state, group, label, copy)
                    denominator *= 2**pop(group)
    # Swap A across the copies and trace C separately.
    return F(sum(v for (i, j, k, l), v in state.items()
                 if k == ((i & C) | (j & A)) and l == ((j & C) | (i & A))), denominator)


# Method 2. Contract the nonnegative Pauli transfer. Pauli indices are
# binary X and Z masks. Their joint phase cancels in a squared modulus.
def boundary(rho, trace):
    return {(x, z): F(sum((-1)**pop(i & z) * rho.get((i, i ^ x), 0)
                          for i in range(16))**2, trace**2)
            for x, z in product(range(16), repeat=2)}


def network(tau, masks, labels):
    state = tau
    for gate, group, deleted, label in zip(GATES, GROUPS, masks, labels):
        # W fixes the identity and averages each nonidentity pair.
        sums = defaultdict(F)
        for (x, z), v in state.items():
            sums[x & ~gate, z & ~gate, bool((x | z) & gate)] += v
        out = {}
        for x, z in state:
            active = bool((x | z) & gate)
            out[x, z] = sums[x & ~gate, z & ~gate, active] / (15 if active else 1)
        if deleted:
            # Each deleted edge has v on either side. At a terminal both
            # spin overlaps with v are 1, giving the same contraction.
            sums = defaultdict(F)
            for (x, z), v in out.items():
                if not x & deleted:
                    sums[x, z & ~deleted] += v
            out = {(x, z): sums[x, z & ~deleted] if not x & deleted else F(0)
                   for x, z in out}
        if label is not None:
            for x, z in out:
                selected = False if deleted & group else 2*pop((x | z) & group) >= pop(group)
                if selected != label:
                    out[x, z] = F(0)
        state = out
    return sum(v for (x, z), v in state.items() if not (x | z) & C) / 2**pop(A)


def check_boundary(tau):
    for ones in subsets(ALL):
        value = sum(v for (x, z), v in tau.items() if not (x | z) & ~ones)
        assert value <= 2**pop(ones)
    print("All 16 product spin boundary tests passed")


def check_joins():
    checks = 0
    for size in range(1, 7):
        for s, t in product(range(1 << size), repeat=2):
            common = pop(s & t)
            # Enumerate individual Pauli strings, then compare against
            # the binomial tail times the unconstrained spin overlap.
            allowed = [range(4) if (s & t) >> i & 1 else (0,) for i in range(size)]
            counts = [0, 0]
            for string in product(*allowed):
                counts[2*sum(x != 0 for x in string) >= size] += 1
            for high in (0, 1):
                count = sum(comb(common, k)*3**k for k in range(common+1)
                            if (2*k >= size) == high)
                lhs = F(counts[high], 2**(pop(s)+pop(t)))
                assert lhs == F(count, 4**common * 2**pop(s ^ t))
                checks += 1
    print(f"Filtered spin joins: {checks} exact matches")


def check_circuit():
    rho, trace = initial()
    tau = boundary(rho, trace)
    check_boundary(tau)
    cases = 0
    for masks in [(0, 0, 0), (1, 0, 2), (0, 4, 1), (2, 2, 0), (3, 6, 3)]:
        total = network(tau, masks, (None, None, None))
        split = F(0)
        for labels in product((0, 1), repeat=2):
            labels += (None,)
            rhs = network(tau, masks, labels)
            split += rhs
            for outcomes in {(0, 0, 0), masks}:
                assert rhs == physical(rho, trace, masks, outcomes, labels)
                cases += 1
        assert split == total == physical(rho, trace, masks, (0, 0, 0), (None, None, None))
        print(f"Deleted masks {masks}, sum of four filtered moments = {total}")
    print(f"Conditional filtered moments: {cases} exact matches")


if __name__ == "__main__":
    check_joins()
    check_circuit()
