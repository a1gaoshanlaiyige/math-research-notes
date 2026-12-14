"""Exact ninth-order graph expansion. Run beside eight_check.py, standard library only."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import lcm
from eight_check import bits, canonical, on_sum_zero, shapes

if not __debug__:
    raise SystemExit("Please run without -O.")

S = 256


def rooted_graphs(n):
    """Append a vertex of maximum degree and undo the root multiplicity."""
    gs = {(): 1}
    for j in range(n):
        nxt = Counter()
        den = lcm(*range(1, j+2))
        for g, mass in gs.items():
            degrees = tuple(x.bit_count() for x in g)
            parity = sum(degrees)//2 % 2
            maximum = max(degrees, default=0)
            high = sum(1 << i for i, x in enumerate(degrees) if x == maximum)
            for r in range(1 << j):
                d = r.bit_count()
                if j == n-1 and d % 2 != parity:
                    continue
                if d < maximum or (d == maximum and r & high):
                    continue
                child = tuple(x | (((r >> i) & 1) << j) for i, x in enumerate(g))+(r,)
                largest = sum(x.bit_count() == d for x in child)
                nxt[canonical(child)] += mass*(j+1)*(den//largest)
        assert all(v % den == 0 for v in nxt.values())
        gs = {g: v//den for g, v in nxt.items()}
        assert sum(gs.values()) == 1 << (j*(j+1)//2-(j == n-1))
    return gs


def rank(rows):
    piv = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in piv:
                piv[i] = x
                break
            x ^= piv[i]
    return len(piv)


def matrix_rank(mat, rows, cols):
    return rank(mat[b.bit_length()-1] & cols for b in bits(rows))


def reduce_even(g, odd):
    """Eliminate the alternating block by symmetric two-by-two pivots."""
    even = ((1 << len(g))-1) ^ odd
    rows = list(g)
    r0 = 0
    for b in bits(even):
        i = b.bit_length()-1
        if not rows[i] & even:
            continue
        c = (rows[i] & even) & -(rows[i] & even)
        j = c.bit_length()-1
        assert b != c
        x, y = rows[i], rows[j]
        for a in bits(x):
            rows[a.bit_length()-1] ^= y
        for a in bits(y):
            rows[a.bit_length()-1] ^= x
        even ^= b | c
        r0 += 2

    def compress(bit):
        z = rows[bit.bit_length()-1]
        return sum(1 << i for i, a in enumerate(bits(odd)) if z & a)

    # K is stored without the diagonal of ones, which never enters a cut.
    K = tuple(compress(i) for i in bits(odd))
    H = tuple(sorted({compress(i) for i in bits(even)}-{0}))
    return r0, K, H


def cuts(mask):
    a = mask
    while a:
        b = mask ^ a
        if a > b:
            yield a, b
        a = (a-1) & mask


def residual_rank(K, H, mask):
    """Best rank on a partition, restricted to the two homogeneous kernels."""
    n = len(K)
    best = 0
    for left, right in cuts(mask):
        if min(left.bit_count(), right.bit_count()) <= best:
            continue
        r1 = rank(x & left for x in H)
        r2 = rank(x & right for x in H)
        if min(left.bit_count()-r1, right.bit_count()-r2) <= best:
            continue
        block = [x & right for x in H]
        for i in bits(left):
            block.append((K[i.bit_length()-1] & right)
                         | sum(1 << (n+j) for j, x in enumerate(H) if i & x))
        best = max(best, rank(block)-r1-r2)
    return best


@lru_cache(None)
def two_vertices(K, H, mu):
    """Seek a gain of at least one power of s over the old cut bound."""
    full = (1 << len(K))-1
    free = full
    for row in H:
        free &= ~row
    for b in bits(free):
        x = K[b.bit_length()-1]
        for c in bits(free & (b-1) & ~x):
            y = K[c.bit_length()-1]
            assert x.bit_count() % 2 == y.bit_count() % 2 == 1
            if 2+residual_rank(K, H+(x, y), full ^ b ^ c) > mu:
                return True
    return False


def analyze(g):
    full = (1 << len(g))-1
    odd = sum(1 << i for i, row in enumerate(g) if row.bit_count() % 2)
    even = full ^ odd
    t = odd.bit_count()
    if not t:
        return "constant", 0, 0, 0
    lap = [r | ((1 << i) & odd) for i, r in enumerate(g)]
    R = rank(lap)
    re = matrix_rank(lap, even, full)
    best = 0
    choices = []
    for a, b in cuts(odd):
        left, right = a | even, b | even
        e = (matrix_rank(lap, left, right)+2*re
             - matrix_rank(lap, even, left) - matrix_rank(lap, even, right))
        if e > best:
            best, choices = e, []
        if best == e:
            choices.append((a, b))
    e = best
    assert R >= e
    if e == R and R % 2:
        if e == 3 and t <= 6:
            r0, K, H = reduce_even(g, odd)
            if r0 == 2 and not H and all(z.bit_count() == t-1 for z in K):
                return "positive"+str(t), 0, 0, 0
        return "odd", 0, 0, 0
    if e == 2:
        typ = on_sum_zero(g, odd)
        if typ:
            return typ+str(t), 0, 0, 0
    assert e >= 2
    if 3 <= e <= 4:
        r0, K, H = reduce_even(g, odd)
        assert r0+rank(H) == re
        mu = e-r0-2*rank(H)
        if two_vertices(K, H, mu):
            return "improved"+str(e), 0, 0, F(30, S**e)

    # All optimized coefficients are chosen at S=256. For larger s,
    # keeping this choice can only decrease their contribution.
    def one_side(a):
        comp = full ^ a
        rho = 2*matrix_rank(lap, comp, full)-matrix_rank(lap, comp, comp)
        return F(a.bit_count(), S**(max(e, rho)-1))

    coarse = F(1, S**(e-1))+F(1, S**(R-1))
    local = F(2*t, S**(e-1))
    if e <= 4:
        local = F(t, S**(e-1))+min(one_side(a)+one_side(b) for a, b in choices)
    return "rest", coarse, local, 0


def certificate(gs):
    assert len(gs) == 137352
    templates = {canonical(g+(0,)): kind for g, kind in shapes().items()}
    totals, orbits = Counter(), Counter()
    coarse = local = extra = F(0)
    for g, mass in gs.items():
        if g in templates:
            name = templates[g]
            if name in ("stars", "leaves"):
                extra += F(20*mass, S**2)
        else:
            name, a, b, c = analyze(g)
            coarse += a*mass
            local += b*mass
            extra += c*mass
        totals[name] += mass
        orbits[name] += 1
    for name in sorted(totals):
        print(name, "orbits", orbits[name], "labelled", totals[name])
    print("Coarse, local, extra", coarse, local, extra)
    assert sum(totals.values()) == 2**35
    assert (totals["K4"], totals["K8"]) == (126, 9)
    assert (totals["positive2"], totals["positive4"], totals["positive6"]) == (
        193536, 619920, 303744)
    assert {key for key in totals if key[0] in "YZ"} == {"Y2", "Y4", "Y6", "Z4", "Z6", "Z8"}
    assert extra < 19 and coarse < 27 and local < 178
    for s in [256, 512]:
        credit = int(s == 256)
        lead = F(totals["K4"])+F(totals["K8"], 2)+credit*F(totals["positive4"], s*s)
        y2 = F(totals["Y2"], s)-credit*F(totals["positive2"], s*s)
        y6 = F(totals["Y6"], s)-credit*F(totals["positive6"], s*s)
        assert min(y2, y6) > 0
        cost = y2+F(totals["Y4"]+4*totals["pairs"], s)+F(3, 2)*y6
        cost += sum(F(t*totals["Z"+str(t)], 2*s**(t-1)) for t in (4, 6, 8))
        print("s =", s, "lead", lead, "special", cost)
        assert lead-cost-64 > F(1, 2)
    for m in (F(0), F(1, 2), F(17, 20)):
        assert 19*(1-m)+27 < 64*(1-m*m)*max(1, 2*m)
    assert 19+178 < 64*2*m*(1+m)
    print("Ninth order stability coefficient at least 1/2.")


if __name__ == "__main__":
    certificate(rooted_graphs(9))
