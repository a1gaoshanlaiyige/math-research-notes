"""Exact finite checks for the switched binary symplectic colouring. Python 3."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod

if not __debug__:
    raise SystemExit("Run without -O to keep verification enabled.")


def pairing(x, y, d):
    mask = (1 << d) - 1
    return bin(((((x >> d) & y) ^ ((y >> d) & x))) & mask).count("1") % 2


def lag(j):
    return prod((1 << i) + 1 for i in range(1, j + 1))


def bounds(d, k, b=0):
    n = k - 1
    h = min(n, d)
    r = min(n, max(0, d - b - 1))
    t = Q(lag(d), (1 << (d*n+n)) * lag(d-h))
    lower = t * Q(lag(d-h), lag(d-r))
    for i in range(r):
        lower *= 1 - Q(1, 1 << (d-b-1-i))
    return lower, t, 2*t


def quadratic(x, d):
    return (bin((x >> d) & x).count("1") ^ x ^ (x >> d)) & 1


def rank_bound(d, k, b=0):
    # Rank of k-1 independent uniform vectors in dimension m.
    m = max(0, d-b-1)
    counts = [1]+[0]*m
    for _ in range(k-1):
        new = [0]*(m+1)
        for r, n in enumerate(counts):
            new[r] += n * (1 << r)
            if r < m:
                new[r+1] += n * ((1 << m)-(1 << r))
        counts = new
    return sum(Q(n*lag(d), lag(d-r)) for r, n in enumerate(counts)) / (
        1 << ((k-1)*(d+1+m)))


def quadratic_red(d, k):
    # Direct clique recursion on actual label sets, ignoring the rank formula.
    zeros = [x for x in range(1 << (2*d)) if not quadratic(x, d)]
    def count(left, candidates):
        if left == 1:
            return len(candidates)
        return sum(count(left-1, [y for y in candidates
                                  if not pairing(x, y, d)]) for x in candidates)
    return Q(count(k-1, zeros), 1 << (2*d*(k-1)))


def gram_probs(d, n):
    """Count ordered tuples for zero and all-ones off-diagonal Gram data."""
    counts = [1] + [0]*d
    for _ in range(n):
        new = [0]*(d+1)
        for r, count in enumerate(counts):
            new[r] += count * (1 << r)
            if r < d:
                new[r+1] += count * ((1 << (2*d-r)) - (1 << r))
        counts = new
    zero = Q(sum(counts), 1 << (2*d*n))
    ones = Q(1, 1 << comb(n, 2))
    for i in range(n // 2):
        if i == d:
            ones = Q(0)
            break
        ones *= 1 - Q(1, 1 << (2*d-2*i))
    return zero, ones


def brute_grams(d, n):
    cnt = [0, 0]
    for xs in product(range(1 << (2*d)), repeat=n):
        colours = {pairing(x, y, d) for x, y in combinations(xs, 2)}
        for c in (0, 1):
            cnt[c] += 1-c not in colours
    return tuple(Q(v, 1 << (2*d*n)) for v in cnt)


def walsh(a):
    """Unnormalised Walsh-Hadamard transform."""
    step = 1
    while step < len(a):
        for start in range(0, len(a), 2 * step):
            for i in range(start, start + step):
                u, v = a[i], a[i+step]
                a[i], a[i+step] = u+v, u-v
        step *= 2


def all_clique_counts(d, j, c):
    """Simple j-cliques for every switch mask. Fix s(0)=0 by symmetry."""
    size = 1 << (2*d)
    coeff = [0] * (1 << (size-1))
    for subset in combinations(range(size), j):
        a, *rest = subset
        if any(pairing(x ^ a, y ^ a, d) != c for x, y in combinations(rest, 2)):
            continue
        terms = [(0, 1)]
        for x in rest:
            char = ((1 << a) ^ (1 << x)) >> 1
            sign = (-1)**(pairing(a, x, d) ^ c)
            terms += [(m ^ char, v*sign) for m, v in terms]
        for mask, value in terms:
            coeff[mask] += value
    walsh(coeff)
    divisor = 1 << (j-1)
    assert all(v >= 0 and v % divisor == 0 for v in coeff)
    return [v // divisor for v in coeff]


def direct_count(d, j, c, mask):
    """Independent check by direct enumeration of simple cliques."""
    size = 1 << (2*d)
    def edge(x, y):
        return (pairing(x, y, d) ^ (mask >> x) ^ (mask >> y)) & 1
    return sum(all(edge(x, y) == c for x, y in combinations(S, 2))
               for S in combinations(range(size), j))


def onto(k, j):
    return sum((-1)**(j-i) * comb(j, i) * i**k for i in range(j+1))



def psd_rank(matrix):
    """Exact Schur complements. A zero diagonal requires an entire zero row."""
    a = [list(map(Q, row)) for row in matrix]
    assert a == [list(row) for row in zip(*a)]
    rank = 0
    while a:
        pivot = a[0][0]
        assert pivot >= 0
        if pivot == 0:
            assert all(v == 0 for v in a[0])
            a = [row[1:] for row in a[1:]]
        else:
            rank += 1
            a = [[v-row[0]*col/pivot for v, col in zip(row[1:], a[0][1:])]
                 for row in a[1:]]
    return rank


def continuous_check(k):
    """Fourier blocks for the unrestricted conditional switch, d=2, k=4,5."""
    labels = range(16)
    H = [[(-1)**pairing(x, y, 2) for y in labels] for x in labels]
    # Coordinates of the translated first four labels: 0, a, r, r+b.
    C = {}
    signed = [0]*16
    for a, b, r in product(labels, repeat=3):
        s = r ^ b
        t = H[a][r]
        count = 0
        if H[a][s] == H[r][s] == t:
            count = 1 if k == 4 else sum(H[a][m] == H[r][m] == H[s][m] == t
                                       for m in labels)
        C[a, b, r] = count
        signed[a] += comb(k, 2)*t*count
    constant = 16*sum(C.values())
    alpha, beta = signed[0]-signed[1], signed[1]
    assert signed == [alpha+beta]+[beta]*15
    assert (constant, alpha, beta) == {
        4: (19456, 768, 48), 5: (65536, 6080, 1280)
    }[k]
    ranks = []
    for eta in labels:
        block = [[sum(H[eta][r]*C[a, b, r] for r in labels)
                  + (8 if k == 4 else 32)*(a == b)
                  - 8*(k == 5 and eta == 0)
                  for b in labels] for a in labels]
        ranks.append(psd_rank(block))
    if k == 5:
        assert ranks == [10]+[16]*15
        assert Q(constant+960*16-120*16**2, 16**6) == Q(49, 16384)
    else:
        assert ranks == [11]+[12]*15
        assert Q(constant, 8*16**4) == Q(19, 512)
    print("k =", k, "expansion =", (constant, alpha, beta),
          "PSD block ranks =", ranks, "total =", sum(ranks))


def main():
    for k in (4, 5):
        continuous_check(k)
    for d, n in [(0, 3), (1, 5), (2, 3), (2, 4), (3, 3)]:
        assert gram_probs(d, n) == brute_grams(d, n)
    for d in range(13):
        for k in range(2, 25):
            p0, p1 = gram_probs(d, k-1)
            lo, t, hi = bounds(d, k)
            assert t/12 <= lo <= rank_bound(d, k) <= p0/(1 << (k-1)) <= t
            assert p1 <= p0 and (p0+p1)/(1 << (k-1)) <= hi
            for b in range(d+1):
                assert rank_bound(d, k, b) >= bounds(d, k, b)[0] >= t / (4*lag(b+1))
    for d in range(1, 4):
        for k in range(2, 6):
            assert quadratic_red(d, k) == rank_bound(d, k)
    print("Direct quadratic counts verified in 12 cases.")
    print("Gram enumeration and 276 parameter pairs verified.")
    d = 2
    size = 1 << (2*d)
    masks = range(1 << (size-1))
    counts = {(j, c): all_clique_counts(d, j, c)
              for c in (0, 1) for j in range(1, 7)}
    print("k  min_mono  numerator/16^k  minimizers  mask  fair_switch  exact_red_min")
    for k in range(3, 7):
        weights = [onto(k, j) for j in range(k+1)]
        red = [sum(weights[j]*counts[j, 0][m] for j in range(1, k+1))
               for m in masks]
        mono = [red[m]+onto(k, k)*counts[k, 1][m] for m in masks]
        best = min(mono)
        m = mono.index(best)
        for c in (0, 1):
            for j in range(1, k+1):
                assert counts[j, c][m] == direct_count(d, j, c, m << 1)
        lo = rank_bound(d, k)
        qm = sum(quadratic(x, d) << x for x in range(size))
        assert red[qm >> 1] == min(red) and Q(min(red), size**k) == lo
        assert mono[qm >> 1] == best
        assert (best, mono.count(best)) == {
            3: (1216, 32768), 4: (3456, 6), 5: (3136, 6), 6: (2496, 6)
        }[k]
        fair = sum(gram_probs(d, k-1)) / (1 << (k-1))
        print(k, Q(best, size**k), f"{best}/{size**k}", mono.count(best),
              hex(m << 1), fair, lo)


if __name__ == "__main__":
    main()
