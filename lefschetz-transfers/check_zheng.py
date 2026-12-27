"""Check zheng-residues.md and the finite tables of zheng-inertia.md.
Requires Python 3.10+ and SymPy.
Run with --recount to compile the C++ program and compare all 280 rows.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import sympy as sp

HERE = Path(__file__).resolve().parent
GAMMA = (27, -36, 12, -4, 1)
# p, t -> first half of p*Q(T), discriminant square class of NS over F_(p^2).
EXPECTED = {
    (5, 2): ([5, 5, 5, 7, 6, 2, 1, 2, 2, 4, 3], -1),
    (7, 2): ([7, 0, 0, -2, -1, 0, -4, -1, 1, 0, 2], -7),
    (7, 3): ([7, 0, 7, -9, 3, -10, 4, -8, 8, -4, 12], -66),
    (7, 4): ([7, 7, 7, 12, 10, 7, 6, -2, -4, -7, -14], -2),
    (11, 6): ([11, 0, 5, 4, 4, 4, 8, 3, 4, 1, 10], -1),
    (11, 7): ([11, 22, 25, 19, 19, 25, 30, 28, 26, 34, 38], -129),
    (11, 8): ([11, 11, 9, 3, -6, -6, -5, -6, 2, 14, 11], -65),
    (13, 3): ([13, -26, 26, -28, 33, -37, 28, -6, -4, 4, -4], -187),
    (13, 5): ([13, 13, 26, 15, 14, 9, 6, 13, 16, 26, 27], -329),
    (13, 8): ([13, -26, 26, -24, 21, -22, 19, -1, -10, 15, -20], -13),
    (13, 9): ([13, 0, 0, 9, 4, -3, 8, 2, 0, 4, -2], -3),
    (13, 10): ([13, 13, 0, -4, -16, -18, -11, -16, 6, 27, 24], -3),
    (13, 11): ([13, 13, 13, 23, 21, 16, 24, 22, 24, 26, 26], -26),
    (13, 12): ([13, 0, 0, -15, 13, -4, 5, -17, 17, -13, 10], -102),
}
PRIMES = (5, 7, 11, 13)


def accepted(residues):
    return len({EXPECTED[p, t][1] for p, t in zip(PRIMES, residues)
                if (p, t) in EXPECTED}) >= 2


def simple_part(t):
    ans = 1
    for p, e in sp.factorint(abs(t)).items():
        if p >= 5 and e == 1:
            ans *= p
    return ans


def census(traces):
    ok = {t for t in range(5005) if accepted(t % p for p in PRIMES)}
    good = {t for t in ok if all(t % p > 1 for p in PRIMES)}
    assert len(ok) == 2261 and len(good) == 973
    assert {n for n in range(35) if n % 5 == 2 and n % 7 in (2, 3, 4)} == {2, 17, 32}
    assert all(t in ok for t in range(5005) if t % 35 in (2, 17, 32))
    assert 3 in good and 6 not in ok
    assert sum(accepted(t) for t in product(*(range(p+1) for p in PRIMES))) == 3094
    assert sum((1-s*s) % 5005 in ok for s in range(5005)) == 2436
    assert sum((1+r) % 5005 in ok and all(r % p for p in PRIMES)
               for r in range(5005)) == 1554
    # First multiples in the residue set, for zheng-products.md.
    K = {r: next(k for k in range(1, 7) if (1+k*r) % 5005 in ok)
         for r in range(5005) if all(r % p for p in PRIMES)}
    assert Counter(K.values()) == {1: 1554, 2: 844, 3: 232, 4: 232, 5: 16, 6: 2}
    assert sum(F(1, k) for k in K.values())/len(K) == F(31723, 43200)
    assert [r for r in K if K[r] == 6] == [1446, 2931]
    base = [2, 3, 7, 8, 11, 12, 157]
    small = [2, 3, 7, 5, 11, 13]
    assert min(ok) == 2
    assert [min(t for t in ok if (t-1) % p == 0) for p in small] == base[1:]
    assert all(sp.factorint(t-1).get(p, 0) % 2 == 1 for t, p in zip(base[1:], small))
    assert all(set(sp.factorint(t-1)).issubset(small) for t in base)
    assert len({t % 11 for t in base[:3]}) == 3 and min(t % 11 for t in base[:3]) > 1
    # Compare the exact formula to the rank of the whole signature matrix for all prefixes.
    pivots = {}
    prime_idx = {p: i+1 for i, p in enumerate(sp.primerange(2, 5005))}
    starts = Counter(base)
    starts.update(1+p*K[p % 5005] for p in prime_idx if p > 13)
    expected_rank = 0
    for t in range(2, 5006):
        if t % 5005 in ok:
            mask = 1 + sum((e % 2) << prime_idx[p] for p, e in sp.factorint(t-1).items())
            while mask and mask.bit_length() in pivots:
                mask ^= pivots[mask.bit_length()]
            if mask:
                pivots[mask.bit_length()] = mask
        expected_rank += starts[t]
        assert len(pivots) == expected_rank, t
    print(f"Determinant rank for every bound 2..5005 passed. Rank at 5005: {expected_rank}")
    for p in PRIMES:
        assert len({tuple(traces[p, a, t] for a in (2, 4, 6))
                    for t in range(2, p)}) == p-2
    assert [t for t in range(2, 32) if t in ok and simple_part(t)*simple_part(t-1) >= t
            ] == [7, 11, 17, 22, 23, 29, 30, 31]
    print("CRT: 2261/5005 integers, 3094/8064 projective classes, 973 good at all four primes")
    # Euler characteristics of the fixed sets of the weighted rotation.
    chi = [21 if k == 0 else -6 if k % 9 == 0 else 3 if k % 3 == 0 else 0
           for k in range(27)]
    assert sum(z-1 for z in chi) == 0 and chi[9]-1 != 20
    # Exponents of the inverse monodromy at infinity, mod 36.
    exps = [(9*a+4*b) % 36 for a in (1, 2, 3) for b in (0, 1, 2, 4, 5, 7, 8)]
    assert len(set(exps)) == 21 and Counter(i % 2 for i in exps) == {0: 7, 1: 14}
    assert min(n for n in range(1, 37) if len({n*i % 36 for i in exps}) == 1) == 36


def boundary_check():
    q = sp.Symbol("q")
    rows = []
    for mask in range(1, 16):
        active = sum(1 << j for j, need in enumerate((1, 3, 6, 12, 8))
                     if mask & need == need)
        i, j = mask.bit_count(), active.bit_count()
        rows.append((i, active, (-1)**j * (q-1)**(i-j+1)))
    zero = sum((q-1)**i + c for i, _, c in rows)
    assert sp.expand(zero - q*((q-1)*(1+q+q*q)-q)) == 0
    # The support depends only on gcd(order,108). Include 1 for the full support.
    for d in sp.divisors(108):
        required = 31 if d == 1 else sum(1 << i for i, z in enumerate(GAMMA) if z % d)
        c = sum(weight for _, active, weight in rows if required & active == required)
        wanted = -q if d in (2, 3, 4, 6, 9, 12) else -1
        assert sp.expand(c-wanted) == 0, (d, c)


def direct(p, n, trace):
    """Independent count. For fixed y match the values of two univariate polynomials."""
    q = p**n
    f = {1: (0,), 2: (1, {5: 1, 7: 0, 11: 0, 13: 3}[p]),
         3: (1, 0, 1) if p <= 7 else (1, 4, 0)}[n]
    if n >= 2:
        assert all((x**n + sum(c*x**i for i, c in enumerate(f))) % p for x in range(p))
    digits = [tuple(x // p**i % p for i in range(n)) for x in range(q)]
    def vector(v):
        return sum(x % p * p**i for i, x in enumerate(v))
    def poly_mul(x, y):
        z = [0]*(2*n-1)
        for i, u in enumerate(digits[x]):
            for j, v in enumerate(digits[y]):
                z[i+j] += u*v
        for k in range(2*n-2, n-1, -1):
            for i, c in enumerate(f):
                z[k-n+i] -= c*z[k]
        return vector(z[:n])
    # Obtain a logarithm table by testing generators in the polynomial basis.
    for gen in range(2, q):
        powers = [1]
        u = gen
        while u != 1:
            powers.append(u)
            u = poly_mul(u, gen)
        if len(powers) == q-1:
            break
    assert len(powers) == q-1 and len(set(powers)) == q-1
    logs = [0]*q
    for i, v in enumerate(powers):
        logs[v] = i
    powers += powers
    def mul(x, y):
        return powers[logs[x]+logs[y]] if x and y else 0
    def plus(x, y):
        return ((x%p+y%p)%p + p*((x//p%p+y//p%p)%p)
                + p*p*((x//(p*p)+y//(p*p))%p))
    neg = [mul(x, p-1) for x in range(q)]
    cubes = [mul(mul(x, x), x) for x in range(q)]
    fourth = [mul(cubes[x], x) for x in range(q)]
    targets = {t: t*pow(27*pow(256, -1, p), 7, p) % p for t in range(2, p)}
    affine = Counter()
    for y in range(q):
        hist = Counter(plus(mul(cubes[y], z), cubes[z]) for z in range(q))
        lhs = [plus(fourth[x], neg[mul(cubes[x], y)]) for x in range(q)]
        for t, c in targets.items():
            affine[t] += sum(hist[u-u%p+(u+c)%p] for u in lhs)
    for t in targets:
        # The hyperplane w=0 has q+1 points.
        assert affine[t]-q*q == trace[p, n, t], (p, n, t)


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O")
    data = (HERE / "zheng_traces.txt").read_text()
    if "--recount" in sys.argv:
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "qcount"
            subprocess.run(["g++", "-std=c++17", "-Wall", "-Wextra", "-O3", "-fopenmp",
                            HERE / "zheng_count.cpp", "-o", path], check=True)
            assert subprocess.check_output([path], text=True) == data
        print("280 traces reproduced by C++17")
    rows = [tuple(map(int, line.split())) for line in data.splitlines()]
    traces = {(p, a, t): v for p, a, t, v in rows}
    assert len(rows) == len(traces) == 280
    boundary_check()
    for p in (5, 7, 11, 13):
        for n in range(1, 4):
            direct(p, n, traces)
    print("15 coordinate strata and 84 independent finite-field counts passed")
    x = sp.Symbol("T")
    # phi(n) >= sqrt(n/2) by multiplying the prime-power inequalities.
    orders = [n for n in range(1, 801) if sp.totient(n) <= 20]
    cycl = [sp.Poly(sp.cyclotomic_poly(n, x), x, domain=sp.QQ) for n in orders]
    for p, t in [(p, t) for p in PRIMES for t in range(2, p)]:
        sign = 1 if pow(1-t, (p-1)//2, p) == 1 else -1
        a = [F(0)] + [F(traces[p, i, t], p**i)-sign**i for i in range(1, 11)]
        c = [F(1)]
        for j in range(1, 11):
            c.append(-sum(a[i]*c[j-i] for i in range(1, j+1))/j)
        coeffs = c+c[-2::-1]
        poly = sp.Poly.from_list(coeffs, x, domain=sp.QQ)
        passed = all(poly.gcd(f).degree() == 0 for f in cycl)
        assert passed == ((p, t) in EXPECTED), (p, t)
        if not passed:
            continue
        expected, sq = EXPECTED[p, t]
        assert [p*z for z in c] == expected
        assert sq < 0 and all(k == 1 for k in sp.factorint(-sq).values())
        disc = -sum(coeffs)*sum((-1)**i*z for i, z in enumerate(coeffs))
        u = disc/sq
        assert u > 0 and all(isqrt(v)**2 == v for v in [u.numerator, u.denominator])
        print(f"p={p}, t={t}: sign {sign:+}, -Q(1)Q(-1)={disc}, square class {sq}")
    census(traces)
    # No omitted order with bounded Euler totient in the cyclotomic check.
    assert max(orders) == 66
    print("All checks passed.")


if __name__ == "__main__":
    main()
