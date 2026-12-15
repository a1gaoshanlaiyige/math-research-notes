#!/usr/bin/env python3
"""Check the three short examples in 'The exact conductor index of a sum of roots of unity'.

Run with Python 3.9 or newer, using only the standard library
    python3 conductor.py

Sources
    https://github.com/a1gaoshanlaiyige/math-research-notes/blob/main/cyclotomic/exact-conductor-index.md#L190-L204
    https://arxiv.org/pdf/2508.16732#page=3  (Herbig, prior bounds and context)

For (p,q) = (5,3), (7,3), (7,5) set N = 4pq and z = exp(2 pi i/N).
The input is i times the difference of the quadratic periods at p and q.
A negative term is a positive power of z because -i = z^(-N/4).
All computations use integer coordinates modulo the cyclotomic polynomial Phi_N.

The check uses standard cyclotomic field facts. In K_N = Q(z), the automorphisms
are z -> z^a for units a modulo N. For d dividing N, an element belongs to K_d
iff every such a congruent to 1 modulo d fixes it. Testing divisors suffices for
the conductor since K_N intersect K_m = K_gcd(N,m). Since N is even, all roots
of unity in K_N are powers of z. Sums allow repeated terms. The shortest-length
search is confined to K_N. To extend that conclusion to arbitrary roots of
unity requires the field lemma of section 2 (lines 52-54), not checked here.
These finite checks do not verify the proposed upper bound or maximality for
any length. A mismatch raises an exception even under python3 -O.
"""

from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(maxsize=None)
def cyclotomic(n):
    """Compute Phi_n by exact monic division of X^n - 1, low powers first."""
    poly = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d:
            continue
        divisor = cyclotomic(d)
        quotient = [0] * (len(poly) - len(divisor) + 1)
        for i in reversed(range(len(quotient))):
            factor = poly[i + len(divisor) - 1]
            quotient[i] = factor
            for j, coeff in enumerate(divisor):
                poly[i + j] -= factor * coeff
        require(not any(poly), f"Nonzero remainder at n={n}, d={d}")
        poly = quotient
    return tuple(poly)


def powers(n):
    """Return the distinct vectors for 1, z, ..., z^(n-1)."""
    modulus = cyclotomic(n)
    one = (1,) + (0,) * (len(modulus) - 2)
    roots = []
    v = one
    for _ in range(n):
        roots.append(v)
        shifted = (0,) + v[:-1]
        v = tuple(x - v[-1] * y for x, y in zip(shifted, modulus[:-1]))
    require(v == one and len(set(roots)) == n, f"Invalid root table for N={n}")
    return roots


def verify(p, q, expected_length, expected_index):
    n = 4 * p * q
    roots = powers(n)
    exponents = []
    for prime, sign in ((p, 1), (q, -1)):
        residues = sorted({a * a % prime for a in range(1, prime)})
        exponents.extend((sign * (n // 4) + j * (n // prime)) % n for j in residues)

    def conjugate(a):
        vectors = [roots[a * j % n] for j in exponents]
        return tuple(map(sum, zip(*vectors)))

    alpha = conjugate(1)
    units = [a for a in range(1, n) if gcd(a, n) == 1]
    require(len(units) == len(alpha), f"Degree mismatch for N={n}")
    fixed = {a for a in units if conjugate(a) == alpha}
    conductor = next(
        d for d in range(1, n + 1)
        if n % d == 0 and all(a in fixed for a in units if (a - 1) % d == 0)
    )
    require(conductor == n, f"Unexpected conductor {conductor} for N={n}")
    require(len(fixed) == expected_index, f"Unexpected stabilizer for N={n}")

    # Split every candidate shorter expression into two blocks of size at most 2.
    length = len(exponents)
    require(length == expected_length <= 5, f"Unexpected input length for N={n}")
    zero = (0,) * len(alpha)
    require(alpha != zero, f"Zero input for N={n}")
    pairs = {tuple(a + b for a, b in zip(u, v))
             for u, v in combinations_with_replacement(roots, 2)}
    sums = [{zero}, set(roots), pairs]
    for k in range(1, length):
        left, right = sums[k // 2], sums[k - k // 2]
        for u in left:
            if tuple(a - b for a, b in zip(alpha, u)) in right:
                raise ValueError(f"Shorter expression of length {k} for N={n}")

    print(f"N={n} powers={exponents} conductor={conductor} "
          f"fixed={len(fixed)}/{len(units)} index={len(fixed)} "
          f"length_in_K={length} distinct_pair_sums={len(pairs)} "
          f"stabilizer={sorted(fixed)}")


if __name__ == "__main__":
    verify(5, 3, 3, 4)
    verify(7, 3, 4, 6)
    verify(7, 5, 5, 12)
