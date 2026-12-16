"""Finite checks of (5) and (8) in one-valuation-and-a-product-table.md.
Scan the actual exponents and quotients, independently of the proposed spectrum.
"""

from itertools import product
from collections import defaultdict


def check(B, a, s):
    A = B**a
    d = 2 * s * s + 2
    Q = A * A
    L = A**d - 1
    xs = {sum(c * Q**i for i, c in enumerate(x)): x for x in product(range(A), repeat=s)}
    ys = {
        1 + A * sum(c * Q ** (s * i) for i, c in enumerate(y)): y
        for y in product(range(A), repeat=s)
    }
    # 1 <= quotient < L follows from Z < LP and V. Scan all such integers.
    quotients = [k for k in range(1, L) if k % B]
    found = defaultdict(list)
    P = 1
    for h in range(2 * a * d * L):
        if P % L == 1:
            X = (P // L) % L
            if X in xs:
                if not (P >= 1 + L * X):
                    raise ValueError("Check failed: P >= 1 + L * X")
                for k in quotients:
                    Z = P * k
                    W = Z % L
                    H = (Z // L) % L
                    if W in ys and H >= X and (H - X) % A == 0 and Z >= W + L * H:
                        R = (H - X) // A
                        if R < Q ** (s * s):
                            found[X, W, R].append(h)
        P *= B
    count = hits = 0
    for X, x in xs.items():
        for W, y in ys.items():
            for R in range(Q ** (s * s)):
                count += 1
                ok = all(
                    R // Q ** (i + s * j) % Q == x[i] * y[j]
                    for i, j in product(range(s), repeat=2)
                )
                expected = [a * d * X, a * d * (X + L)] if ok else []
                if not (found.pop((X, W, R), []) == expected):
                    raise ValueError("Check failed: found.pop((X, W, R), []) == expected")
                hits += ok
    if not (not found):
        raise ValueError("Check failed: not found")
    print("B,a,s", B, a, s, "h in [0,%s)" % (2 * a * d * L), "tables", count, "valid", hits)


if __name__ == "__main__":
    for args in [(2, 1, 1), (3, 1, 1), (4, 1, 1), (5, 1, 1), (2, 2, 1), (2, 1, 2)]:
        check(*args)
