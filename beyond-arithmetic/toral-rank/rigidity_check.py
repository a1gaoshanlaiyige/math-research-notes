"""Recover exterior blocks after mixing them, using arithmetic modulo 101.

Keys are (source, target, mask of a form multiplying on the right).
A label (i, role, a) indexes a basis vector of L_i = C_i + C_{i+1}.
"""
from collections import defaultdict
from itertools import product
from random import Random

MOD = 101


def add(A, B, factor=1):
    out = A.copy()
    for k, x in B.items():
        out[k] = (out.get(k, 0)+factor*x) % MOD
        if not out[k]:
            del out[k]
    return out


def compose(B, A):
    # B after A. Both forms go to the right of the input.
    by_source = defaultdict(list)
    for (src, dst, mask), x in B.items():
        by_source[src].append((dst, mask, x))
    out = defaultdict(int)
    for (src, mid, u), a in A.items():
        for dst, v, b in by_source[mid]:
            if u & v:
                continue
            sign = (-1)**sum((u >> (j+1)).bit_count() for j in range(v.bit_length()) if (v >> j) & 1)
            out[src, dst, u | v] += sign*a*b
    return {k: x % MOD for k, x in out.items() if x % MOD}


def conjugate(N, T, n):
    part = out = add(N, compose(T, N))
    for j in range(1, n+1):
        part = compose(part, T)
        out = add(out, part, (-1)**j)
    # A_(-1) and B_n are absent.
    return {k: v for k, v in out.items() if k[0][0] >= 1 and k[1][0] < n}


def check(c, rng):
    n = len(c)-2
    L = [[(i, r, a) for r in range(2) for a in range(c[i+r])] for i in range(n+1)]
    d = {((i, 0, a), (i-1, 1, a), 0): 1 for i in range(1, n+1) for a in range(c[i])}
    s = {(b, a, 0): 1 for a, b, _ in d}
    assert not compose(d, d)
    T = {}
    for u in range(1, 1 << (n-1)):
        for i in range(n+1-u.bit_count()):
            for a, b in product(L[i], L[i+u.bit_count()]):
                if rng.randrange(4) == 0:
                    T[a, b, u] = rng.randrange(1, MOD)
    N = conjugate(d, T, n)
    changed = N != d
    for k in range(1, n):
        R = {(a, b, u): x for (a, b, u), x in N.items() if u.bit_count() == k}
        rel = add(compose(d, R), compose(R, d))
        assert all(not (2 <= a[0] <= n-k) for a, b, u in rel)
        first = {key: x for key, x in R.items() if key[0][0] == 1}
        S = add({}, compose(first, s), -1)
        for i in range(1, n-k+1):
            rhs = {key: x for key, x in add(R, compose(S, d)).items() if key[0][0] == i}
            lift = compose(s, rhs)
            assert compose(d, lift) == rhs
            S = add(S, lift)
        N = conjugate(N, S, n)
        assert all(not u or u.bit_count() > k for _, _, u in N)
    assert N == d
    return changed


if __name__ == "__main__":
    rng = Random(20261228)
    changed = 0
    for n in range(2, 8):
        for j in range(7):
            c = [0] + [1 if not j else rng.randrange(3) for _ in range(n)] + [0]
            changed += check(c, rng)
    assert changed > 20
    print("All 42 exterior block reductions passed, including", changed, "nontrivial mixtures.")
