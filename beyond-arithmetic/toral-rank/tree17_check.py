"""Exact small trees and rational polynomial calculations for TREE17.md."""
from fractions import Fraction as F
from math import comb


def check(condition):
    if not condition:
        raise ArithmeticError("verification failed")


def add(p, q):
    r = [0] * max(len(p), len(q))
    for i, a in enumerate(p):
        r[i] += a
    for i, a in enumerate(q):
        r[i] += a
    while len(r) > 1 and not r[-1]:
        r.pop()
    return r


def mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    r[i+j] += a*b
    return add(r, [0])


def power(p, n):
    r = [1]
    for _ in range(n):
        r = mul(r, p)
    return r


def complement(p):
    return add([1], [-a for a in p])


def root_polynomial(D, h, upper):
    x = [int(upper)]
    half = F(1, 2)
    for _ in range(h):
        z = power(complement(mul([half], x)), D-1)
        x = power(complement(mul([0, half], z)), D-1)
    return complement(power(complement(mul([half], x)), D))


def integral(p):
    return sum(F(a, i+1) for i, a in enumerate(p))


def check_bounds():
    for D, known in [(2, F(29, 48)), (3, F(11107, 17920)),
                     (4, F(17967811, 29818880))]:
        check(integral(root_polynomial(D, 1, False)) == known)
        b = D-1
        lam = [0, 0, F(1, 4), F(55, 100), F(4, 5)][D]
        s = F(2, D)
        check((F(b*b, 4)*(1-s/2)**(b-1))**b * s**(b-1) <= lam**b)
        # Bisection gives rigorous bounds on u and the decreasing function c(u).
        lo, hi = F(0), F(1)
        for _ in range(52):
            u = (lo+hi)/2
            if u + u**b/2 < 1:
                lo = u
            else:
                hi = u

        def value(y):
            return 2-D*y**b+(D-2)*y**D

        expected = {2: 666667, 3: 784610, 4: 873752}[D]
        check(F(2*expected-1, 2*10**6) < value(hi) <= value(lo)
              < F(2*expected+1, 2*10**6))
        if D == 3:
            check((lo+1)**2 <= 3 <= (hi+1)**2)
            # Reduction of 2-3u^2+u^3 modulo u^2+2u-2.
            check(add([10, -12, -3, 1], mul([2, -2, -1], [-5, 1])) == [0])
        previous = (0, 1)
        for h in range({2: 6, 3: 4, 4: 3}[D]):
            lower, upper = [integral(root_polynomial(D, h, flag))
                            for flag in (False, True)]
            check(previous[0] <= lower <= value(hi) <= value(lo) <= upper <= previous[1])
            check(upper-lower <= F(D, 2)*lam**h)
            previous = lower, upper
        print("D =", D, "h =", h, "bounds in millionths:",
              lower*10**6//1, -(-upper*10**6//1))
    u = F(797, 1000)
    check(u + u**4/2 < 1 and 4*u**6 > 1)


def tree(D, h, branches):
    # Vertex 0 is the root. Orient original edges away from the root.
    edges = []
    starts = [0]
    row_ids = {}
    for level in range(2*h+1):
        children = []
        for v in starts:
            for _ in range(D-1 if level else branches):
                w = len(edges)+1
                edges.append((v, w, level))
                children.append(w)
                if level % 2:
                    row_ids[w] = len(row_ids)
        starts = children
    return edges, row_ids


def rank(rows):
    # Each nonzero minor of a forest has a unique perfect matching.
    # Rank over F_2 therefore equals rank over Q with arbitrary edge signs.
    pivots = {}
    for v in rows:
        while v:
            i = v.bit_length()-1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def enumerate_tree(D, h, branches):
    edges, ids = tree(D, h, branches)
    n = len(ids)
    counts = [[0]*(n+1) for _ in range(2)]
    for mask in range(1 << len(edges)):
        # With a tree, the active row-column coefficient matrix from a
        # fixed root state can include disconnected pieces. Those cancel.
        lower = [0]*(n+1)
        upper = [0]*(n+1)
        for i, (v, w, level) in enumerate(edges):
            if ((mask >> i) & 1) == (level % 2):
                continue
            r, c = (v, w) if not level % 2 else (w, v)
            j = -1 if not r else ids[r]
            upper[j] |= 1 << c
            if level < 2*h:
                lower[j] |= 1 << c
        for early in range(1 << n):
            for flag, rows in enumerate((lower, upper)):
                base = [rows[i] for i in range(n) if early & (1 << i)]
                counts[flag][early.bit_count()] += rank(base + [rows[-1]]) - rank(base)
    for flag, values in enumerate(counts):
        p = [0]
        for i, value in enumerate(values):
            p = add(p, [0]*i + [F(value*(-1)**j*comb(n-i, j), 2**len(edges))
                               for j in range(n-i+1)])
        # A single branch suffices in the larger cases. Their root
        # contribution is independent conditional on the root priority.
        if branches == 1:
            p = complement(power(complement(p), D))
        check(p == root_polynomial(D, h, flag))
    print("Tree D =", D, "h =", h, "branches =", branches, "states =", 2**(len(edges)+n))


if __name__ == "__main__":
    check_bounds()
    for params in [(2, 0, 2), (2, 1, 2), (2, 2, 2), (3, 1, 1), (4, 1, 1)]:
        enumerate_tree(*params)
    print("Finite checks passed.")
