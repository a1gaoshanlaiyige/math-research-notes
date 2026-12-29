"""Exact small matrices and root checks for PROJECT18.md. Standard library only."""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def check(value):
    if not value:
        raise ArithmeticError("project18 check failed")


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(x):
    return sum(row[i] for i, row in enumerate(x))


def tp(x):
    return list(zip(*x))


def mul(x, y):
    out = [[0] * len(y[0]) for _ in x]
    for i, row in enumerate(x):
        for j, a in enumerate(row):
            if a:
                for k, b in enumerate(y[j]):
                    if b:
                        out[i][k] += a * b
    return out


def add(x, y, c=1):
    return [[a + c*b for a, b in zip(r, s)] for r, s in zip(x, y)]


def diff(x, y):
    return add(x, y, -1)


def sq(x):
    return sum(a*a for r in x for a in r)


def projection(columns):
    n = len(columns[0])
    out = [[0]*n for _ in range(n)]
    for v in columns:
        w = [a-b[0] for a, b in zip(v, mul(out, [[x] for x in v]))]
        h = sum(x*x for x in w)
        if h:
            out = add(out, [[F(a*b, h) for b in w] for a in w])
    check(mul(out, out) == out and [list(row) for row in tp(out)] == out)
    return out


def contract(i):
    ans = [[0]*8 for _ in range(8)]
    for j in range(8):
        if j & (1 << i):
            ans[j ^ (1 << i)][j] = (-1)**((j % (1 << i)).bit_count())
    return ans


def block(rows):
    return [sum((list(r) for r in pieces), []) for row in rows for pieces in zip(*row)]


def model():
    # Base degrees 0, 2, 3, 4. The two linear arrows have zero composite.
    # Both drops occur. No geometric realization assumed.
    zero = [[0]*8 for _ in range(8)]
    a, b, c = map(contract, range(3))
    f = add(a, b, 2)
    d = block([[zero]*4, [f, zero, zero, zero],
               [mul(diff(a, c), b), zero, zero, zero], [zero, f, zero, zero]])
    cs = [block([[x, zero, zero, zero], [zero, x, zero, zero],
                 [zero, zero, diff(zero, x), zero], [zero, zero, zero, x]])
          for x in (a, b, c)]
    check(sq(mul(d, d)) == 0)
    S, R = projection(tp(d)), projection(d)
    P = diff(diff(eye(32), S), R)
    L = tr(P)
    check(L == 32-2*tr(S) and tr(S) == tr(R) and 0 < L < 32)
    ys, losses, cross = [], [], []
    for x in cs:
        check(sq(add(mul(d, x), mul(x, d))) == 0)
        y = mul(P, mul(x, P))
        ys.append(y)
        losses.append(sq(diff(mul(P, x), mul(x, P))))
        cross.append(sq(mul(S, mul(x, R))))
        check(losses[-1] == L-2*sq(y))
    check(min(sum(cross), sum(losses)) > 0)
    for size in range(1, 4):
        for J in combinations(range(3), size):
            q = [[0]*32 for _ in range(32)]
            for i in J:
                q = add(q, mul(tp(cs[i]), cs[i]))
            budget = sum(losses[i]+2*cross[i] for i in J)
            check(budget == 2*tr(mul(diff(R, S), q)) <= 4*tr(S))
    # Three-edge path with k=D=2. Compare actual positive even moments
    # on V using the ambient matrix, with normalization by dim V.
    def moments(x, y, z, n):
        m = block([[x, y], [[[0]*len(x) for _ in x], z]])
        gram = mul(tp(m), m)
        value = eye(len(gram))
        for s in range(1, 7):
            value = mul(value, gram)
            yield F(tr(value), 2*n*4**s)
    for s, (mh, mf) in enumerate(zip(moments(*ys, L), moments(a, b, c, 8)), 1):
        check((mh-mf)**2 <= (3*s)**2*sum(losses)/L)
        check(sum(j*comb(s, j) for j in range(1, s+1)) == s*2**(s-1))
    print("Projection checks passed. H dimension", L, "loss", sum(losses),
          "cross term before doubling", sum(cross))


def branches():
    previous = F(0)
    for D in range(2, 15):
        b = D-1
        def z(y):
            return 1-y**b/2
        def residual(y):
            return 2*(1-y)-z(y)**b
        lo = F(0) if D < 5 else F(b, b+1)
        hi = F(1)
        check(residual(lo) > 0 and residual(hi) < 0)
        for _ in range(58):
            mid = (lo+hi)/2
            if residual(mid) >= 0:
                lo = mid
            else:
                hi = mid
        lower = 2-z(lo)**D-D*hi**b + b*lo**D
        upper = 2-z(hi)**D-D*lo**b + b*hi**D
        check(previous < lower < upper < 1)
        if D == 5:
            check(F(".94419533274") < lower < upper < F(".94419533276"))
        # Independent evaluation via 2-B, with x bracketed by lo^b and hi^b.
        bl = 2-F(D, 2)*hi**b*z(lo)**b-z(lo)**D-(1-z(hi)**b/2)**D
        bu = 2-F(D, 2)*lo**b*z(hi)**b-z(hi)**D-(1-z(lo)**b/2)**D
        check(max(lower, bl) < min(upper, bu))
        previous = upper
        print("D =", D, "c_D approximately", round(float(lower), 12))


if __name__ == "__main__":
    model()
    branches()
