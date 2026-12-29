"""Ordered tangent-space budgets. See PREFIX55.md."""
from functools import lru_cache
from math import comb as C

from relaxation_check import check
from wide_check import loss

R = 55


@lru_cache(maxsize=250000)
def mixed(q, u, v, c, ell):
    best = loss(R, q, u, v, c)
    for a, b in ((u, v), (v, u)):
        M = N = B = 0
        for j in range(min(b+1, q)):
            M += C(b, j)*C(R-b, q-j)
            B += C(b, j)*C(R-b, q+1-j)
            z = C(b, j)*C(R-b, q-1-j)
            best = max(best, (R-a)*M-B-c*z-ell*N)
            N += z
    return best


@lru_cache(maxsize=250000)
def tail(q, u, v, c, ell):
    best = mixed(q, u, v, c, ell)
    if v < R:
        best = max(best, tail(q, u, v+1, c+1, ell))
    return best


@lru_cache(None)
def envelope(q, D, B, s, ell, defect=1):
    check(1 <= s <= min(B, D) and max(B, D) <= R, 'dimensions')
    check(1 <= defect <= s*D and s*(B-s) < R, 'budget')
    check(2 <= q <= R and ell >= 0, 'degree and cap')
    cost = s*(D+B-s)-defect

    @lru_cache(None)
    def visit(left, delta, c, umin, vmax):
        if not left:
            return 0
        best = R*C(R, q)+1
        for u in range(umin, (s*(B-s)-delta)//left+1):
            top = min(vmax, cost-c-delta-left*u)
            for v in range(top, -1, -1):
                value = tail(q, u, v, c+v, ell)
                if value >= best:
                    break
                rest = visit(left-1, delta+u, c+v, u, v)
                best = min(best, max(value, rest))
                if not best:
                    return 0
        return best

    value = visit(s, 0, 0, 0, R)
    check(0 <= value <= R*C(R, q), 'no profiles')
    visit.cache_clear()
    return value


def prefix(names, D, B, s, ell, defect=1):
    check((2, R, 2) in names and (2, R+1, 2) not in names, 'rank 55')
    for q in range(18, 29):
        value = envelope(q, D, B, s, ell, defect)
        if value:
            yield {0: R*C(R, q)-C(R, q+1)-value, names.index(2): C(R, q),
                   names.index((2, q, 2)): -1}
