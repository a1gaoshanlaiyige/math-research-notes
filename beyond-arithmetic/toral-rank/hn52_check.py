"""Bounds on the second column after removing the coefficient annihilator."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

from density_check import clear
from finite49_check import cycles
from relaxation_check import add, check


R = 52


def C(q):
    return comb(R, q)


@lru_cache(maxsize=8192)
def slope(q, bound, d0):
    """Return slope and constant loss for a_(q-1) - a_q."""
    check(2 <= q < R and 0 <= d0 < q and d0 <= bound <= 5, 'second column')
    gamma = Q(C(q+1), C(q))
    b = gamma/(R-d0)
    y = b
    for d in range(1, R+1):
        tail = Q(comb(min(R, d0+d), q+1), C(q))
        rank = Q(C(q-1)-(comb(R-d, q-1-d) if q-1 >= d else 0), C(q))
        y = max(y, min(d-rank, bound-d0+tail)/d)
    check(y >= (bound-d0+gamma)/R and b <= y < 1, 'density cap')
    c = Q(R, q*(R-q+1))
    s = c*((1-c)*(1-b-y)-c*b*y)/((1-c+c*y)*(1-c+c*b))
    loss = Q(C(q), C(q-1))-gamma-c*(1-b)/(1-c+c*b)*gamma
    check(loss >= 0 and s > 0, 'chord')
    return s, loss


def S(names, j, cap, d0):
    """Low branch with specified d0, and high branch independent of d0."""
    idx = {name: i for i, name in enumerate(names)}
    check((2, R, 2) in idx and (2, R+1, 2) not in idx, 'rank 52 only')
    check(17 <= j <= 30 and type(d0) is int and 0 <= d0 <= cap <= 4, 'split')

    def A(q):
        return cycles(R, idx, 2, q, 3)

    lo = [clear(add({0: cap*C(j)}, A(j), 1, -1))]
    hi = [add(lo[0], {}, -1)]
    if d0:
        for q in range(d0, R+1):
            lo.append(add(A(q), {0: -d0*C(q)}))
    bound = Q(cap)
    for q in range(j+1, 40):
        bound = min(bound*Q(q*q, q*q-1), cap*Q(q*(j+1), j*(q+1)))
        s, loss = slope(q, bound, d0)
        row = add(A(q-1), A(q), C(q), -(1+s)*C(q-1))
        lo.append(clear(add(row, {0: (s*d0+loss)*C(q-1)*C(q)})))
        # Round the resulting upper bound up to 1/10000 for the next step.
        bound = d0+(bound*Q(q*q-1, q*q)-d0+loss)/(1+s)
        bound = Q(-(-bound*10000 // 1), 10000)
    return lo, hi
