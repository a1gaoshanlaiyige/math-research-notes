"""Rational enclosures for the two D=5 integrals in SPECTRUM17.md."""
from fractions import Fraction as Q


def bracket(left, right, f, rising):
    # Endpoints are decimal strings, so the calculation is entirely rational.
    a, b = Q(left), Q(right)
    sign = 1 if rising else -1
    assert a < b and sign*f(a) < 0 < sign*f(b)
    return a, b


def g(y):
    return 2-16*y**3+15*y**4


def t(y):
    return 2*(1-y)/(1-y**4/2)**4


def f(y):
    return 1-(1-y**4/2)**5


def p(y):
    return 5*y**4-4*y**5


if __name__ == '__main__':
    a, A = bracket('.74772965630445', '.74772965630446', g, False)
    b, B = bracket('.84806977858718', '.84806977858719', g, True)
    tmin, tmax = 2*(1-A)/(1-a**4/2)**4, 2*(1-a)/(1-A**4/2)**4
    assert 0 < tmin < tmax < 1 < t(b)
    l, L = bracket('.70355751852634', '.70355751852636', lambda x: t(x)-1, False)
    r, R = bracket('.87749087494865', '.87749087494866', lambda x: t(x)-1, False)
    w, W = Q('.8848632243712'), Q('.8848632243715')
    assert t(W) < tmin < tmax < t(w)
    assert 0 < l < L < a < A < Q(4,5) < b < B < r < R < w < W < 1
    lo, hi = 1+f(r)-p(R), 1+f(R)-p(r)
    assert Q('.94419533274') < lo < hi < Q('.94419533276')
    dlo = lo+tmin*(f(w)-f(A))-p(W)+p(a)
    dhi = hi+tmax*(f(W)-f(a))-p(w)+p(A)
    assert Q('.94280795785') < dlo < dhi < Q('.94280795786')
    assert 0 < hi-dlo < Q('.001388')
    print('D=5 exact rational brackets for both integrals passed.')
