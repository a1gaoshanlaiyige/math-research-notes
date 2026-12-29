"""Rational checks for CENTRAL16.md. Run python3 -S central16_check.py."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def normal_bounds():
    def atan(k, length):
        return sum(F((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(length))
    lo = 16*atan(5, 12)-4*atan(239, 5)
    hi = 16*atan(5, 13)-4*atan(239, 4)
    l, u = F('.3989422804'), F('.3989422805')
    check(2*hi*l*l < 1 < 2*lo*u*u, 'Machin')

    @lru_cache(None)
    def normal(x, upper, integral=False):
        # For x <= 4 both alternating tails decrease past term 8.
        check(0 <= x <= 4, 'normal domain')
        v = sum((-x*x/2)**i/factorial(i)*(x/(2*i+1) if integral else 1)
                for i in range(61 if upper else 60))
        check(v > 0, 'positive truncated sum')
        return (u if upper else l)*v

    def d(x):
        return normal(x, False)

    def D(x):
        return normal(x, True)

    def p(x):
        return F(1, 2)+normal(x, False, True)

    def P(x):
        return F(1, 2)+normal(x, True, True)

    a = F(27, 40)
    check(2*p(a)-1 > F(1, 2), 'central probability')
    check(2*a*d(a)/(2*P(a)-1) > F('.856'), 'center height')

    L, U = F('.1'), F(4)
    x0, x1 = F('.4775614'), F('.4775616')
    y0, y1 = F('1.36319228'), F('1.36319274')
    for x, y, z in ((x0, y0, F('1.36319229')), (x1, F('1.36319273'), y1)):
        check(L < x < y < z < U, 'endpoint order')
        check(2*(P(y)-p(x)) < p(U)-P(L), 'q lower')
        check(2*(p(z)-P(x)) > P(U)-p(L), 'q upper')
        if x == x0:
            check(2*(D(x)-d(z)) < d(L)-D(U), 'p lower')
        else:
            check(2*(d(x)-D(y)) > D(L)-d(U), 'p upper')

    t0, t1 = F('.687639'), F('.687641')
    check(x1 < t0 < t1 < y0, 'maximizer domain')
    check(d(t0) > 2*D(x0)-d(L) and D(t1) < 2*d(x1)-D(L), 'maximizer')
    theta = 2*(L*d(L)-U*D(U)-2*x1*D(x0)+2*y0*d(y1))
    k = 2*(2*P(x1)-p(L)-p(t0))
    check(theta > F('.2573') and k < F('.1462'), 'kernel bounds')
    gamma = F('.856')/2+F('.2573')/(2*F('.1462'))
    c = F('.505')/2+F('.505')/(2*F('.1462'))
    check(gamma > F('1.30') and 1+4*gamma-c > F('4.24'), 'rank gain')
    # log 2 = 2 atanh(1/3). Bound exp from above by a geometric tail.
    log2 = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(12))
    for coeff, target in [(8, F('.181')), (64, F('2.261'))]:
        e = sum(target**i/factorial(i) for i in range(30))
        e += target**30/factorial(30)/(1-target/31)
        check(coeff*log2**2 > hi*F('1.01')**2*e, 'tail logarithm')
    print('gamma =', gamma, 'constant =', 1+4*gamma-c)


def splines():
    # Work in coordinates sqrt(n)*x on each reflected pair of tents.
    for n in range(2, 51):
        N = n+1
        for j in range(1, N):
            tent = [min(i*(N-j), j*(N-i)) for i in range(N+1)]
            h = [x+y for x, y in zip(tent, reversed(tent))]
            right = 2*N*h[N//2]
            for i in range(N//2+1, N):
                y = 2*i-N
                drop = 2*h[i]-h[i-1]-h[i+1]
                check(drop >= 0, 'concavity')
                right += y*(N-y)*drop
            check(4*sum(h) == right, 'area formula')
    for power in range(3):
        k = power+1
        integral = (1-2*(F(3, 4)**k-F(1, 4)**k))/k
        check(integral == (F(1, 16) if power == 2 else 0), 'quarter test')


if __name__ == '__main__':
    normal_bounds()
    splines()
    print('Finite checks passed.')
