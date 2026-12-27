"""Exact checks of the paired Fourier estimate and constants in RIGIDITY.md."""
from fractions import Fraction as Q
from random import Random
from triangle_check import tables

if not __debug__:
    raise SystemExit("Run without -O")


def constants():
    lo, hi = Q(1, 4), Q(1, 2)
    eta, lam = Q(1, 115), Q(1, 14)
    # For C1 the derivative of the difference is increasing and negative.
    # For C2 the second derivative after multiplying by b is increasing and negative.
    assert -Q(119, 2)*(1-hi)+6 < 0
    assert Q(119, 4)*(-4+6*hi)-9 < 0
    for b in (lo, hi):
        for cost in (4-2*b, 2/b-2+3*b/2):
            assert Q(119, 4)*(1-b)**2-3*cost+3-4*eta > 0
    lower, upper = Q(1, 2)-2*eta, Q(1, 2)+2*eta
    assert upper < Q(3, 4)**2
    assert (Q(1, 4)-5*eta)/upper > Q(3, 8)
    assert 5/lower < Q(52, 5)
    assert 2*(2+Q(52, 5)) < 25
    x = Q(23, 10)
    assert 2*(2+x) < 9
    assert Q(52, 5)*eta < Q(91, 1000)
    assert x/2-3*x*x*eta > 1
    assert Q(91, 2000)-3*Q(91, 1000)**2 > eta
    assert 1-Q(69, 20)*lam > Q(1, 100)
    a = Q(1, 8)-Q(15, 64)*lam+Q(3, 8)*lam**2
    assert 1-lam-115*lam*a > Q(1, 50)


def pairs():
    # Independent finite grid check at the four vertices of the rectangle.
    cases = 0
    for i in range(8, 17):
        b = Q(i, 32)
        cost = max(4-2*b, 2/b-2+3*b/2)
        for j in range(33):
            for k in range(33):
                if not abs(j-k) <= i <= j+k:
                    continue
                x, y = Q(j, 32), Q(k, 32)
                lhs = (1-x)**2+(1-y)**2
                for m, n in ((0, 0), (0, 1), (1, 0), (1, 1)):
                    assert lhs >= (m+n)*(1+(1-b)**2)-cost*(m*x+n*y)
                    cases += 1
    return cases


def samples():
    rng = Random(20261228)
    cases = 0
    for d in range(1, 5):
        s, q = tables(d)
        space = range(s*s)
        for _ in range(16):
            # Perturb a translated extremizer, including some mass off its support.
            z = rng.randrange(s*s)
            mass = [5000*int((x ^ z) < 2*s) for x in space]
            for _ in range(2*s):
                mass[rng.randrange(s*s)] += rng.randrange(8)
            n = sum(mass)
            R = s*sum(m*m for m in mass)
            h = -sum(ax*sum(ay*q[x][y] for y, ay in enumerate(mass))
                     for x, ax in enumerate(mass) if ax)
            eta = Q(1, 4)+Q(3*R-4*h, 2*n*n)
            assert 0 <= eta <= Q(1, 115)
            hat = [sum(a*q[u][x]*q[0][x]*q[0][u] for x, a in enumerate(mass))
                   for u in space]
            assert all(not 2*n <= 4*abs(c) <= 3*n for c in hat)
            W = [u for u in space if 4*abs(hat[u]) > 3*n]
            assert len(W) == s//2 and all(q[0][u] == 1 for u in W)
            D = {x for x in space if all(hat[u]*q[u][x]*q[0][x]*q[0][u] > 0 for u in W)}
            assert D == {x ^ z for x in range(2*s)}
            outside = Q(sum(mass[x] for x in space if x not in D), n)
            inside = sum(abs(Q(mass[x], n)-Q(1, 2*s)) for x in D)
            assert outside <= Q(23, 10)*eta and inside**2 <= 9*eta
            cases += 1
    return cases


if __name__ == "__main__":
    constants()
    print("Paired Fourier inequalities:", pairs())
    print("Perturbed cosets recovered:", samples())
