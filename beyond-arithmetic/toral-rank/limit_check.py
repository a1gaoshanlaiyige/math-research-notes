"""Rational checks for LIMIT.md. No spectral sequence calculations here."""
from fractions import Fraction as F


def check(ok):
    if not ok:
        raise ArithmeticError("LIMIT.md arithmetic")


def linear():
    # Up to o(n), use nonnegative variables and moment slack a.
    # t = v/2 + 2w + 3y + 4g + 3z/2 + a,   h6 = o(n).
    for i in range(8):
        u, v, x, w, y, z, g, a = [F(j == i) for j in range(8)]
        t = v/2 + 2*w + 3*y + 4*g + 3*z/2 + a
        n, m, ell, s = t+x+y+g, u+w+z+g, t+v+w+y, 2*(u+x)
        h = 2*m+s
        check(u >= max(0, (h-2*n)/4, s/2-n, m-2*n/3))
        check(t >= 3*(n-s/2+u)/4)
        check(v >= max(0, ell-n-m, (4*ell-6*n)/3))
        check(ell <= 3*n)


def constants():
    gamma = F(2015, 10**6)
    z = F(237, 10000)
    tau = 1/(1+950*z)
    check(2*(1-F(224, 10)*z)/464 > gamma)
    check(2*(1-tau)/950 == 2*tau*z > gamma)
    check(1/(1-2*gamma) < F(101, 100))

    def sparse(x):
        p = F(3, 4) - 3*x/8
        return 2*(gamma*p-x)/(4+2*x-2*gamma*p)

    a, b = gamma/2, -gamma-16
    c, d = 1-gamma/2, 8+gamma
    check(a*d-b*c > 0 and c > 0 and d > 0)
    low = sparse(F(15, 10000))
    high = (a*16000+b)/(c*16000+d)
    check(gamma/(2-gamma) > sparse(F(0)) > low > F(5, 10**6))
    check(high > F(6, 10**6))
    check(1+sparse(F(0)) == 1/(1-3*gamma/8))
    check(1+a/c == 1/(1-gamma/2))
    print('Endpoint gains:', low, high)
    print('Limiting factors:', 1+sparse(F(0)), 1+a/c)


if __name__ == '__main__':
    linear()
    constants()
    print('Rational checks passed.')
