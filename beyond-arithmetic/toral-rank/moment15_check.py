"""Integer and rational checks for MOMENT15.md."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def signs():
    def sign(i):
        return (i > 0)-(i < 0)

    for r in range(8, 101):
        center = r//2
        k = comb(r, center)
        s = lambda q: sign(2*q-r)
        for j in (1, 2, 3):
            eta = -sum(comb(r, q)*s(q-j) for q in range(r+1))
            check(0 <= 2*j*k-eta <= 100*k/(r+1), 'bounded shift')
            for q in range(r+1):
                check(s(r+j-q) == -s(q-j), 'reflection')
        # Test the symmetric rank identity on a basis of reflected pairs.
        for q in range(1, r//2+2):
            V = lambda i: int(i == q)+int(i == r+1-q)
            check(sum(s(i)*V(i) for i in range(r+1)) == V(center+1), 'central sign')
        check(F(comb(r+1, center+1), 2*k) == 1-F(1-r%2, r+2), 'central binomial')
        # The minimum of two affine functions is concave.
        for j in range(1, r+1):
            h = [min(i*(r+1-j), j*(r+1-i)) for i in range(r+2)]
            check(all(2*h[i] >= h[i-1]+h[i+1] for i in range(1, r+1)), 'rank cone')


def linear():
    # Constant-size errors are dropped after dividing by sqrt(n).
    for t, w, y, nu, A in product((0, 1), repeat=5):
        v = A+nu
        ell = t+v+w+y
        D = ell-F(3, 2)*A
        left = v+4*w+6*y+3*nu-2*t
        check(left == 2*(3*w+4*y+3*nu-D), 'sign combination')
        check(2*t+v == 2*ell-A-nu-2*w-2*y, 'total rank')
        check(3*(nu+2*w+2*y) <= 2*(3*w+4*y+3*nu), 'first loss')
        check(nu+2*w+2*y <= 2*(w+y+nu), 'second loss')
    for c in range(4):
        check((c+1)*2**c <= 32 and 2**c <= 8, 'deletion')
    a = lambda D: 2*D-F(2, 3)*(D+8)
    b = lambda D: 2*D-F(16, 3)*(D+F(1, 4))
    x = F(6, 7)
    check(a(1) > a(0) and b(1) < b(0) and a(x) == b(x) == -F(88, 21), 'intersection')


def constants():
    def atan(k, length):
        return sum(F((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(length))
    lo = 16*atan(5, 12)-4*atan(239, 5)
    hi = 16*atan(5, 13)-4*atan(239, 4)
    l, u = F('.3989422804'), F('.3989422805')
    check(2*hi*l*l < 1 < 2*lo*u*u, 'Machin')

    def normal(x, upper, integral=False):
        return (u if upper else l)*sum(
            (-x*x/2)**i/factorial(i)*(x/(2*i+1) if integral else 1)
            for i in range(21 if upper else 20))

    for x, a, p, q, lower in [
            (0, '1.038', '1.4408218', '1.4408219', '14.871'),
            (2, '1.168', '1.5489098', '1.5489099', '21.738')]:
        a, p, q, lower = map(F, (a, p, q, lower))
        left = 2*normal(p, True, True)-normal(a, False, True)
        right = 2*normal(q, False, True)-normal(a, True, True)
        check(left < F(1, 2) < right and 1 < a < p < q, 'normal quantile')
        R1 = 4*normal(p, True)-2*normal(a, False)
        R2 = 4*q*normal(q, False)-2*a*normal(a, True)
        check(4*normal(q, False) > 2*normal(a, True) and R2 > 0, 'positive constants')
        bound = ((6+x)*R2-F('.505'))/R1
        check(bound > lower, 'rank profile')
        print('x =', x, 'A lower bound in thousandths:', bound*1000//1)
    # sqrt(pi/2) = 1/(2 phi(0)).
    B = F('1.01')/(2*l)
    A = F('21.738')
    for name, value, target in [
            ('ell', 3*A/2-B/4, '32.28'),
            ('J', A/2-B/4, '10.55'),
            ('L3', 2*A-F(88, 21)*B, '38.16')]:
        check(value > F(target), name)
        print(name, 'lower bound in thousandths:', value*1000//1)
    check(2*F('5.27') < F('10.55'), 'balanced parity')


if __name__ == '__main__':
    signs()
    linear()
    constants()
    print('Finite checks passed.')
