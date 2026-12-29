"""Finite checks for SLICE15.md. No external libraries are needed."""
from fractions import Fraction as F
from math import factorial, prod
from random import Random
from balance_check import check, C, residual, constants as balance_constants


def constants():
    balance_constants()
    lo, hi = F('.39894228'), F('.39894229')
    for a in (F(27, 40), F(8, 5)):
        terms = [(-a*a/2)**i/factorial(i) for i in range(21)]
        al, au = a*lo*sum(terms[:20]), a*hi*sum(terms)
        pl, pu = [2*a*c*sum(x/(2*i+1) for i, x in enumerate(terms[:t]))
                  for c, t in [(lo, 20), (hi, 21)]]
        sig = 2*au/a-2*lo*(1-pu)
        check(F(1, 2) < pl < pu < 1 and sig > 0)
        for tau, target, budget in [(0, '10.285', '31.33'), (1, '7.664', '30'),
                                    (16, '1.589', '9.99')]:
            rho = F(0) if a < 1 else F(budget)
            bound = (24*al-2*sig*hi*rho)/(pu+2*au*hi*tau)
            check(bound > (F(target) if a < 1 else F('1.01')))
            print('tau', tau, 'rho', rho, 'lower in millionths', bound*10**6//1)


def shifts():
    def fall(q, j):
        return prod(q-i for i in range(j))
    count = 0
    for n in range(3, 61):
        N = n+1
        k = n//3
        inside = lambda q: int(k <= q <= n-k)
        p = F(sum(C(n, q) for q in range(k, n-k+1)), 2**n)
        g = [F(inside(q)+inside(q-1), 2)-p for q in range(N+1)]
        w = [int(2*q >= N)+int(2*q > N) for q in range(N+1)]
        check(sum(C(N, q)*g[q]*w[q] for q in range(N+1)) ==
              sum(C(n, q+1)*(inside(q)-p) for q in range(-1, n+1)))
        for c in range(1, min(n, 10)):
            l, r = c+1, n-c
            for j in range(c+1):
                for q in range(N+1):
                    check(C(r, q-j)*fall(N, l) ==
                          C(N, q)*fall(q, j)*fall(N-q, l-j))
                    count += 1
            for q in range(N+1):
                check(sum(C(c, j)*C(r, q-j) for j in range(c+1)) == C(n, q))
    # Exact floor test at n=2^k without computing floating point logarithms.
    for k in range(12, 101):
        floor = max(i for i in range(k+1) if 4**i*k**3 <= 4**k)
        for offset in [0, 4]:
            c = floor+offset
            check(c+1 <= k and 4**c*c*(c+1)**2 <= 4**(k+offset))
    print(count, 'translated binomial identities passed.')


def matrices():
    rng = Random(1502)
    count = 0
    for n in range(4, 8):
        for trial in range(2):
            A = []
            for i in range(n):
                u, v, z = [rng.randint(-2, 2) for _ in range(3)]
                A.append([[u, v], [v, z]])
            for c in range(1, n):
                residual(A, c)
                count += 1
    print(count, 'matrix decompositions passed.')


if __name__ == '__main__':
    constants()
    shifts()
    matrices()
