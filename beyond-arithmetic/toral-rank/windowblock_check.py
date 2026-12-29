"""Checks for WINDOWBLOCK.md, using exact rational arithmetic."""
from fractions import Fraction as F
from math import comb, factorial
from balance_check import C, check, constants as balance_constants


def constants():
    balance_constants()  # Includes the enclosure of (2*pi)^(-1/2).
    lo, hi = F(39894228, 10**8), F(39894229, 10**8)
    a = F(27, 40)
    terms = [(-a*a/2)**i/factorial(i) for i in range(21)]
    A = a*lo*sum(terms[:20])
    p = 2*a*hi*sum(x/(2*i+1) for i, x in enumerate(terms))
    coeff = []
    for d in range(1, 31):
        M = d+1
        alpha = F(comb(d, d//2), 2**d)
        coeff.append((M-M%2)*alpha/(1-alpha)-2)
        if M < 9:
            check(0 <= coeff[-1] and coeff[-1]**2 <= d)
    k = max(coeff[:10])
    check(k == coeff[9] == F(630, 193)-2)
    check(2*A*(4-2*k)/p > F('1.261'))
    check(2*A*(4-2*k)/p-F(1, 4) > F('1.011'))
    check(32*A/p > F('13.71'))
    gap = 16*A-F('1.01')*p/2
    check(gap > 0 and 4*gap**2 > F('10.54')**2*(1-4*lo**2))
    check((16-F('1.01')*p/(2*A))/(2*hi) > F('18.5'))
    upper_C = F(301406, 10**6)
    check(4*upper_C**2 > 1-4*lo**2)
    check(4*(a*hi)**2 < 1-4*hi**2)
    for k0, lam, rho, target in [
            (10, '3', '0.2', '1.020'), (12, '2.96', '0', '1.036'),
            (16, '2.8', '0', '1.058'), (30, '2.45', '0', '1.022')]:
        part = 16-(4+2*max(coeff[:k0])/3)*F(lam)
        lower = 2*(A*part-upper_C*F(rho))/p
        check(part > 0 and lower > F(target))
        print("k", k0, "mixed lower bound in millionths", lower*10**6//1)
    print("kappa_10", k, "lower factor in millionths", 2*A*(4-2*k)*10**6//p)


def moments():
    for M in range(2, 101):
        s = [abs(2*j-M) for j in range(M+1)]
        p = [F(comb(M, j), 2**M) for j in range(M+1)]
        first = sum(x*y for x, y in zip(s, p))
        check(first == M*F(comb(M-1, (M-1)//2), 2**(M-1)))
        check(sum(x**3*y for x, y in zip(s, p)) == (2*M-M%2)*first)


def windows():
    count = 0
    for n in range(1, 37):
        N = n+1
        good = lambda j: (40*(2*j-n))**2 <= 27**2*n
        p = sum(F(comb(n, j), 2**n) for j in range(n+1) if good(j))
        psi = lambda j: int(good(j))-p
        G = [(psi(j)+psi(j-1))/2 for j in range(N+1)]
        mean = sum(F(comb(N, j), 2**N)*G[j] for j in range(N+1))
        check(2*mean == sum(F(comb(n, j), 2**n)*psi(j-1) for j in range(n+1)))
        # Use the unnormalized polynomial S_N^2-N to stay rational.
        quad = sum(comb(N, j)*G[j]*((2*j-N)**2-N)
                   for j in range(N+1))/2**N
        for d in range(1, n+1):
            M = d+1
            alpha = F(comb(d, d//2), 2**d)
            var = F(1, M)-alpha**2
            tent = [min(C(d, j), C(d, j-1)) for j in range(M+1)]
            conv = [sum(comb(n-d, i)*psi(j+i) for i in range(n-d+1))/2**(n-d)
                    for j in range(M+1)]
            avg = sum(x*y for x, y in zip(tent, conv))/sum(tent)
            paired = [(conv[j]+conv[M-j])/2 for j in range(M//2+1)]
            check(paired == sorted(paired))
            cov = (mean-avg)*(1-alpha)
            direct = sum(F(comb(M, j)*comb(N-M, i)*abs(2*j-M), 2**N*M)*G[j+i]
                         for j in range(M+1) for i in range(N-M+1))-alpha*mean
            check(cov == direct)
            check(4*cov**2*N*(N-1) <= var*M*(M-1))
            cov2 = (M-M%2)*alpha*quad/(2*N*(N-1))
            check(4*(cov-cov2)**2*N**4 <= var*M**4)
            if M < 4:
                check(cov == cov2)
            count += 1
    print(count, "central convolutions and quadratic projections passed.")


def filtrations():
    # Every subspace of F_2^3 and every upper triangular 3 by 3 map.
    from itertools import product

    def span(vectors):
        values = {0}
        for v in vectors:
            values = values | {x ^ v for x in values}
        return frozenset(values)

    def dim(space):
        check(len(space) & (len(space)-1) == 0 and 0 in space)
        return len(space).bit_length()-1

    spaces = {span(t) for t in product(range(8), repeat=3)}
    check(len(spaces) == 16)
    for x, y in product(spaces, repeat=2):
        dist = dim(span(x | y))-dim(x & y)
        check(abs(dim(x)-dim(y)) <= dist == dim(x)+dim(y)-2*dim(x & y))
    nonzero = 0
    for columns in product(range(2), range(4), range(8)):
        image = span(columns)
        previous = frozenset({0})
        deficit = 0
        for i in range(1, 4):
            current = image & frozenset(range(1 << i))
            denominator = span(previous | span(columns[:i]))
            check(denominator <= current)
            deficit += dim(current)-dim(denominator)
            previous = current
        graded = sum((v >> i) & 1 for i, v in enumerate(columns))
        check(deficit == dim(image)-graded)
        nonzero += int(deficit > 0)
    check(nonzero > 0)
    print("256 pairs of subspaces and 64 triangular maps passed.",
          nonzero, "strict rank increases.")



if __name__ == "__main__":
    constants()
    moments()
    windows()
    filtrations()
