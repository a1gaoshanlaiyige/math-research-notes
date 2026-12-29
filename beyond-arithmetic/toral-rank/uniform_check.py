"""Finite checks for UNIFORM.md. No third-party imports, no floating point."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def projections():
    # Count deletion patterns. A prescribed singleton represents one
    # coordinate line in the all-distinct quotient.
    for D in range(4, 14):
        for i in range(1, D+1):
            rho = [F(comb(D-j, i), comb(D, i)) for j in range(D+1)]
            for j in range(2, D+1):
                check(rho[j]+2*(rho[j-1]-rho[j]) <= rho[j-2])
                if D <= 9:
                    choices = list(combinations(range(D), i))
                    good = [a for a in choices if all(x >= j for x in a)]
                    one = [a for a in choices if 0 in a and all(x >= j or x == 0 for x in a)]
                    check(len(good) == rho[j]*len(choices))
                    check(len(one) == (rho[j-1]-rho[j])*len(choices))
    # Normalized sum of the q+1 coordinate-line projectors in the quotient.
    for q in range(1, 13):
        def entry(i, j):
            return int(i == j)-F(1, q+1)
        for i, j in product(range(q+1), repeat=2):
            check(sum(entry(i, k)*entry(j, k)/entry(k, k) for k in range(q+1))
                  == F(q+1, q)*entry(i, j))


def adjacent_degrees():
    for d in range(3, 120):
        check(sum(F(d+2-i, 2**i) for i in range(1, d+1)) == d)
        check(sum(d+2-i for i in range(1, d+1))-d == d*(d+1)//2)
    for r in range(8, 26):
        for d in range(3, r//2):
            weights = Counter()
            for g in range(d+5, r+7):
                for i in range(1, d+1):
                    weights[g-3, i] += d+1-i
                    if g-2 <= r+3:
                        weights[g-2, i] += 1
                if g-2 <= r+3:
                    weights[g-2, 0] -= d
            for t in range(d+2, r+4):
                check(weights[t, 0] == (-d if t > d+2 else 0))
                for i in range(1, d+1):
                    check(weights[t, i] == d+1-i+int(t > d+2))


def rank(rows):
    # Eliminate over Q by cross-multiplication with integer pivots.
    basis = {}
    for row in rows:
        for j in sorted(basis):
            v = basis[j]
            row = tuple(v[j]*x-row[j]*y for x, y in zip(row, v))
        for j, x in enumerate(row):
            if x:
                basis[j] = row
                break
    return len(basis)


def projected_kernel():
    # Rows model contraction outputs, with the last 3-k columns in F^6.
    # Compute dim pi(ker M) as rank([M, pi] vertically stacked) - rank M.
    improved = False
    for matrix in product(product(range(2), repeat=3), repeat=3):
        for k in (1, 2):
            pi = tuple(tuple(int(i == j) for j in range(3)) for i in range(k))
            high = tuple(row[k:] for row in matrix)
            projected = rank(matrix+pi)-rank(matrix)
            check(rank(matrix) == k-projected+rank(high))
            for d in (1, 2):
                prefix = matrix[:d]
                bound = rank(prefix+pi)-rank(prefix)
                check(projected <= bound)
                check(rank(matrix) >= k-bound+rank(high))
                improved |= rank(high) > rank(high[:d])
    check(improved)


def high_columns():
    for D in range(8, 32):
        for K in range(4, D//2+1):
            for T, F4, F5, Z in product((0, 1, 9), repeat=4):
                L = 2+2*(T+F4)+F5
                # The common loss (lambda*L + b*Q*eta)/2 cancels.
                simple = F(L+F5, 2)
                gain = F((K-1)*T-2*K*Z, D-K)
                relaxed = L-F4-1-F((D-2*K+1)*T+2*K*Z, D-K)
                check(simple+gain == relaxed)
                check(simple+max(0, gain) == max(simple, relaxed))


def constants():
    # Scalar Laurent bookkeeping for two ordered factors.
    both = [(1, 0)]
    second = [(1, 0), (0, 1)]
    pairs = [(a+c, b+d) for (a,b), (c,d) in product(both, second)]
    check(1+len(both)+len(second)+len(pairs) == 6)
    check(2+2*2+1 == 7 and 2*6 == 12)
    for D in range(8, 40):
        for K in range(2, D//2+1):
            check(1+F(K-1, D-K) == F(D-1, D-K))
            check(2+F(2*K, D-K) == F(2*D, D-K))
            check(13 <= 7+12*F(D-K, D-1) < 19)
            for d in range(3, K):
                loss = sum((d+2-i)*F(comb(D-K+2, i), comb(D, i))
                           for i in range(1, d+1))-d
                z = F(D+4-2*K, 2*D)
                check(max(loss, 0) <= 4*(d+1)*z/(1-2*z))
    # The factors n^12 * 2^(-7n/8) and (1+n) * 2^(-7n/8)
    # decrease for n>=128. Raise the ratio test to the eighth power.
    check(F(129,128)**96 < 2**7)
    check(F(26*128**12 + 48*129, 2**112) < F(1, 1000))
    check(F(40,19)*F(999,1000)-2 > F(1,12))
    # For x>=13 all left-hand bounds below are nonincreasing.
    x = 13
    check(F(1,32)+F(2,1024*x*x) < F(1,31))
    check(4/(31-F(2,x)) < F(2,15))
    check(F(1,256)+F(1,2048*x) < F(1,200))
    check(F(5,2)*(1-F(2,15)-F(1,200))-2 > F(1,12))


def examples():
    for r in (2**15, 2**30):
        b = 4*r+4
        x = (b-1).bit_length()+12
        D = 144 if r == 2**15 else 1024*x**3
        N = 2+3*(r//D)
        check(D <= r and N <= 2+F(2*b, D))
        if D == 144:
            check(D >= 128 and 2**D >= b**8 and N >= 40)
        else:
            check(N >= 5)
        print("r =", r, "b =", b, "D =", D, "N =", N)


if __name__ == "__main__":
    projections()
    adjacent_degrees()
    projected_kernel()
    high_columns()
    constants()
    examples()
    print("Finite checks passed.")
