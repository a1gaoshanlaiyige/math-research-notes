"""Small graded models for the transpose signs, edge correction and PD10 family."""
from fractions import Fraction as F
from itertools import product
from math import comb

from ten_check import bound


def check(ok, case):
    if not ok:
        raise ArithmeticError(case)


def sector(e, o, r):
    degrees = [0]*e+[1]*o
    chi = e-o
    # Coordinates index ordered pairs, retaining the fibre multiplicity.
    total = trace = 0
    for q in range(r+1):
        for i, j in product(range(e+o), repeat=2):
            total += comb(r, q)
            if i == j:
                sign = (-1)**(degrees[i]+degrees[j]+q)
                transposition = (-1)**(degrees[i]*degrees[j]+q)
                trace += sign*transposition*comb(r, q)
    check(trace == chi*2**r and total == (e+o)**2*2**r, ("trace", e, o, r))
    for epsilon in [1, -1]:
        # S on J tensor J, taking one vector of eigenvalue -epsilon
        # per off-diagonal pair and the opposite-parity diagonal vectors.
        wrong = sum(i < j or (i == j and (-1)**d == -epsilon)
                    for i, d in enumerate(degrees) for j in range(e+o))
        check(2*wrong == (e+o)**2-epsilon*chi, ("wrong signs", e, o, epsilon))
        # Duality pairs the 0 and r fibre edges, and twists signs by (-1)^d.
        for d in (9, 10):
            top_sign = (-1)**(2*d+r)*(-1)**(d*d+r)
            check(top_sign == (-1)**d, ("PD", d, r))


def example(r):
    # The sphere bundle over S^2 x S^2 has two copies of H(base), one
    # shifted by 3. Its Euler map pairs the unit with the degree-4 class.
    n7 = [0]*8
    for i, a in enumerate([1, 0, 2, 0, 1]):
        n7[i] += a
        n7[i+3] += a
    n7[3] -= 1
    n7[4] -= 1
    plus, minus = [0]*11, [0]*11
    for i, a in enumerate(n7):
        plus[i] += a
        plus[i+3] += a
    for part, degree, copies in [(plus, 2, r-2), (minus, 2, 1),
                                 (minus, 4, 2*r), (minus, 3, 1), (minus, 5, 3*r-2)]:
        part[degree] += copies
        part[10-degree] += copies
    check(plus == plus[::-1] and minus == minus[::-1], "duality")
    dims = [a+b for a, b in zip(plus, minus)]
    check(dims[2:6] == [r+1, 2, 2*r, 6*r], "Betti table")
    check(sum(dims[::2]) == sum(dims[1::2]), "total Euler")
    ratio = sum(F(abs(sum(v[::2])-sum(v[1::2])), sum(v)) for v in (plus, minus))
    check(ratio-1 == F(r*r-28*r-8, 5*r*(r+4)), ("ratio", r))
    check((ratio > 1) == (r >= 29), ("threshold", r))
    if r == 32:
        check(ratio == F(49, 48), ratio)
        old = bound(r, *dims[2:6])
        check(0 < old*100 < 2**r, old)
        print(f"PD10 r=32, ordinary trace 0, TEN.md ratio < 1/100, split trace {ratio}")


if __name__ == "__main__":
    for e, o, r in product(range(6), range(6), range(1, 9)):
        sector(e, o, r)
    for r in range(2, 101):
        example(r)
    print("288 graded blocks, PD10 family r=2..100 checked")
