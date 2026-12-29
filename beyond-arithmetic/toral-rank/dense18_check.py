"""Finite rational checks for DENSE18.md. Run python3 -BS dense18_check.py."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def check(statement, reason):
    if not statement:
        raise ArithmeticError(reason)


def star(a):
    return list(zip(*a))


def mul(a, b):
    return [[sum(i*j for i, j in zip(row, col)) for col in star(b)] for row in a]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def norm2(a):
    return sum(x*x for row in a for x in row)


def plus(a, b):
    return [[i+j for i, j in zip(row, col)] for row, col in zip(a, b)]


def tensor(a, b):
    return [[x*y for x in row for y in sub] for row in a for sub in b]


def bounded(a):
    return a[0][0] <= 1 and a[1][1] <= 1 and (
        (1-a[0][0])*(1-a[1][1]) >= a[0][1]**2)


def dual():
    # A_1=I, A_2=diag(1,-1). Add a component invisible to both in B_1.
    a = [[[1, 0], [0, 1]], [[1, 0], [0, -1]]]
    f = F(1, 2)
    b = [[[f, 1], [0, f]], [[f, 0], [0, -f]]]
    identity = a[0]
    for i, j in product(range(2), repeat=2):
        check(trace(mul(star(b[i]), a[j])) == (i == j), 'dual pairing')
    for values in product((0, f), repeat=8):
        x = [[values[i:i+2], values[i+2:i+4]] for i in (0, 4)]
        col = plus(*(mul(star(y), y) for y in x))
        row = plus(*(mul(y, star(y)) for y in x))
        if not bounded(col) or not bounded(row):
            continue
        mass = trace(col)
        lift = lambda c: plus(*(tensor(u, y) for u, y in zip(c, x)))
        z = mul(star(lift(b)), lift(a))
        check(trace(z) == mass, 'dual trace')
        # L(Z) = (Z_12+Z_21) A_2/2 + (Z_11+Z_12) E_21.
        # Its Gram operator is exactly a sum of two rank-one terms.
        u = mul(star(x[0]), x[1])
        v = mul(star(x[0]), plus(x[0], x[1]))
        check(norm2(z) == norm2(col)/2+norm2(plus(u, star(u)))/2+norm2(v),
              'spectral split')
        check(norm2(plus(u, star(u))) <= mass and norm2(v) <= 2*mass,
              'column contraction')
        check(norm2(z) <= 3*mass, 'trace bound')


def shadows():
    for k in range(1, 5):
        size = 2**k
        images = [sum(1 << (j | (1 << i)) for i in range(k) if not (j >> i) & 1)
                  for j in range(size)]
        combined = [0]
        for y in images:
            combined += [v | y for v in combined]
        best = max(mask.bit_count()-value.bit_count() for mask, value in enumerate(combined))
        check(best == comb(k, k//2), 'free module')
        if k <= 3:
            for sub, image in enumerate(combined):
                if image & ~sub:
                    continue
                for pre, mapped in enumerate(combined):
                    if sub & ~pre:
                        continue
                    check(pre.bit_count()-(sub | mapped).bit_count() <= best,
                          'subquotient')


def differences():
    for p in (5, 7, 11, 13, 17, 23, 31):
        s = {(i, (i*i+e) % p) for i in range(p) for e in (0, 1)}
        diff = lambda a, b: ((a[0]-b[0]) % p, (a[1]-b[1]) % p)
        counts = Counter(diff(a, b) for a in s for b in s if a != b)
        big = {z for z, t in counts.items() if t > 4}
        check(big == {(0, 1), (0, p-1)} and max(counts.values()) == p, 'outliers')
        check(all(sum(diff(a, b) in big for a in s) == 1 for b in s), 'leverage')
        check(1/(F(1, p)+F(4, p)+F(1, p)) == F(p, 6), 'gain')
    check(F(9, 2)+20 < 25 and 5-F(9, 2) > F(2, 5), 'ratios')


if __name__ == '__main__':
    dual()
    shadows()
    differences()
    print('Finite checks passed.')
