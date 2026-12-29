"""Finite checks for MIDDLE17.md with Python's standard library."""
from fractions import Fraction as F
from itertools import product
from math import comb


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def norm2(a):
    return sum(x*x for row in a for x in row)


def star(a):
    return list(zip(*a))


def mul(a, b):
    return [[sum(u*v for u, v in zip(row, col)) for col in zip(*b)] for row in a]


def add(ts):
    return [[sum(values) for values in zip(*rows)] for rows in zip(*ts)]


def scale(a, x):
    return [[x*y for y in row] for row in a]


def blocks(ts):
    return [[z for piece in parts for z in piece] for line in ts for parts in zip(*line)]


def tensor(a, b):
    return blocks([[scale(b, x) for x in row] for row in a])


def fourth_column():
    for seed in range(1, 8):
        a = [[[((i+2)*(j+3)+k*seed+i*k**2) % 7-3 for j in range(3)]
              for i in range(3)] for k in range(4)]
        d = blocks([[mul(star(x), y) for x in a] for y in a])
        d2 = mul(d, d)
        psi = lambda z: add(mul(star(x), mul(z, x)) for x in a)
        expected = [[psi(mul(y, star(x))) for x in a] for y in a]
        check(d2 == blocks(expected), 'partial transpose square')
        check(tr(mul(d2, d2)) == sum(norm2(u) for row in expected for u in row), 'trace')
        units = [[[int(i == j and k == l) for i in range(3)] for k in range(3)]
                 for j, l in product(range(3), repeat=2)]
        check(sum(norm2(psi(e)) for e in units) ==
              sum(tr(mul(star(x), y))**2 for x in a for y in a), 'channel norm')

    for w, y, nu, v in product(range(3), repeat=4):
        t = 2*w+3*y+F(3, 2)*nu+F(v, 2)
        ell, j = t+v+w+y, t+w+y+nu
        check(t >= (ell+3*j)/6, 'central inequality')
    check(F(3, 4)/F(3, 2)**4 == F(4, 27), 'fourth coefficient')


def covers():
    # For diagonal threshold data, compare the integrated cover size
    # to the minimum over all coordinate source subspaces.
    for data in product(range(5), repeat=4):
        u, v = data[:2], data[2:]
        allowed = [(i, j) for i in range(2) for j in range(2) if u[i]+v[j] >= 4]
        best = 2
        for mask in range(4):
            images = {i for i, j in allowed if mask & (1 << j)}
            best = min(best, 2-mask.bit_count()+len(images))
        sizes = [sum(a >= t for a in u)+sum(b > 4-t for b in v) for t in range(1, 5)]
        check(min(sizes) >= best and sum(sizes) == sum(data), 'threshold integration')


def fourth_trace():
    h = [[1, 1], [1, -1]]
    a = [scale(h, F(1, 2)), scale([[1, -1], [1, 1]], F(1, 2))]
    for data in product((0, 1), repeat=8):
        y = [[list(data[i:i+2]), list(data[i+2:i+4])] for i in (0, 4)]
        sigma = sum(norm2(item) for item in y)
        d = add(tensor(x, z) for x, z in zip(a, y))
        gram = mul(star(d), d)
        s = add(mul(star(z), z) for z in y)
        s2 = add(mul(z, star(z)) for z in y)
        center = tensor([[F(1, 2), 0], [0, F(1, 2)]], s)
        residual = add([gram, scale(center, -1)])
        check(tr(gram) == sigma, 'normalization')
        check(norm2(gram) == norm2(s)/2+norm2(residual), 'orthogonal split')
        check(sum(norm2(mul(star(x), z)) for x in y for z in y) == norm2(s2),
              'matrix square sum')
        check(norm2(residual) <= norm2(s2), 'centered norm bound')


def exterior_and_weyl():
    for n in range(1, 101):
        mass = sum(min(comb(n, j), comb(n, j+1)) for j in range(n))
        check(mass == 2**n-comb(n, n//2), 'exterior mass')
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29):
        pairs = {((j-i) % p, (j*j-i*i) % p) for i, j in product(range(p), repeat=2)
                 if i != j}
        check(len(pairs) == p*(p-1) and (0, 0) not in pairs, 'Weyl differences')
        for a, b in product(range(p), repeat=2):
            if not (a or b):
                continue
            counts = [0]*p
            for i, j in product(range(p), repeat=2):
                counts[(a*(j*j-i*i)-b*(j-i)) % p] += 1
            check(len(set(counts[1:])) == 1 and
                  counts[0]-counts[1] == (p if a else 0), 'quadratic sum square')
    check(F(9, 2)+20 < 25 and 5-F(9, 2) > F(2, 5), 'example constants')


if __name__ == '__main__':
    fourth_column()
    covers()
    fourth_trace()
    exterior_and_weyl()
    print('Finite checks passed.')
