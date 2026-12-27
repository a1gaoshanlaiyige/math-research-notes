"""Exact finite counts for CASCADE.md. Run alongside four_check.py."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb

from four_check import endpoints, laurent, log_less, require, tuples


def labels():
    for j in range(1, 5):
        for u in range(j):
            for S in combinations(range(1, j), u):
                for t in range(u, u+5-j):
                    for alpha in combinations_with_replacement(
                            range(1, 1+max(S, default=0)), t):
                        if all(x <= y for x, y in zip(alpha, S)):
                            yield j, S, alpha


def saturated(j, S, alpha):
    return len(alpha) + j-1 - len(S) == 3


def outer_products(prefix=(), cap=3):
    j = len(prefix) + 1
    if j == 5:
        yield prefix
        return
    for degree in range(cap+1):
        for alpha in combinations_with_replacement(range(1, j+1), degree):
            yield from outer_products(prefix+(alpha,), cap-degree)


def profiles():
    # Directly enumerate all non-linear and linear outer factors, their
    # left/right placement, and the exponent vectors used in the middle.
    seen = set()
    count = 0
    for outer in outer_products():
        b = sum(map(len, outer))
        first = outer.index(())
        j = first+1
        powers = sum(outer, ())
        for middle in tuples(4, 5-b):
            degree = [1 + powers.count(i+1) + middle[i] for i in range(4)]
            require(sum(degree) <= 9)
            require(all(degree[i] <= 6-i for i in range(j)))
        for side in product((0, 1), repeat=4):
            S = tuple(i+1 for i in range(first) if side[i] == side[first])
            alpha = tuple(sorted(sum((outer[s-1] for s in S), ())))
            if saturated(j, S, alpha):
                require(b == 3 and all(not a for a in outer[first:]))
                require(4+2*b < 13)
            seen.add((j, S, alpha))
            count += 1
    require(seen == set(labels()))
    return count


def costs(p=(6, 5, 4, 3), a=(35, 11, 2, 0)):
    m = tuple(2*x+y for x, y in zip(a, p))
    for x, y, z in zip(a, p, m):
        require(comb(z, x) == comb(z, x+y))
        for f in (x, x+y-1):
            require(z*comb(z-1, f) == (x+y)*comb(z, x))
        # Lowering-raising coefficients for multiplication by l^y.
        for i in range(x+1):
            for v in range(x+1-i, x+y+1-i):
                require(v*(z-2*i-v+1) > 0)
    counts, charges = Counter(), Counter()
    for j, S, alpha in labels():
        sat = saturated(j, S, alpha)
        counts[j, sat] += 1
        c = a[j-1]+p[j-1]
        for i in range(j-1):
            d = (S+alpha).count(i+1)
            require(d <= p[i])
            require(comb(m[i], a[i]+d) == comb(m[i], a[i]+p[i]-d))
            c *= F(comb(m[i], a[i]+d), comb(m[i], a[i]))
        charges[j] += c*(1 if sat else 2)
    require([(counts[j, False], counts[j, True]) for j in range(1, 5)]
            == [(1, 0), (3, 1), (6, 7), (0, 22)])
    return tuple(charges.values())


def directions():
    # Verify the three cases of the tangent-space argument as affine
    # functions of k at k=t and by comparing their slopes.
    for t in range(1, 5):
        for codim in tuples(t, t*(4-t)):
            if t == 1:
                r, coeff = 3, 2
            elif t == 4 or (t == 3 and max(codim) == 3):
                r, coeff = 0, 5
            else:
                r, coeff = 2, 4
            count = sum(c <= r for c in codim)
            require(count > 0)
            factor = 1+F(1, count)
            require(factor*t <= coeff)
            require(factor*(4*t-1) <= coeff*(t-1)+10)


def margins():
    eta = F(1, 10**6)
    gamma = F(999, 1000)
    h_low, h_high = F(1, 2000), F(49000)
    n = 4000
    require(h_low*(n-1) < 2 and 8*n+4 < h_high)
    for ratio in (h_low/2, F(83, 10)/h_high):
        require((1-ratio)/(1+ratio)-F(1, 10**8) > gamma)
    # Upper bounds on normalized masses and moments.
    for r, d, exp_bound, moment, lower, mult in [
        (3, F(65, 2), F(67, 10), F(95, 100), F(45, 100), 2),
        (2, F(81, 10), F(81, 10), F(26, 100), F(66, 100), 4),
        (0, F(51, 100), F(11), F(2, 100), F(74, 100), 5),
    ]:
        require((1+eta)*4**r + F(7, 2**(n-4)) < 2*d)
        log_less(6*n/d, exp_bound)
        require(d*d*exp_bound/(2*n) < moment**2)
        require(3*n-3-F(3, 2)*h_low*n-3*d-F(6, 5)*(1+moment*n)
                > 4*lower*n)
        require(4*(lower-F(10, n))*gamma/(mult*578)
                > 2*h_low+eta*(F(83, 10)+h_low))
    require(2*n+F(4, 3)+(F(n, 3)+1)*65 < 26*n)
    require(gamma*(1-(26+F(40, n))/h_high)/2890 >
            F(166, 10)/h_high + eta*(1+F(83, 10)/h_high))


if __name__ == "__main__":
    print("Laurent/endpoint cases", laurent(4), endpoints())
    print("Outer products and side choices", profiles())
    c = costs()
    print("Four stages", *c, "sum", sum(c))
    require(sum(c) == F(95055991, 164502) < 578)
    directions()
    margins()
    print("Directional cases and margins passed.")
