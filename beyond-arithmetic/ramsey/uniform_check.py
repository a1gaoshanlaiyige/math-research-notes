"""Rational arithmetic and two-dimensional pivot states in PIVOTS.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def states():
    # M has rows u,v. Internal edges in I,J are p,q. An unused
    # coordinate stores b_i directly, a used one stores a_i.
    counts = Counter()
    for u, v in product(range(1, 4), repeat=2):
        if u == v:
            continue
        for p, q, s, t in product(range(2), range(2), range(3), range(3)):
            code = []
            for x in range(4):
                a = [x >> i & 1 if w != 2 else 0 for i, w in enumerate((s, t))]
                b = [x >> i & 1 if w == 2 else (w*a[i] ^ p*a[1-i])
                     for i, w in enumerate((s, t))]
                code.append((a[0]+2*a[1], b[0]+2*b[1], a[0]*u ^ a[1]*v))
            for z, (_, bsum, jsum) in enumerate(code):
                if (jsum ^ u ^ v ^ (3*q)) != 3:
                    continue
                Msum = (u.bit_count() % 2) + 2*(v.bit_count() % 2)
                if (bsum ^ Msum ^ (3*p)) != 3:
                    continue
                allowed = [x for x, (a, b, j) in enumerate(code)
                           if (b.bit_count()+j.bit_count()+
                               (a & (bsum ^ b)).bit_count()) % 2]
                assert len(allowed) <= 2 and 0 not in allowed
                counts[tuple(allowed), z] += 1
    assert sum(counts.values()) == 40
    return counts


def bound(r):
    # Number divided by 2^(rk). The elementary maximum is at k=8r-4.
    k = 8*r-4
    m = k-2*r
    size = 3*2**(r-2)
    if r == 2:
        internal = 40
    else:
        invertible = prod(2**r-2**j for j in range(r))
        internal = (2**(r*(r-1))*invertible*3**r *
                    (2**r-1)*(2**(r-1)-1))
    return F(comb(k, r)*comb(k-r, r)*internal*size**(m+1),
             2*2**(r*k)*(m+1)*(size-1))


def run():
    print("Feasible rank-two pivot states:", states())
    for k in range(10, 25):
        gain = sum(comb(k, j)*(1-F(k-1, k)**(j-2))
                   for j in range(4, k+1, 4))/2**k
        assert gain > F(59, 1000)
    # At k>=25, use 5/4 times the lower bound in UNIFORM section 1.
    assert F(5, 4)*(F(21, 25*16)-F(1, 4*2**13)) > F(59, 1000)
    assert sum(F(1, p) for p in (1, 1, 2, 6)) == F(8, 3)
    X = 2**10
    loss = F(6, X-6)+F(2, X-1)
    loss += sum(2*bound(r)/X**(r-1) for r in range(2, 13))
    loss += F(384**13, 2*X**11*(X-384))
    assert loss < F(1, 20)
    assert F(59, 1000)-F(1, 20) > F(1, 128)
    print("Uniform loss coefficient below 1/20, margin above 1/128")


if __name__ == "__main__":
    run()
