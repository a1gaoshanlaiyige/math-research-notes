"""Exact minimum monochromatic clique probabilities for CLASSIFICATION.md.

Usage: python3 minimum.py 10 9    (arguments k, d)
       python3 minimum.py         (independent finite checks)
"""
from fractions import Fraction
from math import comb, prod, factorial
from functools import lru_cache
import sys


def elliptic(k, d):
    """Counts (red, blue) with the first label fixed, ordered and with replacement."""
    if k < 2 or d < 1:
        raise ValueError("need k >= 2 and d >= 1")
    n = k-1
    counts = [1] + [0]*(d-1)
    for _ in range(n):
        counts = [(1 << i)*counts[i] +
                  (((1 << (d-1))-(1 << (i-1)))*counts[i-1] if i else 0)
                  for i in range(d)]
    red = sum(c*prod(2**j+1 for j in range(d-i+1,d+1))
              for i,c in enumerate(counts))
    if n > 2*d+1:
        return red, 0
    blue = 1
    for m in range(min(d, (n+1)//2)):
        t = 2**(d-m)
        g = -t*(1,-1,-1,1)[m % 4]
        b = (m+1) % 2
        u = (t*t+(-1)**b*g)//2
        v = (t*t//2-b*g)//2
        blue *= u if n == 2*m+1 else (u-(b == 0))*v
    if n == 2*d+1:
        blue *= d % 2
    return red, blue


def minimum(k, d):
    if k < 2 or d < 1:
        raise ValueError("need k >= 2 and d >= 1")
    N = 4**d
    if k == 2:
        return 'any', Fraction(1)
    if k == 3:
        return 'fair', Fraction(1, 4)
    if k == 4 and d <= 3:
        return 'fair', Fraction(N+3, 32*N)
    return 'elliptic', Fraction(sum(elliptic(k,d)), N**(k-1))


def direct(k,d):
    """Independent count. Enumerate distinct nonzero labels adjacent to zero,
    then count all words of the required length with this exact support."""
    def quad(x):
        a, b = x >> d, x % (1 << d)
        return ((a & b).bit_count()+a+b) & 1
    def count(color):
        @lru_cache(None)
        def multiplicity(t):
            if color:
                return factorial(t) if t == k-1 else 0
            return sum((-1)**j*comb(t,j)*(1+t-j)**(k-1) for j in range(t+1))
        def visit(t, labels):
            v = multiplicity(t)
            if t < k-1:
                for i,x in enumerate(labels):
                    v += visit(t+1,[y for y in labels[i+1:] if quad(x^y) == color])
            return v
        return visit(0,[x for x in range(1,4**d) if quad(x) == color])
    return count(0),count(1)


def check():
    if not __debug__:
        raise RuntimeError("Run without -O")
    for d in range(1,4):
        for k in range(2, 11):
            assert elliptic(k,d) == direct(k,d)
    assert elliptic(7,4) == (183476224,65802240)
    assert elliptic(8,4) == (1535102976,65802240)
    from blue_bounds import blue
    from span_check import pairs, local
    from prefixes_check import cases
    prefix = set(cases())
    assert len(prefix) == 119 and len(pairs) == 7 and not prefix.intersection(pairs)
    for k,d in pairs:
        red = elliptic(k,d)[0]
        assert local(k,d,0)[0][0] == Fraction(red*2**comb(k,2),4**(d*(k-1)))
    for k,d in prefix.union(pairs):
        assert blue(k,d)[0] == Fraction(elliptic(k,d)[1]*2**comb(k,2),4**(d*(k-1)))
    # SEVEN, section 6, including the subsequent zero-blue region.
    old = {8:11,9:12,10:15,11:18}
    for k in range(10,19):
        for d in range(8,k+10):
            assert ((k,d) in prefix or (k,d) in pairs or k >= old.get(d,100))
    print("27 direct counts, 2 reference pairs, 7 red and 126 blue checks, coverage OK")


if __name__ == '__main__':
    if len(sys.argv) == 1:
        check()
    elif len(sys.argv) == 3:
        rule, probability = minimum(*map(int,sys.argv[1:]))
        print(rule,probability)
    else:
        sys.exit("Usage: python3 minimum.py [k d]")

