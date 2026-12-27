"""STABILITY.md: exact one-error derivatives and independent low-dimensional counts."""
from fractions import Fraction
from math import factorial, prod
from minimum import elliptic


def star(k, d):
    """Counts conditional on flipping only the first vertex and fixing its label."""
    n = k - 1
    w = 2**(d-1)
    counts = [1] + [0]*(d-1)
    for _ in range(n-1):
        counts = [2**i*counts[i] + ((w-2**(i-1))*counts[i-1] if i else 0)
                  for i in range(d)]
    red = w*sum(x*prod(2**j+1 for j in range(d-i, d+1))
                for i, x in enumerate(counts))
    blue = 1
    if n > 2*d+1:
        return red, 0
    for i in range(min(d, (n+1)//2)):
        t = 2**(d-i)
        g = -t*(1, 1, -1, -1)[i % 4]
        b = i % 2
        u = (t*t+(-1)**b*g)//2
        v = (t*t//2-b*g)//2
        blue *= u if n == 2*i+1 else (u-(b == 0))*v
    if n == 2*d+1:
        blue *= 1-(d % 2)
    return red, blue


def direct(k, d):
    def quad(x):
        a, b = x >> d, x % (1 << d)
        return ((a & b).bit_count()+a+b) & 1

    def count(color):
        # Number of surjections from k-1 positions to t distinct labels.
        ways = [1] + [0]*(k-1)
        for _ in range(k-1):
            ways = [0] + [t*(ways[t]+ways[t-1]) for t in range(1, k)]

        def visit(labels, t):
            v = (factorial(t) if t == k-1 else 0) if color else ways[t]
            if t < k-1:
                for i, x in enumerate(labels):
                    v += visit([y for y in labels[i+1:] if quad(x^y) == color], t+1)
            return v
        return visit([x for x in range(4**d) if quad(x) != color], 0)
    return count(0), count(1)


def check():
    if not __debug__:
        raise RuntimeError("Run without -O")
    for k in range(3, 11):
        for d in range(1, 4):
            assert star(k, d) == direct(k, d), (k, d)
    vals = []
    for k in range(4, 80):
        for d in range(4 if k == 4 else 1, k+(40 if k < 10 else 10)):
            t = sum(elliptic(k, d))
            u = sum(star(k, d))
            v = Fraction(u-t, t)*2**max(d-k, 0)
            assert v >= Fraction(1, 20), (k, d, u, t)
            vals.append((v, k, d))
    assert len(vals) == 4015
    print("24 direct counts and", len(vals), "one-error inequalities. Minimum:", min(vals))


if __name__ == "__main__":
    check()
