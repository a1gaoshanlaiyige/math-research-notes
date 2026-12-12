"""Exact finite tests of the filtered cyclic word argument, using only Python."""
from itertools import product
from collections import defaultdict
from math import comb


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def necklace(w):
    return min((w[k:] + w[:k] for k in range(len(w))), default=w)


def trace(poly):
    out = defaultdict(int)
    for word, a in poly.items():
        out[necklace(word)] += a
    return tuple(sorted((k, v) for k, v in out.items() if v))


def magnus(word, degree, scale=3):
    p = {(): 1}
    for x in word:
        q = defaultdict(int)
        for w, a in p.items():
            m = degree - len(w)
            if x > 0:
                m = min(m, 1)
            for j in range(m + 1):
                q[w + (abs(x),) * j] += a * (scale if x > 0 else -scale)**j
        p = {k: v for k, v in q.items() if v}
    return p


def test_short_words():
    # Check injectivity on cyclically reduced conjugacy representatives.
    seen = {}
    for size in range(6):
        for w in product((1, -1, 2, -2), repeat=size):
            if any(x == -w[i - 1] for i, x in enumerate(w)) or w != necklace(w):
                continue
            sig = trace(magnus(w, 7))
            require(sig not in seen, (seen.get(sig), w))
            seen[sig] = w
    require(len(seen) == 103, "wrong necklace count")
    # A commutator and its inverse collide at degree five.
    a, b = (-2, 1, 2, -1), (-2, -1, 2, 1)
    require(trace(magnus(a, 5)) == trace(magnus(b, 5)), "first collision")
    require(trace(magnus(a, 6)) != trace(magnus(b, 6)), "sixth term")
    print("F2, distinct cyclic traces through degree 7:", len(seen))


def test_linear():
    # A Nielsen move x -> xy, y -> y has order 3 on mod-3 homology.
    for i, word in [(1, (1, 2, 2, 2)), (2, (2,))]:
        m = magnus(word, 6)
        m.pop(())
        for w, v in m.items():
            require(v % 3 == 0 and (v // 3) % 3 == int(w == (i,)), (w, v))
    # Matrix for swapping x,y: finite orbit of a projection has length 2.
    swap = ((0, 1), (1, 0))
    projection = ((1, 0), (0, 0))
    def times(a, b):
        return tuple(tuple(sum(x * y for x, y in zip(row, col))
                           for col in zip(*b)) for row in a)
    require(times(swap, projection) != times(projection, swap), "commute too soon")
    b = times(swap, swap)
    require(times(b, projection) == times(projection, b), "power does not commute")
    print("Scaled substitutions and a nontrivial finite orbit checked")


def test_depth():
    # Compute the first trace discrepancy of the two conjugations in section 3.
    p = {(2,): 1}
    for j in range(1, 17):
        require(p == {(1,) * (j-1-i) + (2,) + (1,) * i: (-1)**i * comb(j-1, i)
                      for i in range(j)}, ("commutator", j))
        nxt = defaultdict(int)
        left = defaultdict(int)
        for w, a in p.items():
            nxt[(1,) + w] += a
            nxt[w + (1,)] -= a
            left[(1,) + w + (3,)] += a
            left[(1, 3) + w] -= a
        if j % 2:
            right = {(3,) + w: a for w, a in nxt.items()}
            require(trace(left) == trace(right) and len(trace(left)) == j+1, j)
        p = nxt
    print("Nonvanishing leading trace for j = 1,3,...,15")


if __name__ == "__main__":
    test_linear()
    test_short_words()
    test_depth()
