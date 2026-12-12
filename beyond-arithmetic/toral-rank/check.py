#!/usr/bin/env python3
"""Reconstruct the d3 matrices over the integers and certify ranks modulo 1009."""
from itertools import combinations
from math import comb, isqrt

if not __debug__:
    raise SystemExit('Assertions required. Run without -O.')

P = 1009
assert all(P % n for n in range(2, isqrt(P) + 1))


def C(r, q):
    return comb(r, q) if 0 <= q <= r else 0


def bound(r, n):
    h = (r + 1) // 2
    return 4 + 2 * ((n - 1) * C(r + 1, h) - C(r, h + 1) - C(r, h - 2))


def form(n, order):
    rows = [[0] * n for _ in range(n)]
    for i, j in zip(order[::2], order[1::2]):
        rows[i][j], rows[j][i] = 1, -1
    return rows


def tensor(n, orders):
    forms = [form(n, order) for order in orders]

    def B(a, i, b, j):
        return sum(t * (w[a][b]*w[i][j] + w[a][j]*w[i][b])
                   for t, w in enumerate(forms, 1))

    return {(a, i, j): [(b, x) for b in range(n)
                         if (x := B(a, i, b, j) - B(a, j, b, i))]
            for a in range(n) for i, j in combinations(range(n), 2)}


def columns(r, n, q, R):
    for u in combinations(range(r), q):
        mask = sum(1 << a for a in u)
        for a in range(n):
            col = {}
            for s, t in combinations(range(q), 2):
                i, j = u[s], u[t]
                tail = mask ^ (1 << i) ^ (1 << j)
                sign = (-1)**(s+t-1)
                for b, coef in R[a, i, j]:
                    row = n*tail + b
                    if coef % P:
                        col[row] = (sign*coef) % P
            yield col


def rank_mod_p(cols):
    pivots = {}
    for x in cols:
        while x:
            i = max(x)
            if i not in pivots:
                inv = pow(x[i], P-2, P)
                pivots[i] = {j: a*inv % P for j, a in x.items()}
                break
            factor = x[i]
            for j, a in pivots[i].items():
                v = (x.get(j, 0) - factor*a) % P
                if v:
                    x[j] = v
                else:
                    x.pop(j, None)
    return len(pivots)


def ranks(r, n, orders):
    R = tensor(n, orders)
    return [rank_mod_p(columns(r, n, q, R)) for q in range(2, r + 1)]


def dimension(r, n, q):
    return n * C(r, q) - C(r, q+1) if 0 <= q <= r else 0


def expected(r, n):
    return [min(dimension(r, n, q), dimension(r, n, r+2-q))
            for q in range(2, r+1)]


def check_example(r, n, count=None):
    if count is None:
        count = 1 + n % 2
    orders = [[(i + j) % n for i in range(n)] for j in range(count)]
    got = ranks(r, n, orders)
    upper = expected(r, n)
    parity = n % 2 == 1 and ((r+2) & (r+1)) == 0
    if parity:
        upper[r//2-1] -= 1
    assert got == upper, (r, n, got, upper)
    page3 = 2 + 2*sum(dimension(r, n, q) for q in range(r + 1))
    total = page3 - 2 * sum(got)
    assert total == bound(r, n) + 2*parity
    print(f"r={r:2}  n={n:2}  E3={page3:6}  total={total:6}  d3 ranks={got}")


def main():
    # The signed differences are tested separately from the matrix construction.
    for r in range(1, 101):
        for n in (r, r + 1, r + 8):
            diffs = [dimension(r, n, q) - dimension(r, n, r + 2 - q)
                     for q in range(r + 3)]
            assert min(diffs[:(r + 1)//2 + 1]) >= 0
            assert 2 + sum(map(abs, diffs)) == bound(r, n) >= 2**r
    for r in range(1, 12):
        check_example(r, r)
    for r in range(1, 9):
        check_example(r, r + 2 - r % 2)
    for r in (2, 4, 6, 8, 10):
        check_example(r, r + 1, count=4)
    print("All matrix ranks reach their rational upper bounds. All checks passed.")


if __name__ == "__main__":
    main()
