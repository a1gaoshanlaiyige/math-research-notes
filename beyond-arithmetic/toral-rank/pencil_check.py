#!/usr/bin/env python3
"""Check the odd pencil by weight blocks, with exact arithmetic modulo 1009.

Run from any directory.  The construction here is independent of check.py.
"""
from collections import defaultdict
from itertools import combinations
from heapq import heapify, heappop, heappush
from math import comb, isqrt
import argparse
import time

P = 1009
if not __debug__:
    raise SystemExit("Run without -O. Assertions are part of the certificate.")
assert all(P % j for j in range(2, isqrt(P) + 1))
INVERSE = [0] + [pow(j, -1, P) for j in range(1, P)]


def dual_pairs(k, shift):
    """Rows of the alternating form sum_i a_(i+shift) wedge b_i."""
    result = [None] * (2*k + 1)
    for j in range(k):
        i, b = j + shift, k + 1 + j
        result[i], result[b] = (b, 1), (i, -1)
    return result


def coefficients(k):
    """R(v,w;i,j) for polarizing R_omega between alpha and beta."""
    n = 2*k + 1
    forms = [dual_pairs(k, shift) for shift in (0, 1)]
    answer = []
    for v in range(n):
        coeff = defaultdict(int)
        for shift in (0, 1):
            if forms[shift][v] is None:
                continue
            i, a = forms[shift][v]
            for j in range(k):
                coeff[i, j + 1 - shift, k + 1 + j] += 2*a
            for w, pair in enumerate(forms[1 - shift]):
                if pair is not None:
                    j, b = pair
                    if i < j:
                        coeff[w, i, j] += a*b
                    elif j < i:
                        coeff[w, j, i] -= a*b
        row = []
        for (w, i, j), value in coeff.items():
            if value:
                # The wedge sign is the parity of the old indices between i,j.
                row.append((w, (1 << i) | (1 << j), (1 << j) - (1 << i), value))
        answer.append(row)
    return answer


def verify_coefficients(k, table):
    """Reconstruct every entry from F and check the grading and D J = 0."""
    n = 2*k + 1
    weights = list(range(k + 1)) + [-j for j in range(k)]

    def form(shift):
        w = [[0]*n for _ in range(n)]
        for i in range(k):
            w[i + shift][k + 1 + i] = 1
            w[k + 1 + i][i + shift] = -1
        return w

    def F(w, a, i, b, j):
        return w[a][b]*w[i][j] + w[a][j]*w[i][b]

    def R(w, a, b, i, j):
        return F(w, a, i, b, j) - F(w, a, j, b, i)

    alpha, beta = form(0), form(1)
    both = [[x+y for x, y in zip(a, b)] for a, b in zip(alpha, beta)]
    relation = defaultdict(int)
    for v in range(n):
        supplied = {(w, p): c for w, p, m, c in table[v]}
        assert len(supplied) == len(table[v])
        for w in range(n):
            for i, j in combinations(range(n), 2):
                c = R(both, v, w, i, j) - R(alpha, v, w, i, j) - R(beta, v, w, i, j)
                assert c == supplied.get((w, (1 << i) | (1 << j)), 0)
                if c:
                    assert sum(weights[x] for x in (v, w, i, j)) == 1
                    assert sum(x <= k for x in (v, w, i, j)) == 2
        for w, pair, middle, value in table[v]:
            if not (pair >> v & 1):
                relation[w, pair | (1 << v)] += value*(-1)**(middle >> v & 1)
    assert not any(relation.values())


def blocks(k, a):
    """V tensor exterior^(k-1) V* split by A-degree and diagonal weight."""
    n = 2*k + 1
    weights = list(range(k + 1)) + [-j for j in range(k)]
    parts = defaultdict(list)
    for first, count in [(range(k + 1), a), (range(k + 1, n), a - 1)]:
        if not 0 <= count <= k - 1:
            continue
        for I in combinations(range(k + 1), count):
            for J in combinations(range(k + 1, n), k - 1 - count):
                mask = sum(1 << i for i in I + J)
                difference = sum(weights[i] for i in I + J)
                for v in first:
                    parts[weights[v] - difference].append((v, mask))
    return parts


def independent(k, cols, table):
    """Test stacked columns (trace,D). Row numbers do not cross blocks."""
    n = 2*k + 1
    rows = defaultdict(dict)
    incident = [set() for _ in cols]
    for c, (v, mask) in enumerate(cols):
        if mask >> v & 1:
            r = -1 - (mask ^ (1 << v))
            rows[r][c] = (-1)**((mask & ((1 << v)-1)).bit_count())
            incident[c].add(r)
        for w, pair, middle, value in table[v]:
            if mask & pair == 0:
                r = n*(mask | pair) + w
                rows[r][c] = -value if (mask & middle).bit_count() & 1 else value
                incident[c].add(r)

    # Sparse elimination. Short rows first limit the number of new entries.
    queue = [(len(row), r) for r, row in rows.items()]
    heapify(queue)
    rank = 0
    while queue:
        size, r = heappop(queue)
        pivot = rows.get(r)
        if not pivot or len(pivot) != size:
            continue
        del rows[r]
        c = min(pivot, key=lambda j: len(incident[j]))
        for j in pivot:
            incident[j].remove(r)
        inverse = INVERSE[pivot.pop(c) % P]
        rank += 1
        for i in incident[c]:
            row = rows[i]
            factor = row.pop(c)*inverse % P
            for j, b in pivot.items():
                updated = (row.get(j, 0) - factor*b) % P
                if updated:
                    row[j] = updated
                    incident[j].add(i)
                else:
                    del row[j]
                    incident[j].remove(i)
            if row:
                heappush(queue, (len(row), i))
        incident[c].clear()
    return rank == len(cols)


def check(k, verbose=False):
    n = 2*k + 1
    table = coefficients(k)
    verify_coefficients(k, table)
    total = 0
    count = 0
    largest = 0
    for a in range(k + 1):
        parts = blocks(k, a)
        start = time.monotonic()
        for weight, cols in parts.items():
            assert independent(k, cols, table), (k, a, weight)
            total += len(cols)
            largest = max(largest, len(cols))
            count += 1
        if verbose:
            print(f'  degree {a}: {sum(map(len, parts.values()))} columns, '
                  f'{time.monotonic()-start:.2f}s', flush=True)
    assert total == n*comb(n, k-1)
    rank = total - comb(n, k-2) if k >= 2 else total
    print(f'k={k:2}  r={n:2}  blocks={count:4}  largest={largest:6}  '
          f'columns={total:9}  rank={rank:9}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('k', nargs='*', type=int, help='positive k values (r=2k+1)')
    parser.add_argument('--verbose', action='store_true')
    options = parser.parse_args()
    for k in options.k or range(1, 8):
        if k < 1:
            parser.error('k must be positive')
        check(k, options.verbose)


if __name__ == '__main__':
    main()
