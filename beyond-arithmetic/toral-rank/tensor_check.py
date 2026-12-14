"""Integer checks for TENSOR.md on small exterior algebras.

NumPy is used only for small integer matrix products. Ranks are computed
by fraction-free elimination with Python integers.
"""

from functools import reduce
from itertools import combinations
from math import comb, gcd

import numpy as np


def rank(matrix):
    pivots = {}
    for vector in matrix:
        x = {i: int(a) for i, a in enumerate(vector) if a}
        while x:
            lead = min(x)
            if lead not in pivots:
                pivots[lead] = x
                break
            y = pivots[lead]
            p, q = y[lead], x[lead]
            x = {i: p * v for i, v in x.items()}
            for i, v in y.items():
                x[i] = x.get(i, 0) - q * v
                if not x[i]:
                    del x[i]
            common = reduce(gcd, x.values(), 0)
            if common > 1:
                x = {i: a // common for i, a in x.items()}
    return len(pivots)


def eye(n):
    return np.eye(n, dtype=np.int64)


def contraction(n, a):
    result = np.zeros((2 ** n, 2 ** n), dtype=np.int64)
    bit = 1 << a
    for mask in range(2 ** n):
        if mask & bit:
            result[mask - bit, mask] = (-1) ** (mask & (bit - 1)).bit_count()
    return result


def check(slices, length):
    n, k, k2 = np.shape(slices)
    assert k == k2
    N, copies = 2 ** n, k ** length
    width = copies * N
    subsets = [list(combinations(range(length), j)) for j in range(length + 1)]
    ext = [contraction(n, a) for a in range(n)]
    for a in range(n):
        for b in range(n):
            assert np.array_equal(ext[a].T @ ext[b] + ext[b] @ ext[a].T,
                                  int(a == b) * eye(N))

    def slot(index, matrix):
        return np.kron(np.kron(eye(k ** index), matrix), eye(k ** (length - index - 1)))

    coeff = [[slot(i, np.asarray(t, dtype=np.int64)) for t in slices]
             for i in range(length)]
    maps = [sum(np.kron(a, b) for a, b in zip(row, ext)) for row in coeff]
    zero = np.zeros((width, width), dtype=np.int64)
    arrows = []
    for j in range(length):
        blocks = []
        for target in subsets[j + 1]:
            row = []
            for source in subsets[j]:
                if set(source) <= set(target):
                    (i,) = set(target) - set(source)
                    row.append(maps[i])
                else:
                    row.append(zero)
            blocks.append(row)
        arrows.append(np.block(blocks))
    for d, e in zip(arrows, arrows[1:]):
        assert not np.any(e @ d)

    for j in range(3):
        lap = arrows[j].T @ arrows[j]
        if j:
            lap += arrows[j - 1] @ arrows[j - 1].T
        remainder = lap.copy()
        for ix, indices in enumerate(subsets[j]):
            ss = slice(ix * width, (ix + 1) * width)
            for i, mat in enumerate(maps):
                if i in indices:
                    remainder[ss, ss] -= mat @ mat.T
                    remainder[ss, ss] += np.kron(sum(t @ t.T for t in coeff[i]), eye(N))
                else:
                    remainder[ss, ss] -= mat.T @ mat
        # Assemble the Gram map by removing one marked coefficient factor.
        gram_rows = []
        if j:
            for base in subsets[j - 1]:
                for a in range(n):
                    row = []
                    for indices in subsets[j]:
                        if set(base) <= set(indices):
                            (i,) = set(indices) - set(base)
                            row.append(np.kron(coeff[i][a].T, eye(N)))
                        else:
                            row.append(zero)
                    gram_rows.append(row)
        if gram_rows:
            gram = np.block(gram_rows)
            assert np.array_equal(remainder, gram.T @ gram)
        else:
            assert not np.any(remainder)

    # Auxiliary maps for C_2 = R^2 tensor Lambda W, with dim R^2 = n.
    boundary = [np.vstack([np.kron(eye(len(level) * copies), op) for op in ext])
                for level in subsets]
    arrow2 = [np.kron(eye(n), d) for d in arrows]
    for j, d in enumerate(arrows):
        assert not np.any(arrow2[j] @ boundary[j] + boundary[j + 1] @ d)
    r_e = [rank(d) for d in arrows] + [0]
    r_delta = [len(level) * copies * (N - 1) for level in subsets]
    assert all(rank(mat) == r for mat, r in zip(boundary, r_delta))
    r_q = [rank(np.hstack((d, boundary[j + 1]))) - r_delta[j + 1]
           for j, d in enumerate(arrow2)] + [0]
    h_e = [len(level) * width - r_e[j] - r_e[j - 1]
           for j, level in enumerate(subsets)]
    for j in (0, 1):
        h_q = n * len(subsets[j]) * width - r_delta[j] - r_q[j] - r_q[j - 1]
        assert 0 <= h_q <= n * h_e[j] + h_e[j + 1] + comb(length, j + 2) * copies


if __name__ == "__main__":
    cases = [
        ([[[1, 2], [-1, 1]], [[2, 1], [1, 0]]], 3),
        ([[[1, 0], [0, 0]], [[0, 0], [0, 1]]], 3),
        ([[[1, 1], [1, 1]], [[0, 0], [0, 0]]], 3),
        ([[[2]], [[3]], [[-1]]], 4),
    ]
    for matrices, count in cases:
        check(matrices, count)
    print(f"TENSOR: {len(cases)} exact complexes, Laplacian Gram identities "
          "in degrees 0,1,2 and quotient cohomology bounds verified.")
