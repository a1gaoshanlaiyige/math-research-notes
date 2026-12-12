"""Exact small checks of the restricted-minor argument in MINORS.md.

These toy complexes test the linear algebra only. All arithmetic is integral
or rational. No manifold or Poincare duality algebra is inferred.
"""

from fractions import Fraction
from itertools import combinations


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def kernel(matrix):
    reduced = [list(map(Fraction, row)) for row in matrix]
    n = len(matrix[0])
    pivots = []
    for col in range(n):
        h = len(pivots)
        j = next((i for i in range(h, len(matrix)) if reduced[i][col]), None)
        if j is None:
            continue
        reduced[h], reduced[j] = reduced[j], reduced[h]
        reduced[h] = [x / reduced[h][col] for x in reduced[h]]
        for i in range(len(matrix)):
            if i != h and reduced[i][col]:
                a = reduced[i][col]
                reduced[i] = [x - a * y for x, y in zip(reduced[i], reduced[h])]
        pivots.append(col)
    for j in range(n):
        if j not in pivots:
            x = [Fraction(int(i == j)) for i in range(n)]
            for i, col in enumerate(pivots):
                x[col] = -reduced[i][j]
            yield x


def projection(vectors, n):
    """Diagonal of the orthogonal projection onto a span."""
    basis = []
    for x in vectors:
        x = list(map(Fraction, x))
        for y, norm in basis:
            a = dot(x, y) / norm
            x = [u - a * v for u, v in zip(x, y)]
        norm = dot(x, x)
        if norm:
            basis.append((x, norm))
    return [sum((v[i] ** 2 / norm for v, norm in basis), Fraction(0))
            for i in range(n)]


def rank(rows):
    return len(rows[0]) - len(list(kernel(rows)))


def determinant(matrix):
    """Fraction-free elimination on an integer matrix."""
    n = len(matrix)
    if not n:
        return 1
    sign = previous = 1
    for j in range(n - 1):
        i = next((i for i in range(j, n) if matrix[i][j]), None)
        if i is None:
            return 0
        if i != j:
            matrix[i], matrix[j] = matrix[j], matrix[i]
            sign = -sign
        pivot = matrix[j][j]
        for i in range(j + 1, n):
            for a in range(j + 1, n):
                q = pivot * matrix[i][a] - matrix[j][a] * matrix[i][j]
                assert q % previous == 0
                matrix[i][a] = q // previous
        previous = pivot
    return sign * matrix[-1][-1]


def toy(alpha, beta, gamma, eta, phi, extra):
    # Four coefficient spaces tensor Lambda(R^2). The left and right
    # blocks each have two coefficient spaces. All entries are contractions.
    matrix = [[0] * 16 for _ in range(16)]
    for i, j, coeff in [(0, 1, alpha), (2, 3, beta), (0, 2, gamma),
                        (1, 3, eta), (1, 2, phi), (0, 3, extra)]:
        for mask in range(4):
            for a, x in enumerate(coeff):
                bit = 1 << a
                if mask & bit:
                    sign = (-1) ** (mask & (bit - 1)).bit_count()
                    matrix[4 * j + mask - bit][4 * i + mask] = x * sign
    assert all(not dot(x, y) for x in matrix for y in transpose(matrix))
    return matrix


def check(matrix):
    columns = transpose(matrix)
    left = [row[:8] for row in matrix[:8]]
    right = [row[8:] for row in matrix[8:]]
    a, b, d = rank(left), rank(right), rank(matrix)
    rowsets = [idx for idx in combinations([i for i in range(16) if any(matrix[i])], d)
               if sum(i < 8 for i in idx) == a]
    colsets = [idx for idx in combinations([i for i in range(16) if any(columns[i])], d)
               if sum(i >= 8 for i in idx) == b]
    # E_R = second projection of D applied to ker(first projection of D).
    er = projection(([dot(row, x) for row in matrix[8:]]
                     for x in kernel(matrix[:8])), 8)
    el = projection(([dot(col, x) for col in columns[:8]]
                     for x in kernel(columns[8:])), 8)
    va, ub = projection(transpose(left), 8), projection(right, 8)
    ua, vb = projection(left, 8), projection(transpose(right), 8)
    hr = [1 - x - y for x, y in zip(ub, er)]
    hl = [1 - x - y for x, y in zip(va, el)]
    assert sum(hr) + sum(hl) == 16 - 2 * d
    minors = []
    for rows in rowsets:
        for cols in colsets:
            det = determinant([[matrix[i][j] for j in cols] for i in rows])
            if det:
                minors.append((rows, cols, det ** 2))
    total = sum(z for _, _, z in minors)
    assert total
    p_row = [Fraction(sum(z for rows, _, z in minors if i in rows), total)
             for i in range(16)]
    p_col = [Fraction(sum(z for _, cols, z in minors if i in cols), total)
             for i in range(16)]
    assert p_row == va + er
    assert p_col == el + ub

    for mask in range(4):
        w = [(i & mask).bit_count() for i in range(16)]
        w0 = [x - Fraction(mask.bit_count(), 2) for x in w]
        deleted = [[matrix[i][j] if w[i] == w[j] else 0
                    for j in range(16)] for i in range(16)]
        loss = d - rank(deleted)
        assert all(sum(w[j] for j in cols) - sum(w[i] for i in rows) >= loss
                   for rows, cols, _ in minors)
        moment = lambda p: dot(w0, p)
        assert moment(ua) >= 0 >= moment(va)
        assert moment(ub) >= 0 >= moment(vb)
        diff = moment(p_col) - moment(p_row)
        assert diff == -2 * moment(va) + 2 * moment(ub) - moment(hl) + moment(hr)
        assert diff >= loss
    return len(minors)


if __name__ == "__main__":
    zero = (0, 0)
    cases = [
        toy((1, 1), (1, 1), (2, -1), (2, -1), zero, (1, 3)),
        toy((1, 1), (1, 1), (3, -2), (3, -2), (2, 2), (1, 1)),
        toy((1, -2), (3, 1), (1, -2), (-3, -1), zero, (1, 1)),
        toy((1, 0), zero, (0, 1), (1, 0), (2, 0), (3, 1)),
        toy(zero, (0, 1), (0, 1), (1, 2), (0, 2), (2, 5)),
        toy(zero, zero, (1, 3), (2, 1), (-2, 2), (1, 1)),
        toy(zero, zero, zero, zero, zero, zero),
    ]
    count = sum(check(case) for case in cases)
    print(f"MINORS: {len(cases)} complexes, {count} nonzero restricted "
          "maximal minors, all four coordinate deletions checked exactly.")
