"""用有理数小例复核 LOWSLICE.md 的 (5)、(6) 和满秩子式的边缘概率。"""

from fractions import Fraction as F
from itertools import combinations
from random import Random


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def remove_projection(x, basis):
    v = list(x)
    for b, norm in basis:
        coefficient = dot(v, b) / norm
        if coefficient:
            v = [a - coefficient * w for a, w in zip(v, b)]
    return v


def orthogonal(vectors):
    basis = []
    for x in vectors:
        v = remove_projection(x, basis)
        norm = F(dot(v, v))
        if norm:
            basis.append((v, norm))
    return basis


def diagonal(basis, length):
    return [sum((v[i] ** 2 / norm for v, norm in basis), F(0))
            for i in range(length)]


def determinant(rows):
    matrix = [list(map(F, row)) for row in rows]
    det = F(1)
    for col in range(len(matrix)):
        pivot = next((row for row in range(col, len(matrix))
                      if matrix[row][col]), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            matrix[pivot], matrix[col] = matrix[col], matrix[pivot]
            det = -det
        det *= matrix[col][col]
        for row in range(col + 1, len(matrix)):
            coeff = matrix[row][col] / matrix[col][col]
            matrix[row] = [x - coeff * y
                           for x, y in zip(matrix[row], matrix[col])]
    return det


def check_minors(rows, rank, src, tgt, weight_src, weight_tgt, bound):
    left = [F(0)] * len(tgt)
    right = [F(0)] * len(src)
    total = F(0)
    for rr in combinations(range(len(tgt)), rank):
        for cc in combinations(range(len(src)), rank):
            w = determinant([[rows[i][h] for h in cc] for i in rr]) ** 2
            if not w:
                continue
            assert sum(weight_src[h] for h in cc) - sum(
                weight_tgt[i] for i in rr) <= bound
            total += w
            for i in rr:
                left[i] += w
            for h in cc:
                right[h] += w
    assert total > 0
    assert [v / total for v in left] == tgt
    assert [v / total for v in right] == src


def check_case(r, n, ell, p, j, i, rng):
    # P 为前 p 个外方向，K 的正交补和 I 各取前 j、i 个系数方向。
    N = 1 << r
    rows = [[0] * (n * N) for _ in range(ell * N)]
    for a in range(r):
        for x in range(n):
            for y in range(ell):
                if a < p and x >= j and y >= i:
                    continue
                entry = rng.randrange(-2, 3)
                for mask in range(N):
                    bit = 1 << a
                    if mask & bit:
                        sign = (-1) ** (mask & (bit - 1)).bit_count()
                        rows[y * N + mask - bit][x * N + mask] = sign * entry

    rowspace = orthogonal(rows)
    image = orthogonal(zip(*rows))
    assert len(rowspace) == len(image)
    src = diagonal(rowspace, n * N)
    tgt = diagonal(image, ell * N)
    weights = [(mask & ((1 << p) - 1)).bit_count() for mask in range(N)]
    if r == 2:
        check_minors(rows, len(image), src, tgt, weights * n, weights * ell,
                     (i + j) * N)

    def moment(projection):
        return sum((weights[h % N] - F(p, 2)) * x
                   for h, x in enumerate(projection)) / N

    assert moment(src) >= 0 >= moment(tgt)
    assert moment(src) - moment(tgt) <= i + j

    # 对 B 的正交基直接求 (1-Π_B) ι_a^* Π_B 的平方范数。
    loss = F(0)
    for b, norm in image:
        for a in range(p):
            bit = 1 << a
            inserted = [(((-1) ** (h & (bit - 1)).bit_count()) * b[h - bit]
                         if h & bit else 0) for h in range(ell * N)]
            perpendicular = remove_projection(inserted, image)
            loss += dot(perpendicular, perpendicular) / norm
    assert loss / N == -2 * moment(tgt)
    assert loss / N <= 2 * (i + j)


def main():
    rng = Random(20261212)
    cases = [(2, 2, 2, p, j, i) for p in range(3)
             for j in (0, 1) for i in (0, 1)]
    cases += [(3, 3, 2, 2, 1, 1), (3, 2, 3, 3, 0, 1),
              (4, 2, 2, 3, 1, 0), (4, 2, 2, 3, 0, 1)]
    for case in cases:
        check_case(*case, rng)
    print(f"LOWSLICE: {len(cases)} exact projection checks passed, "
          "including 12 exhaustive minor enumerations.")


if __name__ == "__main__":
    main()
