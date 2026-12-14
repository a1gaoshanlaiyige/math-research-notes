"""ACTIVE.md 的有限检查，全部用整数或有理数。"""

from fractions import Fraction as F
from itertools import combinations
from random import Random

from profile_check import C, prefix


def pivots(matrix):
    """整数消元同时返回一个非零满秩子式的行列号。"""
    rows = [row[:] for row in matrix]
    order = list(range(len(rows)))
    columns = []
    for j in range(len(rows[0])):
        p = len(columns)
        h = next((i for i in range(p, len(rows)) if rows[i][j]), None)
        if h is None:
            continue
        order[h], order[p] = order[p], order[h]
        rows[h], rows[p] = rows[p], rows[h]
        for i in range(p + 1, len(rows)):
            if rows[i][j]:
                scale, coeff = rows[p][j], rows[i][j]
                rows[i] = [scale * a - coeff * b
                           for a, b in zip(rows[i], rows[p])]
        columns.append(j)
    return order[:len(columns)], columns


def rank(matrix):
    return len(pivots(matrix)[1])


def minor(matrix, rr, cc):
    return [[matrix[i][j] for j in cc] for i in rr]


def contraction(n, bit):
    """bit=0 表示恒等，其余取指标收缩，n 是外代数总维数。"""
    if bit == 0:
        return [(j, j, 1) for j in range(n)]
    return [(j - bit, j, (-1) ** (j & (bit - 1)).bit_count())
            for j in range(n) if j & bit]


def bridge(p, trial, rng):
    # 两个对角复形各为四份外代数，初始箭头 0→1、4→5。
    n = 1 << p
    size = 8 * n
    D = [[0] * size for _ in range(size)]
    for a in [0, 4]:
        for j in range(n):
            D[(a + 1) * n + j][a * n + j] = 1
    # 压缩跨块矩阵任取恒等与收缩的整数线性组合。
    bits = [0] + [1 << j for j in range(p)]
    for i in [6, 7]:
        for j in [2, 3]:
            for bit in bits:
                value = rng.randrange(-1, 2) if bit or trial % 3 else 0
                for u, v, sign in contraction(n, bit):
                    D[i * n + u][j * n + v] += sign * value

    # 分块下三角幺幂共轭。每个扰动至少降低一级外次数，
    # 故 D^0 的代表仍由分量 2、3、6、7 给出。
    for _ in range(trial % 8):
        i, j = rng.sample(range(8), 2)
        if i < 4 <= j:
            i, j = j, i
        ops = contraction(n, rng.choice(bits[1:]))
        for u, v, sign in ops:
            D[i * n + u] = [x + sign * y for x, y in
                            zip(D[i * n + u], D[j * n + v])]
        for u, v, sign in ops:
            for row in D:
                row[j * n + v] -= sign * row[i * n + u]

    degree = [(i % n).bit_count() for i in range(size)]
    assert all(degree[i] <= degree[j] for i, row in enumerate(D)
               for j, value in enumerate(row) if value)
    for row in D:
        product = [0] * size
        for t, x in enumerate(row):
            if x:
                product = [a + x * y for a, y in zip(product, D[t])]
        assert not any(product)
    D0 = [[x if degree[i] == degree[j] else 0
           for j, x in enumerate(row)] for i, row in enumerate(D)]
    E = 0
    for base in (0, 4 * n):
        indices = range(base, base + 4 * n)
        E += rank([[D[i][j] - D0[i][j] for j in indices] for i in indices])
    M = minor(D, range(6 * n, 8 * n), range(2 * n, 4 * n))
    M0 = minor(D0, range(6 * n, 8 * n), range(2 * n, 4 * n))
    rr, cc = pivots(M)
    loss = len(rr) - rank(M0)
    h = 4 * n - 2 * len(rr)
    assert h <= size - 2 * rank(D) + 6 * E
    assert h + 2 * loss == size - 2 * rank(D0)
    assert h >= 0 and loss >= 0
    assert loss <= sum(degree[j] for j in cc) - sum(degree[i] for i in rr)
    if p <= 2:
        for rows in combinations(range(2 * n), len(rr)):
            for cols in combinations(range(2 * n), len(rr)):
                if not rows or rank(minor(M, rows, cols)) == len(rr):
                    assert loss <= sum(degree[j] for j in cols) - sum(
                        degree[i] for i in rows)
    return loss > 0, E > 0


def profile(k):
    # 核对第 5 节的两个格子、三个前缀条件和 D_{q+1}-D_q。
    q = k // 3

    def B(j):
        return C(k, j) + C(k, j - 1)

    h = [0] * (k + 1)
    h[q] = h[k - q] = -B(q + 1)
    h[q + 1] = h[k - q - 1] = B(q)
    s0, s1, s2, _ = prefix(k, h)

    def D(j, n, A, s):
        near = C(k, j + 1) + C(k, j - 1)
        far = C(k, j + 2) + C(k, j - 2)
        return (F(n * (near - far) + A * near)
                + F(s, 2) * (2 * C(k, j) - near)) / B(j)

    for args, expected in [((1, 0, 0), s1 - s2), ((0, 1, 0), s1),
                           ((0, 0, 1), (s0 - s1) / 2)]:
        assert expected == F(B(q), 1 << k) * (D(q + 1, *args) - D(q, *args))
    slope = k * (D(q + 1, 1, 2, 0) - D(q, 1, 2, 0))
    if k >= 300:
        assert abs(slope - F(23, 4)) < F(3, 2)
    return slope


if __name__ == "__main__":
    random = Random(20261212)
    cases = [bridge(p, j, random) for p in range(1, 4) for j in range(24)]
    assert any(lost and changed for lost, changed in cases)
    print("ACTIVE bridge cases:", len(cases))
    print("Positive rank loss:", sum(x for x, _ in cases))
    print("Changed diagonal blocks:", sum(y for _, y in cases))
    ks = list(range(24, 161)) + [300, 301, 302, 600, 601, 602, 1200]
    slopes = [profile(k) for k in ks]
    print("PROFILE prefix and slope checks:", len(slopes))
