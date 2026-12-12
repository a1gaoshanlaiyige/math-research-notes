"""核对 MODULES.md 的有限矩阵、十维分拆和定量界。只用 Python 标准库。"""

from fractions import Fraction
from itertools import combinations
from math import comb


def rank(columns):
    """稀疏列在有理数域上的精确秩。"""
    pivots = {}
    for column in columns:
        col = {i: Fraction(v) for i, v in column.items() if v}
        while col:
            pivot = min(col)
            value = col[pivot]
            if pivot not in pivots:
                pivots[pivot] = {i: v / value for i, v in col.items()}
                break
            for i, v in pivots[pivot].items():
                col[i] = col.get(i, 0) - value * v
                if col[i] == 0:
                    del col[i]
    return len(pivots)


def contraction_columns(r, n, k):
    """完整输入 V⊗Λ²W，输出首因子模去前 k 个坐标，末两因子模 δΛ²W。"""
    for a in range(n):
        for u, v in combinations(range(r), 2):
            column = {}
            for i, j, sign in ((u, v, 1), (v, u, -1)):
                if i < k:
                    continue
                # 对称化只在 W 分量进行，V' 的基下标始终至少是 r。
                b, c = sorted((a, j)) if a < r else (a, j)
                column[i, b, c] = sign
            yield column


def kernel_loss(r, n, k):
    return (k * comb(r + 1, 2) - comb(r + 2, 3) + comb(r - k + 2, 3)
            + (n - r) * comb(k, 2))


def check_contractions():
    count = 0
    for r in range(1, 10):
        for n in (r, r + 1, r + 3):
            full = n * comb(r, 2) - comb(r, 3)
            for k in range(r + 1):
                actual = rank(contraction_columns(r, n, k))
                assert actual == full - kernel_loss(r, n, k), (r, n, k)
                count += 1
    return count


def partitions(n, limit):
    if n == 0:
        yield ()
    for i in range(min(n, limit), 0, -1):
        for rest in partitions(n - i, i):
            yield (i,) + rest


def check_partitions():
    pairs = {}
    for parts in partitions(5, 5):
        coeffs = [1]
        for d in parts:
            new = [0] * (len(coeffs) + d)
            for j, a in enumerate(coeffs):
                for h in range(d + 1):
                    new[j + h] += a
            coeffs = new
        assert len(coeffs) == 6 and coeffs == coeffs[::-1]
        pairs.setdefault(len(parts), []).append(tuple(coeffs[1:3]))
    assert pairs == {1: [(1, 1)], 2: [(2, 2), (2, 3)], 3: [(3, 4), (3, 5)],
                     4: [(4, 7)], 5: [(5, 10)]}
    return pairs


def estimate(r, n, m, ell, s, increments=()):
    """式 (2) 的下界，向上取整到偶数，亦使用单位和顶格。"""
    assert n >= r >= 1 and all(0 <= p <= r for p in increments)
    assert len(increments) <= n and sum(increments) <= ell
    u = max(0, r * (n - r) - ell)
    a = max(0, n * comb(r, 2) - comb(r, 3) - r * ell - s)
    g = max(0, m * r - s)
    odd = 2 * m + s
    even = 2 + 2 * n + 2 * ell
    extra = odd + n - r + max(0, ell - n * r + comb(r, 2))

    def joint(k):
        return (max(0, u - k * (n - r)) + max(0, a - kernel_loss(r, n, k))
                + max(0, g - k * m))

    corr = joint(0) + sum(joint(r - p) for p in increments)
    numerator = (1 << r) * (even - odd) + 2 * extra + 4 * corr
    denominator = 2 * (even + odd)
    return max(2, 2 * ((numerator + denominator - 1) // denominator))


def check_estimates():
    base = 1 << 20
    assert estimate(20, 20, 0, 40, 0) == base + 62
    assert estimate(20, 20, 0, 40, 0, (20,)) == base + 122
    gains = [estimate(20, 20, 0, ell, 0) - base for ell in range(30, 54)]
    assert min(gains) > 0 and gains == sorted(gains, reverse=True)
    return min(gains), max(gains)


if __name__ == "__main__":
    print("有理收缩矩阵通过", check_contractions(), "组")
    print("十维取等参数", check_partitions())
    print("秩 20、第四 Betti 数 30 至 53 的最小及最大增量", check_estimates())
