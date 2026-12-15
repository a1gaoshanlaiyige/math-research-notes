#!/usr/bin/env python3
"""两组数学手稿的独立有限计算，2026-12-15。

运行 python3 research_checks.py
依赖 Python 3.10+、NumPy、SymPy。可用 python3 -m pip install numpy sympy 安装。
只做本地计算，无需下载仓库或访问网络。

核对版本
https://github.com/a1gaoshanlaiyige/math-research-notes/tree/e1e0c188dba4bc6b9768f0da22be53b555c63d8d
  1. information-theory/the-exact-nilpotency-class-threshold-for-the-ingleton-inequality.md §7
  2. k-theory/genus-five-absolute-k0-minimum.md §§2–3

第一项检查 2^21 阶例子的交集和下中心列。低类群的排除论证仍需单独阅读。
第二项检查判别式、有限域点数、H 和 K 矩阵及 KH² 的行列空间。
计算沿用文中的曲线模型与微分公式，不证明整 Dieudonné 模比较或 K₀ 的自然性结论。
"""

from itertools import product
from math import prod

import numpy as np
import sympy as sp


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def check_group():
    """用八位位串表示 F₂³ 上的函数，用四位位串表示 F₂ ⊕ F₂³。"""
    ideal = [x for x in range(256) if x.bit_count() % 2 == 0]
    translate = [
        [sum(1 << (i ^ k) for i in range(8) if (x >> i) & 1)
         for x in range(256)] for k in range(8)
    ]

    def vector_sum(mask):
        z = 0
        for i in range(8):
            if (mask >> i) & 1:
                z ^= 8 | i
        return z

    v = list(map(vector_sum, range(256)))
    one = (0, 0, 0, 0)

    def mul(g, h):
        x, y, z, k = g
        u, t, w, j = h
        # 先平移第二个元，再补上双线性交叉项。
        u, t = translate[k][u], translate[k][t]
        w ^= k if w & 8 else 0
        return x ^ u, y ^ t, z ^ w ^ v[x & t], k ^ j

    def inv(g):
        x, y, z, k = g
        w = z ^ v[x & y]
        return translate[k][x], translate[k][y], w ^ (k if w & 8 else 0), k

    def comm(g, h):
        return mul(mul(g, h), inv(mul(h, g)))

    def conjugate(g, subgroup):
        return {mul(mul(g, h), inv(g)) for h in subgroup}

    def generated(gens):
        # 在当前子群的右 Cayley 图上广度优先搜索。
        reached = {one}
        queue = [one]
        for g in queue:
            for s in gens:
                h = mul(g, s)
                if h not in reached:
                    reached.add(h)
                    queue.append(h)
        return reached

    # 后两个子群先在整个群代数上共轭，检查它们确实落回增广理想。
    A = {(a, 0, 0, k) for a, k in product(ideal, range(8))}
    B = {(0, b, 0, k) for b, k in product(ideal, range(8))}
    C = conjugate((1, 0, 0, 0), B)
    D = conjugate((0, 1, 0, 0), A)
    groups = [A, B, C, D]
    require(len(ideal)**2 * 16 * 8 == 2**21, "ambient order")
    for subgroup in groups:
        require(len(subgroup) == 1024, "subgroup order")
        for g in subgroup:
            require(g[0] in ideal and g[1] in ideal, "augmentation")
            require(mul(g, inv(g)) == mul(inv(g), g) == one, "inverse")

    pairs = list(map(len, [A & B, A & C, A & D, B & C, B & D, C & D]))
    triples = list(map(len, [A & B & C, A & B & D]))
    lhs = prod(pairs[:5])
    rhs = len(A) * len(B) * pairs[5] * prod(triples)
    require(pairs == [8, 8, 64, 64, 8, 1] and triples == [1, 1], "intersections")
    require((lhs, rhs) == (2**21, 2**20), "Ingleton")
    print("2^21 阶群 · 两两交集", pairs, "三重交集", triples, "违反比", lhs // rhs)

    # 两个理想、平移群和中心坐标各取一组基，得到整个群的生成集。
    # 所有长度 5 的左范交换子都消失时，长度 4 的交换子均中心化生成集。
    # 逐层取商可知每个下中心项由相应长度及更长的交换子生成。
    basis = [1 ^ (1 << i) for i in range(1, 8)]
    gens = ([(a, 0, 0, 0) for a in basis] + [(0, a, 0, 0) for a in basis]
            + [(0, 0, 0, k) for k in (1, 2, 4)] + [(0, 0, 1 << j, 0) for j in range(4)])
    current = set(gens)
    layers = []
    for length in range(2, 6):
        current = {comm(a, b) for a in current for b in gens} - {one}
        layers.append(current)
    require(layers[-2] and not layers[-1], "nilpotency class")
    orders = [len(generated(set.union(*layers[i:]))) for i in range(len(layers))]
    require(orders == [4096, 64, 8, 1], "lower central series")
    print("下中心列 · γ₂ 至 γ₅ 的阶", orders)


CURVES = {
    "C": ("301", "1100", "04221", "101314"),
    "D": ("010", "1001", "13011", "132214"),
}
MATRICES = {
    "C": ("00144 00322 03032 31201 40210", "44013 03441 12002 02223 30114"),
    "D": ("43113 10033 42132 03043 21341", "24203 02414 01403 20120 42000"),
}


def point_counts(degree):
    """独立搜索不可约多项式，再生成乘法对数表。域元素以五进制存储。"""
    q = 5**degree
    x = sp.Symbol("x")
    for coeff in product(range(5), repeat=degree):
        if not coeff[0]:
            continue
        poly = sp.Poly(x**degree + sum(c*x**i for i, c in enumerate(coeff)), x, modulus=5)
        if poly.is_irreducible:
            break
    else:
        raise ValueError("irreducible polynomial")

    def digits(value):
        return [(value // 5**i) % 5 for i in range(degree)]

    def multiply_raw(a, b):
        tmp = [0] * (2*degree - 1)
        for i, u in enumerate(digits(a)):
            for j, v in enumerate(digits(b)):
                tmp[i+j] += u*v
        for i in range(2*degree-2, degree-1, -1):
            for j, c in enumerate(coeff):
                tmp[i-degree+j] -= tmp[i]*c
        return sum(5**i * (tmp[i] % 5) for i in range(degree))

    for g in range(2, q):
        powers = [1]
        while (z := multiply_raw(powers[-1], g)) != 1:
            powers.append(z)
        if len(powers) == q-1:
            break
    require(len(powers) == q-1, "primitive element")
    logarithm = np.argsort(powers + [0])
    exponential = np.array(powers + powers + [0], dtype=int)

    def times(a, b):
        return exponential[np.where((a == 0) | (b == 0), -1, logarithm[a] + logarithm[b])]

    elements = np.arange(q)
    add = np.zeros((q, q), dtype=np.uint16)
    for i in range(degree):
        v = (elements // (5**i)) % 5
        add += (((v[:, None] + v[None, :]) % 5) * (5**i)).astype(np.uint16)

    def count(form):
        data = []
        for cs in form:
            p = 0
            for digit in cs[::-1]:
                p = add[times(p, elements), int(digit)]
            data.append(np.r_[p, int(cs[-1])])  # 最后一项对应 x = ∞
        total = int((data[0] == 0).sum())  # y = ∞
        for start in range(0, q+1, 64):
            yblock = data[0][start:start+64, None]
            for row in data[1:]:
                yblock = add[times(yblock, elements), row[start:start+64, None]]
            total += int((yblock == 0).sum())
        return total

    counts = [count(form) for form in CURVES.values()]
    print(f"F_{q} · {poly.as_expr()} · C, D", counts)
    require(counts == [[6, 26, 126, 626, 3501][degree-1]] * 2, "point counts")


def check_matrices(name):
    """用原稿 (4)、(6)、(7) 计算 (8)，检验 (9) 中的秩一矩阵。"""
    x = sp.Symbol("x")
    a, b, c, d = [sp.Poly(sum(int(r)*x**i for i, r in enumerate(cs)), x, modulus=5)
                  for cs in CURVES[name]]
    disc = b*b*c*c - 4*a*c**3 - 4*b**3*d - 27*a*a*d*d + 18*a*b*c*d
    require(disc.degree() == {"C": 14, "D": 13}[name], "discriminant degree")
    require(disc.gcd(disc.diff()).degree() == 0, "discriminant squarefree")
    zero = a - a
    # 依次取基 1, u, v。为了提取 K 只需记录 y 和常数两列。
    values = [(-b, c), (b*b-2*a*c, -3*a*d), (b*c-3*a*d, -2*b*d)]
    deriv = [(zero, zero),
             (b*b.diff()-c*a.diff()-a*c.diff(), -2*d*a.diff()-a*d.diff()),
             (b*c.diff()-a.diff()*d-2*a*d.diff(), -b.diff()*d-b*d.diff())]
    h_cols, k_cols = [], []
    for kind, shift in [(1, 1), (1, 2), (2, 1), (2, 2), (2, 3)]:
        r, u, v = zero + 1, zero, zero
        for _ in range(5):
            if kind == 1:
                r, u, v = -v*a*d, r-b*u-c*v, a*u
            else:
                r, u, v = -u*a*d-v*b*d, -u*c-d*v, r-c*v
        h_cols.append([int(p.nth(shift*5-j)) % 5 for p, n in [(u, 2), (v, 3)]
                       for j in range(1, n+1)])
        divisor = sp.Poly(x**(5*shift), x, modulus=5)
        positive = [p.div(divisor)[0] for p in (r, u, v)]
        forms = [-sum((p.diff()*values[i][j] + p*deriv[i][j]
                       for i, p in enumerate(positive)), zero) for j in range(2)]
        k_cols.append([int(p.nth(k)) % 5 for p, n in zip(forms, (2, 3)) for k in range(n)])
    H, K = np.array(h_cols).T, np.array(k_cols).T
    for m, expected in zip((H, K), MATRICES[name]):
        require(" ".join("".join(map(str, row)) for row in m) == expected, "matrix (8)")
    require(not (H @ H @ H % 5).any(), "H cubed")
    Z = K @ H @ H % 5
    v, z = ("14242", "03121") if name == "C" else ("40321", "40424")
    v, z = [np.array(list(map(int, word))) for word in (v, z)]
    compare = np.outer(v, v) if name == "C" else 4*np.outer(v, z)
    require(np.array_equal(Z, compare % 5), "matrix (9)")
    print(f"{name} · H, K 与原稿相符，KH² 的行空间和列空间相同", np.array_equal(Z, Z.T))


if __name__ == "__main__":
    check_group()
    for degree in range(1, 6):
        point_counts(degree)
    for name in CURVES:
        check_matrices(name)
    print("有限计算全部通过。")

