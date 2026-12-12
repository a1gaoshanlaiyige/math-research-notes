"""十一维反射恒等式、归一化比值及小秩下界的有理数检验。"""
from fractions import Fraction as F
from math import comb


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def data(r):
    row = [comb(r, i) for i in range(r + 1)]
    t = (r - 1) // 2

    def C(i):
        return row[i] if 0 <= i <= r else 0

    def M(i):
        return r * C(i) - C(i + 1) if 1 <= i <= r else 0

    def S(k):
        return sum(C(i) for i in range(t - k + 1, t + k + 1))

    return C, M, S


def reflection(r):
    C, _, _ = data(r)
    # 把各页互补箭头看作一对。只测试一个自变量为 1 的情形，另测常数项。
    arrows = {(p, q, i) for p in range(2, 10) for q in range(r + 1)
              for i in range(2, min(9 - p, q + 1) + 1)}

    def dual(a):
        p, q, i = a
        return 11 - p - i, r + i - 1 - q, i

    pairs = sorted(a for a in arrows if a <= dual(a))
    cases = [None, 2, 3, 4, 5] + pairs
    for var in cases:
        n, m, ell, s = dims = [int(var == p) for p in range(2, 6)]
        page = {(p, q): dims[min(p, 11 - p) - 2] * C(q)
                for p in range(2, 10) for q in range(r + 1)}
        for q in range(r):
            page[2, q] -= C(q + 1)
            page[9, r - q] -= C(q + 1)
        saved = {}
        for i in range(2, 8):
            if isinstance(var, tuple) and var[2] == i:
                for p, q, _ in {var, dual(var)}:
                    page[p, q] -= 1
                    page[p + i, q - i + 1] -= 1
            if i <= 3:
                saved[i + 1] = page.copy()

        def V(i):
            return (saved[4].get((2, i + 1), 0)
                    + saved[3].get((3, i), 0))

        def U(j):
            return (V(j + 1) + V(j + 2) + (ell - m) * C(j + 1)
                    - n * C(j + 2) + C(j + 3) + s * C(j))

        def left(j):
            return sum(page.get((p, 5 + j - p), 0) for p in range(2, 6))

        check(left(-3) == n - r, ("endpoint", r, var))
        for j in range(-2, r + 3):
            check(left(j) - left(r - j) == U(j) - U(r - j),
                  ("reflection", r, var, j))
    return len(cases) * (r + 5)


def constants(r):
    """r >= 4. Return S_1, S_2, S_3, T, E, D of ELEVEN.md."""
    C, M, S = data(r)
    T = E = D = F(0)
    for j in range(-2, (r - 1) // 2 + 1):
        for k in (1, 2):
            i, h = j + k, r - j + k
            if i == -1:
                continue
            alpha = 1 - F(M(h + 1), M(i + 1))
            beta = 1 - F(C(h), C(i))
            check(1 >= alpha >= beta >= 0, ("ratios", r, j, k))
            T += alpha * M(i + 1)
            E += alpha * C(i)
            D += alpha * C(i - 1)
    check(T == r * (S(2) + S(3)) - S(3) - S(4) + 2, ("sum", r))
    return S(1), S(2), S(3), T, E, D


def bound(r, n, m, ell, e, d):
    """r >= 4. Return a rational lower bound on b(X)."""
    s1, s2, s3, T, E, D = constants(r)
    return 2 * (2 * (n - r) + ell * s1 + (m - n) * s2 + s3
                + F(n, r) * T - e * E - d * D)


def small_ranks():
    for r in (1, 3, 4, 5):
        check(1 + r * r - comb(r, 2) - 3 * r // 5
              + r * comb(r, 2) - comb(r, 3) - r * (3 * r // 5) >= 2**r, r)
    ratios = []
    for r in range(6, 256):
        s1, s2, s3, T, E, D = constants(r)
        P = max(0, E - s1, D)
        L = s3 - r * s2 + T - 3 * r * P / 5
        check(L >= 2**r, ("lower", r, L))
        ratios.append((L / 2**r, r))
    return min(ratios)


if __name__ == "__main__":
    count = sum(reflection(r) for r in range(1, 26))
    ratio, rank = small_ranks()
    print(f"PD11: {count} affine identities, r=1..25")
    print(f"r=6..255: min L_r / 2^r = {ratio} at r={rank}")
