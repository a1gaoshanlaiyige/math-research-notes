"""Independent integer and rational checks of the centered cubic theorem.

Run python3 -IBS check.py with assertions enabled. Python 3.10+, no packages.
The input grids are finite and do not substitute for the Lean proofs.
"""

from fractions import Fraction as F
from itertools import permutations, product

if not __debug__:
    raise SystemExit("Enable assertions for these checks.")


def s2(n):
    return F((n - 2) ** 2, n * (n - 1))


def h(n):
    return s2(n) + F(1, n)


def complete(k, m, block):
    it = iter(block)
    a = []
    for _ in range(k - 1):
        row = [next(it) for _ in range(m - 1)]
        a.append(row + [-sum(row)])
    return a + [[-sum(c) for c in zip(*a)]]


def outer(k, m):
    return [
        [(k * (i == 0) - 1) * (m * (j == 0) - 1) for j in range(m)] for i in range(k)
    ]


def triple_test(a, s):
    """Planar test for positive equality, without a complex square root."""
    cols = [(x, y - z) for x, y, z in zip(*a)]
    if len(cols) == 4:
        (x, y), *others = cols
        cols = [(x + p, y + q) for p, q in others]
    if any(3 * (3 * x * x + y * y) != 2 * s for x, y in cols):
        return False
    (x, y), (u, v), (p, q) = cols
    return (
        3 * x * u * q + 3 * x * v * p + 3 * y * u * p - y * v * q == 0
        and 3 * x * u * p - x * v * q - y * u * q - y * v * p > 0
    )


def le_surd(x, y, r):
    """x <= y sqrt(r) exactly, with r positive."""
    assert r > 0
    if x <= 0 <= y:
        return True
    if y < 0 < x:
        return False
    return x * x <= y * y * r if y >= 0 else x * x >= y * y * r


def check(a, detail=False):
    k, m = len(a), len(a[0])
    if k > m:
        return check(list(zip(*a)), detail)
    assert k >= 2 and all(len(row) == m and sum(row) == 0 for row in a)
    assert all(sum(c) == 0 for c in zip(*a))
    values = [x for row in a for x in row]
    s = sum(x * x for x in values)
    f = sum(x**3 for x in values)
    top = max(values)
    assert top > 0
    v = F(1, 18) if k == m == 3 else s2(k) * s2(m)
    assert f * f <= v * s**3
    if k == 2:
        assert f == 0
        return False
    eq = f > 0 and f * f == v * s**3
    if k == 3 and m <= 4:
        assert eq == triple_test(a, s)
        if m == 3:
            assert eq == all(
                sorted(2 * x for x in r) == [-top, -top, 2 * top] for r in a
            )
        return eq
    # In this range the nearest positive product is at a largest entry.
    beta2 = F((k - 1) * (m - 1), k * m)
    assert top**2 <= s * beta2
    assert eq == (top**2 == s * beta2)
    ratio = F((k - 2) * (m - 2), (k - 1) * (m - 1))
    assert ratio**2 * beta2 == v
    assert le_surd(2400 * f - 2 * top * s * ratio, 2398, s**3 * v)
    if not detail:
        return eq
    # Q=A's squared-margin product divided by the sharp constant.
    rows = [F(sum(x * x for x in r), s) for r in a]
    cols = [F(sum(x * x for x in c), s) for c in zip(*a)]
    R = sum(x * x for x in rows)
    C = sum(y * y for y in cols)
    assert R <= h(k) and C <= h(m)
    W = sum(
        (F(x * x, s) - r * c) ** 2
        for line, r in zip(a, rows)
        for x, c in zip(line, cols)
    )
    assert W <= min(h(k) - R, h(m) - C)
    d2 = (R - F(1, k)) * (C - F(1, m))
    dot = sum(
        x * (r - F(1, k)) * (c - F(1, m))
        for line, r in zip(a, rows)
        for x, c in zip(line, cols)
    )
    g = v - F(1, k * m)
    assert g > 0 and h(k) <= 60 * g
    # ||alpha A - D||^2 <= L alpha(alpha - T(A)), A normalized.
    L = 2 * (1 + h(k) / g)
    assert le_surd(d2 + (1 - L) * v, 2 * dot - L * F(f, s), v / s)
    assert le_surd(1 - d2 / v - 81, -81 * F(f, s), 1 / (s * v))
    return eq


def witnesses():
    count = 0
    for k, m in product(range(3, 18), repeat=2):
        b = outer(k, m)
        assert check(b, True) == ((k, m) != (3, 3))
        count += 1
        if k == 3 and m in (3, 4):
            continue
        for q in (1, 11, 10**6):
            perturbed = [
                [
                    q * x + (int(i == 1) - int(i == 2)) * (int(j == 1) - int(j == 2))
                    for j, x in enumerate(line)
                ]
                for i, line in enumerate(b)
            ]
            assert not check(perturbed, True)
            count += 1
    tri = [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]]
    four = [[20, -6, -7, -7], [-10, 3, 8, -1], [-10, 3, -1, 8]]
    for a in [tri, [r + [0] for r in tri], four]:
        assert check(a, True)
        assert check(list(zip(*a)), True)
        assert any(
            a[0][p] * a[1][q] != a[0][q] * a[1][p]
            for p, q in product(range(len(a[0])), repeat=2)
        )
        count += 2
    print("Product, perturbation and rank-two tests:", count)


def permutation_moments():
    """Enumerate ordered injections, without sampling or using the moment formulas."""
    setups = draws = 0
    for m in range(3, 8):
        for k in range(2, m + 1):
            block = [((i * i + 5 * i + 13) % 11) - 5 for i in range((k - 1) * (m - 1))]
            cases = [outer(k, m), complete(k, m, block)]
            if k == 3:
                cases.append(
                    [[3 * (i == j) - int(j < 3) for j in range(m)] for i in range(3)]
                )
            for a in cases:
                vals = [
                    sum(r[q] for r, q in zip(a, pi)) for pi in permutations(range(m), k)
                ]
                s = sum(x * x for r in a for x in r)
                f = sum(x**3 for r in a for x in r)
                d = len(vals)
                assert s > 0 and sum(vals) == 0
                assert (m - 1) * sum(x * x for x in vals) == d * s
                assert (m - 1) * (m - 2) * sum(x**3 for x in vals) == d * m * f
                if k >= 3:
                    sharp = F(1) if k == m == 3 else m * s2(k)
                    skew_sq = F(
                        sum(x**3 for x in vals) ** 2 * d, sum(x * x for x in vals) ** 3
                    )
                    assert skew_sq <= sharp
                    if a == cases[0] and (k, m) != (3, 3):
                        assert skew_sq == sharp
                        assert sorted(vals) == sorted(
                            [(k - 1) * m] * (d // m)
                            + [-m] * ((k - 1) * d // m)
                            + [0] * ((m - k) * d // m)
                        )
                setups += 1
                draws += d
    print("Injection moment checks:", setups, "arrays,", draws, "injections")


def main():
    total = 0
    for k, m in [(2, 4), (3, 3), (3, 4), (3, 5), (4, 4)]:
        count = hits = 0
        for block in product((-1, 0, 1), repeat=(k - 1) * (m - 1)):
            if not any(block):
                continue
            hits += check(complete(k, m, block), True)
            count += 1
        assert count == 3 ** ((k - 1) * (m - 1)) - 1
        total += count
        print(f"{k} x {m}: {count} matrices, {hits} positive nonzero equality cases")
    print("Nonzero completed ternary blocks:", total)
    hits = sum(
        check(complete(3, 3, b)) for b in product(range(-2, 3), repeat=4) if any(b)
    )
    assert hits == 6
    print("Extra 3 x 3 grid: 624 nonzero matrices, six positive maximizers")
    witnesses()
    permutation_moments()
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
