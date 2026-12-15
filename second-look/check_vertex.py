"""A second check of the explicit polar vertex in the integral power basis.

Run with Python 3.10+ and the standard library. This calculation needs only
the 105 numerators printed in HalfVertex.lean. It checks extremality by a
nonzero minor. Lean proves it separately by elimination along lines.
"""
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path
import re

from conductor import powers, require

HERE = Path(__file__).resolve().parent
SHAPE = (3, 5, 7)
CELLS = tuple(product(*(range(m) for m in SHAPE)))


def data():
    src = (HERE / "HalfVertex.lean").read_text(encoding="utf-8")
    matches = re.findall(r"def numerator : Vector ℕ 105 :=\s*#v\[([\d,\s]+)\]", src)
    require(len(matches) == 1, "Expected one numerator table")
    values = [int(n) for n in matches[0].split(",")]
    require(len(values) == 105 and min(values) >= 0, "Malformed numerator table")
    return values


def determinant(matrix):
    """Bareiss elimination with exact integer division and row swaps."""
    a = [list(row) for row in matrix]
    n = len(a)
    require(n > 0 and all(len(row) == n for row in a), "Not a square matrix")
    swap_sign, previous = 1, 1
    for k in range(n - 1):
        source = next((j for j in range(k, n) if a[j][k]), None)
        if source is None:
            return 0
        if k != source:
            a[k], a[source] = a[source], a[k]
            swap_sign *= -1
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                x = a[i][j] * pivot - a[i][k] * a[k][j]
                a[i][j], rem = divmod(x, previous)
                require(rem == 0, "Inexact determinant division")
            a[i][k] = 0
        previous = pivot
    return swap_sign * a[-1][-1]


def verify(values):
    require(len(values) == 105 and all(type(x) is int and x >= 0 for x in values),
            "Expected 105 nonnegative integers")
    w = dict(zip(CELLS, values))
    for axis, size in enumerate(SHAPE):
        lines = {}
        for point, value in w.items():
            key = point[:axis] + point[axis + 1:]
            lines[key] = lines.get(key, 0) + value
        require(len(lines) == 105 // size and set(lines.values()) == {2 * size},
                f"Line-sum mismatch on axis {axis}")

    # Work in Z[X] / Phi_105. The first 48 powers form an integral basis.
    # The point is f = normal / 2. Thus normal applied to root e is 2-w[e].
    roots = powers(105)
    exps = [(35 * i + 21 * j + 15 * k) % 105 for i, j, k in CELLS]
    require(sorted(exps) == list(range(105)) and len(roots[0]) == 48, "CRT or degree")
    targets = {e: 2 - x for e, x in zip(exps, values)}
    normal = [targets[e] for e in range(48)]
    require(gcd(*normal) == 1, "Normal must be primitive")
    for e, row in enumerate(roots):
        require(sum(x * y for x, y in zip(normal, row)) == targets[e] <= 2,
                f"Incorrect value on power {e}")

    # These are flat array indices, not exponents. A nonsingular system of
    # 48 active constraints determines f uniquely in the 48-dimensional dual.
    active = [i for i, u in enumerate(values) if u == 0]
    omitted = {90, 91, 94, 101}
    require(len(active) == 52 and omitted <= set(active), "Unexpected active constraints")
    minor = [roots[exps[i]] for i in active if i not in omitted]
    det = determinant(minor)
    require(abs(det) == 2, "Unexpected active minor")

    # Independent permutations of the axes preserve feasibility and vertices.
    # The first two permutations are recovered by squared slice sums.
    moments = [[sum(t*t for p, t in w.items() if p[axis] == j) for j in range(size)]
               for axis, size in enumerate(SHAPE[:2])]
    require(all(len(set(row)) == len(row) for row in moments), "Slice collision")
    pairs = [(w[0, 0, k], w[0, 4, k]) for k in range(7)]
    require(len(set(pairs)) == 7, "Column collision")
    count = prod(factorial(m) for m in SHAPE)
    print("CRT=105 rank=48 lines=71 active=52 abs(det)=", abs(det), sep="")
    print("primitive normal on powers 0..47 =", normal)
    print("slice squares =", moments, "column pairs =", pairs)
    print(f"PASS: exact denominator 2, orbit size {count} (lower bound).")


if __name__ == "__main__":
    verify(data())
