"""Exact checks for the height-two facet of C_105. Python 3.9+, standard library.

Run 'python3 verify_facet.py' in any directory. No network or filesystem I/O.
The computation verifies the finite data, not the general counting argument.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import factorial, prod


# Three 5-by-7 blocks of 2w. Column position in this string array is k.
BLOCKS = (
    ("0322160", "4000604", "1000346", "0626000", "5162000"),
    ("3000506", "0006062", "0560300", "6040202", "1504040"),
    ("3344000", "2660000", "5106020", "0000464", "0000626"),
)
SHAPE = (3, 5, 7)
CELLS = tuple(product(*(range(p) for p in SHAPE)))
BASIS = tuple(product(*(range(p - 1) for p in SHAPE)))
EXTRA = (90, 91, 94, 101)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def coordinates(cell):
    """Coordinates of a root after deleting the last index on each axis."""
    return tuple(
        prod(-1 if i == p - 1 else int(i == j) for i, j, p in zip(cell, label, SHAPE))
        for label in BASIS
    )


def check_vertex():
    entries = {(i, j, k): int(BLOCKS[i][j][k]) for i, j, k in CELLS}
    for axis, length in enumerate(SHAPE):
        lines = Counter()
        for cell, value in entries.items():
            lines[cell[:axis] + cell[axis + 1 :]] += value
        require(
            len(lines) == 105 // length and set(lines.values()) == {2 * length},
            "Line-sum mismatch",
        )
    normal = [2 - entries[cell] for cell in BASIS]
    for cell, value in entries.items():
        require(
            sum(a * b for a, b in zip(normal, coordinates(cell))) == 2 - value,
            "Inconsistent normal",
        )
    require(entries[0, 0, 4] == 1, "Expected a primitive normal")
    for axis in range(2):
        moments = [
            sum(v * v for cell, v in entries.items() if cell[axis] == j)
            for j in range(SHAPE[axis])
        ]
        require(len(set(moments)) == len(moments), "Slice collision")
        print("Slice squares:", moments)
    pairs = [(entries[0, 0, k], entries[0, 4, k]) for k in range(7)]
    require(len(set(pairs)) == 7, "Column collision")
    print("Column pairs:", pairs)
    active = [j for j, cell in enumerate(CELLS) if entries[cell] == 0]
    require(len(active) == 52 and set(EXTRA) <= set(active), "Active rows")
    return [j for j in active if j not in EXTRA] + list(EXTRA)


def relation_rows(order):
    """Reduce [B E] to [I R], tracking det(B), and return G = [-R; I]."""
    columns = [coordinates(CELLS[j]) for j in order]
    matrix = [list(map(Fraction, row)) for row in zip(*columns)]
    determinant = 1
    for i in range(48):
        p = next(k for k in range(i, 48) if matrix[k][i])
        if i != p:
            matrix[p], matrix[i] = matrix[i], matrix[p]
            determinant *= -1
        pivot = matrix[i][i]
        determinant *= pivot
        matrix[i] = [x / pivot for x in matrix[i]]
        for k in range(48):
            if k != i and matrix[k][i]:
                coeff = matrix[k][i]
                matrix[k] = [x - coeff * y for x, y in zip(matrix[k], matrix[i])]
    require(abs(determinant) == 2, "Incorrect index")
    print("det(B) =", determinant)
    rows = [tuple(-x for x in row[-4:]) for row in matrix]
    rows.extend(tuple(int(i == j) for i in range(4)) for j in range(4))
    require(all(x in (-1, 0, 1) for row in rows for x in row), "Unexpected entry")
    rows = [tuple(map(int, row)) for row in rows]
    for coordinate, relation in product(zip(*columns), zip(*rows)):
        require(sum(x * y for x, y in zip(coordinate, relation)) == 0, "XG != 0")
    groups = defaultdict(list)
    for row, j in zip(rows, order):
        groups[row].append(j)
    for row, ids in groups.items():
        print(row, ":", ids)
    return groups


def det4(rows):
    (a, b, c, d), (e, f, g, h), (i, j, k, l), (m, n, o, p) = rows
    return (
        (a * f - b * e) * (k * p - l * o)
        - (a * g - c * e) * (j * p - l * n)
        + (a * h - d * e) * (j * o - k * n)
        + (b * g - c * f) * (i * p - l * m)
        - (b * h - d * f) * (i * o - k * m)
        + (c * h - d * g) * (i * n - j * m)
    )


def check_volume(groups, omega):
    """Enumerate all nonsingular four-row selections, compressed by row type."""
    histogram = Counter()
    accepted = 0
    for rows in combinations((v for v in groups if any(v)), 4):
        d = det4(rows)
        if d == 0:
            continue
        tests = [d * det4(rows[:j] + (omega,) + rows[j + 1 :]) for j in range(4)]
        require(0 not in tests, "Nongeneric cost vector")
        if min(tests) > 0:
            accepted += 1
            histogram[abs(d)] += prod(len(groups[v]) for v in rows)
    volume = sum(d * multiplicity for d, multiplicity in histogram.items())
    print(
        "Cost",
        omega,
        "types",
        accepted,
        "simplex counts",
        dict(histogram),
        "normalized volume",
        volume,
    )
    require(volume == 2221, "Unexpected volume")
    return accepted, histogram, volume


def main():
    groups = relation_rows(check_vertex())
    accepted, hist, volume = check_volume(groups, (1, 10, 100, 1000))
    require((accepted, hist) == (31, {1: 2221}), "Unexpected triangulation")
    # A second triangulation uses simplices of both normalized volumes 1 and 2.
    check_volume(groups, (-1, -10, -100, -1000))
    orbit = prod(factorial(p) for p in SHAPE)
    print("Orbit size", orbit, "contribution", orbit * volume)


if __name__ == "__main__":
    main()
