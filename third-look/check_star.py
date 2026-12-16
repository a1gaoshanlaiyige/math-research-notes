"""All neighbours of the half-integral polar vertex, in exact integer arithmetic.

Run python3 check_star.py next to verify_facet.py. No network or extra packages.
Input is the table in verify_facet.py. All numerical decisions are exact. Python 3.10+.
Only one neighbourhood is enumerated. Global counts are lower bounds.

Conventions: #j = 35*i + 7*j' + k.  The input table N is twice the slack.
M has 48 rows, one column per root.  Facet volumes use the affine lattice.
"""

import csv
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, gcd, prod

from verify_facet import BLOCKS, CELLS, EXTRA, SHAPE, coordinates, require

ROOTS = tuple(map(coordinates, CELLS))
RANK = len(ROOTS[0])
INITIAL = tuple(int(BLOCKS[i][j][k]) for i, j, k in CELLS)
GROUP = prod(map(factorial, SHAPE))


def lines():
    result = []
    for a, m in enumerate(SHAPE):
        groups = defaultdict(list)
        for i, u in enumerate(CELLS):
            groups[u[:a] + u[a + 1 :]].append(i)
        result.extend((m, line) for line in groups.values())
    return result


LINES = lines()


def check_table(h, w):
    require(h > 0 and len(w) == 105 and min(w) == 0 and gcd(h, *w) == 1, "Invalid denominator")
    require(all(sum(w[i] for i in line) == m * h for m, line in LINES), "Wrong margin")


def reduce_columns(ids):
    """Write M[:,ids] as [B E] with B nonsingular. Return a reordered list,
    D=|det B| and the rows of the integer matrix D B^{-1} E.

    Fraction-free Gauss-Jordan elimination. At step k, past pivot columns
    would form D_prev times unit vectors and need no further updates.
    Pivot by swapping columns so the location of every root is known.
    """
    order = list(ids)
    a = [list(v) for v in zip(*(ROOTS[i] for i in order))]
    previous = 1
    n = len(order)
    for k in range(RANK):
        z = a[k]
        l = next((j for j in range(k, n) if z[j]), None)
        require(l is not None, "Active roots do not span")
        if l != k:
            for row in a:
                row[k], row[l] = row[l], row[k]
            order[k], order[l] = order[l], order[k]
        p = z[k]
        for i, row in enumerate(a):
            if i == k:
                continue
            v = row[k]
            if v == 0 and p == previous:
                continue
            for j in range(k + 1, n):
                t = p * row[j] - v * z[j]
                if previous != 1:
                    t, r = divmod(t, previous)
                    require(not r, "Non-integral Bareiss quotient")
                row[j] = t
        previous = p
    scale = 1 if previous > 0 else -1
    return order, abs(previous), [tuple(scale * x for x in v[RANK:]) for v in a]


def relations(d, r):
    e = len(r[0])
    return [tuple(-x for x in v) for v in r] + [
        tuple(d * int(i == j) for j in range(e)) for i in range(e)
    ]


@lru_cache(maxsize=32768)
def det(a):
    """Small square determinants, including the empty determinant."""
    n = len(a)
    if n == 0:
        return 1
    if n == 1:
        return a[0][0]
    if n == 2:
        return a[0][0] * a[1][1] - a[1][0] * a[0][1]
    return sum(
        (-v if j % 2 else v) * det(tuple(row[:j] + row[j + 1 :] for row in a[1:]))
        for j, v in enumerate(a[0])
        if v
    )


def primitive_positive_relation(rows):
    # n chosen rows of G. Test rank n-1 by a nonzero maximal minor.
    n = len(rows)
    for cols in combinations(range(4), n - 1):
        part = tuple(tuple(r[j] for j in cols) for r in rows)
        kernel = tuple((-1) ** i * det(part[:i] + part[i + 1 :]) for i in range(n))
        if not any(kernel):
            continue
        if not (min(kernel) > 0 or max(kernel) < 0):
            return None
        if any(sum(a * b for a, b in zip(col, kernel)) for col in zip(*rows)):
            return None
        q = gcd(*kernel)
        return tuple(abs(t) // q for t in kernel)
    return None


def generate_rays(groups, selections):
    # Equal nonzero row types cannot both occur on a minimal positive support.
    for n in range(1, 6):
        for rows in combinations(groups, n):
            coeff = primitive_positive_relation(rows)
            if coeff is not None:
                selections[n] += 1
                for ids in product(*(groups[r] for r in rows)):
                    yield dict(zip(ids, coeff))


def neighbours(selections=None):
    if selections is None:
        selections = Counter()
    active = [i for i, x in enumerate(INITIAL) if not x]
    basic = [i for i in active if i not in EXTRA]
    inactive = [i for i, x in enumerate(INITIAL) if x]
    order, d, r = reduce_columns(basic + list(EXTRA) + inactive)
    require(
        len(basic) == 48 and d == 2 and tuple(order[48:52]) == EXTRA, "Wrong initial basis"
    )
    groups = defaultdict(list)
    for i, g in zip(order[:52], relations(d, [row[:4] for row in r])):
        require(all(x % 2 == 0 for x in g), "Unexpected Gale row")
        groups[tuple(x // 2 for x in g)].append(i)
    require(len(groups) == 17, "Gale row types")
    for s in generate_rays(groups, selections):
        # Extend the change s on the active slacks linearly to all roots.
        # dr is twice that change, so all entries are integers.
        pairs = [(i, s[j]) for i, j in enumerate(order[:48]) if j in s]
        dr = [d * s.get(j, 0) for j in range(105)]
        for t, j in enumerate(order[48:]):
            dr[j] = sum(v * r[i][t] for i, v in pairs)
        require(all(dr[j] == d * s.get(j, 0) for j in active), "Bad tangent")
        require(
            all(sum(dr[j] for j in line) == 0 for _, line in LINES), "Not a line direction"
        )
        # First blocking cell attains min N_j / (-dr_j), among dr_j < 0.
        num, den = 1, 0
        for x, y in zip(INITIAL, dr):
            if y < 0 and x * den < num * (-y):
                num, den = x, -y
        require(num > 0 and den > 0, "Missing second endpoint")
        numerators = tuple(den * x + num * y for x, y in zip(INITIAL, dr))
        c = gcd(2 * den, *numerators)
        h, w = 2 * den // c, tuple(a // c for a in numerators)
        check_table(h, w)
        yield h, w, len(s)


def layer_orders(keys):
    by_key = defaultdict(list)
    for i, key in enumerate(keys):
        by_key[key].append(i)
    for blocks in product(*(permutations(by_key[k]) for k in sorted(by_key))):
        yield sum(blocks, ())


def orbit(w):
    """Canonical form and size under S3 x S5 x S7.

    Sort the first two axes independently by their slice multisets. Enumerate
    all remaining ties. Once these axes are fixed, sort the seven vectors.
    Count the permutations taking w to the common minimum.
    """
    orders = []
    for axis, m in enumerate((3, 5)):
        slices = [[] for _ in range(m)]
        for u, x in zip(CELLS, w):
            slices[u[axis]].append(x)
        orders.append(list(layer_orders([tuple(sorted(v)) for v in slices])))
    best = None
    count = 0
    for a, b in product(*orders):
        base = [35 * i + 7 * j for i in a for j in b]
        key = tuple(sorted(tuple(w[t + k] for t in base) for k in range(7)))
        if best is None or key < best:
            best = key
            count = 0
        if key == best:
            count += prod(factorial(m) for m in Counter(key).values())
    require(count > 0 and GROUP % count == 0, "Invalid stabilizer")
    return best, GROUP // count


def in_cone(a, sign):
    """Strict positivity of the row coefficients for (1,T,...,T^{e-1})
    with T arbitrarily large. Use the leading nonzero cofactor in Cramer.
    """
    n = len(a)
    for i in range(n):
        rows = a[:i] + a[i + 1 :]
        for j in reversed(range(n)):
            c = det(tuple(r[:j] + r[j + 1 :] for r in rows))
            if c:
                if ((-1) ** (i + j)) * sign * c < 0:
                    return False
                break
        else:
            raise ValueError("Singular row set passed the rank test")
    return True


def facet_volume(h, w, negative=False):
    """Normalized 47-volume. A full-rank minor guarantees a vertex."""
    order, d, r = reduce_columns(i for i, x in enumerate(w) if not x)
    e = len(order) - RANK
    require(d % h == 0, "Denominator must divide the index")
    if not e:
        return d // h
    factor = h * d ** (e - 1)
    rows = Counter(v for v in relations(d, r) if any(v))
    total = 0
    for a in combinations(rows, e):
        signed = det(a)
        if not signed or not in_cone(a, -signed if negative else signed):
            continue
        q, rem = divmod(abs(signed), factor)
        require(q > 0 and not rem, "Nonintegral normalized volume")
        total += q * prod(rows[r] for r in a)
    require(total > 0, "Empty lower hull")
    return total


def double_volume(h, w):
    pos = facet_volume(h, w)
    require(pos == facet_volume(h, w, True), "The two lifts disagree")
    return pos


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv", metavar="PATH", help="write all 1,825 tables to a new CSV file"
    )
    args = parser.parse_args()
    check_table(2, INITIAL)
    key0, size0 = orbit(INITIAL)
    centre = double_volume(2, INITIAL)
    require(size0 == GROUP and centre == 2221, "Base vertex")
    support = Counter()
    raw = Counter()
    exact = set()
    orbits = {}
    tables = []
    selections = Counter()
    multiplicities = Counter()
    for h, w, n in neighbours(selections):
        require((h, w) not in exact, "Repeated adjacent endpoint")
        exact.add((h, w))
        support[n] += 1
        raw[h] += 1
        key, size = orbit(w)
        require((h, key) != (2, key0), "Neighbour is in central orbit")
        tables.append((h, w, n, key))
        orbits[(h, key)] = (w, size)
        multiplicities[h, key] += 1
    require(selections == {1: 1, 2: 6, 3: 10, 4: 14, 5: 9}, "Row selections")
    require(
        Counter(n for (h, _), n in multiplicities.items() if h == 2) == {1: 913, 2: 2},
        "Height-two orbit multiplicities",
    )
    print("Selections by size", sorted(selections.items()))
    require(
        support == {1: 10, 2: 44, 3: 232, 4: 664, 5: 874},
        "Unexpected distribution of supports",
    )
    require(raw == {1: 756, 2: 917, 3: 136, 4: 15}, "Unexpected distribution of denominators")
    print("Support counts", sorted(support.items()))
    print("Neighbours", len(exact), "orbits", len(orbits))
    print("height  neighbours  orbits  vertices  sum_of_representative_volumes  contribution")
    defect = (2 - 1) * size0 * centre
    nonintegral = size0
    volumes = {}
    breakdown = Counter()
    labels = {}
    expected = {
        1: (739, 2670796800, 0),
        2: (915, 3320352000, 106422),
        3: (136, 493516800, 943),
        4: (15, 54432000, 45),
    }
    for h in sorted(raw):
        count = total = vol = 0
        for j, k in sorted(orbits):
            if j != h:
                continue
            count += 1
            labels[h, k] = len(labels) + 1
            w, size = orbits[h, k]
            total += size
            if h > 1:
                require(size == GROUP, "Unexpected stabilizer")
                nonintegral += size
                volumes[h, k] = double_volume(h, w)
                vol += volumes[h, k]
                breakdown[h, w.count(0) - RANK] += volumes[h, k]
            else:
                require(size in (GROUP, GROUP // 2), "Unexpected integral orbit")
        require((count, total, vol) == expected[h], "Unexpected aggregate")
        contribution = GROUP * (h - 1) * vol
        print(h, raw[h], count, total, vol if h > 1 else "-", contribution, flush=True)
        defect += contribution
    require((nonintegral, defect) == (3871929600, 401577523200), "Unexpected bound")
    for h, values in (
        (2, (235, 2395, 13577, 41986, 37760, 10469)),
        (3, (71, 391, 481, 0, 0, 0)),
        (4, (10, 35, 0, 0, 0, 0)),
    ):
        row = tuple(breakdown[h, e] for e in range(6))
        require(row == values and sum(row) == expected[h][2], "Volumes by excess")
        print("Height", h, "sums for excess 0 through 5", row)
    print("Including the centre, nonintegral vertices", nonintegral)
    print("Including the centre, lower bound for 2h′(1) − 48h(1)", defect)
    if args.csv:
        with open(args.csv, "x", encoding="utf-8", newline="") as file:
            out = csv.writer(file, lineterminator="\n")
            out.writerow(
                [
                    "orbit",
                    "support",
                    "denominator",
                    "stabilizer",
                    "active",
                    "normalized_volume",
                ]
                + [f"n{i}" for i in range(105)]
            )
            out.writerow([0, 0, 2, 1, 52, centre, *INITIAL])
            for h, w, n, k in sorted(tables):
                out.writerow(
                    [
                        labels[h, k],
                        n,
                        h,
                        GROUP // orbits[h, k][1],
                        w.count(0),
                        volumes.get((h, k), ""),
                        *w,
                    ]
                )


if __name__ == "__main__":
    main()
