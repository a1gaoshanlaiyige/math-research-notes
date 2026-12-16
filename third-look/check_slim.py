"""Independently build the graph of Lemma 2 and project the FULL line equations.
Python 3 standard library. Uppercase letters are variables, lowercase complements.
"""

from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import combinations, product

PAIRS = ((1, 2), (2, 3), (3, 1))


def echelon(rows, order):
    """Exact sparse row reduction in the supplied column order."""
    piv = {}
    priority = {v: i for i, v in enumerate(order)}
    for row in rows:
        r = {k: F(v) for k, v in row.items() if v}
        while r:
            k = min(r, key=priority.get)
            if k not in piv:
                piv[k] = {a: b / r[k] for a, b in r.items()}
                break
            m = r[k]
            for a, b in piv[k].items():
                r[a] = r.get(a, 0) - m * b
                if not r[a]:
                    del r[a]
    for k in reversed(order):
        if k not in piv:
            continue
        for j in tuple(piv[k]):
            if j == k or j not in piv:
                continue
            m = piv[k][j]
            for a, b in piv[j].items():
                piv[k][a] = piv[k].get(a, 0) - m * b
                if not piv[k][a]:
                    del piv[k][a]
    return piv


def check(words, values, verbose=True):
    q = len(words)
    names = sorted(set("".join(words).upper()))
    if not (set(names) == set(values)):
        raise ValueError("Check failed: set(names) == set(values)")

    def val(c):
        return values[c] if c.isupper() else 1 - values[c.upper()]

    palette = {}
    weights = {}

    def vertex(side, colours=(1, 2, 3)):
        v = (side, len(palette))
        palette[v] = set(colours)
        return v

    def edge(u, v, colours, vs):
        if u[0]:
            u, v = v, u
        if not (u[0] == 0 and v[0] == 1 and (u, v) not in weights):
            raise ValueError(
                "Check failed: u[0] == 0 and v[0] == 1 and ((u, v) not in weights)"
            )
        if not (set(colours) == palette[u] & palette[v]):
            raise ValueError("Check failed: set(colours) == palette[u] & palette[v]")
        weights[u, v] = dict(zip(colours, vs))

    def wire(u, v, kind, c):
        t = PAIRS[kind]
        path = [u, vertex(1 - u[0], t)]
        if u[0] != v[0]:
            path.append(vertex(u[0], t))
        path.append(v)
        for a, b in zip(path, path[1:]):
            edge(a, b, t, (val(c), 1 - val(c)))
            c = c.swapcase()

    central = {}
    cycles = defaultdict(list)
    for word in words:
        x, y, z = word
        ports = []
        for side in (0, 1):
            a, b = vertex(side), vertex(1 - side)
            edge(a, b, (1, 2, 3), list(map(val, word)))
            if side == 0:
                for i, c in enumerate(word, 1):
                    central.setdefault(c.upper(), ((i, a, b), c.islower()))
            group = []
            for v, k, c in [(a, 0, x.swapcase()), (a, 1, z), (b, 1, y.swapcase()), (b, 2, x)]:
                s = vertex(0)
                wire(v, s, k, c)
                group.append((s, c if v[0] else c.swapcase(), k))
            ports.append(group)
        for (s, c, k), (t, d, m) in zip(*ports):
            if not (c == d.swapcase() and k == m):
                raise ValueError("Check failed: c == d.swapcase() and k == m")
            if c.islower():
                s, t = t, s
            cycles[c.upper()].append([(s, t, i) for i in range(3) if i != k])
    for c, lst in cycles.items():
        while len(lst) > 1:
            left, right = lst.pop(), lst.pop()
            a, b = next((a, b) for a, b in product(left, right) if a[2] == b[2])
            left.remove(a)
            right.remove(b)
            lst.append(left + right + [(a[0], b[1], a[2]), (b[0], a[1], b[2])])
        for s, t, k in lst[0]:
            wire(s, t, k, c)
    # Reconstruct all cells using ONLY the three margin lists.
    B, C = ([v for v in palette if v[0] == side] for side in (0, 1))
    if not ((len(B), len(C)) == (14 * q, 18 * q)):
        raise ValueError("Check failed: (len(B), len(C)) == (14 * q, 18 * q)")
    ab = {(i, b) for b in B for i in palette[b]}
    ac = {(i, c) for c in C for i in palette[c]}
    bc = set(weights)
    lines = {e: [] for e in ab | ac | bc}
    cells = []
    for i, b, c in product((1, 2, 3), B, C):
        if (i, b) in ab and (i, c) in ac and (b, c) in bc:
            cells.append((i, b, c))
            for e in combinations((i, b, c), 2):
                lines[e].append(cells[-1])
    if not (len(cells) == 78 * q):
        raise ValueError("Check failed: len(cells) == 78 * q")
    if not (all(0 < weights[b, c][i] < 1 for i, b, c in cells)):
        raise ValueError("Check failed: all((0 < weights[b, c][i] < 1 for i, b, c in cells))")
    if not (
        all(
            len(L) in (2, 3) and sum(weights[b, c][i] for i, b, c in L) == 1
            for L in lines.values()
        )
    ):
        raise ValueError(
            "Check failed: all((len(L) in (2, 3) and sum((weights[b, c][i] for i, b, c in L)) == 1 for L in lines.values()))"
        )
    # Keep one cell per variable. Substitute it by X or 1-X.
    keep = {cell: (x, inv) for x, (cell, inv) in central.items()}
    other = [cell for cell in cells if cell not in keep]
    mat = []
    for L in lines.values():
        r = Counter({"#": -1})
        for cell in L:
            if cell in keep:
                x, inv = keep[cell]
                r[x] += 1 - 2 * inv
                r["#"] += int(inv)
            else:
                r[cell] += 1
        mat.append(r)
    target = []
    for w in words:
        r = Counter({"#": -1})
        for c in w:
            r[c.upper()] += 1 - 2 * c.islower()
            r["#"] += int(c.islower())
        target.append(r)
    small = names + ["#"]
    p = echelon(mat, other + small)
    if not (all(k in p for k in other)):
        raise ValueError("Check failed: all((k in p for k in other))")
    if not ({k: p[k] for k in small if k in p} == echelon(target, small)):
        raise ValueError(
            "Check failed: {k: p[k] for k in small if k in p} == echelon(target, small)"
        )
    if verbose:
        print(
            words,
            "format",
            3,
            len(B),
            len(C),
            "line lengths",
            dict(Counter(map(len, lines.values()))),
            "cells",
            len(cells),
            "rank",
            len(p),
            "dimension",
            len(cells) - len(p),
            "values",
            list(
                map(
                    str,
                    sorted(set(v for edgevals in weights.values() for v in edgevals.values())),
                )
            ),
        )
    lengths = Counter(map(len, lines.values()))
    return 3, len(B), len(C), len(cells), len(p), lengths[2], lengths[3]


if __name__ == "__main__":
    check(["XXX"], {"X": F(1, 3)})
    check(["XXY"], {"X": F(1, 3), "Y": F(1, 3)})
    check(["XYZ"], dict.fromkeys("XYZ", F(1, 3)))
    check(["XXy", "YYz", "XYZ"], {"X": F(1, 7), "Y": F(2, 7), "Z": F(4, 7)})
    check(["XXy", "ZZy"], {"X": F(1, 5), "Y": F(2, 5), "Z": F(1, 5)})
