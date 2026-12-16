"""Cross-check the typeset certificates directly in the three standalone TeX files.

Python 3.10+, standard library. This checks displayed data and their arithmetic,
not the prose proofs. No TeX engine or execution of manuscript text is involved.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path
import re

import check_slim
import check_star
import verify_bck as bck
import verify_facet as facet
from verify_facet import require

HERE = Path(__file__).resolve().parent


def read(name):
    return (HERE / (name + ".tex")).read_text(encoding="utf-8")


def one(pattern, text):
    matches = re.findall(pattern, text, re.S)
    require(len(matches) == 1, "Expected a single match for " + pattern)
    return matches[0]


def numbers(text):
    return tuple(map(int, re.findall(r"-?[0-9]+", text)))


def cycles(text):
    table = re.findall(r"^([0-5]) & \\word\{(\d+)\} & \\word\{(\d+)\}", text, re.M)
    require(table == [(str(j), *row) for j, row in enumerate(zip(bck.P, bck.Q))], "BCK table")
    masks = numbers(one(r"r_5\)=\(([0-7,]+)\)", text))
    require(masks == bck.R, "BCK masks")
    words = re.findall(r"^\\word\{(\d{6})\}&\\word\{(\d{6})\}", text, re.M)
    require(len(words) == 10 and dict(words) == bck.WORDS, "BCK completions")
    indices = re.findall(r"([0-5]) && \\word\{(\d{8})\}", text)
    require(len(indices) == 6 and {int(t) for t, _ in indices} == set(range(6)), "BCK indices")
    for t, row in indices:
        for b, digit in enumerate(row):
            actual = "".join(bck.Q[int(t)][b | mask] for mask in masks)
            require(words[int(digit)][0] == actual, "BCK lookup digit")
    for key, matrix in (("p", bck.P), ("q", bck.Q)):
        example = one(key + r"=\\word\{(\d{6})\}", text)
        require(example == "".join(s[0] for s in matrix), "BCK state zero")
    bck.check_tables()
    print("BCK. The two colour tables, state zero, six masks and 48 row indices agree.")


def ports(text):
    entries = re.findall(r"^(First|Second)\s+& (.+?)\\\\$", text, re.M)
    actual = [tuple(x.replace("$", "") for x in row.split(" & ")) for _, row in entries]
    require([label for label, _ in entries] == ["First", "Second"], "Endpoint order")
    require(actual == [("12", "1-x", "23", "z"), ("23", "1-y", "31", "x")], "Port data")
    for x, y in product(range(1, 7), repeat=2):
        z = 7 - x - y
        if z <= 0:
            continue
        values = {"1-x": 7 - x, "z": z, "1-y": 7 - y, "x": x}
        for row in actual:
            sums = [x, y, z]
            for pair, expr in (row[:2], row[2:]):
                i, j = map(int, pair)
                sums[i - 1] += values[expr]
                sums[j - 1] += 7 - values[expr]
            require(sums == [7, 7, 7], "Port equations")
    require(
        "X+X+(1-Y)=1," in text and "Y+Y+(1-Z)=1," in text and "X+Y+Z=1" in text,
        "Sevenths example",
    )
    result = check_slim.check(
        ["XXy", "YYz", "XYZ"],
        {v: Fraction(2**i, 7) for i, v in enumerate("XYZ")},
        verbose=False,
    )
    require(result == (3, 42, 54, 234, 234, 324, 18), "Sevenths example dimensions")
    require(
        r"3\times42\times54" in text and "$234$" in text and "=324$" in text,
        "Printed dimensions",
    )
    print("Slim. Port parameters, 234 cells, rank and line counts agree.")


def marking(text, order):
    marked = set(order[:48])
    lines = [set(line) for _, line in check_star.LINES]
    waves = []
    while True:
        added = {i for line in lines if len(line - marked) == 1 for i in line - marked}
        if not added:
            break
        marked.update(added)
        waves.append(len(added))
    require(tuple(waves) == numbers(one(r"six rounds add \$([\d,]+)\$", text)), "Marking")
    chain = numbers(one(r"listed in the order\s*\\\[\s*([0-9,]+)\s*\.", text))
    require(len(chain) == 16 and set(chain) == set(range(105)) - marked, "Unmarked cells")
    pairs = {frozenset(line - marked) for line in lines if len(line - marked) == 2}
    require(all(frozenset(p) in pairs for p in zip(chain, chain[1:])), "Alternation")
    a, b = chain[3], chain[13]
    require((a, b) == (14, 84) and 49 in marked and {a, b, 49} in lines, "Odd circuit")
    require(check_star.INITIAL[4] % 2 == 1, "Odd normal")
    print("Facet. Marking waves", waves, "and the length-16 chain agree.")


def gale(text):
    n = one(r"N=\\left\(\s*\\begin\{array\}\{[r|]+\}\s*(.*?)\\end\{array\}", text)
    rows = [numbers(row) for row in n.splitlines()]
    expected = [
        numbers("&".join("".join(block[j] for block in facet.BLOCKS))) for j in range(5)
    ]
    require(rows == expected, "Central table")
    order = facet.check_vertex()
    marking(text, order)
    block = one(r"\\label\{tab:g\}.*?\\midrule(.*?)\\bottomrule", text)
    groups = {}
    for line in block.splitlines():
        if "&" not in line:
            continue
        fields = line.strip().removesuffix(r"\\").split("&")
        require(len(fields) in (5, 10), "Gale columns")
        for i in range(0, len(fields), 5):
            row = tuple(map(int, fields[i : i + 4]))
            raw = fields[i + 4].split("{")[-1].strip("} ")
            require(row not in groups, "Duplicate Gale row")
            groups[row] = list(map(int, raw.split(",")))
    require(
        len(groups) == 17
        and sorted(j for ids in groups.values() for j in ids) == sorted(order),
        "Gale cell partition",
    )
    for col in range(4):
        for k in range(48):
            require(
                sum(
                    row[col] * check_star.ROOTS[j][k]
                    for row, ids in groups.items()
                    for j in ids
                )
                == 0,
                "Gale kernel",
            )
    require(
        [next(row for row, ids in groups.items() if j in ids) for j in facet.EXTRA]
        == [tuple(int(i == j) for j in range(4)) for i in range(4)],
        "Gale normalization",
    )
    require(facet.check_volume(groups, (1, 10, 100, 1000))[2] == 2221, "Facet volume")
    totals = []
    for alpha, delta in ((1, 0), (1, 1), (0, 0)):
        a = (1, alpha, 0, -delta)
        subtotal = 0
        for beta, eps in product(range(2), repeat=2):
            b, d = (0, -beta, 1, 0), (0, -eps, 0, 1)
            weight = (
                1
                + 4 * (1 - beta)
                + 3 * (1 - eps)
                + 2 * (alpha - eps * delta) * (1 - beta)
                + alpha * (1 - eps)
            )
            subtotal += len(groups[a]) * len(groups[b]) * len(groups[d]) * weight
        totals.append(subtotal)
    require(
        tuple(totals + [sum(totals)]) == numbers(one(r"v_F=([\d+=]+)\.", text)),
        "Volume subtotals",
    )
    print("Facet. The 105 entries, 52 Gale rows and volume subtotals agree.")


if __name__ == "__main__":
    cycles(read("bck"))
    ports(read("slim"))
    gale(read("facet105"))
