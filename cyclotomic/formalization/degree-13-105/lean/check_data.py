#!/usr/bin/env python3
"""Independent integer arithmetic on the literal vectors in Tensor105.lean.
No algebra or theorem-prover package is used. This is NOT the Lean proof.
"""
from ast import literal_eval
from itertools import product
from pathlib import Path


def read_vector(text, name):
    tail = text.split("def " + name + " :", 1)[1].split(":=", 1)[1].lstrip()
    if not tail.startswith("#v["):
        raise ValueError("not a vector: " + name)
    depth = 0
    for i, ch in enumerate(tail):
        if ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
            if not depth:
                return literal_eval(tail[:i + 1].replace("#v", ""))
    raise ValueError("unterminated vector: " + name)


def axis(q, j, t):
    return -1 if j == q - 1 else int(j == t)


def dot(row, x):
    if len(row) != len(x):
        raise ValueError("dimension")
    return sum(a * b for a, b in zip(row, x))


def check():
    if not __debug__:
        raise SystemExit("do not use python -O")
    source = Path(__file__).with_name("Tensor105.lean").read_text(encoding="utf-8")
    chosen, h, E, U, cB, cC, T = [
        read_vector(source, key)
        for key in ("faceIndices", "hData", "eData", "uData",
                    "colourB", "colourC", "scoreTable")]
    assert cB == [0, 1, 1, 2, 2, 3, 3] and cC == [0, 1, 1, 2, 3]
    triples = list(product(range(3), range(7), range(5)))
    base = list(product(range(2), range(6), range(4)))
    assert len(triples) == 105 and len(base) == 48
    columns = [
        [axis(3, a, i) * axis(7, b, j) * axis(5, c, k) for i, j, k in base]
        for a, b, c in triples]
    assert chosen == [i for i, (a, b, c) in enumerate(triples)
                      if a + 1 == (cB[b] ^ cC[c])]
    assert len(chosen) == len(U) == 26
    assert E == [T[i][cB[j]][cC[k]] for i, j, k in base]
    scores = [dot(E, v) for v in columns]
    assert scores == [T[i][cB[j]][cC[k]] for i, j, k in triples]
    assert chosen == [i for i, value in enumerate(scores) if value == 128]
    off = [a for i, a in enumerate(scores) if i not in chosen]
    assert (min(off), max(off)) == (-116, 62)
    row_indices = [r for r in range(48) if any(u[r] for u in U)]
    assert row_indices == [1, 2, 4, 7, 8, 12, 16, 17, 18, 19, 20, 23, 24,
                           25, 26, 27, 28, 31, 32, 35, 36, 37, 38, 40, 45, 46]
    S = [[columns[j][r] for j in chosen] for r in row_indices]
    W = [[u[r] for r in row_indices] for u in U]
    assert all(sum(W[i][r] * S[r][j] for r in range(26)) == 2 * int(i == j)
               for i in range(26) for j in range(26))
    assert sum(x != 0 for row in U for x in row) == 165
    assert max(abs(x) for row in U for x in row) == 2
    assert all((x - y) % 2 == 0 for u in U for x, y in zip(u, U[0]))
    assert [sum(columns[j][r] for j in chosen) for r in range(48)] == [2*x for x in h]
    assert dot(E, h) == 13 * 128 and all(dot(u, h) == 1 for u in U)
    for j, v in enumerate(columns):
        assert all(40 * scores[j] - dot(u, v) <= 40 * 128 for u in U)
        assert 40 * scores[j] - sum(dot(u, v) for u in U) <= 40 * 128 - 1
    print("105 columns, 48 rows, 26 marked, 79 off-face scores in [-116,62].")
    print("165 nonzeros; 676 entries of W S = 2 I, common parity, 2h and all cuts: OK")


if __name__ == "__main__":
    check()
