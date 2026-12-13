#!/usr/bin/env python3
"""Independent cross-check: no Lean, PARI, package or floating-point numbers."""
from itertools import product
from pathlib import Path
from check_data import axis, read_vector


def divide(f, g):
    """Quotient of monic integer polynomials; assert zero remainder."""
    result = [0] * (len(f) - len(g) + 1)
    f = f[:]
    for i in reversed(range(len(result))):
        c = result[i] = f[i + len(g) - 1]
        for j, b in enumerate(g):
            f[i + j] -= c * b
    assert not any(f)
    return result


def check():
    if not __debug__:
        raise SystemExit("do not use python -O")
    path = Path(__file__).resolve().parent
    t = (path / "Tensor105.lean").read_text(encoding="utf-8")
    s = (path / "Cyclo105.lean").read_text(encoding="utf-8")
    selected, h = (read_vector(t, key) for key in ("faceIndices", "hData"))
    table = read_vector(s, "powers")
    phi = {}
    for d in range(1, 106):
        if 105 % d == 0:
            f = [-1] + [0] * (d - 1) + [1]
            for e, g in phi.items():
                if d % e == 0:
                    f = divide(f, g)
            phi[d] = f
    assert len(phi[105]) == 49 and phi[105][-1] == 1
    # a[i] is X^i in the power basis of Z[X]/Phi_105.
    a = [[1] + [0]*47]
    for i in range(105):
        r = a[-1]
        a.append([x - r[-1]*y for x, y in zip([0] + r[:-1], phi[105])])
    assert a[105] == a[0]
    vertices = list(product(range(3), range(7), range(5)))
    basis = list(product(range(2), range(6), range(4)))
    exponent = lambda t: (35*t[0] + 15*t[1] + 21*t[2]) % 105
    labels = list(map(exponent, vertices))
    assert sorted(labels) == list(range(105))
    C = [[axis(3, i, u)*axis(7, j, v)*axis(5, k, w) for u, v, w in basis]
         for i, j, k in vertices]
    M = [a[exponent(t)] for t in basis]     # columns of the change of basis
    B = [C[labels.index(i)] for i in range(48)]
    unit = [[int(i == j) for j in range(48)] for i in range(48)]

    def apply(columns, v):
        return [sum(x*y for x, y in zip(v, row)) for row in zip(*columns)]

    assert [apply(M, c) for c in B] == [apply(B, m) for m in M] == unit
    assert [apply(M, c) for c in C] == [a[i] for i in labels]
    assert [labels[j] for j in selected] == table and len(set(table)) == 26
    assert [2*x for x in apply(M, h)] == [sum(a[j][i] for j in table) for i in range(48)]
    print("Phi_105: degree 48; two inverse 48x48 integer matrices, all 105 roots, 26 terms: OK")
    print("Twice the witness, powers of zeta:", *table)


if __name__ == "__main__":
    check()
