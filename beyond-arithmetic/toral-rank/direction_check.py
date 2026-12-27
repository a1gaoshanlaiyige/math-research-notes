"""Exact rank of an exterior contraction with polynomial coefficients."""
from fractions import Fraction
from itertools import combinations
from math import comb

from relaxation_check import check


def multiply(r, s, q):
    # x^a times the i-th direction gives x^(a+i).
    for a in range(s):
        for indices in combinations(range(r), q):
            yield {(a+i, indices[:b]+indices[b+1:]): Fraction((-1)**b)
                   for b, i in enumerate(indices)}


def rational_rank(columns):
    pivots = {}
    for col in columns:
        while col:
            pivot = min(col)
            c = col[pivot]
            if pivot not in pivots:
                pivots[pivot] = {j: v/c for j, v in col.items()}
                break
            for j, v in pivots[pivot].items():
                col[j] = col.get(j, 0)-c*v
                if not col[j]:
                    del col[j]
    return len(pivots)


def verify():
    r, s, q = 10, 3, 5
    P = range(0, r, s)
    check(len({a+i for i in P for a in range(s)}) == len(P)*s, "product independence")
    gain = s*(comb(r, q)-comb(r-len(P), q))
    ceiling = comb(r, q)+(s-1)*comb(r-1, q-1)
    observed = rational_rank(multiply(r, s, q))
    check((gain, ceiling) == (738, 504) and ceiling < gain <= observed, "bounds")
    print("Polynomial example", "pivot ceiling", ceiling, "direction bound", gain,
          "rational rank", observed)


if __name__ == "__main__":
    verify()
