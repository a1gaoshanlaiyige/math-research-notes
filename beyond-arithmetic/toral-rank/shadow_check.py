"""Exact PD10 bounds for 2m+s=2 in ranks 26 to 29."""
import argparse
from math import comb

from flag_check import add, check, contraction_sum, deficient, model, solve

# Entries are (r, b5/2, slope, defect, cutoff, t values needing split bounds).
CASES = (
    (26, 0, 7, 83, 20, ()),
    (26, 1, 7, 81, 20, ()),
    (27, 0, 8, 105, 21, ()),
    (27, 1, 8, 103, 21, (22,)),
    (28, 0, 8, 111, 22, ()),
    (28, 1, 8, 105, 22, (22, 23)),
    (29, 0, 8, 106, 23, (22, 23)),
    (29, 1, 9, 125, 23, (21, 22, 23, 24, 25)),
)


def top_image(names, r):
    """Fifty times a lower bound from pairing into the top degree."""
    out = {}
    for p in (2, 3):
        for q in range(4-p, r+1):
            weight = 50*(q*q-int(p == 2))//(q*(r-q+1))
            cell = {names.index(p): comb(r, q)}
            if p == 2:
                cell[0] = r*comb(r, q)-comb(r, q+1)
            for d in range(2, min(q+1, 8-p)+1):
                cell[names.index(min((p, q, d), (10-p-d, r+d-1-q, d)))] = -1
            out = add(out, cell, 1, weight)
    return out


def certify(r, k, alpha, beta, cutoff, splits, t):
    names, ge, obj = model(r, through_d3=True)
    n0, m0, s0 = (names.index(i) for i in (2, 3, 5))
    if t > 0:
        # Removing degree 10 makes the defect bound for the full ideal beta-1.
        deficient(names, ge, r, t, alpha, beta-1, t in splits)
    else:
        A = add(obj, {0: 2**r}, 2*r+2, 4-(2*r+2))
        A = add(A, top_image(names, r), 50, -4)
        F = contraction_sum(names, r)
        if t == 0:
            ge.append(add(A, F, cutoff, -200*(alpha*cutoff-beta)))
        else:
            delta = cutoff-1
            G = add(A, F, delta, -200*alpha*delta)
            ge.append(add(G, {0: r, n0: 1, m0: 1}, 1, 200*beta*2**delta))
    for row in ge+[obj]:
        row[0] = row.get(0, 0) + (1-k)*row.pop(m0, 0) + 2*k*row.pop(s0, 0)
    x = solve(names, [{i: w for i, w in row.items() if w} for row in ge], obj)
    check(x > 2**r, (r, k, t, x))
    return x


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int, help="optional subset of 26..29")
    args = parser.parse_args()
    if set(args.ranks)-{row[0] for row in CASES}:
        parser.error("ranks must be in 26..29")
    for row in CASES:
        r, k, alpha, beta, _, _ = row
        if args.ranks and r not in args.ranks:
            continue
        start = beta//(alpha-1)+1
        ts = [-1, 0, *range(start, r+1)]
        values = [certify(*row, t) for t in ts]
        x = min(values)
        print("r,k =", r, k, "count", len(ts), "least", x, "branch", ts[values.index(x)],
              "scale 10000", 10000*x//2**r, flush=True)


if __name__ == "__main__":
    main()
