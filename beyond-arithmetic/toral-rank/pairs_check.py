"""Ten-dimensional base with exactly two odd classes; rational lower bounds.

Run with no arguments for all ranks or give individual ranks. The LP oracle in
dual_check provides candidate multipliers, never a numerical acceptance test.
"""
import argparse
from math import comb

from density_check import extra_knots, strengthen
from dual_check import certify
from flag_check import add, check, contraction_sum, deficient, model
from shadow_check import top_image


def support(names, r, t, cutoff):
    """Upper bound for S supported on a t-plane, split by exterior degree."""
    idx = {name: i for i, name in enumerate(names)}
    row = {}
    for p, low in ((2, 2), (3, 1)):
        for q in range(low, r+1):
            c = comb(t if q <= cutoff else r, q)
            cell = {idx[p]: c}
            if p == 2:
                cell[0] = r*c-comb(t if q <= cutoff else r, q+1)
            if q > cutoff:
                for i in range(2, min(q+1, 8-p)+1):
                    key = min((p, q, i), (10-p-i, r+i-1-q, i))
                    cell[idx[key]] = -1
            row = add(row, cell)
    return row


def small(names, ge, r, t, alpha, beta):
    """Use the p=6 annihilator in addition to the p=2,4 inequalities."""
    deficient(names, ge, r, t, alpha, beta-1, split=True)
    n0, ell, a = (names.index(key) for key in (2, 4, "VU"))
    for q in range(1, r+1):
        index = names.index((2, r+1-q, 2))  # d_2 from (6,q) by duality
        M = N = 0
        for j in range(min(q, r-t)+1):
            M += comb(t, q-j)*comb(r-t, j)
            if j:
                N += comb(t, q-j)*comb(r-t, j-1)
            if M and j < r-t:
                ge.append({0: (r-t)*N, n0: N, ell: comb(r, q)-M, a: M, index: -1})


def base_model(r):
    names, ge, obj = model(r, through_d3=True)
    strengthen(names, ge, r)
    if r >= 49:
        extra_knots(names, ge, r)
    m, s = (names.index(p) for p in (3, 5))
    ge.extend([{0: 2, m: -2, s: -1}, {0: -2, m: 2, s: 1}])
    # The third and fifth columns cannot both be nonzero in the base.
    ge.extend([{names.index((3, q, 2)): -1} for q in range(1, r+1)])
    return names, ge, obj


def check_rank(r):
    names, ge, obj = base_model(r)
    n0, m = names.index(2), names.index(3)
    Q = 2**r
    alpha, beta = 12, 9*r-83
    F = contraction_sum(names, r)
    A = add(obj, {0: Q}, 2*r+2, 4-(2*r+2))
    A = add(A, top_image(names, r), 50, -4)
    A = add(A, F, 1, -200*alpha)
    expansion, defect = [], []

    def test(t, H):
        row = add(A, H, t, 200*beta)
        value = certify(names, ge+[row], obj, r)
        check(value > Q, ("expansion", r, t, value))
        expansion.append((value, t))

    test(r-3, F)
    test(r-9, {0: r*2**(r-9), n0: 2**(r-9), m: 2**(r-9)})
    for t in range(r-8, r-3):
        cutoff = r//4 + (min(4, 2*(r-4-t)) if r >= 44 else 0)
        test(t, support(names, r, t, cutoff))

    for t in range(beta//(alpha-1)+1, r+1):
        local_names, local_ge = names[:], ge[:]
        small(local_names, local_ge, r, t, alpha, beta)
        value = certify(local_names, local_ge, obj, r)
        check(value > Q, ("small ideal", r, t, value))
        defect.append((value, t))

    def scale(values):
        x, t = min(values)
        return 10000*x//Q, t

    count = len(expansion) + len(defect)
    print("rank", r, "count", count, "expansion", scale(expansion),
          "small ideal", scale(defect), flush=True)
    return count


def check_products(r):
    """Maximal-rank multipliers in R^2, R^4, R^6. See PAIRS section 4."""
    names, ge, obj = base_model(r)
    n0, m = names.index(2), names.index(3)
    Q = 2**r
    F = contraction_sum(names, r)
    A = add(obj, {0: Q}, 2*r+2, 4-(2*r+2))
    A = add(A, top_image(names, r), 50, -4)
    A = add(A, F, 1, -200)
    values = []

    def test(label, ranks, excluded=None):
        row = A
        for d in ranks:
            if d == 8:
                cap = support(names, r, r-d, 20)
            else:
                cap = {0: r*2**(r-d), n0: 2**(r-d), m: 2**(r-d)}
            row = add(row, add(F, cap, 1, -1), 1, -200)
        ext, more = names[:], ge+[row]
        if excluded:
            p, d, bound = excluded
            t = r+1-d
            pos = len(more)
            small(ext, more, r, t, 2, 0)
            # Replace the sum constraint with a cap on a single image.
            a, b, c = (ext.index(k) for k in ("VU", "H4U", "H6U"))
            check(more[pos] == {0: t-1, a: -1, b: -1, c: -1}, "sum constraint")
            more[pos] = {0: bound, {2: a, 4: b, 6: c}[p]: -1}
        value = certify(ext, more, obj, r)
        check(value > Q, ("multipliers", r, label, value))
        values.append((value, label))

    proven = {}
    for p, j, d in [(2, 1, 24), (2, 2, 9), (4, 1, 12), (6, 1, 10),
                    (2, 2, 14), (4, 1, 16), (6, 1, 11)]:
        test(f"p{p} i{j} d{d}", proven.values(), (p, d, (j-1)*r+d-1))
        proven[p, j] = d
    if r <= 51:
        test("final", proven.values())
    else:
        test("large first", [24, 14, 16, 13])
        test("small second", proven.values(), (6, 8, 12+7))
        test("large second", [*proven.values(), 8])
    value, label = min(values)
    print("rank", r, "count", len(values), "multipliers", (10000*value//Q, label),
          flush=True)
    return len(values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int)
    ranks = parser.parse_args().ranks or list(range(36, 53))
    if not all(36 <= r <= 52 for r in ranks):
        parser.error("expected ranks from 36 through 52")
    count = sum(check_rank(r) if r <= 48 else check_products(r) for r in ranks)
    print("Rational lower bounds certified:", count)


if __name__ == "__main__":
    main()
