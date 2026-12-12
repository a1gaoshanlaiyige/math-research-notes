"""Integer certificates for the finite intermediate-degree inequalities.

General PD10 cases at ranks 41 and 42. Exactly two odd classes at ranks 53..55.
"""
import argparse
from fractions import Fraction as Q
from math import comb

from density_check import clear, extra_knots, strengthen
from dual_check import certify
from flag_check import add, check, contraction_sum, model
from forty_check import cases
from pairs_check import base_model, small, support
from shadow_check import top_image


def midpoint_row(names, r, i):
    """Return the single integer row (5) for the specified exterior degree."""
    idx = {name: a for a, name in enumerate(names)}

    def C(q):
        return comb(r, q)

    def M(q):
        return r*C(q)-C(q+1)

    def V(q):
        return {idx[4, min(q, r+1-q), 2]: Q(1, C(q))}

    def h(q):
        return add({idx[4]: 1}, V(q), 1, -1)

    def node(j, k):
        w = Q(M(i+1), C(i)*M(j))
        x = w*C(j-1)
        # In L, the second coordinate name denotes n-r.
        L = {idx[2, j, 2]: w, idx[2]: Q(C(i+1), C(i))-w*C(j)}
        d = Q((j-1)*(r+1-k), (r+2-j)*k)
        check(2 <= j <= k <= i and 0 < d < 1 and 0 < x < 1, "node domain")
        if k == i:
            return x*(1-d)/(1-x*d), add(L, h(i), 1/(1-x*d), -x/(1-x*d))
        y = x*(1-d)
        return y, add(add(L, h(i), 1, -y), h(k), 1, -x*d)

    j0 = 3*r//10
    points = [(Q(0), {})]
    points.extend(node(j0, k) for k in range(j0, min(13*r//25, i-1)+1))
    points.extend(node(j, i) for j in range(j0, 9*r//20+1))
    points.append((Q(1), {}))
    c = Q(r, i*(r+1-i))

    def psi(y):
        return c*y*(1-y)/(1-c+c*y)

    row = add(V(i), V(i-1), 1, -1)
    for (a, _), (y, bound), (b, _) in zip(points, points[1:], points[2:]):
        check(a < y < b, ("node order", r, i))
        drop = (psi(y)-psi(a))/(y-a) - (psi(b)-psi(y))/(b-y)
        check(drop > 0, "slope drop")
        row = add(row, bound, 1, -drop)
    return clear(row)


def two_odd(names, ge, obj, r):
    """Same ten cases as PAIRS section 4 at rank 52, now with r variable."""
    n, m = names.index(2), names.index(3)
    F = contraction_sum(names, r)
    A = add(obj, {0: 2**r}, 2*r+2, 4-(2*r+2))
    A = add(A, top_image(names, r), 50, -4)
    A = add(A, F, 1, -200)

    def branch(label, ranks, excluded=None):
        row = A
        for d in ranks:
            cap = (support(names, r, r-8, 20) if d == 8 else
                   {0: r*2**(r-d), n: 2**(r-d), m: 2**(r-d)})
            row = add(row, add(F, cap, 1, -1), 1, -200)
        ext, more = names[:], ge+[row]
        if excluded:
            p, d, limit = excluded
            t = r+1-d
            pos = len(more)
            small(ext, more, r, t, 2, 0)
            # Replace the temporary sum constraint with a single image bound.
            a, b, c = (ext.index(key) for key in ("VU", "H4U", "H6U"))
            check(more[pos] == {0: t-1, a: -1, b: -1, c: -1}, "sum constraint")
            more[pos] = {0: limit, {2: a, 4: b, 6: c}[p]: -1}
        return label, ext, more

    proven = {}
    for p, j, d in [(2, 1, 24), (2, 2, 9), (4, 1, 12), (6, 1, 10),
                    (2, 2, 14), (4, 1, 16), (6, 1, 11)]:
        yield branch(f"p{p} i{j} d{d}", proven.values(), (p, d, (j-1)*r+d-1))
        proven[p, j] = d
    yield branch("large first", [24, 14, 16, 13])
    yield branch("small second", proven.values(), (6, 8, 19))
    yield branch("large second", [*proven.values(), 8])


def check_rank(r):
    if r in (41, 42):
        names, ge, obj = model(r, through_d3=True)
        strengthen(names, ge, r)
        extra_knots(names, ge, r)
        generate = cases  # FORTY: m+k >= 2 only
    else:
        names, ge, obj = base_model(r)  # PAIRS: m+k = 1 only
        generate = two_odd

    ge.extend(midpoint_row(names, r, i) for i in range(r//2+2, r))
    results = []
    for label, extended, rows in generate(names, ge, obj, r):
        value = certify(extended, rows, obj, r)
        check(value > 2**r, (r, label, value))
        results.append((value, label))
    check(len(results) == (17 if r in (41, 42) else 10), (r, "case count"))
    value, label = min(results)
    print("rank", r, "count", len(results), "minimum", label, 10000*value//2**r,
          value, flush=True)
    return len(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int)
    supported = [41, 42, 53, 54, 55]
    ranks = parser.parse_args().ranks or supported
    if not all(r in supported for r in ranks):
        parser.error(f"supported ranks: {supported}")
    print("Integer certificates:", sum(map(check_rank, ranks)))


if __name__ == "__main__":
    main()
