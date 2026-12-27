"""PD10, two odd classes. Verify a rank-cone bound on the third multiplier."""
import argparse
from fractions import Fraction as Q
from math import comb

from scipy.optimize import linprog

from dual_check import _matrix, certify
from flag_check import add, check, contraction_sum
from pairs_check import support
from shadow_check import top_image
from transfer_check import Fourth, clear, load_model, products, suggest


def cone(names, rows, obj, r, previous, cap):
    """Propose a single exact inequality under d_(2,previous+1) <= cap."""
    mat, rhs, objective, _, scale, _ = _matrix(names, rows, obj, r)
    cost = [objective.get(i, 0)/2**r for i in range(1, len(names))]
    for tol in (1e-9, 1e-8, 1e-7):
        sol = linprog(cost, A_ub=mat, b_ub=rhs, method="highs-ds", options={
            "dual_feasibility_tolerance": tol, "primal_feasibility_tolerance": tol})
        if sol.success:
            break
    else:
        return []
    xx = [v*s for v, s in zip([1., *sol.x], scale)]

    def at(line):
        return sum(float(v)*xx[i] for i, v in line.items())

    col = Fourth(names, r)
    n = col.idx[2]
    check(previous in (1, 2), "number of preceding multipliers")
    p = {0: r} if previous == 1 else {0: 2*r-1, n: 1}
    beta = [Q(j, r+1-j) for j in range(r+1)]
    lines = [{}]
    for j in range(1, r+1):
        i = j-1
        bounds = [p]
        if i > 0:
            bounds.append(col.h(i))
            for k in range(2, i+1):
                y, B, _, _ = col.node(i, i, k, i)
                bounds.append(add(B, p, 1, y))
        z = min(bounds, key=at)
        lines.append(add({col.idx[2, j, 2]: Q(1, comb(r, j)), n: -1}, z, 1, -beta[j]))

    # Any one of the listed lines or chords is valid at the selected j.
    vals = list(map(at, lines))
    total = {}
    for j in range(1, r+1):
        top = max(range(j+1), key=vals.__getitem__)
        value, bound = vals[top], lines[top]
        for a in range(j):
            for b in range(j+1, r+1):
                f = (b-j)*(r+1-a)/((b-a)*(r+1-j))
                z = vals[a]*f+vals[b]*(1-f)
                if z > value+1e-10:
                    w = (beta[b]-beta[j])/(beta[b]-beta[a])
                    check(0 < w < 1, "chord")
                    value, bound = z, add(lines[a], lines[b], w, 1-w)
        total = add(total, bound, 1, Q(2*(r+1-j), r*(r+1)))
    return [clear(add({0: cap}, total, 1, -1))]


def final_trace(names, obj, r, d):
    """Use the new third multiplier, split by exterior degree."""
    cut = {6: 24, 7: 26 if r == 68 else 25, 8: 27, 9: 27}[d]
    n, m = names.index(2), names.index(3)
    F = contraction_sum(names, r)
    row = add(obj, {0: 2**r}, 2*r+2, 4-(2*r+2))
    row = add(row, top_image(names, r), 50, -4)
    row = add(row, F, 1, -200)
    for u in (24, 20, 16, 13, 10, d):
        if u in (10, d):
            cost = support(names, r, r-u, 2*r//5 if u == 10 else cut)
        else:
            cost = {0: r*2**(r-u), n: 2**(r-u), m: 2**(r-u)}
        row = add(row, add(F, cost, 1, -1), 1, -200)
    return row


def verify(r):
    names, ge, obj = load_model(r, True)
    values = []

    def confirm(label, ext, rows, upper=None, test=None):
        for _ in range(10):
            try:
                value = certify(ext, rows, obj, r, upper=upper)
            except ArithmeticError:
                value = 0
            if value > 2**r:
                values.append((value, label))
                return
            cuts = suggest(ext, rows, obj, r)
            if test:
                cuts.extend(cone(ext, rows, obj, r, *test))
            if not cuts:
                break
            rows.extend(cuts)
        raise ArithmeticError((r, label, value))

    for label, ext, rows, upper in products(names, ge, obj, r, True):
        if label == "products":
            base = rows
            break
        confirm(label, ext, rows, upper)
    else:
        raise ArithmeticError("missing trace")
    check(len(values) == 8, "preliminary rank bounds")
    confirm("second<=19", names, base[:], test=(1, 19))
    confirm("third<=5", names, base[:], test=(2, 5))
    confirm("third=6", names, base+[final_trace(names, obj, r, 6)], test=(2, 6))
    last = 9 if r == 68 else 7
    for d in range(7, last):
        confirm(f"third={d}", names, base+[final_trace(names, obj, r, d)], test=(2, d))
    confirm(f"third>={last}", names, base+[final_trace(names, obj, r, last)])
    least, label = min(values)
    print(r, len(values), label, 10000*least//2**r, least, flush=True)
    return len(values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int)
    ranks = parser.parse_args().ranks or [66, 67, 68]
    if not set(ranks).issubset({66, 67, 68}):
        parser.error("supported ranks: 66 67 68")
    print("Integer certificates:", sum(map(verify, ranks)))
