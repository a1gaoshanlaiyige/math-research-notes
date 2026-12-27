"""PD10, h=2, independent rank 69. Rational check using a symmetric rank gap."""
from fractions import Fraction as Q
from math import comb

from scipy.optimize import linprog

from conepair_check import cone
from dual_check import _matrix, certify
from flag_check import add, check, contraction_sum
from pairs_check import support
from shadow_check import top_image
from transfer_check import load_model, products, suggest

R = 69


def gap(cap):
    cost = sum(Q(2*(R+1-j), R*(R+1))*min(Q(cap*j, R+1-j), R)
               for j in range(1, R+1))
    return min(cap-cost, Q(1, 3))


def new_trace(names, obj, d):
    n, m = names.index(2), names.index(3)
    F = contraction_sum(names, R)
    row = add(obj, {0: 2**R}, 2*R+2, 4-(2*R+2))
    row = add(row, top_image(names, R), 50, -4)
    row = add(row, F, 1, -200)
    for u in (24, 20, 16, 13, 10, d):
        if u in (10, d):
            cut = {10: 27, 9: 27, 8: 27, 7: 26, 6: 24}[u]
            cost = support(names, R, R-u, cut)
        else:
            cost = {0: R*2**(R-u), n: 2**(R-u), m: 2**(R-u)}
        row = add(row, add(F, cost, 1, -1), 1, -200)
    return row


def search(names, rows, obj):
    mat, rhs, objective, _, _, _ = _matrix(names, rows, obj, R)
    c = [objective.get(i, 0)/2**R for i in range(1, len(names))]
    sol = linprog(c, A_ub=mat, b_ub=rhs, method="highs-ds",
                  options={"dual_feasibility_tolerance": 1e-9,
                           "primal_feasibility_tolerance": 1e-9})
    return sol.fun+objective[0]/2**R if sol.success else None


def main():
    names, ge, obj = load_model(R, True)
    values = []

    def confirm(label, ext, rows, upper=None, test=None):
        for i in range(26):
            guess = search(ext, rows, obj) if test or i else None
            if guess is None or guess > 1 or i == 25:
                try:
                    value = certify(ext, rows, obj, R, upper=upper)
                except ArithmeticError:
                    value = 0
                if value > 2**R:
                    values.append((value, label))
                    print(label, i, 1000000*value//2**R, flush=True)
                    return
            cuts = suggest(ext, rows, obj, R)
            if test:
                p, cap = test
                cuts.extend(cone(ext, rows, obj, R, p, cap-gap(cap)))
            if not cuts:
                break
            rows.extend(cuts)
        raise ArithmeticError((label, guess))

    for label, ext, rows, upper in products(names, ge, obj, R, True):
        if label == "products":
            base = rows
            break
        confirm(label, ext, rows, upper)
    else:
        raise ArithmeticError("missing trace")
    check(len(values) == 8, "preliminary ranks")
    confirm("second<=19", names, base[:], test=(1, 19))
    confirm("third<=5", names, base[:], test=(2, 5))
    for d in (6, 7):
        confirm(f"third={d}", names, base+[new_trace(names, obj, d)], test=(2, d))
    n, ell = (names.index(p) for p in (2, 4))
    common = base+[new_trace(names, obj, 8)]
    for _ in range(11):
        cuts = suggest(names, common, obj, R)
        cuts.extend(cone(names, common, obj, R, 2, 8-gap(8)))
        common.extend(cuts)
    confirm("third=8 n>r", names, common+[{0: -1, n: 1}], test=(2, 8))
    for high in (False, True):
        side = {0: -196, ell: 1} if high else {0: 195, ell: -1}
        confirm(f"third=8 n=r high={high}", names, common+[{n: -1}, side], test=(2, 8))
    for count in (0, 1):
        m = names.index(3)
        side = {m: -1} if count == 0 else {m: 1, 0: -1}
        confirm(f"third>=9 m={count}", names, base+[new_trace(names, obj, 9), side])
    print("Integer certificates:", len(values), "minimum", min(values), flush=True)


if __name__ == "__main__":
    main()
