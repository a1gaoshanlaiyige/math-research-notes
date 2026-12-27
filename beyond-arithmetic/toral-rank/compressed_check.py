"""PD10, exactly two odd classes. Test compression after a multiplier.

Run from the root with python3 beyond-arithmetic/toral-rank/compressed_check.py.
All accepted bounds come from integer arithmetic in dual_check.certify.
"""
from math import comb
from fractions import Fraction as Q

from dual_check import certify
from flag_check import add, check, contraction_sum
from pairs_check import support
from shadow_check import top_image
from transfer_check import Fourth, clear, load_model, products, suggest


def rank_cap(r, j, b):
    check(0 <= b <= r and 0 <= j <= r, "Koszul dimensions")
    return sum(comb(r-b, j-i)*(b*comb(b, i)-comb(b, i+1))
               for i in range(min(j, b)+1))


def compressed(names, r, t, d):
    """Rows valid if d_(2,t+1) <= d, for t=1,2 and d>=1."""
    check(t in (1, 2) and 1 <= d <= r, "compression parameters")
    col = Fourth(names, r)
    n = col.idx[2]
    p = {0: r+d} if t == 1 else {0: 2*r-1+d, n: 1}
    for j in range(2, r//2+4):
        i = j-1
        bounds = [p, col.h(i)]
        for k in range(2, i+1):
            y, B, _, _ = col.node(i, i, k, i)
            bounds.append(add(B, p, 1, y))
        row = {0: rank_cap(r, j, d-1), col.idx[2, j, 2]: -1, n: comb(r, j)}
        for z in bounds:
            yield clear(add(row, z, 1, comb(r, j-1)))


def trace(names, obj, r, bounds):
    n, m = names.index(2), names.index(3)
    F = contraction_sum(names, r)
    row = add(obj, {0: 2**r}, 2*r+2, 4-(2*r+2))
    row = add(row, top_image(names, r), 50, -4)
    row = add(row, F, 1, -200)
    for u in bounds:
        cost = (support(names, r, r-u, 2*r//5) if u == 10 else
                {0: r*2**(r-u), n: 2**(r-u), m: 2**(r-u)})
        row = add(row, add(F, cost, 1, -1), 1, -200)
    return row


def verify(r=70, *, replay=None):
    check(r == 70, "only rank 70 is claimed")
    names, ge, obj = load_model(r, True, search=replay is None)
    results = []

    def confirm(label, ext, rows, upper=None):
        if replay is not None:
            value = replay(ext, rows, obj, r, upper)
            check(value > 2**r, (r, label, value))
            results.append((value, label))
            print(r, label, 1000000*value//2**r, flush=True)
            return
        for i in range(12):
            try:
                value = certify(ext, rows, obj, r, upper=upper)
            except ArithmeticError:
                value = 0
            if value > 2**r:
                results.append((value, label))
                print(label, i, 1000000*value//2**r, flush=True)
                return
            cuts = suggest(ext, rows, obj, r)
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
    check(len(results) == 8, "preliminary bounds")
    confirm("second<=19", names, base+list(compressed(names, r, 1, 19)))
    good = base+[trace(names, obj, r, (24, 20, 16, 13, 10))]
    confirm("third<=9", names, good+list(compressed(names, r, 2, 9)))
    confirm("final", names, good+[trace(names, obj, r, (24, 20, 10, 16, 13, 10))])
    print(r, len(results), "minimum", min(results), flush=True)


if __name__ == "__main__":
    verify()
