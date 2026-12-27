"""PD10 with two odd classes. Couple two residual differentials by duality."""
import argparse
from math import comb
from fractions import Fraction as Q

from compressed_check import compressed
from dual_check import certify
from flag_check import add, check, contraction_sum
from pairs_check import small, support
from shadow_check import top_image
from transfer_check import Fourth, clear, load_model, products, residual, suggest


def rank_cone(names, rows, r):
    """Concavity in beta_j for the three original d_2 matrices."""
    idx = {name: i for i, name in enumerate(names)}
    for p in (2, 3, 4):
        v = [{}]+[{idx[min((p, j, 2), (8-p, r+1-j, 2))]: Q(1, comb(r, j))}
                  for j in range(1, r+1)]
        for j in range(1, r):
            rows.append(clear(add(add(v[j], v[j-1], 1, -1),
                                  add(v[j+1], v[j], 1, -1), r+2-j, j-r)))


def combined(names, ge, r, t):
    """Add u_i for the compressed T and couple them to res_j for V."""
    d = r-t
    col = Fourth(names, r)
    n, ell, a = [names.index(k) for k in (2, 4, "VU")]
    start = len(names)
    upper = {}
    for j in range(1, d+1):
        key = f"pr{j}"
        names.append(key)
        upper[key] = {0: d*comb(d, j)}
        ge.extend([{0: d*comb(d, j)-comb(d, j+1), start+j-1: -1},
                   {ell: comb(d, j-1), a: -comb(d, j-1), start+j-1: -1}])
        if j > 1:
            ge.extend([{start+j-1: j, start+j-2: -(d+1-j)},
                       {start+j-1: 1-j, start+j-2: d+2-j}])
            g = names.index(f"res{j}")
            ge.append({ell: comb(d, j-1), a: -comb(d, j-1),
                       g: -1, start+d+1-j: -1})
    for j in range(1, r//2+5):
        bounds = [{a: 1}]
        if j > 1:
            bounds.append(col.h(j-1))
        for k in range(2, j):
            y, B, _, _ = col.node(j-1, j-1, k, j-1)
            bounds.append(add(B, {a: 1}, 1, y))
        S = {start+i-1: comb(t, j-i) for i in range(1, min(j, d)+1)}
        S = add(S, {n: comb(r, j), col.idx[2, j, 2]: -1})
        for bound in bounds:
            ge.append(clear(add(S, bound, 1, comb(r, j-1))))
    return upper


def trace(names, obj, r, bounds):
    n, m = names.index(2), names.index(3)
    F = contraction_sum(names, r)
    row = add(obj, {0: 2**r}, 2*r+2, 4-(2*r+2))
    row = add(row, top_image(names, r), 50, -4)
    row = add(row, F, 1, -200)
    for u in bounds:
        cut = 2*r//5-max(0, 9-u)
        cost = (support(names, r, r-u, cut) if u <= 12 else
                {0: r*2**(r-u), n: 2**(r-u), m: 2**(r-u)})
        row = add(row, add(F, cost, 1, -1), 1, -200)
    return row


def verify(r, *, replay=None):
    names, ge, obj = load_model(r, True, search=replay is None)
    rank_cone(names, ge, r)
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
                print(r, label, i, 1000000*value//2**r, flush=True)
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
        if label == "p4 i2 d10":
            upper.update(combined(ext, rows, r, r-9))
        confirm(label, ext, rows, upper)
    else:
        raise ArithmeticError("missing trace")
    check(len(results) == 8, "preliminary bounds")
    confirm("second<=19", names, base+list(compressed(names, r, 1, 19)))
    ds = [24, 20, 16, 13, 10]
    base = base+[trace(names, obj, r, ds)]
    if replay is None:
        for _ in range(3):
            base.extend(suggest(names, base, obj, r))
    confirm("third<=8", names, base+list(compressed(names, r, 2, 8)))
    base.append(trace(names, obj, r, ds+[9]))

    t = r-7
    ext, rows = names[:], base[:]
    pos = len(rows)
    small(ext, rows, r, t, 2, 0)
    a, b, c = (ext.index(k) for k in ("VU", "H4U", "H6U"))
    check(rows[pos] == {0: t-1, a: -1, b: -1, c: -1}, "temporary bound")
    rows[pos] = {0: 2*r+7, b: -1}
    upper = residual(ext, rows, r, t)
    upper.update(combined(ext, rows, r, t))
    confirm("d43<=7", ext, rows, upper)
    confirm("third=9", names, base+[trace(names, obj, r, ds+[9, 8])]
            +list(compressed(names, r, 2, 9)))
    confirm("third>=10", names, base+[trace(names, obj, r, ds+[10, 8])])
    print(r, len(results), "minimum", min(results), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int)
    ranks = parser.parse_args().ranks or [71, 72]
    for rank in ranks:
        check(rank in (71, 72), "supported ranks are 71 and 72")
        verify(rank)
