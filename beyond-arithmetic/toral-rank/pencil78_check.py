"""PD10 with two odd classes. A pencil of degree-six multipliers."""
import argparse
from math import comb

from coupled_check import (add, check, combined, compressed,
                           load_model, rank_cone, residual, small, suggest, trace)
from dual_check import certify


def pencil(names, obj, r, bounds):
    """Use a pencil of minimum rank 10, maximum rank at least 17."""
    row = trace(names, obj, r, bounds)
    factor, coeff = (7, 17) if r <= 76 else (1, 1)
    gain = {}
    for p in (2, 3):
        for q in range(4, 2*r//5+1):
            C, B = comb(r, q), comb(r-10, q)
            if r >= 77:
                B += comb(r-20, q)
            cell = {names.index(p): factor*C-coeff*B}
            if p == 2:
                cell[0] = r*(factor*C-coeff*B)-factor*comb(r, q+1)
            for i in range(2, min(q+1, 8-p)+1):
                key = min((p, q, i), (10-p-i, r+i-1-q, i))
                cell[names.index(key)] = -factor
            gain = add(gain, cell)
    return add(row, gain, factor, -200)


def defect(names, rows, r):
    """A hyperplane of directions multiplies a codimension-nine U into S."""
    t = r-9
    n, ell, b = (names.index(key) for key in (2, 4, "H4U"))
    for q in range(1, r+1):
        i = names.index((2, q, 2))
        M = N = 0
        for j in range(min(q, 6)+1):
            M += comb(t, q-j)*comb(6, j)
            if j:
                N += comb(t, q-j)*comb(6, j-1)
            if M:
                w = comb(r, q)-M
                rows.append({0: r*w+9*M+comb(r-3, q-1), n: w,
                             ell: N, b: -N, i: -1})


def verify(r, *, replay=None):
    names, base, obj = load_model(r, True, search=replay is None)
    rank_cone(names, base, r)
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

    ds = []
    for p, j, d in [(2, 1, 24), (2, 2, 20), (4, 1, 16), (6, 1, 13),
                    (4, 2, 17), (6, 1, 17)]:
        ext, rows = names[:], base+[trace(names, obj, r, ds)]
        if j > 1 and p == 2:
            rows.extend(compressed(names, r, j-1, d-1))
            upper = {}
        else:
            t = r+1-d
            pos = len(rows)
            small(ext, rows, r, t, 2, 0)
            a, b, c = (ext.index(k) for k in ("VU", "H4U", "H6U"))
            check(rows[pos] == {0: t-1, a: -1, b: -1, c: -1}, "temporary bound")
            rows[pos] = {0: (j-1)*r+d-1, {2: a, 4: b, 6: c}[p]: -1}
            upper = residual(ext, rows, r, t)
            upper.update(combined(ext, rows, r, t))
        confirm(f"p{p} i{j} d{d}", ext, rows, upper)
        if p == 6 and d == 17:
            ds[3] = d
        else:
            ds.append(d)
    cases = ["large", "small"]
    if r >= 77:
        cases.append("second")
    for case in cases:
        t = r-9
        ext, rows = names[:], base+[trace(names, obj, r, ds)]
        pos = len(rows)
        small(ext, rows, r, t, 2, 0)
        a, b, c = (ext.index(k) for k in ("VU", "H4U", "H6U"))
        check(rows[pos] == {0: t-1, a: -1, b: -1, c: -1}, "temporary bound")
        if case == "second":
            rows[pos] = {0: 38, c: -1}
        elif case == "large":
            rows[pos] = {0: 36, b: 1, c: -4}
        else:
            rows.pop(pos)
            defect(ext, rows, r)
        upper = residual(ext, rows, r, t)
        upper.update(combined(ext, rows, r, t))
        confirm(case, ext, rows, upper)

    base = base+[pencil(names, obj, r, ds)]
    if replay is None:
        for _ in range(3):
            base.extend(suggest(names, base, obj, r))
    confirm("third<=7", names, base+list(compressed(names, r, 2, 7)))
    for d in range(8, 11):
        rows = base+[pencil(names, obj, r, ds+[d])]
        confirm(f"third={d}", names, rows+list(compressed(names, r, 2, d)))
    base.append(pencil(names, obj, r, ds+[11]))
    target = 9 if r <= 76 else 10
    for d in range(7, target):
        t = r-d
        ext, rows = names[:], base[:]
        pos = len(rows)
        small(ext, rows, r, t, 2, 0)
        a, b, c = (ext.index(k) for k in ("VU", "H4U", "H6U"))
        check(rows[pos] == {0: t-1, a: -1, b: -1, c: -1}, "temporary bound")
        rows[pos] = {0: 2*r+d, b: -1}
        upper = residual(ext, rows, r, t)
        upper.update(combined(ext, rows, r, t))
        confirm(f"d43<={d}", ext, rows, upper)
        base.append(pencil(names, obj, r, ds+[11, d+1]))
    confirm("third=11", names, base+list(compressed(names, r, 2, 11)))
    confirm("third>=12", names, base+[pencil(names, obj, r, ds+[12, target])])
    print(r, len(results), "minimum", min(results), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int)
    ranks = parser.parse_args().ranks or [73, 74, 75, 76, 77, 78]
    for rank in ranks:
        check(rank in (73, 74, 75, 76, 77, 78), "supported ranks are 73 to 78")
        verify(rank)
