"""PD10 at rank 91. The pencil and defect rows are adapted from
pencil78_check.py, math-research-notes commit fec9a0538e28425622a81530cf5c28e23cf70267.
"""
import base64
import json
import lzma
from pathlib import Path
from finite49_check import late
from flag_check import contraction_sum
from four51_check import replay
from pairs_check import support
from wide_check import blocked, small_system
from math import comb

from coupled_check import (add, check, combined, compressed,
                           load_model, rank_cone, residual, small, trace)

R = 91


def pencil(names, obj, r, bounds):
    """Use a pencil of minimum rank 10, maximum rank at least 17."""
    row = trace(names, obj, r, bounds)
    check(r == R, "rank")
    gain = {}
    for p in (2, 3):
        for q in range(4, 2*r//5+1):
            C, B = comb(r, q), comb(r-10, q)
            B += comb(r-20, q)
            cell = {names.index(p): C-B}
            if p == 2:
                cell[0] = r*(C-B)-comb(r, q+1)
            for i in range(2, min(q+1, 8-p)+1):
                key = min((p, q, i), (10-p-i, r+i-1-q, i))
                cell[names.index(key)] = -1
            gain = add(gain, cell)
    return add(row, gain, 1, -200)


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


def obstruction(n, rows, case):
    ext, pos, t = n[:], len(rows), R-9
    small(ext, rows, R, t, 2, 0)
    a, b, c = (ext.index(k) for k in ('VU', 'H4U', 'H6U'))
    check(rows[pos] == {0: t-1, a: -1, b: -1, c: -1}, 'temporary constraint')
    if case == 'second':
        rows[pos] = {0: 38, c: -1}
    elif case == 'large':
        rows[pos] = {0: 36, b: 1, c: -4}
    else:
        check(case == 'small', 'pencil obstruction')
        rows.pop(pos)
        defect(ext, rows, R)
    upper = residual(ext, rows, R, t)
    upper.update(combined(ext, rows, R, t))
    return ext, rows, upper


def mixed_rows(names):
    # In the rank-one obstruction use codimensions 19 and 7, image at most 19.
    for q in range(4, R//2+1):
        for j in (1, 2):
            def truncated(degree, t):
                return sum(comb(7, i)*comb(R-7, degree-i) for i in range(t+1))
            count = truncated(q, j)
            lower = truncated(q-1, j-1)
            top = comb(7, j)*comb(R-7, q-1-j)
            loss = (R-19)*count-19*top-truncated(q+1, j)
            yield {0: R*comb(R, q)-comb(R, q+1)-loss, names.index(2): comb(R, q),
                   names.index(4): lower, names.index((2, q, 2)): -1}


def branches():
    n, g, o = load_model(R, True, search=False)
    rank_cone(n, g, R)
    ds = {}
    for p, j, d in [(2, 1, 24), (2, 2, 20), (4, 1, 16), (6, 1, 13),
                    (4, 2, 14), (6, 1, 17)]:
        rows = g+[trace(n, o, R, ds.values())]
        if (p, j) == (2, 2):
            ext, z, cap = n, rows+list(compressed(n, R, 1, 19)), {}
        else:
            ext, z, cap = small_system(n, rows, R, p, d-1, (j-1)*R+d-1)
        yield f'p{p}/{j}/d{d}', ext, z, o, cap
        ds[p, j] = d
    for case in ('large', 'small', 'second'):
        ext, z, cap = obstruction(n, g+[trace(n, o, R, ds.values())], case)
        yield case, ext, z, o, cap

    g.append(pencil(n, o, R, list(ds.values())))
    g.extend(late(R, {k: i for i, k in enumerate(n)}))
    other = [16, 17, 14]
    for d, b in ((14, 6), (13, 7), (13, 8)):
        for s in range(1, b+1):
            z = g+list(blocked(n, R, d, b, [s]))
            if b == 8 and s == 1:
                z.extend(mixed_rows(n))
            yield f'{d}x{b}/{s}', n, z, o, {}
        def grid():
            cost = support(n, R, R-d, 2*R//5)
            gain = add(contraction_sum(n, R), cost, 1, -1)
            return add(pencil(n, o, R, other), gain, 1, -200*b)
        g.append(grid())
        if b == 6:
            for low in (7, 8):
                ext, z, cap = small_system(n, g, R, 4, low, 2*R+low)
                yield f'p4/3/{low}', ext, z, o, cap
                other[3:] = [low+1]
                g.append(grid())
    yield 'final', n, g, o, {}


def verify():
    raw = Path(__file__).with_name('eight91.cert').read_bytes()
    records = json.loads(lzma.decompress(base64.b85decode(b''.join(raw.split()))))
    results = []
    for label, n, g, o, cap in branches():
        record = records[len(results)]
        check(all(e for _, e, _ in record[3]), 'only transfer nodes allowed')
        value = replay(R, n, g, o, cap, None, (), record)
        check(value > 2**R, label)
        results.append((value, label))
        print(label, value*10**6//2**R, flush=True)
    check(len(records) == len(results) == 33, 'record count')
    print('Rank 91, 33 certificates. Minimum', min(results))
    return results


if __name__ == '__main__':
    verify()
