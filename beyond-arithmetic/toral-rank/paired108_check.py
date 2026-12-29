"""PD10, independent rank 108, odd Betti sum two. Exact verification only."""
import base64
import json
import lzma
from fractions import Fraction as F
from functools import lru_cache
from math import comb as C
from pathlib import Path

from coupled_check import (add, check, combined, compressed, load_model,
                           rank_cone, residual, small, trace)
from dual_check import _integer_bound, _integer_rows
from eight91_check import defect
from finite49_check import late
from transfer_check import Fourth, clear
from wide_check import blocked, small_system

R = 108
CERT = Path(__file__).with_name('paired108.cert')


@lru_cache(None)
def base():
    names, rows, obj = load_model(R, True, search=False)
    idx = {name: j for j, name in enumerate(names)}
    rank_cone(names, rows, R)
    rows.extend(late(R, idx))
    return names, rows, obj, idx


@lru_cache(None)
def cell(p, q):
    """F_(p,q) with n represented by r+(n-r)."""
    idx = base()[3]
    check(2 <= p <= 5 and 0 <= q <= R, 'cell')
    f = {idx[p]: C(R, q)}
    if p == 2:
        f[0] = R*C(R, q)-C(R, q+1)
    for page in range(2, 7):
        for a, b in ((p, q), (p-page, q+page-1)):
            if a >= 2 and a+page <= 8 and page-1 <= b <= R:
                key = min((a, b, page), (10-a-page, R+page-1-b, page))
                f = add(f, {idx[key]: -1})
    return f


def average(p, q, i):
    """Permutation average on the two kinds of exterior weights."""
    check(p in (2, 3) and 4-p <= q < R and 1 <= i <= R, 'average')
    plain = F(C(R-i, q), C(R, q))
    if p == 3:
        return plain
    simple = F(q*C(R-i, q+1)+i*C(R-i, q), q*C(R, q+1))
    check(simple == plain*(1+F(i, q*(R-q))) and simple >= plain, 'weight')
    return simple


@lru_cache(None)
def paired(h, d):
    """Rank on filtration four, minus the previously counted dual image."""
    idx = base()[3]
    check(7 <= h <= R and 1 <= d <= h-5, 'direction count')
    z = add(cell(4, h-4), cell(5, h-5))
    z = add(z, {idx[4]: -C(R-d, h-4), idx[5]: -C(R-d, h-5)})
    for p in (2, 3):
        q = R+11-h-p
        if 4-p <= q <= R:
            numerator = 50*(q*q-int(p == 2))//(q*(R-q+1))
            z = add(z, cell(p, q), 1, -F(numerator, 50))
        for j in (0, 1):
            q = h-3-p+j
            weight = sum((1 if j else d+1-i)*average(p, q, i)
                         for i in range(1, d+1))
            z = add(z, cell(p, q), 1, d*j-weight)
    return z


def augment(names, rows, upper, lengths, b, d, pencil):
    """Add valid trace gains via nonnegative variables, each with a raw cap."""
    n, _, obj, idx = base()
    names, rows, upper = names[:], rows[:], upper.copy()
    tr = trace(n, obj, R, [x for x in lengths if x >= 12])

    def variable(label, q, limit, weight):
        num = len(names)
        # The first two entries specify the column scaling used by dual_check.
        name = (0, q, label)
        check(name not in upper and name not in idx, 'unique variable')
        names.append(name)
        upper[name] = limit
        tr[num] = -200*weight
        return {num: 1}

    for h in range(42, 78):
        cap = {idx[4]: C(R, h-4), idx[5]: C(R, h-5)}
        a = variable('interior', h-4, cap, 1)
        for k in (10, 13, 17, 20, 24, 29, 34):
            rows.append(clear(add(a, paired(h, k), 1, -1)))

    local = [(d, b)] if b else []
    local.extend((x, 1) for x in lengths if x < 12)
    if pencil:
        local.append((0, 1))
    for j, (length, weight) in enumerate(local):
        for p in (2, 3):
            for q in range(4-p if length else 4, 64):
                cap = {idx[p]: C(R, q)}
                if p == 2:
                    cap[0] = R*C(R, q)
                a = variable((j, p), q, cap, weight)
                v = C(R-length, q) if length else C(R-10, q)+C(R-20, q)
                cost = {idx[p]: v}
                if p == 2:
                    cost[0] = R*v-(C(R-length, q+1) if length else 0)
                rows.append(add(add(a, cost), cell(p, q), 1, -1))
    return names, rows+[tr], obj, upper


def obstruction(names, fixed, label):
    cols, rows = names[:], fixed[:]
    t = R-9
    pos = len(rows)
    small(cols, rows, R, t, 2, 0)
    a, b, c = [cols.index(k) for k in ('VU', 'H4U', 'H6U')]
    check(rows[pos] == {0: t-1, a: -1, b: -1, c: -1}, 'temporary constraint')
    if label == 'large':
        rows[pos] = {0: 36, b: 1, c: -4}
    elif label == 'second':
        rows[pos] = {0: 38, c: -1}
    else:
        check(label == 'small', 'pencil')
        rows.pop(pos)
        defect(cols, rows, R)
    upper = residual(cols, rows, R, t)
    upper.update(combined(cols, rows, R, t))
    return cols, rows, upper


def cases():
    n, g, _, _ = base()
    ds = {}
    for p, j, length in [(2, 1, 24), (2, 2, 20), (4, 1, 16), (6, 1, 13),
                         (4, 2, 14), (6, 1, 17)]:
        name = f'p{p}-{j}-{length}'
        if (p, j) == (2, 2):
            data = n, g+list(compressed(n, R, 1, 19)), {}
        else:
            data = small_system(n, g, R, p, length-1, (j-1)*R+length-1)
        yield name, augment(*data, list(ds.values()), 0, 0, False)
        ds[p, j] = length
    for label in ('large', 'small', 'second'):
        yield label, augment(*obstruction(n, g, label), list(ds.values()), 0, 0, False)
    for b in (6, 7):
        d = 20-b
        for s in range(1, b+1):
            fixed = g+list(blocked(n, R, d, b, [s]))
            args = (list(ds.values()), 0, 0, True) if b == 6 else ([16, 17, 14, 9], 6, 14, True)
            yield f'grid{b}-{s}', augment(n, fixed, {}, *args)
        if b == 6:
            for h in (7, 8):
                data = small_system(n, g, R, 4, h, 2*R+h)
                yield f'third{h}', augment(*data, [16, 17, 14]+([8] if h == 8 else []), 6, 14, True)
    yield 'last', augment(n, g, {}, [16, 17, 14, 9], 7, 13, True)


@lru_cache(None)
def interpolation(e, triples):
    return Fourth(base()[0], R).transfer(e, triples)


def verify():
    records = json.loads(lzma.decompress(base64.b85decode(b''.join(CERT.read_bytes().split()))))
    results = []
    for label, (names, rows, obj, upper) in cases():
        cols, count, sparse, more = records.pop(label)
        check((cols, count) == (len(names), len(rows)), label)
        weights = [0]*count
        for i, w in sparse:
            check(type(i) is int and 0 <= i < count and not weights[i], 'row')
            weights[i] = w
        for w, e, pts in more:
            check(type(e) is int and 2 <= e < R, 'transfer degree')
            check(pts and all(len(t) == 3 and all(type(j) is int for j in t)
                              for t in pts), 'transfer nodes')
            rows.append(interpolation(e, tuple(map(tuple, pts))))
            weights.append(w)
        objective, scaled, scale, used = _integer_rows(names, rows, obj, R)
        value = _integer_bound(names, R, scaled, objective, scale, used, weights,
                               {2: R}, upper, integer=True)
        check(value > 2**R, (label, value))
        results.append((value, label))
        print(label, value*10**6//2**R, flush=True)
    check(not records and len(results) == 25, 'count')
    print('Rank', R, 'strict certificates', len(results), 'minimum', min(results))
    return results


if __name__ == '__main__':
    verify()
