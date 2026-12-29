"""PD10. Optimize separately in each exterior degree after a failed rectangle."""
from functools import lru_cache
from math import comb as C

from coupled_check import combined, rank_cone, residual, small
from finite49_check import late, window
from flag_check import contraction_sum, check, add
from pairs_check import support
from shadow_check import top_image
from transfer_check import load_model, third_column

def exchange(names, r, obj, grids=((11, 5), (14, 1), (14, 1), (12, 1))):
    """Rank contributions of products on columns 2, 4 and 6."""
    m, s = names.index(3), names.index(5)
    F = contraction_sum(names, r)
    row = add(obj, {0: -(2*r+2), m: 4, s: 2}, 2*r+2, 2**r)
    row = add(row, top_image(names, r), 50, -4)
    row = add(row, F, 1, -200)
    for d, k in grids:
        cost = support(names, r, r-d, r)
        row = add(row, add(F, cost, 1, -1), 1, -200*k)
    return row


def common(r):
    names, ge, obj = load_model(r, False, search=False)
    idx = {name: i for i, name in enumerate(names)}
    ge.extend(late(r, idx))
    for a in range(2, 7):
        for b in range(a+2, 9):
            if a+b <= 10:
                ge.extend(row for row in window(r, idx, a, b)
                          if min(row.values(), default=0) < 0)
    rank_cone(names, ge, r)
    return names, ge, obj


@lru_cache(None)
def splits(total, size, floor=0):
    if size == 1:
        return ((total,),) if total >= floor else ()
    return tuple((i,)+tail for i in range(floor, total//size+1)
                 for tail in splits(total-i, size-1, i))


def loss(r, q, a, b, c):
    return max(0, max((r-i)*C(r-j, q)-c*C(r-j, q-1)
                      for i, j in ((a, b), (b, a)))-C(r-max(a, b), q+1))


@lru_cache(maxsize=4096)
def envelope(r, q, D, B, s, defect=1):
    check(1 <= s <= min(D, B) and D <= r and B <= r, 'rectangle sizes')
    check(1 <= defect <= s*D and s*(B-s) <= r, "budget")
    best = r*C(r, q)
    for budget in range(s*(B-s)+1):
        c = s*(D+B-s)-defect-budget
        table = {}
        for ks in splits(budget, s):
            if ks[-1] > r:
                continue
            for k in set(ks)-table.keys():
                table[k] = [loss(r, q, k, d, c) for d in range(min(r, c)+1)]
                check(all(a >= b for a, b in zip(table[k], table[k][1:])), "monotonicity")
            indices = [0]*s
            values = [table[k][0] for k in ks]
            for _ in range(c):
                value = max(values)
                if value == 0:
                    break
                i = values.index(value)
                indices[i] += 1
                values[i] = table[ks[i]][indices[i]]
            best = min(best, max(values))
    return best


def blocked(names, r, D, B, ranks, defect=1):
    for q in range(2, r//2+1):
        loss_q = min(envelope(r, q, D, B, s, defect) for s in ranks)
        if loss_q:
            yield {0: r*C(r, q)-C(r, q+1)-loss_q, names.index(2): C(r, q),
                   names.index((2, q, 2)): -1}


def small_system(names, rows, r, p, d, bound):
    ext, more, t = names[:], rows[:], r-d
    pos = len(more)
    small(ext, more, r, t, 2, 0)
    v, a, b = (ext.index(key) for key in ("VU", "H4U", "H6U"))
    check(more[pos] == {0: t-1, v: -1, a: -1, b: -1}, 'temporary constraint')
    more[pos] = {0: bound, {2: v, 4: a, 6: b}[p]: -1}
    upper = residual(ext, more, r, t)
    upper.update(combined(ext, more, r, t))
    return ext, more, upper


def cases(r):
    n, g, o = common(r)
    for sign in (1, -1):
        boundary = {n.index(5): sign, 0: -5*sign-1}
        yield f"width5/{sign}", n, g+[boundary]+list(blocked(n, r, 11, 5, range(1, 6))), o, {}
    pre = g+[exchange(n, r, o, [(11, 5)])]
    for p, d, j in ((4, 14, 1), (6, 14, 1), (4, 12, 2)):
        ext, rows, upper = small_system(n, pre, r, p, d-1, (j-1)*r+d-1)
        yield f"p{p}/{j}", ext, rows, o, upper
    g.append(exchange(n, r, o))

    def given(m, k):
        rows = g+[{0: 2*k, n.index(5): -1}, {0: -2*k, n.index(5): 1},
                  {0: -m, n.index(3): 1}, {0: m, n.index(3): -1}]
        third_column(n, rows, r, k)
        return rows

    for k in range(3):
        yield f"h4/k{k}", n, given(2-k, k), o, {}
    extra = given(2, 2)
    for s in range(1, 7):
        yield f"width6/{s}", n, extra+list(blocked(n, r, 11, 6, [s])), o, {}


def verify(r, generate=False):
    import base64
    import json
    import lzma
    from pathlib import Path
    from textwrap import wrap
    from four51_check import replay
    path = Path(__file__).with_name(f"wide{r}.cert")
    if generate:
        from wide_search import search
        cuts, records = {}, {}
    else:
        records = json.loads(lzma.decompress(base64.b85decode(b''.join(path.read_bytes().split()))))
    results = []
    for label, names, fixed, obj, upper in cases(r):
        if generate:
            print("Search", label, flush=True)
            rec = search(r, label, names, fixed, obj, upper, cuts)
            if rec is None:
                raise ArithmeticError(label)
            records[label] = rec
        value = replay(r, names, fixed, obj, upper, None, (), records[label])
        check(value > 2**r, label)
        results.append((value, label))
    check(len(records) == len(results) == 14, 'branch count')
    if generate:
        packed = lzma.compress(json.dumps(records, separators=(',', ':')).encode('ascii'))
        path.write_text('\n'.join(wrap(base64.b85encode(packed).decode('ascii'), 100))+'\n')
    print("Rank", r, "rectangle estimates", len(results), "certificates. Minimum", min(results),
          "ppm", min(results)[0]*10**6//2**r)
    return results


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--search', action='store_true', help='rebuild certificates using SciPy')
    args = parser.parse_args()
    verify(52, args.search)
    verify(53, args.search)
