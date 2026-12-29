"""Rank 55 for k <= 2 and m+k >= 3, excluding m=k=c=2, delta=1, rho=3."""
import base64
import json
import lzma
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from dual_check import _integer_bound, _integer_rows
from finite49_check import cycles, interpolation, systems as previous
from hn55_check import R, S
from kernel49_check import C, active, multiple, offer
from coupled_check import rank_cone
from edge53_check import Edge
from finite53_check import third_rank
from middle73_check import slots
from relaxation_check import add, check
from wide_check import common, exchange
from prefix55_check import envelope
from transfer_check import third_column


CERTIFICATE = Path(__file__).with_name('finite55.cert')


def convolution(idx, profile):
    t = len(profile)-1
    for q in range(1, R+1):
        rank = sum(w*C(R-t, q-j) for j, w in enumerate(profile))
        yield {0: rank, idx[3, q, 2]: -1}


def radical_bound(idx):
    """Wf is the radical, with its coordinate independent of the other three."""
    for q in range(3, R+1):
        bound = sum(b*C(R-4, q-2-i) for i, b in enumerate([1, 3, 1]))
        yield add(cycles(R, idx, 2, q-1, 4), {0: bound, idx[2, q, 3]: -1})


def traces(names, obj, lengths):
    fiber = Edge(names, R)
    yield exchange(names, R, obj, [(d, 1) for d in lengths])
    for a, b, extra in ((24, 24, 1), (25, 24, 0), (24, 23, 0)):
        def pick(d, p, q):
            start = (a if p == 2 else b)+(extra if d >= 12 else 0)
            return start if q >= start else 0
        picks = [pick(d, p, q) for d, p, q in slots(R, lengths)]
        yield fiber.trace(obj, lengths, picks)


def merged(idx, names, rows, obj, upper):
    """m=k=c=2, with rho <= 2 or (delta,rho) = (0,3)."""
    def case(label, part):
        return 'k2 m2 rest '+label, names, rows+part, obj, upper
    profiles = ([0, 3, 2], [0, 2, 6, 2])
    bounds = [list(convolution(idx, profile)) for profile in profiles]
    rows = rows+[max(pair, key=lambda row: row[0]) for pair in zip(*bounds)]
    low, high = S(names, 27, Q(6, 5), 0)
    yield case('high', high)
    one = S(names, 27, Q(6, 5), 1)[0]
    for q in range(1, R-1):
        one.append(add(cycles(R, idx, 2, q, 4), {0: -comb(R-2, q)}))
    yield case('low1', one)
    yield case('low0', low)


def base():
    for label, names, rows, obj, upper in previous(R):
        if not label.startswith(('k0', 'k1 ', 'k2 ')) or label == 'k2 m0':
            continue
        idx = {x: i for i, x in enumerate(names)}
        if label.startswith('k2 m2 d') and label != 'k2 m2 d0 s4':
            continue
        if label == 'k2 m2 c<=1':
            # Re-use the fixed (m,k) branch before its special rank bounds.
            last = [{0: 2*(C(R,q)-C(R-1,q)), idx[3,q,2]: -1} for q in range(1,R+1)]
            check(rows[-R:] == last, 'third-column cap')
            rows = rows[:-R]
        rank_cone(names, rows, R)
        rows.append(exchange(names, R, obj))
        if label.startswith('k2 m2 '):
            rows.append(exchange(names, R, obj, [(11, 6), (14, 1), (14, 1), (12, 1)]))

        def branch(suffix, extra):
            return label+suffix, names, rows+list(extra), obj, upper

        def divided(j, cap, split=False):
            yield branch(' high', S(names, j, cap, 0)[1])
            for d0 in range(int(cap)+1):
                lo = S(names, j, cap, d0)[0]
                if d0 and label == 'k2 m1 c2':
                    for q in range(1, R-1):
                        lo.append(add(cycles(R, idx, 2, q, 4), {0: -comb(R-2, q)}))
                tag = f' low a{d0}'
                if not split:
                    yield branch(tag, lo)
                    continue
                n, ell = idx[2], idx[4]
                yield branch(tag+' n>r', lo+[{n: 1, 0: -1}])
                yield branch(tag+' n=r ell<=145', lo+[{n: -1}, {ell: -1, 0: 145}])
                lo += [{n: -1}, {ell: 1, 0: -146}]
                yield branch(tag+' n=r ell>=146', lo)

        if label == 'k0':
            yield branch(' m>=3', [{idx[3]: 1, 0: -3}])
        elif label == 'k1 line':
            yield branch(' t<=1', active(names, 2, 1, 1, 0, s=1))
            label += ' t2'
            rows.extend(active(names, 2, 1, 1, 1, s=1, exact=True))
            rows.extend(multiple(names, 2, 1))
            yield from divided(27, Q(1, 2), split=True)
        elif label == 'k2 m3 c<=1':
            yield from divided(27, Q(4, 5))
        elif label == 'k2 m3 d0':
            common = rows
            rows = common+list(convolution(idx, [0, 3, 3]))+multiple(names, 2, 2)
            label = 'k2 m3 d0 s<=3'
            yield from divided(27, Q(4, 5))
            rows = common
            label = 'k2 m3 d0 s4'
            rows = rows+offer(names)+multiple(names, 2, 1)
            yield from divided(27, Q(4, 5))
        elif label == 'k2 m3 d1':
            parent, common = label, rows
            label = parent+' s<=2'
            rows = common+list(convolution(idx, [0, 2, 8, 12, 3]))
            yield from divided(27, Q(4, 5))
            label = parent+' s3 t3 w'
            rows = common+list(convolution(idx, [0, 3, 7, 3]))
            for q in range(3, R+1):
                bound = C(R-3, q-2)+2*C(R-3, q-3)
                rows.append(add(cycles(R, idx, 2, q-1, 4), {0: bound, idx[2, q, 3]: -1}))
            yield from divided(27, Q(7, 10))
            label = parent+' s3 t<=3 other'
            bounds = [list(convolution(idx, profile)) for profile in ([0, 3, 6, 3], [0, 3, 7, 2])]
            rows = common+[max(pair, key=lambda row: row[0]) for pair in zip(*bounds)]
            yield from divided(27, Q(7, 10))
            label = parent+' s3 t4'
            rows = common+list(convolution(idx, [0, 3, 10, 11, 3]))+list(radical_bound(idx))
            yield from divided(27, Q(3, 5))
        elif label == 'k2 m3 d2':
            rows += list(convolution(idx, third_rank()))
            yield from divided(27, Q(4, 5))
        elif label == 'k2 m1 c<=1':
            yield from divided(27, Q(19, 10))
        elif label == 'k2 m1 c2':
            yield from divided(27, Q(17, 10))
        elif label == 'k2 m2 c<=1':
            yield from merged(idx, names, rows, obj, upper)
            rows = rows+last
            yield from divided(27, Q(3, 2))
        elif label == 'k2 m2 d0 s4':
            yield from divided(27, Q(99, 100))
        else:
            yield branch('', [])


def obstruction(names, b, ranks):
    """The minimum over each group of tensor ranks, with ell <= 155."""
    for q in range(18, 29):
        v = min(envelope(q, 10, b, s, 155) for s in ranks)
        if v:
            yield {0: R*C(R, q)-C(R, q+1)-v, names.index(2): C(R, q),
                   names.index((2, q, 2)): -1}


def rectangle_cases():
    for m, k in [(3, 1), (3, 2), (2, 2)]:
        n, g, o = common(R)
        g.extend([{0: -2*k, n.index(5): 1}, {0: 2*k, n.index(5): -1},
                  {0: -m, n.index(3): 1}])
        if k == 2:
            g.append({0: m, n.index(3): -1})
        third_column(n, g, R, k)
        g.append(exchange(n, R, o))
        if m == k == 2:
            g.append(exchange(n, R, o, [(11, 6), (14, 1), (14, 1), (12, 1)]))
        label = f'k{k} m{m} rectangle'
        if k == 1:
            yield label+' large', n, g+[{n.index(4): 1, 0: -156}], o, {}
            groups = [(8, (1, 2, 3, 4, 5, 6, 7, 8))]
        else:
            groups = [(8, (1, 2, 4, 5)), (8, (6, 7, 8))]
            if m == 3:
                groups.append((8, (3,)))
            else:
                groups += [(7, (1, 2, 3, 4)), (7, (5, 6, 7))]
        for b, ranks in groups:
            tag = label+' '+str(b)+' '+''.join(map(str, ranks))
            yield tag, n, g+list(obstruction(n, b, ranks)), o, {}


def systems():
    yield from rectangle_cases()
    seven = eight = None
    for tag, n, g, o, u in base():
        if tag.startswith(('k2 m3 ', 'k2 m2 ', 'k1 m>=3')):
            if eight is None:
                eight = list(traces(n, o, (10,)*8+(14, 14, 12)))
                seven = list(traces(n, o, (10,)*7+(14, 14, 12)))
                original = n, o
            check((n, o) == original, 'shared trace coordinates')
            if tag.startswith('k2 '):
                large = g+[{n.index(4): 1, 0: -156}]
                if tag == 'k2 m2 rest low0':
                    for part, extra in zip(('low', 'high'), S(n, 26, Q(11, 10), 0)):
                        yield tag+' large '+part, n, large+extra, o, u
                else:
                    yield tag+' large', n, large, o, u
            if tag.startswith('k2 m2 '):
                h = g+seven+list(obstruction(n, 8, (3,)))
                yield tag+' rank3', n, h, o, u
            g = g+eight
            if tag == 'k2 m2 rest low0':
                for part, extra in zip(('low', 'high'), S(n, 26, Q(1), 0)):
                    yield tag+' '+part, n, g+extra, o, u
                continue
        if tag == 'k1 line t2 low a0 n=r ell>=146':
            g = g+list(traces(n, o, (11,)*5+(14, 14, 12)))
        yield tag, n, g, o, u


def verify():
    records = json.loads(lzma.decompress(base64.b85decode(
        b''.join(CERTIFICATE.read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems():
        ncols, nrows, weights, additions = records.pop(label)
        check((len(names), len(rows)) == (ncols, nrows), label)
        dual = [0]*nrows
        for i, w in weights:
            check(type(i) is int and 0 <= i < nrows and not dual[i], 'row index')
            dual[i] = w
        for w, e, triples in additions:
            rows.append(interpolation(R, e, tuple(map(tuple, triples))))
            dual.append(w)
        objective, scaled, scale, used = _integer_rows(names, rows, obj, R)
        value = _integer_bound(names, R, scaled, objective, scale, used, dual,
                               {2: R}, upper, integer=True)
        check(value > 2**R, (label, value))
        values.append((value, label))
    check(not records and len(values) == 82, 'certificate count')
    least, label = min(values)
    for k in ('k0','k1','k2'):
        block = [(v,l) for v,l in values if l.startswith(k)]
        print(k, len(block), min(block)[0]*10**6//2**R)
    print('Rank', R, 'small-middle certificates outside the exceptional branch', len(values),
          'minimum', label, least, 'floor ppm', 10**6*least//2**R)


if __name__ == '__main__':
    verify()
