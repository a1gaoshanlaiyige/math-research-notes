"""Check the rank-53 certificates for k <= 2, m+k >= 3. Standard library."""
import base64
import json
import lzma
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path

from dual_check import _integer_bound, _integer_rows
from finite49_check import cycles, interpolation, shadow, systems as previous
from hn53_check import R, S
from kernel49_check import C, active, double, multiple, offer, _rank
from coupled_check import rank_cone
from density_check import clear
from relaxation_check import add, check
from wide_check import exchange


CERTIFICATE = Path(__file__).with_name('finite53.cert')


def convolution(idx, profile):
    t = len(profile)-1
    for q in range(1, R+1):
        rank = sum(w*C(R-t, q-j) for j, w in enumerate(profile))
        yield {0: rank, idx[3, q, 2]: -1}


def third_rank():
    """Three independent pairs of forms with values in a fixed plane."""
    def matrix(j):
        for i in range(2):
            for v in combinations(range(6), j-1):
                row = []
                for m in range(3):
                    h = 2*m+i
                    for u in combinations(range(6), j):
                        item = 0
                        if h in u and u[:u.index(h)]+u[u.index(h)+1:] == v:
                            item = (-1)**u.index(h)
                        row.append(item)
                yield row
    ranks = [0]+[_rank(matrix(j)) for j in range(1, 7)]
    check(ranks == [0, 2, 12, 30, 35, 18, 3], 'third-column profile')
    return ranks


def systems():
    for label, names, rows, obj, upper in previous(R):
        if not label.startswith(('k0', 'k1 ', 'k2 ')) or label == 'k2 m0':
            continue
        idx = {x: i for i, x in enumerate(names)}
        if label == 'k2 m2 d1 s3 large':
            continue
        if label == 'k2 m2 d1 s3 small':
            old = shadow(R, idx, R//2)[0]
            check(rows[-len(old):] == old, 'old split')
            rows = rows[:-len(old)] + list(double(names))
            label = 'k2 m2 d1 s3'
        rank_cone(names, rows, R)
        rows.append(exchange(names, R, obj))
        if label.startswith('k2 m2 d'):
            rows.append(exchange(names, R, obj, [(11, 6), (14, 1), (14, 1), (12, 1)]))

        def branch(suffix, extra):
            return label+suffix, names, rows+list(extra), obj, upper

        def divided(j, cap, split=False):
            yield branch(' high', S(names, j, cap, 0)[1])
            for d0 in range(int(cap)+1):
                lo = S(names, j, cap, d0)[0]
                # The image contains an isotropic plane in the listed cases.
                t = {'k2 m1 c2': 2, 'k2 m2 d0 s<=3': 2,
                     'k2 m2 d1 s<=2': 3, 'k2 m2 d2': 4}.get(label)
                if d0 and t:
                    for q in range(d0, R-t+1):
                        lo.append(add(cycles(R, idx, 2, q, 4), {0: -d0*comb(R-t, q)}))
                tag = f' low a{d0}'
                if not split:
                    yield branch(tag, lo)
                    continue
                n, ell = idx[2], idx[4]
                yield branch(tag+' n>r', lo+[{n: 1, 0: -1}])
                yield branch(tag+' n=r ell<=139', lo+[{n: -1}, {ell: -1, 0: 139}])
                lo += [{n: -1}, {ell: 1, 0: -140}]
                if label == 'k2 m2 d1 s3':
                    # The remaining case uses edge53_check.py.
                    continue
                yield branch(tag+' n=r ell>=140', lo)

        if label == 'k0':
            yield branch(' m>=3', [{idx[3]: 1, 0: -3}])
        elif label == 'k1 line':
            yield branch(' t<=1', active(names, 2, 1, 1, 0, s=1))
            label += ' t2'
            rows.extend(active(names, 2, 1, 1, 1, s=1, exact=True))
            rows.extend(multiple(names, 2, 1))
            yield from divided(26, Q(1, 2), split=True)
        elif label == 'k2 m3 d0':
            yield branch(' s<=3', list(convolution(idx, [0, 3, 3]))+multiple(names, 2, 2))
            yield branch(' s4', offer(names)+multiple(names, 2, 1))
        elif label == 'k2 m3 d1':
            # Image dimension <= 2 or exactly 3.
            yield branch(' s<=2', convolution(idx, [0, 2, 8, 12, 3]))
            label += ' s3'
            rows.extend(convolution(idx, [0, 3, 10, 11, 3]))
            yield from divided(26, Q(3, 5))
        elif label == 'k2 m3 d2':
            yield branch('', convolution(idx, third_rank()))
        elif label == 'k2 m1 c<=1':
            yield from divided(26, Q(19, 10))
        elif label == 'k2 m1 c2':
            yield from divided(26, Q(17, 10))
        elif label in ('k2 m2 d0 s<=3', 'k2 m2 d1 s<=2', 'k2 m2 d2'):
            yield from divided(26, Q(11, 10))
        elif label == 'k2 m2 d0 s4':
            yield from divided(26, Q(9, 10))
        elif label == 'k2 m2 d1 s3':
            yield from divided(26, Q(9, 10), split=True)
        else:
            yield branch('', [])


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
    check(not records and len(values) == 37, 'certificate count')
    least, label = min(values)
    for k in ('k0','k1','k2'):
        block = [(v,l) for v,l in values if l.startswith(k)]
        print(k, len(block), min(block)[0]*10**6//2**R)
    print('Rank', R, 'k<=2, m+k>=3 certificates', len(values),
          'minimum', label, least, 'floor ppm', 10**6*least//2**R)


if __name__ == '__main__':
    verify()
