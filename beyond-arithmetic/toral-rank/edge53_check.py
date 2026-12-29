"""Endpoint constraints on the last small-middle branch at rank 53."""
import base64
import json
import lzma
from pathlib import Path
from math import comb
from fractions import Fraction

from four51_check import replay
from hn53_check import S
from kernel49_check import active, double
from transfer_check import third_column
from wide_check import blocked, check, common, exchange


def one():
    # A_26 receives the kernel on wedges with at most j external factors.
    r, q = 53, 26
    for k in range(7):
        d = 14-k
        lower = 0
        for a, b in ((k, d), (d, k)):
            M = N = B = 0
            for j in range(b+1):
                M += comb(b, j)*comb(r-b, q-j)
                B += comb(b, j)*comb(r-b, q+1-j)
                u = comb(b, j)*comb(r-b, q-1-j)
                lower = max(lower, (r-a)*M-B-d*u-142*N)
                N += u
        check(10*lower > 9*comb(r, q), ('mixed bound', k))


def cases():
    r = 53
    n, g, o = common(r)
    g += [{0: -2, n.index(3): 1}, {0: 2, n.index(3): -1},
          {0: 4, n.index(5): -1}, {0: -4, n.index(5): 1}]
    third_column(n, g, r, 2)
    g += active(n, 2, 2, 2, 1, s=3, exact=True)+list(double(n))
    g.append(exchange(n, r, o, [(11, 6), (14, 1), (14, 1), (12, 1)]))
    g += S(n, 26, Fraction(9, 10), 0)[0]+[{n.index(2): -1}, {n.index(4): 1, 0: -140}]
    yield 'ell140', n, g+[{n.index(4): -1, 0: 140}], o, {}
    yield 'ell143+', n, g+[{n.index(4): 1, 0: -143}], o, {}
    for s in range(2, 8):
        yield f's{s}', n, g+list(blocked(n, r, 11, 7, [s], 7 if s in (5, 6) else 4)), o, {}


from four51_check import Four
from flag_check import add, contraction_sum
from middle73_check import slots
from transfer_check import clear

LENGTHS = (10,)*6+(9, 14, 14, 12)


class Edge(Four):
    def trace(self, obj, bounds, choices):
        check(len(choices) == len(list(slots(self.r, bounds))), 'number of support terms')
        row = exchange(self.names, self.r, obj, [])
        row = add(row, contraction_sum(self.names, self.r), 1, -200*len(bounds))
        for i, (d, p, q) in zip(choices, slots(self.r, bounds)):
            check(type(i) is int and (i == 0 or 4-p <= i <= q), 'support index')
            row = add(row, self.cost(d, p, q, i), 1, 200)
        return clear(row)


def finish():
    _, n, g, o, _ = next(cases())
    for ell in (141, 142):
        h = g[:-1]+[{n.index(4): 1, 0: -ell}, {n.index(4): -1, 0: ell}]
        h.append(exchange(n, 53, o, [(d, 1) for d in LENGTHS]))
        yield str(ell), n, h, o, {}


def verify():
    path = Path(__file__).with_name('edge53.cert')
    data = json.loads(lzma.decompress(base64.b85decode(b''.join(path.read_bytes().split()))))
    one()
    results = []
    for group, lengths in ((cases(), ()), (finish(), LENGTHS)):
        for label, n, g, obj, upper in group:
            record = data.pop(label)
            if not lengths:
                check(all(e for _, e, _ in record[3]), 'only transfer nodes')
            value = replay(53, n, g, obj, upper, Edge(n, 53), lengths, record)
            check(value > 2**53, label)
            results.append((value, label))
            print(label, value*10**6//2**53)
    check(len(results) == 10 and not data, 'branch count')
    print('Rank 53, 10 endpoint certificates. Minimum', min(results))
    return results


if __name__ == '__main__':
    verify()
