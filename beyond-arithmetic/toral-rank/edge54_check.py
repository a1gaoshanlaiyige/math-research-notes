"""Rank 54, m=k=c=2, delta=1, rho=3. No numerical solver needed."""
import base64
import json
import lzma
from math import comb as C
from pathlib import Path

from edge53_check import Edge
from finite49_check import cycles
from four51_check import replay
from hn54_check import Q, R, S
from kernel49_check import active, double
from relaxation_check import add, check
from transfer_check import third_column
from wide_check import blocked, common, exchange


CERTIFICATE = Path(__file__).with_name('edge54.cert')


def gen(r=54):
    n, g, o = common(r)
    g += [{0: -2, n.index(3): 1}, {0: 2, n.index(3): -1}, {0: 4, n.index(5): -1}, {0: -4, n.index(5): 1}]
    third_column(n, g, r, 2)
    g += active(n, 2, 2, 2, 1, s=3, exact=True) + list(double(n))
    g.append(exchange(n, r, o, [(11, 6), (14, 1), (14, 1), (12, 1)]))
    return (n, g, o)


def layers(n, g, r, lo=20, hi=38):
    """Normalize each layer dimension by C(r,q)."""
    n = n[:]
    g = g[:]
    idx = {z: i for i, z in enumerate(n)}
    h = r - 3
    M = lambda j: h * C(h, j) - C(h, j + 1)
    for q in range(lo, hi + 1):
        for i in range(3):
            for b in range(2):
                for key in ('x', 'k'):
                    name = (key, q, b, i)
                    idx[name] = len(n)
                    n.append(name)

    def f(q, b, i, key='x'):
        return {idx[key, q, b, i]: C(r, q)}
    for q in range(lo, hi + 1):
        for key, page in [('x', 3), ('k', 4)]:
            eq = cycles(r, idx, 2, q, page)
            for i in range(3):
                for b in range(2):
                    z = f(q, b, i, key)
                    eq = add(eq, z, 1, -1)
                    if key == 'x':
                        g.append(add(z, f(q, b, i, 'k'), 1, -1))
                    if key == 'k':
                        if b == 0 and i <= 1 and (q + 2 <= hi):
                            g.append(add(z, f(q + 2, 1, i + 1), 2 - i, -i - 1))
                        if b + i == 0 and q + 2 <= hi:
                            g.append(add(z, f(q + 2, 0, 2), 1, -1))
                        if b + i == 0 and q + 1 <= hi:
                            g.append(add(z, f(q + 1, 0, 1), 2, -1))
                    if q > lo:
                        a = q - b - i
                        g.append(add(f(q - 1, b, i, key), z, M(a), -M(a - 1)))
                        if i:
                            g.append(add(f(q - 1, b, i - 1, key), z, 3 - i, -i))
                        if b:
                            g.append(add(f(q - 1, 0, i, key), z, 1, -1))
            g.extend([eq, add(eq, {}, -1)])
        g.append(add({0: C(h, q - 2)}, add(f(q, 0, 0), f(q, 0, 0, 'k'), 1, -1), 1, -1))
    return (n, g)


def exactbase():
    n, g, o = gen()
    nn, gg = layers(n, g, 54)
    u = {name: {0: 54, n.index(2): 1} for name in nn[len(n):]}
    return (nn, gg, o, u)


def systems():
    n, g, o, u = exactbase()
    j, cap = (27, Q(9, 10))
    low, hi = S(n, j, cap, 0)
    yield ('high', n, g + hi, o, u)
    f = g + low
    yield ('nr', n, f + [{n.index(2): 1, 0: -1}], o, u)
    f += [{n.index(2): -1}]
    yield ('ell143', n, f + [{n.index(4): -1, 0: 143}], o, u)
    yield ('ell145', n, f + [{n.index(4): 1, 0: -145}], o, u)
    f += [{n.index(4): 1, 0: -144}, {n.index(4): -1, 0: 144}]
    for s in range(2, 8):
        yield (f'blocked{s}', n, f + list(blocked(n, R, 10, 7, [s])), o, u)
    row = exchange(n, R, o, [(10, 7), (14, 1), (14, 1), (12, 1)])
    yield ('10x7', n, f + [row], o, u)


def mixed():
    # A_27 receives the kernel on wedges with at most j external factors.
    r, q = 54, 27
    for k in range(7):
        d = 15-k
        lower = 0
        for a, b in ((k, d), (d, k)):
            M = N = B = 0
            for j in range(b+1):
                M += C(b, j)*C(r-b, q-j)
                B += C(b, j)*C(r-b, q+1-j)
                u = C(b, j)*C(r-b, q-1-j)
                lower = max(lower, (r-a)*M-B-d*u-144*N)
                N += u
        check(10*lower > 9*C(r, q), ('mixed bound', k))


def verify():
    mixed()
    data = json.loads(lzma.decompress(base64.b85decode(b''.join(CERTIFICATE.read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems():
        value = replay(R, names, rows, obj, upper, Edge(names, R), (), data.pop(label))
        check(value > 2**R, label)
        values.append((value, label))
        print(label, value*10**6//2**R)
    check(len(values) == 11 and not data, 'certificate count')
    print('Rank 54, 11 endpoint certificates. Minimum', min(values))


if __name__ == '__main__':
    verify()
