"""The exceptional m=k=2 case at independent rank 55."""
import base64
import json
import lzma
from pathlib import Path

from edge54_check import gen, layers, exchange, Q
from finite54_check import Edge, slots
from four51_check import replay
from hn55_check import R, S
from prefix55_check import prefix, check


def traces(n, o, d=10, b=8):
    lengths = (d,)*b+(14, 14, 12)
    fiber = Edge(n, R)
    yield exchange(n, R, o, [(i, 1) for i in lengths])
    for i, j, plus in [(24, 24, 1), (25, 24, 0), (24, 23, 0)]:
        def choice(a, p, q):
            w = (i if p == 2 else j)+(plus if a > d else 0)
            return w if q >= w else 0
        yield fiber.trace(o, lengths, [choice(*t) for t in slots(R, lengths)])


def systems():
    names, rows, o = gen(R)
    n, g = layers(names, rows, R, 18, 40)
    u = {z: {0: R, n.index(2): 1} for z in n[len(names):]}
    low, high = S(n, 27, Q(97, 100), 0)
    yield 'high', n, g+high, o, u
    g = g+low
    yield 'large', n, g+[{n.index(4): 1, 0: -156}], o, u
    g += [{n.index(4): -1, 0: 155}]
    for s in [3, 1, 2, 4, 5, 6, 7, 8]:
        yield 'support'+str(s), n, g+list(prefix(n, 10, 8, s, 155)), o, u
    yield '10x8', n, g+list(traces(n, o)), o, u


CERTIFICATE = Path(__file__).with_name('edge55.cert')


def verify():
    data = json.loads(lzma.decompress(base64.b85decode(b''.join(CERTIFICATE.read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems():
        value = replay(R, names, rows, obj, upper, None, (), data.pop(label))
        check(value > 2**R, label)
        values.append((value, label))
        print(label, value*10**6//2**R)
    check(len(values) == 11 and not data, 'certificate count')
    print('Rank 55, 11 endpoint certificates. Minimum', min(values))


if __name__ == '__main__':
    verify()
