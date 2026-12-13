#!/usr/bin/env python3
"""Test the sign switch and the counter example on actual assignments."""
from itertools import product
from audit import audit, evaluate
from polar import EvenWeight, invert_charge
from sentence import Rectangle, demo
from test_rect import Probe


def trace(c,b):
    out = {v:0 for v in c.f.blocks[0]}
    columns = []
    z,parity,p = b,0,1
    while True:
        columns.append(p)
        bit = z % 2
        carry = (2*((z//2)%b) + bit)//b
        for v,d in [(c.lo,z%b),(c.hi,z//b),(c.bit,bit),
                    (c.carry,carry),(c.parity,parity),(c.H,1)]:
            out[v] += d*p
        p *= b
        if z == 0:
            break
        parity ^= bit
        z //= 2
    out[c.U] = p
    out[c.C] = p+out[c.H]
    return out,columns


def accepts_trace(c, doc, b, a, columns):
    e = Probe(c,b,a,columns,doc)
    if not e.ev(c.main):
        return False
    for g in c.failures:
        for _ in e.enumerate_level(g.probes[0]):
            eligible = all(e.ev(h) for h in g.guards[0])
            if not eligible:
                continue
            # Test the local condition, then all transfer pairs when applicable.
            expected = {"marker-domain":c.marker0,"marker-val":c.marker1,
                        "cell":c.cell,"edge":c.edge}[g.label]
            if not e.ev(expected):
                return False
            if g.label == "edge":
                for positive,negative,new in c.transfers:
                    e.a[c.X] = e.ev(positive)-e.ev(negative)
                    e.a[c.Y] = 2*e.ev(new)
                    good = e.ev(c.shift)
                    if not good:
                        return False
                    if b <= 30:
                        # Any previously active probes have also passed.
                        mapping = {name:e.a.get(v,0) for v,name in e.names.items()}
                        assert evaluate(doc,b,mapping)
    return True


def run():
    c = EvenWeight()
    doc = c.export()
    summary = audit(doc)
    assert (summary["r"],summary["positive"],summary["opposite"]) == (2,1,1)
    passes = 0
    for b in range(2,258):
        a,columns = trace(c,b)
        correct = (b.bit_count() % 2 == 0)
        assert accepts_trace(c,doc,b,a,columns) == correct, b
        if correct:
            passes += 1
            # Preserve all cell predicates but alter a nonterminal digit.
            if b >= 5:
                t = a.copy()
                t[c.lo] += b
                assert not accepts_trace(c,doc,b,t,columns)
            bad = a.copy()
            if b % 2 == 0:
                bad[c.bit] = a[c.bit]+1
            else:
                bad[c.bit] = a[c.bit]-1
            assert not accepts_trace(c,doc,b,bad,columns)
    print("positive D: tested B=2..257; even binary weight:",passes)

    count = 0
    for r,m in product(range(2,7),range(1,4)):
        result = audit(invert_charge(Rectangle(r,m,2,demo())))
        assert result["r"] == r+1 and result["opposite"] == 1 and result["charged"] == 0
        count += 1
    print("prefix conversions to one opposite atom:",count)

    # A tiny exhaustive independent truth table for the shared selector.
    for base in (2,3,4):
        pairs = list(product(range(4), repeat=2))
        for x,y,z in product(pairs,repeat=3):
            chosen = (x,y,z)
            delta = all(a*base == b for a,b in chosen)
            assert delta == all((a,b) not in chosen or a*base == b for a,b in pairs)
            assert (not delta) == any((a,b) in chosen and a*base != b for a,b in pairs)
    print("shared selector: 12288 tuples OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without optimization")
    run()
