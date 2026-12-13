#!/usr/bin/env python3
"""Opposite-polarity examples: a direct counter and a prefix conversion."""
import argparse
import json
from sentence import AST, Failure, Rectangle, demo


def invert_charge(c):
    """Compile an (r,m) rectangle to r+1 blocks using one uncharged D.

    D in the input occurs exactly in the shared conjunction Delta. Replacing
    Delta by the indicated implication with a universal binder in POSITIVE
    position (existential under negation) suffices for all m comparisons.
    """
    g = AST(c.r+1)
    f = c.f
    rename = {v:g.var(i, f.nodes[v][1]) for i,block in enumerate(f.blocks)
              for v in block}
    u, v = g.var(c.r,"probe_u"), g.var(c.r,"probe_v")
    match = g.either(*(g.both(g.eq(u,rename[x]),g.eq(v,rename[y]))
                       for x,y in zip(c.X,c.Y)))
    check = g.imp(match, g.op("D",u,v))
    atoms = tuple(f.ids["D",x,y] for x,y in zip(c.X,c.Y))
    target = f.ids["and", *atoms]
    for k,(op,*args) in enumerate(f.nodes):
        if k == target:
            rename[k] = check
        elif op not in ("D","var"):
            rename[k] = g.op(op, *(rename[i] for i in args))
    return g.export(rename[c.root])


class EvenWeight:
    """A single exists-forall sentence with one POSITIVE shift.

    Spectrum: B has even binary digit sum. Each visible column stores the two
    radix-B digits of z, parity so far, the bit lost by halving and the carry
    into the high digit in z=2*z_next+bit. All quantifiers range over N.
    """

    def __init__(self):
        self.r, self.m = 2, 0
        self.f = f = AST(2)
        self.failures = []
        self.U, self.C, self.H, self.lo, self.hi, self.parity, self.bit, self.carry = [
            f.var(0, s) for s in ("U","C","H","lo","hi","parity","bit","carry")]
        self.X, self.Y = f.var(1,"X"), f.var(1,"Y")
        self.main = f.both(f.pow(self.U), f.lt(f.one, self.U),
                           f.eq(self.C,f.add(self.U,self.H)),
                           *(f.lt(a,self.U) for a in f.blocks[0] if a not in (self.C,self.U)))
        # Marker. Recognize h>p, V(h-p)>p without assuming a difference exists.
        g = Failure(self,"marker-domain")
        p = g.point()
        h = g.cut(self.C,p)
        self.marker0 = f.imp(f.both(*g.guards[0]),f.lt(p,h))
        g = Failure(self,"marker-val")
        p = g.point()
        w = g.diff(g.cut(self.C,p),p)
        z = g.fresh(("val",w))
        g.guard(f.V(w,z))
        self.marker1 = f.imp(f.both(*g.guards[0]),f.lt(p,z))

        g = Failure(self,"cell")
        p = g.point()
        q = g.plus(p)
        lo,hi,par,bit,carry = [g.digit(a,p) for a in
                               (self.lo,self.hi,self.parity,self.bit,self.carry)]
        zero = f.both(f.eq(lo,f.zero),f.eq(hi,f.zero))
        ok = f.both(
            *(f.either(f.eq(v,f.zero), f.eq(v,p)) for v in (par,bit,carry)),
            f.imp(f.eq(p,f.one),f.both(f.eq(lo,f.zero),f.eq(hi,p),f.eq(par,f.zero))),
            f.iff(f.eq(q,self.U),zero),
            f.imp(zero,f.both(f.eq(par,f.zero),f.eq(bit,f.zero),f.eq(carry,f.zero))))
        self.cell = f.imp(f.both(*g.guards[0]),ok)

        g = Failure(self,"edge")
        p = g.point()
        q = g.plus(p)
        g.guard(f.lt(q,self.U))
        lo, hi, par, bit, carry = [g.digit(a,p) for a in
                                   (self.lo,self.hi,self.parity,self.bit,self.carry)]
        next_lo, next_hi, next_par = [g.digit(a,q) for a in
                                      (self.lo,self.hi,self.parity)]
        # X_low = lo + (carry ? q : 0) - bit; X_high = hi - carry.
        # Here bit and carry are already scaled by p. Nonnegativity first.
        c_hi = f.eq(carry,p)
        jump = g.fresh(("carry",carry,p,q))
        g.guard(f.either(f.both(c_hi,f.eq(jump,q)),f.both(f.neg(c_hi),f.eq(jump,f.zero))))
        low_plus = f.add(lo,jump)
        nexteven = f.iff(f.eq(par,p), f.eq(bit,p))
        predicates = f.both(f.le(bit,low_plus), f.le(carry,hi),
                            f.iff(nexteven, f.eq(next_par,f.zero)))
        guard = f.both(*g.guards[0])
        self.edge = f.imp(guard, predicates)
        choose = f.either(
            f.both(f.eq(f.add(self.X,bit),low_plus),f.eq(self.Y,f.add(next_lo,next_lo))),
            f.both(f.eq(f.add(self.X,carry),hi),f.eq(self.Y,f.add(next_hi,next_hi))))
        self.transfers = [(low_plus,bit,next_lo),(hi,carry,next_hi)]
        self.shift = f.imp(f.both(guard,choose),f.op("D",self.X,self.Y))
        self.root = f.both(self.main,self.marker0,self.marker1,self.cell,self.edge,self.shift)

    def export(self):
        return self.f.export(self.root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--promote",type=int,nargs=3,metavar=("R","M","C"),
                        help="instead convert a rectangle to R+1 blocks")
    a = parser.parse_args()
    if a.promote:
        doc = invert_charge(Rectangle(*a.promote,demo()))
    else:
        doc = EvenWeight().export()
    print(json.dumps(doc,separators=(",",":")))
