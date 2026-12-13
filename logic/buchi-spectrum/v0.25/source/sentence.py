#!/usr/bin/env python3
"""Compile a finite rectangle problem to a SINGLE fixed Büchi sentence.

The output does not depend on the input base.  All quantifiers are over N.
The only matrix constructors are 0,1,+,=,<=,V,D,and,or,not.  See MANUAL.md.
'Probes' are deterministic witness recipes for testing; none is an AST node.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from itertools import combinations


@dataclass(frozen=True)
class Tiles:
    size: int
    horizontal: tuple
    vertical: tuple
    left: tuple
    right: tuple
    top: tuple
    bottom: tuple

    def __post_init__(self):
        if type(self.size) is not int or self.size < 1:
            raise ValueError("a positive number of tiles required")
        for pairs in [self.horizontal, self.vertical]:
            for x, y in pairs:
                self._check(x)
                self._check(y)
        for group in [self.left, self.right, self.top, self.bottom]:
            for x in group:
                self._check(x)

    def _check(self, x):
        if type(x) is not int or not 0 <= x < self.size:
            raise ValueError("unknown tile")


def demo(even=False):
    # Two rows. In the top row bits alternate starting with 0, in the bottom
    # row they are the complement.  If even, the right edge checks parity.
    return Tiles(4, ((0,1),(1,0),(2,3),(3,2)), ((0,3),(1,2)),
                 (0,3), (1,2) if even else (0,1,2,3), (0,1), (2,3))


def val(a, b):
    if a == 0:
        return 0
    p = 1
    while a % b == 0:
        p *= b
        a //= b
    return p


class AST:
    """Topologically ordered hash-consed nodes; indices are internal IDs."""

    def __init__(self, r):
        self.blocks = [[] for _ in range(r)]
        self.nodes = []
        self.ids = {}
        self.zero = self.op("0")
        self.one = self.op("1")

    def op(self, kind, *args):
        key = (kind, *args)
        if key not in self.ids:
            self.ids[key] = len(self.nodes)
            self.nodes.append(key)
        return self.ids[key]

    def var(self, i, name):
        v = self.op("var", name)
        if any(v in group for group in self.blocks):
            raise ValueError("duplicate name: " + name)
        self.blocks[i].append(v)
        return v

    def const(self, n):
        if n == 0:
            return self.zero
        if n == 1:
            return self.one
        half = self.const(n // 2)
        v = self.add(half, half)
        return self.add(v, self.one) if n % 2 else v

    def add(self, x, y):
        return self.op("+", x, y)

    def eq(self, x, y):
        return self.op("=", x, y)

    def neg(self, a):
        return self.op("not", a)

    def le(self, x, y):
        return self.op("<=", x, y)

    def lt(self, x, y):
        return self.neg(self.le(y, x))

    def V(self, x, y):
        return self.op("V", x, y)

    def pow(self, p):
        return self.both(self.lt(self.zero, p), self.V(p, p))

    def both(self, *xs):
        return self.op("and", *xs) if xs else self.eq(self.zero, self.zero)

    def either(self, *xs):
        return self.op("or", *xs) if xs else self.neg(self.both())

    def one_of(self, xs):
        return self.both(self.either(*xs), *(
            self.neg(self.both(x, y)) for x, y in combinations(xs, 2)))

    def iff(self, a, b):
        return self.either(self.both(a, b), self.both(self.neg(a), self.neg(b)))

    def imp(self, a, b):
        return self.either(self.neg(a), b)

    def export(self, root):
        # Strip any unused expression built by a helper. Quantified variables
        # are retained, including dummies, even when absent from the matrix.
        needed = {v for group in self.blocks for v in group} | {root}
        for i in reversed(range(len(self.nodes))):
            op, *args = self.nodes[i]
            if i in needed and op != "var":
                needed.update(args)
        remap = dict(zip(sorted(needed), range(len(needed))))
        result = []
        for i in sorted(needed):
            op, *args = self.nodes[i]
            result.append([op, *args] if op == "var" else [op, *map(remap.get, args)])
        return {"prefix": [["exists" if j % 2 == 0 else "forall",
                            [remap[v] for v in group]]
                           for j, group in enumerate(self.blocks)],
                "nodes": result, "root": remap[root]}


class Failure:
    """One bad-event disjunct. Actual quantification is reversed by NOT.
    The guards are read as g0 and not(g1 and not(g2 ...)).
    """
    def __init__(self, c, label):
        self.c, self.f, self.label = c, c.f, label
        self.index = len(c.failures)
        c.failures.append(self)
        self.nvars = 0
        self.guards = [[]]
        self.probes = [[]]
        self.pairs = [(self.f.zero, self.f.zero)] * c.m
        self.local = {}

    def descend(self):
        self.guards.append([])
        self.probes.append([])
        # Never retain inner dependent definitions in an outer block.
        self.local = {}

    def guard(self, *xs):
        self.guards[-1].extend(xs)

    def fresh(self, recipe):
        self.nvars += 1
        v = self.f.var(len(self.guards), "g%d_%d" % (self.index, self.nvars))
        self.probes[-1].append((v, recipe))
        return v

    def diff(self, a, b):
        f = self.f
        d = self.fresh(("diff", a, b))
        self.guard(f.eq(a, f.add(b, d)))
        return d

    def cut(self, a, p):
        if ("cut", a, p) not in self.local:
            f = self.f
            h = self.fresh(("cut", a, p))
            l = self.fresh(("diff", a, h))
            v = self.fresh(("val", h))
            self.guard(f.eq(a, f.add(h, l)), f.lt(l, p), f.V(h, v),
                       f.either(f.eq(h, f.zero), f.le(p, v)))
            self.local["cut", a, p] = h
        return self.local["cut", a, p]

    def point(self, head=None, lo=None, hi=None):
        f = self.f
        p = self.fresh(("point", head, lo, hi))
        self.guard(f.pow(p), f.lt(p, self.c.U))
        if head is not None:
            self.guard(self.has(head, p))
        if lo is not None:
            self.guard(f.le(lo, p), f.lt(p, hi))
        return p

    def plus(self, p):
        if ("plus", p) not in self.local:
            w = self.diff(self.cut(self.c.C, p), p)
            v = self.fresh(("val", w))
            self.guard(self.f.V(w, v), self.f.lt(p, v))
            self.local["plus", p] = v
        return self.local["plus", p]

    def digit(self, a, p):
        if ("digit", a, p) not in self.local:
            self.local["digit", a, p] = self.diff(self.cut(a, p), self.cut(a, self.plus(p)))
        return self.local["digit", a, p]

    def has(self, a, p):
        return self.f.eq(self.digit(a, p), p)

    def interval(self, a, p, q):
        return self.diff(self.cut(a, p), self.cut(a, q))

    def nxt(self, i, p):
        if ("nxt", i, p) not in self.local:
            f = self.f
            w = self.diff(self.cut(self.c.H[i], p), p)
            q = self.fresh(("nxt", w, self.c.U))
            self.guard(f.either(f.both(f.eq(w, f.zero), f.eq(q, self.c.U)),
                                f.both(f.lt(f.zero, w), f.V(w, q))), f.lt(p, q))
            self.local["nxt", i, p] = q
        return self.local["nxt", i, p]

    def terminal_or_new(self, i, q):
        # At U do not ask for q^+, which would be beyond the fence.
        # T(H,q) detects membership by its valuation, also when q=U.
        f = self.f
        return f.either(f.eq(q, self.c.U), f.V(self.cut(self.c.H[i+1], q), q))

    def extremes(self, i, p, q):
        f, c = self.f, self.c
        if i == 0:
            a = [self.digit(track, p) for track in c.A]
            first = f.both(self.has(c.J[0], p), *(f.eq(x, f.zero) for x in a))
            last = f.both(self.has(c.J[-1], p), *(
                f.eq(f.add(f.add(x, p), p), self.plus(p)) for x in a))
            return first, last
        w = self.interval(c.W[i], p, q)
        return f.eq(w, f.zero), f.eq(w, self.interval(c.H[i-1], p, q))

    def same(self, i, p, q):
        """Require a matching address; descend once per positive level."""
        c, f = self.c, self.f
        while i > 0:
            self.descend()
            a = self.point(c.H[i-1], p, self.nxt(i, p))
            b = self.point(c.H[i-1], q, self.nxt(i, q))
            self.guard(f.neg(f.iff(self.has(c.W[i], a), self.has(c.W[i], b))))
            p, q = a, b
            i -= 1
        self.pairs = [(self.digit(track, p), self.digit(track, q)) for track in c.A]
        self.guard(f.either(*(f.both(self.has(j, p), self.has(j, q)) for j in c.J)),
                   *(f.eq(z, f.zero) for z in c.R))

    def bad_step(self, i, p, q):
        f, c = self.f, self.c
        if i == 0:
            carry = f.both()
            for k, a in enumerate(c.A):
                x, y = self.digit(a, p), self.digit(a, q)
                full = f.eq(f.add(f.add(x, p), p), self.plus(p))
                want = self.fresh(("expect", x, p, carry, full))
                self.guard(f.either(
                    f.both(f.neg(carry), f.eq(want, x)),
                    f.both(carry, full, f.eq(want, f.zero)),
                    f.both(carry, f.neg(full), f.eq(want, f.add(x, p)))))
                self.pairs[k] = (want, y)
                carry = f.both(carry, full)
            batch = f.either(*(f.both(self.has(a, p), self.has(b, q),
                                carry if t == s+1 else f.neg(carry))
                               for s, a in enumerate(c.J)
                               for t, b in enumerate(c.J) if t in (s,s+1)))
            self.guard(f.neg(f.both(batch, *(f.eq(z, f.zero) for z in c.R))))
        else:
            u = self.point(c.H[i-1], p, q)
            v = self.point(c.H[i-1], q, self.nxt(i, q))
            carry = f.eq(self.interval(c.W[i], p, u), self.interval(c.H[i-1], p, u))
            desired = f.neg(f.iff(self.has(c.W[i], u), carry))
            self.guard(f.neg(f.iff(desired, self.has(c.W[i], v))))
            self.same(i-1, u, v)

    def finish(self):
        f, c = self.f, self.c
        test = f.both(*self.guards[-1])
        for level in reversed(self.guards[:-1]):
            test = f.both(*level, f.neg(test))
        aux = []
        for (u, v), x, y, z in zip(self.pairs, c.X, c.Y, c.R):
            aux += [f.lt(f.add(z, f.one), c.beta), f.either(
                f.eq(f.add(u, x), f.add(f.add(v, y), z)),
                f.eq(f.add(v, x), f.add(f.add(u, y), z)))]
        definitions = f.both(*aux)
        self.test, self.definitions = test, definitions
        payload = f.both(definitions, test) if c.r % 2 == 0 else f.imp(definitions, test)
        return f.both(f.eq(c.sigma, f.const(self.index)), payload)


class Rectangle:
    def __init__(self, r, m, c, tiles):
        if any(type(x) is not int or x < 1 for x in (r, m, c)) or r < 2:
            raise ValueError("r>=2, m,c>=1 required")
        self.r, self.m, self.c, self.t, self.tiles = r, m, c, r-2, tiles
        self.f = f = AST(r)
        self.failures = []
        def outer(x):
            return f.var(0, x)
        self.U, self.C = outer("U"), outer("C")
        self.w, self.beta = outer("w"), outer("beta")
        self.H = [outer("H%d" % i) for i in range(r)]
        self.W = [None] + [outer("W%d" % i) for i in range(1, r-1)]
        self.J = [outer("J%d" % i) for i in range(c)]
        self.A = [outer("A%d" % i) for i in range(m)]
        self.T = [outer("T%d" % i) for i in range(tiles.size)]
        self.sigma = f.var(1, "selector")
        self.X, self.Y, self.R = [
            [f.var(r-1, letter + str(i)) for i in range(m)] for letter in "XYR"]
        bits = self.H + self.W[1:] + self.J + self.T
        self.main = f.both(
            f.pow(self.U), f.lt(f.one, self.U), f.eq(self.C, f.add(self.H[0], self.U)),
            f.eq(self.C, f.add(self.w, f.one)), f.V(self.w, self.beta),
            f.le(f.const(3), self.beta), *(f.lt(x, self.U) for x in bits + self.A),
            *(f.V(x, f.one) for x in self.H))
        # T(C,U)=U is already in main: C=H0+U and H0<U.
        g = Failure(self, "bad-marker")
        p = g.point()
        h = g.cut(self.C, p)
        z = g.fresh(("diff", h, p))
        v = g.fresh(("val", z))
        g.guard(f.either(f.le(h, p), f.both(f.eq(h, f.add(p, z)), f.V(z, v), f.le(v, p))))

        g = Failure(self, "bad-tracks")
        p = g.point()
        layout = []
        for a in bits:
            x = g.digit(a, p)
            layout.append(f.either(f.eq(x, f.zero), f.eq(x, p)))
        for i in range(1, r):
            layout.append(f.imp(g.has(self.H[i], p), g.has(self.H[i-1], p)))
            if i < r-1:
                layout.append(f.imp(g.has(self.W[i], p), g.has(self.H[i-1], p)))
        layout += [f.lt(f.add(g.digit(a, p), p), g.plus(p)) for a in self.A]
        layout.append(f.one_of([g.has(a, p) for a in self.J]))
        present = [g.has(a, p) for a in self.T]
        layout.append(f.iff(g.has(self.H[self.t], p), f.either(*present)))
        layout.append(f.imp(f.either(*present), f.one_of(present)))
        g.guard(f.neg(f.both(*layout)))

        for i in range(self.t+1):
            g = Failure(self, "endpoints-%d" % i)
            p = g.point(self.H[i])
            q = g.nxt(i, p)
            first = g.has(self.H[i+1], p)
            last = g.terminal_or_new(i, q)
            zero, maximum = g.extremes(i, p, q)
            # Also check that an interior address never overflows.
            g.guard(f.either(f.both(first, f.neg(zero)), f.neg(f.iff(last, maximum))))

            g = Failure(self, "step-%d" % i)
            p = g.point(self.H[i])
            q = g.nxt(i, p)
            g.guard(f.lt(q, self.U), f.neg(g.terminal_or_new(i, q)))
            g.bad_step(i, p, q)

        i, R = self.t, self.H[self.t+1]
        g = Failure(self, "edges")
        p = g.point(self.H[i])
        q = g.nxt(i, p)
        on_top = f.eq(g.interval(R, g.plus(f.one), g.plus(p)), f.zero)
        on_bottom = f.eq(g.interval(R, g.plus(p), self.U), f.zero)
        g.guard(f.either(*(f.both(side, f.neg(f.either(*(
            g.has(self.T[a], p) for a in allowed)))) for side, allowed in (
                (g.has(R, p), tiles.left), (g.terminal_or_new(i, q), tiles.right),
                (on_top, tiles.top), (on_bottom, tiles.bottom)))))

        def forbidden(g, p, q, allow):
            return f.neg(f.either(*(f.both(g.has(self.T[a], p), g.has(self.T[b], q))
                                    for a, b in allow)))
        g = Failure(self, "horizontal")
        p = g.point(self.H[i])
        q = g.nxt(i, p)
        g.guard(f.lt(q, self.U), f.neg(g.terminal_or_new(i, q)),
                forbidden(g, p, q, tiles.horizontal))

        g = Failure(self, "vertical")
        p = g.point(self.H[i])
        q = g.point(self.H[i])
        g.guard(f.lt(p, q), f.pow(g.interval(R, g.plus(p), g.plus(q))),
                forbidden(g, p, q, tiles.vertical))
        g.same(i, p, q)

        delta = f.both(*(f.op("D", x, y) for x, y in zip(self.X, self.Y)))
        choice = f.either(*(g.finish() for g in self.failures))
        bad = f.both(delta, choice) if r % 2 == 0 else f.imp(delta, choice)
        self.root = f.both(self.main, f.neg(bad))

    def export(self):
        return self.f.export(self.root)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("r", type=int, help="number of prenex blocks (>=2)")
    p.add_argument("m", type=int, help="number of D atoms (>=1)")
    p.add_argument("c", type=int, help="batch count (>=1)")
    demo_group = p.add_mutually_exclusive_group()
    demo_group.add_argument("--even", action="store_true",
                            help="two rows whose width must be even")
    demo_group.add_argument("--tiles", help="custom tiling problem in JSON")
    args = p.parse_args()
    if args.tiles:
        with open(args.tiles, encoding="utf-8") as f:
            tiles = Tiles(**json.load(f))
    else:
        tiles = demo(args.even)
    print(json.dumps(Rectangle(args.r, args.m, args.c, tiles).export(),
                     separators=(",", ":")))


if __name__ == "__main__":
    main()
