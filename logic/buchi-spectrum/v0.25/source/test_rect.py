#!/usr/bin/env python3
"""Exercise compiled error challenges, including both quantifier parities.

On small finite tables: enumerate candidate powers and child pointers,
construct the unique auxiliaries, replay their defining equations from the
actual matrix, and compare with direct answers. This is a finite diagnostic,
not quantifier elimination for arbitrary input sentences.
"""
import copy
import json
from itertools import product
from collections import Counter
from functools import lru_cache
from sentence import Rectangle, Tiles, demo, val as uncached_val
from audit import audit, evaluate

val = lru_cache(maxsize=8192)(uncached_val)
stats = Counter()
def height(base, compiler):
    w = compiler.c * (base-1)**compiler.m
    out = [w]
    for _ in range(compiler.t):
        if w > 100:
            raise ValueError("test instance too large")
        w = 2**w
        out.append(w)
    return out


def encode(c, b, rows):
    """Pack one proposed tiling.  Coordinates are generated hierarchically."""
    N = height(b, c)
    assert b >= 3 and rows and all(len(row) == N[-1] for row in rows)
    a = {v:0 for v in c.f.blocks[0]}
    powers = []
    u = 1
    def emit(level, address, tile):
        nonlocal u
        a[c.H[level]] += u
        if level:
            for i in range(N[level-1]):
                if address >> i & 1:
                    a[c.W[level]] += u
                emit(level-1, i, tile)
        else:
            powers.append(u)
            for track in c.A:
                address, dig = divmod(address, b-1)
                a[track] += dig*u
            a[c.J[address]] += u
            u *= b
    for row in rows:
        a[c.H[-1]] += u
        for index, tile in enumerate(row):
            a[c.T[tile]] += u
            emit(c.t, index, tile)
    a[c.U] = u
    a[c.C] = a[c.H[0]] + u
    a[c.w] = a[c.C] - 1
    a[c.beta] = val(a[c.w], b)
    return a, powers


def good_rows(w):
    row = [i % 2 for i in range(w)]
    return [row, [3-t for t in row]]


def valid(tiles, rows):
    return (all(r[0] in tiles.left and r[-1] in tiles.right and
                all(pair in tiles.horizontal for pair in zip(r, r[1:])) for r in rows)
            and all(a in tiles.top for a in rows[0])
            and all(a in tiles.bottom for a in rows[-1])
            and all(pair in tiles.vertical for x,y in zip(rows, rows[1:])
                    for pair in zip(x,y)))


class Probe:
    def __init__(self, c, b, a, powers, doc):
        self.c, self.b, self.powers, self.doc = c, b, powers, doc
        self.nodes = c.f.nodes
        self.a = a.copy()
        self.points = {}
        self.names = {x:self.nodes[x][1] for block in c.f.blocks for x in block}

    def ev(self, k):
        op, *args = self.nodes[k]
        if op == "var":
            return self.a.get(k, 0)
        if op in ("0","1"):
            return int(op)
        if op == "not":
            return not self.ev(args[0])
        if op in ("and", "or"):
            return (all if op == "and" else any)(self.ev(x) for x in args)
        x, y = self.ev(args[0]), self.ev(args[1])
        if op == "V":
            return val(x, self.b) == y
        if op == "D":
            return self.b*x == y
        if op == "+":
            return x+y
        if op == "=":
            return x == y
        if op == "<=":
            return x <= y
        raise AssertionError(op)

    def enumerate_level(self, instructions, start=0):
        # Deterministic assignments. On invalid pointers a total default is
        # harmless: we always check the guards and never divide by zero.
        for j in range(start, len(instructions)):
            v, (op, *args) = instructions[j]
            if op == "point":
                head, lo, hi = args
                if head not in self.points:
                    self.points[head] = [p for p in self.powers
                        if head is None or (self.a[head]//p) % self.b == 1]
                lo, hi = (self.ev(lo), self.ev(hi)) if lo is not None else (1, self.a[self.c.U])
                for p in self.points[head]:
                    if lo <= p < hi:
                        self.a[v] = p
                        yield from self.enumerate_level(instructions, j+1)
                return
            x, *other = [self.ev(k) for k in args]
            if op == "cut":
                p = other[0]
                value = x // p * p if p else 0
            elif op == "diff":
                value = max(0, x - other[0])
            elif op == "val":
                value = val(x, self.b)
            elif op == "nxt":
                value = val(x, self.b) if x else other[0]
            elif op == "carry":
                p, q = other
                value = q if x == p else 0
            elif op == "expect":
                p, carry, full = other
                value = 0 if carry and full else x+p if carry else x
            else:
                raise AssertionError(op)
            self.a[v] = value
        yield None

    def residuals(self, g):
        for (a,b), x,y,z in zip(g.pairs, self.c.X, self.c.Y, self.c.R):
            d = abs(self.ev(a)-self.ev(b))
            self.a[x], self.a[z] = divmod(d, self.b-1)
            self.a[y] = self.b*self.a[x]
        assert self.ev(g.definitions)
        stats["remainder_tuples"] += 1

    def check_matrix(self, level, success):
        # g0 && !(g1 && !(...)); all earlier guards have been satisfied.
        expected = (not success) if level % 2 == 0 else success
        assert self.ev(self.c.root) == expected
        stats["matrix_tests"] += 1
        # Also interpret the fully exported JSON with the independent parser.
        if stats["matrix_tests"] % 97 == 1:
            names = {name:self.a.get(k,0) for k,name in self.names.items()}
            assert evaluate(self.doc, self.b, names) == expected
            stats["exported_assignments"] += 1

    def test(self, g, level=0):
        for _ in self.enumerate_level(g.probes[level]):
            stats["challenge_nodes"] += 1
            leaf = level+1 == len(g.guards)
            if leaf:
                self.residuals(g)
            ok = all(self.ev(a) for a in g.guards[level])
            if leaf:
                self.check_matrix(level, ok)
            if ok and (leaf or not self.test(g, level+1)):
                return True
        return False

    def reason(self):
        stats["tables"] += 1
        if not self.ev(self.c.main):
            return "outer"
        for g in self.c.failures:
            self.a[self.c.sigma] = g.index
            if self.test(g):
                return g.label
        return "ok"


def compile_checked(r, m, c, tiles):
    compiler = Rectangle(r, m, c, tiles)
    doc = json.loads(json.dumps(compiler.export()))
    report = audit(doc)
    assert report["r"] == r
    assert report["charged"] == m and report["opposite"] == 0
    stats["compiled"] += 1
    return compiler, doc


def checked_table(c, doc, base, rows, expected=None):
    a, powers = encode(c, base, rows)
    actual = Probe(c, base, a, powers, doc).reason()
    assert (actual == "ok") == valid(c.tiles, rows), (actual, rows)
    if expected is not None:
        assert actual == expected, (actual, expected)
    return a, powers


def toggles(c, doc, base):
    width = height(base, c)[-1]
    rows = good_rows(width)
    a, powers = checked_table(c, doc, base, rows, "ok")
    out = []
    def mutation(update, expected):
        t = a.copy()
        update(t)
        z = Probe(c, base, t, powers, doc).reason()
        assert z == expected, (z, expected)
        out.append(z)
    def damage_marker(t):
        for key in (c.H[0], c.C, c.w):
            t[key] -= powers[2]
        t[c.beta] = val(t[c.w], base)
    mutation(damage_marker, "bad-marker")
    mutation(lambda t:t.update({c.A[0]:t[c.A[0]]+base-1}), "bad-tracks")
    mutation(lambda t:t.update({c.A[0]:t[c.A[0]]+1}), "endpoints-0")
    if c.t == 0 and width >= 4:
        mutation(lambda t:t.update({c.A[0]:t[c.A[0]]-powers[1]}), "step-0")
    stride = 1
    for level in range(1,c.t+1):
        stride *= height(base, c)[level-1]
        bit = c.W[level]
        mutation(lambda t:t.update({bit:t[bit]-powers[stride]}), "step-%d" % level)
    # Double tile, forbidden horizontal and wrong edge.
    mutation(lambda t:t.update({c.T[1]:t[c.T[1]]+1}), "bad-tracks")
    bad = [row.copy() for row in rows]
    bad[0][1] = 0
    checked_table(c, doc, base, bad, "horizontal")
    checked_table(c, doc, base, [rows[0]], "edges")
    print("test table: r=%d m=%d c=%d B=%d cells=%d columns=%d changes=%s" %
          (c.r,c.m,c.c,base,2*width,len(powers),",".join(out)))


def run():
    for r in range(2,7):
        for m in (1,2,3):
            compile_checked(r,m,2,demo())
    c, doc = compile_checked(2,1,1,demo())
    # A shared subexpression is not free when occurrences are counted.
    altered = copy.deepcopy(doc)
    original = altered["root"]
    altered["nodes"].append(["and", original,original])
    altered["root"] = len(altered["nodes"])-1
    assert audit(altered)["charged"] == 2
    for mutation in ("outer","alias","future","private","unknown"):
        t = copy.deepcopy(doc)
        atom = next(x for x in t["nodes"] if x[0] == "D")
        if mutation == "outer":
            atom[1] = t["prefix"][0][1][0]
        elif mutation == "alias":
            t["prefix"][0][1].append(t["prefix"][-1][1][0])
        elif mutation == "future":
            atom[2] = t["root"]
        elif mutation == "private":
            t["prefix"][-1][1].pop()
        else:
            atom[0] = "lookup"
        try:
            audit(t)
        except ValueError:
            stats["rejected_syntax"] += 1
        else:
            raise AssertionError(mutation)

    for r,m,co,b in [(2,1,1,5), (2,2,2,4), (2,3,1,3),
                     (3,1,1,3), (3,1,2,3), (4,1,1,3)]:
        c, doc = compile_checked(r,m,co,demo())
        toggles(c, doc, b)
    for b in range(3,10):
        for m in (1,2):
            c, doc = compile_checked(2,m,1,demo(True))
            w = height(b,c)[-1]
            checked_table(c, doc, b, good_rows(w), "ok" if w%2 == 0 else "edges")

    # Every possible two-row painting in a small alphabet. No horizontal
    # filters in this fixture: it isolates the vertical address comparator.
    all_pairs = tuple(product(range(2), repeat=2))
    all_bits = (0,1)
    tile = Tiles(2,all_pairs,((0,0),(1,1)),all_bits,all_bits,all_bits,all_bits)
    for r in (2,3):
        c, doc = compile_checked(r,1,1,tile)
        w = height(3,c)[-1]
        for bits in product(range(2), repeat=2*w):
            checked_table(c,doc,3,[bits[:w],bits[w:]])
    c, doc = compile_checked(4,1,1,tile)
    w = height(3,c)[-1]
    row = [j % 2 for j in range(w)]
    for index in (0,1,7,w-1):
        bad = row.copy()
        bad[index] ^= 1
        checked_table(c,doc,3,[row,bad],"vertical")
    print("compiled probes:", json.dumps(stats, sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without optimization")
    run()
