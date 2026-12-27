"""Ranks 73 and 74, odd sum two. Rebuild and check all 28 integer certificates."""
import argparse
import base64
import json
import lzma
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from pathlib import Path
from textwrap import wrap

import coupled_check
from dual_check import _integer_bound, _integer_rows, _matrix
from flag_check import add, check, contraction_sum
from shadow_check import top_image
from transfer_check import Fourth, choose, clear


class Fiber:
    def __init__(self, names, r):
        self.r = r
        self.names = names
        self.idx = {v: j for j, v in enumerate(names)}

    def arrow(self, p, q, t):
        if p < 2 or p+t > 8 or q < t-1 or q > self.r:
            return {}
        key = min((p, q, t), (10-p-t, self.r+t-1-q, t))
        return {self.idx[key]: 1}

    @lru_cache(None)
    def cell(self, p, q):
        if q < 0 or q > self.r:
            return {}
        f = {self.idx[p]: comb(self.r, q)}
        if p == 2:
            f[0] = self.r*comb(self.r, q)-comb(self.r, q+1)
        for t in range(2, 7):
            f = add(f, self.arrow(p, q, t), 1, -1)
            f = add(f, self.arrow(p-t, q+t-1, t), 1, -1)
        return f

    def page_rows(self):
        for p, last in ((2, 6), (3, 5)):
            for page in range(4, last+1):
                z = []
                for q in range(self.r+1):
                    f = self.cell(p, q)
                    for t in range(page+1, last+1):
                        f = add(f, self.arrow(p, q, t))
                    z.append(f)
                for q in range(2, self.r+1):
                    yield add(z[q-1], z[q], normal(self.r, p, q), -normal(self.r, p, q-1))

    @lru_cache(None)
    def gain(self, d, g, mode):
        f = add(self.cell(4, g-4), self.cell(5, g-5))
        f = add(f, {self.idx[4]: comb(self.r-d, g-4), self.idx[5]: comb(self.r-d, g-5)}, 1, -1)
        loss = add(self.cell(2, g-5), self.cell(3, g-6))
        if mode == 0:
            for p, q in ((2, g-5), (3, g-6)):
                for t in range(7-p, 9-p):
                    loss = add(loss, self.arrow(p, q, t))
        else:
            high = add(self.cell(2, self.r+9-g), self.cell(3, self.r+8-g))
            f = add(f, high, 1, -d)
        return add(f, loss, 1, -comb(d+1, 2))

    @lru_cache(None)
    def cost(self, d, p, q, i):
        t = self.r-d
        if i:
            return add(self.cell(p, i), {}, Q(normal(t, p, q), normal(t, p, i)))
        if p == 2:
            return {self.idx[2]: comb(t, q), 0: self.r*comb(t, q)-comb(t, q+1)}
        return {self.idx[3]: comb(t, q)}

    def trace(self, obj, bounds, choices):
        low, mid = choices
        check(len(low) == len(list(slots(self.r, bounds))) and len(mid) == len(bounds)+1, "choices")
        f = add(obj, {0: 2**self.r}, 2*self.r+2, 4-(2*self.r+2))
        f = add(f, top_image(self.names, self.r), 50, -4)
        f = add(f, contraction_sum(self.names, self.r), 1, -200*(1+len(bounds)))
        for i, (d, p, q) in zip(low, slots(self.r, bounds)):
            check(type(i) is int and (i == 0 or 4-p <= i <= q), "support")
            f = add(f, self.cost(d, p, q, i), 1, 200)
        for bound, block in zip((self.r, *bounds), mid):
            seen = set()
            for g, d, mode in block:
                check(all(type(j) is int for j in (g, d, mode)), "gain indices")
                check(7 <= g <= self.r and 1 <= d <= min(bound, g-5)
                      and mode in (0, 1) and g not in seen, "gain")
                seen.add(g)
                f = add(f, self.gain(d, g, mode), 1, -100)
        return clear(f)

    def recommend(self, bounds, xx):
        def value(row):
            return sum(float(w/2**self.r)*xx[i] for i, w in row.items())

        low = []
        for d, p, q in slots(self.r, bounds):
            low.append(min([0, *range(4-p, q+1)], key=lambda i: value(self.cost(d, p, q, i))))
        mid = []
        for bound in (self.r, *bounds):
            block = []
            for g in range(16, 4*self.r//5):
                v, d, k = max((value(self.gain(j, g, m)), j, m)
                              for j in range(7, min(22, bound, g-5)+1) for m in (0, 1))
                if v > 1.e-9:
                    block.append((g, d, k))
            mid.append(block)
        return low, mid


def slots(R, bounds):
    for d in bounds:
        for p in (2, 3):
            for q in range(4-p, R-d+1):
                yield d, p, q


def normal(t, p, j):
    return t*comb(t, j)-comb(t, j+1) if p == 2 else comb(t, j)


def search(R, names, fixed, obj, upper, fiber, bounds):
    import numpy as np
    from scipy.optimize import linprog
    col = Fourth(names, R)
    idx = col.idx
    rows = fixed[:]
    additions = []
    seen = set()
    for _ in range(51):
        mat, rhs, objective, scaled, scale, active = _matrix(names, rows, obj, R)
        cost = np.asarray([objective.get(j, 0)/2**R for j in range(1, len(names))])
        for eps, tol, prep in [(1e-7, 1e-9, True), (1e-7, 1e-9, False),
                               (1e-6, 1e-8, True), (1e-5, 1e-8, False)]:
            c = cost.copy()
            c[:4] -= eps
            sol = linprog(c, A_ub=mat, b_ub=rhs, method='highs-ds',
                          options={'dual_feasibility_tolerance': tol,
                                   'primal_feasibility_tolerance': tol, 'presolve': prep})
            if not sol.success:
                continue
            w = [max(0, round(-float(x)*10**18)) for x in sol.ineqlin.marginals]
            try:
                value = _integer_bound(names, R, scaled, objective, scale, active,
                                       w, {2: R}, upper, integer=True)
            except ArithmeticError:
                continue
            print("  search", len(rows), value/2**R, flush=True)
            if value > 2**R:
                fixed_weights = [(i, a) for i, a in enumerate(w[:len(fixed)]) if a]
                extra = [(a, *item) for a, item in zip(w[len(fixed):], additions) if a]
                return len(names), len(fixed), fixed_weights, extra
            break
        check(sol.success, "LP search failed")
        x = np.asarray([1., *sol.x])
        xx = x*scale
        H = x[idx[4]]-np.array([0]+[xx[idx[4, min(i, R+1-i), 2]]/comb(R, i)
                                    for i in range(1, R+1)])
        T = np.array([0]+[x[idx[2, i, 2]] for i in range(1, R+1)])
        for e in range(R//2+2, 8*R//10):
            triples = tuple(map(tuple, choose(R, e, H, T, x[idx[2]])))
            if triples and (e, triples) not in seen:
                seen.add((e, triples))
                rows.append(col.transfer(e, triples))
                additions.append((e, triples))
        if bounds:
            data = fiber.recommend(bounds, xx)
            rows.append(fiber.trace(obj, bounds, data))
            additions.append((0, data))
    raise ArithmeticError("no certificate found")


def verify(R, generate=False):
    check(R in (73, 74), "unsupported rank")
    CERT = Path(__file__).with_name(f"pd10-rank{R}.cert")
    records = []
    if not generate:
        packed = base64.b85decode(b"".join(CERT.read_bytes().split()))
        records = json.loads(lzma.decompress(packed))
        check(len(records) == 14, "certificate count")
    values = []

    def branch(names, fixed, obj, upper, fiber=None, bounds=()):
        if generate:
            records.append(search(R, names, fixed, obj, upper, fiber, bounds))
        ncols, nrows, sparse, extras = records[len(values)]
        check((ncols, nrows) == (len(names), len(fixed)), "model size")
        rows, dual = fixed[:], [0]*nrows
        for j, w in sparse:
            check(type(j) is int and 0 <= j < nrows and not dual[j], "row index")
            dual[j] = w
        col = Fourth(names, R)
        for w, e, data in extras:
            check(type(e) is int, "row type")
            if e:
                check(2 <= e < R and data and all(len(t) == 3 and all(type(i) is int
                      for i in t) for t in data), "transfer")
                rows.append(col.transfer(e, data))
            else:
                check(bounds and fiber is not None, "no pivot bounds")
                rows.append(fiber.trace(obj, bounds, data))
            dual.append(w)
        objective, scaled, scale, active = _integer_rows(names, rows, obj, R)
        result = _integer_bound(names, R, scaled, objective, scale, active, dual,
                                {2: R}, upper, integer=True)
        check(result > 2**R, (len(values)+1, result))
        values.append(result)
        return result

    def replay(names, fixed, obj, r, upper):
        check(r == R, "rank")
        step = len(values)+1
        if step not in (10, 13):
            return branch(names, fixed, obj, upper or {})
        fiber = Fiber(names, R)
        rows = fixed+list(fiber.page_rows())
        bounds = (24, 20, 16, 13, 10)
        if step == 10:
            return branch(names, rows, obj, {}, fiber, bounds)
        return min(branch(names, rows+[{names.index(p): -1}], obj, {},
                          fiber, bounds+(10, 8)) for p in (3, 5))

    coupled_check.verify(R, replay=replay)
    check(len(values) == 14, "unconsumed certificates")
    print("Integer certificates", len(values), "last two", *values[-2:])
    if generate:
        packed = lzma.compress(json.dumps(records, separators=(',', ':')).encode('ascii'))
        CERT.write_text('\n'.join(wrap(base64.b85encode(packed).decode('ascii'), 100))+'\n')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true", help="regenerate using SciPy")
    parser.add_argument("ranks", nargs="*", type=int)
    args = parser.parse_args()
    for rank in args.ranks or [73, 74]:
        verify(rank, args.search)
