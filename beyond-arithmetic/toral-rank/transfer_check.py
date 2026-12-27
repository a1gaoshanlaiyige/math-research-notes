"""PD10. Repeated contractions and projected coefficient spaces.

See TRANSFER.md. Floating point recommends triples and nonnegative weights.
All rank inequalities are rebuilt over Q and the final bound is integral.
"""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

from density_check import clear, extra_knots, strengthen
from dual_check import _matrix, certify
from flag_check import add, check, contraction_sum, model
from forty_check import cases, third_column
from midpoints_check import midpoint_row, two_odd
from pairs_check import base_model, small, support
from shadow_check import top_image


class Fourth:
    def __init__(self, names, r):
        self.r = r
        self.idx = {name: i for i, name in enumerate(names)}

    def V(self, q):
        return {self.idx[4, min(q, self.r+1-q), 2]: Q(1, comb(self.r, q))}

    def h(self, q):
        return add({self.idx[4]: 1}, self.V(q), 1, -1)

    def projection(self, i, j):
        r = self.r
        check(1 <= j <= i < r, (i, j))
        x = Q((r-i)*(j+1), (i+2)*(r+1-j))
        w = x/comb(r, j-1)
        L = {self.idx[2, j, 2]: w, self.idx[2]: Q(r-i, i+1)-w*comb(r, j)}
        return x, add(self.h(i), L, 1, -1)

    def node(self, e, i, j, v):
        r = self.r
        check(2 <= j <= v <= i <= e < r, (e, i, j, v))
        x, H = self.projection(i, j)
        d = Q((j-1)*(r+1-v), (r+2-j)*v)
        check(0 < d < 1 and 0 < x < 1, (x, d))
        if v == i:
            a = x*(1-d)/(1-x*d)
            q = Q(i*(r-e), e*(r-i))
            y = q*a/(1-(1-q)*a)
            return y, add(H, {}, 1/(1-x*d)), q, a
        # The tail of the flag is estimated in degree v.
        check(i == e, "tail node")
        t = Q(v*(r-e), e*(r-v))
        lo, hi = Q(0), Q(1)
        a = x*(1-d)
        for _ in range(18):
            mid = (lo+hi)/2
            if mid >= a+x*d*mid/(t+(1-t)*mid):
                hi = mid
            else:
                lo = mid
        R = 1/(t+(1-t)*hi)
        check(1-x*d*R > 0, "tail denominator")
        y = a/(1-x*d*R)
        check(0 < y <= hi <= 1 and R*(t+(1-t)*y) <= 1, "tail slope")
        B = add(H, add(self.h(v), self.h(e), 1, -R), 1, x*d)
        return y, add(B, {}, 1/(1-x*d*R)), Q(1), y

    def transfer(self, e, triples):
        points = {}
        for i, j, v in triples:
            y, bound, q, a = self.node(e, i, j, v)
            check(0 < y < 1 and 0 < q <= 1 and y/(q+(1-q)*y) == a, "knot")
            points[y] = (bound, q, a)
        knots = sorted(points)+[Q(1)]
        c = Q(self.r, e*(self.r-e+1))

        def psi(y):
            return c*y*(1-y)/(1-c+c*y)

        scale = psi(knots[0])/knots[0]
        row = add(add(self.V(e), self.V(e-1), 1, -1), self.h(e), 1, -scale)
        past = []
        for y, b in zip(knots, knots[1:]):
            B, q, a = points[y]
            gap = scale*b-psi(b)-sum(w*(b/(v+(1-v)*b)-s) for w, v, s in past)
            weight = gap/(b/(q+(1-q)*b)-a)
            check(weight > 0, "interpolation coefficient")
            row = add(row, B, 1, weight)
            past.append((weight, q, a))
        return clear(row)


@lru_cache(maxsize=24)
def candidates(r, e):
    """Coordinates for numerical search only. See Fourth.node for exact rows."""
    import numpy as np

    I, J, V = np.array([(i, j, v) for i in range(r//3, e+1) for j in range(2, i+1)
                        for v in ([i] if i < e else range(j, i+1))]).T
    beta = np.array([i/(r+1-i) for i in range(r+1)])
    x = (r-I)*(J+1)/((I+2)*(r+1-J))
    d = beta[J-1]/beta[V]
    q = I*(r-e)/(e*(r-I))
    f = 1/(1-x*d*(V == I))
    a = x*(1-d)*f
    t = V*(r-e)/(e*(r-V))
    b = t-(1-t)*x*(1-d)-x*d
    root = (-b+np.sqrt(b*b+4*(1-t)*t*x*(1-d)))/(2*(1-t).clip(1e-16))
    R = np.where(V != I, 1/(t+(1-t)*root), 0.)
    u = 1/((1-(1-q)*a)*(1-x*d*R))
    y = q*a*u
    order = np.argsort(y)
    return (np.vstack([I, J, V]).T[order].tolist(), y[order],
            u*x*d*(V != I), x/beta[J], 1/beta[I+1]-x/beta[J], f*u,
            I, J, V, order, R)


def choose(r, e, H, T, n):
    import numpy as np

    triples, ys, xd, w, u, f, I, J, V, order, R = candidates(r, e)
    zs = (f*(w*T[J]+u*n-H[I])-xd*(H[V]-R*H[e]))[order]+(1-ys)*H[e]
    hull = [(0., 0., -1)]
    for j, (y, z) in enumerate(zip(ys.tolist()+[1.], zs.tolist()+[0.])):
        if z <= 0 and y < 1:
            continue
        if abs(hull[-1][0]-y) < 1e-12:
            if hull[-1][1] >= z:
                continue
            hull.pop()
        while len(hull) > 1:
            a, b, _ = hull[-2]
            c, d, _ = hull[-1]
            if (z-d)*(c-a) < (d-b)*(y-c)-1e-12:
                break
            hull.pop()
        hull.append((y, z, j))
    return [triples[j] for _, _, j in hull[1:-1]]


def suggest(names, rows, obj, r):
    import numpy as np
    from scipy.optimize import linprog

    mat, rhs, objective, _, scale, _ = _matrix(names, rows, obj, r)
    cost = np.array([objective.get(i, 0)/2**r for i in range(1, len(names))])
    for tol in (1e-9, 1e-8, 1e-7):
        sol = linprog(cost, A_ub=mat, b_ub=rhs, method="highs-ds", options={
            "dual_feasibility_tolerance": tol, "primal_feasibility_tolerance": tol})
        if sol.success:
            break
    else:
        return []
    x = np.array([1., *sol.x])
    xx = x*scale
    col = Fourth(names, r)
    idx = col.idx
    H = x[idx[4]]-np.array([0]+[xx[idx[4, min(i, r+1-i), 2]]/comb(r, i)
                                for i in range(1, r+1)])
    T = np.array([0]+[x[idx[2, i, 2]] for i in range(1, r+1)])
    result = []
    for e in range(r//2+2, 8*r//10):
        triples = choose(r, e, H, T, x[idx[2]])
        row = col.transfer(e, triples)
        norm = max(abs(v)*scale[k] for k, v in row.items())
        if sum((w/norm)*xx[i] for i, w in row.items()) < -1e-8:
            result.append(row)
    return result


def deletion(names, rows, r):
    """Hyperplane killing R^3 in the rank-two case. Use its own binomials."""
    t = r-1
    for p in [2, 4]:
        for q in range(1, t+1):
            if p == 4 and q > t+1-q:
                continue
            names.append((p, q, 'U'))
    idx = {name: i for i, name in enumerate(names)}

    def V(p, q, full=False):
        tag, n = (2, r) if full else ('U', t)
        key = min((p, q, tag), (8-p, n+1-q, tag))
        return {idx[key]: 1} if key in idx else {}

    def shift(p, q):
        return add(add(V(p, q, True), V(p, q), 1, -1), V(p, q-1), 1, -1)

    def E(p, q):
        L = ({idx[2]: comb(t, q), 0: r*comb(t, q)-comb(t, q+1)} if p == 2
             else {idx[4]: comb(t, q)})
        return add(add(L, V(p, q), 1, -1), V(p-2, q+1), 1, -1)

    for q in range(1, r+1):
        D = {idx[3, r+2-q, 3]: 1} if q >= 2 else {}
        rows.extend([shift(2, q), shift(4, q),
                     add(E(2, q-1), shift(2, q), 1, -1),
                     add(E(4, q-1), shift(2, q), 1, -1),
                     add(add(E(4, q-1), shift(4, q), 1, -1), D, 1, -1)])
        if q <= t:
            for p in (2, 4, 6):
                rows.append(add(V(p, q), V(p, q-1), comb(t, q-1), -comb(t, q)))
                rows.append(add(V(p, q), V(p, q+1), comb(t, q), -comb(t, q-1)))


def residual(names, rows, r, t):
    """A_4 -> A_6 in r-t directions. Return auxiliary caps for dual_check."""
    d = r-t
    col = Fourth(names, r)
    ell, a, b = (col.idx[k] for k in (4, "VU", "H4U"))
    start = len(names)
    upper = {}
    for j in range(1, d+1):
        key = f"res{j}"
        names.append(key)
        upper[key] = {ell: comb(d, j)}
        rows.extend([{ell: comb(d, j), b: -comb(d, j), start+j-1: -1},
                     {ell: comb(d, j-1), a: -comb(d, j-1), start+j-1: -1}])
        if j > 1:
            rows.extend([{start+j-1: j, start+j-2: -(d+1-j)},
                         {start+j-1: 1-j, start+j-2: d+2-j}])

    def F(q):
        return {start+i-1: Q(comb(t, q-i), comb(r, q)) for i in range(1, min(q, d)+1)}

    def z(q):
        return add({ell: 1, b: -1}, F(q), 1, -1)

    for e in range(r//5, 8*r//10):
        rows.append(clear(add(col.h(e), z(e), 1, -1)))
        for j in range(3*r//10, min(e, r//2)+1):
            x, H = col.projection(e, j)
            rows.append(clear(add(H, add(z(e), z(j-1), 1, -x), 1, -1)))
    for e in range(r//2+2, 75*r//100):
        for j in range(37*r//100, 47*r//100+1, 2):
            y, B, _, _ = col.node(e, e, j, e)
            c = Q(r, e*(r-e+1))
            growth = add(add(col.V(e), col.V(e-1), 1, -1), add(F(e), F(e-1), 1, -1), 1, -1)
            hinge = add(B, add(z(e), {ell: 1, b: -1}, 1, -y), 1, -1)
            loss = add(hinge, add(col.h(e), z(e), 1, -1), 1, y-1)
            rows.append(clear(add(growth, loss, 1, c/(1-c+c*y))))
    return upper


def products(names, rows, obj, r, two):
    """Incremental maximum rank lower bounds as in PAIRS section 4."""
    n, m = names.index(2), names.index(3)
    F = contraction_sum(names, r)
    row = add(obj, {0: 2**r}, 2*r+2, (4 if two else 8)-(2*r+2))
    row = add(row, top_image(names, r), 50, -4)
    row = add(row, F, 1, -200)
    steps = ([(2, 1, 24), (2, 2, 9), (4, 1, 12), (6, 1, 10),
              (2, 2, 14), (4, 1, 16), (6, 1, 13), (4, 2, 10)]
             if two else
             [(2, 1, 20), (2, 2, 11), (4, 1, 13), (6, 1, 9),
              (4, 2, 9), (6, 1, 12)])
    proved = {}
    for p, j, d in steps+[(0, 0, 0)]:
        trace = row
        for bound in proved.values():
            cost = {0: r*2**(r-bound), n: 2**(r-bound), m: 2**(r-bound)}
            if two and bound == 10 and (4, 2) in proved:
                cost = support(names, r, r-bound, 2*r//5)
            trace = add(trace, add(F, cost, 1, -1), 1, -200)
        if not p:
            yield "products", names, rows+[trace], {}
            return
        t = r+1-d
        ext, more = names[:], rows+[trace]
        pos = len(more)
        small(ext, more, r, t, 2, 0)
        a, b, c = (ext.index(key) for key in ("VU", "H4U", "H6U"))
        check(more[pos] == {0: t-1, a: -1, b: -1, c: -1}, "sum constraint")
        more[pos] = {0: (j-1)*r+d-1, {2: a, 4: b, 6: c}[p]: -1}
        upper = residual(ext, more, r, t) if (p, j) == (4, 2) or (p == 6 and d >= 12) else {}
        yield f"p{p} i{j} d{d}", ext, more, upper
        proved[p, j] = d


def branches(names, ge, obj, r, two):
    if two:
        yield from products(names, ge, obj, r, two)
        return
    m, s = names.index(3), names.index(5)
    yield "k0", names, ge+[{s: -1}, {0: -2, m: 1}], {}
    yield "k>=8", names, ge+[{s: 1, 0: -16}], {}
    for k in range(2, 8):
        rows = ge+[{0: 2*k, s: -1}, {0: -2*k, s: 1}]
        third_column(names, rows, r, k)
        yield f"k{k} high", names, rows+[{m: 1, 0: -k-1}], {}
        yield f"k{k} low", names, rows+[{m: -1, 0: k}], {}
    rows = ge+[{0: 2, s: -1}, {0: -2, s: 1}]
    third_column(names, rows, r, 1)
    yield "k1 m>=3", names, rows+[{m: 1, 0: -3}], {}
    m2 = rows+[{0: 2, m: -1}, {0: -2, m: 1}]
    yield "k1 line", names, m2+[{0: comb(r, q-1), names.index((3, q, 2)): -1}
                               for q in range(1, r+1)], {}
    ext = names[:]
    more = m2+[{0: -2*comb(r-1, q-1), names.index((3, q, 2)): 1} for q in range(1, r+1)]
    deletion(ext, more, r)
    yield "k1 plane", ext, more, {}
    m1 = rows+[{0: 1, m: -1}, {0: -1, m: 1}]
    yield "zero", names, m1+[{names.index((3, q, 2)): -1} for q in range(1, r+1)], {}
    m1.extend([{0: -comb(r-1, q-1), names.index((3, q, 2)): 1} for q in range(1, r+1)])
    yield from products(names, m1, obj, r, False)


def load_model(r, two, *, search=True):
    if two:
        names, ge, obj = base_model(r)
        sample = two_odd
    else:
        names, ge, obj = model(r, through_d3=True)
        strengthen(names, ge, r)
        extra_knots(names, ge, r)
        sample = cases
    ge.extend(midpoint_row(names, r, i) for i in range(r//2+2, r))
    if not search:
        return names, ge, obj
    more = []
    for label, ext, rows in sample(names, ge, obj, r):
        if label not in ("k>=6", "k1 m>k", "pair final", "k2 m<=k", "large first"):
            continue
        check(ext == names, "samples use no extra variables")
        for _ in range(4 if r in (47, 48) else 2):
            cuts = suggest(names, rows, obj, r)
            if not cuts:
                break
            rows.extend(cuts)
            more.extend(cuts)
    return names, ge+more, obj


def verify(r):
    two = r >= 56
    names, ge, obj = load_model(r, two)
    results = []
    for label, ext, rows, upper in branches(names, ge, obj, r, two):
        for attempt in range(7):
            try:
                value = certify(ext, rows, obj, r, upper=upper)
            except ArithmeticError:
                if attempt == 6:
                    raise
                value = 0
            if value > 2**r:
                break
            cuts = suggest(ext, rows, obj, r)
            if not cuts:
                break
            rows.extend(cuts)
        check(value > 2**r, (r, label, value, float(value/2**r)))
        results.append((value, label))
    check(len(results) == (9 if two else 25), "count")
    least, label = min(results)
    print(r, len(results), label, 10000*least//2**r, least, flush=True)
    return len(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int)
    supported = [*range(43, 49), *range(56, 66)]
    ranks = parser.parse_args().ranks or supported
    if not all(r in supported for r in ranks):
        parser.error(f"supported ranks: {supported}")
    print("Integer certificates:", sum(map(verify, ranks)))


if __name__ == "__main__":
    main()
