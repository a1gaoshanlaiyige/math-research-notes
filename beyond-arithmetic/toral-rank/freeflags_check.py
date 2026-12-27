"""Exact checks for FREEFLAGS.md. Run with Python 3.10+.

The mixed example starts with Q[x,y,z] tensor Lambda(u,v), |x,y,z|=2,
|u,v|=3, du=xy, dv=yz, modulo all terms of degree >5. We compare
the original Hirsch complex and the explicit transferred differential.
No assumption about realization of this finite cdga by a space is needed.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd


def check(cond, *where):
    if not cond:
        raise ArithmeticError(where)


def add(col, key, amount):
    value = col.get(key, 0) + amount
    if value:
        col[key] = value
    else:
        col.pop(key, None)


def rank(columns):
    """Column elimination over Q, with primitive integer columns."""
    pivots = {}
    for raw in columns:
        col = dict(raw)
        while col:
            pivot = max(col)
            if pivot not in pivots:
                pivots[pivot] = col
                break
            old = pivots[pivot]
            a, b = old[pivot], col[pivot]
            if a != 1:
                col = {i: a * x for i, x in col.items()}
            for i, x in old.items():
                add(col, i, -b * x)
            if col:
                g = gcd(*col.values())
                if g > 1:
                    col = {i: x // g for i, x in col.items()}
    return len(pivots)


def apply(matrix, vector):
    answer = {}
    for key, b in vector.items():
        for target, c in matrix[key].items():
            add(answer, target, b*c)
    return answer


def contract(vector, xi, degree):
    """A basis label is (base monomial, exterior bit mask)."""
    answer = {}
    for (name, mask), c in vector.items():
        for i, a in enumerate(xi):
            bit = 1 << i
            if mask & bit and a:
                exponent = degree[name] + (mask & (bit-1)).bit_count()
                add(answer, (name, mask ^ bit), (-1)**exponent * c*a)
    return answer


def unit(r, i):
    return tuple(int(j == i) for j in range(r))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def restrict(rows, direction):
    """Restrict each covector to a basis of the chosen hyperplane."""
    pivot = next(i for i, a in enumerate(direction) if a)
    return [tuple(direction[pivot]*row[j]-direction[j]*row[pivot]
                  for j in range(len(row)) if j != pivot) for row in rows]


def model(kind, rows, original=False, linear_only=False):
    """rows gives the restricted covectors in an arbitrary basis."""
    r = len(rows[0])
    degree = {"1": 0}
    rules = []
    if kind == "mixed":
        D = 5
        even = "xyz"
        boundary = {"xy": "u", "yz": "v"}
        degree.update({a: 2 for a in even})
        degree.update({a: 4 for a in ("xx", "xz", "yy", "zz")})
        degree.update({a+b: 5 for a in even for b in "uv"})
        if original:
            for a, b in boundary.items():
                degree[a], degree[b] = 4, 3
                rules.append((b, a, (), 1))
            for i, a in enumerate(even):
                for b in "uv":
                    rules.append((b, a+b, (i,), 1))  # contract supplies (-1)^3
        for i, a in enumerate(even):
            rules.append(("1", a, (i,), 1))
            for b in even:
                prod = "".join(sorted(a+b))
                if original or prod not in boundary:
                    rules.append((b, prod, (i,), 1))
                elif not linear_only:
                    # -pi partial g partial i. The second partial incurs
                    # a minus sign because g(a*b) has base degree 3.
                    for j, c in enumerate(even):
                        rules.append((b, c+boundary[prod], (i, j), 1))
    elif kind == "linear":
        D = 2
        degree.update({"x": 2, "y": 2})
        rules = [("1", "x", (0,), 1), ("1", "y", (1,), 1)]
    else:
        # Several jumps and overlapping output blocks, no composable pair.
        D = 7
        degree.update({"p": 1, "q": 2, "a": 3, "b": 4, "c": 5, "d": 7})
        rules = [("1", "a", (0, 1), 1), ("p", "a", (2,), -1),
                 ("q", "b", (1,), 2), ("p", "b", (1, 3), 1),
                 ("1", "b", (2, 0, 1), -2), ("q", "c", (3, 0), 1),
                 ("q", "d", (0, 2, 3, 1), 1), ("p", "c", (3, 0, 2), 2)]
    d = {(name, mask): {} for name in degree for mask in range(1 << r)}
    for name, label, seq, sign in rules:
        check(degree[label]-degree[name] == len(seq)+1)
        for mask in range(1 << r):
            key = (name, mask)
            v = {key: sign}
            for row in seq:
                v = contract(v, rows[row], degree)
            for (_, target), coeff in v.items():
                add(d[key], (label, target), coeff)
    for key, col in d.items():
        check(not apply(d, col), "d^2", key)
    return r, D, degree, d


def data(M):
    r, D, degree, d = M
    groups = {j: [] for j in range(r+D+1)}
    for (name, mask), col in d.items():
        groups[degree[name]+mask.bit_count()].append(col)
    R = Counter({j: rank(cols) for j, cols in groups.items()})
    h = Counter({j: len(cols)-R[j]-R[j-1] for j, cols in groups.items()})
    check(min(h.values()) >= 0)
    b = F(sum(h.values()), 1 << r)
    return R, h, b


def product_rank(M, directions, rank_d):
    """rank induced on H(C) = rank [[d,0],[I,d]] - 2 rank d."""
    _, _, degree, d = M
    matrices = []
    for xi in directions:
        I = {key: contract({key: 1}, xi, degree) for key in d}
        for key, col in d.items():
            check(apply(d, I[key]) == {v: -x for v, x in apply(I, col).items()},
                  "anticommutation", key)
        matrices.append(I)
    blocks = []
    for key, col in d.items():
        w = {key: 1}
        for I in matrices:
            w = apply(I, w)
        a = {(0, v): x for v, x in col.items()}
        a.update({(1, v): x for v, x in w.items()})
        blocks.extend([a, {(1, v): x for v, x in col.items()}])
    return rank(blocks)-2*rank_d


def weight(r, D, j):
    return (2*j-r-D)**2-r-((D-1)**2+1)


def identities():
    count = 0
    for r in range(1, 33):
        for D in range(2, 19):
            c = (D-1)**2+1
            for j in range(-1, r+D+1):
                total = 2*r*(r+1)+weight(r,D,j)+weight(r,D,j+1)
                check(total == 4*((r-j)*(r-j+D-1)+j*(j+1-D)))
                i = r+D-2-j
                check((r-i)*(r-i+D-1) == (j+2-D)*(j+1))
                check((i+2-D)*(i+1) == (r-j)*(r-j+D-1))
                count += 1
            for p in range(D+1):
                expected = ((2*p-D)**2-c) * (1 << r)
                check(sum(comb(r,q)*weight(r,D,p+q) for q in range(r+1)) == expected)
    return count


def verify(kind, rows, axes):
    M = model(kind, rows)
    r, D, degree, _ = M
    R, h, b = data(M)
    rank_d = sum(R.values())
    if kind == "mixed":
        orig = model(kind, rows, original=True)
        check(data(orig)[1] == h, "Hirsch comparison")
    count = 0
    ranks = Counter()
    losses = F(0)
    points = [(0,)*r]+axes
    check(rank([{i: a for i, a in enumerate(x) if a} for x in axes]) == r)
    for x, y in combinations(points, 2):
        xi = sub(x, y)
        small = restrict(rows, xi)
        Rp, hp, bp = data(model(kind, small))
        if kind == "mixed":
            check(data(model(kind, small, original=True))[1] == hp)
        for j, value in Rp.items():
            ranks[j] += 2*value  # include both orders
        a = (bp-b)*(1 << (r-1))
        check(a.denominator == 1 and a >= 0)
        deficit = b-F(product_rank(M, [xi], rank_d), 1 << (r-1))
        check(0 <= deficit <= bp-b, "Gysin", xi)
        losses += 2*(bp-b)
        count += 2
    lower = 0
    for j in range(-1, r+D+1):
        rhs = (r-j)*(r-j+D-1)*R[j]+(j+2-D)*(j+1)*R[j+1]
        check(ranks[j] >= rhs, "edge rank", r, D, j)
        if 0 <= j < min(r, D-2):
            check((j+1)*R[j+1] >= (r-j)*R[j])
            check(ranks[j] >= (r+1)*(r-j)*R[j])
        if r <= j <= r+D-2 and j >= D-2:
            check(ranks[j] >= (r+1)*(j+2-D)*R[j+1])
        lower += rhs
    c = (D-1)**2+1
    V = sum(c-(2*p-D)**2 for p in degree.values())
    V += F(sum(weight(r,D,j)*v for j, v in h.items()), 1 << r)
    check(losses <= V)
    check(losses == F(2*r*(r+1)*rank_d-4*sum(ranks.values()), 1 << r))
    check(V-losses == F(4*(sum(ranks.values())-lower), 1 << r))
    # Check every prefix of the flag by direct cohomology ranks.
    remaining = list(axes)
    rows_now = rows
    last = b
    delta = []
    for k in range(1, r+1):
        xi = remaining[0]
        rows_now = restrict(rows_now, xi)
        remaining = restrict(remaining[1:], xi)
        bk = data(model(kind, rows_now))[2]
        delta.append(bk-last)
        check(delta[-1] >= 0)
        last = bk
        bound = bk-2*sum((1 << (k-i))*z for i, z in enumerate(delta, 1))
        check(bound == b-sum(((1 << (k-i+1))-1)*z for i, z in enumerate(delta, 1)))
        free = F(product_rank(M, axes[:k], rank_d), 1 << (r-k))
        check(b >= free >= max(F(0), bound), "flag", r, k, free, bound)
        if kind == "mixed":
            check(free == F(product_rank(orig, axes[:k], sum(data(orig)[0].values())),
                            1 << (r-k)), "transferred action")
    return count


def mixed():
    rows = [unit(3, i) for i in range(3)] + [(0, 0, 0)]
    M = model("mixed", rows)
    _, _, _, d = M
    c = d["y", 5]  # y times (e_x wedge e_z)
    check(c == {("zu", 0): 1, ("xv", 0): -1}, "mixed d3", c)
    linear = data(model("mixed", rows, linear_only=True))
    full = data(M)
    check(sum(full[0].values()) > sum(linear[0].values()))
    return sum(linear[1].values()), sum(full[1].values())


if __name__ == "__main__":
    print("Weight and dual-index cases:", identities())
    print("Mixed d2-only and full cohomology dimensions:", mixed())
    edges = flags = 0
    for r in range(1, 6):
        basis = [unit(r, i) for i in range(r)]
        shear = [tuple(int(i == j)+int(j == i+1) for j in range(r))
                 for i in range(r)]
        for name in ["linear", "mixed", "jumps"]:
            for rows, axes in [(basis[:4]+[(0,)*r]*4, basis),
                               ([tuple((i+2*j+1)**2 % 7-3 for j in range(r))
                                 for i in range(4)], shear[::-1])]:
                edges += verify(name, rows, axes)
                flags += r
    print("Directed edges:", edges, "flag prefixes:", flags)
    print("All exact checks passed.")
