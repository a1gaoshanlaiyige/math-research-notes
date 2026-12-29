"""Rank 55, b_5 >= 6. See MOVING55.md for the case reductions."""
import base64
import json
import lzma
from fractions import Fraction as Q
from pathlib import Path

from finite49_check import cycles
from four51_check import replay
from hn55_check import S as slope_cases
from kernel49_check import C, multiple
from moving51_check import skew
from relaxation_check import add, check
from transfer_check import third_column
from wide_check import common, exchange

R = 55
CERT = Path(__file__).with_name("moving55.cert")


def lift(m, d, p):
    b, e = len(p)-1, m*d
    check(b+e <= R and all(0 <= a <= m*C(b, i) for i, a in enumerate(p)), 'profile')
    return [sum(a*C(e, j-i)+min((m*C(b, i)-a)*C(e, j-i),
                                d*C(b, i)*C(e, j-i-1))
                for i, a in enumerate(p)) for j in range(b+e+1)]


def convolve(k, p):
    """先在补空间上扣掉对偶两侧不能同时使用的维数，再卷积。"""
    t = len(p)-1
    check(0 <= t <= R and p[0] == 0, p)
    losses = []
    for i in range(2, (t+2)//2+1):
        j = t+2-i
        loss = max(p[i]+p[j]-2*k*C(t, i-1), 0)
        if i == j:
            check(loss % 2 == 0, loss)
            loss //= 2
        if loss:
            losses.append((i, j, loss))

    for q in range(1, R+1):
        cap = sum(x*C(R-t, q-j) for j, x in enumerate(p))
        cap -= sum(v*min(C(R-t, q-i), C(R-t, q-j)) for i, j, v in losses)
        check(cap >= 0, cap)
        yield cap


def profiles(m, k):
    """Parameter pair, direction count, global caps, local caps (when available)."""
    for d in range(k+1):
        for u in range(k-d+1):
            if (m, k, u) == (2, 3, 3):
                continue
            b = u+C(u-2, 2)
            tables = [[min(2*u*C(b, j-1), m*C(b, j)) for j in range(b+1)]]
            if 3 <= u <= m and (m, k) != (3, 3):
                tables.append(skew(m, u))
            for p in tables:
                b = len(p)-1
                t = b+m*d
                check(b <= R, 'quotient directions')
                if t <= R:
                    a = lift(m, d, p)
                    yield (u, d), t, list(convolve(k, a)), a
                else:
                    values = [min(m*C(R, j), v+d*C(R, j-1))
                              for j, v in enumerate(convolve(u, p), 1)]
                    yield (u, d), t, values, None


def identity(rows, row):
    rows.extend([row, add(row, {}, -1)])


def local(names, rows, m, k, t, group):
    """The same third-column profile must work in every exterior degree."""
    check(1 <= t <= R and group and max(a[1] for a in group) <= t, 'local count')
    ext, start = names[:], len(names)
    idx = {name: i for i, name in enumerate(names)}
    upper = {}
    for i in range(1, t+1):
        ext.append(('rank', i))
        upper[ext[-1]] = {0: m}

    def rank(i):
        return {start+i-1: C(t, i)}

    for i in range(1, t+1):
        cap = max(sum(v*C(t-a, i-j) for j, v in enumerate(table))
                  for _, a, _, table in group)
        check(0 <= cap <= m*C(t, i), 'padded cap')
        rows.append(add({0: cap}, rank(i), 1, -1))
        if i > 1:
            rows.append({start+i-1: 1, start+i-2: -1})
            rows.append(add({0: 2*k*C(t, i-1)}, add(rank(i), rank(t+2-i)), 1, -1))
    if len(group) == 1:
        (u, d), _, _, _ = group[0]
        identity(rows, add(rank(1), {0: -(2*u+d)}))

    for q in range(1, R+1):
        eq = {start+i-1: C(t, i)*C(R-t, q-i) for i in range(1, t+1)}
        eq[idx[3, q, 2]] = -1
        identity(rows, eq)
    return ext, rows, upper


def layers(names, rows, distinguished):
    """Two filtrations on X and ker D, for the full image models at k=3."""
    ext = names[:]
    idx = {name: i for i, name in enumerate(names)}
    h = R-3-int(distinguished)
    bs = range(1+int(distinguished))
    upper = {}
    low, high = 23, 32
    for q in range(low, high+1):
        for i in range(4):
            for b in bs:
                for key in ('X', 'K'):
                    name = (key, q, b, i)
                    idx[name] = len(ext)
                    ext.append(name)
                    upper[name] = {0: R, idx[2]: 1}

    def size(q, b, i, key='X'):
        return {idx[key, q, b, i]: C(R, q)}

    def M(j):
        return h*C(h, j)-C(h, j+1)

    for q in range(low, high+1):
        for key, page in [('X', 3), ('K', 4)]:
            eq = cycles(R, idx, 2, q, page)
            for i in range(4):
                for b in bs:
                    z = size(q, b, i, key)
                    eq = add(eq, z, 1, -1)
                    if key == 'X':
                        rows.append(add(z, size(q, b, i, 'K'), 1, -1))
                    else:
                        if b+i == 0:
                            rows.append(add(z, size(q, b, i), 1, -1))
                        if b == 0 and distinguished and q < high:
                            rows.append(add(z, size(q+1, 1, i), 1, -1))
                        if i <= 1 and q+2 <= high:
                            rows.append(add(z, size(q+2, b, i+2), C(3, i+2), -C(3, i)))
                    if q > low:
                        a = q-b-i
                        rows.append(add(size(q-1, b, i, key), z, M(a), -M(a-1)))
                        if i:
                            rows.append(add(size(q-1, b, i-1, key), z, 4-i, -i))
                        if b:
                            rows.append(add(size(q-1, 0, i, key), z, 1, -1))
            identity(rows, eq)
    return ext, rows, upper


def systems():
    names, ge, obj = common(R)
    ge.append(exchange(names, R, obj))
    idx = {name: i for i, name in enumerate(names)}
    M, S = idx[3], idx[5]
    yield "k>=11", names, ge+[{S: 1, 0: -22}], obj, {}

    def rank_rows(values):
        check(len(values) == R, 'rank values')
        return [{0: a, idx[3, j, 2]: -1} for j, a in enumerate(values, 1)]

    def fixed(m):
        return [{M: 1, 0: -m}, {M: -1, 0: m}]

    def split(cap):
        yield "high", slope_cases(names, 26, cap, 0)[1]
        for i in range(int(cap)+1):
            yield f"low{i}", slope_cases(names, 26, cap, i)[0]

    for k, lo, hi in [(4, 2, 6), (5, 3, 7), (6, 4, 8), (7, 6, 9),
                      (8, 7, 9), (9, 8, 10), (10, 9, 11), (3, 1, 5)]:
        rows = ge+[{S: 1, 0: -2*k}, {S: -1, 0: 2*k}]
        third_column(names, rows, R, k)

        def case(tag, extra, model=None):
            ext, result, upper = names, rows+extra, {}
            if model is not None:
                ext, result, upper = model(names, result)
            return f"k{k} {tag}", ext, result, obj, upper

        if k == 3:
            yield from small_cases(names, rows, obj)
            continue
        yield case(f"m<={lo}", [{M: -1, 0: lo}])
        yield case(f"m>={hi}", [{M: 1, 0: -hi}])

        for m in range(lo+1, hi):
            all_tables = list(profiles(m, k))

            def branch(tag, group, extra=(), t=0):
                check(group, (k, m, tag))
                caps = list(map(max, zip(*(a[2] for a in group))))
                sub = fixed(m)+rank_rows(caps)+list(extra)
                fn = (lambda n, g: local(n, g, m, k, t, group)) if t else None
                return case(f"m{m} {tag}", sub, fn)

            b = k+C(k-2, 2)
            v = 1+C(k, 2)
            if (k, m) in [(5, 6), (6, 7)]:
                yield branch("short", [p for p in all_tables if p[1] <= v], t=v)
                yield branch("long", [p for p in all_tables if p[1] > v])
                continue
            if k == 10:
                yield branch("all", all_tables)
                continue
            for label, lower, upper in [('A', -1, b), ('B', b, v), ('C', v, R), ('D', R, m*k+v)]:
                group = [p for p in all_tables if lower < p[1] <= upper]
                if not group:
                    continue
                t = max(p[1] for p in group) if label != 'D' else 0
                if (k == 4 and m <= 4 or
                    k == 5 and m <= 5 and label == 'A' or
                    k == m == 6 and label in ('A', 'B') or
                    k == m == 7 and label in ('A', 'B') or
                    k == m and k in (8, 9) and label == 'B' or
                    (k, m) == (7, 8) and label == 'C'):
                    cap = Q(19, 10) if m < k else Q(11, 10)
                    for part, extra in split(cap):
                        yield branch(label+" "+part, group, extra, t)
                else:
                    yield branch(label, group, t=t)


def rank_model(m, d, u):
    """Radical part Hom(M,D), with zero or one quotient direction."""
    from itertools import combinations

    check((m, d, u) in [(2, 3, 0), (3, 2, 1)], 'radical model')
    t = m*d+u

    def entry(i, j):
        if i < u:
            return j if j < 2 else None
        if (i-u) % m == j:
            return 2*u+(i-u)//m
        return None

    ranks = [0]
    for q in range(1, t+1):
        pivots = {}
        for I in combinations(range(t), q):
            for j in range(m):
                vec = {(entry(i, j), I[:b]+I[b+1:]): (-1)**b
                       for b, i in enumerate(I) if entry(i, j) is not None}
                while vec:
                    a = min(vec)
                    value = vec[a]
                    if a not in pivots:
                        pivots[a] = {b: Q(x, value) for b, x in vec.items()}
                        break
                    vec = {b: x for b, x in add(vec, pivots[a], 1, -value).items() if x}
        ranks.append(len(pivots))
    return ranks


def strengthen(m, group):
    result = []
    for (u, d), t, vec, p in group:
        if (m, d, u) in [(2, 3, 0), (3, 2, 1)]:
            p = rank_model(m, d, u)
            check(t == len(p)-1, 'model directions')
            vec = list(convolve(3, p))
        result.append(((u, d), t, vec, p))
    return result


def two_plane(names, upper, dim):
    """Bound a_26 and propagate the chord after accounting for a thin plane."""
    from density_check import clear
    idx = {name: i for i, name in enumerate(names)}
    check(dim in (0, 2), 'plane flag')

    def A(q):
        return cycles(R, idx, 2, q, 3)

    def F(q, j):
        return Q(C(R, q-1)-C(R-j, q-1-j), C(R, q))

    def Z(q):
        return dim-F(q, dim)

    rows = [clear(add({0: upper*C(R, 26)}, A(26), 1, -1))]
    bound = upper
    for q in range(27, 41):
        U = bound*Q(q*q, q*q-1)
        gamma = Q(C(R, q+1), C(R, q))
        b = gamma/(R-dim)
        y = b
        for j in range(1, R+1):
            cap = U-Z(q)+Q(C(min(R, dim+j), q+1), C(R, q))
            if not dim:
                rank = F(q, j)
                if j >= 2:
                    rank = min(F(q, j-1)+F(q, 1), rank+Q(C(R-2, q-1), C(R, q)))
                cap = min(cap, j-rank)
            y = max(y, cap/j)
        check(y >= (U-Z(q)+gamma)/R and b <= y < 1, 'plane density')
        c = Q(R, q*(R-q+1))
        s = c*((1-c)*(1-b-y)-c*b*y)/((1-c+c*y)*(1-c+c*b))
        loss = Q(C(R, q), C(R, q-1))-gamma-c*(1-b)/(1-c+c*b)*gamma
        loss -= Z(q-1)-Z(q)
        check(s > 0, 'positive chord')
        row = add(A(q-1), A(q), C(R, q), -(1+s)*C(R, q-1))
        rows.append(clear(add(row, {0: (s*Z(q)+loss)*C(R, q)*C(R, q-1)})))
        bound = Z(q)+(bound-Z(q)+loss)/(1+s)
        bound = Q(-(-bound*10000 // 1), 10000)
    return rows


def small_cases(names, rows, obj):
    idx = {name: i for i, name in enumerate(names)}
    M, E, N = idx[3], idx[4], idx[2]
    split = lambda B, i: slope_cases(names, 26, B, i)[0]
    high = lambda B: slope_cases(names, 26, B, 0)[1]

    def case(label, extra, fn=None):
        ext, ge, cap = names, rows+extra, {}
        if fn:
            ext, ge, cap = fn(ext, ge)
        return "k3 "+label, ext, ge, obj, cap

    def fixed(m):
        return [{M: 1, 0: -m}, {M: -1, 0: m}]

    def rank_rows(values):
        return [{0: a, idx[3, j, 2]: -1} for j, a in enumerate(values, 1)]

    def kernel(options):
        return [add(cycles(R, idx, 2, q, 4),
                    {0: -min(C(R-t, q)+p*C(R-t, q-1) for t, p in options)})
                for q in range(1, R+1)]

    def ell(j):
        return [('left', [{E: -1, 0: j}]), ('right', [{E: 1, 0: -j-1}])]

    B = Q(28, 10)
    yield case("m<=1 high", [{M: -1, 0: 1}]+high(B))
    for i in range(3):
        yield case(f"m<=1 low{i}", [{M: -1, 0: 1}]+split(B, i))
    yield case("m>=5", [{M: 1, 0: -5}])

    full = fixed(2)+rank_rows(list(convolve(3, [0, 6, 6, 2])))+multiple(names, 3, 2)
    yield case("m2 full", full, lambda n, g: layers(n, g, False))
    cross = rank_rows(list(convolve(3, [0, 6, 18, 12, 3])))
    skew_rows = fixed(3)+cross+[add(row, {}, -1) for row in cross]+multiple(names, 1, 1)
    for tag, extra in ell(144):
        yield case("m3 skew "+tag, skew_rows+extra, lambda n, g: layers(n, g, True))

    for m in (2, 3, 4):
        tables = strengthen(m, profiles(m, 3))

        def branch(tag, group, extra=()):
            t = max(p[1] for p in group)
            caps = list(map(max, zip(*(p[2] for p in group))))
            fn = lambda n, g: local(n, g, m, 3, t, group)
            return case(f"m{m} {tag}", fixed(m)+rank_rows(caps)+list(extra), fn)

        def top(u):
            return [p for p in tables if p[0] == (u, 3-u)]

        if m == 4:
            for label, a, b in [('A', -1, 3), ('B', 3, 4), ('C', 4, 12)]:
                yield branch(label, [p for p in tables if a < p[1] <= b])
            continue
        B = Q(2) if m == 2 else Q(14, 10)
        yield branch("high", tables, high(B))
        if m == 2:
            yield branch("low2", tables, split(B, 2))
        low = split(B, 0)
        other = [p for p in tables if p[0] != (2, 1)]
        if m == 2:
            yield branch("low0 other", other, low)
            for dim in (0, 2):
                for a, b in [(0, 172), (172, 175), (175, 185), (185, 200)]:
                    base = low+two_plane(names, Q(b, 100), dim)
                    if a:
                        base += high(Q(a, 100))
                    tag = f"low0 plane{dim}-{b}"
                    if b <= 175:
                        yield branch(tag+" nr", top(2), base+[{N: 1, 0: -1}])
                        for sign, extra in ell(143):
                            yield branch(tag+" "+sign, top(2), base+[{N: -1}]+extra)
                    else:
                        yield branch(tag, top(2), base)
        else:
            for i in range(4):
                group = top(i)
                if i in (1, 0):
                    yield branch(f"low0 u{i}", group, low)
                else:
                    for a, b in [(0, 105), (105, 110), (110, 140)]:
                        base = low+split(Q(b, 100), 0)
                        if a:
                            base += high(Q(a, 100))
                        for sign, extra in ell(144):
                            yield branch(f"low0 u{i}-{b} "+sign, group, base+extra)
            yield branch("low0 other", [p for p in tables if sum(p[0]) < 3], low)

        low = split(B, 1)
        yield branch("low1 other", [p for p in tables if sum(p[0]) < 3], low)
        if m == 2:
            yield branch("low1 u0", top(0), low)
            yield branch("low1 u1", top(1), low+kernel([(5, 4), (4, 2), (3, 0)]))
            yield branch("low1 u2 full", top(2), low+kernel([(4, 2)]))
            table = [0, 5, 6, 2]
            yield branch("low1 u2 small", [((2, 1), 3, top(2)[0][2], table)],
                         low+kernel([(3, 0)]))
        else:
            yield branch("low1 u0", top(0), low)
            yield branch("low1 u1", top(1), low+kernel([(7, 6), (6, 5), (5, 0)]))
            yield branch("low1 u2", top(2), low+kernel([(5, 3), (4, 2), (3, 0)]))
            yield branch("low1 u3", top(3), low+kernel([(3, 3)]))


def verify():
    records = json.loads(lzma.decompress(base64.b85decode(b"".join(CERT.read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems():
        value = replay(R, names, rows, obj, upper, None, (), records.pop(label))
        check(value > 2**R, (label, value))
        values.append((value, label))
    check(len(values) == 142 and not records, "certificate count")
    least, label = min(values)
    print("Rank", R, "k>=3 strict certificates", len(values), "minimum", label, least,
          "floor ppm", 10**6*least//2**R)
    return values


if __name__ == "__main__":
    verify()
