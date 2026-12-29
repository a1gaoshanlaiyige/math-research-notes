"""Rank 54, b_5 >= 6. See MOVING54.md for the case reductions."""
import base64
import json
import lzma
from fractions import Fraction as Q
from pathlib import Path

from finite49_check import cycles
from four51_check import replay
from hn54_check import S as slope_cases
from kernel49_check import C, multiple
from moving51_check import skew
from relaxation_check import add, check
from transfer_check import third_column
from wide_check import common, exchange

R = 54
CERT = Path(__file__).with_name("moving54.cert")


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

    for k, lo, hi in [(3, 1, 5), (4, 2, 6), (5, 3, 7), (6, 4, 8),
                      (7, 6, 9), (8, 7, 9), (9, 8, 10), (10, 9, 11)]:
        rows = ge+[{S: 1, 0: -2*k}, {S: -1, 0: 2*k}]
        third_column(names, rows, R, k)

        def case(tag, extra, model=None):
            ext, result, upper = names, rows+extra, {}
            if model is not None:
                ext, result, upper = model(names, result)
            return f"k{k} {tag}", ext, result, obj, upper

        if k == 3:
            for part, extra in split(Q(5, 2)):
                yield case(f"m<=1 {part}", [{M: -1, 0: 1}]+extra)
        else:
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

            if (k, m) == (3, 2):
                for part, extra in split(Q(19, 10)):
                    if part == "low1":
                        kernel = [add(cycles(R, idx, 2, q, 4), {0: -C(R-3, q)})
                                  for q in range(1, R+1)]
                        group = [p for p in all_tables if p[0] == (2, 1)]
                        yield branch(part+" radical", group, extra+kernel, 4)
                        rest = [p for p in all_tables if p[0] != (2, 1)]
                        yield branch(part+" other", rest, extra, 6)
                    else:
                        yield branch(part+" short", [p for p in all_tables if p[1] <= 5], extra, 5)
                        yield branch(part+" long", [p for p in all_tables if p[1] > 5], extra, 6)
            elif (k, m) == (3, 3):
                for part, extra in split(Q(14, 10)):
                    if part == "low1":
                        for table in all_tables:
                            if sum(table[0]) == k:
                                yield branch(part+f" u{table[0][0]}", [table], extra, table[1])
                        rest = [p for p in all_tables if sum(p[0]) < k]
                        yield branch(part+" other", rest, extra)
                    else:
                        yield branch(part+" short", [p for p in all_tables if p[1] <= 5], extra, 5)
                        yield branch(part+" long", [p for p in all_tables if p[1] > 5], extra, 9)
            elif m < k and k <= 5:
                for part, extra in split(Q(19, 10)):
                    yield branch(part, all_tables, extra)
            elif m < k or k == 10:
                yield branch("all", all_tables)
            else:
                t = 1+C(k, 2)
                short = [p for p in all_tables if p[1] <= t]
                long = [p for p in all_tables if p[1] > t]
                if m == k and k <= 8:
                    cap = Q(14, 10) if k == 4 else Q(11, 10)
                    for part, extra in split(cap):
                        yield branch("short "+part, short, extra, t)
                        if k in (5, 8):
                            yield branch("long "+part, long, extra)
                else:
                    yield branch("short", short, t=t)
                if m != k or k not in (5, 8):
                    yield branch("long", long, t=16 if (k, m) == (4, 4) else 0)

        if k == 3:
            full = fixed(2)+rank_rows(list(convolve(3, [0, 6, 6, 2])))+multiple(names, 3, 2)
            yield case("m2 full", full, lambda n, g: layers(n, g, False))
            cross = rank_rows(list(convolve(3, [0, 6, 18, 12, 3])))
            core = fixed(3)+cross+[add(row, {}, -1) for row in cross]+multiple(names, 1, 1)
            yield case("m3 skew", core, lambda n, g: layers(n, g, True))


def verify():
    records = json.loads(lzma.decompress(base64.b85decode(b"".join(CERT.read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems():
        value = replay(R, names, rows, obj, upper, None, (), records.pop(label))
        check(value > 2**R, (label, value))
        values.append((value, label))
    check(len(values) == 81 and not records, "certificate count")
    least, label = min(values)
    print("Rank", R, "k>=3 strict certificates", len(values), "minimum", label, least,
          "floor ppm", 10**6*least//2**R)
    return values


if __name__ == "__main__":
    verify()
