"""Rank 53, b_5 >= 6. See MOVING53.md for the case reductions."""
import base64
import json
import lzma
from fractions import Fraction as Q
from pathlib import Path

from density_check import clear
from finite49_check import cycles
from four51_check import replay
from hn53_check import S as slope_cases
from kernel49_check import C, multiple
from moving51_check import skew
from relaxation_check import add, check
from transfer_check import third_column
from wide_check import common, exchange

R = 53
CERT = Path(__file__).with_name("moving53.cert")


def third_split(idx, cap):
    """At q=26. The lower branch assumes no common annihilator in H^3."""
    def cycle(q):
        return {idx[3]: C(R, q), idx[3, q, 2]: -1}

    low = [clear(add({0: cap*C(R, 26)}, cycle(26), 1, -1))]
    high = [add(low[0], {}, -1)]
    bound = cap
    for q in range(27, 39):
        c = Q(R, q*(R-q+1))
        y = bound/R
        for d in range(1, R+1):
            rank = Q(C(R, q-1)-C(R-d, q-1-d), C(R, q))
            y = max(y, min(d-rank, bound)/d)
        check(0 < y < 1 and 0 < c < 1, 'third column slope')
        s = c*(1-y)/(1-c+c*y)
        low.append(clear(add(cycle(q-1), cycle(q), C(R, q), -(1+s)*C(R, q-1))))
        bound = Q(-(-(bound/(1+s))*10000 // 1), 10000)
    return low, high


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


def profiles(m, k, omit=False):
    for d in range(k+1):
        for u in range(k-d+1):
            if (m, k, u) == (2, 3, 3) or (omit and (u, d) == (2, 1)):
                continue
            b = u+C(u-2, 2)
            tables = [[min(2*u*C(b, j-1), m*C(b, j)) for j in range(b+1)]]
            if 3 <= u <= m and (m, k) != (3, 3):
                tables.append(skew(m, u))
            for p in tables:
                b = len(p)-1
                check(b <= R, 'quotient directions')
                if b+m*d <= R:
                    yield list(convolve(k, lift(m, d, p)))
                else:
                    yield [min(m*C(R, j), a+d*C(R, j-1))
                           for j, a in enumerate(convolve(u, p), 1)]


def systems():
    names, ge, obj = common(R)
    ge.append(exchange(names, R, obj))
    idx = {name: i for i, name in enumerate(names)}
    M, S = idx[3], idx[5]
    yield "k>=10", names, ge+[{S: 1, 0: -20}], obj, {}

    def ranks(values, exact=False):
        check(len(values) == R, len(values))
        result = [{0: a, idx[3, j, 2]: -1} for j, a in enumerate(values, 1)]
        if exact:
            result += [{i: -x for i, x in row.items()} for row in result]
        return result

    def fixed(m):
        return [{M: 1, 0: -m}, {M: -1, 0: m}]

    def caps(m, k, omit=False):
        return ranks(list(map(max, zip(*profiles(m, k, omit)))))

    kernel = [add(cycles(R, idx, 2, q, 4), {0: -C(R-3, q)})
              for q in range(1, R+1)]

    # Each tuple gives the two end intervals for m.
    for k, lo, hi in [(3, 1, 5), (4, 2, 6), (5, 3, 7), (6, 5, 7),
                      (7, 6, 8), (8, 7, 9), (9, 8, 10)]:
        rows = ge+[{S: 1, 0: -2*k}, {S: -1, 0: 2*k}]
        third_column(names, rows, R, k)

        def branch(label, extra):
            return f"k{k} {label}", names, rows+extra, obj, {}

        yield branch(f"m<={lo}", [{M: -1, 0: lo}])
        if k != 6:
            yield branch(f"m>={hi}", [{M: 1, 0: -hi}])

        for m in range(lo+1, hi+int(k == 6)):
            key = k, m
            label = f"m{m}"
            if key == (6, 7):
                label, core = "m>=7", [{M: 1, 0: -7}]
            else:
                core = fixed(m)+caps(m, k)
            if key == (9, 9):
                yield branch(label, core)
                continue
            cap = Q(11, 10)
            if m < k:
                cap = Q(19, 10)
            if key == (3, 3):
                cap = Q(13, 10)
            if k == 6:
                cap = Q(4, 5)
            yield branch(label+" high", core+slope_cases(names, 25, cap, 0)[1])
            for d0 in range(int(cap)+1):
                main = core+slope_cases(names, 25, cap, d0)[0]
                case = label+f" low{d0}"
                if key == (3, 2) and d0:
                    yield branch(case+" radical", main+kernel)
                    yield branch(case+" other", main+caps(m, k, True))
                    continue
                if key != (3, 3) and (d0 or not (4 <= k <= 7 and m >= k)):
                    yield branch(case, main)
                    continue
                cap3 = {(4, 5): Q(13, 10), (5, 6): Q(11, 10), (6, 7): Q(1)}.get(key, Q(9, 10))
                low, high = third_split(idx, cap3)
                yield branch(case+" large", main+high)
                yield branch(case+" small", main+low)
                if cap3 > 1:
                    yield branch(case+" null", main+caps(m-1, k))

        if k == 3:
            full = fixed(2)+ranks(list(convolve(3, [0, 6, 6, 2])))+multiple(names, 3, 2)
            cap = Q(19, 10)
            yield branch("m2 full high", full+slope_cases(names, 25, cap, 0)[1])
            yield branch("m2 full low0", full+slope_cases(names, 25, cap, 0)[0])
            yield branch("m2 full low1", full+slope_cases(names, 25, cap, 1)[0]+kernel)
            cross = list(convolve(3, [0, 6, 18, 12, 3]))
            core = fixed(3)+ranks(cross, True)+multiple(names, 1, 1)
            for q in range(4, R+1):
                offer = add(cycles(R, idx, 2, q-1, 4), cycles(R, idx, 2, q-2, 4), 4, 3)
                core.append(add(offer, {idx[2, q, 3]: 1}, 1, -1))
            low, high = slope_cases(names, 26, Q(9, 10), 0)
            yield branch("m3 skew high", core+high)
            yield branch("m3 skew low0", core+low)


def verify():
    records = json.loads(lzma.decompress(base64.b85decode(b"".join(CERT.read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems():
        value = replay(R, names, rows, obj, upper, None, (), records.pop(label))
        check(value > 2**R, (label, value))
        values.append((value, label))
    check(len(values) == 69 and not records, "certificate count")
    least, label = min(values)
    print("Rank", R, "k>=3 strict certificates", len(values), "minimum", label, least,
          "floor ppm", 10**6*least//2**R)
    return values


if __name__ == "__main__":
    verify()
