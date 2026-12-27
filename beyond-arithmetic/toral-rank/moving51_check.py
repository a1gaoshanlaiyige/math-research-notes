"""秩 51，k≥3 的整数证书。几何不等式和分支覆盖见 MOVING51.md。"""
import base64
import json
import lzma
from pathlib import Path

from dual_check import _integer_bound, _integer_rows
from finite49_check import interpolation, late, window
from kernel49_check import C, multiple
from relaxation_check import check
from transfer_check import load_model, third_column


R = 51
CERT = Path(__file__).with_name("moving51.cert")


def skew(m, u):
    """共同超平面模型，补上一条方向。"""
    check(3 <= u <= m, (u, m))
    w = C(u, 2)
    return [u*C(w, j-1)+min(u*C(w, j-1), u*C(w, j)+(m-u)*C(w, j-1))
            for j in range(w+2)]


def lift(m, d, p):
    """把非退化商的上界 p 扩展到含 d 维根基的乘法表。"""
    b, e = len(p)-1, m*d
    check(b+e <= R and all(0 <= a <= m*C(b, i) for i, a in enumerate(p)),
          (b, e, p))
    return [sum(a*C(e, j-i)+min((m*C(b, i)-a)*C(e, j-i),
                                d*C(b, i)*C(e, j-i-1))
                for i, a in enumerate(p)) for j in range(b+e+1)]


def profiles(m, k):
    """两个单列出的低维分支在此剔除，其余分支只取秩上界。"""
    for d in range(k+1):
        for u in range(k-d+1):
            if (m, k, u) != (2, 3, 3):
                b = u+C(u-2, 2)
                p = [min(2*u*C(b, j-1), m*C(b, j)) for j in range(b+1)]
                yield lift(m, d, p)
            if 3 <= u <= m and (m, k) != (3, 3):
                yield lift(m, d, skew(m, u))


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


def caps(m, k):
    return list(map(max, zip(*(convolve(k, p) for p in profiles(m, k)))))


def systems():
    names, ge, obj = load_model(R, False, search=False)
    idx = {name: i for i, name in enumerate(names)}
    ge.extend(late(R, idx))
    for a in range(2, 7):
        for b in range(a+2, 9):
            if a+b <= 10:
                ge.extend(row for row in window(R, idx, a, b) if min(row.values(), default=0) < 0)

    M, S = idx[3], idx[5]
    yield "k>=9", names, ge+[{S: 1, 0: -18}], obj, {}

    def ranks(values, exact=False):
        check(len(values) == R, len(values))
        result = [{0: a, idx[3, j, 2]: -1} for j, a in enumerate(values, 1)]
        if exact:
            result += [{i: -x for i, x in row.items()} for row in result]
        return result

    def fixed(m):
        return [{M: 1, 0: -m}, {M: -1, 0: m}]

    for k in range(3, 9):
        rows = ge+[{S: 1, 0: -2*k}, {S: -1, 0: 2*k}]
        third_column(names, rows, R, k)

        def branch(label, extra):
            return f"k{k} {label}", names, rows+extra, obj, {}

        lo = 1 if k == 3 else (k if k == 8 else k-1)
        hi = k+2 if k <= 5 else k+1
        yield branch(f"m<={lo}", [{M: -1, 0: lo}])
        yield branch(f"m>={hi}", [{M: 1, 0: -hi}])
        for m in range(lo+1, hi):
            yield branch(f"m{m}", fixed(m)+ranks(caps(m, k)))

        if k == 3:
            full = list(convolve(3, [0, 6, 6, 2]))
            yield branch("m2 full", fixed(2)+ranks(full)+multiple(names, 3, 2))
            cross = list(convolve(3, [0, 6, 18, 12, 3]))
            yield branch("m3 skew", fixed(3)+ranks(cross, True)+multiple(names, 1, 1))


def verify():
    records = json.loads(lzma.decompress(base64.b85decode(b"".join(CERT.read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems():
        ncols, nrows, weights, additions = records.pop(label)
        check((len(names), len(rows)) == (ncols, nrows), label)
        dual = [0]*nrows
        for i, w in weights:
            check(type(i) is int and 0 <= i < nrows and not dual[i], "row index")
            dual[i] = w
        for w, e, triples in additions:
            rows.append(interpolation(R, e, tuple(map(tuple, triples))))
            dual.append(w)
        objective, scaled, scale, used = _integer_rows(names, rows, obj, R)
        value = _integer_bound(names, R, scaled, objective, scale, used, dual,
                               {2: R}, upper, integer=True)
        check(value > 2**R, (label, value))
        values.append((value, label))
    check(len(values) == 24 and not records, "certificate count")
    least, label = min(values)
    print("Rank", R, "k>=3 strict certificates", len(values), "minimum", label, least,
          "floor ppm", 10**6*least//2**R)
    return values


if __name__ == "__main__":
    verify()
