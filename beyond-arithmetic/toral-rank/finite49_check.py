"""Check the rank 49 and 50 certificates from scratch with integer arithmetic."""
from functools import lru_cache
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import base64
import json
import lzma

from density_check import clear
from dual_check import _integer_bound, _integer_rows
from kernel49_check import active, double, offer
from relaxation_check import add, check
from transfer_check import Fourth, load_model, branches


def certificate(R):
    check(R in (49, 50), R)
    return Path(__file__).with_name(f"finite49-{R}.cert")


def window(R, idx, a, b):
    """Interior coordinates of Delta, multiplied by R*(R+1)."""
    d = b-a-1
    V = [{} for _ in range(R+d+1)]
    for p in range(a, b-1):
        for page in range(2, b+1-p):
            for q in range(page-1, R+1):
                i = p-a+q
                key = min((p, q, page), (10-p-page, R+page-1-q, page))
                V[i] = add(V[i], {idx[key]: 1})
    U = []
    for i in range(R+d):
        if i < d:
            term = add(V[i], {}, (R+1)*(R-i))
        elif i >= R:
            term = add(V[i+1], {}, (R+1)*(i+1-d))
        else:
            term = add(V[i], V[i+1], (R-i)*(R-i+d), (i+1-d)*(i+1))
        U.append(term)
    for i in range(1, R+d):
        yield add(V[i], add(U[i-1], U[i]), R*(R+1), -1)


def cycles(R, idx, p, q, t):
    """Cycles through differential d_(t-1), modulo the initial column zero."""
    row = {idx[p]: comb(R, q)}
    if p == 2:
        row[0] = R*comb(R, q)-comb(R, q+1)
    for j in range(2, t):
        key = min((p, q, j), (10-p-j, R+j-1-q, j))
        if key in idx:
            row = add(row, {idx[key]: -1})
    return row


def late(R, idx):
    """Include incoming boundaries in lifted cycles at p=4,5."""
    for p in (2, 3, 4, 5):
        def denominator(q):
            return R*comb(R, q)-comb(R, q+1) if p == 2 else comb(R, q)
        for t in range({2: 5, 3: 5, 4: 4, 5: 3}[p], 10-p):
            for q in range(1+(p == 2), R+1):
                yield add(cycles(R, idx, p, q-1, t), cycles(R, idx, p, q, t),
                          denominator(q), -denominator(q-1))


def single(R, idx):
    """A complementary contraction vanishes on the middle column of E3."""
    def M(q):
        return (R-1)*comb(R-1, q)-comb(R-1, q+1)
    for q in range(3, R+1):
        lower = add(cycles(R, idx, 2, q, 3), cycles(R, idx, 2, q-1, 4), 1, -1)
        for i in range(max(1, q-12), q):
            yield add(cycles(R, idx, 2, i, 3), lower, M(q), -M(i))


def shadow(R, idx, start, cap=Q(3, 4)):
    """Cases with a small normalized second-column kernel."""
    first = clear(add({0: cap*comb(R, start)}, cycles(R, idx, 2, start, 3), 1, -1))
    low = [first]
    for q in range(start+1, R):
        c = Q(R, q*(R-q+1))
        b = cap*Q(q*(start+1), start*(q+1))
        check(b < 1, 'small kernel')
        low.append(clear(add(cycles(R, idx, 2, q-1, 3), cycles(R, idx, 2, q, 3),
                             comb(R, q)*(1-c+c*b), -comb(R, q-1)*(1-Q(1, q*q))**2)))
    return low, [add(first, {}, -1)]


def systems(R):
    """All branches with m+k >= 2. Targets and caps in raw coordinates."""
    names, ge, obj = load_model(R, False, search=False)
    idx = {name: i for i, name in enumerate(names)}
    ge.extend(late(R, idx))
    for a in range(2, 7):
        for b in range(a+2, 9):
            if a+b <= 10:
                ge.extend(row for row in window(R, idx, a, b) if min(row.values(), default=0) < 0)
    m = idx[3]

    def fixed(val):
        return [{0: val, m: -1}, {0: -val, m: 1}]

    def reduced(val, c):
        return [{0: val*(comb(R, q)-comb(R-c, q)), idx[3, q, 2]: -1}
                for q in range(1, R+1)]

    def new(label, extra):
        return label, names, rows+extra, obj, {}

    for label, ext, rows, upper in branches(names, ge, obj, R, False):
        if label == "k1 line":
            yield new(label, active(names, 2, 1, 1, 1, s=1))
        elif R == 50 and label == "products":
            for case, extra in zip(["small", "large"], shadow(R, idx, R//2)):
                yield new("products "+case, list(single(R, idx))+extra)
        elif label == "products" or label.startswith("p"):
            yield label, ext, rows+list(single(R, idx)), obj, upper
        elif label == "k2 high":
            yield new("k2 m>=4", [{m: 1, 0: -4}])
            yield new("k2 m3 c<=1", fixed(3)+reduced(3, 1))
            for d in range(3):
                yield new(f"k2 m3 d{d}", fixed(3)+active(names, 3, 2, 2, d,
                                                         s=3 if d == 1 else 4))
        elif label == "k2 low":
            yield new("k2 m0", [{m: -1}])
            yield new("k2 m1 c<=1", fixed(1)+reduced(1, 1))
            yield new("k2 m1 c2", fixed(1)+active(names, 1, 2, 2, 0, exact=True)
                      +list(double(names)))
            yield new("k2 m2 c<=1", fixed(2)+reduced(2, 1))
            yield new("k2 m2 d0 s<=3", fixed(2)+active(names, 2, 2, 2, 0, s=3))
            yield new("k2 m2 d0 s4", fixed(2)+active(names, 2, 2, 2, 0, exact=True)
                      +list(offer(names)))
            yield new("k2 m2 d1 s<=2", fixed(2)+active(names, 2, 2, 2, 1, s=2))
            exact = fixed(2)+active(names, 2, 2, 2, 1, s=3, exact=True)
            for case, extra in zip(["small", "large"], shadow(R, idx, R//2)):
                yield new("k2 m2 d1 s3 "+case, exact+extra)
            yield new("k2 m2 d2", fixed(2)+active(names, 2, 2, 2, 2))
        elif label.endswith("low") and label != "k7 low":
            k = int(label[1])
            check(3 <= k <= 6, label)
            yield new(f"k{k} m<k", [{m: -1, 0: k-1}])
            yield new(f"k{k} m=k c<k", fixed(k)+reduced(k, k-1))
            for d in range(k+1):
                extra = fixed(k)+active(names, k, k, k, d)
                if R == 50 and k == 3 and d == 1:
                    for case, part in zip(["small", "large"], shadow(R, idx, R//2)):
                        yield new(f"k{k} m=k d{d} "+case, extra+part)
                else:
                    yield new(f"k{k} m=k d{d}", extra)
        else:
            yield label, ext, rows, obj, upper


@lru_cache(maxsize=5000)
def interpolation(R, e, triples):
    check(type(e) is int and 2 <= e < R, "transfer index")
    check(all(len(t) == 3 and all(type(i) is int for i in t) for t in triples), "nodes")
    return column(R).transfer(e, triples)


@lru_cache(maxsize=1)
def column(R):
    return Fourth(load_model(R, False, search=False)[0], R)


def verify(R):
    records = json.loads(lzma.decompress(base64.b85decode(b"".join(
        certificate(R).read_bytes().split()))))
    values = []
    for label, names, rows, obj, upper in systems(R):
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
    check(len(values) == {49: 64, 50: 66}[R] and not records, "certificate count")
    least, label = min(values)
    print("Rank", R, "strict certificates", len(values), "minimum", label, least,
          "floor ppm", 10**6*least//2**R)


if __name__ == "__main__":
    for rank in (49, 50):
        verify(rank)
