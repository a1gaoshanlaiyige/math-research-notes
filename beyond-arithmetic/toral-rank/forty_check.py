"""PD10 rank 40. Integer dual certificates, with a projected third-column kernel."""
from math import comb

from density_check import extra_knots, strengthen
from dual_check import certify
from flag_check import add, check, contraction_sum, model
from pairs_check import small
from shadow_check import top_image


def third_column(names, ge, r, k):
    """D_q is the dimension of ker d2 in column 3 modulo known subspaces."""
    check(0 <= k <= r, k)
    m = names.index(3)

    def deficit(q):
        return {m: comb(r, q)-comb(r-k, q), names.index((3, q, 2)): -1}

    ge.extend(deficit(q) for q in range(1, r+1))
    for q in range(2, r+1):
        ge.append(add(deficit(q-1), deficit(q), r-q+1, 1-q))


def last_pair(names, ge, obj, r):
    """Only used when m=k=1 and the multiplication from R^3 is nonzero."""
    n, m = names.index(2), names.index(3)
    F = contraction_sum(names, r)
    row = add(obj, {0: 2**r}, 2*r+2, 8-(2*r+2))
    row = add(row, top_image(names, r), 50, -4)
    row = add(row, F, 1, -200)
    for p, j, d in [(2, 1, 20), (2, 2, 11), (4, 1, 13), (6, 1, 9)]:
        t = r+1-d
        ext, more = names[:], ge+[row]
        pos = len(more)
        small(ext, more, r, t, 2, 0)
        a, b, c = (ext.index(k) for k in ("VU", "H4U", "H6U"))
        check(more[pos] == {0: t-1, a: -1, b: -1, c: -1}, "sum constraint")
        more[pos] = {0: (j-1)*r+d-1, {2: a, 4: b, 6: c}[p]: -1}
        yield f"pair p{p} i{j} d{d}", ext, more
        cap = {0: r*2**(r-d), n: 2**(r-d), m: 2**(r-d)}
        row = add(row, add(F, cap, 1, -1), 1, -200)
    yield "pair final", names, ge+[row]


def cases(names, base, obj, r):
    m, s = names.index(3), names.index(5)
    yield "k0 m>=2", names, base+[{s: -1}, {0: -2, m: 1}]
    yield "k>=6", names, base+[{s: 1, 0: -12}]
    for k in range(1, 6):
        ge = base+[{0: 2*k, s: -1}, {0: -2*k, s: 1}]
        third_column(names, ge, r, k)
        yield f"k{k} m>k", names, ge+[{m: 1, 0: -k-1}]
        if k > 1:
            yield f"k{k} m<=k", names, ge+[{m: -1, 0: k}]
            continue
        ge.extend([{0: 1, m: -1}, {0: -1, m: 1}])
        yield "pair zero", names, ge+[{names.index((3, q, 2)): -1} for q in range(1, r+1)]
        ge.extend([{0: -comb(r-1, q-1), names.index((3, q, 2)): 1}
                   for q in range(1, r+1)])
        yield from last_pair(names, ge, obj, r)


def main():
    r = 40
    names, ge, obj = model(r, through_d3=True)
    strengthen(names, ge, r)
    extra_knots(names, ge, r)
    results = []
    for label, ext, more in cases(names, ge, obj, r):
        value = certify(ext, more, obj, r)
        check(value > 2**r, (label, value))
        results.append((value, label))
        print(label, 10000*value//2**r)
    print(len(results), "integer certificates. Minimum:", min(results))


if __name__ == "__main__":
    main()
