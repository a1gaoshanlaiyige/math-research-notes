"""Exact exterior-algebra and small Hirsch-complex checks for ODD.md."""
from fractions import Fraction
from itertools import combinations
from math import comb


def add(col, i, c):
    if c:
        col[i] = col.get(i, 0) + c
        if not col[i]:
            del col[i]


def rank(cols):
    basis = {}
    for col in cols:
        x = {i: Fraction(c) for i, c in col.items() if c}
        while x:
            j = min(x)
            a = x[j]
            if j not in basis:
                basis[j] = {i: c / a for i, c in x.items()}
                break
            for i, c in basis[j].items():
                add(x, i, -a*c)
    return len(basis)


def subset_sign(mask, i):
    return (-1)**((mask & ((1 << i)-1)).bit_count())


def contract(mask, h):
    # Each complete pair has adjacent indices, so its removal has sign +.
    return {mask ^ (3 << 2*i): 1 for i in range(h)
            if mask & (3 << 2*i) == (3 << 2*i)}


def wedge(col, vector):
    out = {}
    for mask, c in col.items():
        for i, v in vector.items():
            if not (mask >> i) & 1:
                add(out, mask | (1 << i), c * v * subset_sign(mask, i))
    return out


def isotropic_wedges(pairs):
    if not pairs:
        yield {0: 1}
        return
    i, *rest = pairs
    for col in isotropic_wedges(rest):
        yield col
        yield wedge(col, {2*i: 1})
        yield wedge(col, {2*i+1: 1})
    for j in rest:
        for col in isotropic_wedges([u for u in rest if u != j]):
            yield wedge(wedge(col, {2*i: 1, 2*j: 1}), {2*i+1: 1, 2*j+1: -1})


def check_exterior(h):
    n = 2*h
    wedges = list(isotropic_wedges(list(range(h))))
    for col in wedges:
        y = {}
        for mask, c in col.items():
            for key, sign in contract(mask, h).items():
                add(y, key, sign*c)
        assert not y
    dims = []
    for q in range(n+1):
        cols = [x for x in wedges if next(iter(x)).bit_count() == q]
        rq = rank(cols)
        contraction = (contract(sum(1 << i for i in indices), h)
                       for indices in combinations(range(n), q))
        assert rq == comb(n, q) - rank(contraction)
        if q <= h:
            dims.append(rq)
        else:
            assert rq == 0
    assert sum(dims) == comb(n+1, h)
    print("symplectic rank", n, "isotropic span", dims, "ratio", Fraction(2*sum(dims), 2**n))


def differential(key, h, r):
    # Basis in C: unit, x, z, w_i, h_i and m_i. The two models
    # differ by even shifts only, so signs are the same.
    a, i, mask = key
    out = {}
    if a == "h":
        out["m", i, mask] = 1
    if a not in ("1", "x", "h"):
        return out
    for j in range(r):
        if not ((mask >> j) & 1):
            continue
        smaller = mask ^ (1 << j)
        c = subset_sign(mask, j)
        if a == "1":
            add(out, ("w", j, smaller), c)
        elif a == "x":
            add(out, ("m", j, smaller), c)
        elif i < 2*h and j == (i ^ 1):
            add(out, ("z", -1, smaller), -c * (-1)**i)
    return out


def check_model(h, r):
    def columns():
        labels = [(a, -1) for a in ("1", "x", "z")]
        labels += [(a, i) for a in ("w", "h", "m") for i in range(r)]
        for a, i in labels:
            for mask in range(2**r):
                col = differential((a, i, mask), h, r)
                twice = {}
                for target, c in col.items():
                    for key, v in differential(target, h, r).items():
                        add(twice, key, c*v)
                assert not twice
                yield col

    kappa = comb(2*h+1, h) * 2**(r-2*h)
    total = (3+3*r)*2**r - 2*rank(columns())
    assert total == (r-1)*2**r + 2 + 2*kappa
    for mask in range(2**r):
        reduced = differential(("x", -1, mask), h, r)
        for i in range(r):
            if (mask >> i) & 1:
                col = differential(("h", i, mask ^ (1 << i)), h, r)
                for key, c in col.items():
                    add(reduced, key, -subset_sign(mask, i)*c)
        assert reduced == {("z", -1, k): 2*c for k, c in contract(mask, h).items()}


if __name__ == "__main__":
    count = 0
    for h in range(1, 5):
        check_exterior(h)
        for r in range(2*h, 9):
            check_model(h, r)
            count += 1
    print("Hirsch matrices checked:", count)
    for r in range(3, 13):
        # The two lines in section 5 use the coordinate pairs (a,b), (a,c).
        sizes = [sum((m & pair) == pair for m in range(2**r))
                 for pair in (0b011, 0b101)]
        assert sizes == [2**(r-2)] * 2
        paired = sum((m & 0b011) != 0b011 and (m & 0b101) != 0
                     for m in range(2**r))
        assert 2 * paired == 2 * (2**r - sum(sizes)) == 2**r
    print("Two-line middle column checked for ranks 3 through 12.")
