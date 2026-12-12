"""Finite checks for KOSZUL.md. Only the standard library is required."""
from fractions import Fraction
from itertools import permutations, product
from math import comb


def formal_tables():
    for r, v1, v2, d, limit in [(17, 32, 544, 8, 536), (20, 38, 760, 9, 751)]:
        assert comb(d, 2) < v1 <= comb(d + 1, 2)
        assert r * v1 - d == limit < v2
        print("r =", r, "formal v2 =", v2, "upper bound =", limit)


def coordinate_checks():
    # W acts on a_j with k_j independent nonzero entries, all target
    # coordinates distinct. Any P has image dimension equal to the sum
    # of k_j over its coordinate support. The defect is thus explicit.
    count = 0
    for r in range(2, 21):
        for beta in [Fraction(1, 2), Fraction(1), Fraction(3, 2),
                     Fraction(3), Fraction(r), Fraction(r + 1)]:
            for thresholds in [(0,), (1,), (2, r), (0, 2, r // 2, r), tuple(range(r + 1))]:
                defect = sum(max(0, 1 - k / beta) for k in thresholds)
                last = len(thresholds)
                for q in range(1, r + 1):
                    fq = Fraction(sum(comb(r - k, q) for k in thresholds), comb(r, q))
                    theta = beta * (r - 1) / ((r - q + 1) * ((q - 1) * beta + r - q))
                    assert fq <= (1 - theta) * last + theta * defect
                    last = fq
                    count += 1
    print("Contraction inequalities in coordinate models:", count)


def act(word, x):
    """Signed output of an exterior word. (True, i) creates index i."""
    sign = 1
    for create, i in reversed(word):
        bit = 1 << i
        if bool(x & bit) == create:
            return 0, None
        sign *= (-1) ** ((x & (bit - 1)).bit_count())
        x ^= bit
    return sign, x


def psi(r, a, b, up):
    # Input is the matrix unit with row a, column b.
    for i in range(r):
        s, u = act([(up, i)], a)
        t, v = act([(up, i)], b)
        if s * t:
            yield s * t, u, v


def check_psi():
    count = 0
    for r in range(2, 9):
        for a, b in product(range(1 << r), repeat=2):
            q = a.bit_count()
            if b.bit_count() != q:
                continue
            coeff = {(a, b): 2 * q - r}
            for up, sign in [(True, 1), (False, -1)]:
                for s, u, v in psi(r, a, b, up):
                    for t, h, k in psi(r, u, v, not up):
                        coeff[h, k] = coeff.get((h, k), 0) + sign * s * t
            assert not any(coeff.values())
            count += 1
    print("Contraction commutator on matrix units:", count)


def check_fourth():
    # Verify the CAR normal-ordering formula on every exterior basis
    # element, including repeated indices, after multiplying by 24.
    orders = [(p, (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i+1:]))
              for p in permutations(range(4))]
    count = 0
    for r in (2, 3, 4, 5):
        for i, j, k, l in product(range(r), repeat=4):
            w = [(True, i), (False, j), (True, k), (False, l)]
            terms = [(24, w), (-6 * ((i == j) * (k == l) + (i == l) * (j == k)), [])]
            terms += [(-s, [w[t] for t in p]) for p, s in orders]
            for h, a, b in [(i == j, k, l), (k == l, i, j), (j == k, i, l),
                            (-(i == l), k, j)]:
                if h:
                    terms += [(-12*h, [(True, a), (False, b)]), (6*h*(a == b), [])]
            traces = [0] * (r + 1)
            for x in range(1 << r):
                coeff = {}
                for z, word in terms:
                    s, y = act(word, x)
                    coeff[y] = coeff.get(y, 0) + s * z
                assert not any(coeff.values())
                s, y = act(w, x)
                if y == x:
                    traces[x.bit_count()] += s
                count += 1
            for q, t in enumerate(traces):
                val = comb(r-2, q-2) if q >= 2 and i == j and k == l else 0
                val += comb(r-2, q-1) if q >= 1 and i == l and j == k else 0
                assert t == val
    print("Fourth-order exterior identities:", count)


if __name__ == "__main__":
    formal_tables()
    coordinate_checks()
    check_psi()
    check_fourth()
