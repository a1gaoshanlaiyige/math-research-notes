"""Exact small checks for FREE16.md. Uses the Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def sign(n):
    return (-1)**(n % 2)


def bits(mask, d):
    return [i for i in range(d) if mask & (1 << i)]


def wedge_sign(mask, i):
    return sign((mask & ((1 << i)-1)).bit_count())


def psi_sign(mask, d):
    k = mask.bit_count()
    return sign(d*k-comb(k, 2)-sum(i+1 for i in bits(mask, d)))


def signs():
    cases = 0
    for d in range(2, 11, 2):
        all_bits = (1 << d)-1
        for mask in range(1 << d):
            # Each coefficient of (l_i + a_i with the graded sign) Psi.
            for i in bits(all_bits ^ mask, d):
                extended = mask | (1 << i)
                exterior = all_bits ^ mask
                check(psi_sign(extended, d)*wedge_sign(exterior, i)
                      + sign(exterior.bit_count())*psi_sign(mask, d)
                      * wedge_sign(mask, i) == 0)
        for i in range(d):
            for subset in range(1 << i):
                # Derivatives hitting B in the left and right terms of (8).
                chosen = bits(subset, d)
                other = bits(((1 << i)-1) ^ subset, d)
                left = sign(sum(1+sum(k > j for k in chosen) for j in other))
                missing = all_bits ^ subset ^ (1 << i)
                check(left == psi_sign(missing, d))
                right = sign(d-1-i+sum(d-1-i+sum(k > j for k in other)
                                       for j in chosen))
                check(right == -psi_sign(subset, d)*wedge_sign(all_bits ^ subset, i))
                cases += 1
    print("Two-sided sign comparisons:", cases)


def shift(p, i, step):
    z = list(p)
    z[i] += step
    return tuple(z)


def rows(terms, dual=False, homotopy=False):
    out = Counter()
    for (p, mask), c in terms.items():
        d = len(p)
        if homotopy:
            active = [i for i in range(d)
                      if p[i] or bool(mask & (1 << i)) != dual]
            indices = active[-1:]
        else:
            indices = range(d)
        for i in indices:
            # Both row differentials add an exterior factor, both inverses
            # remove it. A divided-power derivative carries no multiplicity.
            if bool(mask & (1 << i)) != homotopy:
                continue
            step = 1 if homotopy != dual else -1
            if not p[i] and step < 0:
                continue
            out[shift(p, i, step), mask ^ (1 << i)] += c*wedge_sign(mask, i)
    return out


def row_homotopies():
    for d in (2, 4, 6):
        for p in product(range(3), repeat=d):
            if not 1 <= sum(p) <= 3:
                continue
            for mask, dual in product(range(1 << d), (False, True)):
                x = {(p, mask): 1}
                lhs = rows(rows(x, dual), dual, True)
                lhs.update(rows(rows(x, dual, True), dual))
                lhs.subtract(x)
                check(not any(lhs.values()))


# A state records (degree in y, degree in x, auxiliary exterior set,
# coefficient exterior set). The a_i are ordinary wedge on the latter.
def differential(terms, horizontal=True):
    out = Counter()
    for (p, q, u, v), c in terms.items():
        for i in range(len(p)):
            b = 1 << i
            r = shift(p, i, 1) if horizontal else p
            s = q if horizontal else shift(q, i, 1)
            if not u & b:
                out[r, s, u | b, v] += c*wedge_sign(u, i)
            if horizontal and not v & b:
                out[r, s, u, v | b] += c*sign(u.bit_count())*wedge_sign(v, i)
    return Counter({k: c for k, c in out.items() if c})


def solve(target):
    check(not differential(target))
    out = Counter()
    residual = target.copy()
    while residual:
        top = max(u.bit_count() for p, q, u, v in residual)
        correction = Counter()
        for (p, q, u, v), c in residual.items():
            if u.bit_count() != top:
                continue
            for i in bits(u, len(p)):
                if p[i]:
                    f = F(p[i], sum(p)+len(p)-top)
                    correction[shift(p, i, -1), q, u ^ (1 << i), v] += (
                        c*f*wedge_sign(u, i))
        residual.subtract(differential(correction))
        residual = Counter({k: c for k, c in residual.items() if c})
        check(all(u.bit_count() < top for p, q, u, v in residual))
        out.update(correction)
    check(differential(out) == target)
    return out


def comparison():
    # Test the bridge of Section 5.1 on B(y) = a(y) y_j e_V.
    cases = 0
    for d in (2, 4, 6):
        zero, top = (0,)*d, (1 << d)-1
        for j, subset in product(range(d), range(1 << d)):
            target = Counter()
            for i in bits(top ^ subset, d):
                p = shift(shift(zero, i, 1), j, 1)
                target[p, zero, top, subset | (1 << i)] += wedge_sign(subset, i)
            first = solve(target)
            second = solve(differential(first, False))
            last = differential(second, False)
            check(not differential(last))
            expected = {(zero, p, top, v): c for (p, q, u, v), c in target.items()}
            check({k: c for k, c in last.items() if k[2] == top} == expected)
            cases += 1
    print("Two-step comparison checks:", cases)


def ranks():
    for d in range(2, 66, 2):
        c = comb(d, d//2)
        upper = sum(comb(d, j) for j in range(d//2, d+1))
        check(upper*2 == (1 << d)+c)
        check(c*(d+1) >= (1 << d))
        for u, v in product(range(5), repeat=2):
            lower = upper*u-(upper-c)*v
            check(2*lower+(v-u)*(1 << d) == (u+v)*c)
    for a, t in [(1, 8), (2, 6), (3, 4), (4, 4), (5, 2)]:
        blocks = [((1 << a)-1) << (j*a) for j in range(t)]
        counts = Counter(sum(not mask & b for b in blocks)
                         for mask in range(1 << (a*t)))
        for k in range(t+1):
            check(counts[k] == comb(t, k)*(2**a-1)**(t-k))
        check(sum(k*n for k, n in counts.items()) == t * 2**(a*(t-1)))
    print("Grouped product distributions checked.")


if __name__ == "__main__":
    signs()
    row_homotopies()
    comparison()
    ranks()
    print("Finite checks passed.")
