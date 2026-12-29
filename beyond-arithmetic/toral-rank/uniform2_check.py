"""Small exact checks for UNIFORM2.md. Python standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb


def check(condition):
    if not condition:
        raise ArithmeticError("verification failed")


def lower_sets(d):
    # Downward-closed families on the subsets of d coordinates.
    if not d:
        return [frozenset(), frozenset([0])]
    old = lower_sets(d - 1)
    return [a.union(i | (1 << (d - 1)) for i in b)
            for a in old for b in old if b <= a]


def exterior_dimensions():
    counts = []
    for d in range(1, 5):
        families = lower_sets(d)
        counts.append(len(families))
        for family in families:
            # Monomial quotients with the retained monomials as a basis.
            maximal = [i for i in family
                       if not any(i != j and i & j == i for j in family)]
            for k in range(d + 1):
                partial = sum(comb(d, j) for j in range(k + 1))
                deep = sum(i.bit_count() >= k for i in maximal)
                check(deep * partial <= comb(d, k) * len(family))
                # The stacked product map detects a basis monomial iff
                # some retained monomial extends it by at least d-k letters.
                detected = sum(any(i & j == i and (i ^ j).bit_count() >= d-k
                                   for j in family) for i in family)
                check(detected * 2**d <= partial * len(family))
    check(counts == [3, 6, 20, 168])
    print("Monomial quotients checked:", counts)


def koszul_step(terms, d, wedge):
    result = Counter()
    for (powers, subset), coefficient in terms.items():
        for j in range(d):
            bit = 1 << j
            if bool(subset & bit) == wedge:
                continue
            sign = (-1)**((subset & (bit - 1)).bit_count())
            multiple = 1 if wedge else powers[j]
            if multiple:
                new = list(powers)
                new[j] += 1 if wedge else -1
                result[tuple(new), subset ^ bit] += sign * multiple * coefficient
    return result


def homotopy():
    # Evaluate dh+hd over Z on individual polynomial/exterior monomials.
    cases = 0
    for d in range(1, 6):
        for powers in product(range(7), repeat=d):
            if not 1 <= sum(powers) <= 6:
                continue
            for subset in range(1 << d):
                x = {(powers, subset): 1}
                lhs = koszul_step(koszul_step(x, d, False), d, True)
                lhs.update(koszul_step(koszul_step(x, d, True), d, False))
                lhs.subtract({(powers, subset): sum(powers) + d - subset.bit_count()})
                check(not any(lhs.values()))
                cases += 1
    print("Koszul homotopy identities checked:", cases)


def middle_terms():
    # Input and output series have respectively two factors each.
    for i, p, pi, inv, outer in product(range(6), repeat=5):
        a, c = i + p, pi + inv
        nu = a + c + outer
        if outer < 2 or nu > 5:
            continue
        if p == 1 and not i:
            # Omit at most the one-dimensional unit component.
            degree = 2
        elif not a:
            degree = 4
        elif a == 1:
            degree = 2  # g theta on F^4
        else:
            degree = 0
        after = degree + 2*nu
        check(after >= 8 + 2*c)
        if after > 10:
            continue
        if not c:
            check(after >= 8)
        elif pi == 1:
            check(not inv and after == 10)  # theta g on F^10
        else:
            check(inv == 1 and not pi and after == 10)  # top class


def left_right():
    # Position indices run from 0 through d-1, outermost first.
    # A right A is fatal unless there was an earlier right B.
    for d in range(2, 11):
        for k in range(1, d):
            for sides in product((0, 1), repeat=d):
                right = [i for i, r in enumerate(sides) if r]
                left = [i for i, r in enumerate(sides) if not r]
                check(right or len(left) >= k)  # no B at all
                for j in range(d):
                    if right and right[0] != j:
                        continue
                    if j in left:
                        check(not right)
                        check(max(j, d-j-1) >= (d-1)//2)
                    elif len(left) < k:
                        check(right[0] == j and len(right[1:]) >= d-k)


def limiting_examples():
    # d = m^3 for even m, so k is computed with no rounding.
    for m in (8, 12, 16, 24, 32):
        d = m**3
        k = d//2 - m**2
        partial = term = 1
        for i in range(1, k+1):
            term = term * (d-i+1) // i
            partial += term
        check(term == comb(d, k))
        bound = Fraction(1, 2**d) + Fraction(term, partial) + d*(d+1)//2 * (
            Fraction(1, 2**((d-1)//2)) + Fraction(partial, 2**d))
        ceiling = -(-10**6 * bound.numerator // bound.denominator)
        check(ceiling < 10**6)
        print(f"d={d}, k={k}, RHS of (7) <= {ceiling}/1000000")


if __name__ == "__main__":
    exterior_dimensions()
    homotopy()
    middle_terms()
    left_right()
    limiting_examples()
    print("Finite checks passed.")
