"""Checks for INDIVIDUAL.md, including an explicit Koszul homotopy."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement

from isotropic_check import constants, residue_terms


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def reduced(counter):
    return {word: coeff for word, coeff in counter.items() if coeff}


def add(target, source, scale=1):
    for term, value in source.items():
        target[term] += scale * value


def multiply(monomial, terms):
    return {(tuple(sorted(monomial + x)), w): value for (x, w), value in terms.items()}


def exterior_d(terms):
    result = Counter()
    for (x, w), value in terms.items():
        for i, letter in enumerate(w):
            result[tuple(sorted(x + (letter,))), w[:i]+w[i+1:]] += (-1)**i * value
    return reduced(result)


def solve_exterior(rhs):
    # On each nonzero multidegree, move the smallest letter from
    # the polynomial to the exterior part if it is not already there.
    result = Counter()
    for (x, w), value in rhs.items():
        if x and (not w or x[0] < w[0]):
            result[x[1:], (x[0],)+w] += value
    require(exterior_d(result) == reduced(rhs), "Koszul lift")
    return reduced(result)


def boundary(label):
    # Labels for the linear tail of m^5, as in six_check.py.
    mon, sub = label
    for i, v in enumerate(sub):
        rest = sub[:i]+sub[i+1:]
        sign = (-1)**i
        yield sign, v, (mon, rest)
        other = tuple(sorted(mon[:-1]+(v,)))
        if not rest or rest[-1] < other[-1]:
            yield -sign, mon[-1], (other, rest)


def counts(word):
    return tuple(word.count(i) for i in range(5))


def labels(degree):
    for mon in combinations_with_replacement(range(5), 5):
        for sub in combinations(range(mon[-1]), degree-1):
            yield mon, sub


def defect_rows():
    # A quintic with zero pure powers and nonzero mixed coefficients.
    rows = {}
    for mon, sub in labels(1):
        rows[mon, sub] = {} if mon[0] == mon[-1] else {
            ((), ()): 1 + sum((i+1)**2*(a+1) for i, a in enumerate(mon))}
    for degree in range(2, 6):
        for label in labels(degree):
            rhs = Counter()
            for sign, v, dest in boundary(label):
                add(rhs, multiply((v,), rows[dest]), -sign)
            rows[label] = solve_exterior(rhs)
            require(all(not x and len(w) == degree-1 for x, w in rows[label]), "C degree")
    return rows


def comparison_column(subset, earlier):
    # At multidegree 5*sum_{i in subset} e_i each label determines
    # its monomial uniquely. Solve d_P a_j = a_{j-1} d_K on that strand.
    if len(subset) == 1:
        return {((subset[0],)*5, ()): 1}
    rhs = Counter()
    for i in range(len(subset)):
        add(rhs, earlier[subset[:i]+subset[i+1:]], (-1)**i)
    pivots = {}
    for label in labels(len(subset)):
        if not set(label[0]+label[1]).issubset(subset):
            continue
        image, vector = Counter(), Counter({label: 1})
        for sign, _, dest in boundary(label):
            image[dest] += sign
        while any(image.values()):
            lead = min(reduced(image))
            if lead not in pivots:
                require(abs(image[lead]) == 1, "unit comparison pivot")
                pivots[lead] = image, vector
                break
            p, q = pivots[lead]
            scalar = -image[lead] * p[lead]
            add(image, p, scalar)
            add(vector, q, scalar)
    solution = Counter()
    while any(rhs.values()):
        lead = min(reduced(rhs))
        p, q = pivots[lead]
        scalar = rhs[lead] * p[lead]
        add(rhs, p, -scalar)
        add(solution, q, scalar)
    return reduced(solution)


def verify_homotopy():
    rows = defect_rows()
    columns, homotopy = {}, {(): {}}
    for j in range(1, 6):
        for subset in combinations(range(5), j):
            column = comparison_column(subset, columns)
            columns[subset] = column
            rhs = Counter()
            for label, value in column.items():
                exponents = counts(label[0] + label[1])
                mon = tuple(i for i in subset for _ in range(5-exponents[i]))
                require(len(mon) == 4*(j-1), "comparison degree")
                add(rhs, multiply(mon, rows[label]), value)
            for i, letter in enumerate(subset):
                prev = subset[:i]+subset[i+1:]
                add(rhs, multiply((letter,)*5, homotopy[prev]), (-1)**i)
            homotopy[subset] = solve_exterior(rhs)
            require(all(len(x) == 4*(j-1)-1 and len(w) == j
                        for x, w in homotopy[subset]), "h degree")
    terms = len(homotopy[tuple(range(5))])
    require(terms > 0, "nonzero primary error")
    require(5 + 16 - 25 == -4, "last pole")
    return terms


def endpoints():
    for n in range(6, 12):
        for active in range(6, n+1):
            for j in range(6):
                for word in combinations(range(n), j):
                    missing = set(range(active))-set(word)
                    require(bool(missing), "missing active direction")
    c5 = constants()[0]
    left, right = residue_terms(5)
    joint = sum(left.values()) + sum(right.values())
    slopes = [(t+1)*c5 + (31-t)*joint for t in range(1, 6)]
    require(joint == 314, "five-term count")
    require(max(slopes) == Fraction(1602932, 17) < 94291, "comparison")
    require(max((t+1)*(6-t)+5 for t in range(1, 6)) == 17, "intercept")


if __name__ == "__main__":
    endpoints()
    print("individual: joint 314, comparison 1602932/17. Nonzero h_5 terms",
          verify_homotopy())
