"""Integer certificates for ISOTROPIC.md. Python standard library only."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def shift(monomial, step):
    return tuple(sorted((int(x) + step) % 5 for x in monomial))


def quartics():
    basis = [
        ("0000",), ("1234", "1144"), ("1112", "0134"),
        ("2333", "1114"), ("0113", "3344"),
    ]
    for terms in basis:
        for step in range(5):
            yield [shift(term, step) for term in terms]
    yield [shift("0123", step) for step in range(5)]


def quintic_rank():
    index = {word: i for i, word in enumerate(combinations_with_replacement(range(5), 5))}
    pivots = {}
    for count, polynomial in enumerate(quartics(), 1):
        for i in range(5):
            row = 0
            for monomial in polynomial:
                row ^= 1 << index[tuple(sorted((i,) + monomial))]
            while row:
                leading = row.bit_length() - 1
                if leading not in pivots:
                    pivots[leading] = row
                    break
                row ^= pivots[leading]
        if count == 25:
            require(len(pivots) == 125, "first 25 quartics")
    require(count == 26 and len(pivots) == len(index) == 126, "all quartics")


def residue_terms(n):
    triples, pairs = Counter(), set()
    for j in range(1, n+1):
        for a in range(j):
            for subset in combinations(range(1, j), a):
                for t in range(a, a+n-j+1):
                    for alpha in combinations_with_replacement(
                            range(1, max(subset, default=0)+1), t):
                        if all(i <= s for i, s in zip(alpha, subset)):
                            triples[t+a] += 1
                            pairs.add((subset, alpha))
    return triples, Counter(len(s) + len(alpha) for s, alpha in pairs)


def constants():
    l5, r5 = residue_terms(5)
    require([l5[d] for d in range(9)] == [5, 0, 20, 15, 48, 22, 44, 9, 14], "L5")
    require([r5[d] for d in range(9)] == [1, 0, 10, 10, 35, 19, 39, 9, 14], "R5")
    c5 = Fraction(35*sum((l5[d]+r5[d])*comb(34, 13+d) for d in range(9)), comb(35, 13))
    require(c5 == Fraction(244024, 17) < 14355, "five directions")
    l6, r6 = residue_terms(6)
    joint6 = sum(l6.values()) + sum(r6.values())
    require(joint6 == 1469, "six directions")
    comparison = 10*c5 + 30*joint6
    require(comparison == Fraction(3189430, 17) < 187614, "rank comparison")
    slopes = [(t+1)*c5 + (31-t)*joint6 for t in range(1, 6)]
    require(max(slopes) == Fraction(2113442, 17) < 124321, "tuple slope")
    require(max((t+1)*(6-t)+5 for t in range(1, 6)) == 17, "tuple constant")
    return c5, joint6, comparison, max(slopes)


if __name__ == "__main__":
    quintic_rank()
    print("isotropic: quintic rank 126. Matrix, joint, comparison constants",
          *(str(value) for value in constants()))
