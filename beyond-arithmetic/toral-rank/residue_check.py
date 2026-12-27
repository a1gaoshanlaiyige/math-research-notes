"""Finite checks for RESIDUE.md. Uses only the Python standard library."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def tables():
    # Generate the actual products of allowed monomials independently of (5).
    left, right, rows = Counter(), set(), []
    for j in range(1, 7):
        row = []
        for size in range(j):
            number = 0
            for subset in combinations(range(1, j), size):
                limit = size + 6 - j
                products = {()}
                for i in subset:
                    products = {
                        tuple(sorted(first + other))
                        for first in products
                        for add in range(1, limit - len(first) + 1)
                        for other in combinations_with_replacement(range(1, i + 1), add)
                    }
                upper = {
                    alpha
                    for length in range(size, limit + 1)
                    for alpha in combinations_with_replacement(
                        range(1, max(subset, default=0) + 1), length)
                    if all(a <= b for a, b in zip(alpha, subset))
                }
                require(products == upper, (j, subset, "monomial support"))
                number += len(upper)
                for alpha in upper:
                    left[size + len(alpha)] += 1
                    right.add((subset, alpha))
            row.append(number)
        rows.append(row)
    expected = [[1], [1, 5], [1, 18, 14], [1, 31, 56, 28],
                [1, 30, 93, 107, 42], [1, 15, 70, 140, 126, 42]]
    require(rows == expected, "subset table")
    require(Fraction(2 * sum(map(sum, rows)), 6) == Fraction(823, 3), "scalar bound")
    right = Counter(len(s) + len(alpha) for s, alpha in right)
    require([left[i] for i in range(11)] ==
            [6, 0, 35, 35, 133, 91, 213, 86, 154, 28, 42], "left")
    require([right[i] for i in range(11)] ==
            [1, 0, 15, 20, 85, 69, 169, 77, 140, 28, 42], "right")
    return left, right


def constants(left, right):
    def bound(m, b):
        total = m * sum(
            left[d] * comb(m-1, b+10-d) + right[d] * comb(m-1, b+d)
            for d in range(11))
        return Fraction(total, min(comb(m, b), comb(m, b+11)))

    answer = bound(53, 21)
    require(answer == Fraction(335951768, 3289) < 102145, "matrix bound")
    best = min((bound(m, b), m, b) for m in range(11, 92) for b in range(m-10))
    require(best == (answer, 53, 21), "finite parameter search")
    for i in range(22):
        weight = prod(u * (53 - 2*i - u + 1) for u in range(22-i, 33-i))
        require(weight > 0, ("Lefschetz", i))
    return answer


def check_operators():
    # Formal words for left/right multiplications, D_h^2=0.
    # The coefficient pair (j, -1) represents the subtraction of D_j.
    for length in range(1, 7):
        expansions = []
        for differences in (False, True):
            terms = Counter()
            options = [[(j, 1), (j-1, -1)] if differences and j > 1
                       else [(j, 1)] for j in range(1, length+1)]
            for letters in product(*options):
                for sides in product((0, 1), repeat=length):
                    lhs, rhs, sign = [], [], 1
                    for j, ((letter, coeff), side) in enumerate(zip(letters, sides), 1):
                        (rhs if side else lhs).append(letter)
                        sign *= coeff * ((-1)**(j+1) if side else 1)
                    if any(a == b for word in (lhs, rhs)
                           for a, b in zip(word, word[1:])):
                        continue
                    terms[tuple(lhs), tuple(reversed(rhs))] += sign
            expansions.append({entry: value for entry, value in terms.items() if value})
        require(expansions[0] == expansions[1], ("operators", length))
    require(prod((-1)**(j-1) for j in range(1, 7)) == -1, "residue sign")


if __name__ == "__main__":
    check_operators()
    ratio = constants(*tables())
    print("residue: scalar 823/3, matrix", ratio, "< 102145")
