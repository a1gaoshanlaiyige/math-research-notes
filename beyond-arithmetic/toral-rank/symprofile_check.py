"""Check the quotient examples of SYMPROFILE.md by exact arithmetic."""
from fractions import Fraction as F
from math import comb

from compressed_check import rank_cap


def check(ok, tag):
    if not ok:
        raise ArithmeticError(tag)


def verify(r):
    count = 0
    m = [F(r)-F(comb(r, j+1), comb(r, j)) for j in range(r+1)]
    for b in range(1, r+1):
        v = [F(rank_cap(r, j, b), comb(r, j)) for j in range(r+1)]
        for q in range(2, r):
            A = F(comb(r, q+1)-comb(r-b, q+1), comb(r, q))
            check(v[q] == b-A, (r, b, q, "quotient profile"))
            y = A/b
            for i in range(1, q):
                Q = F(i*(r-q), q*(r-i))
                bound = Q*v[q]/(Q+(1-Q)*y)
                linear = v[q]*m[i]/m[q]
                check(v[i] <= bound <= linear, (r, b, q, i, "bounds"))
                check((bound < linear) == (b < r), (r, b, q, i, "strict"))
                if b in (1, r):
                    check(v[i] == bound, (r, b, q, i, "sharp"))
                count += 1
    return count


if __name__ == "__main__":
    print("Quotient cases:", sum(verify(r) for r in range(3, 33)))
