"""Exact checks of the exterior rank cone over Q and the flag interpolation."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from hyperplane_check import rank


def wedge_matrix(n, d, k, j):
    """M_d on n letters, restricted to the first k, Koszul degree j."""
    def columns():
        for I in combinations(range(n), d-1):
            for J in combinations(range(k), j):
                col = {}
                for a, letter in enumerate(J):
                    if letter not in I:
                        out = tuple(sorted((*I, letter))), J[:a]+J[a+1:]
                        col[out] = (-1)**(a+sum(i < letter for i in I))
                yield col
    return rank(columns())


def weight(n, k, j, l):
    if not j <= l <= n-k+j:
        return Q(0)
    return Q(comb(l-1, j-1)*comb(n+1-l, k+1-j), comb(n+1, k+1))


def full(n, d):
    return [min(Q(comb(n, d-1)), comb(n, d)*Q(j, n+1-j)) for j in range(n+1)]


def check(n):
    beta = [Q(j, n+1-j) for j in range(n+1)]
    for k in range(1, n+1):
        for j in range(1, k+1):
            prob = [weight(n, k, j, l) for l in range(n+1)]
            assert sum(prob) == 1
            if n > k:
                for l in range(1, n+1):
                    assert prob[l]*(n+1) == (
                        (n-l+1)*weight(n-1, k, j, l)+(l-1)*weight(n-1, k, j, l-1))
            for d in range(1, n+1):
                v = full(n, d)
                expected = comb(k, j)*sum(a*b for a, b in zip(prob, v))
                actual = sum(comb(n-k, d-i)*min(comb(k, i-1)*comb(k, j),
                                                  comb(k, i)*comb(k, j-1))
                             for i in range(1, min(d, k)+1))
                assert actual == expected
                if n <= 6:
                    assert wedge_matrix(n, d, k, j) == actual
    for d in range(1, n+1):
        v = full(n, d)
        assert (n+1-d)*v[d]/n == comb(n-1, d-1)
        slopes = [Q(0)]+[(v[i]-v[i-1])/(beta[i]-beta[i-1]) for i in range(1, n+1)]+[Q(0)]
        assert all(slopes[i]-slopes[i+1] == (i == d)*comb(n, d) for i in range(1, n+1))


if __name__ == "__main__":
    for n in range(1, 16):
        check(n)
    v = [a+b for a, b in zip(full(3, 1), full(3, 3))]
    assert v == [0, Q(4, 3), 2, 4]
    assert max((4-j)*v[j]/3 for j in range(1, 4)) == Q(4, 3)
    assert sum(weight(3, 1, 1, j)*v[j] for j in range(1, 4)) == 2
    print("All flag weights and extreme ray formulas through n=15, wedge matrices through n=6 passed")
