"""Finite exterior ranks and exact constants for GRAPH16.md."""
from fractions import Fraction as F
from itertools import permutations
from math import comb, prod, factorial

from hyperplane_check import rank


def constant(d):
    return sum(1-(1-F(1, 2**j))**d for j in range(1, d+1))/d


def no_square(d):
    # Integrate the power series of the finite polynomial exactly.
    return sum((-1)**(i+1)*comb(d, i)*F(1, 2**(i-1)) *
               (1-F(1, 2**((d-1)*i+1)))/((d-1)*i+1)
               for i in range(1, d+1))


def cycle(k):
    return [[i, (i+1) % k] for i in range(k)]


def row_rank(rows, chosen):
    """Matrix row indexed by target monomial. Transpose of left wedge."""
    d = len(rows[0])
    n = 1 << (len(rows)*d)

    def sparse_rows():
        for i in chosen:
            for mask in range(n):
                row = {}
                for h, j in enumerate(rows[i]):
                    bit = 1 << (d*i+h)
                    if mask & bit:
                        row[j*n+mask-bit] = (-1)**((mask % bit).bit_count())
                yield row
    return rank(sparse_rows())


def increments(rows, square_free):
    k, d = len(rows), len(rows[0])
    n = 1 << (d*k)
    masks = [{j: 1 << (d*i+h) for h, j in enumerate(row)}
             for i, row in enumerate(rows)]
    ranks = {(): 0}
    average = F()
    for order in permutations(range(k)):
        used = ()
        for i in order:
            new = tuple(sorted(used+(i,)))
            if new not in ranks:
                ranks[new] = row_rank(rows, new)
            terms = [sum(masks[u].get(j, 0) for u in new) for j in rows[i]]
            predicted = 1-prod(1-F(1, 2**mask.bit_count()) for mask in terms)
            observed = sum(any(m & bits == bits for bits in terms) for m in range(n))
            assert observed == predicted*n <= ranks[new]-ranks[used]
            average += predicted
            used = new
    average /= factorial(k)*k
    assert average >= constant(d)
    if square_free:
        assert average == no_square(d)
    return average


if __name__ == '__main__':
    assert list(map(constant, range(1, 6))) == [
        F(1, 2), F(19, 32), F(913, 1536), F(148271, 262144), F(88621441, 167772160)]
    assert list(map(no_square, range(1, 6))) == [
        F(1, 2), F(29, 48), F(11107, 17920), F(17967811, 29818880),
        F(38226902063, 66739765248)]
    for k in range(2, 5):
        print('Cycle, row lower bound', k, increments(cycle(k), k > 2))
    assert increments([list(range(3)) for _ in range(3)], False) == constant(3)
    for k in range(2, 8):
        actual = row_rank(cycle(k), range(k))
        assert 3*actual == 2*k*(4**k-1)
        print('Cycle, exterior rank', k, actual)
    print('GRAPH16 finite checks passed.')
