"""Small exact checks for JOINT15.md. No third-party imports."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def check(value):
    if not value:
        raise ArithmeticError("verification failed")


def lower_sets(d):
    if not d:
        return [frozenset(), frozenset([0])]
    smaller = lower_sets(d - 1)
    return [a.union(i | (1 << (d-1)) for i in b)
            for a in smaller for b in smaller if b <= a]


def groups(a, t):
    return [((1 << a)-1) << (a*i) for i in range(t)]


def first_exit(family, s, block):
    check(s in family and not s & block and s | block not in family)
    while block:
        edge = block & -block
        if s | edge not in family:
            return s, edge
        s |= edge
        block ^= edge
    raise ArithmeticError("missing boundary edge")


def boundaries():
    cases = 0
    for a, t in [(1, 4), (2, 2), (3, 1), (1, 5)]:
        d = a*t
        q = F(1, 2**a)
        blocks = groups(a, t)
        missing = [tuple(b for b in blocks if not b & s)
                   for s in range(1 << d)]
        rare = {s for s, absent in enumerate(missing) if 2*len(absent) < q*t}
        for family in lower_sets(d):
            if not family:
                continue
            check(len(rare & family)*2**d <= len(rare)*len(family))
            for k in range(1, (d+1)//2):
                high = [s for s in family if s.bit_count() >= k]
                killed = [s for s in high if all(s | b not in family
                                                 for b in missing[s])]
                edges = {(s, 1 << i) for s in high for i in range(d)
                         if s | (1 << i) not in family}
                exit_list = [first_exit(family, s, b)
                             for s in killed for b in missing[s]]
                check(len(set(exit_list)) == len(exit_list))
                check(set(exit_list) <= edges)
                check(len(edges) == sum(d-2*s.bit_count() for s in high)
                      + k*sum(s.bit_count() == k for s in family))
                ratio = F(comb(d, k), sum(comb(d, j) for j in range(k+1)))
                check(len(edges) <= (d-2*k+k*ratio)*len(family))
                check(F(len(killed), len(family)) <= F(len(rare), 2**d)
                      + 2*(d-2*k+k*ratio)/(q*t))
                cases += 1
    print("Downward family/degree checks:", cases)


def sampling():
    for a, m in [(1, 6), (2, 5), (3, 3)]:
        blocks = groups(a, m)
        for size in range(m+1):
            check(sum(sum(bool(s & b) for b in blocks) == size
                      for s in range(1 << (a*m))) == comb(m, size)*(2**a-1)**size)
        for t in range(1, m):
            choices = [sum(v) for v in combinations(blocks, t)]
            for s in range(1 << (a*m)):
                j = sum(bool(s & b) for b in blocks)
                avoid = sum(not s & c for c in choices)
                check(avoid == comb(m-j, t))
                if j < 2:
                    continue
                bound = comb(m-j+1, t)-avoid
                for i in range(a*m):
                    if s & (1 << i):
                        check(sum(s & c == 1 << i for c in choices) <= bound)
                check(avoid + 2*bound <= comb(m-j+2, t))


def side_counts():
    for a, t in [(1, 6), (2, 5), (3, 3)]:
        d = a*t
        blocks = groups(a, t)
        for h in range(1, t):
            for k in range(1, min((d+1)//2, d-a*h)):
                for right, correction in product(range(1 << d), range(d+1)):
                    # correction=d stands for a term without a correction.
                    left = ((1 << d)-1) ^ right
                    left_B = left & (1 << correction)
                    right_B = right & (1 << correction)
                    before = right & ((1 << correction)-1) if right_B else right
                    if any(before & g == g for g in blocks):
                        continue
                    if correction >= a*h:
                        check(all(left & g for g in blocks[:h]))
                    elif left_B:
                        check(all(left & g for g in blocks[h:]))
                    elif left.bit_count() < k:
                        check((right >> (a*h)).bit_count() >= d-k-a*h)


def matrix_rank(a, m):
    # Sparse echelon form over Q. Each column has one entry per active row.
    d = a*m
    pivots = {}
    for j, s in product(range(a), range(1 << d)):
        v = {}
        for i in range(m):
            b = 1 << (i*a+j)
            if s & b:
                v[i, s ^ b] = F((-1)**((s & (b-1)).bit_count()))
        while v:
            r = min(v)
            value = v[r]
            if r not in pivots:
                pivots[r] = {u: c/value for u, c in v.items()}
                break
            for u, c in pivots[r].items():
                v[u] = v.get(u, 0) - value*c
                if not v[u]:
                    del v[u]
    rank = len(pivots)
    check(rank >= a*(2**d - (2**a-1)**m))
    print(f"{m}x{a} matrix, rank {rank} on source dimension {a*2**d}")
    return rank


if __name__ == "__main__":
    boundaries()
    sampling()
    side_counts()
    for a, m in [(2, 3), (2, 4), (3, 3)]:
        check(matrix_rank(a, m) == matrix_rank(m, a))
    print("Finite checks passed.")
