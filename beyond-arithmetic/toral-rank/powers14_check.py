"""Finite tests of POWERS14.md."""
from math import comb
from uniform2_check import check, lower_sets


def modules():
    cases = 0
    for d in range(1, 5):
        for basis in lower_sets(d):
            for j in range(1, d+1):
                killed = [x for x in basis if not any(
                    (y & x) == x and (y ^ x).bit_count() >= j for y in basis)]
                if len(basis) == 1 << d:
                    check(len(killed) == sum(comb(d, i) for i in range(j)))
                for k in range(d-j+1):
                    deep = sum(x.bit_count() >= k for x in killed)
                    check(deep*sum(comb(d, i) for i in range(k+1))
                          <= j*comb(d, k)*len(basis))
                    cases += 1
    print('Deep kernel bounds tested:', cases)


def split():
    cases = 0
    for d in range(3, 11):
        for j in range(1, d-1):
            B = sum(comb(d, i) for i in range(j))
            check(B <= (d+1)**j)
            for k in range(1, d-j):
                for pos in range(d):
                    left_case = set()
                    right_case = set()
                    for right in range(1 << d):
                        size = right.bit_count()
                        check(size >= j or d-size >= k)
                        first = right & ((1 << pos)-1)
                        if not right & (1 << pos):
                            if size >= j:
                                continue
                            left_case.add(right)
                            count = pos-first.bit_count()
                            check(max(count, d-1-size-count) >= (d-j)//2)
                        elif first.bit_count() < j and d-size < k:
                            right_case.add(first)
                            check(size-1-first.bit_count() >= d-k-j)
                    check(max(len(left_case), len(right_case)) <= B)
                    cases += 1
    print('Side partitions checked:', cases)


if __name__ == '__main__':
    modules()
    split()
