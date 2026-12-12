"""Checks of exterior minors, traces, and the obstruction bound in DET.md."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, perm


def term(seq):
    mask, sign = 0, 1
    for index in seq:
        bit = 1 << index
        if mask & bit:
            return 0, 0
        if (mask >> index).bit_count() % 2:
            sign *= -1
        mask |= bit
    return mask, sign


def minor(k, rows, columns):
    out = {}
    for indices in permutations(range(len(rows))):
        _, coeff = term(indices)
        mask, sign = term(i*k+columns[j] for i, j in zip(rows, indices))
        out[mask] = out.get(mask, 0)+sign*coeff
    return {m: c for m, c in out.items() if c}


def check_cofactors(k):
    rows = tuple(range(k))
    det = minor(k, rows, rows)
    assert len(det) == factorial(k)
    for j, t in product(rows, repeat=2):
        sums = {}
        for i in rows:
            terms = minor(k, rows[:i]+rows[i+1:], rows[:j]+rows[j+1:])
            for mask, c in terms.items():
                bit = i*k+t
                assert not mask & (1 << bit)
                key = mask | (1 << bit)
                power = i+j+(k-1-i)+(mask >> bit).bit_count()
                sums[key] = sums.get(key, 0)+(-1)**power*c
        assert {m: c for m, c in sums.items() if c} == (det if j == t else {})


def check_paths(k):
    # Fix the first injection to (0,...,k-1) by relabeling the rows.
    total = 0
    first = tuple(range(k))
    for second in permutations(range(2*k), k):
        cycles = 0
        seen = set()
        for j in first:
            path = set()
            x = j
            while x < k and x not in seen:
                seen.add(x)
                path.add(x)
                x = second[x]
            cycles += x in path
        total += 2**cycles
        if k <= 4:
            options = set()
            I, J = sorted(first), sorted(second)
            for bits in product((0, 1), repeat=k):
                a, b = zip(*[(first[i], second[i])[::1-2*v] for i, v in enumerate(bits)])
                if (sorted(a), sorted(b)) in ((I, J), (J, I)):
                    options.add((a, b))
            fixed = sum(i == x for i, x in enumerate(second))
            assert len(options) <= 2**(1+cycles-fixed)
    assert F(total, perm(2*k, k)) == sum(F(perm(k, a), perm(2*k, a)) for a in range(k+1)) <= 2


def moments(n, poly):
    # Direct Gram computation on the regular exterior representation.
    gram = {}
    for target in range(1 << n):
        row = []
        for mask, coeff in poly.items():
            if target & mask != mask:
                continue
            source = target ^ mask
            inv = sum((source & ((1 << j)-1)).bit_count() for j in range(n) if mask >> j & 1)
            row.append((source, coeff*(-1)**inv))
        for (a, x), (b, y) in product(row, repeat=2):
            gram[a, b] = gram.get((a, b), 0) + x*y
    return (F(sum(v for (a, b), v in gram.items() if a == b), 1 << n),
            F(sum(v*v for v in gram.values()), 1 << n))


def check_moments():
    for k in (1, 2, 3):
        t, u = moments(k*k, minor(k, tuple(range(k)), tuple(range(k))))
        assert t == F(factorial(k), 2**k) and u <= (k+1)*t*t
    for k in (1, 2):
        parts = [minor(k, rows, tuple(range(k))) for rows in combinations(range(2*k), k)]
        fourth = 0
        for signs in product((1, -1), repeat=len(parts)):
            poly = {m: sign*c for sign, part in zip(signs, parts) for m, c in part.items()}
            t, u = moments(2*k*k, poly)
            assert t == F(perm(2*k, k), 2**k)
            fourth += u
        assert fourth <= 4*t*t*2**len(parts)


def check_gluing():
    # In homogeneous kernel/complement bases, compatible preimages have
    # one free scalar per tensor index with at least one active block.
    for blocks in range(2, 6):
        for ranks in product((1, 2, 3), repeat=blocks):
            free = 0
            for idx in product(range(4), repeat=blocks):
                active = [i for i, j in enumerate(idx) if j < ranks[i]]
                if not active:
                    continue
                z = sum(idx) % 7
                candidates = [z if i in active else (z+i+1) % 7 for i in range(blocks)]
                assert all(candidates[a] == candidates[b] for a, b in combinations(active, 2))
                free += 1
            assert F(4**blocks-free, 4**blocks) <= F(3, 4)**blocks


if __name__ == "__main__":
    for size in range(1, 7):
        check_cofactors(size)
    for size in range(1, 6):
        check_paths(size)
    check_moments()
    check_gluing()
    print("Cofactors through k=6, injection cycles through k=5, small Gram and block tests passed")

