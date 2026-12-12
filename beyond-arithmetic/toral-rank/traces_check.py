"""Exact finite checks for TRACES.md. Standard library only."""
from fractions import Fraction as Q
from math import comb, prod
from random import Random


def add(row, i, value):
    row[i] = row.get(i, 0) + value
    if not row[i]:
        del row[i]


def gram(rows, side):
    out = [{} for _ in range(side)]
    for row in rows:
        for i, x in row.items():
            for j, y in row.items():
                add(out[i], j, x*y)
    return out


def product(left, right):
    out = [{} for _ in left]
    for i, row in enumerate(left):
        for j, x in row.items():
            for k, y in right[j].items():
                add(out[i], k, x*y)
    return out


def moments(r, seed):
    # Each pair (a,b) appears in only one slice. The Frobenius Gram is diagonal.
    rng = Random(seed)
    a, b = r+1, r
    pairs = [(i, j) for i in range(a) for j in range(b)]
    rng.shuffle(pairs)
    slices = [[] for _ in range(r)]
    for l, (i, j) in enumerate(pairs):
        if l >= r and rng.randrange(3):
            continue
        slices[l % r].append((i, j, rng.choice([-1, 1])))
    blocks = [{j*a+i: z for i, j, z in part} for part in slices]
    assert all(len(row) == 1 for row in gram(
        [{i: u.get(k, 0) for i, u in enumerate(blocks) if k in u}
         for k in range(a*b)], r))
    # Dividing all slices by sqrt(cap) gives (1). For PSD row and column
    # marginals the maximum absolute row sum bounds the operator norm.
    def capacity(flip):
        rows = [{} for _ in range(r*(a if flip else b))]
        for k, part in enumerate(slices):
            for i, j, z in part:
                if flip:
                    rows[k*a+i][j] = z
                else:
                    rows[k*b+j][i] = z
        return max(sum(map(abs, row.values())) for row in gram(rows, b if flip else a))

    cap = max(capacity(True), capacity(False), max(map(len, slices)))
    weight = sum(map(len, slices))
    size = 1 << r
    count = 0
    for clifford in (False, True):
        rows = [{} for _ in range(b*size)]
        for k, part in enumerate(slices):
            mask = 1 << k
            for subset in range(size):
                if not clifford and not (subset & mask):
                    continue
                sign = (-1)**((subset & (mask - 1)).bit_count())
                for i, j, z in part:
                    rows[j*size+(subset ^ mask)][i*size+subset] = z*sign
        power = mat = gram(rows, a*size)
        for p in range(1, 6):
            if p > 1:
                power = product(power, mat)
            if p == 2 and not clifford:
                # Partial trace along the first (coefficient) factor.
                centered = [{} for _ in range(size)]
                for i, row in enumerate(power):
                    for j, value in row.items():
                        if i//size == j//size:
                            add(centered[i % size], j % size, value*size)
                total = sum(row.get(i, 0) for i, row in enumerate(power))
                assert 2*total <= size*cap*weight
                for i in range(size):
                    add(centered[i], i, -total)
                variance = sum(value**2 for row in centered for value in row.values())
                assert 2*variance <= size**3*cap**3*weight
                squared = product(centered, centered)
                fourth = sum(value**2 for row in squared for value in row.values())
                assert fourth*size <= 3**8*variance**2
            tr = sum(row.get(i, 0) for i, row in enumerate(power))
            bound = (size if clifford else size//2)*weight*cap**(p-1)*prod(range(1, 2*p, 2))
            assert tr == bound if p == 1 else 0 < tr <= bound
            count += 1
    return count


def diagonal(r):
    # On W tensor exterior power, project orthogonally away from im(delta).
    # The projection has diagonal 1 on (i,S) for i in S and q/(q+1) otherwise.
    alpha = [Q((3*i+2) % (r+1), r) for i in range(r)]
    h = sum(alpha)
    size = 1 << r
    scores = [sum(alpha[i] for i in range(r) if S >> i & 1) for S in range(size)]
    assert sum(scores) == h*size/2
    assert sum((z-h/2)**2 for z in scores) == sum(x*x for x in alpha)*size/4
    for q in range(2, r+1):
        dim = r*comb(r, q)-comb(r, q+1)
        leverage = q + (r-q)*Q(q, q+1)
        assert leverage*comb(r, q) == dim
        assert sum(z for S, z in enumerate(scores) if S.bit_count() == q)*leverage == h*q*dim/r
    return r-1


def constants():
    r = 1024
    # e^9 > 4096 follows from e > 8/3.
    assert Q(8, 3)**9 > 4*r
    assert Q(27, 2*r) <= (Q(1, 8)-Q(3, 2*r))**2
    odd = prod(range(1, 24, 2))
    assert (r//16)**11*3 > 2**11*16*r*odd
    for p in range(2, 129):
        assert all(comb(2*p, 2*i) <= comb(p, i)*(2*p-1)**i for i in range(p+1))
        assert prod(range(3, 2*p, 2)) <= (p+1)**(p-1)


def fourth_column():
    # Check the affine identity (6) on a basis of all variable coefficients.
    for j in range(15):
        eps, t, x, y, g, h, u, w, z, v, f2, f3, f4, f5, unit = [int(i == j) for i in range(15)]
        n = unit - eps + t+x+y+g+h+f2
        p0 = w+z+g+f3-x-Q(f5, 2)
        ell = t+v+w+y+f4
        assert eps+f2+f3+f4+Q(f5, 2) == ell-n+unit-p0-v+2*g+h+z+2*(f2+f3)
    for a in range(1, 6):
        for copies in range(1, 15//a+1):
            masks = [((1 << a)-1) << (a*j) for j in range(copies)]
            covered = sum(any((S & m) == m for m in masks) for S in range(1 << (a*copies)))
            assert covered == (1 << (a*copies)) - ((1 << a)-1)**copies
    for r in range(2, 129):
        c = [comb(r, q) for q in range(r+1)] + [0]
        size = moment = 0
        for q in range(1, r+1):
            term = r*c[q]-c[q+1]
            size += term
            moment += (2*q-r)*term
            assert moment*(r-1) <= 2*size
        assert size == (r-1)*(1 << r)+1 and moment == (2 << r)-r-2


if __name__ == "__main__":
    fourth_column()
    constants()
    tests = sum(moments(r, seed) for r in range(2, 6) for seed in range(6))
    weights = sum(diagonal(r) for r in range(2, 13))
    print(tests, "integer moment comparisons,", weights, "weighted exterior traces")
    print("24 partial-trace variance and fourth-moment checks")
    print("p=12, r=1024 lower bound exceeds 2")
