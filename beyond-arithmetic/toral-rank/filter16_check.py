"""Finite tests for FILTER16.md. Exact elimination over F_101 and integer bounds."""
from math import comb, isqrt
from random import Random

from curvature_check import MOD, matrices, sparse_rank


def add(target, source, factor):
    for i, a in source.items():
        z = (target.get(i, 0) + a * factor) % MOD
        if z:
            target[i] = z
        else:
            target.pop(i, None)


def apply(matrix, vector):
    out = {}
    for i, c in vector.items():
        add(out, matrix[i], c)
    return out


def insert(pivots, vector, tag):
    # Each stored pair satisfies the same column relation.
    v = {}
    add(v, vector, 1)
    while v:
        i = min(v)
        if i not in pivots:
            a = pow(v[i], -1, MOD)
            pivots[i] = tuple({j: c*a % MOD for j, c in w.items()}
                              for w in (v, tag))
            return None
        a = v[i]
        for dst, src in zip((v, tag), pivots[i]):
            add(dst, src, -a)
    return tag


def model(n, d, seed):
    rng = Random(seed)
    p = n-d
    q = 1 << n
    deg = [0, 0, 2, 3]
    forms = [[int(i == j) for j in range(n)] for i in range(n)]
    arrows = [([(2, (j,), rng.randrange(-2, 3)) for j in range(n)]
               + [(3, (j, (j+1) % n), rng.randrange(-2, 3)) for j in range(n)])
              for _ in range(2)] + [[], []]
    diff, _ = matrices(forms, deg, arrows)
    size = len(diff)
    level = [((i % q) >> p).bit_count() for i in range(size)]
    assert all(all(level[k] <= level[i] for k in v) and not apply(diff, v)
               for i, v in enumerate(diff))

    # Find cycles in filtration order, then quotient by ALL boundaries.
    pivots, quotient, basis, layers = {}, {}, [], []
    for v in diff:
        insert(quotient, v, {})
    b = len(quotient)
    for i in sorted(range(size), key=level.__getitem__):
        cycle = insert(pivots, diff[i], {i: 1})
        if cycle is not None and insert(quotient, cycle, {len(basis): 1}) is None:
            basis.append(cycle)
            layers.append(level[i])
    N = len(basis)
    assert N == size-2*b
    assert all(layers.count(j) <= len(deg)*(1 << p)*comb(d, j)
               for j in range(d+1))

    ops, graded, raw = [], [], []
    for j in range(n):
        chain = []
        for i in range(size):
            a, mask = divmod(i, q)
            bit = 1 << j
            sign = (-1)**(deg[a]+(mask % bit).bit_count())
            chain.append({i-bit: sign} if mask & bit else {})
        raw.append(chain)
        op, gr = [], []
        for v, layer in zip(basis, layers):
            z = apply(chain, v)
            assert not apply(diff, z)
            rel = insert(quotient, z, {})
            assert rel is not None and all(layers[h] <= layer for h in rel)
            col = {h: -c % MOD for h, c in rel.items()}
            op.append(col)
            gr.append({h: c for h, c in col.items() if layers[h] == layer})
        assert j < p or not any(gr)
        ops.append(op)
        graded.append(gr)
        big = [dict(col) for col in diff]
        big.extend({size+h: z for h, z in col.items()} for col in diff)
        for i, col in enumerate(chain):
            big[i].update({size+h: z for h, z in col.items()})
        assert sparse_rank(big)-2*b == sparse_rank(op)

    for i in range(p-1):
        a, c = graded[i:i+2]
        diffcols = [dict(v) for v in a]
        for v, w in zip(diffcols, c):
            add(v, w, -1)
        for j in range(d+1):
            src = [h for h in range(N) if layers[h] == j]
            left = sum(sparse_rank(M[h] for h in src) for M in (a, c))
            right = sparse_rank(diffcols[h] for h in src)
            assert left >= right+2*sparse_rank(apply(a, c[h]) for h in src)
    # k by k upper triangular on P, dense coefficients elsewhere.
    k = min(p, 3)
    coeff = [[[int(r == s == i) if i < p and r >= s else rng.randrange(1, 6)
               for i in range(n)] for s in range(k)] for r in range(k)]

    def block(operators):
        width = len(operators[0])
        for s in range(k):
            for h in range(width):
                out = {}
                for r in range(k):
                    for i, a in enumerate(coeff[r][s]):
                        if a:
                            add(out, {j+r*width: z for j, z in operators[i][h].items()}, a)
                yield out

    a, c = (sparse_rank(block(M)) for M in (ops, graded))
    assert a >= c >= sum(sparse_rank(M) for M in graded[:k])
    # A second computation uses the block map directly on the chain complex.
    big = [{h+size*j: z for h, z in col.items()} for j in range(2*k) for col in diff]
    for i, col in enumerate(block(raw)):
        big[i].update({k*size+h: z for h, z in col.items()})
    assert sparse_rank(big)-2*k*b == a
    return int(a > c), int(any(sparse_rank(ops[i]) > sparse_rank(graded[i])
                              for i in range(p)))


def constants():
    # Bound log(78*n/alpha) by its ceiling in base 2, a safe upper bound.
    for t in (8, 10, 16, 32, 64, 128, 256):
        # epsilon = 8/t. Check the thresholds for d as large as n / 2^(2t+19)
        # times epsilon^2 / (log_2 n)^2, using integer arithmetic only.
        for j in (128*t, 192*t, 256*t):
            n = 1 << j
            d = 64*n//((1 << (2*t+19))*t*t*j*j)
            m = (2*n+t-1)//t
            upper = (78*n).bit_length()
            l = 1+2*(1+isqrt(d*(upper+t+3)//2))
            k = (1 << (2*t+8))*l*l
            assert m >= 4*k+2*t and m*m >= 8*k*n*(3402+4*upper)
    print("21 sufficient parameter tests passed")


if __name__ == '__main__':
    data = [model(n, d, seed) for n in (3, 4, 5) for d in range(n-1)
            for seed in (23, 40, 79)]
    strict, scalar = (sum(t) for t in zip(*data))
    assert strict and scalar
    print(len(data), "mixed models. Strict rank losses, matrix / single:", strict, scalar)
    constants()
