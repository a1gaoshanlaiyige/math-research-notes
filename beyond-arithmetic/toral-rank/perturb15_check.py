"""Exact comparisons for PERTURB15.md. Finite matrix tests use F_101."""
from fractions import Fraction as F
from math import factorial
from random import Random
from balance_check import check, C, table, rank, constants as balance_constants


def constants():
    balance_constants()
    lo, hi = F('0.39894228'), F('0.39894229')
    for a in [F(27, 40), F(1)]:
        terms = [(-a*a/2)**i/factorial(i) for i in range(21)]
        phl, phu = lo*sum(terms[:20]), hi*sum(terms)
        pl, pu = [2*a*c*sum(x/(2*i+1) for i, x in enumerate(terms[:t]))
                  for c, t in [(lo, 20), (hi, 21)]]
        check(F(1, 2) < pl < pu < 1)
        sig = 2*phu-2*lo*(1-pu)
        if a == 1:
            check(8*a*phl/pu-2*sig/pl*3*F('.9') > F('1.010'))
        else:
            k = F(244, 193)
            check(2*sig/pl < F('.946') and 8*a*phl/pu > F('3.42858'))
            check(2*a*phl*(4-2*k)/pu > F('1.26129'))
            check(F('1.26129')-F('.946')*12*F('.022') > F('1.011'))


def transpose(M):
    return [list(zip(*m)) for m in M]


def two_kernels(M, B, D, triangular):
    n = len(M)
    U, Z, S = [], [], []
    for q in range(n+2):
        x, y = [table(t, q)[1] for t in (M, B)]
        both = rank([a+b for a, b in zip(x, y)])
        delta = rank([[i-j for i, j in zip(a, b)] for a, b in zip(x, y)])
        s, r = rank(x), rank(y)
        U.append(both-r)
        Z.append(both-s)
        S.append(s-r)
        check(0 <= max(U[-1], Z[-1]) <= delta and U[-1]-Z[-1] == S[-1])
        if triangular:
            check(S[-1] >= 0)
    for q in range(n-D):
        for row in ([U, S] if triangular else [U]):
            check(row[q]*C(n-D, q+1) <= row[q+1]*C(n-D, q))
    for q in range(1, n+1):
        check(Z[q]*C(n, q) >= Z[q+1]*C(n, q-1))
    return U, Z, S


def window(U, Z, S, D):
    n = len(S)-2
    check(S == S[::-1])
    qseq = list(range(n+2))
    w = [int(2*q >= n+1)+int(2*q > n+1) for q in qseq]
    bp = [C(n-D, q) for q in qseq]
    bm = [C(n, q-1) for q in qseq]
    right = lambda row: sum(i*j for i, j in zip(row, w))
    check(right(U)-sum(U) == right(Z)-sum(Z))
    check(right(Z)*sum(bm) <= right(bm)*sum(Z))
    if not right(bp):
        return
    for k in range(n//2+1):
        # Shifting the test by a constant does not affect the comparison.
        g = [int(k <= q <= n-k)+int(k <= q-1 <= n-k) for q in qseq]
        total = lambda row: sum(x*y*z for x, y, z in zip(w, g, row))
        check(total(U)*right(bp) <= total(bp)*right(U))
        check(total(Z)*right(bm) >= total(bm)*right(Z))
        check(total(S) == sum(x*y for x, y in zip(g, S)))


def examples():
    rng = Random(1501)
    count = 0
    for n in range(3, 7):
        for trial in range(12):
            triangular = trial % 3 == 0
            h = 3
            D = 1+trial%2
            # A square two-by-two block and a scalar in different directions.
            B = [[[rng.randrange(-2, 3)*int(
                (i < 2 and j < 2 and t < D) or (i == j == 2 and t >= n-D))
                   for j in range(h)] for i in range(h)] for t in range(n)]
            M = [[[B[t][i][j]+rng.randrange(-1, 2)*int(
                (not triangular and (trial%4 or i == 0)) or i < 2 == j)
                   for j in range(h)] for i in range(h)] for t in range(n)]
            if trial % 5 == 4:
                M = [B[t] if t%2 else [[0]*h for _ in range(h)] for t in range(n)]
                triangular = False
            original = two_kernels(M, B, D, triangular)
            dual = two_kernels(transpose(M), transpose(B), D, triangular)
            check(original[2] == dual[2][::-1])
            U, Z, S = [[x+y for x, y in zip(a, b)] for a, b in zip(original, dual)]
            window(U, Z, S, D)
            if triangular:
                window(S, [0]*len(S), S, D)
            count += 1
    print(count, 'matrix pairs and their transposes passed.')


if __name__ == '__main__':
    constants()
    examples()
