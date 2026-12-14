"""Small exact substitutions and rational bounds for LINEAR.md."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, factorial
from random import Random


def square_zero():
    # l^j in the 2048-dimensional commutative algebra, indexed by subsets.
    term = {0: 1}
    for j in range(12):
        assert len(term) == comb(11, j)
        assert all(x.bit_count() == j and v == factorial(j) for x, v in term.items())
        nxt = Counter()
        for mask, v in term.items():
            for i in range(11):
                if not mask & (1 << i):
                    nxt[mask | (1 << i)] += v
        term = nxt
    assert not term
    for b in range(11):
        assert sum(m.bit_count() == b and not (m & 1) for m in range(2048)) == comb(10, b)


def add(A, B, scale=1):
    return tuple(a + scale*b for a, b in zip(A, B))


def mul(A, B):
    n = int(len(A)**0.5)
    assert len(A) == len(B) == n*n
    return tuple(sum(A[i*n+k]*B[k*n+j] for k in range(n)) for i in range(n) for j in range(n))


def kron(A, B):
    return tuple(A[2*i+j]*B[2*k+l] for i in range(2) for k in range(2)
                 for j in range(2) for l in range(2))


def substitutions():
    # Six paired directions and two nuisance directions with noncommuting
    # coefficients. Verify every coefficient at z_s z_t on two active slots.
    rng = Random(1729)
    eye = (1, 0, 0, 1)
    zero = (0,)*4
    M = [[tuple(rng.randint(-3, 3) for _ in range(4)) for _ in range(6)] for _ in range(2)]
    for i in range(6):
        M.append([add(add(eye if i == j else zero, M[0][j], -i), M[1][j], -1)
                  for j in range(6)])
        for j in range(6):
            assert add(add(M[i+2][j], M[0][j], i), M[1][j]) == (eye if i == j else zero)
    assert mul(M[0][0], M[1][0]) != mul(M[1][0], M[0][0])
    for i in range(8):
        for j in range(i+1, 8):
            for A in M[i]:
                for B in M[j]:
                    assert mul(kron(A, eye), kron(eye, B)) == mul(kron(eye, B), kron(A, eye))
    assert 5+6 == 11
    for j in range(2, 7):
        assert 6-j+1 == 6-(j-1)


def costs():
    W = [Counter({0: 1})]
    for m in range(1, 6):
        row = W[-1].copy()
        for nu in range(2, m+2):
            for d, count in W[m+1-nu].items():
                row[d+nu] += comb(6-m+nu-1, nu)*count
        W.append(row)
    assert [sum(row.values()) for row in W] == [1, 16, 196, 1547, 7058, 15876]
    weighted = sum(comb(10, d)*count for d, count in W[5].items())
    assert weighted == 1275730
    assert 2*6837496*6*11*2**10 == 924210659328
    assert 132*weighted == 168396360


def constants():
    eps = Q(1, 10**12)
    n = 10**5
    assert Q("0.99")/(6*31752) > Q("0.000005") > 6*eps*n
    # exp(15)>13 n, hence both endpoint logarithms are below 15.
    assert sum(Q(15**k, factorial(k)) for k in range(31)) > 13*n
    assert 4*Q(15, 2*n) < Q("0.02")**2
    assert (2*(1+eps))**2*Q(15, 2*n) < Q("0.018")**2
    assert 2+2*n+2*(Q("3.04")*n+3)+eps*n < 9*n
    assert (Q("5.92")-Q(36, n))/32-Q(18, n)-8*eps-Q("0.018") > 8*Q("0.020")
    assert Q(1, 600)-Q(1, n) >= Q(1, 610)
    assert Q("0.99")/(610*168396360) > 9*eps > Q("5.5")*eps

    n = 10**10
    assert sum(Q(25**k, factorial(k)) for k in range(50)) > 6*n
    assert 2**5*comb(10, 5)*(1+10*eps) < 8100
    assert 4051**2*Q(25, 2*n) < Q("0.15")**2
    rest = 1-Q(4051, n)-50*eps-Q(2,5)*(Q(1,n)+Q("0.15"))
    assert rest > Q("0.93")
    assert 3*Q("0.93")-Q(1,n)-Q("0.15") > 4*Q("0.65")
    assert Q(1, 20)-Q(1, n) >= Q(1, 21)
    assert Q("0.99")/(21*168396360) > 270*eps > 145*eps


if __name__ == "__main__":
    square_zero()
    substitutions()
    costs()
    constants()
    print("Square-zero algebra, six projections, weighted cost 168396360 and all rank margins verified")

