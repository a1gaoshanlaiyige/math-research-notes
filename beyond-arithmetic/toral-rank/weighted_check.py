"""Exact tests of the two target projections in WEIGHTED.md, §§3–4."""
from fractions import Fraction as F
from random import Random

from lowslice_check import diagonal, dot, orthogonal, remove_projection
from power_check import run as check_exponents


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def contraction(v, i):
    bit = 1 << i
    return [0 if j & bit else (-1)**((j & (bit-1)).bit_count())*v[j+bit]
            for j in range(len(v))]


def units(d):
    for i in range(d):
        yield [int(i == j) for j in range(d)]


def complement(basis, length):
    return orthogonal(remove_projection(v, basis) for v in units(length))


def case(r, p, k, ell, i0, seed):
    # P_0 has dimension p, K_0 has codimension k, I_0 has dimension i0.
    # The elementary tests only use the displayed decomposition as an upper
    # bound; it need not attain the minimum slice rank for this sample.
    m, s, N = 1, 2, 2**r
    d = r-p+k+i0
    rng = Random(seed)

    def entries(b, c):
        return [[rng.randrange(-1, 2) for _ in range(c)] for _ in range(b)]

    T = [entries(ell, r) for _ in range(r)]
    for a in range(r):
        for b in range(a+1):
            for y in range(ell):
                if y >= i0 and ((a < p and b >= k) or (b < p and a >= k)):
                    T[a][y][b] = 0
                T[b][y][a] = T[a][y][b]
    U = [entries(s, m) for _ in range(r)]
    # The two contractions include the coefficient index b, hence X delta = 0.
    X = [entries(s, r) for _ in range(r)]

    def apply(v, target_dim, matrices, twice=False):
        out = [0]*(target_dim*N)
        for a, mat in enumerate(matrices):
            for b in range(len(v)//N):
                w = contraction(v[b*N:(b+1)*N], a)
                if twice:
                    w = contraction(w, b)
                for y in range(target_dim):
                    if mat[y][b]:
                        for j, x in enumerate(w):
                            out[y*N+j] += mat[y][b]*x
        return out

    B2 = orthogonal([u for a in range(r) for u in contraction(v, a)] for v in units(N))
    columns = [apply(v, ell, T) for v in units(r*N)]
    B4 = orthogonal(columns)
    T_kernel = complement(orthogonal(zip(*columns)), r*N)
    B5 = orthogonal([apply(v, s, U) for v in units(m*N)]
                    + [apply(v, s, X, True) for v, _ in T_kernel])
    S = [col+apply(v, s, X, True) for col, v in zip(columns, units(r*N))]
    S += [[0]*(ell*N)+apply(v, s, U) for v in units(m*N)]
    rowspace = orthogonal(zip(*S))
    require(len(rowspace) == len(B4)+len(B5), "two target projections")

    def moment(basis, dimension):
        return sum(x*((j & (2**p-1)).bit_count()-F(p, 2))
                   for j, x in enumerate(diagonal(basis, dimension*N)))/N

    src = moment(rowspace, r+m)
    m4, m5 = moment(B4, ell), moment(B5, s)
    require(src >= 0 and src-m4-m5 <= k+i0+2*s, "full minor weights")
    require(-moment(B2, r)-m4-m5 <= 1+d+2*s, "projection bound (6)")

    # Take Z equal to the whole ambient space for this projection test.
    lam = F(1, 7)
    alpha = [lam*F(i+1, p) for i in range(p)]
    before = after = F(0)
    for basis, dimension in ((B2, r), ([], m), (B4, ell), (B5, s)):
        for v, _ in basis:
            for a in range(r):
                require(not any(remove_projection(contraction(v, a), basis)), "stability")
        loss = F(0)
        for v, vv in complement(basis, dimension*N):
            for a in range(p):
                w = contraction(v, a)
                projected = remove_projection(w, basis)
                norm1, norm2 = dot(w, w)/vv, dot(projected, projected)/vv
                before += alpha[a]*norm1
                after += alpha[a]*norm2
                loss += norm1-norm2
        require(loss == -2*N*moment(basis, dimension), "leakage identity (5)")
    require(0 <= before-after <= 2*lam*(1+d+2*s)*N, "weighted bound (7)")


if __name__ == "__main__":
    check_exponents()
    cases = [(2, 1, 1, 2, 0), (2, 2, 0, 1, 1), (3, 2, 1, 2, 1),
             (3, 3, 2, 1, 0), (3, 1, 0, 2, 0), (3, 3, 0, 2, 1)]
    for i, args in enumerate(cases):
        case(*args, 230+i)
    print("Six two-target projection tests, rational arithmetic")
