#!/usr/bin/env python3
"""核对 SHEAR.md 的有源反演公式，不检验原铅笔的秩。"""
from itertools import combinations
from math import comb, prod
from random import Random

P = 1009
if not __debug__:
    raise SystemExit("请勿使用 -O，核对过程依赖 assert。")


def qpoly(nodes):
    """返回 ∏(u+s) 的升幂系数。"""
    result = [1]
    for s in nodes:
        result.append(0)
        for i in range(len(result)-1, 0, -1):
            result[i] = (s*result[i] + result[i-1]) % P
        result[0] = s*result[0] % P
    return result


def evaluate(coeffs, x):
    result = 0
    for c in reversed(coeffs):
        result = (result*x + c) % P
    return result


def interpolate(samples):
    """拉格朗日插值，节点两两不同。"""
    coeffs = [0]*len(samples)
    for x, y in samples.items():
        basis = qpoly(-b for b in samples if b != x)
        scale = y*pow(evaluate(basis, x), -1, P) % P
        for i, c in enumerate(basis):
            coeffs[i] = (coeffs[i] + scale*c) % P
    return coeffs


def test(k, a):
    m = k-a
    # X_i = Δ(T) Δ(Z) ∏ A_i(t) ∏ B_i(z) 的每个变量次数均合法。
    # 随机系数固定种子，通常在跨组对角线上不为零。
    rng = Random(1000*k+a)
    polynomials = [
        ([rng.randrange(P) for _ in range(m+2)],
         [rng.randrange(P) for _ in range(m)]) for i in range(k+1)
    ]

    def original(T, Z):
        denominator = prod(z-t for t in T for z in Z)
        scale = pow(denominator, -1, P)
        return [scale*prod(evaluate(A, t) for t in T)
                * prod(evaluate(B, z) for z in Z) % P
                for A, B in polynomials]

    def source(S):
        """由 (2) 单独构造各行，不使用 (3)。"""
        cols = {}
        for subset in combinations(sorted(S), a):
            T = frozenset(subset)
            cols[T] = original(T, S-T)
        result = {}
        for subset in combinations(sorted(S), a+1):
            H = frozenset(subset)
            row = [0]*k
            for t in H:
                col = cols[H-{t}]
                for j in range(k):
                    row[j] += col[j+1] + t*col[j]
            result[H] = [x % P for x in row]
        return result

    T = frozenset(range(1, a+1))
    Z = frozenset(range(a+1, 2*a+2))

    def scalar_rhs(S, z):
        """由各行右端得到标量递推的 h_j(z)。"""
        d = [0]*m
        for H, w in source(S).items():
            ell = len(T-H)
            c = (-1)**ell*pow((a+1)*comb(a, ell), -1, P)
            q = qpoly(S-H)
            for j in range(m):
                d[j] += c*sum(b*w[j+i] for i, b in enumerate(q))
        p = prod(z-t for t in T)
        return [p*x % P for x in d]

    expected = original(T, Z)
    recovered = [[0]*(a+1) for _ in range(m+1)]
    for z in Z:
        # 插值节点避开原求值点，使 (4) 在未参与插值的点上接受检验。
        samples = {}
        for x in range(2*a+2, 2*a+2+2*m):
            h = scalar_rhs(T | (Z-{z}) | {x}, x)
            samples[x] = evaluate(h[::-1], -x)
        R = interpolate(samples)
        g = (-1)**(m+1)*evaluate(R[m:], z) % P
        rhs = scalar_rhs(T | Z, z)
        assert evaluate(R, z) == evaluate(rhs[::-1], -z)
        divisor = prod(z-t for t in T)*prod(w-z for w in Z-{z})
        scale = pow(divisor, -1, P)
        for j in range(m+1):
            for ell in range(a+1):
                recovered[j][ell] += (-z)**ell*g*scale
            if j < m:
                g = (rhs[j] - z*g) % P
    for j, row in enumerate(recovered):
        for ell, value in enumerate(row):
            assert value % P == expected[j+ell], (k, a, j, ell)


def check_scalar(a):
    """第 3 节中以标量 s 取代移位的矩阵反演。"""
    R = frozenset(range(1, 2*a))
    s = 29
    rng = Random(765+a)
    y = {frozenset(t): rng.randrange(P) for t in combinations(sorted(R), a-1)}
    v = {}
    for h in combinations(sorted(R), a):
        H = frozenset(h)
        v[H] = sum((s+t)*y[H-{t}] for t in H) % P
    weighted = {H: n*prod(s+i for i in R-H) % P for H, n in v.items()}
    for T, expected in y.items():
        numerator = 0
        for H, w in weighted.items():
            ell = len(T-H)
            numerator += (-1)**ell*w*pow(a*comb(a-1, ell), -1, P)
        assert numerator % P == expected*prod(s+i for i in R-T) % P


if __name__ == "__main__":
    for k in range(1, 7):
        check_scalar(k)
        for a in range(k):
            test(k, a)
        print(f"k={k} 的 {k} 组反演均通过")
