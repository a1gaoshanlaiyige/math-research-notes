"""Rational tests for GAP.md. No floating-point checks or external packages."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, factorial, isqrt
from random import Random


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def C(r, q):
    return comb(r, q) if 0 <= q <= r else 0


def recurrence(r):
    B = [F((r-q)*(2*r-1), r*(2*r-q-1)) for q in range(r+1)]
    for q in range(1, r+1):
        theta = F(r-1, (r-q+1)*(2*r-q-1))
        require(B[q] == (1-theta)*B[q-1], (r, q, "recurrence"))
    weights = [comb(r, q)*B[q] for q in range(r)]
    G = sum(w*(F(r, 2)-q) for q, w in enumerate(weights))/sum(weights)
    G2 = F(r-1, 2)*sum(w/(2*r-q-2) for q, w in enumerate(weights))/sum(weights)
    require(G == G2 and G > F(1, 3) and G*(3*r-4+2*G) >= r-1, (r, "gap"))


def coefficients(b):
    M = [min(comb(b, j), comb(b, j-1)) for j in range(1, b+1)]
    rho, eta = F(sum(M), 2**b), F(sum(M[1:-1]), b*2**b)
    g = [F(b-(2*j-b)**2, 4) for j in range(b+1)]
    gamma = sum(x*y for x, y in zip(g[1:], M))/sum(M)
    P = max(0, (2+eta-3*rho)/(4-3*rho))
    D = 1 + 4*P - gamma*(2-4*P)
    require(gamma >= 0 and 0 <= 2*eta < rho < 1, (b, "slopes"))
    return rho, eta, g, gamma, D


def thresholds():
    # Machin's formula, then pairs of alternating Taylor sums.
    def atan(k, n):
        return sum(F((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(n))
    pi_lo = 16*atan(5, 12)-4*atan(239, 5)
    pi_hi = 16*atan(5, 13)-4*atan(239, 4)
    lo, hi = F("0.39894228040"), F("0.39894228041")
    require(2*pi_hi*lo**2 < 1 < 2*pi_lo*hi**2, "normal density at zero")

    def normal(x, upper, integral=False):
        k = hi if upper else lo
        return k*sum((-x*x/2)**j/factorial(j)*(x/(2*j+1) if integral else 1)
                     for j in range(19 if upper else 18))

    def tail(x, upper):
        return F(1, 2) - normal(x, not upper, True)

    expected = ("9/5 9/5 112/85 112/85 269/341 256/341 46/93 46/93 "
                "71/193 71/193 200/793 200/793 235/1619 235/1619 "
                "1186/26333 1186/26333 -2633/53381").split()
    for b, exact in enumerate(expected, 1):
        D = coefficients(b)[-1]
        require(D == F(exact) and (D > 0) == (b <= 16), (b, D, "local coefficient"))

    cases = [(80, 1248479, 367), (80, 1248479, 244), (63, 1116174, 115),
             (63, 1116174, 92), (34, 902242, 32), (31, 881068, 25),
             (37, 923606, 7), (45, 981481, 5)]
    for b, (a, m, k) in enumerate(cases, 1):
        x, u, v, c = F(a, 100), F(m, 10**6), F(m+1, 10**6), F(k, 100)
        require(2*tail(u, False) > tail(x, True) > tail(x, False) > 2*tail(v, True),
                (b, "quantile bracket"))
        L1_lo = 4*normal(v, False)-2*normal(x, True)
        L1_hi = 4*normal(u, True)-2*normal(x, False)
        L2_lo = 4*u*normal(v, False)-2*x*normal(x, True)
        require(0 < L1_lo <= L1_hi < 6*lo/(b+1), (b, "prefix"))
        D = coefficients(b)[-1]
        require(2*D*L2_lo-c*(b+1)*L1_hi > F(501, 1000), (b, "threshold"))


def rank(columns):
    """Column rank over Q, sparse dictionary input."""
    pivots = {}
    for col in columns:
        v = {k: F(w) for k, w in col.items() if w}
        while v:
            i = min(v)
            if i not in pivots:
                pivots[i] = {k: w/v[i] for k, w in v.items()}
                break
            scale = v[i]
            for k, w in pivots[i].items():
                new = v.get(k, 0)-scale*w
                if new:
                    v[k] = new
                else:
                    v.pop(k)
    return len(pivots)


def ranks(mats):
    """mats[i][j][k] is row k of column j of multiplication by e_i."""
    r, n = len(mats), len(mats[0])
    def columns(q):
        for mask in range(2**r):
            if mask.bit_count() != q:
                continue
            for j in range(n):
                col = {}
                sign = 1
                for i, mat in enumerate(mats):
                    bit = 1 << i
                    if mask & bit:
                        for k, x in enumerate(mat[j]):
                            if x:
                                col[mask-bit, k] = sign*x
                        sign = -sign
                yield col
    return [rank(columns(q)) for q in range(r+1)]


def examples(r):
    # A_i(x) = e_i x in Sym^2 W.  The B_i : Sym^2 W -> (Sym^2 W)^*
    # arise from symmetric quintics, so B_i A_j = B_j A_i.
    pairs = list(combinations_with_replacement(range(r), 2))
    ell = len(pairs)
    idx = [[pairs.index(tuple(sorted((i, j)))) for j in range(r)] for i in range(r)]
    A = [[[int(idx[i][j] == k) for k in range(ell)] for j in range(r)] for i in range(r)]
    T = ranks(A)
    require(T == [r*C(r, q)-C(r, q+1) for q in range(r+1)], (r, "free case"))
    t = F(sum(T), 2**r)
    rng = Random(331+r)
    basis = [[int(i == j) for j in range(r)] for i in range(r)]
    points = [[rng.randrange(-1, 2) for _ in range(r)] for _ in range(2*r)]
    for sample in [[], basis, points[:2], basis+points]:
        mats = [[[sum(u[i]*u[j]*u[k]*u[l]*u[h] for u in sample) for l, h in pairs]
                 for j, k in pairs] for i in range(r)]
        V = ranks(mats)
        v = F(sum(V), 2**r)
        for b in range(1, r+1):
            z = ranks(mats[:b]) if b < r else V
            ve = F(sum(z), 2**b)
            d = z[1]
            a = rank({(i, j, k): mats[i][idx[j][x]][k]
                      for i in range(b) for j in range(b) for k in range(ell)}
                     for x in range(r))
            rem = [V[q]-sum(z[j]*C(r-b, q-j) for j in range(b+1)) for q in range(r+1)]
            require(min(rem) >= 0 and rem[0] == 0 and rem[1:] == rem[:0:-1],
                    (r, b, "residual reflection"))
            ratios = [F(rem[q], C(r-b, q)) for q in range(r-b+1)]
            require(ratios == sorted(ratios), (r, b, "residual monotonicity"))
            require(t <= ell-d+a+b*2**b*(v-ve), (r, b, "coupled rank"))
            require(b < 2 or z[2] <= b*d-a, (r, b, "adjacent annihilator"))
            rho, eta, g, gamma, _ = coefficients(b)
            require(ve <= rho*d-eta*a <= rho*ell-eta*t+eta*b*2**b*(v-ve),
                    (r, b, "local rank"))
            require(sum(x*y for x, y in zip(z, g)) <= gamma*sum(z), (r, b, "profile"))
    return 4*r


def tails(r, b):
    """Integer tests of single- and double-tail identities in §5."""
    c = [C(r, q) for q in range(r+1)]
    w = [C(r-b+1, q-b) for q in range(r+1)]
    K = sum((1 if 2*q == r else 2)*w[q] for q in range(r//2+1))
    a, x = r//2-2*isqrt(r), r//2-isqrt(r)
    Ka, Kx = 2*sum(w[:a+1]), 2*sum(w[:x+1])
    require(0 < 2*Ka < Kx and 2*Kx < K, (r, b, "masses"))
    Y = [C(r-b, q) for q in range(r-b+1)]
    templates = []
    for j, Kj in [(a, Ka), (x, Kx)]:
        # The integer vector equals (K-Kj) times the corresponding test.
        h = [Kj-K if min(q, r-q) <= j else Kj for q in range(r+1)]
        templates.append(h)
        sums = [sum(c[q]*h[q-i] for q in range(i, r+1)) for i in range(4)]
        require(sums[0] == Kj*2**r-2*K*sum(c[:j+1]), (r, b, j, "mass"))
        for i in range(1, 4):
            jump = sum(c[j+k]-c[j+1-k] for k in range(1, i+1))
            require(sums[0]-sums[i] == K*jump-(K-Kj)*sum(c[:i]), (r, b, j, i))
        for shift in range(b+1):
            shifted = sum(v*h[q+shift] for q, v in enumerate(Y))
            tails_mass = sum(Y[:j-shift+1])+sum(Y[:j-b+shift+1])
            require(shifted == Kj*2**(r-b)-K*tails_mass, (r, b, j, shift))
    h = [Ka*(min(q, r-q) <= x)-Kx*(min(q, r-q) <= a) for q in range(r+1)]
    require(all(K*t == Kx*u-Ka*v for t, u, v in zip(h, *templates)), (r, b, "linearity"))
    for h in [templates[0], h]:
        unit = -min(h)
        first = second = third = 0
        for q in range(r+1):
            if 2*q <= r:
                first += (1 if 2*q == r else 2)*w[q]*h[q]
            theta = unit*((2*q > r+3)-(2*q < r+3))
            second += (r*c[q]-(c[q+1] if q < r else 0))*((h[q-2] if q >= 2 else 0)-theta)
            third += c[q]*((h[q-1] if q else 0)-theta)
            require(first <= 0 <= min(second, third), (r, b, q, "prefix"))
        require(first == 0, (r, b, "zero prefix"))


def local(r):
    """Check each elementary comparison in (13), including central multiplicity."""
    def M(i):
        return r*C(r, i)-C(r, i+1)
    def B(i):
        return C(r, i)+C(r, i-1)
    previous = [0]*4
    for q in range(r//2+1):
        actual = [F(d, B(q)) for d in
                  (M(r-q+2), M(r-q+3), C(r, r-q+1), C(r, r-q+2))]
        expected = [F(q*(q-1), r-q+3), F(q*(q-1)*(q-2), (r-q+2)*(r-q+4)),
                    F(q, r+1), F(q*(q-1), (r+1)*(r-q+2))]
        require(actual == expected and all(x <= y for x, y in zip(previous, actual)),
                (r, q, "monotonicity"))
        previous = actual
        require(M(q+2) >= M(r-q+3) and C(r, q+1) >= C(r, r-q+2),
                (r, q, "lower and upper"))
        # The four nonpermanent entries of L_q, with dual coordinates identified.
        def coordinates(i):
            def self_dual(p, j):
                return [(p, min(j, r+p-1-j))] if p-1 <= j <= r else []
            G = [(5, i+2)] if 4 <= i+2 <= r else []
            Gdual = [(5, r+3-i)] if 4 <= i+1 <= r else []
            return sorted(G + Gdual + self_dual(6, i+2) + self_dual(4, i+1))
        require(coordinates(q) == coordinates(r+1-q), (r, q, "reflection"))
        weight = [int(i == q)+int(i == r-q) for i in range(r+1)]
        for k in range(4):
            require(sum(C(r, i+k)*w for i, w in enumerate(weight))
                    == C(r, q+k)+C(r, q-k), (r, q, k, "reflected shifts"))


def entropy():
    def cubic(z):
        return z**3-2*z**2-1
    lo, hi = F("2.205569430"), F("2.205569431")
    require(cubic(lo) < 0 < cubic(hi), "cubic")
    t = 1/(1+hi)
    require(F("0.311957055") < t < 1/(1+lo) < F("0.311957056"), "critical point")
    def log_upper(x):
        # For 0<x<1 all terms in the remaining tail are negative.
        return sum((-1)**(k+1)*(x-1)**k/k for k in range(1, 42))
    require(t*log_upper(2*t)+(1-t)*log_upper(2-2*t) < F("0.07249"), "entropy")


if __name__ == "__main__":
    for r in range(2, 81):
        recurrence(r)
    thresholds()
    print("79 recurrences, 17 local coefficients, 8 strict thresholds (margin > 0.001)")
    print("Coupled Koszul rank tests:", sum(examples(r) for r in range(2, 6)))
    for r in (127, 128, 257, 258):
        for b in range(17):
            tails(r, b)
    print("68 single- and double-tail tests")
    for r in range(2, 101):
        local(r)
    entropy()
    print("99 local profile tests and exact entropy bound")
