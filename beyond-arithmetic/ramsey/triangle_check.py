"""Integer cross-checks of TRIANGLE.md. No assumptions about the density of errors."""
from itertools import product
from random import Random


def tables(d):
    s = 2**d
    V = range(s*s)

    def q(x):
        a, b = x % s, x >> d
        return (-1)**(((a & b).bit_count() + a + b) % 2)
    qtab = [q(x) for x in V]
    polar = [[qtab[x ^ y] for y in V] for x in V]
    return s, polar


def check(table, weights, triples=False):
    s, q = table
    V = range(s*s)
    S = [x for x in V if weights[x]]
    n = sum(weights)
    # R,h,w below have denominator n^2, U has denominator n.
    R = s*sum(a*a for a in weights)
    U = [sum(weights[x]*row[x] for x in S) for row in q]
    h = -sum(weights[x]*U[x] for x in S)
    w = R-h
    D = [u+s*a for u, a in zip(U, weights)]
    assert w >= 0 and 6*R <= 3*n*n+11*w
    assert sum(u*u for u in U) == s*R
    assert sum(t*t for t in D) == 2*s*w
    assert sum(t*u for t, u in zip(D, U)) == s*w
    # T,Tp have denominator n^3.
    T, remainder = divmod(-sum(u**3 for u in U), s)
    assert remainder == 0
    Tp = sum(weights[x]*U[x]**2 for x in S)
    variance = n*Tp-h*h
    assert variance >= 0
    assert n*(Tp-T) >= (n*n+h)*(2*h-n*n)+2*variance
    assert (Tp-T)**2 <= R*(n*n+h)*w
    if h*2 >= n*n:
        assert (2*h-n*n)**2*(n*n+h) <= R*w*n*n
        assert (2*h-n*n)*(n*n+h) <= (2*n*n+h)*w
        assert (n*(Tp-T)-(2*n*n+h)*w)*(n*n+h) <= n*n*variance
    if triples:
        # Sum over ordered triples directly, independently of U and Fourier formulas.
        t = tp = p2 = p3 = 0
        for a, b, c in product(S, repeat=3):
            mass = weights[a]*weights[b]*weights[c]
            i,j,k = q[a][b], q[b][c], q[c][a]
            t += mass*i*j*k
            tp += mass*j*k
            if j == k == 1:
                p2 += mass
                if i == 1:
                    p3 += mass
        assert (t,tp) == (T,Tp)
        assert n*(Tp-T) == (n*n+h)*(2*h-n*n)+2*variance+8*n*(p2-p3)
    equality = w == 0 and 2*R == n*n
    if len(S) == 2*s and len({weights[x] for x in S}) == 1:
        # Translate the support, construct the perpendicular, check singularity.
        H = {x ^ S[0] for x in S}
        W = [v for v in V if all(q[v][x] == q[v][0]*q[0][x] for x in H)]
        geometric = len(W) == s//2 and all(q[v][0] == 1 for v in W)
        assert equality == geometric
    else:
        assert not equality
    return equality


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    rng = Random(20261228)
    n_cases = n_triples = 0
    for d in range(1,4):
        tab = tables(d)
        size = tab[0]**2
        if d <= 2:
            total = 0
            for mask in range(1, 1 << size):
                total += check(tab, [(mask >> i) & 1 for i in range(size)])
                n_cases += 1
            assert total == (1 if d == 1 else 10)
            print("Dimension",2*d,"uniform supports attaining equality:",total)
        for _ in range(100):
            support = set(rng.sample(range(size),rng.randint(1,min(size,18))))
            weights = [rng.randint(1,12) if x in support else 0 for x in range(size)]
            check(tab, weights, True)
            n_triples += 1
    print("Uniform supports:",n_cases,"Weighted direct-triple checks:",n_triples)
