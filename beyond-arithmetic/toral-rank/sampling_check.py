"""Sharp retention of normalized Koszul ranks. Exact arithmetic, no packages."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb


@lru_cache(None)
def deviation(m, d):
    return Q(1, 2)-Q(sum(abs(d-j)*comb(m, j) for j in range(m+1)), m*2**m)


@lru_cache(None)
def wedge(n, d):
    if d == 0 or d == n+1:
        return Q(0)
    return Q(sum(min(comb(n, d-1)*comb(n, j), comb(n, d)*comb(n, j-1))
                 for j in range(1, n+1)), 2**n)


def difference(row, j):
    return 2*row[j]-row[j-1]-row[j+1]


def check(N, K, last):
    F = [deviation(N, d) for d in range(N+1)]
    G = []
    for d in range(N+1):
        total = comb(N, d)
        assert wedge(N-1, d) == total*F[d]
        weights = [comb(d, i)*comb(N-d, K-i) for i in range(K+1)]
        val = sum(a*deviation(K, i) for i, a in enumerate(weights))/comb(N, K)
        G.append(val)
        direct = sum(comb(N-K, j)*wedge(K-1, d-j)
                     for j in range(max(0, d-K), min(d, N-K)+1))
        assert val*total == direct
        if last:
            assert N*val == (N-d)*last[d % N]+d*last[d-1]
    assert G == G[::-1]
    ratios = [G[d]/F[d] for d in range(1, N)]
    a = [difference(G, d)/difference(F, d) for d in range(1, N)]
    for row in (a, ratios):
        assert all(row[d-1] >= row[d] for d in range(1, N//2))
    rho = 1-Q(2*comb(2*K, K), 4**K)
    assert rho == 2*sum(comb(K, i)*deviation(K, i) for i in range(K+1))/2**K
    assert rho <= min(ratios) == ratios[N//2-1] <= max(ratios) <= 1
    return G


if __name__ == "__main__":
    count = 0
    for K in range(2, 43):
        last = None
        for N in range(K, 43):
            last = check(N, K, last)
            count += 1
    print(count, "dimension pairs, sharp central blocks and uniform bounds passed")

