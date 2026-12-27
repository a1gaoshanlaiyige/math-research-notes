"""Check the complete-graph interpolation maps in characteristic 101."""
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from functools import lru_cache

MOD = 101


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            i = min(v)
            if i not in pivots:
                a = pow(v[i], -1, MOD)
                pivots[i] = {k: a*b % MOD for k, b in v.items()}
                break
            c = v[i]
            for k, x in pivots[i].items():
                r = (v.get(k, 0)-c*x) % MOD
                if r:
                    v[k] = r
                else:
                    v.pop(k, None)
    return len(pivots)


@lru_cache(None)
def injection(n, p, u, v, symmetric):
    """The basis of W is e_1-e_0,...,e_n-e_0. Test J or K dual."""
    assert 1 <= p <= n and min(u, v) <= p and max(u, v) <= n+1
    if symmetric:
        assert u == v
        monomials = list(combinations_with_replacement(range(u), 2))
    else:
        monomials = list(product(range(u), range(v)))
    full = list(combinations(range(1, n+1), p))
    col = {key: k for k, key in enumerate(full)}
    def matrix():
        for i, j in product(range(n+1), repeat=2):
            if i == j or symmetric and i > j:
                continue
            vals = [(pow(i, a, MOD)*pow(j, b, MOD) +
                     (pow(i, b, MOD)*pow(j, a, MOD) if symmetric and a != b else 0)) % MOD
                    for a, b in monomials]
            for J in combinations(range(1, n+1), p-1):
                row = {}
                for a in range(1, n+1):
                    if a in J:
                        continue
                    c = ((a == i)-(a == j)-(i == 0)+(j == 0))*(-1)**sum(x < a for x in J)
                    if c:
                        m = col[tuple(sorted(J+(a,)))]
                        for k, f in enumerate(vals):
                            if f:
                                row[k*len(full)+m] = c*f % MOD
                yield row
    assert rank(matrix()) == len(full)*len(monomials), (n, p, u, v, symmetric)
    return 1


def composition(n):
    """K J is linear in the product. Test all bidegrees and both orientations."""
    w = [pow(prod(i-j for j in range(n+1) if j != i), -1, MOD) for i in range(n+1)]
    for a, b in product(range(n), repeat=2):
        z, y = [0]*(n+1), [0]*(n+1)
        for i, j in product(range(n+1), repeat=2):
            t = w[i]*w[j]*(i**a*j**b)
            z[i] += t
            z[j] -= t
            if i < j and max(a, b) <= n-2:
                t *= i-j
                t += w[i]*w[j]*(i-j)*(i**b*j**a)
                y[i] += t
                y[j] -= t
        assert all(x % MOD == 0 for x in z+y)


def main():
    for n in range(2, 8):
        composition(n)
        for q in range(1, n):
            for a in (q-1, q):
                assert comb(n+1, 2)*comb(n-1, a) == (
                    comb(q+1, 2)*comb(n, a+1)+comb(n-q+1, 2)*comb(n, a))
                injection(n, a+1, q, q, True)
                injection(n, n-a, n-q, n-q, True)
            assert n*(n+1)-(n-q)*(n-q+1)-q*(q-1) == 2*q*(n-q+1)
    for n in range(2, 6):
        for D in range(2, n+2):
            for j in range(D-2, n):
                for a in range(D+1):
                    if 1 <= j+2-a <= n:
                        injection(n, j+2-a, j+2-D, j+1, False)
                    if 0 <= j-a < n:
                        injection(n, n-j+a, n-j+D-1, n-j, False)
    print("Graph maps: %s distinct injection matrices, symmetric and directed products passed" %
          injection.cache_info().misses)


if __name__ == "__main__":
    main()
