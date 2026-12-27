"""Exact checks for MIXED.md. Counts in the full degree range, including tails."""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache


@lru_cache(None)
def block(n, d, a):
    if not 0 <= a <= n-d:
        return (0,)*(n+d+1)
    return tuple(min(comb(n, a)*comb(n, i), comb(n, a+d)*comb(n, i-d) if i >= d else 0)
                 for i in range(n+d+1))


def restrict(m, d, i):
    if i < d:
        return (m-i)*(m+1), 0
    if i >= m:
        return 0, (i+1-d)*(m+1)
    return (m-i)*(m-i+d), (i+1-d)*(i+1)


def check_cap(n, k, d, w):
    half = (n+d)//2
    assert w == w[::-1] and all(w[i] >= w[i+1] for i in range(half))
    mid = [0 if i < d else min(comb(n, i), comb(n, i-d)) for i in range(n+d+1)]
    factor = 2**(n-k)
    answer = Q(factor*sum(a*b for a, b in zip(w, mid)), sum(mid))
    assert 1 >= answer >= 1-Q(sum(comb(2*k, j) for j in range(k-d, k+d)), 4**k)
    a0 = (n-d)//2
    for a in range(n-d+1):
        src = block(n, d, a)
        total = sum(comb(n-k, t)*sum(block(k, d, a-t)) for t in range(n-k+1))
        assert total == sum(x*y for x, y in zip(w, src))
        assert answer <= Q(factor*total, sum(src))
        if a in (a0, n-d-a0):
            assert answer == Q(factor*total, sum(src))
    if d == 1:
        from sampling_check import deviation
        N, K = n+1, k+1
        b = N//2
        assert answer*deviation(N, b)*comb(N, K) == sum(
            comb(b, j)*comb(N-b, K-j)*deviation(K, j) for j in range(K+1))
    return answer


def main():
    for d, lower, upper in [(5, 467, 468), (9, 738, 739)]:
        mass = sum(comb(256, j) for j in range(128-d, 128+d))
        assert lower*4**128 < 1000*mass < upper*4**128
    count = 0
    for d in range(1, 11):
        for k in range(d, 26):
            w = [Q(1)]*(k+d+1)
            last = 1
            for n in range(k, 26):
                if n > k:
                    new = [Q(0)]*(n+d+1)
                    for i, value in enumerate(w):
                        alpha, beta = restrict(n, d, i)
                        new[i] += alpha*value/(n*(n+1))
                        new[i+1] += beta*value/(n*(n+1))
                        for a in range(n-d+1):
                            full = block(n, d, a)
                            actual = block(n-1, d, a)[i]+block(n-1, d, a-1)[i]
                            assert alpha*full[i]+beta*full[i+1] == n*(n+1)*actual
                    assert new[d] == Q(n-d, n+1)*w[d]
                    assert new[d-1] == Q(n-d+1, n)*w[d-1]
                    w = new
                current = check_cap(n, k, d, w)
                assert current <= last
                last = current
                count += 1
    for d in range(1, 17):
        for k in range(d, 41):
            central = sum(comb(2*k, j) for j in range(k-d, k+d))
            assert sum(sum(block(k, d, b)) for b in range(k-d+1)) == 4**k-central
    print(count, "mixed-degree triples, restriction weights and limiting constants passed")


if __name__ == "__main__":
    main()
