"""Run python3 -IBS Ideals.py. Pure standard library. No fusion/trace/DM formula used.
For fixed multidegree compare actual generator spans, checking inclusion and
cardinality via the annihilator of their intersection over F2, F3 and Z/4.
"""

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product


def reduce_by(v, piv, m):
    v = dict(v)
    for x, row in piv.items():
        c = v.get(x, 0)
        if c:
            for j, a in row.items():
                t = (v.get(j, 0) - c * a) % m
                if t:
                    v[j] = t
                else:
                    v.pop(j, None)
    return v


def pivots(rows, m):
    piv, pending = {}, []
    for u in rows:
        v = reduce_by(u, piv, m)
        k = next((j for j, c in v.items() if c and (m != 4 or c % 2)), None)
        if k is None:
            if v:
                assert m == 4
                pending.append(v)
        else:
            z = pow(v[k], -1, m)
            piv[k] = {j: (a * z) % m for j, a in v.items()}
    if pending:
        rem = ({j: c // 2 for j, c in reduce_by(u, piv, 4).items()} for u in pending)
        return piv, pivots(rem, 2)[0]
    return piv, {}


def span_size(p, m):
    return (2 if m == 4 else 1) * len(p[0]) + len(p[1])


def inside(v, p, m):
    r = reduce_by(v, p[0], m)
    return not r or (
        m == 4
        and not any(c % 2 for c in r.values())
        and not reduce_by({j: c // 2 for j, c in r.items()}, p[1], 2)
    )


def solve(v, piv, m):
    for k, row in reversed(piv.items()):
        a = -sum(c * v.get(j, 0) for j, c in row.items()) % m
        if a:
            v[k] = a
    return v


def perp(p, N, m):
    units, evens = p
    for j in range(N):
        if j in units:
            continue
        # 2D*y=0 mod 4: lift a basis for ker(D mod 2), add 2 at even pivots
        if j in evens:
            yield solve({j: 2}, units, m)
        else:
            yield solve(solve({j: 1}, evens, 2), units, m)


@lru_cache(maxsize=512)
def basis(deg, a):
    return tuple(
        product(
            *(combinations_with_replacement(range(d + 1), n) for d, n in zip(deg, a))
        )
    )


def times(u, v):
    return tuple(tuple(sorted(a + b)) for a, b in zip(u, v))


@lru_cache(maxsize=256)
def gens(deg, W, t):
    # integers, ordinary products of coefficients by direct convolution
    c = [[] for _ in range(1 + sum(deg[j] for j in W))]
    for u in basis(deg, tuple(int(i in W) for i in range(len(deg)))):
        c[sum(map(sum, u))].append(u)
    return tuple(
        Counter(
            tuple(tuple(sorted(sum(z, ()))) for z in zip(*factors))
            for factors in product(*(c[j] for j in idx))
        )
        for idx in combinations_with_replacement(range(len(c)), t)
    )


def subsets(n):
    return [S for l in range(1, n + 1) for S in combinations(range(n), l)]


def check(deg, s, a, m):
    b = basis(deg, a)
    lookup = {v: i for i, v in enumerate(b)}
    N = len(b)
    mult = 2 if m == 4 else 1
    subs = subsets(len(deg))
    d = {S: sum(deg[i] for i in S) for S in subs}

    def power(W, t):
        r = tuple(ai - t * (i in W) for i, ai in enumerate(a))
        if min(r) < 0:
            return
        for g in gens(deg, W, t):
            for h in basis(deg, r):
                yield {lookup[times(x, h)]: v % m for x, v in g.items() if v % m}

    C = list(power(subs[-1], s))
    lhs = span_size(pivots(C, m), m)
    perp_rows = []
    kept_perps = []
    for S in subs:
        if any(a[i] >= s + d[S] - deg[i] for i in S):  # singleton spans whole piece
            continue
        L = pivots(
            (r for W in subs if set(W) <= set(S) for r in power(W, s + d[S] - d[W])), m
        )
        assert all(inside(r, L, m) for r in C), (deg, s, a, m, S, "containment")
        if not any(L):
            assert not lhs
            if len(S) == 1 or all(deg[i] > 0 for i in S):
                return False  # retained zero implies both intersections are zero
        dual = list(perp(L, N, m))
        perp_rows.extend(dual)
        if len(S) == 1 or all(deg[i] > 0 for i in S):
            kept_perps.extend(dual)
    rhs = mult * N - span_size(pivots(perp_rows, m), m)
    assert rhs == lhs, (deg, s, a, m, lhs, rhs)
    if 0 in deg:
        red = mult * N - span_size(pivots(kept_perps, m), m)
        assert red == lhs, (deg, s, a, m, "retained", lhs, red)
    return 0 < rhs < mult * N


def witness(deg, s, m):
    d = sum(deg)
    a = tuple(s + d - 1 - u for u in deg)
    b = basis(deg, a)
    lookup = {v: i for i, v in enumerate(b)}
    p = tuple(
        (0,) * sum(deg[:i]) + (u,) * (a[i] - sum(deg[:i])) for i, u in enumerate(deg)
    )

    def rows():
        for W in subsets(len(deg)):
            t = s + d - sum(deg[i] for i in W)
            r = tuple(ai - t * (i in W) for i, ai in enumerate(a))
            if min(r) < 0:
                continue
            for g in gens(deg, W, t):
                for h in basis(deg, r):
                    yield {lookup[times(x, h)]: v % m for x, v in g.items() if v % m}

    L = pivots(rows(), m)
    assert not inside({lookup[p]: 1}, L, m), (deg, s, m, "witness")


if __name__ == "__main__":
    from random import Random

    rng = Random(4206)
    for m in [2, 3, 4]:
        for trial in range(100):
            N = rng.randrange(1, 5)
            rows = [
                {i: x for i in range(N) if (x := rng.randrange(m))}
                for _ in range(rng.randrange(5))
            ]

            def brute(rs):
                return {
                    tuple(
                        sum(r.get(i, 0) * t for r, t in zip(rs, f)) % m
                        for i in range(N)
                    )
                    for f in product(range(m), repeat=len(rs))
                }

            p = pivots(rows, m)
            actual = brute(rows)
            assert len(actual) == (m if m != 4 else 2) ** span_size(p, m)
            assert brute(list(perp(p, N, m))) == {
                v
                for v in product(range(m), repeat=N)
                if all(sum(v[j] * c for j, c in r.items()) % m == 0 for r in rows)
            }
            assert all(
                inside({j: c for j, c in enumerate(v) if c}, p, m) == (v in actual)
                for v in product(range(m), repeat=N)
            )
        print("mod", m, "100 linear algebra exhaustive crosschecks passed", flush=True)
    cases = [
        ((1, 1, 1), 2, (4, 4, 4)),
        ((1, 2, 1), 1, (4, 3, 4)),
        ((1, 2, 1), 2, (4, 4, 4)),
        ((1, 1, 1, 1), 1, (3, 3, 3, 3)),
        ((1, 0, 1, 0), 2, (3, 4, 3, 4)),
        ((0, 0, 0), 2, (3, 3, 3)),
    ]
    for m in (2, 3, 4):
        for deg, s, max_a in cases:
            bits = [
                check(deg, s, a, m) for a in product(*(range(n + 1) for n in max_a))
            ]
            print(
                "mod",
                m,
                "degrees",
                deg,
                "s",
                s,
                "max_a",
                max_a,
                "checked",
                len(bits),
                "nonzero proper",
                sum(bits),
                flush=True,
            )
        for deg, s, low, high in [
            ((1, 2, 1), 3, 3, 5),
            ((1, 1, 1, 1), 2, 2, 4),
            ((1, 1, 0, 1), 2, 2, 4),
            ((2, 2, 1), 1, 1, 3),
            ((2, 1, 1, 1), 1, 1, 3),
        ]:
            bits = [
                check(deg, s, a, m)
                for a in product(range(low, high + 1), repeat=len(deg))
            ]
            print(
                "mod",
                m,
                "degrees",
                deg,
                "s",
                s,
                "range",
                low,
                high,
                "checked",
                len(bits),
                "nonzero proper",
                sum(bits),
                flush=True,
            )
        for deg in [(1,), (2,), (1, 1), (1, 2), (1, 1, 1), (1, 2, 1), (1, 1, 1, 1)]:
            for s in (1, 2):
                witness(deg, s, m)
        print("mod", m, "14 top monomial nonmembers confirmed", flush=True)
