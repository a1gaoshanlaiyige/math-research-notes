"""SECOND.md 的有限检查。Python 3.8+，只用标准库及同目录的 check.py。"""
from itertools import product
from math import isqrt
from fractions import Fraction as F
from check import RAYS, Z, sq, primitive, graph_check

if not __debug__:
    raise SystemExit("请不要使用 -O。")

TYPES = [(i, j) for i in range(4) for j in range(i+1)]
D, E = 3, 4
POWERS = (6, 9, 12, 15, 20, 26, 32)


def cut(rays, i, j, scale):
    val = {}
    for r in rays:
        z = (scale+2)**2 * sq(r)
        k = isqrt((z-1)//2)+1
        assert 2*(k-1)**2 < z <= 2*k*k
        val[r] = scale*(r[i]+r[j])-k
    out = {r for r, v in val.items() if v <= 0}
    for r, v in val.items():
        for q, w in val.items():
            if v < 0 < w:
                out.add(primitive(tuple(w*a-v*b for a, b in zip(r, q))))
    assert out
    return out


def profiles(N, M, A):
    # S 类尾向量的长度至少为 a*(1-3/N)。
    assert 2*7071**2*N**2 <= 10000**2*(N-3)**2
    assert 3*57734**2*N**2 <= 100000**2*(N-3)**2
    S = (RAYS - {Z, (100000, 57735, 57735, 57735, 0)}) | {
        (N, N-3, 0, 0, 0), (2*N, N-3, N-3, N-3, N-3),
        (100000, 57734, 57734, 57734, 0)}
    assert len(S) == 8 and (1, 1, 0, 0, 0) in S
    result = {}
    for i, j in TYPES:
        rows = []
        for rays, twice_c in ((RAYS, 1), (S, 2*A)):
            if i < 3:
                rays = cut(rays, i, D, N*M)
            if j < 3:
                rays = cut(rays, j, E, N*M)
            for r in rays:
                u = 2*N*(r[1]+r[2]-r[0])-twice_c*r[0]
                rows.append((r, sq(r), u))
        result[i, j] = rows
    return result


def forbidden(m):
    """返回左右型及需减去的尾坐标乘积。"""
    for left, right in product(TYPES, repeat=2):
        i, j = left
        for s, t, swap in product((0, 1), repeat=3):
            p, q = right[::-1] if swap else right
            cost = 3+(i+p if s else max(i,p))+(j+q if t else max(j,q))
            if cost > m:
                continue
            if s and t and (j or i == 3) and (right[1] or right[0] == 3):
                continue
            if left == right == (3, 0) and s and not swap:
                continue
            terms = []
            if s:
                terms.append((D, D+swap))
            if t:
                terms.append((E, E-swap))
            yield left, right, tuple(terms)


def dominates(big, small):
    L, R, neg = big
    l, r, sub = small
    if any(a < b for a, b in zip(L+R, l+r)):
        return False
    # dd'+ee' 最大，其次 de'+ed' 可以覆盖任一交叉乘积或 ee'。
    if not sub or neg == ((D,D), (E,E)):
        return True
    if len(sub) == 2:
        return neg == sub
    i, j = sub[0]
    return any(p <= i and q <= j for p, q in neg)


def maximal(m):
    choices = set(forbidden(m))
    out = {x for x in choices if not any(
        y != x and dominates(y, x) for y in choices)}
    # 直接复核每个原始情形，允许左右互换。
    keep = {x for x in out if x[0] <= x[1]}
    for l, r, neg in choices:
        mirror = (r, l, tuple(sorted((j, i) for i, j in neg)))
        assert any(dominates(y, (l, r, neg)) or dominates(y, mirror)
                   for y in keep)
    return sorted(keep)


def verify(m, N, M, W, A):
    P = profiles(N, M, A)
    K = 2*N*W
    tasks = [(l, r, terms, False) for l, r, terms in maximal(m)]
    if m == 9:
        tasks.append(((1,1), (1,1), ((D,D),(E,E)), True))
    count = 0
    for l, r, terms, aligned in tasks:
        for x, xx, u in P[l]:
            for y, yy, v in P[r]:
                if aligned:
                    h = x[0]*y[0]+x[1]*y[2]+x[2]*y[1]
                else:
                    h = x[0]*y[2]+x[1]*y[1]+x[2]*y[0]
                h -= sum(x[i]*y[j] for i, j in terms)
                g = K*h-u*y[0]-v*x[0]
                assert g > 0 and 4*g*g > K*K*xx*yy, (m,l,r,x,y)
                count += 1
    return count


def main():
    prev = F(1,1000)
    total = 0
    for m, power in enumerate(POWERS, 3):
        N = 10**power
        M, W, A = (10, 5, 16) if m <= 6 else (500, 100, 320)
        assert 3*(A+6) <= N*prev
        assert 4*(A+6)*1000 < N and 12*(A+6)**2 <= N
        prev = F(1,N*M)
        count = verify(m, N, M, W, A)
        print("m =", m, "射线对", count, "允许单位误差", prev, flush=True)
        total += count
    assert prev == F(2,10**35)
    assert total == 799769
    print("射线对总数", total, flush=True)
    graph_check()


if __name__ == "__main__":
    main()
