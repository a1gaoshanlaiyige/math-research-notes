"""Exact finite checks for NOTE.md. Python 3.8+, no third-party modules."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt
from functools import reduce

if not __debug__:
    raise SystemExit("Please enable assertions (run without -O).")


def sq(r):
    return sum(x*x for x in r)


def primitive(r):
    g = reduce(gcd, r)
    return tuple(x//g for x in r)


U = (1, 1, 0, 0, 0)
Z = (2, 1, 1, 1, 1)
RAYS = {U, Z, (10000, 7071, 7071, 0, 0), (100000, 57735, 57735, 57735, 0),
        (1, 1, 1, 0, 0), (1, 1, 1, 1, 0), (1, 1, 1, 1, 1)}
assert 2*7071**2 < 10000**2 and 3*57735**2 < 100000**2


def cut(rays, i, j):
    # h(x) <= ||x|| / sqrt(2), using a rational upper bound on each norm.
    scale = 10**6
    values = {}
    for r in rays:
        n = scale**2 * sq(r)
        ceiling = isqrt((n-1)//2) + 1
        assert 2*(ceiling-1)**2 < n <= 2*ceiling**2
        values[r] = scale*(r[i]+r[j])-ceiling
    out = {r for r, v in values.items() if v <= 0}
    for r, v in values.items():
        for q, w in values.items():
            if v < 0 < w:
                out.add(primitive(tuple(w*x-v*y for x, y in zip(r, q))))
    assert out
    return out


def profile(i, j):
    rays = RAYS
    if i < 3:
        rays = cut(rays, i, 3)
    if j < 3:
        rays = cut(rays, j, 4)
    return [(r, sq(r)) for r in rays]


def cone_check():
    profiles = {(i, j): profile(i, j) for i in range(4) for j in range(i+1)}
    count = 0
    for left, right in combinations_with_replacement(profiles, 2):
        i, j = left
        for s, t, swap in product((0, 1), repeat=3):
            p, q = right[::(-1 if swap else 1)]
            cost = 3+(i+p if s else max(i,p))+(j+q if t else max(j,q))
            if cost > 9:
                continue
            # Exceptions: both opposite and both profiles cover both tails,
            # or a (3,0) profile paired with a full profile or another (3,0).
            if s and t and (j or i == 3) and (right[1] or right[0] == 3):
                continue
            if left == right == (3, 0) and s and not swap:
                continue
            for x, xx in profiles[left]:
                for y, yy in profiles[right]:
                    h = (x[0]*y[2]+x[1]*y[1]+x[2]*y[0]
                         -s*x[3]*y[3+swap]-t*x[4]*y[4-swap])
                    assert h > 0 and 4*h*h >= xx*yy, (left,right,s,t,swap,x,y)
                    if 4*h*h == xx*yy:
                        assert x in (U,Z) or y in (U,Z), (x,y)
                    count += 1
    assert count == 164907
    print("Cone inequalities checked:", count)


V = tuple(range(-5,0))+tuple(range(1,6))
E = [e for e in combinations(V,2) if sum(e)]


def graph_score(edges):
    adj = {v:set() for v in V}
    for x,y in edges:
        adj[x].add(y)
        adj[y].add(x)
    stars = [len(a) for a in adj.values() if len(a) >= 4 and len(set(map(abs,a))) == 4]
    score = sum(d-3 if d < 8 else 8 for d in stars)
    for x,y in edges:
        for z in adj[x] & adj[y]:
            if z <= max(x,y):
                continue
            score += 1
            tri = {x,y,z}
            h,k = sorted({1,2,3,4,5}-set(map(abs,tri)))
            for u,v in product((h,-h),(k,-k)):
                a,b,c,d = (tri & adj[w] for w in (u,v,-u,-v))
                if ((a & b and (c & d or len(c) == 3 or len(d) == 3))
                    or (len(a) == 3 and (len(c) == 3 or len(d) == 3))
                    or len(b) == len(d) == 3):
                    score += 1
                    break
    return score


def graph_check():
    rest = [e for e in E if 1 not in e]
    assert len(E) == 40 and len(rest) == 32
    total = 0
    for m in range(4,10):
        row = []
        for d in range(4,min(m,8)+1):
            first = [(1,x) for x in (2,3,4,5,-2,-3,-4,-5)[:d]]
            best = 0
            for tail in combinations(rest,m-d):
                total += 1
                edges = first+list(tail)
                score = graph_score(edges)
                best = max(best,score)
                if score > m or (m <= 8 and score == m):
                    assert (m,d) in ((8,8),(9,8)) or (m == 9 and
                           all(x>0 and y>0 for x,y in edges)), edges
            row.append(best)
        assert row == {4: [1], 5: [2,2], 6: [3,3,3], 7: [5,4,5,4],
                       8: [7,7,6,6,8], 9: [11,9,9,8,10]}[m]
        print("m =",m,"maxima by d =",row)
    assert total == 290325
    print("Labelled cases checked:",total)


def cubic_check():
    # Normalized Gegenbauer polynomials in dimension four, ascending coefficients.
    P = [(1,), (0,1), (F(-1,3),0,F(4,3)), (0,-1,0,2)]
    for name,c,b,d,limit in (("A4",F(6,5),F(2,3),220,11),
                              ("D4",F(1),F(1),56,9)):
        B = c*(1+F(2,d))**2
        assert B < F(3,2)
        s = 1-1/B
        coef = [(2*b-s)/4-b*b*s, b*b-2*b*s+F(1,2),
                (2*b-s)*F(3,4), F(1,2)]
        assert min(coef)>0
        assert [sum(c*p[i] for c,p in zip(coef,P) if i<len(p))
                for i in range(4)] == [-b*b*s,b*b-2*b*s,2*b-s,1]
        val = (1+b)**2*(1-s)/coef[0]
        assert val < limit
        print(name,"LP:",s,val)


if __name__=="__main__":
    cubic_check()
    cone_check()
    graph_check()
