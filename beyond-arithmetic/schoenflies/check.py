#!/usr/bin/env python3
"""Exact finite checks for the outward-flow certificates in NOTE.md."""
from fractions import Fraction as Q
from itertools import product


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def value(p, t):
    y = Q(0)
    for x in reversed(p):
        y = t*y + x
    return y


def derivative(p):
    return [i*p[i] for i in range(1, len(p))]


def root_factor(p, root):
    # Low to high coefficients of P(t)(t-root).
    return [a-root*b for a, b in zip([Q(0)]+p, p+[Q(0)])]


def upper_certificate(p):
    # Coefficients of G=2tP'-2mP. Zero residual is an identity, not sampling.
    m = len(p)-1
    g = [(2*i-2*m)*x for i, x in enumerate(p)]
    require(g[-1] == 0 and (m == 1 or g[-2] != 0), "degree")
    for v, w, d in zip(p, g, [Q(0)]+derivative(p)):
        require(2*m*v+w-2*d == 0, "upper residual")
    return g[:-1]


def contacts(p, u, z):
    t = sum(x*x for x in z)
    require(u*u+t == 1, "point must be on the sphere")
    point = (u+value(p, t),)+z
    normal = (u,)+tuple((1-2*u*value(derivative(p), t))*x for x in z)
    return point, normal


def check_affine():
    # 15 rational contacts, positive weights. Check all 4+16 coefficients.
    p = list(map(Q, (0, 8, -8)))
    require(upper_certificate(p) == [0, -16], "quadratic field")
    data = [(Q(1), Q(1), (Q(0),)*3)]
    for z in product((Q(-1, 2), Q(1, 2)), repeat=3):
        data.append((Q(1, 4), Q(-1, 2), z))
    for i in range(3):
        for s in (-1, 1):
            z = tuple(Q(s if j == i else 0) for j in range(3))
            data.append((Q(3, 4), Q(0), z))
    totals = [Q(0)]*20
    for weight, u, z in data:
        y, n = contacts(p, u, z)
        require(weight > 0, "weight must be positive")
        row = [v*x for v in n for x in (Q(1),)+y]
        totals = [a+weight*b for a, b in zip(totals, row)]
    require(len(data) == 15 and not any(totals), "affine obstruction")
    print("P=8t(1-t): 15 positive contacts, all 20 affine moments zero; G=-16t.")


def check_radial():
    p = [Q(0), Q(5)]
    require(upper_certificate(p) == [0], "linear field")
    # Dot products N.(y-center). Weighted sum is negative for every center.
    data = [(Q(6, 5), Q(-1), (Q(0),)*3)]
    data.extend((Q(1), Q(3, 5), (Q(s*4, 5), Q(0), Q(0))) for s in (-1, 1))
    total = Q(0)
    normals = [Q(0)]*4
    for weight, u, z in data:
        y, n = contacts(p, u, z)
        total += weight*sum(a*b for a, b in zip(y, n))
        normals = [a+weight*b for a, b in zip(normals, n)]
    require(not any(normals) and total == Q(-16, 25), "radial obstruction")
    print(f"P=5t: weighted radial flux {total} for every center; G=0, a=2.")


def check_fixed_projection():
    # A shear in the other direction. The signs rule out even a translated z-center.
    p = [Q(0), Q(0), Q(551, 40), Q(0), Q(-20)]
    points = [(Q(0), Q(1)), (Q(3, 5), Q(-4, 5))]
    heights = []
    for s, u in points:
        require(s*s+u*u == 1, "rotated source")
        require(s-u*value(derivative(p), s) == 0, "vertical tangent")
        heights.append(u+value(p, s))
    require(heights == [Q(1), Q(1567, 1000)], "incompatible z-centers")
    print(f"Two horizontal normals require h1 < {heights[0]} and h1 > {heights[1]}.")


def check_moment_tube():
    delta = Q(1, 10**20)
    y = [Q(1, 2**k) for k in range(1, 5)]
    require(sum(t*t for t in y) < 1, "halfway norm")
    require(abs(y[1]-y[0]) == Q(1, 4) > Q(3, 16), "projection diameter")
    require(sum(k*k for k in range(1, 5)) < 6**2, "speed")
    require((Q(1, 96)-2*delta)/6 > Q(1, 600), "separation")
    require(24*delta < Q(1, 600**6), "Vandermonde gap")
    print("Moment tube: lower determinant bound exceeds the planar error bound.")


def check_affine_projection():
    eps = Q(1, 16*10**20)
    require(4-8*eps-Q(18, 16) > 0, "anisotropic escape")
    # Non-adjacent segments in the first eight have disjoint oriented supports.
    axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    path = [(0,)*4] + axes + [tuple(-x for x in v) for v in axes]
    def signed(v):
        return {(i, t) for i, t in enumerate(v) if t}
    edges = [signed(a) | signed(b) for a, b in zip(path, path[1:])]
    require(all(not u & v for j, u in enumerate(edges) for v in edges[j+2:]),
            "nonadjacent signed supports")
    require(max(map(len, edges)) == 2, "final segment has 3 positive coordinates")
    require(Q(2+1+1, 1000) < Q(1, 200), "tube tolerance")
    require(8*Q(1, 200) < Q(1, 8) < Q(1, 4)-8*Q(1, 200), "Lyapunov gap")
    print("Anisotropic escape and affine projection obstruction margins verified.")


def hierarchy(m):
    eps = Q(1, 8*m*m)
    roots = [Q(i, 2*m) for i in range(1, m+1)]
    p = [2/eps**m]
    for r in roots:
        p = root_factor(p, r)
    g = upper_certificate(p)
    require(len(g) == m, "degree of upper certificate")
    dp = derivative(p)
    prev = None
    for r in roots:
        t = r-eps
        w = value(p, t)
        d = value(dp, t)
        require(0 < t < Q(1, 2), "probe range")
        require(abs(w) >= 2 and d/w < -6*m*m, "probe lower bound")
        require(prev is None or prev*w < 0, "alternating sign")
        prev = w
    return 2*(len(g)-1)


if __name__ == "__main__":
    check_radial()
    check_affine()
    check_fixed_projection()
    check_moment_tube()
    check_affine_projection()
    degrees = [hierarchy(m) for m in range(2, 21)]
    require(degrees == list(range(2, 39, 2)), "degree sequence")
    print(f"m=2..20: {sum(range(2, 21))} rational probes; optimal degrees {degrees}.")
    print("PASS. Finite polynomial and moment checks only.")
