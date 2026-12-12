"""Exact finite checks for PROFILE.md, standard library only."""
from fractions import Fraction as F
from math import comb, factorial


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def C(r, i):
    return comb(r, i) if 0 <= i <= r else 0


def sign(a):
    return (a > 0) - (a < 0)


def identities(r):
    """Check (1) on a basis of all legal rank coordinates and even tests."""
    pages = dict(T=2, X=3, Y=4, G=5, H=6, U=2, W=3, Z=4, V=2)
    coordinates = [(u, 0) for u in "cnmls"]
    for name, i in pages.items():
        for q in range(i-1, r+1):
            if name not in "VZH" or 2*q <= r+i-1:
                coordinates.append((name, q))
    c = [C(r, q) for q in range(r+1)] + [0]*6
    for a, j in coordinates:
        unit, n, m, ell, s = (int(a == u) for u in "cnmls")
        ranks = {name: [0]*(r+7) for name in pages}
        if a in ranks:
            ranks[a][j] = 1
            if a in "VZH":
                ranks[a][r+pages[a]-1-j] = 1
        T, X, Y, G, H, U, W, Z, V = (ranks[k] for k in "TXYGHUWZV")
        out = [0]*(r//2+1)
        for q in range(r+1):
            f2 = n*c[q]-unit*c[q+1]-T[q]-X[q]-Y[q]-G[q]-H[q]
            f3 = m*c[q]-U[q]-W[q]-Z[q]-G[r+4-q]
            f4 = ell*c[q]-T[q+1]-V[q]-W[r+2-q]-Y[r+3-q]
            f5 = s*c[q]-U[q+1]-U[r+1-q]-X[q+2]-X[r+2-q]
            p2 = f2+unit*c[q+1]+G[q]+H[q]
            p3 = f3+G[r+4-q]+Z[q]
            for i, x in enumerate([s*c[q]-2*V[q]-f5,
                                   2*((ell-m)*c[q]+p3-f4), 2*(p2-n*c[q])]):
                if q >= i:
                    out[min(q-i, r-q+i)] += x
        require(not any(out), (r, a, j, out))
    return len(coordinates)*(r//2+1)


def prefix(r, h):
    # h is scaled by a common denominator.
    p = 1 << r
    require(h == h[::-1], "reflection")
    t = max(map(abs, h))
    left = second = third = 0
    sums = [0]*4
    for q in range(r+1):
        c = C(r, q)
        if 2*q <= r:
            left += (1 if 2*q == r else 2)*(c+C(r, q-1))*h[q]
            require(left <= 0, (r, q, "first"))
        theta = t*sign(2*q-r-3)
        second += (r*c-C(r, q+1))*((h[q-2] if q >= 2 else 0)-theta)
        third += c*((h[q-1] if q else 0)-theta)
        require(min(second, third) >= 0, (r, q, "remaining"))
        for k in range(4):
            sums[k] += C(r, q+k)*h[q]
    return [F(x, p*t) for x in sums]


def median(r, j):
    b = [C(r, q)+C(r, q-1) for q in range(j+1)]
    mass = sum(b)
    h = [0]*(r+1)
    for q, v in enumerate(b):
        h[q] = h[r-q] = F(max(-v, min(v, v-mass)), v)
        mass -= 2*v
    den = max(x.denominator for x in h)
    return [int(x*den) for x in h]


def interval(r, j):
    # The denominator here is twice the half-interval mass.
    c = [C(r, q) for q in range(r+1)]
    b = [c[q]+C(r, q-1) for q in range(r+1)]
    den = sum((2 if 2*q < r else 1)*b[q] for q in range(r//2+1))
    top = 2*sum(b[:j+1])
    require(0 < 2*top < den, "tail")
    h = [top-den if min(q, r-q) <= j else top for q in range(r+1)]
    lam = F(top, den-top)
    p = 1 << r
    sums = prefix(r, h)
    eta = 1-F(den, 2*p)
    require(sums[0] == eta*lam-(1+lam)*F(c[j], p), (r, j, "zero"))
    for i in range(1, 4):
        jump = sum(C(r, j+k)-C(r, j+1-k) for k in range(1, i+1))
        require((sums[0]-sums[i])*p == (1+lam)*jump-sum(c[:i]), (r, j, i))


def constants():
    # 1/sqrt(2 pi), enclosed via Machin's formula and alternating sums.
    def arctan(k, u):
        return sum(F((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(u))
    lo_pi = 16*arctan(5, 12)-4*arctan(239, 5)
    hi_pi = 16*arctan(5, 13)-4*arctan(239, 4)
    lo, hi = F("0.3989422804"), F("0.3989422805")
    require(2*hi_pi*lo*lo < 1 < 2*lo_pi*hi*hi, "normalization")

    def normal(x, upper, integral=False):
        bound = hi if upper else lo
        return bound*sum((-x*x/2)**j / factorial(j) * (x/(2*j+1) if integral else 1)
                         for j in range(17 if upper else 16))

    for a, u, v in [(F("1.04"), F("1.442469"), F("1.442470")),
                    (F(0), F("0.674489"), F("0.674490"))]:
        require(2*normal(u, True, True)-normal(a, False, True) < F(1, 2)
                < 2*normal(v, False, True)-normal(a, True, True), "quantile")
        l1_hi = 4*normal(u, True)-2*normal(a, False)
        l2_lo = 4*u*normal(v, False)-2*a*normal(a, True)
        if a:
            require(6*l2_lo-F("14.9")*l1_hi > F("0.502"), "first coefficient")
            require(l2_lo-F("3.3")*l1_hi > F("0.0025"), "second coefficient")
        else:
            require(12*l2_lo > F("10.28"), "limit")

    def poly(x):
        return 2*x**5-6*x**3+3*x**2-2*x-1
    require(poly(F("1.60455")) < 0 < poly(F("1.60456")), "root")
    t = 1/F("2.60456")
    def upper_log(x):
        return sum((-1)**(k+1)*(x-1)**k/k for k in range(1, 32))
    require(t*upper_log(2*t)+(1-t)*upper_log(2-2*t) < F("0.02719"), "rate")
    t = F("0.4065")
    require(t*upper_log(2*t)+(1-t)*upper_log(2-2*t) < F("0.017588"), "density rate")

    def slope(ell):
        # G=(1-t)f((1-t)/t), differentiated at fixed ell/n.
        x = (1-t)/t
        rho = 1/x
        f = ell*(x+rho)-x*x-rho*rho
        df = ell*(1-rho*rho)-2*x+2*rho**3
        dg = -f-(1-t)*df/t**2
        z = ell-(1-t)*f
        lower = (1-rho**3*z)/(1-rho**4)
        return dg+(lower-rho*z)/(1-t)**2

    require(slope(3) > F("0.009"), "density gap")
    require(slope(3)-slope(2) < F("-3.2"), "density monotonicity")

    for r in range(100, 151):
        q = int(t*r)
        e, j = r-q, q+3
        weights = [F(C(r, u-1), C(r, u)+C(r, u-1)) for u in (q, q+1)]
        require(weights == [F(q, r+1), F(q+1, r+1)], "reflected V weights")
        for i in (e, e+1):
            def M(a):
                return r*C(r, a)-C(r, a+1)
            x = F(M(i+1)*C(r, j-1), C(r, i)*M(j))
            c = F(r, i*(r+1-i))
            psi = c*x*(1-x)/(1-c+c*x)
            require(0 < x < 1 and psi/x+psi/(1-x) == c/(1-c+c*x), "density knot")


if __name__ == "__main__":
    constants()
    print("Profile identity coefficients:", sum(identities(r) for r in range(1, 41)))
    for r, j, target in [(25, 9, 32), (26, 10, 33), (30, 12, 37), (40, 16, 48),
                         (50, 21, 58), (100, 44, 98), (200, 92, 157), (400, 189, 241)]:
        s0, s1, s2, s3 = prefix(r, median(r, j))
        require(s1 < 0, "decreasing")
        threshold = (r*(s1-s2)+s3+F(1, 2**r)-F(1, 2))/(-s1)
        require(target < threshold <= target+1, (r, j, threshold))
        print("r, j, covered A through:", r, j, target)
    for r in range(25, 201):
        interval(r, r//4)
    print("176 complementary interval tests and exact normal/entropy bounds")
