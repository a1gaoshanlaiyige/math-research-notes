"""Rational certificates for the intermediate projections in SHADOWS.md."""
from fractions import Fraction as F
from math import comb
from power_check import entropy, log_bounds


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def odds(t):
    return t/(1-t)


def G(t, L):
    r = odds(t)
    return (L*(r+1/r)-(r**2+1/r**2))/(1+r)


def derivative(t, L):
    r = odds(t)
    return (L*(1-1/r**2)-2*r+2/r**3-G(t, L))/(1-t)


def bound(L):
    t = F("0.4179")
    r = odds(t)
    Z = L-G(t, L)
    A = 1-r**3*Z+r**4*(L+5)/8
    pts = [(F(0), F(0))]
    for v in map(F, ["0.44", "0.465", "0.49", "0.505"]):
        ratio = r/odds(v)
        Zv = L-(odds(v)*G(v, L) if v < F(1, 2) else G(1-v, L))
        x = r*r*(1-ratio)
        pts.append((x, r*A-x*Z-r*r*ratio*Zv))
    pts.append((r**2/(1+r**2), (r*A-r**2*Z)/(1-r**4)))
    pts.append((F(1), F(0)))
    require(all(x < y for (x, _), (y, _) in zip(pts, pts[1:])), "ordered nodes")
    area = sum((y-x)*(h+k) for (x, h), (y, k) in zip(pts, pts[1:]))
    return derivative(t, L)+area/(t*(1-t))


def constants():
    t = F("0.4179")
    lo, hi = log_bounds(F(2))
    ht, HT = entropy(t)
    require(hi-ht < F("0.013543"), "rate")
    require(F("0.9804629") < ht/hi <= HT/lo < F("0.9804630"), "threshold")
    require(F("1.444")*lo > 1 and 1-F("1.444")*(hi-ht) > F("0.9803"), "choice")
    a, b = bound(3), bound(2)
    print("Terminal lower bound and slope:", float(a), float(a-b))
    require(a > F("0.0015") and a-b < F("-2.58"), "strict margin")


def finite(r):
    # Scalar identities used to eliminate the coefficient dimension.
    def beta(k):
        return F(comb(r, k-1), comb(r, k))
    for i in range(3, r):
        for j in range(2, i+1):
            x = beta(j)/beta(i+1)
            d = beta(j-1)/beta(i)
            y = x*(1-d)/(1-x*d)
            require(0 < x < 1 and 0 < d < 1 and 0 < y < 1, (r, i, j, "domains"))
            require(1-y == (1-x)/(1-x*d), "implicit node")
            require(1-x*(1-d) == 1-x+x*d, "explicit node")
    # Each chord of c*u*(1-u)/(1-c+c*u) has a positive slope drop.
    for i in range(2, r):
        c = F(r, i*(r-i+1))
        def psi(u):
            return c*u*(1-u)/(1-c+c*u)
        pts = list(map(F, [0, "0.03", "0.12", "0.27", "0.34", 1]))
        slopes = [(psi(b)-psi(a))/(b-a) for a, b in zip(pts, pts[1:])]
        require(all(x > y for x, y in zip(slopes, slopes[1:])), "concavity")
        for u in pts:
            identity = sum((x-y)*(min(u, b)-u*b)
                           for b, x, y in zip(pts[1:], slopes, slopes[1:]))
            require(identity == psi(u), "chord identity")


if __name__ == "__main__":
    constants()
    for r in range(4, 55):
        finite(r)
    print("51 projection coefficient and chord checks, exact entropy and margin")
