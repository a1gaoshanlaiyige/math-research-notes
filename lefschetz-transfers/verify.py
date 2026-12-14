"""Exact checks for the Lefschetz transfer notes. Python 3.10+, standard library.

Run python3 verify.py from this directory. These checks cover identities and
examples, not the geometric existence or genericity arguments.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from functools import lru_cache


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


@dataclass(frozen=True)
class Jet:
    """Value and derivatives in the three independent coordinates a,b,t."""
    v: Q
    g: tuple = (Q(0), Q(0), Q(0))

    def __post_init__(self):
        object.__setattr__(self, "v", Q(self.v))
        object.__setattr__(self, "g", tuple(map(Q, self.g)))

    def __add__(self, y):
        y = jet(y)
        return Jet(self.v + y.v, tuple(i+j for i,j in zip(self.g, y.g)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, tuple(-x for x in self.g))

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        y = jet(y)
        return Jet(self.v*y.v, tuple(i*y.v + j*self.v for i,j in zip(self.g,y.g)))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = jet(y)
        return self * Jet(1/y.v, tuple(-i/(y.v*y.v) for i in y.g))

    def __rtruediv__(self, y):
        return jet(y) / self


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def quadratic_test(t0, shifted):
    """Work in the basis 1,z with z^2=f. No square root is taken."""
    a = Jet(3, (1,0,0))
    b = Jet(3, (0,1,0))
    t = Jet(t0, (0,0,1))
    alpha = Jet(5, (Q(27,10),0,0))
    beta = Jet(5, (0,Q(27,10),0))
    f = t*t*t-2
    zero, one = Jet(0), Jet(1)

    def mul(x,y):
        return (x[0]*y[0]+f*x[1]*y[1], x[0]*y[1]+x[1]*y[0])

    def sub(x,y):
        return x[0]-y[0], x[1]-y[1]

    def inv(x):
        norm = x[0]*x[0]-f*x[1]*x[1]
        return x[0]/norm, -x[1]/norm

    def moments(x):
        return [2*x[0], 2*f*x[1]]

    x, y = (t,zero), (zero,one)
    if shifted:
        slope = (-alpha/(t-a), 1/(t-a))
        x = sub(mul(slope,slope), (a+t,zero))
        y = sub(mul(slope,sub((a,zero),x)), (alpha,zero))
    check(mul(y,y) == sub(mul(mul(x,x),x),(Jet(2),zero)), "curve relation")
    h = inv(mul(y,(beta,zero)))
    bx, bb = moments(x), moments((b,zero))
    h0,h1 = moments(h)
    # H = diag(2,2f). Compute H^{-1} H_h H^{-1} at the test point.
    gram = ((h0.v/4,h1.v/(4*f.v)), (h1.v/(4*f.v), h0.v/(4*f.v)))
    # In row 1, the moving-root correction is u_1 ds_2/2 = u_1 df.
    def theta(B, corrected):
        u1 = B[1].v/(2*f.v) if corrected else 0
        return (B[0].g, tuple(i-u1*j for i,j in zip(B[1].g, f.g)))

    def wedge(corrected):
        X, Y = theta(bx,corrected), theta(bb,corrected)
        return tuple(sum(gram[i][j]*(X[i][r]*Y[j][s]-X[i][s]*Y[j][r])
                         for i in range(2) for j in range(2))
                     for r,s in combinations(range(3),2))

    answer = wedge(True)
    expected = Q(2 if shifted else 0,25), Q(0), Q(0)
    check(answer == expected, f"differential trace at {t0}, {shifted}")
    return wedge(False) != expected


@lru_cache(maxsize=1)
def pairs_table(k):
    pairs = {}
    for i in range(isqrt(k)+1):
        for j in range(isqrt(k-i*i)+1):
            pairs[i*i+j*j] = i,j
    return pairs


def four_squares(k):
    pairs = pairs_table(max(1<<21, k))
    for x in range(k+1):
        if x not in pairs:
            continue
        pair = pairs[x]
        if k-x in pairs:
            return pair + pairs[k-x]
    raise ArithmeticError("four squares")


def exponents(target, nu, rank, twist):
    """Realize a degree up to its prescribed residue using formula (D)."""
    q, residue = divmod(target, nu)
    base = rank*(rank-1)//2 * twist**2
    c = rank*twist
    def polynomial(v):
        return base+8*c*v+28*v*v
    check(q > base, "test input too small")
    v = 1
    while polynomial(v) < q:
        v *= 2
    lo = 0
    while lo+1 < v:
        mid = (v+lo)//2
        if polynomial(mid) >= q:
            v = mid
        else:
            lo = mid
    tail = [v+sign*i for i in four_squares(polynomial(v)-q) for sign in (-1,1)]
    powers = [twist]*rank + tail
    realized = residue + nu*sum(i*j for i,j in combinations(powers,2))
    check(realized == target, "Whitney degree")
    check(min(tail) > 0, "positive twists in this example")
    return tail


def intersection(*factors):
    """Integrate products of aP+bE on the blow-up of the K3 square."""
    co = [1]
    for a,b in factors:
        co = [a*x+b*y for x,y in zip(co+[0],[0]+co)]
    return sum(x*y for x,y in zip(co,[96,0,-16,0,24]))


def numerical_checks():
    check(-(4-8)*(4-16)*(4-32)==1344, "Adams multiplier")
    for t in range(1,49):
        for nu in (1,4,12,252):
            exponents(10**9+71*t*t+13*t,nu,5,11)
            exponents(10**10+103*t**3-t,nu,5,11)
    L, E = (1,-1),(0,1)
    for n in range(2,101):
        H = (n,-1)
        check(intersection(E,E,H,L)==24-16*n<0, "branch section")
        check(intersection(H,H,H,L)==6*(4*n*n-2)*(4*n-2), "Fujiki")
        check(3*(4*n-3)>8*n-2, "exclude degree >= 3 in G9")
        d = 8*n-2
        m = d*d+d-2
        for c in (d+1,d*d):
            check(c*(m-c+3)>d*m, "CB endpoint")
        check(m-d+3>d and d*(d-3)<m+2, "unique curve and residual")
    check(intersection((2,-1),(2,-1),(2,-1),L)==504, "degree 252")
    for m in (208,264,1024,4096):
        check(min(c*(m-c+3) for c in range(15,197))>14*m, "quartic cutoff")
    for a in range(3,16):
        for b in range(8):
            for d in range(1,61):
                R = (b+1)*d
                k = 16*(R+a+2)**2  # smallest allowed u is 1
                m = k+a
                check(R*m < (R+1)*(k-R+2), "union CB")
                check(d*m < (d+1)*(k-R-d+2), "single CB")
                check(k-R >= 8*(d+1)**2, "point lemma")
                check(d*(a+R+d-3)<k-R+2, "residual exclusion")

def frobenius_check():
    """Trace §6. Represent Gaussian integers by pairs, never floating point."""
    def add(a,b):
        return a[0]+b[0], a[1]+b[1]

    def mul(a,b):
        return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    n1 = 1+sum((y*y-x**3+x)%5==0 for x in range(5) for y in range(5))
    check(n1==8,"count over F5")
    basis = [(1,0),(-1,2),(-1,-2),(5,0)]
    roots = [mul(mul(x,y),(s,0)) for x in basis for y in basis for s in (1,5)]
    lam = (-3,4)
    check(roots.count(lam)==1, "simple eigenvalue")
    roots.remove(lam)
    c = [(1,0)]
    derivative = (1,0)
    for r in roots:
        negative = (-r[0],-r[1])
        c = [add(mul(i,negative),j) for i,j in zip(c+[(0,0)],[(0,0)]+c)]
        derivative = mul(derivative,add(lam,negative))
    tr = [2, 6-n1]
    while len(tr)<len(c):
        tr.append(tr[1]*tr[-1]-5*tr[-2])
    numbers = [(1+5**j-u)**2 for j,u in enumerate(tr)]
    check(numbers[:6]==[0,64,1024,10816,409600,10291264], "first point counts")
    numerator = (0,0)
    for coeff,N in zip(c,numbers):
        numerator = add(numerator,mul(coeff,(3*N,0)))
    check(numerator == mul(derivative,(3,0)), "Frobenius projector")
    check(tuple(x%7 for x in derivative)==(6,2),"denominator modulo 7")
    check(tuple(x%7 for x in numerator)==(4,6),"numerator modulo 7")
    print("OK  32 Frobenius terms, quotient 3 exactly and modulo 7")


def main():
    frobenius_check()
    numerical_checks()
    print("OK  6240 threshold tests, 384 Whitney degrees, 99 quartic K3 polarizations")
    points = [-5,-4,-3,-2,-1,0,1,2,4,5,6,7]
    errors = [quadratic_test(t,shift) for t in points for shift in (False,True)]
    print(f"OK  {len(errors)} exact quadratic traces, eigenvalues 0 and 2")
    check(any(errors), "negative control must fail on some input")
    print(f"OK  omitted root correction detected in {sum(errors)} of {len(errors)} cases")


if __name__ == "__main__":
    main()
