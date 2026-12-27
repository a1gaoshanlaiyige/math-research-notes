"""Tests for picoco-schemes.md, gysin-surfaces.md and gysin-effective.md."""
from fractions import Fraction as F
from math import isqrt
import sympy as sp


def staircases(n, width):
    if not n:
        yield ()
    for k in range(1, min(n, width)+1):
        for rest in staircases(n-k, k):
            yield (k,)+rest


def monomial_checks():
    """Local plane monomial schemes, with standard monomials x^i y^j for i < rows[j]."""
    total = critical = near = 0
    for d in range(1, 33):
        for rows in staircases(d, d):
            total += 1
            ext = rows+(0,)
            # Socle = the outside corners, valid over every field.
            socle = [j+w-1 for j, w in enumerate(rows) if ext[j+1] < w]
            alpha = min(j+w for j, w in enumerate(ext))
            for a in range(1, alpha+1):
                # Every l=a+b-3 < min(socle) satisfies strong CB(l).
                for b in range(max(a, 4-a), min(socle)+3-a):
                    e = d-a*b
                    assert e >= 0
                    if e == 0:
                        assert sorted((len(rows), rows[0])) == [a, b] and len(socle) == 1
                        critical += 1
                    if a >= 3 and e <= a-2 and b >= a+e+2:
                        assert len(socle) == 1 and alpha == a
                        near += 1
    print(f"Plane monomial schemes: {total}, equality checks: {critical}, near checks: {near}")


def surface(s):
    """Lower bound at degree s-1.  Second differences saturate at k=5."""
    return sum((s-k)*min(100, 1+22*k) for k in range(s))


def hilbert(k):
    return 42*k**3-25*k**2+21*k-3


def check(m):
    j = m//2
    v_max = 2
    while hilbert(v_max) <= m*m:
        v_max += 1
    assert 2*surface(j+1) > m*m
    cases = passes = 0
    for s in range(1, j+1):
        h = surface(s)
        if 2*h > m*m:
            break
        cases += 1
        n = s + min(s, v_max) + 3
        q = j-n+1
        assert q > 0
        # A > E would imply d >= 2h + 4qd/m.
        assert 2*h + 4*q*m > m*m, (m, s)
        # Otherwise A(A-1) and d are both >= D.
        a = m+2-j
        D = 2*h+2*q*a
        while D <= m*m:
            a = max(a, 1+(1+isqrt(4*D-3))//2)
            assert a*(a-1) >= D
            assert a == m+2-j or (a-1)*(a-2) < D
            cap = (2*D+m-1)//m
            new = 2*h + 2*sum(min(cap, a+i) for i in range(q))
            assert new > D, (m, s, D, new)
            D = new
            passes += 1
    return cases, passes


def symbolic():
    t, y = sp.symbols("t y", positive=True)
    F_y = y+sp.Rational(1, 4)-(y+sp.Rational(1, 2))**2/(t+1)
    alpha = (t+sp.sqrt(2*t*(t+1)))/(2*(t+2))
    assert sp.simplify(F_y.subs(y, alpha)-alpha**2) == 0
    assert sp.simplify(2*y-2*y*y/t-t*(y+sp.S.Half)/(t+1)
                       - (2/t)*(t/2-y)*(y-t/(2*(t+1)))) == 0
    assert sp.simplify(alpha.subs(t, 3)**2-(33+12*sp.sqrt(6))/100) == 0
    assert sp.expand((t+2)*(sp.sqrt(t)/2)**2-t*sp.sqrt(t)/2-t/4
                     -t*(sp.sqrt(t)-1)**2/4) == 0
    for d in (3, 100):
        print(f"alpha({d})^2 = {float(alpha.subs(t,d)**2):.12f}")
    # Coefficients of A^3, A^2 L, A L^2, L^3 on X.
    assert (48+2*40+24, 40+2*24+12, 48+3*40+3*24+12) == (152, 100, 252)
    assert (48-40, 40-24, 2*(152-100)) == (8, 16, 104)
    for s in range(1, 7):
        assert surface(s) >= 50*max(s-3, 0)**2
        if s >= 4:
            assert surface(s) == 50*s*s-225*s+330
    eta = F(17,40)
    assert 20**3 <= 30*300 and F(1,2)-F(1,20)-F(13,600) >= eta
    c = 4*eta-F(4,100)
    assert c > 1 and (c-1)*2*eta*100/101 > eta
    assert eta**2-eta**2/101-eta/300 > 0
    assert 2*eta+eta**2-(1+eta)**2/101-eta/300 > 1
    print("Intersection numbers and inequalities checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    monomial_checks()
    symbolic()
    cases, passes = map(sum, zip(*(check(m) for m in range(110, 300))))
    print(f"110 <= m < 300: {cases} pairs (m,s), {passes} strict updates. All passed.")
