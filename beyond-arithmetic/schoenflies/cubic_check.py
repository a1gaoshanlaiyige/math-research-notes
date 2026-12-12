#!/usr/bin/env python3
"""Finite exact calculations for CUBIC.md, using the local integer ring."""
from itertools import combinations_with_replacement
from math import prod
import sys

sys.dont_write_bytecode = True
from second_check import Poly, require, secant


def laplacian(p, variables):
    return sum((p.diff(v).diff(v) for v in variables), start=Poly())


def substitute(p, **replacements):
    return sum((prod((replacements.get(x, Poly(x)) for x in key),
                     start=Poly(coef)) for key, coef in p.items()), start=Poly())


def lift_odd(p):
    result = Poly()
    radius2 = sum(Poly(x)**2 for x in "ijk")
    for key, coeff in p.items():
        k = key.count("z")
        if k % 2:
            result += Poly({key.replace("z", ""): coeff}) * radius2**((k-1)//2)
    return result


def check_lift():
    count = 0
    for degree in range(11):
        for indices in combinations_with_replacement("abcz", degree):
            p = Poly("".join(indices))
            left = laplacian(lift_odd(p), "abcijk")
            right = lift_odd(laplacian(p, "abcz"))
            require(left == right, ("lift", indices))
            count += 1
    require(count == 1001, "monomials through degree 10")
    print(f"Harmonic lift: {count} monomials through degree 10.")


def check_covariance():
    # Fix v=e4. Rotating the coefficients gives all other unit directions.
    variables = "abcz"
    a, b, c, z = map(Poly, variables)
    t = Poly("t")
    r2 = a*a+b*b+c*c+z*z
    u = [a, b, c, Poly(0)]
    v = [Poly(0), Poly(0), Poly(0), Poly(1)]
    count = 0
    for degree in range(1, 4):
        for indices in combinations_with_replacement(range(4), degree):
            p = prod((Poly(variables[i]) for i in indices), start=Poly(1))
            delta = laplacian(p, variables)
            j = secant(indices, u, v)
            # 12 E[J(W)] = 12 J(tu) + (1-t²) ΔJ.
            lhs = (12*substitute(j, a=t*a, b=t*b, c=t*c)
                   + (1-t*t)*laplacian(j, "abc"))
            rhs = 12*t**(degree-1)*j
            if degree == 3:
                require(not laplacian(12*p-r2*delta, variables),
                        ("harmonic representative", indices))
                rhs += (1-t*t)*delta.diff("z")
            require(lhs == rhs, ("covariance", indices))
            count += 1
    require(count == 34, "cubic monomial count")
    for q in (a*a, b*b, a*b):
        # Work with 12h to avoid division by 6.
        trace2 = laplacian(q, "abc")
        h = z*(12*q-trace2*r2)
        require(not laplacian(h, variables), "prescribed quadratic lift")
        quotient = lift_odd(h)
        # On the sphere i²+j²+k²=1-a²-b²-c².
        restricted = substitute(quotient, j=Poly(), k=Poly())
        require(restricted == 12*q-trace2*(r2-z*z+Poly("i")**2),
                "prescribed Q_v")
    print(f"Cubic covariance: {count} monomials. Prescribed forms: 3.")


def check_two_columns():
    a, b, c, d, s, t = map(Poly, "abcdst")
    # Two arbitrary rows (a,b) and (c,d), after rotating the columns.
    row = lambda u, v: (s*u+t*v, -t*u+s*v)
    dot = sum(x*y for x, y in zip(row(a, b), row(c, d)))
    require(dot == (s*s+t*t)*(a*c+b*d), "Gram matrix after rotation")
    x, y = row(a, b)
    require(substitute(x*x-y*y, s=Poly(0), t=Poly(1)) == b*b-a*a,
            "quarter-turn swaps column squares")
    print("Two-column reduction: rotation and quarter-turn identities.")


def check_family():
    s, a, x, y, c, t = map(Poly, "saxyct")
    r2 = s*s+a*a+x*x+y*y
    for component in (x, y):
        cubic = (6*s*s-r2)*component
        require(not laplacian(cubic, "saxy"), "family harmonic projection")
        full = (1-6*c)*component + t*t*cubic
        target = (6*t*t*s*s+1-t*t-6*c)*component
        require(full-target == t*t*(1-r2)*component, "spherical identity")
    real = t*s
    imag = t*t*s*s-c
    canonical = 6*imag + 1-t*t
    require(imag-real**2 == -c, "corrected path")
    require(canonical-6*real**2 == 1-t*t-6*c, "canonical path")
    require(substitute(real, s=-s) == -real, "opposite real parts")
    require(substitute(imag, s=-s) == imag, "equal imaginary parts")
    # Twice the barycentric coefficients of the triangle of secants.
    samples = [(Poly(-1), c), (Poly(0), 2-2*c), (Poly(1), c)]
    require(sum(weight for _, weight in samples) == Poly(2), "weight sum")
    for p in (real, imag):
        require(not sum(weight * substitute(p, s=value, t=Poly(1))
                        for value, weight in samples), "triangle barycenter")
    require(-substitute(imag, c=Poly(1), t=Poly(1)) == 1-s*s,
            "supporting functional at c=1")
    print("Family: harmonic coefficients, paired chords, triangle and both paths.")


if __name__ == "__main__":
    check_lift()
    check_covariance()
    check_two_columns()
    check_family()
    print("PASS. Exact finite polynomial identities only.")
