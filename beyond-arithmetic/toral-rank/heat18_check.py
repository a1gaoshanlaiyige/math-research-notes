"""Exact checks for the one-step and endpoint arguments of HEAT18.md."""
from fractions import Fraction as F
from math import comb
from curvature_check import matrices, plane
from project18_check import check, eye


def rank(cols):
    pivots = {}
    for col in cols:
        v = {i: F(x) for i, x in col.items() if x}
        while v:
            i = min(v)
            a = v[i]
            if i not in pivots:
                pivots[i] = {k: x/a for k, x in v.items()}
                break
            for k, x in pivots[i].items():
                v[k] = v.get(k, 0)-a*x
                if not v[k]:
                    del v[k]
    return len(pivots)


def homology(rows):
    deg = [0, 2, 3, 4]
    # d^2=0: two consecutive arrows use the same contraction.
    arrows = [[(1, [0], 1), (1, [1], 2), (2, [1, 2], 1)],
              [(3, [0], 1), (3, [1], 2)], [], []]
    cols, degrees = matrices(rows, deg, arrows)
    h = [degrees.count(i) for i in range(len(rows[0])+5)]
    for i in range(len(h)-1):
        n = rank(col for col, j in zip(cols, degrees) if j == i)
        h[i] -= n
        h[i+1] -= n
    check(min(h) >= 0)
    return h


def derivatives(counts, m, z):
    p = z/(1+z)
    f = fp = fpp = F(0)
    for i, mass in enumerate(counts):
        factor = mass*z**i/(1+z)**(m+1)
        b = i-(m+1)*p
        f += factor
        fp += factor*b
        fpp += factor*(b**2-(m+1)*p*(1-p))
    return f, fp, fpp


def directed_steps():
    for m in range(3, 7):
        full = homology(eye(m))
        hypers = [homology(plane(m, i, j))
                  for i in range(m) for j in range(i+1, m+1)]
        for z in (F(1, 3), F(2, 3), F(1), F(7, 5), F(3)):
            p = z/(1+z)
            f, fp, fpp = derivatives(full, m, z)
            _, gp, gpp = derivatives([1, 0, 1, 1, 1], 0, z)
            costs = [derivatives(h, m-1, z)[0]-f for h in hypers]
            check(min(costs) >= 0)
            check(2*p*(1-p)*sum(costs) <= fpp-3*fp+3*gp-gpp)
            # Test concavity and the two secant slopes at x=z**3 (a=3).
            def value(w):
                return derivatives([1, 0, 1, 1, 1], 0, w)[0]-derivatives(full, m, w)[0]
            x = z**3
            slope = (gp-fp)/(3*x)
            check((value(2*z)-value(z))/(7*x) <= slope)
            check(slope <= (value(z)-value(z/2))/(x-x/8))


def walk_and_tangent():
    for r in (3, 6, 17, 30, 111):
        for m in (r, (r+1)//2):
            for c in (F(1, 3), F(1, 2), F(3, 4), F(9, 10)):
                q = int(c*m)
                # First four raw moments of a signed step with drift added.
                moments = [F(1), F(0), F(0), F(0), F(0)]
                for j in range(q):
                    h = F(4, (m-j)*(m-j+1))
                    step = [sum(comb(t, b)*(-9*h)**(t-b)*(2*h)**(b//2)
                                for b in range(0, t+1, 2)) for t in range(5)]
                    moments = [sum(comb(t, b)*step[b]*moments[t-b] for b in range(t+1))
                               for t in range(5)]
                v = F(8*q, (m-q+1)*(m+1))
                check(moments[1] == -9*v/2 and moments[2] == v+moments[1]**2)
                alpha = 2*c/((1-c)*F(m, r)+2*c)
                check(v*r/(4+v*r) <= alpha < 1)
                for b in (F(-9), F(-1, 4), F(0), F(2), F(37, 5)):
                    u = v*b/(1+r*v/4)
                    slope = b-r*u/4
                    check(r*u*u/8 + v*slope**2/2 == v*b*b/(2*(1+r*v/4)))
                    check(v*b*b/(2*(1+r*v/4)) <= 2*alpha*b*b/r)


if __name__ == "__main__":
    directed_steps()
    walk_and_tangent()
    print("Directed steps, secant bounds, displacement moments and tangent passed.")
