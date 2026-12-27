"""Rational certificates and small direct moment checks for HERMITE.md."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random

if not __debug__:
    raise SystemExit("Run without -O")


def exp_bounds(x):
    # Taylor's theorem gives the signs of the two remainders.
    hi = sum((-x)**i/factorial(i) for i in range(39))
    return hi-x**39/factorial(39), hi


def hermite(a, b, ea, eb):
    u, v = (1-ea)/a, (1-eb)/b
    du, dv = ((1+a)*ea-1)/a**2, ((1+b)*eb-1)/b**2
    k = b-a
    # Expand u + du*(x-a) + A*(x-a)^2 + B*(x-a)^3.
    B = (du+dv-2*(v-u)/k)/k**2
    A = ((v-u)/k-du)/k-B*k
    c = u-du*a+A*a*a-B*a**3, du-2*A*a+3*B*a*a, A-3*B*a, B
    for x, y, dy in ((a, u, du), (b, v, dv)):
        assert sum(t*x**i for i, t in enumerate(c)) == y
        assert sum(i*c[i]*x**(i-1) for i in range(1,4)) == dy
    return c


def constants():
    a, b = Q(5,4), Q(9,2)
    raw = 9509588, -3893735, 750315, -54696
    # Each coefficient is affine in exp(-a), exp(-b).
    for left, right in product(exp_bounds(a), exp_bounds(b)):
        assert tuple(t*10**7//1 for t in hermite(a,b,left,right)) == raw
    c0,c1,c2,c3 = [Q(i,10**7) for i in raw]
    assert c1 < 0 and c2 > 0 and c3 < 0
    assert c2+4*c3 > 0 and c2+5*c3 > 0
    A, B, C = c0+c1+c2+c3, c1+3*c2+8*c3, 2*c2+21*c3
    r = Q(1,2)-Q(2,115)
    slope = B+2*C*r
    assert C > 0 and slope < 0 and 2-5*(c2+4*c3)+4*slope > 1
    cutoff = Q(68,10000)
    old = A+B*r+C*r*r + (2-5*(c2+4*c3)+4*slope)*cutoff
    assert old > Q(546,1000)
    hi = Q(51,100)
    assert r+4*cutoff < hi
    alpha = c2+4*c3
    assert 3*alpha+16*c3*(1+hi) >= 0
    B = 2*alpha+8*c3*(1+2*hi)
    G = 2-(2+3*hi)*alpha+48*c3
    slope = c1+c2*(3+4*r)+c3*(7+28*r+24*r*r)
    assert 4*c2+c3*(28+48*hi) > 0 and slope < 0
    assert B > 0 and G+4*slope-9*alpha*alpha/(2*B) > Q(19,100)
    value = c0+c1*(1+r)+c2*(1+3*r+2*r*r)+c3*(1+7*r+14*r*r+8*r**3)
    assert value == Q(16595326389543,30417500000000) > Q(5455848,10**7)
    return value


def lagrangian_cosets(d):
    s = 1 << d
    V = range(s*s)
    def polar(x,y):
        return (((x >> d) & y).bit_count()+((y >> d) & x).bit_count()) % 2
    planes = {frozenset({0})}
    for _ in range(d):
        nxt = set()
        for U in planes:
            for x in V:
                if x not in U and all(not polar(x,u) for u in U):
                    nxt.add(U.union(x ^ u for u in U))
        planes = nxt
    for U in planes:
        unused = set(V)
        while unused:
            a = min(unused)
            coset = {a ^ u for u in U}
            unused.difference_update(coset)
            yield coset


def samples():
    rng = Random(20261228)
    cases = 0
    for d in range(1,5):
        s = 1 << d
        V = range(s*s)
        def q(x):
            a, b = x % s, x >> d
            return (-1)**(((a & b).bit_count()+a+b) % 2)
        cosets = list(lagrangian_cosets(d))
        for i in range(10):
            mass = [int(x < 2*s) if i == 0 else 0 for x in V]
            if i:
                for _ in range(2):
                    for x in rng.sample(V, rng.randint(s,3*s//2)):
                        mass[x] += 1
            n = sum(mass)
            assert max(mass)*s <= n
            U = [sum(a*q(x^z) for x,a in enumerate(mass)) for z in V]
            R = Q(s*sum(a*a for a in mass), n**2)
            S = Q(s*s*sum(a**3 for a in mass), n**3)
            T = -Q(sum(u**3 for u in U), s*n**3)
            h = -Q(sum(a*u for a,u in zip(mass,U)), n**2)
            assert T >= R**2-(3*R+2)*(R-h)
            # Check the conditional triple identity by summing independently.
            support = [x for x in V if mass[x]]
            for x in support:
                tri = sum(mass[b]*mass[c]*q(x^b)*q(b^c)*q(c^x)
                          for b,c in product(support,repeat=2))
                assert s*tri == -sum(q(x^z)*u*u for z,u in enumerate(U))
            Xn = [s*sum(mass[x] for x in A) for A in cosets]
            m = [Q(sum(x**j for x in Xn),len(Xn)*n**j) for j in range(1,5)]
            assert m[0] == 1 and m[1] == (1+R)*s/(s+1)
            assert m[2] == ((1+T-6*R/s+4*S/s**2)*s**2/((s+1)*(s+2))
                            +3*s*(R-S/s)/(s+1)+S)
            assert abs(m[2]-(1+T+3*R+S)) <= Q(20,s)
            assert m[3] <= 1+8*R+12*R**2+4*T+5*S
            M = Q(s**3*sum(a**4 for a in mass), n**4)
            N = Q(sum(x**4 for x in U), s*n**4)
            assert m[3] <= 1+7*R+6*R**2+4*(T+S)+4*(M+N)
            z = [Q(a*s,n) for a in mass]
            delta = [Q(-u,n)-a for u,a in zip(U,z)]
            w = R-h
            assert sum(a*b for a,b in zip(z,delta)) == -s*w
            assert sum(b*b for b in delta) == 2*s*w
            assert M <= R**3+(1+2*R)*(S-R**2)
            assert T >= S+3*sum(a*a*b for a,b in zip(z,delta))/s-2*w
            assert N <= M+4*sum(a*a*a*b for a,b in zip(z,delta))/s+12*w
            J = [sum(mass[x]*mass[x^v]*q(x)*q(x^v) for x in support) for v in V]
            assert N == Q(s*sum(j*j for j in J),n**4)
            cases += 1
    return cases


if __name__ == "__main__":
    print("Lower bound away from equality:", constants())
    print("Direct moment checks:", samples())

