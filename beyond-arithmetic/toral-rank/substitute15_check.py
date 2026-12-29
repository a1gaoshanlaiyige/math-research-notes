"""Rational checks for SUBSTITUTE15.md. Python standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

from cascade_check import labels, outer_products, saturated
from limit10_check import exp_lower
from sharp_check import BRANCHES, ETA, check, paired_moment, prefix

C2 = F(1222, 5)
B2 = F(441, 25)
C4 = F(10355, 66)
C = C4*F(64, 15)
Z = F('.0359')


def costs(d, a):
    p = tuple(5-i for i in range(1, 1+d))
    m = tuple(2*h+v for h, v in zip(a, p))

    def layer(i, l):
        check(0 <= l <= p[i])
        return comb(m[i], a[i]+l)

    def weight(i, l, e=0):
        return F(min(layer(i, l), layer(i, l+e)), layer(i, 0))

    charges = [0]*d
    covered = set()
    for j, S, alpha in labels():
        if j > d:
            continue
        width = a[j-1]+p[j-1]
        for i in range(1, j):
            h = len(alpha)-sum(s < i for s in S)-alpha.count(i)
            width *= weight(i-1, (S+alpha).count(i), h)
        charges[j-1] += width*(1 if saturated(j, S, alpha) else 2)
        covered.add((j, S, alpha))
    # Rebuild the tags from all ordered nonlinear factors of total degree <= 3.
    actual, ends = set(), set()
    for outer in outer_products():
        if any(outer[d:]):
            continue
        outer = outer[:d]
        b = sum(map(len, outer))
        for sides in product((0, 1), repeat=d):
            if () not in outer:
                check(d == 2)
                tags = []
                for side in (0, 1):
                    S = tuple(i for i in range(1, 3) if sides[i-1] == side)
                    alpha = tuple(sorted(sum((outer[s-1] for s in S), ())))
                    tags.append((S, alpha))
                if b == 2:
                    ends.update(tags)
                else:
                    check(b == 3 and any(len(v) == len(w) <= 1 for v, w in tags))
                continue
            j = 1+outer.index(())
            S = tuple(i for i in range(1, j) if sides[i-1] == sides[j-1])
            alpha = tuple(sorted(sum((outer[s-1] for s in S), ())))
            actual.add((j, S, alpha))
            if saturated(j, S, alpha):
                check(b == 3 and not any(outer[j:]))
            for i in range(1, j+1):
                # Put all unused exponent budget into x_i in the middle.
                degree = 1+(sum(outer, ())).count(i)+3-b
                h = len(alpha)-sum(s < i for s in S)-alpha.count(i) if i < j else 0
                check(0 <= h <= p[i-1]-degree)
    check(actual == covered)
    if d == 2:
        profiles = [tuple((s+t).count(i) for i in (1, 2)) for s, t in ends]
        check(sorted(profiles) == [(0, 0), (0, 2), (1, 1), (2, 0), (2, 2), (3, 1)])
        check(2*sum(weight(0, x)*weight(1, y) for x, y in profiles) == B2)
        check(charges == [36, F(1113, 20)] and F(8, 3)*sum(charges) == C2)
    else:
        check(charges == [26, F(464, 11), F(9632, 165), F(3337, 110)])
        check(sum(charges) == C4 and C == F(66272, 99))


def linear():
    # The first moment inequality has slack a. Test all nonnegative rays.
    for j in range(8):
        u, v, x, w, y, z, g, a = [F(i == j) for i in range(8)]
        t = v/2+2*w+3*y+4*g+3*z/2+a
        n, m, ell, s = t+x+y+g, u+w+z+g, t+v+w+y, 2*(u+x)
        h = 2*m+s
        U = max(0, (h-2*n)/4, s/2-n, m-2*n/3)
        D = max(0, ell-n-m+s/2)
        check(v >= D and 3*t >= ell)
        check(t+u+v/2 >= 3*(n-s/2)/4+m/4+3*U/2+5*D/8)
        check(t+u+v/2 >= (h-2*n)/4+7*ell/18+D/2)


def continuous():
    gamma = F('.002868')
    check(2*(1-F('22.4')*F('.01'))/413 > gamma)
    for z in (F('.01'), Z):
        check(1-B2*z > 0 and 2/(1/z+C2/(1-B2*z)) > gamma)
    check(2/(1/Z+C) > gamma and 1/(1-2*gamma) < F('1.01'))
    x = F('.00214')
    p = F(3, 4)-3*x/8
    check(gamma/(2-gamma) > 2*(gamma*p-x)/(4+2*x-2*gamma*p) > ETA)
    x = 11200
    check(2*(gamma*(x-2)/4-8)/(x+8-gamma*(x-2)/2) > ETA)


# n0, x endpoint, 10^7 rho, 10^4 (lambda_0,lambda_1), g, log, root, 10^4 r, 10^3 t
ROWS = (
    (5000, '.0018', 18185, 7440, 7301, 3, '12.9', '8.54', 4443, 1752),
    (10000, '.0019', 19185, 7455, 7353, 3, '13.6', '9.58', 4596, 1489),
    (100000, '.0020', 20185, 7479, 7444, 4, '15.9', '7.26', 4862, 943),
    (10**6, '.00205', 20685, 7488, 7475, 4, '18.2', '9.68', 4953, 686),
    (10**7, '.0021', 21185, 7490, 7486, 5, '20.5', '7.74', 4984, 576),
    (2500000, '11600', 6934, 2494, 2494, 7, '28', '7.37', 4963, 790),
)


def finite():
    check(8*1400+12 < 11600)
    check(2+F(2, 1400)+(1+ETA)*(F(1, 2)+F(1, 74)+F(1, 1400)) < F('2.52'))
    n = 2500000
    check(2*(n+1)*F('5.04')**2 < (11600-4)**2)
    check(15*n*n < exp_lower(F(34)))
    check(F(34, 2*n) < F('.003')**2)
    check(8+F(6, n)+F('.012')+(1+ETA)/n < F('8.02'))
    base, eps = F('.9975'), F('.000001')
    low, high = F('.013'), F('.035')
    for a, b in [(2, F('.0021')), (11600, F('8.02'))]:
        check((a-b)/(a+b)-eps > base)
    for n, x, rho, a, b, g, u, v, r, t in ROWS:
        x, rho, r, t = F(x), F(rho, 10**7), F(r, 10**4), F(t, 1000)
        if x > 1:
            N = 7126
            L = [F(a, 10**4)]*4
            ratio = F('8.02')/x
            check(a == b and 4*L[0] < 1-26/x and ratio+ETA*(1+ratio)/2 < rho)
        else:
            N = F('1.002')
            L = [F(a, 10**4), F(b, 10**4), F('.69'), F('.60')]
            check(1+x/2 <= N and (F('9.2')+x)/2 < 6 and x+ETA*(F('9.2')+x)/2 < rho)
            for c in range(4):
                mass = F('1.001')*(c+1)*2**c/2
                upper = (3-F(21, 5*n)-3*x/2-3*mass/n-4*L[c])*F(5, 6)
                check(upper > 0 and 6*n/mass < exp_lower(min(F(20), 2*n*(upper/mass)**2)))
        q = F('.42')*n
        check(N*n/low < min(exp_lower(F(u)), F(v)**(2*g)))
        delta = F(1, 2)-r-1/(2*q)
        check(delta > 0 and delta**2 > F(u)/(2*q))
        room = t-F(1, 2)-delta
        check(room > 0 and (room**2*4*q/F(v)**2)**g > paired_moment(g))
        w = t/(4*r*r)
        lower = [2*(base-F('22.4')*(low+eps))*(L[1]-F(2, n))/413]
        for z in (low, high):
            f = base-B2*(z+eps)
            check(f > 0)
            lower.append((L[1]-F(2, n))/(C2/(2*f)+w/z))
        lower += [(L[c]-F(10, n))/(C4*j/(2*base)+w/high) for c, j in BRANCHES]
        gap = min(lower)-rho
        check(gap > 0, ('endpoint', n, gap))
        print(n, 'minimum margin in billionths', gap*10**9//1)


def large():
    n, q = 10**10, F('.38')*10**10
    gamma, eps = F('.002856'), F(1, 10**8)
    low = F('.01')
    for a, b in [(2, F('.00213')), (11250, F('8.0003'))]:
        check((a-b)/(a+b) > F('.997'))
    check(F('.997')*low > F('.0099'))
    check(F(30*n**2*factorial(6)*60**6, n**6) < F('.997')*eps)
    for A, g, u, v in [(2*n, 7, 29, F('7.6')), (15*n*n, 13, 54, F('7.8'))]:
        check(A/F('.0099') < min(exp_lower(F(u)), v**(2*g)))
        j = 2*g-1
        delta = F('.0001')-1/(2*q)
        check(delta > 0 and delta**2 > F(u)/(2*q))
        check(F('.04')**2 > v*v*(j*j+j**4)/(4*q))
    w = F('.54')/(4*F('.4999')**2)
    check(2*(1-eps-F('22.4')*(low+eps))*(1-F(2, n))/413 > gamma)
    for z in (low, Z):
        f = 1-eps-B2*(z+eps)
        check(f > 0 and (1-F(2, n))/(C2/(2*f)+w/z) > gamma)
    check((1-F(10, n))/(C/(2*(1-eps))+w/Z) > gamma)
    x = F('.00213')
    check(gamma/2 > ETA and 1+x/2 < 2)
    capacity = F('.75')-3*x/8-F('.00026')
    check(2*capacity >= 1 and gamma*capacity > x+ETA/2*(4+2*x+F(4, 10**9)+F(2, n)))
    x, E = 11250, F('8.0003')
    check(gamma/4 > ETA/2 and gamma*(x-2-F('.002'))/4 > E+ETA/2*(x+E))


if __name__ == '__main__':
    prefix()
    costs(2, (14, 4))
    costs(4, (9, 2, 0, 0))
    linear()
    continuous()
    finite()
    large()
    print('SUBSTITUTE15 rational checks passed.')
