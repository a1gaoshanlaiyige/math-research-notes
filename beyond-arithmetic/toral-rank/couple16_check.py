"""Exact finite and asymptotic arithmetic in COUPLE16.md."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

from cascade_check import labels, outer_products, saturated
from substitute15_check import ROWS, B2, C2, prefix, ETA, BRANCHES, exp_lower, paired_moment, check

C = F(47809, 330)
B = C-30


def counts():
    covered, seen, lost = set(labels()), set(), set()
    for outer in outer_products():
        j = outer.index(())+1
        b = sum(map(len, outer))
        for sides in product((0, 1), repeat=4):
            def table(k):
                S = tuple(i for i in range(1, k)
                          if outer[i-1] and sides[i-1] == sides[k-1])
                alpha = tuple(sorted(sum((outer[i-1] for i in S), ())))
                return k, S, alpha
            done = sum(map(len, outer[:j-1])) == 3
            k = 4 if done else j
            if done:
                check(b == 3 and not any(outer[j-1:]))
            _, S, alpha = table(k)
            l = 4+len(S)-len(alpha) if done else k
            key = l, S, alpha
            check(key in covered and saturated(*key) == done)
            seen.add(key)
            if done and (not S or len(alpha) == 3):
                check(any(all(sides[i] == side for i in range(j-1))
                          for side in range(2)))
                lost.add(key)
            for i in range(1, k+1):
                h = 0 if i >= l else len(alpha)-sum(t<i for t in S)-alpha.count(i)
                degree = 1+sum(outer, ()).count(i)+3-b
                check(0 <= h <= 5-i-degree)
    check(covered == seen)
    a = (9, 2, 0, 0)
    costs = [0]*4
    drop = empty = 0
    for l, S, alpha in covered:
        done = saturated(l, S, alpha)
        k = 4 if done else l
        w = F(a[k-1]+5-k)
        for i in range(1, l):
            d = (S+alpha).count(i)
            h = len(alpha)-sum(t<i for t in S)-alpha.count(i)
            v = a[i-1]
            m = 2*v+5-i
            w *= F(min(comb(m, v+d+e) for e in (0, h)), comb(m, v))
        costs[k-1] += w*(1 if done else 2)
        if (l, S, alpha) in lost:
            drop += w
        if not S and not done:
            empty += w
    check(costs == [26, F(409, 11), F(6986, 165), F(4329, 110)])
    check(sum(costs) == C and (drop, empty) == (10, 20))
    check(costs[-1]-drop-empty > 0 and sum(costs)-drop-empty == B)


def asymptotic():
    g = F('.00318')
    check(2*(1-F('22.4')/100)/413 > g)
    for z in (F('.01'), F('.1')):
        check(2/(1/z+F(64, 15)*B/(1-2*z)) > g)
    check(2/(10+F(64, 15)*C) > g)
    check(1/(1-2*g) < F('1.01'))
    x = F('.002374')
    p = F('.75')-3*x/8
    check(g/(2-g) > 2*(g*p-x)/(4+2*x-2*g*p) > ETA)
    x = 10100
    check(2*(g*(x-2)/4-8)/(x+8-g*(x-2)/2) > ETA)


def finite():
    eps = F('.000001')
    base = F('.997')
    low, mid, high = F('.013'), F('.029'), F('.10')
    for a, b in [(2, F('.0024')), (10300, F('8.02'))]:
        check((a-b)/(a+b)-eps > base)
    n = 2000000
    check(8*1200+12 < 10300)
    check(2+F(2, 1200)+(1+ETA)*(F(1, 2)+F(1, 68)+F(1, 1200)) < F('2.52'))
    check(2*(n+1)*F('5.04')**2 < (10300-4)**2)
    check(15*n*n < exp_lower(F(34)))
    check(F(34, 2*n) < F('.003')**2)
    check(8+F(6, n)+F('.012')+(1+ETA)/n < F('8.02'))
    bounds = ('.00214', '.00223', '.00230', '.00233', '.00235', '10300')
    for ix, (n, _, _, _, _, g, u, v, r, t) in enumerate(ROWS):
        x = F(bounds[ix])
        if ix == 5:
            n, r, t = 2000000, 4958, 830
            L = [F('.2493')]*4
            N = 7126
            ratio = F('8.02')/x
            check(4*L[0] < 1-26/x)
            upper = ratio+ETA*(1+ratio)/2
        else:
            L = [F('.7438'), F('.7299'), F('.69'), F('.60')]
            L[:2] = [F(i, 10000) for i in (
                (7438,7299), (7453,7352), (7478,7443), (7486,7474), (7489,7485)
            )[ix]]
            N = F('1.002')
            check(1+x/2 <= N and (F('9.2')+x)/2 < 6)
            upper = x+ETA*(F('9.2')+x)/2
            for c in range(4):
                mass = F('1.001')*(c+1)*2**c/2
                room = (3-F(21, 5*n)-3*x/2-3*mass/n-4*L[c])*F(5, 6)
                check(room > 0 and 6*n/mass < exp_lower(min(F(20), 2*n*(room/mass)**2)))
        q = F('.42')*n
        r, t = F(r, 10000), F(t, 1000)
        check(N*n/low < min(exp_lower(F(u)), F(v)**(2*g)))
        delta = F(1, 2)-r-1/(2*q)
        check(delta > 0 and delta**2 > F(u)/(2*q))
        room = t-F(1, 2)-delta
        check(room > 0 and (room**2*4*q/F(v)**2)**g > paired_moment(g))
        w = t/(4*r*r)
        values = [2*(base-F('22.4')*(low+eps))*(L[1]-F(2,n))/413]
        for z in (low, mid):
            weight = base-B2*(z+eps)
            check(weight > 0)
            values.append((L[1]-F(2,n))/(C2/(2*weight)+w/z))
        for z, cost, weight in ((mid,B,base-2*(mid+eps)), (high,B,base-2*(high+eps)), (high,C,base)):
            check(weight > 0)
            values.extend((L[c]-F(10,n))/(cost*j/(2*weight)+w/z) for c,j in BRANCHES)
        gap = min(values)-upper
        print(n, 'margin in billionths', gap*10**9//1)
        check(gap>0, values)


def large():
    n, q = 10**10, F('.38')*10**10
    gamma, eps = F('.00317'), F(1, 10**8)
    low, high = F('.01'), F('.1')
    for a, b in [(2, F('.00236')), (10150, F('8.0003'))]:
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
    for z in (low, high):
        f = 1-eps-2*(z+eps)
        check(f > 0 and (1-F(10, n))/(B*F(32,15)/f+w/z) > gamma)
    check((1-F(10, n))/(C*F(32,15)/(1-eps)+w/high) > gamma)
    x = F('.00236')
    check(gamma/2 > ETA and 1+x/2 < 2)
    cap = F('.75')-3*x/8-F('.00026')
    check(2*cap >= 1 and gamma*cap > x+ETA/2*(4+2*x+F(4, 10**9)+F(2, n)))
    x, E = 10150, F('8.0003')
    check(gamma/4 > ETA/2 and gamma*(x-2-F('.002'))/4 > E+ETA/2*(x+E))


if __name__ == '__main__':
    prefix()
    counts()
    asymptotic()
    finite()
    large()
    print('COUPLE16 rational checks passed.')
