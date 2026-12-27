"""Exact, dependency-free checks for the follow-up research notes. Python 3.10+."""
from itertools import product
from math import comb, gcd
from collections import defaultdict


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def macaulay(h, j):
    value = 0
    while h:
        n = j
        while comb(n+1,j) <= h:
            n += 1
        value += comb(n+1,j+1)
        h -= comb(n,j)
        j -= 1
    return value


def lower(next_value, j):
    return next(i for i in range(next_value+1) if macaulay(i, j) >= next_value)


def hilbert():
    # q14 sections 4-7. These checks assume the geometric reduction and the
    # strictly decreasing positive tail after the last admissible plateau.
    for t in range(1,15):
        a4 = a3 = t+4
        a2 = lower(a3,2)
        a1 = lower(a2,1)
        h7 = 1+a1+a2+a3+a4+(t+3)+(t+2)+(t+1)
        if t<=13:
            check(h7>t*(t+1)//2, "tail obstruction")
        else:
            check(h7==99, "h7 endpoint")
    for m in range(14,4097):
        check(198+15*(m-14)>14*m, "uniform tail")
    for c in range(1,18):
        a2 = lower(c,2)
        a1 = lower(a2,1)
        check(2*(1+a1+a2+2*c)>5*c, "initial degree")
        for n in range(5,129):
            check(2*(1+(n-2)*c)>(n+1)*c, "majority")
    survivors = []
    for m in (13,12):
        j = 7 if m==13 else 6
        for t in range(8,19):
            a = [1,0,0]+[min(18,t+j-max(4,i)) for i in range(3,j+1)]
            a[2] = lower(a[3],2)
            a[1] = lower(a[2],1)
            h6 = sum(a[:7])
            if 2*h6+(t if m==13 else 0)>14*m:
                continue
            if t<=17 and 7*t-28<h6:
                continue
            survivors.append((m,t,h6,a[1],a[2],comb(4+3,3)-sum(a[:4])))
    check(survivors==[(12,16,84,4,10,2)], "only two cubics")
    print("OK Hilbert lower bound at m=14 is 198 > 196, endpoint cases",survivors)


def numerical_bounds():
    count = 0
    for k in range(36,4097):
        for a in range(3,k//2+1):
            m = k+a
            E = min((k+1)//2,(m-2*a+5)//2)
            P = (E+1)*(k-E+2)
            check(2*(k-E+3)>max(2*E,2*(k//3),m), "QG3")
            check(4*P<=(k+3)**2, "QG1")
            check(2*k*(5*k+12)>9*(k+3)**2, "nonplanar component")
            count += 1
    print("OK",count,"quadratic thresholds")
    count = 0
    for m in range(50,4097):
        E = (m+1)//2
        check(14*m < (E+1)*(m-E+2) == (m+3)**2//4, "P50 threshold")
        check(14*(m-11)>154, "P50 residual")
        for c in range(18,E+1):
            s = c if c<21 else 7
            check(c*(2*m-2*c+s+4)>28*m, "nonplanar bound")
            check(2*(m-c+3)>m, "P50 majority")
            count += 1
    check(14*49>52**2//4 and 14*50<53**2//4, "strict cutoff")
    print("OK",count,"quartic degrees for P50")


def newton_sums(coeff):
    # coeff[i] is the coefficient of Z^(r-i) in a monic polynomial of degree r.
    # All power sums are scaled by D^j using the coefficients of D^r P(Z/D).
    powers = [len(coeff)-1]
    for j in range(1,len(coeff)):
        powers.append(-j*coeff[j]-sum(coeff[i]*powers[j-i] for i in range(1,j)))
    return powers


def hankel():
    count = 0
    for n in range(1,49):
        r, D = 2*n+1,n+1
        # Specialize s=3 in the polynomial identities, not in a field embedding.
        minus = [1]+[0]*(r-1)+[-3*D**r]
        plus = minus.copy()
        plus[n+1] = -D**n
        a,b = newton_sums(plus),newton_sums(minus)
        for i in range(n+1):
            for j in range(n+1):
                t = i+j+1
                check(a[t]-b[t]==(D**t if i+j==n else 0),"anti-diagonal")
                count += 1
    print("OK",count,"entries of 48 signed Hankel matrices")


def plane(*coeff):
    d = gcd(*coeff)
    check(d>0,"zero equation")
    if next(x for x in coeff if x)<0:
        d = -d
    return ('linear',)+tuple(x//d for x in coeff)


def factors(v,c):
    # X=P^3 with homogeneous coordinates x,y,z,w. The first four maps to P^2
    # use (x,y,z), (y,x,z), (x,-y,z), (x,z,y). They can share poles, and their
    # numerators can agree as divisors even if their rational functions differ.
    z,y = plane(0,0,1),plane(0,1,0)
    rational = [(plane(1,v,-c),z),(plane(v,1,-c),z),
                (plane(1,-v,-c),z),(plane(1,-c,v),y)]
    rows = defaultdict(lambda:[0]*5)
    for i,(num,den) in enumerate(rational):
        rows[num][i] += 1
        rows[den][i] -= 1
    # The last orbit has two branches (+/-sqrt(x*z), y, z).
    # Its norm is ((v*y-c*z)^2-x*z)/z^2. This conic is irreducible
    # for v != 0. At v=0 the roots collide and a z factor cancels.
    if v==0:
        rows[plane(-1,0,c*c)][4] += 1
        rows[z][4] -= 1
    else:
        rows[('quad',v,c)][4] += 1
        rows[z][4] -= 2
    return [(2 if f[0]=='quad' else 1,tuple(row)) for f,row in rows.items()]


def norm():
    J,L = 9,27
    grid = [factors(v,c) for v in range(-4,5) for c in range(-13,14)]
    # Cache the scalar product for repeated valuation rows.
    indexed = {row:i for i,row in enumerate(sorted({r for G in grid for _,r in G}))}
    grid = [[(d,indexed[r]) for d,r in G] for G in grid]
    n,minimum = 0,J*L
    for R in (0,2,3,4,5):
        values = {0:range(-2,3),2:range(2),3:range(-1,2),4:range(-1,3),5:range(-2,3)}[R]
        def size(x):
            return abs(x) if R==0 else min(x%R,(-x)%R)
        for m in product(values, repeat=5):
            if not any(m):
                continue
            b = sum((1,1,1,1,2)[i] for i,x in enumerate(m) if x)
            h = sum((1,1,1,1,2)[i]*size(x) for i,x in enumerate(m))
            orders = [size(sum(x*y for x,y in zip(row,m))) for row in indexed]
            total = distance = 0
            for test in grid:
                weight = sum(d*orders[i] for d,i in test)
                total += weight
                distance += bool(weight)
            check((J-b)*(L-4*b)*h<=total<=2*J*L*h, "weighted norm")
            check(distance>=(J-b+1)*(L-4*b), "norm distance")
            minimum = min(minimum,distance)
            n += 1
    print("OK",n,"signed or modular cycles, minimum observed distance",minimum,"of",J*L)


if __name__=="__main__":
    hankel()
    hilbert()
    norm()
    numerical_bounds()
