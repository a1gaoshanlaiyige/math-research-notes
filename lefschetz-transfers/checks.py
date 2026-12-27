"""Exact, dependency-free checks for the follow-up research notes. Python 3.10+."""
from itertools import product, combinations, permutations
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


def low_degree():
    """T3,T5,T6,T7, using only necessary conditions on the first six entries."""
    count = strengthened = 0
    for s in (11,12):
        cap = 140 if s==11 else 154
        for r in range(1,19):
            for a2 in range(1,min(69,comb(r+1,2))+1):
                h2 = 1+r+a2
                for a3 in range(1,min(macaulay(a2,2),cap//2-h2-2)+1):
                    for a4 in range(1,a3+1):
                        for a5 in range(1,min(a4,cap//2-h2-a3-a4)+1):
                            if a4==a5<=17:
                                continue
                            h5 = h2+a3+a4+a5
                            if r==4 and h2+a3>=33:
                                continue  # two or fewer cubics, T1
                            for t in range(1,a5+1):
                                if t==a5<=17 or (t<=17 and t<s-5):
                                    continue
                                # Maximal sum after h5 (s=11) or h6 (s=12).
                                tail = 6*t if t>=18 else 6*t-(15 if s==11 else 21)
                                shift = 1 if s==11 else t
                                if 2*h5+shift>cap or h5+int(s==11)>tail:
                                    continue
                                count += 1
                                check(2*h5>=102 and r<=12 and h5<=69 and a3<=25
                                      and a5<=17, "T11")
                                if s==11 and (2*h5+3>cap or h5+3>tail):
                                    continue
                                b2 = a2-r
                                if b2<0 or a3-a2>max(0,macaulay(b2,2)-1):
                                    continue
                                strengthened += 1
                                check(r<=6, "T18")
    check(count>0 and strengthened>0, "nonvacuous checks")
    print("OK T11 and T18:",count,"and",strengthened,"necessary prefixes")


def group_example():
    def signed(g,i):
        return g[i-1] if i>0 else -g[-i-1]
    def closure(gens):
        group = {(1,2,3,4)}
        while True:
            more = {tuple(signed(g,i) for i in h) for g in group for h in gens}
            if more<=group:
                return group
            group.update(more)
    I,J,C = (-2,1,-4,3),(-3,4,1,-2),(1,3,4,2)
    group = closure([I,J,C])
    sub = closure([(-1,-2,-3,-4),C])
    check(len(group)==24 and len(sub)==6 and sub<=group,"group orders")
    pairs = list(combinations(range(1,5),2))
    beta = (1,1,1,-1,1,-1)
    def transfer(coef):
        out = [0]*6
        for g in group:
            for (i,j),z in zip(pairs,coef):
                u,v = g[i-1],g[j-1]
                pair = tuple(sorted((abs(u),abs(v))))
                out[pairs.index(pair)] += z*(1 if u*v>0 else -1)*(1 if abs(u)<abs(v) else -1)
        return tuple(out)
    for i in range(6):
        check(transfer([int(j==i) for j in range(6)])==tuple(4*beta[i]*v for v in beta),
              "invariant projection")
    for a,b,n in [(-1,0,0),(1,0,8),(1,1,12)]:
        check(transfer([1,a,b,0,0,0])==tuple(n*v for v in beta),"A10")
    for g in group-sub:
        A = [(1,0,0,0),(0,1,1,1),
             tuple(int(abs(g[0])==j)*(1 if g[0]>0 else -1) for j in range(1,5)),
             tuple(int(j in g[1:])-int(-j in g[1:]) for j in range(1,5))]
        det = 0
        for p in permutations(range(4)):
            z = (-1)**sum(p[i]>p[j] for i,j in combinations(range(4),2))
            for i in range(4):
                z *= A[i][p[i]]
            det += z
        check(abs(det)==2,"A16")
    print("OK order 24, transfer factors 0, 8, 12 and all 18 determinants")


def pairs_cover():
    for n in [*range(4,18),100]:
        pairs = list(combinations(range(n),2))
        for i,j in product([0,1],repeat=2):
            def entry(a,b):
                return sum(((a in p)==(i==0)) and ((b in p)==(j==0)) for p in pairs)
            v,w = (2,n-2)[i],(2,n-2)[j]
            check((entry(0,0)-entry(0,1))*n*(n-1)
                  ==len(pairs)*(int(i==j)*v*n-v*w),"P1")
    check((len(pairs),12*(n-1),6*(n-2))==(4950,1188,588),"P7")
    print("OK incidence Gram matrices through the 100-sheet example")


if __name__=="__main__":
    low_degree()
    group_example()
    pairs_cover()
    hankel()
    hilbert()
    norm()
    numerical_bounds()
