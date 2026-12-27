"""Exact interval certificates for PREFIXES.md.  Python standard library."""
from math import comb, prod
from fractions import Fraction as Q
from blue_bounds import blue

if not __debug__:
    raise SystemExit('Run without -O')

def red_coeffs(k,d):
    s, n = 2**d, k-1
    l = min(n,d)
    base = Q(2)**(comb(k,2)-(d+1)*n)*prod(2**i+1 for i in range(d-l+1,d+1))
    G = {i:base/prod(2**u+1 for u in range(d-l+1,d-i+1))/(1+Q(2)**(i-d-1)) for i in range(1,l+1)}
    a = min(l,d-1)
    J = G[a]*prod(1-Q(2**i,s) for i in range(1,a+1))/2
    def step(V):
        return {i:V[i]*Q(2**i,s)+V.get(i+1,0)*max(0,1-Q(2**(i+1),s)) for i in V}
    Z = {4:Q(0),6:Q(0),8:Q(0)}
    for _ in range(n-l):
        G=step(G)
    for j in range(l,3,-1):
        v = {h:comb(j,h)*(1-Q(2**h-2,s))*prod(1-Q(2**i,s) for i in range(h,j))/s for h in range(3,j,2)}
        gamma = Q(1)
        if j == d:
            m = n-d
            coef = [Q(1)]+[Q(0)]*m
            for i in range(1,d+1):
                for u in range(1,m+1):
                    coef[u] += Q(2**i,s)*coef[u-1]
            slope = prod(1-Q(2**i,s) for i in range(1,d))*sum(coef)
            gamma = min(Q(1),slope/(1+m*sum(v.values())))
        for h,c in v.items():
            Z[min(h+1,8)] += (1+gamma)*c*G[j]/2
        G=step(G)
    J -= sum(Z.values())/comb(k,2)
    assert J>0 and min(Z.values())>=0
    return Z,J

def red_poly(p,x,s):
    return 1-(1-x)**p-x**(p-2)*(2*x-x*x)-p*(p-1)*x/s

def red_lower(Z,x,s):
    return sum(v*max(0,1-2*(1-x)**2-Q(3,s),
                     *(red_poly(i,x,s) for i in range(4,p+1,2))) for p,v in Z.items())

def psi(x,k):
    return (1+x)**k-1-k*x

def info(k,d):
    s=2**d
    Z,J=red_coeffs(k,d)
    P,w,B,D=blue(k,d,True)
    def cost(x):
        return P*(w[2]*min(4*x,2)/(s+1)+sum(w[j+2]*min(B[j],D[j]*x/2) for j in B))
    def lower(x,y):
        return sum(v*max(0,1-2*(1-x)**2-Q(3,s),
                         *(min(red_poly(i,x,s),red_poly(i,y,s)) for i in range(4,p+1,2))) for p,v in Z.items())
    def ell(x,y):
        if y<=Q(1,4):
            # For each power a single concave polynomial works at both ends.
            return sum(v*max(min(red_poly(i,t,s)/cost(t) for t in (x,y) if t)
                             for i in range(4,p+1,2)) for p,v in Z.items())
        return lower(x,y)/cost(y)
    def other(x,y):
        return (lower(x,y)+J*psi(max(0,1-y-Q(2,s)),k)/s)/cost(1)
    grid={Q(0),Q(1,4),Q(1,2),Q(1)}
    grid.update(2*B[i]/D[i] for i in B if D[i] and 0<2*B[i]<D[i])
    def search(f,x,y,z=0):
        a=f(x,y)
        if a>1 or z>=14:return a
        m=(x+y)/2
        return min(search(f,x,m,z+1),search(f,m,y,z+1))
    g=sorted(grid)
    return [min(search(f,x,y) for x,y in zip(g,g[1:])) for f in (ell,other)]

def cases():
    for k in range(10,19):
        for d in range(max(8,k-6 if k>=17 else k-5),k+10):
            if (k,d) in [(10,8),(10,9),(11,8),(11,9),(11,10),(12,9),(12,10),(13,10),(13,11),(12,8),(13,8),(13,9)]:continue
            yield k,d

if __name__=="__main__":
    rows=list(cases())
    assert len(rows)==119
    for k,d in rows:
        e,o=info(k,d)
        print(k,d,float(e),float(o),flush=True)
        assert e>Q(1013,1000) and o>Q(2001,2000)
