"""Rational checks for SPAN.md."""
from math import comb, prod
from fractions import Fraction as Q
from blue_bounds import blue

if not __debug__:
    raise SystemExit("Please run without -O")


# Polynomials are lists of rational coefficients in order of increasing degree.
def add(f,g):
    return [a+b for a,b in zip(f,g)]

def mul(f,g):
    h=[Q(0)]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):
            h[i+j]+=a*b
    return h

def scale(f,c):
    return [x*c for x in f]

def val(f,t):
    y=0
    for x in f[::-1]:y=x+t*y
    return y

def deriv(f):
    return [i*a for i,a in enumerate(f) if i]

def bern(f,l,h):
    n=len(f)-1
    c=[sum(f[j]*comb(j,i)*l**(j-i) for j in range(i,n+1))*(h-l)**i for i in range(n+1)]
    return [sum(c[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1)]

def local(k,d,m):
    """Return the polynomial on the piece containing m and the prefactor C."""
    s=2**d
    C=Q(2)**(comb(k,2)-(d+1)*(k-1))*prod(2**i+1 for i in range(1,d+1))
    g=[C/prod(2**j+1 for j in range(1,d-i+1)) for i in range(d+1)]
    x=[Q(1),Q(-1,2)]
    y=[Q(0),Q(1,2)]
    def step(F,t):
        R=[]
        for i,a in enumerate(F):
            p=Q(2**(i+1),s)
            if i+1==len(F) or val(t,m)<p:
                b=mul(a,t)
            else:
                b=add(mul(t,F[i+1]),mul([p,Q(0)],add(a,scale(F[i+1],-1))))
            R.append(b)
        return R
    def one(t):
        F=[[w] for w in g]
        for _ in range(k-1):F=step(F,t)
        return mul(t,F[0])
    H=add(one(x),one(y))
    for r in range(1,k):
        # Matrices act on column vectors. Apply the x steps first in code
        # so samples in the y block are processed first in the chain.
        F=[[w] for w in g[1:]]
        for _ in range(r-1):F=step(F,x)
        for _ in range(k-r-1):F=step(F,y)
        H=add(H,scale(mul(mul(x,y),F[0]),comb(k,r)))
    return H,C

def segments(k,d):
    grid=sorted({Q(0),Q(2)}|{Q(2)**i for i in range(2-d,1)}|{2-Q(2)**i for i in range(2-d,1)})
    return [(l,h,local(k,d,(l+h)/2)[0]) for l,h in zip(grid,grid[1:])]

pairs=[(10,8),(10,9),(11,9),(11,10),(12,10),(13,10),(13,11)]
ranges=[54,58,64,67,74,80,80]
penalties=[20,16,24,20,29,68,33]

def check(k,d,radius,M):
    s=2**d
    parts=segments(k,d)
    base=parts[0][2][0]
    C=local(k,d,Q(1,3))[1]
    P,F,H=blue(k,d)[:3]
    assert 2-radius-Q(2,s)>=1
    # Upper bound for the conditional spanning probability in a hyperplane.
    rho=prod(1-Q(2)**(i-k+1) for i in range(d-1))
    lam=(Q(2,3)-Q(16,45)*(1-rho))*Q(2)**(1-k)
    A=1-lam*(s-1)
    assert A>lam*2**(k-3)
    B=comb(k,2)
    far=C*(A-lam*(B+(2**(k-1)-1-B)*((1-radius)**2+Q(4,s))))-base
    assert far>F
    for l,h,g in parts:
        assert min(bern(deriv(deriv(g)),l,h))>=-2*M
    for (l,b,g),(a,h,f) in zip(parts,parts[1:]):
        assert b==a and val(g,b)==val(f,b) and val(deriv(g),b)<=val(deriv(f),b)
    aux=[Q(1)]
    for i in range(k):
        aux=mul(aux,[2-Q(2,s)-(Q(2**(i+1),s) if i<d else 0),Q(-1)])
    aux=scale(aux,C/(2*s))
    aux[0]-=C/s
    def cert(g,l,h):
        if l==0:
            assert g[0]==0
            g=g[1:]
        v=min(bern(g,l,h))
        if v>0:return v
        assert h-l>Q(1,2**14), (k,d,float(l),float(h),float(v))
        t=(l+h)/2
        return min(cert(g,l,t),cert(g,t,h))
    scores=[]
    for l,h,g in parts:
        h=min(h,radius)
        if h<=l:continue
        f=g[:]
        f[0]-=base
        f[1]-=Q(2*M,s)
        f[2]+=Q(M,s)
        t=2*F/H
        if l<t:
            z=f[:];z[1]-=H/2
            scores.append(cert(z,l,min(h,t)))
        u=f[:];u[0]-=F
        if h>t:scores.append(cert(u,max(t,l),h))
        for i in (1,2):
            z=add(u,scale(aux,i))
            if l==0:
                scores.append(min(bern(z,l,h)))
                assert scores[-1]>0
            else:scores.append(cert(z,l,h))
    return min(scores),far/F

if __name__=="__main__":
    for (k,d),r,M in zip(pairs,ranges,penalties):
        near,far=check(k,d,Q(r,100),M)
        print(k,d,r,M,near*1000//1,far*1000//1,flush=True)
