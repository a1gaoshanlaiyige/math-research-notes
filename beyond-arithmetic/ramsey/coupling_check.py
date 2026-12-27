"""Exact coefficient checks for COUPLING.md. Python standard library only."""
from fractions import Fraction as Q
from math import comb, prod

def red(k, d):
    s = 2**d
    l = min(k-1, d)
    Cg = Q(2)**(comb(k,2)-(d+1)*(k-1)) * prod(2**i+1 for i in range(d-l+1,d+1))
    G = Cg / (1 + Q(2)**(l-d-1))
    if l < d:
        c = Q(1,2)
    else:
        c = Q(7,25) if d >= 15 else Q(1,4)
    Z = G * (2**(l-1) - l - (l==d)) * c / (2*s)
    J = G / (16 if l<d else 24)
    assert J*2**k >= s*Z
    return Z, J

def blue(k,d):
    s = 2**d
    r = [None]
    for j in range(1,k):
        i = (j-1)//2
        g = -[1,-1,-1,1][i%4]*Q(2**i,s)
        b = (i+1)%2
        if j%2:
            r.append(1+(-1)**b*g-2*(not b and j+1<k)*g*g)
        else:
            r.append(1-2*b*g)
    assert min(r[1:])>0
    P = prod(r[1:])
    A, B, D = {}, {}, {}
    for j in range(1,k-1):
        h = Q(2**(j//2),s)
        c = r[j]*r[j+1]
        G = r[j]**2-c
        U = h-h*h if j%2 else h+4*h*h*(j+2<k)
        M = U-G
        assert M>=0 and abs(G)<=h+4*h*h
        A[j] = 2*r[j]**2/c
        B[j] = M/c
        D[j] = j*B[j]+(8*h+8*h*h)/c
    w = {k:Q(1), k-1:A[k-2]}
    for j in range(k-2,1,-1):
        w[j] = A[j-1]*w[j+1]-(A[j]-1+B[j])*w[j+2]
    assert min(w.values())>=0
    F = P*(w[2]*4/s + sum(B[j]*w[j+2] for j in B))
    H = P*(w[2]*8/s + sum(D[j]*w[j+2] for j in D))
    return P,F,H

def psi(x,k):
    return (1+x)**k-1-k*x

def check(k,d):
    s=2**d
    Z,J=red(k,d)
    P,F,H=blue(k,d)
    a=Q(1,10)
    near=2*Z*(4-10*a+4*a*a-Q(20,s))
    far=min(near*a/2, Z*(4*Q(1,4)-10*Q(1,4)**2+4*Q(1,4)**3-Q(5,s)),
            Z*(1-Q(9,16)-Q(3,2**(d//2))-Q(3,s)), J*psi(1-a-Q(2,s),k)/s)
    return near/H,far/F

if __name__=='__main__':
    for k in range(19,25):
        rows=[(d,*check(k,d)) for d in range(k-5,k+10)]
        print(k,*(min(1000*row[i]//1 for row in rows) for i in (1,2)))
        assert all(min(row[1:])>1 for row in rows)
