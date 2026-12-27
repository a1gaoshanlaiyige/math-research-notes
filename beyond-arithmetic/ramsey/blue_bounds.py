"""Compute the stronger BLUE.md bounds P* - P <= min(F, H e)."""
from fractions import Fraction as Q
from math import prod

def blue(k,d,expanded=False):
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
        assert h<=Q(1,4)
        U = h-h*h if j%2 else h
        if j%2:
            i=(j-1)//2
            g=-[1,-1,-1,1][i%4]*h
            good=4*(h-g)+8*h*h*(i%2)
        elif j%4==2:
            good=2*h+4*h*h*(j+2<k)
        else:
            good=8*h+8*h*h*(j+2<k)
        M = U-G
        assert M>=0 and abs(G)<=h+4*h*h
        A[j] = 2*r[j]**2/c
        B[j] = M/c
        D[j] = j*B[j]+(good if M else 0)/c
    w = {k:Q(1), k-1:A[k-2]}
    for j in range(k-2,1,-1):
        w[j] = A[j-1]*w[j+1]-(A[j]-1+B[j])*w[j+2]
    assert min(w.values())>=0
    F = P*(w[2]*2/(s+1) + sum(B[j]*w[j+2] for j in B))
    H = P*(w[2]*8/(s+1) + sum(D[j]*w[j+2] for j in D))
    if expanded: return P,w,B,D
    return P,F,H


if __name__ == "__main__":
    for k in range(10,19):
        for d in range(max(8,k-4),k+10):
            P,F,H = blue(k,d)
            print(k,d,float(P),float(F),float(H))
