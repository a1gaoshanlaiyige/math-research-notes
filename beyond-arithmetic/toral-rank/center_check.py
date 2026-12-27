"""Exact checks for CENTER.md. Uses the Python standard library only."""
from math import comb, isqrt
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O")


def choose(r):
    # Same central interval for all ranks. Work with integers over a common denominator.
    N = 1 << r
    C = [1]
    for i in range(r):
        C.append(C[-1]*(r-i)//(i+1))
    k = Q(C[r//2], N)
    M = 6 + 2/k
    left = Q(1,2)
    moment = Q(0)
    for j in range(r//2):
        taken = min(left, r*M*C[j]/N)
        moment += (2*j-r)*taken
        left -= taken
        if not left:
            break
    assert not left
    # floor((r+1-sqrt(r))/2)
    l = (r-isqrt(r-1))//2
    assert 3 <= l <= r//2-1
    p = 1-2*Q(sum(C[:l]),N)
    h = Q(C[l]-C[l-1],N)
    g = h+Q(C[l+1]-C[l-2],N)
    assert g/h == Q((r+1)*(r+2),(l+1)*(r-l+2))
    a = g-Q(11,5)*h
    assert 0 < a <= Q(9,5)*h
    loss = max(p-h,1-p+g)*(Q(1,2)+2*k)
    margin = (r-1)*a+(Q(9,25)*moment-Q(81,50))*h-loss
    rho = 2*(Q(C[l-1],N)-(1-p)*k)/(1-2*k)
    assert rho > 0
    coef = rho+Q(8,5)*h
    assert margin > 0 and 25*margin**2 > 49*r*coef**2
    return l,25*margin**2/(49*r*coef**2)


def reflection():
    # Test each elementary arrow in the identity (without monotonicity).
    tests = 0
    for r in range(5,20):
        C = [comb(r,q) for q in range(r+1)]
        for l in range(1,r//2+1):
            h = lambda q: (2**r)*int(l<=q<=r-l)-sum(C[l:r-l+1])
            H = lambda i: -sum(c*h(q-i) for q,c in enumerate(C))
            for pos in range(1+9*(r+1)):
                keys = 'TUVXWYZGJ'  # J denotes the d6 rank
                data = {k:[0]*(r+1) for k in keys}
                if pos:
                    i,q = divmod(pos-1,r+1)
                    k = keys[i]
                    shift = dict(T=1,U=1,V=1,X=2,W=2,Y=3,Z=3,G=4,J=5)[k]
                    if q < shift:
                        continue
                    data[k][q] = 1
                    if k in 'VZJ':
                        data[k][r+shift-q] = 1
                def v(k,q):
                    return data[k][q] if 0<=q<=r else 0
                n,m,b,s = r+1,2*r,3*r+1,4*r
                total = 0
                for q,c in enumerate(C):
                    P2 = n*c-sum(v(k,q) for k in 'TXY')
                    P3 = m*c-sum(v(k,q) for k in 'UW')
                    F4 = b*c-v('T',q+1)-v('V',q)-v('W',r+2-q)-v('Y',r+3-q)
                    F5 = s*c-sum(v(k,q+i)+v(k,r-q+i) for i,k in [(1,'U'),(2,'X')])
                    total += (2*v('V',q)+F5)*h(q)+2*(F4-P3)*h(q-1)-2*P2*h(q-2)
                assert total == 2*(n*H(2)+(m-b)*H(1))
                tests += 1
            D = [min(comb(r-1,q) if q<r else 0,comb(r-1,q-2) if q>=2 else 0)
                 for q in range(r+1)]
            assert sum(D) == 2**(r-1)-C[r//2]
            assert sum(a*h(q) for q,a in enumerate(D)) == (
                2**r*C[l-1]-2*sum(C[:l])*C[r//2])
    return tests


if __name__ == "__main__":
    print("Reflection checks:", reflection())
    rows = [(r,*choose(r)) for r in range(49,1024)]
    print("Certified ranks:",len(rows))
    print("Smallest squared ratio exceeds", min(x[-1] for x in rows)*1000//1, "/ 1000")

