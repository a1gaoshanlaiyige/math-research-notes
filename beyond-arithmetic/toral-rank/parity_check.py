"""Exact finite-model and endpoint checks for PARITY.md (no dependencies)."""
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd

if not __debug__:
    raise SystemExit("Run without -O.")


def rank(cols):
    """Sparse integer elimination on columns."""
    piv = {}
    for c in cols:
        v = dict(c)
        while v:
            j = min(v)
            if j not in piv:
                piv[j] = v
                break
            p = piv[j]
            g = gcd(v[j], p[j])
            a, b = p[j] // g, v[j] // g
            v = {i: w for i in p.keys() | v.keys()
                 if (w := a*v.get(i, 0) - b*p.get(i, 0))}
    return len(piv)


def composed(x, y):
    out = {}
    for i,c in y.items():
        for j,d in x[i].items():
            out[j] = out.get(j,0) + c*d
    return {j:v for j,v in out.items() if v}


def contraction(mask, m):
    if m & mask != mask:
        return 0, 0
    sign = 1
    while mask:
        bit = mask & (-mask)
        if (m & (bit-1)).bit_count() % 2:
            sign *= -1
        m ^= bit
        mask ^= bit
    return sign, m


def mixed(M, N, n, arrows):
    # Each coefficient has its index as its degree. Apply contractions first.
    keys = list(product(M,N,range(1 << n)))
    d = {}
    for i,j,m in keys:
        col = {}
        for p,t,mask,w in arrows:
            h = mask.bit_count()
            assert t-p == h+1
            c,k = contraction(mask,m)
            if not c:
                continue
            c *= w*(-1)**((i+j)*h)
            if i == p and t in M:
                col[t,j,k] = c
            if j == p and t in N:
                col[i,t,k] = c*(-1)**(h+i*(h+1))
        d[i,j,m] = col
    assert all(not composed(d,col) for col in d.values())
    return d, F(len(keys)-2*rank(d.values()), 1 << n)


def twist(M, n, d, q):
    t = {(i,j,m): {(j,i,m):(-1)**(i*j+i+m.bit_count())} for i,j,m in d}
    assert all(composed(t,d[k]) == composed(d,t[k]) for k in d)
    assert sum((-1)**(i+j+m.bit_count())*v.get((i,j,m),0)
               for (i,j,m),v in t.items()) == len(M)*(1 << n)
    assert q >= len(M)


def third_page(M, n, arrows):
    # rank of the induced d3 via the matrix [[d2,0],[d3,d2]]
    d2 = mixed(M, (6,), n, [a for a in arrows if a[2].bit_count()==1])[0]
    d3 = mixed(M, (6,), n, [a for a in arrows if a[2].bit_count()==2])[0]
    cols = []
    for j in d2:
        cols.append({(0,i):v for i,v in d2[j].items()} |
                    {(1,i):v for i,v in d3[j].items()})
        cols.append({(1,i):v for i,v in d2[j].items()})
    return rank(cols)-2*rank(d2.values())


def examples():
    # R <- L -> M. R has d3 arrows 0->3 and 1->4.
    # Remove source 1, then quotient by target 3, leaving only odd contractions.
    R,L,M = set(range(6)), {0,2,3,4,5}, {0,2,4,5}
    cases = changes = 0
    for n in range(2,5):
        for u,v in product((0,1),repeat=2):
            arr = [(0,2,1,1),(1,3,2,1),(0,3,3,2),(1,4,3,-1),
                   (0,4,7,1),(1,5,7,-2)]
            if u:
                arr.append((0,2,2,-2))
            if v:
                arr.extend([(0,3,6,1),(1,4,5,3)])
            beta = [mixed(B,(6,),n,arr)[1] for B in (R,L,M)]
            diag = [mixed(B,B,n,arr) for B in (R,L,M)]
            twist(M,n,*diag[-1])
            for i,(B,C) in enumerate(((R,L),(L,M))):
                m = mixed(B,C,n,arr)[1]
                assert m == mixed(C,B,n,arr)[1]
                assert abs(m-diag[i][1]) <= beta[i]
                assert abs(m-diag[i+1][1]) <= beta[i+1]
                # In both steps, the cone reduces to one coefficient.
                assert abs(beta[i]-beta[i+1]) <= 1
            assert diag[0][1] >= len(R)-2-4*beta[0]-4
            ranks = [third_page(B,n,arr) for B in (R,L,M)]
            assert ranks[2] == 0
            assert max(abs(ranks[i+1]-ranks[i]) for i in (0,1)) <= 1 << n
            changes += int(ranks[0]>0)
            cases += 1
    assert changes > 0
    return cases, changes


def bounds():
    n = 10**8
    a = 100
    assert a*a+4*a <= F(n,6250)
    assert sum(F(28**k,factorial(k)) for k in range(60)) > 300010*n/F(65,2)
    assert F(65,2)**2*28/(2*n) < F(2,100)**2
    assert 1-F(1,8000)-F(1,10**8) > F(999,1000)
    assert 3-F(3,n)-F(3,50000)-F(195,2*n)-F(6,5)*(F(1,n)+F(2,100)) > F(296,100)
    lo = 4*(F(74,100)-F(9,n))*F(999,1000)/16828
    hi = F(300010,10**12)+F(1,6250)
    assert lo > F(17,10**5) > F(161,10**6) > hi
    return lo,hi


if __name__ == "__main__":
    print("Examples and nonzero third pages:", *examples())
    print("Rank lower vs allowance:", *bounds())
