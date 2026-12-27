"""Check the elimination and center bounds in CENTER.md over a prime field."""
from math import comb
from random import Random
from fractions import Fraction

P = 1009
rng = Random(512)
if not __debug__:
    raise SystemExit("Run without -O")


def rank(columns):
    basis = {}
    for vec in columns:
        v = dict(vec)
        while v:
            i = min(v)
            x = v[i]
            if i not in basis:
                u = pow(x, -1, P)
                basis[i] = {j:a*u%P for j,a in v.items()}
                break
            for j,a in basis[i].items():
                y = (v.get(j,0)-x*a)%P
                if y:
                    v[j] = y
                else:
                    v.pop(j,None)
    return len(basis)


def matrices(r,n,kind):
    # Maximal leading block is either the identity or the first two
    # coordinates of an off-diagonal star. A star has rank at most two.
    eye = [[int(i==j) for j in range(n)] for i in range(n)]
    ans = []
    for t in range(r):
        if kind == 'star':
            a = [0]+[int(i==1) if t==0 else rng.randrange(P) for i in range(1,n)]
            M = [[(a[i] if not j else 0)+(a[j] if not i else 0)
                  for j in range(n)] for i in range(n)]
        elif not t:
            M = eye
        else:
            a = [[rng.randrange(P) for j in range(n)] for i in range(n)]
            M = [[(a[i][j]+a[j][i])%P if i==j or kind=='full' else 0
                  for j in range(n)] for i in range(n)]
        ans.append(M)
    return ans


def check(r,n,kind):
    M = matrices(r,n,kind)
    d = 2 if kind=='star' else n
    def column(x, j):
        out = {}
        for i,m in enumerate(M):
            if not (x>>i)&1:
                continue
            sign = (-1)**((x% (1<<i)).bit_count())
            for a in range(n):
                y = sign*m[a][j]%P
                if y:
                    out[x^(1<<i),a] = y
        return out
    E = []
    for q in range(r+1):
        data = {(x,j):column(x,j) for x in range(1<<r)
                if x.bit_count()==q for j in range(n)}
        rest = []
        for (x,j),vec in data.items():
            if x&1 and j<d:
                continue
            w = dict(vec)
            for (u,i),t in vec.items():
                if u&1 or i>=d:
                    continue
                pivot = data[u+1, 1-i if kind=='star' else i]
                for a,b in pivot.items():
                    w[a]=(w.get(a,0)-t*b)%P
            w={i:a for i,a in w.items() if a}
            assert all(u&1 or i>=d for u,i in w)
            rest.append(w)
        e = rank(rest)
        assert rank(data.values()) == e + (d*comb(r-1,q-1) if q else 0)
        if kind=='diagonal':
            assert not e
        E.append(e)
    assert E[0]==0 and E[1:]==E[:0:-1]
    for q in range(3,r+1):
        assert (q-2)*E[q] <= (r-q+2)*E[q-1]
    D = [min(comb(r-1,q-2),comb(r-1,q)) if q>=2 else 0 for q in range(r+1)]
    for l in range(1,(r+1)//2):
        assert sum(E[l:r-l+1])*sum(D)<=sum(D[l:r-l+1])*sum(E)
    return Fraction(sum(E),2**r)


if __name__ == '__main__':
    vals = [check(r,n,kind) for r in range(4,8) for n in (3,4,5)
            for kind in ('diagonal','full','star')]
    print("Symmetric pencils:",len(vals),"positive residuals:",sum(x>0 for x in vals))

