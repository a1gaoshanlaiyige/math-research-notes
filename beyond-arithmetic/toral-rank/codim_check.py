"""Certify the zero-weight minors from CODIMENSION.md modulo 1009."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import sys
import random
import itertools
import functools
from math import isqrt
import numpy as np

P = 1009
if not __debug__:
    raise SystemExit("Run without -O.")
assert all(P % d for d in range(2, isqrt(P)+1))


def full_column_rank(M, block=144):
    """Blocked elimination. Integer operations are exact in binary64."""
    m,n = M.shape
    assert m >= n and M.dtype == np.float64
    assert (block+1)*P**2 < 2**30
    for a in range(0,n,block):
        b = min(n,a+block)
        for j in range(a,b):
            pivots = np.flatnonzero(M[j:,j])
            if not pivots.size:
                return False
            p = j + pivots[0]
            if j != p:
                M[[j,p],:] = M[[p,j],:]
            if b < n and j > a:
                M[j,b:] -= M[j,a:j] @ M[a:j,b:]
                M[j,b:] %= P
            M[j,j:] *= pow(int(M[j,j]),-1,P)
            M[j,j:] %= P
            if j+1 < m:
                M[j+1:,j+1:b] -= M[j+1:,j,None] * M[j,j+1:b]
                M[j+1:,j+1:b] %= P
        if b < n:
            for i in range(b,m,192):
                j = min(m,i+192)
                T = M[i:j,b:]
                T -= M[i:j,a:b] @ M[a:b,b:]
                # Entries are integers smaller than 2**30 in magnitude. A
                # nonintegral quotient is at least 1/P away from any integer.
                T -= np.floor(T/P)*P
    return True


def positions(t,h,odd=False,extra=0):
    r = 2*t
    # In each charged plane the exterior part is empty or full, except in the
    # plane opposite the weight of the distinguished vector.
    uncharged = list(range(2*h)) + ([r] if odd else [])
    for v in range(r+1):
        special = 2*h <= v < r
        fixed = (v^1,) if special else ()
        planes = [i for i in range(2*h,r,2) if not special or i != (v & ~1)]
        for d in range(len(uncharged)+1):
            l,rem = divmod(t+1+extra-d-len(fixed),2)
            if rem or l < 0 or l > len(planes):
                continue
            for base in itertools.combinations(uncharged,d):
                for pairs in itertools.combinations(planes,l):
                    w = base + fixed + tuple(i for j in pairs for i in (j,j+1))
                    if v < min(w):  # one pivot per image of delta
                        continue
                    yield v,sum(1<<i for i in w)


def build(t,seed,h=2,odd=False):
    r = 2*t
    rng = random.Random(seed)
    @functools.cache
    def value(key):
        return rng.randrange(P)

    def F(a,i,b,j):
        # Only weight-zero entries of F occur between the basis elements tested.
        return value(tuple(sorted(((min(a,i),max(a,i)),(min(b,j),max(b,j))))))

    @functools.cache
    def R(a,b,i,j):
        return (F(a,i,b,j)-F(a,j,b,i)) % P

    basis = list(positions(t,h,odd,extra=int(odd)))
    n = len(basis)
    parity = ((t+1)&t)==0
    if not odd:
        assert parity == (t % 2 == 1 and n % 2 == 1)
    if parity and not odd:
        omit = next(x for x in basis if x[0] == r and x[1]&((1<<(2*h))-1))
        basis.remove(omit)
    rows = {x:i for i,x in enumerate(positions(t,h,True) if odd else basis)}
    M = np.zeros((len(rows),len(basis)))
    allbits = (1<<(r+int(odd)))-1
    for c,(a,u) in enumerate(basis):
        for (s,i),(h2,j) in itertools.combinations(enumerate(i for i in range(r+int(odd)) if u>>i&1),2):
            tail = u ^ (1<<i) ^ (1<<j)
            complement = tail ^ allbits
            # The row is the complementary exterior monomial. Its wedge sign
            # is constant on this row and can be dropped for rank testing.
            for b in range(r+1):
                row = rows.get((b,complement))
                if row is not None:
                    M[row,c] = R(a,b,i,j)*(-1)**(s+h2-1) % P
    return n,M


def main():
    if sys.argv[1:] == ["odd"]:
        for t in (3,7):
            n,M = build(t,555,2,odd=True)
            assert full_column_rank(M), (t,n)
            print(f"r={2*t+1:2}   zero weight matrix={M.shape}   rank={n}",flush=True)
        return
    end = int(sys.argv[1]) if len(sys.argv)>1 else 8
    h = int(sys.argv[2]) if len(sys.argv)>2 else 2
    assert end >= h >= 2
    for t in range(h,end+1):
        n,M = build(t,555,h)
        d = M.shape[0]
        assert full_column_rank(M), (t,n,d)
        print(f"r={2*t:2}   zero weight={n:5}   nonsingular minor={d:5}",flush=True)


if __name__ == "__main__":
    main()
