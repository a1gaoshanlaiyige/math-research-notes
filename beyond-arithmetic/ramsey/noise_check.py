"""Exact checks of the counterexample and limiting ratio in NOISE.md."""
from fractions import Fraction as Q
from math import factorial, prod


def probabilities(d):
    p0 = Q(3, 2)/prod(1+Q(2)**(-j) for j in range(1, d+1))
    p = [p0*Q(2)**(-i*(i+3)//2)*prod((1-Q(2)**(j-d))/(1-Q(2)**(-j))
                                     for j in range(1, i+1))
         for i in range(d)]
    assert sum(p) == 1
    return p


def direct(d):
    s = 1 << d
    def pair(x, y):
        return (((x >> d) & y).bit_count()+((y >> d) & x).bit_count()) & 1

    def quad(x):
        a, b = x % s, x >> d
        return ((a & b).bit_count()+a+b) & 1
    # Enumerate all isotropic spans directly by adding one vector at a time.
    planes = {frozenset({0})}
    for _ in range(d):
        nxt = set()
        for U in planes:
            for x in range(s*s):
                if x not in U and all(not pair(x, u) for u in U):
                    nxt.add(U.union(x ^ u for u in U))
        planes = nxt
    assert len(planes) == prod(2**j+1 for j in range(1, d+1))
    U0 = set(range(0, s, 2))
    D = set(range(2*s))
    hist = [0]*d
    for U in planes:
        i = len(U & U0).bit_length()-1
        hist[i] += 1
        remaining = set(range(s*s))
        meet = 0
        while remaining:
            v = min(remaining)
            A = {v ^ u for u in U}
            remaining.difference_update(A)
            assert sum(1 if quad(x) == pair(v, x) else -1 for x in A-D) == 0
            if A & D:
                assert len(A & D) == 2**(i+1)
                meet += 1
        assert meet == s//2**i
    assert [Q(c, len(planes)) for c in hist] == probabilities(d)
    return len(planes)


def finite(d):
    # k=s and lambda=1. Bound a failure to span d-1 dimensions in k-2
    # uniform draws by 2*s*2**(-s), and in k-1 draws by s*2**(-s).
    s = 1 << d
    assert s > 2*d+2
    p = probabilities(d)
    q = sum(x*(1-(1-Q(2**i, s))**s)/2**i for i, x in enumerate(p))
    F = 1-(1-Q(1, s))**s-Q(1, s)**s
    err = Q(s, 2**s)
    assert Q(2, 3)-2*err > 0
    return (Q(2, 3)*q+err)/((Q(2, 3)-2*err)*F)


def limiting_ratio():
    # Bound exp(-1) by alternating sums, and the product from index 41
    # by 1 <= product <= 1/(1 - sum_j 2**(-j)).
    hi = sum(Q((-1)**j, factorial(j)) for j in range(17))
    lo = hi-Q(1, factorial(17))
    p0 = Q(3, 2)/prod(1+Q(2)**(-j) for j in range(1, 41))
    p = [p0*Q(2)**(-i*(i+3)//2)/prod(1-Q(2)**(-j) for j in range(1, i+1))
         for i in range(8)]
    lower_mass = 1-Q(2)**(-40)
    lower = sum(x*lower_mass*(1-hi**(2**i))/2**i for i, x in enumerate(p))
    upper = sum(x*(1-lo**(2**i))/2**i for i, x in enumerate(p))
    upper += (1-sum(p)*lower_mass)/2**8
    assert lower/(1-lo) > Q(8653, 10000)
    assert upper/(1-hi) < Q(8654, 10000)
    assert Q(54702, 100000) < lower <= upper < Q(54703, 100000)
    # Both H(t) and -H'(t) decrease as exp(-t) increases in their formulas.
    t = Q(3,2)
    exp_hi = sum((-t)**j/factorial(j) for j in range(19))
    H = (1-exp_hi)/t
    b = (1-(1+t)*exp_hi)/t**2
    assert H > Q(51791,100000)
    assert p0 < Q(63,100)
    assert Q(1,2)+Q(63,100)*hi+Q(37,100)*hi**2 < Q(782,1000)
    eta = Q(1,115)
    assert H+2*b*eta > Q(52132,100000)
    assert lower-(Q(23,10)*Q(782,1000)-1)*eta > Q(52132,100000)
    assert 1-Q(23,10)*(Q(782,1000)-1+upper) > Q(24,100)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("Lag. counts:", [direct(d) for d in range(1, 5)])
    for d in range(4, 13):
        assert finite(d) < Q(9, 10)
    print("k=2^d, e=1/k: ratio below 0.9 for d=4 to 12")
    limiting_ratio()
    print("Limiting loss ratio: (0.8653, 0.8654)")
    print("At k=s and e=1/s: lower bound > 0.52132, construction < 0.54703")
