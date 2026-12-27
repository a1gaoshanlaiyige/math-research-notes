"""Finite arithmetic checks for picoco-short.md and uniform-quadratic.md.
No geometry is certified by this script. Python 3.10+, no dependencies.
"""
from math import comb


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def envelope():
    cases = 0
    for k in range(1, 401):
        for h in range(2, k+3):
            r, q = sorted([h, k+3-h])
            b = [min(j+1, r, k+2-j) for j in range(k+2)]
            check(sum(b) == h*(k+3-h) and b == b[::-1], "product")
            # An entry a<b[j] has too few distinct positive values left.
            check(all(x-1 <= j and x-1 < k+2-j and x-1 < r
                      for j, x in enumerate(b)), "plateau")
            if r > 1:
                check(r-1 <= (k+1)//2 and k-(r-1)+3 >= h+1, "component")
            cases += 1
    return cases


def ceil_root_budget(b, m):
    goal = b*((m+3)**2//4)
    low, high = -1, 1
    while comb(high+3, 3) <= goal:
        high *= 2
    while high-low > 1:
        mid = (low+high)//2
        if comb(mid+3, 3) > goal:
            high = mid
        else:
            low = mid
    return high


def finite(m, b, a, u):
    l = ceil_root_budget(b, m)
    w = a+l
    k = m-w
    e = min((k+1)//2, (m-2*w+5)//2)
    if e < 1 or k < 1 or k-e+3 <= u:
        return None
    bound = (e+1)*(k-e+2)
    check(l < m and 2*(k-e+3) >= m+1, "strict half")
    check(k-e+3 > e and bound <= (m+3)**2//4, "Bezout")
    check(b*(bound-1) < comb(l+3, 3), "interpolation")
    return l, e, bound


if __name__ == "__main__":
    print("envelopes:", envelope())
    n = 0
    for b in [0, 1, 2, 7, 35, 120]:
        for a in [3, 4, 5, 20]:
            for u in [1, 3, 33]:
                for m in [*range(1, 701), 10**4, 10**6, 10**12]:
                    n += finite(m, b, a, u) is not None
    print("admissible parameter checks:", n)
    for m in (100, 1000, 10000, 10**6):
        print("b=1 a=u=3 m=", m, "(l,E,P)=", finite(m, 1, 3, 3))
