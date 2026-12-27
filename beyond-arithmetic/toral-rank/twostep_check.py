"""Exact finite bookkeeping for TWOSTEP.md, next to cascade_check.py."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, factorial
from cascade_check import costs, labels, saturated
from four_check import laurent, log_less, require, tuples


def filtration():
    cases = 0
    # Apply the two filtration bounds on g and allow it to drop to
    # filtration zero wherever neither bound applies.
    def lower(start, steps):
        for _ in range(steps):
            start = 8 if start >= 10 else (2 if start >= 3 else 0)
        return start
    for b in range(2, 6):
        for beta in range(b, 6):
            for left in range(beta-b+1):
                right = beta-b-left
                for start in range(2, 11):
                    middle = lower(start, right)+2*beta
                    if middle > 10 or (left == 0 and middle >= 9):
                        continue
                    end = lower(middle, left)
                    require(b <= 3)
                    if b == 3:
                        require(start == 2 and end >= 8)
                    if start >= 4:
                        require(end >= 8)
                    cases += 1
    return cases


def pair_bounds():
    a = (22, 6)
    p = (6, 5)
    m = tuple(2*x+y for x, y in zip(a, p))

    def ratio(d):
        r = F(1)
        for i, v in enumerate(d):
            require(0 <= v <= p[i])
            require(comb(m[i], a[i]+v) == comb(m[i], a[i]+p[i]-v))
            r *= F(comb(m[i], a[i]+v), comb(m[i], a[i]))
        return r

    C = 0
    for j, S, alpha in labels():
        if j > 2:
            continue
        d = tuple((S+alpha).count(i+1) for i in range(j-1))
        c = (a[j-1]+p[j-1])*ratio(d)
        C += c if saturated(j, S, alpha) else 2*c
    require(3*C == F(533133, 1150) < 464)
    # Enumerate the all-B terms. For b=2 pay both sides, for b=3
    # pay any one side already covered at b=2.
    tables = [set(), set()]
    for b in (2, 3):
        for b1 in range(1, b):
            for alpha in combinations_with_replacement((1, 2), b-b1):
                x = ((1,)*b1, alpha)
                for side in product((0, 1), repeat=2):
                    pair = []
                    for v in range(2):
                        S = tuple(i+1 for i in range(2) if side[i] == v)
                        J = sum((x[i-1] for i in S), ())
                        pair.append((S, J))
                        if b == 2:
                            tables[v].add(pair[-1])
                    if b == 3:
                        require(any(pair[v] in tables[v] for v in range(2)))
    require(tables[0] == tables[1] and len(tables[0]) == 6)
    profiles = [tuple((S+x).count(i+1) for i in range(2))
                for S, x in tables[0]]
    require(sorted(profiles) == [(0, 0), (0, 2), (1, 1), (2, 0), (2, 2), (3, 1)])
    B = 2*sum(map(ratio, profiles))
    require(B == F(359847, 16100) < F('22.4'))
    for t in (1, 2):
        require(t*(2-t) <= 1 and t+1 <= 3)
        require(F(t+1, t)*(2*t-1) <= 3*(t-1)+4)
    return 3*C, B


def supported_bounds():
    n = 10**9
    # Degrees along i_t and pi_t are within the enlarged middle range.
    for b in range(6):
        for e in range(6-b):
            require(4+2*b+2*e <= 14)
            require(b+e < 4 or 2+2*(b+e) >= 10)
    require(F(n, 3)-20-10 > F(n, 4))
    require(F(2*n, 3)+20 < F(3*n, 4))
    c = costs((4, 3, 2, 1), (12, 3, 0, 0))
    require(sum(c) == F(17274, 91) and 5*sum(c) < 950)
    return c


def margins():
    n = 10**9
    gamma, eta = F('.998'), F('.000001')
    small, large = F('.0014'), F(18000)
    low, high = F('.748'), F('.2495')
    fs, retained = F('.0241'), F('.024')
    # Both discarded tails and the degree 0,1 loss are tiny.
    require(2*(F(1, 6)-F(10, n))**2 > F(1, 20))
    require(30*n*n*factorial(6)*F(20, n)**6 < F(1, 10**8))
    require(n*n+24501*n < 30*n*n)
    require(fs - F(1, 10**8) > retained)
    for x in (small/2, F('8.3')/large):
        require((1-x)/(1+x)-F(1, 10**8) > gamma)
    d, moment = F('32.5'), F('.0033')
    log_less(6*n/d, F(20))
    require(d*d*20/(2*n) < moment**2)
    require(3*n-3-3*small*n/2-3*d-F('1.2')*(1+moment*n) > 4*low*n)
    require(1-26/large > 4*high)
    # Weighted moment bounds. All variable upper bounds decrease with n.
    require(F(n, 4)-1 > F(n, 5))
    xi = F(24501*n)/retained
    log_less(xi, F(35))
    require(xi < 7**18)
    require(5*F(35, 2*n) < F('.0009')**2)
    require(F('.5')-F('.0009')-F(5, 2*n) > F('.499'))
    require((7*17**2)**2 * F(5, 2*n) < F('.102')**2)
    require(F('.499')**2/F('.602') > F('.41'))
    for lower, M, rho in [
        (low, F('.037'), small+eta*(F('8.3')+small)/2),
        (high, F('.012'), F('8.3')/large + eta*(1+F('8.3')/large)/2)
    ]:
        require(4*F('.41')*retained*M > rho)
        require(4*(lower-F(4, n))*(gamma-F('22.4')*fs)/464 > 2*rho)
        require(4*(lower-2*M-F(10, n))*gamma/950 > 2*rho)


if __name__ == '__main__':
    print("Laurent terms and surviving filtrations", laurent(2), filtration())
    print("Two-direction constants", *pair_bounds())
    print("Four stages on a quotient", *supported_bounds())
    margins()
    print("All numerical margins passed.")
