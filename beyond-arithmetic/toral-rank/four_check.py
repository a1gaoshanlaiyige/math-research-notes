"""Finite bookkeeping for FOUR.md using exact integer and rational arithmetic."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial


def require(condition):
    if not condition:
        raise ArithmeticError("verification failed")


def tuples(n, cap=5):
    if n == 0:
        yield ()
        return
    for entry in range(cap + 1):
        for rest in tuples(n - 1, cap - entry):
            yield (entry,) + rest


def term(q, subset, powers):
    beta = [0] * q
    denominator = [0] * q
    for i, a in zip(subset, powers):
        beta[i] = a
        denominator[i] = a + 1
    return subset, tuple(beta), tuple(denominator), q + 5 - sum(denominator)


def laurent(q):
    """Check dQ_I after stripping off the two chain maps, in S/(a)^6."""
    size = 0
    for j in range(1, q + 1):
        for subset in combinations(range(q), j):
            residual = Counter()
            for pos, i in enumerate(subset):
                sub = subset[:pos] + subset[pos + 1:]
                sign = (-1) ** (j + pos)
                for powers in tuples(j):
                    size += 1
                    _, beta, den, deg = term(q, subset, powers)
                    require(deg >= 0)
                    if sum(beta) < 5:
                        new = list(beta)
                        new[i] += 1
                        residual[sub, tuple(new), den, deg] += sign
                    new = list(den)
                    new[i] -= 1
                    residual[sub, beta, tuple(new), deg + 1] -= sign
                for powers in tuples(j-1):
                    residual[term(q, sub, powers)] += sign
            require(not any(residual.values()))
    return size


def endpoints():
    # For q=4, if b>=4 then |beta|=4,5 and e<=1. Check every
    # split of all outer D degrees between the two sides.
    ncases = 0
    for beta in range(6):
        for e in range(beta + 1):
            b = beta - e
            if b < 4:
                continue
            require((beta, e) in ((4, 0), (5, 0), (5, 1)))
            if beta == 5 and e == 0:
                continue  # identically zero
            for excess in tuples(4, b):
                if sum(excess) != b:
                    continue
                for side in product([0, 1], repeat=4):
                    drop = [0, 0]
                    for x, s in zip(excess, side):
                        drop[s] += 2 * (1 + x) - 1
                    require(max(drop) < 13 and sum(drop) == 12)
                    ncases += 1
    return ncases


def count(q):
    left, right, seen = Counter(), Counter(), set()
    for j in range(1, q+1):
        for a in range(j):
            for S in combinations(range(1, j), a):
                for t in range(a, a+q-j+1):
                    for alpha in combinations_with_replacement(
                            range(1, 1+max(S, default=0)), t):
                        if any(x > y for x, y in zip(alpha, S)):
                            continue
                        left[a+t] += 1
                        if (S, alpha) not in seen:
                            seen.add((S, alpha))
                            right[a+t] += 1
    return [[tab[d] for d in range(2*q - 1)] for tab in (left, right)]


def positions():
    left, right = count(4)
    require(left == [4, 0, 10, 5, 13, 3, 5])
    require(right == [1, 0, 6, 4, 11, 3, 5])
    require(list(map(sum, count(5))) == [177, 137])
    require(sum(left)+sum(right) == 70)
    for d in range(7):
        require(comb(34, 21-d) == comb(34, 13+d))
    C = F(35*sum((l+r)*comb(34, 13+d)
                 for d, (l, r) in enumerate(zip(left, right))), comb(35, 13))
    require(C == F(228855, 68) and 5*C < 16828)
    # The lowering-raising coefficients of l^9 on each sl_2 string.
    for i in range(14):
        for u in range(14-i, 23-i):
            require(u*(35-2*i-u+1) > 0)
    return C


def selection():
    # k>=t. Check the upper bound at k=t and the slope in k.
    for t in range(1, 5):
        for codim in tuples(t, t*(4-t)):
            factor = F(t+1, t) if max(codim) <= 3 else F(2)
            require(min(codim) <= 3)
            if max(codim) > 3:
                require(t == 2)
            require(factor * t <= 5)
            require(factor*(t*t + t*(4-t) - 1) <= 5*(t-1)+9)


def log_less(x, y):
    # x>0, y>0.  A finite positive Taylor sum strictly underestimates exp(y).
    require(x > 0 and y > 0)
    require(x < sum(y**k / factorial(k) for k in range(101)))


def bounds():
    small = F(1, 10**6)
    beta = 1+5*small
    gamma = F(999, 1000)
    n = 6
    # n>=6. In each inequality divide by n and use decreasing upper bounds.
    require(2+2*n+2*(3*(n-1+F(1, 2**n))+2+(n+1)*beta/2) <= F(92, 10)*n)
    require(2*n+2+n*beta/2+(F(n, 4)+1)*beta <= 4*n)
    require(F(2, 3)*(n+1+n*beta/4)+beta/2 <= 2*n)
    require(F(92, 10)*n + 8*n*(n+1)+4*n <= 15*n*n)
    n = 100
    require(F(30*n*n*sum(comb(n, i) for i in range(13)), 2**n) < F(3, 10**10))
    require(F(n+1, n)**2 * F(n+1, 2*(n-11)) < 1)
    require(64*beta+F(7, 2**(n-4)) < 65)
    for x in [F(7, 10**5)/2, F(92, 10*300000), F(0)]:
        require((1-x)/(1+x)-F(1, 10**8) > gamma)
    n = 28000
    log_less(30*n*n, F(24))
    require(F(24, 2*n)<F(21, 1000)**2)
    require(8*n+6*F(1, 2**100)+4*F(21, 1000)*n+beta < F(81, 10)*n)
    # Large h.
    n = 37000
    require(8*(n+1)+4 < 300000)
    require(2*n+F(4, 3)+(F(n, 3)+1)*65 <= 26*n)
    require(gamma*(1-F(26, 300000)-F(36, 300000*n))/16828 > F(593, 10**7))
    require(F(162, 3000000)+4*small*(1+F(81, 3000000)) < F(581, 10**7))
    # Small h and zero h.
    require(F(7*28571, 10**5) < 2)
    for n, log_cut, moment, lower, h, lhs in [
        (28572, F(858, 100), F(40, 100), F(628, 1000), F(7, 10**5), F(149, 10**6)),
        (1200, F(541, 100), F(155, 100), F(26, 100), F(0), F(59, 10**6)),
    ]:
        log_less(F(12*n, 65), log_cut)
        require(F(65, 2)**2*log_cut/(2*n) < moment**2)
        require(3*n-3-F(3, 2)*h*n-3*F(65, 2)-F(6, 5)*(1+moment*n) > 4*lower*n)
        require(4*(lower-F(9, n))*gamma/16828 > lhs)
        rhs = 2*h+F(82, 10)*small if h else F(92, 10)*5*small
        require(lhs > rhs)
    require(F(4, 314)>F(92, 10)*100*5*small)
    require(4*gamma/70>F(92, 10)*1200*5*small)


if __name__ == "__main__":
    print("Laurent term checks", laurent(4), laurent(5))
    print("Endpoint degree splits", endpoints())
    print("Weighted matrix constant", positions())
    selection()
    bounds()
    print("Codimension cases, logarithmic comparisons and margins passed.")
