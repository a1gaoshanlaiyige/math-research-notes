"""Verify the chain quartic certificate. Python 3.10+, standard library.
Run on the output of quartic_count.cpp via stdin. See quartic-certificate.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, gcd, isqrt
import sys


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def direct(p, n):
    """Small independent counts by meeting two lists for each y.

    Coordinates are coefficient tuples for F_p[u]/(u^n+a*u+b)
    (for degree 1 use the ground field). Check every possible monic
    factor of degree at most half the extension degree.
    """
    check(1 <= n <= 4, "direct enumeration range")
    if n > 1:
        def irreducible(a, b):
            f = [b, a]+[0]*(n-2)+[1]
            for d in range(1, n//2+1):
                for coeffs in product(range(p), repeat=d):
                    _, rem = divide(f, (*coeffs, 1))
                    if not any(v % p for v in rem):
                        return False
            return True
        a, b = next((a, b) for a, b in product(range(p), repeat=2)
                    if irreducible(a, b))

    def mul(x, y):
        z = [0]*(2*n-1)
        for i in range(n):
            for j in range(n):
                z[i+j] += x[i]*y[j]
        for i in range(2*n-2, n-1, -1):
            z[i-n] -= b*z[i]
            z[i-n+1] -= a*z[i]
        return tuple(v % p for v in z[:n])

    def sub(x, y):
        return tuple((u-v) % p for u, v in zip(x, y))

    def add(x, y):
        return tuple((u+v) % p for u, v in zip(x, y))

    q = p**n
    field = list(product(range(p), repeat=n))
    cube = {x: mul(mul(x, x), x) for x in field}
    fourth = {x: mul(cube[x], x) for x in field}
    c = {t: ((pow(27*pow(256, -1, p), 7, p)*t) % p,)+(0,)*(n-1)
         for t in range(2, p)}
    tr = {t: -q*q for t in c}  # q+1 at infinity
    for y in field:
        left = {}
        for x in field:
            v = sub(mul(cube[x], y), fourth[x])
            left[v] = left.get(v, 0)+1
        for z in field:
            w = add(mul(cube[y], z), cube[z])
            for t in c:
                tr[t] += left.get(sub(c[t], w), 0)
    return tr


def divide(u, v):
    """Monic polynomial division. Coefficients in ascending order."""
    a = list(u)
    quotient = []
    check(v[-1] == 1, "monic")
    while len(a) >= len(v):
        c = a.pop()
        quotient.append(c)
        for j in range(1, len(v)):
            a[-j] -= c*v[-j-1]
    return quotient[::-1], a


@lru_cache(None)
def phi_poly(n):
    f = [-1]+[0]*(n-1)+[1]
    for d in range(1, n):
        if n % d == 0:
            f, rem = divide(f, phi_poly(d))
            check(not any(rem), "cyclotomic recursion")
    return tuple(f)


def squarefree(x):
    j = 2
    while j*j <= x:
        while x % (j*j) == 0:
            x //= j*j
        j += 1
    return x


def verify_p(p, t, traces, expected, disc):
    sign = 1 if pow(1-t, (p-1)//2, p) == 1 else -1
    sums = [0]+[F(traces[p, j, t], p**j) for j in range(1, 11)]
    a = [F(1)]
    for j in range(1, 11):
        a.append(-sum(a[j-i]*sums[i] for i in range(1, j+1))/j)
    a += [-sign*x for x in a[::-1]]
    u = [a[0]]
    for j in range(1, 21):
        u.append(a[j]+sign*u[-1])
    check(a[21]+sign*u[-1] == 0 and u == u[::-1], "reciprocity")
    check([p*x for x in u[:11]] == expected, (p, t, "coefficients"))
    # If phi(n) <= 20, then n <= 800 since phi(n)^2 >= n/2.
    for n in range(1, 801):
        if sum(gcd(i, n) == 1 for i in range(1, n+1)) <= 20:
            check(any(divide(u, phi_poly(n))[1]), (p, t, "root of unity", n))
    plus = sum(u)
    minus = sum((-1)**j*x for j, x in enumerate(u))
    f = plus*minus
    check(f > 0 and squarefree(f.numerator*f.denominator) == disc, (p, t, f))
    print(f"p={p} t={t} sign={sign:+} U(1)={plus} U(-1)={minus} |disc|~{disc}")


def hasse(p, t):
    d = p-1
    c = pow(27*pow(256, -1, p), 7, p)*t % p
    res = 0
    for e in range((5*d+26)//27, (7*d)//36+1):
        exps = [27*e-5*d, 7*d-36*e, 12*e-2*d, d-4*e, e]
        a, b, h, j, _ = exps
        check(min(exps) >= 0 and sum(exps) == d and
              (4*a+3*b, b+3*h, h+3*j, j+4*e) == (d,)*4, "exponents")
        term = factorial(d)
        for f in exps:
            term //= factorial(f)
        res += (-1)**a * term * pow(-c, e, p)
    return res % p


def nonsquare_samples():
    # The first four mark primes. New square classes are witnessed at r.
    marks = [109, 113, 127, 131]
    x, m, old = 2, 35, []
    for p in marks:
        r = 11
        while (any(r % i == 0 for i in range(2, isqrt(r)+1))
               or m % r == 0 or p == r or any((1-t) % r == 0 for t in old)):
            r += 1
        y = x+m*((2-x)*pow(m, -1, p) % p)
        t = 2 if not old else y+m*p*((1+r-y)*pow(m*p, -1, r*r) % (r*r))
        if old:
            check((t-1) % (r*r) == r, "new square class")
        check(t % p == 2 and t % 35 == 2, "nonsquare CRT")
        for prime, other in zip(marks, old):
            check((hasse(prime, t)**2-hasse(prime, other)**2) % prime, "distinct")
        print(f"prime={p} witness={r if old else 'sign'} t={t}")
        old.append(t)
        u = next(i for i in range(2, p) if (hasse(p, i)**2-hasse(p, 2)**2) % p)
        x += m*((u-x)*pow(m, -1, p) % p)
        m *= p


def samples():
    primes = [p for p in range(109, 136) if all(p % d for d in range(2, isqrt(p)+1))]
    # At stage i, x satisfies all previous constraints modulo m.
    x, m, earlier = 2, 35, []
    for p in primes:
        s = x + m*((2-x)*pow(m, -1, p) % p)
        t = 1-s*s
        ref = hasse(p, -3)**2 % p
        v = next(i for i in range(2, p-1) if hasse(p, 1-i*i)**2 % p != ref)
        check(t % 35 == 32 and s % p == 2, "CRT")
        for prime, old in earlier:
            check(hasse(prime, t)**2 % prime != old, "pairwise witness")
        earlier.append((p, ref))
        print(f"prime={p} v={v} s={s} t={t}")
        x += m*((v-x)*pow(m, -1, p) % p)
        m *= p


def main():
    data = {}
    for line in sys.stdin:
        p, n, t, tr = map(int, line.split())
        check((p, n, t) not in data and abs(tr) <= 21*p**n, "input")
        data[p, n, t] = tr
    check(set(data) == {(p, n, t) for p in [5, 7]
                        for n in range(1, 11) for t in range(2, p)}, "coverage")
    for p in [5, 7]:
        for n in range(1, 5 if "--deep" in sys.argv else 4):
            for t, tr in direct(p, n).items():
                check(tr == data[p, n, t], (p, n, t, "direct"))
                if n == 1:
                    check(hasse(p, t) == tr % p, "mod p")
    for p in [109, 113]:
        for t, tr in direct(p, 1).items():
            check(hasse(p, t) == tr % p, (p, t, "Hasse polynomial"))
    print("independent small-field counts OK through n =", 4 if "--deep" in sys.argv else 3)
    verify_p(5, 2, data, [5,5,5,7,6,2,1,2,2,4,3], 1)
    verify_p(7, 2, data, [7,0,0,-2,-1,0,-4,-1,1,0,2], 7)
    verify_p(7, 3, data, [7,0,7,-9,3,-10,4,-8,8,-4,12], 66)
    verify_p(7, 4, data, [7,7,7,12,10,7,6,-2,-4,-7,-14], 2)
    samples()
    nonsquare_samples()


if __name__ == "__main__":
    main()
