"""Finite checks for BALANCE.md. Uses the Python standard library only."""
from fractions import Fraction as F
from math import comb, factorial
from random import Random


def check(ok, detail='finite check'):
    if not ok:
        raise ArithmeticError(detail)


def C(n, q):
    return comb(n, q) if 0 <= q <= n else 0


def constants():
    # Machin's identity and the alternating arctangent series.
    def arctan(x, terms):
        return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(terms))

    lo = 16*arctan(F(1, 5), 12)-4*arctan(F(1, 239), 13)
    hi = 16*arctan(F(1, 5), 13)-4*arctan(F(1, 239), 12)
    l, u = F(39894228, 10**8), F(39894229, 10**8)
    check(2*hi*l*l < 1 < 2*lo*u*u)
    a = F(7, 4)

    def exp_sum(terms, integral=False):
        return sum((-a*a/2)**i/factorial(i)/(2*i+1 if integral else 1)
                   for i in range(terms))

    # Alternating tails decrease after the first two terms.
    density_low, density_high = l*exp_sum(20), u*exp_sum(21)
    p_low = 2*a*l*exp_sum(20, True)
    p_high = 2*a*u*exp_sum(21, True)
    check(F(1, 2) < p_low < p_high < 1)
    sigma_low = 2*density_low-2*u*(1-p_low)
    sigma_high = 2*density_high-2*l*(1-p_high)
    check(0 < sigma_low < sigma_high)
    value = (16*a*density_low-F(101, 200)*p_high)/sigma_high
    for c, expected in enumerate((1, 1, F(5, 4), F(5, 4))):
        M = F(sum(C(c, j)*max(c+1-2*j, 0) for j in range(c+1)), 2**c)
        check(M == expected and value/M > F(143, 10))
        if not c:
            check(value > F(179, 10))
    a = F(27, 40)
    check(2*a*l*exp_sum(20, True) > F(1, 2))
    lower = 32*a*l*exp_sum(20)/(2*a*u*exp_sum(21, True))
    check(lower > F(1371, 100))
    print('Small fourth column, lower bound in thousandths:', lower*1000//1)
    print('Lower bounds in thousandths, c=0 and c<=3:', value*1000//1, value*800//1)


def cancellation():
    rng = Random(55)
    for n in range(8, 45):
        # Test (5) on independently chosen arrays, with V self-dual.
        a = [[rng.randrange(100) for _ in range(n+1)] for _ in range(6)]
        T, U, X, Y, W, V = [lambda i, r=r: r[i] if 1 <= i <= n else 0 for r in a]
        V = lambda i, v=V: v(min(i, n+1-i))
        ell, m, c2, c3 = 14, 12, 4, 3

        def B2(i):
            return (n-c2)*C(n, i)-T(i)-X(i)-Y(i)

        def B3(i):
            return (m-c3)*C(n, i)-U(i)-W(i)

        def F4(i):
            return ell*C(n, i)-T(i+1)-V(i)-W(n+2-i)-Y(n+3-i)

        for q in range(-5, n+6):
            rhs = ((n-c2)*C(n, q+2)+(m-c3)*C(n, q+1)-ell*C(n, q-1)
                   + V(q)+T(n-q+2)-T(q+2)+F4(n-q+1)-B2(q+2)-B3(q+1))
            check(rhs == X(q+2)+U(q+1), (n, q))
        for k in range(1, n//2+1):
            for j in (1, 2):
                delta = sum(C(n, q)-C(n, q+j) for q in range(k, n-k+1))
                check(delta == sum(C(n, k+i)-C(n, k-1-i) for i in range(j)))
            for c in range(4):
                for j in range(c+1):
                    d = c+1-2*j
                    r = n-c
                    B = lambda q: C(r, q-j)
                    f = lambda q: int(k <= q <= n-k)+int(k <= q-1 <= n-k)
                    omega = lambda q: int(2*q >= n+1)+int(2*q > n+1)
                    for q in range(n+2):
                        check(B(n+1-q) == C(r, q-j-d))
                    left = sum(omega(q)*f(q)*B(q) for q in range(n+2))
                    right = sum(f(q)*B(q) for q in range(n+2))
                    right += sum(f(q)*(B(q)-B(n+1-q)) for q in range(n+2) if 2*q > n+1)
                    check(left == right)


PRIME = 101


def subtract(x, y, w):
    return [(a-w*b) % PRIME for a, b in zip(x, y)]


def elimination(columns):
    """Independent columns and a kernel basis, all over F_101."""
    pivots, selected, kernel = {}, [], []
    for i, v in enumerate(columns):
        x = [z % PRIME for z in v]
        y = [int(j == i) for j in range(len(columns))]
        for t in range(len(x)):
            z = x[t]
            if not z:
                continue
            if t not in pivots:
                f = pow(z, -1, PRIME)
                pivots[t] = ([f*a % PRIME for a in x], [f*a % PRIME for a in y])
                selected.append(i)
                break
            v0, y0 = pivots[t]
            x, y = subtract(x, v0, z), subtract(y, y0, z)
        else:
            kernel.append(y)
    return selected, kernel


def table(A, q):
    n, h = len(A), len(A[0])
    masks = lambda d: [s for s in range(1 << n) if s.bit_count() == d]
    src = [(s, j) for s in masks(q) for j in range(h)]
    dst = {(s, j): h*i+j for i, s in enumerate(masks(q-1)) for j in range(h)}
    cols = []
    for s, j in src:
        v = [0]*len(dst)
        sign = 1
        for i in range(n):
            if s & (1 << i):
                for l in range(h):
                    v[dst[s ^ (1 << i), l]] = sign*A[i][l][j]
                sign *= -1
        cols.append(v)
    return src, cols


def rank(cols):
    return len(elimination(cols)[0])


def residual(A, c):
    n, h = len(A), len(A[0])
    r = n-c
    zero = [[0]*h for _ in range(h)]
    B = A[:c]+[zero]*r
    vp = [rank(table(A[c:], i)[1]) for i in range(r+1)]
    mask = (1 << c)-1
    values = [[] for j in range(c+1)]
    totals = []
    for q in range(n+1):
        src, cols = table(A, q)
        _, frozen = table(B, q)
        selected, kernel = elimination(frozen)
        # Eliminate the image of a source complement for the full map.
        basis = [cols[i] for i in selected]
        old = rank(basis)
        check(old == len(selected))
        pieces = [[] for _ in values]
        for k in kernel:
            js = {(s & mask).bit_count() for x, (s, _) in zip(k, src) if x}
            check(len(js) == 1)
            pieces[js.pop()].append([sum(x*z for x, z in zip(k, row)) for row in zip(*cols)])
        for j, part in enumerate(pieces):
            basis.extend(part)
            new = rank(basis)
            upper = C(c, j)*vp[q-j] if 0 <= q-j <= r else 0
            check(0 <= new-old <= upper)
            values[j].append(new-old)
            old = new
        check(old == rank(cols))
        totals.append(old-len(selected))
    check(totals[1:] == totals[:0:-1])
    for j, row in enumerate(values):
        for i in range(r):
            check(row[i+j]*C(r, i+1) <= row[i+j+1]*C(r, i))


def matrices():
    rng = Random(14)
    count = 0
    for n in range(3, 7):
        for h in (1, 2, 3):
            for kind in range(2):
                A = []
                for i in range(n):
                    x = [[rng.randrange(-2, 3) for _ in range(h)] for _ in range(h)]
                    if not kind:
                        x = [[u*v for u in x[0]] for v in x[0]]
                    A.append([[x[i][j]+x[j][i] for j in range(h)] for i in range(h)])
                for c in range(min(n, 4)):
                    residual(A, c)
                    count += 1
    print('Symmetric families and complement choices:', count)


if __name__ == '__main__':
    constants()
    cancellation()
    matrices()
    print('Finite checks passed.')
