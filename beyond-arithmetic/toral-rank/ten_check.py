"""PD10: formal page bookkeeping and rational lower bounds from TEN.md."""
from fractions import Fraction as F
from math import comb


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def sequences(r):
    def C(i):
        return comb(r, i) if 0 <= i <= r else 0

    def M(i):
        return r*C(i)-C(i+1) if 1 <= i <= r else 0

    def Q(j, n, m, ell, s):
        def delta(i):
            return C(j+i)-C(j-1-i)
        return (2*ell-s-m)*delta(0)+(m-2*n)*delta(1)+2*delta(2)

    return C, M, Q


def verify(r):
    C, M, Q = sequences(r)
    R = r+1
    for j in range(r//2+1):
        for i, h in [(j, R-j), (j+1, R+1-j)]:
            check(C(i) >= C(h) and M(i+1) >= M(h+1), ("order", r, i, h))
        if j >= 3:
            num = (j-2)*(j-1)*j*(j+1)*(j+3)
            d = r-j
            den = (d+4)*(d+2)*(d+1)*d*(d-1)
            check(num*M(j+2) == den*M(r+3-j), ("hook ratio", r, j))

    # Independently subtract every pair on E2, E3, ... by its two endpoints.
    # Unit and top are excluded. The zero/top column d2 ranks are fixed.
    pairs = [(p, q, i) for p in range(2, 9) for q in range(r+1)
             for i in range(2, min(8-p, q+1)+1)]
    keys = {(min(p, 10-p-i), q if p < 10-p-i else
             (min(q, r+i-1-q) if p == 10-p-i else r+i-1-q), i)
            for p, q, i in pairs}
    tests = [None, 2, 3, 4, 5]+sorted(keys)
    for test in tests:
        n, m, ell, s = dims = [int(test == j) for j in range(2, 6)]
        page = {(p, q): dims[min(p, 10-p)-2]*C(q)
                for p in range(2, 9) for q in range(r+1)}
        for q in range(r):
            page[2, q] -= C(q+1)
            page[8, r-q] -= C(q+1)
        pages = {}
        for i in range(2, 7):
            if isinstance(test, tuple) and test[2] == i:
                p, q, _ = test
                for a, b in {(p, q), (10-p-i, r+i-1-q)}:
                    page[a, b] -= 1
                    page[a+i, b-i+1] -= 1
            if i < 4:
                pages[i+1] = page.copy()

        def W(j):
            return (pages[3].get((2, j+1), 0)+pages[4].get((2, j+1), 0)
                    + pages[3].get((3, j), 0))

        def left(j):
            return sum(page.get((p, j+4-p), 0) for p in range(2, 5))

        for j in range(R+1):
            lhs = 2*(left(j)-left(R-j))-page.get((5, j), 0)+page.get((5, R-j), 0)
            rhs = W(j)+W(j+1)-W(R-j)-W(R+1-j)+Q(j, n, m, ell, s)
            check(lhs == rhs, ("reflection", r, test, j, lhs, rhs))
    return len(tests)*(R+1)


def bound(r, n, m, ell, s):
    C, M, Q = sequences(r)
    R = r+1

    def lower(i, high):
        p = max(0, n*C(i+1)-C(i+2)-ell*C(i))
        a = max(0, p-s*C(i-1))
        b = max(0, m*C(i)-s*C(i-1))
        out = F(b*(C(i)-C(high)), C(i))
        if M(i+1):
            out += F((p+a)*(M(i+1)-M(high+1)), M(i+1))
        return out

    total = F(2)
    for j in range(r//2+1):
        estimate = Q(j, n, m, ell, s)+lower(j, R-j)+lower(j+1, R+1-j)
        total += max(0, estimate)
    return total


if __name__ == "__main__":
    count = sum(verify(r) for r in range(1, 26))
    r = 20
    stop = 100
    chi = 2+2*r+2*stop
    check((chi-8*r-2)*comb(r, r//2) >= 2**r, "Euler tail")
    missed = [ell for ell in range(stop) if bound(r, r, 0, ell, 0) < 2**r]
    check(missed == list(range(30, 54)), missed)
    print(f"PD10: {count} reflection identities, r=1..25")
    print("r=n=20, m=s=0: bound below 2^20 exactly at ell=30..53")
