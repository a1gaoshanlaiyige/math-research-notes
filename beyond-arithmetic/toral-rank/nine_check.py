"""Coefficient-by-coefficient checks of the identities in NINE.md."""
from math import comb
from collections import Counter


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def binom(r, j):
    return comb(r, j) if 0 <= j <= r else 0


def check_identities(r):
    R = r+1

    def C(j):
        return binom(r, j)

    def D(j):
        return binom(R, j)

    def M(j):
        return r*C(j)-C(j+1) if 1 <= j <= r else 0

    for j in range(R//2+1):
        check(M(j+1)*(j+2) == D(j)*(R-j)*(r-j), ("low", r, j))
        check(M(r+2-j)*(r+3-j) == D(j)*j*(j-1), ("high", r, j))
        check(C(R-j)*R == D(j)*j, ("third", r, j))
        check(M(j+1) >= M(r+2-j) >= M(r+3-j), ("hook order", r, j))
        check(C(j) >= C(R-j) >= C(R+1-j), ("ordinary order", r, j))

    # All allowed rank variables are independent here, apart from transposition.
    # These formal inputs need not be realized by a bundle or be nonnegative
    # after elimination. Testing 0 and the basis tests the affine identities.
    shifts = {"t": 1, "u": 1, "x": 2, "v": 2, "y": 3, "z": 4}
    variables = [(s, q) for s, shift in shifts.items() for q in range(shift, r+1)
                 if s not in ("v", "z") or 2*q <= r+shift]
    cases = [None, "n", "m", "ell"]+variables
    for var in cases:
        n, m, ell = (int(var == name) for name in ("n", "m", "ell"))
        ranks = {s: Counter() for s in shifts}
        if isinstance(var, tuple):
            name, q = var
            ranks[name][q] = 1
            if name in ("v", "z"):
                ranks[name][r+shifts[name]-q] = 1
        t, u, x, v, y, z = ranks.values()
        A, b, f, g, h = (Counter() for _ in range(5))
        for q in range(r+1):
            A[q] = n*C(q)-C(q+1)-t[q]-x[q]
            b[q] = m*C(q)-u[q]
            h[q] = ell*C(q)-t[q+1]-u[r+1-q]-x[r+2-q]
            f[q] = A[q]-y[q]-z[q]
            g[q] = b[q]-v[q]-y[r+3-q]

        def U(j):
            return A[j+1]+b[j]

        for j in range(R+1):
            P = (n+1)*(D(j-1)+D(j+1))-D(j-2)-D(j+2)-(ell+n+1-m)*D(j)
            check(U(j)+U(R-j) == P+h[j]+h[R-j], ("sum", r, j, var))
            check(U(j)-U(R+1-j) == f[j+1]-f[r+3-j]+g[j]-g[r+2-j],
                  ("difference", r, j, var))
    return len(cases)*(R+1)


def small_certificate():
    # Twice the five weights, avoiding fractions.
    w = (2, 1, -2, 1, 2)
    sums = [sum(x*binom(4, j+i) for j, x in enumerate(w)) for i in range(-2, 3)]
    check(sums == [14, 7, 0, 7, 14], sums)


if __name__ == "__main__":
    small_certificate()
    count = sum(check_identities(r) for r in range(1, 41))
    print(f"PD9: {count} pairs of affine identities, r=1..40, R=4 weights OK")
