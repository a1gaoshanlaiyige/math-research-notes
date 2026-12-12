#!/usr/bin/env python3
"""Exact coefficient tests for SECOND.md. No numerical root finding."""
from itertools import combinations_with_replacement
from math import comb, prod


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


class Poly(dict):
    """Sparse integer polynomials. A sorted string encodes a monomial."""
    def __init__(self, data=0):
        if isinstance(data, int):
            data = {"": data}
        if isinstance(data, str):
            data = {data: 1}
        super().__init__((k, v) for k, v in data.items() if v)

    def __add__(self, other):
        result = dict(self)
        for k, v in Poly(other).items():
            result[k] = result.get(k, 0) + v
        return Poly(result)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        result = {}
        other = Poly(other)
        for k, v in self.items():
            for j, w in other.items():
                key = "".join(sorted(k+j))
                result[key] = result.get(key, 0) + v*w
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "nonnegative exponent")
        p = Poly(1)
        for _ in range(n):
            p = p*self
        return p

    def diff(self, x):
        return Poly({k.replace(x, "", 1): k.count(x)*v
                     for k, v in self.items() if x in k})


def secant(indices, u, v):
    """Exact signed difference divided by 2r with r²=1-|u|²."""
    r = Poly("r")
    square = 1 - sum(x*x for x in u)
    def at(sign):
        return prod((u[i]+sign*r*v[i] for i in indices), start=Poly(1))
    delta = at(1)-at(-1)
    out = Poly()
    for monomial, coeff in delta.items():
        power = monomial.count("r")
        require(power % 2 == 1 and coeff % 2 == 0, "odd cancellation")
        out += (coeff//2)*Poly(monomial.replace("r", ""))*square**(power//2)
    return out


def check_secants():
    u = list(map(Poly, "abcd"))
    v = list(map(Poly, "efgh"))
    t = Poly("t")
    count = 0
    for degree in (1, 2, 3):
        for indices in combinations_with_replacement(range(4), degree):
            j = secant(indices, u, v)
            scaled = secant(indices, [t*x for x in u], v)
            direct = sum(v[i]*prod((u[k] for pos, k in enumerate(indices)
                                    if pos != h), start=Poly(1))
                         for h, i in enumerate(indices))
            remainder = Poly()
            if degree == 3:
                remainder = prod(v[i] for i in indices)
                direct += (1-sum(x*x for x in u))*remainder
            require(j == direct, ("polarization", indices))
            require(t**(degree-1)*j == scaled-(1-t*t)*remainder,
                    ("scaled chord", indices))
            if degree == 1:
                require((1-t*t)*j == (1-t*t)*v[indices[0]], "linear correction")
            count += 1
    require(count == 34, "all scalar monomials through degree three")
    print(f"Secants: {count} monomials, exact polarization and scaling identities.")


def chebyshev_u(z, n):
    sequence = [Poly(1), z]
    for _ in range(2, n+1):
        sequence.append(z*sequence[-1]-sequence[-2])
    return sequence[:n+1]


def spherical_moment(p):
    # z = twice the first coordinate on S^3. Its even moments are Catalan.
    total = 0
    for key, coeff in p.items():
        require(set(key) <= {"z"}, "univariate moment")
        n = len(key)
        if n % 2 == 0:
            total += coeff * (comb(n, n//2)//(n//2+1))
    return total


def check_kernel(n):
    z = Poly("z")
    basis = chebyshev_u(z, n)
    # Test the two Gram matrices independently using moments of the sphere.
    for i, p in enumerate(basis[:-1]):
        for j, q in enumerate(basis[:-1]):
            require(spherical_moment(p*q) == int(i == j), ("Gram", i, j))
            require(spherical_moment(z*p*q) == int(abs(i-j) == 1),
                    ("first moment", i, j))
    # Count k disjoint edges to get the path determinant independently.
    for m in range(1, n+1):
        current = Poly({"z"*(m-2*k): (-1)**k*comb(m-k, k)
                        for k in range(m//2+1)})
        require(current == basis[m], ("characteristic polynomial", m))
        # Substitute the vector (1,z,U_2(z/2),...) into every row.
        for j in range(m):
            left = basis[j-1] if j else Poly()
            right = basis[j+1] if j+1 < m else Poly()
            residual = z*basis[j] - left - right
            require(residual == (current if j == m-1 else Poly()),
                    ("boundary residual", m, j))
        # Exact integrated remainders of z^j mod U_m(z/2), through 2m-1.
        power = remainder = Poly(1)
        for j in range(2*m):
            require(spherical_moment(remainder) == spherical_moment(power),
                    ("quadrature", m, j))
            power *= z
            remainder *= z
            remainder -= remainder.get("z"*m, 0)*current
    print(f"Positive kernels: exact Gram, moment, quadrature and eigenvector checks for m=1..{n}.")


def check_circles(n):
    x = Poly("x")
    # Real and imaginary parts (R, y S) of (x+iy)^j modulo y²=1-x².
    real, imag_coeff = Poly(1), Poly()
    before, now = Poly(1), x
    u = chebyshev_u(2*x, n)
    for j in range(1, n+1):
        real, imag_coeff = x*real-(1-x*x)*imag_coeff, real+x*imag_coeff
        require(real == now and imag_coeff == u[j-1], ("circle", j))
        require(real.diff("x") == j*imag_coeff, ("angular derivative", j))
        before, now = now, 2*x*now-before
    print(f"Great circles: Chebyshev and derivative identities for n=1..{n}.")


if __name__ == "__main__":
    check_secants()
    check_kernel(20)
    check_circles(64)
    print("PASS. Finite algebra only. No isotopy or component search assumed.")
