"""Compare the finite formula for C_q^2 and a direct sum in the fixed-order paper.
Floating-point consistency check only. The tail bound follows by telescoping.
"""

from math import cos, fsum, pi, sin, sqrt, tan

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def compare(q, N=250000):
    m = (q - 1) // 2
    a = pi * m / q
    s, c = sin(a), cos(a)

    def cot(x):
        return 1 / tan(x)

    # Reduce the argument of each cotangent before evaluating it.
    ct = [0.0] + [cot(pi * ((n * m) % q) / q) for n in range(1, q)]

    def term(n):
        return (2 * s / q) / (s * s * (n * n - 1) + (n * s * ct[n % q] - c) ** 2)

    direct = fsum(term(n) for n in range(2, N + 1) if n % q)
    remainder = (1 / N + 1 / (N + 1)) / (q * s)
    r1 = (0.5 / (s * s) - (pi / q) * cot(2 * pi * s * s / q)) / (q * s)

    def residue(r):
        A = s * s * (1 + ct[r] ** 2)
        B = s * c * ct[r]
        disc = sqrt(B * B + A * (s * s - c * c))
        hi = (B + disc) / A
        lo = (B - disc) / A
        assert lo < 0 < hi
        return (
            pi * s / (q * q * disc) * (cot(pi * (r - hi) / q) - cot(pi * (r - lo) / q))
        )

    closed = r1 + fsum(residue(r) for r in range(2, m + 1))
    assert direct < closed < direct + remainder
    if q in [3, 5, 7]:
        assert (
            abs(sqrt(closed) - {3: 0.5065571238, 5: 0.3440404394, 7: 0.2799005093}[q])
            < 1e-10
        )
    print(
        f"{q:4d}  {sqrt(closed):.12f}  {sqrt(2 * q * s * closed):.12f}  "
        f"{closed - direct:.5e}  {remainder:.5e}"
    )


print("   q       C_q             C_q sqrt(M_q)    difference   tail bound")
for q in (3, 5, 7, 9, 15, 101, 1001):
    compare(q)
