"""Numerical cross-checks for stars.tex. Python 3.9+, standard library only."""
from math import atan2, cos, fsum, isclose, pi, sin, tau


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_multiplier(q):
    m = (q - 1) // 2
    a = pi * m / q
    s, c = sin(a), cos(a)

    def ratio(n):
        # Reduce modulo 2*pi before passing the angle to sin and cos.
        x = pi * (n * m % (2 * q)) / q
        return 2 * abs(c * sin(x) / n - s * cos(x))

    found, index = min((ratio(n), n) for n in range(2, 24 * q + 1))
    predicted = sin(pi / q) * q / (q + 1)
    require(index == q + 1, ("minimum index", q, index))
    require(isclose(found, predicted, rel_tol=2e-12), ("multiplier", q))
    lower = q * found**2 / 2
    upper = 2 * q * c**2 / s * (q / (q + 1))**2
    require(isclose(upper / lower, s**-3, rel_tol=5e-12), ("interval", q))
    return lower, upper


def check_chords(q, alpha):
    """Use actual ordered contact chords, without the dual objective."""
    n, m = q + 1, (q - 1) // 2
    a = pi * m / q
    s, c = sin(a), cos(a)
    theta = [alpha + tau * ((j * m) % q) / q for j in range(q)]
    f = [cos(n * angle) for angle in theta]
    df = [-n * sin(n * angle) for angle in theta]
    b = [c * (f[j] - f[(j + 1) % q]) + s * (df[j] + df[(j + 1) % q])
         for j in range(q)]
    v = [z / (2 * s**3) for z in b]
    for j in range(q):
        residual = (2 * v[j] - v[j - 1] - v[(j + 1) % q]) * s / 2 - b[j]
        require(abs(residual) < 1e-11, ("stationarity", q, alpha, j))

    def perimeter(t):
        require(abs(t) * (n**2 - 1) < 1, ("curvature", q, t))
        contacts = []
        for j in range(q):
            z = theta[j] + t * (v[j - 1] + v[j]) / 2
            h = 1 + t * cos(n * z)
            dh = -t * n * sin(n * z)
            contacts.append(complex(h, dh) * complex(cos(z), sin(z)))
        order = sorted(range(q), key=lambda j: atan2(contacts[j].imag, contacts[j].real))
        rank = {j: k for k, j in enumerate(order)}
        for j in range(q):
            require((rank[j] - rank[(j - 1) % q]) % q == m, ("order", q, t, j))
        return fsum(abs(contacts[j] - contacts[j - 1]) for j in range(q))

    def central(t):
        return fsum([perimeter(t), perimeter(-t), -2 * perimeter(0)]) / (2 * t**2)

    t = 0.035 / (n**2 - 1)
    extrapolated = (4 * central(t / 2) - central(t)) / 3
    predicted = q * c**2 * (n - 1)**2 / (2 * s)
    error = abs(extrapolated / predicted - 1)
    require(error < 2e-6, ("second coefficient", q, alpha, error))
    return error


def main():
    print(" q        lower          upper      2q*lower/pi^2")
    for q in range(3, 502, 2):
        lower, upper = check_multiplier(q)
        if q in (3, 5, 7, 11, 51, 101, 501):
            print(f"{q:3d}   {lower:12.9f}   {upper:12.9f}   {2*q*lower/pi**2:12.9f}")
    errors = [check_chords(q, alpha) for q in range(3, 26, 2)
              for alpha in (0.0, 0.117, 0.413, 1.087)]
    print("Fourier checks passed for all odd q from 3 to 501.")
    print(f"Ordered chord tests passed: {len(errors)} cases.")
    print(f"Maximum relative error in the quadratic coefficient: {max(errors):.3e}")


if __name__ == "__main__":
    main()
