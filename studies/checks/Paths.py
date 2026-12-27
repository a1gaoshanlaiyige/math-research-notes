"""Check losses on explicit sphere paths directly with Decimal. No path minimization."""

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

from decimal import Decimal as D
from decimal import getcontext

getcontext().prec = 58


def run(n, k):
    m = n - 1
    q = -1 / D(m)
    y = D(m) / n
    beta = 1 / y

    def boundary(u):
        J = y**u * (1 + u / (n - 2)) - 1
        return D(2) ** (-u) - 1 + u * beta / 2 + (J / (1 + J) if k == 1 else 0)

    l, h = D("1e-9"), D(1)
    assert boundary(l) < 0 < boundary(h)
    for _ in range(170):
        u = (l + h) / 2
        if boundary(u) < 0:
            l = u
        else:
            h = u
    t = 1 - u
    r = D(2) ** (-u)
    s = y**u
    J = s * (1 + u / (n - 2)) - 1
    a = (beta / 2 - D(2).ln() * r) / 2
    if k == 1:
        a += (J + 1) * (y.ln() + 1 / (n - 2 + u)) / (2 * (1 + J) ** 2)
        eta = -2 / (m * (J + 1))
        K = u * s * y
        c2 = 2 * a
        c3 = (
            u * (1 + u) * (1 - q * q) / 3
            - 2 * u * eta
            + eta**3
            * (-K * m * m / (m - 1) + (1 + u) * K * y * m / 6 * (1 - 4 / D(m - 1) ** 2))
        )
        curve = lambda w: (q - eta * w, [-w])
    elif k == 2:
        eta = u * (4 + m * (1 + u) * (1 - q * q) / 2) / (m * m * J)
        nu = -m * eta / 4 - u * (1 + u) * (1 - q * q) / 8
        curve = lambda w: (q + eta * w * w, [w + nu * w * w, -w + nu * w * w])
        C = (
            u**2 * (1 + u) ** 2 * beta**3 / 8
            + u**2 * beta / (2 * J) * (4 / D(n - 2) + (1 + u) * beta / 2) ** 2
        )
        U = u * (1 + u) * (2 + u)
        Hn = beta - 3 / D(n)
        c2 = 4 * a
        c4 = C * (Hn - 1 / D(n)) - 2 * u * (1 + r) - U * beta**2 * Hn / 6
    else:
        curve = lambda w: (q, [(1 - k) * w] + [w] * (k - 1))
        c2 = 2 * k * (k - 1) * a
        c3 = u * (1 + u) * (1 - q * q) * k * (k - 1) * (k - 2) / 3
    p = 2 if k == 2 else 3
    expected = (
        t * D(2) ** t * (c2 * c2 / (4 * c4) if k == 2 else 4 * c2**3 / (27 * c3**2))
    )
    ratios = []
    for delta in [D("1e-4"), D("1e-6"), D("1e-8")]:

        def chord(g):
            return (2 - 2 * g) ** (t - delta / 2)

        def score(w):
            b, A = curve(w)
            total = m * chord(b) + (m * (m - 1) // 2) * chord((m * b * b - 1) / (m - 1))
            for i, x in enumerate(A):
                total += chord(2 * x * x - 1) + 2 * chord(x) + 2 * m * chord(x * b)
                for j in range(i):
                    total += 4 * chord(x * A[j])
            return total

        step = (c2 * delta / (2 * c4)).sqrt() if k == 2 else 2 * c2 * delta / (3 * c3)
        start = score(D(0))
        loss = start - score(step)
        assert start < score(2 * step) and loss > 0
        ratios.append(loss / (expected * delta**p))
    assert abs(ratios[2] - 1) < D("1e-5")
    print(f"{n:2d} {k:2d} {expected:.12e}", *(f"{v:.11f}" for v in ratios))


print(" M  k leading coefficient  actual/predicted at delta=1e-4, 1e-6, 1e-8")
for n, k in [
    (6, 1),
    (7, 1),
    (10, 1),
    (4, 2),
    (5, 2),
    (7, 2),
    (10, 2),
    (4, 3),
    (5, 3),
    (4, 4),
    (7, 5),
    (10, 6),
]:
    run(n, k)
