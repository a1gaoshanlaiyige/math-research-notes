"""Numerical cross-check only. No internet or manuscript inputs. Requires numpy."""

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

from math import log, sqrt

import numpy as np


def test(n, k):
    m = n - 1
    d = m + k
    N = n + 2 * k
    A = n / (2 * m)
    y = m / n

    def boundary(u):
        a = y**u * (1 + u / (n - 2)) - 1
        return (2 ** (-u) - 1) + u * A + (a / (1 + a) if k == 1 else 0)

    l, h = 1e-5, 1
    assert boundary(l) < 0 < boundary(h)
    for _ in range(58):
        u = (l + h) / 2
        if boundary(u) < 0:
            l = u
        else:
            h = u
    u = (l + h) / 2
    t = 1 - u
    r = 2 ** (-u)
    s = y**u
    beta = n / m
    J = s * (1 + u / (n - 2)) - 1
    gdot = (A - log(2) * r) / 2
    sdot = gdot + s * (log(y) * (1 + u / (n - 2)) + 1 / (n - 2)) / (2 * (1 + J) ** 2)
    # Full tangent basis. The regular simplex is generated from an orthogonal frame.
    P = np.zeros((N, d))
    W = np.linalg.svd(np.ones((1, n)), full_matrices=True)[2][1:].T
    P[:n, :m] = sqrt(beta) * W
    P[n:, m:] = np.repeat(np.eye(k), 2, axis=0) * np.tile([[1], [-1]], (k, 1))
    T = np.linalg.svd(P[:, None, :], full_matrices=True)[2][:, 1:, :]
    dim = N * (d - 1)
    i, j = np.triu_indices(N, k=1)
    ip = lambda a, b: (a * b).sum(axis=-1)
    gram = ip(P[i], P[j])
    # Hessian in the product of orthonormal tangent frames including rotations
    basis = np.einsum(
        "ilm,imq->ilq", np.eye(dim).reshape(dim, N, d - 1).transpose(1, 0, 2), T
    ).transpose(1, 0, 2)
    first = (basis[:, i] * P[j] + basis[:, j] * P[i]).sum(axis=2)

    def hessian(u):
        w = (1 - gram) ** (-u)
        intrinsic = np.zeros((N, N), dtype=w.dtype)
        intrinsic[i, j] = w
        intrinsic += intrinsic.T.copy()
        np.fill_diagonal(intrinsic, -(intrinsic * (P @ P.T)).sum(axis=1))
        return (first * (u * w / (1 - gram))) @ first.T + np.einsum(
            "imq,ij,jnq->imjn", T, intrinsic, T, optimize=True
        ).reshape(dim, dim)

    H = hessian(u)
    eig, V = np.linalg.eigh(H)
    nrot = d * (d - 1) // 2
    nsoft = m * max(1, k - 1)
    assert np.count_nonzero(abs(eig) < 1e-9) == nrot + nsoft and eig.min() > -1e-9
    assert np.count_nonzero(np.linalg.eigvalsh(hessian(u + 1e-4)) < 1e-9) == nrot
    assert np.count_nonzero(np.linalg.eigvalsh(hessian(u - 1e-4)) < -1e-9) == nsoft

    # Lift prescribed centroid direction by projecting it onto the numerical kernel.
    def lift(direction):
        seed = np.zeros_like(P)
        weights = np.array([1.0]) if k == 1 else np.array([k - 1] + [-1] * (k - 1))
        seed[n:] = np.repeat(weights, 2)[:, None] * direction
        q = np.einsum("ijd,id->ij", T, seed).ravel()
        ker = V[:, eig < 1e-9]
        x = ker @ (ker.T @ q)
        return x / np.linalg.norm(x)

    def jets(q):
        # Coefficients of g_ij from sqrt(1-h^2|v|^2)P+hv
        v = np.einsum("ijk,ij->ik", T, q.reshape(N, d - 1))
        a, b = ip(v[i], v[i]), ip(v[j], v[j])
        c, d1 = ip(P[i], v[j]), ip(P[j], v[i])
        g1 = c + d1
        g2 = ip(v[i], v[j]) - gram * (a + b) / 2
        g3 = -(a * c + b * d1) / 2
        g4 = -gram * (a - b) ** 2 / 8
        f1 = (1 - gram) ** (-u)
        f2 = u * f1 / (1 - gram)
        f3 = (1 + u) * f2 / (1 - gram)
        f4 = (2 + u) * f3 / (1 - gram)
        c3 = sum(f1 * g3 + f2 * g1 * g2 + f3 * g1**3 / 6)
        c4 = sum(
            f1 * g4
            + f2 * (g1 * g3 + g2 * g2 / 2)
            + f3 * g1 * g1 * g2 / 2
            + f4 * g1**4 / 24
        )
        return c3, c4

    def effective(x):
        # Differentiate the cubic polynomial in each tangent coordinate using complex steps.
        dh = np.array([jets(x + 1e-20j * e)[0].imag / 1e-20 for e in np.eye(dim)])
        hard = eig > 1e-9
        return jets(x)[1] - sum((V[:, hard].T @ dh) ** 2 / eig[hard]) / 2

    x = lift(P[0])
    a = (x @ (hessian(u + 1e-20j).imag / 1e-20) @ x) / 4
    if k == 2:
        assert abs(jets(x)[0]) < 1e-11
        L = -effective(x)
        C = (
            u**2 * (1 + u) ** 2 * beta**3 / 8
            + u**2 * beta / (2 * J) * (4 / (n - 2) + (1 + u) * beta / 2) ** 2
        )
        U = u * (1 + u) * (2 + u)
        Hn = n / m - 3 / n
        clf = (C * (Hn - 1 / n) - 2 * u * (1 + r) - U * beta**2 * Hn / 6) / 16
        expected = gdot**2 / (4 * clf)
        actual = a * a / (4 * L)
        rng = np.random.default_rng(111 + n)
        for _ in range(3):
            z = rng.normal(size=n)
            z -= z.mean()
            z /= 2 * np.linalg.norm(z)
            direction = np.zeros(d)
            direction[:m] = W.T @ z
            Q = sum(z**4)
            R2 = 1 / 16
            val = (
                2 * u * (1 + r) * R2
                + U * beta**2 * Q / 6
                - C * (Q - R2 / n)
                - 4 * u * beta / s * ((1 - 1 / m + 1 / (n - 2)) * R2 - n / (n - 2) * Q)
            )
            check = effective(lift(direction))
            assert abs(val - check) < 1e-10 and check >= -L - 1e-10
    else:
        L = abs(jets(x)[0])
        actual = 4 * a**3 / (27 * L**2)
        if k == 1:
            eta = -2 / (m * (J + 1))
            K = u * s * y
            D = (
                u * (1 + u) * (1 - m**-2) / 3
                - 2 * u * eta
                + eta**3
                * (
                    -K * m * m / (m - 1)
                    + (1 + u) * K * y * m / 6 * (1 - 4 / (m - 1) ** 2)
                )
            )
            expected = 32 * sdot**3 / (27 * D**2)
        else:
            expected = (
                32
                * gdot**3
                / (3 * u * u * (1 + u) ** 2)
                * k
                * (k - 1)
                / (k - 2) ** 2
                * m**4
                / (n * n * (n - 2) ** 2)
            )
    rel = abs(actual / expected - 1)
    assert rel < 1e-9 and a > 0 and L > 0
    print(
        f"{n:2d} {k:2d} {2 * t:.10f}  {nsoft:2d}   {a:.9e}  {L:.9e}  {actual * t * 2**t:.10e}  {rel:.2e}"
    )


print(
    " M  k alpha_star    soft  a              L              S_barrier_lead    rel_err"
)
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
    test(n, k)
