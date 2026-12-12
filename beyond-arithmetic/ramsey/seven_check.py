"""Exact finite certificates for d=4 through 14 in SEVEN.md. Standard library only."""
from fractions import Fraction as F
from math import comb, prod

if not __debug__:
    raise SystemExit("Please run without -O.")


def directions(d, i):
    """Number of i-dimensional totally isotropic directions in rank 2d."""
    return prod(F(4**d//2**j-2**j, 2**i-2**j) for j in range(i))


def coefficients(d, k, hybrid=False):
    N = 4**d
    L = [N >> i for i in range(d+1)]
    # Inversion by descending affine rank.
    w = [0]*(d+1)
    for j in range(d, -1, -1):
        w[j] = 1-sum(w[i]*directions(d-j, i-j) for i in range(j+1, d+1))
    assert w == [(-1)**(d-i)*2**((d-i)**2) for i in range(d+1)]
    C = [16*w[i]*directions(d, i)*F(2**i, 2)**(k-1) for i in range(d+1)]
    # m^(2j) >= (j-1)m^4 - (j-2)m^2 by convexity, <= m^4 trivially.
    q = [comb(k, 4)]*(d+1)
    b = [comb(k, 2)]*(d+1)
    for i in range(d):
        for j in range(3, k//2+1):
            if w[i] < 0:
                q[i] += comb(k, 2*j)
            else:
                q[i] += (j-1)*comb(k, 2*j)
                b[i] -= (j-2)*comb(k, 2*j)
    c, alpha, beta = sum(C), F(0), F(0)
    red = [F(0)]*4
    for i in range(d+1):
        ratio = F(2**i-1, N-1)
        alpha += C[i]*b[i]*(1-ratio)/2**i
        beta += C[i]*b[i]*ratio/2**i
        pi = F(1)
        for j in range(4):
            red[j] += C[i]*q[i]*pi/2**(3*i)
            pi *= F(2**i-2**j, L[j]-2**j)
    blue = 0
    if k == 7 or hybrid:
        s = 2**d
        # HIGHER §6.2 and the further two extensions of SEVEN §7.
        p = (L[4]-F(s, 4))/2
        q0 = p*p/2-F(L[4], 8)+F(s*L[4], 32)
        a, b0 = F(1), F(0)
        if hybrid:
            chi = int(k == 9)
            h = F(L[5], 2)-F(s, 8)
            lam = chi-F(s, 8)
            gamma = F(1, 2)-(chi+lam)/L[5]
            a, b0 = 2*h*gamma+lam, gamma*h*h
            if k == 9:
                j = h/2-1
                r = j*j/2-F(L[6], 8)+F(s*L[6], 64)
                a, b0 = j*a-r, j*b0
        assert min(a, a*p-b0) > 0
        x = L[3]*((a*p-b0)*(F(L[3], 2)-1)-a*q0)
        y = -(a*p-b0)*F(L[3]**2*2-8*L[3]+s*L[3], 16)
        if k == 7:
            assert (x, y) == (2112, -864)
        c += (x+2*y)*(N-1)*L[1]*(L[2]-1)
        blue = 5*x+2*y
        gap = (10*x+12*y)*L[1]*(L[2]-1)
        alpha += gap
        beta -= gap
    return red, blue, c, alpha, beta


def sign(x, y):
    return (-1)**((((x >> 4) & y) ^ ((y >> 4) & x)) & 15).bit_count()


def check_blocks(red, blue, p, f, g):
    N = 256
    # Directly sum over r. With eta=1 these representatives a cover
    # 0, eta, eta^perp outside {0,eta}, and the complement of eta^perp.
    def kernel(a, b, r):
        if sign(a, b) < 0 or sign(a, r) != sign(b, r):
            return 0
        if sign(a, r) < 0:
            return blue if a != b else 0
        U = {0, a, b, a ^ b}
        return red[(len(U).bit_length()-1)+(r not in U)]
    for a in (0, 1, 2, 16):
        for b in range(N):
            row = [kernel(a, b, r) for r in range(N)]
            rank = len({0, a, b, a ^ b}).bit_length()-1
            assert sum(row) == (p[rank] if sign(a, b) > 0 else 0)
            if sign(1, a) < 0 or sign(1, b) < 0:
                expected = 0
            elif max(a, b) <= 1:
                expected = f[0] if max(a, b) == 0 else p[1]
            elif min(a, b) <= 1:
                expected = g if min(a, b) else f[1]
            else:
                expected = (f[2]*(sign(a, b) > 0)+(f[1]-f[2])*(a == b)
                            + (N//4)*(red[3]+blue)*(a ^ b == 1))
            assert sum(sign(1, r)*v for r, v in enumerate(row)) == expected


def elliptic(d, k):
    N, s = 4**d, 2**d
    L = [N >> i for i in range(d+1)]
    # Independent extension counts, including the last, dependent blue point.
    row = [1]+[0]*(d-1)
    for _ in range(k-1):
        new = [0]*d
        for i, a in enumerate(row):
            new[i] += a*2**i
            if i < d-1:
                new[i+1] += a*((L[i]-s)//2-2**i)
        row = new
    blue = 1
    for m in range(d):
        eps = (1, -1, -1, 1)[m % 4]
        r, bit = d-m, (m+1) % 2
        G = -(2**r)*eps
        U = (4**r+(-1)**bit*G)//2
        V = (4**r//2+(-1)**bit*bit*G)//2
        if 2*m+1 == k-1:
            blue *= U
            break
        blue *= (U-(bit == 0))*V
        if 2*m+2 == k-1:
            break
    if k == 2*d+2:
        assert d % 2 == 1
    return sum(row), blue


def certify(dim, k, mode=None):
    N, s = 4**dim, 2**dim
    L = [N >> i for i in range(dim+1)]
    red, blue, c, alpha, beta = coefficients(dim, k, mode == "far")
    f = [2**i*(red[i]-red[i+1]) for i in range(3)]
    p = [f[i]+L[i]*(red[i+1]+(i == 2)*blue) for i in range(3)]
    g = f[2]+L[2]*(red[3]-blue)
    if dim == 4:
        check_blocks(red, blue, p, f, g)
    A, D, F0 = p[2]/2, p[1]-p[2], p[0]-3*p[1]+2*p[2]
    G = N*(s*A-D)-A*N+2*s*D-F0-alpha+s*beta
    if dim == 4:
        Z, M, J = (-4*A, 10**8, 0) if k == 7 else (-A, 5*10**9, 4*10**6)
    elif mode:
        Z, M, J = -2*A, G/10, G/(500*N)
    else:
        scale = F(5, 4) if dim == 5 else 2 if dim <= 7 else 5 if dim <= 13 else 20
        Z, M, J = -scale*A, G/10, G/(N*(50 if dim <= 13 else 500))
    n = N//2-2
    x = L[2]*(red[3]+blue)
    u = f[1]-f[2]-x
    v = f[1]-f[2]+x-s*f[2]/2
    w = f[1]-f[2]+x+(L[2]-2)*f[2]
    a, b, r = f[0]-Z+M+J, p[1]+J, n*(f[1]+J)
    d, e, h = p[1]-Z+J, n*(g+J), n*(w-Z+n*J)
    minors = [a, a*d-b*b, a*(d*h-e*e)-b*(b*h-r*e)+r*(b*e-r*d)]
    assert min(A, D, f[2], -Z, u-Z, v-Z, *minors) > 0
    C = N*(Z+s*A-D)
    assert G == C-N*Z-A*N+2*s*D-F0-alpha+s*beta
    Q = -N*Z-A*N+2*s*D-F0-M-N*J
    U = beta+2*D-2*s*(A+J)
    assert min(C, G, G+Q, U, beta) > 0
    Rk, Bk = elliptic(dim, k)
    if mode == "far":
        return min(C, G, G+Q)/(16*Bk), 1-(c-G-16*Rk)/(16*Bk)
    assert c-G == 16*(Rk+(k == 7)*Bk)
    if mode == "near":
        return min(C, G, G+Q)/(16*Bk)
    if dim != 4:
        pivot = F(k-2, k)
        cost = max(F(4, 3), k/(4*pivot*(1+pivot)))
        if (dim, k) in [(8, 11), (9, 12)]:
            cost = triangle_cost(s, k)
        return min(C, G, G+Q)/(16*Bk*cost)
    assert Q > 0
    if k == 8:
        assert min(C, G) > 16*k//2*Bk
    assert Rk+Bk == {7: 249278464, 8: 1600905216}[k]
    for label, row in (
        ("c alpha beta", [c, alpha, beta]),
        ("red kernel and blue kernel", red+[blue]),
        ("A D F0", [A, D, F0]),
        ("u-Z v-Z minors", [u-Z, v-Z]+minors),
        ("C G Q U", [C, G, Q, U]),
        ("red blue total", [Rk, Bk, Rk+Bk]),
    ):
        assert all(int(i) == i for i in row)
        print(k, label, *map(int, row))


def triangle_cost(s, k):
    # Compare the cubic inclusion-exclusion bound to 4k/15 * m(1-m^2).
    lam = F(1, s+1)
    cost = F(4*k, 15)
    for e in (F(0), F(1, 7)):
        third = (e*e+4*lam*e+3*lam*lam)/(1-lam*lam)
        bound = k-comb(k, 2)*(e-lam)+comb(k, 3)*third
        assert bound < 4*cost*(1-2*e)*(1-e)
    assert 8*cost < comb(k, 3)/(1-lam*lam)
    assert min(cost*x*(1-x*x) for x in (F(1, 2), F(5, 7))) > 1
    return cost/2


def single_switch(d, k):
    # The red star has zero quadratic values on the new basis vectors.
    star = 1
    for m in range(k//2):
        G = -(2**(d-m))*(1, 1, -1, -1)[m % 4]
        bit = m % 2
        U = (4**(d-m)+(-1)**bit*G)//2
        V = (4**(d-m)//2+(-1)**bit*bit*G)//2
        if 2*m+1 == k-1:
            star *= U
            break
        star *= (U-(bit == 0))*V
    ratio = F(star, elliptic(d, k)[1])
    near = certify(d, k, "near")
    far, loss = certify(d, k, "far")
    edge = F(1, 35 if k == 8 else 22)
    m0 = 1-2*edge
    assert 0 < loss < far*min(F(3, 4), 2*m0*(1-m0*m0))
    rhs = k*(1-ratio*(1-(k-1)*(edge+F(1, 2**d-1))))
    assert near*8*m0*(1-edge) > rhs
    print("d k star ratio, near and far times 1000 floored, loss", d, k, ratio,
          int(1000*near), int(1000*far), loss)


if __name__ == "__main__":
    for order in (7, 8):
        certify(4, order)
    total = 0
    for dim, low in enumerate((8, 9, 10, 11, 12, 15, 18, 21, 25, 29), 5):
        high = 2*dim+(0, 2, 1, 0)[dim % 4]
        bounds = [certify(dim, k) for k in range(low, high+1)]
        assert min(bounds) > 1
        total += len(bounds)
        print("d =", dim, "orders", low, "to", high, "minimum ratio x1000, floored:",
              int(min(bounds)*1000))
    print("Further certificates:", total)
    for dim, order in ((6, 8), (7, 8), (7, 9)):
        single_switch(dim, order)
