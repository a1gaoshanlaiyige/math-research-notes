"""Exact polynomial sign certificates and independent counts for HIGHER.md."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Please run without -O.")


def weights7(s, L):
    N, l = s*s, L[3]
    a = [x/4-F(s, 2) for x in L]
    k = [x/2-F(s, 4) for x in L]
    J = [(x-s)/2 for x in L]
    E = [(x*x-s*x+2*N)/8 for x in L]
    H = [(x/2-F(s, 2))*(x-F(s, 2))+F(3*N, 4) for x in L]
    for i in range(4):
        assert H[i] == a[i]*(J[i]+L[i]/2)+F(3*N, 4)+L[i]*k[i]/2
        assert H[i+1] == a[i]*J[i]+F(3*N, 4)
    r5 = [x-y for x, y in zip(H, E)]
    X = [(L[i]-2**i)*r5[i+1]+2**i*r5[i] for i in range(4)]
    Y = [-a[i]*E[i]-N*k[i]/2 for i in range(4)]
    p = (L[4]-F(s, 4))/2
    q = p*p/2-L[4]/8+s*L[4]/32
    xb = l*(p*(l/2-1)-q)
    yb = -p*(l*l/8-l/2+s*l/16)
    return X, Y, xb, yb


def data(s, order=6):
    """Return all polynomials needed for the common spectral certificate."""
    N = s*s
    L = [F(N, 2**i) for i in range(5)]
    l = L[3]
    R = [x*(x-s) for x in L[:4]]
    rho = 0
    if order == 6:
        red = [18*x+16*N for x in R]
        blue = 18*l*l-s*l
        red2 = [28*r+16*N for r in R]
        blue2 = 28*l*l-6*s*l
        red0, blue0 = [2*x for x in R], 2*l*l-s*l
    else:
        assert order == 7
        X, Y, xb, yb = weights7(s, L)
        if s == 32:
            h = L[3]*s/8
            Y[3] -= 8*h
            X[3] += 24*h/5
            X[2] += 2*h*(L[2]-4)/5
            rho = 2*h*(L[2]-4)
        red = [5*x+2*y for x, y in zip(X, Y)]
        blue = 5*xb+2*yb
        red2 = [10*x+12*y for x, y in zip(X, Y)]
        blue2 = 10*xb+12*yb
        red0, blue0 = [x+2*y for x, y in zip(X, Y)], xb+2*yb
    f = [2**i*(red[i]-red[i+1]) for i in range(3)]
    p = [f[i]+L[i]*(red[i+1]+(blue if i == 2 else 0)) for i in range(3)]
    g = f[2]+L[2]*(red[3]-blue)
    A = p[2]/2
    D = p[1]-p[2]
    F0 = p[0]-3*p[1]+2*p[2]
    Z = -s*A/2
    n = F(N, 2)-2
    u = f[1]-f[2]-L[2]*(red[3]+blue)
    v = f[1]-f[2]+L[2]*(red[3]+blue)-s*f[2]/2
    w = f[1]-f[2]+L[2]*(red[3]+blue)+(L[2]-2)*f[2]
    eps = (L[1]-2)*rho
    F0 -= eps
    u -= 2*rho
    v -= 2*rho
    w -= 2*rho
    a, b, c = f[0]-Z, p[1], n*f[1]
    d, e, h = p[1]+eps-Z, n*g, n*(w-Z)
    minors = (a, a*d-b*b, a*(d*h-e*e)-b*(b*h-c*e)+c*(b*e-c*d))
    counts = [1, 0, 0, 0]
    for j in range(3):
        counts = [counts[i]*2**i + (counts[i-1]*(L[i-1]-2**(i-1)) if i else 0)
                  for i in range(4)]
    B = (N-1)*L[1]*(L[2]-1)
    c0 = sum(x*m for x, m in zip(red0, counts))+blue0*B
    diag = red2[0]+3*(N-1)*red2[1]+(N-1)*(L[1]-2)*red2[2]
    total = sum(r*m for r, m in zip(red2, counts))-blue2*B
    c0 += eps*(N-1)/5
    total += 2*eps*(N-1)
    beta = (total-diag)/(N-1)
    alpha = diag-beta
    if order == 6:
        assert alpha == F(s**5*(28*s**3-101*s*s+584*s-380), 32)
        assert beta == F(-s**4*(11*s**3-204*s*s+404*s-592), 32)
    C = N*(Z+s*A-D-eps)
    delta = -N*Z-A*N-2*D*s-F0
    omega = 2*s*sum(x*m for x, m in zip(L, counts))
    if order == 7 and s == 32:
        omega = s*sum(m*(2**i*L[i]+(L[i]-2**i)*L[i+1])
                      for i, m in enumerate(counts))/8
    gain = C-N*Z-A*N+2*D*s-F0-alpha+s*beta
    signs = [A, D, F0, f[2], u-Z, v-Z, *minors, C, delta,
             C+2*s*(beta+2*D), 2*C+2*s*(beta+2*D-2*s*A)]
    return signs, gain, c0, delta, omega


def certificate():
    # All polynomials have degree <= 23, including both coefficient identities.
    # Each list contains values at consecutive integers, not sampled dimensions.
    rows = [data(s) for s in range(16, 32+24)]
    names = "A D F f2 u-Z v-Z M1 M2 M3 C delta T0 T1".split()
    for name, seq in list(zip(names, zip(*(r[0] for r in rows[:24])))) + [
            ("gain32", [r[1] for r in rows[16:]])]:
        assert len(seq) == 24
        left = []
        while seq:
            left.append(seq[0])
            seq = [b-a for a, b in zip(seq, seq[1:])]
        assert left[0] > 0 and min(left) >= 0, (name, left)
        print(name, "degree", max(i for i, x in enumerate(left) if x),
              "first value", left[0], "negative differences 0")
    _, gain, c0, delta, omega = rows[0]
    assert (gain, c0, delta, omega) == (-323420160, 6565724160, 1721434112, 2442002432)
    assert min(delta/4, omega) > -gain


def counts(d, order=6):
    """Enumerate extensions for elliptic red cliques by rank and blue by pairs."""
    s, N = 2**d, 4**d
    red = [1]+[0]*d
    for _ in range(order-1):
        new = [0]*(d+1)
        for i, value in enumerate(red):
            new[i] += 2**i*value
            if i < d:
                new[i+1] += ((N//2**i-s)//2-2**i)*value
        red = new
    b = (N+s)//2*(N//4+s//2)*(N//8+s//4-1)*(N//16)*(N//32-s//8)
    if order == 7:
        b *= N//64-s//8
    return sum(red), b


def direct_kernel():
    """Verify every orbit type in the two Fourier blocks at d=4."""
    N, s = 256, 16
    def sign(x, y):
        return (-1)**bin((((x >> 4) & y) ^ ((y >> 4) & x)) & 15).count("1")
    def kernel(a, b, r):
        if sign(a, b) < 0 or sign(a, r) != sign(b, r):
            return 0
        if sign(a, r) < 0:
            return 17920 if a != b else 0
        span = {0, a, b, a ^ b}
        j = (len(span).bit_length()-1)+(r not in span)
        x = N >> j
        return 18*x*(x-s)+16*N
    p = [67956736, 8007680, 2183168]
    for a in range(4):
        for b in range(N):
            entries = [kernel(a, b, r) for r in range(N)]
            dim = len({0, a, b, a ^ b}).bit_length()-1
            assert sum(entries) == (p[dim] if sign(a, b) > 0 else 0)
            if sign(a, 1) < 0 or sign(b, 1) < 0:
                val = 0
            elif max(a, b) <= 1:
                val = p[1] if a or b else 847872
            elif min(a, b) <= 1:
                val = 405504 if not min(a, b) else -110592
            else:
                val = 184320*(sign(a, b) > 0)+221184*(a == b)+1998848*(a ^ b == 1)
            assert sum(sign(1, r)*x for r, x in enumerate(entries)) == val
    print("Representative d=4 kernel entries checked.")


if __name__ == "__main__":
    certificate()
    direct_kernel()
    for d in range(4, 31):
        red, blue = counts(d)
        _, gain, c0, _, _ = data(2**d)
        assert 128*(red+blue) == c0-gain, (d, red, blue, c0-gain)
        if d <= 6:
            print("d =", d, "red, blue, total =", red, blue, red+blue)

    # Order seven, with the same list of signs and degree bound 29.
    rows7 = [data(s, 7) for s in range(64, 94)]
    for seq in list(zip(*(r[0] for r in rows7)))+[[r[1] for r in rows7]]:
        assert len(seq) == 30 and seq[0] > 0
        while seq:
            assert seq[0] >= 0
            seq = [b-a for a, b in zip(seq, seq[1:])]
    signs, gain, c0, delta, omega = data(32, 7)
    assert min(signs) > 0
    assert (gain, delta, omega) == (-124093169664, 2690364047360, 5067407097856)
    assert min(delta/9, omega) > -gain
    print("k=7, d=5, additional certificate checked.")
    for d in range(5, 31):
        red, blue = counts(d, 7)
        _, gain, c0, _, _ = data(2**d, 7)
        assert 16*(red+blue) == c0-gain
        if d == 6:
            print("k=7, d=6, red, blue, total =", red, blue, red+blue)
    print("Order seven: all 14 signs certified for integers s >= 64.")
