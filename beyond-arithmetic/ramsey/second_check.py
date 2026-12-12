"""Integer and rational checks for SECOND.md. Run with Python 3.8+."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

if not __debug__:
    raise SystemExit("Run without -O to keep verification enabled.")


def pairing(x, y):
    return bin(((((x >> 3) & y) ^ ((y >> 3) & x))) & 7).count("1") % 2


V = range(64)
H = [[(-1)**pairing(x, y) for y in V] for x in V]


def geometric(d, n):
    """Count Gram patterns by choosing one vector at a time."""
    N = 4**d
    counts = [1] + [0]*d
    for _ in range(n):
        new = [0]*(d+1)
        for j, count in enumerate(counts):
            new[j] += count * 2**j
            if j < d:
                new[j+1] += count * (N // 2**j - 2**j)
        counts = new
    # Schur complement of each pair removes two dimensions. For each
    # subsequent vector the component in this pair is prescribed.
    ones = prod((4**(d-i)-1) * (4**(d-i)//2) for i in range(n//2))
    if n % 2:
        ones *= 4**(d-n//2)
    return sum(counts), ones


def red_count(d, n):
    """The rank formula from NOTE, scaled by N**n."""
    rows = [1] + [0]*(d-1)
    for _ in range(n):
        nxt = [0]*d
        for j, count in enumerate(rows):
            nxt[j] += count*2**j
            if j+1 < d:
                nxt[j+1] += count*(2**(d-1)-2**j)
        rows = nxt
    return sum(count*prod(2**i + 1 for i in range(d-j+1, d+1))
               for j, count in enumerate(rows))


def general():
    for d in range(3, 21):
        s, N = 2**d, 4**d
        for k in (4, 5):
            red, blue = geometric(d, k-1)
            first = comb(k, 2) * geometric(d, k-2)[0]
            beta = F(comb(k, 2)*(red-blue)-first, N-1)
            alpha = first - beta
            if k == 4:
                assert (alpha, beta) == (3*N**2, 3*N)
                A, D, E, G, L = N//4, N//2, 0, 0, -N//2
                goal = -s*(s*s-15*s+12)//4
                assert (goal > 0) == (d == 3)
            else:
                assert (alpha, beta) == (5*N*N*(N+3)//4, 5*N*N)
                A, D = N*N//32 + N//4, N*N//16
                E, G, L = D, 4*D, -N*N//8 - N*s//4
                goal = -5*s*s*(s**3-11*s*s+44*s-40)//32
                assert goal < 0
            assert D-s*A < L
            assert (F(alpha-s*beta, N) + comb(k, 4) *
                    (D-s*A + F(A*N-2*E*s+G, N))) == goal
            observed = red_count(d, k-1) + blue_counts(d)[k-1]
            assert observed == F(red+blue + N*goal, 2**(k-1))
            if d == 3:
                minimum = F(red+blue + N*min(0, goal), 2**(k-1))
                assert minimum == {4: 8576, 5: 35776}[k]
    print("Quadratic coefficients and endpoints checked for 3 <= d <= 20.")


def red_moments():
    counts = [64, 2016, 5040, 1080]
    mobius = [-512, 16, -2, 1]
    incidences = [[1, 63, 315, 135], [0, 1, 15, 15],
                  [0, 0, 1, 3], [0, 0, 0, 1]]
    assert all(sum(x*y for x, y in zip(row, mobius)) == 1
               for row in incidences)
    c = [F(counts[i]*mobius[i]*2**(6*i), 64*32) for i in range(4)]
    assert c == [-16, 1008, -20160, 138240]
    b = [15, 14, 15, 15]
    f = [16, 17, 16, 15]
    assert sum(c)+15120 == 134192
    assert sum(c[i]*b[i]*F(64-2**i, 63*2**i) for i in range(4))+3360 == 168464
    assert sum(c[i]*b[i]*F(2**i-1, 63*2**i) for i in range(4))-3360 == 21952
    def pi(i, j):
        return prod(F(2**i - 2**l, 2**(6-l)-2**l) for l in range(j))
    a = [sum(c[i]*f[i]*pi(i, j)/8**i for i in range(j, 4))
         for j in range(4)]
    assert a == [896, 244, 74, 30]
    assert 168464 - 21952*8 - 1024 == -8176
    assert 364*64-3960*8+9600-932*64+1024 == -57408
    assert 134192-8176-57408 == 68608
    return [int(x) for x in a]


def check_blocks():
    weights = red_moments()
    sums = [[0]*64 for _ in range(2)]
    # All nonzero frequencies are equivalent under a symplectic basis change.
    # Here we compare both representatives entry by entry.
    for a, b in product(V, repeat=2):
        orth = H[a][b] == 1
        kernels = []
        for r in V:
            sign = H[a][r]
            valid = orth and H[b][r] == sign
            c4 = int(valid)
            c5 = 0
            c6_twice = 0
            if valid:
                # Count possible fifth labels from their three constraints.
                c5 = sum(H[a][m] == H[r][m] == H[r ^ b][m] == sign
                         for m in V)
                span = {0, a, b, a ^ b}
                j = (len(span).bit_length()-1) + (r not in span)
                assert c5 == (0 if sign < 0 and a == b else 64 >> j)
                if sign > 0:
                    c6_twice = 2*weights[j]
                elif c5:
                    assert c5 == 8
                    c6_twice = 9
            sums[0][a] += sign*c4
            sums[1][a] += sign*c5
            kernels.append((c4, c5, c6_twice))
        for eta in (0, 1):
            actual = [sum(H[eta][r]*kernels[r][i] for r in V) for i in range(3)]
            if not eta:
                u = (a == b)+(a == 0)+(b == 0)
                v = int(a == b == 0)
                expect = [32*(orth+(a == b)),
                          288*orth+256*u+1024*v,
                          2*(728*orth+1980*u+9600*v)]
            elif H[eta][a] < 0 or H[eta][b] < 0:
                expect = [0, 0, 0]
            else:
                shift = int(a ^ b == eta)
                correction = ((a == 0 and b == eta)+(a == eta and b == 0)
                              + 2*(a == b == eta))
                if a <= 1 and b <= 1:
                    entry = 652 if a == b == 0 else 2708
                elif min(a, b) < 2:
                    entry = 340 if min(a, b) == 0 else 584
                else:
                    entry = 176*orth+164*(a == b)+552*shift
                expect = [32*shift, 32*orth+256*(shift+correction), 2*entry]
            assert actual == expect, (eta, a, b, actual, expect)
    assert [6*x for x in sums[0]] == [12480] + [192]*63
    assert [10*x for x in sums[1]] == [363520] + [20480]*63
    a, b, c, d, e, f = 2476, 2708, 340, 3508, 584, F(398, 3)
    det = a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d)
    assert [a, a*d-b*b, det] == [2476, 1352544, 4859008]
    print("Moment coefficients and all entries of six representative blocks checked.")


def blue_extension():
    # Test the induced graph of the extension of a blue 4-tuple.
    triangle = [1, 8, 11]
    possible = [x for x in V if all(H[x][y] < 0 for y in triangle)]
    assert len(possible) == 8
    minima = [min(sum(H[x][y] < 0 for x, y in product(sub, repeat=2))
                  for sub in combinations(possible, j)) for j in range(9)]
    assert all(m >= 2*j-4 for j, m in enumerate(minima))
    print("Ordered blue edges in the 8-point graph, minima by size:", minima)


def blue_counts(d):
    counts = [1]
    for m in range(d):
        r, b = d-m, (m+1) % 2
        g = -2**r * (1, -1, -1, 1)[m % 4]
        u = (4**r + (-1)**b*g)//2
        v = (4**r//2 + (-1)**b*b*g)//2
        prev = counts[-1]
        counts.extend([prev*u, prev*(u-int(b == 0))*v])
    counts.append(counts[-1] * (d % 2))
    return counts


def threshold():
    for d in range(1, 41):
        sign_sum = sum(comb(2*d, j)*(-1)**(j+comb(j, 2))
                       for j in range(2*d+1))
        assert sign_sum == 2**d*(1, -1, -1, 1)[d % 4]
        n = 2*d-1
        if sign_sum < 0:
            n += 1 + (2*d+comb(2*d, 2)) % 2
        assert n + 2 == 2*d + (1, 3, 2, 1)[d % 4]
        counts = blue_counts(d)
        assert all(v > 0 for v in counts[:n+1])
        assert not any(counts[n+1:])
    print("Sign sums and final blue clique thresholds checked for 1 <= d <= 40.")


def direct_quadratic():
    def q(x):
        return (bin(x & (x >> 3)).count('1') ^ x ^ (x >> 3)) & 1
    def count(left, candidates, sign):
        if left == 1:
            return len(candidates)
        return sum(count(left-1, [y for y in candidates if H[x][y] == sign], sign)
                   for x in candidates)
    for n in range(1, 7):
        red = count(n, [x for x in V if q(x) == 0], 1)
        blue = count(n, [x for x in V if q(x) == 1], -1)
        assert red == red_count(3, n) == 45*4**n-108*2**n+64
        assert blue == blue_counts(3)[n] == [36, 720, 7200, 25920, 25920, 0][n-1]
        print("k =", n+1, "quadratic red, blue, total =", red, blue, red+blue)
    assert sum(comb(6, j)*(-1)**(j+comb(j, 2)) for j in range(7)) == 8


if __name__ == "__main__":
    general()
    threshold()
    check_blocks()
    blue_extension()
    direct_quadratic()
