"""PD10. Jordan estimates, exact moment combinations and uniform constants."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial


def jordan():
    for length in range(1, 9):
        for blocks in combinations_with_replacement(range(1, 7), length):
            excess = sum(max(0, j-4) for j in blocks)
            assert sum(blocks) <= 4*length + excess
            if excess <= 2:
                assert sum(blocks) <= 4*length + 2
    for p in range(1, 80):
        b = 1 + Q(1, 10**6)
        for index in reversed(range(p, p+5)):
            b = 4*b + Q(2, 2**index)
        assert b == 4**5*(1+Q(1, 10**6)) + Q(62, 2**p)
        assert b <= (1025 if p >= 6 else 1056)


def moments():
    # Test the claimed identities on each basis vector, including the
    # two slack coordinates for the last two inequalities of (7).
    for col in range(16):
        t, u, v, x, w, y, z, g, h6, f2, f3, f4, f5, loss, slack, offset = (
            Q(j == col) for j in range(16))
        a = t+x+y+g+h6+f2  # n-1+2^-p
        m = u+w+z+g+f3
        s = 2*(u+x)+f5
        ell = t+v+w+y+f4
        h = 2*m+s
        J = v/2+2*w+3*y+4*g+5*h6/2+3*z/2+loss  # t+1-A
        b = 2*(f2+f3+f4)+f5+slack
        n = a+offset
        assert h-4*u == 2*(w+z+g+x)+2*f3+f5
        assert h-4*u <= 2*n+4*(J-t)/3+b
        assert ell <= t+2*J+b/2
        assert 3*(y+g+h6) <= J+h6/2
        assert Q(21, 5)*t >= 3*a-3*s/2-3*f2-Q(6, 5)*(J-t)


def exp_above(x, target):
    assert sum(Q(x**n, factorial(n)) for n in range(50)) > target


def constants():
    C = 10**5
    eps = Q(1, 10**6)
    assert Q(1, 50*C) <= eps
    assert 10*6+8 <= 12*6
    assert 2+Q(4, 18)+(Q(1, 3)+Q(1, 6))*1056 <= 540
    assert 540+48//6 == 548
    assert Q(400*C-12, 400*C+12) > Q(".99")
    assert Q(".99")/12*(1-Q(548, 400*C)) > Q(".082")
    assert Q(24, 400)+Q(1, 50)*(1+Q(12, 400*C)) < Q(".081")
    n = 36*C
    exp_above(18, 6*n)
    assert 514**2*Q(18, 2*n) < Q(".82")**2
    assert 3-Q(3, n)-Q(3, 36*C)-Q(3*1025, 2*n)-Q(6, 5)*(Q(1, n)+Q(".82")) > 2
    assert Q(10, 21) > Q(".47") and Q(".47")/12-Q(1, n) >= Q(1, 26)
    assert Q(36*C-1, 36*C+1) > Q(".99")
    assert 4*Q(".99")/26 > Q(1, 9)+Q(13, 1000)
    n = 10**5
    assert Q(4, 6*31752) > 12*eps
    exp_above(15, 13*n)
    assert 4*Q(15, 2*n) < Q(".02")**2
    assert 2+2*n+2*(Q("3.04")*n+3) < 9*n
    assert (2*(1+eps))**2*Q(15, 2*n) < Q(".018")**2
    assert (Q("5.92")-Q(36, n))/32-Q(18, n)-Q(".018") > 8*Q(".02")
    assert Q(1, 600)-Q(1, n) >= Q(1, 610)
    assert Q(4, 610) > 9*eps


def stronger():
    # Bounds after applying the quintic and residue arguments.
    G = 94291
    assert G >= 6*Q(244024, 17)+26*314
    assert 1+Q(6, 64)+Q(7, 10**6) < Q(6, 5)
    H = 2*10**6
    assert Q(540)+Q(68, 6) <= 552
    assert (H-Q("9.2"))/(H+Q("9.2")) > Q(".99")
    assert Q(".99")/G*(1-Q(552, H)) > Q("10.49e-6")
    assert Q("18.4")/H+Q("1e-6")*(1+Q("9.2")/H) < Q("10.21e-6")
    n = 400000
    exp_above(Q("8.46"), Q(6*n, 513))
    assert 513**2*Q("8.46")/(2*n) < Q("1.67")**2
    assert 3-Q(3, n)-Q("7.5e-6")-Q(3*1025, 2*n)-Q(6, 5)*(Q(1, n)+Q("1.67")) > Q("0.247")*4
    assert 4*(Q(".247")-Q(17, n))*Q(".99")/G > Q("1e-5")+13*Q("2e-8")
    assert Q(4, 314) > 12*10**5*Q("1e-8")
    assert 4*(Q(".02")-Q(17, 10**5))/G > 9*Q("1e-8")


if __name__ == "__main__":
    jordan()
    moments()
    constants()
    stronger()
    print("Jordan bounds, PD10 moment inequalities and all three margins passed")
