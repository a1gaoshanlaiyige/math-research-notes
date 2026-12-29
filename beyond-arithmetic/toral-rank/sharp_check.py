"""Rational checks for SHARP.md. Only Python's standard library is needed."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, factorial

from limit10_check import exp_lower
from limit_check import linear
from twostep_check import pair_bounds, supported_bounds


def check(ok, message='inequality'):
    if not ok:
        raise ArithmeticError(message)


ETA = F(4, 10**6)
C4 = F(17274, 91)
B = F('22.4')
BRANCHES = [(3, 2), (2, F(8, 3)), (1, 4), (0, F(64, 15))]


def prefix():
    # Each affine comparison holds at k=t and for its slope in k.
    for d in (2, 4):
        for t in range(1, d+1):
            limit = t*(d-t)
            for u in combinations_with_replacement(range(limit+1), t):
                if sum(u) > limit:
                    continue
                if d == 2:
                    i, c, a, loss = t, 1, F(8, 3), 2
                else:
                    i, branch = ((1, 0) if t == 1 else
                                 (2, 1) if t == 2 and u[1] <= 2 else
                                 (1, 2) if t == 2 else
                                 (2, 2) if t == 3 else (4, 3))
                    c, a = BRANCHES[branch]
                    loss = 10
                factor = F(2**i, 2**i-1)
                check(u[i-1] <= c and t*factor <= a)
                check(factor*(t*t+limit-sum(u)-1) <= a*(t-1)+loss)
    triple, penalty = pair_bounds()
    check(triple*F(8, 9) < 413 and penalty < B)
    check(sum(supported_bounds()) == C4 and C4*F(64, 15) < 810)


def paired_moment(g):
    """Pair 2g groups of four labelled slots, forbidding within-group pairs."""
    states = {0: 1}
    for _ in range(2*g):
        nxt = {}
        for i, count in states.items():
            for j in range(min(i, 4)+1):
                a = i+4-2*j
                ways = comb(4, j)*comb(i, j)*factorial(j)
                nxt[a] = nxt.get(a, 0)+ways*count
        states = nxt
    return F(states[0], 24**g)


def asymptotic():
    linear()
    gamma, z = F('.002343'), F('.023')
    check(min(2*(1-B*z)/413, 2*z/(1+810*z)) > gamma)
    check(1/(1-2*gamma) < F('1.01'))
    # The smaller endpoint advantage for the two low-side pieces.
    x = F('.001745')
    p = F(3, 4)-3*x/8
    check(gamma/(2-gamma) > 3*gamma/(8-3*gamma)
          > 2*(gamma*p-x)/(4+2*x-2*gamma*p) > ETA)
    a, b = gamma/2, -gamma-16
    c, d = 1-gamma/2, 8+gamma
    check(a*d-b*c > 0 and (a*13800+b)/(c*13800+d) > ETA)


def preliminaries():
    # The high-side ratio forces n > 3,900,000 in a counterexample.
    check(8*1750+12 < 14250)
    check(2+F(2, 1750)+(1+ETA)*(F(1, 2)+F(1, 82)+F(1, 1750)) < F('2.52'))
    n = 3900000
    check(2*(n+1)*F('5.04')**2 < (14250-4)**2)
    check(15*n*n < exp_lower(F(34)))
    check(F(34, 2*n) < F('.0021')**2)
    check(8+F(6, n)+F('.0084')+(1+ETA)/n < F('8.01'))
    n = 5000
    for c in range(4):
        check((c+1)*2**c*(1+ETA)+F(c*(c+3), 2**100) < F('1.001')*(c+1)*2**c)
    check(F(n, 100) > 31 and 2*(F('.07')-F(10, n))**2 > F('.009'))
    check(30*n*n*10**6 < exp_lower(F('.009')*n))
    check(F('.009') > F(2, n))
    for a, b in [(2, F('.0017')), (14250, F('8.01'))]:
        check((a-b)/(a+b)-F(1, 10**6) > F('.998'))


# n, endpoint, rho, d, z, g, log and root bounds, r_*, t_*, L0, L1.
ROWS = (
    (5000, '.0015', '.001519', '.125', '.0252', 3, '12.2', '7.64', '.4458', '1.625', '.744', '.730'),
    (40000, '.0016', '.001619', '.085', '.024', 4, '14.4', '6', '.4791', '1.081', '.747', '.742'),
    (100000, '.00164', '.001659', '.072', '.0238', 4, '15.3', '6.73', '.4864', '.911', '.748', '.744'),
    (10**6, '.00168', '.001699', '.056', '.0234', 4, '17.6', '9', '.4953', '.673', '.748', '.747'),
    (10**7, '.00170', '.001719', '.048', '.023', 5, '19.9', '7.31', '.4983', '.572', '.749', '.748'),
    (3900000, '14250', '.0005642', '.020', '.0233', 7, '30.9', '9.07', '.4968', '.785', '.2495', '.2495'),
)


def verify_row(row):
    n, x, rho, d, z, g, u, v, r, t, a, b = row
    x, rho, d, z, u, v, r, t, a, b = map(F, (x, rho, d, z, u, v, r, t, a, b))
    if x > 1:
        L = [a, b, a, a]
        A = 150001
        ratio = F('8.01')/x
        check(ratio+ETA*(1+ratio)/2 < rho and 4*max(L) < 1-26/x)
    else:
        L = [a, b, F('.69'), F('.60')]
        A = F('1.001')
        check(1+x/2 <= A and (F('9.2')+x)/2 < 6)
        check(x+ETA*(F('9.2')+x)/2 < rho)
        for c in range(4):
            mass = F('1.001')*(c+1)*2**c/2
            cap = (3-F(21, 5*n)-3*x/2-3*mass/n-4*L[c])*F(5, 6)
            check(cap > 0 and 6*n/mass < exp_lower(min(F(20), 2*n*(cap/mass)**2)),
                  ('column', n, c))
    q = F('.42')*n
    check(A*n/z < min(exp_lower(u), v**(2*g)), ('log or root', n))
    delta = F(1, 2)-r-1/(2*q)
    check(delta > 0 and delta**2 > u/(2*q))
    # Isolate the quartic moment after paying for the quadratic component.
    room = t-F(1, 2)-delta
    check(room > 0 and (room**2*4*q/v**2)**g > paired_moment(g), ('moment', n))
    base = F('.998')
    ratios = [2*base*(L[c]-d-F(10, n))/(C4*j) for c, j in BRANCHES]
    ratios.append(2*(base-B*(z+F(1, 10**6)))*(L[1]-F(2, n))/413)
    ratios.append(4*d*z*r*r/t)
    gap = min(ratios)-rho
    check(gap > 0, ('margin', n))
    print('n >=', n, 'minimum margin in billionths', gap*10**9//1)


def large():
    n, z, eps = 10**10, F('.02305'), F(1, 10**8)
    check(F('.998')*z > F('.023'))
    for low, tau, t, gamma, g, u, v in (
        (True, F('.0525'), F('.511'), F('.002337'), 7, 28, F('7.2')),
        (False, F('.055'), F('.539'), F('.002332'), 13, 53, F('7.6')),
    ):
        q = F('.38')*n
        w = (2*n if low else 15*n*n)/F('.023')
        check(w < min(exp_lower(F(u)), v**(2*g)))
        delta = F('.0001')-1/(2*q)
        check(delta > 0 and delta**2 > F(u)/(2*q))
        j = 2*g-1
        check((t-F(1, 2))**2 > v*v*(j*j+j**4)/(4*q))
        check(2*(1-F(2, n))*(1-eps-B*(z+eps))/413 > gamma)
        check(2*(1-eps)*(1-tau-F(10, n))/810 > gamma)
        check(4*tau*z*F('.4999')**2/t > gamma)
        if low:
            x = F('.00174')
            check((2-x)/(2+x) > F('.998') and 1+x/2 < 2)
            bound = F('.75')-3*x/8-F('.00026')
            check(gamma/2 > ETA and gamma*bound > x+ETA/2*(4+2*x+F(4, 10**9)+F(2, n)))
        else:
            x, E = 13800, F('8.0003')
            check((x-E)/(x+E) > F('.998'))
            bound = (x-2-F('.002'))/4
            check(gamma/4 > ETA/2 and gamma*bound > E+ETA/2*(x+E))
        check(2*bound > 1)


if __name__ == '__main__':
    prefix()
    asymptotic()
    preliminaries()
    for parameters in ROWS:
        verify_row(parameters)
    large()
    print('SHARP rational checks passed.')
