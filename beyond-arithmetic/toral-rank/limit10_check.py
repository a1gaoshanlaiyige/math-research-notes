"""Rational endpoint checks for LIMIT10.md."""
from fractions import Fraction as F
from math import factorial
from limit_check import check


def exp_lower(a):
    # Every omitted term is positive.
    return sum(F(a**j, factorial(j)) for j in range(161))


def verify():
    n = 10**10
    eta, eps = F('0.000004'), F('0.00000001')
    q, z = F('0.38')*n, F('0.02376')
    cap, base = F('16.5'), F('0.998')
    upper = F('8.0003')
    for c in range(4):
        # Replace 2^(c-n) by 2^-100.
        check((c+1)*2**c*(1+eta)+F(c*(c+3), 2**100) < 33)
    check(exp_lower(49) > 15*n*n)
    check(cap**2*49/(2*n) < F('0.00083')**2)
    check(F(49, 2*n) < F('0.00005')**2)
    check(8+F(6, n)+F('0.0002')+(1+eta)/n < upper)
    check((2-F('0.0015'))/(2+F('0.0015')) > base)
    check((16000-upper)/(16000+upper) > base)
    check(2*(F('0.1')-F(10, n))**2 > F(1, 60))
    check(F(30*n**2*factorial(6)*60**6, n**6) < base*eps)
    check((3+3*cap+F('1.2')*(1+F('0.00083')*n))/(4*n) < F('0.00026'))
    check(cap/n < F('0.000000002'))
    check(F(4, 3)*(1+F('0.00083')*n)+33 < F('0.002')*n)
    check(z*base > F('0.023'))

    for low, tau, g, moment, gamma, power, log_cap in (
        (True, F('0.0435'), 7, F('0.511'), F('0.0020134'), F('7.2'), 28),
        (False, F('0.0457'), 13, F('0.539'), F('0.002009'), F('7.6'), 53),
    ):
        A = (2*n if low else 15*n*n)/F('0.023')
        check(A < exp_lower(log_cap) and A < power**(2*g))
        delta = F('0.0001')-1/(2*q)
        check(delta > 0 and log_cap/(2*q) < delta**2)
        j = 2*g-1
        check(power**2*(j**2+j**4)/(4*q) < (moment-F(1, 2))**2)
        ratios = [2*(1-F(4, n))*(1-eps-F('22.4')*(z+eps))/464,
                  2*(1-eps)*(1-tau-F(10, n))/950,
                  4*tau*z*F('0.4999')**2/moment]
        check(min(ratios) > gamma)
        if low:
            x = F('0.0015')
            bound = F('0.75')-F('0.375')*x-F('0.00026')
            check(gamma/2 > eta)
            gap = gamma*bound-x-eta/2*(4+2*x+F(4, 10**9)+F(2, n))
        else:
            x = 16000
            bound = (x-2-F('0.002'))/4
            check(gamma/4 > eta/2)
            gap = gamma*bound-upper-eta/2*(x+upper)
        check(2*bound >= 1 and gap > 0)
        print('low' if low else 'high', 'coefficient slack', min(ratios)-gamma,
              'endpoint slack', gap)


if __name__ == '__main__':
    verify()
    print('Finite bounds verified.')
