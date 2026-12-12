"""Rational interval checks for the exponents in POWER, WEIGHTED and AMPLIFICATION."""
from fractions import Fraction as Q


def log_bounds(x, terms=32):
    # log x = 2 atanh((x-1)/(x+1)); x will lie in [1/3,2].
    u = (x-1)/(x+1)
    assert abs(u) <= Q(1, 2)
    mid = 2*sum(u**(2*i+1)/(2*i+1) for i in range(terms))
    err = 2*abs(u)**(2*terms+1)/((2*terms+1)*(1-u*u))
    return mid-err, mid+err


def entropy(x):
    a, b = log_bounds(x)
    c, d = log_bounds(1-x)
    return -x*b-(1-x)*d, -x*a-(1-x)*c


def sign_test(x):
    w = (1-x)/x
    return 2*w**5-6*w**3+3*w*w-2*w-1


def run():
    lo, hi = Q("0.3839423653"), Q("0.3839423655")
    assert sign_test(lo) > 0 > sign_test(hi)
    a, b = log_bounds(Q(2))
    assert entropy(lo)[0]/(3*b) > Q("0.32025962")
    assert entropy(hi)[1]/(3*a) < Q("0.32025963")
    assert entropy(lo)[0]/(2*b) > Q("0.48038943")
    assert entropy(hi)[1]/(2*a) < Q("0.48038944")
    t, c = Q("0.3838"), Q("1.444")
    assert sign_test(t) > 0 and c*a > 1
    lower = 1-c*(b-entropy(t)[0])
    assert lower > Q("0.96064")
    assert lower > 3*Q("0.3201") and lower > 2*Q("0.4801")
    assert -24*log_bounds(Q(3, 4))[1] > 6
    t = Q("0.4065")
    low, high = entropy(t)
    assert Q("0.97462608") < low/b < high/a < Q("0.97462609")
    assert Q("0.97460313") < 1-c*(b-low) < 1-c*(a-high) < Q("0.97460314")
    assert 1-c*(b-low) > Q("0.9745") > Q("0.974")
    print("Root, entropy and strict exponent margins verified with rational intervals")


if __name__ == "__main__":
    run()
