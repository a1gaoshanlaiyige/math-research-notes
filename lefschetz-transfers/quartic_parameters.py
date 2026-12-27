"""Query the four-prime certificates and generate the extremal integer family.

Examples:
    python3 quartic_parameters.py 2 3 6 7 10 17 7/2
    python3 quartic_parameters.py --bound 5005
    python3 quartic_parameters.py --bound 50 --list
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from math import gcd

from sympy import primerange

from check_zheng import EXPECTED, PRIMES, accepted, simple_part

P = 5005
BASE = (2, 3, 7, 8, 11, 12, 157)


def certificate(t):
    """A successful test is sufficient. A failed test gives no obstruction."""
    t = Fraction(t)
    if t in (0, 1):
        raise ValueError("0 and 1 are singular parameters")
    a, b = t.numerator, t.denominator
    found = {}
    for p in PRIMES:
        if b % p:
            u = a*pow(b, -1, p) % p
            if (p, u) in EXPECTED:
                found[p] = (u, EXPECTED[p, u][1])
    ok = len({sq for _, sq in found.values()}) >= 2
    integer = rational = False
    if ok:
        r = simple_part(a)*simple_part(b)*simple_part(a-b)
        integer = b == 1 and a >= 2 and r >= a
        rational = r > 2*max(abs(a), b)**2
    return found, ok, integer, rational


@lru_cache(maxsize=2880)
def multiplier(u):
    if gcd(u, P) != 1:
        raise ValueError("unit modulo 5005 required")
    return next(k for k in range(1, 7) if accepted((1+k*u) % p for p in PRIMES))


def extremal(n):
    out = [t for t in BASE if t <= n]
    for p in primerange(14, n):
        t = 1+multiplier(int(p % P))*int(p)
        if t <= n:
            out.append(t)
    return sorted(out)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("parameters", type=Fraction, nargs="*")
    parser.add_argument("--bound", type=int, help="compute M(N) from zheng-products.md")
    parser.add_argument("--list", action="store_true", help="print the selected parameters")
    args = parser.parse_args()
    if not args.parameters and args.bound is None:
        parser.error("give a parameter or --bound N")
    if args.list and args.bound is None:
        parser.error("--list requires --bound")
    for t in args.parameters:
        if t in (0, 1):
            print(f"{t}: singular")
            continue
        found, ok, in_i, in_j = certificate(t)
        print(f"{t}: p -> (residue, class) {found}")
        if ok:
            print(f"  Picard rank 1. I={in_i}, J={in_j} (J uses the infinity spectrum).")
        else:
            print("  Inconclusive.")
    if args.bound is not None:
        if args.bound < 2:
            parser.error("bound must be at least 2")
        ts = extremal(args.bound)
        print(f"M({args.bound}) = {len(ts)}")
        if args.list:
            print(*ts)


if __name__ == "__main__":
    main()
