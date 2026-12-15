"""Finite prefix of two divisor-minimal sequences. Python 3.10+, standard library.

U records the first collision of distinct divisor-subset sums under divisibility.
V records the first representation of a single divisor by distinct other divisors.
All divisors are positive, including the number itself. These counts do not
estimate the asymptotic order of a reciprocal sum.
"""
from itertools import combinations
from math import isqrt


def require(ok, message):
    if not ok:
        raise ValueError(message)


def flags(divisors):
    """Bit j records whether sum j can be made from earlier divisors."""
    possible = 1
    collision = target = False
    for d in divisors:
        shifted = possible << d
        collision |= bool(possible & shifted)
        target |= bool((possible >> d) & 1)
        possible |= shifted
    return collision, target


def slow(divisors):
    """Enumerate every subset of size at least two as an independent check."""
    totals = set(divisors)
    allowed = set(divisors)
    collision = target = False
    for k in range(2, len(divisors) + 1):
        for part in combinations(divisors, k):
            s = sum(part)
            collision |= s in totals
            target |= s in allowed
            totals.add(s)
    return collision, target


def prefix(bound):
    divisors = [[] for _ in range(bound + 1)]
    for d in range(1, bound + 1):
        for n in range(d, bound + 1, d):
            divisors[n].append(d)
    collisions, targets, u, v = set(), set(), set(), set()
    for n in range(1, bound + 1):
        ds = divisors[n]
        hit, target = flags(ds)
        if n <= 1000 and len(ds) <= 15:
            require((hit, target) == slow(ds), f"Subset mismatch at {n}")
        if hit:
            if collisions.isdisjoint(ds[:-1]):
                u.add(n)
            collisions.add(n)
        if target:
            if targets.isdisjoint(ds[:-1]):
                v.add(n)
            targets.add(n)
    require(targets <= collisions, "A target must also be a collision")
    return u, v


def odd_squarefree(n):
    return n % 2 == 1 and all(n % (d * d) for d in range(3, isqrt(n) + 1, 2))


def main():
    u, v = prefix(20000)
    require((len(u), len(v), len(u & v)) == (807, 679, 531), "Prefix counts")
    require(45 in u & v and 63 in u - v and 891 in v - u, "Examples")
    require(min(u - v) == 63 and min(v - u) == 891, "First differences")
    for name, seq in (("U", u), ("V", v), ("both", u & v), ("U only", u - v), ("V only", v - u)):
        subset = sorted(n for n in seq if odd_squarefree(n))
        print(f"{name:6} total={len(seq):3} first={min(seq):3} "
              f"odd_squarefree={len(subset):3} first_odd_squarefree={min(subset)}")
    print("PASS: 1..20000, with direct checks for n<=1000 having <=15 divisors.")


if __name__ == "__main__":
    main()
