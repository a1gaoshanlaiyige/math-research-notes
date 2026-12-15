"""Prime chains, including distinct paths to the same endpoint.

Compute the maximum of (N(x;q)-1)/x for 1 <= x <= 1000, exactly, for
each prime 100 < q <= 200. This uses finite cutoffs on both variables.
No prediction about a density-one set or an unbounded supremum is tested.
Python 3.10+, standard library.
"""
from fractions import Fraction
from math import isqrt


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sieve(bound):
    prime = bytearray([1]) * (bound + 1)
    prime[:2] = b"\x00\x00"
    for a in range(2, isqrt(bound) + 1):
        if prime[a]:
            for b in range(a*a, bound + 1, a):
                prime[b] = 0
    return prime


def chains(start, last, prime):
    """Forward recurrence in the prime graph, in increasing order."""
    counts = {start: 1}
    for q in range(start, last + 1):
        if q in counts:
            for p in range(q + 1, last + 1, q):
                if prime[p]:
                    counts[p] = counts.get(p, 0) + counts[q]
    return counts


def explicit(start, last):
    """Direct path enumeration for a small independent control."""
    primes = [n for n in range(2, last + 1) if all(n % d for d in range(2, n))]
    paths = [(start,)]
    counts = {}
    while paths:
        chain = paths.pop()
        q = chain[-1]
        counts[q] = counts.get(q, 0) + 1
        for p in primes:
            if (p - 1) % q == 0:
                paths.append(chain + (p,))
    return counts


def peak(start, counts):
    # Between successive endpoints the numerator is constant and x increases.
    # Keep the first maximizer in case of ties.
    best, endpoint, total = Fraction(0), start, 0
    for p in sorted(counts):
        if p == start:
            continue
        total += counts[p]
        value = Fraction(total * start, p)
        if value > best:
            best, endpoint = value, p
    return best, endpoint, total


def main():
    prime = sieve(200000)
    for q in (2, 3, 5, 7, 11, 13):
        require(chains(q, 1000, prime) == explicit(q, 1000), f"Path mismatch from {q}")
    require(chains(3, 43, prime)[43] == 2, "Expected two paths to 43")
    table = []
    for q in range(101, 201):
        if prime[q]:
            best, p, total = peak(q, chains(q, 1000*q, prime))
            table.append((q, best, p, total))
            print(f"q={q} peak={best} x={Fraction(p, q)} nontrivial_chains={total}")
    require(len(table) == 21, "Sieve mismatch")
    require(table[0] == (101, Fraction(303, 1213), 1213, 173), "First maximum changed")
    mean = sum(row[1] for row in table) / len(table)
    print(f"PASS: 21 starting primes, x<=1000. Mean of bounded maxima ≈ {float(mean):.10f}")


if __name__ == "__main__":
    main()
