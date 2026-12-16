"""Integer checks of the selector, row frequencies and a delayed all-label example.

Use Python 3.10+. These tests work with the wire equations after applying
the table lemma. The Lean files treat the compiled formula and the limits.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from math import isqrt
from pathlib import Path


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def tri(k):
    return k * (k + 1) // 2


def locate(index):
    """Return the number of full rows and the number of further places."""
    k = (isqrt(8 * index + 1) - 1) // 2
    return k, index - tri(k)


def select(base):
    k, column = locate(base - 2)
    return (k + 1) // (column + 1) - 1


def equations(base):
    """Enumerate possibilities from the two multiplications and linear tests."""
    for k in range(base - 1):
        for r in range(1, k + 2):
            if base + base != k * (k + 1) + 2 * (r + 1):
                continue
            for n in range(base - 1):
                p = (n + 1) * r
                if p <= k + 1 < p + r:
                    yield k, r, n


def tail_count(length, n):
    """Number with label at least n, using quotient blocks in the row length."""
    k, last = locate(length)
    q = n + 1
    a, b = divmod(k, q)
    return q * tri(max(a - 1, 0)) + a * (b + 1) + min(last, (k + 1) // q)


def interval_check():
    for base in range(2, 130):
        k, col = locate(base - 2)
        expected = [(k, col + 1, select(base))]
        require(list(equations(base)) == expected, f"Selector failure at base {base}")
    for length in range(1, 1300):
        k, last = locate(length)
        require(0 <= last <= k, "Incomplete row too large")
        for n in range(k + 3):
            q = n + 1
            count = tail_count(length, n)
            require(abs(q * count - length) <= 2 * k * q, "Tail estimate failed")
            point = count - tail_count(length, n + 1)
            d = q * (q + 1)
            require(abs(d * point - length) <= 4 * k * d, "Point estimate failed")
    print(
        "PASS. Selector equations at bases 2 to 129. Discrepancy at lengths 1 to 1299."
    )


def count_direct(length):
    counts = Counter()
    delayed = 0
    for base in range(2, length + 2):
        n = select(base)
        counts[n] += 1
        # Extra wires u = n*n and v = u*u, both required to fit.
        if n**4 < base:
            delayed += 1
    return counts, delayed


def compare(length):
    counts, delayed = count_direct(length)
    k, last = locate(length)
    bound = k + 1
    points = [tail_count(length, n) - tail_count(length, n + 1) for n in range(bound)]
    require(sum(points) == length, "Rows did not partition the prefix")
    require(
        all(counts[n] == c for n, c in enumerate(points)), "Independent counts differ"
    )
    require(all(0 <= n < bound for n in counts), "Label out of range")
    single = counts[3]
    even = sum(c for n, c in counts.items() if n % 2 == 0)
    square = sum(c for n, c in counts.items() if isqrt(n) ** 2 == n)
    print(f"N={length}, complete rows={k}, extra places={last}")
    print(
        f"label 3: {single}, even: {even}, square: {square}, fourth power fits: {delayed}"
    )
    # Apply the effective bound with an explicit finite cutoff.
    m = max(1, isqrt(isqrt(length)) // 2)
    exceptions = max((m - 1) ** 4 - 1, 0)
    error = Fraction(exceptions + (4 * m + 2) * k, length) + Fraction(1, m + 1)
    require(Fraction(length - delayed, length) <= error, "Cutoff estimate failed")
    print(
        f"Delayed example. Shortfall {Fraction(length - delayed, length)}, bound {error}"
    )
    return single, even, square, delayed


def manuscript_rows():
    """Read the five numerical rows in the paper rather than copying the answers."""
    tex = Path(__file__).with_name("density.tex").read_text(encoding="utf-8")
    start = r"\begin{tabular}{@{}rrrrr@{}}"
    require(tex.count(start) == 1, "Numerical example table missing or ambiguous")
    body = tex.split(start)[1].split(r"\end{tabular}")[0]
    rows = body.split(r"\midrule")[1].split(r"\bottomrule")[0]
    parsed = {}
    for line in rows.strip().splitlines():
        cells = line.strip().removesuffix("\\\\").replace(",", "").split("&")
        require(len(cells) == 5, f"Bad table line {line!r}")
        length, *expected = map(int, cells)
        require(length not in parsed, "Repeated prefix length")
        parsed[length] = tuple(expected)
    require(tuple(parsed) == (10, 1003, 131328, 131605, 1000000), "Wrong prefixes")
    return parsed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "length", nargs="*", type=int, help="numbers of consecutive bases to test"
    )
    args = parser.parse_args()
    interval_check()
    expected = manuscript_rows()
    for length in args.length or expected:
        require(length >= 1, "Positive lengths only")
        counts = compare(length)
        if length in expected:
            require(counts == expected[length], f"Manuscript mismatch at N={length}")
    if not args.length:
        print("PASS. Matched all 20 counts in the manuscript.")


if __name__ == "__main__":
    main()
