"""Exact examples and optional Lean 4.26.0 replay. Python 3.10+, standard library."""
from itertools import product
from functools import reduce
from math import gcd
from pathlib import Path
from collections import Counter
from tempfile import TemporaryDirectory
import re
import argparse
import subprocess

HERE = Path(__file__).resolve().parent


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def rank(rows):
    """Rational rank using integral row operations and content removal."""
    basis = {}
    for row in rows:
        row = list(row)
        for i in range(len(row)):
            v = row[i]
            if not v:
                continue
            if i not in basis:
                basis[i] = row
                break
            w = basis[i]
            row = [w[i]*x - v*y for x, y in zip(row, w)]
            divisor = reduce(gcd, row)
            if divisor:
                row = [x//divisor for x in row]
    return len(basis)


def monomials(n, t):
    if n == 1:
        return [(i,) for i in range(t+1)]
    return [(i, *rest) for i in range(t+1) for rest in monomials(n-1, t-i)]


def evaluation(points, t):
    powers = monomials(len(points[0]), t)
    def value(x, exponent):
        answer = 1
        for a, i in zip(x, exponent):
            answer *= a**i
        return answer
    return [[value(x, e) for e in powers] for x in points]


def check_set(points, ell, expected, cb):
    values = [0] + [rank(evaluation(points, t)) for t in range(ell+2)]
    diff = [b-a for a, b in zip(values, values[1:])]
    require(diff == expected, ("differences", len(points), ell, diff, expected))
    rows = evaluation(points, ell)
    all_points = rank(rows)
    for i in range(len(points)):
        one_less = rank(rows[:i]+rows[i+1:])
        require((one_less == all_points) == cb, ("deleted point", i, ell))
    return len(points)


def examples():
    cases = deletions = 0
    for a in range(1, 6):
        for b in range(a, 8):
            if a+b < 4:
                continue
            ell = a+b-3
            cells = list(product(range(1,a+1), range(1,b+1)))
            differences = [min(i+1, a, ell+2-i) for i in range(ell+2)]
            # Standard monomials of k[x,y]/(x^a,y^b) and their socle.
            exponents = list(product(range(a), range(b)))
            dist = Counter(i+j for i, j in exponents)
            require([dist[k] for k in range(ell+2)] == differences, "monomials")
            socle = [(i, j) for i, j in exponents if i+1 == a and j+1 == b]
            require(len(socle) == 1 and sum(socle[0]) == ell+1, "socle")
            deletions += check_set(cells, ell, differences, True)
            cases += 1
    print(f"Plane grids and one-point monomial schemes: {cases} degree pairs.")
    print(f"Every single deletion on the grids checked: {deletions}.")
    for b in range(3, 10):
        plane = [(i, i**3) for i in range(1, 3*b+2)]
        check_set(plane, b, [1,2]+[3]*(b-1)+[1], True)
        require(rank(evaluation(plane, 2)) == 6, "no conic")
        require(rank(evaluation(plane, 1)) == 3, "plane span")
        t = [(i, i*i, i**3) for i in range(3*b+2)]
        require(rank(evaluation(t, 1)) == 4, "nonplanar")
        check_set(t, b, [1]+[3]*b+[1], True)
        # Removing one point gives 3b+1 points with full evaluation in degree b.
        check_set(t[:-1], b, [1]+[3]*b+[0], False)
    print("Plane cubic: length 3b+1, all deletions and conic ranks checked for b = 3,...,9.")
    print("Twisted cubic: all positive and negative deletion tests passed for b = 3,...,9.")
    print("Example (3,4): 12 points have differences 1,2,3,3,2,1.")
    print("The 13 plane cubic points have differences 1,2,3,3,3,1.")
    print("The 14 twisted cubic points have differences 1,3,3,3,3,1.")


def proof(lean):
    version = subprocess.check_output([lean, "--version"], text=True)
    require("version 4.26.0," in version, version)
    src = (HERE/"Rectangle.lean").read_text(encoding="utf-8")
    expected = ["find_plateau", "envelope", "prefix_formula", "rectangle_area",
                "equality_forces", "curve_bound", "complementary", "bonus",
                "plane_step", "residual_degree"]
    heads = re.findall(r"^#print axioms CBRectangle\.(\w+)$", src, re.M)
    require(heads == expected, "unexpected audit targets")
    with TemporaryDirectory() as temp:
        p = Path(temp)/"Rectangle.lean"
        def run(s):
            p.write_text(s, encoding="utf-8")
            return subprocess.run([lean, "-j", "2", p.name], cwd=temp, text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        result = run(src)
        require(result.returncode == 0 and "warning:" not in result.stdout, result.stdout)
        reports = re.findall(r"'CBRectangle\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
        require([k for k, _ in reports] == expected, result.stdout)
        for key, names in reports:
            require(set(names.replace("\n", "").split(", ")) <=
                    {"propext", "Quot.sound", "Classical.choice"}, key)
        print("Lean accepted all ten declarations with only standard axioms.")
        mutations = [("curve_bound", "a*b ≤ d ∧", "a*b+1 ≤ d ∧"),
                     ("plane_step", "limit : d ≤ a*b+(a-2)", "limit : d ≤ a*b+(a-1)")]
        for name, old, new in mutations:
            require(src.count(old) == 1, old)
            change = run(src.replace(old, new))
            line = src[:src.index("theorem "+name)].count("\n")+1
            stop = src[:src.index("\n\n", src.index("theorem "+name))].count("\n")+1
            errors = [int(n) for n in re.findall(r"Rectangle\.lean:(\d+):\d+: error", change.stdout)]
            require(change.returncode != 0 and errors and all(line <= i <= stop for i in errors),
                    change.stdout)
            print(f"Altered statement rejected within {name}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", nargs="?", const="lean", help="also run Lean, optionally giving its path")
    options = parser.parse_args()
    examples()
    if options.lean:
        proof(options.lean)
    print("Scope: arithmetic and examples. The geometric steps require separate review.")
