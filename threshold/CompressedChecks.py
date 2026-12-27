"""Finite checks of the compressed Ingleton examples for p = 2 and p = 3.

Run with Python 3.10 or later: python3 CompressedChecks.py
Only the standard library is needed. Write H_1, H_2, H_3, H_4 for A, B, C, D.
The binary calculation enumerates the four subgroups and the proper lower
central terms. The ternary calculation uses exact arithmetic over F_3.
These checks do not address the universal assertion for groups of class <= 3.
"""

from collections import deque
from fractions import Fraction
from itertools import product
from math import prod
from typing import NamedTuple


Vector = tuple[int, ...]


class Element(NamedTuple):
    x: Vector
    y: Vector
    z: Vector
    k: Vector


def check(actual, expected, label):
    """Keep all checks active even under python -O."""
    if actual != expected:
        raise ValueError(f"{label}: expected {expected}, got {actual}")


class Group:
    """Ambient group with unrestricted arrays. In G both sums must vanish."""

    def __init__(self, p):
        self.p = p
        self.points = list(product(range(p), repeat=3))
        self.m = len(self.points)
        self.origin = (0, 0, 0)
        self.zero = (0,) * self.m
        self.one = Element(self.zero, self.zero, (0,) * 4, self.origin)
        self.translate = {
            k: [self.points.index(self.sub(i, k)) for i in self.points]
            for k in self.points
        }
        basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        self.shifts = [self.one._replace(k=k) for k in basis]
        differences = [self.difference(i) for i in basis]
        self.first = [self.one._replace(x=x) for x in differences]
        self.second = [self.one._replace(y=y) for y in differences]
        self.generators = self.shifts + self.first + self.second
        self.u = self.one._replace(x=self.mark(self.origin))
        self.v = self.one._replace(y=self.mark(self.origin))

    def add(self, a, b):
        return tuple((i + j) % self.p for i, j in zip(a, b, strict=True))

    def sub(self, a, b):
        return tuple((i - j) % self.p for i, j in zip(a, b, strict=True))

    def scale(self, c, a):
        return tuple(c * i % self.p for i in a)

    def mark(self, i):
        return tuple(int(j == i) for j in self.points)

    def difference(self, i):
        return self.sub(self.mark(i), self.mark(self.origin))

    def shift(self, k, x):
        return tuple(x[i] for i in self.translate[k])

    def shear(self, k, z):
        return (z[0],) + self.add(z[1:], self.scale(z[0], k))

    def beta(self, x, y):
        # Sum x_i y_i (1, i) in F_p + F_p^3.
        result = [0] * 4
        for a, b, i in zip(x, y, self.points, strict=True):
            if a and b:
                weight = a * b
                result[0] += weight
                for j in range(3):
                    result[j + 1] += weight * i[j]
        return tuple(c % self.p for c in result)

    def mul(self, a, b):
        y = self.shift(a.k, b.y)
        z = self.add(a.z, self.shear(a.k, b.z))
        return Element(self.add(a.x, self.shift(a.k, b.x)), self.add(a.y, y),
                       self.add(z, self.beta(a.x, y)), self.add(a.k, b.k))

    def inv(self, a):
        k = self.scale(-1, a.k)
        z = self.sub(self.beta(a.x, a.y), a.z)
        return Element(self.shift(k, self.scale(-1, a.x)),
                       self.shift(k, self.scale(-1, a.y)), self.shear(k, z), k)

    def conjugate(self, a, b):
        return self.mul(self.mul(a, b), self.inv(a))

    def comm(self, a, b):
        return self.mul(self.mul(a, b), self.inv(self.mul(b, a)))

    def check_member(self, a):
        check((sum(a.x) % self.p, sum(a.y) % self.p), (0, 0), "augmentation")
        check(self.mul(a, self.inv(a)), self.one, "right inverse")
        check(self.mul(self.inv(a), a), self.one, "left inverse")


class Span:
    """Incremental Gaussian elimination over the prime field."""

    def __init__(self, group, vectors=()):
        self.group = group
        self.rows = {}
        for row in vectors:
            self.insert(row)

    def reduce(self, row):
        for pivot, basis in self.rows.items():
            if row[pivot]:
                row = self.group.sub(row, self.group.scale(row[pivot], basis))
        return row

    def insert(self, row):
        row = self.reduce(row)
        for pivot, value in enumerate(row):
            if value:
                self.rows[pivot] = self.group.scale(pow(value, -1, self.group.p), row)
                return True
        return False

    @property
    def rank(self):
        return len(self.rows)


def check_generation(g):
    """The two axes and the translations must generate the full group."""
    for a in g.generators:
        g.check_member(a)
    shifts = Span(g, (s.k for s in g.shifts))
    check(shifts.rank, 3, "translation dimension")
    translations = [g.one._replace(k=k) for k in g.points]
    xs = [g.conjugate(s, a) for s in translations for a in g.first]
    ys = [g.conjugate(s, b) for s in translations for b in g.second]
    for a in xs:
        check(a, g.one._replace(x=a.x), "pure first axis")
    for b in ys:
        check(b, g.one._replace(y=b.y), "pure second axis")
    x_rank = Span(g, (a.x for a in xs)).rank
    y_rank = Span(g, (b.y for b in ys)).rank
    check((x_rank, y_rank), (g.m - 1, g.m - 1), "axis dimensions")
    center = Span(g)
    for a in xs:
        for b in ys:
            c = g.comm(a, b)
            check(c, g.one._replace(z=c.z), "pure central coordinate in the base")
            center.insert(c.z)
        if center.rank == 4:
            break
    check(center.rank, 4, "central coordinate dimension")
    dimension = x_rank + y_rank + center.rank + shifts.rank
    check(dimension, {2: 21, 3: 59}[g.p], "group order exponent")
    print(f"p = {g.p}: A,B generate G of order {g.p}^{dimension} = {g.p**dimension}")


def enumerate_subgroup(g, generators):
    # Positive words suffice because the ambient group is finite.
    seen = {g.one}
    queue = deque([g.one])
    while queue:
        a = queue.popleft()
        for s in generators:
            b = g.mul(a, s)
            if b not in seen:
                seen.add(b)
                queue.append(b)
    return seen


LABELS = ("1", "2", "3", "4", "12", "13", "14", "23", "24", "34", "123", "124")


def binary_counts(g):
    a = enumerate_subgroup(g, g.shifts + g.first)
    b = enumerate_subgroup(g, g.shifts + g.second)
    c = {g.conjugate(g.u, h) for h in b}
    d = {g.conjugate(g.v, h) for h in a}
    groups = dict(zip("1234", (a, b, c, d), strict=True))
    for subgroup in groups.values():
        for h in subgroup:
            g.check_member(h)
    return {key: len(set.intersection(*(groups[i] for i in key))) for key in LABELS}


def affine_slices(g, k):
    """For fixed shift, multiply actual conjugating elements on both sides.

    Translation and multiplication by fixed elements are affine in the free
    array. Evaluate at zero and a basis of J to recover the affine image.
    """
    inputs = [g.difference(i) for i in g.points]  # zero first
    a = [g.one._replace(x=x, k=k) for x in inputs]
    b = [g.one._replace(y=y, k=k) for y in inputs]
    c = [g.conjugate(g.u, h) for h in b]
    d = [g.conjugate(g.v, h) for h in a]
    result = {}
    for name, values in zip("1234", (a, b, c, d), strict=True):
        for h in values:
            g.check_member(h)
            check(h.k, k, "unchanged shift")
        points = [h.x + h.y + h.z for h in values]
        origin = points[0]
        columns = [g.sub(v, origin) for v in points[1:]]
        check(Span(g, columns).rank, g.m - 1, "injective slice parametrization")
        result[name] = origin, columns
    return result


def intersection_size(g, slices, key):
    origin, basis = slices[key[0]]
    others = [slices[name] for name in key[1:]]
    if not others:
        return g.p ** len(basis)

    # Solve origin + B x = origin_i + B_i y_i for all other slices at once.
    # Every solution represents a distinct intersection element by injectivity.
    width = len(origin)
    count = len(others)
    columns = [v * count for v in basis]
    rhs = ()
    for i, (offset, directions) in enumerate(others):
        rhs += g.sub(offset, origin)
        before = (0,) * (i * width)
        after = (0,) * ((count - i - 1) * width)
        columns.extend(before + g.scale(-1, v) + after for v in directions)
    image = Span(g, columns)
    if any(image.reduce(rhs)):
        return 0
    return g.p ** (len(columns) - image.rank)


def ternary_counts(g):
    counts = dict.fromkeys(LABELS, 0)
    for k in g.points:
        slices = affine_slices(g, k)
        for key in LABELS:
            counts[key] += intersection_size(g, slices, key)
    return counts


def check_counts(g):
    counts = binary_counts(g) if g.p == 2 else ternary_counts(g)
    expected_powers = {
        2: (10, 10, 10, 10, 3, 3, 6, 6, 3, 0, 0, 0),
        3: (29, 29, 29, 29, 3, 3, 25, 25, 3, 0, 0, 0),
    }
    for key, exponent in zip(LABELS, expected_powers[g.p], strict=True):
        check(counts[key], g.p**exponent, f"|H_{key}|")
        print(f"  |H_{key}| = {counts[key]}")
    top = prod(counts[i] for i in ("12", "13", "14", "23", "24"))
    bottom = prod(counts[i] for i in ("1", "2", "34", "123", "124"))
    ratio = Fraction(top, bottom)
    check(ratio, g.p, "Ingleton ratio")
    print(f"  numerator = {top}, denominator = {bottom}, ratio = {ratio}")


class BinaryTerm:
    """Explicit subgroup in the binary base."""

    def __init__(self, group):
        self.g = group
        self.generators = []
        self.elements = {group.one}

    def insert(self, a):
        if a in self.elements:
            return False
        self.generators.append(a)
        self.elements = enumerate_subgroup(self.g, self.generators)
        return True

    def contains(self, a):
        return a in self.elements

    @property
    def order(self):
        return len(self.elements)

    def verify(self):
        for a in self.elements:
            self.g.check_member(a)
            check(a.k, self.g.origin, "term in base")
            for s in self.g.generators:
                check(self.contains(self.g.conjugate(s, a)), True, "normality")


class TernaryTerm:
    """Exact subgroup calculation inside the class-two ternary base N.

    Write l(x,y,z) = (x,y,z - beta(x,y)/2), with 1/2 = 2 in F_3.
    Then l(ab) = l(a) + l(b) + l([a,b])/2. The bracket is bilinear
    in these coordinates. Thus the image of any subgroup is a subspace:
    the central correction can be removed by a power of the commutator.
    Conversely a subspace closed under brackets is a subgroup. We check
    bracket closure on a basis and normality on generators at every step.
    This change of coordinates is used only within N for p = 3.
    """

    def __init__(self, group):
        check(group.p, 3, "ternary base")
        self.g = group
        self.generators = []
        self.span = Span(group)

    def coordinates(self, a):
        check(a.k, self.g.origin, "term in base")
        correction = self.g.scale(2, self.g.beta(a.x, a.y))
        return a.x + a.y + self.g.sub(a.z, correction)

    def insert(self, a):
        if not self.span.insert(self.coordinates(a)):
            return False
        self.generators.append(a)
        return True

    def contains(self, a):
        return not any(self.span.reduce(self.coordinates(a)))

    @property
    def order(self):
        return 3 ** self.span.rank

    def verify(self):
        for a in self.generators:
            self.g.check_member(a)
            for b in self.generators:
                check(self.contains(self.g.comm(a, b)), True, "bracket closure")
            for s in self.g.generators:
                check(self.contains(self.g.conjugate(s, a)), True, "normality")


def next_term(g, previous):
    # The normal closure of generator commutators is [previous, G]:
    # in the quotient by this closure the two generating sets commute.
    # Each retained generator contributes all its conjugates by generators
    # of G. Inclusion under conjugation suffices in a finite group.
    term = BinaryTerm(g) if g.p == 2 else TernaryTerm(g)
    queue = deque(g.comm(a, b) for a in previous for b in g.generators)
    while queue:
        a = queue.popleft()
        if term.insert(a):
            queue.extend(g.conjugate(s, a) for s in g.generators)
    term.verify()
    return term


def check_lower_central_series(g):
    powers = {2: (21, 12, 6, 3, 0), 3: (59, 50, 38, 24, 12, 6, 3, 0)}[g.p]
    target_class = len(powers) - 1
    previous = g.generators
    print(f"  |gamma_1| = {g.p}^{powers[0]} = {g.p**powers[0]}")
    lift = g.one._replace(x=(1,) * g.m)
    direction = g.shifts[0].k
    witness = g.comm(lift, g.one._replace(y=g.difference(direction)))
    check(witness, g.one._replace(z=(0,) + direction), "last nontrivial commutator")
    check(witness != g.one, True, "nonidentity witness")
    for index, power in enumerate(powers[1:], start=2):
        term = next_term(g, previous)
        check(term.order, g.p**power, f"|gamma_{index}|")
        print(f"  |gamma_{index}| = {g.p}^{power} = {term.order}")
        if index == target_class - 1:
            check(term.contains(lift), True, "constant-array lift")
        if index == target_class:
            check(term.contains(witness), True, "witness in final nontrivial term")
            for a in term.generators:
                for s in g.generators:
                    check(g.comm(a, s), g.one, "centrality of final nontrivial term")
        previous = term.generators
    check(previous, [], "trivial final term")
    print(f"  class = {target_class}, central witness z = {witness.z}")


def main():
    for p in (2, 3):
        g = Group(p)
        check_generation(g)
        check_counts(g)
        check_lower_central_series(g)
    print("Both finite examples passed.")


if __name__ == "__main__":
    main()
