"""Finite checks for BLOCKS.md using sparse polynomial matrices over Q."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb
from random import Random


def add(*terms):
    result = {}
    for scalar, term in terms:
        for index, coefficient in term.items():
            result[index] = result.get(index, 0) + scalar*coefficient
    return {i: c for i, c in result.items() if c}


def multiply(left, right):
    result = {}
    for (target, inner, a), x in left.items():
        for (source_right, source, b), y in right.items():
            if inner == source_right:
                key = target, source, tuple(sorted(a+b))
                result[key] = result.get(key, 0)+x*y
    return {i: c for i, c in result.items() if c}


def solve(columns, wanted):
    """Exact elimination. Track the source of each pivot."""
    pivots = {}
    for key, col in columns:
        out = {key: 1}
        while col:
            j = min(col)
            if j not in pivots:
                pivots[j] = col, out
                break
            v, z = pivots[j]
            mult = -Fraction(col[j], v[j])
            col = add((1, col), (mult, v))
            out = add((1, out), (mult, z))
    result = {}
    while wanted:
        j = min(wanted)
        v, z = pivots[j]
        mult = Fraction(wanted[j], v[j])
        result = add((1, result), (mult, z))
        wanted = add((1, wanted), (-mult, v))
    return result


def test(variables, pieces):
    """Each piece is (degree shift, list of (variable, direction, scalar))."""
    linear, labels, grades = {}, [], []
    for label, (shift, directions) in enumerate(pieces):
        n = 1+max((i for x, i, v in directions), default=-1)
        offset = len(labels)
        for a in range(2**n):
            labels.append(label)
            grades.append(shift+a.bit_count())
            for x, i, v in directions:
                if a & (1 << i):
                    sign = (-1)**((a % (1 << i)).bit_count())
                    linear[offset+(a ^ (1 << i)), offset+a, (x,)] = sign*v
    r = len(labels)
    identity = {(i, i, ()): 1 for i in range(r)}

    def conjugate(d, t):
        g = add((1, identity), (1, t))
        h = v = identity
        for j in range(1, r+1):
            v = multiply(t, v)
            if not v:
                break
            h = add((1, h), ((-1)**j, v))
        assert multiply(g, h) == identity == multiply(h, g)
        result = multiply(multiply(h, d), g)
        assert not multiply(result, result)
        assert all(grades[i]-grades[k]+2*len(a) == 1 for i, k, a in result)
        return result

    def bases(b):
        for i in range(r):
            for j in range(r):
                if labels[i] != labels[j] and grades[i]+2*b == grades[j]:
                    for a in combinations_with_replacement(range(variables), b):
                        yield i, j, a

    def image(index):
        t = {index: 1}
        return add((1, multiply(linear, t)), (-1, multiply(t, linear)))

    rng = Random(8127)
    d = linear
    # A higher diagonal term on the first three-generator exterior block.
    if pieces[0][1] == [(i, i, 1) for i in range(3)]:
        d = add((1, d), (1, {(0, 7, (0, 0)): 1}))
    for b in (1, 2):
        t = {i: rng.randrange(-2, 3) for i in bases(b) if rng.randrange(3) == 0}
        d = conjugate(d, t)
    steps = 0
    for j in range(2, 2+max(grades)//2):
        off = {(u, v, a): z for (u, v, a), z in d.items()
               if len(a) == j and labels[u] != labels[v]}
        if not off:
            continue
        assert not add((1, multiply(linear, off)), (1, multiply(off, linear)))
        t = solve(((e, image(e)) for e in bases(j-1)), add((-1, off)))
        d = conjugate(d, t)
        steps += 1
    assert steps >= 1
    assert all(labels[i] == labels[j] for i, j, a in d)
    assert {k: v for k, v in d.items() if len(k[2]) == 1} == linear
    return steps


def main():
    basic = [(i, i, 1) for i in range(3)]
    steps = test(3, [(5, basic), (3, []), (0, basic)])
    # No individual block is free over four directions, but their rank
    # varieties are disjoint away from zero.
    pencils = [(k, [(i, i, 1) for i in range(2)] +
                 [(i+2, i, a) for i in range(2)]) for k, a in [(4, 1), (0, 3)]]
    steps += test(4, pencils)
    ranks = [sum(1 for mask in range(64) if mask & (1 << j)) for j in range(6)]
    joint = sum(1 for mask in range(64) if mask)
    assert 823*sum(ranks) == 3*(52608+64)
    assert 314*joint == 19718+64
    assert 2*6*Fraction(823, 3) == 3292
    assert 4*sum([5, 0, 20, 15, 48, 22, 44, 9, 14]) == 708
    # Test (8) on tensor products of Jordan chains of length 1 and h+1.
    # The total allowed degree in the q variables is d = q*h.
    for q in range(1, 13):
        for h in range(1, 11):
            d = q*h
            bound = min((d+1)**q, 2**q*comb(q+d, d))
            for lengths in ((1, 1), (2, 1), (0, 1), (1, 0)):
                a, b = lengths
                chains = (a+b)**q
                defect = chains-a**q
                total = (a+b*(h+1))**q
                assert (2**q-1)*(total-chains) >= defect
                assert total-chains <= (bound-1)*defect
    print(f"Two exact block conjugations ({steps} elimination steps), free ranks and constants passed")


if __name__ == "__main__":
    main()

