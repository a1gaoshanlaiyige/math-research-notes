"""Exact field checks of the component algebra, using exponent vectors.

Usage: python3 -IBS level.py. No external packages. Neither the intersection
calculation nor the history basis is used to compute these quotients.
"""

from functools import lru_cache
from itertools import combinations, product
from math import comb


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


@lru_cache(None)
def split(t, n):
    if n == 1:
        return ((t,),)
    return tuple((k,) + a for k in range(t + 1) for a in split(t - k, n - 1))


def monomials(degrees, shape):
    for part in product(*(split(t, d + 1) for d, t in zip(degrees, shape))):
        yield sum(part, ())


def multiply(f, g):
    out = {}
    for a, c in f.items():
        for b, d in g.items():
            k = plus(a, b)
            out[k] = out.get(k, 0) + c * d
    return out


def generators(deg, s, variable):
    """Group the actual products in the indeterminate T by coefficient."""
    one = {(0,) * sum(d + 1 for d in deg): 1}
    for r in range(1, len(deg) + 1):
        for W in combinations(range(len(deg)), r):
            power = s + sum(d for i, d in enumerate(deg) if i not in W)
            shape = tuple(power if i in W else 0 for i in range(len(deg)))
            coeff = {0: one}
            for i in W:
                new = {}
                for j, f in coeff.items():
                    for l in range(deg[i] + 1):
                        row = new.setdefault(j + l, {})
                        for a, c in f.items():
                            k = plus(a, variable[i, l])
                            row[k] = row.get(k, 0) + c
                coeff = new
            polynomials = [one]
            for _ in range(power):
                unique = {}
                for f in polynomials:
                    for g in coeff.values():
                        d = multiply(f, g)
                        unique[tuple(sorted(d.items()))] = d
                polynomials = list(unique.values())
            for f in polynomials:
                yield shape, f


def normal(row, space, p):
    row = dict(row)
    # The smallest monomial in a row is its pivot.
    for i in sorted(space):
        a = row.get(i, 0)
        if a:
            for j, b in space[i].items():
                c = (row.get(j, 0) - a * b) % p
                if c:
                    row[j] = c
                else:
                    row.pop(j, None)
    return row


def insert(row, space, p):
    r = normal({k: v % p for k, v in row.items() if v % p}, space, p)
    if r:
        i = min(r)
        inv = pow(r[i], -1, p)
        space[i] = {j: (t * inv) % p for j, t in r.items()}


def algebra(deg, s, p):
    n = len(deg)
    total = sum(deg)
    top = tuple(s + total - 1 - d for d in deg)
    indices = [(i, j) for i, d in enumerate(deg) for j in range(d + 1)]
    variable = {
        u: tuple(int(i == j) for j in range(len(indices)))
        for i, u in enumerate(indices)
    }
    gens = list(generators(deg, s, variable))
    dim = 0
    ranks = {}
    for a in product(*(range(t, -1, -1) for t in top)):
        space = {}
        for b, f in gens:
            rest = tuple(u - v for u, v in zip(a, b))
            if min(rest) < 0:
                continue
            for m in monomials(deg, rest):
                insert({plus(x, m): c for x, c in f.items()}, space, p)
        ranks[a] = space
        maps = {}
        dimension = 0
        for m in monomials(deg, a):
            if m in space:
                continue
            dimension += 1
            stack = {}
            for key, v in variable.items():
                i, _ = key
                if a[i] == top[i]:
                    continue
                b = tuple(t + (j == i) for j, t in enumerate(a))
                image = normal({plus(m, v): 1}, ranks[b], p)
                stack.update({(key, x): c for x, c in image.items()})
            insert(stack, maps, p)
        nullity = dimension - len(maps)
        predicted = comb(s + total - 1, total) if a == top else 0
        if nullity != predicted:
            raise ArithmeticError((deg, s, p, a, dimension, nullity, predicted))
        dim += dimension
    return dim, comb(s + total - 1, total), len(ranks)


def main():
    examples = [
        ((1, 1, 1), 1),
        ((1, 1, 1), 2),
        ((1, 1, 1), 3),
        ((1, 1, 2), 1),
        ((1, 1, 2), 2),
        ((1, 1, 1, 1), 1),
        ((1, 0, 1), 2),
        ((0, 0, 0), 2),
    ]
    count = 0
    for deg, s in examples:
        results = [algebra(deg, s, p) for p in (2, 3, 5)]
        if len(set(results)) != 1:
            raise ArithmeticError(results)
        length, typ, pieces = results[0]
        count += len(results) * pieces
        print(
            f"{deg}  s={s}  primes=2,3,5  length={length}  type={typ}  pieces/field={pieces}",
            flush=True,
        )
    print(
        f"{3 * len(examples)} component algebras. {count} multiplication maps. All kernels as predicted."
    )


if __name__ == "__main__":
    main()
