"""Finite exact checks for HIGHSLICE.md, using integer exterior monomial bases.

No random input or dependencies. These tests check algebraic identities, not
the topology or the passage to sufficiently large rank.
"""

from math import gcd
from functools import reduce


def add(total, terms, scale=1):
    for key, value in terms.items():
        total[key] = total.get(key, 0) + scale * value
        if not total[key]:
            del total[key]
    return total


def act(function, vector):
    result = {}
    for key, coefficient in vector.items():
        add(result, function(key), coefficient)
    return result


def delete(mask, a, p=0):
    if not mask & (1 << a):
        return {}
    sign = (-1) ** (p + (mask & ((1 << a) - 1)).bit_count())
    return {mask ^ (1 << a): sign}


def contract(mask, indices, p=0):
    result = {mask: 1}
    for a in reversed(indices):
        result = act(lambda u: delete(u, a, p), result)
    return result


def rank(columns):
    """Rational rank by sparse fraction-free column elimination."""
    pivots = {}
    for column in columns:
        current = column.copy()
        while current:
            row = min(current)
            if row not in pivots:
                pivots[row] = current
                break
            base = pivots[row]
            scale = current[row]
            current = {key: value * base[row] for key, value in current.items()}
            add(current, base, -scale)
            if current:
                common = reduce(gcd, current.values())
                if common > 1:
                    current = {key: value // common for key, value in current.items()}
    return len(pivots)


def check_compatibility(k, length, p):
    """Check im(phi) = ker(psi) for the signed relations (6)."""
    blocks = [range(k * a, k * (a + 1)) for a in range(length)]
    n = 1 << (k * length)

    def phi(mask):
        return {(i, v): sign
                for i, block in enumerate(blocks)
                for v, sign in contract(mask, block, p).items()}

    def psi(key):
        i, mask = key
        result = {(0, i, j, v): sign
                  for j in blocks[i] for v, sign in delete(mask, j, p).items()}
        for a, block in enumerate(blocks):
            if a != i:
                factor = 1 if i < a else -((-1) ** k)
                for v, sign in contract(mask, block, p).items():
                    result[(1, min(i, a), max(i, a), v)] = factor * sign
        return result

    images = [phi(mask) for mask in range(n)]
    assert all(not act(psi, image) for image in images)
    expected = n - ((1 << k) - 1) ** length
    assert rank(images) == expected
    assert rank(psi((i, mask)) for i in range(length)
                for mask in range(n)) == length * n - expected


def check_splitting(r, t):
    """Project onto delta of the terms using at least one W_0 direction."""
    def delta(mask):
        return {(i, out): s for i in range(r)
                for out, s in delete(mask, i).items()}

    def project(key):
        i, mask = key
        if i < t or mask & (1 << i) or mask & ((1 << i) - (1 << t)):
            return {}
        full = mask | (1 << i)
        return add({}, delta(full), delete(full, i)[mask])

    def single(key):
        i, mask = key
        return {(i, v): s for v, s in delete(mask, j).items()}

    for mask in range(1 << r):
        assert act(project, delta(mask)) == (delta(mask) if mask >> t else {})
        for i in range(r):
            basis = (i, mask)
            assert act(project, project(basis)) == project(basis)
            for j in range(t):
                assert act(single, project(basis)) == act(project, single(basis))
    assert rank(project((i, mask)) for i in range(r)
                for mask in range(1 << r)) == (1 << r) - (1 << t)


def check_model(k, length):
    """Toy filtered E-complex with nonzero D_3. No duality is assumed."""
    r = k * length + 1
    blocks = [range(i * k, (i + 1) * k) for i in range(length)]
    # Coefficients have labels 0 (unit), 1..r (degree 2), -3, -4, -5.
    labels = list(range(r + 1)) + [-3, -4, -5]

    def piece(label, mask, indices, multiplier=1):
        return {(label, v): multiplier * s
                for v, s in contract(mask, indices).items()}

    def differential(key):
        label, mask = key
        if label == 0:
            return {(i + 1, v): s for i in range(r)
                    for v, s in delete(mask, i).items()}
        if label == 1:
            return add(piece(-4, mask, [0]), piece(-5, mask, [0, 1]))
        if label == -3:
            return piece(-5, mask, [1], -1)
        return {}

    def apply(vector, indices):
        def elementary(key):
            label, mask = key
            degree = 2 if label > 0 else -label
            return {(label, v): s for v, s in contract(mask, indices, degree).items()}
        return act(elementary, vector)

    for mask in range(1 << r):
        for label in labels:
            key = (label, mask)
            assert not act(differential, differential(key))
            for i in range(r):
                assert not add(apply(differential(key), [i]),
                               act(differential, apply({key: 1}, [i])))

    # A nonzero class with a representative requiring a correction in
    # degrees 4 and 5. Its first coefficient uses direction 0, so it
    # cannot lie in the image of the differential.
    x = {(-4, 1): 1, (-5, 2): 1}
    assert all(not apply(x, block) for block in blocks)
    full = (1 << r) - 1
    z = {(1, full): 2, (-3, full): 3}
    v = add(x.copy(), act(differential, z), (-1) ** k)
    ys = [apply(z, block) for block in blocks]
    assert not act(differential, v)
    assert any(apply(v, block) for block in blocks)
    for i, block in enumerate(blocks):
        assert apply(v, block) == act(differential, ys[i])
        assert all(not apply(ys[i], [j]) for j in block)
        for a in range(i + 1, length):
            assert not add(apply(ys[i], blocks[a]), apply(ys[a], block), -((-1) ** k))
    corrected = add(v.copy(), act(differential, z), -((-1) ** k))
    assert corrected == x

    # Actual annihilation on cohomology need not imply (6) automatically.
    # Here M_1 x_bad is exact. Add one spare coordinate to exhibit a
    # violation of the first relation in degree 2 modulo im(delta).
    bad = {(-4, (1 << k) - 1): 1}
    sign = apply(bad, blocks[0])[(-4, 0)]
    bad_lift = {(1, 1): sign}
    assert apply(bad, blocks[0]) == act(differential, bad_lift)
    # A spare exterior coordinate makes the syzygy non-exact in degree 2.
    spare = 1 << (r - 1)
    bad = {(-4, ((1 << k) - 1) | spare): 1}
    bad_lift = {(1, 1 | spare): sign}
    assert apply(bad, blocks[0]) == act(differential, bad_lift)
    obstruction = apply(bad_lift, [0])
    assert obstruction and not act(differential, obstruction)
    boundaries = [differential((0, mask)) for mask in range(1 << r)]
    assert rank(boundaries + [obstruction]) == rank(boundaries) + 1


if __name__ == "__main__":
    for k in range(1, 6):
        for length in range(1, 9 // k + 1):
            for p in (2, 3):
                check_compatibility(k, length, p)
    print("Signed monomial relations and exactness checked.")
    for r in range(1, 8):
        for t in range(0, r + 1):
            check_splitting(r, t)
    print("Boundary projection and equivariance checked.")
    for k, length in [(2, 2), (2, 3), (3, 2)]:
        check_model(k, length)
    print("Filtered models with D_3, actual lifts and obstruction checked.")
