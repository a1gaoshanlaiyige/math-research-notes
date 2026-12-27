"""Check mixed exterior differentials, the second moment and the transfer bound."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from random import Random

from hyperplane_check import MOD, rank


def sparse_rank(cols):
    return rank(({k: x % MOD for k, x in col.items() if x % MOD} for col in cols))


def contract(indices, vector):
    """Interior multiplication on a dictionary of exterior monomials."""
    result = {}
    for mask, coeff in indices.items():
        for j, z in enumerate(vector):
            if z and mask & (1 << j):
                sign = (-1)**((mask % (1 << j)).bit_count())
                key = mask ^ (1 << j)
                result[key] = result.get(key, 0) + sign*z*coeff
    return result


def matrices(rows, degrees, arrows):
    """Build a mixed differential restricted along k -> n, in column notation."""
    k = len(rows[0])
    c = 2**k
    cols, sizes = [], []
    for p, a in enumerate(degrees):
        for mask in range(c):
            out = {}
            for target, factors, value in arrows[p]:
                w = {mask: value}
                for j in factors:
                    w = contract(w, rows[j])
                for m, x in w.items():
                    i = target*c + m
                    out[i] = out.get(i, 0)+x
                    assert m.bit_count()+degrees[target] == mask.bit_count()+a+1
            cols.append(out)
            sizes.append(mask.bit_count()+a)
    return cols, sizes


def stats(rows, degrees, arrows, D):
    n = len(rows[0])
    cols, sizes = matrices(rows, degrees, arrows)
    v = [sparse_rank(col for col, b in zip(cols, sizes) if b == i)
         for i in range(D+n+1)]
    h = [sizes.count(i) - v[i] - (v[i-1] if i else 0) for i in range(len(v))]
    assert min(h) >= 0 and v[-1] == 0
    return v+[0, 0], h


def plane(n, i, j):
    """Dual vectors e_i,e_j except that e_n=0."""
    return [[int(k == t or (k == i and t == j)) for t in range(n) if t != i]
            for k in range(n)]


def transfer(full, degrees, arrows, rng):
    n = len(full)
    k = min(2, n)
    p = n-k
    size = len(degrees)*2**n
    d, _ = matrices(full, degrees, arrows)
    full_rank = sparse_rank(d)
    b = size-2*full_rank
    compressed = [row[:p] for row in full]
    dp, _ = matrices(compressed, degrees, arrows)
    bp = len(dp)-2*sparse_rank(dp)
    diff = 2**k*bp-b
    assert diff >= 0
    u, v = 2, 3
    coeff = [[[rng.randrange(4) for _ in range(n-k, n)] for _ in range(v)]
             for _ in range(u)]

    def test(m, base):
        h = len(base)
        for i in range(u):
            for j in range(h*2**m):
                a, mask = divmod(j, 2**m)
                z = {}
                for t in range(v):
                    for r, x in contract({mask: (-1)**base[a]}, [0]*(m-k)+coeff[i][t]).items():
                        z[(h*t+a)*2**m+r] = x
                yield z

    delta = sparse_rank(test(k, [0]))
    # Block elimination computes the rank of the induced matrix on homology.
    big = [{r+size*j: x for r, x in c.items()} for j in range(u+v) for c in d]
    for j, c in enumerate(test(n, degrees)):
        big[j].update({u*size+r: x for r, x in c.items()})
    actual = sparse_rank(big)-(u+v)*full_rank
    assert max(0, bp*delta-(u+v)*diff//2) <= actual <= bp*delta

    def on_homology(forms):
        # Rank of a product of contractions modulo the boundaries in this complex.
        block = [{r+size*j: x for r, x in c.items()} for j in range(2) for c in d]
        for i in range(size):
            label, mask = divmod(i, 2**n)
            result = {mask: (-1)**(degrees[label]*len(forms))}
            for form in forms:
                result = contract(result, form)
            block[i].update({size+label*2**n+r: x for r, x in result.items()})
        return sparse_rank(block)-2*full_rank

    x, y = full[0], full[1]
    diff_form = [a-b for a, b in zip(x, y)]
    for j in range(n-1):
        tail = full[2:2+j]
        assert (on_homology([x]+tail)+on_homology([y]+tail)
                >= on_homology([diff_form]+tail)+2*on_homology([x,y]+tail))
    assert on_homology(full[p:]) >= bp-diff
    if n >= 2*k:
        # The first k directions b_i paired with the final k directions a_i.
        omega = on_homology(full[p:])
        for j in range(k):
            restricted = [{r+len(dp)*a: x for r, x in c.items()}
                          for a in range(2) for c in dp]
            for index in range(len(dp)):
                label, mask = divmod(index, 2**p)
                w = contract({mask: (-1)**degrees[label]}, compressed[j])
                restricted[index].update({len(dp)+label*2**p+r: x for r, x in w.items()})
            rank_prime = sparse_rank(restricted)-2*sparse_rank(dp)
            joint = on_homology(full[p:]+[full[j]])
            pair = on_homology([full[p+j], full[j]])
            assert rank_prime <= joint+2*(bp-omega)
            assert 2**(k-1)*joint <= pair
    for s in range(1, n//2+1):
        groups = n//s
        prob = Q(1, 2**s)
        avg_rank = Q(sum(on_homology(full[j*s:j*s+s]) for j in range(groups)), groups)
        deficit = prob*b-avg_rank
        assert deficit >= 0 and groups*deficit**2 <= size**2*prob*(1-prob)


def blocks():
    """Test (15) and (16) on all degree intervals, plus the abstract example."""
    for n in range(1, 10):
        for s in range(1, n+1):
            groups = n//s
            p = Q(1, 2**s)
            for low in range(n+1):
                for high in range(low, n+1):
                    size = sum(comb(n, j) for j in range(low, high+1))
                    # T consists of grades up to high. U consists of grades below low.
                    top = sum(comb(n-s, j) for j in range(high-s+1))
                    bottom = sum(comb(n-s, j) for j in range(low))
                    product = sum(comb(n-s, j) for j in range(low, high-s+1))
                    assert product >= top-bottom
                    assert product <= p*size
                    assert groups*(p*size-product)**2 <= 4**n*p*(1-p)
    for m in range(1, 7):
        # For any coordinate set the product survives exactly if indices are distinct.
        for s in range(1, m+1):
            total = comb(2*m, s)
            good = sum(len({i//2 for i in choice}) == s
                       for choice in combinations(range(2*m), s))
            assert good == 2**s*comb(m, s)
            assert (total-good)*(2*m-1) <= total*comb(s, 2)
    for height in range(1, 10):
        for mask in range(1, 1 << (height+1)):
            lengths = [i+1 for i in range(height+1) if mask & (1 << i)]
            # The rank of ker T -> coker T in an actual Jordan chain basis.
            T, kernel = [], []
            for size in lengths:
                kernel.append({len(T): 1})
                T.append({})
                for i in range(1, size):
                    T.append({len(T)-1: 1})
            actual = sparse_rank(T+kernel)-sparse_rank(T)
            assert actual == lengths.count(1)
            defect = len(lengths)-actual
            assert defect <= len(T)-len(lengths) <= height*defect


def example(n, D, rng):
    # All arrows go from the left block to the right block, hence d^2=0.
    mid = D//2
    degrees = list(range(D+1))
    arrows = [[] for _ in degrees]
    for i in range(mid):
        for j in range(mid+1, D+1):
            for terms in combinations(range(n), j-i-1):
                val = rng.randrange(4)
                if val:
                    arrows[i].append((j, terms, val))
    full = [[int(i == j) for i in range(n)] for j in range(n)]
    v, h = stats(full, degrees, arrows, D)
    arr = [stats(plane(n, i, j), degrees, arrows, D)
           for i, j in combinations(range(n+1), 2)]
    edge_rank = [2*sum(x[i] for x, _ in arr) for i in range(n+D)]
    d = D-1
    for i in range(n+D):
        assert edge_rank[i] >= ((n-i)*(n-i+d)*v[i]+(i+1-d)*(i+1)*v[i+1])
    for vp, _ in arr:
        assert all(v[i] >= vp[i]+(vp[i-1] if i else 0) for i in range(n+D))
    a = sum(d*d+1-(2*p-D)**2 for p in degrees)
    second = a*2**n+sum(((2*i-n-D)**2-n-d*d-1)*z for i, z in enumerate(h))
    gap = 2*sum(2*sum(hp)-sum(h) for _, hp in arr)
    assert 0 <= gap <= second
    for z in [Q(1, 3), Q(1), Q(7, 3)]:
        p = z/(1+z)
        f = sum(x*z**i for i, x in enumerate(v))/(1+z)**n
        e = sum(x*z**i for i, x in enumerate(edge_rank))/(1+z)**(n-1)
        upper = sum((d*(i-n*p)-(i-n*p)**2+n*p*(1-p))*x*z**i
                    for i, x in enumerate(v))/(1+z)**n
        assert 0 <= p*(1-p)*(n*(n+1)*f-e) <= upper
        if z == 1:
            assert 8*upper*2**n == second
    if 2 <= n <= 5:
        transfer(full, degrees, arrows, rng)


def recurrence():
    # Verify the nonhomogeneous concavity estimate in 6.2 and its constants.
    for t in range(2, 70):
        k = 2**(2*t+4)
        w = 1 + Q(1, 2**(t+3))
        error = (w-1+w/Q(2**(t+2)))/4
        assert 2*error*2**t < 1
        assert 2*sum((t-i-1)*2**i for i in range(t-1)) == 2*(2**t-t-1)
    for k in range(1, 65):
        negative_twice = sum(comb(k, i)*max(k-2*i, 0) for i in range(k+1))
        assert 4*negative_twice**2 <= k*4**k


def directional():
    """Test flags and two-copy extraction with actual exterior contractions."""
    for t in range(8, 80):
        n = 2**(8*t)
        k = 2**(2*t+4)
        assert 2*n >= t*(4*k+2*t)
        assert 4*n**2 >= t*t*2**(t+6)*k*n*(512*t)
        assert 2**(5*t-17) >= t**3
    for n in range(2, 7):
        size = 2**n
        C = [[] for _ in range(4)]
        edge = n//2
        for i in range(n):
            def form(j):
                return [int(k == j) for k in range(n)]
            for mask in range(size):
                z = {i*size + r: x for r, x in contract({mask: 1}, form(i)).items()}
                tri = dict(z)
                mix = dict(z)
                reversed_sign = dict(z)
                for j in range(n):
                    xx = contract({mask: 1}, form((j+i) % n))
                    for m, x in xx.items():
                        if j < i:
                            tri[j*size + m] = x
                        if (j < edge) != (i < edge):
                            mix[j*size + m] = x
                            reversed_sign[j*size + m] = -x
                assert all(mix.get(k, 0) + reversed_sign.get(k, 0) == 2*z.get(k, 0)
                           for k in set(mix)|set(reversed_sign))
                for dest, block in zip(C, (z, tri, mix, reversed_sign)):
                    dest.append(block)
        diagonal, triangular, mixed, flipped = map(sparse_rank, C)
        assert triangular >= diagonal == n*(size//2)
        assert mixed == flipped and 2*mixed >= diagonal
        if n >= 5:
            # Three diagonal blocks of shapes 1x2, 2x1, 1x1 in this order.
            diag = {(0, 0): 0, (0, 1): 1, (1, 2): 2, (2, 2): 3, (3, 3): 4}
            tri = {**diag, (0, 2): 3, (0, 3): 1, (1, 3): 0, (2, 3): 4}
            def block_rank(entries):
                columns = []
                for col in range(4):
                    for mask in range(size):
                        out = {}
                        for (a, b), x in entries.items():
                            if b == col:
                                for m, v in contract({mask: 1}, form(x)).items():
                                    out[a*size+m] = v
                        columns.append(out)
                return sparse_rank(columns)
            assert block_rank(tri) >= block_rank(diag) == 2*size
    for n in range(1, 10):
        for m in range(12):
            for ell in range(12):
                for s in range(0, 24, 2):
                    E, h = 2+2*n+2*ell, 2*m+s
                    twice_K = 2*min(n, ell)+2*min(m, s)+ell
                    assert twice_K <= E+h
                    assert 354*twice_K+3*ell+2*s <= 354*(E+h)
                    assert abs(E-h) >= twice_K-2*min(E,h)


def substitution():
    """Test the two-factor compression identity and the large counting claim."""
    assert comb(1024, 16)**2 < 2**255
    assert 16**2-1 == 255 and 32**2 == 1024
    rng = Random(2026)
    for n in range(2, 13):
        for d in range(1, 4):
            entries = {(i, i): 1 for i in range(n*d)}
            for a, b in combinations(range(n), 2):
                if rng.randrange(2):
                    a, b = b, a
                for u in range(d):
                    for v in range(d):
                        entries[a*d+u, b*d+v] = rng.randrange(MOD)
            cols = [{} for _ in range(n*d)]
            for (i, j), x in entries.items():
                cols[j][i] = x
            assert sparse_rank(cols)**2 >= n*d*d
            # Rows ((a,u),(a,v)), columns ((b,s),(b,t)) in M tensor M^T.
            for a in range(n):
                for b in range(n):
                    for u, v, s, t in product(range(d), repeat=4):
                        val = (entries.get((a*d+u, b*d+s), 0)
                               * entries.get((b*d+t, a*d+v), 0))
                        assert val == int(a == b and u == s and v == t)


def main():
    recurrence()
    directional()
    blocks()
    substitution()
    rng = Random(654)
    for n in range(1, 7):
        for D in range(2, 11):
            example(n, D, rng)
    for n in range(2, 31):
        for d in range(1, n):
            for q in range(d, n):
                dual = n+d-1-q
                assert n*(n-1)-q*(q-d)-dual*(dual-d) == (
                    n*(n+1)-(n-q)*(n-q+d)-(q+1)*(q+1-d))
    for m in range(1, 24):
        for k in range(1, m+1):
            assert sum(Q(1, j*(j+1)) for j in range(m-k+1, m+1)) == Q(k, (m-k+1)*(m+1))
    print("54 mixed complexes, edge bounds, second moments, 36 matrix transfers, directional and block tests passed")


if __name__ == "__main__":
    main()

