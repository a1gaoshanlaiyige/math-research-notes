"""Exact, finite cross-checks for the marked Ingleton construction.

Python 3.10+. Run as a script. No packages, files or network required.
The wreath checks build subgroups and their conjugates with group multiplication.
The larger matrix examples instead count stabilizers of tuples of cosets.
"""
from fractions import Fraction
from itertools import permutations, product
from math import prod

COLUMNS = ("1", "2", "12", "13", "14", "23", "24", "34", "123", "124")


def check(test, witness):
    if not test:
        raise ArithmeticError(witness)


def orders(groups):
    return tuple(len(set.intersection(*(groups[int(i)-1] for i in s))) for s in COLUMNS)


def ratio(h):
    a, b, r, x, y, s, t, d, e, f = h
    return Fraction(r*x*y*s*t, a*b*d*e*f)


def perm(x, y):
    """Right action. Apply x first, then y."""
    return tuple(y[i] for i in x)


def pinv(x):
    return tuple(x.index(i) for i in range(len(x)))


def cyclic(n):
    return [tuple((i+j) % n for i in range(n)) for j in range(n)]


def conjugate(g, H, mul, inv):
    z = inv(g)
    return {mul(mul(g, x), z) for x in H}


def subgroups(K):
    one = tuple(range(len(K[0])))
    seen = {frozenset([one])}
    todo = list(seen)
    while todo:
        H = todo.pop()
        yield set(H)
        for x in set(K)-H:
            gens = H | {x}
            closure = {one}
            stack = [one]
            while stack:
                a = stack.pop()
                for b in gens:
                    z = perm(a, b)
                    if z not in closure:
                        closure.add(z)
                        stack.append(z)
            key = frozenset(closure)
            if key not in seen:
                todo.append(key)
                seen.add(key)


def six_pairs(n, number):
    """Search all subgroup quadruples, pruning only by the numeric bound |H34| >= 1."""
    K = list(permutations(range(n)))
    H = list(subgroups(K))
    check(len(H) == number, len(H))
    code = {frozenset(a): i for i, a in enumerate(H)}
    inter, good = {}, {}
    for i, j in product(range(len(H)), repeat=2):
        inter[i, j] = code[frozenset(H[i] & H[j])]
        ab = {perm(x, y) for x in H[i] for y in H[j]}
        good[i, j] = ab == {perm(y, x) for x in H[i] for y in H[j]}
    size = list(map(len, H))
    # For fixed A,B the test is |A & B|*w(C)*w(D) > |A|*|B|*|C & D|.
    # Here w(C)=|A & C|*|B & C|/|A & B & C| is an integer. Sorting by
    # decreasing w lets us omit a tail where even the upper bound fails.
    idx = range(len(H))
    bad = 0
    ratios = set()
    for a, b in product(idx, repeat=2):
        r = inter[a,b]
        cost = size[a]*size[b]
        rows = []
        for c in idx:
            x, s = inter[a,c], inter[b,c]
            w, rem = divmod(size[x]*size[s],size[inter[r,c]])
            check(rem == 0, 'product size')
            rows.append((w,c,x,s))
        rows.sort(reverse=True)
        bound = rows[0][0]*size[r]
        for w,c,x,s in rows:
            if w*bound <= cost:
                break
            base = w*size[r]
            for v,d,y,t in rows:
                above = base*v
                if above <= cost:
                    break
                below = cost*size[inter[c,d]]
                if above > below:
                    check(not any(good[p] for p in ((r,x),(r,y),(x,y),(r,s),(r,t),(s,t))),
                          (a,b,c,d))
                    res = Fraction(above, below)
                    check(res == ratio(orders((H[a],H[b],H[c],H[d]))), 'ratio')
                    ratios.add(res)
                    bad += 1
    print(f"S{n}: {len(H)**4:,} ordered quadruples covered, {bad} violations, "
          f"ratios {sorted(map(str,ratios))}")
    return bad, ratios


def check_action(K, T, action, pairs=None):
    """Represent T by permutations. The given action may have a kernel."""
    e = tuple(range(len(T[0])))
    N = len(action(e))
    m = N-1
    t = len(T)
    s = sum(action(p)[0] == 0 for p in T)
    check(all(perm(x, y) in T and action(perm(x,y)) == perm(action(x),action(y))
              for x,y in product(T, repeat=2)), "action law")
    one = tuple(range(len(K[0])))
    check(action(e) == tuple(range(N)), "identity")

    def mul(x, y):
        f, p = x
        g, q = y
        return (tuple(perm(h, g[j]) for h, j in zip(f, action(p))), perm(p, q))

    def inv(x):
        f, p = x
        q = pinv(p)
        return (tuple(pinv(f[j]) for j in action(q)), q)

    def mark(x):
        return ((x,) + (one,)*m, e)

    def lift(P):
        return {(f, p) for f in product(P, repeat=N) for p in T}

    if pairs is None:
        H = list(subgroups(K))
        pairs = product(H, repeat=2)
    cases = separated = overlap_outside = violations = 0
    for A, B in pairs:
        U, V = lift(A), lift(B)
        C = {a: conjugate(mark(a), V, mul, inv) for a in A}
        D = {b: conjugate(mark(b), U, mul, inv) for b in B}
        has_disjoint = False
        for a, b in product(A, B):
            local = orders((A, B, conjugate(a, B, perm, pinv), conjugate(b, A, perm, pinv)))
            actual = orders((U, V, C[a], D[b]))
            clash = {perm(a,y) for y in B}.isdisjoint(perm(b,x) for x in A)
            has_disjoint |= clash
            u, v, r, x, y, p, q, d, j, l = local
            i1 = t if b in A else s
            i2 = t if a in B else s
            i3 = s if clash else t
            predicted = (t*u**N, t*v**N, t*r**N, t*x*r**m, i1*y*u**m,
                         i2*p*v**m, t*q*r**m, i3*d*r**m, i2*j*r**m, i1*l*r**m)
            check(actual == predicted, (N, a, b, actual, predicted))
            check(ratio(actual) == ratio(local)*Fraction(t,i3), "wrong amplification")
            check((ratio(actual) > 1) == (clash and ratio(local)*t > s),
                  "wrong strict test")
            cases += 1
            separated += int(clash)
            overlap_outside += int(not clash and a not in B and b not in A)
            violations += int(ratio(actual) > 1)
        ab = {perm(x,y) for x in A for y in B}
        ba = {perm(y,x) for x in A for y in B}
        check((ab != ba) == has_disjoint, "bad nonpermutability test")
    return cases, separated, overlap_outside, violations


def matrix_cosets(q, n):
    """No wreath-order formulas enter the ten counts below."""
    zero = (0,0,0)
    X = {(i,0,0) for i in range(q)}
    Y = {(0,i,0) for i in range(q)}
    a, b = (1,0,0), (0,1,0)
    def mul(x, y):
        r,s,u = x
        v,w,z = y
        return ((r+v)%q, (s+w)%q, (u+z+r*w)%q)
    rows = ((X,zero),(Y,zero),(Y,a),(X,b))
    # For each combination of marked positions, check g*c_old in c_new*H.
    valid = {}
    for here, there in product((False, True), repeat=2):
        cells = []
        for H, c in rows:
            left = {mul(c if here else zero, h) for h in H}
            right = c if there else zero
            cells.append({g for g in product(range(q), repeat=3) if mul(g,right) in left})
        valid[here,there] = orders(cells)
    got = tuple(sum(prod(valid[i == 0, (i-k)%n == 0][j] for i in range(n))
                    for k in range(n)) for j in range(len(COLUMNS)))
    check(got == (n*q**n,n*q**n,n,n,q**(n-1),q**(n-1),n,1,1,1), (q,n,got))
    check(ratio(got) == Fraction(n,q*q), (q,n,"ratio"))
    return got


def main():
    S = list(permutations(range(3)))
    D = [tuple((i*r+j)%4 for i in range(4)) for r,j in product([1,-1],range(4))]
    actions = [(cyclic(n),lambda p:p) for n in [1,2,3]]
    actions += [(S,lambda p:p), (cyclic(2),lambda p:(0,1+p[0],1+p[1])),
                (cyclic(2),lambda p:p+(2,)), (cyclic(4),lambda p:cyclic(2)[p[0]%2])]
    checks = [check_action(K,T,act) for K in (S,D) for T,act in actions]
    A, B = {S[0],(1,0,2)}, {S[0],(0,2,1)}
    for n in [7,8,9]:
        result = check_action(S,cyclic(n),lambda p:p,[(A,B)])
        check(result[-1] == int(n > 8), ("S3 threshold", n, result))
        checks.append(result)
    c, e, o, v = map(sum,zip(*checks))
    check(e and o and v, "missing test branch")
    print(f"Wreath products: {c:,} cases, {e} disjoint, {o} overlapping with both marks "
          f"outside the opposite subgroup, {v} violations")
    cases = [(q,n) for q in [2,3,4,5,6] for n in (1,q*q-1,q*q,q*q+1,q**3)]
    for q,n in cases:
        h = matrix_cosets(q,n)
        if (q,n) == (3,27):
            print("q=3, n=27:", h, "ratio", ratio(h))
    print(f"Matrix cosets: {len(cases)} instances including composite moduli")
    check(six_pairs(4,30) == (0,set()), "S4")
    count, results = six_pairs(5,156)
    check(count and Fraction(16,15) in results, "S5")
    print("PASS: finite checks only")


if __name__ == "__main__":
    main()
