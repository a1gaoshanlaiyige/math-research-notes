"""Exact checks for EIGHT.md. All integer and Fraction arithmetic."""
from fractions import Fraction as F
from math import comb
from itertools import combinations


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def check_binomial(r):
    def c(i):
        return comb(r, i) if 0 <= i <= r else 0

    def M(i):
        return r*c(i)-c(i+1) if 1 <= i <= r else 0

    for i in range(2, r+1):
        require(M(i)*(i*i-1) == M(i-1)*i*(r-i+1), ("hook", r, i))
    for t in range(r//2+1):
        require(M(t+1) >= M(r+1-t) >= M(r+2-t), ("ordering", r, t))
        require(M(r+1-t)*(r+2-t) == (r+1)*t*c(t), ("ratio", r, t))

    best = F(0)
    for a in range(r//2):
        p = F(2*sum(c(i) for i in range(a+1)), 2**r)
        den = max(p, 1-p)
        delta = c(a+1)-c(a)
        skip = c(a+1)+c(a+2)-c(a)-c(a-1)
        require(0 < p < 1 and delta >= 1, ("cut", r, a))
        for n, ell in ((r, 0), (r+5, 3)):
            def P(i):
                return n*(c(i+1)+c(i-1))-c(i+2)-c(i-2)-ell*c(i)
            actual = sum((int(min(i, r-i) <= a)-p)*P(i) for i in range(r+1))
            expected = 2*(n*delta-skip+(1-p)*(r+1-n))
            require(actual == expected, ("summation", r, a))
            if n == r:
                best = max(best, 2+actual/den)
    return best


def check_weight_table():
    weights = {2: [1, 1, 1, -1, 0], 3: [1, 1, -1, 0, -1],
               4: [-1, -1, 1, 0, -1], 5: [-3, 0, 0, 1, 1],
               6: [1, -1, 0, 1, 1]}
    for p, row in weights.items():
        for q, w in enumerate(row):
            require(w <= 1, ("large weight", p, q))
            for j in range(2, min(6-p, q+1)+1):
                require(w+weights[p+j][q+1-j] <= 0, ("pair", p, q, j))
    blocks = {p: sum(w*comb(4, q) for q, w in enumerate(row))
              for p, row in weights.items()}
    require((blocks[2]+blocks[6], blocks[3]+blocks[5], blocks[4]) == (9, 0, 0),
            "weight coefficients")
    removed = sum((weights[2][q]+weights[6][4-q])*comb(4, q+1)
                  for q in range(4))
    require(removed == 22, "removed dimensions")


def check_projection(r, q):
    # Sparse vectors in V tensor exterior^q W, with one extra V direction r.
    def add(x, key, value):
        x[key] = x.get(key, 0)+value
        if not x[key]:
            del x[key]

    def project(x, degree):
        out = x.copy()
        wedge = {}
        for (i, u), coeff in x.items():
            if i != r and i not in u:
                word = tuple(sorted((i,)+u))
                add(wedge, word, coeff*(-1)**word.index(i))
        for word, coeff in wedge.items():
            for j, i in enumerate(word):
                add(out, (i, word[:j]+word[j+1:]), -coeff*F((-1)**j, degree+1))
        return out

    def contract(x, i):
        return {(j, tuple(v for v in u if v != i)): coeff*(-1)**u.index(i)
                for (j, u), coeff in x.items() if i in u}

    def norm2(x):
        return sum(z*z for z in x.values())

    # Test coordinate projections and one dense rational vector at every degree.
    keys = [(i, u) for i in range(r+1) for u in combinations(range(r), q)]
    cases = [{key: 1} for key in keys]
    cases.append({key: F((17*j+5) % 23-11, 3) for j, key in enumerate(keys)})
    for raw in cases:
        x = project(raw, q)
        require(project(x, q) == x, "idempotence")
        lhs = sum(norm2(project(contract(x, i), q-1)) for i in range(r))
        rhs = q*norm2(x)-sum(z*z for (i, u), z in x.items() if i != r)*F(1, q)
        require(lhs == rhs, ("projection", r, q))
    return len(cases)


if __name__ == "__main__":
    check_weight_table()
    best = {r: check_binomial(r) for r in range(2, 34)}
    require(best[2] == 4 and best[3] == F(20, 3), "small ranks")
    minimum = min((best[r]/2**r, r) for r in range(5, 32))
    require(minimum == (F(441, 400), 6), "finite range")
    for r in [32, 33]:
        require(7*r*comb(r, r//2)**2 >= 4*4**r, ("central coefficient", r))
    count = sum(check_projection(r, q) for r in range(2, 8) for q in range(2, r+1))
    print(f"PD8: r=2..33, special r=4 weights, min for r=5..31 is {minimum[0]}")
    print(f"Checked {count} projected contractions over Q")
