"""Exact finite checks for SIX.md, over the integers."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb
from random import Random


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def check_linear_tail(k, power=None):
    if power is None:
        power = k
    # Explicit monomial resolution for m^power. A label is a degree-power monomial
    # (sorted variable indices) and j-1 distinct indices below its last one.
    labels = [[((), ())]]+[[] for _ in range(k)]
    for mon in combinations_with_replacement(range(k), power):
        for j in range(1, mon[-1]+2):
            labels[j].extend((mon, sub) for sub in combinations(range(mon[-1]), j-1))

    def boundary(label):
        mon, sub = label
        if not sub:
            yield 1, mon, ((), ())
            return
        for pos, v in enumerate(sub):
            rest = sub[:pos]+sub[pos+1:]
            sign = (-1)**pos
            yield sign, (v,), (mon, rest)
            other = tuple(sorted(mon[:-1]+(v,)))
            if not rest or rest[-1] < other[-1]:
                yield -sign, (mon[-1],), (other, rest)

    for j in range(1, k+1):
        # Degree power+j-1 strand of (1-t)^k H(S/m^power).
        n = power+j-1
        count = sum((-1)**(j+n-d)*comb(k+d-1, d)*comb(k, n-d)
                    for d in range(power) if n-d <= k)
        require(len(labels[j]) == count, ("degree", k, j))
        valid = set(labels[j-1])
        for basis in labels[j]:
            double = Counter()
            for sign, x, image in boundary(basis):
                require(image in valid, (k, j, basis, image))
                require(len(x) == (power if j == 1 else 1), ("degree of map", j))
                if j > 1:
                    for sign2, y, target in boundary(image):
                        double[tuple(sorted(x+y)), target] += sign*sign2
            require(not any(double.values()), ("boundary squared", k, j, basis))
    return sum(map(len, labels))


def sign_check():
    # For D^2=0 verify delta_(j-1) delta_j=0 and the two changes in §4.1.
    rng = Random(97)
    def draw():
        return [[rng.randrange(-5, 6) for _ in range(4)] for _ in range(4)]
    def times(a, b):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]
    def sub(a, b, s=1):
        return [[x-s*y for x, y in zip(r, t)] for r, t in zip(a, b)]
    for j in range(1, 7):
        D = draw()
        for i in range(4):
            for h in range(4):
                if not (i < 2 <= h):
                    D[i][h] = 0
        def delta(p, index):
            return sub(times(D, p), times(p, D), (-1)**index)
        p, q, v = draw(), draw(), draw()
        e = rng.randrange(2, 8)
        newp = sub(p, v, e)
        newq = sub(q, delta(v, j))
        require(delta(newq, j-1) == delta(q, j-1), ("preceding equation", j))
        require(sub(delta(newp, j), newq, e) == sub(delta(p, j), q, e),
                ("current equation", j))


def hopf():
    # Tensor product of five Hopf models and one trivial circle.
    # Each S^2 base factor has square-zero generator. A single factor
    # has 1,u,c,cu, d(u)=c. Its cohomology basis is 1,cu and
    # contraction of cu is the boundary c. Only the sixth circle survives.
    # Encode a monomial by (base mask, exterior mask). For a Hopf
    # factor only equal bits (0,0) and (1,1) give cohomology generators.
    def differential(c, w):
        return {(c | bit, w ^ bit): (-1)**((w & (bit-1)).bit_count())
                for bit in (1, 2, 4, 8, 16) if w & bit and not c & bit}
    basis = {(w & 31, w) for w in range(64)}
    images = [set() for _ in range(6)]
    for c, w in basis:
        require(not differential(c, w), "closed representative")
        for i in range(6):
            bit = 1 << i
            if w & bit:
                target = (c, w ^ bit)
                if target in basis:
                    images[i].add(target)
                else:
                    sign = (-1)**((w & (bit-1)).bit_count())
                    require(differential(c ^ bit, w) == {target: sign}, "boundary witness")
    require([len(img) for img in images] == [0, 0, 0, 0, 0, 32], "five Hopf factors")


def constants():
    counts = [1]
    for m in range(1, 6):
        counts.append(1+sum(comb(nu+5, 5)*counts[m-nu+1] for nu in range(2, m+2)))
    require(counts == [1, 22, 519, 12258, 289507, 6837496], "word counts")
    require(2*counts[-1] == 13674992, "rank constant")
    for j in reversed(range(1, 6)):
        for l in range(6-j):
            for nu in range(2, l+2):
                prev = l+1-nu
                require(0 <= prev < 5-j and prev+nu-1 == l, "inductive cost")
    for nu in range(2, 7):
        require(0 <= 6-nu <= 4 and (6-nu)+(nu-1) == 5, "last cost")
    print("Word counts:", counts)
    flag = [1]
    for l in range(1, 6):
        flag.append(flag[-1]+sum(comb(6-l+nu-1, nu)*flag[l+1-nu]
                                       for nu in range(2, l+2)))
    require(flag == [1, 16, 196, 1547, 7058, 15876], "flag counts")
    require(2*flag[-1] == 31752, "flag rank constant")
    for j in range(1, 6):
        for l in range(6-j):
            require(j+1 <= 6-l, "available variables")
    print("Flag counts:", flag)


if __name__ == "__main__":
    print("Free generators checked:", sum(check_linear_tail(k) for k in range(1, 7)))
    print("Flag generators checked:", sum(check_linear_tail(k, 6) for k in range(1, 7)))
    constants()
    sign_check()
    hopf()
    print("Six matrix sign tests and the five-direction example passed")
