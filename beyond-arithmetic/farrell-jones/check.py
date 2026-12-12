"""Finite checks accompanying the graph-product argument. Python 3.10+."""
from itertools import combinations, permutations, product


def check(condition, detail):
    if not condition:
        raise AssertionError(detail)


def test_graphs():
    count = labelled = twins = 0
    for n in range(1, 6):
        vertices = range(n)
        edges = list(combinations(vertices, 2))
        for mask in range(1 << len(edges)):
            link = [set() for _ in vertices]
            for k, (v, w) in enumerate(edges):
                if mask >> k & 1:
                    link[v].add(w)
                    link[w].add(v)
            star = [frozenset(link[v] | {v}) for v in vertices]
            classes = list(dict.fromkeys(star))
            blocks = [{v for v in vertices if star[v] == s} for s in classes]
            # Quotient by identical stars. Every block has uniform adjacency.
            for s in classes:
                check(all(b <= s or b.isdisjoint(s) for b in blocks), (mask, s))
            closed = [{i for i, b in enumerate(blocks) if b <= s} for s in classes]
            check(len(set(map(frozenset, closed))) == len(blocks), mask)
            count += 1
            if len(blocks) != n:
                twins += 1
                continue
            for cyclic in product((False, True), repeat=n):
                def key(v):
                    return (-len(link[v]), cyclic[v],
                            tuple(sorted(link[v])) if cyclic[v] else (v,))
                for v, w in permutations(vertices, 2):
                    if star[v] <= star[w]:
                        check(key(w) < key(v), ("twist", v, w))
                    if cyclic[v] and link[v] <= link[w]:
                        check(key(w) <= key(v), ("fold", v, w))
                    if key(w) == key(v):
                        check(cyclic[v] and w not in link[v], ("block", v, w))
                labelled += 1
    print(f"{count} graphs, {twins} with true twins, {labelled} labelled orders")


def test_hnn():
    # S_3 as the lamp. Check the HNN relations in the periodic quotient.
    identity = (0, 1, 2)
    lamps = list(permutations(identity))
    def mult(x, y):
        return tuple(x[i] for i in y)
    for m in range(1, 7):
        def at(i, x):
            return tuple(x if j == i else identity for j in range(m))
        def prod(x, y):
            return tuple(mult(a, b) for a, b in zip(x, y))
        for i in range(m):
            for x in lamps:
                z = at(i, x)
                check(z[-1:] + z[:-1] == at((i + 1) % m, x), (i, x))
                for y in lamps:
                    check(prod(z, at(i, y)) == at(i, mult(x, y)), i)
                    for j in range(m):
                        if j != i:
                            check(prod(z, at(j, y)) == prod(at(j, y), z), (i, j))
        # Folding lamps 0 and m onto position 0 would destroy commutation.
        a, b = at(0, (1, 0, 2)), at(0, (0, 2, 1))
        check(prod(a, b) != prod(b, a), "missed a false quotient")
    print("S_3 windows 1..6, periodic collisions detected in every case")


if __name__ == "__main__":
    test_graphs()
    test_hnn()
