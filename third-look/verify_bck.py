"""Finite certificates for the BCK and nine-bit BoolBCK lower construction.

Python 3.9+, standard library. Run python3 verify_bck.py. Checks all target
clauses on the listed instances, not arbitrary dimension or the asymptotics.
Variables and entire assignments are shared across all clauses being tested.
"""

from itertools import combinations, product

P = ("00211222", "22122111", "10201222", "02020000", "21212222", "12120000")
Q = ("11000000", "01010000", "21112111", "10101111", "00001111", "21002111")
R = (0, 1, 3, 2, 6, 4)
WORDS = {
    "000000": "121212",
    "000011": "212120",
    "011000": "120212",
    "100111": "021202",
    "110000": "202121",
    "110011": "202120",
    "111100": "202021",
    "111111": "020202",
    "210012": "102120",
    "211112": "102020",
}
BCK = {"021", "102", "120", "201", "210"}
IDENTITY = "100010001"
ONE_HOT = {"0": "100", "1": "010", "2": "001"}


def require(test, msg):
    if not test:
        raise ValueError(msg)


def boolean_predicate(word):
    return word != IDENTITY and all(
        word[3 * i : 3 * i + 3].count("1") == 1 and word[i::3].count("1") == 1
        for i in range(3)
    )


BOOL_BCK = {w for w in map("".join, product("01", repeat=9)) if boolean_predicate(w)}


def check_tables():
    require(len(BOOL_BCK) == 5 and len(BCK) == 5, "Predicate size")
    for x in map("".join, product("012", repeat=3)):
        require((x in BCK) == ("".join(map(ONE_HOT.get, x)) in BOOL_BCK), "Boolean encoding")
    require(R[0] == 0 and all(R[1:]), "Mask isolation")

    def cycle(vertices, edges, bad):
        for t in range(6):
            a, b = (t, (t + 1) % 6) if t % 2 == 0 else ((t + 1) % 6, t)
            triple = vertices[a] + vertices[b] + edges[t]
            require(triple == "012" if t == bad else triple in BCK, "Cycle coloring")

    for state in range(8):
        cycle([p[state] for p in P], [q[state] for q in Q], 5 if state == 0 else None)
    completions = {}
    words_seen = set()
    for t, b in product(range(6), range(8)):
        edges = "".join(Q[t][b | mask] for mask in R)
        cycle(WORDS[edges], edges, None)
        words_seen.add(edges)
        completions[t, b] = WORDS[edges]
    require(words_seen == set(WORDS) and len(WORDS) == 10, "Completion coverage")
    print("Predicates: 27 color words, 512 bit words. Cycle tests: 48 + 288.")
    return completions


def folds(left_count, right_count, edges, target, secondary):
    """Fold by local neighborhoods; reflect to move edge 5 to edge 0."""
    a0, b0 = edges[target]
    left = [0 if a == a0 else 4 if (a, b0) in edges else 2 for a in range(left_count)]
    right = [5 if b == b0 else 1 if (a0, b) in edges else 3 for b in range(right_count)]
    images = left + right
    if secondary:
        images = [(-i) % 6 for i in images]
    cycle = {frozenset((i, (i + 1) % 6)): i for i in range(6)}
    mapped = [cycle[frozenset((images[a], images[left_count + b]))] for a, b in edges]
    require(
        [e for e, i in enumerate(mapped) if i == (0 if secondary else 5)] == [target],
        "Edge was not isolated",
    )
    return images, mapped


def verify_instance(name, graph, k, completions):
    na, nb, edges = graph
    m = len(edges)
    require(m and len(set(edges)) == m, "Need distinct edges")
    require(all(0 <= a < na and 0 <= b < nb for a, b in edges), "Invalid endpoints")
    neighbors = [{b for a, b in edges if a == i} for i in range(na)]
    require(all(len(x & y) <= 1 for x, y in combinations(neighbors, 2)), "Four-cycle")
    maps = {(e, s): folds(na, nb, edges, e, s) for e, s in product(range(m), (False, True))}
    grid = list(product(range(m), repeat=k))
    slices = {}
    defaults = ["1"] * len(grid)
    clauses = []
    targets = []
    for j in range(k):
        for c, point in enumerate(grid):
            key = (j, point[:j] + point[j + 1 :])
            if key not in slices:
                slices[key] = len(defaults)
                defaults.extend("0" * na + "2" * nb)
            start = slices[key]
            a, b = edges[point[j]]
            clauses.append((start + a, start + na + b, c))
            targets.append((j, point))
    n, t = len(defaults), len(clauses)
    require(
        n == m**k + k * m ** (k - 1) * (na + nb) and t == len(set(clauses)) == k * m**k,
        "Variable or clause count",
    )

    def check(values, bad):
        # Each index gets one global triple of Boolean variables. No local repair.
        bits = [ONE_HOT[x] for x in values]
        for row, (a, b, c) in enumerate(clauses):
            triple = values[a] + values[b] + values[c]
            matrix = bits[a] + bits[b] + bits[c]
            if row == bad:
                require(triple == "012" and matrix == IDENTITY, "Missing exception")
            else:
                require(triple in BCK and matrix in BOOL_BCK, "Unexpected exception")

    check(defaults, None)
    for bad, (i, special) in enumerate(targets):
        selected = [maps[e, j != i] for j, e in enumerate(special)]
        values = [None] * n
        for c, point in enumerate(grid):
            mask = 0
            for j, edge in enumerate(point):
                if j != i:
                    mask |= R[selected[j][1][edge]]
            values[c] = Q[selected[i][1][point[i]]][mask]
        for (j, fixed), start in slices.items():
            # Insert a dummy edge at the free coordinate; it is never read.
            point = fixed[:j] + (None,) + fixed[j:]
            mask = 0
            for h, edge in enumerate(point):
                if h != j and h != i:
                    mask |= R[selected[h][1][edge]]
            if i == j:
                word = [p[mask] for p in P]
            else:
                word = completions[selected[i][1][point[i]], mask]
            for v, image in enumerate(selected[j][0]):
                values[start + v] = word[image]
        check(values, bad)
    print(
        f"{name}, k={k}: n={n}, bits={3 * n}, clauses={t}, "
        f"all {t} witnesses and a satisfying assignment passed both predicates."
    )
    return t, t * (t + 1)


def affine_prime(q):
    # Points (x,y), nonvertical lines (slope,intercept). Used only for q=2,3.
    require(q in (2, 3), "Only prime fields of orders 2 and 3 here")
    return (
        q * q,
        q * q,
        [(q * x + (s * x + b) % q, q * s + b) for x, s, b in product(range(q), repeat=3)],
    )


def main():
    completions = check_tables()
    instances = [
        ("single edge", (1, 1, [(0, 0)]), 1),
        ("forest with isolates", (4, 4, [(0, 0), (1, 0), (1, 1), (2, 2)]), 3),
        ("six-cycle", (3, 3, [(a, (a + d) % 3) for a in range(3) for d in (0, 1)]), 2),
        ("affine F2", affine_prime(2), 3),
        ("affine F3", affine_prime(3), 2),
    ]
    counts = [verify_instance(name, graph, k, completions) for name, graph, k in instances]
    witnesses, tests = map(sum, zip(*counts))
    print(f"PASS: {witnesses} private witnesses, {tests} clause checks per predicate.")


if __name__ == "__main__":
    main()
