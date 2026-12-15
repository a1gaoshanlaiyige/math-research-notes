"""Finite checks of §§1–3 of tate/common-independence-and-spanning.md.
Run with Python 3.10+ (standard library). No proof of the general theorem,
complexity bound, or prime-power corollary is implied. Sets are integer masks.
"""
from collections import Counter
from random import Random


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def bits(mask):
    while mask:
        x = mask & -mask
        yield x
        mask ^= x


def solve(E, ci, cs):
    """The search sees only E and joint Boolean answers. Keep an audit log."""
    log = []

    def active(I, W):
        # Lemma 2. Check the entire complement even for a restricted W.
        for x in bits(E ^ I):
            if ci(I | x):
                return I | x, None

        def dual(J):
            return cs(E ^ J)

        B = 0
        for x in bits(E ^ I):
            if dual(B | x):
                B |= x
        U = B & W
        for z in bits(E ^ I ^ B):
            while U and dual((B ^ U) | z):
                S = U
                while S.bit_count() > 1:
                    left = 0
                    for _ in range(S.bit_count() // 2):
                        left |= S & -S
                        S ^= S & -S
                    if dual((B ^ left) | z):
                        S = left
                U ^= S
        log.append(("active", I, W, W ^ U))
        return None, W ^ U

    def stage(I):
        direct, roots = active(I, E ^ I)
        if direct is not None:
            return direct, 0, "direct"
        unseen = E ^ roots
        Z = unseen ^ I
        paths = {s: s for s in bits(roots)}
        level = roots
        depth = 0
        while level:
            depth += 1
            new = 0
            for w in bits(level):
                K = I ^ paths[w]
                if w & I:
                    direct, found = active(K, unseen & Z)
                    if direct is not None:
                        return direct, depth - 1, "shifted"
                else:
                    found = 0
                    for y in bits(unseen & I):
                        if ci(K ^ y):
                            found |= y
                for x in bits(found):
                    paths[x] = paths[w] | x
                unseen ^= found
                new |= found
            # Equation (2): all consecutive-level pairs, not just tree edges.
            for u in bits(level):
                for v in bits(new):
                    J = I ^ (paths[u] | paths[v])
                    if J.bit_count() == I.bit_count() + 1 and ci(J):
                        return J, depth, "pair"
            level = new
        return None, max(0, depth - 1), "stop"

    I = 0
    while True:
        J, depth, reason = stage(I)
        log.append((reason, I, J, depth))
        if J is None:
            return I, log
        I = J


def labelled_bases(n):
    # Nonempty families in each uniform layer, filtered by basis exchange.
    for r in range(n + 1):
        layer = [s for s in range(1 << n) if s.bit_count() == r]
        for family in range(1, 1 << len(layer)):
            B = {s for i, s in enumerate(layer) if family >> i & 1}
            if all(any((a ^ x ^ y) in B for y in bits(b & ~a))
                   for a in B for b in B for x in bits(a & ~b)):
                yield B


def tables(n, bases):
    return ([any(not (s & ~b) for b in bases) for s in range(1 << n)],
            [any(not (b & ~s) for b in bases) for s in range(1 << n)])


def binary_tables(rows):
    # Exhaustive GF(2) subset ranks by ordinary elimination.
    def rank(s):
        pivots = {}
        for bit in bits(s):
            x = rows[bit.bit_length() - 1]
            while x:
                k = x.bit_length()
                if k not in pivots:
                    pivots[k] = x
                    break
                x ^= pivots[k]
        return len(pivots)

    ranks = [rank(s) for s in range(1 << len(rows))]
    return ([r == s.bit_count() for s, r in enumerate(ranks)],
            [r == ranks[-1] for r in ranks])


def check(first, second, stats, case):
    a, b = first
    c, d = second
    E = len(a) - 1
    counts = [0, 0]

    def ci(s):
        counts[0] += 1
        return a[s] and c[s]

    def cs(s):
        counts[1] += 1
        return b[s] and d[s]

    result, log = solve(E, ci, cs)
    optimum = max(s.bit_count() for s in range(E + 1) if a[s] and c[s])
    require(a[result] and c[result] and result.bit_count() == optimum, case)
    for reason, I, J, value in log:
        require(a[I] and c[I], (case, I))
        stats[reason] += 1
        if reason == "active":
            require(not any(a[I | x] and c[I | x] for x in bits(E ^ I)), case)
            expected = sum(x for x in bits(J) if a[I | x] or c[I | x])
            require(expected == value, (case, I, J, value, expected))
        else:
            stats["max_depth"] = max(stats["max_depth"], value)
            if J is not None:
                require(a[J] and c[J] and J.bit_count() == I.bit_count() + 1,
                        (case, reason, I, J))
    stats["pairs"] += 1
    stats["CI"] += counts[0]
    stats["CS"] += counts[1]
    stats["max_queries"] = max(stats["max_queries"], sum(counts))
    return [(r, I, J, depth) for r, I, J, depth in log if r != "active"]


def main():
    mats = [tables(5, B) for B in labelled_bases(5)]
    require(len(mats) == 406, len(mats))
    stats = Counter()
    for i, first in enumerate(mats):
        for j, second in enumerate(mats):
            check(first, second, stats, (i, j))
    require(stats["pairs"] == 164836 and stats["active"] > 0, "Incomplete pair loop")
    print("labelled n=5", dict(sorted(stats.items())))

    # For M and its dual, every spanning query is a CI query on a complement.
    # Compare with an explicit dual built by complementing every basis.
    dual_calls = 0
    for bases in labelled_bases(5):
        E = 31
        first = tables(5, bases)[0]
        second = tables(5, {E ^ b for b in bases})[0]

        def joint(s):
            nonlocal dual_calls
            dual_calls += 1
            return first[s] and second[s]

        result, _ = solve(E, joint, lambda s: joint(E ^ s))
        optimum = max(i.bit_count() for i in range(32) if first[i] and second[i])
        require(first[result] and second[result] and result.bit_count() == optimum,
                "Incorrect dual-pair solution")
    print("dual pairs n=5: 406, CI-only queries:", dual_calls)

    # A bipartite path: the first six disjoint edges must all be replaced.
    edges = [(i + 1, i) for i in range(6)] + [(i, i) for i in range(7)]
    first, second = [binary_tables([1 << e[k] for e in edges]) for k in (0, 1)]
    stats = Counter()
    trace = check(first, second, stats, "path")
    require(("pair", 63, 8128, 6) in trace, trace)
    print("path n=13", dict(sorted(stats.items())), trace)

    seed = 20261215
    rng = Random(seed)
    stats = Counter()
    for i in range(128):
        rows = [[rng.getrandbits(rng.randrange(5, 10)) for _ in range(12)]
                for _ in range(2)]
        check(binary_tables(rows[0]), binary_tables(rows[1]), stats, (i, rows))
    print("binary n=12 seed", seed, dict(sorted(stats.items())))


if __name__ == "__main__":
    main()
