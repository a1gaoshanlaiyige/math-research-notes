"""Finite tests of localization and directed reachability in LOCAL17.md."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb
from hyperplane_check import rank


def graph(rows):
    k = len(rows)
    edges = [(i, k+j) for i, line in enumerate(rows) for j in line]
    all_rows = frozenset(range(k))
    all_cols = frozenset(range(k, 2*k))
    q = 1 << len(edges)
    adj = [[] for _ in range(2*k)]
    for h, (i, j) in enumerate(edges):
        adj[i].append((j, 1 << h))
        adj[j].append((i, 1 << h))

    @lru_cache(None)
    def block(A, J):
        def vectors():
            for i in A:
                for m in range(q):
                    yield {j*q+m-b: (-1)**((m & (b-1)).bit_count())
                           for j, b in adj[i] if j in J and m & b}
        return rank(vectors())

    def inc(i, A, J):
        return block(A | {i}, J)-block(A, J)

    def reaches(i, A, J, boundary):
        # Partition the expanded graph once for each row and set of constraints.
        allowed = A | J | {i}
        components = {}
        touches = 0
        for root in range(q):
            if (i, root) not in components:
                todo = [(i, root)]
                seen = set(todo)
                while todo:
                    v, m = todo.pop()
                    for u, b in adj[v]:
                        nxt = (u, m ^ b)
                        if u in allowed and (v < k) == bool(m & b) and nxt not in seen:
                            todo.append(nxt)
                            seen.add(nxt)
                proj = frozenset(x for x, _ in seen)
                for x in seen:
                    components[x] = proj
            # Ordinary directed search in the initial orientation with no flips.
            reached, todo = {i}, [i]
            while todo:
                v = todo.pop()
                for u, b in adj[v]:
                    if u in allowed and (v < k) == bool(root & b) and u not in reached:
                        reached.add(u)
                        todo.append(u)
            assert reached == components[(i, root)]
            touches += int(bool(reached & boundary))
        return touches

    count = 0
    for i in range(k):
        dist = {i: 0}
        frontier = [i]
        for v in frontier:
            for u, _ in adj[v]:
                if u not in dist:
                    dist[u] = dist[v]+1
                    frontier.append(u)
        for s in (1, 2, 3):
            J = frozenset(j for j in all_cols if dist.get(j, 99) < 2*s)
            avg = F()
            for z in range(k):
                for seq in combinations(all_rows-{i}, z):
                    A = frozenset(seq)
                    B = frozenset(h for h in A if dist.get(h, 99) <= 2*s)
                    D = frozenset(h for h in B if dist[h] < 2*s)
                    lo, hi = inc(i, B, J), inc(i, D, J)
                    assert lo <= inc(i, A, all_cols) <= hi
                    touched = reaches(i, B, J, B-D)
                    assert hi-lo <= touched
                    # A is the set of earlier rows under a uniform permutation.
                    avg += F(touched, q*k*comb(k-1, z))
                    count += q
            l = s//2
            assert avg <= F(6, (l+1)*(2*s-2*l+4))
            assert avg <= F(3, 2*(s+1))
    print(k, 'rows,', len(edges), 'edges, oriented checks', count)


if __name__ == '__main__':
    graph([[0, 1], [0, 1]])
    graph([[0, 1], [1, 2], [0, 2]])
    graph([[0, 1, 2], [0, 1, 2], [0, 1, 2]])
    graph([[0, 1], [1, 2, 3], [2, 3], [0]])
    p = F(1)
    for j in range(11):
        assert p <= F(4, j+4)
        assert 1-(1-p/2)**3 <= F(3, 2)*(1-(1-p/2)**2)
        p = 1-(1-p/2)**2
    for s in range(1, 1001):
        l = s//2
        assert F(6, (l+1)*(2*s-2*l+4)) <= F(12, s*s)
    print('Local rank, reachability and branching checks passed.')
