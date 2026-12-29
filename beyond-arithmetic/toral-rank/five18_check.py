"""Checks for FIVE18.md. Uses rational intervals and finite tree enumeration."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb


def algebraic_intervals():
    # Largest root. The map minus identity is decreasing on [.877,1],
    # since 4*x**3*(1-x**4/2)**3 is decreasing there and below one.
    f = lambda x: 1 - (1 - x**4 / 2)**4 / 2 - x
    x = Q('.877')
    assert 5*x**4 > 2 and 4*x**3*(1-x**4/2)**3 < 1
    u, U = Q('.877490874948653784891'), Q('.877490874948653784892')
    assert x < u < U < 1 and f(u) > 0 > f(U)
    c, C = u**4 / 2, U**4 / 2
    l, L = 1-C, 1-c
    p = [comb(4, j)*c**j*l**(4-j)/(2*U) for j in range(5)]
    P = [comb(4, j)*C**j*L**(4-j)/(2*u) for j in range(5)]
    w = [comb(5, j)*c**j*l**(5-j) for j in range(6)]
    W = [comb(5, j)*C**j*L**(5-j) for j in range(6)]
    assert P[1] < Q(1, 4) and P[3] < Q(7, 128) and P[4] < Q(77, 2048)
    assert sum(P[1:]) < 1
    for i in range(2, 6):
        assert i*w[i] <= 5*U**5*P[i-1] and i*W[i] >= 5*u**5*p[i-1]

    def tangency(y, b):
        z = 1-y**4
        return z/(4*y**3) - 3*(1-y) + 2*b[1]*z + b[2]*z**2

    y, Y = Q('.872097710747989073'), Q('.872097710747989075')
    assert tangency(y, p) > 0 > tangency(Y, P)
    a, A = 1-Y**4, 1-y**4
    t = (1-Y-P[1]*A-P[2]*A**2)/(P[3]*A**3)
    T = (1-y-p[1]*a-p[2]*a**2)/(p[3]*a**3)
    assert Q('.72868341') < t < T < Q('.72868342')
    assert 0 < a < A < 1-(L/u)**4
    # The bracket 5*z-4*(1-y**5) is positive on this interval.
    assert 5*a-4*(1-y**5) > 0
    loss_lo = u**5*(5*a-4*(1-y**5)) - W[2]*A**2 - W[3]*A**3 - T*W[4]*A**4
    loss_hi = U**5*(5*A-4*(1-Y**5)) - w[2]*a**2 - w[3]*a**3 - t*w[4]*a**4
    free_lo, free_hi = 1-U**5+sum(w[2:]), 1-u**5+sum(W[2:])
    assert Q('.94419533274') < free_lo < free_hi < Q('.94419533276')
    assert Q('.00068198544') < loss_lo < loss_hi < Q('.00068198545')
    assert Q('.94351334730') < free_lo-loss_hi < free_hi-loss_lo < Q('.94351334731')
    return free_lo, loss_hi


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(Q, row))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in basis:
                basis[j] = [a/v[j] for a in v]
                break
            v = [a-v[j]*b for a, b in zip(v, basis[j])]
    return len(basis)


def enumerate_tree():
    # Column 0 has two neighboring rows. Each has two other columns.
    # Each other column in turn has one leaf row. The edge index is
    # the position in the exterior monomial. All 2**10 masks are used.
    edges = [(0, 0), (1, 0), (0, 1), (0, 2), (1, 3), (1, 4),
             (2, 1), (3, 2), (4, 3), (5, 4)]
    m = len(edges)
    connected = {('r', i): [] for i in range(6)}
    connected.update({('c', j): [] for j in range(5)})
    for e, (i, j) in enumerate(edges):
        connected['r', i].append((('c', j), e))
        connected['c', j].append((('r', i), e))

    def degree(i, mask):
        # Starting at a row copy, perform the decreasing truth iteration
        # down the tree. For leaf columns the 'all' is vacuously true.
        def passes(col, prev):
            return all(any(passes(b, child) for b, f in connected[child]
                           if b != col and (mask >> f) & 1)
                       for child, e in connected[col]
                       if child != prev and not (mask >> e) & 1)
        row = ('r', i)
        return sum(passes(col, row) for col, e in connected[row] if (mask >> e) & 1)

    degrees = [[degree(i, mask) for mask in range(1 << m)] for i in range(6)]
    for d in degrees:
        for mask in range(1 << m):
            for e in range(m):
                assert d[mask] <= d[mask | (1 << e)]

    forced_count = 0
    for mask in range(1 << m):
        # Explore one column copy and compute the signed coefficient matrix.
        masks = {('c', 0): mask}
        queue = [('c', 0)]
        mat = [[0]*5 for _ in range(6)]
        for parent in queue:
            a = masks[parent]
            for child, e in connected[parent]:
                if child in masks or ((a >> e) & 1) != (parent[0] == 'r'):
                    continue
                masks[child] = a ^ (1 << e)
                queue.append(child)
                i, j = edges[e]
                mat[i][j] = (-1)**((a & ((1 << e)-1)).bit_count())

        @lru_cache(None)
        def forced(j, prev):
            return any(all(forced(b, i) for b in range(5) if b != j and mat[i][b])
                       for i in range(6) if i != prev and mat[i][j])

        keep = [mat[i] for i in range(6)
                if ('r', i) in masks and degrees[i][masks['r', i]] <= 1]
        killed = rank(keep) == rank(keep+[[1, 0, 0, 0, 0]])
        assert killed == forced(0, -1)
        forced_count += killed
    # One child row blocks with probability (1/2)*(1-1/4)**2.
    assert Q(forced_count, 1 << m) == 1-(1-Q(1, 2)*Q(3, 4)**2)**2


if __name__ == '__main__':
    free, loss = algebraic_intervals()
    enumerate_tree()
    print('Tree and rational checks passed.')
    print('Free, loss, actual lower bound (rounded):',
          *(f'{float(v):.12f}' for v in (free, loss, free-loss)))
