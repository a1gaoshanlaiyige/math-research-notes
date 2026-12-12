#!/usr/bin/env python3
"""Exact checks for SECOND.md. Python 3.8+, standard library only."""
import sys
sys.dont_write_bytecode = True
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from check import (A, B, C, G, R, certifies, enumerate_masks, free, key,
                   orbit, reduce_bits, relator_trivial, require, walk)


def inv(w):
    return w[::-1].swapcase()


def gp(n):
    return G*n if n >= 0 else inv(G)*(-n)


def rank(matrix):
    basis = {}
    for row in matrix:
        row = list(map(Fraction, row))
        for j, a in enumerate(row):
            if not a:
                continue
            if j not in basis:
                basis[j] = [x/a for x in row]
                break
            row[:] = [x-a*y for x, y in zip(row, basis[j])]
    return len(basis)


def cover_rank(bits):
    # Edge (r,q) --c--> (r+1, q XOR bits[r,c]); one sheet if bits is None.
    n = 2 if bits else 1
    rows = []
    for start, w in product(range(3*n), R):
        r, q = divmod(start, n)
        v = [0]*(6*n)
        for c in w:
            j = int(c.lower() == 'b')
            if c.isupper():
                r = (r-1) % 3
                q ^= bits[2*r+j] if bits else 0
            v[2*(r*n+q)+j] += 1 if c.islower() else -1
            if c.islower():
                q ^= bits[2*r+j] if bits else 0
                r = (r+1) % 3
        if r*n+q != start:
            return None
        rows.append(v)
    return rank(rows)


def verify_geometry_inputs():
    t, u, z, d = 'AbA', 'AbbA', 'AbAAA', 'aaa'
    require(relator_trivial(G+t*2+inv(G)+'A'))
    require(relator_trivial(inv(z)+u+inv(z)+inv(u)+inv(d)))
    require(free(z+d) == 'Ab' and free(inv(z+d)+u) == 'bA')
    require(free(G+inv(d)) == 'abAA' and free(d+z+d) == 'aab')
    require(cover_rank(None) == 4)
    counts = Counter(cover_rank(b) for b in product((0, 1), repeat=6)
                     if any(b) and b[0] == b[2] == 0)
    require(counts == {7: 7, None: 8})
    print('3-sheet rank 4; connected double lifts:', dict(counts))


@lru_cache(None)
def step(h, v):
    i, j, z = walk(h, v, G)
    return i, j, reduce_bits(z)


def table(left=C, right=B):
    require(set(C) <= set(A) and len(set(map(orbit, left))) == len(left))
    require(all(any(relator_trivial(inv(w)+gp(r)+c)
                    for c in C for r in range(3)) for w in A))
    require(len({key(b+gp(r)) for b in right for r in range(28)}) == len(right)*28)
    for h, v in product(range(42), range(32)):
        i, j, z = walk(h, v, gp(28))
        require((i, j, reduce_bits(z)) == (h, v, 0))
    labels, groups = {}, {}
    # Check coincidence or disjointness directly on the finite table.
    for i, j in product(range(len(left)), range(len(right))):
        w = left[i]+right[j]
        states = set()
        for r in range(28):
            h, v, z = key(gp(r)+w)
            for s in range(28):
                states.add((h, v, z))
                h, v, dz = step(h, v)
                z ^= dz
        label = min(states)
        if label in labels:
            require(states == labels[label])
        else:
            labels[label] = states
        groups.setdefault(label, []).append((i, j))
    require(len(set().union(*labels.values())) == sum(map(len, labels.values())))
    fibres = list(groups.values())
    return fibres


certs = [
 ([(0,7),(3,2),(6,0)], [((14,25),(12,19)),((0,19),(3,25)),((12,7),(14,2))]),
 ([(0,7),(3,2),(6,0)], [((5,20),(2,13)),((2,7),(5,2)),((0,13),(3,20))]),
 ([(6,19),(3,3),(0,0)], [((6,15),(3,22)),((5,19),(2,3)),((2,22),(5,15))]),
 ([(1,8),(4,1),(7,6)], [((7,26),(4,21)),((1,21),(4,26)),((4,8),(7,1))]),
 ([(1,9),(4,14),(2,5)], [((14,9),(12,14)),((1,21),(4,26)),((12,26),(14,21))])
]


def word(cell):
    i, j = cell
    return free(C[i]+B[j])


def free_blocks(fibres):
    out = []
    for f in fibres:
        w = word(f[0])
        if w not in ('A', 'AA', 'BA', 'abbA'):
            continue
        # BA = a g^-1 and abbA = g AbA.
        shifts = {}
        for p in f:
            v = word(p)
            if v == 'bbbbAA':
                require(free(v+inv('ABBBABA')) in R[1]*2 and
                        len(free(v+inv('ABBBABA'))) == len(R[1]))
                v = 'ABBBABA'
            shifts[p] = next((r, s) for r in range(-2, 3) for s in range(-2, 3)
                             if relator_trivial(gp(r)+w+gp(s)+inv(v)))
        out.append(shifts)
    require(len(out) == 4)
    return out


def active(f, x, y):
    return [p for p in f if p[0] in x and p[1] in y]


def projection_fails(f, x, y, side):
    a = active(f, x, y)
    if len(a) != 2:
        return len(a) == 1
    p, q = a
    return p[side] == q[side] and f[p][side] != f[q][side]


def finish(fibres, x, y, i, j):
    forced = set()
    for f in fibres:
        for left, right in [(i, y), (x, j)]:
            a = active(f, left, right)
            if len(a) == 1:
                forced.add(word(a[0]))
        a = active(f, x, y)
        if len(a) == 2:
            p, q = a
            if ((len(x) == 2 and p[0] != q[0]) or
                    (len(y) == 2 and p[1] != q[1])):
                forced.update(map(word, a))
    # Each listed word is then in the commensurator K.
    if 'A' in forced:
        return 'a'
    if 'ABBBABA' in forced:
        require(relator_trivial(gp(-2)+'abbA'+gp(-2)+inv('ABBBABA')))
        return 'AbA'
    if {'AbbA', 'AbAAA'} <= forced:
        return 'index 3'
    if {'bbAA', 'BBBABA', 'AbbbAA'} <= forced:
        ab = free('AbbbAA'+inv('bbAA'))
        aab = free(inv('BBBABA'+G+'bbAA'))
        require(ab == 'Ab' and aab == 'aab' and free(aab+inv(ab)) == 'aaa')
        require(free(G+inv('aaa')) == 'abAA')
        # bA obtained using Ab = a^-1 b, d = a^3 and v=b^2 a^-2.
        require(free('bbAA'+inv('abAA')) == 'bA')
        return 'index 3 (other)'
    for u, v, expr in [
            ('AbbbA', 'aBBBBAAA', G+'AbbbA'+'aBBBBAAA'),
            ('BABA', 'bAA', 'BABA'+G+'bAA')]:
        if {u, v} <= forced:
            require(free(expr) == 'AA')
            return u+' / '+v
    raise ValueError((x, y, i, j, forced))



def extended(bound):
    left = C+'B aa AA ba bA Ba BA BB'.split()
    right = B+'aa aB Ab AB Ba'.split()
    powers = [c*r for r in range(3, bound+1) for c in 'aA']
    left += powers
    right += powers
    for length in range(3):
        for letters in product('aAbB', repeat=length):
            w = free(''.join(letters))
            require(any(free(gp(r)+c) == w for c in left for r in (-1, 0, 1)))
            require(any(free(b+gp(r)) == w for b in right for r in (-1, 0, 1)))
    m, n = len(left), len(right)
    fibres = table(left, right)
    stats = {2: (23, 33, 276, 95), 6: (31, 41, 494, 166)}
    require((m, n, len(fibres)) == stats[bound][:3])
    counts = Counter()
    masks = enumerate_masks(fibres, m, n)
    for mask in masks:
        x = {a for a in range(m) if mask >> a & 1}
        y = {b for b in range(n) if mask >> (m+b) & 1}
        if max(x) < len(C) and max(y) < len(B):
            counts['old'] += 1
            continue
        blocks = [active(f, x, y) for f in fibres]
        if any(len({p[d] for p in f}) == 1 for f in blocks for d in (0, 1)):
            counts['one line'] += 1
            continue
        if len(y) == 4:
            # Separate two columns, then apply the two-line argument.
            part = {b for b in y if right[b] in ('b', 'Bab')}
            require(len(part) == 2)
            require(all(len({b in part for a, b in f}) <= 1 for f in blocks))
            y = part
            blocks = [active(f, x, y) for f in fibres]
            counts['split'] += 1
        forced = set()
        for f in blocks:
            if len(f) == 2 and any(len(side) == 2 and f[0][d] != f[1][d]
                                   for d, side in enumerate((x, y))):
                forced.update(free(left[a]+right[b]) for a, b in f)
        require(forced.intersection({'a', 'A', 'AA'}) or
                ('AB' in forced and free(G+'AB') == 'a') or
                ({'b', 'Bab'} <= forced and free('b'+'Bab'+'B') == 'a'))
        counts['two lines'] += 1
    print('radius 2 and powers to', bound, dict(counts))
    require(len(masks) == stats[bound][3])
    require(counts == {'old':48, 'one line':42 if bound == 2 else 112,
                       'split':1, 'two lines':5 if bound == 2 else 6})


def main():
    verify_geometry_inputs()
    fibres = table()
    require(Counter(map(len, fibres)) ==
            {2:77, 3:19, 4:16, 5:4, 6:3, 7:6, 8:1, 9:1, 10:1, 11:1, 13:1, 14:1})
    known = free_blocks(fibres)
    masks, small = [], []
    used = Counter()
    for mask in enumerate_masks(fibres, len(C), len(B)):
        i = {a for a in range(len(C)) if mask >> a & 1}
        j = {b for b in range(len(B)) if mask >> (len(C)+b) & 1}
        blocks = {frozenset(active(f, i, j)) for f in fibres}
        require(i and j and all(len(f) != 1 for f in blocks))
        masks.append((i, j))
        k = next((k for k, c in enumerate(certs, 1) if certifies(blocks, c)), None)
        if k is None:
            small.append((i, j))
        else:
            used[k] += 1
    require(len(masks) == 48 and len(small) == 24 and len(used) == 5)
    print('certificates', dict(used))
    left = Counter()
    for x, y in masks:
        if min(len(x), len(y)) == 1:
            continue
        for i, j in small:
            if not (i <= x and j <= y):
                continue
            left['nested'] += 1
            if any(projection_fails(f, x, j, 0) or projection_fails(f, i, y, 1)
                   for f in known):
                continue
            left[finish(fibres, x, y, i, j)] += 1
    require(sum(left.values())-left['nested'] == 7)
    print('nested pairs and final exclusions', dict(left))
    extended(2)
    extended(6)
    print('PASS')


if __name__ == '__main__':
    main()
