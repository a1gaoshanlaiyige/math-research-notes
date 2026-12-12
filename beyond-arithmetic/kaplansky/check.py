#!/usr/bin/env python3
"""Exact finite checks for NOTE.md. Requires Python 3.8+ and no packages."""
from collections import Counter, defaultdict

# Mathematical data, compressed from Mian & Siddique, Karanos v1.1,
# Karanos/Generated/Witness.lean (SHA 721618a7468c79e7b7ebedab1cae70c9d152827d).
A = [''] + """a A b ab aB Ab bb aba abb aBB AbA Abb abaa abab abbA abbb AbAb Abbb aabaa abaab bbAA ababb abbAA abbAb abbbb AbAA AbAbb bbAAB abaabb abbAbb AbAAb""".split()
B = [''] + """A b B ab AA bA bb BA bAA bbA bbb Bab BBAB bbAA abbab AbAA BAbAA BBAAA BBABA BBBAB abbbbb babbab bbAbAA BBBAAA BBBABA BBABab bAbAA""".split()
C = [''] + 'a A b aB Ab bb aBB AbA Abb AbAb Abbb AbAA AbAbb AbAAb'.split()
R = ('abaaBaaBB', 'abbbabbbbAb')
G = 'aba'


def require(test):
    if not test:
        raise ValueError("certificate check failed")


# A transition reads a word from the left. The 2688 edge bits live in F_2.
power = [1]
for _ in range(42):
    z = power[-1] << 1
    power.append(z ^ 0b110001 if z >= 32 else z)
require(power[42] == 1)
dh = {'a': -8, 'b': 1, 'A': 8, 'B': -1}


def walk(h, v, w):
    edges = 0
    for c in w:
        if c in 'ab':
            edges ^= 1 << (64*h + 2*v + (c == 'b'))
        if c == 'a':
            v ^= power[h]
        h = (h + dh[c]) % 42
        if c == 'A':
            v ^= power[h]
        if c in 'AB':
            edges ^= 1 << (64*h + 2*v + (c == 'B'))
    return h, v, edges


basis = {}


def reduce_bits(bits):
    out = 0
    while bits:
        i = bits.bit_length() - 1
        if i in basis:
            bits ^= basis[i]
        else:
            out |= 1 << i
            bits ^= 1 << i
    return out


for h in range(42):
    for v in range(32):
        for r in R:
            i, j, z = walk(h, v, r)
            require((i, j) == (h, v))
            z = reduce_bits(z)
            if z:
                basis[z.bit_length() - 1] = z
require(len(basis) == 1335)


def key(w):
    h, v, z = walk(0, 0, w)
    return h, v, reduce_bits(z)


def orbit(w):
    return min(key(G*k + w) for k in range(28))


def free(w):
    stack = []
    for c in w:
        if stack and stack[-1] == c.swapcase():
            stack.pop()
        else:
            stack.append(c)
    return ''.join(stack)


def relator_trivial(w):
    w = free(w)
    while len(w) > 1 and w[0] == w[-1].swapcase():
        w = w[1:-1]
    return not w or any(len(w) == len(r) and w in r+r
                        for r in [R[0], R[0][::-1].swapcase()])


def enumerate_masks(fibres, m, n):
    """Each variable is a support bit. Every active product needs a partner."""
    rows = (1 << m) - 1
    cols = ((1 << n) - 1) << m
    groups = [[(1 << i) | (1 << (m+j)) for i, j in f]
              for f in sorted(fibres, key=len)]
    nodes = 0

    def search(on, off):
        nonlocal nodes
        nodes += 1
        while True:
            before = on | off
            if not rows & ~off or not cols & ~off:
                return
            for side in (rows, cols):
                possible = side & ~off
                if possible & (possible-1) == 0:
                    on |= possible
            hint = 0
            for f in groups:
                available = [p for p in f if not p & off]
                if not available:
                    continue
                if len(available) == 1:
                    unset = available[0] & ~on
                    if not unset:
                        return
                    if unset & (unset-1) == 0:
                        off |= unset
                elif len(available) == 2:
                    a, b = available
                    if not a & ~on or not b & ~on:
                        on |= a | b
                if not hint and sum(1 for p in available if not p & ~on) == 1:
                    hint = next(p & ~on for p in available if p & ~on)
            if on & off:
                return
            if before == on | off:
                break
        options = (rows | cols) & ~(on | off)
        if not options:
            yield on
            return
        bits = hint or options
        pick = bits & -bits
        yield from search(on | pick, off)
        yield from search(on, off | pick)

    masks = list(search(0, 0))
    print('  search nodes', nodes, 'surviving support masks', len(masks))
    return masks


# Each certificate lists a triple (p,q,r) and three oriented pairs (u_i,v_i).
# Check prod(u_i)*q = prod(v_i)*p as formal coefficient monomials.
finite = [
    ([(0,6),(3,1),(7,8)], [((31,20),(26,13)),((26,6),(31,1)),((0,13),(3,20))]),
    ([(21,0),(28,2),(13,3)], [((21,25),(28,19)),((23,19),(19,25)),((19,0),(23,2))])
]
strip = [
    ([(0,6),(3,1),(6,8)], [((14,20),(12,13)),((12,6),(14,1)),((0,13),(3,20))]),
    ([(0,6),(3,1),(6,8)], [((5,20),(2,13)),((2,6),(5,1)),((0,13),(3,20))]),
    ([(4,0),(7,2),(1,3)], [((12,26),(14,21)),((14,0),(12,2)),((4,21),(7,26))])
]


def certifies(blocks, cert):
    triple, pairs = cert
    p, q, _ = triple
    if any(frozenset(f) not in blocks for f in [triple] + pairs):
        return False
    require(len(pairs) == 3 and len(set(triple)) == 3)
    require(all(u != v for u, v in pairs))
    for d in (0, 1):
        require(Counter([u[d] for u, v in pairs] + [q[d]]) ==
                Counter([v[d] for u, v in pairs] + [p[d]]))
    return True


def check(left, label, certs, expected, census):
    m, n = len(left), len(B)
    require(len(set(map(label, left))) == m)
    table = defaultdict(list)
    for i, a in enumerate(left):
        for j, b in enumerate(B):
            table[label(a+b)].append((i, j))
    fibres = list(table.values())
    require(Counter(map(len, fibres)) == census)
    print('%dx%d' % (m, n), 'fibres', len(fibres), 'multiplicities', sorted(census.items()))
    observed = Counter()
    for mask in enumerate_masks(fibres, m, n):
        I = {i for i in range(m) if mask >> i & 1}
        J = {j for j in range(n) if mask >> (m+j) & 1}
        blocks = {frozenset((i,j) for i,j in f if i in I and j in J) for f in fibres}
        require(I and J and all(len(f) != 1 for f in blocks))
        observed[len(I), len(J)] += 1
        if label is orbit and len(J) == 2:
            # For the stronger two-sided statement in NOTE.md.
            require(len(I) == 1)
            i = next(iter(I))
            j, k = sorted(J)
            w, v = free(C[i]+B[j]), free(C[i]+B[k])
            require(w in ('A', 'AA', 'ab'))
            require(v in (free(G+w), free(G[::-1].swapcase()+w)))
            require({(r,c) for r in range(m) for c in J
                     if label(C[r]+B[c]) == label(w)} == {(i,j),(i,k)})
            print('  two-term right factor', i, j, k, w, v)
            continue
        k = next((i for i, cert in enumerate(certs, 1) if certifies(blocks, cert)), None)
        require(k is not None)
        print('  certificate', k, 'rows', sorted(I), 'columns', len(J))
    require(observed == expected)


def main():
    require((len(A), len(B), len(C)) == (32, 28, 15))
    require(len(set(map(key, B))) == 28)
    require(set(C) <= set(A))
    inv = G[::-1].swapcase()
    require(free(G+'aa'+inv+'aaaa'+inv+'aa'+inv+'a') == R[0])
    require(len(set(key(G*k) for k in range(28))) == 28)
    for h in range(42):
        for v in range(32):
            x, y, z = walk(h, v, G*28)
            require((x, y, reduce_bits(z)) == (h, v, 0))
    require(all(any(relator_trivial(w[::-1].swapcase()+G*k+c)
                    for c in C for k in range(3)) for w in A))
    print('edge relation rank', len(basis), 'period', 28, 'A contained in <aba>C')
    check(A, key, finite, {(32,28):1,(17,28):2},
          {2:230,3:53,4:26,5:10,6:8,7:6,10:1,11:1,12:1})
    check(C, orbit, strip, {(15,28):1,(5,28):1,(12,28):1,(1,2):6},
          {2:94,3:25,4:14,5:5,6:3,7:5,11:1,12:1})
    print('PASS')


if __name__ == '__main__':
    main()

