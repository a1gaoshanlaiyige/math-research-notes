"""Exact rank and orbit certificates for EIGHT.md. Standard library, no floating point."""
from collections import Counter
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Please run without -O.")


def bits(mask):
    while mask:
        b = mask & -mask
        yield b
        mask -= b


def canonical(g):
    """Refine an ordered partition, individualize vertices, skip twin swaps."""
    n = len(g)

    def refine(cells):
        while True:
            new = []
            for cell in cells:
                if cell & (cell-1) == 0:
                    new.append(cell)
                    continue
                groups = {}
                for b in bits(cell):
                    r = g[b.bit_length()-1]
                    sig = tuple((r & mask).bit_count() for mask in cells)
                    groups[sig] = groups.get(sig, 0) | b
                new.extend(groups[q] for q in sorted(groups))
            if len(new) == len(cells):
                return new
            cells = new

    def visit(cells):
        cells = refine(cells)
        for i, mask in enumerate(cells):
            if mask & (mask-1):
                reps = []
                for b in bits(mask):
                    if all((g[b.bit_length()-1] ^ g[c.bit_length()-1]) & ~(b | c)
                           for c in reps):
                        reps.append(b)
                return min(visit(cells[:i]+[b, mask ^ b]+cells[i+1:]) for b in reps)
        return tuple(sum(1 << j for j, c in enumerate(cells) if g[b.bit_length()-1] & c)
                     for b in cells)
    return visit([(1 << n)-1])


def graphs(n=8):
    gs = {(): 1}
    for j in range(n):
        nxt = Counter()
        for g, mass in gs.items():
            parity = sum(x.bit_count() for x in g)//2 % 2
            for r in range(1 << j):
                if j == n-1 and r.bit_count() % 2 != parity:
                    continue
                g1 = tuple(x | (((r >> i) & 1) << j) for i, x in enumerate(g))+(r,)
                nxt[canonical(g1)] += mass
        assert sum(nxt.values()) == 1 << (j*(j+1)//2-(j == n-1))
        gs = nxt
    return gs


def ranks(g):
    """Binary Laplacian rank and effective rank of the best cut."""
    full = (1 << len(g))-1
    odd = sum(1 << i for i, row in enumerate(g) if row.bit_count() % 2)
    even = full ^ odd
    lap = [row | (odd & (1 << i)) for i, row in enumerate(g)]

    def rank(rows, cols):
        piv = {}
        for b in bits(rows):
            x = lap[b.bit_length()-1] & cols
            while x:
                i = x.bit_length()
                if i not in piv:
                    piv[i] = x
                    break
                x ^= piv[i]
        return len(piv)

    R = rank(full, full)
    r0 = rank(even, even)
    h = rank(even, full)-r0
    best = r0+2*h
    a = odd
    while a:
        b = odd ^ a
        if a > b:
            left, right = even | a, even | b
            cut = (rank(left, right) + 2*(r0+h)
                   - rank(even, left) - rank(even, right))
            best = max(best, cut)
        a = (a-1) & odd
    assert best <= R
    return R, best, odd


def on_sum_zero(g, odd):
    """All nonisolated even rows equal odd, odd subgraph a cut or its complement."""
    even = ((1 << len(g))-1) ^ odd
    if not all(g[b.bit_length()-1] in (0, odd) for b in bits(even)):
        return None
    if not any(g[b.bit_length()-1] == odd for b in bits(even)):
        return None
    for complement in (True, False):
        def row(b):
            return (g[b.bit_length()-1] & odd) ^ ((odd ^ b) if complement else 0)
        side = row(odd & -odd)
        if all(row(b) == (odd ^ side if b & side else side) for b in bits(odd)):
            return "Y" if complement else "Z"
    return None


def shapes():
    """Construct templates and add isolated vertices to a total of eight."""
    def template(blocks, leaves=0, stars=False):
        g = [0]*8
        def add(a, b):
            g[a] |= 1 << b
            g[b] |= 1 << a
        start = 0
        for size in blocks:
            for x in range(start, start+size):
                for y in range(x+1, start+size):
                    if not stars or x == start:
                        add(x, y)
            start += size
        for x in range(start, start+leaves):
            add(0, x)
        return canonical(g)

    return {template([4]): "K4", template([8]): "K8",
            **{template(pair): "pairs" for pair in ((2, 2), (2, 6), (4, 4))},
            **{template(pair, stars=True): "stars" for pair in ((2, 4), (2, 6), (4, 4))},
            **{template([4], leaves=p): "leaves" for p in (2, 4)}}


def certificate():
    S = 256
    special = coarse = local = F(0)
    totals, orbits, rest = Counter(), Counter(), Counter()
    templates = shapes()
    gs = graphs()
    assert len(gs) == 6178
    for g, mass in gs.items():
        R, e, odd = ranks(g)
        t = odd.bit_count()
        if not t:
            name = "constant"
        elif g in templates:
            name = templates[g]
            if name == "pairs":
                special += F(4*mass, S)
            elif name in ("stars", "leaves"):
                special += F(20*mass, S*S)
        elif R == e and R % 2:
            name = "odd"
        elif e == 2 and on_sum_zero(g, odd):
            kind = on_sum_zero(g, odd)
            name = kind+str(t)
            if kind == "Y":
                special += F(mass*max(1, t//2-1), S)
            else:
                special += F(mass*t, 2*S**(t-1))
        else:
            name = "rest"
            assert R >= e >= 2
            rest[e] += mass
            coarse += F(mass, S**(e-1))+F(mass, S**(R-1))
            local += F(2*t*mass, S**(e-1))
        totals[name] += mass
        orbits[name] += 1
    expected = {"constant": 1048576, "K4": 70, "K8": 1, "odd": 44001076,
                "Y2": 896, "Y4": 1960, "Y6": 896, "Z4": 2240, "Z6": 896,
                "pairs": 273, "stars": 2408, "leaves": 1960, "rest": 89156476}
    assert totals == expected
    for key in expected:
        print(key, "orbits", orbits[key], "labelled", totals[key])
    print("Remaining by effective rank", sorted(rest.items()))
    print("Special, coarse and local costs", special, coarse, local)
    assert special < 24 and coarse < 14 and local < 147
    m = F(9, 10)
    assert 14 < 43*min(F(3, 4), 2*m*(1-m*m))
    assert 147 < 43*2*m*(1+m)
    print("Stability coefficient at least", totals["K4"]-24-43)


if __name__ == "__main__":
    certificate()
