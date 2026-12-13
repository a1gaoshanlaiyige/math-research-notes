#!/usr/bin/env python3
"""Finite tests of the short-window lemma, including overlapping witnesses.

Each column is an explicit list of possible hidden transitions (s,t,X,Y).
The finite state s,t contains all data other than the digits held solely
for checking disequalities. A mask bit is earned at i if X[i-1]!=Y[i].
"""
from collections import deque
from itertools import product
from random import Random


def difference(x, y):
    return sum(1 << j for j, (a,b) in enumerate(zip(x,y)) if a != b)


def direct(columns, a, final):
    """Explicit oracle remembers every possible preceding X tuple."""
    zero = (0,)*a
    cur = {(0,zero,0)}
    for choices in columns:
        cur = {(v,x,mask | difference(old,y))
               for u,old,mask in cur for src,v,x,y in choices if src == u}
    return any(u in final and (mask | difference(old,zero)) == (1<<a)-1
               for u,old,mask in cur)


def short(columns, a, final, force_last=True):
    """No record of X with each reachable state. Retain a+1 columns total."""
    suffix = deque(maxlen=a+1)
    old = deque([{(0,0)}],maxlen=a+1)
    def step(choices, end):
        suffix.append(choices)
        out = set()
        for width in range(1, len(suffix)+1):
            segment = list(suffix)[-width:]
            for u,mask in old[-width]:
                # For a noninitial segment there is NO assumed preceding X.
                prev = (0,)*a if width == end else None
                def visit(i, state, have, last):
                    if i == width:
                        out.add((state,have))
                        return
                    for src,dst,xs,ys in segment[i]:
                        if src == state:
                            delta = 0 if last is None else difference(last,ys)
                            visit(i+1,dst,have | delta,xs)
                visit(0,u,mask,prev)
        old.append(out)
    for end,col in enumerate(columns, 1):
        step(col,end)
    if force_last:
        # Only a terminal zero transition from final states is needed here.
        step([(s,s,(0,)*a,(0,)*a) for s in final],len(columns)+1)
    return any(s in final and m == (1<<a)-1 for s,m in old[-1])


def tests():
    def single(x, y):
        return [(0,0,tuple(x),tuple(y))]
    begin = [single([0],[1])]
    tail = [single([1],[0])]
    steady = [single([1],[0]),single([0],[1])]
    assert short(begin,1,{0},False) and short(begin,1,{0})
    assert not short(tail,1,{0},False) and short(tail,1,{0})
    assert not short(steady,1,{0}) and not short([],1,{0})
    # For a consecutive block of a edges there is only one possible window
    # per mismatch. Every interior column must be chosen consistently.
    for a in range(1,8):
        chain = [single([int(i==j) for j in range(a)],[0]*a) for i in range(a+1)]
        assert short(chain,a,{0}) and direct(chain,a,{0})
    clash = [single([0,0],[0,0]),
             single([0,0],[1,0]) + single([0,1],[0,0]),
             single([0,0],[0,0])]
    assert not short(clash,2,{0}) and not direct(clash,2,{0})
    # First mismatch at the first real column, last mismatch at the sentinel.
    both = [single([0,1],[1,0])]
    assert short(both,2,{0}) and not short(both,2,{0},False)
    accepted = total = 0
    bit = list(product(range(2), repeat=2))
    opts = [(0,0,x,y) for x in bit for y in bit]
    for length in range(4):
        for seq in product(opts, repeat=length):
            cols = [[e] for e in seq]
            truth = direct(cols,2,{0})
            assert short(cols,2,{0}) == truth
            accepted += truth
            total += 1
    print("windows: first-only, last-only, both, empty, overlap and conflict OK")
    print("binary pair words:", total, "accepted:", accepted)
    rng = Random(20261213)
    accepted = total = 0
    for _ in range(3500):
        size, base, a = rng.randrange(1,4), rng.randrange(2,7), rng.randrange(5)
        def label():
            return tuple(rng.randrange(base) for _ in range(a))
        cols = [[(rng.randrange(size),rng.randrange(size),label(),label())
                for __ in range(rng.randrange(1,5))] for _ in range(rng.randrange(9))]
        final = {s for s in range(size) if rng.randrange(2)}
        truth = direct(cols,a,final)
        assert short(cols,a,final) == truth
        accepted += truth
        total += 1
    print("nondeterministic instances:",total,"accepted:",accepted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without optimization")
    tests()
