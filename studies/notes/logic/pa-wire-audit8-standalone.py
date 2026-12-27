#!/usr/bin/env python3
"""Standalone structural enumerator for PA Wire v0.2, only 0..8 bytes."""
from collections import Counter
from functools import lru_cache
from itertools import product

MAX = 8
ZERO = ('0',)
BOT = ('bot',)
EMPTY = ()
B = lambda op: bytes([op])


def S(t):
    return ('S', t)


def eq(s, t):
    return ('eq', s, t)


def imp(p, q):
    return ('imp', p, q)


def all_(p):
    return ('all', p)


@lru_cache(None)
def terms(n):
    # List of (postfix wire, abstract syntax). No term has length zero.
    if n <= 0:
        return ()
    if n == 1:
        return ((b'\x03', ZERO),)
    out = [(b'\x00' + b'\x01' * (n - 2) + b'\x02', ('var', n - 2))]
    out += [(wire + B(4), S(t)) for wire, t in terms(n - 1)]
    for i in range(1, n - 1):
        for (a, s), (b, t) in product(terms(i), terms(n - 1 - i)):
            out += [(a + b + B(5), ('+', s, t)), (a + b + B(6), ('*', s, t))]
    return tuple(out)


@lru_cache(None)
def formulas(n):
    if n <= 0:
        return ()
    if n == 1:
        return ((B(7), BOT),)
    out = [(wire + B(10), all_(p)) for wire, p in formulas(n - 1)]
    for i in range(1, n - 1):
        j = n - 1 - i
        out += [(a + b + B(8), eq(s, t)) for (a, s), (b, t) in product(terms(i), terms(j))]
        out += [(a + b + B(9), imp(p, q)) for (a, p), (b, q) in product(formulas(i), formulas(j))]
    return tuple(out)


@lru_cache(None)
def contexts(n):
    if n <= 0:
        return ()
    if n == 1:
        return ((B(11), EMPTY),)
    return tuple(
        (a + b + B(12), (p,) + gamma)
        for i in range(1, n - 1)
        for (a, p), (b, gamma) in product(formulas(i), contexts(n - 1 - i))
    )


def put(out, wire, judgement, n):
    assert len(wire) == n and wire not in out
    out[wire] = judgement


def one_row(n):
    out = {}
    for k in range(1, n - 1):
        m = n - 1 - k
        for g_wire, g in contexts(k):
            for f_wire, p in formulas(m):
                put(out, g_wire + f_wire + B(0x0d), ((p,) + g, p), n)
            for t_wire, t in terms(m):
                rules = {0x14: eq(t, t), 0x18: imp(eq(S(t), ZERO), BOT),
                         0x1a: eq(('+', t, ZERO), t), 0x1c: eq(('*', t, ZERO), ZERO)}
                for op, p in rules.items():
                    put(out, g_wire + t_wire + B(op), (g, p), n)
            for i in range(1, m):
                for (a, s), (b, t) in product(terms(i), terms(m - i)):
                    rules = {0x1b: eq(('+', s, S(t)), S(('+', s, t))),
                             0x1d: eq(('*', s, S(t)), ('+', ('*', s, t), s))}
                    for op, p in rules.items():
                        put(out, g_wire + a + b + B(op), (g, p), n)
    return out


def reference_suffix(w, previous):
    # Only 4 or 5 bytes are available; each reference is old row 0 (00).
    # The input context must be empty (0b); any nonempty one is too costly.
    assert w in (4, 5)
    out = {}
    pre = b'\x00\x0b'
    m = w - 3                        # bytes left for args with one reference
    for a, p in formulas(m):
        options = [
            (0x11, (EMPTY, imp(imp(p, BOT), BOT)), (EMPTY, p)),
            (0x12, (EMPTY, p), (EMPTY, all_(p))),
        ]
        for op, wanted, result in options:
            if previous == wanted:
                put(out, pre + a + B(op), result, w)
    if m == 2:                       # two one-byte arguments
        (pf, p), = formulas(1)
        (tt, t), = terms(1)
        assert p == BOT and t == ZERO
        # With those forced arguments, instantiation does not change BOT.
        options = [
            (pf + pf, 0x0e, (EMPTY, p), ((p,), p)),
            (pf + pf, 0x0f, ((p,), p), (EMPTY, imp(p, p))),
            (pf + tt, 0x13, (EMPTY, all_(p)), (EMPTY, p)),
            (tt + tt, 0x16, (EMPTY, eq(t, t)), (EMPTY, eq(S(t), S(t)))),
            (tt + tt, 0x19, (EMPTY, eq(S(t), S(t))), (EMPTY, eq(t, t))),
        ]
        for a, op, wanted, result in options:
            if previous == wanted:
                put(out, pre + a + B(op), result, w)
        # The only two-reference rule that fits has one formula arg: ind.
        # Both hypotheses would have to match that same old row 0.
        if previous == (EMPTY, BOT) and previous == ((BOT,), BOT):
            put(out, b'\x00' + pre + pf + B(0x1e), (EMPTY, all_(BOT)), w)
    return out


def multirow(n, one):
    independent, linked = {}, {}
    for k in range(3, n - 2):
        w = n - k
        for a, prior in one[k].items():
            for b, last in one[w].items():
                put(independent, a + b, last, n)
            if w >= 4:
                for b, last in reference_suffix(w, prior).items():
                    put(linked, a + b, last, n)
    return independent, linked


def is_sentence(node, depth=0):
    tag, *children = node
    if tag == 'var':
        return children[0] < depth
    return all(is_sentence(c, depth + (tag == 'all')) for c in children)


one = [one_row(n) for n in range(MAX + 1)]
prior_judgements = set()
for n in range(MAX + 1):
    unlinked, linked = multirow(n, one)
    assert one[n].keys().isdisjoint(unlinked.keys())
    assert one[n].keys().isdisjoint(linked.keys())
    assert unlinked.keys().isdisjoint(linked.keys())
    accepted = one[n] | unlinked | linked
    categories = Counter((not g, is_sentence(p)) for g, p in accepted.values())
    judgements = set(accepted.values())
    new = judgements - prior_judgements
    contradictions = sum(g == EMPTY and p == BOT for g, p in accepted.values())
    print(f"{n}: accepted={len(accepted)} distinct={len(judgements)} new={len(new)} "
          f"one={len(one[n])} two_no_ref={len(unlinked)} two_ref={len(linked)}")
    if n < MAX:
        assert not linked
    else:
        assert (len(accepted), len(judgements), len(new)) == (1702, 1272, 1220)
        assert (len(one[n]), len(unlinked), len(linked)) == (1219, 481, 2)
        assert categories == {(True, True): 666, (True, False): 624,
                              (False, True): 306, (False, False): 106}
        print("empty_context,closed_goal -> counts:", dict(sorted(categories.items())))
        for wire, seq in sorted(linked.items()):
            print(wire.hex(), seq, "new=" + str(seq in new))
        assert set(linked) == {bytes.fromhex("0b0314000b030316"),
                               bytes.fromhex("0b070d000b07070f")}
        assert set(linked.values()) & new == {(EMPTY, imp(BOT, BOT))}
        print("raw_rejected:", 256**n - len(accepted))
    assert contradictions == 0
    prior_judgements.update(judgements)
