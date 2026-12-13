#!/usr/bin/env python3
"""Independent grammar, binding, polarity and literal tree-count checks.

Input: a JSON sentence from sentence.py or another producer. All validation
here concerns syntax; it does not decide a sentence over an infinite domain.
"""
import json
import sys


def check(ok, message):
    if not ok:
        raise ValueError(message)


def audit(doc):
    check(isinstance(doc, dict) and set(doc) == {"nodes","prefix","root"}, "bad fields")
    nodes, prefix, root = doc["nodes"], doc["prefix"], doc["root"]
    check(isinstance(nodes, list) and isinstance(prefix, list) and prefix, "bad tables")
    check(type(root) is int and 0 <= root < len(nodes), "bad root")
    bound = set()
    for j, row in enumerate(prefix):
        check(isinstance(row, list) and len(row) == 2, "bad quantifier")
        q, block = row
        check(q == ("forall" if j % 2 else "exists"), "wrong prefix")
        check(isinstance(block, list) and block, "empty block")
        for k in block:
            check(type(k) is int and k not in bound and 0 <= k < len(nodes), "bad binder")
            bound.add(k)
    decl, names = set(), set()
    last = set(prefix[-1][1])
    sorts, counts, sizes = [], [], []
    for i, row in enumerate(nodes):
        check(isinstance(row, list) and row, "bad node")
        op, *args = row
        if op == "var":
            check(len(args) == 1 and type(args[0]) is str and args[0] not in names,
                  "ambiguous variable")
            decl.add(i)
            names.add(args[0])
            args = []
        check(all(type(a) is int and 0 <= a < i for a in args), "bad edge")
        kinds = [sorts[a] for a in args]
        if op in ("var","0","1"):
            check(not args, "bad nullary")
            term = True
        elif op in ("+","=","<=","V","D"):
            check(kinds == [True,True], "ill-sorted arithmetic")
            if op == "D":
                check(all(k in last for k in args), "D requires innermost variables")
            term = op == "+"
        elif op in ("and","or","not"):
            check(args and not any(kinds) and (op != "not" or len(args) == 1),
                  "ill-sorted Boolean node")
            term = False
        else:
            raise ValueError("unknown constructor")
        sorts.append(term)
        pos, neg = int(op == "D"), 0
        for k in args:
            pos += counts[k][0]
            neg += counts[k][1]
        counts.append((neg, pos) if op == "not" else (pos, neg))
        sizes.append(1 + sum(sizes[k] for k in args))
    check(decl == bound, "binder is missing or not a variable")
    check(not sorts[root], "not a formula")
    pos, neg = counts[root]
    charged, opposite = (pos, neg) if len(prefix) % 2 else (neg, pos)
    return {"r":len(prefix), "positive":pos, "negative":neg, "charged":charged,
            "opposite":opposite, "blocks":[len(b) for _,b in prefix],
            "nodes":len(nodes), "unshared_matrix":sizes[root]}


def evaluate(doc, base, by_name):
    """Evaluate the Boolean matrix at a COMPLETE assignment, not its prefix."""
    vals = []
    if type(base) is not int or base < 2:
        raise ValueError("base must be >= 2")
    for op, *args in doc["nodes"]:
        if op == "var":
            value = by_name[args[0]]
            check(type(value) is int and value >= 0, "non-natural assignment")
        elif op in ("0","1"):
            value = int(op)
        elif op in ("and","or"):
            value = (all if op == "and" else any)(vals[j] for j in args)
        elif op == "not":
            value = not vals[args[0]]
        else:
            a, b = (vals[j] for j in args)
            if op == "+":
                value = a + b
            elif op == "=":
                value = a == b
            elif op == "<=":
                value = a <= b
            elif op == "D":
                value = a * base == b
            elif op == "V":
                if a == 0:
                    value = b == 0
                else:
                    h = 1
                    while a % (h * base) == 0:
                        h *= base
                    value = h == b
            else:
                raise ValueError("unknown operation")
        vals.append(value)
    return vals[doc["root"]]


if __name__ == "__main__":
    print(json.dumps(audit(json.load(sys.stdin)), sort_keys=True))
