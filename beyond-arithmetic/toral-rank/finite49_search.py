"""Optional SciPy search. Writes the text certificate only after exact checks."""
import base64
import json
import lzma
from math import comb
from textwrap import wrap

import numpy as np
from scipy.optimize import linprog

from dual_check import _integer_bound, _matrix
from finite49_check import certificate, check, interpolation, systems, verify
from frontier49_nodes import NODES
from transfer_check import choose, load_model
from finite49_check import late, window, single


def seeds():
    for line in NODES.split()[::4]:
        yield int(line[:2]), tuple((int(line[i:i+2]), int(line[i+2:i+4]),
                                    int(line[i+4:i+6])) for i in range(2, len(line), 6))


def search(R, label, names, fixed, obj, upper, cuts):
    attempts = [(1e-7, 1e-9, True), (1e-6, 1e-9, False), (1e-5, 1e-8, True)]
    if R == 50 and label == "p2 i1 d20":
        # This preliminary multiplication bound follows from the old rows
        # alone. The smaller LP avoids degeneracy in the search.
        fixed = fixed.copy()
        start = len(load_model(R, False, search=False)[1])
        idx = {name: i for i, name in enumerate(names)}
        extra = len(list(late(R, idx)))
        extra += sum(1 for a in range(2, 7) for b in range(a+2, 9) if a+b <= 10
                     for row in window(R, idx, a, b) if min(row.values(), default=0) < 0)
        fixed[start:start+extra] = [{}]*extra
        last = len(list(single(R, idx)))
        fixed[-last:] = [{}]*last
        cuts = {}
    best = -1
    for _ in range(10):
        more = list(cuts)
        rows = fixed + [interpolation(R, e, triples) for e, triples in more]
        mat, rhs, objective, scaled, scale, used = _matrix(names, rows, obj, R)
        for eps, tol, presolve in attempts:
            cost = np.asarray([objective.get(j, 0)/2**R for j in range(1, len(names))])
            cost[:4] -= eps
            sol = linprog(cost, A_ub=mat, b_ub=rhs, method='highs-ds',
                          options={'dual_feasibility_tolerance': tol,
                                   'primal_feasibility_tolerance': tol, 'presolve': presolve})
            if not sol.success:
                continue
            weights = [max(0, round(-float(x)*10**18)) for x in sol.ineqlin.marginals]
            try:
                value = _integer_bound(names, R, scaled, objective, scale, used, weights,
                                       {2: R}, upper, integer=True)
            except ArithmeticError:
                continue
            best = max(value/2**R, best)
            if value > 2**R:
                sparse = [(i, w) for i, w in enumerate(weights[:len(fixed)]) if w]
                extra = [(w, *t) for t, w in zip(more, weights[len(fixed):]) if w]
                print(label, 10**6*value//2**R, len(sparse), len(extra), flush=True)
                return len(names), len(fixed), sparse, extra
            break
        if not sol.success:
            break
        idx = {name: i for i, name in enumerate(names)}
        x = np.array([1., *sol.x])
        xx = x*scale
        H = x[idx[4]]-np.array([0]+[xx[idx[4, min(i, R+1-i), 2]]/comb(R, i)
                                    for i in range(1, R+1)])
        T = np.array([0]+[x[idx[2, i, 2]] for i in range(1, R+1)])
        for e in range(R//2+2, 8*R//10):
            key = e, tuple(map(tuple, choose(R, e, H, T, x[idx[2]])))
            cuts[key] = None
        if len(cuts) == len(more):
            break
    print("FAILED", label, float(best), flush=True)
    return None


def main(R):
    cuts = dict.fromkeys(seeds())
    records = {}
    for label, names, rows, obj, upper in systems(R):
        check(label not in records, label)
        records[label] = search(R, label, names, rows, obj, upper, cuts)
    check(all(records.values()), "not all searches succeeded")
    packed = lzma.compress(json.dumps(records, separators=(',', ':')).encode('ascii'))
    certificate(R).write_text('\n'.join(wrap(base64.b85encode(packed).decode('ascii'), width=100))+'\n')
    verify(R)


if __name__ == '__main__':
    for rank in (49, 50):
        main(rank)
