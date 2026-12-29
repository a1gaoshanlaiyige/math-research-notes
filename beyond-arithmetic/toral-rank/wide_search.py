"""Optional SciPy search for wide_check.py, adapted from finite49_search.py."""
from math import comb

import numpy as np
from scipy.optimize import linprog

from dual_check import _integer_bound, _matrix
from finite49_check import interpolation
from transfer_check import choose


def search(R, label, names, fixed, obj, upper, cuts):
    attempts = [(1e-6, 1e-8, True), (2e-6, 1e-8, False)]
    best = -1
    for _ in range(6):
        more = list(cuts)
        rows = fixed + [interpolation(R, e, triples) for e, triples in more]
        mat, rhs, objective, scaled, scale, used = _matrix(names, rows, obj, R)
        for eps, tol, presolve in attempts:
            cost = np.asarray([objective.get(j, 0)/2**R for j in range(1, len(names))])
            cost[:4] -= eps
            if upper or label.startswith('width6'):
                cost[0] -= (0.0025 if label == "p4/1" else 0.0017)
            sol = linprog(cost, A_ub=mat, b_ub=rhs, method='highs-ds',
                          options={'dual_feasibility_tolerance': tol,
                                   'primal_feasibility_tolerance': tol, 'presolve': presolve, 'threads':1})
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
