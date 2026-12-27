"""Rational lower certificates for the ten-dimensional rank inequalities.

SciPy suggests nonnegative multipliers. Only integer arithmetic can certify
the lower bound. In particular, a successful call does not certify equality.
"""
from fractions import Fraction
from math import comb, isfinite


def _integer_rows(names, ge, obj, r):
    """Normalize x_j = scale[j]*z_j. Index zero is the constant, z_0 = 1."""
    scale = [comb(r, name[1]) if isinstance(name, tuple) and isinstance(name[0], int)
             else 1 for name in names]
    rows = []
    active = set()
    for row in [*ge, obj]:
        if not all(type(c) is int for c in row.values()):
            raise TypeError("Clear every denominator before certificate construction")
        a = {j: c*scale[j] for j, c in row.items() if c}
        active.update(a)
        norm = max(map(abs, a.values()), default=1)
        rows.append((a, norm))
    objective = rows.pop()[0]
    return objective, rows, scale, active


def _matrix(names, ge, obj, r):
    import numpy as np
    from scipy.sparse import coo_matrix

    objective, rows, scale, active = _integer_rows(names, ge, obj, r)
    cols = len(names)
    ii, jj, vv, rhs = [], [], [], []
    for i, (a, norm) in enumerate(rows):
        for j, v in a.items():
            if j:
                ii.append(i)
                jj.append(j-1)
                vv.append(-v/norm)
        rhs.append(a.get(0, 0)/norm)
    mat = coo_matrix((vv, (ii, jj)), shape=(len(ge), cols-1)).tocsr()
    return mat, np.asarray(rhs), objective, rows, scale, active


def _integer_bound(names, r, rows, objective, scale, active, dual, shifts, upper, *, integer=False):
    """Round coefficients downward; a negative residual uses an explicit cap."""
    D = 10**18
    Q = 2**r
    rem = [D*objective.get(j, 0)//Q for j in range(len(names))]
    if len(rows) != len(dual):
        raise ArithmeticError("dual length")
    for (a, norm), y in zip(rows, dual):
        if integer:
            if type(y) is not int or y < 0:
                raise ArithmeticError("expected a nonnegative integer multiplier")
            v = y
        else:
            if not isfinite(y):
                raise ArithmeticError("nonfinite suggestion")
            v = max(0, round(float(y)*D))
        if v:
            for j, w in a.items():
                rem[j] += (-v*w)//norm
    # In normalized coordinates a differential rank divided by C(r,q)
    # is at most the source Betti number. Auxiliary variables are image
    # dimensions bounded by their target Betti numbers. Removed Betti
    # coordinates are constants. Unremoved coordinates are nonnegative.
    betti = {p: names.index(p) for p in (2, 3, 4, 5)}
    aux = {"VU": 4, "H4U": 4, "H6U": 2}
    for j, name in enumerate(names):
        if not j or rem[j] >= 0 or name in betti:
            continue
        if name in upper:
            cap = upper[name]
            if not set(cap).issubset({0, *betti.values()}):
                raise ValueError("cap terms must be Betti coordinates or constants")
            for i, c in cap.items():
                if type(c) is not int:
                    raise TypeError("expected integral upper bound")
                rem[i] += (rem[j]*c*scale[i])//scale[j]
        else:
            p = aux.get(name)
            if p is None:
                if not isinstance(name, tuple) or len(name) != 3 or name[0] not in betti:
                    raise ValueError(("missing cap", name))
                p = name[0]
            rem[0] += rem[j]*shifts.get(p, 0)
            if betti[p] in active:
                rem[betti[p]] += rem[j]
        rem[j] = 0
    if min(rem[1:]) < 0:
        raise ArithmeticError(("negative residual", min(rem[1:])))
    return Fraction(Q*rem[0], D)


def certify(names, ge, obj, r, upper=None, shifts=None):
    """Return a proven lower bound as a Fraction, not necessarily optimal.

    Use the coordinates of relaxation_check.model. All rows have integer
    coefficients. No substitutions are necessary. If Betti numbers are
    shifted or eliminated, provide their constant parts in shifts, e.g.
    shifts={3: m, 5: 2*k}. The default for b_2 is r. Upper may supply extra
    raw coordinate caps by name, e.g. {"aux": {names.index(4): 1}}. Every
    such cap must hold on the mathematical objects under consideration.
    """
    import numpy as np
    from scipy.optimize import linprog

    offsets = {2: r, **(shifts or {})}
    if not all(type(v) is int and v >= 0 for v in offsets.values()):
        raise ValueError("expected nonnegative integer offsets")
    mat, rhs, objective, rows, scale, active = _matrix(names, ge, obj, r)
    base = np.array([objective.get(j, 0)/2**r for j in range(1, len(names))])
    # A small cost perturbation often reserves enough dual slack to absorb
    # all rounding errors. It is never used in the integer check.
    attempts = [
        ("highs-ds", 1e-7, True, 1e-9),
        ("highs-ds", 1e-6, False, 1e-9),
        ("highs-ipm", 1e-6, True, 1e-9),
        ("highs-ds", 1e-5, True, 1e-8),
    ]
    best = None
    problems = []
    for method, eps, presolve, tol in attempts:
        cost = base.copy()
        for p in (2, 3, 4, 5):
            j = names.index(p)
            if j in active:
                cost[j-1] -= eps
        sol = linprog(cost, A_ub=mat, b_ub=rhs, method=method,
                      options={"presolve": presolve, "dual_feasibility_tolerance": tol,
                               "primal_feasibility_tolerance": tol})
        if not sol.success:
            problems.append(sol.message)
            continue
        try:
            result = _integer_bound(names, r, rows, objective, scale, active,
                                    -sol.ineqlin.marginals, offsets, upper or {})
        except ArithmeticError as err:
            problems.append(str(err))
            continue
        if result > 2**r:
            return result
        best = result if best is None else max(best, result)
    if best is not None:
        return best
    raise ArithmeticError(("no certified multipliers", problems))
