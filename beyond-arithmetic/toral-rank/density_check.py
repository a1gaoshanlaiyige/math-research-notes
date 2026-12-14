"""PD10. Rational linear inequalities from the density filtration of a Koszul kernel."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, gcd, lcm

from relaxation_check import add, check, model


def clear(row):
    """Positive rescaling to relatively prime integers."""
    multiple = lcm(*(v.denominator for v in row.values()))
    result = {i: int(v * multiple) for i, v in row.items() if v}
    divisor = gcd(*result.values())
    return {i: v // divisor for i, v in result.items()}


@lru_cache(maxsize=None)
def coefficients(r, p, e, js):
    """One inequality for two adjacent d2 arrows. Rows keyed by canonical names."""
    check(p in (4, 6) and 2 <= e < r, (p, e))
    check(js and tuple(sorted(set(js))) == js and 1 <= js[0] <= js[-1] <= e, js)

    def C(j):
        return comb(r, j)

    def scale(j):
        return r*C(j)-C(j+1) if p == 4 else C(j)

    def arrow(a, j):
        return {min((a, j, 2), (8-a, r+1-j, 2)): 1}

    h = add({4: 1}, arrow(p, e), 1, -Q(1, C(e)))
    result = add(arrow(p, e), arrow(p, e-1), Q(1, C(e)), -Q(1, C(e-1)))
    c = Q(r, e*(r-e+1))

    def psi(b):
        return c*b*(1-b)/(1-c+c*b)

    weights = [Q(scale(e+1), C(e)*scale(j)) for j in js]
    knots = [Q(0)] + [w*C(j-1) for j, w in zip(js, weights)] + [Q(1)]
    check(all(a < b for a, b in zip(knots, knots[1:])), knots)
    slopes = [(psi(b)-psi(a))/(b-a) for a, b in zip(knots, knots[1:])]
    for i, (j, w) in enumerate(zip(js, weights)):
        lower = add(arrow(p-2, j), h, w, -knots[i+1])
        if p == 4:
            # Coordinate 2 means n-r. The quotient by the zero-column image
            # has dimension M_j+(n-r)*C_j, not M_j.
            lower = add(lower, {2: 1}, 1, Q(C(e+1), C(e))-w*C(j))
        check(slopes[i] > slopes[i+1], (p, e, j))
        result = add(result, lower, 1, slopes[i+1]-slopes[i])
    return clear(result)


def strengthen(names, ge, r):
    idx = {name: i for i, name in enumerate(names)}
    for p in (4, 6):
        for e in range(r//3, r):
            js = tuple(range(r//5, min(e, 9*r//20)+1))
            row = coefficients(r, p, e, js)
            ge.append({idx[name]: w for name, w in row.items()})



def extra_knots(names, ge, r):
    idx = {name: i for i, name in enumerate(names)}
    for p, stop in [(4, 9*r//20), (6, 2*r//3)]:
        for e in range(r//2, r):
            js = tuple(range(2, min(e, stop)+1))
            row = coefficients(r, p, e, js)
            ge.append({idx[name]: v for name, v in row.items()})


def branches(r):
    """Include m+k=1 up to 35. The companion pairs_check handles 36 and higher."""
    from flag_check import contraction_sum
    from pairs_check import small, support
    from shadow_check import top_image

    names, base, obj = model(r, through_d3=True)
    strengthen(names, base, r)
    extra_knots(names, base, r)
    idx = {name: i for i, name in enumerate(names)}
    n, m, s = idx[2], idx[3], idx[5]

    yield "s0", names, base+[{s: -1}, {0: -1 if r <= 35 else -2, m: 1}], obj
    yield "s12+", names, base+[{s: 1, 0: -12}], obj
    for k in range(1, 6):
        ge = base+[{0: 2*k, s: -1}, {0: -2*k, s: 1}]
        for j in range(1, r+1):
            ge.append({m: comb(r, j)-comb(r-k, j), idx[3, j, 2]: -1})
        yield f"k{k} high", names, ge+[{m: 1, 0: -k-1}], obj
        if k > 1 or r <= 35:
            yield f"k{k} low", names, ge+[{m: -1, 0: k}], obj
            continue

        # Here k=m=1. A single nonzero contraction has known exact rank.
        ge.extend([{0: 1, m: -1}, {0: -1, m: 1}])
        yield "pair zero", names, ge+[{idx[3, q, 2]: -1} for q in range(1, r+1)], obj
        ge.extend([{0: -comb(r-1, q-1), idx[3, q, 2]: 1} for q in range(1, r+1)])
        if r < 39:
            yield "pair nonzero", names, ge, obj
            continue

        # Rank 39. Split the final case by multiplication image growth.
        alpha, beta = 14, 317
        F = contraction_sum(names, r)
        A = add(obj, {0: 2**r}, 2*r+2, 8-(2*r+2))
        A = add(A, top_image(names, r), 50, -4)
        A = add(A, F, 1, -200*alpha)
        for t, H in [(34, F), (30, {0: r*2**30, n: 2**30, m: 2**30}),
                     *((t, support(names, r, t, 15)) for t in (31, 32, 33))]:
            yield f"growth {t}", names, ge+[add(A, H, t, 200*beta)], obj
        for t in range(beta//(alpha-1)+1, r+1):
            extended, more = names[:], ge[:]
            small(extended, more, r, t, alpha, beta)
            yield f"ideal {t}", extended, more, obj


def main():
    import argparse
    from dual_check import certify
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", type=int, nargs="*")
    args = parser.parse_args()
    if any(not 26 <= r <= 39 for r in args.ranks):
        parser.error("supported ranks: 26..39")
    count = 0
    for r in args.ranks or range(26, 40):
        records = []
        for branch, names, ge, obj in branches(r):
            value = certify(names, ge, obj, r)
            check(value > 2**r, (r, branch, value))
            records.append((value, branch))
        minimum, label = min(records)
        count += len(records)
        print(r, len(records), label, 10000*minimum//2**r, minimum, flush=True)
    print(count, "integer certificates")


if __name__ == "__main__":
    main()
