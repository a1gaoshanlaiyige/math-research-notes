"""PD10 with 24 independent classes. Certify each branch using rational arithmetic."""
from math import comb
from fractions import Fraction
from relaxation_check import add, check, model, solve

R = 24


def run(k, *, m_min=0, m_max=None, n_min=24, n_max=None, ell_min=0, ell_max=None,
        paired=None, expansion=None, defect=None):
    names, ge, obj = model(R, through_d3=True)
    mr, nr, lr, sr = (names.index(i) for i in (3, 2, 4, 5))
    # Here k=5 means s>=10. Other k fix s=2k exactly.
    check(0 <= k <= 5, k)
    if 0 < k < 5:
        for q in range(1, R+1):
            ge.append({mr: comb(R, q)-comb(R-k, q), names.index((3, q, 2)): -1})
    lower = {mr: m_min, nr: n_min-R, lr: ell_min, sr: 2*k}
    fixed = set() if k == 5 else {sr}
    for i, cap in [(mr, m_max), (nr, None if n_max is None else n_max-R),
                   (lr, ell_max)]:
        if cap is not None:
            if cap == lower[i]:
                fixed.add(i)
            else:
                ge.append({0: cap, i: -1})
    if paired is not None:
        check((k, m_min, m_max) == (1, 1, 1) and paired in (0, 1), "rank one")
        for q in range(1, R+1):
            index = names.index((3, q, 2))
            lower[index] = paired*comb(R-1, q-1)
            fixed.add(index)
    if expansion:
        check((n_min, m_min, ell_min) == (n_max, m_max, ell_max) and k != 5,
              "the extra inequality uses fixed Betti numbers")
        # F = sum of the final dimensions in column 2, q>=2.
        F = {0: sum(n_min*comb(R,q)-comb(R,q+1) for q in range(2,R+1))}
        for q in range(2, R+1):
            for i in range(2, min(6, q+1)+1):
                key = min((2, q, i), (8-i, R+i-1-q, i))
                F = add(F, {names.index(key): -1})
        b = 2+2*(n_min+m_min+ell_min)+2*k
        chi = b-4*(m_min+k)
        alpha, t0 = expansion
        x, y = alpha.numerator, alpha.denominator
        row = add(obj, F, b*y, -4*x)
        row[0] += 4*x*n_min*2**t0 - y*2**R*chi
        ge.append(row)
    for row in ge+[obj]:
        for i in list(row):
            if i in lower:
                row[0] = row.get(0, 0)+lower[i]*row[i]
                if i in fixed:
                    del row[i]
    if defect:
        check(len(fixed) == 4 and not expansion, "only fixed Betti coordinates")
        alpha, t = defect
        # Append independent nonnegative variables a, b, c. The constant
        # 1 and t dimensions are from HU in degrees 10 and 2.
        a, b, c = range(len(names), len(names)+3)
        names += ["VU", "H4U", "H6U"]
        n, ell = n_min, ell_min
        cap = (alpha.numerator*t-1)//alpha.denominator-t-1
        ge.extend([{0: cap, a: -1, b: -1, c: -1},
                   {0: ell, a: -1}, {0: ell, b: -1}, {0: n, c: -1}])
        for q in range(1, R+1):
            D, E = comb(R,q), comb(R,q-1)
            u, v = comb(t,q), comb(t,q+1)
            hook = n*D-comb(R,q+1)
            i = names.index((2,q,2))
            j = names.index((4,min(q,R+1-q),2))
            h = names.index((2,R+1-q,2))
            ge.extend([
                {0: hook-t*D+v, a: E, i: -1},
                {0: ell*(D-u), a: u-D, b: E, j: -1},
                {0: ell*(D-u), b: u-D, c: E, h: -1},
                {0: hook-n*u+v, c: u, i: -1},
            ])
    # The pivot table stores only nonzero coefficients.
    return solve(names, [{j: w for j, w in row.items() if w} for row in ge], obj)


def certify(label, k, **limits):
    value = run(k, **limits)
    check(value >= 2**R, (label, limits, value))
    print(label, 1000*value//2**R, flush=True)


def main():
    least = None
    certify("s>=10", 5)
    for k in range(2, 5):
        certify(f"s={2*k}, m<={k}", k, m_max=k)
        certify(f"s={2*k}, m>={k+1}", k, m_min=k+1)
    certify("s=0, m>=2", 0, m_min=2)
    certify("s=0, m>=1, n>=25", 0, m_min=1, n_min=25)
    certify("s=2, m>=2", 1, m_min=2)
    certify("s=2, n>=26", 1, n_min=26)
    for v in [0, 1]:
        certify(f"s=2, m=1, dim(Wz)={v}", 1, m_min=1, m_max=1, paired=v)
    print("Bracketed tuples below use a scale of 10000. All other rows use 1000.")
    for n, m, k, lo, hi in [(24, 1, 0, 57, 58), (24, 0, 1, 55, 57), (25, 0, 1, 58, 59)]:
        case = dict(n_min=n, n_max=n, m_min=m, m_max=m)
        certify(f"n={n}, m={m}, s={2*k}, ell<{lo}", k, ell_max=lo-1, **case)
        certify(f"n={n}, m={m}, s={2*k}, ell>{hi}", k, ell_min=hi+1, **case)
        for ell in range(lo, hi+1):
            gap = run(k, ell_min=ell, ell_max=ell, **case)
            check(gap < 2**R, ("unexpected bound", n, m, ell, 2*k, gap))
            alpha, t0 = ((Fraction(19, 6), 14) if m and ell == 57 else
                         (Fraction(4), 15) if m else (Fraction(3), 14))
            stronger = run(k, ell_min=ell, ell_max=ell, expansion=(alpha, t0), **case)
            check(stronger >= 2**R, ("expansion", n, m, ell, 2*k, stronger))
            defects = [run(k, ell_min=ell, ell_max=ell, defect=(alpha, t), **case)
                       for t in range(t0+1, R+1)]
            check(min(defects) >= 2**R, ("defect", n,m,ell,2*k,defects))
            for label, bound in [("expansion", stronger), ("small ideal", min(defects))]:
                if least is None or bound < least[0]:
                    least = (bound, label, (n, m, ell, 2*k))
            print(f"({n},{m},{ell},{2*k}) baseline / expansion / small ideal",
                  10000*gap//2**R, 10000*stronger//2**R, 10000*min(defects)//2**R, flush=True)
    check(least == (Fraction(6564108064826702, 391030759), "expansion", (24, 1, 57, 0)),
          least)
    print("Smallest strengthened bound:", *least, "excess:", least[0]-2**R)


if __name__ == "__main__":
    main()
