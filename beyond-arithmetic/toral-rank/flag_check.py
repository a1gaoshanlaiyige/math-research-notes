"""PD10 rank 25. Exact rational lower bounds using flags of multiplication images."""
from math import comb
from relaxation_check import add, check, model, solve

R = 25


def contraction_sum(names, r):
    """Sum of final dimensions in columns 2 (q>=2) and 3 (q>=1)."""
    total = {}
    for p, low in ((2, 2), (3, 1)):
        for q in range(low, r+1):
            total = add(total, {names.index(p): comb(r, q)})
            if p == 2:
                total = add(total, {0: r*comb(r, q)-comb(r, q+1)})
            for j in range(2, min(8-p, q+1)+1):
                key = min((p, q, j), (10-p-j, r+j-1-q, j))
                total = add(total, {names.index(key): -1})
    return total


def deficient(names, ge, r, t, alpha, beta, split):
    """dim RU < alpha*t - beta. All four Betti parameters still symbolic."""
    a, b, c = range(len(names), len(names)+3)
    names.extend(['VU', 'H4U', 'H6U'])
    n0, ell = names.index(2), names.index(4)
    cap = (alpha-1)*t-beta-2
    check(cap >= 0, (alpha, t, beta))
    ge.extend([{0: cap, a: -1, b: -1, c: -1}, {ell: 1, a: -1}, {ell: 1, b: -1},
               {0: r, n0: 1, c: -1}])
    for q in range(1, r+1):
        D, E = comb(r, q), comb(r, q-1)
        u, v = comb(t, q), comb(t, q+1)
        i = names.index((2, q, 2))
        j = names.index((4, min(q, r+1-q), 2))
        h = names.index((2, r+1-q, 2))
        ge.extend([
            {0: (r-t)*D-comb(r, q+1)+v, n0: D, a: E, i: -1},
            {ell: D-u, a: u-D, b: E, j: -1},
            {ell: D-u, b: u-D, c: E, h: -1},
            {0: r*(D-u)-comb(r, q+1)+v, n0: D-u, c: u, i: -1},
        ])
        if not split:
            continue
        # On the annihilator of U only the r-t outside coordinates act.
        M = N = 0
        for d in range(min(q, r-t)+1):
            M += comb(t, q-d)*comb(r-t, d)
            if d:
                N += comb(t, q-d)*comb(r-t, d-1)
            if M and 0 < d < r-t:
                ge.extend([
                    {0: r*(D-M), n0: D-M, ell: N, c: M, b: -N, i: -1},
                    {ell: D-M+N, b: M, a: -N, j: -1},
                ])


def bound(k, *, m=0, mcap=None, n=R, ncap=None, ell=0, lcap=None,
          paired=None, flag=None, r=R, tail=False):
    names, ge, obj = model(r, through_d3=True)
    m0, n0, l0, s0 = (names.index(i) for i in (3, 2, 4, 5))
    lower = {m0: m, n0: n-r, l0: ell, s0: 2*k}
    fixed = set() if tail else {s0}
    for i, hi in [(m0, mcap), (n0, None if ncap is None else ncap-r), (l0, lcap)]:
        if hi is not None:
            check(hi >= lower[i], 'limits')
            if hi == lower[i]:
                fixed.add(i)
            else:
                ge.append({0: hi, i: -1})
    if not tail and 0 < k <= r:
        for q in range(1, r+1):
            ge.append({m0: comb(r, q)-comb(r-k, q), names.index((3, q, 2)): -1})
    if paired is not None:
        check((k, m, mcap) == (1, 1, 1) and not tail and paired in (0, 1), 'pairing')
        for q in range(1, r+1):
            i = names.index((3, q, 2))
            lower[i] = paired*comb(r-1, q-1)
            fixed.add(i)
    if flag:
        check(mcap == m and not tail, 'odd Betti numbers fixed')
        alpha, beta, cutoff, t = flag
        if t > 0:
            deficient(names, ge, r, t, alpha, beta, split=(m+k > 1))
        else:
            # Necessary under L<=2^r. Replace b(B) by the smaller 2r+2
            # multiplying the nonpositive difference L-2^r.
            A = add(obj, {0: 2**r}, 2*r+2, 4*(m+k)-(2*r+2))
            F = contraction_sum(names, r)
            if t == 0:
                ge.append(add(A, F, cutoff, -4*(alpha*cutoff-beta)))
            else:
                delta = cutoff-1
                G = add(A, F, delta, -4*alpha*delta)
                ge.append(add(G, {0: r, n0: 1, m0: 1}, 1, 4*beta*2**delta))
    for row in ge+[obj]:
        for j in list(row):
            if j in lower:
                row[0] = row.get(0, 0)+lower[j]*row[j]
                if j in fixed:
                    del row[j]
    return solve(names, [{j: w for j, w in row.items() if w} for row in ge], obj)


def main():
    records = []

    def verify(label, k, **kwargs):
        x = bound(k, **kwargs)
        print(label, 10000*x//2**R, x, flush=True)
        check(x > 2**R, (label, kwargs, x))
        records.append((x, label))

    verify("s>=12", 6, tail=True)
    for k in range(2, 6):
        verify(f"s={2*k},m<={k}", k, mcap=k)
        verify(f"s={2*k},m>={k+1}", k, m=k+1)
    verify("s=0,m>=2", 0, m=2)
    verify("s=2,m>=2", 1, m=2)
    unit = dict(m=1, mcap=1)
    verify("s=2,m=1,zero", 1, paired=0, **unit)
    verify("s=2,m=1,nonzero,n>=26", 1, paired=1, n=26, **unit)
    pair = dict(**unit, paired=1, ncap=R)
    verify("s=2,m=1,nonzero,n=25,l<=58", 1, lcap=58, **pair)
    verify("s=2,m=1,nonzero,n=25,l>=61", 1, ell=61, **pair)

    for label, k, beta, cutoff, kw in [
        ('m=1,s=0', 0, 130, 19, unit),
        ('m=0,s=2', 1, 130, 19, dict(mcap=0)),
        ('pair59', 1, 109, 20, dict(**pair, ell=59, lcap=59)),
        ('pair60', 1, 106, 20, dict(**pair, ell=60, lcap=60)),
    ]:
        alpha = 10
        start = (beta+1)//(alpha-1)+1
        for t in [-1, 0, *range(start, R+1)]:
            verify(f"{label}({t})", k, flag=(alpha, beta, cutoff, t), **kw)

    print("Certificates:", len(records), "least:", *min(records))


if __name__ == '__main__':
    main()
