"""十维对偶的整数秩松弛。标准库精确算术，无数值容差。"""
from fractions import Fraction
from math import comb, gcd


def check(test, context):
    if not test:
        raise ArithmeticError(context)


def add(a, b, x=1, y=1):
    out = {k: x*v for k, v in a.items() if x*v}
    for k, v in b.items():
        val = out.get(k, 0) + y*v
        if val:
            out[k] = val
        elif k in out:
            del out[k]
    return out


def model(r, through_d3=False):
    # 坐标 0 表常数，2 到 5 四个列名依次代表 n-r, m, ell, s。
    def C(i):
        return comb(r, i) if 0 <= i <= r else 0

    def M(i):
        return r*C(i) - C(i+1)

    names = [None, 2, 3, 4, 5]

    def key(p, q, d):
        return min((p, q, d), (10-p-d, r+d-1-q, d))

    names += sorted({key(p, q, d) for d in range(2, 7)
                     for p in range(2, 9-d) for q in range(d-1, r+1)})
    idx = {name: i for i, name in enumerate(names)}

    def arrow(p, q, d):
        if p < 2 or p+d > 8 or q < d-1 or q > r:
            return {}
        return {idx[key(p, q, d)]: 1}

    def Z(p, q, d):
        row = {idx[p]: C(q)}
        if p == 2 and M(q):
            row[0] = M(q)
        for i in range(2, d+1):
            row = add(row, arrow(p, q, i), 1, -1)
        return row

    def B(p, q, d):
        row = {}
        for i in range(2, d+1):
            row = add(row, arrow(p-i, q+i-1, i))
        return row

    ge = []
    obj = {0: 2}
    for p in range(2, 6):
        for q in range(r+1):
            final = add(Z(p, q, 8-p), B(p, q, p-2), 1, -1)
            ge.append(final)
            obj = add(obj, final, 1, 1 if p == 5 else 2)
            T = M if p == 2 else C
            if p <= 4 and q and T(q-1):
                ge.append(add(Z(p, q-1, 2), Z(p, q, 2), T(q), -T(q-1)))
                if through_d3 and p in (2, 3):
                    ge.append(add(Z(p, q-1, 3), Z(p, q, 3), T(q), -T(q-1)))
    return names, ge, obj


def solve(names, ge, obj):
    # 每行表示一个基变量等于稀疏线性式除以正整数。-1 留给目标。
    first = len(names)
    basis = {first+i: (row, 1) for i, row in enumerate(ge)}
    check(all(row.get(0, 0) >= 0 for row in ge), "infeasible origin")
    basis[-1] = obj, 1
    count = 0
    while True:
        cost, denom = basis[-1]
        neg = [j for j, v in cost.items() if j and v < 0]
        if not neg:
            break
        enter = min(neg, key=lambda j: (cost[j], j)) if count < 1000 else min(neg)
        leave = min((Fraction(row.get(0, 0), -row[enter]), k)
                    for k, (row, _) in basis.items() if k != -1 and row.get(enter, 0) < 0)[1]
        pivot, den = basis.pop(leave)
        pivot = pivot.copy()
        div = -pivot.pop(enter)
        pivot[leave] = -den
        for k, (row, den) in basis.items():
            if enter in row:
                row = add(row, pivot, div, row[enter])
                del row[enter]
                den *= div
                g = gcd(den, *row.values())
                if g > 1:
                    row = {i: v//g for i, v in row.items()}
                    den //= g
                basis[k] = row, den
        basis[enter] = pivot, div
        count += 1
    check(all(row.get(0, 0) >= 0 for row, _ in basis.values()), "feasibility")
    # 把末行的松弛变量展开回原坐标，逐项检查下界证书。
    st = {}
    for j, v in cost.items():
        check(v >= 0, "dual sign")
        st = add(st, {j:1} if j < first else ge[j-first], 1, v)
    check(st == {j:denom*v for j,v in obj.items()}, "dual")
    # 另将基解代回初始约束，检查确实取到这个连续极值。
    sol = {i: Fraction(row.get(0, 0), den) for i, (row, den) in basis.items()}
    sol[0] = 1

    def value(row):
        return sum(sol.get(i, 0)*v for i, v in row.items())

    check(all(value(row) >= 0 for row in ge), "primal")
    check(value(obj) == Fraction(cost[0], denom), "objective")
    return value(obj)


def branch(r, k, through_d3=False):
    """k=0 取 s=0,m≥1。k<end 时固定 s=2k，末支为 s≥2end。"""
    end = 4 if through_d3 else 3
    check(0 <= k <= end, "branch")
    names, ge, obj = model(r, through_d3)
    m, s = names.index(3), names.index(5)
    for row in ge+[obj]:
        if k == 0 and m in row:
            row[0] = row.get(0, 0) + row[m]
        if s in row:
            row[0] = row.get(0, 0) + 2*k*row[s]
            if k < end:
                del row[s]
    if 0 < k < end:
        for q in range(1, r+1):
            ge.append({m: comb(r, q)-comb(r-k, q), names.index((3, q, 2)): -1})
    return solve(names, ge, obj)


def shadow(r, q, size):
    """同次数按首因子分块，块内按子集的二进制掩码递增。"""
    full, rem = divmod(size, comb(r, q))
    total = full*comb(r, q-1)
    while rem:
        i = q
        while comb(i+1, q) <= rem:
            i += 1
        rem -= comb(i, q)
        total += comb(i, q-1)
        q -= 1
    return total


def example(r, ell, t, v_left, y, expected):
    # 未列秩为零，v 由转置反射。
    C = [comb(r, q) for q in range(r+1)] + [0]
    M = [r*C[q]-C[q+1] for q in range(r+1)]
    t = [0] + t + [0]
    v = [0] + [v_left[min(q, r+1-q)-1] for q in range(1, r+1)]
    y = [0]*3 + y + [0]*(r-2-len(y))
    yr = [0]*3 + y[:2:-1]
    check(len(t) == r+2 and len(y) == r+1, "length")
    if r % 4 == 3:
        check(v[(r+1)//2] % 2 == 0, "alternating block")
    qs = range(r+1)
    a = [M[q]-t[q] for q in qs]
    f = [a[q]-y[q] for q in qs]
    h = [ell*C[q]-v[q]-t[q+1] for q in qs]
    g = [h[q]-yr[q] for q in qs]
    check(min(t+v+y+f+g) >= 0, "negative rank or cell")
    b = 2+2*sum(f+g)
    check(b == expected and b < 2**r, "example total")

    # 与一般模型独立比对每个形式秩。
    names, ge, obj = model(r)

    def variable(name):
        if name is None:
            return 1
        if isinstance(name, int):
            return ell if name == 4 else 0
        p, q, d = name
        return {(2, 2): t, (4, 2): v, (2, 4): y}.get((p, d), [0]*(r+1))[q]

    x = [variable(name) for name in names]

    def value(row):
        return sum(x[i]*v for i, v in row.items())

    check(all(value(row) >= 0 for row in ge) and value(obj) == b, "model")
    for dims in [a, f]:
        for q in range(2, r+1):
            check(dims[q]*M[q-1] <= dims[q-1]*M[q], ("hook", r, q))
    # 原始列上的边界、循环旗标。右边三列由取正交补决定。
    flags = [C[1:], [a[q]+C[q+1] for q in qs], [f[q]+C[q+1] for q in qs],
             t[1:], [h[q]+t[q+1] for q in qs], [g[q]+t[q+1] for q in qs]]
    for dims in flags:
        for q in range(1, r+1):
            check(dims[q]*C[q-1] <= dims[q-1]*C[q], ("contraction", r, q))
            check(shadow(r, q, dims[q]) <= dims[q-1], ("shadow", r, q))
    print(f"formal table r={r}, ell={ell}: {b} < {2**r}")


if __name__ == "__main__":
    for rank in range(1, 18):
        bound = solve(*model(rank))
        # 若所有自对偶块交替或没有自对偶块，配对总秩为偶数。
        if rank in (3, 4, 6):
            check(bound > 2**rank-4, ("rounding", rank, bound))
        elif rank <= 16:
            check(bound >= 2**rank, ("lower bound", rank, bound))
        print(f"r={rank:2d}   min={bound}")
    for rank in range(17, 21):
        ratios = [1000*branch(rank, k)//2**rank for k in range(4)]
        check(min(ratios) >= 1000, ("odd cohomology", rank, ratios))
        print(f"r={rank:2d}   floor(1000 L / 2^r)={ratios}")
    # The strengthened model has two more contraction inequalities per degree.
    expected = {21: [1095, 1081, 1125, 1104, 1082],
                22: [1075, 1044, 1107, 1087, 1051],
                23: [1028, 1010, 1056, 1038, 1013]}
    for rank, target in expected.items():
        values = [branch(rank, k, through_d3=True) for k in range(5)]
        ratios = [1000*v//2**rank for v in values]
        check(ratios == target and min(ratios) > 1000, ("E4", rank, ratios))
        if rank == 23:
            check(values[1] == Fraction(56218909724, 6633), values[1])
        print(f"r={rank} E4   floor(1000 L / 2^r)={ratios}")
    gap = branch(24, 1, through_d3=True)
    check(gap == Fraction(2327748675929, 148665) < 2**24, ("gap", gap))
    print(f"r=24, s=2: relaxed minimum {gap} below target")
    example(17, 40,
            [40, 648, 4896, 22848, 73440, 171360, 297024, 379236, 393822,
             318240, 204204, 102816, 39780, 11424, 2295, 288, 17],
            [32, 544, 4352, 21760, 76160, 198016, 392224, 573716, 654160],
            [8, 119, 800, 3145, 7616, 9724], 129372)
    example(20, 48,
            [48, 922, 8360, 47500, 189240, 560082, 1271328, 2248080, 3100800,
             3527160, 3233230, 2441880, 1511640, 759696, 305235, 95760, 22610,
             3780, 399, 20],
            [38, 760, 7220, 43320, 184110, 589152, 1472880, 2945760, 4534920,
             5620200],
            [10, 180, 1501, 7620, 25840, 59280, 73644], 932368)
