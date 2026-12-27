"""移动核、共同零化方向及双收缩。证明与各函数的适用条件见 KERNEL49.md。"""
from math import comb

from relaxation_check import add, check, model


def C(r, j):
    return comb(r, j) if 0 <= j <= r else 0


def _index(names):
    idx = {name: i for i, name in enumerate(names)}
    r = max(key[1] for key in idx if isinstance(key, tuple)
            and len(key) == 3 and key[0] == 2 and key[2] == 2)
    return idx, r


def profile(m, k, c, delta, s=None, t=None):
    """在 t 维补空间上比较移动核上界和像上界。"""
    s = 2*k if s is None else s
    t = c+(m-1)*delta if t is None else t
    check(m >= 1 and 0 <= delta <= c <= k and c <= t and 0 <= s <= 2*k,
          (m, k, c, delta, s, t))
    b = [0]
    for j in range(1, t+1):
        motion = (m-1)*delta*C(t-c-1, j-1)
        b.append(min(s*C(t, j-1), m*(C(t, j)-C(t-c, j))-motion))
    check(min(b) == 0, b)
    return b


def active(names, m, k, c, delta, s=None, t=None, exact=False):
    """调用方指定分支和已证的参数界。exact=True 仅适用于另证取等的分支。"""
    idx, r = _index(names)
    if t is None:
        t = min(r, c+(m-1)*delta)
    check(0 <= t <= r, t)
    b = profile(m, k, c, delta, s, t)
    rows = []
    for q in range(1, r+1):
        v = sum(w*C(r-t, q-j) for j, w in enumerate(b))
        row = {0: v, idx[3, q, 2]: -1}
        rows.append(row)
        if exact:
            rows.append({i: -n for i, n in row.items()})
    return rows


def second(idx, r, q, page):
    """第 2 列在指定页的维数。"""
    row = {0: r*C(r, q)-C(r, q+1), idx[2]: C(r, q)}
    for a in range(2, page):
        key = min((2, q, a), (8-a, r+a-1-q, a))
        if key in idx:
            row[idx[key]] = row.get(idx[key], 0)-1
    return row


def offer(names):
    """m=k=2 且第三列一次出射秩为 4。"""
    idx, r = _index(names)
    return [add(second(idx, r, q-1, 4), {idx[2, q, 3]: 1}, 2, -1)
            for q in range(3, r+1)]


def double(names):
    """在第五列第三页上有一个二维方向空间，其二重收缩为零。"""
    idx, r = _index(names)

    def M(j):
        return (r-2)*C(r-2, j)-C(r-2, j+1)

    def P(j):
        return M(j)+2*M(j-1)

    rows = []
    for q in range(4, r-2):
        image = add(second(idx, r, q, 3), second(idx, r, q-2, 4), 1, -1)
        for i in range(max(3, q-11), q):
            rows.append(add(second(idx, r, i, 3), image, P(q), -P(i)))
    return rows


def multiple(names, d, e):
    """所有 e 重收缩在 d 个给定方向上消失时，用 KERNEL49 式 (8)。"""
    idx, r = _index(names)
    check(1 <= e <= d <= r, (d, e))
    h = r-d

    def P(j):
        return sum(C(d, a)*(h*C(h, j-a)-C(h, j-a+1)) for a in range(e))

    rows = []
    for q in range(e+2, h):
        image = add(second(idx, r, q, 3), second(idx, r, q-e, 4), 1, -C(d, e))
        for i in range(max(e+1, q-11), q):
            rows.append(add(second(idx, r, i, 3), image, P(q), -P(i)))
    return rows


def _prefixes():
    count = 0
    for d in range(1, 9):
        for e in range(1, d+1):
            for h in range(e+2, 41):
                def weights(j):
                    return [C(d, a)*(h*C(h, j-a)-C(h, j-a+1)) for a in range(e)]

                old = weights(e+1)
                for j in range(e+2, h+1):
                    new = weights(j)
                    for a in range(e):
                        v = sum(new[:a+1])*sum(old)
                        check(sum(old[:a])*sum(new) <= v <= sum(old[:a+1])*sum(new),
                              (h, d, e, j, a))
                        count += 1
                    old = new
    return count

def _rank(rows):
    """分数域上的行消元。"""
    from fractions import Fraction
    pivots = {}
    for row in rows:
        v = list(map(Fraction, row))
        for j, x in enumerate(v):
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [w/x for w in v]
                break
            v = [a-x*b for a, b in zip(v, pivots[j])]
    return len(pivots)


def _examples():
    """四个小乘法表。e_0,e_3 与 e_1,e_2 分别配成辛对。"""
    from itertools import combinations
    omega = ((0, 0, 0, 1), (0, 0, 1, 0), (0, -1, 0, 0), (-1, 0, 0, 0))
    for mult, expected, contractions in [
        ([(1,), (0,)], [0, 2, 1], [(0, 1)]),
        ([(1, 2), (0, None)], [0, 3, 2], [(0, 1)]),
        ([(1, 2), (0, None), (None, 0)], [0, 3, 6, 2], [(0, 1)]),
        ([(1, 2), (0, 3)], [0, 4, 2], [(0,), (1,), (0, 1)]),
    ]:
        t, m = len(mult), len(mult[0])

        def basis(n, j):
            return [(i, a) for i in range(n)
                    for a in (combinations(range(t), j) if j >= 0 else ())]

        def action(j, dual=False):
            n, h = (4, m) if dual else (m, 4)
            source, target = basis(n, j), basis(h, j-1)
            mat = []
            for b, v in target:
                row = []
                for a, u in source:
                    value = 0
                    for i, w in enumerate(u):
                        if u[:i]+u[i+1:] == v:
                            index = mult[w][b if dual else a]
                            if index is not None:
                                value = (-1)**i*(omega[index][a] if dual else int(index == b))
                    row.append(value)
                mat.append(row)
            return mat

        check([_rank(action(j)) for j in range(t+1)] == expected, mult)
        for dirs in contractions:
            for j in range(len(dirs), t+1):
                low = j-len(dirs)
                left = action(j, True)
                right = action(low+1)
                z = len(basis(m, low+1))
                block = [row+[0]*z for row in left]
                for (b, v), row in zip(basis(4, low), right):
                    result = []
                    for a, u in basis(4, j):
                        factors = list(u)
                        value = int(a == b)
                        for w in dirs:
                            if w not in factors:
                                value = 0
                                break
                            value *= (-1)**factors.index(w)
                            factors.remove(w)
                        result.append(value*int(tuple(factors) == v))
                    block.append(result+row)
                # 缩去方向后，出射核的像落入入射像。
                check(_rank(block) == _rank(left)+_rank(right), (mult, dirs, j))


def main():
    from frontier49_data import THIRD
    names, _, _ = model(49)
    idx, r = _index(names)

    def value(row):
        return sum(THIRD[j]*n for j, n in row.items())

    _examples()
    check(multiple(names, 2, 2) == double(names), "two directions")
    print("weighted prefix checks:", _prefixes())
    check(not any(map(value, active(names, 2, 2, 2, 0, exact=True))), 'full image')
    bad = [sum(value(row) < 0 for row in rows) for rows in (offer(names), double(names))]
    check(bad == [24, 86], bad)
    k = value(second(idx, r, 30, 4))
    d = THIRD[idx[2, 31, 3]]
    check(d > 2*k and k > 0, (d, k))
    f = [value(second(idx, r, q, 7)) for q in (45, 46)]
    check(f == [0, 16], f)
    print("four active models; full-image failures and double failures:", *bad)
    print("q=31: d3 =", d, "> 2 K_30 =", 2*k, "; terminal dimensions:", *f)


if __name__ == "__main__":
    main()

