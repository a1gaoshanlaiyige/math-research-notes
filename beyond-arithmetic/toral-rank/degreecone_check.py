"""Mixed rank cone. Verify each ray and the full chain of restriction operators."""
from math import comb
from fractions import Fraction as Q
from mixed_check import block


def transfer(m, d, row):
    assert len(row) == m+d+1
    ans = []
    for i in range(m+d):
        if i < min(m, d):
            s = Q(m-i, m)*row[i]
        elif i >= max(m, d):
            s = Q(i+1-d, m)*row[i+1]
        elif m > d:
            s = Q((m-i)*(m-i+d)*row[i] + (i+1-d)*(i+1)*row[i+1], m*(m+1))
        else:
            s = Q(0)
        ans.append(s)
    return ans


def ray(n, d, j, m):
    """At an m-plane, use coefficient splitting, independent of transfer()."""
    if j < min(n, d):
        return [comb(m, i) if j <= i <= m else 0 for i in range(m+d+1)]
    if j > max(n, d):
        return ray(n, d, n+d-j, m)[::-1]
    if n < d:
        return [int(n == m and i == j) for i in range(m+d+1)]
    a = j-d
    out = [0]*(m+d+1)
    if m >= d:
        for t in range(n-m+1):
            part = block(m, d, a-t)
            for i, v in enumerate(part):
                out[i] += comb(n-m, t)*v
    return out


def check(n, d, j):
    full = ray(n, d, j, n)
    down = transfer(n, d, full)
    defect = [full[0]]+[full[i]-down[i]-down[i-1] for i in range(1, n+d)]+[full[-1]]
    assert [i for i, v in enumerate(defect) if v] == [j] and defect[j] > 0
    assert down == ray(n, d, j, n-1)
    # Repeat with integer data after direct verification of each step.
    for m in range(n-1, 0, -1):
        down = [int(x) for x in down]
        down = transfer(m, d, down)
        assert down == ray(n, d, j, m-1)


if __name__ == "__main__":
    count = 0
    for n in range(1, 18):
        for d in range(1, 14):
            for j in range(n+d+1):
                check(n, d, j)
                count += 1
    print(count, "ray profiles and all restriction dimensions passed")

