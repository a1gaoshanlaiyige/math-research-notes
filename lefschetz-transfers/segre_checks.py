"""Solve the tensor-product equations over Q without primitive projections.
Python 3.10+. See segre-line.md. No third-party packages.
"""
from fractions import Fraction as F


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def solve(m):
    # (i, b) represents e_i times xi^b. L means the sum on both factors.
    basis = [(i, b) for i in range(m+1) for b in (0, 1)]

    def up(v):
        i, b = v
        return ([(i+1, b)] if i < m else []) + ([(i, 1)] if not b else [])

    def down(v):
        return [w for w in basis if sum(w)+1 == sum(v)]

    # One variable for each matrix entry in R of cohomological degree -2.
    col = {(v, w): j for j, (v, w) in
           enumerate((x, y) for x in basis for y in down(x))}
    pivots = {}
    for v in basis:
        for w in basis:
            if sum(w) != sum(v)+1:
                continue
            # (L^2 R + 2 L R L + R L^2)_{w,v} = (2 L)_{w,v}
            row = {}

            def add(x, y, a):
                k = col[x, y]
                row[k] = row.get(k, F(0))+a

            for z in down(v):
                for h in up(z):
                    if w in up(h):
                        add(v, z, 1)
            for z in up(v):
                for h in down(z):
                    if w in up(h):
                        add(z, h, 2)
                for h in up(z):
                    add(h, w, 1)
            rhs = F(2*(w in up(v)))
            while row:
                k = min(row)
                if k not in pivots:
                    d = row.pop(k)
                    pivots[k] = ({j: x/d for j, x in row.items()}, rhs/d)
                    break
                scale = row.pop(k)
                tmp, b = pivots[k]
                rhs -= scale*b
                for j, x in tmp.items():
                    row[j] = row.get(j, F(0))-scale*x
                    if not row[j]:
                        del row[j]
            else:
                check(not rhs, (m, "consistency"))
    check(len(pivots) == len(col), (m, "unique"))
    values = {}
    for k in sorted(pivots, reverse=True):
        row, b = pivots[k]
        values[k] = b-sum(x*values[j] for j, x in row.items())
    return [values[col[(i, 0), (i-1, 0)]] for i in range(1, m+1)]


def c(i, m):
    return F(i % 2) + (F((-1)**i*i, m+1) if m % 2 == 0 else 0)


if __name__ == "__main__":
    total = 0
    for m in range(65):
        for i, d in enumerate(solve(m), 1):
            target = ((m+1-i)*c(i, m+1)+i*c(i-1, m-1))/(m+1)
            check(d == target and d > 0, (m, i, d, target))
            total += 1
    print(f"0 <= m <= 64, {total} exact positive coefficients checked")
