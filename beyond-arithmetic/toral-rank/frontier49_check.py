"""Exact substitution at independent rank 49. No LP solver or tolerance is used."""
from math import comb

from density_check import extra_knots, strengthen
from forty_check import third_column
from frontier49_data import FIRST, SECOND, THIRD
from frontier49_nodes import NODES
from midpoints_check import midpoint_row
from relaxation_check import add, check, model
from transfer_check import Fourth

R = 49


def C(q):
    return comb(R, q) if 0 <= q <= R else 0


def base():
    names, rows, obj = model(R, through_d3=True)
    strengthen(names, rows, R)
    extra_knots(names, rows, R)
    rows.extend(midpoint_row(names, R, i) for i in range(R//2+2, R))
    third_column(names, rows, R, 2)
    for i, x in enumerate((0, 2, 129, 4), 1):
        rows.extend([{i: 1, 0: -x}, {i: -1, 0: x}])
    for q in range(1, R+1):
        x = 2*(C(q)-comb(R-2, q))
        j = names.index((3, q, 2))
        rows.extend([{j: 1, 0: -x}, {j: -1, 0: x}])
    return names, rows, obj


def arrow(idx, p, q, page):
    if page == 2 and p == 0:
        return {0: C(q)}
    if page == 2 and p == 8:
        return {0: C(q-1)}
    if p < 2 or p+page > 8:
        return {}
    key = min((p, q, page), (10-p-page, R+page-1-q, page))
    return {idx[key]: 1}


def window(idx, a, b):
    """Interior coordinates of Delta, multiplied by R*(R+1)."""
    d = b-a-1
    V = [{} for _ in range(R+d+1)]
    for p in range(a, b-1):
        for page in range(2, b+1-p):
            for q in range(page-1, R+1):
                i = p-a+q
                V[i] = add(V[i], arrow(idx, p, q, page))
    U = []
    for i in range(R+d):
        if i < d:
            term = add(V[i], {}, (R+1)*(R-i))
        elif i >= R:
            term = add(V[i+1], {}, (R+1)*(i+1-d))
        else:
            term = add(V[i], V[i+1], (R-i)*(R-i+d), (i+1-d)*(i+1))
        U.append(term)
    for i in range(1, R+d):
        yield add(V[i], add(U[i-1], U[i]), R*(R+1), -1)


def image_rows(idx, p):
    """Restriction to W R^p in the next source. See FRONTIER49 (1)."""
    u = arrow(idx, p, 1, 2)
    ambient = {idx[4]: 1} if p in (2, 4) else (
        {idx[5]: 1} if p == 3 else {idx[2]: 1, 0: R})
    for j in range(1, R+1):
        target = arrow(idx, p+2, j, 2)
        for i in range(1, min(j, R-1)+1):
            cap = add(u, arrow(idx, p, i+1, 2), C(i), -1)
            rest = add(add(ambient, u, 1, -1), target, C(j), -1)
            yield add(rest, cap, C(i-1), C(j-1))


def third_rows(idx):
    """All comparisons (2), including those across nonconsecutive degrees."""
    def outgoing(q, stop):
        row = {}
        for page in range(3, stop+1):
            if q >= page-1:
                row = add(row, arrow(idx, 3, q, page))
        return row

    for stop in (3, 4, 5):
        for i in range(2, R-2):
            loss = add({idx[3]: C(i)-comb(R-2, i)}, arrow(idx, 3, i, 2), 1, -1)
            net = add(outgoing(i, stop), loss, 1, -1)
            for j in range(i+1, R-1):
                yield add(outgoing(j, stop), net, comb(R-2, i), -comb(R-2, j))


def fifth_rows(idx):
    """The shifted source at b3=2, b5=4, d_{3,1,2}=4."""
    for q in range(2, R-1):
        yield add(arrow(idx, 5, q+1, 3), arrow(idx, 5, q, 3),
                  comb(R-2, q-1), -comb(R-2, q))


def interpolations(names):
    col = Fourth(names, R)
    count = 0
    lines = NODES.split()
    check(len(set(lines)) == len(lines) == 621, "node lists")
    for line in lines:
        check(len(line) % 6 == 2 and line.isdecimal(), "node encoding")
        triples = [(int(line[i:i+2]), int(line[i+2:i+4]), int(line[i+4:i+6]))
                   for i in range(2, len(line), 6)]
        count += len(triples)
        yield col.transfer(int(line[:2]), triples)
    check(count == 13101, "node count")


def value(row, point):
    return sum(c*point[k] for k, c in row.items())


def main():
    names, rows, obj = base()
    idx = {key: i for i, key in enumerate(names)}
    for point in (FIRST, SECOND, THIRD):
        check(len(names) == len(point) == 364 and point[0] == 1, "coordinates")
        check(all(type(x) is int and x >= 0 for x in point), "nonnegative integers")
    small = []
    full = []
    for a in range(9):
        for b in range(a+2, 11):
            for row in window(idx, a, b):
                full.append(row)
                if a >= 2 and b <= 8 and a+b <= 10 and min(row.values(), default=0) < 0:
                    small.append(row)
    cuts = list(interpolations(names))
    initial = rows + small + cuts[:60]
    common = rows + full + cuts[:60]
    check(len(initial) == 1287 and len(small) == 442, "initial relaxation")
    check(all(value(row, FIRST) >= 0 for row in common), "first table")
    images = {p: list(image_rows(idx, p)) for p in (2, 3, 4, 6)}
    rejected = {p: sum(value(row, FIRST) < 0 for row in block)
                for p, block in images.items()}
    check(rejected[2] == 169 and rejected[4] == 179, "first exclusion")
    check(49*FIRST[idx[2, 1, 2]]-FIRST[idx[2, 2, 2]] == 25, "cubic cap")
    check(FIRST[idx[4, 25, 2]]-33*C(25) == 3269046735127871, "explicit failure")
    blocks = [row for block in images.values() for row in block]
    final = rows + full + cuts[:470] + blocks
    for i, row in enumerate(final):
        check(all(type(c) is int for c in row.values()), i)
        check(value(row, SECOND) >= 0, ("second table", i))
    later = list(third_rows(idx))
    shifted = list(fifth_rows(idx))
    check(len(later) == 3105 and len(shifted) == 46, "later pages")
    check(sum(value(row, SECOND) < 0 for row in later) == 1200, "second exclusion")
    check(SECOND[idx[3, 21, 3]] == 24430813928842 and SECOND[idx[3, 47, 3]] == 0,
          "third column")
    last = final + later + shifted + cuts[470:]
    check((len(common), len(final), len(last)) == (3170, 8476, 11778), "row counts")
    for i, row in enumerate(last):
        check(all(type(c) is int for c in row.values()), i)
        check(value(row, THIRD) >= 0, ("third table", i))
    totals = [value(obj, x) for x in (FIRST, SECOND, THIRD)]
    check(totals == [557314819504674, 557314819359072, 559566621537674], "total")
    check(max(totals) < 2**R, "comparison")
    print("base, window, interpolation, per image block:", len(rows), len(full),
          len(cuts), len(images[2]))
    print("first:", totals[0], "rows", len(common), "image failures", rejected)
    print("second:", totals[1], "rows", len(final), "gap", 2**R-totals[1])
    print("third:", totals[2], "rows", len(last), "gap", 2**R-totals[2])


if __name__ == "__main__":
    main()
