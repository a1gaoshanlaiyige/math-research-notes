"""Sharp small symmetric rank gaps. Exact rational elimination, no dependencies."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb


def basis(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def rank(columns):
    reduced = {}
    for col in columns:
        vec = list(map(Q, col))
        for i in range(len(vec)):
            if not vec[i]:
                continue
            if i not in reduced:
                reduced[i] = [v/vec[i] for v in vec]
                break
            vec = [a-vec[i]*b for a, b in zip(vec, reduced[i])]
    return len(reduced)


def ranks(mu, directions):
    """Only parameter directions change. Every coefficient vector is retained."""
    n, k = len(directions[0]), len(directions)
    src = basis(n)
    assert rank(directions) == k
    out = []
    for j in range(1, k+1):
        target = list(combinations(range(k), j-1))
        cols = []
        for word in combinations(range(k), j):
            for a in src:
                blocks = {}
                for i, letter in enumerate(word):
                    w = directions[letter]
                    assert mu(w, a) == mu(a, w)
                    block = [(-1)**i*x for x in mu(w, a)]
                    blocks[word[:i]+word[i+1:]] = block
                cols.append([v for t in target for v in blocks.get(t, [0]*len(block))])
        out.append(rank(cols))
    return out


def mean(row):
    n = len(row)
    return sum(Q(2*(n+1-j)*v, n*(n+1)*comb(n, j))
               for j, v in enumerate(row, 1))


def slack(full, small):
    n = len(full)
    assert len(small) == n-1
    values = [n*(n+1)*v-(n-j)*(n-j+1)*full[j-1]-j*(j+1)*full[j]
              for j, v in enumerate(small, 1)]
    assert all(x >= 0 and x % 2 == 0 for x in values)
    assert mean(small) >= mean(full)
    return values


def check_flag(mu, directions, d):
    rows = [ranks(mu, directions[:k]) for k in range(1, len(directions)+1)]
    assert rows[0] == [d] and rows[1][0]+rows[1][1] == 3*d-1
    if len(rows) >= 3:
        a, c = [x//2 for x in slack(rows[2], rows[1])]
        assert c >= 1 and (a-c) % 3 == 0
        assert mean(rows[1])-mean(rows[2]) == Q(a+c, 18)
        assert d-mean(rows[2]) >= Q(4, 9)
    if len(rows) >= 4:
        A, B, C = slack(rows[3], rows[2])
        assert A+Q(2*B, 3)+C == 120*(mean(rows[2])-mean(rows[3]))
        assert d-mean(rows[3]) >= Q(1, 2)
    return rows


def check_veronese():
    gaps = {(2, 2): Q(1, 3), (3, 2): Q(11, 18), (3, 3): Q(11, 18),
            (4, 2): Q(3, 4), (4, 3): Q(17, 20), (4, 4): Q(17, 20)}
    for (n, d), gap in gaps.items():
        def mu(x, y):
            return [x[i]*y[j]+x[j]*y[i] for i, j in
                    combinations_with_replacement(range(d), 2)]

        row = check_flag(mu, basis(n), d)[-1]
        expected = [0]+[d*comb(d, j)-comb(d, j+1) for j in range(1, d+1)]
        for _ in range(n-d):
            expected = [a+b for a, b in zip([0]+expected, expected+[0])]
        assert row == expected[1:] and d-mean(row) == gap
        print(n, d, row, gap)


def check_segre():
    def mu(x, y):
        return [x[i]*y[j]+x[j]*y[i] for i in (0, 1) for j in (2, 3)]

    directions = [(1, 2, 1, -1), (2, 3, 0, 1), (1, -2, 3, 0), (0, 1, 0, 1)]
    rows = check_flag(mu, directions, 3)
    assert rows == [[3], [4, 4], [4, 11, 4], [4, 16, 15, 4]]
    assert 3-mean(rows[2]) == Q(4, 9) and 3-mean(rows[3]) == Q(13, 20)
    print("Segre:", rows, "gaps", 3-mean(rows[2]), 3-mean(rows[3]))


def check_grids():
    assert [Q(j, 20) for j in range(10) if Q(j, 20) >= Q(4, 9)] == [Q(9, 20)]
    assert [Q(j, 18) for j in range(9) if Q(4, 9) <= Q(j, 18) <= Q(9, 20)] == [Q(4, 9)]
    assert 120*(Q(9, 20)-Q(4, 9)) == Q(2, 3) < Q(4, 3)


if __name__ == "__main__":
    check_veronese()
    check_segre()
    check_grids()
    print("Symmetric examples and divisibility checks passed")
