"""Exact finite checks for BRIDGE.md. Run with python3 -S."""
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb
from four_check import require, count, log_less, tuples


def laurent(cap):
    n = 0
    for length in range(1, 4):
        for S in combinations(range(3), length):
            residual = Counter()
            for pos, i in enumerate(S):
                R = S[:pos] + S[pos+1:]
                for powers in tuples(length, cap):
                    n += 1
                    beta = [0]*3
                    den = [0]*3
                    for j, b in zip(S, powers):
                        beta[j], den[j] = b, b+1
                    e = 3+cap-sum(den)
                    require(e >= 0)
                    sign = (-1)**(length+pos)
                    if sum(beta) < cap:
                        beta[i] += 1
                        residual[R, tuple(beta), tuple(den), e] += sign
                        beta[i] -= 1
                    den[i] -= 1
                    residual[R, tuple(beta), tuple(den), e+1] -= sign
                for powers in tuples(length-1, cap):
                    beta = [0]*3
                    den = [0]*3
                    for j, b in zip(R, powers):
                        beta[j], den[j] = b, b+1
                    residual[R, tuple(beta), tuple(den), 3+cap-sum(den)] += sign
            require(not any(residual.values()))
    return n


def filtration():
    n = 0
    for beta in (3, 4, 5):
        for b in range(3, beta+1):
            for right in range(beta-b+1):
                left = beta-b-right
                for p in (2, 3, 4, 5, 6, 7, 8, 9, 10):
                    # Before the multiplication. With one correction g
                    # preserves lower filtration 2 on inputs >= 3.
                    low = p if not right else (2 if right == 1 and p >= 3 else 0)
                    middle = low+2*beta
                    if middle > 10 or (middle >= 9 and left == 0):
                        continue
                    require(b == 3 and p == 2)
                    require((left == 0 and middle >= 8)
                            or (left == 1 and middle == 10))
                    n += 1
    return n


def charging():
    # For b<=2 all marked triples must be in the left count.
    # For b=3 the additional charges are just two empty sides
    # and six single-variable positions per side.
    triples, pairs, extra = set(), set(), set()
    n = 0
    for side in product([0, 1], repeat=3):
        halves = [tuple(i for i in range(3) if side[i] == s) for s in range(2)]
        for deg in tuples(3, 3):
            b = sum(deg)
            options = [list(combinations_with_replacement(range(i+1), deg[i]))
                       for i in range(3)]
            for labels in product(*options):
                n += 1
                if b < 3:
                    j = deg.index(0)
                    same = side[j]
                else:
                    if deg[0] > 0:
                        require(0 in labels[0])
                    outer = [s for s, half in enumerate(halves)
                             if half and deg[half[0]] == 0]
                    if outer:
                        same = outer[0]
                        j = halves[same][0]
                    elif not all(halves):
                        extra.add((halves.index(()), ()))
                        continue
                    else:
                        s = next(i for i, half in enumerate(halves) if len(half) == 1)
                        i = halves[s][0]
                        if deg[i] == 1:
                            extra.add((s, (i, labels[i][0])))
                            continue
                        same = 1-s
                        h, j = halves[same]
                        require(deg[h] == 1 and deg[j] == 0)
                S = tuple(i for i in halves[same] if i < j)
                alpha = tuple(sorted(a for i in S for a in labels[i]))
                require(len(S) <= len(alpha) <= len(S)+2-j)
                require(all(a <= i for a, i in zip(alpha, S)))
                require(not alpha or max(alpha) <= max(S))
                if same == 0:
                    triples.add((j, S, alpha))
                else:
                    pairs.add((S, alpha))
    L, R = count(3)
    require(len(extra) == 14)
    require(Counter(len(S)+len(a) for _, S, a in triples)
            == Counter(dict(enumerate(L))))
    require(Counter(len(S)+len(a) for S, a in pairs)
            == Counter(dict(enumerate(R))))
    require(L == [3, 0, 4, 1, 2] and R == [1, 0, 3, 1, 2])
    for p, m, c, C in [(7, 21, Q(2282, 5), 1826),
                       (8, 26, Q(6460, 11), 2350),
                       (8, 34, Q(1213, 2), 2426)]:
        j = (m-p)//2
        require(j+p == m-j)
        for d in range(5):
            require(comb(m-1, j+d) == comb(m-1, j+p-d-1))
        require(Q(m*sum((a+b)*comb(m-1, j+d)
                        for d, (a, b) in enumerate(zip(L, R))), comb(m, j)) == c)
        require(C-1 < 4*c <= C)
        if m == 34:
            require(2+Q(12*comb(m, j+2), comb(m, j)) == 26)
        for i in range(j+1):
            for u in range(j-i+1, j+p-i+1):
                require(u*(m-2*i-u+1) > 0)
    for t in range(1, 4):
        require(t*(3-t) <= 2 and t+1 <= 4)
        require(Q(t+1, t)*(t*t+t*(3-t)-1) <= 4*(t-1)+6)
    return n


def bounds():
    n, eta = 2942, Q(2, 10**6)
    require(68*(n-1) < 2*100000 and 8*n+4 < 31000)
    require(16*(1+eta)+Q(6, 2**(n-2)) < Q('16.2'))
    require(Q(10**8-1, 10**8) - Q(68, 10**5) > Q('.999'))
    require(1-Q('16.6')/31000-Q(1, 10**8) > Q('.999'))
    log_less(30*n*n, Q('19.5'))
    require(Q('19.5')/(2*n) < Q('.058')**2)
    require(8+Q(6, 2**n*n)+4*Q('.058')+(1+eta)/n < Q('8.3'))
    require(2*n+Q(4, 3)+(Q(n, 3)+1)*Q('16.2') < 10*n)
    require(10+Q(24, n) < Q('10.01'))
    log_less(6*n/Q('8.1'), Q('7.7'))
    require(Q('8.1')**2*Q('7.7')/(2*n) < Q('.30')**2)
    require(3*n-3-Q('1.5')*Q('.00068')*n-3*Q('8.1')
            -Q('1.2')*(1+Q('.30')*n) > 4*Q('.65')*n)
    for C, loss, h0, H0 in [(1826, 0, 68, 31000),
                             (2350, 0, 53, 41000),
                             (2426, 26, 37, 56000)]:
        h0 = Q(h0, 10**5)
        g = Q('.999') - loss*Q('.01')
        require(g*(1-Q('10.01')/H0)/C >
                Q('16.6')/H0+eta*(1+Q('8.3')/H0))
        require(4*g*(Q('.65')-Q(6, n))/C >
                2*h0+eta*(Q('8.3')+h0))
    h0, H0, f, g = Q('.0005'), 45000, Q('.00611'), Q('.003')
    require(12*(h0+eta*(Q('8.3')+h0)/2) < f)
    require(4*(Q('.75')-3*h0/8)*(Q('.999')-26*f)/2426 >
            Q('.00103') > Q('.00102') > 2*h0+eta*(Q('8.3')+h0))
    require(16*(Q('8.3')/H0+eta*(1+Q('8.3')/H0)/2) < g)
    require((1-Q('10.01')/H0)*(Q('.999')-26*g)/2426 >
            Q('.000378') > Q('.000371') >
            Q('16.6')/H0+eta*(1+Q('8.3')/H0))


if __name__ == '__main__':
    print('Laurent terms', laurent(4), laurent(5))
    print('Possible leading filtration cases', filtration())
    print('Commutator placements with monomial labels', charging())
    bounds()
    print('Three matrix constants and all numerical margins passed.')
