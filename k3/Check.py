"""Check the four-prime certificate. Python 3.10+, no third-party packages.
Read the README for the mathematical inputs. This file computes with integers.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod, gcd, isqrt
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
PRIMES = (5, 7, 11, 13)
TABLE = {5: {2: -1}, 7: {2: -7, 3: -66, 4: -2},
         11: {6: -1, 7: -129, 8: -65},
         13: {3: -187, 5: -329, 8: -13, 9: -3, 10: -3, 11: -26, 12: -102}}


def strata():
    # Each entry is the mask of variables occurring in a monomial.
    active = (1, 3, 6, 12, 8)
    gamma = (27, -36, 12, -4, 1)
    assert all(108 % j == 0 for j in gamma)
    assert sum(gamma) == 0
    assert [4*gamma[0]+3*gamma[1], gamma[1]+3*gamma[2],
            gamma[2]+3*gamma[3], gamma[3]+4*gamma[4]] == [0]*4
    for q in range(2, 8):  # six evaluations determine every polynomial here
        weights = []
        for mask in range(1, 16):
            J = {j for j,v in enumerate(active) if mask & v == v}
            i = mask.bit_count()
            exponent = 1+i-len(J)
            assert 0 <= exponent <= 5
            weights.append((J, (-1)**len(J)*(q-1)**exponent, (q-1)**i))
        assert sum(b+c for _,b,c in weights) == q*((q-1)*(1+q+q*q)-q)
        # For a NONZERO index of order d, vanishing means d divides
        # gamma_j. If d does not divide 108 none vanish. Check full support
        # separately, then every divisor d>1. The zero index was handled above.
        assert sum(b for J,b,_ in weights if len(J) == 5) == -1
        for d in range(2,109):
            if 108 % d:
                continue
            need = {j for j,g in enumerate(gamma) if g % d}
            weight = sum(b for J,b,_ in weights if need <= J)
            assert weight == (-q if 12 % d == 0 or 9 % d == 0 else -1)
    print("15 coordinate strata, zero index, exceptional orders and full support OK")


def divide(poly, monic):
    """Ascending coefficients. Return exact integral quotient or None."""
    assert monic[-1] == 1
    r = list(poly)
    out = [0] * (len(r)-len(monic)+1)
    for i in reversed(range(len(out))):
        c = out[i] = r[i+len(monic)-1]
        for j,v in enumerate(monic):
            r[i+j] -= c*v
    return None if any(r) else tuple(out)


@lru_cache(None)
def phi(n):
    f = (-1,)+(0,)*(n-1)+(1,)
    for i in range(1,n):
        if not n % i:
            f = divide(f,phi(i))
            assert f is not None
    return f


def cyclotomics():
    # phi(n)^2 >= n/2, so order > 800 is impossible in degree 20.
    orders = [n for n in range(1,801) if sum(gcd(j,n)==1 for j in range(1,n+1)) <= 20]
    assert max(orders) == 66
    return [(n,phi(n)) for n in orders]


def squarefree(n):
    assert n != 0
    i = 2
    while i*i <= abs(n):
        if n % (i*i) == 0:
            n //= i*i
        else:
            i += 1
    return n


def parse(rows, limit):
    out = {}
    for line in rows.decode('ascii').splitlines():
        p,a,t,v = map(int,line.split())
        assert (p,a,t) not in out
        assert abs(v) <= 21*p**a
        out[p,a,t] = v
    assert set(out) == {(p,a,t) for p in PRIMES for a in range(1,11)
                        if p**a <= limit for t in range(2,p)}
    return out


def check(rows):
    tr = parse(rows,13**10)
    cycl = cyclotomics()
    output = ['p\tt\tepsilon\tcoefficients of pQ (0 to 10)\tcyclotomic factors (orders, with multiplicity)\t-Q(1)Q(-1) if rank 2\tsquare class']
    got = {p:{} for p in PRIMES}
    for p in PRIMES:
        for t in range(2,p):
            # Saito's determinant theorem and the chain resultant are
            # inputs. Use integral traces of the UNTWISTED 20-dimensional part.
            eps = 1 if pow(1-t,(p-1)//2,p) == 1 else -1
            a = [0]+[tr[p,r,t]-(eps*p)**r for r in range(1,11)]
            poly = [1]
            for r in range(1,11):
                num = -sum(a[j]*poly[r-j] for j in range(1,r+1))
                assert num % r == 0
                poly.append(num//r)
            lead = []
            for j,c in enumerate(poly):
                assert p*c % (p**j) == 0
                lead.append(p*c//(p**j))
            # Reciprocity is an input from the pairing.
            Qp = tuple(lead+lead[-2::-1])
            factors,rest = [],Qp
            for order,f in cycl:
                while (quot := divide(rest,f)) is not None:
                    rest=quot
                    factors.append(order)
            disc = sq = ''
            if not factors:
                num = -sum(Qp)*sum((-1)**j*c for j,c in enumerate(Qp))
                assert num < 0
                disc = str(Fraction(num,p*p))
                sq = squarefree(num)
                assert isqrt(num//sq)**2*sq == num
                got[p][t]=sq
            output.append('\t'.join([str(p),str(t),str(eps),','.join(map(str,lead)),
                                     ','.join(map(str,factors)) or '-',disc or '-',str(sq or '-')]))
    assert got == TABLE
    return '\n'.join(output)+'\n'


def hits(local):
    return [TABLE[p][t] for p,t in zip(PRIMES,local) if t in TABLE[p]]


def classify(local):
    seen = hits(local)
    return min(2,len(seen)), len(set(seen))>=2


def census():
    integer = sum(classify([n%p for p in PRIMES])[1] for n in range(5005))
    assert integer == 2261
    for mode,offset,passed in [('integer',0,2261),('projective',1,3094),('all smooth',-2,973)]:
        spaces = [range(2,p) if offset == -2 else range(p+offset) for p in PRIMES]
        by_type = Counter(classify(x) for x in product(*spaces))
        total = prod(map(len,spaces))
        missed = [len(s)-len(TABLE[p]) for s,p in zip(spaces,PRIMES)]
        zero = prod(missed)
        one = sum(zero//m*len(TABLE[p]) for p,m in zip(PRIMES,missed))
        repeated = missed[1]*missed[3]
        assert by_type == {(0,False):zero,(1,False):one,(2,False):repeated,(2,True):passed}
        assert total-zero-one-repeated == passed
        print(mode, 'no hits, one, repeated, pass:',zero,one,repeated,passed,'of',total)


def evaluate(t):
    if t in (0,1):
        return 'excluded singular parameter'
    a,b=t.numerator,t.denominator
    local = [a*pow(b,-1,p)%p if b%p else None for p in PRIMES]
    values = hits(local)
    comment = 'geometric Picard number one' if len(set(values))>=2 else 'inconclusive'
    return f'{comment}. Residues {local}, counted classes {values}'


def run_source(name, args, cxx):
    with tempfile.TemporaryDirectory() as work:
        out = str(Path(work)/'count')
        subprocess.run([cxx,'-std=c++17','-O3',str(HERE/name),'-o',out],check=True)
        return subprocess.check_output([out]+args)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--direct',action='store_true',help='compare 154 direct counts')
    ap.add_argument('--recount',action='store_true',help='regenerate all 280 rows with the p-adic counter')
    ap.add_argument('--cxx',default='c++',help='C++17 compiler supporting unsigned __int128')
    ap.add_argument('parameters',nargs='*',help='rational parameters, e.g. 3 182 4/7')
    args=ap.parse_args()
    if not __debug__:
        raise SystemExit('Use Python without -O')
    strata()
    rows=(HERE/'zheng_traces.txt').read_bytes()
    data=check(rows)
    assert (HERE/'reductions.tsv').read_text(encoding='utf-8') == data
    print("280 traces, 28 rows, all cyclotomic factors and 14 square classes OK")
    census()
    for t in args.parameters:
        print(t,evaluate(Fraction(t)))
    if args.recount:
        rerun=run_source('zheng_count.cpp',[],args.cxx)
        assert rerun.replace(b'\r\n',b'\n') == rows.replace(b'\r\n',b'\n')
        print("All 280 traces regenerated")
    if args.direct:
        direct=parse(run_source('Direct.cpp',[],args.cxx),400000)
        full=parse(rows,13**10)
        assert len(direct)==154 and all(full[k]==val for k,val in direct.items())
        print("All 154 direct finite-field enumerations agree")


if __name__=='__main__':
    main()
