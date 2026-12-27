"""Cross-check cliques.js in this directory. Python >=3.10, Node >=18.
Supply the archived r9/beyond-arithmetic/ramsey directory as the only argument.
The two Python inputs have fixed SHA-256 digests. No network access required.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json
import subprocess
import sys

BASE = Path(__file__).resolve().parent
SOURCE = {
    "minimum.py": "0b573be3e21d1bb7d29021c335785711692b3140b5206375c4d8ca8af9994070",
    "check.py": "9455841b9f0c9ea40e8b091a22fd66086e67ce40eadf7a4cac28755477472903",
}
GRID = """
const c=require('./cliques.js');
const rows=[];
for(let d=1;d<=16;d++)for(let k=2;k<=64;k++){
  const z=c.evaluate(k,d);
  const pair=x=>[String(x.red),String(x.blue),String(x.den),c.ratio(x.prob),c.decimal(x.prob)];
  rows.push([k,d,z.rule,c.ratio(z.best),pair(z.fair),pair(z.elliptic),c.ratio(z.gap),c.decimal(z.gap)]);
}
console.log(JSON.stringify(rows));
"""


def source(root,name):
    f=root/name
    data=f.read_bytes()
    if sha256(data).hexdigest()!=SOURCE[name]:
        sys.exit("Input differs from the December archive: "+name)
    ns={"__name__":name[:-3],"__file__":str(f)}
    exec(compile(data,str(f),"exec"),ns)
    return ns


def anchored(k,d):
    """Brute force on tuples of differences. No Gram rank or Gauss sums."""
    m=1<<d
    def q(x):
        a,b=divmod(x,m)
        return ((a&b).bit_count()^a^b)&1
    def pairing(x,y):
        a,b=divmod(x,m)
        c,e=divmod(y,m)
        return ((a&e).bit_count()+(b&c).bit_count())&1
    hit=[0,0,0,0]
    for v in product(range(m*m),repeat=k-1):
        gram={pairing(x,y) for x,y in combinations(v,2)}
        quad={q(x) for x in v}
        for c in [0,1]:
            if 1-c not in gram:
                hit[c]+=1
                if 1-c not in quad:
                    hit[c+2]+=1
    return hit


def approx(q,s):
    with localcontext() as c:
        c.prec=30
        exact=Decimal(q.numerator)/Decimal(q.denominator)
        assert abs(Decimal(s)-exact)<=exact*Decimal('0.00000051')


def run(directory):
    src=source(directory,'minimum.py')
    old=source(directory,'check.py')
    js=subprocess.check_output(['node','-e',GRID],cwd=BASE)
    results=json.loads(js)
    assert len(results)==1008
    assert {(r[0],r[1]) for r in results}==set(product(range(2,65),range(1,17)))
    small=0
    for k,d,rule,best,fair,ell,gap,shown in results:
        assert (rule,F(best))==src['minimum'](k,d),(k,d)
        red,blue=src['elliptic'](k,d)
        assert (red,blue)==tuple(map(int,ell[:2]))
        n=k-1
        assert int(ell[2])==1<<(2*d*n)
        assert int(fair[2])==1<<((2*d+1)*n)
        assert tuple(F(int(t),int(ell[2])) for t in fair[:2])==old['gram_probs'](d,n)
        for r,b,den,p,dec in (fair,ell):
            assert F(int(r)+int(b),int(den))==F(p)
            approx(F(p),dec)
        assert F(gap)==abs(F(fair[3])-F(ell[3]))
        approx(F(gap),shown)
        if d<=3 and (1<<(2*d*n))<=262144:
            expect=anchored(k,d)
            assert list(map(int,fair[:2]+ell[:2]))==expect,(k,d)
            small+=1
    print('Matched 1008 parameter pairs and four color counts per pair.')
    print('Independent direct enumeration:',small,'pairs. Classification of all laws is a paper input.')


if __name__=="__main__":
    if len(sys.argv)!=2 or not __debug__:
        sys.exit("Run without -O: python3 CheckCliques.py path/to/r9/beyond-arithmetic/ramsey")
    run(Path(sys.argv[1]).resolve())
