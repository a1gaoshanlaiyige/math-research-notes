"""Exact interpolation demo on P^3 -> P^2. Python 3.10+; no packages.

A test symbol is the line of the numerator F(v,c) as a polynomial in x,y
(in the affine chart of P^3). This is equivalent to its complete principal
divisor. The hidden coordinates in the test generator are affine forms.
The decoder does not know the degree n <= N, the coordinates or the errors.
"""
from fractions import Fraction as Rat
from math import prod

N = 3
# The rational vector space spanned by x^i y^j, i+j <= N.
BASIS = [(i,t-i) for t in range(N+1) for i in range(t+1)]
W = len(BASIS)
OUT = (N+1)*W


def require(ok):
    if not ok:
        raise ArithmeticError("failed verification")


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def mul(p,q):
    a = [0]*(len(p)+len(q)-1)
    for i,r in enumerate(p):
        for j,s in enumerate(q):
            a[i+j] += r*s
    return trim(a)


def divmod_poly(p,q):
    p = trim(p[:])
    quot = [0]*max(0,len(p)-len(q)+1)
    while len(p)>=len(q):
        i = len(p)-len(q)
        quot[i] = Rat(p[-1],q[-1])
        for j,r in enumerate(q):
            p[i+j] -= quot[i]*r
        trim(p)
    return quot,p


def divide(p,q):
    r,rem = divmod_poly(p,q)
    require(not rem)
    return r


def common_factor(rows):
    a = []
    for b in rows:
        while b:
            a,b = b,divmod_poly(a,b)[1]
    return [Rat(x,a[-1]) for x in a] if a else []


def line(row):
    t = next((x for x in row if x),0)
    return tuple(Rat(x,t) for x in row) if t else None


def nullvector(rows,n,needed=None):
    # Row reduction stops as soon as full column rank is certified.
    pivots = {}
    for row in rows:
        r = list(map(Rat,row))
        for i in range(n):
            if not r[i]:
                continue
            if i not in pivots:
                pivots[i] = [a/r[i] for a in r]
                if len(pivots)==n:
                    return None
                break
            r = [a-r[i]*b for a,b in zip(r,pivots[i])]
    for free in range(n):
        if free in pivots:
            continue
        x = [Rat(i==free) for i in range(n)]
        for i in sorted(pivots,reverse=True):
            x[i] = -sum(a*b for a,b in zip(pivots[i][i+1:],x[i+1:]))
        if any(x[:needed]):
            return x
    return None


def lagrange(nodes):
    f = [1]
    for t in nodes:
        f = mul(f,[-t,1])
    return [divide(f,[-t,1]) for t in nodes]


def interpolate(polys,weights,vals):
    return [trim([sum(a*b*c for a,b,c in zip(r,weights,col) if a and c)
                  for r in zip(*polys)]) for col in zip(*vals)]


def ev(rows,t):
    return tuple(sum(a*t**j for j,a in enumerate(poly)) for poly in rows)


def as_vector(a):
    return tuple(p[j] if j<len(p) else 0 for j in range(N+1) for p in a)


def as_polys(vec):
    return [trim(list(vec[i::W])) for i in range(W)]


def inner(row,L,i,head):
    nodes = sorted(row)
    m = len(nodes)
    d = L-2*N+i
    if m<2*N-i+1:
        return None,Rat(0)
    q = (m-2*N+i-1)//2
    h = N+q
    vals = [row[t] for t in nodes]
    polys = lagrange(nodes)
    # Q(T) = sum_i b_i F_i prod_{j != i}(T-c_j).
    # Above degree h the coefficients vanish. In stage 1 the coefficient at
    # h is constant. Later, the top i coefficients must agree with B(T)*head.
    aux = 0 if i==1 else q+1
    def equations():
        for j in range(m-1,h-i,-1):
            for idx in range(int(j==h and i==1),W):
                row1 = [p[j]*val[idx] for p,val in zip(polys,vals)]
                row2 = [-head[(j-l)*W+idx] if 0<=j-l<=N else 0 for l in range(aux)]
                yield row1+row2
    b = nullvector(equations(),m+aux,m)
    if b is None:
        return None,Rat(0)
    a = interpolate(polys,b[:m],vals)
    g = common_factor(a)
    if not g:
        return None,Rat(0)
    a = [divide(p,g) for p in a]
    deg = max(map(len,a))-1
    if deg>N or len(a[0])!=deg+1 or any(len(p)>deg for p in a[1:]):
        return None,Rat(0)
    a = [[x/a[0][-1] for x in p] for p in a]
    cost = L-m+2*sum(line(ev(a,t))!=row[t] for t in nodes)
    vec = as_vector(a)
    if i>1 and vec[(N-i+1)*W:]!=head[(N-i+1)*W:]:
        return None,Rat(0)
    return (vec,1-Rat(cost,d)) if cost<d else (None,Rat(0))


def outer(samples,degree):
    # Berlekamp-Welch over Q, using one common locator for all coordinates.
    nodes = sorted(samples)
    m = len(nodes)
    if m<=degree:
        return None
    p = (m-degree-1)//2
    vals = [samples[t] for t in nodes]
    basis = lagrange(nodes)
    weights = [Rat(1,prod(t-s for s in nodes if t!=s)) for t in nodes]
    def equations():
        for i in range(len(vals[0])):
            for j in range(m-1,degree+p,-1):
                yield [sum(w*t**a*r[j]*b[i] for w,t,r,b in zip(weights,nodes,basis,vals))
                       for a in range(p+1)]
    loc = nullvector(equations(),p+1)
    if loc is None:
        return None
    trim(loc)
    b = [w*ev([loc],t)[0] for w,t in zip(weights,nodes)]
    result = []
    for num in interpolate(basis,b,vals):
        q,rem = divmod_poly(num,loc)
        if rem or len(q)>degree+1:
            return None
        result.append(q)
    return result


def symbol(F,v,c):
    return line(ev(as_polys(ev(F,v)),c))


def recover(received,labels):
    L,J = len(labels),len(received)
    d = min((L-2*N+1)*(J-1),(L-N)*(J-N))
    s = L*J-sum(map(len,received.values()))
    F = [[] for _ in range(OUT)]
    steps = []
    for i in range(1,N+1):
        block = slice((N-i)*W,OUT if i==1 else (N-i+1)*W)
        rows = {}
        for v,row in received.items():
            f,r = inner(row,L,i,ev(F,v))
            rows[v] = (f[block] if f else (),r)
        for step,tau in enumerate(sorted({0}|{r for _,r in rows.values()})):
            guess = outer({v:f for v,(f,r) in rows.items() if r>tau},i)
            if guess is None:
                continue
            cost = sum(1-r if ev(guess,v)==f else 1+r for v,(f,r) in rows.items())
            if cost<J-i:
                F[block] = guess
                steps.append(step+1)
                break
        else:
            raise ValueError("no candidate at stage %d" % i)
    # This test recovers the polynomial. Its geometric validity is independently
    # checked against the generating data by trial(), using new evaluations.
    wrong = {(v,c) for v,row in received.items() for c,y in row.items()
             if symbol(F,v,c)!=y}
    if 2*len(wrong)+s>=d:
        raise ValueError("outside guaranteed radius")
    return F,wrong,steps


def oracle(points,v,c):
    # Coordinates are represented by (coefficient of x, coefficient of y, constant).
    f = {(0,0):1}
    for (a,b,d),(r,s,t) in points:
        g = {}
        for (i,j),z in f.items():
            for key,coeff in [((i+1,j),-a-v*r),((i,j+1),-b-v*s),((i,j),c-d-v*t)]:
                g[key] = g.get(key,0)+z*coeff
        f = g
    return line([f.get(key,0) for key in BASIS])


def trial(points,J,L,edits,drops,forced=False):
    labels = range(3,L+3)
    vs = range(J)
    alternate = [((1,0,11),(0,1,7)),((0,1,17),(1,0,1))]
    y = {v:{c:oracle(points,v,c) for c in labels} for v in vs}
    errors = set()
    for v,count in enumerate(edits):
        for c in list(labels)[:count]:
            z = oracle(alternate,v,c)
            require(z!=y[v][c])
            y[v][c] = z
            errors.add((v,c))
    for v,count in enumerate(drops):
        for c in list(labels)[L-count:]:
            require((v,c) not in errors)
            del y[v][c]
    F,found,steps = recover(y,labels)
    require(found==errors and (not forced or max(steps)>1))
    # Compare at a Cartesian set determining the polynomial, including fresh labels.
    require(all(symbol(F,v,c)==oracle(points,v,c)
                for v in range(-N,1) for c in range(-2*N,0)))
    require(len(as_polys(ev(F,0))[0])==len(points)+1)
    print("OK",J*L,"tests,",len(points),"points,",len(errors),"errors,",
          sum(drops),"erasures,",steps,"threshold trial counts")


if __name__=="__main__":
    x,y = (1,0,0),(0,1,0)
    z = [(x,y),(y,x),((1,0,1),(0,1,-1))]  # all projections coalesce for v=1
    trial(z,4,6,[],[])
    trial(z,9,27,[17,20,27,1],[])
    trial(z,9,27,[17,17,17,20],[],True)
    trial(z[:2],9,27,[16,16,20],[5,4,4,7,7])
    trial([z[0],z[0],z[1]],9,27,[10,10,10,10,10,10,5],[])
    trial([],4,6,[],[])
