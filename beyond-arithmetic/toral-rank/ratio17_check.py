"""Exact arithmetic and triangular Laurent counts for RATIO17.md."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, factorial

from cascade_check import labels, outer_products, saturated
from sharp_check import ETA, check, paired_moment, exp_lower

TAU = tuple(F(i*2**i, 2**i-1) for i in range(1, 5))
J = (((0, 2),), ((1, 2), (0, TAU[1])),
     ((2, 2), (2, TAU[1]), (0, TAU[2])),
     ((3, 2), (2, TAU[1]), (1, 4), (0, TAU[3])))
C, B = F(253742,525), F(64826,175)
E2, F2 = F(26288,165), F(274,11)
A, U = F(78328,253), F(49688,1449)
A0, U0 = F(195744,575), F(16431,575)


def prefix():
    for d in range(1,5):
        for t in range(1,d+1):
            cap = t*(d-t)
            for u in combinations_with_replacement(range(cap+1), t):
                if sum(u)>cap:
                    continue
                good = False
                for i in range(1,t+1):
                    slope = F(t*2**i, 2**i-1)
                    value = F((t*d-sum(u)-1)*2**i,2**i-1)
                    good |= any(c>=u[i-1] and b>=slope and value<=b*(t-1)+10
                                for c,b in J[d-1])
                check(good)


def flows(theta, i=3, added=(0,0,0,0), degree=()):
    # At i distribute theta_i plus all incoming units to smaller indices
    # or put them into beta_i. Each edge points to a smaller index.
    if i<0:
        yield degree, ()
        return
    n = theta[i]+added[i]
    for a in combinations_with_replacement(range(i+1),n):
        nxt = tuple(x+(a.count(j) if j<i else 0) for j,x in enumerate(added))
        for v, tail in flows(theta,i-1,nxt,(n+1,)+degree):
            yield v,tail+(a.count(i),)


def costs():
    covered, seen = set(labels()), set()
    count = 0
    for outer in outer_products():
        j = outer.index(())+1
        b = sum(map(len,outer))
        done = sum(map(len,outer[:j-1]))==3
        k = 4 if done else j
        profiles = set()
        for e in range(4-b):
            for middle in combinations_with_replacement(range(1,5), e):
                theta = tuple((sum(outer,())+middle).count(i) for i in range(1,5))
                for degree, beta in flows(theta):
                    check(sum(beta)==sum(theta))
                    check(all(degree[i]<=1+sum(theta[i:]) for i in range(4)))
                    if done:
                        check(not any(beta[j-1:]) and all(x==1 for x in degree[j-1:]))
                    profiles.add(degree)
                    count += 1
        for sides in product((0,1),repeat=4):
            S = tuple(i for i in range(1,k) if outer[i-1] and sides[i-1]==sides[k-1])
            alpha = tuple(sorted(sum((outer[i-1] for i in S),())))
            l = 4+len(S)-len(alpha) if done else k
            key = l,S,alpha
            check(key in covered and saturated(*key)==done)
            seen.add(key)
            if done and (not S or len(alpha)==3):
                check(len(set(sides[:j-1]))==1)
            for i in range(1,k+1):
                h = sum(x<i for x in alpha)-sum(x<i for x in S) if i<l else 0
                check(h>=0 and max(v[i-1] for v in profiles)+h<=5-i)
    check(seen==covered)
    print('Triangular transfers',count)
    charges, rebate = [0]*4, [0]*4
    a = (14,3,0,0)
    for l,S,alpha in covered:
        done = saturated(l,S,alpha)
        k = 4 if done else l
        cost = F(a[k-1]+5-k)
        for i in range(1,l):
            h = sum(x<i for x in alpha)-sum(x<i for x in S)
            d = (S+alpha).count(i)
            r = a[i-1]
            m = 2*r+5-i
            cost *= F(min(comb(m,r+d+e) for e in (0,h)),comb(m,r))
        charges[k-1] += cost*(1 if done else 2)
        if (not S) or (done and len(alpha)==3):
            rebate[k-1] += cost
    check(charges==[36,F(417,10),F(743,20),F(3239,80)])
    check(rebate==[18,6,2,F(1013,80)])
    check(sum(x*y for x,y in zip(charges,TAU))==C)
    check(sum(x*y for x,y in zip(rebate,TAU))==C-B<charges[-1]*TAU[-1])
    for p,a,b,c,f in [(6,20,2,A,U),(6,22,3,A0,U0),(4,9,1,E2,F2)]:
        m,n = 2*a+p, 2*b+p-1
        def weight(i,j):
            return F(comb(m,a+i)*comb(n,b+j),comb(m,a)*comb(n,b))
        check(c==F(8,3)*(2*(a+p)+(b+p-1)*(2+2*weight(2,0)+2*weight(3,0)+weight(4,0))))
        check(f==2*sum(weight(i,j) for i,j in [(0,0),(2,0),(1,1),(0,2),(3,1),(2,2)]))


def asymptotic():
    g = F('.004065')
    check(2*(1-U/100)/A > g)
    for z in map(F,('.01','.116')):
        check(2/(1/z+B/(1-2*z))>g)
    check(2/(F(1)/F('.116')+C)>g and 1/(1-2*g)<F('1.01'))
    x = F('.003036')
    p = F('.75')-3*x/8
    check(g/(2-g)>2*(g*p-x)/(4+2*x-2*g*p)>ETA)
    x = 7900
    check(2*(g*(x-2)/4-8)/(x+8-g*(x-2)/2)>ETA)


# n0, x, 10^4 lambda0 and lambda1, g, log, root, 10^4 r, 10^3 t
ROWS = (
 (5000,'.00247',7435,7297,3,'12.9','8.54',4443,1752),
 (10000,'.00267',7450,7349,3,'13.6','9.58',4596,1489),
 (100000,'.00295',7475,7440,4,'16.2','7.51',4860,960),
 (10**6,'.00298',7484,7471,4,'18.5','10.01',4952,695),
 (10**7,'.00300',7486,7482,5,'20.8','7.95',4983,580),
 (1200000,'8100',2491,2491,7,'27.5','7.12',4947,907),
)


def finite():
    eps, base = F('.000001'), F('.9965')
    for a,b in [(2,F('.0031')),(8100,F('8.02'))]:
        check((a-b)/(a+b)-eps>base)
    n=1200000
    check(8*1000+12<8100)
    check(2+F(2,1000)+(1+ETA)*(F(1,2)+F(1,62)+F(1,1000))<F('2.52'))
    check(2*(n+1)*F('5.04')**2<(8100-4)**2)
    check(15*n*n<exp_lower(F(34)) and F(34,2*n)<F('.004')**2)
    check(8+F(6,n)+F('.016')+(1+ETA)/n<F('8.02'))
    for n,x,a,b,g,u,v,r,t in ROWS:
        x,u,v,r,t = F(x),F(u),F(v),F(r,10000),F(t,1000)
        if x>1:
            L = [F(a,10000)]*4
            N = 7126
            ratio = F('8.02')/x
            check(a==b and 4*L[0]<1-26/x)
            upper = ratio+ETA*(1+ratio)/2
        else:
            L = [F(a,10000),F(b,10000),F('.69'),F('.60')]
            N = F('1.002')
            check(1+x/2<=N and (F('9.2')+x)/2<6)
            upper = x+ETA*(F('9.2')+x)/2
            for c in range(4):
                mass = F('1.001')*(c+1)*2**c/2
                room = (3-F(21,5*n)-3*x/2-3*mass/n-4*L[c])*F(5,6)
                check(room>0 and 6*n/mass<exp_lower(min(F(20),2*n*(room/mass)**2)))
        low,co,pen = (F('.013'),A0,U0) if n<=10000 else (F('.01'),A,U)
        mid,high = F('.022'),F('.116')
        q = F('.42')*n
        check(N*n/low<min(exp_lower(u),v**(2*g)))
        delta = F(1,2)-r-1/(2*q)
        check(delta>0 and delta**2>u/(2*q))
        room = t-F(1,2)-delta
        check(room>0 and (room**2*4*q/v**2)**g>paired_moment(g),('moment',n))
        w = t/(4*r*r)
        # For z >= mid, choose cost D/N0 = (upper+1e-6)*w/z.
        limit = (upper+F(1,10**6))*w/mid+F(10,n)
        check(limit<L[0])
        for factors,k in zip(J,TAU):
            for c,j in factors:
                check((L[c]-limit)/j >= (L[0]-limit)/k)
        values = [2*(base-pen*(low+eps))*(L[1]-F(2,n))/co]
        for z in (low,mid):
            weight = base-F2*(z+eps)
            check(weight>0)
            values.append((L[1]-F(2,n))/(E2/(2*weight)+w/z))
        for z,cost,weight in ((mid,B,base-2*(mid+eps)),(high,B,base-2*(high+eps)),(high,C,base)):
            check(weight>0)
            values.append((L[0]-F(10,n))/(cost/(2*weight)+w/z))
        gap = min(values)-upper
        print(n,'margin in billionths',gap*10**9//1)
        check(gap>F(1,10**6), values)


def large():
    n,q = 10**10,F('.38')*10**10
    gamma,eps = F('.004059'),F(1,10**8)
    low,high = F('.01'),F('.116')
    for a,b in [(2,F('.00303')),(7910,F('8.0003'))]:
        check((a-b)/(a+b)>F('.996'))
    check(F('.996')*low>F('.0099'))
    check(F(30*n**2*factorial(6)*60**6,n**6)<F('.996')*eps)
    for a,g,u,v in [(2*n,7,29,F('7.6')),(15*n*n,13,54,F('7.8'))]:
        check(a/F('.0099')<min(exp_lower(F(u)),v**(2*g)))
        j=2*g-1
        delta=F('.0001')-1/(2*q)
        check(delta>0 and delta**2>F(u)/(2*q))
        check(F('.04')**2>v*v*(j*j+j**4)/(4*q))
    w = F('.54')/(4*F('.4999')**2)
    check(2*(1-eps-U*(low+eps))*(1-F(2,n))/A > gamma)
    for z in (low,high):
        f=1-eps-2*(z+eps)
        check(f>0 and (1-F(10,n))/(B/(2*f)+w/z)>gamma)
    check((1-F(10,n))/(C/(2*(1-eps))+w/high)>gamma)
    x=F('.00303')
    cap=F('.75')-3*x/8-F('.00026')
    check(gamma/2>ETA and 1+x/2<2 and 2*cap>=1)
    check(gamma*cap>x+ETA/2*(4+2*x+F(4,10**9)+F(2,n)))
    x,e=7910,F('8.0003')
    check(gamma/4>ETA/2 and gamma*(x-2-F('.002'))/4>e+ETA/2*(x+e))


if __name__ == '__main__':
    prefix()
    costs()
    asymptotic()
    finite()
    large()
    print('RATIO17 checks passed.')
