"""Rational checks for RATIO18.md. No external dependencies."""
from fractions import Fraction as F
from math import comb, factorial
from ratio17_check import (A,U,E2,F2,ETA,exp_lower,paired_moment,costs,
                            labels,saturated)

C,B=F('400.5'),F('306.2')
X,Y=A*F(3,4),E2*F(3,4)
KNOTS=(F(1,2),F(3,5),F(54,89),F(15,23),F(5,7),F(1))


def check(ok,msg=None):
    if not ok:
        raise ArithmeticError(msg)


def first(j,r):
    if j==2:
        return (1-r)/2,F(1,2)
    if j==3:
        return min((1-r)/2,(3-r)/16), min((5+r)/16,(5-r)/12)
    return min((1-r)/3,(9-r)/72), min((9+r)/36,(29-5*r)/96)


def second(j,d):
    return (1-d)/2, (F(1,2)-d/6 if j==3 else F(7,16)-3*d/16)


def budget(j,h,s,a,x):
    # Generic t-dimensional bounds in the full d-plane.
    check(0<=s<a)
    for t in range(1,j+1):
        cap=1-F(1,2**t) if t<j else 1-(1-x)/2**(j-h)
        check(t*a+(j-h-t)*s<=cap,(j,h,s,a,x,t))
        # Slack from L-Z=40 absorbs rounding and dimension of Gr(t,j).
        slack=40*(1-F(1,2**(t if t<j else j-h)))
        check(slack>t+abs(j-h-t)+t*(j-t))


def ratios(r):
    a,b=first(3,r)[1],first(4,r)[1]
    return (r,F(1,2),max(a,F(1,2)-r/4),max(b,F(7,16)-9*r/32))


def anchors():
    for r in KNOTS:
        for j in (2,3,4):
            s,a=first(j,r)
            check((j-1)*s<=1-r and a>=F(1,j))
            budget(j,1,s,a,r)
    for d in (F(3,4),F(1)):
        for j in (3,4):
            s,a=second(j,d)
            check(2*s==1-d)
            budget(j,2,s,a,d)
    for r,t in zip(KNOTS,KNOTS[1:]):
        check(ratios((r+t)/2)==tuple((a+b)/2 for a,b in zip(ratios(r),ratios(t))))
    c=(36,F(417,10),F(743,20),F(3239,80))
    e=(18,6,2,F(1013,80))
    for r in KNOTS:
        a=ratios(r)
        total=sum(v/y for v,y in zip(c,a))
        reduction=sum(v/y for v,y in zip(e,a))
        no_outer=sum(v/y for v,y in zip(c[:3],a))
        check(total<C and max(total-reduction,no_outer)<B)
    # Recheck the two auxiliary choices for d=2.
    for p,a,b,c,f in [(6,20,2,X,U),(4,9,1,Y,F2)]:
        m,n=2*a+p,2*b+p-1
        def v(i,j):
            return F(comb(m,a+i)*comb(n,b+j),comb(m,a)*comb(n,b))
        check(c==2*(2*(a+p)+(b+p-1)*(2+2*v(2,0)+2*v(3,0)+v(4,0))))
        check(f==2*sum(v(i,j) for i,j in ((0,0),(2,0),(1,1),(0,2),(3,1),(2,2))))
    print('Projection dimensions and substitution constants verified.')


def continuous():
    gamma=F('.004888')
    lo,hi=F('.012'),F('.117')
    check(2*(1-U*lo)/X>gamma)
    for z in (lo,hi):
        check(2/(1/z+B/(1-2*z))>gamma)
    check(2/(1/hi+C)>gamma and 1/(1-2*gamma)<F('1.01'))
    x=F('.003651')
    p=F('.75')-3*x/8
    check(gamma/(2-gamma)>2*(gamma*p-x)/(4+2*x-2*gamma*p)>ETA)
    x=6570
    check(2*(gamma*(x-2)/4-8)/(x+8-gamma*(x-2)/2)>ETA)


ROWS=(
    (100000,'.00314',7437,6649,4,'16','7.34',4860,955),
    (10**6,'.00345',7469,7192,4,'18.3','9.78',4952,695),
    (10**7,'.00356',7480,7384,5,'20.6','7.81',4983,585),
    (800000,'6800',2498,2498,7,'27','6.83',4935,983),
)


def finite():
    eps,base=F('.000001'),F('.996')
    for a,b in [(2,F('.0038')),(6800,F('8.02'))]:
        check((a-b)/(a+b)-eps>base)
    n=800000
    check(8*800+12<6800)
    check(2+F(2,800)+(1+ETA)*(F(1,2)+F(1,56)+F(1,800))<F('2.53'))
    check(2*(n+1)*F('5.06')**2<(6800-4)**2)
    check(15*n*n<exp_lower(F(34)) and F(34,2*n)<F('.0047')**2)
    check(8+F(6,n)+F('.0188')+(1+ETA)/n<F('8.02'))
    check(F(4,3)*(1+F('40.04')*F('.0047')*n)+81<n)
    check(5*16*(1+ETA)+F(28,2**100)<F('80.08'))
    low,mid,high=F('.012'),F('.022'),F('.117')
    for n,x,a,b,g,u,v,r,t in ROWS:
        x,u,v,r,t=F(x),F(u),F(v),F(r,10000),F(t,1000)
        L1,L4=F(a,10000),F(b,10000)
        if x>1:
            N=7126
            ratio=F('8.02')/x
            check(a==b and 4*L4<1-3/x)
            upper=ratio+ETA*(1+ratio)/2
        else:
            N=F('1.002')
            check(1+x/2<=N and (F('9.2')+x)/2<6)
            upper=x+ETA*(F('9.2')+x)/2
            for c,l in ((1,L1),(4,L4)):
                mass=F('1.001')*(c+1)*2**c/2
                room=(3-F(21,5*n)-3*x/2-3*mass/n-4*l)*F(5,6)
                check(room>0 and 6*n/mass<exp_lower(min(F(20),2*n*(room/mass)**2)))
        q=F('.42')*n
        check(N*n/low<min(exp_lower(u),v**(2*g)))
        delta=F(1,2)-r-1/(2*q)
        check(delta>0 and delta**2>u/(2*q))
        room=t-F(1,2)-delta
        check(room>0 and (room**2*4*q/v**2)**g>paired_moment(g),('moment',n))
        w=t/(4*r*r)
        vals=[2*(base-U*(low+eps))*(L1-F(40,n))/X]
        for z in (low,mid):
            weight=base-F2*(z+eps)
            check(weight>0)
            vals.append((L1-F(40,n))/(Y/(2*weight)+w/z))
        for z,cost,weight in ((mid,B,base-2*(mid+eps)),(high,B,base-2*(high+eps)),(high,C,base)):
            check(weight>0)
            vals.append((L4-F(40,n))/(cost/(2*weight)+w/z))
        gap=min(vals)-upper
        print(n,'margin in billionths',gap*10**9//1)
        check(gap>0,vals)


def large():
    n,q=10**10,F('.38')*10**10
    gamma,eps=F('.00488'),F(1,10**8)
    low,high=F('.012'),F('.117')
    for a,b in [(2,F('.00364')),(6600,F('8.0003'))]:
        check((a-b)/(a+b)>F('.996'))
    check(F('.996')*low>F('.0099'))
    check(F(30*n*n*factorial(6)*60**6,n**6)<F('.996')*eps)
    for a,g,u,v in [(2*n,7,29,F('7.6')),(15*n*n,13,54,F('7.8'))]:
        check(a/F('.0099')<min(exp_lower(F(u)),v**(2*g)))
        j=2*g-1
        delta=F('.0001')-1/(2*q)
        check(delta>0 and delta**2>F(u)/(2*q))
        check(F('.04')**2>v*v*(j*j+j**4)/(4*q))
    w=F('.54')/(4*F('.4999')**2)
    check(2*(1-eps-U*(low+eps))*(1-F(40,n))/X>gamma)
    for z in (low,high):
        f=1-eps-2*(z+eps)
        check(f>0 and (1-F(40,n))/(B/(2*f)+w/z)>gamma)
    check((1-F(40,n))/(C/(2*(1-eps))+w/high)>gamma)
    check(15*n*n<exp_lower(F(50)))
    a=F('40.04')
    check(a*a*F(50,2*n)<F('.0021')**2)
    check((3+3*a+F('1.2')*(1+F('.0021')*n))/(4*n)<F('.00065'))
    check(F(4,3)*(1+F('.0021')*n)+81<F('.003')*n)
    x=F('.00364')
    cap=F('.75')-3*x/8-F('.00065')
    check(gamma/2>ETA and 1+x/2<2 and 2*cap>=1)
    check(gamma*cap>x+ETA/2*(4+2*x+F(10,10**9)+F(2,n)))
    x,e=6600,F('8.0003')
    check(gamma/4>ETA/2 and gamma*(x-2-F('.003'))/4>e+ETA/2*(x+e))


if __name__=='__main__':
    costs()
    anchors()
    continuous()
    finite()
    large()
    print('RATIO18 exact checks passed.')
