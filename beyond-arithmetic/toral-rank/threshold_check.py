"""Exact finite inequalities for THRESHOLD.md. Uses only the standard library."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product

def check(prop):
    if not prop:
        raise ArithmeticError("inequality failed")

def log_lt(x, y):
    # A positive partial sum of the exponential series.
    check(x > 0 and y > 0)
    check(x < sum(y**i / factorial(i) for i in range(101)))

def global_bounds():
    e = F("0.000001")
    check(8 * 2100 + 12 < 17000)
    check(2 + F(2,2100) + (1+e)*(F(1,2)+F(1,90)+F(1,2100)) < F("2.52"))
    check(2 * 5000001 * F("5.04")**2 < (17000-4)**2)
    # Wallis induction C(2j,j)/4^j >= 1/(2 sqrt(j)).
    check(comb(2,1)==2)
    for j in range(1,21):
        check((2*j+1)**2 - 4*j*(j+1)==1)
        check(F(comb(2*j+1,j),2**(2*j+1)) == F(comb(2*j+2,j+1),2**(2*j+2)))
    n=1800
    check(F(1,50)*n > 31)
    check(2*(F(1,10)-F(10,n))**2 > F("0.017"))
    log_lt(30*n*n*10**4, F("0.017")*n)
    check(F("0.017") > F(2,n))
    check((n*n+24501*n)*10**6 < 2**n)
    check((1+F(1,n))**2 < 2)
    for a,b in ((F("2"),F("0.00145")),(F(17000),F("8.1"))):
        check((a-b)/(a+b)-F("0.0001") > F("0.998"))
    # Iteration of the e^2 rank bound in Section 2.
    b=1+e
    for c in range(4):
        if c:
            b=2*b+2**c*(1+e)+F(2+2*c,2**(n-c))
        check(b < F("1.001")*(c+1)*2**c)
    # Every row has constant degree 2 and degree 4 moment factors.
    for g in (2,4,7):
        for i in range(g+1):
            check(comb(2*g,2*i) <= comb(g,i)*(2*g-1)**i)

def rounding_examples():
    # Test the two endpoint conventions and threshold ties on a rational grid.
    grid=[F(i,4) for i in range(5)]
    for a,b,c in product(product(grid,repeat=2), repeat=3):
        D,q=F(2),2
        T=sum(a)/q
        if D*T + sum(b)+sum(c)>D:
            continue
        supp=[(i,j,k) for i,j,k in product(range(2),repeat=3) if a[i]+b[j]+c[k]>=1]
        drop=[i for i in range(2) if a[i]>0 and a[i]>=T]
        check(len(drop)<=q)
        if T==1:
            check(all(i in drop for i,j,k in supp))
            continue
        costs=[]
        for z in (F(2*r+1,16) for r in range(int(8*(1-T)))):
            K=[j for j in range(2) if b[j]>=z]
            J=[k for k in range(2) if c[k]>=1-T-z]
            check(all(i in drop or j in K or k in J for i,j,k in supp))
            costs.append(len(K)+len(J))
        check(min(costs)<=D)

# n0, h/n endpoint, rho, d, z, g, log bound, root bound, r, t, L_0..L_3
rows = [
    (1800, ".0011", ".001105", ".205", ".028", 2, "11.1", "16", ".409", "3.41", (740,715,660,530)),
    (150000, ".0014", ".001405", ".078", ".024", 4, "15.7", "7.1", ".488", "1.24", (748,744,735,715)),
    (1000000, ".00145", ".001455", ".055", ".024", 4, "17.6", "9", ".495", ".862", (748,746,740,735)),
    (5000000, "17000", ".000478", ".021", ".024", 7, "29.3", "8.1", ".497", "1", (2496,)*4),
]

def verify_row(row):
    n,endpoint,rho,d,z,g,u,v,r,t,bounds=row
    endpoint,rho,d,z,u,v,r,t=map(F,(endpoint,rho,d,z,u,v,r,t))
    high=endpoint>1
    e=F("0.000001")
    b=F(".998")
    if high:
        ratio=F("8.1")/endpoint
        check(ratio+e*(1+ratio)/2<rho)
        check((1-F(26,endpoint))/4>=F(2496,10000))
        N=F(24501)
    else:
        check(endpoint+e*(F("9.2")+endpoint)/2<rho)
        check((F("9.2")+endpoint)/2<=6)
        N=F("1.001")
        check(1+endpoint/2<=N)
    L=[F(m,10000 if high else 1000) for m in bounds]
    if not high:
        for c in range(4):
            mass=F("1.001")*(c+1)*2**c/2
            # Rearrange the required M/n bound, then square exactly.
            cap=(3-F(21,5*n)-3*endpoint/2-3*mass/n-4*L[c])*F(5,6)
            check(cap>0)
            # Use a smaller rational argument if cap is loose.
            log_lt(6*n/mass,min(F(20),2*n*(cap/mass)**2))
    gaps=[2*b*(L[c]-d-F(10,n))/(190*j)-rho for c,j in [(3,2),(2,4),(0,5)]]
    gaps.append(2*(b-F("22.4")*(z+e))*(L[1]-F(4,n))/464-rho)
    q=F(".38")*n
    log_lt(N*n/z,u)
    check(v**(2*g)>N*n/z)
    delta=F(1,2)-r-1/(2*q)
    check(delta>0 and delta**2>u/(2*q))
    check(t>F(1,2) and (t-F(1,2))**2>v*v*((2*g-1)**2+(2*g-1)**4)/(4*q))
    gaps.append(4*d*z*r*r/t-rho)
    check(min(gaps)>0)
    print("n >=",n,"smallest confirmed margin >",min(gaps)*10**9//1,"* 10^-9")

if __name__=="__main__":
    global_bounds()
    rounding_examples()
    for row in rows:
        verify_row(row)
