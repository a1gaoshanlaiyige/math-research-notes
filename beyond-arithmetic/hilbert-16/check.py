"""Exact rational certificates for a parameter family of quadratic fields."""
from fractions import Fraction as F
from collections import defaultdict

def add(p,q):
    return p[0]+q[0],p[1]+q[1]

def mul(p,q):
    a,b=p; c,d=q
    return a*c-b*d,a*d+b*c

def scale(k,p):
    return k*p[0],k*p[1]

def norm(p):
    return abs(p[0])+abs(p[1])

def acc(poly,key,val):
    v=add(poly.get(key,(0,0)),val)
    if v==(0,0):
        poly.pop(key,None)
    else:
        poly[key]=v

def field():
    # Coordinates z,w, parameters d,e,l. Store the two components separately.
    terms=[]
    div=defaultdict(dict)
    def emit(j,d,e,l,poly):
        for (a,b),v in poly.items():
            for k in range(2):
                u=(v[0],-v[1]) if k else v
                h,i=(b,a) if k else (a,b)
                terms.append((j,k,h,i,d,e,l,u))
                if (h,i)[k]:
                    acc(div[j],(h-1+k,i-k,d,e,l),scale((h,i)[k],u))
    # For A X^2 + B XY + C Y^2 the three coefficients are
    # (A-iB-C)/4, (A+C)/2, (A+iB-C)/4.
    def quadratic(A,B,C):
        m=mul((0,-1),B); n=add(A,scale(-1,C))
        return {(2,0):scale(F(1,4),add(n,m)),(1,1):scale(F(1,2),add(A,C)),
                (0,2):scale(F(1,4),add(n,scale(-1,m)))}
    zero=(0,0)
    emit(1,0,0,0,quadratic((-10,1),(5,-25),(1,0)))
    emit(3,1,0,0,quadratic(zero,(1,-9),zero))
    emit(5,0,1,0,quadratic(zero,(0,8),zero))
    emit(6,0,0,1,{(1,0):(F(1,2),0),(0,1):(F(1,2),0)})
    return terms,div

def derive(seq,j,terms,div):
    out=div.get(j,{}).copy()
    for m,k,h,i,d,e,l,v in terms:
        if m>j or j-m>=len(seq):
            continue
        for (a,b,r,s,u),w in seq[j-m].items():
            fact=(a,b)[k]
            if fact:
                acc(out,(a+h-1+k,b+i-k,r+d,s+e,u+l),scale(fact,mul(v,w)))
    return out

def normal(n,energy):
    terms,div=field()
    if energy:
        div={}
    seq=[{(1,1,0,0,0):(1,0)} if energy else {}]
    res=[{}]
    for j in range(1,n+7):
        p=derive(seq,j,terms,div)
        sol={}
        if j<=n:
            for key in list(p):
                a,b,r,s,u=key
                if a!=b:
                    sol[key]=mul((0,F(1,a-b)),p.pop(key))
            seq.append(sol)
        res.append(p)
    # Rebuild every coefficient of the complete Lie derivative from scratch.
    for j in range(1,n+7):
        full=derive(seq,j,terms,div)
        if j<=n:
            for key,v in seq[j].items():
                acc(full,key,mul((0,key[0]-key[1]),v))
        require(full==res[j],('Lie derivative',j))
    return seq,res

def require(test,where):
    if not test:
        raise ArithmeticError(where)

# Generate rational edges by numerical prediction only. All decisions used in
# the proof are rechecked on integer coordinates using Bernstein coefficients.
GRID=10**13

def polygon():
    G=GRID
    def slope(x,y):
        p,q=-y*G-10*x*x+5*x*y+y*y,x*(G+x-25*y)
        return 3*(100*p-q),3*(100*q+p)
    x,y=0,41*(G//1000)
    vertices=[(x,y)]
    for _ in range(100000):
        h=10**6*(G+abs(x)+abs(y))
        u,v=slope(x,y)
        a,b=slope(x+u//(2*h),y+v//(2*h))
        X,Y=x+a//h,y+b//h
        if x>0 and X<=0:
            vertices.append((0,y+(Y-y)*x//(x-X)))
            break
        x,y=X,Y
        vertices.append((x,y))
    return vertices

def check_far():
    pts=polygon()
    G=GRID
    require(0<pts[0][1]<pts[-1][1]<G and pts[0][0]==pts[-1][0]==0,'endpoints')
    require(all(100*y>G for x,y in pts),'upper half-plane')
    require(pts[1][0]<0<pts[-2][0] and all(x!=0 for x,y in pts[1:-1]),'axis')
    changes=0
    for j,((x,y),(X,Y)) in enumerate(zip(pts,pts[1:]+pts[:1])):
        dx,dy=X-x,Y-y
        if j+1<len(pts):
            require(x*(Y-G)-(y-G)*X<0,('clockwise',j))
        if x*X<0:
            changes+=1
            require(x<0<X and y>G and Y>G,'top crossing')
        # p,q at a point represented by (a/g,b/g), multiplied by g^2.
        def flux(a,b,g):
            p=-b*g-10*a*a+5*a*b+b*b
            q=a*(g+a-25*b)
            return dx*q-dy*p, abs(dx*a*b)+abs(dy*a*b)+abs(dy*a*g)
        u,e=flux(x,y,G)
        v,f=flux(X,Y,G)
        w,k=flux(x+X,y+Y,2*G)
        # w-u-v is twice the middle Bernstein coefficient times G^2.
        for c,r in ((u,e),(v,f),(w-u-v,k+e+f)):
            require(10**4*c+r<0,('flux',j,c,r))
    require(changes==1,'winding number')
    print('PASS far polygon, edges =',len(pts))


K=F(35625,4)
D,E,L=316,219000,321000
T=F(1,10000)
U=F(1,1000)
DELTA=F(1,1000)
BANDS=[(F(88,100),F(112,100)),(F(37,10),F(43,10)),(F(855,100),F(945,100))]

def check_parameters():
    require((1+DELTA)*315<D and (1+DELTA)*49*K/2<E and (1+DELTA)*36*K<L,'box')
    require(max(L*T**6,D*T**2,8*E*T**4+9*D*T**2)<T,'far perturbation')
    # Other equilibria would solve A x^2 + B x + C = 0, with 24 < m < 26.
    # y=(1+x)/m, A=-10m^2+(5+delta)m+1, B=lambda*m^2-m+(5+delta)*m+2.
    require(-10*24**2+(5+T)*26+1<-5000 and T*26**2+26+(5+T)*26+2<200 and
            200**2 < 4*5000*23,'no further equilibria')

def check_local():
    for energy in (True,False):
        seq,res=normal(16,energy)
        loss=2 if energy else 0
        base=[(0,0,0,1,1),(1,0,1,0,-2),(2,1,0,0,F(2375,6)),(3,0,0,0,K)]
        target={(i+loss//2,i+loss//2,d,e,l):(v if energy else (i+1)*v,0)
                for i,d,e,l,v in base}
        require(not any(res[:6]) and res[6]==target,'normal form')
        for rows in (seq,res):
            for j,p in enumerate(rows):
                for (a,b,d,e,l),v in p.items():
                    require(a>=0 and b>=0 and a+b>=loss and
                            a+b+2*d+4*e+6*l==j+loss,'homogeneity')
                    require(p[b,a,d,e,l]==(v[0],-v[1]),'real structure')
        def bound(rows,offset,r,t,radial=False):
            return sum(norm(v)*r**(a+b-loss)*D**d*E**e*L**l*t**(j-offset)*
                       ((a+b) if radial else 1)
                       for j,p in enumerate(rows) if j>offset
                       for (a,b,d,e,l),v in p.items())
        if energy:
            require(bound(seq,0,4,T)<F(14,1000),'V near')
            require(bound(seq,0,4,U)<F(15,100),'V extended')
            require(bound(seq,0,4,U,True)<F(1,2),'V radial')
            require(bound(res,6,2,T)/K<F(1,20),'energy inner error')
            require(bound(res,6,3,T)/K<1,'energy middle error')
            require(bound(res,6,4,T)/K<4,'energy error')
            require(bound(res,6,4,U)/K<522,'energy extended error')
        else:
            require(bound(res,6,4,T)/K<6,'divergence error')
    print('PASS degree-16 expansion in t, real structure, scaling and remainder bounds')

def check_signs():
    # Bound a cubic over rational intervals by its four Bernstein coefficients.
    def lower(a,b,coeff,margin,sign,pieces=12):
        c=[v*sign-abs(v)*DELTA if j<3 else v*sign for j,v in enumerate(coeff)]
        def val(x):
            return c[0]+x*(c[1]+x*(c[2]+x*c[3]))-margin
        def der(x):
            return c[1]+x*(2*c[2]+3*x*c[3])
        h=F(b-a,pieces)
        for j in range(pieces):
            u=a+j*h
            v=u+h
            require(min(val(u),val(u)+h*der(u)/3,val(v)-h*der(v)/3,val(v))>0,
                    ('cubic',u,v,sign))
    p=[-36,49,-14,1]
    q=[-36,98,-42,4]
    lo=F(986,1000)
    hi=F(1014,1000)
    a,b,c=BANDS
    for x,y,sign,err in [(0,a[0]/lo,-1,F(1,20)),(a[1]/hi,b[0]/lo,1,F(1,20)),
                         (b[1]/hi,c[0]/lo,-1,1),(c[1]/hi,16,1,4)]:
        if err==1:
            require(y<=9,"middle region")
        if err<1:
            require(y<=4,'inner region')
        lower(x,y,p,err,sign)
    for (x,y),sign in zip(BANDS,(1,-1,1)):
        lower(x/hi,y/lo,q,6,sign)
    # At radius 4 after rescaling, 0 < h <= 1 multiplies the parameters.
    # Lower bound for 16^3-14*16^2*h+49*16*h^2-36*h^3, with errors.
    # The lower envelope is decreasing on [0,1].
    require(2*49*16<14*16**2,'outer monotonicity')
    require(16**3-(1+DELTA)*14*16**2+(1-DELTA)*49*16-(1+DELTA)*36>522,'outer sign')
    print('PASS 4 energy gaps and 3 divergence bands, extended disk')

def check_contact_example():
    # R = product(X-j) for j=1,...,8, ascending powers.
    r=[1]
    for j in range(1,9):
        r=[u-j*v for u,v in zip([0]+r,r+[0])]
    c=[F(-v,2*r[4]) for v in r]
    # P = x^2*y/2 - x + g'(y), Q = -f'(x).
    # The dictionaries encode nonzero (i,j) coefficients of x^i*y^j.
    P={(2,1):F(1,2),(1,0):-1}
    Q={}
    for k in range(1,5):
        P[0,k-1]=c[4-k]
        Q[k-1,0]=c[4+k]
    div=defaultdict(int)
    contact=defaultdict(int)
    for (i,j),v in P.items():
        if i:
            div[i-1,j]+=i*v
        contact[i-j-1]+=v
    for (i,j),v in Q.items():
        if j:
            div[i,j-1]+=j*v
        contact[i-j+1]+=v
    require(div=={(1,1):1,(0,0):-1} and P[0,3] and Q[3,0],'divergence and gcd')
    require(contact=={k-4:v for k,v in enumerate(c)},'contact identity')
    require(all(sum(v*j**i for (i,_),v in Q.items())!=0 for j in range(1,9)),
            'regular contact points')
    print('PASS cubic divergence xy-1, two branches and 8 simple real contacts')


if __name__=='__main__':
    check_parameters()
    check_local()
    check_signs()
    check_far()
    check_contact_example()
