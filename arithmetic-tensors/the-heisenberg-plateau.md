# The last plateau of the Heisenberg tensor

**中文导读。** 在两个非交换的 $p^3$ 阶群中，指数为 $p$ 的那一群还有一个悬念：把两个生成元赋权一、中心交换子赋权二，得到的试算价格究竟是不是最优？本文给出一个没有未知换基的充分判据，并逐个证明对 $3\le p\le23$ 的所有奇素数，价格与进入末平台的参数恰为试算值。关键是让分次代数上的唯一最优旗服从整个 $\mathrm{GL}_2$ 对称性。这样不必逐个控制三变量的坐标，只需在一张二维点阵上分配概率。没有把有限检验外推到所有素数。

*Internal research note. Equilateral fixed-star prices only. No priority claim.*

## 1. An exact answer for eight primes

Let $p$ be an odd prime, $P=p-1$, and
$$
 H=\langle x,y,z\mid x^p=y^p=z^p=1,\quad z\text{ central},\quad yx=xyz\rangle .
$$
For the tensor $T_H=\sum_{abc=1}e_a\otimes e_b\otimes e_c$ put
$$
 \Phi_p(H;\lambda)=\inf_{g_1,g_2,g_3}
 \left(\lambda\log\|(\otimes_i g_i)T_H\|_{\max}
   +\frac12\sum_{i=1}^3\log\sum_j s_j(g_i^{-1})^{2\lambda}\right).
$$
The changes are invertible over $\overline{\mathbb Q}_p$, the $s_j$ are the absolute values of Smith factors, $|p|_p=1/p$, the logarithms are natural, and $\lambda>0$.

Write
$$
 Z_p(w)=\sum_{i=0}^P e^{-iw},\qquad
 \mu_p(w)=\frac{\sum_{i=0}^P i e^{-iw}}{Z_p(w)},\qquad
 F_p(w)=\frac{Pw+3\log Z_p(w)}2.
$$
Let $t>0$ be determined by $\mu_p(t)+\mu_p(2t)=2P/3$. The left side decreases strictly from $P$ to zero, by the variance formula. Equivalently $t$ minimizes $2F_p(w)+F_p(2w)$.

**Theorem.** For every odd prime $p\le23$, and more generally whenever the test in §2 succeeds, put $B=2F_p(t)+F_p(2t)$. Then
$$
 \boxed{\displaystyle
 \Phi_p(H;\lambda)\ge B,\qquad
 \Phi_p(H;\lambda)=B\ \Longleftrightarrow\
             \lambda\ge\frac{Pt}{\log p}.}                    \tag{1}
$$

The reverse inequality on the indicated ray is [Two groups of order $p^3$, Lemma 2](two-groups-of-order-p-cubed.md). Here is the calculation. Use the group algebra inputs
$$
                 X=x-1,\quad Y=y-1,\quad Z=z-1,
 \qquad W(X^iY^jZ^k)=i+j+2k .
$$
The ordered monomials for $0\le i,j,k\le P$ form an integral basis. The tensor on rows is the trilinear form $\tau(ABC)$ for identity coefficient $\tau$. Commuting $YX$ by
$$
            YX=XY+(1+X)(1+Y)Z                                 \tag{2}
$$
terminates by the inversion count and never lowers $W$. Reducing a $p$-th power of $X,Y,Z$ loses at most $2P$ in weight and gains a factor $p$. Thus a triple of weight sum $D$ has trace valuation at least $\max(0,(D-4P)/(2P))$. Expand each row by absolute value $\exp(tW/(2\lambda))$, or use limits of such changes. The first term in the price is at most $2Pt$, and each inverse Smith sum is $Z_p(t)^2 Z_p(2t)$, as required.

## 2. The test

Index points by
$$
 \mathcal I=\{(s,k):0\le s\le 2P,\ 0\le k\le P\},
 \qquad l_s=1+\min(s,2P-s),\qquad W(s,k)=s+2k .
$$
Let
$$
                  \pi_{s,k}=\frac{l_s e^{-tW(s,k)}}{Z_p(t)^2 Z_p(2t)}.
$$
An edge is a multiset of three points $(a,k),(b,l),(c,m)$ in lexicographically nondecreasing order, subject to
$$
 \begin{aligned}
    r&=P-k-l-m\ge0,\qquad a+b+c=2P+2r,\\
    r&\le a,\qquad b\le P,\qquad
           c\le P\ \text{ or }\ c>P+r .
 \end{aligned}                                                   \tag{3}
$$
Write $A_e$ for its incidence column, counting multiplicity.

**Test.** Is $3\pi$ a nonnegative linear combination of the $A_e$?

All columns have total $3$ and $W$-moment $4P$, as does $3\pi$. The exceptional band $P<c\le P+r$ is deliberately left unused. We prove only sufficiency; a failed search on this edge list would not disprove (1). The proof has two ingredients: a flag argument to handle all changes of basis at once and a second lattice to detect the exact scale.

## 3. The residual extremal flag

Use [Commutation and the last plateau, §§2–3](commutation-and-the-plateau.md), abbreviated [C]. We recall the inputs from that argument. One can attain the minimum in a larger algebraically closed valued field, with the same infimum as before. Since the tensor is concise and cyclic, the minimizing norms on the three legs agree up to rescaling: this is the uniqueness argument of [Plancherel, Lemma 4](plancherel-and-sylow.md) with the attainment convention of [Fixed star, §4](fixed-star.md). Thus the same change may be used on the three legs.

After an output isometry take its rows to be $d_i U_i$ with $U_i$ an integral basis, ordered by decreasing $u_i=\lambda\log|d_i|$. Work on the reduction of this basis. Clear earlier pivot columns successively and take the first remaining nonzero column, using increasing $W$ with any fixed order for ties. These operations lift to integral operations that are isometries after expansion, since only earlier rows are added to later rows. The leading homogeneous parts $V_i$ are a basis of the graded algebra
$$
  A=\Bbbk\langle X,Y,Z\rangle/
    (X^p,Y^p,Z^p,\ [Y,X]-Z,\ [X,Z],\ [Y,Z])
$$
over the algebraically closed residue field $\Bbbk$. Indeed (2) gives the relations at the leading weight and the ordered monomials give the basis. Write $\tau_*$ for the top coefficient in this algebra. Since $\tau(X^P Y^P Z^P)=1$, whenever $\tau_*(V_i V_j V_k)\ne0$ the original unexpanded triple has unit trace: its weight sum is $4P$ and every higher term vanishes on reduction. Hence the price is at least the minimum, over **all** bases and weights in $A$, of
$$
 \mathcal L(V,u)=
 \max_{\tau_*(V_i V_j V_k)\ne0}(u_i+u_j+u_k)
                 +\frac32\log\sum_i e^{-2u_i}.                 \tag{4}
$$

Here and below a weighted flag means the family of subspaces spanned by vectors of weights $\ge b$, for every real $b$. The expression (4) depends only on this flag: the maximum is the largest sum of three levels on whose three subspaces the form does not vanish. The form is concise by the perfect pairing proved below. A minimum therefore exists. Normalize the least weight to zero; then the logarithmic term is nonnegative, so an objective bound bounds every weight by concision, and only finitely many supports occur. The normalized minimizing flag is unique. Indeed any two flags split in a common basis, by successively taking complements in the intersections of their steps. In this basis the maximum in (4) is convex and the log-sum-exp term is strictly convex modulo constant shifts. Two different normalized minima are impossible.

Consequently the minimizing flag is invariant under every linear symmetry preserving the form up to a nonzero scalar. To exploit this we give a symmetric model for $A$.

## 4. The symmetric model and the surviving edges

Use commuting variables on the vector space
$$
                     \Bbbk[X,Y,Z]/(X^p,Y^p,Z^p)
$$
and multiplication
$$
 f\star g=\sum_{r=0}^{p-1}\frac{Z^r}{2^r r!}\,
    m\left((\partial_Y\otimes\partial_X-\partial_X\otimes\partial_Y)^r
                      (f\otimes g)\right),                       \tag{5}
$$
where $m$ denotes ordinary multiplication. The derivatives descend in characteristic $p$. Associativity follows by expanding either bracketing on three inputs: modulo $Z^p$ one gets the exponential of $Z/2$ times the sum of the three commuting pairwise contractions, by Leibniz. Only total contraction counts $<p$ are used. The generators satisfy the stated relations and their ordered products are triangular with leading term the ordinary monomial and corrections of higher $Z$-degree. This identifies (5) with $A$, preserving $W$ and the top coefficient (there is only one monomial of top weight).

The top coefficient of any $X$- or $Y$-derivative is zero. Moving the derivatives on the first input to the second by integration by parts gives
$$
                  \tau_*(f\star g)=\tau_*(fg)
$$
since the alternating contraction then vanishes in each positive order. This pairing is perfect by complementary monomials, and the triple trace is cyclic. The group $\mathrm{GL}_2(\Bbbk)$ acts linearly on $X,Y$ and by the determinant on $Z$: the contraction gives exactly the determinant factor under substitution, so the product is equivariant. The top line is stable and the triple form is preserved up to scalar.

The scalar torus splits the unique minimizing flag by $W$. At each weight consider the blocks
$$
 A_{s,k}=\operatorname{span}\{X^iY^jZ^k:i+j=s,\ 0\le i,j\le P\}
$$
in the commuting model. Each is simple: the diagonal torus separates the individual monomials within it and the two shears connect consecutive allowed exponents with nonzero coefficients, since the exponents are $<p$. Order the blocks of fixed $W$ by increasing $k$. Intersect any flag step with the sum of blocks starting at $k$, then project to $A_{s,k}$. The image is invariant, hence zero or the whole block. Its unique jump assigns a weight $u_{s,k}$ to the block, repeated $l_s$ times.

There is a useful precaution about lifts. At the jump take a simple lift isomorphic to $A_{s,k}$ inside that intersection. It exists because a submodule of a direct sum of simple modules is semisimple; no general complete reducibility in characteristic $p$ is needed. Any later block receiving a nonzero projection must have the same dimension. The only possibility is
$$
              s=P+d>P,\qquad (s',k')=(P-d,k+d).
$$
In particular all low blocks $s\le P$ are pure. Lifting monomials this way gives an adapted basis: it is block triangular, and the dimension of each flag step is the sum of the dimensions of its successive projections.

Take an edge (3). In the two low blocks choose $X^aZ^k$ and $Y^bZ^l$, in the third block the lift of
$$
                        X^{P-a+r}Y^{P-b+r}Z^m .
$$
The exponents lie in the required ranges and their first two sum to $c$. For the triple trace use the ordinary product of the third input with the star product of the first two. Any correction to the third input has extra $Z$-degree $d=c-P>r$ and vanishes. The order-$r$ term contributes
$$
               (-1)^r 2^{-r}r!\binom ar\binom br\ne0
                  \quad\text{in }\Bbbk,
$$
and is the only order reaching the top. Thus (4) sees every listed edge.

When the test succeeds, averaging these edges bounds the maximum below by $3\sum\pi_{s,k}u_{s,k}$. The entropy inequality for the Gibbs probabilities $\pi_{s,k}/l_s$ on the individual monomials now gives
$$
 \mathcal L\ \ge\ \frac32
 \left(\log (Z_p(t)^2Z_p(2t))+\frac{4Pt}3\right)= B,              \tag{6}
$$
since the expected $W$ is $4P/3$. The graded weights $u=tW/2$ realize equality, since every homogeneous nonzero triple has total weight $4P$. By uniqueness this is the normalized minimizing flag. In particular, equality in the original price forces the expansions of the rows of §3, normalized by their smallest absolute value, to satisfy
$$
                         |d_i|=\exp(tW(V_i)/(2\lambda)).           \tag{7}
$$
Indeed the $V_i$ there form a homogeneous basis, and the prescribed flag has exactly one jump on each homogeneous piece.

## 5. Necessity of the scale

Suppose there is equality. Let $\mathscr R$ be the valuation-ring span of the expanded rows (7). It contains the original lattice, in particular $1$. The triple trace on $\mathscr R$ has absolute value at most $C=\exp(2Pt/\lambda)$ by equality in the price and the inverse Smith sums. The same bound holds for the pairing $\tau(AB)$, and its determinant in the expanded basis has absolute value
$$
                      \prod_i |d_i|^2=C^{p^3}
$$
by complementary weights and the permutation pairing in the group basis. After division by a scalar of absolute value $C$ this pairing is perfect. The triple bound therefore implies $\mathscr R\mathscr R\subseteq\mathscr R$, as in [C, §4]. In particular every element of $\mathscr R$ has bounded powers.

Take $\rho$ of valuation $1/(2P)$, with $v(p)=1$. The test lattice spanned by
$$
                        X^iY^jZ^k/\rho^{i+j+2k}
$$
is a unital algebra, by the same weight bookkeeping as in §1. Modulo its maximal-ideal multiple, the class of $Z'=Z/\rho^2$ satisfies
$$
                       (Z')^p=-\overline{p/\rho^{2P}}\, Z'
$$
by the binomial theorem, and is nonzero, hence not nilpotent.

There are two weight-one pivots $U_1,U_2$. Their linear parts in $X,Y$ have determinant a unit. In the test lattice $[U_2,U_1]/\rho^2$ reduces to a nonzero multiple of $Z'$ by (2): constants commute exactly and any word of weight at least three contributes an extra factor of $\rho$. Every positive power of this quotient therefore has test-lattice norm one. But $d_1d_2[U_2,U_1]$ lies in $\mathscr R$, so its powers are bounded also in this second norm. This forces
$$
                  1\ge |d_1d_2\rho^2|=\exp(t/\lambda)\,p^{-1/P},
$$
giving (1).

## 6. An integer certificate

Here is an exact rounding lemma to certify the test without treating any real optimizer as input. Let $D>0$ and suppose candidate edge masses $z_e$ sum to $D$. Put
$$
       b=3D\pi-\sum_e z_e A_e,\qquad
       \|b\|_1\le E,\qquad \min_e z_e>6P(1+3P)E .                \tag{8}
$$
Then the test succeeds.

Indeed $b$ has zero sum and zero $W$-moment. Put $\alpha=\sum k b_{s,k}$, of absolute value at most $PE/2$. Transfer $\alpha$ from any edge with $r=1$ to one with $r=0$, with the opposite transfer for negative sign. Such an $r=1$ edge is $(1,0),(1,0),(2P,P-1)$; here $P\ge2$. The updated residual has zero $k$-moment and hence zero $s$-moment, and norm at most $(1+3P)E$.

All triples summing componentwise to $(2P,P)$ are $r=0$ edges. For a unit step $v\to v+e_i$ inside the rectangle, the signed vector
$$
           \delta_{v+e_i}-\delta_v-\delta_{e_i}+\delta_0
$$
is the difference of two such incidence columns, by using the common third point $(2P,P)-v-e_i$. Telescope from $(P,P/2)$ to each point by a shortest path, reversing signs for backward steps. Weight the telescopes by the updated residual at their endpoints. The start and the two baseline differences cancel by the three zero moments, leaving exactly the residual. Each path has length at most $2P$, so the extra changes of masses have total absolute size at most $4P(1+3P)E$. Including the first transfer, (8) keeps all masses positive. Divide by $D$.

The following Python 3 code checks (8). It brackets $q=e^{-t}$ by consecutive multiples of $1/D$ using the sign of $\sum_W(3W-4P)H_W q^W$, where $H_W$ counts monomials. The mean increases strictly in $q$. Outward rounding gives the arrays $a,b$ bracketing the coordinates of $3D\pi$. Each candidate mass is $D$ times a product of three integer weights divided by the sum of all products. Rounding these masses down changes the incidence vector by at most three per edge in total variation norm $\|\cdot\|_1$. The update of the weights is only a search heuristic. The final strict integer comparison is the proof; no convergence assumption is used.

```python
def check(p):
    P=p-1
    pts=[(s,k) for s in range(2*P+1) for k in range(p)]
    N=len(pts)
    w=[s+2*k for s,k in pts]
    F=[1+min(s,2*P-s) for s,k in pts]
    W=4*P
    D=1<<130
    H=[0]*(W+1)
    for t,f in zip(w,F): H[t]+=f
    def sign(x):
        A=0
        for j in range(W,-1,-1):
            A=A*x + ((3*j-W)*H[j] << (130*(W-j)))
        return A
    lo,hi=D//2,D
    assert sign(lo)<0<sign(hi)
    for _ in range(129):
        u=(lo+hi)//2
        if sign(u)>0: hi=u
        else: lo=u
    assert hi==lo+1
    L=[D]
    U=[D]
    for _ in range(W):
        L.append(L[-1]*lo//D)
        U.append((U[-1]*hi+D-1)//D)
    low=sum(f*L[t] for f,t in zip(F,w))
    top=sum(f*U[t] for f,t in zip(F,w))
    a=[3*D*f*L[t]//top for f,t in zip(F,w)]
    b=[(3*D*f*U[t]+low-1)//low for f,t in zip(F,w)]
    E=[]
    for i,(s,h) in enumerate(pts[:p*p]):
        for j in range(i,p*p):
            x,l=pts[j]
            for d in range(min(P-h-l,s)+1):
                z=2*P+2*d-s-x
                k=p*z+P-h-l-d
                if k>=j and z<=2*P and (z<=P or z>P+d):
                    E.append((i,j,k))
    x=[D]*N
    for step in range(501):
        mrg=[0]*N
        val=[x[i]*x[j]*x[k] for i,j,k in E]
        tot=sum(val)
        floor=D*min(val)//tot
        for z,(i,j,k) in zip(val,E):
            y=z*D//tot
            mrg[i]+=y
            mrg[j]+=y
            mrg[k]+=y
        err=sum(max(abs(t-l),abs(t-h)) for t,l,h in zip(mrg,a,b))+3*len(E)
        if 6*P*(1+3*P)*err<floor: break
        x=[u*(v+2*t)//(3*v) for u,v,t in zip(x,mrg,a)]
    print(p,step,len(E),floor//err,flush=True)
    assert 6*P*(1+3*P)*err<floor

for p in [3,5,7,11,13,17,19,23]: check(p)
```

The output columns are prime, iteration, number of edges, and the floor of the certified ratio of the lower mass bound to the error bound.

```text
3 156 21 87
5 195 178 333
7 238 801 724
11 297 6518 1964
13 319 14383 2768
17 358 51958 4729
19 375 88863 6184
23 404 224421 9011
```
