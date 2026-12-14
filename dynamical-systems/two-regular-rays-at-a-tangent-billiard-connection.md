# Two regular rays at a tangent billiard connection
## A Legendre covering, an axisymmetric wave equation, and the central normal forms

*Research draft. Not externally reviewed or formally verified.*

> **导读**　只看每个标号下周长最大的多边形。原周期轨附近的正规形如果碰巧完全线性，靠停留时间的变化把一个参数延拓为两个参数的办法就失效了。本篇把观测点再放大一次，读出附近周期轨自己的全套正规形。在任意有限奇阶相切时，微小远行的首个变化由一个多项式的圆平均给出。两次远行起初只能看见两笔平均的和。
>
> 分账用到一个特殊的有理函数。它的零点和极点在实直线上交错，我们证明它没有非平凡分解。两笔平均对应同一张覆盖的不同伸缩，能互相抵消的只剩多项式。最后用一条轴对称波动方程排除多余的项。结论允许线性鞍，但要求两种比值都没压在接轨的奇异方向上。这是接轨附近的动力学结论，不是桌面形状的全局刚性。

### 1. The data and the two rays

Let the boundary of a bounded strictly convex planar billiard be regular and real analytic. In a positive boundary parameter of period one, let $`L_{P,Q}`$ be the **maximum** perimeter over Q-step inscribed polygons of winding P, with increments in $`[0,1]`$. Use the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$ on $`0<P/Q<1`$.

Fix a reduced $`v=p/q`$, take $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$ and the two families

```math
 \begin{array}{c|c|c}
  d&A&(P,Q)\\\hline
  1&n&(pn+h,qn+b)\\
  2&2n+1&(p(2n+1)+2h,q(2n+1)+2b).
 \end{array}                                                        \tag{1}
```

For each center $`(P,Q)`$, set $`0<B<Q,\ PB\equiv-1\bmod Q,\ H'=(1+PB)/Q`$. The data are only

```math
                         L_{mP+H',mQ+B}                             \tag{2}
```

for any unbounded set of positive n in each family, and at each such n for any unbounded set of positive m. The sets may all differ.

Assume at v a unique maximizing orbit up to cyclic shift, hyperbolic, with q-return contraction $`\mu\in(0,1)`$, and a unique increasing minimizing connection modulo time and lift. These are the connection and uniqueness conventions of [T, §2] recalled below. If the connection is tangent we associate to it a positive number M in (4), specified up to inversion under reversal; take $`M\le1`$. Our regular-ray condition is

```math
                            M\ne1,\qquad M\ne\mu .                  \tag{3}
```

Neither rescaling the hyperbolic coordinates nor extending the two tails by whole local returns changes M.

**Theorem 1.** With these uniqueness and hyperbolicity hypotheses, assume either transversality or (3) in the tangent case. Within this class the data (2) determine the analytic symplectic dynamics as a germ along the union of the periodic orbit and the entire connection, up to overall reversal. In comparing data we allow error $`O_{d,n,C}(e^{-Cm})`$ for every $`C>0`$, with no uniformity in n. There is no hypothesis on nonlinear coefficients of the saddle normal form.

Here the conclusion means a symplectic conjugacy of the collision maps between neighborhoods of the compact marked sets, or an anti-symplectic conjugacy to the inverse dynamics, carrying these sets to one another. In particular the conclusion is not identification of the global boundary. There is no assertion that an exactly linearizable saddle occurs.

We use three companion arguments:

* [F, *A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1;
* [D, *A double Farey test for analytic billiards, even at a linear saddle*](a-double-farey-test-for-analytic-billiards-even-at-a-linear-saddle.md), especially §§3–5 and Theorem 1 for transversality;
* [T, *An inverse test at a tangent billiard connection*](an-inverse-test-at-a-tangent-billiard-connection.md), §§2–4 and the final transport of the charts in §6.

With nonconstant exponent function, [T] allows **both** exceptional ratios using just the second family. Thus, under hyperbolicity and the two uniqueness hypotheses, only an exactly linear local normal form **together with** one of the two exceptional equalities in (3) remains outside the combined results. We do not use the nonlinear recovery argument of [T]. For context, see the comparisons in [D, §1] and [T, §1], in particular the work on convex billiards announced in [Zhang's workshop abstract](https://jingzhou2333.github.io/WorkshopDSMP2025/talk/). We have not compared with a full original manuscript of that work and do not make a priority claim.

The algebraic part of the proof, §§4–7, does not require any billiard results. In particular the indecomposability in §5 uses real fibers, not a Galois-group hypothesis on Legendre polynomials.

### 2. The local scales

List the lifted maximizing sites in increasing order as $`a_j`$, with $`a_{j+q}=a_j+1`$; one step advances p indices. A connection in one gap minimizes excess negative length among paths with

```math
    z_{iq+j}-ip\longrightarrow
       \begin{cases}a_{jp}&(i\to-\infty),\\a_{1+jp}&(i\to+\infty)\end{cases}
                   \qquad(0\le j<q),
```

using the q-edge normalization of [T, §2]. Uniqueness is for these minima modulo whole q-step shifts with corresponding lifts. The other gaps are equivalent by time and spatial translation.

Use the saddle chart with area $`dX\wedge dY`$ and q-return

```math
 (X,Y)\longmapsto (Xe^{-\Phi(I)},Ye^{\Phi(I)}),\qquad
      I=XY,\quad \ell=\Phi(0)=-\log\mu,\quad
      H_0(I)=\int_0^I\Phi(u)\,du .
```

Fix the same sufficiently large integer R on the two tables in a comparison. The connection gives the excursion of length $`2Rq+b`$ from the cut at time $`-Rq`$ to that at $`Rq+b`$, with lift offset $`2Rp+h`$. Write its graph as

```math
 (I/w,w)\longmapsto(u,J/u),\qquad r=\log w,\quad s=\log(-u).
```

Here $`w>0,\ u<0`$; at the connection $`I=J=0,\ r=r_*,\ s=s_*`$. Its graph satisfies $`dI\wedge dr=-dJ\wedge ds`$ and has an analytic potential $`dS=r\,dI+s\,dJ`$, normalized to zero there. The graph is always regular in $`I,r`$. At transversality it is regular also in $`I,J`$.

At tangency [T, §2] gives regular coordinates $`I,s`$ and $`K=S-Js`$, with

```math
 \begin{aligned}
  r&=K_I=r_*-M(s-s_*)+O(|I|+|s-s_*|^2),\\
  J&=-K_s=MI+D(s-s_*)^\nu+
               O(I^2+|I(s-s_*)|+|s-s_*|^{\nu+1}),
 \end{aligned}                                                      \tag{4}
```

where $`D,M>0`$, and $`\nu\ge3`$ is odd. The use of uniqueness here matters: it gives a strict minimum on the splice, so the separation does not vanish identically. A gauge $`(X,Y)\mapsto(Xe^{-g(I)},Ye^{g(I)})`$ adds $`g(I)`$ to r and subtracts $`g(J)`$ from s. The ratio M is intrinsic: it is minus $`dr/ds`$ along the excursion with $`I=0`$, at the connection. Changes of normal chart with the two axis orientations fixed act by constant translations of the two logs on their respective axes (by commutation with the linear dynamics there). Their transverse variation makes no contribution to this derivative at tangency. Extending either cut by whole returns only translates the corresponding log by a function of the corresponding action. Inversion followed by the anti-symplectic switch $`(X,Y)\mapsto(-Y,-X)`$ interchanges I and J, r and s, giving $`M^{-1}`$. As the two cyclic words in (1) are invariant up to shift under reversal, this switch preserves the central actions and their symplectic exponent functions, as in [D, §5]. Thus when comparing central data take $`M\le1`$.

Put

```math
 k=n-2R,\quad t=\mu^k,\quad a=-\exp(r_*+s_*),\quad
   e_i=\begin{cases}1&d=2,\ i=1,\\0&\text{otherwise},\end{cases}
      \qquad a_i^*=a\mu^{e_i}
```

with cyclic indices $`0\le i<d`$. We recall the precise use of localization. A maximizing center makes d excursions separated by waits in the local chart. The numbers of q-returns tend to infinity and sum to $`dk+\sum e_i`$, by the gap crossing argument of [T, §3], with just one crossing for $`d=1`$. A closing solution with waits $`k+e_i`$ before edge i, and edge actions $`I_i,I_{i+1}`$, satisfies

```math
   \log(-I_i)+(k+e_i)\Phi(I_i)=r_i+s_{i-1}.
```

The centered action

```math
 D_d=-L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q
     =\sum_i\{I_i(\log(-I_i)-1)+(k+e_i)H_0(I_i)-S(I_i,I_{i+1})\}    \tag{5}
```

is stationary in the $`I_i`$ on regular patches of the projection. This is [T, (7)–(8)] or [D, (5)]; the same telescope works for one edge.

Here and henceforth concentrate on tangency satisfying (3). Write

```math
      I_i=t x_i,\qquad \tau=t^{1/\nu},\quad c=D^{-1/\nu},
                    \qquad s_i=s_*+c\tau W_i.
```

The closing equations at $`\tau=kt=0`$, treating these as separate small parameters, are triangular:

```math
                  x_i=a_i^*,\qquad W_i^\nu=x_{i+1}-Mx_i.
```

Both right sides in the second family, and the one in the first, are nonzero. Hence there is a unique small real solution, analytic in $`\tau,kt`$, by the implicit function theorem. These equations capture every approaching solution with these waits: the log equations first give $`I_i\sim t a_i^*`$, and (4) bounds the scaled W. The resulting solution gives a competitor. For two excursions this forces the balanced waits, since the leading cost for any other waits $`k_i`$ is $`-a\sum\mu^{k_i}(1+o(1))`$ by [T, (9)]. We thus have the unique maximizing center for all large n.

On the regular patch near $`(x,y)=(a_i^*,a_{i+1}^*)`$,

```math
 \begin{aligned}
 S(tx,ty)&=t(r_* x+s_*y)+t\tau\big(L(x,y)+O(\tau)\big),\\
 L(x,y)&=c\,\frac{\nu}{\nu+1}(y-Mx)^{1+1/\nu},\qquad
 L_{xy}=-\frac{c M}{\nu}(y-Mx)^{1/\nu-1}. 
 \end{aligned}                                                      \tag{6}
```

These are analytic expansions using real odd roots, obtained from $`K+Js`$ by stationarity in s. In particular the transfer in $`(x,y)`$ from one excursion to the next is given by

```math
 \begin{gathered}
    (x,y)\mapsto(y,z),\qquad
    V_{i+1}(y)=S_2(tx,ty)+S_1(ty,tz),\\
    V_i(y)=\log(-y)+e_i\Phi(ty)+k(\Phi(ty)-\ell),\qquad
                  \omega=t^2 S_{12}(tx,ty)\,dx\wedge dy .
 \end{gathered}                                                      \tag{7}
```

At the center its derivative has top row $`0,1`$, bounded bottom left entry, and bottom right entry asymptotic to

```math
                1/\big(\tau a_{i+1}^* L_{xy}(a_{i+1}^*,a_{i+2}^*)\big).
```

These entries are positive and diverge, so the full return has trace asymptotic to their product, and is hyperbolic.

**Reading the initial constants.** From (2), continuity gives the central lengths exactly, then $`\beta(v),\beta'_+(v)`$ by taking n large. The first family of centers gives $`\Phi`$ by [F, Theorem 1]. By (5), $`D_1\sim -at`$, so a is known. Apply [F, Theorem 1] to each sufficiently late center using its own (2), to obtain the entire central exponent function $`\phi_d`$ in symplectic normal form, depending also on n. No hypothesis about the center's own connections is needed. In particular its trace is known.

For $`d=1`$ the trace grows like a positive constant times $`t^{-1/\nu}`$, as opposed to $`t^{-1}`$ at transversality by [D, §3]. This separates the cases and gives $`\nu,L_{xy}(a,a)`$. Also

```math
                  D_1=-at-t\tau L(a,a)+o(t\tau)
```

since $`kt=o(\tau)`$ and the leading scaled action is stationary at a. The ratio

```math
        -\frac{(\nu+1)L(a,a)}{\nu^2 a^2 L_{xy}(a,a)}
                          =\frac{(1-M)^2}{M}
```

determines M on $`(0,1)`$, and now c is known. Match $`r_*,s_*`$ by a constant gauge. Transversality on both sides is already covered by [D, Theorem 1].

### 3. The chart on the scale of the first angular change

Assign weights $`\nu,1`$ to $`I,s-s_*`$. In (4) the matched terms of K through weight $`\nu+1`$ are

```math
         r_* I-M I(s-s_*)-D(s-s_*)^{\nu+1}/(\nu+1).
```

Suppose the first discrepancy, after $`I=tx,\ s=s_*+c\tau W`$, is $`\tau^N P(x,W)`$, with $`N>\nu+1`$. Interpolate linearly between the two K's. All the preceding small-parameter constructions work uniformly along this interpolation, at the level of local graphs and closing equations; there is no need for an intervening billiard. At fixed $`I,J`$ the partial variation of S is the partial variation of K evaluated at the stationary s. Thus

```math
       \tau^{-N}\dot S(tx,ty)\longrightarrow
                          P\big(x,(y-Mx)^{1/\nu}\big)               \tag{8}
```

on the regular patches, with every fixed number of derivatives. We need the zero mode of this variation in the central normal charts.

Write $`[A]_r`$ for the part of a formal series in $`\xi,\eta`$ with exponent difference r, $`[A]_+,[A]_-`$ for the sums with strictly positive and negative difference. The zero mode is a series in $`Z=\xi\eta`$. We use the symbol $`{\rm ct}`$ also for ordinary Laurent constant terms. The two notations agree after replacing $`\xi,\eta`$ by $`b'v,c'/v`$ with $`b'c'=Z`$, where v here is a Laurent indeterminate.

**Lemma 2.** At each edge there are formal charts $`x=X_i,\ y=Y_i`$ in which

```math
 \begin{gathered}
  \omega=c t\tau\,d\xi\wedge d\eta,\quad [X_i]_1=\xi,\qquad
  (\xi,\eta)\longmapsto
         (\tau\Lambda_i(Z)\xi,\eta/(\tau\Lambda_i(Z))),\\
       \prod_i(\tau\Lambda_i(Z))=\exp(-\phi_d(c t\tau Z)).
 \end{gathered}                                                      \tag{9}
```

At every fixed order the chart coefficients and the $`\Lambda_i`$ have limits as $`\tau,kt\to0`$, uniformly along the interpolation. For each base pair $`(x,y)=(a_i^*,a_{i+1}^*)`$ the limiting chart $`X,Y`$ satisfies

```math
 \begin{gathered}
 W=(Y-MX)^{1/\nu}=u+B+C,\quad
   u=[W]_0,\quad B=[W]_1,\quad C=[W]_{-1},\\
 [W^\nu]_0=y-Mx,\quad C[W^\nu]_1=Z,\qquad
 X=x-[W^\nu]_+/M,\quad Y=y+[W^\nu]_- .
 \end{gathered}                                                      \tag{10}
```

Here B and C include their factors $`\xi,\eta`$.

**Proof.** We give the limiting system explicitly, since it is not the linear chart of [D, Lemma 2]. At fixed physical t, transport a normal chart of the full return to each phase, scaling the area as in (9). The stable directions have nonzero x component and slope $`O(\tau)`$, the unstable directions have x/y slope $`O(\tau)`$. In fact for derivative rows $`(0,1),(A_i,B_i)`$ the stable slopes solve $`r_i=-A_i/(B_i-r_{i+1})`$, a contraction on a small box, with $`r_i\sim\tau a_{i+1}^*L_{xy}(a_i^*,a_{i+1}^*)`$ by (6)–(7). The reverse calculation gives the other slopes. The gauges in the successive normal charts may fix $`[X_i]_1=\xi`$, retaining (9) since the successive ratios telescope. In particular $`\tau\Lambda_i(0)=r_i`$.

As in [D, (10)–(12)] use the following equations. With $`l_i=\tau\Lambda_i`$ eliminate

```math
   [Y_i]_r=l_i^r[X_{i+1}]_r,\qquad
   [X_{i+1}]_{-r}=l_i^r[Y_i]_{-r}\quad(r\ge1),\qquad
   [Y_i]_0=[X_{i+1}]_0 .
```

Put $`P_i=S_2(tX_i,tY_i),\ Q_i=S_1(tX_i,tY_i)`$ for this proof only. Retain

```math
 \begin{aligned}
 [V_{i+1}(Y_i)-P_i]_r&=l_i^r[Q_{i+1}]_r &&(r\ge0),\\
 [V_{i+1}(X_{i+1})-Q_{i+1}]_{-r}&=l_i^r[P_i]_{-r} &&(r\ge2),\\
 \big[(t/\tau)S_{12}(tX_i,tY_i)\{X_i,Y_i\}\big]_0&=c ,
 \end{aligned}                                                      \tag{11}
```

where the bracket in braces denotes the Jacobian in $`\xi,\eta`$. Divide the first two equations by $`\tau`$ except for mode zero. This is analytic through zero by (6) and the displayed elimination: every term of positive mode r in $`V(Y_i)`$ carries $`\tau^r`$, and likewise for the negative modes of $`V(X_{i+1})`$.

At zero the zero modes of X,Y are x,y by the undivided equation. In modes of absolute index at least two the equations now just kill those modes of W, since $`L_y=cW,\ L_x=-cMW`$. The change from the remaining variables $`[X]_+,[Y]_-`$ to the nonconstant modes of W is invertible: $`W^\nu=Y-MX`$, with constant term of $`Y-MX`$ fixed and nonzero, determines the zero mode of W from the others by the implicit function theorem. The normalization of X fixes $`[W^\nu]_1=-M\xi`$, and the positive mode one of (11) reads $`\Lambda_i\xi/y=cB`$.

To see the last equation on W use

```math
    [\{A,D'\}]_0=\partial_Z[(\xi\partial_\xi-\eta\partial_\eta)A
                                  \,\cdot D']_0 ,
```

verified on monomials. The limiting area equation becomes
$`-M[\{X,W\}]_0=1`$. On integrating, the zero integration constant is forced by the differentiated first factor inside the zero mode. Thus $`C[W^\nu]_1=Z`$ exactly. These equations determine the limiting series nonsingularly. Indeed $`C=-\eta/M`$, and $`[W^\nu]_1/\xi`$ determines $`B/\xi`$ with nonzero diagonal coefficient $`\nu u(0)^{\nu-1}`$, while $`u(0)^\nu=y-Mx`$.

For precision one may truncate X,Y and $`\xi\Lambda_i`$ through total degree l, and the area equation through $`l-1`$, for any $`l\ge1`$. It replaces exactly the omitted negative mode one, and the new scale replaces the prescribed positive mode one. After integrating the area equation the above solution is triangular by total degree, with invertible diagonal (in particular the integrated equation uses $`C`$ through degree l). The analytic implicit solutions give the actual finite jets: the constants, slopes and area give the indicated limit through degree one, and above degree one the new coefficients enter linearly with invertible limiting matrix. A compact interpolation interval only requires a finite cover. This proves the lemma. $`\square`$

**First response.** At fixed t and $`Z`$, put

```math
               \mathcal W_d=D_d+\int_0^{ct\tau Z}\phi_d(s)\,ds .
```

The action identity [D, Lemma 4] gives

```math
                   \dot{\mathcal W}_d=-\sum_i[\dot S(tX_i,tY_i)]_0. \tag{12}
```

Indeed the excursion primitive $`I S_1+J S_2-I-S`$ for terminal minus initial canonical forms has explicit variation $`-\dot S`$ after subtracting that difference of forms on variations. The waits have no explicit variation. In the normal chart the fixed-parameter form is $`ct\tau\eta\,d\xi`$ up to an exact differential; after correcting by the primitive of that differential the full action is $`\mathcal W_d-ct\tau Z\phi_d(ct\tau Z)`$. In the varying-parameter identity the term with $`\dot\phi_d`$ cancels, and the unused parameter part of the form only contributes a coboundary with zero constant mode. This calculation needs the graph projection regular just at each positive t. The area scale in (9) is common and does not vary.

Define $`G(x,y,Z)=[P(X,W)]_0`$ by (10). Integrating (12) along the interpolation, using identical endpoint data for each fixed center and then (8) and Lemma 2 coefficientwise, gives the identities of germs

```math
              G(a,a,Z)=0,\qquad
              G(a,\mu a,Z)+G(\mu a,a,Z)=0 .                         \tag{13}
```

No two physical sequences of t have been required to intersect.

### 4. A polynomial averaging problem

We now forget the dynamics. Fix any odd $`\nu\ge3`$, $`a\ne0,\ 0<\mu,M<1,\ M\ne\mu`$. Let P be a polynomial of positive weighted degree N, homogeneous for weights $`\nu,1`$. For three independent parameters $`u,B,C`$ and Laurent indeterminate v put

```math
 \begin{gathered}
 W=u+Bv+C/v,\qquad H=[W^\nu]_0,\qquad Z=C[W^\nu]_1,\\
               H=y-Mx,\qquad \gamma=y+Mx .
 \end{gathered}                                                      \tag{14}
```

Here and through §7 brackets $`[\,]_j`$ mean **coefficients** of $`v^j`$, while $`[\,]_+,[\,]_-`$ retain all their powers of v. Thus $`H,Z`$ are polynomials of weights $`\nu,\nu+1`$ in $`u,BC`$ of weights 1,2. For real $`H\ne0`$ and small Z use the unique local solution for $`u,BC`$ starting at $`u=H^{1/\nu}, BC=0`$. It exists since $`Z=BC(\nu u^{\nu-1}+O(BC))`$. The polynomial

```math
 \begin{aligned}
    \mathcal G(u,BC,\gamma)&={\rm ct}\,P(X,W),\\
     X&=(\gamma-H-2[W^\nu]_+)/(2M)
 \end{aligned}                                                      \tag{15}
```

has weight N with $`\gamma`$ of weight $`\nu`$. As a germ in Z it is precisely $`G(x,y,Z)`$ above; the separate normalizations of B and C disappear in the constant term.

**Proposition 3.** Under (13), P vanishes unless $`N=\nu j`$ for an integer j. In that case

```math
                         P(x,W)=b\{(Mx+W^\nu)^j-x^j\}               \tag{16}
```

for some b. Conversely these polynomials satisfy (13).

The converse is immediate: X has no negative modes and $`MX+W^\nu`$ has no positive modes. In particular (16) gives $`G=b(y^j-x^j)`$ for **all** x,y. The forward direction takes three steps. We show both summands in (13) are polynomials in Z; obtain an equation for the full angular family, including its continuation to a nodal ray; then compare only four consecutive angular degrees at a time.

### 5. An indecomposable rational map

Write $`\nu=2m-1,\ m\ge2`$. Use $`z=BC/u^2`$ for $`u\ne0`$ and set

```math
 H=u^\nu h(z),\qquad Z=u^{\nu+1}g(z),\qquad
                             F(z)=g(z)^\nu/h(z)^{\nu+1}.            \tag{17}
```

The Laurent multinomial expansion gives

```math
 \begin{aligned}
 h(z)&=\sum_{j=0}^{m-1}\frac{\nu!}{j!^2(\nu-2j)!}\,z^j,\qquad
 g(z)=\sum_{j=1}^{m}\frac{\nu!}{j!(j-1)!(\nu+1-2j)!}\,z^j,\\
 g'&=\nu h-2zh',\qquad
 (\nu+1)g=2\nu z h+z(1-4z)h'.
 \end{aligned}                                                      \tag{18}
```

**Lemma 4.** F is indecomposable over $`\mathbb C`$: there is no factorization $`F=U\circ V`$ with both degrees greater than one.

**Proof.** First, h has $`m-1`$ simple strictly negative real roots. Indeed

```math
             h(z)=(1-4z)^{\nu/2}\,
                       P_\nu(1/\sqrt{1-4z})
```

with $`P_\nu`$ the ordinary Legendre polynomial. For instance this follows by summing the Laurent constant terms of $`1/(1-t(1+Bv+C/v))`$ in the generating variable t, giving $`((1-t)^2-4zt^2)^{-1/2}`$ for $`BC=z`$. The zero statement follows from orthogonality and oddness. Equivalently one can use the [classical Legendre formulas](https://dlmf.nist.gov/18.12) and their [zeros](https://dlmf.nist.gov/18.16). By (18) g has simple roots, one at zero, one strictly between every two adjacent h-roots and one below the smallest h-root: at every root of h the sign of g is opposite that of $`h'`$. Thus zeros and poles of F alternate on the real projective line, all real. Its degree is $`d=m\nu`$; the m zeros have order $`\nu`$, the $`m-1`$ ordinary poles order $`2m`$, and the distinguished pole at infinity order m.

F has no other **real** ramification. The numerator after stripping the zero and pole factors from its derivative is

```math
      \nu g'h-(\nu+1)g h'=(\nu h-2zh')^2-z(h')^2 .
```

For $`z<0`$ this is strictly positive. At $`z\ge0`$, the terms $`\nu h-2zh'`$ and $`\sqrt z\,h'`$ are respectively the circular means of
$`\nu(1+2\sqrt z\cos\theta)^{\nu-1}`$ and of the same function times $`\cos\theta`$, by (14) and differentiation. The first strictly dominates the absolute value of the second.

Suppose a factorization exists; take one with minimal right degree $`e=\deg V>1`$. We may take V and U **real**. Here are details for this descent. If V were unramified at all the poles, the distinguished pole, of a different order from all the others, would have to constitute an entire V-fiber by itself, impossible. Thus V is ramified at some real pole with local degree $`l>1`$. Let $`\bar V`$ denote coefficient conjugation. In a local parameter $`s=F^{-1/d_0}`$, where $`d_0`$ is the pole order of F there, V and $`\bar V`$ have Laurent expansions in $`s^l`$: straighten the common target pole in U and its conjugate separately, each with order $`d_0/l`$. Thus $`\mathbb C(V,\bar V)`$ is not the full field $`\mathbb C(z)`$, since a local parameter of order one is missing. By Lüroth's theorem and minimality of e it is $`\mathbb C(V)`$. We used only the standard one-variable theorem that an intermediate field containing a nonconstant rational function is generated by one rational function; the right degree is the corresponding field index. So $`\bar V`$ is a Möbius transform of V. Choose a target coordinate taking the images of three real points with distinct V-values to $`0,1,\infty`$. Conjugation now fixes the map since the new Möbius transformation fixes three values. U is real as well by surjectivity.

All zeros and poles of U are real, and the V-fibers over them are totally real, including multiplicities. U has at least two poles. Otherwise its degree f divides m by the distinguished pole. Since $`(m,\nu)=1`$, U then has at least two distinct zeros. If it has s zeros, ramification of V over these and the sole pole contributes

```math
                     (s+1)e-2m\ \le\ 2e-2
```

by the sphere ramification formula. But $`e=m\nu/f\ge\nu=2m-1`$, impossible.

Look on the target real circle of V, cut at all zeros and poles of U. Above each open interval the **real** branches of the inverse of V have no ramification by the derivative test. Each such branch runs between its two endpoint fibers; their points are consecutive in the source list of zeros and poles of F. Consequently an interval with branches must have unlike endpoint types. For a zero of U the local degrees of V above it are all the same odd integer $`a_0\mid\nu`$. Hence there are $`e/a_0`$ real branches on **each** side, so both neighbors are poles. Since U has at least two poles, at least one neighbor is not the pole receiving the distinguished point.

At any such ordinary target pole the local degrees of V are all $`d_1\mid 2m`$. Count real branches on both sides together: each point of the fiber contributes two, even if those two are on the same side. Thus, when both sides are used, or just one,

```math
         \frac2{d_1}=\frac1{a_0}+\frac1{a_1}
              \qquad\text{or}\qquad
         \frac2{d_1}=\frac1{a_0},                                  \tag{19}
```

where the $`a_i`$ are the adjacent zero indices. Since $`d_1`$ is coprime to $`\nu`$, the first equality requires $`d_1\mid2`$; the value 2 is impossible since $`a_0+a_1=a_0a_1`$ contradicts oddness. In either case all the indicated zero indices equal one. This accounts for every zero of U.

At the remaining target pole let $`d_2`$ be the V-index at infinity. Each other point above that target pole has index $`2d_2`$. The real branch count on the two sides together is now $`1+e/d_2`$, while each used side has e branches. As $`e>1`$ this forces $`e=d_2=2`$. A degree-two map totally ramified at infinity is, up to target coordinates, a quadratic polynomial. Its affine reflection preserves all finite zeros and all finite poles of F. Their arithmetic means must coincide. By (18) those means are $`-(m-1)/2`$ and $`-(m-1)/6`$, respectively. This contradiction proves the lemma. $`\square`$

**Lemma 5.** For each off-diagonal pair in (13), the germ $`G(x,y,Z)`$ is a polynomial in Z.

**Proof.** Use the two pairs, indexed by i, in the field of meromorphic germs in Z near zero, over the subfield $`\mathbb C(Z^\nu)`$. From (17),

```math
    F(z_i)=Z^\nu/H_i^{\nu+1},\qquad
    G(x_i,y_i,Z)^\nu=H_i^N\,A_i(z_i)^\nu/h(z_i)^N                    \tag{20}
```

for some polynomial $`A_i`$. Indeed $`\gamma_i/H_i`$ is fixed and in (15) one substitutes $`\gamma_i=u^\nu h(z_i)\gamma_i/H_i`$. Here $`z_i`$ is the germ starting at zero; the equation **before** taking powers determines it there.

The two fields $`\mathbb C(z_i)`$ have degree d over the base, with no proper intermediate fields by Lemma 4 and Lüroth's theorem. They cannot coincide: otherwise a Möbius change in the source identifies F with a constant multiple of itself, the multiple being the ratio of the two $`H_i^{\nu+1}`$. This is positive and unequal to one, since

```math
               (1-M\mu)^2-(\mu-M)^2=(1-M^2)(1-\mu^2)>0 .
```

There is a nonempty finite branch set off $`0,\infty`$, since total ramification there is $`2m-2`$ after subtracting the two specified fibers from $`2d-2`$. This set cannot be invariant under such multiplication.

By (13) the two powers in (20) are negatives of one another, so they lie in the intersection, precisely the base. Each is therefore a rational function of $`Z^\nu`$. It can have no finite pole by (20), as the only possible poles on the z-sphere lie over infinity. Moreover every nonzero finite root of the polynomial in $`Z^\nu`$ has multiplicity divisible by $`\nu`$. Indeed over any finite nonzero value F has a simple preimage, since otherwise the ramification there alone would be at least $`d/2>2m-2`$. At that preimage use the right side of (20). At zero substituting $`Z^\nu`$ already multiplies the multiplicity by $`\nu`$. Taking the germ root now gives a polynomial, also allowing the identically zero case. $`\square`$

### 6. The wave equation and a continuation across a node

Set $`BC=-\rho^2/4`$ and regard $`\mathcal G`$ as an axisymmetric polynomial in three real spatial variables, with axis coordinate u and radial distance $`\rho`$ to the axis. Write $`\Delta=\partial_{uu}+\partial_{\rho\rho}+\rho^{-1}\partial_\rho`$, and similarly use the spatial gradient. We claim

```math
                        \Delta\mathcal G=|\nabla H|^2\mathcal G_{\gamma\gamma}.
                                                                         \tag{21}
```

One reason this is useful is that the right side has a **single** speed for every P, even though X in (15) contains all positive modes of a power.

Here is a direct verification. Write

```math
     U=[W^\nu]_- - [W^\nu]_+,\quad
     f(W,\gamma+U)=P((\gamma+U-W^\nu)/(2M),W).
```

Work first with independent $`u,B,C`$, so on constant terms $`\Delta`$ corresponds to $`\partial_{uu}-\partial_{BC}`$. W, $`W^\nu`$, U and H are killed by this latter operator. From the jumps in the signs used for U,

```math
   A=U_B-vU_u=-H_B-vH_u,\qquad
   D'=U_C-v^{-1}U_u=H_C+v^{-1}H_u .
```

For example in the first difference only the original modes $`-1,0`$ of $`\partial_u W^\nu`$ survive. With $`f_2`$ the derivative in the second slot, the chain rule gives

```math
 \begin{aligned}
 (\partial_{uu}-\partial_{BC}) f
    &=-(A/v+vD')\partial_u f_2-AD'f_{22}\\
    &=H_B\partial_C f_2-H_C\partial_B f_2+
                                 (H_u^2-H_B H_C) f_{22}.
 \end{aligned}
```

The two first-derivative terms have zero constant term in sum, since both H and $`{\rm ct}\,f_2`$ depend on B,C only through their product. This proves (21).

From (18), or from (14) directly,

```math
        Z_\rho=-\rho H_u/2,\qquad Z_u=\rho H_\rho/2,\qquad
             \Delta H=0,\quad \Delta Z=-H_u .
```

On regular patches with $`\rho>0`$ use coordinates $`H,Z,\gamma`$. Put $`\sigma(H,Z)=\rho^2`$ there. The gradients of H and Z are perpendicular, and $`\partial_Z\sigma=-4H_u/|\nabla H|^2`$. Thus (21) reads

```math
 \mathcal G_{HH}-\mathcal G_{\gamma\gamma}
              +\tfrac14\partial_Z(\sigma\,\partial_Z\mathcal G)=0,
 \quad\text{or}\quad
                 G_{xy}=\tfrac M4\partial_Z(\sigma G_Z),
 \qquad H=y-Mx,\quad\gamma=y+Mx .                                    \tag{22}
```

In this notation $`\mathcal G`$ in the first equation is expressed in the new variables. All these identities are local and exact.

Use the sector

```math
       u>0,\qquad u/\sqrt{u^2+\rho^2}>\zeta_\nu ,
```

where $`\zeta_\nu`$ is the largest root of $`P_\nu`$. For any $`H>0`$ the solution used in §4 continues from $`Z=0`$ to all $`Z<0`$ in this sector. Indeed $`z=-\rho^2/(4u^2)`$ runs from zero toward the largest h-root; h is positive, g negative, and F strictly monotone there with range the negative half-line by Lemma 4's derivative calculation. At each fixed $`Z<0`$ we reach $`H=0`$ at that root with finite positive u and $`\rho`$, since g is there nonzero. As the root is simple, $`H_\rho\ne0`$; H and Z are regular coordinates there, extending analytically through the node. Homogeneity gives

```math
  \sigma(H,Z)=\sum_{j\ge0} c_j H^j (-Z)^{(2-\nu j)/(\nu+1)},
                         \qquad c_0>0,\qquad c_1\ne0.               \tag{23}
```

In fact $`\partial_H\sigma=2\rho H_\rho/|\nabla H|^2`$ at fixed Z. There is no boundary singularity in these coordinates at $`H=0,\ Z<0`$.

For each fixed $`Z<0`$ expand on this branch near $`x=y=0`$:

```math
     G(x,y,Z)=\sum_{j\ge0}(-Z)^{(N-\nu j)/(\nu+1)} G_j(x,y)           \tag{24}
```

with $`G_j`$ homogeneous of ordinary degree j. This again follows by scaling all three original weights. The diagonal identity of (13) yields $`G_j(1,1)=0`$ at every degree. To see the sign and domain conventions, the simultaneous change $`(u,B,C,\gamma)\mapsto(-u,-B,-C,-\gamma)`$ fixes Z and multiplies (15) by $`(-1)^N`$. Thus a pair on the negative H side at $`Z=0`$ can first be negated to use the positive sector. For a pair $`(x,y)`$ with positive H and for $`s>0`$, continuation and scaling give

```math
         G(sx,sy,-1)=s^{N/\nu}\,
                           G(x,y,-s^{-(\nu+1)/\nu}).                \tag{25}
```

The left side uses (24) when s is small. This proves the assertion for the diagonal and, by Lemma 5 applied to each of the off-diagonal rays, gives

```math
 \boxed{\quad G_j(1,\mu)=G_j(\mu,1)=0\quad
             \text{if } N-\nu j\notin(\nu+1)\mathbb Z_{\ge0}.\quad} \tag{26}
```

Indeed every monomial of the polynomial on the right of (25) gives a different power of s and the left side is analytic. No identification of opposite real sectors through a complex fractional power has been made.

### 7. Four consecutive degrees suffice

If G is not identically zero on this patch, let j be its first nonzero degree in (24). Then $`j\ge1`$ by the diagonal condition, and (22) gives $`(G_j)_{xy}=0`$. Hence

```math
           G_j(x,y)=b(y^j-x^j),\qquad b\ne0,\qquad
           d_0=N-\nu j\in(\nu+1)\mathbb Z_{\ge0}
```

by (26). At degree $`j+1`$ the same wave kernel and diagonal condition apply, but now the exponent is forbidden in (26); thus $`G_{j+1}=0`$.

Suppose $`d_0>0`$. In (22) take ordinary degree $`j+1`$ on the right. Only the linear term of (23) times the derivative of the degree-j summand enters. At $`Z=-1`$, taking the part symmetric in x,y gives

```math
 \partial_{xy}\!\left(\frac{G_{j+3}(x,y)+G_{j+3}(y,x)}2\right)
                    =C_*(y-x)(y^j-x^j),                           \tag{27}
```

where

```math
 C_*=\frac{M(1+M)b c_1}{8}
             \frac{d_0}{\nu+1}\frac{d_0+1-2\nu}{\nu+1}.
```

In particular $`C_*\ne0`$: the number $`2\nu-1=2(\nu+1)-3`$ cannot be a multiple of $`\nu+1\ge4`$. We used the symmetric part of $`(y-Mx)(y^j-x^j)`$, not symmetry of the auxiliary coordinates. Also $`d_0-3\nu`$ is not divisible by $`\nu+1`$, so both off-diagonal evaluations of $`G_{j+3}`$ vanish by (26). The diagonal evaluations vanish too. Integrate (27) over $`[\mu,1]^2`$: the four corner terms cancel, but the right side has strict sign off the diagonal. This contradiction leaves $`d_0=0`$.

Therefore $`N=\nu j`$, and subtracting (16) removes the first degree by the observation following Proposition 3. A new first degree would have $`N-\nu j'<0`$, impossible. Finally vanishing of G throughout the patch implies $`\mathcal G=0`$ as a polynomial by local change of coordinates. At $`B=C=0`$ it is $`P((\gamma-u^\nu)/(2M),u)`$, so the remaining P vanishes. This proves Proposition 3, including the case of initial vanishing.

### 8. Returning to a nonsingular graph

Apply Proposition 3 to the first discrepancy of K. A gauge given by the derivative of a function $`B_0(I)`$ adds $`B_0(I)-B_0(J)`$ to S, with zero constant at the cut when $`B_0(0)=0`$. For $`B_0(I)=b I^j,\ j\ge2`$, it affects K first at weight $`\nu j`$, with coefficient in the scaled variables

```math
                    b\{x^j-(Mx+W^\nu)^j\}.
```

Indeed at fixed $`I,s`$ the variation of K is the variation of S at the stationary J, hence exactly $`B_0(I)-B_0(J)`$ for the infinitesimal gauge. Equivalently translate s in $`K+Js`$; the substitution $`s\mapsto s+O(J^{j-1})`$ does not change the leading relation $`J/t=Mx+W^\nu+o(1)`$. Integrating the infinitesimal statement gives the asserted finite change, also as a weighted Taylor identity on the nonsingular graph. The central returns are conjugated and (5) is unchanged, so this removes the discrepancy up to sign choice and we may repeat the comparison. By induction all weighted terms match up to a formal gauge.

For clarity, the resulting gauge converges. Before the successive corrections, on any fixed regular ray $`I=-\tau^\nu,\ J=-d'\tau^\nu`$ with $`d'>0,\ d'\ne M`$, the difference of the projected first derivatives $`S_1`$ is analytic in $`\tau`$ at zero on the chosen branches, by (4). Its expansion equals the formal one-variable gauge $`B'_0(-\tau^\nu)`$, up to the direction of comparison: every finite gauge adds its terms exactly on this patch, and matching K through arbitrarily high weight matches projected first derivatives through arbitrarily high order by the implicit equation with simple scaled root. Thus the formal series has positive radius in I. After this analytic change the full K germs agree, since the induction matched all weighted Taylor terms. In particular $`K_I=r,\ -K_s=J`$, with $`r_s\ne0`$, give identical actual excursion maps through the singular projection.

Use now the chart transport at the end of [T, §6]. The matching q-return and the matching finite excursion give compatible transports by the collision maps at each phase and along the two tails. The remaining finitely many points are isolated, and after shrinking the neighborhoods the identifications are injective and give the required conjugacy. If the comparison reversed one system, use the anti-symplectic switch and the inverse transports there. This concludes Theorem 1. $`\square`$
