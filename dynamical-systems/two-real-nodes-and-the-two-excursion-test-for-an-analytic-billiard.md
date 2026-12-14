# Two real nodes and the two-excursion test for an analytic billiard
## A single family of marked perimeters, including tangency at a linear saddle

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　固定一条双曲的最长周期轨和一条从它回到它的最优接轨。要求这两条轨道分别唯一；不假设接轨横截，也不假设周期轨有非线性的正规形项。沿一张两层有理数表读最大周长，即可恢复这两条轨道附近的解析辛动力学，最多相差一次整体反时。结合一条独立的对角抽样定理，甚至每个保留的外层下标只需量一个周长，内层下标取外层下标的对数上取整。结论是局部共轭，不是一般桌形的全局刚性。
>
> 这里补的是两层表中一直缺的一类：原鞍点恰好可线性化，接轨相切而两坡不等。中心轨的一次变分留下若干不能分辨的齐次项。多出的一次短等待给了第二种测量。把它沿实根推到勒让德多项式的节点，若两点抵达同一节点，用一段短的哈密顿流读出奇项；若抵达相反节点，则连接点逃向无穷远，改用带固定目标的边界方程。共振时先延拓两个单向伸出的坐标，避免对缩小的正规邻域作不合法的极限。

### 1. The test

Consider bounded strictly convex planar billiards with regular real analytic boundary, positively parametrized with period one. Write $`L_{P,Q}`$ for the maximum perimeter with Q steps and winding P, using lifted increments in $`[0,1]`$, and use the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$. Fix a reduced $`p/q\in(0,1)`$. Assume:

* The maximizing orbit at $`p/q`$ is unique up to cycling and hyperbolic.
* The increasing minimizing connection is unique up to shift and lift. Specifically, index the periodic sites in increasing order by $`a_i`$, with $`a_{i+q}=a_i+1`$ and one step advancing p sites. Between the phases

```math
z_{iq+j}-ip\longrightarrow
 \begin{cases}
 a_{jp}&(i\to-\infty),\\
 a_{1+jp}&(i\to+\infty)
 \end{cases}
 \qquad (0\le j<q),
```

require uniqueness of the minimizer of the excess negative chord length, subtracting $`q\beta(p/q)`$ per q steps, modulo whole blocks of q steps with lift correction.

Use the markings

```math
\begin{gathered}
 0<b<q,\qquad pb\equiv-1\pmod q,\qquad h=(1+pb)/q,\\
 U_0=pn+h,\quad V_0=qn+b,\quad P=2U_0+p,\quad Q=2V_0+q,\\
 \mathcal P=mP+U_0,\qquad \mathcal Q=mQ+V_0 .
 \end{gathered}                                                       \tag{1}
```

Here n and m are positive integers. In particular $`QU_0-PV_0=1`$.

**Theorem.** Compare two tables in this class. Suppose that on an unbounded set of n and, at each such n, an unbounded set of m,

```math
L_{\mathcal P,\mathcal Q}-\widetilde L_{\mathcal P,\mathcal Q}
               =O_{n,C}(e^{-Cm})\qquad\text{for every }C>0.          \tag{2}
```

Then the analytic symplectic dynamical germs along the unions of the periodic and connecting orbits agree up to overall reversal. That is, there is an analytic symplectic conjugacy on neighborhoods of the marked compact sets, or an analytic anti-symplectic conjugacy to the inverse.

**Corollary.** The conclusion holds on retaining just one $`m=\lceil\log n\rceil`$ at each n of an arbitrary unbounded set, with errors $`O_C(e^{-C\mathcal Q})`$ for every $`C>0`$. More generally all three sampling rules of [D, Theorem 1] suffice with that precision.

In fact [D, Theorem 1] gives equality on the whole tail of the array. This invocation uses **only the recovery of lengths**, not the germ corollary there. No separate center lengths, multipliers or one-excursion list are needed. We neither assert global rigidity of general tables nor require that an exactly linearizable return with the exceptional tangency treated here be realizable.

**Companion inputs.** We refer to the following by title.

* [D] *A diagonal in the double Farey spectrum of a convex billiard*, §§2–7 and Theorem 1, for the word, stationary boxes, intercept and diagonal extraction.
* [P] *One trace splits the two excursions of a marked billiard polygon*, Theorem 1 and §2; [B] *A transverse connection from the two-excursion list alone*; [E] *The outer sheets of a double Farey test*. These settle the nonlinear, transverse and equal-slope alternatives, respectively.
* [F] *A single Farey sequence and the local normal form of a convex billiard*, Theorem 1, used at the two-excursion centers.
* [R] *Two regular rays at a tangent billiard connection*, §§2–6, 8, and [S] *Passing through a resonant ray of a billiard connection*, §§2–5. We use their graph, central chart, covering and node arguments, **not** their extra list, diagonal identity or inverse conclusion.
* [M] *Matching two normal charts at a tangency of equal slopes*, §§2–5, 7, and [T] *The short wait at a tangent connection of unequal slopes*, §§3, 6–7. We use the chart method, one-edge calculations and real polynomial lemma, not the matching selections there.

### 2. Quantities obtained without the one-excursion list

By continuity at each retained center (2) gives the exact $`L_{P,Q}`$. Thus it gives $`\beta=\beta(p/q)`$ and $`\beta'_+=\beta'_+(p/q)`$ by successive limits. Use a common sufficiently large fixed cut R, a local saddle chart of area $`dX_0\wedge dY_0`$, and notation

```math
\begin{gathered}
 (X_0,Y_0)\mapsto(X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),\quad
 I=X_0Y_0,\quad \ell=\Phi(0),\quad \mu=e^{-\ell}\in(0,1),\\
 (I/w_0,w_0)\mapsto(u_0,J/u_0),\quad
 r=\log w_0,\quad s=\log(-u_0),\quad dS=r\,dI+s\,dJ .
 \end{gathered}                                                       \tag{3}
```

The maps are the q-return and the excursion from time $`-Rq`$ to $`Rq+b`$ with offset $`2Rp+h`$. At the connecting cuts $`I=J=S=0`$, and by a constant gauge take the two logs equal to $`r_*`$. Put

```math
k=n-2R,\quad t=\mu^k,\qquad x=-e^{2r_*}<0,\quad y=\mu x,
      \qquad D_*=-L_{P,Q}-Q\beta-2\beta'_+/q .
```

By [P, §2], $`D_*\sim-t(x+y)`$, giving $`\mu,x,y`$ by rate and coefficient. The centers are uniquely maximizing up to cycling and hyperbolic for large n, including at the vanishing leading root treated below. Hence [F] at each retained late n gives the central exponent $`\phi`$ as an analytic germ in canonical product $`J_c`$.

If at least one $`\Phi`$ is nonconstant, apply [P]. Henceforth both are constant. Transversality gives $`D_*+t(x+y)=O(t^2)`$. At tangency, by [R, §2] we have regular coordinates $`I,s`$, $`K=S-Js`$, and

```math
\begin{aligned}
   J=-K_s&=MI+c^{-\nu}(s-r_*)^\nu+
              O(I^2,I(s-r_*),(s-r_*)^{\nu+1}),\\
   r=K_I&=r_*-M(s-r_*)+O(I,(s-r_*)^2)
 \end{aligned}                                                       \tag{4}
```

with $`c,M>0`$ and $`\nu\ge3`$ odd. The O notation here and below for analytic germs denotes membership in the indicated ideal. Take $`M\le1`$ by inversion and anti-symplectic switch if necessary; the marked lengths are unchanged by reversal of the dynamics with reversal of boundary orientation.

Set $`\tau=t^{1/\nu}`$, $`a=1+1/\nu`$, $`C_0=c/a`$. Write $`D(n,m)=-L_{\mathcal P,\mathcal Q}-\mathcal Q\beta-(2m+1)\beta'_+/q`$. Two expansions we need are

```math
\begin{aligned}
 D_*&=-t(x+y)-t\tau C_0\big(|y-Mx|^a+|x-My|^a\big)+o(t\tau),\\
 \lim_{m\to\infty}(D(n,m)-mD_*)&=-tx-t\tau C_0 |(1-M)x|^a+o(t\tau).
 \end{aligned}                                                       \tag{5}
```

The first is [P, §2], also [S, (3)]. For the second use [D, (18)–(19)]: the number of interior repetitions is $`m-3`$, the endpoint term at zero supplies the three remaining pairs and the closing edge. For fixed late n one takes the extremal limiting value over the physical branches as there; every such intercept has the same expansion. In particular the same leading readings work along any unbounded retained m. This step needs only the stationary boxes and the action expansion, not reconstruction from diagonal samples.

The first correction distinguishes tangency and reads $`\nu`$, since $`1-M\mu>0`$. At transversality apply [B]. The second correction detects $`M=1`$, in which case apply [E]. Otherwise the ratio of the corrections is

```math
|\mu-z|^a+(1+z)^a,\qquad z=M(1-\mu)/(1-M)>0 .
```

It increases strictly with M, since $`1+z>|\mu-z|`$. Thus M and then c are common. It remains to treat

```math
\Phi=\ell,\qquad 0<M<1,\qquad \nu\ge3\ \text{odd}.   \tag{6}
```

### 3. A pair of identities for a first discrepancy

Use $`I=tX,\ J=tY,\ r=r_*+c\tau U,\ s=r_*+c\tau W`$. The scaled graph is

```math
\begin{gathered}
 K^\circ(X,W)=\frac{K(tX,r_*+c\tau W)-r_*tX}{ct\tau},
 \qquad U=K^\circ_X,\quad Y=-K^\circ_W,\\
 K^\circ=-MXW-W^{\nu+1}/(\nu+1)+O(\tau).
 \end{gathered}                                                       \tag{7}
```

Take the weights $`\nu,1`$ on $`I,s-r_*`$. Suppose the two K germs first differ at weight $`N>\nu+1`$, with

```math
\tau^{-N}\dot K(tX,r_*+c\tau W)=P_0(X,W)+O(\tau),
```

where dot is along their linear interpolation. Thus $`P_0\ne0`$ is weighted homogeneous. Use the cyclic edges A,B with means $`(x,y),(y,x)`$. C denotes their joining point, with leading actions $`(x,x)`$.

We describe the limiting Laurent calculations first. At means $`x',y'`$ write

```math
\begin{gathered}
   W=u+\lambda+b'/\lambda,\quad H=y'-Mx'=[W^\nu]_0,\quad
   Z=b'[\lambda]W^\nu,\quad b'<0,\\
   X=x'-[W^\nu]_+/M,\qquad Y=y'+[W^\nu]_-,\qquad U=-MW,\\
   f=P_0(X,W),\qquad G(x',y',Z)=[f]_0,\qquad R_+=[f]_+ .
 \end{gathered}                                                       \tag{8}
```

The brackets with $`0,+,-`$ mean the constant, strictly positive and strictly negative parts, with the powers retained; $`[\lambda]`$ alone is a coefficient. At nonzero H use the branch from $`u=H^{1/\nu}, b'=0`$ for small negative Z. For zero H take the node obtained from **negative H** at fixed negative Z, described in §6. These conventions are for the current physical $`x<0`$.

**Lemma 1.** For all sufficiently small negative Z,

```math
\begin{aligned}
                      G_A+G_B&=0,\\
              R_{+,A}(C_A)-R_{+,B}(C_B)-G_B&=0 .                   \tag{9}
 \end{aligned}
```

Here A,B refer to (8) at their two pairs. To evaluate at C take the same W and X in the two charts, the real branch near $`W=w_C=((1-M)x)^{1/\nu}`$ with A on its small-$`\lambda`$ side and B on its small-$`b'/\lambda`$ side as $`Z\uparrow0`$.

We prove the lemma in §§3–5. The second identity, not a measurement on the missing diagonal $`x'=y'`$, will remove the kernel of the first.

**Normal charts and variation.** We recall the calculation with enough detail to specify also the resonant application. Transfer from i to its successor $`i'`$, with $`y_i=x_{i'}`$, is given by

```math
Y_i=X_{i'},\quad \log(Y_i/y_i)=c\tau(W_i+U_{i'}),\qquad
   \mathcal A_i=tY_i(\log(Y_i/y_i)-1+2r_*)-S_i .
```

Here $`S_i=K_i+tY_i(r_*+c\tau W_i)`$. The state differential of the transfer action is terminal minus initial for $`t r\,dX`$; its direct graph variation is $`-\dot K_i`$ in this differential formula, also away from a regular projection. The centered action sums these transfers. By [D, §§2–3] or [M, §2] the inner word is $`C(AB)^m`$: in the gaps there are m isolated long waits and exactly one repeated short wait. For all large n the stationary equations have just one solution in the indicated boxes. At $`M=\mu`$ use the divided equations of [D, (11)], also verified below at the ends. This uniqueness concerns the prescribed word, not arbitrary critical polygons.

In charts $`dX\wedge dU=d\xi\wedge d\eta`$, $`Z=\xi\eta,\ J_c=ct\tau Z`$, write the ordinary transfer as

```math
(\xi,\eta)\longmapsto(l_i\xi,\eta/l_i),\qquad
                l_A l_B=e^{-\phi(J_c)}=\lambda_c .
```

The functions $`l_i`$ depend on Z. Take C on both charts at the same Z. The A point receives a step from B, the B point feeds a step to A. As in [M, §§3–4] and [B, §3], put

```math
\begin{aligned}
 \mathcal W&=D_*+\int_0^{J_c}\phi(v)\,dv,\qquad
 \zeta=\xi_A(C_A)/(l_B\xi_B(C_B)),\\
 \mathcal L&=N_B+V_A(C_A)-V_B(C_B),\qquad
                     \mathcal V=\mathcal L+J_c\log|\zeta| .         \tag{10}
 \end{aligned}
```

Indeed write $`t r\,dX=ct\tau\eta\,d\xi+dV_i`$ on each chart. On subtracting terminal minus initial V, the ordinary transfer action becomes $`N_i(Z)`$, with differential $`J_c\,d\log l_i`$ and sum $`\mathcal W-J_c\phi`$. Consequently $`d\mathcal L=-J_c\,d\log|\zeta|`$. When $`\zeta`$ has a simple zero and the resulting chain is in the boxes, the length observation gives both germs $`\mathcal L,\zeta`$ at each retained n. In fact

```math
\zeta=\lambda_c(Z)^m,\qquad
                 D(n,m)=\mathcal L+m(\mathcal W-J_c\phi).
```

In the inverse variable $`\zeta`$, the solution is $`v T(v,mv)`$ with $`v=\lambda_c(0)^m,\ T(v,0)=1`$, by the implicit equation after dividing by v. The cost minus $`mD_*`$ is analytic in $`v,mv`$. Its first differing total degree would give a nonzero polynomial in m times a power of v, contradicting (2). Setting the second variable to zero gives $`\mathcal L(\zeta)`$, whose differential then gives $`Z(\zeta)`$. Thus $`\mathcal V`$ agrees, including its known logarithmic part, at fixed Z.

Along the interpolation write the total form as
$`t r\,dX=ct\tau\eta\,d\xi+dV_i+\tau^N R_i\,d\theta`$, with $`\theta`$ the interpolation parameter. Set $`f_i^\tau=\tau^{-N}\dot K_i`$ evaluated on the charts. By [B, (12)], or varying the transfer, the response at fixed Z is

```math
\begin{aligned}
  \tau^{-N}\dot{\mathcal W}&=-[f_A^\tau]_0-[f_B^\tau]_0,\\
  \tau^{-N}\dot{\mathcal V}&=-[f_B^\tau]_0+
                   (R_B-[R_B]_0)(C_B)-(R_A-[R_A]_0)(C_A).          \tag{11}
 \end{aligned}
```

In detail, $`\tau^{-N}(\dot N_i-J_c\,\partial_\theta\log l_i)=R_{i'}\circ\mathcal N_i-R_i-f_i^\tau`$, with $`\mathcal N_i`$ the ordinary normal step. The two endpoint log derivatives cancel those in (10). For $`j>0`$, in the common chart variables,

```math
[R_i]_j=-\frac{[f_i^\tau]_j+l_i^j[f_{i'}^\tau]_j}{1-\lambda_c^j},
 \qquad
 [R_i]_{-j}=\frac{l_{i'}^j[f_{i'}^\tau]_{-j}
                +\lambda_c^j[f_i^\tau]_{-j}}{1-\lambda_c^j}.         \tag{12}
```

All constant terms of $`R_i`$ have disappeared. We work only with germ identities and their specified continuations.

**The regular case $`M\ne\mu`$.** The two large charts exist on any fixed bidisk with product sufficiently small, analytic through $`\tau=0`$ and on the compact interpolation, by [M, Lemma 1] with the one-edge pivots of [T, Lemma 1]. Explicitly use $`[X_i]_1=\xi,\ [Y_i]_0=[X_{i'}]_0`$, eliminate the positive Y and negative X by matching, use (7) instead of the symmetric graph, and impose [M, (10)]. The area fixes $`[W_i]_{-1}=-\eta/M`$, the two pivots are now $`\nu u_i^{\nu-1}\ne0`$ at product zero, and $`l_i/\tau`$ has nonzero limit. The separated limit is exactly (8), with $`\lambda`$ a nonzero multiple of $`\xi`$. At $`\tau=Z=0`$ the A axis fixes $`X=x`$ and the B axis fixes $`Y=x`$. W is affine with nonzero slope on each, and matching has simple pivot $`\nu w_C^{\nu-1}`$. Since $`w_C`$ differs from both limiting regular roots, both outer axis coordinates are nonzero. The simple seam persists and $`\zeta`$ has a simple zero. Compatibility of the large charts on the adjacent steps gives the stationary word as in [M, §4], all inward coordinates shrinking by $`O(\tau)`$. Thus integrating (11), using equality of the measured quantities and then taking $`\tau\to0`$ in (12), proves (9).

### 4. The resonant seam: two outward coordinates

Let $`M=\mu`$. We use a mixed scaling as in [S, §§3–4]. The central calculation alone is not enough: the seam goes **outside** the bidisks of that scaling. We give the extension in detail. Put

```math
\begin{gathered}
   L=(\nu+1)/2,\quad \tau=(\alpha e)^\nu,\qquad
   \xi=\alpha^L V,\quad \eta=-\alpha^L D,\quad
   VD=\epsilon^2,\quad Z=-\alpha^{\nu+1}\epsilon^2,\\
   w_B=(x-My)^{1/\nu}<w_C<0,\qquad
   A_0^*=cxw_B,\quad A_1^*=-Mcyw_B,\quad
   H_*=A_1^*-MA_0^*<0 .
 \end{gathered}                                                       \tag{13}
```

The subscripts 0,1 denote A,B. Use $`d_i=(\nu,L)_i,\ g_i=(1,L)_i,\ w_i^*=(0,w_B)_i`$. First fix $`e>0`$; the two small variables of the charts are V,D. As in [S, (10)], write

```math
\begin{aligned}
 X_i&=x_i+\tau A_i+\alpha^{d_i}\mathcal X_i,&
 Y_i&=x_{i'}+\tau A_{i'}+\alpha^{d_i}\mathcal Y_i,\\
 W_i&=w_i^*+\alpha^{g_i}w_i,& U_i&=-Mw_i^*+\alpha^{g_i}\mathcal U_i,\\
 [\mathcal X_i]_0&=[\mathcal Y_i]_0=0,&[\mathcal X_i]_1&=V,\qquad
                         l_i=e^\nu\alpha^L\Lambda_i.
 \end{aligned}                                                       \tag{14}
```

Here and below mode j means V degree minus D degree; it includes the powers, not just their coefficients. Scalars $`A_i,\Lambda_i`$ are series in VD.

**Inner domains.** For fixed e, (14) holds analytically through $`\alpha=0`$ for V,D in any prescribed bounded disks with sufficiently small product. At $`\alpha=0`$ the w's on A and B respectively are

```math
\begin{aligned}
 w_0&=u+B V+D/M,\quad [w_0^\nu]_0=e^\nu H_*,
                                  \quad [w_0^\nu]_1=-M V,\\
 w_1&=-M V/(\nu w_B^{\nu-1})+D/M .
 \end{aligned}                                                       \tag{15}
```

Also $`A_i=A_i^*,\ \mathcal U_i=-M w_i,\ \Lambda_i=c x_{i'}[V]w_i`$, where the last bracket is the mode-one coefficient after factoring out V. The strictly positive parts of $`w_0^\nu,\nu w_B^{\nu-1}w_1`$ are $`-M\mathcal X_i`$, the negative parts $`\mathcal Y_i`$.

Here is the analytic strengthening of the finite-jet assertion in [S, Lemma 2] being used. On two-variable series use the norm with monomial weights

```math
(1+|j-k|)\,R'^{\,|j-k|}\epsilon_0^{2\min(j,k)}
                         \quad\text{on }V^jD^k ,
```

with $`R'`$ arbitrarily large and $`\epsilon_0`$ sufficiently small. Use the same zero, positive and negative log equations as in [M, (10)], omitting the negative first mode, and the equation
$`[(\partial\mathcal X_i)\mathcal U_i]_0=-VD`$ in its place, with $`\partial=V\partial_V-D\partial_D`$. Precisely these are [S, (12)–(14)]: eliminate

```math
[\mathcal Y_i]_j=\alpha^{d_{i'}-d_i}l_i^j[\mathcal X_{i'}]_j,\qquad
  [\mathcal X_{i'}]_{-j}=\alpha^{d_i-d_{i'}}l_i^j[\mathcal Y_i]_{-j}
        \quad (j\ge1).
```

Divide nonzero log equations for the positive modes of $`Y_i`$ and negative modes of $`X_{i'}`$ by $`\tau\alpha^{g_i}`$ and $`\tau\alpha^{g_{i'}}`$, respectively; divide zero equations by $`\tau`$. The divisions are analytic in norm: $`L+d_{i'}=\nu+g_i,\ L+d_i=\nu+g_{i'}`$, and mode zero of a product of nonzero modes requires both signs. Here X and Y already stay close to their means in norm. The eliminated powers have strictly positive net orders and give geometric operator bounds. In the Y graph equations divide after subtraction by $`\alpha^{d_i}`$, in U by $`\alpha^{g_i}`$, as justified by (4).

At zero the triangular inversion of [S, Lemma 2] is bounded in this norm. In detail, solve for the means from the zero log equations, express $`\mathcal U_i`$ by $`w_i`$, and determine all modes of $`w_i`$ of absolute index at least two. The area equations now give the negative first modes, since the only unknown contributions to the linearization there are $`-MV[\delta w_i]_{-1}`$; the projected differentiated product is bounded by the norm and division by VD is bounded on its image. The two graph pivots for mean and first positive mode have triangular derivative at $`VD=0`$ with diagonal $`\nu u(0)^{\nu-1}`$ on A and $`\nu w_B^{\nu-1}`$ on B. The analytic scalar inverse acts boundedly for small $`\epsilon_0`$. Other modes of $`\mathcal X,\mathcal Y`$ and the two scales now follow linearly, using bounded fixed shifts. This proves the assertion by analytic implicit solution, uniformly on the interpolation. The omitted equation and canonical area follow as in [M, Lemma 1]: the transfer residual E has just mode $`-1`$, and the zero density of $`dY_i\wedge dE`$ forces $`[E\partial Y_i]_0=0`$, hence $`E=0`$ by the nonzero first mode of Y. Cycling makes the density invariant and thus equal to its mean one in $`\xi,\eta`$. By (15) both limiting scales are nonzero at zero product.

**The extensions.** We must reach two separate ends, using the variables

```math
a_0=\alpha D_A,\qquad d=\alpha^L V_B                    \tag{16}
```

in bounded ranges away from zero. These are coordinates on two copies, not on a single chart. The matched-coordinate equations give exactly

```math
\begin{aligned}
 X_A&=x+\tau A_0+
       \alpha^\nu\mathcal X_{0,+}(V_A)+
       \alpha^L\mathcal Y_{1,-}(l_B D_A),\\
 Y_B&=x+\tau A_0+
       \alpha^\nu\mathcal X_{0,+}(l_B V_B)+
       \alpha^L\mathcal Y_{1,-}(D_B).
 \end{aligned}                                                       \tag{17}
```

An argument of a projection specifies the V or D powers, leaving its scalar coefficients at the same product. The four arguments are, in order,

```math
\alpha\epsilon^2/a_0,\quad e^\nu\alpha^{L-1}\Lambda_B a_0,\quad
       e^\nu\Lambda_B d,\quad \alpha^L\epsilon^2/d .
```

Thus these evaluations use only the inner domains, by first taking $`R'`$ large enough (the scales in (15) are fixed independently of the radius).

To complete A keep the nonnegative modes of $`U_A`$ and take its negative modes from those of

```math
\log(X_A/x)/(c\tau)-W_B\circ\mathcal N_B^{-1}.
```

To complete B keep the nonpositive modes of $`W_B`$ and take its positive modes from those of

```math
\log(Y_B/x)/(c\tau)-U_A\circ\mathcal N_B .
```

Only the indicated projection of the transported term is used. This gives actual continuations. For example the logarithm in (17) on A is analytic on a fixed circle in $`a_0`$ enclosing the desired evaluations, for small $`\epsilon^2,\alpha`$; take its strictly positive powers of $`a_0`$ there. The analogous circle on B uses d. Indeed both deviations from x are $`O(\tau)`$ on those circles for fixed e, and on the intermediate annuli extending down to the inner domains the deviations still tend uniformly to zero, by (17). Thus these projections coincide with the original ones by Laurent uniqueness. Division by $`\tau`$ is analytic at $`\alpha=0`$ on the outer circles. Recover the remaining coordinates by the graph in $`(X_A,U_A)`$ or $`(Y_B,W_B)`$; the relevant pivots in (7) are $`\pm M`$. This works on any fixed bounded ranges after reducing $`\alpha`$ and the product bound. The analytic identities for the area and adjacent transfers extend as well: on the incoming side $`l_BD_A`$ is small and on the outgoing side $`l_BV_B`$ is bounded. For fixed small $`\alpha>0`$ take the product sufficiently small that the opposite coordinate of the neighboring point is also inside. The log needed for these steps is just at (17), near x.

At $`\alpha=0`$ the extended values are

```math
\begin{aligned}
 X_A&=Y_B=x,\qquad
 W_A=a_0/M,\qquad
 W_B^{\rm out}=w_B+\frac{\mathcal X_{0,+}(e^\nu\Lambda_B d)}
                                         {c x e^\nu}.               \tag{18}
 \end{aligned}
```

For example in $`X_A`$ the term in $`a_0`$ divided by $`cx\tau`$ tends to $`-a_0`$, by (15) and $`2L-1=\nu`$, while the transported negative W correction tends to zero. In $`Y_B`$ the transported positive U correction also tends to zero, but **all** positive modes of the small-edge action in (18) are needed.

To match, set the two W's equal and impose $`Y_B=-K^\circ_W(X_A,W_A)`$. At zero scale both W's must be $`w_C`$, so $`a_0=Mw_C`$. Use polynomials

```math
(1+w+z/w)^\nu=h_0(z)+T_z(w)+T_z(z/w),\qquad T_z(0)=0 .
```

The equation for d is

```math
\begin{gathered}
 z=\frac{B\epsilon^2}{M u^2},\quad
 \beta_0=\frac{B e^\nu\Lambda_B d}{u},\quad
 T_z(\beta_0)=-r_0 h_0(z),\qquad
 r_0=\frac{w_C-w_B}{(1+M)|w_B|}\in(0,1).
 \end{gathered}                                                       \tag{19}
```

Indeed $`u^\nu h_0=e^\nu H_*`$ and $`H_*=-Mcx(1+M)w_B`$. At $`\epsilon=0`$ there is exactly one real root, $`(1-r_0)^{1/\nu}-1`$, simple and nonzero. So both matching coordinates are analytic and nonzero near the initial point. There $`\zeta=\alpha\epsilon^2/(a_0 e^\nu\Lambda_B d)`$ has a simple zero as a germ in Z at fixed positive $`\alpha,e`$.

For clarity, this match gives the measured word. The step before C is on B with scaled negative coordinate $`l_BD_A=O(\alpha^{L-1})`$; the step after is on A with $`V=l_B V_B`$ bounded, possibly not small. All subsequent inward coordinates shrink by the ordinary factors $`l_i`$; at fixed positive scales, sufficiently many steps separate the two ends. At zero product the short variable after C has

```math
\frac{X-x}{\tau}\longrightarrow A_0^*+cx(w_C-w_B)=cxw_C
```

by (18), and the one before C has limit $`cx(w_B-Mw_C)`$ in the same units by the transfer. The scaled long correction tends to $`-cyM w_B`$, since the A root still tends to zero. Thus the small root divided by $`\alpha e`$ is on the simple real branch of [D, (11)]: its limiting $`\nu`$-th power is the negative long correction minus M times the positive short correction. The other interior points have the central limits. These statements apply for all sufficiently late n and then all sufficiently large m, by the geometric bounds and analytic continuity at product zero. This verifies the stationary boxes required for (10).

### 5. Continuation of the two-end calculation

For fixed $`e>0`$, integrate (11) in $`\theta`$, after the substitutions (13)–(16). Both integrals vanish as germs in $`\epsilon^2`$ at $`\alpha=\tau^{1/\nu}/e`$ along the retained sequence. They are analytic through $`\alpha=0`$. To check this for (12) at the exterior points, evaluate any untransported outward part of $`f_i^\tau`$ as its full value there less the inward and constant parts. For the first transported terms the only large arguments after multiplication are at most the ones in (17). For the geometric correction from $`1/(1-\lambda_c^j)`$, the argument has at least one additional factor $`\lambda_c`$, hence is small. Thus all operations are analytic on a common neighborhood of zero for fixed e. By the identity theorem the two integrals vanish as germs in $`\alpha,\epsilon^2`$.

We continue their **individual Taylor coefficients in $`\alpha`$**, never claiming a fixed physical radius in Z. Here are details of the limit and branch.

1. For the inner charts [S, Lemma 3] gives finite Laurent support at each $`\alpha`$-order with coefficients analytic for $`0<\epsilon\le1`$ and through $`e=0`$ near $`\epsilon=1`$. Indeed the only initial angular inversion is (15), with means and product $`e^\nu H_*,-\epsilon^2`$. The higher orders use the same linearization; the factors $`l_i^j`$ leave only finite modes in each forcing. The branch goes from $`z=0`$ to the largest negative zero $`z_0`$ of $`h_0`$, by [R, (17)–(18), §6] on the negative sector. In particular $`u<0`$ stays nonzero up to the final point. The identifications here can be made with $`V=\epsilon v',D=\epsilon/v'`$ after taking coefficients.
2. Before solving for $`a_0,d`$, (17) and the two projected logs have the same continuation on compact nonzero coordinate ranges. At each order these are finite Laurent calculations. For (17) this follows from step 1 by direct substitution; a power of $`l_B`$ needed on an outward mode has already been combined with its argument. In the A log every selected power of $`a_0`$ uses at least one negative-mode transport, hence a factor $`e^\nu`$. The analogous statement holds on B with a positive transport. This cancels the divisor $`e^\nu`$, and for any outward power of order at least two one such factor remains. Likewise there are no negative $`\alpha`$-powers: the initial factors for the transported terms are $`\alpha^L\alpha^{L-1}`$ and $`\alpha^\nu`$, respectively. Since the logs are expanded about x, only finitely many products are involved at any order. The inversions of (7) and substitutions of $`f_i^\tau=P_0+O(\tau)`$ use polynomial terms at each order, as the unscaled arguments of K approach the fixed cut. The transported terms in (12) are treated as just above. In particular the geometric corrections have order tending to infinity with the number of complete steps. All these assertions are uniform on the compact interpolation.
3. For the matching coordinates the higher coefficients require, in addition, just the root in (19) and its simple-root inversions. All initial pivots are independent of the interpolant. Along any simple branch the coefficients thus continue, also after integration. To justify the choice at the far end, note that for $`z_0<z<0`$ the displayed roots are never zero. One can fix $`e=1`$, increase $`\epsilon`$ to 1, then keep $`\epsilon=1`$ and decrease e to zero. Away from the endpoints z parametrizes the angular ratio, with nonzero derivative on each piece by [R, (18)]. On both pieces the unperturbed coefficients from steps 1–2 continue along the real path and small complex detours. There are finitely many possible multiple-root values for (19), since at zero all complex roots are simple. For each fixed order count, at ordinary points, the complex roots on which the integral identities through that order hold as germs. This count is preserved by continuation past these values along small detours, and is odd initially by conjugation and the unique real root. Thus at ordinary points near the far end some real root carries the identities. By [T, Lemma 2, (14)] the **only** real zero of $`T_{z_0}`$ is zero, and it is simple. Monicity therefore forces that root onto the same small branch for every order. On this branch $`\beta_0/h_0(z)`$ is analytic and nonzero at $`z_0`$. Since $`h_0=e^\nu H_*/u^\nu`$, d in (19) has a finite nonzero limit, and its actual matching derivative in (18) stays nonzero. The other pivot is the one at $`w_C`$. This proves continuation through the endpoint, not just a limiting choice of a vanishing root.

At $`e=0,\epsilon=1`$, [S, (17)] gives exactly (8) in both inner charts, with $`Z=-\alpha^{\nu+1}`$. On A the small-edge W is $`\alpha`$ times (15) at the negative node. The exterior evaluations are the continuations of those same Laurent polynomials. Indeed (17) has only the untransported terms left. For the A and B logs the single surviving outward mode after division is exactly their inner mode $`-1`$ and $`1`$, respectively, evaluated at (16); one sees this also by extracting that coefficient before taking e to zero. The other outward modes vanish by step 2. Thus (7) gives the same values as direct Laurent substitution. There is no need to take an ordinary limit of $`\zeta`$. In (12) all transported nonzero modes at the ends now vanish: the external arguments after one transport on the large sides contain $`e^\nu`$ and here there is **no** log division. The remaining terms of (11) are just (9), independent of the interpolant.

These final formal identities are convergent in $`\alpha`$ near zero. The regular Laurent edge is analytic in Z, the nodal one is homogeneous in $`\alpha`$, and the two exterior evaluations in (16) use the same simple matching at zero scale with the two nonzero limiting coordinates. Equivalently the A side has $`X=x`$ and W affine on the extended axis at zero scale, and the B side has $`Y=x`$ and W affine with nonzero slope. This proves Lemma 1. $`\square`$

### 6. The first surviving degree

Write $`b'=-\sigma/4`$. We use two facts about (8) proved in [R, §§5–6]:

* The sector from $`H>0,\ Z=0`$ continues regularly at all $`H\ge0,\ Z<0`$. At $`H=0`$ one reaches $`u=u_0>0,\ b'<0`$, with $`\sigma_H\ne0`$. Negation gives the negative sector and a **different** node $`u=-u_0`$ at the same Z.
* At any such regular patch, with independent means now called x,y and $`H=y-Mx`$,

```math
G_{xy}=-M\partial_Z(b'G_Z).               \tag{20}
```

This is the one-edge wave identity, requiring no vanishing conditions on G.

We stress precisely what we take from the two-ray argument. Each of $`G_A,G_B`$ is polynomial in Z. For $`M\ne\mu`$ this is [R, Lemma 5]: it uses only their sum in (9), since $`|\mu-M|\ne1-M\mu`$ and both nonzero. For $`M=\mu`$, use [S, (20) and the following paragraph]: the A term is polynomial in $`\alpha`$ and B analytic in $`-\alpha^{\nu+1}`$, so both are polynomial in Z. Neither deduction needs a diagonal identity.

Negate the two means and both W's simultaneously, including $`\lambda`$, henceforth taking **$`x>0,\ y=\mu x`$**. This leaves Z fixed and multiplies (9) by the common sign $`(-1)^N`$; the zero-H choice on A is now the positive node. Use the positive node for the unindexed Taylor expansion in independent means:

```math
G(x,y,Z)=\sum_{j\ge0}(-Z)^{a_j}G_j(x,y),\qquad
                   a_j=\frac{N-\nu j}{\nu+1} .                      \tag{21}
```

Here $`G_j`$ is homogeneous of ordinary degree j, and the negative-node expansion multiplies each term by $`(-1)^{N-j}`$. Formula (21) follows by scaling (8); it holds near zero means at fixed negative Z. By the same scaling as [R, (25)] and polynomiality, if $`a_j\notin\mathbb Z_{\ge0}`$, then

```math
G_j(1,\mu)=G_j(\mu,1)=0.
```

Otherwise $`N-j`$ is even and (9) gives $`G_j(1,\mu)+G_j(\mu,1)=0`$. Indeed scaling the means down at fixed Z corresponds to continuing to large negative Z at fixed means. These are **all** the ray conditions being used.

If G vanishes near this node, $`P_0=0`$. To see this, vary the two means freely in (8); vanishing continues to $`H>0,Z=0`$, where the constant term is $`P_0(x,H^{1/\nu})`$. Otherwise let j be the first nonzero degree. Degree zero cannot survive. Equation (20) makes $`G_j`$ a sum of pure powers. Hence

```math
\begin{gathered}
      j\ge1,\qquad i=a_j\in\mathbb Z_{\ge0},\qquad
              G_j=b_0(y^j-x^j),\quad b_0\ne0,\\
      G_{j+1}=0,\qquad G_{j+2}(x,y)=-G_{j+2}(y,x).                \tag{22}
 \end{gathered}
```

Indeed the next degree also has zero mixed derivative but is not allowed an integer exponent. The degree after it has mixed derivative a constant times $`y^j-x^j`$, so its symmetric part has only pure powers and vanishes at the two rays, since $`\nu+1\ge4`$. The same three terms occur at the other node, as the intervening term vanishes.

It remains to exclude $`i>0`$. The two branches of the seam used for this purpose have substantially different behavior.

### 7. Which joining point can be used?

At fixed means on our positive ray and $`Z<0`$, write $`X_i(w)`$ for X in (8) with $`W=w`$ on the unique **negative** $`\lambda`$ root:

```math
\lambda=\tfrac12(w-u-\sqrt{(w-u)^2-4b'}),\qquad
                       D(w)=X_A(w)-X_B(w).
```

On the initial seam the roots indeed have this sign: the two limiting means of W are on opposite sides of $`w_C=((1-M)x)^{1/\nu}>0`$, with the A one smaller (zero in the resonant case). A uses small $`\lambda`$, B small $`b'/\lambda`$. At $`Z\uparrow0`$, uniformly on bounded w intervals, an edge with means $`x',y'`$ and limiting $`u=H^{1/\nu}`$ gives $`X=x'`$ above u and $`X=(y'-w^\nu)/M`$ below it. This follows by substitution in (8), including the continuous crossover; at $`H=0`$ the coefficients are obtained by scaling the node. Thus for small negative Z there is exactly one positive root of D, simple near $`w_C`$. In checking uniqueness, the two outer differences at the limit are $`-(x-y)/M`$ and $`x-y`$; convergence near $`w_C`$ is differentiable, and the limit at infinity is uniform.

For all $`Z<0`$ the signs at zero and positive infinity remain strict. We give the identities for this check. At fixed w one has

```math
X_{x'}=\frac{-b'}{\lambda^2-b'},\qquad
 X_{y'}=\frac{\lambda^2}{M(\lambda^2-b')},\qquad
 X_Z=\frac1{M(\lambda-b'/\lambda)} .                                \tag{23}
```

Indeed normalize $`\lambda=Bv`$ so $`[v]X=1,\ [v^{-1}]U=Z`$, whence $`B=-Mb'/Z`$. In [T, Lemma 3] the unit bracket gives $`X_Z|_U=-1/\partial U`$ and the two determinants $`X_i\partial U-U_i\partial X`$ at fixed v are $`-Z/v,-Bv`$, respectively. Divide by $`\partial U=-M(\lambda-b'/\lambda)`$.

At $`w=0`$ put $`F(H)=M(X-x')`$ for fixed Z. It depends only on H. On opposite sectors $`F(H)-F(-H)=H`$, by $`\lambda\mapsto-b'/\lambda`$ and (8). Thus F is continuous even at zero with the two node choices. For $`H>0`$, $`F'(H)>1/2`$ by (23), since $`u>0`$ and $`\lambda^2>-b'`$. Since $`H_B>|H_A|`$, this implies

```math
M D(0)<M(x-y)-(H_B-H_A)/2<0.
```

At infinity D tends to $`x-y>0`$. These exclusions at the two ends are uniform on compact intervals of negative Z.

Consequently a positive matching root satisfying **both** equations $`D=0`$ and the second identity of (9) as germs exists at every ordinary negative Z, not necessarily on a single real-analytic path. Indeed the functions are algebraic. Apart from finitely many exceptional values take distinct roots, reducing multiplicities. At a collision in the positive w axis take small conjugation-invariant complex disks around the colliding roots; the square roots defining our two sheets are regular there, as are the angular data. The number of complex branches in the disks carrying the identity as a germ is preserved by a small complex detour. Nonreal branches occur in conjugate pairs. Thus the parity of the number of positive real roots carrying the identity cannot change, and initially it is odd. There is no identically zero fiber by the endpoint signs. By homogeneity we can now fix Z near $`-1`$ and take $`x>0,\ y=\mu x`$ arbitrarily small with this conclusion. At a simple root the identities so obtained hold locally also in Z.

### 8. The same node: $`M\le\mu`$

Here both edges approach the positive node. By (23), uniformly up to positive infinity,

```math
\frac{D(w)}{x-y}\longrightarrow
                \frac{-b'-\lambda^2/M}{\lambda^2-b'} .
```

All quantities on the right are at the common node. Uniformity follows by regularity there and expansion in $`1/w`$ at infinity. The only zero is simple, with

```math
\lambda=-\sqrt{-Mb'},\qquad
          w=u_0+\sqrt{-b'}(M^{-1/2}-M^{1/2})>0 .
```

Thus for small x the matching is uniquely specified and (9) holds on it.

**An identity at matching.** We give details since the two means need not be parallel to the direction defining H. Work locally at this node with independent means x,y. Add $`\theta P_0`$ to the leading potential in (7), thus varying the single edge in (8) to first order. Use a phase p with balanced coefficients, with subscripts now meaning Laurent coefficients in $`e^p`$:

```math
X=x+[X]_+,\quad Y=y+[Y]_-,\qquad U_{<-1}=W_{>1}=0,\qquad
         U_{-1}=W_1=\rho,\qquad X_1=Y_{-1}=Z/\rho .
```

At base $`\rho=-\sqrt{-Mb'}`$ and $`\lambda=\rho e^p`$. The first-order construction is regular by the separated-edge inversion of [M, §5]. Indeed solve the higher modes from the two U,W restrictions, use modes zero and one of the graph for Y together with the area and normalization, then balance; the two scalar pivots are precisely the nonsingular map to $`H,Z`$ from $`u,b'`$. The factors M just replace the coefficient of X in Y by M and that of W in U by $`-M`$. Only finite Laurent series at each variation order are needed.

With $`K_\theta=-MXW-W^{\nu+1}/(\nu+1)+\theta P_0`$ put

```math
\mathcal F=[K_\theta+YW]_0-Z\log(X_1Y_{-1}).
```

As in [M, (18)], using $`d(K_\theta+YW)=U\,dX+W\,dY+P_0\,d\theta`$,

```math
\mathcal F_x=U_0,\quad\mathcal F_y=W_0,\quad
 \rho^2=Z^2 e^{\mathcal F_Z},\qquad \dot{\mathcal F}=G .
```

Here $`U_0`$ means a Laurent coefficient, unrelated to the marking in (1); dots indicate variation at zero. Indeed the extra contributions of nonzero modes before logarithmic subtraction are precisely $`U_{-1}dX_1+W_1dY_{-1}`$.

At each end with means fixed write

```math
U\,dX=Z\,dp+dV+\mathcal R\,d\theta .
```

Such V exists since $`dU\wedge dX=dZ\wedge dp`$ on the slice and the period has been removed; the unit density follows from the opposite mode supports of the representations $`dU\wedge dX=-dW\wedge dY`$ and the first coefficients. Then at zero perturbation

```math
[\mathcal R]_- =0,\qquad [\mathcal R]_+=-R_+,\qquad
                       \partial_Z[\mathcal R]_0=-G_Z/2 .
```

In fact $`U\,dX`$ has no negative modes here, and $`W\,dY`$ has no positive modes. Thus $`[V]_+=[K_\theta+YW]_+`$, giving the first two formulas. For the last use
$`\partial_Z[V]_0=\rho\,\partial_Z X_1`$ and
$`[\mathcal R]_0=\rho\,\partial_\theta X_1-\partial_\theta[V]_0`$, giving $`-\dot\rho/\rho`$.

Pull back both copies to the same perturbed matching at common Z. It is simple for small nonzero x. Subtracting and taking a differential yields

```math
\partial_\theta(p_A-p_B)
     =\partial_Z\{R_{+,A}(C_A)-R_{+,B}(C_B)-G_B\}
                       +\tfrac12\partial_Z(G_A+G_B)=0               \tag{24}
```

by (9). This proof is local at the node, so no continuation of a perturbed physical multiplier or any phase logarithm is required.

**The short flow.** Take $`\gamma=x+y,\ h'=y-x`$ as local variables for the means. In particular $`h'`$ is **not** $`H=y-Mx`$. At fixed $`\gamma,\theta`$, the two representations of $`dU\wedge dX`$ give, as in [M, (24)],

```math
dU\wedge dX=dZ\wedge dp+dh'\wedge dJ_0,\qquad
                   J_0=\rho\cosh p+\mathcal F_\gamma/2 .
```

Indeed the outer modes are $`d(\rho e^{-p})\wedge dx`$ and $`-d(\rho e^p)\wedge dy`$; mode zero is
$`d\mathcal F_x\wedge dx+(d\log\rho-dp)\wedge dZ`$.
The kernel transports a fixed graph point:

```math
dZ/dh'=-(J_0)_p,\qquad dp/dh'=(J_0)_Z .
```

Run from $`h'=-s_0`$ to $`s_0`$ with
$`\gamma=(1+\mu)s_0/(1-\mu)`$, from A to B, where $`s_0>0`$ is small. Prescribe $`Z(-s_0)=Z(s_0)=Z_*`$ near $`-1`$. Our matching is the solution near $`p=0`$. Indeed both endpoints tend there by the negative root just found, and the endpoint difference of Z divided by $`2s_0`$ has limiting equation $`-\rho\sinh p=0`$, a simple pivot. The local inverses also ensure that the short flow preserves exactly the point specified by the matching.

The stationary value of $`\int(J_0+p\,dZ/dh')\,dh'`$ has endpoint derivative $`p_B-p_A`$ in $`Z_*`$. Its variation at fixed ends is the integral of $`\dot J_0`$ on the unperturbed solution. By (24),

```math
\partial_{Z_*}\int_{-s_0}^{s_0}
                  (\rho\cosh p\,G_Z+G_\gamma)\,dh'=0 .             \tag{25}
```

The factor $`1/2`$ common to both variation terms was removed.

Use a star for evaluation at zero means, zero phase and $`Z_*`$. Uniformly over the short interval,

```math
\begin{aligned}
 p&=(J_0)_{Z,*}h'+O(s_0^2),\\
 Z-Z_*&=\tfrac12\rho_*(J_0)_{Z,*}(s_0^2-h'^2)+O(s_0^3).
 \end{aligned}
```

The first constant of integration to order one is zero by the equal Z endpoints. The expansions are analytic including dependence on $`Z_*`$. The displayed Z correction is even. By (22), through integrated order $`j+2`$ the $`G_\gamma`$ terms are odd in $`h'`$, as is the leading $`G_Z`$ with constant multiplier and also its product with the linear term in $`\gamma`$ of $`\rho`$. Thus the only contribution before the outer derivative at that order is

```math
\rho_{h',*}\,\partial_{Z_*}\big\{b_0(-Z_*)^i\big\}
                     \int_{-s_0}^{s_0} h'(y^j-x^j)\,dh' .
```

The integral is strictly positive of order $`s_0^{j+2}`$. Since $`H_{h'}=(1+M)/2`$, (21)'s node is regular with $`\rho_{h',*}\ne0`$, a constant times $`(-Z_*)^{(1-\nu)/(\nu+1)}`$. If $`i\ge1`$ the product has exponent $`i-1+(1-\nu)/(\nu+1)\ne0`$, contrary to (25). This proves $`i=0`$ on the same-node side.

### 9. Opposite nodes: $`M>\mu`$

Now A approaches the negative node and B the positive. We first show that any positive matching root escapes to infinity. At zero means the two X evaluations are zero at $`Z=0`$ for $`w>0`$. At any fixed negative Z they are obtained by integrating the last formula of (23) from zero on the respective nodes:

```math
X_Z(w)=-\frac1{M\sqrt{(w-u)^2-4b'}} .
```

The negative-node integrand is strictly larger for every positive w; the integration has negative orientation. Thus the limiting D is strictly negative for positive w. At $`w=0`$ its derivative is strictly negative too: differentiate the integral, using $`u=\pm\mathrm{const}\,(-Z)^{1/(\nu+1)}`$ and $`-b'=\mathrm{const}\,(-Z)^{2/(\nu+1)}`$. The derivative is dominated near zero product by $`O((-Z)^{-2/(\nu+1)})`$. Along with $`D(0)<0`$ at positive x this excludes also roots tending to zero. Hence $`w\to+\infty`$ as asserted.

Take $`Z=-1`$ and positive matching roots carrying (9), with $`x\to0,\ y=\mu x`$. At the common target $`\chi=X_A(w)=X_B(w)`$, the two $`\lambda`$'s are now small. Normalize as in (23) and write

```math
\begin{gathered}
    W=u+Bv+C/v,\qquad C=-Z/M,\quad
    X=x'+v+A_2 v^2+\cdots,\qquad
             A_2\big|_{x'=y'=0}=\frac{M u}{(\nu+2)Z}.              \tag{26}
 \end{gathered}
```

The last formula follows by the Laurent logarithmic derivative of $`W^\nu`$, [T, (19) and its proof]. Denote the two node values of $`A_2`$ by $`A_{2,A},A_{2,B}`$ and their nonzero difference by $`\Delta A_2`$. Then

```math
x,y=O(\chi^2),\qquad \chi\sim C/w,\qquad
        x-y=(\nu+1)\Delta A_2\,\chi^2+O(\chi^3).                   \tag{27}
```

Indeed $`v=C/w+u C/w^2+O(w^{-3})`$ on both patches, so matching first gives $`x-y=O(w^{-2})`$; use $`u_A-u_B=-(\nu+2)C\Delta A_2`$ at the nodes for the coefficient.

Use $`R(\chi;x',y',Z)=R_+(v)`$ with $`X(v)=\chi`$, a regular inverse near zero. With target held fixed, [T, Lemma 3] gives

```math
R_{x'}=(Z/v)R_Z-G_{x'},\qquad R_{y'}=Bv(R_Z+G_Z),\qquad
                         R(\chi;\chi,y',Z)=0 .                      \tag{28}
```

This local identity works on either patch by the same unit-bracket calculation. For clarity, projection of
$`\partial_i f=E_i\partial f-F_i f_Z`$, with
$`E_i=X_iU_Z-U_iX_Z,\ F_i=X_i\partial U-U_i\partial X`$,
loses $`G_{x'}`$ in the first equation and gains $`BvG_Z`$ in the second. The $`E_i`$ terms cancel on keeping X fixed.

Expand in total ordinary degrees of $`\chi,x',y'`$, each degree l carrying $`(-Z)^{a_l}`$ by scaling. Through $`j-1`$ all terms vanish, and at $`Z=-1`$ degrees j and $`j+1`$ are functions of $`\chi,s=x'`$ alone satisfying

```math
\begin{aligned}
 R_j(\chi;s)&=-b_0j(\chi-s)^{-i}
                   \int_s^\chi(\chi-v')^i(v')^{j-1}\,dv',\\
 \partial_s R_{j+1}
     &=\frac{a_{j+1}}{\chi-s}R_{j+1}+i A_2 R_j .
 \end{aligned}                                                       \tag{29}
```

In the second line use the respective node coefficient, with zero boundary value at $`s=\chi`$. To see the induction, the y equation at degree $`l-1`$ uses only degrees through $`l-2`$, since v starts at degree one. In the x equation use $`1/v=1/(\chi-x')+A_2+O(|\chi|+|x'|+|y'|)`$. The homogeneous equation at each previous degree has only the zero analytic solution vanishing at $`s=\chi`$, since $`a_l>0`$. The same integration applies at $`j+1`$ since $`a_{j+1}>-1`$. We assume $`i\ge1`$ toward a contradiction.

By (9) we have

```math
R_A(\chi;x,y,-1)-R_B(\chi;y,x,-1)-G_B=0 .
```

In the difference of the j terms the first contribution by (27) is

```math
(x-y)\big(i R_j(\chi;0)/\chi+b_0\,\mathbf 1_{\{j=1\}}\big).
```

The indicator term cancels the only possible contribution of $`G_B`$ at order $`j+1`$. At that order take $`s=0`$ in the second line of (29). Integration with factor $`(\chi-s)^{a_{j+1}}`$ now gives the total residual

```math
i\Delta A_2\,\chi R_j(\chi;0)
 \left[
  (\nu+1)-\int_0^1 (1-s)^{-\nu/(\nu+1)}
       \frac{\int_s^1(1-v')^i(v')^{j-1}\,dv'}
            {\int_0^1(1-v')^i(v')^{j-1}\,dv'}\,ds
 \right]+O(\chi^{j+2}).                                              \tag{30}
```

The bracket is strictly positive: omitting the ratio gives integral $`\nu+1`$, and that ratio is strictly less than one in the interior. Also $`R_j(\chi;0)`$ is a nonzero constant times $`\chi^j`$. This is the contradiction, proving $`i=0`$ on the opposite-node side as well.

### 10. Returning to the table

Now $`N=\nu j,\ j\ge2`$. The polynomial $`b_0\{(MX+W^\nu)^j-X^j\}`$ has exactly the constant term $`b_0(y^j-x^j)`$ in (8), since Y has no positive modes and X no negative modes. It also satisfies the second equation of (9): its positive part at each endpoint is $`-b_0(\chi^j-x_i^j)`$ with the same $`\chi`$. Subtract it. If the new constant term has a first nonzero degree it would have to be later than j and yet have $`a_l\in\mathbb Z_{\ge0}`$, impossible. Vanishing of the whole constant term implies vanishing of the remaining polynomial by §6. So every first discrepancy is just the displayed gauge.

For completeness, a gauge generated by the derivative of $`B_0(I)`$ adds $`B_0(I)-B_0(J)`$ to S. For $`B_0(I)=b I^j`$ its change to K starts precisely with $`b\{X^j-(MX+W^\nu)^j\}`$ in the scaled degree N. This follows at fixed $`I,s`$ by stationarity in J, or directly by changing the log origin by $`O(J^{j-1})`$ in the nonsingular graph, as in [R, §8]. Finite gauge changes preserve the observations. Induction gives equality up to a formal gauge. On the regular ray $`I=-r_0^\nu,\ J=-r_0^\nu`$, regular since $`M<1`$, the difference of the projected $`S_1`$'s is analytic in $`r_0`$ by the simple scaled root. It has the formal gauge derivative as its full series evaluated at $`-r_0^\nu`$, since matching to arbitrarily high weight matches projected derivatives to arbitrarily high order. This gives convergence. The actual K germs then coincide. The common q-return and matching finite excursion give the claimed conjugacy by transport along phases and both tails as in [R, §8], with the anti-symplectic switch if one comparison was reversed. $`\square`$
