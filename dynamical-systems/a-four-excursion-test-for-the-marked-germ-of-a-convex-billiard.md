# A four-excursion test for the marked germ of a convex billiard
## The equal-slope case, a Laurent action and a Legendre obstruction

*Research draft. Not externally refereed or formally verified.*

> **导读**　光知道每个绕数下最长内接多边形的周长，能否认出一条双曲周期轨，以及从它出发又回到它的优选连接附近，碰撞映射究竟是什么？这里假定这两条轨道在各自的极值问题里唯一。不假定连接横截，也不假定周期点正规形有非线性项。我们只要三族数据，每族只需在两层指标中各取任意无界子列。恢复的是沿轨道集的解析辛动力学，允许整体时间反转。没有据此认出整张球桌。
>
> 前面的两族检验只余一种例外：周期点恰能线性化，连接相切，两侧对数斜率的绝对值相同。此时多加的一族让轨道远行四次，其中两次必须同时穿过退化方向。单看真实轨道上的小量，两个方向都趋于零；看中央周期轨的正规形，却能把这两个方向一起搬到一个代数曲面的不同角度。我们在赤道读二阶变分，再用全部节点排掉共振。最后一个多项式障碍用勒让德方程的首个正零点和一小段有限域验算来排除。

### 1. Three families

Let a bounded strictly convex planar billiard have a regular real analytic boundary, with a positive parameter of period one. Use $`L_{P,Q}`$ for the **maximum** perimeter of a Q-step inscribed polygon with winding P, increments in $`[0,1]`$, and $`\beta(P/Q)=-L_{P,Q}/Q`$ with its continuous convex extension.

Fix a reduced $`v=p/q\in(0,1)`$. Suppose that at v the maximizing orbit is unique up to cyclic shift and hyperbolic. Suppose also that the increasing minimizing connection is unique modulo time and lift. More precisely, write the increasing lifts of the maximizing sites as $`a_j,\ a_{j+q}=a_j+1`$, one collision advancing p indices. The connection minimizes the sum of the negative lengths with $`q\beta(v)`$ subtracted per block of q steps, subject to

```math
 z_{iq+j}-ip\longrightarrow
 \begin{cases}
 a_{jp} & (i\to-\infty),\\
 a_{1+jp} & (i\to+\infty)
 \end{cases}
 \qquad (0\le j<q).
```

Use the normalization and equivalence of [T, §2] below, in particular shifting by q steps with the corresponding lift. No uniqueness is required of other connecting trajectories.

Take $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. For each row of the following table use any unbounded set of positive integers n:

```math
 \begin{array}{c|c|c}
       d&A&(P,Q)\\\hline
       1&n&(pA+h,qA+b)\\
       2&2n+1&(pA+2h,qA+2b)\\
       4&4n+1&(pA+4h,qA+4b).
 \end{array}                                                        \tag{1}
```

These centers are reduced by unimodularity. At each retained center take $`0<B<Q,\ PB\equiv-1\bmod Q,\ H'=(1+PB)/Q`$, and any unbounded set of positive integers m. The observations are only

```math
                              L_{mP+H',mQ+B}.                        \tag{2}
```

**Theorem 1.** Under the two uniqueness hypotheses and hyperbolicity above, (2) determines the analytic symplectic dynamics as a germ along the compact union of the periodic orbit and the whole connecting orbit, up to overall reversal. In comparing tables, differences $`O_{d,n,C}(e^{-Cm})`$ for every $`C>0`$ suffice; uniformity in n is not required.

This means that between neighborhoods there is an analytic symplectic conjugacy of the collision maps taking the marked invariant sets to one another, or an analytic anti-symplectic such conjugacy to the inverse map. The assertion is not global shape rigidity. We impose neither transversality nor a nonvanishing nonlinear coefficient in a normal form.

**Dependencies.** The proof uses companion results and is not a new proof of the preliminary inverse statements:

* [F, *A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1, at the centers;
* [C, *Recovering a whole chain of saddle connections from maximal marked lengths*](recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md), §2 on localization, and [T, *An inverse test at a tangent billiard connection*](an-inverse-test-at-a-tangent-billiard-connection.md), §§2–4 on the graph and action;
* [D, *A double Farey test for analytic billiards, even at a linear saddle*](a-double-farey-test-for-analytic-billiards-even-at-a-linear-saddle.md), §5 on the zero-mode variation;
* [R, *Two regular rays at a tangent billiard connection*](two-regular-rays-at-a-tangent-billiard-connection.md), §§3–4, 6 and 8; [B, *Passing through a resonant ray of a billiard connection*](passing-through-a-resonant-ray-of-a-billiard-connection.md), Theorem 1 and §§2–5.

By [B, Theorem 1], the first two rows detect the only case still to be treated and give the conclusion otherwise. In that remaining case the q-return is exactly linearizable and the connection tangent, with equal absolute logarithmic slopes. We make no assertion that an exactly linearizable saddle occurs. For comparison with other spectral results including work announced by Kaloshin, Leguil and Zhang see [T, §1]; we have not compared with a full original manuscript of that announcement. No priority assertion is made.

### 2. A graph on which reversal is linear

At the saddle use canonical coordinates with return $`(\xi_0,\eta_0)\mapsto(\mu\xi_0,\eta_0/\mu)`$, $`0<\mu<1`$, symplectic form $`d\xi_0\wedge d\eta_0`$. Use the same sufficiently large integer R to cut the connection at $`-Rq,Rq+b`$ on both tables. Its excursion graph is

```math
     (I/w_0,w_0)\mapsto(u_0,J/u_0),\qquad
     r=\log w_0,\quad s=\log(-u_0),\quad dS=r\,dI+s\,dJ .
```

Here $`w_0>0,\ u_0<0,\ S=0`$ at the connection. Choose a constant gauge so that both limiting logs equal $`r_*`$. Put

```math
   k=n-2R,\qquad t=\mu^k,\qquad a=-e^{2r_*}.
```

In the remaining case of [B], with $`M=1`$, one has on the graph

```math
  J=I+D_0(s-r_*)^\nu+O(I^2+|I(s-r_*)|+|s-r_*|^{\nu+1}),
  \qquad
  r-r_* =-(s-r_*)+O(|I|+|s-r_*|^2),                                \tag{3}
```

with odd $`\nu\ge3`$, $`D_0>0`$. By [B, (3)] the quantities $`\mu,a,\nu,c=D_0^{-1/\nu}`$ agree for the two tables, using the second row for c. These choices use only the recovered lengths at the centers, which follow from (2) by continuity.

Define

```math
    L=I+J,\quad \omega=(s-r)/2,\qquad
    \mathcal D=S-r_* L-\omega(J-I).
```

Then $`L,\omega`$ are analytic coordinates, by (3) and the regularity in $`I,s`$, and

```math
       \mathcal D_L=(r+s)/2-r_*,\qquad \mathcal D_\omega=I-J .
```

By (3) its weighted expansion for weights $`\nu,1`$ begins with

```math
        \mathcal D=-D_0\omega^{\nu+1}/(\nu+1)
                  +\text{terms of weight greater than }\nu+1 .      \tag{4}
```

Indeed $`\omega=(s-r_*)+O(I+|s-r_*|^2)`$, and on $`\omega=0`$ the primitive is $`O(L^2)`$. Reversal transposes I,J and r,s, as in [R, §2]. It simply negates $`\omega`$.

Use

```math
 \begin{gathered}
   \tau=t^{1/\nu},\quad I=tX,\quad J=tY,\quad L=t\Gamma,\quad
   \omega=c\tau w,\quad r-r_*=c\tau U,\quad s-r_*=c\tau W,\\
    D(\Gamma,w)=\frac{\mathcal D(t\Gamma,c\tau w)}{ct\tau},
    \quad D^0=-w^{\nu+1}/(\nu+1),\qquad D=D^0+O(\tau),\\
    X+Y=\Gamma,\quad X-Y=D_w,\qquad
                  U=D_\Gamma-w,\quad W=D_\Gamma+w.
 \end{gathered}                                                      \tag{5}
```

The scaled graph is analytic in $`\tau,X,W`$ on bounded sets near the limit: at $`\tau=0`$ one solves first $`w=W`$ then $`\Gamma=2X+W^\nu`$. In particular its **deformations** below are taken in these nonsingular coordinates, never by varying a singular graph over $`X,Y`$.

There is a residual gauge, given by the derivative of a single-variable primitive $`B_0(I)`$ with order at least two. At fixed $`L,\omega`$, the infinitesimal change of $`\mathcal D`$ is $`B_0(I)-B_0(J)`$, because on the moving graph the changes of $`\omega`$ and of the actions cancel in the Legendre transform, or by differentiating its definition using [R, §8]. For $`B_0=b'I^j,\ j\ge2`$, its first effect is at weight $`\nu j`$, with polynomial in the scaled variables proportional to

```math
                  b'\big\{(\Gamma-w^\nu)^j-(\Gamma+w^\nu)^j\big\}.
```

This statement about the leading term integrates to a finite gauge since (3) is unchanged in its leading coefficients. Thus we may remove the coefficient of $`\Gamma^{j-1}w^\nu`$ at each such weight. This normalization respects reversal. No convergence of the infinite normalization is assumed: we may always make finitely many of these analytic changes.

### 3. Two neighboring small edges

We will use only $`d=2,4`$ from here on. Let $`x_i=a`$ for $`0\le i<d-1`$, $`x_{d-1}=\mu a`$, indexed cyclically. The waits are k local q-returns before every excursion except $`k+1`$ before the last. The action at closure, with $`Y_i=X_{i+1}`$, is

```math
  D_d=-L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q
     =\sum_{i=0}^{d-1}\{t X_i(\log(-tX_i)-1)
                      +k_i t X_i(-\log\mu)-S_i\},                   \tag{6}
```

where $`S_i`$ is S on the graph, $`k_i`$ the wait before edge i. The transfer equations, also off the closed point, are those of [B, (8)]:

```math
           Y_i=X_{i+1},\qquad
           \log(Y_i/x_{i+1})=c\tau(W_i+U_{i+1}).
                                                                         \tag{7}
```

These relations hold across each transfer. We verify the waits, uniqueness and hyperbolicity before using a central normal form.

For $`d=2`$ this is [T, §§3–4]. For $`d=4`$ the crossing argument of [C, §2] gives four excursions with waits tending to infinity and sum $`4k+1`$; this localization needs uniqueness of the connection, not transversality. Formula (6) with the actual waits then follows by the same primitive telescope as [T, (8)]; its leading form is $`-a\sum_i\mu^{k_i}(1+o(1))`$. In fact $`I_i\sim a\mu^{k_i}`$ by log matching and on each edge $`|s_i-r_*|^\nu=O(|I_i|+|I_{i+1}|)`$, by (3). The balanced waits, once a competitor with them is constructed, are therefore forced up to rotation by strict convexity of the exponential on the integers: unbounded deviations cost an unbounded leading ratio, and bounded nonoptimal deviations cost a fixed gap. The cyclic word is unique because there is just one longer wait.

Write

```math
 W_i^*=(x_{i+1}-x_i)^{1/\nu},\quad A_i^*=c x_i(W_{i-1}^*-W_i^*),
 \quad \delta=\tau^{1/\nu}.
```

On approaching solutions with these waits, by (3), (5), (7),

```math
             W_i\to W_i^*,\qquad X_i=x_i+\tau(A_i^*+o(1)).
```

For $`d=4`$ the four $`W_i^*`$ in order are $`0,0,w_*,-w_*`$, $`w_*=(a(\mu-1))^{1/\nu}>0`$. Thus on the two small edges, 0 and 1,

```math
       W_i/\delta\longrightarrow (H_i^*)^{1/\nu},\qquad
       H_i^*=A_{i+1}^*-A_i^*,\qquad
       H_0^*=ac w_*=-H_1^*\ne0 .                                   \tag{8}
```

Indeed the error in $`Y-X-W^\nu`$ is $`O(\tau W^{\nu+1}+\tau XW+tX^2)`$. Substitute $`X_i=x_i+\tau A_i`$ and $`W_i=\delta\widetilde W_i`$ on the two small edges. Divide their graph differences by $`\tau`$, and all the log equations by $`\tau`$. The limiting equations solve for the two regular W's, the A's, and the two new roots in that order with invertible diagonal. This gives the desired competitor and uniqueness over the balanced waits. The two small roots are simple because their first corrections (8) are nonzero and opposite, not because the original projection was regular.

At positive small t all projections along this closing orbit are regular. Writing $`m_i=t S_{12,i}`$ one has

```math
            m_i\sim-\frac{c\tau}{\nu W_i^{\nu-1}},\qquad
                         t\|\nabla^2 S_i\|=O(|m_i|)=o(1).
```

The small stable and reverse unstable slopes are obtained by the contraction calculation in [B, Lemma 2], unchanged in any fixed cyclic length. In particular the forward slopes are asymptotic to $`x_{i+1}m_i`$, positive with product tending to zero; hence the centers are hyperbolic. All these local conclusions persist uniformly over compact affine interpolations of the two $`\mathcal D`$'s and their reversals with common leading term (4), in the sense of local graphs and stationary actions. No interpolating table is needed.

By [F, Theorem 1], (2) now gives the exponent function $`\phi_d`$ of each sufficiently late central return, as a germ in its symplectic action. At physical t we can compare, as series in Z,

```math
             \mathcal W_d=D_d+\int_0^{ct\tau Z}\phi_d(s')\,ds'.
                                                                         \tag{9}
```

The two cyclic words equal their reversals up to a shift. Thus (9) is invariant under the simultaneous reversal of all graphs, including along interpolations, as in [D, §5].

### 4. A coefficient limit, also for the first derivatives of charts

For clarity we give the modifications of [B, Lemmas 2 and 3]. Both changes matter: there are consecutive small edges, and the method must survive a differentiation that can cost a **negative** power of the scaling variable. At no point do we assert a uniform analytic radius in the area of the return.

Write $`v'`$ for a Laurent variable, $`[\,]_j`$ for a coefficient, $`[\,]_\pm`$ for strictly positive and negative parts retaining their powers, $`{\rm ct}=[\,]_0`$, and $`\partial=v'\partial_{v'}`$. Set

```math
 \delta=\alpha e,\quad Z=-\alpha^{\nu+1}\epsilon^2,\qquad
 \xi=\alpha^{(\nu+1)/2}\epsilon v',\quad
 \eta=-\alpha^{(\nu+1)/2}\epsilon/v'.
```

First fix $`e>0`$ and use jets in $`\epsilon`$, with the area form $`ct\tau\,d\xi\wedge d\eta`$ in normal coordinates. Put $`(d_i,f_i)=(\nu,1)`$ on a small edge, $`((\nu+1)/2,(\nu+1)/2)`$ elsewhere. In (7) substitution at the next phase uses $`v'\mapsto l_i v'`$, not identity. Use the charts

```math
\begin{aligned}
 X_i&=x_i+\tau A_i+\alpha^{d_i}\mathcal X_i,&
 Y_i&=x_{i+1}+\tau A_{i+1}+\alpha^{d_i}\mathcal Y_i,\\
 W_i&=W_i^*+\alpha^{f_i}w_i,&
 U_i&=-W_i^*+\alpha^{f_i}\mathcal U_i,\\
 {\rm ct}\,\mathcal X_i&={\rm ct}\,\mathcal Y_i=0,&
 [\mathcal X_i]_1&=\epsilon,\\
 r_i'&=f_i+f_{i+1}-1,& l_i&=e^\nu\alpha^{r_i'}\Lambda_i .
\end{aligned}                                                       \tag{10}
```

As in [B, (10)], $`l_i`$ are the separate factors of the stable multiplier function with product $`\exp(-\phi_d(ct\tau Z))`$. The first mode of X sets the gauge. Mode j has the parity and minimal order of $`\epsilon^{|j|}`$; the A's and $`\Lambda`$'s are scalar series in $`\epsilon^2`$.

**Lemma 2.** At each finite jet in $`\epsilon`$, (10) has coefficients analytic through $`\alpha=0`$, uniformly over the interpolations in §3. The same holds with at most a pole of order $`\nu`$ for the first derivatives in an auxiliary direction of the **scaled** D in (5) of the form

```math
                        Q(\Gamma,w)+O(\tau),                         \tag{11}
```

where Q is a polynomial and the higher terms are analytic with polynomial coefficients at each order in $`\tau`$, as obtained by scaling a physical Taylor series. Only differentiation at auxiliary parameter zero is meant.

At each fixed Laurent order in $`\alpha`$ these coefficients sum near $`\epsilon=0`$ to functions with finite Laurent support in $`v'`$. Continue these in $`\epsilon`$ to 1, and then in e to zero. When there are small edges, the last continuation can be made to **each** of the following nodal angles simultaneously on the pair, with opposite signs:

```math
\begin{gathered}
 w'=u+Bv'+C/v',\quad b'=BC,\qquad
 H={\rm ct}\,(w')^\nu,\qquad Z'=C[(w')^\nu]_1,\\
             H=0,\quad Z'=-1,\quad C=1.                             \tag{12}
\end{gathered}
```

By an angle we mean a ratio $`(u,b')`$ up to $`(u,b')\mapsto(\lambda u,\lambda^2 b')`$ with $`\lambda\ne0`$. On one edge the pair is $`(u,b')`$, on the other $`(-u,b')`$. Complex continuation is allowed.

**Proof.** Use [B, (12)–(14)] verbatim with (10). Explicitly, for $`j\ge1`$ eliminate

```math
 [\mathcal Y_i]_j=\alpha^{d_{i+1}-d_i}l_i^j[\mathcal X_{i+1}]_j,\qquad
 [\mathcal X_{i+1}]_{-j}=\alpha^{d_i-d_{i+1}}l_i^j[\mathcal Y_i]_{-j}.
```

The two net powers at $`j=1`$ are $`2f_i-1`$ and $`2f_{i+1}-1`$, both positive, even on the common transfer of the two small edges. In the log equation take zero mode divided by $`\tau`$, positive modes $`j\ge1`$ in the current chart divided by $`\tau\alpha^{f_i}`$, and negative modes $`-j,\ j\ge2`$ in the next chart divided by $`\tau\alpha^{f_{i+1}}`$. Use the area identity

```math
                   {\rm ct}\,(\partial\mathcal X_i)\mathcal U_i
                         =-\epsilon^2
```

instead of the missing equations. These divisions are analytic by

```math
             r_i'+d_{i+1}=\nu+f_i,\qquad
             r_i'+d_i=\nu+f_{i+1}.
```

Indeed any positive mode in $`Y_i`$ carries $`\tau\alpha^{f_i}`$; for a positive total mode at least two one gets another factor $`e^\nu`$ and another positive power of $`\alpha`$, from either a higher mode or two positive modes. The same applies in reverse. Mode zero can only use nonconstant terms by using both signs. The neighboring terms multiplied by $`l_i^j`$ on the right of the log equation also have positive net powers and a factor $`e^\nu`$.

Use the graph in $`X,W`$ as in (5) and §3; subtract constants and divide its Y and U equations by $`\alpha^{d_i},\alpha^{f_i}`$. They are analytic. At $`\alpha=0`$ one gets $`\mathcal X_i`$ strictly positive in modes, $`\mathcal Y_i`$ strictly negative,

```math
\begin{gathered}
 A_i=A_i^*,\quad \mathcal U_i=-w_i,\qquad
 [w_i]_j=0\ (|j|\ge2),\quad [w_i]_{-1}=\epsilon,\qquad
 c[w_i]_1=\epsilon\Lambda_i/x_{i+1},\\
 \mathcal Y_i-\mathcal X_i=
 \begin{cases}
         w_i^\nu-e^\nu H_i^*&\text{small},\\
         \nu(W_i^*)^{\nu-1}w_i &\text{regular}.
 \end{cases}                                                        \tag{13}
\end{gathered}
```

In the second line the mean and first positive mode determine the mean and first positive mode of $`w_i`$, with simple pivots: on the small edges the mean starts at $`e(H_i^*)^{1/\nu}\ne0`$. In truncation at degree l in $`\epsilon`$ use $`\epsilon\Lambda_i`$ to degree l and area through degree $`l+1`$, as in [B, Lemma 2]. The high modes, area, two pivots and remaining action modes then give an invertible triangular system. For the actual chart, constants were checked in §3 and the linear stable slope is

```math
                     \alpha^{d_{i+1}-d_i}l_i(0)
                     \sim x_{i+1}m_i .
```

This gives exactly (13) at degree one; the reverse column follows from area and the reverse small slope of §3. The analytic implicit function theorem at each finite jet now applies as in [B].

An auxiliary differentiation changes explicitly **only** the graph equations. The unscaled right sides of those equations (before division by the powers of $`\alpha`$) differentiate analytically by (5). Their divisions therefore cost at most $`\alpha^{-\nu}`$; no division by e occurs. Inverting the same linearized system, or multiplying the unknown derivatives first by $`\alpha^\nu`$, proves the pole assertion.

For the continuation, first take any fixed order in $`\alpha`$, using (13) at order zero for undifferentiated variables. Inhomogeneous terms at each later order have finite Laurent support: the eliminated modes have growing powers $`j r_i'`$, the action deviations in (10) have positive orders, and the undivided graph expansions have polynomial coefficients at each order. The newly solved system is the linearization of (13), including the forced area equation: the new high w modes are read first, then the $`-1`$ coefficient with pivot $`-\epsilon`$, then zero and one from the Y equation. Thus the new support is finite. The same procedure works for the derivatives multiplied by $`\alpha^\nu`$, solving after the undifferentiated system. As in [B, Lemma 3], the explicit divisions by $`\epsilon`$ could give only poles at zero, removable by uniqueness over Laurent series and the formal solution just proved.

On each small edge the two pivots at nonzero $`\epsilon`$ use (12) with

```math
              (H,Z',C)=(e^\nu H_i^*,-\epsilon^2,\epsilon).
```

They are nonsingular along $`0<\epsilon\le1`$ by [B, §4], with sign changed for the other edge. The regular pivots are constant. To see why **all** angles can be used, at $`\epsilon=1`$ write $`z=b'/u^2,\ H=u^\nu h(z),\ Z'=u^{\nu+1}g(z)`$, with

```math
 h(z)=\sum_j\frac{\nu!}{j!^2(\nu-2j)!}z^j,\qquad
 g(z)=\sum_{j\ge1}\frac{\nu!}{(j-1)!j!(\nu+1-2j)!}z^j,
```

the sums stopping before a negative factorial. Take a path in the complex z-sphere starting at the regular point reached, or a nearby such point. Continue $`u^{\nu+1}=-1/g(z)`$ and $`e^\nu=u^\nu h(z)/H_i^*`$. Avoid the finite exceptional set of zeros and poles and singular pivots before the endpoint; the determinant is nonzero at the start and scales homogeneously. The other small edge uses $`-u`$ and the same $`b'`$, so it needs no additional choice of e. At every zero of h and at infinity, $`H=0`$ and the endpoint is regular in $`u,b'`$ at fixed $`Z'=-1`$. Indeed

```math
 {\cal L}_j(u,b')={\rm ct}\,(w')^j
 = (u^2-4b')^{j/2}P_j\big(u/\sqrt{u^2-4b'}\big),\qquad
             2Z'={\cal L}_{\nu+1}-uH                               \tag{14}
```

by the Legendre generating function. The H zeros are simple in angle and have nonvanishing $`Z'`$ by the Legendre recurrence; the direction $`u^2=4b'`$ is not an H zero. At infinity $`u\to0,\ b'`$ tends to a nonzero value, since $`g`$ has degree $`(\nu+1)/2`$. Thus near each endpoint we may use e itself, with $`\epsilon=1`$, by nonsingularity. All these continuations at fixed order use pivots independent of the interpolation, so integration on compact interpolation boxes commutes with the operations. $`\square`$

### 5. The single-edge action

At the endpoint $`\epsilon=1,e=0`$, the equations for each edge separate. In the **scaled** variables of (5), write $`x=x_i,\ y=x_{i+1}`$. The resulting equations, with $`Z=-\alpha^{\nu+1}`$, are

```math
\begin{gathered}
 X=x+[X]_+,\qquad Y=y+[Y]_-,\qquad
 [U]_j=0\ (j\le-2),\quad [W]_j=0\ (j\ge2),\\
               X_1 U_{-1}=Y_{-1}W_1=Z,                             \tag{15}
\end{gathered}
```

where subscripts on Laurent functions now mean coefficients. They hold also to first order in the scaled deformation (11), with only Q left in that direction. Indeed (10) loses every term carrying e to a positive power, even with finite poles in $`\alpha`$, and the higher log modes disappear as in the proof of Lemma 2. The first area equation gives $`X_1U_{-1}=Z`$; the second follows from exactness,
$`{\rm ct}((\partial X)U+(\partial Y)W)=0`$.
The undifferentiated graph uses $`D^0`$ and gives

```math
\begin{gathered}
  U=-W,\quad w=W=u+Bv'+C/v',\quad b'=BC,\\
  X=x-[W^\nu]_+,\quad Y=y+[W^\nu]_-,\qquad
  H=y-x={\cal L}_\nu,\quad Z=C[W^\nu]_1 .
\end{gathered}                                                       \tag{16}
```

On small edges the triple $`u,B,C`$ is exactly $`\alpha`$ times the triple in (12), by uniqueness after rescaling. Regular edges use the branch at $`Z=0,\ u=H^{1/\nu}\ne0,\ b'=0`$.

Hereafter take x,y,Z locally independent at any nonsingular point with $`Z\ne0`$. Use the graph
$`D=D^0+\sum\eta_P P`$
for any finite set of polynomials in $`\Gamma,w`$, and solve (15) formally in the parameters $`\eta_P`$ keeping $`X_1\ne0`$ fixed. The solution is unique. At each order the U and W constraints give all high modes of w, its $`-1`$ coefficient follows from area, and the zero and first coefficients of $`Y-X`$ give the two scalar pivots (16), since $`C=-Z/X_1`$ at base. The remaining modes of X and Y follow from their difference. This gives finite Laurent support at every order. Thus (15) computes exactly the first derivatives furnished by Lemma 2, including at the regular edges, where Laurent expansions on the branch are understood. Rescaling $`v'`$ changes $`X_1`$ without affecting constant terms. We may use $`C=1`$ at base for rational calculations.

Use the potential, with any local log,

```math
 {\cal F}={\rm ct}\{D+w(Y-X)\}-Z\log(X_1Y_{-1}).
```

By (5), (15),

```math
       d{\cal F}=U_0\,dx+W_0\,dy-\log(X_1Y_{-1})\,dZ+
                     \sum {\rm ct}\,P(\Gamma,w)\,d\eta_P .           \tag{17}
```

Indeed the two nonconstant terms in the differential of the constant term are $`U_{-1}dX_1+W_1dY_{-1}`$. Write $`G_P={\cal F}_P,\ B_{P,Q}={\cal F}_{P,Q}`$ for the derivatives in the indicated parameters at zero. The former is the direct constant term, the latter its first variation, symmetric in P,Q. Both are polynomials in $`\gamma=x+y`$ with rational coefficients in $`u,b'`$ by the recursive solution above. Their weighted degrees under
$`(u,b',x,y,Z)\mapsto(\lambda u,\lambda^2 b',\lambda^\nu x,\lambda^\nu y,\lambda^{\nu+1}Z)`$
are respectively $`N_P`$ and $`N_P+N_Q-(\nu+1)`$ for homogeneous polynomials of weights $`N_P,N_Q`$, because $`\eta_P`$ then has weight $`\nu+1-N_P`$. Under swapping x,y, taking $`(-u,b')`$ and reversing the Laurent variable, the transformations are $`X\leftrightarrow Y,\ U\leftrightarrow W,\ w\mapsto-w`$. Thus $`G_P`$ has the w-parity of P and $`B_{P,Q}`$ the product parity.

**The differential identity.** Take exterior differentials in $`x,y,Z,\log v'`$ at fixed parameters, writing $`d\ell=dv'/v'`$. Then
$`\Omega=dU\wedge dX=-dW\wedge dY`$.
By (15) these two descriptions confine it to modes $`-1,0,1`$, with

```math
 \begin{aligned}
  \Omega_{-1}&=(dU_{-1}-U_{-1}d\ell)\wedge dx,\\
  \Omega_0&=dU_0\wedge dx+(d\log U_{-1}-d\ell)\wedge dZ,\\
  \Omega_1&=-(dW_1+W_1d\ell)\wedge dy.
 \end{aligned}
```

The constant term of $`\Omega\wedge\Omega=0`$, using $`dx\wedge dy\wedge dZ\wedge d\ell`$, gives

```math
               {\cal F}_{xy}=\partial_Z(U_{-1}W_1)
                             =\partial_Z(Z^2 e^{{\cal F}_Z}).
```

At base $`U_{-1}W_1=-b'`$. Hence with $`\sigma=-4b'`$, the single and mixed equations are

```math
\begin{aligned}
  4G_{P,xy}&=\partial_Z(\sigma G_{P,Z}),\\
  4B_{P,Q,xy}&=\partial_Z\{\sigma(B_{P,Q,Z}+G_{P,Z}G_{Q,Z})\}.
\end{aligned}                                                       \tag{18}
```

The identity uses the logarithmic term in (17); omitting it would not give the mixed source in (18).

### 6. Which zero tests come from the lengths?

Normalize the residual gauge of §2 to any required finite order. In the following argument, first differences refer to the formally normalized germs, but through each weight under discussion make the actual finite gauge changes. Split each physical $`\mathcal D=A+\Delta`$ into even and odd parts in $`\omega`$, using tildes on the second table. For a physical series $`\mathcal P`$ beginning in weight $`N_P`$, call P its polynomial

```math
           \mathcal P(t\Gamma,c\tau w)
              =\tau^{N_P}\{P(\Gamma,w)+O(\tau)\}.
```

If both $`(\Delta+\widetilde\Delta)/2`$ and $`(\Delta-\widetilde\Delta)/2`$ are formally nonzero, use their first polynomials P and Q and put $`N_0=N_P+N_Q-(\nu+1)`$. Otherwise put $`N_0=\infty`$, and choose an overall reversal so the odd parts agree formally. Write $`N_1`$ for the first weight of $`A-\widetilde A`$, or infinity for equality.

Suppose $`N=\min(N_0,N_1)<\infty`$. Let R denote the polynomial of the even difference at weight N, possibly zero, and put

```math
       E=
       \begin{cases}
          G_R & (N<N_0),\\
          G_R+(2/c)B_{P,Q}&(N=N_0).
       \end{cases}                                                   \tag{19}
```

Here $`G_0=0`$. In both cases E is symmetric under the swap in §5.

**Lemma 3.** E vanishes on both planes $`y=\mu x,\ x=\mu y`$ as a rational identity in $`u,b'`$ after substituting $`H={\cal L}_\nu`$ into the plane. At every nonsingular angle (12) with $`H=0`$ it vanishes for arbitrary $`\gamma`$, also after scaling to any nonzero Z.

**Proof.** Vary (9) at fixed t,Z. By [B, (19)] or [R, (12)] the first variation along a physical $`\mathcal P`$ is $`-\sum_i{\rm ct}\,\mathcal P`$, evaluated on the actual formal charts in the physical variables $`t\Gamma,c\tau w`$. At fixed I,J, $`\dot S=\dot{\mathcal D}`$ by stationarity in $`\omega`$. This explains why the formula still holds for the new graph. After division by $`\tau^{N_P}`$, at the endpoint of Lemma 2 each edge therefore contributes $`-G_P`$. For the mixed variation divide by $`\tau^{N_P+N_Q-(\nu+1)}`$: each edge contributes $`-B_{P,Q}/c`$, since the scaled D changes by

```math
               c^{-1}\tau^{N_Q-(\nu+1)}(Q+O(\tau)).
```

Lemma 2 justifies the chart differentiation in this statement. The normal gauges can move since the differentiated expression is a constant term. Contributions with strictly higher weight carry a positive power of $`\tau=(\alpha e)^\nu`$, so they vanish at the endpoint even with finite poles in $`\alpha`$.

To make this comparison, first vary A with $`\Delta`$ fixed. Next take the mixed derivative on the box

```math
             \widetilde A+z_1(\Delta+\widetilde\Delta)/2
                           +z_2(\Delta-\widetilde\Delta)/2,\qquad
                         -1\le z_1,z_2\le1 .
```

By reversal invariance half the integral of that derivative is exactly the remaining difference. This gives $`2/c`$ in (19), since the limiting derivatives are independent of the interpolant. In the formally equal odd case normalize to weight greater than N and use the ordinary first variation for any odd residual. One can equivalently perform this direct variation whenever both odd components have been made equal through N; when $`N<N_0<\infty`$, use the mixed box with normalization through $`N_0`$.

In detail, for fixed $`e>0`$ take a coefficient in $`\epsilon`$ in the comparison divided by $`\tau^N`$. After multiplication by $`\alpha^\nu`$ it is analytic in $`\alpha`$ through zero by Lemma 2. It vanishes at $`\alpha=\delta_n/e`$ on the actual unbounded subsequence by (9), hence identically. Take each fixed $`\alpha`$-order, continue to $`\epsilon=1`$, then to $`e=0`$ as in the lemma, and cancel the common power $`\alpha^\nu`$. Thus with $`Z=-\alpha^{\nu+1}`$ the sum of (19) over the word vanishes as a Laurent expansion. The individual limiting quantities are rational evaluations with convergent Laurent expansions: at regular edges use the implicit coordinates (16), and at small edges use the exact scaling after (16).

The two regular terms of $`d=2`$ are equal by symmetry. Each is zero. Scaling then gives the assertion on $`y=\mu x`$ on an open set: vary the scale and $`Z`$ on the branch with $`H\ne0`$. By rationality it holds identically, and likewise for the other plane. In $`d=4`$ the regular edges therefore contribute zero. The remaining two have $`x=y=a`$, opposite means and the same $`b'`$, so are again equal. They vanish separately for every continued angle (12). At a fixed such angle the expansion is polynomial in $`\gamma`$ with its degree j coefficient scaling by $`\alpha^{N-\nu j}`$. Since $`2a\ne0`$, each coefficient vanishes. This proves the lemma, without requiring coincident subsequences in the two rows. $`\square`$

### 7. A mixed resonance at the equator

Work at $`u=0,\ b'=-1/4`$, called the equator, with its value $`Z_0\ne0`$. Near $`x=y=0,\ Z=Z_0`$, the coefficients of ordinary degree j in x,y for a function of weight N scale in Z by

```math
                         (Z/Z_0)^{(N-\nu j)/(\nu+1)}.                \tag{20}
```

Moreover $`\sigma`$ at $`x=y=0`$ is $`(Z/Z_0)^{2/(\nu+1)}`$. All series here are regular by (14).

An even first variation $`G_R`$ vanishing on the diagonal there is identically zero. Indeed its first nonzero ordinary homogeneous term would be symmetric and have zero mixed derivative by (18), hence be a multiple of $`x^j+y^j`$, impossible on the diagonal. By rationality we can then evaluate (16) at $`b'=0`$, obtaining $`R(\gamma,u)=0`$: with only one Laurent sign the constant term is the evaluation at the means. This rules out $`N<N_0`$.

For $`N=N_0`$, write the top powers of $`\Gamma`$ in P,Q as

```math
            a_P\Gamma^l w^p,\qquad a_Q\Gamma^m w^q ,
```

where p,q now denote positive odd **exponents**, not rotation data. Neither equals $`\nu`$ by the gauge in §2. In $`G_P`$ the coefficient of $`\gamma^l`$ is $`a_P{\cal L}_p`$. At fixed Z it has nonzero H derivative at the equator: the odd $`P_p`$ has a simple root there and the same is true of $`P_\nu`$. Therefore the first nonzero ordinary degree j of $`G_P`$ is at most $`l+1`$. It has the parity of $`l+1`$, since the scaling by $`-1`$ fixes Z. Its term at $`Z=Z_0`$ is a nonzero multiple of $`y^j-x^j`$ by skew symmetry and (18); in particular $`j\ge1`$. For Q use $`j'`$. Write

```math
  d_P=N_P-\nu j=p-\nu+2\nu i,\quad
  d_Q=N_Q-\nu j'=q-\nu+2\nu i',\qquad i,i'\ge0 .
```

Both are nonzero.

Now E satisfies (18) with right side
$`\partial_Z\{\sigma(E_Z+(2/c)G_{P,Z}G_{Q,Z})\}`$.
By symmetry and the diagonal zero in Lemma 3 the homogeneous terms of E through $`j+j'+1`$ vanish successively: for each of them the mixed derivative vanishes. At degree $`j+j'+2`$, (18), (20) give the mixed derivative at $`Z_0`$ as a nonzero constant times

```math
        d_Pd_Q(d_P+d_Q-2\nu)
                     (y^j-x^j)(y^{j'}-x^{j'}).
```

The integral of this derivative over $`[\mu,1]^2`$ must vanish: all four corner values of the homogeneous polynomial are zero by the diagonal and the two planes of Lemma 3. The polynomial product on the right has strictly positive integral. Thus $`d_P+d_Q=2\nu`$ and

```math
                    p+q=2\nu\quad\text{or}\quad p+q=4\nu .          \tag{21}
```

### 8. Using all angles

At $`H=0`$ use the representatives $`u=z,\ b'=-(1-z^2)/4`$, with z any Legendre zero of order $`\nu`$. In particular $`{\cal L}_j=P_j(z)`$. The mixed term $`B_{P,Q}`$ has degree at most $`l+m`$ in $`\gamma`$, and its top coefficient is $`a_Pa_Q B_{w^p,w^q}`$. Indeed, at base $`X-x,Y-y,W,U`$ do not involve $`\gamma`$, and the linearized equations for the Q variation use only $`Q_w,Q_\Gamma`$, the latter already one degree lower. Thus the changes of w and the nonconstant action modes have degree at most m; in the coefficient at degree $`l+m`$ only the pure w derivatives can contribute. Any still higher power of $`\gamma`$ in $`G_R`$ must come from such a power of $`\Gamma`$ in R; the highest such coefficient would not vanish at the equator, since every even Legendre polynomial is nonzero there. It follows that the coefficient of $`\gamma^{l+m}`$ in $`G_R`$ is a constant times $`P_{p+q-\nu-1}(z)`$, possibly zero.

For the pure $`w^q`$ deformation, in (16) replace $`W^\nu`$ by $`W^\nu-\eta qW^{q-1}`$ in H and Z. At the node, with derivatives taken before this replacement,

```math
  H_u=\nu P_{\nu-1}(z),\qquad
  H_{b'}=-z H_u/(2b'),\qquad Z_{b'}=H_u,\qquad Z_u=b'H_{b'}.
```

These follow from (14), homogeneity and coefficient differentiation. Keeping H,Z fixed therefore gives

```math
 \dot u=q(P_{q-1}-zP_q)/H_u,\qquad
 \dot b'=q(1-z^2)P_q/(2H_u),\qquad
 B_{w^p,w^q}=\dot{\cal L}_p
      =pq\,\frac{P_{p-1}P_{q-1}-P_pP_q}{\nu P_{\nu-1}}.             \tag{22}
```

For example $`C[W^{q-1}]_1=(P_q-zP_{q-1})/2`$, and
$`2b'{\cal L}_{p,b'}=p({\cal L}_p-u{\cal L}_{p-1})`$.
All polynomials on the right of (22) are evaluated at z.

Write $`n=\nu`$, $`s=p+q`$. For positive odd j put

```math
                 E_j=P_{j-1}/P_{j-1}(0),\qquad
                 O_j=P_j/P_{j-1}(0).
```

The coefficient at degree $`l+m`$ must vanish in (19) at **all** nodes. Fixing the proportionality by the value at zero, this says precisely

```math
                         P_n\mid E_pE_q-O_pO_q-E_nE_{s-n}.           \tag{23}
```

The following obstruction completes the argument. A different proof, using a non-Archimedean zero and short prime intervals, is in the independent companion *A prime between two degrees separates products at Legendre nodes*. We give a real-variable proof for the unbounded range; in its harder case it separates at the first positive node alone.

**Lemma 4.** For odd $`n\ge3`$, positive odd p,q, and $`s=2n`$ or $`4n`$, (23) holds only if $`n\in\{p,q\}`$.

Assuming the lemma, (21)–(23) contradict the gauge, proving $`N_0=N_1=\infty`$. Thus after at most one reversal the two formal normalized graphs agree. The gauge difference converges by exactly the regular-ray argument of [R, §8]: on $`I=-\tau^\nu,\ J=-d'\tau^\nu,\ 0<d'\ne1`$, the projected derivative $`S_1`$ is analytic in $`\tau`$, since the scaled root is simple. The difference there is formally the one-variable gauge derivative at $`-\tau^\nu`$, since finite gauges add this derivative exactly and matching (5) to arbitrarily large weight matches projected derivatives to arbitrarily high order on the ray. Thus the derivative series converges in I. The resulting analytic gauge matches the nonsingular graphs themselves by equality of all weighted coefficients. Chart transport along the orbit and its tails as in [R, §8] proves Theorem 1. $`\square`$

### 9. Separation of neighboring products

We prove Lemma 4. Assume $`p<q,\ n\notin\{p,q\}`$, since equality of p,q would give $`p=n`$ or an even p.

**Sum $`2n`$.** Put $`C_j=4^{-j}\binom{2j}j`$, so the leading coefficient of $`P_j`$ is $`2^j C_j`$. At all nodes (23) gives

```math
    P_{p-1}P_{q-1}-P_pP_q=\zeta P_{n-1}^2,\qquad
         \zeta=C_{(p-1)/2}C_{(q-1)/2}/C_{(n-1)/2}^2 .
```

Add $`C_p C_q P_n^2/C_n^2`$ to the left. Now the difference of the two sides has degree at most $`2n-1`$ and is divisible by $`P_n`$, so its integral on $`[-1,1]`$ is zero by orthogonality. Thus $`\zeta=\frac{2n-1}{2n+1}C_p C_q/C_n^2`$. But $`D_j=C_{(j-1)/2}/C_j`$ is strictly log convex on odd indices:

```math
                     D_{j+2}/D_j=4j(j+2)/(4j(j+2)+3).
```

This forces $`\zeta>C_p C_q/C_n^2`$, a contradiction.

**Sum $`4n`$, large n.** We show that the first positive Legendre zero suffices for $`n\ge301`$. Write $`\delta'=1/n`$, abbreviated as $`\delta`$ in this section only, and put

```math
   z=\sin(\delta t),\quad
   T=n\arcsin(\text{least positive zero of }P_n),\quad U=\pi-T .
```

Then

```math
                  \pi\delta/2-\pi\delta^2/4\le U\le\pi\delta/2.      \tag{24}
```

Indeed $`\sqrt{\cos\theta}\,P_n(\sin\theta)`$ solves the oscillation equation with squared frequency $`(n+1/2)^2+\sec^2\theta/4`$. Comparison on $`[0,\pi/n]`$ with frequencies $`n+1/2`$ and $`n/(1-\delta/2)`$, starting at zero, gives (24).

Use these combinations, with $`a=((1-z)/(1+z))^{1/4}`$:

```math
 C_j^*=\{a(E_j+O_j)+a^{-1}(E_j-O_j)\}/2,\qquad
 S_j^*=\{a(E_j+O_j)-a^{-1}(E_j-O_j)\}/2 .
```

In z the derivatives of $`E_j,O_j`$ are $`j(zE_j-O_j)/(1-z^2)`$ and $`j(E_j-zO_j)/(1-z^2)`$. Hence in t, with $`h=\sec(\delta t)/2`$,

```math
        (C_j^*)'=-\delta(j+h)S_j^*,\qquad
        (S_j^*)'=\delta(j-h)C_j^* .
```

Suppress stars. Set $`b=(q-p)/n`$ and form

```math
\begin{aligned}
 R_b&=C_p C_q-S_p S_q=E_p E_q-O_p O_q,&
 A&=S_p C_q+C_p S_q,\\
 D&=C_p C_q+S_p S_q,& B&=C_p S_q-S_p C_q .
\end{aligned}
```

Then

```math
 R_b'=-4A,\quad A'=4R_b-\delta\sec(\delta t)D,\quad
 D'=-bB-\delta\sec(\delta t)A,\quad B'=bD,                            \tag{25}
```

with initial $`(1,0,1,0)`$. At $`t=T`$, the pair $`n,3n`$ gives $`R_2=E_nE_{3n}`$. We prove $`R_b(T)<R_2(T)`$ for all remaining pairs.

Here are uniform error bounds for expanding (25) on $`0\le t\le\pi,\ 0\le b<4`$. Write $`J=16-b^2`$. Then

```math
\begin{aligned}
 R_b(t)&=\cos(4t)+\delta F_b(t)+\delta^2 G_b(t)+\delta^3 H_b(t)+r,\\
 F_b(t)&=4(\cos(bt)-\cos(4t))/J,\qquad
 G_b(t)=2t\sin(4t)/J-4F_b(t)/J,\\
 H_b(t)&=-\tfrac12\partial_b^2 F_b(t)+
   {\cal L}^{-1}\!\left[\frac{4z'^3}{(z'^2+16)^2(z'^2+b^2)^2}\right](t),
 \qquad |r|\le60\delta^4 .                                          \tag{26}
\end{aligned}
```

Here $`{\cal L}^{-1}`$ denotes inverse Laplace transform. To check, integrate against the two unperturbed rotations, retaining up to three insertions of the coupling of A and D. For constant secant replaced by 1, transforms with variable $`z'`$ satisfy

```math
  (z'^2+16)\widehat R_b=z'+4\delta\widehat D,\qquad
   (z'^2+b^2)\widehat D=z'+\delta(z'^2\widehat R_b-z')/4 .
```

This gives the displayed coefficients except $`-\partial_b^2 F_b/2`$, which comes from the single insertion with weight $`t^2/2`$ on $`\cos(bt)`$.

In the maximum of the two Euclidean block norms, rotation and bare coupling have norm one. The secant is at most 1.001, differs from 1 by at most $`0.501\delta^2t^2`$, and from $`1+\delta^2t^2/2`$ by at most $`\delta^4t^4`$, by Taylor's theorem. Thus after division by $`\delta^4`$ the discarded single insertion costs at most $`\delta\pi^5/5`$, the two and three insertion errors at most
$`1.01\pi^4/2+1.51\delta\pi^5/6`$,
and all later insertions at most $`e^{1.001\pi\delta}(1.001\pi)^4/24`$. Their sum is below 60. The single weighted and triple insertions give

```math
 |H_b|\le\pi^3/3<10.34,\qquad
 |\partial_t H_b|\le\pi^2/2+4\pi^3/3<47,\qquad
 |\partial_b H_b|\le\pi^4/3<33 .
```

For the last bound differentiation of the rotations costs at most the sum of their interval lengths. For the t derivative the triple integral's upper endpoint projects to zero in R. At $`b=0,2`$ the inverse transform contribution at $`\pi`$ vanishes: partial fractions give a combination of $`z'/(z'^2+c^2)`$ and $`z'/(z'^2+c^2)^2`$ with $`c=b,4`$; there is no squared term for $`c=0`$, and the two simple coefficients sum to zero. Therefore

```math
                       H_0(\pi)=\pi^2/8,\qquad H_2(\pi)=\pi^2/6 .
```

**Comparison.** Subtract $`\cos4T`$. At $`b=2`$, $`F_2(T)=(\cos2U-\cos4U)/3\ge4.87\delta^2`$ by (24) and Taylor expansion. Since $`\sin4T\ge-2\pi\delta`$, (26) gives

```math
 \frac{R_2(T)-\cos4T}{\delta^3}\ge
   4.87(1-\delta/3)-\pi^2/3+\pi^2/6-47\pi\delta/2-60\delta>2.7 .
```

For other b the part involving F and G is

```math
                  \delta(1-4\delta/J)F_b(T)+2\delta^2 T\sin4T/J,
```

with nonpositive second term. The following bounds suffice:

* For $`3<b<4`$, put $`d=4-b\ge2\delta`$. Then $`-F_b(T)=8\sin(4U+dT/2)\sin(dT/2)/J\ge0.9 d`$, since both sines are at least 0.62 times their arguments on this range. Also $`1-4\delta/J>0.71`$.
* For $`b\le3`$ at distance $`d\ge12\delta`$ from $`\{0,2\}`$, $`1-\cos bT\ge2(d-2\delta)^2`$ by distance to the nearest multiple of $`2\pi`$, whereas $`1-\cos4T\le2\pi^2\delta^2`$. Hence $`-F_b(T)\ge45\delta^2`$.
* For $`b<12\delta`$ the possibilities are $`2,6,10`$ times $`\delta`$, since p is odd. At 6 and 10, $`1-\cos bT\ge0.49(bT)^2`$ gives $`-F_b(T)\ge36\delta^2`$. At $`2\delta`$, $`4U-2\delta T\le\pi\delta^2`$ gives $`F_b(T)\le5\delta^3`$, while $`H_b(T)\le\pi^2/8+(66+47\pi/2)\delta`$.
* For $`0<|b-2|<12\delta`$ the distance is 4 or 8 times $`\delta`$. Then $`2.98\pi\delta\le |bT-2\pi|\le10\pi\delta`$; using $`1-\cos bT\ge0.49|bT-2\pi|^2`$ gives $`-F_b(T)\ge7\delta^2`$, and $`H_b(T)\le\pi^2/6+(264+47\pi/2)\delta`$.

In each case (26) gives strictly less than $`2.7\delta^3`$ after subtraction. This proves separation in the large range.

### 10. A finite certificate

For odd $`3\le n<301`$, the following JavaScript check uses a prime $`l>4\cdot301`$ and a nonzero root modulo l at which **all** nontrivial pairs of sum $`4n`$ fail (23). The prime can depend on n. The constants divided out are units since the indices in their central binomial coefficients are below l. Divisibility in characteristic zero would persist modulo l because the leading coefficient of $`P_n`$ is a unit. The recurrence computes $`P_k(z)`$ and the even $`P_k(0)`$ by the usual three-term formula. All integer intermediates are below $`2^{53}`$; every floor of a quotient of small positive integers here is exact.

```js
const N = 301;
let todo = Array.from({length:149}, (_,j) => 2*j+3);
for (let l=4*N+1; todo.length && l<=1297; l+=2) {
    let d=3;
    while (d*d<=l && l%d!==0) d+=2;
    if (d*d<=l) continue;
    let inv=Array(l).fill(0);
    inv[1]=1;
    for (let i=2; i<l; i++)
        inv[i]=l-(Math.floor(l/i)*inv[l%i])%l;
    let P=[1], C=[1];
    for (let i=2; i<=4*N; i+=2)
        C[i]=(l-(i-1)*inv[i]*C[i-2]%l)%l;
    const e=k=>P[k-1]*inv[C[k-1]]%l, o=k=>P[k]*inv[C[k-1]]%l;
    for (let z=1; z<=l/2; z++) {
        P[1]=z;
        for (let k=2; k<=4*N; k++)
            P[k]=((((2*k-1)*z*P[k-1]-(k-1)*P[k-2])%l+l)*inv[k])%l;
        todo=todo.filter(n=>{
            if (P[n]) return true;
            let ref=e(n)*e(3*n)%l;
            for (let p=1; p<2*n; p+=2)
                if (p!==n && (e(p)*e(4*n-p)-o(p)*o(4*n-p)-ref)%l===0)
                    return true;
            return false;
        });
    }
    console.log(l,todo.length);
}
if (todo.length) throw Error("unresolved");
```

The successive counts are $`99,65,47,30,19,15,9,6,4,3,2,1,1,0`$. This completes Lemma 4 and the proof. $`\square`$
