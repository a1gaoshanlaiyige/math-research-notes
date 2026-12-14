# Passing through a resonant ray of a billiard connection
## Continuing finite jets rather than normalizing neighborhoods

*Research draft. Not externally reviewed or formally verified.*

> **导读**　两次远行中有一次正好沿着奇异方向，这时在同一个多边形上，两笔远行的有效尺度不同。把较小的一笔放大后，它偏离奇异方向的量与另一笔远行有关，不能当成可任意调节的新参数。本篇改用中央正规形的面积变量。只在每个固定阶上延拓，它就把第一笔带到一个代数曲面的节点方向，第二笔仍在普通方向。两笔之和为零，而一笔是根变量的多项式，另一笔是面积变量的解析函数，足够把它们分开。
>
> 结果去掉了上篇两个例外中的一个。合起来，在原周期轨双曲唯一、优选接轨唯一的前提下，用两族各两层的最长周长恢复局部解析动力学，只剩接轨斜率等于一而且原正规形恰好线性的情形没有覆盖。

### 1. One remaining equality

Use a regular real analytic strictly convex boundary in the plane, with a positive period-one parameter. Write $`L_{P,Q}`$ for the maximum perimeter among Q-step inscribed polygons of winding P, increments in $`[0,1]`$. Write $`\beta(P/Q)=-L_{P,Q}/Q`$, using its continuous convex extension. Fix a reduced $`v=p/q\in(0,1)`$, choose $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$, and use the centers

```math
  (P,Q)=(pn+h,qn+b),\qquad
  (P,Q)=(p(2n+1)+2h,q(2n+1)+2b).                                  \tag{1}
```

Call the two families $`d=1,2`$, respectively. At each center use $`0<B<Q,\ PB\equiv-1\bmod Q,\ H'=(1+PB)/Q`$. Measure only

```math
                              L_{mP+H',mQ+B}
```

for an arbitrary unbounded set of positive integers n for each family, and for each retained center, an arbitrary unbounded set of positive integers m. In comparing two tables allow differences $`O_{d,n,C}(e^{-Cm})`$ for each $`C>0`$, with no uniformity in n.

At v suppose a unique maximizing orbit up to cyclic shift, hyperbolic, and a unique increasing minimizing connection modulo time and lift. We use the definitions and conventions in §2.

**Theorem 1.** Under these two uniqueness hypotheses and hyperbolicity, the data detect the simultaneous occurrence of all three properties:

1. the local q-return is symplectically linearizable;
2. the connection is tangent;
3. its logarithmic slope parameter M in (2) is one.

Outside this simultaneous case they determine the analytic symplectic dynamics along the periodic and connecting orbits up to overall reversal. Precisely, identical data in the indicated sense give a symplectic conjugacy of the collision maps between neighborhoods carrying one marked compact set to the other, or an anti-symplectic such conjugacy to the inverse map. This is a germ result, not a global shape conclusion.

The new case here is an exactly linear return and a tangency with $`M=\mu`$, where $`0<\mu<1`$ denotes the contraction of the q-return, orienting M to be at most one. Neither the occurrence nor the impossibility of exactly linearizable periodic saddles is asserted. We rely on these companion results:

* [F, *A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1;
* [T, *An inverse test at a tangent billiard connection*](an-inverse-test-at-a-tangent-billiard-connection.md), Theorem 1 and §§2–4;
* [R, *Two regular rays at a tangent billiard connection*](two-regular-rays-at-a-tangent-billiard-connection.md), Theorem 1, §§2–4 and §§6–8;
* the chart and zero-mode identities in [D, *A double Farey test for analytic billiards, even at a linear saddle*](a-double-farey-test-for-analytic-billiards-even-at-a-linear-saddle.md), §§4–5.

See [T, §1] for the scope of comparisons with other inverse results. We make no claim of priority.

### 2. Detecting the case and choosing the two scales

List the lifted maximizing sites in increasing order as $`a_j`$, one collision advancing p indices. The connection minimizes excess negative length between the limiting phases $`a_{jp}`$ at the negative end and $`a_{1+jp}`$ at the positive end, with the block lift p subtracted every q steps. We use exactly the gap and time-shift convention of [T, §2].

Use canonical coordinates with area $`dX\wedge dY`$, with q-return

```math
        (X,Y)\mapsto(Xe^{-\Phi(I)},Ye^{\Phi(I)}),\qquad I=XY,
             \qquad \ell=\Phi(0)=-\log\mu.
```

Cut the connection at times $`-Rq,Rq+b`$ for a sufficiently large common fixed R. On its excursion graph use

```math
 (I/w,w)\mapsto(u,J/u),\qquad r=\log w,\quad s=\log(-u),
 \qquad dS=r\,dI+s\,dJ .
```

The signs are $`w>0,\ u<0`$. At the connecting cuts $`I=J=0,\ r=r_*,\ s=s_*,\ S=0`$. At tangency the graph has analytic coordinates $`I,s`$; write $`K=S-Js`$. By [T, (5)]

```math
 \begin{aligned}
       J=-K_s&=MI+D(s-s_*)^\nu
                        +O(I^2+|I(s-s_*)|+|s-s_*|^{\nu+1}),\\
       r=K_I&=r_*-M(s-s_*)+O(|I|+|s-s_*|^2),
 \end{aligned}                                                      \tag{2}
```

where $`D,M>0,\ \nu\ge3`$ is odd. Take $`M\le1`$ by the reversal in [R, §2]. Write

```math
  k=n-2R,\qquad t=\mu^k,\qquad a=-\exp(r_*+s_*),\qquad
  D_d=-L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q .
```

**Detection.** We have the exact central lengths by continuity, hence $`\beta(v),\beta'_+(v)`$. The first family of centers gives $`\Phi`$ by [F], with no hypothesis on the connections. Its constancy is equivalent to the first property. By [T, §§3–4], $`D_2\sim -a(1+\mu)t`$, giving a. The next terms distinguish tangency and the equality $`M=1`$. Indeed at transversality $`D_2+a(1+\mu)t=O((1+k)t^2)`$. At tangency put

```math
 \tau=t^{1/\nu},\quad c=D^{-1/\nu},\qquad
        L(x,y)=c\,\frac{\nu}{\nu+1}(y-Mx)^{1+1/\nu}
```

using the real odd root. Then

```math
 \begin{aligned}
 D_2&=-a(1+\mu)t-t\tau\{L(a,\mu a)+L(\mu a,a)+o(1)\},\\
 D_1&=-at-t\tau\{L(a,a)+o(1)\}.
 \end{aligned}                                                      \tag{3}
```

For the first formula the waits are $`k,k+1`$ by [T]. For the second there is just one crossing, of wait k, by the same localization as [R, §2], even when the one-excursion center is not known to be hyperbolic. On every such maximizing orbit the scaled actions $`x_i=I_i/t`$ tend to $`a_i^*=a\mu^{e_i}`$, where $`e_i`$ is 0 for the shorter wait and 1 for the longer. The log matching equations give $`x_i-a_i^*=O(\tau+kt)`$ since $`s_i-s_*=O(\tau)`$ by (2). The scaled variables $`(s_i-s_*)/(c\tau)`$ tend to $`(a_{i+1}^*-M a_i^*)^{1/\nu}`$, including at zero. On substituting directly in $`K+Js`$ this gives $`L`$ at order $`t\tau`$ after the linear terms. The leading wait action after the linear subtraction is stationary at the limiting actions, and $`kt=o(\tau)`$; this proves (3) by the action formula [T, (8)]. No projection derivative at a zero root has been used.

The brace limit in the first formula is strictly positive, so we recognize tangency and its order. The second then detects $`M=1`$. If $`M\ne1`$, the first-family center has a regular ray, thus is uniquely maximizing and hyperbolic for all large n, by [R, §2] for this single edge. Apply [F] at those centers. The trace together with (3) gives M and c exactly as there: the trace is asymptotic to $`1/(\tau a L_{xy}(a,a))`$, and the known ratio $`-(\nu+1)L(a,a)/(\nu^2 a^2 L_{xy}(a,a))=(1-M)^2/M`$ is injective on $`(0,1)`$.

With nonconstant $`\Phi`$ use [T, Theorem 1]; at transversality or $`M\ne1,\mu`$ use [R, Theorem 1]. From now on

```math
                 \Phi=\ell,\qquad M=\mu,\qquad d=2 .                \tag{4}
```

Match the two limiting logs by constant gauge. At each of these centers [T, §4] gives uniqueness and hyperbolicity for all large n, so [F] gives its full exponent function $`\phi_2`$. The graph projection is regular at each actual closing edge. The difficulty is the loss of uniformity as t tends to zero.

**The smaller edge.** Write

```math
 \begin{gathered}
       \delta=\tau^{1/\nu},\qquad L_0=(\nu+1)/2,\qquad
       x_0=a,\quad x_1=Ma,\quad
       w_*=(x_0-Mx_1)^{1/\nu}<0,\\
       I=t X,\quad J=t Y,\qquad
       s=s_*+c\tau W,\quad r=r_*+c\tau U .
 \end{gathered}
```

In these formulas X,Y now denote scaled actions, not the original canonical coordinates. Equation (2) gives

```math
 \begin{aligned}
   Y&=M X+W^\nu+O(\tau W^{\nu+1}+\tau XW+tX^2),\\
   U&=-M W+O(\tau W^2+\tau^{\nu-1} X)
 \end{aligned}                                                      \tag{5}
```

with analytic remainders in the displayed ideals. On the first edge, from $`x_0`$ to $`x_1`$, the limiting W vanishes. At the central orbit, edge variables indexed by $`i=0,1`$ match by

```math
    Y_i=X_{i+1},\qquad
    \log(Y_i/x_{i+1})=c\tau(W_i+U_{i+1}).                            \tag{6}
```

Consequently

```math
 \begin{gathered}
   X_i=x_i+\tau(A_i^*+o(1)),\qquad A_0^*=ac w_*,\qquad
        A_1^*=-M^2ac w_*,\\
   H_*=A_1^*-M A_0^*\, .
 \end{gathered}
```

In particular $`H_*=-Mac(1+M)w_*<0`$. By (5), or [T, (14)] with no wait perturbation,

```math
          W_0/\delta\to H_*^{1/\nu},\qquad W_1=w_*+O(\tau).
                                                                         \tag{7}
```

This is the point where one cannot replace both edges by their limiting graph over the pair of actions.

### 3. A mixed scaling of the central charts

Assign weights $`\nu,1`$ to $`I,s-s_*`$. Let the first discrepancy between the two K's be $`\tau^N P(X,W)`$ after the scaling in §2, so that P is weighted homogeneous and $`N>\nu+1`$ by (2). Interpolate linearly between K's. The closing solutions, (7), the projection at positive small t and the hyperbolic central charts persist over this compact interpolation. Indeed [T, §4] uses just (2), with the constant exponent function here. We need only local maps, not a family of tables. Use indices modulo two. At fixed physical t the transfer from one edge to the next in the scaled action pairs is

```math
 \begin{gathered}
     (X_i,Y_i)\longmapsto(X_{i+1},Y_{i+1}),\qquad
       Y_i=X_{i+1},\quad V_{i+1}(Y_i)=c\tau(W_i+U_{i+1}),\\
      V_i(b')=\log(b'/x_i),\qquad
      \omega=ct\tau\,dX_i\wedge dU_i .
 \end{gathered}                                                      \tag{8}
```

The first line is on the transition, not an identification of the two functions on separate copies of a normal chart.

We shall use two positive variables $`\alpha,e`$, writing

```math
       \delta=\alpha e,\quad \tau=(\alpha e)^\nu,\quad
       \xi=\alpha^{L_0}\epsilon v',\quad
       \eta=-\alpha^{L_0}\epsilon/v',\quad
       Z=\xi\eta=-\alpha^{\nu+1}\epsilon^2 .
                                                                         \tag{9}
```

First e is fixed, and $`\epsilon`$ is formal. The variable $`v'`$ denotes an independent Laurent variable. Write $`[\,]_j`$ for Laurent coefficients, $`[\,]_\pm`$ for strictly positive or negative parts **with** their powers, and $`\partial=v'\partial_{v'}`$. A coefficient of index j in any formal chart belongs to $`\epsilon^{|j|}\mathbb R[[\epsilon^2]]`$. In the chart variables the chosen area is $`ct\tau\,d\xi\wedge d\eta`$.

Put

```math
 \begin{gathered}
     d_0=\nu,\quad d_1=L_0,\qquad f_0=1,\quad f_1=L_0,\qquad
        W_0^*=0,\quad W_1^*=w_* ,\\
 X_i=x_i+\tau A_i+\alpha^{d_i}\mathcal X_i,\qquad
 Y_i=x_{i+1}+\tau A_{i+1}+\alpha^{d_i}\mathcal Y_i,\\
 W_i=W_i^*+\alpha^{f_i}w_i,\qquad
 U_i=-M W_i^*+\alpha^{f_i}\mathcal U_i,\\
 [\mathcal X_i]_0=[\mathcal Y_i]_0=0,\qquad [\mathcal X_i]_1=\epsilon .
 \end{gathered}                                                      \tag{10}
```

The map between normal charts is multiplication of $`\xi`$ by $`l_i`$ and of $`\eta`$ by $`1/l_i`$, where

```math
                  l_i=e^\nu\alpha^{L_0}\Lambda_i,\qquad
                      \prod_i l_i=\exp(-\phi_2(ct\tau Z)).
```

Here $`A_i,\Lambda_i`$ are scalar series in $`\epsilon^2`$. As in [R, (9)], one transports a normal chart around the orbit, and the reciprocal gauges at each phase give the prescribed mode one of X. The normalization now includes a factor $`\alpha^{d_i-L_0}`$.

**Lemma 2.** For fixed $`e>0`$, every finite jet in $`\epsilon`$ of (10), including $`A_i,\Lambda_i`$, is analytic through $`\alpha=0`$, uniformly on the interpolation. At $`\alpha=0`$, $`\mathcal X_i`$ has only positive modes and $`\mathcal Y_i`$ only negative modes. In addition

```math
 \begin{aligned}
  &A_i=A_i^*,\quad\mathcal U_i=-Mw_i,\quad
           c[w_i]_1=\epsilon\Lambda_i/x_{i+1},\\
  &w_0^\nu=e^\nu H_*+\mathcal Y_0-M\mathcal X_0,\qquad
        \nu w_*^{\nu-1}w_1=\mathcal Y_1-M\mathcal X_1,\\
  &[w_i]_j=0\quad(|j|\ge2),\qquad [w_i]_{-1}=\epsilon/M .
 \end{aligned}                                                      \tag{11}
```

**Proof.** First take the two graph equations (5) at each i, using (10). Subtract the limiting constants and divide the equations for Y and U by $`\alpha^{d_i}`$ and $`\alpha^{f_i}`$ respectively. This is analytic even at $`\alpha=e=0`$. In the first Y equation, for instance, the pure action correction is $`e^\nu(A_1-M A_0)`$, and the error from $`\tau X_0 W_0`$ after division has a factor $`\alpha`$. On the second edge $`\tau=o(\alpha^{d_1})`$ for bounded e. We keep the whole w, not just its zero mode.

As in [R, (11)], eliminate the following coefficients for $`j\ge1`$:

```math
 \begin{aligned}
 [\mathcal Y_i]_j
      &=\alpha^{d_{i+1}-d_i}l_i^j[\mathcal X_{i+1}]_j,\\
 [\mathcal X_{i+1}]_{-j}
      &=\alpha^{d_i-d_{i+1}}l_i^j[\mathcal Y_i]_{-j}.
 \end{aligned}                                                      \tag{12}
```

All net powers of $`\alpha`$ are positive. From (8) retain

```math
 \begin{aligned}
  [V_{i+1}(Y_i)]_0/\tau
        &=c[W_i+U_{i+1}]_0,\\
  [V_{i+1}(Y_i)]_j/(\tau\alpha^{f_i})
        &=c\big([w_i]_j+
          \alpha^{f_{i+1}-f_i}l_i^j[\mathcal U_{i+1}]_j\big) &&(j\ge1),\\
  [V_{i+1}(X_{i+1})]_{-j}/(\tau\alpha^{f_{i+1}})
        &=c\big([\mathcal U_{i+1}]_{-j}+
          \alpha^{f_i-f_{i+1}}l_i^j[w_i]_{-j}\big) &&(j\ge2).
 \end{aligned}                                                      \tag{13}
```

Finally use the integrated area equation in place of negative mode one:

```math
                     [(\partial\mathcal X_i)\mathcal U_i]_0
                                               =-\epsilon^2.        \tag{14}
```

Indeed $`[(\partial X_i)U_i]_0=Z`$ as in the Jacobian calculation of [R, Lemma 2], and $`d_i+f_i=\nu+1`$.

For the quotients on the left of (13) use

```math
           L_0+d_{i+1}=\nu+f_i,\qquad L_0+d_i=\nu+f_{i+1}.
```

Any positive mode in Y has a factor $`e^\nu\alpha^{L_0+d_{i+1}}=\tau\alpha^{f_i}`$ by (12); a product giving mode $`j\ge2`$ has at least one further positive power of $`\alpha`$ and an additional factor $`e^\nu`$. This follows either by using one higher mode or two positive modes. The reverse statement applies to the negative modes in X. A nonconstant-mode product contributing to mode zero must include a mode of each sign. Thus the quotients are analytic in both parameters; the same observations apply to the logarithmic series. In the limit $`\alpha=0`$, only $`A_{i+1}/x_{i+1}`$ survives on the first left side, and only $`\epsilon\Lambda_i/x_{i+1}`$ at $`j=1`$ on the second. The terms on the right multiplied by $`l_i^j`$ disappear. This gives (11), using (14) for the last assertion.

At the limit the variables are determined in triangular order. The regular w has zero mean, with $`[w_1]_1=-M\epsilon/(\nu w_*^{\nu-1})`$. For the other write

```math
      w_0=u+Bv'+C/v',\qquad
      [w_0^\nu]_0=e^\nu H_*,\qquad [w_0^\nu]_1=-M\epsilon,\qquad
                 C=\epsilon/M .                                   \tag{15}
```

The branch starts at $`u=eH_*^{1/\nu}`$, with $`B/\epsilon=-M/(\nu u^{\nu-1})`$ there, and is nonsingular for fixed $`e>0`$. The remaining X and Y modes are read directly from the second line of (11).

More precisely, truncate all chart series at total degree l in $`\epsilon`$, $`l\ge1`$, keeping $`\epsilon\Lambda_i`$ to that same degree and (14) through $`l+1`$. The leading system just solved has invertible linearization there: (14) reads $`-M\epsilon[w_i]_{-1}=-\epsilon^2`$ after the other high w modes and the eliminated X modes are set, and (15) has the simple constant and first-mode pivots $`\nu u(0)^{\nu-1}`$. This proves existence and uniqueness nearby by the analytic implicit function theorem.

To identify the actual jets it suffices to check the constant and linear terms, since higher new degrees enter linearly in the truncated equations with nonsingular limiting matrices. The constants follow from (7) and its analytic blowup in [T, §4]; in particular $`w_1(0)=O(\tau/\alpha^{L_0})`$ at the center. For the linear terms put $`m_i=t S_{12}`$ at edge i. From (5), $`m_i\sim -Mc\tau/(\nu W_i^{\nu-1})`$ at the centers. All second derivatives of S multiplied by t are $`O(|m_i|)`$ there. The two small stable slopes $`r_i=dY_i/dX_i`$ solve

```math
   r_i=\frac{m_i}{V'_{i+1}-tS_{22,i}-tS_{11,i+1}-m_{i+1}r_{i+1}},
```

a contraction on a small box, so $`r_i\sim x_{i+1}m_i`$. In reverse time the unstable slopes $`dX_i/dY_i`$ are likewise $`O(|m_i|)`$. Since $`r_i=\alpha^{d_{i+1}-d_i}l_i(0)`$, these give precisely the finite nonzero limits of the $`\Lambda_i(0)`$ in (11). The area fixes the remaining column: in the scaled variables the ratio of $`\mathcal U_i`$ to $`\mathcal Y_i`$ at fixed $`\mathcal X_i`$ has a finite nonzero limit by (5), (7), and the X and Y axes of the two eigendirections tend to the respective coordinate axes. This gives the linear terms of (11). The compact interpolation interval is handled by a finite cover. This proves the lemma. $`\square`$

### 4. Continuation of the coefficients

We give the continuation in the order needed. It is not a claim that actual normal charts of billiards have any given common radius. In particular one should not simply fix $`Z<0`$ and take the central orbit limit in (12)–(13).

For Laurent expressions

```math
 \begin{aligned}
    W&=u+Bv'+C/v',\quad BC=-\rho^2/4,\quad
    H=[W^\nu]_0,\quad Z=C[W^\nu]_1 ,
 \end{aligned}                                                      \tag{16}
```

both H and Z depend only on u and $`BC`$. Use the **negative** branch from $`H<0,\ Z=0`$. For $`Z<0`$ it has $`u<0,\ -u/\sqrt{u^2+\rho^2}>\zeta_\nu`$, with $`\zeta_\nu`$ the largest zero of the Legendre polynomial of degree $`\nu`$. It continues regularly to $`H=0,\ Z<0`$ at equality in that ratio, the negative node. This is [R, §6] under simultaneous negation of $`u,B,C`$, fixing Z. In particular $`(H,Z)`$ are nonsingular coordinates in $`(u,BC)`$ along this continuation. At $`H=0`$ the angular ratio hits a simple root, with both $`\rho`$ and $`-u`$ positive.

**Lemma 3.** At each fixed Taylor order in $`\alpha`$, the formal series in $`\epsilon`$ of Lemma 2 are Laurent polynomials in $`v'`$ with coefficients analytic near $`\epsilon=0`$ for fixed $`e>0`$. These coefficients continue for $`0<\epsilon\le1`$ and through $`e=0`$ near $`\epsilon=1`$, uniformly along the interpolation. This applies also to each fixed $`\alpha`$-coefficient of a convergent analytic substitution in the original graph variables near the cut.

**Proof.** At order zero use (11), (15), with

```math
           (H,Z)=(e^\nu H_*,-\epsilon^2)
```

in (16) for the small-edge w. Since C in (15) is nonzero for $`\epsilon>0`$, the change between the two scalar equations of (15) and those for H,Z is invertible away from zero. The asserted branch therefore has the stated continuation. At $`\epsilon=0,\ e>0`$, use the elementary pivots of Lemma 2 instead.

For a higher order in $`\alpha`$, move all known terms to the right. Only finite Laurent expressions occur in these forcings. Indeed a factor $`l_i^j`$, even after the divisions in (13), has order tending to infinity with j. At each prescribed order the analytic graph and logarithm expansions use only finitely many derivatives: the unscaled deviations of X,Y have strictly positive $`\alpha`$-order, the graph remainders come with powers of $`\tau`$, and the constant limiting W's are fixed. The powers divided out in (12)–(13) are fixed or have already been canceled.

The unknown terms solve the linearization of (11) with these forcings, including the linearization of (14). In detail, the newly computed negative X and positive Y modes in (12) have no unknowns on their right. The new A's are fixed by the zero equations, and the U equations read $`\mathcal U_i=-Mw_i`$ up to known terms at this order. Equations (13) determine all w modes of absolute index at least two. In (14) the only remaining unknown is then $`[w_i]_{-1}`$, with coefficient $`-M\epsilon`$: the zero-order U has no modes below $`-1`$, and the first positive $`\mathcal X_i`$ coefficient is prescribed. The two lowest graph equations (modes zero and one) give the new mean and first positive mode of w. These systems have the invertible matrices just checked, one of them constant. The other action modes and the scales now follow, the scales by division by $`\epsilon`$. In particular the new solution has finite Laurent support.

All the operations are analytic along the indicated path. Near $`\epsilon=0`$ for fixed positive e there are at worst finite poles from division by $`\epsilon`$. They are removable: the formal solution of Lemma 2 solves the same systems order by order, and over Laurent series in $`\epsilon`$ these systems have the unique solution just obtained. Compactness of the interpolation and the fact that the limiting pivots are independent of the interpolant give the uniform version. The substitution statement follows by the same finite expansions. $`\square`$

**The continued system at $`e=0,\epsilon=1`$.** From now on equalities there are formal in $`\alpha`$, obtained by this coefficientwise continuation. At this endpoint (12) again eliminates positive Y and negative X, to **all** orders. In (13) the modes of absolute index at least two on the left disappear because even after division there is a factor $`e^\nu`$ left. The crossed terms on the right disappear as well. In the graph equations all corrections in (5) disappear, including after their fixed powers of $`\alpha`$ have been canceled, and all terms $`\tau A_i`$ in X,Y disappear. Consequently

```math
 \begin{gathered}
   U_i=-M W_i,\qquad W_i=u_i+B_iv'+C_i/v',\\
   [W_i^\nu]_0=x_{i+1}-Mx_i,\qquad C_i[W_i^\nu]_1=-\alpha^{\nu+1},\\
   X_i=x_i-[W_i^\nu]_+/M,\qquad Y_i=x_{i+1}+[W_i^\nu]_- .
 \end{gathered}                                                      \tag{17}
```

Here the product relation is just (14) for the original scaled variables, using $`\partial X_i`$ and $`U_i`$. In particular $`C_i=\alpha^{f_i}/M`$ and $`[W_i^\nu]_1=-M\alpha^{d_i}`$ from the prescribed normalization. On edge zero, $`W_0`$ is **exactly** $`\alpha`$ times the polynomial in $`v',1/v'`$ given by (15) at $`e=0,\epsilon=1`$: the equation for $`W_0/\alpha`$ in (17) with fixed $`C_0/\alpha`$ has no $`\alpha`$-dependence and the solution is nonsingular there. On edge one the pair $`u_1,B_1 C_1`$ uses its regular branch at $`H=x_0-Mx_1\ne0,\ Z=0`$. Thus (17) contains no remaining dependence on the interpolation.

### 5. A polynomial and a regular germ

Define $`G(x,y,Z)`$ as in [R, (14)–(15)]:

```math
    G={\rm ct}\,P\big(x-[W^\nu]_+/M,W\big),\qquad
    H=y-Mx,\quad Z=C[W^\nu]_1 ,
```

where W is as in (16). At nonzero H start with the usual real branch at $`Z=0`$, and for $`H=0,\ Z<0`$ in the next calculation take the negative node. The constant term sees B,C only through $`BC`$. By [R, §3] on the regular one-edge center,

```math
                           G(a,a,Z)=0                               \tag{18}
```

as an analytic germ at $`Z=0`$.

For two edges use the variation identity [R, (12)], valid for every fixed small physical t. At fixed $`Z`$, differentiating along the interpolation gives

```math
 \frac{d}{d\theta}\left(D_2+\int_0^{ct\tau Z}\phi_2(s')\,ds'\right)
                 =-\sum_{i=0}^1
                       [\dot K(t X_i,s_*+c\tau W_i)]_0.             \tag{19}
```

Here $`\theta\in[0,1]`$ is the interpolation parameter, and $`D_2`$ along the interpolation means the stationary action of [R, (5)]. At fixed $`I,J`$, $`\dot S`$ equals the partial $`\dot K`$ evaluated at the stationary s, so that (19) uses the original K **before** differentiating any root. The area and sign in (19) are those of (8)–(9).

Divide by $`\tau^N`$, substitute (9), and integrate the right side from zero to one. For each $`e>0`$ and each fixed coefficient in $`\epsilon`$, the result vanishes at an unbounded sequence of n, hence at a sequence $`\alpha=\delta_n/e\to0`$, by equality of the measured central data and the whole central exponent functions. It is analytic in $`\alpha`$ at zero by Lemma 2: after division the integrand uses an analytic function

```math
          \tau^{-N}\dot K(tX,s_*+c\tau W)=P(X,W)+O(\tau)
```

in the scaled variables. Thus it vanishes identically as a germ for each coefficient. Now take a fixed $`\alpha`$-coefficient. By Lemma 3 its $`\epsilon`$-series converges near zero and can be continued to $`\epsilon=1`$, and then to $`e=0`$. This is legitimate also after integration over the interpolation by the uniformity in that lemma. The continued identity uses just (17) and P. It reads

```math
       G(a,Ma,-\alpha^{\nu+1})+G(Ma,a,-\alpha^{\nu+1})=0 .           \tag{20}
```

In particular we have not assumed that (19) is available at a fixed noninfinitesimal area, nor that any radius in $`\epsilon`$ is uniform in e.

The first term of (20) is a polynomial in $`\alpha`$ by the small-edge description after (17). The second is an analytic germ in $`-\alpha^{\nu+1}`$. Thus both are polynomials in that variable. On the regular ray this conclusion continues along all $`Z<0`$ by the branch in §4. On the nodal ray, by scaling of (16) at $`H=0`$, it already holds for **all** $`Z<0`$. This is the replacement for the separation by indecomposable covers needed for two regular off-diagonal rays in [R, §5].

### 6. Comparing degrees at the boundary of the sector

For clarity we spell out how the boundary ray enters the last step of [R]. Negate $`u,B,C,x,y`$ simultaneously to work on its positive sector, including the boundary node: Z is unchanged and G is multiplied by $`(-1)^N`$. The three pairs $`(1,1),(1,M),(M,1)`$ now have H respectively positive, zero and positive. Use the expansion at the positive node [R, (23)–(24)]

```math
 \begin{aligned}
  \rho^2=\sigma(H,Z)&=\sum_{j\ge0} c_j H^j(-Z)^{(2-\nu j)/(\nu+1)},
                     && c_0>0,\quad c_1\ne0,\\
  G(x,y,Z)&=\sum_{j\ge0}(-Z)^{(N-\nu j)/(\nu+1)} G_j(x,y),\\
  G_{xy}&=\tfrac M4\partial_Z(\sigma G_Z).
 \end{aligned}                                                      \tag{21}
```

These are local analytic identities at $`x=y=0,\ Z=-1`$, and $`G_j`$ is homogeneous of degree j in x,y. They follow from the axisymmetric wave identity in [R, §6]. In particular the last line of (21) does not require either ray to avoid the node.

By (18), $`G_j(1,1)=0`$ for every j. Moreover the polynomial conclusion of §5 gives

```math
     G_j(1,M)=G_j(M,1)=0
                       \quad\text{if }N-\nu j\notin(\nu+1)\mathbb Z_{\ge0}.
                                                                         \tag{22}
```

Indeed for $`s'>0`$, $`G(s'x,s'y,-1)=(s')^{N/\nu}G(x,y,-(s')^{-(\nu+1)/\nu})`$. This is true also on $`H=0`$ because it uses the same side's node for every $`s'`$. Thus on the two off-diagonal rays only the powers allowed by (22) occur.

We include the four-degree argument to specify exactly the needed restrictions. If the series is nonzero let j be its first nonzero degree. By the diagonal condition $`j\ge1`$; by (21) and that condition

```math
           G_j=b'(y^j-x^j),\qquad b'\ne0,\qquad
                 d'=N-\nu j\in(\nu+1)\mathbb Z_{\ge0},
```

using (22) for the last assertion. The identical argument at degree $`j+1`$ forces $`G_{j+1}=0`$, since that exponent is not allowed. If $`d'>0`$, the symmetric part of $`G_{j+3}`$ has mixed derivative

```math
    \frac{M(1+M)b'c_1}{8}\frac{d'(d'+1-2\nu)}{(\nu+1)^2}
                        (y-x)(y^j-x^j)
```

by (21). The coefficient is nonzero, but the symmetric part vanishes at all four corners of $`[M,1]^2`$: the degree $`j+3`$ is forbidden as $`\nu+1\ge4`$. Integration gives a contradiction.

Thus $`N=\nu j`$; the polynomial $`b'\{(MX+W^\nu)^j-X^j\}`$ gives exactly this G term with no others, since X has no negative modes and $`MX+W^\nu`$ no positive modes. Subtracting it leaves zero G by the same lowest-degree argument. A polynomial with zero G throughout the patch is zero: undo the local change of variables (16), obtaining a polynomial identity in $`u,BC,y+Mx`$, and put $`B=C=0`$. This proves that P itself is precisely the indicated gauge polynomial, with $`j\ge2`$.

As in [R, §8], a symplectic normal-chart gauge with generating term $`\pm b'I^j`$ cancels the discrepancy, since it adds the corresponding difference of single-variable primitives to S. The procedure repeats to all weights. The gauge converges by restricting the difference of first projected derivatives to any regular ray $`I=-\tau^\nu,\ J=-d''\tau^\nu`$, with $`d''>0,\ d''\ne M`$; their convergent expansions there give the formal gauge derivative evaluated at $`-\tau^\nu`$. Thus the actual K germs agree after the gauge. The chart transport of [R, §8] now gives the claimed analytic conjugacy along the marked set, with the stated reversal alternative. $`\square`$
