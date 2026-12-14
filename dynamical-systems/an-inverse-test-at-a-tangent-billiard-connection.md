# An inverse test at a tangent billiard connection
## Two excursions, one trace, and a logarithm that cannot be algebraic

*Research draft. Not externally reviewed or formally verified.*

> **导读**　最长的周期多边形靠近一条双曲周期轨时，可以长久停留，偶尔离开并返回。离开的路线若与回去的路线相切，原先用来描述这次远行的两个坐标就在极限处失效。本篇仍然能从周长恢复动力学，允许任意有限阶相切，并且逐阶造出确有这种相切的解析桌面。
>
> 只用一串每圈远行两次的标号，每个标号旁再量一串更近的最长周长。第二层只为了读一个数：这一圈的线性化矩阵的迹。两次远行的和由第一层给出，迹再给出两个混合导数的积。难处在于先从整数时间的观测恢复一个二维开集上的和，还要处理其中一次远行正好撞上奇异方向的情形。这里保留一条假设：原周期轨的局部正规形并非恰好线性。最后恢复的是周期轨和整条优选接轨附近的解析动力学，不是一般意义的桌面形状。

### 1. One sequence of centers

For a bounded planar strictly convex billiard with regular real analytic boundary, use a positive boundary parameter of period one. Let $`L_{P,Q}`$ be the **maximum** perimeter among Q-step inscribed polygons of winding P, with parameter increments in $`[0,1]`$. We use the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$ for $`0<P<Q`$.

Fix a reduced $`v=p/q`$. Define

```math
 \begin{gathered}
 0<b<q,\quad pb\equiv-1\bmod q,\quad h=(1+pb)/q,\\
 P=p(2n+1)+2h,\qquad Q=q(2n+1)+2b .
 \end{gathered}                                                       \tag{1}
```

Thus $`qP-pQ=2`$ and P,Q are coprime, by unimodularity and the odd factor $`2n+1`$. At each such center let $`0<B<Q,\ PB\equiv-1\bmod Q,\ H=(1+PB)/Q`$. Take any unbounded set of positive integers n and, for each, any unbounded set of positive integers m, allowed to depend on n. Measure only

```math
                            L_{mP+H,mQ+B}.                           \tag{2}
```

For example the centers for the diameter are $`(2n+3,4n+4)`$. There is no other sequence of centers, and their own lengths are not extra input.

**Theorem 1.** Assume at v:

1. There is a unique maximizing orbit, counting cyclic shifts once, and it is hyperbolic.
2. There is a unique increasing minimizing connection modulo time and lift, as in §2. **Transversality is not required.**
3. The symplectic normal form of the local q-step return is not linear. There is no specified first nonzero order.

Within this class the data (2) determine the analytic symplectic dynamics as a germ along the compact union of the periodic orbit and the whole connecting orbit, up to overall reversal. This means an analytic diffeomorphism between neighborhoods, taking one marked invariant set onto the other and conjugating the collision maps symplectically, or conjugating one to the inverse of the other anti-symplectically. Finitely many initial n can be discarded. Equality of data can be weakened to differences

```math
                      O_{n,C}(e^{-Cm})\qquad(C>0)
```

on each inner set, without uniformity in n.

In fact the central lengths alone determine the local q-step normal form under assumptions 1–2, and hence test assumption 3. In this assertion, if the central lengths are given directly, errors $`O_C(e^{-Cn})`$ in their comparison are permitted for every $`C>0`$. We will use the inner measurements only to recover the central length and **one trace** for each retained n.

**Theorem 2.** For every odd integer $`\nu\ge3`$, real analytic positively curved tables satisfying all three assumptions occur at $`v=1/2`$ with tangency of order $`\nu`$: the first nonzero term of the separation between the two invariant curves has degree $`\nu`$. Such tables can be taken arbitrarily close to any noncircular ellipse in the smooth topology.

**Inputs and comparison.** We use the following companion arguments, in each case only as specified:

* [W, *The winding factor in the marked length spectrum of a convex billiard*](the-winding-factor-in-the-marked-length-spectrum-of-a-convex-billiard.md), Theorem 1 and (11);
* [P, *The prefactor in the marked length spectrum of a convex billiard*](the-prefactor-in-the-marked-length-spectrum-of-a-convex-billiard.md), §§2, 4, 7;
* [C, *Recovering a whole chain of saddle connections from maximal marked lengths*](recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md), the localization and chart arguments in §§2–3 and 8.

For one saddle, [C] recovers the gluing data under transversality and nonlinearity, using three sequences **without** inner sequences. Here the trace replaces an orientation test, and a real blowup of the graph accommodates singularities of its projection. In particular we cannot invoke the regular implicit system [C, (10)] at a tangency.

For related analytic rigidity problems see the discussion in [C, §1], [Osterman, Theorem A](https://arxiv.org/pdf/2208.12244#page=4) on dispersing billiards and the [addendum](https://www.aimsciences.org/article/doi/10.3934/jmd.2024014). Work of Kaloshin, Leguil and Zhang on convex billiards is described in [Zhang's workshop abstract](https://jingzhou2333.github.io/WorkshopDSMP2025/talk/) and [Fierobe, Kaloshin and Sorrentino, §1.3(iv)](https://link.springer.com/article/10.1007/s00039-026-00760-2). We have not compared the exact hypotheses or proofs with a full original manuscript of that work. No priority claim or general shape rigidity is intended.

### 2. A singular graph

List the lifts of the maximizing sites in increasing order as $`a_j`$, with $`a_{j+q}=a_j+1`$. One step advances p indices. An increasing minimizing connection in gap zero is a path z minimizing the excess negative-length sum with

```math
 z_{iq+j}-ip\longrightarrow
   \begin{cases}a_{jp}&(i\to-\infty),\\a_{1+jp}&(i\to+\infty)\end{cases}
                 \qquad(0\le j<q).
```

The sum subtracts $`q\beta(v)`$ per q edges; the equivalent nonnegative normalization in [P, (7)] changes it by a fixed end term. Our uniqueness concerns these minima only, modulo replacing $`z_i`$ by $`z_{i+q}-p`$; the other gaps are equivalent under time and spatial shifts. These paths reflect, minimize on each finite segment and are strictly ordered, by [P, §2].

With area $`dX\wedge dY`$, write the hyperbolic normal form of the q-return at the base phase as

```math
 \begin{gathered}
        (X,Y)\mapsto(Xe^{-\Phi(I)},Ye^{\Phi(I)}),\quad I=XY,\\
        \ell=\Phi(0)>0,\qquad \mu=e^{-\ell},\qquad
        H_0(I)=\int_0^I\Phi(u)\,du,\quad \Omega(I)=H_0(I)-\ell I .
 \end{gathered}                                                       \tag{3}
```

This is Moser's analytic normal form, in the convention of [C, §3]; see [De Simoi, Kaloshin and Leguil, p. 18](https://arxiv.org/pdf/1905.00890#page=18). Choose both positive axes towards increasing boundary parameter; this is consistent with area by the sign of the twist. Fix a representative of z. The excursion of $`2Rq+b`$ steps from $`-Rq`$ to $`Rq+b`$, for a sufficiently large fixed integer R, has chart offset $`2Rp+h`$. Use coordinates on its graph

```math
       (I/w,w)\longmapsto(u,J/u),\qquad r=\log w,\qquad s=\log(-u).
```

Indeed the outgoing cut tends along the positive Y axis and the incoming cut along the negative X axis. At the connecting cuts $`I=J=0,\ r=r_*,\ s=s_*`$. We have

```math
       dI\wedge dr=-dJ\wedge ds,\qquad
       dS=r\,dI+s\,dJ,\qquad S|_{(I,r)=(0,r_*)}=0,                           \tag{4}
```

where S is first an analytic function on the graph parametrized by $`(I,r)`$. In regions where $`J_r\ne0`$ write $`S(I,J)`$ in the two action variables; subscripts 1 and 2 then mean differentiation in these two variables. The function on the graph is single-valued; the projection to $`I,J`$ need not be regular at the limiting cut.

A transverse connection has $`J_r(0,r_*)\ne0`$. At tangency the graph instead has coordinates $`(I,s)`$. Put $`z=s-s_*`$, using z now for a scalar displacement. There is a germ K with $`dK=r\,dI-J\,ds,\ K(0,s_*)=0`$, and $`S=K+Js`$. Write $`J=\mathcal J(I,s),\ r=\mathcal R(I,s)`$. We claim

```math
 \begin{aligned}
  \mathcal J(I,s_*+z)&=M I+D z^\nu
                           +O(I^2+|I z|+|z|^{\nu+1}),\\
  \mathcal R(I,s_*+z)&=r_*-M z+O(|I|+z^2),
 \end{aligned}                                                       \tag{5}
```

where $`M,D>0`$ and $`\nu\ge3`$ is odd. All such expansions below come from analytic germs, so the indicated orders can be used in analytic substitutions.

First, $`s_r\ne0`$ by invertibility at tangency, and in fact $`s_r<0`$. The tangent field along the connection, in the common direction of the two invariant curves, has boundary displacements of one strict sign. Indeed it decays exponentially at both ends by (3). It is therefore in the kernel of the bounded nonnegative tridiagonal Hessian on square summable displacements, using minimization on finite intervals. Taking coordinatewise absolute values cannot increase the quadratic form, since all neighboring entries are strictly negative. Its absolute value is also in the kernel, and a zero component would force both neighbors zero; a change of sign across an edge would have given strict decrease. At the first cut increasing r increases position on the unstable axis, and at the terminal cut increasing s decreases position on the stable axis, proving the sign. Now $`M=-\mathcal R_s=\mathcal J_I>0`$ at the cut by (4).

For the remaining assertion, compare the terminal unstable curve with the pure incoming stable curve, using the physical boundary position x as parameter near this cut. Both are graphs. Splice the past and future at that x. Their excess action B has derivative in x equal to the unstable momentum minus the stable momentum, by the generating equations and exponential convergence of the tails. The splice has a minimum at the cut, strict locally by uniqueness: an equal value gives another minimizing connection, and the shifts of the chosen connection are locally isolated. These derivatives are analytic. At fixed x the derivative of physical momentum in Y is $`1/x_X>0`$ in the local canonical chart, so that the momentum difference is Y times a positive analytic unit. At $`I=0`$ on the excursion, $`Y=\mathcal J(0,s)/u`$, and at the cut $`dx/ds=x_X u<0`$. Consequently the derivative of B with respect to s is $`\mathcal J(0,s)`$ times a positive analytic unit. Its first term has odd degree and positive coefficient. Tangency excludes degree one, proving (5). This argument neither assumes a quadratic opening nor postulates a finite contact order.

Reversing a segment uses the anti-symplectic interchange $`(X,Y)\mapsto(-Y,-X)`$ after inversion. This exchanges r with s, I with J, and leaves (3) in its given form. In (5) it replaces M by $`1/M`$. We allow this operation in discussing the two-excursion word: the reversed cyclic order is the same up to a shift, its stationary value is unchanged, and so is the trace. Thus at tangency we can arrange $`M\le1`$. We do not exclude $`M=1`$ or $`M=\mu`$.

### 3. Centering and the two closing equations

Write

```math
      k=n-2R,\qquad t=\mu^k,\qquad
      a=-\exp(r_*+s_*)<0,\qquad
      D_n=-L_{P,Q}-Q\beta(v)-2\beta'_+(v)/q .                      \tag{6}
```

The localization in [C, §2] does not require transversality. Every maximizer at (1) makes two excursions, each converging to the graph point above, separated by $`k_0,k_1`$ local returns with $`k_0+k_1=2k+1`$ and both $`k_i\to\infty`$. To recall why, repeat the polygon q times and sample at every q steps after subtracting p per block. Its block drift is two. Successive gap crossings are widely separated and converge on any fixed window to minimizing connections [P, Lemma 5]. Uniqueness lets us normalize the crossing of the second gap by shifting the time by b and the lift by h, since $`1+bp=qh`$. At the third crossing the shift is twice this by periodicity. Cutting out R blocks on each side gives the stated counts. Monotonicity between cuts and pinned uniqueness put the local pieces in the normal chart. Conversely, small closing solutions at these two graphs with long waits give actual competitors: the total offset is the prescribed P and the intermediate local iterates stay inside the boxes by (3).

Use cyclic indices $`i=0,1`$. The i-th excursion carries $`I_i`$ to $`I_{i+1}`$; the long wait at $`I_i`$ is just before that excursion. Matching means

```math
             \log(-I_i)+k_i\Phi(I_i)=r_i+s_{i-1},                   \tag{7}
```

with all variables on the graphs, since $`I_i=u_{i-1}w_i e^{-k_i\Phi(I_i)}`$. The centered action of the closed orbit is

```math
     \sum_i\{I_i(\log(-I_i)-1)+k_i H_0(I_i)\}
                              -\sum_i S(I_i,I_{i+1}).              \tag{8}
```

Here a branch value of S on the graph suffices even at a singular projection. In fact the primitives of terminal minus initial $`Y\,dX`$ are $`H_0-I\Phi`$ on a local return and $`Ir+Js-I-S`$ on an excursion, by differentiation. The original one-form in position and momentum differs by an exact form in the chart, so corrections telescope. The constant per return is $`q\beta(v)`$; the remaining constant after centering is zero by taking large n on maximizers, where (8) tends to zero by (7) and $`D_n\to0`$ by convexity. When $`J_r\ne0`$ on both edges, (7) is exactly stationarity of (8) in $`I_0,I_1`$.

On any of these closing solutions near the two cuts put $`t_i=\mu^{k_i}`$. First $`I_i=O(e^{-\ell k_i/2})`$, and then $`I_i\sim a t_i`$ by (7). At tangency, $`|s_i-s_*|^\nu=O(t_0+t_1)`$ by (5). Thus

```math
       S(I_i,I_{i+1})=r_* I_i+s_* I_{i+1}+o(t_0+t_1)
```

by $`S=K+Js`$ and (5). This holds directly at regular cuts. Consequently (8) is

```math
                    -a(t_0+t_1)+o(t_0+t_1).                        \tag{9}
```

We will construct a closing solution with waits $`k,k+1`$. It follows then that maximizing polygons have just these waits, up to cycling: deviations are bounded by (9), and on bounded integer deviations $`\mu^{k_0}+\mu^{k_1}`$ has a strict leading gap away from the balanced pair.

To treat this pair set $`e_0=0,e_1=1`$ and let T denote an auxiliary waiting parameter. Define

```math
 \begin{aligned}
 F_i(I;t,T)&=I(\log(-I/t)-1)+e_i H_0(I)+T\Omega(I),\\
 \mathcal D(t,T)&=\operatorname{stat}\{F_0(X;t,T)+F_1(Y;t,T)
                                        -S(X,Y)-S(Y,X)\}.
 \end{aligned}                                                       \tag{10}
```

Here X,Y now denote the two scalar actions $`I_0,I_1`$. The stationary branch will be specified below. The physical substitution is $`T=k`$, and then $`\mathcal D(t,k)=D_n`$ by (8)–(9) once the claimed local existence and uniqueness are established.

### 4. Blowup at a resonant cut

We give a uniform calculation for a scaled parameter $`\theta`$. In the equations with $`I_i=t x_i`$, write the waiting contribution as

```math
        \log(-x_i)+e_i\Phi(t x_i)+\theta F(t,x_i)
                                   =r_i+s_{i-1}.                   \tag{11}
```

Here F is analytic near the two base values $`x_0=a,\ x_1=\mu a`$. We will use two versions, both giving (10):

```math
 \begin{array}{lll}
 {\rm (i)} & \theta=Tt,& F(t,x)=(\Phi(tx)-\ell)/t,\\
 {\rm (ii)}& \theta=c a^l Tt^l,& F(t,x)=(\Phi(tx)-\ell)/(c a^l t^l),
       \qquad \Phi(I)=\ell+cI^l+O(I^{l+1}),\quad c\ne0 .
 \end{array}                                                        \tag{12}
```

In (ii), $`l\ge1`$ and $`F(0,x)=(x/a)^l`$. In either case $`\mathcal D/t`$ has analytic waiting terms after rescaling; there is no $`\log t`$ left.

At a regular graph simply insert $`r_i=S_1,s_i=S_2`$ and apply the implicit function theorem, with parameters $`t,\theta`$, at $`a,\mu a`$. At a tangency, put $`\tau=t^{1/\nu}`$, $`s_i=s_*+\tau z_i`$. Use (11) first to solve for $`x_i`$, with parameters $`\tau,\theta,z_0,z_1`$ and $`r_i=\mathcal R(t x_i,s_i)`$. At $`\tau=\theta=0`$ the system is diagonal in x. The remaining equations are

```math
        x_{i+1}=\mathcal J(t x_i,s_*+\tau z_i)/t
                       = M x_i+D z_i^\nu+O(\tau).                  \tag{13}
```

In the absence of resonance, $`M\ne\mu`$, the two limiting real roots for z are nonzero and simple. There is a unique small continuation, analytic in $`\tau,\theta`$. Indeed (5) bounds the scaled z on any approaching solution, so the limiting equations catch them all.

Suppose now $`M=\mu`$. Then $`D z_1^\nu\to a(1-\mu^2)<0`$, so $`z_1\to z_*<0`$, but $`z_0\to0`$. To first order after solving (11) we have

```math
 x_1-\mu x_0 =
  \mu a\left\{\theta\big(F(0,a)-F(0,\mu a)\big)
                +(1+\mu)\tau(z_0-z_1)\right\}
                      +O((|\theta|+\tau)^2).                       \tag{14}
```

The error in (13) for the first edge is more precisely
$`O(\tau|z_0|^{\nu+1}+\tau|z_0|+t)`$, by (5).

For (i), put $`\theta=\tau u,\ \delta=\tau^{1/\nu},\ z_0=\delta Z`$. Divide the first equation (13), in difference form, by $`\tau`$. It is analytic in $`\delta,u,Z,z_1`$, and at $`\delta=u=0`$ gives

```math
               D Z^\nu=-\mu a(1+\mu)z_*<0 .
```

This is a simple real root; the other equation has its previous simple root independently at the limit. There is a unique real analytic solution near them. This includes every approaching solution with $`u\to0`$, since (13)–(14) first give $`|z_0|^\nu=O(\tau)`$, and then the limiting roots as above. In particular the actual $`T=k`$ is allowed.

For (ii) we need to pass from the region of integer observations to **fixed small positive** $`\theta`$. Use

```math
      \delta=(\theta+\tau)^{1/\nu},\qquad
      \alpha=\frac{\tau}{\theta+\tau},\qquad z_0=\delta Z.
```

Form the system in independent $`\delta,\alpha`$ by $`\tau=\alpha\delta^\nu`$, $`\theta=(1-\alpha)\delta^\nu`$. After division by $`\delta^\nu`$ the first difference equation is analytic. At $`\delta=0`$ it is

```math
         D Z^\nu=\mu a\{(1-\alpha)(1-\mu^l)
                                         -\alpha(1+\mu)z_*\}.      \tag{15}
```

The right side is strictly negative uniformly on $`0\le\alpha\le1`$. Thus the implicit functions exist in a neighborhood of that entire compact interval, by uniqueness and a finite cover. This joins $`\theta=0`$ to all sufficiently small fixed $`\theta>0`$ along real solutions for each small $`t>0`$. At zero it is precisely the branch selected in (i). This choice of side in (ii) is important; the opposite sign could cause a cancellation in (15).

On all the branches just used the graphs over $`I,J`$ are regular at positive small t, and

```math
                      t\,\|\nabla^2 S\|=o(1)                      \tag{16}
```

as $`t,\theta\to0`$ in the indicated regions. Indeed at a tangent cut the derivatives are bounded by a constant times $`1/|\mathcal J_s|`$. The denominator is comparable to $`\tau^{\nu-1}`$ on a nonresonant edge, and to $`(\tau\delta)^{\nu-1}`$ on the resonant one: the additional $`O(t)`$ in the derivative is negligible even there since $`\tau/\delta^{\nu-1}\le\delta`$. For fixed small positive $`\theta`$ the left side of (16) also tends to zero as $`t\to0`$; both roots in (13) at that $`\theta`$ are nonzero. In (i) the estimates include a neighborhood of $`u=0`$. All claims involving real powers in these arguments are for positive physical t, with analytic extensions in the stated root variables.

This proves existence and uniqueness for the balanced pair and therefore proves the conclusion following (9). Moreover, the Hessian $`\mathcal H`$ of the critical expression (10), taken in X,Y, has $`t\mathcal H`$ close to $`\operatorname{diag}(1/a,1/(\mu a))`$ by (16) and (11). It is nonsingular.

**Trace.** Put

```math
                       A_0=S_{12}(X,Y),\qquad A_1=S_{12}(Y,X).
```

They are nonzero, since $`S_{12}=1/J_r`$ on a regular patch. The step from the action pair $`(X,Y)`$ to the next pair $`(Y,X')`$ is given by

```math
                 F'_1(Y;t,T)=S_2(X,Y)+S_1(Y,X').
```

At $`T=k`$ it describes the true motion from one outgoing cut to the next. Differentiate it, and then the reversed step. The two matrices, in order, are

```math
     \begin{pmatrix}0&1\\-A_0/A_1&\mathcal H_{22}/A_1\end{pmatrix},
     \qquad
     \begin{pmatrix}0&1\\-A_1/A_0&\mathcal H_{11}/A_0\end{pmatrix}.
```

Since $`\mathcal H_{12}=-(A_0+A_1)`$, their product has determinant one and trace

```math
                \mathcal T(t,T)=2+\frac{\det\mathcal H}{A_0A_1}.     \tag{17}
```

For a regular limiting cut the two factors have the same limiting sign. At a tangency both are negative by (5), since $`S_{12}=\mathcal R_s/\mathcal J_s`$ and the leading odd-power derivative dominates. By (16)–(17), $`\mathcal T(t,k)\to+\infty`$. Thus each sufficiently late center has a unique hyperbolic maximizing orbit, without any assumption about connections at that center.

### 5. Extending the information from the samples

We detail the order of the inferences, since the two arguments in (10) are not data supplied by the experiment.

**At fixed n.** The inner lengths first give $`\beta(P/Q)`$ by continuity. Taking the next difference quotient from the right gives its one-sided derivative. By [W, Theorem 1] at this center, its tangent excess in $`\beta`$ at the inner marking, times $`mQ+B`$, is comparable to $`e^{-m\ell_n}`$, where $`\ell_n>0`$ is the expanding exponent for Q steps. Indeed the rotation increment is $`1/(Q(mQ+B))`$ and the coefficient in [W, (2)] is $`\ell_n/Q^2`$. Hence the logarithmic rate on the retained subsequence gives exactly $`2\cosh\ell_n=\mathcal T(t,k)`$. The allowed errors in (2) do not affect any of these limits.

**At the original rational.** The central lengths give $`\beta(v)`$ and $`\beta'_+(v)`$ by continuity and the right difference quotient, since $`P/Q-v=2/(qQ)`$. Formula (9) gives

```math
                    D_n\sim -a(1+\mu)e^{-k\ell}.
```

Thus we know $`\ell`$ by rate and a by prefactor, after fixing R large and common for two tables in the comparison. The representative in the gap can be chosen independently: translation in block time rescales w and u inversely. No bound on a suitable R is being inferred from finite data.

**Independent variables.** In case (i) both $`\mathcal D(t,T)`$ and $`\mathcal T(t,T)`$ are analytic functions of

```math
              s=t^{1/N},\qquad u=Tt^\gamma                         \tag{18}
```

near zero, allowing a fixed finite pole in s for $`\mathcal T`$. At a regular cut take $`N=1,\gamma=1`$; at a nonresonant tangency take $`N=\nu,\gamma=1`$; at a resonant tangency take $`N=\nu^2,\gamma=1-1/\nu`$. This follows from the explicit substitutions above: for (10) use $`S=K+Js`$ in the tangent chart (with s there denoting the original logarithmic coordinate), and for (17) the possible denominators are powers of the root variable times analytic units, by the simple nonzero roots and (16). In particular $`N\gamma`$ is a positive integer.

When comparing two tables, arrange common variables (18) by using a common multiple for N and the smaller $`\gamma`$. Substituting $`T=k`$ yields a convergent Laurent expansion in s with polynomial coefficients in k, one power $`k^j`$ from each $`u^j`$. At any order only finitely many terms occur; after truncation the error has an extra power of s times at most a polynomial in k. This follows also by ordinary Taylor remainders, after clearing a fixed pole. A first distinct polynomial cannot be hidden by that error on any unbounded subsequence. The map from the two-variable series to these polynomial coefficients is injective: at fixed degree in s and k the starting monomial is unique. Hence the two analytic functions coincide for small positive t and $`|Tt^\gamma|`$ small. For $`\mathcal D`$ this inference needs only the central lengths, and survives the errors stated in Theorem 1. There is no separate laboratory variation of the waiting time.

**The first nonlinear term.** Differentiation at the critical value of (10) gives

```math
        \mathcal D_T=\Omega(X)+\Omega(Y),\qquad
        -t\mathcal D_t=X+Y                                         \tag{19}
```

with the other variable fixed. If $`\Phi`$ is constant the first derivative is zero identically. Otherwise at $`T=0`$ it is asymptotic to

```math
                   \frac{c}{l+1}\,a^{l+1}(1+\mu^{l+1})t^{l+1}.
```

Thus whether there is nonlinearity, and in that case its first order l and coefficient c, are known from the central lengths. With these common values use (ii) in (12). The identities of the analytic functions just proved extend to every sufficiently small positive $`\theta`$ for each sufficiently small fixed t: start at $`\theta=0`$ and use §4 and the real analytic identity principle. This argument for $`\mathcal D`$ is independent of the one for $`\mathcal T`$.

**The higher terms.** For fixed small $`\theta>0`$, the limits x,y of $`X/t,Y/t`$ solve

```math
 \begin{aligned}
       \log(-x)+\theta(x/a)^l &=\log(-a),\\
       \log(-y)+\ell+\theta(y/a)^l &=\log(-a).
 \end{aligned}                                                       \tag{20}
```

The ratio $`r=y/x`$ varies on an interval, since $`(\log r)'(0)=1-\mu^l>0`$. It is near $`\mu`$ but strictly larger. On a sufficiently small interval the two ordered edges thus miss every singular limiting line of either table.

Write $`U(X,Y)=S(X,Y)+S(Y,X)`$ using the regular branches. For positive small t and rescaled arguments $`x',y'`$ near a fixed pair x,y in (20), $`U(tx',ty')`$ has a convergent expansion in rational powers of t. The coefficients are homogeneous in $`x',y'`$ under positive scaling, of degree the respective exponent. On writing $`x'=-v,\ y'=-vr,\ v>0`$, each coefficient is $`v^\alpha`$ times a real analytic **algebraic** function of r. To verify this at a tangency, solve

```math
           t y'=\mathcal J(t x',s_*+t^{1/\nu}z)
```

after division by t. The leading root satisfies $`D z^\nu=y'-M x'\ne0`$; successive coefficients are obtained with denominator $`\nu D z^{\nu-1}`$ by addition and multiplication of earlier coefficients and polynomials in the arguments. Substitute in $`K+Js`$. The reverse edge works identically. Uniqueness of the nonzero real leading root ensures these branches agree with §4. At a regular cut ordinary Taylor expansion suffices. The homogeneity follows also by rescaling t. In all cases the linear term of U is $`\log(-a)(X+Y)`$.

Compare two candidate tables. The two central costs in (10) agree. Suppose their functions $`\Phi`$ differ first by $`d I^j`$, $`j>l,\ d\ne0`$, or take $`j=\infty`$ if there is no such discrepancy. Let $`\alpha>1`$ be the first differing exponent in U with nonzero coefficient $`v^\alpha G(r)`$, or infinity if none. The comparison is on an open angular interval as above. For finite j the first change in the waiting terms of (10), with $`T=\theta/(c a^l t^l)`$, has order $`t^{j+1-l}`$ and coefficient

```math
                \frac{\theta d}{c a^l(j+1)}(x^{j+1}+y^{j+1}).        \tag{21}
```

This order and coefficient use the difference in $`\Omega`$; the extra return contributes only at a higher order.

For clarity, to compare stationary **values**, interpolate the two critical expressions by a straight segment on this angular patch. After division by t in the rescaled variables the common limiting critical equations (20) have invertible diagonal derivative. Thus the critical solutions exist uniformly on the segment and have limits x,y. Differentiating the value along it only differentiates the expression at its critical point. Hence a strictly earlier nonzero discrepancy in either term is impossible, since the indicated leading coefficients cannot vanish identically on the interval. In the equal finite case $`\alpha=j+1-l`$, divide (21) by $`(-x)^\alpha`$. Equality would make

```math
                 \theta(x/a)^l=\frac{\log(r/\mu)}{1-r^l}            \tag{22}
```

algebraic in r, by (20) and the nonzero factor $`1+r^{j+1}`$. But no branch of $`\log(r/\mu)`$ is algebraic on such an interval: continuation around zero gives infinitely many values at a regular base point, impossible for a nontrivial polynomial relation. This proves equality of the entire normal forms, and also of U on these patches by the convergent expansions. Only the central lengths have been used to this point.

### 6. From one trace to two graphs

Assume now that $`\Phi`$ is nonconstant. We can use the common $`\Phi`$ in (19) to identify X,Y separately. For fixed sum, the derivative of $`\Omega(X)+\Omega(Y)`$ with respect to X is $`\Phi(X)-\Phi(Y)`$. On a sufficiently short negative interval $`\Phi`$ is strictly monotone. The ordering $`X<Y<0`$ holds by (20). Therefore the two solutions agree, not just their leading terms. They cover an open set in the action plane: differentiating the two stationarity equations with respect to $`\log t,T`$ at fixed X,Y gives rows

```math
                        (-1,\Phi(X)-\ell),\qquad
                        (-1,\Phi(Y)-\ell),
```

linearly independent. The Hessian is invertible by (16). We may work on a connected open image approaching the origin by taking a small open interval of positive $`\theta`$ with compact closure in the preceding patch and all sufficiently small t.

On that image $`\mathcal H`$ is known, using U. Equivalently, one could first read the gradient of U from stationarity and then differentiate on the open image. From (17) we have

```math
               A_0+A_1=U_{12}(X,Y),\qquad
               A_0A_1=\frac{\det\mathcal H}{\mathcal T-2}.          \tag{23}
```

Thus the unordered pair of **functions** is determined. It is not merely that there are two choices at every point: the product of the two differences from a candidate first function vanishes identically, so one factor vanishes identically by real analyticity on a connected domain. Transpose the second system if necessary. We have equality of $`S_{12}`$ and $`\widetilde S_{12}`$ on this image and on its transpose. The symmetric sums remain equal. The next step is needed because the open sets might not contain even a single point of the diagonal.

**Extension through the singularity.** Choose the gauge at zero so $`r_*,s_*`$ agree in the comparison; their sum is known and a constant shift with opposite signs is allowed. Return to the analytic map on graph coordinates

```math
                       (I,r)\longmapsto(J(I,r),s(I,r)).
```

At either ordered edge on the open sets, take a small rectangle in $`I,J`$. Equality of the mixed derivatives implies that $`r-\widetilde r`$ is a function of I only there. Call it g locally. Thus

```math
                 J(I,r)=\widetilde J(I,r-g(I))                     \tag{24}
```

for an open interval of r at each such I. The graph functions here are analytic on fixed full neighborhoods of $`(0,r_*)`$; the r arguments approach $`r_*`$ and $`g(I)\to0`$ along the open patches as $`t\to0`$. Shrinking to late patches, (24) therefore extends at fixed I to a common interval around $`r_*`$ by analyticity in r. Different rectangles at this point are not assumed to have common choices of g.

Passing to the limit gives $`J(0,r)=\widetilde J(0,r)`$ on an interval. This analytic function has finite nonzero vanishing order $`\nu`$ at $`r_*`$, by (5) and $`s_r\ne0`$ at tangency or by taking $`\nu=1`$ in the transverse case. Differentiate (24) $`\nu-1`$ times in r and set $`r=r_*`$. The derivative with respect to the unknown shift is nonzero at zero. Thus all these local shifts, for both ordered edges, are restrictions of a **single analytic germ g at 0**, by the ordinary implicit function theorem. In particular they cannot be unrelated fractional powers on the two sides of a fold.

Equality of $`U_2`$ now gives $`s-\widetilde s=-g(J)`$ on the first open set. Hence in addition to (24),

```math
                    s(I,r)=\widetilde s(I,r-g(I))-g(J(I,r)).
```

Both identities hold as analytic germs by the identity principle, since the open set in the graph lies in the common domains and accumulates at the limiting point. They express exactly the allowed canonical gauge: multiplying Y by $`e^{g(I)}`$ and X by $`e^{-g(I)}`$ in the second normal chart adds g to r and subtracts it from s. No singular coordinate projection has been inverted at its singular point.

The rest is the gluing in [C, §8]. The common q-return gives a conjugacy on the periodic charts, transported to their phases. The common excursion gives agreement of its transports at the ends of the finite segment and along the two tails. The germ identities on the compact set give a conjugacy after shrinking. For the transpose choice use the same construction for the inverse dynamics with the anti-symplectic switch of §2. Increasing R on both sides if necessary composes both excursion maps with identical local returns, and does not change the comparison. This completes Theorem 1.

### 7. A smooth model of every odd contact

We now prove Theorem 2, first in the smooth category with the normal-form condition left aside, and then by an analytic perturbation keeping the contact. Use radians in this construction. Start with

```math
               \gamma(\theta)=(A\cos\theta,B\sin\theta),\qquad
               A>B>0,\quad c=\sqrt{A^2-B^2}.
```

The major diameter is the unique maximizing two-cycle and is hyperbolic: its radial maximum is nondegenerate, and the half-turn reduced generating function has half trace $`1-2r''(0)/r(0)>1`$ for the polar radius r at that maximum. Indeed in polar coordinates its mixed second derivative is $`-r(0)/2`$ and its equal pure entries are $`r(0)/2-r''(0)`$, giving the trace by the reflection equations.

For the increasing connection write $`\theta_j=j\pi+u_j`$. The family

```math
           \tan(u_{j+1}/2)=\frac{A+c}{A-c}\tan(u_j/2),
                              \quad 0<u_0<\pi                      \tag{25}
```

has the required two ends. Its chord from j to $`j+1`$ passes through the focus $`((-1)^jc,0)`$, as is seen by taking the two-dimensional determinant about that focus. For any competing path the two distances to this focus are $`A-c\cos u_j,\ A+c\cos u_{j+1}`$. Thus

```math
          2A-|\gamma(\theta_{j+1})-\gamma(\theta_j)|
                       \ \ge\ c(\cos u_j-\cos u_{j+1}),
```

with equality on (25). Summation proves minimization and a common excess $`2c`$. In particular along (25) the stable and unstable curves coincide locally. The derivative of (25) in the pin $`u_0`$ is positive at each site, with exponential decay on both tails.

Choose a particular pin $`u_*\in(0,\pi)`$ and take the corresponding connection. Its set of sites on the circle, together with the two diameter vertices, is closed, with every nondiameter site isolated. The even and odd sites lie in disjoint open semicircles. Take a smooth periodic nonnegative function $`\psi`$ with this zero set, flat there except at $`u_*`$, where its first nonzero term has degree $`\nu+1`$ and positive coefficient. For instance take a flat positive function on the complement by a converging bump sum and add a local nonnegative bump times $`(\theta-u_*)^{\nu+1}`$. Move the ellipse inward to

```math
                         \gamma_\epsilon=(1-\epsilon\psi)\gamma
```

with $`\epsilon>0`$ small. It stays positively curved. By [P, §7] this selects the chosen connection uniquely: the diameter stays maximizing, the old path is unchanged, and a new minimizing connector evaluated on the old table cannot cost more. In detail, along the fixed parameters of the new path each outward vertex derivative of the sum of its adjacent lengths has a uniform positive radial component, by reflection, the uniform interior step bounds and closeness of the tables. Integrating back to the old table shows that equality forces every interior site to belong to the zero set of $`\psi`$; end terms tend to zero. The zeroth site then belongs to an even translate of the chosen connection, and two old minimizers meeting there coincide by order. This proof uses values and first derivatives at the retained sites, not flatness at the exceptional one.

For clarity, use a **pinned excess** $`B_\epsilon(u)`$ near $`u_*`$, by splicing at $`u_0=u`$ the left reflecting half-path from the first periodic phase and the right one to the second. Take the local branches continuing (25). They exist smoothly and converge exponentially on the tails, uniformly near the pin and the tables under discussion. Here are details of the regularity used in this section.

* Near a hyperbolic periodic endpoint, take its two-step map, in coordinates centered at that endpoint and diagonalizing the linear part at the reference table. The forward small tail belongs to a stable graph depending smoothly to any fixed finite order on smooth perturbation parameters. One direct verification writes $`v_{j+1}=L v_j+N(v_j)`$, with $`L=\operatorname{diag}(\mu,\mu^{-1})`$, $`N(0)=0`$ and small first derivative on a small box. Prescribe the first stable component, sum the stable equation forwards and the unstable equation backwards from infinity. For a forcing sequence $`f_i=N(v_i)`$, these two contributions at j are

```math
         \sum_{0\le i<j}\mu^{j-1-i}f_i^{\,s},\qquad
                   -\sum_{i\ge j}\mu^{i+1-j} f_i^{\,u}.
```

The operators are bounded in the supremum norm weighted by $`\lambda^{-j}`$ for any fixed $`\mu<\lambda<1`$, and also in the unweighted norm. Thus the equations with the added stable term $`\mu^j v_0^s`$ are contracting on small balls for sufficiently small pin data. They give all small bounded tails and agree in the two norms by uniqueness. The implicit function theorem in the weighted norm gives the same exponential bound after differentiating; products of weighted sequences stay in that norm. The argument uses $`N(0)=0`$ throughout the parameters, as is the case below with the endpoints and their tangents fixed. The inverse map gives the other tail.
* Iterate the two graphs a fixed finite distance to the pin. They project regularly onto position there by (25) and the nonzero pin derivative, and continue to do so for nearby tables. The excess is smooth by the exponential estimates. This proof also gives continuous dependence, to any prescribed finite order, on converging finite-parameter families of tables in sufficiently high smooth norms. All diameter actions below stay fixed. Compactness, order, and pinned uniqueness as in [P, §§2,7] ensure that any minimizing connections converging to this pinned one actually use these local graphs: outside a large fixed window both tails are uniformly in the hyperbolic boxes.

At the chosen pin the positions remain those of (25) for every intermediate deformation, as do all first and second jets of the table along that orbit. The two curves remain tangent there. The derivative of $`B_\epsilon(u)`$ in $`\epsilon`$ is a sum of $`\psi`$ evaluated along the pinned path times the radial vertex derivatives of the adjacent lengths in the direction $`\gamma`$. All positional variations telescope by reflection away from the pin, whose parameter is fixed. The derivatives are uniformly bounded and the pin coefficient at $`u_*`$ is strictly positive. All terms off the pin together are $`O(|u-u_*|^{\nu+2})`$: the site displacements are $`O(|u-u_*|e^{-c_1|j|})`$ by the preceding argument and the relevant jets of $`\psi`$ vanish, with uniform Taylor bounds. Since $`B_0`$ was constant, integration in $`\epsilon`$ shows that $`B_\epsilon-B_\epsilon(u_*)`$ first has degree $`\nu+1`$ with positive coefficient. Its derivative is the momentum difference of the two invariant curves. This gives exactly the stipulated contact, invariant under regular coordinate changes and iteration.

### 8. Analytic tables with that contact

Fix the small positive $`\epsilon`$ above and work near the resulting smooth table. Keep both diameter vertices, their tangents and their second derivatives fixed. Then the major two-cycle stays maximizing and unique for all sufficiently small changes: it stays stationary with a definite cyclic Hessian, and compactness excludes other maximizers. Use the pinned excess B of §7 for the varied table. Impose the $`\nu`$ equations

```math
                          B^{(j)}(u_*)=0,\qquad 1\le j\le\nu.       \tag{26}
```

We will keep $`B^{(\nu+1)}>0`$ on a fixed small pin interval by continuity.

Choose $`\nu`$ smooth inward variation profiles along the original radial vector, each supported near $`u_*`$ away from every other retained site. Use a bump equal to one there times $`(\theta-u_*)^j`$, $`1\le j\le\nu`$. At first variation of B only the moving pin contributes, for all nearby u: all other sites of both half-paths still miss the support. Thus the variation is the corresponding profile at u times a common smooth function nonzero at $`u_*`$. The Jacobian for (26) is triangular with nonzero diagonal. This is a condition on the action jets, not an attempt to keep infinitely many sites fixed during analytic approximation.

Include also a profile at **one diameter vertex**, with first nonzero term there of degree four, and support away from the other diameter vertex. It changes $`\Phi'(0)`$ to first order, independently of the pin profiles. We give the local calculation. For the two-step action generated near the chosen vertex in position displacements x,y, its leading variation is

```math
                        c_1x^4+c_2y^4,\qquad c_1+c_2\ne0 .
```

The intermediate vertex is stationary, misses the support, and the sum of the endpoint coefficients is nonzero by the nonzero radial derivative of the two adjacent lengths. In linear canonical eigen-coordinates let $`x=L(X,Y)=a_1X+a_2Y`$, with both coefficients nonzero by the twist, and let N be the linear return. The cubic map variation pulled back on the left by $`N^{-1}`$ is a vector field V with

```math
               \iota_V(dX\wedge dY)
                     =-d\{c_1 L^4+c_2(L\circ N)^4\}.
```

Indeed for a generating variation J, the leading changes at fixed input obey $`S_{12}\delta y=-J_x,\ \delta p'=S_{22}\delta y+J_y`$, with S here the two-step generating function; pairing at the output gives the displayed formula. The quartic coefficient at $`X^2Y^2`$ is $`6(c_1+c_2)a_1^2a_2^2\ne0`$. This changes the resonant $`X^2Y`$ coefficient in the first coordinate. There are no changed lower terms, the quadratic normalization is common, and a cubic coordinate change contributes only $`N^{-1}V_3\circ N-V_3`$, zero at that monomial. Thus the first Birkhoff coefficient changes. Only finite jets enter this calculation; it is continuous in high smooth norms. Pin profiles have zero variation there.

Approximate both the reference parametrization and all these variation vector fields by real trigonometric polynomials, preserving the required endpoint jets through order two exactly. This is possible by smooth Fourier approximation and bounded finite-dimensional corrections: functions vanishing through order two at the other endpoint with arbitrary two-jet here are obtained by multiplying a power of $`1-\cos(\theta-\theta_{\rm other})`$ by a linear combination of $`1,\sin(\theta-\theta_{\rm here}),1-\cos(\theta-\theta_{\rm here})`$. Apply the correction componentwise. The finite families converge including the derivatives used for (26) and for $`\Phi'(0)`$. By the invertible pin Jacobian, small coefficients of the first $`\nu`$ corrected profiles enforce (26), including for a small free coefficient of the diameter profile. More explicitly the pin Jacobians on a small box remain uniformly close to the original invertible one, and the residuals at zero tend to zero; the implicit corrections exist and tend to zero at zero free coefficient. Along this constrained family the derivative of the Birkhoff coefficient stays nonzero by the preceding independent variation and continuity. Hence we can ensure $`\Phi'(0)\ne0`$.

Finally, for all sufficiently close constrained tables the pin interval contains the site of an appropriately shifted minimizing connector, and all such connectors can be so normalized. Otherwise take a sequence converging to the selected smooth model, use the precompactness and closed graph of minimizers in [P, §7], and shift a limiting minimizer to the chosen one. Its approximants must use the two local half-paths of §7. A reflecting connection has $`B'=0`$ by the endpoint formula. But (26) and $`B^{(\nu+1)}>0`$ make $`u_*`$ the sole such pin on that interval. Thus the connection is unique up to shifts, and its tangency has exactly order $`\nu`$. Positive curvature, regularity and strict convexity persist. First taking the smooth deformation arbitrarily small and then the analytic approximations and corrections arbitrarily close gives the claimed examples. This proves Theorem 2. $`\square`$

The construction shows why one should separate uniqueness from transversality even for analytic tables. It does not assert that every value of the slope M in (5) occurs, nor does Theorem 1 require avoiding any such value.
