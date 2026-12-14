# One sparse sequence at a nonlinear billiard saddle
## Reading the connecting germ from the lengths themselves

*Research draft. Not externally refereed or formally verified.*

> **导读**　让一个极长的内接多边形在同一条双曲周期轨道旁停留，固定出去再回来的次数。各段停留时间几乎相同，只有一段多一圈，或者少一圈。如果周期轨的局部正规形有任意一个非线性项，只测这些多边形中的任意无穷子列，就足以识别沿周期轨和接轨的解析辛动力学，至多差一次整体反时。这里取任一固定偶数次远行，至少四次。既不用在每个标记旁边再测一列，也不用另给各多边形的稳定性数据。
>
> 关键是把同一个整数的两种作用拆开。它既出现在一个指数的小量里，也乘在非线性项前面。将后一个量解开后，一条序列给出一整段可变的比值。相邻两段远行间的影响带有一个对数分母，不能被单独一段的代数项抵消。相切时要额外处理相邻的极小尺度。
>
> 假设极大周期轨和指定方向的最优接轨都唯一。结论是局部动力学，不是整张球桌的形状；未知数中也包括周期轨正规形。

### 1. One sequence

For a bounded strictly convex planar billiard with regular real analytic boundary let $`L_{P,Q}`$ denote the maximum perimeter in Q steps of winding P. Use a positive period-one boundary parameter with lifted increments in $`[0,1]`$, and the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$.

Fix a reduced $`v=p/q\in(0,1)`$. Suppose there is just one maximizing orbit up to cyclic permutation, hyperbolic. Suppose also that the increasing minimizing connection is unique modulo time and lift. More precisely, with the maximizing sites $`a_i`$ in increasing order, $`a_{i+q}=a_i+1`$, require uniqueness for the minimum of excess negative length with

```math
 z_{iq+j}-ip\longrightarrow a_{jp}\quad(i\to-\infty),\qquad
 z_{iq+j}-ip\longrightarrow a_{1+jp}\quad(i\to+\infty),
 \qquad 0\le j<q ,
```

subtracting $`q\beta(v)`$ per q steps and identifying shifts by q steps with the corresponding lift. Other gaps are equivalent. We impose no transversality condition.

Choose $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. Use just one fixed even integer $`d\ge4`$ and one fixed sign $`\sigma=\pm1`$. Set

```math
 A_n=dn+\sigma,\qquad P_n=pA_n+dh,\qquad Q_n=qA_n+db.               \tag{1}
```

These are reduced markings by unimodularity.

**Theorem 1.** Consider two such tables. Suppose **at least one** has nonconstant exponent function in the analytic hyperbolic normal form of the q-return. If

```math
             L_{P_n,Q_n}-\widetilde L_{P_n,Q_n}
                         =O_C(e^{-Cn})\quad\text{for every }C>0     \tag{2}
```

along any one unbounded set of positive integers n, then the analytic symplectic dynamical germs along the periodic and connecting orbits agree up to overall reversal. In particular exact lengths on that set suffice.

The conclusion means an analytic diffeomorphism of neighborhoods of the compact marked sets, taking one to the other, conjugating the collision maps symplectically or conjugating one to the inverse of the other anti-symplectically. It does not identify the entire table. If the two connections are transverse, any fixed $`d\ge3`$, including odd d, works.

**Inputs and scope.** We use [S, *Two lists with the same excursion count in an analytic billiard*](two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md), §§1–3 and the gauge conventions and analytic conclusion of §8, including its cited geometric localization. We recall the local equations below. In [S] and [*A single list and the first interaction between excursions*](a-single-list-and-the-first-interaction-between-excursions.md) the data include infinitely many additional markings approaching each retained marking of (1). No such additional measurements are made here. Nor do we suppose that the return multipliers at (1) are known. We do use nonlinearity of the **original** return. For related work and the distinction from the announced results of Kaloshin, Leguil and Zhang see [*An inverse test at a tangent billiard connection*, §1](an-inverse-test-at-a-tangent-billiard-connection.md). No priority assertion is intended.

### 2. The scaled critical value

Write the canonical q-return and the nonlinear waiting primitive as

```math
 (X_0,Y_0)\mapsto (X_0e^{-\Phi(I)},Y_0 e^{\Phi(I)}),\qquad
 I=X_0Y_0,\quad \ell=\Phi(0)>0,\quad \mu=e^{-\ell},\quad
 \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

At a common sufficiently long cut $`(-Rq,Rq+b)`$ write the finite excursion as

```math
 (I/w_0,w_0)\mapsto (u_0,J/u_0),\quad
 r=\log w_0,\quad s=\log(-u_0),\qquad dS=r\,dI+s\,dJ .
```

At the connecting point $`I=J=S=0,\ r=r_*,\ s=s_*`$. Put $`a=-e^{r_*+s_*}`$. The gauge adds $`g_0(I)`$ to r and subtracts $`g_0(J)`$ from s. We take $`r_*=s_*`$.

A transverse connection has S analytic in I,J. At a tangency $`K=S-sJ`$ is analytic in $`I,s`$, with

```math
 \begin{aligned}
 r&=K_I=r_*-M(s-s_*)+O(I,(s-s_*)^2),\\
 J&=-K_s=MI+c^{-\nu}(s-s_*)^\nu
                 +O(I^2,I(s-s_*),(s-s_*)^{\nu+1}),
 \qquad M,c>0,\qquad \nu\ge3\ \text{odd}.                         \tag{3}
 \end{aligned}
```

We can assume $`M\le1`$ using inversion followed by the anti-symplectic switch, which interchanges the actions and the logs. Indeed this reverses a cyclic word unchanged up to shift.

Set $`e=\mathbf 1_{\{\sigma=-1\}}`$ and

```math
 k=n-2R-e,\qquad t=\mu^k,\qquad
 e_i=e\ (0\le i<d-1),\quad e_{d-1}=1-e,\qquad a_i=a\mu^{e_i}.
```

By [S, §§2–3], for all sufficiently large n the maximizing polygon uses d excursions separated by the waits $`k+e_i`$, in that cyclic order with wait i before excursion i. Evenness ensures the paired scales of [S, Lemma 2] at equal slopes. At transversality [S, (5)–(6) and §3] work unchanged with odd d: the multiset minimizing the sum of exponentials is balanced, the distinct wait occurs once and the ordinary diagonal implicit system gives the competitor. Writing

```math
 D_d=-L_{P_n,Q_n}-Q_n\beta(v)-d\beta'_+(v)/q ,
```

we have $`D_d\sim-t\sum_i a_i`$. Thus (2) gives in order $`\beta(v),\beta'_+(v)`$ by the limit and difference quotient, then $`\ell,a`$ by the exponential rate and coefficient.

Hereafter use $`\nu=1`$ at transversality, and always $`\tau=t^{1/\nu}`$. Put $`\widehat S=S-r_*I-s_*J`$, and define

```math
 \begin{split}
 f_i(X)&=X(\log(X/a_i)-1)+(T+e_i)\Omega(tX)/t,\\
 V_i(X)&=f_i'(X)=\log(X/a_i)+(T+e_i)(\Phi(tX)-\ell).
 \end{split}
```

With $`X_i=I_i/t`$, the scaled value is

```math
 \mathcal V=\operatorname{stat}_{X}\Big[
           \sum_i f_i(X_i)
          -\sum_i\widehat S(tX_i,tX_{i+1})/t\Big],\qquad
                  D_d=t\mathcal V\quad(T=k).                         \tag{4}
```

Indices are cyclic. The value is on the branch specified below. At tangency first use the auxiliary stationary variable of K on each edge; for positive small parameters in the calculations the projections to the two actions are locally regular. The equations for X are

```math
                    V_i(X_i)=(r_i-r_*)+(s_{i-1}-s_*).
```

These formulas follow from [S, (5)]. In particular in the expressions below, a derivative of a critical value acts only on the explicitly varied terms.

The central remainder in $`D_d+t\sum a_i`$ is $`O((1+k)t^2)`$ at transversality. At tangency its first term, by [S, (13)], is

```math
          -t\tau\sum_i L(a_i,a_{i+1}),\qquad
        L(X,Y)=\frac{c\nu}{\nu+1}(Y-MX)^{1+1/\nu},                  \tag{5}
```

with real odd roots. Its coefficient is nonzero, even if some differences vanish. We have recognized the case and the integer $`\nu`$.

### 3. A movable ratio from one integer

Let l be the least positive exponent of a nonconstant term of either waiting exponent $`\Phi`$. Write $`\Phi(I)=\ell+g I^l+O(I^{l+1})`$ on each side, initially allowing g zero on one side. Make

```math
                             \theta=Tt^l
```

an independent small variable. Then $`f_i,V_i`$ are analytic in $`X`$ near $`a_i`$, t and $`\theta`$. At $`t=0`$ put $`x_i=x_i(\theta)`$, determined near $`a_i`$ by

```math
              \log(x_i/a_i)+g\theta x_i^l=0,\qquad
              D_i=\frac{1+lg\theta x_i^l}{x_i}\ne0 .                \tag{6}
```

We use x for the repeated value and y for the other.

**Lemma 2.** Equation (2) implies equality of the critical values (4) for each fixed sufficiently small $`\theta`$ on an open one-sided interval at zero and all sufficiently small positive t. They use the same $`l,g`$ with $`g\ne0`$. At a tangency where one table has $`M=\mu`$, take the side on which the zero limiting difference at $`\theta=0`$ opens with the same sign as its small physical edge.

**Proof.** At transversality this is analytic implicit solution in $`t,\theta`$, with diagonal pivots (6). For clarity we justify the continuation at every tangency. In (3) set $`I=tX,\ J=tY,\ s=s_*+c\tau W,\ r=r_*+c\tau U`$. The scaled analytic equations are

```math
          Y=MX+W^\nu+O(\tau W^{\nu+1},\tau XW,tX^2),
       \qquad U=-MW+O(\tau W^2,\tau^{\nu-1}X).                      \tag{7}
```

Use the real limiting roots $`W_i^*=(x_{i+1}-Mx_i)^{1/\nu}`$. With no zero root the implicit solution is ordinary. For $`M=1`$, the string of repeated-to-repeated edges has levels $`1,2,\ldots,m,m,\ldots,2,1`$, $`m=(d-2)/2`$; give the two other edges level zero. Define

```math
 \beta_0=1,\qquad \beta_j^\nu=\tau\beta_{j-1},\qquad
 \beta_j=\tau^{\zeta_j},\qquad
 \zeta_j=\frac{1-\nu^{-j}}{\nu-1}.
                                                                    \tag{8}
```

Let $`j_i`$ be the level of edge i, $`n_i=\max(\beta_{j_{i-1}},\beta_{j_i})`$. Substitute

```math
       X_i=x_i+\tau n_i A_i,\qquad W_i=\beta_{j_i} w_i .
```

Divide the log equations by $`\tau n_i`$, the Y equations by $`\beta_{j_i}^\nu`$ after base subtraction on the small edges. The analytic divisions in [S, (9)–(11)] apply in $`\tau^{1/\nu^m},\theta`$, because the base log equation now holds exactly at $`t=0`$, the explicit remainder is $`O(t)`$, and all repeated values are still equal. At the origin of the small scale the equations for the A's have $`D_i A_i`$ on the left, and on the right

```math
               c\{(\beta_{j_{i-1}}/n_i) w_{i-1}
                         -M(\beta_{j_i}/n_i) w_i\}
```

with limiting ratios. The successive small-edge roots $`b_i=\lim w_i`$ satisfy

```math
                    b_i^\nu=-c b_o/D,                              \tag{9}
```

where o is the unique neighbor one level farther out and $`D=(1+lg\theta x^l)/x`$. Thus each pair has opposite nonzero roots. The limiting system is triangular with nonzero pivots. All assertions persist at $`\theta=0`$.

For $`M=\mu`$ just the edge from a to $`\mu a`$ at $`\theta=0`$ has zero root. Use $`\theta=\tau z`$, $`X_i=x_i(\theta)+\tau A_i`$, scaling that edge by $`\tau^{1/\nu}`$ in W. Division of its graph equation by $`\tau`$ gives the nonzero right side of [S, (11) and following] at $`z=0`$, namely $`-\mu ac(b_{i-1}+\mu b_{i+1})<0`$, where the b's here are the neighboring limiting regular roots. Its pivot is again nonzero. This gives analytic solution in $`\tau^{1/\nu},z`$ near zero. All these solutions match the physical branch by [S, Lemma 2].

In all cases we can first use $`u=\tau^{1/\nu^m}, z=\theta/\tau`$, taking the largest required m (at least one). The critical values are analytic there: (4) at a tangency uses $`K+Js`$, with $`\widehat S/t`$ regular by (3). Substituting $`z=k\tau^{\nu l-1}`$, every coefficient in u is a polynomial in k. No nonzero first such polynomial can have a remainder satisfying (2), since higher terms are bounded by one more power of u times a polynomial in k. This follows also by truncating the convergent bivariate series at sufficiently high total degree. Moreover at fixed u-order and k-degree the original monomial in $`u,z`$ is unique. Thus the critical values agree as analytic germs.

Differentiate with respect to $`\theta`$ at zero for fixed t, then let t decrease to zero. Stationarity gives the limit $`g\sum_i a_i^{l+1}/(l+1)`$. It determines g, hence on both sides $`g\ne0`$. For $`M=\mu`$ the small difference $`H(\theta)=x_{i+1}-\mu x_i`$ has nonzero derivative at zero by (6), so we can choose the same side $`H(\theta)<0`$ wherever required. After solving for all the actions and the regular roots with W on this edge left free, the last equation is

```math
          W^\nu=H(\theta)+\tau\,F(W,\theta,\tau),\qquad F(0,0,0)<0 .
```

Here F is analytic by (7), the ordinary log pivots and the computation above. The negative root has magnitude comparable to $`(|\theta|+\tau)^{1/\nu}`$, by bracketing with constant multiples, and $`\nu W^{\nu-1}\gg \tau`$ in the sense that their ratio tends to infinity. Thus the solution continues simply throughout this small one-sided interval. Equality extends by analyticity at each fixed t. This proves the lemma. $`\square`$

Write $`\rho=y/x,\ \rho_0=\mu^{1-2e}`$. The ratio sweeps an open interval, and

```math
        z_0=g\theta x^l=\frac{\log(\rho/\rho_0)}{1-\rho^l},
        \qquad D^{-1}=\frac{x}{1+l z_0}.                            \tag{10}
```

In particular $`z_0`$ is transcendental over algebraic functions of $`\rho`$: continuation around zero gives infinitely many values. The three functions $`1,z_0,(1+l z_0)^{-1}`$ are linearly independent over that field.

At a tangency use (5) now at $`x_i`$, by (4), (6)–(9) and stationarity of the leading action. The common zero-order wait is used here; terms of order t are $`o(\tau)`$. Dividing by $`|x|^{1+1/\nu}`$, the nonconstant branch contributions, up to a common nonzero factor, are

```math
       c\{(d-2)|1-M|^{1+1/\nu}
                    +|\rho-M|^{1+1/\nu}+|1-M\rho|^{1+1/\nu}\}.
```

From any open interval off the branch points, analytic continuation detects the finite nonzero branch set $`\{M,1/M\}`$. When they coincide the two terms add, not cancel. Since $`M\le1`$, this gives M and then c. We henceforth use an open subinterval where all the off-diagonal edges have nonzero limiting differences.

### 4. Critical-value calculus and regular projections

We work at fixed $`\theta`$ in that interval. We compare the waiting functions first at fixed graph, then the graphs at common waits. If $`a_r I^r`$ is the first term of $`\Omega-\widetilde\Omega`$, then $`r\ge l+2`$. At scale

```math
                         E_w=\nu(r-l-1)
```

in powers of $`\tau`$, the contribution to $`\mathcal V-\widetilde{\mathcal V}`$ is

```math
                        a_r\theta\{(d-1)x^r+y^r\}.                  \tag{11}
```

Indeed integrate the explicit derivative in (4), using the same limits (6). Use order infinity for a missing term here and throughout. On dividing a coefficient of order E by $`|x|^{1+E/\nu}`$, (11) at its order is a **nonzero algebraic multiple of $`z_0`$**. Thus whenever all graph terms at a common leading order, after this division, consist of algebraic functions and algebraic multiples of $`(1+l z_0)^{-1}`$, the waiting discrepancy cannot occur there. Neither can it occur earlier. The nonzero factor in (11) uses that x and y have the same sign.

Here are three elementary facts used in comparing the graphs.

1. In (4) write the graph summand as $`s_\tau(X,Y)=\widehat S(tX,tY)/t`$. The X-Hessian of the total expression is denoted by H. For directions P,Q **added to the graph summand**, the first variation is minus the cyclic sum of P, and the mixed variation for an affine perturbation of that summand is

```math
                         -g(P)^{\mathsf T} H^{-1} g(Q),             \tag{12}
```

where $`g(P)`$ denotes the X-gradient of the cyclic sum. This follows by differentiating stationarity. Nonlinear perturbations add minus the cyclic sum of the explicit mixed derivative. On regular limiting edges $`H\to\operatorname{diag}(D_i)`$. Section 5 gives this also on the other edges.

2. For a skew function P, regular at $`(x,x),(x,y),(y,x)`$, put

```math
                B_P=\partial_1 P(x,y)-\partial_1 P(x,x).
```

Its cyclic sum on the limiting word is zero. Its gradient has only two possible nonzero entries: $`-B_P`$ on the first repeated vertex, $`B_P`$ on the last. They are distinct vertices since $`d\ge3`$. Thus the contraction in (12) without its sign tends to $`2 B_P B_Q/D`$ for two skew functions. The same gradient rule applies for one skew gradient contracted with a general L: the result is $`B_P B_{L-L^{\rm tr}}/D`$, with $`L^{\rm tr}(X,Y)=L(Y,X)`$. For a skew homogeneous polynomial P without pure terms, $`B_P`$ cannot vanish identically on our ratio interval unless P vanishes. Indeed homogeneity then makes $`\partial_1 P`$ independent of Y on an open set. For symmetric homogeneous U the relation

```math
                  (d-2)U(x,x)+2U(x,y)=0                            \tag{13}
```

on the interval forces the polynomial U to vanish, by homogeneity, continuation in the ratio to one, and then the same identity.

3. Reversal fixes the critical value for each fixed $`t,\theta`$ when the graph is transposed. For graph data split into symmetric and skew parts $`A+\Delta`$, change A first, keeping one skew part fixed. At common A put $`P'=(\Delta+\widetilde\Delta)/2,\ Q'=(\Delta-\widetilde\Delta)/2`$. The remaining difference of critical values is **twice the average mixed derivative** on $`A+\alpha P'+\delta Q'`$, $`-1\le\alpha,\delta\le1`$. This is the rectangle identity and simultaneous negation of the two variables. If either skew direction is absent the difference is zero after a possible reversal. Only local critical branches are used. The implicit systems above are uniform on each such compact interpolation, since they preserve the relevant leading equations. For a transverse graph we just use the equations in X; they require no nonzero mixed derivative of the interpolated S.

**Transverse case.** Use the gauge to divide the pure terms of S equally between the axes. Drop the linear terms. With the split of fact 3 on S let U denote the first symmetric discrepancy of degree h, P,Q the first terms of the two skew directions of degrees j and k' respectively. Compare at

```math
                         E_g=\min(h-1,j+k'-2).
```

If finite, the graph coefficient in $`\mathcal V`$ at this order is

```math
      -\{(d-2)U(x,x)+2U(x,y)\}-4 B_P B_Q/D,                        \tag{14}
```

keeping only terms attaining the minimum. Indeed a term of degree j in S enters $`s_\tau`$ at order $`j-1`$. Apply (12) and fact 3. Both terms of (14) have the asserted homogeneity after extracting $`1+l z_0`$ from D. Thus (10)–(11) exclude any wait at or below the comparison order and force both displayed terms separately to vanish. Facts 2–3 exclude the symmetric and the mixed alternative. There are no discrepancies. All pure gauges here are analytic by restriction to the axes. This proves the local recovery in the transverse case.

**Unequal slopes at a tangency.** Use the generator K in (3). Assign weights $`\nu,1`$ to $`I,s-s_*`$ respectively. At weight $`\nu j,\ j\ge2`$ remove the pure $`(s-s_*)^{\nu j}`$ coefficient by gauge. The available direction after scaling is a nonzero multiple of $`X^j-(MX+W^\nu)^j`$, as in [S, §8]. The normalization is through arbitrary finite order for now.

Suppose there is a first difference, of weight $`\nu+b'`$ with $`b'\ge2`$. At regular limiting edges, use (7) to project the two graphs to the actions. We have

```math
 \begin{aligned}
  s_\tau&=\tau L+O(\tau^2),\\
  s_\tau-\widetilde s_\tau&=\tau^{b'}P+\tau^{b'+1}R+O(\tau^{b'+2}),
       \qquad P(X,Y)=P_0(X,(Y-MX)^{1/\nu}).                        \tag{15}
 \end{aligned}
```

Here $`P_0\ne0`$ is the scaled polynomial discrepancy from K, since $`S=K+Js`$ is stationary in s. The coefficient R is algebraic on each edge patch. Every coefficient of order j has degree $`1+j/\nu`$ under positive common scaling of X,Y, including R. This follows either by rescaling t or by solving (7) successively with the simple limiting roots. These expansions and their derivatives hold near every limiting edge since $`M<1`$ and the interval avoids the two branch points.

At order $`b'`$, (11) and (10) leave only

```math
               (d-2)P(x,x)+P(x,y)+P(y,x)=0 .
```

The last term is regular on continuation to $`\rho=M`$, whereas the middle term with x scaled to $`-1`$ has distinct fractional powers there, one for each exponent of W not divisible by $`\nu`$. Their coefficients must vanish. Thus P is a polynomial, and (13) makes it skew. It is not a pure gauge: a nonzero pure skew polynomial would have a nonzero pure W term before projection, which was removed.

At the next order the cyclic sum of R is algebraic after scaling. The only nonalgebraic graph contribution comes from the movement of the actions in the P term. Indeed uniformly along graph interpolation,

```math
       X_i=x_i+\tau D_i^{-1}g(L)_i+o(\tau),
```

because the explicit remainder in V is $`O(t)=o(\tau)`$. This supplies, with a minus sign, $`B_P B_{L-L^{\rm tr}}/D`$. The second factor in the numerator does not vanish identically: $`\partial_1 L(x,y)`$ has a genuine fractional singularity in the ratio at M, whereas $`\partial_1 L^{\rm tr}(x,y)`$ does not. The first factor is nonzero as a function by fact 2, also allowing pure terms provided the whole polynomial is not pure. Independence in (10), including against a possible (11) at this next order, is a contradiction.

This proves recovery at unequal slopes. In either argument, if graph differences are absent but a waiting difference is present, (11) alone rules it out, taking all graph normalizations sufficiently far. We explain convergence in §8.

### 5. The equal-slope comparison

Let $`M=1`$. Use the analytic symmetric-coordinate generator of [S, (23)],

```math
  L'=I+J,\qquad \omega=(s-r)/2,\qquad
  \mathcal D=\widehat S-\omega(J-I).
```

The pair $`L',\omega`$ is nonsingular by (3). Set

```math
   \Gamma=X+Y,\quad \omega=c\tau w,\qquad
   D_\tau(\Gamma,w)=\mathcal D(t\Gamma,c\tau w)/(ct\tau).
```

The subscript distinguishes this generator from the scalar pivot D and the value $`D_d`$. We have

```math
 \begin{split}
  D_\tau&=-w^{\nu+1}/(\nu+1)
             +\tau\{A_1\Gamma w^2+A_2w^{\nu+2}\}+O(\tau^2),\\
  (D_\tau)_w&=X-Y,\qquad
  s_\tau=c\tau d_\tau,\qquad
               d_\tau=D_\tau(\Gamma,w)+w(Y-X).                     \tag{16}
 \end{split}
```

A coefficient at order j in $`D_\tau`$ is polynomial of weight $`\nu+1+j`$ with weights $`\nu,1`$ on $`\Gamma,w`$. Reversal negates w in the generator. At weight $`\nu j,\ j\ge2`$, normalize away $`\Gamma^{j-1}w^\nu`$ in the odd part, by the gauge of [S, §8]. In particular a nonzero odd coefficient has minimum w-exponent **different from $`\nu`$**.

Keep the level notation of (8)–(9); on edge i write $`\beta=\beta_{j_i}`$. Along the critical branch now $`w\sim b_i\beta`$, since it equals $`(W-U)/2`$ in (7). In particular

```math
                (D_\tau)_{ww}\sim-\nu w^{\nu-1},\qquad
                \tau\beta_m^{1-\nu}\longrightarrow0 .              \tag{17}
```

Every estimate below is uniform along the indicated graph interpolations, for fixed $`\theta`$ in our interval. Derivatives of the projected $`d_\tau`$ of order two are $`O(\beta^{1-\nu})`$ by (16). Thus $`H\to\operatorname{diag}(D_i)`$.

For an analytic direction P of the generator, write $`g_\tau(P)`$ for the cyclic X-gradient of its projected value $`P(\Gamma,w)`$, with the implicit w of the current graph. Its edge contribution is

```math
 P_\Gamma(1,1)+P_w\,(1-(D_\tau)_{w\Gamma},-1-(D_\tau)_{w\Gamma})
                                      /(D_\tau)_{ww}.               \tag{18}
```

For two directions P,Q the mixed derivative of (4), divided by $`-c\tau`$, is

```math
 \mathcal M_\tau(P,Q)=-\sum_i\frac{P_w Q_w}{(D_\tau)_{ww}}
                 +c\tau g_\tau(P)^{\mathsf T}H^{-1}g_\tau(Q).       \tag{19}
```

The first term is the derivative through the auxiliary stationary variable at fixed actions. The second is the derivative through the actions, by (12).

Split $`D_\tau`$ as in fact 3 of §4 into even and odd parts in w. Let a' be the first order in $`\tau`$ of the even discrepancy, and j,k' the first orders of the two odd directions. All finite orders are at least one. Put

```math
           N_*=\min(a',j+k'),\qquad E_g=1+N_* .
```

Suppose first $`N_*<\infty`$. Write the even discrepancy as $`\tau^{N_*}R_\tau`$, with $`R_\tau=R+O(\tau)`$ possibly starting with zero. Write the odd directions as $`\tau^j P_\tau,\tau^{k'}Q_\tau`$, their leading polynomials P,Q nonzero when used. Thus after division by $`-c\tau^{E_g}`$ the graph difference is

```math
  \operatorname{av}_{\rm seg}\sum_i R_\tau(\Gamma_i,w_i)
       +2\tau^{j+k'-N_*}\operatorname{av}_{\rm sq}
                            \mathcal M_\tau(P_\tau,Q_\tau).           \tag{20}
```

The averages are over the even interpolation segment and the odd square of fact 3, respectively. Missing directions mean omission of the mixed term. The bound for (19) for bounded analytic tests with bounded first derivatives is $`O(\beta_m^{1-\nu})=o(1/\tau)`$ by (17)–(18). Consequently a waiting difference at any integer order below $`E_g`$ is already impossible, and if $`j+k'>N_*`$ the mixed part of (20) is $`o(1)`$.

We use an order notation for the two odd polynomials when $`j+k'=N_*`$:

```math
 P(\Gamma,w)=p_0(\Gamma)w^p+\cdots,\quad
 Q(\Gamma,w)=q_0(\Gamma)w^q+\cdots,\qquad
 b_p=p\,p_0(2x)/\nu,\quad b_q=q\,q_0(2x)/\nu .                    \tag{21}
```

Here p,q temporarily denote minimum w-exponents, not marking data. They are positive odd numbers distinct from $`\nu`$, with $`b_p b_q\ne0`$ since the coefficients are single monomials. We may assume $`p\le q`$. On a positive level the leading term of (18) for P is $`b_p w^{p-\nu}(-1,1)`$, in the sense of a relative $`o(1)`$ error for that edge. The corresponding statement holds for Q.

**First cancellation.** If $`p+q<\nu+1`$, the leading contribution in (19) diverges, of order $`\beta_m^{p+q-\nu-1}`$. Indeed both exponents are below $`\nu`$; the two innermost terms add since the power is even and their leading constants are nonzero and equal. The gradient part is smaller by $`O(\tau\beta_m^{1-\nu})`$, and replacing either polynomial by its $`O(\tau)`$ remainder costs $`o(1)`$ in (19). This divergence is impossible in (20), even allowing (11).

For $`p+q\ge \nu+1`$, the limiting first term of (19) is the cyclic sum of the polynomial $`P_w Q_w/(\nu w^{\nu-1})`$, evaluated at $`\Gamma=X+Y,\ w=(Y-X)^{1/\nu}`$ on the limiting word. This includes a possible constant in w on the small edges. The gradient term tends to zero: if both exponents are low use $`\tau\beta_m^{p+q-2\nu}\le\tau\beta_m^{1-\nu}`$; if only p is low use $`\tau\beta_m^{p-\nu}\le\tau\beta_m^{1-\nu}`$; otherwise it is $`O(\tau)`$.

Now apply (10)–(11) at $`E_g`$. The limit of (20) after scaling by $`|x|^{-(1+E_g/\nu)}`$ is algebraic, so $`E_w>E_g`$. Its vanishing implies the **polynomial identity**

```math
                        R+\frac{2P_w Q_w}{\nu w^{\nu-1}}=0,          \tag{22}
```

with second term omitted if $`j+k'>N_*`$. Indeed the polynomial on the left is even in w and homogeneous of weight $`\nu+1+N_*`$. Its diagonal contribution is its value at $`(2x,0)`$; the two off-diagonal evaluations agree. As in (13), after dividing out the scale this is a polynomial identity in the real odd root of the normalized difference. At ratio one it first kills the diagonal, then all off-diagonal values, which by scaling gives the identity. With no mixed term this contradicts $`R\ne0`$. Henceforth

```math
                N_*=j+k'\ge2,\quad p+q\ge\nu+1,\quad E_w>E_g.
```

### 6. Two small exponents

We give some comparison bounds also used in the last two cases. The coefficient $`A_1`$ in (16) is the same throughout the segment and square in (20) since $`a'\ge N_*\ge2`$. Between any two members the generator difference is thus a bounded multiple of $`\tau w^{\nu+2}`$ plus $`O(\tau^2)`$, with analytic coefficients. The corresponding changes of critical actions and auxiliary variables satisfy

```math
                 \delta X_i=O(\tau^2),\qquad
         \delta w_i/w_i=O(\tau\beta+\tau^2\beta^{-\nu}).           \tag{23}
```

Indeed interpolate directly. Formula (18) for the generator change is $`O(\tau+\tau^2\beta_m^{1-\nu})=O(\tau)`$, so (12), or the differentiated critical equation, gives the bound for the actions. The w equation gives the rest by (17). All intermediate generators have the same leading pivots. Thus (23) holds also when moving from the segment to a point of the square. The w powers keep their level sizes with uniform nonzero limiting coefficients.

In particular in (20) we can evaluate R on the square instead of the segment with edgewise error

```math
         O\big(\beta^{p+q-\nu-1}
                            (\tau\beta+\tau^2\beta^{-\nu})\big)       \tag{24}
```

by (22) and (23), using that $`\Gamma`$ stays away from zero. Combine this R with the first term of (19) for P,Q. At every edge the result is

```math
 \begin{split}
 R-\frac{2P_wQ_w}{(D_\tau)_{ww}}
 &=\frac{2P_wQ_w}{\nu^2 w^{2\nu-2}}\,
     \big\{\tau(2A_1\Gamma+O(\beta^\nu))+O(\tau^2)\big\}
                         \big(1+O(\tau\beta^{1-\nu})\big).
 \end{split}                                                       \tag{25}
```

This uses $`(D_\tau)_{ww}=-\nu w^{\nu-1}+\tau(2A_1\Gamma+O(\beta^\nu))+O(\tau^2)`$; the sign in (25) is positive. Thus the combined term is $`O(\tau\beta^{p+q-2\nu})`$, and (24) is smaller than this scale on every positive level.

Consider $`p,q<\nu`$. Denote by B the common magnitude of the two innermost limiting roots in (9) and put $`b_m^*=B\beta_m`$. The next scale in (20) is

```math
                    \tau(b_m^*)^{p+q-2\nu};
```

it is $`o(1)`$ but larger than $`\tau`$ by an unbounded factor. All positive levels except the innermost pair are negligible at this scale in (25), since $`p+q-2\nu<0`$ and the consecutive scale ratios tend to zero. The two innermost edges give in sum

```math
               4 b_p b_q(4A_1 x)\,\tau(b_m^*)^{p+q-2\nu}
                  +o\big(\tau(b_m^*)^{p+q-2\nu}\big).
```

For the gradients, divide $`g_\tau(P)`$ by $`(b_m^*)^{p-\nu}`$. The limit has entries $`-b_p,b_p`$ at the two outer vertices of that pair and is zero elsewhere: the middle entries cancel, since $`p-\nu`$ is even. The vertices are distinct, also for $`d=4`$. The same holds with q. So the second term of (19), including the factor two of (20), gives the same display with $`4A_1 x`$ replaced by $`c/D`$.

No omitted coefficient is of this size. Indeed the $`O(\tau)`$ error in $`R_\tau`$ is negligible. For $`P_\tau-P`$ in the first part of (19) against Q, the cost is $`O(\tau\beta_m^{q-\nu})`$; divided by the new scale the ratio is $`O(\beta_m^{\nu-p})`$. In the gradient part this estimate acquires at most the extra factor $`O(\tau\beta_m^{1-\nu})`$, by (18). The same holds on interchanging p and q. Two errors together cost $`O(\tau^2\beta_m^{1-\nu})=o(\tau)`$. The wait cannot enter at this fractional order since $`E_w\ge E_g+1`$.

Dividing by the scale and the nonzero $`4b_p b_q`$ now gives

```math
                             4A_1 x+c/D=0 .
```

This is impossible by (10). Notice that the possibly nonalgebraic magnitude B was divided out in common. Comparing just the two scalar values before the movements of the critical points would have missed $`c/D`$.

### 7. One small exponent

Let $`p<\nu<q`$, so $`q\ge\nu+2`$. For the polynomial Q put

```math
        \bar Q(X,Y)=Q(X+Y,(Y-X)^{1/\nu}),\qquad
                       B_Q^*=\partial_1\bar Q(x,y).
```

This skew function is $`C^1`$ across the diagonal, with zero first derivatives there. The function $`B_Q^*`$ does not vanish identically. Indeed otherwise on an open set by scaling, $`\bar Q`$ is independent of its first argument. Its algebraic expression continues up to the diagonal on that side, where its value is zero. This would force the polynomial Q to vanish.

We first calculate the term in (19) with the motion of the actions for P,Q. Define $`Z=c\tau H^{-1}g_\tau(Q)`$. Then

```math
          Z_i=O(\tau n_i),\qquad
          Z_0\sim -c\tau B_Q^*/D,\qquad
          Z_{d-2}\sim c\tau B_Q^*/D                               \tag{26}
```

at ratios with $`B_Q^*\ne0`$. In fact the edge gradient of Q on positive levels is $`O(\beta^{q-\nu})`$ by (18); on regular edges take the ordinary limit with $`\bar Q`$. Divide the i-th equation for $`Z/\tau`$ by $`n_i`$, using unknowns $`Z_j/(\tau n_j)`$. The right sides are bounded. On an edge of level $`r\ge1`$, an off-diagonal entry before this change is $`O(\tau\beta_r^{1-\nu})`$, and the worst ratio of vertex weights is $`\beta_{r-1}/\beta_r`$. Their product is bounded by (8). Any entry not tending to zero must therefore go from an unknown at a larger weight into an equation at a smaller weight. The inverse is uniformly bounded, by the nonzero diagonal limits and triangularity of every limiting matrix. At the two indicated vertices $`n_i=1`$, so no off-diagonal terms survive. Their right sides give exactly (26).

Let $`b_1^*`$ be $`\beta_1`$ times the common magnitude at level one. In $`g_\tau(P)^{\mathsf T}Z`$, the regular edges cost $`O(\tau)`$, while edges at level r cost

```math
                 O(\tau\beta_{r-1}\beta_r^{p-\nu})=O(\beta_r^p).
```

Thus only the two level-one edges contribute at the scale $`\tau(b_1^*)^{p-\nu}`$, of order $`\tau^{p/\nu}`$. Each has just one endpoint with $`n_i=1`$. By (18), (21), (26), their total, including the factor two, is

```math
                 4 b_p\,\tau(b_1^*)^{p-\nu}\,c B_Q^*/D
                                    +o(\tau\beta_1^{p-\nu}).        \tag{27}
```

The possible interference from the next odd coefficient requires care. Write $`Q_\tau=Q+\tau Q_1+O(\tau^2)`$, $`A'=(Q_1)_w(2x,0)`$. In (19) its first part, doubled, contributes

```math
               4 b_p\,\tau(b_m^*)^{p-\nu}\,A'
                              +o(\tau\beta_m^{p-\nu})               \tag{28}
```

from the innermost pair, with the definition of $`b_m^*`$ in §6. This term may be larger than (27). The derivative at the origin in w is either identically zero as a function of $`\Gamma`$ or a single nonzero monomial, by homogeneity.

Here are detailed bounds. The terms (24)–(25) together cost $`O(\tau+\tau\beta_m^{p+q-2\nu})`$, smaller than (27)'s scale. Indeed

```math
                \beta_m^{p-\nu+2}=o(\beta_1^{p-\nu})
```

since $`p\ge1,\ \zeta_m<1/(\nu-1)`$. The same bounds hold for $`R_\tau-R`$ and for the error in P against Q, where the two parts of (19) cost $`O(\tau)`$ and $`O(\tau^2\beta_m^{1-\nu})`$, respectively. All terms with two additional powers of $`\tau`$ are $`o(\tau)`$ by the general bound for (19). For the $`Q_1`$ contribution, the gradient part is $`O(\tau^2\beta_m^{p+1-2\nu})=o(\tau\beta_m^{p-\nu})`$. If $`A'=0`$, then $`Q_1`$ has w-order at least three or is zero; in that case the two parts are bounded together by $`O(\tau+\tau\beta_m^{p-\nu+2})`$, using also $`\tau\beta_m^{1-\nu}=o(1)`$ in (18). Thus in this case even the error estimate in (28) can be replaced by $`o(\tau\beta_1^{p-\nu})`$.

When $`m>1`$ a nonzero (28) gives a contradiction by itself since $`p-\nu<0`$. Otherwise (27) gives the contradiction, except for the possible tie at $`m=1`$. There the coefficient would require

```math
                            A'+c B_Q^*/D=0.
```

But $`A'`$ and $`xB_Q^*`$ are both homogeneous of degree $`(\nu+1+k')/\nu`$ in the action scale. Indeed $`Q_1`$ has weight one more than Q and the w derivative lowers weight by one. Division by the common power of $`|x|`$ contradicts (10). This completes the one-small-exponent case.

### 8. Two large exponents and conclusion

Finally suppose $`p,q>\nu`$. Both odd polynomials now project as in §7; write $`\bar P,\bar Q`$ for those projections, $`B_P^*,B_Q^*`$ for their first derivatives at $`(x,y)`$. Neither derivative vanishes identically. The gradients in (19) tend to the skew gradients of these two functions. Indeed their limiting gradients on positive levels vanish; the errors from $`P_\tau-P,Q_\tau-Q`$ cost $`O(\tau\beta_m^{1-\nu})=o(1)`$. Thus the second part of (19) in (20), divided by $`\tau`$, gives

```math
                           4c B_P^* B_Q^*/D .                       \tag{29}
```

We check why all other graph terms at this order, after scaling, are algebraic. On a positive level the bounds (24)–(25) are $`o(\tau)`$ since $`p+q-2\nu\ge4`$. Either single $`O(\tau)`$ odd correction in the first term of (19) costs $`O(\tau\beta^{p-\nu}+\tau\beta^{q-\nu})=o(\tau)`$ there; two together are $`o(\tau)`$ everywhere. The next even coefficient merely evaluates at the limiting word and roots. On regular edges one must keep (24) to first order. At fixed X,Y every projected test and every change of its w argument has an algebraic Taylor coefficient at this order, determined by the simple root, the first correction of (16), and the test polynomials. There is no residual dependence on the first-order motion of X,Y: (23) lets us use the same actions to this precision on the segment and the square, and their combined zero-order expression vanishes identically by (22). Equivalently, subtract the sum of the zero-order polynomials evaluated at the same moving limiting roots $`(X_{i+1}-X_i)^{1/\nu}`$ before dividing by $`\tau`$. This argument on regular edges involves no division at the small roots.

The resulting graph terms have degree $`1+(E_g+1)/\nu`$ at order $`E_g+1`$ of the critical value, allowing the extracted factor $`(1+l z_0)^{-1}`$ in (29). Indeed each additional $`\tau`$ order increases the generator weight by one. At fixed actions the first implicit correction in w has weight two by (16). In (29) each action derivative lowers weight by $`\nu`$, and $`D^{-1}`$ restores one power of the action. The averages of the algebraic coefficients just used are still algebraic in the ratio after normalization: the limiting roots are independent of the interpolation and the first corrections are polynomial in the interpolation variables.

At this order even if (11) is present, independence in (10) forces $`B_P^*B_Q^*`$ to vanish identically. This contradicts the nonvanishing test in §7, since both functions after scaling are analytic on the open interval. This eliminates the last finite graph discrepancy.

All the calculations use just finite gauges. At any prescribed comparison order we may carry the normalizations sufficiently far: in (20) a graph derivative loses at most the factor $`O(\beta_m^{1-\nu})=o(1/\tau)`$, so in particular if a normalized odd direction vanishes through arbitrarily high order we may omit the mixed term at the given precision. With no finite graph discrepancy, (11) excludes a waiting discrepancy at any order. The normalized graphs agree formally after at most one reversal and the exponent functions agree analytically.

For clarity, at tangency the convergence step is the one in [S, end of §8]. On a fixed ray $`I=-u^\nu,\ J=-d_0u^\nu,\ d_0>0,\ d_0\ne M`$, the projected first derivatives of the original graphs are analytic in u by the simple scaled root. The difference of their first log coordinates has, up to sign, the series of the normal gauge evaluated at $`-u^\nu`$. Agreement through arbitrarily high weights suffices for this identity since the projection is regular after the scaling on that ray. The gauge therefore converges in I, and formal agreement in nonsingular graph coordinates is analytic agreement. The common normal chart transported along the periodic phases and the finite excursion now gives the germ conjugacy, as in [S, §8] and its references. This proves Theorem 1. $`\square`$

The proof has used the sign in (1) only to specify which of two waiting times occurs once. The observation that detects the skew directions in (14), (27) and (29) takes place at the two distinct **repeated** vertices next to that exceptional wait. In particular one should not delete an excursion without checking what happens to those vertices. Nor does the variable in (10) move at a constant exponent function.
