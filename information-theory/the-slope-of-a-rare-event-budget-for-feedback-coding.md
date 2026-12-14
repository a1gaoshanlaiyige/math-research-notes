# The slope of a rare-event budget for feedback coding
## No exceptional widths near zero

*Research draft. The deterministic estimates below use the tree problem of [T]. We invoke [T] for passage to the stochastic cost. No external review or priority claim.*

> **导读**　已知一个函数的前三阶展开，不表示两点挨得很近时也能用这个展开去相减。这里的麻烦更直接：先前的树判据容许指数常数有跳跃，哪怕给出任意小的正宽度，也不能仅凭“至多可数个例外”断言它不是例外。
>
> 本文控制任意两点之间的割线。对所有充分小的正宽度，跳跃都不存在，而且除掉二次尺度后，能抵挡的扰动强度仍严格增加。思路是搬运一棵树的整份可行解。扩宽时不能简单沿用原解里各处动作的比例：取两份根据旧史作出的局部最优修正，再扣一份原动作对扰动的影响，才能让缩窄和扩宽共用同一个误差估计。

### 1. Statement

Use standard normal law $`\gamma`$ and density $`\varphi`$. Write $`(f,h)=\int f h\,d\gamma`$, $`\|\cdot\|_p`$ for the norm under this law, and

```math
   {\cal L}f=(f''-xf')/2,\quad D f=f'-xf,\quad T_w=e^{w{\cal L}},
   \qquad g={\bf1}_{|x|<1},\quad H=xg,\quad U=|H|/2 .
```

On a finite rooted tree attach to each edge a duration and a constant real input $`\beta`$. Use time along a branch starting at zero. For a width $`0<a<2`$, a witness starts at $`\rho_0=1`$ and satisfies

```math
 \begin{split}
 &\rho_t\text{ a probability density relative to }\gamma,\quad
 \sup_t\|\rho_t\|_2<\infty,\quad |u_t|\le g/2,\\
 &j_t=(g+a u_t)\rho_t,\qquad (x,j_t)=0,\\
 &\frac d{dt}(f,\rho_t)=({\cal L} f,\rho_t)+a\beta_t(Df,j_t).
 \end{split}                                                       \tag{1}
```

Use measurable selectors $`u_t=u_t(x)`$; constraints on the flux apply almost everywhere, and the equation holds in integrated form for every polynomial including at the endpoints. Each parent has a single end state, shared by all its children. The same choices must be made on shared edges. With the input of [T, *A deterministic tree test for the price of feedback*](a-deterministic-tree-test-for-the-price-of-feedback.md), (3)–(4), written as $`v=a\beta`$, define

```math
        S(a)=\sqrt{2J(a)}/a .
```

This is the supremum of the radii S such that **every** such tree with $`\int\beta^2\le S^2`$ on every path has a witness. The endpoint is included by [T, §2]. We use the selector u for the adjustable part only.

Here are the constants:

```math
 \begin{split}
 A&=\gamma U=\varphi(0)-\varphi(1),\qquad
 K_w=D T_w H,\qquad q_w=(K_w,g)=2\varphi(1)T_w H(1),\\
 \sigma^2&=\int_0^\infty q_w^2\,dw,\quad S_0=A/\sigma,\quad c=A/\sigma^2,
 \qquad R(w)=\sigma^{-2}\int_0^\infty q_z q_{z+w}\,dz,\\
 P(w)&=\max\{(K_w,u): |u|\le g/2,\ (x,u)=A R(w)\},\\
 \chi&=\sigma^{-2}\int_0^\infty q_w P(w)\,dw>0 .
 \end{split}                                                       \tag{2}
```

Here and below $`\gamma f=\int f\,d\gamma`$. Define $`S(0)=S_0`$.

**Theorem 1.** There are $`a_*>0`$ and $`C<\infty`$ such that

```math
 \boxed{\displaystyle
       \left|\frac{\log S(b)-\log S(a)}{b-a}-\chi\right|
                            \le C b\qquad(0\le a<b\le a_*).}       \tag{3}
```

In particular S is strictly increasing and Lipschitz there, after decreasing $`a_*`$. No differentiability at each nonzero a is asserted. The exact exponential cost of [T] exists at **every** such positive width, and

```math
 \begin{split}
  \lim_{\lambda\downarrow0} -\lambda^2\log\Delta(\lambda,a)
       &=J(a)=\tfrac12 a^2 S(a)^2,\\
  J(a)&=\frac{A^2}{2\sigma^2}a^2+\frac{A^2\chi}{\sigma^2}a^3+O(a^4).
 \end{split}                                                       \tag{4}
```

Indeed [T, Theorem 1] sandwiches the lower and upper rates between $`J(a-)`$ and $`J(a)`$. In the channel family in [T, §1], $`\Delta`$ is the loss from the ideal coefficient of $`\log n`$ in the fixed-length coding expansion with noiseless feedback, and the endpoints of the lower action interval are $`\lambda(1\pm a/2)`$. This remains a result after the coefficient is defined at **fixed channel**, for either average or maximal error and arbitrary list bounds. We make no statement about a uniform coding remainder.

The cubic coefficient agrees with [*A cubic correction from the past of a rare feedback event*](a-cubic-correction-from-the-past-of-a-rare-feedback-event.md). The method here proves (3) directly on deterministic trees. Using a value expansion at the two endpoints in place of a secant bound would not rule out jumps. In the proof, constants are uniform over finite trees; all estimates on a branch apply to subpaths starting at the root.

### 2. Deterministic response estimates

Use normalized Hermites $`H_i`$, where $`H_0=1,\ {\cal L}H_i=-iH_i/2,\ D H_i=-\sqrt{i+1}\,H_{i+1}`$. For a space-time forcing F write $`{\cal V}F`$ for the mass-zero solution from zero with coefficients

```math
       ({\cal V}F)_i(t)=-\sqrt{i+1}\int_0^t e^{-i(t-r)/2}F_{i+1}(r)\,dr,
                                \qquad i\ge1.                      \tag{5}
```

Subscripts i mean Hermite coefficients. By Cauchy on each integral and summation,

```math
      \|{\cal V}F\|_*:=\sup_t\|{\cal V}F(t)\|_2
                          \le\sqrt2\left(\int\|F_t\|_2^2dt\right)^{1/2}.
```

Use $`\|\cdot\|_*`$ for the same supremum on other paths. The solution is continuous in second norm by truncation. For bounded selectors and bounded input energy, write $`\rho=1+a z`$ and solve

```math
       z={\cal V}\big[\beta (g+a u)(1+a z)\big],\qquad
       z^0={\cal V}[\beta g].                                      \tag{6}
```

It is convenient first to solve this without the moment constraint. In our constructions u may depend on z at the current time, measurably in time and locally Lipschitz from second norm to uniform norm, uniformly in time on each fixed finite tree for fixed parameters. Existence and uniqueness in (6) follow by contraction on short intervals: (5) gives the Lipschitz factor times the input second norm on the interval. A bound $`\|z\|_*\le C`$ follows by absorbing $`C a\|z\|_*`$ for small a. This prevents blowup, and the interval procedure extends over each edge. Moreover

```math
                  \|z-z^0\|_*\le C a .                             \tag{7}
```

These estimates apply to any witness as well. All uses below have input norm at most $`3S_0+1`$.

The moment constraint in (1) is exactly

```math
 B_t+(x u_t,\rho_t)=0,\qquad B_t=(H,z_t).
```

Write $`A_t=(U,\rho_t)`$. The extreme choices $`u^\pm=\pm g\operatorname{sign}(x)/2`$ give moments $`\pm A_t`$. Since $`z^0`$ is odd, $`A_t=A+O(a^2)`$ by (7). Once the constraint holds, $`\rho`$ from (6) is a nonnegative density. Here are details, since we use signed paths before checking the constraint. The equation then holds also in degree zero. Freeze the resulting bounded measurable selector. Start a stationary OU process and change its drift by $`a\beta_t(g+a u_t)`$ at its current state, using a Brownian exponential. Multiply its law at t by the path weight

```math
        \exp\left[-\int_0^t a\beta_r X_r(g+a u_r)(X_r)\,dr\right].
```

On each fixed path of finite duration these positive laws have bounded second norm densities relative to $`\gamma`$, by bounded drift energy and $`|x|g\le1`$. Itô's formula gives the full weak equation in (1). It has a unique bounded second norm solution for the frozen coefficients by (5) on differences, including now the constant mode, whose forcing integrates without decay and is handled on short intervals by Cauchy. Hence these positive densities equal $`\rho`$.

For functions $`w_t`$ bounded by $`C g`$, set

```math
        B_t^0=(H,z_t^0)=\int_0^t q_y\beta_{t-y}\,dy,\qquad
        G_t(w)=\int_0^t\beta_{t-y}(K_y,w_{t-y})\,dy .
```

In fact $`(H,{\cal V}F(t))=\int_0^t(K_y,F_{t-y})dy`$ and
$`\int_0^\infty\|K_y\|_2^2dy\le2\|H\|_2^2`$ by (5). Expansion of (6) and $`(K_y,g z^0)=0`$ by parity give

```math
                B_t=B_t^0+a G_t(u)+O(a^2).                         \tag{8}
```

All errors here are uniform in time, including for selectors depending on z.

We first obtain $`S(a)=S_0+O(a)`$ without using (4). If $`\|\beta\|_{L^2(dt)}\le S_0-Ca`$ then $`|B_t^0|\le A-C\sigma a`$. Solve (6) using $`u_t`$ equal to $`u^+`$ times $`-B_t/\max(A_t,A/2)`$ clipped to $`[-1,1]`$. For large fixed C, (7) ensures exact moments. The construction respects branches. Conversely a single input with norm $`S_0+Ca`$ can make $`B_t^0`$ arbitrarily close to $`\sigma(S_0+Ca)`$ at a late t, by approximating a reversed q profile by piecewise constants. For C sufficiently large (7) rules out a witness, since $`|B_t|\le A_t`$ must hold even at endpoints by continuity. This proves the rough estimate.

### 3. The local minimization at a nearly extremal time

We give quantitative estimates to handle the small lags, where both the moment slack and the smoothness of the test deteriorate. Put $`d_y=\min(1,y)`$. For $`y>0`$,

```math
 \begin{split}
   &q_y>0,\quad q_y\asymp e^{-y/2},\qquad
      q_y'=-(c_0/2)e^{-y/2}+O(e^{-3y/2})\quad(y\ge1),\\
   &|R'(y)|\le C,\qquad 1-R(y)\ge c_1 d_y,\\
   &\|K_y\|_1\le C e^{-y/2},\qquad
     \sup_{|x|\le1}(|K_y|+d_y|\partial_y K_y|)
                               \le C e^{-y/2} d_y^{-1/2},\\
   &\sup_{|x|\le1/2}(|K_y|+|\partial_y K_y|)\le C e^{-y/2}.
 \end{split}                                                       \tag{9}
```

Here $`c_0,c_1>0`$. To verify these facts use
$`T_yH(x)=E H(Mx+\sqrt{1-M^2}N)`$ with $`M=e^{-y/2}`$ and N standard normal. At small y differentiation of the transition density once in x costs $`O(y^{-1/2})`$ in integral norm, and an additional y derivative costs $`O(y^{-1})`$, for bounded x. This follows by scaling to N, with polynomial factors of bounded normal moments. On $`|x|\le1/2`$ subtract the linear function first; the remaining tails beat those factors. The integrated bound uses the bounded ordinary derivative and two jump masses of H, averaged under the stationary law. At large y expand in M, with linear term $`M x\gamma(xH)`$ in $`T_yH`$, odd powers only, and differentiate on bounded x. The integrated bound also follows directly by differentiating the normal kernel and using $`|T_yH(x)|\le C M |x|`$ by oddness. Integration by parts gives (2)'s formula for q, positive by reflection. At zero $`T_yH(1)\to1/2`$, with derivative $`O(y^{-1/2})`$: in the truncated normal integral the upper endpoint is $`(1-M)/\sqrt{1-M^2}`$ and the lower endpoint has exponentially small density. Thus $`q'`$ is integrable. The bound for $`1-R`$ follows by Cauchy and the lost integral $`\int_0^y q_r^2dr`$.

The maximum in (2) exists by weak compactness. By parity and sign reversal the minimum at either moment $`\pm AR(y)`$ is $`-P(y)`$. The objective value is measurable in y, for instance by continuity on compact subintervals using mixing with $`u^\pm`$ to adjust moments. Positivity of P follows from using $`R(y)u^++(1-R(y))g/2`$ with $`(K_y,u^+)=0`$ and $`(K_y,g)=q_y>0`$.

A useful saving comes from a near-endpoint moment. If $`|w|\le g/2`$ and
$`A-|(x,w)|\le C d_y`$, then

```math
    |(K_y,w)|\le C' e^{-y/2}\sqrt{d_y},\quad
    |(\partial_y K_y,w)|\le C' e^{-y/2}/\sqrt{d_y}.                 \tag{10}
```

Subtract the corresponding odd extremizer $`u^\pm`$. The integral of $`|x||w-u^\pm|`$ is the moment gap. Thus the difference has first norm $`O(d_y)`$ off $`[-1/2,1/2]`$ and $`O(\sqrt{d_y})`$ on it, the latter by splitting at $`\sqrt{d_y}`$. Use (9). The derivative estimate also holds at lags within $`\min(y/2,1)`$ of y with this same moment hypothesis, after changing constants.

Fix an old witness at width a with $`\|\beta\|_{L^2(dt)}\le S(a)`$. At any terminal time t and sign $`s=\pm1`$ measure the mismatch

```math
        d=\|\beta_{t-\cdot}-s c q_\cdot\|_{L^2(0,\infty)}
```

using zero input before time zero. We claim

```math
 \begin{split}
 sG_t(u)&\ge -A\chi-C(d+a),\\
 sG_t(u^*)&\le -A\chi+C(d+a)
 \end{split}                                                       \tag{11}
```

where the second uses **one** additional selector $`u^*`$, on this whole tree, with $`|u^*|\le g/2`$ and $`(x u_t^*,\rho_t)=-B_t`$. It is not asserted to generate this old density. It will be used only for mixing at a neighboring width.

Here is the construction and proof. By (7), for $`0<y\le t`$

```math
                   B_{t-y}=s A R(y)+O(d+a).                        \tag{12}
```

Indeed insert the reversed input approximation in $`B^0_{t-y}`$. Replacing $`s\beta_{t-y}`$ by $`c q_y`$ in either G costs $`O(d)`$ by (5). Lags greater than t in the ideal integral of $`q_yP(y)`$ cost $`O(d)`$ as well. It suffices to consider $`d+a`$ small. Discard lags $`y<C_1(d+a)`$ and $`e^{-y/2}<C_1(d+a)`$ at cost $`O_{C_1}(d+a)`$, by (9); $`C_1`$ is a sufficiently large absolute constant. For retained lags, the target moment $`-s A R(y)`$ is away from both endpoints by at least $`c_2 d_y`$. Its distance to the nearer endpoint is also at most $`C d_y`$, by (9).

The actual selector u has Gaussian moment within $`C(d+a)`$ of the target by (12) and $`\|\rho-1\|_2\le C a`$. Change to the target by mixing with $`u^\pm`$, with proportion at most $`C(d+a)/d_y`$. By (10) and oddness of the added extremizer, this changes the objective by at most
$`C e^{-y/2}(d+a)/\sqrt{d_y}`$.
Integrate against $`c q_y`$ to obtain the first inequality of (11).

For the other direction take a fixed large $`L_0`$ such that
$`Q(y)=c\int_{L_0}^{L_0+1} q_{y+r}\,dr`$
has $`Q(y),-Q'(y)\asymp e^{-y/2}`$ on the whole half-line. At each time l on the tree, compare

```math
                  \int_{L_0}^{L_0+1}\beta_{l-r}\,dr
```

with the signed values $`\pm Q(y')`$ on a finite grid from a to $`2\log(1/a)+1`$ with step at most a. Choose the nearest value, breaking ties deterministically. Use a preselected minimizer at the indicated lag $`y'`$ with Gaussian moment minus the indicated sign times $`A R(y')`$. Mix it with $`u^\pm`$ to impose $`(x u_l^*,\rho_l)=-B_l`$, which is possible since the old witness is feasible. These choices are measurable and use no extension of the branch beyond l.

At $`l=t-y`$ for a retained lag, the statistic differs from $`s Q(y)`$ by at most d. The selected sign is s and

```math
                |y'-y|\le C(d+a)e^{y/2}\le\min(y/2,1) .            \tag{13}
```

This follows from the slope of Q, first comparing on a unit interval to localize; increase $`C_1`$ if necessary. The error for the target Gaussian moment is at most $`C(d+a)e^{y/2}`$. Both moments have endpoint gaps between $`c_3 d_y`$ and $`C d_y`$, and the same lower bound, with a smaller constant, holds for their needed perturbations by (12) and $`\rho_l-1`$. In particular the mixing proportion used for $`u^*`$ is at most $`C(d+a)e^{y/2}/d_y`$.

To compare objectives, first move an ideal minimizer at y to the Gaussian target at $`y'`$ by the same kind of mixing. Its objective changes by $`O((d+a)/\sqrt{d_y})`$, by (10); changing the lag in the objective obeys this bound by the derivative there and (13). The minimum at $`y'`$ can only be smaller. Moving the chosen minimizer back to lag y and imposing the actual moment give the same error bound. Since $`\int q_y/\sqrt{d_y}\,dy<\infty`$, this proves the second inequality of (11). This is why the integrable estimate (10), rather than just a uniform norm on a fixed lag window, is useful.

A consequence needed below is

```math
                  \sigma S(a)\le A(1+\chi a)+C a^2 .               \tag{14}
```

Use $`s=1`$ and take a single long branch with reversed input arbitrarily close in second norm to $`S(a)q/\sigma`$ and norm at most $`S(a)`$. This is possible with step inputs, including after extending by zero. Then $`d=O(a)`$ in the limit of these approximations by §2. Equations (8), (11) and $`B_t\le A_t=A+O(a^2)`$ give (14).

### 4. How often the old witness is near a boundary

Choose $`s=s_t`$ to be the sign of $`B_t`$, taking the positive sign at zero. Write

```math
        D_t=A_t-|B_t|\ge0,\qquad F_t=s G_t(u)+A\chi,\qquad
        d_t=\|\beta_{t-\cdot}-s c q_\cdot\|_{L^2(0,\infty)} .
```

D with time subscript is a gap, not a differential operator. The important estimates are

```math
 \begin{split}
  F_t&\ge-C(d_t+a),\\
  d_t^2&\le C(D_t+a^2)+2c a F_t ,\\
  \int_{\{D_t\le h\}}\beta_t^2\,dt&\le C(h+a)\qquad(h>0).
 \end{split}                                                       \tag{15}
```

Indeed the first is (11). For the second expand the square defining $`d_t`$, use the full energy bound $`S(a)^2`$, (14), and

```math
              s B_t^0=A-D_t-a F_t+a A\chi+O(a^2)
```

by (8). The two terms of order a involving $`\chi`$ cancel.

For the third, if $`D_t\le h`$ then $`s B_t^0\ge A-C(h+a)`$ by (7). Thus by Cauchy the energy already used is at least $`S_0^2-C(h+a)`$. After the first such t there remains only $`C(h+a)`$, by (14), and the input energy has no atom. This applies along each entire path, with no count of visits. Summing over $`D_t\le a^2`$ and dyadic ranges $`h<D_t\le2h`$ from $`h=a^2`$ to a fixed constant gives

```math
                    \int\frac{\beta_t^2}{\sqrt{D_t+a^2}}dt\le C.     \tag{16}
```

Indeed the summands above the first range are $`O(\sqrt h+a/\sqrt h)`$.

If $`|w|\le g/2,\ (xw,\rho_t)=-B_t`$, then, at this t,

```math
 \begin{split}
  \gamma[|x|\,|w-u^{-s}|]&\le C(D_t+a^2),\\
  \|w-u^{-s}\|_2&\le C(D_t+a^2)^{1/4},\\
  |(xw,z_t^0)|&\le C(\sqrt{D_t}+a).
 \end{split}                                                       \tag{17}
```

The first integral with weight $`\rho_t`$ instead is exactly $`D_t`$. If the displayed unweighted integral is M, the difference is at most $`Ca\sqrt M`$ by (7) and support, proving the first line. Split near zero at $`\sqrt{D_t+a^2}`$ to get the second. For the third subtract the odd selector, since $`x u^{-s}`$ is even and $`z^0`$ odd, and use $`\|x(w-u^{-s})\|_2\le C\sqrt M`$.

### 5. Transferring a whole witness

Let $`b=a+\delta`$ with $`0<\epsilon=|\delta|\le a^3`$. Set

```math
               r=1+\chi\delta-M a\epsilon                          \tag{18}
```

where the constant M will be chosen large. We will prove

```math
                         S(b)\ge r S(a).                           \tag{19}
```

Take any tree with input norm at most $`rS(a)`$ on every branch and divide its inputs by r, calling the divided inputs $`\beta`$. Take a common old witness for $`\beta`$, at width a. All notation of §§3–4 refers to this witness.

Our preliminary new selector $`\bar u`$, still with the old moment constraint, is

```math
 \begin{array}{lll}
   \delta<0:&\bar u=u, & w=u,\\
   \delta>0:&\bar u=(1-2\delta/b)u+(2\delta/b)u^*, & w=2u^*-u .
 \end{array}                                                       \tag{20}
```

Thus $`b\bar u-a u=\delta w`$. The first combination for $`\delta>0`$ is convex. The signed w is **not** a proposed selector. The factor 2 will give the same favorable term $`-F_t`$ for both signs of $`\delta`$.

The actual new path has $`\rho'=1+b z'`$, driven by $`r\beta`$ and a selector $`u'`$ correcting $`\bar u`$. We describe a clipped construction so all estimates can be used before correctability is known. At the current time let

```math
          {\cal R}=(H,z')+(x\bar u,\rho'),\qquad s=s_t .
```

If $`s{\cal R}>0`$, mix toward $`u^{-s}`$ (outward correction); if $`s{\cal R}<0`$, mix toward $`u^s`$ (inward correction). The word outward refers to requesting a more extreme compensating moment. With

```math
          d_{\rm out}=s(x(\bar u-u^{-s}),\rho'),\qquad
          d_{\rm in}=s(x(u^s-\bar u),\rho'),
```

the proposed proportions are the positive parts of $`s{\cal R}`$ and $`-s{\cal R}`$, respectively, divided by the appropriate denominator. Replace both denominators by their maximum with $`a^2/4`$. Cap the two proportions further by 1 and, respectively, by

```math
                \frac{K\epsilon}{\sqrt{D_t+a^2}},\qquad K\epsilon ,  \tag{21}
```

where K is a large fixed constant taken **before** M. At most one proportion is positive. Define $`u'`$ by this mixing and use (6) at width b. The construction has the local Lipschitz property in §2: s and the old data are fixed when evaluating a candidate $`z'`$, and the two positive parts do not switch discontinuously at zero. Thus the signed new path exists. All operations respect the shared edges.

We give estimates uniform for $`M a\le1`$ and fixed K; constants with subscript K may depend on K. Put $`h=u'-\bar u`$. From (17), (21) and (16),

```math
 \|h_t\|_2\le C K\epsilon (D_t+a^2)^{-1/4},\qquad
 \sup_t\|h_t\|_\infty\le C K\epsilon/a,\qquad
            \int\beta_t^2\|h_t\|_2^2dt\le C K^2\epsilon^2 .          \tag{22}
```

The supremum in time alone would miss a power of a.

The expansion needed for the transfer, in the path norm of §2, is

```math
 \begin{split}
   z'-z&=(r-1)z^0+\delta{\cal V}[\beta(w+g z^0)]
                                           +O_K(a\epsilon),\\
   \rho'-\rho&=\delta z^0+O_K(a\epsilon).
 \end{split}                                                       \tag{23}
```

For the first line, the new flux minus the old one is

```math
     (\delta w+b h)(1+b z')+(g+a u)(\delta z+b(z'-z)).
```

In the norm $`(\int\beta_t^2\|\cdot\|_2^2 dt)^{1/2}`$, the term $`b h(1+b z')`$ is $`O_K(a\epsilon)`$, using both the integrated and uniform estimates of (22). Thus first (5) and absorption of $`C b\|z'-z\|_*`$ give $`\|z'-z\|_*\le C_K\epsilon`$. Then the flux difference is $`\delta(w+g z^0)+O_K(a\epsilon)`$ in that weighted norm. In addition the factor r on the new flux contributes $`(r-1)g+O(a\epsilon)`$. This proves the first line, and the second follows from (7). In particular (23) does not carry an error $`O(a^2)`$ independent of the separation.

### 6. Why clipping is unnecessary

By (23), (8)'s parity calculation and the old moment equality,

```math
 {\cal R}=(r-1)B_t^0+\delta\big[G_t(w)+(x\bar u,z_t^0)\big]
                                             +O_K(a\epsilon).
                                                                    \tag{24}
```

In particular $`|{\cal R}|\le C\epsilon`$ after a is sufficiently small for K and M, with an absolute constant independent of these two choices. We now show that an outward residual obeys the stronger estimate

```math
           s{\cal R}/\epsilon\le C\sqrt{D_t}+C_K a-M a\,s B_t^0 .     \tag{25}
```

Indeed $`s B_t^0=A+O(D_t+a)`$. If $`\delta<0`$, the combination of the terms with $`\chi`$ and $`G_t(w)`$ after dividing by $`\epsilon`$ and multiplying by s is $`-F_t+O(D_t+a)`$. If $`\delta>0`$, by (11) and (20) the same combination is at most $`-F_t+O(D_t+d_t+a)`$. Apply (17) to the term with $`\bar u`$. It remains to bound $`-F_t+C d_t`$. From (15), if $`F_t\le0`$ then $`d_t\le C(\sqrt{D_t}+a)`$ and $`-F_t\le C(d_t+a)`$. Otherwise

```math
        d_t\le C(\sqrt{D_t}+a)+C\sqrt{a F_t},
```

so the negative term absorbs the last square root up to $`O(a)`$. This proves (25), with the constant on $`\sqrt{D_t}`$ independent of K and M.

The denominators before their artificial lower cutoff satisfy

```math
        d_{\rm in}=A_t+|B_t|+O_K(\epsilon),\qquad
        d_{\rm out}=D_t+O_K(\epsilon)
```

by (23). Thus the inward proportion, when needed, is at most $`C\epsilon`$ with an absolute constant. For $`D_t`$ below a sufficiently small fixed threshold we have $`s B_t^0\ge A/2`$. Choose M sufficiently large **after** K to absorb $`C_K a`$ in (25) there and force $`s{\cal R}<0`$ if $`D_t\le a^2`$. So when an outward correction is needed, $`D_t>a^2`$, and $`s{\cal R}\le C\epsilon\sqrt{D_t}`$ with an absolute constant, also above that threshold by (24). Since $`\epsilon\le a^3`$, now $`d_{\rm out}\ge D_t/2`$, and the proportion is at most $`C'\epsilon/\sqrt{D_t+a^2}`$. Take K larger than these absolute bounds, then M as specified, then a small enough. All needed proportions are below one and none of the modifications bind. This order is legitimate because the constants used to choose K are independent of K and M; only the required smallness of a and the later choice of M depend on K.

It follows that the moment is exact almost everywhere. The positivity argument in §2 now applies on every branch. We have constructed a witness at width b and thus proved (19).

### 7. Arbitrarily close widths

Equation (19) and its reverse with the roles of widths interchanged give

```math
    \left|\log S(b)-\log S(a)-\chi(b-a)\right|
                      \le C\max(a,b)\,|b-a|
```

for all sufficiently small positive a,b with $`|b-a|\le\min(a,b)^3`$. We used $`\log(1+x)=x+O(x^2)`$ at this last step. A finite subdivision gives the bound for any two small positive widths. By the rough estimate of §2 it passes to zero as well. This proves (3) and then (4). $`\square`$

In this proof an old selector is not assumed to optimize anything at earlier times. Its possible loss enters twice: it contributes to the mismatch of a late input against the ideal reversed profile, and it also appears with a favorable sign in the change of moment. This is why the same secant estimate works even if different trees control the budget at two arbitrarily close widths. The proof does not address the existence of jumps away from zero.
