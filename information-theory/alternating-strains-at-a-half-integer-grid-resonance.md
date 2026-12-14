# Alternating strains at a half-integer grid resonance
## A varying stiffness and a quadratic displacement of the least gain

*Research draft, not externally reviewed or formally verified. The optimization below concerns a local interval cost, not a finite-code remainder.*

> **导读**　两把尺配准时，若格距比是整数加半，母尺每往前一格，副尺上的相对位置就可能变。反过来看更清楚：沿副尺往前走，相邻两格看见的是母尺上相差半格的两个位置。微调这两格时，拉长一格、缩短另一格，即使不改平均间距，也能降低代价。
>
> 算完这项交替修正，锁相模型的刚度变成相位的函数。伸缩比取整时，格距比的微小误差现在产生二次而非四次收益。一般情形下，让这份收益最小的伸缩比偏移也是二阶，不再是三阶；偏向哪边由一个显式参数决定。

### 1. Statement

For comparison the integer registration has constant stiffness [L, Phase locking at an integer grid resonance](phase-locking-at-an-integer-grid-resonance.md). There the gain at integer dilation is quartic in the spacing mismatch and the displacement of the minimum is cubic [I, A cubic offset inside the phase-locking window](a-cubic-offset-inside-the-phase-locking-window.md). Here we solve the corresponding scaled problem at a **nonintegral half-integer**. Our inputs are the registration identity and estimates of [R, When independent grid phases are optimal](when-independent-grid-phases-are-optimal.md), §§2,4–6, and the stationary and finite formulations [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md), Theorems 1–2. We recall the parts of the argument of [L] needed to specify the change in the proof.

Take two jointly stationary grids of knots on the line, locally finite and unbounded in both directions, called root and leaf. Put $`e_i(s)=(s-u)(v-s)`$ on each cell $`[u,v]`$ of grid i, root first. Fix $`c,b>0`$, $`p=c/(c+b),\ q=1-p`$,

```math
   k=2\delta+1,\quad \delta\ge1\text{ integral},\qquad
   M\in\{1/2,3/2,5/2,\ldots\},\qquad m=\delta+1.
```

For small d and r set

```math
 B=k+d,\quad l=M+r,\quad \beta=(B-p)/q,\qquad
 w=b\beta^2(1+p)/12,\qquad c_0=6\{l^3w-c(2-p)/12\}.
```

Here $`c_0>0`$, since $`pq(2-p)/((k-p)^2(1+p))<1/8`$. At total intensity $`1+1/l`$ the local cost and normalized gain are

```math
 \begin{split}
 f(s)&=c_0 e_0(s)+\min_u\{c[u^2+e_0(s+u)]
                         +b[u^2+\beta^2 e_1(s+u/\beta)]\},\\
 G(r,d)&=l^3+l^2-\inf E f(0)/w .
 \end{split}                                                       \tag{1}
```

Here $`l^3+l^2`$ is the best normalized cost for independent grids, attained at regular spacings $`1,l`$ with independent uniform phases. By [P] one may take a minimizing law with the gaps in a common compact subinterval of $`(0,\infty)`$, uniformly for parameters near the given registration. On an interval of length $`N/(1+1/l)`$ with N total cells, endpoints included on both grids and both shifted arguments restricted to the interval, the value has an additional $`O(N^{-1})`$ error.

Put

```math
 \begin{split}
 a&=\frac{kq}{k-p},\qquad C=\frac{24pq}{k(k-1)(k-p)(1+p)},
                      \qquad K_0=\frac{3M}{M+1},\\
 P_1(\theta)&=
 \begin{cases}
       \theta^2/(2(1-a)),&0\le\theta\le (1-a)/2,\\
       1/8-(1/2-\theta)^2/(2a),&(1-a)/2\le\theta\le1/2 ,
 \end{cases}\\
 P_1(1-\theta)&=P_1(\theta),\qquad P_1(\theta+1)=P_1(\theta).
 \end{split}                                                       \tag{2}
```

For a one-periodic function g write $`g_\pm(\theta)=(g(\theta)\pm g(\theta+1/2))/2`$; use $`\overline g=\int_0^1 g`$ also on functions of period one half. Define

```math
 \begin{split}
 V&=(P_1)_+-(1+a)/24,\quad
 D_1(\theta)=m\delta\{P_1'(\theta+1/2)-P_1'(\theta)\},\\
 L&=C D_1/M,\qquad
                   K(\theta)=K_0-L(\theta)^2/12.                    \tag{3}
 \end{split}
```

The force L changes sign under a half-step. The potential V and stiffness K have period one half, $`\overline V=0`$, and $`0<K\le K_0`$. Indeed $`|D_1|\le m\delta`$, and $`Cm\delta/M\le1.072`$ by [R, §6]. On $`0\le\theta\le1/4`$,

```math
       -D_1/(m\delta)=\min\{\theta/[a(1-a)],1/(2\max(a,1-a))\},
```

so K is never constant. On the open quarter interval $`V'`$ has the strict sign of $`2a-1`$ unless $`a=1/2`$, when $`V\equiv0`$; use the two ramps in (2).

Take $`r=t\tau,\ d=t^2\sigma`$, $`t\downarrow0`$. Write $`W=\sigma CV,\ W_*=\min W`$. Set

```math
 \tau_c=\overline{\sqrt{K(W-W_*)}}/K_0 .
```

If $`|\tau|\le\tau_c`$, put $`z=W_*`$. Otherwise take the unique $`z<W_*`$ with

```math
                    \overline{\sqrt{K(W-z)}}=K_0|\tau| .           \tag{4}
```

**Theorem 1.** Uniformly for bounded $`\sigma,\tau`$ and the other data fixed,

```math
                \boxed{\ G(t\tau,t^2\sigma)
                          =-t^2(K_0\tau^2+z)+O(t^3).\ }            \tag{5}
```

The coefficient of the gain is strictly positive if $`\tau\ne0`$ or $`W\not\equiv0`$. In particular

```math
           G(r,0)=\left(\frac{K_0^2}{(\overline{\sqrt K})^2}
                                      -K_0\right)r^2+O(|r|^3).
```

**Corollary 2.** If $`a\ne1/2`$, then near the origin

```math
                    G(r,d)\asymp r^2+|d|.
```

For any sufficiently small fixed $`d_0>0`$, every minimizing d on $`[-d_0,d_0]`$ for small $`r\ne0`$ satisfies

```math
        d=s_*r^2+O(|r|^{5/2}),\qquad
                    \operatorname{sgn}(s_*)=\operatorname{sgn}(1-2a).
                                                                    \tag{6}
```

The constant $`s_*`$ is the unique $`\sigma`$ maximizing z for $`\tau=1`$; it is in the unlocked region and is characterized there by
$`\overline{V\sqrt{K/(\sigma CV-z)}}=0`$.
The order in (5) does not determine the gain at $`r=0,\ d\ne0,\ a=1/2`$.

### 2. What alternates

Write $`F_i`$ for continuous lifts which increase linearly by one in each cell of grid i and take integer values at knots. If the leaf starts at $`z_j`$, use

```math
   \phi(s)=F_0(s)-M F_1(s)-\delta M\pmod{1/2},\qquad
   \theta_j=F_0(z_j)-\delta M\pmod1 .
```

These phases do not depend on the integer origins. The first is used for functions of period one half and the second on the leaf for general functions of period one. Define

```math
 \begin{split}
 v&=\frac{K_0\tau}{\overline{\sqrt{K(W-z)}}}\sqrt{\frac{W-z}{K}},
        \qquad A=-\frac{v-\tau}{M(M+1)},\\
 Z_+&=\tau+\frac{M(v-\tau)}{M+1},\qquad
                 Z_-=-Lv/6,\qquad Z=Z_++Z_- .
 \end{split}                                                       \tag{7}
```

Use $`v=0`$ if the denominator vanishes. All these functions are bounded and Lipschitz uniformly in Theorem 1. For the square root this uses $`|W'|^2\le2\,{\rm Lip}(W')(W-z)`$, by Taylor's inequality.

**Theorem 3.** Fix $`\tau,\sigma`$ with $`\tau\ne0`$ or $`W\not\equiv0`$. Consider laws with common gap bounds and normalized cost within $`o(t^2)`$ of optimal. At a spatially typical point s let x,y be the root and leaf lengths there, and j the index of its leaf. Then in square norm

```math
             x=1+tA(\phi(s))+o(t),\qquad y=M+tZ(\theta_j)+o(t).
                                                                    \tag{8}
```

In lock the phase $`\phi(s)`$ tends to the unique minimum of W on the half-circle. Outside lock it converges in law to the probability proportional to $`d\phi/|v(\phi)|`$. In this case the alternating shift $`Z_-`$ in (8) does not vanish in the limit in square norm. In both regimes, for every continuous half-period test g,

```math
          E\!\left[g(\phi)\left(\frac{M\phi'}t-v(\phi)\right)\right]
                                                               \to0 .
```

The weak testing in this assertion is deliberate: the actual scaled derivative retains a microscopic oscillation outside lock.

For intuition put $`u=Z_+-MA`$, and let H be the alternating part of the leaf strain. The effective energy before eliminating H is

```math
  3M^3A^2+3(Z_+-\tau)^2+3H^2+LH u+W.
```

At fixed u the best choice has $`H=-Lu/6`$. Minimization in the remaining common strain leaves $`K u^2-2K_0\tau u+K_0\tau^2+W`$. What needs justification is that more complicated microscopic variations, including strains that are not pointwise small, cannot lower this energy.

### 3. A marked-sum calculation

Write $`\langle\sum\rangle`$ for an expected sum per unit length marking gaps at their left ends. All arguments use the uniform positive gap bounds; one may equivalently first sum on long intervals, ignoring bounded end enlargements before division by length. Let

```math
 \begin{split}
 \xi&=x-1,\qquad \zeta=y-M,\\
 {\cal X}_A&=\left\langle\sum_x(x+2)(\xi-tA)^2\right\rangle,\qquad
 {\cal Y}_Z=\left\langle\sum_y(y+2M)(\zeta-tZ)^2\right\rangle.
 \end{split}
```

Here and through §4, A can be any uniformly bounded Lipschitz half-period function evaluated at root starts, and Z any uniformly bounded Lipschitz one-period function at $`\theta_j`$. As in [L, §2] let $`U_a`$ be $`x^2P_1(F_0)`$ on each root gap x, and set

```math
 \mathcal T_\rho(U)=
 \left\langle\sum_j
       \left\{\int_{z_j-(\rho-1)y_j/2}^{z_j+(\rho+1)y_j/2} U
                         -\rho\int_{z_j}^{z_j+y_j}U\right\}\right\rangle.
```

Use (2) with B in place of k to define $`C(B),a(B)`$. By [R, (7),(8),(10),(17)] and the tangent calculation [L, (9)], the excess of a configuration above the independent cost, in units w, is

```math
    l^3 {\cal X}_0+\left\langle\sum_y(y+2l)(\zeta-t\tau)^2\right\rangle
                          + C(B)\mathcal T_B(U_{a(B)}).             \tag{9}
```

For excess at most $`O(t^2)`$, one has $`{\cal X}_0+{\cal Y}_0=O(t^2)`$. Indeed at $`r=d=0`$ the same expression controls a positive multiple of these two sums by the strict inequalities [R, (24),(25)] (the estimate for the three terms does not require any given intensity). The change in the mixed term is $`O(t^2)`$ by boundedness and Lipschitz dependence of profiles. The change in the other terms is $`O(t^2+t({\cal X}_0+{\cal Y}_0)^{1/2}+t({\cal X}_0+{\cal Y}_0))`$, as required.

Let D denote the local maximum of $`|\xi|,|\zeta|`$ over a sufficiently large fixed neighborhood. It is bounded and has second moment $`O(t^2)`$ in either marked or spatial means, by bounded overlap. We can enlarge that neighborhood by any of the fixed amounts used below. The lift $`\phi`$ has oscillation $`O(D)`$ locally; $`\theta_{j+1}=\theta_j+1/2+O(D)`$ modulo one. Thus for a bounded Lipschitz function g of period one, the field $`g[\theta]`$ having value $`g(\theta_j)`$ throughout leaf j satisfies

```math
           E\,g[\theta]=E\,g_+(\phi)+O(t).
                                                                    \tag{10}
```

Indeed replace the marks y by M and average the sum with its shift by one index. This estimate alone does not allow replacing g by its even part against an arbitrary first-order strain.

The dilation expansion is

```math
        C(B)\mathcal T_B(U_{a(B)})
                         = C\mathcal T_k(U_a)+t^2 E W(\phi)+O(t^3).
                                                                    \tag{11}
```

To see this, replace the k subtracted integrals by the translates through $`(i-\delta)M,\ 0\le i<k`$; each list of intervals tiles the line. The resulting summand vanishes for $`\zeta=0`$, so altering the profile and coefficient at k costs $`O(t^2\langle\sum|\zeta|\rangle)`$. The derivative with respect to dilation at k is

```math
   \left\langle\sum_j\frac{y_j}{2}
   [U_a(z_j-\delta y_j)+U_a(z_j+m y_j)]\right\rangle-EU_a .
```

The two endpoint arguments in root phase are $`\theta_j,\theta_j+1/2`$ up to $`O(D)`$, because $`kM`$ is half-integral. Also $`EU_a=\overline{P_1}+O(t)`$ by the cell integral, and the Taylor error of the dilation is $`O(t^4)`$ by spatial Lipschitz continuity. This proves (11).

Clip $`U_a`$ to P as in [R, (15),(16)], keeping gaps up to $`6/5`$ unchanged, inserting a central plateau into the profile of length $`6/5`$ on longer gaps. P lies between 0 and .18; its Lipschitz constant in the two distances to the ends in maximum norm, and along the line, is at most $`L_0=.6`$. Its first spatial derivative is uniformly Lipschitz. Replacing $`U_a`$ by P in a lower estimate for $`C\mathcal T_k`$ costs at most

```math
     C k Q_* {\cal X}_A/24+O(t^3),\qquad
          Q_*=\begin{cases}2,&a\le4/5,\\7/3,&a>4/5.\end{cases}
```

This follows by keeping just the negative part and using [R, (16)], since the marked mass of clipped cells is $`O(t^2)`$. Locally
$`P=P_1(F_0)+O(D)`$, also with first spatial derivative error $`O(D)`$ off knots. In particular the error function is continuous with local Lipschitz constant $`O(D)`$.

Use $`s_j=z_j-\delta M`$ and the difference

```math
 Q_M P(s)=\delta(P(s)+P(s+kM))-\sum_{i=1}^{k-1}P(s+iM),\qquad
 H_j=\int_0^1Q_M P(s_j+\eta\zeta_j)\,d\eta .
```

We need a signed version of the double-cell cancellation:

```math
              \boxed{\ \left\langle\sum_j Z(\theta_j) H_j\right\rangle
                        =-E\{Z_-D_1(\phi)\xi\}+O(t^2).\ }           \tag{12}
```

Here and below products such as $`Z_-D_1(\phi)`$ mean that the entire half-period product is evaluated at $`\phi`$. By cancellation separately among even and among odd indices of Q, $`Q_M P`$ has derivative $`O(D)`$ locally. Thus one may replace $`H_j`$ by $`Q_M P(s_j)`$ with error $`O(D^2)`$. Pair the terms of Q as

```math
 \sum_{i=1}^\delta\{P(s)-P(s+2iM)
                          +P(s+kM)-P(s+(k-2i)M)\}.
```

First remove the error function $`P-P_1(F_0)`$ in this formula. In each difference its second argument a distance $`2iM`$ forward can be evaluated instead with index $`j+2i`$ at the first offset: the location error is $`O(D)`$, hence the cost $`O(D^2)`$. Reindex; $`Z(\theta_{j+2i})-Z(\theta_j)=O(D)`$ and the error function is $`O(D)`$. This proves the removal in the sum, without requiring that the individual root strains repeat.

The first difference for $`P_1(F_0)`$ is

```math
           P_1'(\theta_j)\int_{s_j}^{s_j+2iM}\xi(s)\,ds+O(D^2),
```

by $`F_0'=1-\xi+O(D^2)`$ and integrality of $`2iM`$. The second has the negative sign, uses $`P_1'(\theta_j+1/2)`$, and integrates from $`s_j+(k-2i)M`$ to $`s_j+kM`$. In each of the two integrals replace the length by $`s_{j+2i}-s_j`$, paying $`O(D^2)`$. For either common offset each location then belongs to exactly $`2i`$ intervals, with consecutive indices. There are i of each phase up to $`O(D)`$, meaning $`\phi`$ and $`\phi+1/2`$ in either order. Thus the net multiplier of $`\xi`$, including Z, is

```math
      i\{Z(\phi)-Z(\phi+1/2)\}
                 \{P_1'(\phi)-P_1'(\phi+1/2)\}+O(D).
```

Summing $`2i`$ from $`i=1`$ to $`\delta`$ gives $`m\delta`$, proving (12).

### 4. Recentered estimates without regularity of the gaps

Put $`\widehat\zeta_j=\zeta_j-tZ(\theta_j)`$. The translated summand of $`\mathcal T_k(P)`$ in (11) is exactly

```math
 \begin{split}
 &\zeta_j H_j+R_j(\zeta_j),\qquad R_j(0)=0,\\
 &R'_j(u)=m[P(s_j+kM+mu)-P(s_j+kM+u)]\\
 &\hspace{49mm}+\delta[P(s_j-\delta u)-P(s_j+u)].
 \end{split}                                                       \tag{13}
```

Indeed differentiate with respect to the gap displacement, keeping the starts fixed. Hence $`|R_j(u)|\le L_0m\delta u^2`$. Unlike integer spacing, here the two first derivatives of P in the linear part of $`R'_j`$ can be different at leading order. Taylor expansion gives

```math
 \begin{split}
 R'_j(u)&=D_1(\theta_j)u+O(|u|(D+|u|)),\\
 R_j(\zeta_j)&=R_j(\widehat\zeta_j)
            +tD_1(\theta_j) Z(\theta_j)(\zeta_j-tZ(\theta_j)/2)
            +O(t(D+t)^2).
 \end{split}                                                       \tag{14}
```

In $`Q_M P(s_j+\eta\zeta_j)`$ replace each offset $`iM`$ by $`iM d_j`$, where $`d_j=1+tA(\phi(z_j))`$. Call the new integral $`H^A_j`$. The sums of $`iQ_i`$ for the coefficients of Q on odd and even indices are $`m\delta,-m\delta`$, respectively. Indeed the positive odd endpoint contributes $`k\delta`$ and the negative odd terms sum to $`-\delta^2`$. It follows that

```math
          H_j=H^A_j-Mt A(\phi(z_j))D_1(\theta_j)+O(t(D+t)).
                                                                    \tag{15}
```

The estimates are local, uniform in $`\eta`$. For a spatial point write $`L[\theta],Z[\theta]`$ for the fields from (10). The mixed term in the clipped profile therefore satisfies

```math
 \begin{split}
 C\mathcal T_k(P)
   ={}&C\left\langle\sum_j
          \{\widehat\zeta_j H^A_j+R_j(\widehat\zeta_j)\}\right\rangle\\
    &+tE\big[-M(L Z_-)(\phi)\xi+
             L[\theta]\{Z[\theta]-MA(\phi)\}\zeta\big]\\
    &-t^2 E\!\left[\{L Z_-(Z_+-MA)\}(\phi)\right]+O(t^3).
 \end{split}                                                       \tag{16}
```

For clarity, first extract $`t Z H_j`$ using (12), then apply (15) to $`\widehat\zeta H_j`$. The other linear and constant terms follow from (14). In passing from marks to space, replace $`1/y`$ by $`1/M`$ and A by its spatial value in terms of order $`t(D+t)`$, costing $`O(t^3)`$ in mean. Only in the terms already multiplied by $`t^2`$ use (10) to average over the two phases. This gives the last line, where the expectation is of the entire product evaluated at $`\phi`$.

Here is the bound that permits discarding the first line against the residual charge. There is a constant $`d_*>0`$ with

```math
 \begin{split}
 &(M^3-CkQ_*/24){\cal X}_A+{\cal Y}_Z+
   C\left\langle\sum_j
          \{\widehat\zeta_j H^A_j+R_j(\widehat\zeta_j)\}\right\rangle\\
 &\hspace{40mm}\ge d_*({\cal X}_A+{\cal Y}_Z)-O(t^3).            \tag{17}
 \end{split}
```

We supply the details since $`M=1/2`$ allows considerably less slack than $`M\ge1`$.

For $`y_j<3M/4`$ use $`|H^A_j|\le .18(k-1)`$ and
$`|\widehat\zeta_j|\ge M-y_j-O(t)`$. By [R, (24)] throughout $`0\le y\le3M/4`$,

```math
           C\{L_0m\delta+.18(k-1)/(M-y)\}<y+2M .
```

The strict uniform margin pays these cells. For the other cells the square norm in expected marks satisfies

```math
 \left\langle\sum_{y_j\ge3M/4}|H^A_j|^2\right\rangle^{1/2}
        \le (.9+O(t))\,A_k\,{\cal X}_A^{1/2}+O(t^2),
                     \qquad A_k=M(k^2-1)/2 .                       \tag{18}
```

To verify this, for each $`\eta`$ the starts $`s_j+\eta\zeta_j`$ are separated by at least $`3M/4`$: they interpolate the two lists $`z_j,z_{j+1}-M`$ up to a common shift, each list separated on the retained indices. Pair each interior index of Q to the endpoint of the same parity. As $`2M`$ is integral, one obtains $`A_k`$ differences of step $`d_j`$, by telescoping each pair. For a fixed step number within a fixed pair the resulting test locations have separation at least $`3/8-O(t)`$, since we have added a common constant up to $`O(t)`$.

On such a step $`[s,s+d_j]`$ use

```math
           |P(s+d_j)-P(s)|\le L_0\max_x\min\{|x-d_j|,.3\}
```

over root gaps meeting the step. The cap follows from the range of P. With one intervening knot compare endpoint distances; with none both points are within $`x-d_j`$ of an outer end. With two or more, a whole intervening root gap x leaves distances at most $`d_j-x`$ to a knot on both sides. In the maximum one may replace $`x-d_j`$ by $`\xi-tA`$ at the root start at cost $`O(tD)`$. A root gap x can be counted by at most $`1+(x+1+O(t))/(3/8-O(t))`$ such steps. The ratio

```math
        \frac{1+8(x+1)/3}{x+2}
                      \min\{1,.09/(x-1)^2\}
```

is at most $`9/4`$ by [R, (19)] (its maximum occurs at 1.3). Thus, with x in the common gap bounds, the count divided by $`x+2`$ and multiplied by the corresponding cap factor with $`\xi-tA`$ in the denominator is at most $`9/4+O(t)`$, extending the cap by one at zero. Each step has norm at most $`(1.5+O(t))L_0{\cal X}_A^{1/2}+O(t^2)`$. Summing the norms and integrating in $`\eta`$ gives (18).

Cauchy–Schwarz now proves (17), because [R, (25)] gives

```math
    (.9 C A_k)^2<
         4(M^3-CkQ_*/24)(11M/4-C L_0 m\delta)
```

with both factors positive. In this bound the second factor uses the unweighted marked sum of $`\widehat\zeta^2`$ on the retained cells, equivalent there to its weighted version by the gap bounds. In the tight case $`k=3,M=1/2`$ the two sides are below .233 and above .244 respectively, by $`C\le.268,\ C Q_*\le.536`$. The error $`O(t^2)`$ in (18) multiplies a norm $`O(t)`$. This completes (17).

### 5. Lower estimate and construction

We now specialize to (7). Let

```math
         h=2K v-2K_0\tau,\qquad v_t=M\phi'/t.
```

Then $`\overline h=0`$. In (9) subtract $`M^3{\cal X}_A+{\cal Y}_Z`$, converting the difference of charges to spatial means as in (16). The replacements of the factors $`(x+2)/x,(y+2M)/y`$ by 3 in differences of squares cost $`O(t^3)`$; using $`l=M+O(t)`$ in outer coefficients also costs $`O(t^3)`$. For the $`t^2`$ term use (10). The resulting linear coefficients of $`t\xi,t\zeta`$, **including** those in (16), are respectively

```math
   6M^3A-M LZ_-=-Mh,\qquad
           6(Z-\tau)+L(Z-MA)=h .
```

Indeed $`Z_+-MA=v,\ 6Z_-+Lv=0`$; the second coefficient is independent of which of the two phases is seen. The term of order $`t^2`$, apart from W, has coefficient

```math
      3\tau^2-3M^3A^2-3Z_+^2-3Z_-^2-LZ_-v=K_0\tau^2-Kv^2 .
```

Since $`\zeta-M\xi=M\phi'+O(D^2)`$, applying (11), (16), the clipping bound and (17) yields the lower estimate for the normalized excess

```math
 t^2 E[W+K_0\tau^2-Kv^2+h v_t]
                     +d_*({\cal X}_A+{\cal Y}_Z)-O(t^3).           \tag{19}
```

All products here are evaluated at the spatial phase. A periodic primitive of h exists; applying stationarity to it gives $`E[h v_t]=0`$. By (4),(7),

```math
                   W-z-Kv^2\ge0.
```

This proves the lower bound on cost giving the upper bound on G in (5).

For recovery choose a phase flow $`\psi'=tv(\psi)/M`$ on the circle of period one. In lock take any minimum and its half-translate with equal probabilities; for $`W\equiv0,\tau=0`$ one can just use the independent optimum. Outside lock take the stationary probability proportional to $`d\psi/|v|`$, which is invariant by the time parametrization. In both cases $`W-z-Kv^2=0`$ on the trajectory. Generate smooth lifts $`F_i^*`$ satisfying

```math
  (F_0^*)'-M(F_1^*)'=\psi',\qquad
        (F_0^*)'+(F_1^*)'=1+1/l.
```

At the origin take $`F_1^*`$ independently uniform modulo two and set $`F_0^*=\psi+M F_1^*+\delta M`$ modulo one there. These choices give stationary grids of integer crossings: translating the origin follows the invariant flow and shifts the uniform variable by a function of that flow; $`2M`$ is integral. Both derivatives are positive for small t, and

```math
      (F_0^*)'=1-tA+O(t^2),\qquad
      (F_1^*)'=1/M-tZ_+/M^2+O(t^2).
```

The curves differ from the linear interpolation of their knot values by $`O(t^2)`$ since the derivatives vary by $`O(t^2)`$ locally.

Make one further change. For each preliminary leaf knot $`z_j^*`$, move it to

```math
             z_j=z_j^*-\tfrac t2 Z_-(F_0^*(z_j^*)-\delta M).
                                                                    \tag{20}
```

Adjacent arguments differ by $`1/2+O(t)`$ modulo one, so the gap increment is $`tZ_-`$ at its preliminary start up to $`O(t^2)`$. The change is equivariant, preserves strict order, and preserves intensities because the displacements are bounded. The sum of the preliminary intensities is exactly $`1+1/l`$ by the lift equation. The observed phase modulo one half now differs from $`\psi`$ by $`O(t)`$, since the leaf lift has moved by at most this much. The root and leaf gaps thus satisfy (8) with uniform $`O(t^2)`$ errors, and $`E[W-z-Kv^2]=O(t)`$.

There is no clipping and all the leaf gaps exceed $`3M/4`$ here. The marked residual in the first line of (16) is $`O(t^4)`$ in absolute value by (13),(18), since both $`{\cal X}_A,{\cal Y}_Z=O(t^4)`$. Thus (19) is attained to order $`O(t^3)`$, proving (5). For strict positivity, at $`z=-K_0\tau^2`$ the left side of (4), if defined, is at most $`\sqrt{\overline K K_0}|\tau|<K_0|\tau|`$ for nonzero $`\tau`$ by Cauchy–Schwarz. If undefined then $`W_*<-K_0\tau^2`$ already. This also covers lock since $`z=W_*`$ in lock requires the left side at $`W_*`$ at least $`K_0|\tau|`$. For $`\tau=0`$ a nonconstant W has negative minimum. The stated coefficient at $`\sigma=0`$ follows by substitution.

### 6. Phases and the shifted minimum

For the near-minimizers of Theorem 3, (19) gives $`{\cal X}_A+{\cal Y}_Z=o(t^2)`$ and $`E[W-z-Kv^2]=o(1)`$. This implies (8) by bounded gaps and local phase variation. Consequently

```math
               v_t=v(\phi)+Z_-[\theta]+o_{L^2}(1).
```

For the error here one uses the actual gaps in $`F_i'`$. The quadratic terms in $`\xi,\zeta`$, divided by t, vanish in square norm: each deviation is bounded and equals a uniformly $`O(t)`$ field up to $`o(t)`$ in square norm. For any Lipschitz half-period g, (10) applied to $`gZ_-`$ gives $`E[g(\phi) Z_-[\theta]]=O(t)`$ after replacing the phase by its value at the leaf start. Approximate continuous tests uniformly to obtain the weak assertion. Also $`E[Z_-[\theta]^2]=E[Z_-^2(\phi)]+O(t)`$.

If $`\mu`$ is any weak limit of the phase law, stationarity applied to periodic primitives gives that $`v\mu`$ is a constant multiple of Lebesgue measure on the half-circle. Outside lock this gives the claimed density and $`Z_-`$ has strictly positive limiting second moment by (3),(7). In strict lock $`W-z-Kv^2`$ vanishes only at the minimum; on the boundary of lock $`1/|v|`$ is nonintegrable at the minimum by Lipschitz continuity and $`v=0`$ there. Hence in both cases only the mass at the minimum is possible. This proves Theorem 3.

Suppose now $`a\ne1/2`$. The solution z depends continuously on $`\sigma,\tau`$ by (4) and its locked continuation, so (5) on $`\tau^2+|\sigma|=1`$ proves comparability in Corollary 2. The gain itself is continuous by uniform finite approximation from [P] and compactness of the finite grid simplices. Comparing to zero offset it suffices to minimize over $`d=sr^2`$ with bounded s. With $`t=|r|,\ |\tau|=1`$ we need to maximize $`z=z(s)`$ for $`\sigma=s`$. The unlocked interval contains zero; its endpoints are finite on both sides because $`\tau_c`$ grows as a strictly positive constant times $`\sqrt{|s|}`$ on each side. Off that interval z is piecewise linear with positive slope on the left and negative slope on the right.

In the interior put $`D_s=sCV-z(s)`$. Differentiating (4) twice gives

```math
 z'=\frac{\overline{CV\sqrt{K/D_s}}}{\overline{\sqrt{K/D_s}}},\qquad
 z''=-\frac{\overline{\sqrt K(CV-z')^2/D_s^{3/2}}}
                        {2\,\overline{\sqrt{K/D_s}}}<0.
```

At either endpoint the weights $`\sqrt{K/D_s}`$, normalized to mass one, concentrate at the limiting minimum of $`sCV`$. Indeed the mass diverges there by quadratic contact, and stays bounded on the complement of any fixed neighborhood. Thus the limiting derivatives from the interior agree with the nonzero outer slopes. At zero $`z'`$ has the sign of $`\overline{V\sqrt K}`$. By reflection we can compute the covariance on $`[0,1/4]`$; there $`\sqrt K`$ is nonincreasing and not constant, and V has derivative of strict sign in the open quarter interval, with sign given by $`2a-1`$. The covariance has sign $`1-2a`$, by averaging products of two differences. This proves the uniqueness and sign assertions. Strict curvature at the maximum and the uniform $`O(|r|)`$ error in the scaled gain give $`s=s_*+O(\sqrt{|r|})`$ for any minimizer. This is (6). $`\square`$
