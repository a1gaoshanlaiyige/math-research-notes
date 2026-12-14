# Three cutoffs for a sharp martingale central limit bound
## Interval probabilities, Kolmogorov distance and point masses under a terminal variance constraint

*Research draft. No external review, formalization or priority claim. All estimates used in the argument are proved below.*

> **导读**　每步最多走一个单位，下一步的条件均值永远是零。允许根据历史选择步幅和偏度，限制所有步的条件方差之和。最多能把多少概率挪进指定区间？本文给出一个误差为常数除以根号方差的公式。它有两项：末段可以命中便停，早段可以调整偏度。偏度项里有个对数，上端由已经保证的方差、可省出来的步数、目标宽度的平方三者取小；下端是允许的方差波动。目标退化成单点，对数就整个消失。

### 1. Statement

Let $`m`$ be an integer, $`1\le a\le b\le m`$ real. Write $`\mathcal C(m;a,b)`$ for the class of real martingale differences on arbitrary filtered probability spaces satisfying, almost surely,

```math
 |X_i|\le1,\quad \mathbb E_{i-1}X_i=0,\quad
 v_i=\mathbb E_{i-1}X_i^2,\qquad
                 a\le A_m\le b,\quad A_i=\sum_{j\le i}v_j .       \tag{1}
```

Here $`\mathbb E_{i-1}`$ uses the filtration at time $`i-1`$, and $`S_i=\sum_{j\le i}X_j`$, with $`S_0=A_0=0`$. Zero steps are allowed. Let $`Z,Z'`$ be independent standard normals, with density $`\varphi`$ and distribution function $`\Phi`$. Put

```math
      L=b-a,\qquad H=m-a,\qquad \kappa=2\varphi(1)/3 .
```

All logarithms are natural; write $`\log^+ t=\max(0,\log t)`$.

**Theorem 1.** For every closed nonempty interval $`[x,y]`$ of width $`w=y-x`$, including a singleton or a half-line,

```math
\begin{aligned}
 \sup_{\mathcal C(m;a,b)}\Pr\{x\le S_m\le y\}
 &=\Pr\{x-\sqrt L|Z'|\le\sqrt a Z\le y+\sqrt L|Z'|\}\\
 &\quad+\frac{\kappa}{\sqrt a}
     \left[\varphi(x/\sqrt a)+\varphi(y/\sqrt a)\right]
        \log^+\frac{1+\min(a,H,w^2)}{1+L}
       +O(a^{-1/2}).                                             \tag{2}
\end{aligned}
```

The constant is absolute, simultaneously in all five parameters. Take $`\varphi(\pm\infty)=0`$ for an infinite endpoint.

**Corollary 2.** In the same class, uniformly,

```math
\begin{aligned}
 \sup_{\mathcal C(m;a,b)}\sup_{z\in\mathbb R}
        |\Pr\{S_m\le z\}-\Phi(z/\sqrt b)|
   &=\frac1\pi\arctan\sqrt{L/a}
     +\frac{\kappa\varphi(0)}{\sqrt a}
            \log^+\frac{1+\min(a,H)}{1+L}
     +O(a^{-1/2}),\\
 \sup_{\mathcal C(m;a,b)}\sup_{z\in\mathbb R}\Pr\{S_m=z\}
   &=\frac2\pi\arctan\sqrt{L/a}+O(a^{-1/2}).                       \tag{3}
\end{aligned}
```

The comparison variance in the first line is **the prescribed upper bound** $`b`$, not the actual variance when the clock is random.

Indeed for a right half-line the Gaussian term in (2) is the upper tail at $`x`$ of $`\sqrt a Z+\sqrt L |Z'|`$. This variable has density

```math
       2 b^{-1/2}\varphi(x/\sqrt b)\Phi(x\sqrt{L/(ab)}),
```

by conditioning $`\sqrt a Z+\sqrt L Z'`$ on $`Z'\ge0`$. Its excess upper tail over the centered normal of variance b is maximal at zero, and there equals $`\arctan\sqrt{L/a}/\pi`$ by angular measure. The logarithmic term is also maximal at zero. Use reflection for left half-lines, and bound any open upper tail by the corresponding closed one. For singleton targets the Gaussian term is also maximal at zero by conditioning on $`|Z'|`$, and angular measure gives the second line.

With $`a=b`$, (3) reads

```math
 \frac{\kappa\varphi(0)}{\sqrt a}\log(1+\min(a,m-a))+O(a^{-1/2}).
```

In particular, $`\lfloor a^\theta\rfloor`$ spare steps at integral variance a give fraction $`\theta`$ of the full logarithmic coefficient for $`0<\theta<1`$. With plenty of spare steps, $`L`$ of order $`\log^2 a`$ makes both contributions in (3) comparable. Multiplying all increments by a common constant simply rescales (1) and the target interval.

The logarithmic **order** in the bounded martingale CLT is classical; see [Bolthausen](https://doi.org/10.1214/aop/1176993776), stated with discussion in [Mourrat, Theorem 1.3 and Corollary 1.4](https://arxiv.org/pdf/1103.5050#page=3). For a different local control problem with a variance restriction at **every** step see [Armstrong and Zeitouni, (1.1)–(1.2)](https://arxiv.org/pdf/1402.2402#page=2). Here the restriction is global. The proof adapts the fixed-step smoothing argument of *Buying a third-order gain with feedback* but needs neither a channel nor a result from that paper. In particular the variance allocation in (1) need not be deterministic.

### 2. Local estimates on the variance clock

First suppose $`A_m=a`$ exactly. In this section arbitrary totals $`a\ge0`$ and arbitrary finite lengths are allowed. For $`0\le t<a`$ let

```math
   i(t)=\min\{i:A_i>t\},\qquad R_t=S_{i(t)-1}.
```

For each i the event $`i(t)=i`$ is known at time $`i-1`$. Zero-variance slots cause no problem. Stopping just before $`i(t)`$ and inserting a fresh symmetric sign times $`\sqrt{t-A_{i(t)-1}}`$ at that slot, followed by zeros, completes $`R_t`$ to a martingale sum with total predictable variance exactly t at distance at most one from $`R_t`$. This uses predictability and an independent sign, **not conditioning on the final schedule**.

Let $`G_t`$ be the Gaussian density of variance t or a variable of that law in an expectation, with $`G_0`$ a point mass. We will use

```math
        \sup_z\Pr\{S_m\in[z,z+1]\}\le C/\sqrt{1+a}.               \tag{4}
```

Also, for every bounded continuous integrable g of bounded variation whose distributional second derivative is a finite signed measure, uniformly in $`s\ge1,\ z\in\mathbb R`$,

```math
   \left|\mathbb E g((S_m-z)/s)-\mathbb E g((G_a-z)/s)\right|
                           \le C_g/\sqrt{1+a}.                    \tag{5}
```

Both estimates apply to $`R_t`$ with a replaced by t: for (4) enlarge the interval by one on each side; for (5) use (4) and integrate the variation of the test over the displacement of length at most one.

Here are details of the proof. Write $`c_t(h)`$ for the supremum of masses of closed intervals of length h for all sums of exact total t. For $`h\ge1`$, dividing the line into intervals of length h gives

```math
 \mathbb E\sup_{|u|\le D}|f(R_t+u)|
   \le C(1+D/h)c_t(h)
                  \big(h^{-1}\|f\|_1+\|f'\|_1\big) .              \tag{6}
```

Indeed the probability of each interval for $`R_t`$ is at most $`3c_t(h)`$ by completion. The supremum of an absolutely continuous f on each interval is bounded by the integral there of $`|f|/h+|f'|`$, and each interval is charged only $`O(1+D/h)`$ times.

For any bounded Borel F write $`F_r=F*G_r`$. With $`T\ge1`$, telescope

```math
   \mathbb E F_T(S_m)-F_{T+a}(0)
   =\sum_i\mathbb E\big[
        F_{r_i}(S_{i-1}+X_i)-F_{r_i}(S_{i-1}+\sqrt{v_i}Z)\big],
                  \qquad r_i=T+a-A_i,                           \tag{7}
```

using an independent normal in the second term. Expand to order $`j-1`$, where $`j=3`$ or 4, so that terms through order two cancel. For $`j=4`$ keep the cubic term. The sum of absolute remainder bounds is at most a constant times

```math
 \int_0^a\min\left\{
       \sup_{q\in I_r}\|F_q^{(j)}\|_\infty,\;
       c_t(h)\sup_{q\in I_r}\left(h^{-1}\|F_q^{(j)}\|_1+
                                  \|F_q^{(j+1)}\|_1\right)
                    \right\}\,dt,\quad
  r=T+a-t,\quad I_r=[\max(1/2,r/4),r].                              \tag{8}
```

Here and below an integral involving $`c_t(h)`$ is understood with any measurable majorant in its place. In the Taylor remainder take conditional expectations, using $`\mathbb E_{i-1}|X_i|^j\le v_i`$ and $`v_i^{j/2}\le v_i`$ for the normal part. Spread this factor $`v_i`$ over $`[A_{i-1},A_i)`$ with unit density. At fixed t the prior state is $`R_t`$, and in the derivative bound one can take the supremum over $`q\in J_r=[\max(T,r-1),r]`$ and over shifts of size at most $`1+|Z|`$, paying a factor $`1+|Z|^j`$. To apply (6) with the time supremum inside the expectation, use

```math
 \sup_{q\in J_r}|F_q^{(j)}(u)|
  \le |F_r^{(j)}(u)|+\tfrac12\int_{J_r}|F_q^{(j+2)}(u)|\,dq.
```

For $`q\in J_r`$, we have $`q/2\in I_r`$, and $`F_q^{(j+2)}=F_{q/2}^{(j)}*G_{q/2}''`$, with $`\|G_{q/2}''\|_1\ll1`$; the same applies with j increased by one. Thus (6) suffices since $`|J_r|\le1`$. Gaussian absolute moments absorb the remaining factors in Z.

For (4) set $`F={\bf1}_{[z,z+h]},\ T=h^2`$. On the interval $`F_T\ge c>0`$. With $`r=h^2+a-t`$ the three norms for $`j=3`$ in (8), before the multiplier $`h^{-1}`$, are $`O(h r^{-2}),O(h r^{-3/2}),O(h r^{-2})`$. For $`U<\infty`$ put

```math
     D_U=\sup_{0\le t\le U}\sqrt{1+t}\ c_t(h)/h <\infty.
```

For $`h^2\le a\le U`$ use the first bound in (8) on $`0\le t\le a/2`$ and the second on the rest, to get

```math
  c_a(h)\le C\left(\frac h{\sqrt a}+\frac h a+
       \frac{D_U h}{\sqrt a}
                     \int_{h^2}^\infty r^{-3/2}\,dr\right).
```

For $`a<h^2`$ use $`c_a(h)\le1`$. Hence $`D_U\le C'(1+D_U/h)`$, uniformly. Taking h a sufficiently large absolute constant proves (4).

For (5) put $`F(u)=g((u-z)/s),\ h=T=1`$. In the first half (8) costs $`O_g((1+a)^{-1/2})`$ by $`\|F_q^{(3)}\|_\infty\ll_g q^{-3/2}`$. For the second half use (4) and, for $`j=3,4`$,

```math
          \|F_q^{(j)}\|_1\ll_g
               \min(s q^{-j/2},s^{-1}q^{-(j-2)/2}).
```

The second bound puts two derivatives on F. Integration over $`r\ge1`$, split at $`s^2`$, costs a bounded constant before the factor in (4). Finally remove the unit Gaussian smoothing. A shift of size D costs at most $`C(1+D)\operatorname{Var}_{\rm tot}(g)/\sqrt{1+a}`$ in expectation by integrating the variation measure and using (4). The same applies to the Gaussian side. This proves (5).

### 3. Skewness and the price of extra slots

Continue for now with exact variance a. Define, for $`D\ge0`$,

```math
        f_D(u)=\Pr\{u+\sqrt D |Z|\ge0\}.
```

Thus $`f_0(u)={\bf1}_{u\ge0}`$, and for positive D we get $`2\Phi(u/\sqrt D)`$ on the negative side and one on the nonnegative side. For a target interval write

```math
              F(u)= f_D(u-x)+ f_D(y-u)-1,                          \tag{9}
```

taking a term identically one at an infinite boundary. We prove the following estimate for every $`D\ge0`$, unrestricted by m:

```math
\begin{aligned}
 \sup_{\mathcal C(m;a,a)}\mathbb E F(S_m)
  =\mathbb E F(G_a)
   &+\frac{\kappa}{\sqrt a}
       \big[\varphi(x/\sqrt a)+\varphi(y/\sqrt a)\big]
         \log^+\frac{1+\min(a,H,w^2)}{1+D}
   +O(a^{-1/2}).                                                  \tag{10}
\end{aligned}
```

Let $`\lambda_i=\mathbb E_{i-1} X_i^3/v_i`$ for $`v_i>0`$, zero otherwise, and $`\lambda(t)=\lambda_{i(t)}`$. Then

```math
        |\lambda_i|\le1-v_i,\qquad
        \int_0^a|\lambda(t)|\,dt\le
                   \sum_i v_i(1-v_i)\le H.                       \tag{11}
```

The two inequalities for the conditional third moment follow by expanding $`(1-X_i)(X_i+v_i)^2\ge0`$ and reflecting. Both extremes are realized at each $`v_i\in(0,1]`$ by the centered two-point law on $`\{1,-v_i\}`$ or its reflection.

Use (7) with $`T=1`$, retain the cubic, and remove the unit smoothing by (4) as F has total variation at most two. This gives

```math
 \mathbb E F(S_m)=\mathbb E F(G_a)+
       \frac16\int_0^a\mathbb E\big[\lambda(t) F_r^{(3)}(R_t)\big]\,dt
               + O(a^{-1/2}),\qquad r=1+a-t.                      \tag{12}
```

Indeed the fourth-order remainder costs $`O(1/a)`$ on the first half by the supremum norm and $`O(1/\sqrt a)`$ on the second by (8) and (4), since
$`\|F_q^{(j)}\|_1\ll q^{-(j-1)/2}`$ by total variation. In spreading the cubic over $`[A_{i-1},A_i)`$, replacing $`r_i`$ by r costs at most the same order by the argument of (8) with the fifth derivative, using $`\partial_q F_q^{(3)}=F_q^{(5)}/2`$. The value at time t of $`\lambda(t)`$ need not be independent of $`R_t`$.

All terms with $`t<a/2`$ in the integral itself are $`O(1/\sqrt a)`$ in total by the $`O(r^{-3/2})`$ supremum bound. In the remainder $`t\ge a/2`$; hence by (4),(6) we may estimate the expectation of the absolute value of any deterministic smooth test at $`R_t`$ by

```math
                  C a^{-1/2}(\|g\|_1+\|g'\|_1).                  \tag{13}
```

First suppose $`D\ge1`$ and $`r\le D`$. The distributional second derivative of F has total variation $`O(D^{-1/2})`$. Thus $`\|F_r^{(3)}\|_1+\|F_r^{(4)}\|_1\ll D^{-1/2}r^{-1/2}`$. Its r-integral up to D is bounded. On $`r\ge\max(1,D)`$ replace the two $`f_D`$'s by $`f_0`$'s in the cubic. This costs $`O(a^{-1/2})`$ by (13): the two integral norms of the derivative differences are bounded by $`C\sqrt D r^{-3/2}`$, by integrating translations of derivative kernels with one more derivative. We are left with

```math
 B_r(u)=r^{-3/2}\left[
 h\left(\frac{u-x}{\sqrt r}\right)-
 h\left(\frac{u-y}{\sqrt r}\right)\right],\qquad
                   h(z)=(z^2-1)\varphi(z).                      \tag{14}
```

Omit terms at infinite endpoints. When w is finite, the norms in (13) for $`B_r`$ are at most $`C w r^{-3/2}`$ by one more translation. Thus we may omit $`r>w^2`$ at the same total cost. This is the width cutoff.

**The slot cutoff.** Even a decision to spend all the spare slots on paths presently close to the target cannot retain a logarithm from $`r>1+H`$. For a single finite endpoint z and $`R\le r\le2R,\ R\ge1`$, let $`\mathcal F(t)`$ be the stopped sigma-field at $`i(t)-1`$. Then

```math
 \left|h\left(\frac{R_t-z}{\sqrt r}\right)\right|
 \le C\ \mathbb E\left[
       \exp\left(-c\frac{(S_m-z)^2}{R}\right)\ \middle|\ \mathcal F(t)\right].
                                                                    \tag{15}
```

Indeed the conditional second moment of $`S_m-R_t`$ is $`a-A_{i(t)-1}\le r`$ by orthogonality and the **exact** terminal clock. Hence conditionally with probability at least $`1/2`$, the displacement is at most $`2\sqrt R`$, which proves (15) with small c. Since $`\lambda(t)`$ is $`\mathcal F(t)`$-measurable, the absolute contribution of the band to (12) for this endpoint is at most

```math
 C R^{-3/2}\mathbb E\left[
 e^{-c(S_m-z)^2/R}\int_0^a|\lambda(t)|\,dt\right]
              \ll \frac{H}{R\sqrt a}
```

by (11) and (4). Sum on dyadic bands starting at $`1+H`$.

### 4. Summation and an attaining schedule

For an upper bound it now suffices to integrate $`\mathbb E|B_r(R_t)|`$ over

```math
 \max(1,D)\le r\le\min(1+a/2,1+H,w^2).
```

Using the sum of the two absolute endpoint contributions instead of the absolute value of their signed difference is accurate here up to $`O(a^{-1/2})`$ in the integral. Indeed for finite w at least one distance from the endpoints is $`\ge w/2`$, so the smaller contribution before the factor $`r^{-3/2}`$ is bounded by

```math
       C e^{-c w^2/r}
       \left(e^{-c(R_t-x)^2/r}+e^{-c(R_t-y)^2/r}\right).
```

By (4) its expectation is $`O(e^{-c w^2/r}\sqrt{r/a})`$; integrate with $`r^{-3/2}`$ up to $`w^2`$.

For each fixed finite endpoint z, uniformly in z, (5) with $`g=|h|`$ gives

```math
 \mathbb E\left|h\left((R_t-z)/\sqrt r\right)\right|
    =\sqrt{r/a}\,\varphi(z/\sqrt a)\int |h|
                       +O(r/a+1/\sqrt a).                        \tag{16}
```

Here $`g''`$ is a finite measure, with only two possible atoms. The Gaussian approximation in (16) uses the weight $`\sqrt{r/t}\,\varphi((z+\sqrt r\,u)/\sqrt t)`$ and $`|t-a|\le r,\ t\ge a/2`$. Boundedness of $`\varphi,\varphi'`$ and $`z\varphi'(z)`$, and the finite first absolute moment of $`|h|`$, give the error $`O(r/a)`$. Integration of the errors against $`r^{-3/2}`$ costs $`O(a^{-1/2})`$. Since $`\int |h|=4\varphi(1)`$ by differentiating $`-z\varphi(z)`$, the remaining integral of $`1/r`$ gives the right side of (10). Replacing limits by $`1+D`$ and $`1+\min(a,H,w^2)`$ in the positive-part logarithm changes it by at most an absolute constant, including $`w^2<1`$.

For the lower bound take $`U=\min(a,H,w^2)`$. If $`U<32`$, symmetric independent steps of total variance a suffice by (12). Otherwise let $`K=\lfloor U/8\rfloor`$, and spend the last K units of variance in exactly $`2K`$ steps with deterministic variances

```math
             v(j)=\frac{2j-1}{4K},\qquad j=1,\ldots,2K ,
```

counted **backwards** from the end. Their sum is K. In the preceding slots spend $`a-K`$ by symmetric signs of variance one plus at most one fractional-variance sign and zeros. This fits since $`\lceil a-K\rceil+2K=\lceil a\rceil+K\le m`$. At each of the final steps choose the two-point law or its reflection in (11) so that $`\lambda_i F_{r_i}^{(3)}(S_{i-1})=(1-v_i)|F_{r_i}^{(3)}(S_{i-1})|`$. The unspread cubic is therefore nonnegative. Spreading the absolute value changes it by at most the error already proved for (12). On the last K units $`v_{i(t)}\le C\sqrt{r/K}`$ because the variance of the last j steps is $`j^2/(4K)`$. Replacing $`1-v_{i(t)}`$ by one on those units costs at most

```math
           \frac{C}{\sqrt a}\int_1^{1+K}\sqrt{r/K}\,\frac{dr}{r}
                                      \ll a^{-1/2}
```

by (13) and total variation. Use $`r\ge\max(1,D)`$ there and repeat the evaluation (14)–(16). Since $`1+K`$ is comparable to $`1+U`$, the lower bound in (10) follows. The construction uses deterministic variances and chooses only the sign of the skewness adaptively.

### 5. A discrete hitting estimate with integrable error

At position $`u<0`$, suppose the **upper** bound on remaining predictable variance is D, with no lower bound. There is an absolute C such that the probability of hitting $`[0,\infty)`$ is at most

```math
         f_D(u)+\frac{C}{\sqrt{1+D}}
                 \left(1+\frac{u^2}{1+D}\right)^{-2}.             \tag{17}
```

Conversely, for integral D the symmetric walk of D unit steps, stopped on a hit, gives at least $`f_D(u)`$ minus the same error. Both claims refer to finite horizons. In the first claim any finite number of steps is allowed. The estimates also work conditionally after a stopping time.

Here is a barrier proof. For $`z\ge-1/2`$ choose

```math
      W(z)=(1+z^2)^{-2}+A(1+z)\varphi(z)
```

with A a large absolute constant. Then $`W>0`$ there and on $`z\ge0`$

```math
 W''+zW'+W=
      \frac{-3+18z^2-3z^4}{(1+z^2)^4}-Az\varphi(z)
                           \le -c(1+z^2)^{-2}.                    \tag{18}
```

The rational function alone works near zero and infinity, and the second term works on the intervening compact set. On $`z\ge-1/2`$ its derivatives satisfy $`|W^{(j)}(z)|\le C_j(1+|z|)^{-4-j}`$ for fixed j.

For remaining budget d, set $`s=d+T,\ z=-u/\sqrt s`$, and use

```math
        U_\pm(d,u)=2\Phi(-z)\ \pm\ K s^{-1/2} W(z).
```

Take T a sufficiently large absolute constant, then K sufficiently large. On $`u<0`$, the heat operator $`\partial_d-\tfrac12\partial_u^2`$ kills the first term; on the second it gives $`\mp (K/2)s^{-3/2}(W''+zW'+W)`$. For a centered step X of size at most one and variance $`v\le d`$, Taylor's formula gives

```math
 \mathbb E U_\pm(d-v,u+X)-U_\pm(d,u)
     =-v(\partial_d-\tfrac12\partial_u^2)U_\pm(d,u)
       + O\big(v s^{-3/2}(1+K/\sqrt s)(1+z^2)^{-2}\big).           \tag{19}
```

In fact the remainder is bounded by a constant times v times the suprema of the third space, mixed time-space and second time derivatives on the unit displacement, since $`\mathbb E|X|^3\le v`$ and $`v^2\le v`$. There $`s'\asymp s,\ z'\ge-1/2,\ 1+|z'|\asymp 1+|z|`$ when $`T\ge4`$; the derivative bounds follow by the chain rule. Constants do not depend on K or T. By (18) the upper sign gives a supermartingale up to the first hit, and the lower sign a submartingale, after increasing T and then K.

At a hit $`0\le u\le1`$, $`U_+\ge1`$ and $`U_-\le1`$ for large K by a positive lower bound for W on $`[-1/2,0]`$. Off the target $`U_+\ge0`$, and $`U_-(0,u)\le0`$ for $`u<0`$ by taking $`K\ge\sqrt T\sup_{z\ge0}2\Phi(-z)/W(z)`$. Thus the supermartingale bounds the hit probability from above even with unused budget. For the stopped symmetric walk the submartingale gives the lower bound since on failure it uses exactly D. Finally $`U_\pm(D,u)`$ differ from $`f_D(u)`$ by at most the error in (17). For $`D\ge T`$ use the time derivative of $`2\Phi(u/\sqrt D)`$; for $`0\le D<T`$ use Gaussian decay, recalling T is fixed. This proves (17), including overshoots.

### 6. Putting the clocks together

For a sum Y satisfying the unit interval bound (4) with parameter a, the expected error term in (17) at $`u=Y-z`$ is $`O(a^{-1/2})`$, uniformly in D and z. Indeed the sum over unit intervals of its suprema is bounded. This remains true for bounded shifts of Y, even shifts chosen from the path. Also, for $`|D-D'|\le3`$ and displacements of size at most two, replacing $`f_D(Y-z)`$ by $`f_{D'}(Y-z+\text{displacement})`$ changes the expectation by $`O(a^{-1/2})`$. The displacement assertion uses bounded variation. For the change in D, the difference has bounded variation and $`L^1`$ norm $`\mathbb E|Z|\cdot|\sqrt D-\sqrt{D'}|`$, so the same unit partition works. All assertions hold with $`Y-z`$ replaced by $`z-Y`$.

For an arbitrary process (1), stop **just before** the first step with $`A_i\ge a`$, at time $`\tau=i-1`$. This is a stopping time; $`a-1\le A_\tau<a`$. As in §2, a fresh fractional-variance sign at the next slot followed by zeros gives an exact-a process of length m with terminal value Y satisfying $`|Y-S_\tau|\le1`$. Thus $`S_\tau`$ also satisfies (4) with at most a constant change. In the original process, if $`S_\tau<x`$, success requires hitting or passing x; if $`S_\tau>y`$, it requires hitting or passing y from above. The remaining variance is at most $`L+1`$. By (17) in the relevant direction and the preceding paragraph, the success probability is therefore at most

```math
                 \mathbb E F(Y)+O(a^{-1/2}),\qquad D=L
```

with F from (9); it is identically one on the interval before shifting the position. This and (10) give the upper bound in (2). The artificial sign is used only for the comparison; it is not an extra observation for the controller.

For the reverse bound reserve $`l=\lfloor L\rfloor`$ slots and take an exact-a process of length $`m-l`$ as in the lower bound of (10), with $`D=L`$. Its new slot allowance $`H-l`$ changes the positive-part logarithm by at most $`\log 2`$. Indeed, if $`U=\min(a,H,w^2)\le 2L`$ the original logarithm is at most $`\log 2`$; otherwise the new minimum is at least $`U/2`$.

If the resulting point is already in the interval, freeze. Otherwise choose the nearer endpoint z. When $`l\ge1`$, spend the first reserved slot aligning to $`z+\mathbb Z`$: from position Y let $`p\in[0,1)`$ be the fractional part of $`z-Y`$, and add p with probability $`1-p`$, or $`p-1`$ with probability p. This step has mean zero and variance at most $`1/4`$; it cannot cross z without hitting it. From there use the remaining $`l-1`$ symmetric unit steps stopped on hitting z. First passage to the relevant half-line now hits the endpoint **exactly**, even for $`w=0`$. The total variance is in $`[a,a+l]`$. By (17) and the same unit-interval estimates the success probability is at least $`\mathbb E F(Y)-O(a^{-1/2})`$. If $`l=0`$, do nothing, using the change from D to zero. This proves the lower bound and completes (2). $`\square`$

The comparison is for closed intervals; in particular the point-mass conclusion does not follow from silently treating strict and weak inequalities as interchangeable. The uniform error resolves both displayed terms of (3) when each is large compared to $`a^{-1/2}`$. At the residual scale itself it does not specify a lattice correction or a sharp constant.
