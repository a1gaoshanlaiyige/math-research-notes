# Fixed score bins in a rare feedback event
## A high-resolution constant with linked thresholds

*Research draft. Not externally reviewed or formally verified. The stochastic input is [C]; we derive the finite-bin and high-resolution comparisons here.*

> **导读**　在一件需要罕见信号才会发生的反馈事件中，如果可以看着历史临时选门槛，两道门槛已够用到很高精度。换个问题：先造一把有 $`r`$ 格的固定尺，正负两侧共用这把尺，事后只准调节每格的补偿。损失的首项是 $`r^{-2}`$，但不是把两道门槛分别取整的常数。原因是一个门槛可以向另一个借一点位置，总约束仍精确满足。这里给出一个只用区间网格的变分公式，另给出严格好于分别取整的显式上界。
>
> 比较的是连续模型中弱信号指数的三次项。先令信号变弱，再令控制宽度趋零，最后增加格数；不主张这是对有限码施加某种存储限制后的结论。

### 1. Fixed and moving thresholds

We use the continuous experiment of [C, *One cut or two in a rare feedback event*](one-cut-or-two-in-a-rare-feedback-event.md), §§1–5. In its notation

```math
  dX_t=-X_t\,dt/2+dB_t,\quad X_0\sim\gamma,\quad
  dY_t=dW_t-\lambda\eta_t X_t\,dt,\quad
  d[B,W]_t=\lambda\eta_t\,dt .
```

Here $`\gamma`$ is standard normal law with density $`\varphi`$, the two driving motions are Brownian, $`Y_0=0`$, and the predictable controls satisfy

```math
 (b_t,\eta_t)\in\operatorname{conv}\{(b_-,1-a/2),(b_-,1+a/2),(b_+,0)\},
 \qquad b_-<b_+,\quad 0<a<2 .
```

Only Y is public. With $`g={\bf1}_{(-1,1)}`$, $`b^0=b_-g+b_+(1-g)`$, the cost is

```math
 \frac1T E\int_0^T \left[
  |b_t-b^0(X_t)|\, |1-X_t^2|
     +\frac{\lambda^2}2 E[\eta_t X_t\mid Y_{\le t}]^2\right]dt .       \tag{1}
```

Let $`A=\varphi(0)-\varphi(1)`$ and measure position on the positive half by

```math
                   z(x)=\frac{\varphi(0)-\varphi(x)}A,\qquad
                   x=x(z),\qquad 0\le x,z\le1.
```

Thus $`x\varphi(x)dx=A\,dz`$. A grid $`\Pi`$ on $`[0,1]`$ contains the two endpoints, and its size counts **intervals**, not knots. Let $`{\cal U}_\Pi`$ be the box $`|w|\le g/2`$ of functions constant in each open grid cell in $`z(|x|)`$, with independent values on the two signs. Take the versions of [C], right-continuous inside the open score interval. A fixed grid restricts the **compensation**, not the available history. In the ideal-action version we require

```math
 b_t=b^0(X_t),\qquad \eta_t=(g+a w_t)(X_t),\qquad
                       w_t\in{\cal U}_\Pi
```

with a publicly chosen selector as in [C, §1]. In the relaxed version impose just [C, (2)]:

```math
 \left|E[\eta_t\mid Y_{\le t},X_t]-(g+a w_t)(X_t)\right|
 \le \frac{2}{b_+-b_-}\,E[|b_t-b^0(X_t)|\mid Y_{\le t},X_t] .
```

In particular the underlying score is not quantized in the state dynamics. We may optimize over all grids of at most r cells, but choose just **one deterministic grid** per experiment. Write $`\Delta_{[r]}^-,\Delta_{[r]}^+`$ for the lower and upper limits as $`T\to\infty`$ of the resulting infimum. Denote the unrestricted value by $`\Delta`$, as in [C].

Use the inner product of $`L^2(\gamma)`$, $`H=xg,\ Df=f'-xf`$, and the Ornstein–Uhlenbeck semigroup $`T_y f(x)=E f(e^{-y/2}x+\sqrt{1-e^{-y}}\,X_0)`$. Define

```math
 \begin{split}
 K_y&=D T_y H,\quad q_y=(K_y,g)=2\varphi(1)T_y H(1),\qquad
 \sigma^2=\int_0^\infty q_y^2\,dy,\quad S_0=A/\sigma,\\
 R(y)&=\sigma^{-2}\int_0^\infty q_t q_{t+y}\,dt,\qquad s(y)=1-R(y),\\
 P_\Pi(y)&=-\min\{(K_y,w):w\in{\cal U}_\Pi,\ (x,w)=-A R(y)\},\\
 \chi_\Pi&=\sigma^{-2}\int_0^\infty q_y P_\Pi(y)\,dy,\qquad
 \chi_{[r]}=\sup_{\#\Pi\le r}\chi_\Pi .
 \end{split}                                                       \tag{2}
```

Here and below y denotes a positive lag. Dropping the grid on P or $`\chi`$ means allowing all $`|w|\le g/2`$, not allowing a moving grid of prescribed size.

**Theorem 1.** At every sufficiently small positive width a and every fixed positive integer r,

```math
 \begin{split}
 J_{[r]}(a)&=\lim_{\lambda\downarrow0}-\lambda^2
                   \log\Delta_{[r]}^\pm(\lambda,a),\\
 J(a)&=\lim_{\lambda\downarrow0}-\lambda^2\log\Delta(\lambda,a)
 \end{split}
```

exist, with either choice of restriction giving the same $`J_{[r]}`$. Uniformly in r,

```math
        J(a)-J_{[r]}(a)=S_0^2 a^3(\chi-\chi_{[r]})+O(a^4).
                                                                    \tag{3}
```

For every fixed r the difference of the two $`\chi`$'s is strictly positive, and

```math
          \boxed{\displaystyle
           \lim_{r\to\infty} r^2(\chi-\chi_{[r]})={\cal C},\qquad
                   \tfrac12{\cal C}_{\rm sep}<{\cal C}
                         <{\cal C}_{\rm sep}<\infty .}                \tag{4}
```

We give a cell formula for $`{\cal C}`$ in §5. The benchmark $`{\cal C}_{\rm sep}`$ is the optimal high-resolution constant on the same grids when each threshold is rounded separately by mixing the neighboring knots, preserving its own mass. In the actual problem only the **sum** of two masses need be preserved. The strict upper inequality holds even if we use just a random-phase construction to select a deterministic grid. In particular (3)–(4) give the leading cost difference also when $`a r^2\to0,\ r\to\infty`$ **after** taking the weak-signal limit.

**Transfer from [C].** For clarity, [C, §§2–3] apply with the following specific changes. In the deterministic test [C, (6)] require the selector to belong to $`{\cal U}_\Pi`$ at almost every time, and denote its all-tree energy budget by $`B_\Pi(a)`$. For an individual grid the class is compact, convex, invariant under reflection up to versions, and contains $`0,\ \pm g\operatorname{sign}(x)/2`$. For a converging list of at most r cells merge coincident knots. The selector classes converge in second-norm Hausdorff distance: keep the coefficients on corresponding nonvanishing cells and disregard the vanishing lengths. Their variations are bounded in terms of r alone. In the necessity argument [C, §2], near-minimizing experiments along a subsequence thus have a **single limiting grid**. The realized posteriors on shared edges there give selectors on that grid: in the pointwise flux step after [C, (10)], a subsequence of bounded cell values converges, and changing cell boundaries costs vanishing mass since the limiting state has a density. As in [C], the compact convex fibers at each time then give measurable selectors. The grid subsequence is chosen before testing any tree. This proves the upper bound by $`\sup_{\#\Pi\le r}B_\Pi(a)`$ on the upper exponential rate even if the grid depends on $`\lambda,T`$.

For the reverse comparison fix a grid. Refine the finite approximation partition in [C, §3] by its boundaries on both sides and by zero. The reference selectors are already constant on each cell, and their set is a polytope. The exact moment corrections mix toward the two odd extremes. Thus the construction there preserves this grid, using the ideal actions. The secant proof of [C, (12)] also applies: the only special choices are a Gaussian minimizer in (2), its reflection and the odd extremes; all changes of selector are scalar mixtures. Compactness for each fixed grid, with the same weak-state convergence as above, gives the endpoint closure used there. The secant constant and small-width threshold are common to all grids, since the estimates of [C, §3] use only the box and the extreme selectors, not their variation. In particular

```math
 B_\Pi(a)=B_\Pi(a-)=\tfrac12 S_0^2a^2+S_0^2\chi_\Pi a^3+O(a^4).
```

Taking the supremum proves the asserted limits and (3) by [C, Theorem 1]. No interchange of a stochastic approximation error with growing r is needed.

### 2. Two moving boundaries

Write

```math
     F_y(z)=K_y(x(z))/x(z),\quad
     I_y(z)=\int_0^z F_y(h)\,dh,\qquad
     k_y(z)=-\partial_z F_y(z).
```

For $`x>0`$ put $`p_1(z)=1/2-w(-x),\ p_2(z)=1/2+w(x)`$. Both functions range between zero and one. Then

```math
 \int_0^1(p_1+p_2)\,dz=s,\qquad
                  -(K_y,w)=A\int_0^1F_y(p_1-p_2)\,dz.               \tag{5}
```

The optimum off-grid has $`p_1={\bf1}_{z<u},\ p_2={\bf1}_{z>v}`$, with

```math
   v=u+R,\qquad
   \frac{P(y)}{A}=I_y(u)+I_y(v)-I_y(1).
```

Indeed [C, §§4–5] give the following, writing $`m=e^{-y/2}, V=1-m^2`$.

* If $`V\ge .07`$, $`F_y`$ has strictly negative derivative throughout $`0<z\le1`$. There is splitting ($`v<1`$) exactly when $`F_y(s)+F_y(1)<0`$. Then $`F_y(u)+F_y(v)=0`$; otherwise $`u=s,\ v=1`$.
* At $`V\le .07`$ there is only the first arm $`u=s,\ v=1`$. Here $`F_y(s)>\sup(-F_y)`$ and F is strictly decreasing wherever positive, though not necessarily everywhere.
* Splitting occurs on a nonempty open interval, by [C, (20)].

Call the set of split lags E. Write $`I_y^\Pi`$ for linear interpolation of $`I_y`$ at the knots, including 0 and 1. At any lag a feasible value of $`P_\Pi/A`$ is

```math
             I_y^\Pi(u+\delta)+I_y^\Pi(v+\delta)-I_y(1)
                   \qquad (-u\le\delta\le1-v).                    \tag{6}
```

This uses a constant fraction on each boundary cell. For $`V\ge.07`$ its maximum is the exact optimum: for fixed mass on either arm the cell averages of F are decreasing. At nonsplit lags with strict endpoint inequality this maximum is attained with $`\delta=0`$ once the mesh is small. This last statement holds also in the short-lag case: near s the positive values strictly decrease and dominate the entire opposite arm. The first-arm cell averages on either side of its boundary cell are ordered relative to it, by positivity and strict decrease on the positive part. These assertions are uniform on closed subintervals away from transition and endpoint lags. On the full lag range (6) with $`\delta=0`$ is always feasible. Call its use *separate rounding*.

The value $`\chi_\Pi`$ is continuous in the grid knots at fixed r, allowing collapsed cells. For each y, Hausdorff convergence suffices, by correcting the moment with the two odd extremes since $`0<R<1`$. For domination use $`0\le P_\Pi\le P`$ as in [C, §3] and $`qP`$ integrable. The unrestricted maximizer of (5) is unique almost everywhere, and the short-lag cutoff s is strictly increasing, as also seen below. Consequently no finite grid attains $`\chi`$. Compactness proves $`\chi_{[r]}<\chi`$.

We need more than the pointwise two-cut description.

**Lemma 2.** E is a finite union of open intervals within $`.50<m<.82`$. Its two arms satisfy

```math
                  u<.68<v
                          \quad (y\in E).
```

The function u increases continuously from 0 to 1; on E it is real analytic with $`u'>0`$, extending analytically with positive derivative to both ends of each component. The same extensions of v are analytic and have only finitely many stationary points there.

The last assertion does not require v to be one-to-one. This is useful since the two cut locations take part in the **same** quantization problem.

### 3. A positive derivative after weighting

For this proof only, use $`p=m^2,\ t=x^2,\ h_0=mx/V`$, and the notation of [C, (16)]:

```math
 p_\mp=\frac{\varphi((1\mp mx)/\sqrt V)}{\sqrt V},\quad
 C=p_-+p_+,\quad B=p_--p_+,\quad
 P_0=\Phi((1-mx)/\sqrt V)+\Phi((1+mx)/\sqrt V)-1,
 \qquad
 K_y(x)=m(1-t)P_0-m C+xVB.                                        \tag{7}
```

Here $`\Phi`$ is the standard normal distribution function. We claim

```math
  2\partial_y K_y(x)+(1+6p)K_y(x)>0
                \qquad (0<m\le .82,\quad 0\le x\le1).              \tag{8}
```

Thus any positive combination of the kernels at fixed positions which is positive at one such lag stays positive at later lags.

To check (8), multiply its left side by $`V^2/(m C)`$. Direct differentiation using $`2\partial_y=-m\partial_m`$ gives

```math
 G=6p V^2(1-t)P_0/C
   +(1+p+6pV^3)x\tanh(h_0)/m - (6p V^2+p+t).
```

Put $`r=h_0\coth h_0,\ h=(r-1)/h_0^2`$ by continuity. We have

```math
 \frac5{15+h_0^2}\le h\le\frac{35+h_0^2}{105+10 h_0^2},\qquad
                    r P_0/C \ \ge\ \exp(h/V).                    \tag{9}
```

For the first two bounds multiply across by the denominators including $`h_0^2\sinh h_0`$. At degree $`2j+1`$, multiplying the remaining nonnegative coefficients by $`(2j+1)!`$ gives respectively $`8j(j-1)(j-2)`$ and $`16j(j-1)(j-2)(j-3)`$. For the last bound, $`rP_0/C`$ is the mean of $`\exp((1-w^2)/(2V))`$ under the probability on $`[0,1]`$ with density proportional to $`\cosh(h_0 w)`$, by (7). The mean of $`(1-w^2)/2`$ under this law is h, by two integrations. Apply Jensen.

Consequently

```math
 rG/p\ \ge\
 -1+2t/V+6 V^2(1-t)(e^{h/V}-1)
           -t(6pV^2+p+t)h/V^2.
```

Use the lower bound in (9) and the first three positive powers of the exponential for the gain, the upper bound in (9) for the loss. With $`d=15V^2+tp,\ e=105V^2+10tp`$, multiplication by $`V^2d^3e`$ now gives the lower polynomial

```math
 \begin{split}
 L(V,t)={}&(-V^2+2tV)d^3e\\
 &+6V^4(1-t)(5Vd^2+25V^2d/2+125V^3/6)e\\
 &-t(6pV^2+p+t)(35V^2+tp)d^3 .
 \end{split}
```

It is positive on $`[8/25,1]\times[0,1]`$. Here is one finite coefficient check. Substitute $`p=1-V`$; then substitute $`V=(8+25j)/(25+25j),\ t=k/(1+k)`$ and multiply by $`(25+25j)^{11}(1+k)^6`$. All 84 coefficients are positive; the smallest is $`847333294080000`$. To reproduce, replace each monomial $`V^\alpha t^\beta`$ by
$`(8+25j)^\alpha(25+25j)^{11-\alpha} k^\beta(1+k)^{6-\beta}`$ and add, using only the binomial theorem. The leading coefficients give the endpoints too. Since $`V\ge 1-.82^2>.32`$, this proves (8).

### 4. Where splitting is possible

Define $`f(m)=T_yH(1)/m`$. Recall from [C, §§5–6] that f increases strictly from $`\gamma(x^2g)>.198`$ to $`1/2`$, and

```math
 R(y)=m\frac{\int_0^1 t f(t) f(mt)\,dt}{\int_0^1 t f(t)^2\,dt}.
                                                                    \tag{10}
```

Thus $`R/m`$ increases as a function of m, $`R\le m`$, and $`s'\ge R/2>0`$. Both R and s are analytic on $`y>0`$: use (7) to extend f analytically to a neighborhood of each compact subinterval of $`[0,1)`$, removing the singularity at zero by oddness of the numerator in m. Also $`s\asymp y`$ as $`y\downarrow0`$ by $`R\le m`$ and [C, §5].

We give details to delimit E without locating any of its transition points exactly. Write $`x_c=x(s)`$, so $`1-x_c^2=2\log(1+(e^{1/2}-1)R)`$. To exclude splitting for $`V\ge.07`$, it suffices to show

```math
                      K_y(x_c)+x_c K_y(1)>0.                       \tag{11}
```

We can replace $`x_c`$ on the left by any larger x up to 1, since K decreases strictly and $`K_y(1)<0`$.

For $`m\le.20`$, (10) gives $`R\ge.396m`$, hence $`1-x_c^2>.48m>2m^2/V`$. In the first inequality one may use $`\log(1+t)\ge t-t^2/2`$ at the indicated lower bound for R. Put $`U(x)=T_yH(x)/x>0`$. It is decreasing, since $`x(T_yH)'(x)-T_yH(x)=VB-mxC<0`$. Also $`e^{m^2x^2/(2V)}U(x)`$ is increasing by expanding $`\sinh(mwx/V)/x`$ in the Gaussian integral over $`0<w<1`$. Therefore

```math
                   K_y(x)\ge U(x)(1-x^2-m^2x^2/V),
```

proving (11).

The remaining estimates use the following strict lower bounds, given as functions of m:

```math
\begin{array}{c|ccccccc}
 m&.20&.45&.50&.82&.83&.85&.88\\ \hline
 R&.116&.288&.320&.674&.692&.719&.767 .
\end{array}                                                        \tag{12}
```

For $`.20\le m\le.45`$ this gives $`x_c\le1-.375m`$, and for $`.45\le m\le.50`$ it gives $`x_c\le1-.410m`$. Use monotonicity of $`R/m`$ and the same logarithm bound. On each interval $`[i/100,(i+1)/100]`$ of this range, (8) allows testing (11) at the **right** value of m and the x bound from the **left**. The tests are strictly positive. For $`.82\le m\le.965`$ with $`V\ge .07`$ use instead

```math
\begin{array}{c|cccc}
   m&[.82,.83]&[.83,.85]&[.85,.88]&[.88,.965]\\ \hline
   x_c\text{ upper bound}&.525&.509&.485&.440 .
\end{array}
```

The bounds follow from (12), and (11) is positive there by direct interval substitution in (7). Larger m have $`V<.07`$, already treated by [C]. Together these give the stated confinement.

On E, $`u<s<.68`$ since $`m>.50`$. If $`v\le .68`$ then $`u<.36`$, so $`x(u)<.56,\ x(v)<.79`$. But

```math
       .79 K_y(.56)+.56 K_y(.79)>0
```

at $`m=.82`$ and hence at all smaller m by (8), contradicting the split equation. The elementary position inequalities here and in the preceding table follow for example by the first 15 terms for $`\exp(-x^2/2)`$ with alternating errors.

**Reproducible bounds.** The following uses only integers and rational arithmetic. As in [C, §6], ej returns, in units of S, $`\exp(-z^2/2)`$ and its integral from 0 to z, with individual errors below $`4\cdot10^{-11}`$ after rescaling. Indeed the argument is clipped at 7 with errors below $`3\cdot10^{-11}`$; the Taylor tail on the clipped interval is at most $`7\cdot25^{201}/201!`$. Each earlier floor error propagates to any later term by at most $`25^j/j!`$ over j steps, so the summed arithmetic loss is below $`10^{15}/S`$. The rational square roots and arguments are rounded within $`1/S`$. For f computed by F below, even the largest factor $`\sqrt{1-t^2}/t`$ is at most 5120 and $`10^{-5}`$ error suffices, using $`.3989422804<\varphi(0)<.3989422805`$. Use lower sums above and upper sums below the fraction bar in (10), integrating t exactly, omitting the initial numerator cell.

For $`m\le m'\le M`$, low bounds the value of K at parameter $`m'`$ **divided by** $`\varphi(0)`$ from below. Here r,H bracket $`\sqrt{1-(m')^2}`$. Use lower arguments for both integrated exponentials and for upper bounds on the densities, the upper argument in the first density for a lower bound on B, and $`B\ge0`$. The subtraction of $`10^{-6}`$ covers the above series errors since $`r>.26`$. The interval test is used only in the second table; otherwise we call low at single values of m.

```python
from math import isqrt
S,N = 10**30,1024
def ej(z):
    z = min(7*S,z)
    u = E = J = S
    for j in range(1,201):
        u = u*z*z//(2*j*S*S)
        v = (-1)**j*u
        E += v
        J += v//(2*j+1)
    return E, J*z//S
def F(p,d):
    if p == d:
        return S//2
    V = d*d-p*p
    e,f = ej(isqrt(S*S*(d-p)**2//V))
    h,k = ej(isqrt(S*S*(d+p)**2//V))
    b = f+k-isqrt(S*S*V)*(e-h)//(p*S)
    return b*3989422804//10**10
from fractions import Fraction as Q
e = S//10**5
w = [0]+[F(i,N) for i in range(1,N+1)]
U = sum((2*i-1)*(w[i]+e)**2 for i in range(1,N+1))
for a,b in [(20,116),(45,288),(50,320),(82,674),
            (83,692),(85,719),(88,767)]:
    L = sum((2*i+1)*(w[i]-e)*(F(a*i,100*N)-e)
            for i in range(1,N))
    assert 10*a*L > b*U
def rt(v):
    return Q(isqrt(S*S*v.numerator//v.denominator),S)
def E(z):
    a,b=ej(z.numerator*S//z.denominator)
    return Q(a,S),Q(b,S)
def low(m,M,x):
    r,H = rt(1-M*M),rt(1-m*m)+Q(1,S)
    A,J = E((1-M*x)/H)
    B,L = E((1+m*x)/H)
    C,_ = E((1-m*x)/r)
    return (m*(1-x*x)*(J+L)-M*(A+B)/r
            +x*r*r*max(0,C-B)/H-Q(1,10**6))
def chk(m,M,x):
    v=low(m,M,x)+x*low(m,M,1)
    assert v>Q(1,1000)
for i in range(20,50):
    m = Q(i+1,100)
    chk(m,m,1-Q(i,100)*Q(375 if i<45 else 410,1000))
for l,h,c in [(820,830,525),(830,850,509),
              (850,880,485),(880,965,440)]:
    for i in range(l,h):
        chk(Q(i,1000),Q(i+1,1000),Q(c,1000))
m,x,y=Q(82,100),Q(56,100),Q(79,100)
assert y*low(m,m,x)+x*low(m,m,y)>Q(1,20)
```

**Proof of Lemma 2, conclusion.** The transition function $`F_y(s(y))+F_y(1)`$ is analytic near the compact range of possible splits and is not identically zero. There are only finitely many transition and isolated tie lags. The split solution has analytic continuation through the endpoints by strict negativity of both spatial derivatives. Differentiating the split equation and $`v=u+R`$ gives

```math
 (k_y(u)+k_y(v))u'=\partial_y F_y(u)+\partial_y F_y(v)-k_y(v)R'.
```

The first two terms together are positive by (8) and the split equation; the last is positive as well. This holds also at each endpoint on the split side. On nonsplit intervals use $`u=s`$. At either end of a split component v equals one but in its interior $`v<1`$. Thus v is nonconstant and its critical points on the analytic continuation up to those ends are finite in number. This completes the proof. $`\square`$

### 5. A one-dimensional cell formula

Here is how to index the coupled grids without counting a cell twice. Disregard the finitely many transition lags, including isolated ties. Use a **root position** $`z\in(0,1)\setminus\overline{u(E)}`$, and subdivide its intervals further at all remaining tie positions and all critical values of $`v|_E`$. We denote this union of open intervals by $`{\cal Z}`$. For each such z:

* There is one nonsplit lag $`y_0(z)`$ with $`u(y_0)=s(y_0)=z`$.
* List all split lags $`y_i(z)`$ with $`v(y_i)=z`$, $`1\le i\le h`$, in order. Their number h is constant on each interval. Form the **leaf positions** $`a_i(z)=u(y_i(z))`$ and slopes $`\beta_i(z)=a_i'(z)\ne0`$.

The root position z is used for one nonsplit lag and for the outer arm of every listed split lag. Its grid must be the same in all these uses. But the leaf ranges of the different inverse branches, including branches over different intervals, have disjoint interiors and never meet $`{\cal Z}`$, by strict increase of u. Together with the root intervals they cover the unit interval except for finitely many points: every leaf corresponds to its own split lag, and its v belongs to the root range by Lemma 2. These facts are the purpose of the sign and derivative tests above. The functions in this list are smooth on each open interval; there is no assumption of bounded slopes at its ends.

Use the following positive coefficients, the absolute derivatives including the Jacobians for integration in z:

```math
 \begin{array}{ll}
 \omega(y)=A q_y/(2\sigma^2),&
 c_0(z)=\omega(y_0)|y_0'| k_{y_0}(z),\\
 c_i(z)=\omega(y_i)|y_i'|k_{y_i}(z),&
 b_i(z)=\omega(y_i)|y_i'|k_{y_i}(a_i(z)),\qquad i\ge1 .
 \end{array}                                                       \tag{13}
```

At nonsplit short lags $`k_{y_0}(z)>0`$ follows from $`K>0,\ K'<0`$ at that cutoff. In the following cell problem freeze all these coefficients and the signed slopes at z.

For a grid G on $`[0,1]`$, write

```math
             e_G(t)=(t-l)(r-t)\qquad(l\le t\le r)
```

on a cell with endpoints $`l,r`$. Choose grids $`G_0,G_1,\ldots,G_h`$ of total size N. Minimize each summand separately **over the shift**, but not over the common root grid. Define

```math
\begin{split}
 {\cal D}(G_0,\ldots,G_h)
 &=\int_0^1\!\left(c_0 e_{G_0}(t)
                 +\sum_{i=1}^h \min_d L_i(t,d)\right)dt,\\
 L_i(t,d)&=
 c_i\big[d^2+e_{G_0}(t+d)\big]
       +b_i\big[d^2+\beta_i^2 e_{G_i}(t+d/\beta_i)\big].
\end{split}                                                        \tag{14}
```

Allow d of either sign with both arguments in $`[0,1]`$. Our answer is

```math
 \boxed{\displaystyle
 \alpha(z)=\inf_{G_0,\ldots,G_h} N^2{\cal D}(G_0,\ldots,G_h),
 \qquad
       {\cal C}=\left(\int_{\cal Z}\alpha(z)^{1/3}\,dz\right)^3 .}   \tag{15}
```

This is an infimum over finite grids, with both N and their relative sizes free. One can use rational knots: at fixed cell counts with all cell lengths positive the interpolation errors vary continuously in the sup norm with the knots. For each t the minimum in (14) can be taken among $`d=l-t`$ and $`d=\beta_i(l-t)`$ for the respective knots in the admissible range, since the quadratics cancel on each piece. Thus (15) requires no optimization over functions of public histories.

We collect a few facts about this formula. At each fixed z the optimal integral times $`N^2`$ tends to $`\alpha`$ as $`N\to\infty`$. To see this take a finite choice with total M, and repeat it in $`\lfloor N/M\rfloor`$ equal subintervals. Restricting the shifts within each copy is feasible and the integrated cost scales with the **cube** of the subinterval length. Refine with any unused cells; interpolation errors only decrease. This gives the upper limit and the reverse is immediate. The same statement holds for the separate problem $`d=0`$.

Here are explicit bounds that do not require solving the coupled problem. For positive $`v_0,\ldots,v_h`$ use

```math
                   {\cal A}(v)=\left(\sum_{i=0}^h v_i^{1/3}\right)^3.
```

Define vectors $`p,\ell,w`$ with entries

```math
 \begin{array}{ll}
  p_0=(c_0+\sum c_i)/6,&p_i=b_i\beta_i^2/6,\\
  \ell_0=c_0/6+\sum c_i/12,&\ell_i=b_i\beta_i^2/12,\\
  w_0=p_0-\displaystyle\sum\frac{c_i^2}{12(c_i+b_i)},&
  w_i=p_i-\displaystyle\frac{b_i^2\beta_i^2}{12(c_i+b_i)} ,
 \end{array}                                                       \tag{16}
```

with sums over $`1\le i\le h`$. Then

```math
          {\cal A}(\ell)\le\alpha\le {\cal A}(w)
                              \le\alpha_{\rm sep}:={\cal A}(p).
                                                                    \tag{17}
```

For the separate formula observe that $`\int e_G`$ is $`\sum |I|^3/6`$ over its cells, hence at least $`1/(6(\#G)^2)`$, with equality on equal cells. Allocation of a total N over the grids in limiting proportions proportional to $`p_i^{1/3}`$ is optimal by Hölder. For the lower bound, $`d^2+e_G(t+d)`$ is the expected squared distance from t when rounding $`t+d`$ to its neighboring knots while preserving its mean. It is at least the squared distance to the nearest knot, whose integral is $`\sum|I|^3/12`$. The leaf term has the same bound multiplied by $`\beta_i^2`$. Keep the first, unshifted, term of (14) and allocate as before.

For the middle bound choose large regular grids with spacings $`h_j`$ of order $`1/N`$ and independent uniform offsets, initially on the real line. At the end restrict to the unit interval and add the two endpoints. This changes counts by $`O(1)`$ and we can leave a bounded allowance in N. Fix i and denote by $`E_j(t)`$ the signed displacement from t to the midpoint of its cell. At any two fixed arguments $`E_0,E_i`$ are independent uniforms on the centered intervals of lengths $`h_0,h_i`$. The function $`L_i`$ is convex in d: each quadratic-plus-interpolation term is the linear interpolation of a convex quadratic. Its derivative off knots is

```math
       2\{(c_i+b_i)d+c_i E_0(t+d)+b_i\beta_i E_i(t+d/\beta_i)\}.
```

Any minimizer lies within $`O(1/N)`$ of zero. Thus except within $`O(1/N)`$ of the unit endpoints these minimizers are admissible and adding the endpoints costs nothing; on the boundary strips use $`d=0`$ at integrated cost $`O(N^{-3})`$.

For a convex piecewise linear function the drop from zero to the minimum equals the integral of the negative part of its derivative on the right plus the positive part on the left. Taking expectations first, the centered random term in braces has the same law Z for **each** d. No independence for different d is needed. Hence the expected drop is

```math
 E\int_{\mathbb R}2\big[-\operatorname{sign}(d)((c_i+b_i)d+Z)\big]_+\,dd
             =\frac{E Z^2}{c_i+b_i}
             =\frac{c_i^2 h_0^2+b_i^2\beta_i^2 h_i^2}{12(c_i+b_i)} .
```

Subtract these drops from the separate expectation and choose the limiting grid counts proportional to $`w_j^{1/3}`$. The same offsets were used throughout the root grid. Linearity of expectation and selection of a realization prove (17).

**Continuity of the cell value.** On any compact parameter range with fixed h, positive coefficients bounded above and away from zero, and slopes with magnitudes bounded above and away from zero, $`\alpha`$ is continuous. For a direct proof, take grids approaching the optimum at total size $`N\to\infty`$ for one set of parameters. Add a uniform mesh to each grid with at most $`\epsilon N+1`$ extra cells per grid, $`0<\epsilon<1`$. The new integral has not increased. Its minimizers satisfy $`|d|\le C_\epsilon/N`$, by using zero as a competitor. Outside endpoint strips of length $`C'_\epsilon/N`$, use the same minimizing d for a second set of nearby parameters at distance $`\delta`$. The shifts of the arguments are $`O_\epsilon(\delta/N)`$, and every $`e_G`$ has Lipschitz constant bounded by the mesh $`O_\epsilon(1/N)`$. The integral increases by at most $`C_\epsilon\delta/N^2+O_\epsilon(N^{-3})`$, using zero shifts in the strips. The change in the squared count is a factor at most $`(1+(h+1)\epsilon+o(1))^2`$. Swap the two sets, send N to infinity and then $`\delta,\epsilon`$ to zero in that order. This also proves continuity on compact subintervals of $`{\cal Z}`$.

All integrals in (15), (17) with cube-root integrands are finite. For a leaf term, changing back to the split lag gives

```math
       (b_i\beta_i^2)^{1/3}\,|dz|
            =(\omega(y) k_y(u(y))\,u'(y)^2)^{1/3}\,dy .
```

The corresponding root term uses $`k_y(v(y)),v'(y)^2`$. These integrands are bounded up to component endpoints by Lemma 2. The nonsplit term uses $`k_y(s(y)),s'(y)^2`$. At infinity $`k_y(s)=O(m)`$ and $`s'=O(m)`$ by (7), (10). At zero $`s'`$ is bounded, by differentiating the correlation using monotonicity of q and $`q_{0+}<\infty`$. Also $`k_y(s)=O(s^{-3/2})`$ since $`x(s)\asymp\sqrt{s}`$, and K and its first spatial derivative are uniformly bounded near the origin for small y by (7). This suffices by $`s\asymp y`$.

Set

```math
                     {\cal C}_{\rm sep}
                =\left(\int_{\cal Z}\alpha_{\rm sep}^{1/3}\right)^3.
```

As $`c_0>0`$ we have $`{\cal A}(\ell)>{\cal A}(p)/2`$. On a set of positive measure $`h\ge1`$, because E is nonempty and v is nonconstant there. On that set $`{\cal A}(w)<{\cal A}(p)`$. This proves the strict comparisons in (4) for the constants in (15). It remains to show the constants do give the limits.

### 6. Localizing the constrained interpolation

We give the argument for (15); the same proof with all shifts zero gives the separate limit. Throughout the estimates on compact subintervals, inserting a mesh means adding a uniform grid in the **score x** of $`\lceil\epsilon r\rceil`$ intervals, in addition to the given knots in the position z. The resulting z mesh is $`O_\epsilon(1/r)`$. Insertion is harmless for lower bounds, as it can only decrease the loss. For upper bounds we reserve these cells in advance.

Fix a finite union U of closed nondegenerate subintervals compactly contained in the open intervals of $`{\cal Z}`$. Use all its corresponding lags from §5. Constants on U may depend on this choice and $`\epsilon`$. Integrating $`(P-P_\Pi)q/\sigma^2`$ over these lags and changing variables to z gives, up to $`O_{U,\epsilon}(r^{-3})`$, the integral on U of

```math
 \begin{split}
 c_0(z)e_\Pi(z)+\sum_{i=1}^h\min_d\left\{
      c_i(z)[d^2+e_\Pi(z+d)]
     +b_i(z)[d^2+e_\Pi(a_i(z)+d)]\right\}.
 \end{split}                                                       \tag{18}
```

The d shifts here are in the **original mass positions**. Their domains require both arguments of $`e_\Pi`$ to lie in the unit interval. To see the estimate, use (6) and the uniform nonsplit assertion there. The error of linear interpolation of I at w is $`\frac12 k_y(w)e_\Pi(w)+O_{U,\epsilon}(r^{-3})`$ locally, with the sign for true value minus interpolation. The split maximizer moves by at most $`C_{U,\epsilon}/r`$: zero shift costs $`O_{U,\epsilon}(r^{-2})`$, the continuous objective is strictly concave with uniformly negative second derivative near its maximizer, and interpolation only decreases it. Uniform separation outside this neighborhood follows by compactness. The same bound on shifts follows directly in (18). Expand both true terms about their maxima **as a pair**. The first derivatives cancel by the split equation. The two interpolation curvatures can be evaluated at the original targets with error $`O_{U,\epsilon}(r^{-3})`$, giving (18) by (13).

Partition U into finitely many consecutive patches I. Insert every patch endpoint and its leaf images on the grid. A patch uses the root interval I and the disjoint leaf intervals $`a_i(I)`$. Their interiors throughout the partition are disjoint, so the total count used is no greater than the augmented grid size. Pull each leaf grid back to I by the actual inverse map $`a_i^{-1}`$, reversing the order if necessary. Call these grids $`G_i^I`$, with $`G_0^I`$ the root restriction. Their meshes in I are $`O_{U,\epsilon}(1/r)`$. Transfer these grids affinely from I to $`[0,1]`$, writing the results as $`G_i`$.

Freeze the coefficients (13) and the slopes at any point $`z_I\in I`$. Let $`\delta`$ bound the oscillation of each of those quantities on every patch. Then the value of (18) integrated over U differs from

```math
                \sum_I |I|^3 {\cal D}_{z_I}(G_0,\ldots,G_h)        \tag{19}
```

by at most

```math
         C_{U,\epsilon}\delta/r^2
                   +O_{U,\epsilon,\text{partition}}(r^{-3}).         \tag{20}
```

In particular the first constant need not grow with the number of patches.

Here are the details about freezing coordinates, which matters for highly nonuniform grids. Work in I before its affine rescaling. In (18) the minimizing shifts have the size just proved, and in the frozen problem the same estimate follows by comparing with zero, since the meshes on I are $`O_{U,\epsilon}(1/r)`$. Outside strips of length $`C_{U,\epsilon}/r`$ at the patch ends, all these shifts and their images stay in the respective intervals. For $`\beta=\beta_i(z_I)`$, put $`z'=a_i^{-1}(a_i(z)+d)`$. Then

```math
 z'=z+d/\beta+O_{U,\epsilon}(\delta/r),\qquad
 e_\Pi(a_i(z)+d)=\beta^2 e_{G_i^I}(z+d/\beta)
                                      +O_{U,\epsilon}(\delta/r^2).
```

For the second bound write the two gaps at $`z'`$ as distances to its neighboring knots. Under $`a_i`$ each gap is multiplied by $`|\beta|+O(\delta)`$ in absolute value. In their product then replace $`z'`$ by $`z+d/\beta`$ using the mesh bound on the Lipschitz constant. This works even if the two arguments are separated by several smaller cells. Substitution in either direction therefore gives the same error at the minima. In the boundary strips both values are $`O_{U,\epsilon}(r^{-2})`$ by the zero choice. This proves (19)–(20), including the factor $`|I|^3`$ by rescaling length and both gaps.

### 7. Global optimization and the two ends of the lag range

For a lower bound augment an arbitrary grid of size at most r as above. Ignore the nonnegative loss outside the selected lags. Let $`N_I`$ be the total counts for I and its leaf grids. Then $`\sum N_I\le (1+\epsilon)r+O_{\text{partition}}(1)`$. The value (19) is at least

```math
 \sum_I\frac{|I|^3\alpha(z_I)}{N_I^2}
       \ \ge\ \frac{(\sum_I |I|\alpha(z_I)^{1/3})^3}
                    {(\sum_I N_I)^2}.                             \tag{21}
```

First take a lower limit in r after scaling by $`r^2`$, then send the patch lengths to zero, so the first error in (20) after scaling tends to zero. Continuity justifies the Riemann sums. Exhaust $`{\cal Z}`$ by U and send $`\epsilon`$ to zero. This gives the asserted lower bound.

For the reverse bound fix $`0<\epsilon<1/4`$. With a total of at most $`(1-2\epsilon)r`$ cells use the limiting allocation proportional to $`|I|\alpha(z_I)^{1/3}`$. For each patch take grids achieving the limit (15), using the fixed-coefficient repetition argument. Map them back by the actual leaf maps and insert the extra uniform score mesh of $`\lceil\epsilon r\rceil`$ cells. Boundaries and gaps between designated ranges require only a fixed additional count, so there are at most r cells for large r. For the resulting grids the frozen cost (19) is no larger than for the chosen grids before the mesh insertion: pullback of an added knot just refines the corresponding grid and all $`e_G`$ decrease. Thus (20) gives an upper bound on U, after multiplying by $`r^2`$, taking the upper limit and then refining the patches, of

```math
              (1-2\epsilon)^{-2}
                    \left(\int_U\alpha(z)^{1/3}dz\right)^3 .
```

This order avoids assuming any uniform bound on the size of near-optimal motifs in the cell formula.

For fixed $`\epsilon`$ the scaled loss on the omitted lags is uniformly integrable along this construction. Use the separate choice $`\delta=0`$ in (6). On every compact subinterval of positive lags the interpolation costs are $`O_\epsilon(r^{-2})`$ with a compact-dependent constant; $`u`$ is bounded away from zero and (7) gives bounded derivatives near both positions. This includes all transitions and critical points. At infinity $`k_y=O(m)`$ uniformly on the last half of the position interval and $`q_y=O(m)`$, giving an integrable bound.

At zero one must not bound the mesh by a constant times $`1/r`$ in mass position alone. Write $`l=1/\lceil\epsilon r\rceil`$, the score mesh. At sufficiently short lags only $`s\asymp y`$ matters, and near the origin $`F_y(z)=O(z^{-1/2}),\ |k_y(z)|=O(z^{-3/2})`$ uniformly. If $`x(s)\le 2l`$, the two interpolation endpoints have positions $`O(l^2)`$, so the loss is $`O(l)`$. Otherwise their positions are comparable with s, their separation is $`O(l\sqrt{s})`$, and the loss is $`O(l^2/\sqrt{s})`$ by the second derivative bound. In either case, after multiplying by $`r^2 q_y`$ the loss is $`O_\epsilon(y^{-1/2})`$. All these estimates hold as well after arbitrary further refinement, by the same gap bounds. The constants do not depend on U. Thus we may exhaust $`{\cal Z}`$ and then take $`\epsilon\downarrow0`$.

The same argument with $`d=0`$ in (14), (18) and $`\delta=0`$ in (6) proves the interpretation of $`{\cal C}_{\rm sep}`$. This proves (4) and Theorem 1. $`\square`$
