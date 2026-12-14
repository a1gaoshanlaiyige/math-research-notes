# A positive feedback cost smaller than every power
## A flat dependence on the entries of a strictly positive channel

*Research draft. The stochastic control estimates are proved here. The channel interpretation uses [E]. No external review or priority claim.*

> **导读**　有一种收益来自看着得分来选偏度，但这件事会在输出上留下痕迹。若两档偏度各只有一个可用信号，一条微弱线索通常损失四次方的收益。现在只给低档多一个选项。利用过去的输出，可以把可见漂移抵消，直至遇到极罕见的观测。
>
> 在一族 $`12\times8`$ 严格正的信道表上，损失严格为正，却小于参数的每个幂。表是实解析的，容量、色散、三阶矩的范围、矩阵的秩甚至行的条数都没动。改变的是同一档内可用来补偿的幅度。我们还算出补偿刚开始有用时的极限曲线，以及刚进入指数级小损失区间时的精确对数常数。先取码长极限，再改变信道。

### 1. Statements

Use a triangle of controls, allowing degeneration to a segment:

```math
 \mathcal B_a=\operatorname{conv}\{(b_-,1),(b_-,1+a),(b_+,0)\},
 \qquad G=b_+-b_->0,\quad 0\le a\le1 .
 \tag{1}
```

Take $`0<\lambda<1/2`$. The pairs actually used in coding are $`(b,\lambda u)`$ for $`(b,u)\in\mathcal B_a`$. On a horizon T allow all predictable controls in (1), including randomization, and the continuous experiment

```math
 dX_t=-X_t\,dt/2+dB_t,\quad X_0\sim\gamma,\qquad
 dY_t=dW_t-\lambda u_t X_t\,dt,\quad Y_0=0,\quad
 d[B,W]_t=\lambda u_t\,dt .
 \tag{2}
```

Here B and W are scalar Brownian motions in a common filtration. Write $`\gamma,\varphi,\Phi`$ for the standard normal law, density and distribution function. The score X is stationary. Only the past and present of Y are public. Denote conditional expectation given this history at t by a hat with subscript t. Use

```math
 \begin{split}
 g(x)&={\bf1}_{|x|<1},\qquad H(x)=xg(x),\quad J(x)=|H(x)|,\\
 b^0(x)&=b_-g(x)+b_+(1-g(x)),\qquad m_t=\widehat{u_t X_t}_t,\\
 D_b&=T^{-1}\int_0^T E\,[|b_t-b^0(X_t)|\,|1-X_t^2|]\,dt,\\
 D_T&=D_b+\frac{\lambda^2}{2T}\int_0^T E m_t^2\,dt,\\
 \Delta(\lambda,a)&=\lim_{T\to\infty}\inf D_T,\qquad
 \beta=2\varphi(1)G,\qquad \Gamma=\beta-\Delta .
 \end{split}                                                        \tag{3}
```

The infimum is over (2). In fact the limit equals the supremum over finite T. Cutting at any time and restarting the public record from zero only reduces the squared projections on the later part. Thus the unnormalized infimum is superadditive; the normalized costs are nonnegative and bounded. The cost $`D_b`$ is the reward lost from the pointwise maximum of $`b(X^2-1)`$, whose mean is $`\beta`$.

Let

```math
 \begin{split}
 T_w f(x)&=E f(e^{-w/2}x+\sqrt{1-e^{-w}}N),\qquad N\sim\gamma,\\
 h_w&=T_w H,\qquad q_w=2\varphi(1)h_w(1),\qquad
 \sigma_t^2=\int_0^t q_w^2\,dw,\qquad \sigma^2=\sigma_\infty^2,\\
 A&=\int_0^1 x\varphi(x)\,dx=\varphi(0)-\varphi(1)>0 .
 \end{split}                                                        \tag{4}
```

For every $`w>0`$, $`q_w>0`$ by reflection of the normal density about zero. It is $`O(e^{-w/2})`$. In particular $`0<\sigma^2<\infty`$.

**Theorem 1.** The following hold for fixed G. There are constants $`c,C>0`$, independent of a, such that for all small positive $`\lambda`$

```math
 e^{-C/\lambda^2}\ \le\ \Delta(\lambda,a)
            \le C\lambda^4 e^{-c a^2/\lambda^2}.                    \tag{5}
```

More precisely, as $`\lambda\downarrow0`$, putting $`k=a/\lambda`$,

```math
 \begin{array}{ll}
 k\longrightarrow k_0<\infty:
   &\displaystyle\frac{\Delta(\lambda,a)}{\lambda^4}
             \longrightarrow \tfrac12 E[(|\sigma N|-k_0 A)_+^2],\\[6pt]
 k\longrightarrow\infty,\quad a\longrightarrow0:
   &\displaystyle\frac1{k^2}\log\frac{\Delta(\lambda,a)}{\lambda^4}
             \longrightarrow -\,\frac{A^2}{2\sigma^2}.
 \end{array}                                                        \tag{6}
```

In particular the upper bound in (5) has a matching lower bound of the form $`c'\lambda^4 e^{-C' a^2/\lambda^2}`$. This last uniform formulation follows by subsequences from (5)–(6), separating $`a\to0`$ and a bounded away from zero. We do **not** claim an exact logarithmic constant for fixed positive a.

The lower bound even at $`a=1`$ matters. A zero price would give the same formal expansion in powers of $`\lambda`$ there. This distinguishes the example from choosing a common signal on both extreme faces. Compare the unique-endpoint setting of [*A middle input can change the sixth-order price of feedback*](a-middle-input-can-change-the-sixth-order-price-of-feedback.md). We do not use that expansion.

**Coding consequence.** For a finite channel without cost and with noiseless feedback let $`M^*`$ be the optimal number of equiprobable messages in n uses with decoding list size at most d, under average or maximal error at most $`\varepsilon`$. There are real analytic families of strictly positive $`12\times8`$ channel matrices realizing (1)–(3), for both signs of small $`\lambda`$ and all $`0\le a\le1`$, where

```math
 \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
                  +(\tfrac12+\Gamma)\log n+o(\log n) .              \tag{7}
```

Here C is capacity, V the common information variance, logs are natural, and $`\lambda`$ on the right of (5)–(6) is replaced by its absolute value. At zero $`\Gamma=\beta`$. For any fixed $`a>0`$, $`\Gamma`$ cannot be real analytic at zero, although it differs from its value there by $`o(|\lambda|^m)`$ for every m. This conclusion does not require a claim about differentiability on the punctured interval. The coding limit is for each **fixed** channel, including arbitrary positive integer d and compact interior ranges of error.

### 2. Analytic tables with a fixed public direction

Here is the sole coding input. Suppose a capacity-achieving input law positive on all inputs exists, with output Q; on each row assume the information
$`I=\log(W_x(y)/Q(y))`$
has the same mean C and variance $`V>0`$, and some column has two distinct positive entries. Use the space of functions with zero mean under every row; in our example it has dimension one and F denotes a unit vector in it for $`L^2(Q)`$. The pairs are

```math
     \left(\sqrt V E_P U^3/6,\, E_P[UF]\right),
       \qquad U=(I-C)/\sqrt V,\qquad PW=Q ,
```

using input P and the actual channel W. Here W denotes a table, not a noise. If these pairs are exactly the image of (1) under $`(b,u)\mapsto(b,\lambda u)`$, (7) with (2)–(3) is [E, *The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md), Theorem 1. For the change to the stationary clock and the public drift expression for entropy see also [*A quadratic price for a weak output direction*](a-quadratic-price-for-a-weak-output-direction.md), §§2, 5. Changing the sign of Y changes the sign of $`\lambda`$. At zero the pointwise choice $`b^0`$ has no entropy cost.

For explicit starting data take $`p_*=(4,3,2,1)/10`$. Form the three moments, under a probability vector p on four letters, of $`\log(4p_i)`$. These are local analytic coordinates at $`p_*`$. Indeed, adding the sum of the entries as zeroth moment, the derivative rows are the values at $`s_i=\log(4p_i)`$ of

```math
                  1,\quad s,\ s^2,\ s^3
        \quad\text{each polynomial replaced by itself plus its derivative}.
```

This triangular change preserves the nonzero Vandermonde determinant. Fix C and V from $`p_*`$, let $`b_-`$ be its value of $`\sqrt V E U^3/6`$, and take $`b_+=b_-+G`$ for sufficiently small fixed positive G. Equivalently we may prescribe the three moments of U with these C and V held fixed.

For each of the three vertices in (1) choose the four-letter laws $`p^\pm`$ near $`p_*`$ having

```math
                  E_\pm U=\pm\lambda u,\qquad E_\pm U^2=1,
                  \qquad E_\pm U^3=6b/\sqrt V .
```

An output is a fair sign and a position modulo four. An input chooses a vertex and a shift j modulo four. Conditional on sign, use the corresponding law shifted by j, except on the minus sign of the **second** vertex, where the shift is $`j+1`$. Q is uniform. Uniform shifts in any type give Q. The common row mean is C, so the mutual information at any input P is $`C-D(PW\Vert Q)`$; all positive mixtures of the three uniform-shift laws achieve capacity. F is the sign, and the correlations and third moments are exactly as required.

The row rank is seven: at $`\lambda=0`$ on each nonconstant Fourier mode the shift families of the first two types give independent sign vectors, proportional to $`(1,1)`$ and $`(1,i^j)`$ with j now the nonzero frequency, up to conjugation. The corresponding Fourier coefficients of $`p_*`$ are nonzero. The constant mode contributes one. This minor bound persists for small $`|\lambda|`$, uniformly in a, while the sign always gives a null vector. Thus there is no extra public direction. All rows are distinct at zero and remain so. This construction proves the coding consequence given Theorem 1.

### 3. Public estimates on an extreme face

For the upper bounds use only actions satisfying

```math
              b=b^0(X), \qquad g(X)\le u\le (1+a)g(X).              \tag{8}
```

In particular $`uX`$ is bounded by two. Write $`\mathcal G_t`$ for the public filtration, and $`V_t=Y_t+\lambda\int_0^t m_s ds`$ for its Brownian innovation. In the proof V now denotes this process. We establish, uniformly in (8), t and T, with $`\|\,\|_p`$ denoting ordinary probability norms,

```math
 \begin{split}
 \|\widehat{H(X_t)}_t\|_p+\|\widehat{J(X_t)}_t-2A\|_p
     &\le C\lambda\sqrt p \qquad(2\le p\le c/\lambda^2),\\
 \|\widehat{H(X_t)}_t-\lambda L_t\|_p
     &=o(\lambda\sqrt p)\quad(a+\lambda\sqrt p\to0),\qquad
 L_t=\int_0^t q_{t-s}\,dV_s .
 \end{split}                                                        \tag{9}
```

Treating the two jumps of H by a pointwise derivative bound all the way to zero lag could spoil the scale. We give the estimates in some detail.

For smooth f with bounded derivatives and at most polynomial growth, and also for $`f=x^2`$, use

```math
 \widehat{f(X_t)}_t-\gamma f
  =\lambda\int_0^t
   \left[\widehat{(f'_w(X_s)-X_s f_w(X_s))u_s}_s
                      +m_s\widehat{f_w(X_s)}_s\right] dV_s,
       \qquad f_w=T_w(f-\gamma f),\quad w=t-s.                      \tag{10}
```

For clarity, the public law is equivalent to Wiener law on finite intervals by bounded drift. Its Brownian representation with respect to V follows by the density ratio rule: represent the density and the density times a terminal test as conditional-expectation martingales under Wiener law; their ratio has only the innovation integral by localization, then by isometry for square-integrable tests. To find the integrand pair $`f(X_t)`$ with simple public stochastic integrals against V. The backward martingale of f in the full filtration has diffusion coefficient $`f'_w`$ on B. Pairing its bracket with W and using the drift $`\lambda(m_s-u_s X_s)`$ gives (10). Use predictable versions in integrands.

We use

```math
      \left\|\int h_s\,dV_s\right\|_p^2
                     \le(p-1)\int\|h_s\|_p^2ds .
```

This follows by Itô's formula for the p-th absolute moment of the integral and Hölder, differentiating the $`2/p`$ power, with localization. For $`f=x^2`$ in (10), the integrand inside brackets is bounded by
$`C e^{-w}(1+\widehat{X_s^2}_s)`$
by (8). Hence for $`p\le c/\lambda^2`$

```math
                       \sup_t\|\widehat{X_t^2}_t\|_p\le C             \tag{11}
```

by absorption, since the supremum is finite by ordinary Jensen. For bounded smooth Lipschitz f with bounded higher derivatives, the bounds

```math
 |f'_w|\le C_f e^{-w/2},\qquad
 |f_w(x)|\le C_f e^{-w/2}(1+|x|)
```

and (11) give $`O_f(\lambda\sqrt p)`$ for the left side of (10). The constant can be taken proportional to the Lipschitz constant. In particular this applies to a smooth majorant of each fixed bounded interval.

For any such fixed smooth f the bracket in (10) can be replaced, to error $`o(\lambda\sqrt p)`$ **in the result**, by

```math
                Q_w(f)=\int g(x)(f'_w(x)-x f_w(x))d\gamma(x)
                       =\varphi(1)(f_w(1)-f_w(-1)) .                \tag{12}
```

Indeed the term multiplied by m is small by (8) and the projection estimate just proved. Replacing u by g costs $`O_f(a e^{-w/2})`$. At each fixed w the remaining function of X is bounded, compactly supported and smooth except at the endpoints of the interval. Its projected deviation from its mean tends to zero in p-norm by the same smooth estimate, approximating above and below by smooth functions of arbitrarily small mean gap. The bound $`C_f e^{-w/2}`$ permits integration of squared norms. This proves the replacement uniformly along the indicated limits.

**One unit with a bounded drift.** The following change of measure will also be used for the converse. On an interval $`[s,t]`$ of bounded length suppose

```math
     dY'=dW-\lambda v\,dt,\qquad |v|\le4 ,
```

where $`d[B,W]=\lambda u\,dt,\ |u|\le2`$; no compact support of u is needed here. Use the measure $`\bar P`$ obtained by the exponential of $`\int_s^t\lambda v\,dW`$ with its half-variance subtracted. Before s nothing changes. Under $`\bar P`$, the increments of $`Y'`$ form a Brownian motion and X has added drift $`\lambda^2 u v`$. Write $`L_r^0`$ for the density of the original law relative to $`\bar P`$ on the history through $`r\in[s,t]`$. This density is the exponential of $`-\lambda\int_s^r v\,dY'`$ with half-variance subtracted. Let D be a nonnegative density relative to $`\bar P`$, bounded by $`e^l`$, $`l\ge1`$, measurable in an initial public history through s and these new increments. With $`E_D`$ denoting expectation under this tilt,

```math
 \begin{split}
 \|L_r^0-1\|_{L^2(D\bar P)}&\le C\lambda\sqrt l\quad
                                      (\lambda^2 l\le1),\\
 D_{\rm KL}(\operatorname{law}_{D\bar P}(X_{[s,t]})
          \Vert\operatorname{law}(\text{ordinary OU from the tilted start}))
                    &\le C\lambda^2 l .                             \tag{13}
 \end{split}
```

The constants can depend on the length bound. For the first line the subgaussian bound for the stochastic integral and $`|e^x-1|\le |x|(1+e^x)`$ give
$`\|L_r^0-1\|_{L^p(\bar P)}\le C\lambda\sqrt p\,e^{C\lambda^2 p}`$.
Use Hölder with $`p=2(l+1)`$ and the density bound. For the second, conditional on the whole initial history only its public part enters the initial likelihood. The later likelihood martingale is a stochastic integral against $`Y'`$ since the future increments are Brownian in the full filtration. Its stochastic logarithm has integrand $`\alpha`$ satisfying $`E_D\int\alpha^2\le2l`$, by the entropy chain rule or Itô applied to the density times its logarithm, localizing off zero. Thus under the tilt X has extra drift
$`\lambda^2uv+\lambda u\alpha`$.
The entropy bound follows by removing this drift and projecting to X. Explicitly one can stop adding the drift at accumulated squared drift M, continue X as ordinary OU with the same driving Brownian motion, and remove the stopped drift by the exponential change of measure. The entropy is at most half the expected stopped energy; let M tend to infinity by lower semicontinuity. Under the tilted starting law, the conditional distribution of $`X_s`$ given the initial public history is unchanged from the original one, because the likelihood at s is public.

**A small support estimate.** Suppose now (8) holds. Take $`|f|\le1`$ supported on a subset of $`[-2,2]`$ of Lebesgue measure at most $`\eta\le1`$. We claim

```math
        \|\widehat{f(X_t)}_t-\gamma f\|_p
                  \le C(\sqrt\eta\,\lambda\sqrt p+\lambda^2p)
                   \qquad (2\le p\le c/\lambda^2).                   \tag{14}
```

For $`s=(t-1)_+`$, put $`h=t-s`$ and $`R=\widehat{(T_h f)(X_s)}_s`$. If $`s=0`$, $`R=\gamma f`$. Otherwise $`T_1 f`$ has Lipschitz constant $`O(\eta)`$ by its normal density, so the smooth estimate already controls $`R-\gamma f`$. In either case $`|R|\le C\eta`$.

Apply (13) with $`Y'=Y,\ v=u X`$, and D the normalized indicator of any public event E at t, of positive reference probability q. Write $`l=\log(e/q)`$. Under ordinary OU from the tilted start, the terminal support probability is at most $`C\eta`$, since either $`h=1`$ or the starting law is $`\gamma`$. The terminal expectation of f there equals $`E_D R`$. For two laws of relative entropy d, their square-root densities are at distance at most $`\sqrt d`$ in second norm. Consequently if a test is bounded by one and supported on a set of reference mass r, the change of mean is at most $`2\sqrt{rd}+d`$, by expanding the square. Thus

```math
       |E_D(f(X_t)-R)|\le C(\sqrt\eta\,\lambda\sqrt l+\lambda^2 l),
       \qquad E_D f(X_t)^2\le C(\eta+\lambda^2 l).
```

By Cauchy and the first line of (13) the first bound holds also with $`L_t^0`$ inserted for $`\lambda^2 l\le1`$. If the actual probability p' of E is at least $`e^{-c_0/\lambda^2}`$, then $`p'\le C\sqrt q`$ by the second moment of the density. With $`c_0`$ small, $`p'/q=E_D L_t^0`$ lies between $`1/2`$ and 2 by (13). This bounds the absolute actual conditional mean of $`f(X_t)-R`$ on E by

```math
             C\left(\sqrt\eta\,\lambda\sqrt{\log(e/p')}
                                      +\lambda^2\log(e/p')\right).
```

For smaller $`p'`$ the bound holds trivially with an enlarged constant. Applying it to the two one-sided tail events of the projected difference gives (14): at level $`C(\sqrt\eta\,\lambda\sqrt r+\lambda^2 r)`$, $`r\ge1`$, each tail is at most $`e^{-r}`$, and integration gives the asserted norms.

Smooth H or J in bands of total width at most $`\eta`$ about the discontinuities and the origin, keeping the functions bounded. Their means need not be preserved, since all projections in this argument are centered. For a fixed smoothing, the smooth bound and (14) give the first line of (9). For the second, replacing H by such a smooth function in (12) changes the kernel by $`o_{\eta\to0}(1)`$ in $`L^2(dw)`$: pointwise convergence for positive w and domination by $`C\min(1,e^{-w/2})`$ follow directly from the two normal laws. The kernel for H is q. Apply (14), take $`a+\lambda\sqrt p\to0`$ first, then $`\eta\to0`$. Since deterministic Brownian integrals have p-norm at most $`C\sqrt p`$ times the kernel norm, this proves (9).

### 4. Compensating with the public record

Set $`P_t=\widehat{H(X_t)}_t`$, $`J_t^0=\widehat{J(X_t)}_t`$. With the current public projections fixed, choosing

```math
 u_t=g(X_t)\left(1+a/2+(a/2)r_t\operatorname{sign}(X_t)\right),
                       \quad -1\le r_t\le1
```

with public $`r_t`$ puts $`m_t`$ in the interval centered at $`(1+a/2)P_t`$ of radius $`a J_t^0/2`$. The distance to zero is

```math
             M_t=\big((1+a/2)|P_t|-a J_t^0/2\big)_+ .              \tag{15}
```

No fixed-point assumption is needed. On a deterministic mesh, compute the minimizing r from the projections at the **left endpoint** of each cell (choose zero in a tie if possible) and hold r there. Construct X first and W by integrating $`\lambda u`$ against B and the complementary coefficient against an independent Brownian motion. This gives (8) recursively, with both X and its indicator admissible in the predictable controls.

For either $`f=H,J`$, the public projections are uniformly continuous in second norm, uniformly over these constructions. Indeed on $`[s,t]`$ their increment is the sum of the projected difference $`(T_{t-s} f-f)(X_s)`$ at s and the integral in (10) from s to t. The former tends to zero by stationarity. The latter has second moment bounded by

```math
              C\lambda^2\int_0^{t-s}(1+\|(T_w f)'\|_{L^2(\gamma)}^2)\,dw
```

by (8). The integral tends to zero since the full integral of the squared derivative equals the centered variance, by the OU energy identity (differentiate $`\int (T_w f)^2 d\gamma`$ and integrate). This argument also extends (10) to these f by approximation. Hence $`|m_t|`$ differs from $`M_t`$ by an error tending to zero in second norm as the mesh tends to zero, since both the chosen and the minimizing costs change by at most the endpoint perturbations times a fixed constant. All estimates below on $`M_t`$ are uniform over the mesh; pass to the infimum for each T before taking any parameter limit.

By (9), nonzero $`M_t`$ requires $`|P_t|\ge c a`$ or $`J_t^0<A`$, with total probability at most $`C e^{-c a^2/\lambda^2}`$ by using moments of order a small multiple of $`a^2/\lambda^2`$ or a trivial bound. Cauchy with the fourth norm of $`P_t`$ proves the upper bound in (5).

For $`k\to k_0<\infty`$, (9) replaces $`M_t/\lambda`$ in second norm by $`(|L_t|-k_0 A)_+`$ to $`o(1)`$, uniformly. The Gaussian variance of $`L_t`$ is $`\sigma_t^2\le\sigma^2`$, giving the upper bound in the first line of (6). For $`k\to\infty,\ a\to0`$, (9) with $`p=k^2`$ gives, for each fixed $`\epsilon>0`$ and all small parameters,

```math
            M_t\le (|\lambda L_t|-(A-\epsilon)a)_+
                         +(|E_t|-\epsilon a/2)_+,
             \qquad \|E_t\|_{k^2}=o(a).                              \tag{16}
```

Indeed take $`E_t`$ to dominate the absolute approximation errors in the center and radius of (15), using $`\|P_t\|_{k^2}=O(a)`$. The second term has second moment at most $`a^2 e^{-\omega(k^2)}`$, meaning that the negative log after division by $`a^2`$, divided by $`k^2`$, tends to infinity. Use the Gaussian upper tail in the first term, multiply by $`\lambda^2/2`$, and let $`\epsilon\downarrow0`$. This proves the remaining upper bound, without a polynomial loss in $`\lambda`$ inside the normalized logarithm.

### 5. A tilt that cannot be compensated

First we prove the positive lower bound in (5), allowing all controls (1). For a large fixed K take the public weight

```math
                  Z_t=\exp((K/\lambda)Y_t-K^2t/(2\lambda^2)),
                  \qquad \Pi_t f=E[Z_t f(X_t)] .
```

We use $`\Pi_t`$ also for expectations involving the action. For fixed $`T\le1`$, the second moments of $`Z_t`$, even times any fixed polynomial in $`X_t`$ in absolute value, are bounded by $`e^{C_K/\lambda^2}`$ uniformly up to T. Indeed Y differs from W by a drift bounded in absolute value by $`2\lambda\int_0^T|X_s|ds`$ after integration. Use Gaussian marginals, Jensen and Hölder. The same argument with the Brownian maximum justifies localization below. With $`\mathcal L f=(f''-xf')/2`$, Itô gives

```math
        \Pi_t f-\gamma f=\int_0^t\Pi_s
             \{\mathcal L f+K u_s(f'-x f)\}\,ds .                   \tag{17}
```

In particular $`\sup_{t\le T}|\Pi_t1-1|\le e^{C_K/\lambda^2}\sqrt{D_T}`$ by the public projection defining m. Fixed factors and inverse powers of $`\lambda`$ are absorbed by increasing $`C_K`$.

At a point x write

```math
 u=g(x)+a z\,g(x)+e,\qquad 0\le z\le1,\qquad
                       |e|\le (2/G)|b-b^0(x)| .                    \tag{18}
```

Indeed write the action as a convex mixture of the top with one point of the bottom interval. The representation can be chosen measurably. Whenever $`|f'-x f|\le C_f|1-x^2|`$, the error from dropping e in (17) is bounded by $`e^{C_{K,f}/\lambda^2}\sqrt{D_T}`$ by Cauchy, (18) and the moment bounds.

Choose a bounded twice continuously differentiable $`f_0`$ equal to $`e^{(x^2-1)/2}`$ on $`[-1,1]`$, at least one outside and constant sufficiently far on each side, with $`\gamma f_0<1`$. For example integrate its positive derivative beyond 1 with a smooth cutoff in a sufficiently short interval, then reflect. Thus $`f_0'-xf_0=0`$ inside and the preceding error bound applies, by vanishing at the endpoints. Also $`f_0\ge1-C(1-x^2)_+`$. Let $`f_1`$ be smooth and bounded, equal to x through $`[-1,1]`$ and of compact support. Its corresponding derivative difference is $`1-x^2`$ inside, and the same error bound applies. Both generators are bounded.

If $`D_T<e^{-C'/\lambda^2}`$ with $`C'`$ sufficiently large after choosing K, all the errors just estimated are $`o(1)`$. From (17) for $`f_0`$, on a fixed sufficiently short interval $`[0,T]`$, $`\Pi_t f_0\le 1-c_0`$ for some $`c_0>0`$. Here T is chosen from $`\gamma f_0`$ and $`\|\mathcal L f_0\|_\infty`$, independently of K. Since $`\Pi_t1=1+o(1)`$, this forces $`\Pi_t(1-x^2)_+\ge c_1>0`$. But (17) for $`f_1`$ now gives

```math
                \Pi_T f_1\ge\gamma f_1-2T\|\mathcal L f_1\|_\infty
                                    +K T c_1-o(1),
```

impossible for large fixed K. Indeed the bottom coefficient in (18) is at least one. This proves (5) by the fixed-horizon lower bound in (3).

### 6. Tests at the compensation scale

It remains to prove sharp lower bounds in (6). Use any fixed horizon T; constants in this and the next section may depend on T. Consider **arbitrary** actions and use (18) at $`x=X_s`$. To have a bounded reference drift even off the faces, define

```math
 v_s=u_s X_s{\bf1}_{|X_s|\le2},\qquad
 Y'_t=W_t-\lambda\int_0^t v_s ds,\qquad
 Z_t(Y')=\int_0^t q_{t-s}dY'_s .
```

Use the reference $`\bar P`$ and densities $`L_s^0`$ in (13) on $`[0,T]`$, so that $`Z_t(Y')`$ is normal of variance $`\sigma_t^2`$ under $`\bar P`$. In this and the next section Z denotes this convolution, not (17)'s weight. In the actual public test use **Y**. Since outside $`[-2,2]`$ we have $`|u_s X_s|\le C_G |b_s-b^0(X_s)||1-X_s^2|`$, uniformly in t

```math
             E|Z_t(Y)-Z_t(Y')|\le C_T\lambda D_b .                 \tag{19}
```

When an unbounded factor $`u_t X_t`$ occurs beside a bounded test, its part on $`|X_t|>2`$ costs $`O_T(D_b)`$ after integration in t. On the rest it is bounded by four.

For a smooth bounded test F with bounded derivative, an exact identity under the reference law is

```math
 \begin{split}
 E[F(Z_t(Y'))H(X_t)]
   =\lambda\int_0^t q_w\,
     \bar E\!\left[F'(Z_t(Y')) L_s^0
                      (u_s h'_w(X_s)-v_s h_w(X_s))\right]ds,
                   \quad w=t-s .                                  \tag{20}
 \end{split}
```

Indeed $`L_s^0 h_{t-s}(X_s)`$ is a martingale for $`0\le s\le t`$ by the density rule. Its bracket rate with $`Y'`$ is
$`\lambda L_s^0(u_s h'_{t-s}(X_s)-v_s h_{t-s}(X_s))`$.
The martingale of F under the reference has integrand $`q_{t-s}`$ times the conditional expectation of $`F'`$. At time zero the product expectation vanishes. This proves (20); the terminal limit follows also by boundedness of H and the integrable bound $`|h'_w|\le C_T w^{-1/2}`$ for $`0<w\le T`$.

We describe a common evaluation of (20) and (18) for two regimes. Set $`I=[0,T]`$ in the first regime and $`I=[T-1,T]`$, $`T>1`$, in the second.
* **Bounded k.** Use a fixed smooth F of compact support; assume $`D_b=O_T(\lambda^4)`$. Put $`p_t=1`$, $`r=1`$.
* **Growing k with $`a\to0`$.** Fix $`b_0>A`$. Use $`F(x)=\psi(k(x-b_0 k))`$, with $`\psi`$ a fixed smooth nondecreasing function, zero up to zero and one from 1 on. Put $`p_t=\bar E F(Z_t(Y'))`$, $`r=k`$, and assume

```math
        D_b\le \lambda^4 e^{-J_0 k^2},\qquad
                          J_0>b_0^2/(2\sigma_{T-1}^2).             \tag{21}
```

This assumption is needed only in proving the lower bound with exponent $`J_0`$.

Write $`p_*=\int_I p_t dt`$. In the second case uniformly on I,

```math
 p_t\asymp_T k^{-1}e^{-b_0^2 k^2/(2\sigma_t^2)},\qquad
 \sigma_t^2\bar E F'(Z_t(Y'))=(b_0 k+O_T(1/k))p_t .                \tag{22}
```

Use normal tails at $`b_0 k`$ and $`b_0 k+1/k`$, and normal integration by parts. In both cases $`D_b/(\lambda^2 p_*)=O_T(\lambda^2)`$.

For brevity write $`Z_t'=Z_t(Y')`$. We claim

```math
 \begin{split}
 \int_I E[F(Z_t(Y))u_t X_t]\,dt
    &\ge \int_I\left\{\lambda\sigma_t^2\bar E F'(Z_t')
                                  -a A\bar E|F(Z_t')|\right\}dt
                          -o(\lambda r p_*),\\
 \int_I E F(Z_t(Y))^2dt
    &=\int_I\bar E F(Z_t')^2dt+o(p_*).
 \end{split}                                                       \tag{23}
```

All the errors are for the designated regime, with the test or its fixed data held fixed. In particular, it is not enough here to estimate rare test probabilities to absolute error $`o(1)`$.

Here are details. For the growing regime normalize F or $`F'`$ on $`Z_t'`$ by its reference mean and use it as D in (13). Both nonnegative densities are bounded by $`\exp(C_T r^2)`$ by (22). For the bounded regime split into positive and negative parts as needed; one may use as densities $`(1+G_t)/\bar E(1+G_t)`$ with $`G_t`$ any of these bounded nonnegative parts, and subtract the constant contribution. The estimates then have uniform constants even for $`t\downarrow0`$. Also $`F^2\le F`$ in the growing regime. Under each such tilt the start is $`\gamma`$, and for any time $`s\le T`$:
* Replacing $`L_s^0`$ by one costs $`O_T(\lambda r)`$ for a bounded integrand, per unit bound.
* The marginal law of $`X_s`$ differs from $`\gamma`$ by $`O_T(\lambda r)`$ in total variation. On the strip $`||X_s|-1|\le\lambda^2`$ the mass is $`O_T(\lambda^2 r^2)`$, by (13) and the square-root density bound used for (14). The same strip estimate holds with the density $`L_s^0`$ inserted by Cauchy.

In (20), first take $`w\ge\epsilon`$ for any fixed positive $`\epsilon`$. The term with e from (18) can be dropped to error $`o(r p_*)`$ **before** the outside factor $`\lambda`$, integrated in t and s. On the strip use the preceding bounds, with $`\bar E |F'(Z_t')|\le C_T r p_t`$. Off the strip bound $`F'`$ by $`C r`$, then return to the original measure at s via $`L_s^0`$. The cost is at most $`C_{T,\epsilon} r D_b/\lambda^2`$, since $`|1-X_s^2|\ge\lambda^2`$ there. Dropping $`azg`$ costs $`O_{T,\epsilon}(ar p_*)`$. With u now replaced by g in the integrand, use the two replacement estimates above. Its unweighted mean in the X-coordinate is

```math
                   \int g(h'_w-xh_w)d\gamma=q_w .
```

The part with $`0<w<\epsilon`$, both before and after these replacements, costs at most $`C_T\sqrt\epsilon\,r p_*`$, by the supremum derivative bound and (13). Taking the limit first for fixed $`\epsilon`$ and then letting it decrease proves the first term on the right of (23).

For the terminal factor in (18), the $`azg`$ contribution times $`X_t`$ gives the lower bound

```math
 -a\,E\left[
     F(Z_t')_+(-H(X_t))_+ +(-F(Z_t'))_+ H(X_t)_+\right] .
```

Each signed half of H has positive-part mean A under $`\gamma`$, so this yields the second term in (23) up to $`O_T(a\lambda r p_*)`$ after integration. The terminal e contribution on the strip costs $`O_T(\lambda^2 r^2 p_*)`$, and off the strip $`O_T(D_b/\lambda^2)`$ using $`|x|\le C|1-x^2|/\lambda^2`$ there. Both are $`o(\lambda r p_*)`$. The second line of (23) for $`Y'`$ follows by replacing $`L_t^0`$ by one under the same estimates. Finally (19), the bounded truncation there and the $`O(r)`$ Lipschitz constants of F and $`F^2`$ cost $`O_T((1+r\lambda)D_b)`$ in total. This proves (23) for the **public** tests.

### 7. Taking the two lower bounds

When $`k\to k_0<\infty`$, for each fixed T it suffices to consider controls with $`D_T=O_T(\lambda^4)`$, by the upper bound already established. Testing the projection of $`u_t X_t`$ against $`\lambda F(Z_t(Y))`$ and using (23) gives

```math
 \liminf_{\lambda\downarrow0}\frac{\Delta(\lambda,a)}{\lambda^4}
 \ge \frac1T\int_0^T
       E\left[\sigma_t N F(\sigma_t N)-k_0 A|F(\sigma_t N)|
                                       -\tfrac12 F(\sigma_t N)^2\right]dt .
```

Here we used $`\sigma_t^2 E F'(\sigma_t N)=E[\sigma_t N F(\sigma_t N)]`$. Let T tend to infinity. The pointwise maximizing test is
$`\operatorname{sign}(x)(|x|-k_0 A)_+`$;
compact smooth tests approximate it in second norm for $`N(0,\sigma^2)`$. This gives the first lower bound in (6).

In the growing regime choose any $`J_0>A^2/(2\sigma^2)`$. Fix $`b_0>A`$ close enough to A and T large enough for (21)'s strict inequality. If (21)'s first inequality fails, the desired horizon bound $`D_T\ge\lambda^4 e^{-J_0 k^2}`$ is automatic. Otherwise (22)–(23) give

```math
 \int_I E[F(Z_t(Y))m_t]\,dt\ \ge\
         (b_0-A-o(1))\lambda k p_*,
           \qquad \int_I E F(Z_t(Y))^2\,dt\le(1+o(1))p_* .
```

By Cauchy, $`D_T\ge c_T\lambda^4 k^2 p_*`$, above $`\lambda^4 e^{-J_0 k^2}`$ for all sufficiently small parameters by (22). This finite-horizon lower bound proves the second line of (6) after decreasing $`J_0`$. The convolution test uses only the actual output, even though its expectation was calculated with a different, truncated signal. Neither a Gaussian restriction on the control nor conditioning the controller on a future tilt was used.
