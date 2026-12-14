# Causal noise design at a variance crossover
## A Brownian signal with imperfect prediction beats every jointly Gaussian pair

*Research draft. The continuous problem and the comparison with Gaussian laws are independent of coding. The coding application uses [S] and [P]. No external verification or priority claim.*

> **导读**　给出一个外观完全像布朗运动的信号，既要跟住一个正在变化的分数，又不能让人太容易据此预测分数是否越过门槛。信号可使用当下和过去的信息，不能预知分数未来的噪声。
>
> 若只看联合高斯策略，给分数添一点独立噪声就够了。真正的最优量级不同。我们让预测误差集中在两个门槛附近，又不能集中得太猛，否则调整误差的代价会超过收益。平衡这两项得到一个 $`2/3`$ 次幂。这个问题也刻画一族反馈信道从方差相等到方差不等的过渡。

### 1. The signal problem and results

Let $`\gamma,\varphi,\Phi`$ denote standard normal law, density and distribution function. Use

```math
          H(x)=x{\bf1}_{|x|\ge1},\qquad
          d_\infty=\tfrac12\int H^2\,d\gamma=\varphi(1)+1-\Phi(1).
```

Consider couplings on $`[0,T]`$ with a common filtration:

```math
 \begin{split}
     X_0&\sim\gamma,\quad dX_t=-X_t\,dt/2+dB_t,\\
     Z_0&=0,\qquad \operatorname{law}(Z)=\mathcal W .
 \end{split}                                                         \tag{1}
```

Here B is Brownian **in the common filtration**, $`X_0`$ is known initially, and Z is continuous and adapted. The symbol $`\mathcal W`$ denotes standard Wiener law. In particular Z is Brownian in its own filtration, but we do not ask that it be Brownian or even a semimartingale in the common one. The causality convention is one-sided; compare [Acciaio, Backhoff-Veraguas and Zalashko, Lemma 2.6](https://doi.org/10.1016/j.spa.2019.08.009). The initial score here is also available. The cost below involves a conditional prediction, not just expectation of a fixed path functional.

Write $`\mathcal Z_t`$ for the information in Z through t, use
$`\langle f\rangle=T^{-1}\int_0^T E f_t\,dt`$, and set

```math
 \begin{split}
 \mathcal L_T(X,Z)&=E[X_T Z_T]+\tfrac12\int_0^T E[X_t Z_t]\,dt,\\
 \delta_T&=1-\mathcal L_T(X,Z)/T,\qquad
 \widehat H_t=E[H(X_t)\mid\mathcal Z_t],\\
 d_T(k)&=\inf\{\ k\delta_T+\tfrac12\langle\widehat H^2\rangle\ \},
               \qquad d(k)=\sup_{T>0} d_T(k),\qquad k>0 .            \tag{2}
 \end{split}
```

The infimum uses all laws (1). Write $`d^{\rm G}(k)`$ for the analogous value with X and Z required jointly Gaussian. Enlarging the filtration while preserving the Brownian property of B costs nothing. Prediction always uses only $`\mathcal Z_t`$.

**Theorem 1.** The function d is nonnegative, concave, nondecreasing and bounded above by $`\min(k,d_\infty)`$, with

```math
        0\le d(k)-d_T(k)\le C(1+k)/T .
```

As $`k\to\infty`$,

```math
 \boxed{\displaystyle
        d_\infty-d(k)\asymp k^{-2/3},\qquad
        d_\infty-d^{\rm G}(k)\asymp k^{-1}.}                         \tag{3}
```

The corresponding constants are absolute. In particular Gaussian couplings are strictly suboptimal for all sufficiently large k.

**Theorem 2.** Let $`\Delta`$ be the third-coefficient deficit of [P, *A quadratic price for a weak output direction*](a-quadratic-price-for-a-weak-output-direction.md), §§1–2, in its segment case

```math
      \mathcal A=\{(b_-+a(b_+-b_-),\,\lambda a):0\le a\le1\}
```

with $`b_+-b_-`$ bounded above and away from zero. Suppose

```math
          \lambda\downarrow0,\qquad
             \theta/\lambda^2\longrightarrow k\in(0,\infty).
```

Then

```math
                          \Delta/\lambda^2\longrightarrow d(k).      \tag{4}
```

For the channel interpretation, take fixed finite discrete memoryless channels, fixed blocklength coding, noiseless feedback and no input cost. Assume a full-support capacity-achieving input, nonsingularity (two distinct positive entries in a column) and common positive dispersion V on the capacity-achieving input laws, with unequal row variances. For $`I=\log(W_x(y)/Q(y))`$ at capacity output Q, $`U=(I-C)/\sqrt V`$, solve $`W\ell=(E_x U^2-1)_x`$ orthogonally in $`L^2(Q)`$ to the zero-row-mean functions with orthonormal basis F. Set

```math
     \theta=\sqrt V\|\ell\|_2/2,\quad
     b=\sqrt V E_P[U^3/6-U\ell/2],\qquad c=E_P[U F]
```

as P runs over capacity-achieving laws, with joint probabilities $`P(x)W_x(y)`$. The image $`(b,c)`$ is to be the above segment, possibly **after projection** when every projected action lifts with discarded coordinates zero. By [S, *A free signal in the third term of a feedback code*](a-free-signal-in-the-third-term-of-a-feedback-code.md), Theorem 1, and [P, §5], for average or maximal error $`\varepsilon\in(0,1)`$, with any positive integer list bound D,

```math
 \begin{split}
 \log(M^*/D)&=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
       +\left[\tfrac12+2\varphi(1)(b_+-b_-)+\theta+\theta^2/2-\Delta\right]\log n
       +o(\log n).
 \end{split}
```

Here $`M^*`$ counts equiprobable messages and logs are natural. The blocklength limit is **first**, then the limit in (4), then (if desired) large k. In [P, (15)–(17)] the binary row perturbation $`\xi`$ gives $`\theta`$ with strictly positive right derivative at zero, while $`\lambda`$ is the flag parameter times a smooth factor positive near zero. Thus one fixed alphabet size realizes every k in (4). At $`\theta=0`$ the same family has a quartic deficit by [P, (19)]. The main point here is the transition on the scale $`\theta\asymp\lambda^2`$, not an interpolation formula at non-small parameters.

### 2. Prediction and resetting

All projections in (2) can be taken in $`L^2(dt\,d\Pr)`$ onto the public predictable functions. Indeed the natural Brownian filtration, completed as usual, has $`\mathcal Z_{t-}=\mathcal Z_t`$ off time zero. Equivalently one can test against step functions with bounded continuous tests of finitely many Z values through the left endpoints; the conditional identity at almost all times follows by using rational times and a countable generating family of tests.

Let $`m_t=E[X_t\mid\mathcal Z_t]`$. Since the conditional mean of X in the common filtration propagates by $`e^{-t/2}`$ over a length t, $`e^{t/2}m_t`$ is a martingale. In the Brownian filtration it has the representation

```math
             dm_t=-m_t\,dt/2+v_t\,dZ_t,\qquad m_0=0 .              \tag{5}
```

For this standard representation, one can approximate the terminal value in mean square by spans of exponentials of imaginary linear combinations of Brownian increments on finite grids. The martingales of those exponentials have the representation by the Brownian characteristic function and Itô's formula. Use the isometry and density by uniqueness of Fourier transforms.

By the product rule applied in this filtration to $`m Z`$ and $`m^2`$,

```math
 \mathcal L_T/T=\langle v\rangle,\qquad
      2\delta_T+E m_T^2/T
           =\langle(X-m)^2\rangle+\langle(1-v)^2\rangle .           \tag{6}
```

Localization is harmless by square integrability of the representing martingale, or one may compute terminal second moments by the isometry. In particular $`\delta_T\ge-1/(2T)`$. The independent choice of Z gives $`d_T\le k`$, and $`Z=B`$ gives $`d_T\le d_\infty`$.

On splitting at a fixed time, $`\mathcal L_T`$ adds over the intervals with Z restarted at its current value (taken as the new zero). The starting-value terms cancel by the conditional mean of X. In the second part predicting only from the new segment cannot increase the squared norm of the predictor. Thus $`T d_T(k)`$ is superadditive. It follows that $`d_T(k)\to d(k)`$ at infinity by subdivision with an arbitrary fixed piece and bounded remainder. The same applies under the Gaussian restriction. Concavity comes from infima of affine functions followed by the limit, and (6) gives monotonicity in that limit.

Here is the reverse estimate up to a boundary cost. Repeat independent copies of a length-T policy. For the true score concatenate their driving Brownian increments, starting with a standard normal independently. Keep the public Z increments of each copy, using its own independent initial score internally. Causality holds by using the filtrations successively, and the concatenated public signal still has Wiener law. In one piece with elapsed time t, let $`X^0`$ denote the copy's internal score. Then

```math
 \|X_t-X^0_t\|_2\le 2e^{-t/2},\qquad
              \|H(X_t)-H(X^0_t)\|_2\le C e^{-t/6}.                  \tag{7}
```

For the second assertion, if $`x,x'`$ are in different regions relative to $`|x|=1`$, the difference of the H values has size at most $`1+|x-x'|`$. The probability of different regions is at most $`C u+E|X_t-X^0_t|^2/u^2`$ for any $`u>0`$, by the normal marginal. Take $`u=e^{-t/3}`$. In general this proves a bound of order $`\|X_t-X^0_t\|_2^{1/3}`$ for that norm when the scores have standard normal marginals.

In $`\mathcal L`$ the cost of this replacement on a piece is bounded by an absolute constant by pairing with the local Z of norm $`\sqrt t`$. In the integrated squared prediction it is also bounded: apply contraction of conditional expectation, (7) and Cauchy–Schwarz. The copy's prediction uses only the local Z history even if all preceding Z data are given, by independence. This proves the asserted horizon bound on taking many copies and then approaching the infimum.

### 3. Gaussian pairs

Write

```math
    G(r)=\tfrac12 E\left(E[H(rU+\sqrt{1-r^2}\,U')\mid U]\right)^2,
                      \qquad 0\le r\le1 ,
```

with independent standard normals $`U,U'`$. Then

```math
       d^{\rm G}(k)=\min_{0\le r\le1}\big(k(1-r)+G(r)\big).          \tag{8}
```

For joint Gaussian laws, the forecast given Z history is Gaussian with mean $`m_t`$ and deterministic residual variance $`1-E m_t^2`$, by orthogonal projection. The contribution to the prediction term at t is $`G(\sqrt{E m_t^2})`$. Also $`G(\sqrt u)`$ is convex in $`u\in[0,1]`$: expanding H in orthonormal Hermite polynomials with coefficients $`h_j`$, it is $`\tfrac12\sum_{j\ge1}h_j^2 u^j`$. This identity follows from
$`E[\exp(a(rU+\sqrt{1-r^2}U')-a^2/2)\mid U]=\exp(arU-a^2r^2/2)`$
by comparing powers. The exponential generating functions give an orthogonal basis by taking expectations of two of them and using density of polynomials under the normal law, itself immediate by analytic continuation and Fourier uniqueness. Jensen now gives the lower bound in (8) by
$`\langle v\rangle\le\sqrt{\langle m^2\rangle+1/T}`$
from (6). For the reverse take $`Z=rB+\sqrt{1-r^2}\,B'`$ with independent Brownian $`B'`$. Then $`v=r`$, $`E m_t^2=r^2(1-e^{-t})`$. Pass to the limit.

For $`r\uparrow1`$,

```math
                     G(1)-G(r)\asymp\sqrt{1-r^2}.
```

Indeed it equals one fourth of the expected squared difference of H on two standard normals with correlation $`r^2`$, obtained by resampling $`U'`$. Their midpoint and difference are independent normals, the latter of standard deviation $`\sqrt{2(1-r^2)}`$. Given the difference, crossing a discontinuity requires the midpoint to lie in two intervals of length at most the absolute difference, and elsewhere H has increment bounded by that difference on the same region. Conversely differences between one and two such standard deviations give a crossing at 1 with probability at least a constant times the standard deviation, and a jump of size at least one. Optimizing in (8) gives the second part of (3).

### 4. Why the forecasting loss cannot concentrate on too short a band

We prove for all (1), for $`T\ge1`$,

```math
 d_\infty-\tfrac12\langle\widehat H^2\rangle
      \le C D^{2/5},\qquad
 D=2\delta_T+2/T .                                                   \tag{9}
```

We can suppose D small. By (6), $`D\ge1/T`$. Denote the time-averaged law of m by $`\mu`$ and set

```math
             R(z)=\langle(X-z)_+-(m-z)_+\rangle .
```

By conditional projection $`R\ge0`$, $`R''=\gamma-\mu`$ in distributions and

```math
                \int_{\mathbb R} R(z)\,dz
                      =\tfrac12\langle(X-m)^2\rangle\le D/2 .         \tag{10}
```

For this identity subtract $`(X-m){\bf1}_{m>z}`$ inside the brackets. The result is nonnegative pointwise and integrates to $`(X-m)^2/2`$.

Take an interval I of radius $`w=D^{1/5}`$ centered at 1 or at $`-1`$. Then

```math
             \mu(I)\le Cw+D/w^2\le C' w,\qquad
             |\gamma-\mu|(I^\circ)\le C\sqrt{Dw}.                   \tag{11}
```

The first assertion follows by enlarging the interval by w for X. For the second, take a smooth compactly supported test f in its interior with $`|f|\le1`$. Let

```math
        g(x)=e^{x^2/2}\int_{-\infty}^x
                 (f(y)-\gamma f)e^{-y^2/2}\,dy,\qquad
                    g'-xg=f-\gamma f .
```

Then $`|g|+|xg|\le Cw,\ |g'|\le{\bf1}_I+Cw`$ by integration on the compact range and the Gaussian tail bound outside it. Apply (5) to an antiderivative of g by Itô's formula to obtain

```math
   |\mu f-\gamma f|
       \le \langle |1-v^2|\, |g'(m)|\rangle+Cw/T
       \le C\sqrt{Dw}+Cw/T .
```

Here $`|1-v^2|\le2|1-v|+(1-v)^2`$ and (6) were used. For the boundary term note that $`E|m_T|\le1`$. As $`D\ge 1/T`$, this proves (11) by duality.

If a is the center of I, the deviation of $`R(a)`$ from the average on $`[a-w/2,a+w/2]`$ is at most $`Cw|R''|(I^\circ)`$: take symmetric second differences and use the triangular kernel for the second derivative measure. Thus

```math
           R(a)\le C(D/w+w\sqrt{Dw})\le C D^{4/5}.
```

On the other hand $`R(a)=\langle |X-a|{\bf1}_{\rm cross}\rangle`$ with crossing defined by different sides of a for X and m, by the subtraction in (10). Either choice for ties at m works, since the subtracted term still averages to zero. Hence each of the two crossing probabilities in time average is at most $`Cs+R(a)/s`$, by the bounded normal density of X. Take $`s=D^{2/5}`$. Finally

```math
 2d_\infty-\langle\widehat H^2\rangle
    \le\langle (H(X)-H(m))^2\rangle
    \le C(D+D^{2/5})
```

by optimal prediction and the bound for increments used in (7). This proves (9). Taking the supremum over policies of
$`CD^{2/5}-kD/2+k/T`$
and then sending T to infinity gives $`d_\infty-d(k)\le C' k^{-2/3}`$ for large k.

### 5. A small forecast error turned on near one threshold

We construct couplings with, for all sufficiently small s,

```math
       \delta_T\le C s^{5/2}+o_T(1),\qquad
       d_\infty-\tfrac12\langle\widehat H^2\rangle\ge c s-o_T(1).
                                                                    \tag{12}
```

Constants are absolute; T tends to infinity first along a mesh. Only the jump at $`+1`$ is needed. We will hide a conditional standard deviation s when useful. It costs time of order s to build this uncertainty at a low enough price. Accordingly it is activated when a public proxy is within $`\sqrt s`$ of the jump, not just within s.

**A discrete predictor.** Set $`h=s^3,\ a=e^{-h/2},\ \eta=\sqrt{1-e^{-h}}`$, and take a stationary X as in (1). In this construction write $`X_j=X_{jh}`$ at integer indices j; when using continuous time within a mesh cell we will indicate it. The transition is $`X_{j+1}=aX_j+\eta\xi_{j+1}`$ with fresh standard normal $`\xi_{j+1}`$. Construct standard normal reports $`U_1,U_2,\ldots`$, independent of one another, at the mesh times $`h,2h,\ldots`$, writing $`\mathcal U_j=\sigma(U_1,\ldots,U_j)`$. We maintain

```math
   \operatorname{law}(X_j\mid\mathcal U_j)=N(m_j,p_j),\qquad
   m_0=M_0=0,\quad p_0=1 .
```

Here M will be an additional predictor, used solely to trigger the variance changes. Given the reports through j, let

```math
 \begin{split}
  \chi_j&={\bf1}_{|M_j-1|\le\sqrt s},\qquad
  p_{j+1}=(1-h/s)p_j+(h/s)s^2\chi_j,\\
  p^-&=a^2p_j+\eta^2,\qquad
  r_j=\sqrt{(p^--p_{j+1})/\eta^2}.
 \end{split}                                                       \tag{13}
```

Indeed $`0<p_j\le1`$, and

```math
                 r_j^2=1-p_j+\frac{h}{s\eta^2}(p_j-s^2\chi_j)
                         \ge1-2s .
```

At the next mesh time, use a fresh independent standard normal $`D_{j+1}`$ and set

```math
 \begin{split}
 U_{j+1}&=\frac{\eta r_j}{p^-}(X_{j+1}-a m_j)
                     +\sqrt{p_{j+1}/p^-}\,D_{j+1},\\
 m_{j+1}&=a m_j+\eta r_j U_{j+1},\qquad
 M_{j+1}=a M_j+\eta U_{j+1}.
 \end{split}                                                       \tag{14}
```

The conditional joint normal law given $`\mathcal U_j`$ gives exactly the required report and updated predictor. In particular M is Gaussian; it does not use $`r_j`$.

For fixed s, past an initial deterministic number of steps depending on s, $`p_j\le2s^2`$ and $`|r_j-1|\le Cs`$. Before then $`r_j\le C/\sqrt s`$. Use an overbar for expectation averaged over $`0\le j<J`$. The bounded density of $`M_j`$ for $`jh\ge1`$ gives

```math
 \overline{\chi}\le C\sqrt s+o_J(1),\qquad
 \overline p\le C s^{5/2}+o_J(1),\qquad
 \overline{(1-r)^2}\le C s^{5/2}+o_J(1).                            \tag{15}
```

For p sum the recursion in (13). For r use
$`(1-r)^2\le(1-r^2)^2\le C(p^2/s^2+s^2\chi)`$
and $`p^2/s^2\le2p`$ past the initial steps. Also $`\overline{r^2}=1-\overline p+o_J(1)`$ by telescoping.

**Releasing the reports.** On the cell $`[jh,(j+1)h]`$ use a Wiener increment segment for Z with one Gaussian projection prescribed:

```math
       \frac1\eta\int_0^h e^{-u/2}\,dZ_{jh+u}=U_j .                 \tag{16}
```

Take $`U_0`$ an extra independent normal. The projection is a path functional by integration by parts. To construct the segment take an independent Brownian path on the cell, subtract its regression on the indicated standard normal projection and add that regression coefficient times $`U_j`$. Use independent residual paths across cells, independent of the scores and reports. The reports are iid so Z has Wiener law. Only reports already obtained are used, and the independent residual paths may be provided in advance. Thus B stays Brownian in the common filtration. The delay of one cell avoids any anticipation.

By additivity the contribution of this cell to $`\mathcal L`$ is

```math
               (\eta/a)E[X_{j+1}U_j].
```

In fact integrate (16) by parts and pair with the terminal score, replacing it at time $`jh+u`$ inside expectations by $`a e^{u/2}X_{jh+u}`$ in continuous-time notation. For $`j\ge1`$ the answer equals $`\eta^2 E r_{j-1}`$ by (14); at zero it vanishes. Thus for $`T=Jh`$,

```math
  \delta_T=1-\tfrac{\eta^2}{h}\,\overline r+o_J(1)
       =O(h)+\tfrac12\overline p+\tfrac12\overline{(1-r)^2}+o_J(1).
```

This is the first assertion of (12).

**What can still be predicted?** For $`t=jh+u,\ 0\le u<h`$, giving the observer all reports through j plus the independent residual paths and $`U_0`$ gives at least the Z information through t. Conditional on this enlarged record the score at t has law

```math
             N(e^{-u/2}m_j,\ e^{-u}p_j+1-e^{-u}).
```

We claim for all sufficiently large j depending on s,

```math
       \Pr\{|m_j-1|\le C s,\ c s^2\le p_j\le2s^2\}\ge c s           \tag{17}
```

with absolute constants. Once this is shown, the conditional law in the display puts probabilities bounded away from zero on both $`[1-s,1)`$ and $`[1,1+s]`$ on the event in (17), since $`h=s^3`$. The two ranges of H are separated by at least one. Thus even this observer has squared prediction error at least $`c's`$ in expectation, proving (12).

To prove (17), condition on $`M_j=x,\ |x-1|\le s`$, for which we use the normal conditional law and denote the corresponding norm by $`\|\cdot\|_{2,x}`$. First, for $`1\le l\le j`$,

```math
 E[M_{j-l}\mid M_j=x]=a^l\frac{1-a^{2(j-l)}}{1-a^{2j}}x,
 \qquad \operatorname{Var}(M_{j-l}\mid M_j=x)\le 1-a^{2l}.
```

For $`jh\ge1,\ lh\le c_1s`$ the mean differs from x by $`O(lh)`$ and $`\Pr(\chi_{j-l}=1\mid M_j=x)\ge1/2`$ for small fixed $`c_1>0`$. The geometric weights of these l in (13) sum to at least a positive constant, so $`E[p_j\mid M_j=x]\ge c_2s^2`$. With $`p_j\le 2s^2`$ for large j, this gives conditional probability at least $`c_3`$ of $`p_j\ge c_3s^2`$.

We also have

```math
          \|m_j-M_j\|_{2,x}\le C s .                               \tag{18}
```

Indeed the difference is the sum for $`0\le i<j`$ of
$`\eta a^{j-i-1}(r_i-1)U_{i+1}`$.
Under the conditional law the mean of $`U_{i+1}`$ given $`\mathcal U_i`$ is

```math
          \frac{\eta a^{j-i-1}}{1-a^{2(j-i)}}(x-a^{j-i}M_i)
```

and the conditional variance is at most one. This follows by conditioning the remaining independent normals on their weighted sum. For the centered terms apply the martingale isometry. Past the initial steps the norm of their sum is at most $`Cs`$ since $`|r_i-1|\le Cs`$ and the squared deterministic weights sum to at most one. For the means put $`l=j-i`$; the preceding conditional law gives
$`\|x-a^l M_i\|_{2,x}\le C\sqrt{1-a^{2l}}`$.
Sum using

```math
        \sum_{l\ge1}\frac{\eta^2 a^{2(l-1)}}{\sqrt{1-a^{2l}}}\le2 ,
```

by telescoping square roots. For both parts the contribution from the fixed initial steps vanishes as j tends to infinity, uniformly in the indicated x. This proves (18). Increasing C, the event $`|m_j-1|\le Cs`$ now has conditional probability at least $`1-c_3/2`$. Integrate over $`|M_j-1|\le s`$, of probability at least a constant times s. This proves (17).

Finally use (12) with $`s=c_4 k^{-2/3}`$ for a sufficiently small fixed $`c_4>0`$. Then the saving $`cs-Cks^{5/2}`$ is at least $`c'k^{-2/3}`$ as $`T\to\infty`$, giving the missing lower estimate in (3) and completing Theorem 1.

### 6. The coding crossover: a necessary prediction cost

We now prove Theorem 2. We state the precise input from [S, §§1–2] or [P, §2]. Besides X as in (1), in that experiment one has a predictable action $`a_t\in[0,1]`$ and processes

```math
     dY_t=dW_t-\lambda a_t X_t\,dt,\quad d[B,W]_t=\lambda a_t\,dt,
             \qquad K=D(\operatorname{law}(Y,Z)\Vert\mathcal W^2)<\infty.
```

Here W and B are each Brownian in the common filtration, not assumed independent, $`\mathcal W^2`$ is product Wiener law and D denotes relative entropy. **Z need not now have Wiener law**, but must be continuous and adapted. Both observations start at zero. We reversed the sign of the scalar signal of [S], which does not change its reference law. Write $`g(x)={\bf1}_{|x|\ge1}`$. The input is

```math
 \begin{split}
 D_b&=(b_+-b_-)\langle |a-g(X)|\,|X^2-1|\rangle,\\
 \mathscr D_T&=D_b+\theta(1-\mathcal L_T(X,Z)/T)+\theta^2/2+K/T,\\
 \Delta&=\sup_{T>0}\inf\mathscr D_T
                      =\lim_{T\to\infty}\inf\mathscr D_T .           \tag{19}
 \end{split}
```

The lower bound by individual horizons follows also by cutting into subintervals: joint relative entropy is at least the sum of marginal costs on the subintervals, and X has stationary one-time law. The finite-horizon infimum is no greater than $`O(\lambda^2)`$ by [P, (8)] and (19).

Two standard facts used in [P, §2] will be helpful. In the public filtration of $`(Y,Z)`$,

```math
           dY=dW^0+l\,dt,\qquad dZ=dW^1+l_1\,dt,\qquad
           \langle l^2+l_1^2\rangle\le2K/T ,                       \tag{20}
```

with jointly standard Brownian innovations. Also $`l=-\lambda E[a X\mid\text{public past}]`$ in time-mean square, by testing dY in both filtrations. Conversely adding a predictable drift to a standard Brownian vector in any filtration costs at most half its expected integrated square in relative entropy of the observed path. This upper bound uses approximation by simple drifts, convexity over hidden information and lower semicontinuity; the lower bound in (20) tests predictable exponential martingales. We use both directions, but never assume $`W^1`$ a semimartingale in the full filtration.

Fix T. Along any sequence tending to the regime of Theorem 2 choose policies within $`o(\lambda^2)`$ of the infimum in (19) for this T. Then

```math
            K=O_T(\lambda^2),\quad D_b=O_T(\lambda^2),\qquad
            \langle (a X-H(X))^2\rangle=o_T(1),                    \tag{21}
```

where here and in §7 $`o_T(1)`$ tends to zero with $`\lambda`$ at fixed T. Indeed by (20),
$`\sup_{u\le T} E Z_u^2\le C_T(1+K)`$, so $`|\mathcal L_T|\le C_T\sqrt{1+K}`$. Use $`\theta=O(\lambda^2)`$ and absorb the square root. For the last claim restrict first to $`|X^2-1|\ge\epsilon`$, where $`X^2/|X^2-1|`$ is bounded, then let $`\epsilon\downarrow0`$.

The $`(X,Y,Z)`$ laws are tight, since the X marginal is fixed and the two observations together converge in total variation to product Wiener law by (21). On a weakly convergent subsequence the limiting X and Z satisfy (1). In fact $`B_t=X_t-X_0+\tfrac12\int_0^t X_u\,du`$ is a continuous path functional, and independence of its future increments from finite past coordinates passes by testing bounded continuous functions. The expectations in $`\mathcal L_T`$ converge as well. Products are uniformly integrable by clipping X first using its fixed Gaussian marginal and the second moment bound on Z, then clipping Z against bounded X. This applies at T and under the integrated law.

For any bounded continuous test of finitely many Z coordinates through u, applied on a later interval $`(u,v]`$, or a finite combination f of such processes, (20) gives

```math
          \frac{2K}{T\lambda^2}
                  \ge 2\langle f aX\rangle-\langle f^2\rangle .
```

The right hand side converges to $`2\langle f H(X)\rangle-\langle f^2\rangle`$ under the limiting law, by (21), fixed marginals and zero normal mass at the two jumps. Take the supremum in the limit using §2. Thus

```math
       \liminf_{\lambda\to0}\frac{\Delta}{\lambda^2}\ge d_T(k)
       \qquad\text{and consequently}\qquad
       \liminf_{\lambda\to0}\frac{\Delta}{\lambda^2}\ge d(k).         \tag{22}
```

The subsequences here can always be chosen starting with one attaining the lower limit. Only the Z observations were used in this lower bound on prediction cost. The reverse bound has to show that the other observation Y cannot create a further leading cost for an appropriate policy.

### 7. Removing a spurious public drift

Fix $`T\ge1`$ and a policy (1). Repeat independent copies as in §2 on an interval of length $`T'=JT`$. Denote by $`X^0`$ the internal scores on the blocks, by $`B^0`$ the concatenated Brownian drivers and by $`Z^0`$ the concatenated reports. Take a fresh independent Brownian W and independent standard normal initial X. With $`g_\lambda`$ a Lipschitz approximation to g, valued in $`[0,1]`$ and equal to g except within $`\lambda^2`$ of the two jumps, set

```math
 \begin{split}
    a_t&=g_\lambda(X_t),\\
    dX_t&=-X_t\,dt/2+\sqrt{1-\lambda^2 a_t^2}\,dB^0_t+\lambda a_t\,dW_t,\\
    dY_t&=dW_t-\lambda a_t X_t\,dt .
 \end{split}                                                       \tag{23}
```

The equation is Lipschitz for each small $`\lambda`$. The noise in X is Brownian by its bracket and has the required cross rate with W. Thus X is stationary in law, and $`D_b=O(\lambda^4)`$. Within any block, with elapsed time t, isometry of the two integrals gives

```math
            \|X_t-X^0_t\|_2\le C(e^{-t/2}+\lambda)                   \tag{24}
```

using local time notation. Constants do not depend on the chosen coupling.

The entropy of $`(Y,Z^0)`$ is at most $`\lambda^2T'/2`$. To see this, disclose as auxiliary data all the virtual copies including their drivers and reports, and the true starting X. Their law is the same on both sides of the comparison. W remains Brownian on revealing these independent data. The drift of Y is adapted in the enlarged filtration, with expected energy at most $`\lambda^2 T'`$. For measurability, X in (23) is the already constructed strong solution; at each time it uses only the initial score and the drivers so far, as follows also by adapted Euler approximations. We need not integrate against $`B^0`$ in the enlarged filtration. Apply the drift upper bound conditionally with independent Wiener reference, then discard the auxiliary data except for $`Z^0`$, of Wiener law.

Use (20) now on the pair $`(Y,Z^0)`$ with time horizon $`T'`$. Take the actual scalar signal to be the **innovation**

```math
          Z=Z^0-\int l_1\,dt .
```

This is adapted in the original common filtration. Indeed the drift process is predictable from the old public pair, taking versions in its completed natural filtration. In that public filtration $`(Y,Z)`$ has Brownian vector noise with only the drift l in Y, so its entropy K is bounded by

```math
 \frac{2K}{\lambda^2 T'}\le
        \frac1{T'}\int_0^{T'} E\left(E[a_t X_t\mid
                                   (Y,Z^0)_{\le t}]\right)^2 dt .   \tag{25}
```

Subtracting the drift changes $`\mathcal L_{T'}/T'`$ by at most $`\lambda`$: the difference equals $`\langle Xl_1\rangle`$ up to sign by the conditional mean of X and Fubini, and the norm of $`l_1`$ is at most $`\lambda`$ by the preliminary entropy bound. Compare next with $`Z^0`$ and the internal scores separately on all blocks using additivity and (24), as in §2. This gives

```math
     1-\mathcal L_{T'}(X,Z)/T'
           \le\delta_T(X^0,Z^0)+C/T+O_T(\lambda),                 \tag{26}
```

where the right hand side uses a single copy.

We estimate (25) **without disclosing future reports for prediction**. In a fixed block replace $`a_t X_t`$ by $`H(X^0_t)`$ at cost $`O(\lambda^{1/3}+e^{-t/6})`$ in $`L^2`$ by (7), (24) and the approximation of g. This bounds also the change in squared prediction norm up to a constant. Enlarge the conditioning by all the preceding history at block start, including the actual initial score of the block, but excluding the new virtual copy. For the enlarged prediction we need just the ensuing Y and $`Z^0`$ increments **through the current time t**.

Compare two laws on the preceding history, the entire current virtual copy, and the Y increments in the block. Use the actual law versus the law with the same history and independent copy as before but the Y increments replaced by independent Wiener increments. Their total variation difference is $`O(\lambda\sqrt T)`$ uniformly over the block index and J. In fact, conditional on that history and virtual copy, the Y drift upper bound applies as in the preliminary entropy estimate, now with average energy at most $`\lambda^2 T`$. Then use Pinsker's inequality. It suffices to keep from the history the old observations and the starting X, so these arguments can all use path spaces and ordinary conditional laws.

The enlarged squared prediction norm of $`H(X^0_t)`$ therefore differs by $`o_T(1)`$ from that under the comparison law, uniformly in the current time and block. For clarity, clip the target at a fixed large level L using its fixed marginal to control the error uniformly. For the clipped variable A use the supremum of $`E(2Af-f^2)`$ over tests bounded by L in the **specified** information. The same test functions are available under either law, giving an error $`O(L^2\lambda\sqrt T)`$. Then let L increase. Under the comparison law the squared norm is exactly $`E\widehat H_t^2`$ of (2) since neither past blocks nor the independent increments help. Integrating in (25) yields

```math
             \frac{2K}{\lambda^2 T'}
                \le \langle\widehat H^2\rangle_T+C/T+o_T(1) .        \tag{27}
```

All error terms in (26) and (27) are uniform in J. Full disclosure was used only for a distance bound between laws, not as information in the limiting prediction.

Insert (26) and (27) in (19). First let J tend to infinity with fixed T and $`\lambda`$, then send $`\lambda`$ to zero. Approaching the infimum for the fixed length-T policy gives

```math
              \limsup_{\lambda\to0}\Delta/\lambda^2
                                  \le d_T(k)+C(1+k)/T .
```

Now send T to infinity and apply (22), completing Theorem 2.
