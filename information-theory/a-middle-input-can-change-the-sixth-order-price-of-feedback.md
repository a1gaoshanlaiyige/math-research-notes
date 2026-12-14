# A middle input can change the sixth-order price of feedback
## A shifted decision surface and the part that needs memory

*Research draft. The control result is proved below; the channel interpretation uses the equal-variance variational theorem [E] as reformulated in [P]. No external verification or priority claim.*

> **导读**　两张固定大小的信道表，每一行给出的信息密度分布都相同。选第三矩最高和最低的两档，连它们在两张表上的转移概率也相同。仅重新排一下中间档的概率，会影响反馈吗？
>
> 在下面的例子中，线索强度的四次项相同，差异到六次项才出现。最优策略在得分的两个门槛附近，根据过去的观测略微调整决策。中间档恰好能在这两条极窄的带里多做一件事。若在极限控制问题中只准看当前得分，即使知道时间，也拿不到这笔收益。
>
> 六次是指先取码长极限，再展开 $`\log n`$ 的系数，不是码长展开的第六项。

### 1. A pair of tables

First we describe the coding consequence. Use fixed blocklength n, a finite discrete memoryless channel W without input cost, noiseless feedback of past outputs, equiprobable messages and a list of at most d candidates. Write $`M^*`$ for the optimal message count at error at most $`\varepsilon\in(0,1)`$, under either the average or the maximal error convention. Use natural logs.

Assume a full-support capacity-achieving input law. Write Q for the capacity output (remove impossible outputs), C for capacity and

```math
 I(x,y)=\log(W_x(y)/Q(y)),\qquad U=(I-C)/\sqrt V
```

on positive transitions. Every row has information mean C; we assume it also has a common positive information variance V. Assume that two distinct positive entries occur in some column. Let F be an orthonormal basis in $`L^2(Q)`$ of the space of functions with mean zero under **every** row. On laws P with $`PW=Q`$ use expectations under $`P(x)W_x(y)`$ and form the polytope of actions

```math
           (b,c)=(\sqrt V\,E_P U^3/6,\ E_P[UF]).
```

We may project c onto a subspace if every projected action lifts to one with all discarded coordinates zero. Our input is

```math
  \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
                 +(\tfrac12+\Gamma)\log n+o(\log n),                 \tag{1}
```

where $`\Gamma`$ is the value in §2. See [E, *The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md), Theorem 1, and [P, *A quadratic price for a weak output direction*](a-quadratic-price-for-a-weak-output-direction.md), §§1–2 and §5, including the equal-variance change of time and projection rule there. The coding limit is taken for each fixed channel, including arbitrary positive integer list bounds. We do not use a remainder uniform in a changing channel. Throughout, $`\gamma,\varphi,\Phi`$ are the standard normal law, density and CDF.

Here are two $`162\times216`$ strictly positive matrices, each with a parameter $`0<z<1`$. An input is a type (low, middle or high) and a shift modulo 54. An output consists of a table name (I or II), a sign and a position modulo 54. Table II is chosen with probability $`z^2`$ and I otherwise, independently of the input. For each sign concatenate two lists of length 27 and apply the input shift to the resulting list. The entries divided by **384** are the joint probabilities of sign and position conditional on the table. The building blocks, as in [P, §5], are

```math
\begin{array}{c|cc}
 & + & -\\\hline
 A&8^{[7]},2^{[20]}&8^{[7]},2^{[20]}\\
 B&16,4^{[18]},1^{[8]}&16,4^{[18]},1^{[8]}\\
 D&16^{[2]},4^{[13]},1^{[12]}&4^{[23]},1^{[4]} .
\end{array}
```

Brackets mean repetition. Use the indicated blocks, concatenating separately in the two sign columns:

```math
\begin{array}{c|ccc}
     &\text{I (both)}&\text{II (line)}&\text{II (triangle)}\\\hline
 \text{low}& AA& AA& AA\\
 \text{middle}& AB& AD& AB\\
 \text{high}& BB& DD& DD .
\end{array}
```

Thus the two channels differ only in the middle row type in table II. The change is a permutation of entries within each affected row, not necessarily the same permutation across rows.

**Corollary 1.** For these channels, the information density has exactly the same distribution under each corresponding pair of rows. The entire low and high types are unchanged. Nevertheless with

```math
 \lambda=\frac{z\log 2}{4\sqrt V},\qquad
 G=\frac{(\log 2)^3}{12V},\qquad
 C_*=\tfrac12\int_0^\infty
       [2\varphi(1) E(H(e^{-u/2}+\sqrt{1-e^{-u}}N))]^2\,du,           \tag{2}
```

where $`H(x)=x{\bf1}_{|x|\ge1}`$ and $`N\sim\gamma`$, the limiting coefficients in (1) satisfy

```math
 \boxed{\displaystyle
  \Gamma_{\rm triangle}-\Gamma_{\rm line}
         =\frac{\varphi(1) C_*}{2G}\lambda^6+o(\lambda^6)
                     \qquad(\lambda\downarrow0).}                    \tag{3}
```

In particular the difference is strictly positive for all sufficiently small positive z. Even their fourth-order corrections to $`2\varphi(1)G`$ agree.

**Reduction of the tables.** Take Q to have the same choice of table and uniform output within a table. Each block has total 96 on each sign, so uniform shifts of any type induce Q. Write a numerator as $`2^{4-j}`$. The information is a constant minus $`j\log2`$. Summing the weighted lists, j has mean $`11/6`$ and variance $`35/36`$ for each block. Its third raw moment is $`71/6`$ for A and $`68/6`$ for B and D, the latter two having identical histograms. Thus $`V=(35/36)(\log 2)^2`$, and the row information means are identical. This proves the capacity assertion since mutual information for any P equals that common mean minus $`D(PW\Vert Q)`$. Positive optimizers exist. The b-values for the three types are $`b_-,b_-+G/2,b_-+G`$, respectively.

The function $`{\bf1}_{\rm II}\cdot{\rm sign}/z`$ is a unit direction in F's space. Only D contributes to correlation with the score under this projection: the two conditional j means are $`152/96,200/96`$. Under uniform shifts in each type the conditional mean of U given the output is proportional to this single direction, since it is independent of position and each block has the common mean. Its projection for any input mixture is given by mixing the row projections. We can therefore use exactly the convex hulls

```math
 \begin{array}{ll}
 {\rm line}: &(b_-,0),\quad (b_-+G/2,\lambda/2),\quad(b_-+G,\lambda),\\
 {\rm triangle}: &(b_-,0),\quad (b_-+G/2,0),\quad(b_-+G,\lambda).
 \end{array}                                                        \tag{4}
```

The remaining calculation for (3) is in §7.

### 2. The general expansion

Use a fixed polytope $`\mathcal B`$ of pairs $`(b,u)`$ with real b and $`u\in\mathbb R^r`$. Assume there is a **unique pair** at each end $`b_-<b_+`$, and write $`u_-,u_+`$ for their vectors. Put $`G=b_+-b_-`$. The action polytope for (1) is the image $`(b,\lambda u)`$; we take $`\lambda>0`$ small enough that all these vectors $`\lambda u`$ have length less than one. We give the expansion directly in the following continuous experiment, whether or not there is a channel realization.

For horizon T, take predictable actions $`(b_t,u_t)\in\mathcal B`$, a stationary score X, and an observation $`Y_0=0`$ obeying

```math
 dX=-X\,dt/2+dB,\quad X_0\sim\gamma,\qquad
 dY=dW-\lambda u X\,dt,\qquad d[B,W]_t=\lambda u_t\,dt .             \tag{5}
```

Here B and W are scalar and r-dimensional Brownian motions in a common filtration, with W now denoting a noise. Use this full filtration for the controls. The only entropy paid is that of the **law of Y** relative to r-dimensional Wiener law. Define

```math
 \begin{split}
 g(x)&={\bf1}_{|x|\ge1},\qquad b^0(x)=b_-+Gg(x),\\
 u^0(x)&=u_-+(u_+-u_-)g(x),\qquad H_0(x)=x u^0(x),\\
 m_t&=E[u_t X_t\mid Y_{[0,t]}],\quad
 \langle f\rangle=T^{-1}\int_0^T E f_t\,dt,\quad \|f\|^2=\langle |f|^2\rangle,\\
 D_b&=\langle |b-b^0(X)|\,|X^2-1|\rangle,\qquad
 D_T=D_b+\tfrac12\lambda^2\|m\|^2,\\
 \beta&=2\varphi(1)G,\qquad
                  \beta-\Gamma=\lim_{T\to\infty}\inf D_T .           \tag{6}
 \end{split}
```

Indeed the pointwise maximum of the instantaneous reward $`b_t(X_t^2-1)`$ at a given score has mean $`\beta`$. The innovation $`dV_t=dY_t+\lambda m_t\,dt`$ is standard Brownian in the public filtration of Y. Public drift energy divided by two equals the entropy, so (6) is exactly the variational input. We write V for the innovation from now on. See [L, *When variance feedback pays for a weak output leak*](when-variance-feedback-pays-for-a-weak-output-leak.md), §2, projecting away the optional second report at zero price parameter. For the experiment alone, the limit follows from superadditivity of the unnormalized infimum: at a cut restart Y from zero, thereby reducing the prediction cost on the remaining segment. The normalized costs are nonnegative and bounded for fixed $`\mathcal B,\lambda`$.

Let $`T_s f(x)=E f(e^{-s/2}x+\sqrt{1-e^{-s}}N)`$, with $`N\sim\gamma`$. Define, using column vectors and matrix transpose,

```math
 \begin{split}
 h_s&=T_s H_0,\qquad d_*=u_+-u_-,\\
 Q_s&=-2\varphi(1)h_s(1)d_*^\top,\qquad
 \Sigma=\int_0^\infty Q_s Q_s^\top\,ds,\qquad C_4=\tfrac12\operatorname{tr}\Sigma,\\
 C_6&=\int_{s,t>0}\operatorname{tr}(Q_{s+t}^\top Q_s Q_t)\,ds\,dt.    \tag{7}
 \end{split}
```

This Q with a time subscript is a matrix kernel, not an output law. It is bounded by $`C e^{-s/2}`$. For $`l\in\mathbb R^r`$, put

```math
 \begin{split}
 A(y,l)&=\max_{(b,u)\in\mathcal B}(2yb-l^\top u),\\
 R(l)&=\int_{\mathbb R}\big[A(y,l)-2y b_y+l^\top u_y\big]\,dy,\\
 C_{\rm move}&=2\varphi(1) E R(Z),\qquad Z\sim N(0,\Sigma),          \tag{8}
 \end{split}
```

with $`(b_y,u_y)`$ the plus endpoint for $`y\ge0`$, the minus one otherwise. The integral is nonnegative, supported on $`|y|\le C|l|`$ in the sense of its integrand, and $`R(l)\le C|l|^2`$. Indeed, by the finitely many vertices and uniqueness at the endpoints,

```math
             |u-u_\pm|\le C |b-b_\pm| .                             \tag{9}
```

Constants denoted by C in estimates may change from line to line.

**Theorem 2.** In (6),

```math
        \boxed{\displaystyle
 \beta-\Gamma=C_4\lambda^4+(C_6-C_{\rm move})\lambda^6
                       +o(\lambda^6).}                              \tag{10}
```

If one restricts the experiment to score-only decisions $`(b_t,u_t)=f_t(X_t)`$ for deterministic measurable functions, the same expansion holds with **no** $`C_{\rm move}`$. Here this restricted assertion holds for both lower and upper horizon limits, with the same order of limits as in (6). The rule $`(b^0(X),u^0(X))`$ itself attains that restricted expansion. If $`d_*\ne0`$, then $`C_{\rm move}>0`$. No assertion is made that restricting the control experiment defines a corresponding restricted class of finite-length codes.

The first two terms $`C_4,C_6`$ use the endpoints only. The remaining term is a finite-dimensional Gaussian integral of an upper envelope of affine functions; this is where the other vertices can enter. We give an output-history rule achieving the expansion, and a necessary localization for near-optimal decisions, in §6.

### 3. Local density at the moving surface

Use $`L_t=\int_0^t Q_{t-s}\,dV_s`$, $`L_t^*=\int_0^t Q_{t-s}\,dW_s`$. Both have the centered Gaussian marginal with covariance $`\int_0^t Q_sQ_s^\top ds`$. Although $`L_t^*`$ may depend on $`X_t`$, we have for every interval I of finite length

```math
      E[e^{|L_t^*|}{\bf1}_{X_t\in I}]\le C |I| .                    \tag{11}
```

More precisely, uniformly over all admissible experiments, as $`t\to\infty,\lambda\downarrow0`$, around either endpoint $`\sigma=\pm1`$ we have the convergence on bounded sets

```math
 \lambda^{-3}\operatorname{law}\left(
                 \frac{X_t-\sigma}{\lambda^3}, L_t^*\right)
           \ \longrightarrow\ \varphi(1)\,dy\otimes N(0,\Sigma).     \tag{12}
```

Convergence here and below is tested against continuous functions of compact support or bounded tests of bounded support with limit-null discontinuity set. We can replace $`L_t^*`$ by the pair consisting of it and

```math
      L_t^{*,\delta}=\int_0^{(t-\delta)_+}Q_{t-s}\,dW_s ,
```

for any fixed $`\delta>0`$, using the joint centered Gaussian limit $`(Z,Z^\delta)`$ obtained by integrating Q against one Brownian motion over $`(0,\infty)`$ and $`(\delta,\infty)`$, respectively.

Here are details of the uniformity at the small scale in (12). For any fixed real linear combination of the reports, write its value as $`\int_0^t k_s^\top dW_s`$ with deterministic integrand of bounded supremum and bounded integrated square. Tilt by the exponential with this exponent, subtracting $`\int |k_s|^2ds/2`$. Under the tilted law the initial score stays standard normal and X acquires an adapted extra drift $`\lambda k_s^\top u_s`$ of size $`O(\lambda)`$, by Brownian change of drift. We need

```math
     \Pr_{\rm tilt}(X_t\in I)=\gamma(I)+O(\lambda |I|) .             \tag{13}
```

We recall the bounded-density argument in [L, §3] for clarity. For any bounded such drift the densities at all times are uniformly bounded. Work on the last $`\min(1,t)`$ time units and remove the extra drift by a bounded-integrand exponential. The reverse density has bounded second moment. At elapsed time v from the left cut, the undrifted marginal has density $`O(v^{-1/2})`$, or $`O(1)`$ for a standard normal start. Testing against $`L^2(dx)`$ functions gives $`L^2(dx)`$ density norms under the drifted law bounded by $`C v^{-1/4}`$ or C, respectively. Apply the backward semigroup formula to a smooth terminal test f. The difference from the undrifted endpoint expectation with the same starting law is

```math
          \int E_{\rm tilt}\,[\text{extra drift at }s\;(T_{t-s}f)'(X_s)]\,ds.
```

At lag $`0<w\le1`$, the norm $`\|(T_w f)'\|_{L^2(dx)}`$ is at most $`C w^{-3/4}\|f\|_{L^1(dx)}`$, by differentiating the Gaussian density. This is integrable against the preceding bound uniformly, because the $`v^{-1/4}`$ alternative is needed only on an interval of length one. The undrifted right endpoint also has bounded density. This proves the claimed density bound for arbitrary t, with constants depending on the drift bound.

Now apply the same formula over the **whole** interval starting from the standard normal. For $`0<w\le1`$, $`\|(T_w f)'\|_{L^1(dx)}\le C w^{-1/2}\|f\|_{L^1(dx)}`$; for $`w>1`$, the supremum norm is at most $`C e^{-w/2}\|f\|_{L^1(dx)}`$. Thus the difference is $`O(\lambda\|f\|_{L^1(dx)})`$. Approximation proves (13).

Taking finitely many signed sums of coordinates proves (11). For a bounded interval of positive length in the first coordinate in (12), the tilt calculation gives convergence of all moment generating functions for the reports conditional on this interval, to those of the claimed Gaussian. This proves (12) by subdivision; it works also with singular covariance. The exponential bound extends to the pair with a changed constant. When (12) is used in time average on $`T\to\infty`$, write $`t=sT`$, $`0<s<1`$; the bounded-density estimate supplies domination. Convergence holds along arbitrary sequences of policies.

### 4. The contribution from repeated prediction

Use the time-averaged notation in (6). Put

```math
       e_t=u_t-u^0(X_t),\qquad \eta_t=|b_t-b^0(X_t)| .
```

We have $`|e|\le C\eta`$ by (9), and

```math
        \langle\eta(1+X^2)\rangle\le C\sqrt{D_b},
          \qquad \|eX\|\le C D_b^{1/4}.                            \tag{14}
```

Split at $`|X^2-1|=\sqrt{D_b}`$, using the marginal normal density in the narrow strip. The case of zero cost follows directly. All estimates below are independent of T, unless indicated. For expansions we may take $`T\ge\lambda^{-8}`$, since the horizon limit is first.

Write $`h'_w`$ for the spatial derivative. For $`w>0`$, with Euclidean or matrix norms as appropriate,

```math
 \begin{split}
 |h_w(x)|&\le C e^{-w/2}(1+|x|),\qquad
 |h'_w(x)|\le C e^{-w/2}(1+w^{-1/2}),\\
 K_w(x)&=(h'_w(x)-x h_w(x))u^0(x)^\top,\qquad
                         \int K_w\,d\gamma=Q_w .                   \tag{15}
 \end{split}
```

For the first line use oddness, linear growth, and convolution of the derivative of H in (2), which has a unit mass at each jump and bounded ordinary part. For the second line integrate the Gaussian derivative by parts on the three intervals. The constant part of $`u^0`$ cancels, and the jumps of $`u^0`$ give the stated sign at both endpoints.

Use $`A:B=\operatorname{tr}(A^\top B)`$. Pair the martingale $`h_{t-s}(X_s)`$ of $`H_0(X_t)`$ with the integral for $`L_t`$, using
$`dV=dW-\lambda(uX-m)dt`$
in the common filtration. With $`w=t-s`$ inside the integral this gives

```math
 \begin{split}
 \langle m^\top L\rangle
   &=\lambda\|L\|^2+\langle X e^\top L\rangle+\lambda R_1+\lambda R_2,\\
 R_1&= T^{-1}\int_{0<s<t<T}
       Q_w:E[(h'_w(X_s)-X_s h_w(X_s)) e_s^\top]\,ds\,dt,\\
 R_2&= T^{-1}\int_{0<s<t<T}
       Q_w:E[H_0(X_t)m_s^\top]\,ds\,dt .                            \tag{16}
 \end{split}
```

Indeed the stochastic term gives $`\lambda h'_w u^\top`$ and the drift gives $`-\lambda h_w(X_s)(X_s u_s-m_s)^\top`$. The term at $`u^0`$ integrates to the squared norm of L by (15). These pairings follow also by first cutting off the last short interval and passing by isometry and integrability. The deterministic-kernel integrals against V are the same in both filtrations. In particular

```math
    |R_1|\le C\sqrt{D_b},\qquad |R_2|\le C(\|m\|^2+\sqrt{D_b}).
```

The first uses (14)–(15). The second uses the identity
$`E[H_0(X_t)m_s^\top]=E[(m_t-X_t e_t)m_s^\top]`$
and Cauchy–Schwarz at each fixed lag, still dividing by T. Note $`\|L\|^2=2C_4+O(1/T)`$.

For any fixed $`\epsilon>0`$,

```math
             \lambda^3|\langle X e^\top L\rangle|
                        \le \epsilon D_b+C_\epsilon\lambda^6.        \tag{17}
```

To see this, $`\|L_t-L_t^*\|_p\le C_p\lambda`$ for each finite $`p\ge1`$, by integrability of Q, the marginal law of X and conditional Jensen. Hölder and (14) bound the replacement cost by $`C\lambda^4 D_b^{3/8}`$, which suffices by Young's inequality. For $`L^*`$, bound $`|e|`$ by $`C\eta`$ and subtract half the allowed $`\epsilon D_b`$. The positive part requires
$`\big||X|-1\big|\le C_\epsilon\lambda^3 |L^*|`$.
On $`j\le|L^*|<j+1`$ this event has probability at most $`C_\epsilon\lambda^3(j+1)e^{-j}`$ by (11); sum using $`|X|\le1+C_\epsilon\lambda^3(j+1)`$.

Consider any policies with
$`D_T\le C_4\lambda^4+O(\lambda^6)`$.
Such policies exist by §5. It follows first that $`\|m\|=O(\lambda)`$. Substitute (16)–(17) in the exact square

```math
 \tfrac12\lambda^2\|m\|^2=
       \lambda^3\langle m^\top L\rangle-\tfrac12\lambda^4\|L\|^2
                           +\tfrac12\lambda^2\|m-\lambda L\|^2 .
```

Absorb $`C\lambda^4\sqrt{D_b}`$ into a small fraction of $`D_b`$ at cost $`O(\lambda^8)`$. We get

```math
               D_b=O(\lambda^6),\qquad \|m-\lambda L\|=O(\lambda^2).
                                                                    \tag{18}
```

For **all** policies satisfying (18) we can calculate $`R_2`$ one order more precisely. At each lag replace its matrix expectation in time average by $`\lambda^2 E[L_t L_s^\top]`$ at cost $`O(\lambda^{5/2})`$ after time averaging, by (14), (18) and the identity after (16). By Itô isometry $`E[L_{s+w} L_s^\top]=\int_0^s Q_{w+v}Q_v^\top\,dv`$. Integrating against $`Q_w`$ yields

```math
                      R_2=\lambda^2 C_6+o(\lambda^2);
```

the triangular cutoff costs $`O(\lambda^2/T)`$ by exponential decay. Since $`R_1=O(\lambda^3)`$, (16) and the square now give

```math
 \boxed{\displaystyle
 D_T=C_4\lambda^4+C_6\lambda^6+
       D_b+\lambda^3\langle X e^\top L^*\rangle+
             \tfrac12\lambda^2\|m-\lambda L\|^2+o(\lambda^6).}       \tag{19}
```

The replacement by $`L^*`$ cost $`O(\lambda^4 D_b^{3/8})=o(\lambda^6)`$. We have not yet thrown away the last square.

### 5. Why the remaining square is negligible for the proposed rules

We give a prediction estimate uniform over **any** actions equal to the endpoints prescribed by $`g(X_t)`$ outside

```math
                   I_\lambda=\{x:\big||x|-1\big|\le A\lambda^3\},
                                                                    \tag{20}
```

for fixed A. In particular $`D_b=O_A(\lambda^6)`$. We claim

```math
                   \sup_t \|m_t-\lambda L_t\|_2=o_A(\lambda^2),     \tag{21}
```

using essential suprema and ordinary probability norms with p subscripts. The unmarked norm remains the time-mean norm in (6).

A hat on a variable at s denotes conditional expectation given $`Y_{[0,s]}`$. The following formula for a centered scalar function f, $`f_w=T_w f`$, holds for **all** actions (5):

```math
 \widehat{f(X_t)}_t=\lambda\int_0^t
     \left[\widehat{(f'_w(X_s)-X_s f_w(X_s))u_s^\top}_s
                  +\widehat{f_w(X_s)}_s m_s^\top\right]dV_s,\qquad w=t-s .
                                                                    \tag{22}
```

This is the single-observation version of [L, (18)] with variable u. Test against simple public stochastic integrals, pairing the terminal martingale as for (16), then use representation by innovations. For completeness, representation holds because the public law is absolutely continuous with respect to Wiener law (finite energy in (5)). For a bounded terminal test its conditional expectations are the ratios of the reference conditional expectations of the test times the terminal density and of the density itself. The denominator is positive through T almost surely under the public law, by absorption at zero under the reference. Brownian representation under the reference and the ratio rule localized away from zero give an integral with respect to the innovation, since the public martingale has zero drift. Truncation and isometry extend to square-integrable tests. Equivalently see [L, §2]. Conditional expectations in stochastic integrands are taken in predictable versions.

We record the following bounds for $`p=5/2`$ and centered f:

```math
   \int_0^\infty\|f'_w\|_{L^2(\gamma)}^2\,dw=\|f\|_{L^2(\gamma)}^2,
 \qquad \|f_w\|_{L^p(\gamma)}\le C e^{-w/2}\|f\|_{L^p(\gamma)},\qquad
   \|\widehat{f(X_t)}_t\|_2\le C\lambda \|f\|_{L^p(\gamma)} .          \tag{23}
```

The derivative identity follows by the normalized Hermite expansion: degree j is multiplied by $`e^{-jw/2}`$, differentiation gives $`\sqrt j`$ times the preceding degree. The second estimate follows by contraction up to some fixed time and $`L^2`$ decay thereafter with one fixed smoothing step from $`L^2`$ to $`L^4`$; see [L, (19)] or square the normal transition kernel relative to $`\gamma`$ and integrate. The last estimate follows by the isometry in (22) with $`\|X_s\|_{10}+\|m_s\|_{10}\le C`$. This justifies (22) by approximation for the stated class, first proving it for smooth bounded functions after centering. The estimates hold componentwise. Norms of functions below use $`\gamma`$.

Under (20), $`|e_t X_t|\le C{\bf1}_{I_\lambda}(X_t)`$ for small $`\lambda`$. Apply (23) to the centered interval indicator to obtain

```math
 \|\widehat{e_t X_t}_t\|_2\le C_A(\lambda^3+\lambda^{1+6/5})=o_A(\lambda^2).
                                                                    \tag{24}
```

Here using p strictly below three matters. Next, for every policy,

```math
                \|\widehat{h_v(X_t)}_t\|_4\le C\lambda e^{-v/2},
                                 \qquad v\ge0.                       \tag{25}
```

Use (22) with $`f=h_v`$ componentwise. Linear growth and the two convolved point masses give
$`\|h_w\|_8\le C e^{-w/2}`$ and
$`\|h'_w\|_4\le C e^{-w/2}(1+w^{-3/8})`$.
For small w the power comes from the fourth norm in space of the normal density of variance $`1-e^{-w}`$. Bound the square of the fourth norm of a stochastic integral by C times the integral of squared fourth norms of its integrand, by the fourth-moment martingale inequality and Minkowski. Apply conditional Jensen and the eighth moment bounds for X and m. The squared singularity $`w^{-3/4}`$ is integrable. This proves (25) just as in [L, (21)]. Under (20) we now have $`\|m_t\|_4=O_A(\lambda+\lambda^{3/4})`$, by (25) and ordinary Jensen for the contribution of the band.

Apply (22) to $`H_0`$. By (25), the product with m inside the integral has $`L^2(ds\,d\Pr)`$ norm $`o_A(\lambda)`$, uniformly in t. Replacing u in the other integrand by $`u^0`$ costs $`o_A(\lambda)`$ in this same norm: for the derivative the integrated squared norm is

```math
                  O_A(\lambda^3(1+|\log\lambda|)).
```

Indeed for $`w<\lambda^6`$ use the unrestricted $`\|h'_w\|_2^2\le C(1+w^{-1/2})`$ from the two point masses, and above that use the squared supremum from (15) times $`\Pr(X_s\in I_\lambda)`$. The term with $`X_s h_w(X_s)`$ is easier on the bounded band. All replacements are made **before** the outside $`\lambda`$.

It remains to show

```math
  \int_0^\infty\sup_s
     \|\widehat{K_w(X_s)}_s-Q_w\|_2^2\,dw=o_A(\lambda^2).            \tag{26}
```

For fixed $`w>0`$, each component f of $`K_w-Q_w`$ is even, centered and has polynomial growth. Apply (22) once more. For fixed positive lag v in that formula,
$`(f'_v(x)-x f_v(x))u^0(x)^\top`$
is odd, has polynomial growth and its projection goes to zero in second norm uniformly by (23). The replacement error involving e tends to zero by (20), and the second term involving m tends to zero by $`\|m_s\|_4=o_A(1)`$ and $`\|f_v\|_4\le\|f\|_4`$. An integrable bound for the squared norms in v, before the outside factor, is
$`C(\|f'_v\|_2^2+\|f_v\|_{5/2}^2)`$
by the same estimates as in (23). This proves $`o_A(\lambda^2)`$ pointwise in w for the squared prediction, with uniform bounds in s (all bounds can be taken on the integrands at each lag). For the remaining integral in w use (23) and
$`\int_0^\infty\|K_w\|_{5/2}^2dw<\infty`$
from the bounds used for (25). Thus (26) holds. Putting this into (22) for $`H_0`$, with the preceding replacements and (24), proves (21). In particular the unmodified action satisfies (18) and has $`D_T=C_4\lambda^4+C_6\lambda^6+o(\lambda^6)`$ by (19).

### 6. Moving the surface optimally

For $`x\in\mathbb R,\ l\in\mathbb R^r`$ define

```math
 \begin{split}
 P_\lambda(x,l;b,u)
     &=(x^2-1)(b-b^0(x))-\lambda^3 x l^\top (u-u^0(x)),\\
 P_\lambda^*(x,l)&=\max_{(b,u)\in\mathcal B}P_\lambda(x,l;b,u).
 \end{split}
```

The maximum is nonnegative. In (19) the two terms involving $`D_b,e`$ together are $`-\langle P_\lambda(X,L^*;b,u)\rangle`$. By (9) a positive maximum is possible only if

```math
                         \big||x|-1\big|\le C\lambda^3 |l| .         \tag{27}
```

We claim

```math
              \langle P_\lambda^*(X,L^*)\rangle
                         =\lambda^6 C_{\rm move}+o(\lambda^6).       \tag{28}
```

On bounded $`|l|`$ put $`x=\sigma(1+\lambda^3 y)`$ at each jump. Then the maximum divided by $`\lambda^3`$ converges, off $`y=0`$, to the integrand of $`R(\sigma l)`$. One factor $`\lambda^3`$ comes from (12). The two signs give the same integrated answer by symmetry of the limiting Gaussian, with no independence assumption on the actual policy. For the tail use (11), (27) as after (17): the bands $`j\le|l|<j+1`$ contribute at most $`C\lambda^6(1+j)^3e^{-j}`$ apiece. This proves (28). Since §5 supplies a comparison policy, the lower bound in (10) now follows from (18)–(19), keeping the square nonnegative.

For the reverse bound fix $`A>1,\delta>0`$. Choose the first maximizing vertex in a fixed ordering of the vertices for

```math
             P_\lambda(X_t,l_t;b,u),\qquad
       l_t=\operatorname{clip}_A
          \left(\int_0^{(t-\delta)_+} Q_{t-s}\,dY_s\right),           \tag{29}
```

with radial clipping at radius A. This is a rule using the current score and **delayed observations only**. To construct it, take B, independent initial X and an independent r-dimensional Brownian motion D. Given the score, make

```math
              dW_t=\lambda u_t\,dB_t+
                    (I_r-\lambda^2 u_t u_t^\top)^{1/2}\,dD_t
```

and then Y by (5). This is recursive on successive intervals of length $`\delta`$, since (29) uses observations only from completed intervals. More explicitly, construct X first as a process adapted to the starting score and B, without enlarging the filtration by its future. The kernels away from zero are smooth and the delayed integral has a continuous adapted version, also by deterministic integration by parts, so the choice at each step is predictable. W is Brownian by its bracket. At any tie outside the band in (27) with $`|l|\le A`$, enlarge the constant in the band if necessary: the prescribed endpoint strictly dominates all other vertices there by (9). Thus (20) holds with a fixed multiple of A and (21) applies.

We need not assume uniqueness of a maximizing vertex in the Gaussian limit. In fact the regret

```math
  P_\lambda^*(X_t,L_t^*)-P_\lambda(X_t,L_t^*;b_t,u_t)
 \ \le\ C\lambda^3 |X_t|\,|L_t^*-l_t|\,
       {\bf1}_{\{||X_t|-1|\le C\lambda^3\max(|L_t^*|,|l_t|)\}}       \tag{30}
```

follows from the maximizing property and (27). Its mean divided by $`\lambda^6`$, for fixed A and $`\delta`$, has limsup bounded by

```math
               C E[(|Z|+A)|Z-\operatorname{clip}_A Z^\delta|].
```

Indeed the clipped delayed integral changes by $`O_p(\lambda)`$ in every fixed p-th moment **norm** (the subscript denotes dependence of the constant on p) when Y is replaced by W, by the drift in (5); its effect on the difference factor is negligible even with the band restriction by Hölder with $`p>3`$ and the $`O_A(\lambda^3)`$ probability of the enlarged band with $`\max(|L_t^*|,A)`$ from (11). Use that enlarged band throughout, apply (12) for the pair and use the exponential tail as in (28). The constant in the displayed limsup bound is independent of A and $`\delta`$. Take $`\delta\downarrow0`$ at fixed A, then $`A\to\infty`$; Gaussian tails send this bound to zero. Together with (19), (21) and (28) this proves (10).

**Two implications for controls.** First, along any family with $`T\ge\lambda^{-8}`$ achieving the right side of (10) up to $`o(\lambda^6)`$, both the square in (19) and the mean regret on the left of (30) must be $`o(\lambda^6)`$, since they are nonnegative. Here only the left side, defined for every policy, is meant; the bound by the right side uses (29). In particular for the line in (4) write $`a=(b-b_-)/G=u`$. Necessarily

```math
 \left\langle\left|a-
 {\bf1}_{\{G(X^2-1)\ge \lambda^3 X L^*\}}\right|\right\rangle
                              =o(\lambda^3).                        \tag{31}
```

Indeed the regret is exactly this difference times the absolute gap of the two scores in braces. Outside a gap of size $`\eta\lambda^3`$, use the mean regret, for fixed $`\eta>0`$. The time-mean probability of a smaller gap, divided by $`\lambda^3`$, is $`O(\eta)+o(1)`$ by (12): on each limiting line of fixed l the inequality has y-length $`\eta/G`$. Truncate the tail using (11) and the enlarged band $`C\lambda^3(|l|+\eta)`$, then send $`\eta`$ to zero. The same assertion holds with $`L^*`$ replaced by the convolution against Y: on $`|X|\le2`$ the perturbation is at most $`\eta\lambda^3`$ except on an event of probability $`O_\eta(\lambda^p)`$ for arbitrary fixed p by the drift comparison. Outside that region a switch requires one of the two convolutions to be of order $`\lambda^{-3}`$, again negligible by moments.

Second, if the decision depends only on t and $`X_t`$, then the signed pairing in (19) is itself negligible. For a deterministic scalar f,

```math
                |E[f(X_t)L_t^*]|
                 \le C\lambda\int |f(x)|(1+|x|)\,d\gamma(x).        \tag{32}
```

To see this, pair the semigroup martingale of f with the stochastic integral for $`L_t^*`$. The derivative term carries a factor $`\lambda`$, and for $`r=e^{-w/2}`$,

```math
   E|(T_w f)'(X_s)|
      \le \frac{r}{\sqrt{1-r^2}}
                   \int |f(x)|(1+|x|)\,d\gamma(x).
```

Indeed differentiating the Gaussian kernel inserts the standard normal noise; conditioning this noise on $`rX_s+\sqrt{1-r^2}N=x`$ bounds its mean absolute value by $`1+|x|`$. The lag bound is integrable. Apply first to bounded smooth functions and then by approximation to the square-integrable functions used here. With the components of $`X_t e_t`$ as f, (14) shows the signed term in (19) is $`O(\lambda^4\sqrt{D_b})=O(\lambda^7)`$ under (18). The unmodified rule of §5 is itself score-only, which proves the restricted assertion.

### 7. Strictness and the extra vertex

Using only the endpoints in (8) gives

```math
            R(l)\ge \frac{(l^\top d_*)^2}{4G}.
```

This is the area of the triangle between the lines as y ranges from zero to their intersection $`l^\top d_*/(2G)`$. For $`d_*\ne0`$ we have $`d_*^\top\Sigma d_*>0`$: otherwise (7) gives

```math
        d_*^\top u_-+\lvert d_*\rvert^2 e^{s/2}(T_sH)(1)=0
                                                \qquad(s>0).
```

But $`e^{s/2}(T_sH)(1)`$ tends to $`1/2`$ at zero by the one-sided normal limit at the jump, and to $`\int xH(x)\,d\gamma(x)=2(\varphi(1)+1-\Phi(1))>1/2`$ at infinity by differentiating the normal density at correlation zero. The strict inequality follows for example by integrating the normal tail by parts to get $`1-\Phi(1)>\varphi(1)/2`$. Thus $`C_{\rm move}>0`$.

For (4), the scaled endpoints are $`u_-=0,\ u_+=1`$. Hence $`C_4=C_*`$ by (2) and the kernel is strictly negative for positive lag, so $`C_6<0`$, the same for both tables. In the line case the endpoint area is exact:

```math
                  R_{\rm line}(l)=l^2/(4G).
```

In the triangle case the three competing lines after subtracting $`2yb_-`$ are

```math
                          0,\qquad Gy,\qquad 2Gy-l .
```

For $`l<0`$ the middle line does not help. For $`l>0`$ it wins throughout $`0<y<l/G`$, giving area $`l^2/(2G)`$ relative to the baseline decision. Since $`E Z^2=2C_*`$, this yields

```math
 C_{{\rm move},{\rm line}}=\frac{\varphi(1)C_*}{G},\qquad
 C_{{\rm move},{\rm triangle}}=\frac{3\varphi(1)C_*}{2G}.
```

Taking the difference of the gains, not the deficits, proves (3).

The row histograms in this example determine the score-only value through sixth order but not the value with the full history. This last comparison is specific to the exhibited pair: in general even the fourth-order price uses the output geometry of the extremal inputs.
