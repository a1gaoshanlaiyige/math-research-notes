# Critical power beyond the ellipse
## A Gaussian transition, a Poisson experiment, and an extreme-value test for an unrestricted mixture

*Research draft. Proposed proof, no external review or formalization and no priority claim. Inputs: [C, When changing the entire mixing law no longer helps](when-changing-the-entire-mixing-law-no-longer-helps.md), [E, A half-line law at the end of the ellipse](a-half-line-law-at-the-end-of-the-ellipse.md), and the elementary testing arguments of [R, When the optimal testing error oscillates](when-the-optimal-testing-error-oscillates.md), §§3–4 only, not its periodic factor.*

> **导读**　给背景加入一个异常点，和允许整个背景重新分配，是两类不同的问题。越过椭圆以后，后一类的最坏检验风险在很大范围内却与前者相同。这里说明怎样做到：给观察极值的计数各配一个校正。校正量在原假设下几乎没有随机波动。若它在备择下表现反常，就直接检出；否则背景便不能有效抵消异常点带来的极值。
>
> 临界风险从高斯检验过渡到两个泊松点过程之间的检验，最后退化成“有没有看到一个越界点”。在椭圆端点附近，要先乘上半轴投影给出的因子。

### 1. Risk and the three regimes

Fix $`0<\rho<1`$, $`s=\sqrt{1-\rho}`$. Each of $`n`$ independent observations is a fresh draw of
$$
                     Y=X+sZ,\qquad Z\sim\gamma=\mathcal N(0,1),
$$
using the same mixing law for $`X`$ and an independent noise. The null mixing law is $`\gamma_\rho=\mathcal N(0,\rho)`$, giving observed null $`\gamma`$. Alternatives are **all** mixing laws with
$$
                                \Pr(X\ge t)\ge p .                    \tag{1}
$$
Here $`t,p`$ may depend on $`n`$. There is no distance budget. Denote by $`B_n(\alpha)`$ the infimum worst type II error among tests of type I error at most $`\alpha\in(0,1)`$, and by $`R_n`$ the infimum sum of type I and worst type II errors; allow randomization. The answers below also hold with a required atom of mass at least $`p`$ at $`t`$ instead. Write $`\Phi,\bar\Phi`$ for the standard normal cumulative and upper tail functions. All logs are natural. Define
$$
 \begin{gathered}
   h=\log n,\quad m=\sqrt h,\quad L=1-\rho^2,\quad
      \tau=\tfrac12\operatorname{arcosh}(1/\rho),\quad M=1/(2\tau),\\
   x_2=\sqrt{2\rho M\sqrt L}\cosh\tau,\quad
      x_3=(1+\rho)/\sqrt2,\qquad \rho\sqrt2<x_2<x_3<\sqrt2,\\
   \kappa=2/(1+\rho),\qquad \sigma^2=s^2/(1+\rho),\qquad
      R(t)=L^{-1/4}\exp\{t^2/(2(1+\rho))\},\\
   A=\sqrt{2h-\log h},\quad u=(A-t)/s,\qquad
      d=(\kappa t-A)/\sigma,\qquad v=t-x_2m,\qquad
      D(v)=\sqrt{\Phi(\kappa v/\sigma)} .
 \end{gathered}
$$
For all of the following conclusions $`a>0`$ is fixed.

**Theorem 1 (Gaussian).** Suppose $`v\ge -V`$ for a fixed $`V`$ and $`d_+=o(m)`$. Set
$$
             p=\frac{a}{\sqrt n\, R(t) D(v)\sqrt{\Phi(-d)}} .
                                                                         \tag{2}
$$
Then
$$
          B_n(\alpha)\to\Phi(\Phi^{-1}(1-\alpha)-a),\qquad
                           R_n\to 2\Phi(-a/2).                       \tag{3}
$$
The factors in (2) include two distinct transitions in physical units. Near $`x_2m`$ the factor $`D(v)`$ is from the unknown background. Near $`x_3m`$ the factor $`\sqrt{\Phi(-d)}`$ is the surviving fraction in square norm of the single-center kernel before the extreme-value cutoff.

**Theorem 2 (Poisson).** Suppose $`t/m\to x`$ with $`x_3<x<\sqrt2`$. Set
$$
                         p=a m e^{-h+u^2/2}.                          \tag{4}
$$
Then $`B_n(\alpha)`$ and $`R_n`$ tend to the corresponding *simple* testing risks for two Poisson point processes on $`\mathbb R`$ with intensities
$$
 \begin{split}
         \lambda_0(z)&=(2\pi)^{-1/2}e^{-\sqrt2 z},\\
         \lambda_1(z)&=\lambda_0(z)(1+(a/s)e^{b z}),\qquad
                        b=(x-\rho\sqrt2)/s^2\in(1/\sqrt2,\sqrt2).
 \end{split}                                                         \tag{5}
$$
These processes have finite intensity above each fixed lower cutoff but infinite intensity over the whole real line. The simple risks can equivalently be computed as limits using finer finite grids of exceedance counts, as in §6.

**Theorem 3 (extremes).** Suppose $`u_+=o(m)`$, with no upper bound on $`t`$. Set
$$
                           p=\frac{a}{n\bar\Phi(u)} .
                                                                         \tag{6}
$$
Then $`B_n(\alpha)\to(1-\alpha)e^{-a}`$ and $`R_n\to e^{-a}`$.

All three statements permit a factor $`1+o(1)`$ in their specification of $`p`$. For fixed $`x=t/m`$ in the domain of Theorem 2, (4) uses a power of $`\log n`$ in addition to the main power of $`n`$, as in [C, (20)]. For the simple alternative prescribing a null component and a Gaussian contaminant there is extensive prior work, including [Cai, Jeng and Jin, §2.1](https://academic.oup.com/jrsssb/article/73/5/629/7075000) and [Ditzhaus and Janssen, Proposition 4.7 and Remark 4.8](https://arxiv.org/pdf/1709.07264) on critical likelihood limits. Our issue is the passage to the entire composite class (1), where the other observations need not retain the null mixing law. We prove the simple comparisons used in this passage.

### 2. An almost deterministic correction

Write $`\mathcal T f(w)=E f(w+sZ)`$ at real centers, and $`E_0`$ for expectation under $`\gamma`$. With $`x_0>x_2`$ fixed, suppose $`f\ge0`$ vanishes below $`\kappa x_0m`$ and $`\|f\|_{2,\gamma}\le C/\sqrt n`$ for fixed $`C`$. We will use the following correction $`r`$:
$$
 \begin{gathered}
        \|r\|_\infty\le n^{-\epsilon},\quad
             \|r\|_{2,\gamma}\le n^{-1/2-\epsilon},\qquad
                         0\le E_0(f+r)\le n^{-1-\epsilon},\\
        \mathcal T(f+r)(w)\ge0\ \ (w\in\mathbb R),\qquad
                        \mathcal T r(w)\ge0\ \ (w\ge x_0m)            \tag{7}
 \end{gathered}
$$
for some fixed $`\epsilon>0`$, for large $`n`$. The exponent may depend on $`x_0,C,\rho`$.

To prove this, take the correction $`r_0`$ of [C, (6)] with
$$
              |r_0(y)|\le \exp\{-h/2-c h+y^2/4\}
$$
and both conditional sign properties. Keep $`r_0`$ for $`|y|\le Y_1=(\sqrt2+\delta)m`$, where $`\delta>0`$ is so small that $`Y_1^2/4-h/2<ch/2`$. Replace it by $`e^{-ch/4}`$ outside this interval. By the same calculation as [C, (15)], the absolute conditional integral of $`r_0`$ over the discarded region for $`|\kappa w|\le Y_1`$, or over the retained region otherwise, is bounded by
$$
       C' \exp\{-ch/2-(Y_1-|w|)^2/(2s^2)\}.
$$
Indeed the unrestricted maximizer of $`y^2/4-(y-w)^2/(2s^2)`$ is $`\kappa w`$; on either constrained region the maximum occurs at the nearer endpoint with a quadratic drop. The new cap contribution dominates this bound by the Gaussian tail estimate. For $`|\kappa w|\le Y_1`$ the replacement increases the conditional mean of the correction. Otherwise it makes that conditional mean nonnegative. Hence both signs in (7) hold. The remaining bounds follow from [C, (6)] by Cauchy–Schwarz on the discarded region and $`\gamma\{|y|>Y_1\}\le 2e^{-Y_1^2/2}`$. This proves (7).

Whenever $`t\ge x_0m`$ and $`f`$ is nondecreasing, every alternative in (1) thus satisfies
$$
                         E_P(f+r)\ge p\,\mathcal T f(t) .             \tag{8}
$$
We will use this in two ways. If $`f`$ is uniformly small it gives a score directly. For extreme-value indicators, $`r`$ by itself can be checked at negligible null cost, so that the raw counts can be used with a controlled background.

### 3. Gaussian lower bounds

Write
$$
                k_t(y)=s^{-1}\exp\{y^2/2-(y-t)^2/(2s^2)\}.
$$
As in [C, (3)], $`\|k_t\|_{2,\gamma}=R(t)`$ and $`k_t^2\,d\gamma/R(t)^2=d\mathcal N(\kappa t,\sigma^2)`$. We use the simple likelihood calculation of [R, §3]. If one alternative has one-observation density relative to $`\gamma`$ of the form $`1+g_n`$, with
$$
       nE_0 g_n^2\to a^2,\qquad
       n E_0[g_n^2 1_{\{|g_n|>\eta\}}]\to0\quad(\eta>0),              \tag{9}
$$
the simple limiting risks are (3). Indeed the product log likelihood under the null tends to $`\mathcal N(-a^2/2,a^2)`$ by the triangular-array central limit theorem and second-order expansion, with maximum summand tending to zero in probability before taking logs. The likelihood ratios have bounded second moments, so exponential tilting gives $`\mathcal N(a^2/2,a^2)`$ under the alternative. The simple likelihood ratio test then gives both limits. An approximation in product total variation tending to zero suffices.

Pass first to any subsequence on which $`v`$ has a finite limit. Then $`d\to-\infty`$. Use the chi-square minimizer for the prescribed atom $`p`$ from [E, Theorem 3], with compact mixing support. That theorem gives $`\|g_n\|_{2,\gamma}\sim a/\sqrt n`$ by its projection factor $`D(v)`$. It applies also with a coefficient tending to a positive constant: in the proof of [E, (18)–(19)] the fixed coefficient is used only in uniform bounds and upon taking its limit. The strong convergence there of the normalized residual in translated Lebesgue coordinates implies (9). Indeed those squared norms are tight at $`y=\kappa x_2m+O(1)`$ and in that window multiplication by $`e^{y^2/4}/\sqrt n`$ tends uniformly to zero since $`\kappa x_2<\sqrt2`$. Strong square norm convergence gives uniform integrability of the squared translated residual there.

It remains to consider $`v\to+\infty`$, when $`D(v)\to1`$. Use the ordinary mixture with observed density $`1+p(k_t-1)`$. We may drop the shifted tail above $`A`$ in this density, restoring its mass with the null. Here is the needed estimate. The assumption $`d_+=o(m)`$ gives $`u\gtrsim m`$ and $`t>\rho A`$. By the squared kernel identity,
$$
   p k_t(A)\le C m^{-1/2}
                       \frac{e^{-d^2/4}}{\sqrt{\Phi(-d)}}
                   \le C' \sqrt{(1+d_+)/m}=o(1),                    \tag{10}
$$
and $`np\bar\Phi(u)\le C p k_t(A)=o(1)`$ by the Gaussian tail bound and $`e^{-A^2/2}=m/n`$. This makes the product total variation change negligible. For the modified density use
$$
                 g_n=p\big(k_t 1_{\{y\le A\}}-\Phi(u)\big).
$$
It is uniformly small by (10), as $`k_t`$ is increasing up to $`A`$. Moreover
$$
      nE_0 g_n^2=np^2(R(t)^2\Phi(-d)-\Phi(u)^2)\to a^2 .
$$
In fact $`R(t)^2\Phi(-d)`$ grows exponentially in $`h`$ since $`t\ge x_2m-O(1)`$ and $`d_+=o(m)`$. Thus (9) holds. This proves the two Gaussian liminf bounds on every required subsequence.

### 4. Gaussian upper bounds

We use [R, Lemma 2] in this form: it suffices for (3) to produce scores $`U_n`$ satisfying
$$
     E_0 U_n=0,\quad \|U_n\|_\infty=o(1),\quad
       \limsup n E_0 U_n^2\le1,\qquad
        \liminf\inf_{P\in\mathcal A_n} n E_P U_n\ge a'               \tag{11}
$$
for every $`0<a'<a`$. Here $`\mathcal A_n`$ denotes the alternative family. Check the empirical sum of squares besides the ordinary score sum. The former has variance at most $`\|U_n\|_\infty^2`$ times its mean under every i.i.d. law. If it separates from the null mean, reject; otherwise centered score sums obey the triangular-array central limit theorem whenever the mean shift stays bounded and null limiting variance is positive. This is why a bound on the alternative variance is not an added assumption in (11). See that lemma for the degenerate and large-shift cases.

First suppose $`t/m\ge x_2+\delta`$ for fixed $`\delta>0`$. Fix $`x_2<x_0<x_2+\delta`$ with $`x_0<x_3`$. Define
$$
     f(y)=\frac{1}{\sqrt n\,R(t)\sqrt{\Phi(-d)}}
           \begin{cases}
              0,& y<\kappa x_0m,\\
              k_t(y),&\kappa x_0m\le y\le A,\\
              k_t(A),& y>A .
           \end{cases}                                               \tag{12}
$$
This is nondecreasing and has supremum $`o(1)`$ by (10). The tail contribution to $`n E_0 f^2`$ is $`o(1)`$ because $`n\bar\Phi(A)=O(1)`$. The central contribution is $`1+o(1)`$, since
$$
         \frac{\Phi((\kappa x_0m-\kappa t)/\sigma)}{\Phi(-d)}
                                    \longrightarrow 0
$$
exponentially by the fixed separation and $`d_+=o(m)`$. Also
$$
          n p\,\mathcal T f(t)\ge
               (1-o(1))\sqrt n\,p R(t)\sqrt{\Phi(-d)}
                                      \longrightarrow a .
$$
Take $`U_n=f+r-E_0(f+r)`$ with (7). This proves (11) by (8).

For the remaining sequences it suffices to treat $`t/m\to x_2`$. Here $`\Phi(-d)\to1`$. We recall precisely the tests supplied by [E, §§3–4]. For $`h'\ge h`$ with $`m'=\sqrt{h'}`$ and $`m'/m\to1`$, take $`t=x_2m'+v'`$ where $`v'\to w\in\mathbb R`$. For a dense class of nonnegative $`g\in L^2(0,\infty)`$ there is a test $`q_n`$ with
$$
 \begin{gathered}
     \|q_n\|_\infty=o(\sqrt n),\qquad
     E_0 q_n=o(1/\sqrt n),\qquad
     \limsup\|q_n\|_{2,\gamma}\le\|g\|_2,\\
     \mathcal T q_n\ge0,\qquad
       \inf_{z\ge t}\mathcal T q_n(z)/R(t)\ge
                         \int_0^\infty g(y)\eta(y-\kappa w)\,dy-o(1),\\
                   \eta(y)=(2\pi\sigma^2)^{-1/4}e^{-y^2/(4\sigma^2)}.
 \end{gathered}                                                       \tag{13}
$$
The best ratio of the integral in (13) to $`\|g\|_2`$ is $`D(w)`$ as a supremum. Use $`U_n=(q_n-E_0q_n)/(\sqrt n\,\|g\|_2)`$. If $`v\to w`$ is finite take $`h'=h`$. Then $`\sqrt n\,p R(t)\to a/D(w)`$, so (11) holds by choosing $`g`$ close enough to the indicated truncated Gaussian. If $`v\to+\infty`$, take $`m'=(t-w)/x_2`$ for an arbitrarily large fixed $`w`$. Now $`\sqrt n\,p R(t)\to a`$ and $`D(w)`$ can be chosen arbitrarily close to one. The same argument gives (11). This proves Theorem 1 by the subsequence criterion.

### 5. The simple point process comparison

We turn to (4)–(5). The ordinary one-atom mixture with observed density $`1+p(k_t-1)`$ relative to $`\gamma`$ is an alternative. Use coordinates $`z=m(y-A)`$. Under the null the expected counting density of the $`n`$ observations in $`z`$ is
$$
     \lambda_{0,n}(z)=(2\pi)^{-1/2}
                       \exp\{-(A/m)z-z^2/(2h)\}.
$$
For the alternative multiply by $`1-p+p k_t(A+z/m)`$, where
$$
       p k_t(A+z/m)=(a/s)\exp\{b_n z-\rho z^2/(2s^2 h)\},\qquad
                  b_n=(t-\rho A)/(m s^2)\to b .                      \tag{14}
$$
For the allowed $`1+o(1)`$ in (4), use the same factor on the right in (14). On $`z\ge -J`$ with any fixed $`J>0`$ the two intensities converge in $`L^1`$ to (5) by domination, since $`b<\sqrt2`$. The restrictions of the observed point processes to this range converge in total variation to the corresponding Poisson processes there. Indeed the numbers retained are binomial with bounded convergent means and single-trial probabilities tending to zero, hence converge in total variation to the Poisson counts by pointwise probabilities and tightness. Given the counts, the retained positions are i.i.d. with density the corresponding normalized intensity, converging in total variation as well.

No substantial information in this simple comparison is lost as $`J`$ grows. To see this, replace the alternative below $`-J`$ by the conditional null law there, preserving the mass of this region. The squared Hellinger cost for one observation is bounded by
$$
                    C p^2 \int_{z<-J} k_t(y)^2\,d\gamma(y).
$$
In fact the new likelihood ratio there is the average of the original, both are at least $`1-p`$, and the integral of the squared deviation from the average is bounded by that from $`1-p`$. Multiplying by $`n`$ gives at most $`C'e^{-cJ}`$ uniformly for large $`n`$, by (14) and $`2b>\sqrt2`$. Thus the total variation distance for $`n`$ observations is at most $`C'' e^{-cJ/2}`$, using the product Hellinger bound. Under both hypotheses of the modified comparison the discarded observations and the ordering can be recovered conditionally with the same randomization: sample the former from the conditional null and assign labels uniformly. The retained point process therefore suffices.

For fixed $`J`$, the risks of the retained experiments converge to those of the restricted Poisson comparison by total variation. For a level constraint, a vanishing size error is removed at vanishing power cost by scaling the rejection probability for fixed $`\alpha>0`$. Since a restriction cannot be more informative than the full Poisson comparison, the preceding product error bound and $`J\to\infty`$ give the required liminf for Theorem 2.

### 6. A uniform test with corrected exceedance counts

For the simple Poisson risks it suffices to use increasingly fine **finite** grids of upper counts. In detail choose nested finite sets of thresholds whose union is dense and unbounded in both directions, such as dyadic grids on increasing intervals. The upper counts there generate the point-process sigma field, up to null sets under both laws. Every bounded test can be approximated in $`L^1`$ under both laws by tests of finitely many counts, by conditional expectation under the average of the two laws on the increasing sigma fields. As above correct a vanishing level error by randomization. For any fixed grid use the optimal simple tests on its independent Poisson bin counts, taking the final bin to $`+\infty`$ and ignoring values below the smallest threshold. These tests can be chosen nondecreasing as functions of the sample points. Indeed the log likelihood uses per-bin weights
$$
                       \log\frac{\int_{\rm bin}\lambda_1}
                                     {\int_{\rm bin}\lambda_0}.
$$
They are positive and increasing from left to right by (5); the unobserved bin has weight zero. Thresholding with constant randomization on the tie set is monotone as well.

Fix one such grid. For each threshold $`z_j`$ use $`f_j(y)=1_{\{y\ge A+z_j/m\}}`$. Then $`\|f_j\|_{2,\gamma}=O(1/\sqrt n)`$ by §5. Choose fixed $`x_2<x_0<x_3`$. Each $`f_j`$ meets (7) for large $`n`$, and $`t\ge x_0m`$. Use the corresponding corrections $`r_j`$ with a common $`\epsilon>0`$ for the finite grid.

In addition to the monotone count test, reject when, for any of these corrections $`r`$, either
$$
       \sum_{i=1}^n r(Y_i)^2>\delta_n,\qquad\text{or}\qquad
                 \left|\sum_{i=1}^n(r(Y_i)-E_0r)\right|>\delta_n^{1/4},
              \qquad\delta_n=n^{-\epsilon}.                          \tag{15}
$$
The null rejection probability of these extra tests is $`o(1)`$ by (7) and the first two moment bounds. Uniformly for alternatives with $`n E_P r^2>2\delta_n`$, the first test rejects with probability tending to one, since the variance is bounded by $`n^{-2\epsilon}`$ times the mean of that sum. On the remaining alternatives, if $`n|E_P r-E_0r|>2\delta_n^{1/4}`$ the second test rejects with probability tending to one by Chebyshev.

Thus apart from alternatives already detected with probability tending to one, (7)–(8) imply at every grid threshold
$$
 \begin{split}
   n E_P f_j
       &\ge n E_0 f_j+np\,\mathcal T f_j(t)-o(1)\\
       &\ge n E_{\rm atom} f_j-o(1),                                 \tag{16}
 \end{split}
$$
where the subscript denotes the ordinary one-atom mixture of §5. Here the errors are uniform: $`n E_0(f_j+r_j)\le n^{-\epsilon}`$ and (15) has accounted for the change in the mean of $`r_j`$. This step is needed because (1) alone would give only the signal contribution and not the null background term.

Couple the alternative and ordinary samples using the same independent uniforms and their respective quantile functions. By (16) the chance that a given point crosses a given threshold in the ordinary sample but not in the alternative sample is at most $`o(1/n)`$. By a union bound over $`n`$ points and the fixed grid, with probability $`1-o(1)`$ the alternative dominates every ordinary grid bin location coordinatewise. The monotone count test thus has at least the ordinary power up to $`o(1)`$. As the ordinary and null count laws approach their Poisson grid laws by §5, and (15) adds negligible null size, the composite limsup is at most the two simple grid risks. Take arbitrarily good fixed finite grids as explained above. This proves Theorem 2, without claiming full equivalence of experiments for statistical decisions other than the specified testing risks.

### 7. The extreme regime

Under (6) choose $`w_n\to\infty`$ so slowly that $`w_n(1+u_+)/m\to0`$. Then
$$
    n\bar\Phi(A+w_n/m)\to0,\qquad
                \frac{\bar\Phi(u+w_n/(sm))}{\bar\Phi(u)}\to1 .
$$
The first estimate follows from $`n\bar\Phi(A)=O(1)`$ by translating the tail. For the second integrate the logarithmic derivative of the survival function, bounded in modulus by $`C(1+u_+)`$ on a vanishing right neighborhood by the Gaussian tail bound. Reject for any observation above $`A+w_n/m`$. The null cost tends to zero and every alternative has acceptance probability at most $`e^{-a}+o(1)`$ by (1) and monotonicity of the Gaussian shift. Randomize on acceptance to fill level $`\alpha`$ for the level-constrained problem.

For the lower bound use the ordinary mixture. Suppose a draw is called marked if it comes from the added component **and** exceeds $`A`$. The probability that none is marked is
$$
                         (1-p\bar\Phi(u))^n\longrightarrow e^{-a}.
$$
Conditional on this event the draws are still i.i.d., with relative density
$$
                    \frac{1-p+p k_t(y)1_{\{y\le A\}}}{1-p\bar\Phi(u)} .
$$
The squared $`L^2(\gamma)`$ norm of its difference from one, multiplied by $`n`$, is at most
$$
     C n p^2\int_{y\le A}k_t^2\,d\gamma
                        \le C' (p k_t(A))^2=o(1).
$$
Indeed the squared kernel measure (3) of [C] has mean $`\kappa t`$ at least a fixed multiple of $`m`$ above $`A`$ for large $`n`$, so its integral up to $`A`$ is at most $`C/m`$ times its density there. Use $`e^{-A^2/2}=m/n`$ and
$$
               p k_t(A)=\frac{(a+o(1))e^{-u^2/2}}{s m\,\bar\Phi(u)}
                          \le C(1+u_+)/m\longrightarrow0 .
$$
Thus the conditional product law tends to the null in total variation. Every test of size $`\alpha_n`$ has type II error against this mixture at least $`e^{-a}(1-\alpha_n)-o(1)`$. This supplies both lower bounds and proves Theorem 3.

The three proofs share the same distinction. For a lower bound on the minimax risk one particular alternative suffices. For an upper bound, a test valid for that alternative alone is not enough. In the Poisson region especially, the corrected counts are what restore the missing comparison to the whole background.
