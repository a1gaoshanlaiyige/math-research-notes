# One cut or two in a rare feedback event
## A strict price for monotonicity, even after mixing

*Research draft. We use [T] for a stochastic comparison, [S] for transferring witnesses and [P] for the fourth-order expansion. No external review, formal verification or priority claim.*

> **导读**　把一个区间内的补偿量按分数高低调节，一道分界够不够？即使允许用看得见的全部历史决定门槛、颠倒方向、混合任意多个单门槛函数，仍然不够。最优曲线有时要在两端都开，在中间关。我们给出一个可以用整数运算复核的时间点。
>
> 一道分界的代价从指数常数的三次项就看得出来。允许两道分界，至少到四次项为止没有损失。比较对象是编码展开所用的连续控制问题。这里没有把连续控制的限制解释成某类有限长编码器的必要条件。

### 1. A public decision about a current score

Use [T, *A deterministic tree test for the price of feedback*](a-deterministic-tree-test-for-the-price-of-feedback.md), with the input in its continuous experiment renamed $`\eta`$. For $`0<a<2,\ b_-<b_+`$, set

```math
 l=1-a/2,\qquad h=1+a/2,\qquad
 {\cal B}_a=\operatorname{conv}\{(b_-,l),(b_-,h),(b_+,0)\}.
```

The control $`(b_t,\eta_t)`$ is predictable in a filtration with Brownian motions B and W, and lies in this triangle. With $`\gamma`$ standard Gaussian law and $`\lambda>0`$ small,

```math
 \begin{split}
 dX_t&=-X_t\,dt/2+dB_t,\quad X_0\sim\gamma,\qquad
 dY_t=dW_t-\lambda\eta_t X_t\,dt,\quad Y_0=0,\\
 d[B,W]_t&=\lambda\eta_t\,dt,\qquad
 g(x)={\bf1}_{|x|<1},\qquad b^0(x)=b_-g(x)+b_+(1-g(x)).
 \end{split}
```

Only Y is public. Write $`\pi_t`$ for conditional expectation given its record through t, or for the conditional law of $`X_t`$, and $`m_t=\pi_t[\eta_t X_t]`$. At duration T minimize

```math
 D_T=\frac1T E\int_0^T
   \left[|b_t-b^0(X_t)|\,|1-X_t^2|+\tfrac12\lambda^2 m_t^2\right]dt .
                                                               \tag{1}
```

The unrestricted infinite-duration value $`\Delta`$ is as in [T, (2)]. In the channels of [T, §1] it is the amount subtracted from the ideal logarithmic gain at a **fixed** channel. Below we compare restrictions of this continuous experiment.

For a positive integer r let $`{\cal U}_r`$ be the closed convex hull in $`L^2(\gamma)`$ of functions zero off $`(-1,1)`$, taking values $`\pm1/2`$ inside with at most r cuts (changes of sign). Allow either starting sign. Use right-continuous representatives in the open interval, zero at the two outer endpoints. These functions have variation at most r inside, including after mixing. At a cut we always use the value from the right, including in sign formulas below. In detail the elementary cuts are parametrized by a sign and r ordered points of $`[-1,1]`$, with absent cuts placed at 1. The parametrization is continuous in second norm. Barycenters of probability laws on this compact parameter set give precisely the closed convex hull: convergence of barycenters in norm under weak convergence follows by uniform finite-dimensional approximation of the continuous parametrization. They give the asserted versions by bounded convergence; representatives are measurable also by taking right averages. In particular $`{\cal U}_r`$ is compact, invariant up to versions under reflection and sign reversal, and contains
$`u^\pm=\pm g\operatorname{sign}(x)/2`$.

For the restricted problem we allow arbitrary public history. Require a publicly chosen, jointly measurable adapted $`w_t\in{\cal U}_r`$ with

```math
 \left|E[\eta_t\mid Y_{\le t},X_t]-(g+a w_t)(X_t)\right|
 \le \frac{2}{b_+-b_-}\,E[|b_t-b^0(X_t)|\mid Y_{\le t},X_t]
                                                               \tag{2}
```

almost everywhere. Thus at the ideal action $`b=b^0`$ we restrict only the conditional mean, and allow errors proportional to the departure from that action. All our upper constructions for (1) actually use $`b=b^0,\ \eta_t=(g+a w_t)(X_t)`$. A single cut means a threshold **within** the compensating interval, not counting the two fixed endpoints of that interval. The class for $`r=1`$ allows any convex mixture of increasing and decreasing single steps and constants. It need not consist of monotone functions.

Write $`\Delta_r^-,\Delta_r^+`$ for the lower and upper limits as $`T\to\infty`$ of the infimum of (1) with (2). We do not assume that forgetting history preserves (2).

Use $`\varphi`$ for the density of $`\gamma`$, $`(f,h)=\gamma(fh)`$, and set

```math
 \begin{split}
 {\cal L}f&=(f''-xf')/2,\quad Df=f'-xf,\quad T_y=e^{y{\cal L}},\\
 H&=xg,\qquad A=\varphi(0)-\varphi(1),\qquad K_y=D T_y H,\qquad
 q_y=(K_y,g)=2\varphi(1)T_yH(1),\\
 \sigma^2&=\int_0^\infty q_y^2dy,\qquad S_0=A/\sigma,\qquad
 R(y)=\sigma^{-2}\int_0^\infty q_z q_{z+y}\,dz,\\
 P_r(y)&=-\min\{(K_y,u):u\in{\cal U}_r,\ (x,u)=-A R(y)\},\qquad
 \chi_r=\sigma^{-2}\int_0^\infty q_y P_r(y)\,dy .
 \end{split}                                                       \tag{3}
```

Omitting the index on P or $`\chi`$ means allowing all $`|u|\le g/2`$. These conventions agree with [S, *The slope of a rare-event budget for feedback coding*](the-slope-of-a-rare-event-budget-for-feedback-coding.md) by negation. The limits without restrictions and their coefficients are given by [S] and [P, *The shape of the most expensive perturbation in a feedback budget*](the-shape-of-the-most-expensive-perturbation-in-a-feedback-budget.md).

**Theorem 1.** For every sufficiently small fixed $`a>0`$, the following limits exist, with the same answer for either sign:

```math
 J_r(a)=\lim_{\lambda\downarrow0}-\lambda^2\log \Delta_r^\pm(\lambda,a),
 \qquad J(a)=\lim_{\lambda\downarrow0}-\lambda^2\log\Delta(\lambda,a).
```

In the limit $`a\downarrow0`$ one has

```math
 \boxed{\begin{split}
 &0<\chi_1<\chi_2=\chi,\qquad
 J(a)-J_1(a)=S_0^2(\chi-\chi_1)a^3+O(a^4),\\
 &0\le J(a)-J_2(a)=o(a^4).
 \end{split}}                                                     \tag{4}
```

The conclusions hold also with (2) replaced by the stricter ideal-action requirement just described. No equality of the two-cut and unrestricted costs at fixed positive width is claimed. For each sufficiently small fixed width, even the less restricted single-cut cost divided by the unrestricted cost grows exponentially in $`1/\lambda^2`$, with positive limiting scaled logarithm $`J(a)-J_1(a)`$.

For computing $`P_1`$ one needs only the planar convex hull of the points

```math
        \pm\big(\varphi(1)-\varphi(z),\ \varphi(z)T_yH(z)\big),
                       \qquad -1\le z\le1 .                        \tag{5}
```

Indeed the first and second entries are the two functionals in (3) on a step high to the left of z and low to the right, or its negative. Use $`\varphi K_y=(\varphi T_yH)'`$ and oddness of $`T_y H`$.

We first establish the exact tree comparison for the restrictions. It would not suffice to average controls after a public change of law: the weights in such an average can depend on the score, thereby spoiling a bound on the number of cuts.

### 2. Necessity, keeping realizations on the tree

Use the trees in [T, §1]. Each edge has positive duration and constant input v; every branch has $`\int v^2/2\le E`$. A witness starts at density 1 relative to $`\gamma`$, has probability densities $`\rho_t`$ bounded in second norm, and satisfies

```math
 \begin{split}
   j_t=(g+a u_t)\rho_t,\qquad u_t\in{\cal U}_r,\quad (x,j_t)=0,\\
   \frac d{dt}(f,\rho_t)=({\cal L}f,\rho_t)+v_t(Df,j_t)
 \end{split}                                                       \tag{6}
```

for all polynomials in integrated form including endpoints. The first line holds almost everywhere, with measurable selectors. Shared edges have **one** witness, and all outgoing edges start at the incoming endpoint. Write $`B_r(a)`$ for the supremum of energies E at which every such finite tree admits a witness. Clearly $`B_r\le J`$ where here and for all positive widths J denotes the unrestricted tree budget in [T]. The two definitions of J agree near zero by [S]. The function $`B_r`$ is nondecreasing because the classes are convex and contain zero.

We show

```math
 \limsup_{\lambda\downarrow0}-\lambda^2\log\Delta_r^-(\lambda,a)
                              \le B_r(a).                           \tag{7}
```

Choose an energy E strictly below the limsup, and any tree as above. Along a sequence of $`\lambda`$'s there are blocks of length covering the longest path with expected **total** cost at most $`\exp(-(E+\delta)/\lambda^2)`$ for some $`\delta>0`$. Indeed choose arbitrarily long near-achieving experiments with an exponential margin and take a deterministic block with small cost by averaging over disjoint blocks. Use local time zero at its start. Keep the actual public past, (2) and the actual posterior throughout this argument.

Let $`I_t`$ be the innovation, locally $`dI_t=dY_t+\lambda m_t\,dt`$. On each branch change public law by

```math
 L_t=\exp\left(\lambda^{-1}\int_0^t v_s\,dI_s
                    -\frac1{2\lambda^2}\int_0^t v_s^2 ds\right).
```

The innovation is public Brownian motion. These laws agree up to each branch point, initial public history included. On public variables write $`E^v`$ for the shifted expectation. We recall the precise estimates from [T, §3]. With $`H_i`$ the normalized probabilists' Hermite polynomials, the public equation is

```math
 d\pi_t H_i=-\tfrac i2\pi_t H_i\,dt+
       \big(\pi_t[\eta_t D H_i]+m_t\pi_t H_i\big)
                        (v_t\,dt+\lambda\,dI_t^v),                 \tag{8}
```

where $`I^v`$ is Brownian under the shifted law. All fixed powers of $`\pi_t|x|^k`$ have uniformly bounded shifted expectations on the block. Indeed [T, (10)] bounds the $`c/\lambda^2`$-norm of $`\pi_t e^{\kappa x^2}`$ for small constants, uniformly over all original times. Hölder with the density $`L_t`$ of bounded energy gives the assertion. The shifted expectation of the integral on each path of

```math
       m_t^2+\pi_t[|b_t-b^0(X_t)|\,|1-X_t^2|]
```

tends to zero. Use $`\log L_t\le(E+\delta/2)/\lambda^2`$ and the original cost there, including a factor $`2/\lambda^2`$ for $`m^2`$. Elsewhere the shifted probability tends uniformly to zero by the Gaussian tail, and the stated moments suffice.

We may therefore replace the flux on polynomials under the integral in (8), and in the test for $`m_t`$, by the compactly supported positive measure

```math
               d\mu_t(x)=(g+a w_t)(x)\,d\pi_t(x).                   \tag{9}
```

The integrated errors in absolute value tend to zero in shifted expectation. Off a strip around $`\pm1`$ this follows by (2), truncating unbounded tests by the moment bounds. The expected posterior mass of the strip is small uniformly as its width goes to zero, by the second bound in [T, (12)]. For clarity, that bound is unchanged at a later block: tilt the full law just on this block with W in place of I, so B acquires drift $`v\eta`$ of bounded energy. Remove this drift by a second exponential, recovering stationary OU on this block since the original starting marginal is $`\gamma`$ and neither full change alters it. The ratio of public and full exponentials is $`\exp\int v(m-X\eta)\,dt`$, with all fixed moments bounded under the full tilt as in [T, §3] (block length fixed). This gives $`E^v\pi_t f\le C\|f\|_2`$ for nonnegative f, without discarding initial information.

In (8), the $`m_t\pi_t H_i`$ drift integral tends uniformly to zero in probability by Cauchy, and the stochastic integrals including their factor $`\lambda`$ do so by the second moment maximal inequality. The initial $`\pi_0 H_i`$ converge in probability to $`\gamma H_i`$. For $`i\ge1`$ this follows from the original equation with zero tilt starting at the very beginning of the experiment: each exponentially damped convolution has second moment $`O_i(\lambda^2)`$ uniformly in time, by the moment bounds under the original law. The public law at block start has not changed.

Now couple the shifted public paths of the finite tree with identical records on common prefixes, by sampling successive conditional continuations on the space of continuous public records. All public quantities can be taken as measurable versions on these records, with equalities in time almost everywhere when appropriate. By the preceding convergence there is a sequence of **realized** trees with all the listed errors going to zero simultaneously for every fixed polynomial. Indeed use the finite union bound over paths and diagonalize over degrees before taking realizations. Require also the almost sure identities, including $`\pi_t`$ probability measures representing the public moments for almost every t. Denote the sequence by subscripts n. In particular

```math
 \begin{split}
 \pi_{n,t}H_i
 &=\gamma H_i+\int_0^t[-\tfrac i2\pi_{n,s}H_i+
                    v_s\mu_{n,s}(D H_i)]\,ds+o(1),\\
 &\int|\mu_{n,t}(x)|\,dt=o(1) ,
 \end{split}                                                       \tag{10}
```

with uniform error in t in the first line; $`\mu(x)`$ denotes the first moment.

Pass to a subsequence with weak convergence of the measures $`dt\,\mu_{n,t}`$ on each closed edge times $`[-1,1]`$ to $`dt\,\mu_t`$; mass per unit time is bounded by 2. Then for every i the left side of (10) converges uniformly to the solution with that limiting forcing and no error. Indeed the primitives of the forcing terms converge uniformly by weak convergence and their bounded slopes.

Here one must still recover an actual density and a selector. At time t the limiting moments act on polynomials f as

```math
           \gamma f+\int_0^t v_s\mu_s(D T_{t-s}f)\,ds .
```

This defines a bounded functional on second norm, uniformly on our fixed finite paths. For $`0<z\le T`$,

```math
         \sup_{|x|\le1}|D T_z f(x)|\le C_T z^{-3/4}\|f\|_2 .
```

In fact the OU transition density with respect to $`\gamma`$ at such x has supremum $`O_T(z^{-1/2})`$ by completing the square. Use Cauchy and the derivative formula with one standard normal factor and multiplier $`e^{-z/2}/\sqrt{1-e^{-z}}`$. The singularity is integrable since v is bounded on this tree. Write $`\rho_t`$ for the representing density. For almost every t we now have $`\pi_{n,t}\Rightarrow\rho_t\,d\gamma`$: all moments converge, tightness follows from the second moment and higher moments allow passage to subsequential limits. A probability limit with the indicated moments agrees with the signed density, since its even moments give finite exponential moments by comparison with $`|\rho_t|\,d\gamma`$ using the series of the hyperbolic cosine. Thus the Fourier transforms agree. Weak continuity in second norm of $`\rho_t`$ follows from its uniform bound and continuous coefficients, so positivity and mass one extend to every endpoint.

For almost every t the distribution functions consequently converge uniformly, the limit having no atoms. For a fixed polynomial f,

```math
 \int f(g+a w_{n,t})\,d(\pi_{n,t}-\rho_t\gamma)\longrightarrow0
```

also in first norm in time: the integrands on the compact interval have uniformly bounded variation including endpoints. This follows by interval integration or directly by the cut representation, including possible atoms at cut points. Take a weak second norm subsequential limit of $`w_n`$ in space-time on each edge. It belongs almost everywhere to $`{\cal U}_r`$ by closed convexity. Testing also with continuous functions of time and using $`f g\rho`$ in space-time second norm identifies $`\mu_t=(g+a u_t)\rho_t\,d\gamma`$ for this limiting selector u. The equality first holds on polynomials and therefore on all continuous tests of the compact support. Now (10) gives (6). The shared endpoints were kept throughout. This proves (7).

### 3. Sufficiency and transfer between widths

The opposite bound is

```math
       B_r(a-)\le\liminf_{\lambda\downarrow0}
                      -\lambda^2\log\Delta_r^+(\lambda,a).          \tag{11}
```

We give the changes needed in [T, §§4–7]. Take $`a_0<a`$, and energy E below $`B_r(a_0)`$. Use (6) at width $`a_0`$ on the reference tree of [T]. Its estimates (8), (9) apply unchanged, so its moment slack (17) at the larger width holds for the same two extreme functions $`g+a u^\pm`$.

In [T, (20)] restrict the dictionary to $`g+a_0 u`$ with $`u\in{\cal U}_r`$ constant on each partition cell, using a split at zero. This is a polytope: one can use the convex hull of just the cuts at grid points. Indeed averaging a member of $`{\cal U}_r`$ in each cell against **any** cell probabilities produces such a grid mixture. For each elementary cut choose one point per cell with those laws. The sampled list can change sign at most r times by ordering. Average over the points and the mixture. This works also for an empty reference cell by choosing an arbitrary probability within it. Thus the approximation in [T, (21)] holds with no change: average the actual reference selector against the cell probabilities of $`\rho_t\,d\gamma`$; the tests x and the fixed-degree polynomial $`P_0`$ have small oscillation there. Nonemptiness at any needed node also follows by taking nearby times of an outgoing edge and passing to a limit in the finite dictionary, using the reference modulus. Its set of admissible test values is still an interval. The closest-point choice and [T, (22)–(23)] therefore apply on the entire tree, before the next noise increment.

As $`g+a_0 u=g+a(a_0u/a)`$, this choice already belongs to the allowed class at width a. Mixing toward $`g+a u^\pm`$ to cancel the public moment at a mesh point preserves it. The rest of [T] uses only the bounded grid functions, these comparisons and the posterior equations. In particular the estimates (24)–(25) there use the same finite cell tests, the drift bound (26) and alarms (29) are unchanged, and the blind policy $`g`$ belongs to our class. The resulting policy uses only past public decisions and the current score. Formula (30) there gives for any $`R<E`$ the bound $`C(1+1/T)\exp[-R/\lambda^2]`$ plus an arbitrarily small error uniform in duration for each sufficiently small fixed $`\lambda`$. This proves (11), including in the stricter class.

We record in some detail why there are no exceptional small widths even for these non-pointwise selector constraints. Put

```math
 S_r(a)=\sqrt{2B_r(a)}/a,\qquad S_r(0)=S_0.
```

For compactness at a fixed finite tree we can pass to limits in (6), also when widths and inputs converge. Use the weak state and flux compactness in [T, §2]. At each time weak second norm convergence of probability densities against $`\gamma`$ implies uniform distribution-function convergence here. The same bounded variation argument after (10) recovers a selector in $`{\cal U}_r`$. Thus the endpoint budget is included, by decreasing all inputs slightly and passing to a limit. We claim

```math
 \left|\frac{\log S_r(b)-\log S_r(a)}{b-a}-\chi_r\right|
                       \le C b\qquad(0\le a<b\ll1).                \tag{12}
```

Here is a verification of the hypotheses of the transfer argument [S, §§2–7], so that its use does not require closure of the selector class under arbitrary local changes. Write $`v=a\beta,\ \rho=1+a z,\ A_t=(|H|/2,\rho_t),\ B_t=(H,z_t)`$. At input norms at most $`3S_0+1`$, [S, (5)–(8)] give

```math
 \begin{split}
 \sup_t\|\rho_t-1\|_2&=O(a),\qquad A_t=A+O(a^2),\\
 B_t&= B_t^0+a G_t(u)+O(a^2),\\
 B_t^0&=\int_0^t q_y\beta_{t-y}\,dy,\qquad
 G_t(u)=\int_0^t\beta_{t-y}(K_y,u_{t-y})\,dy .
 \end{split}
```

Only the box bound on u enters. The initial $`S_r(a)=S_0+O(a)`$ follows as in [S, §2], using clipped multiples of the odd selector $`u^+`$ in one direction and a single reversed q profile in the other.

The minimum in (3) exists at each y by compactness and the availability of $`u^\pm`$. It is continuous for $`y>0`$ by mixing toward those extremes to adjust moments; $`0<P_r(y)\le P(y)`$ follows by using $`R(y)u^--(1-R(y))g/2`$ and $`q_y>0,\ R(y)<1`$. For [S, (11)] at sign s and endpoint t let $`d=\|\beta_{t-\cdot}-s(A/\sigma^2)q\|_{L^2(0,\infty)}`$ with zero extension. The estimates used there become

```math
        sG_t(u)\ge-A\chi_r-C(d+a),\qquad
        sG_t(u^*)\le-A\chi_r+C(d+a).
```

For the first, the comparison of the actual Gaussian moment at lag y to $`-s A R(y)`$ uses just mixing with $`u^\pm`$. For the second, at each mesh value of the estimated lag in [S, (13)] take a minimizer from (3), reflected for a negative sign, and mix toward $`u^\pm`$ to match the moment in the old state. This is one additional selector on the old tree. The estimate of the effect of each mixing is unchanged: on kept lags the fraction is at most $`C(d+a)e^{y/2}/\min(y,1)`$; [S, (10)] bounds the kernel pairing by $`C e^{-y/2}\sqrt{\min(y,1)}`$, using only near-endpoint moments and the box. The lag derivative estimate there uses the same hypotheses. The omitted lags still cost $`O(d+a)`$. Thus [S, (14)–(17)] hold with $`\chi_r`$; none of their estimates require any selector operation beyond those just specified.

Finally [S, (20)] first keeps the old selector or mixes the old and the additional selector with scalar weights. The signed difference $`2u^*-u`$ occurs only in a bound, never as an action. The correction in [S, (21)] mixes the resulting selector with one of $`u^\pm`$, again with scalar weights at each time. Thus the signed path before checking exactness uses only selectors in $`{\cal U}_r`$. The estimates (22)–(25) there use only the preceding bounds and the box. They remove the clipping and give

```math
 S_r(a+\delta)\ge(1+\chi_r\delta-Ca|\delta|)S_r(a)
                                     \quad(0<|\delta|\le a^3).
```

Reversing and subdividing as in [S, §7] proves (12). The constants in the comparisons can be independent of r: the estimates use the box, the same extreme selectors and $`0<\chi_r\le\chi`$; no variation bound is needed in those estimates. Compactness was applied at each fixed r. Together (7), (11), (12) show that $`J_r(a)=B_r(a)`$ at all sufficiently small positive widths and

```math
         J_r(a)=\tfrac12 S_0^2a^2+S_0^2\chi_r a^3+O(a^4).           \tag{13}
```

### 4. The sign pattern in the local problem

By [P, §2] the unrestricted minimizer in (3) is unique up to null sets, and is given by

```math
      u_*(y,x)=-\tfrac12 g(x)\operatorname{sign}(K_y(x)+d(y)x),
                         \qquad d(y)>0.                             \tag{14}
```

The equation for its multiplier is

```math
          \int_{\{0<x<1:\, |K_y(x)|>d(y)x\}}x\varphi(x)\,dx
                         = A(1-R(y)).                             \tag{15}
```

We show (14) has at most **two** cuts for every y. It is important not to assume the monotonicity of $`K_y(x)/x`$ for all lags: it can turn near the outer endpoint for very short lags.

Write $`m=e^{-y/2},\ V=1-m^2,\ \xi=mx,\ z=\xi/V`$. In this section $`0<x\le1`$. Put

```math
 \begin{split}
 p_\mp&=\varphi((1\mp\xi)/\sqrt V)/\sqrt V,\quad
 C=p_-+p_+,\quad B=p_--p_+,\quad
 P_0=\Phi((1-\xi)/\sqrt V)+\Phi((1+\xi)/\sqrt V)-1,\\
 T&=T_y H(x)=\xi P_0-VB,\qquad K=K_y(x)=m(P_0-C)-xT .
 \end{split}                                                       \tag{16}
```

Here $`\Phi`$ is the standard normal distribution function. Reflection gives $`T>0`$; $`C/B=\coth z`$. Write $`r(z)=z\coth z`$ locally, unrelated to the number of cuts. We have

```math
 r(z)\le r(m/V)<1/V,\qquad
 K'=(2V-1/V+r(z))B-2\xi P_0<0 .                                   \tag{17}
```

In fact $`r`$ is increasing, and $`\operatorname{arctanh}m<m/V`$ by integration. Differentiate (16) to get (17) and use $`\xi P_0>VB`$. The signs $`K_y(0)>0>K_y(1)`$ are given in [P, §2]. Thus (14) always has precisely one switch on the negative side at $`-t_1`$, with $`K_y(t_1)/t_1=d(y)`$.

We next prove strict decrease of $`K/x`$ whenever $`V\ge .07`$. By (16)–(17) this is equivalent to

```math
           (1+x^2)T/B> V(r(z)-1)+x^2(r(z)-1/V).                   \tag{18}
```

For $`V\ge1/2`$ use $`r(z)-1\le z^2/3`$, obtained by multiplying by $`\sinh z`$ and comparing coefficients. The right side is then at most
$`x^2m^2(x^2/V-2)/(3V)\le0`$.

For $`.07\le V\le .5`$, $`r`$ is convex since $`r''=2(r-1)/\sinh^2 z`$. Write

```math
 b=m/V,\quad e_0=2b/(\exp(2b)-1),\quad
 M=V(r(b)-1)=m-V+V e_0,\qquad D_0=1/V-r(b)=1/(1+m)-e_0 .
```

The right side of (18) divided by $`1+x^2`$ is at most

```math
 \frac{x M-x^2D_0}{1+x^2}\le\frac{\sqrt{M^2+D_0^2}-D_0}{2}.
```

On the other hand

```math
 T/B=\int_0^1 s\exp[(1-s^2)/(2V)]
                  \frac{\sinh(sz)}{\sinh z}\,ds
```

decreases with x by monotonicity of r. Its value at 1 is at least
$`.54\sqrt{2\pi V(1-V)}-V`$:
use $`B\le\varphi(0)/\sqrt V`$ and
$`P_0(1)\ge\Phi(.132)-\Phi(-2.414)>.54`$.
Here are outward bounds, using the endpoints for m, $`e_0`$ and the concave last lower bound.

| V range | upper M | lower $`D_0`$ | upper on right after division | lower $`T/B`$ |
|---|---:|---:|---:|---:|
| .07 to .30 | .902 | .478 | .272 | .275 |
| .30 to .40 | .580 | .460 | .141 | .263 |
| .40 to .50 | .465 | .385 | .110 | .176 |

For example the upper bounds on $`e_0`$ are respectively .022, .083 and .178. This proves (18). There is at most one further switch, at $`t_2>0`$ with $`K_y(t_2)/t_2=-d(y)`$. In the absence of that switch put $`t_2=1`$. Thus the high set is

```math
                  (-1,-t_1)\ \cup\ (t_2,1).                       \tag{19}
```

### 5. Short lags and a strict two-cut example

For $`0<t<1`$ let $`W(t)=T_{-2\log t} H(1)`$ and $`F(t)=W(t)/t`$. Here W is a scalar function, not the Brownian motion. Both are increasing. Indeed in (16) take $`m=t,\ x=1`$. Differentiating in m gives

```math
              m W'(m)-W(m)=(B-m C)/V>0
```

by (17)'s hyperbolic tangent inequality. Hence $`q_y`$ is decreasing, with $`q_{0+}=\varphi(1)`$, and

```math
        1-R(y)\le\frac{q_{0+}^2}{\sigma^2}\,y<2.5y .
```

For the first inequality use $`q_z\le q_{0+}`$ in the integral of $`q_z(q_z-q_{z+y})`$. For the second use $`\sigma\ge 2\varphi(1)(1-\gamma g)`$ from the proof of [P, (11)] and $`\gamma g<.683`$.

Define $`t_c\in(0,1)`$ by

```math
           \varphi(t_c)=\varphi(1)+A R(y).
```

This is the negative-side cutoff if only one cut is used in (19). For $`V\le .07`$ we have $`y\le1.04V`$ and $`A/\varphi(0)<.394`$, giving

```math
 t_c^2\le -2\log(1-1.04\cdot2.5\cdot .394 V)
                 < 1.48^2 V,\qquad t_c<.392 .
```

At $`x=t_c`$ we have $`P_0>.98,\ C<.12`$, using (16) with $`1-\xi\ge .608,\ 1+\xi\ge1`$. These inequalities follow from
$`\Phi(.608/\sqrt{.07})-\Phi(-1/\sqrt{.07})>.98`$
and the two density bounds at the same arguments divided by $`\sqrt{.07}`$; for these bounds the densities after division increase with V. Thus

```math
     K_y(t_c)/t_c\ge m[(1-t_c^2)P_0-C]/t_c>.47 m/\sqrt V .
```

Likewise $`P_0>.96,\ C<.27`$ for $`x\le1/2`$, so K is positive there. For $`1/2\le x\le1`$,

```math
      -K/x\le m C/x < .42m/\sqrt V .
```

Indeed with $`s=1-x`$, use $`\log(1/x)\le s+s^2`$ and $`1-\xi\ge s`$ for the first density. Its contribution to $`\sqrt V C/x`$ is at most $`\varphi(0)\exp(V/(2(1-2V)))<.416`$; the other contributes less than .001. Consequently $`d=K_y(t_c)/t_c`$ satisfies (15) with the set there exactly $`(0,t_c)`$ up to endpoints, by (17). This proves (19) also for the remaining lags, always with $`t_2=1`$ there.

We next certify a change in (19) at the particular lag $`y_0=-2\log(.7)`$. With $`m=.7,\ V=.51`$ the inequalities needed are

```math
 \begin{split}
        R(y_0)&<.531<
                   \frac{\varphi(.638)-\varphi(1)}{A},\\
        K_{y_0}(.638)/.638+K_{y_0}(1)&<-.001 .
 \end{split}                                                       \tag{20}
```

The last two numerical tests are direct from (16): the ratio on the right in the first line lies between .5319 and .5321, and K at the two points is respectively in $`(.08658,.08660)`$ and $`(-.13694,-.13692)`$. We include an integer certificate for the integral test in §6. All pointwise Gaussian estimates in §§4–5 may for instance be checked by the series specified there, bounding square roots by consecutive multiples of $`10^{-10}`$.

Since $`V>1/2`$, (18) holds. If $`t_2=1`$, we would have $`t_1=t_c>.638`$, and
$`d=K_{y_0}(t_c)/t_c<-K_{y_0}(1)`$,
which would force the second cut after all. Both inequalities (20) persist on an open interval of lags. On that interval (14) takes the value $`1/2`$ on intervals of positive length next to both endpoints and $`-1/2`$ on an intervening interval. It does not belong to $`{\cal U}_1`$. In fact a barycenter taking only the two extreme values agrees almost everywhere with almost every member of the mixture, by integrating its pointwise conditional variance. No single step has this pattern.

By uniqueness of (14), compactness and (19), $`P_1<P=P_2`$ on this open interval and $`P_1\le P=P_2`$ everywhere. This proves the strict comparison of $`\chi`$'s and the first claimed cost difference via (13). It shows why taking a single monotone step and optimizing its location is not enough.

### 6. An integer check on the lag

Change variables $`t=\exp(-z/2)`$ in (3). Then

```math
 R(y_0)=\frac{.7\int_0^1 t F(t) F(.7t)\,dt}
                      {\int_0^1 t F(t)^2\,dt} .
```

Use 1024 equal cells, right values above and left below, using monotonicity, and integrate the weight t exactly. At zero use just zero on the lower side. Add or subtract $`10^{-5}`$ to allow for the fixed-point evaluation of F below. With the common factor suppressed the resulting upper ratio lies between .5302 and .5303.

Here is the check in integer arithmetic. S is the unit scale; division with two slashes means floor, including for negative operands.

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
U = L = z = 0
e = S//10**5
for i in range(1,N+1):
    w = F(i,N)
    U += (2*i-1)*(w+e)*(F(7*i,10*N)+e)
    L += (2*i-1)*max(0,z-e)**2
    z = w
assert 7*U*1000 < 531*10*L
```

We give error bounds so the check does not depend on a numerical library for normal probabilities. The routine ej evaluates the exponential $`E(z)=\exp(-z^2/2)`$ and $`J(z)=\int_0^z E(s)ds`$ at the rescaled argument by the first 201 Taylor terms, the latter integrated term by term. All arguments are nonnegative. Errors at a point clipped to 7 from Taylor truncation are at most $`7\cdot25^{201}/201!`$. In the nonnegative term recursion floors lose at most one unit at each step; any earlier one-unit loss is multiplied over a string of j steps by at most $`25^j/j!`$. Hence each term error is at most $`\exp(25)`$ units, and summation, floors in the second series and final multiplication cost in total less than $`10^{15}`$ units. The square-root truncations in the arguments cost at most $`1/S`$ each in function value by the derivative bounds. Clipping to 7 costs less than $`3\cdot10^{-11}`$ in either value, by the normal tail integral bound $`E(7)/7`$. Thus $`4\cdot10^{-11}`$ suffices for each returned approximation after rescaling.

For $`t=p/d`$, formula (16) gives

```math
 F(t)=\varphi(0)\left[J(z_-)+J(z_+)
       -\frac{\sqrt{d^2-p^2}}p(E(z_-)-E(z_+))\right],
 \qquad z_\pm=(d\pm p)/\sqrt{d^2-p^2}.
```

The coefficient of the difference is below 1500 in all non-endpoint calls; its square-root truncation costs at most $`1/S`$. Use $`.3989422804<\varphi(0)<.3989422805`$, and $`F(1-)=1/2`$. These bounds give error less than $`10^{-5}`$ in every call and justify the indicated directions of rounding. This proves (20).

### 7. Why two cuts preserve the next order as well

It remains to prove the little-oh in (4). Simply identifying the leading local minimizer would leave an $`O(a^4)`$ error. We give the additional argument relative to [P]. The upper radius bound from [P] holds by inclusion. For the lower bound it suffices to run [P, §§5–7] at any fixed

```math
 S_s=S_0(1+\chi a)+s a^2,\qquad s<s_2,
```

with $`s_2`$ defined by [P, (4)–(6)]. This proof uses unrestricted operations on selectors at precisely two steps: a near minimization with a prescribed moment and perturbations of the limiting minimizer at fixed lag. We supply both with only two cuts and convex mixing. We spell out the resulting estimates for the integrated error.

Use the notation of §3 for the current state $`\rho=1+a z`$, $`B=(H,z)`$, $`A_{\rm cur}=(|H|/2,\rho)`$. For a fixed $`\kappa>0`$, the rule is required to have the exact moment $`(x u,\rho)=-B`$ whenever

```math
                    |B|\le A_{\rm cur}-\kappa a^2.
```

Use the lag estimate $`\widehat y`$ of [P, §5]: match the absolute input integral over a fixed old unit window to the corresponding integral of the shifted profile $`k=A q/\sigma^2`$, on the grid from a to $`2\log(1/a)+1`$ with mesh at most a. Use the same tie breaking on all branches, and only past input. As in [S, §3], the window starts at a fixed sufficiently large lag so the absolute derivative of the profile statistic is comparable to $`e^{-y/2}`$.

We want

```math
        (K_{\widehat y},u)\le
      \inf_{\substack{w\in{\cal U}_2\\(x w,\rho)=-B}}
               (K_{\widehat y},w)+O_\kappa(a^4).                  \tag{21}
```

Take a symmetric partition of $`[-1,1]`$ with endpoints including zero and cell lengths at most $`a^{48}`$. Use the finite dictionary of all elementary cuts with at most two changes on that grid. Let $`u_\theta`$ be their mixture with weights in the probability simplex. Minimize

```math
 (K_{\widehat y},u_\theta)+a^{-12}\big[B+(x u_\theta,\rho)\big]^2
                          +a^5\sum_i\theta_i^2 .
```

This has a unique solution, locally Lipschitz in z for fixed a and each estimated lag: the gradient in the weights is strongly monotone with constant $`2a^5`$ and locally Lipschitz in z, so use the two variational inequalities against one another. The minimizer is reflected when z is reflected in space and B changes sign.

A competitor in (21) can be moved to this dictionary by snapping its cuts to grid points before averaging. Its second norm change is $`O(a^{24})`$, since at most two intervals of length $`a^{48}`$ are changed for each elementary step. The change in moment is $`O(a^{24})`$ on the bounded states of §3, and the change in objective is $`O(a^{24-1/2})`$ by [P, (7)] since $`\widehat y\ge a`$. Hence the objective of the chosen mixture is at most the infimum plus $`O(a^5)`$, and the absolute moment error is $`O(a^6)`$ by the uniform first norm bound on the kernel. Correct a positive residual by mixing toward $`u^-`$, and a negative one toward $`u^+`$. As in [P, §5] use the absolute residual divided by the distance in moment to that extreme, lower cutting the denominator at $`\kappa a^2/4`$ and capping the proportion at 1. At the stated slack this corrects exactly and mixes by $`O_\kappa(a^4)`$. This proves (21). The clipped rule is defined even outside the slack region and locally Lipschitz in z, to the uniform norm for each fixed grid. The signed path can therefore be run by [S, §2]. Positivity holds once exact moments are verified on a path.

For a branch stopped at any time up to which there is slack, write $`p(y)=\beta_{t-y}`$ with zero extension beyond t, reflecting the problem if needed so the terminal B is nonnegative. Put $`b=\|p-k\|_{L^2(0,\infty)}`$. Use u at lag y in the formulas below, with zero extension as in [P], and put

```math
 \ell_y=(K_y+d(y)x,u-u_*(y)),\qquad I=\int k(y)\ell_y\,dy .
```

Here $`\ell_y\ge0`$ by (14). We need the two conclusions of [P, (21)]:

```math
    G_t(u)\le-A\chi+C_\kappa(b+a),\qquad I=o(a)\quad(b=O(a)).        \tag{22}
```

Indeed $`B_{t-y}=AR(y)+O(b+a)`$, and $`(x,u)=-AR(y)+O(b+a)`$ on the path. Write $`h_y=\min(y,1)`$. For small $`b+a`$ retain

```math
                y\ge C_1(b+a),\qquad e^{-y/2}\ge C_1(b+a).
```

As in [P, §6], a sufficiently large $`C_1`$ keeps these lags on the path and
$`|\widehat y-y|\le C(b+a)e^{y/2}\le\min(y/2,1)`$.
For a competitor take $`u_*(y)`$, which belongs to $`{\cal U}_2`$ by (19). To match the actual moment mix toward $`u^\pm`$, by at most $`C(b+a)/h_y`$. The endpoint moment gap bound [P, (8)] and the derivative bound there show that this mixing and the kernel change each cost at most $`C(b+a)/\sqrt{h_y}`$. They apply also to the actual u, with Gaussian moment within $`O(h_y)`$ of the endpoint. Thus (21) and $`d(y)\le C e^{-y/2}/\sqrt{h_y}`$ give

```math
         (K_y,u)\le-P(y)+C_\kappa(b+a)/\sqrt{h_y},
         \qquad 0\le\ell_y\le C_\kappa(b+a)/\sqrt{h_y}.            \tag{23}
```

Against k this proves the first estimate of (22), since omitted lags cost $`O(b+a)`$ in that estimate by [P, (7)], and changing p to k there costs $`O(b)`$.

For $`b=O(a)`$ the omitted small lags cost $`O(a^{3/2})`$ in I: subtract $`u^-`$, split at $`|x|=\sqrt a`$ near zero and use the bound on the moment gap to get $`O(\sqrt a+a/\sqrt y)`$ in the kernel term; the multiplier term is $`O(a/\sqrt y)`$. The omitted long lags cost $`O(a^2)`$ by the kernel and multiplier bounds. On retained lags $`k\ell_y/a`$ has a fixed integrable majorant by (23).

Fix now a positive y, outside the time null sets along any sequence with $`b=O(a)`$. By (23), $`u\to u_*(y)`$ in second norm: the weight $`|K_y+d(y)x|`$ in the pointwise nonnegative difference vanishes only on a null set. For any small $`\epsilon>0`$ we can perturb $`u_*(y)`$ to a competitor w in $`{\cal U}_2`$ with

```math
 \begin{split}
 (x w,\rho)&=-B,\qquad
 \|w-u_*(y)\|_2=O_{y,\epsilon}(a),\\
 0\le(K_y+d(y)x,w-u_*(y))&\le C\epsilon a .
 \end{split}                                                       \tag{24}
```

Indeed the left switch $`-t_1`$ in (19) is strictly between $`-1`$ and zero. Move it in either direction by a sufficiently small fixed distance, leaving any right switch fixed, so that the changed intervals have $`|K_y+d(y)x|\le\epsilon|x|`$. Both altered steps still have at most two cuts. The changes of weighted moment have opposite signs and magnitude at least half the Gaussian absolute x-moment of the respective interval for small a, by $`\|\rho-1\|_2=O(a)`$. Mix the original step with the appropriate altered step to correct the $`O(a)`$ residual. This gives (24), with C independent of $`\epsilon`$ at fixed y.

Compare u with w in (21). In the difference, changing the kernel back to $`K_y`$ costs $`O_y(a)\|u-w\|_2=o(a)`$. The Gaussian moment difference is $`(x,u-w)=-a(x(u-w),z)=o(a)`$ because the weighted moments agree. Thus $`\ell_y\le C\epsilon a+o(a)`$ and hence $`\ell_y=o(a)`$. Dominated convergence proves the second part of (22).

For completeness, in the closing argument of [P, §7] take $`\kappa`$ strictly between zero and $`\sigma(s_2-s)`$. At a putative first contact $`B-A_{\rm cur}=-\kappa a^2`$ after reflection, use

```math
 \langle q,p\rangle\le A+a A\chi+O(a^2)-b^2/(2c),
                                  \qquad c=A/\sigma^2,
```

where the brackets pair time functions. The expansion of §3 and (22) give $`b=O(a)`$. Thus $`I=o(a)`$; [P, (15)] gives $`\langle q,(p-k)/a\rangle=A\chi+O(a)`$. Apply [P, (18)] dropping its nonpositive square, to obtain

```math
            B-A_{\rm cur}\le a I+a^2\sigma(s-s_2)+o(a^2).
```

This contradicts the chosen slack. These endpoint expansions of [P] use only the box, exact moment and estimates on p and I, not minimization over the full box. The rule on all edges gives a common witness and $`S_2(a)\ge S_s`$ for every fixed $`s<s_2`$ and sufficiently small a. Since $`S_2(a)\le S(a)=S_0(1+\chi a)+s_2a^2+o(a^2)`$ by [P, Theorem 1], the last assertion in (4) follows by squaring the radii and multiplying by $`a^2/2`$. $`\square`$
