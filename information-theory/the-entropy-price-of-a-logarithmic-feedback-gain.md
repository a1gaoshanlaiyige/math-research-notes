# The entropy price of a logarithmic feedback gain
## A Gaussian variational formula at fixed channel parameters

*Research draft using [S]. No external review or priority claim.*

> **导读**　即使各输入行的信息量均值、方差完全相同，选不同偏度也可能靠反馈多传一个多项式因子。怎样计算这个幂？把剩余长度每缩小一倍看成过去了同样长的时间。用高斯桥放大刚好接近译码门槛的路径，选高偏度能得到一份收益，但越能从输出看出这是经过挑选的路径，代价就越大。本文在一类固定信道上证明，精确系数由**偏度收益减去输出相对熵**决定。只算一段有限时间，就能给出相差至多常数除以时长的上下界。能用输入分布微调的输出方向不必付费：给控制器读到的位置稍加噪声，再用条件高斯分布的对数导数调节输入，消去这些方向泄漏的信息。

### 1. Statement

Logarithms are natural. Let W be a finite memoryless channel with a strictly positive output distribution Q and with $`\mathcal P=\{P\text{ an input law}:PW=Q\}\ne\varnothing`$. For **every** input x suppose that, under its own row,

```math
I(x,y)=\log\frac{W_x(y)}{Q(y)},\qquad U_x(y)=\frac{I(x,y)-C}{\sqrt V},
\qquad E_x U_x=0,\quad E_x U_x^2=1 . \tag{1}
```

Zero transitions are ignored. Here C and $`V>0`$ are common to the rows, not just to capacity-achieving laws. Indeed C is capacity, since the mutual information at input law P is $`C-D(PW\Vert Q)`$, and $`C>0`$ by positive variance. Put

```math
k_x=E_x U_x^3,\quad w_x=\sqrt V\,k_x/6,\quad
g(P)(y)=\sum_x P(x)W_x(y)U_x(y)/Q(y).
```

For $`P\in\mathcal P`$, g is the conditional mean of the normalized score given the output, and has norm at most one in $`L^2(Q)`$. Write

```math
\beta=2\varphi(1)\left(\max_{\mathcal P}Pw-\min_{\mathcal P}Pw\right)
```

with $`\varphi,\Phi`$ the standard normal density and distribution function.

**Main case.** Assume every input is available, i.e. has positive mass under some member of $`\mathcal P`$, and that the channel is nonsingular: some column has two distinct positive entries. Write F for a column vector of orthonormal basis functions, in $`L^2(Q)`$, of the space of functions f with $`E_x f=0`$ for all x. It can have dimension zero. Use the polytope

```math
\mathcal K=\{(Pw,c(P)):P\in\mathcal P\},\qquad
c(P)=E_Q[F g(P)] . \tag{2}
```

Rotating the basis has no effect.

**Theorem 1.** In n slots with noiseless feedback of past outputs let $`M^*`$ be the largest number of equiprobable messages at error at most $`\varepsilon`$, with a decoder listing at most d messages. Under the main hypotheses above,

```math
\log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
+(\tfrac12+\Gamma)\log n+o(\log n), \tag{3}
```

where $`\Gamma=\Gamma(\mathcal K)\in[0,\beta]`$ is defined below. This holds for average or maximal error, uniformly in positive integer d and in $`\varepsilon`$ in compact subintervals of $`(0,1)`$. Randomization is allowed in the upper bound, and fixed trees suffice in the lower bound.

Write $`\gamma`$ for standard normal law and use a log clock $`t\in[0,T]`$ with physical time $`u=1-e^{-t}`$, ending at $`u_T`$. In a common filtration take an initial $`\xi\sim\gamma`$, a scalar Brownian motion B and a vector Brownian motion Y of the dimension of F, both starting at zero. They are Brownian in this filtration, not required jointly Gaussian. A predictable control $`(w(u),c(u))\in\mathcal K`$ satisfies

```math
d[B,Y]_u=c(u)\,du,\qquad X_t=e^{t/2}(\xi+B_u),\qquad
h_t=e^{t/2}\varphi(X_t)/\varphi(\xi). \tag{4}
```

Extra private randomness is allowed. Denote this law by P, suppressing its distinction from an input law when there is no ambiguity. Under the bridge law $`d\widehat P=h_T\,dP`$, define

```math
\begin{split}
R_T&=\widehat E\int_0^T w(u)(X_t^2-1)\,dt,\qquad
K_T=D(\widehat P_Y\Vert\mathcal W),\\
V(T)&=\sup(R_T-K_T),\qquad
\Gamma=\inf_{T>0} V(T)/T ,
\end{split} \tag{5}
```

where $`\mathcal W`$ is Wiener law. The cost observes Y alone.

Moreover

```math
0\le V(T)/T-\Gamma\le(\beta+C_0)/(T+1), \tag{6}
```

where one can take

```math
C_0=\tfrac12-\tfrac12\log\big((1-e^{-1})(1-\|g(P_*)\|_2^2)\big)
```

for any $`P_*\in\mathcal P`$ positive on all inputs. The norm is strictly below one: equality would force $`U_x(y)=g(P_*)(y)`$ on all positive transitions and make W singular. The optimization reduces to finite grids (§2); (6) controls horizon, not grid error.

**Extension.** We prove the result for any orthonormal F with $`E_x F=0`$ for all x, and complete it to an orthonormal basis $`(F,G,J)`$ of the centered functions under Q. Allow any of these vectors to be empty. Assume:

* For each vertex in (2) there is a representing $`P\in\mathcal P`$ with $`E_Q[Jg(P)]=0`$.
* There is a $`P_*\in\mathcal P`$ with $`\|g(P_*)\|_2<1,\ E_Q[Jg(P_*)]=0`$. For each coordinate of G there is a signed input vector D of total mass zero, supported on the support of $`P_*`$, with $`DW/Q`$ equal to that coordinate.

These assumptions replace availability and nonsingularity; (3)–(6) hold unchanged. For the main case set J empty: the orthogonal complement of F is spanned by $`W_x/Q`$ in the full function space, and a centered linear combination has coefficient sum zero. A full-support $`P_*`$ exists by averaging.

For example, take two types of rows with $`w_x=w_i`$ on type i. Suppose an output sign F is fair in every row with $`E_x[F U_x]=c_i`$ on type i, and each type has a law $`P_i`$ inducing Q with $`g(P_i)=c_i F`$. If $`|c_0|<1`$, take G empty and $`P_*=P_0`$; (2) is just the segment between the two pairs. If the two extreme rewards in (2) can be taken at the **same** c, then $`\Gamma=\beta`$: hold c fixed and select the larger reward on $`|X_t|>1`$. The entropy is zero by §2. We claim no bounded remainder in (3).

### 2. The bridge experiment

The process $`h_t`$ is a positive martingale of mean one even conditional on the initial information, by Gaussian convolution. Under the bridge, conditional on the history at s, the score at $`s+t`$ has law

```math
N(e^{-t/2}X_s,1-e^{-t}).
```

In particular X is stationary under the bridge. The full relative entropy is $`T/2`$ by taking the bridge expectation of $`\log h_T`$. For a constant action, $`(B,Y)`$ is a joint Brownian pair independent of $`\xi`$; integrating $`h_T`$ in $`\xi`$ gives one. Hence the output cost is zero and the reward is zero. The same assertion about cost holds when just c is constant. Maximizing the integrand in the reward pointwise and integrating, using $`\int_1^\infty(x^2-1)\varphi(x)\,dx=\varphi(1)`$, gives $`0\le V(T)\le\beta T`$.

Splitting at T gives $`V(T+S)\le V(T)+V(S)`$. Indeed the second piece starts with history distributed according to the tilt $`h_T`$, using base dynamics thereafter with the Brownian increments scaled by $`e^{T/2}`$ and starting position $`X_T`$. The remaining tilt is the ratio of endpoint densities. Entropy against independent increments is at least the sum of the two marginal entropies. Thus $`V(T)/T\to\Gamma`$ as $`T\to\infty`$, by cutting into equal pieces with a bounded remainder.

A continuous martingale vector with identity bracket rate and zero start is Brownian in its filtration: applying the exponential martingale identity at imaginary frequencies gives the conditional characteristic functions. Entropy is lower semicontinuous in both laws for weak convergence on a Polish space, by

```math
D(P\Vert Q)=\sup_{f\in C_b}\{E_P f-\log E_Q e^f\}.
```

Indeed Jensen gives the upper bound on every test; the opposite bound for measurable tests follows by truncating the log density (or testing a singular set), and regularity gives continuous approximations in both laws at each fixed bound.

**Finite decisions.** In optimizing (5) to any positive tolerance one can use a deterministic finite grid in physical time. On each cell choose an input law from the convex hull of fixed vertex representatives and $`P_*`$, mixed with at least a fixed positive fraction of $`P_*`$. Its pair in (2) is the action. The law is a continuous function of the initial position, preceding grid increments of B and Y, and finitely many past and current independent uniform variables. In particular $`g(P)`$ is in the span of F and G and its norm is uniformly below one on these choices.

Write

```math
dB=c\cdot dY+\sqrt{1-|c|^2}\,dW'
```

for a scalar Brownian motion $`W'`$ jointly independent of Y in the driving Brownian vector. Subtract the projection, divide the residual by its volatility on the nonzero set and use an additional independent Brownian motion on the zero set; the bracket test above applies. Approximate the predictable action in $`L^1(du\,dP)`$ by simple predictable grid actions, staying in (2) by nearest-point projection. This uses the generating predictable rectangles with left-end measurable values. Choose a measurable convex representation by the finitely many vertices, e.g. by the first affinely independent fitting subset. Mix in a vanishing positive fraction of $`P_*`$. Use the same driving motions and initial value. Then the new B converges uniformly in probability by the martingale isometry and maximal inequality. The tilt converges in probability and in $`L^1`$; indeed for any $`0<p<1`$,

```math
E h_T^{1+p}\le e^{pT/2} E e^{p\xi^2/2}.
```

The densities $`E[h_T\mid Y]`$ converge in $`L^1`$ and their entropies converge, by this same power bound. The reward converges by bounded truncation followed by the stationary Gaussian tails. Refine the grids to vanishing mesh in log time.

For any such grid, reproduce the next decision by its conditional distribution given $`\xi`$, preceding decisions and preceding **grid** increments of the two drivers, using fresh uniforms. This preserves the joint grid law under the base measure because future driving increments are independent of the past. It also preserves the tilted grid law because the final likelihood uses just the grid. The new full Y entropy equals the grid entropy: the between-grid Brownian bridges are unused and retain their independent reference laws. So the cost cannot increase, even if the original decisions used those bridges. Replacing the reward by left endpoint sums before and after this change costs at most $`O(T\sqrt{\text{mesh}})`$ by stationarity and the Gaussian transition formula.

Finally realize the grid decisions as measurable functions of the drivers' past increments, the initial coordinate and uniforms, then approximate these functions in probability by continuous functions of those same arguments, projecting onto the compact convex allowed set of input laws. Such approximation follows from regularity, by approximating simple functions. With the grid now fixed, the convergence argument for the tilt, reward and entropy applies again. Recover the increments of $`W'`$ recursively from B and Y; the denominator is bounded away from zero. This proves the assertion.

### 3. A discrete bridge and its local estimates

For a true path in a deterministic code tree, include the message in the initial data. Write $`x_i,y_i`$ for input and output at slot i,

```math
Z_i=\sum_{j\le i} I(x_j,y_j),\quad S_i=\sum_{j\le i} U_{x_j}(y_j),
\quad s=(nC-\tau)/\sqrt V,\quad R_i=s+S_i .
```

Thus $`R_n=(Z_n-\tau)/\sqrt V`$. For r slots remaining write

```math
z_r=R_{n-r}/\sqrt r,\qquad H_r=\sqrt{n/r}\,\varphi(z_r).
```

Subscripts r on z and H always count **remaining** slots. Estimates are uniform for bounded $`s/\sqrt n`$ and all trees.

The normalized increments are bounded martingale differences of conditional variance one. We use [S, *Buying a third-order gain with feedback*, §§2–3](buying-a-third-order-gain-with-feedback.md), in particular its (7), (12). A sum of l steps, conditionally on any starting history, has unit interval masses $`O((1+l)^{-1/2})`$, and for $`l\ge1`$ has Kolmogorov distance $`O(\log(2l)/\sqrt l)`$ to $`N(0,l)`$. The expansion we use is

```math
\Pr(R_n\ge0)=\Phi(s/\sqrt n)
+\frac1{\sqrt{nV}}\sum_{r=1}^n
\frac{E[H_r w_{x_{n-r+1}}(z_r^2-1)]}{r}+O(n^{-1/2}). \tag{7}
```

For fresh l steps and any interval I of length b,

```math
\begin{split}
\Pr(S_l\in I)&\le C'(1+b)l^{-1/2}
\exp[-c'\operatorname{dist}(0,I)^2/l],\\
|\Pr(S_l\in I)-\Pr(N(0,l)\in I)|
&\le C' l^{-1/2}\log(2+b). \tag{8}
\end{split}
```

Primed constants may vary. For the first bound use the unit estimate up to distance $`\sqrt l`$; beyond this divide the l slots at remaining counts $`\lfloor 2^{-j}l\rfloor`$, through zero. For some block j starting at $`j=0`$ its absolute displacement must be at least $`c 2^{-j/4}\operatorname{dist}(0,I)`$. Its probability is at most $`2\exp(-c' 2^{j/2}\operatorname{dist}(0,I)^2/l)`$ by bounded martingale concentration. Conditional on that block's end the interval probability costs at most $`C'(1+b)2^{j/2}/\sqrt l`$, also valid for the last block. Sum over j. For the second bound subtract (7) at the two endpoints for the **same** process. With $`h(x)=(x^2-1)\varphi(x)`$, for $`r\le l/2`$ the expectation of the absolute difference of the two h factors is at most
$`C'\sqrt{r/l}\min(1,b/\sqrt r)`$, by the unit interval bound and Gaussian decay of h and its derivative. Sum with weights $`r^{-3/2}`$; for $`r>l/2`$ boundedness suffices. Endpoint atoms are covered by the unit bound.

Fix $`0<\zeta<1/4`$ and a log-block length $`S>0`$ independent of n. Use boundaries

```math
r_j=\lfloor n e^{-jS}\rfloor,\qquad
m=\lfloor(1-\zeta)\log n/S\rfloor,\qquad N=r_m\asymp_S n^\zeta .
```

Block j runs from $`r_j`$ to $`r_{j+1}`$ remaining, for $`0\le j<m`$. With $`\mathcal F_i`$ the history up to i, the bridge comparison is

```math
E\left|E[H_N\mid\mathcal F_{n-r}]-H_r\right|
\le C'/\sqrt N,\quad N\le r\le n. \tag{9}
```

Indeed $`H_r`$ as a function of current position is $`\sqrt n`$ times a Gaussian density of variance r. Each conditional telescoping error from $`r`$ to $`r-1`$ is bounded by
$`C'\sqrt n\,r^{-2}\exp(-c' z_r^2)`$, by Taylor through order two against a unit Gaussian and a bounded step. For $`r\le n/2`$ the exponential averages to $`O(\sqrt{r/n})`$ by unit intervals; otherwise use one. Sum.

Define $`\Pi`$ by

```math
d\Pi/dP=H_N/A_n,\qquad
A_n=E H_N=\varphi(s/\sqrt n)+O(N^{-1/2}),
```

writing P for the true base law. On histories with r remaining this law differs, in total variation norm, by $`O(N^{-1/2})`$ from the finite measure with density $`H_r/A_n`$. For a fixed cutoff $`B>1`$ put $`f_B(x)=\min(x^2,B^2)-1`$, and

```math
D_j(B)=\sum_{r_{j+1}<r\le r_j}
w_{x_{n-r+1}} f_B(z_r)/r .
```

It follows from (7), (9) that

```math
\frac{\sqrt{nV}}{A_n}\big(\Pr(R_n\ge0)-\Phi(s/\sqrt n)\big)
=\sum_{j<m} E_\Pi D_j(B)
+O((\zeta+e^{-c'B^2})\log n)+o(\log n). \tag{10}
```

The constants in O here are independent of S, B and $`\zeta`$; the little-oh is for fixed choices. Indeed $`E H_r(1+z_r^2){\bf1}_{|z_r|>B}\ll e^{-c'B^2}`$ by unit intervals for $`r\le n/2`$, and by the supremum otherwise. This also bounds the last N slots by $`O(\log(2N))`$ without a cutoff. Use (9) only for the bounded truncated factors.

At block starts:

1. For $`j\to\infty,\ j\le m`$, the position $`z_{r_j}`$ under $`\Pi`$ tends in law to $`\gamma`$, uniformly over policies.
2. The empirical mean over $`0\le j<m`$ of any bounded continuous function of $`z_{r_j}`$ converges in $`\Pi`$-probability to its $`\gamma`$ integral.

The first follows by (9) and the Kolmogorov estimate, testing first with smooth compactly supported functions. The error in the tilted integral from replacing $`S_{n-r_j}`$ by its normal proxy is $`O(\log n/\sqrt{r_j})`$, since the test multiplied by the normal density has bounded variation. The proxy gives the normal bridge distribution with mean $`\sqrt{r_j/n}\,s/\sqrt n`$ and variance $`1-r_j/n`$, up to the common normalization. For two starts $`r>r'`$ with $`r'/r\to0`$, condition at r and use (9) at $`r'`$. With $`|z_r|`$ in a fixed compact set, the test at $`r'`$ multiplied by $`H_{r'}/H_r`$ has conditional expectation within $`O(\log n/\sqrt{r'})`$ of the normal bridge answer by the same calculation (now $`r-r'\ge r/2`$). The normal conditional law has mean $`\sqrt{r'/r}\,z_r`$ and variance $`1-r'/r`$. With (9) at r this proves asymptotic independence for pairs of late, widely separated starts. Such pairs have proportion tending to one, giving the second assertion by the second moment method. The passage beyond smooth compact tests follows by tightness and approximation.

### 4. Converse: extracting a cost and a control

Fix a deterministic code, let $`\mathcal A`$ denote correct inclusion, and set $`\tau=\log(M/d)-\tfrac12\log n`$. For any real function a of the output string,

```math
\Pr(\mathcal A,\sqrt V R_n\le a(y^n))
\le n^{-1/2} E_{Q^n}e^a . \tag{11}
```

This is just summation of the likelihood of at most d messages at each output, against $`Q^n`$. Write $`D_*=\Pr(\mathcal A^c,R_n\ge0)`$. Then
$`\Pr(\mathcal A)\le\Pr(R_n\ge0)-D_*+n^{-1/2}`$.
We need only consider codes of average error at most $`\varepsilon`$ with

```math
\log(M/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
+\tfrac12\log n+\rho_n\log n ,
```

where $`\rho_n`$ is bounded below. By the Kolmogorov estimate and (11) it is bounded above as well, and $`D_*=O(\log n/\sqrt n)`$. For randomized codes fix random tapes for the average converse.

**Charging an output test.** For any function a of outputs through $`n-N`$ with $`|a|\le C'\log n,\ E_{Q^n}e^a\le1`$,

```math
D_*\ge \frac{A_n}{\sqrt{nV}} E_\Pi a
-o(\log n/\sqrt n). \tag{12}
```

In (11) use $`a_+`$, costing at most $`2/\sqrt n`$. Conditional on the early history with $`|z_N|\le B`$, the true probability of
$`0\le R_n\le a_+/\sqrt V`$
is

```math
\frac{a_+\varphi(z_N)}{\sqrt{NV}}+
O\big(N^{-1/2}\log(2+\log n)+(\log n)^2/N\big)
```

by (8) and a first-order density estimate. The early restriction has probability $`O_B(\sqrt{N/n})`$. The discarded part of the leading term is at most $`O(e^{-c' B^2}\log n/\sqrt n)`$ by the weighted tail estimate. First let n tend to infinity, then B. This proves (12). In particular the test can aggregate a bounded contribution from **each** block without paying a likelihood penalty separately per block.

**Availability on the bridge.** With $`\Pi`$-probability tending to one, every interval of l consecutive slots through $`n-N`$ satisfies

```math
\left|\sum (W_{x_i}-Q)\right|
\le C'\sqrt l\,(\log n)^2 . \tag{13}
```

Indeed the analogous replacement of $`W_{x_i}`$ by the observed output point mass has exceptional probability superpolynomially small under the true law, by conditional concentration and a union bound, also after the bounded polynomial tilt. For observed point masses versus Q the bad event E has $`Q^n(E)\le C'n^2 e^{-c'\log^4 n}`$. By (11),

```math
\Pr(E,0\le R_n\le(\log n)^2)
\le D_*+n^{-1/2}e^{\sqrt V(\log n)^2}Q^n(E).
```

The same conditional calculation as for (12), now with width $`(\log n)^2`$, implies $`\Pi(E,|z_N|\le B)=o(1)`$ for every fixed B. This proves (13) by the tail estimate.

**A random block.** Pick j uniformly among the m blocks. Tilt the true history through its start by $`H_{r_j}/E H_{r_j}`$, then run the block under the true dynamics. Put $`r=r_j,\ r'=r_{j+1}`$. Starting from $`\xi=z_r`$ record the partial sums of the normalized increments U and the vectors F, divided by $`\sqrt r`$, as paths $`(B^{(j)},Y^{(j)})`$ on $`[0,u_S]`$, with the slots evenly spaced and linear interpolation. Also record the integrals of the one-hot input vectors, at rate one per unit physical time, as a path L. The effective physical length $`(r-r')/r`$ differs from $`u_S`$ by $`O_S(1/r)`$.

The path laws are tight: $`\xi\Rightarrow\gamma`$ by §3, L is uniformly Lipschitz, and the two sums are martingales on the slot grid with bounded unscaled increments. Their fourth moments of differences are bounded by a constant times the squared time difference, by martingale concentration and linear interpolation (inside one slot use its fractional length). Take any subsequential limit. The initial tilt changed to the **end** tilt is multiplication by

```math
\frac{H_{r'}}{H_r}\frac{E H_r}{A_n}.
```

This ratio converges in distribution to $`h_S`$ of (4), once we note that the limit B is Brownian. In fact B and Y are continuous martingales for the joint limiting history, with $`[B]_u=u`$; test the martingale identities and the compensated square against bounded continuous functions of the past, rounding to the preceding grid point and using fourth moments. Thus B is Brownian. Since the ratio has mean tending to one and $`E h_S=1`$, the ratios are uniformly integrable. End tilting therefore gives the bridge law in the limit, and by (9) this is also the limit for blocks sampled under $`\Pi`$.

The integrated relation $`L(u)W=uQ`$ holds along the limiting paths by (13), first under the bridge and then under the base since $`h_S>0`$. In detail, (13) bounds the prefix discrepancy divided by r by $`O(r^{-1/2}\log^2 n)`$, and grid scaling introduces $`o(1)`$. The derivative $`P_u=L'(u)`$ is in $`\mathcal P`$ almost everywhere; take a predictable version by backward differences, filling the exceptional set by $`P_*`$. Passing the remaining martingale product identities to the limit gives

```math
d[Y]_u=\operatorname{Id}\,du,\qquad d[B,Y]_u=c(P_u)\,du .
```

Indeed their compensators are linear in the integrated row counts, with per-row entries $`E_x FF^{\mathsf t}`$ and $`E_x F U_x`$, and $`P_uW=Q`$. Hence the limit is admissible for (5), with $`w(u)=P_u w`$. For the clipped rewards $`D_j(B_0)`$ the limit under the end tilt is the corresponding integral in log time with $`f_{B_0}(X_t)`$ instead of $`X_t^2-1`$. This follows by uniform convergence of paths in a coupling and weak convergence of the bounded-variation measures $`dL`$; $`1/(1-u)`$ is bounded at fixed S. The means converge too, since the clipped sums are bounded.

Now take any bounded continuous function f on the F path space and in (12) use

```math
a=\sum_{j<m}\left(f(Y^{(j)})-
\log E_{Q^n}\exp(f(Y^{(j)}))\right).
```

The reference is a product across blocks, hence $`E_{Q^n}e^a=1`$. The reference path laws converge uniformly over j to Wiener law by the bounded iid invariance principle, and the first term averaged over j under $`\Pi`$ has the bridge limit above. Taking the supremum of the limiting tests gives

```math
\liminf \frac{\sqrt{nV}}{m A_n}D_*
\ge D(\widehat P_Y\Vert\mathcal W)
```

along this subsequence. Only the mixed block is priced.

Combining with (10), letting $`B_0\to\infty`$ and Taylor expanding $`\Phi`$ at the target quantile yields

```math
\limsup\rho_n\le (1-\zeta)V(S)/S+O(\zeta). \tag{14}
```

We may start with a subsequence attaining the upper limit. Sending $`\zeta`$ to zero and taking the infimum over S proves the upper bound in (3).

### 5. Extending a Gaussian policy to the full output

We use the signed input vectors to avoid paying for the extra output coordinates.

Fix $`T>0`$ and $`\epsilon'>0`$. Use a finite policy from §2 with $`R_T-K_T\ge V(T)-\epsilon'`$. Prepend one unit of log time at the constant input law $`P_*`$ and restart the policy after it; the whole block has length $`S=T+1`$. Write $`Y^F,Y^G,Y^J`$ for the three parts of a new output path, and let $`a(P)=E_Q[Gg(P)]`$. In physical time the unperturbed output noises are the components of a standard Brownian vector; the Brownian score B has cross rates $`(c(P),a(P),0)`$ with these noises. In addition the G output may have a predictable physical drift v. We seek a finite grid implementation of this experiment:

* The input laws and bounded drift v are chosen at cell starts by continuous functions of $`\xi`$, preceding grid increments of B and of the outputs, and finitely many independent private random variables. We allow independent standard normals as well as uniforms. Each law contains a fixed positive fraction of $`P_*`$, satisfies $`PW=Q`$ and has $`E_Q[Jg(P)]=0`$.
* On each cell, given the choice, the centered increments are jointly Gaussian with the stated covariance; v and P are constant there. Form the bridge by the same $`h_S`$ as in (4).

For the resulting reward $`R`$ including the initial unit, and the cost $`K'`$ which even reveals the initial position, we will obtain

```math
\begin{split}
R&=\widehat E\int_0^S(Pw)(X_t^2-1)\,dt\ \ge R_T-\epsilon',\\
K'&=D\big(\widehat P_{\xi,Y^F,Y^G,Y^J}
\Vert\gamma\otimes\mathcal W_{\rm full}\big)
\le K_T+C_0+2\epsilon'.
\end{split} \tag{15}
```

**Initial unit and noisy observations.** During the initial unit v is zero. Use fresh Brownian increments on the remaining horizon, with the obvious rescaling of physical time. On it use just the F output, private coins and the score for the decisions of §2. Write the decisions using the score positions at the policy grid points and the F increments, instead of the equivalent score increments and initial position. At each of those decision times replace the current score observation, also in all future uses of that observation, by

```math
X_t+\sigma Z
```

with a fresh independent standard normal Z. Do not use the initial unit observations or the block initial $`\xi`$ in this restarted policy. In particular its starting observation is $`X_1+\sigma Z`$. This restricts P, not v.

For sufficiently small fixed $`\sigma>0`$ the reward differs from $`R_T`$ by less than $`\epsilon'`$ and the restarted F output entropy is at most $`K_T+\epsilon'`$. To see this, consider the restarted experiment with a fresh standard normal start. As $`\sigma\downarrow0`$, use continuity in a coupling with the same F noise and independent residual driver for B as in §2. The same tilt moment and uniform-integrability argument gives both assertions. Under the full bridge the marginal restarted experiment is exactly this one with its bridge tilt, by stationarity at time 1 and factorization of the tilt; the initial unit has zero expected reward. Neither the G drift nor the extra noises change the marginal on the restarted score and F path.

Under the bridge, the density of $`(\xi,\text{initial unit outputs},X_1)`$ against the product of their standard normal, Wiener and standard normal references is at most

```math
\frac{\exp(\xi^2/2)}
{\sqrt{(1-e^{-1})(1-\|g(P_*)\|_2^2)}} .
```

Indeed under the base, conditional on $`\xi`$ and those outputs, $`X_1`$ has normal variance $`(e-1)(1-\|g(P_*)\|_2^2)`$; now multiply by $`h_1`$ and cancel $`\varphi(X_1)`$. The entropy cost against this product is at most $`C_0`$. Attach to both laws the same bridge kernel for the restarted F output given $`X_1`$ and then forget $`X_1`$. By data processing, the entropy of $`\xi`$, initial outputs and restarted F against their independent references is at most $`C_0+K_T+\epsilon'`$: in the intermediate comparison the restarted F is independent of the first two entries with exactly its correct marginal. It remains to control the restarted G and J outputs.

**Cancellation in the observable directions that can be moved.** For the calculation on the restarted part use log time on the original block. A path increment dY in physical time becomes $`e^{t/2}dY`$ on this clock. This deterministic change on continuous paths is invertible by integration by parts and sends Wiener law to Wiener law on the new clock. On each cell the bridge equations in log time are

```math
\begin{split}
dX&=-X\,dt/2+dB^0,\qquad dY^F=dW^F-c X\,dt,\\
dY^G&=dW^G+(\tilde v-a X)\,dt,\qquad dY^J=dW^J ,
\end{split} \tag{16}
```

where $`\tilde v=e^{-t/2}v,\ c=c(P),\ a=a(P)`$. Here $`B^0`$ and the W noises are Brownian with cross rates $`(c,a,0)`$, the W noises mutually independent. Indeed on the log clock the base score has drift $`X/2`$; the density (4) has stochastic differential $`-h_t X_t`$ times its Brownian driver. By the product rule the compensated drivers in (16) are local martingales under the bridge with unchanged brackets, giving the claim. This argument can equivalently be applied cell by cell using the Gaussian conditional transition. Fresh decision coins retain their laws since the tilt has continuous conditional expectation across their revelation.

Given $`\xi`$, the initial outputs, the noisy observations and private decision randomizers so far, and the restarted F history, let m and p be the conditional mean and variance of X under the bridge. The initial conditional law at time 1 before the first noisy observation is Gaussian with strictly positive variance by the reset calculation (tilting a conditional Gaussian by $`\varphi(X_1)`$). At a noisy observation z the Gaussian update is

```math
m\gets m+p(z-m)/(p+\sigma^2),\qquad
p\gets p\sigma^2/(p+\sigma^2).
```

Within a cell consider

```math
\begin{split}
dI^F&=dY^F+c m\,dt,\qquad
dm=-m\,dt/2+(1-p)c\cdot dI^F,\qquad
p'=1-p-(1-p)^2|c|^2,\\
\tilde v&=a\left(X-\frac{X-m}{p}\right).
\end{split} \tag{17}
```

The variance stays bounded below by a positive constant on the fixed grid: it starts in $`(0,1]`$, is nondecreasing between observations there, and undergoes only finitely many updates.

We check the filter and the cancellation directly. Conditional on the information at the cell start just described, the coefficients c and a are fixed, and the normal error $`e=X-m`$ starts centered with variance p. Everything within the cell is jointly Gaussian. The error satisfies

```math
de=\left(-\tfrac12+(1-p)|c|^2\right)e\,dt
+dB^0-(1-p)c\cdot dW^F .
```

Its variance solves exactly the displayed equation for p. Its covariance with the contemporaneous innovation increment $`dI^F=dW^F-ce\,dt`$ vanishes to first order: the coefficient is $`c-(1-p)c-pc=0`$. For $`dY^G=dW^G-a e\,dt/p`$ the coefficient is $`a-a=0`$. More explicitly, the covariance of the error at time t with either integrated increment up to any earlier time is the integral up to that time of the corresponding zero coefficient times the scalar propagator of the error equation. Thus e at any time is independent of both innovation histories up to then. These joint innovations are Brownian: their drifts have zero conditional means in their own history and their bracket is the identity. The F innovation path and F observation path determine one another by the linear equations. This verifies the stated filter, and proves that the G output on the cell is independent Wiener noise, independent also of the F path on that cell and of the ending score. The J output is unused independent noise. Induct over the noisy observations and decisions; conditioning additionally on past restarted G and J outputs leaves the same conditional score law. Therefore the entire restarted G and J outputs are independent reference noises relative to the coordinates already priced in (15).

**Returning to a finite grid.** The auxiliary v in (17) uses the current exact X (which the encoder can compute) but no restarted G or J values. It can be approximated in $`L^2(du\,d\widehat P)`$ by bounded physical drifts constant on a finite refinement and continuous in the permitted past increments and randomizers. Here are details. Both X and m have bounded second moments by stationarity and conditional expectation. Within a policy cell, bounded coefficients with p separated from zero give mean-square continuity on the closed cell using one-sided endpoints. Thus one may use left samples, followed by truncation. The recursion for m is linear between observations with coefficients determined at the policy cell start. Its integrals against F are limits of grid sums with those coefficients, using (16) and the bounded second moments; the initial conditional mean is affine in $`\xi`$ and the initial physical output increments. The noisy updates are continuous. Refining and truncating therefore gives the claimed approximation. Keep the original decisions of P unchanged on the refinements.

For the entropy bound, condition on $`\xi`$, initial outputs, the entire restarted X and F paths and all private coins. Under the bridge, the residual noise of G on each policy cell, after regression on the score and F noises, has covariance rate in log time

```math
\operatorname{Id}-aa^{\mathsf t}/(1-|c|^2).
```

This follows by Gaussian regression on the independent drivers on each cell; the conditioned paths and decisions never use the restarted G noise. The residual is uniformly positive definite on nonempty G because $`|c|^2+|a|^2=\|g(P)\|_2^2`$ is uniformly below one. The two conditional Gaussian laws differ only by the prescribed drift difference. Their relative entropy is bounded by a constant times the squared drift error integrated in physical time: first use the finite-dimensional normal formula for increments on any partition and Cauchy–Schwarz, then pass to the path by increasing generating grids. The law conditioned on is the same for both policies. By data processing the entropy of the approximated output law relative to the ideal one, retaining $`\xi`$, is arbitrarily small. Since the ideal one is the common already priced marginal times independent Wiener measures, this adds at most $`\epsilon'`$ to the cost and proves (15).

### 6. Discretizing one block, including its output likelihood

Fix the finite grid policy of (15). Use the block lengths of §3. At a block start with r slots left and $`z_r=x`$, start the policy afresh from x, rescaling sums of normalized scores and of $`(F,G,J)`$ by $`\sqrt r`$ and rounding the grid to slots as in §4. Use no previous history other than x. In any cell of physical length $`\Delta u`$, the number of slots is $`r\Delta u+O_S(1)`$, and the chosen input law P and drift v are held fixed. Write $`D(v)`$ for the linear combination, with coefficients v, of the signed vectors from §1. At each of these slots independently sample the input with law

```math
P+r^{-1/2}D(v). \tag{18}
```

It is nonnegative for all large n, uniformly, since v is bounded and P contains a fixed fraction of $`P_*`$. Continue the formula arbitrarily on impossible histories, assigning a finite dummy normalized increment when necessary to specify the tree. In the final N slots sample independently from $`P_*`$.

The randomizations here describe a distribution on deterministic feedback trees. They can be generated independently at each new decision node, retaining earlier choices that are still needed. In particular under the joint law of tree and true channel it suffices to generate choices on the visited branch. Each individual tree still satisfies (7)–(10).

For a block j starting from x let $`l_j(y\mid x)`$ be its output density against the product Q on that block, **including** multiplication of the joint path law by the factor $`H_{r'}/H_r`$, where $`r'=r_{j+1}`$. This is the density of a finite measure, not necessarily a probability. Let $`l(y\mid x)`$ be the corresponding density for the finite Gaussian policy against full Wiener law, given $`\xi=x`$, with $`h_S`$ included. This one integrates to one. Only grid increments are needed in the Gaussian density: between-grid output bridges are independent of the decision and likelihood data. In particular,

```math
\int\gamma(dx)\int l(y\mid x)\log l(y\mid x)\,d\mathcal W_{\rm full}(y)
=K'. \tag{19}
```

We supply two block limits, valid along any choices of j and $`x\to x_\infty`$ finite.

**(a) State and reward.** Under the base tree and channel law starting at x, the grid choices and the normalized paths converge in distribution to their Gaussian counterparts starting at $`x_\infty`$. The tilted expectations of $`D_j(B_0)`$, using just the block ratio $`H_{r'}/H_r`$, converge to the conditional clipped Gaussian reward. Indeed conditionally at a cell start the increments are iid with bounded unscaled sizes. The joint means after normalization per unit physical time are zero for the score and $`(0,v,0)`$ for the output coordinates. The limiting covariance rates are one and identity with cross vector $`(c(P),a(P),0)`$, by (1) and (18). The bounded array central limit theorem, or its characteristic-function expansion and fourth-moment tightness, applies along any converging choices. It applies jointly with convergence of the integrated row counts to the action integrals, by the maximal inequality for centered counts. Induct over finitely many continuous decisions. The endpoint ratio is bounded for x in a compact set, so the clipped reward claim follows as in §4.

**(b) Output likelihood.** Under the block reference Q, $`l_j(y\mid x)`$ converges in distribution to $`l(y\mid x_\infty)`$ under Wiener law, with uniformly bounded moments of every fixed positive order on compact sets of x. In particular the weighted expectations of $`\log l_j`$ under the block measure converge to the inner integral of (19), a continuous function of $`x_\infty`$.

To prove it, hold the cell output string y fixed. Given the decision, its density factor and the independent posterior input laws for that cell are respectively

```math
\prod_i(1+v\cdot G(y_i)/\sqrt r),\qquad
\Pr(x_i=z\mid y_i,P,v)=
\frac{(P(z)+D(v)(z)/\sqrt r)W_z(y_i)}
{Q(y_i)(1+v\cdot G(y_i)/\sqrt r)} . \tag{20}
```

The second formula is for weighting the **current cell only**, not for conditioning on all future outputs. For the whole recursion average over the private coins and these posterior draws, multiplying by the product of the density factors and the endpoint ratio. This gives $`l_j`$ exactly by successive expansion, with fresh coins not themselves tilted in this representation.

Along strings for which the empirical output frequencies in every cell tend to Q and the normalized output increments tend to values $`(f,d_0,j_0)`$ cell by cell, the first factor of (20) converges to
$`\exp(v\cdot d_0-|v|^2\Delta u/2)`$
along converging decisions. The posterior normalized score increment converges to a normal with mean and variance

```math
c(P)\cdot f+a(P)\cdot(d_0-v\Delta u),\qquad
(1-|c(P)|^2-|a(P)|^2)\Delta u . \tag{21}
```

Indeed its one-slot mean before normalization is

```math
g(P)(y_i)+r^{-1/2}
\big[g(D(v))(y_i)-g(P)(y_i)v\cdot G(y_i)\big]+O(1/r),
```

extending g linearly. The first term is $`c(P)\cdot F+a(P)\cdot G`$; the next bracket has Q mean $`-a(P)\cdot v`$ by (1). The mean posterior variance tends to $`1-\|g(P)\|_2^2`$ by (1) and the frequency condition. Independence within the cell and boundedness give (21). These are precisely the shifted Gaussian density and conditional score law in the continuous experiment. Induct over the cells, with convergence of the conditional kernels along convergent past arguments. On the indicated sequences the density weights are bounded by the product of the bounds

```math
\exp(C'|\Delta G|),\qquad
H_{r'}/H_r\le C'_S\exp(x^2/2),
```

the first per cell for its normalized G sum and the second once per block. Thus the finite recursion converges including its expectations. Under the reference, the frequencies tend to Q and the vector sums jointly tend to the Wiener increments. This proves the distributional claim (one may couple these finite-dimensional summaries to obtain almost sure convergence). The same bounds and subgaussianity of the normalized G sums under Q give every asserted moment, and the Gaussian version gives continuity by the finite recursion. This proves (b).

### 7. Repeating the policy

For the joint ensemble law let $`L(y)`$ denote the output density of $`\Pi`$ on the first $`n-N`$ outputs against $`Q^{n-N}`$. It need not be a function of F alone. We claim

```math
\begin{split}
m^{-1}\sum_{j<m}D_j(B_0)&\longrightarrow R(B_0)
\quad\text{in }\Pi\text{-probability},\\
\Pi\{\log L>(K'+\delta)m\}&\longrightarrow0
\quad(\delta>0), \tag{22}
\end{split}
```

where $`R(B_0)`$ is the reward of the Gaussian block with its state factor clipped as in (10). It tends to R as $`B_0\to\infty`$.

For a bounded block variable $`Y_j`$, its conditional expectation under $`\Pi`$ given the true past at the block start can, for averaging purposes, be replaced by

```math
E_{\rm base}\big[(H_{r'}/H_r)Y_j
\mid\text{start}\big]. \tag{23}
```

Here use the ensemble filtration, which reveals choices as made, not the entire tree. To be precise, first multiply $`Y_j`$ by a continuous cutoff of compact support in $`z_r`$. Then (23) is bounded, since the ratio is bounded there. The $`L^1(\Pi)`$ discrepancy is $`O(N^{-1/2})`$ uniformly in j: insert an arbitrary bounded start-measurable sign and apply (9) at the end for the original variable and at the start for (23). Bounded differences from the true conditional expectations average to zero in probability by the martingale second-moment bound. If (23) converges locally uniformly to a continuous function of $`z_r`$, §3 now identifies the empirical limit with its integral against $`\gamma`$. The convergence along all convergent starting positions in §6 gives precisely this local uniformity. Applied to $`D_j(B_0)`$ and then removing the cutoff using the start frequencies, this proves the first part of (22).

Next write $`l_j=l_j(y_{\rm block}\mid z_{r_j})`$. For any fixed lower truncation $`-A`$ of $`\log l_j`$ and upper truncation A, the same argument works by §6(b) since (23) is the integral under Q of $`l_j`$ times the clipped log. For an upper estimate we can leave the negative tail truncated; the extra integral against the Gaussian reference is at most $`e^{-A}`$ for $`A\ge1`$. For the positive tail and for removing the cutoff in initial position, use

```math
\log^+ l_j\le C'_S(1+z_r^2+\textstyle\sum_{\rm cells}|\Delta G|).
\tag{24}
```

We give the tail argument because the transfer (9) was only for bounded tests. Under the base law given the start, the G sums have uniformly bounded moments of all orders, by bounded martingale concentration with the bounded drift from (18). Also $`E[\varphi(z_{r'})^2\mid\text{start}]\le C'_S e^{-c'_S z_r^2}`$ by concentration of the score displacement. Thus the right side of (24) has bounded **second moment** under the finite end tilt $`H_{r'}/A_n`$, by conditional Cauchy–Schwarz followed by the unit estimate at $`n-r`$ if $`r\le n/2`$, or the supremum otherwise. Indeed the bound to average at the start has the form $`C'_S\sqrt{n/r}(1+z_r^4)e^{-c'_S z_r^2}`$. For probabilities under $`\Pi`$, truncate the right side of (24) at m first; by the second moment bound and (9) the chance that any block exceeds this truncation is $`O(m^{-1}+m/\sqrt N)=o(1)`$. Expectations of the truncated tails above A are $`O(1/A+m/\sqrt N)`$ per block. These bounds also justify removal of the cutoff in starting position. It follows from (19), (23) that

```math
\sum_{j<m}\log l_j\le m K'+o_\Pi(m)
```

as an upper bound in probability.

Although the $`l_j`$ use private starting positions, this upper bounds the observed density at the same scale. In fact

```math
E_\Pi\left[\frac{L}{\prod_{j<m}l_j}\right]
=\frac{\varphi(z_n)}{A_n}. \tag{25}
```

To check this fix the whole early output y. In each block the joint branch kernel for coins and inputs at this fixed output, with channel likelihood relative to Q and factor $`H_{r'}/H_r`$ included, has total mass $`l_j`$ at every start. This mass is positive by (18), (20) for large n and positivity of the endpoint ratio. Dividing at every block by its mass gives successive probability kernels. The product of the undivided kernels, times $`\varphi(z_n)/A_n`$, is the joint bridge density with respect to the early output reference, retaining the hidden branch. Thus integration with the reciprocal product gives (25) since L integrates to one. Markov's inequality proves the second assertion of (22).

Finally, the first assertion of (22) implies that for a proportion $`1-o(1)`$ of the deterministic trees in the ensemble, their own tilted expected clipped reward per block is $`R(B_0)+o(1)`$. Indeed the clipped mean is bounded and converges in bridge $`L^1`$, and the bridge marginal of the tree has density $`1+O(N^{-1/2})`$ relative to its sampling distribution by (9) applied to each fixed tree.

### 8. Competition and inversion

Put $`k=K'/S`$, fix $`\delta>0`$, take $`0<\zeta<\min(1/4,\delta)`$, and now generate the ensemble with score threshold

```math
\tau=\log(M/d)-(\tfrac12-\lambda)\log n,\qquad
\lambda=k+3\delta . \tag{26}
```

Use $`2M`$ independent trees, decoding by the d largest likelihoods with ties broken arbitrarily. We show that the mean loss from competition on $`Z_n\ge\tau`$ is $`o(\log n/\sqrt n)`$. All estimates are uniform for $`s/\sqrt n`$ in a fixed compact set.

At a fixed full output y and for integers $`l\ge0`$, set

```math
A_l(y)=E_{\rm tree}\left[e^{Z_n}{\bf1}_{\tau+l\le Z_n<\tau+l+1}\right],
\qquad D(y)=E_{\rm tree}e^{Z_n}.
```

On impossible paths use zero likelihood. The measure $`Q^n A_l`$ is the true joint output measure restricted to that score bin. Thus $`E_{Q^n} A_l\le C'/\sqrt n`$ by unit intervals. Under the full ensemble $`D`$ is the true output density; also $`E_{Q^n} D^2\le n^{C_1}`$ for a finite policy-dependent constant. Indeed the conditional output density at one slot relative to Q, given past outputs, is a mixture of $`1+v\cdot G/\sqrt r`$ with r the block starting length, so its conditional squared integral is at most $`1+C'/r`$; the final N slots have density one. Iterate over the $`O(\log n)`$ blocks. Conditional on the true path in bin j at output y, the chance of loss after averaging the other trees is bounded by

```math
\min\left(1,\,2 n^{1/2-\lambda}
\sum_{l\ge j} e^{-l} A_l(y)\right) . \tag{27}
```

This follows by Markov's inequality for the number of competitors at or above the true likelihood, including ties. The true probability of $`D>n^{C_1+3}`$ is $`O(n^{-3})`$. Outside this event the part with $`l>L_0=\lceil(C_1+8)\log n\rceil`$ is negligible even without a bin restriction, and this also treats all $`j>L_0`$.

For $`0\le j\le L_0`$, first restrict to $`|z_N|\le B_1`$ with fixed $`B_1>1`$. Its complement in the true bin has probability at most $`C'e^{-c' B_1^2}/\sqrt n`$, uniformly for large n. Indeed apply the first bound of (8) conditionally to the final N slots; the bin shifts are $`O(\log n)=o(\sqrt N)`$, and the early unit estimate sums the exponential tail. On the restricted set, the true probability in the bin with $`L>n^{k+\delta/2}`$ is $`o(1/\sqrt n)`$. The conditional bin probability is at most $`C'/\sqrt N`$, and on the restricted starts

```math
dP_{\rm early}\le C'_{B_1}\sqrt{N/n}\,d\Pi_{\rm early}.
```

Use (22), since $`m\le(\log n)/S`$.

It remains to exclude, at low L and on the restricted starts, the full-output event

```math
E=\{\exists\,0\le l\le L_0:\ A_l>n^{-1/2+k+2\delta}\}.
```

It satisfies $`Q^n(E)\le C'(1+L_0)n^{-k-2\delta}`$. Under the ensemble, **given the full early history**, the last N outputs have product law Q since the final inputs are sampled independently from $`P_*`$. Consequently the probability of E on these restricted histories, even without the bin, is at most

```math
C'_{B_1}\sqrt{N/n}\ n^{k+\delta/2} Q^n(E)=o(1/\sqrt n).
```

 Off these exceptional events (27) is $`O(n^{-\delta} e^{-j}+n^{-3})`$. Multiply by the true bin probabilities, sum and send $`B_1\to\infty`$. This proves the asserted mean loss.

By Markov's inequality and the final observation of §7, in expectation a proportion $`1-o(1)`$ of the $`2M`$ messages have both loss $`o(\log n/\sqrt n)`$ and the asserted individual clipped mean, choosing the little-oh tolerances sufficiently slowly. Select a realization and keep M such messages. Recompute the lists using the same tie order, which cannot hurt a retained message. Apply (10) separately to each tree. Writing

```math
B_n=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)+\tfrac12\log n,
```

we may take $`\log(M/d)=B_n+\rho\log n+o(1)`$ for any fixed $`\rho`$, by rounding. The argument $`s/\sqrt n`$ in (10) is then
$`-\Phi^{-1}(\varepsilon)-(\rho+\lambda)\log n/\sqrt{nV}+o(n^{-1/2})`$.
Taylor expansion and (26) show that every retained message meets the required error for all large n provided

```math
\rho<\frac{1-\zeta}{S}R(B_0)-\frac{K'}S
-3\delta-C'(\zeta+e^{-c'B_0^2}).
```

Let $`B_0\to\infty`$ and then $`\zeta,\delta\downarrow0`$ in that order. By (15) and the initial choice of policy, followed by $`\epsilon'\downarrow0`$, this yields

```math
\liminf_{n\to\infty}\frac{\log(M^*/d)-B_n}{\log n}
\ge \frac{V(T)-C_0}{T+1}\qquad(T>0).
```

The upper bound (14) and the limit of $`V(T)/T`$ give (3). The last display and $`V(T)\le\beta T`$ also give (6). Take arbitrary d and interior error sequences for uniformity. The channel is fixed.
