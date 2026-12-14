# Two inputs that never achieve capacity can increase the feedback gain
## A cone of output drifts and a variational formula for the third term

*Research draft. The local and coding estimates used here are from [H]. No external review or priority claim.*

> **导读**　给一张信道表增加两行，容量不变，色散不变，所有达容量输入分布甚至连第三矩的取值范围也不变。新增的行在任何达容量分布里的权重都必须是零。可是有反馈时，还是能靠这两行多传一个多项式因子的消息。原因是它们能很少地出现，精确地抵消输出里泄露的控制痕迹。
>
> 略去这两行，一般会漏算代价公式中的一项自由度：一个单向的漂移锥。真正难点在于，逆定理的极限中，这项漂移甚至未必有时间密度。我们不给奇异路径硬作时间平滑，而是先将起点和当前分数分别加噪后放在两个圆上，再作一次保留全部公开历史的条件投影。这样得到的替代过程有有限能量，且不必多付输出熵。

### 1. Setting and formula

Use natural logarithms and a finite discrete memoryless channel W with positive output law Q. Put $`\mathcal P=\{P\text{ an input law}:PW=Q\}`$ and assume it is nonempty. Require common first two moments on **every** input row:

```math
 U_x(y)=\frac{\log(W_x(y)/Q(y))-C}{\sqrt V},
 \qquad E_x U_x=0,\quad E_x U_x^2=1,\qquad V>0 .                 \tag{1}
```

Ignore zero transitions. Since $`I(P,W)=C-D(PW\Vert Q)`$, C is capacity and the capacity-achieving input distributions are exactly $`\mathcal P`$. Write E for the available inputs: those assigned positive mass by some law in $`\mathcal P`$. We assume the submatrix on E is nonsingular, meaning that some output column has two distinct positive entries there. We do **not** require that all inputs are available.

Let F be a column vector giving an orthonormal basis in $`L^2(Q)`$ of functions of the output with zero mean in each row of E. Let G complete F to an orthonormal basis of all Q-centered functions. Empty vectors are permitted. Define

```math
 \begin{split}
 w_x&=\sqrt V E_x U_x^3/6,\qquad
 g(P)(y)=\sum_xP(x) W_x(y)U_x(y)/Q(y),\\
 c(P)&=E_Q[Fg(P)],\qquad a(P)=E_Q[Gg(P)],\\
 \mathcal K&=\{(Pw,c(P)):P\in\mathcal P\},\qquad
 \mathcal C=\operatorname{cone}\{f_x=E_x F:x\notin E\}.
 \end{split}                                                        \tag{2}
```

The empty cone convention is $`\{0\}`$. For $`P\in\mathcal P`$, g is the conditional mean of U given the output, so $`|c|^2+|a|^2=\|g(P)\|_2^2\le1`$. Fix $`P_*\in\mathcal P`$ positive throughout E by averaging. Then $`\|g(P_*)\|_2<1`$, since equality would force U to be a function of the output on all positive transitions of E.

The polyhedral cone in (2) is pointed. Indeed Q lies in the relative interior of a unique minimal face of the row hull. The rows on this face are exactly E: any such row can receive some positive mass by extending the segment to Q a little beyond Q. If there are unavailable rows, an exposing functional for this face, centered at Q and with appropriate sign, belongs to the span of F. Therefore a vector l and a constant $`b>0`$ satisfy

```math
       l\cdot f_x\ge b \quad (x\notin E),\qquad
       |v|\le b^{-1} l\cdot v\quad(v\in\mathcal C),                  \tag{3}
```

decreasing b if needed. For the zero cone the second inequality is automatic.

#### The Gaussian problem

Take a fixed horizon $`T>0`$, log time t and physical time $`u=1-e^{-t}`$ ending at $`U=1-e^{-T}`$; the unindexed U used as a time is distinct from the row variable. Use a common filtration with initial $`\xi\sim\gamma=N(0,1)`$ and Brownian motions B (scalar) and W' (the dimension of F). They need not be jointly Gaussian. An admissible control consists of:

* a predictable pair $`(w_u,c_u)\in\mathcal K`$ with $`d[B,W']_u=c_u\,du`$;
* a continuous adapted process A starting at zero, with increments in $`\mathcal C`$.

In particular A has finite variation by (3), but it need not have finite energy or even be absolutely continuous. Private randomness is allowed. Under the base law $`\mathbb P`$ set

```math
 X_t=e^{t/2}(\xi+B_u),\qquad Y_u=W'_u+A_u,\qquad
 h_t=e^{t/2}\varphi(X_t)/\varphi(\xi),\qquad
 d\widehat{\mathbb P}=h_T\,d\mathbb P ,                               \tag{4}
```

where $`\varphi,\Phi`$ denote the standard normal density and distribution function. Call the last law the bridge. The reward and price are

```math
 \begin{split}
 R_T&=\widehat E\int_0^T w_u(X_t^2-1)\,dt,\qquad
 K_T=D(\widehat{\mathbb P}_Y\Vert\mathcal W),\\
 V_{\mathcal C}(T)&=\sup(R_T-K_T),\qquad
 \Gamma_{\mathcal C}=\inf_{T>0}V_{\mathcal C}(T)/T ,
 \end{split}                                                        \tag{5}
```

where $`\mathcal W`$ is Wiener measure, and the price sees only Y. The process $`h_t`$ is a mean-one martingale, also given initial information. Under the bridge X is a stationary Ornstein–Uhlenbeck process with drift $`-X/2`$ and unit volatility.

**Theorem 1.** For length n with noiseless feedback and lists of size at most d, let $`M^*`$ be the largest number of equiprobable messages at error at most $`\varepsilon`$, for either average or maximal error. Under the hypotheses above,

```math
 \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
        +(\tfrac12+\Gamma_{\mathcal C})\log n+o(\log n).              \tag{6}
```

This holds uniformly in positive integers d and errors in compact subintervals of $`(0,1)`$. The converse allows randomization and the construction uses deterministic trees. With

```math
 \begin{split}
 \beta&=2\varphi(1)(\max_{\mathcal P}Pw-\min_{\mathcal P}Pw),\\
 C_0&=\tfrac12-\tfrac12\log((1-e^{-1})(1-\|g(P_*)\|_2^2)),
 \end{split}
```

one has

```math
 0\le\Gamma_{\mathcal C}\le\beta,\qquad
 0\le V_{\mathcal C}(T)/T-\Gamma_{\mathcal C}
       \le(\beta+C_0)/(T+1).                                         \tag{7}
```

The values in (5) can be approximated by bounded drift rates and finite grids as specified below. In particular the new data contributed by unavailable rows are just the cone, up to the common choice of coordinates.

**Theorem 2.** The feedback term $`\Gamma_{\mathcal C}`$ is positive if and only if $`\beta>0`$. There is a channel with 108 columns for which adding two unavailable rows increases $`\Gamma`$ strictly, from below $`\beta`$ to exactly $`\beta`$. Even the row information laws of the added rows are copies of an old one.

We use [H, *The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md). The new steps are the cone limit in §2, its reduction to ordinary grid decisions in §§3–5, and the reverse-time calculation and example in §§7–8. Section 6 gives all changes needed to [H]'s construction. If there are no unavailable rows, (5) recovers the main case of [H].

### 2. Upper bound and the cone limit

As in [H, §2], the assertions about the bridge follow by Gaussian convolution. With zero drift and constant action the output has Wiener law even after tilting: the two drivers are then a fixed-covariance Brownian pair independent of the initial variable, and integrating $`h_T`$ over that variable gives one. Thus the value is nonnegative. Pointwise optimization gives $`R_T\le\beta T`$. The values are subadditive by splitting the horizon and taking marginal output entropies against independent increments. For the second part, tilt the history through the split and run the base dynamics thereafter, scaling all physical increments including A by the same positive factor; this preserves the cone. The second likelihood is the ratio of the two tilts, starting at a fresh standard normal marginal. Hence the infimum in (5) is also the long-time limit.

We detail the changes to the upper bound in [H, §§3–4]. Fix a deterministic code; for the average converse random tapes may first be fixed. Put

```math
 \tau=\log(M/d)-\tfrac12\log n,\quad s=(nC-\tau)/\sqrt V,\quad
 S_i=\sum_{j\le i}U_{x_j}(y_j),\quad
 z_r=(s+S_{n-r})/\sqrt r,\quad H_r=\sqrt{n/r}\,\varphi(z_r).
```

Take block length T on the log clock and fixed $`0<\zeta<1/4`$, boundaries $`r_j=\lfloor ne^{-jT}\rfloor`$, number of blocks $`m=\lfloor(1-\zeta)\log n/T\rfloor`$, and $`N=r_m`$. The discrete tilt $`\Pi`$ on true paths has density $`H_N/A_n,\ A_n=E H_N`$.

Compare codes with (6) using any excess coefficient $`\rho_n`$ in place of $`\Gamma_{\mathcal C}`$ and absorbing the remainder in $`\rho_n`$. We need only consider sequences with this coefficient bounded below. The estimates through (13) of [H] use only (1), not row availability. They give:

1. $`\rho_n=O(1)`$, $`A_n=\varphi(s/\sqrt n)+o(1)`$ bounded away from zero, and $`D_*=\Pr(\text{error},s+S_n\ge0)=O(\log n/\sqrt n)`$.
2. For any function L of the outputs through $`n-N`$, with $`|L|\le C'\log n,\ E_{Q^n}\exp L\le1`$,

```math
              D_*\ge A_n E_\Pi L/\sqrt{nV}
                              -o(\log n/\sqrt n).                     \tag{8}
```

3. With $`\Pi`$-probability tending to one, every interval of k slots through $`n-N`$ has $`|\sum(W_{x_i}-Q)|\le C'\sqrt k\log^2 n`$.
4. On histories with r remaining, $`N\le r\le n`$, the tilt differs in total variation by $`O(N^{-1/2})`$ from using density $`H_r/A_n`$. The success bound before paying $`D_*`$ has the clipped expansion [H, (10)] in the row rewards w.

Choose a uniformly random block j. With $`r=r_j,r'=r_{j+1}`$, form the observed path Y of its partial sums of $`F(y_i)`$ divided by $`\sqrt r`$, interpolated on $`[0,U]`$. The reference laws under $`Q^n`$ converge to Wiener law uniformly in j. Under $`\Pi`$ the mixed block Y is tight. Indeed choose a compact set whose complement has reference probabilities at most $`e^{-2K}`$, and take L to be the sum over the blocks of K times the indicator of that complement minus the log normalizer on each block. For fixed K the product reference and (8) apply. Each log normalizer is at most $`e^{-K}`$, so the mixed probability of the complement has upper limit $`O_T(1/K)`$. Tightness follows as K can be arbitrarily large.

Next tilt only through the block start by $`H_r/E H_r`$ and use the true dynamics in the block. Under this law write the paths of normalized sums

```math
 B:\ U_{x_i}(y_i),\quad W':\ F(y_i)-f_{x_i},\quad
 A:\ f_{x_i},\qquad Y=W'+A ,
```

using the same division by $`\sqrt r`$, with $`f_x=0`$ on E. Also record the starting position $`z_r`$ and the path of integrated one-hot row indicators at unit rate. The latter is Lipschitz, the start tends to $`\gamma`$, and B and W' are tight by bounded martingale increments. For any limit of these variables, B is Brownian by its conditional variance. Thus the density ratio

```math
                  (H_{r'}/H_r)(E H_r/A_n)
```

converges in distribution to the strictly positive $`h_T`$ of (4), with expectations tending to one. Its limit has mean one. These statements follow as in [H, §4], and do not yet use tightness of A. By item 4 the ratio changes the initial tilt to the mixed block law under $`\Pi`$ up to vanishing total variation. Consequently the initial-tilt Y is tight as well: split any exceptional set according as the ratio is below a small constant or not. Now A is tight.

In any joint limit the differences of A belong to the closed cone; W' and B remain continuous martingales for the joint past. For these martingale tests use bounded continuous functions of that past and grid rounding; the martingale coordinates have bounded fourth moments. Item 3 yields a predictable limiting row law $`P_u\in\mathcal P`$ almost everywhere by backward differentiation of the integrated row path, first under the end tilt and then by equivalence. In particular unavailable rows have zero ordinary occupation. Thus

```math
       d[W']_u=\operatorname{Id}\,du,\qquad d[B,W']_u=c(P_u)\,du .
```

Indeed the per-row output compensator is $`E_x FF^{\mathsf t}-f_x f_x^{\mathsf t}`$; its second term vanishes after integration against $`P_u`$. The cross compensator is $`E_x[U_x F]`$. The bracket test gives an admissible base law, and the end tilt gives its bridge.

Apply (8) with a sum of any fixed bounded continuous test of the observed Y, subtracting its log exponential mean on each reference block. Taking the supremum after passage to the limit gives $`\liminf \sqrt{nV}D_* /(m A_n)\ge K_T`$, by the variational formula for entropy. The clipped reward integrals converge by continuity and weak convergence of the integrated row measures as in [H, §4]. Unclipping after taking the limit, [H, (10)–(11)] give

```math
              \limsup\rho_n\le(1-\zeta)V_{\mathcal C}(T)/T+O(\zeta).
```

One can extract from a subsequence attaining the upper limit. Let $`\zeta`$ decrease to zero and take the infimum in T.

### 3. Localize on the public history and smooth two private coordinates

Here and in §§4–5 the horizon T is fixed. We prove the following approximation statement.

**Lemma 3.** In (5), to any positive tolerance one may take a finite deterministic grid in physical time. On each cell choose at its start a law P in $`\mathcal P`$ and a bounded drift rate $`v\in\mathcal C`$, holding them constant through the cell:

```math
 dA_u=v\,du,\qquad (w_u,c_u)=(Pw,c(P)).
```

Each P contains a fixed positive fraction of $`P_*`$. The choices are continuous functions of the initial variable, preceding grid increments of B and Y, and finitely many independent uniforms, past and current. The grid and bounds may depend on the tolerance and horizon.

The obstacle is hidden singular variation. Output entropy need not control the energy of A in the original filtration. In particular, replacing its increments by a delayed time average and charging the resulting error in squared drift is not justified.

We shall use a simple observation. If an observed law has density L in $`L^{1+p}`$ against a reference and one weights the joint law by a density Z with $`E Z^{1+q}`$ bounded, for $`p,q>0`$, then the new observed density has a bounded $`1+p'`$ moment for some $`p'>0`$. Indeed raise $`L E[Z\mid\text{observation}]`$ to that power, integrate against the reference and apply Hölder under the original law, taking $`p'`$ sufficiently small. For densities with such a common power bound, total variation convergence implies convergence of entropy by uniform integrability. Also

```math
 E h_T^{1+p}\le e^{pT/2} E e^{p\xi^2/2}\quad(0<p<1),
 \qquad
 \widehat E h_T^{-1-q}= E h_T^{-q}<\infty
       \quad\text{for sufficiently small }q>0 .                       \tag{9}
```

The first uses $`E[h_T\mid\xi]=1`$; the second follows from the base Gaussian law of $`X_T`$.

#### Public stopping

Consider any admissible law of finite price. By an arbitrarily small loss we can suppose that **both** the bridge and base output laws have densities in some $`L^{1+p}(\mathcal W)`$. For the bridge output density, stop when its density martingale on the canonical Wiener filtration first reaches M, or at the end. Use $`M>1`$ tending to infinity. This martingale has a continuous version, e.g. by approximating the terminal density in $`L^1`$ by smooth cylinder functions and applying the maximal inequality. The stopping time $`\tau`$ is usable on the observed path under both laws by absolute continuity. In this argument filtrations can be completed and made right continuous.

Keep everything through $`\tau`$, then set the action to the constant from $`P_*`$, with zero further drift. Retain the score driver B and use fresh residual noise for the output. This is possible by the Brownian increment property at stopping times. In particular the bridge law of the prefix through the stop is unchanged. Under the base, the conditional law of the new output increments given all history at the stop is Wiener, and the remaining bridge likelihood ratio is bounded by

```math
                         e^{T/2+X_{t(\tau)}^2/2},
 \qquad t(u)=-\log(1-u).
```

Compare on a space carrying the stopped prefix (including its length) and the continuation, with the same stopping rule and a fresh Wiener continuation for the reference. Entropy of the observed prefix is at most the old price by data processing. Conditional continuation entropy averaged on early stops costs at most
$`\widehat E[{\bf1}_{\tau<U}(T+X_{t(\tau)}^2)/2]`$, by convexity over hidden histories. The probability of an early stop tends to zero since the canonical density martingale has finite supremum almost surely. The bridge supremum of $`|X_t|`$ has a Gaussian tail at fixed T, by the explicit Ornstein–Uhlenbeck solution. Thus both this extra charge and the change of reward vanish. The new observed bridge density has a power moment greater than one: the prefix density is bounded by M, and the conditional continuation density has its $`1+p`$ moment bounded, after averaging over prefixes, by $`\widehat E e^{p(T+\sup X_t^2)/2}`$ for small p. Concatenating is a measurable map, so this also bounds the corresponding moment on the observed path up to the prefix factor $`M^p`$. Now (9) and the observation preceding it give the same property with some exponent for the base.

We can similarly switch to the constant action with zero further drift at any public stopping time, at vanishing additional bridge price and reward loss if the stopping probability tends to zero. This latter assertion needs no bound on the stopped density: use entropy of the stopped prefix.

#### A public rate and a private smoothing

Hereafter use the **base** law unless specified. By the power bound just obtained, Y has integrable supremum. By (3), A has integrable total variation, since its variation is at most a constant times $`|A_U|`$. There is a public predictable rate $`\alpha=\alpha(u,Y_{\le u})`$ in the cone with

```math
 E\int h\cdot dA=E\int h\cdot\alpha\,du,\qquad
 E\int|\alpha|^2du\le 2D(\mathbb P_Y\Vert\mathcal W)                  \tag{10}
```

for all bounded public predictable h. Indeed for simple predictable h, use the entropy test
$`\int h\cdot dY-\frac12\int |h|^2du`$ with reference exponential mean one. The mean of its stochastic integral part against W' is zero under the base. Scaling h with either sign gives an $`L^2`$ bound for the linear functional. The representing rate extends the identity to bounded predictable tests by uniqueness of finite measures on the generating rectangles. Nonnegativity on dual cone tests yields the cone constraint. Here functions of time and the whole path stopped at the current time are predictable, by continuity of that stopped-path process.

Fix a large period L. Independently add two small noises to the **unscaled** hidden coordinates and reduce modulo L:

```math
                 p=(\xi+Z_1)\bmod L,\qquad
                 q_u=(\xi+B_u+Z_2)\bmod L .                            \tag{11}
```

Use independent centered normals of fixed positive small standard deviation. Both wrapped densities are bounded above and below by positive constants against normalized Haar measure. We will send the noise size to zero and L to infinity, only after a reconstruction at fixed parameters.

Project $`(w_u,c_u)`$ by conditional expectation under $`du\,d\mathbb P`$ given $`(u,p,q_u,Y_{\le u})`$, retaining its values in the convex polytope $`\mathcal K`$. Call this function $`(\bar w,\bar c)`$. Project the **measure** $`dA`$ onto the same variables, i.e. seek a rate $`\bar v`$ such that

```math
 E\int f(u,p,q_u,Y_{\le u})\,dA_u
    = E\int f(u,p,q_u,Y_{\le u})\,\bar v(u,p,q_u,Y_{\le u})\,du          \tag{12}
```

for every bounded measurable f. This exists, with

```math
               \bar v\in\mathcal C,\qquad
               |\bar v|\le C_{L,Z}|\alpha(u,Y_{\le u})| .               \tag{13}
```

In fact, integrate over the two independent noises first. For nonnegative tests against $`l\cdot dA`$, the left side is bounded by the upper product density constant times the integral using independent Haar coordinates and $`l\cdot\alpha\,du`$, by (10). The law on the right with no rate dominates its Haar version by the lower product density constant. Now use (3) and dual cone tests. This proves (12)–(13); in the zero cone take zero. Take Borel versions throughout.

### 4. Reconstructing the process, not just its one-time marginals

We prove that there is a new base experiment with p constant, $`q_u=q_0+B_u\bmod L`$, and

```math
 Y_u=W'_u+\int_0^u\bar v\,ds,\qquad
 d[B,W']_u=\bar c\,du,\qquad w_u=\bar w ,                              \tag{14}
```

preserving **for every u** the original joint law of $`(p,q_u,Y_{\le u})`$. Here all functions on the right are evaluated on the reconstructed variables. In particular this preserves the whole base output law. It does not assert preservation of the hidden path law.

Use [Trevisan, *Well-posedness of Multidimensional Diffusion Processes with Weakly Differentiable Coefficients*, Definition 2.2 and Theorem 2.5](https://arxiv.org/pdf/1507.01357#page=6): a narrowly continuous probability solution of the finite-dimensional Fokker–Planck equation with Borel drift and nonnegative symmetric covariance, integrable against the time-marginal measure, lifts to a continuous-path solution of the martingale problem with those marginals. We explain the finite-dimensional application and the passage to the full public history.

**Storing a grid.** Take nested dyadic grids on $`[0,U]`$. In addition to the two circle coordinates store Y and all $`Y_{u\wedge s}`$ for grid points s. At level j condition the functions $`(\bar w,\bar c,\bar v)`$ under the original time-marginal measure on time and this finite state, obtaining $`(w^j,c^j,v^j)`$. They converge in $`L^2(du\,d\mathbb P)`$ to the barred functions by increasing conditioning, since the stored coordinates generate the public past. These are also the direct projections from the original control, using (12) for the drift.

The law at time u of this finite state is narrowly continuous and solves the Fokker–Planck equation with these coefficients. To see this, in the original experiment apply Itô's formula to smooth tests. The p coordinate is constant. In a local angular coordinate q has zero drift and variance rate one. The public coordinates have drift $`v^j`$ and identity covariance rate with cross vector $`c^j`$ to q; for stopped copies insert the relevant time indicators $`{\bf1}_{u<s}`$ for their differentials. All these statements concern the projected equation: expectations of the finite-variation terms are exactly the integrals of the projected drift by (12). Time endpoints of stored coordinates have no cost since A is continuous. The covariance is positive semidefinite since $`|c^j|\le1`$. More formally embed each circle by sine and cosine in two real coordinates and apply the usual first and second derivative transformation to the coefficients, including the Itô correction for q. Extend by zero off the embedded state space. The resulting coefficients are Borel, with bounded covariance and integrable drift, by (13) and conditional expectation. Thus the theorem applies in Euclidean space. The lifted paths remain on the circles by continuity and the one-time marginals.

In the resulting martingale problem, stopped copies indeed equal the stopped Y: before their stop the difference has zero drift and zero bracket, and afterwards they are constant. The p coordinate is constant. Lift the displacements of q continuously to the real line starting at zero, calling this process B. It is a continuous local martingale of bracket u, as is seen in local charts by stopping, or by integrating the angular differential in the embedding. Along with $`W'=Y-\int v^j ds`$ this gives the two Brownian drivers with cross rate $`c^j`$. We use here the identity bracket characterization of Brownian motion, separately for each vector of drivers, not independent increments for the pair.

**Refining the grid.** The laws of $`(p,q_0,B,Y)`$ in these reconstructions are tight, since the Brownian coordinates are tight and $`E\int |v^j|^2`$ is uniformly bounded by the original $`L^2`$ norm in (13). Indeed the latter controls the half-Hölder norm of the drift in probability. Take a weak limit. For each u it has the required joint law of $`(p,q_u,Y_{\le u})`$: every finite earlier grid is retained at every later level, and continuous evaluation and increasing grids give this assertion. The coordinate q here is recovered from $`q_0,B`$.

We verify that the martingale problem passes to the limit, since merely matching the indicated laws would not suffice. Use smooth compactly supported functions of $`(B,Y)`$, testing generator increments against bounded continuous functions of the joint past including $`p,q_0`$. The coefficients to be passed are $`c^j,v^j`$. For any tolerance approximate $`\bar c,\bar v`$ in the original $`L^1`$ by bounded continuous functions of time, $`p,q_u`$, Y and the stopped Y coordinates on **one fixed** grid. This follows by increasing conditioning and regularity of finite Borel measures. At every finer level the $`L^1`$ error of the same approximants against $`c^j,v^j`$ on the reconstructed paths is no greater than the original error, by conditional contraction and the exact finite-state marginals. On the limiting paths their error against the barred functions is the original error. With these continuous approximants weak convergence suffices; then let the tolerance vanish. This proves the limiting martingale identities, with the needed integrability by the preserved marginals. Localization in $`(B,Y)`$ yields (14) with Brownian drivers as claimed.

**Returning to the actual score.** Enlarge initial information by sampling $`\xi,Z_1,Z_2`$ conditionally on $`p,q_0`$ from their original joint law, using independent randomness. This keeps the martingale identities since $`p,q_0`$ were already initial. In particular B is Brownian independently of initial information. We have the identities (11) in this reconstruction. The true score and tilt now use (4), not circular coordinates.

As $`L\to\infty`$ and the two noises tend to zero, the bridge output law converges to the original bridge output law in total variation, and the rewards converge. Here are details. Use representatives of p and q in $`[-L/2,L/2)`$ to estimate $`\xi,\xi+B_u`$. Uniformly in u these estimates differ from the true pair by quantities tending to zero in probability, in both experiments: B has the same Brownian marginal and both initial triples have the specified law. Thus $`h_t`$ and $`h_t(X_t^2-1)`$ can be approximated in $`L^1`$, to arbitrarily small error uniformly in u, by bounded functions of $`t,p,q_u`$. First apply continuous cutoffs to the true pair: uniform tails follow from (9) with T replaced by t and Gaussian moments. Then use the same cutoff functions of the representatives and uniform continuity on compact sets. At $`u=U`$ this shows that integrals of $`h_T`$ against any output test bounded by one agree up to an error tending to zero, by the exact joint marginals. For the reward use the same argument at each u, multiplying by $`w_u`$ originally and by $`\bar w`$ on the new process. The integrals with the approximants agree by the defining projection, integrated in log time. We used $`E[h_T\mid\mathcal F_u]=h_t`$.

The output entropies converge as well: the base output law is preserved exactly, has the power bound of §3, and (9) gives a common power bound on bridge output densities by the observation there. This completes the reconstruction with arbitrarily small loss.

### 5. From projected energy to finite decisions

We complete Lemma 3. Fix the reconstruction. By (10) and (13) the energy of its hidden drift is bounded by
$`C_{L,Z}^2\int_0^U|\alpha(u,Y_{\le u})|^2du`$, a public functional finite almost surely. Stop at a large fixed level of that integral and switch to the constant action and zero further drift. This is a public stopping time, with probability of early stopping tending to zero also under the bridge. Use §3. Moreover, the stopped-and-continued base output law still has a power moment in density against Wiener measure: its prefix does by conditional Jensen from the base law, and the continuation is Wiener. Denote the resulting drift by v, with $`\int|v|^2\le H`$ almost surely for a deterministic H. The action can be represented by a predictable input law P in $`\mathcal P`$, by selecting a measurable convex representation in (2), for instance using the first affinely independent fitting subset of the vertices.

Write

```math
        dB=c(P)\cdot dW'+(1-|c(P)|^2)^{1/2}\,dW''
```

for an additional scalar Brownian driver jointly independent of W'. As in [H, §2], divide the martingale residual by its volatility on the nonzero set and use fresh independent Brownian noise on the zero set. Take simple predictable grid decisions $`P_j,v_j`$ converging to $`P,v`$ in $`L^2(du\,d\mathbb P)`$, valued in $`\mathcal P,\mathcal C`$, with rates bounded for each j. We can take mesh tending to zero, $`P_j`$ containing a positive fraction of $`P_*`$ for each j, and $`\int|v_j|^2\le H+1`$ almost surely. Indeed use density of predictable rectangles, truncation and projection, and a vanishing positive mixture. Set the drift to zero from the first cell which would violate the energy budget; the event of a cut has probability tending to zero by $`L^2`$ convergence, and the integrated squared errors still tend to zero in mean.

**Hold the output path fixed.** Define on this same space

```math
 \begin{split}
 Z_j&=\exp\left(\int_0^U(v_j-v)\cdot dW'
                       -\tfrac12\int_0^U|v_j-v|^2du\right),
       \qquad d\mathbb P_j=Z_j\,d\mathbb P,\\
 W'_j&=W'+\int(v-v_j)\,du,\qquad
 dB_j=c(P_j)\cdot dW'_j+(1-|c(P_j)|^2)^{1/2}dW'' .
 \end{split}                                                         \tag{15}
```

Under $`\mathbb P_j`$ the joint drivers $`(W'_j,W'')`$ are Brownian by Girsanov, initial information retains its law, and $`Y=W'_j+\int v_j du`$ is unchanged as a random variable. The fixed energy bound gives bounded moments of every positive order for $`Z_j`$, by applying the exponential martingale with scaled integrand. The densities converge in probability to one. Under $`\mathbb P`$, $`B_j\to B`$ uniformly in probability by the martingale isometry, continuity of square root and the vanishing drift error in (15).

Now define the new tilt $`h_T^j`$ from $`B_j,\xi`$. The products $`Z_j h_T^j`$ converge in probability to $`h_T`$ and have a common power moment above one under $`\mathbb P`$: apply Hölder under $`\mathbb P_j`$ and use (9) there, with the moments of $`Z_j`$. Thus tilted output laws converge in total variation and have converging entropies, by the power observation in §3 applied to the fixed base output. Bounded clipping and stationarity of X in each bridge give convergence of rewards. The change of measure is important here; convergence of observed paths alone would not give an upper bound on the price.

**Conserving only grid information.** For each j reproduce the decisions by their base conditional laws given $`\xi`$, preceding decisions and preceding grid increments of the Brownian drivers in (15), using fresh uniforms. Future increments are independent of these data. This preserves the entire joint grid law and the tilted grid law because the final likelihood depends only on grid information. After this change the between-grid output bridges are unused independent Brownian bridges, since the drift is constant on each cell. The price is just the grid price, which cannot be higher than the old path price. Replacing the reward by its left grid sum before and after the change costs $`O_T(\sqrt{\text{mesh}})`$ by the Gaussian bridge transitions.

Finally on a fixed grid approximate the decision functions of initial position, driver increments and uniforms by continuous functions agreeing outside sets of arbitrarily small probability. Use Lusin's theorem, continuous extension and projection into the compact convex allowed ranges of laws and rates. Here express each decision directly in terms of the exogenous past, unfolding past decisions first. Coupling on the same drivers gives identical grid data and likelihoods off exceptional events; by (9) the corresponding tilted probabilities also tend to zero. The resulting output entropies converge: the base output law has a uniform power bound in density by the bounded drift (change the drift to zero by (15), then use conditional Jensen); (9) gives one for the bridge. The reward comparison follows by clipping. The driving increments can be recovered continuously in sequence from B, Y and past decisions, since the fraction of $`P_*`$ gives a uniform positive lower bound on $`1-|c(P)|^2`$ for this grid. This proves Lemma 3.

### 6. Realizing both kinds of output shift

We give the lower bound in (6)–(7). We spell out how the grid, the conditional Gaussian correction and the likelihood arguments in [H, §§5–8] change when the F coordinates themselves have a drift. Fix a finite policy of Lemma 3 with reward R and price K on $`[0,T]`$, to within any desired tolerance of the value in (5).

**Paying only for F.** Add a first unit of log time at $`P_*`$, without drift, making the block length $`S=T+1`$. In the remaining part use the Lemma 3 policy with its own rescaled clock. In the full Gaussian experiment the standard output drivers now have coordinates F and G with score cross rates $`c=c(P),a=a(P)`$. We prescribe the cone rate $`v_F`$ in F and a free signed rate $`v_G`$ in G, in physical time. We can attain, with continuous grid decisions and bounded rates, reward $`R'`$ and price $`K'`$ satisfying

```math
 R'\ge R-\epsilon,\qquad
 K'=D(\widehat{\mathbb P}_{\xi,Y^F,Y^G}\Vert
               \gamma\otimes\mathcal W_{\rm full})
                        \le K+C_0+\epsilon                            \tag{16}
```

for any $`\epsilon>0`$. Notice the revelation of the **initial** position.

Here are the details of this transfer. In the main grid use the score positions rather than the equivalent score increments, replacing each reading by that position plus small independent centered Gaussian noise, also for all later uses. Both the action and the F drift use these readings, preceding F increments and private uniforms. For fixed grid this costs arbitrarily little in reward and F price. For the reward, couple under the base using the same drivers and pass to the tilt by (9). For the price, one needs more than path continuity: under the reference grid law of the F outputs, integrate over the private coins, initial position and independent scalar residual noise. In the recursion recover the F driver increments by subtracting the chosen drift times the cell length. Weight by the product of the conditional normal likelihoods
$`\exp(v_F\cdot\Delta Y^F-|v_F|^2\Delta u/2)`$
and by the terminal tilt h. The integrands converge pointwise as the reading noise tends to zero by decision continuity. The integrated densities converge in $`L^1`$ by nonnegativity, Fatou and normalization (equivalently use the joint densities before integration). Their entropy converges by the common power bound from bounded rates and (9). Unused between-grid bridges add no entropy.

The reset price is as in [H, §5]. Under the full bridge, the initial position, initial unit outputs and position at the restart have joint density against their independent normal, Wiener and normal references at most

```math
                  \frac{e^{\xi^2/2}}
                  {\sqrt{(1-e^{-1})(1-\|g(P_*)\|_2^2)}} .
```

This follows by conditioning the base score on the initial outputs on that first unit and multiplying by $`h_1`$. Attaching the same restarted F kernel given the restart position to both laws and then forgetting that position shows that the first unit costs at most $`C_0`$ in addition to the restarted marginal F price. The restart has the standard normal law, and the policy for F and the action does not use any earlier information.

On the log clock, under the bridge, after the restart we have

```math
 dX=-X\,dt/2+dB^0,\quad
 dY^F=dW^F+(\tilde v_F-cX)\,dt,\quad
 dY^G=dW^G+(\tilde v_G-aX)\,dt,
 \qquad \tilde v=e^{-t/2}v .
```

The outputs use the deterministic change of increments $`dY\mapsto e^{t/2}dY`$; the W noises are independent Brownian coordinates, with cross rates c and a to $`B^0`$. The filter of [H, (17)] is now applied with

```math
 \begin{split}
 dI^F&=dY^F-\tilde v_F\,dt+c m\,dt,\qquad
 dm=-m\,dt/2+(1-p)c\cdot dI^F,\qquad
 p'=1-p-(1-p)^2|c|^2,\\
 \tilde v_G&=a\left(X-\frac{X-m}{p}\right).
 \end{split}                                                         \tag{17}
```

The added F rate is known to the filter: it conditions on initial position, reset observations, private decision coins, noisy readings and the F history. Thus the conditional Gaussian updates at the readings are unchanged. Within each cell the error $`X-m`$ has variance p, and zero covariance with the innovations and G observations up to the current time: the instantaneous coefficients are $`c-(1-p)c-pc`$ and $`a-a`$. This is exactly the Gaussian calculation of [H, §5] after subtraction of the known F drift. The restarted G output is independent Wiener noise relative to the previously priced data. The variance p stays bounded below on the fixed grid, since it starts positive and the finitely many readings are noisy. Approximate the G rate on finer grids in squared mean by bounded continuous decisions as there. Conditional on the complete restarted X and F paths, reset data and all coins, the residual G covariance rate
$`\operatorname{Id}-aa^{\mathsf t}/(1-|c|^2)`$
is uniformly positive definite when G is nonempty. The changes in the conditional normal laws cost at most a constant times the integrated squared error. P and $`v_F`$ never use the restarted G path. This proves (16).

**Input perturbation.** For $`v_F\in\mathcal C`$ and arbitrary $`v_G`$, there is a continuous choice of signed input vector D of mass zero with

```math
 D(x)\ge0\ (x\notin E),\qquad
              DW/Q=v_F\cdot F+v_G\cdot G .                            \tag{18}
```

Indeed represent $`v_F`$ by nonnegative coefficients of $`f_x`$ continuously and homogeneously. For a nonzero cone triangulate its compact section $`l\cdot v=1`$, choose fixed representations on the triangulation vertices and interpolate; scale back including zero. Take these coefficients on unavailable rows and subtract their sum times $`P_*`$. This realizes $`v_F`$ and some G component. Any G discrepancy can be corrected linearly by mass-zero vectors on E, since the orthogonal complement of F in the full function space is the span of $`W_x/Q,\ x\in E`$, and centering imposes zero total mass. This proves (18). On bounded rate sets D is bounded.

On each cell of a block starting at r remaining slots, independently draw inputs along the visited branch from

```math
                         P+r^{-1/2}D(v_F,v_G).                         \tag{19}
```

This is nonnegative for all large r, by (18) and the fixed fraction of $`P_*`$. Although the new rows can be sampled, their ordinary proportion tends to zero. Under the base, the normalized score remains centered with conditional variance one by (1). The output sums on the full centered basis $`\mathcal B=(F,G)`$ now acquire drift $`v=(v_F,v_G)`$, and the limiting covariance and score cross rates remain identity and $`b=(c,a)`$. This proves the Gaussian grid and clipped reward limit [H, §6(a)] by the same bounded cell central limit theorem.

For the likelihood limit [H, §6(b)], the exact current-cell output factors against Q are $`1+r^{-1/2}v\cdot\mathcal B(y_i)`$. Given the decision, the one-slot posterior mean of the unscaled score, weighting the current cell alone, is

```math
 g(P)(y_i)+r^{-1/2}
  \left(g(D)(y_i)-g(P)(y_i)v\cdot\mathcal B(y_i)\right)+O(1/r).
```

Extend g linearly. The bracket has Q mean $`-b\cdot v`$ since $`E_Qg(D)=0`$. Thus for reference cell strings of frequencies tending to Q and normalized centered sum tending to y, the posterior normalized score has limiting normal law with mean $`b\cdot(y-v\Delta u)`$ and variance $`(1-|b|^2)\Delta u`$. This and the limiting factor $`\exp(v\cdot y-|v|^2\Delta u/2)`$ are exactly the shifted Gaussian recursion of (16). The finite-grid likelihood argument of [H] applies with $`\mathcal B`$ instead of G in the bounds, by bounded drift and the bounded alphabet. In particular for block density $`l_j`$ including the ratio of endpoint tilts, the bound [H, (24)] becomes

```math
            \log^+ l_j\le C_S'(1+z_r^2+\sum_{\rm cells}|\Delta\mathcal B|).
```

The sums have the same bounded conditional moments used there.

**Repetition.** Use S in place of T for the blocks of §2. On the last N slots use independent $`P_*`$. The proof of [H, §§7–8] now applies verbatim with the above basis change: (23) there replaces conditional block means against the end tilt; (25) normalizes the branch kernel at each private start, so the observed log likelihood through $`n-N`$ is at most $`mK'+o_\Pi(m)`$ in probability. All branch masses are positive because the reference factors above are positive for large r. For the competition estimate the conditional one-slot density has squared integral at most $`1+C'/r`$ on a block, by (19), and the final N outputs conditionally have law $`Q^{\otimes N}`$ in the ensemble. These are the two channel-specific bounds in [H, §8]. Taking twice the intended number of independent trees and keeping half with both the clipped reward and the competition estimate gives the maximal-error lower coefficient $` (R'-K')/S`$ after unclipping and letting the final-slot fraction parameter and test slack go to zero. Thus with
$`B_n=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)+\tfrac12\log n`$,

```math
 \liminf_{n\to\infty}\frac{\log(M^*/d)-B_n}{\log n}
             \ge\frac{V_{\mathcal C}(T)-C_0}{T+1}.
```

Taking the limit in T gives (6); using $`V_{\mathcal C}(T)\le\beta T`$ gives (7). The arguments permit arbitrary d and interior error sequences.

### 7. Running the output backwards

We give a lower bound with no horizon to optimize. For any smooth $`P(x)\in\mathcal P`$ on the real line constant on the two tails (the constants can differ), write $`c(x)=c(P(x))`$. Then

```math
 \Gamma_{\mathcal C}\ \ge\
 \int\left[(P(x)w)(x^2-1)
            -\tfrac12\operatorname{dist}(c'(x),\mathcal C)^2\right]
                                  \gamma(dx).                         \tag{20}
```

Use this action at $`X_t`$, and in log time take the cone rate $`v(X_t)`$ given by closest-point projection of $`c'(X_t)`$ onto $`\mathcal C`$. The deterministic clock transformation multiplies physical increments by $`e^{t/2}`$; this is invertible, preserves entropy against the corresponding Wiener law, and the required physical rate $`e^{t/2}v`$ is still in the cone. The base experiment is obtained by first taking the scalar score driver, then using independent residual Brownian noise for the output. Under the bridge, on the log clock,

```math
 dX=-X\,dt/2+dB^0,\qquad
 dY=c(X)(dB^0-X\,dt)+L(X)dZ+v(X)\,dt ,
 \qquad LL^{\mathsf t}=\operatorname{Id}-cc^{\mathsf t},
```

with Z independent of the whole stationary score process. This follows from (4) by the exponential change of measure as in (17).

Reverse time on $`[0,T]`$, using $`\bar X_t=X_{T-t},\ \bar Y_t=Y_T-Y_{T-t}`$. The stationary Gaussian covariance shows that $`\bar X`$ has the same Ornstein–Uhlenbeck law; write its driver as $`\bar B`$. Then

```math
 d\bar Y=-c(\bar X)d\bar B+L(\bar X)d\bar Z
                       +(v(\bar X)-c'(\bar X))dt .                     \tag{21}
```

Indeed the original score term is $`c(X)dX-c(X)Xdt/2`$. Apply Itô's formula to an antiderivative of c in the two orientations: each contributes $`-c'/2`$ to the reversed expression, and the two linear drift terms cancel. The Z term can be reversed conditionally on X. Thus the reversed driver has identity bracket. Removing its bounded drift by Girsanov and using data processing gives the upper bound $`T E_\gamma|v-c'|^2/2`$ on the output entropy, since reversal preserves Wiener measure. This proves (20).

For $`\beta>0`$, interpolate between minimizing and maximizing laws for $`Pw`$, using weight $`s f(x)`$ on the latter with $`0<s<1`$ and a smooth nonzero bump $`0\le f\le1`$ supported in $`1<x<2`$. The reward in (20) is positive linear in s while the cost is at most quadratic. This proves the positivity assertion. Also if two maximizing laws and a minimizing law, with correlations $`c_-,c_+,c_0`$ respectively, satisfy

```math
                         c_0-c_-,\ c_+-c_0\in\mathcal C,                \tag{22}
```

then $`\Gamma_{\mathcal C}=\beta`$. Follow the three laws in order minus, zero, plus, interpolating monotonically on shrinking neighborhoods of $`-1,1`$. The cost in (20) vanishes and the reward tends to $`\beta`$.

### 8. Two new rows

Take outputs $`(s,t,i)`$ with independent uniform signs s,t and uniform position i modulo 27 under Q. Use the numerators $`16,8,4,2,1`$ over a common denominator 384. In each flag pair use one list of 27 positions. The counts of the five numerators in a list are made from

```math
       D=(0,7,0,20,0),\quad H=(1,0,18,0,8),\quad
       d=(1,0,-5,0,4).
```

The available rows are as follows.

* Low rows have counts D in each list with the seven eights consecutive. Take all shifts of the four lists by $`j,k,j+k,j+2k`$, respectively, for $`j,k`$ modulo 27.
* High rows of the first kind have counts $`H-sd`$ in each list; those of the second kind have counts $`H+td`$. Choose any arrangement and take all simultaneous cyclic shifts in each kind.

Every list has numerator sum 96. Uniformly shifting within any of the three families realizes Q, so all these rows are available. There are distinct positive entries in the same column. Writing a numerator as $`2^{4-l}`$, the laws of l weighted by the numerators for D and H have common mean $`11/6`$, variance $`35/36`$, and third raw moments $`71/6,68/6`$, respectively. The perturbations cancel across flags. Thus (1) holds with
$`C=\log(27/6)-(11/6)\log 2,\ V=(35/36)\log^2 2`$,
and both high kinds have the same strictly higher reward.

Here $`F=(s,t,st)`$ suffices. In fact, for a function of zero mean on every low row, average over shifts given one of the four shift coordinates; the other three each stay uniform by pairwise independence modulo 27. Therefore the sum of that function on any consecutive seven positions in the fixed list is constant. Comparing adjacent starts gives period seven and hence constancy within the list. The remaining restriction is zero overall mean on the four flag pairs. The low and two high correlations in this basis are, respectively,

```math
             0,\qquad (-b,0,0),\qquad (0,b,0),\qquad b=3/(2\sqrt{35}).
```

Indeed the change in the numerator-weighted sum of l from d is $`-24`$. These correlations are rowwise, so they determine (2) by mixtures.

**Without new rows, the gain is strictly below the bound.** If $`\Gamma_{\{0\}}=\beta`$, the horizon-one value equals $`\beta`$ and this maximum is attained. To check attainment, take a maximizing sequence in the base experiment and record $`\xi,B,W'`$ and the integrated bounded actions. Tightness is immediate; in a weak limit the martingale products give the bracket constraints and backward differentiation gives predictable actions in the convex polytope. The tilt passes by (9), and the rewards pass by clipping and stationarity, as in §2. Entropy is lower semicontinuous. Thus equality would give zero output entropy and pointwise maximal reward almost everywhere.

Project the output onto the unit direction $`(-1,1,0)/\sqrt2`$. On the log clock in the bridge the scalar correlation is now forced to be $`c(x)=b{\bf1}_{|x|>1}/\sqrt2`$ at the current state x. Denote the scalar output by Y; put $`h(x)=xc(x)`$. Then

```math
                 dY=dW^0-h(X)\,dt,\qquad d[W^0,B^0]=c(X)\,dt
```

with standard Brownian drivers as in §7. Let $`P_v`$ denote the stationary Ornstein–Uhlenbeck transition operator at time v. For $`s>0`$,

```math
 \begin{split}
 E[Y_s h(X_s)]
   &=\int_0^s E_\gamma[c(x)(P_v h)'(x)-h(x)P_v h(x)]\,dv\\
   &=-\sqrt2\, b\,\varphi(1)\int_0^s P_v h(1)\,dv<0 .
 \end{split}
```

The first identity follows by pairing the martingale $`P_{s-r}h(X_r)`$ with $`W^0_r`$ up to $`s-\delta`$ and then taking the $`L^2`$ limit; the drift term uses the same conditional expectation. For the second integrate by parts on the two outside intervals, first with $`v>\delta`$. The smoothed function is odd and is positive at 1 by the positive mean of the Gaussian transition from 1. Consequently $`E Y_s^2=s-2\int_0^s E[Y_r h(X_r)]\,dr>s`$, contradicting Wiener output.

**Adding exactly two rows.** Take a low row and, for each fixed t, exchange an eight at $`s=-1`$ with a two at $`s=1`$. This gives one added row. Starting again from a low row make the corresponding exchanges in t for each fixed s, giving the other. Their F means are positive multiples of the first and second coordinate vectors, respectively. Neither can receive any mass in a law inducing Q. They preserve (1) by permutation. The new cone now satisfies (22), so the upper bound is attained as a logarithmic coefficient. This proves Theorem 2.
