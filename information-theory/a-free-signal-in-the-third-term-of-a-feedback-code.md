# A free signal in the third term of a feedback code
## A variational formula with a finite-horizon bound, and an equality test by two linear programs

*Research draft. Fixed finite channel, no input constraint, fixed blocklength and noiseless feedback of past outputs. Uses the estimates [C] and [U] below. No external review or priority claim.*

> **导读**　每个输入字母都能出现在某个容量最优分布里；最优分布的信息量方差相同，但各字母的方差不同。怎样算出反馈在正态近似之后多给的那一项？只须知道一个数和一个多面体。这里的公式允许一个看似过分自由的操作：编码者能按自己的历史，另写下一条连续曲线。它甚至不必是半鞅。代价是把这条曲线和其余观测一起与白噪声比较，按整段相对熵收费。
>
> 为什么这种自由不会高估收益？先延迟一小格，再把写好的数在下一格里慢慢放出去。原信道会添上与得分相关的噪声。我们不去压平每次噪声，而是让它与下一得分脱钩，再用许多次很小的校正调出需要的整段分布。另给一个不必做随机优化的判据，恰好判断何时能拿满显式上界。

### 1. Channel, experiment and results

Use natural logarithms. Write $`W_x`$ for an input row of the discrete memoryless channel. Delete impossible outputs. Assume there is a capacity-achieving input distribution $`P_*`$ positive on every input, and write $`Q=P_*W>0`$, C for capacity, and

```math
 I(x,y)=\log(W_x(y)/Q(y)),\qquad
 \mathcal P=\{P\text{ an input law}: PW=Q\}.
```

Use positive transitions only. Then $`E_x I=C`$ in each row by perturbing $`P_*`$, and mutual information at P is $`C-D(PW\Vert Q)`$, so $`\mathcal P`$ consists of exactly the capacity achievers. Assume

* $`\sum_x P(x) E_x (I-C)^2=V>0`$ on $`\mathcal P`$, but the individual row variances are not all equal;
* some column contains two different positive entries.

Define

```math
 U=(I-C)/\sqrt V,\qquad v_x=E_x U^2,\qquad w_x=\sqrt V E_x U^3/6 .
```

Let F list an orthonormal basis of the functions of the output with mean zero under every row, using $`L^2(Q)`$. Write $`\mathcal G`$ for the orthogonal complement within the centered functions. There is a unique $`\lambda\in\mathcal G`$ with $`W\lambda=v-1`$: every signed input annihilating W annihilates $`v-1`$ by perturbing $`P_*`$, solutions are centered, and one can project out F. Complete F with an orthonormal basis G of $`\mathcal G`$, starting with $`L=\lambda/\|\lambda\|_2`$. With $`E_P`$ denoting expectation at $`P(x)W_x(y)`$, put

```math
 \begin{split}
 \theta&=\sqrt V\|\lambda\|_2/2>0,\qquad
 b(P)=Pw-\theta E_P[UL],\qquad c(P)=E_P[UF],\\
 \mathcal A&=\{(b(P),c(P)): P\in\mathcal P\},\qquad
 \beta=2\varphi(1)(\max_{\mathcal P}b-\min_{\mathcal P}b).
 \end{split}                                                        \tag{1}
```

Here $`\varphi,\Phi,\gamma`$ denote the standard normal density, CDF and law. An empty F is allowed. The vector $`(c(P),E_P[UG])`$ has norm at most one on $`\mathcal P`$, by projection onto output functions. The inequality is strict at $`P_*`$ since otherwise U is determined by the output.

* [C, *From Gaussian cells to feedback codes*](from-gaussian-cells-to-feedback-codes.md), Theorem 1 for construction, §2 for smoothing.
* [U, *A third term from unequal row variances*](a-third-term-from-unequal-row-variances.md), the public alarm argument of §3. We do **not** impose [U, (1)], that $`c(P)`$ be constant. The use of that assumption in [U] to evaluate the coefficient is not part of our input.

**Experiment.** Fix $`T>0`$. In a common filtration choose a predictable action $`P_t\in\mathcal P`$, and use a scalar Brownian motion B and a vector Brownian motion W' of the dimension of F, with

```math
 \begin{split}
 d[B,W']_t&=c(P_t)\,dt,\qquad X_0\sim\gamma,\\
 dX_t&=-X_t\,dt/2+dB_t,\qquad
 dY_t=dW'_t-c(P_t)X_t\,dt .
 \end{split}                                                        \tag{2}
```

Initial variables are known at time zero; the two Brownian motions are Brownian in this filtration but need not be jointly Gaussian. Choose **any** continuous adapted real signal Z. Both Y and Z start at zero. Use the cost and reward

```math
 \begin{split}
 K_T &=D(\operatorname{law}(Y,Z)\Vert\mathcal W),\\
 \mathcal L_T(X,Z)&= E[X_T Z_T]+\tfrac12\int_0^T E[X_t Z_t]\,dt,\\
 R_T &= E\int_0^T b(P_t)(X_t^2-1)\,dt-\theta\mathcal L_T(X,Z),\\
 V(T)&=\sup(R_T-K_T),\qquad \Gamma=\inf_{T>0}V(T)/T ,
 \end{split}                                                        \tag{3}
```

where $`\mathcal W`$ is joint standard Wiener law, with independent coordinates, and only finite costs are admitted. In particular Z has a square-integrable supremum by the entropy inequality applied to a small multiple of its squared supremum. No bracket or drift condition on Z in the full filtration is prescribed. When Z is an ordinary observation with bounded drift and Brownian noise, the price in the reward is the expected integral of X against its increments, using **right** endpoint scores. The middle line of (3) defines it without a stochastic integral against Z. The data needed to compute $`\Gamma`$ are just $`\theta,\mathcal A`$; the action can equivalently take values in $`\mathcal A`$, lifting by a measurable convex representation in its vertices.

**Theorem 1.** Let $`M^*`$ be the largest number of equiprobable messages one can send in n slots with probability of missing the true message at most $`\varepsilon`$, listing at most d messages at each output. For average or maximal error,

```math
 \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
              +(\tfrac12+\Gamma)\log n+o(\log n).                    \tag{4}
```

This holds uniformly over positive integers d and errors in compact subintervals of $`(0,1)`$. Fixed encoding trees suffice; allowing randomization does not improve the upper bound. With

```math
 C_0=-\tfrac12\log\big((1-e^{-1})
       (1-|E_{P_*}[U\,(F,G)]|^2)\big),\quad
 A=\beta+\theta+\theta^2/2,
```

we have

```math
 \theta^2/2\le\Gamma\le A,\qquad
      0\le V(T)/T-\Gamma\le (A+C_0)/T .                              \tag{5}
```

The bound concerns horizon length, not an error rate in a numerical discretization.

**Theorem 2.** Equality $`\Gamma=A`$ holds if and only if **each** of the two faces maximizing and minimizing b contains a law with $`c(P)=0`$. These are finite linear feasibility tests after (1) has been computed.

The test requires $`\theta>0`$. See [U, §1] for the ordinary no-feedback coefficient $`1/2`$; for constant c, [U] also evaluates (3).

### 2. Bounds and the equality test

The marginal X is stationary normal and, conditionally on the history at s, $`X_{s+t}`$ has mean $`e^{-t/2}X_s`$ and variance $`1-e^{-t}`$. This proves additivity of $`\mathcal L`$ upon splitting into intervals, using increments of Z on the second part: the terms involving its subtracted starting value cancel by the conditional mean formula. Marginal relative entropies against independent increments sum to at most the full relative entropy. Thus $`V(T+T')\le V(T)+V(T')`$.

For a continuous adapted output O with law of finite entropy K relative to standard Wiener law, there is a drift l in its **own** filtration with

```math
                   O_t=\widetilde W_t+\int_0^t l_s\,ds,\qquad
                   \tfrac12 E\int_0^T |l_t|^2\,dt\le K .              \tag{6}
```

Indeed testing by the log stochastic exponential of any bounded simple predictable h in that filtration gives
$`E\int h\,dO\le K+E\int |h|^2dt/2`$.
Scaling both signs and applying Hilbert space duality yields l. Testing individual intervals shows the remainder is a continuous martingale. Its identity bracket follows from absolute continuity on path space and the finite variation of the subtracted term. A continuous martingale starting at zero with identity bracket is Brownian by Lévy's criterion. Use the entropy formula $`D(\nu\Vert\mu)=\sup_f(\int f\,d\nu-\log\int e^f\,d\mu)`$ on Polish spaces, with bounded continuous tests sufficient by truncation and regularity. Integrable tests with finite exponential integral give the one-sided inequality.

Apply (6) to $`(Y,Z)`$, writing $`l=(l_F,l_1)`$. Define
$`M_t=\int_0^t e^{-(t-s)/2}d\widetilde W^1_s`$
using the last public Brownian coordinate. Its variance is $`1-e^{-t}`$. We have

```math
 \mathcal L_T(X,Z)=E[X_T M_T]+\int_0^T E[X_t M_t]\,dt
                                   +E\int_0^T X_t l_1(t)\,dt.        \tag{7}
```

For any time integral of an adapted square-integrable process g in place of Z, the functional is $`E\int X_t g_t\,dt`$ by the conditional mean of X. Use $`\widetilde W^1_t=M_t+\int_0^t M_s\,ds/2`$ for the rest. This uses no martingale assertion about public innovations in a larger filtration.

Set $`b_*(x)=\max_P b(P)`$ when $`x^2\ge1`$ and the minimum otherwise, with P in $`\mathcal P`$. The maximal first reward has mean $`\beta T`$ since $`\int (x^2-1)_+\,d\gamma=2\varphi(1)`$. By (6)–(7) and Cauchy–Schwarz,

```math
 R_T-K_T\le AT+\theta
 -E\int_0^T\left[
   (b_*(X_t)-b(P_t))(X_t^2-1)
       +\tfrac12\{|l_F|^2+|l_1+\theta X_t|^2\}\right]dt .           \tag{8}
```

In particular $`V(T)/T\to\Gamma`$ at infinity, by subadditivity, cutting into equal pieces with bounded remainder.

To see the lower bound in (5), take constant P and let
$`Z_t=W''_t-\theta\int_0^t X_s\,ds`$
with an independent standard Brownian motion $`W''`$. Then Y is marginally standard Brownian. Indeed the joint drivers have constant brackets and are jointly Brownian; $`E[X_t Y_s]=0`$ for $`s\le t`$, since the covariance contribution of each noise increment cancels the corresponding integral of $`c E X_s^2=c`$ with the same propagator. Thus Y is Gaussian with zero conditional drift in its own filtration and identity bracket. Given X and Y the extra signal is a shifted Wiener process; $`K_T\le \theta^2 T/2`$ by the Gaussian shift formula and data processing. This formula follows also by considering increments on finite grids and Cauchy–Schwarz, then refining to the path. The reward is $`\theta^2 T`$.

If the two zero-correlation laws of Theorem 2 are available, select them according to the sign of $`X_t^2-1`$, take $`W'`$ independent of B and $`X_0`$, and put

```math
                     Z_t=-B_t-\theta\int_0^t X_s\,ds .
```

Now $`\mathcal L_T(X,Z)=-(1+\theta)T`$; the Brownian contribution uses
$`E X_t B_t=2(1-e^{-t/2})`$.
Again $`K_T\le\theta^2T/2`$: replace X in the shift by left samples, apply the conditional Gaussian density formula given $`X_0`$ and the past (recover B successively), and use lower semicontinuity under refinement. This attains the upper coefficient in (8) in the limit.

Conversely, for equality take increasing T and strategies approaching A per unit time. The average expected integral of every nonnegative term subtracted in (8) tends to zero. Test the Y coordinates of (6) by any bounded Lipschitz function f of $`-l_1/\theta`$. In (2) the driving noise has zero expectation against the same predictable test. Hence

```math
 \frac1T E\int_0^T f(X_t)X_t c(P_t)\,dt \longrightarrow 0 .
```

Indeed replacing the test by $`f(X_t)`$ in the drift integral costs $`o(1)`$ after normalization by Cauchy–Schwarz and (8). Take a nonnegative nonzero f supported strictly inside $`(1,2)`$ and then one strictly inside $`(0,1)`$. In each case the convex average of $`P_t`$ weighted by $`f(X_t)X_t`$ has fixed positive normalizing factor per unit time. Its b tends to the required extremum by the first loss in (8). Any limit lies on that face with c zero. This proves Theorem 2.

### 3. Output tests that do not change the admissible histories

We prove the converse of (4). It suffices to bound average success for any fixed deterministic code. Random tapes may first be fixed. Put

```math
 \begin{split}
 J&=\log n,\quad N=\lceil J^{120}\rceil,\quad
 \tau=\log(M/d)-J/2,\qquad s=(nC-\tau)/\sqrt V,\\
 z_r&=(s+\sum_{i\le n-r}U_i)/\sqrt r,\qquad
 H_r=\sqrt{n/r}\,\varphi(z_r),\qquad h_*=\varphi(s/\sqrt n).
 \end{split}
```

Assume $`s/\sqrt n`$ is bounded. The subscript r always means slots remaining. Fix $`T>0`$; use
$`m=\lfloor\log(n/N)/T\rfloor`$
blocks with boundaries $`r_j=\lfloor n e^{-jT}\rfloor`$ for $`0\le j\le m`$, ending at $`N'=r_m\asymp_T N`$. A block beginning at b and ending at $`b'`$ records the output path O with increments

```math
                       (F(y_i), L(y_i))/\sqrt r                       \tag{9}
```

on each slot beginning with r remaining. Start at zero and interpolate linearly in time $`t=\log(b/r)`$, stretching the deterministic end to T by a factor $`1+O_T(1/b)`$. Write $`\nu_j`$ for its law under product Q on that block. These reference laws converge uniformly in the blocks to $`\mathcal W`$: the mesh vanishes, the increments are independent, centered and bounded by $`C_T/\sqrt b`$, and the cumulative covariances are $`t\,{\rm Id}+O_T(1/b)`$. For instance Taylor-expand characteristic functions for finite-dimensional convergence and use the fourth moment bound on differences, $`O_T(|t-t'|^2)`$, for tightness. They have a uniform exponential moment of a small positive multiple of $`\|O\|_\infty^2`$ by the bounded-increment maximal inequality.

For any sequence of tests f on these block paths, uniformly bounded by an arbitrary fixed constant, use the sum of block log likelihoods

```math
            a=\sum_{j<m}\left(f(O_j)-\log\int e^f\,d\nu_j\right).
```

We also use the single unbounded test $`f(O)=c_1\|O\|_\infty^2`$, with $`c_1>0`$ so small that the exponential moment just noted holds also for $`2c_1`$. Use $`a_i`$ for the log likelihood on the prefix of i outputs, formed by integrating out all remaining outputs under product Q before taking the logarithm.

There is **one** modified true experiment, independent of the chosen test, such that

```math
 \begin{split}
 \left|\sum_{i\in I}(P_iW-Q)\right|&\le C_1\sqrt{|I|J}
                    \quad\text{on every interval through }n-N',\\
 P_{\rm s}&\le E\Phi(z_{N'}-a/\sqrt{N'V})+o(J/\sqrt n).
 \end{split}                                                        \tag{10}
```

Here $`P_i`$ is the conditional input law given the past including the message, not revealing independent fresh draws in advance. The first statement is pathwise. The second concerns the original success, with expectation on the right under the modification. Errors are uniform for a fixed bound on bounded tests. We justify the interface with [U, §3].

Check at every slot for a public alarm if, on some interval I **inside one block** so far,

```math
              \left|\sum_{i\in I}(\delta_{y_i}-Q)\right|
                              >A_1\sqrt{|I|J}.
```

Under the public law of density $`e^a`$, the chance of any such alarm is at most $`n^{-K-3}`$, for an arbitrarily large fixed K and suitable $`A_1`$. Indeed the law factors by blocks; by Cauchy–Schwarz the probability of each interval deviation is at most a constant times the square root of its product-Q probability. This constant may depend on the test bound, but the choice of $`A_1`$ need not. Use a union bound. In the true experiment use also a hidden alarm, replacing Q in the sum by the true row, with threshold large enough for probability at most $`n^{-40}`$ on all intervals. Through the first alarm of either kind use the actual code, then fresh independent $`P_*`$ inputs. The interval bound of (10) follows by subtraction and allowing a bounded overshoot. For intervals across blocks, two partial blocks suffice besides full blocks with lengths in a geometric progression up to rounding, so the sum of square roots costs $`O_T(\sqrt{|I|})`$.

Except with probability $`O(n^{-30})`$ on the modification, all observed intervals satisfy the public bound with an enlarged constant: after the switch use concentration under Q. Thus $`\max_j\|O_j\|_\infty=O_T(\sqrt J)`$ by summation by parts. On these histories

```math
                         \max_i |a_i|=O_T(J^2).
```

For the nonnegative quadratic test, on an unfinished block the conditional integral of $`e^f`$ is at least one and at most $`C\exp(2c_1\|O_{\rm prefix}\|_\infty^2)`$ by the same maximal estimate on the unused slots. This also bounds the log likelihood on all histories by a polynomial in n. For bounded tests the assertions are immediate.

Apply [U, (9)–(13)] with $`N'`$ replacing N. Stop the public law at its first alarm or the deterministic end. Use [U, (10)] and product Q mixed equally for the suffix, with prior restricted to messages with no hidden alarm through now and
$`|\sqrt r z_r^{(j)}-a_i/\sqrt V|\le D_2\sqrt{rJ}`$.
The prefix density makes this one common reference. The threshold $`\tau+KJ{\bf1}_{\rm alarm}`$ costs at most $`n^{-1/2}(1+n^{-3})`$ by counting list entries. After a public alarm the modified continuation is iid; [U, (12)] needs only $`E_{Q^{\rm suffix}}e^{a-a_i}=1`$. Use [U, (13)] with [C, Lemma 2], costing $`O(\sqrt{J/n}\log N')`$ at the end and $`o(J/\sqrt n)`$ in all alarms. Choose K from that comparison before fixing the alarm constants. This proves (10) without assuming c constant.

### 4. Removing the large variance term before passing to a limit

Use the modified law. The following bounds from [C, §2] apply:

```math
 E[\sqrt{n/r}\,e^{-c' z_r^2}]\ll_{c'}1,\qquad
 E H_r=h_*+O(J^5/\sqrt r)\qquad(r\ge N').
```

We also record, for $`N'\le l\le r`$,

```math
 \left|E A_0(H_l-H_r)\right|\le C J^{1/2}(N')^{-1/8}
       \quad (|A_0|\le1,\ A_0\text{ known with r remaining}).          \tag{11}
```

Indeed [C, (7)] gives conditional drift
$`H_i(z_i^2-1)(P v-1)/(2i)`$
at remaining count i with expected absolute error $`O(i^{-3/2})`$; P here is the current input law and $`Pv=\sum P(x)v_x`$. On a dyadic band $`i\asymp h`$, group consecutive slots in lengths $`\lfloor h^{1/4}\rfloor`$, allowing one shorter group. Freeze the factors other than $`Pv-1`$ and i at the group start, also freezing $`1/i`$. Their expected variation is $`O(h^{-1-1/4})`$, by bounded steps and the exponential estimate above: over the group the change of z is at most $`C h^{-1/4}(1+|z_{\rm start}|)`$. At frozen values use the first line of (10) on $`Pv-1`$, a linear functional of $`PW-Q`$, gaining $`O(\sqrt J\,h^{-1/8})`$ per band including the final partial group. Sum geometrically. This proof works for factors $`H_i`$ times any fixed polynomial in $`z_i`$ divided by i. An additional factor equal to the path in (9) up to now costs at most $`O_T(\sqrt J)`$ in the bounds: group inside each block and note its change over one group is $`O_T(h^{-1/4})`$. There are boundedly many block boundaries per band. The exceptional histories obey polynomial bounds with ample room in $`n^{-30}`$.

For compact notation in a block, let y be the current last coordinate of O. Work with the potential $`H_r z_r y`$. Write $`z=z_r,\ H=H_r`$, and use $`\Delta`$ for one step. From Taylor expansion, with $`E_i`$ conditional before the slot,

```math
 \begin{split}
 \sqrt{nV}\,E_i\Delta\Phi(z)
    &=H\left[-\theta z E_P L/\sqrt r+(Pw)(z^2-1)/r\right],\\
 E_i\Delta(H z y)
    &=H\left[z E_P L/\sqrt r+
         \{(1-z^2)E_P[UL]-zy/2
                   + y(z^3-3z)(Pv-1)/2\}/r\right] .
 \end{split}                                                        \tag{12}
```

Here and in the next summation the formulas for changes omit errors summing in expected absolute value to $`o(1)`$. The first line is [C, (7)]. In the second, differentiation of $`z\varphi(z)`$ gives $`1-z^2`$ and $`z^3-3z`$ after division by $`\varphi`$; the variance-one drift is $`-Hz/(2r)`$. The cross term uses the actual increment $`L/\sqrt r`$, not a centered version. Errors before any division are bounded by $`C(1+|y|)\sqrt{n/r}\, e^{-c' z^2}r^{-3/2}`$. The last variance discrepancy in the second line sums to $`o(1)`$ in expectation by the grouping argument above, not by taking absolute values slotwise.

Taylor-expand (10) at its end, costing $`O_T(J^4/\sqrt{N'})`$ in units multiplied by $`\sqrt{nV}`$, using the high probability bounds and the Gaussian estimate. Multiply the second line of (12) by $`\theta`$ and add. The $`r^{-1/2}`$ terms cancel. For a block stretching from b to $`b'`$, define

```math
      D_j=\sum_{r=b'+1}^{b}
      \frac{b(P_i)(z_r^2-1)-\theta z_r y_r/2}{r}
                      -\theta z_{b'} y_{b'} .                       \tag{13}
```

Here $`i=n-r+1`$ and $`y_r`$ is the last observed coordinate on **this** block, with zero at its start and its full value at its end. The notation $`b(P_i)`$ is the linear formula in (1), also off $`\mathcal P`$. We get

```math
 \sqrt{nV}(P_{\rm s}-\Phi(s/\sqrt n))
 \le \sum_{j<m} E\,H_{r_{j+1}}
      \left[D_j-f(O_j)+\log\int e^f\,d\nu_j\right]+o(J).             \tag{14}
```

Move the weights in (13) forward to block ends and those of the log tests back from the final horizon to their block ends by (11). Factors are known at the earlier endpoint. They are $`O_T(J)`$ after truncating the score at $`C_T\sqrt J`$ and using the output bounds in §3. Thus (11) costs $`o(1)`$ over all blocks and harmonic sums. For truncation under either weight, the maximum absolute z in a block has weighted tails $`O_T(e^{-c_T B^2})`$ beyond B. At the start use the Gaussian estimate there and bounded martingale increments. For end weights, conditional on initial $`|z|=k`$ the second moment of $`\varphi(z_{\rm end})`$ is $`O_T(e^{-c_T k^2})`$, since ending below $`k/2`$ in absolute value requires a martingale displacement of order $`k\sqrt b`$. Apply Cauchy–Schwarz with the maximum event, which for $`k\le c'_T B`$ has conditional probability $`O_T(e^{-c_T B^2})`$. For larger k keep half the exponential in k. Average with factor $`\sqrt{n/b'}`$ by the start estimate. These bounds are uniform for each fixed test bound and for the quadratic test.

### 5. Limiting an average block

Suppose the left side of (14) divided by J is bounded below. Mix the blocks uniformly, weighting by $`H_{r_{j+1}}`$ and dividing by its mixture expectation $`h_*+o(1)`$. Call this law $`\mu_n`$, and the analogous law weighted at block starts $`\mu_n^0`$. In each block record the score path, O, and the integrated action path
$`\int_0^t P^{(n)}_s\,ds`$,
using the step function with values the conditional laws $`P_i`$ on the stretched slot intervals. The sum in (13) differs from its path integral by $`o(1)`$ in $`\mu_n`$ mean: each unscaled difference in z and O is at most $`C_T(1+|z|)/\sqrt b`$, and the time steps are $`1/r+O_T(1/b^2)`$. Use the maximum bounds after (14).

The quadratic test in (14) implies $`E_{\mu_n}\|O\|_\infty^2=O_T(1)`$. Indeed $`E_{\mu_n}D_j`$ is bounded above by a constant plus a constant times the square root of this moment by (13) and the score bounds. Hence $`E_{\mu_n}|D_j|`$ is bounded, and these variables are uniformly integrable: first truncate the maximum score using its Gaussian tails and Cauchy–Schwarz, then truncate O by its second moment.

The O laws under $`\mu_n`$ are tight. For each fixed $`B>0`$, use $`f=B{\bf1}_{A^c}`$ with A compact in path space having complement of probability at most $`e^{-B}`$ under all the reference laws. The normalizing terms in (14) are at most $`\log2`$. It follows that
$`\limsup_n\mu_n(O\notin A)\le C_T/B`$
with $`C_T`$ independent of B, since the modification does not change between tests. This gives tightness, enlarging A for finitely many earlier n if necessary. Under $`\mu_n^0`$ both the start and maximum score are tight as well. On compact score ranges the ratio between weights at the two ends and its inverse are bounded. Thus O is tight under $`\mu_n^0`$.

Under the start weight, conditional on the start, the score innovations $`U_i/\sqrt r`$ and the F part of (9) are bounded centered increments. In the continuous interpolation their partial sums are tight by the fourth moment argument after (9). The normalized score has update

```math
       z_{r-1}=z_r+U_i/\sqrt r+z_r/(2r)
                                  +O((1+|z_r|)r^{-3/2}).
```

This gives joint tightness with z, and the integrated actions are uniformly Lipschitz. Take a subsequential weak limit under $`\mu_n^0`$. The initial score tends to $`\gamma`$ by [C, §2, after (6)]: almost all blocks have starting count $`b=o(n)`$, and $`J^5/\sqrt b=o(1)`$. The limiting integrated action has a predictable derivative $`P_t`$ valued in $`\mathcal P`$ almost everywhere. Indeed take backward difference quotients, using any fixed member on the exceptional set. The average discrepancy from $`P_t W=Q`$ vanishes on every interval by the first line of (10) and summation by parts with the time weights $`1/r`$. All assertions here hold for the joint limiting filtration generated by the recorded paths up to the present.

In that filtration the two innovation sums tend to Brownian motions $`B^0,Y`$ with cross rate $`c(P_t)`$. To see this, the martingale identities for each sum and each product minus conditional covariance sums pass against bounded continuous functions of finitely many past values. Round evaluation times down to the preceding grid point for each block, use the fourth moment bounds to pass products, and extend the tests by a monotone class argument. The conditional covariance rates are the linear functions of P given by $`Pv,\ E_P[FF^{\mathsf t}],\ c(P)`$, hence their integrals pass by the integrated action paths. At the limit the first two rates are one and the identity. The martingale bracket characterization gives the assertion. The extra scalar output path Z is adapted, with no need to identify its increments. The limit under the start weight thus satisfies

```math
                    dX=X\,dt/2+dB^0,\qquad O=(Y,Z).
```

Passing from $`\mu_n^0`$ to $`\mu_n`$ weights this limit by

```math
             h_T=e^{T/2}\varphi(X_T)/\varphi(X_0).                  \tag{15}
```

Indeed this follows by continuity on bounded score ranges and tightness at both ends under both measures. The process $`h_t`$ is a martingale of conditional initial mean one by Gaussian convolution; its differential under the start law is $`-h_t X_t\,dB^0_t`$. Under the weighted law $`B=B^0+\int X_t\,dt`$ and $`W'=Y+\int c(P_t)X_t\,dt`$ are Brownian with the same cross rate, by the product rule and localization, followed by the bracket characterization. Thus we have (2). Conversely every experiment (2) has this representation by a change of measure: the reciprocal of (15) at t is a martingale under (2), by the conditional normal transition with variance $`1-e^{-t}<1`$; the reverse product rule gives the start law. This reverse representation will be useful in construction.

Thus $`E_{\mu_n}D_j\to R_T`$ by uniform integrability and path convergence: b is linear and the integrated actions have bounded variation. Apply (14) for each bounded continuous f and take the supremum in the entropy formula, so $`K_T`$ must be finite. Along a subsequence realizing the upper limit with this further extraction, $`m/J\to1/T`$ gives

```math
 \limsup\frac{\sqrt{nV}(P_{\rm s}-\Phi(s/\sqrt n))}
                     {J\varphi(s/\sqrt n)}
       \le (R_T-K_T)/T\le V(T)/T .
```

Infimize over T and Taylor-expand at (4) plus any fixed positive multiple of J. Larger codes can be restricted to their best messages. This proves the uniform upper bound.

### 6. What must be replayed

Given (2) of finite cost, construct finite experiments of [C, §1] of duration $`1+T`$ with reward and price satisfying, for any $`\epsilon>0`$,

```math
                   \mathcal R\ge R_T-\epsilon,\qquad
                   \mathcal K\le K_T+C_0+\epsilon .                  \tag{16}
```

Recall the bridge form of a cell in [C]. With length h, let $`a=e^{-h/2},\ \eta=\sqrt{1-e^{-h}}`$. Given its chosen P and G-supported drift d, and writing
$`f=c(P),\ g=E_P[UG],\ C_1=(f,g)`$,
the transition with starting score X and normalized output O is

```math
        X'=aX+\eta Z_0,\qquad
        O=\eta(d-C_1 X)+a C_1 Z_0+A_0,                               \tag{17}
```

where $`Z_0`$ is fresh standard normal and $`A_0`$ independent centered normal with covariance $`{\rm Id}-C_1 C_1^{\mathsf t}`$. The first G coordinate is designated 1. The price observes all O's **and** the initial score against independent standard normals. At each fine cell its reward is exactly

```math
 \eta^2 E[(Pw)(X^2-1)-\theta X d_1]
       =\eta^2 E[b(P)(X^2-1)]-\theta(\eta/a) E[X' O_1].             \tag{18}
```

In fact $`E[X'O_1\mid X,\text{decision}]=a\eta(Xd_1-g_1 X^2+g_1)`$. Different starting histories can be used through the grid.

We may use finitely many independent private coins at finite decision times in [C, Theorem 1], for bounded continuous decisions and uniformly interior P. For clarity, sample fresh coins at every node requiring them in that random-tree proof, independently on distinct branches. The martingale estimates hold after revealing the current coins; one can average the conditional drift estimates over them. In [C, §3] the finite-cell convergence argument includes these coins as extra independent inputs. In computing the density in [C, (12)], integrate over the new coin before drawing the posterior input, retaining the coin for later decisions. This is iterated integration over the original coin laws with the indicated likelihood factors, not a claim of independence after conditioning on outputs. The uniform majorant [C, (13)] is unchanged, so convergence follows by bounded truncation and dominated convergence. The second-moment and subtree arguments in [C, §4] use only mixtures of the same predictive densities and independent subtrees after a coin-free preamble. Thus the same bound holds with the coins not included in the price or disclosed to the decoder; the eventual trees are fixed.

**Aggregation.** For a path D on log time and an interval $`[s,s+h]`$ write

```math
             \mathcal I_{s,h}(D)=
             \eta^{-1}\int_s^{s+h} e^{-(u-s)/2}\,dD_u .              \tag{19}
```

This is a continuous path functional by integration by parts even for Z. For Brownian D it has standard normal law. For any adapted scalar D with square-integrable supremum,

```math
 \frac\eta a E[X_{s+h}\mathcal I_{s,h}(D)]
  = E[X_{s+h}D_{s+h}]-E[X_s D_s]
                       +\tfrac12\int_s^{s+h} E[X_u D_u]\,du .        \tag{20}
```

Use the conditional mean of X at the terminal time inside the integration by parts formula. The expression on the left adds over subintervals, using the corresponding weights. In discrete (17), the same additivity holds when the normalized O's for fine steps l in this interval are combined with deterministic weights

```math
                \omega_l=e^{-(s_l-s)/2}\eta_l/\eta,\qquad
                \sum_l\omega_l^2=1 ,                                \tag{21}
```

where $`s_l`$ are the step starts. Indeed the future conditional mean of X is always its present value times the corresponding exponential. The first term on the right side of (18) also adds exactly to its coarser version when P is constant over that interval, by the conditional mean of $`X_t^2-1`$.

**One-cell delay.** Subdivide T into K equal coarse cells of size h. Retain the scalar numbers $`z_j=\mathcal I_{(j-1)h,h}(Z)`$, revealing each only at its cell end. Instead of recording that cell's z, in cell $`j+1`$ target the scalar output

```math
            \sqrt{1-\rho^2}\,z_j+\rho\,\xi_{j+1},\qquad 0<\rho<1,     \tag{22}
```

where the $`\xi`$'s are independent standard normals independent of the entire experiment. Use an independent standard normal in the first cell. The last z is unused. The joint price of the full Y path and these K outputs against Wiener times independent normal references is at most $`K_T`$, by data processing, since the operation applied to the reference laws gives exactly those references. In the sum of the last terms in (18) at this coarse scale, without $`-\theta`$, the expected result is

```math
                \sqrt{1-\rho^2}\,a\,\mathcal L_{T-h}(X,Z).
```

This follows from (20) and one further conditional mean step. Thus take h sufficiently small and $`\rho`$ sufficiently small to recover this part of the reward up to arbitrarily small error. Here the expected endpoint products are continuous by square-integrable maxima. Neither h nor $`\rho`$ will tend to zero in the subsequent finer constructions.

We may next clip the targets $`z_j`$ at a fixed large absolute bound before (22). The reward changes arbitrarily little by Cauchy–Schwarz and the price converges to its previous value. Indeed condition on Y and use the Gaussian convolutions with fixed positive variance in (22). The conditional Lebesgue densities are uniformly bounded, converge pointwise for almost every Y, and the positive log density against the normal reference is at most a constant plus half the squared output norm. Those squared norms are uniformly integrable by the square-integrable targets and coupling. The negative entropy integrand is bounded by $`1/e`$ against the probability reference. This proves convergence by truncation.

### 7. Reducing the hidden strategy to a finite transcript

In this section the restarted experiment does not include the extra initial unit yet. Its starting score has standard normal law. We now obtain a finite action grid refining the coarse grid, and decisions as follows:

* P on each action cell is constant, uniformly positive on all inputs. The clipped number to be used in (22) is chosen at the preceding coarse cell end.
* These choices are bounded continuous functions of private randomizers, the preceding normalized F observations on action cells, and observations of the scores at action grid points through the present, each with **independent positive Gaussian noise** added. The exact score is still available for a separate correction in §8.
* The score and F transitions are (17) restricted to those coordinates. The joint relative entropy of the F observations and the K delayed outputs (22) against independent standard normals is at most $`K_T`$ plus arbitrarily small error. In (18) the b term summed on the action grid and the last term summed on the coarse grid with (22) give $`R_T`$ up to arbitrarily small error.

To prove this, return to the start law before (15), writing

```math
    dX=X\,dt/2+dB^0,\qquad
    dB^0=c(P_t)\cdot dY+\sqrt{1-|c(P_t)|^2}\,dB' .
```

Here $`(Y,B')`$ is a standard Brownian vector in the filtration. To obtain $`B'`$, subtract the projection and divide by the remaining volatility on the set where it is nonzero, using an additional independent Brownian driver elsewhere. The identity-bracket characterization applies. Keep the original clipped targets on this space; they are known at the end of their respective coarse cells. In particular they need not be functions of Y alone.

Approximate P in $`L^1(dt\,d\Pr)`$ on the start space by predictable actions constant on the cells of a deterministic refining grid, with values known at the left ends. This follows from the generating predictable rectangles and projection onto the closed convex set $`\mathcal P`$. Include all coarse boundaries and mix in a vanishing positive fraction of $`P_*`$. Construct the new score with the same $`Y,B'`$ and starting score, using the new actions. The scores converge uniformly in probability by the martingale isometry and maximal inequality. The terminal weights (15) converge in probability and in $`L^1`$, since for $`0<p<1`$

```math
                    E h_T^{1+p}\le e^{pT/2} E e^{p X_0^2/2}.
```

Indeed the bound $`h_T^p\le e^{pT/2} e^{p X_0^2/2}`$ may be integrated against the tilt. Each tilted X still has the same stationary process law. Thus the b integral and the endpoint products with the bounded targets converge under the new tilts by truncation. For a constant action on a cell the integral term is exactly the b term in (18).

The joint entropy of the full Y and (22) converges as well. Under the common start law Y is standard Wiener, while conditional on the entire original transcript the added Gaussian kernels in (22) have bounded means and fixed positive variances, independent of the tilt. Thus the joint density against Wiener times standard normal measure is obtained by conditioning the tilted kernel on Y. The densities converge in $`L^1`$ by the tilt convergence, and have bounded $`1+p`$ moments for some $`p>0`$ by Jensen: ratios of the kernels to the normal reference are uniformly bounded for the clipped targets and fixed $`\rho<1`$, with the first cell standard. This proves entropy convergence.

Fix a sufficiently good finite action grid. Under the start law, reproduce the decisions and targets by their conditional laws given the initial score, past decisions and targets, and the preceding grid values (19) of $`Y,B'`$, using fresh independent uniforms. At each grid point the new decision can be drawn jointly with any target due there. This preserves the joint grid law: after each draw the next two drivers' normalized increments are independent standard normals independent of what is already known. The score update is

```math
          X'=(X+\eta Z_0)/a,\qquad
          Z_0=c(P)\cdot\mathcal I(Y)
                      +\sqrt{1-|c(P)|^2}\,\mathcal I(B').
```

Thus the endpoint tilt uses only the grid. Under that tilt the score and normalized Y increments have exactly the F part of (17), by completing the square. The remaining Y bridges are unnecessary; projecting to grid observations cannot increase entropy.

One may use bounded continuous decision and clipped-target functions. In fact under the start law each new decision can be written directly as a measurable function of the initial score, preceding drivers' grid increments and private uniform variables through that time. Approximate those functions in probability in these arguments by continuous ones, by regularity, projecting to the compact convex action sets with the same positive lower bound and to the clipping interval. Use the same independent inputs. The argument for convergence of the tilt, reward and entropy still applies, now also using convergence of the Gaussian kernels with their bounded means. Since the actions are uniformly positive, the coefficient of $`\mathcal I(B')`$ is bounded below by a positive constant. Consequently these continuous functions can be expressed using the preceding score positions and F increments in place of the two drivers, by recursive inversion. Finally add independent $`N(0,\sigma^2)`$ errors to the score readings in these functions, including at time zero. The same coupling argument on the fixed grid applies as $`\sigma\downarrow0`$; take $`\sigma>0`$ fixed. This proves the three assertions. The noise here is only for a finite number of score readings, not a perturbation of the path in (2).

### 8. Releasing the targets without exposing the true score

We implement this transcript in [C]. First prepend one unit of log time with $`P_*`$ and drift zero in (17). Denote by D the initial score and all the output coordinates of this unit; call the new score $`X_0`$ for the restarted experiment. It has marginal law $`\gamma`$ and conditional law given D Gaussian of variance

```math
            p_0=(1-e^{-1})(1-|E_{P_*}[U\,(F,G)]|^2)/
                         (1-(1-e^{-1})|E_{P_*}[U\,(F,G)]|^2)>0 .
```

Indeed given the initial score the output covariance is $`{\rm Id}-(1-e^{-1}) C_1 C_1^{\mathsf t}`$, the cross covariance with the next score $`a\eta C_1`$, by (17). The joint entropy of $`(D,X_0)`$ against independent standard normals is $`C_0`$: for example condition first on the initial score and use the determinant $`(1-e^{-1})(1-|C_1|^2)`$ of the joint conditional covariance of the next score and outputs; the unconditional individual variances are all one. This unit has zero reward. For the restarted decisions of §7 use the new score with the stated noise and ignore D. D will only enter the correction below.

Refine each action cell into fine cells with maximum length tending to zero. At the action grid keep the same P and target decisions, aggregating F by (21). Release on the G coordinates as described next. Under (17) the F and score process does not depend on G drift. On each action cell the fine F values reduced by (21) and the final score have exactly the intended action-cell transition. The remaining orthogonal combinations of those F values are independent standard normals independent of the reduced transcript. One proof is to use the base score transition before the tilt, with constant action on this cell: all normalized pairs of noises are independent, with cross covariance f, and the endpoint uses only the combinations (21). The cell tilt depends only on current and final scores. This argument applies conditionally at the cell start. The policy of §7 does not use the remaining F coordinates.

**The ideal release.** For each coarse cell use the weights (21) on its fine cells. On the first G coordinate put the desired delayed output (22) along that unit vector of weights, filling the orthogonal directions with independent standard normals. In the first coarse cell use only standard normals. All other G coordinates are independent standard normals. Use independent fresh Gaussian randomizers for this ideal release, not used in the earlier transcript. The joint entropy of D and the fine F and ideal G observations against independent standard normals is at most

```math
                         C_0+K_T+\text{small error}.                 \tag{23}
```

Indeed to the actual and reference laws of $`(D,X_0)`$ attach the same restarted kernel of F and ideal G given $`X_0`$, and forget $`X_0`$. Under the reference D is independent of the restarted observations with their correct marginal, since the starting score has marginal $`\gamma`$ in both laws. Data processing followed by the chain rule and §7 gives (23). The additional orthogonal observations carry no cost.

In each coarse cell with a delayed target z the desired conditional law on the fine first coordinates is normal with mean $`\sqrt{1-\rho^2}\,z\,\omega`$ and covariance
$`{\rm Id}-(1-\rho^2)\omega\omega^{\mathsf t}`$.
Call the successive conditional means given previous fine G observations in this cell $`\mu_l`$, padded with zeros on all other G coordinates. At each step these are continuous functions of the known target and the past G outputs, linear in those variables. The successive conditional covariance matrices satisfy

```math
                 \rho^2{\rm Id}\le D_l\le{\rm Id},
                 \qquad \|D_l-{\rm Id}\|\le C_\rho\omega_l^2 .
```

This follows by the Schur complement: the scalar decrement is
$`(1-\rho^2)\omega_l^2/(1-(1-\rho^2)\sum_{i<l}\omega_i^2)`$.
In the first cell use zero mean and identity covariance.

**An actual release with nearly the same price.** Before each fine cell consider the record consisting of D, previous fine F and G observations, all noisy score readings through now and the private decision randomizers used so far. The independent noises in the readings are **not** themselves included. We maintain a Gaussian conditional law of the current score with mean m and variance p given this record. Start with the conditional law above. Incorporate each noisy reading u by the usual update

```math
       m\gets m+p(u-m)/(p+\sigma^2),\qquad
       p\gets p\sigma^2/(p+\sigma^2).
```

The next f and g are known. In the notation of (17) on the fine cell set

```math
                         d_G=g X-g(X-m)/p+\mu_l/\eta .               \tag{24}
```

This uses the exact current score X at the encoder. The F drift stays zero.

Given the record, the fresh G output under (24) is normal with mean $`\mu_l`$, covariance

```math
                      D'_l={\rm Id}+\eta^2(1/p-1)gg^{\mathsf t},     \tag{25}
```

and independent of the fresh F output and of the ending score. In fact the centered G part is
$`-\eta g(X-m)/p + a g Z_0 + A_{0,G}`$.
Its covariance with the ending score is $`-a\eta g+a\eta g=0`$; with F it is $`\eta^2g f^{\mathsf t}+(a^2-1)g f^{\mathsf t}=0`$, proving the claim by Gaussianity. For the F update the innovation is $`O_F+\eta f m`$, its covariance is
$`D_F={\rm Id}-\eta^2(1-p)ff^{\mathsf t}`$,
and its covariance with the new score is $`a\eta(1-p)f`$. Thus

```math
 \begin{split}
 m'&=a m +a\eta(1-p) f^{\mathsf t}D_F^{-1}(O_F+\eta f m),\\
 p'&=a^2p+\eta^2-
          a^2\eta^2(1-p)^2 f^{\mathsf t}D_F^{-1} f .
 \end{split}                                                        \tag{26}
```

For $`0<p\le1`$, $`p\le p'\le1`$; for the lower bound subtract p and use
$`(1-p)|f|^2\le1`$.
Only finitely many noisy readings intervene. Hence p stays uniformly positive independently of the refinement. Equations (24)–(26) prove the asserted filter by induction even with all preceding G outputs in the record. The noisy readings in it use only their values; to implement the policy the encoder generates their noises privately.

In particular the joint law of D, all declared noisy readings, decision randomizers and F observations is unchanged from the construction of (23). Call these variables the transcript. Given this transcript the successive actual G kernels have means $`\mu_l`$ and covariances (25). To see why conditioning on the later transcript does not change them, factor the joint law in time order. By the independence just proved, and by (26), the conditional laws of future transcript variables use no past G data; the decisions of §7 use none either. Thus one can move the transcript factors to the front. This assertion would not follow for a transcript containing the exact past scores.

Given the transcript, the chain rule bounds the relative entropy from the actual G law to its ideal law by

```math
        C\sum_l(\eta_l^2+\omega_l^2)^2=o(1).                         \tag{27}
```

The means as functions of previous observations are identical, and the covariance bound uses the second-order Gaussian entropy formula near identity. The constant may depend on the fixed grids, $`\rho,\sigma`$; in a fixed coarse cell $`\omega_l^2\le C_h\eta_l^2`$. This estimate also holds on projecting to D and all the output coordinates.

We check that (27) is sufficient for the entropy against the independent reference of (23), despite the increasing dimension. The marginal on D and fine F is unchanged. Given this marginal the ideal G density against its independent reference is a mixture of ratios for (22) in the K designated directions only, with all targets bounded. Its absolute log is bounded by $`C(1+|y|^2)`$, with y the K combined G coordinates, by upper and lower bounds on the Gaussian densities of (22). These coordinates have uniformly bounded fourth moments under both releases. Indeed, given the transcript, the triangular map subtracting $`\mu_l`$ from each G value has a fixed linear part and the same affine term for both laws. The ideal covariance in the original coordinates has norm at most one; its innovation covariance is at least $`\rho^2{\rm Id}`$. Thus the inverse linear map has norm at most $`1/\rho`$. The actual innovations have uniformly bounded covariance, and the means in original coordinates coincide. This proves the moment claim. By (27), Pinsker and truncation, the expectation of that log ratio changes by $`o(1)`$. The entropy chain rule therefore gives (23) also for the actual release, with an added $`o(1)`$.

For the reward use (18) and its exact aggregation (21). The b part is unchanged. On the other term we need only the combined G value paired with the score at the end of each coarse cell. Given the transcript **through that end**, the ending score has its filtered law independent of G, by (26), and the G means equal the ideal means. Under ideal release, conditional on the same transcript through that end, G is generated independently of the ending score with those means. The cross expectations therefore agree exactly. This argument does not condition the score on future readings. Hence §7 gives the asserted reward bound.

For any fixed sufficiently fine grid the actions in (24) are continuous and of at most linear growth in all preceding observations, private coins and scores. This follows from (26), the positive lower bound on p and the bounded decisions of §7. Truncate the drift radially at a large bound. Reward and price converge to the untruncated ones: couple the Gaussian noises, using the fixed-grid moment bounds from linear growth. For the price condition on all scores and private randomizers. The scores have the same law independently of the randomizers since (17) has action-independent score transitions. Conditional output densities are products of translated Gaussian densities with covariance $`{\rm Id}-C_1 C_1^{\mathsf t}`$ uniformly positive definite at the fixed grid, evaluated successively at past observations. Thus the densities relative to Lebesgue measure are uniformly bounded and converge pointwise, also after integrating out the hidden variables given the initial score. The positive log against the normal reference is bounded by a constant plus half the sum of squared output norms; use uniform fourth moments and the bounded negative entropy integrand as in §6.

This proves (16). Choices are made successively: delay grid and attenuation, clipping, action grid with interior and continuous decisions, reading noise, fine release grid, and drift truncation. All are fixed before the coding blocklength increases.

By [C, Theorem 1] with the coin observation after (18), the lower coefficient beyond $`1/2`$ is at least
$`(V(T)-C_0)/(T+1)`$
for every T. Strictly, take a policy within arbitrary tolerance of $`V(T)`$, use (16), and then remove the tolerance. Let T increase to obtain (4) by §5. Conversely the same two inequalities imply $`V(T)\le (T+1)\Gamma+C_0`$. Together with (8) and subadditivity this gives the finite-horizon assertion in (5).
