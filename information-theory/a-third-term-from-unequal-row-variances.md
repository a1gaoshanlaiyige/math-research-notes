# A third term from unequal row variances
## Even a unique capacity-achieving input need not prevent a logarithmic feedback gain

*Research draft. Fixed finite discrete memoryless channel, no input constraint, fixed blocklength, noiseless feedback of past outputs. Uses the posterior estimate in [R], the implementation theorem in [C] and, only for equal variances, the result in [H]. No external review or priority claim.*

> **导读**　如果达到容量的输入分布只有一个，反馈不能在正态近似的前两项占便宜。到了第三项，情况不同。关键是每个输入字母给出的信息量方差是否相同。只要它们不全相等，在本文的一类信道上，反馈就能让消息数多出一个真正的多项式因子。连只有两行两列、第一行完全确定的例子也可以算出这个幂。
>
> 证明中，译码端从已有的输出递推一个分数预测值。逆定理把真分数与预测值的平方差写进检验；正定理则反过来设计输入，让预测误差真的服从合适的高斯律。难点在于同时改变方差和偏度时，输出噪声与分数噪声的相关性也跟着改变。这里用一个保持高斯测度的流做两阶校正，把由此泄露的额外信息压到可忽略。

### 1. Statement and example

Use natural logarithms. Write $`W_x`$ for the rows of the channel. Suppose **all inputs are available**: there is a capacity-achieving input distribution $`P_*`$ positive on every input. Remove impossible outputs. Write $`Q=P_*W>0`$, let C be capacity and put

```math
 I(x,y)=\log(W_x(y)/Q(y)),\qquad
 \mathcal P=\{P\text{ an input law}:PW=Q\}.
```

Use positive transitions only. Under each row $`E_x I=C`$ by the directional derivatives at $`P_*`$; mutual information is $`C-D(PW\Vert Q)`$ for any input law P, so $`\mathcal P`$ is exactly the set of capacity achievers. Assume

```math
 \sum_xP(x)E_x(I-C)^2=V>0\quad(P\in\mathcal P).
```

Set

```math
 U=(I-C)/\sqrt V,\qquad v_x=E_x U^2,\qquad
 w_x=\sqrt V\, E_x U^3/6 .
```

Require nonsingularity: some column contains two distinct positive entries.

In the centered functions in $`L^2(Q)`$, let F be a vector of orthonormal basis functions of the space with **zero mean in each row**. Denote its orthogonal complement within the centered functions by $`\mathcal G`$. Write $`E_P`$ for the joint experiment with law $`P(x)W_x(y)`$. The one further assumption is

```math
 E_P[U F(Y)]=c_0\quad(P\in\mathcal P),\qquad u=|c_0|^2.             \tag{1}
```

This holds if the capacity achiever is unique, or if W has full column rank. Empty vectors count as zero. We have $`u<1`$: at $`P_*`$, equality would force U to be determined by the output, contrary to nonsingularity.

There is a unique $`\lambda\in\mathcal G`$ with

```math
 E_x\lambda(Y)=v_x-1,\qquad
 \theta=\tfrac12\sqrt V\,\|\lambda\|_{L^2(Q)} .
```

Indeed a signed input vector annihilating W has sum zero and one can perturb $`P_*`$ in both signs along it. Hence it annihilates $`v-1`$. Any solution is centered by averaging at $`P_*`$, and we can project out F. Let

```math
 b(P)=Pw-\tfrac12\sqrt V\,E_P[U\lambda(Y)],\qquad
 \beta=2\varphi(1)\big(\max_{\mathcal P} b-\min_{\mathcal P} b\big),
```

where $`\varphi,\Phi`$ are the standard normal density and distribution function. Define

```math
 \begin{split}
 G(\theta,u)&=\max_{0\le q\le1}
  \left\{\theta\sqrt{q-u q^2}+(\theta^2-u)q/2\right\}\\
 &=
 \begin{cases}
 \theta^2/(2u),&u>0,\ \theta\sqrt{1-u}\le u,\\
 \theta\sqrt{1-u}+(\theta^2-u)/2,&\text{otherwise}.
 \end{cases}                                                      \tag{2}
 \end{split}
```

The maximizer for $`\theta>0`$ is $`q=\min(1,\theta^2/(u(\theta^2+u)))`$, using 1 for $`u=0`$; this follows by differentiation.

**Theorem 1.** For either average or maximal error at most $`\varepsilon`$, let $`M^*`$ be the largest number of equiprobable messages one can send in n slots when the decoder lists at most d messages. Under the hypotheses above,

```math
 \log(M^*/d)= nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
       +\left(\tfrac12+\beta+G(\theta,u)\right)\log n+o(\log n).     \tag{3}
```

This is uniform in positive integers d and in errors in any compact subinterval of $`(0,1)`$. Fixed encoding trees suffice; randomization does not improve the upper bound.

[Wagner, Shende and Altuğ, Theorem 3](https://arxiv.org/pdf/1908.11428#page=6) address the second order for simple-dispersion channels. Without feedback, for ordinary decoding at fixed average error, the coefficient here would be $`1/2`$, with bounded remainder: see [Tomamichel and Tan, Theorem 1 and its discussion](https://arxiv.org/pdf/1212.3689#page=4); the reverse conditional variance at $`P_*`$ is positive by nonsingularity. For feedback and $`\theta=0`$, all rows have variance V and (3) is also the fixed-projection case of [H, *The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md). For that case we invoke [H], Theorem 1 and the equality case following (6). Below assume $`\theta>0`$. The proof for this case uses no conclusion about a feedback coefficient.

**Example.** Take rows $`(1,0),(1/2,1/2)`$. The unique maximizing input is $`(3/5,2/5)`$, giving $`Q=(4/5,1/5)`$, since the two divergences are $`\log(5/4)`$ and W is invertible. The row variances are 0 and $`(\log 2)^2`$. Thus

```math
 V=\tfrac25(\log 2)^2,\quad \lambda=(-1,4),\quad
 \theta=\sqrt V,\quad u=\beta=0 .
```

The full coefficient in (3) is $`(1+\sqrt V)^2/2`$, strictly greater than one. No choice between two different maximizing distributions is involved.

Here is the plan. Changing the next row gives a variance term of order $`1/\sqrt r`$ in local score units when r slots remain. It can have either sign. We use the observable $`\lambda`$ twice: to set a price based on past outputs and to update the predicted score. A quadratic potential cancels the entire large term. Over logarithmic time what remains is (2) and a skewness reward corrected by the correlation with $`\lambda`$. For the construction we want a prescribed fraction q of the score variance explained by past outputs under a bridge law. We arrange it in a finite Gaussian experiment, accounting for the price of the whole observed history. We then repeat a fixed experiment at many scales and bound list competition.

### 2. Regular histories and smoothing

Let

```math
 J=\log n,\quad N=\lceil J^{120}\rceil,\quad
 Z_i=\sum_{j\le i} I(x_j,y_j),\quad
 R_i=s+\sum_{j\le i} U(x_j,y_j),\quad s=(nC-\tau)/\sqrt V .
```

Thus $`\sqrt V R_n=Z_n-\tau`$. Write

```math
 z_r=R_{n-r}/\sqrt r,\qquad H_r=\sqrt{n/r}\,\varphi(z_r).
```

Subscripts r on z and H count **remaining** slots. We use bounded $`s/\sqrt n`$. At a step let P be the conditional law of the input before seeing the new output; a specified row corresponds to a point mass. The initial information may include the true message. Require for now that, pathwise, on every consecutive interval A of the steps in use,

```math
                 \left|\sum_{i\in A}(P_i W-Q)\right|
                        \le C_1\sqrt{|A|J}.                         \tag{4}
```

All fixed constants may depend on the channel and on fixed policies or bounds, not on n. In particular the conditional variances $`P_i v`$ have discrepancies from one satisfying (4), up to a constant.

**Lemma 2.** On any l such steps, also conditionally on the history at their start, the sum of U has masses on intervals of length b at most
$`C_2(b+J^5)/\sqrt l`$, and its Kolmogorov distance to $`N(0,l)`$ is $`O(J^5/\sqrt l)`$.

**Proof.** Put $`t_0=J^{10}`$; use the supremum D of 1 and all interval mass ratios to $`(b+\sqrt{t_0})/\sqrt l`$ for lengths up to n, all the indicated histories and processes with the fixed bound. This is finite. Smooth the distribution function at an arbitrary threshold by an independent normal of variance $`t_0`$. Compare to the smoothed normal by telescoping
$`f(t,x)=\Phi(x/\sqrt t)`$, with x the signed distance to the threshold and t decreasing from $`l+t_0`$ to $`t_0`$. The one-step conditional change is

```math
 (P_i v-1)f_{xx}/2+O(t^{-3/2}e^{-c x^2/t}).
```

This follows by Taylor expansion, using $`f_t=f_{xx}/2`$, bounded centered increments and the Gaussian derivative bounds. Here and below t and x in one-step formulas are before the step. The average of the exponential is $`O(D\sqrt{t/l})`$: for $`t\ge l/2`$ use the supremum, otherwise sum intervals of length $`\sqrt t`$ after at least $`l/2`$ steps.

For $`t\asymp T`$ on a dyadic band, sum the displayed main term by parts, restarting the partial sums of $`P_i v-1`$ on each band. These sums are bounded by $`O(\sqrt{TJ})`$. The end value of $`f_{xx}`$ costs $`O(T^{-1}e^{-cx^2/T})`$; the conditional mean change of $`f_{xx}`$ costs $`O(T^{-2}e^{-cx^2/T})`$ by centering. The multiplying partial sum through the current variance is known before the step, so this last bound is applicable. Each band therefore costs $`O(D\sqrt J/\sqrt l)`$, and total smoothed error is $`O(D J^{3/2}/\sqrt l)`$. An interval enlarged by $`\sqrt{t_0}`$ on both sides retains at least a fixed fraction of the original mass after smoothing. Applying the error bound at its endpoints gives
$`D\le C_2+C_2 D J^{3/2}/\sqrt{t_0}`$ for an absolute-in-n constant. This bounds D. The error of removing the smoothing is now $`O(J^5/\sqrt l)`$ by integrating interval bounds over the shift, for either law. This proves the lemma. $`\square`$

In particular, for $`N\le r\le n`$,

```math
 E\left[\sqrt{n/r}\,e^{-c z_r^2}\right]=O_c(1),\quad
 E H_r=\varphi(s/\sqrt n)+O(J^5/\sqrt r).                           \tag{5}
```

To see the second assertion for $`r\le n/2`$, use the Kolmogorov bound on $`n-r`$ steps and bounded variation of the test; Gaussian convolution gives the answer. For $`r>n/2`$ one may use a direct Taylor telescoping with $`H`$: the variance discrepancy term is handled by the same summation by parts as in Lemma 2, giving $`O(\sqrt{J/n})`$ in this range. In fact we need the second assertion only for $`r\le n/2`$. For any continuous function h of polynomial growth,

```math
 \sum_{r=N+1}^n E[H_r h(z_r)]/r
 =J\varphi(s/\sqrt n)\int h\,d\gamma+o(J),                          \tag{6}
```

where $`\gamma`$ is standard normal law. Indeed first take a smooth compactly supported h. For $`r/n\to0`$, multiplying the normal proxy density by $`H_r`$ gives the factor $`\varphi(s/\sqrt n)`$ times a normal distribution of mean $`\sqrt r\,s/n`$ and variance $`1-r/n`$; the replacement error is $`O_h(J^5/\sqrt r)`$. Earlier terms $`r\ge\alpha n`$ cost $`O_\alpha(1)`$, and cutoffs can be removed uniformly by the first bound in (5).

### 3. The test and a legitimate change after a public alarm

Use an orthonormal basis of the centered output functions, written $`D=(F,G_1,\ldots,G_k)`$, with the G's spanning $`\mathcal G`$ and $`G_1=L=\lambda/\|\lambda\|_2`$. Let e denote the coordinate unit vector of $`G_1`$ in the G space. Use q maximizing (2) and define

```math
 \rho=\sqrt{q-uq^2}>0,\quad \delta=\theta/\rho,\quad
 B=(c_0,\theta e),\quad T=(q c_0,-\rho e),\quad
 \kappa=\tfrac12-T\cdot B\ge\tfrac12.                               \tag{7}
```

For the inequality, if $`q<1`$ then $`qu=\rho\theta`$; if $`q=1`$ use (2). Write $`B_y=B\cdot D(y),\ T_y=T\cdot D(y)`$.

Set $`\tau=\log(M/d)-J/2`$. On the first $`n-N`$ slots define a predictor m and log test a starting from zero. At the slot with r remaining update by

```math
 \begin{split}
 m'&=(1-\kappa/r)m+T_y/\sqrt r,\\
 a'&=a-m B_y/\sqrt r-\log E_Q\exp(-m B_Y/\sqrt r).
 \end{split}                                                        \tag{8}
```

Both are functions of the outputs alone. Thus a is the log density of a public law against the product Q. Notation such as $`a_{\rm end}`$ refers to time $`n-N`$.

We first justify working with (4) without conditioning messages on future types. For any fixed deterministic code there is a modified true experiment obeying (4) through $`n-N`$, with the following upper bound on the **original** probability of correct inclusion:

```math
 P_{\rm s}\le E_{\rm mod}\Phi\left(z_N-\frac{a_{\rm end}}{\sqrt{NV}}\right)
                         +o(J/\sqrt n).                              \tag{9}
```

The constants are uniform over codes. We give details because the different variances make it unsafe simply to discard irregular paths on the basis of the true-law probability of a terminal bin.

**Suffix estimate used in the proof.** We use [R, *A logarithmic remainder for channel coding with feedback*, §§3–7](a-logarithmic-remainder-for-channel-coding-with-feedback.md), only its one-sided posterior potential, not a coefficient. For r remaining slots, arbitrary prior on the messages at a fixed prefix, and arbitrary real numbers $`t_j`$ known there, one can choose one common positive output reference $`\mathcal R`$ on the suffix so that

```math
 \Pr\left\{\log(L_j^{\rm suf}/\mathcal R)\ge r C-t_j\right\}
   \le \sum_j p_j f_r(t_j)+O(r^{-7}),                               \tag{10}
```

where j is the true message, $`p_j`$ is that prior and $`L_j^{\rm suf}`$ its suffix likelihood. The following description of $`f_r`$ specifies all the bounds needed here. Put $`t=r+O(\log r)`$ with nonnegative added term, and $`x=t_j+O(\log r)`$, where the shifts are common. At $`|x|\le D_1\sqrt{t\log r}`$,

```math
           f_r(t_j)=\Phi\big((x+H)/\sqrt{Vt}\big),
 \qquad 0\le H\le C_3 |x/\sqrt t|^6,\qquad H\le .01 |x|;
```

outside, use 0 or 1 according to sign. $`D_1`$ can be taken arbitrarily large and fixed. In particular $`f_r(t_j)=\Phi(t_j/\sqrt{rV})+O(\log r/\sqrt r)`$ uniformly.

To check the interface, the two variances in [R] both equal V. Start the individual scores there at $`t_j+D'_1\log r+E_r`$ in the notation of [R, §7] (with $`D'_1`$ large enough for its final cut). At the end the event in (10) implies a score beyond the positive cut, so [R, (19)–(20)] and its terminal bound give (10). The initial subtracted posterior term is nonnegative before subtraction. The one-step inequalities there hold at **every** posterior and scores; initial equality of scores and a uniform prior are needed neither in that step nor at the terminal cut. The initial formula is [R, (8)–(12)], using r as its full horizon, and the accumulated error is $`O(r^{-7})`$. This proves the stated suffix estimate.

**Alarms.** Write $`\delta_y`$ for a unit point mass. Stop the initial procedure on the first public alarm, including the offending slot: either $`|m|>A\sqrt J`$, or on any completed interval I,

```math
                  \left|\sum_{i\in I}(\delta_{y_i}-Q)\right|
                           >A'\sqrt{|I|J}.
```

Check only through $`n-N`$. We will use a fixed large number K depending only on (10) and the channel. The probability of an alarm under the public law in (8) is at most $`n^{-K-3}`$, taking A large and then $`A'`$ large. Indeed until the first crossing of the m barrier, including its step,

```math
     m'=(1-1/(2r))m+\text{centered noise}/\sqrt r
                              +O(A^2J/r^{3/2}).
```

Here the noise is bounded by a fixed constant and the coefficient follows by tilting $`T_y`$ in (8). To apply concentration, stop adding noises and errors after the crossing and retain the displayed linear coefficient. In the solution at any fixed endpoint the sum of squared noise weights is bounded: products of $`1-1/(2r)`$ from r down to h are $`O(\sqrt{h/r})`$ for $`N\le h\le r`$. The accumulated error is $`o(1)`$. Use the bounded martingale exponential inequality and a union bound. The public conditional output law differs from Q in norm by $`O(A\sqrt{J/r})`$ until this crossing. Its sum over I costs $`O(A\sqrt{|I|J})`$; bound the centered part in the same way over all intervals.

Under the true law, also use a hidden alarm if
$`\left|\sum_{i\in I}(\delta_{y_i}-W_{x_i})\right|>A''\sqrt{|I|J}`$
for any completed interval, with probability at most $`n^{-30}`$ by a union bound and conditional concentration. The modified experiment uses the original code through the first alarm of either kind, then fresh independent inputs with law $`P_*`$. For its filtration before the next step these fresh inputs have not yet been drawn. Thus it satisfies (4), including at the crossing by allowing a bounded overshoot. In it, except with probability $`O(n^{-25})`$,

```math
          \max |m|\le C_4\sqrt J,\qquad \max |a|\le C_4 J^2          \tag{11}
```

through $`n-N`$. The first bound follows from the barrier and from the stable linear recursion with centered noise after the alarm. For the second use

```math
 -m B_y/\sqrt r=\delta m T_y/\sqrt r
                   -(1+\delta q)m c_0\cdot F(y)/\sqrt r .
```

The first sum is $`O(J^2)`$ by telescoping $`m^2`$ in (8), since the sum of squared increments is $`O(J)`$ on the first bound. The second is a martingale sum since F is centered in each row; with the first bound enforced predictably its squared bounds sum to $`O(J^2)`$. Apply concentration. The sum of log normalizers is $`O(J^2)`$ as well. Deterministically $`|m|=O(\sqrt n), |a|=O(n)`$ by (8).

**Switching the reference.** At the public alarm, or at $`n-N`$ without one, write i for that epoch, $`r=n-i`$, and set for each possible message j

```math
       y_j=R_i^{(j)}-a_i/\sqrt V,\qquad
       t_j=\sqrt V y_j-KJ\,{\bf1}_{\rm public\ alarm}.
```

On the true prefix the scores use the actual code. The suffix reference is a half-and-half mixture of product Q and (10) with $`t_j+\log2`$ in place of $`t_j`$, using the posterior restricted and renormalized to

```math
            |y_j|\le D_2\sqrt{rJ},\qquad
            \text{no hidden alarm through i}.
```

Take $`D_2`$ sufficiently large; use any positive law in an empty case. All choices are functions of the received prefix, not of which message is true. This suffix appended to the public law through i gives a single reference $`\mathcal Q`$ on outputs.

On success the event

```math
 \log(L_j^{\rm full}/\mathcal Q)<\tau+KJ\,{\bf1}_{\rm public\ alarm}
```

has probability at most
$`n^{-1/2}(1+n^K n^{-K-3})`$:
sum the likelihood of at most d messages at each output. Outside this event the suffix must attain the threshold $`rC-t_j`$ relative to the mixture, hence $`rC-t_j-\log2`$ relative to either component. We may discard hidden alarms through i at cost $`n^{-30}`$. The restricted posterior then permits (10), multiplied by the mass of the restriction. Large negative $`y_j`$ outside the restriction cost $`O(n^{-10})`$ using product Q and concentration of the bounded centered suffix U's. On large positive $`y_j`$ use the bound one.

We compare this calculation to the modified experiment. All prefix masses just used agree up to i, since no hidden alarm preceded or accompanied i. We may discard failures of (11) **up to i** at negligible cost. Without a public alarm the suffix bound on the restriction differs from the right side of (9) there by $`O(\log N/\sqrt N)`$ per unit mass. The restriction has mass $`O(\sqrt{NJ/n})`$ by Lemma 2, since $`J^2=o(\sqrt N)`$. The positive outer region costs $`O(n^{-10})`$ in this comparison. This gives $`o(J/\sqrt n)`$ total error here.

After a public alarm the expected right-side payoff, conditional on the history at i, is at least

```math
 \Pr\{S_{r-N}+\sqrt N\,Z\ge-y_j+KJ/(4\sqrt V)\}-n^{-K/4},            \tag{12}
```

where the S sum is of iid normalized scores at $`P_*`$ and Z is independent standard normal. Indeed (8) continues in the modified experiment, with subsequent outputs iid Q, so $`e^{a_{\rm end}-a_i}`$ has conditional mean one. No independence from the scores is needed.

We detail the accuracy of this comparison. For $`|z|\le 2D_2\sqrt J`$, the CDF of $`(S_{r-N}+\sqrt N Z)/\sqrt r`$ differs from $`\Phi(z)`$ by at most

```math
                    C_5(1+|z|^3)e^{-z^2/2}/\sqrt r .
```

To see this, use the smaller tail and reverse signs as necessary. At a threshold $`z\ge0`$ tilt the normalized sum by z. Its log moment generating function at z is $`z^2/2+O(z^3/\sqrt r)`$, its tilted mean and variance are $`z+O(z^2/\sqrt r)`$ and $`1+O(z/\sqrt r)`$. These follow by bounded summand Taylor estimates, splitting the Gaussian into N independent terms. Berry–Esseen gives $`O(1/\sqrt r)`$ Kolmogorov error under the tilt. For the integral of $`e^{-z(x-z)}{\bf1}_{x\ge z}`$, use bounded variation and comparison with the tilted standard normal; multiply by the exponential factor. This proves the bound since $`r\ge N`$.

Consequently on the restricted region the suffix upper bound (10) exceeds (12) by at most

```math
       C_6\big(r^{-7}+n^{-K/4}+e^{-cJ^{1/5}}/\sqrt r\big).           \tag{13}
```

Indeed put $`z=y_j/\sqrt r`$. For $`|z|\le J^{1/10}`$ the shifts in (10) besides $`-KJ`$ cost at most $`C_7\log r+C_7(1+|z|^6)`$ in score units, including the change of scale; take K sufficiently large. The extra shift dominates the displayed CDF error, since over a shift $`O(KJ/\sqrt r)`$ the densities have ratio $`1+o(1)`$. At the outer cut of (10) the error of using the normal formula without H is $`O(r^{-10})`$ there or farther out, by the choice of its cut. For $`|z|>J^{1/10}`$ still inside its cut, the extra H term costs $`O((1+|z|^6)e^{-c z^2}/\sqrt r)`$, since H is at most one hundredth of the uncorrected absolute score. The same tail estimate applies to the CDF error. Choose the constants of (10) first, then K, and only then the public alarm bounds. In the positive outer region of the restriction, (12) is $`1-O(n^{-10}+n^{-K/4})`$ by concentration.

For $`r\in[h,2h]`$, the mass of restricted alarm histories satisfying the prefix bounds is $`O(\sqrt{hJ/n})`$ in total. Indeed $`|R_i|\le C\sqrt{hJ}`$ there, and at $`n-h`$ the modified score is still in an interval of twice this order with conditional probability at least one half by its bounded conditional variance per slot. Apply Lemma 2 at that deterministic epoch for $`h\le n/2`$, and use one otherwise. Summing (13) on dyadic bands from N upwards costs $`o(J/\sqrt n)`$, taking $`K>40`$. All omitted modified histories can only add to the nonnegative payoff. This proves (9).

### 4. Canceling the term of order $`1/\sqrt r`$

In this section use the modified experiment and (11). Let $`z=z_r,\ H=H_r,\ e_0=z-m`$. Consider

```math
       \mathcal V=\sqrt{nV}\,\Phi(z)-H a+\tfrac\delta2 H e_0^2 .
```

At $`n-N`$ its expectation dominates $`\sqrt{nV}`$ times the expectation in (9), up to $`o(1)`$. Indeed the linear term in a comes from Taylor expansion; the integrated remainder is $`O(J^4/\sqrt N)`$ by (5) and (11). Initially it is $`\sqrt{nV}\Phi(s/\sqrt n)+O(1)`$.

Use the notation

```math
 v=P v_{\cdot},\quad l=E_P L,\quad c=E_P[U L],\quad
 d_0=E_P[U(c_0\cdot F)],\quad h=E_P[U T_Y]=q d_0-\rho c
```

for the current conditional law, so $`v-1=2\theta l/\sqrt V`$. We list the conditional expected changes **divided by H** of the three terms before multiplying the last by $`\delta`$:

```math
\begin{array}{ll}
 \sqrt{nV}\Phi(z):&
 -\theta z l/\sqrt r+ Pw(z^2-1)/r,\\
 -H a:&
 \theta m l/\sqrt r+
 \{(\theta^2+u)m^2/2-zm(\theta c+d_0)
          -a(z^2-1)(v-1)/2\}/r,\\
 H e_0^2/2:&
 \rho e_0 l/\sqrt r+
 \{e_0(z/2+\kappa m)+(v-2h+E_P T_Y^2)/2
       -e_0 z(v-h)+e_0^2(z^2-1)(v-1)/4\}/r .
\end{array}                                                        \tag{14}
```

Here $`Pw(z^2-1)`$ means $`(Pw)(z^2-1)`$. The errors **before** division, in expected absolute conditional remainders summed over steps, are $`o(1)`$. In detail, expand $`\Phi((R+U)/\sqrt{r-1})`$ to third order in the space variable and first order in time, including the mixed term whose conditional mean vanishes. The heat equation gives the first line. For the others use

```math
 \begin{split}
 \Delta H/H&=-z U/\sqrt r+(z^2-1)(U^2-1)/(2r)+\text{remainder},\\
 \Delta e_0&=(U-T_Y)/\sqrt r+(z/2+\kappa m)/r+\text{remainder},\\
 \Delta a&=-m B_Y/\sqrt r-(\theta^2+u)m^2/(2r)+\text{remainder}.
 \end{split}
```

Taylor on (11) bounds the errors in the changes of the three functions by
$`C J^6 \sqrt{n/r} e^{-c' z^2} r^{-3/2}`$, using the Gaussian derivative bounds also for bounded steps; one need not bound relative errors at large z. Sum by (5). Outside (11) all quantities before division are polynomially bounded with ample room in its failure probability.

The terms with $`l/\sqrt r`$ cancel identically. In the remaining terms we can replace $`v,d_0,E_P T_Y^2`$ by $`1,u,|T|^2`$, respectively, at summed expected cost $`o(1)`$. Each difference is a fixed linear functional of $`PW-Q`$: for $`d_0-u`$ this follows by perturbing $`P_*`$ as in §1 and using (1). Here is the detailed averaging argument, also used for a one-sided inequality below. In a band $`r\asymp h_0`$ break the steps into groups of length $`\lfloor h_0^{1/4}\rfloor`$ and a possible final shorter group. Freeze the factors $`H/r`$ times the polynomials in $`z,m,a`$ at the group start. On (11) their variation in the group is bounded by

```math
    C J^6 \sqrt{n/h_0}\, e^{-c' z_{\rm start}^2}
                                  h_0^{-1} h_0^{-1/4}.
```

Indeed each step changes m and a by $`O(J/\sqrt{h_0})`$, and z by $`O(1/\sqrt{h_0}+|z|/h_0)`$. The bound also holds for positive and negative parts of $`z^2-1`$ with the Gaussian factor. The frozen group costs a discrepancy $`O(\sqrt{J h_0^{1/4}})`$ by (4), also on the last group. Apply (5) at each start; the whole band costs $`O(J^7 h_0^{-1/8})`$, summable to $`o(1)`$. This freezing would not justify throwing away the larger terms of (14).

Collecting terms in $`H/r`$ now gives

```math
 \begin{split}
  &b(P)(z^2-1)
  +\tfrac12(\theta^2-u)z^2
  +\tfrac\delta2(1+\rho^2+q^2u-2qu)\\
  &\hspace{35mm}+\tfrac12\{u-\theta^2+\delta(2qu-1)\}e_0^2 .          \tag{15}
 \end{split}
```

For instance the terms containing c are $`-\theta(zm+ze_0-1)c`$; they do not require c to be constant. We extend $`b(P)`$ to any input law by the same linear expression. The last coefficient is the negative derivative in q of the maximand of (2), hence nonpositive. The middle two terms, with $`z^2`$ replaced by its normal mean one, sum to $`G(\theta,u)`$: subtracting the maximand gives $`(1-q)`$ times its derivative, zero at the maximizer.

For the first term, linear programming duality for $`PW=Q`$ gives upper and lower bounds on $`b(P)`$ by its maximum and minimum on $`\mathcal P`$, respectively, plus fixed (possibly different) linear functionals of $`PW-Q`$. Apply these according to the sign of $`z^2-1`$ and use the averaging argument again. Then (6) gives $`\beta`$ as the corresponding averaged bound, since $`\int (z^2-1)_+\,d\gamma=2\varphi(1)`$. We conclude from (9), (14) and (15) that for every code

```math
 P_{\rm s}\le\Phi(s/\sqrt n)
 +\frac{J\varphi(s/\sqrt n)}{\sqrt{nV}}\{\beta+G(\theta,u)\}
 +o(J/\sqrt n).                                                     \tag{16}
```

This suffices for the upper bound of (3). For example take $`\log(M/d)`$ equal, up to rounding, to the claimed expression without its remainder plus any fixed positive multiple of J. The right side of (16) is strictly below the required success for all large n. A larger code could be restricted to the M best messages, so it too is excluded. For average error any random tapes can first be fixed.

### 5. A finite Gaussian experiment for the construction

We will use the following experiment, with a deterministic finite grid in log time of total length S. Start with $`X\sim\gamma`$. Each cell has length $`h>0`$, and

```math
                  a_0=e^{-h/2},\qquad \eta=\sqrt{1-e^{-h}} .
```

At its start select an input distribution $`P\in\mathcal P`$, with every input mass bounded below by a fixed positive constant, and a drift vector v supported on the G coordinates. In this experiment v denotes a drift, **not** the vector of row variances. The decisions may be continuous functions of current and earlier scores and earlier observed vectors. Put

```math
 c=c(P)=E_P[U D(Y)],\qquad c_F=c_0,\qquad |c|<1 .
```

The last strict inequality follows from the same conditional variance argument as in §1 and is uniform on these laws. Under the base law, draw a standard normal Z and an independent centered normal vector A of covariance $`{\rm Id}-cc^{\mathsf t}`$, conditionally at each step. Set

```math
               X'=(X+\eta Z)/a_0,\qquad Y=\eta v+cZ+A .
```

Here Y is the cell output vector. Weight by the bridge ratio $`\varphi(X')/(a_0\varphi(X))`$, of conditional mean one. The resulting transition, with a fresh standard normal Z in the new formula, is

```math
          X'=a_0 X+\eta Z,\qquad
          Y=\eta(v-cX)+a_0 cZ+A .                                   \tag{17}
```

Indeed complete the square in the old Z. The initial distribution is unchanged, and every new X has standard normal marginal. Define the reward and price

```math
 \mathcal R= \sum_{\rm cells}\eta^2\,\widehat E
                  \{(Pw)(X^2-1)-\theta X v_1\},\qquad
 \mathcal K= D\big(\operatorname{law}_{\rm bridge}(X_{\rm initial},Y_{\rm all})
                   \ \Vert\ \gamma\times{\rm independent\ standard\ normals}\big),
                                                                    \tag{18}
```

where $`v_1`$ is the first G component. The hat denotes bridge expectation, and the displayed D for two laws is relative entropy. The price includes revealing the **initial score**, not the later scores.

**Lemma 3.** Given any tolerance $`\epsilon'>0`$, there is such an experiment with bounded continuous decisions and

```math
        (\mathcal R-\mathcal K)/S
                 \ge \beta+G(\theta,u)-\epsilon'.                    \tag{19}
```

Moreover, the refining cells after one reset cell may have arbitrarily small common h. We will prove this for the finite experiment as stated. The weighting by $`\eta^2`$ accounts exactly for the reward throughout a cell, as checked in [C, §3] below.

**Choice of a feedback law.** First analyze a run starting from a fresh hidden $`X\sim\gamma`$, not paying for revealing that variable. Use any fixed $`0<q<1`$, now a design parameter, and keep $`B=(c_0,\theta e)`$. Use a smooth selection $`P=P(X)`$ in $`\mathcal P`$ with all entries uniformly positive and with bounded derivatives of all orders, such that

```math
       \int b(P(X))(X^2-1)\,d\gamma(X)\ge\beta-\epsilon'.             \tag{20}
```

This is possible by selecting the maximizer outside $`[-1,1]`$, the minimizer inside, smoothing the switch and adding a small fraction of $`P_*`$.

Use common h with $`h\to0`$ on a run of fixed length $`S_0`$, partitioned into $`S_0/h`$ cells. At the start of cell j, counting from zero, define

```math
 \begin{gathered}
 q_j=q(1-a_0^{2j}),\quad p=1-q_j,\quad
 \rho_j=\sqrt{q-u q_j^2},\qquad T=(q_j c_0,-\rho_j e),\\
 p'=a_0^2 p+\eta^2(1-q)=1-q_{j+1},\qquad |T|^2=q .
 \end{gathered}
```

Start the predictor at $`m=0`$; put $`R=(X-m)/\sqrt p`$. In (17) take

```math
 \begin{split}
 v&=c(X)X+(T-c(X))R/\sqrt p+\dot c(X)-m B,\\
 I_0&=Y+\eta m B,\qquad m'=a_0 m+\eta T\cdot I_0 .                  \tag{21}
 \end{split}
```

Here $`c(X)=c(P(X))`$, dot means derivative in X, and $`I_0`$ is a vector, not a likelihood. The F part of v vanishes identically, since $`c_F=c_0`$ and $`q_j-1=-p`$. This is essential: only drifts in $`\mathcal G`$ can be implemented by perturbing input probabilities. Temporarily v has at most linear growth. At the end we bound it.

The target comparison law of the observations takes independent standard normal increments $`I_0`$ with the same recursion for m in (21). We will show:
* The relative entropy of the actual sequence of $`I_0`$'s in (17), (21) against these independent standard normals tends to zero.
* At every cell start, uniformly in j, the joint law of the preceding $`I_0`$'s and R has vanishing relative entropy against the independent reference increments times $`\gamma`$ for R.

Under this reference $`m\sim N(0,q_j)`$, by its linear recursion, independently of R. Thus the conditional mean in the construction is reproduced asymptotically, not assumed. Section 6 proves both assertions.

**Reward and price given these assertions.** All moments of fixed order of X, m, R in the actual experiment stay bounded on a fixed run. In fact they have uniform Gaussian tails. The X recursion is stationary; for m, the predictable drift in one step is bounded by $`C\eta^2(1+|m|+|X|)`$ by (17), (21), and its centered part is conditionally normal with variance $`O(\eta^2)`$. The same bounds hold for the increments of X. Iterating the elementary discrete Gronwall inequality shows that the maxima of the two absolute states are bounded by a fixed multiple, depending on $`q,S_0`$, of one plus the initial absolute value and the maxima of the centered partial sums. The latter have Gaussian tails by the exponential martingale inequality. We may therefore evaluate expectations of functions of these states of fixed polynomial growth up to $`o(1)`$ under the reference, by Pinsker's inequality and truncation.

Under the reference $`X=m+\sqrt p R`$ has standard normal law. Integration by parts in R gives

```math
 E\{X c_1(X) R/\sqrt p\}=E\{c_1(X)+X\dot c_1(X)\}.
```

It follows from (21) that the expected reward divided by $`\eta^2`$ on that cell is, up to $`o(1)`$,

```math
       E_\gamma[b(P(X))(X^2-1)]+\theta\rho_j+\theta^2 q_j .          \tag{22}
```

For the observed Y price, the comparison law is the normal law with predictable means $`-\eta mB`$, since the triangular change $`Y\leftrightarrow I_0`$ is invertible. Its log density against independent standard normals is

```math
         \sum_j\{-\eta m B\cdot I_0+\eta^2 |B|^2 m^2/2\}.
```

Under the actual law the conditional mean of $`I_0`$ given the hidden state is
$`\eta k(R)`$, where

```math
                k(R)=(T-c(X))R/\sqrt p+\dot c(X).
```

Under the reference $`E[k(R)\mid m]=0`$, again by integration by parts. Thus by the two assertions, the price against independent standard normals for Y is
$`\sum_j\eta^2(\theta^2+u)q_j/2+o(1)`$. This argument uses the entire observed path, not the average of the prices given hidden states.

**The initial score and truncation.** Precede the run by one cell of length one with $`P_*`$ and zero drift, restarting (21) with $`m=0`$ and using only the score at that boundary and subsequent information. Under the bridge the score after the first cell has law $`\gamma`$. The joint entropy of the initial score, first output and new score against the product of standard normal laws is bounded by a constant $`C_0`$ independent of $`S_0`$. Indeed this is a fixed nondegenerate Gaussian by (17) and $`|c(P_*)|<1`$. Attach to both measures the same conditional kernel of subsequent observations given the new score and forget the new score. Relative entropy cannot increase, and the run marginal is the same for both. By the chain rule, revealing the initial score and including the first output costs at most $`C_0`$ above the just calculated price. The reset reward in (18) is zero.

The net gain per unit time on the run approaches the expression in (20) plus $`\theta\sqrt{q-uq^2}+(\theta^2-u)q/2`$ by taking first $`h\to0`$, then $`S_0\to\infty`$. Indeed $`\eta^2/h\to1`$ and $`q_j=q(1-e^{-jh})`$. Take q as close as needed to a maximizer in (2), using a smaller tolerance in (20). The fixed reset cost divided by $`1+S_0`$ vanishes.

For each fixed finite grid, truncate v radially at a large bound, continuing the public recursion as in (21). The reward and the entropy in (18) converge to their previous values as the bound tends to infinity. For clarity, condition on the initial score and all successive scores. Their law in (17) does not use v. At each step Z is known, and Y, given the previous observations, is a translated normal of covariance $`{\rm Id}-cc^{\mathsf t}`$ uniformly positive definite. Thus the conditional densities, measured against Lebesgue measure, are bounded by a grid-dependent constant and converge pointwise. Integrate out the later scores by dominated convergence. The log positive part of the density against the normal output reference is bounded by a constant plus $`\sum|Y|^2/2`$ under every truncation. Uniform fourth moments on a fixed grid follow from the linear growth bound. This gives uniform integrability of the upper entropy tails, and the negative part follows from $`s\log s\ge-1/e`$ against the probability reference. The reward convergence is equally direct by coupling the noises and using the moment bounds. These arguments prove (19) once the two assertions are shown.

### 6. A normal-preserving flow matches two orders of the hidden coordinate

We prove the entropy assertions of §5. A first-order Euler comparison of the hidden coordinate would not suffice: that coordinate has conditional noise only of order $`\eta`$, and there are order $`\eta^{-2}`$ steps.

At a given step hold the public m fixed. Write $`d_0`$ for the dimension of the centered output functions, and $`z=(\xi,\zeta)\in\mathbb R^{d_0+1}`$ for a fresh standard normal vector with last coordinate $`\zeta`$. Set

```math
 \sigma=\sqrt{1-|c|^2},\qquad Z=c\cdot\xi+\sigma\zeta,\qquad
 d(R)=(c(X)-T,\sigma)/\sqrt p .
```

We use d here only as a vector function. Its derivatives of any fixed order are bounded uniformly in m, j and h, since $`p\ge1-q>0`$ and $`\sigma`$ is bounded below. Using $`A=\xi-cZ`$ in (17) gives the exact **actual** transition

```math
 \begin{split}
 I_0&=\xi+(a_0-1)cZ+\eta k(R),\\
 R'&=(a_0\sqrt p R+\eta Z-\eta T\cdot I_0)/\sqrt{p'} .
 \end{split}                                                        \tag{23}
```

At fixed R this is an invertible affine map $`A_R:z\mapsto(R',I_0)`$. The linear inverse costs at most $`C(|\Delta R'|/\eta+|\Delta I_0|)`$ on differences: first recover Z, then $`\xi,\zeta`$. Its absolute determinant is comparable to $`\eta`$. The expansions needed are

```math
 \begin{split}
 I_0&=\xi+\eta(d'(R)-R d(R))_{1:d_0}+O(\eta^2(1+|z|)),\\
 R'&=R+\eta d(R)\cdot z+
       \tfrac{\eta^2}2\{(|d(R)|^2)'-R|d(R)|^2\}
                        +O(\eta^3(1+|R|+|z|)).
 \end{split}                                                        \tag{24}
```

Here primes on d mean differentiation in R. Indeed the quadratic coefficient in (23) is
$`-(1-q)R/(2p)-T\cdot k(R)/\sqrt p`$;
use $`|d|^2=(1+q-2c\cdot T)/p`$. The errors hold also for one derivative in z.

We construct a different transition that has the same expansions, but maps independent standard normal $`R,z`$ to independent standard normal $`R',I_0`$ exactly. Use the Gaussian divergence operators $`\partial_j-x_j`$ in variables $`(R,z)`$. Put $`H=|\log\eta|`$, and use a smooth cutoff $`\chi`$ equal to one on the ball of radius $`5H`$, zero outside $`6H`$, by rescaling a fixed cutoff. Define

```math
 \begin{split}
 A_i^*&=\chi\{-d_i+\tfrac\eta2 d_i(d'\cdot z)\},\\
 V_R&=\sum_i(\partial_{z_i}-z_i)A_i^*,\qquad
 V_{z_i}=-(\partial_R-R)A_i^* .
 \end{split}                                                        \tag{25}
```

The smooth compactly supported vector field has zero Gaussian divergence because the operators commute. Its flow preserves the joint standard Gaussian: differentiating the Gaussian density at the moving point times the Jacobian determinant gives zero. Run it for time $`\eta`$ and keep the first coordinate and the first $`d_0`$ coordinates of the moved z, calling this map $`F_R(z)`$. The other coordinate is forgotten.

On $`|R|\le H,\ |z|\le 2H`$ the cutoff does not intervene for small $`\eta`$. All derivatives through any fixed order are bounded by a fixed polynomial in H, uniformly over the parameters. To first order the field is $`(d\cdot z,d'-R d)`$. Its iterated derivative contributes

```math
 \tfrac12\{(d'\cdot z)(d\cdot z)+d\cdot(d'-R d)\}
```

to the second-order coefficient in the first coordinate. The term of order $`\eta`$ in $`V_R`$ adds
$`(d\cdot d'-(d\cdot z)(d'\cdot z))/2`$.
This cancels the quadratic noise, giving exactly (24). The errors of the flow expansions are $`O(\eta^2 H^C)`$ in the observed coordinates, $`O(\eta^3 H^C)`$ in the first, also in one z derivative. These follow by differentiating the flow equation in time and the initial point; the bound on its first variation is $`\exp(O(\eta H^C))`$. Thus

```math
        A_R^{-1} F_R(z)=z+O_{C^1}(\eta^2 H^C)                         \tag{26}
```

on this region. The exponent C in polynomial factors here may change.

For the **comparison** transition, take the flow transition with probability $`1-\eta^4`$ and otherwise draw $`R',I_0`$ independently standard normal, independently of the old state. This mixture preserves the required Gaussian law and supplies an everywhere positive density component. In the comparison process, conditional on the past observations, R is fresh standard normal, by induction using (25) with the m determined by that past. It follows that $`I_0`$'s are independent standard normals and the next R is independent of their history.

Here are details of the conditional relative entropy bound from (23) to the comparison. On $`|R|\le H,\ |z|\le H`$, use actual preimage coordinates z on the target. The image in (26) of the ball of radius $`2H`$ covers the ball of radius H, with unique local preimage in that larger ball, by the contraction mapping theorem applied to the deviation from the identity. In these coordinates the comparison density from that branch, including its mixture probability, divided by the actual normal density is $`1+O(\eta^2 H^C)`$, by (26) and the normal density ratio. Its integral over the H ball is at least $`(1-\eta^4)(1-Ce^{-cH^2})`$, since it includes the contribution from the ball of radius $`H-1`$. Replacing the comparison by this subdensity only increases the logarithmic ratio. For its ratio b to the actual density, integrate
$`-\log b\le 1-b+C(b-1)^2`$
on the H ball. The linear term costs at most $`\eta^4+Ce^{-cH^2}`$, not order $`\eta^2`$. The resulting upper bound is $`O(\eta^4 H^C)`$.

On the complement use the independent Gaussian part of the mixture. The logarithmic ratio from above is at most $`C(1+H+R^2+|z|^2)`$ by the determinant and growth bounds in (23). Averaged over the actual state, this complement, including $`|R|>H`$, costs $`O(e^{-c H^2})`$ by the uniform tails proved in §5. Conditional relative entropies therefore add to $`o(1)`$ on the fixed run: keep the sequence of all R's and all $`I_0`$'s, use their transition kernels and the chain rule, and note $`S_0/h=O_{S_0}(\eta^{-2})`$. Projecting proves both assertions. This completes Lemma 3.

### 7. From the experiment to the channel

We use [C, *From Gaussian cells to feedback codes*, Theorem 1](from-gaussian-cells-to-feedback-codes.md). Its hypotheses are precisely the finite-channel, positivity, simple-dispersion and nonsingularity assumptions of §1 with $`\theta>0`$; it does **not** need (1). Use its output basis $`(F,G)`$ as in §3. Its (1)–(2) are (17)–(18) here, including the initial standard normal disclosed in the price, the drift only in the G coordinates, and the weight $`1-e^{-h}`$ in the reward. For a fixed finite experiment with bounded continuous decisions and uniformly positive input laws it gives

```math
 \liminf_{n\to\infty}
 \frac{\log(M^*/d)-nC-\sqrt{nV}\Phi^{-1}(\varepsilon)-\tfrac12\log n}
      {\log n}
 \ \ge\ \frac{\mathcal R-\mathcal K}{S}.
```

This holds with deterministic feedback trees and maximal error along arbitrary positive list sizes and errors in a compact subinterval of $`(0,1)`$. In particular the rate is not inferred from a strategy using an unobserved future bridge endpoint: the strategy is specified by decisions on past cell data, then priced under its bridge.

Fix a tolerance and take the experiment of Lemma 3, including its first cell and bounded truncations, before sending n to infinity. By (19) the right side is at least $`\beta+G(\theta,u)`$ minus the tolerance. Let the tolerance decrease to zero. Together with (16) this proves (3).

The logarithmic coefficient here uses (1) only on the capacity-achieving face; the other output correlations can vary along that face. The proof does not assert an $`O(1)`$ remainder or include channels with general variation of the projection in (1).
