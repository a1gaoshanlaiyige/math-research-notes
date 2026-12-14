# A linear test for a logarithmic feedback gain
## Equal row means and variances, without a reverse-moment hypothesis

*Research draft. Fixed finite channel. We use [A] for the converse and [S] for the local martingale expansion. No external verification or priority claim.*

> **导读**　把每个输入行的信息量标准化，然后计算第三矩，得到一个向量。删掉从未在容量最优分布里出现过的行，问这个向量能不能写成信道矩阵的列的线性组合。对本文的非奇异类，不能写成，恰好意味着反馈能在固定误差下把消息数提高一个正幂；能写成，就只能提高常数倍。证明里，少量改用高偏度分布可以线性提高真码的过线率。竞争者的损失表面也是一阶，但它的首项对整个平面积分恰好为零。解一次二维高斯上的方程，就能把这个代价压到二阶。

### 1. The criterion

Use natural logarithms. Consider a fixed discrete memoryless channel with finite alphabets and stochastic matrix W. Delete outputs never used. Suppose a positive output law Q and constants C and $`V>0`$ satisfy, for every input x,

```math
  I(x,y)=\log\frac{W_x(y)}{Q(y)},\quad U_x(y)=\frac{I(x,y)-C}{\sqrt V},
  \qquad \mathbb E_x U_x=0,\qquad \mathbb E_x U_x^2=1               \tag{1}
```

under its row $`W_x`$, ignoring zero transitions. Suppose also that
$`\mathcal P=\{P\text{ an input law}:PW=Q\}`$
is nonempty. Then $`I(P,W)=C-D(PW\Vert Q)`$, so C is capacity, $`\mathcal P`$ its set of optimizers, and $`C>0`$ by positive variance. These hypotheses require common moments at **individual rows**, not just common dispersion at capacity.

An input is available if it has positive mass under some $`P\in\mathcal P`$. Let E denote the available set. Write $`W_E`$ for the submatrix of these rows and $`k_E`$ for the restriction to E of

```math
       k_x=\mathbb E_x U_x^3,\qquad
       \lambda_-=\min_{P\in\mathcal P}Pk,\quad
       \lambda_+=\max_{P\in\mathcal P}Pk .
```

We call the available submatrix nonsingular when some output has two positive **different** entries among its available rows. This is not a condition on matrix rank.

Messages are equiprobable, a code uses n slots, and the receiver lists at most d messages. With feedback the input may depend on all preceding outputs and the message; otherwise only on the message. Write $`M^*_{\rm f}`$ and $`M^*_{\rm o}`$ for optimal sizes with noiseless feedback and without feedback, respectively, at fixed $`0<\varepsilon<1`$ under either average or maximal error. Use the same criterion in the two sizes. All bounds are uniform in integer $`d\ge1`$; randomized codes are also covered, and the constructions are deterministic after selection. With $`\Phi,\varphi`$ the standard normal distribution function and density, set

```math
              B_n=nC+\sqrt{nV}\,\Phi^{-1}(\varepsilon).
```

**Theorem 1.** Under (1) and nonemptiness of $`\mathcal P`$, suppose the available submatrix is nonsingular. Then

```math
  \log(M^*_{\rm o}/d)=B_n+\tfrac12\log n+O_{W,\varepsilon}(1),
```

and the feedback gain obeys the dichotomy

```math
 \log\frac{M^*_{\rm f}}{M^*_{\rm o}}
  =\begin{cases}
      O_{W,\varepsilon}(1),& k_E\in\operatorname{col}(W_E),\\
      \Theta_{W,\varepsilon}(\log n),&
                         k_E\notin\operatorname{col}(W_E).
    \end{cases}                                                     \tag{2}
```

Equivalently the second case holds just when $`\lambda_+>\lambda_-`$. The positive lower coefficient can be chosen depending only on W. The upper coefficient is at most

```math
                    \beta=\sqrt V\,\varphi(1)
                                 (\lambda_+-\lambda_-)/3 .         \tag{3}
```

We do not assert equality to (3) in general.

If **the whole matrix** is singular in the sense that in every column all positive entries are equal, then $`k_E\in\operatorname{col}(W_E)`$ and

```math
                \log(M^*_{\rm f}/d)=\log(M^*_{\rm o}/d)+O(1)
                                      =B_n+O(1).                   \tag{4}
```

In particular (2) decides whether a positive logarithmic gain is possible whenever **all** inputs are available, singular or not. We do not use (4) merely from singularity on E if unavailable rows break it.

The upper estimate with (3) is [A, Theorem 1, *Only attainable skewness counts in a feedback code*](only-attainable-skewness-counts-in-a-feedback-code.md), whose converse does not require a reverse-moment condition. We use [S, §§2–3, *Buying a third-order gain with feedback*](buying-a-third-order-gain-with-feedback.md) for the true-path estimates. The new point for (2) is that however different the reverse means of two actions are, a sufficiently small use of the second action gives a **strict** gain whenever it increases the third moment. The two actions need not be the two endpoints.

### 2. Linear algebra and the true path

There is a $`P_0\in\mathcal P`$ positive on E, by averaging witnesses. Every real row vector R on E with $`RW_E=0`$ has sum zero. Both signs of a sufficiently small multiple of R can be added to $`P_0`$ while remaining in $`\mathcal P`$. Hence $`Pk`$ is constant there precisely when $`Rk_E=0`$ for every such R, proving the equivalence in (2). For $`P\in\mathcal P`$ put

```math
              l_P(y)=\sum_x P(x) W_x(y)U_x(y)/Q(y).
```

This is the mean of U given the output. Nonsingularity on E is precisely
$`\rho=\sum_y Q(y)l_{P_0}(y)^2<1`$:
the missing variance is the average conditional variance. It gives the no-feedback lower bound by [A, §6], where only positive conditional variance at some output under $`P_0`$ was needed. With the converse this proves the first case of (2). Henceforth in §§2–5 suppose $`\lambda_+>\lambda_-`$. Choose $`P_1\in\mathcal P`$ with

```math
                      \Delta k=(P_1-P_0)k>0 .
```

Let $`\chi:\mathbb R\to[0,1]`$ be a nonzero smooth function with compact support in $`(1,2)`$. At a node with current normalized position u and t slots left draw the letter with law

```math
            P(u,t)=P_0+\sigma\chi(u/\sqrt t)(P_1-P_0),
                                      \qquad 0<\sigma<1 .          \tag{5}
```

This always induces Q. Draw freshly at each node, independently for distinct nodes conditional on preceding levels. Write $`Z_i`$ for the log likelihood of the branch through slot i against $`Q^{\otimes i}`$, i.e. its sum of I values; a zero factor kills the likelihood and impossible histories may be filled arbitrarily. The position is

```math
        R_i=s+(Z_i-iC)/\sqrt V,\qquad t_i=n-i+1,\qquad
                           s=(nC-\tau)/\sqrt V
```

for a threshold $`\tau`$ to be chosen. A slot uses (5) at $`(R_{i-1},t_i)`$.

Write $`h(z)=(z^2-1)\varphi(z)`$. For each fixed tree [S, (12)] gives its true probability of $`Z_n\ge\tau`$ as

```math
 \Phi(s/\sqrt n)+\tfrac16\sum_i t_i^{-3/2}
       \mathbb E_{\rm ch}[k_{x_i}h(R_{i-1}/\sqrt{t_i})]
                                +O_W(n^{-1/2}),                    \tag{6}
```

where the expectation is on the actual channel under that tree. In the ith term replace $`k_{x_i}`$ by $`P(R_{i-1},t_i)k`$. The expected absolute change after averaging the channel is at most
$`C_W t_i^{-3/2}p_*^{(i-1)/2}`$,
where $`p_*=\max_{x,y}W_x(y)<1`$ by (1). Indeed, given earlier levels, each reach probability is fixed, the centered draws are independent across the level, and the sum of squares of the reach probabilities is at most $`p_*^{i-1}`$. Take conditional second moments. The costs sum to $`O_W(n^{-3/2})`$.

Now use [S, (8),(13)] on the fixed tests h and $`\chi h`$ for each tree. Specifically for either test g and $`t=t_i\le n/2`$,

```math
 \mathbb E_{\rm ch} g(R_{i-1}/\sqrt t)
    =\sqrt{t/n}\,\varphi(s/\sqrt n)\int g
                   +O_W(t/n+n^{-1/2}),
```

by the smooth-test estimate and Gaussian integration; both functions meet its hypotheses. The errors sum to $`O_W(n^{-1/2})`$ with the weights in (6), and the part $`t>n/2`$ costs the same by boundedness. Since $`\int h=0`$, setting

```math
                   a=\frac{\sqrt V\,\Delta k}{6}\int\chi h>0,
```

the expected absolute deviation of the individual true threshold probability from

```math
                   \Phi\!\left(\frac{nC-\tau+a\sigma\log n}
                                            {\sqrt{nV}}\right)     \tag{7}
```

is $`O_W(n^{-1/2})`$. The absolute value is taken after averaging the channel for one fixed tree and before averaging its drawing. Moving the first-order correction into the argument costs $`O_W(\log^2 n/n)`$.

### 3. A two-coordinate estimate

Let $`Z`$ in the following lemma denote a position in $`\mathbb R^2`$, unrelated to the scalar likelihood notation. Consider a martingale with bounded increments, arbitrary deterministic initial position, and conditional covariance at slot i, given position $`z`$ before that slot and the whole history, of the form

```math
 \Sigma_\sigma(z/\sqrt{t_i}),\qquad
 \Sigma_\sigma(x)=
 \begin{pmatrix}
   1&\rho+\sigma u(x)+\sigma^2 v(x)\\
   \rho+\sigma u(x)+\sigma^2 v(x)&1
 \end{pmatrix}.                                                     \tag{8}
```

Assume $`|\rho|<1`$, u and v smooth bounded functions with bounded derivatives of all orders, and

```math
                      u(x)=u_1(x_1)+u_2(x_2) .
```

The constants in the lemma may depend on the fixed data and the increment bound.

**Lemma 2.** There are $`C<\infty,\sigma_0>0`$ independent of n and $`\sigma`$, such that for each $`0<\sigma\le\sigma_0`$ and $`D\ge0`$,

```math
     \Pr(|Z_n|\le D)\le C_\sigma(1+D)^4 n^{-1+C\sigma^2}.           \tag{9}
```

The norm is Euclidean. The position dependence in (8) is relative to zero; (9) is not obtained by translating an arbitrary target without changing that dependence.

To prove this, let $`\Sigma=\Sigma_0`$, let q be its centered Gaussian density, and set

```math
  \mathcal L f=f+\tfrac12 x\cdot\nabla f+
                      \tfrac12\operatorname{tr}(\Sigma\nabla^2 f),
   \qquad L_1 f=u\partial_{12}f,\qquad L_2 f=v\partial_{12}f .
```

Then $`\mathcal L q=0`$. The key cancellation is

```math
                           \int_{\mathbb R^2} L_1 q=0              \tag{10}
```

by integrating the derivative in the coordinate absent from each summand of u. A bound on covariance perturbations in absolute value alone would not give this cancellation.

We construct a smooth corrector p, rapidly decreasing with all its derivatives, with

```math
                         \mathcal L p=-L_1 q .
```

For clarity put $`f=L_1 q/q`$; this function and its derivatives have at most quadratic growth. Let $`G\sim N(0,\Sigma)`$ and use the Ornstein–Uhlenbeck averages

```math
  T_s f(x)=\mathbb E f(e^{-s/2}x+\sqrt{1-e^{-s}}\,G),\quad
                     g(x)=\int_0^\infty T_s f(x)\,ds .
```

This converges: (10) makes $`\mathbb E f(G)=0`$, so comparison with the same G bounds the integrand by $`C e^{-s/2}(1+|x|)^3`$. Every derivative of positive order has polynomial growth times an integrable exponential in s, by differentiation under the expectation. The generator
$`A=\tfrac12\operatorname{tr}(\Sigma\nabla^2)-\tfrac12 x\cdot\nabla`$
satisfies $`\partial_s T_s f=A T_s f`$, by Gaussian integration by parts. Hence $`Ag=-f`$, and $`\mathcal L(qg)=q Ag`$. Take $`p=qg`$.

### 4. A positive test with slack at infinity

Put $`r(x)=(1+|x|^2)^{-2}`$ and

```math
                           H=q+\sigma p+A_0\sigma^2 r
```

with a sufficiently large fixed $`A_0`$. Since $`p^2/(qr)`$ is bounded, the arithmetic-geometric mean inequality ensures

```math
                \tfrac12(q+A_0\sigma^2 r)\le H
                           \le\tfrac32(q+A_0\sigma^2 r).            \tag{11}
```

For $`C`$ large enough and all sufficiently small positive $`\sigma`$ we have

```math
       (\mathcal L+\sigma L_1+\sigma^2 L_2-C\sigma^2)H
                                               \le-c\sigma^2 H    \tag{12}
```

with $`c>0`$. Indeed before the last subtraction the left side divided by $`\sigma^2`$ equals

```math
            L_1 p+L_2 q+\sigma L_2 p+
                    A_0(\mathcal L+\sigma L_1+\sigma^2 L_2)r .
```

At infinity the last operator applied to r and divided by r tends uniformly to $`-1`$: the dilation term supplies $`-2`$ and the second derivatives are $`O(r/(1+|x|^2))`$. The other terms are rapidly decreasing. On a sufficiently large fixed ball use $`H\ge q/2`$. This proves (12) with constants independent of small $`\sigma`$. Reduce $`\sigma_0`$ so $`1-C\sigma^2>0`$.

Let $`\alpha=1-C\sigma^2,\ H_t(z)=t^{-\alpha}H(z/\sqrt t)`$. At a step of remaining time t, with current position z and increment X, Taylor expansion gives

```math
  \mathbb E_{\rm past} H_{t-1}(z+X)
     \le H_t(z)\big(1-c\sigma^2/t+O_\sigma(t^{-3/2})\big)            \tag{13}
```

for $`t\ge2`$. Indeed the term from minus the time derivative and half the expected spatial Hessian is $`t^{-\alpha-1}`$ times the left side of (12) at $`z/\sqrt t`$. By (11) and the polynomial tail, all derivatives of H through order three divided by H, even after multiplication by $`(1+|x|)`$ for each derivative, are bounded for fixed $`\sigma>0`$. Thus the third spatial and mixed time-space derivatives cost $`O_\sigma(t^{-3/2} H_t)`$, the second time derivative costs $`O_\sigma(t^{-2}H_t)`$, and bounded shifts give comparable values. The conditional mean-zero property removes the first spatial derivative. No third moments need to agree.

Stop the estimate at fixed sufficiently large remaining time $`t_0=t_0(\sigma)`$; at all earlier slots (13) is a supermartingale bound. If $`|Z_n|\le D`$, the position then has magnitude at most $`D+O(t_0)`$ by bounded increments. Thus the test there is at least $`c_\sigma(1+D)^{-4}`$, whereas its initial value is at most $`C_\sigma n^{-\alpha}`$. Iteration proves (9), enlarging the constant for $`n\le t_0`$.

### 5. The first covariance perturbation is a sum

For each fixed output string $`y^n`$ tilt the tree law by $`\exp Z_n`$. This is a probability: along the prescribed branch the input law P at every step has $`PW=Q`$, so the new factor has conditional mean one and subsequent factors integrate to one. Under the tilt, conditional on preceding branch letters, the next letter has distribution $`P(x) W_x(y_i)/Q(y_i)`$. An impossible transition gets no mass.

Draw an independent Q string and, given it, two independent branches under their respective tilted laws. Equivalently, at each slot first draw the common output independently with law Q, then the two independent posterior letters with the current actions. The pair of positions $`(R_i,R'_i)`$ from §2 is a martingale: each marginal, conditional on the pair's past, takes one random input under (5) followed by its true row, so has a centered increment of variance one. Conditional also on y the two increments are independent, with means

```math
             l_{P_0}(y)+\sigma\chi(x_j)(l_{P_1}(y)-l_{P_0}(y)),
                  \qquad j=1,2 ,
```

where x is the pre-step pair of positions divided by $`\sqrt{t_i}`$. Writing $`l=l_{P_0}`$ and $`d_0=l_{P_1}-l`$, the cross moment in (8) therefore has

```math
 \rho=\|l\|_{L^2(Q)}^2<1,\quad
 u(x)=\langle l,d_0\rangle_Q(\chi(x_1)+\chi(x_2)),\quad
 v(x)=\|d_0\|_{L^2(Q)}^2\chi(x_1)\chi(x_2).
```

This is exactly the additive form needed in (10).

Rename the constant C in (9) as $`C_0`$ to distinguish it from capacity. Fix a sufficiently small positive $`\sigma`$ with $`a\sigma-C_0\sigma^2>0`$. Use

```math
            \tau=\log(M/d)-(1/2-C_0\sigma^2)\log n .
```

Draw 2M independent trees using (5) and this threshold for M; list the d largest log likelihoods against Q, with ties broken by fixed order. For each output string write

```math
  A_j=\mathbb E_{\rm tree} e^{Z_n}
                    {\bf1}_{\tau+j\le Z_n<\tau+j+1},\qquad j\ge0 .
```

By the two-branch experiment and (9),

```math
             \mathbb E_{Q^{\otimes n}} A_j A_k
             \ll_\sigma (1+j+k)^4 n^{-1+C_0\sigma^2}
```

for all nonnegative integers j and k. Indeed at the end the positions are the corresponding scores minus $`\tau`$, divided by $`\sqrt V`$. For the transmitted random tree, the joint probability of the string and interval j is $`Q^{\otimes n}(y^n) A_j`$. A competitor has probability at most $`\sum_{k\ge j} e^{-\tau-k}A_k`$ to reach the lower endpoint at that string. Thus by counting competitors and dividing by d, the expected loss above threshold is at most

```math
  \frac{2M}{d}e^{-\tau}\sum_{k\ge j\ge0} e^{-k}
                        \mathbb E_{Q^{\otimes n}} A_j A_k
                              \ll_\sigma n^{-1/2}.                 \tag{14}
```

Add the absolute threshold error from (7) and fix a realization with average combined cost no greater than its expectation. At least M messages have cost at most twice this bound. Deleting competitors while preserving the tie order never hurts them. It follows that the minimum success achievable is at least

```math
 \Phi\!\left(\frac{nC-\log(M/d)
                +(1/2+a\sigma-C_0\sigma^2)\log n}{\sqrt{nV}}\right)
                                      -O_W(n^{-1/2}).
```

Inversion at the prescribed interior probability gives a strict logarithmic gain, proving (2).

### 6. When the whole matrix is singular

For completeness we detail how the converse changes at the other extreme. Suppose all positive entries in column y are identical, and put $`I(y)`$ equal to their common log ratio against $`Q(y)`$. Under Q this function has mean C and variance V by mixing any law in $`\mathcal P`$. Also $`k_x=\sum_y W_x(y)((I(y)-C)/\sqrt V)^3`$ is in the column space, so $`\lambda_-=\lambda_+`$.

For any code and a feasible path, $`Z_n=\sum_i I(Y_i)`$, a function of the output alone. Use the threshold $`\tau=\log(M/d)`$ without a subtraction. Let $`\mathcal A`$ be list success. For an event E of a fixed block of at most $`n/2`$ outputs and $`v\ge0`$, we have

```math
 \Pr(\mathcal A,\ Z_n\le\tau+v,\ E)
       \le C_W n^{-1/2} e^v Q^{\otimes n}(E).                      \tag{15}
```

Indeed at each string sum the true probabilities over at most d listed messages. This bounds the left side by
$`\mathbb E_{Q^{\otimes n}}[e^{Z_n-\tau};Z_n\le\tau+v,E]`$
using the output-only sum for $`Z_n`$ even at infeasible strings. Given the tested outputs under Q, the remaining independent sum assigns $`O_W(n^{-1/2})`$ to any unit interval by [S, (7)] after centering and scaling. Sum the exponential on intervals of length one going down from $`\tau+v`$.

This replaces **both** uses of [A, (7)] in that converse. To make the change explicit, write $`D=\Pr(Z_n\ge\tau,\mathcal A^c)`$. With E unrestricted and $`v=0`$, (15) gives
$`\Pr(\mathcal A)\le\Pr(Z_n\ge\tau)-D+O_W(n^{-1/2})`$.
In [A, §3] the other use is at (10) there, with E the empirical-output discrepancy on a deterministic block of length $`\asymp r^{4/5}`$ inside $`r\le t_i<2r`$, $`2r\le n/2`$. Its Q probability is $`O_W(e^{-c_W r^{3/5}})`$, and $`v=\sqrt{rV}`$ in (15) gives exactly the same order of error as there. All estimates preceding that test use arbitrary starting shift, conditional martingale moments and linear programming; they are unchanged. Thus [A, (9)] bounds the excess of the third-moment sum above its envelope by $`D+O_W(n^{-1/2})`$; the sum enters with factor $`1/6`$ in (6) here. The envelope integrates to $`O_W(n^{-1/2})`$ since its two endpoints agree. This gives the desired upper bound $`\Phi((nC-\tau)/\sqrt{nV})+O_W(n^{-1/2})`$ even with feedback.

Without feedback choose 2M independent strings with independent letters of law $`P_0`$. Every fixed transmitted string has true above-threshold probability $`\Phi((nC-\tau)/\sqrt{nV})+O_W(n^{-1/2})`$ by [S, Proposition 4] for deterministic third moments. Given any output string a random competitor is feasible with probability $`e^{-Z_n}`$, using $`P_0 W=Q`$ and column equality. The expected cost of missing the list above threshold is therefore at most $`2\mathbb E_{\rm ch}[e^{-(Z_n-\tau)};Z_n\ge\tau]\ll_W n^{-1/2}`$, by unit intervals on the true path. Fix strings and delete half as in §5. Inverting the two bounds proves (4).

In the nonsingular proof the localized perturbation (5) need not preserve the reverse conditional means. The cancellation is instead in the joint evolution of **two** scores after observing the same outputs. It is this cancellation, together with the linear dependence test, that decides the presence rather than the exact size of a feedback gain.
