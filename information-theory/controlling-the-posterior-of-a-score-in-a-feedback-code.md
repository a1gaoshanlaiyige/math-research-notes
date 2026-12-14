# Controlling the posterior of a score in a feedback code
## A common observable component and the cost of two simultaneous ties

*Research draft. The channel is fixed; blocklength tends to infinity. Based on [A] and its local martingale input [S]. No external verification or priority claim.*

> **导读**　输出里可能带有一段输入无法控制的共同噪声。两种最优动作只要在这一段上有相同的一阶投影，仍能得到按两个容量实现分布计算的精确三阶收益。本文在每个时间块内追踪一条真路径的后验得分。后验足够分散时，略调下一步输入，使后验均值只沿共同噪声走；不够分散时暂时退回固定的容量实现分布。最后把两条竞争路径放在同一个输出下，估计它们同时在阈值附近的概率。

### 1. Channel and conclusion

Use natural logarithms, with $`\Phi,\varphi`$ denoting the standard normal distribution function and density. The finite discrete memoryless channel has rows $`W_x`$. Suppose Q is a strictly positive output law such that $`\mathcal P=\{P\text{ an input law}:PW=Q\}`$ is nonempty and

```math
 \iota(x,y)=\log(W_x(y)/Q(y)),\quad U_x(y)=(\iota(x,y)-C)/\sqrt V,
 \qquad \mathbb E_x U_x=0,\quad \mathbb E_x U_x^2=1                  \tag{1}
```

for all x with the **same** $`C,V`$, $`V>0`$. Here $`\mathbb E_x`$ is under $`W_x`$, zero transitions are ignored in moments, and the score on an impossible path is $`-\infty`$. Thus $`I(P,W)=C-D(PW\Vert Q)`$, so C is capacity, positive by $`V>0`$, and $`\mathcal P`$ is the set of maximizing laws. Write

```math
 k_x=\mathbb E_x U_x^3,\qquad \lambda_-=\min_{P\in\mathcal P}Pk,\quad
 \lambda_+=\max_{P\in\mathcal P}Pk,\quad
 \beta=\frac{\sqrt V\,\varphi(1)}3(\lambda_+-\lambda_-).            \tag{2}
```

Call x available if $`P(x)>0`$ for some $`P\in\mathcal P`$. In the real space $`L^2(Q)`$ define

```math
 \begin{split}
 \mathcal N&=\{v:\mathbb E_x v(Y)=0\text{ for every available }x\},\\
 l(P)(y)&=\sum_x P(x)W_x(y)U_x(y)/Q(y),\qquad
 b(P)=\operatorname{proj}_{\mathcal N} l(P) .
 \end{split}                                                        \tag{3}
```

For $`P\in\mathcal P`$, $`l(P)`$ is the conditional mean given the output of the normalized information, so $`\|b(P)\|_2\le\|l(P)\|_2\le1`$. We require:

**(C)** There are optimizers $`P_-,P_+`$ in (2) with

```math
                 b(P_-)=b(P_+)=b,\qquad \rho=\|b\|_2^2<1 .
```

The projection in (3) matters: we do not require equality of the full functions $`l(P_\pm)`$, common conditional variances, or vanishing b.

With M equiprobable messages, n uses and a list of size at most d, $`1\le d\le M`$, let $`P_{\rm s}`$ denote optimal average success or optimal minimum success. Noiseless feedback reveals all past outputs before the next input. In its absence the sender has only the message, apart from any allowed randomization.

**Theorem 1.** Under (1) and (C), uniformly in M and d, for either success criterion,

```math
 P_{\rm s}=\Phi\!\left(\frac{nC-\log(M/d)+(1/2+\gamma)\log n}
                                     {\sqrt{nV}}\right)+O_W(n^{-1/2}),
 \qquad
 \gamma=\begin{cases}\beta&\text{with feedback},\\
                       0&\text{without feedback}.
         \end{cases}                                               \tag{4}
```

The lower bounds use deterministic codes, the upper bounds allow randomization. For either average or maximal error and fixed $`0<\varepsilon<1`$, the optimal size for ordinary unique decoding thus satisfies

```math
      \log M^*(n,\varepsilon)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
                         +(1/2+\gamma)\log n+O_{W,\varepsilon}(1).
```

We use [A, *Only attainable skewness counts in a feedback code*](only-attainable-skewness-counts-in-a-feedback-code.md), and [S, *Buying a third-order gain with feedback*](buying-a-third-order-gain-with-feedback.md). The converse is precisely [A, Theorem 1], which did not use a projection hypothesis. In [A] the matching feedback argument used $`b=0`$: indeed the centered functions orthogonal to $`\mathcal N`$ are precisely $`DW/Q`$ for signed D of mass zero on available letters. To see this, the orthogonal complement is spanned by $`W_x/Q`$ for available x, and the mean of a combination is the sum of its coefficients. In particular for $`P\in\mathcal P`$ there exists such a D with

```math
                        DW/Q=l(P)-b(P).                            \tag{5}
```

The positive example of §7 below violates the earlier requirement.

Fix a $`P_0\in\mathcal P`$ positive on all available letters, obtained by averaging finitely many witnesses. Then $`\|l(P_0)\|_2<1`$: equality would imply $`U_x(y)=l(P_0)(y)`$ at every positive transition from an available x, so $`l(P_0)\in\mathcal N`$ by (1) and $`b(P)=l(P_0)`$ for all $`P\in\mathcal P`$, contrary to (C). This proves the positive residual variance needed for the no-feedback lower bound in [A, §6]; no other part of the older hypothesis is used there. We prove the feedback lower bound.

### 2. A one-dimensional bound allowing variable variance

Let a real martingale $`D_i`$ have increments bounded by B in absolute value and conditional second moments of the increments in $`[v_0,v_1]`$, $`0<v_0\le v_1<\infty`$. Uniformly in the initial position, j and $`R\ge0`$,

```math
               \Pr(|D_j|\le R)\le K
                       \left(\frac{(1+R)^2}{1+j}\right)^c          \tag{6}
```

for some $`c>0,K<\infty`$ depending only on the three bounds. Only a power saving is needed. This type of estimate belongs to the subject of [Armstrong and Zeitouni, *Local asymptotics for controlled martingales*](https://arxiv.org/abs/1402.2402); the following elementary form suffices.

Take $`A=12(v_1+1),\ c=v_0/(4A)`$, and $`f_t(x)=t^{-c}/(1+r)`$ with $`r=x^2/(At)`$. For $`v\in[v_0,v_1]`$,

```math
 \partial_t f_t-\tfrac v2\partial_{xx} f_t
   =\frac{t^{-c-1}}{(1+r)^3}
          [-c(1+r)^2+r(1+r)+v(1-3r)/A]\ge c f_t/t .
```

The last inequality follows coefficient by coefficient. The second time derivative and third space derivative have magnitudes $`O(f_t/t^2)`$ and $`O(f_t/t^{3/2})`$ respectively by differentiation, also at distance at most one in time or B in space for large t. Taylor expansion thus gives $`\mathbb E_{i-1} f_t(D_i)\le f_{t+1}(D_{i-1})`$ for $`t\ge T_0`$ with fixed $`T_0\ge1`$. Start the backward iteration at $`T_0+R^2`$ on the last position. There $`f_{T_0+R^2}\gg(T_0+R^2)^{-c}`$ on the tested interval. Bounding the initial function by its supremum proves (6).

### 3. An encoding rule in one block

We describe a random encoding tree for a block of m slots, starting from any preceding history, with a chosen sign $`\sigma\in\{-,+\}`$ kept fixed for this block. A draw at a node is made independently of the draws at other nodes of the same depth, given the preceding levels. Laws used in defining the rule are those of the random construction and true channel conditional on the fixed initial history, **not** empirical laws in a realized codebook. Reset the within-block variables at the start. The rule depends only on the chosen sign, the block length, and the realized input and output letters along the current branch inside the block.

Let $`\delta=\min(\delta_0,m^{-1/8})`$ with a sufficiently small channel constant $`\delta_0>0`$. Put

```math
   \bar P=(1-\delta)P_\sigma+\delta P_0,\qquad
   \bar b=(1-\delta)b+\delta b(P_0).
```

Take $`\bar D`$ in (5) for $`\bar P`$ by combining fixed witnesses for $`P_\sigma,P_0`$; it is bounded independently of m. Write

```math
  S_j=\sum_{i=1}^j U_{x_i}(Y_i),\qquad
  M_j=\mathbb E[S_j\mid Y^j],\qquad Z_j=S_j-M_j .
```

Here the indices are local and all three variables start at zero. At step j let

```math
 s_{j-1}=\mathbb E[|Z_{j-1}|\mid Y^{j-1}],\qquad
 a_{j-1}=\mathbb E[\operatorname{sgn}Z_{j-1}\mid Y^{j-1}].
```

Use $`\operatorname{sgn}0=0`$. These quantities can be computed recursively for every possible output prefix in the block by integrating earlier draws. If $`s_{j-1}\ge K/\delta`$, use the input law

```math
  P_j=\bar P-\eta_j\bar D,\qquad
  \eta_j=\frac{\operatorname{sgn} Z_{j-1}-a_{j-1}}{s_{j-1}}.          \tag{7}
```

Otherwise use $`P_j=P_0`$ and call j a reset. This is decided before the next draw. In (7) total mass is one; $`K`$ can be fixed large enough for nonnegativity by $`|\eta_j|\le2\delta/K`$ and the $`\delta P_0`$ reserve. Impossible histories may be filled arbitrarily.

On a non-reset,

```math
 \mathbb E[\eta_j\mid Y^{j-1}]=0,\qquad
 \mathbb E[Z_{j-1}\eta_j\mid Y^{j-1}]=1 .
```

Hence the conditional output law given $`Y^{j-1}`$ is Q in both cases. The entire output block has law $`Q^{\otimes m}`$. Moreover, exactly,

```math
   M_j-M_{j-1}=
       \begin{cases}
        \bar b(Y_j)&\text{on a non-reset},\\
        l(P_0)(Y_j)&\text{on a reset}.
       \end{cases}                                                 \tag{8}
```

Indeed on a non-reset, conditioning further on $`Y_j=y`$ changes the old mean by
$`-(\bar D W)_y/Q(y)`$, since the tilted numerator of $`Z_{j-1}`$ uses the second identity for $`\eta_j`$. The new summand has conditional mean $`l(\bar P)(y)`$; now use (5). On a reset the old mean is unchanged given the next output.

Crucially, $`Z_j`$ is a martingale even for the history including the past **input** draws on the branch. On a non-reset $`\bar b`$ has mean zero under every available row; on a reset the input law is $`P_0`$, the next output has law Q before drawing the input and $`l(P_0)`$ has Q-mean zero. The conditional second moment of the increment at a reset is $`1-\|l(P_0)\|_2^2>0`$. At a non-reset it is

```math
 \sum_x P_j(x)\mathbb E_x (U_x-\bar b)^2
       =1-\|\bar b\|_2^2+O_W(\delta),
```

because $`P_j=\bar P+O_W(\delta)`$ and $`\bar b`$ is an orthogonal projection. This is bounded below by a positive constant for small enough $`\delta_0`$ by (C). In this filtration the next input has **not** been drawn in advance. All increments are bounded.

By conditional Markov inequality, at a reset $`|Z_{j-1}|\le2K/\delta`$ has conditional probability at least one half given the outputs so far. Consequently (6) shows

```math
 \Pr(j\text{ is a reset})\le C_W(\delta^{-2}/j)^c,\qquad
   \sum_{j=1}^m\Pr(j\text{ is a reset})\le C_W m^{1-\nu}            \tag{9}
```

for some $`\nu>0`$, taken at most $`1/8`$. In fact $`c<1`$ above and $`\delta^{-2}=O_W(m^{1/4})`$. The estimates are uniform in the fixed history at the start of the block. In particular

```math
             \sum_{j=1}^m \mathbb E|P_j k-\lambda_\sigma|
                             \le C_W m^{1-\nu},                    \tag{10}
```

since the discrepancy on non-resets is $`O_W(\delta)`$.

### 4. Two posterior draws on one string

At each block start, with t slots left in the full code, take a block of length $`m=\lceil\sqrt t\rceil`$, reducing t by m afterwards. The sign may be chosen separately on each branch from the history up to the block. We specify it in §6.

For any fixed output string, tilt the entire law of one tree by $`\exp I_n`$, where $`I_i`$ denotes its total log likelihood against Q up to position i on this string. This is a probability law, by the product output property in §3. More precisely, for **each block**, conditional on any incoming path of positive likelihood and with its sign prescribed, the expectation over its unexposed tree of the block likelihood ratio on any specified block string is one. This follows by dividing its output probability by $`Q^{\otimes m}`$. Successive blocks can therefore be integrated from the end. In particular the tilt is generated one block at a time. We make no assertion that the future likelihood ratio has conditional mean one at an arbitrary input history strictly inside a block.

Draw the whole output string with law $`Q^{\otimes n}`$, then two independent trees given the string under this tilt. Equivalently, at block boundaries we may draw fresh common Q outputs and the two independent posterior branches in that block conditional on the outputs and the incoming histories. Conditional on both incoming histories the two block score increments $`S_m,S'_m`$ have the respective true marginal laws of §3. In particular both have mean zero, variance m, and subgaussian tails on scale $`\sqrt m`$, uniformly by bounded centered summands. Their covariance equals the expected product of their conditional means $`M_m,M'_m`$. Since the increments in (8) are martingale differences on the same output filtration under the product law, only terms at the same step survive. At a step with neither reset the inner product is $`\|\bar b\|_2^2=\rho+O_W(\delta)`$, independently of the two signs; at all other steps it is bounded. By (9),

```math
  \mathbb E[S_m S'_m\mid\text{incoming histories}]
                         =\rho m+O_W(m^{1-\nu}).                  \tag{11}
```

The small error is required on each incoming pair, not merely after averaging the entire experiment.

### 5. A square bound for the tilt

For the process of block-end pairs just defined let $`R,R'`$ be the total normalized score sums (sums of U) with arbitrary deterministic shifts. We claim for any rectangle with sides of length at most a fixed constant,

```math
          \Pr\{(R,R')\text{ ends in this rectangle}\}\ll_W n^{-1},  \tag{12}
```

where the constant also allows the side bound. The assertion is at the last block end; the block lengths are chosen using the prescribed terminal time n.

Translate the rectangle center to the origin. Write $`w(u)=1/(1+u^2)`$ and let G be a centered two-dimensional Gaussian of covariance
$`\Sigma=\left(\begin{smallmatrix}1&\rho\\\rho&1\end{smallmatrix}\right)`$,
which is positive definite by (C). Use the function

```math
      H_t(z)=\mathbb E\big[w(z_1+\sqrt t G_1) w(z_2+\sqrt t G_2)\big],
        \qquad e_t=\sqrt{\log(2+t)/(1+t)}.
```

Then $`H_t\ll_W(1+t)^{-1}`$ by integration and the density bound. For partial derivatives of order j from one to three,

```math
                         |\partial^j H_t(z)|\ll_W e_t^j H_t(z).    \tag{13}
```

For $`t<1`$ differentiate the two weights. Otherwise differentiate the Gaussian kernel: the inserted polynomial of degree j in the underlying standard normal vector is bounded by $`C_W\log^{j/2}(2+t)`$ on a ball of radius $`\sqrt{40\log(2+t)}`$, with prefactor $`t^{-j/2}`$. The complementary integral before this prefactor is $`O_W(H_t(z))`$: each weight ratio upon a shift u is between $`1/[2(1+u^2)]`$ and $`2(1+u^2)`$, so the product can grow by $`O_W((1+t)^2(1+|G|)^4)`$ relative to the weight at z, while its expectation is at least $`c_W(1+t)^{-2}`$ times that weight. This proves (13). In particular shifts by u cost at most a factor $`\exp(C_W e_t |u|)`$.

Write $`\Delta=(S_m,S'_m)`$ for a block increment with $`m=\lceil\sqrt t\rceil`$. Compare $`H_{t-m}(z+\Delta)`$ with $`H_{t-m}(z+\sqrt m G)`$ in conditional expectation at the block start. At large t the linear terms cancel, and the quadratic error is $`O_W(m^{1-\nu}e_t^2 H_{t-m}(z))`$ by (11). The two third-order remainders cost $`O_W(m^{3/2} e_t^3 H_{t-m}(z))`$ by (13), since $`\sqrt m\,e_t`$ is bounded and both laws have subgaussian tails on that scale $`\sqrt m`$. Also $`H_{t-m}(z)\ll_W H_t(z)`$ by integrating the lower shift bound on a fixed Gaussian ball. Thus

```math
  \mathbb E[H_{t-m}(z+\Delta)\mid\text{incoming histories}]
   \le H_t(z)\big(1+C_W m^{1-\nu} e_t^2+C_W m^{3/2}e_t^3\big).      \tag{14}
```

For bounded t increase the constant using bounded block increments and the elementary ratio bounds on w. The multiplicative costs above one are summable along the blocks, uniformly in n. Indeed in $`r\le t<2r`$ there are $`O(\sqrt r)`$ such starts, giving
$`O_W(r^{-\nu/2}\log(2r)+r^{-1/4}\log^{3/2}(2r))`$
per dyadic band. Iterate (14) and use the initial bound for $`H_n`$. The terminal weight is bounded below on the translated rectangle. This proves (12).

### 6. Choosing signs and decoding

Take $`\tau=\log(M/d)-(\log n)/2`$, $`s=(nC-\tau)/\sqrt V`$ and start the normalized score at s:

```math
                 R_i=s+(I_i-iC)/\sqrt V .
```

Use sign + in §3 if the magnitude of the score at the block start is at least $`\sqrt t`$, and sign − otherwise. The terminal event $`R_n\ge0`$ is $`I_n\ge\tau`$.

We verify the quality of the true score for individual trees up to a small average absolute error. Define

```math
  L_t(u)=t^{-3/2}((u/\sqrt t)^2-1)\varphi(u/\sqrt t),\qquad
                 g_t(u)=\max(\lambda_- L_t(u),\lambda_+ L_t(u)).
```

For every realized tree, the true normalized increments have conditional mean zero, conditional variance one and a fixed bound. Write $`\mathbb E_{\rm ch}`$ for expectation under its true channel and $`t_i=n-i+1`$. By [A, (5)–(6)], or [S, §§2–3], its threshold probability is

```math
 \Phi(s/\sqrt n)+\tfrac16\sum_i
      \mathbb E_{\rm ch} k_{x_i}L_{t_i}(R_{i-1})+O_W(n^{-1/2}).     \tag{15}
```

Replacing the product in (15) by $`g_{t_i}(R_{i-1})`$ gives the right side of (4) to error $`O_W(n^{-1/2})`$. This last evaluation of the test holds for every tree, whether or not individual rows realize the averages (2).

First replace $`k_{x_i}`$ by the mean under the input law at its node. As in [A, §5] the expected absolute error of the ith term after averaging the channel is at most $`C_W t_i^{-3/2}p_*^{(i-1)/2}`$, where $`p_*=\max_{x,y}W_x(y)<1`$ by (1). Given preceding levels the centered draws are independent at distinct nodes, and the sum of squares of the reach probabilities is bounded by their maximum $`p_*^{i-1}`$. This gives the claim by the conditional second moment. The sum costs $`O_W(n^{-3/2})`$.

For the remaining comparison work in the ensemble and true channel, bounding expected absolute discrepancies. Within a block freeze both tests at the starting score u and remaining time t. At large t and displacement v the variation of either test is at most

```math
 C_W t^{-3/2}(|v|/\sqrt t+m/t)(1+|v|/\sqrt t)^4(1+|u|/\sqrt t)^{-4},
```

by the derivatives of L and the maximum rule. Conditional displacement moments of order j cost $`O_{j,W}(m^{j/2})`$ by bounded centered increments. For $`t\le n/2`$ the expectation of the final factor is $`O_W(\sqrt{t/n})`$ by the unit interval bound [S, (7)] at the starting time. Thus the freezing cost for the block is $`O_W((m/t)\sqrt{m/t}/\sqrt n)`$. For the frozen tests (10) bounds the remaining discrepancy, conditional on the incoming history, by $`C_W m^{1-\nu}|L_t(u)|`$; indeed $`g_t(u)=\lambda_\sigma L_t(u)`$. This costs $`O_W(m^{1-\nu}/(t\sqrt n))`$ after averaging. Both estimates sum to $`O_W(n^{-1/2})`$ by the dyadic count of block starts in §5. Bounded remaining t use the unit interval estimate directly and $`t>n/2`$ use $`O_W(t^{-3/2})`$ per slot. Altogether the expected absolute difference of the true threshold probability from the target in (4) without its error term is $`O_W(n^{-1/2})`$.

Finally draw 2M independent trees by this rule; the threshold is still the one for M. Decode by the d largest log likelihoods, breaking ties by fixed order. For a fixed output string use

```math
 A_j=\mathbb E_{\rm tree} e^{I_n}
            {\bf1}_{\tau+j\le I_n<\tau+j+1},\qquad j=0,1,\ldots .
```

By §4 these are posterior probabilities. By (12),
$`\mathbb E_{Q^{\otimes n}} A_j A_k\ll_W n^{-1}`$
uniformly in j and k, using sides of length $`1/\sqrt V`$. Under the true experiment with a random tree the joint probability of a particular string and interval j is $`Q^{\otimes n}(y^n) A_j`$. An independent competing tree at that string has probability at most $`\sum_{k\ge j}e^{-\tau-k}A_k`$ to reach $`\tau+j`$. Counting competitors and dividing by d bounds the cost of missing a list position above threshold, averaged over the construction, by

```math
    \frac{2M}{d}e^{-\tau}\sum_{k\ge j\ge0}e^{-k}
                     \mathbb E_{Q^{\otimes n}}A_j A_k\ll_W n^{-1/2}.
```

Add this loss to the absolute threshold discrepancy for each message. Fix trees with average cost at most the resulting bound and keep M messages with cost at most twice that bound. Deleting competitors cannot hurt these messages, so (4) holds even for minimum success. Inversion at a fixed interior probability gives the size assertion.

### 7. A nonzero projection that cannot be removed by changing optimizers

Take as first channel the positive 28-input, 27-output channel of [A, §7], with parameters $`C_1,V_1`$ and $`\beta_1=4(\log2)\varphi(1)/1155`$. Its attainable normalized skewness range is nontrivial; its available rows affinely span the output hyperplane. The second channel has a binary input, and outputs an independent fair flag J and a bit equal to the input flipped with probability $`p_J`$ given J. Take $`p_0=1/4,\ p_1=1/3`$. With uniform output reference on the four outcomes, the information has the same law on both rows; let its mean and variance be $`C_2,V_2>0`$. The uniform input realizes this reference. Its conditional information mean given the flag and bit depends only on the flag and equals

```math
        c_J=\log2+p_J\log p_J+(1-p_J)\log(1-p_J).
```

The two values are different.

Use the product channel and product reference Q. The row means and variances add. The third central moments also add by independence within each row. Any input law realizing Q has marginal laws realizing the two references, and either first-channel optimizer can be used with independent uniform second input. Hence these product laws are optimizers in (2), and the bonus in (4) is exactly

```math
                           \frac{V_1}{V_1+V_2}\beta_1 .
```

For these laws the $`l(P)`$ of (3) is the sum of a centered function of the first output and $`b=(c_J-C_2)/\sqrt{V_1+V_2}`$. The first function is orthogonal to $`\mathcal N`$ by (5) for the first channel, extending its signed input by the independent uniform second input. The second belongs to $`\mathcal N`$ because every row has the same fair flag. Thus (C) holds, with $`0<\|b\|_2^2\le V_2/(V_1+V_2)<1`$.

In fact no capacity-achieving input law, even a dependent one, can have zero projection here. For every input pair the conditional mean of the total normalized information given J equals b, so its inner product with b is $`\|b\|_2^2>0`$ under any input law. All transition probabilities in this example are positive rationals. The common observable component is not an artifact of zero entries.
