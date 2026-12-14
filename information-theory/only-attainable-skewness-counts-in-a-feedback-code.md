# Only attainable skewness counts in a feedback code
## An output test for the converse and a heat correction for the competing trees

*Research draft, fixed finite alphabets. We use the local martingale bounds in [S] below. No external verification or priority claim.*

> **导读**　各行的信息量有相同的均值、方差，能否直接用两行第三中心矩之差算出反馈的收益？不能。本文的全正有理例子里，按行算会高估整整 49.5 倍。有效的两个极值应当在实现容量的输入分布中找。上界的难处是把在小时间窗内违规的路径扣掉，同时不多付一个对数；下界则让输入分布随剩余时间和得分稍作偏移。这使得干扰码树的二次矩受控，不需要在每个输出下都保留前两个条件矩。

### 1. The two linear programs

Use natural logarithms and write $`\Phi,\varphi`$ for the standard normal distribution function and density. Let W be a discrete memoryless channel with rows $`W_x`$. Assume a positive output distribution Q and constants C and $`V>0`$ satisfy, for **every** row and on transitions of positive probability,

```math
 \iota(x,y)=\log\frac{W_x(y)}{Q(y)},\qquad
 U_x(y)=\frac{\iota(x,y)-C}{\sqrt V},\qquad
 \mathbb E_x U_x=0,\quad \mathbb E_x U_x^2=1.                        \tag{1}
```

The expectations are under $`W_x`$. Suppose the set of input laws

```math
                 \mathcal P=\{P: PW=Q\}
```

is nonempty. These are exactly the capacity-achieving input distributions: $`I(P,W)=C-D(PW\Vert Q)`$. In particular $`C>0`$, since equality to zero would force all the rows to equal Q.

Write $`k_x=\mathbb E_x U_x^3`$, and optimize **averages**, not individual rows:

```math
      \lambda_-=\min_{P\in\mathcal P}Pk,\qquad
      \lambda_+=\max_{P\in\mathcal P}Pk,\qquad
      \beta=\frac{\sqrt V\,\varphi(1)}{3}(\lambda_+-\lambda_-).      \tag{2}
```

Call x available if some member of $`\mathcal P`$ gives it positive probability. Let

```math
 \mathcal T=\{RW:R\text{ signed, supported on available letters},
                                   \ \textstyle\sum_x R(x)=0\},
 \qquad
 F(P)_y=\sum_x P(x)W_x(y)U_x(y),
```

with zero contributions at impossible transitions. For the matching feedback lower bound we assume

**(T)** There are optimizers $`P_-,P_+`$ in (2) with $`F(P_\pm)\in\mathcal T`$.

This is automatic if the available rows affinely span the probability hyperplane on the outputs, since $`\sum_y F(P)_y=0`$. It requires neither zero reverse first moment nor constant reverse second moment. In testing (T) one may average witnesses to get a law $`P_0\in\mathcal P`$ positive at every available letter; the resulting objects and the test in (T) involve only linear constraints.

Take M equiprobable messages, n uses and lists of size at most d, $`1\le d\le M`$. With noiseless feedback the input may depend on the message and all previous outputs; without it only on the message. Let $`P_{\rm s}`$ denote optimal average success or optimal minimum success over messages.

**Theorem 1.** Under (1) and nonemptiness of $`\mathcal P`$, uniformly in M and d,

```math
 P_{\rm s}\le\Phi\!\left(
  \frac{nC-\log(M/d)+(1/2+\gamma)\log n}{\sqrt{nV}}\right)
                                  +O_W(n^{-1/2}),\qquad
 \gamma=\begin{cases}\beta&\text{with feedback},\\
                       0&\text{without feedback}.
        \end{cases}                                                 \tag{3}
```

Under (T) equality holds up to the same error. Both assertions hold for deterministic codes and also if randomization is allowed. In particular under (T), for either average or maximal error and any fixed $`0<\varepsilon<1`$, the optimal size for a single decoded message satisfies

```math
    \log M^*(n,\varepsilon)=nC+\sqrt{nV}\,\Phi^{-1}(\varepsilon)
                       +(1/2+\gamma)\log n+O_{W,\varepsilon}(1).     \tag{4}
```

For context see [Wagner, Shende and Altuğ, Theorem 3](https://arxiv.org/pdf/1908.11428#page=6) on the second order with feedback at simple dispersion and [Tomamichel and Tan, Theorem 1](https://arxiv.org/pdf/1212.3689#page=5) on the third-order upper bound without feedback. Our probabilistic input is [S, §§2–3, *Buying a third-order gain with feedback*](buying-a-third-order-gain-with-feedback.md). Its coding theorem used the raw extrema of the row moments, laws supported on the extremal rows, and two reverse-moment identities. Here we bound what a code can gain from rows outside the optimizing faces and give a different competition argument.

### 2. Local tests and list misses

Here are the precise consequences of [S] that we use. For adapted increments $`X_i`$ with $`|X_i|\le B`$, conditional mean zero and conditional second moment one, write

```math
 R_i=s+\sum_{j\le i}X_j,\qquad
 \kappa_i=\mathbb E_{i-1}X_i^3,\quad t_i=n-i+1,\quad
 h(v)=(v^2-1)\varphi(v),\quad L_t(u)=t^{-3/2}h(u/\sqrt t).
```

The shift s is arbitrary and $`R_0=s`$. Constants in this paragraph depend only on B, increased to contain all row values of $`|U_x|`$. Every interval of length one has mass $`O((1+i)^{-1/2})`$ under $`R_i`$, by [S, (7)]. Also [S, (12)] gives

```math
 \Pr\{R_n\ge0\}
   =\Phi(s/\sqrt n)+\tfrac16\sum_i\mathbb E\,\kappa_i L_{t_i}(R_{i-1})
                                     +O(n^{-1/2}).                 \tag{5}
```

Put $`g_t(u)=\max(\lambda_- L_t(u),\lambda_+ L_t(u))`$. Then

```math
 \tfrac16\sum_i\mathbb E g_{t_i}(R_{i-1})
        =\frac{\beta}{\sqrt{nV}}\varphi(s/\sqrt n)\log n
                                     +O(n^{-1/2}).                 \tag{6}
```

Indeed [S, (8),(13)] apply to the test $`\max(\lambda_- h,\lambda_+ h)`$, whose integral is $`2\varphi(1)(\lambda_+-\lambda_-)`$. Its expected value at $`R_{i-1}/\sqrt{t_i}`$ for $`t_i\le n/2`$ is that integral times $`\sqrt{t_i/n}\varphi(s/\sqrt n)`$, to error $`O(t_i/n+n^{-1/2})`$. Multiply by $`t_i^{-3/2}`$ and sum; earlier times cost $`O(n^{-1/2})`$ by the supremum bound. Importantly, (6) does **not** require the $`\kappa_i`$ to lie between the $`\lambda_\pm`$. For deterministic $`\kappa_i`$ the correction in (5) costs only $`O(n^{-1/2})`$, by using h itself with integral zero. In general the normal approximation costs $`O(\log(2n)/\sqrt n)`$, by taking the two constant endpoints $`\pm B^3`$ in the test and also reflecting the process. These bounds apply conditionally after any fixed prefix, with the future length in place of n.

For a deterministic feedback code, sample the message uniformly, include it in the initial history and use the true channel. Let $`x_i`$ be the chosen letters, $`Z_j=\sum_{i\le j}\iota(x_i,Y_i)`$ the log likelihoods of the true message against independent outputs with law Q, and set

```math
   \tau=\log(M/d)-\tfrac12\log n,\quad
   s=(nC-\tau)/\sqrt V,\quad X_i=U_{x_i}(Y_i).
```

Thus $`R_n=(Z_n-\tau)/\sqrt V`$, and $`\kappa_i=k_{x_i}`$. Write A for successful list decoding and

```math
                  D=\Pr\{R_n\ge0,\ A^c\}.
```

For any output event E and $`v\ge0`$,

```math
 \Pr(A,\ R_n\le v,\ Y^n\in E)
         \le n^{-1/2}e^{v\sqrt V}\,Q^{\otimes n}(E).                \tag{7}
```

Sum over the list at each output: each likelihood ratio is at most $`e^{\tau+v\sqrt V}`$ on the tested event. In particular

```math
                \Pr(A)\le\Pr\{R_n\ge0\}-D+n^{-1/2}.                \tag{8}
```

Without feedback take the deterministic third-moment conclusion after fixing the message and average. This proves the upper bound in (3) without feedback.

### 3. Charging an inadmissible local average

It remains to show for the feedback code that

```math
  \sum_i\mathbb E\big[k_{x_i} L_{t_i}(R_{i-1})-g_{t_i}(R_{i-1})\big]
                              \le D+O_W(n^{-1/2}).                 \tag{9}
```

Any fixed coefficient at most 6 in front of D would suffice. Linear programming duality supplies a channel constant K such that for every input law P,

```math
 \lambda_- - K\|PW-Q\|_1\le Pk\le\lambda_+ + K\|PW-Q\|_1 .
```

For instance the upper dual gives a vector a on the outputs with $`W_xa\ge k_x`$ for all x and $`Qa=\lambda_+`$; use its maximum absolute entry. The mass-one constraint is implicit in $`PW=Q`$. Use the analogous dual for the lower endpoint.

Consider complete dyadic bands $`r\le t_i<2r`$ with $`2r\le n/2`$ and r at least a sufficiently large fixed power of two. Omitted large times have $`t_i\gg n`$, so cost $`O_W(n^{-1/2})`$ in absolute value by the supremum bound. Omitted small times have bounded $`t_i`$, so cost the same by the unit interval bound and Gaussian decay. Split each band, in forward order, into blocks of lengths $`\ell\asymp r^{4/5}`$, by joining a final short block to its neighbor. Use u for $`R_{i-1}`$ just before the block and $`t_0`$ for its first remaining time.

**Freeze the test.** In a block replace $`L_{t_i}(R_{i-1}),g_{t_i}(R_{i-1})`$ by $`L_{t_0}(u),g_{t_0}(u)`$. The total absolute cost per band in expectation is $`O_W(r^{-1/10}/\sqrt n)`$. Indeed for either test the difference at displacement b is bounded by

```math
 C_W r^{-3/2}\big(|b|/\sqrt r+\ell/r\big)
                  (1+|b|/\sqrt r)^4(1+|u|/\sqrt r)^{-4}.
```

Use the derivatives of L in position and time and the Lipschitz bound for a maximum. Conditional on the history at the start, bounded martingale increments give $`\mathbb E|b|^j\ll_{j,W}\ell^{j/2}`$ for each fixed $`j>0`$ by the exponential tail bound. The expectation of the last factor is $`O_W(\sqrt{r/n})`$ by the unit interval bound. This proves the cost on summing r terms.

**Separate output discrepancies.** Let $`\bar P`$ be the realized empirical input law in this block. The frozen sum in the block equals $`\ell(\bar P k\, L_{t_0}(u)-g_{t_0}(u))`$. Where $`\|\bar P W-Q\|_1\le r^{-1/10}`$ it is bounded above by $`K\ell r^{-1/10}|L_{t_0}(u)|`$, summing in expectation to $`O_W(r^{-1/10}/\sqrt n)`$ per band. Also on

```math
                  |u|>\tfrac1{20}\sqrt{r\log r}
```

the total absolute cost in the band is $`O_W(r^{-c}/\sqrt n)`$ for some fixed $`c>0`$, by summing the Gaussian tail of the test on unit intervals. The probability of the complementary central start is $`O_W(\sqrt{r\log r}/\sqrt n)`$.

Given the starting history, except with probability $`O_W(e^{-c_W r^{1/5}})`$, the block displacement has magnitude at most $`\sqrt r`$ and the empirical output law $`\widehat Q`$ satisfies $`\|\widehat Q-\bar P W\|_1\le r^{-1/10}/2`$. Apply the bounded martingale inequality to the score and to each output indicator minus its predictable probability; one must not condition on the realized input type. On central starts the cost of these exceptions in a band is summably small times $`1/\sqrt n`$, using the start probability.

**Continue the true process.** What remains in each block is an event E measurable at its end: a central start, displacement at most $`\sqrt r`$, and $`\|\widehat Q-Q\|_1>r^{-1/10}/2`$. We may enlarge to this event, charging $`C_W\ell r^{-3/2}`$ on it. The number j of future slots is between $`r-1`$ and $`2r`$, and the position now has magnitude at most $`\sqrt r(1+\sqrt{\log r}/20)`$. Uniformly on E the conditional probability that $`0\le R_n\le\sqrt r`$ is at least $`c_W r^{-1/8}`$. In the Gaussian of variance j the standardized interval has length bounded below and both ends have absolute value at most $`3+\sqrt{\log r}/10`$ for large r. The $`O_W(\log(2r)/\sqrt r)`$ error at its two endpoints is negligible.

On this terminal interval a miss costs D. A success can be charged by (7) to the **output** discrepancy only, whose probability under independent Q outputs is at most $`C_W e^{-c_W r^{3/5}}`$. Thus

```math
  c_W r^{-1/8}\Pr(E)
          \le D+C_W n^{-1/2}\exp(\sqrt{rV}-c_W r^{3/5}).            \tag{10}
```

The test is on a deterministic block of outputs; neither the initial position nor the conditional input law has to be known to the decoder. Summing the charges $`C_W\ell r^{-3/2}\Pr(E)`$ over this band now costs at most $`C'_W r^{-3/8}(D+n^{-1/2})`$. Start the dyadic sum sufficiently late that the total coefficient of D is at most one. This proves (9), even though D was reused in many blocks.

Combining (5)–(9) proves the feedback converse in (3): the correction in (6) can be moved into the argument of $`\Phi`$ at cost $`O_W(\log^2 n/n)`$. Random tapes may be fixed before the average converse; minimum success is no greater than average success.

### 4. Correcting a tilted tree

Assume (T). We give the rule for drawing a tree. Unlike a policy choosing only between $`P_-`$ and $`P_+`$, it need not produce the output law Q at each node. In return we will get an integrated square bound at the competing-message threshold.

Use

```math
 w(u)=\frac{1}{1+u^2},\qquad
 f_t(u)=\mathbb E w(u+\sqrt t\,G),\qquad
 e_t=\sqrt{\frac{\log(2+t)}{1+t}},\qquad G\sim N(0,1).
```

Uniformly for real $`t\ge0`$ and $`1\le j\le3`$,

```math
  \sup_u f_t(u)\ll(1+t)^{-1/2},\qquad
                  |f_t^{(j)}(u)|\ll_j e_t^j f_t(u).                \tag{11}
```

The first bound follows by integration, or trivially at small t. For the second, when $`t\ge1`$ differentiate the Gaussian kernel. This gives $`t^{-j/2}`$ times the expectation with a Hermite polynomial of degree j inserted. On $`|G|\le\sqrt{20\log(2+t)}`$ this polynomial has size $`O_j(\log^{j/2}(2+t))`$. The tail costs $`O_j(f_t(u))`$ before multiplication by $`t^{-j/2}`$: use

```math
       \frac{w(u)}{2(1+v^2)}\le w(u+v)\le2(1+v^2)w(u)
```

with $`v=\sqrt t G`$, and $`f_t(u)\gg w(u)/(1+t)`$. For smaller t differentiate w itself. The first derivative bound gives $`f_t(u+v)/f_t(u)\le\exp(C e_t|v|)`$; the heat equation and the second bound give $`f_{t-1}(u)/f_t(u)=1+O(e_t^2)`$ for integral $`t\ge1`$.

Choose a law $`P_0\in\mathcal P`$ positive on all available letters and signed rows $`D_\pm`$ supported there, of total mass zero, such that $`D_\pm W=F(P_\pm)`$. At a node of score u with t slots left choose $`\sigma=+`$ for $`|u|\ge\sqrt t`$ and $`\sigma=-`$ otherwise. For all sufficiently large t use

```math
 \begin{split}
 d_t(u)&=f'_{t-1}(u)/f_{t-1}(u),\\
 P(u,t)&=(1-Ke_t)P_\sigma+Ke_t P_0-d_t(u)D_\sigma .              \tag{12}
 \end{split}
```

Here K is a sufficiently large channel constant: by (11) the second term covers the entire signed adjustment, and the cutoff on t is then taken sufficiently large. The law has total mass one. At bounded t use $`P_0`$ instead. In all cases

```math
                       P(u,t)k=\lambda_\sigma+O_W(e_t).             \tag{13}
```

For fixed u and t form the following function of the next output:

```math
 B_{u,t}(y)=\sum_x P(u,t)(x)\frac{W_x(y)}{Q(y)}
                       \frac{f_{t-1}(u+U_x(y))}{f_t(u)} .
```

Ignore zero transitions. We claim

```math
  B_{u,t}(y)=1+O_W(e_t^2),\qquad
  \mathbb E_Q B_{u,t}=1+O_W(e_t^3),\qquad
  \mathbb E_Q B_{u,t}^2\le1+C_W e_t^3.                             \tag{14}
```

For the first identity Taylor expansion through degree one gives

```math
 B_{u,t}(y)=\frac{f_{t-1}(u)}{f_t(u)}
   \frac{(P(u,t)W)_y+d_t(u)F(P(u,t))_y}{Q(y)}+O_W(e_t^2).
```

In (12), $`P(u,t)W=Q-d_t(u)F(P_\sigma)`$ while $`F(P(u,t))=F(P_\sigma)+O_W(e_t)`$, giving the cancellation. For the mean expand through degree two **after** summing against Q. Each fixed input x has exactly the first two moments of G in (1), and $`\mathbb E f_{t-1}(u+G)=f_t(u)`$. The remainder after division by $`f_t(u)`$ is $`O_W(e_t^3)`$ by (11) with the shift estimate, since even $`\mathbb E|G|^3 e^{C|G|}`$ is finite. The bounded final values of t are covered by increasing constants. Squaring $`1+(B_{u,t}-1)`$ gives the last bound in (14).

### 5. Competition and removal of bad messages

Draw 2M independent trees using (12), with s and $`\tau`$ still calculated for M. At each node the score u is the current $`R_{i-1}`$, and $`t=t_i`$. Draw freshly at different nodes given their ancestors, using any rule after impossible prefixes. Decode by the d largest scores $`Z_n`$, breaking ties by fixed order.

For a fixed output prefix $`y^i`$ put

```math
       \Gamma_i(y^i)=\mathbb E_{\rm tree}
                              e^{Z_i} f_{n-i}(R_i).
```

Impossible paths give zero. Given a prefix $`y^{i-1}`$, the ratio $`\Gamma_i/\Gamma_{i-1}`$ as a function of the next y is a convex combination of the $`B_{u,t}`$, with weights proportional to $`e^{Z_{i-1}}f_t(u)`$ under the tree law. These weights do not depend on y. If the denominator vanishes, every continuation vanishes. Jensen's inequality and (14) therefore give

```math
 \mathbb E_{Q^{\otimes n}}\Gamma_n^2
   \le f_n(s)^2\prod_{t=1}^n(1+C_W e_t^3)\ll_W n^{-1},             \tag{15}
```

since $`\sum_{t\ge1} e_t^3<\infty`$. This calculation neither normalizes $`e^{Z_n}`$ separately on each output string nor assumes a reverse martingale for its increments.

On a fixed whole output string put, for $`j=0,1,\ldots`$,

```math
   A_j=\mathbb E_{\rm tree}\big[e^{Z_n}
                     {\bf1}_{\tau+j\le Z_n<\tau+j+1}\big].
```

Since $`f_0=w`$ and $`R_n=(Z_n-\tau)/\sqrt V`$, one has $`A_j\le C_W(1+j)^2\Gamma_n`$. For the transmitted random tree the joint probability of this string and this interval is $`Q^{\otimes n}(y^n) A_j`$. An independent competitor has, at the same string, probability at most

```math
   \sum_{k\ge j} e^{-\tau-k} A_k
                  \le C_W e^{-\tau-j}(1+j)^2\Gamma_n
```

of scoring at least $`\tau+j`$. Thus by counting competitors and dividing by d, the expected probability of a list miss above threshold is at most

```math
  C_W \frac Md e^{-\tau}
       \mathbb E_{Q^{\otimes n}}\Gamma_n^2
             \sum_{j\ge0}(1+j)^4 e^{-j}\ll_W n^{-1/2}.             \tag{16}
```

We need the true-message threshold probability to be high not just in mean: an average success bound with fixed nonzero error alone would not allow deletion of half the code at our precision. Fix a realized tree and apply (5) to its true process. In the ith term replace $`k_{x_i}`$ by $`P(u,t)k`$ at every node. The expected **absolute** cost over trees, including the averaging over true output prefixes in that term, is at most

```math
                  C_W t^{-3/2}\rho^{(i-1)/2},
         \qquad \rho=\max_{x,y} W_x(y)<1 .
```

Indeed condition on all preceding levels. The differences at distinct nodes have independent centered draws, and are multiplied by the reach probabilities of the nodes and by $`L_t(u)`$. The reach probabilities sum to one and are at most $`\rho^{i-1}`$ each. Use the conditional second moment. The strict inequality for $`\rho`$ follows from positive variance on every row. Summing costs $`O_W(n^{-3/2})`$.

By (13), replacing the result by $`g_t(u)`$ costs at most $`C_W e_t |L_t(u)|`$ pointwise. For $`t\le n/2`$ the unit interval bound gives $`\mathbb E|L_t(R_{i-1})|\ll_W 1/(t\sqrt n)`$ for each tree, and $`\sum e_t/t<\infty`$; larger t use the supremum. Thus (5)–(6) give expected absolute deviation $`O_W(n^{-1/2})`$ from the right side of (3) without its error term. Add the loss (16). Fix a realization with the average of these two nonnegative costs no greater than the resulting bound. At least M messages have individual cost at most twice that bound. Keep them; deleting competitors cannot hurt their list positions. This proves the feedback lower bound even for minimum success.

### 6. Independent strings

Condition (T) implies the following weaker condition sufficient here: under $`P_0(x)W_x(y)`$ some output has positive conditional variance of U given that output. Indeed, otherwise $`U_x(y)=v_y`$ at every positive transition from an available x. The mean-zero constraint gives $`W_x v=0`$ for all such x. But $`F(P_\sigma)v=\sum_y Q(y)v_y^2=1`$, contradicting $`F(P_\sigma)\in\mathcal T`$.

Draw 2M independent strings with independent letters of law $`P_0`$, and use the same threshold and lists. Now on each fixed output string the tilt by $`e^{Z_n}`$ is a probability law, a product with factors $`P_0(x)W_x(y_i)/Q(y_i)`$. Choose an output $`y_0`$ with positive conditional variance. Except on a set of $`Q^{\otimes n}`$-probability $`O_W(e^{-c_W n})`$ there are at least $`nQ(y_0)/2`$ occurrences. Condition under the tilt on the letters at the other positions. The remaining scores are independent, identically distributed with positive variance. Center and scale and apply the unit interval bound of §2, covering any fixed bounded interval by finitely many unit intervals. Thus each $`A_j\ll_W1/\sqrt n`$ off the exceptional set, while always $`A_j\le1`$. Summing as in (16) gives $`O_W(n^{-1/2})`$. Every fixed string has the required threshold probability by the deterministic third-moment case of (5). The same deletion proves (3) without feedback, and inversion of the normal distribution at a fixed interior probability gives (4), by bracketing log size with sufficiently large constant shifts.

### 7. A positive channel with a strict loss from the raw row formula

Index the 27 outputs cyclically from zero. The first 27 rows are cyclic shifts of

```math
             L=(8^{[7]},2^{[20]})/96
```

where brackets denote repetitions. Call the row whose seven large entries start at i the row $`L_i`$. Include just **one** further row

```math
                     H=(16,4^{[18]},1^{[8]})/96 .
```

Take Q uniform. As in [S, §6], the entries are $`2^{-j}/6`$; under either row the random j has mean $`11/6`$, variance $`35/36`$, and third raw moment $`71/6`$ for L and $`68/6`$ for H, by summation. Hence

```math
 C=\log(27/6)-(11/6)\log2,\quad V=(35/36)(\log2)^2,\quad
                 k_H-k_L=(\log2)^3/(2V^{3/2}).
```

The $`L_i`$ are linearly independent: subtract adjacent coordinates of a zero combination to obtain equality of coefficients seven apart, hence equality of all since 7 is coprime to 27, and then zero. They average to Q and are available, so (T) is automatic. The unique signed expression $`H=\sum_i c_i L_i`$ is

```math
 6c_i=\begin{cases}
 11&i=0,7,14,21,\\
 -4&i=6,13,19,20,26,\\
 -1&\text{otherwise}.
 \end{cases}
```

Indeed $`\sum c_i=1`$ and $`96 H_j=2+\sum_{i=j-6}^j 6c_i`$ with cyclic indices, here using j as a position. If an optimizing input for capacity assigns mass b to H, it must therefore assign $`1/27-bc_i`$ to $`L_i`$. The exact range is

```math
                  0\le b\le2/99 .
```

Thus the actual bonus is

```math
             \beta=\frac{2}{99}\frac{6\log 2}{35}\varphi(1)
                   =\frac{4\log 2}{1155}\varphi(1).
```

Only a fraction $`2/99`$ of the raw row prediction survives, despite full support, a common variance and availability of every input.

Even the first reverse-moment identity fails at the upper optimizer. For each low row the vector with coordinates $`L_i(y)U_{L_i}(y)`$ is a fixed scalar times $`L_i-Q`$: there are just two coordinate values and the vector has sum zero. If $`F(P_+)=0`$, the high row would obey the identical scalar relation since $`P_+ W=Q`$ and $`b>0`$. This is impossible at its three different probabilities by strict convexity of $`w\mapsto w\log w`$. Thus using a tangent correction rather than demanding vanishing reverse moments has an effect even for this explicit rational example.
