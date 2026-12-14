# Rearranging rows changes the value of feedback
## Two positive rational channels with identical row information laws

*Research draft. The local martingale input is [S] below. No external verification or priority claim.*

> **导读**　两张信道表都是 54 行、54 列。第一张表的每一行各自重排一下，就得到了第二张。每一行的信息量分布不变，容量、色散、容量最优输入能实现的整段偏度范围也不变。不用反馈时，两张表的最优消息数只差常数因子。用反馈时，它们却相差至少一个正幂。原因在输出里的一枚公平硬币：它在每一行都公平，但与得分的关系变了。如果编码器想把偏度收益吃满，在临界得分的那些路径上，硬币记录就会在许多时间尺度上留下可辨别的信号，译码器不可能把它们大都列对。第二张表仍有严格正的反馈收益；本文不求出它的精确指数。

### 1. Two tables

Use natural logarithms and let $`\Phi,\varphi`$ be the standard normal distribution function and density. The inputs are pairs consisting of a type, low or high, and a cyclic shift in $`\mathbb Z/27\mathbb Z`$. The outputs are pairs consisting of a flag $`+1`$ or $`-1`$ and a position in the same cyclic group. In each of the following cells the numbers are **numerators over 192**, brackets indicate repetitions, and the input shift rotates both lists by the same number of positions:

```math
\begin{array}{c|cc}
 &+1&-1\\ \hline
 \text{low, either table}&8^{[7]},2^{[20]}&8^{[7]},2^{[20]}\\
 \text{high, table A}&16,4^{[18]},1^{[8]}&16,4^{[18]},1^{[8]}\\
 \text{high, table B}&16^{[2]},4^{[13]},1^{[12]}&4^{[23]},1^{[4]}
\end{array}                                                         \tag{1}
```

Both flags have probability one half at every input. Denote the uniform output law by Q. Within either type, choosing a uniform shift induces Q. Write $`W_x`$ for a row in the table in use. The row information, normalized information and row skewness are

```math
 I(x,y)=\log(W_x(y)/Q(y)),\qquad
 U_x(y)=(I(x,y)-C)/\sqrt V,\qquad k_x=\mathbb E_x U_x^3 ,
```

where $`\mathbb E_x`$ uses $`Y\sim W_x`$.

Each entry is $`2^{-j}/12`$; under a draw from a row, j has mean $`11/6`$, variance $`35/36`$ and third raw moment $`71/6`$ on a low row or $`68/6`$ on a high one, by direct summation. Thus all rows have the same information mean and variance

```math
       C=\log(27/6)-(11/6)\log 2,\qquad V=(35/36)(\log 2)^2 .
```

For any input law P the mutual information is $`C-D(PW\Vert Q)`$. Hence C is capacity, and the two tables have the same full range $`[k_-,k_+]`$ of $`Pk`$ over capacity-achieving inputs. Here the endpoints are the low and high row values, with

```math
  k_+-k_-=\frac{(\log 2)^3}{2V^{3/2}}>0,\qquad
  \beta=\frac{\sqrt V\,\varphi(1)}3(k_+-k_-)
                         =\frac{6\log 2}{35}\varphi(1).
```

The difference comes from the joint law with the flag F. For table B, and $`\chi_x`$ the indicator of a high row,

```math
                  \mathbb E_x[F U_x]=c\chi_x,\qquad
                  c=\frac{\log 2}{4\sqrt V}>0.                     \tag{2}
```

Indeed on high rows the two conditional means of j are $`152/96`$ and $`200/96`$ respectively. For table A the covariance is always zero.

Consider n uses of the discrete memoryless channel and M equiprobable messages, with a decoder listing at most d messages. With feedback the input may depend on past outputs and the message, without feedback only on the message. Use either average or maximal error. Let $`M^*`$ denote the optimal size for the given channel, regime, list size and fixed error bound $`0<\varepsilon<1`$, and put

```math
        B_n=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)+\tfrac12\log n .
```

Randomization is allowed but not needed in the constructions.

**Theorem 1.** Without feedback both tables have $`\log(M^*/d)=B_n+O_\varepsilon(1)`$. With noiseless feedback, uniformly in $`d\ge1`$,

```math
\begin{split}
 \log(M^*_{\rm A}/d)&=B_n+\beta\log n+O_\varepsilon(1),\\
 B_n+\beta_0\log n-O_\varepsilon(1)
       &\le \log(M^*_{\rm B}/d)
        \le B_n+(\beta-\delta_\varepsilon)\log n
\end{split}                                                         \tag{3}
```

for all sufficiently large n. Here $`\delta_\varepsilon>0`$ and one may take $`\beta_0=\beta^2/(16c^2)>0`$.

Our input is [S, *Buying a third-order gain with feedback*](buying-a-third-order-gain-with-feedback.md). In table A the uniform shifts in each type have the reverse-moment property of [S, (2)]: given the output, the conditional law of j is just its original row law. So [S, Theorem 1] gives its assertions in (3) and without feedback. For table B without feedback use that same lower construction with only the low rows, unchanged, and the no-feedback converse of [S, §4], which needs only the constant row means and variances. Its composition-free tail estimate is recalled below. The feedback bounds for B are the point of the proof. No upper or lower regularity in list size is assumed.

### 2. Losses visible in the score

Work with table B. For a fixed deterministic feedback code use the true process with the uniform message known in the initial filtration. Let $`x_i`$ be the input, $`F_i`$ the flag, $`X_i=U_{x_i}(Y_i)`$, $`\chi_i=\chi_{x_i}`$, and $`Z_i=\sum_{j\le i} I(x_j,Y_j)`$. Then $`X_i`$ is a bounded martingale difference with conditional second moment one. The flags are fair conditionally on the past, and $`\mathbb E_{i-1}X_i F_i=c\chi_i`$. Use

```math
 \tau=\log(M/d)-\tfrac12\log n,\quad s=(nC-\tau)/\sqrt V,\quad
 R_i=s+\sum_{j\le i}X_j,\quad t_i=n-i+1 .
```

In particular $`R_n=(Z_n-\tau)/\sqrt V`$. Denote successful decoding by $`\mathcal A`$ and put $`D=\Pr(R_n\ge0,\mathcal A^c)`$. For any output event E and $`v\ge0`$, summing the likelihood against $`Q^{\otimes n}`$ over at most d listed messages gives

```math
  \Pr(\mathcal A,\ R_n\le v,\ E)\le n^{-1/2}e^{\sqrt V v} Q^{\otimes n}(E),
 \qquad \Pr(\mathcal A)\le \Pr(R_n\ge0)-D+n^{-1/2}.                \tag{4}
```

Recall three uniform facts from [S, (7),(8),(11)–(13)] for a martingale with these bounds and with any starting shift. At time j unit intervals have probability $`O((1+j)^{-1/2})`$. Its distribution differs in Kolmogorov distance from the corresponding Gaussian of variance j by $`O(\log(2+j)/\sqrt j)`$, $`j\ge1`$. Further, for any fixed smooth compactly supported $`\psi`$, the expectation of $`\psi(R_j/w)`$ differs from its Gaussian expectation by $`O_\psi(1/\sqrt j)`$, uniformly in $`w\ge1`$. These statements hold also for the future process after any fixed history. The last estimate does **not** lose a logarithm.

For the sharper one-sided expansion put

```math
 h(z)=(z^2-1)\varphi(z),\quad
 L_t(u)=t^{-3/2}h(u/\sqrt t),\quad
 \chi_t^*(u)={\bf1}_{|u|\ge\sqrt t},\quad
 \mathcal L_i=\sqrt n\,\mathbb E[
       |\chi_i-\chi_{t_i}^*(R_{i-1})|\,|L_{t_i}(R_{i-1})| ] .
```

Then [S, (12),(13)] imply

```math
 \Pr(\mathcal A)\le
   \Phi(s/\sqrt n)+\frac{\beta\log n}{\sqrt{nV}}\varphi(s/\sqrt n)
       -\frac{k_+-k_-}{6\sqrt n}\sum_i\mathcal L_i
       -D+O(n^{-1/2}).                                             \tag{5}
```

Indeed the third-moment term in the expansion of the score tail is $`\sum_i\mathbb E k_{x_i}L_{t_i}(R_{i-1})/6`$. Its pointwise envelope is obtained by the indicated sign choice. The integrated envelope is the logarithmic term up to $`O(n^{-1/2})`$, and subtracting the actual term from that envelope costs exactly the displayed sum. At a fixed codeword without feedback the third moments are deterministic; the unmaximized test integrates to zero at leading order, giving $`\Pr(R_n\ge0)=\Phi(s/\sqrt n)+O(n^{-1/2})`$ in that case.

We will prove that for each fixed $`K<\infty`$, uniformly for $`|s|\le K\sqrt n`$ and all codes,

```math
                      \sum_i\mathcal L_i+\sqrt n D
                                   \ge c_K\log n                   \tag{6}
```

for all large n with $`c_K>0`$. It is not enough to bound either of these losses separately.

### 3. A flag statistic at a single scale

Fix a smooth nonnegative function $`\psi\le1`$ supported in $`(0,1)`$ with $`a_\psi=\int\psi>0`$. Set $`w=\gamma\log n`$, where $`\gamma>0`$ is any fixed constant for now. Take a power of two $`n^{1/4}\le r\le n^{1/2}`$. Define two sets of slots, the earlier I and the later J, by

```math
  I=\{i:7r/4\le t_i<2r\},\qquad J=\{j:r\le t_j<5r/4\}.
```

Write

```math
 A=r^{-1/2}\sum_{i\in I}F_i,\quad B=r^{-1/2}\sum_{j\in J}F_j,\quad
 T_r=AB,\qquad d_r=\sum_{i\in I\cup J}\mathcal L_i,\qquad
 \Psi=\psi(R_n/w).
```

All the tests $`T_r`$ are functions of the output **alone**.

**Lemma 2.** Uniformly on the stated scales and $`|s|\le K\sqrt n`$, for sufficiently large n,

```math
 \mathbb E[\Psi T_r^2]\le C w/\sqrt n,\qquad
 \mathbb E[\Psi T_r]\ge (c_K'-C_K'\sqrt{d_r})w/\sqrt n              \tag{7}
```

with $`c_K'>0`$. The constants are independent of $`\gamma`$; the threshold on n may depend on it.

We first give the estimates needed to pass the flag sums through the martingale. Write $`G_t`$ for the centered Gaussian density of variance t, $`f_t=G_t*\psi(\,\cdot\,/w)`$, and $`H(u)=(1+|u|/\sqrt r)^{-6}`$. For any time a between the start of I (just before its first input) and the end of J, and any fixed powers of the absolute values of A, B or their partial sums with the same normalization, their product P satisfies

```math
                     \mathbb E[P H(R_a)]\ll_P\sqrt{r/n}.           \tag{8}
```

This includes $`P=1`$. Indeed condition at the start of I. All those variables and the score displacement divided by $`\sqrt r`$ have bounded moments of each fixed order there, by bounded martingale concentration. The weight is at most its starting value times the sixth power of one plus the absolute normalized displacement. Average by the unit interval bound at the start. The same proof works with $`\sqrt r`$ replaced in H by $`\sqrt{r\log n}`$, at cost $`O_P(\sqrt{r\log n/n})`$.

With $`j_1=\max J`$ one can replace $`\Psi`$ in either expectation of (7) by $`f_{n-j_1}(R_{j_1})`$, at error $`o(w/\sqrt n)`$. On $`|R_{j_1}|\le C_0\sqrt{r\log n}`$ use the conditional smooth-test estimate in §2, costing $`O(1/\sqrt r)`$ times the localized moment just described, hence $`O(\sqrt{\log n}/\sqrt n)`$. Else both conditional expectations are $`O(n^{-3})`$ by Gaussian and bounded martingale tails, for $`C_0`$ large, and the flag moments are bounded. The first part of (7) follows since $`f_{n-j_1}\ll (w/\sqrt r)H`$.

We record the transfer rule for the second part. Let a smooth test $`q_i(u)`$, indexed by the number i of slots already used, satisfy $`q_{i-1}=G_1*q_i`$ on some subinterval of these slots and for $`0\le j\le3`$

```math
                    |q_i^{(j)}(u)|\le C D_0 r^{-j/2}H(u).
```

The constant can be included in $`D_0`$. With $`u=R_{i-1}`$, Taylor expansion and (2) give

```math
 \begin{split}
  \mathbb E_{i-1}q_i(R_i)&=q_{i-1}(u)+O(D_0 r^{-3/2}H(u)),\\
  \mathbb E_{i-1}F_i q_i(R_i)&=c\chi_i q_{i-1}'(u)
                                      +O(D_0 r^{-1}H(u)).          \tag{9}
 \end{split}
```

Use the first two moments for the first line, the first derivative for the second line, and $`|q_i'-q_{i-1}'|\ll D_0 r^{-1} H`$. Shifts by z in the remainder cost at most $`(1+|z|/\sqrt r)^6`$, harmless also for the Gaussian comparison.

Apply (9) to $`q_i=f_{n-i}`$ on J, with $`D_0=O(w/\sqrt r)`$ by Gaussian differentiation. Iterate the product of A, the accumulating normalized flag sum on J and $`q_i(R_i)`$. The term with the old flag sum uses the first line and the new flag uses the second divided by $`\sqrt r`$. By (8) the cumulative error is $`O(D_0 r^{-1/2}\sqrt{r/n})`$. We obtain

```math
   \mathbb E[\Psi T_r]
       =\frac c{\sqrt r}\sum_{j\in J}
           \mathbb E[A\chi_j f'_{t_j}(R_{j-1})]+o(w/\sqrt n).       \tag{10}
```

### 4. Evaluating the two insertions

Here are the details for replacing the policy in (10). For $`0<\xi<1/4`$ take a smooth even function $`b_\xi`$ with values in $`[0,1]`$, zero for $`|z|\le1-\xi`$ and one for $`|z|\ge1+\xi`$. Fix also $`D_1>3`$. Replacing $`\chi_j`$ by $`b_\xi(R_{j-1}/\sqrt{t_j})`$ in (10) costs at most

```math
 C\frac w{\sqrt n}
    \left(\sqrt{\xi+r^{-1/2}}+D_1^{-2}
                         +C_{\xi,D_1}\sqrt{d_r}\right).            \tag{11}
```

Indeed $`|f'_{t_j}|\ll (w/r)H`$. The probability of the two transition strips is $`O((\xi+r^{-1/2})\sqrt{r/n})`$ by unit intervals. Use Cauchy–Schwarz with (8) for A there. Outside $`|R_{j-1}|\le D_1\sqrt{t_j}`$ use (8) with $`A^2`$, and $`\mathbb E[H(R_{j-1});\text{outside}]\ll D_1^{-5}\sqrt{r/n}`$ by summation. On the remaining set $`|h|`$ at the normalized position is bounded below by a positive constant depending on $`\xi,D_1`$. Hence the mismatch probabilities summed over J are at most $`C_{\xi,D_1} r^{3/2}d_r/\sqrt n`$. Apply Cauchy–Schwarz over outcomes and j with the bound $`\sum_{j\in J}\mathbb E A^2 H(R_{j-1})\ll r\sqrt{r/n}`$. Multiplication by $`O(w/r^{3/2})`$ proves (11).

Put $`g_j(u)=b_\xi(u/\sqrt{t_j})f'_{t_j}(u)`$, and

```math
                         P_{ij}=G_{j-i}*g_j,\qquad i\in I,\ j\in J.
```

For each j propagate $`q_{j-1}=g_j`$ backward by Gaussian convolution to the start of I. These tests obey (9) with $`D_0=O_\xi(w/r)`$ by differentiation of $`g_j`$ followed by convolution; Gaussian shifts of variance at most $`2r`$ cost a bounded factor for H. Apply (9) to the accumulating flag sum on I, held fixed from its end up to $`j-1`$. Its initial value is zero. Thus

```math
 \mathbb E[A g_j(R_{j-1})]
     =\frac c{\sqrt r}\sum_{i\in I}\mathbb E[\chi_i P_{ij}'(R_{i-1})]
                    +O_\xi((w/r)r^{-1/2}\sqrt{r/n}).
```

The derivative is that at the time **before** slot i, hence the convolution length $`j-i`$. In fact $`|P_{ij}'|\ll w r^{-3/2}H`$ independently of $`\xi`$, by putting the derivative on the Gaussian across the gap $`j-i\asymp r`$.

After the sum in (10), the new error is $`o_\xi(w/\sqrt n)`$. Replace $`\chi_i`$ by the exact indicator $`\chi^*_{t_i}`$ at the starting position of its slot. This costs another (11) by the same mismatch calculation on I, now with no A factor, and with an absolute leading constant independent of $`\xi,D_1`$. In total we have reduced (10), to within these errors, to

```math
       \frac{c^2}{r}\sum_{i\in I,\ j\in J}
              \mathbb E[\chi^*_{t_i}(R_{i-1})P_{ij}'(R_{i-1})].      \tag{12}
```

The test inside the expectation has total variation $`O(w r^{-3/2})`$: include both jumps, and bound the integral of the second derivative of $`P_{ij}`$ by differentiating the Gaussian across the gap twice. Replace the position law by $`N(s,i-1)`$ by the Kolmogorov estimate of §2, at cost $`O(w r^{-3/2}\log n/\sqrt n)`$ per pair. The Gaussian density may in turn be replaced in the integral by $`\varphi(s/\sqrt n)/\sqrt n`$, at cost $`O_K((w/r)\sqrt r/n)`$, by its spatial derivative bound, $`n-i+1\asymp r`$, and the H envelope. Both errors in (12) are $`o(w/\sqrt n)`$ after summation.

Finally

```math
 \int_{\mathbb R}\chi^*_{t_i}(u)P_{ij}'(u)\,du
               =P_{ij}(-\sqrt{t_i})-P_{ij}(\sqrt{t_i})
               \ \ge\ c_* w/r                                    \tag{13}
```

with an absolute $`c_*>0`$ for fixed $`\psi`$ and all sufficiently large n. Indeed $`f'_{t_j}=a_\psi w G_{t_j}'+O(w^2/r^{3/2})`$ uniformly by translation. With this main term $`P_{ij}`$ is odd, and at $`x=\sqrt{t_i}`$ its negative is

```math
 a_\psi w\int_0^\infty
       [G_{j-i}(x-u)-G_{j-i}(x+u)]
               b_\xi(u/\sqrt{t_j})(-G'_{t_j}(u))\,du .
```

The integrand is nonnegative. On $`2\sqrt r\le u\le3\sqrt r`$ the cutoff is one and the two Gaussian factors (difference and negative derivative) are bounded below by positive constants times $`r^{-1/2},r^{-1}`$ respectively, by scaling on compact sets. The error above is $`o(w/r)`$. This proves (13).

Since $`|I|=|J|=r/4`$, (12) now has a lower bound $`c'_K w/\sqrt n`$ before the replacement errors, uniformly in $`\xi,D_1`$. Take $`\xi`$ small, $`D_1`$ large, then n large. Absorb the first two terms of (11) by reducing the positive constant, and retain the term involving $`d_r`$. This proves Lemma 2.

### 5. A test shared by all messages

Let $`\mathcal R`$ be the collection of r in §3, $`m=|\mathcal R|\asymp\log n`$, and $`T=m^{-1}\sum_{r\in\mathcal R} T_r`$. The slot sets for different r are disjoint. If $`\sum_i\mathcal L_i\ge c_0 m`$ for a sufficiently small fixed $`c_0=c_0(K)>0`$, (6) already holds. Otherwise by (7), Cauchy–Schwarz for $`\sum\sqrt{d_r}`$, and convexity,

```math
           \mathbb E[\Psi T]\ge c_1 w/\sqrt n,\qquad
           \mathbb E[\Psi T^2]\le C_1 w/\sqrt n .
```

Also $`\mathbb E\Psi\le C_2 w/\sqrt n`$ by the unit interval bound. Choose a fixed $`\zeta>0`$ with $`\zeta C_2<c_1/2`$ and set $`E=\{T>\zeta\}`$. By Cauchy–Schwarz applied to the remaining positive contribution,

```math
                      \Pr(E,\ 0\le R_n\le w)\ge c_2 w/\sqrt n .     \tag{14}
```

Under $`Q^{\otimes n}`$ the variables $`T_r`$ are independent products of independent centered subgaussians with uniformly bounded subgaussian parameters. In particular $`\mathbb E_Q e^{a|T_r|}\le C`$ for an absolute $`a>0`$, using $`2|AB|\le A^2+B^2`$. Centering and Taylor expansion give $`\mathbb E_Q e^{v T_r}\le e^{C'v^2}`$ for $`0\le v\le a/2`$. Exponential Markov therefore gives $`Q^{\otimes n}(E)\le e^{-c_3 m}\le n^{-c_4}`$ for fixed positive constants. All constants used to choose E and $`c_4`$ are independent of $`\gamma`$. We can now fix $`\gamma>0`$ with $`\sqrt V\gamma<c_4/2`$. By (4), successes contribute at most $`n^{-1/2-c_4/2}`$ to (14). Its remaining mass is charged to D. This proves (6).

Although the unconditional flags are fair under the true law as well, (14) concerns their behavior **in a narrow terminal score interval**. It does not assert that the unconditional output law can be distinguished from Q by this statistic.

It follows from (5)–(6) that for $`|s|\le K\sqrt n`$ the upper bound in (5) with both losses suppressed can be reduced by a positive constant times $`(\log n)/\sqrt n`$. Outside that range the unreduced bound (5) excludes $`s<-K\sqrt n`$ for fixed target success $`1-\varepsilon`$ and K sufficiently large, and $`s>K\sqrt n`$ already gives a stronger size bound. Inside the range, moving the logarithmic correction into the normal argument costs $`O(\log^2 n/n)`$; the density is bounded above. Thus achieving $`1-\varepsilon`$ requires
$`\log(M/d)\le B_n+(\beta-\delta_\varepsilon)\log n`$
for some $`\delta_\varepsilon>0`$ and large n. The converse used the uniform message; it also bounds minimum success. Random tapes can be fixed for this average converse.

### 6. Small covariance costs only quadratically

We show that not all of the gain is lost. We first give a small-box bound for pairs. Suppose a two-dimensional martingale has bounded increments with conditional covariance

```math
          \Sigma_i=\begin{pmatrix}1&b_i\\ b_i&1\end{pmatrix},
                    \qquad |b_i|\le\omega,\quad 0<\omega<1/8 .
```

Then the probability to end after n slots in any square of fixed side is

```math
                            O_\omega(n^{-1+4\omega}),              \tag{15}
```

where the constant also allows the side and increment bounds.

Translate the square center to zero, put $`p=2/\omega,\ \alpha=1-4\omega`$, and use

```math
           H_t(z)=t^{-\alpha}(1+v)^{-p},\qquad
                       v=|z|^2/(2pt).
```

Since $`{\rm tr}\,\Sigma_i=2`$ and $`\Sigma_i\le(1+\omega)\operatorname{Id}`$, differentiation gives

```math
 \frac{t}{H_t}\left(\partial_t H_t-
                 \tfrac12\operatorname{tr}(\Sigma_i\nabla^2H_t)\right)
   \ge\frac{1-\alpha-(2\alpha+(p+1)\omega)v+(p-\alpha)v^2}
            {(1+v)^2}\ge c_\omega>0 .
```

Indeed the quadratic has positive constant and leading terms and negative discriminant: the middle coefficient has magnitude $`4-7\omega`$ and $`4(1-\alpha)(p-\alpha)\ge32-16\omega`$. Third spatial derivatives and the second time derivative are bounded by $`O_\omega(t^{-3/2}H_t)`$ and $`O_\omega(t^{-2}H_t)`$ respectively, uniformly in z, by direct differentiation. Bounded shifts in position or time preserve comparability for large t. Taylor expansion hence gives
$`\mathbb E_{i-1}H_t(Z_i')\le H_{t+1}(Z_{i-1}')`$
for the translated martingale $`Z'`$ and all $`t\ge t_0`$ for fixed large $`t_0`$. Iterate backward, using that $`H_{t_0}`$ is bounded below by a positive constant on the square and $`\sup H_{t_0+n}\le n^{-\alpha}`$. This proves (15).

### 7. Using a fraction of the high rows

Let $`P_L,P_H`$ be the laws selecting a uniform shift of each type in table B. At states where $`\chi_{t_i}^*(R_{i-1})=0`$ choose $`P_L`$; at all other states choose

```math
                 P_\sigma=(1-\sigma)P_L+\sigma P_H,\qquad
                 \sigma=\frac{\beta}{8c^2}\in(0,1).
```

Set $`\omega=c^2\sigma^2<1/8`$. Use a fresh draw at each node of a random feedback tree, independently of other nodes given preceding levels. With M as target size use the new threshold and starting point

```math
    \tau'=\log(M/d)-(1/2-4\omega)\log n,\qquad
                   s'=(nC-\tau')/\sqrt V .
```

The score in the rule starts at $`s'`$.

For each fixed tree, the true score increments meet the hypotheses of [S, (12)]. In its third-moment sum, after taking the true-channel expectation for this tree, replacing the row skewness by the conditional mean under the drawing rule costs in expected absolute value at slot i at most

```math
                      C t_i^{-3/2}p_*^{(i-1)/2},\qquad
                            p_*=\max_{x,y}W_x(y)<1.
```

Indeed after preceding levels are fixed, the centered draws at distinct nodes of the level are independent, multiplied by the reach probabilities and the test $`L_{t_i}`$. The probabilities sum to one and are at most $`p_*^{i-1}`$, so use their squares in the conditional second moment. The bound sums to $`O(n^{-3/2})`$. The new mean follows the maximizing sign rule for the interval
$`[k_-,k_-+\sigma(k_+-k_-)]`$.
By [S, (13)] applied to this envelope, the true probability of $`Z_n\ge\tau'`$ therefore has expected absolute deviation $`O(n^{-1/2})`$ from

```math
     \Phi\!\left(\frac{nC-\log(M/d)
                   +(1/2+\sigma\beta-4\omega)\log n}{\sqrt{nV}}\right).
                                                                    \tag{16}
```

Here and below the expectation over trees is outside the individual threshold probability.

For each fixed output string, multiply the tree law by $`e^{Z_n}`$. This gives a probability measure, since each action induces Q and all subsequent factors integrate to one successively from the end. At each step the conditional letter law on that branch is the action P tilted by $`W_x(y)/Q(y)`$. Given y its mean normalized increment is zero for $`P_L`$ and $`\sigma c F(y)`$ for $`P_\sigma`$: a uniform shift removes dependence on position, and the two conditional means for the fair flags follow from (2) and the row means.

Now draw a common output string under $`Q^{\otimes n}`$ and two independent branches under their tilted laws given this string. Equivalently draw fresh common Q outputs and then the two posterior letters at each step. The pair of normalized score sums is a martingale, each conditional variance is one by (1) and the row moments, and the conditional cross moment is either zero or $`\sigma^2 c^2=\omega`$. Hence for

```math
       A_j(y^n)=\mathbb E_{\rm tree}\big[e^{Z_n}
                {\bf1}_{\tau'+j\le Z_n<\tau'+j+1}\big],\qquad j\ge0 ,
```

we have $`\mathbb E_{Q^{\otimes n}} A_j A_k=O_\omega(n^{-1+4\omega})`$ for all nonnegative integers j and k by (15).

Draw 2M independent trees and list the d highest scores, using a fixed order for ties. At each output string the joint probability for the transmitted random tree of that string and interval j is $`Q^{\otimes n}(y^n) A_j(y^n)`$. The probability for an independent competitor to reach the lower endpoint of this interval is at most $`\sum_{k\ge j} e^{-\tau'-k}A_k`$. Counting such competitors and dividing by d, the expected probability of an above-threshold miss is at most

```math
   \frac{2M}{d} e^{-\tau'}\sum_{k\ge j\ge0} e^{-k}
                        \mathbb E_{Q^{\otimes n}} A_j A_k
                                  =O_\omega(n^{-1/2}).
```

Fix a realization with average of this cost plus the absolute deviation from (16) no larger than the resulting bound. Keep M messages with individual combined cost at most twice the bound. Deleting competitors cannot hurt the retained messages. Thus (16) minus $`O(n^{-1/2})`$ is achievable for minimum success. Since $`\sigma\beta-4\omega=\beta^2/(16c^2)`$, inversion at $`1-\varepsilon`$ proves the lower bound of (3).

The distinction is between an upper limit imposed by the skewness of the information alone and the amount compatible with successful decoding. The common-output calculation for two competing messages costs quadratically in the fraction of controlled rows. For the converse it is instead a single true path, tested at many disjoint scales of an output record, that forces a strict loss.
