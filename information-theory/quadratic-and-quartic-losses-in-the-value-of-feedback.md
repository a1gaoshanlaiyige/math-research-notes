# Quadratic and quartic losses in the value of feedback
## A uniform law for an output flag and two information profiles

*Research draft. The one-dimensional local input is [S]. No external verification or priority claim.*

> **导读**　有两种输入可用，信息量的均值和方差相同，第三矩不同。每次输出还带着一枚公平硬币。设硬币与标准化得分的相关系数分别是 $`a,a+b`$。要是只管让得分过线，第三矩给出一个明确的收益上限。实际还要让接收者认出消息。本文的模型中，离上限差多少由 $`b^2(|a|+|b|)^2\log n`$ 控制，误差允许一个常数。低档和硬币原来无关时是四次损失；原来已有固定的非零相关时，微小改变造成的却是二次损失。两种结论都容许改变的大小随块长变。为此，译码一侧要消去二维方程的一阶误差，反向一侧要让一个只读输出的检验消掉两个档位共有的相关性。

### 1. The result

Logarithms are natural. On a finite discrete memoryless channel W let Q be a positive output law. Suppose the inputs are partitioned into two types 0 and 1 and that every row has, under its own law, the same mean C and variance $`V>0`$ of

```math
    I(x,y)=\log(W_x(y)/Q(y)),\qquad U_x(y)=(I(x,y)-C)/\sqrt V ,
```

with zero transitions ignored. Assume $`\mathbb E_x U_x^3=k_h`$ on type h, with $`k_1>k_0`$. In each type there is a law $`P_h`$ inducing Q. Thus C is capacity, since mutual information at input law P is $`C-D(PW\Vert Q)`$.

Assume a flag $`F(y)\in\{-1,1\}`$ is fair under every row. The additional hypotheses are

```math
 \mathbb E_x[F U_x]=a+bh\quad(x\text{ of type }h),\qquad
 \mathbb E_{P_h W}[U_X(Y)\mid Y]=(a+bh) F(Y),\qquad |a|<1 .          \tag{1}
```

The second condition is needed only for the constructions. Use a uniform message and n slots with noiseless feedback; the decoder lists at most d messages. Write $`M^*`$ for the optimal size at fixed error bound $`0<\varepsilon<1`$, for either average or maximal error. The encoder knows the message and past outputs at each input; randomization is allowed, but not needed in the constructions. Denote the standard Gaussian density and distribution function by $`\varphi,\Phi`$. Put

```math
 \begin{split}
 B_n&=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)+\tfrac12\log n,\qquad
 \beta=\sqrt V(k_1-k_0)\varphi(1)/3,\\
 \eta&=|b|(|a|+|b|),\qquad
 D_n=B_n+\beta\log n-\log(M^*/d).
 \end{split}
```

**Theorem 1.** There are positive constants $`c_1,C_1,C_2`$ such that, for every $`d\ge1`$,

```math
             c_1\eta^2\log n-C_2\le D_n
                                \le C_1\eta^2\log n+C_2.            \tag{2}
```

Without feedback the optimum log size minus $`\log d`$ is $`B_n+O(1)`$. All constants are uniform when $`\varepsilon`$ stays in a compact subinterval of $`(0,1)`$, the increments U are uniformly bounded, C and V stay in compact subintervals of $`(0,\infty)`$, and $`k_1-k_0,1-|a|`$ stay bounded below by positive constants. In particular neither the alphabet sizes nor the flag parameters have to be fixed. This is an order bound for the **deficit**, not an identification of a leading coefficient.

The inputs are [S, *Buying a third-order gain with feedback*, §§2–3](buying-a-third-order-gain-with-feedback.md). We develop the output test of [R, *Rearranging rows changes the value of feedback*](rearranging-rows-changes-the-value-of-feedback.md) and the two-score method of [L, *A linear test for a logarithmic feedback gain*](a-linear-test-for-a-logarithmic-feedback-gain.md); the details needed here are included, so no assertions from [R] or [L] are required.

**Examples.** Take outputs (flag, position), with the positions cyclic of length $`27D`$. Each type has all simultaneous cyclic shifts of a pair of lists as its rows. Entries are the following numerators over $`192D`$. In each flag start with counts for the five numerators $`(16,8,4,2,1)`$ given by

```math
 D\big[(1-s_h)(0,7,0,20,0)+s_h(1,0,18,0,8)\big].
```

Add $`u_h(1,0,-5,0,4)`$ on the plus flag and subtract it on the minus flag. Here $`D\ge1`$, $`0\le s_0<s_1\le1`$, the counts and $`u_h`$ are integral and $`|u_h|\le Ds_h`$. Thus each list has length $`27D`$ and numerator sum $`96D`$. Take $`P_h`$ uniform on the shifts of type h and Q uniform. The posterior law of the score given the output under $`P_h`$ depends only on the flag, so the reverse identity in (1) follows from the row covariance. Indeed, writing the numerators as $`2^{4-j}`$, the first two moments of j agree between the endpoint lists at $`s_h=0,1`$, with mean $`11/6`$ and variance $`35/36`$, and their third raw moments are $`71/6,68/6`$ respectively. The perturbations cancel between flags. Hence

```math
 C=\log(27/6)-(11/6)\log2,\quad V=(35/36)\log^2 2,\quad
 k_1-k_0=(s_1-s_0)(\log2)^3/(2V^{3/2}),\quad
 a+bh=\frac{3u_h}{2\sqrt{35}\,D}.
```

For the last identity the change in the plus-flag numerator-weighted sum of j is $`-24u_h`$. Taking $`(s_0,s_1)=(0,1)`$ and $`u_1=1`$ gives the quartic order $`(\log n)/D^4`$ up to additive constants. With $`D`$ divisible by four, taking $`(s_0,s_1)=(1/4,3/4)`$, $`u_0=D/4,\ u_1=D/4+1`$ gives the quadratic order $`(\log n)/D^2`$. In both families the row information laws within each type do not change with D.

### 2. Accounting for the skewness

Let $`x_i`$ be the input at slot i in a fixed feedback tree, $`X_i=U_{x_i}(Y_i)`$, $`Z_i=\sum_{j\le i}I(x_j,Y_j)`$, and $`\chi_i`$ the indicator of type 1. With the message known initially, the increments X are bounded martingale differences of conditional variance one. Write

```math
 t_i=n-i+1,\quad R_i=s+\sum_{j\le i}X_j,\quad
 s=(nC-\tau)/\sqrt V,\quad h(z)=(z^2-1)\varphi(z),
 \quad \chi^*(z)={\bf1}_{|z|\ge1}.
```

Here $`\tau`$ is a score threshold, so $`R_n=(Z_n-\tau)/\sqrt V`$. We recall the precise input from [S]. For these increments with any initial shift, unit intervals at time m have mass at most $`C'/\sqrt{m+1}`$; the Kolmogorov error against the Gaussian of the same shift and variance m is $`O(\log(2m)/\sqrt m)`$ for $`m\ge1`$. The local estimate also works conditionally after every fixed history. By [S, (12),(13)],

```math
 \begin{split}
 \Pr(R_n\ge0)
  &=\Phi(s/\sqrt n)+\frac{\beta\log n}{\sqrt{nV}}\varphi(s/\sqrt n)
       -\frac{k_1-k_0}{6\sqrt n}\sum_i L_i + O(n^{-1/2}),\\
 L_i&=\sqrt n\,t_i^{-3/2}\mathbb E[
          |\chi_i-\chi^*(R_{i-1}/\sqrt{t_i})|
                         |h(R_{i-1}/\sqrt{t_i})|].
 \end{split}                                                       \tag{3}
```

In fact the third-order term is the sum of the expected row third moments multiplied inside the expectation by $`t_i^{-3/2}h/6`$; the pointwise maximizing type is $`\chi^*`$. For a deterministic input string the tail is simply $`\Phi(s/\sqrt n)+O(n^{-1/2})`$, by [S, Proposition 4]. Throughout the proof $`C',c'`$ and implicit constants can vary from line to line within the uniformity just stated.

For the converse take $`\tau=\log(M/d)-\tfrac12\log n`$ and write $`\mathcal A`$ for success, $`D=\Pr(R_n\ge0,\mathcal A^c)`$. From summing the likelihood of the at most d listed messages over each output string,

```math
 \Pr(\mathcal A,R_n\le v,E)\le n^{-1/2} e^{\sqrt V v} Q^n(E),
 \qquad
 \Pr(\mathcal A)\le\Pr(R_n\ge0)-D+n^{-1/2}                          \tag{4}
```

for every output event E and $`v\ge0`$. We use the first inequality below. The second already proves the no-feedback upper bound and $`D_n\ge-O(1)`$, by inversion at the prescribed interior probability. Random tapes may be fixed for the average converse.

### 3. A contrast on two separated windows

Write $`G_t`$ for the centered Gaussian density of variance t, and $`F_i=F(Y_i)`$. We prove, for fixed K and $`|s|\le K\sqrt n`$, that

```math
               \sum_i L_i+\sqrt n D\ \ge\ c_K\eta^2\log n-O_K(1).  \tag{5}
```

It suffices to work when $`\eta^2\log n`$ is larger than a sufficiently large fixed constant. Thus $`\eta^{-1}=O(\sqrt{\log n})`$ in this part. We will use a width $`1\le w\le\log n`$, chosen later. Fix $`0\le\psi\le1`$ smooth, supported inside $`(0,1)`$, with $`a_\psi=\int\psi>0`$, and put $`f_t=G_t*\psi(\,\cdot\,/w)`$. With $`m_0=\lfloor n^{1/8}\rfloor`$ use the smoothed terminal weight

```math
                   \Psi=f_{m_0}(R_{n-m_0}).
```

For any random variable J of modulus at most one measurable by time $`n-m_0`$,

```math
 \left|\mathbb E[J(\psi(R_n/w)-\Psi)]\right|\ll n^{-1/2}.           \tag{6}
```

Indeed telescope backward over the final $`m_0`$ slots, using Gaussian convolution. For $`t\ge0`$ and $`j\le4`$,

```math
       \|f_t^{(j)}\|_1\ll_j w(t+w^2)^{-j/2},
```

by putting derivatives on the smooth function or the Gaussian, with $`f_0=\psi(\cdot/w)`$. Taylor expansion through two moments with bounded or independent Gaussian shifts has expected absolute remainder at a slot at most a constant times $`(\|f_t^{(3)}\|_1+\|f_t^{(4)}\|_1)/\sqrt n`$, where t is the number of slots after that one. To see this, sum the suprema on unit intervals using the local bound; shifting the argument by any random amount bounded by z costs at most $`C'(1+z)`$ in this estimate. For Gaussian shifts integrate this factor times the third absolute power. The multiplier J is known before these steps, so only the remainders need an absolute bound. Summation proves (6). The same argument from time $`n-T`$ to $`n-m_0`$, $`m_0\le T\le n/2`$, gives

```math
 \left\|\mathbb E[\Psi\mid\mathcal F_{n-T}]-f_T(R_{n-T})\right\|_1
                           \ll w/\sqrt{n m_0},                     \tag{7}
```

where $`\mathcal F_i`$ is the true history including the message. Also $`\mathbb E\Psi\asymp_K w/\sqrt n`$: use (7) at $`T=\lfloor n/2\rfloor`$ and the Kolmogorov bound on the initial part with the variation $`O(w/\sqrt n)`$ of $`f_T`$.

We describe the contrast. For dyadic $`n^{1/4}\le r\le n^{1/2}`$ choose three intervals in units of r, two earlier ones $`I_1,I_2`$ and one later J, all inside $`(1,2)`$ for $`t_i/r`$, with disjoint closures and dyadic endpoints. We use the same symbols for their slot sets, taking half-open intervals. The two I intervals have equal lengths; to their slots attach signs $`\alpha_i=1,-1`$, possibly reversing both. Write $`I=I_1\cup I_2`$, and

```math
    A=r^{-1/2}\sum_{i\in I}\alpha_i F_i,\quad
    B=r^{-1/2}\sum_{j\in J}F_j,\quad T_r=AB,\qquad
    d_r=\sum_{i\in I\cup J} L_i .
```

All T tests are functions of the output alone. The sign and intervals will be chosen once per channel from a fixed finite menu. In particular $`\sum_{i\in I}\alpha_i=0`$ for all sufficiently large n.

**Lemma 2.** Choose a sufficiently large fixed power of two $`\Lambda`$. For suitably chosen intervals and signs as above, with $`\mathcal H_r=\mathcal F_{n-\Lambda r}`$,

```math
 \begin{split}
 &\mathbb E[\Psi T_r^2]\ll w/\sqrt n,\\
 &\mathbb E\!\left[
    \left(c'\eta\,\mathbb E[\Psi\mid\mathcal H_r]-
                \mathbb E[\Psi T_r\mid\mathcal H_r]\right)_+\right]
       \ll (w/\sqrt n)(\sqrt{d_r}+\eta/\sqrt\Lambda+o(\eta)).
 \end{split}                                                       \tag{8}
```

The implied constants in (8) are independent of $`\Lambda`$; the little-oh is for each fixed $`\Lambda`$. Here and below positive lower constants may be reduced. We prove this in §§4–5. The conditional form, the signed first window and (6) applied **once** to the final test rather than once per scale will all matter for uniformity.

### 4. Reading out two flag insertions

Write $`H(u)=(1+|u|/\sqrt r)^{-6}`$. At any time l from just before the first I slot through the end of J, and for P a fixed product of fixed nonnegative powers of absolute normalized flag sums on our slot sets or partial subsets,

```math
                   \mathbb E[P H(R_l)]\ll_P \sqrt{r/n}.            \tag{9}
```

Condition just before I starts. All these sums and the score displacement divided by $`\sqrt r`$ have bounded moments of every fixed order there, by bounded martingale concentration. H at l is at most its initial value times the sixth power of one plus the absolute normalized displacement. Use the unit interval estimate at that start.

With $`j_1=\max J`$, replace $`\Psi`$ by $`f_{n-j_1}(R_{j_1})`$ inside either part of (8), at error $`o(\eta w/\sqrt n)`$ in mean absolute **conditional** expectation. Indeed (7) applies at $`j_1`$. Cut $`|A|,|B|`$ at $`\log n`$ for this error; the discarded part is smaller than any inverse fixed power of n by the flag tails, and the powers of $`\log n`$ are absorbed by $`m_0^{-1/2}`$. The first assertion follows by (9), since $`f_{n-j_1}\ll w H/\sqrt r`$.

Below all equalities between conditional expectations with an error term use the $`L^1`$ norm under the original law for that error. Equivalently one can insert any multiplier of modulus at most one known at $`\mathcal H_r`$ before the calculations. For a family of smooth functions with $`q_{i-1}=G_1*q_i`$ and $`|q_i^{(l)}|\le D_0 r^{-l/2}H,\ 0\le l\le3`$, Taylor expansion at $`u=R_{i-1}`$ gives

```math
 \begin{split}
 \mathbb E_{i-1}q_i(R_i)&=q_{i-1}(u)+O(D_0 r^{-3/2}H(u)),\\
 \mathbb E_{i-1} F_i q_i(R_i)&=(a+b\chi_i)q'_{i-1}(u)
                                      +O(D_0r^{-1}H(u)).
 \end{split}                                                       \tag{10}
```

The second line uses (1) and fairness, and moving the derivative one Gaussian step costs $`O(D_0 r^{-1}H)`$. Shifts by z cost at most $`(1+|z|/\sqrt r)^6`$ on H.

We need a weighted estimate for replacing the actual policy. For $`j\in J`$ and a subinterval K' of $`[-4\sqrt r,4\sqrt r]`$ of length l,

```math
           \mathbb E[(1+|A|^4){\bf1}_{R_{j-1}\in K'}]
                                         \ll(1+l)/\sqrt n.         \tag{11}
```

To prove it, we first strengthen the unit interval bound over a gap of m steps to

```math
 \Pr(S_m\in J')\le \frac{C'(1+|J'|)}{\sqrt m}
            \exp(-c'\operatorname{dist}(0,J')^2/m)
```

for a fresh martingale sum $`S_m`$ as in §2 and any interval $`J'`$, conditionally on any starting history. For distance at most $`\sqrt m`$ this is immediate. Otherwise break the m slots into successive blocks whose remaining counts at the boundaries are
$`m,\lfloor m/2\rfloor,\lfloor m/4\rfloor,\dots,0`$.
Some block indexed by $`l'=0,1,\ldots`$ must contribute in magnitude at least $`c\,2^{-l'/4}\operatorname{dist}(0,J')`$, for a sufficiently small absolute c. Its probability is bounded by $`2\exp(-c' 2^{l'/2}\operatorname{dist}(0,J')^2/m)`$ by martingale concentration. Given the history through that block the remaining interval costs at most $`C'2^{l'/2}(1+|J'|)/\sqrt m`$, also for the last empty remainder. Sum the bounds. Now condition at the end of I; the gap to $`j-1`$ has length comparable to r. The exponential factor just obtained is bounded by a constant times H of the score there. Apply (9) with $`P=1+|A|^4`$. This proves (11).

Let $`\chi_\xi`$ be a smooth even cutoff between zero on $`|z|\le1-\xi`$ and one on $`|z|\ge1+\xi`$, monotone on the positive axis and with derivatives of order j bounded by $`C_j\xi^{-j}`$, $`0<\xi<1/4`$. Throughout the output test choose $`\xi=(\log n)^{-2}`$. For $`z_l=R_{l-1}/\sqrt{t_l}`$, both of the following estimates have the same right side:

```math
 \begin{split}
 &\frac1r\sum_{j\in J}\mathbb E[
  |A|\,|\chi_j-\chi_\xi(z_j)|\, (1+|z_j|)^4 e^{-z_j^2/3}],\\
 &\frac1r\sum_{i\in I}\mathbb E[
     |\chi_i-\chi^*(z_i)|\, (1+|z_i|)^4 e^{-z_i^2/3}]
       \quad\ll\sqrt{r/n}\,(\sqrt{d_r}+\xi+r^{-1/2}).              \tag{12}
 \end{split}
```

Here is the quantitative reason for the square root. First remove the smoothing at j, costing $`O((\xi+r^{-1/2})\sqrt{r/n})`$ by (11). On $`|z|\ge 2`$ the weight is at most $`C'(|h(z)|H(R_{l-1}))^{1/2}`$, so use (9) and Cauchy–Schwarz with

```math
 \frac1r\sum_{l\in I\cup J}\mathbb E[|\chi_l-\chi^*(z_l)|\,|h(z_l)|]
                                  \ll\sqrt{r/n}\,d_r .
```

On $`|z|\le2`$ put $`A'=1+|A|`$ for J and $`A'=1`$ for I, and choose $`0<\lambda\le1`$. Where $`||z|-1|>\lambda A'`$, use $`A'\ll|h(z)|/\lambda`$ to get the cost $`O(\sqrt{r/n}\,d_r/\lambda)`$. Where $`||z|-1|\le\lambda A'`$, split $`2^j\le A'<2^{j+1}`$ for integer $`j\ge0`$, now a bin index. By (11) or the unit interval bound, the costs for a slot sum to at most

```math
        C'\sqrt{r/n}\sum_{j\ge0}2^{-3j}(\lambda 2^j+r^{-1/2}).
```

Choose $`\lambda=\sqrt{d_r}`$ for $`0<d_r\le1`$, pass to zero when $`d_r=0`$, and use (9) directly if $`d_r>1`$. This proves (12).

Write $`\mathbb E_r=\mathbb E[\cdot\mid\mathcal H_r]`$. Use (10) over J with $`q_i=f_{n-i}`$, $`D_0=C'w/\sqrt r`$, multiplying by A and the accumulating normalized flag sum over J. Its old part uses the first line; its new part uses the second divided by $`\sqrt r`$. By (9) the sum of remainders has norm $`O(D_0 r^{-1/2}\sqrt{r/n})`$. This gives

```math
 \mathbb E_r[\Psi T_r]
   =\frac1{\sqrt r}\sum_{j\in J}
      \mathbb E_r[A(a+b\chi_j) f'_{t_j}(R_{j-1})]
            +o(\eta w/\sqrt n).
```

Replace $`\chi_j`$ by $`\chi_\xi(z_j)`$ using (12). Put

```math
   g_j(u)=(a+b\chi_\xi(u/\sqrt{t_j})) f'_{t_j}(u),\qquad
   P_{ij}=G_{j-i}*g_j .
```

For each j propagate $`g_j`$ from time $`j-1`$ backward by unit Gaussian convolutions. Apply (10) to the accumulating A, held fixed from the end of I to $`j-1`$, with $`D_0\ll (w/r)\xi^{-3}`$. Indeed the derivatives may first be placed on $`g_j`$, then the convolution preserves H up to a constant. The error for each j is $`O(D_0 r^{-1/2}\sqrt{r/n})`$, negligible after summation and division by $`\sqrt r`$. Replace $`\chi_i`$ by $`\chi^*(z_i)`$, again by (12). We conclude

```math
 \begin{split}
 \mathbb E_r[\Psi T_r]&=\frac1r\sum_{i\in I,\ j\in J}
                \alpha_i\,\mathbb E_r Q_{ij}(R_{i-1})
             + O_{L^1}\!\left((w/\sqrt n)(\sqrt{d_r}+o(\eta))\right),\\
 Q_{ij}(u)&=(a+b\chi^*(u/\sqrt{t_i}))P'_{ij}(u).
 \end{split}                                                       \tag{13}
```

In (12) the required derivative bounds are

```math
 |f'_{t_j}(\sqrt{t_j}z)|\ll (w/r)(1+|z|)^4e^{-z^2/3},\qquad
 |P'_{ij}(\sqrt{t_i}z)|\ll (w/r^{3/2})(1+|z|)^4 e^{-z^2/3}.
```

For the second put the derivative on the gap Gaussian. The absolute product of the two Gaussian derivatives integrates to $`G_{t_i}(u-v)`$ times at most $`C'(1+(u-v)^2/r)/r`$ for a shift $`v\in[0,w]`$, by completing the square, since $`t_j,j-i\asymp r`$. Both estimates follow as $`w=o(\sqrt r)`$. In particular no inverse cutoff powers enter the leading constants in (13).

### 5. The constant part cancels before flattening the density

Put $`T=\Lambda r,\ x=R_{n-T}`$. In (13) replace the conditional position by $`N(x,T-t_i)`$. The norm of the total error is $`o(\eta w/\sqrt n)`$ for any fixed $`\Lambda\ge4`$. Indeed the total variation of $`Q_{ij}`$ is $`O(w/r^{3/2})`$, by the two jumps and two derivatives placed on the gap Gaussian. The conditional Kolmogorov bound gives error $`O(w r^{-3/2}\log n/\sqrt r)`$ per pair. It is needed only for $`|x|\le C'\sqrt{T\log n}`$, of probability $`O(\sqrt{T\log n/n})`$ by unit intervals; outside, concentration and the derivative envelope give an arbitrarily small inverse power of n by choosing the constant large. Multiplication by $`O(r)`$ now proves the assertion.

The constant-coefficient part of $`Q_{ij}`$ is $`a^2 f''_{t_i}`$. Its conditional Gaussian average is $`a^2 f_T''(x)`$, which sums to zero by the signs. **Only now** replace the Gaussian density by $`G_T(x)`$ in the other terms. They satisfy the second derivative envelope at the end of §4 (that for $`P'_{ij}`$) with an additional factor $`O(\eta)`$, since they have coefficients $`ab,b^2`$. Moreover

```math
 \mathbb E |G_{T-t_i}(u-x)-G_T(x)|
            \ll \frac1{\sqrt n}\left(\frac{|u|}{\sqrt T}+
                                           \frac{t_i}T\right).
```

To see this, integrate the spatial and time derivatives and sum their suprema on unit intervals against the bound for x; the sums are $`O(T^{-1/2}),O(T^{-1})`$ respectively for times in $`[T/2,T]`$, uniformly in translation. Integrating in u and summing in (13) gives a norm error $`O(\eta w/\sqrt{\Lambda n})`$ with constant independent of $`\Lambda`$. The constant part has integral zero as well. In the resulting main term we may replace $`a_\psi w G_T(x)`$ by $`\mathbb E_r\Psi`$ at norm cost $`o(\eta w/\sqrt n)`$, using (7) and the same translation estimate for $`0\le u\le w`$. Thus

```math
 \begin{split}
 \mathbb E_r[\Psi T_r]
   &=D_r^{\,*}\mathbb E_r\Psi+
     O_{L^1}\!\left((w/\sqrt n)
            (\sqrt{d_r}+C'\eta/\sqrt\Lambda+o(\eta))\right),\\
 D_r^{\,*}&=\frac1{a_\psi w r}\sum_{i\in I,\ j\in J}\alpha_i
                              \int_{\mathbb R}Q_{ij}(u)\,du .
 \end{split}                                                       \tag{14}
```

Here $`|D_r^{\,*}|\ll\eta`$.

For $`\lambda\in(0,1)`$ define

```math
 p(\lambda)=\frac{\mathbb E[Z{\bf1}_{|Z|\ge1}]}{\sqrt\lambda},
                  \qquad Z\sim N(\sqrt\lambda,1-\lambda).
```

Then, uniformly for our finitely many intervals and indices,

```math
 \int Q_{ij}=
 \frac{2a_\psi w\varphi(1)}{t_i}
            b\{a+b\,p(t_j/t_i)\}+o(\eta w/r).                     \tag{15}
```

Indeed the exact integral is $`b(P_{ij}(-\sqrt{t_i})-P_{ij}(\sqrt{t_i}))`$. Replace $`f'_{t_j}`$ by $`a_\psi w G'_{t_j}`$, at cost $`O(w^2/r^{3/2})`$ in supremum before coefficient factors. Replacing the cutoff by the sharp one inside the convolution costs $`O(\xi w/r)`$ there, by the gap density bound. The result is odd. At the positive point the convolution of $`G'_{t_j}`$ alone gives $`-\varphi(1)/t_i`$; restricting to $`|u|\ge\sqrt{t_j}`$ multiplies this by $`p(t_j/t_i)`$, by completing the square. This proves (15).

Here is the choice of intervals. Fix a dyadic $`v\in(1,5/4)`$. As s varies in $`(3/2,2)`$, the curve

```math
                  (1/s,\ p(v/s)/s)
```

is not contained in a line. In fact p is real analytic on $`(0,1)`$, by the Gaussian integral or the truncated normal formula, and

```math
         p(0+)=\int_{|z|\ge1}z^2\varphi(z)\,dz>1/2,\qquad
         p(1-)=1/2 .
```

For the first limit differentiate the mean parameter at zero with variance $`1-\text{mean}^2`$; for the second standardize the truncation point. If the curve lay on a line, analytic continuation and the limit at zero would force p constant. Choose three dyadic s giving noncollinear points; differences from the first form a basis. Hence one of the two signed differences of the scalar products with $`(ab,b^2)`$ is at least $`c'\eta`$, allowing either orientation. Take equal sufficiently short dyadic intervals about those two s for $`I_1,I_2`$, and one about v for J. Averaging on such rectangles preserves the lower bound up to a fixed factor by continuity. The discrete sums do as well for all large r. Thus (15) in (14) gives $`D_r^{\,*}\ge c''\eta`$ for fixed $`c''>0`$. This proves (8), using $`c''`$ there.

Take powers r of $`\Lambda`$ in our range, in decreasing order. There are $`m\asymp_\Lambda\log n`$ of them. Use the probability law with density $`\Psi/\mathbb E\Psi`$ and write a tilde for its expectations and probabilities. The differences
$`T_r-\widetilde{\mathbb E}[T_r\mid\mathcal H_r]`$
are orthogonal under this law: each $`T_r`$ is measurable by the start of the next history. Their mean has second moment $`O_K(1/m)`$ by the first part of (8). The mean of the negative parts of their conditional means relative to $`c''\eta`$ has expectation at most

```math
      C_K\left(\sqrt{\sum_i L_i/m}+\eta/\sqrt\Lambda+o(\eta)\right),
```

since the slot sets are disjoint and conditional normalization cancels against the tilted density. If $`\sum_i L_i\ge c_0 \eta^2 m`$, (5) holds already. Otherwise take first $`\Lambda`$ large, then $`c_0`$ small so Markov's inequality gives probability at most $`1/4`$ of a shortfall greater than $`c''\eta/3`$ in the mean of the conditional means. For $`\eta^2\log n`$ above a sufficiently large fixed constant the orthogonal error exceeds that tolerance with probability at most $`1/4`$ as well. Therefore

```math
     \widetilde{\Pr}(E)\ge1/2,\qquad
       E=\{m^{-1}\textstyle\sum_r T_r>c''\eta/4\}.
```

Under $`Q^n`$ the $`T_r`$ are independent centered products of independent normalized flag sums, with a uniformly bounded exponential moment of their absolute values by subgaussianity. Exponential Markov gives $`Q^n(E)\le\exp(-c_\Lambda\eta^2\log n)`$; here $`\eta`$ is bounded. Take $`w=\gamma\eta^2\log n`$ with $`\gamma>0`$ sufficiently small, uniformly in the stated parameters. By raising the fixed lower threshold on $`\eta^2\log n`$, we still have $`1\le w\le\log n`$. By (6),

```math
 \Pr(E,\ 0\le R_n\le w)\ge c_K w/\sqrt n-O(n^{-1/2}).
```

But its successful part is $`O(n^{-1/2})`$ by (4) and the choice of $`\gamma`$. This proves (5).

Combining (3)–(5) proves the lower bound on $`D_n`$: in the central range move the first-order correction inside $`\Phi`$, at cost $`O(\log^2 n/n)`$, and use the bounded density to invert the extra loss. Outside this range, choose K large enough that $`s<-K\sqrt n`$ cannot attain the target success even without the losses; $`s>K\sqrt n`$ already gives a stronger size bound.

### 6. A two-score small-box estimate uniform at zero perturbation

We now prove achievability. Let $`\rho=a^2`$ and $`\Sigma`$ be the two by two covariance matrix with diagonal entries 1 and off-diagonal entries $`\rho`$. Write q for its Gaussian density. Assume first $`0<\eta\le\eta_0`$ with $`\eta_0`$ a small fixed constant. Use the smooth cutoff from §4 at width **$`\eta`$**, not $`\xi`$. For $`x=(x_1,x_2)`$ put

```math
   \chi_j=\chi_\eta(x_j),\qquad
   v(x)=\{ab(\chi_1+\chi_2)+b^2\chi_1\chi_2\}/\eta,\quad
   \mathcal B=v\partial_{12}.
```

In this section the two subscripts refer to coordinates, not slots.

**Lemma 3.** Consider a two-dimensional martingale Y with arbitrary deterministic start and uniformly bounded increments, each with conditional covariance given the full past equal to $`\Sigma`$ with its off-diagonal entries changed to

```math
                 \rho+\eta v(Y_{i-1}/\sqrt{t_i}).
```

Then, for $`D\ge0`$,

```math
           \Pr(|Y_n|\le D)\le C'(1+D)^4 n^{-1+C_0\eta^2}.           \tag{16}
```

The constants are independent of $`\eta`$, including $`\eta=0`$ with the unperturbed matrix. The ball is centered at the origin in the coordinates used by the control.

Define

```math
 \mathcal L f=f+\tfrac12 x\cdot\nabla f+
                     \tfrac12\operatorname{tr}(\Sigma\nabla^2 f),
 \qquad
 A f=\tfrac12\operatorname{tr}(\Sigma\nabla^2 f)-\tfrac12 x\cdot\nabla f .
```

Then $`\mathcal L(qg)=qAg`$. Our first cancellation is

```math
                         \mu_1=\int\mathcal B q=O(\eta).            \tag{17}
```

Indeed the additive terms vanish by integrating in the absent coordinate. For the product term the integral against $`\partial_{12}q`$ is zero at correlation 0 by evenness. Its absolute value is $`O(\rho)`$ by the uniform integrability of the derivative of that Gaussian derivative in the correlation parameter, since $`\rho`$ stays away from 1. Finally $`b^2\rho/\eta\le\eta`$.

We construct two rapidly decreasing correctors:

```math
       \mathcal L p_1=-\mathcal B q+\mu_1 q,\qquad
       \mu_2=\int\mathcal B p_1,\qquad
       \mathcal L p_2=-\mathcal B p_1+\mu_2 q.                     \tag{18}
```

Here are uniform details. For a smooth f with $`\int fq=0`$ set

```math
  T_s f(x)=\mathbb E f(e^{-s/2}x+\sqrt{1-e^{-s}}\,G),\qquad
  g=\int_0^\infty T_s f\,ds,\qquad G\sim N(0,\Sigma).
```

Suppose $`|f(x)|\le M(1+|x|)^j`$ for a fixed j, and any required finite number of its derivatives obey polynomial bounds of size at most $`M C'\eta^{-C'}`$, with the polynomial degrees and constants permitted to depend on derivative order. Then $`g,\nabla g`$ have polynomial bounds of size $`O(M)`$, and its second derivatives of size $`O(M\log(2/\eta))`$; higher fixed derivatives have polynomial bounds with at most inverse power losses. For $`s\ge1`$ the zero-order claim follows by interpolating the mean and variance of this Gaussian to $`0,\Sigma`$ in the density, at cost $`O(M e^{-s/2})`$ times a polynomial in x by Gaussian moments. Every derivative of positive order l on the density costs a factor $`O_l(e^{-ls/2})`$. For $`0<s<1`$, placing l derivatives on the density costs $`O_l(s^{-l/2})`$; alternatively differentiate f directly. This gives the assertions, integrating $`\min(s^{-1},C'\eta^{-C'})`$ at order two. The identity $`\partial_s T_s f=A T_s f`$ by Gaussian integration by parts yields $`Ag=-f`$.

Use this recipe first with $`f=(\mathcal B q)/q-\mu_1`$, $`M=O(1)`$, and $`p_1=qg`$. Thus $`p_1/q`$ is polynomially bounded uniformly. Importantly $`|\mu_2|\ll1`$ **without a logarithm**: integrate by parts in both variables. The additive terms vanish; the product term is bounded by $`\|p_1\|_\infty`$ times the product of the total variations of the two cutoffs, since $`b^2/\eta\le1`$. Apply the recipe again with $`f=(\mathcal B p_1)/q-\mu_2,\ M=O(\log(2/\eta))`$, to get $`p_2=qg`$ for this new g. In particular $`p_2/q`$ and $`(\mathcal B p_2)/q`$ have polynomial bounds of sizes $`O(\log(2/\eta))`$ and $`O(\log^2(2/\eta))`$, respectively.

Set $`R(x)=(1+|x|^2)^{-2}`$, and for a sufficiently large fixed $`A_0`$ use

```math
          H=q+\eta p_1+\eta^2 p_2+A_0\eta^2 R
                     \asymp q+A_0\eta^2 R,\qquad H\ge q/2 .
```

The bounds follow from boundedness of $`p_1^2/(qR),\,\eta^2p_2^2/(qR)`$ by the arithmetic-geometric mean inequality. For a sufficiently large constant $`C_0`$,

```math
                 (\mathcal L+\eta\mathcal B-C_0\eta^2)H\le0.       \tag{19}
```

Indeed before the last subtraction, division by $`\eta^2`$ gives

```math
       (\mu_1/\eta+\mu_2)q+\eta\mathcal B p_2+
                          A_0(\mathcal L+\eta\mathcal B)R .
```

The first two terms decay rapidly uniformly, by (17)–(18). The last operator applied to R and divided by R tends uniformly to $`-1`$. On the remaining fixed compact set use the lower bound by $`q/2`$. Choose $`\eta_0`$ so $`p=1-C_0\eta^2\ge1/2`$.

### 7. Passing between two time ranges

For fixed positive $`\eta`$, the test $`H_t(z)=t^{-p}H(z/\sqrt t)`$ gives the desired power by (19). For (2) it is essential to prevent the prefactor from growing as $`\eta\downarrow0`$. We therefore change the test near the end.

For a slot with remaining count $`t\ge2`$, current position z and increment X, Taylor expansion gives

```math
         \mathbb E_{\rm past} H_{t-1}(z+X)
                     \le (1+C'\eta^{-A_1}t^{-3/2})H_t(z)           \tag{20}
```

for some fixed $`A_1`$. Indeed minus the time derivative plus half the expected Hessian quadratic form is $`t^{-p-1}`$ times (19). The derivatives of H of orders $`l\le3`$ are bounded by $`C'\eta^{-A'}(1+|x|)^{-l}R(x)`$ by §6. For bounded shifts and times between $`t-1,t`$, R at the scaled argument stays comparable to R at $`z/\sqrt t`$. The spatial third-order and mixed time-space errors cost $`O(\eta^{-A'}t^{-p-3/2} R(z/\sqrt t))`$, the second time derivative has an additional $`t^{-1/2}`$, and $`H\gg\eta^2 R`$. This gives (20).

Fix a large constant $`A_2>2A_1+10`$, put $`t_*=\lceil\eta^{-A_2}\rceil`$, $`\nu=2/A_2`$. For $`t\le t_*`$ use instead

```math
             J_t(z)=t^{-p}\{q(x)+t^{-\nu}R(x)\},
                         \qquad x=z/\sqrt t .
```

At $`t=t_*`$ the two tests are comparable with absolute uniform constants. For $`2\le t\le t_*`$,

```math
 \mathbb E_{\rm past} J_{t-1}(z+X)\le J_t(z)
    \left[1+C'\left(t^{-3/2+\nu}+t^{-1-\nu}
                                      +\eta t^{-1+\nu/2}\right)\right].       \tag{21}
```

To see it, bound the Taylor remainder as for (20), now with uniformly bounded weighted derivatives and $`J_t\ge t^{-p-\nu}R`$. At differential order multiply by $`t^{p+1}`$; since $`p\le1`$, an upper bound is

```math
                 \eta\mathcal B q+
                      t^{-\nu}(\mathcal L+\eta\mathcal B+\nu)R .
```

The second term is nonpositive outside a fixed ball, and bounded above everywhere by $`C't^{-\nu}q`$. The first is at most $`C'\eta\sqrt{qR}\le C'\eta t^{\nu/2}(q+t^{-\nu}R)`$. This proves (21).

The error factors multiply to a bounded number: on $`t>t_*`$ use $`\eta^{-A_1}t_*^{-1/2}\ll1`$; on the rest use $`\nu<1/2`$ and $`\eta t_*^{\nu/2}\ll1`$. At $`\eta=0`$ use (21) at every time with $`p=1`$ and the last term removed. The initial test is always $`O(n^{-p})`$ even if $`n<t_*`$. At remaining time 1 the event $`|Y_n|\le D`$ implies $`J_1(Y_{n-1})\gg(1+D)^{-4}`$ by bounded increments. Iteration proves (16).

### 8. Turning the box estimate into a code

Use $`\eta\le\eta_0`$ and the threshold

```math
       \tau'=\log(M/d)-(1/2-C_0\eta^2)\log n .
```

Start the score with this threshold, and at every node in the random feedback tree use a fresh letter from the law

```math
      (1-\chi_\eta(z))P_0+\chi_\eta(z)P_1,\qquad
                          z=R_{i-1}/\sqrt{t_i},
```

taking $`\chi_0=\chi^*`$. The threshold estimate (3) applies to **every** drawn tree, outside a null event. Indeed a wrong type is possible only where $`||z|-1|\le\eta`$. On this strip $`|h(z)|\ll\eta`$, and at slots with $`t_i\le n/2`$ its probability is $`O((1+\eta\sqrt{t_i})/\sqrt n)`$ by unit intervals. The remaining slots contribute $`O(1)`$ to $`\sum L_i`$ by boundedness. Hence

```math
        \sum L_i\ll 1+\eta^2\log n .
```

It follows that the true probability of $`Z_n\ge\tau'`$ is at least

```math
 \Phi\!\left(\frac{nC-\log(M/d)
                   +(1/2+\beta-C_0\eta^2)\log n}{\sqrt{nV}}\right)
                         -O((1+\eta^2\log n)/\sqrt n).             \tag{22}
```

For a prescribed output string tilt the random tree law by $`\exp Z_n`$ along that branch, assigning zero to impossible paths. This gives a probability law: every action P above satisfies $`PW=Q`$, so all future factors integrate successively to one. The next input on that branch has posterior law $`P(x)W_x(y_i)/Q(y_i)`$. Draw a common string under $`Q^n`$ and two independent tilted branches given that string. Equivalently draw a fresh common Q output at each slot and then the two independent letters with these posterior laws. The pair of positions is a martingale with bounded increments. Each conditional variance is one since the marginal at each step recovers the chosen input law followed by its row. By (1) its cross moment is

```math
             (a+b\chi_\eta(z_1))(a+b\chi_\eta(z_2))
```

at the two current scaled positions. This is precisely the covariance in Lemma 3 including at $`\eta=0`$.

Write $`A_j(y^n)=\mathbb E_{\rm tree}[e^{Z_n}{\bf1}_{\tau'+j\le Z_n<\tau'+j+1}]`$ for $`j\ge0`$ integral. By (16) the pair probability $`\mathbb E_{Q^n} A_j A_k`$ is
$`O((1+j+k)^4 n^{-1+C_0\eta^2})`$,
since the two positions finish at their threshold-relative scores divided by $`\sqrt V`$. Draw $`2M`$ independent trees and list the d largest likelihoods, breaking ties in a fixed order. For a transmitted random tree, the joint probability of the output string and interval j is $`Q^n(y^n)A_j(y^n)`$. The chance of a competitor reaching the lower end of that interval at this string is at most $`\sum_{k\ge j}e^{-\tau'-k}A_k(y^n)`$. Counting competitors and dividing by d bounds the expected probability of a miss above threshold by

```math
    \frac{2M}d e^{-\tau'}\sum_{k\ge j\ge0}e^{-k}
                   \mathbb E_{Q^n}A_j A_k\ll n^{-1/2}.
```

Fix a realization with at most this average loss and keep M messages with individual losses at most twice the bound. Removing competitors cannot hurt a retained message. Thus (22) minus $`O(n^{-1/2})`$ holds for minimum success. Inverting at the prescribed interior probability gives the required upper bound on $`D_n`$ (take a sufficiently large fixed multiple of $`1+\eta^2\log n`$ off the target log size). Rounding M downward costs at most a constant for all sufficiently large n, uniformly in d.

For the ordinary lower bound instead use independent $`P_0`$ letters, one string per message, and threshold $`\log(M/d)-\tfrac12\log n`$. The third moments are now deterministic, so use §2 without the logarithmic shift, and the pair has constant off-diagonal $`\rho`$. Apply (16) with zero perturbation and repeat the last calculation. This also proves the missing feedback lower bound for $`\eta>\eta_0`$, since enlarging $`C_1`$ absorbs $`\beta\log n`$ there. For bounded n the constants can be enlarged by using $`M\ge d`$ and the output likelihood bound $`Z_n\le n(C+\sqrt V\sup|U|)`$ on feasible paths. This completes (2).

The two appearances of the square in the theorem have different sources. For the output test the size of the detectable signal after the constant part cancels is $`|ab|+b^2`$; averaging signed products of flags costs its square. For the code, reversing two scores produces a covariance perturbation of this same size. The first Gaussian integral of that perturbation costs only its square, and the two corrections preserve that order even as the transition region shrinks.
