# The reverse flag response of a feedback channel
## A nonlinear score of the remaining output signs

*Research draft. We use the local input from [Q]. The comparison with the joint weak limit [W] is separate. No external verification or priority claim.*

> **导读**　设两档输入的信息均值、方差相同，输出还给出一枚公平硬币。其中一档与硬币的相关系数固定为 a，另一档只差 b。上一稿研究两档相关性都弱的情形；这里让 a 固定且不为零，求损失的精确二次系数。最有用的观测量不再是两枚硬币的乘积。先将后面出现的硬币求和并标准化，取一个非线性函数，再与当前硬币相乘。反向估计只须在有限多个相对时间窗中逼近这一做法。正向则把尚未出现的硬币和作为一个密度变量，和两份竞争得分一起反向递推。三维方程里一阶扰动的积分恒为零，第二阶只剩同一个函数的平方积分。

### 1. Result and conventions

Use natural logarithms and the channel hypotheses of [Q, *Quadratic and quartic losses in the value of feedback*](quadratic-and-quartic-losses-in-the-value-of-feedback.md). Explicitly, W is a finite memoryless channel with a positive output law Q induced by each of two input laws $`P_0,P_1`$ supported on their corresponding types, which partition the rows. Under every row x,

```math
  I(x,y)=\log(W_x(y)/Q(y)),\qquad
  U_x(y)=(I(x,y)-C)/\sqrt V,\qquad
  \mathbb E_x U_x=0,\quad \mathbb E_x U_x^2=1.
```

Zero transitions are ignored, and $`V>0`$. Thus C is capacity since the mutual information at any input law P equals $`C-D(PW\Vert Q)`$. On type h let $`\mathbb E_x U_x^3=k_h`$, with $`k_0<k_1`$. Assume an output sign F is fair under every row and

```math
    \mathbb E_x[F U_x]=a+bh \ \ (x\text{ of type }h),\qquad
    \mathbb E_{P_h W}[U_X(Y)\mid Y]=(a+bh) F(Y).                   \tag{1}
```

Only the code construction uses the second identity.

Use n slots, with noiseless feedback of the preceding outputs, uniform messages and a list of at most d candidates. At prescribed error $`0<\varepsilon<1`$, let $`M^*`$ be the optimal size under either average or maximal error. Lower bounds use deterministic codes and converses allow random seeds. Put

```math
 \begin{aligned}
 B_n&=nC+\sqrt{nV}\,\Phi^{-1}(\varepsilon)+\tfrac12\log n,\qquad
 \beta=\sqrt V(k_1-k_0)\varphi(1)/3,\\
 D_n&=B_n+\beta\log n-\log(M^*/d) .
 \end{aligned}
```

Here $`\Phi,\varphi`$ are the standard normal distribution function and density. The ordinary optimum log size net of $`\log d`$ is $`B_n+O(1)`$ by [Q]. The maximum skew correction to a true threshold test is $`\beta\log n`$; the question is how much is lost when actual decoding is required.

Write $`G_t`$ for the centered normal density of variance t. Our function and constant are

```math
 \begin{aligned}
 m_a(z)&=G_{1-a^2}(1-a z)-G_{1-a^2}(-1-a z),\\
 J(a)&=\int_{\mathbb R}m_a(z)^2\varphi(z)\,dz\\
     &=\frac{\exp(-1/(1+a^2))-\exp(-1/(1-a^2))}
                       {\pi\sqrt{1-a^4}} .
 \end{aligned}                                                       \tag{2}
```

Indeed the two normal densities in the square correspond to evaluations at $`1,-1`$ of the conditional density of a standard normal with mean $`az`$ given a second standard normal z. Two conditionally independent copies have correlation $`a^2`$, which gives the last equality.

**Theorem 1.** With $`|a|`$ in a compact subinterval of $`(0,1)`$, along every family with $`0<|b|\to0`$,

```math
            \lim_{b\to0}\limsup_{n\to\infty}\sup_{d\ge1}
                    \left|\frac{D_n}{b^2\log n}-\frac{J(a)}2\right|=0 .            \tag{3}
```

The alphabet sizes may vary in the outer limit. As in [Q], assume U uniformly bounded, C and V in compact subintervals of $`(0,\infty)`$, $`k_1-k_0`$ bounded away from zero and $`\varepsilon`$ in a compact subinterval of $`(0,1)`$. There is no claim that the normalized deficit has a limit in n at any particular fixed nonzero b.

The linear projection of $`m_a`$ on a standard Gaussian z is $`2a\varphi(1)z`$, by the conditional mean at $`1,-1`$. For every $`0<|a|<1`$ its squared norm is **strictly** less than $`J(a)`$, since $`m_a`$ is bounded and not zero. Thus merely keeping this projection in the formula for the penalty would lose part of the answer.

### 2. True thresholds and an output event

For a deterministic tree, with the true message known initially, write $`x_i`$ for the predictable input, $`\chi_i`$ for its type, $`X_i=U_{x_i}(Y_i)`$, $`F_i=F(Y_i)`$, $`Z_i`$ for accumulated I, and put

```math
 t_i=n-i+1,\quad R_i=s+\sum_{j\le i}X_j,\quad
 s=(nC-\tau)/\sqrt V,\quad
 \chi(z)={\bf1}_{|z|\ge1},\qquad h(z)=(z^2-1)\varphi(z).
```

In particular $`R_n=(Z_n-\tau)/\sqrt V`$. By [Q, §2], with $`z_i=R_{i-1}/\sqrt{t_i}`$,

```math
 \begin{aligned}
 \Pr(R_n\ge0)&=\Phi(s/\sqrt n)
       +\frac{\beta\log n}{\sqrt{nV}}\varphi(s/\sqrt n)
       -\frac{k_1-k_0}{6\sqrt n}\sum_i L_i+O(n^{-1/2}),\\
 L_i&=\sqrt n\,t_i^{-3/2}\mathbb E\big[
                         |\chi_i-\chi(z_i)|\,|h(z_i)|\big].
 \end{aligned}                                                       \tag{4}
```

Unit intervals at time l have probabilities $`O((1+l)^{-1/2})`$, and the Kolmogorov error against $`N(s,l)`$ is $`O(\log(2l)/\sqrt l)`$ for $`l\ge1`$. These estimates hold with shifted starts conditionally after any fixed prefix. They apply because X is a bounded martingale difference with conditional second moment one. For a code of size M use $`\tau=\log(M/d)-\tfrac12\log n`$ in the converse. With $`\mathcal A`$ denoting success and $`D_*=\Pr(\mathcal A^c,R_n\ge0)`$, the list bound [Q, (4)] is

```math
 \Pr(\mathcal A)\le\Pr(R_n\ge0)-D_*+n^{-1/2},\qquad
 \Pr(\mathcal A,R_n\le v,B)\le n^{-1/2}e^{\sqrt V v}Q^n(B)          \tag{5}
```

for any output event B and $`v\ge0`$. In fact the likelihood on the tested paths is at most $`e^{\tau+\sqrt V v}`$ and each output has at most d listed messages.

It is enough to prove the converse for $`|s|\le C'\sqrt n`$ and $`\sum L_i\le C'' b^2\log n`$ with large fixed constants. Outside the central range (4),(5) already preclude success at the target, or the size bound is stronger. If the loss sum is larger, its term in (4) suffices directly. Work with a small fixed $`\delta>0`$ less than $`\inf_a J(a)/8`$, and set

```math
              w=(J(a)/2-\delta)b^2\log n/\sqrt V .
```

First b is small, then n large, so $`1\le w\le\log n`$. Fix a smooth $`0\le\psi\le1`$ supported inside $`(0,1)`$ with $`a_\psi=\int\psi\ge1-\delta`$; use $`f_t=G_t*\psi(\,\cdot\,/w)`$. Choose a small fixed $`0<\zeta<1/4`$, $`m_0=\lfloor n^{\zeta/2}\rfloor`$, and put

```math
              \Psi=f_{m_0}(R_{n-m_0}),\qquad
              d\widetilde{\Pr}=(\Psi/\mathbb E\Psi)\,d\Pr .
```

The terminal smoothing estimates [Q, (6),(7)] give

```math
 \begin{aligned}
 \mathbb E\Psi&=(a_\psi\varphi(s/\sqrt n)+o_n(1))w/\sqrt n,\\
 |\mathbb E[{\bf1}_B(\Psi-\psi(R_n/w))]|&\ll_\psi 1/\sqrt n
                        \quad(B\text{ known by time }n-m_0),\\
 \|\mathbb E[\Psi\mid\mathcal F_{n-t}]-f_t(R_{n-t})\|_1
           &\ll_\psi w/\sqrt{n m_0}\qquad(m_0\le t\le n/2).
 \end{aligned}                                                       \tag{6}
```

Here $`\mathcal F_i`$ includes the message and the first i outputs. The proof in [Q] uses only the displayed range of t in the third bound; for the first use it at the midpoint followed by the Kolmogorov estimate. We write $`o_n(1)`$ for the inner limit with all other parameters fixed and $`o_b(1)`$ for the outer limit.

### 3. One pair of windows under the bridge

For dyadic r with $`n^\zeta\le r\le n^{1-\zeta}`$, let I be the slots with $`t_i/r`$ in a fixed half-open subinterval of $`[1,2)`$, J those in another fixed half-open subinterval of $`(0,2)`$, strictly later in slot order, separated by a positive distance from I and from remaining time zero. Use dyadic endpoints and positive lengths. Use the same letters I,J for their slot sets. For $`u_0`$ in the closure of the first interval set

```math
  A=\frac{\sum_{i\in I}F_i}{\sqrt{r u_0}},\qquad
  B_J=\frac{\sum_{j\in J}F_j}{\sqrt{|J|}},\qquad
  T_r=A\,m_a(B_J),\quad d_r=\sum_{i\in I\cup J} L_i .
```

Let $`\Lambda\ge4`$ be a fixed power of two for the inner limit and $`\mathcal H_r=\mathcal F_{n-\Lambda r}`$. Define

```math
  H_r^*=\sum_{i\in I}
      \frac{\displaystyle\int m_a(z)m_{a\sqrt{|J|/t_i}}(z)\varphi(z)\,dz}
           {\sqrt{r u_0 t_i}}.
```

We prove the following conditional estimate. The constants can depend on the windows and $`\psi`$; unless marked, they are independent of $`\Lambda`$, of a in the range of §1 and of the auxiliary parameters $`0<\nu<1/4,\ L\ge3`$:

```math
 \begin{aligned}
   \widetilde{\mathbb E} T_r^2&\ll1,\\
   \widetilde{\mathbb E}
       \left|\widetilde{\mathbb E}(T_r\mid\mathcal H_r)-b H_r^*\right|
   &\ll |b|\{L^{-1}+\sqrt\nu+C_{\nu,L}\sqrt{d_r}
                           +C_\nu |b|\}
                  +C_\nu/\sqrt\Lambda+o_n(1).
 \end{aligned}                                                       \tag{7}
```

**An insertion computation.** At a time l from just before I through the end of J, write $`A_l`$ for the partial first sum with its denominator, $`u_l`$ for the partial second sum **without** its denominator. With $`H_p(x)=(1+|x|/\sqrt r)^{-p}`$, for each fixed $`p>1`$, j a fixed positive integer,

```math
             \mathbb E[(1+|A_l|^j) H_p(R_l)]\ll_{p,j}\sqrt{r/n}.
                                                                    \tag{8}
```

Indeed condition at the start; all fixed moments of the displacement over $`O(r)`$ slots normalized by $`\sqrt r`$, and of the partial normalized sign sum, are bounded by martingale concentration, and one can replace the weight by its starting value times a polynomial in the displacement. Then apply the initial unit interval estimate. At the end of J, replace $`\Psi`$ by $`f_t(R_{n-t})`$ using the third line of (6), with normalized sums cut at $`\log n`$, whose discarded parts cost arbitrarily small inverse powers of n by the sign tails. This is valid for the first and second conditional moments multiplied by $`\Psi`$, with error $`o_n(w/\sqrt n)`$ in original $`L^1`$ since $`(\log n)^2/\sqrt{m_0}=o_n(1)`$. As $`f_t\ll w H_6/\sqrt r`$, (8) proves the second-moment assertion.

For the conditional first moment use as reference independent Gaussian pairs of increments (score, flag) with unit variances and correlation a. At t slots remaining denote by $`I_t,J_t`$ the numbers of those remaining in I,J. Put

```math
 q_t(x,u)=\mathbb E_{\rm G}\!\left[
     \psi((x+S_t)/w)\ m_a((u+B_t)/\sqrt{|J|})\right],
```

where $`S_t`$ is the Gaussian sum of the t remaining scores and $`B_t`$ the Gaussian sum of their flags on J. The reference value given the present state $`(x,A',u)`$ is

```math
                V_t(x,A',u)=A' q_t(x,u)
                       +\frac{a I_t}{\sqrt{r u_0}}\partial_x q_t(x,u).           \tag{9}
```

Indeed the future flags on I are independent of those on J, and Gaussian integration by parts gives the second term. At the end of J this test is exactly $`A\,m_a(B_J) f_t(x)`$.

All derivatives of $`q_t`$ of fixed total order j in $`x,u`$, from the start of I through the end of J, satisfy

```math
                   |\nabla^j q_t(x,u)|
                        \ll_j w r^{-(1+j)/2}H_6(x).
```

One may differentiate $`m_a`$ in u and the density of the independent final segment of length comparable to r in x; Gaussian convolution then gives the envelope since $`w=o(\sqrt r)`$. The same bounds hold for (9) with a factor $`1+|A'|`$ and with an A derivative costing no inverse power of r. These statements are also valid with any fixed larger exponent in place of 6.

Telescope (9) on the true process over these slots. First moments match the Gaussian reference. The only second moment discrepancy is the covariance of score and sign, equal to $`b\chi_i`$ more than the reference. Thus, writing $`\mathbb E_r=\mathbb E[\cdot\mid\mathcal H_r]`$, we have

```math
 \begin{aligned}
 \mathbb E_r[\Psi T_r]
    ={}& \mathbb E_r V_{t_*}(R_{n-t_*},0,0)\\
       &+b\sum_{i\in I}\mathbb E_r
         \!\left[\frac{\chi_i}{\sqrt{r u_0}}
                  \partial_x q_{t_i-1}(R_{i-1},0)\right]\\
       &+b\sum_{i\in J}\mathbb E_r
          [\chi_i A_{i-1}\partial_{xu}q_{t_i-1}(R_{i-1},u_{i-1})]
          +o_{L^1}(w/\sqrt n),
 \end{aligned}                                                       \tag{10}
```

where $`t_*=\max_{i\in I}t_i`$. In J no flags remain in I, so no derivative of the last term of (9) occurs there. Indeed each one-step third-order remainder before taking expectations is bounded after the step average by
$`O(w r^{-2}(1+|A_{i-1}|)H_6(R_{i-1}))`$, using absolute Gaussian moments for the reference shifts. Summation and (8) justify the error. Conditional errors throughout (10) use the original law, equivalently allowing an arbitrary bounded multiplier known at $`\mathcal H_r`$.

**Replacement of the predictable choices.** Use a smooth even cutoff $`\chi_\nu`$ between zero on $`|z|\le1-\nu`$ and one on $`|z|\ge1+\nu`$, between zero and one everywhere, with jth derivative $`O_j(\nu^{-j})`$. Replace each $`\chi_i`$ by $`\chi_\nu(z_i)`$. The error in original $`L^1`$ divided by $`|b|w/\sqrt n`$ is

```math
                  O(L^{-1}+\sqrt\nu+C_{\nu,L}\sqrt{d_r})+o_n(1).
```

Indeed both kernels in (10) are bounded by $`C w r^{-3/2}(1+|A_{i-1}|)H_6(R_{i-1})`$. The part $`|z_i|>L`$ is bounded using (8) with $`H_5`$; where $`||z_i|-1|\le\nu`$, use Cauchy–Schwarz, (8) and the unit interval bound giving strip probability $`O((\nu+r^{-1/2})\sqrt{r/n})`$. Elsewhere on the compact region $`|h(z_i)|`$ has a fixed positive lower bound depending on $`\nu,L`$; apply Cauchy–Schwarz over slots and probability with (8) and

```math
     \frac1r\sum_{i\in I\cup J}\mathbb E[
         |\chi_i-\chi(z_i)|\,|h(z_i)|]\ll d_r\sqrt{r/n}.
```

Now replace the process **from the start of I to just before each summand** in (10) by the Gaussian reference with the same starting position. The effect in the two sums including their factor b is

```math
                    O_\nu((|b|+r^{-1/2})|b|w/\sqrt n).
```

To see this, use variables $`(x/\sqrt r,A',u/\sqrt r)`$. For either summand without b after replacement of the cutoff, all derivatives through order three in these variables have bounds
$`C_\nu w r^{-3/2}(1+|A'|)H_6(x)`$.
The same is true after propagation backward by the reference over any part of these $`O(r)`$ slots, by taking derivatives before Gaussian translation and using fixed moments. Each step of replacement has a covariance error $`O(|b|/r)`$ in scaled variables and third-order remainder multiplier $`O(r^{-3/2})`$. Thus per summand the accumulated error has norm at most

```math
           C_\nu w r^{-3/2}\sqrt{r/n} (|b|+r^{-1/2})
```

by (8), as claimed. This argument does not replace the whole history over $`\Lambda r`$ slots with this covariance bound.

**Flattening.** What is left of (10) is a conditional expectation of a function of the position just before I. The function, including the first term, is bounded by $`C_\nu w r^{-1/2} H_6`$, its derivative by $`C_\nu w r^{-1} H_6`$. Conditionally on $`\mathcal H_r`$, replace that position by $`N(x_0,\Lambda r-t_*)`$, $`x_0=R_{n-\Lambda r}`$. The Kolmogorov bound times total variation is $`O_\nu(w\log n/r)`$, needed only on $`|x_0|\ll\sqrt{\Lambda r\log n}`$, of probability $`O(\sqrt{\Lambda r\log n/n})`$. For larger $`|x_0|`$, one may use an exponential rather than polynomial envelope in these bounds: the smoothed Gaussian densities and all fixed derivatives above are bounded by the stated powers times $`C_\nu e^{-c x^2/r}`$ by Gaussian convolution, with $`w=o(\sqrt r)`$. Together with bounded martingale concentration over the prefix this makes the omitted tails arbitrarily small powers of n for a large constant in the restriction. Thus the error is $`o_n(w/\sqrt n)`$ for fixed $`\Lambda`$.

Replace the conditional density by $`G_{\Lambda r}(x_0)`$. As in [Q, §5], the original expectation of the absolute change in density at x is

```math
        O\!\left(n^{-1/2}
            (|x|/\sqrt{\Lambda r}+t_*/(\Lambda r))\right);
```

integrate the spatial and time derivatives of the Gaussian against the unit interval bound for $`x_0`$. Thus this costs $`O_\nu(w/\sqrt{\Lambda n})`$. Finally replace $`a_\psi w G_{\Lambda r}(x_0)`$ by $`\mathbb E_r\Psi`$ with error $`o_n(w/\sqrt n)`$, using (6) and the spatial estimate.

Integrating over a flat starting position annihilates the first term of (10), a derivative. In the other terms translation to the position just before i removes the intervening Gaussian score from the integral. In J, $`A_{i-1}`$ is centered and independent of $`u_{i-1}`$ in this Gaussian calculation, so the entire J term integrates to zero. In I, up to an error $`O(\nu w/\sqrt r)`$ per integral before the outside factor $`1/\sqrt{r u_0}`$, the sharp cutoff can be restored and

```math
 \begin{aligned}
 \int \chi(x/\sqrt{t_i})\partial_x q_{t_i-1}(x,0)\,dx
   &=q_{t_i-1}(-\sqrt{t_i},0)-q_{t_i-1}(\sqrt{t_i},0)\\
   &=\frac{a_\psi w}{\sqrt{t_i}}
       \int m_a(z)m_{a\sqrt{|J|/t_i}}(z)\varphi(z)\,dz
                         +o_n(w/\sqrt r).
 \end{aligned}
```

Indeed given the normalized sum z on J, the remaining score has mean $`a\sqrt{|J|}\,z`$ and variance $`t_i-1-a^2|J|`$. This variance is comparable to r. Replacing it by $`t_i-a^2|J|`$ and the compactly supported terminal function by its mass at zero gives the second line by Gaussian derivative bounds. Combining these estimates and dividing by the conditional mass under the bridge proves (7).

### 4. The converse

Fix a fine dyadic partition of $`[1,2)`$. Use its cells I for the first window of §3. For each I choose $`u_0`$ its left endpoint and the later window J covering the normalized interval $`[\xi,u_0-\xi)`$ with a common small positive dyadic $`\xi`$. Sum these tests over all cells and all the scales of §3 to get T, a function of the output only. With

```math
                    B=\{\operatorname{sgn}(b)T
                             \ge (J(a)-\delta/4)|b|\log n\},
```

we claim

```math
       \widetilde{\Pr}(B^c)\le\delta,\qquad
       Q^n(B)\le n^{-(J(a)/2-\delta/2)b^2}                         \tag{11}
```

for small $`|b|`$ and then large n, with the parameters chosen below. One may decrease the target $`\delta`$ in the first bound independently.

For the first assertion the sum of the $`H_r^*`$ over cells and scales divided by $`\log n`$ can be made within $`\delta/16`$ of $`J(a)`$. Indeed $`|J|/t_i`$ is uniformly close to one by fine partition and small $`\xi`$, so the inner integral is close to $`J(a)`$, by uniform continuity in the parameters. The weight $`1/\sqrt{r u_0 t_i}`$ is close in ratio to $`1/t_i`$; the harmonic sum divided by $`\log n`$ tends to $`1-2\zeta`$. Choose also $`\zeta`$ small. The corresponding sum of $`|I|/(r u_0)`$ divided by $`\log n`$ can in particular be made arbitrarily close to one.

For fixed windows the $`d_r`$ sum over these tests to at most a fixed multiple of $`\sum L_i`$. For each cell, split scales into a fixed number of residue classes of dyadic exponents, large enough that in decreasing order of r each test is known by the next conditioning time. Within a class the conditional-mean differences in the bridge law are orthogonal. Their sum divided by $`\log n`$ tends to zero in bridge $`L^2`$ by (7). Therefore, by Cauchy–Schwarz, the bridge mean absolute error in T divided by $`|b|\log n`$, relative to the prediction $`b\sum H_r^*`$ with the same divisor, is bounded by

```math
 C\{L^{-1}+\sqrt\nu+C_{\nu,L}|b|\}
                   +C_\nu/(|b|\sqrt\Lambda)+o_n(1).
```

First take L large and $`\nu`$ small, then $`|b|`$ small. For **each** such b choose $`\Lambda`$ sufficiently large before taking n large. The number of residue classes affects only the vanishing term. Markov's inequality proves the first claim.

For the second claim, expose the independent signs under $`Q^n`$ in reverse order. The test is a sum of signs whose multipliers are already known, since all the I slot sets are disjoint and each J is later than its corresponding I. Its sum of squared multipliers is

```math
                    V_*=\sum_{r,I}\frac{|I|}{r u_0}m_a(B_J)^2.
```

For real u, $`\mathbb E_{Q^n}\exp(uT-u^2 V_*/2)\le1`$. For any fixed small $`\gamma>0`$, Hölder therefore gives

```math
 \log\mathbb E_{Q^n}e^{uT}
  \le\frac{\gamma}{1+\gamma}
              \log\mathbb E_{Q^n}
                    \exp\left(\frac{(1+\gamma)^2u^2}{2\gamma}V_*\right)
  \le\frac{(1+\gamma)u^2}{2}\mathbb E_{Q^n}V_*
                                  +O_\gamma(u^4\log n).
```

For the second inequality group dyadic scales into a bounded number of classes with disjoint flag supports within each class, apply Hölder across classes and the bounded-variable moment generating function bound to independent centered terms within each, combining the finitely many cells per scale. All constants can depend on the partition and $`\xi`$. The expectation of $`m_a(B_J)^2`$ tends uniformly to $`J(a)`$ by normal approximation for the sign sum (the functions have uniformly bounded first derivatives and total variation). Choose the partition, $`\zeta,\xi`$ and $`\gamma`$ so $`(1+\gamma)\mathbb E V_*/\log n\le J(a)+\delta/8`$ for large n. Taking $`u=b`$ gives (11) by exponential Markov, reducing $`|b|`$ as necessary.

Apply (6) to this single event B and subtract the successful part by (5). We obtain

```math
         D_*\ge \big((1-\delta)a_\psi\varphi(s/\sqrt n)-o_n(1)\big)w/\sqrt n.
```

In (4),(5) this lowers log size by at least

```math
       ((1-\delta)^2-o_n(1))(J(a)/2-\delta)b^2\log n .
```

Indeed the normal argument is in a compact set, and moving the correction and loss inside $`\Phi`$ has quadratic error $`O(\log^2 n/n)`$. This proves the desired lower bound on the deficit on sending $`\delta`$ to zero. Independent seeds can be fixed for the average converse.

### 5. Turning the remaining signs into a density

For coding we can afford to use an auxiliary independent random variable that will be integrated out completely. Take $`\xi_0`$ uniform on $`[-1,1]`$, independent of everything, and put

```math
 y_1=\xi_0,\qquad
 y_t=\frac{\sqrt{t-1}\,y_{t-1}+F_j}{\sqrt t}\quad(t=t_j\ge2),
 \qquad
 T^\circ=\sum_{j:t_j\ge2}\frac{F_j}{\sqrt{t_j}}\,m_a(y_{t_j-1}).
```

The recursion is in **increasing remaining time**. The last actual flag is unused in this test. No encoder or decoder will require access to any future sign or to $`\xi_0`$.

We prove two estimates. The first uses only independent fair signs:

```math
       \mathbb E_{Q^n,\xi_0}\exp(-r b T^\circ)
             \le C_{a,b}\, n^{b^2\{r^2J(a)/2+o_b(1)\}},
                            \qquad |r|\le2.                       \tag{12}
```

For the second take a two-dimensional process S with bounded increments X and any deterministic start. In forward time at each slot j with $`t=t_j`$ set $`x=S_{j-1}/\sqrt t`$,

```math
 \omega_i=\chi_{b^2}(x_i),\qquad c_i=a+b\omega_i
                           \qquad(i=1,2),
```

using the smooth cutoff of §3. Given the full past assume the flag is fair, both score increments have mean zero and variance one, and

```math
       \mathbb E_{\rm past} X_i F_j=c_i,\qquad
       \mathbb E_{\rm past} X_1 X_2=c_1c_2 .
```

Here i denotes a coordinate, not a slot. With $`A\ge0`$ and $`|r|\le2`$ we claim

```math
 \mathbb E[e^{-r b T^\circ};\ |S_n|\le A]
   \le C_{a,b}(1+A)^6\,
          n^{-1+b^2\{(1-2r+r^2/2)J(a)+o_b(1)\}} .                \tag{13}
```

The constants can depend on the fixed uniform increment bound. Neither prefactor is required to be uniform as $`b\to0`$.

Let l be 0 for (12) and 2 for (13), and use coordinates $`z=(x,y)`$ of dimension $`l+1`$, omitting x entirely when $`l=0`$. At a fixed history with t slots remaining consider the density in y of $`y_t`$, weighted by the exponential of the remaining test terms and, if present, the terminal indicator. The auxiliary seed gives a density for every history. Suppose the corresponding density with one fewer slot is bounded by
$`(t-1)^{-\alpha}H(x',y')`$
times a fixed factor, for a positive smooth H. Here

```math
             x'=\frac{x+X/\sqrt t}{\sqrt{1-1/t}},\qquad
             y'=\frac{y-F_j/\sqrt t}{\sqrt{1-1/t}} .
```

Given the current slot, $`y'`$ is the required value of the future variable $`y_{t-1}`$. Thus the same factor times $`t^{-\alpha}`$ times

```math
   \mathcal K_t H(z)=(1-1/t)^{-\alpha-1/2}
        \mathbb E_{\rm past}\!
          \left[e^{-r b F_j m_a(y')/\sqrt t}\,H(x',y')\right]        \tag{14}
```

bounds the current density. The extra half in this power is a Jacobian. This is a conditional integration formula, not an assertion that conditioning the forward process on future flags preserves its moments.

The basic covariance matrix $`\Sigma`$ is that of $`(X_1,X_2,-F)`$ at common covariance a in the two-score case, and $`(1)`$ in the other case. Its diagonal entries are one and, when $`l=2`$, off-diagonal entries are $`\Sigma_{12}=a^2,\ \Sigma_{iy}=-a`$. It is uniformly positive definite. Denote its normal density by q. Write $`m=m_a(y)`$ in differential expressions and $`\partial_i=\partial_{x_i}`$. Define

```math
 \begin{aligned}
 \mathcal L&=\tfrac{l+1}{2}+\tfrac12 z\cdot\nabla+
                       \tfrac12\operatorname{tr}(\Sigma\nabla^2),\\
 \mathcal B H&=a(\omega_1+\omega_2)\partial_{12}H
       -\sum_i\omega_i\partial_{iy}H
       +r\partial_y(mH)-ra m\sum_i\partial_i H,\\
 \mathcal C H&=\omega_1\omega_2\partial_{12}H
          -r m\sum_i\omega_i\partial_i H+\tfrac12 r^2 m^2H .
 \end{aligned}                                                       \tag{15}
```

All terms with score coordinates are absent if $`l=0`$. Then the order $`1/t`$ term of $`\mathcal K_t H-H`$ is

```math
        t^{-1}(\alpha-l/2+\mathcal L+b\mathcal B+b^2\mathcal C)H .
```

Indeed the shift noise is $`(X,-F_j)`$. The off-diagonal perturbations are $`ab(\omega_1+\omega_2)+b^2\omega_1\omega_2`$ and $`-b\omega_i`$. The cross term from the exponential and H has sign plus on $`\partial_y H`$ because the shift there uses $`-F_j`$. Also the evaluation of m at $`y'`$, rather than y, contributes $`+rb m'(y)H/t`$ and completes the derivative in (15).

### 6. Cancellation and the exponent

For every smooth rapidly decreasing H we have

```math
                     \int \mathcal B H\,dz=0.
```

In the first term each summand has a missing coordinate enabling integration by parts there, in the second the y variable is missing from its coefficient, and the tilt terms are also total derivatives. Put

```math
                           \lambda=\int\mathcal C q\,dz .
```

For $`l=0`$ this equals $`r^2 J(a)/2`$. For $`l=2`$, under q the conditional score coordinates given y are independent with density $`G_{1-a^2}(x_i+a y)`$. Set

```math
          m_*(y)=\int \chi_{b^2}(u)\,
                           \partial_u G_{1-a^2}(u+a y)\,du .
```

Then $`m_*=m_a+O(b^2)`$ uniformly in y by restricting the difference to the two strips at $`\pm1`$, since evaluation of the sharp integral gives the value at $`-1`$ minus that at 1. Thus

```math
       \lambda=\int (m_*^2-2r m_a m_*+r^2m_a^2/2)\varphi\,dy
                    =(1-2r+r^2/2)J(a)+O(b^2).                     \tag{16}
```

There is no other contribution to the exponent at order $`b^2`$. We justify this perturbation calculation with a positive test.

Use the two correctors

```math
       \mathcal L p_1=-\mathcal B q,\qquad
       \mathcal L p_2=-\mathcal B p_1-\mathcal C q+\lambda q.
```

Both right sides have integral zero by the preceding cancellation. Here are inversion details to make clear why the narrowing transition strip does not affect (16). For a smooth f with $`\int fq=0`$ use

```math
   p(z)=q(z)\int_0^\infty
      \mathbb E f(e^{-u/2}z+\sqrt{1-e^{-u}}\,G)\,du,\qquad
                       G\sim N(0,\Sigma).
```

It solves $`\mathcal L p=-q f`$ by differentiating the Gaussian interpolation, since
$`\mathcal L(qg)=q(\operatorname{tr}(\Sigma\nabla^2g)-z\cdot\nabla g)/2`$.
If f is bounded by N times a fixed polynomial weight and its derivatives to every fixed order have polynomial bounds with at most fixed inverse powers of $`|b|`$, then $`p/q`$ and $`\nabla p/q`$ have polynomial bounds of size $`O(N)`$, and $`\nabla^2p/q`$ of size $`O(N\log(2/|b|))`$ for $`N\ge1`$. Indeed at $`u\ge1`$ the mean-zero condition gives decay $`O(e^{-u/2})`$ times the polynomial weight and N by interpolation of the Gaussian mean and variance to the limiting ones. Positive derivative orders j have decay $`O_j(e^{-ju/2})`$ by differentiating the kernel. At $`0<u<1`$ the corresponding cost is $`O_j(u^{-j/2})`$; for the second derivative first use direct differentiation of f up to time $`|b|^A`$ with sufficiently large fixed A. This gives the logarithm. Higher derivatives have polynomial bounds with inverse powers of $`|b|`$ by the same argument. These calculations are uniform under the ellipticity here.

Take $`f=(\mathcal B q)/q`$ with $`N=O(1)`$, then $`f=(\mathcal B p_1+\mathcal C q)/q-\lambda`$ with $`N=O(\log(2/|b|))`$. All bounds apply since the jth cutoff derivative is $`O_j(|b|^{-2j})`$, m has uniformly bounded derivatives and (15) does not differentiate the cutoffs. In particular correctors are rapidly decreasing for each fixed b, as used above.

Take $`R(z)=(1+|z|^2)^{-3}`$ and

```math
 H=q+b p_1+b^2 p_2+|b|^{5/2}R,\qquad
                      \alpha=l/2-b^2\lambda-|b|^{9/4}.
```

For sufficiently small $`|b|`$,

```math
     H\asymp q+|b|^{5/2}R,\qquad
     (\alpha-l/2+\mathcal L+b\mathcal B+b^2\mathcal C)H\le0.         \tag{17}
```

For the first assertion the cube of the absolute corrector sum divided by $`q^2R`$ is $`O(|b|^3\log^3(2/|b|))=o(|b|^{5/2})`$, so use Young's inequality. In the second, the first three terms of H leave $`-|b|^{9/4}q`$ plus $`O(|b|^3\log^2(2/|b|)R)`$. The ratio $`\mathcal L R/R`$ tends to $`(l+1)/2-3<0`$, and both perturbation ratios are uniformly bounded by (15). Thus the tail term absorbs the error off a fixed compact set; on that set the negative q term suffices.

For $`t\ge2`$, Taylor expansion in (14) now gives

```math
               \mathcal K_t H\le (1+C_{a,b}t^{-3/2})H .
```

To bound the remainder, at order j up to three derivatives of H are bounded by $`C_{a,b}(1+|z|)^{-j}R(z)`$. The same kind of weighted derivative bounds hold for m in its own variable, since a is bounded away from zero and one in absolute value. Along the updates the shifted weights stay comparable by bounded increments. Equivalently differentiate (14) through three orders in $`t^{-1/2}\in[0,1/\sqrt2]`$, using $`|\partial_{t^{-1/2}}^j z'|\ll_j1+|z|`$ and the analogous bound in y alone. The remainder is $`O_{a,b}(t^{-3/2} R)`$, absorbed as stated by (17).

At $`t=1`$ the density of the seed is bounded and supported on $`[-1,1]`$. A possible terminal hit forces $`|S_{n-1}|\le A+C'`$, by bounded increments; in the zero-score case there is no such condition and take $`A=0`$. Thus the density at this step with the terminal indicator is bounded by $`C_{a,b}(1+A)^6 H`$. Iterate (14) to $`t=n`$, the error factors having bounded product. Integration in y at the deterministic initial score uses $`\sup_x\int H(x,y)\,dy<\infty`$. This proves (12),(13) by (16),(17).

### 7. Achievability and the connection between the two limits

For a threshold $`\tau'`$, let the random tree use a fresh letter at each node, given the past drawn from the law

```math
        (1-\chi_{b^2}(z_i))P_0+\chi_{b^2}(z_i)P_1,\qquad
                         s=(nC-\tau')/\sqrt V.
```

As in [Q, §8], (4) now gives $`\sum L_i=O(1+b^4\log n)`$ for every drawn tree outside a null event: the wrong type requires $`||z_i|-1|\le b^2`$ where $`|h(z_i)|\ll b^2`$. For $`t_i\le n/2`$ the strip has probability $`O((1+b^2\sqrt{t_i})/\sqrt n)`$ by unit intervals and the other slots cost $`O(1)`$ in total.

Given a fixed output string put

```math
                 A_j=\mathbb E_{\rm tree}
      [e^{Z_n}{\bf1}_{\tau'+j\le Z_n<\tau'+j+1}]
                         \qquad(j\ge0\text{ integral}).
```

Along the string the tree law weighted by $`e^{Z_n}`$ has mass one by $`PW=Q`$ at every node with assigned input law P. Under this law the next letter has posterior $`P(x)W_x(y_i)/Q(y_i)`$. Draw the string under $`Q^n`$, two such posterior trees independently given the string, and an independent seed. Equivalently generate one common Q output at each step and then two independent posterior letters given the output and past. Each marginal increment satisfies the row moment hypotheses, and by (1) its conditional mean given output and past equals $`c_i F`$ in the coordinate notation of §5. Hence the covariance with the flag is $`c_i`$ and between the scores is $`c_1c_2`$ given the past. The two positions with common deterministic shift s therefore satisfy (13). Both finishing in the same score interval j places their terminal norm within $`C'(1+j)`$ of zero. Thus for $`0<\theta<1,\ r=1-\theta`$,

```math
 \mathbb E_{Q^n,\xi_0}[A_j^2 e^{-r b T^\circ}]
    \le C_{a,b}(1+j)^6 n^{-1+b^2\{(1-2r+r^2/2)J(a)+o_b(1)\}}.
```

Since $`A_j`$ does not depend on the seed, by Hölder and (12),

```math
 \begin{aligned}
 \mathbb E_{Q^n} A_j^{1+\theta}
 &\le\big(\mathbb E_{Q^n,\xi_0} A_j^2e^{-r b T^\circ}\big)^{(1+\theta)/2}
           \big(\mathbb E_{Q^n,\xi_0} e^{(1+\theta)b T^\circ}\big)^{(1-\theta)/2}\\
 &\le C_{a,b}(1+j)^6\,
       n^{-(1+\theta)/2+b^2\{\theta(1+\theta)J(a)/2+o_b(1)\}} .    \tag{18}
 \end{aligned}
```

In particular for any small $`\delta>0`$, first take $`\theta`$ small and then $`|b|`$ small enough that the braces are at most $`\theta(J(a)/2+\delta/2)`$.

Generate $`2M`$ independent trees, list the d highest likelihoods (ties in a fixed order), and set

```math
            \tau'=\log(M/d)-\{1/2-(J(a)/2+\delta)b^2\}\log n .
```

The joint mass of an output and interval j of the true random tree is $`Q^n(y^n) A_j(y^n)`$. On that interval the miss probability over the other trees is at most one and at most
$`(2M/d)e^{-\tau'}\sum_{l\ge j} e^{-l} A_l(y^n)`$
by counting competitors. Raising this latter bound to $`\theta`$, then using subadditivity and Hölder, gives expected miss probability above threshold at most

```math
   ((2M/d)e^{-\tau'})^\theta \sum_{l\ge j\ge0} e^{-\theta l}
       (\mathbb E_{Q^n}A_j^{1+\theta})^{1/(1+\theta)}
       (\mathbb E_{Q^n}A_l^{1+\theta})^{\theta/(1+\theta)}
                  \ll_{a,b,\delta} n^{-1/2-\theta b^2\delta/2}
```

by (18). Select a realization with no greater average loss and keep M messages with individual losses at most twice the bound, respecting the tie order. Removing competitors cannot increase a retained message's loss. Using the individual threshold guarantee (4) and inverting at the fixed interior success probability now gives, after rounding M downward,

```math
           D_n\le (J(a)/2+\delta)b^2\log n
                      +O(b^4\log n)+O_{a,b,\delta}(1),
```

with a uniform constant on the $`b^4`$ term. This proves (3) by §4, taking n large, then $`|b|`$ small, then $`\delta`$ small. In particular the seed and the statistic of the remaining signs serve only in the moment estimates.

**Joining to the weak-flag regime.** As a separate consequence, invoke [W, *The exact weak-flag penalty for feedback*, Theorem 1](the-exact-weak-flag-penalty-for-feedback.md). Under the uniform hypotheses there and here, but allowing all $`|a|\le1-\epsilon_0`$ for fixed $`\epsilon_0>0`$, write

```math
  p(\lambda)=\lambda^{-1/2}\mathbb E[Z{\bf1}_{|Z|\ge1}],
    \quad Z\sim N(\sqrt\lambda,1-\lambda),\quad
  J_*(a,b)=\int_0^1\int_{\mathbb R}
     \big(m_a(z)+2b\varphi(1)p(\lambda)z\big)^2\varphi(z)\,dz\,d\lambda .
```

Then for every sequence with $`b\to0`$ nonzero,

```math
  \lim_{b\to0}\limsup_{n\to\infty}\sup_{d\ge1}
    \frac{\big|D_n/\log n-b^2J_*(a,b)/2\big|}{b^2(|a|+|b|)^2}=0 .                 \tag{19}
```

Indeed along subsequences with $`|a|`$ bounded away from zero, $`J_*=J(a)+O(|b|)`$ and (3) suffices. Along subsequences with $`a\to0`$, in Gaussian $`L^2`$ one has
$`m_a(z)=2a\varphi(1)z+O(|a|^3)`$ by differentiating the densities in (2), with third derivatives bounded by a polynomial in z for small a. Thus $`J_*=4\varphi(1)^2\int_0^1(a+bp)^2+o((|a|+|b|)^2)`$, and [W] gives (19). These alternatives suffice by subsequence extraction. The joining argument is not a higher-order expansion in b at fixed nonzero a; in that range it identifies only the quadratic term.
