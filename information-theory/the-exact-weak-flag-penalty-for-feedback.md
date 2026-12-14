# The exact weak-flag penalty for feedback
## A quadratic output statistic and two posterior scores

*Research draft. Uses the local estimates and two insertions from [Q]. Neither an external verification nor a priority claim.*

> **导读**　前文在双档信道中把反馈的对数损失夹在同一量级。这里求出弱相关时的首项，先让块长趋于无穷，再让两种相关系数都趋于零。归一化后，答案是某个函数平方积分的一半。反向用输出中两次掷币的乘积来检验；正向在竞争者的二阶矩里插入同一个检验的指数，再插值到接近一阶。若只用未加权的二阶矩，会多付一倍。这里不主张在任意固定非小相关下已经求出系数。

### 1. Statement

Use the model and notation of [Q, *Quadratic and quartic losses in the value of feedback*](quadratic-and-quartic-losses-in-the-value-of-feedback.md). We recall them so that the order of limits is unambiguous. The finite memoryless channel has rows $`W_x`$, of types 0 and 1, and a positive output law Q induced separately by input laws $`P_0,P_1`$ supported on their respective types. With natural logarithms let

```math
 I(x,y)=\log(W_x(y)/Q(y)),\qquad U_x(y)=(I(x,y)-C)/\sqrt V .
```

All rows have mean C and positive variance V of I under their own law. Thus C is capacity. Under every row of type h, U has third moment $`k_h`$, with $`k_0<k_1`$. The same output function $`F\in\{-1,1\}`$ is fair under every row. Assume

```math
 \mathbb E_x[F U_x]=a+bh,\qquad
 \mathbb E_{P_h W}[U_X(Y)\mid Y]=(a+bh)F(Y).
```

We consider $`c=|a|+|b|`$ small and $`b\ne0`$. Let

```math
 \eta=|b|c,\qquad D=ab/\eta,\qquad E=b^2/\eta,\qquad |D|+E=1 .
```

For n uses with noiseless feedback, the encoder may use its message and all preceding outputs. Messages are equiprobable, the decoder lists at most d and a miss is an error. Write $`M^*=M^*(n,\varepsilon,d)`$ for optimal size with error at most $`\varepsilon`$, under either average or maximal error. The constructions are deterministic; the converses allow independent random seeds. Let $`\varphi,\Phi`$ be the standard normal density and distribution function. Define

```math
 \begin{aligned}
 B_n&=nC+\sqrt{nV}\,\Phi^{-1}(\varepsilon)+\tfrac12\log n,\qquad
 \beta=\sqrt V(k_1-k_0)\varphi(1)/3,\\
 D_n&=B_n+\beta\log n-\log(M^*/d).
 \end{aligned}
```

The following kernel depends on the channel only through the direction $`(D,E)`$:

```math
 \begin{aligned}
 p(\lambda)&=\lambda^{-1/2}\mathbb E[Z{\bf1}_{|Z|\ge1}],
             \qquad Z\sim N(\sqrt\lambda,1-\lambda),\quad 0<\lambda<1,\\
 K(\lambda)&=2\varphi(1)\{D+E p(\lambda)\},\qquad
 \mu=\int_0^1 K(\lambda)^2\,d\lambda .
 \end{aligned}                                                       \tag{1}
```

Extend by the one-sided limits $`p(0)=2(\varphi(1)+1-\Phi(1))`$, $`p(1)=1/2`$, obtained by differentiation at zero mean and standardization at mean tending to one. In particular $`0<\inf\mu\le\sup\mu<\infty`$, by continuity, nonconstancy and compactness.

**Theorem 1.** Along every family with $`c\to0`$ and $`b\ne0`$,

```math
 \boxed{\displaystyle
    \lim_{c\to0}\limsup_{n\to\infty}
       \sup_{d\ge1}\left|\frac{D_n}{\eta^2\log n}-\frac{\mu}{2}\right|=0 .}       \tag{2}
```

Here U is uniformly bounded, C and V stay in compact subintervals of $`(0,\infty)`$, $`k_1-k_0`$ stays bounded below by a positive constant and $`\varepsilon`$ stays in a compact subinterval of $`(0,1)`$. The alphabets need not be fixed across the outer limit. There is no restriction on $`a/b`$.

For example at $`a=0`$ the penalty per log n is, to leading order, $`2\varphi(1)^2 b^4\int_0^1p^2`$; if $`0<|b|\ll |a|`$ with $`b/a\to0`$, it is $`2\varphi(1)^2a^2b^2`$. More generally it is

```math
                2\varphi(1)^2 b^2\int_0^1(a+b p(\lambda))^2\,d\lambda .
```

In particular opposite signs can reduce but cannot cancel it. For fixed small nonzero b the assertion controls upper and lower limits; it need not assert existence of a limit in n. For estimates also covering bounded $`\eta^2\log n`$ see [Q, Theorem 1].

### 2. Score accounting and quadratic tests

For a fixed deterministic code use the true message and outputs, including the message in the filtration. For input $`x_i`$, accumulated log likelihood $`Z_i`$ relative to the product output law, and threshold $`\tau`$, set

```math
 t_i=n-i+1,\quad X_i=U_{x_i}(Y_i),\quad
 R_i=s+\sum_{j\le i}X_j,\quad s=(nC-\tau)/\sqrt V,\quad
 \chi(z)={\bf1}_{|z|\ge1},\quad h(z)=(z^2-1)\varphi(z).
```

Thus $`R_n=(Z_n-\tau)/\sqrt V`$. If $`\chi_i`$ denotes the type at i and $`z_i=R_{i-1}/\sqrt{t_i}`$, [Q, §2] gives

```math
 \begin{aligned}
 \Pr(R_n\ge0)&=\Phi(s/\sqrt n)+
     \frac{\beta\log n}{\sqrt{nV}}\varphi(s/\sqrt n)
       -\frac{k_1-k_0}{6\sqrt n}\sum_i L_i+O(n^{-1/2}),\\
 L_i&=\sqrt n\,t_i^{-3/2}\mathbb E[|\chi_i-\chi(z_i)|\,|h(z_i)|].
 \end{aligned}                                                       \tag{3}
```

Also unit intervals at step l have mass $`O((1+l)^{-1/2})`$; the Gaussian Kolmogorov error there is $`O(\log(2l)/\sqrt l)`$ for $`l\ge1`$. These estimates are uniform in the starting shift and the code, including after any fixed history with the remaining length. For the converse use $`\tau=\log(M/d)-\tfrac12\log n`$. Write $`\mathcal A`$ for success and $`D_*=\Pr(R_n\ge0,\mathcal A^c)`$. By counting the at most d listed messages on each output string, for any output event B and $`v\ge0`$,

```math
 \Pr(\mathcal A)\le\Pr(R_n\ge0)-D_*+n^{-1/2},
 \qquad \Pr(\mathcal A,R_n\le v,B)\le n^{-1/2} e^{\sqrt V v}Q^n(B).  \tag{4}
```

We need an elementary bound under $`Q^n`$. Write $`F_i=F(Y_i)`$ and

```math
                T=\sum_{i<j} w_{ij} F_i F_j,\qquad
                |w_{ij}|\le C'/t_i.
```

Uniformly for sufficiently small real u (depending on $`C'`$),

```math
            \log \mathbb E_{Q^n} e^{uT}
              \le \tfrac12 u^2\sum_{i<j}w_{ij}^2
                                      +O(|u|^3\log(2n)).            \tag{5}
```

Indeed T is affine in each flag separately, so replacing the independent fair signs one by one by independent standard Gaussians increases this exponential moment by the inequality for hyperbolic cosine. The symmetric matrix H with these off-diagonal weights and zero diagonal has bounded operator norm: use Schur's test with weights $`t_i^{-1/2}`$, summing $`1/\max(t_i,t_j)`$ against these weights. The Gaussian moment is $`\det(1-uH)^{-1/2}`$, and the trace expansion with $`\operatorname{tr}H^2=2\sum w_{ij}^2=O(\log(2n))`$ proves (5).

### 3. Measuring the cost under the bridge

First we prove the lower bound on the deficit. All constants below are uniform as in §1 unless other dependence is indicated. We use $`o_n(1)`$ for a quantity tending to zero in the **inner** limit, and $`o_c(1)`$ for the outer limit. In a converse for attainable sizes it suffices to use $`|s|\le C'\sqrt n`$ with a large uniform constant: larger s gives a stronger size bound, smaller s cannot achieve the success target by (3),(4). We can also suppose that

```math
                     \sum_i L_i\le C''\eta^2\log n
```

for a sufficiently large fixed $`C''`$; otherwise (3) gives the required loss already, since $`k_1-k_0`$ is bounded away from zero. Fix a small $`\delta>0`$, less than $`\inf\mu/8`$, and take

```math
          w=(\mu/2-\delta)\eta^2\log n/\sqrt V.
```

For small c then large n this lies in $`[1,\log n]`$. Choose $`0\le\psi\le1`$ smooth supported inside $`(0,1)`$ with $`a_\psi=\int\psi\ge1-\delta`$; write $`G_t`$ for the centered Gaussian density of variance t, $`f_t=G_t*\psi(\,\cdot\,/w)`$. For a small fixed $`0<\zeta<1/4`$, take $`m_0=\lfloor n^{\zeta/2}\rfloor`$, $`\Psi=f_{m_0}(R_{n-m_0})`$, and use the bridge probability with density $`\Psi/\mathbb E\Psi`$, indicated by a tilde. From [Q, (6),(7)] (their proof works for this $`m_0`$ without change),

```math
 \begin{aligned}
 \mathbb E\Psi&=(a_\psi\varphi(s/\sqrt n)+o_n(1))w/\sqrt n,\\
 \left|\mathbb E[{\bf1}_B(\Psi-\psi(R_n/w))]\right|&\ll_\psi n^{-1/2}
                    \quad(B\text{ known by time }n-m_0).
 \end{aligned}                                                       \tag{6}
```

For the mass formula apply [Q, (7)] at the midpoint, then the Kolmogorov estimate and the variation $`O(w/\sqrt n)`$ of the smoothed weight there.

We spell out the change in the two-insertion computation, since retaining the full kernel instead of a single signed contrast is essential. On $`\mathcal R=\{(u,v):1\le u<2,\ 0<v<u\}`$ let $`g`$ be a fixed finite sum of weighted indicators of half-open dyadic rectangles bounded away from $`v=0,u`$. Requiring bounds depending on g only through the rectangles and an upper bound on the coefficients allows them to depend on $`(D,E)`$. For dyadic r with $`n^\zeta\le r\le n^{1-\zeta}`$, put

```math
 T_r=\frac1r\sum_{i<j}g(t_i/r,t_j/r)F_i F_j,\qquad
 d_r=\sum_{\text{slots in the rectangles at scale }r}L_i,\quad
 J_g=\int_{\mathcal R}g(u,v)K(v/u)\frac{du\,dv}u .
```

The sum for $`d_r`$ uses both coordinate projections. For a fixed large power of two $`\Lambda`$ let $`\mathcal H_r=\mathcal F_{n-\Lambda r}`$. Then

```math
 \widetilde{\mathbb E} T_r^2\ll_{g,\psi}1,\qquad
 \widetilde{\mathbb E}
 \left|\widetilde{\mathbb E}(T_r\mid\mathcal H_r)-\eta J_g\right|
   \ll_{g,\psi} |b|\sqrt{d_r}+ c^2/\sqrt\Lambda+o_n(1).             \tag{7}
```

The last error may depend on $`\Lambda`$; the displayed leading constants do not.

Here are details of (7). It suffices to take one rectangle $`I\times J`$ of coefficient one, with earlier slots in I and later slots in J. In [Q, (9)–(13)] take all signs one on I. Those estimates use only bounded sums on the two windows and a gap comparable to r; the zero-sum choice of signs there was used only after (13). The same estimates hold here: all relevant remaining times are comparable to r, the prefix length is at least $`n/2`$ and $`m_0^{-1/2}`$ times any fixed power of $`\log n`$ tends to zero. In [Q, (11)] the interval for the position may be expanded to any fixed multiple of $`\sqrt r`$ by its gap estimate. In detail, the terminal weight may be replaced at the end of J using [Q, (7)] with the flag sums cut at $`\log n`$; the discarded tails are negligible by bounded-increment concentration. This and [Q, (9)] give the second moment in (7). Denote by $`\chi_\xi`$ a smooth even cutoff between zero at $`|z|\le1-\xi`$ and one at $`|z|\ge1+\xi`$, monotone for $`z\ge0`$, derivatives of order l bounded by $`O_l(\xi^{-l})`$, and use $`\xi=(\log n)^{-2}`$. The two conditional insertions [Q, (10)] now give, in the original $`L^1`$ norm,

```math
 \begin{aligned}
 \mathbb E(\Psi T_r\mid\mathcal H_r)
   &=\frac1r\sum_{i\in I,\ j\in J}
       \mathbb E(Q_{ij}(R_{i-1})\mid\mathcal H_r)
       +O_{L^1}\!\left(\frac w{\sqrt n}(|b|\sqrt{d_r}+o_n(1))\right),\\
 Q_{ij}(x)&=(a+b\chi(x/\sqrt{t_i}))\,
       \partial_x\left[G_{j-i}*
         \big((a+b\chi_\xi(\,\cdot\,/\sqrt{t_j})) f'_{t_j}\big)\right](x).
 \end{aligned}                                                       \tag{8}
```

Indeed each policy replacement in [Q, (12)] is multiplied by b, first in changing $`a+b\chi_j`$, then in changing $`a+b\chi_i`$. The derivative bounds after [Q, (13)] use the gap and incur no inverse cutoff losses. Taylor remainders with inverse cutoff powers are negligible since $`r\ge n^\zeta`$.

Replace the conditional positions in (8) by $`N(R_{n-\Lambda r},\Lambda r-t_i)`$ as in [Q, §5]: variation $`O(w/r^{3/2})`$ gives per pair an error $`O(w r^{-2}\log n)`$ needed only for initial positions within $`O(\sqrt{\Lambda r\log n})`$ of zero, of probability $`O(\sqrt{\Lambda r\log n/n})`$; larger distances give arbitrary power savings by concentration. Now flatten these densities to $`G_{\Lambda r}(R_{n-\Lambda r})`$ **even in the constant part**. The derivative estimate in [Q, §5] costs $`O((w/\sqrt n)c^2/\sqrt\Lambda)`$, since the envelope of $`Q_{ij}`$ has a factor $`c^2`$. By [Q, (15)],

```math
  \int Q_{ij}(x)\,dx
        = a_\psi w\,\eta K(t_j/t_i)/t_i+o_n(w/r).
```

The constant part integrates to zero. Replace $`a_\psi wG_{\Lambda r}(R_{n-\Lambda r})`$ by $`\mathbb E(\Psi\mid\mathcal H_r)`$ at cost $`o_n(w/\sqrt n)`$ as in [Q, (14)]. Riemann summation, then division by the conditional mass and integration under the bridge law, proves (7). In particular no independence of the windows given the terminal event is asserted.

Let $`m\sim(1-2\zeta)\log n/\log2`$ be the number of scales. The sum of the $`d_r`$ is at most $`C_g\sum_i L_i`$ by bounded overlap. Split the dyadic exponents into a fixed number of residue classes large enough that, in decreasing order of r in each class, $`T_r`$ is known by the next conditioning time. Under the bridge law the differences from their conditional means are then orthogonal within each class. Thus (7) and Cauchy–Schwarz give, for $`T=\sum_r T_r`$,

```math
 \frac{\widetilde{\mathbb E}|T-m\eta J_g|}{\eta\log n}
      \ll_{g,\psi}|b|+\frac{c^2}{\eta\sqrt\Lambda}+o_n(1).
```

The number of classes only enters the vanishing term from the centered differences. For each channel choose $`\Lambda`$ so the second term is at most c. This is a reason for the order of limits.

Approximate $`K(v/u)/u`$ in $`L^2(\mathcal R)`$ by g, with bounded coefficients and a common finite dyadic partition for all directions, to any prescribed accuracy depending on $`\delta`$. The squared norm being approximated is $`\mu\log2`$. Pairs at different scales are disjoint as pairs since their first coordinates lie in disjoint shells. Hence

```math
           \sum_{i<j}w_{ij}^2=m\int_{\mathcal R} g^2+o_n(m)
```

for the weights of T, and (5) applies. Choose $`\zeta`$ and the approximation error small enough that $`mJ_g/\log n`$ and $`\sum w_{ij}^2/\log n`$ are each within $`\delta/16`$ of $`\mu`$ for large n. It follows that for

```math
               B=\{T\ge(\mu-\delta/4)\eta\log n\}
```

the bridge probability of its complement is at most $`o_c(1)+o_n(1)`$ (with $`\delta`$ fixed). But (5) at $`u=\eta`$ gives

```math
                   Q^n(B)\le n^{-(\mu/2-\delta/2)\eta^2}
```

for small c and large n. Use (6) **once** for this event, and subtract the successful part by (4). We get

```math
       D_*\ge\big(a_\psi\varphi(s/\sqrt n)-o_c(1)-o_n(1)\big)w/\sqrt n.
```

Inverting (3),(4) in the central range, where the normal density is bounded away from zero, proves the lower bound in (2) after sending $`\delta`$ to zero. More explicitly, move the skew term and this loss into the normal argument, with quadratic error $`O(\log^2n/n)`$. The loss in log size is at least
$`(1-\delta-o_c(1)-o_n(1))(\mu/2-\delta)\eta^2\log n`$.
The same converse holds after fixing random tapes for an average upper bound.

### 4. Two scores with a memory of the flags

For the other direction we use a possibly different test, this time with a polynomial $`k(\lambda)=\sum_{l=1}^m k[l]\lambda^l`$ with no constant term. Such polynomials are dense in $`L^2[0,1]`$. Here m denotes its degree, not the number of scales. Write $`\langle\, ,\,\rangle,\|\cdot\|_2`$ for the usual integral inner product and norm on $`[0,1]`$, and put

```math
          T_k=\sum_{i<j}\frac{k(t_j/t_i)}{t_i} F_i F_j.
```

The sum of the squared weights is $`\|k\|_2^2\log n+O_k(1)`$ by summation of Riemann errors. Bounds depending on k can be taken uniformly for a fixed degree and bounded coefficients.

Use the smooth policy $`\chi_{\eta^2}`$ of §3. In the next lemma x has two coordinates; set

```math
 \rho=a^2,\qquad \omega_i=\chi_{\eta^2}(x_i),\qquad c_i=a+b\omega_i,\qquad
 v=D(\omega_1+\omega_2)+E\omega_1\omega_2 .
```

Thus $`c_1c_2=\rho+\eta v`$.

**Lemma 2.** Let Y be a two-dimensional process of bounded increments, from any deterministic start. At each slot j with $`t=t_j`$, put $`x=Y_{j-1}/\sqrt t`$. Given the full past the next flag is a fair sign, the score increment vector X is centered with unit variances, and

```math
        \mathbb E[X_1 X_2\mid\text{past}]=c_1c_2,\qquad
        \mathbb E[X_i F_j\mid\text{past}]=c_i\quad(i=1,2).
```

For $`0\le r\le1`$ and $`A\ge0`$,

```math
 \mathbb E[e^{-r\eta T_k};\ |Y_n|\le A]
  \le C_{a,b,k}(1+A)^6
   n^{-1+\eta^2\{\mu-2r\langle k,K\rangle+r^2\|k\|_2^2/2+o_c(1)\}} .             \tag{9}
```

Dependence on the fixed increment bound is implicit. No independence between the scores is needed. The prefactor is not asserted uniform in the outer limit.

For the proof, just before slot j record

```math
    y_l=t^{\nu_l}\sum_{i<j}\frac{F_i}{t_i^{l+1}},
       \qquad \nu_l=l+1/2,\quad R(y)=\sum_l k[l] y_l,\quad
       \partial_*=\sum_l\partial_{y_l}.
```

Thus $`T_k`$ adds $`R(y)F_j/\sqrt t`$ and at $`t>1`$

```math
        x'=(1-1/t)^{-1/2}(x+X/\sqrt t),\qquad
        y_l'=(1-1/t)^{\nu_l}(y_l+F_j/\sqrt t).
```

Always $`|y|\le C_m\sqrt t`$, by summing $`t^{l+1/2}\sum_{u>t}u^{-l-1}`$ for $`l\ge1`$. This explains why we omit the constant term.

Let $`\Sigma`$ have diagonal one and off-diagonal $`\rho`$, with Gaussian density q on the plane. Define the following operators:

```math
 \begin{aligned}
 \mathcal L_\rho &=1+\tfrac12 x\cdot\nabla_x+
                         \tfrac12\operatorname{tr}(\Sigma\nabla_x^2),\\
 \mathcal A&=\tfrac12\partial_*^2-\sum_l\nu_l y_l\partial_{y_l},
 &\mathcal D&=\sum_i c_i\partial_{x_i}\partial_*,\\
 \mathcal L&=\mathcal L_\rho+\mathcal A+\mathcal D,\\
 \mathcal B&=v\partial_{x_1 x_2}
                   -r R(y)(\partial_*+\sum_i c_i\partial_{x_i}),
 &\mathcal C&=r^2R(y)^2/2 .
 \end{aligned}                                                       \tag{10}
```

The last is a multiplication operator. For a smooth test $`t^{-\alpha}H(x,y)`$, the differential term of its tilted next value minus its current value, after multiplication by $`t^{\alpha+1}`$, is

```math
                 (\alpha-1+\mathcal L+\eta\mathcal B+\eta^2\mathcal C)H .
```

This follows by expanding the two updates and the factor $`e^{-r\eta R(y)F_j/\sqrt t}`$ through order $`1/t`$; in particular $`\mathcal D`$ uses the full covariance with the flag.

### 5. Two triangular inversions

We construct smooth functions $`P_1,P_2`$ polynomial in y of degree at most one and two, respectively, by

```math
 \mathcal L P_1=-\mathcal B q+\lambda_1 q,\qquad
 \mathcal L P_2=-(\mathcal B P_1+\mathcal C q)+\lambda_2 q.          \tag{11}
```

The needed coefficient identity is

```math
   \lambda_1/\eta+\lambda_2
                =\mu-2r\langle k,K\rangle+r^2\|k\|_2^2/2+o_c(1),
                  \qquad |\lambda_1|\ll_k\eta,\quad |\lambda_2|\ll_k1.             \tag{12}
```

We give details because a bound with an extra factor $`\log(1/\eta)`$ here need not suffice even if multiplied by a power of c.

Write

```math
  \mathcal P_u f(x)=q(x)\,\mathbb E[(f/q)
           (e^{-u/2}x+\sqrt{1-e^{-u}}\,G)],\qquad G\sim N(0,\Sigma).
```

This is the density Ornstein–Uhlenbeck semigroup generated by $`\mathcal L_\rho`$, as follows by differentiating and using Gaussian integration by parts. It preserves the integral. To solve $`\mathcal L P=-H+\lambda q`$, start at top degree in y and descend. At a monomial $`y^\gamma`$ of degree $`>0`$, set $`\nu_\gamma=\sum_l\nu_l\gamma_l`$ and put

```math
       P_\gamma=\int_0^\infty e^{-\nu_\gamma u}
                                     \mathcal P_u H_\gamma^*\,du ,
```

where $`H_\gamma^*`$ is the coefficient in H **plus** the contributions to this monomial from $`\mathcal D+\partial_*^2/2`$ on already constructed higher terms of P. This solves $`(\mathcal L_\rho-\nu_\gamma)P_\gamma=-H_\gamma^*`$. At degree zero take $`\lambda=\int H_0^*\,dx`$ and integrate $`\mathcal P_u(H_0^*-\lambda q)`$ without exponential discount. These choices give (11) successively.

We record quantitative estimates used below. Say a coefficient has size N if its absolute value is bounded by $`N C_k q(x)(1+|x|)^{C_k}`$, with the exponent and constant allowed to vary between finitely many estimates. All inputs below are smooth with each fixed number of derivatives of size at most a fixed inverse power of $`\eta`$, by the cutoff construction and successive inversions. As in [Q, §6], an input of size N to the displayed inversion gives output and first derivatives of size $`O(N)`$ and second derivatives of size $`O(N\log(2/\eta))`$, for the N used here. Indeed, after extracting q, differentiating the Gaussian kernel costs $`O(u^{-j/2})`$ at order j for small u; also use direct differentiation on a sufficiently small inverse-power cutoff in time, that is, $`0<u<\eta^{C_k}`$ for large $`C_k`$. At $`u\ge1`$ the discount suffices, or the zero-mean condition gives exponential decay by interpolation to the stationary Gaussian. Higher fixed orders preserve bounds by inverse powers. All estimates use uniformly elliptic $`\Sigma`$. These assertions also follow with a separate prefactor c when the input and its derivative bounds contain that factor.

Write $`P_{j,[l]}`$ for the coefficient of $`y_l`$ in $`P_j`$, and $`P_{j,0}`$ for the constant coefficient. For $`P_1`$ the linear coefficients are

```math
 P_{1,[l]}=-r k[l]\int_0^\infty e^{-\nu_l u}
                      \mathcal P_u\big(\textstyle\sum_i c_i\partial_i q\big)\,du .
                                                                    \tag{13}
```

They and their first derivatives have size $`O(c)`$; here and below $`\partial_i`$ alone is an x derivative. The constant input is $`v\partial_{12}q+\sum_{i,l}c_i\partial_i P_{1,[l]}`$ of size $`O(1)`$, with second summand of size $`O(c^2)`$. Thus $`P_{1,0}`$ and its first derivatives have size $`O(1)`$.

For $`P_2`$, the quadratic input is $`r^2 R^2q/2`$ plus terms of size $`O_k(c^2)`$ from (13). Its quadratic coefficients and their first derivatives have size $`O_k(1)`$. The linear input at l has size $`O_k(c)`$ **apart from** $`v\partial_{12}P_{1,[l]}`$. Even this term gives a linear coefficient of size $`O_k(c)`$ after inversion: write

```math
 v\partial_{12}P_{1,[l]}
   =\partial_1(v\partial_2P_{1,[l]})-(\partial_1 v)\partial_2P_{1,[l]}.
```

In $`\mathcal P_u`$ move the first derivative in the first term to the conditional Gaussian density divided by q, costing $`O(1+u^{-1/2})`$ times a polynomial after Gaussian integration. In the second term $`|\partial_1v|`$ is bounded by a constant times the absolute cutoff derivative in coordinate one, of integral two there. Its integral against the same conditional Gaussian, with polynomial weights, has the same bound by the marginal density estimate and conditional Gaussian moments. The discount makes both estimates integrable. Thus $`P_{2,[l]}`$ has size $`O_k(c)`$ without any logarithm. All coefficients of both correctors and their derivatives up to order two have size at most $`O_k(\log^{C_k}(2/\eta))`$ by the cruder inversion estimates above.

### 6. Reading the two constants

We verify (12). All limiting statements below can be read along subsequences on which $`(D,E)`$, r and the polynomial coefficients converge. The boundedness conditions on these data then give the indicated uniform errors.

First,

```math
 \lambda_1=\int v\partial_{12}q\,dx
                 +\sum_{i,l}\int c_i\partial_i P_{1,[l]}\,dx .
```

In the first integral only $`E\omega_1\omega_2`$ contributes. At correlation zero the integral vanishes by parity; differentiating the density there gives $`x_1x_2\varphi(x_1)\varphi(x_2)`$. Taylor expansion with integrable remainder uniform in the cutoff gives

```math
        \int v\partial_{12}q
          = E\rho\{(2\varphi(1))^2+o_c(1)\}
          = \eta D^2\{(2\varphi(1))^2+o_c(1)\}.
```

Indeed $`\int_{|x|\ge1}(x\varphi(x))'\,dx=-2\varphi(1)`$, and $`E\rho=\eta D^2`$.

In each remaining integral the constant a in the **outer** $`c_i`$ integrates to zero, so extract b. Insert (13). We may set $`\rho=0`$ in the kernel and density with total error $`o_c(\eta)`$. To see this, integrate the outer cutoff by parts and divide the inner function by c. The resulting values at coordinate $`x_i`$ within $`\eta^2`$ of $`\pm1`$ have integrable Gaussian-polynomial bounds in the other coordinate, uniformly in u, with the time discount. For each $`u>0`$, the conditional Gaussian smooths the bounded cutoffs times linear functions and makes these values converge as $`\rho\to0`$ to those with independent coordinates, by dominated convergence (also along subsequences for $`a/c,b/c`$). The cutoff derivative has total variation mass two. This proves the claimed error since $`|b|c=\eta`$.

At $`\rho=0`$ only the same-coordinate inner terms contribute, by oddness in the other coordinate. Let $`\mathcal P_u^{(1)}`$ denote the one-dimensional density operator, and write $`\omega=\chi_{\eta^2}`$. For fixed $`u>0`$, putting $`\lambda=e^{-u}`$,

```math
 \int \omega\,\partial_x\mathcal P_u^{(1)}
                    ((a+b\omega)\varphi')\,dx
       =2\varphi(1)\sqrt\lambda\{a+b p(\lambda)\}+o_c(c).
```

This is evaluation at $`-1`$ minus evaluation at 1 in the sharp limit, using the same Gaussian in (1); the error divided by c is dominated under the time discount as above. There are two coordinates, and $`e^{-\nu_l u}\sqrt\lambda\,du`$ transforms to $`-\lambda^l\,d\lambda`$. Consequently

```math
           \lambda_1/\eta
           =D^2(2\varphi(1))^2-2r\langle k,K\rangle+o_c(1).         \tag{14}
```

For $`\lambda_2`$, the term $`\int\sum_{i,l}c_i\partial_i P_{2,[l]}\,dx`$ tends to zero by integration by parts and the log-free size bound in §5. The term from $`\partial_*^2/2`$ on the quadratic coefficients of $`P_2`$ is

```math
     \frac{r^2}2\sum_{l,j}\frac{k[l]k[j]}{\nu_l+\nu_j}+O_k(c^2)
           =\frac{r^2}2\|k\|_2^2+O_k(c^2),
```

since a coefficient of $`y_l y_j`$ has discount $`\nu_l+\nu_j`$, and the integral in x is preserved. This leaves just

```math
                          \int v\,\partial_{12}P_{1,0}\,dx .
```

Again only $`E\omega_1\omega_2`$ contributes. Integrate by parts in both variables. On compact sets $`P_{1,0}`$ differs by $`o_c(1)`$ from

```math
  \int_0^\infty\mathcal P_u^{(0)}
   \left[\{D(\chi(x_1)+\chi(x_2))+E\chi(x_1)\chi(x_2)\}
                          x_1x_2\varphi(x_1)\varphi(x_2)\right]du,                 \tag{15}
```

where superscript 0 now means zero correlation in two dimensions. Indeed the contribution of $`\mathcal D`$ to the input has size $`O_k(c^2)`$, and for the centered main term we have the uniform exponential tail in u from §5. For each fixed positive u use Gaussian smoothing and dominated convergence locally uniformly; the small-u part costs its length times a compact-set bound. The integral (15) is continuous and odd in each coordinate. Thus the four boundary values give four times its value at $`(1,1)`$, times E. By (1) and the substitution $`\lambda=e^{-u}`$ the result is

```math
      (2\varphi(1))^2 E\int_0^1
                    (2D p(\lambda)+E p(\lambda)^2)\,d\lambda +o_c(1).
```

Combining with (14) proves (12).

### 7. A positive test in discrete time

Set

```math
 \begin{aligned}
 R_0(x,y)&=(1+|x|^2)^{-3}\exp(\kappa|y|^2),\\
 H&=q+\eta P_1+\eta^2 P_2+\eta^{5/2}R_0,\qquad
 1-\alpha=\eta\lambda_1+\eta^2\lambda_2+\eta^{9/4}.
 \end{aligned}                                                       \tag{16}
```

Choose $`\kappa>0`$ small depending only on the fixed memory dimension. For small c,

```math
 H\asymp q+\eta^{5/2}R_0,\qquad
       (\alpha-1+\mathcal L+\eta\mathcal B+\eta^2\mathcal C)H\le0.   \tag{17}
```

For positivity use Young's inequality: the cube of the absolute corrector sum divided by $`q^2R_0`$ is $`O_k(\eta^3\log^{C_k}(2/\eta))=o(\eta^{5/2})`$ by the polynomial bounds and Gaussian decay. For the differential inequality, applied to $`R_0`$ and divided by it the operator is bounded above by a strictly negative constant outside a fixed compact set. In fact the spatial part tends to $`1-3=-2`$ as $`|x|\to\infty`$, while the memory part is at most $`C_m\kappa-c_m\kappa |y|^2`$ by smallness of $`\kappa`$. The mixed and tilt terms there are bounded in magnitude by

```math
      C_k\{c\kappa|y|+\eta(1+|y|+\kappa|y|^2)+\eta^2 |y|^2\},
```

using bounded spatial derivative ratios, and $`\alpha-1=O_k(\eta^2)`$. On the first three terms of H, (11) leaves $`-\eta^{9/4}q`$ and an error $`O_k(\eta^3\log^{C_k}(2/\eta)R_0)`$. This includes the term involving $`\lambda_1 P_1`$ because $`\lambda_1=O_k(\eta)`$. The error is absorbed outside the compact set, and on it the negative q term dominates all remaining terms, proving (17).

For all sufficiently large t, depending on $`a,b,k`$, and all feasible states,

```math
   \mathbb E_{\rm past}
      \left[e^{-r\eta R(y)F_j/\sqrt t}(t-1)^{-\alpha}H(x',y')\right]
       \le t^{-\alpha}H(x,y)\big(1+C_{a,b,k}t^{-3/2}\big).          \tag{18}
```

We justify the memory tails separately. With y bounded by a fixed constant, after dividing by $`t^{-\alpha}`$, Taylor through second order has remainder at most $`C_{a,b,k} t^{-3/2}(1+|x|^2)^{-3}`$, uniformly even for large x. Indeed the update in x is $`X/\sqrt t+x/(2t)+O((1+|x|)/t^{3/2})`$; along the interpolation the spatial weight is comparable, and each spatial derivative of order l brings an extra decay factor $`(1+|x|)^{-l}`$ in this bound. The analogous y expansion has linear noise $`F_j/\sqrt t`$ and drift $`-\nu_l y_l/t`$. The order $`1/t`$ calculation is (10), so (17) proves (18) on this region.

For large y use $`|y|\le C_m\sqrt t`$. The joint memory and tilt factor for $`R_0`$, divided by the original memory factor, is $`\exp(A_0+B_0 F_j)`$, where

```math
 A_0=\kappa\sum_l\{((1-1/t)^{2\nu_l}-1)y_l^2+(1-1/t)^{2\nu_l}/t\},
 \qquad B_0=\frac{2\kappa\sum_l(1-1/t)^{2\nu_l}y_l-r\eta R(y)}{\sqrt t}.
```

Hence $`A_0\le C_m\kappa/t-\kappa |y|^2/t`$ and $`|B_0|\le C_k(\kappa+\eta)|y|/\sqrt t`$. By fairness and the hyperbolic cosine bound its conditional mean is at most
$`\exp(C_m\kappa/t-\kappa |y|^2/(2t))`$, choosing $`\kappa`$ small then c small. The spatial and time ratio for $`R_0`$ is $`1+\ell(x)\cdot X/\sqrt t+O_k(t^{-1})`$ with bounded $`\ell`$. Since X is centered, the contribution from this extra linear term is $`O_k(|y|/t)`$, by the boundedness of $`A_0,B_0`$ and the bound on $`B_0`$. For sufficiently large $`|y|`$ the resulting mean ratio is at most $`1-c_k'\kappa |y|^2/t`$ with $`c_k'>0`$, by boundedness of $`|y|^2/t`$.

For the q and polynomial terms in (16) the absolute **expected difference** under the tilted step, still dividing by $`t^{-\alpha}`$, is bounded by

```math
          C_{a,b,k} t^{-1}(1+|y|)^{C_k}(1+|x|^2)^{-3}.
```

Indeed the zeroth term cancels, the terms linear in the centered noises have zero expectation, drift is $`O((1+|x|+|y|)/t)`$ with the corresponding spatial derivative decay, and squared noise and tilt errors use the bounded tilt argument. This uses only fixed derivative bounds; interpolation in y stays within $`O_k(1)`$ of its initial value. The exponential memory factor of $`R_0`$ therefore dominates this difference in the negative term just proved once $`|y|`$ exceeds a fixed constant depending on $`a,b,k`$. Apply the bounded-y argument on the rest. This establishes (18).

Iterate (18) down to a fixed sufficiently large remaining count $`t_0=t_0(a,b,k)`$; the error factors have bounded product. The initial H is bounded since the memory starts at zero. On the event $`|Y_n|\le A`$, bounded increments give $`|Y_{n-t_0}|\le A+C't_0`$, so the test at $`t_0`$ is at least $`c_{a,b,k}'(1+A)^{-6}`$ by (17). The tilt factors in the last $`t_0`$ slots are bounded by a fixed constant in product, again using $`|y|\le C_m\sqrt t`$. This gives (9) by (12),(16), also enlarging the constant for $`n\le t_0`$.

### 8. Interpolating before coding

Use the tree construction of [Q, §8] with the narrower transition width $`\eta^2`$. For a threshold $`\tau'`$, at each node independently given the past use the input law

```math
                 (1-\chi_{\eta^2}(z_i))P_0+\chi_{\eta^2}(z_i)P_1,
       \qquad z_i=R_{i-1}/\sqrt{t_i},\quad s=(nC-\tau')/\sqrt V .
```

For every drawn tree (up to null events), (3) incurs $`\sum L_i=O(1+\eta^4\log n)`$. Indeed a wrong type requires $`||z_i|-1|\le\eta^2`$, where $`|h(z_i)|\ll\eta^2`$; for $`t_i\le n/2`$ the strip has probability $`O((1+\eta^2\sqrt{t_i})/\sqrt n)`$ by unit intervals, and the other slots cost $`O(1)`$ in total.

For an output string define, for integers $`j\ge0`$,

```math
 A_j=\mathbb E_{\rm tree}
       \left[e^{Z_n}{\bf1}_{\tau'+j\le Z_n<\tau'+j+1}\right].
```

Impossible branches contribute zero. For each fixed string the tree law weighted by $`e^{Z_n}`$ has mass one since each node law P induces Q. Its next letter on the string has posterior $`P(x)W_x(y_i)/Q(y_i)`$. Given a common output string sampled under $`Q^n`$, draw two independent such posteriors. Equivalently, at each step draw the common Q output and then the two conditionally independent letters given the past and this output. Marginally each letter-output pair is the node law followed by the channel. Thus its normalized score is centered with variance one and covariance $`c_i`$ with the flag, in the coordinate notation of §4. Its conditional mean given the output and past is $`c_i F`$ by the reverse hypothesis in §1. This gives covariance $`c_1c_2`$ of the two scores **given the past**. Apply (9) to the two positions with their common deterministic starting shift; both landing in interval j implies a final norm $`O(1+j)`$. Consequently

```math
 \mathbb E_{Q^n}[A_j^2 e^{-r\eta T_k}]
      \le C_{a,b,k}(1+j)^6
         n^{-1+\eta^2\{\mu-2r\langle k,K\rangle+r^2\|k\|_2^2/2+o_c(1)\}}.        \tag{19}
```

Fix $`0<\theta<1`$ and set $`r=1-\theta`$. By Hölder,

```math
 \mathbb E_{Q^n} A_j^{1+\theta}
  \le \big(\mathbb E_{Q^n} A_j^2 e^{-r\eta T_k}\big)^{(1+\theta)/2}
           \big(\mathbb E_{Q^n} e^{(1+\theta)\eta T_k}\big)^{(1-\theta)/2}.
```

Use (5),(19). In the exponent beyond $`-(1+\theta)/2`$, the coefficient of $`\eta^2`$ is at most

```math
 \frac{1+\theta}2
       \{\mu-2(1-\theta)\langle k,K\rangle+(1-\theta)\|k\|_2^2\}+o_c(1)
     =\frac{1+\theta}2\{\theta\mu+(1-\theta)\|k-K\|_2^2\}+o_c(1).
```

Thus for any small $`\delta>0`$, take $`\theta`$ sufficiently small, then k close enough to K in $`L^2`$, and then c sufficiently small, to get

```math
 \mathbb E_{Q^n} A_j^{1+\theta}
       \le C_{a,b,\delta}(1+j)^6
          n^{-(1+\theta)/2+\theta\eta^2(\mu/2+\delta/2)}.          \tag{20}
```

All degree and coefficient bounds can be fixed before taking c small: approximate the functions 1 and p once, for example by continuous approximation followed by multiplying a polynomial approximation by $`1-(1-\lambda)^N`$ for large fixed N.

Generate $`2M`$ independent trees and list the d highest likelihoods with a fixed tie order, taking

```math
                \tau'=\log(M/d)-\{1/2-(\mu/2+\delta)\eta^2\}\log n .
```

For a random true tree, output and interval j have joint mass $`Q^n(y^n)A_j(y^n)`$. Given the true path in this interval and the output, the probability of being displaced is bounded by one and by $`(2M/d)e^{-\tau'}\sum_{l\ge j} e^{-l}A_l`$, by counting competitors even at ties. Raise the latter bound to $`\theta`$, then use subadditivity and Hölder. The expected miss probability above threshold is at most

```math
 \begin{aligned}
 &((2M/d)e^{-\tau'})^\theta
 \sum_{l\ge j\ge0}e^{-\theta l}
       (\mathbb E_{Q^n}A_j^{1+\theta})^{1/(1+\theta)}
       (\mathbb E_{Q^n}A_l^{1+\theta})^{\theta/(1+\theta)}\\
 &\hspace{25mm}\ll_{a,b,\delta} n^{-1/2-\theta\eta^2\delta/2},
 \end{aligned}
```

by (20). Fix a realization and keep M trees with individual losses at most twice the expectation bound. Removing competing trees cannot increase a loss. In (3) the incurred skew loss is $`O((1+\eta^4\log n)/\sqrt n)`$, uniformly tree by tree. Inverting at the prescribed interior probability, and rounding M downward, yields

```math
                   D_n\le(\mu/2+\delta)\eta^2\log n
                       +O(\eta^4\log n)+O_{a,b,\delta}(1),
```

where the constant multiplying $`\eta^4\log n`$ is uniform. Together with §3 this proves (2).

The same kernel occurs twice for different reasons. On true near-threshold paths, its integral against a test measures the drift of a quadratic statistic of outputs. For random competing trees, its inner product with the test subtracts from the exponent of a weighted two-score concentration bound. Interpolation before counting competitors converts that exponent into precisely half the squared norm, matching the output test.
