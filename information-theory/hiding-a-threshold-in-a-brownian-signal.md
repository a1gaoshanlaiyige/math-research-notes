# Hiding a threshold in a Brownian signal
## A squared logarithm at small prices, and a strict gap at every price

*Research draft, not externally reviewed. The estimates and strict comparison here need only Brownian calculus and elementary approximation. For their connection with feedback coding we use [C].*

> **导读**　一条布朗信号可以泄露分数本身，却几乎不泄露分数截过门槛后的值吗？因为分数服从一个有记忆的过程，即使只在当下骗过预测者，过一会儿同一条线索也能重新帮上忙。这里把一条线索在未来所有时刻的平均作用写成一段多项式的平方积分。要减小泄露，就把多项式的质量挤到区间端点附近。
>
> 只允许分数和信号联合高斯时，泄露的最小代价按相关性的平方下降。允许因果非线性时，能再除掉一个对数的平方，而不能再多。为了这项改进，信号甚至不必利用过去的隐藏信息储备，只要按当前分数改变瞬时相关性。

### 1. Causality and the two costs

Consider, on a common filtered probability space,

```math
   dX_t=-\tfrac12 X_t\,dt+dB_t,\qquad X_0\sim\gamma,\qquad
                        \operatorname{law}(Z)=\mathcal W .           \tag{1}
```

Here $`\gamma,\varphi,\Phi`$ are standard normal law, density and distribution function, and $`\mathcal W`$ is standard Wiener law starting at zero. The initial score $`X_0`$ is known at time zero in the common filtration and B is Brownian in it. The signal Z is continuous and adapted. It need not be Brownian in the common filtration. Write $`\mathcal Z_t`$ for the signal history to t, using its usual completion, and $`\langle f\rangle=T^{-1}\int_0^T E f_t\,dt`$. Set

```math
 \begin{split}
 H(x)&=x{\bf1}_{|x|\ge1},\qquad \widehat H_t=E[H(X_t)\mid\mathcal Z_t],\\
 A_T&=\frac1T\left(E[X_T Z_T]+\tfrac12\int_0^T E[X_t Z_t]\,dt\right),\\
 J_T&=\langle \widehat H^2\rangle,\qquad
 d(k)=\lim_{T\to\infty}\inf_{(1)}\{k(1-A_T)+J_T/2\},\qquad k>0 .
 \end{split}                                                        \tag{2}
```

The first reward $`A_T`$ measures tracking of the score by the signal; it is the integrated cross rate divided by T if Z is also Brownian in the common filtration. The second quantity measures prediction of the thresholded score. The zero predictor gives the squared-error benchmark $`E H^2`$: the amount by which the best prediction improves this benchmark in time average is $`J_T`$. Let $`d^{\rm G}`$ impose the additional requirement that X and Z are jointly Gaussian. The existence of both limits is recalled below.

**Theorem 1.** As $`k\downarrow0`$,

```math
 \boxed{\displaystyle
 k-d(k)\asymp k^2\log^2(1/k),\qquad
 k-d^{\rm G}(k)\sim\frac{k^2}{2 h_1^2},\quad
 h_1=2(\varphi(1)+1-\Phi(1)).}                                      \tag{3}
```

Moreover, for **every** $`k>0`$,

```math
                            d(k)<d^{\rm G}(k).                       \tag{4}
```

Both the lower estimate on the saving in (3) and the strict improvement (4) can be achieved with Z Brownian in the common filtration.

For an equivalent small-tracking statement let $`\mathcal E(r)`$ be the infimum over sequences of horizons tending to infinity and policies (1) with $`\liminf A_T\ge r`$ of $`\liminf J_T`$. Then

```math
            \mathcal E(r)\asymp r^2/\log^2(1/r),\qquad
            \mathcal E^{\rm G}(r)\sim h_1^2r^2\qquad(r\downarrow0).   \tag{5}
```

The infimum for the Gaussian version is over jointly Gaussian policies. All logs are natural.

By [C, *Causal noise design at a variance crossover*](causal-noise-design-at-a-variance-crossover.md), Theorem 2, d is a limiting price in a fixed-alphabet feedback problem. In that setting a weak direction of size $`\lambda`$ and a variance coefficient $`\theta`$ give deficit $`\Delta`$ with $`\Delta/\lambda^2\to d(k)`$ when $`\theta/\lambda^2\to k\in(0,\infty)`$, as specified there. Applied in that order, (3) and (4) give a small-k saving and a strict gap throughout the crossover. They do not exchange the blocklength limit with either parameter limit. The large-k savings relative to $`\frac12 E H^2`$ have orders $`k^{-2/3}`$ and $`k^{-1}`$, respectively, by [C, Theorem 1]. Here the strict comparison, including the region between the two ends, will not need either estimate at infinity.

### 2. Every causal signal has a sequence of responses

Write $`F_j=\mathrm{He}_j/\sqrt{j!}`$ for the normalized probabilists' Hermite polynomials:

```math
                 e^{zx-z^2/2}=\sum_{j\ge0}\frac{z^j}{\sqrt{j!}}F_j(x).
```

These form an orthonormal basis in $`L^2(\gamma)`$, by averaging the product of two generating functions and using uniqueness of the Fourier transform for density. Put $`h_j=\int F_j H\,d\gamma`$; only odd indices occur and $`h_1`$ has the value in (3) by integration by parts. The Ornstein–Uhlenbeck operator

```math
        T_t f(x)=\int f(e^{-t/2}x+\sqrt{1-e^{-t}}y)\,d\gamma(y)
```

satisfies $`T_t F_j=e^{-jt/2}F_j,\ F_j'=\sqrt j F_{j-1}`$, immediately from the generating function.

For each positive j define $`m_{j,t}=E[F_j(X_t)\mid\mathcal Z_t]`$. The process $`e^{jt/2}m_{j,t}`$ is a martingale: in the larger filtration the score has the transition $`T_t`$. Thus for predictable $`v_{j,t}`$ in the Z filtration,

```math
 m_{j,t}=\int_0^t e^{-j(t-s)/2}v_{j,s}\,dZ_s,\qquad
 \langle v_j^2\rangle=j\langle m_j^2\rangle+T^{-1}E m_{j,T}^2
                                  \le j+1/T .                        \tag{6}
```

The martingale representation used here can be obtained first on exponentials of imaginary linear combinations of Brownian increments by the Gaussian characteristic function and Itô's formula, and then by $`L^2`$ approximation and isometry. The moment identity follows by the isometry. In particular
$`A_T=\langle v_1\rangle`$
by pairing the representation with Z and integrating; hence $`|A_T|\le\sqrt{1+1/T}`$.

For the existence in (2), split a policy into two pieces, restarting the observation at zero and retaining only the signal history within each piece for prediction. The integral defining $`T J_T`$ can only decrease. The reward $`T A_T`$ adds exactly since over the second piece the conditional mean of X propagates by $`e^{-t/2}`$ from the split. Each piece satisfies (1), also under the Gaussian restriction when imposed. Thus T times the finite-horizon infimum is superadditive and bounded below on bounded intervals by (6); the independent policy gives a linear upper bound. Subdivision with fixed length and bounded remainder gives the limits.

**A constraint on the average responses.** Along any sequence of policies with $`T\to\infty`$, pass to a subsequence on which $`J_T\to J`$ and $`\langle v_j\rangle\to b_j`$ for every j. Then

```math
       J\ \ge\int_0^1 |P(z)|^2\,dz,\qquad
              P(z)=\sum_{l\ge0} h_{2l+1}b_{2l+1}z^l,\quad
              |b_j|\le\sqrt j .                                     \tag{7}
```

To prove this, first truncate H after index d. The squared norm of its forecast is exactly

```math
        \int_0^T \frac1T\int_0^{T-u}
           E\left(\sum_{1\le j\le d}h_j e^{-ju/2}v_{j,s}\right)^2ds\,du
```

by (6). For each fixed lag u the inner average is at least the square of the average before squaring (extend by zero). Omitting the last u time units has vanishing effect on each first moment by Cauchy–Schwarz and (6). By Fatou the lower limit of the norm is at least the $`L^2(du)`$ norm of $`\sum_{1\le j\le d} h_j e^{-ju/2}b_j`$. Forecast norms for the truncation and for H differ by at most the $`L^2(\gamma)`$ norm of the discarded tail, by contraction and stationarity. Let d increase using Fatou once more; the series converges absolutely at every $`u>0`$. Substitute $`z=e^{-u}`$ to obtain (7). This argument does not impose that Z be a semimartingale in the larger filtration.

### 3. An endpoint obstruction

A real polynomial Q of degree at most N satisfies

```math
     |Q(0)|\le \sqrt2(N+1)\left(\int_0^{1/2} Q(z)^2\,dz\right)^{1/2}.
```

Indeed the Legendre basis on this interval has squared normalized endpoint values $`2(2j+1)`$, $`0\le j\le N`$, so Cauchy–Schwarz gives the estimate. These values follow also from the shifted Rodrigues formula
$`(j!)^{-1}(d/dx)^j[x^j(x-1)^j]`$
on $`[0,1]`$: the endpoint values are $`(-1)^j,1`$, orthogonality follows by integration by parts, and the squared integral is $`1/(2j+1)`$ by the same calculation and the beta integral.

For (7), write $`R=|b_1|\le1`$. If $`R>0`$, truncate P after $`N=\lceil C\log(e/R)\rceil`$. Since the coefficients are at most $`C'\sqrt{1+l}`$, the tail is bounded on $`[0,1/2]`$ by $`C''\sqrt{N+1}\,2^{-N}`$. Take C large enough that this is less than half of $`h_1 R/(\sqrt2(N+1))`$. Apply the endpoint inequality to obtain

```math
                    J\ge c R^2/\log^2(e/R).                         \tag{8}
```

This proves the lower bound on $`\mathcal E`$ in (5) by choosing subsequences realizing the lower limit. It also gives the upper bound in (3): for $`R\le k`$ the saving $`k b_1-J/2`$ is at most $`k^2`$; for $`R>k`$ replace the logarithm in (8) by $`\log(e/k)`$ and optimize the quadratic. One can take a subsequence of nearly optimal policies in (2).

### 4. A reverse estimate using only instantaneous correlation

For a measurable function $`\rho:\mathbb R\to[-1,1]`$ use the policy

```math
               dZ=\rho(X)\,dB+\sqrt{1-\rho(X)^2}\,dD
```

with an independent Brownian motion D. Then Z is Brownian in the common filtration by its bracket and
$`A_T=E\rho(X_0)`$.
For any centered $`f\in L^2(\gamma)`$,

```math
 E[f(X_t)\mid\mathcal Z_t]
     =\int_0^t E[\rho(X_s)(T_{t-s}f)'(X_s)\mid\mathcal Z_s]\,dZ_s .   \tag{9}
```

Use predictable versions under the time integral. For a polynomial this follows by testing against square-integrable integrals in Z, applying Itô's formula to $`(T_{t-s}f)(X_s)`$ with t fixed and then using Brownian representation. The initial term has conditional expectation zero since Z is Brownian in a filtration containing $`X_0`$. For the extension use

```math
                 \int_0^\infty \|(T_u f)'\|_2^2\,du=\|f\|_2^2        \tag{10}
```

from the Hermite expansion, with norms here in $`L^2(\gamma)`$.

The isometry gives $`E|E[f(X_t)\mid\mathcal Z_t]|^2\le\|\rho\|_\infty^2\|f\|_2^2`$. Now in (9) with $`f=H`$ separate the deterministic mean of each integrand from its centered part. Apply this last bound to the centered part of the function $`\rho(T_{t-s}H)'`$, and (10) again, to get

```math
 \begin{split}
 J_T&\le \|\mathcal R\rho\|_{L^2(du)}^2+\|\rho\|_\infty^4\|H\|_2^2,\\
 (\mathcal R\rho)(u)&=\int\rho(x)(T_u H)'(x)\,d\gamma(x),\qquad
           \|\mathcal R\rho\|_{L^2(du)}\le\|H\|_2\|\rho\|_2 .
 \end{split}                                                        \tag{11}
```

The mean and centered terms add in squared norm, not just norm. The second estimate in (11) is Cauchy–Schwarz and (10). The last estimate holds for unbounded square-integrable functions too.

For a finite sum $`\rho_0=\sum_{l\ge0} c_l F_{2l}`$ put

```math
              q_l=\sqrt{2l+1}\,h_{2l+1}.
```

By (10) or direct expansion and the substitution in (7),

```math
 \|\mathcal R\rho_0\|_{L^2(du)}^2
          =\int_0^1\left|\sum_l q_l c_l z^l\right|^2 dz.             \tag{12}
```

Here $`E\rho_0(X_0)=c_0`$ and $`q_0=h_1`$. We will make the polynomial in (12) small in $`L^2`$, with constant term one, without making the eventual bounded policy incur significant error. Two issues are the possible small denominators $`q_l`$ and the tails of the Hermite polynomials.

### 5. Choosing the modes without very small denominators

There is a set S of positive integers such that

```math
          \sum_{l\ge1,\ l\notin S} l^{-1}<\infty,\qquad
                 |q_l|\ge c\, l^{-3/4}\quad(l\in S).                 \tag{13}
```

Indeed integration by parts with
$`(\varphi F_{j-1})'=-\sqrt j\,\varphi F_j`$
gives, for $`l\ge1`$,

```math
      q_l=2\varphi(1)\left(F_{2l}(1)+F_{2l-1}(1)/\sqrt{2l}\right).
```

To estimate these values put $`y_j(x)=e^{-x^2/4}F_j(x)`$ and $`\omega_j=\sqrt{j+1/2}`$. By the Hermite equation,

```math
 y_j(x)=y_j(0)\cos(\omega_j x)+
       y_j'(0)\frac{\sin(\omega_j x)}{\omega_j}
       +\int_0^x\frac{\sin(\omega_j(x-t))}{\omega_j}
                              \frac{t^2}{4}y_j(t)\,dt .
```

On $`[0,1]`$ the integral is bounded by $`\|y_j\|_\infty/(12\omega_j)`$. The initial value for $`j=2l`$ is $`(-1)^l A_l`$, $`A_l=\sqrt{\binom{2l}l}/2^l\asymp l^{-1/4}`$, by the generating function and Stirling; the derivative is zero. For $`j=2l-1`$ the initial value is zero and the derivative divided by $`\omega_j`$ is $`O(A_l)`$. Hence

```math
   q_l=2\varphi(1)e^{1/4}(-1)^l A_l
                    \big(\cos\sqrt{2l+1/2}+O(l^{-1/2})\big).
```

Discard finitely many small l and all l with absolute cosine at most $`C/\sqrt l`$ for sufficiently large C. In a dyadic interval $`[L,2L)`$ each such index has phase within $`O(1/\sqrt L)`$ of a cosine zero. There are $`O(\sqrt L)`$ zeros and each accounts for $`O(1)`$ indices by the spacing of the phases. This proves (13).

Let $`S_N=S\cap[1,N]`$. The minimum squared integral on $`[0,1]`$ of a polynomial
$`P_N(z)=1+\sum_{l\in S_N}a_l z^l`$
is

```math
                 \prod_{l\in S_N}\left(\frac l{l+1}\right)^2
                                  \le C/(N+1)^2 .                    \tag{14}
```

For instance take the monic-at-zero minimizer, orthogonal to every indicated nonconstant monomial. Its transform $`\int_0^1 P_N(z)z^u\,dz`$ is a rational function with zeroes at $`u=l,\ l\in S_N`$, possible simple poles at $`-1,-l-1`$, tending to zero at infinity and of residue one at $`-1`$. It must be

```math
           \frac1{u+1}\prod_{l\in S_N}
                        \frac{l}{l+1}\frac{l-u}{l+1+u}.
```

At zero this gives the squared integral by orthogonality. The entire product over $`1\le l\le N`$ telescopes, and restoring the omitted factors costs a bounded ratio by (13).

The coefficients of this minimizing polynomial have size at most $`e^{C N}`$ for $`N\ge1`$. Indeed in the normalized shifted Legendre basis its coefficients are bounded by one. The monomial coefficients of each basis polynomial of degree $`j\le N`$ have size bounded by $`\sqrt{2j+1}\,2^{3j}`$ by the Rodrigues formula in §3. Set $`a_0=1`$ and take

```math
             \rho_0=\sum_{l\in S_N\cup\{0\}}(a_l/q_l) F_{2l}.
```

We have

```math
     E\rho_0(X_0)=1/h_1,\qquad
     \|\mathcal R\rho_0\|_{L^2(du)}\le C/(N+1),\qquad
     E|\rho_0(X_0)|^4\le e^{C_1 N}.                                 \tag{15}
```

For the last inequality use (13) and $`\int F_j^4\,d\gamma\le e^{C j}`$: by multiplying generating functions, the coefficient of $`F_{2l}`$ in $`F_j^2`$ is
$`\binom jl\sqrt{\binom{2l}l}`$ for $`0\le l\le j`$, with no odd terms. Sum the squares.

### 6. The small-price construction

For $`t\downarrow0`$, choose $`N=\lfloor c_1\log(1/t)\rfloor`$ with $`c_1>0`$ sufficiently small. Clip $`t\rho_0`$ to the interval $`[-t^{3/4},t^{3/4}]`$, obtaining $`\rho`$. Then by (15)

```math
              \|\rho-t\rho_0\|_2^2
                     \le t^{5/2} e^{C_1 N}=o(t^2/N^2).
```

In particular the clipped policy of §4 satisfies, uniformly in T,

```math
     A_T=t/h_1+o(t),\qquad
                 J_T\le C_2 t^2/\log^2(1/t),                         \tag{16}
```

by both estimates in (11); the fourth-power error is $`O(t^3)`$. For (5) take $`t=2h_1 r`$. For (3) take $`t=c_2 k\log^2(1/k)`$ with small fixed $`c_2>0`$. The saving $`k A_T-J_T/2`$ is bounded below by a positive constant times $`k^2\log^2(1/k)`$. Combined with §3 this proves both unrestricted asymptotic orders.

For reference, for jointly Gaussian X and Z, the conditional mean of X at time t is centered Gaussian of variance $`u_t=E m_{1,t}^2`$, and the residual is an independent normal of variance $`1-u_t`$, by Gaussian projection. Thus $`J_T/2`$ is the time average of

```math
                  G(\sqrt{u_t}),\qquad
                  G(r)=\tfrac12\sum_{j\ge1}h_j^2 r^{2j}.
```

The function $`G(\sqrt u)`$ is increasing and convex in u. By (6) one has $`A_T^2\le\langle m_1^2\rangle+1/T`$, giving the lower bounds on cost by Jensen. All constant $`0\le r\le1`$ are realizable with $`A_T=r`$ and $`u_t=r^2(1-e^{-t})`$ by the policy of §4 using $`\rho\equiv r`$. Hence

```math
    d^{\rm G}(k)=\min_{0\le r\le1}\{k(1-r)+G(r)\},\qquad
                   \mathcal E^{\rm G}(r)=2G(r).                      \tag{17}
```

Since $`G(r)=h_1^2 r^2/2+O(r^6)`$ at zero and $`G(r)\ge h_1^2r^2/2`$, (17) proves the Gaussian equivalents in (3), (5).

### 7. A strict improvement at every positive price

We give a separate first variation argument. Every minimizing r in (17) is interior when $`k>0`$. Indeed $`G'(0)=0`$, and $`G(1)-G(r)\ge c\sqrt{1-r^2}`$ near one. For the latter, use two standard normals with correlation $`r^2`$. The gap equals one fourth of the expected squared difference of their H values, by the Hermite expansion. Their midpoint is independent of their difference and has density bounded below near 1. With probability at least a constant times $`\sqrt{1-r^2}`$ their difference is between one and two of its standard deviations and they straddle 1, as is seen by conditioning on the difference. The H values then differ by at least one.

Fix such a minimizer r. Start with independent Brownian Z and D and independent $`X_0\sim\gamma`$, and put

```math
 \begin{split}
      M_t&=\int_0^t e^{-(t-s)/2}\,dZ_s,\qquad \rho_s=r+\epsilon f(M_s),\\
      dB_s&=\rho_s\,dZ_s+\sqrt{1-\rho_s^2}\,dD_s ,
 \end{split}
```

with f bounded and continuous. Work for $`\epsilon`$ small enough that $`\rho`$ stays a positive distance from $`\pm1`$. The common filtration is generated by the independent data. Then (1) holds, $`A_T=\langle\rho\rangle`$, and X at time t given $`\mathcal Z_t`$ has mean $`m_t`$ and variance $`p_t`$ in a Gaussian law, where

```math
     m_t=\int_0^t e^{-(t-s)/2}\rho_s\,dZ_s,\qquad
                  p_t=1-\int_0^t e^{-(t-s)}\rho_s^2\,ds .
```

Let $`U_p(x)=\int H(x+\sqrt p y)\,d\gamma(y)`$, and write
$`p_t^0=1-r^2(1-e^{-t})`$.
The contribution to $`J_T/2`$ at time t is $`\frac12 E U_{p_t}(m_t)^2`$. Its derivative in $`\epsilon`$ at zero equals, with U and its spatial derivatives evaluated at $`p_t^0,rM_t`$,

```math
      E\left[U U'\int_0^t e^{-(t-s)/2}f(M_s)\,dZ_s\right]
        - r E\left[U U''\int_0^t e^{-(t-s)}f(M_s)\,ds\right].
```

This uses $`\partial_p U=U''/2`$. The Taylor error is $`O(\epsilon^2)`$ uniformly in t: p stays in a compact subset of $`(0,\infty)`$, the derivatives through order four have at most linear growth by differentiating the Gaussian kernel, and the stochastic integral against the bounded perturbation has bounded moments uniformly by the deterministic bracket bound.

For the first term, project $`U U'`$ onto the Brownian increments of Z. Its representing integrand at s is

```math
       r e^{-(t-s)/2}E[(U')^2+U U''\mid\mathcal Z_s]
```

by the Gaussian increments of M and differentiation, or Itô's formula for the conditional expectation. The $`U U''`$ term cancels the entire second term. Thus the derivative is exactly

```math
            r\int_0^t e^{-(t-s)} E[f(M_s)(U')^2]\,ds .               \tag{18}
```

Define

```math
       W(x)=\left(U_{1-r^2}'(rx)\right)^2,\qquad
                     L(x)=r\int_0^\infty e^{-u}T_u W(x)\,du .
```

For fixed lag $`u=t-s`$, the law of $`(M_s,M_t)`$ converges to that of a stationary score at two times separated by u. The uniform Gaussian moment bound in (18) gives domination by $`C e^{-u}`$. Thus as $`T\to\infty`$ the derivative of the total cost in (2) for this policy tends to

```math
                            \int f(x)(L(x)-k)\,d\gamma(x).           \tag{19}
```

Here the derivative of the tracking part is $`-k\langle f(M)\rangle`$. All Taylor errors above were uniform before taking this limit.

The function W is bounded, continuous and nonconstant. Indeed $`U_p'`$ is the Gaussian convolution of $`{\bf1}_{|x|>1}+\delta_1+\delta_{-1}`$, tends to one at positive infinity, and at zero equals
$`2(1-\Phi(1/\sqrt p))+2\varphi(1/\sqrt p)/\sqrt p<1`$,
by differentiating in $`1/\sqrt p>0`$. Consequently L is bounded continuous and nonconstant: each Hermite coefficient of W of degree j is multiplied by $`r/(1+j/2)>0`$. Take $`f=k-L`$. Then (19) is strictly negative, so a small fixed positive perturbation gives a strict improvement in the limiting infimum, proving (4).

Thus the gap is not explained by allowing anticipative information about the driving Brownian motion, nor even by allowing Z to lose its Brownian property in the larger filtration. The small-price construction alters the correlation according to the hidden state; the all-price perturbation uses only the public signal.
