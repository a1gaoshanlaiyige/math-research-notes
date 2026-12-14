# When variance feedback pays for a weak output leak
## A sign transition at a cube divided by a logarithm

*Research draft. The channel interpretation uses the variational input [S], [P]. We use two estimates from [H] for the signal problem; the preceding crossover [C] is for comparison only. No external verification or priority claim.*

> **导读**　行方差不同时，反馈可以调节波动；但有一条弱输出线索会暴露这一操作的效果。两者谁大？若先固定信道、取码长极限，再动信道参数，第三项中相对于纯三阶矩基线的得失有一个临界尺度。设线索强度为 $`\lambda`$，方差参数为 $`\theta`$。临界值不是 $`\lambda^2`$，也不是 $`\lambda^3`$，而是 $`\lambda^3/\log(1/\lambda)`$ 的量级。
>
> 这个对数来自隐藏门槛问题。上界要同时测试两条观测：一条已泄露的线索，一条编码者可以主动选择的信号。下界要在同一个试验里获得两个估计。直接在前一篇交叉极限中代入一个趋于零的参数是不够的。

### 1. Where the difference changes sign

We give the normalization to specify precisely what is being compared. Use natural logs. Consider fixed-blocklength transmission over a finite discrete memoryless channel W with full noiseless feedback and no cost constraint. Assume a capacity-achieving input distribution with full support, common positive dispersion V among capacity-achieving distributions, and two different positive entries in some column. Remove impossible outputs and write Q for the capacity output, C for capacity. Put

```math
 U(x,y)=\frac{\log(W_x(y)/Q(y))-C}{\sqrt V},\qquad
                     v_x=E_x U^2 .
```

Use positive transitions. Let F be an orthonormal basis in $`L^2(Q)`$ of functions with zero mean under each row. Solve $`W\ell=v-1`$ orthogonally to this space. The parameters are

```math
       \theta=\tfrac12\sqrt V\,\|\ell\|_2,\qquad
       b(P)=\sqrt V E_P[U^3/6-U\ell/2],\qquad c(P)=E_P[UF],
```

where $`P W=Q`$ and the expectation uses the joint law $`P(x)W_x(y)`$. Assume the image of $`(b,c)`$ is the segment

```math
              (b_-+a g_*,\ \lambda a),\qquad 0\le a\le1              \tag{1}
```

with $`g_*>0`$ and $`0<\lambda<1`$. As in [P] this may be the image after orthogonal projection of c if every projected action lifts with all discarded coordinates zero. An example with fixed alphabet sizes is given there. Use

```math
                     \beta=2\varphi(1) g_* ,
```

where $`\varphi,\Phi,\gamma`$ denote standard normal density, CDF and law.

For the optimal number $`M^*`$ of equiprobable messages at error at most $`\varepsilon\in(0,1)`$, receiver list bound d, and fixed channel, our input is

```math
       \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
                     +(\tfrac12+\Gamma)\log n+o(\log n).              \tag{2}
```

The coefficient is the value in §2, for average or maximal error, including arbitrary positive integer list bounds. See [S, *A free signal in the third term of a feedback code*](a-free-signal-in-the-third-term-of-a-feedback-code.md), Theorem 1, for $`\theta>0`$, and [P, *A quadratic price for a weak output direction*](a-quadratic-price-for-a-weak-output-direction.md), §§1–2, 5, including the reduction at zero based on the equal-variance formula cited there. The baseline $`\beta`$ is the gain from maximizing the centered quadratic score term with no other cost. It is not a no-feedback coefficient.

Use the following fixed constant:

```math
 \begin{split}
   g(x)&={\bf1}_{|x|\ge1},\qquad H(x)=x g(x),\\
   T_u f(x)&=\int f(e^{-u/2}x+\sqrt{1-e^{-u}}z)\,d\gamma(z),\\
   h_u&=T_u H,\qquad q(u)=-2\varphi(1)h_u(1),\qquad
   C_*=\tfrac12\int_0^\infty q(u)^2\,du>0 .                         \tag{3}
 \end{split}
```

This is the constant from [P, (19)] by $`v=e^{-u}`$. Throughout, $`g_*`$ may range over any fixed compact subinterval of $`(0,\infty)`$. The coefficient does not depend on $`b_-`$.

**Theorem 1.** Uniformly for $`0\le\theta\le\lambda^2`$ and small $`\lambda>0`$, set

```math
  D(\theta,\lambda)=
       \frac{\theta^2}{\lambda^2}\log^2(e\lambda^2/\theta),
             \qquad D(0,\lambda)=0 .
```

There are positive constants $`c,C_1`$ such that

```math
 \boxed{\displaystyle
 c D(\theta,\lambda)-C_1\lambda^6
    \ \le\ \Gamma-\beta+C_*\lambda^4
    \ \le\ C_1 D(\theta,\lambda)+C_1\lambda^6 .}                      \tag{4}
```

These estimates concern the limiting coefficient; they give no uniform blocklength remainder as the channel changes.

**Corollary 2.** Treating $`\Gamma`$ as a function of the parameters in the experiment, for each fixed gap $`g_*`$ and small $`\lambda>0`$, there is exactly one $`\theta_c>0`$ with $`\Gamma=\beta`$, and

```math
                         \theta_c\asymp
                           \lambda^3/\log(1/\lambda).                \tag{5}
```

The difference is negative before this point and positive afterwards. More explicitly it is asymptotic to $`-C_*\lambda^4`$ when $`\theta=o(\lambda^3/\log(1/\lambda))`$; in the range $`\theta\le\lambda^2`$ with $`\theta\log(1/\lambda)/\lambda^3\to\infty`$ it is positive and of order D.

Indeed the expression in §2 for each horizon is convex and even in $`\theta`$, by changing the sign of a signal, and the normalized limit exists and is finite. Thus $`\Gamma`$ is continuous and convex. At zero it is below the baseline. Taking sufficiently small and sufficiently large fixed multiples of the right hand side of (5) in (4) gives the two signs. Convexity now gives uniqueness. The further comparisons follow from (4) and the monotonicity of D in the stated interval. In the family [P, §§5–6], the binary perturbation $`\xi`$ gives $`\theta\asymp\xi`$ and the flag size z gives $`\lambda\asymp z`$, with $`g_*`$ bounded above and away from zero. Thus both signs occur there with the indicated scale even though varying $`\xi`$ can also change the gap. The uniqueness assertion is at **fixed** gap and $`\lambda`$.

For comparison [C, *Causal noise design at a variance crossover*](causal-noise-design-at-a-variance-crossover.md) describes the deficit from $`\beta+\theta+\theta^2/2`$ at $`\theta/\lambda^2`$ tending to a fixed positive number. Near (5) that deficit and $`\theta`$ are much larger than the effect being measured here. The signal estimate [H, *Hiding a threshold in a Brownian signal*](hiding-a-threshold-in-a-brownian-signal.md) has a squared logarithm in the saving relative to not tracking the score. We need that estimate together with a separate fourth-order price. This is a simultaneous comparison, not a substitution in an iterated limit.

### 2. The experiment and its public martingales

Use (1) as the action set. On a horizon T take a predictable action $`a\in[0,1]`$, a score X and observations Y and Z, in a common filtration:

```math
  dX=-X\,dt/2+dB,\quad X_0\sim\gamma,\qquad
  dY=dW-\lambda a X\,dt,\qquad d[B,W]_t=\lambda a_t\,dt .
```

B and W are each Brownian in this filtration (W now denotes a noise). Z is any continuous adapted real process. Both observations start at zero and
$`K=D_{\rm KL}(\operatorname{law}(Y,Z)\Vert\mathcal W^2)<\infty`$
with $`\mathcal W^2`$ product Wiener law. Write

```math
 \begin{split}
 \langle f\rangle&=T^{-1}\int_0^T E f_t\,dt,\quad
             \|f\|^2=\langle |f|^2\rangle,\qquad
 D_b=g_*\langle |a-g(X)|\,|X^2-1|\rangle,\\
 A(Z)&=T^{-1}\left(E[X_TZ_T]+\tfrac12\int_0^T E[X_t Z_t]\,dt\right),\\
 \Gamma-\beta&=\lim_{T\to\infty}\sup\{\theta A(Z)-D_b-K/T\}.
 \end{split}                                                        \tag{6}
```

This is [S] with the sign of Z reversed. X is stationary in marginal law. A process with zero-cost independent Z and constant action suffices for a finite lower bound. The limit also follows by cutting at a deterministic time: before normalization the supremum is subadditive. Indeed A adds before normalization on restarting Z at zero, by the conditional mean of X, and the entropy is at least the sum of the costs for the two segments with observations restarted. Local upper boundedness follows from the estimates below. In applying this argument each cut keeps the full hidden past available; only the entropy on the cut segment is a marginal cost.

Use the public filtration of the pair $`(Y,Z)`$, and put a hat on a variable for the conditional expectation given that filtration at the indicated time. Write

```math
 \begin{split}
     m_t&=\widehat{a_tX_t},\qquad J=\|m\|^2,\qquad
      dY=dV-\lambda m\,dt,\qquad dZ=dU^0+l\,dt,\\
     K/T&=\tfrac12(\lambda^2 J+\|l\|^2),\qquad
                        A(Z)=A(U^0)+\langle X l\rangle.              \tag{7}
 \end{split}
```

The innovations $`V,U^0`$ are jointly standard Brownian in the public filtration. The drift projection in Y follows by testing predictable simple public processes in the two filtrations. The identity for A uses the conditional mean of X. For the innovations and the lower bound on entropy see [P, (5)–(6)], by testing predictable exponential martingales. The reverse entropy bound follows in this public filtration by approximating drifts in mean square by simple predictable ones. On each step the entropy cost given the drift and past is one half of the step energy by the Gaussian shift formula; use convexity over pasts, the chain rule and lower semicontinuity. This upper bound also works in the common filtration if the observations are obtained by giving Brownian coordinates there square-integrable drifts. In particular (7) gives

```math
        \theta A(Z)-D_b-K/T
               \le\theta A(U^0)+\theta^2/2-D_b-\lambda^2 J/2 .      \tag{8}
```

Here are two useful projection details.

* In the public filtration we have martingale representation in $`V,U^0`$. To recall why, on canonical path space give the observed law terminal density L with respect to Wiener measure. The conditional density process is a continuous nonnegative martingale under Wiener measure and is strictly positive through T almost surely under the observed law, since after hitting zero it stays zero. For bounded terminal f the public martingale is the ratio of the conditional expectations of $`Lf`$ and L under Wiener measure. By Brownian representation in the reference filtration and Itô's formula for the ratio, localized away from zero, its martingale part under the observed law is a stochastic integral against the innovations, and its drift vanishes. One may use the right-continuous reference filtration and then complete under the observed law: conditional expectation at a right limit is given by the same ratio by backward martingale convergence. Reference representation for integrable terminals follows from bounded truncations, the maximal inequality in probability and localization of the continuous limit; for square-integrable terminals it follows by density of exponentials of Brownian increments. Extend the observed-law representation by isometry.
* The process V **is** a semimartingale also in the common filtration:

```math
            dV=dW-\lambda(a X-m)\,dt .
```

No such assumption will be needed on $`U^0`$. For a deterministic bounded kernel the V integrals in both filtrations agree by simple approximation. Projection versions under time integrals may always be taken predictable; equivalently test against predictable step functions.

In comparing costs we will use the constants in (4) independently of the policy and T. The letter C with or without indices may denote different finite constants in the proofs, not capacity. Ordinary norms $`\|\cdot\|_p`$ are probability norms or $`L^p(\gamma)`$, distinguished from the time-averaged norm above.

### 3. A test for the unavoidable fourth-order cost

Define the process

```math
                L_t=\int_0^t q(t-s)\,dV_s .
```

The function q in (3) is bounded in absolute value by $`C e^{-u/2}`$ for $`u>0`$. More generally the normal convolution gives

```math
 \begin{split}
 |h_u(x)|&\le C e^{-u/2}(1+|x|),\\
 |h'_u(x)|&\le C e^{-u/2}(1+u^{-1/2}),\\
       \int g(x)(h'_u(x)-x h_u(x))\,d\gamma(x)&=q(u).               \tag{9}
 \end{split}
```

For the first bound use linear growth at short times, oddness and the derivative bound at long times. For the derivative, convolve $`{\bf1}_{|x|>1}+\delta_1+\delta_{-1}`$ with the Gaussian of variance $`1-e^{-u}`$ and include the factor $`e^{-u/2}`$. The last identity is integration by parts on the two tails. In particular $`q(u)\ne0`$ by oddness and monotonicity of H.

For $`s<t`$, $`h_{t-s}(X_s)`$ is the martingale of the terminal $`H(X_t)`$ in the common filtration. Pair it with $`L_t`$ using the decomposition of V in §2. We obtain

```math
 \begin{split}
 E[H(X_t)L_t]
    =\lambda\int_0^t q(t-s) E\{a_s(h'_{t-s}(X_s)-X_s h_{t-s}(X_s))
                        +m_s h_{t-s}(X_s)\}\,ds .
 \end{split}
```

The derivative pairing is legitimate by isometry for the martingale or by cutting at $`s=t-\epsilon`$ and passing to the limit. In time average the cost of replacing a by $`g(X)`$ in braces against q is $`O(\sqrt{D_b})`$. Indeed

```math
      \langle |a-g(X)|(1+X^2)\rangle\le C\sqrt{D_b}                 \tag{10}
```

by splitting at $`|X^2-1|=\sqrt{D_b}`$ and using the normal density (the zero case is immediate). Apply (9) and integrate in lag. The term with $`m_s`$ can be estimated more closely than by its first absolute moment. For fixed $`u=t-s`$, use

```math
     E[m_s h_u(X_s)]=E[m_s \widehat{H(X_{s+u})}_{s+u}]
```

by the tower rule. The time-averaged $`L^2`$ norm of the second factor is at most $`\sqrt J+C D_b^{1/4}`$, using (10) and contraction; for a truncated time interval we keep denominator T. Thus this error integrated against q is $`O(J+\sqrt{D_b})`$. Consequently

```math
  \langle m L\rangle
    \ge\lambda\|L\|^2-C\lambda(\sqrt{D_b}+J)-E_0,\quad
  E_0=\langle |a-g(X)|\,|X L|\rangle,\quad
               \|L\|^2=2C_*+O(1/T).                                 \tag{11}
```

We will need, for any fixed $`\eta>0`$,

```math
                       \lambda^3 E_0\le\eta D_b+C_\eta\lambda^6.     \tag{12}
```

**The score near the two jumps.** Write $`L_t=L_t^*-\lambda R_t`$ by the common-filtration formula for V, with $`L^*`$ the integral against W and $`R`$ the ordinary integral of $`aX-m`$ against the same kernel. Then $`\sup_t\|R_t\|_8\le C`$ by Jensen, stationarity of X and integrability of q. By (10),

```math
    \langle |a-g|\, |XR|\rangle
           \le \langle |a-g|\rangle^{3/4}
                       \langle |XR|^4\rangle^{1/4}\le C D_b^{3/8}.
```

Young's inequality gives the required bound for this term since $`4\cdot8/5>6`$.

For the other term we claim, for every t and every interval I of length at most one,

```math
              E[e^{|L_t^*|}{\bf1}_{X_t\in I}]\le C |I|.             \tag{13}
```

Tilt with the stochastic exponential of $`\pm\int_0^t q(t-s)\,dW_s`$, at cost a bounded deterministic normalizer. Under the tilted law the score is the same mean-reverting diffusion with an extra predictable drift of size at most $`\lambda \sup |q|`$, by the Brownian change-of-drift formula. Equivalently multiply the density process by B minus its covariation drift and use the martingale criterion and unit bracket. The initial law is unchanged.

For clarity, the marginal density bound needed here holds with **any** such bounded adapted drift. On the final interval of length $`\min(t,1)`$, first remove that drift by a Brownian exponential with bounded integrand. The reverse density has bounded second moment. At elapsed time v from the left endpoint the undrifted law has bounded density if the starting law is standard normal, and otherwise density at most $`C v^{-1/2}`$ from any starting distribution. Thus the drifted density is in $`L^2(dx)`$ with norm bounded by C in the first case and $`C v^{-1/4}`$ otherwise, by testing against $`L^2(dx)`$ functions and using Cauchy–Schwarz. To upgrade, test against a smooth function f at the right endpoint. Using the backward undrifted semigroup gives the undrifted expectation plus

```math
                 \int E[\text{extra drift at }s\;(T_{t-s} f)'(X_s)]\,ds
```

on this final interval. The spatial $`L^2(dx)`$ norm of $`(T_u f)'`$ is at most $`C u^{-3/4}\|f\|_{L^1(dx)}`$ for $`0<u\le1`$, from the derivative of the normal kernel. The product with the marginal bound is integrable uniformly: in the non-normal start case the interval length is one. The undrifted endpoint has bounded density in both cases. This proves (13).

To finish (12), subtract $`\eta D_b/2`$ from the term with $`L^*`$ after multiplying by $`\lambda^3`$. A positive integrand requires

```math
                 \big||X|-1\big|\le C_\eta\lambda^3 |L^*|.
```

On $`j\le |L^*|<j+1`$ use $`|X|\le1+C_\eta\lambda^3(j+1)`$; the probability of the required event in this band is at most $`C_\eta e^{-j}\lambda^3(j+1)`$ by (13), covering longer intervals by unit pieces. Summation proves (12).

### 4. Making the second test without losing the first

Consider in time-mean square the closed subspace of processes

```math
                   \int_0^t f(t,s)\,dU^0_s
```

with deterministic square-integrable kernels on the time triangle. It is closed by isometry and orthogonal to L in (11), since $`V,U^0`$ are independent Brownian coordinates in the public law. Denote by $`\Pi`$ the orthogonal projection onto this space and write $`P_T=\|\Pi H(X)\|^2`$. The projection is a process on the whole horizon, with the norm defined in (6).

By testing against these kernels,

```math
                 \|\Pi(m-H(X))\|\le C D_b^{3/8}.                    \tag{14}
```

In fact we can replace m by $`aX`$ in each pairing. At any time, a test with standard deviation $`\sigma_t`$ is Gaussian. The fourth moment norm of its product with X is at most $`C\sigma_t`$ by Hölder, with no independence required. Thus the absolute pairing is bounded by
$`C\sigma_t (E|a_t-g(X_t)|)^{3/4}`$.
Average, use Cauchy–Schwarz in time and (10) pointwise with the time-specific cost. This yields (14) by concavity of $`x^{3/4}`$.

We recall the endpoint obstruction from [H, §§2–3], in a form applying to this smaller test space. Along horizons tending to infinity take a subsequence on which $`A(U^0)\to r`$ and $`P_T`$ converges. Then

```math
          |r|\le1,\qquad
          \lim P_T\ \ge\ c\,\psi(|r|),\qquad
          \psi(x)=\frac{x^2}{\log^2(e/x)},\quad \psi(0)=0 .           \tag{15}
```

Indeed let $`F_j`$ be the normalized probabilists' Hermite polynomials and $`h_j^*=\int H F_j\,d\gamma`$, zero at even j. Projection of $`F_j(X_t)`$ onto the history of $`U^0`$ alone has representation

```math
             \int_0^t e^{-j(t-s)/2}v_{j,s}\,dU^0_s
```

for $`j\ge1`$, since $`T_u F_j=e^{-ju/2}F_j`$, and the history of $`U^0`$ is in the original filtration. As in [H, (6)], $`\|v_j\|^2\le j+1/T`$ and $`A(U^0)=\langle v_1\rangle`$. The integrals for this step are in the natural filtration of $`U^0`$. Projecting onto deterministic kernels simply replaces $`v_{j,s}`$ by its expectation. Pass to a further subsequence with $`\langle v_j\rangle\to r_j`$ for all j, $`r_1=r`$. For a finite Hermite sum, Jensen's inequality in s at fixed lag u gives a lower bound on the limiting squared projection norm by the integral over $`u>0`$ of
$`(\sum_j h_j^* r_j e^{-ju/2})^2`$.
The last u time units omitted from an average have vanishing effect by the squared norm bound. Use Fatou for the integral and then the full Hermite series by contraction, as in [H, (7)]. The resulting lower bound is

```math
          \int_0^1\left|\sum_{j\ge0}h_{2j+1}^*r_{2j+1}z^j\right|^2dz .
```

The endpoint estimate [H, (8)] gives (15): retain $`O(\log(e/|r|))`$ powers on $`[0,1/2]`$, the tail being exponentially small there, and use the shifted Legendre endpoint bound on the polynomial with nonzero constant term $`h_1^* r`$. Thus (15) needs no martingale property of $`U^0`$ outside its own filtration.

The two orthogonal tests give, by (14),

```math
 J\ge 2\lambda\langle m L\rangle-\lambda^2\|L\|^2+
                            P_T/2-C D_b^{3/4}.
```

Together with (11)–(12) this implies, for small $`\lambda`$,

```math
          D_b+\lambda^2J/2
          \ge C_*\lambda^4+c\lambda^2 P_T
                        -C\lambda^6-C\lambda^4/T .                  \tag{16}
```

For detail, substituting (11) and moving $`C\lambda^2 J`$ to the left yields

```math
  (1+C\lambda^2)J\ge \lambda^2\|L\|^2+P_T/2
             -C(\lambda^2\sqrt{D_b}+\lambda E_0+D_b^{3/4}).
```

Divide, then multiply by $`\lambda^2/2`$. The divisor costs $`O(\lambda^6)`$ in the first term and a constant factor in the second. Choose $`\eta`$ small in (12); the other two errors can be absorbed in the remaining $`D_b`$ at cost $`O(\lambda^8)`$ by Young's inequality.

Apply (8) and pass to subsequences of nearly maximizing policies using (15)–(16). We obtain

```math
      \Gamma-\beta+C_*\lambda^4
        \le C\lambda^6+\theta^2/2+
             \sup_{0\le r\le1}\{\theta r-c\lambda^2\psi(r)\}.
```

This gives the upper bound in (4). For $`k=\theta/\lambda^2\in(0,1]`$, separate $`r\le k`$; on $`r>k`$ replace $`\log(e/r)`$ by $`\log(e/k)`$ and optimize the quadratic. At $`k=0`$ the supremum is zero.

### 5. A filter with two simultaneous weak reports

We prove the following construction bound. Given any measurable $`\rho`$ with $`\|\rho\|_\infty\le1/2`$, for all sufficiently small $`\lambda`$ there is a policy with $`D_b=0`$, $`A(Z)=\int\rho\,d\gamma`$, and

```math
 \begin{split}
  K/T&=\lambda^2 J/2,\\
  J&\le 2 C_*\lambda^2+
         \int_0^\infty\left|\int \rho(x) h'_u(x)\,d\gamma(x)\right|^2du
                             +C(\lambda+\|\rho\|_\infty)^4.        \tag{17}
 \end{split}
```

All constants are independent of T and of $`\rho`$, including when $`\rho`$ is highly oscillatory.

Use $`a=g(X)`$. In the common filtration make W and Z jointly standard Brownian, with cross rates with B equal to $`\lambda g(X)`$ and $`\rho(X)`$, respectively. This is possible by starting with a Brownian vector of first coordinate B and applying a predictable orthogonal change of increments with the prescribed first two entries of its first column. Take a measurable orthogonal completion; the rotated vector is Brownian by the bracket criterion. The score X uses B and needs no equation with discontinuous diffusion coefficient. The reward follows by the product formula; the observation pair has finite entropy by the drift upper bound. In (7) now $`m=\widehat{H(X)}`$, $`U^0=Z`$ and $`l=0`$.

For a centered $`f\in L^4(\gamma)`$ put $`f_u=T_u f`$. We have, with $`u=t-s`$ in the integrands,

```math
 \begin{split}
 \widehat{f(X_t)}
  ={}&\lambda\int_0^t\left(
      \widehat{g(X_s)(f'_u(X_s)-X_s f_u(X_s))}_s
                +m_s\widehat{f_u(X_s)}_s\right)dV_s\\
     &+\int_0^t \widehat{\rho(X_s) f'_u(X_s)}_s\,dZ_s.              \tag{18}
 \end{split}
```

For a polynomial f this follows by testing the martingale $`f_{t-s}(X_s)`$ against simple public stochastic integrals. The bracket terms give the derivatives. In the common filtration V has drift $`-\lambda(H(X_s)-m_s)`$, producing the other two terms. Public representation gives (18) with zero initial mean. For general f use approximation in $`L^4(\gamma)`$ and the following bounds:

```math
       \int_0^\infty\|f'_u\|_2^2du=\|f\|_2^2,\qquad
                 \|f_u\|_4\le C e^{-u/2}\|f\|_4.                   \tag{19}
```

The first follows from the Hermite identities $`F'_j=\sqrt j F_{j-1}`$, $`T_u F_j=e^{-ju/2}F_j`$. For the second use contraction up to a fixed sufficiently large time. For the rest combine exponential decay in $`L^2`$ on centered functions with boundedness of $`T_{u_0}:L^2\to L^4`$ for fixed large $`u_0`$. Indeed at $`r=e^{-u_0/2}`$ the squared $`L^2(\gamma)`$ norm in the second variable of the transition density relative to $`\gamma`$ is
$`(1-r^4)^{-1/2}\exp(r^2 x^2/(1+r^2))`$,
in $`L^2(d\gamma(x))`$ for $`r^2<1/3`$. Polynomials are dense also in $`L^4`$ by duality and analytic continuation of Gaussian transforms, or one can use the semigroup martingale directly up to $`t-\epsilon`$.

In particular, with $`\omega=\lambda+\|\rho\|_\infty`$ for this section,

```math
                    \|\widehat{f(X_t)}\|_2\le C \omega \|f\|_4           \tag{20}
```

uniformly in t. Indeed Jensen and (19) handle derivative terms. Use $`\|X_s\|_4+\|m_s\|_4\le C`$ and (19) for the others.

We need a stronger norm for two specific predictions. For some fixed $`c>0`$,

```math
                   \|\widehat{h_v(X_t)}\|_4\le C \omega e^{-c v}
                                  \qquad(v\ge0).                   \tag{21}
```

To verify it, use (18) with $`f=h_v`$, so $`f_u=h_{u+v}`$. We have

```math
        \|h_u\|_8\le C\exp(-u/2),\qquad
        \|h'_u\|_4\le C\exp(-u/2)(1+u^{-3/8}) .
```

The latter follows from the derivative description in (9); convolving either point mass with a Gaussian of variance comparable to u at small u has $`L^4(dx)`$ norm $`O(u^{-3/8})`$, and the spatial scaling is bounded there. For the fourth norm of each integral use
$`\|\int_0^t G_s\,dV_s\|_4^2\le C\int_0^t\|G_s\|_4^2\,ds`$
and likewise for Z. This follows also by Itô's formula for the fourth power, Cauchy–Schwarz and localization. Conditional expectation contracts each of these norms. The products involving $`X_s`$ or $`m_s`$ are bounded using their eighth moments. The power $`u^{-3/4}`$ after squaring is integrable at zero, proving (21).

Finally use (18) at $`f=H`$. For the first innovation, before the prefactor $`\lambda`$, the projection of $`g(h'_u-X h_u)`$ has mean $`q(u)`$. The squared norm of its centered part, integrated over $`0<s<t`$ at fixed t, is at most $`C \omega^2`$ by (20) and the last derivative bound. The extra product $`m_s\widehat{h_u(X_s)}_s`$ has second norm at most $`C \omega^2\exp(-c u)`$ by (21). Hence the entire projected integrand contributes at most
$`\int_0^\infty q^2+C \omega^2`$
in integrated squared norm: the term linear in the centered part vanishes. For the Z integral the deterministic mean is $`\int \rho h'_u\,d\gamma`$, and the squared norm of the centered part integrated in s is at most $`C \omega^2\|\rho\|_\infty^2`$, again by (20). The two integrals are orthogonal. This proves (17) at every t for the corresponding bound on $`E m_t^2`$, and therefore in average.

### 6. Hiding enough to change the sign

By [H, §§4–6, (11)–(16)], for every small $`t>0`$ there is a measurable $`\rho`$ with

```math
 \|\rho\|_\infty\le t^{3/4},\qquad
 \int\rho\,d\gamma\ge c_1 t,\qquad
 \int_0^\infty\left|\int \rho h'_u\,d\gamma\right|^2du
                             \le C t^2/\log^2(1/t).                  \tag{22}
```

This is the deterministic estimate on the correlation function, not a prediction estimate after changing the observations. In [H] one minimizes the squared integral on $`[0,1]`$ of a polynomial with constant term one on a suitable subset of powers through order $`c\log(1/t)`$, transfers its coefficients to even Hermite modes, scales by t and clips. The estimate that matters in (17) is precisely the norm of the response operator in [H, (11)–(12)] after clipping.

For $`0<k=\theta/\lambda^2\le1`$, take

```math
                        t=c_2 k\log^2(e/k)
```

with a fixed sufficiently small $`c_2>0`$. Then t is uniformly small and $`\log(1/t)\ge c_3\log(e/k)`$: use $`\log(1/k)-2\log\log(e/k)`$ at small k and decrease $`c_2`$ on the rest. In (17) the error is $`O(\lambda^4+t^3)`$, so by (6)

```math
      \Gamma-\beta+C_*\lambda^4
               \ge c_1\theta t-C\lambda^2 t^2/\log^2(1/t)
                                -C\lambda^6 .
```

The cost involving t is absorbed by half the gain by taking $`c_2`$ small, proving (4). At $`\theta=0`$ take $`\rho=0`$ instead. The estimate at zero in particular is

```math
                       \beta-\Gamma=C_*\lambda^4+O(\lambda^6).
```

No symmetry assumption on a candidate optimizing action, or restriction to linear signals, was made in its converse.
