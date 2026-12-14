# A periodic factor in the largest hidden Gaussian tail
## Two boundary prices, an even winding number, and the phase that attains equality

*Research draft. Proposed proof, not externally reviewed or formally verified. No priority claim. Inputs: [U, The logarithmic power in a hidden Gaussian tail](the-logarithmic-power-in-a-hidden-gaussian-tail.md) for the area identity, potential and cutoff argument, and [W, A hidden tail across the focus and the major axis](a-hidden-tail-across-the-focus-and-the-major-axis.md) for an order bound. No channel coding result is assumed.*

> **导读**　在可任意重排背景的高斯混合检验中，第一步是算出尾质量的指数；第二步是算出乘在它前面的对数幂。除掉这两项，剩下的会不会趋向一个常数？
>
> 在两个转折点之间，答案是否定的。它沿一个明确的相位周期变化。若把允许的统计距离平方记作样本数的倒数，相位是样本数的对数再加上一半的双对数。每个周期只有一个相位能达到连续松弛给出的最低值，偏离它就严格更高。
>
> 振荡有一个几何原因。最优检验要同时支付两个边界上的代价。若两个边界同时达到平均值不等式的等号，复函数绕环域走一圈时相位的总变化必须满足一个整数条件；再加上实轴两侧的正性，这个整数还必须是偶数。下文既证明了这个限制，也给出怎样用相邻阶的 Hermite 多项式实现允许的价格。

### 1. The answer

Let $`0<\rho<1`$ and $`s=\sqrt{1-\rho}`$. We observe
$$
        Y=X+s Z,\qquad Z\sim\gamma=\mathcal N(0,1)
$$
with $`X`$ arbitrary and independent of $`Z`$. The null mixing law $`\gamma_\rho=\mathcal N(0,\rho)`$ gives observed law $`\gamma`$. Write $`P`$ for the actual observed law. Let $`T_j(x,h)`$ be the supremum of $`\Pr\{X\ge x\sqrt h\}`$ under either budget
$$
   \chi^2(P,\gamma)=\int(dP/d\gamma-1)^2\,d\gamma\le c_* e^{-h},
   \qquad\text{or}\qquad
   \mathsf H^2(P,\gamma)=\int(\sqrt{dP/d\gamma}-1)^2\,d\gamma\le c_* e^{-h},
$$
respectively $`j=\chi,\mathrm H`$, with $`c_*>0`$ fixed. The mixing law may depend on $`h`$. All logs are natural. Put
$$
 \begin{gathered}
    L=1-\rho^2,\qquad \tau=\tfrac12\operatorname{arcosh}(1/\rho),
            \qquad M=1/(2\tau),\qquad a^2=\rho\sqrt L,\\
    x_1=a\sqrt{2M},\quad x_2=x_1\cosh\tau,\quad
            x_3=(1+\rho)/\sqrt2,\quad 0<x_1<x_2<x_3<\sqrt2 .
 \end{gathered}
$$
Here $`a`$ is a Hermite scale, not the scaled focal coordinate of [U]. Fix $`x_1<x<x_2`$, and set
$$
 \begin{split}
        v&=\operatorname{arcosh}(x/x_1),\qquad
           \lambda=v/(2\tau),\qquad\beta=(1-\lambda)/2,\\
        I(x)&=\frac{x^2}{2\rho}
              -\frac{x\sqrt{x^2-x_1^2}-x_1^2 v}{2\rho\sqrt L},\\
        c_\chi&=\sqrt{c_*},\qquad c_{\rm H}=2\sqrt{c_*}.
 \end{split}                                                          \tag{1}
$$

**Theorem 1.** For every $`c>0`$ there is a positive continuous function $`\mathcal P_c(v,d)`$ of period $`4\tau`$ in $`d`$. It has exactly one minimizing phase modulo that period, and in particular is nonconstant in $`d`$. As $`h\to\infty`$,
$$
   \boxed{\displaystyle
       T_j(x,h)= h^\beta e^{-h I(x)}
          \left(\mathcal P_{c_j}(v,-h-\tfrac12\log h)+o(1)\right).
          }                                                           \tag{2}
$$
The same asymptotic holds for the supremum of the mass at the single point $`x\sqrt h`$. Both lower bounds permit support on $`[-K\sqrt h,K\sqrt h]`$ for any fixed $`K>4`$; the upper bounds impose no support restriction. The $`o(1)`$ is uniform for $`x`$ in compact subintervals of $`(x_1,x_2)`$.

Here is a formula using only Laurent polynomials. Write $`\int_\theta`$ for the average $`d\theta/(2\pi)`$ on a circle. Put
$$
 \begin{gathered}
   G(\zeta)=1-e^{-2\zeta},\qquad
   W(\theta)=\frac{\rho e^{2\tau}\sqrt{L/(2\pi)}}
                            {x_1|\sinh(\tau+i\theta)|},\\
   X(A)=\int_\theta |A(i\theta)|,\qquad
   Y(A)=\left(\int_\theta W(\theta)|A(\tau+i\theta)|^2\right)^{1/2}.
 \end{gathered}
$$
In the infimum take finite Laurent sums $`A(\zeta)=\sum_k a_k e^{k\zeta}`$ with real coefficients, subject to
$$
      A(v)=1,\qquad A(u)\ge0,\quad A(u+i\pi)\ge0
                                             \quad(0\le u\le\tau).
$$
Then
$$
  \mathcal P_c(v,d)=\sqrt{\pi M}\,G(v)e^{-\lambda d}
     \inf_A\left\{ L^{1/4}X(A)+ c e^{d/2}Y(A)\right\}.                 \tag{3}
$$
Positivity follows from the coefficient bounds $`|a_k|\le X(A)`$ and $`|a_k|e^{k\tau}\le C Y(A)`$ by evaluating at $`v`$; the constant polynomial shows finiteness. Replacing $`A`$ by $`A e^{-2(\zeta-v)}`$ when $`d`$ increases by $`4\tau`$ proves periodicity. Continuity, including joint continuity in $`(v,d,c)`$ on the indicated open ranges, follows from the same coefficient bounds. Indeed near-minimizers normalized at one point have uniformly bounded derivatives on compact substrips, so can be renormalized at neighboring points with a factor tending uniformly to one.

Section 8 proves the strict variation and gives the minimum explicitly. Thus even on setting $`h=\log n`$ with integer $`n\to\infty`$, the ratio $`n^{I(x)}T_j(x,\log n)/(\log n)^\beta`$ does not converge: the phase traverses every period with steps tending to zero.

For context, the relationship between annuli and extrapolation from the focal interval of an ellipse occurs, for instance, in [Grabovsky and Hovsepyan, Analytic continuation in an annulus and in a Bernstein ellipse](https://arxiv.org/abs/1812.07068). Phase dependence through a character is familiar in other extremal problems; compare [Asymptotics of Chebyshev polynomials, I](https://arxiv.org/pdf/1505.02604), especially the discussion of Widom asymptotics. We do not invoke those results. The specific mixed boundary norms, the role of positivity in their constants, and the transfer to the two Gaussian budgets are derived below.

### 2. Elliptic coordinates and exact prices

For real $`f\in L^2(\gamma)`$ write
$$
  F(z)=(\mathcal T f)(z)=\frac1{\sqrt{2\pi}s}
         \int f(y)e^{-(y-z)^2/(2s^2)}\,dy,\qquad
   Q(z)=(\Re z)^2/(1+\rho)+(\Im z)^2/s^2 .
$$
The conditional mean at center $`z\in\mathbb R`$ extends to an entire function. By [U, (4)],
$$
               \|f\|_{2,\gamma}^2=\frac1{\pi\sqrt L}
                         \int_{\mathbb C}|F(z)|^2 e^{-Q(z)}\,d{\rm area}(z).
                                                                         \tag{4}
$$
Choose a positive integer $`N`$ so that
$$
         H=2N/M=4\tau N=h+\tfrac12\log h+d,\qquad d=O(1).
$$
Take coordinates
$$
 \begin{gathered}
      \zeta=u+i\theta,\qquad z(\zeta)=x_1\cosh\zeta,\qquad
                   \sqrt H\, z(\zeta)=2a\sqrt N\cosh\zeta,\\
      \Psi(\zeta)=M\big(\sqrt L\cosh^2\zeta-\tfrac12\sinh(2\zeta)+\zeta\big),\\
      \Delta(\zeta)=1/2+Q(z(\zeta))/2-\Re\Psi(\zeta).
 \end{gathered}                                                       \tag{5}
$$
For $`u\ge0`$, $`\Re\Psi`$ is the continued potential $`\psi(z(\zeta))`$ of [U, (11)], not the obstacle outside the ellipse. Along $`u=0`$ it equals $`z^2/(2\rho)`$; at real $`\zeta=v`$ it equals $`I(x)`$. Along $`u=\tau`$ it touches $`1/2+Q/2`$. The gap is nonnegative, bounded below by $`c_0\,{\rm dist}(z,\mathcal C)^2`$ for the ellipse $`\mathcal C=\{z(\tau+i\theta)\}`$, and has expansion
$$
       \Delta(u+i\theta)=
         \frac{x_1^2|\sinh(\tau+i\theta)|^2}{L}(u-\tau)^2
                                      +O(|u-\tau|^3)                   \tag{6}
$$
uniformly near that ellipse. These are [U, (12)] and the second normal derivative $`2/L`$ there, with the conformal scale in (5).

Define the amplitude
$$
         A_h(\zeta)=\sqrt{2\pi N}\,G(\zeta)e^{-H\Psi(\zeta)}
                                      F(\sqrt H\,z(\zeta)).           \tag{7}
$$
It is analytic and $`2\pi i`$-periodic because $`HM=2N`$, and has real Laurent coefficients in $`e^\zeta`$. Since $`2N`$ is even, at $`\zeta=u+i\pi`$ the factor $`e^{-H\Psi}`$ is positive real. Thus if $`F`$ is nonnegative on the real interval in Theorem 1, then $`A_h`$ is nonnegative on both radii in (3) eventually.

There are two exact identities. If $`F`$ is nonnegative on the scaled slit,
$$
       \int_{|t|\le x_1\sqrt H} F(t)\,d\gamma_\rho(t)
                     =\frac{L^{1/4}}2\int_\theta |A_h(i\theta)| .    \tag{8}
$$
This follows from $`t=2a\sqrt N\cos\theta`$, $`|G(i\theta)|=2|\sin\theta|`$ and counting the interval twice. Second, for any real $`f`$,
$$
    e^{-h}\|f\|_{2,\gamma}^2=
      \frac{\rho}{\pi} e^{H-h}\int_0^\infty
            \int_\theta e^{2u}|A_h(u+i\theta)|^2 e^{-2H\Delta(u+i\theta)}\,du .
                                                                         \tag{9}
$$
Indeed the area Jacobian in (4) is $`N a^2 e^{2u}|G|^2`$ and the half-cylinder covers the plane off its slit once. In (8) a factor of two must be recovered on passing to the limit; it cannot be dropped by simply replacing the boundary amplitude with its weak limit.

For the target point put $`v_h=\operatorname{arcosh}(x\sqrt{h/H}/x_1)`$. From (7),
$$
  h^\beta e^{-h I(x)} F(x\sqrt h)
      =(1+o(1))\frac{e^{\lambda d}}{\sqrt{\pi M}\,G(v)}
                                                  A_h(v_h).          \tag{10}
$$
Indeed $`H\Psi(v_h)=hI(x)+\lambda(\tfrac12\log h+d)+o(1)`$ by (1) and $`I-xI'/2=\lambda`$. This estimate is uniform on compact interior intervals.

### 3. Compactness and the two lower prices

Suppose along a sequence with $`d\to d_0`$ we have
$$
  F\ge0\quad\text{on }[-K\sqrt h,K\sqrt h],\qquad
     \int_{|t|\le K\sqrt h} F\,d\gamma_\rho=O(1),\qquad
                       e^{-h/2}\|f\|_{2,\gamma}=O(1).                 \tag{11}
$$
We pass to subsequences as needed. The amplitudes $`A_h`$ converge locally uniformly in $`0<\Re\zeta<\tau`$ to a periodic analytic $`A`$ with real Laurent coefficients and nonnegative values on the two open real radii of (3). There are boundary data $`A_i`$ (finite complex measure) and $`A_o`$ (square integrable function), with Fourier coefficients $`a_k`$ and $`a_ke^{k\tau}`$ respectively, for $`a_k`$ the Laurent coefficients of $`A`$. With $`X(A)=\|A_i\|_{\rm TV}`$ the total variation mass and $`Y(A)=\|A_o\|_{2,W}`$, we claim
$$
 \begin{split}
        \liminf\int_{|t|\le K\sqrt h} F\,d\gamma_\rho
                                      &\ge L^{1/4}X(A),\\
        \liminf e^{-h/2}\|f\|_{2,\gamma}&\ge e^{d_0/2}Y(A).
 \end{split}                                                         \tag{12}
$$

**Compactness.** The inner circle has bounded $`L^1`$ norm by (8). The outer circle has bounded $`L^2`$ norm: by [U, (6)] at parameter $`H`$, its squared norm is at most
$$
          C N e^{-H}H^{-1/2}\|f\|_{2,\gamma}^2=O(1).
$$
Take weak-star limits of the inner functions as measures against $`d\theta/(2\pi)`$ and weak limits on the outer circle. By periodicity the Fourier coefficients are related as asserted. The coefficient bounds from §1 give local uniform convergence, also on the negative real radius in the annulus.

**Outer boundary.** In (9) restrict $`r=\sqrt H(u-\tau)`$ to a fixed bounded interval. Here $`e^{H-h}/\sqrt H\to e^{d_0}`$ and (6) holds uniformly. The functions $`A_h(\tau+r/\sqrt H+i\theta)`$ are bounded in the square norm on this cylinder by (9); their weak limit is $`A_o(\theta)`$ independent of $`r`$, since each fixed Fourier coefficient converges uniformly in bounded $`r`$. Lower semicontinuity with the limiting continuous positive weight, then increasing the interval to the line, gives
$$
 \begin{split}
   \liminf e^{-h}\|f\|_{2,\gamma}^2
     &\ge e^{d_0}\frac{\rho e^{2\tau}}{\pi}
       \int_\theta |A_o(\theta)|^2
             \int_{\mathbb R}
              e^{-2x_1^2|\sinh(\tau+i\theta)|^2 r^2/L}\,dr\\
     &=e^{d_0}Y(A)^2 .
 \end{split}                                                         \tag{13}
$$
We record a consequence of equality with a limit in (13). In the scaled area integral $`e^{-h}`$ times (4), the mass outside any fixed tube about $`\mathcal C`$ in $`z/\sqrt H`$ coordinates tends to zero. In fact the lower bound is obtained from a cylinder of width $`O(1/\sqrt H)`$ in $`u`$, with its implicit constant arbitrarily large and fixed before taking the limit.

**Inner boundary.** Write
$$
        d\mu_h=|A_h(i\theta)|\frac{d\theta}{2\pi},\qquad
        U_h(\theta)=\frac{G(i\theta)}{|G(i\theta)|}
           \exp\{-2Ni(\theta-\tfrac12\sin(2\theta))\}
$$
away from $`\theta=0,\pi`$. By positivity on the slit,
$$
                      A_h(i\theta)\frac{d\theta}{2\pi}=U_h d\mu_h .
$$
Pass to a limit of the positive measures on the product of the two circles induced by $`\theta\mapsto(\theta,U_h(\theta))`$ from $`\mu_h`$. Denote its first-coordinate marginal by $`\mu`$ and the second circle coordinate by $`w`$. Its first moment in $`w`$ is the measure $`A_i`$. Off the two exceptional points **all moments of orders $`k\ge2`$ vanish**.

Here is a verification. For a smooth function $`b`$ supported away from those points, integrate $`bU_h^{k-1}`$ against $`A_h(i\theta)\,d\theta/(2\pi)`$. In the Fourier expansion of $`A_h`$, the coefficients of index $`n\ge1`$ are bounded by $`C e^{-n\tau}`$, and all others by $`C`$. On the support of $`b`$ the derivative of $`\theta-\tfrac12\sin(2\theta)`$ is bounded below by a positive number. Hence for $`n\le c_1 N`$ with sufficiently small fixed $`c_1>0`$, the combined phase derivative
$$
                n-2N(k-1)(1-\cos(2\theta))
$$
has modulus at least $`c_2(N+|n|)`$. Two integrations by parts bound each corresponding integral before the coefficient by $`C_{b,k}(N+|n|)^{-2}`$; the derivatives of the phase after the first are $`O_k(N)`$. These sum to $`o(1)`$. Larger positive indices contribute exponentially little. This proves the assertion.

On disintegrating over $`\mu`$ off the exceptional points, a conditional probability on the second circle therefore has only constant and first harmonics. Equivalently, by Fourier uniqueness, its density against uniform measure is $`1+2\Re(\overline{b_1}w)`$ for some $`b_1`$ of modulus at most $`1/2`$, since the density must be nonnegative. Its first moment is $`b_1`$. Thus $`|A_i|\le\mu/2`$ off the exceptional points. The measure $`A_i`$ has no atoms even at those points: the average of its positive-index Fourier coefficients times $`e^{in\theta_0}`$ tends to zero by exponential decay, and to its mass at $`\theta_0`$ by dominated convergence of the geometric averages. Hence $`\mu`$ has mass at least $`2X(A)`$. Applying (8) proves the first line of (12).

### 4. Which amplitudes must be priced?

For the lower bound on possible hidden masses, the limits in §3 suffice. We show that (3) holds as an infimum also if these analytic amplitudes are allowed. Specifically, suppose $`A`$ has boundary data as in §3, with the signs there and $`A(v)>0`$. Its normalized price
$$
                   \frac{L^{1/4}X(A)+c e^{d/2}Y(A)}{A(v)}            \tag{14}
$$
is at least the infimum in (3) before the outside factor.

Indeed damp the Laurent coefficients by $`e^{-\epsilon|k|}`$. This convolves both boundary data with circle Poisson kernels, so the inner $`L^1`$ norm is at most the variation of the measure, and the outer functions converge in $`L^2`$ and hence in the weighted norm. On $`0\le u\le\tau/2`$ the damped function at either real radius agrees with $`A(\zeta+\epsilon)`$ up to $`O(\epsilon)`$: the negative modes agree exactly, and the positive-mode discrepancy is bounded by summable exponential decay from the outer circle. On $`\tau/2\le u\le\tau`$ compare similarly with $`A(\zeta-\epsilon)`$. Thus the damped function is at least $`-C\epsilon`$ on both closed radii. Truncate its Laurent expansion with uniform error at most $`\epsilon`$ on the closed annulus, then add $`(C+2)\epsilon`$ and normalize at $`v`$. This proves the claim, and also shows one may take strict positivity on both closed radii in the polynomial infimum.

For the reverse construction it is enough to take polynomials of the form
$$
     A(\zeta)=P(e^\zeta)P^\#(e^\zeta)+\epsilon,\qquad
       P(w)=\sum_j b_j w^j,\quad P^\#(w)=\overline{P(\bar w)},\qquad
                                                        \epsilon>0,  \tag{15}
$$
with finitely many complex coefficients. For this class we may even **charge** $`\sum_j|b_j|^2+\epsilon`$ in place of $`X(A)`$ in (14), without changing the infimum. This price is at least $`X(A)`$ by Cauchy–Schwarz and Parseval. We give the converse approximation.

Start from a real Laurent polynomial strictly positive on the two closed radii. Regard it as a function of $`w=e^\zeta`$ and perturb its constant term arbitrarily little to avoid zeros on the boundary circles. Indeed on either circle the imaginary part is a trigonometric polynomial, with finitely many zeros unless identically zero. In that exceptional case one may first add an arbitrarily small real multiple of $`w`$ to avoid the exceptional cases on both circles simultaneously. There are no real zeros on the closed annulus, and the nonreal zeros there occur in conjugate pairs. Remove them by division by $`B B^\#`$, using a polynomial $`B`$ with the zeros from the upper half-plane including their multiplicities. The quotient is positive on the real radii. It is zero-free on a neighborhood of the closed annulus and has even winding number around it: on a circle the argument changes on the upper half by a multiple of $`2\pi`$ between positive endpoints and the lower half repeats this change by conjugation. It has an analytic square root on a slightly larger annulus, real on the positive radius. Indeed divide out the winding monomial and integrate the logarithmic derivative of the zero-winding remainder for a logarithm. The square root equals its own reflection by the identity theorem. We obtain a factorization of the perturbed polynomial as $`B_0 B_0^\#`$ with $`B_0`$ analytic there and nonzero on the two circles.

The remaining issue is equality of costs on the inner boundary. Multiply $`B_0`$ by $`e^{i J(w)}`$ with $`J`$ a real-coefficient Laurent polynomial. The product with the reflected factor is unchanged. On the unit circle $`\log|B_0/B_0^\#|`$ is a continuous odd function of $`\theta`$. Approximate half of it uniformly by $`\Im J(e^{i\theta})`$, possible by sine polynomials. This makes the log ratio of the new moduli uniformly as small as desired. Hence the squared inner norm of the new factor approaches the inner absolute integral of the given product. Approximate the new factor uniformly on the closed annulus by finite Laurent sums $`P`$. Finally add an arbitrarily small $`\epsilon>0`$ as in (15). Values at $`v`$ and both costs approach the desired ones. This proves the claimed equality of infima, including the strengthened price for (15).

### 5. Realizing the two prices by Hermite bands

Let $`p_n`$ be the orthonormal probabilists' Hermite polynomial,
$$
                       p_n(y)=\sqrt{n!}\,[w^n] e^{yw-w^2/2}.
$$
Orthonormality under $`\gamma`$ follows by taking the expected product of two generating functions, which gives $`e^{w w'}`$. For (15) use the entire function
$$
  F(t)=e^{-\alpha t^2/2}
       \left[
         \left(\sum_j b_j p_{N+j}(t/a)\right)
         \left(\sum_j \bar b_j p_{N+j}(t/a)\right)
                           +\epsilon\, p_N(t/a)^2
       \right],\qquad
                   \alpha=a^{-2}-\rho^{-1}>0.                        \tag{16}
$$
The sums are fixed while $`N`$ increases. This $`\alpha`$ is the one in [U, (13)] and $`\alpha s^2<1`$. By the imaginary Gaussian shift in [U, §5], $`f(y)=E F(y+i sZ)`$ is real, is in $`L^2(\gamma)`$ and has smoothing $`F`$. It has exact mean
$$
                  E_\gamma f=L^{1/4}\left(\sum_j|b_j|^2+\epsilon\right)
                                                                         \tag{17}
$$
because $`e^{-\alpha t^2/2}d\gamma_\rho(t)=L^{1/4}d\mathcal N(0,a^2)(t)`$. Also $`F`$ is nonnegative on the entire real line.

We give the requisite asymptotics and global control. Locally uniformly for $`\Re\zeta>0`$, for each fixed integer $`j`$,
$$
 p_{N+j}(2\sqrt N\cosh\zeta)=
    \frac{e^{j\zeta}\exp\{N(\tfrac12+\zeta+\tfrac12 e^{-2\zeta})\}}
       {(2\pi N)^{1/4}G(\zeta)^{1/2}}(1+o(1)),                         \tag{18}
$$
where the square root is positive for real $`\zeta>0`$. Indeed take the coefficient on $`w=\sqrt N e^{-\zeta}e^{i\phi}`$, $`-\pi\le\phi\le\pi`$. Extract the value at $`\phi=0`$; the remaining normalized angular integral has integrand
$$
   e^{-ij\phi}\exp N\left(e^{i\phi}-1-i\phi
                              -\tfrac12 e^{-2\zeta}(e^{i\phi}-1)^2\right).
$$
Its modulus is bounded by $`\exp[-N(1-e^{-2u})(1-\cos\phi)]`$. The quadratic expansion and Gaussian integration on the scale $`1/\sqrt N`$ give $`(2\pi N G(\zeta))^{-1/2}(1+o(1))`$ for the average, uniformly on the indicated compacts by domination. Stirling's formula for $`\sqrt{(N+j)!}`$ gives the prefactor of (18) after multiplication. For every $`u\ge0`$ a global bound is obtained instead by bounding the angular average by one, giving
$$
       |p_{N+j}(2\sqrt N\cosh\zeta)|
          \le C_j N^{1/4}e^{ju}
                         \exp\{N\Re(\tfrac12+\zeta+\tfrac12e^{-2\zeta})\}.
$$

Since $`\alpha a^2=1-\sqrt L`$,
$$
    2N(\tfrac12+\zeta+\tfrac12 e^{-2\zeta})
                 -\alpha(2a\sqrt N\cosh\zeta)^2/2=H\Psi(\zeta).
$$
It follows from (16), (18) that $`A_h`$ in (7) tends locally uniformly to (15) for $`u>0`$. Globally,
$$
  |F(\sqrt H\,z)|\le C H^{-1/2}
          \exp\{H(1/2+Q(z)/2-c_2\,{\rm dist}(z,\mathcal C)^2)\}.      \tag{19}
$$
Indeed in a fixed tube of the ellipse use (18), $`G`$ bounded away from zero, and (6). Outside, use the global bound instead: the extra factor $`C N e^{C u}`$ is absorbed in the gap of [U, (12)], since the distance is bounded below and $`u=O(\log(2+|z|))`$.

In (9) the integral off the tube is now negligible. Within the tube the same substitution as in (13) is dominated by a constant times a Gaussian in $`r`$ since the amplitudes are uniformly bounded there. We obtain
$$
        e^{-h/2}\|f\|_{2,\gamma}=e^{d/2}Y(A)+o(1).                    \tag{20}
$$

### 6. Upper mass bounds

Let the target $`x`$ vary on a compact subinterval of $`(x_1,x_2)`$, and consider any subsequence with $`x\to x^*`$, $`v\to v^*`$, $`d\to d_0`$. For any fixed test of (15)–(16), (10) gives its normalized value at $`t=x\sqrt h`$. We can use this test for the entire tail, including in the Hellinger budget.

Specifically, keep $`q=f`$ on $`|y|\le\sqrt{2h}`$ and use $`q=e^h/\sqrt h`$ outside. By [U, §6] and (19),
$$
 \begin{gathered}
        \|q\|_\infty=o(e^h),\quad
        E_\gamma q=E_\gamma f+o(1),\quad
                 e^{-h/2}\|q\|_{2,\gamma}\le e^{d/2}Y(A)+o(1),\\
        \mathcal T q(y)\ge0\quad(y\in\mathbb R),\qquad
              \mathcal T q(y)\ge(1-o(1))F(t)\quad(y\ge t).           \tag{21}
 \end{gathered}
$$
Here are details on the small changes in this application. The imaginary integral on the line of real part $`(1+\rho)y/2`$ has the strict vertical gap of [U, (19)] near and beyond the cutoff, because $`2x_2/(1+\rho)<\sqrt2`$ and $`H/h\to1`$. Thus the retained supremum is exponentially smaller than $`e^h`$. The absolute conditional integral over the discarded range for $`|y|\le x_3\sqrt h`$, or over the retained range for larger centers, has a strict exponential saving relative to the cap contribution exactly as in [U, (20)], absorbing the polynomial change of the cap. For centers in $`[t,x_3\sqrt h]`$, (18) gives $`F(y)\ge(1-o(1))F(t)`$. In fact the arguments stay in a compact subinterval to the right of the slit in scaled coordinates. There the amplitude (15) is bounded below by $`\epsilon`$ on the real radius, and the rate $`\psi`$ has strictly positive derivative by [U, §4]. For scaled displacements at most $`h^{-1/2}`$ the prefactor changes by $`1+o(1)`$, while larger positive displacements gain exponentially in $`\sqrt h`$. On the remaining upper tail the cap gives an exponent at least $`1-(\sqrt2-x_3)^2/(2s^2)>I(x_2)`$ up to $`o(1)`$ as in [U, §6]. The null mean and norm claims follow by (20), Cauchy–Schwarz and $`\gamma\{|y|>\sqrt{2h}\}=O(e^{-h}/\sqrt h)`$.

By (21), under either budget
$$
     E_P q\le L^{1/4}\left(\sum_j |b_j|^2+\epsilon\right)
                              +c_j e^{d/2}Y(A)+o(1).                 \tag{22}
$$
Here on the right $`c_j`$ denotes the budget constant of (1), not a Hermite coefficient. For chi-square use Cauchy–Schwarz. For Hellinger expand the density as the square of its root; the extra quadratic term is bounded by $`c_*e^{-h}\|q\|_\infty=o(1)`$. Since the conditional test is nonnegative, divide (22) by the lower bound in (21) and use (10). Optimizing over fixed polynomials as in §4 proves the limsup in (2), with no support restriction.

### 7. A boundary optimizer and both lower mass bounds

For any fixed $`c>0`$, maximize the mass $`p_h`$ at $`t=x\sqrt h`$ under support $`[-K\sqrt h,K\sqrt h]`$ and chi-square radius $`c e^{-h/2}`$, i.e. the budget on $`\chi^2`$ is $`c^2 e^{-h}`$. A maximizer exists by weak compactness, upper semicontinuity of the mass at a closed point, and continuity to $`L^2(\gamma)`$ on compact support of the observed density map. The latter follows by integrating the continuous pairwise inner products of the single-center kernels, or by domination on a fixed compact set of centers. By [W, Theorem],
$$
            p_h\asymp h^\beta e^{-h I(x)}
$$
uniformly on the chosen compact interval. The chi-square constraint binds, since otherwise adding a small proportion of $`\delta_t`$ increases the mass. For the same reason the maximizing law minimizes chi-square over priors of mass at least $`p_h`$ at $`t`$: any improvement would permit an increase in mass.

Write $`P_*`$ for its observed law and define
$$
         f_*=\frac{dP_*/d\gamma-1}{c e^{-h/2}},\qquad
          b_h=-\min_{|u|\le K\sqrt h}\mathcal T f_*(u),\quad
          B_h=e^{h/2}b_h .
$$
Here $`E_\gamma f_*=0`$, $`\|f_*\|_{2,\gamma}=1`$ and $`B_h\ge-o(1)`$, the latter by integrating the smoothing against $`\gamma_\rho`$ and bounding the absolute tail by $`\sqrt{\Pr_{\gamma_\rho}(|X|>K\sqrt h)}`$ by conditional Jensen. Since the chosen prior minimizes chi-square at the mass constraint, it minimizes the linear functional with normal $`f_*`$ there. This follows by taking the derivative toward any feasible prior. The minimum of that linear functional is obtained by putting mass $`p_h`$ at $`t`$ and the rest at a minimizing center. Therefore
$$
   f=e^{h/2}(f_*+b_h),\quad F=\mathcal T f
       \quad\Longrightarrow\quad
      p_h F(t)=c+B_h,\qquad E_\gamma f=B_h .                          \tag{23}
$$

We first check $`B_h=O(1)`$. If it diverged along a subsequence, use $`f/(1+B_h)`$ in (11). Its smoothing is nonnegative on the interval and the scaled norm is $`\sqrt{1+b_h^2}/(1+B_h)\to0`$. Its truncated mean differs from its full mean by $`o(1)`$ by the same conditional Jensen estimate. Section 3 then gives a limit with zero outer norm, hence identically zero by the Laurent coefficients. But (23), (10) and the bound on $`p_h`$ preclude a vanishing amplitude at $`v_h`$. This contradiction proves boundedness.

Now take subsequences as in §6 with $`B_h\to B`$, $`p_h/(h^\beta e^{-h I(x)})\to p_*>0`$ and amplitude limit $`A`$. By (10), (12) and (23),
$$
 \begin{gathered}
       L^{1/4}X(A)\le B,\qquad e^{d_0/2}Y(A)\le 1,\\
       p_*=\sqrt{\pi M}\,G(v^*)e^{-\lambda^* d_0}
                                       \frac{B+c}{A(v^*)},
               \qquad \lambda^*=v^*/(2\tau),\quad A(v^*)>0 .
 \end{gathered}                                                       \tag{24}
$$
Indeed the scaled norm for $`f`$ tends to one, and its truncated mean tends to $`B`$. By (14) this gives $`p_*\ge\mathcal P_c(v^*,d_0)`$. The reverse bound holds by §6 using budget constant $`c`$ for chi-square. Hence both inequalities in (24) must be equalities, since $`c>0`$. We have proved (2) for chi-square, including the lower bound with a point mass. In particular, equality holds with a limit in (13).

We next show that
$$
                    \mathsf H^2(P_*,\gamma)\sim c^2 e^{-h}/4.        \tag{25}
$$
It is not enough merely to know $`\chi^2(P_*,\gamma)\to0`$. We use the concentration consequence of (13). In the area isometry (4), write $`\mathcal S f(z)=(\mathcal T f)(z)e^{-Q(z)/2}/\sqrt{\pi\sqrt L}`$, with ordinary area on $`\mathbb C`$. We may use complex $`L^2`$ by the same isometry proof, or complexify it. Since $`e^{-h/2} f=f_*+b_h`$ and $`b_h\to0`$, the squared area norm of $`\mathcal S f_*`$ is concentrated in any fixed sufficiently small tube of $`\mathcal C`$ in scaled coordinates. In unscaled coordinates let this tube be $`\Omega_h`$; it has area $`O(h)`$ and satisfies
$$
            |\Re z|\le(x_2+\epsilon_0)\sqrt h\quad(z\in\Omega_h)
$$
with $`\epsilon_0>0`$ as small as desired. Thus
$$
           f_*=\mathcal S^*(1_{\Omega_h}\mathcal S f_*)+o_{L^2(\gamma)}(1).
                                                                         \tag{26}
$$
This is immediate from $`\mathcal S^*\mathcal S=1`$ and the contraction of the adjoint.

Pass on the real line to Lebesgue norm by multiplying by $`(2\pi)^{-1/4}e^{-y^2/4}`$. In these coordinates the modulus of the kernel of $`\mathcal S`$ is
$$
               C_\rho\exp\{-c_\rho(\Re z-(1+\rho)y/2)^2\},           \tag{27}
$$
by completing the square in the heat kernel; the imaginary quadratic cancels. By Cauchy–Schwarz on $`\Omega_h`$, the first term on the right of (26), in Lebesgue coordinates, is bounded by $`C\sqrt h`$ everywhere, and its squared integral outside $`|y|\le y_0\sqrt h`$ tends to zero for fixed $`2(x_2+\epsilon_0)/(1+\rho)<y_0<\sqrt2`$. The latter follows from the Gaussian gap in (27) starting at distance a fixed multiple of $`\sqrt h`$ and increasing linearly on both tails.

Consequently the approximating function in (26), in the original coordinates and multiplied by $`c e^{-h/2}`$, tends uniformly to zero on that real interval, and the measure $`f_*^2\,d\gamma`$ gives negligible mass to its complement. Under this same probability measure, $`c e^{-h/2}f_*`$ tends to zero in probability. To check this last inference, on the central interval wherever its modulus exceeds a fixed positive threshold, eventually $`|f_*|`$ is at most twice the absolute error in (26), so the mass there tends to zero. Now
$$
        \frac{\mathsf H^2(P_*,\gamma)}{c^2e^{-h}}
         =\int\frac{f_*^2}{(1+\sqrt{1+c e^{-h/2}f_*})^2}\,d\gamma
                                      \longrightarrow \frac14,
$$
using boundedness of the factor. This proves (25).

For the Hellinger lower bound at budget $`c_* e^{-h}`$ use any $`c<2\sqrt{c_*}`$ and let $`c`$ increase to this value, using continuity of (3). All arguments used arbitrary convergent parameter subsequences, proving the asserted compact uniformity. The remaining task is to show the phase really varies.

### 8. The minimizing phase and strict oscillation

Fix $`0<v<\tau`$ and put $`p=1-v/\tau`$, $`q=v/\tau=2\lambda`$. In this section $`p,q`$ refer only to harmonic measures. On the periodic strip let $`P_i,P_o`$ be the left and right boundary densities at $`v`$, normalized individually to probability against $`\int_\theta`$, so the harmonic extension averages with densities $`pP_i`$ and $`qP_o`$. For example, with respect to unnormalized $`d\theta`$, the left density before normalization is the periodization of
$$
         \frac{\sin(\pi v/\tau)}
                 {2\tau(\cosh(\pi\theta/\tau)-\cos(\pi v/\tau))},
$$
from the ordinary half-plane Poisson kernel by exponentiating the strip. The right one uses $`\tau-v`$. Both normalized densities are strictly positive, smooth and even. Define
$$
 \begin{split}
     C_v &=\exp\left\{p\int_\theta P_i\log P_i+
                 \frac q2\int_\theta P_o\log(P_o/W)\right\},\\
     D_c(v,d)&=\log\frac{q L^{1/4}}{p c}-\frac d2+
              \frac12\int_\theta\log(P_o/W)-\int_\theta\log P_i.
 \end{split}                                                         \tag{28}
$$
The integrals in the **second** line are uniform angular means without harmonic weights. We claim the exact criterion
$$
 \boxed{\begin{gathered}
     \mathcal P_c(v,d)\ge
       \frac{\sqrt{\pi M}\,G(v)}{C_v}
               \left(\frac{L^{1/4}}p\right)^p
               \left(\frac{c}q\right)^q,\qquad
      \text{equality iff }D_c(v,d)\in 2\tau\mathbb Z .
 \end{gathered}}                                                      \tag{29}
$$

To see the bound, apply the subharmonic inequality to $`\log |A|`$ and then Jensen's inequality on the two boundaries, with the second boundary taken in square norm:
$$
             1=A(v)\le C_v X(A)^p Y(A)^q .
$$
Zeros are handled by truncating the log below and passing to the limit. Weighted arithmetic-geometric mean gives
$$
    L^{1/4} X+c e^{d/2}Y\ \ge\
       (L^{1/4}/p)^p(c e^{d/2}/q)^q X^p Y^q .
$$
The factor depending on $`d`$ cancels $`e^{-\lambda d}`$ in (3).

At equality the positive numbers $`X_*,Y_*`$ solving
$$
         C_v X_*^p Y_*^q=1,\qquad
             Y_*/X_*=qL^{1/4}/(p c e^{d/2})
$$
give the prescribed boundary log moduli
$$
                 U_i=\log(X_* P_i),\qquad
                 U_o=\log(Y_*\sqrt{P_o/W}).
$$
Let $`U`$ be their harmonic extension. Then $`U(v)=0`$, and the difference of the uniform means of $`U_o`$ and $`U_i`$ is $`D_c(v,d)`$. A harmonic conjugate $`\widetilde U`$ exists on the unwrapped strip, normalized by $`\widetilde U(v)=0`$. Its increment under $`\theta\mapsto\theta+2\pi`$ is
$$
                         2\pi D_c(v,d)/\tau,                         \tag{30}
$$
since the angular mean of $`U`$ is affine across the strip and $`\partial_\theta\widetilde U=\partial_u U`$. By evenness the increment from $`0`$ to $`\pi`$ is half that number. On $`\theta=0`$ the conjugate is identically zero.

If the congruence in (29) holds, $`A=\exp(U+i\widetilde U)`$ is therefore periodic and positive on both radii, with the required normalization and exactly the prescribed costs. Smooth periodic boundary data give continuous boundary values for this exponential, for example by their rapidly decaying Fourier series and the corresponding conjugate series. Section 4 allows this $`A`$ in the infimum, proving equality.

Conversely suppose the infimum yields equality. Use a minimizing sequence of admissible Laurent polynomials. The pairs of costs converge to $`X_*,Y_*`$: they are bounded, neither can tend to zero, and the two scalar inequalities force the unique equality pair at every limit. All nonnegative Jensen losses tend to zero. On the inner boundary the loss before multiplying by $`p`$ is
$$
                 \int_\theta P_i\log\frac{P_i}{|A|/X},
$$
and on the outer boundary the corresponding loss before multiplying by $`q/2`$ uses $`P_o`$ and $`W|A|^2/Y^2`$. For either pair of probability densities $`P,Q`$, if $`\int_\theta P\log(P/Q)\to0`$, then $`\int_\theta P|\log(P/Q)|\to0`$: put $`z=Q/P`$ and use
$$
                z-1-\log z\ge(\sqrt z-1)^2.
$$
The left side has vanishing $`P`$-mean, then $`|z-1|`$ does also by Cauchy–Schwarz, proving the assertion. Since $`P_i,P_o`$ are bounded below, the two boundary log moduli converge in ordinary $`L^1`$ to $`U_i,U_o`$.

Extract an analytic limit $`A_*`$ locally uniformly on the open strip by the coefficient bounds in §1. For every interior point, subharmonicity and the boundedness of its Poisson densities imply $`|A_*|\le e^U`$ from this boundary log convergence. At $`v`$ there is equality and $`A_*(v)=1`$. On the unwrapped strip the maximum principle applied to $`A_* e^{-U-i\widetilde U}`$ forces
$$
                              A_*=e^{U+i\widetilde U} .
$$
The limit is periodic and nonnegative on both open radii, and the displayed exponential never vanishes. Thus (30) and its half-increment must both be multiples of $`2\pi`$. This is exactly the congruence in (29), proving necessity even for approximating sequences.

Finally $`D_c(v,d)`$ has slope $`-1/2`$ in $`d`$. There is one and only one minimizing phase modulo $`4\tau`$, and every other phase gives a strictly greater value. This proves Theorem 1.

The constants and the oscillation in this argument concern the open interval between the focus and the major axis endpoint. The compactness estimates are not asserted to be uniform up to those endpoints; in particular the result does not infer any endpoint oscillation by substituting a limiting $`v`$ in (29).
