# When changing the entire mixing law no longer helps
## Relative-error equivalence to a single contaminating Gaussian beyond the major axis

*Research draft. Proposed proof; no external review, formalization or priority claim. Inputs: [T, How much of a Gaussian mixture can hide in its tail?](how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md), [U, The logarithmic power in a hidden Gaussian tail](the-logarithmic-power-in-a-hidden-gaussian-tail.md) and [W, A hidden tail across the focus and the major axis](a-hidden-tail-across-the-focus-and-the-major-axis.md). No coding assumption is needed.*

> **导读**　如果允许把整个高斯混合背景推倒重来，通常比往标准背景里只塞一个异常点更容易藏住尾部。这里证明一个分界：越过椭圆的长轴端一段固定距离以后，重排背景的优势连常数倍都不剩。任意混合能藏的最大尾质量，只放一个异常点就能做到相对误差趋零。
>
> 证明的关键是给通常的检验加一个很小的修正。修正后，所有可能的隐均值对应的条件期望都非负，原假设下的平均值却几乎消失。把热变换除以一个整函数，再减去所得函数的全部极点主部，就能同时满足这两项要求。

### 1. The right-hand regime

Fix $`0<\rho<1`$, $`c_*>0`$, and let
$$
   Y=X+s Z,\qquad s=\sqrt{1-\rho},\qquad
   Z\sim\gamma=\mathcal N(0,1)
$$
with $`X`$ arbitrary and independent of $`Z`$. The null mixing law $`\gamma_\rho=\mathcal N(0,\rho)`$ gives the observed null $`\gamma`$. For observed law $`P`$ consider the two budgets
$$
   \chi^2(P,\gamma)=\int (dP/d\gamma-1)^2\,d\gamma\le c_*e^{-h},
   \qquad\text{or}\qquad
   \mathsf H^2(P,\gamma)=\int (\sqrt{dP/d\gamma}-1)^2\,d\gamma\le c_*e^{-h}.
$$
Write $`T_j(x,h)`$ for the supremum of $`\Pr(X\ge t)`$, $`t=x\sqrt h`$, under the respective budget $`j=\chi,\mathrm H`$. All logs are natural. Set
$$
 \begin{gathered}
    L=1-\rho^2,\qquad \tau=\tfrac12\operatorname{arcosh}(1/\rho),
      \qquad M=1/(2\tau),\\
    x_1=\sqrt{2\rho M\sqrt L},\quad x_2=x_1\cosh\tau,\quad
    x_3=(1+\rho)/\sqrt2,\quad
        \kappa=2/(1+\rho),\quad \sigma^2=s^2/(1+\rho).
 \end{gathered}
$$
In particular $`0<x_1<x_2<x_3<\sqrt2`$ and $`x_2>\rho\sqrt2`$ by [U, §§1,4]. The density relative to $`\gamma`$ for a single hidden center $`t`$ is
$$
            k_t(y)=s^{-1}\exp\{y^2/2-(y-t)^2/(2s^2)\}.
$$
Use the following two single-center answers:
$$
 \begin{split}
 p_\chi(t,h)&=\sqrt{c_*}\,L^{1/4}
                       \exp\{-h/2-t^2/(2(1+\rho))\},\\
 p_{\rm H}(t,h)&=\text{the unique }p>0\text{ with }
 B_t(p):=\int(\sqrt{1+p k_t}-1)^2\,d\gamma=c_* e^{-h}.
 \end{split}                                                         \tag{1}
$$
The second equation is strictly increasing from zero to infinity in its argument, by pointwise increase, domination on bounded $`p`$-intervals and monotone convergence.

**Theorem 1.** For each fixed $`\delta>0`$, uniformly for all real $`x\ge x_2+\delta`$,
$$
       \boxed{\displaystyle T_j(x,h)=(1+o(1))p_j(x\sqrt h,h)
                            \qquad(j=\chi,\mathrm H).}               \tag{2}
$$
The same statements hold for the maximum possible mass at the **single point** $`t`$. In both cases the lower mass bounds are achieved to relative error $`o(1)`$ by the mixing law
$$
                    (1-p)\gamma_\rho+p\,\delta_t .
$$
There is no constraint on the other mixing laws. One may also condition the null background on $`|X|\le K\sqrt h`$ for any fixed $`K>4`$ if the target atom is retained.

The statement is stronger than a rate or power comparison. Although the equations in (1) use the extra unnormalized density $`p k_t`$ above one, the normalizing subtraction in an actual mixture has negligible effect here. The theorem allows the optimizer to reallocate *all* of the mixing law. This freedom can change even the exponential rate at smaller positive thresholds, as shown by [T] and [U]. The proof of (2) is in §§2–5. We give explicit consequences and constant-factor bounds all the way back to $`x_2`$ in §§6–7.

### 2. A uniform scale for the single-center answer

Use $`\Phi`$ and $`\bar\Phi`$ for the standard normal distribution and survival functions. Write $`m=\sqrt h`$ and
$$
     A=\sqrt{2h-\log h},\quad a=(A-t)/s,\quad
       d=(\kappa t-A)/\sigma,\qquad
       R=\|k_t\|_{2,\gamma}=L^{-1/4}e^{t^2/(2(1+\rho))}.
$$
Completing the square gives
$$
          k_t^2\,d\gamma/R^2=d\mathcal N(\kappa t,\sigma^2),
            \qquad \bar\Phi(A)\asymp e^{-h}.                         \tag{3}
$$
Uniformly over $`t\ge x_2 m`$,
$$
  p_{\rm H}(t,h)\asymp
     p_0:=\min\left\{
          \frac{e^{-h}}{\bar\Phi(a)},\
          \frac{e^{-h/2}}{R\sqrt{\Phi(-d)}}\right\}.                  \tag{4}
$$
Indeed $`\varphi(u)=(\sqrt{1+u}-1)^2`$ is comparable to $`\min(u^2,u)`$ for $`u\ge0`$. To bound $`B_t(p_0)`$ from above use the quadratic up to $`A`$ and the linear bound thereafter. If the first bound in (4) is attained, Jensen on $`[A,\infty)`$ gives
$$
          B_t(p_0)\ge\bar\Phi(A)
                      \varphi\big(p_0\bar\Phi(a)/\bar\Phi(A)\big)
                              \gtrsim e^{-h}.
$$
If the second bound is attained, $`p_0 k_t`$ is bounded on $`(-\infty,A]`$. In fact $`k_t`$ is increasing there since $`t>\rho A`$, and
$$
      p_0 k_t(A)\le
             \frac{e^{-a^2/2}}{s m\,\bar\Phi(a)}\le C(1+a_+)/m\le C'
$$
by the Gaussian tail bound. Thus the quadratic bound works in both directions there. Now use $`B_t(\theta p)\le\theta B_t(p)`$ for $`0\le\theta\le1`$ by convexity, and the reverse inequality for $`\theta\ge1`$, proving (4).

For some fixed $`c>0`$ and both answers,
$$
                     p_j(t,h)\le e^{-(1/2+c)h}
                       \qquad(t\ge x_2 m,\ h\text{ large}).          \tag{5}
$$
For Hellinger use the second bound up to $`t=x_3 m`$, where $`d\le O(\log h/m)`$, and the first thereafter, since then $`a_+\le s m/\sqrt2`$. For chi-square use (1).

This proves the lower bounds of (2). In the ordinary mixture the observed density is $`1+p(k_t-1)`$, and chi-square is $`p^2(R^2-1)`$. For Hellinger the $`L^2(\gamma)`$ norm of the difference between the square roots of $`1+p k_t`$ and $`1+p(k_t-1)`$ is at most $`2p`$ for $`p\le1/2`$. This is exponentially smaller than $`e^{-h/2}`$ by (5), so reducing $`p_{\rm H}`$ by a vanishing relative amount suffices by convexity. Conditioning the background as stated in the theorem has an exponentially negligible chi-square norm cost by [W, §3]; for Hellinger use convexity of squared Hellinger distance under mixtures and the triangle inequality.

### 3. Cancel the null mean without giving up the far tail

Write
$$
 (\mathcal T f)(z)=\frac1{\sqrt{2\pi}s}
            \int_{\mathbb R} f(y)e^{-(y-z)^2/(2s^2)}\,dy,\qquad
        Q(z)=(\Re z)^2/(1+\rho)+(\Im z)^2/s^2 .
$$
For real $`u`$, $`\mathcal T f(u)`$ is the conditional expectation of $`f(Y)`$ at center $`u`$. It is entire for $`f\in L^2(\gamma)`$ by [U, §2].

**Lemma.** Fix $`x_0>x_2`$ and $`C_0>0`$. Suppose $`f\ge0`$ vanishes for $`y<\kappa x_0 m`$ and $`\|f\|_{2,\gamma}\le C_0 e^{-h/2}`$. There is a real correction $`r`$ such that, for some $`c>0`$ independent of $`f,h`$ and all sufficiently large $`h`$,
$$
 \begin{gathered}
       \|r\|_{2,\gamma}\le e^{-h/2-ch},
               \qquad |r(y)|\le e^{-h/2-ch+y^2/4},\\
       \mathcal T(f+r)(u)\ge0\quad (u\in\mathbb R),
              \qquad \mathcal T r(u)\ge0\quad (u\ge x_0m),\\
                  0\le E_\gamma(f+r)\le e^{-h-ch}.
 \end{gathered}                                                       \tag{6}
$$

**Proof.** Put $`D=\mathcal T f`$. By Cauchy–Schwarz and (3), for a constant $`c_1>0`$,
$$
         |D(z)|\le C e^{-h/2+Q(z)/2}
                 e^{-c_1(x_0m-\Re z)_+^2}.                           \tag{7}
$$
The imaginary part contributes $`e^{(\Im z)^2/(2s^2)}`$; the real Gaussian from the squared kernel has a tail starting at $`\kappa x_0 m`$. We will cancel $`D`$ approximately near the origin by a Gaussian times a polynomial, leaving its positive real values farther out almost untouched.

Choose $`\ell>1`$ so that $`\sqrt\ell\, x_2<x_0`$. Take $`H=2N/M=\ell h+O(1)`$ for an integer $`N`$. Use [U, (15)] with this $`H`$, and put
$$
                B(z)=e^{-(h+H)/2}F_H(z).
$$
The function $`B`$ is nonnegative on the real line and all its zeros are in the scaled slit $`[-x_1\sqrt H,x_1\sqrt H]`$. For the ellipse $`\mathcal C=\{x_1\cosh(\tau+i\theta)\}`$, [U, (12), (16)–(17)] give
$$
 \begin{split}
       |B(z)|&\le C e^{-h/2+Q(z)/2}
                         e^{-c_2{\rm dist}(z,\sqrt H\,\mathcal C)^2},\\
        \int B\,d\gamma_\rho &\le C\sqrt H\, e^{-(h+H)/2}.
 \end{split}                                                          \tag{8}
$$
Moreover on any fixed compact neighborhood of $`\mathcal C`$ disjoint from the slit, the estimate of [U, (16)] at argument $`\sqrt H\,w`$ is two-sided with exponent $`H\psi(w)`$, and $`\psi=1/2+Q/2`$ on $`\mathcal C`$. Hence by (7) there are two fixed neighboring confocal ellipses, one just inside and one just outside $`\mathcal C`$, on whose scaled contours we have
$$
                        |D/B|\le e^{-c_3 h}.                         \tag{9}
$$
Indeed one may first keep $`\Re z\le x_0m-\epsilon_0 m`$ there for some fixed $`\epsilon_0>0`$, then make $`H(1/2+Q(w)/2-\psi(w))`$ smaller than $`c_1\epsilon_0^2 h/2`$ by continuity.

Let $`R_0`$ be the sum of the principal parts of $`D/B`$ at all the zeros of $`B`$. It is real rational with zero limit at infinity. For $`z`$ in the closed region bounded by $`\sqrt H\,\mathcal C`$, the Cauchy integral of $`D/B`$ against $`d\zeta/(2\pi i(\zeta-z))`$ on the larger contour is $`D(z)/B(z)-R_0(z)`$ with removable values filled in. For $`z`$ outside the region, the same integral on the smaller contour is $`-R_0(z)`$. Both lengths are $`O(\sqrt H)`$ and denominators at least $`c_4\sqrt H`$. Consequently for $`\eta=e^{-c_3 h/2}`$ and all sufficiently large $`h`$,
$$
 \begin{array}{ll}
        |D-BR_0|\le \eta |B|,& \text{inside, including the boundary},\\
        |R_0|\le\eta,&\text{outside}.
 \end{array}                                                          \tag{10}
$$
Now put $`E=B(\eta-R_0)`$. This is a real polynomial times $`e^{-\alpha z^2/2}`$, for $`\alpha`$ of [U, (13)], and $`\alpha s^2<1`$. Thus $`r(y)=\mathbb E E(y+i sZ)`$ belongs to $`L^2(\gamma)`$ and $`\mathcal T r=E`$ by the imaginary shift argument of [U, §5]. By (10), on the real line $`D+E`$ is between zero and $`2\eta B`$ in the inner region, and between $`D`$ and $`D+2\eta B`$ outside. This proves both positivity assertions.

To check the norm and pointwise bounds, outside the region use $`|E|\le 2\eta|B|`$; inside use $`|E|\le |D|+2\eta|B|`$ and (7), since the whole inner region has real part at most $`x_0m-\epsilon_0 m`$. Throughout,
$$
  |E(z)|\le C e^{-h/2-c_5h+Q(z)/2}
                   \left(1_{\{|z|\le C_1m\}}+
                           e^{-c_2{\rm dist}(z,\sqrt H\,\mathcal C)^2}\right)
                                                                         \tag{11}
$$
for some $`c_5>0`$. The area identity [U, (4)] gives the norm bound absorbing a polynomial. For the pointwise bound shift the imaginary integral to the line $`z=(1+\rho)y/2+i v`$:
$$
         r(y)=\frac1{\sqrt{2\pi}s}\int_{\mathbb R}
                         E(z)\exp((z-y)^2/(2s^2))\,dv .
$$
The shift is valid for the polynomial times Gaussian just noted. As in [U, §6], $`Q(z)/2+\Re((z-y)^2)/(2s^2)=y^2/4`$ on this line, and the parenthesis in (11) has integral at most $`C(1+m)`$ in $`v`$.

Finally by (8), (10) and (7),
$$
 \begin{split}
    0\le E_\gamma(f+r)
       &=\int(D+E)\,d\gamma_\rho\\
       &\le 2\eta\int B\,d\gamma_\rho+
          C e^{-h/2}\int_{|u|\ge x_2\sqrt H}
                         e^{-u^2/(2\rho(1+\rho))}\,du .
 \end{split}
$$
Both terms are at most $`e^{-h-ch}`$ after adjusting $`c`$, because
$$
       \frac{x_2^2}{\rho(1+\rho)}=\frac{\sinh(2\tau)}{2\tau}>1 .
$$
This proves (6). The correction cancels a mean; its sign as a function of the observation need not be constant. $`\square`$

### 4. Chi-square: a kernel test and short intervals

It suffices for the rest of the proof of (2) to take $`\delta`$ small and fixed. Choose $`x_2<x_0<x_2+\delta<x_3`$. For $`t\ge (x_2+\delta)m`$, use the lemma with
$$
                 f(y)= e^{-h/2} k_t(y)1_{\{y\ge\kappa x_0m\}}/R .
$$
For $`q=f+r`$, Cauchy–Schwarz and (6) under the chi-square budget give
$$
                    E_P q\le (\sqrt{c_*}+o(1))e^{-h}.
$$
For $`t\le u\le t+1`$, by (6),
$$
         \mathcal T q(u)\ge \mathcal T f(u)
                          \ge (1-o(1)) e^{-h/2} R .                  \tag{12}
$$
In fact
$$
         \int k_t k_u\,d\gamma
            =L^{-1/2}\exp\{(2tu-\rho(t^2+u^2))/(2L)\}
$$
is increasing on this interval in $`u`$ for all sufficiently large $`h`$, and the normalized product measure is Gaussian with mean $`(t+u)/(1+\rho)`$ and variance $`\sigma^2`$. The omitted fraction is exponentially small uniformly. Elsewhere $`\mathcal T q`$ is nonnegative. This bounds the mass of $`[t,t+1]`$ by $`(1+o(1))p_\chi(t,h)`$ uniformly. Sum over $`[t+j,t+j+1]`$, $`j\ge0`$: the ratios to the first bound for $`j\ge1`$ are bounded by $`C e^{-tj/(1+\rho)}`$. This proves the chi-square assertion.

### 5. Hellinger: preserve the optimal bounded score

Keep $`x_0`$ as in §4. Write $`p=p_{\rm H}(t,h)`$, $`u_t=p k_t`$, and take the derivative of the Hellinger cost:
$$
       a_t(y)=1-(1+u_t(y))^{-1/2},\qquad
               D_*(v)=v^2/(1-v)\quad(v<1).
$$
We have
$$
 \begin{split}
       (\sqrt w-1)^2&\ge v(w-1)-D_*(v)
                                     \quad(w\ge0,\ v<1),\\
       a_t u_t&=\varphi(u_t)+D_*(a_t),\qquad
                        \varphi(u_t)\le a_t u_t\le2\varphi(u_t),\\
       \|a_t\|_{2,\gamma}^2&\le B_t(p)=c_*e^{-h}.
 \end{split}                                                         \tag{13}
$$
The first inequality is a completed square in $`\sqrt w`$, with equality for $`v=1-1/\sqrt w`$ when $`w>0`$.

Choose $`\epsilon=1/h`$, $`Y_0=\kappa x_0m`$, and $`Y_1=(\sqrt2+b)m`$ for a small fixed $`b>0`$. We can take $`b`$ so small that $`Y_1<t/\rho`$ and
$$
                        -h/2-ch+Y_1^2/4\le -ch/2 ,
$$
where $`c`$ is from (6) with $`C_0=\sqrt{c_*}`$. Define
$$
       f=(1-2\epsilon)a_t\,1_{\{Y_0\le y\le Y_1\}},\qquad
       f^\uparrow=f+(1-2\epsilon)1_{\{y>Y_1\}} .
$$
The latter is nondecreasing on the whole line since $`k_t`$ increases to $`t/\rho`$. The low cutoff loses negligibly from the scalar identity:
$$
          \int_{y<Y_0}a_t u_t\,d\gamma
                    \le p^2 R^2 \Phi((Y_0-\kappa t)/\sigma)
                    \le C e^{-h-c_6 h} .                              \tag{14}
$$
Indeed by (4) bound the last Gaussian probability relative to $`\Phi(-d)`$. If $`d\le0`$ the denominator is at least $`1/2`$ and the numerator exponentially small. Otherwise the standardized arguments differ by $`(A-Y_0)/\sigma\gtrsim m`$, giving an exponentially small ratio by translating the Gaussian integral. There is no loss at the high cutoff in a lower estimate with $`f^\uparrow`$, because $`a_t\le1`$.

Use (6) on $`f`$. Put
$$
     q(y)=
        \begin{cases}
                f(y)+r(y), & |y|\le Y_1,\\
                1-\epsilon,& |y|>Y_1 .
        \end{cases}
$$
We claim
$$
         \mathcal T q(u)\ge0\quad(u\in\mathbb R),\qquad
              \mathcal T q(u)\ge \mathcal T f^\uparrow(u)
                                            \quad(u\ge t).           \tag{15}
$$
To check the cap let $`D_u=\Pr(|u+sZ|>Y_1)`$. The conditional absolute integral of $`r`$ on the discarded region when $`|\kappa u|\le Y_1`$, or on the retained region when $`|\kappa u|\ge Y_1`$, is $`o(\epsilon)D_u`$ uniformly. By (6) and the conditional Gaussian density, the relevant exponent in $`y`$ after extracting $`-h/2-ch`$ is $`y^2/4-(y-u)^2/(2s^2)`$, with unconstrained maximizer $`\kappa u`$. On the indicated constrained domains its maximum occurs at the nearer endpoint $`\pm Y_1`$, with uniform quadratic drop on each interval from its own maximizing endpoint. The absolute integral is therefore bounded by
$$
         C\exp\{-h/2-ch+Y_1^2/4-(Y_1-|u|)^2/(2s^2)\}.
$$
Now $`D_u\ge c' m^{-1}e^{-(Y_1-|u|)_+^2/(2s^2)}`$. If $`|\kappa u|\le Y_1`$, compare with $`\mathcal T(f+r)`$ and use (6), paying the discarded integral from the extra cap of at least $`\epsilon`$ over $`f^\uparrow`$ on both tails. If $`|\kappa u|\ge Y_1`$, pay the retained absolute integral from the same extra cap. This proves (15).

The test $`q`$ is bounded above by $`1-\epsilon`$ and below by $`-1`$ for large $`h`$. Its null price satisfies
$$
     E_\gamma q\le o(e^{-h}),\qquad
           \int D_*(q)\,d\gamma\le\int D_*(a_t)\,d\gamma+o(e^{-h}).     \tag{16}
$$
For the first assertion use (6), Cauchy–Schwarz on the discarded $`r`$, and $`\gamma\{|y|>Y_1\}\le e^{-h-\Omega(h)}`$. For the second, the cap costs at most $`\epsilon^{-1}`$ per tail observation. Inside, the absolute difference between $`D_*(q)`$ and $`D_*(f)`$ is at most $`C\epsilon^{-2}|r|(|f|+|r|)`$ by differentiation. Its integral is negligible by (6), (13), and $`D_*(f)\le D_*(a_t)`$ pointwise.

Denote the actual mass in the hidden tail by $`P_X[t,\infty)`$. Since $`f^\uparrow`$ is nondecreasing, (14)–(15) imply
$$
 \begin{split}
      E_P q&\ge P_X[t,\infty)\,\mathcal T f^\uparrow(t),\\
      p\,\mathcal T f^\uparrow(t)
                &\ge (1-2\epsilon)
                    \left(\int a_t u_t\,d\gamma-o(e^{-h})\right).
 \end{split}                                                         \tag{17}
$$
Apply the first line of (13) with $`w=dP/d\gamma`$, $`v=q`$, integrate and use (16):
$$
     E_P q\le c_*e^{-h}+\int D_*(a_t)\,d\gamma+o(e^{-h})
                          =\int a_t u_t\,d\gamma+o(e^{-h}).
$$
As the integral on the right is at least $`c_*e^{-h}`$, (17) gives the uniform upper bound in (2). This proves Theorem 1.

### 6. From the endpoint to the tail

We record the extension in order, without a relative-error assertion at the junction.

**Theorem 2.** Uniformly for all $`x\ge x_2`$, for both the full tail and the point mass,
$$
                       T_j(x,h)\asymp p_j(x\sqrt h,h) .             \tag{18}
$$
In combination with [W] and (4), this gives a constant-factor formula at every $`x\ge0`$, including thresholds depending on $`h`$.

It remains only to give the upper mass bound on $`x_2\le x\le x_2+\delta_0`$ for small fixed $`\delta_0>0`$ with $`x_2+\delta_0<x_3`$. Both single-center answers have order $`e^{-h/2-t^2/(2(1+\rho))}`$ here: the second bound in (4) supplies the upper order, and $`B_t(p)\le p^2 R^2`$ gives the lower. Take
$$
          H=2N/M=(x/x_2)^2 h+O(1),\qquad n=\lfloor m\rfloor .
$$
Use the angular polynomials $`P_n`$ of [W, (20)] and define
$$
             F(\sqrt H\,z)=e^{(h-H)/2}F_H(\sqrt H\,z)P_n(z)^4 .
$$
This is the same entire family as in [W, §7], rescaled so the rightmost contact point is within $`O(1/m)`$ of $`t`$. By [W, (21)–(22)] applied with $`n\asymp\sqrt H`$, its inverse $`f`$ satisfies
$$
             \|f\|_{2,\gamma}^2\le C e^h,\qquad
                     0\le E_\gamma f\le C .
$$
Indeed the real mean is bounded by $`C e^{(h-H)/2}\sqrt H/n^4`$. Also [W, (10)] holds here with exponent $`h/2+H Q(z)/2-cH{\rm dist}(z,\mathcal C)^2`$. The cap proof of [U, §6] works unchanged: for the vertical gap choose $`y_0`$ strictly between $`\kappa(x_2+\delta_0)`$ and $`\sqrt2`$, since the real extent of $`\sqrt{H/h}\,\mathcal C`$ is now at most $`x_2+\delta_0+O(1/h)`$. Thus [W, (12)] gives a bounded test expectation under the Hellinger budget, a nonnegative conditional transform everywhere and conditional lower bound $`F(u)`$ for $`t\le u\le x_3m`$.

On this interval $`u/\sqrt H\ge x_2-O(1/h)`$ stays strictly off the slit, so $`P_n(u/\sqrt H)\ge c`$ by [W, §7]. By [U, (12), (16)] and monotonicity of $`\psi`$ up to $`x_3+o(1)`$,
$$
          F(u)\ge c e^{(h-H)/2+H\psi(t/\sqrt H)}
                      \ge c' e^{h/2+t^2/(2(1+\rho))} .
$$
Here the contact with $`1/2+Q/2`$ has zero gradient difference. Past $`x_3m`$ the cap's conditional lower bound has a strictly larger exponential rate, by $`x_2+\delta_0<x_3`$. This proves (18).

### 7. The Hellinger constants at and beyond the saddle

We spell out a few consequences of Theorem 1. The same formulas hold for the tail and for an atom at $`t`$. We write $`\sim`$ for ratio tending to one.

**Before and through the saddle.** For a fixed $`\delta>0`$ and any fixed $`C_2`$, uniformly for $`(x_2+\delta)m\le t\le x_3 m+C_2`$,
$$
       T_{\rm H}(t/m,h)\sim
           \frac{2\sqrt{c_*}\, e^{-h/2}}{R\sqrt{\Phi(-d)}} .          \tag{19}
$$
In particular at $`t=x_3m`$, the factor is $`2\sqrt2`$ times the chi-square answer, not two. Indeed for $`p=p_{\rm H}`$ in this range $`\Phi(-d)`$ is bounded below. By (3)–(4), at $`A`$,
$$
        p k_t(A)\le C e^{-h/2}k_t(A)/R
                         \le C h^{-1/4} e^{-d^2/4}.
$$
This is uniformly small also below $`A`$ by monotonicity. Hence the contribution to $`B_t(p)`$ there is asymptotic to $`p^2 R^2\Phi(-d)/4`$. Above $`A`$ it is at most $`p\bar\Phi(a)`$. Since $`a\gtrsim m`$ here,
$$
           p\bar\Phi(a)\le C p k_t(A)e^{-A^2/2}/m=o(e^{-h}).
$$
This proves (19).

**Strictly beyond the saddle.** For fixed $`x_3<x<\sqrt2`$ put
$$
   b_x=(x-\rho\sqrt2)/s^2,\quad
   \zeta_x=\sqrt2/b_x\in(1,2),\quad
   J_x=\frac1{b_x\sqrt{2\pi}}\int_0^\infty
                     (\sqrt{1+u}-1)^2 u^{-1-\zeta_x}\,du .
$$
Then
$$
 \begin{split}
  T_{\rm H}(x,h)&\sim s(c_*/J_x)^{1/\zeta_x}
      h^{\tfrac12(1-(\sqrt2-x)/(\sqrt2 s^2))}
                   e^{-h(1-(\sqrt2-x)^2/(2s^2))}.                    \tag{20}
 \end{split}
$$
For $`C>0`$ put $`p=C m e^{-h+a^2/2}`$ and substitute $`y=A+v/m`$. With $`b_h=(t-\rho A)/(m s^2)\to b_x`$,
$$
 \begin{gathered}
     p k_t(A+v/m)=(C/s)\exp\{b_h v-\rho v^2/(2s^2h)\},\\
     e^h d\gamma(A+v/m)=(2\pi)^{-1/2}
                     \exp\{-(A/m)v-v^2/(2h)\}\,dv .
 \end{gathered}
$$
Use the linear bound on $`\varphi`$ for $`v>0`$ and the quadratic for $`v<0`$. Since $`b_x<\sqrt2<2b_x`$ these give an integrable bound uniform for large $`h`$. Passing to the limit and putting $`u=(C/s)e^{b_xv}`$ gives
$$
                     e^h B_t(p)\longrightarrow J_x(C/s)^{\zeta_x}.
$$
Squeeze between two fixed choices of $`C`$ and expand $`a^2/2`$ using $`A^2=2h-\log h`$ to obtain (20).

**The final transition.** For fixed $`v\in\mathbb R`$ and $`t=\sqrt{2h}+v`$,
$$
                  T_{\rm H}(t/m,h)\sim c_*e^{-h}/\Phi(v/s),           \tag{21}
$$
whereas for each fixed $`x>\sqrt2`$ the answer is $`\sim c_*e^{-h}`$. Take $`p=C e^{-h}`$ and evaluate $`B_t(p)/p`$ under the shifted law $`Y=t+sZ`$. The integrand $`\varphi(p k_t(Y))/(p k_t(Y))`$ lies in $`[0,1]`$. It tends almost surely to $`1_{\{v+sZ>0\}}`$ in the first case and to one in the second, by the explicit likelihood ratio. Dominated convergence and monotonicity give the claims.

Thus the Hellinger constraint does not merely select a different large-deviation exponent. There is a half-Gaussian transition at $`x_3`$, a distinct power and constant on the following open interval, and another transition at $`\sqrt2`$. All three are properties of the unrestricted mixture problem, not assumptions that the alternatives are two-component mixtures. No relative-error claim at $`x_2`$ itself is used or proved here.
