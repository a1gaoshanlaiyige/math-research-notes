# Sine and Airy laws for hidden Gaussian mass
## Prescribing whole local measures, and the exact cost of a one-sided tail

*Research draft. Proposed proof, not externally reviewed or formally verified. No priority claim. The local prescription theorem is proved here. To pass from compact windows to whole tails we use the order bounds of [W, A hidden tail across the focus and the major axis](a-hidden-tail-across-the-focus-and-the-major-axis.md).*

> **导读**　假如观测值几乎精确地服从标准正态分布，去掉已知的高斯噪声后，隐藏的均值能有多不规则？在很小的窗口里，能不能把几个尖峰同时放进去？只知道每个尖峰单独能有多高，并不能回答这个问题。
>
> 在区间内部，把位置按一个自然间距换算后，相隔整数的几个峰可以同时达到各自的上限。相隔半格的两个峰若要一样高，各自只能达到单峰上限的约 61%。靠近一个临界位置，等距的图景又消失了，取而代之的是 Airy 核。两条规律都能从有限个点推广到任意紧支撑的局部测度。
>
> 单点和整条右尾也不一样：内部的右尾多出一个几何级数因子，在焦点附近这个因子消失。这里各上限都是相对误差趋零的渐近公式。检验风险在上限的两侧分别趋于一和零，不含恰好踩线的情况。

### 1. The local prescription problem

Fix $`0<\rho<1`$ and $`s=\sqrt{1-\rho}`$. The observation has law $`P`$ given by
$$
      Y=X+sZ,\qquad Z\sim\gamma=\mathcal N(0,1),
$$
where $`X`$ has an arbitrary mixing law $`\mu`$ independent of $`Z`$. Under the null its law is $`\gamma_\rho=\mathcal N(0,\rho)`$, with Lebesgue density $`g_\rho`$, so $`P=\gamma`$. As $`h\to\infty`$ require either of the two budgets
$$
   \chi^2(P,\gamma)=\int (dP/d\gamma-1)^2\,d\gamma\le c_* e^{-h},
     \quad\text{or}\quad
   \mathsf H^2(P,\gamma)=\int(\sqrt{dP/d\gamma}-1)^2\,d\gamma\le c_* e^{-h}
                                                                    \tag{1}
$$
for fixed $`c_*>0`$. Both $`\mu`$ and the target may vary with $`h`$. Put
$$
 \begin{gathered}
    L=1-\rho^2,\quad \tau=\tfrac12\operatorname{arcosh}(1/\rho),
         \quad a^2=\rho\sqrt L,\quad N=h/(4\tau),\\
    x_1=a/\sqrt\tau,\quad x_2=x_1\cosh\tau,\quad x_3=(1+\rho)/\sqrt2,
          \qquad 0<x_1<x_2<x_3<\sqrt2 .
 \end{gathered}
$$
Here $`N`$ need not be integral, logs are natural, and $`a`$ is a Hermite scale, not the focal coordinate of [W].

We use two types of windows $`y_h(u)=b+r u`$ with $`b=b_h`$ and $`r=r_h>0`$. Their kernels are denoted by $`K`$.

- **Interior.** Take $`b=x\sqrt h`$, $`|x|<x_1`$, with $`h^{2/3}(x_1-|x|)\to\infty`$. Set
$$
    D(x)=\frac{\sqrt{x_1^2-x^2}}{a^2},\qquad
     r=\frac{2\pi}{\sqrt h\,D(x)},\qquad
     K(u,v)=\frac{\sin\pi(u-v)}{\pi(u-v)}.                            \tag{2}
$$
- **Focus.** Take
$$
 \begin{gathered}
    b=x_1\sqrt h=2a\sqrt N,\qquad r=aN^{-1/6},\\
    K(u,v)=\int_0^\infty\operatorname{Ai}(u+t)\operatorname{Ai}(v+t)\,dt
      =\frac{\operatorname{Ai}(u)\operatorname{Ai}'(v)
             -\operatorname{Ai}'(u)\operatorname{Ai}(v)}{u-v}.
 \end{gathered}                                                       \tag{3}
$$
Reflection gives the negative focus. Kernel diagonals are continuous limits, respectively $`1`$ and $`\operatorname{Ai}'(u)^2-u\operatorname{Ai}(u)^2>0`$. The last equality of (3) follows by integrating the Airy equation.

In a window, let $`\nu_h`$ be finite positive measures supported on a common compact interval of $`u`$ and converging weakly to $`\nu\ne0`$. Prescribe a submeasure $`m_h`$ of the mixing law, in physical coordinates, by
$$
     m_h(B)=\int 1_{\{y_h(u)\in B\}}\ r g_\rho(y_h(u))\,d\nu_h(u).     \tag{4}
$$
Lebesgue measure in $`u`$ would give exactly the local null measure. Let $`\Lambda`$ be the largest eigenvalue of the positive integral operator with kernel $`K`$ on $`L^2(\nu)`$. It is finite and positive by continuity, compact support and the positive diagonal. For atoms of weights $`w_i`$ at $`u_i`$ this is the largest eigenvalue of
$$
                      \left(\sqrt{w_iw_j}\,K(u_i,u_j)\right)_{ij}.
$$

**Theorem 1.** The supremum of $`\eta\ge0`$ for which some mixing law satisfies (1) and $`\mu\ge\eta m_h`$ tends to
$$
                              \boxed{1/\Lambda}.                     \tag{5}
$$
In fact prescribe finitely many windows indexed by $`j`$, each of either type, with $`|b_i-b_j|/(r_i+r_j)\to\infty`$ for $`i\ne j`$. For $`\mu\ge\eta\sum_j m_{h,j}`$ the answer is $`1/\max_j\Lambda_j`$. The upper bounds require no support restriction. All lower bounds hold even with $`|X|\le K_0\sqrt h`$ for any fixed $`K_0>4`$.

The domination in (5) is literal, not weak convergence of the embedded pieces. For instance two equal normalized atoms in (2) at distance $`d`$ have common limiting price
$$
       \frac1{1+|\sin(\pi d)/(\pi d)|},
$$
equal to one for nonzero integer $`d`$, but only $`\pi/(\pi+2)`$ for $`d=1/2`$. More generally the entire prescribed measure on a compact window can be singular, diffuse or a mixture. The theorem concerns what can be included, not a classification of all possible remainders.

### 2. The single-point and tail formulas

Let $`A(t)`$ and $`T(t)`$ be the suprema of $`\Pr\{X=t\}`$ and $`\Pr\{X\ge t\}`$ under either budget (1). The same support conventions apply. Write $`\bar\Phi`$ for the upper standard normal tail.

**Theorem 2.** For $`t=x\sqrt h\ge0`$ in (2),
$$
 \begin{split}
       A(t)&\sim r g_\rho(t),\\
       T(t)&\sim \frac{r g_\rho(t)}{1-\exp(-tr/\rho)}
                                              &&\text{if }t\to\infty,\\
       T(t)&\sim \bar\Phi(t/\sqrt\rho)          &&\text{if }x\to0 .
 \end{split}                                                          \tag{6}
$$
The last two expressions agree on their overlap. For $`t=b+r u`$ in (3), uniformly for $`u`$ in a compact subset of $`\mathbb R`$,
$$
          \boxed{A(t)\sim T(t)\sim
                  \frac{r g_\rho(t)}
                       {\operatorname{Ai}'(u)^2-u\operatorname{Ai}(u)^2}.}
                                                                         \tag{7}
$$
In particular, at $`u=0`$ the multiplier of $`r g_\rho(t)`$ is $`1/\operatorname{Ai}'(0)^2`$. In (7) one must use $`g_\rho(t)`$ at the actual location, not at the focus.

For either theorem let $`h=\log n`$ and test $`\gamma`$ against all i.i.d. samples of size $`n`$ from a common $`P`$ whose mixing law satisfies the stated mass requirement, with **no** distance budget imposed. If the required multiplier is at most $`1-\epsilon`$ times the asymptotic answer, the minimum sum of type I and worst type II errors tends to one. If it is at least $`1+\epsilon`$ times that answer, this sum tends to zero, for each fixed $`\epsilon>0`$. For (6)–(7) the requirement is on the atom or tail probability. Take only nonempty alternatives. This assertion is silent about the exact boundary.

**Analytic context.** The kernels and the approximation results used below are classical or have close precedents. For the Airy kernel and its sampling space see [Levin and Lubinsky](https://lubinsky.math.gatech.edu/Research%20papers/AiryKernel2009January.pdf). The Airy nonnegative factorization we need is precisely the nonnegative part of [Lewis, *Soft-edge extremal theory for Fourier sign uncertainty and the Cohn–Elkies bound*, v2, Theorem A.18](https://hexagonmath.org/pdf/2612.00838v2#page=47); we give details, with a direct transform argument for the support step. The exponential majorant in §7 is the classical one, see [Carneiro and Littmann, §2.1 with zero shift](https://arxiv.org/pdf/1309.1527#page=2). Our task is to show why these local extremal problems give both necessary and sufficient conditions for the statistical budgets. We use the standard Airy identities and asymptotics [DLMF §9.2](https://dlmf.nist.gov/9.2), [§9.5](https://dlmf.nist.gov/9.5) and [§9.7](https://dlmf.nist.gov/9.7).

### 3. What an observation can test

We give an explicit family of tests whose two budget costs, beyond their null means, go to zero. Let $`p_k(y)=\sqrt{k!}[w^k]\exp(yw-w^2/2)`$ be the orthonormal probabilists' Hermite polynomials and put
$$
       H_k(y)=(2\pi)^{-1/4}e^{-y^2/4}p_k(y),\qquad
       d=\lfloor N-(\log h)^2\rfloor .
$$
Let $`\mathcal H_d`$ be the span of $`a^{-1/2}H_k(y/a)`$ for $`0\le k<d`$ in $`L^2(dy)`$, with projection kernel $`K_d`$. We only use sufficiently large $`h`$.

For every $`\chi\in\mathcal H_d`$ of bounded norm and every mixing law under either budget,
$$
                 \int_{|t|\le x_3\sqrt h}\frac{|\chi(t)|^2}{g_\rho(t)}
                                 \,d\mu(t)\le \|\chi\|_2^2+o(1),       \tag{8}
$$
uniformly in the law and in such $`\chi`$. In particular no tail condition on $`\mu`$ is needed.

To prove it let $`F(t)=|\chi(t)|^2/g_\rho(t)`$ on the real line and extend to an entire function by conjugating the coefficients in the second factor. Thus $`F`$ is a polynomial times $`e^{-\alpha t^2/2}`$ with $`\alpha=a^{-2}-\rho^{-1}>0`$ and $`\alpha s^2<1`$. Use Mehler's identity
$$
 \sum_{k\ge0}q^k |p_k(z/a)|^2
       =\frac1{\sqrt{1-q^2}}
          \exp\left(\frac{q(\Re z)^2}{(1+q)a^2}
                        +\frac{q(\Im z)^2}{(1-q)a^2}\right),
                       \qquad 0<q<1.
$$
For example use $`p_k(y)=E(y+iZ)^k/\sqrt{k!}`$ with two independent copies and sum the exponential before the Gaussian integrals; absolute convergence follows from $`q<1`$. By Cauchy–Schwarz the polynomial part of $`F`$ is bounded in absolute value by a constant times $`q^{-d}`$ times this sum. At $`q=e^{-2\tau}`$ the exponent after multiplication by the Gaussian factor of $`F`$ is exactly $`Q(z)/2`$, where
$$
                Q(z)=\frac{(\Re z)^2}{1+\rho}+\frac{(\Im z)^2}{s^2}.
$$
Indeed $`\tanh\tau=\sqrt L/(1+\rho)`$. Decrease $`q`$ to $`e^{-2\tau-1/d}`$. Both quadratic coefficients decrease by at least $`c/d`$ and the outside price increases by at most $`e`$. Thus
$$
             |F(z)|\le C\exp\{2\tau d+Q(z)/2-c|z|^2/d\}.              \tag{9}
$$

Use $`f(y)=E F(y+i sZ)`$. Its Gaussian smoothing $`\mathcal T f(t)=E f(t+sZ)`$ is $`F(t)`$: the complex Gaussian increment is rotationally invariant, so average over angle first. Absolute integrability follows from the polynomial times Gaussian form with $`\alpha s^2<1`$. In particular $`E_\gamma f=\|\chi\|_2^2`$. In the integral on the vertical line with real part $`y`$, move the line to real part $`(1+\rho)y/2`$. The weight is $`\exp((z-y)^2/(2s^2))`$. The decay in (9) justifies the shift, and its imaginary quadratic apart from the $`-c|z|^2/d`$ cancels that of the weight. This gives
$$
                |f(y)|\le C\sqrt d\,\exp(2\tau d+y^2/4-c'y^2/d).
                                                                         \tag{10}
$$
Consequently $`e^{-h/2}\|f\|_{2,\gamma}`$ tends to zero faster than any inverse power of $`h`$.

Take $`A=\sqrt{2h}`$, retain $`f`$ on $`[-A,A]`$ and set $`q_h=e^h/h`$ off this interval, writing $`q_h`$ for the modified function everywhere. Then
$$
    \|q_h\|_\infty=o(e^h),\qquad e^{-h/2}\|q_h\|_{2,\gamma}=o(1),
                    \qquad E_\gamma q_h=E_\gamma f+o(1).
$$
These follow from (10), Cauchy–Schwarz and the Gaussian tail bound. Moreover,
$$
        \mathcal T q_h(t)\ge
        \begin{cases}
                  F(t),& |t|\le x_3\sqrt h,\\
                  0,& |t|>x_3\sqrt h .
        \end{cases}                                                    \tag{11}
$$
In fact write $`t\ge0`$ by reflection. In the first case the maximum on $`y\ge A`$ of $`y^2/4-(y-t)^2/(2s^2)`$ is at $`A`$, since the vertex is $`2t/(1+\rho)\le A`$. The same envelope bounds the opposite tail by reflection. Its negative quadratic curvature bounds the absolute discarded integral by $`C\sqrt d\, e^{2\tau d+A^2/4-(A-t)^2/(2s^2)}`$. The cap contributes at least $`c e^h h^{-3/2}\exp(-(A-t)^2/(2s^2))`$, by integrating on $`[A,A+h^{-1/2}]`$. For $`t>x_3\sqrt h`$ the vertex is at or beyond $`A`$; now the same bound applies to the absolute retained integral, and the cap bound still holds by the same interval (even for $`t>A`$). The buffer in $`d`$ proves (11). Finally
$$
          E_P q_h\le E_\gamma q_h+
                2\sqrt{c_*}\,e^{-h/2}\|q_h\|_{2,\gamma}
                    +c_*e^{-h}\|q_h\|_\infty
$$
for either budget, by expanding the square of the root density in the Hellinger case. This and (11) prove (8).

### 4. The two projections

We need the local kernel limits
$$
          r K_d(b+r u,b+r v)\longrightarrow K(u,v)                    \tag{12}
$$
uniformly on real compact sets, with the same $`d`$ in both windows. We include the normalizations and the approach to the edge in (2).

In unscaled coordinates the Hermite recurrence gives
$$
 \begin{split}
 \sum_{k<d}H_k(y)H_k(z)
      &=\frac{H_d(y)H'_d(z)-H'_d(y)H_d(z)}{y-z}
                                  -\tfrac12 H_d(y)H_d(z),\\
        H''_d(y)&=-(d+1/2-y^2/4)H_d(y).
 \end{split}                                                          \tag{13}
$$
The first identity follows by telescoping, using $`\sqrt d H_{d-1}=H'_d+yH_d/2`$. For $`K_d`$, divide both arguments by $`a`$ and multiply the kernel by $`1/a`$.

For (2) let $`k(y)=\sqrt{d+1/2-y^2/4}`$ on the allowed interval. At $`y_0=b/a`$, $`k_0=k(y_0)`$ satisfies $`k_0^2\gg d^{1/3}`$ in the sense of a diverging ratio, and $`k_0r/a\to\pi`$. In the coordinate $`\theta=\int_0^y k(t)\,dt`$ set $`V=k^{1/2}H_d`$. Its equation is
$$
       V_{\theta\theta}+V=
              \left(\frac{k''}{2k^3}-\frac{3(k')^2}{4k^4}\right)V .
$$
The integral in $`d\theta`$ of the absolute coefficient from zero to $`y=y_0+O(r/a)`$ is $`O(\sqrt d/k_0^3)=o(1)`$: use $`k'=-y/(4k)`$ and substitute $`y=2\sqrt{d+1/2}\sin w`$ in the resulting terms $`O(k^{-3}+y^2 k^{-5})\,dy`$. The endpoint $`k/k_0\to1`$ uniformly on this window. At zero one of $`V,V_\theta`$ vanishes by parity and the other has absolute value $`\pi^{-1/2}+o(1)`$, by Stirling applied to $`p_{2j}(0)=(-1)^j\sqrt{(2j)!}/(2^j j!)`$ and the derivative recurrence. The integral equation with sine propagator therefore gives a sine wave of this amplitude, with uniform $`o(1)`$ for both values and first derivatives in $`\theta`$. On the window, for some phase $`\omega_d`$,
$$
       k_0^{1/2}H_d(y_0+r u/a)=\pi^{-1/2}\cos(\omega_d+\pi u)+o(1)
$$
in $`C^2`$ on compacts, using $`k'/k^2=o(1)`$ and (13) for the second derivative. Substituting in (13) proves (12) including the diagonal.

For (3) one has
$$
       d^{1/12}H_d(2\sqrt d+d^{-1/6}u)\longrightarrow\operatorname{Ai}(u)
                                                                         \tag{14}
$$
locally uniformly also for complex $`u`$. Indeed extract the coefficient on the circle $`w=\sqrt d \exp(-\xi/d^{1/3})`$, $`\Re\xi=1`$, with $`|\Im\xi|\le\pi d^{1/3}`$. After Stirling the integral is $`1+o(1)`$ times $`1/(2\pi i)`$ times the upward integral of the exponential with exponent
$$
      d(2e^{-v}-\tfrac12 e^{-2v}-\tfrac32+v)
           +d^{1/3}u(e^{-v}-1)-d^{-1/3}u^2/4,\qquad v=\xi/d^{1/3}.
$$
This tends to $`\xi^3/3-u\xi`$. The real part of the first term is at most $`C-c|\Im\xi|^2`$: subtract its value at angle zero and use $`-2d e^{-\Re v}(1-e^{-\Re v})(1-\cos(\Im v))`$ as an upper bound on the change. The remaining terms have upper bound $`C(1+|\Im\xi|)`$ on compact $`u`$ sets. Dominated convergence gives the Airy integral and hence convergence with derivatives. The difference between the two centers $`2\sqrt d`$ and $`2\sqrt N`$ is $`o(N^{-1/6})`$. Equations (13) and (14) yield (12).

Let $`\mathcal H`$ be the space in $`L^2(du)`$ of bandlimited functions with frequencies in $`[-1/2,1/2]`$ under the $`e^{2\pi i t u}`$ convention for (2); for (3) it is the space of Airy transforms of $`L^2`$ functions supported in $`[0,\infty)`$, with kernel $`\operatorname{Ai}(u+t)`$. Both are reproducing-kernel Hilbert spaces with kernel $`K`$. For the second assertion, the full Airy transform is a unitary involution by the Fourier formula for $`\operatorname{Ai}`$: on the angular-frequency side reflect the argument and multiply by $`\exp(i\xi^3/3)`$. Evaluation on the restricted space is the inner product with $`\operatorname{Ai}(u+\cdot)`$ on the positive half-line. In either case finite linear combinations of kernel sections are dense by reproduction.

It follows from (8) and (12) that for any $`Q`$ given by a finite combination of these sections there is a sequence $`Q_h`$ converging uniformly to it on real compact sets such that
$$
           \int_{|t|\le x_3\sqrt h}
             \frac{|Q_h((t-b)/r)|^2}{r g_\rho(t)}\,d\mu(t)
                                \le\|Q\|_2^2+o(1).                   \tag{15}
$$
Use the same coefficients on the left of (12), taking $`\chi(t)=r^{-1/2}Q_h((t-b)/r)`$ in (8); convergence of its norm follows from (12) on the finite Gram matrix. This proves the upper bound (5): for $`\mu\ge\eta m_h`$ along any feasible sequence $`\eta_h`$, every $`Q`$ with positive restriction norm must satisfy $`(\limsup \eta_h)\int|Q|^2\,d\nu\le\|Q\|_2^2`$. Evaluation is bounded uniformly on compacts, so pass by density to $`\mathcal H`$. The squared norm of the restriction $`\mathcal H\to L^2(\nu)`$ is $`\Lambda`$ since restriction times its adjoint is the kernel operator. For several windows apply each bound separately.

### 5. Limits of all possible separating functions

The opposite inequality must rule out **any** possible separator, not just the Hermite tests. Suppose $`f`$ is real with $`\|f\|_{2,\gamma}\le C e^{h/2}`$, its entire smoothing $`F=\mathcal T f`$ is nonnegative on $`[-K_0\sqrt h,K_0\sqrt h]`$, and
$$
           \int_{|t|\le K_0\sqrt h} F(t)\,d\gamma_\rho(t)\le C.
$$
In each of the two windows form
$$
                U_h(w)=r g_\rho(b+r w)F(b+r w)                        \tag{16}
$$
using the entire Gaussian density. These families are locally bounded on the complex plane. Every subsequential locally uniform limit $`U`$ is real nonnegative on $`\mathbb R`$, integrable and satisfies
$$
     |U(w)|\le C(1+|w|)^C
       \begin{cases}
          \exp(2\pi|\Im w|),&\text{in (2)},\\
          \exp(-\tfrac43\Re w^{3/2}),&\text{in (3)}
       \end{cases}                                                     \tag{17}
$$
with the principal branch. Moreover, for separated windows with limits $`U_j`$,
$$
         \sum_j\int_{\mathbb R} U_j
              \le\liminf\int_{|t|\le K_0\sqrt h}F(t)\,d\gamma_\rho(t).
                                                                         \tag{18}
$$
The integral assertions follow by first taking fixed compact windows, then increasing their size.

Here is a direct derivation of the growth bound, related to [W, §2]. Cauchy–Schwarz in the heat kernel gives $`|F(z)|\le C e^{h/2+Q(z)/2}`$ by completing the square. Use the strip $`\zeta=v+i\theta`$, $`0\le v\le\tau`$, and put
$$
 \begin{gathered}
       z=x_1\cosh\zeta,\qquad
       \Psi=\frac1{2\tau}
                \left(\sqrt L\cosh^2\zeta-\tfrac12\sinh(2\zeta)+\zeta\right),\\
       B_h(\zeta)=\sqrt h(1-e^{-2\zeta})
                           \exp(-h\Psi)F(\sqrt h z) .
 \end{gathered}
$$
The modulus is periodic in $`\theta`$. On $`v=0`$ we have $`\Re\Psi=z^2/(2\rho)`$ and $`|1-e^{-2i\theta}|=2|\sin\theta|`$, so the integral of $`|B_h|`$ over one period is bounded by the assumed mean. On $`v=\tau`$, $`\Re\Psi=1/2+Q(z)/2`$ by $`\cosh(2\tau)=1/\rho`$; thus $`|B_h|\le C\sqrt h`$. The period mean of $`|B_h|`$ at $`v`$ is at most $`Ch^{v/(2\tau)}`$. Indeed the period mean of $`|B_h e^{-c\zeta}|`$ is convex in $`v`$ by subharmonicity and periodicity, and we take $`c=(\log h)/(2\tau)`$. The disk submean inequality at radius $`v/2`$ now gives, for $`0<v<\tau/2`$,
$$
                |B_h(\zeta)|\le C v^{-1} h^{v/\tau}.                 \tag{19}
$$

Use $`z=(b+r w)/\sqrt h`$ and the branch with $`v>0`$ for nonreal $`w`$. The exponential left after (16) is
$$
          \exp\{h\Re J(z)\},\qquad J(z)=\Psi-z^2/(2\rho),
                 \qquad J'(z)=-\sqrt{z^2-x_1^2}/a^2 ,                 \tag{20}
$$
where the square root is asymptotic to $`z`$ at infinity. Real parts are single-valued. For (2) put $`\delta=\sqrt{x_1^2-x^2}`$. We have $`h\delta^3\to\infty`$. On any fixed disk of $`w`$, $`z-x=O((h\delta)^{-1})=o(\delta^2)`$. Consequently
$$
 \begin{split}
    |1-e^{-2\zeta}|&\asymp\delta,\qquad
       v\asymp\frac{r|\Im w|}{\sqrt h\,\delta},
          \qquad v\log h=o(1),\\
                  h\Re J(z)&=2\pi|\Im w|+o(1).
 \end{split}
$$
The first line follows from $`\Im z=x_1\sinh v\sin\theta`$ and the square root at the slit. The second uses $`\Re J(x)=0`$ on either bank and the Taylor error $`O(h|z-x|^2/\delta)=o(1)`$. Equations (16) and (19) bound $`|U_h(w)|`$ by $`C\exp(2\pi|\Im w|+o(1))/|\Im w|`$ on this disk off the real axis, with $`C`$ independent of disk size for all sufficiently large $`h`$ depending on the disk.

For (3) use $`z=x_1(1+w/(2N^{2/3}))`$, so that $`\zeta=N^{-1/3}\sqrt w(1+O(|w|N^{-2/3}))`$ near the positive focus. Equations (19) and (20) give
$$
 \begin{gathered}
     h\Re J(z)=-\tfrac43\Re w^{3/2}+o(1),\qquad
               v\log h=o(1),\\
       v|1-e^{-2\zeta}|\ge c|\Im z|
                     =c\,r|\Im w|/\sqrt h .
 \end{gathered}
$$
For the inequality use $`|1-e^{-2\zeta}|=2e^{-v}|\sinh\zeta|`$. Thus again the estimate on each fixed disk is the claimed exponential times $`C/|\Im w|`$, off the real axis, up to a factor tending to one. Apply the disk submean inequality to $`|U_h|^{1/2}`$ to obtain local boundedness across the axis. For the limit use the same argument on disks of radius $`(1+|w|)^{-1/2}`$: the real exponent varies by at most a constant there, and the average of $`|\Im w|^{-1/2}`$ costs at most a polynomial. This proves (17).

**Nonnegative factorization.** Each limit has the form $`U=Q Q^\#`$ with $`Q\in\mathcal H`$, where $`Q^\#(w)=\overline{Q(\bar w)}`$. In particular $`\|Q\|_2^2=\int U`$. For completeness we prove this using the factorization underlying [Lewis, Theorem A.18] in the Airy case.

Unless $`U\equiv0`$, multiply $`U`$ in the upper half-plane by $`e^{2\pi i w}`$ in (2), or by $`\exp(\tfrac43 w^{3/2})`$ in (3), and divide by $`(w+i)^m`$ for a sufficiently large integer $`m`$. The result is bounded analytic by (17). Its upper zeros form a Blaschke sequence by Jensen's formula in the disk. The product $`B`$ of their Blaschke factors, normalized as $`(1-w/z_k)/(1-w/\bar z_k)`$ at zero, is meromorphic across the plane: on compacts the tail converges by $`\sum \Im z_k/(1+|z_k|^2)<\infty`$ and the zeros of $`U`$ have no finite accumulation. Dividing the bounded analytic function by $`B`$ preserves its supremum bound (first divide by finite subproducts and then pass to the limit). The entire function $`U/B`$ has only even zeros since the lower ones double and the real ones are even. Its entire square root $`Q`$ satisfies $`Q^\#=B Q`$, the sign being fixed by positivity on the line. Therefore $`U=Q Q^\#`$ and $`|Q|^2`$ satisfies (17) with a possibly larger polynomial: in the lower half-plane use $`|Q(\bar w)|\le|Q(w)|`$ for $`\Im w>0`$. Also $`Q\in L^2`$ on the real line.

For (2) the $`L^2`$ Fourier transform of $`Q`$ is supported in $`[-1/2,1/2]`$. To see this pair against a smooth frequency test of compact support strictly to the right of $`1/2`$; in the Fourier integral the test factor with the negative sign decays in the lower half-plane faster than the growth $`e^{\pi|\Im w|}`$ and by arbitrary powers of $`|w|`$ by integration by parts. Close there, and reflect for frequencies on the left.

For (3) we detail why the Airy transform of $`Q`$ is supported on $`[0,\infty)`$. Pair it with $`g\in C_c^\infty(-\infty,0)`$. On the upper half-plane use
$$
          D_+(w)=\operatorname{Bi}(w)-i\operatorname{Ai}(w)
                    =2e^{-i\pi/6}\operatorname{Ai}(e^{-2\pi i/3}w).
$$
On the lower half-plane use its reflected conjugate $`D_-`$. The connection formula and Airy decay expansion on the rotated sector give
$$
       |D_\pm(w+t)|\le C |w|^{-1/4}\exp(\tfrac23\Re w^{3/2})
$$
on the respective closed half-planes for large $`|w|`$, uniformly for $`t`$ in the support of $`g`$. Here $`\Re(w+t)^{3/2}\le\Re w^{3/2}`$ for $`t\le0`$ since the derivative in the real direction is $`\tfrac32\Re\sqrt{w+t}\ge0`$. The rotated arguments stay at least $`\pi/3`$ from the cut. In the integral $`\int D_\pm(w+t)g(t)\,dt`$, transfer $`(\partial_t^2-t)^m`$ to $`g`$ to gain $`w^{-m}`$, for arbitrarily large $`m`$, by the Airy equation. Multiplication by $`Q(w)`$ now leaves arbitrary polynomial decay on the appropriate half-plane. Closing each semicircle gives zero. The difference of the two integrals on the real axis gives zero pairing with the Airy transform, since $`D_- -D_+=2i\operatorname{Ai}`$. This proves the support claim and the factorization.

### 6. Embedding the measures

We prove the lower bound of Theorem 1 for chi-square, hence for both budgets. Fix $`\eta<1/\max_j\Lambda_j`$, $`\eta>0`$, and put $`m=\eta\sum_j m_{h,j}`$. It has mass tending to zero because $`r_j\to0`$ and the $`\nu_{h,j}`$ have bounded masses. Suppose the claim fails along a subsequence, on the support interval $`I_h=[-K_0\sqrt h,K_0\sqrt h]`$. The family of observed relative densities of priors dominating $`m`$ on $`I_h`$ is compact and convex in $`L^2(\gamma)`$: the residual mass is arbitrary on a compact set and the single-center kernels depend continuously on the center in that norm. Take its nearest element to one, and normalize its difference from one to have unit norm. The resulting $`f_0`$ has null mean zero and
$$
             \int \mathcal T f_0(t)\,d\mu(t)>\sqrt{c_*}\,e^{-h/2}
$$
for every such prior, by the projection inequality.

Put $`b_0=-\min_{I_h}\mathcal T f_0`$ and $`B_0=e^{h/2}b_0`$. We have $`B_0\ge-o(1)`$ since $`\int\mathcal T f_0\,d\gamma_\rho=0`$ and the integral of its absolute value off $`I_h`$ is at most $`\sqrt{\gamma_\rho(I_h^c)}`$ by conditional Jensen. Apply §5 to
$$
   f=\frac{e^{h/2}(f_0+b_0)}{1+B_0},\qquad F=\mathcal T f,\qquad
                    B=\lim\frac{B_0}{1+B_0}\in[0,1]
$$
after taking a subsequence. The norm hypothesis is immediate; the integral on $`I_h`$ tends to $`B`$ by the same tail bound. The conditional function is nonnegative there. Send the remaining mass to a minimizer so that it contributes zero. Then
$$
       \eta\sum_j\int U_{h,j}\,d\nu_{h,j}
                  >\frac{B_0+\sqrt{c_*}}{1+B_0}.                    \tag{21}
$$
Take locally uniform limits simultaneously by §5. By weak convergence on the compact intervals, the left side tends to $`\eta\sum_j\int U_j\,d\nu_j`$. Factorization and (18) bound this by $`\eta(\max_j\Lambda_j)B`$, strictly less than $`B+\sqrt{c_*}(1-B)`$ for every $`B\in[0,1]`$. This contradicts (21). Theorem 1 follows.

### 7. From one atom to the full tail

The point-mass answers in (6) and (7) follow from (5) with a unit atom in the corresponding window. Moving $`u`$ on a compact interval in (7) is handled by taking subsequences on which $`u`$ converges. We now prove the tail statements.

**Interior, $`x`$ converging to a point of $`(0,x_1)`$.** Write $`\lambda_h=tr/\rho\to\lambda\in(0,\infty)`$. In the interior window at $`b=t`$ prescribe unit atoms at $`0,1,\ldots,J`$. Their Gram matrix is the identity, so (5) gives
$$
        \liminf\frac{T(t)}{r g_\rho(t)}
                   \ \ge\ \sum_{j=0}^J e^{-\lambda j}.
                                                                         \tag{22}
$$
Let $`J\to\infty`$.

For the reverse inequality we need the entire majorant
$$
  M_\lambda(u)=\left(\frac{\sin\pi u}{\pi}\right)^2
       \left\{\sum_{j\ge0}\frac{e^{-\lambda j}}{(u-j)^2}
              -\lambda\sum_{j\ge1}e^{-\lambda j}
                         \left(\frac1{u-j}-\frac1u\right)\right\}.
$$
It satisfies
$$
       M_\lambda(u)\ge e^{-\lambda u}1_{\{u\ge0\}},\qquad
                    \int M_\lambda=\frac1{1-e^{-\lambda}}.           \tag{23}
$$
Here is a verification. For $`u<0`$ the expression in braces is
$$
          \int_0^\infty e^{w u}
                       [B(w+\lambda)-B(\lambda)]\,dw,\qquad
                              B(v)=v/(1-e^{-v}),
$$
nonnegative since $`B`$ increases. For $`u>0`$ off the integers apply $`\partial_\lambda+u`$ to the braces, obtaining $`B'(\lambda)/u\ge0`$. At $`\lambda=0+`$ the braces become $`\sum_{j\ge0}(u-j)^{-2}+1/u`$, which dominates $`\pi^2/\sin^2\pi u`$ because $`\sum_{j\ge1}(u+j)^{-2}\le1/u`$. This proves the inequality also at integers by continuity. For the integral each squared sinc term has integral one, and each difference term times the sine square is a constant times the product of two cardinal sines centered at $`0`$ and $`j`$, with zero integral. The series converges in $`L^1`$ since the extra coefficient grows at most as $`j e^{-\lambda j}`$. The same expansion gives the growth (17) for (2), using the integral representation of the sinc function. By §5, $`M_\lambda=|Q|^2`$ on the real line for a member $`Q`$ of the sine space.

For any fixed $`J`$, multiply $`Q`$ by $`1+\epsilon`$ and approximate by a finite linear combination of kernel sections in norm and thus uniformly on $`[0,J]`$. By (23), the approximant in (15) satisfies $`|Q_h(u)|^2\ge g_\rho(t+r u)/g_\rho(t)`$ throughout $`[0,J]`$ for large $`h`$, if the approximation was close enough; the limiting required lower bound $`e^{-\lambda u}`$ has positive minimum there. Thus (15), followed by removal of the approximation errors and $`\epsilon`$, gives
$$
    \limsup\frac{\Pr(t\le X\le t+Jr)}{r g_\rho(t)}
                          \le (1-e^{-\lambda})^{-1}.
$$
The part beyond $`t+Jr`$ contributes at most $`C e^{-\lambda J}`$ in this normalization in the limsup, by [W, (2)] applied at $`(t+Jr)/\sqrt h`$; $`C`$ can be taken independent of the fixed $`J`$. This proves (6) on that range.

**Near or at the focus.** Suppose $`x\to x_1`$ within (2), or $`t=b+r u`$ in (3) with $`u`$ in a compact interval. Now $`tr\to\infty`$. The same order bound [W, (2)] implies, for every fixed $`\delta>0`$,
$$
                     T(t+\delta r)=o(r g_\rho(t)).                   \tag{24}
$$
In (2), the shift in $`x`$ is $`o(x_1-x)`$ by $`h(x_1-x)^{3/2}\to\infty`$. The prefactor is comparable to $`r`$ before and after, and the exponential changes by a factor tending to zero. In (3), throughout any bounded $`u`$ range, [W, (2)] gives $`T(t)=O(r g_\rho(t))`$: the exponent correction from the outer side is $`O(h|x-x_1|^{3/2})=O(1)`$ and its variable power of $`h`$ differs from the focal one by a bounded factor after including the vanishing linear prefactor. The extra term $`-\delta tr/\rho`$ in the log density gives (24).

Take in (15) the section $`K(\cdot,u)/K(u,u)`$ with $`u=0`$ in (2), or with $`u`$ the limit of the moving coordinate in (3). Its norm squared is $`1/K(u,u)`$. On the interval from $`t`$ to $`t+\delta r`$, its squared modulus in window coordinates is at least $`1-o_\delta(1)-o_h(1)`$ by continuity, and $`g_\rho`$ is decreasing there. Use (24), first $`h\to\infty`$ and then $`\delta\downarrow0`$. This gives the same upper mass as for a single atom; the point bound gives the lower. Thus (7) and the near-focus part of (6) hold.

**Toward the center, $`x\to0`$.** The null itself gives the required lower bound; to keep compact support one may condition it on $`[-K_0\sqrt h,K_0\sqrt h]`$. Its observed chi-square is at most the chi-square of the conditioned prior relative to $`\gamma_\rho`$ by conditional Jensen, hence $`o(e^{-h})`$, and the lost probability is negligible. For bounded $`t`$, every admissible mixing law converges weakly to $`\gamma_\rho`$, by characteristic functions since the observation converges in total variation and the noise transform has no zeros. This suffices also for moving bounded thresholds.

It remains to consider $`t\to\infty`$, $`t=o(\sqrt h)`$. Put $`r_0=2\pi/(\sqrt h\,D(0))`$. For each fixed positive integer $`J`$, on any interval $`[y,y+Jr_0]`$ with $`y\ge t`$ and $`y=o(\sqrt h)`$, use (15) at $`b=y`$ and sum the squared sections centered at the integers from $`-m`$ through $`J+m`$, $`m`$ a fixed large integer. Since $`r(y)/r_0\to1`$ (writing $`r(y)`$ for (2) at $`x=y/\sqrt h`$), their sum is at least $`1-C/m-o_h(1)`$ on the interval. This uses $`\sum_{j\in\mathbb Z}K(v,j)^2=1`$ by Parseval and the elementary square tail. Each section has squared norm one. Thus
$$
        \Pr(y\le X\le y+Jr_0)
           \le r_0 g_\rho(y)\frac{J+2m+1+o_h(1)}{1-C/m-o_h(1)}.       \tag{25}
$$
This estimate is uniform over $`t\le y\le t+A/t`$ for any fixed $`A>0`$ by the sequential proof. Cover that range by consecutive intervals of length $`Jr_0`$. Their left endpoint density sums times the mesh approximate the integral to within $`O(Jr_0g_\rho(t))=o(g_\rho(t)/t)`$ by monotonicity. Beyond $`t+A/t`$ the order bound [W, (2)] gives at most $`C e^{-A/\rho}g_\rho(t)/t`$. Take $`h\to\infty`$, then $`m\to\infty`$ with $`J=m^2`$, and finally $`A\to\infty`$. The normal tail is asymptotic to $`\rho g_\rho(t)/t`$, giving (6). All ranges together prove Theorem 2.

### 8. The testing consequence

Below the indicated threshold by a fixed factor, for each $`c_*>0`$ there is eventually a prior in the alternative family with $`\mathsf H^2(P,\gamma)\le c_*/n`$, even with the stated compact support. The squared Hellinger distance of the products is at most $`c_*`$; total variation is at most its square root. Letting $`c_*\downarrow0`$ gives the lower bound one, matched by always accepting.

Above the threshold by a fixed factor, the infimum of $`n\mathsf H^2`$ over the whole alternative set tends to infinity, since each fixed $`c_*`$ is excluded eventually. For clarity this implies **uniform** distinguishability here, even with unbounded priors. Compactify the real line by its two ends, allowing mixing laws on this compactification, with point masses at the ends observed as those same points. The alternatives are weakly closed: for the right tail include the positive end, for a point use the closed singleton, and for the measure constraints use the closed cone of positive measures. For compact support keep the original support. A law with mass at infinity is a limit of admissible ordinary laws by replacing the endpoint masses with centers sufficiently far in the corresponding directions. Affinity with the null is continuous: observed Lebesgue densities converge pointwise at every finite point by continuity of the kernel, and the affinity integrand is bounded by $`C\sqrt{g_1}`$.

Let $`p_*`$ be the Lebesgue part of a maximizing observation law, and $`d_*=\int\sqrt{g_1 p_*}`$. It is positive by nonemptiness and $`p_*>0`$ everywhere since its prior has positive finite part. We have $`n(1-d_*)\to\infty`$. By convexity, the right derivative of affinity toward any ordinary alternative gives $`\int\sqrt{g_1/p_*}\,dP\le d_*`$. Indeed for mixture proportion $`u\downarrow0`$ the difference quotient under the integral is bounded below by $`-\sqrt{g_1p_*}`$, so Fatou's lemma applies. Reject if $`\prod_{i=1}^n\sqrt{p_*(Y_i)/g_1(Y_i)}\ge1`$. Markov's inequality for this product under the null and for its reciprocal under the ordinary alternatives bounds each error by $`d_*^n\to0`$.

The result separates two issues. The cost of putting a local measure into the hidden law is governed by a restriction norm. The extra cost, or extra mass, associated with the entire right tail depends on the decay of the Gaussian density over one local spacing. That decay is finite at fixed interior locations and unbounded at the focus. Neither observation determines the testing risk when the prescribed multiplier approaches its critical value at a finer scale.
