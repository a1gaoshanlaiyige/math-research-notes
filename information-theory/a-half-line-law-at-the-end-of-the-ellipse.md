# A half-line law at the end of the ellipse
## The sharp multiplier when a Gaussian tail emerges from the adjustable background

*Research draft. Proposed proof; not externally reviewed or formally verified. No claim of priority. Inputs: [T, How much of a Gaussian mixture can hide in its tail?](how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md), [U, The logarithmic power in a hidden Gaussian tail](the-logarithmic-power-in-a-hidden-gaussian-tail.md), [W, A hidden tail across the focus and the major axis](a-hidden-tail-across-the-focus-and-the-major-axis.md) and [C, When changing the entire mixing law no longer helps](when-changing-the-entire-mixing-law-no-longer-helps.md). No channel coding results enter.*

> **导读**　在椭圆长轴端，允许改动整个混合背景，比只往原背景加一个异常点究竟还能多藏多少？答案是 $`\sqrt2`$ 倍。把门槛向右挪一个固定的实际距离，这个倍数就按正态分布函数下降；挪得越来越远，优势消失。
>
> 关键在于，当异常均值恰好来到这条线时，最有利的检验只能利用一半的局部观测信息。这个“半边”不是事先对数据做的限制，而是所有隐均值都要满足的正性约束逼出来的。

### 1. The transition

Let $`0<\rho<1`$, $`s=\sqrt{1-\rho}`$, and let
$$
                Y=X+sZ,\qquad Z\sim\gamma=\mathcal N(0,1)
$$
with $`X`$ arbitrary and independent of $`Z`$. The null mixing distribution $`\gamma_\rho=\mathcal N(0,\rho)`$ yields the observed null $`\gamma`$. Let $`P`$ denote the observed law. As in [C], write $`T_j(x,h)`$ for the largest possible mass of $`X\ge t=x\sqrt h`$, in the sense of a supremum, under either budget
$$
     \chi^2(P,\gamma)=\int(dP/d\gamma-1)^2\,d\gamma\le c_*e^{-h}
       \quad\text{or}\quad
     \mathsf H^2(P,\gamma)=\int(\sqrt{dP/d\gamma}-1)^2\,d\gamma\le c_*e^{-h},
$$
respectively $`j=\chi,\mathrm H`$, with $`c_*>0`$ fixed. All logs are natural. Use the notation
$$
 \begin{gathered}
     m=\sqrt h,\quad L=1-\rho^2,\quad
     \tau=\tfrac12\operatorname{arcosh}(1/\rho),\quad M=1/(2\tau),\\
     x_1=\sqrt{2\rho M\sqrt L},\quad x_2=x_1\cosh\tau,\quad
       x_3=(1+\rho)/\sqrt2,\qquad 0<x_1<x_2<x_3<\sqrt2,\\
     \kappa=2/(1+\rho),\quad \sigma^2=s^2/(1+\rho),\quad
     R(t)=L^{-1/4}e^{t^2/(2(1+\rho))},\qquad
           D(v)=\sqrt{\Phi(\kappa v/\sigma)} .
 \end{gathered}
$$
Here $`\Phi`$ is the standard normal distribution function. Let $`p_j(t,h)`$ be the one-atom answers in [C, (1)], in particular $`p_\chi=\sqrt{c_*}e^{-h/2}/R(t)`$.

**Theorem 1.** For any fixed $`V<\infty`$, uniformly for $`v=t-x_2m\ge -V`$,
$$
      \boxed{\displaystyle
          T_j(t/m,h)=(1+o(1))\,\frac{p_j(t,h)}{D(v)}\qquad(h\to\infty).}
                                                                         \tag{1}
$$
The same holds for the largest possible mass at the point $`t`$ itself. For $`v`$ in a bounded interval the numerators for chi-square and Hellinger are respectively
$$
                 \frac{\sqrt{c_*}e^{-h/2}}{R(t)},\qquad
                 (2+o(1))\frac{\sqrt{c_*}e^{-h/2}}{R(t)} .
$$
Lower bounds can use mixing laws supported on $`[-K m,K m]\cup\{t\}`$, $`K>4`$ fixed. No support assumption is made for the upper bounds.

By [C, Theorem 1], it remains to analyze a neighborhood of the major axis endpoint whose coordinate in hidden units is $`x_2 m`$. At $`v=0`$ the factor $`D(v)^{-1}`$ is $`\sqrt2`$. This multiplier is separate from the Hellinger transition at $`x_3m`$ in [C, §7]. The two transitions are macroscopically separated for every fixed $`\rho`$.

### 2. Local coordinates and the forced half-line

For real $`f\in L^2(\gamma)`$ write, as in [U],
$$
   (\mathcal T f)(z)=\frac1{\sqrt{2\pi}s}
            \int_{\mathbb R} f(y)e^{-(y-z)^2/(2s^2)}\,dy,\qquad
           Q(z)=(\Re z)^2/(1+\rho)+(\Im z)^2/s^2 .
$$
For real $`z`$ this is the conditional mean of $`f(Y)`$ at hidden center $`z`$. Put
$$
 \begin{gathered}
     t_c=x_2m,\qquad y_c=\kappa t_c,\qquad
           \eta(y)=(2\pi\sigma^2)^{-1/4}e^{-y^2/(4\sigma^2)},\\
     g_h(y)=(2\pi)^{-1/4} f(y_c+y)e^{-(y_c+y)^2/4},\\
     A_h(u)=R(t_c)\exp\{t_cu/(1+\rho)-u^2/(2s^2)\}.
 \end{gathered}
$$
Thus $`\|\eta\|_2=1`$, $`\|g_h\|_2=\|f\|_{2,\gamma}`$, where unmarked norms are on Lebesgue measure. By completing the square,
$$
  \begin{split}
      \frac{\mathcal T f(t_c+v)}{R(t_c+v)}
                  &=\int g_h(y)\eta(y-\kappa v)\,dy\quad (v\in\mathbb R),\\
      \Xi_h(u):=\frac{\mathcal T f(t_c+u)}{A_h(u)}
                  &=\int g_h(y)\eta(y)e^{uy/s^2}\,dy\quad(u\in\mathbb C).
  \end{split}                                                         \tag{2}
$$
The second equality follows also by analytic continuation of the first since $`\kappa/(2\sigma^2)=1/s^2`$ and $`\kappa^2/(4\sigma^2)=1/L`$. The area identity [U, (4)] becomes
$$
          \|g_h\|_2^2=\frac1{\pi L}\int_{\mathbb C}
                     |\Xi_h(u)|^2 e^{-2(\Re u)^2/L}\,d{\rm area}(u).
                                                                         \tag{3}
$$
The last identity also holds for arbitrary $`g\in L^2(\mathbb R)`$ and its transform as on the right of (2), since the map $`f\mapsto g_h`$ is onto.

**Lemma 2.** Suppose $`h\to\infty`$, $`f=f_h`$ has bounded norm in $`L^2(\gamma)`$ and for fixed $`K>4`$
$$
     \mathcal T f\ge0\quad\text{on }[-Km,Km],\qquad
            \int_{-Km}^{Km}\mathcal T f\,d\gamma_\rho=O(e^{-h/2}).    \tag{4}
$$
Every weak limit $`g`$ of $`g_h`$ in $`L^2(\mathbb R)`$ vanishes on the negative half-line.

**Proof.** Fix complex $`u`$ with $`\Re u<0`$. For the strip of [W, §2] use $`z=x_2+u/m=x_1\cosh\zeta`$, so
$$
      \zeta=\tau+\frac{u}{q_0m}+O_u(1/m^2),\qquad
                     q_0=x_1\sinh\tau>0 .
$$
Apply [W, (7)] to $`F=e^{h/2}\mathcal T f`$. Its two boundary bounds [W, (4)] require only (4) here and the norm bound, by [U, (6), (8)–(9)]. The first term of [W, (7)] tends to zero since $`1-\Re\zeta/\tau=O_u(1/m)`$, and the second tends to $`\tfrac12\log(C q_0/|\Re u|)`$, with $`C`$ independent of $`u`$.

Let $`\psi`$ denote the harmonic continuation in [U, (11)]. The contact conditions and [U, (12)] give
$$
          h\psi(z)=h/2+t_c^2/(2(1+\rho))
               +\Re\{t_c u/(1+\rho)-u^2/(2s^2)\}+o(1).               \tag{5}
$$
In fact the real derivative at $`x_2`$ is $`x_2/(1+\rho)`$ and the real second derivative is $`1/(1+\rho)-2/L=-1/s^2`$ by the normal gap calculation in [U, §4]. Real symmetry gives the complex expansion by harmonicity.

Passing along a weakly convergent subsequence in (2), using (5), gives a bound on a single entire function:
$$
             \left|\int g(y)\eta(y)e^{uy/s^2}\,dy\right|
                        \le C'|\Re u|^{-1/2}\qquad(\Re u<0).          \tag{6}
$$
The constant is the same throughout this half-plane: the errors allowed to depend on $`u`$ disappeared in the limit for each fixed $`u`$.

For a smooth function $`b`$ of compact support in $`(-\infty,-d)`$ with $`d>0`$, pair $`g\eta e^{-Ry/s^2}`$ with $`b e^{Ry/s^2}`$ by Fourier inversion. The first factor is integrable and its Fourier transform is bounded by $`C'R^{-1/2}`$ by (6); the Fourier transform of the second has $`L^1`$ norm at most $`C_b(1+R^2)e^{-Rd/s^2}`$ by two integrations by parts. Letting $`R\to\infty`$ gives $`\int g\eta b=0`$, proving the claim. $`\square`$

It follows from (2) that the largest possible limiting normalized value at $`t_c+v`$ for tests of norm at most one under (4) is at most
$$
           \|\eta(\,\cdot-\kappa v)1_{[0,\infty)}\|_2=D(v).           \tag{7}
$$
We now show that this bound is sharp, with tests positive in conditional expectation even outside the compact interval.

### 3. A dense family of positive tests

Fix finitely many intervals $`0<a_j<b_j<\infty`$ and positive coefficients $`d_j`$. We build tests whose limits in (2) are
$$
       \Xi(u)=\sum_j d_j\left(\int_{a_j}^{b_j} e^{u r/q_0}\,dr\right)^2
               =\int g(y)\eta(y)e^{uy/s^2}\,dy .                     \tag{8}
$$
Such $`g`$ are nonnegative of compact support in $`(0,\infty)`$: the density $`g\eta`$ is a positive sum of triangular hats from convolving the interval indicators with themselves and rescaling the coordinate by $`s^2/q_0`$. Conversely every symmetric triangular hat supported in a compact subinterval of $`(0,\infty)`$ occurs up to a positive coefficient. Thus the $`g`$ in (8) are dense in the nonnegative cone of $`L^2(0,\infty)`$. Indeed first approximate by nonnegative continuous functions of compact support inside this half-line. Interpolate their products with $`\eta`$ linearly on a fine mesh with zero endpoints, and divide by $`\eta`$, bounded below on the chosen compact interval.

Take $`H=2N/M=h+O(1)`$ for positive integers $`N`$. Use $`F_H`$ of [U, (15)] with this $`H`$ and Chebyshev polynomials of the first kind $`T_k`$. Put
$$
 \begin{split}
      P_{j,h}(z)&=\frac1m
              \sum_{\lceil a_j m\rceil\le k\le\lfloor b_j m\rfloor}
                                 2e^{-k\tau}T_k(z/x_1),\\
      F(\sqrt H\,z)&=L^{-1/4}e^{-H/2}F_H(\sqrt H\,z)
                                           \sum_j d_j P_{j,h}(z)^2 .
 \end{split}                                                         \tag{9}
$$
This is nonnegative on the real line. As in [U, §5] a real inverse $`f(y)=E F(y+i sZ)`$ satisfies $`\mathcal T f=F`$. We claim
$$
 \begin{gathered}
                  \Xi_h\longrightarrow\Xi\quad\text{locally uniformly},
         \qquad \|f\|_{2,\gamma}\longrightarrow\|g\|_2,\\
                  0\le E_\gamma f=o(e^{-h/2}).
 \end{gathered}                                                       \tag{10}
$$

**Local limit.** The quadrature error in [U, (14)] is $`o(1)`$ on a fixed small disk around $`x_2`$ in the physical scaled coordinate $`z`$, also for analytic logarithms there taken real on the real axis. Indeed the disk stays separated from the slit, and the sum of the squared cell lengths tends to zero by [W, (15)]. Centering on each cell therefore gives the analytic error by Taylor's theorem. In particular if $`\psi_{\rm hol}`$ is analytic there with real part $`\psi`$ and real values on the real axis, then
$$
                    F_H(\sqrt H\,z)=(1+o(1))e^{H\psi_{\rm hol}(z)} .
$$
For $`z=(t_c+u)/\sqrt H`$ the expansion as in (5) gives
$$
        L^{-1/4}e^{-H/2}F_H(t_c+u)=(1+o(1))A_h(u).
$$
To check the centering, the expansion about $`x_2\sqrt H`$ replaces $`t_c`$ by $`t_c'=x_2\sqrt H`$ and $`u`$ by $`u+t_c-t_c'`$. Since $`t_c-t_c'=O(1/m)`$, the change of the log after the matching constant and linear terms is $`O((1+|u|)/m)`$ for bounded $`u`$.

With $`z=x_1\cosh\zeta`$ we have
$$
             2e^{-k\tau}T_k(z/x_1)
                        =e^{k(\zeta-\tau)}+e^{-k(\zeta+\tau)}.
$$
At the local points just considered, $`\zeta=\tau+u/(m q_0)+O_u(1/m^2)`$ uniformly on compact sets in $`u`$. The first terms give Riemann sums for (8); the second terms vanish uniformly. This proves the local assertion.

**Area norm.** For $`\zeta=v'+i\theta`$, $`v'\ge0`$, $`|\theta|\le\pi`$, we have globally $`|P_{j,h}|\le C\exp(Cm(v'-\tau)_+)`$. In a fixed narrow tube about $`v'=\tau`$ we have the stronger bound
$$
                  |P_{j,h}(z)|\le
                C\frac{\exp(Cm|v'-\tau|)}{1+m|\theta|}.               \tag{11}
$$
Indeed use the geometric sum for the first terms, whose denominator has modulus at least $`c|\theta|`$ in this tube, or sum the moduli for $`m|\theta|\le1`$. The second terms are exponentially small in $`m`$. Near the ellipse $`\mathcal C=\{x_1\cosh(\tau+i\theta)\}`$ the distance is comparable to $`|v'-\tau|`$; globally $`(v'-\tau)_+\le C\,{\rm dist}(z,\mathcal C)`$ as in [W, §7].

Using [U, (12), (16)] and (9), everywhere we have
$$
             |F(\sqrt H\,z)|e^{-H Q(z)/2}
                    \le C e^{-c H{\rm dist}(z,\mathcal C)^2}.         \tag{12}
$$
Here $`m\asymp\sqrt H`$, so the quadratic absorbs the linear growth from the sums. In the narrow tube the right side can be multiplied by $`(1+m|\theta|)^{-2}`$ using (11). In the area identity [U, (4)], take $`z=(t_c+u)/\sqrt H`$. Inside the tube the weighted squared integrand times the area element in the unscaled plane is bounded by
$$
           C e^{-c r^2}(1+|w|)^{-4}\,dr\,dw,\qquad
                          r=m(v'-\tau),\quad w=m\theta ,
$$
because the Jacobian to unscaled area is bounded in these coordinates. Also $`|u|\le C(1+|r|+|w|)`$ there. Outside the tube the whole weighted integral is exponentially small by (12). Thus the integrals in (3) are tight in $`u`$. Local convergence and (3) for the limiting $`g`$ give the norm convergence in (10).

**Null mean.** On the real line with $`v'\le\tau/2`$, the sums in (9) are exponentially small in $`m`$ since each band starts at a positive multiple of $`m`$. Apply [U, (17)] to $`F_H`$ here. Elsewhere on the real line the strict gap $`\psi(z)-z^2/(2\rho)\le -c(1+z^2)`$ absorbs the growth of the sums with an exponential saving in $`H`$, as in [W, §7]. Thus
$$
                  0\le E_\gamma f=\int F\,d\gamma_\rho
                                 \le C\sqrt H\,e^{-H/2-cm}.
$$
This finishes (10).

### 4. Upper mass bounds and capping

First we choose a test at a specified center, permitting the parameter used to make that test to differ from the budget parameter. Let $`h'\ge h`$, $`m'=\sqrt{h'}`$, and suppose
$$
            x_2\le x_2 m'/m\le x_2+\delta_0<x_3                       \tag{13}
$$
for fixed small $`\delta_0>0`$. Write $`t=x_2m'+v'`$ with $`v'`$ in a fixed bounded interval. Use (9)–(12) at parameter $`h'`$ and the corresponding inverse $`f`$. For fixed bands as in (8), uniformly in these choices,
$$
 \begin{split}
          F(t)/R(t)&=\int g(y)\eta(y-\kappa v')\,dy+o(1),\\
          F(u)&\ge(1-o(1)) F(t)
                               \qquad(t\le u\le x_3 m).
 \end{split}                                                         \tag{14}
$$
The first equality follows from (2) and (10). For the second, throughout the scaled interval the argument is uniformly to the right of $`x_1`$, so the Chebyshev sums are positive and nondecreasing. The real quadrature estimate used for (10) on any compact set strictly there gives a relative $`1+o(1)`$ factor for $`F_H`$ compared to $`e^{H\psi}`$. The function $`\psi`$ is increasing up to $`x_3+o(1)`$ by [U, §4].

Keep $`q=f`$ on $`|y|\le\sqrt{2h}`$, and put $`q=e^{h/2}/m`$ outside this interval. Then
$$
 \begin{gathered}
       \|q\|_\infty=o(e^{h/2}),\quad \|q\|_{2,\gamma}\le\|g\|_2+o(1),
                                \quad E_\gamma q=o(e^{-h/2}),\\
       \mathcal T q(u)\ge0\quad(u\in\mathbb R),\qquad
                \mathcal T q(u)\ge (1-o(1)) F(t)\quad(u\ge t).
 \end{gathered}                                                       \tag{15}
$$
Here the norm and mean estimates in $`L^2`$ and $`L^1`$ follow from (10), Cauchy–Schwarz and the Gaussian tail $`O(e^{-h}/m)`$. For the other estimates use the cap argument of [U, §6] with (12). Explicitly, shifting the imaginary integral to real part $`(1+\rho)y/2`$ gives
$$
      |f(y)|\le C m\exp\{y^2/4-
                  c(h+y^2)1_{\{|y|\ge y_0m\}}\}
$$
for any fixed $`y_0`$ strictly between $`\kappa(x_2+\delta_0)`$ and $`\sqrt2`$. This is because $`H=h'+O(1)`$ in (12), so the maximal real part of $`\sqrt H\,\mathcal C`$ is at most $`(x_2+\delta_0)m+O(1/m)`$. This gives the stated supremum. At $`|u|\le x_3m`$ the conditional absolute integral over the discarded region is negligible relative to the conditional cap contribution, and at $`|u|>x_3m`$ the same holds over the retained region. Indeed the maximum of $`y^2/4-(y-u)^2/(2s^2)`$ in the respective region occurs at the nearer endpoint $`\pm\sqrt{2h}`$, and the strict gap near each endpoint or the quadratic drop elsewhere absorbs any polynomial, exactly as in [U, (19)–(20)]. Therefore $`\mathcal T q\ge F`$ in the former case; in the latter it is at least
$$
              \frac{e^{h/2}}{2m}\Pr(|u+sZ|>\sqrt{2h}).
$$
For $`u>x_3 m`$ the exponent in this last bound divided by $`h`$ is at least $`1/2-(\sqrt2-x_3)^2/(2s^2)-o(1)=x_3^2/(2(1+\rho))-o(1)`$, strictly larger than that of $`R(t)`$ by (13). Together with (14) this proves (15).

Under the chi-square or Hellinger assumption respectively, (15) gives
$$
                E_P q\le e^{-h/2}
                       \left(c_j\sqrt{c_*}\,\|g\|_2+o(1)\right),
                     \qquad c_\chi=1,\quad c_{\rm H}=2 .              \tag{16}
$$
For chi-square use Cauchy–Schwarz. For Hellinger expand the density as the square of its square root, using the first line of (15) to bound the remaining quadratic term by $`o(e^{-h/2})`$.

Take any sequence with $`v'\to v_0\in\mathbb R`$. Divide (16) by the lower bound in (15) using (14), then optimize over nonzero $`g`$ from (8). The resulting least ratio is exactly $`1/D(v_0)`$ by density and (7). Thus
$$
       \limsup R(t)e^{h/2} T_j(t/m,h)
                    \le c_j\sqrt{c_*}/D(v_0) .                      \tag{17}
$$
This argument fixes the bands before sending $`h`$ to infinity. It does not assume simultaneous control over arbitrary test degrees.

### 5. A closest observed density and its local shape

We prove more than needed for the lower mass bound. Fix $`K>4`$, $`a>0`$, and take any sequence $`v_h\to v\in\mathbb R`$. Put
$$
           t=t_c+v_h,\qquad p=a e^{-h/2}/R(t).
$$
Over priors supported on $`[-Km,Km]`$ with at least mass $`p`$ at $`t`$, let $`P_h^*`$ be a minimizer of the chi-square cost. It exists: the set of priors is weakly compact, and the observed density relative to $`\gamma`$ is continuous in $`L^2(\gamma)`$ under this convergence on a fixed compact interval, by continuity of the kernel inner product [C, §4]. The interval here is fixed for each optimization. Write
$$
    \ell_h=\|dP_h^*/d\gamma-1\|_{2,\gamma},\qquad
    f_h=(dP_h^*/d\gamma-1)/\ell_h .
$$
The minimum is positive, for instance by uniqueness of Gaussian deconvolution via characteristic functions. It is $`O(e^{-h/2})`$ by the ordinary atom construction with truncated background in [C, §2].

**Theorem 3.** For these minimizers,
$$
 \begin{gathered}
      e^{h/2}\ell_h\longrightarrow aD(v),\qquad
            \mathsf H^2(P_h^*,\gamma)\sim \ell_h^2/4,\\
      g_h\longrightarrow
         \frac{\eta(\,\cdot-\kappa v)1_{[0,\infty)}}{D(v)}
                             \quad\text{strongly in }L^2(\mathbb R),
 \end{gathered}                                                       \tag{18}
$$
where $`g_h`$ is built from $`f_h`$ as in §2.

**Proof.** From (9)–(10), the test $`f`$ of §3 has $`\int f\,dP_h^*\ge p F(t)`$ by conditional positivity. Subtract the null mean and use Cauchy–Schwarz:
$$
           \ell_h\|f\|_{2,\gamma}\ge p F(t)-o(e^{-h/2}).
$$
As in (14), then optimizing by density, this gives $`\liminf e^{h/2}\ell_h\ge a D(v)`$.

Conversely $`f_h`$ has zero null mean and norm one. Set
$$
             b_h=-\min_{|u|\le Km}\mathcal T f_h(u).
$$
Taking a derivative along the segment to the prior with mass $`p`$ at $`t`$ and the remaining mass at a minimizing center gives
$$
                   \ell_h\le p\,\mathcal T f_h(t)-(1-p)b_h .          \tag{19}
$$
Indeed the scalar product of $`f_h`$ with the difference of any feasible observed density and one must be at least its value $`\ell_h`$ at the minimizer. By (2), $`|\mathcal T f_h(t)|\le R(t)`$, so $`b_h\le C e^{-h/2}`$. In the other direction $`b_h\ge-o(e^{-h/2})`$ by integrating $`\mathcal T f_h`$ against $`\gamma_\rho`$: the integral over the whole line is zero, while its tail on $`|u|>Km`$ is bounded absolutely by $`\sqrt{\Pr_{\gamma_\rho}(|X|>Km)}`$ by conditional Jensen. These observations also verify (4) for the shifted test $`f_h+b_h`$, with bounded norm. The $`L^2`$ distance to $`f_h`$ tends to zero.

Along a weakly convergent subsequence of $`g_h`$, call the limit $`g_*`$. It has norm at most one and is supported on $`[0,\infty)`$ by Lemma 2. By (19) and (2),
$$
  \limsup e^{h/2}\ell_h\le a\int g_*(y)\eta(y-\kappa v)\,dy
                                      \le a D(v)
$$
on that subsequence, using continuity of translations in the square norm. Equality is forced throughout by the lower bound. Equality in Cauchy–Schwarz gives the unique unit vector displayed in (18), and the convergence is strong because the original norms are one. Weak subsequence compactness now gives the asserted convergence for the full sequence.

Finally rationalize the difference of the square roots:
$$
     \frac{\mathsf H^2(P_h^*,\gamma)}{\ell_h^2}
          =\int_{\mathbb R}
                \frac{g_h(y)^2}
                   {(1+\sqrt{1+\ell_h f_h(y_c+y)})^2}\,dy .
$$
The density $`g_h^2`$ converges in $`L^1`$. On each fixed bounded interval in $`y`$ the product
$$
        \ell_h f_h(y_c+y)
                 =(2\pi)^{1/4}\ell_h e^{(y_c+y)^2/4}g_h(y)
$$
tends to zero in $`L^2`$, since $`y_c/m=\kappa x_2<\sqrt2`$. Thus the factor multiplying $`g_h^2`$ tends to $`1/4`$ in measure there and is between zero and one everywhere. Tightness and $`L^1`$ convergence of the weights give the required limit. $`\square`$

This proves the lower bounds in (1) whenever $`v_h\to v`$ is finite. Use any $`a<c_j\sqrt{c_*}/D(v)`$ and then let it increase to this value. The upper bounds on such sequences are (17) with $`h'=h`$. The formula for the Hellinger numerator follows from [C, (19)] when separated from $`x_2`$; to include the present neighborhood, note that its proof for $`p_{\rm H}`$ itself uses only [C, (3)–(4)] and $`t>\rho\sqrt2\,m`$ by a fixed multiple of $`m`$. Explicitly if $`t/m`$ is near $`x_2`$, the squared kernel in [C, (3)] has mean a fixed multiple of $`m`$ below the cutoff $`A=\sqrt{2h-\log h}`$. At $`A`$ the product $`p_{\rm H} k_t(A)`$ is exponentially small, as in [C, (19)], hence so it is throughout $`y\le A`$; the linear bound on the omitted tail is negligible. Thus $`p_{\rm H}=(2+o(1))p_\chi`$ uniformly there, including the part just to the left of $`x_2`$. For use of [C, (4)] slightly to the left, its proof is identical because $`t>\rho A`$ still holds.

### 6. Uniformity to the right

For $`v_h\to+\infty`$ with $`x_2\le t/m\le x_2+\delta_0`$, fix any $`v_0>0`$. Take $`m'=(t-v_0)/x_2`$ and $`h'=(m')^2`$. Eventually (13) holds and $`v'=v_0`$ exactly. Equation (17), followed by $`v_0\to+\infty`$, gives the ordinary single-atom upper bound to relative error tending to zero, since $`D(v_0)\to1`$ and $`p_{\rm H}\sim2p_\chi`$ uniformly here by the same argument. The lower bound is [C, §2]. For $`t/m\ge x_2+\delta_0`$ use [C, Theorem 1] directly. This proves (1) by the subsequence criterion, since every sequence with $`v_h\ge-V`$ has a subsequence with finite limit or tending to positive infinity.

The multiplier in (1) is thus a projection norm, not a choice of where to truncate the observation. The test constraint (4) itself creates the half-line in the limit. This proof does not identify an exact multiplier for sequences with $`t-x_2m\to-\infty`$.
