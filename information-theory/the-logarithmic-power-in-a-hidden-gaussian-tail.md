# The logarithmic power in a hidden Gaussian tail
## A two-sided bound through the open ellipse regime

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim. The statistical setup and scalar ellipse are those of [T, How much of a Gaussian mixture can hide in its tail?](how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md). No coding result is needed.*

> **导读**　在允许整个混合背景重新分配的高斯检验中，原来的答案是一个指数。可是在样本数恰好处于临界指数上时，究竟还能藏多少异常均值？这里把问题算到了常数因子以内。答案里有一个随位置连续变化的对数幂。
>
> 椭圆的内边和外边发出不同的信号。内边给出实轴上的正性积分，外边给出整个复平面上的平方范数。两者在目标点各占多少权重，决定了最后的幂次。反向构造只在焦段布置有限个零点，不再给整个平面布点。

### 1. Answer

Fix $`0<\rho<1`$, $`s=\sqrt{1-\rho}`$, and observe
$$
           Y=X+sZ,\qquad Z\sim\gamma=\mathcal N(0,1)
$$
with independent noise and arbitrary mixing law for $`X`$. The null mixing law is $`\gamma_\rho=\mathcal N(0,\rho)`$; under the null the observed law $`P`$ equals $`\gamma`$. Use either distance budget
$$
  \chi^2(P,\gamma)=\int(dP/d\gamma-1)^2\,d\gamma\le c_*e^{-h},
    \qquad\text{or}\qquad
  \mathsf H^2(P,\gamma)=\int(\sqrt{dP/d\gamma}-1)^2\,d\gamma\le c_*e^{-h}
$$
for a fixed $`c_*>0`$. Write $`T_\chi(x,h)`$ and $`T_{\rm H}(x,h)`$ for the respective suprema of $`\Pr(X\ge x\sqrt h)`$ over the mixing laws. Logs are natural.

Use the constants of [T]:
$$
 \begin{gathered}
  L=1-\rho^2,\qquad \tau=\tfrac12\operatorname{arcosh}(1/\rho),
       \qquad M=1/(2\tau),\\
  a^2=\frac{2\rho M}{\sqrt L},\qquad
   x_1=\sqrt L\,a,\quad x_2=x_1\cosh\tau,\quad
                         x_3=(1+\rho)/\sqrt2 .
 \end{gathered}                                                       \tag{1}
$$
Thus $`0<x_1<x_2<x_3<\sqrt2`$. Throughout the open interval $`x_1<x<x_2`$ set
$$
 \begin{split}
     I(x)&=\frac{x^2}{2\rho}-
          \frac{x\sqrt{x^2-x_1^2}-x_1^2\operatorname{arcosh}(x/x_1)}
                                                    {2\rho\sqrt L},\\
     \lambda(x)&=\frac{\operatorname{arcosh}(x/x_1)}{2\tau}
              =I(x)-\tfrac12 x I'(x),\qquad
     \beta(x)=\frac{1-\lambda(x)}2 .
 \end{split}                                                          \tag{2}
$$

**Theorem.** Uniformly on compact subintervals of $`x_1<x<x_2`$,
$$
   \boxed{\displaystyle
      T_\chi(x,h)\asymp T_{\rm H}(x,h)
              \asymp h^{\beta(x)}e^{-hI(x)}
                              \qquad(h\to\infty).}                   \tag{3}
$$
The upper mass bound allows unbounded support. The lower mass bound can use an atom at $`x\sqrt h`$ and support $`|X|\le K\sqrt h`$ for any fixed $`K>4`$. The constants may depend on the compact interval, $`\rho,c_*`$, and on $`K`$ for the lower bound. We do not identify the constant multiplier or give endpoint asymptotics.

Thus, with $`h=\log N`$, the factor supplementing the critical power $`N^{-I(x)}`$ is a power of $`\log N`$ between $`1/4`$ and $`1/2`$, varying with the location. For instance $`\rho=1/4`$, $`x=3/5`$ gives $`I(x)\simeq0.60968459`$ and $`\beta(x)\simeq0.33573563`$. A testing consequence is given in §7.

### 2. The two norms of a smoothed test

For real $`f\in L^2(\gamma)`$ let
$$
          (\mathcal T f)(z)=\frac1{\sqrt{2\pi}s}
               \int_{\mathbb R}f(y)e^{-(y-z)^2/(2s^2)}\,dy .
$$
This is entire by the complex Gaussian kernel estimate [T, (6)]. The real values are conditional expectations at given hidden centers. Write
$$
              Q(z)=\frac{(\Re z)^2}{1+\rho}+\frac{(\Im z)^2}{1-\rho}.
$$
We will use the exact area identity
$$
       \int_{\mathbb C}|\mathcal T f(z)|^2 e^{-Q(z)}
                            \frac{d{\rm area}(z)}{\pi\sqrt L}
                                      =\|f\|_{2,\gamma}^2 .           \tag{4}
$$
Here is a proof. A complex Gaussian $`Z_c`$ with the displayed area density satisfies $`E Z_c^2=\rho`$, $`E|Z_c|^2=1`$. For real $`u`$,
$`\mathcal T(e^{uy-u^2/2})(z)=e^{uz-\rho u^2/2}`$.
The inner product of two such smoothed exponentials for parameters $`u,v`$ equals $`e^{uv}`$ under $`Z_c`$, just as for the two original exponentials under $`\gamma`$. Their real linear span is dense: orthogonality gives a vanishing Gaussian-weighted Laplace transform and thus a vanishing Fourier transform by analyticity. Pass to the closure in the area norm and identify the limit by pointwise convergence from the kernel bound. This proves (4).

Let
$$
       w(\zeta)=a\cosh\zeta,\qquad z(\zeta)=\sqrt L\,w(\zeta).
$$
On $`0<\Re\zeta<\tau`$ the map $`z`$ runs through the ellipse with its focal segment removed, with period $`2\pi i`$. Write $`\Psi`$ for [T, (10)]. We use the following boundary data and real values from [T, §2]:
$$
 \begin{gathered}
        \Psi(z(i\theta))=z(i\theta)^2/(2\rho),\qquad
        \Psi(z(\tau+i\theta))=\tfrac12+\tfrac12 Q(z(\tau+i\theta)),\\
        \Psi(x)=I(x)\quad(x_1<x<x_2).
 \end{gathered}                                                       \tag{5}
$$
The function $`\Psi\circ z`$ is harmonic inside the strip, continuous up to its boundary.

For $`F=\mathcal T f`$ a trace estimate on the outer ellipse follows from (4):
$$
   \int_0^{2\pi}
        |F(\sqrt h\,z(\tau+i\theta))|^2
                       e^{-hQ(z(\tau+i\theta))}\,d\theta
                   \le C h^{-1/2}\|f\|_{2,\gamma}^2\qquad(h\ge1).     \tag{6}
$$
Indeed at every point $`z_0`$ of the plane the quantity $`|F(z_0)|^2e^{-Q(z_0)}`$ is bounded by a constant times the integral of $`|F|^2e^{-Q}`$ over the unit disk centered there. To check it, remove the linear part of the weight by multiplying $`F(z_0+u)`$ by
$`\exp(-Q(z_0)/2-\ell(u))`$, where $`\ell`$ is complex linear and
$`Q(z_0+u)=Q(z_0)+2\Re\ell(u)+Q(u)`$. Apply the disk mean inequality and use boundedness of $`Q(u)`$ on that disk. Integrating this estimate over the scaled ellipse gives (6), since each point belongs to these disks for a set of angles of length $`O(h^{-1/2})`$. The latter fact follows by applying the fixed invertible real linear map taking the unscaled ellipse to the unit circle.

### 3. Existence: average the separator on each boundary

We prove the lower bound in (3) for chi-square, which also gives it for Hellinger distance. Take the compact prior interval $`[-K\sqrt h,K\sqrt h]`$ and prescribe an atom of mass at least
$$
                      p=c_1 h^{\beta(x)}e^{-h I(x)}                   \tag{7}
$$
at $`x\sqrt h`$, with $`c_1>0`$ to be chosen. Suppose the resulting convex family of observed densities relative to $`\gamma`$ is disjoint from the closed $`L^2(\gamma)`$ ball about one of radius $`\sqrt{c_*}e^{-h/2}`$. The argument in [T, §3] up to (12) uses no particular value of $`p`$. It yields a real $`f`$ such that, with $`F=\mathcal T f`$,
$$
 \begin{gathered}
       \|f\|_{2,\gamma}\le C e^{h/2},\qquad
       F\ge0\text{ on }[-K\sqrt h,K\sqrt h],\\
       \int_{|t|\le K\sqrt h} F(t)\,d\gamma_\rho(t)\le2,
                   \qquad p F(x\sqrt h)\ge c_2>0 .                   \tag{8}
 \end{gathered}
$$
For clarity, take a unit separator of the closed convex set (compact by kernel continuity), subtract the minimum of its smoothing on the interval, and divide by the larger of its new null mean and $`e^{-h/2}`$. Before division the norm is at most two plus the absolute value of that new mean. The possible negative contribution from centers outside the interval is at most this norm times $`O(e^{-K^2h/(4\rho)})`$ by conditional Jensen. Thus the mean before division is at least $`-e^{-3h}`$ eventually. This proves (8) with constants independent of $`p`$.

On the strip consider the periodic subharmonic function
$$
        V(\zeta)=\log|F(\sqrt h\,z(\zeta))|-h\Psi(z(\zeta)).
$$
The two boundary controls (5), (6), (8) become
$$
 \begin{split}
   \int_0^{2\pi} e^{V(i\theta)}|\sin\theta|\,d\theta&\le C h^{-1/2},\\
   \int_0^{2\pi} e^{2V(\tau+i\theta)}\,d\theta&\le C h^{-1/2}.
 \end{split}                                                          \tag{9}
$$
The first line is just the real integral in (8) restricted to the focal segment under the substitution $`t=\sqrt h\,x_1\cos\theta`$; it uses positivity. The second line uses the squared norm in (8).

Take $`v=\operatorname{arcosh}(x/x_1)`$, bounded away from zero and $`\tau`$ on the chosen compact interval. The harmonic measures at $`v`$ of the two sides, with the angle taken modulo $`2\pi`$, have masses $`1-v/\tau`$ and $`v/\tau`$. Their densities normalized to probability are bounded uniformly in $`v`$ here. One way to see this directly is to solve the periodic strip Dirichlet problem first for trigonometric polynomials. The left density with respect to $`d\theta/(2\pi)`$, before normalizing, is
$$
          1-v/\tau+2\sum_{k\ge1}\frac{\sinh(k(\tau-v))}{\sinh(k\tau)}
                                                      \cos(k\theta),
$$
and the right density uses $`\tau-v`$ in place of $`v`$. The series converge absolutely at these points; positivity follows from the maximum principle for nonnegative boundary data, and uniform trigonometric approximation extends the identity to continuous data. For the subharmonic inequality with zeros one may use $`\max(V,-M')`$ and pass to the limit.

Under the normalized left density Jensen's inequality gives an upper bound on the mean of $`V`$ by taking the log of the mean of $`e^V|\sin\theta|`$ and adding the mean of $`-\log|\sin\theta|`$. This last mean is bounded. On the right apply Jensen with exponent two. By (9) these upper bounds are respectively $`-\tfrac12\log h+O(1)`$ and $`-\tfrac14\log h+O(1)`$. We conclude
$$
       V(v)\le
           -\left(\tfrac12-\frac{v}{4\tau}\right)\log h+O(1)
                                   =-\beta(x)\log h+O(1).            \tag{10}
$$
Thus $`F(\sqrt h\,x)\le C h^{-\beta(x)}e^{hI(x)}`$, contradicting (7)–(8) if $`c_1`$ is sufficiently small. This proves the asserted existence uniformly.

### 4. Continue the potential beyond its ellipse

For the opposite inequality the area outside the ellipse should not be saturated: it would give too large an area norm. Instead continue the **inner** potential of [T, (8)] harmonically through the ellipse, on the whole plane slit along the focal segment. In physical center coordinates call this continuation $`\psi`$. Thus for $`w=z/\sqrt L`$, $`R(w)=\sqrt{w^2-a^2}`$ asymptotic to $`w`$ at infinity,
$$
 \psi(z)=\frac{L}{2\rho}\Re(w^2)
        -\frac{\sqrt L}{2\rho}
          \left(\Re(wR(w))-a^2\log\left|\frac{w+R(w)}a\right|\right)
                                                                         \tag{11}
$$
with continuous values on the segment. Write $`\mathcal C`$ for the outer ellipse curve $`z(\tau+i\theta)`$. We need the bounds
$$
 \begin{split}
       \psi(t)&\le t^2/(2\rho) \qquad(t\in\mathbb R),\\
       \tfrac12+Q(z)/2-\psi(z)&\ge c_3\,{\rm dist}(z,\mathcal C)^2 .
 \end{split}                                                         \tag{12}
$$
The first follows because on the real line the bracket in (11) vanishes on the slit and increases with $`|w|`$ beyond it. For the second use [T, §2]. The difference vanishes along $`\mathcal C`$, with zero gradient, and is strictly positive inside. In the parametrization $`w=a\cosh(v+i\theta)`$ its derivative in $`v`$ is
$$
 a^2\big[(\cosh v-\cosh(2\tau-v))\sinh v\cos^2\theta
     +(\sinh v-\sinh(2\tau-v))\cosh v\sin^2\theta\big],
$$
strictly positive for $`v>\tau`$, so the difference increases there. Near $`\mathcal C`$ the second normal derivative of the difference on the curve is $`2/L`$, since $`\psi`$ is harmonic there and the second tangential derivative vanishes. This gives a uniform quadratic bound near the curve. At infinity the strictly positive quadratic bound follows from (11): adding $`\rho\Re(w^2)/2`$ to $`\psi`$ leaves the quadratic term $`\kappa\Re(w^2)/2`$, with
$$
                       \kappa=(1-\sqrt L)/\rho<1,
$$
whereas the same addition to $`1/2+Q/2`$ gives $`1/2+|w|^2/2`$. Compactness supplies the rest of (12).

We record two more facts. First, $`\psi(x)=I(x)`$ in the open interval of this theorem and $`\psi(t)`$ is increasing for $`x_1<t<\sqrt2`$. The derivative is
$$
                \psi'(t)=\frac1\rho
                         \left(t-\frac{\sqrt{t^2-x_1^2}}{\sqrt L}\right).
$$
Its zero is at $`x_1/\rho>\sqrt2`$, since $`(x_1/\rho)^2=2\sinh(2\tau)/(2\tau)>2`$.

Second, for a real constant $`c_4`$ there is an integral representation
$$
 \begin{split}
   \psi(z)&=c_4-\alpha\Re(z^2)/2+\int_{-a}^a\log|z/\sqrt L-t|\,d\nu(t),\\
   \alpha&=(\rho-\kappa)/L>0,\qquad
   d\nu(t)=\frac{\sqrt L}{\pi\rho}\sqrt{a^2-t^2}\,dt .
 \end{split}                                                          \tag{13}
$$
The mass of $`\nu`$ is $`M`$. Indeed the slit charge is [T, (9)] and there is no other charge for the continued function. Equivalently compute the jump of the normal derivative across the slit as there. After subtracting the displayed quadratic and log potential the difference is harmonic on the plane and bounded at infinity by expansion of (11), hence constant.

### 5. A test with the right two norm costs

Partition the focal interval $`[-a,a]`$ into $`N`$ intervals $`J_i`$ of equal $`\nu`$ mass, and let $`t_i`$ be the conditional mean of the coordinate in $`J_i`$. Uniformly for $`w\in\mathbb C`$,
$$
     \sum_{i=1}^N \log|w-t_i|
                    -\frac NM\int\log|w-t|\,d\nu(t)\le C .           \tag{14}
$$
The absolute difference is bounded by a constant on any fixed compact set disjoint from the focal segment.

To prove this, write $`d_i=|J_i|`$ and $`r_i=\min(i,N+1-i)`$. Integrating the square-root density from the nearer endpoint, then using its size on each cell, gives
$$
                  d_i\asymp N^{-2/3} r_i^{-1/3}.
$$
More explicitly on the left half the density is comparable to $`\sqrt{t+a}`$, so the $`i`$th right endpoint is at distance comparable to $`(i/N)^{2/3}`$ from $`-a`$. For $`i\ge2`$ compare the density throughout the cell, with the first cell, any central crossing and the reflected half handled by the same integral or symmetry. The normalized conditional density on $`J_i`$ is at most $`2/d_i`$ by concavity. On a cell at positive distance from $`w`$ Taylor's theorem and centering at the conditional mean bound the absolute quadrature error there by $`C d_i^2/{\rm dist}(w,J_i)^2`$.

Let $`J_k`$ contain the projection of $`\Re w`$ onto the full interval. For $`j=|k-i|\ge2`$, summing the widths of the intervening cells gives
$$
     {\rm dist}(w,J_i)\ge c (j-1)N^{-2/3}(r_i+j)^{-1/3}
                                              \ge c' d_i\,j^{2/3}.
$$
The resulting errors sum as $`\sum_{j\ge2}O(j^{-4/3})`$. On the at most three remaining cells use the Taylor estimate when distance is at least $`d_i`$; otherwise the conditional average of the log is at least $`\log d_i-O(1)`$ by the normalized density bound, while the log at the centroid is at most $`\log(2d_i)`$. This proves (14). Away from the slit the absolute bound follows by summing the Taylor estimates using $`\sum_i d_i^2\le4a^2`$.

Choose $`N`$ so that
$$
               H=2N/M=h+\tfrac12\log h+O(1).
$$
Define a real entire function
$$
             F_H(\sqrt H\,z)=
                  e^{H(c_4-\alpha z^2/2)}
                     \prod_{i=1}^N(z/\sqrt L-t_i)^2 .                \tag{15}
$$
It is nonnegative at every real argument. Equations (13)–(14) give
$$
   |F_H(\sqrt H\,z)|\le C e^{H\psi(z)}\quad\text{everywhere},
 \qquad
   |F_H(\sqrt H\,z)|\asymp e^{H\psi(z)}
                          \quad\text{on compacts off the slit}.       \tag{16}
$$
As in [T, (19)–(20)], let $`f_H(y)=E F_H(y+i s Z)`$ with real standard normal $`Z`$. This is real, belongs to $`L^2(\gamma)`$ and satisfies $`\mathcal T f_H=F_H`$. Indeed $`\alpha s^2=(\rho-\kappa)/(1+\rho)<1`$, and (15) is a polynomial times a Gaussian in its unscaled argument. Taking absolute values in the imaginary shift therefore gives a polynomial bound in $`|y|`$ times $`e^{-\alpha y^2/2}`$ for fixed $`H`$. One more independent real shift gives the identity by rotation invariance and the circle mean value property, with absolute integrability from the same strict inequality.

From (4), (12), (16) we obtain
$$
 \begin{split}
     0\le E_\gamma f_H
                  &=\int F_H\,d\gamma_\rho\le C\sqrt H,\\
     \|f_H\|_{2,\gamma}^2
                  &\le C H e^H
                        \int_{\mathbb C} e^{-2c_3H{\rm dist}(z,\mathcal C)^2}
                                     \,d{\rm area}(z)
                       \le C\sqrt H\, e^H .
 \end{split}                                                          \tag{17}
$$
In the first integral use the real bound of (12) on a fixed scaled interval and the strict quadratic improvement at infinity from (13). For the second, a neighborhood of radius $`d'\le1`$ of the fixed smooth ellipse has area $`O(d')`$, and outside a large disk the distance is at least a fixed multiple of $`|z|`$. The two costs balance:
$$
                       e^{-h/2}\|f_H\|_{2,\gamma}\le C\sqrt h .        \tag{18}
$$

### 6. A cap with no power loss

We prove the upper mass bound for Hellinger distance, hence for chi-square as well. The conditional test is already nonnegative but the real test $`f_H`$ can be large and signed. Keep it on $`|y|\le\sqrt{2h}`$, and put $`q_h(y)=e^h`$ on the two discarded tails.

We verify the cap explicitly. Take any fixed $`y_0`$ with
$$
                         2x_2/(1+\rho)<y_0<\sqrt2 .
$$
For real $`y'`$ the imaginary-shift integral can be moved to the line of real part $`\sqrt h\,b`$ with $`b=(1+\rho)y'/2`$ as in [T, §5], giving
$$
        f_H(\sqrt h\,y')=\frac{\sqrt h}{\sqrt{2\pi}s}
            \int_{\mathbb R} F_H(\sqrt h(b+it))
                       \exp\{h(b+it-y')^2/(2s^2)\}\,dt .
$$
The shift is valid by (15) and $`\alpha s^2<1`$. By (12) and (16) the absolute integral after removing the prefactor is bounded by
$$
          C e^{H/2+h(y')^2/4}
              \int_{\mathbb R} e^{-c_3h{\rm dist}
                      (b+it,\sqrt{H/h}\,\mathcal C)^2}\,dt .
$$
Here the imaginary Gaussian cancels the imaginary quadratic part of $`Q/2`$, and the real part is minimized by $`b`$. The integral on the right is uniformly bounded. For $`|y'|\ge y_0`$ the vertical line is separated from the scaled ellipse by a fixed gap eventually, because its maximal real coordinate is $`\sqrt{H/h}\,x_2`$. The squared distance is then at least $`c_5(1+(y')^2+t^2)`$, using also bounded diameter of the ellipse. Thus
$$
     |f_H(\sqrt h\,y')|
            \le C\sqrt h\,\exp\{H/2+h(y')^2/4
                      -c_6 h(1+(y')^2)1_{\{|y'|\ge y_0\}}\}.          \tag{19}
$$
In particular $`\|q_h\|_\infty\le C e^h`$. The strict gap near the cutoff is why no polynomial enlargement of the cap is required.

Write $`D_h(t)=\Pr(|t\sqrt h+sZ|>\sqrt{2h})`$. For $`|t|\le x_3`$ the conditional absolute integral of $`f_H`$ over the discarded tails is at most $`\tfrac12 e^h D_h(t)`$. For $`|t|\ge x_3`$ the same holds over the retained interval. To see both bounds, consider
$$
                    \tfrac12+(y')^2/4-(y'-t)^2/(2s^2).
$$
Its unconstrained maximizer is $`2t/(1+\rho)`$. On the relevant region the constrained maximum is at the nearer cutoff, with value $`1-(\sqrt2-|t|)^2/(2s^2)`$. Near either cutoff (19) supplies an additional decrease by a fixed positive constant in the exponent divided by $`h`$. Where $`|y'|<y_0`$ in the retained case, strict concavity gives such a decrease directly by the fixed distance to the maximizing endpoint. More explicitly the quadratic drops by at least a fixed multiple of the squared distance to the maximizing endpoint on each relevant interval, so one can reserve half this drop for integration. The resulting bound is at most
$$
              h^{O(1)}e^{h(1-(\sqrt2-|t|)^2/(2s^2)-c_7)} .
$$
This is negligible relative to $`e^hD_h(t)`$ since
$`D_h(t)\ge c_8 h^{-1/2}\exp(-h(\sqrt2-|t|)_+^2/(2s^2))`$
by integrating just beyond the cutoff or using probability at least half.

We conclude as in [T, (24)] that
$$
  (\mathcal T q_h)(t\sqrt h)\ge
     \begin{cases}
          F_H(t\sqrt h),&|t|\le x_3,\\
          \tfrac12 e^h D_h(t),&|t|>x_3 .
     \end{cases}                                                      \tag{20}
$$
In particular the conditional expectation is nonnegative everywhere. Under the null the discarded signed mean has absolute value at most $`C\sqrt h`$ by (18) and the Gaussian tail bound. The added mean is bounded. Also the cap adds at most $`2e^h`$ to the second moment. Thus in the Hellinger budget
$$
           E_P q_h\le E_\gamma q_h+
             2\mathsf H\|q_h\|_{2,\gamma}+\mathsf H^2\|q_h\|_\infty
                                        \le C\sqrt h .               \tag{21}
$$

For $`x\le t\le x_3`$, (16), monotonicity in §4 and (2) yield uniformly
$$
 \begin{split}
      F_H(t\sqrt h)&\ge c_9\exp\{H I(x\sqrt{h/H})\},\\
      H I(x\sqrt{h/H})&=h I(x)+\tfrac12\lambda(x)\log h+O(1).
 \end{split}                                                          \tag{22}
$$
Indeed the arguments in (16) stay in a fixed compact subset to the right of the slit; only the smallest scaled argument needs to be in the ellipse. The second line is Taylor's formula in $`H`$ around $`h`$. For $`t>x_3`$ the second line of (20) has exponential rate at least $`1-(\sqrt2-x_3)^2/(2s^2)`$, strictly greater than $`I(x)`$ by [T, (3)–(4)]. Combining (20)–(22) proves the Hellinger upper bound of (3).

### 7. An exact critical power for testing

Take $`N`$ independent observations under the same observed law. Test the standard normal null against **all** mixing laws supported on $`[-K\sqrt{\log N},K\sqrt{\log N}]`$ with $`K>4`$ and
$$
       \Pr\{X\ge x\sqrt{\log N}\}
                    \ge N^{-I(x)}(\log N)^\eta ,
                           \qquad x_1<x<x_2 .                         \tag{23}
$$
Then the infimum of the sum of type I and worst-case type II errors tends to one if $`\eta<\beta(x)`$, and to zero if $`\eta>\beta(x)`$.

To see this set $`h=\log N`$, $`h'=h+t\log h`$ and $`x'=x\sqrt{h/h'}`$. The size bound in (3) at the new scale and threshold is comparable to
$$
                e^{-h I(x)}h^{\beta(x)-t\lambda(x)} .
$$
This follows by the same expansion as in (22) and smoothness of $`\beta`$. If $`\eta<\beta(x)`$ choose $`t>0`$ small with $`\eta<\beta(x)-t\lambda(x)`$. The lower mass bound at scale $`h'`$ gives an alternative with $`N\mathsf H^2(P,\gamma)\to0`$; use a slightly smaller fixed support constant than $`K`$ so the original bound on support holds. Product total variation then tends to zero, proving the first claim.

If $`\eta>\beta(x)`$ choose $`t<0`$ small in absolute value with $`\eta>\beta(x)-t\lambda(x)`$. The upper bound at scale $`h'`$ implies $`N\mathsf H^2(P,\gamma)\ge h^{-t}`$ for every alternative eventually. The same maximum-affinity test as in [T, §7] applies: the one-sample family is convex with compact mixing support and a closed lower bound on the tail mass of the form (23). A maximizer $`P_*`$ of its affinity to the null exists by weak compactness, pointwise density convergence and unit integrals. At that maximizer the right derivative along the line to any alternative $`P`$ gives
$$
        E_P\sqrt{d\gamma/dP_*}\le E_\gamma\sqrt{dP_*/d\gamma}
                            \le 1-\tfrac12 N^{-1} h^{-t} .
$$
The first inequality follows also by Fatou's lemma on the difference quotient, whose negative part is bounded by the affinity integrand at the maximizer. Reject the null when the product of the $`N`$ factors $`\sqrt{dP_*/d\gamma}`$ reaches one. Markov's inequality for the product and its reciprocal bounds each error by $`\exp(-h^{-t}/2)`$.

The assertion does not fix a limiting risk at equality in (23). It refines an exponent comparison to a sharp logarithmic power in the open ellipse interval. Nothing here replaces a coding remainder by a logarithmic-power estimate.
