# How much of a Gaussian mixture can hide in its tail?
## An ellipse between two sparse-detection regimes

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim. This paper is independent of the coding arguments that motivated it.*

> **导读**　只看到一堆几乎服从标准正态的数据。每个数据由一个看不见的均值再加上固定方差的正态噪声组成。看不见的均值里，最多能藏进多大一批极端值？
>
> 如果把那批极端值直接加到原有背景上，问题就接近经典稀疏检验。这里允许同时重新安排剩下的全部背景。答案多出一段由椭圆决定的过渡区。椭圆的焦段控制隐藏均值，外边界控制带噪数据。证明的一边用凸分离，另一边把同一张势函数变成实际可用的检验。检验可以有正有负，但给定任意隐藏均值后，它的条件期望都非负。

### 1. Problem and exact exponents

Fix $`0<\rho<1`$. Let $`Z`$ be standard normal, independent of a real random variable $`X`$, and observe
$$
                Y=X+sZ,\qquad s=\sqrt{1-\rho}.
$$
Write $`\gamma=\mathcal N(0,1)`$ and $`P`$ for the law of $`Y`$. The mixing law of $`X`$ can depend on the scale $`h\to\infty`$. Under the null take $`X\sim\mathcal N(0,\rho)`$, so $`P=\gamma`$. We ask for the largest possible probability of a large hidden center, subject only to closeness **after** adding noise:
$$
 \begin{split}
  T_{\mathrm H}(x,h)&=\sup\{\Pr(X\ge x\sqrt h):\
                                      \mathsf H^2(P,\gamma)\le e^{-h}\},\\
  T_{\chi}(x,h)&=\sup\{\Pr(X\ge x\sqrt h):\
                                         \chi^2(P,\gamma)\le e^{-h}\}.
 \end{split}                                                          \tag{1}
$$
Here $`\mathsf H^2`$ integrates the squared difference of density square roots, and $`\chi^2(P,\gamma)=\int(dP/d\gamma-1)^2\,d\gamma`$. All logarithms are natural.

Use the parameters
$$
 \begin{gathered}
    L=1-\rho^2,\qquad r=\sqrt{\frac{1-\rho}{1+\rho}},\qquad
    \tau=\operatorname{arctanh} r,\qquad M=\frac{1}{2\tau},\\
    A=\sqrt{M/r},\qquad B=rA,\qquad a=\sqrt{A^2-B^2},\\
    x_1=a\sqrt L,\qquad x_2=A\sqrt L,\qquad x_3=(1+\rho)/\sqrt2 .
 \end{gathered}                                                       \tag{2}
$$
Then $`0<x_1<x_2<x_3<\sqrt2`$, since $`x_2^2/x_3^2=r/\operatorname{arctanh}r<1`$. For $`x\ge0`$ define
$$
 I_\chi(x)=
 \begin{cases}
 x^2/(2\rho),&0\le x\le x_1,\\[1mm]
 \displaystyle\frac{x^2}{2\rho}
     -\frac{\sqrt L}{2\rho}
       \left(w\sqrt{w^2-a^2}-a^2\operatorname{arcosh}(w/a)\right),
                                 \quad w=x/\sqrt L,&x_1<x<x_2,\\[2mm]
 \displaystyle\frac12+\frac{x^2}{2(1+\rho)},&x\ge x_2 ,
 \end{cases}                                                         \tag{3}
$$
and
$$
 I_{\mathrm H}(x)=
 \begin{cases}
 I_\chi(x),&0\le x\le x_3,\\
 \displaystyle 1-\frac{(\sqrt2-x)^2}{2(1-\rho)},&x_3<x<\sqrt2,\\
 1,&x\ge\sqrt2 .
 \end{cases}                                                         \tag{4}
$$

**Theorem.** For either $`j=\mathrm H,\chi`$ and every fixed $`x\ge0`$,
$$
      \boxed{\displaystyle
       \lim_{h\to\infty}-\frac1h\log T_j(x,h)=I_j(x).}                \tag{5}
$$
The same limits hold if the distance budget is $`c e^{-h}`$ for any fixed $`c>0`$, and even if the supremum is restricted to mixing laws supported on $`[-K\sqrt h,K\sqrt h]`$ for any fixed $`K>\max(4,x)`$. Upper bounds on the possible mass require **no** support restriction. Lower bounds on the mass may put the required weight at the single point $`x\sqrt h`$. For the tail formulation convergence is locally uniform in $`x`$, by monotonicity and continuity, with $`K`$ chosen for the entire compact set if using bounded support.

The distinction from a fixed two-component alternative matters. For example at $`\rho=1/4`$, $`x=3/5`$ one is strictly inside the middle interval in (3). The value there is strictly smaller than both $`x^2/(2\rho)`$ and $`1/2+x^2/(2(1+\rho))`$: more mass can be hidden, on the exponential scale, than by simply keeping the normal prior or adding one atom to it without redistributing the background. We give the precise comparison in §7.

For comparison see [Cai, Jeng and Jin, Optimal Detection of Heterogeneous and Heteroscedastic Mixtures](https://academic.oup.com/jrsssb/article/73/5/629/7075000), whose Gaussian alternative keeps a specified null component, and [Cai and Wu, Optimal Detection for Sparse Mixtures](https://arxiv.org/abs/1211.2265), on specified sparse-mixture sequences. In (1) the entire mixing law, not only a known small contaminant, participates in the optimization. The ellipse and its focal cut have classical precedents in logarithmic potential theory; compare the ellipse example of [Savina, Sternin and Shatalov, Notes on “Mother Body” Problem in Geophysics](https://archive.mpim-bonn.mpg.de/id/eprint/3372/1/preprint_1995_90.pdf). We derive all potential estimates used below.

### 2. Why a complex ellipse appears

For a real $`f\in L^2(\gamma)`$ put
$$
             (\mathcal T f)(z)=
       \frac1{\sqrt{2\pi}s}\int_{\mathbb R}f(y)e^{-(y-z)^2/(2s^2)}\,dy .
$$
This is entire by Cauchy–Schwarz and local domination; on the real line it is the conditional expectation given $`X=z`$. A Gaussian integral gives
$$
 |(\mathcal T f)(z)|\le L^{-1/4}\|f\|_{2,\gamma}
     \exp\left(\frac{(\Re z)^2}{2(1+\rho)}
                     +\frac{(\Im z)^2}{2(1-\rho)}\right).              \tag{6}
$$
Indeed the squared absolute kernel relative to $`\gamma`$, integrated against $`\gamma`$, gives the square of the multiplier. Two obstacles will control the logarithm of the smoothed test on the scale $`\sqrt h`$:
$$
  \text{real: }\quad \frac{x^2}{2\rho},\qquad
  \text{complex: }\quad \frac12+\frac{(\Re z)^2}{2(1+\rho)}
                                        +\frac{(\Im z)^2}{2(1-\rho)} .
                                                                         \tag{7}
$$
The extra $`1/2`$ comes from allowing norm of order $`e^{h/2}`$, while the real obstacle will follow from positivity and integration against the null prior. With $`w=z/\sqrt L`$, adding the harmonic function $`\rho\Re(w^2)/2`$ makes the obstacles $`w^2/(2\rho)`$ on the real line and $`1/2+|w|^2/2`$ in the plane.

Let $`\mathcal E`$ be the open ellipse with semiaxes $`A,B`$ in the horizontal and vertical directions. Its foci are $`\pm a`$. Within the ellipse off $`[-a,a]`$ use the branch $`R(w)=\sqrt{w^2-a^2}`$ asymptotic to $`w`$ at infinity on the slit plane, and set
$$
 U(w)=\frac{\Re(w^2)}{2\rho}
    -\frac{\sqrt L}{2\rho}
        \left(\Re(w R(w))-a^2\log\left|\frac{w+R(w)}a\right|\right). \tag{8}
$$
Set $`U(w)=w^2/(2\rho)`$ on the slit, its continuous value, and $`U(w)=1/2+|w|^2/2`$ outside the ellipse. Then:

* $`U`$ is harmonic on $`\mathcal E\setminus[-a,a]`$ and continuously differentiable across the outer boundary.
* $`U(w)\le 1/2+|w|^2/2`$ on the plane, strictly in $`\mathcal E`$. For real $`w`$, $`U(w)\le w^2/(2\rho)`$, strictly for $`|w|>a`$.
* Its distributional Laplacian divided by $`2\pi`$ is
$$
       \frac{\sqrt L}{\pi\rho}\sqrt{a^2-t^2}\,1_{\{|t|<a\}}\,dt
                  +\frac1\pi 1_{\mathbb C\setminus\mathcal E}\,d{\rm area}.
                                                                         \tag{9}
$$

Here are verifications. Write $`w=a\cosh(v+i\theta)`$, $`0<v\le\tau`$. Then $`R(w)=a\sinh(v+i\theta)`$, $`A=a\cosh\tau`$, $`B=a\sinh\tau`$, $`\cosh(2\tau)=1/\rho`$ and $`\sinh(2\tau)=\sqrt L/\rho`$. With $`w=x'+iy'`$, the complex gradient $`\partial_{x'}U-i\partial_{y'}U`$ is
$$
           G(w)=\frac{w-\sqrt L R(w)}{\rho}
                             =a\cosh(2\tau-v-i\theta).
$$
At $`v=\tau`$ this is $`\bar w`$, the exterior gradient. Values match because at $`w=A`$ the excess over $`A^2/2`$ is $`AB\tau=M\tau=1/2`$, and tangential derivatives agree. The derivative in $`v`$ of $`1/2+|w|^2/2-U(w)`$ is
$$
 a^2\left[
 (\cosh v-\cosh(2\tau-v))\sinh v\cos^2\theta
 +(\sinh v-\sinh(2\tau-v))\cosh v\sin^2\theta\right]<0
$$
for $`0<v<\tau`$. This proves the planar inequality including the slit by continuity and integration. For real $`a<w\le A`$ the subtracted bracket in (8) starts at zero and has derivative $`2\sqrt{w^2-a^2}`$; for $`w>A`$ the difference $`w^2/(2\rho)-U(w)`$ continues increasing. Symmetry gives the negative half. The upper and lower normal derivatives across the slit have jump $`2\sqrt L\sqrt{a^2-t^2}/\rho`$. The gradient is bounded near the endpoints, so integrating by parts gives (9) with no endpoint or outer boundary charges.

In the original coordinates put
$$
                   \Psi(z)=U(w)-\rho\Re(w^2)/2,\qquad w=z/\sqrt L .   \tag{10}
$$
Then $`\Psi(x)=I_\chi(|x|)`$ on the real line. In particular $`I_\chi`$ is continuous and strictly increasing for $`x>0`$. In its middle interval the sign of the derivative is that of $`\sqrt L\,w-\sqrt{w^2-a^2}`$, positive since $`\sqrt L>B/A`$. The branches of (4) match at $`x_3`$ and $`\sqrt2`$. We will use both directions of the obstacle argument: the maximum principle gives upper bounds on possible tests, while (9) produces tests that almost attain them.

### 3. Existence of mixing laws by separation

Fix $`x\ge0`$, $`K>\max(4,x)`$ and $`\epsilon>0`$. We first construct a law supported on $`[-K\sqrt h,K\sqrt h]`$ with atom at $`x\sqrt h`$ of mass at least
$$
                        p=\exp\{-(I_\chi(x)+\epsilon)h\}              \tag{11}
$$
and $`\chi^2(P,\gamma)\le c e^{-h}`$. Let $`k_t`$ be the density of $`\mathcal N(t,s^2)`$ relative to $`\gamma`$. On a fixed compact interval in $`t`$ the map $`t\mapsto k_t`$ is norm continuous in $`L^2(\gamma)`$ by Gaussian integration. The set of possible densities is the closed convex set
$$
           p k_{x\sqrt h}+(1-p)\operatorname{conv}_{\rm cl}
                       \{k_t:|t|\le K\sqrt h\}.
$$
Every point of this set is realized by a probability on the given interval with the stated atom. Indeed take a weakly convergent subsequence of finite mixing laws; the vector integrals converge in norm by uniformly approximating the continuous kernel map on the compact interval by finite-dimensional continuous interpolants.

If this set misses the closed ball about $`1`$ of radius $`\sqrt c\,e^{-h/2}`$, projection of $`1`$ onto the set gives a real separating test $`f`$ of $`L^2(\gamma)`$ norm one whose infimum on the set exceeds its integral under $`\gamma`$ by more than the radius. Subtract the constant $`m=\min_{|t|\le K\sqrt h}\mathcal T f(t)`$, writing $`g=f-m`$ and $`b=\int g\,d\gamma`$. Then
$$
  \mathcal T g(t)\ge0\quad(|t|\le K\sqrt h),\qquad
  p\,\mathcal T g(x\sqrt h)>b+\sqrt c\,e^{-h/2},\qquad
                                  \|g\|_2\le 2+|b|.                  \tag{12}
$$
Using the null prior $`X_0\sim\mathcal N(0,\rho)`$, we have $`E\,\mathcal T g(X_0)=b`$ and $`E|\mathcal T g(X_0)|^2\le\|g\|_2^2`$. Hence the possible negative contribution to $`b`$ from outside the interval is at most
$$
                    C(2+|b|)\exp(-K^2 h/(4\rho)).
$$
In particular $`b\ge-e^{-3h}`$ eventually. Put $`D=\max(b,e^{-h/2})`$ and
$$
                        F(z)=\mathcal T g(z\sqrt h)/D.
$$
The norm bound in (12) divided by $`D`$ is at most $`3e^{h/2}`$ eventually. Thus $`h^{-1}\log|F|`$ is at most the complex obstacle (7) plus $`O(1/h)`$, by (6), and the integral of $`F(t/\sqrt h)`$ over $`|t|\le K\sqrt h`$ against the null prior is at most two.

We need the corresponding **pointwise** real bound on the focal segment. Uniformly on $`|x'|\le 2`$,
$$
                 |F(x')|\le \exp\{h(x')^2/(2\rho)+o(h)\}.             \tag{13}
$$
Indeed $`|F|\le e^{C h}`$ on the disk of radius six. By Cauchy estimates truncate its power series at degree $`\lceil C' h\rceil`$ to error at most $`e^{-h}`$ on the disk of radius three, taking $`C'`$ large enough. On $`[x'-1/h,x'+1/h]`$ the integral of the absolute value of the approximating polynomial is bounded by
$$
       C h^{-1/2}\exp\{h(x')^2/(2\rho)+O(1)\}+2e^{-h}/h,
$$
using positivity of $`F`$ there and the lower bound on the scaled null-prior density. A polynomial of degree $`m'`$ on this interval has supremum bounded by $`C h(1+m')^3`$ times its absolute integral. To see this, on rescaling to $`[-1,1]`$ its Chebyshev coefficients are bounded by twice its supremum by the cosine integral, and the derivative of the $`k`$th Chebyshev polynomial has supremum at most $`k^2`$ by differentiating $`\cos(k\theta)`$. Thus the absolute value stays above half its supremum on a subinterval of the claimed reciprocal order. This proves (13), uniformly over separating tests.

Apply the subharmonic maximum principle to
$$
        h^{-1}\log|F(\sqrt L\,w)|+\rho\Re(w^2)/2-U(w)
$$
on the ellipse slit along $`[-a,a]`$. On the slit use (13) since $`a\sqrt L<\sqrt2`$; on the outer boundary use (6)–(7). The boundary upper bounds are $`o(1)`$ uniformly. Zeros cause no problem for the upper bound. Outside the ellipse the complex obstacle already suffices. We obtain $`F(x)\le e^{h I_\chi(x)+o(h)}`$. But $`b+\sqrt c\,e^{-h/2}`$ is bounded below by a fixed positive multiple of $`D`$, contradicting (11)–(12). This proves the required existence for all sufficiently large $`h`$.

Since $`\mathsf H^2\le\chi^2`$, this also gives the lower mass bound for (4) through $`x_3`$. Above $`x_3`$ one can do better for Hellinger distance. For $`x_3\le x<\sqrt2`$ take the null prior with weight $`1-p`$ plus an atom of mass $`p=e^{-(I_{\rm H}(x)+\epsilon)h}`$ at $`x\sqrt h`$. Write $`k=k_{x\sqrt h}`$ and work under $`\gamma`$. Below $`y=\sqrt{2h}`$ bound the squared root difference by $`p^2(k-1)^2`$; above it use $`p(k+1)`$. Completing the square gives
$$
  E_\gamma[k^2 1_{\{Y\le\sqrt{2h}\}}]
        \le C\exp\left\{h\left(1-\frac{(\sqrt2-x)^2}{s^2}\right)\right\}.
                                                                         \tag{14}
$$
Indeed the exponent at $`Y=y'\sqrt h`$ is $`h((y')^2/2-(y'-x)^2/s^2)`$, a concave quadratic maximized on the half-line at $`y'=\sqrt2`$ since $`x\ge x_3`$. Bound the upper tail under $`\mathcal N(x\sqrt h,s^2)`$ by $`\exp(-h(\sqrt2-x)^2/(2s^2))`$. With (4), and $`I_{\rm H}(x_3)>1/2`$, the resulting squared Hellinger distance is $`o(e^{-h})`$. At $`x\ge\sqrt2`$ use $`p=e^{-(1+\epsilon)h}`$ and the integral absolute difference bound $`2p`$ directly. In both cases truncating the null prior at $`\pm K\sqrt h`$ and renormalizing changes the output in integral absolute distance by at most twice the removed probability, $`o(e^{-h})`$. The Hellinger triangle inequality finishes the compact-support assertion for these lower mass bounds.

### 4. An entire nonnegative nearly extremal function

We now prove the opposite inequalities in (5). We construct tests by discretizing the charge in (9), then reversing the Gaussian smoothing. We require good values on the **whole** real interval of interest, not just an upper bound or convergence away from an exceptional set.

Fix a large number $`R>A`$; it will remain fixed as $`h\to\infty`$. Define $`U_R=U`$ on $`|w|\le R`$, and continue it on the exterior by
$$
        U_R(w)=c_R+R^2\log|w|,\qquad
                      c_R=\tfrac12+R^2/2-R^2\log R.
$$
This continues the radial obstacle with matching derivative. In particular $`U_R\le U`$ everywhere. Let $`\mu_R`$ be the restriction of (9) to the disk. Its mass is $`R^2`$: the horizontal charge has mass $`\sqrt L\,a^2/(2\rho)=AB`$, replacing the area of the ellipse divided by $`\pi`$. We have
$$
                     U_R(w)=c_R+\int \log|w-z|\,d\mu_R(z).           \tag{15}
$$
Indeed the distributional Laplacians agree by (9) and $`\Delta\log|w|=2\pi\delta_0`$. Both functions are continuous, since the measure has bounded area and line densities. Their difference is harmonic on the plane and tends to zero at infinity. The harmonicity assertion also follows by mollifying the difference, applying the mean value identity on any fixed disk and passing to the limit.

Choose a multiset of points $`z_j`$ in conjugate pairs so that $`\mu_{R,h}=h^{-1}\sum_j\delta_{z_j}`$ converges weakly to $`\mu_R`$ and
$$
 \begin{array}{ll}
 \displaystyle
  \int\log|w-z|\,d\mu_{R,h}(z)\le
                  \int\log|w-z|\,d\mu_R(z)+o(1)
             &\text{on each compact subset of the plane},\\
 \displaystyle
  \int\log|w-z|\,d\mu_{R,h}(z)=
                  \int\log|w-z|\,d\mu_R(z)+o(1)
             &\text{on each compact subset of the real line}.
 \end{array}                                                          \tag{16}
$$
The estimates are uniform. For a direct construction divide the upper half-plane into squares of side $`\ell=h^{-1/4}`$ with a horizontal edge on the real axis for the bottom row. Assign half the real charge to the upper half and partition this along the same cells. At each square center put $`\lfloor h\mu_{\rm upper}(\text{cell})\rfloor`$ points; reflect them for the lower half. The discarded mass is $`O(h^{-1}\ell^{-2})`$, giving weak convergence, and there are no real zeros. For $`d'\le1`$ with $`d'\ge\ell/2`$, every disk of radius $`d'`$ has approximating mass at most $`C d'`$ by enlarging the disk by two mesh widths and using the line and area densities. On the real line any smaller disk has mass zero. For the limiting measure the bound holds down to radius zero anywhere. Truncate the log kernel below at $`\log\delta`$ with $`0<\delta<1`$. For fixed $`\delta`$ the truncated integrals converge uniformly on compact sets by uniform continuity. Untruncation for the limiting measure, and for the approximating measures on the real line, costs at most $`C\int_0^\delta t\,dt/t=C\delta`$. Elsewhere the untruncated approximating integral only decreases. This proves (16).

Define a real entire function by
$$
       F_h(\sqrt h\,z)=
          \exp\{h(c_R-\rho w^2/2)\}
                     \prod_j(w-z_j),\qquad w=z/\sqrt L .             \tag{17}
$$
Every product is nonnegative on the real line, in fact positive. Write
$$
           G_0(z)=\frac12+\frac{(\Re z)^2}{2(1+\rho)}
                              +\frac{(\Im z)^2}{2s^2}.
$$
By (15)–(16) and the obstacle inequalities there are constants $`R_1,c_1>0`$ and a deterministic $`\epsilon_h\downarrow0`$ such that
$$
 \begin{split}
   h^{-1}\log|F_h(\sqrt h\,z)|
             &\le G_0(z)+\epsilon_h
                              -c_1|z|^2 1_{\{|z|\ge R_1\}}
                                           \qquad(z\in\mathbb C),\\
   h^{-1}\log F_h(\sqrt h\,x')
             &=I_\chi(|x'|)+o(1)\qquad(|x'|\le R\sqrt L),\\
      \int F_h\,d\mathcal N(0,\rho)&\le e^{o(h)} .
 \end{split}                                                          \tag{18}
$$
For the first estimate outside a large disk, the log product divided by $`h`$ is bounded above by $`R^2\log(|w|+R+2)`$ there, while adding $`\rho\Re(w^2)/2`$ to $`G_0`$ gives $`1/2+|w|^2/2`$. For the last line, on any fixed scaled real interval the obstacle $`x'^2/(2\rho)`$ bounds the log divided by $`h`$ up to $`o(1)`$; on sufficiently large real $`|x'|`$ the first line has a strictly smaller quadratic coefficient than the null prior exponent. Integrate at scale $`\sqrt h`$.

### 5. Undoing the heat flow and proving the chi-square bound

Let $`Z'`$ be standard normal and use the real-valued test
$$
                        f_h(y)=E\,F_h(y+i s Z').                      \tag{19}
$$
It is real by conjugation symmetry. This is a Gaussian times a polynomial evaluated under an imaginary shift; its expectation is finite since $`\rho s^2/L=\rho/(1+\rho)<1`$. On taking another independent real Gaussian shift of variance $`s^2`$, rotation invariance in the plane and the circle mean value identity give
$$
            (\mathcal T f_h)(t)=F_h(t)\qquad (t\in\mathbb R).         \tag{20}
$$
Absolute integrability follows from (17) and the same strict inequality, so the two expectations may be interchanged.

A contour shift supplies the precise size bound needed later. For $`y=\sqrt h\,y'`$ integrate on the vertical line with real part $`\sqrt h\,b`$ instead of $`\sqrt h\,y'`$, where
$$
                              b=(1+\rho)y'/2 .
$$
The shifted formula is
$$
 f_h(\sqrt h\,y')=\frac{\sqrt h}{\sqrt{2\pi}s}
    \int_{\mathbb R} F_h(\sqrt h\,(b+it))\,
                       \exp\{h(b+it-y')^2/(2s^2)\}\,dt.
$$
The horizontal ends vanish for each $`h,y'`$ by (17) and $`\rho s^2/L<1`$. In the absolute integral the $`t^2/(2s^2)`$ term of $`G_0`$ cancels exactly. The negative tail term in (18) makes the remaining integral bounded apart from the prefactor and the real exponential. The choice of $`b`$ minimizes $`b^2/(2(1+\rho))+(b-y')^2/(2s^2)`$ and gives $`(y')^2/4`$. Thus, for some $`R_2,c_2>0`$,
$$
 |f_h(\sqrt h\,y')|
   \le \exp\left\{h\left(\frac12+\frac{(y')^2}{4}
                       -c_2(y')^2 1_{\{|y'|\ge R_2\}}+o(1)\right)\right\}
                   \qquad(y'\in\mathbb R),                            \tag{21}
$$
with a uniform little-oh. For large $`|y'|`$ use part of the tail term from $`|b|\ge R_1`$ and the rest for integrability. By (18), (20), (21),
$$
                \int f_h\,d\gamma\le e^{o(h)},\qquad
                           \|f_h\|_{2,\gamma}\le e^{h/2+o(h)} .       \tag{22}
$$
The first bound is on the signed mean. The quadratic exponent cancels in the second-moment integral on $`|y'|\le R_2`$; beyond this use the strict improvement in (21).

If $`\chi^2(P,\gamma)\le c e^{-h}`$, (22) and Cauchy–Schwarz imply $`E_P f_h\le e^{o(h)}`$. Thus $`E F_h(X)\le e^{o(h)}`$. This expectation is of a nonnegative function, and on $`x\sqrt h\le X\le R\sqrt{Lh}`$ its minimum is at least $`\exp\{h I_\chi(x)-o(h)\}`$ by (18) for $`R>x/\sqrt L`$. For the remaining mass set $`b_0=R\sqrt L`$. Since the noise is symmetric and independent,
$$
 \Pr\{X>b_0\sqrt h\}\le 2 P\{Y>b_0\sqrt h\}
    \le 2 e^{-b_0^2h/2}
                  +2\sqrt c\, e^{-h(1/2+b_0^2/4)} .
$$
Choose $`R`$ large enough that both exponents exceed $`I_\chi(x)`$. This proves the required upper bound on $`T_\chi`$.

### 6. A bounded test for Hellinger distance

For this part take $`R\sqrt L>x_3`$. A test having small second moment under the null alone is not enough: a Hellinger perturbation can put mass of order $`e^{-h}`$ at an arbitrarily remote point. Direct truncation of a signed test can also destroy conditional positivity. We replace its two outer tails by a positive constant.

Choose $`\delta_h\downarrow0`$ dominating the uniform error in (21), and put
$$
 A_h=h^2 e^{h(1+\delta_h)},\qquad
 q_h(y)=
 \begin{cases}
 f_h(y),&|y|\le\sqrt{2h},\\
 A_h,&|y|>\sqrt{2h}.
 \end{cases}                                                          \tag{23}
$$
For $`t\in\mathbb R`$ denote by $`D_h(t)`$ the probability that $`|t\sqrt h+sZ|>\sqrt{2h}`$. Uniformly in $`t`$,
$$
 D_h(t)\ge c_3 h^{-1/2}
       \exp\left(-h\frac{(\sqrt2-|t|)_+^2}{2s^2}\right).
$$
For $`|t|\le\sqrt2`$ integrate a one-dimensional Gaussian on a scaled interval of length $`1/h`$ immediately beyond the nearer endpoint; for larger $`|t|`$ use $`1/2`$.

For large $`h`$ we claim
$$
 (\mathcal T q_h)(t\sqrt h)\ \ge\
 \begin{cases}
    F_h(t\sqrt h),&|t|\le x_3,\\
    \tfrac12 A_h D_h(t),&|t|>x_3 .
 \end{cases}                                                          \tag{24}
$$
In the conditional integral of $`|f_h|`$ the exponential bound at $`y=y'\sqrt h`$ is governed, apart from $`\delta_h`$, by
$$
            L_t(y')=\frac12+\frac{(y')^2}4-\frac{(y'-t)^2}{2s^2}.
$$
It is a strictly concave quadratic with maximizer $`2t/(1+\rho)`$. If $`|t|\le x_3`$ this is inside $`[-\sqrt2,\sqrt2]`$, and the integral over the **outside** is at most
$$
         C\exp\left\{h\left(1+\delta_h
                                  -\frac{(\sqrt2-|t|)^2}{2s^2}\right)\right\}.
                                                                         \tag{25}
$$
If $`|t|\ge x_3`$ the same estimate holds on the **inside**. Indeed, on each relevant interval the quadratic is bounded by its value at the maximizing endpoint minus a fixed positive multiple of squared distance to that endpoint. This cancels the $`\sqrt h`$ Jacobian after integration. In either case (25) is at most $`A_h D_h(t)/2`$ eventually. Thus in the first case replacing the tails only raises the expectation in (20); in the second the capped tails pay for the entire inner absolute integral. This proves (24).

By (21)–(23),
$$
       E_\gamma q_h\le e^{o(h)},\qquad \|q_h\|_{2,\gamma}\le e^{h/2+o(h)},
                   \qquad \|q_h\|_\infty\le e^{h+o(h)} .
$$
For the mean use (22) and Cauchy–Schwarz for the discarded tails since $`\gamma\{|Y|>\sqrt{2h}\}\le 2e^{-h}`$. For any $`P`$ the identity obtained by squaring $`1+(\sqrt{dP/d\gamma}-1)`$ yields
$$
  E_P q_h\le E_\gamma q_h
      +2\|q_h\|_{2,\gamma}\mathsf H(P,\gamma)
      +\|q_h\|_\infty\mathsf H^2(P,\gamma).
$$
In particular the right side is at most $`e^{o(h)}`$ in the Hellinger budget. But (24) makes the conditional expectation nonnegative everywhere, and (18), (24), the lower bound on $`D_h`$ and monotonicity of (4) give
$$
        \inf_{t\ge x}(\mathcal T q_h)(t\sqrt h)
                                     \ \ge\ e^{h I_{\rm H}(x)-o(h)} .
$$
This proves the remaining upper mass bound and completes the proof of (5).

### 7. Detecting a sparse tail when the background can move

**Fixed background.** Consider adding a single atom to the null prior, giving the observed law
$$
                (1-p)\gamma+p\mathcal N(x\sqrt h,s^2).
$$
For $`x_1<x<x_2`$, in either budget of (1), the optimal exponent for $`p`$ is
$$
                        \frac12+\frac{x^2}{2(1+\rho)} .              \tag{26}
$$
Indeed the chi-square distance is exactly
$`p^2(L^{-1/2}\exp(hx^2/(1+\rho))-1)`$, giving achievability for both distances. For the Hellinger upper bound on $`p`$, take an interval $`J`$ of length $`h^{-1/2}`$ starting at $`y_*\sqrt h`$, $`y_*=2x/(1+\rho)<\sqrt2`$. Write $`P_x=\mathcal N(x\sqrt h,s^2)`$. On this interval $`P_x`$ has exponentially larger mass than $`\gamma`$ since $`(y_*-x)^2/s^2<y_*^2`$. As in §6,
$$
        p(P_x(J)-\gamma(J))\le
                   2\sqrt c\, e^{-h/2}\sqrt{\gamma(J)}+c e^{-h}.
$$
The first summand dominates exponentially. Using the two Gaussian densities on $`J`$ gives the required exponent $`1/2+y_*^2/4-(y_*-x)^2/(2s^2)`$, which is (26).

In the middle interval, (8)–(10) give **strictly smaller** exponent for unrestricted mixing than (26) or the original prior's tail exponent $`x^2/(2\rho)`$. For instance at $`\rho=1/4`$, $`x=3/5`$, the two endpoints $`x_1,x_2`$ are approximately $`0.48438,0.76586`$. The three exponents, rounded, are $`0.60968`$ with redistribution, $`0.64400`$ with a fixed background, and $`0.72000`$ for the normal prior alone.

**A minimax interpretation.** Let $`h=\log N`$ and observe $`N`$ independent samples of $`Y`$ with the same mixing law, testing the standard normal null. Fix $`x>0`$, $`\alpha\ge0`$ and $`K>\max(4,x)`$. The alternative is the entire family
$$
      |X|\le K\sqrt h\ \text{a.s.},\qquad
                                 \Pr(X\ge x\sqrt h)\ge N^{-\alpha}.   \tag{27}
$$
The optimal sum of type I and worst-case type II errors tends to zero for $`\alpha<I_{\rm H}(x)`$ and to one for $`\alpha>I_{\rm H}(x)`$. No assertion at equality is needed.

For the latter case put $`h'=(1+\eta)h`$ for a sufficiently small fixed $`\eta>0`$. By continuity,
$`(1+\eta)I_{\rm H}(x/\sqrt{1+\eta})<\alpha`$ and $`K/\sqrt{1+\eta}>\max(4,x/\sqrt{1+\eta})`$. The construction in (5) at the new scale gives an alternative with $`N\mathsf H^2(P,\gamma)\to0`$. Product squared Hellinger distance is bounded by this quantity, so total variation tends to zero.

For $`\alpha<I_{\rm H}(x)`$ take instead $`h'=(1-\eta)h`$ with $`(1-\eta)I_{\rm H}(x/\sqrt{1-\eta})>\alpha`$. By the unrestricted upper bound in (5), every alternative has $`\mathsf H^2(P,\gamma)>N^{-1+\eta}`$ eventually. To obtain one test for the full family, choose $`P_*`$ maximizing the affinity
$$
                 d_*=\int\sqrt{p_*\,\phi}\le 1-\tfrac12 N^{-1+\eta},
$$
where $`p_*`$ and $`\phi`$ are the Lebesgue densities of $`P_*`$ and $`\gamma`$. Such a maximizer exists. The admissible mixing laws on the compact interval form a weakly closed set since the tail event is closed. Their observed densities converge pointwise under weak convergence, hence in integral absolute distance by the unit integrals, and thus in Hellinger distance.

By convexity of the alternative set and the right derivative of affinity along the line from $`P_*`$ to any alternative $`P`$,
$$
                            \int\sqrt{\phi/p_*}\,dP\le d_* .
$$
For clarity, $`p_*>0`$ everywhere. The difference quotient integrand for the square roots, multiplied by $`\sqrt\phi`$, is bounded below by $`-\sqrt{\phi p_*}`$, so Fatou's lemma suffices. Reject the null if $`\prod_{i=1}^N\sqrt{p_*(Y_i)/\phi(Y_i)}\ge1`$. Its null expectation is $`d_*^N`$ and the expectation of the reciprocal under every alternative is at most $`d_*^N`$. Markov's inequality bounds each error by $`d_*^N\to0`$.

The bounded support in (27) makes this testing argument compact. It is not needed for the upper bound on hidden tail probability in (5). The theorem concerns exponential rates at fixed positive noise and prior variances. It neither controls multiplicative prefactors nor gives a finite-sample algorithm for the least favorable prior.
