# A hidden tail across the focus and the major axis
## Uniform bounds for the first two transitions of a Gaussian mixture

*Research draft. Proposed proof; no external review, formalization or priority claim. Inputs: [T, How much of a Gaussian mixture can hide in its tail?](how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md) and [U, The logarithmic power in a hidden Gaussian tail](the-logarithmic-power-in-a-hidden-gaussian-tail.md). No coding result is needed.*

> **导读**　前稿在椭圆开段里算出了精确到常数因子的对数幂。可是当目标点跟着样本数移动、接近椭圆的焦点或长轴端时，先前藏在常数里的东西会变得很重要。这里把两个过渡区一并算出来。
>
> 在焦点处，异常质量的因子不是把两边公式里的幂次直接代入，而是 $`h^{-1/6}`$。在长轴端，开段内的对数幂修正则完全消失。焦点的自然窗口宽度是 $`h^{-2/3}`$，长轴端是 $`h^{-1/2}`$，两种尺度来自不同的几何机制。

### 1. The uniform formula

Fix $`0<\rho<1`$. Let $`s=\sqrt{1-\rho}`$, $`Z\sim\gamma=\mathcal N(0,1)`$ independent of an arbitrary real random variable $`X`$, and $`P`$ the law of
$$
                                Y=X+s Z .
$$
For a fixed $`c_*>0`$ let $`T_j(x,h)`$ be the supremum of $`\Pr\{X\ge x\sqrt h\}`$ under either budget
$$
   \chi^2(P,\gamma)=\int (dP/d\gamma-1)^2\,d\gamma\le c_*e^{-h}
   \quad\text{or}\quad
   \mathsf H^2(P,\gamma)=\int(\sqrt{dP/d\gamma}-1)^2\,d\gamma\le c_*e^{-h},
$$
respectively $`j=\chi,\mathrm H`$. The mixing law may depend on $`h`$. Use [U, (1)–(2)]:
$$
 \begin{gathered}
   L=1-\rho^2,\quad \tau=\tfrac12\operatorname{arcosh}(1/\rho),
   \quad M=1/(2\tau),\quad a^2=2\rho M/\sqrt L,\\
   x_1=\sqrt L\,a,\quad x_2=x_1\cosh\tau,\quad x_3=(1+\rho)/\sqrt2,\\
   0<x_1<x_2<x_3<\sqrt2 .
 \end{gathered}
$$
For $`0\le x\le x_1`$ put $`I(x)=x^2/(2\rho)`$, and for $`x_1\le x\le x_2`$ put
$$
 \begin{split}
     I(x)&=\frac{x^2}{2\rho}-
          \frac{x\sqrt{x^2-x_1^2}-x_1^2\operatorname{arcosh}(x/x_1)}
                                                     {2\rho\sqrt L},\\
     \lambda(x)&=\frac{\operatorname{arcosh}(x/x_1)}{2\tau},
                                   \qquad\beta(x)=\frac{1-\lambda(x)}2 .
 \end{split}                                                          \tag{1}
$$
All logs are natural.

**Theorem.** For both budgets, uniformly over the whole closed interval $`0\le x\le x_2`$ as $`h\to\infty`$,
$$
 \boxed{\displaystyle
 T_j(x,h)\asymp e^{-hI(x)}
 \begin{cases}
 \displaystyle
   \frac{1}{(1+x\sqrt h)\sqrt{x_1-x+h^{-2/3}}}, &0\le x\le x_1,\\[2mm]
 \displaystyle
   h^{\beta(x)}(x-x_1+h^{-2/3})\sqrt{x_2-x+h^{-1/2}},
                                             &x_1\le x\le x_2 .
 \end{cases}}                                                         \tag{2}
$$
The two expressions agree up to constant factors at the focus $`x_1`$. For the maximum possible mass **at the point** $`x\sqrt h`$ itself, replace $`1+x\sqrt h`$ in the first line by $`\sqrt h`$ and keep the second line unchanged. All upper mass bounds allow mixing laws of unbounded support. All lower bounds permit the restriction $`|X|\le K\sqrt h`$ for any fixed $`K>4`$. Constants may depend on $`\rho,c_*`$ and on $`K`$ for the latter.

In particular the prefactor at $`x_1`$ is comparable to $`h^{-1/6}`$, and at $`x_2`$ to one. Uniformity matters here. A multiplicative constant at a fixed interior point in [U] was not controlled as the point approached a transition. The proof uses the chi-square budget for existence and the Hellinger budget for the converse.

### 2. A local estimate for the separator

Let $`\gamma_\rho=\mathcal N(0,\rho)`$, and use the Gaussian smoothing operator $`\mathcal T`$ of [U, §2], with $`\mathcal T f(t)=E f(t+sZ)`$ at real $`t`$. We recall a consequence of [U, §§2–3]. If an atom of mass at least $`p`$ at $`x\sqrt h`$ with the prescribed compact support is impossible for chi-square, a real separator with entire smoothing $`F`$ satisfies
$$
  p F(\sqrt h\,x)\ge c_0>0,\qquad
  F\ge0\ \text{on }[-K\sqrt h,K\sqrt h] .                              \tag{3}
$$
Write $`z(\zeta)=x_1\cosh\zeta`$ and let $`\psi`$ be the continued potential of [U, (11)]. On $`0\le\Re\zeta\le\tau`$, the periodic subharmonic function
$$
                   V(\zeta)=\log|F(\sqrt h\,z(\zeta))|-h\psi(z(\zeta))
$$
satisfies
$$
        \int_{-\pi}^{\pi}e^{V(i\theta)}|\sin\theta|\,d\theta
              \le C h^{-1/2},\qquad
        \int_{-\pi}^{\pi}e^{2V(\tau+i\theta)}\,d\theta
              \le C h^{-1/2}.                                       \tag{4}
$$
These are [U, (8)–(9)], using the continuation only where it agrees with the original strip potential. The bounds are independent of $`p,x`$.

Take $`\zeta=v+i\theta_0`$, $`0<v<\tau`$. The harmonic measures on the left and right have masses $`1-v/\tau`$ and $`v/\tau`$ respectively. The normalized densities as functions of the periodic angular difference $`u=\theta-\theta_0\in[-\pi,\pi]`$ are bounded by
$$
               C\frac v{v^2+u^2},\qquad
                          C\frac{\tau-v}{(\tau-v)^2+u^2}.             \tag{5}
$$
For instance when $`v\le\tau/2`$, before normalizing the left density with reference $`d\theta/(2\pi)`$ has constant coefficient $`1-v/\tau`$ and nonzero Fourier coefficients $`\sinh(k(\tau-v))/\sinh(k\tau)`$ at frequencies $`\pm k`$, $`k\ge1`$. These differ from $`e^{-kv}`$ by terms with absolute sum $`O(v)`$, using the derivative bound $`C k e^{-3k\tau/2}`$ on the differences and their vanishing at zero. The resulting circle Poisson series is bounded by $`C v/(v^2+u^2)`$. For $`v\ge\tau/2`$, division by $`1-v/\tau`$ gives a uniformly bounded series by the mean value theorem and exponential decay. Reflection gives the other bound.

Under the normalized left law,
$$
        E[-\log|\sin\theta|]\le \log\frac{C}{v+|\sin\theta_0|} .       \tag{6}
$$
Indeed the probability of $`|\sin\theta|\le t`$, $`0<t\le1`$, is at most $`C t/(v+|\sin\theta_0|)`$. When $`v\ge|\sin\theta_0|`$ use the supremum of (5). Otherwise for $`t<|\sin\theta_0|/2`$ the angular separation is at least $`|\sin\theta_0|/2`$, and for larger $`t`$ use one. Integrate this tail bound capped at one. By Jensen as in [U, §3], (4)–(6) give
$$
 \begin{split}
   V(v+i\theta_0)\le
       &(1-v/\tau)\log\frac{C}{\sqrt h\,v(v+|\sin\theta_0|)}\\
       &+\frac{v}{2\tau}\log\frac{C}{\sqrt h\,(\tau-v)} .
 \end{split}                                                          \tag{7}
$$
We may always replace the second term by $`O(v)`$ using the pointwise complex kernel estimate [T, (6)] and the norm bound in [U, (8)] on the right boundary. Zeros are handled by truncating $`V`$ below before using the harmonic measures and passing to the limit.


### 3. Lower mass bounds

First take $`0\le x\le x_1+h^{-2/3}`$. Define
$$
             d=(x_1-x)_+,\qquad
             r=\frac{1}{h\sqrt{d+h^{-2/3}}}.                         \tag{8}
$$
Then $`c/h\le r\le h^{-2/3}`$. On the circle $`z=x+r e^{i\phi}`$ write $`z=z(v+i\theta)`$ away from the slit. Here $`v\le C\sqrt r`$ by the sum of the distances to the foci, $`2x_1\cosh v`$; for $`x>x_1`$ use $`x-x_1\le r`$. The imaginary part gives $`v|\sin\theta|\ge c r|\sin\phi|`$. Thus (7), with the stated replacement, gives
$$
            V(v+i\theta)\le\log\frac{C}{\sqrt h\,r|\sin\phi|}.
$$
Indeed the displayed logarithm can be taken nonnegative. Also
$$
             |\psi(z)-\Re(z^2)/(2\rho)|
                         \le C r\sqrt{d+r}\le C/h .
$$
To see the first bound integrate from $`\min(x,x_1)`$ along the segment to $`z`$; by [U, (11)] the difference is the real part locally of an analytic function with derivative $`-\sqrt{z^2-x_1^2}/(\rho\sqrt L)`$, and the difference vanishes at the starting point. The second follows from (8).

Apply the subharmonic circle mean inequality to $`\log |F(\sqrt h\,z)e^{-hz^2/(2\rho)}|`$. The integral of $`-\log|\sin\phi|`$ is finite, giving
$$
        F(\sqrt h\,x)\le C(\sqrt h\,r)^{-1}e^{h x^2/(2\rho)} .
$$
By (3) an atom of size $`c\sqrt h\,r e^{-h x^2/(2\rho)}`$ is therefore possible for $`c`$ sufficiently small. Up to $`x_1`$ this is the required point bound. In $`[x_1,x_1+h^{-2/3}]`$ the difference of the exponents times $`h`$ is bounded by $`Ch(x-x_1)^{3/2}`$, while $`\lambda(x)\log h`$ is bounded. Thus it gives the second line of (2) here as well.

For $`x_1+h^{-2/3}\le x\le x_2-h^{-1/2}`$ take $`v=\operatorname{arcosh}(x/x_1)`$ and $`\theta_0=0`$. From (7),
$$
   V(v)\le -\beta(x)\log h-
       2(1-v/\tau)\log v-\frac{v}{2\tau}\log(\tau-v)+O(1).
$$
Use boundedness of $`v\log v`$ and $`(\tau-v)\log(\tau-v)`$, and $`v^2\asymp x-x_1`$, $`\tau-v\asymp x_2-x`$. By (3) we can take the atom of size
$$
               c h^{\beta(x)}(x-x_1)\sqrt{x_2-x}\,e^{-hI(x)} .
$$

For $`x_2-h^{-1/2}\le x\le x_2`$ just add to the null a proportion
$$
              p=c\exp\{-h(1/2+x^2/(2(1+\rho)))\}
$$
of the atom. With the ordinary null background this gives
$$
             \chi^2(P,\gamma)
                = p^2\big[L^{-1/2}e^{h x^2/(1+\rho)}-1\big].          \tag{9}
$$
This is the elementary Gaussian integral for $`\mathcal N(x\sqrt h,s^2)`$ against the null. The two rates touch at $`x_2`$ with equal derivatives by [U, (12)] and smoothness there, so the exponent difference times $`h`$ stays bounded. Also $`\beta(x)=1/4+O(h^{-1/2})`$. This gives the last part of (2).

For $`0\le x\le x_1/2`$ the required lower **tail** bound follows directly from the null, by the ordinary Gaussian tail inequalities; for $`x\ge x_1/2`$ the atom bound suffices. Whenever the null is used for a construction we may condition its mixing law on $`|X|\le K\sqrt h`$. With omitted probability $`p_0`$, the density after this conditioning is at most $`1/(1-p_0)`$ times the original, so the chi-square cost of this background is at most $`(1-p_0)^{-2}-1=o(e^{-h})`$. The tail used here loses a negligible fraction and (9) still suffices by the triangle inequality on the density differences, decreasing $`c`$ if needed.

### 4. The test criterion for the upper mass bounds

We recall the construction in [U, §§4–6]. In what follows
$$
 \begin{gathered}
     Q(z)=(\Re z)^2/(1+\rho)+(\Im z)^2/s^2,\qquad
     \mathcal C=\{x_1\cosh(\tau+i\theta)\},\\
     H=2N/M=h+\tfrac12\log h+O(1)
 \end{gathered}
$$
with $`N`$ a positive integer. Our entire real tests $`F`$ will always be polynomials times $`e^{-\alpha z^2/2}`$ in the unscaled argument, with $`\alpha`$ as in [U, (13)] and $`\alpha s^2<1`$. They are nonnegative on the real line and satisfy
$$
     |F(\sqrt H\,z)|\le C\exp\{H(1/2+Q(z)/2-c\,{\rm dist}(z,\mathcal C)^2)\}
                                  \quad(z\in\mathbb C).              \tag{10}
$$
All constants in these conditions are uniform in the target point and $`h`$. Put $`f(y)=E F(y+i sZ)`$; then $`\mathcal T f=F`$ and
$$
  \|f\|_{2,\gamma}^2=
       \frac H{\pi\sqrt L}\int_{\mathbb C}|F(\sqrt H\,z)|^2 e^{-H Q(z)}
                                       \,d{\rm area}(z)
                              \le C\sqrt H\,e^H .                    \tag{11}
$$
This uses [U, (4), (17)]. We will need an improvement on the last bound near the major axis endpoint.

Keep $`q=f`$ for $`|y|\le\sqrt{2h}`$ and put $`q=e^h`$ outside. Then
$$
 \begin{split}
   \mathcal T q(\sqrt h\,t)&\ge
       \begin{cases}
            F(\sqrt h\,t),& |t|\le x_3,\\
            \tfrac12 e^h\Pr(|t\sqrt h+s Z|>\sqrt{2h}),&|t|> x_3;
       \end{cases}\\
   E_P q&\le\int F\,d\gamma_\rho+C e^{-h/2}\|f\|_{2,\gamma}+C
                         \quad\text{under the Hellinger budget}.
 \end{split}                                                         \tag{12}
$$
Indeed [U, (19)–(20)] use precisely (10), the imaginary contour shift valid for this class, and $`x_2<x_3`$. This yields the first inequality and $`\|q\|_\infty\le C e^h`$. For the second use [U, (21)] before applying its norm bounds, and
$$
       |E_\gamma(q-f)|\le C e^{-h/2}\|f\|_{2,\gamma}+C,\qquad
       \|q\|_{2,\gamma}\le\|f\|_{2,\gamma}+C e^{h/2}
$$
by the Gaussian tail at the cap. For $`t>x_3`$ the lower bound in (12) grows at least as fast as $`c h^{-1/2}e^{h(1-(\sqrt2-x_3)^2/(2s^2))}`$, whose exponent strictly exceeds $`I(x_2)`$ by [T, (3)–(4)]. Thus it will dominate all targets below, including their polynomial factors.

Set $`\lambda(x)=0`$ for $`x\le x_1`$. Uniformly over $`[0,x_2]`$,
$$
        H\psi(x\sqrt{h/H})=hI(x)+\tfrac12\lambda(x)\log h+O(1).       \tag{13}
$$
In fact $`\psi`$ on the real line has a locally Hölder-$`1/2`$ derivative also at $`x_1`$. The error in the first-order expansion of $`H\psi(x\sqrt{h/H})`$ in $`H`$ is $`O(h(\log h/h)^{3/2})`$, and the first derivative at $`h`$ is $`\lambda(x)`$ by (1). We also use that $`\psi`$ is nondecreasing on $`[0,x_3]`$ with derivative bounded below by a positive constant on $`[x_1/3,x_3]`$, by [U, §4].

### 5. An adjustable positive test on the slit

Use $`w=z/\sqrt L`$. The measure
$$
               d\nu(t)=\frac{\sqrt L}{\pi\rho}\sqrt{a^2-t^2}\,dt,
                                    \qquad -a\le t\le a
$$
has mass $`M`$. As in [U, (13)–(15)] write
$$
     \psi(z)=c_4-\alpha\Re(z^2)/2+\int\log|w-t|\,d\nu(t)
$$
and use consecutive cells $`J_i`$ of equal mass $`M/N`$, of lengths $`d_i`$ and centroids $`t_i`$ under $`\nu`$. In [U] the zeros of the test lay on the slit. Now move them off the segment in conjugate pairs. Put
$$
   F^0(\sqrt H\,z)= e^{H(c_4-\alpha z^2/2)}
                        \prod_{i=1}^N\big((w-t_i)^2+d_i^2\big).
$$
Uniformly in $`z`$ we have
$$
       |F^0(\sqrt H\,z)|\le C e^{H\psi(z)},\qquad
       F^0(\sqrt H\,z)\ge c e^{H\psi(z)}\quad(z\in\mathbb R).          \tag{14}
$$

Here are details of the quadrature estimate including the displacement. As shown in [U, §5], with $`r_i=\min(i,N+1-i)`$,
$$
              d_i\asymp N^{-2/3}r_i^{-1/3},\qquad
                {\rm dist}(w,J_i)\ge c d_i |i-k|^{2/3}
                                    \quad(|i-k|\ge2),                \tag{15}
$$
where $`J_k`$ contains the closest point of the segment to $`w`$. For a cell at distance $`\delta_i\ge 2d_i`$, the logarithm of the modulus of the new pair differs from twice the cell average of $`\log|w-t|`$ by $`O(d_i^2/\delta_i^2)`$: first use Taylor's theorem and the centroid, then bound $`\log|1+d_i^2/(w-t_i)^2|`$. The sum is bounded by (15). There are boundedly many closer cells. On such a cell the log of the pair is at most $`2\log d_i+C`$, and at least $`2\log d_i`$ on the real line. The conditional log average is $`\log d_i+O(1)`$ because the conditional density on the cell is at most $`2/d_i`$ by concavity. This proves (14).

For any nonnegative weights $`\omega_i`$ summing to one define
$$
   A_\pm(w)=\sum_i\frac{\omega_i}{w-t_i\mp i_{\rm c}d_i},\qquad
   F(\sqrt H\,z)=F^0(\sqrt H\,z) A_+(w) A_-(w),                       \tag{16}
$$
where $`i_{\rm c}=\sqrt{-1}`$ distinguishes the imaginary unit from the cell index. Thus $`F`$ is entire with removable singularities understood, and nonnegative on the real line. Outside a fixed sufficiently small tube around the slit in $`z`$-coordinates its modulus is at most $`C e^{H\psi(z)}`$ by (14). Inside the tube it is at most $`C H^2 e^{H\psi(z)}`$. Indeed expand the two sums: every term of the product omits two linear factors from $`F^0`$. In a far cell each omitted factor costs at most $`C/d_i`$ on dividing; in a near cell the same bound per omitted factor follows by keeping only the remaining factors in the upper estimate above. This includes removal of a whole pair. Now $`\min_i d_i\gtrsim H^{-1}`$ by (15).

The slit has positive distance to $`\mathcal C`$. Thus by the uniform quadratic gap [U, (12)] the factor $`H^2`$ in the tube is absorbed, and (10) holds with a smaller $`c`$. Also,
$$
      0\le\int F\,d\gamma_\rho\le C\sqrt H
                              \int_{\mathbb R}|A_+(w)|^2\,dw          \tag{17}
$$
by $`\psi(t)\le t^2/(2\rho)`$ on the real line. These estimates together with (11)–(13) let us localize the cost of the test.

**At or inside the focus.** Take $`0\le x\le x_1`$ and $`r`$ as in (8). Put all weight on the cell containing
$$
                            w_*=\frac{x\sqrt{h/H}}{\sqrt L}.
$$
Then $`d_i\asymp r`$: for a cell on the right half, its left endpoint has distance comparable to $`(r_i/N)^{2/3}`$ from $`a`$, and its right endpoint has comparable distance unless it is the last cell. This follows by integrating the density from $`a`$ as in [U, §5]. Thus $`a-w_*+N^{-2/3}\asymp (r_i/N)^{2/3}`$; a central cell has length comparable to $`1/N`$ as required. The change $`x-x\sqrt{h/H}=O(\log h/h)`$ is $`o(h^{-2/3})`$. Consequently $`\int |A_+|^2=\pi/d_i\le C/r`$ and (12) gives $`E_P q\le C\sqrt h/r`$.

For $`x\le t\le x_3`$, (14), (16) give
$$
               F(\sqrt h\,t)\ge c
                   \frac{\exp\{H\psi(t\sqrt{h/H})\}}{(r+t-x)^2}.
                                                                         \tag{18}
$$
At $`t=x`$ or for $`x\le t\le x+1/h`$ this is at least $`c e^{hI(x)}/r^2`$, by (13) and monotonicity. For $`x\ge x_1/2`$ the same lower bound holds on the whole interval up to $`x_3`$: the increase of the exponential is at least $`e^{c h(t-x)}`$ and $`hr\ge c`$. The cap in (12) handles the rest of that tail. We conclude an upper mass bound $`C\sqrt h\,r e^{-hI(x)}`$ for a point or the short interval, and for the whole tail when $`x\ge x_1/2`$.

When $`x<x_1/2`$, split $`[x,x_1/2]`$ into intervals of length $`1/h`$ starting at $`x`$, shortening the last, and add the bound for $`x_1/2`$. Their aggregate mass, in the variable $`X/\sqrt h`$, is at most
$$
    C h^{-1/2} e^{-hI(x)}
                  \sum_{k\ge0} e^{-c(kx+k^2/h)}
                           \le \frac{C' e^{-hI(x)}}{1+x\sqrt h}
$$
by comparison to a geometric sum or a Gaussian integral. This proves the first line of (2) and its point version.

### 6. Beyond the focus: spread the removed pair

Let $`x_m=(x_1+x_2)/2`$. For $`x_1\le x\le x_m`$ put
$$
             D=x-x_1+h^{-2/3},\qquad
               m=\max(1,\lfloor c_1 N D^{3/2}\rfloor).
$$
Choose a fixed $`c_1>0`$ small enough that $`2m\le N/2`$ eventually, uniformly. In (16) give weight $`1/m`$ to each cell with index from $`m`$ to $`2m-1`$ **counted from the right**, zero elsewhere. Then
$$
       a-t_i\asymp D,\qquad
       d_i\asymp d'=h^{-1} D^{-1/2},\qquad m d'\asymp D .            \tag{19}
$$
These follow from the endpoint estimates in §5, also when $`m=1`$, since the normalized density bound puts the centroid at distance at least $`c d_i`$ from both cell endpoints. In particular $`|t_i-t_j|\ge c d'|i-j|`$ for selected cells.

One cannot just bound the real mean in (17) by averaging the individual squared norms. Instead integrate the products:
$$
  \Re\int_{\mathbb R}
       \frac{dw}{(w-t_i-i_{\rm c}d_i)(w-t_j+i_{\rm c}d_j)}
      =\frac{2\pi(d_i+d_j)}{(t_i-t_j)^2+(d_i+d_j)^2}
      \le\frac{C}{d'(1+|i-j|^2)} .
$$
The identity follows by the single pole in the upper half-plane. Summing with the weights gives $`\int |A_+|^2\le C/(m d')\le C'/D`$. Equations (11)–(12) and (17) give $`E_P q\le C\sqrt h/D`$.

On the other hand, for $`x\le t\le x_3`$ the real $`w=t\sqrt{h/H}/\sqrt L`$ satisfies $`w-t_i\asymp D+t-x`$ for every selected cell: the $`O(\log h/h)`$ contraction is negligible compared to $`D`$. Thus the real parts of the summands before weighting in $`A_+`$ are all at least $`c/(D+t-x)`$, since $`d_i\lesssim D`$. We get the analogue of (18) with $`D`$ in place of $`r`$; by (13) and the exponential increase,
$$
       F(\sqrt h\,t)\ge c D^{-2} h^{\lambda(x)/2}e^{hI(x)}.
$$
Together with (12) this gives $`T_{\rm H}(x,h)\le C h^{\beta(x)}D e^{-h I(x)}`$, as required on this half of the ellipse.

### 7. At the major axis: localize the outer norm

For $`x_m\le x\le x_2`$ set
$$
       m=\max\{1,\lfloor (x_2-x+h^{-1/2})^{-1}\rfloor\}.
$$
Use the original function $`F_H`$ of [U, (15)] with **real** doubled zeros at the cell centroids, not the displaced pairs. With Chebyshev polynomials of the first kind define
$$
      P_m(z)=\frac1{m+1}\sum_{k=0}^m 2 e^{-k\tau} T_k(z/x_1),\qquad
            F(\sqrt H\,z)=F_H(\sqrt H\,z)\,P_m(z)^4 .               \tag{20}
$$
For this final estimate the fourth power can be replaced by many other even powers. Write $`z=x_1\cosh(v+i\theta)`$, $`v\ge0`$. The exact identity
$$
            2 e^{-k\tau} T_k(z/x_1)
                = e^{k(v-\tau+i\theta)}+e^{-k(v+\tau+i\theta)}
$$
gives
$$
      |P_m|\le 2 e^{m(v-\tau)_+},\qquad
          \int_{-\pi}^{\pi}|P_m|^8\,d\theta
                         \le C m^{-1} e^{8m(v-\tau)_+}.              \tag{21}
$$
For the integral use Parseval on the square norm and the supremum on the remaining six powers.

Near $`\mathcal C`$, distance to the ellipse is comparable to $`|v-\tau|`$, and the area element is bounded by $`C\,dv\,d\theta`$. Globally $`(v-\tau)_+\le C\,{\rm dist}(z,\mathcal C)`$, by compactness away from the curve and logarithmic growth of $`v`$ at infinity. Since $`m\le C\sqrt H`$, the quadratic gap of [U, (12), (16)] absorbs the first bound in (21) and gives (10). In a fixed tube around the ellipse, (21) improves (11) by a factor $`1/m`$, using
$$
        \int_{\mathbb R} e^{8m u_+-c H u^2}\,du\le C H^{-1/2}.
$$
Outside the tube the integral in (11), including its prefactor, is at most $`C e^{H-c'H}`$. We obtain
$$
         \|f\|_{2,\gamma}^2\le C\sqrt H\,e^H/m,\qquad
                 \int F\,d\gamma_\rho\le C\sqrt H/m^4 .              \tag{22}
$$
For the real mean, use $`|P_m|\le C/m`$ by geometric summation where $`v\le\tau/2`$. On the remainder of the real line $`\psi(t)-t^2/(2\rho)\le-c(1+t^2)`$ by [U, §4] and compactness, absorbing $`P_m^4`$ with an exponential saving. In particular (12) now gives $`E_P q\le C\sqrt h/\sqrt m`$.

For $`x\le t\le x_3`$, the real point $`t\sqrt{h/H}`$ stays uniformly to the right of the slit, with $`v\ge\tau-C/m`$ by the choice of $`m`$ and $`\log h/h=o(h^{-1/2})`$. Thus $`P_m(t\sqrt{h/H})\ge c`$ by the positive first terms in the identity above. The two-sided estimate off the slit in [U, (16)], monotonicity and (13) give
$$
                  F(\sqrt h\,t)\ge c h^{\lambda(x)/2}e^{h I(x)} .
$$
By (12) this yields
$$
            T_{\rm H}(x,h)\le
                     C h^{\beta(x)}\sqrt{x_2-x+h^{-1/2}}\,e^{-h I(x)},
$$
completing (2), since $`x-x_1+h^{-2/3}\asymp1`$ on this last interval.

The two endpoint corrections therefore come from different parts of the proof. The inner correction is the local scale of the discretized slit measure, with a coherent sum over neighboring poles on its far side. The outer one comes from concentration in the angular variable of the area norm, down to its natural width $`h^{-1/2}`$. These estimates fix orders, not the limiting constant factors or the exact testing risk at a critical multiplier.
