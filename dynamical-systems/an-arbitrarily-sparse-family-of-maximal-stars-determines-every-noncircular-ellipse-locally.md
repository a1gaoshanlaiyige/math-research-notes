# An arbitrarily sparse family of maximal stars determines every noncircular ellipse locally
## No supplementary measurement, no reflection hypothesis

*Research draft. Candidate proof using the companion manuscripts listed below. Not externally reviewed or formally verified. No priority claim.*

> **导读**　给定一张非圆椭圆桌。任选无穷多个奇数 q，每个 q 只测一个数：沿桌边取 q 个点、绕桌子 $`(q-1)/2`$ 圈的内接星形，周长最大能有多大？本文提出：在指定的解析邻域里，这些数就能认出原来的椭圆。即使所选边数越来越稀，也不用再测桌边总长。另一张桌子不必具有任何对称性。
>
> 证明中，先前的一条路线只适用于偏心率很小的椭圆，另一条能处理任意偏心率，但多用了一条周长信息。这里用后一条路线的对偶流估计，处理前一条路线中出现的更奇异的权。把真正的旋转方向除掉以后，实轨道的两次平移产生了一个带符号的势。关键是把这个势写成一个平方差，并与奇函数的 Hardy 不等式配对。附录的短程序只用整数和分数，核验两个标量估计。
>
> 「局部」要求支撑函数差在任意**事先固定**的正宽复条带上有给定上界，实轴上充分小。并不声称从有限测量恢复桌子，也不声称对圆或一般参考桌成立。

### 1. Results

Fix an ellipse E with semiaxes $`1,b`$, $`0<b<1`$, and write
```math
        h_0(x)=\sqrt{\cos^2 x+b^2\sin^2 x},\qquad
        e=\sqrt{1-b^2},\qquad A=\operatorname{arctanh}e .
```
For a convex table with support H in the outward normal angle x, let $`L_q(H)`$ be the maximum perimeter among inscribed q-gons of winding $`(q-1)/2`$, for odd $`q\ge3`$. Use lifts with successive normal increments in $`[0,2\pi]`$ and total increment $`\pi(q-1)`$; repetitions are allowed.

After a Euclidean placement suppose $`H-h_0`$ is holomorphic with bound M on $`|\Im x|<R`$ and small enough in real supremum norm. Here $`R>0`$ and $`M<\infty`$ are arbitrary and fixed. The threshold may depend on E, R and M. The neighborhood can be taken to consist of positively curved tables with a unique longest diameter up to order and a hyperbolic billiard orbit there, by [A, §1].

**Theorem A.** Suppose on any unbounded set of odd q
```math
      L_q(H)-L_q(h_0)=O_C\big(\exp(-Cq)\big)
                                    \quad\text{for every } C>0 .       \tag{1}
```
Then the two tables are congruent. In particular, equality on the given set suffices. Neither the threshold nor any auxiliary choice of tests depends on the set: there are **no further tests**.

We prove a gap estimate. Put
```math
 \Delta=\liminf_{q\to\infty,\ q\ {\rm odd}}[L_q(H)-L_q(h_0)],\qquad
 d_1=\inf_{\alpha,c}
         \|H-h_0(\cdot+\alpha)-c\cdot n_{\cdot}\|_{H^1(\mathbb S^1)},
 \qquad n_x=(\cos x,\sin x),
```
with $`\alpha\in\mathbb R,\ c\in\mathbb R^2`$. This distance is independent of the chosen placement. For equal longest diameters align their tips with $`(\pm1,0)`$ and write
```math
       v=H-h_0,\qquad \varepsilon=\|v\|_\infty,\qquad
       L=1+|\log\varepsilon| .
```
In expressions containing L we take $`\varepsilon>0`$.

**Theorem B.** If the longest diameters have equal lengths and the two-step returns there are formally symplectically conjugate, then in the specified neighborhood
```math
           \Delta\ge c_E\left(d_1^2+
                  \frac{\varepsilon^2}{1+\log L}\right),\qquad c_E>0 .
                                                                         \tag{2}
```
Constants may also depend on the strip and bound. The germ condition matters in (2); this is not a stability bound from a finite sample.

**Deduction of A.** The limit of $`L_q/q`$ is the longest diameter length by alternating its endpoints and repeating one vertex. By [F, Theorem 1] at the central rational $`1/2`$, reversing the neighbors $`(q+1)/(2q)`$, (1) gives the required common germ. The analytic assertion there needs uniqueness up to shift and hyperbolicity at the central orbit, not isolation or transversality of its connections. Now $`\Delta\le0`$, so (2) forces congruence.

**Scope and dependencies.** For the connection of marked lengths and caustics see [Kaloshin–Sorrentino, pp. 324–325](https://annals.math.princeton.edu/wp-content/uploads/annals-v188-n1-p06-p.pdf#page=10). In contrast with the caustic hypotheses in [Huang, *Interior caustics and rigidity near noncircular ellipses*](https://arxiv.org/abs/2610.24848), we impose no rational foliation conditions on the competitor. We do not use an interior-band classification, nor assume an isospectral deformation between the tables. We rely on the following manuscript inputs:

* [F] [*A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1, only in the deduction of A.
* [A] [*A complex annulus from the diameter germ of an elliptic billiard*](a-complex-annulus-from-the-diameter-germ-of-an-elliptic-billiard.md), §§1–7, including the analytic comparison, through the next input.
* [J] [*A sparse family of maximal stars identifies a slightly eccentric ellipse*](a-sparse-family-of-maximal-stars-identifies-a-slightly-eccentric-ellipse.md), §§2–5 and the propagation argument of §7. We use the comparison before the small-eccentricity coercivity step. The elementary replacement of the chord admissibility bound is given below.
* [P] [*The ellipse locally minimizes perimeter at fixed diameter germ*](the-ellipse-locally-minimizes-perimeter-at-fixed-diameter-germ.md), §§2–3 and the substitutions in (16). We need the dual bound for a moving endpoint, **not** the integrated bound for perimeter, whose weight would be too weak. We use the rotation identity explained in [*A thin marked spectrum for every noncircular ellipse*, §4](a-thin-marked-spectrum-for-every-noncircular-ellipse.md).

These inputs include fixed-e identities and estimates as cited there, in particular the endpoint bound used in [J, (17)]. We need neither the small-e theorem on the completed energy space nor the results on auxiliary finite lists of lengths.

### 2. The comparison to be proved

For calculations below use
```math
 h=e^2,\quad u=\operatorname{sech} t,\quad p=\tanh t,\quad
 D=b^2+h u^2,\quad S=b/\sqrt D,\quad
 x(\phi)=\arg(b\cos\phi,\sin\phi),\quad
 x_0(t)=x(\phi_0(t)),\qquad
 \exp(i\phi_0(t))=p-iu .
```
Subscripts $`\pm`$ on functions of t are shifts by $`\pm A`$. A skew function of the normal angle is odd under $`x\mapsto-x`$ and invariant under $`x\mapsto x+\pi`$.

Here is precisely the input from [J]. We may assume $`\Delta\le\varepsilon^2 L^2`$ since $`\|v\|_{C^1}\le C\varepsilon L`$ by [A, (1)]. In [J, §2] the smaller cutoff $`\varepsilon^2`$ was used only to deduce [J, (5)], unchanged since $`\varepsilon^2 L^2=O(\varepsilon^{31/16})`$. Decompose v into its antipodally odd part a and the remaining skew and even parts $`w,v_0`$, respectively. In the aligned gauge each part vanishes with its first derivative at both tips. With $`\eta_0=\varepsilon L^{10}`$, we have
```math
 \begin{gathered}
    \|v_0\|_{C^1}\le C\varepsilon^{7/4},\qquad
    \|v\|_{C^j}\le C_j\varepsilon L^j
                    \quad(j\ \text{fixed}),\\
    \omega=w^\circ,\qquad
    \|\omega-w\|_{C^3}\le C\varepsilon^{7/4},\qquad
    W=S\omega(x_0(t))=G_+-G_-,\qquad
    H_r=(G_++G_-+epW)_t .                                             \tag{3}
 \end{gathered}
```
The corrected skew function $`\omega`$ is smooth, still vanishing cubically at the tips. The even function G is given by the convergent translate sum of [J, (6)], with derivatives through order three, including order zero, bounded by $`C\eta_0 u^3`$.

For $`0<s<1`$ use elliptic parameter s, not modulus; put
```math
 K=K(s),\qquad l=\lambda^2=b^2+h s,\qquad
 \gamma(s)=\frac1{s\sqrt{l(1-s)}}.
```
Use $`\mathcal C_s`$ for the skew response in [J, (12)], recalled below, and use $`g_a,Z_a`$ for the opposite-sector quantities denoted by $`g,Z_a`$ in [J, §§3,5]. By [J, (7),(13)], for some $`\kappa>0`$,
```math
 \begin{split}
  2A\Delta&\ge \mathcal B(G)+c\big(\|g_a\|_2^2+Z_a^2\big)
                                      -C\varepsilon^{2+\kappa},\\
  \mathcal B(G)&=2b\int_0^1\frac K\pi\gamma(s)
                         \mathcal C_s(\omega)\,ds+
              \int_{\mathbb R}\frac{H_r^2}{b^2u^2}\,dt .
 \end{split}                                                          \tag{4}
```
All uses of [J, §§2–5] hold at fixed $`0<e<1`$ with the following replacement in §3: the normal component at a reference chord endpoint has magnitude $`\lambda_q/\sqrt D\ge b/2`$ for all large q, by $`\lambda_q\to b`$ and $`D\le1`$. Hence the normal increments of the reference polygons stay in a compact subinterval of $`(0,2\pi)`$, since chords tending to the diagonal of a smooth positively curved ellipse make a vanishing normal component. This suffices for the small angular changes in the projection test and for the positivity of the cosine in [J, (8)]. All shift lengths there remain bounded at fixed e.

For clarity, the bound [J, (17)] for the skew inputs used here holds at every such e by [*A thin marked spectrum*, §3, (7),(12)] cited in §1, independently of any interior-band classification. For $`s\ge1/2`$ use the first estimate of (7) there. For $`s\le1/2`$ use (12) there: the angular function $`b\omega(x(\varphi))/\sqrt D`$ and its first $`\varphi`$ derivative are $`O(s\|\omega\|_{C^3})`$ on $`0\le\sin\varphi\le\sqrt s`$ in the first quadrant, by cubic vanishing at the major tip.

The new estimate is
```math
        \mathcal B(G)\ \ge\ c_E \|g'\|_{L^2(\mathbb R)}^2,\qquad
                  G(t)=-\tfrac e2 u(t)g(t).                          \tag{5}
```
The derivative on the right annihilates constants: exactly the rotation mode of this normalization. We will first take any smooth compactly supported even g, defining $`\omega`$ by (3) and skew symmetry. The support is off the tips, and smoothness at the minor endpoints follows from oddness of W in t. We pass to the functions in (3) in §7.

### 3. Removing rotation before differentiating

Write
```math
       V=\tfrac12(g_++g_-),\quad z=\tfrac12(g_+-g_-),\qquad
       f=V-\frac{z}{ep},\qquad \beta=\frac{hp^2}{D}.
```
Here z is odd and f is smooth and even, using the removable value at zero. The identity $`u_\pm=bu/(1\pm ep)`$ gives
```math
       W=\frac{bhup}{D} f,\qquad
       \omega(x_0)=h_0'(x_0) f,\qquad
       G_++G_-+epW=-eb u V .                                         \tag{6}
```
Equivalently use the upper quarter $`\varphi\in[0,\pi/2]`$, with $`u=\sin\varphi`$ and $`p=\cos\varphi`$ for $`t\ge0`$, $`d\varphi=-u\,dt`$. Extend f to the full angular circle by both reflections. Then still $`\omega=h_0'f`$, and $`b\omega(x(\varphi))/\sqrt D=-bh W_* f`$, with $`W_*=\sin\varphi\cos\varphi/D`$. This sign reflects that $`x_0`$ is on the lower half.

We record the features of [P] used here. Put
```math
  \varphi_*=\arcsin\sqrt s,\quad
  r=\sqrt{s-u^2},\quad d\xi=d\varphi/r,\quad
  0\le\xi\le K,\quad B=F(\arcsin e\mid 1-s).
```
Use $`\operatorname{Dir}_s(Y)`$ for the Dirichlet integral of the harmonic function on the rectangle $`(0,K)\times(0,B)`$ with top data Y in the variable $`\xi`$, zero left and bottom values, and zero right normal derivative. Use the associated symmetric polarization for two arguments. For $`Y=b\omega(x(\varphi))/\sqrt D`$, [P, (6)] gives $`\mathcal C_s`$ as a local quadratic term minus
```math
       \frac2{eKb^2}\partial_s(l\operatorname{Dir}_s(Y)).
```
The local term is a potential plus
```math
       \frac{\lambda}{Kb^3}
                \int_0^K D\left(Y_\varphi+\frac{D_\varphi}{2D}Y\right)^2
                   d\xi .
```
Define the nonnegative excess
```math
 \mathcal U(s)=l\big(\operatorname{Dir}_s(W_*f)
                         -\operatorname{Dir}_s(W_*,W_*f^2)\big).
```
By [P, (9),(10),(16)], for $`X=u^2,\ d=D,\ \eta=b/\sqrt d`$ at each angle, let
```math
 \begin{gathered}
    d\mu(y)=\frac{y^2\,dy}{\sqrt{1-(1-\eta^2)y^2}},
 \qquad P_l(y)=\sqrt{\frac{d+(l-d)y^2}{d+(1-d)y^2}},\\
    U_l=\int_0^1 P_l(y)\,d\mu(y),\qquad
    C_l=\int_0^1 P_l(y)\left(1+\frac{l-d}d y^2\right)d\mu(y).
 \end{gathered}
```
The following two estimates use the **same** top data as s varies:
```math
 \begin{split}
  0\le\mathcal U(s)&\le e\int_0^{\varphi_*}
              \frac{u^2 p^2}{d^{3/2}} f_\varphi^2\, r U_l\,d\varphi,\\
  \mathcal U'(s)&\le\frac e2\int_0^{\varphi_*}
              \frac{u^2 p^2}{d^{3/2}} f_\varphi^2\,\frac{C_l}{r}\,d\varphi .
 \end{split}                                                          \tag{7}
```
The second estimate needs the stream-function argument at the moving endpoint in [P, §3]; it is not formal differentiation of the first bound. As in [P], $`\mathcal U(1-)`$ exists and the first upper bound extends there by a limit. For these data, $`\mathcal U`$ is zero near zero and $`|\mathcal U'|\le C K`$ at one by the derivative identity and [P, §2]. In particular the weighted derivative below is integrable.

We claim
```math
 \begin{aligned}
     \frac{\mathcal B(G)}h
       &=\int_{\mathbb R}\left[V'^2-\frac{z^2}h+
                             \beta f'^2\right]dt-\mathcal N,\\
     \mathcal N&=\frac{4be}\pi\int_0^1 \gamma(s)\mathcal U'(s)\,ds ,
 \end{aligned}                                                         \tag{8}
```
where the primes inside the real integral are t derivatives.

Indeed polarize $`\mathcal C_s`$ and subtract
$`\mathcal C_s(h_0',h_0'f^2)`$ from $`\mathcal C_s(\omega)`$. In the difference of local terms only $`(bhW_*)^2 f_\varphi^2`$ survives in place of the square. The integrated contribution, using
```math
         \frac1\pi\int_X^1\frac{ds}{s\sqrt{(s-X)(1-s)}}=\frac1u ,
```
is exactly $`\int_{\mathbb R}\beta f'^2\,dt`$ after multiplication by $`2b/h`$ and the weight $`K\gamma/\pi`$. The difference of Dirichlet terms gives $`-\mathcal N`$ including the factor $`(bh)^2`$.

For the term subtracted, use the pointwise rotation response $`2\mathcal C_s(h_0',Y_1)=F_{\partial_x Y_1}(s)`$ of the marked-spectrum calculation cited in §1, with $`Y_1=h_0'f^2`$. Equivalently the angle response of $`h_0'`$ is the constant $`-1`$. Since $`Y_1`$ vanishes near both major tips, the mixture [J, (11)] yields for its polarized term
```math
     \frac{b}{2h}\int_0^{2\pi}
          \frac{\partial_x(h_0'f^2)}{\sqrt D\,|\sin\varphi|}\,d\varphi
           =-\int_{\mathbb R}\frac{b^2p^2}{D} f^2\,dt .
```
To see this, on the upper quarter use $`x_\varphi=b/D`$, $`(\sqrt D/u)_\varphi=-b^2p/(u^2\sqrt D)`$, $`h_0'=-hup/\sqrt D`$ and integrate by parts. By (6) the real term of (4) divided by h is
$`\int(V'-pV)^2=\int(V'^2+V^2)`$. Finally
```math
 V^2-\frac{b^2p^2}D f^2+\frac{z^2}h
   =\frac1{2e}\left[p(t+A)g_+^2-p(t-A)g_-^2\right]
```
has zero integral by translation. This proves (8).

### 4. The complex loss

We bound
```math
               \mathcal N\le R_*\int_{\mathbb R}\beta f'^2\,dt .       \tag{9}
```
We will give two choices for the coefficient. In the first one write $`t_b=b^2=1-h`$. Then for all e a valid choice is
```math
 R_*=\frac13+h\min\left\{\frac1{12 t_b},\
     \frac16+\frac{\sqrt{16+(3-5t_b/2)^2 h/t_b}-4}{30h}\right\}.       \tag{10}
```
For $`b\le1/4`$ another choice is $`R_*=3/4`$.

**Direct bound.** Fix $`0<u<1`$; use the angle notation of (7). Let $`\mathfrak A`$ denote expectation on $`[X,1]`$ with density $`1/(\pi\sqrt{(s-X)(1-s)})`$. By (7), the ratio to the coefficient of $`f_\varphi^2`$ in $`2\int_0^{\pi/2}\beta u f_\varphi^2\,d\varphi`$ is bounded by
```math
           \eta u\,\mathfrak A\left(\frac{C_l}{s\sqrt l}\right).
```
Here and below interchanges of the nonnegative upper bounds follow by Tonelli. The function $`C_l/\sqrt l`$ is convex in s: the only relevant factor in the integrand is $`(1+(l-d)y^2/d)^{3/2}/\sqrt l`$, the perspective of a convex power. The measure $`u\,d\mathfrak A/s`$ has mass one and mean u. The secant at $`X,1`$ therefore bounds the ratio by
```math
  \frac{\eta}{1+u}\left[
       \int_0^1\frac{d\mu(y)}{\sqrt{d+(1-d)y^2}}
                  +u\left(J_2+\frac{1-d}d J_4\right)\right],
 \qquad J_i=\int_0^1\frac{y^i\,dy}{\sqrt{1-(1-\eta^2)y^2}} .          \tag{11}
```
In particular $`\eta J_i\le1/(i+1)`$. Also
```math
 \frac{\eta}{\sqrt{1-(1-\eta^2)y^2}}
          \le 1-\tfrac12(1-\eta^2)(1-y^2),\qquad
              \eta J_2\le\frac13-\frac{h u^2}{15d}.
```
This follows by taking the square root of $`1-(1-\eta^2)(1-y^2)/(1-(1-\eta^2)y^2)`$.

Subtract 1 from the integrand factor $`1/\sqrt{d+(1-d)y^2}`$ in (11). By convexity in $`y^2`$ the remainder is bounded by $`(1/\sqrt d-1)(1-y^2)`$. With $`\eta(J_2-J_4)\le2/15`$ the total bound becomes
```math
 \frac13+\frac h{15d}\left[
   -u^2+(1-u)\left(3u+\frac{2\sqrt d}{1+\sqrt d}\right)\right]
 \le \frac13+\frac h{12 b^2}
```
since $`1+2u-4u^2\le5/4`$. Alternatively the remainder is at most $`(1-d)(1-y)/y`$, using $`\sqrt{d+(1-d)y^2}\ge d+(1-d)y`$. Integration now costs at most $`(1-d)/6`$ including $`\eta`$. Thus the bound in (11) is at most
```math
      \frac13+h\left[\frac{1-u}6+\frac{3u-4u^2}{15d}\right]
        \le\frac13+h\left[\frac16+\frac{(3-5t_b/2)u-4u^2}{15d}\right].
```
Maximizing the last quotient over $`u\ge0`$, or completing a square, gives the other expression in (10).

**Flat ellipses.** We prove the alternative $`3/4`$ bound. Assume $`b\le1/4`$, and put
```math
    s_c=1-3b^2\ge13/16,\qquad
    \delta=\frac{e u}{\sqrt d},\qquad \delta^2+\eta^2=1 .
```
Notice $`\gamma`$ is increasing on $`[3/4,1)`$, since $`h s/l\le1`$. In the integral of (8), integrate by parts below $`s_c`$, dropping the nonpositive contribution of $`-\gamma'\mathcal U`$ above $`3/4`$. Above $`s_c`$ split off the constant $`\gamma(s_c)`$, canceling the boundary term at $`s_c`$ and leaving $`\gamma(s_c)\mathcal U(1-)`$. Apply (7) to the three resulting terms. At the fixed angle the ratios are bounded by
```math
 \begin{split}
 R_L&=\frac{\eta u}{\pi}\int_X^{3/4}
        [-2\gamma'(s)]_+\,\sqrt{s-X}\, U_l\,ds,\\
 R_M&=\frac{2\eta u}{\pi}\gamma(s_c)\sqrt{1-X}\,J_2,\\
 R_H&=\frac{\eta u}{\pi}\int_{\max(X,s_c)}^1
           \frac{\gamma(s)-\gamma(s_c)}{\sqrt{s-X}}C_l\,ds .
 \end{split}                                                          \tag{12}
```
Take integrals over reversed intervals as zero. With $`l_c=b^2+h s_c`$, the middle term is at most
```math
         \frac{2\delta J_2}{\pi e s_c\sqrt{3l_c}}
                                   \le \frac{13}{25}\delta J_2 .
```
Use $`e\ge\sqrt{15}/4,\ l_c\ge s_c\ge13/16`$.

In the high integral write $`y_c=\sqrt{(1-s)/(1-s_c)}`$. Convexity of $`1/(s\sqrt l)`$ in $`y_c`$ on $`[0,1]`$ gives
$`\gamma(s)-\gamma(s_c)\le(1-y_c)/\sqrt{1-s}`$. Also $`C_l\le J_2+h(s-X)J_4/d`$. Use the full arcsine integral on the first term, and $`\sqrt{s-X}\le1`$ and $`\int_{s_c}^1(1-y_c)ds/\sqrt{1-s}=\sqrt3 b`$ on the second:
```math
     R_H\le \eta u J_2+\frac{\sqrt3}\pi\,\eta^2\delta e J_4
                  \le \eta u J_2+\frac{111}{1000}\eta\delta .         \tag{13}
```

For the low term define for all $`l\ge d`$
```math
 H_l=\int_0^1\frac{y}{\sqrt{1-(1-\eta^2)y^2}}
                        \sqrt{y^2+(1-y^2)d/l}\,dy .
```
Then $`H_l\ge J_2`$ and $`U_l\le\sqrt l H_l`$ in the low integral by $`d+(1-d)y^2\ge y^2`$. Since
```math
  -2\gamma'(s)s^2\sqrt l
   =\frac{3-4s}{(1-s)^{3/2}}-\frac{b^2}{l\sqrt{1-s}}
   \le\frac{77}{25}-\frac{b^2}l
```
(the first term has maximum $`16/(3\sqrt3)`$), the right side is positive and also bounds the positive part. Extend that upper integrand to infinity. The new tail beginning at $`m=\max(X,3/4)`$ is at least
```math
      \frac{\eta u}\pi 2J_2\int_m^\infty\frac{\sqrt{s-m}}{s^2}\,ds
                    =\frac{\eta u J_2}{\sqrt m}\ge \eta u J_2 .
```
This pays for the first term of (13).

For the extended integral use probability measure $`(2u/\pi)\sqrt{s-X}\,ds/s^2`$ on $`[X,\infty)`$. Under $`s=X\sec^2\theta`$ it becomes $`(4/\pi)\sin^2\theta\,d\theta`$, and
```math
        \mathbb E[d/l]=\frac4\pi\int_0^{\pi/2}
                   \frac{\sin^2\theta}{1+\delta^2\tan^2\theta}\,d\theta
                            =\frac1{(1+\delta)^2}.
```
For example use $`v=\tan\theta`$ and partial fractions. Thus $`\mathbb E[b^2/l]=(1-\delta)/(1+\delta)`$. The factors $`77/25-b^2/l`$ and $`H_l`$ are oppositely monotone, so the expectation of their product is no larger than the product of the expectations by integrating the two-point difference product. In $`H_l`$ the measure before the square root has mass $`1/(1+\eta)`$ and normalized mean of $`y^2`$ equal to $`(2+\eta)/(3(1+\eta))`$. By Jensen on the product of the normalized measures, and by Cauchy–Schwarz on the y measure for $`J_2`$,
```math
 \begin{split}
   R_L+\eta u J_2
       &\le\frac{\eta}{2(1+\eta)}
         \left(\frac{77}{25}-\frac{1-\delta}{1+\delta}\right)
         \sqrt{1-\frac{1+2\eta}{3(1+\eta)}
                       \left(1-\frac1{(1+\delta)^2}\right)},\\
    J_2&\le\sqrt{\frac{2+\eta}{3(1+\eta)^3}} .
 \end{split}                                                          \tag{14}
```
Consequently $`R_L+R_M+R_H`$ is at most the first right side of (14) plus
```math
   \frac{13\delta}{25}\sqrt{\frac{2+\eta}{3(1+\eta)^3}}
                       +\frac{111}{1000}\eta\delta .
```
This sum is below $`73/100<3/4`$ by the first elementary check in §6. This completes the proof of (9).

### 5. The real form

Let $`R_*`$ be any admissible coefficient in (9) with $`0<R_*<1`$. Put
```math
   M_0=(A/e)^2,\qquad R_c=\frac{1-b^2 M_0}h,\qquad
   Q=\frac{1-e/A}h,\qquad T=\frac{u^2}D .
```
Define three constants
```math
 U_0=\frac{R_c-R_*}{b^2(1-R_*)A^2},\qquad
 V_0=\frac{2b^2(M_0/3-R_*)}{h(1-R_*)},\qquad
 W_0=2-\frac{5(1-R_*)}{3M_0} .                                       \tag{15}
```
We show that (5) follows if
```math
     U_0,V_0,W_0>0,\qquad 4U_0 W_0>\big[(2Q-V_0)_+\big]^2 .           \tag{16}
```
The existence of a choice satisfying (16) is proved in §6.

There is an exact simplification of the two derivative terms:
```math
 \int(V'^2+\beta f'^2)
     =\frac1{b^2}\int g'^2+
       \int\left[2e T V' z-2b^2\frac{u^2}{D^2}z^2\right] ,             \tag{17}
```
where real integrals in this section run over the whole line. Indeed, with $`m=p'/p`$ one has $`\beta f'^2=(ep V'-z'+m z)^2/D`$. The terms without m, after adding $`V'^2`$, give
$`g_+'{}^2/(2(1+ep))+g_-'{}^2/(2(1-ep))`$. The shifted weights sum to $`1/b^2`$ by hyperbolic addition. For the cross term $`-2mzz'/D`$ integrate by parts on both sides of zero; $`z(0)=0`$ eliminates the boundary term. Now $`m'+m^2=-2u^2`$ gives the potential in (17).

Because $`b^2/D=1-hT`$, the last integral in (17) is exactly
```math
           \int\left[2eT(V'-z/A)z+2hT(T-Q)z^2\right].                \tag{18}
```
This completion uses the finite shift A, not its linearization at $`e=0`$.

By (8),(9), dividing by $`1-R_*`$, we have
```math
 \frac{\mathcal B(G)}{h(1-R_*)}
  \ge\frac1{b^2}\int g'^2+
          \frac{R_*\int V'^2-h^{-1}\int z^2}{1-R_*}
                                  +\text{the integral in (18)} .
```
For the translation-invariant terms, put $`x=A\xi`$ in Fourier frequency $`\xi`$ and $`s_x=\sin(x)/x`$, with the continuous value at zero. The multipliers from $`g'`$ to $`V',z/A`$ are $`\cos x,s_x`$, respectively. The multiplier of the quadratic form is
```math
 \begin{split}
  \frac1{b^2}+\frac{R_*\cos^2 x-M_0 s_x^2}{1-R_*}
     &=h A^2 U_0+\frac{h V_0}{2b^2}\sin^2 x
           +\frac{M_0}{1-R_*}\left(1-\frac{\sin^2 x}3-s_x^2\right).
 \end{split}                                                          \tag{19}
```

The elementary inequality needed here is
```math
            1-\tfrac13\sin^2 x-s_x^2
                             \ \ge\ \tfrac35(\cos x-s_x)^2 .          \tag{20}
```
Multiply the difference by $`15x^2`$. It becomes
$`8x^2-12+(12-2x^2)\cos(2x)+9x\sin(2x)`$. For $`x^2\ge15/4`$ use $`8x^2-12\ge\sqrt{(12-2x^2)^2+81x^2}`$ by squaring. Otherwise its Taylor series starts at $`n=4`$ and is the sum of $`(-1)^n 2(n-2)(n-3)(2x)^{2n}/(2n)!`$. Successive absolute ratios are at most $`12x^2/90\le1/2`$, proving (20).

Apply (20) to (19). The first term gives $`h A^2 U_0\|g'\|_2^2`$, and the second gives $`hV_0\|z'\|_2^2/(2b^2)`$. The last gives at least $`3M_0\|V'-z/A\|_2^2/(5(1-R_*))`$. Completing the square with (18) leaves as a lower bound
```math
  h A^2 U_0\|g'\|_2^2+\frac{h V_0}{2b^2}\|z'\|_2^2
                     +h\int[W_0 T^2-2QT]z^2 .                         \tag{21}
```
Since z is odd,
```math
         \int z'^2\ge 2\int u^2z^2\ge2b^2\int T z^2 .
```
The first inequality is the expansion of $`\int p^2((z/p)')^2\ge0`$ using $`p''=-2u^2p`$ and $`z(0)=0`$. Also $`\|z\|_2\le A\|g'\|_2`$. By (16) the polynomial $`U_0+(V_0-2Q)T+W_0 T^2`$ stays positive for $`T\ge0`$, even after reducing $`U_0`$ by a small fixed positive amount. Reserve that amount of the first term of (21) and use the two bounds on z in the remainder. This proves (5).

### 6. Two one-dimensional checks

We supply a short reproducible certificate below, using rational arithmetic and integer square roots. No quadrature, floating point, or estimate inferred from a sample of parameter values is used.

For (14), on each $`[x,y]=[i/64,(i+1)/64]`$ enclose $`\eta=\sqrt{1-\delta^2}`$ by $`v\le\eta\le w`$. Use w for $`\eta/(1+\eta)`$, v for $`(1+2\eta)/(3(1+\eta))`$, y for both positive prefactors in $`\delta`$ and for the parenthesis increasing in $`\delta`$, and x for $`1-(1+\delta)^{-2}`$. The bound on $`J_2`$ decreases in $`\eta`$. This gives the first loop.

We next check (16). Write $`t_b=1-h`$ and
```math
 \begin{gathered}
   L_0=A/e=\sum_{j\ge0}\frac{h^j}{2j+1},\qquad
   M_0=L_0^2=\sum_{j\ge0}m_j h^j,\qquad
   m_j=\frac{1}{j+1}\sum_{i=0}^j\frac1{2i+1},\\
   a_0=(L_0-1)/h,\quad d_0=(M_0-1)/(3h),\quad
   c_0=(R_c-1/3)/h=\sum_{j\ge0}(m_{j+1}-m_{j+2})h^j .
 \end{gathered}
```
The convolution formula is by partial fractions and $`m_j`$ decreases from 1. In particular all four series $`a_0,M_0,d_0,c_0`$ have coefficients in $`[0,1]`$. For $`R_*=1/3+h r_0`$, put $`w_0=2/3-h r_0`$. Then
```math
     Q=\frac{a_0}{1+h a_0},\qquad
     U_0=\frac{c_0-r_0}{t_b M_0 w_0},\qquad
     V_0=\frac{2t_b(d_0-r_0)}{w_0},\qquad
     W_0=2-\frac{5w_0}{3M_0}.                                        \tag{22}
```

Use intervals $`[i/1000,(i+1)/1000]=[l_-,l_+]`$ up to $`24/25`$. For $`i<938`$ take $`r_0`$ to be the upper bound computed for the minimum in (10) at $`l_+`$, allowing omission of the second expression when $`l_+<1/2`$. This is valid throughout the interval: both alternatives before taking the minimum are nondecreasing, the second by its representation as a maximum in §4 (the maximizing u may be restricted to $`0\le u\le3/4`$, where $`d=1-h+hu^2`$ decreases and the numerator increases). For $`i\ge938`$ take $`r_0=(5/12)/l_-`$, giving $`R_*\ge3/4`$ where $`b\le1/4`$. Increasing $`R_*`$ preserves (9). These choices give $`0<w_0\le w=2/3-l_- r_0`$: the code also checks positivity using $`l_+`$.

In (22) bound series from below at $`l_-`$, from above at $`l_+`$. For a lower bound use the first N coefficients rounded down at scale S and round down each Horner step at the same scale. The accumulated error on retained terms is at most $`2N/S`$. The rest is at most $`l_+^N/(1-l_+)`$. Thus q in the code is an upper bound on Q, and U,V,W are positive lower bounds in (22); positivity of their numerators is checked in the same test.

Finally at $`h=24/25`$ the calculation gives $`4<M_0<11/2`$. Since $`M_0`$ increases and $`t_b M_0`$ decreases by the same series, on $`24/25\le h<1`$ choose $`R_*=3/4`$ and use
```math
     V_0>0,\qquad W_0\ge 2-\tfrac5{48},\qquad
     U_0=\frac{1-t_b M_0-3h/4}{t_b M_0 h/4}
             \ge\frac{1-11/50-3/4}{11/200}=\frac6{11}.
```
Thus $`U_0 W_0>1`$ and $`0<Q<1`$ (since $`1<L_0<1/(1-h)`$), proving (16) on this last interval as well.

### 7. The geometric gap

For G in (3), $`g=-2G/(eu)`$ and its derivatives through order three are $`O(\eta_0 u^2)`$. Cut it off by even translates of a smooth transition, preserving these bounds uniformly and agreeing with g on successively larger centered intervals. In terms of $`\omega`$ the corresponding functions converge in $`C^1`$ with bounded $`C^3`$ norms: t derivatives of W through order three are $`O(\eta_0 u^3)`$, each angle derivative costing at most one power of $`1/u`$ since $`|x_{0,t}|=bu/D`$. All cutoffs vanish near the tips. The real term in (4) and the right side of (5) pass to the limit directly. At fixed s the skew response is continuous for $`C^1`$ convergence by the bounded inverse at that s. The bound $`|\mathcal C_s|\le C s^2\|\omega\|_{C^3}^2`$ from [J, (17)] is integrable with the weight in (4), so (5) follows for the original G.

Put
```math
    B_*=\big(\|g'\|_2^2+\|g_a\|_2^2+Z_a^2\big)^{1/2},\qquad
    \alpha=g(0).
```
We have $`|\alpha|\le C\eta_0`$ and
```math
       |g(t)-\alpha|\le \sqrt{|t|}\,B_*,\qquad
       \|\omega-\alpha h_0'\|_{H^1(\mathbb S^1)}\le C B_* .            \tag{23}
```
Indeed for constant g equal to $`\alpha`$ the shift difference in (6) is the rotation response. After subtracting it, W and its first t derivative are bounded by
```math
      C u(t)\left((1+\sqrt{|t|})B_*+
                    |g'(t+A)|+|g'(t-A)|\right).
```
Here the shifts have fixed length and $`u_\pm/u`$ stays bounded. The change from W to support divides by S, bounded away from zero with bounded reciprocal derivative. The $`L^2(dx)`$ cost of the normal-angle derivative uses weight $`1/|x_{0,t}|\le C/u`$ on the squared t derivative, proving (23) by antipodal symmetry.

For the opposite part a we recall explicitly the estimates of [J, §7] that we use:
```math
     \|a-\ell\|_{H^1(\mathbb S^1)}\le C B_*,
       \qquad
     \|a\|_\infty\le C\big(\sqrt{R_1}\,B_*+\eta_0\exp(-R_1)\big),\quad
             R_1=C_1(1+\log L)                                       \tag{24}
```
for some translation $`\ell=c\cdot n_x`$ and large fixed $`C_1`$. The first estimate retains the derivative control in that proof. To specify the argument, take $`\ell=\ell_s`$ on a slice in the fixed interval of [J, §5] with $`\|X_s\|_2\le C Z_a`$. This controls $`a-\ell`$ in supremum and its derivative in $`L^2(dx)`$ on fixed arcs about the two tips, by the bounded speed of the angle on the slice. On the two copies $`x_j=x_0+j\pi`$, with $`P(j,t)=(1-j,t-2A)`$ also denoting pullback, put $`Y=(a-\ell)(x_j)`$ and $`D_a=S(a-\ell)'(x_j)`$. Then
```math
         D_a+(eu/\sqrt D)Y=g_a-P(D_a-(eu/\sqrt D)Y),\qquad
         Y_t=(x_{j,t}/S)D_a .
```
Here translations contribute zero to $`g_a`$. Propagating the scalar equation for Y in steps of length $`2A`$ across the remaining compact t interval controls Y in supremum and $`D_a`$ in $`L^2(dt)`$, hence gives the claimed $`H^1`$ control. The second estimate is the aligned estimate of [J, §7]: use the same recurrence without subtracting a translation and iterate from the two ends for $`\lceil R_1/(2A)\rceil`$ steps. Its proof uses only $`\|g_a\|_2`$, tip vanishing and the $`C^2`$ bound of a, at fixed A. In particular neither estimate uses a small-e coercivity result.

Now (23),(24),(3) and Taylor expansion of $`h_0(\cdot+\alpha)`$ in $`H^1`$ give
```math
       d_1\le C(B_*+\varepsilon^{7/4}+\eta_0^2).
```
Also $`|\alpha|\le\sqrt{R_1}B_*+C\eta_0\exp(-2R_1)`$ by applying (23) to g at $`t=R_1`$. Sobolev embedding on the circle, (23),(24) and (3) therefore imply $`\varepsilon\le C\sqrt{R_1}\,B_*+o(\varepsilon)`$. Absorb the last term. We obtain
```math
       d_1^2+\frac{\varepsilon^2}{1+\log L}\le C B_*^2.
```
The error in (4) is $`o(B_*^2)`$, and (5) now proves Theorem B and hence Theorem A. $`\square`$

### Appendix. Exact certificate for §6

Python 3, standard library, assertions enabled. This verifies only the elementary scalar inequalities described in §6; it is not a formalization of the argument.

```python
from fractions import Fraction as F
from math import isqrt

def root(x):
    n=10**8
    return F(isqrt(int(x*n**2)),n)

def up(x):
    return root(x)+F(1,10**8)

for i in range(64):
    x,y=F(i,64),F(i+1,64)
    v,w=root(1-y*y),up(1-x*x)
    q=(1+2*v)/(3*(1+v))
    r=w/(2*(1+w))*(F(77,25)-(1-y)/(1+y))*up(1-q*(1-1/(1+x)**2))
    r+=F(13,25)*y*up((2+v)/(3*(1+v)**3))+F(111,1000)*y*w
    assert r<F(73,100), (i,float(r))

# (L-1)/h, M, (M-1)/(3h), (C-1/3)/h
N=180
S=10**14
m=[sum(F(1,2*j+1) for j in range(k+1))/(k+1) for k in range(N+2)]
polys=[[F(1,2*j+3) for j in range(N)],m[:N],
       [m[j+1]/3 for j in range(N)],[m[j+1]-m[j+2] for j in range(N)]]
floors=[[int(S*x) for x in p[::-1]] for p in polys]

def lower(k,n,p):
    a=0
    for c in p:
        a=c+a*k//n
    return F(a,S)

for i in range(960):
    j=i+1
    lo,hi=F(i,1000),F(j,1000)
    if i>=938:
        r=F(5,12)/lo
    else:
        t=1-hi
        r=F(1,12)/t
        if hi>=F(1,2):
            r=min(r,F(1,6)+(up(16+(3-5*t/2)**2*hi/t)-4)/(30*hi))
    a,m0,d,c=[lower(i,1000,p) for p in floors]
    tail=F(2*N, S)+hi**N/(1-hi)
    z=lower(j,1000,floors[0])+tail
    M=lower(j,1000,floors[1])+tail
    q=z/(1+lo*a)
    w=F(2,3)-lo*r
    U=(c-r)/((1-lo)*M*w)
    V=2*(1-hi)*(d-r)/w
    W=2-5*w/(3*m0)
    assert F(2,3)-hi*r>0 and w>0 and min(U,V,W)>0 and 4*U*W>max(2*q-V,0)**2,(i,float(r),float(U),float(V),float(W),float(q))

assert lower(960,1000,floors[1])>4 and M < F(11,2)
print("all checks passed")
```
