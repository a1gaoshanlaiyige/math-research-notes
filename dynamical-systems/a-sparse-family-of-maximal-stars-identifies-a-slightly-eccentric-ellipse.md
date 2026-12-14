# A sparse family of maximal stars identifies a slightly eccentric ellipse
## No reflection of the table or of its width, and no minimum analytic width

*Research draft. Candidate proof using the companion results [A], [C] and [F] specified below. Not externally reviewed or formally verified. No priority claim.*

> **导读**　给定一张有些扁、但离圆不远的椭圆桌。另一张桌子已经足够接近它，只告诉你最长五角星、七角星、九角星……周长中任意无穷多项，两张桌子的这些数都相等。另一张桌子能不能悄悄改掉一边，再靠另一边补偿？
>
> 本文在实解析、具有任意预先指定的正宽度解析带和固定上界的条件下，给出否定答案。桌子和宽度都不用对称。这里每个标号只取一个最大值，不要求见到整族同周长多边形。
>
> 关键是把两种看似相反的变分放在一起算。最长直径处的复圆环有一个负方向；星形多边形在实轨道上的最优二阶改进，正好补它。另有一类扰动在对径点变号，把它放在两条分支上反向改进，就能同时得到对刚体运动取商后的二次距离下界。代价是目前必须把参考椭圆的偏心率限制在一个未显式给出的小区间。

### 1. Results and inputs

Normalize the reference ellipse to semiaxes $`1,b`$ and write
```math
 e=\sqrt{1-b^2}>0,\qquad A=\operatorname{arctanh}e,\qquad
 h_0(x)=\sqrt{\cos^2x+b^2\sin^2x}.
```
Here x is the outward normal angle and $`h_0`$ is the support function. For a convex billiard with support h let $`L_q(h)`$ be the maximal perimeter of an inscribed q-gon with winding $`(q-1)/2`$, for odd $`q\ge3`$. Use lifted positive normal increments in $`[0,2\pi]`$. Define
```math
 \Delta=\liminf_{q\to\infty,\ q\ {\rm odd}} [L_q(h)-L_q(h_0)],\qquad
 d_{\rm iso}=\inf_{\alpha\in\mathbb R,\ c\in\mathbb R^2}
       \|h-h_0(\cdot+\alpha)-c\cdot n_{\cdot}\|_\infty ,
 \quad n_x=(\cos x,\sin x).
```
The latter is the least Hausdorff distance under Euclidean motions, since inequalities of supports are equivalent to inclusions and a reflected ellipse is already a rotated ellipse.

Fix any $`R>0`$ and $`M<\infty`$. Assume the support difference is real on the circle, holomorphic and bounded by M on $`|\Im x|<R`$, and sufficiently small on the real circle. Smallness thresholds and constants may depend on $`e,R,M`$ but never on a subsequence of q. One may first place the table by any Euclidean motion. Its longest diameter is unique and hyperbolic for small enough differences by [A, §1]. At equal lengths align its tips with $`(\pm1,0)`$. Use, after this alignment,
```math
       v=h-h_0,\qquad v(0)=v'(0)=v(\pi)=v'(\pi)=0,\qquad
       \varepsilon=\|v\|_\infty,\quad L=1+|\log\varepsilon|.
```
The aligned differences still have uniform bounds on a fixed positive strip after reducing R as needed, and go to zero with the initial real distance, by [A, (1)]. All estimates involving L are for $`\varepsilon>0`$.

**Theorem 1 (gap at fixed diameter germ).** There is an absolute $`e_0>0`$ such that, for every $`0<e<e_0`$, if the longest diameters have equal lengths and their two-step returns are formally symplectically conjugate, then
```math
                \Delta\ge c\left(d_{\rm iso}^2+
                        \frac{\varepsilon^2}{1+\log L}\right),
                           \qquad c>0 .                              \tag{1}
```
There are no symmetry hypotheses.

**Theorem 2 (sparse maxima).** With the same range of eccentricities and the same neighborhood convention, assume only that along **any unbounded set** of odd q
```math
               L_q(h)-L_q(h_0)=O_D(\exp(-Dq))\qquad(D>0).             \tag{2}
```
Then the two tables are congruent. In particular equality of the indicated maxima suffices. No auxiliary width, diameter or germ data are assumed in Theorem 2.

Indeed $`L_q/q`$ tends to the diameter, by alternating its endpoints with one repeated vertex for the lower bound. Apply [F, Theorem 1] at $`1/2`$, reversing the right neighbors $`(n+1)/(2n+1)`$ to $`n/(2n+1)`$. In the analytic case only a unique maximizing hyperbolic orbit at the central rational is required, not isolated or transverse connections. This gives the common germ required in Theorem 1 and (1) proves the conclusion. The gap (1) itself is **not** a stability estimate from finitely many lengths.

**Precise dependencies.**

* [A] [*A complex annulus from the diameter germ of an elliptic billiard*](a-complex-annulus-from-the-diameter-germ-of-an-elliptic-billiard.md), §§1–7: the analytic and quadratic comparison, its sign decomposition and the calibrated reference polygons.
* [C] [*A coercive real and complex energy for an ellipse of small eccentricity*](a-coercive-real-and-complex-energy-for-an-ellipse-of-small-eccentricity.md), Theorem A and §§3–6: the coercive estimate with its rotation mode.
* [F] [*A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1, for Theorem 2 only.

The data here differ from [Huang, Theorems 1.4 and 12.2](https://arxiv.org/pdf/2610.24848v3): we use neither constant trace at all rational rotations of an interval nor persistence of caustics at a selected family of rotations. For the distinction between maximal marked data and all periodic lengths see [Huang–Kaloshin–Sorrentino, §1](https://arxiv.org/pdf/1603.08838#page=3). We do not treat a circular reference, an arbitrary analytic table as reference, or unmarked lengths. In contrast to [A, Corollary B] we will not need symmetry of the width; in contrast to the wide-strip result used in [A], R is arbitrary.

### 2. A necessary first-order cancellation

Decompose
```math
       v=v_0+w+a,\qquad a(x)=(v(x)-v(x+\pi))/2 ,
```
where $`v_0`$ and w are the even and odd parts under $`x\mapsto-x`$ of the antipodally even component. All three vanish with their first derivatives at both tips. By [A, Theorem A and (1)],
```math
 \|v_0\|_{C^j}\le C_{j,\delta}\varepsilon^{2-\delta},\qquad
 \|v\|_{C^j}\le C_j\varepsilon L^j
                    \quad(\delta>0,\ j\ \text{fixed}).              \tag{3}
```
Write $`\eta=\varepsilon L^{10}`$ for convenience. We may assume $`\Delta\le\varepsilon^2`$, since otherwise (1) follows immediately.

Use
```math
 x(\phi)=\arg(b\cos\phi,\sin\phi),\quad
 D=b^2+e^2\sin^2\phi,\quad S=b/\sqrt D,\quad m=e|\sin\phi|/\sqrt D.
```
On two real copies write
```math
 u=\operatorname{sech} t,\quad p=\tanh t,\quad
 \exp(i\phi_j(t))=(-1)^j(p-i u),\quad x_j=x(\phi_j),\quad
 P(j,t)=(1-j,t-2A),\qquad j=0,1,                                  \tag{4}
```
using P also for pullback. A support function or normal derivative on the copies is evaluated at $`x_j(t)`$; a t derivative will be indicated explicitly. Define
```math
 W(t)=S w(x_0(t)),\quad
 \mathcal M(v)=\frac12\int_0^{2\pi}
             \frac{v(x(\phi))}{\sqrt D|\sin\phi|}\,d\phi .
```
Here W is odd, and w vanishes to third order at the major tips. In particular W and its t derivatives of orders up to three are $`O(\eta u^3)`$; all higher fixed orders also decay cubically with constants depending on the input.

We claim
```math
              \left\|\sum_{j\in\mathbb Z} W(\cdot+2Aj)\right\|_\infty
                       \le C\varepsilon^{31/16}.                   \tag{5}
```
Use the maximizing reference polygons in [A, §7]. Their real parameter satisfies
```math
 \exp(i\phi)=(\operatorname{sn}-i\operatorname{cn})(t\mid m_q),
 \qquad t\longmapsto t+2K_q-2A_q,\qquad
   m_q\uparrow1,\quad A_q=K_q/q\longrightarrow A.
```
The confocal parameter $`\lambda_q`$ tends to b. At any phase keep the normal angles and project the new chords onto the old unit directions. The length difference is bounded below by the sum of $`2(\lambda_q/\sqrt D)v`$ over the polygon. Average this bound at phases $`\tau,\tau+2K_q`$, eliminating a. Index the q vertices by $`|j|\le(q-1)/2`$. Reducing modulo $`2K_q`$ gives arguments $`\tau+2j A_q`$ up to ordering. For $`\tau`$ in a fixed bounded interval these have absolute value at most $`K_q+O(1)`$. By the half-period sign reversal and $`|\operatorname{cn}(t\mid m_q)|\le\operatorname{sech}t`$ on $`[-K_q,K_q]`$, the sums are dominated by a geometric sequence in $`|j|`$, including any terms just outside this interval. Hence
```math
       \Delta\ge 2\sum_{j\in\mathbb Z}
             [W+S v_0(x_0)](\tau+2Aj).
```
The $`v_0`$ sum is $`O(\varepsilon^{31/16})`$ by its vanishing at the tips and (3). Use $`\pm\tau`$ and oddness to obtain (5). This argument uses actual maxima and no differentiability in the competing table.

Choose a smooth even compactly supported $`\chi`$ with translates by $`2A`$ summing to one, by dividing a nonnegative bump positive on $`[-A,A]`$ by its periodization. Put
```math
 W^\circ(t)=W(t)-\chi(t)\sum_{j\in\mathbb Z} W(t+2Aj),\qquad
 G(t)=\sum_{j\ge0} W^\circ(t-A-2Aj),\qquad F=G_t .                    \tag{6}
```
The periodized sum in (5) has $`C^3`$ norm $`O(\varepsilon^{7/4})`$. Indeed in its Fourier series keep frequencies up to $`\varepsilon^{-1/32}`$, using (5) and costing at most $`C\varepsilon^{-4/32}`$, then bound the tail by the $`C^{48}`$ estimate $`O(\varepsilon L^{48})`$ from (3) and geometric decay of derivatives. Consequently $`W^\circ=S w^\circ(x_0)`$ defines a smooth real corrected support variation $`w^\circ`$ with the symmetries of w and
```math
       \|w^\circ-w\|_{C^3}\le C\varepsilon^{7/4}.
```
Indeed the correction is supported off the major tips on the lower half and extends by antipodal periodicity. Now $`W^\circ`$ has zero periodization. Thus G is even, since its expression on the right tail is also $`-\sum_{j\ge0}W^\circ(t+A+2Aj)`$. Write
```math
       G_\pm(t)=G(t\pm A),\quad U=G_++G_-,\quad W^\circ=G_+-G_- .
```
All fixed derivatives of G decay like $`u^3`$, with constants $`C\eta`$ through order three by summing the appropriate tail. In particular [C, (1)] applies directly to F.

### 3. Simultaneous real gains

Use average over the copies and Lebesgue measure in t for norms on (4). Put
```math
         g=(1+P)(S a')+(1-P)(m a),\qquad
         H=(U+ep W^\circ)_t .
```
The function g is odd between the copies and $`|g(j,t)|\le C\eta u`$, by tip alignment and bounded ratios of u under fixed shifts. We will show that, with $`c>0`$,
```math
          2A\Delta\ge 2b\mathcal M(v)+
               \int_{\mathbb R}\frac{H^2}{b^2 u^2}\,dt+
                     c\|g\|_2^2-C\varepsilon^{5/2}.                  \tag{7}
```

**Edge tests.** In the polygons of §2 vary the unit direction of projection for each outgoing chord by a small angular increment $`\zeta`$, specified on the two copies. First use continuous compactly supported fields. At a vertex take the contact maximizing projection against the new incoming direction minus the new outgoing direction. Write $`\zeta_-,\zeta_+`$ for the outgoing and incoming changes at the vertex. Thus in the limit $`\zeta_-=\zeta(j,t)`$ and $`\zeta_+=\zeta(1-j,t+2A)`$. At the reference contacts the incoming and **negative** outgoing directions have angles $`x-\delta,x+\delta`$, respectively, with $`\cos\delta=S`$, $`\sin\delta=-m`$ in the limit. This follows from the unit vectors in [A, §7]; before passage to the limit replace b in the numerator of S by $`\lambda_q`$ and the numerator of m by $`\sqrt{D-\lambda_q^2}`$. Consequently the sum of projections is the sum of the following vertex contributions:
```math
       2\cos\left(\delta+\frac{\zeta_--\zeta_+}2\right)
              h\left(x+\frac{\zeta_-+\zeta_+}2\right).               \tag{8}
```
The chosen normals are admissible for small fields uniformly at large q. Indeed the increment in lifted $`\phi`$ is $`\pi`$ minus the integral of $`\operatorname{dn}`$ over length $`2A_q`$, hence in $`[\pi-2A_q,\pi]`$; take e small enough that $`2A<\pi`$. The derivative $`x_\phi=b/D`$ is uniformly positive, and $`x(\phi+\pi)=x(\phi)+\pi`$. Small bounded changes of consecutive normal angles preserve positive increments less than $`2\pi`$ and preserve winding. Also the cosine in (8) remains positive.

Average the test over starting parameter, so each vertex integral has factor $`q/(4K_q)`$. At each finite q use the two intervals $`[-K_q,K_q]`$ and its translate by $`2K_q`$ for the two copies, translating the field with the interval. Subtract the reference at zero field. The field-dependent change passes to (4) on compact sets, including the incoming shift. The part $`2Sv`$ with no field passes by dominated convergence as in §2. Since $`q/(4K_q)\to1/(4A)`$, the integral with the copy **average** is a lower bound for $`2A\Delta`$, and the term $`2Sv`$ gives $`2b\mathcal M(v)`$.

The linear term in $`\zeta`$ for $`h_0`$ integrates to zero by the original contact and chord equations. Indeed varying an edge direction at fixed vertices gives zero at its unit direction, and the induced contact changes do not affect the first derivative of the maximized projections. For v the mixed term in (8) is
```math
           S v'(\zeta_-+\zeta_+)+m v(\zeta_--\zeta_+).                \tag{9}
```
The quadratic term in the field at $`h_0`$ is
```math
 \tfrac14 S h_0''(\zeta_-+\zeta_+)^2
  +\tfrac12 m h_0'(\zeta_--\zeta_+)(\zeta_-+\zeta_+)
                     -\tfrac14 S h_0(\zeta_--\zeta_+)^2 .
```
All remainders of (8) are bounded by
$`C(\|v\|_{C^2}+|\zeta_-|+|\zeta_+|)(\zeta_-^2+\zeta_+^2)`$.

**Opposite changes.** Split the edge field into its two parities between the copies. There is no mixed term between them in the integrated quadratic part for $`h_0`$. On the odd part (9) integrates to the pairing with g. Thus taking $`\zeta(j,t)=c_0 g(j,t)`$ there, for a sufficiently small fixed $`c_0>0`$, gives at least $`c\|g\|_2^2`$ in the mixed plus quadratic terms, since the latter has absolutely bounded operator norm. Here and below noncompact fields are approached by smooth cutoffs after taking the polygon limit.

**Equal changes.** Use the same change on both copies in the form
```math
       \zeta(j,t)=u(t-A)d(t-A),\qquad
       \zeta_\pm=u_\pm d_\pm .
```
The integrated quadratic term for this field equals
```math
              -\frac{b^2}{4}\int u^2(d_+-d_-)^2\,dt .                \tag{10}
```
For verification, the cross coefficient is $`S(h_0+h_0'')u_+u_-/2=b^2u^2/2`$, since $`h_0+h_0''=D^{3/2}/b`$ and $`u_\pm=bu/(1\pm ep)`$. The constant d direction pairs to zero with every compact variation: a common shift of t keeps the reference edge directions stationary for (8). More explicitly, the negative outgoing direction on copy zero has angle $`\phi_0(t-A)`$ and the incoming one $`\phi_0(t+A)`$ by the hyperbolic addition formulas. The vertex normal is their mean. The first derivative against compact changes vanishes also at every shift by changing variables in the stationarity equation. Differentiating in the shift gives the stated pairing since $`\partial_t\phi_0=u`$. After the cross coefficient matches, the difference from (10) is just an integral of a multiplier times $`d^2`$ by shifting the two diagonal terms. The zero pairing therefore proves (10).

For the mixed term replace $`v_0+w`$ by $`w^\circ`$ for now. Write $`W_c=W^\circ`$. By $`x_{j,t}=bu/D`$, direct substitution in (9) gives
```math
            (W_c)_t(d_++d_-)+(epW_c)_t(d_--d_+).
```
Its integral is $`-\int H(d_+-d_-)\,dt`$, by shifting and $`W_c=G_+-G_-`$. Take
```math
 d_+-d_-=-2H/(b^2u^2)=:J,\qquad
 d(t)=\sum_{j\ge0}J(t-A-2Aj).
```
This is bounded by $`C\eta`$ since $`|J|\le C\eta u`$. It realizes the gain in (7) by completing the square in (10).

For both changes together we have $`|\zeta_-|+|\zeta_+|\le C\eta u`$ and can use cutoffs with the same bound up to constants. All integrated terms pass by domination. The remainder costs $`O(\eta^3)`$, and restoring $`v_0+w`$ in (9) costs at most $`C\eta\varepsilon^{7/4}`$ by (3),(6). This proves (7).

### 4. The complex contribution with its sign retained

Recall the following notation of [A]. Use $`s\in(0,1)`$, $`K=K(s)`$, $`k=2K/\pi`$, $`\lambda^2=b^2+e^2s`$, $`T=B/k`$ as in [C, §1], and $`dI/ds=ek/2`$. Use z as complex cylinder argument of real period $`2\pi`$ and $`\tau`$ for its real part. On $`z=\tau+iT`$ put
```math
      \alpha=x+i y,\quad x=x(\varphi),\qquad
      \sin\varphi=\sqrt s\,\operatorname{sn}(k\tau\mid s),
      \quad \cos\varphi=\operatorname{dn}(k\tau\mid s),\qquad
      \cosh y=\lambda/\sqrt D ,
```
with $`D=b^2+e^2\sin^2\varphi`$. On the other boundary $`\alpha`$ is conjugate. The holomorphic reference angle and its chart are [A, (9)]. Write $`\langle\cdot\rangle`$ for the circle mean in $`\tau`$ and
```math
 \begin{aligned}
 \mathcal V_{v,T}(\alpha)
   &=\sum_{\sigma=\pm}\left\langle
         v_\sigma(\Re\alpha_\sigma)\cosh(\Im\alpha_\sigma)
                      \right\rangle,\qquad v_+(x)=v(x),\
                                      v_-(x)=v(x+\pi),\\
 F_v(s)&=\mathcal V_{v,T}(\alpha),\qquad
 \mathcal M(v)=\int_0^1 l(s) F_v(s)\,ds,\qquad
 l(s)=\frac{K}{\pi\lambda s\sqrt{1-s}} .                              \tag{11}
 \end{aligned}
```
The last identity is [A, (21)]. Denote by $`Q_s`$ the angle Hessian of the reference functional, on real Hilbert traces as in [A, §6]. At $`s>0`$ it is invertible, and positive on the complement of the sector which receives the w response. This exceptional sector is $`(+,-)`$ for the involutions in [A, §6]. The a response lives in the sectors with first sign negative; we call their sum the opposite sector.

For a smooth function $`\omega`$ of the same symmetries as w, denote the unique response by $`B_\omega`$:
```math
      Q_s[B_\omega,Z]=-D\mathcal V_{\omega,T}(\alpha) Z,\qquad
      \mathcal C_s(\omega)=\tfrac12 Q_s[B_\omega,B_\omega].
```
In this section D before a functional denotes the angle differential. Put $`R_0=h_0+h_0''`$, and $`W_\omega=S\omega(x_0(t))`$ on the real line of (4).

**Lemma 1.** With $`E_s`$ from [C, (1)] one has
```math
 \begin{aligned}
 \mathcal C_s(\omega)
    &=\mathcal L_s(\omega)-
                   \partial_I\big[(\lambda/b)^2 E_s(W_\omega)\big],\\
 \mathcal L_s(\omega)
    &=\left\langle \frac{\omega'(x)^2\cosh y}{R_0(x)}
                 +\frac{\omega(x)^2\sinh^2 y}{R_0(x)\cosh y}
                                                  \right\rangle .    \tag{12}
 \end{aligned}
```

*Proof.* Use $`\dot\alpha=\partial_I\alpha(\tau+iT(I),I)`$ for the moving trace derivative and primes on T for I derivatives. On the top write
```math
      d=\omega(x)\cosh y,\qquad
      \beta=\omega'(x)\cosh y-i\omega(x)\sinh y .
```
Then $`d_\tau=\Re(\alpha_\tau\beta)`$ and $`d_I=\Re(\dot\alpha\beta)`$. In [A, (13)] the top residual is $`\beta`$, the lower residual $`-\bar\beta`$. The chart variations $`(U_1,V_1)`$ solve at the top
```math
       \Im V_1=d_\tau,\qquad
       \Im U_1-T'\Re V_1=-d_I ,
```
and are conjugate at the bottom. The boundary solution gives $`B_\omega`$ by differentiating the stationary identity of [A, §2] at fixed T; this uses only the linearized boundary condition and equality of means of holomorphic products. Explicitly the angle is
```math
            B_\omega=\alpha_\tau(U_1-i T' V_1)+\dot\alpha V_1
```
on the top. Here $`d=\sum_{n>0,\ n\ {\rm odd}} d_n\sin(n\tau)`$ by the symmetries. For $`C_n=\coth(nT)`$ the real parts there are
```math
 \Re V_1=\sum n C_n d_n\sin(n\tau),\qquad
 \Re U_1=\sum C_n(\partial_I d_n-nT'C_n d_n)\cos(n\tau).
```
Indeed use the sine and cosine holomorphic modes divided by $`\sinh(nT)`$ to solve for the prescribed imaginary parts. These modes have exactly the required realities under $`z\mapsto\pi-\bar z`$ and there are no constant terms.

Expanding $`\Re(\beta B_\omega)`$, its terms with the two real parts and the extra real shift average to
```math
 \left\langle d_\tau\Re U_1 + d_I\Re V_1+T'd_\tau^2\right\rangle
             =\partial_I\left[\tfrac12\sum n C_n d_n^2\right].
```
The remaining terms are
```math
 d_I\Im(\beta\alpha_\tau)-d_\tau\Im(\beta\dot\alpha)
       =-|\beta|^2(x_\tau y_I-y_\tau x_I)
       =-\frac{|\beta|^2}{R_0\cosh y}
```
by [A, (12)]. Finally $`d=-(\lambda/b) W_\omega`$ in the quarter-period convention of [C]: on $`0<\varphi<\pi/2`$ the real support angle used there is $`x(-\varphi)`$ and $`\omega`$ is odd. Thus the differentiated sum is precisely the energy in (12). The two edges give equal real contributions, and $`\mathcal C_s=-\langle\Re(\beta B_\omega)\rangle`$, proving the formula. $`\square`$

### 5. A local angle measurement and the two ends of the mixture

On a fixed small interval $`\mathcal I=[s_*,2s_*]\subset(0,1)`$ define the translation $`\ell_s`$ by
```math
    a_s=a-\ell_s,\qquad
    \ell_s(x)=a(0)\cos x+c_s\sin x,\qquad
    X_s(\tau)=a_s'(x)\cosh y,\quad\langle X_s\rangle=0 .
```
These equations determine $`c_s`$ since $`x=O(\sqrt s)`$ and $`\langle\cos x\cosh y\rangle>0`$ there. Write
```math
              Z_a^2=\int_{\mathcal I}\langle X_s^2\rangle\,ds .
```

**Lemma 2.** For sufficiently small fixed $`s_*>0`$ and some $`\kappa>0`$ one has
```math
      2b\mathcal M(v)\ \ge\
          2b\int_0^1 l(s)\mathcal C_s(w^\circ)\,ds
                        +c Z_a^2-C\varepsilon^{2+\kappa}.             \tag{13}
```

*Proof.* First we show that on $`\mathcal I`$
```math
       \|D\mathcal V_{a,T}(\alpha)\|_{2,*}\ge c\langle X_s^2\rangle^{1/2}
                                                                         \tag{14}
```
with the dual norm on the opposite sector. A translation has zero differential: its two contributions are opposite real parts of means of the same holomorphic function of the angle. Thus we may use $`a_s`$. The range of x is an interval about zero and $`|x_\tau|\le C\sqrt s`$. Since $`a_s(0)=0`$, integration along a real period gives
```math
   \sup_\tau |a_s(x)|\le C\sqrt s\,\|X_s\|_2,\qquad
   \|a_s(x)\sinh y\|_2\le C s\|X_s\|_2 .
```
Choose a holomorphic trace with real part $`X_s`$ on the top and pure imaginary center values, so that the bottom is minus the conjugate of the top. The mean-zero condition permits this: for each frequency use the hyperbolic sine interpolation from the center. The imaginary part Y on top has norm at most $`\coth(T)\|X_s\|_2`$. The trace has the required reality because $`X_s(\pi-\tau)=X_s(\tau)`$; take the undetermined imaginary constant zero. This trace lies in the opposite sector and the differential evaluated on it is
```math
             2\langle X_s^2+a_s(x)\sinh y\,Y\rangle .
```
Since $`T\to A>0`$, taking $`s_*`$ small in terms of e proves (14).

Now let B denote the change in the critical angle trace of [A, (14)] (not the incomplete elliptic integral). Use $`\ell=1/16`$ as the loss parameter of [A, (19)] and choose $`\gamma>0`$ sufficiently small as there, with $`\gamma<1`$. On the range $`0<s\le 1-\varepsilon^\gamma`$ we have
```math
 \begin{aligned}
 \|B\|_\infty&\le C\varepsilon^{1-\ell},\\
 F_v(s)&=\tfrac12 Q_s[B,B]+O(\varepsilon^{3-3\ell}),\\
 \|B_{\rm sk}-B_w\|_2&\le C\varepsilon^{2-2\ell}.                   \tag{15}
 \end{aligned}
```
Here $`B_{\rm sk}`$ is the exceptional projection. The first two statements are [A, §6]. For the last, on the initial fixed interval use the expansion of stationarity
```math
      Q_s[B,Z]+D\mathcal V_{v,T}(\alpha)Z
                         =O(\varepsilon^{2-2\ell}\|Z\|_2)
```
and the uniform inverse in that sector [A, Lemma 2]. On the rest use [A, Lemma 1] with its quadratic remainder $`O((1-s)^{-N}\eta^2)`$, reducing $`\gamma`$ so $`\gamma N<\ell`$. The linear response projects by symmetry. Thus no inverse for the nearly null positive mode is needed near zero.

On the fixed interval $`\mathcal I`$ let $`B_{\rm opp}`$ denote the **projection of B** to the opposite sector. By stationarity there, (14) and boundedness of $`Q_s`$,
```math
                 \|B_{\rm opp}\|_2\ge c\|X_s\|_2-C\varepsilon^{2-2\ell}.
```
On this compact interval the opposite sector is uniformly positive by [A, Lemma 2] and norm continuity. All other sectors apart from the exceptional one are nonnegative throughout. Since $`Q_s`$ is uniformly bounded even on the varying range by [A, (17)], (15) gives
```math
 F_v(s)\ge\mathcal C_s(w)+c{\bf1}_{\mathcal I}(s)\|X_s\|_2^2
                              -C\varepsilon^{3-3\ell}.              \tag{16}
```

For any smooth $`\omega`$ with the symmetries of w and vanishing first derivative at zero, we have
```math
                |\mathcal C_s(\omega)|
                         \le C s^2\|\omega\|_{C^3}^2\qquad(0<s<1).   \tag{17}
```
Indeed (12) and [C, (8a),(8b)] apply: in angle $`\varphi`$, $`W_\omega`$ and its angle derivative are bounded by $`C\|\omega\|_{C^3}`$ times $`\sin^3\varphi`$ and $`\sin^2\varphi`$ respectively. It vanishes at the other endpoint $`\pi/2`$ by symmetry. The factor K near one is canceled by $`ds/dI=2/(ek)`$. The local term has the same bound. Thus by polarization replacing w by $`w^\circ`$ in the integrated right side of (16) costs at most $`C\eta\varepsilon^{7/4}`$.

Integrate (16) over $`\varepsilon^2\le s\le1-\varepsilon^\gamma`$ against $`2b l(s)`$. The weight has mass $`O(L)`$ there. Below this interval $`|F_v(s)|\le C\eta s`$ by tip alignment. Above it, $`|F_v(s)|\le C\|v_0\|_\infty\le C\varepsilon^{2-\gamma/4}`$ by (3) and [A, (15)]; the weight on this part has mass $`O(\varepsilon^{\gamma/2}L)`$. Use (17) for the omitted parts of the comparison term. This proves (13), for example with $`\kappa=\gamma/8`$. $`\square`$

### 6. Matching the two experiments

For brevity write $`W_c=W^\circ`$, $`\omega=w^\circ`$. The angle derivative of $`\omega(x(\phi))`$ is denoted by $`\omega_\phi`$. We claim
```math
 \begin{aligned}
 2b\int_0^1 l(s)\mathcal C_s(\omega)\,ds
    &=\int_{\mathbb R}
          \left[\omega_\phi^2+
             \frac{e^2u(\sqrt D-u)}{D^2}\omega^2\right]dt
                              -b^{-2}N_e(W_c),\\
 2b\int_0^1 l(s)\mathcal C_s(\omega)\,ds+
                     \int_{\mathbb R}\frac{H^2}{b^2u^2}\,dt
    &= b^{-2}\mathcal J_e(F) .                                       \tag{18}
 \end{aligned}
```
The real functions under the integrals are on copy zero. The notation for $`N_e,\mathcal J_e`$ is exactly [C, (1)], with $`h`$ there denoting $`e^2`$, not the support.

For the first identity substitute (12). The derivative term follows at once from $`dI/ds=eK/\pi`$. For the local term use the quarter-period integral in $`d\varphi/r`$, $`r=\sqrt{s-u^2}`$, $`u=\sin\varphi`$. The mean on that quarter has factor $`1/K`$. Use $`R_0=D^{3/2}/b`$, $`\cosh y=\lambda/\sqrt D`$, $`\sinh^2 y=e^2r^2/D`$ and $`x_\varphi=b/D`$. The two averages needed, with the notation of [C, §3], are
```math
     \mathfrak A_u(1/s)=1/u,\qquad
     \mathfrak A_u\left(\frac{s-u^2}{s\lambda^2}\right)
                         =(\sqrt D-u)/b^2 .
```
The latter follows by partial fractions and $`\mathfrak A_u(\lambda^{-2})=1/\sqrt D`$. Passing to the full line via $`|d\varphi|=u\,dt`$ for positive t and using reflection proves the first identity.

For the second, multiply the local terms by $`b^2`$ and set $`M_t^*=u^{-2}`$ (a weight, not a derivative). Since $`b\omega=\sqrt D W_c`$, the two derivative squares become
```math
   M_t^*\big[((\sqrt D W_c)_t)^2+((U+epW_c)_t)^2\big].
```
Their sum expands to
```math
 M_t^*[(W_c)_t^2+U_t^2+2ep(W_c)_t U_t]
                  +2eU_t W_c+\frac{e^2 u^2}{D}W_c^2 ,
```
using $`D+e^2p^2=1`$. The bracketed part with its weight integrates to $`4\int M_t^* F^2\,dt`$: it is $`2M_t^*[(1+ep)F_+^2+(1-ep)F_-^2]`$, and the two shifted weights add to $`2M_t^*`$ before the factor two. The remaining mass in the first identity of (18) changes $`e^2 u^2 W_c^2/D`$ to $`e^2u W_c^2/\sqrt D`$. This is precisely the positive-side expression in [C, (1)], proving (18).

Equations (7),(13),(18) now give
```math
         2A\Delta\ \ge\ b^{-2}\mathcal J_e(F)
                   +c\big(\|g\|_2^2+Z_a^2\big)-C\varepsilon^{2+\kappa}.
                                                                         \tag{19}
```
Here and henceforth restrict to the range of [C, Theorem A]. Write
```math
             B_*=\left(\mathcal J_e(F)+\|g\|_2^2+Z_a^2\right)^{1/2}.
```
All three terms are nonnegative. We next compare this quantity with the two distances in (1).

### 7. Removing the three rigid directions

**Distance modulo motions.** Let $`F_*=eup/2`$ and let $`\alpha F_*`$ be the orthogonal projection of F on this line in $`L^2(dt)`$. Then $`|\alpha|\le C\eta`$, and [C, Theorem A] gives
```math
    \|F-\alpha F_*\|_2\le C B_*,\qquad
    \|w^\circ-\alpha h_0'\|_\infty\le C B_* .                         \tag{20}
```
Indeed integrating $`F_*`$ over $`[t-A,t+A]`$ gives $`W_*=be^2up/D=S h_0'(x_0(t))`$. Use Cauchy–Schwarz on this fixed-length interval.

Choose $`s\in\mathcal I`$ with $`\|X_s\|_2\le C Z_a`$ and put $`a^\flat=a-\ell_s`$. As in Lemma 2, on an arc $`|x|\le x_*`$ of fixed positive size,
```math
     \|a^\flat\|_\infty+\|(a^\flat)'\|_{L^2(dx)}\le C Z_a .
```
Indeed the ranges of x cover this arc and the derivative $`|x_\tau|`$ is bounded above. Antipodal oddness gives the same estimate on the opposite arc. The field g is unchanged by a translation: for $`\ell=c\cdot n_x`$ the two terms $`S\ell'+m\ell`$ at departure and $`S\ell'-m\ell`$ at arrival sum to zero by the common unit chord direction of the limiting trajectory. Equivalently use the mixed term of the projection test, which is zero pointwise per edge for a translation.

Here is the propagation to the remaining angles. Write $`Y(j,t)=a^\flat(x_j(t))`$, $`D_a=S(a^\flat)'`$. We have
```math
     D_a+mY=g-P(D_a-mY),\qquad Y_t=(x_{j,t}/S)D_a .                 \tag{21}
```
Fix $`T_0`$ large enough that the ends $`|t|\ge T_0`$ are in the controlled arcs. On $`[-T_0-2A,-T_0]`$ the $`L^2(dt)`$ norm of $`D_a`$ is bounded by $`C Z_a`$ since $`x_{j,t}=bu/D`$ has a positive minimum there. On the next interval of length $`2A`$, the right side of the first equation is controlled in $`L^2`$ by $`CB_*`$. The resulting first-order equation for Y from the second equation controls its supremum using the starting value, then controls $`D_a`$ in $`L^2`$. A fixed finite number of repetitions covers $`[-T_0,T_0]`$. Hence $`\|a-\ell_s\|_\infty\le CB_*`$.

Combining with (3),(6),(20) and Taylor expanding $`h_0(x+\alpha)`$ gives
```math
                      d_{\rm iso}\le C(B_*+\varepsilon^{7/4}).       \tag{22}
```

**Cost in the aligned coordinates.** We give details to quantify the effect of tip alignment. For fixed sufficiently small e, a consequence of [C, §§4,6] is
```math
   \left\|\partial_t\left[\exp(t)(W^\circ-\alpha W_*)\right]\right\|_2
                                                     \le C B_* .     \tag{23}
```
Indeed for compact inputs [C, (14),(17)–(19)] imply
$`\mathscr D\le C(\Phi_e+\|F\|_2^2)`$: bound the negative term outside a large fixed interval by a small multiple of $`\mathscr D`$ and inside by splitting at large fixed frequency as in [C, (19)]. This estimate uses no orthogonality and scales by homogeneity. The first inequality of [C, (18)] therefore controls the left side of (23) on an arbitrary input by $`C(\mathcal J_e(F)+\|F\|_2^2)^{1/2}`$. Extend by continuity in $`\mathcal H`$, then use the estimate on $`F-\alpha F_*`$, (20), and the exact null pairing of [C, §5].

Set $`R_1=C_1(1+\log L)`$ with a sufficiently large fixed $`C_1`$. At $`t=R_1`$ the quantity $`\exp(t) W_*(t)`$ is bounded away from zero, whereas $`|\exp(t)W^\circ(t)|\le C\eta\exp(-2R_1)`$. Integrate (23) from zero using oddness and apply (20),(6) to get
```math
       \|w\|_\infty\le C\big(\sqrt{R_1}B_*+
                         \eta\exp(-2R_1)+\varepsilon^{7/4}\big).     \tag{24}
```

For a itself, repeat (21) with $`Y=a(x_j)`$ and $`D_a=S a'`$. Here a and its derivative vanish at the tips. On the negative half-line iterate the first equation $`N=\lceil R_1/(2A)\rceil`$ times. For $`Y_*(t)=\sup_{j,z\le t}|Y(j,z)|`$ this gives
```math
 |D_a(j,t)|\le\sum_{i=0}^{N-1}|P^i g(j,t)|
        +C\exp(t)Y_*(t)+C\eta\exp(t-R_1),\qquad t\le0 .
```
The m terms sum geometrically and the last shifted derivative is bounded by the tip conditions and $`\|a\|_{C^2}\le C\eta`$. On every interval of length $`2A`$ the sum of g terms costs $`C\sqrt N\|g\|_2`$ in $`L^2`$, by Cauchy–Schwarz and disjointness of translates. Integrate $`Y_t`$ from $`-\infty`$ using $`|x_{j,t}/S|\le C\exp(t)`$ and sum these interval bounds. The result is
```math
 Y_*(t)\le C\big(\sqrt N\|g\|_2+\eta\exp(-R_1)\big)
                     +C\int_{-\infty}^t\exp(2z)Y_*(z)\,dz .
```
Gronwall gives the same bound without the integral, up to a constant. On the positive half-line iterate the equation using $`P^{-1}`$ and integrate backwards from $`+\infty`$, replacing $`\exp(t)`$ by $`\exp(-t)`$ and starting the g sum at $`P^{-1}g`$. Thus
```math
             \|a\|_\infty\le C(\sqrt{R_1}B_*+\eta\exp(-R_1)).
```
Since $`\eta=\varepsilon L^{10}`$, (24) and (3) imply $`\varepsilon\le C\sqrt{R_1}B_*`$ after absorbing $`o(\varepsilon)`$ terms.

Finally (22) and the last bound give
```math
        d_{\rm iso}^2+\frac{\varepsilon^2}{1+\log L}\le C B_*^2 .
```
The error $`C\varepsilon^{2+\kappa}`$ in (19) is $`o(B_*^2)`$. This proves (1), hence both theorems. $`\square`$

The restriction on eccentricity enters through [C] and the convenient elementary admissibility bound in §3. No uniform neighborhood as $`e\downarrow0`$ and no sharpness of the double logarithm in the aligned gauge are asserted.
