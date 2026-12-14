# A Lamé spectrum for elliptic billiard comparisons
## One common basis for every real rotation number, and dense crossings of the equality curves

*Research draft. Not externally refereed or formally verified. The geometric setting comes from [Which inscribed stars single out an ellipse?](which-inscribed-stars-single-out-an-ellipse.md) ([S]) and [Odd and even Poncelet spectra](odd-and-even-poncelet-spectra.md) ([P]). We give a different spectral proof, valid also at irrational rotations. For strict monotonicity in one parameter we use the scalar Theorem A of [The resonance branches of inscribed stars](the-resonance-branches-of-inscribed-stars.md) ([R]). No priority claim is made.*

> **导读**　给定椭圆，要求另一张凸台沿每个方向的宽度都和它相同。再指定一个转数，比较每步能走出的最大平均弦长。若这一个数也相同，还能不是椭圆吗？
>
> 对每一张非圆椭圆，允许“冒名顶替”的转数可数而稠密。在“轴比、转数”平面里，容许至少四个独立同宽变形方向的点也可数而稠密。这里的转数可以无理，极值由越来越长的闭多边形取极限定义。
>
> 关键是把弦方向方程写成一个酉算子的定点方程。平移坐标后，它的本征基正好来自经典的一隙 Lamé 方程。前面有理转数用到的是有限个点组成的循环；这次完全不需要闭轨。

### 1. The comparison and its equality diagram

Let $`B`$ be a compact convex body with interior in the plane. Its support function is $`h(\theta)`$, in outward direction $`n_\theta=(\cos\theta,\sin\theta)`$. For $`0<p<q`$ let $`L_{p,q}(h)`$ be the maximum perimeter of a closed inscribed polygon with $`q`$ edges and winding $`p`$: increments in any positively oriented period-one boundary parametrization lie in $`[0,1]`$ and sum to $`p`$. Repetitions are allowed. Put
```math
        \mathscr L_\rho(h)=
        \lim_{q\to\infty,\ p/q\to\rho} L_{p,q}(h)/q,\qquad
                         0<\rho<1/2.                               \tag{1}
```
We prove existence below; at rational rotations this is the ordinary marked maximum divided by its number of edges. We take positive lengths, i.e. the opposite sign to the minimal average action for the negative-distance generating function.

For $`0<b<1`$ let $`E_b`$ be the ellipse of semiaxes $`1,b`$, with support $`H(\theta)=\sqrt{\cos^2\theta+b^2\sin^2\theta}`$. We study equality in
```math
       \mathscr L_\rho(h)\ \ge\ \mathscr L_\rho(H)
       \quad\text{if}\quad h(\theta)+h(\theta+\pi)=2H(\theta)
                  \quad\text{for every }\theta.                    \tag{2}
```
In fact there is a sharp oriented linear lower bound with no width restriction, given in (8).

**Theorem A (same widths).** For each $`b\in(0,1)`$ the set of $`\rho\in(0,1/2)`$ for which (2) has an equality case other than translates of $`E_b`$ is countable and dense. It consists of the values of the real analytic functions
```math
 \rho_{n,k}(b),\qquad
 n\ge5\text{ odd},\qquad k=1,\ldots,\lfloor(n-2)/2\rfloor .         \tag{3}
```
Each function increases strictly with positive derivative, and
```math
 \frac{k}{n-1}<\rho_{n,k}(b)<\frac{k+1/2}{n}.
```
Its lower endpoint at $`b=0`$ is $`k/(n-1)`$; its upper endpoint at $`b=1`$ is the corresponding circular Gutkin root, specified in (24). Each active label contributes two independent real analytic support variations modulo translations. Every sufficiently small combination of any finite number of them gives an actual positive-curvature equality table with the same widths. The only ellipse among these tables is the reference one.

The points $`(b,\rho)`$ with **at least two** active labels in (3) form a countable dense subset of $`(0,1)\times(0,1/2)`$. On each individual curve the points of transverse intersection with higher odd labels are dense. Thus at least four real directions occur at these crossings, although outside countably many axis ratios each exceptional rotation has exactly two directions modulo translations. Outside countably many axis ratios all exceptional rotations are irrational as well.

**Theorem B (contact at one mark).** Suppose $`h`$ gives equality in (2) and is not a translate of $`H`$. Then, with the table and the ellipse fixed,
```math
    0<c\,|\rho'-\rho|^2\le
          \mathscr L_{\rho'}(h)-\mathscr L_{\rho'}(H)
                \le C\,|\rho'-\rho|^2                              \tag{4}
```
for all sufficiently close $`\rho'\ne\rho`$. In particular the two average lengths have the same first derivative there. For a fixed nontrivial pair the contact set is locally finite in $`(0,1/2)`$, in contrast to the density in Theorem A when the partner is allowed to vary.

The main operator statement is Theorem C below. It gives the complete equality space as a Hilbert space expansion, without assuming that the active set is finite at every point. Our orientation is fixed by the axes in (2). The theorem uses width information, not a bare value of (1).

**Context.** In the circular case, constant-angle billiards and the Fourier resonance equation are treated by [Gutkin](https://arxiv.org/pdf/1012.2448). [Baranzini, Bialy and Sorrentino, Theorem 4.1](https://arxiv.org/pdf/2509.06915v2) compare a single average action with that of the equal-perimeter disk. For formulas on ellipses and rigidity using a range of rotations see [Bialy, Theorems 2.1 and 2.3](https://arxiv.org/pdf/2209.12765). Here the chord directions have a nonconstant reflection angle in general. The Lamé eigenfunctions themselves are classical; for the theta form compare, for example, [Arancibia et al., equation (2.2)](https://arxiv.org/pdf/1410.3565v3). We prove the link to the boundary equation, including completeness in the norm used, directly.

### 2. Average lengths and the linear comparison

**Existence in (1).** Fix any admissible circuit of type $`(p_0,q_0)`$. Repeat it
```math
        \left\lfloor\min\left(\frac p{p_0},
                         \frac{q-p}{q_0-p_0}\right)\right\rfloor
```
times and pad with increments zero or one. This is feasible because the remaining winding and its complement in the remaining edge count are nonnegative integers. Thus along any sequence approaching $`\rho`$ the lower limit of average maxima is at least
```math
 \min\left(\frac{\rho}{p_0/q_0},\frac{1-\rho}{1-p_0/q_0}\right)
                       \frac{L_{p_0,q_0}(h)}{q_0}.
```
Let the fixed circuits run through a sequence approaching the upper limit, which is finite by the diameter bound. This proves (1). Uniform support convergence to a body with interior gives convergence of (1): translate a common interior point to the origin, use uniform radial convergence from inclusion between homothetic copies, and note that each edge changes by at most twice the radial sup error.

For rational consistency one can sort the vertices. Sort a $`q`$-edge circuit's starting parameters modulo one as $`x_i`$ and extend by $`x_{i+q}=x_i+1`$. Its lifted endpoints are $`x_{\sigma(i)}`$ for an affine permutation satisfying $`\sigma(i+q)=\sigma(i)+q`$ and $`\sum_{i=0}^{q-1}(\sigma(i)-i)=pq`$. Indeed endpoints permute the multiset modulo one and their integer shifts sum to $`p`$. For any adjacent inversion $`\sigma(i)>\sigma(i+1)`$ the four parameters occur in the order
```math
    x_i\le x_{i+1}\le x_{\sigma(i+1)}\le x_{\sigma(i)}\le x_i+1.
```
Exchanging the two endpoints, periodically in the indices, preserves the constraints and cannot shorten the total: the two diagonals of a convex quadrilateral sum to at least the two opposite sides. Ties follow by continuity. The sum of squares of the displacements over one period strictly decreases. We allow a union of circuits during this sorting. The final increasing permutation is $`i\mapsto i+p`$, which gives $`\gcd(p,q)`$ circuits of the reduced type. Repetition gives the reverse bound, proving $`L_{ap,aq}=aL_{p,q}`$ for positive integer $`a`$. Taking multiples gives the rational claim in (1).

**Elliptic parameters.** Use Jacobi parameter $`m`$, not modulus, and the following notation:
```math
 \begin{gathered}
 K=K(m),\quad K'=K(1-m),\quad T=\pi K'/K,\quad \omega=\pi/(2K),\\
 J=2\rho K,\quad A=K-J,\quad j=\pi\rho,\quad \beta=\omega A=\pi/2-j,\\
 b=\operatorname{dn}A,\qquad R=\operatorname{sn}A,\quad
 \lambda=\operatorname{cn}A,\qquad t=\operatorname{sn}J=\lambda/b,
                  \qquad \gamma=mt^2 .                            \tag{5}
```
Here $`K(m)=\int_0^{\pi/2}(1-m\sin^2 v)^{-1/2}dv`$; Jacobi functions have parameter $`m`$. For each fixed $`\rho`$ the equation for $`b`$ has exactly one solution $`0<m<1`$. Indeed $`b^2=1-m\operatorname{sn}^2((1-2\rho)K)`$ decreases with strictly negative derivative, by the increasing normalized quantile of the elliptic integral ([S, §1]). Explicitly the density ratio for a larger parameter over a smaller one is strictly increasing on $`(0,\pi/2)`$, so its normalized internal quantiles increase, and the factor $`m`$ gives strict derivative. The endpoints are $`1,0`$ for $`b`$ in that order: at the thin end the argument tends to infinity, and one can first bound $`\operatorname{dn} A`$ above by $`\operatorname{dn}(C\mid m)`$ for any fixed large $`C`$, with limit $`\operatorname{sech} C`$. Thus $`(b,\rho)`$ and $`(T,\rho)`$ are analytically equivalent coordinates. At fixed $`b`$, increasing $`\rho`$ strictly decreases $`T`$, since at fixed $`m`$ it strictly increases $`b`$.

Put, for $`u`$ of period $`4K`$,
```math
 \begin{gathered}
   D=1-mR^2\operatorname{sn}^2 u,\qquad \nu=\operatorname{dn}u,\qquad
   X=(\operatorname{sn}u,-b\operatorname{cn}u),\\
   n_{\theta(u)}=(b\operatorname{sn}u,-\operatorname{cn}u)/\sqrt D,
       \qquad H=b/\sqrt D,\qquad \theta'_u=b\nu/D,\\
   s=\lambda/\sqrt D,\qquad M=R\nu/\sqrt D,\qquad
   k_* = sM/\theta'_u=\lambda R/b .
 \end{gathered}                                                     \tag{6}
```
The shift $`P`$ acts by $`u\mapsto u+2J`$ in functions; $`\mathcal T`$ is the corresponding lift on normal angles. Write $`\tau_\theta`$ for the counterclockwise quarter turn of $`n_\theta`$. The direction $`w`$ of the chord $`X(u+2J)-X(u)`$ is
```math
 w=(-\operatorname{sn}(u-A),\operatorname{cn}(u-A))
      =M\tau_\theta-s n_\theta
      =M(\mathcal T\theta)\tau_{\mathcal T\theta}
                         +s(\mathcal T\theta)n_{\mathcal T\theta}.   \tag{7}
```
These follow from Jacobi addition at $`u+J`$ and the quarter-period identities; see [DLMF §22.8](https://dlmf.nist.gov/22.8), [§22.4](https://dlmf.nist.gov/22.4). For example the chord is a positive multiple of $`(\operatorname{cn}(u+J),\sqrt{1-m}\operatorname{sn}(u+J))`$ since $`b\,\operatorname{dn}J=\sqrt{1-m}`$.

With $`d\mu=du/(4K)`$ and derivatives in $`\theta`$ in the next display, define
```math
 \begin{split}
 \mathcal A f&=(I+P)(s f')+(I-P)(M f),\\
 \mathcal W_{b,\rho}(h)&=2\int s h\,d\mu
       =\frac{t}{2K}\int_0^{2\pi}
                      \frac{h(\theta)}{\sqrt{1-\gamma\cos^2\theta}}\,d\theta,\\
 \mathscr L_\rho(h)-\mathcal W_{b,\rho}(h)
             &\ \ge\ \frac{\|\mathcal A h\|_{L^2(d\mu)}^2}{2\operatorname{diam} B}.
 \end{split}                                                       \tag{8}
```
Products on the first line are pulled back to $`u`$ before applying $`P`$. The integral identity uses $`1-\gamma\cos^2\theta=\nu^2/D`$.

For a smooth positively curved support put $`X_h=h n+h'\tau`$. Test the orbit polygons for rational steps $`4Kp/q\to2J`$, averaging in the initial $`u`$. Their limiting average edge length is $`\int|P X_h-X_h|\,d\mu`$. For $`v=P X_h-X_h`$, its component perpendicular to $`w`$ is $`\mathcal A h`$ and
$`|v|-w\cdot v\ge|\mathcal A h|^2/(2\operatorname{diam} B)`$. By (7) the mean of $`w\cdot v`$ is $`\mathcal W_{b,\rho}(h)`$. This proves (8); smooth circular convolution followed by adding a small positive constant gives the general case by convergence in $`H^1`$ and uniformly.

**Equality.** Vanishing of the left side of (8) is equivalent to $`\mathcal A h=0`$. We supply the converse even for nonsmooth supports. First, differentiating the first line of (8) distributionally in $`u`$, the terms involving the nonnegative curvature measure $`h+h''`$ are
```math
          (I+P)\left(s\,\theta'_u (h+h'')\circ\theta\right).
```
The displayed density for a measure means its pullback with the indicated Jacobian. Everything else is bounded since $`h,h'`$ are bounded. Thus the sum of these two positive measures has bounded density, and so does each summand. Positivity of $`s,\theta'_u`$ gives $`h\in W^{2,\infty}`$. Adding $`\epsilon H`$ preserves the equation and makes the curvature radius bounded below by a positive constant almost everywhere.

For such a support the parametrization $`X_h`$ is absolutely continuous, with derivative $`(h+h'')\tau`$ almost everywhere, strictly convex and without repeated points modulo a turn. The chords to $`\mathcal T\theta`$ have direction $`w`$, since they are parallel by (8) and the sign is fixed by their initial normal projection. Choose a primitive $`G`$ on the real angle line of $`M(h+h'')`$. Then
```math
    |X_h(v)-X_h(\theta)|-G(v)+G(\theta)\ \le c_h,
                   \qquad\theta\le v\le\theta+2\pi,               \tag{9}
```
with equality on the graph $`v=\mathcal T\theta`$. Indeed the derivative in $`v`$ has the sign of the difference of incoming tangential components for starts $`\theta`$ and $`\mathcal T^{-1}v`$. The component increases strictly with the starting point for fixed $`v`$, as seen by rotating the chord through the successive directions of a strictly convex arc. Equivalently its derivative in the starting angle is positive almost everywhere by the opposite nonzero endpoint tangent projections perpendicular to the chord. Thus the left side increases to the graph then decreases. Its value on the graph is constant by absolute continuity and differentiation using (7) at both ends.

Put $`c_h^*=G(\theta+2\pi)-G(\theta)`$. Summing (9) at any winding gives $`\mathscr L_{\rho'}(h)\le c_h+\rho' c_h^*`$, with equality for $`\rho'=\rho`$: averaging on the graph gives exactly $`c_h+\rho c_h^*`$ because the phase shift is $`2J`$ and the periodic part of $`G\circ\theta`$ cancels. This average is also $`\mathcal W_{b,\rho}(h)`$ by (7). Pass to the limit as $`\epsilon\downarrow0`$; the slope $`c_h^*`$ is linear in the support, and the intercept follows from equality at $`\rho`$. In particular
```math
 \mathcal A h=0\quad\Longrightarrow\quad
       \mathscr L_{\rho'}(h)\le\mathscr L_\rho(h)+(\rho'-\rho)c_h^*
               \quad(0<\rho'<1/2).                                \tag{10}
```
This proves the converse. Applied to $`H`$ it gives (2), since the oriented integral depends only on widths. Conversely any real analytic kernel direction added in sufficiently small amounts to $`H`$ gives exact equality in (8).

### 3. A unitary boundary equation

Pass between a function $`f`$ of the angle and $`v=f\circ\theta`$ of the phase $`u`$. Define the two real-coefficient operators
```math
        T_\pm v=M v\ \pm\ \frac{k_*}{M}\frac{dv}{du},\qquad
        \mathscr U=P T_-T_+^{-1},\qquad
        \mathcal A f=(I-\mathscr U)T_+v.                            \tag{11}
```
Each $`T_\pm:H^1\to L^2(d\mu)`$ is a bounded isomorphism. Indeed solving the first-order equation by an integrating factor gives a unique periodic solution since $`\exp(\mp\int_0^{4K} M^2/k_*)\ne1`$. Its $`H^1`$ bound follows by the same formula. Also
```math
       \|T_+ v\|_2^2-\|T_-v\|_2^2
             =2 k_* \int (|v|^2)'\,d\mu=0,
```
so $`\mathscr U`$ is unitary on the complex Hilbert space. Shifts by $`2K`$ commute with these operators and represent changing $`\theta`$ by $`\pi`$.

The coordinate $`y=u-A`$ is convenient. Under $`T_+`$ the elementary functions $`H,\cos\theta,\sin\theta`$ become
```math
         R\operatorname{dn} y,\quad
           \operatorname{cn} y,\quad \operatorname{sn} y.           \tag{12}
```
In fact $`T_+v=X_f\cdot(-\mathcal J w)`$, with $`\mathcal J`$ the counterclockwise quarter turn. This gives the two translations by (7), and the first formula follows by addition at $`u=y+A`$ in $`X\cdot(\operatorname{cn}y,\operatorname{sn}y)`$. All three eigenvalues are one by (8) or direct substitution.

Use theta functions in radians with nome $`e^{-T}`$, as in [DLMF §20.2](https://dlmf.nist.gov/20.2), [§20.5](https://dlmf.nist.gov/20.5). For every integer $`n\ge2`$, define
```math
 \begin{gathered}
   N=(n-1)/2,\qquad
   -\tfrac12\partial_z\log\vartheta_4(i z)\big|_{z=z_N}=N,
       \quad 0<z_N<T/2,\qquad a_n=T-2z_N,\\
   G_n(y)=e^{in\omega y}\,
          \frac{\vartheta_4(\omega y+i a_n/2)}{\vartheta_4(\omega y)},
           \qquad G_{-n}(y)=\overline{G_n(\bar y)},\\
   \Gamma_n=\arg\vartheta_1(j+i a_n/2),\qquad
   \chi_n=-\exp(2in j+2i\Gamma_n),\qquad \chi_{-n}=\overline{\chi_n}.
 \end{gathered}                                                     \tag{13}
```
The argument is continued from zero imaginary shift at real $`0<j<\pi/2`$. The stationarity equation has a unique root: its left side is
```math
 \sum_{r\ge1}\{ x((2r-1)T-2z)-x((2r-1)T+2z)\},\qquad
                 x(v)=(e^v-1)^{-1}.
```
This follows by the theta product and increases with positive derivative from zero to infinity. In particular $`a_n`$ depends on $`T`$ alone, not on the mark at fixed $`T`$.

**Theorem C (diagonalization).** In the translated variable $`y`$, the three functions (12) and all $`G_{\pm n}`$ form an orthogonal basis of $`L^2(dy/(4K))`$. Each is an eigenfunction of
```math
                        \mathscr H=-\partial_y^2+2m\operatorname{sn}^2 y
                                                                    \tag{14}
```
with $`4K`$-periodic boundary conditions. On $`G_{\pm n}`$ the operator $`\mathscr U`$ in these coordinates acts by $`\chi_{\pm n}`$. In particular, after their respective translations, the unitary operators at **fixed $`m`$** and all $`0<\rho<1/2`$ have a common diagonalization and commute with (14). The common-basis statement keeps $`m`$, not $`b`$, fixed; the reference ellipse changes with the mark.

Consequently all solutions in $`H^1`$ of $`\mathcal A f=0`$ are obtained by applying $`T_+^{-1}`$ to $`L^2`$ expansions on (12) and the precise set of modes
```math
               n\ge2,\quad
               n\rho-\tfrac12+\Gamma_n/\pi\in\mathbb Z             \tag{15}
```
and their conjugates. The centrally odd sector, which is the one for $`h-H`$ in (2), keeps the translations and the odd labels. For any $`f\in H^1`$ we have the Parseval identity
```math
       \|\mathcal A f\|_2^2=
            \sum_{|n|\ge2}|1-\chi_n|^2
                \left|\left\langle T_+v,\frac{G_n}{\|G_n\|_2}
                                     \right\rangle\right|^2        \tag{16}
```
with the same translation understood in the pairing.

### 4. Proof of the diagonalization

**Pole normalization.** Write $`p_*=iK'`$. The multipliers of $`G_n`$ under $`2K,2iK'`$ are $`(-1)^n`$ and
```math
                        d_n=e^{-nT+a_n}\in(e^{-nT},e^{-(n-1)T}).
```
Its only poles are simple at $`p_*`$ modulo these shifts. In the argument $`z=\omega(y-p_*)`$, its expression near $`p_*`$ is a nonzero constant times
```math
                 e^{inz}\frac{\vartheta_1(z+i a_n/2)}{\vartheta_1(z)}.
```
The constant term of this Laurent expansion vanishes, because
```math
            \frac{\vartheta_1'(i a_n/2)}{\vartheta_1(i a_n/2)}=-in. \tag{17}
```
Indeed shift $`-i z_N`$ by $`iT/2`$ in $`\vartheta_1`$, giving a logarithmic derivative of $`-i+\vartheta_4'(-i z_N)/\vartheta_4(-i z_N)=-i-2iN`$. In particular $`G_n(p_*+J)`$ and $`G_n(p_*-J)`$ are nonzero, and (13) gives
```math
                       \chi_n=-\frac{G_n(p_*+J)}{G_n(p_*-J)}.       \tag{18}
```

**The Lamé operator.** The potential of (14) at $`p_*+v`$ is $`2/\operatorname{sn}^2 v=2/v^2+O(1)`$ by the imaginary shift, see [DLMF §22.4](https://dlmf.nist.gov/22.4). Hence $`\mathscr H G_n`$ has at most simple poles there and at the translates: the third-order terms cancel and (17) precludes a second-order term. Its two multipliers are the same as those of $`G_n`$. Subtract a multiple of $`G_n`$ to cancel the residue. The result is entire and $`4K`$-periodic with vertical multiplier $`d_n`$. Its Laurent expansion in $`e^{i\omega y}`$ vanishes since $`d_n\ne e^{-lT}`$ for every integer $`l`$. This proves the eigenfunction assertion. The elementary functions (12) have respective eigenvalues $`m,1,1+m`$ by differentiation.

The eigenvalues are real by integration by parts. Each pair $`G_n,G_{-n}`$ has the same eigenvalue and is linearly independent by the distinct vertical multipliers $`d_n,d_n^{-1}`$. A second-order equation has at most two independent solutions. Different pairs therefore have different eigenvalues, and are disjoint from the elementary ones: the vertical multipliers of the elementary functions belong to $`\{1,-1\}`$, and eigenvectors for distinct multipliers are independent. Integration by parts gives orthogonality for unequal eigenvalues. Within a pair, $`G_n^2`$ has no residues by (17). Integration round a rectangle of horizontal length $`4K`$ and vertical height $`2K'`$ gives
```math
                 (1-d_n^2)\int_0^{4K}G_n(y)^2\,dy=0 .
```
The vertical sides may be chosen away from the poles. This is the required orthogonality within the pair.

For completeness, $`a_n\to0`$ by the defining equation and
```math
                 a_n=2/n+O(n^{-3})                               \tag{19}
```
by (17) and the Laurent expansion of the odd theta logarithmic derivative. Thus $`G_n-e^{in\omega y}=O(1/n)`$ on the real circle, and normalization does not change the order. Map the orthonormal Fourier basis onto these normalized vectors, assigning indices $`0,1,-1`$ to the normalized elementary functions. The resulting isometry is the identity plus a Hilbert-Schmidt operator by square summability of these differences. It is onto by the Fredholm alternative. Equivalently, a nonzero unit vector perpendicular to the range would have pairwise orthogonal forward iterates under the isometry, contradicting compactness of its difference from the identity on those iterates.

**The same basis for the chord equation.** Here is where the billiard enters. For functions $`g,h_*`$ on the $`u`$-circle, the equations $`T_+v=g`$ and $`T_-v=h_*`$ hold for a common $`v`$ exactly when
```math
    (\partial_u-B_+)g+(\partial_u-B_-)h_*=0,\qquad
    B_\pm=M'/M\pm M^2/k_* .                                      \tag{20}
```
Indeed $`v=(g+h_*)/(2M)`$, and (20) is the remaining derivative equation. Take
```math
            g(u)=G_n(u-A),\qquad h_*(u)=\chi_n g(u-2J).
```
We verify (20) directly as a meromorphic identity. The $`B_\pm`$ are elliptic with periods $`2K,2iK'`$, since $`M'/M=\nu'/\nu-D'/(2D)`$ and $`M^2=R^2\nu^2/D`$. Their only poles and residues modulo this lattice are
```math
  \begin{array}{c|rr}
                  &B_+&B_-\\ \hline
    p_*+K         &1&1\\
    p_*+A         &-1&0\\
    p_*-A         &0&-1 .
  \end{array}
```
In fact $`\nu`$ has a simple zero at $`p_*+K`$; $`D`$ has its two simple zeros at $`p_*\pm A`$. At $`p_*+A`$ use $`D(p_*+y)=1-R^2/\operatorname{sn}^2 y`$ and $`\nu^2(p_*+y)=1-1/\operatorname{sn}^2 y`$ to obtain $`\operatorname{res} M^2=-k_*/2`$, with the opposite sign at $`p_*-A`$. At $`p_*`$ the orders cancel.

The finite part of $`B_+`$ at its pole of residue $`-1`$ is zero. To see this without further addition formulas, take the elementary solution $`g=\operatorname{sn}(u-A)`$ from (12) and $`h_*=P^{-1}g`$ in (20). This $`g`$ has no constant Laurent term at $`p_*+A`$ and has nonzero residue, while the second term of (20) is regular there. Hence the finite part must be zero. The same argument at $`p_*-A`$ with the pole of $`P^{-1}g`$ gives the assertion for $`B_-`$. The poles are distinct since $`0<A<K`$.

For our $`G_n`$, (17) now removes all poles in (20) at $`p_*\pm A`$. At $`p_*+K`$ the residue of the sum is
```math
               -G_n(p_*+J)-\chi_n G_n(p_*-J)=0
```
by (18). The sum is entire with vertical multiplier $`d_n`$ and real period $`4K`$, hence zero by the same Laurent argument. This proves $`\mathscr U g=\chi_n g`$. Conjugation on the real circle gives the assertion for $`-n`$. The complete diagonalization, including preservation of the domain of the self-adjoint periodic operator (14), follows. This proves Theorem C. $`\square`$

**A useful form in the original boundary coordinate.** Let $`v_n=T_+^{-1}G_n`$ with the indicated translation, and put $`\xi=\omega u`$. Then, for some nonzero $`c_n`$,
```math
    \sqrt D\,v_n(u)
       =c_n e^{in\xi}\frac{\vartheta_3(\xi+i a_n/2)}{\vartheta_4(\xi)},
             \qquad |c_n|\asymp 1/n.                              \tag{21}
```
Indeed $`\sqrt D\,v_n=D(g+h_*)/(2R\nu)`$. The zeros of $`D`$ remove the poles of $`g,h_*`$, the zero of $`\nu`$ is harmless by (18), and at $`p_*`$ there is at most a simple pole. The multipliers are $`(-1)^n,-d_n`$, as in the quotient in (21). Cancel residues and use the entire-function argument again. The displayed oscillatory function divided by $`\sqrt D`$ has $`H^1`$ norm comparable to $`n`$, by (19) and the smooth nonvanishing leading envelope on the real circle. The isomorphism $`T_+`$ and $`\|G_n\|_2\asymp1`$ give the stated normalization.

### 5. Exact phase order and dense crossings

For $`N=(n-1)/2`$ write $`P_N(T)=-\arg\vartheta_3(\beta+i z_N)`$, continuing from the real argument as in [R]. Then
```math
      \Gamma_n=\beta-P_N(T),\qquad
      \arctan(\tan\beta/n)<\Gamma_n<\beta,\qquad
      \partial_T\Gamma_n<0\quad\text{at fixed }\rho .               \tag{22}
```
Indeed $`\vartheta_3(\beta+i z_N)=e^{T/4-a_n/2-i\beta}\vartheta_1(j+i a_n/2)`$ by the half shifts. There is no ambiguity modulo $`2\pi`$: start at $`j=\pi/2`$ where both arguments are zero, and continue in $`j`$. The inequalities use [R, Theorem A] for the real scalar parameters $`N>0`$, $`0<\beta<\pi/2`$, and the endpoint limits in [S, §6]. In detail $`P_N`$ increases with positive derivative from zero to $`\beta-\arctan(\tan\beta/(2N+1))`$ as $`T`$ increases. Neither this scalar result nor its endpoint calculation requires rational $`\rho`$.

**A second monotonicity.** Put
```math
          F_n(\rho,T)=n\rho-\tfrac12+\Gamma_n/\pi .
```
At fixed $`T`$ this function has strictly positive derivative in $`\rho`$. To prove this, consider $`Y(v)=G_n(p_*+v)`$ on $`0<v<K`$. It satisfies a real scalar Schrödinger equation by (14), with potential $`2/\operatorname{sn}^2 v`$ and real eigenvalue. The function has no zero on this interval by the expression following (14) and the theta zero lattice. Therefore
```math
           \frac{d}{dv}\arg Y(v)
                  =\frac{\operatorname{Im}(\overline{Y(v)}Y'(v))}
                         {|Y(v)|^2}
```
has constant sign or vanishes identically, since the numerator is constant. The phase at $`v=J`$ is $`n j+\Gamma_n`$ plus a constant independent of $`j`$ (the real denominator $`\vartheta_1(j)`$ is positive). It increases in total by $`(n-1)\pi/2`$ between the endpoints: $`\Gamma_n`$ tends to $`\pi/2`$ at $`j=0`$ and zero at $`j=\pi/2`$. These limits follow from the positive imaginary value $`\vartheta_1(i a_n/2)`$ and the positive real value $`\vartheta_1(\pi/2+i a_n/2)`$, with the branch also fixed by (22). Thus the derivative is strictly positive everywhere in the open interval.

Now write $`F_n(\rho,T(b,\rho))`$ as $`\mathcal F_n(\rho,b)`$. Increasing $`\rho`$ at fixed $`b`$ decreases $`T`$, and increasing $`b`$ at fixed $`\rho`$ increases $`T`$. It follows that
```math
                 \partial_\rho\mathcal F_n>0,\qquad
                 \partial_b\mathcal F_n<0.                         \tag{23}
```
At $`\rho=0`$ the limiting value is zero by (22); at $`\rho=1/2`$ it is $`(n-1)/2`$. Hence the positive integer levels $`k<(n-1)/2`$ produce exactly the claimed analytic branches, with positive derivative. Bounds (22) imply $`(n-1)\rho>\mathcal F_n>n\rho-1/2`$, proving the intervals in Theorem A. These intervals also keep a fixed branch in a compact subinterval of $`(0,1/2)`$ up to either limit of $`b`$. The limits of $`P_N`$ in (22), locally uniform in $`\beta`$ by monotonicity and continuity, give
```math
 \lim_{b\downarrow0}\rho_{n,k}(b)=\frac{k}{n-1},\qquad
 \lim_{b\uparrow1}\rho_{n,k}(b)=r,\qquad
          nr-\frac{1}{\pi}\arctan(n\tan(\pi r))=k .                 \tag{24}
```
For uniformity, one can apply the monotone convergence theorem for continuous functions on compact sets to a sequence of endpoint parameters, then use monotonicity to fill the intervals. In (24) the last left side has positive derivative for $`0<r<1/2`$, so the root is unambiguous. It obeys $`\tan(n\pi r)=n\tan(\pi r)`$.

By Theorem C and (8), a same-width equality support not differing from $`H`$ by translation requires at least one active odd label. Conversely each such label produces the two real analytic perturbations from its conjugate pair. Small finite combinations preserve positive curvature. They preserve every width by oddness; an ellipse with the same widths would differ by a translation, which is impossible for a nonzero combination by the direct basis decomposition. Formula (7) and the calibration show that the common next-normal map and the actual reflection directions persist.

**Counting and crossings.** The value intervals in Theorem A imply density for each $`b`$ by taking odd $`n`$ large and $`k/n`$ approaching any prescribed interior point; countability is immediate. Each branch takes a given rational value at most once by (23), giving the countable exception in the statement about irrationality.

Two distinct branches cannot agree identically. If their lower endpoints in (24) differ this is immediate. Otherwise a common upper endpoint $`r`$ would give the same value for
```math
 \frac{\arctan(n\tan(\pi r))-\arctan(\tan(\pi r))}{n-1}
            =\pi\left(r-\frac{k}{n-1}\right)
```
at two different $`n`$. The left side strictly decreases in $`n>1`$, by strict concavity of the arctangent on the positive half-line. Branches with the same $`n`$ and different $`k`$ are already disjoint. Thus the union of all pairwise intersection sets is countable.

To prove transversality for encounters with high labels we use the compact-interior asymptotic
```math
 \begin{gathered}
    \Gamma_n=\frac{D_*(j,T)}{n}+O(n^{-3}),\\
    D_*(j,T)=\partial_j\log\vartheta_1(j)
       =\cot j+2\sum_{l\ge1}
                   \frac{\sin(2j)}{\cosh(2lT)-\cos(2j)}.           \tag{25}
 \end{gathered}
```
The error holds also with first derivatives in $`(j,T)`$, and hence in $`(\rho,b)`$ on compact subsets of the open parameter rectangle. Indeed (17) is locally the inversion of a simple pole at zero, analytic in $`1/n`$ and $`T`$ near each interior $`T`$, with leading (19). Taylor expansion of the imaginary part of $`\log\vartheta_1(j+i a_n/2)`$ gives the first line of (25), and the product gives the second. In particular $`D_*>0`$, with strictly negative $`T`$ derivative.

Fix any one curve and a compact $`b`$ interval with distinct endpoints interior to $`(0,1)`$. Choose $`r`$ strictly between the two values of this curve. For arbitrary large odd $`m'`$ take admissible integers $`k'`$ with $`k'/m'\to r`$. The bounds in Theorem A give $`\rho_{m',k'}(b)\to r`$ uniformly in $`b`$. By (23), (25) and implicit differentiation its slope is $`O((m')^{-2})`$ on the compact interval, whereas the chosen curve's slope has a positive minimum. The two curves consequently cross transversely in the interval for every sufficiently large such $`m'`$. This proves density along every branch. Since the union of branches is dense in the rectangle it proves the two-dimensional density too. Theorem A follows.

**A four-direction example.** The labels $`(5,1)`$ and $`(23,6)`$ meet. At the thin endpoint $`1/4<6/22`$, while at the circular endpoint the root for $`n=5`$ is $`\arctan(\sqrt{5/3})/\pi>2/7>13/46`$, and the root for $`n=23`$ is below $`13/46`$. The first strict bound follows from $`\cos(4\pi/7)=-\sin(\pi/14)>-1/4`$ and the root formula from the quintuple-angle identity. Hence (24) gives a crossing by continuity. A [numerical check](#appendix-numerical-check) gives
```math
               b\simeq0.1779930289315753,\qquad
               \rho\simeq0.2816793731886294 .
```
The four independent directions are guaranteed by the proof, not the decimals. We infer neither irrationality nor uniqueness of this particular crossing from the computation.

The same proof, allowing **all** $`n\ge2`$, describes extra kernel directions in the oriented comparison (8), without the directional-width constraint. The even labels give centrally even perturbations. With a kernel direction outside translations and homothety, the resulting small perturbations need not preserve widths but still attain (8). A similar copy of the reference ellipse with oriented equality must be aligned, by strictness of the integral under rotation of $`H`$ (see [S, §6]), so such a perturbation is not a similar copy. We have not identified all the partners for different marks with one another.

### 6. How the average length touches the comparison

Fix $`b`$ and a kernel support at $`\rho`$ that is not a linear combination of $`H`$ and translations. We prove the following oriented version of (4):
```math
      \mathscr L_{\rho'}(h)-\mathcal W_{b,\rho'}(h)
                         \asymp |\rho'-\rho|^2
                    \qquad (\rho'\longrightarrow\rho).             \tag{26}
```
This uses no simplicity assumption at the equality and no Diophantine condition.

For the upper bound use (10). The affine upper support there touches at $`\rho`$ the smooth function $`\mathcal W_{b,\rho'}(h)`$, which bounds $`\mathscr L_{\rho'}(h)`$ below by (8). The difference of this line and the smooth lower bound has a minimum zero. It is therefore $`O(|\rho'-\rho|^2)`$.

For the lower bound choose a single nonzero coefficient in (16) for an active label at $`\rho`$. With the physical support held fixed, this coefficient is continuous in $`\rho'`$ near $`\rho`$. To compare on a fixed circle use $`\xi=\omega u`$; the angular changes of coordinates are smoothly varying diffeomorphisms with bounded Jacobians and inverses on a compact parameter neighborhood. Approximation by smooth functions in $`H^1`$ gives the required continuity for $`T_+v`$. The eigenfunction for the fixed label varies analytically. By (23), $`|1-\chi_n|`$ for this label is bounded below by a positive constant times $`|\rho'-\rho|`$. Keeping just this term in (16) and applying (8) proves (26).

Under the widths in (2), $`\mathcal W_{b,\rho'}(h)=\mathcal W_{b,\rho'}(H)=\mathscr L_{\rho'}(H)`$ for **every** $`\rho'`$. This proves (4). The contact set is closed within the interval by continuity: (1) and a diagonal choice of approximating fractions give continuity in $`\rho`$ directly. Each contact is isolated by (4), hence the contact set is locally finite. This completes Theorem B. $`\square`$

**Scope.** The density in Theorem A refers to exact, generally different equality bodies as parameters move. It gives no uniform positive stability estimate on the complement. At irrational rotations the eigenvalues in (16) may approach one arbitrarily closely even when none equals one, and a second-order cost for the actual maximum cannot be inferred from that linear fact alone.

### Appendix: numerical check

This standalone Python 3 / mpmath script illustrates the crossing in §5 and checks the displayed eigenfunction relations numerically. It is not used in the proof.

```python
#!/usr/bin/env python3
"""Checks for A Lame spectrum for elliptic billiard comparisons.
Python 3 + mpmath 1.3.0. For reproducibility, not a proof.
"""
from mpmath import mp
mp.dps = 75
pi = mp.pi
I = mp.j
def theta(l,x,T,der=0):
    return mp.jtheta(l,x,mp.exp(-T),der)
def stat(n,a,T):
    return mp.im(theta(1,I*a/2,T,1)/theta(1,I*a/2,T))+n
def phase(n,a,T,rho):
    return n*rho-mp.mpf('.5')+mp.arg(theta(1,pi*rho+I*a/2,T))/pi
def crossing(T,rho,a,c):
    return (stat(5,a,T), stat(23,c,T),
            phase(5,a,T,rho)-1, phase(23,c,T,rho)-6)
T,rho,a,c = mp.findroot(crossing,(1, .281, .35, .085))
assert 0 < c < a < T and max(map(abs,crossing(T,rho,a,c))) < mp.mpf('1e-65')
def geometry(T,rho):
    m = (theta(2,0,T)/theta(3,0,T))**4
    K = mp.ellipk(m)
    w = pi/(2*K)
    A = K*(1-2*rho)
    sn,cn,dn = (lambda y: mp.ellipfun('sn',y,m),
                lambda y: mp.ellipfun('cn',y,m),
                lambda y: mp.ellipfun('dn',y,m))
    return m,K,w,A,sn,cn,dn
print('5:1 and 23:6, T / rho / b:')
*_,A,sn,cn,dn = geometry(T,rho)
print(*(mp.nstr(v,25) for v in (T,rho,dn(A))))
def check(n,a,T,rho):
    m,K,w,A,sn,cn,dn = geometry(T,rho)
    R,lam,b = sn(A),cn(A),dn(A)
    D=lambda u: 1-m*R**2*sn(u)**2
    M=lambda u: R*dn(u)/mp.sqrt(D(u))
    G=lambda u: mp.exp(I*n*w*(u-A))*theta(4,w*(u-A)+I*a/2,T)/theta(4,w*(u-A),T)
    mu=mp.exp(2*pi*I*phase(n,a,T,rho))
    J=2*rho*K
    v=lambda u: (G(u)+mu*G(u-2*J))/(2*M(u))
    k=lam*R/b
    eta=mp.exp(-n*T+a)
    energies=[]
    coeffs=[]
    residues=[]
    for z in ('0.07','0.31','0.73','1.41'):
        u=mp.mpf(z)*K
        energies.append(-mp.diff(G,u,2)/G(u)+2*m*sn(u-A)**2)
        coeffs.append(mp.sqrt(D(u))*v(u)*mp.exp(-I*n*w*u)
                      *theta(4,w*u,T)/theta(3,w*u+I*a/2,T))
        residues.append(M(u)*v(u)+k*mp.diff(v,u)/M(u)-G(u))
        residues.append(G(u+2*I*mp.ellipk(1-m))-eta*G(u))
    err=max([abs(z-energies[0]) for z in energies]
            +[abs(z-coeffs[0]) for z in coeffs]+list(map(abs,residues)))
    assert err < mp.mpf('1e-60')
    print('n / phase / max residual:',n,mp.nstr(phase(n,a,T,rho),19),mp.nstr(err,4))
check(5,a,T,rho)
check(23,c,T,rho)
for n in [2,3,4,7,12]:
    S=mp.mpf('2.37')
    d=mp.findroot(lambda x:stat(n,x,S),2/mp.mpf(n))
    assert 0<d<S
    check(n,d,S,mp.sqrt(2)/5)
```
