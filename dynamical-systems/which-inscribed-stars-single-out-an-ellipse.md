# Which inscribed stars single out an ellipse?
## An anisotropic width inequality, sharp stability, and exceptional billiards

*Research draft. Not externally refereed or formally verified.*

> **导读**　拿一个凸形，沿各个方向量宽度，按指定的权重求平均。固定这个平均数后，往里画周长尽量长的五角星。什么形状能让这个“最长周长”尽量小？
>
> 对下文的一整族权重，答案是唯一的椭圆。顶点数可以换成任意奇数，但连线要取最高绕数。把七个顶点按隔两个点连起来（绕三圈），就能认出椭圆；若按隔一个点连（绕两圈），则存在非椭圆和椭圆**沿每个方向宽度都相同，最长周长也相同**。这种例子可以任意接近相应的椭圆，甚至保留整族轨道的反射方向。
>
> 区别来自一个精确的共振条件。最高绕数给出的相位区间太短，容不下第一个非零格点。其他绕数都能容下，且能构造出无穷多种例外的椭圆。这里额外用了一个宽度数据，不声称从单个长度就能还原一般桌子。

### 1. The extremal problem

Let $`B`$ be any compact planar convex body with interior, and $`h(\theta)`$ its support function in direction $`n_\theta=(\cos\theta,\sin\theta)`$. For $`0\le\gamma<1`$ set
```math
 \overline W_\gamma(h)
   =\frac1{4K(\gamma)}\int_0^{2\pi}
       \frac{h(\theta)}{\sqrt{1-\gamma\cos^2\theta}}\,d\theta,
 \qquad
 W_\gamma(B)=\max_\psi \overline W_\gamma(h(\cdot+\psi)).              \tag{1}
```
Here $`K(m)=\int_0^{\pi/2}(1-m\sin^2 x)^{-1/2}\,dx`$ uses the elliptic **parameter**. The integral in (1) averages the half-width $`(h(\theta)+h(\theta+\pi))/2`$; it is translation invariant. Maximizing over the orientation makes $`W_\gamma`$ Euclidean invariant. At $`\gamma=0`$ this is the perimeter divided by $`2\pi`$.

For relatively prime $`0<p<q/2`$ write $`L_{p,q}(B)`$ for the greatest perimeter of an inscribed polygon of $`q`$ edges winding $`p`$ times. Precisely, in any positive period-$`2\pi`$ boundary parametrization the consecutive lifted increments belong to $`[0,2\pi]`$ and sum to $`2\pi p`$. We allow repeated vertices. Throughout, $`q\ge3`$ is **odd**. A *highest star* means $`p=(q-1)/2`$.

The following prescription specifies the reference ellipse and the sharp constant. Choose the unique $`0\le m<1`$ such that
```math
 K=K(m),\qquad J=\frac{2pK}{q},\qquad
 t=\operatorname{sn}(J\mid m),\qquad \gamma=mt^2.
```
Set
```math
 b^2=\frac{1-m}{1-mt^2},\qquad
 E:\ x^2+y^2/b^2\le1,\qquad H=h_E,\qquad
 C_{p,q}(\gamma)=\frac{2t K(\gamma)}{K(m)}.                           \tag{2}
```
Indeed $`\arcsin t`$ is the $`2p/q`$ quantile of the normalized density $`(1-m\sin^2 x)^{-1/2}`$ on $`[0,\pi/2]`$. Increasing $`m`$ strictly increases that quantile by the strictly increasing ratio of the densities. As $`m\uparrow1`$ the mass concentrates at $`\pi/2`$. This proves the asserted parametrization.

**Theorem 1 (one width and one star).** For every such $`p,q,\gamma`$,
```math
 \frac{L_{p,q}(B)}{q}\ \ge\ C_{p,q}(\gamma) W_\gamma(B),             \tag{3}
```
with equality for $`E`$ and its similarities. For a highest star these are the only equality cases. In fact, for a highest star there is $`c=c(q,\gamma)>0`$ such that
```math
 \frac{L_{p,q}(B)}q-C_{p,q}(\gamma)W_\gamma(B)
 \ \ge\ \frac{c}{\operatorname{diam} B}
 \inf_{\psi,\ x\in\mathbb R^2}
 \left\|h(\cdot+\psi)-x\cdot n_{\cdot}
       -\frac{W_\gamma(B)}{W_\gamma(E)} H\right\|_{H^1(\mathbb S^1)}^2.       \tag{4}
```
The angle $`\psi`$ is real. One may take it to be any maximizing angle from (1) and infimize only over $`x`$. Neither the quadratic power (at fixed size) nor the Sobolev order can be improved, even locally among analytic positive-curvature bodies of the same directional widths as $`E`$.

**Theorem 2 (the sharp distinction).** For each of the other reduced fractions $`0<p/q<1/2`$ with odd $`q`$, the exceptional $`\gamma\in(0,1)`$ at which (3) has additional equality cases form an infinite set, locally finite in $`[0,1)`$ and accumulating at $`1`$. At infinitely many of these parameters there is a real two-parameter family of strictly convex analytic nonellipses arbitrarily close to $`E`$, with

* the **same width in every direction** as $`E`$,
* the **same** $`L_{p,q}`$ as $`E`$,
* the same incoming and outgoing chord directions as functions of the boundary normal on a full maximizing family, and the same next-normal map there.

This last statement does not assert that the lines, or the planar caustic they envelop, stay in the same positions. Away from the exceptional parameters (4) holds, with a constant depending also on $`p`$. An exact criterion and multiplicity formula are in §6.

The proof separates three issues. A calibrated family of test polygons gives a nonnegative deficit controlling the failure of parallel chords. An odd cycle turns the parallel-chord equation into a finite-dimensional linear differential system. On an ellipse its possible extra solutions are governed by two scalar conditions on a theta function. This last step decides both uniqueness and actual counterexamples, not just vanishing first variations.

**Context.** [Baranzini, Bialy and Sorrentino, Theorem 4.1 and §4.3](https://arxiv.org/pdf/2509.06915v2) prove the ordinary perimeter inequality for Birkhoff billiards with a disk as comparison domain, relating equality to Gutkin billiards. Their ellipse comparison for symplectic billiards uses a different action. We retain the Euclidean perimeter of the polygon, but change the width constraint. See also [Bialy](https://arxiv.org/abs/2209.12765) on the Mather function of the ellipse, and [Fierobe](https://arxiv.org/abs/2603.09439) on comparison of two ellipses using two values. We use positive maximal lengths; conventions for the sign of the Mather function vary. No priority claim is intended.

### 2. Parallel chords control a global deficit

Write $`e^2=1-b^2`$, $`\lambda=bt`$, $`R=\sqrt{1-\lambda^2}`$, so $`m=e^2/R^2`$. Use the real confocal billiard parametrization
```math
 \cos\phi=\operatorname{sn}u,\quad \sin\phi=-\operatorname{cn}u,\quad
 X=(\cos\phi,b\sin\phi),\qquad
 D=1-e^2\operatorname{sn}^2u,\qquad
 n_\theta=(b\cos\phi,\sin\phi)/\sqrt D.                             \tag{5}
```
Jacobi functions in this paper have parameter $`m`$, suppressed when unambiguous. The unit outgoing chord direction $`w`$ from $`u`$ to $`u+\Delta`$, $`\Delta=2J=4Kp/q`$, has the descriptions
```math
 w=c(\theta)\tau_\theta-s(\theta)n_\theta
   =c(\mathcal T\theta)\tau_{\mathcal T\theta}
     +s(\mathcal T\theta)n_{\mathcal T\theta},
 \qquad
 s=\frac{\lambda}{\sqrt D},\quad c=\frac{R\,\operatorname{dn}u}{\sqrt D}.
                                                                    \tag{6}
```
Here $`\tau_\theta`$ is the counterclockwise quarter turn of $`n_\theta`$ and $`\mathcal T`$ is the next-normal map induced by $`u\mapsto u+\Delta`$. These are the standard confocal formulas, e.g. [Huang, §2, equations (2)–(6)](https://arxiv.org/pdf/2610.24848v3), using an angular origin translated by a quarter period. In particular $`\mathcal T^q=1`$. We use no inverse or rigidity theorem for this proof. Directly,
```math
 H=b/\sqrt D,\quad
 \theta'_u=b\,\operatorname{dn}u/D,\quad
 \frac{sc}{\theta'_u}=\frac{\lambda R}{b}=:k,\quad
 c^2=R^2(1-\gamma\cos^2\theta).
                                                                    \tag{7}
```
The probability $`d\mu=du/(4K)`$ is invariant under $`\mathcal T`$. In the normal angle, (7) gives
```math
 2\int s h\,d\mu=C_{p,q}(\gamma)\,\overline W_\gamma(h).           \tag{8}
```

Here is the elementary calibration used below. Take a smooth strictly convex table with positive curvature whose chords from normal $`\theta`$ to $`\mathcal T\theta`$ have the directions (6). Choose the lift with $`\theta<\mathcal T\theta<\theta+2\pi`$. Its outgoing tangential component times the speed of the boundary parametrization is a periodic function; let $`G`$ be a primitive on the real line. For fixed $`\theta`$ and $`\theta<v<\theta+2\pi`$, the function
```math
 |X(v)-X(\theta)|-G(v)+G(\theta)
```
has derivative in $`v`$ equal to the difference between the actual and prescribed incoming tangential components, times the speed at $`v`$. For fixed $`v`$ the actual component strictly increases with starting angle in $`(v-2\pi,v)`$: equivalently the mixed derivative of the chord length is positive, as its two endpoint tangents have opposite nonzero projections on a perpendicular to the chord. The prescribed component uses starting angle $`\mathcal T^{-1}v`$. Thus the derivative is positive before $`v=\mathcal T\theta`$ and negative after, and the maximum extends strictly over the endpoints. Its value is independent of $`\theta`$ by differentiation in the starting angle and (6). Summing telescopes at fixed winding, proving that the maximizing polygons are exactly the displayed family. This applies in particular to $`E`$.

For any support function $`h`$ put $`X_h=h n+h'\tau`$ and let $`\mathcal J`$ denote the counterclockwise quarter turn. Define
```math
 \begin{split}
 \mathcal A h(\theta)
  &=\mathcal J w(\theta)\cdot(X_h(\mathcal T\theta)-X_h(\theta))\\
  &= s h'+(s h')\circ\mathcal T+c h-(c h)\circ\mathcal T.
 \end{split}                                                        \tag{9}
```
This is bounded $`H^1\to L^2(d\mu)`$. The formula uses normals from the reference, not a fitted caustic on the new table.

**Lemma 3.** For every $`B`$,
```math
 \frac{L_{p,q}(B)}q-C_{p,q}(\gamma)\overline W_\gamma(h)
       \ \ge\ \frac{\|\mathcal A h\|_{L^2(d\mu)}^2}
                         {2\operatorname{diam} B}.                 \tag{10}
```

*Proof.* First suppose $`h`$ is smooth with $`h+h''>0`$. Test the polygon with vertices $`X_h(\mathcal T^j\theta)`$. It has the correct winding. For each edge vector $`v`$,
```math
 |v|-w\cdot v\ \ge\ \frac{|(\mathcal J w)\cdot v|^2}{2\operatorname{diam}B},
```
by multiplying the two conjugate factors $`|v|\pm w\cdot v`$. Summing the linear terms collects $`2s h`$ at each vertex by (6). Average the resulting inequality in $`\mu`$ and use (8). At $`h=H`$ equality holds by calibration.

A general support function is Lipschitz. Approximate it by positive smooth circular convolutions with an approximate identity followed by adding a small positive constant. These are support functions (averages of rotated bodies plus a disk), with positive radius of curvature since $`h+h''`$ is a nonnegative measure. They converge in $`H^1`$ and uniformly. The polygon maximum is continuous for this convergence: after translating an interior point to the origin, uniform support convergence sandwiches the new bodies between $`(1\pm o(1))B`$, giving uniform convergence in the common radial parametrization. Maximize on its fixed compact configuration space. This proves (10). $`\square`$

Apply (10) after rotations to obtain (3). Equality for $`E`$ in the oriented inequality forces $`\overline W_\gamma(H)=W_\gamma(E)`$, so it also gives sharpness of (3).

Conversely, if $`h`$ is smooth with positive curvature and $`\mathcal A h=0`$, the test chords are parallel to $`w`$, with the same sign by their negative dot product with the initial outward normal. They therefore attain the maximum by the calibration, and equality holds in (10) and (3). In particular every real analytic kernel direction $`f`$ gives exact equality bodies $`h=H+\epsilon f`$ for $`|\epsilon|`$ small. For an arbitrary convex body equality in (10) with zero left side is also equivalent to membership in the kernel: the converse follows by applying the smooth statement to $`h+\epsilon H`$ and passing to the limit, since kernel functions are analytic by the next section.

### 3. An odd cycle and its meromorphic continuation

Let $`P`$ be the shift $`(Pz)_j=z_{j+1}`$ on $`q`$ cyclic coordinates. Since $`q`$ is odd,
```math
 B_0=(I+P)^{-1}(P-I)=P-P^2+P^3-\cdots-P^{q-1}
                                                                    \tag{11}
```
is a real skew matrix. From (9) and the analogous inverse on functions,
```math
 \|f\|_{H^1}\le C(\|\mathcal A f\|_2+\|f\|_2).                    \tag{12}
```
Here and below positive smooth densities on the real circle give equivalent norms. Indeed $`s`$ is bounded below, the pullback by $`\mathcal T`$ preserves $`\mu`$, and $`(I+\mathcal T^*)^{-1}=\tfrac12\sum_{j=0}^{q-1}(-\mathcal T^*)^j`$ on $`L^2(d\mu)`$.

Write $`f_j(u)=f(\theta(u+j\Delta))`$, and similarly for other quantities. From $`\mathcal A f=0`$ and (7) we obtain
```math
 \frac{d f_j}{du}=k^{-1}c_j\sum_l (B_0)_{jl}c_l f_l.
                                                                    \tag{13}
```
Thus every real-circle kernel element is real analytic, even if initially only in $`H^1`$: its vector of translates satisfies this analytic ordinary differential equation almost everywhere. The kernel has dimension at most $`q`$. For two solutions the bilinear form $`\sum_j f_j g_j`$ is constant in $`u`$ by skewness. Three independent solutions are $`H,\cos\theta,\sin\theta`$, from homothety and translation.

We will also use the consequence
```math
 \operatorname{dist}_{H^1}(f,\ker\mathcal A)
       \le C\|\mathcal A f\|_2.                                   \tag{14}
```
Otherwise a sequence of unit $`H^1`$ vectors perpendicular to the kernel with images tending to zero has a subsequence converging in $`L^2`$ by compactness and hence in $`H^1`$ by (12), an impossibility.

From here through §6 assume $`0<m<1`$. Put $`K'=K(1-m)`$, $`A=K-J`$, and write $`d(u)=\operatorname{dn}u`$. To remove the square roots, set $`F(u)=\sqrt{D(u)}f(\theta(u))`$ on the real line and $`F_j=F(u+j\Delta)`$. Equation (13) becomes
```math
 F'_j=\frac{D'_j}{2D_j}F_j+
        \frac{bR}{\lambda}d_j\sum_l (B_0)_{jl}\frac{d_l}{D_l} F_l.
                                                                    \tag{15}
```
In particular the constant vector is a solution. All coefficients are meromorphic with periods $`2K,2iK'`$. The products $`d_jd_l`$ have these periods although the factors change sign under $`2iK'`$.

**Lemma 4 (apparent singularities).** Every solution of (15) extends meromorphically to the whole plane. Its component $`F_j`$ can have only simple poles at
```math
 u+j\Delta\equiv iK'\pmod{2K\mathbb Z+2iK'\mathbb Z}.
```
For a cyclic solution arising from a kernel element one has
```math
 F(A+iK')=F(-A+2K+iK'),\qquad F'(K+iK')=0.                       \tag{16}
```

*Proof.* We spell out the local analysis since a logarithm at a colliding pair of zeros would invalidate the reduction. The Jacobi shift identities used here are
```math
 (\operatorname{sn},\operatorname{cn},\operatorname{dn})(z+iK')
 =\left(\frac1{\sqrt m\,\operatorname{sn}z},
        \frac{-i\operatorname{dn}z}{\sqrt m\,\operatorname{sn}z},
        \frac{-i\operatorname{cn}z}{\operatorname{sn}z}\right).
                                                                    \tag{17}
```
See [DLMF §22.4](https://dlmf.nist.gov/22.4) and [§22.2](https://dlmf.nist.gov/22.2) with modulus $`\sqrt m`$. Since
```math
 \operatorname{sn}A=e/\sqrt m,\quad
 \operatorname{cn}A=\lambda,\quad \operatorname{dn}A=b,
```
the two simple zeros of $`D`$ modulo the lattice are at $`\pm A+iK'`$; its only pole is double at $`iK'`$. These assertions also follow by counting orders using (17) and the pole table for $`\operatorname{sn}^2`$. The $`q`$ shifts by $`\Delta`$ are distinct modulo $`2K`$. A pole of a $`D_j`$ cannot meet a zero of another: $`A/K=(q-2p)/q`$ has odd numerator, whereas $`\Delta/K=4p/q`$. The two zero locations differ, up to sign and period, by $`\Delta`$; precisely two consecutive indices therefore vanish at each such point.

At a pole of $`D_j`$ with local coordinate $`z`$ vanishing there, $`D'_j/(2D_j)=-1/z+O(1)`$, $`d_j=O(1/z)`$, $`d_j/D_j=O(z)`$. Replacing $`F_j`$ by $`zF_j`$ as the unknown makes the entire system regular there, since $`(B_0)_{jj}=0`$.

At a zero pair relabel the indices cyclically as 0 and 1, with arguments $`A+iK'`$ and $`-A+2K+iK'`$. By (17),
```math
 (d_0,d_1)=(-i\lambda/R,i\lambda/R),\qquad
 (D'_0,D'_1)=(2b\lambda/R,-2b\lambda/R)
```
at the point, with a possible simultaneous sign change in the two $`d`$'s after an imaginary period. Thus the singular part of the two by two block of (15) is
```math
 \frac{1}{2z}\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
```
In each outside row the polar term is a constant multiple of $`(F_0-F_1)/z`$ (not generally zero), since $`(B_0)_{j0}=-(B_0)_{j1}`$ and the two quotients $`d_l/D_l`$ have equal residues. In the difference of rows 0 and 1 the coefficients of every outside column vanish at the point, because $`d_0=-d_1`$ and $`(B_0)_{0l}=-(B_0)_{1l}`$. The regular coefficient of $`F_0+F_1`$ in that difference also vanishes there: apply the system to the constant vector. Consequently $`v=F_0-F_1`$, with $`Y`$ comprising $`F_0+F_1`$ and the other variables, satisfies
```math
 v'=z^{-1}v+a(z)v+z b_1(z)Y,\qquad
 Y'=(c_0/z+c_1(z))v+C_1(z)Y
```
with constant vector $`c_0`$ and analytic functions $`a,b_1,c_1,C_1`$. The substitution $`v=zV`$ makes this regular. It proves both holomorphy and $`F_0=F_1`$ at the pair.

These transformations give trivial local monodromy at every singularity. Analytic continuation along paths and removal of the local loops give single-valued meromorphic solutions on the plane. The cyclic translate identities continue from the real axis. This proves the first condition in (16). At $`K+iK'`$, $`d_0=0`$, $`D_0=\lambda^2\ne0`$ and $`D'_0=0`$. Any simultaneous zero pair among the other indices has cancelling residues in the sum in row 0 by the equality just proved. No $`d_l`$ has a pole here since $`q`$ is odd. It follows that $`F'_0=0`$. $`\square`$

### 4. Two scalar tests on a theta quotient

The space of scalar solutions $`F`$ under consideration consists precisely of the $`4K`$-periodic solutions of (15) with the translates specified there; on the real circle divide by $`\sqrt D`$ to go back. Work in its complexification. The commuting invertible shifts $`u\mapsto u+2K`$ and $`u\mapsto u+2iK'`$ preserve this space, by Lemma 4 and the periods of the coefficients. The bilinear form
```math
 \mathcal B(F,G)=\sum_{j=0}^{q-1} F_j G_j /D_j                       \tag{18}
```
is constant by (13) and is positive definite on the real solution space. It extends complex bilinearly and is preserved by both shifts.

In particular it suffices to classify **common eigenvectors**. Indeed their span is invariant under conjugation $`F(u)\mapsto\overline{F(\bar u)}`$ (it inverts the imaginary shift). The form is nondegenerate on such a span by real positivity. If the orthogonal complement were nonzero, the two commuting shifts there would admit a common eigenvector, a contradiction. This also rules out hidden generalized eigenvectors.

Set
```math
 T=\pi K'/K,\qquad \omega=\pi/(2K),\quad
 \beta=\omega A=\frac{\pi(q-2p)}{2q},\qquad
 V(z)=F(iK'+z/\omega).
```
Write $`\vartheta_j(z)`$ for Jacobi's theta functions with nome $`\exp(-T)`$, argument in radians. We use the series, shifts and product conventions of [DLMF §20.2](https://dlmf.nist.gov/20.2) and [§20.5](https://dlmf.nist.gov/20.5).

**Lemma 5 (scalar equivalence).** Fix multipliers $`V(z+\pi)=\epsilon V(z)`$ and $`V(z+iT)=\eta V(z)`$, with $`\epsilon=\pm1`$, $`\eta\ne0`$. Choose $`\alpha`$ modulo $`\pi`$ by $`e^{2i\alpha}=\eta`$. The eigenspace has dimension at most one. It is nonzero precisely when the following two tests hold:
```math
 \vartheta_j(\beta-\alpha)=\vartheta_j(\beta+\alpha),
 \qquad \vartheta_l'(\alpha)=0,\qquad
 (j,l)=
 \begin{cases}
 (1,2)&\epsilon=+1,\\
 (4,3)&\epsilon=-1.
 \end{cases}                                                       \tag{19}
```
The solution then is, up to a constant,
```math
 V(z)=\frac{\vartheta_j(z-\alpha)}{\vartheta_1(z)}.               \tag{20}
```

*Proof.* By Lemma 4 the only allowed poles of $`V`$ are simple at $`\pi\mathbb Z+iT\mathbb Z`$. Thus $`Y=V\vartheta_1`$ is entire, with $`Y(z+\pi)=-\epsilon Y(z)`$ and $`Y(z+iT)=-\eta e^{T-2iz}Y(z)`$. In its Laurent-Fourier series in $`e^{iz}`$, only indices of one parity occur, and the imaginary relation determines each coefficient from its neighbor two steps away. The nonzero numerator in (20) has these multipliers. This proves the dimension assertion and (20). Now (16) says $`V(\beta)=\epsilon V(-\beta)`$ and $`V'(\pi/2)=0`$. The parity and real half-period identities of the theta functions give exactly (19).

For sufficiency take (20) satisfying (19), use its translates as $`F_j`$, and consider the scalar residual $`U`$ of row 0 of (15), left minus right. All other residuals are its translates. At a zero pair the requisite two values agree: the two arguments are $`A+iK'`$ and $`A+\Delta+iK'`$ up to a common lattice shift and periods $`q\Delta=4Kp`$. Hence both the singular block and the outside polar terms in Lemma 4 have zero residue when applied to this vector. A pole of any other $`D_j`$ is harmless since $`d_j/D_j`$ vanishes. At a pole of $`D_0`$ the possible double pole cancels between $`F'_0`$ and $`(D'_0/2D_0)F_0`$. Therefore $`U`$ has just the allowed simple poles and the same multipliers as $`F`$. By the preceding dimension argument $`U`$ is a constant times $`F`$. At $`K+iK'`$ the regular sum in row 0 is multiplied by $`d_0=0`$, and (19) gives $`U=0`$. Here $`F\ne0`$, since a zero of the theta numerator is simple and the derivative of $`V`$ vanishes. Thus $`U`$ is identically zero. $`\square`$

### 5. The phase window and the highest star

First locate the zeros of $`\vartheta_l'(\alpha)`$ in (19). If $`0<\operatorname{Re}\alpha<\pi/2`$, then $`\partial_x\log|\vartheta_l(x+i y)|<0`$, for $`l=2,3`$. Indeed the product factors with nonconstant modulus have the form $`|1+r e^{\pm2ix}|`$, $`r>0`$, and for $`l=2`$ there is also $`|\cos(x+i y)|`$; each strictly decreases. The logarithmic derivatives of the infinite tail converge locally normally. By reflection the derivative has the opposite sign in the other half of a period, and the zeros of the theta functions are simple. Thus $`\operatorname{Re}\alpha=0`$ or $`\pi/2`$ modulo $`\pi`$. On the imaginary axis the cosine series of $`\vartheta_2,\vartheta_3`$ are positive sums of hyperbolic cosines, so the only possibility there is $`\alpha=0`$.

These two $`\alpha=0`$ solutions and the solution $`\epsilon=-1`$, $`\alpha=\pi/2`$ already give the three known directions: in the variable $`F`$ they are proportional to $`1,\operatorname{sn}u,\operatorname{cn}u`$ by (17) and the theta quotients for Jacobi functions. At $`\epsilon=+1`$, $`\alpha=\pi/2`$ the derivative test fails. For an extra solution we can therefore take
```math
 \alpha=\pi/2+i v,\qquad v>0,
```
since changing $`v`$ to $`-v`$ conjugates the tests after shifting the real half-period. In order $`\epsilon=-1,+1`$, the two lines of tests are
```math
 \begin{array}{c|c|c}
      &\text{stationary condition}&\text{phase condition}\\ \hline
 -1 & \vartheta_4'(i v)=0 & \operatorname{Im}\vartheta_3(\beta+i v)=0\\
 +1 & \vartheta_1'(i v)=0 & \operatorname{Re}\vartheta_2(\beta+i v)=0 .
 \end{array}                                                       \tag{21}
```

In the first line choose $`N`$ to be the nearest nonnegative integer to $`v/T`$, and in the second the nearest positive half-odd-integer. A tie would give a simple theta zero in the stationary condition and is impossible. Write $`v=NT+y`$, $`|y|<T/2`$. Under the corresponding integer or half-integer imaginary shift, the stationary theta function in (21) becomes, up to a factor independent of $`z`$,
```math
 e^{-2iNz}\vartheta_4(z)
```
at argument $`z+iNT`$. The phase theta function similarly becomes $`e^{N^2T-2iNz}\vartheta_3(z)`$. This follows by completing the square in the defining Fourier series (the first factor in the stationary identity may also contain a constant phase). Thus stationarity is
```math
 N=\Phi_T(y):=-\tfrac12\,\partial_y\log\vartheta_4(i y)
   =\sum_{j=1}^\infty\{x((2j-1)T-2y)-x((2j-1)T+2y)\},
 \qquad x(a)=\frac1{e^a-1}.                                       \tag{22}
```
Here $`\vartheta_4(i y)>0`$ on this interval. The product formula gives the series, odd and strictly increasing from $`-\infty`$ to $`+\infty`$. Therefore $`N=0`$ would force $`v=0`$, and each $`N\in\{\tfrac12,1,\tfrac32,\ldots\}`$ gives one $`y=y_N(T)\in(0,T/2)`$.

Define
```math
 P_N(T)=-\arg\vartheta_3(\beta+i y_N(T)),\qquad
 \delta_N=\frac{\pi}{q}\big((2Np)\bmod q\big)\ \in[0,\pi).
                                                                    \tag{23}
```
Use continuous argument starting at zero when $`y=0`$. As $`y`$ runs from $`0`$ to $`T/2`$, the negative argument strictly increases from $`0`$ to $`\beta`$. Monotonicity follows from the sign of $`\partial_x\log|\vartheta_3|`$ by the Cauchy–Riemann equations. For the endpoint, either use the product telescoping in (25) below, or the shift $`\vartheta_3(\beta+iT/2)=e^{T/4-i\beta}\vartheta_2(\beta)`$ with the branch fixed by continuity in $`\beta`$ from zero. By (21) the negative argument **after** the shift by $`iNT`$ must be $`0`$ modulo $`\pi`$ for integer $`N`$ and $`\pi/2`$ modulo $`\pi`$ for half-odd-integer $`N`$. That is,
```math
 2N\beta+P_N(T)\equiv N\pi\pmod\pi.
```
Since $`\pi-2\beta=2\pi p/q`$, an extra solution is equivalent to
```math
                    0<P_N(T)=\delta_N<\beta.                       \tag{24}
```

For the highest star $`\beta=\pi/(2q)`$, and the least positive lattice value is $`\pi/q`$. There can be no extra solution. Equations (14) and (10) now prove (4): apply them in a maximizing orientation, then project along $`H`$ by the bounded operator $`g\mapsto g-\overline W_\gamma(g)H/\overline W_\gamma(H)`$, which preserves translations. This replaces the free homothety coefficient in the distance by the one in (4).

For the circle $`m=0`$ all reduced odd denominators have just the three directions. In (9), $`\mathcal T`$ is rotation by $`2\pi p/q`$, $`s=\sin(\pi p/q)`$ and $`c=\cos(\pi p/q)`$. A Fourier mode of order $`n\ge2`$ in the kernel would require $`\tan(n\pi p/q)=n\tan(\pi p/q)`$; compare [Cyr](https://arxiv.org/abs/1103.5072). For odd $`q`$ there is a short proof: write each tangent, up to the common factor $`-i`$, as $`(\zeta^j-1)/(\zeta^j+1)`$ with $`\zeta=e^{2\pi i p/q}`$ and $`j=n,1`$. Apply the cyclotomic automorphism that replaces $`p`$ by $`(q-1)/2`$. The tangent on the right before multiplication by $`n`$ is now the largest absolute tangent on this grid, impossible. This completes the rigidity and stability assertions of Theorem 1, with sharpness to follow in §7.

### 6. The exception set and exact nonelliptic families

For the given $`p,q`$ and $`m>0`$, let $`\mathcal N`$ consist of all positive half-integers (integers included) satisfying (24). The preceding proof gives the complete multiplicity formula
```math
 \dim_{\mathbb R}\ker\mathcal A=3+2|\mathcal N|.
```
Indeed each $`N`$ contributes the two distinct multipliers $`-\exp(\mp2v)`$, $`v=NT+y_N(T)>0`$, with $`\epsilon=-1`$ for integer and $`\epsilon=+1`$ for half-odd-integer $`N`$. Their lines are conjugate under the real structure in $`u`$. For the same parity the intervals for $`v`$ are disjoint. Lemma 5 proves sufficiency as well as necessity, and (18) gives completeness.

Here is an existence test in which $`m`$ is free. A fixed $`N`$ occurs for **some** $`m\in(0,1)`$ if and only if
```math
 0<\delta_N<\beta-\arctan\!\left(\frac{\tan\beta}{2N+1}\right).
                                                                    \tag{25a}
```
We give details to avoid assuming an unjustified linear dependence of the theta phase on the imaginary argument.

In (22) abbreviate $`a_j=(2j-1)T-2y`$, $`b_j=(2j-1)T+2y`$ at $`y=y_N(T)`$. Put
```math
 \Lambda(x)=\beta-\arctan\!\left(\frac{\tan\beta}{1+2x}\right).
```
The product for $`\vartheta_3`$ yields
```math
 P_N(T)=\sum_{j\ge1}\{\Lambda(x(a_j))-\Lambda(x(b_j))\}
       =\int_{D_T}\frac{2\tan\beta}{(1+2x)^2+\tan^2\beta}\,dx,
 \qquad D_T=\bigcup_{j\ge1}[x(b_j),x(a_j)].                        \tag{25}
```
In fact $`\arg(1+e^{-a+2i\beta})=\Lambda(x(a))`$, and the paired product factors have opposite angular signs. The intervals are disjoint since $`0<2y<T`$; their total length is exactly $`N`$ by (22). The integrand is positive and strictly decreasing. Consequently $`0<P_N(T)<\Lambda(N)`$: the set differs from $`[0,N]`$ by positive-length gaps, so moving it to that initial interval strictly increases the integral.

As $`T\to\infty`$, $`x(b_1)\to0`$ and the intervals with $`j\ge2`$ lie in $`[0,x(2T)]`$. It follows that $`P_N(T)\to\Lambda(N)`$. As $`T\downarrow0`$, the first summand in (22) is at most $`N`$, giving $`y=O_N(T^2)`$: on $`0<a<2T`$ the absolute derivative of $`x(a)`$ is bounded below by a constant times $`T^{-2}`$. Moreover
```math
 -\frac{d}{da}\Lambda(x(a))
       =\frac{\sin(2\beta)}{2(\cosh a+\cos(2\beta))}
       \le C_\beta e^{-a}\quad(a\ge0).
```
Therefore (25) is $`O_\beta(y/(1-e^{-2T}))=O_{N,\beta}(T)`$, tending to zero. Since (22) has positive derivative in $`y`$, these functions are real analytic for $`T>0`$ by local normal convergence and the implicit function theorem. The two limits and continuity prove (25a) without any need to assume monotonicity of $`P_N`$. Each fixed $`N`$ has at most finitely many roots: when (25a) holds both endpoint limits avoid $`\delta_N`$, and the analytic function is nonconstant.

For $`T\ge T_0>0`$, $`P_N(T)\to\beta`$ uniformly as $`N\to\infty`$. Indeed $`x(a_1)\ge N`$ by the interval representation, hence $`a_1=T-2y\to0`$ uniformly. In $`[0,x(a_1)]`$ the missing gaps have total length
```math
 \sum_{j\ge1}\big\{x(2jT-a_1)-x(2jT+a_1)\big\}
          \le C(T_0)a_1
```
for $`a_1<T_0/2`$, by exponential decay of $`|x'|`$ away from zero. The tail of the integrand beyond $`x(a_1)`$ tends to zero. Since the possible $`\delta_N`$ form a finite grid, uniformly only finitely many $`N`$ can contribute in $`T\ge T_0`$. The nome parameter $`T=\pi K(1-m)/K(m)`$ decreases continuously from infinity to zero, so the exception set is locally finite in $`0\le\gamma<1`$.

For $`q-2p\ge3`$, the grid value $`\pi/q`$ is strictly below $`\beta`$. There are infinitely many arbitrarily large **integers** $`N`$ with $`2Np\equiv1\bmod q`$ since $`\gcd(2p,q)=1`$. For all sufficiently large such $`N`$, (25a) holds. The corresponding $`T`$ values must accumulate at zero, and $`\gamma`$ at $`1`$. Equivalently the exceptional ellipses become arbitrarily thin: $`b=\operatorname{dn}(A\mid m)`$, $`A=(1-2p/q)K\to\infty`$, and one may bound this value above by $`\operatorname{dn}(C\mid m)\to\operatorname{sech} C`$ for any fixed $`C>0`$.

For one of these integer resonances, take the real and imaginary parts of (20), pulled back to the real $`u`$ axis and divided by $`\sqrt D`$, as functions $`f_1,f_2`$ of the normal angle. The two directions are independent modulo translations and homothety by their distinct multipliers and (18). Both are centrally odd, since adding $`2K`$ to $`u`$ adds $`\pi`$ to $`\theta`$. All the support functions
```math
 h=H+\epsilon_1 f_1+\epsilon_2 f_2
```
for sufficiently small real coefficients give analytic tables with positive curvature. They have exactly the original directional widths. If the coefficient vector is nonzero the body cannot be an ellipse: the odd part of an ellipse support function is just a translation. By the converse after Lemma 3 the directions in (6) and the map $`\mathcal T`$ persist, and (3) is an equality with unchanged right side. This proves the asserted families.

For any other resonance (half-odd-integer $`N`$), directions in the kernel beyond the known three still give additional equality cases. To see they are not similar copies of $`E`$, the ellipse with given orientation in (1) satisfies $`\overline W_\gamma(H(\cdot+\psi))<\overline W_\gamma(H)`$ unless $`\psi\in\pi\mathbb Z`$. Indeed the integrand factors $`H`$ and $`(1-\gamma\cos^2\theta)^{-1/2}`$ are strictly increasing functions of $`\cos^2\theta`$. The gap after translation of the first factor equals half the integral of the product of the two corresponding differences (by evenness and a change of variable). This is strictly positive for a nontrivial angular shift modulo $`\pi`$. Thus a similar ellipse with equality in the oriented inequality must be a translate and positive multiple in the original orientation. Conversely, if $`\mathcal N`$ is empty then (14) gives (4) as before. This completes Theorem 2.

**Example.** At $`p/q=2/7`$ take $`N=2`$. Then $`\beta=3\pi/14`$ and $`\delta_N=\pi/7`$. The test (25a) reduces to $`\tan(3\pi/14)<5\tan(\pi/14)`$, which follows from the triple-angle formula and $`\tan^2(\pi/14)<1/7`$. For instance $`\pi/14<\pi/12`$ and $`(2-\sqrt3)^2<1/7`$. A numerical root is near $`T=1.21635104`$, $`y=0.41288926`$, giving $`m\approx0.99522286`$, $`b\approx0.34405400`$. Existence uses (25a), not these decimals.

### 7. Why the order and the power are sharp

Write $`\xi=\pi u/(2K)`$ for the $`2\pi`$-periodic phase. For odd positive integers $`n`$ not divisible by $`q`$, take
```math
 g_n(\theta(u))=\frac{\cos(n\xi)}{s(\theta(u))}.
```
The functions are analytic and centrally odd, with $`\|g_n\|_{C^1}\le C n`$. Thus $`h_\epsilon=H+\epsilon g_n`$ preserves all widths; it has positive curvature for sufficiently small $`|\epsilon|`$ depending on $`n`$. On the maximizing family of the reference ellipse the perimeter variation is
```math
 2\sum_{j=0}^{q-1}s_j g_{n,j}
          =2\sum_{j=0}^{q-1}\cos(n\xi+2\pi n p j/q)=0.             \tag{26}
```
We claim
```math
 0\ \le\ L_{p,q}(h_\epsilon)-L_{p,q}(E)
        \ \le\ C\epsilon^2 n^2                                    \tag{27}
```
with constants independent of $`n`$, once $`|\epsilon|`$ is sufficiently small. The lower bound follows from (3). For the upper bound recall the edge calibration of §2. Its gap at normals $`(\theta,v)`$ is bounded below by $`c_0|v-\mathcal T\theta|^2`$ on the lifted strip: at the maximizing graph the negative second derivative in $`v`$ is the positive mixed derivative times $`(\mathcal T^{-1})'(v)`$, and away from the graph use strictness and compactness. Hence the total reference gap dominates $`c_0 d^2`$, where $`d^2`$ is the sum of the squares of the $`q`$ successive errors. A polygon with small $`d`$ has each lifted vertex within $`C d`$ of the reference orbit with the same first normal, by a finite iteration of the Lipschitz map $`\mathcal T`$. A maximizing polygon for $`h_\epsilon`$ must have small $`d`$ as $`|\epsilon|n\to0`$ since the perimeter changes uniformly by $`O(|\epsilon|n)`$.

In this neighborhood the reference edge lengths are bounded below. Expanding their norms with the new vertices $`X_H+\epsilon X_{g_n}`$ gives a uniform remainder $`O(\epsilon^2 n^2)`$. The coefficient of $`\epsilon`$ is a sum of the incoming minus outgoing reference unit vectors dotted with $`X_{g_n}`$ at each normal. Each difference of unit vectors differs from $`2s(\theta)n_\theta`$ at that vertex by $`O(d)`$, from smoothness near the graph. This replacement costs $`O(nd)`$, and changing the resulting sum of $`2s g_n`$ to its value (26) costs another $`O(nd)`$. No second derivatives of $`g_n`$ enter these bounds. Now maximize $`-c_0 d^2+C|\epsilon|nd+C\epsilon^2 n^2`$ to get (27).

Finally, the $`L^2`$ norms of $`g_n`$ are bounded and the $`H^1`$ norms are at least $`c n`$ for large $`n`$, by smooth change of variable with positive Jacobian. Removing the first Fourier harmonics changes these bounds only by $`O(1)`$, and leaves a centrally odd function. Denote the remainder by $`r_n`$. Interpolation gives $`\|r_n\|_{H^{1+\sigma}}\ge c_\sigma n^{1+\sigma}`$ for every $`\sigma>0`$. The support function of any rotated homothetic centered ellipse is even under $`\theta\mapsto\theta+\pi`$; subtracting translations removes at most the first harmonics of the odd part. Thus the distance in (4) with order $`1+\sigma`$ is at least $`|\epsilon|\|r_n\|_{H^{1+\sigma}}`$ in **every** orientation. This and (27) rule out any such strengthening as $`n\to\infty`$. Keeping one sufficiently large $`n`$ fixed and sending $`\epsilon\to0`$ rules out any smaller power than two in the $`H^1`$ bound. The perturbations can be made arbitrarily small even in a common narrow complex strip by taking $`|\epsilon|`$ sufficiently small for each $`n`$.

---

**Scope.** The extra datum is the single weighted width (1), not another marked length. The comparison is global and the competing convex bodies require no reflection symmetry or integrability. The exception theorem concerns a single reduced rotation number at a time. It does not give a body matching the spectrum of an ellipse at infinitely many different rotation numbers. No even-denominator classification is claimed.
