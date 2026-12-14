# The exceptional ellipses have transcendental axis ratios
## A period obstruction on a two-point generalized Jacobian

*Research draft. Not externally refereed or formally verified. Inputs on the billiard side are [Which inscribed stars single out an ellipse?](which-inscribed-stars-single-out-an-ellipse.md) and [Odd and even Poncelet spectra](odd-and-even-poncelet-spectra.md), denoted [S] and [P]. The transcendence input is Wüstholz's analytic subgroup theorem. There is no priority claim.*

> **导读**　固定一种绕数后，用椭圆给出的加权平均宽度可以下界最长内接多边形的周长。有些绕数会在无穷多个轴比上失去唯一性。可是这些例外全都绕开了代数数。
>
> 例如轴比恰好为 $`1:2`$ 或 $`1:\sqrt2`$ 的椭圆，对每个有理绕数都没有这种例外。这不是说轴比足够靠近代数数就行。证明用到的是精确代数性。
>
> 还有一道与算术无关的限制：能让检验失手的非椭圆，边界上连一小段代数曲线都不能有。这里一直使用宽度校准，不是裸周长的逆问题。

### 1. Statement

Fix any coprime $`0<p<q/2`$. For $`0\le m<1`$, in the elliptic parameter convention, set
```math
 \begin{gathered}
 K=K(m),\qquad J=2pK/q,\qquad t=\operatorname{sn}(J\mid m),\\
 \gamma=mt^2,\qquad b^2=\frac{1-m}{1-\gamma},\qquad
 H(\theta)=\sqrt{\cos^2\theta+b^2\sin^2\theta}.
 \end{gathered}                                                       \tag{1}
```
For a compact planar convex body $`B`$ with interior and support function $`h`$, write $`L_{p,q}(B)`$ for the maximum inscribed perimeter with $`q`$ edges and winding $`p`$. Lifted boundary increments lie in $`[0,2\pi]`$ with sum $`2\pi p`$ in a positive period-$`2\pi`$ coordinate. The inequality of [S] and [P] reads
```math
 \frac{L_{p,q}(B)}q\ \ge\
       \frac{t}{2K}\max_{\psi}\int_0^{2\pi}
             \frac{h(\theta+\psi)}{\sqrt{1-\gamma\cos^2\theta}}\,d\theta .
                                                                    \tag{2}
```
The reference ellipse with semiaxes $`1,b`$ and support $`H`$ attains equality. Call the parameter **exceptional** if the associated parallel-chord kernel from [S, (9)] or [P, (3)] contains a direction besides $`H`$ and the two translations. Equivalently (2) has an equality body not similar to the reference, by the one-mark classification there.

**Theorem 1.** At any exceptional parameter, **each** of $`m,\gamma,b,t`$ is transcendental over $`\mathbb Q`$. In particular an ellipse with algebraic axis ratio has the unique equality property up to similarities for **every** reduced mark $`p/q`$ with $`0<p<q/2`$. The same holds for every algebraic weight parameter $`\gamma`$, with the corresponding comparison ellipse for each mark.

**Theorem 2.** At any parameter, an equality body in (2) not similar to its reference cannot have even a nontrivial open boundary arc contained in a real plane algebraic curve. More generally its support function cannot be algebraic over $`\mathbb C(e^{i\theta})`$ on any nonempty open angular interval.

Thus [P, Theorem A] gives infinitely many transcendental exceptions for each $`q-2p\ge3`$, and none for $`q-2p\le2`$. Theorem 1 does not concern the arithmetic of the perimeter itself, nor uniform lower bounds on distances of exceptions from rational data.

### 2. The scalar input

At $`m=0`$ the kernel has only the three elementary directions by [P, §4]. Suppose $`m>0`$ and put
```math
 K'=K(1-m),\quad \omega_0=\frac{\pi}{2K},\quad
 T=\frac{\pi K'}K,\quad \beta=\frac{\pi(q-2p)}{2q},\quad
 \Lambda=\pi\mathbb Z+iT\mathbb Z .
```
In particular $`0<\beta<\pi/2`$. We use Jacobi theta functions $`\vartheta_j`$ with nome $`\exp(-T)`$ and argument in radians, as in [DLMF §20.2](https://dlmf.nist.gov/20.2).

Here is the precise input from [S, Lemmas 4–5 and §§5–6] and [P, Lemmas 1–2 and §4]. In the reference orientation, pass from a kernel element $`f`$ to a meromorphic function $`F`$ by
```math
 \begin{gathered}
 D=1-(1-b^2)\operatorname{sn}^2 u,\qquad
 e^{i\theta(u)}=\frac{b\operatorname{sn}u-i\operatorname{cn}u}{\sqrt D},
 \qquad F(u)=\sqrt D\, f(\theta(u)).
 \end{gathered}                                                       \tag{3}
```
Jacobi functions at $`u`$ have parameter $`m`$; the square root starts positive on the real axis. Real kernel elements are analytic in the real angle, and the complexified $`F`$ space is spanned by common eigenvectors for shifts by $`2K`$ and $`2iK'`$. The three elementary directions have both multipliers in $`\{1,-1\}`$. Every additional eigenvector gives
```math
 V(z)=F(iK'+z/\omega_0)
        =\mathrm{const}\cdot
              \frac{\vartheta_j(z-\alpha)}{\vartheta_1(z)},
 \qquad j=1\ \text{or}\ 4,
                                                                    \tag{4}
```
with
```math
 \begin{gathered}
 V(z+\pi)=\epsilon V(z),\quad \epsilon\in\{1,-1\},\qquad
 V(z+iT)=\eta V(z),\quad |\eta|\ne1,\\
 \vartheta_j(\beta-\alpha)=\vartheta_j(\beta+\alpha),\qquad
                 V'(\pi/2)=0 .
 \end{gathered}                                                       \tag{5}
```
We only use necessity here. Two different pieces of (5) have quite different roles: the theta equality places the divisor on algebraic points if $`m`$ is algebraic, whereas the critical point at the half-period fixes the holomorphic ambiguity of a differential.

### 3. A period lemma

We first isolate the sole transcendence argument. Let $`k=\overline{\mathbb Q}\subset\mathbb C`$.

**Lemma 3.** Let $`E/k`$ be an elliptic curve, let $`O,P`$ be two distinct $`k`$-points, and let $`\Omega`$ be an algebraic differential defined over $`k`$ with only two simple poles at these points and residues $`-1,+1`$. Suppose a closed cycle on $`Y=E\setminus\{O,P\}`$ has nonzero class in $`H_1(E(\mathbb C),\mathbb Z)`$ and $`\Omega`$-integral in $`2\pi i\,\mathbb Q`$. Then **all** periods of $`\Omega`$ on $`Y`$ belong to $`2\pi i\,\mathbb Q`$.

*Proof.* We spell out the algebraic group step, including the case of torsion $`P-O`$. The generalized Jacobian of the reduced two-point modulus, with base point in $`Y(k)`$, fits into
```math
 1\longrightarrow\mathbb G_m\longrightarrow G=J(Y)
          \xrightarrow{\ \pi_E\ } E\longrightarrow0 .               \tag{6}
```
The projection of the Abel map $`a:Y\to G`$ is the ordinary Abel map, hence a translation after identifying the Jacobian of $`E`$ with $`E`$. The pullback $`a^*`$ identifies invariant differentials on $`G`$ with differentials on $`E`$ having at most simple poles at $`O,P`$, over $`k`$. See [Serre, *Algebraic Groups and Class Fields*, Ch. V, §10, Proposition 5 and §13](https://doi.org/10.1007/978-1-4612-1035-1) and [Huber–Wüstholz, §§4.5.1–2](https://home.mathematik.uni-freiburg.de/arithgeom/preprints/huber-einsmotive.pdf). Write $`\widetilde\Omega`$ for the corresponding invariant form. It is not a pullback from $`E`$ since $`\Omega`$ has nonzero residues. Thus its restriction to the torus Lie algebra is nonzero.

For a closed cycle $`c`$ on $`Y`$ write $`u_c\in\operatorname{Lie}(G)_{\mathbb C}`$ for the period vector of its image under $`a`$, obtained by lifting the loop to the Lie algebra and taking the endpoint difference, extended additively to cycles. Then
```math
        \exp_G u_c=1_G,\qquad
        \widetilde\Omega(u_c)=\int_c\Omega .
```
Its projection to $`\operatorname{Lie}(E)_{\mathbb C}`$ is the ordinary elliptic period of the projected cycle. A small positive circle about $`P`$ gives a vertical period $`u_0`$ evaluated as $`2\pi i`$; in particular it is nonzero. The vertical period lattice is a copy of $`2\pi i\mathbb Z`$ in the torus Lie algebra, hence $`u_0`$ spans it over $`\mathbb Q`$.

For the cycle in the hypothesis take a positive multiple of its period vector and subtract an integral multiple of $`u_0`$ to get a period $`u`$ with
```math
       0\ne d\pi_E(u),\qquad u\in(\ker\widetilde\Omega)_{\mathbb C}.
```
The projection is nonzero because an elliptic period lattice has rank two with real-linearly independent generators. The line $`\ker\widetilde\Omega`$ is defined over $`k`$. Its exponential contains a nonidentity algebraic point: take $`\exp_G(u/n)`$ for any sufficiently large integer $`n`$. The exponential is locally injective at zero, and this point is torsion, hence algebraic since $`G[n]`$ is finite over $`k`$.

Apply **Wüstholz's analytic subgroup theorem** in the form of [Huber–Wüstholz, Theorem 6.1](https://home.mathematik.uni-freiburg.de/arithgeom/preprints/huber-einsmotive.pdf#page=59): for a connected commutative algebraic group over $`k`$ and a $`k`$-Lie subalgebra, a nonidentity algebraic point in its exponential implies a positive-dimensional connected algebraic subgroup with Lie algebra contained in that subalgebra. Here the dimension is one, so a connected algebraic subgroup $`A\subset G`$ has Lie algebra exactly $`\ker\widetilde\Omega`$. This line is not vertical. Consequently $`A\to E`$ is a surjective algebraic homomorphism with finite kernel, hence an isogeny. Alternatively, a connected one-dimensional algebraic group mapping nontrivially to $`E`$ must be an elliptic curve, as neither $`\mathbb G_a`$ nor $`\mathbb G_m`$ does so.

For any period vector $`u_c`$ its projection therefore lifts, after an integer multiple, to a period of $`A`$; isogenies give finite-index inclusions of period lattices. Subtracting that lift leaves a vertical period, in $`\mathbb Q u_0`$. Applying $`\widetilde\Omega`$, which vanishes on the lift, proves the assertion. $`\square`$

### 4. From the phase equality to an algebraic differential

Suppose for a contradiction that $`0<m<1`$ is algebraic and there is an extra eigenvector (4). Consider the torus $`E=\mathbb C/\Lambda`$, writing $`[z]`$ for the class of $`z`$. It has a model over $`k`$ with origin $`[0]`$. Indeed at $`u=z/\omega_0`$ use
```math
 x=\operatorname{sn}^2u,\qquad
 y=\operatorname{sn}u\operatorname{cn}u\operatorname{dn}u,\qquad
                      y^2=x(1-x)(1-mx).                             \tag{7}
```
The functions have periods $`2K,2iK'`$ in $`u`$ and $`dx/du=2y`$. The function $`x`$ has one double pole modulo the periods, so the map to the nonsingular compact cubic has degree one by comparison of the two degree-two $`x`$ maps. Here use the group law based at $`(0,0)`$, an algebraic translate of the usual one. See [DLMF §22.4](https://dlmf.nist.gov/22.4) and [§22.13](https://dlmf.nist.gov/22.13) for the Jacobi formulas. In particular all torsion classes have algebraic points in (7). The period normalization $`\omega_0`$ need not be algebraic.

Put $`d_1=0`$, $`d_4=iT/2`$, the respective theta zeros modulo $`\Lambda`$. Introduce the meromorphic function of a new variable $`w`$
```math
       \mathscr R(w)=
       \left(\frac{\vartheta_j(\beta-w)}
                  {\vartheta_j(\beta+w)}\right)^q .                 \tag{8}
```
It is elliptic for $`\Lambda`$. Indeed translation by $`\pi`$ preserves the quotient, and translation by $`iT`$ multiplies the quotient before taking powers by $`e^{4i\beta}`$, whose $`q`$th power is one. It has a zero of order $`q`$ at $`[\beta-d_j]`$, a pole of order $`q`$ at $`[-\beta+d_j]`$ and no others. These are distinct because $`0<2\beta<\pi`$, and both are torsion since $`\beta/\pi`$ is rational. Also $`\mathscr R(0)=1`$.

It follows that $`\mathscr R`$ is defined over $`k`$: its divisor and the normalizing value are algebraic. For clarity, the divisor specifies a one-dimensional space of functions up to scaling over $`\mathbb C`$. This space is obtained from the same Riemann–Roch space over $`k`$ by scalar extension, and evaluation at $`[0]`$ fixes the scalar over $`k`$. No arithmetic assertion about a bare theta value is required. The phase equality in (5) gives $`\mathscr R(\alpha)=1`$; the two theta values there cannot both vanish since the zero and pole classes in (8) are distinct. As $`\mathscr R`$ is nonconstant, the point $`[\alpha]`$ is algebraic.

Now put
```math
                           \Omega=d\log V .
```
By the constant multipliers in (5), this is a genuine differential on $`E`$. Its only poles are simple at $`O=[0]`$ and $`P=[\alpha+d_j]`$, with residues $`-1,+1`$. The two points are algebraic by the preceding paragraph. They are distinct: if they coincided, $`V`$ would have no zeros or poles, so $`V'/V`$ would be constant by ellipticity and would have to vanish by $`V'(\pi/2)=0`$. This would contradict $`|\eta|\ne1`$.

At the torsion point $`[\pi/2]`$ the denominator in (4) is nonzero. The numerator cannot vanish there either, since its zeros are simple whereas $`V'(\pi/2)=0`$. Hence
```math
                          \Omega\big|_{[\pi/2]}=0 .                 \tag{9}
```
Prescribing the two simple poles, the two residues and this zero specifies the differential uniquely: the difference of two candidates would be a holomorphic differential vanishing somewhere on an elliptic curve. These linear conditions are defined over $`k`$ in $`H^0(E,\Omega^1_E(O+P))`$. Existence over $`\mathbb C`$ and uniqueness show that $`\Omega`$ is defined over $`k`$. In particular (9) is a condition on a differential, not a claim that a complex angular coordinate is algebraic.

Take a horizontal period path $`z\to z+\pi`$ avoiding all zeros and poles of $`V`$. The $`\Omega`$-integral belongs to $`\pi i\mathbb Z`$ by the first multiplier in (5), and the cycle projects to a nonzero homology class on $`E`$. Lemma 3 makes every period purely imaginary. But a path $`z\to z+iT`$ avoiding the zeros and poles has integral with real part $`\log|\eta|\ne0`$. This contradiction proves transcendence of $`m`$.

### 5. Passing to the geometric parameters

We justify that no algebraic axis ratio can be hidden behind a transcendental elliptic parameter. For the mark in question the class $`[J\omega_0]=[\pi p/q]`$ has order $`q`$ on the torus of (7). Thus the real analytic function
```math
                       x(m)=\operatorname{sn}^2(2pK(m)/q\mid m)
```
is algebraic **as a function of** $`m`$. For example, multiplication by $`q`$ on the nonsingular cubic family (7), with the section $`(0,0)`$ as identity, has finite kernel over the base $`m\ne0,1`$. The $`x`$-coordinate at a non-polar torsion section therefore satisfies a nontrivial polynomial equation over $`\overline{\mathbb Q}(m)`$, by elimination or the division polynomials. Our real branch has finite $`x`$ and is among these sections locally. Clearing denominators and continuing analytically gives a polynomial relation on $`(0,1)`$. The same holds for $`t,\gamma,b`$ by (1).

Each of these three functions is nonconstant. In fact $`t\to\sin(\pi p/q)`$ at zero and $`t\to1`$ at one. To see the latter, $`\arcsin t`$ is the $`2p/q`$ quantile on $`[0,\pi/2]`$ of the density proportional to $`(1-m\sin^2\phi)^{-1/2}`$, whose normalized mass tends to the upper endpoint. Consequently $`\gamma`$ tends from zero to one. And the quarter-period shift gives
```math
 b=\operatorname{dn}((1-2p/q)K\mid m)
    =\sqrt{1-m\operatorname{sn}^2((1-2p/q)K\mid m)}.
```
The corresponding quantile gives $`b\to0`$ at one, whereas $`b\to1`$ at zero. This also gives existence of a matching comparison for any axis ratio, separately at each mark.

For a nonconstant branch $`Y(m)`$ just described, choose an irreducible relation $`A(m,Y(m))=0`$ over $`k`$; one irreducible factor of a polynomial relation vanishes identically by real analyticity. If $`Y(m_0)=y_0\in k`$, then $`A(X,y_0)`$ is not the zero polynomial, since otherwise $`Y-y_0`$ divides the irreducible $`A(X,Y)`$ and the branch is constant. Hence $`m_0`$ is algebraic. This proves Theorem 1.

### 6. The boundary cannot even have an algebraic arc

The proof here needs no transcendence theorem. Assume an equality in (2) and rotate to a maximizing orientation. By the one-mark calibration the support $`h`$ then belongs to the kernel in §2. If $`m=0`$ it already has the elementary form. Otherwise suppose $`h`$ is algebraic over $`\mathbb C(e^{i\theta})`$ on an open angular interval. From (3), $`F`$ is algebraic over the field of meromorphic functions with common periods $`4K,4iK'`$. Indeed $`\operatorname{sn},\operatorname{cn}`$ have these periods and $`\sqrt D`$ is algebraic over that field. The relation for $`h`$ can be substituted locally since the angular map is nonconstant. After eliminating the square root, a nonzero polynomial relation for $`F`$ holds globally by meromorphic continuation.

The translates $`F(u+4niK')`$ all satisfy the **same** nonzero polynomial over this field. In the field of meromorphic functions on the plane a polynomial has only finitely many roots. Hence $`F`$ has a nonzero multiple of $`4iK'`$ as period. In the eigenvector decomposition of §2 this excludes every component with $`|\eta|\ne1`$. It follows that $`h`$ is the sum of a multiple of $`H`$ and a first harmonic. The multiple is positive since $`h`$ has positive mean. This gives the support-function assertion of Theorem 2.

Finally, suppose a nontrivial open boundary arc were contained in a real plane algebraic curve. Since $`h`$ is analytic, the support point
```math
 X(\theta)=h(\theta)n_\theta+h'(\theta)\tau_\theta,\quad
 n_\theta=(\cos\theta,\sin\theta),\quad
 \tau_\theta=(-\sin\theta,\cos\theta)
```
parametrizes the boundary; differentiability gives a unique supporting point at each normal. The inverse image of the arc contains an open angular interval. Since $`X'=(h+h'')\tau_\theta`$ and $`h+h''`$ is not identically zero, there is a smaller interval of regular points. Choose a real irreducible polynomial factor $`A`$ vanishing on that subarc by analyticity. We may further restrict to a nonsingular subarc, as a square-free plane curve in characteristic zero has only finitely many singular points. Then $`\nabla A(X)`$ is parallel to $`n_\theta`$. Writing $`(x,y)=X(\theta)`$,
```math
 e^{2i\theta}=\frac{A_x+iA_y}{A_x-iA_y},\qquad
 h(\theta)^2=\frac{(xA_x+yA_y)^2}{A_x^2+A_y^2}.
```
Both are rational functions on the algebraic curve. They are therefore algebraically dependent, since the function field of a curve has transcendence degree one (or work on a complex irreducible component containing the subarc). The first is nonconstant. This is an algebraic relation for $`h`$ over $`\mathbb C(e^{i\theta})`$, already ruled out for a non-elementary equality. Theorem 2 follows.
