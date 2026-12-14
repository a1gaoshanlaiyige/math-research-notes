# Odd and even Poncelet spectra: a sharp division at $`q-2p=2`$
## The alternating mode, width-preserving resonances, and optimal stability

*Research draft. Not externally refereed or formally verified. This companion to [Which inscribed stars single out an ellipse?](which-inscribed-stars-single-out-an-ellipse.md) (called [S] below) completes the denominator classification. We use [S] §§1–2 for geometry and §§5–6 for scalar theta analysis, but give a separate differential-system argument that works even when opposite normals lie in the same polygon.*

> **导读**　给定同一种加权平均宽度，哪种绕数的最长内接多边形能把椭圆认出来？答案只看 $`d=q-2p`$。若 $`d\le2`$，所有离心率都能认出。若 $`d\ge3`$，会出现无穷多个例外。
>
> 把条件加强为**每个方向都等宽**，分界移到 $`d\le2`$ 或 $`d=4`$。最小的中间例子是六边形绕一圈：只量一次加权平均会失手，逐向等宽则不会。另一个奇偶差别在误差估计上。偶数边多出一个交错振动，某些很快的起伏几乎不改变弦方向，稳定性恰好少了一阶导数。

### 1. Statements

Fix coprime integers $`0<p<q/2`$ and write $`d=q-2p`$. Let $`L_{p,q}`$ be maximum inscribed perimeter with $`q`$ edges and winding $`p`$, allowing repeated vertices as in [S]. Write $`h`$ for the support function of a planar convex body with interior and use
```math
 \overline W_\gamma(h)
 =\frac1{4K(\gamma)}\int_0^{2\pi}
      \frac{h(\theta)}{\sqrt{1-\gamma\cos^2\theta}}\,d\theta,
 \qquad W_\gamma(h)=\max_\psi\overline W_\gamma(h(\cdot+\psi)).
```
The elliptic argument is the parameter, not the modulus. Parametrize the comparison ellipse $`E`$ of semiaxes $`1,b`$ and support $`H`$ by
```math
 \begin{gathered}
  0\le m<1,\quad K=K(m),\quad J=2pK/q,\quad t=\operatorname{sn}(J\mid m),
  \quad \gamma=mt^2,\quad b^2=(1-m)/(1-\gamma),\\
  C=\frac{2t K(\gamma)}{K(m)},\qquad
  \mathscr D(h)=L_{p,q}(h)/q-C W_\gamma(h).
 \end{gathered}                                                      \tag{1}
```
Here $`m\mapsto\gamma`$ is a bijection onto $`[0,1)`$, as in [S]. Its ellipses exhaust all axis ratios: $`b=1`$ at $`m=0`$, $`b\to0`$ at $`m\uparrow1`$, and the confocal billiard rotation number at fixed ellipse is strictly increasing in the caustic parameter. For each $`\gamma`$, (1) fixes the comparison shape.

**Theorem A.** For all these fractions, $`\mathscr D(h)\ge0`$ with equality for $`E`$ and all similarities. The following distinctions are exact.

1. *One scalar width.* If $`d\le2`$ equality always forces similarity; if $`d\ge3`$ the equality classification fails at infinitely many parameters $`\gamma`$, locally finite in $`[0,1)`$ and accumulating at $`1`$.
2. *All directional widths.* Suppose $`h(\theta)+h(\theta+\pi)=2H(\theta)`$ for all $`\theta`$. Then $`L_{p,q}(h)\ge L_{p,q}(H)`$, and equality requires a translate of $`E`$ for every parameter exactly when $`d\in\{1,2,4\}`$. At every other $`d`$ there are infinitely many parameters with analytic two-dimensional families of nonellipses matching all the widths, the length and the full graph of the maximizing reflection directions versus the normal angle.
3. *Even-denominator stability.* For each fixed even $`q`$ at nonexceptional $`\gamma`$ in part 1,
```math
 \mathscr D(h)\ge\frac{c}{\operatorname{diam}(h)}
    \inf_{\psi,x}\|h(\cdot+\psi)-x\cdot n
                         -(W_\gamma(h)/W_\gamma(H))H\|_{L^2}^2,     \tag{2}
```
where $`n=(\cos\theta,\sin\theta)`$ and $`c>0`$ may depend on $`p,q,\gamma`$. No positive Sobolev order can replace $`L^2`$, even for arbitrarily small analytic perturbations. In contrast, for odd denominators the sharp order is $`H^1`$ by [S].
4. In the all-widths class of part 2, away from its own exceptions the sharp order on the distance to translations of $`H`$ is $`H^1`$ for $`q\equiv0\bmod4`$ and $`L^2`$ for $`q\equiv2\bmod4`$. The quadratic power at fixed size is sharp in all these assertions.

In part 1 at an exceptional parameter one can normalize by homothety to keep $`W_\gamma`$ fixed. In particular the failure is not a scaling ambiguity. No assertion concerns reconstruction from a single unnormalized marked length.

### 2. The singular cyclic problem

The comparison in [S, §2] used no parity hypothesis. We recall the data. Put
```math
 \Delta=2J,\quad \lambda=bt,\quad R=\sqrt{1-\lambda^2},\quad
 D=1-(1-b^2)\operatorname{sn}^2u,\quad \nu=\operatorname{dn}u,\quad
 s=\lambda/\sqrt D,\quad c=R\nu/\sqrt D .
```
The oriented ellipse point is $`(\operatorname{sn}u,-b\operatorname{cn}u)`$, with normal $`n=(b\operatorname{sn}u,-\operatorname{cn}u)/\sqrt D`$ and $`\theta'_u=b\nu/D=sc/k`$, where $`k=\lambda R/b`$. The next-normal map $`\mathcal T`$ adds $`\Delta`$ to $`u`$ modulo $`4K`$. In direction $`w`$ of this edge, the signed perpendicular projection of the corresponding chord of $`h`$ is
```math
 \mathcal A h=s h'+(s h')\circ\mathcal T+c h-(c h)\circ\mathcal T,
                                                                    \tag{3}
```
using normal-angle derivatives. By [S, Lemma 3] and rotating the body,
```math
 \frac{L_{p,q}(h)}q-C\overline W_\gamma(h)
        \ \ge\ \frac{\|\mathcal A h\|_{L^2(du/(4K))}^2}
                     {2\operatorname{diam}(h)}.                     \tag{4}
```
The converse for smooth kernel supports of positive curvature follows by the same calibration. Thus the kernel decides exact uniqueness and gives exact, not merely infinitesimal, equality families.

We focus on even $`q=2r`$, so $`p`$ is odd, $`r\ge2`$. Resolve the two central parities $`f(\theta+\pi)=\epsilon f(\theta)`$, $`\epsilon=\pm1`$. Setting
```math
 F(u)=\sqrt{D(u)}\, f(\theta(u)),\quad
 a=\frac{D'}{2D},\quad \ell=\frac{\nu}{D},\quad \kappa=\frac{bR}{\lambda},
```
introduce the translates $`F_j=F(u+j\Delta)`$, and similarly for the coefficients. Subscripts are twisted by $`F_{j+r}=\epsilon F_j`$ and $`Z_{j+r}=\epsilon Z_j`$, whereas $`a,\ell,\nu,D`$ have ordinary period $`r`$ in the index. In these variables (3) vanishes exactly when
```math
 \begin{split}
 F'_j&=a_j F_j+\nu_j Z_j,\\
 Z_j+Z_{j+1}&=\kappa(\ell_{j+1}F_{j+1}-\ell_j F_j).
 \end{split}                                                        \tag{5}
```
Here primes in (5) denote $`u`$ derivatives. Indeed $`s f'_\theta=(\lambda/b)(F'-aF)/\nu`$, $`cf=R\ell F`$.

If $`\epsilon\ne(-1)^r`$, the second row is invertible for $`Z`$. In the other sector it is solvable exactly on the moving hyperplane
```math
 \mathscr C(u,F)=\sum_{j=0}^{r-1}(-1)^j\ell_j F_j=0,              \tag{6}
```
where $`Z`$ is fixed up to adding $`((-1)^j Z_*)_j`$. Differentiate (6), inserting the first row of (5). The coefficient of $`Z_*`$ is
```math
 S=\sum_{j=0}^{r-1}\nu_j\ell_j
       =R^{-2}\sum_{j=0}^{r-1}(1-\lambda^2/D_j)>0                \tag{7}
```
on the real line. This determines $`Z`$ uniquely. Thus every $`H^1`$ solution is analytic on the real circle by an ordinary differential system, including in the constrained sector. The reasoning applies almost everywhere before regularity, since the original translates are absolutely continuous. A real $`4K`$-periodic solution with translate compatibility gives back a kernel element by division by $`\sqrt D`$.

A useful conserved form is
```math
 \mathcal B(F,G)=\sum_{j=0}^{r-1} F_j G_j /D_j .
                                                                    \tag{8}
```
Indeed for the vector $`V=(f_j)`$, set $`Y_j=c_j f_j`$, $`U_j=k f'_j/c_j`$ in real $`u`$ with derivative in $`u`$. Equation (3) says $`U+Y=P(Y-U)`$ for the twisted cyclic orthogonal shift $`P`$. Taking squared norms gives $`\sum_j f_j f'_j=0`$. Polarize and then complexify. This argument does not invert $`I+P`$.

### 3. A collision with a pole

For $`m>0`$ put $`K'=K(1-m)`$, $`A=K-J`$. The period lattice of $`D`$ is generated by $`2K,2iK'`$, and $`\nu`$ changes sign under the imaginary generator. By the Jacobi identities [S, (17)], $`D`$ has a double pole at $`iK'`$ and two simple zeros at $`\pm A+iK'`$ modulo this lattice. The translates by $`j\Delta`$, $`0\le j<r`$, are distinct modulo $`2K`$ since $`\gcd(p,r)=1`$. Each zero thus comes in precisely one consecutive pair, because $`A+\Delta=-A+2K`$. Unlike in the odd case that pair may meet a pole of a **third** translate. Formula (7) is nevertheless a strictly positive constant: the residues of $`1/D`$ at the paired zeros cancel, so the sum in (7) is elliptic without poles.

**Lemma 1.** The scalar $`F`$ of any kernel element in either sector extends meromorphically, with at most simple poles at $`iK'`$ modulo $`2K,2iK'`$. It satisfies
```math
 F(A+iK')=F(-A+2K+iK'),\qquad F'(K+iK')=0 .                       \tag{9}
```

*Proof.* Away from the indicated poles and zeros of the $`D_j`$, relations (5)–(7) give a regular differential system, even at a zero of $`\nu_j`$ where the first row simply forces $`F'_j=0`$. For any pole of $`D_h`$ at local coordinate $`z=0`$, use $`W=zF_h`$ as unknown: $`a_h=-1/z+O(1)`$, $`\nu_h=O(1/z)`$, $`\ell_h=O(z)`$, so $`\ell_h F_h`$ is regular in $`W`$ and
```math
 W'=(a_h+1/z)W+z\nu_h Z_h.
```
This resolves an isolated pole: the recurrence for $`Z`$ is regular in the new coordinates, with its free coefficient in the singular sector determined by the derivative of the now regular (6), still with coefficient (7).

At a zero pair choose the index origin so that 0 and 1 correspond to $`A+iK'`$ and $`-A+2K+iK'`$ up to a common lattice shift. Cyclically relabelling a twisted vector uses its signed extension to all integer indices. At $`z=0`$ we have
```math
 \nu_0=-\nu_1=\pm i\lambda/R,\quad
 D'_0=-D'_1=2b\lambda/R,\qquad
 \operatorname{res}(\kappa\nu_0\ell_0)=-1/2,\quad
 \operatorname{res}(\kappa\nu_1\ell_1)=1/2 .
```
In particular $`\ell_0`$ and $`\ell_1`$ have equal residues. In addition to the pole substitution if needed, set
```math
 F_1=F_0+zV,\qquad Z_0=\kappa\ell_0 F_0+Z .
```
The remaining recurrences of (5) yield
```math
 Z_1=\kappa\ell_1 F_1-2\kappa\ell_0 F_0-Z,\quad
 Z_2=\kappa\ell_2 F_2-2\kappa(\ell_1 F_1-\ell_0 F_0)+Z
```
when index 2 is present. All $`Z_j`$ for $`2\le j<r`$ are regular linear expressions in the new unknowns and $`Z`$; this includes the possible pole index $`h`$. The closing row reads
```math
 Z_{r-1}+\kappa\ell_{r-1}F_{r-1}+\epsilon Z=0 .
```
It is regular even for $`r=2`$ by the formula for $`Z_1`$. Its coefficient on $`Z`$ is $`(-1)^{r-1}+\epsilon`$, nonzero in the unconstrained sector.

For the differential rows put $`A_j=a_j+\kappa\nu_j\ell_j`$. Then $`A_0`$ is regular, $`A_1=1/z+O(1)`$, and
```math
 \begin{split}
 F'_0&=A_0F_0+\nu_0 Z,\\
 (F_1-F_0)'&=A_1(F_1-F_0)
     +(A_1-2\kappa\nu_1\ell_0-A_0)F_0-(\nu_0+\nu_1)Z .
 \end{split}
```
The bracket multiplying $`F_0`$ is $`O(z)`$. Indeed the untwisted local two-row solution $`F_0=F_1=1`$ from homothety has $`Z=-A_0/\nu_0`$ regular, and $`\nu_0+\nu_1=O(z)`$. Thus the equation for $`V`$ is regular after division by $`z`$. All rows now have analytic coefficients in the new coordinates and the variable $`Z`$.

In the constrained sector (6) is regular too, since $`\ell_0 F_0-\ell_1 F_1`$ is. Its derivative along these regular rows has coefficient (7) on $`Z`$: on the punctured disk varying $`Z`$ changes $`F'_j`$ by $`(-1)^j\nu_j`$ times the variation. The coefficient is a nonzero constant and persists at the center. Thus the regularized system is an ordinary analytic system also in this sector. We obtain trivial local monodromy and hence single-valued meromorphic continuation, with the translate relations intact. The pair substitution gives the first assertion in (9). If $`\nu_j=0`$ at a collision then $`j`$ is outside the pair and distinct from the pole index, so $`Z_j`$ is regular, $`a_j=0`$, and (5) gives $`F'_j=0`$ there as well. This proves the second assertion. $`\square`$

### 4. Why the same scalar equations suffice

By (5) the imaginary shift $`2iK'`$ preserves the scalar solution space: simultaneously replace $`Z_j`$ by the negative of its translate. The bilinear form (8) is nondegenerate on the real space and isometric under this shift on complexification. As in [S, §4], the eigenvectors span: their complex span is conjugation invariant, hence nondegenerate, and a nonzero invariant orthogonal complement would contain an eigenvector. This argument uses positivity on real solutions, not positivity at complex points.

Put $`T=\pi K'/K`$, $`\omega=\pi/(2K)`$, $`\beta=\omega A=\pi d/(2q)`$. By Lemma 1 and the one-dimensional theta-quotient argument of [S, Lemma 5], an eigenfunction with multiplier $`\eta=e^{2i\alpha}`$ under $`2iK'`$ has, up to scalar,
```math
 F(iK'+z/\omega)=\frac{\vartheta_j(z-\alpha)}{\vartheta_1(z)},
 \qquad
 \vartheta_j(\beta-\alpha)=\vartheta_j(\beta+\alpha),\qquad
 \vartheta_l'(\alpha)=0,                                           \tag{10}
```
where $`(j,l)=(1,2)`$ for $`\epsilon=1`$ and $`(4,3)`$ for $`\epsilon=-1`$. The nome is $`e^{-T}`$. Only necessity has been used here.

We recall the scalar classification in [S, §§5–6], which uses only $`0<\beta<\pi/2`$ in the theta analysis. Beyond the three obvious solutions (homothety and translations), a multiplier pair must be
```math
 \eta=-\exp(\mp 2v),\qquad v=NT+y,\quad 0<y<T/2,\qquad
 N\in\{\tfrac12,1,\tfrac32,\ldots\}.
```
Integer $`N`$ corresponds to $`\epsilon=-1`$, half-odd-integer $`N`$ to $`\epsilon=1`$. For each $`N`$ the unique $`y=y_N(T)`$ is given by
```math
 N=-\tfrac12\partial_y\log\vartheta_4(i y).
```
The remaining necessary and sufficient condition for (10) is
```math
 P_N(T):=-\arg\vartheta_3(\beta+i y_N(T))=\delta_N,\quad
 \delta_N=\frac{\pi}q((2Np)\bmod q),\qquad 0<\delta_N<\beta.            \tag{11}
```
The argument starts at zero when $`y=0`$. For each $`N`$ a solution in $`T>0`$ occurs if and only if
```math
 0<\delta_N<\beta-\arctan\!\left(\frac{\tan\beta}{2N+1}\right).       \tag{12}
```
There are finitely many solutions per $`N`$, and only finitely many across all $`N`$ on every $`T\ge T_0>0`$. In [S] the parity of $`q`$ was needed for passage from the geometry to scalar tests, not for the phase-window analysis proving (11)–(12).

**Lemma 2 (no missing edge equation).** Every additional theta pair admitted by (11) gives actual solutions of (5), also in the constrained sector.

*Proof.* Take (10) and form
```math
 U(u)=\frac{F'-aF}{\nu}(u)+\kappa\ell(u)F(u)
      +\frac{F'-aF}{\nu}(u+\Delta)-\kappa\ell(u+\Delta)F(u+\Delta).
                                                                    \tag{13}
```
We show $`U`$ is entire. At a pole of $`\nu`$, the derivative term loses its possible double pole against $`aF`$; division by $`\nu`$ removes what is left, and $`\ell`$ vanishes. At a zero of $`\nu`$, $`a`$ vanishes and $`F'=0`$ by (9), a consequence of (10). The zero is simple. At the first zero of $`D`$ (argument $`A+iK'`$), the minus expression $`(F'-aF)/\nu-\kappa\ell F`$ is regular since $`\operatorname{res}(a+\kappa\nu\ell)=0`$. At the second zero (argument $`-A+2K+iK'`$) the plus expression is regular for the corresponding reason. The only remaining poles in (13) therefore occur together, with total residue
```math
 -F(u)/\nu(u)-F(u+\Delta)/\nu(u+\Delta)=0
```
by equal values in (9) and opposite $`\nu`$ at the pair. These checks are unchanged by simultaneous lattice shifts.

The entire function $`U`$ has real period $`4K`$ and imaginary multiplier $`-\eta`$. Its Fourier-Laurent expansion in $`\exp(i\omega u)`$ can be nonzero only if $`-\eta=\exp(-nT)`$ for some integer $`n`$. This is impossible since $`2v/T=2N+2y/T`$ lies strictly between consecutive integers. Thus $`U=0`$. Taking $`Z=(F'-aF)/\nu`$ on the real line gives (5) including the closing row; (6) then follows whenever required. $`\square`$

Consequently for all fractions with $`m>0`$,
```math
 \dim_{\mathbb R}\ker\mathcal A
   =3+2\#\{N:\ (11)\text{ holds}\}.                                \tag{14}
```
The centrally odd part has dimension $`2`$ plus twice the count restricted to positive integers $`N`$. For $`m=0`$ there are only the three elementary directions. In fact a Fourier mode of index $`n\ge2`$ could solve (3) only if $`\tan(n\pi p/q)=n\tan(\pi p/q)`$, as studied in [Cyr](https://arxiv.org/abs/1103.5072); if the left tangent is undefined, (3) directly excludes the mode because $`c>0`$.

For a self-contained exclusion when both tangents are finite, put $`\zeta=e^{2\pi i p/q}`$. The equation becomes $`n(\zeta-1)(\zeta^n+1)=(\zeta+1)(\zeta^n-1)`$. Both sides are nonzero; every conjugate of the right side has modulus strictly below $`4`$ since the order of $`\zeta`$ is at least three. Taking absolute field norms in $`\mathbb Q(\zeta)`$ and using the integral nonzero norm of $`(\zeta-1)(\zeta^n+1)`$ gives $`n<4`$. The double- and triple-angle formulas exclude $`n=2,3`$ for a nonzero finite tangent.

We finish the arithmetic distinction. The residues $`(2Np)\bmod q`$ run through the full grid as $`2N`$ runs through positive integers. If $`d\le2`$, no positive grid point is strictly below $`\beta`$. If $`d>2`$, arbitrarily large $`N`$ have residue $`1`$ and eventually satisfy (12). Requiring $`N`$ integer instead, the smallest positive grid residue is $`1`$ when $`q`$ is odd and $`2`$ when $`q`$ is even. In either case it recurs for arbitrarily large integers. This gives no odd-sector exceptions precisely for $`d=1`$ in the odd case, and $`d=2,4`$ in the even case. By (11)–(12) all failure sets just obtained are locally finite in $`[0,1)`$ and infinite when nonempty.

For clarity on the geometry, a pair from (14) supplies two real kernel perturbations by taking real and imaginary parts on the real circle and dividing by $`\sqrt D`$. Their independent multiplier lines are distinct from the three elementary ones. Small linear combinations added to $`H`$ preserve positive curvature, the prescribed edge directions, and equality in the oriented comparison (4), hence equality in (1). A similar copy of $`E`$ with oriented equality must lie in the span of $`H`$ and translations by the strict orientation comparison in [S, §6]. For integer $`N`$ the new directions are centrally odd, so all widths are unchanged and no nonzero perturbation is an ellipse. Conversely, if $`h`$ has the same directional widths as $`H`$, then $`h-H`$ is centrally odd; equality forces it into this part of the kernel by (4). This proves parts 1 and 2 of Theorem A.

**Six vertices.** At $`p/q=1/6`$ take $`N=7/2`$. Here $`\delta_N=\pi/6`$ and $`\beta=\pi/3`$. Criterion (12) holds because $`\sqrt3/8<1/\sqrt3`$. There are additional equality shapes after fixing the single scalar $`W_\gamma`$ for the corresponding parameter. But $`d=4`$, so the directional-width condition admits none beyond translations, at this or any other parameter.

### 5. The estimate lost to the alternating mode

For this section use the full $`q`$-cycle on the real line with no twist, and put
```math
 V_j=f(\theta(u+j\Delta)),\quad G_j=(\mathcal A f)(\theta(u+j\Delta)),
 \quad M=\operatorname{diag}(c_j),\quad
 a_*=\big((-1)^j\big)_{j=0}^{q-1}.
```
Here $`P`$ is the untwisted cyclic shift. From (3),
```math
 G=k(I+P)M^{-1}V'+(I-P)M V,\qquad
 a_*^{\mathsf T}G=2a_*^{\mathsf T}M V.
```
Define
```math
 \zeta=\frac{a_*^{\mathsf T}MV}{a_*^{\mathsf T}M^2a_*},\qquad
 W=V-\zeta M a_* .
```
Then $`\|\zeta\|_2\le C_0\|G\|_2`$ and $`a_*^{\mathsf T}M W=0`$. The derivative of $`\zeta`$ drops out of $`(I+P)M^{-1}W'`$. Thus that expression is bounded in $`L^2`$ by $`C_1(\|G\|_2+\|V\|_2)`$. Also $`a_*^{\mathsf T}M W'=-a_*^{\mathsf T}M'W`$ has this bound. The joint linear map
```math
 z\longmapsto\big((I+P)M^{-1}z,\ a_*^{\mathsf T}Mz\big)
```
is uniformly bounded below: the first component has kernel spanned by $`M a_*`$ and the second does not vanish there. We conclude
```math
 \|W\|_{H^1}+\|V-W\|_2\le C_2(\|G\|_2+\|V\|_2),\qquad
 \|V-W\|_2\le C_3\|G\|_2.                                         \tag{15}
```
A compactness contradiction now gives
```math
 \operatorname{dist}_{L^2}(f,\ker\mathcal A)\le C_4\|\mathcal A f\|_2
 \qquad (f\in H^1).                                               \tag{16}
```
Indeed take normalized $`L^2`$ vectors perpendicular to the kernel with images tending to zero. The corrected vectors $`W`$ have an $`H^1`$ weakly convergent subsequence converging strongly in $`L^2`$. The vectors $`V`$ have the same strong limit; it retains the translate structure and is $`H^1`$. The differential expression for $`G`$ passes to the limit in distributions. This produces a nonzero vector in the kernel perpendicular to itself. The argument works equally on either central parity. When $`r=q/2`$ is even, on the centrally odd part $`\zeta=0`$ by pairing opposite indices. We then have the full $`H^1`$ estimate modulo the kernel by (15) and (16).

Apply (16) in a maximizing orientation in (1). When the kernel has just three directions, the projection $`f\mapsto f-\overline W_\gamma(f)H/\overline W_\gamma(H)`$ is bounded on $`L^2`$, preserves translations and kills $`H`$, giving (2). On the all-widths class apply the relevant estimate directly to $`h-H`$ of odd central parity in (4). This gives the positive assertions in parts 3 and 4.

### 6. Sharpness: a phase-localized second-order correction

An alternating high frequency cancels from the principal derivative part of (3). To turn that observation into an upper bound for a *maximum*, two further issues must be handled: a nonconstant first variation and localization in the initial phase. This section treats both. All perturbations below can be chosen analytic.

Write $`\xi=\omega u`$ for the $`2\pi`$-periodic phase and denote orbit summation by
```math
 \mathcal L_f(u)=2\sum_{j=0}^{q-1}s_j f_j,\qquad
 Q_f(u)=\sum_{j=0}^{q-1}|(\mathcal A f)_j|^2
```
for real $`f`$. The shift-invariant $`Q_f`$ has phase average $`q\|\mathcal A f\|_{L^2(du/(4K))}^2`$.

**Lemma 3 (a dual upper bound).** Suppose $`\mathcal L_f\equiv0`$. For fixed smooth $`f,g`$ one has
```math
 \limsup_{\epsilon\to0}
 \frac{L_{p,q}(H+\epsilon f+\epsilon^2 g)-L_{p,q}(H)}{\epsilon^2}
 \le\max_u\{\mathcal L_g(u)+C_5 Q_f(u)\},                         \tag{17}
```
where $`C_5`$ depends only on the reference and the fraction.

*Proof.* Parametrize a tuple of unit edge directions $`w_j`$ by their angles near the compact reference family. For the nonzero differences $`w_{j-1}-w_j`$ let $`\theta_j`$ be their arguments. For any function $`h`$ define the linear expression
```math
 \mathcal P_h(w)=\sum_j |w_{j-1}-w_j|h(\theta_j).
```
A maximizing polygon for $`h=H+\epsilon f+\epsilon^2g`$ has vertices in the interior of the lifted increment constraints for small $`\epsilon`$: otherwise a subsequential limit would violate the calibration at $`H`$. Its directions approach the reference family by compactness. Stationarity and the signs near that family imply that its vertex normals are precisely $`\theta_j`$. Thus $`L_{p,q}(h)=\mathcal P_h(w)`$ there. We need no global unconstrained maximization over $`w`$.

For any such nearby tuple let $`w^0`$ be the reference directions from the orbit with initial normal $`\theta_0`$. There is a uniform $`c_0>0`$ with
```math
 L_{p,q}(H)-\mathcal P_H(w)\ \ge\ c_0 |w-w^0|^2,                  \tag{18}
```
using local angular differences. Indeed the normals form an admissible polygon by continuous lifting near the family. Its reference perimeter gap controls $`\sum|\theta_{j+1}-\mathcal T\theta_j|^2`$ by the strictly quadratic calibration of [S, §7]. This controls squared distances from all normals to the orbit from $`\theta_0`$. The remaining gap between that polygon's perimeter and the projection sum $`\mathcal P_H(w)`$ is a sum of edge lengths times $`1-\cos`$ of the corresponding direction errors, controlling those errors since the reference lengths are bounded below here. Smooth dependence of the true reference chord directions on both endpoint normals proves (18).

At $`w^0`$ we have $`\mathcal P_f=\mathcal L_f=0`$. Its angular gradient has components $`(\mathcal A f)_j`$. Indeed the positively homogeneous extension of $`f`$ has gradient $`f n+f'\tau`$ at a vector with direction $`n`$, so differentiating the two terms containing $`w_j`$ gives the signed perpendicular chord in (3). Thus, with $`D_w=|w-w^0|`$,
```math
 \mathcal P_h(w)-L_{p,q}(H)
 \le -c_0D_w^2+|\epsilon|\sqrt{Q_f}D_w
       +O_f(|\epsilon|D_w^2)+\epsilon^2(\mathcal L_g+O_g(D_w)).
```
Use $`D_w=o(1)`$ on maximizing polygons, absorb the quadratic remainder, and complete the square. This proves (17) with a uniform $`C_5`$. $`\square`$

**Consequences.** Choose
```math
 g(\theta(u))=-\frac{C_5 Q_f(u)}{2q s(u)}.
```
This is analytic for analytic $`f`$, and $`\mathcal L_g=-C_5 Q_f`$ by shift invariance. By [S, (8)], $`C\overline W_\gamma(f)=0`$ and $`C\overline W_\gamma(g)=-C_5\|\mathcal A f\|_2^2`$, with $`du/(4K)`$ probability. It follows that
```math
 0\le \limsup_{\epsilon\to0}
  \frac{\mathscr D(H+\epsilon f+\epsilon^2g)}{\epsilon^2}
      \le C_5\|\mathcal A f\|_2^2.                                \tag{19}
```
Using the maximum over orientations can only decrease this deficit relative to the oriented one. Crucially, (19) costs the *average* of $`Q_f`$, not its maximum. The limit is taken for each fixed test function; no uniform bound on its second derivatives is assumed.

**A localized sequence.** Let
```math
 B(u)=\sum_{j=0}^{q-1}(-1)^j s_j c_j.
```
It changes sign under $`u\mapsto u+\Delta`$, so has a zero $`u_0`$ (identical vanishing is allowed). For positive integers $`n`$ define
```math
 a_n(u)=\cos\!\left(\tfrac{q\omega}{2}(u-u_0)\right)
       \exp\!\left(-n^2\sin^2\!\left(\tfrac{q\omega}{2}(u-u_0)\right)\right),
 \qquad
 f_n(\theta(u))=\left(c(u)-\frac{B(u)}{q s(u)}\right)a_n(u).       \tag{20}
```
The envelope $`a_n`$ is $`4K`$-periodic and alternating under $`\Delta`$ since $`p`$ is odd. Thus $`\mathcal L_{f_n}=0`$ exactly. Uniformly in $`n`$,
```math
 \|f_n\|_{L^2}^2\asymp n^{-1},\qquad \|f_n\|_{L^1}=O(n^{-1}),
 \qquad \|\mathcal A f_n\|_{L^2}^2=O(n^{-1}).                      \tag{21}
```
For the first two bounds the peaks have width comparable to $`1/n`$, and the smooth prefactor equals $`c>0`$ at all the peaks: their centers are the orbit of $`u_0`$. More explicitly, with $`z`$ the distance to that finite orbit on the phase circle, $`|a_n|\le C_6e^{-c_6 n^2z^2}`$ and $`|a_n'|\le C_7(1+n^2z)e^{-c_6n^2z^2}`$, with a fixed lower bound on $`|a_n|`$ in a sufficiently small multiple of $`1/n`$ around the peaks. For the last estimate the derivative of $`a_n`$ in $`\mathcal A(c a_n)`$ cancels exactly by $`sc/\theta'_u=k`$ and alternation. In the other term it is multiplied by $`B=O(z)`$. Thus $`|\mathcal A f_n|\le C_8(1+n^2 z^2)e^{-c_6 n^2 z^2}`$, proving (21).

Let $`\mathscr M`$ be the set of support functions of all similar copies of $`E`$, and $`\mathcal V=\operatorname{span}\{H,H',\cos\theta,\sin\theta\}`$. At any Sobolev order $`\sigma\ge0`$, for fixed $`n`$ and smooth $`g`$,
```math
 \lim_{\epsilon\to0}\frac{
 \operatorname{dist}_{H^\sigma}(H+\epsilon f_n+\epsilon^2g,\mathscr M)}
 {|\epsilon|}
     =\operatorname{dist}_{H^\sigma}(f_n,\mathcal V).              \tag{22}
```
Indeed the local similarity orbit is a smooth embedded manifold with this tangent. Explicitly, closeness to $`H`$ controls the translation and scale by first harmonics and the mean; rotations must converge to a stabilizing angle by compactness. Modulo these angles the first derivative in the rotation parameter is independent of the other directions when $`b<1`$, so for an $`O(|\epsilon|)`$ approximation the parameters can change by only $`O(|\epsilon|)`$. Expand to first order for the lower bound, and take tangent paths for the upper bound. For a circle omit the rotation parameter.

Each Fourier coefficient of $`f_n`$ is $`O(n^{-1})`$ by (21), so frequencies $`|j|<c_9n`$ carry at most half the squared $`L^2`$ mass for small fixed $`c_9>0`$ and large $`n`$. Consequently $`\|f_n\|_{H^\sigma}^2\ge c_\sigma n^{2\sigma-1}`$. Its projection onto $`\mathcal V`$ in $`H^\sigma`$ has norm $`O_\sigma(n^{-1})`$ by the $`L^1`$ bound and smoothness of the fixed basis (move the Sobolev weight onto the basis). The same lower bound therefore holds for the squared right side in (22), up to a constant.

Applying (19) to (20) shows that no estimate like (2) can hold for any $`\sigma>0`$, even with free translations, rotations and scales in the distance. Otherwise taking $`\epsilon\to0`$ first and then $`n\to\infty`$ would force $`n^{2\sigma-1}=O(n^{-1})`$. The widths can be normalized exactly by a homothety if desired. For fixed sufficiently large $`n`$, (19) and (22) exclude a smaller power than two.

**All widths fixed.** When $`q\equiv2\bmod4`$, take $`f(\theta(u))=c(u)\cos(l\omega u)`$ with $`l=q/2+nq`$ and let $`n\to\infty`$. This is centrally odd, alternating along the orbit, with $`\mathcal L_f=0`$ by opposite pairing and $`\|\mathcal A f\|_\infty=O(1)`$ by the same derivative cancellation. Use (17) with $`g=0`$, preserving widths exactly. The $`L^2`$ norm stays bounded below and each fixed Fourier coefficient tends to zero by smooth change of variable. Thus the distance from translations in any $`H^\sigma`$, $`\sigma>0`$, tends to infinity: boundedness on a subsequence would give strong $`L^2`$ compactness after projection off the first harmonics. This proves sharp order zero. When $`q\equiv0\bmod4`$, take the odd frequencies and perturbations of [S, §7]; that upper estimate and its interpolation argument do not use oddness of $`q`$ once the frequencies are odd and not divisible by $`q`$. They prove sharp order one. Fixing a single large frequency and sending the amplitude to zero proves the sharp power in each case. All perturbations used here are along fixed analytic directions for each frequency and have positive curvature for sufficiently small amplitudes. This finishes Theorem A.

---

**Scope.** Equality examples preserve a single prescribed rational family, not the full marked spectrum. The singular-sector argument replaces a nonexistent inverse of an even cyclic matrix; applying the odd-period inverse formally would miss both the constraint (6) and the drop in the optimal Sobolev order.
