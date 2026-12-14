# How stability fails at a resonant ellipse
## First-order obstruction for parallel chords and the quadratic law for polygon deficits

*Research draft. Not externally refereed or formally verified. The inputs are [Which inscribed stars single out an ellipse?](which-inscribed-stars-single-out-an-ellipse.md) ([S]), [Odd and even Poncelet spectra](odd-and-even-poncelet-spectra.md) ([P]) and [The resonance branches of inscribed stars](the-resonance-branches-of-inscribed-stars.md) ([R]). No priority claim is made.*

> **导读**　一个标长加一个加权宽度，有时会把非椭圆也当成椭圆。把参照椭圆的轴比从这种例外处挪开一点，稳定性恢复得多快？
>
> 答案是：弦方向算子的最小非平凡增益按轴比差的一次方恢复；最大周长不等式里的最佳稳定常数按二次方恢复。两个数都只差与参照点有关的固定倍数。即使同一点有好几个共振方向，这个结论也不变。
>
> 仅仅知道一个标量方程有一阶零点还不够。证明要排除改变整条边界的一阶修正把这个零点抵消掉的可能。

### 1. Geometric statements

Consider any fixed reduced mark $`\rho=p/q`$, $`0<p<q/2`$. Use the elliptic parameter $`m\in(0,1)`$, not modulus, and set
```math
 \begin{gathered}
 K=K(m),\quad K'=K(1-m),\quad T=\pi K'/K,\quad
 \omega=\pi/(2K),\quad J=2\rho K,\quad t=\operatorname{sn}(J\mid m),\\
 \gamma=mt^2,\quad b^2=(1-m)/(1-\gamma),\quad C_T=2t K(\gamma)/K,\\
 H_T(\theta)=\sqrt{\cos^2\theta+b^2\sin^2\theta},\quad
 W_T(h)=\max_\psi\frac1{4K(\gamma)}
           \int_0^{2\pi}\frac{h(\theta+\psi)}
               {\sqrt{1-\gamma\cos^2\theta}}\,d\theta .
 \end{gathered}                                                       \tag{1}
```
Here $`H_T`$ is the support function of the reference ellipse and $`h`$ that of a convex body $`B`$ with interior and diameter $`D_B`$. Let $`L(h)`$ denote its greatest inscribed perimeter at $`q`$ edges and winding $`p`$, using lifted increments in $`[0,2\pi]`$ with sum $`2\pi p`$ in a positive $`2\pi`$ boundary coordinate. Write
```math
 \begin{split}
 \delta_T(h)&=L(h)/q-C_T W_T(h),\\
 d_T(h)&=\inf_{\psi,\,\ell\in\mathcal L}
      \left\|h(\cdot+\psi)-\ell
                 -\frac{W_T(h)}{W_T(H_T)}H_T\right\|_X ,
 \end{split}
```
where $`\mathcal L=\operatorname{span}_{\mathbb R}\{\cos\theta,\sin\theta\}`$ and $`X=H^1`$ for odd $`q`$, $`L^2`$ for even $`q`$. In the **directional** variant require
```math
             h(\theta)+h(\theta+\pi)=2H_T(\theta)
```
and use $`\delta_T^{\rm dir}(h)=(L(h)-L(H_T))/q`$ and
$`d_T^{\rm dir}(h)=\operatorname{dist}_X(h-H_T,\mathcal L)`$. In this variant use $`X=H^1`$ for odd $`q`$ or $`4\mid q`$, and $`X=L^2`$ for $`q\equiv2\bmod 4`$.

Call $`T_0>0`$ exceptional in the relevant variant if a body of nonzero distance has zero deficit. This is exactly the resonance condition of [P, §4], using only integer labels in the directional variant. Let
```math
         c(T)=\inf_{d_T(h)>0}\frac{D_B\,\delta_T(h)}{d_T(h)^2},       \tag{2}
```
with the corresponding replacements and restriction in the directional case.

**Theorem A.** In either variant, at each of its exceptional parameters $`T_0`$ there are constants $`c_-,c_+>0`$ with
```math
            c_-|T-T_0|^2\ \le\ c(T)\ \le\ c_+|T-T_0|^2              \tag{3}
```
for all $`T`$ sufficiently close to $`T_0`$. The upper bound can be witnessed by analytic positive-curvature bodies staying a positive distance from the fitted elementary family. No restriction on the number of resonances at $`T_0`$ is needed. One may replace $`|T-T_0|`$ by $`|b-b_0|`$ or $`|\gamma-\gamma_0|`$ up to constant factors.

The last assertion follows since $`T`$ has nonzero derivative in $`m`$ by its complete integral formula, $`\gamma=mt^2`$ has positive derivative and $`b^2=1-m\operatorname{sn}^2((1-2\rho)K\mid m)`$ has negative derivative. For both signs use the increasing normalized quantile argument of [S, §1] and positivity of the internal quantiles.

### 2. A fixed graph space for the chord operator

We work first in the reference orientation. Let $`\xi=\omega u`$ be the $`2\pi`$ phase and $`P`$ the shift by $`2\pi\rho`$ on this circle. The normal angle $`\theta=\theta_T(\xi)`$ and coefficients of [S, (5)–(9)] are
```math
 \begin{gathered}
 D=1-(1-b^2)\operatorname{sn}^2u,\quad
 \nu=\operatorname{dn}u,\quad
 (\cos\theta,\sin\theta)=(b\operatorname{sn}u,-\operatorname{cn}u)/\sqrt D,\\
 \lambda=bt,\quad R=\sqrt{1-\lambda^2},\quad
 s=\lambda/\sqrt D,\quad M=R\nu/\sqrt D,\qquad
 k=\frac{s M}{d\theta/d\xi}=\omega\lambda R/b .
 \end{gathered}
```
All Jacobi functions at $`u`$ use parameter $`m`$. The expression
```math
 \mathcal A_T f=(I+P)\{s\, f'(\theta_T)\}
                            +(I-P)\{M f(\theta_T)\}                 \tag{4}
```
uses the angular derivative of $`f`$. It is the signed perpendicular chord component from the one-mark papers. Its kernel contains $`H_T`$ and $`\mathcal L`$. By [S, (10)] or [P, (4)], after replacing $`h`$ by any orientation realizing $`W_T(h)`$ one has
```math
       2D_B\,\delta_T(h)\ge\|\mathcal A_T h\|_{L^2(d\xi/(2\pi))}^2 . \tag{5}
```
In the directional variant one may apply this directly in the given orientation to $`h-H_T`$, since widths agree and the given orientation maximizes the reference weighted mean.

The key change of variables is
```math
 Z(\xi)=\frac{f(\theta_T(\xi))}{M(\xi)},\qquad
 B_T Z=k^{-1}\mathcal A_T f
   =(I+P)Z'+(I+P)\big((M'/M)Z\big)+k^{-1}(I-P)(M^2 Z).             \tag{6}
```
Here primes on $`M,Z`$ are phase derivatives. In particular the leading term is **independent** of $`T`$, even for an even denominator.

For odd $`q`$ put $`\Pi=0`$; for even $`q`$ put $`\Pi=q^{-1}\sum_{j=0}^{q-1}(-1)^jP^j`$, the orthogonal projection onto $`P=-1`$. Use the fixed Hilbert space
```math
 \mathcal D=\{Z\in L^2:(I-\Pi)Z\in H^1\},\qquad
 \|Z\|_{\mathcal D}^2=\|Z\|_2^2+\|((I-\Pi)Z)'\|_2^2.                \tag{7}
```
For directional data take throughout the centrally odd sector, meaning $`Z(\xi+\pi)=-Z(\xi)`$. All operators preserve this sector. The alternating projection vanishes there when $`4\mid q`$: $`P^{q/2}`$ acts by the half-circle shift, with eigenvalue $`(-1)^{q/2}`$ on the alternating space. Thus whenever $`X=H^1`$ in §1 the corresponding $`\mathcal D`$ is $`H^1`$.

The family $`B_T:\mathcal D\to L^2`$ is analytic near $`T_0`$, with $`B_T-B_{T_0}`$ analytic even as bounded operators on $`L^2`$. The coefficients are analytic on a fixed small complex strip in $`\xi`$ locally in $`T`$, by the real nonvanishing denominators and analytic dependence in (1). Write $`\mathcal E_T`$ for the finite-dimensional space in (6) coming from $`\mathcal L`$ and $`H_T`$ (just $`\mathcal L`$ in the odd sector). Its basis depends analytically on $`T`$ in $`\mathcal D`$.

**Lemma 1.** Each $`B_T`$ has finite-dimensional kernel $`\mathcal K_T`$ and closed range. The kernel consists of analytic functions and corresponds precisely to the parallel-chord kernel in the one-mark papers.

*Proof.* The inverse of $`I+P`$ on the nonalternating part is bounded, by the finite order of $`P`$. Hence
```math
 \|Z\|_{\mathcal D}\le C(\|B_T Z\|_2+\|Z\|_2).
```
For even $`q`$ one also has
```math
 \Pi Z=\frac{(k/2)\Pi B_T Z-\Pi(M^2(I-\Pi)Z)}
                    {q^{-1}\sum_{j=0}^{q-1}P^j(M^2)},              \tag{8}
```
because $`\Pi(I-P)=2\Pi`$, and on the alternating part $`\Pi M^2`$ acts by multiplication by the positive orbit mean of $`M^2`$. For odd $`q`$ no such formula is needed.

If $`Z_n`$ are bounded in $`\mathcal D`$ and $`B_T Z_n`$ converge in $`L^2`$, the nonalternating parts have a subsequence converging in $`L^2`$ by compactness. Formula (8) gives the same for the alternating parts and the norm estimate then gives convergence in $`\mathcal D`$. In particular the unit ball in the kernel is compact. A contradiction with a unit sequence perpendicular to the kernel gives
```math
        \operatorname{dist}_{\mathcal D}(Z,\mathcal K_T)
                        \le C_T'\|B_T Z\|_2 ,                      \tag{9}
```
so the range is closed. With $`B_T Z=0`$ equation (8) also gives $`Z\in H^1`$ and analyticity follows from the one-mark equations. More generally, if $`B_T Z`$ is analytic then so is $`Z`$: substitute (8) in the nonalternating equation and invert $`I+P`$ on that sector. The finite vector of translates of $`(I-\Pi)Z`$ solves an ordinary differential system with analytic coefficients and analytic forcing. This proves the lemma. $`\square`$

### 3. A resonant direction cannot move to first order

Write $`B_0=B_{T_0}`$, $`\dot B_0=\partial_T B_T|_{T=T_0}`$, and similarly $`\mathcal K_0,\mathcal E_0`$. The subscript zero here does **not** denote the limit $`T=0`$.

**Lemma 2.** If $`Z_0\in\mathcal K_0`$ and $`Z_1\in\mathcal D`$ satisfy
```math
                     B_0 Z_1+\dot B_0 Z_0=0,                        \tag{10}
```
then $`Z_0\in\mathcal E_0`$.

*Proof.* By Lemma 1 both functions are analytic. Complexify, and use first-order jets: the coefficient ring is $`\mathbb A=\mathbb C[\epsilon]/(\epsilon^2)`$, $`T=T_0+\epsilon`$ and $`Z=Z_0+\epsilon Z_1`$. Every parameter-dependent evaluation, including a shift of the independent variable, is Taylor expanded modulo $`\epsilon^2`$. Equation (10) is precisely the lift condition for $`B_T Z=0`$. We give the continuation and multiplier details so that an ordinary kernel calculation at a fixed parameter is not mistaken for this stronger statement.

**Continuation of a jet.** Form
```math
 F(\xi)=R\,\nu(\xi/\omega)\,Z(\xi),\qquad
 V(w)=F(w+iT/2),\qquad \beta=\pi(1-2\rho)/2.                      \tag{11}
```
Here we write $`F`$ in the phase variable and $`\nu(u)=\operatorname{dn}(u\mid m)`$. Thus $`F=\sqrt D\,f(\theta_T)`$ in the notation of [S] and [P]. We claim that $`V\vartheta_1(w,\exp(-T))`$ has **entire jet coefficients**, and
```math
             V(\beta)=V(-\beta+\pi),\qquad V'(\pi/2)=0               \tag{12}
```
as jet identities.

Here is a justification that also addresses the moving poles. Work in either central parity. For odd $`q`$ use the $`q`$-component local system [S, (15)] for translates of $`F`$. For even $`q`$ use the signed half-cycle [P, (5)–(7)]. The auxiliary variables called $`Z_j`$ there are not the variable $`Z`$ of (6). At a real initial phase the system is an ordinary analytic system on the whole finite vector space, or on one analytic hyperplane in the constrained even sector. In the latter case the differentiated constraint has nonzero coefficient [P, (7)] on the undetermined alternating variable; that coefficient is constant in the orbit parameter, and the undifferentiated constraint is preserved. A vector of allowed initial jets therefore extends to analytic initial data for nearby real $`T`$: choose the entries linearly in $`T-T_0`$ and, in the hyperplane case, solve the single linear condition for an entry with nonzero coefficient. No periodic consistency at higher order is asserted or needed.

For these local vector solutions the gauges of [S, Lemma 4] and [P, Lemma 1] apply with coefficients analytic in the parameter. In the phase the potential singular positions for the translates are
```math
      \xi+j\,2\pi\rho\equiv iT/2,\quad \pm\beta+iT/2
                     \pmod{\pi\mathbb Z+iT\mathbb Z}.              \tag{13}
```
Thus their collision pattern is fixed as $`T`$ varies. For clarity, at a pole of a component the change of variable is to multiply that component by the local coordinate vanishing at its **moving** center. At a zero pair the difference of the two components is divided by the local coordinate. In the odd system the $`1/z`$ term in the exterior block is then regular since it multiplies the difference. In the even system these changes are simultaneous if necessary, and one subtracts the singular term $`\kappa \ell_0 F_0`$ from the initial auxiliary variable in [P, §3]. The cancellations there use only local differential rows, the signed cyclic recurrence and the zero-pair identities, all valid for the local vector system, not global translate compatibility. The divisions in the resulting regular systems are by locally nonvanishing leading coefficients or the nonzero scalar [P, (7)]. In particular regularity holds jointly in the centered variable and $`T`$. These local coordinates can equivalently be taken in $`u`$ as in the cited proofs; the conversion factor $`\omega`$ is analytic and nonvanishing.

Consequently analytic continuation along any given finite path avoiding the moving centers, followed by the local gauges at a center, gives analytic dependence on $`T`$ for the regularized solution. Each gauge is invertible off its center on the appropriate solution space. Local monodromy is trivial, and the same is true for the first jets. This argument uses ordinary analytic dependence of finite-dimensional linear differential systems on compact path segments. For a given path, nearby parameters suffice; a single global family of periodic solutions is not required. The continued first jets retain their translate identities by uniqueness because those identities hold for the real-interval jets.

In particular for the component $`F`$ the only possible poles are simple in moving coordinates at $`\xi\equiv iT/2`$ modulo $`\pi,iT`$. After (11), the zeros of $`\vartheta_1`$ at the moving lattice kill these poles *before* Taylor expansion; a fixed-coordinate first derivative of a moving pole alone could have a double pole. The equal-value and zero-derivative conditions at the zero pair and the zero of $`\nu`$ hold for the local vectors as in [S, (16)] and [P, (9)]. Using the translate identities to first order gives (12), since the next shift is $`\pi-2\beta`$. This proves the claim.

**Separating the multipliers.** On these solution jets the real shift by $`\pi`$ and the imaginary shift by $`iT`$ of $`F`$ commute and preserve solutions. Indeed the first gives central parity. Under the second, $`\nu`$ changes sign and $`D`$ is periodic, so $`M^2,M'/M`$ in (6) are periodic and the new $`Z`$ is the negative of its shifted value. The continuation is regular on the shifted real line, and the shifted equation and real periodicity hold as jet identities. All statements are in the complexified solution space, not restricted to real-valued jets.

Suppose now that $`Z_0`$ has a non-elementary component. The ordinary $`F`$-space at $`T_0`$ is spanned by common shift eigenvectors, by [S, §§4–6] and [P, §4]. By central projection and applying a polynomial in the imaginary shift to the **jet**, we may isolate a nonzero leading vector of a prescribed non-elementary eigenpair $`(\varepsilon,\eta)`$, where $`\varepsilon=\pm1`$, $`\eta<0`$, $`|\eta|\ne1`$. Use interpolation on the finite list of ordinary eigenvalues. Within the chosen central parity each such eigenspace is one-dimensional by the theta quotient in [S, Lemma 5]. Denote the imaginary shift by $`S`$ and continue to write $`F`$ for the resulting jet, $`F_0`$ for its leading vector. Then
```math
              (S-\eta)F=\epsilon G
```
where $`G`$ is an ordinary solution at $`T_0`$. If its decomposition is $`G=\eta_1 F_0+\sum_{\eta'\ne\eta}G_{\eta'}`$, replace $`F`$ by
```math
          F-\epsilon\sum_{\eta'\ne\eta}\frac{G_{\eta'}}{\eta'-\eta}.
```
It is still a solution jet, now with multiplier $`\eta+\epsilon\eta_1`$. We may take $`|\eta|<1`$: complex conjugation of the jet on the real phase replaces the leading multiplier by $`1/\bar\eta`$ and preserves the parameter direction.

**Differentiating the two tests.** Choose the logarithmic lift $`e^{2i\alpha}=\eta+\epsilon\eta_1`$, with leading $`\alpha_0=\pi/2+i v_0`$, $`v_0>0`$. By the entire-product assertion and the multipliers, up to a scalar unit in $`\mathbb A`$,
```math
      V(w)=\frac{\vartheta_j(w-\alpha)}{\vartheta_1(w)},\qquad
 (j,l)=\begin{cases}(1,2)&\varepsilon=1,\\(4,3)&\varepsilon=-1.\end{cases}
                                                                    \tag{14}
```
The nome is $`\exp(-T)`$. To verify (14) with jets, multiply by $`\vartheta_1`$. The displayed numerator has the required two automorphy equations. Scale to match the leading term, which is unique up to scale by the Laurent coefficient argument in [S, Lemma 5]. The residual is $`\epsilon`$ times an entire function satisfying the same **ordinary** equations at $`T_0`$ and is again a multiple of the leading numerator. This proves (14) without any assumption about persistence of a geometric kernel.

Equations (12) now give, to first order,
```math
        \vartheta_j(\beta-\alpha)=\vartheta_j(\beta+\alpha),
                  \qquad \vartheta_l'(\alpha)=0 .                  \tag{15}
```
At the initial point these are the tests of [S, (19)–(24)]. Write $`v_0=N T_0+y_N(T_0)`$ for its label $`N>0`$ (integer or half-odd-integer). The stationary root is simple **in $`\alpha`$**. Indeed for $`\alpha=\pi/2+i(NT+y)`$ the derivative condition reduces after the theta shift to
```math
                -\tfrac12\partial_y\log\vartheta_4(iy)=N,
                       \qquad 0<y<T/2,
```
with all removed factors nonzero. The derivative of the left side with respect to $`y`$ is strictly positive by the product in [S, (22)]. The real stationary branch thus has a unique complex first-order lift for the prescribed real variation of $`T`$, namely the Taylor jet of $`\pi/2+i(NT+y_N(T))`$.

Along this branch the first equation in (15) is, up to a nonvanishing factor, a sine or cosine of $`2N\beta+P_N(T)`$, where
```math
                   P_N(T)=-\arg\vartheta_3(\beta+i y_N(T)).
```
Specifically, [S, (21)] takes the imaginary part for integer $`N`$ and the real part otherwise. Shifting by $`iNT`$ multiplies the phase theta function by a positive magnitude times $`e^{-2iN\beta}`$; the remaining factor has nonzero magnitude. At an initial zero the derivative of the sine or cosine with respect to its angle is $`\pm1`$. By [R, Theorem A], $`P_N'(T_0)>0`$. Hence this equation **cannot** hold to first order. This contradicts (15) and proves Lemma 2. $`\square`$

### 4. The minimum gain and the cost of each mode

Let $`Q`$ be the orthogonal projection in the target $`L^2`$ onto $`(\operatorname{ran}B_0)^\perp`$. Work over the reals again, with the same sector restrictions as above. Define
```math
 \mathcal R_0=\mathcal K_0\ominus_{\mathcal D}\mathcal E_0,\qquad
 \Xi=Q\dot B_0|_{\mathcal R_0},\qquad
 \sigma=\min_{\substack{r\in\mathcal R_0\\\|r\|_{\mathcal D}=1}}
                          \|\Xi r\|_2 .                             \tag{16}
```
The space $`\mathcal R_0`$ is nonzero at an exceptional parameter. By closed range, $`\Xi r=0`$ is exactly solvability of (10) with $`Z_0=r`$, so Lemma 2 and finite dimensionality give $`\sigma>0`$.

**Theorem B.** Put $`\tau=T-T_0`$. In the graph norm (7) the minimum nontrivial gain satisfies
```math
 \inf_{Z\in\mathcal D\setminus\mathcal E_T}
        \frac{\|B_T Z\|_2}{\operatorname{dist}_{\mathcal D}(Z,\mathcal E_T)}
           =\sigma|\tau|+O(\tau^2).                               \tag{17}
```
More specifically, decompose
```math
           Z=e_T+r+w,\qquad e_T\in\mathcal E_T,\quad
           r\in\mathcal R_0,\quad w\in\mathcal K_0^\perp ,
```
where the last orthogonal complement is in $`\mathcal D`$. Uniformly for all such $`Z`$ and small $`|\tau|`$,
```math
         \|B_T Z\|_2\asymp \|w\|_{\mathcal D}+|\tau|\|r\|_{\mathcal D}. \tag{18}
```

*Proof.* The moving elementary space is a small graph over $`\mathcal E_0`$, so this direct sum exists and the distance in (17) is $`(1+O(|\tau|))(\|r\|_{\mathcal D}^2+\|w\|_{\mathcal D}^2)^{1/2}`$, by norm continuity with error $`O(|\tau|)`$ of the elementary orthogonal projection. In the following estimates unmarked input norms are in $`\mathcal D`$. Expand
```math
       B_T Z=B_0 w+\tau\dot B_0 r+O(|\tau|\|w\|+\tau^2\|r\|)          \tag{19}
```
in $`L^2`$. This immediately gives one side of (18). By (9), absorbing a small multiple of $`\|w\|`$ gives
```math
     \|w\|\le C(\|B_T Z\|_2+|\tau|\|r\|).
```
Projecting (19) by $`Q`$ gives
```math
      \|B_T Z\|_2\ge|\tau|\sigma\|r\|-C(|\tau|\|w\|+\tau^2\|r\|).
```
Substituting the previous estimate proves the reverse side of (18).

Normalize the distance in (17) to one. When $`\|B_T Z\|_2\le 2\sigma|\tau|`$, (18) implies $`\|w\|=O(|\tau|)`$ and $`\|r\|=1+O(|\tau|)`$. The projected bound therefore gives the lower bound in (17), which is automatic outside this regime. Conversely take a unit minimizer $`r`$ in (16) and set
```math
          w=-\tau (B_0|_{\mathcal K_0^\perp})^{-1}
                         (I-Q)\dot B_0 r .
```
The inverse on the range is bounded by (9). The vector $`r+w`$ has distance $`1+O(|\tau|)`$ and its image is $`\tau\Xi r+O(\tau^2)`$. This proves (17). $`\square`$

### 5. Passing from chords to the best geometric constant

**Lower bound.** The inverse change (6), from $`\mathcal D`$ to physical support functions in $`X`$, is uniformly bounded near $`T_0`$. For $`L^2`$ this uses the positive smooth Jacobian and for $`H^1`$ the equality $`\mathcal D=H^1`$ in the stated cases. In the scalar problem work in a maximizing orientation and denote its oriented integral in (1), without the maximum, by $`\overline W_T`$. The bounded map
```math
               f\longmapsto f-\frac{\overline W_T(f)}
                          {\overline W_T(H_T)}H_T
```
kills $`H_T`$ and fixes translations. Its norm is locally bounded in $`T`$. Applied to the physical support function minus an arbitrary elementary function it shows
```math
             d_T(h)\le C\operatorname{dist}_{\mathcal D}(Z,\mathcal E_T),
```
where $`Z`$ is the transform of the oriented support. In the directional problem simply transform $`h-H_T`$ and compare to translations. In both cases (5), (6) and (17) give the first inequality in (3).

**Scalar upper bound.** Choose any real extra kernel direction $`f_0`$ at $`T_0`$, in physical coordinates. Write $`H_0=H_{T_0}`$. Take a fixed small nonzero real $`a`$ so that
```math
                         h_0=H_0+a f_0
```
has positive radius of curvature. By [S, §2] or [P, §2] it has equality at $`T_0`$ in the reference orientation. It has positive distance $`d_{T_0}`$: a similar ellipse attaining oriented equality must be aligned by strictness of the weighted mean under rotations, [S, §6], contrary to the choice of direction. The distance stays bounded away from zero for $`T`$ near $`T_0`$, by continuity of the maximum and compactness of the rotation group after projecting away translations. Now
```math
        0\le\delta_T(h_0)\le L(h_0)/q-C_T\overline W_T(h_0).
```
The right side is smooth in $`T`$ and vanishes at an interior minimum. Hence it is $`O(\tau^2)`$, giving (3) in the scalar case.

**Directional upper bound.** Take $`f_0`$ centrally odd and not a translation. With $`a,h_0`$ as above, put $`h_T=H_T+a f_0`$. These supports stay positively curved, satisfy the required widths, and have constant positive distance from the translated reference. The variation of the maximum needs care because every phase is a maximizer at $`T_0`$.

Let $`\mathcal T`$ be the next-normal map at $`T_0`$, lifted so its increments lie in $`(0,2\pi)`$. Both $`h_0`$ and $`H_0`$ have precisely the maximizing family $`\theta_{j+1}=\mathcal T\theta_j`$, with the same oriented chord directions. Write $`P_h(\boldsymbol\theta)`$ for perimeter at a tuple of normals of the fixed winding and $`X_h=h n+h'\tau_\theta`$ for the boundary point, with $`\tau_\theta`$ the unit tangent. The calibration in [S, §2] gives, near that family,
```math
 L(h_0)-P_{h_0}(\boldsymbol\theta)
             \ge c\sum_{j=0}^{q-1}|\theta_{j+1}-\mathcal T\theta_j|^2,
                 \qquad \theta_q=\theta_0+2\pi p .                 \tag{20}
```
Indeed the calibrated single-edge function $`l(\theta,v)-G(v)+G(\theta)`$, with $`l`$ the chord length, has $`v`$ derivative zero on the graph of $`\mathcal T`$. Differentiating that identity there gives its second $`v`$ derivative as $`-l_{\theta v}(\theta,v)(\mathcal T^{-1})'(v)<0`$. This is uniformly strict on the compact graph, and summing telescopes. Since $`q`$ is fixed and $`\mathcal T`$ smooth, the distance to the maximizing tuple starting at the same $`\theta_0`$ is bounded above by a constant times the square root of the sum in (20), by induction on $`j`$.

Put $`g=\partial_T H_T|_{T_0}`$. On every maximizing tuple the perimeter derivative for the perturbation $`g`$ at $`h_0`$ is
```math
              \sum_{j=0}^{q-1} 2s(\theta_j) g(\theta_j)
                 =\left.\frac{d}{dT} L(H_T)\right|_{T_0}.          \tag{21}
```
The first expression comes from the difference of the incoming and outgoing directions at each vertex; it is independent of which of the two supports $`H_0,h_0`$ is used. The last identity follows by differentiating along the smooth maximizing family of $`H_T`$ with fixed initial phase, since all vertex-angle derivatives vanish by reflection. This proves constancy rather than differentiating a maximum with an unspecified optimizer.

For all sufficiently small $`|\tau|`$, all maximizers at $`h_T`$ lie in the neighborhood used in (20), by compactness of the lifted configuration space modulo simultaneous $`2\pi`$ shifts and uniform convergence. In that neighborhood chords are bounded away from zero and the perimeter has the Taylor expansion
```math
       P_{h_T}=P_{h_0}+\tau\,\partial_g P_{h_0}+O(\tau^2)
```
uniformly; its linear coefficient is Lipschitz in the tuple. Writing $`x`$ for the square root of the sum in (20), the deviation of this linear coefficient from (21) is $`O(x)`$. Completing the square in $`-c x^2+C|\tau|x`$ gives
```math
        L(h_T)\le L(h_0)+\tau\left.\frac{d}{dT}L(H_T)\right|_{T_0}
                     +O(\tau^2)=L(H_T)+O(\tau^2).
```
Here $`L(h_0)=L(H_0)`$ by equality and the common widths. Diameters stay bounded, so this proves the directional upper bound and completes Theorem A. $`\square`$

Equation (17) gives an exact first coefficient for the fixed **linear** norm problem. The geometric law (3) is a two-sided order estimate, not a claim that the ratio in (3) has a limit, nor a stability theorem from a bare polygon length with no width information.
