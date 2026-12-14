# Near first-order stability from two real billiard marks
## A logarithmic coercivity estimate with no arithmetic hypothesis on the irrational rotation

*Research draft. Not externally refereed or formally verified. We use [A Lamé spectrum for elliptic billiard comparisons](a-lame-spectrum-for-elliptic-billiard-comparisons.md) ([L]) and [Two real rotation numbers single out a noncircular ellipse](two-real-rotation-numbers-single-out-a-noncircular-ellipse.md) ([I]). The ellipse coordinates and the question of uniformity for independently chosen fits come from [Two polygon deficits characterize ellipses](two-polygon-deficits-characterize-ellipses.md) ([D]). No priority or optimal logarithm is claimed.*

> **导读**　参照一张非圆椭圆，在每个方向给定同样的宽度。只量一个转数的最大平均弦长，通常连均方意义的二次稳定性都没有。加测任意另一个不同转数，只要其中有一个无理，就能控制几乎一整阶导数。无理数可以被有理数逼近得任意快。
>
> 关键不是逐个小除子做估计。用第一种转数的相位当钟，第二种走法就会在某段把时钟刻度拉长。靠第一种走法先把全圆分片送到这一段，再用第二种走法把每片拉长。一条平稳密度让零阶效应恰好抵消，频率对数的下一项则留下严格正的平均膨胀。这一部分单独给出一个圆周函数不等式。

### 1. Two measurements

Let $`h`$ be the support function of a compact plane convex body with interior and diameter $`D_B`$. For $`0<\rho<1/2`$ let $`\mathscr L_\rho(h)`$ be the limit of maximal inscribed polygon perimeter per edge as edge count tends to infinity and winding divided by edge count tends to $`\rho`$, with positively oriented period-one increments in $`[0,1]`$. At rational $`p/q`$ this equals the maximum for $`p,q`$ divided by $`q`$; see [L, §2]. Angles have period $`2\pi`$ and we use normalized Lebesgue measure, circular mean $`\langle\cdot\rangle`$, and first harmonic projection $`P_1`$ onto translations. Define
```math
    \ell(n)=\frac1{\log(\mathrm e+\sqrt{1+n^2})},\qquad
    \|f\|_X^2=\sum_{n\in\mathbb Z}(1+n^2)\ell(n)^2|\widehat f(n)|^2 .
                                                                    \tag{1}
```

**Theorem A.** Fix distinct $`\rho_1,\rho_2`$ in this interval, at least one irrational. For any noncircular ellipse $`E`$ and any such body with the same widths as $`E`$ in all directions,
```math
 D_B \sum_{i=1}^2 \left(\mathscr L_{\rho_i}(h)-\mathscr L_{\rho_i}(h_E)\right)
          \ \ge\ c\,\|(I-P_1)(h-h_E)\|_X^2 .                         \tag{2}
```
Each summand is nonnegative. The constant $`c>0`$ is uniform over all axis ratios in any compact subinterval of $`(0,1)`$ and all orientations, scales, and translations. Thus (2) also controls the squared $`H^{1-\epsilon}`$ distance for every $`\epsilon>0`$. In contrast, even the $`L^2`$ quadratic estimate fails at almost every single mark for a fixed ellipse, as shown in [A sharp small-divisor law for the actual billiard maximum](a-sharp-small-divisor-law-for-the-actual-billiard-maximum.md).

The two tests can even use different ellipses. For an axis ratio $`b\in(0,1]`$, angle $`\psi`$ and mark $`\rho`$ use
```math
 \begin{gathered}
 K=K(m),\quad J=2\rho K,\quad A=K-J,\quad b=\operatorname{dn}(A\mid m),
        \quad t=\operatorname{sn}(J\mid m),\quad \gamma=mt^2,\\
 H=\sqrt{1-(1-b^2)\sin^2(\theta-\psi)},\qquad
 Q=\sqrt{1-\gamma\cos^2(\theta-\psi)},\qquad E=H/\langle H\rangle,\\
 W(h)=\frac{t}{2K}\int_0^{2\pi} h(\theta)/Q(\theta)\,d\theta,\qquad
 \delta(h)=\mathscr L_\rho(h)-W(h),\qquad r=h-P_1h-\langle h\rangle E .
                                                                    \tag{3}
 \end{gathered}
```
Here $`K`$ is the complete elliptic integral with parameter $`m`$, specified uniquely in $`[0,1)`$ by the equation for $`b`$; see [L, (5)]. Denote by $`\delta_i,r_i`$ the quantities for $`(b_i,\psi_i,\rho_i)`$.

**Theorem B.** For the same marks and $`0<b_*\le b^*<1`$,
```math
 D_B(\delta_1(h)+\delta_2(h))\ge
                  c\left(\|r_1\|_X^2+\|r_2\|_X^2\right)             \tag{4}
```
uniformly in $`b_i\in[b_*,1]`$, $`\min_i b_i\le b^*`$ and arbitrary orientations. In (2) and (4) the same positive constant, possibly decreased, works throughout some neighborhood of the specified pair of marks, **including rational pairs in that neighborhood**.

Theorem B implies A: use the common reference ellipse. The residuals agree since widths determine the mean and the integrals against $`1/Q`$, and the ellipse is an equality case.

Here is one version where the axis ratios need not be chosen. Put $`\Delta_\rho(h)=\mathscr L_\rho(h)-\sup_{b,\psi} W(h)`$ and $`\mathcal E`$ the family of supports of all ellipses including their translations and scalings.

**Corollary.** Suppose also that no $`n\ge2`$ satisfies $`\tan(n\pi\rho_i)=n\tan(\pi\rho_i)`$ for both marks (automatic if one mark is rational). On bodies of inradius at least $`\kappa D_B`$ with
$`\|h-P_1h-\langle h\rangle\|_\infty\ge\eta D_B`$ for fixed $`\kappa,\eta>0`$,
```math
 D_B(\Delta_{\rho_1}(h)+\Delta_{\rho_2}(h))
                           \ \ge\ c\,\operatorname{dist}_X(h,\mathcal E)^2 .
                                                                    \tag{5}
```
In particular any fixed noncircular ellipse has a uniform neighborhood of this kind. The extra condition on the marks belongs to (5), not to (2) or (4); see the index-seven counterexample in [I, §1].

### 2. An inequality for two maps of the circle

Put $`G=\ell(D)`$, meaning the Fourier multiplier (1) **without** the derivative weight, and $`U_W v=v\circ W`$ for an orientation-preserving smooth circle diffeomorphism. All norms in this section are in the same angle $`x`$.

**Theorem C.** If $`R`$ is an irrational rotation and $`S`$ is not a rotation, then
```math
            \|G v\|_2\le C\left(\|v+U_R v\|_2+\|v+U_S v\|_2\right),
                          \qquad v\in L^2 .                         \tag{6}
```
Here $`S`$ is a smooth orientation-preserving circle diffeomorphism. The constant works throughout a neighborhood of $`(R,S)`$ in rotations times smooth diffeomorphisms. The plus sign for $`S`$ can also be replaced by a minus sign.

We prove this without a rate of equidistribution. The analytic ingredient is the following logarithmic change of variables. A compact error below means a compact operator on $`L^2`$, continuous in operator norm for smooth convergence of the indicated coefficients and maps. Identities involving $`G^{-1}`$ can first be read on smooth functions.

**Lemma 1.** For smooth $`a`$ and a smooth orientation-preserving $`W`$, with $`\tau=W^{-1}`$, one has
```math
 \begin{split}
 [G,a]&=G K_a G,\\
 U_\tau G U_W &=G+(\log\tau')G^2+G K_W G,                            \tag{7}
 \end{split}
```
where the $`K`$'s are compact errors. Multiplication by $`a`$ and pullback by $`W`$ are bounded for the norm $`\|Gv\|_2`$, uniformly on compact smooth families, with bounded inverses for the pullbacks and for nowhere-zero multipliers on such families.

*Proof.* We give kernel details to account for the term of degree two in (7). Extend $`\ell`$ to real arguments by (1), resolve it by a smooth dyadic partition into a low block and annular symbols $`\ell_N`$ at $`N=2^j\ge2`$. The real-line Fourier kernels $`k_N(s)=(2\pi)^{-1}\int e^{is\lambda}\ell_N(\lambda)\,d\lambda`$ satisfy
```math
             |k_N^{(r)}(s)|\le C_{r,M}N^{1+r}(1+N|s|)^{-M} .
```
This follows by scaling and integration by parts, since all rescaled symbol derivatives are bounded. Periodization gives the circle kernels with respect to ordinary $`dy`$, by their Fourier coefficients.

The conjugated kernel in the second line of (7) is the periodized kernel evaluated at $`\tau(x)-\tau(y)`$ times $`\tau'(y)`$. Freeze it to the kernel of the variable symbol $`\ell_N(n/\tau'(x))`$, acting on $`e^{inx}`$ by multiplication by that symbol. The latter kernel is the periodization in $`x-y`$ of
$`\tau'(x) k_N(\tau'(x)(x-y))`$. For small circle distance $`d=|x-y|`$ in a local lift, the arguments differ by $`O(d^2)`$ and the prefactors by $`O(d)`$. The kernel difference and its first derivatives in either variable are therefore bounded respectively by
```math
                C_M(1+Nd)^{-M},\qquad C_M N(1+Nd)^{-M}.              \tag{8}
```
Indeed a differentiated argument difference costs $`O(d)`$ and the argument scales are comparable to $`d`$. The other periods and the part away from the diagonal are rapidly decreasing with all required derivatives, by compact smooth control of $`W,\tau`$. The commutator kernel, with factor $`a(y)-a(x)`$, satisfies the same estimates.

By (8) the joint $`L^2`$ norm of the difference kernel is $`O(N^{-1/2})`$ and its joint $`H^1`$ norm is $`O(N^{1/2})`$. Interpolation gives joint $`H^{1/4}`$ norm $`O(N^{-1/4})`$. The two weights $`1/(\ell(k)\ell(n))`$ on its Fourier matrix are bounded by $`C(1+k^2+n^2)^{1/8}`$. Thus after applying $`G^{-1}`$ on both sides we have a summable series in Hilbert–Schmidt norm. This gives compact errors, including the smooth low block; continuity follows by finite-block continuity and the same uniform tails.

Finally,
```math
       \ell(n/\tau'(x))
           =\ell(n)+\log(\tau'(x))\ell(n)^2+O(\ell(n)^3)
```
in every $`C^k_x`$ norm by the elementary expansion of the logarithm. After division of the remainder matrix by $`\ell(k)\ell(n)`$ its entries are
$`O(\ell(n)(1+|k-n|)^{-3})`$, by four or more integrations by parts and the bound $`\ell(n)/\ell(k)\le C(1+|k-n|)`$. This gives compactness by truncating columns and the summable convolution bound, again with continuity. This proves (7). The mapping assertions follow by moving $`G`$ past the indicated operator in (7) and using ordinary $`L^2`$ boundedness. $`\square`$

### 3. Expanding words and proof of Theorem C

The sign with which a word acts on an approximate solution of (6) is immaterial after taking products. The following construction produces an exact cancellation in a quadratic test.

**Lemma 2.** Suppose $`W_1,\ldots,W_s`$ are smooth orientation-preserving diffeomorphisms, $`p_j\ge0`$ a smooth partition of unity and $`W_j'\ge\Lambda>1`$ on $`\operatorname{supp}p_j`$. There is a nonnegative smooth density $`a`$ of integral one such that, writing $`\tau_j=W_j^{-1}`$,
```math
        \sum_{j=1}^s a_j=a=\sum_{j=1}^s b_j,\qquad
           a_j=p_j a,\qquad b_j=(a_j\circ\tau_j)\tau_j'.           \tag{9}
```
For a fixed partition and uniformly smooth compact families satisfying this expansion with the same $`\Lambda`$, the densities can be taken bounded in every $`C^k`$.

*Proof.* The rightmost sum defines a positive operator $`P`$ on densities preserving their integrals. For $`r\ge1`$, differentiate $`r`$ times and change variables to obtain
```math
     \|(P a)^{(r)}\|_1
      \le\Lambda^{-r}\|a^{(r)}\|_1+C_r\sum_{k<r}\|a^{(k)}\|_1 .
```
Indeed the highest derivative in the $`j`$-th term carries $`p_j`$ and $`r+1`$ factors of $`\tau_j'`$, one of which is absorbed by the change of variables. Induction bounds all derivative $`L^1`$ norms of the iterates of one. This gives uniform bounds in all $`C^k`$ by integration in one dimension. A smoothly convergent subsequence of Cesàro averages has a fixed point as limit. $`\square`$

*Proof of Theorem C.* It suffices to treat any sequence $`R_l\to R`$ of rotations and $`S_l\to S`$ smoothly. Suppose (6) fails uniformly. After rescaling there are $`v_l\in L^2`$ with $`\|Gv_l\|_2=1`$ and both residuals tending to zero. Since $`G`$ commutes with rotations, every weak limit of $`Gv_l`$ is an eigenvector with multiplier $`-1`$ for $`U_R`$, hence zero by the irrationality. Furthermore,
```math
                  |Gv_l|^2\,dx\ \longrightarrow\ dx                \tag{10}
```
weakly as probability measures, with normalized $`dx`$. Indeed every subsequential limit is rotation invariant, as follows by testing against continuous functions, using $`U_{R_l}Gv_l+Gv_l\to0`$. Only Lebesgue probability has this property by Fourier coefficients.

Since $`S`$ is not a rotation, it has derivative strictly above one on an open arc. By density of the positive powers of the irrational rotation, a finite list of words
```math
                  W_{j,l}=S_l\circ R_l^{k_j}
```
admits a fixed partition $`p_j`$ as in Lemma 2 for all large $`l`$: first cover by the inverse images under $`R^{k_j}`$ of a smaller expanding arc and subordinate a smooth partition, then use continuity. Every word satisfies
```math
               U_{W_{j,l}} v_l=\sigma_j v_l+o_{L^2}(1),
                            \qquad \sigma_j\in\{1,-1\},             \tag{11}
```
by telescoping since lengths are bounded and all involved pullbacks are bounded on $`L^2`$. Use (9) for these words, taking a subsequence on which the densities converge smoothly.

Suppress the index $`l`$. For each word the difference
```math
      \int a_j\{\bar v\,Gv-\overline{U_{W_j} v}\ G U_{W_j} v\}\,dx
                       =o(1).                                      \tag{12}
```
Indeed a residual in the first slot is harmless, and for one in the second slot move the self-adjoint $`G`$ onto $`a_j v`$, using the last assertion of Lemma 1. This needs **no** uniform bound on $`\|v\|_2`$. Changing variables in the second term and using (7) gives
```math
 \int b_j\bar v\, U_{\tau_j}G U_{W_j}v\,dx
   =\int b_j\bar v\,Gv\,dx+
              \int b_j(\log\tau_j')\,|Gv|^2\,dx+o(1).                \tag{13}
```
To see the error explicitly, a compact term pairs $`G(b_jv)`$, bounded in $`L^2`$, against $`K_{W_j}Gv\to0`$ strongly. For the middle operator of (7), moving one $`G`$ to the first slot changes the multiplication by $`b_j\log\tau_j'`$ by a commutator of the first kind in (7), again negligible. Here we use weak nullity of $`Gv`$ and norm compactness of the operator families along the subsequence.

Sum (12)–(13) in $`j`$. The leading, potentially unbounded integrals cancel **exactly** by (9). The remaining quantity must tend to zero, but satisfies
```math
   \sum_j\int b_j(-\log\tau_j')\,|Gv|^2\,dx
        \ \ge\ (\log\Lambda)\int a\,|Gv|^2\,dx
        \ \longrightarrow\ \log\Lambda>0                           \tag{14}
```
in the sense that the lower bound has the indicated limit, by (10) and smooth subsequential convergence of $`a`$. This contradiction proves Theorem C. $`\square`$

### 4. The limited regularity of a possible obstruction

We need to exclude low-frequency cancellations between nearby fitted ellipses. This requires care because our limiting functions a priori have slightly less than one derivative.

For (3) use the increasing phase coordinate $`x=\xi(\theta)`$ in [I, (5)], so that
```math
 \xi'(\theta)=\omega/(H Q),\qquad \omega=\pi/(2K).
```
Choose the lift with phase zero at $`\psi-\pi/2`$. Write $`T=\xi^{-1}(\xi+2\pi\rho)`$ for the angular step, where the notation denotes a map of the angle. Put $`M=\operatorname{sn}(A\mid m)\,Q`$. In angular notation the comparison operator is
```math
        \mathcal A f=(I+U_T)(tH f')+(I-U_T)(M f),\qquad
        \|\mathcal A h\|_{L^2(d\xi/(2\pi))}^2\le 2 D_B\delta(h) .    \tag{15}
```
See [L, (8)] and [I, (6)]. The operator annihilates translations and $`E`$. The smooth data are continuous in every $`C^k`$ norm as our nondegenerate parameters vary.

Use the smooth parameter for normalized centered ellipses from [D, (14)]:
```math
 z=\frac{1-b^2}{1+b^2}(\cos(2\psi),\sin(2\psi)),\qquad
 U_z(\theta)=\sqrt{1+z\cdot(\cos(2\theta),\sin(2\theta))},\qquad
 E_z=U_z/\langle U_z\rangle .                                      \tag{16}
```
Here $`U_z`$ denotes a scalar function, not a composition operator. On compact subdisks one has $`|z-\tilde z|\le C\|E_z-E_{\tilde z}\|_2`$ by taking the constant and second harmonic coefficients of their squares. In particular the derivative of this parametrization is injective.

**Lemma 3.** Let the two marks be distinct and use the same noncircular centered normalized ellipse $`E_z`$. Let $`f_i`$ be limits in $`H^{3/4}`$ of real $`H^1`$ functions $`f_{i,l}`$ for which
$`\mathcal A_{i,l}f_{i,l}\to0`$ in $`L^2`$, the parameters converging to those just specified. If
```math
                      f_1-f_2=dE_z[v],\qquad v\in\mathbb R^2,
                                                                    \tag{17}
```
then $`v=0`$ and $`f_1=f_2\in\mathbb R E_z+\mathcal T`$, where $`\mathcal T`$ is the translation space.

*Proof.* We justify using [I] for these limits. In each of its two phase charts write $`F=b f/H`$ as a function of $`x`$. We first obtain the kernel expansion [I, (9)–(10)] with absolutely summable rather than necessarily $`H^1`$ coefficients. In [L, (11)–(16)] the first-order operator $`T_+`$ applied to the pullback of $`f_{i,l}`$ is bounded in $`H^{-1/4}`$ in the normalized phase; the first-order coefficients vary smoothly. The diagonal functions, after harmless translations of this phase, are three elementary functions and
```math
             e^{inx} a_n(x),\quad |n|\ge2 ,
```
where $`a_n`$ are bounded in every smooth norm uniformly on compact parameter neighborhoods, and the $`L^2`$ norms of the columns are bounded above and below. These facts follow from [L, (13), (19)] and the real nonvanishing of the theta denominator. The amplitudes here include any constant phases from translation. For each fixed label the normalized column and multiplier vary continuously. Standard boundedness of pullbacks on $`H^{3/4}`$ follows by interpolation from $`L^2,H^1`$.

The coefficients in this orthogonal expansion are bounded in weighted $`\ell^2`$ with weights $`\langle n\rangle^{-1/4}`$, $`\langle n\rangle=\sqrt{1+n^2}`$. Indeed the coefficient matrix against Fourier modes $`k`$ has entries $`O_M((1+|n-k|)^{-M})`$ for every $`M`$ by integrating the amplitudes by parts, which absorbs the polynomial weight ratio. Each fixed inactive coefficient tends to zero by [L, (16)] because its limiting phase multiplier differs from one. Passing back by [L, (21)] divides the coefficient sizes by order $`|n|`$, so the coefficients for $`F`$ are bounded in weighted $`\ell^2`$ with weights $`\langle n\rangle^{3/4}`$. Their tails are uniformly summable by Cauchy–Schwarz. Keeping the elementary part and passing to the limit on each label (subsequences suffice) proves the claimed absolutely convergent expansion. All these steps are on a common period $`2\pi`$ by phase normalization.

The two phase speeds have nonconstant ratio: they are proportional to $`1/(H Q_i)`$ and the corresponding $`\gamma_i`$ differ. Indeed equal $`b,\gamma`$ would give equal $`m`$, hence equal marks by (3). Now repeat [I, §§3–4] with the right side of (17). We detail what changes. The multiplicative gaps and the local Gaussian estimates of [I, §3] use only absolute summability. The additional term is analytic on a fixed narrow neighborhood of the real circle and gives an exponentially small integral against the same test by a downward contour displacement. Thus both sequences decay exponentially, and any finite limiting strip of their theta-cleared sums has the natural-boundary property proved there.

In the coordinate $`\zeta=e^{2i\theta}`$ the two slits from [I, (14)] have the same first endpoint $`P`$ (the interior zero of $`H^2`$) and distinct second endpoints (the zeros of $`Q_i^2`$). The additional term is locally meromorphic on the punctured open disk away from $`P`$ on continued square-root sheets. Therefore the truncated-oval and regular-slit contradictions of [I, §4] still apply: the common exterior avoids $`P`$, the oval boundaries avoid $`P`$, and any exposed regular slit point used in the proof can be chosen away from $`P`$ and zero. Equal ovals would force equal phase speeds. As a result both theta-cleared series extend **strictly past** their respective top half-period lines. This last conclusion is all that is needed; we do not presume entire continuation in the presence of the extra term.

Approach the shared endpoint $`P`$ along a path off the two slits, on a common angular lift. Each $`f_i=H F_i/b`$ stays bounded there: in its phase the factor $`H`$ has a simple zero, and $`F_i`$ can have at worst a simple pole from $`\vartheta_4`$. In contrast $`dE_z[v]`$ is unbounded for $`v\ne0`$. After rotation $`P`$ corresponds to $`\theta-\psi=\pi/2+i\,\operatorname{arcosh}(1/\sqrt{1-b^2})`$; the second cosine and sine there are respectively nonzero real and nonzero purely imaginary. The derivative of the square root in (16) thus has a nonvanishing numerator over a vanishing denominator for any nonzero real $`v`$. Differentiating the normalization adds only a bounded term. This proves $`v=0`$. With equal functions the rest of [I, §4] applies: the unshared folds give even or odd reflection, entire meromorphic continuation and the double imaginary period, excluding all nonelementary labels. The resulting elementary functions are in $`H^1`$, or directly the original expansion now has only finitely many terms. This proves Lemma 3. $`\square`$

### 5. Uniformity when the two fits move

*Proof of Theorem B.* Suppose the conclusion, including neighborhood uniformity, fails. Take pairs of marks tending to the given pair and fits in the specified compact range. Let $`h_l`$ be counterexamples with
```math
     d_l^2=\|r_{1,l}\|_X^2+\|r_{2,l}\|_X^2>0,\qquad
     D_{B_l}(\delta_{1,l}+\delta_{2,l})=o(d_l^2).
                                                                    \tag{18}
```
By translation and scaling normalize $`P_1h_l=0`$, $`\langle h_l\rangle=1`$. Widths give $`2\le D_{B_l}\le\pi`$, by comparison with a constant and with a diameter segment. After this translation the support functions are uniformly bounded in Lipschitz norm: translating any point of the body to zero first gives the bound by the diameter, and removing its first harmonic adds at most a fixed multiple. Thus $`d_l`$ are bounded above. Pass to limits of the parameters and uniformly of the supports. In fact the latter convergence holds in $`H^1`$: $`h_l+h_l''`$ are nonnegative measures of fixed mass, giving a uniform $`O(n^{-2})`$ tail for each Fourier coefficient.

By (15), (18), the limiting support solves both angular equations, since the step maps converge smoothly and the pullbacks are uniformly bounded on $`L^2`$. This argument allows a degenerate body as limit. Since at least one limiting fit is noncircular, [I, (8)] forces **the same** noncircular centered ellipse for both fits and the limiting normalized support. In particular $`d_l\to0`$ and both limiting parameters in (16) equal some $`z\ne0`$.

Set $`f_{i,l}=r_{i,l}/d_l`$. These functions have zero mean and first harmonics; their squared $`X`$ norms sum to one. Extract limits in $`H^{3/4}`$ by compactness from (1). Equation (15) gives $`\mathcal A_{i,l} f_{i,l}\to0`$ in $`L^2`$. The vectors $`(z_{2,l}-z_{1,l})/d_l`$ are bounded by (16), because
```math
      f_{1,l}-f_{2,l}=(E_{z_{2,l}}-E_{z_{1,l}})/d_l .
```
A subsequential vector limit $`v`$ therefore gives (17), even with smooth convergence of this difference. Lemma 3 and the three removed harmonics imply
```math
 f_{i,l}\to0\ \text{in }H^{3/4},\qquad
 |z_{2,l}-z_{1,l}|=o(d_l),\qquad f_{1,l}-f_{2,l}\to0\ \text{smoothly}.
                                                                    \tag{19}
```

What remains is genuinely a high-frequency problem. Relabel so that the first limiting mark is irrational. Suppress the index $`l`$ and put
```math
                     g=H_1 f_1',\qquad v_*=g\circ\xi_1^{-1}.
```
By (15), (19), and the positive limiting $`t_i`$,
```math
                      \|(I+U_{T_i})(H_i f_i')\|_2=o(1).
```
Here we can replace **both** $`H_i f_i'`$ by $`g`$ at cost $`o_{L^2}(1)`$. Indeed $`f_1'-f_2'\to0`$ smoothly and $`\|H_1-H_2\|_\infty=o(d_l)`$ by (19) and smooth dependence off the circle. Also $`\|f_i'\|_2=O(d_l^{-1})`$ by the uniform Lipschitz bound before normalization. This last estimate uses that we are dealing with convex supports; we have not assumed the normalized perturbations bounded in $`H^1`$.

In the first phase the two maps are
```math
      R_l:x\mapsto x+2\pi\rho_{1,l},\qquad
      S_l=\xi_{1,l}\circ T_{2,l}\circ\xi_{1,l}^{-1}.
```
Their limits meet the hypotheses of Theorem C. To see the nonrotation condition, if $`S`$ were a rotation, $`T_2`$ would preserve both $`d\xi_1`$ and $`d\xi_2`$. The ratio $`\xi_1'/\xi_2'`$ is a constant times $`Q_2/Q_1`$ at the common fitted ellipse. It is a strictly monotone function of $`\cos^2(\theta-\psi)`$ because the two $`\gamma_i`$ differ. Its maximum set consists of two antipodal points. A rotation by $`2\pi\rho_2`$ in phase two cannot preserve this pair: a half turn of angle is also a half turn of phase, and $`0<\rho_2<1/2`$. This proves the condition even for rational $`\rho_2`$.

Hence (6) yields $`\|Gv_*\|_2=o(1)`$. Pulling back and dividing by $`H_1`$ cost bounded factors by Lemma 1, so $`\|G f_1'\|_2=o(1)`$. Since the mean vanishes, this implies $`\|f_1\|_X=o(1)`$ by (1), and then the same holds for $`f_2`$ by (19). This contradicts the normalization and proves Theorem B. $`\square`$

*Proof of the corollary.* Use the same translation and mean normalization. If (5) fails, take a sequence with positive distances and ratio tending to zero. The distances are bounded above by the uniform Lipschitz estimate and comparison with a disk. The two optimized deficits thus tend to zero. Choose individual fits to within $`o(\operatorname{dist}_X(h,\mathcal E)^2)`$ of the two suprema. Pass to a limiting body and parameters as before. The inradius bound gives interior in the limit. The lengths are continuous by [L, §2], and the limits $`b_i=0`$ are impossible by the strict endpoint comparison in [I, §1], valid along the sequence by uniform convergence of widths and concentration of the normalized integral. By [I, Theorem B] and the stated absence of a common circular label, the limiting body is an ellipse. The separation from a disk forces it noncircular and the two limiting fits are its own. Theorem B now applies in a fixed compact range, contradicting the assumed failure since each $`\|r_i\|_X`$ bounds the distance to $`\mathcal E`$ from above. This proves (5). $`\square`$

**What is not claimed.** We have not proved a full $`H^1`$ estimate for these irrational pairs. The single logarithm in (1) comes from the next term of the change of scale (7), not from a matching construction showing optimality. Nor do we assert uniformity in (4) up to two simultaneous circular fits.
