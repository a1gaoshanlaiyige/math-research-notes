# Every distinct pair of elliptic billiard clocks expands and acts minimally
## A logarithmic inequality for circle actions and stability including rational pairs

*Research draft. Not externally refereed or formally verified. We use the logarithmic multiplier lemma, expanding-word density lemma, and the geometric low-frequency argument in [Near first-order stability from two real billiard marks](near-first-order-stability-from-two-real-billiard-marks.md) ([N]). The present note removes the irrationality hypothesis there. No priority claim is made.*

> **导读**　在同一张非圆椭圆上，分别按两种不同转数前进。即便每种走法单独都只能绕有限个点，两种走法混起来，每个出发点都能走出稠密轨道；还可以在任一小片局部把刻度拉长。这给出全转数对的双测量稳定性，连两种偶数分母都包括。
>
> 我们也证明一个与椭圆无关的圆周不等式。对极小、处处可膨胀的光滑群作用，不存在用同一套相位随各生成元变换的非常数标量广义函数。定量估计只损失一个对数。广义函数这里像函数那样复合，并非像测度那样推前。

### 1. Consequences for convex bodies

We use the maximal average length $`\mathscr L_\rho(h)`$ and the lower bound $`W_{b,\psi,\rho}(h)`$ of [N, §1]. To recall the data, $`h`$ is the support function in normal angle $`\theta`$ of a compact plane convex body with interior and diameter $`D_B`$. For $`0<\rho<1/2`$, $`\mathscr L_\rho`$ is the limit of the maximum perimeter per edge of an inscribed polygon as edge count goes to infinity and winding over edge count tends to $`\rho`$. Steps in a positively oriented period-one parametrization lie in $`[0,1]`$. At $`\rho=p/q`$ it is exactly the maximum for that winding and edge count divided by $`q`$.

Write
```math
 \begin{gathered}
 K=K(m),\quad J=2\rho K,\quad A=K-J,\quad b=\operatorname{dn}(A\mid m),
       \qquad t=\operatorname{sn}(J\mid m),\quad \gamma=mt^2,\\
 H=\sqrt{1-(1-b^2)\sin^2(\theta-\psi)},\quad
 Q=\sqrt{1-\gamma\cos^2(\theta-\psi)},\qquad
 W_{b,\psi,\rho}(h)=\frac{t}{2K}\int_0^{2\pi}h(\theta)/Q(\theta)\,d\theta .
                                                                    \tag{1}
 \end{gathered}
```
The Jacobi parameter $`m`$ is uniquely determined by $`b\in(0,1]`$ at fixed $`\rho`$. Denote the circular mean by $`\langle\cdot\rangle`$, the projection on the first harmonics by $`P_1`$, and put
```math
 \delta=\mathscr L_\rho(h)-W_{b,\psi,\rho}(h),\qquad
 r=h-P_1h-\langle h\rangle H/\langle H\rangle,\qquad
 \|f\|_X^2=\sum_{n\in\mathbb Z}
       \frac{(1+n^2)|\widehat f(n)|^2}{\log^2(\mathrm e+\sqrt{1+n^2})}.
                                                                    \tag{2}
```

**Theorem A.** For **any** two distinct real marks in the open interval and any $`0<b_*\le b^*<1`$,
```math
    D_B(\delta_1+\delta_2)\ \ge\ c(\|r_1\|_X^2+\|r_2\|_X^2)           \tag{3}
```
uniformly over independent choices $`b_i\in[b_*,1]`$, $`\min b_i\le b^*`$ and all orientations. The constant $`c>0`$ can be chosen uniformly on any compact subset of
$`\{(\rho_1,\rho_2):0<\rho_i<1/2,\ \rho_1\ne\rho_2\}`$.

Consequently, for a fixed noncircular ellipse $`E`$ and all bodies having its directional widths, any two such maxima give
```math
    D_B\sum_{i=1}^2\big(\mathscr L_{\rho_i}(h)-\mathscr L_{\rho_i}(h_E)\big)
                       \ \ge\ c\|(I-P_1)(h-h_E)\|_X^2.               \tag{4}
```
The constant is uniform on compact noncircular, nondegenerate ranges of axis ratios and compact separated mark ranges. The corollary [N, (5)] on optimizing both fits holds with the same inradius, separation from a disk and exclusion of a common circular label as there, but **no irrationality condition**.

For example, both marks $`1/6,1/10`$ individually have a central-odd alternating sector at high frequency. The estimate still applies on every compact noncircular range. A full first-order estimate is already available for various rational pairs by [Two polygon deficits characterize ellipses](two-polygon-deficits-characterize-ellipses.md). We do not claim a sharp loss in the other cases or uniformity as both ellipses approach a circle.

The rest of this note gives two results behind Theorem A. First we check the global dynamics, including the rational-rational case. Then we prove a circle group estimate without requiring one generator to be an irrational rotation.

### 2. A maximum-gap argument for two clocks

Set the common orientation to zero, $`0<b<1`$, $`e=\sqrt{1-b^2}`$ and $`\omega=\pi/(2K)`$. For each mark define the phase $`\xi`$ by
```math
 \begin{gathered}
     \xi(-\pi/2)=0,\qquad \xi'(\theta)=\omega/(H Q),\\
     \xi=\omega u,\qquad
     (\cos\theta,\sin\theta)=
     (b\operatorname{sn} u,-\operatorname{cn} u)/
                   \sqrt{1-e^2\operatorname{sn}^2u}.
                                                                    \tag{5}
 \end{gathered}
```
These equivalent formulas, the identities $`e^2=m\operatorname{sn}^2 A`$ and $`m=e^2+b^2\gamma`$, and monotonicity of the parameters are in [A Lamé spectrum for elliptic billiard comparisons](a-lame-spectrum-for-elliptic-billiard-comparisons.md), §§2–3. The angle and phase are on circles of length $`2\pi`$ with a half turn acting as a half turn. The angular step is $`T_i=\xi_i^{-1}\circ R_{2\pi\rho_i}\circ\xi_i`$, with $`R_c`$ translation by $`c`$.

**Theorem B.** For every noncircular axis ratio and every pair of distinct marks the group generated by $`T_1,T_2`$ acts minimally: every orbit is dense. Moreover for every point a finite word has derivative greater than one there, even using just positive powers in the first phase coordinate.

*Proof.* Order $`\rho_1<\rho_2`$. Use $`x=\xi_1(\theta)`$, $`y=\xi_2(\theta)=\phi(x)`$. The generators become $`R=R_{2\pi\rho_1}`$ and $`S=\phi^{-1}R_{2\pi\rho_2}\phi`$. Write $`d(x)=\operatorname{dist}(x,\pi\mathbb Z)`$. The lift $`\phi`$ is odd, $`\phi(x+\pi)=\phi(x)+\pi`$, $`\phi(\pi/2)=\pi/2`$ and
```math
            \phi'(x)=\frac{\omega_2}{\omega_1}\frac{Q_1}{Q_2}
                \quad\text{is strictly increasing in }d(x).         \tag{6}
```
Indeed at fixed $`b`$ the higher mark has larger $`m`$ since $`b`$ increases with $`\rho`$ at fixed $`m`$ and decreases with $`m`$ at fixed $`\rho`$. Thus $`\gamma_2>\gamma_1`$, and the ratio in (6) strictly increases with $`\cos^2\theta`$. In particular $`d(\phi(x))=\phi(d(x))`$.

The key strict inequality is
```math
         \phi(\beta_1)>\beta_2,
                \qquad \beta_i=\pi(1/2-\rho_i)=\omega_i A_i .       \tag{7}
```
At phase $`\beta_i`$ the angle is in $`(-\pi/2,0)`$ and
```math
          -\tan\theta_i=\frac{\operatorname{cn}A_i}
                                 {b\operatorname{sn}A_i}
                          =\frac{\sqrt{\gamma_i}}e .
```
Here $`\operatorname{cn} A_i=b t_i`$ by the quarter-period identity. So $`\theta_2<\theta_1`$, which is precisely (7).

For every starting point some power of $`R`$ brings it to $`x'`$ with $`d(x')\ge\beta_1`$. For an irrational rotation this is immediate by density. For a reduced mark $`p/q`$ the grid modulo $`\pi`$ has mesh $`\pi\gcd(2,q)/q`$, whose half is at most $`\pi p/q`$. Likewise from any point in phase two a power of the second rotation brings it to within $`\beta_2`$ of zero modulo $`\pi`$: the half mesh is at most $`\pi(q-2p)/(2q)`$ since $`q-2p\ge\gcd(2,q)`$. All powers may be taken nonnegative. By (7) one can thus strictly decrease the distance $`d(\phi(x'))`$ using $`S^l`$, giving $`d(S^l x')<d(x')`$. By (6),
```math
                 (S^l)'(x')=\phi'(x')/\phi'(S^l x')>1.
```
This proves the expansion assertion for words $`S^l R^k`$. For the group in another smooth metric, repeat expanding words from successive images using a uniform expansion factor available by compactness. The resulting arbitrarily large derivatives absorb any bounded change of metric.

If either mark is irrational, minimality follows from that generator alone. Otherwise let a nonempty proper closed invariant set be given. A largest complementary gap exists since the lengths of the gaps are summable. Its length $`L`$ is at most $`2\pi/q_1<\pi`$ by rotation invariance. Move its midpoint by a power of $`R`$ to a point with $`d(x)\ge\beta_1`$. The gap has unchanged length $`L`$. Its image in phase two has lifted midpoint
```math
              M_L(x)=\tfrac12\big(\phi(x+L/2)+\phi(x-L/2)\big).
```
We claim $`d(M_L(x))\ge\phi(d(x))`$. Indeed by oddness and half turns take $`0\le x\le\pi/2`$. The midpoint lies in this same interval by monotonicity in $`x`$ and the fixed endpoints. For $`0\le t\le L/2`$,
```math
              \sin^2(x+t)-\sin^2(x-t)=\sin(2x)\sin(2t)\ge0.
```
Therefore $`\phi'(x+t)\ge\phi'(x-t)`$ by (6); integrate in $`t`$ to prove the claim.

The midpoint in phase two is consequently farther than $`\beta_2`$ from zero modulo $`\pi`$. Translate by the second rotation until that distance strictly decreases, keeping the gap length $`L'`$ fixed **in phase two**. Since $`L<\pi`$, also $`L'<\pi`$. For a fixed such $`L'`$ the corresponding length in phase one
```math
       \phi^{-1}(y+L'/2)-\phi^{-1}(y-L'/2)
```
strictly decreases with $`d(y)`$: the derivative of $`\phi^{-1}`$ strictly decreases with distance to $`\pi\mathbb Z`$, and the same sine identity gives a strict inequality for $`0<y<\pi/2`$. We have thus obtained a larger complementary gap in phase one, impossible. This proves Theorem B. $`\square`$

### 3. A group estimate with a logarithmic loss

Let $`F_1,\ldots,F_d`$ be smooth orientation-preserving circle diffeomorphisms, generating a group $`\Gamma`$. Say the action is expanding if for every point some group element has derivative strictly above one there. We use scalar pullback $`U_W v=v\circ W`$, also on generalized functions: with respect to normalized circle measure the dual test is $`a\mapsto(a\circ W^{-1})(W^{-1})'`$. This is **not** invariance as a density under pushforward.

For context, pointwise expansion and minimality have been studied in the theory of smooth group and semigroup actions, including ergodicity and robustness of minimality; see [Deroin, Kleptsyn and Navas](https://arxiv.org/abs/0806.1974), §1, and [Barrientos, Fakhari, Malicet and Sarizadeh](https://arxiv.org/abs/1307.6054), Theorems A and B. Our arguments below use explicit smooth densities and tests rather than drawing a quantitative inequality from qualitative ergodicity.

**Theorem C.** Suppose $`\Gamma`$ acts minimally and is expanding. Fix complex scalars $`\lambda_i`$ of absolute value one.

1. Every scalar distribution satisfying $`U_{F_i}v=\lambda_i v`$ for all generators is constant, thus zero unless all $`\lambda_i=1`$.
2. Let $`G`$ be the circle Fourier multiplier
```math
                        \ell(n)=(\log(\mathrm e+\sqrt{1+n^2}))^{-1}.
```
If at least one $`\lambda_i\ne1`$, then for $`v\in L^2`$
```math
            \|Gv\|_2\le C\sum_{i=1}^d\|U_{F_i}v-\lambda_i v\|_2 .    \tag{8}
```
If all $`\lambda_i=1`$, replace $`v`$ on the left by $`v-\langle v\rangle`$. The constants with these fixed scalars work for all tuples of generators in some smooth neighborhood.

An ingredient in both proofs is [N, Lemma 2]. By compactness choose a finite list of words $`W_j`$ (inverses allowed), a smooth nonnegative partition of unity $`p_j`$, and $`\Lambda>1`$ with $`W_j'\ge\Lambda`$ on $`\operatorname{supp}p_j`$. There is a smooth probability density $`a\ge0`$ such that, writing $`\tau_j=W_j^{-1}`$,
```math
            a_j=p_j a,\quad b_j=(a_j\circ\tau_j)\tau_j',\qquad
                      \sum_j a_j=a=\sum_j b_j.                     \tag{9}
```
Indeed the transfer $`a\mapsto\sum b_j`$ preserves mass. The $`r`$-th derivative in $`L^1`$ contracts at top order by $`\Lambda^{-r}`$, with bounded lower-order costs. Cesàro averages starting from one have smoothly converging subsequences. This construction works with uniform bounds in all smooth norms along a smoothly convergent sequence of generators: choose strict margins initially and keep the words and partition fixed. We require positivity only on some open interval, not everywhere.

### 4. Ruling out distributional obstructions

We supply the estimates for a Gaussian test at varying scale. Write
```math
          \operatorname{Op}_N(p)e^{inx}=p(x,n/N)e^{inx},\qquad
                P_N=\operatorname{Op}_N(e^{-t^2}),\qquad N\ge1,
```
where symbols are smooth in $`x`$, rapidly decreasing with all derivatives in $`t`$, uniformly in $`x`$. The letter $`t`$ is now the continuous frequency argument. For $`r\ge0`$ denote by $`O_r(N^{2r-1})`$ an operator bounded by this order from $`H^{-r}`$ to $`H^r`$. We will use
```math
 \begin{split}
 U_\tau P_N U_W
     &=\operatorname{Op}_N\!\left(e^{-(t/\tau'(x))^2}\right)
                                                   +O_r(N^{2r-1}),\\
 \operatorname{Op}_N(p)^* b\operatorname{Op}_N(p)
     &=\operatorname{Op}_N(b|p|^2)+O_r(N^{2r-1}),\\
 [\operatorname{Op}_N(p),b]&=O_r(N^{2r-1}),                         \tag{10}
 \end{split}
```
for smooth $`W`$ as above, $`\tau=W^{-1}`$, and real smooth multiplication $`b`$. Bounds can be uniform over compact smooth symbol families with the indicated decay.

*Kernel verification.* The local kernel with ordinary integration measure $`dy`$ is the periodization in $`x-y`$ of $`N k(x,N(x-y))`$, where $`k`$ is the real-line inverse Fourier transform of $`p`$ in $`t`$. It and all its derivatives are rapidly decreasing in the second argument. For the first line, on a local lift freeze
```math
       N k(N(\tau(x)-\tau(y)))\tau'(y)
           \quad\text{to}\quad
       N k(N\tau'(x)(x-y))\tau'(x)
```
for the inverse Gaussian transform $`k`$. The argument discrepancy is $`O(N|x-y|^2)`$ and the weight discrepancy $`O(|x-y|)`$. For the last line the factor $`b(y)-b(x)`$ gains the same order. In the middle line write the kernel as the integral of
```math
          N^2 \overline{k(z,N(z-x))}\ b(z)\ k(z,N(z-y))\,dz .
```
Freezing only the smooth base points $`z`$ to $`x`$ in $`k,b`$ gives the kernel of $`b(x)|p(x,t)|^2`$ by Fourier inversion. The discrepancy gains $`O(|z-x|)`$ times rapidly decreasing bounds in both scaled differences. One may unfold the integral by periodization, or take both distances small and discard the rapidly decreasing tails.

More explicitly, all three error kernels after $`j`$ derivatives in $`x`$ and $`k_0`$ in $`y`$ are bounded by
```math
                 C_M N^{j+k_0}(1+N\,\operatorname{dist}(x,y))^{-M}
```
for every $`M`$. To see derivative stability of the gain, use $`N^{-1}\partial_x,N^{-1}\partial_y`$: hitting a smooth discrepancy costs $`O(N^{-1})`$, and in the first line a scaled derivative of the argument discrepancy costs $`O(|x-y|)`$ or $`O(N^{-1})`$ at order two or higher. All polynomial factors in scaled distances are absorbed by the rapid tails. For the product integral, the convolution of two such tails decays to any prescribed order by starting with sufficiently many powers. The Schur integral bound now gives $`O(N^{j+k_0-1})`$ on $`L^2`$ for the differentiated kernel. Using all derivatives up to $`r`$ in each variable proves (10) at nonnegative integer $`r`$ (write an $`H^{-r}`$ input as a sum of derivatives of $`L^2`$ inputs), and interpolation gives real $`r`$.

*Regularity gain.* Suppose $`v`$ is a simultaneous eigen-distribution and belongs to $`H^{-r}`$ for some $`r\ge0`$; such a starting $`r`$ always exists on the circle. Each word acts on $`v`$ by a scalar of modulus one. Test the exact identity
```math
        \sum_j\int a_j
         \left(\bar v\, P_N v-\overline{U_{W_j}v}\,P_N U_{W_j}v\right)dx=0
```
using distribution pairings, legitimate since $`P_N`$ is smoothing. Change variables in the second terms and use (9)–(10) to obtain
```math
 \left\langle v,\operatorname{Op}_N
     \left(\sum_j b_j(x)
               (e^{-t^2}-e^{-L_j(x)^2t^2})\right)v\right\rangle
                   =O(N^{2r-1}\|v\|_{H^{-r}}^2),\qquad L_j=1/\tau_j'.
                                                                    \tag{11}
```
Each $`L_j\ge\Lambda`$ on $`\operatorname{supp}b_j`$. The left symbol is nonnegative, but its quantization need not be. We retain the following positive part with the same error:
```math
   \int_1^{\Lambda_0}\int a(x)\,|A_{N,s}v|^2\,dx\,ds
                    \le C_r N^{2r-1}\|v\|_{H^{-r}}^2 ,
 \quad A_{N,s}=\operatorname{Op}_N(\sqrt{2s}\,t e^{-s^2 t^2/2}),
              \qquad 1<\Lambda_0<\Lambda .                         \tag{12}
```
Indeed integrate $`2s\,t^2 e^{-s^2t^2}`$ from $`1`$ to $`L_j`$. The part up to $`\Lambda_0`$ gives (12) by (9) and the middle line of (10). For the rest, smoothly modify $`L_j`$ away from $`\operatorname{supp}b_j`$ to stay above $`\Lambda_0`$ and put $`s=\Lambda_0+u(L_j(x)-\Lambda_0)`$, $`0\le u\le1`$. Each symbol is the square of the displayed amplitude with this $`s(x)`$, times the smooth nonnegative weight $`b_j(L_j-\Lambda_0)`$. The middle line of (10) again makes the quadratic form nonnegative up to the same error uniformly in $`u`$. This proves (12).

Take a nonzero smooth cutoff $`\chi`$ supported where $`a`$ is bounded below positively. Then (12) holds for $`A_{N,s}(\chi v)`$ with the weight $`a`$ replaced by one and a changed constant. In fact the commutator maps $`H^{-r}`$ to $`L^2`$ at cost $`O(N^{r-1})`$ by the same kernel bounds with no output derivatives. On $`N\le |n|\le2N`$ the multiplier of $`A_{N,s}`$ has modulus bounded below independently of $`1\le s\le\Lambda_0`$. Thus
```math
             \sum_{N\le |n|\le2N}|\widehat{\chi v}(n)|^2
                           \le C_r N^{2r-1}\|v\|_{H^{-r}}^2 .       \tag{13}
```
Dyadic summation shows $`\chi v\in H^{-r+1/4}`$. By minimality, translates of the open set where $`\chi\ne0`$ cover the circle. The eigen-equations transport the local gain by smooth changes of variables, bounded on all these Sobolev spaces by differentiation, duality and interpolation. A finite subcover and partition of unity give $`v\in H^{-r+1/4}`$ globally. Start with an integer $`r`$ and iterate to $`v\in L^2`$.

For clarity we finish without an ergodicity theorem. Any measurable set invariant modulo null sets under a minimal expanding smooth group is null or conull. Indeed take a density point of a positive-measure invariant set and shrinking intervals around it. Apply expanding words until each image first reaches a fixed small size. One can do this by a Lebesgue number for the finite expanding cover. The distortion is uniformly bounded since the sum of intermediate lengths is bounded by a geometric series and the log derivatives of the finite list are Lipschitz. The images still have relative complement tending to zero. Passing to a subsequence of their endpoints gives an open interval conull in the set, hence by minimality the entire circle modulo null sets. This argument would give constancy immediately for trivial phases.

For arbitrary phases we give the small extra step. Fix an $`L^2`$ Lebesgue point of $`v`$, meaning the mean of $`|v-v(x_0)|^2`$ on shrinking intervals about $`x_0`$ tends to zero. Such points have full measure by differentiation of $`v,|v|^2`$. Apply precisely the same expanding interval construction. The products of word phases have a convergent subsequence on the unit circle. Bounded distortion then gives an interval on which $`v`$ is constant almost everywhere. Its translates again cover, and the constants on overlaps agree, so connectedness gives one constant. This proves part 1. $`\square`$

### 5. Proof of the uniform logarithmic inequality

Suppose (8) fails for a sequence of generator tuples converging smoothly to the specified one. In the all-trivial case subtract the means first. Write $`v_l`$ for a sequence normalized by $`\|Gv_l\|_2=1`$ with all residuals tending to zero. Every weak subsequential limit of $`Gv_l`$ is zero. Indeed applying $`G^{-1}`$ gives convergence distributionally along that subsequence, and the $`v_l`$ are bounded in $`H^{-1}`$. Since the smooth adjoint tests for pullbacks converge smoothly, the distributional limit satisfies all limiting eigen-equations. Part 1 and the normalization of means in the trivial case prove the assertion.

Extract a weak probability limit $`\mu`$ of $`|Gv_l|^2 dx`$. We need only that this measure has full support. For each smoothly converging sequence $`W_l\to W`$ of generator words of fixed type, including inverses, write $`\tau_l=W_l^{-1}`$. By [N, Lemma 1] one has
```math
          U_{\tau_l}G U_{W_l}=G+(\log\tau_l')G^2+G K_l G,            \tag{14}
```
where $`K_l`$ converge in operator norm to a compact operator on $`L^2`$. Since $`G`$ is compact and $`Gv_l\rightharpoonup0`$, (14) shows
```math
                  G U_{W_l}v_l=U_{W_l}Gv_l+o_{L^2}(1).
```
By telescoping, $`U_{W_l}v_l`$ differs from the prescribed phase product times $`v_l`$ by $`o_{L^2}(1)`$, using uniform $`L^2`$ boundedness of fixed words and their inverses. Therefore for every smooth $`c`$,
```math
                 \int c\,d\mu=\int(c\circ W^{-1})(W^{-1})'\,d\mu .
```
The support is nonempty and invariant, hence full by minimality.

Apply (9) to the expanding words for the varying tuples and pass to a subsequence of smoothly converging densities. For each tuple the exact sum identity in §4 with $`P_N`$ replaced by $`G`$ now has error $`o(1)`$. Indeed testing a residual against $`Gv_l`$ is bounded in the required way, and one can move $`G`$ by self-adjointness across the pairing in the opposite term because $`\|G(a_{j,l}v_l)\|_2`$ is uniformly bounded by [N, Lemma 1]. The change of variables, (14) and the compact commutator $`[G,c]=G K_c G`$ of that lemma give, as in [N, (12)–(14)],
```math
         \sum_j\int b_{j,l}(-\log\tau_{j,l}') |Gv_l|^2\,dx =o(1) .
                                                                    \tag{15}
```
In more detail, the leading terms involving $`\bar v_l\,Gv_l`$ cancel exactly by (9). In the $`G^2`$ term move one $`G`$ onto the coefficient times $`v_l`$; the commutator and the error in (14) vanish by weak nullity of $`Gv_l`$ and compactness. These operations do not use boundedness of $`\|v_l\|_2`$.

The left side of (15) is at least $`(\log\Lambda)\int a_l|Gv_l|^2\,dx`$. This lower bound tends to $`(\log\Lambda)\int a\,d\mu>0`$ since the limiting smooth probability density is positive on an open interval and $`\mu`$ has full support. This contradiction proves part 2 of Theorem C.

### 6. From the group estimate to actual maximal lengths

Apply [N, §§4–5] with one change at its high-frequency step. We spell out why no irrationality hypothesis remains. Assume that (3) fails on the stated compact sets and take a countersequence of normalized supports with $`\langle h_l\rangle=1`$, $`P_1 h_l=0`$ and limiting marks and fit parameters. In the notation of (2) put $`d_l^2=\sum_i\|r_{i,l}\|_X^2>0`$. The assumption is
```math
                 D_{B_l}\sum_i\delta_{i,l}=o(d_l^2).
```
The comparison operator is
```math
    \mathcal A_i h=(I+U_{T_i})(t_iH_i h')
                  +(I-U_{T_i})(\operatorname{sn}(A_i\mid m_i)Q_i h),\qquad
    \|\mathcal A_i h\|_{L^2(d\xi_i/(2\pi))}^2\le 2D_B\delta_i
```
by [N, (15)]. Compactness of normalized convex supports in $`H^1`$ and [Two real rotation numbers single out a noncircular ellipse](two-real-rotation-numbers-single-out-a-noncircular-ellipse.md), (8), force both limiting fits to coincide with the same noncircular normalized ellipse. This step uses $`\min b_i\le b^*`$ and only distinctness of the limiting marks. It gives $`d_l\to0`$.

Now $`f_{i,l}=r_{i,l}/d_l`$ are bounded in $`X`$, compact in $`H^{3/4}`$ and have comparison residuals tending to zero in $`L^2`$. Their differences are normalized differences of the two fitted ellipses. Lemma 3 of [N], which assumes only distinct marks, excludes a nonzero limiting tangent of the difference. As in [N, (19)], after passing to a subsequence
```math
         f_{i,l}\to0\text{ in }H^{3/4},\quad
         f_{1,l}-f_{2,l}\to0\text{ smoothly},\quad
         \|H_{1,l}-H_{2,l}\|_\infty=o(d_l).
```
The normalized supports have bounded Lipschitz norms before division by $`d_l`$, so $`\|f'_{i,l}\|_2=O(d_l^{-1})`$. It follows that for $`g_l=H_{1,l}f_{1,l}'`$,
```math
                     (I+U_{T_{i,l}})g_l=o_{L^2}(1),\qquad i=1,2 .
```
Indeed the zeroth-order terms vanish in the limit and the two products $`H_{i,l}f'_{i,l}`$ differ by $`o_{L^2}(1)`$.

The limiting two step maps satisfy Theorem B. Thus Theorem C with both scalars $`-1`$, in the neighborhood form of (8), gives $`\|Gg_l\|_2\to0`$. Multiplication by $`1/H_{1,l}`$ is uniformly bounded for this norm by [N, Lemma 1]. Consequently $`\|f_{1,l}\|_X\to0`$ using the zero mean, and $`\|f_{2,l}\|_X\to0`$ by the smooth difference, contradicting $`\sum_i\|f_{i,l}\|_X^2=1`$. This proves (3). The applications (4) and the optimized corollary follow exactly as in [N, §§1,5], using (3) in place of its restricted version. $`\square`$

**Scope.** The group argument applies to all smooth minimal expanding circle actions as stated, while the geometric application uses the special clock inequality (7). The measurements include widths in (4) or the integrals (1) in (3). The estimate makes no claim that two bare lengths determine the boundary.
