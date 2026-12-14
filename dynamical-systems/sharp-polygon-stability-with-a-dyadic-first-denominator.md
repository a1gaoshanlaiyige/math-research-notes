# Sharp polygon stability with a dyadic first denominator
## Phase locking at an imposed direction, even when packets collide

*Research draft. Not externally refereed or formally verified. Prerequisites: [An odd prime changes the sharp polygon stability exponent](an-odd-prime-changes-the-sharp-polygon-stability-exponent.md) ([O]) and [Sharp two-polygon stability at the circle for dyadic denominators](sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) ([D]). No priority claim is made.*

> **导读**　先前的磁相位反例很依赖四边形：它的半圈关系正好能消掉一项干扰，而且可以自由选择波包的方向。本篇处理八边形、十六边形乃至任意二次幂分母的第一种测量。干扰不再消失，需要另选方向与之同步；这又可能迫使许多波包撞在一起。
>
> 这里不躲开碰撞。先证所有可能互撞的差向量必须共线，再把角度微调到整条线上同相，使碰撞不损失有效信号。由此得到例如八边形配四十八边形的最佳统一稳定阶 $`23/24`$。结论限于用方向宽度校准的两种最大周长。

### 1. Statement and notation

Use the maximal perimeters, width comparisons and fitted remainders of [O, (1)]. Explicitly, for a compact plane convex body with interior, support $`h`$ in normal angle $`\theta`$ and diameter $`D_B`$, let $`L_\rho`$ be the maximal inscribed perimeter at the reduced mark $`\rho=p/q\in(0,1/2)`$, with $`q`$ edges and winding $`p`$. For a fitted axis ratio $`0<b\le1`$ and major direction $`\psi`$ put
```math
 \begin{gathered}
  K=K(m),\quad b=\operatorname{dn}((1-2\rho)K\mid m),\quad
  t=\operatorname{sn}(2\rho K\mid m),\quad
  \gamma=mt^2,\quad \eta=1-b^2,\\
  H=\sqrt{1-\eta\sin^2(\theta-\psi)},\quad
  Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
  \delta_\rho=L_\rho/q-\frac{t}{2K}\int_0^{2\pi}h/Q_\gamma\,d\theta,
  \qquad r=h-P_1 h-\langle h\rangle H/\langle H\rangle .
 \end{gathered}
```
Here $`P_1`$ projects to first harmonics and brackets denote circular mean. Use subscripts for the two marks. Assume
```math
    q_1=2^k,\quad k\ge3,\qquad v_2(q_2)>k,\qquad
     Q=q_2\ \text{has an odd prime divisor},\quad
     r_*=Q/2,\quad 2D=\varphi(r_*).                                 \tag{1}
```
Thus $`8\mid r_*`$, $`D\ge4`$ and $`D`$ is even.

**Theorem.** For fixed marks in (1), the sharp order $`s`$ in
```math
      D_B(\delta_1+\delta_2)\ \ge\
                 c\big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big)           \tag{2}
```
uniformly for independent fits $`b_i\ge b_*>0`$ with $`b_*<1`$, is
```math
                  s=1-\frac1{6D}=1-\frac1{3\varphi(Q/2)} .
```
The same holds for the optimized fits under an inradius bound $`\kappa D_B`$ with $`0<\kappa<1/2`$. Sharpness still holds using a common fit on the left and distance to the whole ellipse family on the right, even on smooth strictly positively curved supports converging to one in $`C^1`$.

The lower estimate is [O, Theorem A]. Together with [O, Theorem B] for $`k=2`$ and [D] for dyadic $`Q`$, this settles the different-valuation case with both denominators divisible by four **when the lower-valuation denominator is dyadic**. We make no sharpness assertion when that denominator has an odd prime factor.

Here is the problem in extending [O, §§4–7]. A square step gives an especially simple near-identity map after its limiting rotation is removed; its flow field through degree two is a single harmonic. For higher dyadic denominators both a constant term and a fourth harmonic occur as potential obstructions. We handle the constant by a parity computation and the fourth harmonic by a second real lattice. This imposes a direction, so the general-position separation argument of [O] would no longer apply. Sections 4–5 address this issue.

### 2. The two extra terms of the relative step

Use the same unrotated ellipse for both fits, with $`\eta>0`$ small. Let
```math
 \begin{gathered}
  x_i'=\frac{\pi}{2K_i H Q_{\gamma_i}},\quad x_i(-\pi/2)=-\pi/2,
       \qquad T_i=x_i^{-1} R_{2\pi\rho_i}x_i,\quad R_\beta(x)=x+\beta,\\
  x=x_2,\quad \phi=x_1 x_2^{-1},\quad R=R_{2\pi/Q},\quad
  \alpha=2\pi/q_1,\quad a_0=Q/q_1,\quad J=R^{a_0},\quad
  S=\phi^{-1} J\phi,\quad W=J^{-1}S .
 \end{gathered}
```
Composition is right to left. In the $`x`$ coordinate the two steps are $`S^{p_1},R^{p_2}`$, with odd exponents. For the fields below $`\exp`$ means the time-one map and errors of maps are smooth errors in every fixed derivative norm. There are a unit complex constant $`c`$, a complex constant $`d`$ and an amplitude $`\omega\asymp\eta`$ such that
```math
 \begin{gathered}
   V_\beta(x)=\Re(c\,\beta e^{2ix}),\qquad
   W(x)=\exp(\omega V_1)(x)
                 +\omega^2\{C+\Re(d e^{4ix})\}+O(\omega^3),\\
                          C=\tfrac12\cot\alpha .                    \tag{3}
 \end{gathered}
```
The parameter $`\omega`$ is smooth from the right at zero with positive derivative.

Indeed, by [D, (4)] and its Taylor discussion the phase difference has a nonzero first-order field proportional to $`\sin 2x`$; through second order the only possible other mode is $`\sin 4x`$ by oddness (the derivatives are even and the normalized phases fix zero). Thus $`\phi`$ is the time-one map of
```math
             X=\omega A+\omega^2 B,\qquad
                 A(x)=\Re(c' e^{2ix}),\qquad |c'|=1/|1-e^{2i\alpha}|
```
up to $`O(\omega^3)`$, with $`B`$ a fourth harmonic. To see this, for $`\phi=\mathrm{id}+\eta X_1+\eta^2 X_2+O(\eta^3)`$ take the field $`\eta X_1+\eta^2(X_2-X_1'X_1/2)`$, absorb the second-harmonic correction into the positive amplitude, and normalize as stated. For $`W`$ we compose the flow of $`X`$ with the subsequent flow of $`-X(\cdot+\alpha)`$. Writing $`A_\alpha=A(\cdot+\alpha)`$, the first field is $`A-A_\alpha=V_1`$. Relative to its flow the order-two terms are
```math
       B-B(\cdot+\alpha)+\tfrac12(A' A_\alpha-A_\alpha' A).
```
The bracket term is $`|c'|^2\sin 2\alpha=\cot\alpha/2`$. This proves (3). With
$`\zeta=e^{2\pi i/r_*}`$ and $`\theta_l=2\pi l/r_*`$, it follows that
```math
      W_l=R^{-l} W R^l=\exp(\omega V_v)+\omega^2 C_l+O(\omega^3),
      \quad v=\zeta^l,\quad C_l(x)=C+\Re(d e^{4ix}\zeta^{2l}).
                                                                    \tag{4}
```

### 3. Two lattices and the choice of direction

Recall from [O, §§3–4] the power basis of $`\mathcal O=\mathbb Z[\zeta]`$, integer coefficient coordinates $`[\beta]`$, the real lattice $`\mathcal S=\Im\mathcal O`$, and the parity homomorphism
```math
        \ell_0(\Im A)=\operatorname{ct}(A-\bar A)\pmod2
```
using constant coefficient in the power basis. For integers $`n\to\infty`$ put
```math
 L=n^{1/(6D)},\qquad w=L^{-4D},\qquad \delta=L^{-1}.
```
Choose $`\Lambda\asymp L^{2D-2}`$ and $`\ell:\mathcal S\to\mathbb Z`$ lifting $`\ell_0`$ by [O, (9)]:
```math
        |\Lambda\sin\theta_l-\pi\ell(\sin\theta_l)|\le C_0 L^{-2},
        \qquad n\omega^2=\Lambda,\qquad
                   \omega\asymp L^{-2D-1}.                        \tag{5}
```
Choose the ellipse to realize this amplitude. The signs of [O, (14)] satisfy the more general relation
```math
       \sigma_{\beta+\beta'}=
       \sigma_\beta\sigma_{\beta'}(-1)^{\ell(\Im(\beta\overline{\beta'}))},
           \qquad \sigma_{\zeta^l}=-1.                             \tag{6}
```
In fact append a walk for $`\beta'`$ to a walk for $`\beta`$ in [O, (14)] and sum the extra area terms. On any real line through the origin the signs thus give an ordinary additive-group character on the lattice points of that line.

**The constant.** We claim $`C\in\mathcal S`$ and $`\ell_0(C)=0`$. Write $`m_0=q_1/2`$ and $`u=\zeta^{a_0}=e^{2i\alpha}`$. Then
```math
                2i C=i\cot\alpha=\sum_{j=1}^{m_0/2-1}u^j .          \tag{7}
```
In particular $`2C`$ is a real element of $`\mathcal O`$ since $`i\in\mathcal O`$. Also there is $`B\in\mathcal O`$ with $`B+\bar B=1`$, by taking minus the sum of the first $`(p-1)/2`$ positive powers of a primitive odd prime root for $`p\mid r_*`$. Thus $`C=\Im(i\,2C B)\in\mathcal S`$. For $`r_*=2^b d_0`$ with $`d_0`$ odd, the cyclotomic polynomial is $`\Phi_{2d_0}(X^{2^{b-1}})`$ (compare primitive roots and degrees). Hence reduction in the power basis preserves exponent classes modulo $`2^{b-1}`$. None of the exponents $`a_0 j`$ in (7) is divisible by $`2^{b-1}`$, since $`a_0=r_*/m_0`$ and $`m_0`$ is a power of two. This proves the claim. As a result,
```math
                 \Lambda C\in 2\pi\mathbb Z+O(L^{-2}).              \tag{8}
```

**The harmonic.** There exists a base direction $`\bar x`$ such that for every $`|x_0-\bar x|\le L^{-2D}`$,
```math
                \Lambda C_l(x_0)\in 2\pi\mathbb Z+O(L^{-1})
                                                  \quad\text{for all }l. \tag{9}
```
If $`d=0`$ this follows from (8). Otherwise use the smaller lattice from $`\zeta^2`$ of order $`r_*/2`$, still divisible by four. Its real subfield has degree $`D'=D/2`$. The sines and cosines of $`2\theta_l`$ all belong to its real lattice. By the trace-dual covering argument of [O, §3], for any prescribed real $`t`$ we may choose $`X`$ with
```math
       |X-t|\le C_1 L^{D'-1},\qquad
     X\cos(2\theta_l),\ X\sin(2\theta_l)\in 2\pi\mathbb Z+O(L^{-1})
                                                        \quad\text{for all }l .
```
Indeed use scales $`L^{1-D'},L,\ldots,L`$ on the dual lattice, targeting $`t/(2\pi)`$ in the first unscaled component and zero in the rest, and multiply the first component by $`2\pi`$.

Set $`R_0=\Lambda |d|`$. First choose $`X`$ for $`t=R_0-2 C_1 L^{D'-1}`$, so $`0<X<R_0`$. Then choose $`Y`$ by the same procedure for $`t=\sqrt{R_0^2-X^2}`$. We get
```math
   \left||X+iY|-R_0\right|\le C_2
        \left(L^{3(D'-1)/2}R_0^{-1/2}+L^{2(D'-1)}R_0^{-1}\right)
                   =O(L^{-(D+2)/4})=O(L^{-1}).                     \tag{10}
```
This uses $`R_0\asymp L^{2D-2}`$. Choose $`\bar x`$ so that $`\Lambda d e^{4i\bar x}`$ has the direction of $`X+iY`$. Its projections on the prescribed rotations satisfy the required estimates, with an additional error $`O(\Lambda L^{-2D})=O(L^{-2})`$ throughout the interval in (9). This proves (9). We do **not** have free choice of the direction in an interval of fixed length.

### 4. A single line of possible collisions

Let $`\lambda>0`$ be small fixed, $`M=\lambda L`$. Constants not subscripted by $`\lambda`$ in the choice of this parameter can be taken uniform for $`0<\lambda\le1`$, for all sufficiently large $`n`$ depending on $`\lambda`$. Use
```math
     P_x(\beta)=V_\beta(x),\qquad
       U_\beta=\exp(\omega V_\beta),\qquad
       x_\beta=U_\beta(x_0).
```
With a complex subscript $`U_\beta`$ denotes a map. Unlike the separated construction of [O], we allow overlaps of the patches at $`x_\beta`$. Fix a sufficiently large constant $`A_0`$ and consider
```math
   \mathcal B=\{\beta\in\mathcal O:|[\beta]|_\infty\le 10M,\ 
                |P_{\bar x}(\beta)|\le A_0 L^{1-2D}\},
                    \qquad T=|\mathcal B|.                         \tag{11}
```
It contains zero. For $`|[\beta]|_\infty\le4M`$ the center satisfies
```math
 x_\beta=x_0+\omega P_{\bar x}(\beta)+
                   O\big((\lambda+\lambda^2)w\big),               \tag{12}
```
by $`|x_0-\bar x|\le L^{-2D}`$, (5) and the flow estimate. Take $`A_0`$ large enough that any two of these centers within $`100w`$ of each other have difference of labels in $`\mathcal B`$. Fix it from now on.

**Collinearity.** If $`\beta,\beta'\in\mathcal B`$, then $`\Im(\beta\overline{\beta'})=0`$. Indeed its absolute value is at most $`C A_0\lambda L^{2-2D}`$ by projecting on the real and imaginary axes after the common unit rotation $`c e^{2i\bar x}`$. Its other real embeddings have size $`O(M^2)`$, since the embeddings of $`\beta,\beta'`$ have size $`O(M)`$. If nonzero it would have magnitude at least $`c_0 M^{2-2D}`$ in the first embedding by the norm bound for $`\mathcal S`$ in [O, §3]. This is impossible for sufficiently small fixed $`\lambda`$. In particular if $`\mathcal B\ne\{0\}`$ its elements all lie on one line.

**Phase adjustment on this line.** We can choose $`x_0`$ in (9) so that, as $`n\to\infty`$,
```math
               e^{in\omega P_{x_0}(\beta)}=\sigma_\beta+o(1)
                                    \quad(\beta\in\mathcal B)       \tag{13}
```
uniformly. This is vacuous for $`\mathcal B=\{0\}`$. Otherwise let $`\Gamma`$ consist of all lattice points on the line and choose a unit vector $`e_1`$ on it. The embedding of $`\Gamma`$ can be written as a full lattice in $`\mathbb R^D`$ with coordinates $`b_j`$ given by $`\beta^{(j)}=e_j b_j`$ for unit complex $`e_j`$, taking the identity embedding first. Indeed the ratio of any two nonzero points on this line is real in the cyclotomic field, hence real under every embedding. Conversely multiplying one nonzero point by real elements of $`\mathcal O`$ gives rank $`D`$ on this line. The lattice is discrete by the full complex embedding and has
```math
                   \prod_{j=1}^D |b_j|\ge1\quad(\beta\ne0).         \tag{14}
```
By (6) the signs along $`\Gamma`$ are an additive character. Thus in these coordinates they are $`e^{2\pi i b\cdot z}`$ for some $`z\in\mathbb R^D`$, determined up to the ordinary dual lattice (choose its values on a basis).

For any fixed real target $`T_0`$, possibly depending on $`n`$, we can choose such a representative with
```math
      z_1=T_0+o(L^{2D-1}),\qquad z_j=o(L^{-1})\quad(2\le j\le D),   \tag{15}
```
uniformly in the line and the target. For a proof scale the primal lattice by $`\operatorname{diag}(L^{2D-1},L^{-1},\ldots,L^{-1})`$. By (14) the shortest vector has length at least $`L`$. The dual of this scaled lattice has covering radius tending to zero uniformly. To see this directly, periodize a fixed smooth nonnegative bump of positive integral supported in a ball of any prescribed small radius over the dual lattice. Its Fourier series, after multiplication by the dual covolume, has constant term the integral and other coefficients the values of the Fourier transform on the nonzero scaled primal lattice, by integration over a fundamental parallelepiped. Their absolute sum tends to zero by rapid decay and packing with mutual spacing $`L`$. The periodization is everywhere positive, proving the claim. Applying it also to the translated dual and undoing the scaling gives (15).

For nonzero $`\beta\in\mathcal B`$, (14) gives $`|\beta|\gtrsim M^{1-D}`$. Hence $`|P_{\bar x}(e_1)|=O(L^{-D})`$ by (11). The function $`P_x(e_1)`$ has derivative bounded away from zero throughout (9). Consequently
```math
            x\longmapsto (n\omega/(2\pi))P_x(e_1)
```
ranges over an interval containing the central value plus and minus $`c_1 L^{2D-1}`$ there. Use this central value for $`T_0`$ in (15) and choose $`x_0`$ to realize $`z_1`$. All other coordinates of $`\beta\in\mathcal B`$ are $`O(M)`$, so their pairing with the errors in (15) is $`o(1)`$. This gives (13).

**Multiplicity.** The number $`T`$ in (11) controls both upper and lower counts. For any fixed small $`\tau>0`$ the set defined by (11) with both bounds multiplied by $`\tau`$ has cardinality at least $`c_\tau T`$. Partition the box of coefficient coordinates and the one projection in (11) into a bounded number of smaller boxes of the corresponding full side lengths at most $`\tau`$ times the original radii. In a most populated box subtract one element from all the others, including itself. This proves the count. Choose $`\tau`$ sufficiently small and $`\lambda`$ sufficiently small so that a label difference in this smaller set moves a center in (12) by at most $`w/20`$. We can also use any smaller fixed constant instead of $`1/20`$.

In particular the intervals of radius $`10w`$ about the centers with $`|[\beta]|_\infty\le2M`$ have multiplicity at most $`T`$ and union of length at most
```math
                       C\mathcal V,\qquad
                     \mathcal V=M^{2D}w/T.                         \tag{16}
```
For the upper multiplicity, subtract any one label meeting a point and use (11)–(12). For the length, each point of the union is covered at least $`c_\tau T`$ times by intervals of radius $`11w`$ about labels of size at most $`3M`$, by adding the smaller differences. The same proof applies for fixed enlargements up to radius $`30w`$. Note that $`1\le T\le C M^{2D}`$, so $`\mathcal V`$ is at worst polynomially small. All centers are within $`O(\omega M)=o(1)`$ of $`x_0`$ and hence disjoint from the other whole groups of centers after rotation by nontrivial powers of $`R`$.

### 5. The coherent mass bound

Fix nonnegative smooth cutoffs $`\chi`$ and $`A`$ supported inside $`(-1,1)`$ and $`(-1,1)^{2D}`$ respectively, identically one on the concentric cubes of radius $`1/2`$. Form packets, using local lifts at $`x_0`$ and periodic extension, by
```math
 \begin{aligned}
  p_\beta(x)&=\sigma_\beta e^{inU_\beta^{-1}(x)}
                   \chi\big((U_\beta^{-1}(x)-x_0)/w\big),\\
  G(x)&=\frac1T\sum_{\beta\in\mathcal O} A([\beta]/M)\,p_\beta(x),
             \qquad F(x)=\sum_{j=0}^{Q-1}(-1)^j G(x-2\pi j/Q).
 \end{aligned}                                                     \tag{17}
```
Then $`F\circ R=-F`$ and $`F\circ J=F`$ since $`a_0`$ is even. By multiplicity, smooth flow bounds and $`w^{-1}\le n`$ we have
```math
        \|F^{(k)}\|_\infty\le C_k n^k,\qquad
             \|\partial_x(e^{-inx}F)\|_2
          \le C(n\omega M+w^{-1})\mathcal V^{1/2}
                                   =o(n\mathcal V^{1/2}).           \tag{18}
```
In the second bound remove the carrier, using $`(U_\beta^{-1})'=1+O(\omega M)`$ on the active labels. We claim
```math
                             \|F\|_2^2\asymp\mathcal V.             \tag{19}
```
Only the lower bound needs proof.

Suppose packets at $`\beta`$ and $`\beta+\Delta`$ both contribute at $`x=U_\beta(y)`$, $`|y-x_0|\le w`$, with active cutoffs. Then $`\Delta\in\mathcal B`$. A two-flow expansion gives
```math
 \begin{aligned}
   U_{\beta+\Delta}^{-1} U_\beta(y)-y
       ={}&-\omega V_\Delta(y)\\
        &+\omega^2\left(-\Im(\beta\bar\Delta)
                    +\tfrac12 V_\Delta'(y)V_\Delta(y)\right)
                    +O((\omega M)^3).
 \end{aligned}                                                     \tag{20}
```
Indeed the mixed term is $`(V_\beta' V_\Delta-V_\Delta' V_\beta)/2`$. On multiplying (20) by $`n`$, the first term can be evaluated at $`x_0`$ within $`O(n\omega M w)=O(\lambda)`$. Since $`|V_\Delta(y)|\le C(A_0+1)L^{1-2D}`$, the self term with $`V_\Delta'`$ costs $`O((A_0+1)\lambda)`$, and the remainder is $`O(\lambda^3)`$. For the area term, by (5)
```math
        \Lambda\Im(\beta\bar\Delta)-\pi\ell(\Im(\beta\bar\Delta))
                                     =O(M^2 L^{-2})=O(\lambda^2),
```
using the products of integer coordinates in the power basis. Thus (13), (6) and (20) show that the two signed phases agree up to an angular error bounded by $`C(A_0+1)\lambda+o(1)`$. Fix $`\lambda`$ small enough throughout so this error is below $`\pi/4`$. All choices are compatible: first take $`A_0`$ large, then $`\tau`$ small, then $`\lambda`$ small, and finally $`n`$ large. The choice of $`x_0`$ is within (9) and all counting bounds were uniform there.

It follows that every cross term has nonnegative real part. For each $`|[\beta]|_\infty\le M/4`$ there are at least $`c_\tau T`$ choices of $`\Delta`$ as in the smaller difference set of §4 for which the other cutoff $`A`$ is one too and both spatial cutoffs are one in a common interval of length $`\gtrsim w`$. Use (12), the choice of $`\tau`$ and the derivative bounds on $`U_\beta^{\pm1}`$. Integrating the real cross terms gives at least a fixed multiple of $`T^{-2}M^{2D}T w`$, establishing (19).

### 6. Stability of the packet errors under the other steps

A second order of cancellation is crucial. With constants independent of $`n`$, define $`E_l=G+G\circ W_l`$. We show
```math
       \|E_l\|_\infty+n^{-1}\|E_l'\|_\infty\le C\delta,\qquad
                    \|E_l+E_l\circ W_j\|_\infty\le C\delta^2
                                                 \quad\text{for all }l,j. \tag{21}
```
The second relation works for any pair of the elementary steps. Unlike the square case, we will not have an exact symmetry giving the inverse of $`W`$.

Fix $`v=\zeta^l`$ and write $`x=U_\beta(y)`$ with $`|[\beta]|_\infty\le 2M`$. Put
```math
 \begin{aligned}
    g_{\beta,l}(y)&=U_{\beta+v}^{-1}W_l U_\beta(y)\\
            &=y+\omega^2\big(\Im(\beta\bar v)+C_l(y)\big)
                                         +E(\beta,y),\\
     E(\beta,y)&=O(\omega^3 L^2),\qquad
                   \partial_\beta E(\beta,y)=O(\omega^3 L).
 \end{aligned}                                                     \tag{22}
```
The derivative in $`\beta`$ denotes either real component derivative when the flow index varies in the plane. The bounds hold smoothly in $`y`$. To verify them, use first the ideal step $`\exp(\omega V_v)`$ in place of $`W_l`$. Regard the product as smooth in $`\omega\beta`$ and $`\omega`$ separately. Its displacement vanishes when either is zero, with mixed quadratic part $`\omega^2 (V_v'V_\beta-V_\beta'V_v)/2=\omega^2\Im(\beta\bar v)`$. The remaining terms are bounded by $`C\omega(|\omega\beta|+\omega)^2`$ and their derivatives in $`\omega\beta`$ by $`C\omega(|\omega\beta|+\omega)`$, by Taylor's formula. The correction from (4) is $`\omega^2 C_l(y)+O(\omega^2(|\omega\beta|+\omega))`$ with derivative in $`\omega\beta`$ bounded by $`C\omega^2`$. This gives (22).

Choose integers $`k_l`$ from (9), so $`|\Lambda C_l(x_0)-2\pi k_l|\lesssim\delta`$. With $`s_0=(y-x_0)/w`$, define
```math
 \begin{aligned}
    q_{\beta,l}(s_0)&=(g_{\beta,l}(y)-y)/w,\\
    \Phi_{\beta,l}(s_0)&=n(g_{\beta,l}(y)-y)
                     -\pi\ell(\Im(\beta\bar v))-2\pi k_l .
 \end{aligned}
```
On $`|s_0|\le 6`$, both quantities are $`O(\delta)`$ with all fixed $`s_0`$ derivatives. For $`q`$ use $`\omega^2 L/w=O(L^{-1})`$. For $`\Phi`$ use (5) for $`O(M)`$ terms in $`\Im(\beta\bar v)`$, (9), $`\Lambda w=O(L^{-2D-2})`$ and $`n\omega^3 L^2=O(L^{-1})`$. Furthermore, replacing $`\beta`$ by $`\beta+v'`$ with $`v'=\zeta^j`$ changes both by only $`O(\delta^2)`$ there. Indeed for $`q`$ one gains the factor $`L^{-1}`$ on the leading term by linearity, and for $`\Phi`$ the linear area error is now $`O(L^{-2})`$ by (5), while the change of the last term of (22) costs $`O(n\omega^3 L)=O(L^{-2})`$.

At the given label define the error amplitude
```math
   B_{\beta,l}(s_0)=A([\beta]/M)\chi(s_0)
         -A(([\beta]+[v])/M)e^{i\Phi_{\beta,l}(s_0)}
                      \chi(s_0+q_{\beta,l}(s_0)).                  \tag{23}
```
It is supported on $`|s_0|\le 2`$ for large $`n`$, using the formula locally and extending by zero. The estimates give
```math
        \|B_{\beta,l}\|_{C^1}\le C\delta,\qquad
          \|B_{\beta+v',l}-B_{\beta,l}\|_\infty\le C\delta^2.        \tag{24}
```
For the second estimate use also the bounded second derivatives of $`A`$, since the difference of its two translates changes by $`O(M^{-2})`$ after another fixed label shift. The amplitudes are taken to be zero for labels beyond the enlarged support; all comparisons involving a nonzero amplitude use only $`|[\beta]|_\infty\le 2M`$.

In fact $`E_l`$ is the sum, divided by $`T`$, of
```math
       \sigma_\beta e^{iny}B_{\beta,l}(s_0),\qquad y=U_\beta^{-1}(x).
```
This follows by reindexing the second sum through $`\beta\mapsto\beta+v`$ and using (6). The comparison is **termwise** and requires no separation of the centers. To check supports, $`g_{\beta,l}`$ changes the local rescaled coordinate by $`O(\delta)`$ on $`|s_0|\le6`$, and the inverse changes it comparably on $`|s_0|\le5`$. Thus all contributions of an active neighbor are included in the formula, also for the labels next to the cutoff. The first estimate in (21) follows from (24) and the multiplicity bound.

Apply the same reindexing to $`E_l\circ W_j`$. The amplitude in the sum for $`E_l+E_l\circ W_j`$ now reads
```math
    B_{\beta,l}(s_0)-e^{i\Phi_{\beta,j}(s_0)}
                            B_{\beta+v',l}(s_0+q_{\beta,j}(s_0)).
```
This is $`O(\delta^2)`$ by (24) and the first-order bounds on $`q,\Phi`$. Its support is still in the enlarged patches. Dividing by $`T`$ and summing proves (21).

Let $`P_S`$ and $`P_R`$ be the averages over the iterates of $`S`$ and $`R`$ of orders $`q_1,Q`$. We deduce
```math
       \|P_S F\|_\infty+n^{-1}\|(P_S F)'\|_\infty\le C\delta,\qquad
                       \|P_RP_S F\|_\infty\le C\delta^2 .          \tag{25}
```
On angular copy $`l`$ (the translate by $`2\pi l/Q`$ of a fixed small interval about $`x_0`$), the map $`S`$ acts by $`W_l`$ into copy $`l+a_0`$. The sign $`(-1)^l`$ in (17) stays the same since $`a_0`$ is even. In the local coordinate of each copy, $`F\circ S^m`$ therefore equals, with this sign factored out,
```math
              G\circ W_{l+(m-1)a_0}\circ\cdots\circ W_l .
```
For $`m=0`$ use $`G`$. The expression is $`(-1)^m G`$ plus $`O(\delta)`$ in the sup norm including the derivative divided by $`n`$, by (21) and bounded distortion. It is also $`(-1)^m G`$ plus a bounded linear combination of the $`E_j`$ modulo an error $`O(\delta^2)`$ in the ordinary sup norm: expand from the left using $`G\circ W_j=-G+E_j`$ and $`E_i\circ W_j=-E_i+O(\delta^2)`$. As $`m`$ is bounded, all these comparisons hold on the copies and off their supports by the same termwise patch transport. The copies can be taken with fixed margins since every $`W_l`$ is $`O(\omega)`$ from identity and the support groups shrink into their interiors.

Averaging $`m=0,\ldots,q_1-1`$ cancels the $`G`$ term. This proves the first estimate in (25), and the second relation in (21) gives
```math
               P_S F+(P_S F)\circ W=O(\delta^2)
```
on every copy, hence everywhere. Compose with $`W^{-1}`$, and use $`(P_S F)\circ W^{-1}=(P_S F)\circ J`$ by $`S=J W`$ and exact invariance. Applying $`P_R`$ now gives the second estimate of (25). Thus even without the inverse symmetry we have the second-order orbit cancellation.

### 7. Passage to the actual maximum

Define the support perturbation
```math
          f(\theta)=H(\theta)^{-1}\Re\big((I-P_S)F\big)(x_2(\theta)).
```
In the notation of [D, (28)], $`\mathcal L_i`$ is the orbit sum $`2t_i\sum_{j=0}^{q_i-1}(H f)\circ T_i^j`$ and $`\mathcal A_i`$ is the signed chord residual with principal part $`t_i(I+U_{T_i})(H f')`$, where $`U_{T_i}`$ means scalar composition. With (18), (21) and (25) we have
```math
     \mathcal L_1 f=0,\qquad
      \|\mathcal L_2 f\|_\infty\le C\delta^2,\qquad
      \|\mathcal A_i f\|_\infty\le C n\delta,\qquad
                    \|f\|_{C^k}\le C_k n^k .                      \tag{26}
```
The averages are over the primitive cyclic groups since the marks are reduced. The odd powers $`S^{p_1},R^{p_2}`$ reverse $`F`$ to first order, including derivatives divided by $`n`$, and the correction has the same first-order cost. Changing coordinates and passing the derivative through the steps in $`\mathcal A_i`$ adds $`O(n\eta+1)`$ since $`T_i'=1+O(\eta)`$. The remaining terms have order zero. This proves (26).

The support of $`f`$ and its derivatives lies in enlarged patches of total measure $`O(\mathcal V)`$ by (16), (17), (22) and the finite compositions above. Indeed the finitely many inverse steps change a label by bounded amounts and the rescaled coordinate by $`O(\delta)`$ per step. There is a smooth $`0\le P\le1`$, equal to one there, with support measure $`O(\mathcal V)`$ and $`\|P^{(k)}\|_\infty\le C_k w^{-k}`$. For instance, in phase $`x`$ take the indicator of the union of the angular translates of the radius-$`6w`$ intervals about labels of size at most $`2M`$, convolve with a smooth nonnegative unit-mass bump supported within $`w`$, and return to $`\theta`$. This construction does not sum overlapping cutoffs.

Use [D, (30)] as in [O, §7] for the actual maxima, with
```math
   h=H+\varepsilon(f-C_3\delta^2 P),\qquad
                      \varepsilon=c_3 n^{-2}.
```
Here $`C_3`$ is large fixed, then $`c_3>0`$ small. By (26) the supports have positive curvature radius and the $`C^2`$ perturbation is sufficiently small. On every reference orbit meeting the support of $`f`$ the negative platform costs at least a fixed multiple of $`C_3\varepsilon\delta^2`$, dominating the orbit variation and, for small $`c_3`$, the quadratic remainder $`O_{C_3}(\varepsilon^2 n^2\delta^2)`$. On other orbits absorb the platform's own quadratic error by $`|P'|^2\le2\|P''\|_\infty P`$, as $`w^{-1}\le n`$. Neither maximum increases, and the phase-averaged comparison costs only $`O(\varepsilon\delta^2\mathcal V)`$ by (26) and the support bound. Hence
```math
                 0\le\delta_i(h)\le C\varepsilon^2 n^{2s}\mathcal V .
```
By (18)–(19) the real part of $`F`$ has norm $`\gtrsim\mathcal V^{1/2}`$ in the band $`n/2\le |k|\le2n`$: the envelope loses negligible relative mass when cut off below $`n/3`$ in absolute frequency, after which the two carrier bands are disjoint. The correction and platform have norms $`O(\delta\mathcal V^{1/2})`$ after multiplication by $`H`$ and change to $`x`$. Thus the argument of [O, (29) and after] gives
```math
            \inf_{E\ {\rm ellipse}}\|h-h_E\|_{H^\sigma}
                         \ge c_\sigma\varepsilon n^\sigma\mathcal V^{1/2}
                                     \quad (0\le\sigma\le1).
```
Indeed the change of variables and smooth multiplication are uniformly bounded in these norms, while every ellipse support in a small fixed $`L^2`$ neighborhood of one has uniformly superpolynomial decay in the transformed band. This dominates any polynomially small scale from (16). Ellipses outside the neighborhood cannot help since $`h\to1`$ in $`C^1`$.

These estimates disprove any higher order through one, hence any higher order. Optimization can only reduce the left side, and all stated inradius bounds hold eventually. This proves the theorem. $`\square`$
