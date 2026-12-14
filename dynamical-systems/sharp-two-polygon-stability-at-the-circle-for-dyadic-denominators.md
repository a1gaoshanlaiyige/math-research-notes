# Sharp two-polygon stability at the circle for dyadic denominators
## A cyclotomic exponent, realized by actual maximal perimeters

*Research draft. Not externally refereed or formally verified. We use [Two polygon deficits characterize ellipses](two-polygon-deficits-characterize-ellipses.md) ([T]), [Odd and even Poncelet spectra](odd-and-even-poncelet-spectra.md) ([P]) and [Every distinct pair of elliptic billiard clocks expands and acts minimally](every-distinct-pair-of-elliptic-billiard-clocks-expands-and-acts-minimally.md) ([M]). No priority claim is made.*

> **导读**　两种多边形单独看都有交替振动的盲点，在圆上两种交替规律又明明互相冲突。最难分辨的形状既不在正圆上，也不在远离圆的椭圆上，而出现在椭圆变圆、波长同时变短的过渡区。
>
> 对分母为不同二次幂的两种转数，若较大的分母为 $`Q`$，测量共同控制的最佳统一阶数为 $`1-4/Q`$。比如四边形配八边形是半阶，配十六边形是四分之三阶，配三十二边形是八分之七阶。反例算的是真正的最大周长，不只是线性方程的残差。这里仍用方向宽度校准，并不声称两个周长数值足够。

### 1. Statement

For a compact plane convex body with interior let $`h`$ be the support function in normal angle $`\theta`$, $`D_B`$ its diameter, $`\langle\cdot\rangle`$ circular mean, $`P_1`$ projection onto first harmonics. For a reduced mark $`\rho=p/q\in(0,1/2)`$, $`L_\rho`$ is the maximal perimeter of a $`q`$-edge inscribed polygon with winding $`p`$, using successive lifted increments in $`[0,2\pi]`$ for a positively oriented period-$`2\pi`$ boundary parametrization. Fit an ellipse of axis ratio $`b\in(0,1]`$ and major direction $`\psi`$, using Jacobi **parameter** $`m`$ given by
```math
 \begin{gathered}
 K=K(m),\qquad b=\operatorname{dn}((1-2\rho)K\mid m),\quad
 t=\operatorname{sn}(2\rho K\mid m),\quad \gamma=mt^2,\\
 H=\sqrt{1-(1-b^2)\sin^2(\theta-\psi)},\qquad
 Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)} .
 \end{gathered}
```
The length comparison, deficit, optimized deficit and remainder are
```math
 B_\rho(h)=\frac t{2K}\int_0^{2\pi}\frac{h(\theta)}{Q_\gamma(\theta)}\,d\theta,
 \qquad
 \delta_\rho=\frac{L_\rho}q-B_\rho(h),\qquad
 \delta_\rho^*=\inf_{b,\psi}\delta_\rho,\qquad
 r=h-P_1h-\langle h\rangle H/\langle H\rangle .                     \tag{1}
```
The comparison uses only directional widths by the half-period of its weight. By [T, §§1–2] it is exact on the reference ellipse and $`\delta_\rho\ge0`$. We label the data by $`i=1,2`$. Throughout,
```math
        4\mid q_i,\quad v_2(q_1)<v_2(q_2),\qquad
        Q=q_2,\quad r_*=Q/2,\quad 2D=\varphi(r_*),\quad
        a=\frac1{2D},\qquad s=1-a,                                \tag{2}
```
where $`\varphi`$ denotes Euler's totient. The larger two-adic valuation, not necessarily the larger denominator, selects $`Q`$. Use the ordinary Fourier Sobolev spaces on the circle.

**Theorem A.** For fixed marks as in (2), any $`b_*>0`$ and all independent fits with $`b_i\ge b_*`$,
```math
      D_B(\delta_1+\delta_2)
             \ \ge\ c\big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big)       \tag{3}
```
with a uniform $`c>0`$. For bodies containing a disk of radius $`\kappa D_B`$ with fixed $`\kappa>0`$, both optimal fits are attained and (3) holds for any such choices with a constant depending only on $`\kappa`$ and the marks.

**Theorem B.** If both denominators are powers of two, then $`s=1-4/Q`$ is optimal. No higher order works even when the left side uses the **same** ellipse for both comparisons and the right side uses the distance to the entire family of ellipses, allowing translation, rotation and scaling. In the counterexamples the common ellipse tends to the unit circle and the supports have smooth positive curvature. This also gives sharpness for the optimized left side.

This addresses the outstanding case of [T, (4)–(5) and §7] for dyadic denominators. There the other parity cases were sharp already: order one when some denominator is odd or the two even denominators differ modulo four, and order zero when both are even with equal two-adic valuation. For (2) with an odd factor present we prove Theorem A but do not assert its sharpness. These results concern a constant uniform **through the circle**. Away from it [M, Theorem A] already gives a full derivative divided by one logarithm.

### 2. The reduction, including an estimate using convexity

Here and below smooth estimates for families of maps mean estimates in every fixed finite derivative norm; constants may depend on that norm and on the marks. Work with lifts. Set $`\eta_i=1-b_i^2`$. Normalize the increasing phase $`x_i`$ by
```math
      x_i(\psi_i-\pi/2)=\psi_i-\pi/2,\quad
      x_i'=\frac{\pi}{2K_i H_i Q_{\gamma_i}},\qquad
      T_i=x_i^{-1} R_{2\pi\rho_i}x_i,\quad R_u(x)=x+u .
```
This is [M, (5)] up to an additive constant. For $`\eta_i`$ small,
```math
 x_i(\theta)=\theta+\frac{\tan^2(\pi\rho_i)-1}{8}
                 \eta_i\sin 2(\theta-\psi_i)+O(\eta_i^2).            \tag{4}
```
Indeed $`\eta_i=m_i\operatorname{sn}^2((1-2\rho_i)K_i\mid m_i)`$, so $`m_i=\eta_i\sec^2(\pi\rho_i)+O(\eta_i^2)`$, $`\gamma_i=\eta_i\tan^2(\pi\rho_i)+O(\eta_i^2)`$ and $`\pi/(2K_i)=1-m_i/4+O(m_i^2)`$. The derivative formula proves (4). We will also use that the displacement through second order is a trigonometric polynomial in modes $`0,\pm2,\pm4`$ up to $`O(\eta_i^3)`$, with no constant needed for $`x_i-\theta`$ itself. This follows by expanding the two square roots in the derivative formula, whose mean is one, and using the initial value. All these expansions follow from ordinary smooth Taylor expansions uniformly in orientation, by the defining elliptic integral and its smooth inverse near parameter zero.

Let $`U_F v=v\circ F`$ denote scalar composition. Assume (3) fails. Normalize as in [T, §5] so $`\langle h\rangle=1`$, $`P_1h=0`$; then $`2\le D_B\le\pi`$, with uniformly bounded support and Lipschitz norms. Take a sequence with
```math
      d^2=\sum_i\|r_i\|_{H^s}^2>0,\qquad
      \delta_1+\delta_2=o(d^2),\qquad \eta=\max_i\eta_i\to0 .
```
The last limit is necessary after subselection by [M, (3)], since the weight $`\langle n\rangle/\log(\mathrm e+\langle n\rangle)`$ dominates $`\langle n\rangle^s`$, with $`\langle n\rangle=(1+n^2)^{1/2}`$. From [T, Theorem 2, (14)–(15)] we have
```math
 \|r_i\|_2=o(d),\qquad
 |\eta_1 e^{-2i\psi_1}-\eta_2 e^{-2i\psi_2}|=o(d),\qquad
 \|H_1-H_2\|_{C^k}+\|r_1-r_2\|_{C^k}=o(d).                        \tag{5}
```
In detail, the two normalized ellipse supports differ by $`o(d)`$ in $`L^2`$, which controls the two parameters $`\eta_i e^{-2i\psi_i}/(2-\eta_i)`$ by recovering the second harmonics of the squared support divided by its mean. The change to $`\eta_i e^{-2i\psi_i}`$ and the maximum-one normalization are Lipschitz in the needed norms, since the radial length is Lipschitz.

Let $`v=H_1 r_1'/d`$. We claim
```math
       \|v\|_{H^{-a}}\asymp1,\qquad
       \|(I+U_{T_i})v\|_2=o(1)\quad(i=1,2).                        \tag{6}
```
The first statement follows from (5), zero mean and uniform invertibility of smooth multiplication. For the second use [T, (7)–(8)], whose derivative terms for $`r_i`$ are $`t_i(I+U_{T_i})(H_i r_i')`$ and whose order-zero terms are $`O(\|r_i\|_2)`$ in $`L^2`$. The operators annihilate the normalized ellipse. The measures of integration are uniformly comparable and $`t_i`$ are bounded below. The two products $`H_i r_i'`$ differ by $`o(d)`$ in $`L^2`$ by (5) and the original Lipschitz bound. This proves (6). Here $`v\in L^2`$ along the sequence, but its $`L^2`$ norm is not assumed bounded.

Put $`g_0=\gcd(q_1,q_2)`$ and $`\alpha=2\pi/g_0`$. Let $`A_i`$ be the power of $`T_i`$ corresponding to angular step $`\alpha`$ in phase $`x_i`$. Its exponent solves $`p_i l_i\equiv q_i/g_0\bmod q_i`$, hence is odd for $`i=1`$ and even for $`i=2`$. Therefore
```math
 W_\theta=A_2^{-1}A_1=\mathrm{id}+O(\eta),\qquad
                   \|(I+U_{W_\theta})v\|_2=o(1).                   \tag{7}
```
This excludes $`\eta=0`$. We need the stronger relation
```math
                              d=O(\eta^{1+a}).                     \tag{8}
```
Without some control of this kind (5) need not ensure that the leading discrepancy between the clocks is nonzero.

Use the smoothing multiplier $`J_N(n)=\exp(-n^2/(4N^2))`$, $`N\ge1`$. For a smooth family $`W=\mathrm{id}+O(\eta)`$ one has
```math
   \|J_N (U_W-I)v\|_{H^{-a}}\le C\eta N\|v\|_{H^{-a}}.                \tag{9}
```
Indeed the adjoint test on $`H^a`$ is the difference of the smoothed test from its composition with $`W^{-1}`$ times the inverse derivative. Interpolate the inverse lift linearly with the identity and use the fundamental theorem of calculus, bounded smooth multiplication and change of variables on $`H^a`$, and $`\|J_N\|_{H^a\to H^{a+1}}\le C N`$. The composition bound follows by interpolation between $`L^2`$ and $`H^1`$. Since $`v-r_1'/d=O(\eta)`$ in $`H^{-a}`$, (7)–(9) imply
```math
       \|J_N r_1\|_{H^{1-a}}\le (o(1)+C\eta N)d .                   \tag{10}
```

Here is where the support-function condition matters. The curvature measure $`\mu=h''+h`$ is nonnegative (by the support inequality, equivalently $`h(\theta+t)+h(\theta-t)\ge2h(\theta)\cos t`$ tested against nonnegative functions). Put $`S(N)=\sum_n e^{-n^2/N^2}|\widehat\mu(n)|^2`$. For $`M\ge N`$,
```math
                      S(M)\le (M/N) S(N).                         \tag{11}
```
Indeed the multiplier kernel is a constant times $`M\sum_{k\in\mathbb Z}\exp(-M^2(x-2\pi k)^2/4)`$ by periodizing the Gaussian. Compare pointwise, then integrate against $`\mu\times\mu`$. By writing $`h=r_1+H_1/\langle H_1\rangle`$,
```math
           S(N)\le C\left(1+N^{2+2a}\|J_N r_1\|_{H^{1-a}}^2\right).
```
On each band $`M\le |n|<2M`$ above $`N\ge2`$, the squared $`H^{1-a}`$ norm of $`h`$ there is at most $`CM^{-2-2a} S(M)`$. Summing dyadically using (11), and subtracting the smooth normalized ellipse, gives
```math
           \|r_1\|_{H^{1-a}}\le
                 C\left(N^{-1-a}+\|J_Nr_1\|_{H^{1-a}}\right).
```
The left side is comparable to $`d`$ by (5). Take $`N=c_0/\eta`$ with $`c_0`$ sufficiently small fixed in (10), and absorb. This proves (8).

### 3. A dyadic target for circle words

Pass to phase $`x=x_2`$. Smooth changes near the identity preserve all the norms used in (6) up to fixed factors. Write $`u=v\circ x_2^{-1}`$, $`R=R_{2\pi/Q}`$, $`W=x_2 W_\theta x_2^{-1}`$. Then
```math
 \begin{gathered}
      \|u\|_{H^{-a}}\asymp1,\qquad
      E_R=(I+U_R)u,\quad E_W=(I+U_W)u,\qquad
      \|E_R\|_2+\|E_W\|_2=o(1),\\
      W(x)=x+\eta V(x)+\eta^2 Z(x)+O(\eta^3),\qquad
      V(x)=\Re(c e^{2ix}),\qquad 0<c_*\le |c|\le C_* ,              \tag{12}
 \end{gathered}
```
where $`Z`$ is bounded in the span of modes $`0,\pm2,\pm4`$. Indeed $`R`$ is an odd power of the second step. With $`\phi=x_1 x_2^{-1}`$ we have $`W=R_{-\alpha}\phi^{-1}R_\alpha\phi`$. Thus $`\eta V`$ is the difference of the linear displacements in (4) for clocks one and two, minus its translate by $`\alpha`$. By (5), (8) the two complex anisotropies agree to $`o(\eta)`$, yet the two coefficients in (4) differ since the marks are distinct. Also $`e^{2i\alpha}\ne1`$. This proves the bounds. Use the actual, varying linear part in (12), not just its limit; the quadratic assertion follows by Taylor expansion of (4) and its inverse through second order.

All word lengths in this section count $`W,R`$ and their inverses. The sign of a specified spelling is $`(-1)^{\text{length}}`$. We shall use only spellings for which every partial composition, including any contiguous subword, and its inverse have derivatives of all positive orders uniformly bounded. This holds whenever the number of $`W^{\pm1}`$ letters is $`O(1/\eta)`$, by (12), the chain rule and induction on the derivative order (the first derivative is bounded by $`(1+C\eta)^{O(1/\eta)}`$ and all new higher-derivative terms have an $`O(\eta)`$ factor).

**Very high frequencies.** After subselection let $`V`$ tend to $`V_0\ne0`$. Let $`W_\perp=R^{-Q/8} W R^{Q/8}`$. The leading fields of $`W`$ and $`W_\perp`$ limit to $`V_0(x)`$ and $`V_0(x+\pi/4)`$, interpreted as vector fields. For each take positive odd powers nearest to $`1/\eta`$ and $`\sqrt2/\eta`$. The four resulting maps converge smoothly to the two corresponding pairs of time maps, by Euler approximation and its differentiated equations. Their limiting group is minimal and expanding: its closure contains both flows at every real time by incommensurability. At any point at least one field is nonzero, so each orbit closure is open as well as closed. At any point at least one field has nonzero derivative, so some small signed time expands strictly there and so does a group element. By the neighborhood estimate of [M, Theorem C] with all signs negative, and telescoping our words,
```math
 \left\|\frac{u}{\log(\mathrm e+\langle D_x\rangle)}\right\|_2
                 \le C\eta^{-1}\big(\|E_W\|_2+\|E_R\|_2\big).         \tag{13}
```
Here the left multiplier uses $`\langle n\rangle`$ in frequency. Thus the portion of $`u`$ at $`|n|\ge\eta^{-(2D+1)}`$ is $`o(1)`$ in $`H^{-a}`$.

For dyadic $`N`$ below that cutoff put
```math
          t_N=N^{-1/2},\qquad R_N=N^a=t_N^{-1/D}.
```
We need the following construction, proved in §§4–5.

**Word lemma.** Fix any sufficiently small $`\epsilon>0`$. For $`N\to\infty`$, $`\eta\to0`$, $`N\le\eta^{-(2D+1)}`$, one can choose a word $`F`$ of length at most $`C_\epsilon R_N`$, with $`O(1/\eta)`$ occurrences of $`W^{\pm1}`$, satisfying either
```math
 \begin{array}{lll}
     \text{sign }-1: &\|F-\mathrm{id}\|_\infty \le \epsilon/N,\quad\text{or}\\
     \text{sign }+1: &\|F-R_\Delta\|_\infty \le \epsilon|\Delta|,
                  & c_\epsilon/N\le|\Delta|\le 1/N .
 \end{array}                                                       \tag{14}
```
Here and below one may choose compatible lifts near the identity. In fact the words needed in (14) have derivatives and inverse derivatives tending to one for the **whole word**, uniformly, regardless of the small prescribed tolerance.

**Why this suffices.** Let $`P_N`$ denote projection to $`N\le|n|<2N`$ and $`\widetilde P_N`$ the enlargement to $`N/C_0\le|n|\le C_0N`$, where $`C_0`$ is large enough for the fixed partial-word derivative bounds. For any such subword $`Y`$,
```math
         \|P_N U_Y(I-\widetilde P_N)z\|_2
                          \le C_K N^{-K}\|z\|_{H^{-a}}              \tag{15}
```
for every fixed $`K`$. Indeed the Fourier entry at output $`n`$ and input $`m`$ has phase $`mY(x)-nx`$, derivative bounded away from zero by $`c(|m|+|n|)`$ there. Repeated integration by parts and summation give (15). The same applies to rotations. Consequently for sign $`\sigma`$,
```math
       \|P_N(U_Fu-\sigma u)\|_2\le C_\epsilon R_N
          \sum_{Y=R,W}\left(\|\widetilde P_N E_Y\|_2+
                                       C_{K,\epsilon}N^{-K}\|E_Y\|_2\right).
                                                                    \tag{16}
```
This is telescoping, including $`U_{Y^{-1}}u+u=U_{Y^{-1}}E_Y`$.

For the translation comparison with $`F`$, the relevant multiplier is $`e^{in\Delta}-\sigma`$, taking $`\Delta=0`$ for negative sign. On the band its modulus is at least an absolute constant times $`b_N`$, where $`b_N=1`$ for negative sign and $`b_N=N|\Delta|`$ otherwise. The error of replacing $`U_F`$ by $`U_{R_\Delta}`$ on the band-enlarged input is bounded in $`L^2`$ by
```math
             C\epsilon\, b_N\,\|\widehat P_N u\|_2
                  +C_{K,\epsilon}N^{-K}\|u\|_{H^{-a}},              \tag{17}
```
after projecting the output, where $`\widehat P_N`$ uses just $`[N/4,4N]`$ in absolute frequency. Indeed for this **fixed** enlargement integrate the derivative on the linear interpolation between the two maps; the input derivative costs at most $`4N`$, and the changes of variables are uniformly bounded by the last assertion of the lemma. Outside this enlargement use (15) for the whole word with the smaller cutoff, possible since its derivative tends to one.

Combine (16), (17), divide by $`b_N R_N`$, square and sum over the bands $`N\ge N_0`$ up to the cutoff. The sum coming from (16) tends to zero for fixed $`\epsilon`$ by bounded overlap and (12), since $`b_N`$ is bounded below at fixed $`\epsilon`$. The first term of (17) costs at most $`C\epsilon^2\|u\|_{H^{-a}}^2`$ in the squared sum, with absolute enlargement independent of $`\epsilon`$. The other error is $`O_\epsilon(N_0^{-2})`$ taking $`K`$ large. At every fixed frequency $`u`$ tends to zero by (12), using $`W\to\mathrm{id}`$ on smooth adjoint tests. With (13), letting $`N_0\to\infty`$ and then $`\epsilon\to0`$ contradicts (12). Thus (3) follows from the lemma. The assertion about optimized fits is then [T, §6], which bounds all maximizing comparisons away from zero axis ratio for the stated inradius condition.

### 4. The cyclotomic estimate and the smallest scales of motion

Set $`\zeta=\exp(2\pi i/r_*)`$. The algebraic input is elementary: $`\mathbb Z[\zeta]`$, in the list of complex embeddings with one from each conjugate pair, is a lattice in $`\mathbb C^D`$. The first embedding is the given one. We use the power basis up to exponent $`2D-1`$, by irreducibility of the cyclotomic polynomial (see e.g. [Conrad, Cyclotomic extensions](https://kconrad.math.uconn.edu/blurbs/galoistheory/cyclotomic.pdf)). The embedding matrix extended by conjugates is Vandermonde. The product of the $`D`$ absolute values of a nonzero lattice vector is at least one, by its nonzero integral norm.

Hence every positive scaling in each complex coordinate with product of scales one gives a lattice of fixed covolume and shortest length at least one. Its covering radius is uniformly bounded: on the flat quotient torus, balls of radius $`1/4`$ are Euclidean, and disjoint such balls spaced a unit apart on a minimizing geodesic bound its length in terms of volume. The covering assertion also holds for any prescribed coset modulo twice the lattice by scaling and translating. We use these consequences, with all implied constants independent of $`L_0\ge1`$:

* There exist integers $`b_j`$, $`0\le j<2D`$, of size $`O(L_0)`$ with odd total sum and
```math
                    \left|\sum b_j\zeta^j\right|
                                      \le C L_0^{1-D}.             \tag{18}
```
  Apply scales $`L_0^{D-1},L_0^{-1},\ldots,L_0^{-1}`$ to the coset of one and approximate zero. The coefficient bound follows by the fixed inverse embedding matrix.
* If $`D\ge2`$, arbitrary complex numbers of size at most $`C_1 L_0^{1-D}`$ can be approximated by $`\sum b_j\zeta^j`$ to within $`\kappa_0 L_0^{1-D}`$ for any fixed $`\kappa_0>0`$ and coefficients $`O_{C_1,\kappa_0}(L_0)`$. Increase $`L_0`$ in the same scaling by a sufficiently large constant and approximate the scaled target in the first coordinate and zero in the rest.

To prove (14) abbreviate $`t=t_N`$, $`R_0=R_N`$. For $`\eta\le c_0 t/R_0`$ use (18) with $`L_0=R_0`$ and multiply the powers $`b_j`$ of $`R^{-j} W R^j`$. This has negative sign. Its displacement is bounded by
```math
           C\left(\eta R_0^{1-D}+\eta^2 R_0^2\right)
                                      \le C(c_0+c_0^2)t^2,         \tag{19}
```
by expanding each step to first order and using $`R_0^D=t^{-1}`$. Choose $`c_0`$ sufficiently small. Partial compositions involve $`O(R_0)`$ nonrotation letters with $`\eta R_0\to0`$.

We record a basic test for producing the positive sign. Suppose a word $`G`$ has length $`O_\epsilon(R_0)`$ and
```math
          G(x)=x+A\cos(2x+\nu)+E(x),\quad
          c_\epsilon t\le A\le t/4,\qquad
          \|E\|_{C^3}\le\epsilon' A ,                             \tag{20}
```
where $`\epsilon'`$ can be made sufficiently small. The word commutator of $`G`$ and $`R^{-Q/8} G R^{Q/8}`$ gives a translation by $`\pm2A^2`$ up to $`O(\epsilon' A^2+A^3)`$ in $`C^1`$. Indeed the degree-two fields shifted by $`\pi/4`$ are in quadrature and their bracket is constant. The commutator expansion for small displacements $`X,Y`$ is the bracket up to $`O(\|X\|\|Y\|(\|X\|+\|Y\|))`$ in any fixed derivative norm using sufficiently many extra derivatives. This follows by Taylor expansion with a scalar on each displacement: all terms vanish when either scalar is zero, and the mixed derivative is the bracket up to sign. Thus (20) suffices for (14) provided the letter count is as required.

For $`c_0t/R_0\le\eta\le c_1 t`$, take a power of $`W`$ with exponent the nearest integer to $`t/(8\eta |c|)`$, using (12). For small fixed $`c_1>0`$ the amplitude is between $`t/16`$ and $`t/4`$, and the smooth error $`O(t^2)`$ suffices. The exponent is $`O(R_0)`$ and $`\eta`$ times the exponent tends to zero.

### 5. Larger motions and the proof of the word lemma

It remains to treat $`\eta\ge c_1t`$. We have $`t\ge\eta^{D+1/2}`$ by the cutoff. All estimates below are for large $`N`$ and small $`\eta`$. Products, powers and flow expansions are estimated on real lifts. We give some details to keep track of the Taylor cost of using many letters.

**Cases $`D=1,2`$.** Here $`R_0\ge t^{-1/2}`$. For $`l=2`$ or $`3`$ take $`2l`$ nested commutator letters at the level of blocks: start with $`W^k`$ and its quadrature conjugate, then bracket on the left repeatedly with $`W^k`$ up to total degree $`2l`$. An inverse choice changes at most the sign of the leading term. By (12) and the mixed expansion after (20), the result is
```math
       x\longmapsto x\ \pm C_l(k\eta)^{2l}
                          +O((k\eta)^{2l+1}),                     \tag{21}
```
in $`C^1`$, with $`C_l`$ bounded above and away from zero. Indeed $`W^k=\mathrm{id}+k\eta V+O((k\eta)^2)`$ smoothly for $`k\eta`$ small, by addition along the trajectory and the differentiated equations. The first bracket is a nonzero constant, and twice bracketing a constant with $`V`$ gives another nonzero constant proportional to $`|c|^2`$.

Use $`l=2`$ if $`t\ge C_2'\eta^2`$ for a large fixed $`C_2'`$, and $`l=3`$ otherwise. In the latter case $`t/\eta^3\to\infty`$. Choose an integer $`k`$ nearest to $`c'_l t^{1/l}/\eta`$ with $`c'_l`$ a sufficiently small positive constant. By the case conditions choose $`C_2'`$ large enough to keep rounding within a factor of two. Thus the leading absolute shift is between a fixed positive multiple of $`t^2`$ and $`t^2`$, and the error is relatively $`o(1)`$. For $`l=2`$, $`t^{1/2}/\eta=O(t^{-1/2})`$. For $`l=3`$, $`t^{1/3}/\eta=O(t^{-1/6})`$ because $`t<C_2'\eta^2`$. The length is $`O(R_0)`$ and the count times $`\eta`$ tends to zero.

**Remaining case $`D\ge4`$.** There is no case $`D=3`$: $`4\mid r_*`$ and $`\varphi(r_*)`$ is divisible by four unless $`r_*=4`$. We first construct for each required fixed odd $`j\ge1`$ a word of bounded length
```math
       B_j=\exp(\eta^j V_j)+O(\eta^{j+2}),\qquad
       V_j(x)=\Re(c_j e^{2ix}),\qquad |c_j|\asymp1.                 \tag{22}
```
Here $`\exp(X)`$ denotes the time-one map of a field. The constants may depend on $`j`$, and $`c_j`$ may depend on the table. The extra order in (22), not just order $`j+1`$, will be useful.

Let $`\mathcal H`$ be conjugation by the shift of $`\pi/2`$ (translation of the argument by $`\pi/2`$). Put $`B_1=W(\mathcal H W)^{-1}`$. The flow expansion represents $`W`$ as
```math
       \exp\!\left(\eta V+\eta^2\big(Z-\tfrac12 V'V\big)\right)
                          +O(\eta^3).
```
The two leading fields of $`W`$ and $`(\mathcal H W)^{-1}`$ agree since $`\mathcal H V=-V`$. Their second-order flow coefficients add by the Taylor formula for composing flows with proportional first-order fields. The sum is $`(I-\mathcal H)(Z-V'V/2)`$, a pure second harmonic because all even multiples of that harmonic, and the constant, cancel. This gives (22) for $`j=1`$.

For odd $`j\ge3`$, form the degree-$`j`$ nested commutator of $`B_1`$ with its quadrature conjugate as in (21). Replacing each by its flow in (22) changes the answer by $`O(\eta^{j+2})`$, since the nested commutator vanishes to first order **in each input separately** after subtracting the identity. More explicitly, treating the $`j`$ slots independently, the displacement vanishes when any slot is the identity. Interpolation in each slot, integration of mixed derivatives and smooth chain and inverse rules bound the change in one slot by its error times the sizes of the other $`j-1`$ displacements, using fixed extra differentiability.

The pure flows in this product are projective on the angle coordinate $`\tan x`$: the fields $`1,\cos 2x,\sin 2x`$ span the infinitesimal action of $`\mathrm{SL}_2(\mathbb R)`$, as follows by differentiating the angle of a matrix applied to $`(\cos x,\sin x)`$. Thus their near-identity product is the exponential of a field in this same span, by the matrix logarithm near the identity. Its leading field of order $`\eta^j`$ is a nonzero second harmonic with amplitude comparable to $`\eta^j`$, by the iterated bracket calculation. These statements apply with the coefficients in (22) held fixed at their current bounded values, so no differentiability in $`\eta`$ of those coefficients is needed. Composing the actual product with the inverse of its $`\mathcal H`$ conjugate removes the constant field and doubles the second harmonic up to $`O(\eta^{2j}+\eta^{j+2})`$, proving (22).

We will use the following integer splitting observation. Suppose $`\exp(h V_l^*)`$ approximate a fixed finite list of available words to error $`O(\delta)`$ smoothly, with the fields uniformly smooth and bounded. Given integers $`b_l`$ of total absolute size at most $`C L_0`$, where $`L_0h=o(1)`$, one can form a product with $`O(L_0)`$ blocks realizing
```math
        \exp\!\left(C_8 h\sum b_l V_l^*\right)
                       + O(L_0\delta+(L_0h)^8)                    \tag{23}
```
for an absolute positive integer $`C_8`$. Here we assume $`\delta=O(h)`$, as in (22). To verify it, first take ideal flows, and start with $`P_1(h)=\prod_l\exp(b_l h V_l^*)`$. If $`P_k`$ agrees with the desired flow of coefficient $`C_k`$ through degree $`k`$, put
```math
       P_{k+1}(h)=P_k(h)^{2^{k+1}} P_k(2h)^{-1},\qquad
             C_{k+1}=(2^{k+1}-2)C_k,\quad C_1=1 .
```
The degree-$`k+1`$ error cancels: its coefficients in the two factors are $`2^{k+1}`$ and $`-2^{k+1}`$ times the same term, and interactions with a displacement add at least one degree. Taylor remainders are uniform in the variable $`L_0h`$ since $`b_l/L_0`$ are bounded and there are only finitely many ideal powers at each fixed level. Running to level eight suffices. Every scaled ideal block can be written using integer powers at the original step size. Replacing its letters one at a time costs $`O(L_0\delta)`$ by uniform derivative bounds on partial products, as $`L_0h=o(1)`$. This proves (23).

Choose the largest positive odd $`j`$ with $`\eta^j\ge t`$, if any. If there is none, we have $`c_1t\le\eta<t`$; handle this by the comparable-scale rule below with index one. Otherwise
```math
        \eta^{j+2}<t\le\eta^j,\qquad j\le D+1/2,\qquad
        L_0=(\eta^j/t)^{1/(D-1)}\le R_0 .                         \tag{24}
```
Indeed $`jD\ge j+2`$, so $`t\ge\eta^{jD}`$. Only finitely many indices occur.

* If $`L_0^D\eta^2\le c_2`$ for a sufficiently small fixed $`c_2>0`$, use (23) on the conjugates $`R^{-l}B_jR^l`$ with $`h=\eta^j`$, $`\delta=\eta^{j+2}`$. By the second lattice assertion in §4 choose $`b_l`$ so that $`C_8 c_j \eta^j\sum b_l\zeta^l`$ has magnitude between $`t/16`$ and $`t/4`$, for example by targeting $`t/8`$ with sufficiently small fixed relative tolerance. They cost $`O(L_0)`$ as $`t/\eta^j=L_0^{1-D}`$. The first error of (23) divided by $`t`$ is $`O(L_0^D\eta^2)`$. The second divided by $`t`$ tends to zero: $`L_0\le C\eta^{-2/D}`$, $`t>\eta^{j+2}`$ and $`8(j-2/D)>j+2`$. The flow of amplitude $`O(t)`$ differs from identity plus its field by $`O(t^2)`$. This proves (20) by choosing $`c_2`$ small, and $`L_0\eta\to0`$.

* If $`L_0^D\eta^2>c_2`$, use index $`j+2`$. Then
```math
       1<t/\eta^{j+2}\le C\eta^{-2/D}\le C'R_0 ,
```
  since $`t=\eta^j/L_0^{D-1}\le C\eta^{j+2-2/D}\le C\eta^2`$. Use the following comparable-scale rule.

**Comparable-scale rule.** For an available index $`k`$ in (22), with $`1\le t/\eta^k\le C\min(R_0,\eta^{-2/D})`$, a power of $`B_k`$ gives (20) if the ratio is sufficiently large (round the exponent targeting amplitude $`t/8`$). The error relative to $`t`$ is $`O(\eta^2+t)`$ by (22). If the ratio is bounded, a fixed bounded number of conjugates with signed powers suffices by the second lattice assertion with $`L_0=1`$: target the coefficient $`t/(8c_k\eta^k)`$ to fixed small absolute tolerance. First-order addition has error $`O(\eta^{k+2}+\eta^{2k})=o(t)`$. This rule also covers the case $`c_1t\le\eta<t`$. Again the number of letters times $`\eta`$ tends to zero. Thus (20) and hence (14) hold in every case, proving the word lemma and Theorem A. $`\square`$

### 6. Packet centers and two first variations

We now prove Theorem B. Take $`q_1,Q`$ powers of two, $`4\le q_1<Q`$. In particular $`Q=8D`$, $`r_*=4D`$. Use a **common**, unrotated ellipse with $`1-b^2=\eta`$ to be chosen. Work in the second phase $`x=x_2`$, and put
```math
          \alpha=2\pi/q_1,\qquad
          R(x)=x+2\pi/Q,\qquad
          S=x_2 A_1 x_2^{-1},\qquad A_1=x_1^{-1}R_\alpha x_1 .
```
The actual steps in this coordinate are $`S^{p_1},R^{p_2}`$. By (4)
```math
                 S(x)=x+\alpha+\eta V(x)+O(\eta^2),\qquad
                       V(x)=\Re(c e^{2ix}),\quad c\ne0             \tag{25}
```
with a fixed coefficient $`c`$. Take positive integers $`n\to\infty`$ congruent to $`Q/2\bmod Q`$. Set
```math
          R_0=n^{1/(2D)},\quad \delta=R_0^{-1},\quad
          \lambda=n^{-1/2}.
```
Here $`\delta`$ without a subscript is the phase error scale, not a length deficit.

There exist a center $`x_0`$ and a positive $`\eta\asymp R_0^{D-1}/n=\lambda\delta`$ such that, at the $`Q`$ centers $`x_j=x_0+2\pi j/Q`$,
```math
                 n\eta V(x_j)=\pi b_j+O(\delta),\qquad
                              b_j\text{ odd integers}.             \tag{26}
```
To see this, use the lattice of §4 with scales $`R_0^{1-D}, R_0,\ldots,R_0`$ and the coset with **all** coefficients odd in the power basis. Approximate a target of sufficiently large fixed magnitude in the first scaled coordinate and zero in the others. Thus $`B(X)=\sum_{j=0}^{2D-1} b_j X^j`$ has
```math
              |B(\zeta)|\asymp R_0^{D-1},\qquad
              |B(\zeta^l)|=O(R_0^{-1})
                      \quad(l\text{ odd},\ l\not\equiv\pm1\bmod 4D).
```
Here $`\zeta=e^{2\pi i/(4D)}`$. All odd residues occur because $`4D`$ is a power of two. Inversion of this finite Fourier matrix gives
```math
               b_j=D^{-1}\Re(B(\zeta)\zeta^{-j})+O(\delta).
```
Indeed the $`2D`$ rows indexed by odd residues are orthogonal of squared norm $`2D`$. Extend the coefficients by $`b_{j+2D}=-b_j`$. Since $`e^{2ix_j}=e^{2ix_0}\zeta^j`$, choosing $`n\eta c e^{2ix_0}=\pi\overline{B(\zeta)}/D`$ proves (26), also when $`D=1`$.

Choose a real nonzero smooth cutoff $`\chi`$ supported in $`(-1,1)`$, and take the sum of translates at the centers (with periodic continuation):
```math
        F(x)=e^{inx}\sum_{j=0}^{Q-1}\chi((x-x_j)/\lambda),\qquad
        P_S=\frac1{q_1}\sum_{l=0}^{q_1-1}U_{S^l},\qquad
        P_R=\frac1Q\sum_{l=0}^{Q-1}U_{R^l}.
```
Thus $`F\circ R=-F`$ exactly. We claim, with sup norms,
```math
 \begin{gathered}
   F\circ S+F=e^{inx}A(x),\qquad
   \|\partial_x^k A\|_\infty\le C_k\delta\lambda^{-k},\\
   P_S F=e^{inx}B_0(x),\qquad
   \|\partial_x^k B_0\|_\infty\le C_k\delta\lambda^{-k},\qquad
                  \|P_R P_S F\|_\infty=O(\delta^2).                \tag{27}
 \end{gathered}
```
All supports here and below lie within a fixed multiple of $`\lambda`$ of the centers unless otherwise stated.

For the first identity, use $`n\alpha\in2\pi\mathbb Z`$, since $`q_1\mid Q/2`$. In the variable $`(x-x_j)/\lambda`$ on bounded packet ranges, $`S-x-\alpha=O(\eta)`$, so the cutoff shift is $`O(\eta/\lambda)=O(\delta)`$ with all scaled derivatives. By (25)–(26),
```math
               e^{in(S-x-\alpha)}=-1+O(\delta)
```
there in all scaled derivative norms, because $`n\eta\lambda=O(\delta)`$ and $`n\eta^2=O(\delta^2)`$. Outside enlarged packets both cutoffs vanish. The operator $`P_S`$ preserves the same scaled bounds after factoring out the carrier: the finitely many steps of (25) move the scaled variable a bounded amount with bounded derivatives and the phase factors have bounded scaled derivatives. Apply $`P_S`$ to the first identity and divide by two to get the second.

For the last estimate it is essential that $`P_SF`$ is **exactly invariant** under $`S`$. Composing $`e^{inx}B_0`$ with $`S`$ and comparing with the shift by $`\alpha`$, the additional phase is $`-1+O(\delta)`$ on the enlarged packets and the envelope change is $`O(\delta\eta/\lambda)=O(\delta^2)`$. Hence
```math
               (I+U_{R_\alpha})P_S F=O(\delta^2).
```
Since $`R_\alpha`$ is a power of $`R`$, applying $`P_R`$ proves (27). Merely making both orbit sums $`O(\delta)`$ would not suffice for the actual maximum.

Define the real perturbation
```math
          f(\theta)=H(\theta)^{-1}\Re\big((I-P_S)F\big)(x_2(\theta)).
```
For a function $`z`$ on the normal circle write
```math
 \mathcal L_i z=2t_i\sum_{j=0}^{q_i-1}(Hz)\circ T_i^j,\quad
 \mathcal A_i z=t_i(I+U_{T_i})(Hz')+
             \sqrt{1-b^2t_i^2}\,(I-U_{T_i})(Q_{\gamma_i}z).        \tag{28}
```
These are the orbit variation and the signed chord residual of [P, (3), §6], with normal-angle derivatives. Uniform orbit averaging in the corresponding phase gives $`\langle\mathcal L_i z\rangle_{x_i}=q_i B_{\rho_i}(z)`$ by (1) and the phase derivative formula. We have
```math
 \begin{gathered}
     \mathcal L_1 f=0,\qquad
     \|\mathcal L_2 f\|_\infty\le C\delta^2,\qquad
     \|\mathcal A_i f\|_\infty\le C n\delta,\qquad
     \|f\|_{C^k}\le C_k n^k .                                    \tag{29}
 \end{gathered}
```
The first two facts follow from (27) and orbit averaging. For the derivative estimate, $`F`$ changes sign up to $`O(\delta)`$ with derivative error $`O(n\delta)`$ under any fixed odd power of $`S`$ by (27), and exactly under odd powers of $`R`$. The subtraction has derivative $`O(n\delta)`$. Passing to the real part and the normal angle preserves the orbit-sum estimates for $`Hz`$. Differentiating the approximate two-term cancellation for $`Hf`$ costs an extra $`O(n\eta+1)`$ in the principal part of (28), since $`T_i'=1+O(\eta)`$ and $`H`$ is uniformly smooth. This proves (29).

### 7. From the packets to actual maxima

We spell out the uniform finite-perturbation estimate needed here. For either fixed mark near a circle and any smooth perturbation $`z`$ with $`H+z`$ a positively curved support and $`\|z\|_{C^2}`$ sufficiently small,
```math
 L_{\rho_i}(H+z)-L_{\rho_i}(H)
 \ \le\ \max_\theta\left\{\mathcal L_i z(\theta)
                  +C\sum_{j=0}^{q_i-1}
                            |(\mathcal A_i z)(T_i^j\theta)|^2\right\}.
                                                                    \tag{30}
```
This is the argument of [P, Lemma 3] before dividing by amplitude. For clarity, for unit edge directions $`w_j`$ with angular lifts near the reference family put $`\theta_j=\arg(w_{j-1}-w_j)`$ and $`\mathcal P_z(w)=\sum_j |w_{j-1}-w_j|z(\theta_j)`$. Maximizing polygons have interior increments and directions uniformly near the reference family for all sufficiently small deviations from a circle: otherwise compactness yields a nonregular maximizer at the circle, contrary to strict concavity of $`2\sin(\Delta/2)`$ on $`[0,2\pi]`$. Stationarity of the vertices and the signs there give $`L_{\rho_i}(H+z)=\mathcal P_{H+z}(w)`$ at such a maximum. Let $`w^0`$ be the reference orbit tuple starting at $`\theta_0`$; these reference directions are stationary for $`\mathcal P_H`$ by the true reference chords. At the circle $`\mathcal P_1`$ is a sum of $`2\sin(\Delta/2)`$ for the successive direction increments. Its Hessian at a regular tuple is strictly negative away from the common rotation kernel. Holding $`\theta_0`$ fixed removes that kernel, since locally $`\theta_0`$ is the average of the two neighboring direction angles plus a fixed constant. The restricted Hessian stays uniformly negative by continuity for the nearby reference ellipses and nearby direction tuples, and the $`O(\|z\|_{C^2})`$ Hessian perturbation is absorbed. Now $`\mathcal P_z(w^0)=\mathcal L_i z(\theta_0)`$, and the angular gradient at $`w^0`$ has components the signed perpendicular chord residuals (28) by differentiation of the homogeneous extension of $`z`$. Taylor's formula and completing the square prove (30).

Let $`U`$ be the union of the supports of $`f`$ and its first two derivatives. Choose a smooth $`0\le P\le1`$ equal to one on $`U`$ and supported on enlarged packets in the second phase, with derivatives $`O_k(\lambda^{-k})`$. Put
```math
                z=\varepsilon(f-M\delta^2P),\qquad
                \varepsilon=c_3 n^{-2},\qquad h=H+z .              \tag{31}
```
Here $`M`$ is a sufficiently large fixed constant and then $`c_3>0`$ sufficiently small. These supports have positive curvature radius and obey the smallness condition in (30), by (29). For an orbit hitting $`U`$, the first term of (30) is at most $`-\varepsilon\delta^2`$ by (29) and strict uniform positivity of $`2t_i H`$; the sum of squares costs at most $`C_M\varepsilon^2 n^2\delta^2`$, which is absorbed by choosing $`c_3`$ small. On orbits missing $`U`$ the first term is nonpositive, but the directions of the cutoff alone must also be accounted for. Since $`P\ge0`$ one has $`|P'|^2\le 2\|P''\|_\infty P`$ by Taylor's inequality. Thus on these orbits
```math
       \sum_j|(\mathcal A_i z)(T_i^j\theta)|^2
         \le C M^2\varepsilon^2\delta^4\lambda^{-2}
                                     \sum_j P(T_i^j\theta),
```
which is absorbed by the cutoff's own negative first term. Hence neither maximum increases. On the other hand the orbit averages of (29) cost only $`O(\delta^2\lambda)`$ since the affected initial points have measure $`O(\lambda)`$, and the cutoff costs the same. By (1),
```math
         0\le\delta_i(h)\le C\varepsilon\delta^2\lambda
                       \le C'\varepsilon^2 n^{2-1/D}\lambda .      \tag{32}
```

For every fixed $`0\le\sigma\le1`$ the distance from $`h`$ to the whole ellipse family satisfies
```math
            \inf_{E\ {\rm ellipse}}\|h-h_E\|_{H^\sigma}
                             \ge c_\sigma \varepsilon n^\sigma
                                                     \lambda^{1/2}. \tag{33}
```
Indeed pull everything back to $`x=x_2`$, multiplying also by $`H`$. This is uniformly bounded on $`H^\sigma`$ by the chain and product rules and interpolation. At frequencies $`n/2\le|k|\le2n`$, $`\Re F`$ has $`L^2`$ norm comparable to $`\lambda^{1/2}`$: for the cutoff sum its $`L^2`$ norm has that order and its $`l`$th derivative has norm $`O_l(\lambda^{1/2-l})`$, so frequencies beyond $`n/2`$ of the envelope have negligible relative norm by $`n\lambda\to\infty`$. The two shifted carrier bands are disjoint upon using, say, the cutoff $`n/3`$ for the envelope. The correction from $`P_S`$ and the negative platform has $`L^2`$ norm $`O(\delta\lambda^{1/2})`$ by (27). All transformed ellipse supports in a fixed small $`L^2`$ neighborhood of the unit circle have uniformly superpolynomial decay in this band: their centers and semiaxes are bounded and the minor axis stays bounded below, as follows by compactness after extracting the center from first harmonics and bounding the larger semiaxis by the width mean. The transformations are uniformly smooth as well. This proves (33) in that neighborhood. For the sharpness assertion it suffices to use $`\sigma\in(s,1]`$, when the right side tends to zero, so ellipses outside the neighborhood cannot help.

Together (32)–(33) disprove (3) with any higher order up to one, and therefore any higher order by monotonicity of the norms. Since both optimized deficits can only decrease, the optimized assertion follows. $`\square`$
