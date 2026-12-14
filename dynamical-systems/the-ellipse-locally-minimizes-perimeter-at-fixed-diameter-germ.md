# The ellipse locally minimizes perimeter at fixed diameter germ
## One additional length suffices with an arbitrarily sparse sequence of stars

*Research draft. Candidate proof, conditional on the manuscript inputs listed in §1. Not externally reviewed or formally verified. No priority claim.*

> **导读**　一张桌子有多接近椭圆，可以用它们的支撑函数和一阶导数一起量。我们提出这样一个局部不等式：把最长直径的长度和这条两周期轨道的形式辛正规形固定后，任何非圆椭圆都是边界周长的严格极小点。偏离椭圆要付出至少二次的周长代价。桌子本身不必有对称性。
>
> 对辨认问题，这意味着：任选无穷多个奇数边数，读取各自绕得最紧的内接星形的最大周长。若这些数与椭圆相符，再加一条「桌边总长不超过椭圆」就够了。也能把桌边总长换成**任意一个**边数足够大的普通内接多边形的最大周长。这里的局部范围要求候选桌的支撑函数差在事先给定的任意正宽度复条带上有统一上界。
>
> 最容易出错的一步是周长的符号。对长轴反射变号而对径不变的扰动，逐个复圆环看都可能出现负贡献。先除掉真正的旋转零模，再用对偶流函数求移动区间的导数，能把周长所需的加权总损失严格压到正项以下。这一步不需要把偏心率限制在零附近。

### 1. Statement and scope

Let E be **any** ellipse with semiaxes $`1,b`$, where $`0<b<1`$. Write
```math
 h_0(x)=\sqrt{\cos^2x+b^2\sin^2x},\qquad e=\sqrt{1-b^2},\qquad
 n_x=(\cos x,\sin x).
```
Work with a convex table of support h. After a Euclidean placement suppose $`h-h_0`$ is holomorphic and bounded by M on $`|\Im x|<R`$ and small enough in real supremum norm. Here $`R>0`$ and $`M<\infty`$ are arbitrary and fixed. The threshold can depend on E, R and M. The small neighborhood consists of positively curved tables with a unique longest diameter up to order, giving a hyperbolic orbit, by [A, §1]. Denote
```math
 d_1=\inf_{\alpha\in\mathbb R,\ c\in\mathbb R^2}
       \|h(\cdot-\alpha)-h_0-c\cdot n_\cdot\|_{H^1(\mathbb S^1)}.
```
Use $`P(h)`$ for boundary perimeter and $`L_{p/q}(h)`$ for the greatest Euclidean perimeter of an inscribed q-gon with winding p, at a reduced $`0<p/q<1/2`$. Use lifted normal increments in $`[0,2\pi]`$, allowing repetitions.

**Theorem A.** Suppose the longest diameters have the same length and the two-step billiard returns there are formally symplectically conjugate. There exist $`c>0,\rho_*>0`$ depending only on E such that in the neighborhood above
```math
 \begin{split}
    P(h)-P(h_0)&\ge c\,d_1^2,\\
    \frac{L_{p/q}(h)-L_{p/q}(h_0)}p&\ge c\,d_1^2
                         \qquad(0<p/q<\rho_*).
 \end{split}                                                           \tag{1}
```
The neighborhood works simultaneously for all these rotations. There is **no symmetry assumption**.

**Corollary B.** Assume on any unbounded set of odd q
```math
 L_{(q-1)/(2q)}(h)-L_{(q-1)/(2q)}(h_0)=O_C(\exp(-Cq))
                      \qquad\text{for every }C>0,                      \tag{2}
```
Then (1) holds. In particular one additional upper test suffices to force congruence: either the boundary perimeter, or the maximal length at **any one** reduced $`p/q<\rho_*`$, must not exceed its reference value.

Indeed $`L_{(q-1)/(2q)}/q`$ tends to the diameter length by alternating the tips and repeating one vertex. Apply [F, Theorem 1] at the rational $`1/2`$ by reversal. The analytic statement there needs a unique maximizing hyperbolic central orbit up to cyclic shift, not isolated or transverse connecting orbits. This yields the return germ hypothesis. Of course $`d_1=0`$ implies congruence.

For context, determination from the full maximal marked spectrum near E was treated by [Kaloshin–Sorrentino, pp. 324–325](https://annals.math.princeton.edu/wp-content/uploads/annals-v188-n1-p06-p.pdf#page=10). [Fierobe–Kaloshin–Sorrentino](https://doi.org/10.1007/s00039-026-00760-2) study deformation rigidity under dihedral symmetry. We use neither deformation through isospectral tables nor differentiability of the competitor's Mather function. No global minimum, numerical value of $`\rho_*`$, or result from a finite list of lengths **alone** is claimed. For small positive e, [J] dispenses with the supplementary test. Here we allow all noncircular ellipses but keep the extra scalar test.

**Manuscript inputs.**

* [F] [*A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1, only for (2).
* [A] [*A complex annulus from the diameter germ of an elliptic billiard*](a-complex-annulus-from-the-diameter-germ-of-an-elliptic-billiard.md), Theorem A and §§2–6.
* [J] [*A sparse family of maximal stars identifies a slightly eccentric ellipse*](a-sparse-family-of-maximal-stars-identifies-a-slightly-eccentric-ellipse.md), §4 Lemma 1, an identity for every E before any small-eccentricity assumption.
* [T] [*A thin marked spectrum for every noncircular ellipse*](a-thin-marked-spectrum-for-every-noncircular-ellipse.md), §§2–5. We use the annulus and polygon comparisons, the pointwise bound in Lemma 1 and the opposite response in Lemma 2. We do **not** need its §§6–7, finite-test theorem or the external interior-band classification there.

### 2. The perimeter form and a true null vector

Use the eccentric angle $`\varphi`$ and outward normal angle x, with
```math
 \begin{gathered}
 u=\sin\varphi,\quad a=\sin\varphi\cos\varphi,\qquad
 D=b^2+e^2u^2,\quad x=\arg(b\cos\varphi,\sin\varphi),\quad
 x_\varphi=b/D .
 \end{gathered}
```
A skew variation $`\omega`$ is odd under $`x\mapsto-x`$ and unchanged by $`x\mapsto x+\pi`$. It suffices to work with smooth real variations. In this section and through §5 primes on functions of $`\varphi`$ mean $`\partial_\varphi`$.

Use the elliptic **parameter** s in $`(0,1)`$, not modulus. Put
```math
 \begin{gathered}
 K=K(s),\qquad B=F(\beta\mid1-s),\qquad \beta=\arcsin e,\quad
 \lambda=\sqrt{b^2+e^2s},\\
 0\le\varphi\le\varphi_*=\arcsin\sqrt{s},\qquad
 r=\sqrt{s-u^2},\quad
 d\xi=d\varphi/r,\quad 0\le\xi\le K,\qquad
 u=\sqrt{s}\operatorname{sn}(\xi\mid s).
 \end{gathered}
```
The functions K and F in this display are the complete and incomplete elliptic integrals of the first kind. In [T, (3),(6)] use
```math
 \begin{aligned}
 M_m(v)&=\tfrac12\int_0^{2\pi}
       \frac{v(x)}{\sqrt D\sqrt{1-m+m u^2}}\,d\varphi,\qquad
 l_m(s)=\frac{K}{\pi\lambda(1-m+ms)\sqrt{1-s}},\\
 \mathfrak C_m(\omega)&=\int_0^1 l_m(s)\mathcal C_s(\omega)\,ds,
            \qquad M_{e^2}(v)=\frac1{2b}\int_0^{2\pi}v(x)\,dx .
 \end{aligned}                                                         \tag{3}
```
Here $`\mathcal C_s`$ is the quadratic annulus response of the skew sector defined in [T, §3]. We recall exactly which properties enter the proof.

First, with symmetric bilinear polarizations, [T, §4] gives
```math
 2\mathfrak C_m(h_0',\omega)=M_m(\partial_x\omega),\qquad
              \mathfrak C_{e^2}(h_0',\omega)=0.                       \tag{4}
```
Here and throughout $`h_0'=\partial_x h_0`$. The first equality uses that the angle response to $`h_0'`$ is constant $`-1`$. The second follows by integration over x.

Second, put $`W=b\omega(x)/\sqrt D`$. Let $`\operatorname{Dir}_s(W)`$ be the Dirichlet energy, with no factor $`1/2`$, of the harmonic extension on the rectangle $`0<\xi<K`$, $`0<Y<B`$ with top data W, zero left and bottom data, and Neumann data zero at $`\xi=K`$. Extend W in $`\xi`$ oddly about zero and evenly about K. With $`E_s`$ of [T, (8)] we have
```math
 \operatorname{Dir}_s(W)=\tfrac{\pi}2 E_s(W)
 =\tfrac{\pi}2\sum_{n\ne0}|n|\coth\left(\tfrac{\pi |n| B}{2K}\right)
                      |W_{s,n}|^2,                                   \tag{5}
```
using normalized Fourier coefficients on the period $`4K`$. Indeed the full-strip integral is four times this energy. By [J, (12)] or [T, (8)],
```math
 \mathcal C_s(\omega)
 =\mathcal L_s(\omega)-\frac2{eKb^2}
                       \partial_s(\lambda^2\operatorname{Dir}_s(W)).
                                                                          \tag{6}
```
The local term $`\mathcal L_s`$ is a sum of a zeroth-order potential and the following differentiated term, exactly as in [T, (9)]:
```math
            \frac{\lambda}{K b^3}
                \int_0^K D\left(W'+\frac{D'}{2D}W\right)^2d\xi .
```
By [T, Lemma 1], $`|\mathcal C_s(\omega)|\le C_E\|\omega\|_{C^1}^2`$ on the whole interval. This and the local expression justify the improper integrals below for each smooth input.

Set
```math
    W_*=\frac aD,\qquad W=W_* f .
```
Indeed $`b h_0'/\sqrt D=-be^2 W_*`$. On the full angular quarter $`[0,\pi/2]`$, W vanishes oddly at both endpoints and f is smooth and even at both ends. Form the nonnegative energy (nonnegativity will follow in §3)
```math
 \mathcal U(s)=\lambda^2\big[
     \operatorname{Dir}_s(W_*f)-\operatorname{Dir}_s(W_*,W_*f^2)\big].
```
By (4) we may make this same subtraction in (6) after weighting with $`l_{e^2}`$. The local potential cancels and only $`W_*^2 f'^2`$ remains in the differentiated square. Using
```math
 \frac1\pi\int_{u^2}^1
       \frac{ds}{\lambda^2\sqrt{s-u^2}\sqrt{1-s}}=\frac1{\sqrt D}
```
by the arcsine substitution, we obtain
```math
 b^3\mathfrak C_{e^2}(\omega)=
    \int_0^{\pi/2} \sqrt D\,W_*^2 f'^2\,d\varphi
      -\frac{2b}{\pi e}\int_0^1
             \frac{\mathcal U'(s)}{\lambda^3\sqrt{1-s}}\,ds .        \tag{7}
```
In (7), $`\mathcal U'`$ denotes the s derivative. Subtracting the null direction **before** the derivative creates a weighted real Dirichlet problem with no zeroth-order cost.

### 3. A dual calculation at a moving endpoint

Write
```math
 Y=F(\psi\mid1-s),\qquad 0\le\psi\le\beta,\qquad
 z=\sin\psi,\qquad p=\sqrt{1-(1-s)z^2},\qquad
 Q=1-(1-u^2)z^2=p^2-r^2 z^2,\qquad H=\frac{a^2 z^2}{e^2 Q^2}.
```
Here p is a coefficient, unrelated to the numerator in (1). The harmonic extension of $`\lambda W_*`$ is exactly
```math
       \Psi=-\frac{\sqrt s}{e}\Im\operatorname{cn}(\xi+iY\mid s)
                         =\frac{azp}{eQ}.                            \tag{8}
```
This follows from [DLMF 22.8.2](https://dlmf.nist.gov/22.8#E2) and [22.6(iv)](https://dlmf.nist.gov/22.6#iv), using $`\cos\varphi=\operatorname{dn}(\xi\mid s)`$. The denominator is positive, and at the top $`z=e,\ p=\lambda,\ Q=D`$. The symmetries give the other three boundary conditions.

Divide the harmonic extension of $`\lambda W`$ by $`\Psi`$ and denote the result by V. It has top value f. The quotient is smooth through the left and bottom edges by the odd reflections, including at their common corner; (8) has simple factors in each variable there. At the right edge it is smooth and even in $`K-\xi`$. These facts hold locally smoothly in s as well: on fixed rescaled rectangles the Fourier series of the top data and all fixed derivatives have rapid decay, and $`\varphi_*-\varphi`$ is a smooth function of $`(K-\xi)^2`$ with nonzero first derivative there. Thus V is smooth in $`\varphi,\psi`$ up to the moving endpoint and even at $`\varphi=0`$.

Expand $`|\nabla(\Psi V)|^2=\Psi^2|\nabla V|^2+\nabla\Psi\cdot\nabla(\Psi V^2)`$. The second term integrates to the cross energy subtracted in $`\mathcal U`$, by harmonicity. Since $`dY=d\psi/p`$, this yields
```math
  \mathcal U(s)=\iint H\left(rp V_\varphi^2+
                     \frac{p^3}r V_\psi^2\right)d\varphi d\psi .       \tag{9}
```
All double integrals in this section run over $`0<\varphi<\varphi_*`$ and $`0<\psi<\beta`$. The same expansion holds for any smooth trial V with the prescribed top value, so (9) is minimal. In particular taking V equal to f throughout in the vertical variable proves the first bound in
```math
 \begin{split}
 0\le\mathcal U(s)&\le
       \int_0^{\varphi_*} r f'^2 \int_0^\beta H p\,d\psi\,d\varphi,\\
 \mathcal U'(s)&\le
       \frac12\int_0^{\varphi_*}\frac{f'^2}{r}
                    \int_0^\beta\frac{H p^3}Q\,d\psi\,d\varphi .
 \end{split}                                                          \tag{10}
```
In particular $`\mathcal U(0+)=0`$. One cannot just differentiate the first inequality.

**Proof of the second bound.** Use a stream function $`r k`$:
```math
       (r k)_\psi=H r p V_\varphi,\qquad
       (r k)_\varphi=-H p^3 V_\psi/r,\qquad
             k(\varphi,0)=0 .
```
Compatibility is the divergence equation of (9). Namely take $`k=\int_0^\psi H p V_\varphi\,d\psi`$ with the integrand evaluated at the integration variable; the second equality follows by the divergence equation and zero bottom flux. In particular k is smooth in angle through the moving endpoint, and $`k=O(\varphi^3\psi^3)`$ at the zero edges, also locally for s derivatives at fixed angles.

For this k the expression
```math
  2\int_0^{\varphi_*}r k(\varphi,\beta) f'\,d\varphi
   -\iint \frac r{Hp}\left[k_\psi^2+
                      \frac{(\partial_\varphi(r k))^2}{p^2}\right]
                                  d\varphi d\psi                       \tag{11}
```
equals $`\mathcal U`$ and is stationary in k. Indeed, for a smooth test function j with the same edge vanishing, the top pairing $`\int rj(\varphi,\beta) f'`$ equals
$`\iint [\partial_\psi(rj)V_\varphi-\partial_\varphi(rj)V_\psi]`$
by integration by parts. This is exactly the bilinear form of the second integral at k and j. Taking $`j=k`$ gives (9). At the moving right edge $`rj=0`$ and $`\partial_\varphi(rj)=O(1/r)`$ is integrable.

Before differentiating (11), use $`r'=-a/r`$ and integrate the cross term in the square by parts. In the integral one may replace
```math
       (\partial_\varphi(r k))^2\quad\text{by}\quad
          r^2 k_\varphi^2+V_0 k^2,\qquad
       V_0=a'-aH'/H=-a'+4a^2 z^2/Q .
```
The boundary term vanishes by r at the right and by k at the other end. Now every term has a factor r. Its derivative $`1/(2r)`$ is locally integrable through the moving endpoint, and there is no boundary contribution. More explicitly, the integral of a smooth factor times $`\sqrt{s-u^2}`$ can be differentiated by the elementary fractional integral formula, locally at $`s\in(0,1)`$, as $`d(u^2)/d\varphi\ne0`$ at the moving boundary. Variations through k disappear by stationarity. Differentiating the coefficients with $`p_s=z^2/(2p)`$ gives
```math
 \begin{aligned}
 \mathcal U'(s)&=\int_0^{\varphi_*}\frac{k(\varphi,\beta) f'}r\,d\varphi\\
   &\quad-\frac12\iint\frac1{r H p^3}
      \left[Q k_\psi^2+\frac{3 r^2 Q}{p^2} k_\varphi^2+
           \left(1-\frac{3 r^2 z^2}{p^2}\right)V_0 k^2\right]
                                                        d\varphi d\psi .
 \end{aligned}                                                        \tag{12}
```

For each fixed $`0<\psi\le\beta`$, the last **two** terms in the brackets have nonnegative integral together. To check this, remove the common factor $`p^{-5}`$ and write
```math
       J=u/Q,\qquad m_1=J'/J,\qquad
       N=(p^2-3r^2 z^2)V_0+
          3r^2 Q[-m_1^2-m_1'-(r'/r+Q'/Q-H'/H)m_1].
```
By expanding the square and integrating by parts their remaining integral is
```math
    \int_0^{\varphi_*}\left[\frac{3rQ}H(k_\varphi-m_1 k)^2+
                                     \frac{N}{rH} k^2\right]d\varphi.
```
Again the boundary terms vanish by k at zero and r at $`\varphi_*`$. Here is a polynomial check of $`N\ge0`$. Put $`X=u^2,\ Z=z^2`$. At fixed X and Z the product $`X Q N`$ is affine in s, since $`rr'=-a`$. Direct substitution of $`m_1=\cos\varphi/u-2az^2/Q`$ gives its two values:
```math
 \begin{array}{ll}
 s=X: & X Q\,[X^2 Z+(1-Z)(2-X)],\\[2mm]
 s=1: & X^3+2X(1-X)^2(1-Z)+3(1-X)^2(2-X)(1-Z)^2 .
 \end{array}                                                         \tag{13}
```
Both are nonnegative. This proves the assertion since $`X\le s\le1`$.

Drop these two terms from the subtracted integral in (12) and use $`k(\varphi,\beta)=\int_0^\beta k_\psi\,d\psi`$. Completing the square against $`Q k_\psi^2/(2H p^3)`$ proves the second bound of (10). $`\square`$

### 4. The total loss is strictly below the local term

We prove the uniform inequality
```math
 \frac{2b}{\pi e}\int_0^1
       \frac{\mathcal U'(s)}{\lambda^3\sqrt{1-s}}\,ds
       \le \frac{49}{50}\int_0^{\pi/2}
                           \sqrt D\,W_*^2 f'^2\,d\varphi .             \tag{14}
```
All constants in this comparison are independent of e. This margin is not intended to be sharp.

Put $`l=\lambda^2=b^2+e^2s`$ and
```math
        G(l)=l^{-3/2}(1-l)^{-1/2},\qquad
        l_0=\max\{3/4,\ b^2,\ 1-3b^2\},\qquad
        s_0=(l_0-b^2)/e^2 .
```
The weight in (14) is $`eG(l)`$ before the outside factor. Up to $`s_0`$ integrate by parts, keeping the top boundary term, and drop the nonpositive contribution where $`l\ge3/4`$ because $`G'\ge0`$ there and $`\mathcal U\ge0`$. Above $`s_0`$ split $`G(l)=G(l_0)+(G(l)-G(l_0))`$. The constant part integrates to $`G(l_0)[\mathcal U(1-)-\mathcal U(s_0)]`$, so the boundary term moves from $`s_0`$ to one.

Thus
```math
 \begin{aligned}
  \int_0^1 G(l)\mathcal U'(s)\,ds
    \le {} &\int_{b^2}^{3/4}(-G'(l))\mathcal U(s(l))\,dl\\
           &+G(l_0)\mathcal U(1-)
                +\int_{s_0}^1 [G(l)-G(l_0)]\mathcal U'(s)\,ds ,
 \end{aligned}                                                       \tag{15}
```
where an integral over a reversed interval is taken to be zero. Existence at one follows from (6) and the pointwise bound after it, since $`|\mathcal U'|\le C K(s)`$ for fixed smooth variations. At one, take the limit in the first bound of (10) by dominated convergence.

Fix an interior angle $`\varphi`$. Put
```math
 d=D,\qquad \eta=b/\sqrt d,\qquad X_1=1-\eta^2,\qquad
 J_j=\int_0^1\frac{y^j}{\sqrt{1-X_1 y^2}}\,dy .
```
In particular $`J_2\le\pi/4`$, $`\eta J_2\le1/3`$, $`\eta J_4\le1/5`$. Write
```math
 \begin{split}
 U_l&=\frac{d^{3/2}}{e^3}\int_0^\beta
                 \frac{z^2 p}{Q^2}\,d\psi
     =\int_0^1\frac{y^2 p}{\sqrt{1-X_1 y^2}}\,dy ,\\
 C_l&=\frac{d^{3/2}}{e^3}\int_0^\beta
                 \frac{z^2 p^3}{Q^3}\,d\psi
     \le J_2+\frac{l-d}{d}J_4 .
 \end{split}                                                         \tag{16}
```
Indeed set $`w=(\sqrt d/e)\tan\psi`$ and $`y=w/\sqrt{1+X_1w^2}`$, increasing from zero to one. Then $`p^2=(d+(l-d)y^2)/(d+(1-d)y^2)`$ and $`p^2/Q=1+(l-d)y^2/d`$. We used $`p\le1`$ in the second line.

Insert (10) into (15), interchange the nonnegative upper bounds, and compare with the coefficient $`\sqrt D W_*^2=a^2/d^{3/2}`$ of $`f'^2`$ in (14). As $`r=\sqrt{l-d}/e`$, the three ratios, including the outside factor, are bounded respectively by
```math
 \begin{aligned}
 R_L&=\frac b\pi\int_d^{3/4}
             \frac{(3-4l)\sqrt{l-d}}{l^{5/2}(1-l)^{3/2}}U_l\,dl,\\
 R_M&=\frac{2b}\pi G(l_0)\sqrt{1-d}\,J_2,\\
 R_H&=\frac b\pi \int_{\max(d,l_0)}^1
                  \frac{G(l)-G(l_0)}{\sqrt{l-d}} C_l\,dl .
 \end{aligned}                                                        \tag{17}
```
The endpoint in $`R_M`$ is responsible for the factor $`\sqrt{1-d}`$.

For the high term use $`y_0=\sqrt{(1-l)/(1-l_0)}`$. Convexity of $`(1-(1-l_0)y_0^2)^{-3/2}`$ on $`[0,1]`$ gives
```math
         0\le G(l)-G(l_0)\le(1-y_0)/\sqrt{1-l} .
```
The $`J_2`$ integral in (17) is bounded using the whole arcsine integral $`\pi`$. For the $`J_4`$ term bound $`\sqrt{l-d}`$ by one and use $`\int_{l_0}^1 (1-y_0)dl/\sqrt{1-l}=\sqrt{1-l_0}`$. As $`1-l_0\le3b^2`$,
```math
                R_H\le bJ_2+\frac{\sqrt3}{\pi}\eta^2 J_4
                     \le bJ_2+\frac{\sqrt3}{5\pi}.                  \tag{18}
```

For the low term assume $`d\le3/4`$. Define for all $`l\ge d`$
```math
       H_l=\int_0^1\frac{y}{\sqrt{1-X_1 y^2}}
                         \sqrt{y^2+(1-y^2)d/l}\,dy .
```
Then $`H_l\ge J_2`$ and $`U_l\le\sqrt l H_l`$ in the low range, by bounding $`d+(1-d)y^2`$ from below by $`y^2`$. The maximum of $`(3-4l)/(1-l)^{3/2}`$ on $`[0,3/4]`$ is $`16/(3\sqrt3)`$. Hence
```math
 R_L\le\frac{16b}{3\sqrt3\pi}
             \int_d^\infty\frac{\sqrt{l-d}}{l^2}H_l\,dl
                        -\frac{16}9 bJ_2 .                           \tag{19}
```
Indeed the tail we inserted costs at least $`J_2\int_{3/4}^\infty\sqrt{l-3/4}\,dl/l^2=\pi J_2/\sqrt3`$ before multiplication by the outside factor.

The mass of $`\sqrt{l-d}\,dl/l^2`$ is $`\pi/(2\sqrt d)`$ and its normalized mean of $`d/l`$ is $`1/4`$, by $`l=d\sec^2\theta`$. The mass of $`y\,dy/\sqrt{1-X_1y^2}`$ is $`1/(1+\eta)`$ and its normalized mean of $`y^2`$ is $`(2+\eta)/(3(1+\eta))`$. By concavity of the square root on the product of the two normalized measures, the first term in (19) is bounded by
```math
   \frac8{3\sqrt3}\frac{\eta}{1+\eta}
                     \sqrt{1-\frac{1+2\eta}{4(1+\eta)}}
                   \le \frac4{3\sqrt3}\sqrt{5/8}<\frac{61}{100}.
```
The left expression increases with $`\eta`$, as seen by putting $`x=\eta/(1+\eta)`$ and considering $`x\sqrt{3-x}`$.

It remains to include $`R_M`$:

If $`d\le3/4`$ and $`l_0=3/4`$, then
```math
      R_M-\tfrac79 bJ_2
       \le\left(\frac4{\pi(3/4)^{3/2}}-\frac79\right)
                 \frac{\sqrt{d(1-d)}}3 <\frac15 .
```
Here $`bJ_2\le\sqrt d/3`$. If $`d\le3/4`$ and $`l_0=1-3b^2`$, then $`b\le1/\sqrt{12}`$. Bounding $`(1-3b^2)^{-3/2}`$ on this interval by its secant gives
```math
   R_M\le\frac2{\pi\sqrt3}(1-3b^2)^{-3/2} J_2
           \le \left(\frac2{\pi\sqrt3}+\frac79 b\right)J_2 ,
```
since $`4((4/3)^{3/2}-1)/\pi<7/9`$. Thus $`R_M-\tfrac79 bJ_2\le2J_2/(\pi\sqrt3)`$. This is below $`1/5`$ if $`\eta\ge2/3`$, by $`\eta J_2\le1/3`$. Otherwise it is at most $`1/(2\sqrt3)`$ and the second term of (18) can be bounded by $`2\sqrt3/(15\pi)`$ using $`\eta<2/3`$. Altogether when $`d\le3/4`$ we have
```math
  R_L+R_M+R_H\le\frac{61}{100}
       +\max\left\{\frac15+\frac{\sqrt3}{5\pi},
                       \frac1{2\sqrt3}+\frac{2\sqrt3}{15\pi}\right\}
             <\frac{49}{50}.
```
If $`d>3/4`$ there is no low term. For $`l_0=3/4`$ use $`bJ_2\sqrt{1-d}\le1/6`$; for $`l_0=b^2`$ use also $`1-d\le1-b^2`$ and $`bJ_2\le1/3`$. In either case $`R_M\le2/[3\pi(3/4)^{3/2}]`$. For $`l_0=1-3b^2`$ use $`J_2\le\pi/4`$ to obtain $`R_M\le1/[2\sqrt3(3/4)^{3/2}]=4/9`$. Thus $`R_M+R_H\le4/9+1/3+\sqrt3/(5\pi)<49/50`$.

This proves (14). The only numerical bounds used here are elementary strict comparisons, for instance using $`3.14<\pi<22/7`$.

### 5. Coercivity and small changes of weight

By (7),(14),
```math
       b^3\mathfrak C_{e^2}(\omega)\ge
             \frac1{50}\int_0^{\pi/2}\sqrt{D}\, W_*^2 f'^2\,d\varphi.
                                                                         \tag{20}
```
In particular
```math
     \mathfrak C_{e^2}(\omega)\ge
             c_E \inf_{k\in\mathbb R}\|\omega-k h_0'\|_{H^1}^2 .       \tag{21}
```
To check the derivative control at the ends, subtract $`f(\pi/4)`$ from f and denote the difference by g. On $`0<\varphi<\pi/4`$ integration by parts gives
$`\int g^2=-2\int\varphi g g'`$, hence $`\|g\|_2\le2\|\varphi g'\|_2`$; use the reflected proof in the other half. Since $`W_*`$ is comparable to distance to the nearer end, the right side of (20) controls $`\|W_*g\|_{H^1}^2`$. Return to the normal angle using the smooth positive factors and the skew reflections.

A useful extension replaces $`l_{e^2}`$ in (3) by $`l_{e^2}j(s)`$ with $`\|j-1\|_{C^1[0,1]}\le\delta`$. For $`\omega\perp h_0'`$ in $`H^1`$, one has, when $`\delta`$ is sufficiently small in terms of E alone,
```math
       \int_0^1 l_{e^2}j\,\mathcal C_s(\omega)\,ds
                                      \ge c'_E\|\omega\|_{H^1}^2 .    \tag{22}
```
Indeed split off $`j(1)`$ times (21). The integral against $`j-j(1)`$ of the local term is bounded in absolute value by $`C_E\delta\|\omega\|_{H^1}^2`$ using [T, (8),(9)] and the arcsine integral preceding (7). For the derivative term of (6) integrate by parts. The remaining coefficient $`(j-j(1))/(\lambda^3\sqrt{1-s})`$ vanishes at one and its derivative is bounded by $`C_E\delta/\sqrt{1-s}`$. By (5), $`x\coth x\le C(1+x^2)`$ and $`B`$ bounded above and below,
```math
 \operatorname{Dir}_s(W)
   \le C_E\int_0^K (W^2+r^2 W'^2)d\xi\le C_E K\|\omega\|_{H^1}^2 .
```
The energy tends to zero at s zero by $`W(0)=0`$ and smoothness. Since $`K=O(1+|\log(1-s)|)`$, both boundary terms vanish and the remaining integral has the asserted order. This proves (22).

### 6. The opposite response controls the missing tips

We now treat real smooth variations $`v`$ with $`v(x+\pi)=-v(x)`$, called opposite. Use the annulus trace differential and norms of [T, §§3–5]. To fix conventions, with $`\tau=\pi\xi/(2K)`$ continued on its circle, the upper edge is
```math
        \alpha=x+i y,\qquad
        \cosh y=\lambda/\sqrt D,\qquad
        \sinh y=e\sqrt s\,\operatorname{cn}(\xi\mid s)/\sqrt D
```
and the lower edge is its conjugate. Angles use $`\varphi=\arcsin(\sqrt s\,\operatorname{sn}(\xi\mid s))`$ in $`(-\pi/2,\pi/2)`$. Write $`T=\pi B/(2K)`$. Brackets denote the normalized mean of the edge parameter $`\tau`$. For any support displacement v the annulus functional and value are
```math
  \mathcal V_{v,T}(\alpha)=
       \sum_{\sigma=\pm}\langle v_\sigma(\Re\alpha_\sigma)
                              \cosh(\Im\alpha_\sigma)\rangle,\quad
       v_+=v,\quad v_-(x)=v(x+\pi),\qquad F_v(s)=\mathcal V_{v,T}(\alpha).
```
The angle differential at the reference, restricted to holomorphic angle traces Z with $`Z(\pi-\bar z)=\overline{Z(z)}`$ and $`Z(\bar z)=-\overline{Z(z)}`$, has dual norm $`R_s(v)`$ for the two normalized $`L^2`$ boundary norms. This is exactly [T, §4]. Here z denotes complex argument on the cylinder. We claim
```math
       \int_0^1 l_{e^2}(s) R_s(v)^2\,ds
            \ge c_E\inf_{c\in\mathbb R^2}\|v-c\cdot n_\cdot\|_{H^1}^2 .
                                                                         \tag{23}
```
The left side vanishes on translations because their two edge terms are opposite real parts of the means of the same holomorphic function. It is bounded above by $`C_E\|v\|_{H^1}^2`$, using the full unrestricted boundary dual bound $`C_E\langle(\partial_x v)^2+v^2\rangle`$ for its integrand before multiplying by $`l_{e^2}`$; integrate by the same change of variables as in (7).

For a contradiction, subtract translations by orthogonal projection and take a normalized sequence $`v_j`$ in $`H^1`$ with left side tending to zero. Take a subsequence converging weakly in $`H^1`$ and uniformly. By [T, Lemma 2] the limit is a translation, hence zero, and convergence is strong in $`H^1`$ on every closed arc avoiding the two minor tips. This part of that lemma uses no real polygon test.

Put $`X_j=(\partial_x v_j)(x)\cosh y`$ and $`Y_j=v_j(x)\sinh y`$. We show $`\int_0^1 l_{e^2}\langle X_j^2\rangle\,ds\to0`$, which controls the entire derivative norm by the arcsine integral. Fix a small $`\eta>0`$. On Fourier modes $`|n|\ge\eta K`$, the harmonic conjugation operator in [T, (20)] has norm at most $`C_{E,\eta}`$ since its multiplier has magnitude $`\coth(|n|T)`$. The same top-real-part test there, now restricted to these modes, gives
```math
      \|\mathbf P_{|n|\ge\eta K} X_j\|_2
             \le C_{E,\eta}(R_s(v_j)+\|Y_j\|_2).
```
Indeed the projected real part has the same symmetry under $`\tau\mapsto\pi-\tau`$, zero mean and the corresponding trace norm is bounded by $`C_{E,\eta}`$ times its norm. After squaring and integrating we have convergence to zero since $`v_j\to0`$ uniformly.

It remains to check the region $`s_1<s<1`$ with $`s_1\ge3/4`$ so close to one that $`K\ge1/\eta`$. On the complementary interval the angles stay off the minor tips, and the integrated derivative already tends to zero. There are at most $`3\eta K`$ remaining modes on the terminal interval. Each coefficient has modulus bounded by
```math
       \frac{C_E}{K}\int_{-\varphi_*}^{\varphi_*}
         \frac{|(\partial_x v_j)(x(\varphi))|}{\sqrt{s-\sin^2\varphi}}
                    \,d\varphi .
```
The squared contribution integrated with $`l_{e^2}`$ is thus at most $`C_E\eta`$ times the integral of the square of the angle integral against $`ds/\sqrt{1-s}`$. This latter integral is bounded independently of j and $`\eta`$. In fact the part $`|\sin\varphi|\le1/2`$ is immediate. On each remaining arc put $`t=\cos\varphi,\ w=\sqrt{1-s}`$. One needs just
```math
       \left\|\int_w^\infty\frac{g(t)}{\sqrt{t^2-w^2}}\,dt
                         \right\|_{L^2(dw)}
         \le \|g\|_{L^2(dt)}
                \int_1^\infty\frac{y^{-1/2}}{\sqrt{y^2-1}}\,dy ,
```
by $`t=wy`$ and Minkowski, with the bounded Jacobian included in g and g extended by zero. The last integral is finite. Letting $`\eta\downarrow0`$ gives the desired convergence, contradicting normalization. This proves (23).

### 7. The comparison with the actual support

Align the tips at $`(\pm1,0)`$, put $`v=h-h_0`$, $`\varepsilon=\|v\|_\infty`$, $`L=1+|\log\varepsilon|`$, and assume $`\varepsilon>0`$. The aligned differences still satisfy a uniform bound in a fixed positive strip after reduction if needed. We restate the estimates needed from [A] and [T] to specify where analyticity enters.

Decompose $`v=v_0+w+a_1`$ with $`a_1`$ opposite and $`v_0,w`$ respectively even and odd under reflection in the antipodally invariant component. Project in $`H^1`$ onto the infinitesimal rotations and translations:
```math
  \begin{aligned}
    v&=\alpha_0 h_0'+c_0\cdot n_x+f_0,\qquad
    f_0=v_0+\omega+a^\circ,\qquad
            \omega=w-\alpha_0 h_0',\quad a^\circ=a_1-c_0\cdot n_x,\\
    v^\sharp&=h(\cdot-\alpha_0)-h_0-c_0\cdot n_\cdot,\qquad
                 t=\|f_0\|_{H^1}.
  \end{aligned}
```
By [T, (15),(17)] under the common germ and length hypotheses, for each fixed j and $`\delta>0`$,
```math
 \|v\|_{C^j}\le C_j\varepsilon L^j,\qquad
 \|v_0\|_{C^j}\le C_{j,\delta}\varepsilon^{2-\delta},\qquad
 t\ge c_E\varepsilon/L,\qquad
 \|v^\sharp-f_0\|_{H^1}\le C\varepsilon^2 L^2 .                       \tag{24}
```
Only the order of the lower bound is needed, so its constant may also depend on the strip and bound. The second estimate is the projection result of [A, Theorem A]. In particular $`d_1\le t+o(t)`$.

We will use (22) for any real $`C^1`$ weight j sufficiently close to one. For clarity the extension of [T, (18)] needed here is
```math
   \int_0^1 l_{e^2} j F_{v^\sharp}\,ds
      \ge\int_0^1 l_{e^2} j\,\mathcal C_s(\omega)\,ds
              +c_E\int_0^1 l_{e^2} R_s(a^\circ)^2\,ds-o(t^2),          \tag{25}
```
uniformly for those j. In [T] the opposite term was retained only on compact intervals. We justify its use up to both ends here.

Use $`1/2\le j\le2`$. Take $`\ell=1/16`$ in [A, §6] and choose $`\gamma>0`$ small enough as in [T, §4]. Up to $`1-\varepsilon^\gamma`$, let Z be the displacement of the continued holomorphic angle. With $`Q_s`$ here denoting the angle Hessian, the estimates in [T, §4] are
```math
   \|Z\|_\infty\le C\varepsilon^{1-\ell},\qquad
   F_v=\tfrac12 Q_s[Z,Z]+O(\varepsilon^{3-3\ell}),\qquad
   \|Z_{+,-}-B_w\|_2\le C\varepsilon^{2-2\ell}.
```
The exceptional sector $`(+,-)`$ contributes $`\mathcal C_s(w)`$ up to this power error. The other sectors are positive by [A, Lemma 2]. On the opposite sector the projected stationarity equation gives, in dual trace norm,
```math
         R_s(a_1)\le\|Q_s Z_{\rm opp}\|_*+C\varepsilon^{2-2\ell}.
```
Here the remainder is uniform: Taylor expansion of the angle differential only uses the bounded pointwise coefficients of the reference, $`\|v\|_{C^2}`$ and $`\|Z\|_\infty`$, and projection to a closed trace subspace has norm at most one. The Hessian is bounded above uniformly. Positivity on the opposite sector gives
```math
      \|Q_s Z_{\rm opp}\|_*^2\le C_E Q_s[Z_{\rm opp},Z_{\rm opp}]
```
by Cauchy–Schwarz in the positive form, **with no inverse estimate at either end**. This retains $`c_E R_s(a_1)^2`$ pointwise. On the terminal interval $`|F_v|\le C_E\|v_0\|_\infty`$, and both $`|\mathcal C_s(w)|`$ and $`R_s(a_1)^2`$ are $`O(\varepsilon^2 L^2)`$ by [T, Lemma 1] and the unrestricted differential bound. Its $`l_{e^2}`$ weight is $`O(\varepsilon^{\gamma/2} L)`$. Taking $`\delta=\gamma/4`$ in (24) shows that the losses on integration are $`o(t^2)`$.

Finally $`|\alpha_0|+|c_0|\le C_E\varepsilon`$ by integration by parts against the three fixed modes. As in [T, §4], the rotation identity holds **at each s**:
```math
 \mathcal C_s(w-\alpha_0h_0')
 =\mathcal C_s(w)-\alpha_0 F_{\partial_x w}
                   +\tfrac12\alpha_0^2 F_{h_0''}.
```
These are precisely the terms in passing from $`F_v`$ to $`F_{v^\sharp}`$ up to $`O(\varepsilon^3 L^2)`$, since $`F_{\partial_x v}=F_{\partial_x w}`$. Translations do not change the opposite norm or these means. This proves (25).

Combining (22)–(25), orthogonality to the rigid modes, and $`\|v_0\|_{H^1}=o(t)`$ gives
```math
              \int_0^1 l_{e^2} j F_{v^\sharp}\,ds
                        \ge c_E t^2\ge c'_E d_1^2                     \tag{26}
```
on one neighborhood for all the indicated j.

For $`j=1`$, [T, (6)] and (3) identify the left side with $`(P(h)-P(h_0))/(2b)`$ because the boundary radius of curvature is $`h+h''`$. This proves the first part of (1).

For the second part let $`\rho=p/q`$ with real confocal parameter $`0<\lambda_\rho<b`$ and $`m=e^2/(1-\lambda_\rho^2)`$ as in [T, §2]. For $`\rho`$ small,
```math
 \rho=\frac{F(\arcsin(\lambda_\rho/b)\mid m)}{2K(m)},\qquad
      j(s)=\frac{l_m(s)}{l_{e^2}(s)}
           =\frac{b^2+e^2s}{1-m+ms}.
```
Thus $`m-e^2=O_E(\rho^2)`$ and $`\|j-1\|_{C^1}=O_E(\rho^2)`$. The left side of (26) is $`M_m(v^\sharp)`$. Testing the maximizing reference polygons at corresponding normal angles on the placed competitor, then taking the phase average, gives [T, (5)], in particular
```math
         \frac{L_{p/q}(h)-L_{p/q}(h_0)}p
                 \ge \frac{\lambda_\rho}{\rho K(m)}M_m(v^\sharp).
```
The prefactor tends to $`2b`$ as $`\rho\downarrow0`$. This proves (1) with a common neighborhood and positive constant. $`\square`$

The extra datum in Corollary B can therefore be chosen using only the reference ellipse. Neither the sparse subsequence nor the symmetry of a putative perturbation enters that choice.
