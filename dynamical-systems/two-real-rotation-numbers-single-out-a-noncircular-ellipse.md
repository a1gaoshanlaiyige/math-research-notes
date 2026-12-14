# Two real rotation numbers single out a noncircular ellipse
## Rigidity at irrational marks by lacunarity, continuation and two slits

*Research draft. Not externally refereed or formally verified. We use the comparison and the Lamé diagonalization from [A Lamé spectrum for elliptic billiard comparisons](a-lame-spectrum-for-elliptic-billiard-comparisons.md) ([L]). The rational case is treated by a finite-dimensional method in [Two polygon deficits characterize ellipses](two-polygon-deficits-characterize-ellipses.md) ([D]). No priority claim is made.*

> **导读**　在每个方向量宽度，若结果和一张非圆椭圆一样，再量任意两个不同转数的最大平均弦长，就足以把它认出来。两个转数都可以无理，不要求凸台光滑或者接近椭圆。一个转数却可能留下真正的非椭圆。
>
> 即使事先不知道椭圆、允许两次各自选最有利的长短轴比和朝向，仍有同样的刚性，唯一的例外来自圆台经典的 Gutkin 方程。比如某两个无理转数确实会一起把不圆的等宽台当成圆。
>
> 困难在于无理转数没有有限的闭轨，甚至不能预设精确共振只有有限多个。我们先用高频之间的大空隙逼出解析性，再把两张相位图的延拓范围画到同一个圆盘中。最后须单独排除两条割线完全重合、端点身份恰好互换的情形。

### 1. The tests

Let $`B`$ be a compact convex body with interior in the plane, $`h`$ its support function in the unit normal direction of angle $`\theta`$, $`w(\theta)=h(\theta)+h(\theta+\pi)`$ its width and $`D_B`$ its diameter. Use the maximal average length
```math
 \mathscr L_\rho(h)=\lim_{q\to\infty,\ p/q\to\rho}L_{p,q}(h)/q,
                    \qquad 0<\rho<1/2.                              \tag{1}
```
Here $`L_{p,q}`$ maximizes the perimeter of an inscribed polygon of $`q`$ edges with increments in $`[0,1]`$ summing to $`p`$ on a positively oriented period-one boundary. The limit exists and equals $`L_{p,q}/q`$ at rational $`\rho=p/q`$ by [L, §2].

**Theorem A.** Let $`E`$ be any noncircular ellipse. Suppose $`B`$ has the widths of $`E`$ in all directions, and
```math
 \mathscr L_{\rho_i}(h)=\mathscr L_{\rho_i}(h_E),
                   \qquad i=1,2,\quad \rho_1\ne\rho_2 .              \tag{2}
```
Then $`B`$ is a translate of $`E`$. The conclusion holds for **every** pair of distinct marks in the open interval (1).

One mark cannot replace two in this statement: for each such $`E`$ the single marks with nonelliptic counterexamples are countable dense by [L, Theorem A]. Equivalently the graph of (1) of any same-width nontranslate lies above that of $`E`$, with **at most one** point of contact in the open interval, quadratic if present by [L, Theorem B].

For a version with no reference ellipse, write $`K=K(m)`$ for the complete elliptic integral, using Jacobi parameter $`m`$. For $`0\le m<1`$ and orientation $`\psi`$ put
```math
 \begin{gathered}
 J=2\rho K,\quad A=K-J,\quad
 b=\operatorname{dn}(A\mid m),\quad t=\operatorname{sn}(J\mid m),
 \quad \gamma=mt^2,\quad e^2=1-b^2,\quad m=e^2+b^2\gamma,\\
 H(\theta)=\sqrt{1-e^2\sin^2(\theta-\psi)},\qquad
 Q(\theta)=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
 W_{m,\psi,\rho}(h)=\frac{t}{2K}
                  \int_0^{2\pi}\frac{h(\theta)}{Q(\theta)}\,d\theta,\qquad
 \Delta_\rho(h)=\mathscr L_\rho(h)-\sup_{m,\psi}W_{m,\psi,\rho}(h).
                                                                    \tag{3}
 \end{gathered}
```
At fixed mark $`b`$ runs strictly from $`1`$ down to $`0`$; $`H`$ is the centered reference support of semiaxes $`1,b`$, with long axis $`\psi`$. By [L, §2] every $`W`$ is a lower bound depending only on widths, with equality for the corresponding ellipse. The same formulas at $`m=0`$ follow directly by trigonometry or by continuity; see §2 for the equality test there.

Write
```math
 \mathcal C(\rho)=\{n\in\mathbb Z:\ n\ge2,\ 
                      \tan(n\pi\rho)=n\tan(\pi\rho)\}.              \tag{4}
```
An undefined tangent is not a solution. This is the classical [Gutkin equation](https://arxiv.org/abs/1012.2448) for a constant-angle caustic.

**Theorem B.** For distinct $`\rho_1,\rho_2`$ the two optimized deficits vanish if and only if one of the following holds:

1. $`B`$ is an ellipse, including a disk;
2. all nonzero Fourier coefficients of $`h`$ outside the modes $`0,\pm1`$ have absolute index in $`\mathcal C(\rho_1)\cap\mathcal C(\rho_2)`$.

In case 2, if $`B`$ is not a disk **only circular fits** can give these two equalities. For an ellipse both optimizing fits have its own shape and orientation, with orientation immaterial at a disk. With either mark rational there is no exceptional index in (4).

The exceptional alternative is real. For $`n=7`$, the function
$`n\rho-\pi^{-1}\arctan(n\tan(\pi\rho))`$ increases strictly from zero to $`3`$ (differentiate). Take the two marks where its value is $`1,2`$. The supports
```math
                   h=1+\epsilon\cos(7\theta),\qquad 0<|\epsilon|<1/48
```
have positive curvature radius $`h+h''`$, width two and the same two average lengths as the unit disk. They are not ellipses. No assertion about whether *different* indices can solve (4) at the *same* mark is needed here.

**Attainment at zero deficit.** As $`m\uparrow1`$, $`t,\gamma\to1`$ and $`b\to0`$ by [L, §2] or the fixed-argument limit $`\operatorname{sn}(u\mid m)\to\tanh u`$. The normalized measure proportional to $`1/Q`$ concentrates equally at $`\psi,\psi+\pi`$. Its mean on $`H`$ tends to one. But $`W(H)=\mathscr L_\rho(H)\to4\rho`$: indeed the lower bound for $`L_{p,q}(H)`$ is $`4p`$ from alternating diameters with zero steps, and the upper bound is $`4p(1+b)`$ by total variation of the two coordinates. Therefore $`W(h)\to2\rho\, w(\psi)`$ uniformly in $`\psi`$. This endpoint cannot give equality. Pick a boundary point off a diameter line; replacing the appropriately oriented diameter edge by the two edges through this point gains some $`\eta>0`$. In the polygon with $`2p`$ alternating edges make this replacement on $`\min(p,q-2p)`$ of its $`p`$ repetitions of that edge, filling unused steps with zero increments. Then
```math
         \mathscr L_\rho(h)\ge2\rho D_B+\eta\min(\rho,1-2\rho)>2\rho D_B.
```
Compactness now proves attainment in (3) when $`\Delta_\rho=0`$.

### 2. The intersection to be proved

For $`m>0`$ use the real coordinate $`\xi=\omega u`$ of period $`2\pi`$ and suppress the parameter of the Jacobi functions. With $`K'=K(1-m)`$ and $`T=\pi K'/K`$ put
```math
 \begin{gathered}
 \omega=\pi/(2K),\quad D=1-e^2\operatorname{sn}^2u,\qquad
 (\cos(\theta-\psi),\sin(\theta-\psi))
          =(b\operatorname{sn}u,-\operatorname{cn}u)/\sqrt D,\\
 H=b/\sqrt D,\quad Q=\operatorname{dn}u/\sqrt D,\qquad
                  d\xi/d\theta=\omega/(HQ).
                                                                    \tag{5}
 \end{gathered}
```
At $`m=0`$ use $`T=\infty`$, $`\xi=\theta-\psi+\pi/2`$. For both cases let $`P`$ shift the phase $`\xi`$ by $`2\pi\rho`$ and set
```math
 \mathcal A f=(I+P)(s f')+(I-P)(M f),\qquad
 s=tH,\quad M=\operatorname{sn}(A\mid m)Q.                           \tag{6}
```
Products with the angular derivative are taken before the shift. By [L, (8) and the converse following it], for support functions
```math
            \mathscr L_\rho(h)=W_{m,\psi,\rho}(h)
                   \quad\Longleftrightarrow\quad \mathcal A h=0.     \tag{7}
```
The proof of (7) at the circle is the same: the normal shifts by $`2\pi\rho`$, $`s=\sin(\pi\rho)`$ and $`M=\cos(\pi\rho)`$ are strictly positive constants, the comparison chord has endpoint directions as in [L, (7)], and the positive curvature-measure and primitive arguments of [L, (9)] apply unchanged. All supports belong to the real Sobolev space $`H^1`$.

Let $`\mathcal T`$ be the span of $`\cos\theta,\sin\theta`$. For two triples in (3), write subscripts $`1,2`$ and allow their fits to be completely independent.

**Proposition.** Suppose $`\rho_1\ne\rho_2`$. If at least one $`m_i>0`$, then
```math
 \ker_{H^1}\mathcal A_1\cap\ker_{H^1}\mathcal A_2=
 \begin{cases}
 \mathcal T+\mathbb R H_1,&H_1=H_2,\\
 \mathcal T,&H_1\ne H_2.
 \end{cases}                                                        \tag{8}
```
For two circles the intersection is precisely the space in alternative 2.

The proposition proves both theorems. In A choose the same reference shape at each mark and rescale it so its major semiaxis is one. The widths fix the coefficient of $`H`$; translations remain free. In B use attainment and (7). A support with interior cannot be a translation alone, and the positive ellipse coefficient, if present, is unique by widths. For a noncircular ellipse a circular equality at even one of the chosen marks is impossible by pairing it with its own noncircular fit at the other. Conversely ellipses have zero deficits, and alternative 2 gives equality in (7) twice.

**Circular kernel.** On $`e^{in\theta}`$ the multiplier in (6) at $`m=0`$ is
$`2i e^{in j}(n\sin j\cos(nj)-\cos j\sin(nj))`$, $`j=\pi\rho`$. This proves the circular description. For rational $`\rho`$ a solution of (4) with $`\zeta=e^{2ij}`$ would give
```math
          n(\zeta-1)(\zeta^n+1)=(\zeta+1)(\zeta^n-1)\ne0 .
```
The absolute norm of the left algebraic integer in $`\mathbb Q(\zeta)`$ is at least $`n`$ to the field degree. Each conjugate on the right has modulus strictly below $`4`$. Hence $`n<4`$, and the double and triple angle identities exclude $`2,3`$.

**Noncircular kernel.** Let $`\vartheta_j`$ have nome $`\exp(-T)`$ and use radians. The precise facts we need from [L, (12)–(15), (19), (21), (22), (25)] are as follows. Set
```math
 \begin{gathered}
      F(\xi)=b f(\theta(\xi))/H(\theta(\xi)),\\
      S=\{n\ge2:\ n\rho-\tfrac12+\Gamma_n/\pi\in\mathbb Z\},\qquad
      \Gamma_n=\arg\vartheta_1(\pi\rho+i a_n/2),\\
      0<a_n<T,\quad a_n=2/n+O(n^{-3}),\qquad
      0<\Gamma_n<\pi(1/2-\rho),\quad \Gamma_n=C/n+O(n^{-3}),\quad C>0 .
                                                                    \tag{9}
 \end{gathered}
```
The precise value of $`a_n`$ is determined in [L, (13)] and depends only on $`T,n`$. The kernel consists exactly of the expansions
```math
 F(\xi)=E_0(\xi)+\sum_{n\in\pm S} c_n e^{in\xi}
             \frac{\vartheta_3(\xi+i\alpha_n/2)}{\vartheta_4(\xi)},
 \quad E_0\in\operatorname{span}\{1,\operatorname{sn}u,\operatorname{cn}u\},
 \quad \alpha_n=\operatorname{sgn}(n)a_{|n|},
 \quad \sum n^2 |c_n|^2<\infty .                                    \tag{10}
```
Coefficients are unique, conjugate symmetric in the real case. Indeed [L, (21)] puts the diagonal basis in this form with normalization comparable to $`1/|n|`$, and its original orthogonal functions have norms bounded above and below. The elementary part corresponds to $`\mathbb R H+\mathcal T`$. Under $`\xi\mapsto\xi+iT`$ the three elementary modes have multipliers $`1,1,-1`$ respectively, and the other terms have multipliers
```math
                     -d_n=-\exp(-nT+\alpha_n).                     \tag{11}
```
These last numbers are strictly negative and unequal to $`-1`$. We will use (11) **only after** justifying the continuation of the sum. For these identities and the elementary theta quotients below see [DLMF §20.2](https://dlmf.nist.gov/20.2), [§22.2](https://dlmf.nist.gov/22.2) and [§22.4](https://dlmf.nist.gov/22.4).

In the circular case take $`F=f\circ\theta`$, $`S=\mathcal C(\rho)`$, $`E_0`$ the span of the first three Fourier modes $`0,\pm1`$ in phase, and omit the theta factors. The test and the bounds on $`\Gamma_n`$ in (9) still hold with
$`\Gamma_n=\arctan(\cot(\pi\rho)/n)`$.

**Gap lemma.** Each $`S`$ has multiplicative gaps: some $`\delta>0`$ satisfies $`l>(1+\delta)n`$ for all sufficiently large $`l>n`$ in $`S`$. Indeed
```math
                    2(l\Gamma_n-n\Gamma_l)/\pi\in\mathbb Z .
```
The expression is positive for large $`n`$ since the expansion in (9) gives eventual strict decrease. For $`l/n\le1+\delta`$ it is at most
$`2C((1+\delta)-(1+\delta)^{-1})/\pi+O(n^{-2})<1`$ on taking $`\delta`$ small, a contradiction. In particular every fixed-ratio frequency interval has a bounded count independently of scale. We need no finiteness theorem for $`S`$.

### 3. Two different phase speeds force analyticity

Let $`f`$ be a common solution. In this section assume the analytic phase transition
```math
               y=\phi(x)=\xi_2(\theta_1(x)),\qquad x=\xi_1,
                  \qquad \phi(x+\pi)=\phi(x)+\pi                   \tag{12}
```
has nonconstant derivative. The pass to complex points is initially only on fixed small neighborhoods of the real axis. We prove:

* Both sequences $`c_n`$ in (10) decay exponentially.
* For either expansion define
```math
 \sigma=\liminf_{n\to+\infty} -n^{-1}\log |c_n|,\qquad
 B(\xi)=\vartheta_4(\xi) F(\xi)                                    \tag{13}
```
  with missing or zero coefficients contributing $`+\infty`$, and $`B=F`$ for a circle. The function $`B`$ is analytic on $`|\Im\xi|<\sigma`$. If $`\sigma<\infty`$ then **neither** bounding line admits meromorphic continuation through any open subarc.

Here we use the real-valued $`f`$, so upper and lower rates agree. The letter $`B`$ in (13) denotes a function only in the proof.

**Exponential decay.** Write the same $`f`$ in the $`x`$ coordinate in both ways, including the factors $`H_i/b_i`$ from (9). The high terms have phases $`l x`$ or $`l\phi(x)`$, times $`c_l`$ and envelopes holomorphic and uniformly bounded in a fixed small strip. On the first side these envelopes converge uniformly on the real line to the strictly positive $`H_1\vartheta_3/(b_1\vartheta_4)`$, or one at the circle. Each elementary term is a fixed analytic amplitude at frequency zero. Absolute summability holds by (10).

For large $`n\in S_1`$ select $`x_0`$ so that the derivative of every phase **other than** $`n x`$, after subtraction of $`n x`$, has absolute value at least $`\eta(n+|l|)`$ on $`[x_0-r,x_0+r]`$, with positive $`\eta,r`$ independent of $`n`$. On the first side this is the gap lemma. On the second side negative and noncomparable $`l`$ pose no issue since $`0<\inf\phi'\le\sup\phi'<\infty`$. For the remaining $`l`$ there are at most a fixed number of values $`n/l`$. The interval of values of $`\phi'`$ has positive length; remove sufficiently short intervals around these finitely many values and pick $`x_0`$ mapping into the remainder. Uniform continuity gives the claimed window, decreasing the separation constant.

Integrate the identity on this interval against
```math
                       \exp(-inx-n(x-x_0)^2).
```
The selected term contributes modulus at least $`c|c_n|/\sqrt n`$ by positivity of the limiting envelope. Each competing term after omitting its coefficient contributes $`O(\exp(-c' n))`$. Indeed move the contour individually by $`ih`$ or $`-ih`$, according to the derivative sign, with $`h>0`$ small and fixed. At height of absolute value $`v\le h`$ in the chosen direction the phase exponential has modulus at most $`\exp(-\eta(n+|l|)v/2)`$ by analytic Taylor expansion. The Gaussian costs at most $`\exp(nv^2)`$ and contributes a further factor $`\exp(-nr^2)`$ on the end segments. Taking $`h<\eta/4`$ suffices. Summing absolute values proves the claimed decay. Interchange the two charts to treat the other expansion.

**Natural boundaries.** The elementary part of $`B`$ in (13) is entire, by the theta formulas for $`\operatorname{sn},\operatorname{cn}`$. The other amplitudes are entire, uniformly bounded on each bounded horizontal strip, and converge there to $`\vartheta_3`$ (or one) as $`|n|\to\infty`$. Thus the stated strip is analytic. Suppose $`\sigma`$ finite and there is a meromorphic continuation across an arc of the lower line. Take a regular point $`x_0-i\sigma`$ with the limiting amplitude nonzero. Fix $`r,h>0`$ small so a closed rectangle centered at this point of half-width $`r`$ and half-height $`2h`$ lies in the regular neighborhood.

For $`\sigma'<\sigma`$ sufficiently close integrate $`B(x-i\sigma')`$ against the same Gaussian test on $`[x_0-r,x_0+r]`$. The entire integral is $`O(e^{-c n})`$ by moving **downward** by $`ih`$, decreasing $`h`$ if needed. On the series side the chosen term contributes at least $`c_0|c_n|e^{n\sigma'}/\sqrt n`$ for large positive $`n\in S`$, rotating the limiting amplitude by a constant phase and shrinking the rectangle to keep positive real part. All other terms together contribute at most
```math
              C_0\left(1+\sum_l |c_l|e^{|l|\sigma'}\right)e^{-c n}
```
by the same individual contour shifts, now just using the gaps of this one spectrum. The decay exponent $`c>0`$ is independent of $`\sigma'`$, since the individual amplitudes extend across the whole rectangle. The sum in parentheses is finite for each fixed $`\sigma'`$. Taking $`\sigma'`$ within $`c/2`$ of $`\sigma`$ contradicts (13). Conjugation gives the other line. This proves both assertions.

### 4. The common continuation domain

We continue assuming $`\phi'`$ nonconstant. Use the disk coordinate $`z=e^{2i\theta}`$. This forgets a half turn, so throughout we continue **germs along paths**, starting with a fixed real angle. No $`\pi`$-periodicity of $`f`$ is assumed. For $`m>0`$ define $`\tau=T/2`$ and the line segment
```math
 I=e^{2i\psi}\left[-\frac{1-b}{1+b},\ 
                 \frac{b-\sqrt{1-m}}{b+\sqrt{1-m}}\right].          \tag{14}
```
Its interior contains zero. The two endpoints, in the indicated order, are the zeros in the unit disk of $`H^2,Q^2`$ as Laurent polynomials in $`z`$; both are simple. Indeed $`\sqrt{1-m}/b=\sqrt{1-\gamma}`$.

**Slit lemma.** The map
```math
       z(\xi)=e^{2i\psi}
              \frac{b\operatorname{sn}u-i\operatorname{cn}u}
                   {b\operatorname{sn}u+i\operatorname{cn}u}
                                                                    \tag{15}
```
maps the cylinder $`0<\Im\xi<\tau`$, modulo $`\pi`$, conformally onto the open unit disk minus $`I`$. On the top boundary it folds at $`i\tau`$ and $`\pi/2+i\tau`$, being even about these points with nonzero second derivative. All other points of that boundary have analytic local inverses on the respective sheets.

To check this, on $`u=v+iK'`$ the quotient after removing the rotation is
```math
                  \frac{b-\operatorname{dn}v}{b+\operatorname{dn}v}
```
by the imaginary half-period shift [DLMF §22.4(iii)](https://dlmf.nist.gov/22.4#iii), including the points at infinity of the individual Jacobi functions by continuity. This traverses the segment twice with the stated simple folds by the Jacobi derivative formulas [DLMF §22.13](https://dlmf.nist.gov/22.13). There are no poles of (15) in the closed cylinder. For a finite denominator zero one would need $`\operatorname{sn}^2u=1/e^2`$. In the lattice $`2K,2iK'`$ this elliptic function has one double pole, and the indicated two solutions are $`u=\pm A+iK'`$ by the same shift formulas; the denominator is nonzero there. On the lower boundary (15) goes once around the unit circle by (5). The argument principle gives exactly one preimage with multiplicity for any point of the open disk off the segment. No interior point can map outside that disk by the maximum principle, or to the segment: an interior open image about a segment point would overlap the image of an arbitrarily small one-sided neighborhood of a regular top-boundary point, giving two preimages off the segment. This proves the lemma.

For the circle use $`\tau=\infty`$, $`I=\{0\}`$; the map is $`z=-e^{2i\psi+2i\xi}`$. Up to the sign of a real-angle lift this is the usual punctured disk chart. Define $`K_i^*`$ for each chart as follows:
* if $`\sigma_i<\tau_i`$, take the closed interior of the analytic Jordan oval obtained by mapping $`\Im\xi_i=\sigma_i`$ modulo $`\pi`$;
* otherwise take the slit $`I_i`$ (possibly just zero).

In the oval case the slit is strictly inside by the slit lemma: the curves of constant imaginary part wind once about each point of the slit, by homotopy from the lower boundary. The complementary domain in the disk is precisely the image of the open cylinder truncated at the indicated height. Thus the germ of $`f`$ continues meromorphically along paths there by
```math
            f(\theta)=\frac{H_i(\theta)}{b_i}\,
                    \frac{B_i(\xi_i)}{\vartheta_4(\xi_i)}           \tag{16}
```
with denominator omitted for the circle. Square roots are continued on the chosen lifts and $`z=0`$ is excluded. At any point on an oval the phase has a local inverse in both directions, with $`H_i`$ holomorphic nonzero. Consequently no germ reached from the exterior can continue meromorphically across an oval point, by §3, even if a theta denominator vanishes.

**No ovals.** If there is an oval core $`K_i^*`$ not contained in the other core, take a path from near the unit circle to a point of its interior outside the other core, staying in the complement of that other core. This is possible since that complement is connected. At its first hit on the oval, the other representation continues meromorphically, a contradiction. This eliminates the oval-slit case and forces equality of the two cores if both are ovals. With equal ovals, the conformal transition between the two truncated cylinders preserves the two boundaries. The imaginary part of its lift is harmonic with constant values $`0,\sigma_2`$ on the respective boundaries, hence equals $`(\sigma_2/\sigma_1)\Im\xi_1`$ by periodicity and the maximum principle. The map is affine; degree one and period $`\pi`$ force slope one, contrary to (12).

We record a fact used also in §5. If two noncircular slits agree, the two Laurent polynomials $`H_i^2Q_i^2`$ are proportional: both have the same two simple zeros in the disk and their two reciprocal conjugates outside, with the same pole orders at zero and infinity. By (5) the phase speeds are proportional and thus identical, since both lifts increase by $`\pi`$ in a half turn. This contradicts (12). Two circles also have the same speed.

**No natural boundary at the slit.** We now have slit cores. If for some noncircle $`\sigma_i=\tau_i`$, the same obstruction as for the oval holds at every regular nonzero point of its slit from either side: the local inverse is regular, the point is not an endpoint, and §3 excludes continuation. If the other chart has $`\sigma_j>\tau_j`$ or is circular with $`\sigma_j=\infty`$, it continues locally at every nonzero slit point except its own endpoints, even when approached at a regular interior point of its own slit. If both have $`\sigma_i=\tau_i<\infty`$, the slits are different by the preceding paragraph; choose a regular nonzero point on one outside the other. In either case choose a path from the outer ring approaching the selected point off both slits; this is possible since the union consists of radial segments starting at zero. The second germ continues there, a contradiction. Thus
```math
                 \sigma_i>\tau_i\quad\text{for each noncircle},
       \qquad    \sigma_i=\infty\quad\text{for any circle}.          \tag{17}
```

**Reflection at an unshared fold.** Each noncircular chart has at least one endpoint absent from the other endpoint set, since the slits cannot agree. Approach that endpoint off both slits. The other germ extends meromorphically there, by (17) and the local inverse at any regular point. Pulling back by (15) now gives an even meromorphic germ for $`f`$ about the corresponding fold $`\xi_*`$. At the first endpoint in (14), $`H_i`$ as a function of phase has a simple zero and is odd about $`\xi_*`$; at the second it is nonzero and even. This follows by taking the square root of the even germ $`H_i^2`$ with either a double zero or no zero. Thus
```math
                F_i(2\xi_*-\xi)=\pm F_i(\xi)                       \tag{18}
```
on the overlap of its strip with the reflected strip, by the meromorphic identity theorem. If $`\sigma_i<\infty`$, (18) continues $`F_i`$ across its upper line because $`\Im\xi_*=\tau_i\in(0,\sigma_i)`$. This contradicts §3 after multiplication by $`\vartheta_4`$. Hence $`\sigma_i=\infty`$.

Conjugating (18) gives the same sign at the lower fold $`\bar\xi_*`$. Composing the two reflections gives period $`4i\tau_i=2iT_i`$. We can now shift the sum (10) by this period term by term: the coefficients decay faster than any exponential, and the denominators are common. Uniqueness in (10) and (11) eliminate every nonelementary term since $`d_n^2\ne1`$. This conclusion holds in each noncircular chart.

If both charts are noncircular, $`f`$ belongs to both elementary spaces. Subtract the translations by taking the half-turn average. The normalized positive functions $`H_i`$ are proportional only when equal, proving (8). If only one chart is noncircular its $`H`$ coefficient must vanish: a circle with $`\sigma=\infty`$ extends in a local log coordinate through the first nonzero endpoint of (14), whereas the square root $`H`$ does not. The proof for nonconstant phase-speed ratio is complete.

### 5. The same phase speed with the endpoints exchanged

It remains to treat constant $`\phi'`$ in (12), necessarily one. Two circles were settled in §2. By (5) the Laurent products $`H_i^2 Q_i^2`$ are proportional, so a single circle is impossible and the two slits agree. If their endpoints match in order then (14) gives the same $`b,\psi\bmod\pi,\gamma`$, hence $`m`$. Strict increase of $`\operatorname{sn}J`$ for $`0<J<K`$ forces the same mark, excluded. In the reversed order, as in [D, §3], one has
```math
 \begin{gathered}
 H_2=Q_1,\quad Q_2=H_1,\quad \psi_2-\psi_1=\pi/2\bmod\pi,\quad
 m_1=m_2=1-b_1^2 b_2^2,\qquad \rho_1+\rho_2=1/2,\\
 \xi_2=\xi_1+c,\quad c=\pi/2\bmod\pi,\qquad
 F_2(\xi+c)=\frac{b_2}{\operatorname{dn}(\xi/\omega)} F_1(\xi).
                                                                    \tag{19}
 \end{gathered}
```
Indeed $`e_2^2=\gamma_1`$ implies $`\operatorname{sn} A_2=\operatorname{sn}J_1`$, so $`A_2=J_1`$; the axes give the phase shift by (5). The last line follows from the definition of $`F`$ and $`Q_1=\operatorname{dn}u/\sqrt D`$. The two positive index sets in (9) are disjoint: common membership would require
```math
              n/2-1+(\Gamma_{n,1}+\Gamma_{n,2})/\pi\in\mathbb Z
```
while the last summand is strictly between $`0`$ and $`1/2`$.

The issue is that §3 no longer applies, so one cannot simply continue the two series vertically. We first prove the common space finite dimensional, with Gaussian tails. Use complex coefficients for this argument. Multiplication by $`\vartheta_4`$ in (19) turns it into
```math
                    B_2(\xi+c)=c_* B_1(\xi),\qquad c_*\ne0,         \tag{20}
```
since $`\vartheta_4(\xi+c)=\vartheta_3(\xi)`$ and $`\operatorname{dn}u`$ is a constant times $`\vartheta_3(\xi)/\vartheta_4(\xi)`$. Absorb the fixed scalar, the side signs and the phases $`e^{ilc}`$ into the coefficients. In the resulting zero identity the two types of high columns are
```math
 e^{in\xi}\vartheta_3(\xi+i\alpha_n/2),\quad n\in\pm S_1;
 \qquad
 e^{il\xi}\vartheta_4(\xi+i\alpha_l/2),\quad l\in\pm S_2.             \tag{21}
```
The elementary columns have Fourier coefficients bounded by $`C e^{-c_1 k^2}`$ at frequency $`k`$, by the theta quotient formulas. Write $`\mathcal M`$ for the sum of absolute values of all coefficients, elementary ones included. It is finite and is a norm on the common solution space by uniqueness of each expansion.

A column of index $`n`$ has diagonal entry one at frequency $`n`$, vanishes at odd offsets, and has entry of modulus $`\exp(-T k^2-k\alpha_n)`$ at offset $`2k`$. Take a large absolute index $`|n|`$ from either family and look for an index $`l`$ from the other within $`\eta |n|`$, where $`\eta>0`$ is sufficiently small compared to both multiplicative gaps. There is at most one. If there is none, the equation at $`n`$ gives a bound $`C e^{-c_2 n^2}\mathcal M`$ for its coefficient. If there is one, every other high column is at distance at least $`c_3|n|`$ from **both** $`n`$ and $`l`$ by the gaps, and so contributes in total $`O(e^{-c_4 n^2}\mathcal M)`$ to the two equations. The same bound holds for the elementary contribution. The selected two-by-two matrix has diagonal one. If $`n-l=2k`$, then $`k\ne0`$ by disjointness and the product of its off-diagonal entries has modulus at most
```math
       \exp(-2T k^2+|k|(|\alpha_n|+|\alpha_l|))
                           \le \exp(-T k^2)<1                     \tag{22}
```
for large $`|n|`$. Odd difference gives zero off-diagonals. Thus the inverse is uniformly bounded, proving in all cases
```math
                 |\text{coefficient at }n|\le C e^{-c_5 n^2}\mathcal M .
                                                                    \tag{23}
```
Truncate at a fixed large index so the sum of the constants on the right over the omitted labels is less than $`1/2`$. The finite list of retained coefficients is injective on the common space by absorption, proving finite dimensionality.

Both $`F_i`$ are now meromorphic on the plane. Vertical shift
```math
       (F_1,F_2)\longmapsto (F_1(\cdot+iT),-F_2(\cdot+iT))            \tag{24}
```
preserves the common space of pairs in (19). Indeed $`\operatorname{dn}(u+2iK')=-\operatorname{dn}u`$, and (11), (23) ensure the two shifted series obey the same index and summability restrictions. Apply a nonzero annihilating polynomial of this finite-dimensional map. Uniqueness in (10) shows that any active extra index on the first side gives a root $`-d_n`$, and on the second side a root $`+d_l`$. In particular only finitely many extra labels can be active, since the $`d_n`$ tend to zero and infinity at the two tails. Now a polynomial with roots $`\pm1`$ and the finitely many active **positive** $`d_l`$ on the second side annihilates that component of every pair. It therefore annihilates the first component by (19), excluding every negative nonunit $`-d_n`$. Applying the same argument in the opposite direction leaves only elementary terms on both sides. The axes are exchanged, so $`H_1\ne H_2`$ and only translations remain. This proves (8) and the two theorems. $`\square`$

**Scope.** The measurements in Theorem A include the full directional width function. In Theorem B each scalar lower bound uses that function through the optimization (3). Neither result says that two bare perimeter values determine a table. The continuation argument controls exact simultaneous null vectors, not a uniform lower bound on the corresponding small divisors.
