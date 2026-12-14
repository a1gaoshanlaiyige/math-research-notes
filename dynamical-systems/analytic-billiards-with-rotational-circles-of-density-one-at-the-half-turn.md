# Analytic billiards with a hyperbolic diameter and rotational circles of density one at the half-turn
## Solving the reflection equation with two prescribed endpoint clocks

*Research draft. Proposed proof, not externally refereed or formally verified. No priority claim.*

> **导读**　如果一张桌子里有一系列绕相柱一周的不变圈，转数越来越接近半转，桌子一定是椭圆吗？这里给出的反例是实解析的，宽度不恒定，最长直径只有一条。甚至从任意一张非圆椭圆桌出发，都可以只改动很小一点。接近半转时，有不变圈的转数占比趋向一；这不等于有完整的叶状分解，更不等于在有理转数处有整圈周期轨。
>
> 关键是先造出精确的半转分界线。在它上面，每次反射都要使一个实参数前进固定的一步。参数的正负无穷对应直径两端，要求在这两端都能用指数坐标解析地收口。直接沿轨道求和会遇到两条周期函数障碍：光线得反射正确，而且两端的钟得走得一样。我们用两种不同的边界改动消掉这两个障碍，还能剩下无限多个形变方向。
>
> 这样，在离开分界线一点点的地方，绕行一圈所花的时间只差一个有控制的对数项。每缩小一次尺度，扭转仍在，而不规则的那部分指数变小。这解释了为什么有如此多的无理转数能留下来。

### 1. Statement

The question in [Bialy and Mironov, §9.1(3)](https://arxiv.org/pdf/2510.03790#page=17) ([ICM version](https://epubs.siam.org/doi/10.1137/25M1804078)) concerns a sequence of rotational invariant curves with rotation numbers tending to $`1/2`$. We use **rotational** in the sense of a simple essential circle in the phase cylinder, as explicitly specified in their introduction and §2. The terminology is not universal: compare the wording before [Conjecture 4.9 in the 2018 problems collection](https://pmc.ncbi.nlm.nih.gov/articles/PMC6158379/). This paper does not treat that conjecture. We additionally obtain analytic conjugacy to irrational rotations on the circles. We impose neither convex caustics nor a foliation. The convex-caustic condition makes a difference; see [Arnold and Bialy](https://arxiv.org/abs/1708.04280).

**Theorem.** Let E be any noncircular ellipse. There exist real analytic strictly positively curved **nonellipses** arbitrarily close to E, with both its reflection symmetries, with the same unique longest chord and the same endpoint curvatures. Closeness can be taken uniformly for analytic boundary parametrizations on a fixed complex neighborhood of the parameter circle, depending on E. Each table has nonconstant width and a hyperbolic diameter orbit. For each, there is a set of rotation numbers $`\mathcal A\subset(0,1/2)`$ supporting real analytic rotational invariant circles of its billiard map such that
```math
   |(1/2-d,1/2)\setminus\mathcal A|\le C d\,e^{-c/d}
   \qquad (0<d<d_0) .                                                \tag{1}
```
Here the bars mean one-dimensional Lebesgue measure of **numbers**, not area in phase space. In particular the answer to the question as stated is negative even in this class.

More explicitly, normalize the semiaxes to $`1,b`$ and set
```math
         0<e=\sqrt{1-b^2}<1,\qquad A=\operatorname{arctanh}e,
                     \qquad h=2A .
```
For all sufficiently large integers n take every $`0<\alpha<1`$ satisfying
```math
       \|k\alpha\|_{\mathbb R/\mathbb Z}\ge e^{-c_0 n} k^{-2}
       \quad(k=1,2,\ldots),\qquad 0<c_0<h/2                            \tag{2}
```
with $`c_0`$ fixed. The rotations obtained include
```math
      \rho_{n,\alpha}=\frac{n-\alpha}{1+2(n-\alpha)} .                 \tag{3}
```
The tables we produce actually have a stronger geometric feature: their upper halves have a parametrization $`Z(t)`$, from the left endpoint at $`t=-\infty`$ to the right endpoint at $`t=+\infty`$, such that
```math
                   Z(t),\ -Z(t+h),\ Z(t+2h),\ldots                    \tag{4}
```
are successive impacts for every t. At each endpoint the parametrization itself is regular analytic in the local coordinate $`\exp(-|t|)`$. In particular (4) synchronizes the flight coordinate at the two ends. There are infinitely many linearly independent normal first variations through E with this property.

**Context.** Distinguish three issues.

* A whole circle of diameters is a different, constant-width mechanism. See [Gutkin and Katok, §3.2](https://doi.org/10.1007/BF02100183) and the [withdrawal notice for arXiv:1208.0511](https://arxiv.org/abs/1208.0511); we do not invoke the withdrawn paper. A companion note, *Rotational circles approaching the half-turn need not imply an ellipse*, treats constant width and gives smooth localized edits using two mirrors. Localized edits cannot directly give analytic tables.
* [Baranzini](https://arxiv.org/abs/2508.08990) constructs smooth tables with singular invariant curves **at** rotation number $`1/2`$. We require an additional agreement of the two clocks and study other rotations. For accumulation near nonsplit separatrices and limitations of the mechanism see [Katok and Krikorian](https://arxiv.org/abs/2109.10137), Theorems A and B.
* We do not require invariant circles of periodic points at rationals approaching the half-turn. Nor do we infer any kind of global integrability from (1).

We give the analytic construction in §§2–5. Sections 6–8 include the rescaled invariant-circle argument and the passage from the section to the physical map, so no accumulation theorem or companion manuscript is required.

### 2. The reflection equation on a compactified strip

Start with
```math
                 R(t)=(\tanh t,\ b\,\operatorname{sech} t).
```
Write $`Z=(X,Y)`$, and subscripts $`+,-`$ for shifts by $`h,-h`$. Use the bilinear dot product also for complex arguments and the determinant $`U\wedge V`$ of two columns. Put
```math
  \ell=\sqrt{(Z+Z_+)\cdot(Z+Z_+)},\qquad
  v=(Z+Z_+)/\ell,\qquad B=v+v_-,\qquad F(Z)=B\cdot Z'.               \tag{5}
```
The square root is positive on the real axis for real tables. The incoming and outgoing directions at $`Z(t)`$ in (4) are $`v_-`$ and $`-v`$. For close positively curved tables the endpoints are distinct, so $`F(Z)=0`$ is precisely the reflection law. For R one has
```math
   v=(\tanh(t+A),\operatorname{sech}(t+A)),\quad
   \ell=\frac{2\cosh^2(t+A)}{\cosh t\cosh(t+h)},\quad F(R)=0 .
```

Here are the domains used in the construction. Choose $`0<\rho_0<\pi/8`$ small and $`T_0>4h+10`$ sufficiently large, both fixed. Let
```math
       \rho_0/2\le\rho\le\rho_0,\qquad T_0\le T\le T_0+1 .
```
The domain denoted by $`(\rho,T)`$ consists of the strip $`|\Im t|<\rho`$ together with two full disks $`|z|<e^{-T}`$ in the coordinates $`z=e^{-t}`$ on the right and $`z=e^t`$ on the left. Holomorphic functions on it agree on overlaps. Use the maximum of the three sup norms, written $`|\cdot|_{\rho,T}`$, and put $`|U|^1_{\rho,T}=|U|_{\rho,T}+|U'|_{\rho,T}`$ with derivative always in t. The operator on the disks is thus $`\mp z\partial_z`$. If a disk function vanishes to order j at zero, the norm bound gains a factor $`(|z|e^T)^j`$ there. On smaller domains $`(\rho-\delta,T+\delta)`$, a t derivative costs at most $`C/\delta`$ for $`0<\delta<1`$ (use complex t shifts also on the disks).

Require
```math
 \begin{gathered}
 X(-t)=-X(t),\qquad Y(-t)=Y(t),\\
 X=1-c z^2+O(z^4)\ \text{even in }z,\qquad
 Y=d_1 z+O(z^3)\ \text{odd in }z
       \quad\text{at the right end},\\
                       4c=(1+\cosh h)d_1^2 .                          \tag{6}
 \end{gathered}
```
The other end is fixed by symmetry. For R these coefficients are $`2,2b`$. Throughout §§2–5 take $`|Z-R|^1_{\rho,T}\le\eta`$, a sufficiently small fixed number. We retain real values on the real axis. The root and quotients in (5) are uniformly regular wherever their entries are available, by the ellipse formulas and smallness. Thus $`F`$ is defined on $`(\rho,T+h)`$, odd under $`t\mapsto-t`$, even in either end coordinate. The coefficient of $`z^2`$ at the right end is $`4c-(1+\cosh h)d_1^2`$; hence
```math
                  F=O(z^4)                                           \tag{7}
```
at both ends. The residual size will be $`E_Z=|F|_{\rho,T+h}`$.

For a real solution the two halves $`Z,-Z`$ join to an analytic curve: at the right tip the continuation to negative z reflects the upper arc in the horizontal axis and likewise on the left. The boundary parameter $`\theta`$ given on the upper arc by $`\cos\theta=\tanh t`$, $`\sin\theta=\operatorname{sech}t`$ uses $`z=\tan(\theta/2)`$ on the right, $`z=\cot(\theta/2)`$ on the left. Extending by reflection yields a parametrization on a fixed complex neighborhood of the circle whenever $`(\rho_0/2,T_0+1)`$ remains. Cauchy estimates give real closeness in every fixed derivative as the analytic distance tends to zero. The endpoint curvature $`2c/d_1^2=1/b^2`$ stays fixed. Near either endpoint the squared norm has a strictly negative quadratic variation in z, as for R. By uniform closeness on the complement, the only points on the unit circle are the two tips and all other points lie inside. This proves the longest-chord assertion and nonconstant width, while strict curvature and simplicity follow by closeness.

### 3. Two periodic obstructions, not just one

Let
```math
 \begin{split}
 M&=(\mathrm{Id}-v v^t)/\ell,\qquad
 m=Z'\cdot M Z'_+=\frac{(Z'\wedge v)(Z'_+\wedge v)}{\ell},\\
 b_Z&=B\cdot R,\qquad
 a_l=\frac{R\wedge v}{Z'\wedge v},\qquad
 a_r=\frac{R_+\wedge v}{Z'_+\wedge v},\qquad
 D=a_l-(a_r)_- .
 \end{split}                                                         \tag{8}
```
The subscripts l,r here denote the two ends of one edge, not shifts. For
$`W=u Z'+gR`$,
```math
 \begin{split}
 DF(Z)[W]&=(Fu)' + (b_Zg)' + P-P_-,\\
 P&=m(u_+-u+a_r g_+-a_l g).
 \end{split}                                                         \tag{9}
```
Indeed subtract $`(B\cdot W)'`$ from the derivative. The unshifted edge contributes $`Z'\cdot M W_+-Z'_+\cdot M W`$, exactly P since $`M`$ has rank one; the preceding edge contributes $`-P_-`$.

For R direct substitution gives
```math
 \begin{split}
 R'\wedge v&=b/\cosh t,\qquad R'_+\wedge v=b/\cosh(t+h),\\
 R\wedge v&=-e/\cosh(t+A),\qquad R_+\wedge v=e/\cosh(t+A),\\
 m_R&=\frac{b^2}{2\cosh^2(t+A)},\qquad
 b_R=\frac{2\cosh^2 t}{\cosh(t+A)\cosh(t-A)},\qquad
 D_R/b_R=-e/b^2 .                                                    \tag{10}
 \end{split}
```
On the strip, $`a_l,a_r,b_Z,b_Z',D`$ are bounded, differing by $`O(\eta)`$ from the ellipse values; $`b_Z`$ stays bounded away from zero. The same statements hold for the edge entries $`a_l,a_r`$ on the right disk at cutoff T, and on the left for the edge evaluated at $`t-h`$ with t in the disk. There $`m/z^2`$ is bounded and bounded away from zero; the corresponding strip bound is
$`|m(t)|\asymp e^{-2|\Re t|}`$.
All estimates include $`O(\eta)`$ control of differences after those scalings. These facts follow on a bounded middle strip directly from (10), and at the ends by dividing each wedge by z, using (6) and the uniform disk bounds. The edge ratios are even in z. For quantities involving both edges use cutoff $`T+h`$. Under $`t\mapsto-t-h`$ an edge is reflected and reversed: m is unchanged and $`a_l,a_r`$ interchange with minus signs. In particular D and $`b_Z`$ are even in t.

Use the periodization and its mean-free part
```math
 \mathcal P f(t)=\sum_{j\in\mathbb Z} f(t+jh),\qquad
 \mathcal P_0 f=\mathcal P f-\langle\mathcal P f\rangle,
 \qquad \langle w\rangle=h^{-1}\int_0^h w(t)\,dt .
```
Take an odd analytic function $`L=L_Z`$ on the strip satisfying
```math
           L_+-L=1/m,\qquad |L(t)|\le C e^{2|\Re t|}.                  \tag{11}
```
For clarity, if $`1/m=a e^{2t}+a_0+O(e^{-2t})`$ on the right, start with
```math
      L_*=\frac{a(e^{2t}-e^{-2t})}{e^{2h}-1}+\frac{a_0 t}{h}.
```
By edge reversal, $`r=1/m-((L_*)_+-L_*)`$ decays at both ends like $`e^{-2|\Re t|}`$. Add
$`\tfrac12(\sum_{j<0}r(t+jh)-\sum_{j\ge0}r(t+jh))`$
to $`L_*`$. The result is odd, by the same reversal. This construction gives $`|L_Z-L_R|\le C\eta e^{2|\Re t|}`$ since the two Laurent coefficients and the decaying remainders have that perturbation control by the disk bounds. In particular
```math
          L_R(t)=b^{-2}\left(\frac{t}{h}+
                                \frac{\sinh 2t}{2\sinh h}\right).   \tag{12}
```

Put $`f=-F`$. For a Newton step ignore $`(Fu)'`$ and first find an even g, vanishing to order at least four in the end disks, that solves
```math
 \mathcal A_Z g :=
 \begin{pmatrix}
    \mathcal P (b_Zg)'\\
    \mathcal P_0\big[L_Z(b_Zg)'+Dg\big]
 \end{pmatrix}
   =
 \begin{pmatrix}
    \mathcal P f\\
    \mathcal P_0(L_Z f)
 \end{pmatrix}.                                                      \tag{13}
```
The first row is odd and the second even and mean-free. Here is exactly why these two rows suffice. Put $`p=f-(b_Zg)'`$, so $`\mathcal Pp=0`$. Then
```math
 P(t)=-\sum_{j\ge1}p(t+jh)=\sum_{j\le0}p(t+jh),\qquad
 \phi=P/m-a_r g_+ + a_l g .                                         \tag{14}
```
The sums give $`P-P_-=p`$ and $`P(-t-h)=P(t)`$ since p is odd. The function P decays at order four at the ends, $`\phi`$ at order two. By summation by parts,
$`\mathcal P(L_Z p)=-\mathcal P(P/m)`$.
Thus $`\mathcal P\phi`$ is constant by the second row of (13); call the constant $`w_0`$. Now
```math
 u(t)=w_0/2-\sum_{j\ge0}\phi(t+jh)
      =-w_0/2+\sum_{j\ge1}\phi(t-jh)                                \tag{15}
```
satisfies $`u_+-u=\phi`$ and is odd by $`\phi(-t-h)=\phi(t)`$. This is the required tangential correction in (9).

It is important that (14)–(15) cost **no h of disk radius in t**. On the right disk at cutoff T, the first sum in (14) uses p only starting at $`t+h`$, where both edges are defined. The edge at t needed for $`\phi(t)`$ already uses only $`Z,Z_+`$. Thus $`\phi`$ and the first sum in (15) are available in the full right disk. On the left use $`P(t-h)`$ from the second sum in (14), and the second sum in (15). In both disks u is analytic even in z, having constant term $`\pm w_0/2`$. All these identities on open strips can first be used on smaller strips with bounded derivatives. We give the estimates next.

### 4. A right inverse without a width loss in the periodic equations

For $`k=0,1`$ use the norm $`H^k_\rho`$ of the restriction to horizontal lines in the strip, taking the supremum of the ordinary $`H^k`$ norms. For a periodic function use one h-period instead of the line. In the periodic case the squared norm is equivalent to
```math
 \sum_{n\in\mathbb Z}e^{2\rho|\omega_n|}
         (1+|\omega_n|)^{2k}|f_n|^2,\qquad \omega_n=2\pi n/h ,
```
by Fourier expansion and the two limiting horizontal lines. The same use of horizontal shifts will give a bounded inverse for periodization. All constants can be chosen uniformly over our closed interval of widths.

**Lemma 1.** A periodic input in $`H^k_\rho`$ has a linear lift $`\mathcal L_\rho f`$ on the line of norm at most $`C\|f\|_{H^k_\rho}`$ in the line space, with $`\mathcal P\mathcal L_\rho f=f`$. The lift preserves evenness and reality, and in each end disk already at cutoff $`T_0-2h`$ it has an even expansion in z starting in degree at least four. Its value and t derivative there are bounded by $`C|z|^4\|f\|_{H^k_\rho}`$.

*Proof.* Use
```math
 K_\rho(t)=\frac1{\cosh 2t-\cos 2\rho}
                    -\frac1{\cosh 2t+\cos 2\rho}.
```
With $`\widehat K(\omega)=\int_{\mathbb R}K(t)e^{-i\omega t}\,dt`$,
```math
 \widehat K_\rho(\omega)=
 \frac{\pi}{\sin 2\rho}
 \frac{\sinh((\pi/2-\rho)\omega)-\sinh(\rho\omega)}
      {\sinh(\pi\omega/2)}
       \ \asymp\ e^{-\rho|\omega|} .                                 \tag{16}
```
Indeed integrate the first fraction against $`e^{i\omega t}`$ on a rectangle of height $`\pi`$ with poles $`i\rho,i(\pi-\rho)`$, and substitute $`\pi/2-\rho`$ for the second. The value at zero is the limit. The strict inequality $`\rho<\pi/4`$ gives the uniform positive comparison. Take the ordinary periodic $`H^k`$ function a with coefficients $`a_n=f_n/\widehat K_\rho(\omega_n)`$. Take a fixed smooth even cutoff $`\chi`$ supported in $`[-2h,2h]`$ with $`\mathcal P\chi=1`$ (normalize a bump positive on $`[-h,h]`$ by its periodic sum). Put
```math
                 \mathcal L_\rho f=K_\rho*(\chi a).
```
On the real axis its periodization has Fourier coefficients exactly $`f_n`$, since $`\widehat{\chi a}(\omega_n)=h a_n`$. On $`\Im t=y`$, the multiplier $`e^{-y\omega}\widehat K_\rho(\omega)`$ is uniformly bounded for $`|y|<\rho`$ by (16). Plancherel proves the line bound. For the disk statements, expand the rational kernel in $`e^{\mp2t}`$ beyond the compact support: its terms of order two cancel. The chosen $`T_0`$ leaves a fixed margin also for the derivative. $`\square`$

Let $`\mathcal Y_\rho`$ be the product of the odd and the even mean-free periodic $`H^0_\rho`$ spaces. Use for g the line norm $`H^1_\rho`$ plus the suprema of $`|g|/|z|^4,|g'|/|z|^4`$ on the two disks at $`T_0`$. Require g even in t and with the even disk expansions of Lemma 1. Call this space $`\mathcal X_\rho`$.

**Lemma 2.** For each Z as above, $`\mathcal A_Z`$ has a real-preserving right inverse from $`\mathcal Y_\rho`$ to $`\mathcal X_\rho`$ with norm bounded by a fixed constant.

*Proof.* The coefficient estimates in §3 imply
```math
 \|\mathcal A_Z-\mathcal A_R\|_{\mathcal X_\rho\to\mathcal Y_\rho}
      \le C\eta,\qquad \|\mathcal A_R\|\le C .                         \tag{17}
```
In a fixed bounded middle interval one adds only a fixed number of translated $`L^2`$ bounds on each horizontal line. Outside use the disk estimates, which still leave decay of order at least two after multiplication by L. In particular (17) never differentiates L, and differentiating $`b_Z`$ uses only the available first derivatives.

We construct the inverse at R. Write $`G=b_R g`$ and
$`\Delta_2 U=U_+-2U+U_-`$.
For the given odd first component take the even periodic mean-free primitive and lift it by Lemma 1 with $`k=1`$ to obtain $`G_0`$. Its norm in $`\mathcal X_\rho`$ is bounded by the input norm. Adding $`\Delta_2 U`$ to $`G_0`$ preserves the first component. Because $`D_R/b_R`$ is constant by (10), the resulting change of the second component is
```math
   \mathcal P_0[(\Delta_2 L_R)U']
       =a_*\mathcal P_0[\sinh(2t) U'],\qquad
        a_*=\frac{\cosh 2h-1}{b^2\sinh h}>0 .                         \tag{18}
```
For the remaining even mean-free second component v use Lemma 1 with $`k=0`$ to lift $`v/a_*`$ to J. Add a multiple of $`\Delta_2\operatorname{sech}^4 t`$ to J to make $`J(0)=0`$. This costs a bounded amount since that difference is nonzero at zero and evaluation there is bounded by the interior disk estimate for holomorphic functions with bounded horizontal $`L^2`$ norm. It does not change the periodization. Take
```math
       U'=J/\sinh(2t),\qquad U(t)=-\int_t^{+\infty} U'(s)\,ds .        \tag{19}
```
There is just one possible pole in the strip, removable by the choice at zero. Division is bounded in the line $`H^0_\rho`$ norm: on a fixed interior disk use the same point estimate and Cauchy bounds, outside a smaller disk the reciprocal is bounded. The derivative is odd, hence its horizontal integral vanishes (shift to the real axis by the end bounds). Consequently U is even and decays at both ends. Its disk expansions at cutoff $`T_0-2h`$ are even starting in degree at least six by termwise integration. Its line $`H^1_\rho`$ bound follows by integrating on a fixed middle interval using Cauchy–Schwarz and using the disk estimates on the rest. Thus (18) is justified including all its index shifts. The result $`g=(G_0+\Delta_2 U)/b_R`$ has the required bounds: the shifts fit the spare disk margin, and $`1/b_R`$ is bounded with bounded derivative and regular even disk expansions. This gives a bounded right inverse $`\mathcal R`$ at R.

Finally compose $`\mathcal R`$ on the right with the inverse of $`\mathrm{Id}+(\mathcal A_Z-\mathcal A_R)\mathcal R`$ on $`\mathcal Y_\rho`$, given by a norm-convergent geometric series for small fixed $`\eta`$. $`\square`$

### 5. Newton steps preserving the tip curvature

Let $`\delta>0`$ be small with $`8\delta`$ of available margin in both $`\rho,T`$. Equations (7), (11) give a bound $`C E_Z`$ for the right side of (13) in $`\mathcal Y_\rho`$. Thus g has $`\mathcal X_\rho`$ norm at most $`C E_Z`$. On the strip of width $`\rho-\delta`$, g and its first derivative are bounded by $`C\delta^{-1} E_Z`$: use the submean inequality on disks of radius $`\delta/2`$ and the horizontal integral estimates. In the ends use the stronger disk estimates of Lemma 2. It follows on that strip that
```math
 \begin{split}
   |p(t)|&\le C\delta^{-1} E_Z e^{-4|\Re t|},\\
   |P(t)|&\le C\delta^{-1} E_Z e^{-4|\Re t|},\\
   |\phi(t)|&\le C\delta^{-1} E_Z e^{-2|\Re t|}.
 \end{split}                                                         \tag{20}
```
Here the constant can depend on $`T_0`$: (7) supplies the first estimate beyond $`T+h`$, and the two formulas for P sum toward the nearer end. In particular $`|w_0|\le C\delta^{-1}E_Z`$. At complex points of the right disk at T, the same bounds in powers of $`|z|`$ hold for $`P(t),\phi(t)`$ by the forward formulas of §3; on the left for $`P(t-h),\phi(t-h)`$. Therefore u from (15) satisfies $`|u|_{\rho-\delta,T}\le C\delta^{-1}E_Z`$, including both full disks.

Use the step
```math
      Z_{\rm new}(t)= Z(t+u(t))+g(t)R(t).                             \tag{21}
```
For small enough $`C\delta^{-2}E_Z`$ this is defined on $`(\rho-2\delta,T+2\delta)`$; on either disk the argument is $`z e^{\mp u(t)}`$. Parities are preserved. At the right tip, $`d_1`$ and c are multiplied by $`e^{-w_0/2}`$ and $`e^{-w_0}`$ respectively. The order-four correction contributes to neither. Thus (6) is preserved **exactly**. This avoids secular terms in the next obstruction equations.

With $`\rho'=\rho-8\delta,T'=T+8\delta`$ we have, for instance,
```math
 |Z_{\rm new}-Z|^1_{\rho',T'}\le C\delta^{-8}E_Z,\qquad
 |F(Z_{\rm new})|_{\rho',T'+h}\le C\delta^{-8}E_Z^2 .                 \tag{22}
```
Here are the losses explicitly. On the domain with $`2\delta`$ spent, the change is $`O(\delta^{-1} E_Z)`$ and differs from $`W=uZ'+gR`$ by $`O(\delta^{-3}E_Z^2)`$ using the first derivative bound on Z and Cauchy for its derivative along the shifts. Spending another $`\delta`$ gives first-derivative bounds with one extra inverse power. For evaluating F all entries at $`t,t\pm h`$ are present if the disk cutoff is increased by h. The algebraic map in the entries and derivatives has bounded second differentials in a fixed small neighborhood. Thus the remainder after subtracting $`DF[W]`$ is $`O(\delta^{-4}E_Z^2)`$ there. By (9), (13)–(15), the only uncancelled linear expression after adding F is $`(Fu)'`$, bounded by $`C\delta^{-2}E_Z^2`$ by Cauchy. This proves (22); identities on disks hold by continuation. No derivative estimate of a Neumann inverse on a sequence of shrinking strips was used.

Choose $`\delta_j=\delta_*2^{-j}`$ with $`16\delta_*<\min(\rho_0/2,1)`$. Starting at $`(\rho_0,T_0)`$ with sufficiently small defect and $`|Z-R|^1_{\rho_0,T_0}<\eta/2`$, (22) converges on the common smaller domains. Indeed if $`E_{j+1}\le B\,2^{8j}E_j^2`$, the quantities $`B\,2^{8(j+1)}E_j`$ square or better, so the total correction in the first norm is $`O(E_0)`$ and all smallness conditions persist. The limit solves $`F=0`$.

**Why the procedure need not return the ellipse.** Write $`S U(t)=U(t+h)`$. Choose any integer $`j\ge2`$ and set
```math
  G_*=\Delta_2\big(S+S^{-1}-2\cosh 2h\big)\operatorname{sech}^{2j}t,
            \qquad g_*=G_*/b_R .                                    \tag{23}
```
This difference polynomial is symmetric and annihilates $`1,t,e^{2t},e^{-2t}`$. By shifts under the convergent sums,
$`\mathcal P G_*=\mathcal P(L_R G_*')=0`$.
Also $`D_R/b_R`$ is constant. Hence (13) at R with $`f=0`$ is satisfied, and (14)–(15) give $`u_*`$. The functions in this construction are analytic on slightly larger domains if necessary: for these explicit data one may take a slightly wider initial strip and slightly smaller initial T in the sums. In particular
```math
       Z^{(0)}(t)=R(t+\varepsilon u_*(t))+
                                     \varepsilon g_*(t)R(t)
```
satisfies (6), is $`O(|\varepsilon|)`$ close to R in the starting norm, and has defect $`O(\varepsilon^2)`$ by (9). The total Newton correction is $`O(\varepsilon^2)`$. The first-order change of normal position is nonzero since $`R`$ is transverse to $`R'`$ on the real line and $`G_*`$ has a nonzero term of order $`z^{2j}`$ at the right tip (the multipliers in (23) there are nonzero). Different j give independent such changes. More precisely, on any fixed interior parameter interval, comparison at the same ray from the origin removes $`u_* R'`$ and keeps $`g_*R`$ to first order. No ellipse except R has both the fixed major endpoints and those endpoint curvatures. This proves all assertions about the deformed boundaries, including (4).

### 6. A first return made flat by the two clocks

We now use only the resulting analytic billiard and (4) with its analytic end coordinates. Let the positively oriented boundary parameter be $`u=\theta/(2\pi)`$ from §2, and momentum p the projection of the outgoing unit velocity onto the boundary derivative with respect to u. Let F now denote the lifted **billiard map**, with $`0<u'-u<1`$, not the reflection residual. For the chord length $`\ell_b`$, on the graph of F,
$`d\ell_b=-p\,du+p'\,du'`$,
so F preserves $`du\wedge dp`$. Its twist $`F^u_p`$ is negative: the mixed chord derivative is positive since the endpoint tangent projections perpendicular to the chord have opposite signs. Write $`C(u,p)=(u+1/2,p)`$ for the lift of the antipode and $`D=C^2`$ for the deck shift. They commute with F.

The fixed points of $`C^{-1}F`$ at the major endpoints have positions $`u_k=k/2`$ and momentum zero. By (4) the graph arc over $`(0,1/2)`$ runs from the left tip at $`u_1`$ to the right tip at $`u_0`$, with $`C^{-1}F`$ acting by $`t\mapsto t+h`$. The choice of lift follows from the strict decrease of u along this arc, by less than $`1/2`$. Its translates give all other arcs. At the left tip the arc is regular analytic in $`e^t`$ also in phase space by (5), with nonzero position derivative. The eigenvalue along it is $`e^h`$; at the right tip the parameter $`e^{-t}`$ gives $`e^{-h}`$. Thus the diameter is hyperbolic. The arcs together with their endpoints form a continuous invariant graph.

Choose canonical local coordinates near the tips, transported by C, with the local flight from chart k to chart $`k+1`$ of the form
```math
 (X,Y)\mapsto(X e^{-\varphi(I)},Y e^{\varphi(I)}),\qquad
       I=XY,\quad \varphi(0)=h,\quad
       u_X>0,\quad u_Y<0,\quad du\wedge dp=dX\wedge dY .              \tag{24}
```
The sign choice is possible since for negative twist the slope of the contracting eigenline in $`(u,p)`$ is greater than that of the expanding one. Apply the analytic hyperbolic normal form to $`C^{-1}F`$.

For completeness, here is a proof of the normal-form fact used in (24); compare [De Simoi, Kaloshin and Leguil, §2](https://arxiv.org/pdf/1905.00890#page=18). In an eigenbasis and after scaling both coordinates by the same small factor, write the germ as $`D_0+R_0`$, $`D_0=\operatorname{diag}(\lambda,\lambda^{-1})`$, temporarily with expanding component first. $`R_0`$ begins at degree two and is small in absolutely summable series norm at radius two. Seek $`\chi=\mathrm{Id}+V`$, with V beginning at degree two, without weight $`1,-1`$ in the respective components (weight of $`x^i y^j`$ is $`i-j`$), and $`N=(x l(xy),y/l(xy))`$. Solve $`\chi\circ N-D_0\chi=R_0\circ\chi`$ except at the second resonance by
```math
 l=\lambda+[R_{0,1}\circ\chi]_1/x,\qquad
 [V_a]_k=\frac{[R_{0,a}\circ\chi]_k}{l^k-(D_0)_{aa}}
                 \quad\text{at nonresonant weights}.
```
The brackets are weight projections. In the coefficient $`\ell^1`$ algebra at radius one all displayed inverse multipliers are uniformly bounded and analytic near $`l=\lambda>1`$: factor out $`l^{-k}`$ in the inverse for large positive k and use small $`l^k`$ for large negative k. Projections have summable component norms; composition on the right has a spare radius. Thus the implicit function theorem applies since at $`R_0=0`$ the derivative of the equations, left minus right, is the identity in $`(l,V)`$. As germs we now have $`(D_0+R_0)\circ\chi=\chi\circ N+(0,y f(xy))`$. A leading term $`c(xy)^j`$ of f would contribute $`\lambda(j+1)c(xy)^j`$ to the determinant at its first affected degree. But $`\det D\chi`$ and $`(\det D\chi)\circ N`$ agree in weight zero, a contradiction. Hence $`f=0`$. The invariant determinant equals a function $`J_0(xy)`$ since the other weights have invertible $`1-l^k`$. Precompose $`\chi`$ by $`(x,y g(xy))`$ with $`\int_0^{I g(I)}J_0(v)\,dv=I`$ to make it canonical, replacing $`l(I)`$ by $`l(I g(I))`$. Undo the scaling and order and orient the axes as in (24).

The separating graph in chart k has the positive Y-axis to its left and positive X-axis to its right, by convergence under backward and forward iteration respectively. In the quadrant $`X,Y>0`$ put
```math
  H=\int_0^I\varphi(v)\,dv,\qquad I=I(H),\qquad c(H)=1/\varphi(I(H)),
  \qquad s=c(H)\log Y+L_0,\quad w=-c(H)\log X+L_0.                  \tag{25}
```
Both clocks gain one per local flight, and $`dX\wedge dY=dH\wedge ds=dH\wedge dw`$. Use s at entry to the excursion along the separating arc and w on return to a tip. Choose $`L_0`$ so large that $`0\le s\le 2`$ and sufficiently small H are well inside the chart. The entrance states $`\chi_k(s,H)`$ for $`0\le s<1`$ extend analytically to overlaps and through $`H=0`$ since Y is then strictly positive.

On the lifted separating arc from chart k toward chart $`k-1`$ in the moving frame, the unstable coordinate near the first end is exactly $`Y=c_1 e^t`$, the stable one near the second end exactly $`X=c_2 e^{-t}`$, with positive constants independent of k. Indeed each is analytic with nonzero linear coefficient in that end coordinate; comparison with the local dilation in (24) kills every higher coefficient. **This is where regular clock agreement, and not just an invariant continuous graph, is used.**

For $`x=j+s`$, $`j=\lfloor x\rfloor`$, take $`\chi_{-j}(s,H)`$. After a fixed sufficiently large N flights the limiting arc is inside chart $`-j+N-1`$ on its positive X-axis, uniformly on the closed section by (4). Continue to small H, writing J for the new height and $`w_{\rm out}`$ for the exit clock there. Define
```math
     T(x,H)= j+w_{\rm out}-N+
             c(J)\log\big(I(J)/J\big).
```
The ratio has a positive removable value at zero. The functions $`T-x,J`$ are analytic across integer seams: starting in the preceding section at $`s=1`$ means starting one local flight after the next section at $`s=0`$, and the two exits differ by the same local step. They are one-periodic in x because charts are transported by C. By (25) the Jacobian determinant of $`(T,J)`$ in $`(x,H)`$ is one. The exact clock agreement gives $`w_{\rm out}=s+N+\mathrm{const}`$ at zero height. Thus for a real constant $`\nu`$,
```math
       T(x,H)=x+\nu+O(H),\qquad J(x,H)=H+O(H^2).                      \tag{26}
```
The second estimate uses $`J(x,0)=0`$ and the determinant. Both estimates are analytic on a fixed complex neighborhood, with the powers indicated.

The section modulo D has period **two** in x, not one. Its first return, with a chosen lift g on this section and number of flights m, is
```math
   g(x,H)=T(x,H)+1+c(J)\log J,\qquad
       H'=J(x,H),\qquad m=1+j-\lfloor g(x,H)\rfloor .                \tag{27}
```
Indeed, in the exit chart $`s=w+c(J)\log I(J)`$. At flight m, by continuing (24) for $`m-N`$ steps, this clock becomes $`g-1-j+m`$, just in $`[0,1)`$. The chart index is $`-j+m-1=-\lfloor g\rfloor`$. The continuing local segment fits since X decreases and Y increases only up to the range of the section. There were no earlier returns. The first step puts the entrance clock in $`[1,2)`$; for steps 2 through N the closed limiting arc misses the closed entrances, since an unstable hit could be traced back locally on that axis and would require a negative starting clock. Compactness handles small H for those finitely many steps. The remaining steps before m have negative clock.

The map $`(g,J)`$ preserves $`dH\wedge dx`$ by (26) and the shear in (27); here and below the determinant assertion is exact. It is injective on a sufficiently small collar modulo 2: the map $`(T,J)`$ is locally invertible and globally invertible onto its image near the zero circle by (26) and compactness, and the shear is invertible. It is exact for the primitive $`H\,dx`$. Indeed the difference of primitives is closed and its period on a horizontal circle tends to zero, since $`J=O(H)`$ and $`\partial_x g=1+O(H)`$ by (26)–(27). Therefore that period vanishes. In particular the image of an essential graph cannot be a disjoint essential graph.

### 7. Uniform analytic invariant circles on shrinking scales

Set
```math
    H_n=\exp[-h(2n+1+\nu)],\quad H=H_n y,\quad x=2\theta,\qquad
    \mathcal F_n(\theta,y)=(g(2\theta,H_n y)/2+n,\ J(2\theta,H_n y)/H_n).
```
On a fixed complex neighborhood of the real band $`1\le y\le e^{2h}`$, with $`\theta`$ of period one,
```math
 \mathcal F_n(\theta,y)=(\theta+\omega(y),y)+O(n H_n),\qquad
                    \omega(y)=\frac{\log y}{2h}.                      \tag{28}
```
In fact $`J/H=1+O(H)`$ there; the correction $`c(J)-1/h`$ multiplies a logarithm of size $`O(n)`$. These maps are exact for $`y\,d\theta`$ by (27) and constant rescaling.

We record the quantitative twist argument to specify which numbers are obtained. Suppose an exact real analytic map $`\mathcal F`$ differs in sup norm from the unperturbed right side of (28) by $`\epsilon`$ on this neighborhood. For $`\alpha\in(0,1)`$ with
$`\|k\alpha\|_{\mathbb R/\mathbb Z}\ge\gamma k^{-2}`$, $`0<\gamma<1`$, there is an analytic invariant graph with lifted dynamics analytically conjugate to translation by $`\alpha`$ if $`\epsilon\le c_*\gamma^4`$. Constants may depend on h and the neighborhood. The argument is included also to avoid any measure assertion about sets of constant type.

Start with $`K(t)=(t,\exp(2h\alpha))`$, $`\lambda=0`$ and solve
```math
       E(t)=\mathcal F(K(t))-K(t+\alpha)-(0,\lambda)=0 .              \tag{29}
```
K is a lift of degree one and the errors are periodic. Keep K and its derivative sufficiently close to the starting ones on the working complex strip. Let a superscript $`+`$ now mean shift by $`\alpha`$ and put
```math
   M=[K', (0,1/K_1')^t],\qquad
   (M^+)^{-1}\mathcal F'(K)M
       =\begin{pmatrix}1&a\\0&1\end{pmatrix} + O(E').
```
To see this, the first column is $`(1,0)^t+(M^+)^{-1}E'`$; the second has first entry a close to the strictly positive unperturbed twist, and determinant one fixes its other entry to within the indicated error. Cauchy estimates on a fixed spare neighborhood of the image give bounded first and second derivatives of $`\mathcal F`$. Write $`e=(M^+)^{-1}E`$. Correct K by $`M w`$ and $`\lambda`$ by $`\mu`$, using
```math
  w_2-w_2^+ - (K_1')^+\mu=-e_2,\qquad
  w_1-w_1^++a w_2=-e_1 .                                             \tag{30}
```
Set $`\mu=\int_0^1 e_2(t)\,dt`$, solve the first equation up to the mean, then choose that mean to make the second equation solvable, since $`\int_0^1 a`$ stays bounded away from zero. Take $`w_1`$ of mean zero. Each mean-free inverse of $`f-f^+`$ costs $`C\gamma^{-1}\delta^{-3}`$ on losing strip width $`\delta`$: divide Fourier coefficients by $`1-e^{2\pi i k\alpha}`$ and sum $`k^2 e^{-2\pi k\delta}`$ over positive k and the reflected modes. Hence with a loss of $`4\delta`$,
```math
 \|\Delta K\|+\|(\Delta K)'\|+|\mu|
          \le C\gamma^{-2}\delta^{-7}\|E\|,\qquad
 \|E_{\rm new}\|\le C\gamma^{-4}\delta^{-14}\|E\|^2 .                 \tag{31}
```
The second estimate uses the product of $`E'`$ with w and the ordinary quadratic Taylor remainder; the first factor $`E'`$ costs at most $`C\delta^{-1}\|E\|`$. With $`\delta_j=\delta_*2^{-j}`$ of sufficiently small fixed initial size, the iteration for $`\|E\|/\gamma^4`$ converges as in (22), preserving the required closeness, for sufficiently small $`c_*`$. This proves (29) on a fixed smaller strip. The resulting graph and its image differ by a vertical translation $`\lambda`$. Exactness makes the integrals of $`y\,d\theta`$ equal and therefore $`\lambda=0`$. The first component $`K_1`$ is a real analytic diffeomorphism of degree one, proving the assertion.

For (28) the threshold holds for all large n with $`\gamma=e^{-c_0 n}`$ since $`4c_0<2h`$. In the coordinates (27) this gives a graph $`H=\Gamma(x)`$, of period two and positive. On it write $`g(x)=g(x,\Gamma(x))`$. The conjugacy supplies a real analytic increasing diffeomorphism U of the line with
```math
     U(x+2)=U(x)+2,\qquad U(g(x))=U(x)-2(n-\alpha),\qquad
                         J(x,\Gamma(x))=\Gamma(g(x)).                 \tag{32}
```
Here the integer n in (28) is removed before multiplying by two.

### 8. From the section back to the billiard

Use lifts throughout. Put
```math
 Z_s(x)=\chi_{-j}(x-j,\Gamma(x)),\qquad
 \Theta(x)=F^j Z_s(x),\qquad j=\lfloor x\rfloor .
```
The section has $`Z_s(x+2)=D^{-1}Z_s(x)`$ and is injective modulo 2 downstairs. The curve $`\Theta`$ is analytic and immersed: at the seams use
$`F\chi_{-j-1}(s,H)=\chi_{-j}(s+1,H)`$
on overlaps; local coordinates are nonsingular and the section is a graph in them. By the flight and chart counts in (27),
```math
 F^{m(x)} Z_s(x)=Z_s(g(x)),\qquad
 \Theta(g(x))=F\Theta(x),\qquad
 \Theta(x+2)=D^{-1}F^2\Theta(x).
```
Thus for $`B(x)=g^2(x)-2`$ (with $`g^2`$ denoting iteration),
```math
               \Theta(B(x))=D\Theta(x),\qquad
            U(B(x))=U(x)-4(n-\alpha)-2.                             \tag{33}
```
No other identifications occur on the cylinder. Indeed if $`\Theta(x),\Theta(y)`$ agree there, take $`j=\lfloor x\rfloor\ge k=\lfloor y\rfloor`$ by exchange. Then $`F^{j-k} Z_s(x)`$ is the section point $`Z_s(y)`$ downstairs. By first return there are integers $`a\ge0,l`$ with
```math
 y=g^a(x)+2l,\qquad
 j-k=\sum_{i=0}^{a-1} m(g^i(x))=a+j-\lfloor g^a(x)\rfloor .
```
Substituting $`k=\lfloor g^a(x)\rfloor+2l`$ gives $`2l=-a`$, so $`y=B^{a/2}(x)`$. The quotient by B is a circle by (33), and $`\Theta`$ embeds it downstairs with precisely one positive deck shift. In its analytic coordinate $`-U(x)/(4(n-\alpha)+2)`$ the lifted billiard advances by (3). These are genuine rotational invariant circles, not circles for an iterate or for a symmetry quotient.

Finally the set discarded by (2) in each $`\alpha`$ interval has measure at most $`2e^{-c_0 n}\sum_{k\ge1} k^{-2}`$. The maps in (3) have derivative in absolute value $`[1+2(n-\alpha)]^{-2}`$ and concatenate the intervals for consecutive n up to endpoints. To meet $`(1/2-d,1/2)`$ requires $`n>1/(4d)-1/2`$. Summing the exceptional measures with these derivative bounds proves (1), taking for $`\mathcal A`$ the union of the images of the retained sets. This finishes the proof. $`\square`$
