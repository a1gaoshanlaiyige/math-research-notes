# A thin marked spectrum for every noncircular ellipse
## A sparse sequence of stars and finitely many one-sided tests, without symmetry

*Research draft. Candidate proof, not externally reviewed or formally verified. The principal external classification used here is Theorem 1.4 of Huang's preprint [H]. No priority claim.*

> **导读**　想从内接多边形的最长周长认出一张椭圆桌。先挑任意无穷多个奇数边数，只看绕得最紧的星形，要求它们与椭圆相等。还需要多少补充信息？
>
> 对任意固定的非圆椭圆，只需在事先指定的任意开区间里挑有限个绕数比，要求相应的最长周长**不超过**椭圆。也能把补充题目全换成边数很大的普通偶边形。结论是局部的，桌子不需要任何对称，但要有预先给定的解析带宽和上界。有限个数是存在性结论，没有给出可用的清单。
>
> 关键不在于多读了几个数，而在于这些数能排除怎样的形变。把一个多边形对应的线性平均写成复圆环上的正平均后，危险的负方向只会影响有限维量级的低频。高频则要付出严格的导数平方代价。由此无需预设正规化后的极限形变仍然实解析。还有一个略反直觉的现象：补充测试甚至可以全用偶数边形，虽然它们的一阶变化完全看不到对径点变号的形变。

### 1. Statements

Use semiaxes $`1,b`$ with $`0<b<1`$, eccentricity $`e=\sqrt{1-b^2}`$, and the support of the ellipse
```math
  h_0(x)=\sqrt{\cos^2 x+b^2\sin^2 x},\qquad n_x=(\cos x,\sin x).
```
Take a real support function h such that, after placement, $`h-h_0`$ is holomorphic with bound $`M<\infty`$ on $`|\Im x|<R`$, where **any** $`R>0`$ is allowed, and sufficiently small in real supremum norm. The smallness threshold can depend on the ellipse, the test family, R and M. All curves in a sufficiently small such neighborhood are strictly convex with positive curvature.

For a reduced $`0<p/q<1/2`$ define $`L_{p/q}`$ as the greatest Euclidean perimeter among inscribed q-gons of winding p, using consecutive lifted normal increments in $`[0,2\pi]`$. Repetitions are allowed. Put
```math
 D_\rho=L_\rho(h)-L_\rho(h_0),\qquad
 \rho_q^-=\frac{q-1}{2q}\quad(q\ge3\ {\rm odd}),\qquad
 d_1=\inf_{\alpha,c}\|h(\cdot-\alpha)-h_0-c\cdot n_\cdot\|_{H^1(\mathbb S^1)}.
```
Here $`\alpha\in\mathbb R`$ and $`c\in\mathbb R^2`$; $`d_1`$ vanishes exactly on congruent copies of the ellipse.

**Theorem A.** Fix a nonempty open interval $`I\subset(0,1/2)`$. There are a finite set $`P\subset I\cap\mathbb Q`$ and $`c_*>0`$ depending only on the ellipse and I such that
```math
                  \max_{\rho\in P}D_\rho\ \ge\ c_* d_1^2              \tag{1}
```
if the tables have the same diameter length and formally symplectically conjugate two-step return germs at their longest diameters. The latter orbits are unique modulo shift and hyperbolic in our neighborhood.

**Corollary B.** Suppose on **any unbounded subsequence** of odd q,
```math
       D_{\rho_q^-}=O_A(\exp(-Aq))\qquad\text{for every }A>0.          \tag{2}
```
Then (1) holds with the fixed tests of Theorem A. Thus (2) and $`D_\rho\le0`$ on P force congruence. One may require all supplementary rotations to be arbitrarily close to $`1/2`$. No rational caustic of the competitor is assumed.

Indeed $`L_{\rho_q^-}/q`$ tends to the diameter: alternate the two tips and allow one repeated vertex. Use [F, Theorem 1] with the central rational $`1/2`$, reversing the right neighbors. The analytic case requires uniqueness of the maximizing hyperbolic central orbit, not uniqueness or transversality of its connecting orbits. It gives the germ hypothesis. The constants in (2) need not be uniform over tables.

**Theorem C (even supplements).** Theorem A holds also with P a finite subset of **either** family below, in place of $`I\cap\mathbb Q`$. Use any fixed cutoff $`Q\ge4`$ and any fixed unbounded subsets specified in each family.

1. Ordinary polygons $`1/q`$ for every even $`q\ge Q`$, together with $`(2n-1)/(4n)`$ for n in any unbounded subset of the positive integers. All these supplementary tests have even denominators.
2. The same ordinary polygons together with $`\rho_q^-`$ for q in any unbounded set of odd integers at least three.

Consequently, in the first case one may take (2) and **only finitely many even-denominator upper tests**. In the second case, if an arbitrarily sparse prescribed sequence of highest odd stars agrees **exactly**, only finitely many **ordinary even** upper tests with $`q\ge Q`$ are needed. For this last statement the finite list and neighborhood may depend on the prescribed sequence. The family in each case allows replacing the ordinary polygons by the fractions $`p_q/q`$ with positive integers $`p_q=o(\sqrt q)`$ as q runs through the even integers, restricted to a sufficiently large tail and reduced before measurement.

We do **not** claim a finite test from lengths alone: the common germ or the infinite condition (2) matters. Nor do we show here that no supplementary tests are needed at large eccentricity. At small eccentricity the latter improvement is in [J].

**Context and precise inputs.** Equality of maximal marked lengths throughout an interval is substantially more information than the finite one-sided tests here: equality throughout can supply differentiability of the Mather function and hence invariant curves. See [Kaloshin–Sorrentino, pp. 324–325](https://annals.math.princeton.edu/wp-content/uploads/annals-v188-n1-p06-p.pdf#page=10) and [Bialy, §8](https://www.mdpi.com/1099-4300/24/11/1600). [Fierobe–Kaloshin–Sorrentino](https://doi.org/10.1007/s00039-026-00760-2) study deformation rigidity under dihedral symmetry. Our reference is a specified ellipse, not an arbitrary nearby table. We use the following results:

* [H] [Guan Huang, *Interior caustics and rigidity near noncircular ellipses*, v3](https://arxiv.org/pdf/2610.24848v3), Theorem 1.4: constant rational orbit sums of an $`L^2`$ graph velocity throughout an open rotation interval imply tangency to the family of ellipses. This linear classification, not the nonlinear caustic theorems 1.2 or 12.2, is the external input.
* [F] [*A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1, only for passing from (2) to the germ.
* [A] [*A complex annulus from the diameter germ of an elliptic billiard*](a-complex-annulus-from-the-diameter-germ-of-an-elliptic-billiard.md), Theorem A, §§2–6.
* [C] [*A coercive real and complex energy for an ellipse of small eccentricity*](a-coercive-real-and-complex-energy-for-an-ellipse-of-small-eccentricity.md), §§1–3, only the exact resolvent formulas and estimates, **not** the small-eccentricity theorem.
* [J] [*A sparse family of maximal stars identifies a slightly eccentric ellipse*](a-sparse-family-of-maximal-stars-identifies-a-slightly-eccentric-ellipse.md), §4 Lemma 1 and the calculation of §5, both before the small-eccentricity restriction.
* [S] [*A sparse star spectrum detects analytic deformations of an ellipse*](a-sparse-star-spectrum-detects-analytic-deformations-of-an-ellipse.md), §§2–4, with its contour lemma needed only in Theorem C.

### 2. A measured linear average

Write
```math
 x(\phi)=\arg(b\cos\phi,\sin\phi),\qquad
 D(\phi)=b^2+e^2\sin^2\phi,\qquad x_\phi=b/D.
```
Use elliptic **parameter**, not modulus. At a fixed rotation $`\rho=p/q`$, use the real confocal parameter $`0<\lambda_\rho<b`$ and
```math
 m=\frac{e^2}{1-\lambda_\rho^2},\qquad K_m=K(m),\qquad
 \rho=\frac{F(\arcsin(\lambda_\rho/b)\mid m)}{2K_m},\qquad
 \theta_m(\phi)=\frac{\pi}{2K_m} F(\phi+\pi/2\mid m).
```
Here F and K are the incomplete and complete elliptic integrals of the first kind. The maximizing reference polygons are the confocal family obtained by adding $`2\pi\rho`$ in $`\theta_m`$, by [S, §2]. Write $`\mathcal T`$ for this step on x and $`d\mu=d\theta_m/(2\pi)`$. At a vertex the incoming minus outgoing unit chord directions equal $`2S_\rho n_x`$ with $`S_\rho=\lambda_\rho/\sqrt D`$. At departure and arrival the same edge has tangential components $`C_\rho=\sqrt{1-S_\rho^2}`$ at their respective normals.

For a support difference f put
```math
 \begin{aligned}
 \mathcal D_\rho f&=(1+\mathcal T)(S_\rho f')+
                             (1-\mathcal T)(C_\rho f),\\
 M_m(f)&=\frac12\int_0^{2\pi}
     \frac{f(x(\phi))}{\sqrt D\sqrt{1-m\cos^2\phi}}\,d\phi .
 \end{aligned}                                                       \tag{3}
```
The step acts by pullback; primes here are x derivatives. For a competitor of diameter 2 with support $`h_0+f`$, testing at the reference normals and projecting onto the reference chord directions gives, at **each** phase,
```math
 D_\rho\ge 2\lambda_\rho\sum_{j=0}^{q-1}
       (f/\sqrt D)(x_j)+\tfrac14\sum_{j=0}^{q-1}
                         |\mathcal D_\rho f(x_j)|^2 .                 \tag{4}
```
In this usage $`D`$ at $`x_j`$ is evaluated at the corresponding $`\phi_j`$. Indeed a displacement of contact is $`f n+f'\partial_x n`$. Taking the determinant of each new chord with the reference unit direction gives $`\mathcal D_\rho f`$ up to sign, and length minus projection dominates the squared determinant divided by twice the diameter. The remaining linear terms collect at vertices. This argument works also for even denominator and any Euclidean placement. Averaging yields
```math
 \frac{D_\rho}{q}\ge\frac{\lambda_\rho}{K_m}M_m(f)
                     +\frac14\|\mathcal D_\rho f\|_{L^2(d\mu)}^2 .      \tag{5}
```

For describing the annuli use $`0<s<1`$ and
```math
 K=K(s),\quad k=2K/\pi,\quad \lambda=\sqrt{b^2+e^2s},\quad
 B=F(\arcsin e\mid1-s),\quad T=B/k,\qquad d\mathcal I/ds=eK/\pi .
```
Here $`\mathcal I`$ is the action variable I of [A]. On the upper trace of its reference annulus write $`\alpha=x+i y`$ where
```math
 \sin\varphi=\sqrt s\,\operatorname{sn}(k\tau\mid s),\quad
 |\varphi|<\pi/2,\quad x=x(\varphi),\qquad
 \cosh y=\frac\lambda{\sqrt D},\quad
 \sinh y=\frac{e\sqrt s\,\operatorname{cn}(k\tau\mid s)}{\sqrt D}.
```
The lower trace is conjugate. Brackets denote the normalized circle mean in $`\tau`$. For any f set
```math
 F_f(s)=\langle [f(x)+f(x+\pi)]\cosh y\rangle,\qquad
 l_m(s)=\frac{K}{\pi\lambda(1-m+ms)\sqrt{1-s}}.
```
Then
```math
                         M_m(f)=\int_0^1 l_m(s) F_f(s)\,ds .          \tag{6}
```
Both sides see only the part even under antipodes and $`x\mapsto-x`$. Use [A, (15)] or change variable $`u=\sin\varphi`$ in the mean. The factor $`\lambda/K`$ in that formula cancels, and at each $`|u|<1`$ the remaining integral is
```math
 \frac1\pi\int_{u^2}^1
 \frac{ds}{(1-m+ms)\sqrt{1-s}\sqrt{s-u^2}}
       =\frac1{\sqrt{1-m+m u^2}},
```
by the arcsine substitution. Unlike the limiting weight of [J], $`l_m`$ is integrable at **both** ends.

### 3. The skew form is positive modulo a compact error

Call a variation $`\omega`$ **skew** if it is $`\pi`$-periodic and odd under $`x\mapsto-x`$. We first take smooth real variations. For the reference annulus the functional of [A, (6)] is
```math
 \mathcal V_{f,T}(\alpha)=
    \sum_{\sigma=\pm1}\left\langle f_\sigma(\Re\alpha_\sigma)
                                \cosh(\Im\alpha_\sigma)\right\rangle,
 \qquad f_+=f,\quad f_-(x)=f(x+\pi).
```
Angle variations are holomorphic traces on $`|\Im z|\le T`$, of period $`2\pi`$, real in the sense $`Z(\pi-\bar z)=\overline{Z(z)}`$, completed in the two boundary $`L^2`$ norms. Let $`Q_s`$ be the angle Hessian for $`h_0`$ at the reference. Its exceptional sector has signs $`(+,-)`$ under $`Z(z)\mapsto\overline{Z(\bar z)}`$, $`Z(z)\mapsto-\overline{Z(-\bar z)}`$, respectively. By [A, Lemma 2] the Hessian is invertible for $`s>0`$, positive off this sector, and its inverse on the sector is bounded uniformly on compact subsets of $`[0,1)`$ including zero. The response to $`\omega`$ is in this sector:
```math
 Q_s[B_\omega,Z]=-D\mathcal V_{\omega,T}(\alpha)Z,\qquad
 \mathcal C_s(\omega)=\tfrac12 Q_s[B_\omega,B_\omega],\qquad
 \mathfrak C_m(\omega)=\int_0^1 l_m(s)\mathcal C_s(\omega)\,ds .
```
Here D before a functional denotes angle differential.

**Lemma 1.** For every fixed $`0<e<1`$ and $`0<m<1`$, there are constants $`c>0,C<\infty`$ such that
```math
 |\mathcal C_s(\omega)|\le C\|\omega\|_{C^1}^2\quad(0<s<1),\qquad
 \mathfrak C_m(\omega)\ \ge\
                c\|\omega\|_{H^1}^2-C\|\omega\|_\infty^2 .            \tag{7}
```
In particular an $`H^1`$-bounded sequence converging uniformly to zero cannot have a strictly negative upper limit for the form. No vanishing of $`\omega'(0)`$ is required.

*Proof.* On a quarter period use
```math
 \begin{gathered}
 0\le\varphi\le\varphi_*=\arcsin\sqrt s,\qquad
 u=\sin\varphi,\qquad r=\sqrt{s-u^2},\qquad
 d\xi=d\varphi/r,\quad 0\le\xi\le K,\\
 W(\varphi)=b\omega(x(\varphi))/\sqrt D,\qquad R_0=h_0+h_0''=D^{3/2}/b.
 \end{gathered}
```
W vanishes at both ends of the **full** angle interval $`[0,\pi/2]`$ and extends oddly through 0. Its $`H^1`$ and supremum norms on this interval are equivalent to those of $`\omega`$ on the circle. In $`\xi`$ extend W oddly about 0 and evenly about K. Let
```math
 E_s(W)=\sum_{n\ne0}|n|\coth(T|n|)|W_{s,n}|^2
```
with normalized Fourier coefficients in $`\xi/k`$. By [J, Lemma 1],
```math
 \begin{aligned}
 \mathcal C_s(\omega)
    &=\mathcal L_s(\omega)-\frac{\pi}{eKb^2}\partial_s(\lambda^2 E_s(W)),\\
 \mathcal L_s(\omega)
    &=\left\langle\frac{\omega'(x)^2\cosh y}{R_0(x)}
                     +\frac{\omega(x)^2\sinh^2 y}{R_0(x)\cosh y}\right\rangle .
 \end{aligned}                                                       \tag{8}
```
The sign of W compared with [J] is immaterial in this quadratic formula. In the remainder of this proof primes on W and other functions of $`\varphi`$ are angle derivatives in $`\varphi`$. On the quarter period,
```math
 \mathcal L_s(\omega)\ge\frac{\lambda}{K b^3}
       \int_0^K D\left(W'+\frac{D_\varphi}{2D}W\right)^2d\xi .        \tag{9}
```
This uses $`x_\varphi=b/D`$. Consequently
$`\int_0^1 l_m\mathcal L_s\,ds\ge c_0\|W'\|_2^2-C_0\|W\|_\infty^2`$
by the integral in (6); the unmarked norm here uses $`d\varphi`$. A corresponding upper bound holds with a plus sign.

We give the terminal estimate in detail. In [C, (3),(4)] take
```math
 \begin{gathered}
 \mu_j=(\pi j/B)^2,\quad z_j=\mu_j(-\partial_\xi^2+\mu_j)^{-1}W,\quad
 v_j=W-z_j,\quad
 Z_j=\int_0^K (r^2 v_j'^2+\mu_j v_j^2)\,d\xi,\\
 E_s(W)=\frac2\pi\left[B^{-1}\int_0^K W^2d\xi
       +\frac B3\int_0^K r^2 W'^2d\xi
       -2B\sum_{j\ge1}\frac{Z_j}{(\pi j)^2}\right],\\
 \dot Z_j=\int_0^K\left[\frac12 v_j'^2+
       \frac{3r^2z_j''^2+\cos(2\varphi)z_j'^2}{2\mu_j}
                                -\dot\mu_j v_j^2\right]d\xi .        \tag{10}
 \end{gathered}
```
The inverse uses Dirichlet data at zero and Neumann data at K, and dots denote s derivatives. The exact identities hold for all e. For $`s\ge1/2`$, $`B\le K(1/2)\le\pi/\sqrt2`$, so $`\sqrt{\mu_j}\ge\sqrt2`$. The first and last bounds of [C, (7)] still apply in this range:
```math
 \int_0^K(z_j'^2+\mu_j^{-1} r^2z_j''^2)d\xi\le C\int_0^K W'^2d\xi,
 \qquad 0\le Z_j\le\int_0^K r^2 W'^2d\xi .
```
Indeed the first estimate there used $`a=\sqrt{\mu_j}\ge4`$ to retain exponential decay after multiplication of the resolvent kernel by the ratio of the two r's. In the proof there the bound before absorbing polynomial factors is
$`Ca(1+a|x-y|)\exp(-(a-1)|x-y|)`$, also for the x derivative divided by a. Here x and y are interval coordinates. Since $`(a-1)/a\ge1-1/\sqrt2`$, this still bounds both integrals of the kernel uniformly. The last estimate is just Cauchy–Schwarz applied to $`Z_j=\int r^2W'v_j'd\xi`$. In particular differentiation in (10) is justified by local uniform convergence. Also $`|\dot\mu_j|\le C\mu_j`$ on this interval. The derivative of $`\int r^2 W'^2d\xi`$ is $`\frac12\int W'^2d\xi`$. For $`P(s)=\int W^2d\xi`$, the substitution $`\sin\varphi=\sqrt s\sin\beta`$ gives
```math
 \dot P(s)=\frac1{2s}\int_0^K
          \big[\tan\varphi\,(W^2)'+\tan^2\varphi\,W^2\big]\,d\xi .       \tag{11}
```
Its absolute value is at most $`CK\|W\|_{C^1}^2`$ by vanishing at $`\pi/2`$. These facts give the first bound of (7) near one. Away from one use the bounded inverse in the exceptional sector directly, giving on $`[0,s_1]`$, $`s_1<1`$,
```math
       |\mathcal C_s(\omega)|\le
          \frac{C_{s_1}}K\int_0^K(W'^2+W^2)\,d\xi .                  \tag{12}
```

For a one-sided estimate in (10), minimize
$`(W'-z_j')^2-\mu_j^{-1}z_j'^2`$ in $`z_j'`$. The result is $`-W'^2/(\mu_j-1)`$. Thus for $`s\ge1/2`$,
```math
 \begin{aligned}
 \partial_s(\lambda^2E_s)
    &\le \frac2\pi\partial_s(\lambda^2 B^{-1}P)
       +\frac{\lambda^2}{\pi} C_B\int_0^K W'^2 d\xi
                                +C\int_0^K r^2 W'^2d\xi ,\\
 C_B&=\frac B3+2B\sum_{j\ge1}\frac1{(\pi j)^2(\mu_j-1)}
           \ \le\ \frac B{3(1-B^2/\pi^2)}.                          \tag{13}
 \end{aligned}
```
Indeed all terms with derivatives of coefficients of the last two terms of $`E_s`$, and the $`\dot\mu_j`$ terms, are covered by the last integral. The inequality for $`C_B`$ uses $`\sum(\pi j)^{-2}=1/6`$.

Let $`\chi`$ be a smooth cutoff in $`1-2\delta<s\le1`$, valued in $`[0,1]`$ and equal to one for $`s\ge1-\delta`$, where $`\delta>0`$ will be small. Inserting the P term of (13) into (8) and integrating with $`\chi l_m`$ costs at most $`C_\delta\|W\|_\infty^2`$. For the differentiated P this needs cancellation. By (11) the integral is a fixed multiple of
```math
 \int_0^{\pi/2} J(u^2)
       [\tan\varphi\,(W^2)'+\tan^2\varphi\,W^2]\,d\varphi,\qquad
 J(z)=\int_z^1\frac{H(s)\,ds}{\sqrt{(1-s)(s-z)}},
```
with H smooth up to one and vanishing near zero, including the cutoff. Hence J is smooth by $`s=z+(1-z)y`$. Integrate by parts: the coefficient becomes $`-J(u^2)-2u^2J'(u^2)`$, with no boundary term by the two zeros of W. The term without differentiation of P is bounded directly by (6). The last integral of (13) costs at most $`C\sqrt\delta\|W'\|_2^2`$, since $`r\le1`$ and the s integration after canceling K uses at most $`C\,ds/\sqrt{1-s}`$.

For the middle term of (13) the ratio to the leading coefficient of (9) is
```math
              \frac{\lambda b C_B}{eD}.
```
At $`s=u^2=1`$ it is at most $`4b\arcsin(e)/(9e)\le4/9`$ since $`\tan(\arcsin e)\ge\arcsin e`$. Thus there is a **fixed** neighborhood of the minor tip $`u=1`$ on which the ratio is below $`3/5`$ for all sufficiently small $`\delta`$ on the support of $`\chi`$. There one can pay this term with $`3/4`$ of (9) and a bounded multiple of $`K^{-1}\int W^2d\xi`$, by completing the square. Off that neighborhood $`r`$ is bounded below on the terminal interval, so the cost is again $`C\sqrt\delta\|W'\|_2^2`$. We have proved
```math
 \int\chi l_m\mathcal C_s\,ds\ge
   \tfrac14\int\chi l_m\mathcal L_s\,ds
             -C\sqrt\delta\|W'\|_2^2-C_\delta\|W\|_\infty^2 .          \tag{14}
```

For a cutoff supported on $`s\le2\delta`$ use (12) and the corresponding bound for $`\mathcal L_s`$. The cost of both terms is at most $`C\sqrt\delta(\|W'\|_2^2+\|W\|_\infty^2)`$, since $`\int_{u^2}^{2\delta}(s-u^2)^{-1/2}ds\le C\sqrt\delta`$ when the interval is nonempty. Use a smooth nonnegative partition of unity with these two cutoffs and a compactly supported interior term. For the interior term integrate the derivative in (8) by parts in s. On that compact interval
```math
 E_s\le C_\delta\|W\|_\infty\|W\|_{H^1},
```
by Cauchy–Schwarz in the Fourier sum, $`|\partial_\xi W|=r|W'|`$ and $`K,T`$ bounded above and below. Thus the interior loss can be bounded by $`\sqrt\delta\|W'\|_2^2+C'_\delta\|W\|_\infty^2`$ after integration. Combining with (14) leaves at least one quarter of the full integrated local term up to the stated errors. Choose $`\delta`$ small using $`c_0`$ after (9). This proves (7). $`\square`$

### 4. Retaining the opposite sector and changing the gauge

Align the longest diameter tips at $`(\pm1,0)`$. Write
```math
 v=h-h_0=v_0+w+a,\qquad a(x)=(v(x)-v(x+\pi))/2,
```
where $`v_0,w`$ are the even and odd parts under reflection of the antipodally even component. Thus w is skew. Each of these three variations vanishes together with its first derivative at both tips. By [A, (1) and Theorem A], with $`\varepsilon=\|v\|_\infty>0`$ and $`L=1+|\log\varepsilon|`$,
```math
 \|v\|_{C^j}\le C_j\varepsilon L^j,\qquad
 \|v_0\|_{C^j}\le C_{j,\delta}\varepsilon^{2-\delta}                  \tag{15}
```
for every fixed j and $`\delta>0`$. Alignment preserves a uniform strip bound after a fixed reduction of R by [A, §1].

On the subspace of angle traces with $`Z(\bar z)=-\overline{Z(z)}`$ put
```math
        R_s(a)=\|D\mathcal V_{a,T}(\alpha)\|_* ,
```
the norm dual to the trace norm on this subspace. These are the two sectors with first sign negative; their sum is called opposite. For each closed nontrivial interval $`J\subset(0,1)`$ and fixed m in (3), there are $`c_J>0`$, $`\kappa>0`$ with
```math
        M_m(v)\ge\mathfrak C_m(w)+c_J\int_J R_s(a)^2ds
                                 -C_J\varepsilon^{2+\kappa}.           \tag{16}
```
To see this, let $`B^h`$ be the displacement of the continued stationary angle in [A]. For $`\ell=1/16`$ take $`\gamma>0`$ small enough there. On $`0<s\le1-\varepsilon^\gamma`$,
```math
 \|B^h\|_\infty\le C\varepsilon^{1-\ell},\qquad
 F_v=\tfrac12 Q_s[B^h,B^h]+O(\varepsilon^{3-3\ell}),\qquad
 \|(B^h)_{+,-}-B_w\|_2\le C\varepsilon^{2-2\ell}.
```
These are [A, §6] and [J, (15)]: on the initial interval the last estimate uses only the uniformly invertible exceptional block; on the rest use [A, Lemma 1] reducing $`\gamma`$ to absorb its finite power loss. No small-eccentricity theorem enters here. The Hessian is bounded uniformly, positive off the exceptional sector, and uniformly positive on the opposite sector over J. On J stationarity gives
$`R_s(a)\le C_J\|(B^h)_{\rm opp}\|_2+C_J\varepsilon^{2-2\ell}`$
since only the opposite part a contributes to this differential there. It follows that
```math
 F_v\ge\mathcal C_s(w)+c_J{\bf1}_J R_s(a)^2-C_J\varepsilon^{3-3\ell}.
```
Integrate by (6). On the omitted terminal interval $`|F_v|\le C\|v_0\|_\infty`$ and $`|\mathcal C_s(w)|\le C\varepsilon^2 L^2`$ by Lemma 1. Its weight is $`O(\varepsilon^{\gamma/2}L)`$ by the logarithmic bound for K. In (15) use $`\delta=\gamma/4`$. This gives (16), e.g. with $`\gamma<1`$ and $`\kappa=\gamma/8`$.

Now project v in $`H^1`$ onto the infinitesimal rigid motions:
```math
 v=\alpha_0 h_0'+\ell_0+f,\qquad \ell_0=c\cdot n_x,\qquad
 f=v_0+\omega+a^\circ,\quad
 \omega=w-\alpha_0 h_0',\quad a^\circ=a-\ell_0,\quad t=\|f\|_{H^1}.
```
By integrating by parts against these fixed modes, $`|\alpha_0|+|c|\le C\varepsilon`$. For the actual reorientation use
```math
 f^\sharp=h(\cdot-\alpha_0)-h_0-\ell_0,\qquad
 \|f^\sharp-f\|_{H^1}\le C\varepsilon^2L^2,\qquad
              t\ge c_0\varepsilon/L .                              \tag{17}
```
The first bound follows by Taylor expansion and (15). For the second, $`\|f''\|_\infty\le C\varepsilon L^2`$ implies
$`\|f'\|_\infty\le C(t+t^{2/3}(\varepsilon L^2)^{1/3})`$
by estimating the length on which its absolute maximum drops by at most half. At the two tips, the values of f control the cosine coefficient of $`\ell_0`$, and its derivatives control both the sine coefficient and $`\alpha_0`$ since $`h_0''(0)=h_0''(\pi)=-e^2`$. Now $`\varepsilon\le C(t+\|f'\|_\infty)`$ gives the bound.

Crucially (16) gives
```math
 M_m(f^\sharp)\ge\mathfrak C_m(\omega)+c_J\int_J R_s(a^\circ)^2ds
                                         -C_J\varepsilon^{2+\kappa}.  \tag{18}
```
Indeed translation has zero functional and differential on every holomorphic angle: the opposite support terms are the real parts of opposite means of the same holomorphic function. The response to $`h_0'`$ is the constant $`-1`$, since differentiating in the constant real angle direction replaces each support by its derivative. Thus
```math
 \mathcal C_s(w-\alpha_0 h_0')
   =\mathcal C_s(w)-\alpha_0 F_{w'}(s)+\tfrac12\alpha_0^2 F_{h_0''}(s).
```
By (6) this adds exactly the two terms needed when expanding $`M_m(f^\sharp)`$ at the aligned v: $`M_m(v')=M_m(w')`$, and the remaining error is $`O(\varepsilon^3 L^2)`$. This proves (18). In particular the power error in (18) is $`o(t^2)`$ and $`d_1\le t+o(t)`$.

### 5. The opposite response

The following argument explains why even polygons can suffice despite seeing no opposite velocity in their first variation.

**Lemma 2.** Let $`a_j`$ be real antipodally odd variations bounded in $`H^1`$ and converging uniformly and weakly in $`H^1`$ to a. Suppose
```math
               \int_J R_s(a_j)^2\,ds\to0                          \tag{19}
```
on each closed interval $`J\subset(0,1)`$. Then a is a translation, and $`a_j\to a`$ strongly in $`H^1`$ on every closed arc avoiding the minor tips. If in addition $`\mathcal D_\rho a_j\to0`$ in $`L^2`$ for **one** fixed $`\rho\in(0,1/2)`$, this convergence is strong on the full circle.

*Proof.* Recall that on the top edge $`x(\pi-\tau)=x(\tau)`$ and $`y(\pi-\tau)=-y(\tau)`$, regarding x and y as functions of $`\tau`$ here. Let $`P_0`$ remove the mean. Set
```math
 X_j=a_j'(x)\cosh y,\qquad Y_j=a_j(x)\sinh y .
```
Take a real mean-zero top test U even under $`\tau\mapsto\pi-\tau`$. It is the real part of an opposite trace: on the lower edge use $`-U`$ as real part and extend harmonically. Its conjugate harmonic function is periodic by the zero mean condition, and setting its mean zero gives the required reality and opposite symmetry. The imaginary part on top is $`H_T U`$, with Fourier multipliers $`i\,{\rm sign}(n)\coth(|n|T)`$ for $`n\ne0`$ by the Cauchy–Riemann equations. It is odd under $`\tau\mapsto\pi-\tau`$. Use zero multiplier at zero. On J the norms are uniformly bounded, and the two edges give twice the top pairing. Thus
```math
           \|P_0X_j+H_T^*Y_j\|_2\le C_J R_s(a_j).                   \tag{20}
```
Both summands have the test symmetry and mean zero.

On $`J\times\mathbb S^1`$ with variables $`s,\tau`$, $`Y_j`$ converges uniformly and $`X_j`$ converges weakly in $`L^2`$ to the corresponding X. Indeed the change of variables to $`\varphi`$ has density a bounded multiple of $`1/\sqrt{s-\sin^2\varphi}`$ on the covered arcs, integrable in s with uniform bound. The means $`\langle X_j\rangle`$ converge **strongly** in $`L^2(J)`$: omit $`r<\delta`$ in the means at cost at most $`C_J\sqrt\delta\sup_j\|a_j\|_{H^1}`$ by the same calculation using $`\int_{u^2}^{u^2+\delta^2}ds/\sqrt{s-u^2}=2\delta`$. Away from there weak convergence gives pointwise convergence of these means with a uniform bound, since the densities are bounded. Hence by (19)–(20) the $`X_j`$ converge strongly. This controls the derivatives on every closed arc around the major tip lying strictly inside the angle range for $`\min J`$, since there the density integrated in s is bounded below. Vary J and use antipodal oddness for the opposite arcs.

We have $`P_0X+H_T^*Y=0`$ for almost every s. First choose such a small s. Subtract a translation $`\ell`$ from a so that $`a(0)=0`$ and $`\langle X\rangle=0`$, still using a for the adjusted function. Indeed the cosine term fixes the value and the sine term adjusts the mean since $`\langle\cos x\cosh y\rangle>0`$. Translations do not change (20)'s left-hand vector. As $`x=O(\sqrt s)`$, $`x_\tau=O(\sqrt s)`$ and $`\sinh y=O(\sqrt s)`$, integration of $`a(x(\tau))`$ starting at $`x=0`$ gives
```math
             \|a(x(\cdot))\|_\infty\le C\sqrt s\,\|X\|_2,\qquad
             \|Y\|_2\le Cs\|X\|_2.
```
These chain rules hold on the monotone arcs by change of variable and absolute continuity. Since $`T\to\operatorname{arctanh} e>0`$, (20) forces X and the adjusted a on the covered arc to vanish.

For any larger s in the full-measure set, the function $`f(\tau)=a(x(\tau))`$ is analytic. Indeed it satisfies
```math
 f_\tau=\frac{x_\tau}{\cosh y}
            [\langle X\rangle-H_T^*(f\sinh y)].                     \tag{21}
```
For this fixed s the coefficients are real analytic and periodic. In Fourier coordinates the linear operator on f on the right is bounded on both ordinary $`\ell^2`$ and $`\ell^2`$ with weight $`\exp(\delta|n|)`$ on coefficients for sufficiently small fixed $`\delta>0`$. This follows by convolution with exponentially summable coefficients and the bounded multiplier. Project to $`|n|>N`$ and divide by $`in`$. The operator on the unknown tail now has norm below one in both spaces for N large. With the actual low coefficients and constant $`\langle X\rangle`$ fixed, uniqueness in unweighted space identifies the solution with the weighted one. This proves analyticity. Since f vanishes on a nontrivial arc from the small-s argument, it vanishes on the whole circle. Taking s tending to one proves that the original a was a translation.

Finally the step $`\mathcal T`$ sends neither minor tip to a minor tip, since they differ by $`\pi`$ in $`\theta_m`$ and $`0<2\pi\rho<\pi`$. On small arcs about the two missing points the shifted derivatives therefore converge strongly. Since $`S_\rho>0`$ is bounded below and $`\mathcal D_\rho`$ annihilates translations by the chord interpretation, (3) and the additional hypothesis give strong convergence there too. $`\square`$

### 6. A finite-test principle

For a countable nonempty family $`\mathcal P`$ of rational rotations in $`(0,1/2)`$ impose the following **skew detection** property:

> If a skew $`H^1`$ support variation $`\omega`$ satisfies
> $`\sum_{j=0}^{q-1}(\omega/\sqrt D)(x_j)=0`$
> on the entire maximizing ellipse family at each $`\rho=p/q\in\mathcal P`$, then $`\omega`$ is a multiple of $`h_0'`$.

We show that this alone suffices for (1) with a finite subset of $`\mathcal P`$.

Enumerate the family, using repetitions if finite. Suppose the asserted selection is impossible. Then for each n we can choose a fixed strip width and bound and arbitrarily close noncongruent tables with the same diameter and germ but $`D_\rho<d_1^2/n`$ on the first n tests. Indeed if this were impossible for some n we would have the conclusion with the list of length n and $`c_*=1/n`$. Choose the tables so close that t tends to zero and (15)–(18) apply with all the following errors tending to zero:
```math
 \frac{\|v_0\|_{H^1}}t,\qquad
 \frac{\|f^\sharp-f\|_{H^1}}t,\qquad
 \frac{C_J\varepsilon^{2+\kappa}}{t^2}.
```
In the last term it suffices to take the first test alone and a countable exhaustion of $`(0,1)`$ by compact intervals J, imposing the first n conditions at step n. This diagonal choice is possible by (15),(17) for each fixed strip and bound. The positive $`c_J`$ in (18) comes from the reference alone, independently of the strip, as does Lemma 1.

Divide f by t. The variations $`f/t,\omega/t,a^\circ/t`$ are bounded in $`H^1`$ by orthogonality of the parities. Pass to a subsequence with uniform and weak $`H^1`$ limits; denote the last two limits by $`\omega_*,a_*`$. The first limit is their sum. At each fixed $`\rho\in\mathcal P`$ use (4) at every phase on $`f^\sharp`$, dropping the nonnegative term. Since $`d_1\le t+o(t)`$ and t tends to zero, this gives
```math
             \sum_{j=0}^{q-1}
               ((\omega_*+a_*)/\sqrt D)(x_j)\le0 .
```
The phase average is zero by the two parities in (3), so the continuous sum is identically zero. Average with the phase translated by $`\pi`$ to eliminate $`a_*`$. By skew detection $`\omega_*`$ is a multiple of $`h_0'`$, and hence zero by the orthogonality in §4. No compactness in an analytic space has been used.

Fix the first test. Combine (5),(7),(18), divided by $`t^2`$. The upper bound tends to zero, and the only nonvanishing possible negative term is bounded in absolute value by $`C\|\omega/t\|_\infty^2\to0`$. Therefore
```math
       \|\omega/t\|_{H^1}\to0,\qquad
       \|\mathcal D_\rho(f^\sharp/t)\|_2\to0,\qquad
       \int_J R_s(a^\circ/t)^2ds\to0 .
```
The last conclusion holds on every compact interval of the exhaustion. Since $`\mathcal D_\rho:H^1\to L^2`$ is bounded, it follows that $`\mathcal D_\rho(a^\circ/t)\to0`$ also. Lemma 2 now proves strong $`H^1`$ convergence of $`a^\circ/t`$ to a translation, hence to zero by orthogonality. This contradicts $`\|f/t\|_{H^1}=1`$, proving the finite-test principle.

### 7. Which families detect skew variations?

Write the graph velocity as
```math
                 V(\phi)=\omega(x(\phi))/\sqrt{D(\phi)} .
```
This is the normal displacement divided by the length of the elliptic graph normal $`(b\cos\phi,\sin\phi)`$. It is odd and $`\pi`$-periodic. Skew detection asks for
$`V\in\mathbb R\,\sin(2\phi)/D(\phi)`$,
since $`h_0'(x(\phi))/\sqrt D=-e^2\sin(2\phi)/(2D)`$.

For $`I\cap\mathbb Q`$ apply [H, Theorem 1.4] to V. The caustic phases differ at most by a choice of origin, and the sum hypothesis here is stronger than constancy almost everywhere. The conclusion is
```math
 V\in D^{-1}\operatorname{span}_{\mathbb R}
                 \{1,\cos\phi,\sin\phi,\cos2\phi,\sin2\phi\},
```
which reduces to precisely the asserted line by the parities. This proves Theorem A.

For Theorem C first use the even tail. Set $`\theta=\theta_{e^2}(\phi)`$, and write $`F(\theta)=V(\phi)`$, a temporary use of F for this periodic function. At $`\rho=p_q/q`$ write $`\theta_m(\phi)=\theta+\delta_q(\theta)`$. In a fixed positive strip of $`\theta`$,
```math
     \|\delta_q\|_\infty+\|\partial_\theta\delta_q\|_\infty
                               \le C (p_q/q)^2=o(1/q).             \tag{22}
```
Indeed $`\lambda_\rho=O(\rho)`$ by the formula in §2, so $`m-e^2=O(\rho^2)`$. The normalized integrals and the inverse at $`e^2`$ are analytic on common small strips by nonvanishing of the real derivatives, periodicity of increments and compactness. This proves (22) by parameter differentiation.

Zero orbit sum at this rotation gives
```math
             \int_0^{2\pi} F(\theta)e^{-iq\theta}
              e^{-iq\delta_q(\theta)}(1+\delta_q'(\theta))d\theta=0,
```
since q is a multiple of the reduced denominator. The last two factors together differ from one by $`o(1)`$ uniformly on a fixed strip. Thus for all sufficiently large positive even q, and by conjugation for negative ones,
```math
       \widehat F_q=\sum_{j\in2\mathbb Z} A_{qj}\widehat F_j,\qquad
       |A_{qj}|\le o_{|q|\to\infty}(1)\exp(-r|q-j|)                 \tag{23}
```
for some $`r>0`$. There are no odd frequencies since $`\theta(\phi+\pi)=\theta(\phi)+\pi`$. Invert the tail by contraction on $`\ell^\infty`$ both unweighted and with weight $`\exp(r|q|/2)`$, fixing the actual low coefficients. The row sums after conjugation by either weight go to zero by (23), and the finite-column forcing belongs to both spaces. Thus F, and hence V, is real analytic.

In case 2 of Theorem C, [S, Theorem B] immediately gives the same tangent-space conclusion as above. For case 1 use [S, Lemma 3.1]. For accuracy, its nonconstant coefficients of the orbit sum at any reduced $`p/q`$ with m close enough to one, in phase $`q\theta_m`$, are
```math
                  d\,c_{dh}(m),\qquad d=q-2p,\quad h\ne0 .           \tag{24}
```
All the functions $`c_j`$ are holomorphic on one common neighborhood of $`m=1`$. The odd-index ones vanish identically for a $`\pi`$-periodic V: their contour numerators [S, (11)] use only the antipodally odd projection. On the prescribed sequence $`(2n-1)/(4n)`$ we have $`d=2`$ and $`m\to1`$, with distinct values, so all $`c_{2h}`$ vanish identically by (24) and the identity theorem. Consequently the traces are constant at **all** reduced rational rotations in some open interval just below $`1/2`$. Use [H, Theorem 1.4] there. This proves skew detection also for case 1, completing Theorem C. $`\square`$

The finite selection uses the compactness built into (7) and Lemma 2. The estimate is not uniform in arbitrary moving test labels, and the argument does not replace equality of the formal diameter data by a bound on finitely many Taylor coefficients.
