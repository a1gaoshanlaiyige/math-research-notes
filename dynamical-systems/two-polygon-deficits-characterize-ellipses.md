# Two polygon deficits characterize ellipses
## Independent fitting of both axis ratios and both orientations

*Research draft. Not externally refereed or formally verified. This note uses [Which inscribed stars single out an ellipse?](which-inscribed-stars-single-out-an-ellipse.md) and [Odd and even Poncelet spectra](odd-and-even-poncelet-spectra.md), denoted [S] and [P]. We need their one-mark calibration, regularity and imaginary-shift spectrum, not a conjecture about the positions of the resonances.*

> **导读**　沿各个方向量一个凸形的宽度，就能算出每种内接多边形最大周长的一个下界。一次取到下界，可能还不是椭圆；换另一种绕数再取到下界，就一定是椭圆。
>
> 两次用来算下界的参照椭圆可以各自挑选，连轴比和朝向都不必事先对齐。结论会反过来逼它们一致。无论七角星还是六边形，单独拿出来的特殊例外都无法同时骗过两次检验。
>
> 这里仍用了方向宽度来算下界。不是说只凭两个周长数值就能从一般凸形中认出椭圆。

### 1. A test with no prescribed ellipse

Let $`B`$ be a compact planar convex body with interior. Write $`h`$ for its support function, $`w(\theta)=h(\theta)+h(\theta+\pi)`$ for its directional width and $`D_B`$ for its diameter. A mark $`\rho=p/q`$ means relatively prime integers $`0<p<q/2`$. Let $`L_\rho(B)`$ be the maximum perimeter of an inscribed polygon of $`q`$ edges with winding $`p`$. As in [S], successive lifted increments in a positively oriented period-$`2\pi`$ boundary coordinate lie in $`[0,2\pi]`$ and sum to $`2\pi p`$.

For $`0\le m<1`$ use the elliptic **parameter** convention and put
```math
 \begin{gathered}
 K=K(m),\qquad J=2\rho K,\qquad t=\operatorname{sn}(J\mid m),\\
 \gamma=mt^2,\qquad b^2=\frac{1-m}{1-\gamma},\qquad
 C=\frac{2t K(\gamma)}{K(m)} .
 \end{gathered}                                                      \tag{1}
```
Write
```math
 \begin{split}
 B_\rho(m,\psi;h)
 &=\frac C{8K(\gamma)}\int_0^{2\pi}
        \frac{w(\theta+\psi)}{\sqrt{1-\gamma\cos^2\theta}}\,d\theta,\\
 \delta_\rho(m,\psi;h)&=\frac{L_\rho(B)}q-B_\rho(m,\psi;h),\\
 \delta_\rho^*(h)&=\frac{L_\rho(B)}q-\sup_{m,\psi} B_\rho(m,\psi;h).
 \end{split}                                                        \tag{2}
```
Thus the length on the left is per edge. Both maximizations on the right concern only the width function. The ellipse used by the comparison has semiaxes $`1,b`$ and major-axis direction $`\psi`$; a circle has no distinguished orientation. From [S, Lemma 3] and [P, §2] the deficits are nonnegative, and each comparison ellipse attains equality in its own orientation. For a fixed mark the axis ratios in (1) exhaust $`(0,1]`$ as discussed in [P, §1]. In fact we will not need strict monotonicity of the axis ratio.

**Theorem 1.** Let $`\rho_1\ne\rho_2`$ be any two marks. Then
```math
       \delta_{\rho_1}^*(h)+\delta_{\rho_2}^*(h)=0
       \quad\Longleftrightarrow\quad B\text{ is an ellipse},          \tag{3}
```
including disks. More precisely, if the two individual comparisons in (2) are equalities at any respective $`(m_i,\psi_i)`$, then their centered comparison ellipses are identical, and $`B`$ is a translate of a positive multiple of that ellipse. The fits are not required to agree in advance.

For instance one may take $`1/5`$ and $`2/7`$. Either mark by itself admits infinitely many exceptional axis ratios, with nonellipses that even preserve all directional widths of the reference [S, Theorem 2]. The pair has no such exceptions. A nonellipse can pass the optimized test for at most **one** reduced mark.

Here is a uniform quantitative version. For an integrable function $`f`$ let $`\langle f\rangle`$ be its circular mean and $`P_1 f`$ its projection onto the first harmonics. Set
```math
 \begin{split}
 H_i(\theta)&=\sqrt{1-(1-b_i^2)\sin^2(\theta-\psi_i)},\\
 r_i&=h-P_1 h-\langle h\rangle\, H_i/\langle H_i\rangle .
 \end{split}
```
The two fits in $`r_i`$ are the ellipses from the two comparisons, not independently chosen nearest ellipses. Choose the norm
```math
 X=
 \begin{cases}
 H^1(\mathbb S^1), &\text{some }q_i\text{ odd, or both even and }
                             q_1\not\equiv q_2\bmod 4,\\
 L^2(\mathbb S^1), &\text{otherwise}.
 \end{cases}                                                        \tag{4}
```

**Theorem 2.** For any $`b_*>0`$, uniformly for $`b_1,b_2\ge b_*`$ and any orientations,
```math
 \delta_{\rho_1}(m_1,\psi_1;h)+\delta_{\rho_2}(m_2,\psi_2;h)
     \ \ge\ \frac{c}{D_B}
                 \big(\|r_1\|_X^2+\|r_2\|_X^2\big) .                \tag{5}
```
Here $`c>0`$ depends only on the marks and $`b_*`$. No exceptions are removed from that compact range. For bodies containing a disk of radius $`\kappa D_B`$, with $`\kappa>0`$ fixed, the suprema in (2) are attained and (5) holds at any two optimal fits with $`c=c(\kappa,\rho_1,\rho_2)>0`$. In particular the optimized sum controls the squared $`X`$-distance to the family of ellipses divided by diameter.

The quadratic power at fixed size cannot be reduced. The order $`H^1`$ in (4) cannot be increased. When the two denominators are even with **equal** $`2`$-adic valuation, no positive Sobolev order works uniformly in place of $`L^2`$. We leave open the best order when both denominators are divisible by four with different $`2`$-adic valuations.

For context, the orbits on a fixed ellipse belong to classical Poncelet geometry; see e.g. [Stachel](https://doi.org/10.1007/s00022-021-00606-2). Our question is about simultaneous equality in two independently fitted inequalities on an *unknown* convex body, not the existence of two caustics by itself. We make no priority claim.

### 2. What one equality implies

We state precisely what is needed from [S] and [P]. First work in the reference orientation $`\psi=0`$. Write $`e^2=1-b^2`$, $`H=\sqrt{1-e^2\sin^2\theta}`$,
```math
 Q=\sqrt{1-\gamma\cos^2\theta},\qquad
 D=1-e^2\operatorname{sn}^2u,\qquad \nu=\operatorname{dn}u,\qquad
 K'=K(1-m)\quad(m>0).
```
Jacobi functions here have parameter $`m`$. The normal angle of the orbit point $`(\operatorname{sn}u,-b\operatorname{cn}u)`$ satisfies
```math
 \begin{gathered}
 (\cos\theta,\sin\theta)
  =(b\operatorname{sn}u,-\operatorname{cn}u)/\sqrt D,\quad
 H=b/\sqrt D,\quad Q=\nu/\sqrt D,\quad \frac{du}{d\theta}=\frac1{H Q}.
 \end{gathered}                                                       \tag{6}
```
Here and below the square roots start positive on the real locus. For example $`m=e^2+b^2\gamma`$, giving the formula for $`Q`$. The next-normal map $`\mathcal T`$ adds $`4K\rho`$ to $`u`$. Put $`\lambda=bt`$, $`R=\sqrt{1-\lambda^2}`$, $`s=\lambda/\sqrt D`$, $`c_0=R Q`$ and define
```math
 \mathcal A f=s f'+(s f')\circ\mathcal T+c_0f-(c_0f)\circ\mathcal T,
 \qquad \mathcal K=\ker(\mathcal A:H^1\longrightarrow L^2).
                                                                    \tag{7}
```
Primes here refer to $`\theta`$. For orientation $`\psi`$ rotate this operator and its kernel, using $`\theta-\psi`$ in (6). The isolated symbol $`c_0`$ in this section is a function, not a stability constant.

We use these facts:

* By [S, (10)] or [P, (4)],
```math
       2D_B\,\delta_\rho(m,\psi;h)
            \ge \|\mathcal A h\|_{L^2(du/(4K))}^2 .                 \tag{8}
```
  The kernel contains $`H`$ and both first harmonics. The latter represent translations.
* Every element $`f`$ of the kernel is real analytic for real data. At $`m=0`$ the kernel consists just of constants and first harmonics. At $`m>0`$ the function
```math
                    F(u)=\frac{b f(\theta(u))}{H(\theta(u))}
                         =\sqrt D\, f(\theta(u))                    \tag{9}
```
  has a meromorphic continuation to the whole plane, with poles at most simple at $`iK'+2K\mathbb Z+2iK'\mathbb Z`$ and no others. In (9) we use the rotated $`H`$ when appropriate.
* The space of such $`F`$ is spanned over $`\mathbb C`$ by eigenvectors of the shift by $`2iK'`$. The elementary subspace (first harmonics and $`H`$ before (9)) has multipliers among $`\{1,-1\}`$. Every additional eigenvector has a **negative real** multiplier of modulus **different from one**. In particular period $`4iK'`$ forces the elementary subspace.

For odd denominators these last statements are [S, Lemmas 4–5 and §§5–6]; for even ones see [P, Lemmas 1–2 and §4]. Positivity of a real conserved form there excludes omitted Jordan directions. We invoke these results with their full hypotheses, including coprimality and $`0<\rho<1/2`$. We do not need generic simplicity or separation of the exceptional parameters.

### 3. Two kinds of branch points

For $`m>0`$, write $`\tau_e=\operatorname{arcosh}(1/e)`$ and $`\tau_\gamma=\operatorname{arcosh}(1/\sqrt\gamma)`$. In the complex normal angle modulo $`\pi`$ the zeros of $`H^2`$ and $`Q^2`$ are, respectively,
```math
    \mathscr H:\ \psi-\pi/2\pm i\tau_e,\qquad
    \mathscr Q:\ \psi\pm i\tau_\gamma .                             \tag{10}
```
We use modulo $`\pi`$ just to describe the locations; actual continuations of the functions keep the full angle. At $`m=0`$ there are no such points. The union in (10) contains every possible obstruction to *meromorphic* continuation along a finite path, by integrating (6) away from these zeros, then substituting the resulting $`u`$ into (9). Isolated poles on a continuation are allowed.

**Lemma 3 (two necessary pairs).** Suppose $`m>0`$ and a real $`f\in\mathcal K`$ lies outside $`\operatorname{span}\{H,\cos\theta,\sin\theta\}`$. If it belongs to a second comparison kernel, both pairs in (10) must occur in the union of the second comparison's two pairs.

*Proof.* Work in the first orientation. Follow the vertical segments from $`-\pi/2`$ and $`0`$ to the upper points of $`\mathscr H`$ and $`\mathscr Q`$. Their lifts in $`u`$ go from $`0`$ to $`iK'`$ and from $`K`$ to $`K+iK'`$, respectively. Explicitly, at $`u=iv`$ and $`u=K+iv`$, with $`0\le v<K'`$, the imaginary parts $`\tau`$ of the two angles satisfy, respectively,
```math
 \tanh\tau=b\operatorname{sn}(v\mid 1-m),\qquad
 \tanh\tau=\sqrt{1-\gamma}\operatorname{sn}(v\mid 1-m).              \tag{11}
```
These follow from the imaginary transformation and quarter-period shifts, [DLMF §22.6(iv)](https://dlmf.nist.gov/22.6#iv) and [§22.4(iii)](https://dlmf.nist.gov/22.4#iii). For example $`\tan\theta=-\operatorname{cn}u/(b\operatorname{sn}u)`$, and at $`K+iv`$ the ratio $`-\operatorname{cn}/\operatorname{sn}`$ is $`i\sqrt{1-m}\operatorname{sn}(v\mid1-m)`$. Since $`\operatorname{sn}(K'\mid1-m)=1`$, the endpoints are precisely those claimed. The lifts to the lower points are their conjugates.

Let $`u_*`$ be one of the two upper endpoints. Near $`u_*`$ the angle is holomorphic and even in $`u-u_*`$, by (11), since the Jacobi sine is even about its quarter-period. The vanishing of $`\theta(u)-\theta(u_*)`$ has order two, by the nonzero second derivative of that Jacobi sine at $`K'`$. Accordingly $`H(\theta(u))`$ is odd about the first endpoint $`iK'`$ with a simple zero there, and even and nonzero at the second $`K+iK'`$. This uses the simple zero of $`H^2`$ as a function of $`\theta`$ at $`\mathscr H`$, and its nonvanishing at $`\mathscr Q`$.

If the endpoint in the angle variable is absent from the second singular set, detour around any other points of that set on the open segment. All detours can be small enough not to change the first lift at the endpoint: the first integrand in (6) is regular at the detoured points. By the second representation the continued $`f`$ is meromorphic in $`\theta`$ at that endpoint. Thus $`f(\theta(u))`$ is even about $`u_*`$. Formula (9) gives a global meromorphic identity
```math
 F(2u_*-u)=\epsilon_* F(u),\qquad
 \epsilon_*=-1\text{ at }iK',\quad \epsilon_*=1\text{ at }K+iK'.
                                                                    \tag{12}
```
The conjugate identity holds about $`\overline{u_*}`$, with the same sign, since $`F`$ is real on the real line. Composing the two reflections gives period $`4iK'`$. By §2 the function is elementary, contrary to hypothesis. This proves the lemma. $`\square`$

The distinction between a meromorphic function and a holomorphic one in the argument is useful: a pole in the second representation cannot by itself produce the required branching in the first.

**Proposition 4 (intersection).** For two different marks the intersection of the real kernels is exactly the translation space, with the additional direction $`H`$ if and only if their centered comparison ellipses are identical.

*Proof.* Suppose $`f`$ in the intersection is not elementary for one of the comparisons. It is then non-elementary for both. Indeed an elementary expression for the other can have branch points only at the latter's $`\mathscr H`$, just one pair, and the proof of Lemma 3 with that smaller singular set rules this out. Both parameters are positive and their two-pair sets agree.

If the pairs match in order, the orientations agree modulo $`\pi`$, while $`b_1=b_2`$ and $`\gamma_1=\gamma_2`$ by (10). Thus $`m_1=m_2`$ by $`m=e^2+b^2\gamma`$. Since $`\operatorname{sn}(\cdot\mid m)`$ increases strictly on $`[0,K]`$, (1) forces identical marks.

In the exchanged case the orientations differ by $`\pi/2`$ modulo $`\pi`$, and as positive real functions in the common angle,
```math
       H_2=Q_1,\qquad Q_2=H_1,\qquad
       m_1=m_2=1-b_1^2 b_2^2 .
```
This possibility cannot be excluded by the locations alone. By (6) the two variables $`u`$ now differ by a real constant, say $`u_2=u_1+c_*`$. By (9) and (6),
```math
        F_2(u+c_*)=\frac{b_2}{\nu(u)} F_1(u).                        \tag{13}
```
Both sides are meromorphic identities. The function $`\nu=\operatorname{dn}`$ changes sign under $`2iK'`$. Hence division by $`\nu`$ reverses the sign of every imaginary multiplier. Distinct eigenvalues have independent eigenspaces in the ambient vector space of meromorphic functions. By §2 no positive multiplier different from one is available on the left, whereas each non-elementary direction on the right gives just such a multiplier. This contradiction rules out the exchanged case.

Thus only elementary functions can be common. Removing first harmonics leaves two proportional multiples of support functions of centered ellipses. If nonzero, proportionality implies equality since both supports have maximum one. Conversely these common directions do solve both equations. $`\square`$

For a support function of a body with interior the mean is positive, so Proposition 4 and (8) prove the statement about any two individual equalities in Theorem 1.

### 4. No collision with an infinitesimal change of ellipse

It is convenient not to use the axis angle as a coordinate at a circle. Put
```math
 z=\frac{1-b^2}{1+b^2}(\cos2\psi,\sin2\psi),\quad
 U_z(\theta)=\sqrt{1+z_1\cos2\theta+z_2\sin2\theta},\quad
 E_z=U_z/\langle U_z\rangle .
                                                                    \tag{14}
```
Thus $`E_z=H/\langle H\rangle`$ in the rotated orientation. We use subscripts on $`z`$ for its two components in (14), and label separate parameter vectors explicitly below. On every compact disk $`|z|\le r<1`$ this gives a smooth family in every $`C^k`$. There is a uniform bound
```math
 |z-\tilde z|\le C_r\|E_z-E_{\tilde z}\|_2.                          \tag{15}
```
Indeed $`z`$ is recovered by dividing the second cosine and sine coefficients of $`E_z^2`$ by its mean, which is bounded below. These coefficients are Lipschitz in $`E_z`$ on that bounded set.

**Lemma 5 (transversality).** If $`\mathcal K_1,\mathcal K_2`$ are kernels of comparisons using the same centered ellipse $`E_z`$ up to scale and $`v`$ is real, then
```math
                 dE_z[v]\in\mathcal K_1+\mathcal K_2
                        \quad\Longrightarrow\quad v=0.              \tag{16}
```

*Proof.* At the circle the derivative has only second harmonics, and both kernels contain only the constant and first harmonics. Otherwise rotate to the common major axis. Continue on the first vertical path in (11), with the same limiting angle $`-\pi/2+i\tau_e`$ for both charts. Every kernel function stays bounded there: in (9) the simple zero of $`H(\theta(u))`$ cancels any simple pole of $`F`$. In contrast the derivative of $`U_z`$ has numerator proportional to $`v_1\cos2\theta+v_2\sin2\theta`$ and denominator $`U_z`$. The two numerator coefficients at the endpoint are a nonzero real and a nonzero purely imaginary number. Thus for any nonzero real vector (rotated in the parameter plane if needed), the derivative blows up. Differentiating the mean normalization adds only a bounded term besides a fixed nonzero rescaling. This proves (16). $`\square`$

### 5. Uniform estimates through all resonances

For fixed $`\rho`$ the range $`b\ge b_*`$ is compact in the parameters $`m,\psi`$ (angles taken modulo $`2\pi`$). For example $`b=\operatorname{dn}((1-2\rho)K\mid m)`$ by a quarter-period shift. As $`m\uparrow1`$, this tends to zero: use monotonicity on $`[0,K]`$ to bound it above by $`\operatorname{dn}(C'\mid m)`$ for any fixed $`C'>0`$ and $`m`$ sufficiently close to one, then $`\operatorname{dn}(C'\mid m)\to\operatorname{sech} C'`$. The real coefficients and changes of coordinates in (6)–(8) and their inverses are therefore uniformly smooth where appropriate. Use the fixed phase $`\xi=\pi u/(2K)`$ to compare different parameters; its period is $`2\pi`$ and the shift is $`2\pi\rho`$. All circle $`L^2`$ measures below can be interchanged at bounded cost.

We record the following compactness statement, since one cannot use a uniform bound for distance to each separate kernel across a jump of kernel dimension.

**Lemma 6.** Suppose in this compact range that $`(m_n,\psi_n)`$ tend to a limit, $`f_n\in H^1`$ are bounded in $`L^2`$ and $`\|\mathcal A_n f_n\|_2\to0`$. Then a subsequence converges strongly in $`L^2`$ to a member of the limiting kernel. In addition
```math
 \|f\|_{H^1}\le C\big(\|\mathcal A f\|_2+\|f\|_2\big)                \tag{17}
```
uniformly for all $`f`$ when $`q`$ is odd, and on the central parity $`f(\theta+\pi)=\epsilon f(\theta)`$ with $`\epsilon\ne(-1)^{q/2}`$ when $`q`$ is even.

*Proof.* We give the bounds behind the compactness. In the fixed phase let $`V,G`$ have components the $`q`$ translates of $`f`$ and $`\mathcal A f`$ respectively, pulled back to that phase. Let $`P`$ be the cyclic forward shift of components, and $`M`$ the diagonal of the corresponding $`c_0`$ in (7). Then
```math
      G=k(I+P)M^{-1}V'+(I-P)M V,\qquad
      k=\frac{\pi}{2K}\frac{\lambda R}{b}>0 ,                     \tag{18}
```
where here primes denote $`\xi`$ derivatives. This follows from $`s c_0/(d\theta/du)=\lambda R/b`$. Both $`k`$ and the entries of $`M`$ are bounded below uniformly. For odd $`q`$ invert $`I+P`$. For even $`q`$ its only kernel direction is $`a=((-1)^j)_{0\le j<q}`$, which has central parity $`(-1)^{q/2}`$ because $`p`$ is odd. The diagonal $`M`$ preserves central parity. In either nonsingular case (17) follows.

In the remaining case use the full even cycle, and set
```math
 V_0=V-\zeta M a,\qquad
 \zeta=\frac{a^{\mathsf T}M V}{a^{\mathsf T}M^2 a}.
```
By (18), $`2a^{\mathsf T}M V=a^{\mathsf T}G`$, so $`\|\zeta\|_2\le C\|G\|_2`$. The term with $`\zeta'`$ vanishes from $`(I+P)M^{-1}V_0'`$. Also $`a^{\mathsf T}M V_0'=-a^{\mathsf T}M'V_0`$. Since $`(I+P)M^{-1}`$ has kernel spanned by $`M a`$ and $`a^{\mathsf T}M`$ is nonzero there, the combined map is uniformly bounded below. Therefore
```math
       \|V_0\|_{H^1}\le C(\|V\|_2+\|G\|_2),\qquad
       \|V_0-V\|_2\le C\|G\|_2 .                                   \tag{19}
```
This is the argument of [P, §5] with constants on a compact parameter set. Rellich compactness for $`V_0`$ (or directly for $`V`$ in the nonsingular case) yields strong $`L^2`$ convergence of $`V`$ with an $`H^1`$ limit. The translate structure passes to the limit, and (18) passes in distributions by smooth convergence of the coefficients. Returning to the angle preserves strong convergence, by uniform boundedness of composition on $`L^2`$ and convergence on continuous functions. This proves Lemma 6. $`\square`$

*Proof of (5).* By scaling and translating we can take $`\langle h\rangle=1`$, $`P_1 h=0`$. Indeed $`D_B/\pi\le\langle h\rangle\le D_B/2`$, by comparison of widths with a diameter segment and the constant $`D_B`$. The normalized supports are uniformly bounded: put one point of the body at the origin first, then subtract the bounded first harmonics. In this normalization $`r_i=h-E_{z^{(i)}}`$, with $`z^{(i)}`$ from the respective fits.

First use the $`L^2`$ norm. If (5) fails there is a sequence with
```math
 a_n^2=\|r_{1,n}\|_2^2+\|r_{2,n}\|_2^2>0,\qquad
 \delta_{1,n}+\delta_{2,n}=o(a_n^2).
```
Take convergent subsequences of the two sets of parameters. The $`a_n`$ are bounded. By (8), Lemma 6 applied to $`r_{i,n}/a_n`$ gives strong limits $`f_i`$ in the two limiting kernels, with $`\sum\|f_i\|_2^2=1`$, zero means and zero first harmonics. Along a further subsequence $`a_n`$ has a limit and $`h_n`$ therefore converges in $`L^2`$ to a function in **both** limiting kernels with mean one and vanishing first harmonics. Proposition 4 implies that both limiting ellipses coincide, with parameter $`z`$, that the limit is $`E_z`$ and that $`a_n\to0`$.

By (15), $`(z_n^{(2)}-z_n^{(1)})/a_n`$ is bounded and has a subsequential limit $`v`$. Taking the difference of the normalized residuals now gives
```math
                       f_1-f_2=dE_z[v].
```
Lemma 5 forces $`v=0`$. The common limit $`f_1=f_2`$ is zero by Proposition 4 and the normalizations, a contradiction. This proves (5) for $`L^2`$.

If one denominator is odd, (17) gives the $`H^1`$ improvement for its residual directly, by (8). The other residual differs by a difference of two normalized ellipses, whose $`H^1`$ norm is controlled by its $`L^2`$ norm by smoothness of (14) and (15). When both denominators are even and incongruent modulo four, apply this argument separately on each central parity, using whichever comparison is nonsingular there. The projections commute with (7), since a central reflection is a half-period shift in (6). Finally undo the normalization. $`\square`$

### 6. The endpoint and optimal fits

For each $`h`$ the comparison in (2) extends continuously to $`m=1`$, with
```math
                 B_\rho(1,\psi;h)=2\rho\,w(\psi).                  \tag{20}
```
Here is a way to see the coefficient without asymptotic expansions of elliptic integrals. As $`m\uparrow1`$ we have $`t\uparrow1`$, $`\gamma\uparrow1`$ by [S, §1], and $`b\to0`$ by §5. The normalized weight in (2) concentrates equally at $`0,\pi`$, since $`K(\gamma)\to\infty`$ while the density before normalization is bounded away from neighborhoods of these points. Apply it first to $`H=\sqrt{\cos^2\theta+b^2\sin^2\theta}`$, which tends uniformly to $`|\cos\theta|`$. Its weighted support mean tends to one. The calibration gives $`C`$ times that mean equal to $`L_\rho(H)/q`$.

On the ellipse $`L_\rho(H)\to4p`$. Indeed $`2p`$ alternating diameter edges give the lower bound, allowing zero increments for any remaining edges. Each length is at most the sum of the absolute coordinate increments. Over $`p`$ turns these increments sum to at most $`4p`$ and $`4bp`$ respectively by total variation, giving the upper bound. Hence $`C\to4\rho`$, proving (20). Convergence in (20) is uniform over diameter-one bodies and orientations by the uniform Lipschitz bound for width functions.

The endpoint cannot be optimal at equality on a body with interior. In fact let a disk of radius $`r>0`$ lie in $`B`$. Some boundary point has distance at least $`r`$ from the diameter line. Insert it on the appropriate one of the two oriented arcs of the alternating diameter polygon, splitting one edge into two and allowing zero increments to fill up to $`q`$. Since $`q\ge2p+1`$, this gives
```math
       L_\rho(B)\ge 2p D_B+\sqrt{D_B^2+4r^2}-D_B>2pD_B.            \tag{21}
```
The two lengths replacing one diameter sum to at least the displayed square root, by reflection in the line parallel to the diameter through the inserted point. Thus any zero optimized deficit is achieved at an interior axis ratio $`b>0`$, by compactification. Proposition 4 proves (3) in one direction. Conversely any ellipse has its own comparison for each mark by (1), giving both equalities. This proves Theorem 1.

For Theorem 2 it is important that even a **nonzero** optimized deficit has a fit bounded away from the degenerate endpoint in the stated class. Normalize $`D_B=1`$ and take $`\psi`$ along a diameter. Then $`w(\theta+\psi)\ge|\cos\theta|`$ everywhere, and on $`|\cos\theta|\le\kappa`$ it exceeds that function by at least $`\kappa`$ since $`w\ge2\kappa`$. The ellipse half-width satisfies $`H\le|\cos\theta|+b`$. Writing $`\langle\cdot\rangle_\gamma`$ for the support mean with density $`1/(4K(\gamma)Q)`$, we obtain
```math
 B_\rho(m,\psi;h)
     \ \ge\ \tfrac12 C\langle H\rangle_\gamma
            +\tfrac12 C\left(\frac{c_\kappa}{K(\gamma)}-b\right)
     \ \ge\ 2\rho+\tfrac12 C\left(\frac{c_\kappa}{K(\gamma)}-b\right)
                                                                    \tag{22}
```
with $`c_\kappa>0`$ from the arc above. The last step again uses the alternating diameter on the reference ellipse.

We have $`b K(\gamma)\to0`$. Indeed $`K(\gamma)\le K(m)`$, and
```math
 b\le\sqrt{1-m}+\operatorname{sech}((1-2\rho)K).
```
For this bound use $`\operatorname{dn}^2=1-m+m\operatorname{cn}^2`$ and $`\operatorname{cn}x\le\operatorname{sech}x`$ on $`[0,K]`$, the latter following by integration of $`\operatorname{sn}'\ge1-\operatorname{sn}^2`$. Also $`\sqrt{1-m}K(m)\to0`$ by dominated convergence in its defining integral. Fixing a single sufficiently large $`m<1`$ in (22) now beats $`2\rho`$ by a positive amount depending only on $`\kappa,\rho`$. By the uniform convergence in (20) **all** maximizers stay uniformly away from $`m=1`$. This proves attainment and the optimized assertion of Theorem 2 by (5).

As a further consequence, if a single mark has zero optimized deficit, its comparison ellipse is unique, up to the immaterial angle of a circle. Indeed for two fits of that same mark the proof of Proposition 4 still excludes every non-elementary intersection unless the parameters and orientations agree. For elementary intersections the ellipses coincide. If desired, the elliptic parameter is then unique too: $`b^2=1-m\operatorname{sn}^2((1-2\rho)K\mid m)`$ decreases strictly, by the same quantile argument as [S, §1] with $`1-2\rho`$ in place of $`2\rho`$.

### 7. Sharpness at the circle

Let $`f_n=\cos n\theta`$, $`n>2`$, with neither denominator dividing $`n`$. Put $`h=1+\epsilon f_n`$ for sufficiently small real $`\epsilon`$ at fixed $`n`$. These are analytic, positively curved bodies, with inradius divided by diameter tending to $`1/2`$. For each comparison at the unit circle the orbit sum of $`f_n`$ vanishes identically, since the normal step is $`2\pi p/q`$. The circle comparison in (2) is unchanged because $`f_n`$ has mean zero. We use [P, Lemma 3] with $`g=0`$:
```math
 0\le\limsup_{\epsilon\to0}
   \frac{\delta_\rho^*(1+\epsilon f_n)}{\epsilon^2}
 \le\limsup_{\epsilon\to0}
   \frac{\delta_\rho(0,0;1+\epsilon f_n)}{\epsilon^2}
 \le C_\rho \max_\theta\sum_{j=0}^{q-1}
                 |\mathcal A f_n(\theta+2\pi p j/q)|^2 .             \tag{23}
```
The constant on the right is independent of $`n`$. That dual estimate uses no denominator parity: its proof takes a quadratic bound on the dual perimeter at the maximizing family, then completes the square using the signed perpendicular chord residual as gradient. Thus (23) applies for both odd and even denominators.

For each fixed $`n`$, the $`H^s`$ distance from $`1+\epsilon f_n`$ to all translated, rotated and scaled ellipses, divided by $`|\epsilon|`$, tends to $`\|f_n\|_{H^s}`$ for $`s\ge0`$. Here is the justification. Any competitive ellipse is $`O_n(|\epsilon|)`$ from the circle in $`L^2`$. Its mean and first harmonics thus differ from the circle's by $`O_n(|\epsilon|)`$; after their normalization the second harmonics of the squared support recover $`z=O_n(|\epsilon|)`$ by (14). Taylor expansion at the circle has only the constant, first and second harmonics to first order. These are orthogonal to $`f_n`$ in the usual Fourier Sobolev norms, and the circle itself gives the matching upper bound.

For example take $`n=2j q_1 q_2+1`$, $`j\ge1`$. The right side of (23) is $`O(n^2)`$ for each mark by (7). Any fixed $`n`$ rules out a smaller power than two. Letting $`n`$ increase after taking the amplitude limit rules out all $`s>1`$. If $`q_1,q_2`$ are even with equal $`2`$-adic valuation, instead use $`n`$ an odd multiple of $`\operatorname{lcm}(q_1,q_2)/2`$, with $`n>2`$. Then $`n\equiv q_i/2\bmod q_i`$ for both marks. Both orbit shifts negate $`f_n`$ and its derivative since $`p_i`$ is odd. The derivative terms in (7) cancel exactly and (23) is bounded independently of $`n`$. This rules out every $`s>0`$ in that case, even with distance taken to the nearest ellipse. The proof concerns joint width-calibrated deficits; it does not infer a general inverse theorem from two bare numerical lengths.
