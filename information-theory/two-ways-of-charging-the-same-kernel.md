# Two ways of charging the same kernel
## Joint hidden Gaussian masses between the fixed and moving windows

*Proposed proof, not externally reviewed or formalized. No priority claim. Inputs: [P, A periodic factor in the largest hidden Gaussian tail](a-periodic-factor-in-the-largest-hidden-gaussian-tail.md), [S, Sine and Airy laws for hidden Gaussian mass](sine-and-airy-laws-for-hidden-gaussian-mass.md), [R, When the optimal testing error oscillates](when-the-optimal-testing-error-oscillates.md), and the cutoff calculation of [U, The logarithmic power in a hidden Gaussian tail](the-logarithmic-power-in-a-hidden-gaussian-tail.md).*

> **导读**　同一组尖峰，放在两个不同的过渡带里，单峰都按各自上限归一化，合起来以后会怎样？这里得到同一个核，却有两种不同算法。在靠里的过渡带取矩阵的最大特征值；靠外则把核的所有交叉项算进一个二次型。把两类尖峰再放进同一个分布，不是相加，而是两项取大。
>
> 例如两个等权尖峰，对应坐标之比是 4，交叉核值就是 0.8。各自能同时放进单峰上限的多少？靠里是 $`1/1.8`$，靠外是 $`1/\sqrt{3.6}`$。两种收费还体现在检验上：只要里层的一整组峰没有超额，加入它们完全不改变外层的渐近最优检验风险。
>
> 单峰推论给出前稿之间的两个衔接区。这里的“靠里”和“靠外”都在椭圆开段中，分别趋向焦点和长轴端，但还没有进入对应的微观窗口。两头的周期振荡在相对误差尺度上都消失了。

### 1. Statement

Fix $`0<\rho<1`$, $`s=\sqrt{1-\rho}`$ and observe the law $`P`$ of
$$
        Y=X+sZ,\qquad Z\sim\gamma=\mathcal N(0,1)
$$
with $`X\sim\mu`$ independent of $`Z`$. The null is $`\mu=\gamma_\rho=\mathcal N(0,\rho)`$, hence $`P=\gamma`$. Write $`g_\rho`$ for the density of $`\gamma_\rho`$. The alternative mixing law is arbitrary, possibly depending on $`h\to\infty`$. Use either budget of [P],
$$
      \chi^2(P,\gamma)=\int(dP/d\gamma-1)^2\,d\gamma\le c_*e^{-h},
   \qquad\text{or}\qquad
      \mathsf H^2(P,\gamma)=\int(\sqrt{dP/d\gamma}-1)^2\,d\gamma\le c_*e^{-h},
$$
with fixed $`c_*>0`$; put $`c_\chi=\sqrt{c_*}`$ and $`c_{\rm H}=2\sqrt{c_*}`$. All logs are natural. Use the constants
$$
 \begin{gathered}
    L=1-\rho^2,\qquad \tau=\tfrac12\operatorname{arcosh}(1/\rho),
       \qquad M=1/(2\tau),\qquad a^2=\rho\sqrt L,\\
    x_1=a\sqrt{2M},\qquad x_2=x_1\cosh\tau,\qquad x_3=(1+\rho)/\sqrt2,\\
    G(v)=1-e^{-2v},\qquad
      W_0=\frac{\rho e^{2\tau}\sqrt{L/(2\pi)}}{x_1\sinh\tau}.
 \end{gathered}
$$
For $`0<v<\tau`$, set
$$
 \begin{gathered}
    x=x(v)=x_1\cosh v,\qquad
    I(x)=\frac{x^2}{2\rho}
        -\frac{x\sqrt{x^2-x_1^2}-x_1^2 v}{2\rho\sqrt L},\\
    \lambda(v)=v/(2\tau),\qquad
    D_h(v)=h^{(1-\lambda(v))/2}e^{-h I(x(v))}.
 \end{gathered}                                                        \tag{1}
$$

A **profile** prescribes a positive submeasure of the hidden distribution. It has a sign $`\sigma=\pm1`$ and a scale $`\delta=\delta_h`$. Its shape is a finite positive measure $`\nu_h`$ on a fixed compact interval of $`(0,\infty)`$, converging weakly to $`\nu\ne0`$. At parameter $`t`$ in that interval put a mass $`p_h(t)d\nu_h(t)`$ at $`\sigma x(v)\sqrt h`$, using the following rules:

- **Inner profile**, $`\delta\to0`$, $`h\delta^3\to\infty`$:
$$
              v=\delta t,\qquad
 p_h(t)=4\sqrt{\pi M}\,L^{1/4}v^2 D_h(v).
                                                                         \tag{2}
$$
- **Outer profile**, $`\delta\to0`$, $`\sqrt h\,\delta\to\infty`$:
$$
              v=\tau-\delta t,\qquad
 p_h(t)=\sqrt{\pi M}\,G(\tau)\sqrt{2W_0(\tau-v)}\,D_h(v).
                                                                         \tag{3}
$$

Allow finitely many profiles. Within each type and sign, assume each pair of distinct scales has ratio tending to zero or infinity. Comparable scales can be included in a single profile by changing the common parameter. Also allow finitely many **local windows** exactly as in [S, (2)–(4) and Theorem 1], with their prescribed submeasures and mutual separation. These are the interior sine and bounded Airy windows. The profiles require no extra separation from them. Let $`m_h`$ be the sum of all prescribed pieces, not empty. To price the profiles use the single kernel
$$
                       k(t,u)=\frac{2\sqrt{tu}}{t+u}.                  \tag{4}
$$
Define two nonnegative numbers using the limiting measures:

1. $`A`$ is the maximum over the inner profiles of the largest eigenvalue of $`k`$ acting on $`L^2(\nu)`$, and over the local windows of their largest eigenvalues in [S, Theorem 1].
2. $`B^2`$ is the sum over the outer profiles of $`\iint k(t,u)\,d\nu(t)\,d\nu(u)`$.

An empty maximum or sum is zero. The kernel (4) is the Gram kernel of $`\sqrt{2t}\,e^{-t y}`$ on $`y>0`$ with Lebesgue measure. In particular its operator on each $`L^2(\nu)`$ is positive.

**Theorem 1.** The largest feasible factor, as a supremum over all mixing laws with $`\mu\ge\eta m_h`$ under budget $`j`$, satisfies
$$
                     \boxed{\ \sup\eta\longrightarrow
                              \frac1{\max(A,B/c_j)}.\ }              \tag{5}
$$
This holds also with the support restriction $`|X|\le K_0\sqrt h`$ for any fixed $`K_0>4`$. The inequalities on mixing laws mean domination of measures, not approximation of moments or merely of masses in enlarged neighborhoods.

Set $`h=\log n`$ and remove the distance budget. Test the null from $`n`$ i.i.d. observations against the family $`\mu\ge\eta m_h`$ for fixed $`\eta>0`$. Write $`R_n`$ for the infimum sum of type I and worst type II errors, and $`B_n(\alpha)`$ for the infimum worst type II error at null level $`\alpha\in(0,1)`$, allowing randomization. With or without the support restriction, if $`\eta A<1`$,
$$
     \boxed{\quad
         R_n\to 2\Phi(-\eta B/2),\qquad
         B_n(\alpha)\to\Phi(\Phi^{-1}(1-\alpha)-\eta B).
                \quad}                                                \tag{6}
$$
Here $`\Phi`$ is the standard normal distribution function. If $`\eta A>1`$, both errors tend to zero in the sense $`R_n,B_n(\alpha)\to0`$. We make no claim at $`\eta A=1`$.

For two atoms of unit normalized weights in a single profile at $`t=1,4`$, one has $`k(1,4)=4/5`$. The inner eigenvalue is $`9/5`$, whereas the outer squared price is $`18/5`$. For example with $`c_\chi=1`$ the respective admissible factors tend to $`5/9`$ and $`\sqrt{5/18}`$, though for a single atom each limit is one.

**Theorem 2.** For a single profile with sign $`+1`$ and a unit atom at $`t=1`$, Theorem 1 holds unchanged if the requirement at the specified point is replaced by the same lower bound on the entire right tail from that point. In particular the maximum right tail is asymptotic to (2) in the inner case and to $`c_j`$ times (3) in the outer case.

Equivalently the asymptotic formula [P, (2)] for either a point or a tail holds with **relative** error tending to zero throughout
$$
                   h v^3\to\infty,\qquad
                   \sqrt h\,(\tau-v)\to\infty .                       \tag{7}
$$
Its periodic factor has the following endpoint equivalents, uniform in the phase $`d`$ for fixed $`c>0`$:
$$
 \begin{split}
   \mathcal P_c(v,d)&\sim4\sqrt{\pi M}\,L^{1/4}v^2
                                                     &&(v\downarrow0),\\
   \mathcal P_c(v,d)&\sim c\sqrt{\pi M}\,G(\tau)\sqrt{2W_0(\tau-v)}
                                                     &&(v\uparrow\tau).
 \end{split}                                                          \tag{8}
$$
These statements retain $`h^{(1-\lambda(v))/2}`$ **at the moving argument** in (1). Replacing that exponent by its endpoint value need not preserve relative precision.

### 2. Common coordinates and test normalization

We recall the identities from [P, §§2–3]. For real $`f\in L^2(\gamma)`$, its conditional expectation $`F=\mathcal T f`$, $`F(t)=E f(t+sZ)`$, extends to an entire function. Choose an integer $`N`$ with
$$
                 H=4\tau N=h+\tfrac12\log h+d,\quad d=O(1).
$$
The difference between $`N`$ and the real parameter used in [S] matters in this section. For $`\zeta=u+i\theta`$ write
$$
 \begin{gathered}
     z=x_1\cosh\zeta,\qquad
     \Psi=M(\sqrt L\cosh^2\zeta-\tfrac12\sinh(2\zeta)+\zeta),\\
     Q(z)=\frac{(\Re z)^2}{1+\rho}+\frac{(\Im z)^2}{s^2},\qquad
     \Delta=1/2+Q(z)/2-\Re\Psi,\qquad
     C_h(\zeta)=\sqrt{2\pi N}\,G(\zeta)e^{-H\Psi}F(\sqrt H z).
 \end{gathered}                                                       \tag{9}
$$
The function $`C_h`$ is analytic and $`2\pi i`$-periodic, with real Laurent coefficients in $`e^\zeta`$. Write $`\int_\theta`$ for integration against $`d\theta/(2\pi)`$. If $`F\ge0`$ on $`I_h=[-K_0\sqrt h,K_0\sqrt h]`$, its null mixing integral on the slit $`|t|\le x_1\sqrt H`$ is
$$
                  \frac{L^{1/4}}2\int_\theta |C_h(i\theta)| .          \tag{10}
$$
The identity holds on any subset of the slit by restricting to its full inverse image in the angular coordinate. The area norm is
$$
   e^{-h}\|f\|_{2,\gamma}^2
      =\frac{\rho}{\pi}e^{H-h}
          \int_0^\infty \int_\theta e^{2u-2H\Delta(u+i\theta)}
                            |C_h(u+i\theta)|^2\,du .                 \tag{11}
$$
For $`u\ge0`$ the gap $`\Delta`$ dominates a positive constant times squared distance from $`z`$ to the ellipse $`\mathcal C`$ at $`u=\tau`$, and near it
$$
         \Delta=\frac{x_1^2|\sinh(\tau+i\theta)|^2}{L}(u-\tau)^2
                                      +O(|u-\tau|^3).
$$

For each profile write $`\theta_\sigma=0`$ for $`\sigma=+1`$ and $`\pi`$ for $`\sigma=-1`$. Use the real coordinate
$$
                 V=\operatorname{arcosh}(\sqrt{h/H}\cosh v).
$$
For both signs and uniformly on the compact parameter intervals,
$$
       D_h(v) F(\sigma x(v)\sqrt h)
        =(1+o(1))\,\frac{e^{\lambda(v)d}}{\sqrt{\pi M}G(v)}
                                      C_h(V+i\theta_\sigma).          \tag{12}
$$
Indeed $`V-v=O(\log h/(hv))`$, which is $`o(v)`$ at the inner end and $`o(\tau-v)`$ at the outer end. Differentiating $`H I(x(v)\sqrt{h/H})`$ in $`H`$ gives $`\lambda(V)`$; the total quadratic remainder is $`O((\log h)^2/(hv))=o(1)`$. The two signs agree in the prefactor since $`HM=2N`$. Thus multiplying by the mass (2) or (3) gives, up to factors $`1+o(1)`$, respectively
$$
             2 L^{1/4}\delta t\, C_h(V+i\theta_\sigma),\qquad
             e^{d/2}\sqrt{2W_0\delta t}\, C_h(V+i\theta_\sigma).
                                                                         \tag{13}
$$

The next two sections concern arbitrary sequences of tests with
$$
     F\ge0\ \text{on } I_h,\qquad \int_{I_h}F\,d\gamma_\rho\to X<\infty,
          \qquad e^{-h/2}\|f\|_{2,\gamma}\to Y<\infty.                \tag{14}
$$
The Laurent coefficients $`c_{k,h}`$ of $`C_h`$ satisfy
$$
         |c_{k,h}|\le C,\qquad |c_{k,h}|e^{k\tau}\le C.
$$
This follows from (10) and the outer trace bound of [P, §3] (obtained by the area submean inequality in a fixed unscaled tube). Write $`m_{\rm in}`$ for the sum of the inner and local measures and $`m_{\rm out}`$ for the sum of the outer ones. We prove
$$
           \limsup\int F\,dm_{\rm in}\le AX,\qquad
           \limsup\int F\,dm_{\rm out}\le BY .                        \tag{15}
$$
A feature of the proof is that the inner estimate uses positivity on the slit twice, whereas the outer one uses concentration of the square norm at the ellipse.

### 3. Inner profiles: recovering the missing factor of two

Take subsequences realizing a limsup and pass to further subsequences as needed. Consider one inner scale $`\delta`$ and sign $`\sigma`$. In the rescaled angular interval $`-\pi/\delta<y\le\pi/\delta`$ put
$$
      d\alpha_h(y)=\delta C_h(i\theta_\sigma+i\delta y)\frac{dy}{2\pi},
                            \qquad m'_h=|\alpha_h|.
$$
The total variations are bounded, so extract vague limits $`\alpha,m'`$ on $`\mathbb R`$. We will need both
$$
  \widehat\alpha(\xi)=\int e^{-i\xi y}\,d\alpha(y)=0\quad(\xi\ge0),
                          \qquad |\alpha|\le m'/2.                  \tag{16}
$$

For the first, pair against a smooth test supported on a compact subinterval of $`(0,\infty)`$ in frequency. Its inverse pairing function in $`y`$ is rapidly decreasing. Periodize the latter with period $`2\pi/\delta`$; the change is uniformly $`o(1)`$ on the chosen interval. In the integral the nonzero terms are now of the form $`\delta\, c_{k,h}e^{ik\theta_\sigma}\phi(k\delta)`$ with $`k\delta`$ in that compact support, hence their sum tends to zero exponentially in $`1/\delta`$. This proves the vanishing at positive frequencies, and continuity gives zero at frequency zero. There are no atoms of $`\alpha`$, by averaging $`e^{i\xi y_0}\widehat\alpha(\xi)`$ from zero to $`R`$ and letting $`R\to\infty`$.

For the second assertion, on the slit positivity gives
$$
    d\alpha_h=U_h(\theta)\,dm'_h,\qquad
    U_h(\theta)=\frac{G(i\theta)}{|G(i\theta)|}
                \exp\{-2Ni(\theta-\tfrac12\sin(2\theta))\},
               \quad\theta=\theta_\sigma+\delta y .
$$
The exceptional endpoints have zero mass for each $`h`$. Take a vague limit of the lifted measures on the product of the line with the circle of values of $`U_h`$. We claim that off $`y=0`$ all conditional moments of order $`j\ge2`$ on that circle vanish. As in [P, §3] integrate a smooth compactly supported test away from zero times $`U_h^{j-1}`$ against $`\alpha_h`$. Here the parameter in nonstationary phase is $`T=N\delta^3\to\infty`$. In Laurent mode $`k`$ the derivative in $`y`$ of the oscillatory phase is
$$
            k\delta-2N(j-1)\delta(1-\cos(2\delta y)).
$$
On the support its modulus dominates $`c(T+|k|\delta)`$ for $`k\delta\le c_0 T`$ with $`c_0`$ small. The next two derivatives are $`O(T)`$ and derivatives of the smooth unit prefactor are bounded there. Two integrations by parts therefore bound the sum over such $`k`$ by
$$
                C\sum_{k\in\mathbb Z}\frac{\delta}{(T+|k|\delta)^2}
                                 =o(1).
$$
The other modes have exponentially small sum by the positive coefficient bound. This proves the claim. A probability on the circle with no moments of orders $`j\ge2`$ has density $`1+2\Re(\bar b w)`$ against uniform measure, where $`w`$ is the circle coordinate and $`b`$ is its first moment. Positivity forces $`|b|\le1/2`$. Since the first moment measure is $`\alpha`$ and $`\alpha`$ has no atom at zero, (16) follows.

For $`\Re z>0`$ we have locally uniformly
$$
       \delta C_h(i\theta_\sigma+\delta z)
                    \longrightarrow D(z)=\int\frac{d\alpha(y)}{z-i y}.
                                                                         \tag{17}
$$
Indeed the nonpositive modes give the kernel $`\delta/(1-e^{-\delta z+i\delta y})`$ integrated against $`\alpha_h`$, and the positive modes contribute $`O(\delta)`$. The kernel converges on compacts and is bounded by $`C/(1+|y|)`$ on the whole angular interval for the given compact set of $`z`$. In particular $`D(t)\ge0`$ for positive real $`t`$ by the sign in (9). By (16) we may add the complementary kernel $`(u-i(\theta-y))^{-1}`$ to the kernel for $`D(u+i\theta)`$ without changing it: expand the added term as a Laplace integral against $`\widehat\alpha(\xi)`$ for $`\xi\ge0`$. Thus $`D`$ is the half-plane Poisson integral with boundary measure $`2\pi\alpha`$, and
$$
                   \int_{\mathbb R}|D(u+i\theta)|\frac{d\theta}{2\pi}
                                     \le\|\alpha\|_{\rm TV}.          \tag{18}
$$

**Evaluation bound.** If $`\Lambda`$ is the eigenvalue for this profile then
$$
                   \int 2t D(t)\,d\nu(t)\le\Lambda\|\alpha\|_{\rm TV}.
                                                                         \tag{19}
$$
To verify it, for $`b>0,R>0`$ use $`z=(1-\xi)/(1+\xi)`$ from the disk to the right half-plane and the bounded analytic function
$$
       E(\xi)=\frac{2}{(1+\xi)^2}\left(\frac{R}{R+z}\right)^2 D(b+z).
$$
Boundedness follows from $`|D(b+z)|\le\|\alpha\|_{\rm TV}/b`$ and the extra rational factor. Its boundary absolute mean is at most $`\|\alpha\|_{\rm TV}`$ by (18) and the angular Jacobian. For $`0<q<1`$ increasing to one choose radii avoiding zeros on the circle of radius $`q`$, unless the function is identically zero. Divide $`E(q\xi)`$ by the finite Blaschke product of its interior zeros and take an analytic square root $`P_q`$. Its squared circle norm is at most $`\|\alpha\|_{\rm TV}`$ by subharmonicity and bounded convergence to the boundary mean. Also $`|E(q\xi)|\le |P_q(\xi)|^2`$. At real $`\xi_t=(1-t)/(1+t)`$, the normalized evaluation vectors for the analytic square norm have coefficients $`\sqrt{1-\xi_t^2}\,(1,\xi_t,\xi_t^2,\ldots)`$, hence Gram kernel (4). Consequently
$$
          \int(1-\xi_t^2)|E(q\xi_t)|\,d\nu(t)
                                      \le\Lambda\|\alpha\|_{\rm TV}.
$$
Let $`q\uparrow1`$, $`R\uparrow\infty`$, $`b\downarrow0`$. The factor from the Jacobian gives $`(1-\xi_t^2)2/(1+\xi_t)^2=2t`$. This proves (19). By (13), (17) and weak convergence of the shape measures, the inner profile contributes at most $`L^{1/4}\Lambda\|\alpha\|_{\rm TV}`$ to (15).

**Combining different windows.** Extract the limits simultaneously, including the local functions $`U_j`$ of [S, (16)–(18)]. For a local window its contribution is at most $`\Lambda_j\int U_j`$ by [S, §§5–6]. The correct shared bound is
$$
     L^{1/4}\sum_{\rm inner}\|\alpha_j\|_{\rm TV}
                              +\sum_{\rm local}\int U_j\le X .       \tag{20}
$$
To see this, first keep compact parameter intervals of fixed size for all the local windows. For each inner profile use bounded angular sets in $`y`$ separated from zero. Their physical slit ranges are disjoint between distinct scales of one sign for large $`h`$, since their distances from the slit endpoint are comparable to $`\sqrt H\,\delta^2`$. The two signs also separate. Remove a further finite set of limiting coordinates, with arbitrarily small neighborhoods, to avoid the local windows. Indeed the scaled distance
$$
          \frac{x_1\sqrt H-\sigma t_{\rm phys}}{x_1\sqrt H\,\delta^2}
$$
converges uniformly on bounded angular sets to $`y^2/2`$. Every local window of fixed parameter size has width $`O(h^{-1/6})=o(\sqrt H\,\delta^2)`$, so after subsequences it excludes at most two limiting angular points per window. The selected angular sets can be taken symmetric in $`y`$, with the full inverse image used in (10); one can use continuous cutoffs supported away from all removed points. By (10) and (16) the mean charged on these sets is at least $`L^{1/4}`$ times the corresponding variation of $`\alpha_j`$ in the limit. There is no variation at any removed point. The local windows are mutually disjoint for fixed sizes, and the mean on them converges by [S, (16)]. Increasing the sets and then the local sizes proves (20). This proves the first half of (15).

### 4. Outer profiles: the square norm

We prove the second half of (15). Take a subsequence with $`d`$ convergent and write $`Z`$ for a limit of $`\int F\,dm_{\rm out}`$; boundedness is also clear from the argument below. Assume $`B>0`$, as otherwise there are no outer profiles. In the cylinder
$$
          u=\tau+r/\sqrt H,\quad |r|\le R,\qquad
             w_h(r,\theta)=e^{2u-2H\Delta(u+i\theta)}
$$
with fixed $`R`$, each target $`V`$ lies strictly to the left of $`u`$. The Cauchy formula for the nonnegative modes gives
$$
       C_h(V+i\theta_\sigma)=
            \int_\theta
             \frac{C_h(u+i\theta)}
                  {1-e^{V-u-i(\theta-\theta_\sigma)}}+O(1),          \tag{21}
$$
where the negative modes sum to $`O(1)`$ at the target by the coefficient bound. Multiply the kernel on the right by $`\sqrt{2W_0\delta t}`$, integrate against each shape $`\nu_h`$ and sum to form $`J_h(r,\theta)`$. Put $`b_*=x_1^2\sinh^2\tau/L`$. Uniformly on bounded $`r`$ ranges,
$$
             \int_\theta |J_h|^2/w_h
                     \ \longrightarrow\
              W_0 e^{-2\tau+2 b_*r^2}B^2.                           \tag{22}
$$
Indeed under the unweighted circle inner product the pairwise kernels have inner products
$$
     \frac{2W_0\sqrt{\delta_i t\,\delta_j t'}}
              {1-\sigma_i\sigma_j e^{V_i+V_j-2u}} .
$$
These tend uniformly to $`W_0 k(t,t')`$ within a profile and to zero across profiles, since $`u-V_i=(1+o(1))\delta_i t`$. The square mass of each kernel outside any fixed neighborhood of its own angle tends to zero, and $`1/w_h`$ converges uniformly to a continuous weight with value $`e^{-2\tau+2b_*r^2}`$ at both angles. This proves (22), including for changing shape measures.

By the outer trace bound, (21) at $`r=0`$ and the bounded norms in (22), the integrated quantity in (13) is bounded. Nonnegativity at the targets therefore allows the uniform multiplicative errors in (13) to be removed at a cost $`o(1)`$. The bounded error in (21) costs $`O(\sum\sqrt\delta)=o(1)`$. Cauchy–Schwarz and (22) then imply
$$
  \int_\theta w_h|C_h(u+i\theta)|^2
     \ \ge\ \frac{e^{-d+2\tau-2b_* r^2} Z^2}{W_0 B^2}-o(1)
$$
uniformly on the cylinder. Since $`e^{H-h}/\sqrt H=(1+o(1))e^d`$, (11) and the identity
$$
              \frac{\rho e^{2\tau}}{\pi}
                        \int_{\mathbb R} e^{-2 b_* r^2}\,dr=W_0
$$
give $`Y^2\ge Z^2/B^2`$ on letting $`R\to\infty`$. If $`Z=BY>0`$, the scaled area norm is concentrated in every fixed tube about $`\mathcal C`$ in the $`z`$ coordinates, because the restricted cylinders already account for asymptotically all of it as $`R\to\infty`$. This completes (15).

### 5. Constructing tests on moving Hermite bands

We next prove sharpness of the two prices by tests that apply even to unbounded priors. For one inner profile and any nonnegative, nonzero continuous function $`b`$ of compact support on $`[0,\infty)`$ we will obtain a real bounded test $`q_h`$ with nonnegative smoothing, satisfying
$$
 \begin{split}
   E_\gamma q_h&\to L^{1/4}\|b\|_2^2,\qquad
      e^{-h/2}\|q_h\|_{2,\gamma}\to0,\qquad
      e^{-h}\|q_h\|_\infty\to0,\\
     \liminf\int \mathcal T q_h\,dm_h
          &\ge L^{1/4}\int 2t
             \left(\int_0^\infty b(y)e^{-ty}\,dy\right)^2 d\nu(t).
 \end{split}                                                          \tag{23}
$$
For the outer profiles together, $`B>0`$, the test instead satisfies
$$
 \begin{gathered}
       E_\gamma q_h\to0,\quad e^{-h/2}\|q_h\|_{2,\gamma}\to B,\quad
                   e^{-h}\|q_h\|_\infty\to0,\\
          \liminf\int\mathcal T q_h\,dm_h\ge B^2 .                   \tag{24}
 \end{gathered}
$$
In the single-profile unit atom case of Theorem 2 the smoothing lower bounds can be taken over the whole right tail, i.e. the left side in the last lines can be replaced by the liminf of $`p_h(1)\inf_{y\ge x(v)\sqrt h}\mathcal T q_h(y)`$.

**The Hermite calculation.** Use $`p_k^{\rm He}`$ for the polynomials $`p_k`$ of [P, §5], to distinguish them from masses. For a block take
$$
       F(y)=e^{-\alpha y^2/2}
              \left(\sum_j b_{j,h}\,p_{N+j}^{\rm He}(\sigma y/a)\right)^2,
                         \qquad\alpha=a^{-2}-\rho^{-1}.             \tag{25}
$$
All coefficients here are real nonnegative, $`|j|\le J_h=o(\sqrt h)`$, and polynomially bounded. We will also use positive integrals and sums of such blocks with bounded total weights. As in [P, (16)–(18)], $`f(y)=E F(y+i sZ)`$ has smoothing $`F`$, is square integrable and has mean $`L^{1/4}\sum b_{j,h}^2`$. For (25) the amplitude has the form
$$
          C_h(\zeta)=
            \left(\sum_j b_{j,h}\sigma^j e^{j\zeta}
                                     (1+E_{j,h}(\zeta))\right)^2 .   \tag{26}
$$
The analytic periodic errors are uniformly $`o(1)`$ on any fixed compact band $`0<u_0\le\Re\zeta\le u_1`$. For a real positive argument $`u`$ down to the inner targets they remain $`o(1)`$ for that profile's indices provided $`N u^3\to\infty`$ and $`|j|=O(1/u_{\min})`$ with $`u_{\min}`$ the smallest positive argument considered and $`Nu_{\min}^3\to\infty`$.

For verification, [P, (18)] follows by extracting on the circle $`\sqrt N e^{-\zeta}e^{i\phi}`$. After taking out the value at zero, the angular average has integrand
$$
    e^{-ij\phi}\exp N\left(e^{i\phi}-1-i\phi
                         -\tfrac12 e^{-2\zeta}(e^{i\phi}-1)^2\right).
$$
Its modulus is bounded by $`\exp[-N(1-e^{-2u})(1-\cos\phi)]`$. The omitted Stirling correction in shifting the factorial by $`j`$ is $`\exp(O((1+j^2)/N))=1+o(1)`$. On fixed bands the same Gaussian argument as in [P] applies uniformly since $`j/\sqrt N=o(1)`$. On the real radius $`u`$ near zero use the scale $`(N G(u))^{-1/2}`$. Both the cubic error on bounded rescaled sets and the additional linear phase are $`O((Nu_{\min}^3)^{-1/2})`$, with Gaussian domination on the full rescaled interval. The asymptotic angular average is $`(2\pi N G)^{-1/2}(1+o(1))`$ in each case. The square in (26) removes the common sign $`\sigma^N`$. For global estimates the angular average is at most one in modulus, giving the pointwise bound of [P, §5] with an extra $`e^{|j|u}`$ allowed. In particular for the sums and integrals here, with some constants,
$$
   |F(\sqrt H z)|\le h^C
      \exp\{H(1/2+Q(z)/2-c\,{\rm dist}(z,\mathcal C)^2)+2J_h u\}.
                                                                         \tag{27}
$$
Since $`u\le C(1+{\rm dist}(z,\mathcal C))`$, outside any fixed tube the last term and the polynomial are absorbed into half the quadratic gap eventually. Thus the scaled area integral there is negligible.

**The inner band.** For (23) use only $`j=-k\le0`$ and set $`b_{-k,h}=\sqrt\delta\, b(k\delta)`$. On a fixed band around $`\tau`$ the sum in (26) is $`O(\sqrt\delta)`$ by geometric summation. Equation (11) with its Gaussian gap, plus (27) off the band, gives $`e^{-h/2}\|f\|_{2,\gamma}=O(\delta)+o(1)`$. The mean tends to the one in (23) by Riemann sums. At $`V+i\theta_\sigma`$ the signs cancel and the real-radius estimate gives
$$
             \delta C_h(V+i\theta_\sigma)
                        \to\left(\int_0^\infty b(y)e^{-ty}\,dy\right)^2
$$
uniformly in the profile parameter $`t`$. By (13) this gives the last line of (23) before capping, using only that profile.

**The outer bands.** For each outer profile choose $`J`$ with $`J\delta\to\infty`$, $`J/\sqrt h\to0`$. For each parameter $`t`$ in it use (25) with
$$
       b_{j,h}=\frac{\binom{2j}{j}}{4^j}
                         e^{-(\tau+\delta t)j}\quad(0\le j\le J),
$$
and weight the block by $`\sqrt{2\delta t}`$. Integrate against $`\nu_h`$, sum over the outer profiles, and divide the whole function by $`e^{d/2}\sqrt{W_0}`$. Denote the result by $`F`$. Its null mean tends to zero since the unweighted coefficient square sums are bounded. At the same profile's target of parameter $`t'`$ the unweighted block amplitude is
$$
         (1+o(1))\left(1-e^{V(t')-\tau-\delta t}\right)^{-1}.
$$
Indeed use (26), positivity and the binomial series of $`(1-z)^{-1/2}`$, whose truncated relative tail tends uniformly to zero here by $`J\delta\to\infty`$. By (13), multiplying by the target mass of (3), the block weight and the common normalization gives $`(1+o(1)) k(t,t')`$. Integrating over both parameters and keeping just these same-profile terms proves the last line of (24) for $`F`$.

We detail the norm estimate because a pointwise $`o(1)`$ in (26) alone would not justify it on narrowing angular intervals. On $`u=\tau+r/\sqrt H`$ for bounded $`r`$, the amplitude of each weighted block before common normalization differs in angular $`L^2`$ by $`o(1)`$ from
$$
                   \frac{\sqrt{2\delta t}}
                         {1-\sigma e^{-\delta t+i\theta}}.          \tag{28}
$$
To see this first work with the unsquared sum. Its coefficients at $`u=\tau`$ without the errors have $`\ell^{4/3}`$ norm $`O(\delta^{-1/4})`$, since $`\binom{2j}{j}/4^j\le C/\sqrt{1+j}`$. For bounded $`r`$ the change from $`e^{jr/\sqrt H}`$ on $`j\le J`$ is uniformly $`1+o(1)`$, and the omitted tail has $`\ell^{4/3}`$ norm $`o(\delta^{-1/4})`$. The errors $`E_{j,h}`$ on any fixed small closed band about $`\tau`$ have angular Fourier coefficients bounded by $`o(1)e^{-c|k|}`$ in mode $`k`$, uniformly in $`j`$, by analyticity and the same estimate on a larger band. Thus the absolute errors in the coefficients of the whole sum are bounded by convolution with this summable sequence. By the Fourier $`\ell^{4/3}\to L^4`$ bound, the unsquared error has $`L^4`$ norm $`o(\delta^{-1/4})`$. Squaring and inserting the weight proves (28). On the full small band the same argument without approximating gives the $`L^2`$ bound $`C\exp(2J|r|/\sqrt H)`$ for each weighted block. This may be integrated in (11) by the Gaussian gap since $`J=o(\sqrt H)`$; off the band use (27).

For bounded $`r`$ the inner products of (28) against each other converge as in (22), but without the factor $`W_0`$. With the area weight $`w_h`$ their limits are $`e^{2\tau-2 b_* r^2} k(t,t')`$ within a profile and zero between profiles. Thus after common normalization and radial integration in (11),
$$
                      e^{-h}\|f\|_{2,\gamma}^2\to B^2 .              \tag{29}
$$
This calculation treats $`\nu_h`$ as a measure on a compact interval; its number of atoms never enters.

**Capping and the whole tail.** In both constructions take $`q_h=f`$ on $`|y|\le\sqrt{2h}`$ and $`q_h=e^h/h`$ otherwise. The vertical line calculation [U, (19)–(20)] applies to (27), since the extra $`\exp(O(J_h u))`$ is $`\exp(o(h))`$ on bounded sets and is absorbed by the quadratic gap away from the ellipse. More explicitly, move the line for $`f(\sqrt h\,y)`$ to real part $`(1+\rho)\sqrt h\,y/2`$. The imaginary quadratic cancels; (27) leaves a bound of order
$$
        \exp\{h/2+h y^2/4+o(h)
                  -c h(1+y^2)1_{\{|y|\ge y_0\}}\}
$$
with fixed $`2x_2/(1+\rho)<y_0<\sqrt2`$, because beyond $`y_0`$ the line stays a fixed scaled distance from the ellipse and that distance grows at infinity. Hence $`\|q_h\|_\infty=o(e^h)`$, the scaled square norm changes by $`o(1)`$ and the mean by $`o(1)`$ (also use the Gaussian tail and the bounded scaled norm). For $`|t|\le x_3`$ the quadratic $`1/2+y^2/4-(y-t)^2/(2s^2)`$ on the discarded range has maximum at the nearer cutoff, and for $`|t|\ge x_3`$ the same holds on the retained range. The strict saving near that cutoff and strict concavity away from it give, as in [U, (20)],
$$
       \mathcal T q_h(t\sqrt h)\ge
       \begin{cases}
          F(t\sqrt h),& |t|\le x_3,\\
          (e^h/(2h))\Pr(|t\sqrt h+s Z|>\sqrt{2h}),&|t|>x_3 .
       \end{cases}                                                    \tag{30}
$$
Indeed on the relevant part the absolute integral of $`f`$ is at most $`\exp\{h(1-(\sqrt2-|t|)^2/(2s^2)-c')\}`$ for some $`c'>0`$, after reducing the strict saving to pay integration. The cap contribution dominates this even after its polynomial reduction. This proves (23) and (24).

For a single positive unit atom profile the same estimates hold on its full right tail. On the interval from the target to $`x_3\sqrt h`$, (26) gives, at real coordinate $`u\ge V`$, a uniform relative equivalent for $`F`$ proportional to
$$
                e^{H\Psi(u)}G(u)^{-1}\left(\sum_j b_{j,h}e^{ju}\right)^2.
$$
Its logarithmic derivative is positive eventually. Indeed $`\Psi'(u)\ge c u`$ on this range by $`I'(x)=x/\rho-\sqrt{x^2-x_1^2}/(\rho\sqrt L)>0`$ on the continued real radius through $`x_3`$ as checked below; the two possible negative logarithmic derivatives are bounded in modulus by $`C/u`$ for $`G^{-1}`$ and $`C/\delta`$ for the inner sum, while the outer sum is increasing. Since $`h\delta^2\to\infty`$ in the inner case these losses are negligible. For the asserted sign note that $`I'`$ in this continuation vanishes first at $`x_1/\rho`$, and $`x_1/\rho>x_3`$: indeed $`x_1^2/\rho^2=\sinh(2\tau)/\tau>2`$. For $`t>x_3`$, the second line of (30) has rate at least $`1-(\sqrt2-x_3)^2/(2s^2)> I(x_2)`$, the strict inequality following from $`I(x_2)=1/2+x_2^2/(2(1+\rho))`$ and $`x_2<x_3`$. Thus the lower bounds are valid on the full tail.

### 6. Matching the two prices on a single law

For either budget a bounded real test satisfies
$$
         E_P q_h\le E_\gamma q_h+
               c_j e^{-h/2}\|q_h\|_{2,\gamma}
                         +c_*e^{-h}\|q_h\|_\infty .                 \tag{31}
$$
This follows by Cauchy–Schwarz, expanding the square of the root density for Hellinger. For an admissible factor $`\eta`$, nonnegative smoothing gives $`E_P q_h\ge\eta\int\mathcal T q_h\,dm_h`$. Thus (24) implies $`\limsup\eta B\le c_j`$. Similarly (23) yields $`\limsup\eta\Lambda\le1`$ for each inner profile. Indeed the squared norm of the Laplace evaluation map
$$
            b\longmapsto\sqrt{2t}\int_0^\infty b(y)e^{-ty}\,dy
                              \quad\text{in }L^2(\nu)
$$
from $`L^2(0,\infty)`$ is $`\Lambda`$ by (4), and taking absolute values and approximation allow nonnegative continuous compactly supported $`b`$. By [S, Theorem 1] the local windows give their own eigenvalue bounds. This proves the upper half of (5) with no support condition; the tail extension in Theorem 2 follows for the same upper bound by the end of §5.

To embed **all** prescribed pieces at once, fix $`\eta>0`$ with $`\eta A<1`$. The total prescribed mass tends to zero and all prescriptions lie in $`I_h`$ eventually. Minimize the chi-square norm of the observed residual over priors on $`I_h`$ dominating $`\eta m_h`$. Let $`p_*`$ denote the minimizing observed density relative to $`\gamma`$ and put
$$
          c_h=e^{h/2}\|p_*-1\|_{2,\gamma},\quad
                  f_*=(p_*-1)e^{h/2}/c_h .
$$
The minimum exists by compactness as in [S, §6], and is positive because the Gaussian null prior is uniquely determined by the observation and is not compactly supported. We show
$$
                  c_h\longrightarrow\eta B .                         \tag{32}
$$
The lower bound follows from (24) and Cauchy–Schwarz applied to $`p_*-1`$. For the reverse, put
$$
 \begin{gathered}
     b_h=-\min_{t\in I_h}\mathcal T f_*(t),\qquad B_h=e^{h/2} b_h,\qquad
        f=\frac{e^{h/2}(f_*+b_h)}{1+B_h},\qquad F=\mathcal T f .
 \end{gathered}
$$
By conditional Jensen and the null tail bound $`B_h\ge-o(1)`$ as in [P, (23)]. Extract a subsequence with $`B_h/(1+B_h)\to X\in[0,1]`$. Then (14) holds with this $`X`$ and $`Y=1-X`$, because $`\|f_*\|_{2,\gamma}=1`$, $`E_\gamma f_*=0`$ and $`e^{-h/2}B_h/(1+B_h)=o(1)`$. Truncation to $`I_h`$ costs $`o(1)`$ in the null mixing mean by the same Jensen bound. The metric projection minimizes the linear functional with normal $`f_*`$ over the same constraints. Its residual prior beyond $`\eta m_h`$ may therefore be priced at a minimizing center of $`\mathcal T f_*`$. This gives
$$
             \frac{c_h+B_h}{1+B_h}=\eta\int F\,dm_h .
$$
Using (15),
$$
               X+\limsup\frac{c_h}{1+B_h}\le
                                   \eta A X+\eta B(1-X).             \tag{33}
$$
Since $`c_h\ge0`$ and $`\eta A<1`$, $`X=1`$ is impossible. Using $`\liminf c_h\ge\eta B`$ now forces $`X=0`$ and proves (32) on every subsequence. In particular if $`B>0`$, the second inequality in (15) is asymptotically saturated with $`Y=1`$.

In that case the normalized residual satisfies
$$
       \int_{\{|f_*|>\epsilon e^{h/2}\}} f_*^2\,d\gamma=o(1)
                                \quad\text{for every }\epsilon>0.     \tag{34}
$$
Indeed by §4 the area norm of $`e^{-h/2}f`$ is concentrated in every fixed scaled tube of the ellipse, and $`e^{-h/2} f-f_*\to0`$ in $`L^2(\gamma)`$. Thus [P, (26)–(27)] applies. Explicitly, let $`\mathcal S`$ be the area isometry of [P, §7]. Project its image onto the tube $`\Omega_h`$ in physical coordinates, which has area $`O(h)`$ and $`|\Re z|\le(x_2+\epsilon_0)\sqrt h`$ for a small enough fixed $`\epsilon_0`$. Then
$$
                 f_*=\mathcal S^*(1_{\Omega_h}\mathcal S f_*)+o_{L^2}(1).
$$
In Lebesgue square norm coordinates the kernel modulus of the isometry is $`C_\rho\exp(-c_\rho(\Re z-(1+\rho)y/2)^2)`$ by completing the square. Cauchy–Schwarz bounds the adjoint term in those coordinates by $`C\sqrt h`$ everywhere and gives negligible square mass for $`|y|>y_0\sqrt h`$ when $`2(x_2+\epsilon_0)/(1+\rho)<y_0<\sqrt2`$. On the central interval, after undoing the Gaussian weight it is uniformly $`o(e^{h/2})`$. There any threshold exceedance in (34) must have $`|f_*|`$ at most twice the absolute approximation error. This proves (34).

For $`B>0`$ it follows that
$$
       e^h\mathsf H^2(P_*,\gamma)
              =c_h^2\int\frac{f_*^2}
                         {(1+\sqrt{1+c_h e^{-h/2} f_*})^2}\,d\gamma
                              \longrightarrow\frac{\eta^2 B^2}4 ,    \tag{35}
$$
by bounded convergence in $`f_*^2\,d\gamma`$ probability. For $`B=0`$ the same limit follows from (32) since Hellinger squared is at most chi-square. Consequently every $`\eta`$ strictly below the right side of (5) is feasible eventually even under the support restriction. This proves (5), and the atom constructions also give the required tail lower bounds.

### 7. Testing and uniform interpolation

Suppose $`\eta A<1`$ and first $`B>0`$. The simple alternative $`P_*`$ of §6 is in the required family, and under $`h=\log n`$ its density relative to the null is $`1+c_h f_*/\sqrt n`$. By (32), (34) and [R, §3] its product log likelihood ratio has limiting normal laws with variance $`(\eta B)^2`$ and respective means $`-(\eta B)^2/2`$ and $`(\eta B)^2/2`$. Indeed the linear term obeys the triangular-array central limit theorem, the maximum increment tends to zero in probability, and the quadratic sum concentrates by truncation at $`\epsilon\sqrt n`$ using (34). The product likelihood has bounded second moment $`(1+c_h^2/n)^n`$, yielding the tilted limit. This proves the lower bounds of (6). For the matching upper bounds use [R, Lemma 2] on
$$
                 U_n=(q_h-E_\gamma q_h)/n
$$
with the test of (24). Here $`\|U_n\|_\infty=o(1)`$, $`n E_\gamma U_n^2\to B^2`$ and $`\liminf\inf n E_P U_n\ge\eta B^2`$ on all alternatives. The lemma checks the empirical sum of squares as well as the score sum, so no variance assumption on the alternatives is needed. The same argument holds for the full tail of Theorem 2 by (30) and the monotonicity estimate. If $`B=0`$, (32) makes the product chi-square tend to zero for the chosen alternative, proving (6) by constant tests in the opposite direction.

If $`\eta A>1`$, every alternative has $`n\mathsf H^2\to\infty`$ uniformly by the upper bound in (5) for every fixed $`c_*`$, including the tail variant. The compactification and maximum-affinity argument of [S, §8] applies verbatim to the positive-measure constraint and to the tail. It gives a single test for which both errors tend to zero. This proves all testing statements.

Finally the unit-atom case of (5) proves the endpoint equivalents (8) by a diagonal argument. Given any sequence $`v_\ell`$ approaching an endpoint and phases $`d_\ell`$ modulo $`4\tau`$, for each $`\ell`$ choose $`h_\ell`$ as large as desired with
$$
                  -h_\ell-\tfrac12\log h_\ell\equiv d_\ell
                                                   \pmod {4\tau}.
$$
By [P, Theorem 1] at that **fixed interior point**, for chi-square radius $`c e^{-h_\ell/2}`$ we can ensure relative error at most $`1/\ell`$ for the predicted point mass $`\mathcal P_c(v_\ell,d_\ell)D_{h_\ell}(v_\ell)`$, and choose the parameters to satisfy (7). The unit-atom result of this paper along the same sequence then gives (8). The fixed-interior formula of [P] is uniform on compact subintervals (with a continuous positive periodic factor), and the endpoint equivalents just proved apply to every sequence converging to an endpoint under (7). Passing to subsequences in the compact closed interval $`[0,\tau]`$ gives the full relative assertion, for both budgets and for points and tails.

Inside (7) one can therefore use the periodic formula without first deciding whether to replace the phase by an endpoint equivalent. The two different prices in (5) describe more than this matching: they determine which spectra and which quadratic energies can coexist in one mixing distribution.
