# A three-parameter transition in the locking of two grids
## From logarithmic onset to a jump, and an exact least-gain direction

*Research draft. The question is about a local interval optimization, not an additional term in a coding formula. No external review or formal verification.*

> **导读**　两把尺的相对格距、伸缩比、权重可以一起调。按哪种顺序调很要紧。把伸缩比和权重的乘积误差当成新变量，三种起动方式就出现在同一张图里：一种慢到只按对数开动，一种立即跳到正速，中间恰有一条线把锁定区压成一点。
>
> 还有个逆问题：格距已错开，改伸缩比和权重，能不能把两把尺协同微调的好处也抵掉？算出最低收益后，只有格距比为半格这一处能抵掉整个二阶项。这并不意味着配准仍然精确。

### 1. Problem and normal form

We use [J, A jump in speed at a flat first variation](a-jump-in-speed-at-a-flat-first-variation.md), §§3–6, especially its comparison (12), with the stationary formulation of [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md), Theorems 1–2. For fixed noncentral shape the corresponding formula on a different scale is in [A, Alternating strains at a half-integer grid resonance](alternating-strains-at-a-half-integer-grid-resonance.md). Here the shape is a coordinate at the **actual** dilation, not at the limiting dilation. This allows either sign of the averaged potential, and its complete cancellation.

Take an odd integer $`k=2\delta+1\ge3`$, $`M=j+1/2`$ with j a nonnegative integer, and write

```math
 \begin{gathered}
     l=M+r,\qquad B=k+d,\qquad a=1/2+\eta,\\
     p=\frac{B(1-a)}{B-a},\qquad q=1-p,\qquad
            a=\frac{Bq}{B-p},\quad \beta=\frac{B-p}q,\\
     c=p,\quad b=q,\qquad w=b\beta^2(1+p)/12,\qquad
             c_0=6(l^3 w-c(2-p)/12).
 \end{gathered}                                                    \tag{1}
```

All three offsets are small and $`c_0>0`$. For two jointly stationary, locally finite grids unbounded in both directions and of total intensity $`1+1/l`$, let $`e_i(s)=(s-u)(v-s)`$ on a gap $`[u,v]`$ of grid i (root 0, leaf 1). Put

```math
 \begin{split}
 f(s)&=c_0e_0(s)+\min_x\{c[x^2+e_0(s+x)]
                           +b[x^2+\beta^2 e_1(s+x/\beta)]\},\\
 G(r,d,\eta)&=l^3+l^2-\inf E f(0)/w .
 \end{split}
```

This is the normalized gain over independent regular grids with uniform phases. By [P] one can impose fixed compact positive gap bounds for the lower cost estimate, uniformly in these parameters. For grids containing both endpoints of an interval of length $`n/(1+1/l)`$, n gaps in total and all arguments restricted to the interval, the corresponding value differs by $`O(1/n)`$.

Use the constants

```math
 \begin{gathered}
 C=\frac{12}{k(k-1)(3k-1)},\quad \alpha=\frac{Mk}{k^2-1},\qquad
 K_0=\frac{3M}{M+1},\qquad
 \lambda=\frac{C^2(k^2-1)^2}{48M^2},\quad s=\lambda/12,\\
 S(x)=4\,{\rm dist}(x,\tfrac12\mathbb Z)^2,\qquad
             K=K_0-\lambda S,\qquad \overline K=K_0-s,\\
 {\cal R}=j/32+(jM/4)S,\qquad
 R=\frac{C^2\overline{\cal R}}{12M^3},\qquad
 T=\alpha^2\lambda+\frac{C^2j}{48M^2}.
 \end{gathered}                                                    \tag{2}
```

Bars denote averages over period one half, so $`\overline S=1/12`$, and $`K\ge .9K_0>0`$. In phase formulas the argument of S and K is understood modulo one half.

Choose a scale $`t>0`$ and set

```math
    \tau=r/t,\qquad \sigma=d/t,\qquad \gamma=d\eta/t^2,\qquad
    J_0=K_0\tau+\alpha s\sigma,\quad \nu=J_0/\overline K,\quad
    u=C\gamma/2-T\sigma^2 .
```

In particular one can take $`t=\sqrt{r^2+d^2+|d\eta|}`$ unless both r and d are zero, when $`G=0`$. Define

```math
 \begin{split}
 W&=-(\alpha^2s+R)\sigma^2+u(S-1/12),\qquad W_*=\min W,\\
 F(z)&=\overline{\sqrt{K(W-z)}}\quad (z\le W_*),\qquad
                 J_c=F(W_*).
 \end{split}                                                       \tag{3}
```

Take $`z=W_*`$ if $`|J_0|\le J_c`$, and otherwise solve $`F(z)=|J_0|`$ with $`z<W_*`$.

**Theorem 1.** Uniformly for bounded $`\tau,\sigma,\gamma`$, for all sufficiently small $`t>0,\ |\eta|`$,

```math
     G(r,d,\eta)/t^2={\cal G}(\tau,\sigma,\gamma)
                              +O(\sqrt t+|\eta|),\qquad
     {\cal G}=-K_0\tau^2-z.                                       \tag{4}
```

There is a nonnegative continuous function D of two variables such that

```math
 \begin{split}
 {\cal G}
  &= \frac{K_0s}{\overline K}(\tau+\alpha\sigma)^2+R\sigma^2
                   +D(\nu,u+\lambda\nu^2),\\
 D(\nu,h)&\asymp \frac{h^2}{\nu^2+|h|}\qquad ((\nu,h)\ne(0,0)),\\
 D(\nu,h)
   &=\frac{h^2}{4\nu^2}\overline{\frac{(S-1/12)^2}{K}}
                +O\left(\frac{|h|^3}{\nu^4}\right)
                         \quad (|h|=o(\nu^2),\ \nu\ne0).
 \end{split}                                                       \tag{5}
```

Here $`D(0,0)=0`$; all comparison constants may depend on k and M.

This includes approaches with $`|\eta|\gg t`$. At fixed $`p=k/(2k-1)`$ one has $`\gamma=-\sigma^2/[4k(k-1)]+O(t)`$; (3) recovers the negative slope of [J]. At the central shape held **exactly** one has $`\gamma=0`$, not that value. When $`\sigma=0`$ as a limiting coordinate, $`\gamma`$ need not vanish.

### 2. The phase diagram

For fixed limiting parameters in (3), the mean scaled speed on the moving side is

```math
       {\cal V}=\frac{\operatorname{sgn}J_0}{I(z)},\qquad
                     I(z)=\overline{\sqrt{K/(W-z)}} .              \tag{6}
```

Speed here uses the continuous lifts $`F_i`$ increasing by one, linearly, across each gap of grid i. In a stationary near-minimizer with the common bounds and excess over the optimal cost $`o(t^2)`$, take

```math
    \phi=F_0-MF_1-\delta M\pmod {1/2},\qquad v_t=M\phi'/t.
```

Equation (6) gives $`\lim Ev_t`$. In strict lock this limit is zero.

**Theorem 2.** In the limiting problem there are three different behaviors at the edge. For the onset statements vary $`\tau`$ with $`\sigma,\gamma`$ fixed, and put $`e=|J_0|-J_c\downarrow0`$ from the moving side.

1. If $`u>0`$, the stopped phase is zero. At the boundary only the stopped phase law and speed are possible. One has

```math
       |{\cal V}|\sim\sqrt{u/K_0}/\log(1/e),\qquad
        W_*-z\sim 2\sqrt{u/K_0}\,e/\log(1/e).                      \tag{7}
```

2. If $`u<0`$, the stopped phase is $`1/4`$. The limiting speed jumps in magnitude to

```math
       \frac{\sqrt{-u}}{\overline{\sqrt{K/(1/4-S)}}}>0 .
```

At equality every mixture of the stopped law and the moving boundary law is possible, with the corresponding mixture of mean speeds.
3. If $`u=0`$ the interval of lock has zero width. The mean speed is $`J_0/(\overline{\sqrt K})^2`$. At $`J_0=0`$ every phase law can occur and the mean speed vanishes.

For $`u\ne0`$ the half-width in $`\tau`$ is exactly $`\sqrt{|u|}`$ times a positive constant depending on the sign, k and M. The moving phase law is proportional to $`\sqrt{K/(W-z)}`$ times Lebesgue measure. The limits here concern stationary spatial observations, not samples at knots. They apply along any sequence on which the three scaled parameters converge; the onset statements are taken **after** this limit.

### 3. Why the product coordinate suffices

We check the uniformity in (4), as simply inserting a varying weight into a nonuniform expansion at fixed p would not suffice. Keep the notation of [J, §§3–5]. Thus the strains are $`\xi=x-1,\ \zeta=y-M`$ for lengths x,y; Q denotes the marked sums per unit length of $`(x+2)\xi^2`$ and $`(y+2M)\zeta^2`$ combined. For a unit profile $`P_a`$ of period one, use

```math
 P_a(z)=
 \begin{cases}
 z^2/(2(1-a)),&0\le z\le(1-a)/2,\\
 1/8-(1/2-z)^2/(2a),&(1-a)/2\le z\le1/2
 \end{cases}
```

and even reflection. Put $`U_a=x^2P_a(F_0)`$ and $`P=P_{1/2}`$; thus $`S=(P')^2`$. The mixed term of [J, (9)] is

```math
 C(B,p){\cal T}_B(U_a),\quad C(B,p)=\frac{24pq}{B(B-1)(B-p)(1+p)},\quad
 {\cal T}_B(U)=
 \left\langle\sum_y\left\{\int_{z_h-(B-1)y/2}^{z_h+(B+1)y/2}U
                  -B\int_{z_h}^{z_h+y}U\right\}\right\rangle ,
```

where $`z_h`$ is the leaf start and brackets with a sum denote expected marks per unit length. Write $`H[u_i]`$ for [J, (7)] sampled on root gaps, and $`P'[\theta_h]`$ on leaf gaps, with
$`u_i=MF_1(w_i)+\delta M,\ \theta_h=F_0(z_h)-\delta M`$, $`w_i`$ the root start. The letter u with a subscript is separate from the scalar slope in (3).

For $`Q=O(t^2)`$ we have, in place of [J, (10)],

```math
 \begin{split}
 C(B,p){\cal T}_B(U_a)={}& C{\cal T}_k(U_{1/2})
     +t\sigma C E[H[u_i]\xi-(k/2)P'[\theta_h]\zeta]\\
   &+t^2\gamma C E[S(\phi)/2-1/24]+O(t^2(t+|\eta|)).
 \end{split}                                                       \tag{8}
```

Indeed the bounds in [J, §3] give $`{\cal T}_k(U_a)=O(Q)`$ also with one shape derivative: the profile differentiated in a is spatially Lipschitz, and the integer finite difference has separate cancellation on even and odd offsets. At $`a=1/2`$ the first dilation derivative at k is the bracketed linear term plus $`O(Q)`$, and the second is $`O(\sqrt Q)`$. Changing dilation or shape changes the second derivative by $`O(|d|+|\eta|)`$. For the mixed derivative use $`\partial_aP_a=(P_a')^2/2`$ on both pieces; it is Lipschitz in both parameters on this neighborhood of shapes. The averaged derivative of the two profiles a half-step apart, less the derivative of the mean, is $`S/2-1/24+O(|\eta|)`$. The local phase and length replacements in this derivative cost $`O(\sqrt Q)`$. Thus the new terms before imposing $`Q=O(t^2)`$ cost errors bounded by a constant times

```math
 (|\eta|+|d|)Q+
 |d\eta|(\sqrt Q+|\eta|)+d^2(\sqrt Q+|\eta|+|d|).
```

Here we also used **the actual variation of the prefactor**. From (1), $`p-p_*=O(|\eta|+|d|)`$, $`p_*=k/(2k-1)`$. Its change multiplying the first dilation derivative costs $`O((|d\eta|+d^2)\sqrt Q)`$, included above. Since $`|d\eta|+d^2=O(t^2)`$, the coercive bound at zero of [J, end of §3] perturbs by $`O((|\eta|+t)Q+t\sqrt Q+t^2)`$, proving $`Q=O(t^2)`$ for any competitor of excess at most $`O(t^2)`$. This proves (8).

The recentering [J, (12)] only uses $`C{\cal T}_k(U_{1/2})`$, so is unchanged. For clarity, use

```math
 \begin{gathered}
 L=-C(k^2-1)P'/(2M),\qquad
 v=\frac{J_0}{F(z)}\sqrt{\frac{W-z}{K}},\qquad
 h_0=2Kv-2(K_0\tau+\sigma\alpha\lambda S),\\
 A_0=-(v-\tau)/(M(M+1)),\qquad A_1=-\sigma CH/(6M^3),\\
 Z_+=\tau+M(v-\tau)/(M+1),\qquad Z_-=-L(v+\sigma\alpha)/6 .
 \end{gathered}                                                    \tag{9}
```

Take $`v=0`$ when $`F(z)=0`$. The first ratio in v has magnitude at most one. In particular v is uniformly Hölder of exponent one half, also when the sign or magnitude of u changes; $`h_0`$ has mean zero. The centered strains are $`\xi-t(A_0+A_1)`$, $`\zeta-t(Z_++Z_-)`$ at their marks. The linear coefficients after recentering are $`-Mh_0,h_0`$ as in [J, (17)], and the constant phase term in (8), after subtracting the two oscillatory responses, becomes

```math
 C\gamma(S/2-1/24)
       -\sigma^2\{\alpha^2\lambda S+C^2{\cal R}/(12M^3)\}=W.
```

Here $`S`$ takes the same value on both leaf marks of a nominal pair. By the stationary primitive identity $`E h_0(\phi)v_t=0`$, the excess divided by $`t^2`$ is bounded below by

```math
 K_0\tau^2+z+E(W-z-Kv^2)
 +c_1t^{-2}(\text{sum of mean squared centered strains})
 -O(\sqrt t+|\eta|)                                               \tag{10}
```

with $`c_1>0`$. The two displayed corrections are nonnegative. The two-sided estimate of [J, (12)] applies on the recovery grids [J, (19)]: choose a minimizing phase in lock, traverse with speed $`t v/M`$ otherwise, and add the zero orbit-sum root correction and the alternating leaf correction. These preserve intensity and the residual strains are uniformly $`O(t^{3/2})`$. The slack is uniformly Lipschitz and zero along this trajectory. The proof only uses the bounds just checked on (9), not the sign of u. This proves (4).

### 4. Speeds, including the flat case

Pass to converging scaled parameters. All functions in (9) converge uniformly with their parameters: even when the limiting denominator in v vanishes, $`\sup|W-z|\to0`$. As in [J, §6], (10) forces the limiting phase law $`\mu`$ to live on zero slack, and $`v\mu`$ to equal a constant times uniform probability. Indeed the centered strains vanish in square norm after scaling, and the half-alternating and root orbit corrections integrate to zero against every continuous phase test. Thus $`E v_t\to\int v\,d\mu`$ along this subsequence. In the moving case v is never zero and normalization gives (6). In strict lock the slack is positive except at the minimum. At equality with $`u\ne0`$, off its sole minimum the density must be proportional to $`1/|v|`$. At a corner this is integrable, allowing the whole segment of mixtures by [J, §6] (traverse by the inverse time integral or stop at the singular point). At a quadratic minimum it is not integrable, permitting only the stopped law. For this reconstruction at limiting boundary parameters one may use the limiting v in (9) and in the lifts, retaining the actual r in the intensity: changes in the linear coefficients are $`o(1)`$ and in scaled excess $`o(1)`$ as well. This does not require imposing the limiting parameters exactly.

If $`u=0`$, the root formula outside lock gives $`W_*-z=J_0^2/(\overline{\sqrt K})^2`$. When also $`J_0=0`$, v is identically zero; take the stationary point at any chosen phase in the construction of §3, then mix to realize any desired law. This proves the flat assertions.

Finally let $`u>0`$ and $`\zeta=W_*-z>0`$ in (6). Then

```math
 I(z)=4\int_0^{1/4}\frac{\sqrt{K_0-4\lambda x^2}}{\sqrt{\zeta+4ux^2}}\,dx
      =\sqrt{K_0/u}\log(1/\zeta)+O(1)
```

for fixed u. Integrating $`I/2`$ from zero to $`\zeta`$ gives $`e\sim\sqrt{K_0/u}\,\zeta\log(1/\zeta)/2`$, proving (7). For $`u<0`$ monotone convergence gives the other formula. The half-width follows from $`J_c/K_0`$. This proves Theorem 2.

### 5. A square-completion for the solution of the integral equation

Define $`D=\overline W-\overline K\nu^2-z`$. By Cauchy–Schwarz

```math
        \overline K^2\nu^2=J_0^2\le F(z)^2
                    \le\overline K\,(\overline W-z).
```

For equality at both comparisons it is necessary and sufficient that $`W-z=\nu^2 K`$ identically. Indeed this gives (3) with the indicated z, and includes the case of an identically zero square root. Thus $`D=0`$ exactly when $`h=u+\lambda\nu^2=0`$. Since

```math
       W-z=K\nu^2+h(S-1/12)+D ,
```

the rule defining z is equivalently to take the least D making this function nonnegative and its square root paired with $`\sqrt K`$ at least $`\overline K|\nu|`$. This proves dependence only on $`\nu,h`$, continuity, and
$`D(a_1\nu,a_1^2h)=a_1^2D(\nu,h)`$. Substitution of the mean of W into (4) now gives the first identity in (5), since

```math
 -K_0\tau^2+(\alpha^2s+R)\sigma^2
            +\frac{(K_0\tau+\alpha s\sigma)^2}{K_0-s}
       =\frac{K_0s}{K_0-s}(\tau+\alpha\sigma)^2+R\sigma^2.
```

By scaling, the small h expansion reduces to $`\nu^2=1`$. In a neighborhood of $`D=h=0`$ the radical is strictly positive and hence

```math
 0=\frac D2-\frac18\overline{\frac{(h(S-1/12)+D)^2}{K}}
                         +O((|h|+|D|)^3).
```

Thus $`D=O(h^2)`$, giving the last assertion of (5). The quadratic coefficient is positive. Away from h zero on $`\nu^2+|h|=1`$, compactness bounds D above and below by positive constants, proving the remaining comparison.

### 6. Adjusting two parameters at once

The normal form describes the weakest possible gain even when the shape can change with the spacing. The minimization below is local in d and $`\eta`$, but over an entire fixed neighborhood, not an imposed scale. Put

```math
 \begin{gathered}
    P_*=\frac{K_0s}{\overline K},\qquad
    \sigma_*=-\frac{P_*\alpha}{P_*\alpha^2+R},\qquad
    \nu_*=\frac{K_0+\alpha s\sigma_*}{\overline K},\\
    \eta_*=\frac{2(T\sigma_*^2-\lambda\nu_*^2)}{C\sigma_*},\qquad
    Q_*=\frac{P_* R}{P_*\alpha^2+R}.
 \end{gathered}
```

**Corollary 3.** For a sufficiently small fixed $`\epsilon>0`$, as $`r\to0,\ r\ne0`$,

```math
 \begin{split}
 \min_{|d|,|\eta|\le\epsilon}G(r,d,\eta)
       &=Q_* r^2+O(|r|^{5/2}),\\
 d_{\rm min}&=\sigma_*r+O(|r|^{5/4}),\qquad
 \eta_{\rm min}=\eta_*r+O(|r|^{5/4}).
 \end{split}                                                       \tag{11}
```

The location estimates hold for every minimizer. When $`M\ge3/2`$, $`Q_*>0,\ \eta_*>0`$, and in fact

```math
                 G\asymp r^2+d^2+|d\eta|
```

in a neighborhood of zero. When $`M=1/2`$, $`Q_*=0,\ \sigma_*=-1/\alpha,\ \eta_*=0`$. In this case comparability holds outside any fixed open cone in the normalized coordinates about the only two exceptional points

```math
     \tau^2+\sigma^2+|\gamma|=1,\qquad
                          \tau=-\alpha\sigma,\quad\gamma=0.        \tag{12}
```

The radius of the neighborhood may depend on the cone.

Proof. For normalized coordinates the expansion (4) has absolute error at most $`C_1(\sqrt t+|\eta|)`$ with $`C_1`$ fixed. In (5) all three contributions are nonnegative. If $`R>0`$, vanishing requires all three coordinates zero. If $`R=0`$, vanishing requires $`\tau=-\alpha\sigma`$, so $`\nu=\tau`$ and $`h=C\gamma/2`$, giving precisely (12). Compactness gives the comparisons.

The gain is continuous by [P], so a minimum exists. At $`r\ne0`$ use $`t=|r|`$ for the trial $`d=\sigma_*r,\eta=\eta_*r`$. Simultaneously reversing $`\tau,\sigma`$ with $`\gamma`$ unchanged does not affect $`{\cal G}`$. Then $`h=0`$; the remaining quadratic is minimized by $`\sigma_*`$. This proves the upper estimate in (11). For a minimizer $`d=O(|r|),\ |d\eta|=O(r^2)`$: where $`r^2/(r^2+d^2+|d\eta|)`$ is sufficiently small, the normalized coefficient is bounded below away from zero, and $`\epsilon`$ can be chosen so that the error does not exhaust this margin. Thus $`t=|r|`$ is now a bounded-coordinate scale with bounds independent of a further decrease of $`\epsilon`$. Use $`\tau=1,\ \sigma=d/r,\ \gamma=d\eta/r^2`$ by the same symmetry. By (5),

```math
 {\cal G}=Q_*+(P_*\alpha^2+R)(\sigma-\sigma_*)^2+D(\nu,h).
```

As $`\sigma_*\ne0`$, a further fixed decrease of $`\epsilon`$ excludes $`|\sigma|\le|\sigma_*|/2`$ by (4). Consequently $`\eta=O(|r|)`$, so the error in (4) is $`O(\sqrt{|r|})`$. This proves (11) for the value, and gives $`|\sigma-\sigma_*|+|h|=O(|r|^{1/4})`$ by (5). Solving for $`\eta`$ gives the location bound. For the sign use

```math
   \nu_*/|\sigma_*|=\alpha+R/(\alpha s),\qquad
   T-\lambda(\nu_*/\sigma_*)^2
      =\frac{C^2j}{48M^2}-24R-\lambda\left(\frac R{\alpha s}\right)^2.
```

When $`j\ge1`$ this is strictly negative since $`24R=C^2j(1/16+M/24)/M^3`$. $`\square`$

Thus the apparent loss of quadratic gain at the smallest half-integer is not a property of the fixed-ratio path in [J]. It requires simultaneous tuning of the shape and dilation and disappears off two specific normalized directions. Formula (11) alone gives no nonzero equivalent on those directions.
