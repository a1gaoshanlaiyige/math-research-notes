# Phase locking at an integer grid resonance
## A continuum law derived from two freely moving grids

*Research draft, not externally reviewed or formally verified. This concerns an interval minimization problem, not a new remainder estimate for codes.*

> **导读**　两把尺接近整数配准时，有两种不同的误差：格距比偏离整数、伸缩比偏离整数。前者是一阶、后者是二阶时，恰好出现从锁相到相位滑移的转变。最优相对相位的分布从一个点变成一条可以写出的密度。刚开始滑移时，转速按对数倒数趋于零。
>
> 弹性相位模型和对数规律本身都有经典先例。这里要证明的是，允许两把尺任意变格距、任意联合布局的原问题，确实服从给定势能和刚度的连续律，且最优值有三阶误差控制。只把两把尺设成等距，或事先假定格距缓慢变化，都不能给出下界。

### 1. Two independent ways of approaching resonance

For two grids of knots on the line write $`e_i(s)=(s-u)(v-s)`$ on a cell $`[u,v]`$ of grid i. The cost at s is

```math
 f(s)=c_0e_0(s)+\min_d\{c[d^2+e_0(s+d)]
                      +b[d^2+\beta^2 e_1(s+d/\beta)]\}.           \tag{1}
```

Use jointly stationary grids, locally finite and unbounded in both directions. A cell length at the origin is sampled proportionally to length, not by sampling a typical knot. Fix $`c,b>0`$, write $`p=c/(c+b),\ q=1-p`$, and put

```math
 \begin{gathered}
 B=p+q\beta,\qquad w=b\beta^2(1+p)/12,\qquad
             c_0=6\{l^3w-c(2-p)/12\}.
 \end{gathered}
```

We take parameters near **two** integers

```math
              B=k+\sigma t^2,\qquad l=M+\tau t,\qquad
           k\ge2,\quad M\ge1,\qquad t\downarrow0 .                \tag{2}
```

Thus $`\beta>1,\ c_0>0`$ for small t, using
$`c(2-p)/(12w)\le1/9`$ at $`B=k`$. Take total intensity $`\nu=1+1/l`$, and define the normalized excess

```math
          E_t=\inf\frac{E f(0)}{w}-(l^3+l^2).                     \tag{3}
```

It is nonpositive: under independence the best grids have spacings $`1,l`$ with uniform phases and realize zero excess. Equivalently $`E_t=(\alpha-{\cal I})/(w\nu^2)`$ in the notation of [R, When independent grid phases are optimal](when-independent-grid-phases-are-optimal.md). We use the registration identity of [R, §§2,4–5], and the stationary and finite equivalences of [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md), Theorems 1–2. In particular one may work with a minimizing law having all gaps in a common compact subinterval of $`(0,\infty)`$, uniformly for parameters in compact ranges near resonance.

Define the constants and the one-periodic function

```math
 \begin{split}
 a&=\frac{kq}{k-p},\qquad
 C=\frac{24pq}{k(k-1)(k-p)(1+p)},\qquad K=\frac{3M}{M+1},\\
 U(d,e)&=
   \begin{cases}
      \min(d,e)^2/(2(1-a)),& |d-e|\ge a(d+e),\\
      ((d+e)^2-(d-e)^2/a)/8,& |d-e|\le a(d+e),
   \end{cases}\\
 P_1(\theta)&=U(\theta,1-\theta)\qquad (0\le\theta\le1),\\
 W(\theta)&=\sigma C\{P_1(\theta)-(1+a)/24\}.                     \tag{4}
 \end{split}
```

Here $`0<a<1`$ and W has zero mean. Let $`m_W=\min W`$, and

```math
              \tau_c=\frac1{\sqrt K}\int_0^1\sqrt{W-m_W}.
```

If $`|\tau|\le\tau_c`$ set $`z=m_W`$. Otherwise take the unique $`z<m_W`$ satisfying

```math
                    \int_0^1\sqrt{W-z}=\sqrt K\,|\tau|.             \tag{5}
```

**Theorem 1.** Uniformly for $`\sigma,\tau`$ in bounded sets, with $`c,b,k,M`$ fixed,

```math
                   \boxed{\quad E_t=t^2(K\tau^2+z)+O(t^3).\quad}   \tag{6}
```

On a finite interval of length $`N/\nu`$ with a total of N cells, including endpoints on both grids and constraining shifts to the interval, the normalized optimal average satisfies (6) with an additional $`O(N^{-1})`$, by [P, Theorem 2]. The coefficient in (6) is strictly negative for every $`\sigma\ne0`$, by strict Jensen applied to the nonconstant square root. When $`\sigma=0`$ the formula gives zero to this order, not an equality assertion at nonzero t.

Here is a precise phase statement. Let $`F_i`$ increase linearly by one on each cell of grid i, taking integer values at knots. Denote by $`\phi`$ the relative phase

```math
      \phi=F_0-M F_1-\delta M\pmod1,\qquad \delta=(k-1)/2 .
```

The derivative of a lift, defined almost everywhere, is independent of the choices of integers. Consider stationary near-minimizers with cost within $`o(t^2)`$ of (3) in normalized units, with gaps uniformly bounded above and away from zero. This includes a selection of exact minimizers.

**Theorem 2.** Fix $`\sigma\ne0,\tau`$. At $`|\tau|\le\tau_c`$, the law of $`\phi(0)`$ tends to the point mass at the unique minimum of W on the circle (zero for positive $`\sigma`$, one half for negative $`\sigma`$), and $`M E\phi'(0)/t\to0`$. For $`|\tau|>\tau_c`$, put

```math
                 v(\theta)=\operatorname{sgn}(\tau)
                                       \sqrt{(W(\theta)-z)/K}.
```

Then

```math
       \operatorname{law}(\phi(0))\Longrightarrow
          \frac{|v(\theta)|^{-1}d\theta}{\int_0^1|v|^{-1}},\qquad
       \frac{M E\phi'(0)}{t}\longrightarrow
             \frac{\operatorname{sgn}(\tau)}{\int_0^1 |v|^{-1}} .  \tag{7}
```

The absolute limit speed at the right in (7), as $`|\tau|\downarrow\tau_c`$, is equivalent to

```math
             \frac{\sqrt{\kappa/K}}{|\log (|\tau|-\tau_c)|},
    \qquad \kappa=
     \begin{cases}
        \sigma C/(2(1-a)),&\sigma>0,\\
        |\sigma| C/(2a),&\sigma<0 .
     \end{cases}                                                  \tag{8}
```

The order of limits in this last assertion matters.

The classical analogy is with a string in a periodic potential. For comparison see [V. L. Pokrovskiĭ and A. L. Talapov, *Phase transitions and vibrational spectra of almost commensurate structures*](https://jetp.ras.ru/cgi-bin/dn/e_048_03_0579.pdf), Sov. Phys. JETP 48 (1978), especially (1)–(3) and the discussion of the classical logarithmic law. Our starting problem is (1) with a minimum over a shift at each point, no given substrate, and no hypothesis of slowly varying displacements. The reduction to (4)–(6) is proved below without a continuum approximation assumption.

### 2. Integrated identities and size of the deviations

Use $`\langle\sum\rangle`$ for an expected sum per unit length with cells marked at their left endpoints. All estimates until the final minimization are for grids with the common gap bounds of §1. Their constants may depend on those bounds. Averages at a point are denoted by E and use the origin unless otherwise specified. Denote the gaps by x on grid zero (the root) and y on grid one (the leaf). Write

```math
                  \xi=x-1,\qquad \zeta=y-M .
```

The fields $`\xi(s),\zeta(s)`$ use the cells containing s. For any fixed a as in (4), use $`U_a`$ on the whole root grid by evaluating U at the two distances to the ends of the cell. For $`\rho>1`$ and a bounded function V of location let

```math
 \mathcal T_\rho(V)=
    \left\langle\sum_{[z_j,z_j+y_j]}
       \left\{\int_{z_j-(\rho-1)y_j/2}^{z_j+(\rho+1)y_j/2} V(s)\,ds
                         -\rho\int_{z_j}^{z_j+y_j}V(s)\,ds\right\}\right\rangle .
```

We use this only for jointly stationary fields. The registration identity [R, (7),(8),(10),(17)] gives for the excess of this configuration

```math
 l^3\left\langle\sum_x \xi^2(x+2)\right\rangle+
 \left\langle\sum_y(\zeta-\tau t)^2(y+2l)\right\rangle+
                      C(B)\mathcal T_B(U_{a(B)}).                \tag{9}
```

Here $`a(B), C(B)`$ are given by (4) with B in place of k; the dilation identity uses real B before any integer cancellation. The first two terms follow by subtracting the common tangent at spacings $`1,l`$: both cell counts have coefficient $`-2l^3`$ and their sum per unit length is $`\nu`$.

Put

```math
       \mathcal Q=M^3\left\langle\sum_x\xi^2(x+2)\right\rangle+
                  \left\langle\sum_y\zeta^2(y+2M)\right\rangle .
```

We will prove the following stronger, recentered version of coercivity at exact registration. Let A and Z denote bounded Lipschitz functions of phase with common fixed bounds, evaluated at the left endpoint of the respective cell in a marked sum. Set

```math
  \mathcal Q_{A,Z}=M^3\left\langle\sum_x(\xi-tA)^2(x+2)\right\rangle+
                  \left\langle\sum_y(\zeta-tZ)^2(y+2M)\right\rangle .
```

**Lemma 3.** For some $`d_0>0`$, with $`\mathcal Q=O(t^2)`$,

```math
              \mathcal Q_{A,Z}+C\mathcal T_k(U_a)
                          \ge d_0\mathcal Q_{A,Z}-O(t^3).          \tag{10}
```

With $`A=Z=0`$ there is no remainder and no smallness requirement.

Assuming the last statement, every competitor of excess at most $`O(t^2)`$ has $`\mathcal Q=O(t^2)`$. In fact the first two terms of (9) differ from $`\mathcal Q`$ by $`O(t\mathcal Q+t\sqrt{\mathcal Q}+t^2)`$, and its last term differs from $`C\mathcal T_k(U_a)`$ by $`O(t^2)`$, by boundedness and Lipschitz dependence in (4). This proves the assertion by absorption.

In §§3–5 with $`\mathcal Q=O(t^2)`$, let D at a location denote the maximum of $`|\xi|,|\zeta|`$ over a fixed bounded neighborhood. We may enlarge this neighborhood by any of the finitely many constant widths used below. Then D is bounded and its second moment is $`O(t^2)`$, also in marked sums on either grid, by bounded overlap and the gap bounds. On such a neighborhood the oscillation of $`\phi`$ in circle distance is $`O(D)`$, since $`\phi'=1/x-M/y`$. In a local coordinate anchored at a root knot the successive root knots differ from their unit-spaced counterparts by $`O(D)`$. Thus both the root profile $`U_a`$ and its first spatial derivative differ from the corresponding periodic profiles $`P_1,P_1'`$ by $`O(D)`$. This follows by scaling a cell, using that $`P_1`$ is $`C^{1,1}`$ with zero value and derivative at knots. It also holds for the clipped profile below, which agrees with $`U_a`$ at small D. In particular adjusting an argument by any fixed integer changes the value and the derivative by $`O(D)`$.

We can now expand the real dilation in (9):

```math
         C(B)\mathcal T_B(U_{a(B)})=
             C\mathcal T_k(U_a)+t^2 E W(\phi)+O(t^3).             \tag{11}
```

Indeed $`|\mathcal T_k(V)|\le C'\|V\|_\infty\langle\sum|\zeta|\rangle`$ by translating the k subtracted copies by $`(i-\delta)M,\ 0\le i<k`$, separately tiling the line; each summand after translation vanishes at $`\zeta=0`$. Hence changes of a and of C at k cost $`O(t^3)`$. The first derivative in the dilation parameter at k contributes, per leaf,

```math
     \frac y2[U_a(z_j-\delta y)+U_a(z_j+(1+\delta)y)]
                             -\int_{z_j}^{z_j+y}U_a .
```

The quadratic remainder is bounded uniformly by a constant times $`(B-k)^2`$ per cell by spatial Lipschitz continuity. The endpoint values are both $`P_1(\phi(z_j))+O(D)`$, since $`kM`$ is integral, and the integral term is $`y\int_0^1 P_1+O(D)`$, since M is integral. Replacing phase at the endpoint by phase in the cell and integrating gives (11).

### 3. Recentring the integer estimate

We prove Lemma 3. The purpose of recentering is to rule out a microscopic lowering of the elastic coefficient. The first-order strains need not be smooth, and the grids can contain occasional large defects.

Clip $`U_a`$ as in [R, §4], replacing its value by the maximum over smaller nonnegative distance pairs of sum at most $`6/5`$. Write P for this profile. On a longer gap this inserts a central plateau into the profile of length $`6/5`$. Thus P takes values in $`[0,.18]`$, has spatial Lipschitz constant $`L=.6`$, and has uniformly Lipschitz first derivative, by (4) and the gap bounds. In the two distances its Lipschitz constant for the maximum metric is also L. By [R, (16)] the cell integral of $`U_a-P`$ is at most $`7\xi^2(x+2)/72`$; it vanishes when $`x\le6/5`$. Thus, denoting the root marked sum in $`\mathcal Q_{A,Z}`$ without its coefficient by $`\mathcal X_A`$,

```math
       C\mathcal T_k(U_a)\ge C\mathcal T_k(P)
                        -\frac{7Ck}{72}\mathcal X_A-O(t^3).
                                                                    \tag{12}
```

Indeed a gap with $`x>6/5`$ occurs with marked mass $`O(t^2)`$, so replacing $`\xi`$ by $`\xi-tA`$ in this loss costs $`O(t^3)`$. We discarded the nonnegative part in the enlarged intervals.

Write $`s_j=z_j-\delta M,\ m=1+\delta`$, and put

```math
             QP(s)=\delta(P(s)+P(s+kM))-\sum_{i=1}^{k-1}P(s+iM).
```

After the translations used for (11), the summand in $`\mathcal T_k(P)`$ can be written, with $`s=s_j,\ \zeta=\zeta_j`$, as

```math
        \zeta\,H_j+R_j(\zeta),\qquad
      H_j=\int_0^1 QP(s+\eta\zeta_j)\,d\eta,\qquad
                    |R_j(v)|\le Lm\delta v^2 .                     \tag{13}
```

For verification differentiate the translated summand in $`\zeta`$ and subtract the derivative of $`\int_0^\zeta QP(s+u)\,du`$. The difference is

```math
  R'_j(v)=m[P(s+kM+mv)-P(s+kM+v)]
                       +\delta[P(s-\delta v)-P(s+v)] .
```

Since $`R_j(0)=0`$ this proves the bound. Moreover the two linear terms in v cancel to within $`O(|v|D)`$, by the derivative comparison at distance $`kM`$ in §2. Thus

```math
                 |R'_j(v)|\le C'|v|(D+|v|).
```

With $`Z_j=Z(\phi(z_j))`$ this allows us to replace $`R_j(\zeta_j)`$ by $`R_j(\zeta_j-t Z_j)`$ in the marked sum at cost $`O(t^3)`$.

There is a second cancellation, in the term involving $`H_j`$:

```math
                     \left\langle\sum Z_j H_j\right\rangle=O(t^2).
                                                                    \tag{14}
```

Indeed we can replace $`H_j`$ by $`QP(s_j)`$ with pointwise error $`O(D|\zeta_j|)`$, since the coefficients of Q sum to zero and its translations are integers. Write $`QP(s)=V(s+M)-V(s)`$, where V is a fixed linear combination of the translates $`P(s+iM)`$ with coefficients of sum zero. This is possible since the polynomial
$`\delta(1+z^k)-\sum_{i=1}^{k-1}z^i`$ has a double zero at one. Hence $`V,V'=O(D)`$ locally. In the sum replace $`V(s_j+M)`$ by $`V(s_{j+1})`$, at cost $`O(D|\zeta_j|)`$ per cell. Reindexing leaves differences of Z, themselves $`O(D)`$, multiplying V. This proves (14). No average taken here conditions on a future phase.

It follows that the lower bound needed from (13) is, up to $`O(t^3)`$,

```math
          C\left\langle\sum_j
                     [(\zeta_j-tZ_j)H_j-Lm\delta(\zeta_j-tZ_j)^2]
                                                        \right\rangle .  \tag{15}
```

To use it, we next estimate $`H_j`$ after subtraction of an arbitrary smooth root strain, keeping the exact constants in the dangerous terms.

### 4. Root strain and the second cancellation

For $`y_j<3M/4`$, $`|H_j|\le .18(k-1)`$, and $`|\zeta_j-tZ_j|\ge M/4-O(t)`$. Thus the leaf charge $`(y_j+2M)(\zeta_j-tZ_j)^2`$ pays the negative terms of (15) with a strict margin. Indeed $`CLm\delta\le .6`$ and $`C(k-1)\le4/3`$, using $`C\le4/3,\ .268,\ 4.8/(k^2(k-1))`$ for $`k=2,3,\ge4`$ respectively [R, §6], so the cost per squared deviation is at most $`1.56+O(t)`$.

For the other cells we claim

```math
           \left\langle\sum_{y_j\ge3M/4}|H_j|^2\right\rangle^{1/2}
                \le .9\,M\lfloor k^2/4\rfloor\,\mathcal X_A^{1/2}
                                                        +O(t^2).    \tag{16}
```

To prove this fix $`\eta`$ in (13) and use $`u_j=s_j+\eta\zeta_j`$, separated by at least $`3M/4`$ as in [R, §5]: the two endpoint lists differ by a common translation from leaf starts and leaf ends, each separated on these retained indices. Put

```math
                d_j=1+tA(\phi(u_j)).
```

In $`QP(u_j)`$ change each $`P(u_j+iM)`$ to $`P(u_j+iMd_j)`$. The pointwise change of the entire sum is $`O(tD+t^2)`$. This is Taylor's formula, using the first-derivative comparison under integer translations and $`\sum i\,Q_i=0`$ for the coefficients $`Q_i`$. The error in the square norm per unit length is $`O(t^2)`$.

Pair each negative coefficient to its nearer endpoint, dividing a tie equally. Telescope the resulting differences into steps of length $`d_j`$. The sum of absolute weights of these steps is $`M\lfloor k^2/4\rfloor`$. At a fixed step the test starts $`u_j+r d_j`$, r a fixed integer, are still separated by at least $`3M/4-O(t)`$, hence at least $`1/2`$ for small t. On each interval $`[v,v+d_j]`$ one has

```math
 |P(v+d_j)-P(v)|\le L
                \max_{x}\min(|x-d_j|,.3),                         \tag{17}
```

where x ranges over root cells meeting that interval. The cap uses the range of P. With one intervening knot the two distances change by deviations of the two adjacent lengths from $`d_j`$. With none the points are each within $`x-d_j`$ of an end. With at least two a whole intervening gap x leaves at most $`d_j-x`$ distance to a knot on either side. This proves (17) including endpoints by continuity.

In the maximum we can replace $`x-d_j`$ by $`\xi-tA`$ at each root start at cost $`O(tD)`$. A root gap x is counted in this step by at most $`1+2(x+1+O(t))`$ test starts. Dividing by $`x+2`$ gives less than $`9/4`$ for small t. Hence the step has square norm at most $`1.5L\mathcal X_A^{1/2}+O(t^2)`$, where the norm denotes the square root of the expected sum of squares per unit length. These counts can all be made on long intervals with bounded end enlargements. Summing the norms over steps and integrating in $`\eta`$ proves (16).

To finish Lemma 3, after (12) the root charge is at least
$`(M^3-.26)\mathcal X_A`$, up to the stated error. For the larger leaf cells set
$`\mathcal Y=\langle\sum_{y_j\ge3M/4}(\zeta_j-tZ_j)^2\rangle`$. After the diagonal term of (15) their charge is at least
$`(2.75M-.6)\mathcal Y`$, plus the part with coefficient $`y_j-.75M`$. The negative mixed term costs at most

```math
      .9CM\lfloor k^2/4\rfloor \sqrt{\mathcal X_A\mathcal Y}+O(t^3)
             \le 1.2 M\sqrt{\mathcal X_A\mathcal Y}+O(t^3).
```

These bounds retain a fixed positive fraction of both charges since $`M\ge1`$. This proves (10). If $`A=Z=0`$, (12) is exact as a lower bound with no remainder, the replacements in (13)–(15) are unnecessary, and (16) uses $`d_j=1`$ directly; hence (10) in that case has no remainder irrespective of $`\mathcal Q`$.

### 5. A scalar lower bound and an exact recovery construction

For a circle function h, bounded and Lipschitz, choose the two strains

```math
            A=-\frac{h}{6M^2},\qquad Z=\tau+\frac h6,\qquad
                    v_t=\frac{M\phi'}t .                           \tag{18}
```

Keep only competitors of normalized excess at most $`O(t^2)`$ as in §2. Translating (9) to the new center, using (11), gives their excess as

```math
  \mathcal Q_{A,Z}+C\mathcal T_k(U_a)
         +t^2 E\!\left[ W+h v_t-h\tau-\frac{h^2}{4K}\right]+O(t^3).
                                                                    \tag{19}
```

All phase functions inside E are evaluated at $`\phi(0)`$. To check this, replace the left endpoint A and Z in the difference of charges by their values at a point in the cell at cost $`O(t^3)`$, since their variations are $`O(D)`$ and each difference has size bounded by a constant times $`t(D+t)`$. More explicitly the replacement costs $`O(tD(D+t))`$ per location. In spatial means the factors $`(x+2)/x`$ and $`(y+2M)/y`$ multiplying the differences of squares may be replaced by 3 at the same cost. Changing $`l^3`$ to $`M^3`$ and $`y+2l`$ to $`y+2M`$ likewise costs $`O(t^3)`$. Then the linear part is $`t h(\zeta-M\xi)`$, and

```math
    M\phi'=\zeta-M\xi+O(D^2),\qquad
    3M^3 A^2+3(Z-\tau)^2=h^2/(4K).
```

This proves (19).

If h has mean zero, $`E[h v_t]=0`$, by stationarity applied to a periodic primitive of h composed with the phase, or by integrating the bounded endpoint difference on long intervals. To optimize the bound provided by (10), complete the square:

```math
                  W-h\tau-\frac{h^2}{4K}
                    = K\tau^2+W-\frac{(h+2K\tau)^2}{4K}.
```

For a lower bound by $`K\tau^2+z`$ at every phase we require $`z\le m_W`$ and
$`|h+2K\tau|\le2\sqrt K\sqrt{W-z}`$. The mean-zero requirement gives precisely $`\sqrt K|\tau|\le\int\sqrt{W-z}`$; hence the largest possible z is the one in (5) and its locked continuation. Use

```math
 \begin{split}
     h(\theta)&=2K(v(\theta)-\tau),\\
       v(\theta)&=\frac{\tau\sqrt{W(\theta)-z}}{\int_0^1\sqrt{W-z}},
 \end{split}                                                       \tag{20}
```

using $`v=0`$ if the denominator vanishes. These functions are uniformly bounded and Lipschitz in the compact ranges of Theorem 1: $`|\tau|/\int\sqrt{W-z}\le K^{-1/2}`$, and $`\sqrt{W-z}`$ is uniformly Lipschitz since W has uniformly Lipschitz derivative. For the latter, Taylor's inequality and $`W\ge z`$ give $`|W'|^2\le2\,{\rm Lip}(W')(W-z)`$. Uniform boundedness of z follows directly from (5) and $`z=m_W`$ in the other case.

Consequently (19) gives the stronger lower bound

```math
 t^2(K\tau^2+z)+d_0\mathcal Q_{A,Z}
           + t^2 E[W-z-Kv^2]-O(t^3),                             \tag{21}
```

where both extra terms are nonnegative. In particular this proves the lower estimate in (6).

For the matching upper bound let the phase follow

```math
                          \phi'=t v(\phi)/M .
```

In the locked regime hold it at a minimum of W. Otherwise take its stationary density proportional to $`1/|v|`$, which is invariant by integration in the time coordinate and is well-defined for every fixed unlocked pair of parameters. In either case $`W-z-Kv^2`$ vanishes along the trajectory. Choose lifts satisfying

```math
           F_0'-M F_1'=\phi',\qquad F_0'+ F_1'=1+1/l .
```

Anchor $`F_1(0)`$ with an independent uniform phase, then $`F_0(0)`$ by the prescribed relative phase. Both derivatives are positive for small t. Take the grids of their integer crossings. These grids are jointly stationary: the flow preserves the relative phase law, the uniform leaf phase is translated by a function of the relative phase trajectory, and the root phase is recovered since M is integral. The mean sum of intensities is exactly $`1+1/l`$, by integrating the two counting functions over long intervals. Their gaps are uniformly bounded above and away from zero.

Solving the two linear equations gives

```math
                   F_0'=1-tA+O(t^2),\qquad
                   F_1'=1/M-tZ/M^2+O(t^2)
```

for (18),(20); the phase varies by $`O(t)`$ on bounded intervals. Hence the gaps satisfy $`\xi=tA+O(t^2),\ \zeta=tZ+O(t^2)`$. When using (19) the functions $`F_i`$ in the definition of the observed phase must be the **piecewise linear** lifts, not the smooth lifts used to generate the crossings. The two versions differ by $`O(t^2)`$ on every cell, since each generating derivative varies by $`O(t^2)`$ there. The assertions about the gaps therefore hold with the observed phase as well, and $`E[W-z-Kv^2]=O(t^2)`$.

For this construction $`\mathcal Q_{A,Z}=O(t^4)`$ and $`\mathcal T_k(U_a)=O(t^3)`$ in absolute value. Indeed all gaps are close to their targets, so no clipping is used, and (16) gives a square norm $`O(t^2)`$ against $`\zeta=O(t)`$; the derivative estimate in (13) gives $`R_j(\zeta)=O(t^3)`$. Thus (19) proves the matching upper estimate, completing Theorem 1.

### 6. The phase law and the two sides of the corner

For a sequence as in Theorem 2, (21) forces $`\mathcal Q_{A,Z}=o(t^2)`$ and $`E[W-z-Kv^2]=o(1)`$. Since the gaps are uniformly bounded above and away from zero, we obtain

```math
                   E\,|v_t-v(\phi)|^2=o(1).                       \tag{22}
```

Indeed replacing A and Z by their values throughout a cell is harmless in the square norm by the local D estimate. To use the phase derivative formula, the errors $`\xi^2/t,\zeta^2/t`$ tend to zero even in square norm: the deviations are bounded and within $`o(t)`$ in square norm of uniformly $`O(t)`$ fields. Then use $`Z-MA=\tau+h/(2K)=v`$.

For any weak limit $`\mu`$ of the phase laws, stationarity and (22) give
$`\int g'v\,d\mu=0`$ for all smooth periodic g. Thus $`v\mu`$ is constant times Lebesgue measure. In the unlocked regime this gives exactly the unique law in (7). In strict lock the nonnegative remainder $`W-z-Kv^2`$ vanishes only at the minimum. At the boundary of lock it vanishes everywhere but $`1/|v|`$ is not integrable near the minimum, since v vanishes there linearly in distance. Hence the constant must be zero and again the whole law is at the minimum. This proves the law and mean speed assertions.

Let $`\eta=m_W-z\downarrow0`$ on the unlocked side. By (4) near the single minimum we have exactly $`W-m_W=\kappa x^2`$ in a local coordinate x with $`\kappa`$ as in (8). Outside a fixed such neighborhood $`W-m_W`$ is bounded below. Integrating the reciprocal square root gives

```math
 \int_0^1 (W-m_W+\eta)^{-1/2}
                     =\kappa^{-1/2}\log(1/\eta)+O(1).
```

Integrating this identity once in $`\eta`$ gives

```math
             |\tau|-\tau_c
                   \sim \frac{\eta\log(1/\eta)}{2\sqrt{K\kappa}} .
```

Together these prove (8). In particular the leading normalized excess as a function of $`\tau`$ agrees with the parabola $`K\tau^2+m_W`$ on the full locked interval. It leaves that parabola tangentially but not with a bounded second difference quotient at either end.

A different corner occurs with the preferred ratio held exactly at M. With $`B=k+\varepsilon`$ and $`\tau=0`$, take $`t=\sqrt{|\varepsilon|}`$. In the normalization (3), (6) gives

```math
 E_t=
 \begin{cases}
     -C(1+a)\varepsilon/24+O(|\varepsilon|^{3/2}),&\varepsilon>0,\\
      C(2-a)\varepsilon/24+O(|\varepsilon|^{3/2}),&\varepsilon<0.
 \end{cases}
```

Here the two slopes use the different extrema of the same periodic primitive. The asymptotic locking assertions concern this scaled regime and the displayed order of precision. They do not assert that an optimizer at each fixed nonzero t is an exactly periodic pair. $`\square`$
