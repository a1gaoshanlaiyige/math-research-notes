# A cubic offset inside the phase-locking window
## The smallest gain from correlated grid layouts is not at integer dilation

*Research draft. This paper concerns the two-grid interval problem. The statements are not about finite-code remainders, and have not been externally reviewed or formally verified.*

> **导读**　若格距比偏离整数 r，而伸缩比的偏移远小于 $`r^2`$，上一层连续模型可能只给出零主项。这里保留了两项同阶的微小收益。伸缩比正好取整数时，收益仍是严格正的四阶量；要把它降到最低，反而应该向一侧偏离整数，最佳距离正比于 $`|r|^3`$。
>
> 优化允许两把尺同时改变每一格的长度。证明的关键不是单个格点的一阶导数，而是整段可以累积的格距响应。第二导数的跳点需要单独处理，因为格点相位并非事先独立的随机变量。

### 1. Statement

Recall the problem of [L, Phase locking at an integer grid resonance](phase-locking-at-an-integer-grid-resonance.md). Take two jointly stationary grids on the line, locally finite and unbounded in both directions. Write $`e_i(s)=(s-u)(v-s)`$ on each cell $`[u,v]`$ of grid i. Fix $`c,b>0`$, $`p=c/(c+b)`$, $`q=1-p`$ and integers $`k\ge2,\ M\ge1`$. Set

```math
 B=k+d,\quad l=M+r,\quad \beta=(B-p)/q,\quad
 w=b\beta^2(1+p)/12,\qquad c_0=6(l^3w-c(2-p)/12).
```

For small r,d these are positive, and at total intensity $`1+1/l`$ the least expected cost at a point for independent grids is $`w(l^3+l^2)`$, attained by regular grids of spacings $`1,l`$ with independent uniform phases. The cost is

```math
  f(s)=c_0 e_0(s)+\min_v\{c[v^2+e_0(s+v)]
                      +b[v^2+\beta^2e_1(s+v/\beta)]\}.
```

Write

```math
           G(r,d)=l^3+l^2-\inf E f(0)/w
```

for the normalized **gain** when dependence is allowed. We use [L] and its two inputs, [R, When independent grid phases are optimal](when-independent-grid-phases-are-optimal.md) and [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md). By [P, Theorems 1–2] we may take minimizing laws with all gaps in a common compact subinterval of $`(0,\infty)`$; all lower estimates on cost refer to grids with such fixed bounds. By the same results, using N cells in total on length $`N/(1+1/l)`$ with endpoints included and both shifted arguments restricted to that interval incurs an additional $`O(1/N)`$ in value.

The constants and the periodic profile are

```math
 \begin{gathered}
 a=\frac{kq}{k-p},\qquad C=\frac{24pq}{k(k-1)(k-p)(1+p)},
               \qquad \Lambda=\frac{k(k^2-1)}{12},\\
 P_1(\theta)=
 \begin{cases}
       \theta^2/(2(1-a)),&0\le\theta\le (1-a)/2,\\
       1/8-(1/2-\theta)^2/(2a),&(1-a)/2\le\theta\le1/2 ,
 \end{cases}\\
       P_1(1-\theta)=P_1(\theta),\quad
       V=P_1-(1+a)/24,\qquad J=P_1'' .                              \tag{1}
 \end{gathered}
```

Use period one and any fixed one-sided choices for J at jumps. V and J have mean zero. Put

```math
         u=d/r,\qquad h=r^2+|u|,\qquad \epsilon=h/|r| .
```

Throughout the inner expansion $`r\ne0,\ \epsilon\to0`$, equivalently
$`r\to0,\ d=o(r^2)`$.

**Theorem 1.** Uniformly in this regime,

```math
 G(r,d)=\frac{C^2}{12}\int_0^1
       \left\{\left[\frac{\Lambda r^2}{M}J-u V\right]^2
                           +\frac{u^2}M V^2\right\}
                  +O(h^2\sqrt\epsilon).                             \tag{2}
```

In particular

```math
                 G(r,0)\sim\frac{C^2\Lambda^2}{12M^2a(1-a)}r^4 .
```

There is a corresponding microscopic law. Let $`F_i`$ increase linearly by one on each cell of grid i, with integer values at knots, and write

```math
            \phi=F_0-M F_1-\delta M\pmod1,\qquad \delta=(k-1)/2 .
```

For any law of normalized cost within $`o(h^2)`$ of optimal, with the fixed gap bounds, the phase at a uniform location (zero under stationarity) converges to uniform in total variation. The respective gaps x,y there satisfy in square norm

```math
 \begin{split}
   x-1&=-\frac{Cu}{6M^2}V(\phi)+o(h),\\
   y-l&=-\frac C6\left[\frac{\Lambda r^2}{M}J(\phi)-u V(\phi)\right]+o(h).
 \end{split}                                                       \tag{3}
```

The locations in (3) are not sampled at the knots.

**Corollary 2.** Take any sufficiently small fixed $`d_0>0`$. As $`r\to0,\ r\ne0`$, any minimizing offset for the gain over $`|d|\le d_0`$ satisfies

```math
        d=s_* r^3+o(|r|^3),\qquad
        s_*=-\frac{60\Lambda}{(M+1)(1+2a-2a^2)}.                   \tag{4}
```

The minimal gain divided by $`G(r,0)`$ tends to

```math
                      1-\frac{M}{M+1}
                                   \frac{5a(1-a)}{1+2a-2a^2} .
```

More generally in a whole neighborhood of $`r=d=0`$ we have

```math
                G(r,d)\asymp r^4+\frac{d^2}{r^2+|d|},             \tag{5}
```

with the fraction set to zero at the origin.

For example $`c=b=1,\ k=2,\ M=1`$ gives $`a=2/3,\ \Lambda=1/2`$; the optimal displacement of B from two is asymptotic to $`-135r^3/13`$, and the ratio in the corollary is $`8/13`$. Both the preference for one sign and the nonzero residual gain depend on letting the spacings adjust, not merely shifting regular grids relative to each other.

### 2. Size of a near-optimal perturbation

Write $`\xi=x-1,\ e=y-l`$, also viewed as fields of location. Let $`\langle\sum\rangle`$ mean an expected marked sum per unit length, marking gaps at their left endpoints. Define

```math
 \mathcal X_A=\left\langle\sum_x(\xi-A)^2(x+2)\right\rangle,\qquad
 \mathcal Y_Z=\left\langle\sum_y(e-Z)^2(y+2l)\right\rangle ,
       \qquad D_2^2=\mathcal X_0+\mathcal Y_0 .
```

Here A,Z will denote shifts depending on phase, evaluated at the left endpoint of their respective gap unless the argument is specified. Under the gap bounds $`D_2^2\asymp E(\xi^2+e^2)`$. As in [L, §2], let D at a point be the maximum of $`|\xi|,|e|`$ over a sufficiently large fixed neighborhood. Thus $`D=O(1)`$ and $`\|D\|_2=O(D_2)`$ in spatial means or either type of marked sum by bounded overlap. We can enlarge the neighborhood by any fixed width used below. Changes in phase over such a neighborhood are $`O(|r|+D)`$.

For root profile U use $`U(s)=x^2P_1((s-v)/x)`$ on a gap $`[v,v+x]`$. Define

```math
  \mathcal T_\rho(U)=\left\langle\sum_{[z_j,z_j+y_j]}
        \left\{\int_{z_j-(\rho-1)y_j/2}^{z_j+(\rho+1)y_j/2}U
                           -\rho\int_{z_j}^{z_j+y_j}U\right\}\right\rangle .
```

By [L, (9)] the normalized excess of a configuration, whose infimum is $`-G(r,d)`$, equals

```math
                 l^3\mathcal X_0+\mathcal Y_0+
                                  C(B)\mathcal T_B(U_{a(B)}),       \tag{6}
```

where in (1) we substitute B for k in C and a for the indicated term. For a bounded stationary field H we have
$`|\mathcal T_k(H)|\le C'\|H\|_\infty D_2`$. Indeed, translate the k subtracted copies by $`(i-\delta)l,\ 0\le i<k`$; these still tile separately and the summand then vanishes for $`y_j=l`$. In particular the changes of a and C at fixed integral dilation k cost $`O(|d|D_2)`$, by the uniform Lipschitz dependence of the profile. Expanding the dilation term at k as in [L, (11)] therefore gives

```math
 C(B)\mathcal T_B(U_{a(B)})=
     C\mathcal T_k(U)+Cd\,E V(\phi)+O(d^2+|d|(D_2+r^2)).            \tag{7}
```

For the improved error here, write $`m=1+\delta`$ and $`\theta_j=\phi(z_j)`$. In the dilation derivative, the two expanded endpoint values are
$`P_1(\theta_j-\delta r)`$ and $`P_1(\theta_j+mr)`$ up to $`O(D)`$, using the integer $`kM`$ and the local root comparison of [L, §2]. Over a leaf the phase is $`\theta_j+\eta r+O(D)`$ at relative position $`\eta\in[0,1]`$. Since $`(m-\delta)/2=1/2`$, the endpoint average equals the **cell average** of $`P_1(\phi)`$ up to $`O(D+r^2)`$. The subtracted term in the derivative is the spatial mean of U, which is $`\int_0^1P_1+O(D_2)`$ by integrating root gaps. This proves (7), including the case of negative r.

A simple observation controls phase bias. For every continuous g with zero circle mean, stationarity applied to a periodic primitive yields $`E[g(\phi) M\phi']=0`$. Since

```math
         M\phi'=M(1/x-M/y)=\frac{Mr}l+O(|\xi|+|e|),
```

we have

```math
    \|\operatorname{law}(\phi)-{\rm Unif}\|_{\rm TV}
                                   \le C'D_2/|r| .                 \tag{8}
```

This follows first by continuous tests and then by regularity on the circle.

We will need the following two estimates for the integer dilation:

```math
 \begin{split}
   l^3\mathcal X_0+\mathcal Y_0+C\mathcal T_k(U)
                    &\ge c_* D_2^2-O(r^2D_2),                     \tag{9}\\
   l^3\mathcal X_A+\mathcal Y_Z+C\mathcal T_k(U)
                    -\frac{C\Lambda r^2}M E[e J(\phi)]
                    &\ge c_*(\mathcal X_A+\mathcal Y_Z)
                                         -O(h^2\sqrt\epsilon).     \tag{10}
 \end{split}
```

Here $`c_*>0`$, (10) assumes $`D_2=O(h)`$, and it suffices that A be bounded Lipschitz with norm $`O(h)`$, Z piecewise bounded Lipschitz with norm $`O(h)`$ on the continuity intervals of J and jumps of size $`O(h)`$. We prove these estimates in §§3–4.

By (7)–(9), any configuration with excess $`O(h^2)`$ or less satisfies

```math
         c_*D_2^2\le O(h^2)+O((r^2+|d|+|d/r|)D_2),
                           \qquad D_2=O(h).
```

In particular (8) is $`O(\epsilon)`$. We may now use the sharper identity

```math
        d\,E V(\phi)=-u E[V(\phi)(e-M\xi)]+O(h^2 |r|) .           \tag{11}
```

Indeed $`M\phi'=Mr/l+e-M\xi+O(\xi^2+e^2+|re|)`$; test against V as before and use $`d/(Mr/l)=u(1+O(|r|))`$. The error in (7) is also $`O(h^2 |r|)`$.

### 3. The finite difference at a moving spacing

Use the clipping P of U at length $`6/5`$ in [L, §3], with Lipschitz constant $`L=.6`$, $`0\le P\le .18`$. Its derivative along the line is Lipschitz, and under any bounded integer translation both P and its derivative change by $`O(D)`$, by the root profile comparison. Indeed on cells close to unit length this follows by comparison from a single root knot with the one-periodic function $`P_1`$ and its derivative, using the zero values and first derivatives at knots. On the remaining neighborhoods it follows by boundedness. Put

```math
       Q_l P(s)=\delta(P(s)+P(s+kl))-\sum_{i=1}^{k-1}P(s+il),
        \qquad s_j=z_j-\delta l,\qquad
       H_j=\int_0^1 Q_l P(s_j+\eta e_j)\,d\eta .
```

The proof of [L, (12),(13)] applies with l in the translations instead of M: clipping loses at most $`7Ck\mathcal X_0/72`$, and the translated summand for P is

```math
              e_j H_j+R_j(e_j),\qquad
              |R_j(v)|\le Lm\delta\, v^2,\qquad
              |R'_j(v)|\le C' |v|(D+|r|+|v|).                     \tag{12}
```

For the derivative use

```math
 m[P(s_j+kl+mv)-P(s_j+kl+v)]
                +\delta[P(s_j-\delta v)-P(s_j+v)]
```

and compare the two first derivatives at distance kl instead of $`kM`$.

Write $`\|\,\cdot\,\|_*`$ for the square root of the marked sum of squares on **large** leaves $`y_j\ge3M/4`$. Define
$`H_j^0=\int_0^1 Q_M P(s_j+\eta e_j)\,d\eta`$. Then

```math
            \|H^0\|_*\le .9M\lfloor k^2/4\rfloor
                                   \mathcal X_0^{1/2},\qquad
            H_j-H_j^0=O(|r|D+r^2).                                \tag{13}
```

For the first estimate use [L, (16),(17)] with unit steps and no recentering. Indeed the test points $`s_j+\eta e_j`$ are still separated by $`3M/4`$ on these leaves: they interpolate between two common translates of leaf starts and ends, respectively. For the second estimate expand each translation by ir at the corresponding integer translation. The linear part has size $`O(|r|D)`$, since Q has zero first moment and $`P'`$ changes by $`O(D)`$ under integer steps.

Here and for (10) we give the margins of the absorption. On small leaves,

```math
 C\{|H_j|/|e_j|+Lm\delta\}\le 1.56+O(|r|),
```

by $`|H_j|\le.18(k-1)`$, $`|e_j|\ge M/4-|r|`$, $`C(k-1)\le4/3`$ and $`CLm\delta\le.6`$, see [L, §4]. On large leaves retain the diagonal charge with coefficient at least $`2.75M-.6-O(|r|)`$, after paying for (12). The root retains $`M^3-.26-O(|r|)`$ after clipping. The mixed cost from $`H^0`$ is bounded by
$`1.2M\mathcal X_0^{1/2}\|e\|_*`$ by (13) and [L, §4]. These leave a fixed positive fraction of both full charges (retain also the excess $`y_j-3M/4`$ on large leaves). The remaining error is $`O(|r|D_2^2+r^2 D_2)`$, proving (9) by absorption.

For (10) we need the quadratic term in the moving difference. Assume henceforth $`D_2=O(h)`$. With $`\theta_j=\phi(z_j)`$,

```math
                   H_j-H_j^0=\Lambda r^2 J(\theta_j)+E_j,\qquad
              \left\langle\sum E_j^2\right\rangle^{1/2}
                                         =O(h\sqrt\epsilon).       \tag{14}
```

In fact the Taylor coefficient is
$`\tfrac12(\delta k^2-\sum_{i=1}^{k-1} i^2)=\Lambda`$.
In the Taylor remainder after the linear term we may replace P by the periodic profile anchored at a nearby root knot at cost $`O(|r|D)`$, using the derivative comparison. In this coordinate $`s_j+\eta e_j`$ has phase $`\theta_j+O(|r|+D)`$. Unless $`D>|r|`$ or the phase is within $`C'|r|`$ of a jump of J, the quadratic term of the periodic profile is exact. On the exceptional set its possible error is $`O(r^2)`$.

For clarity these exceptional sets have marked mass $`O(\epsilon)`$ at either kind of knot, and likewise for spatial sampling. Indeed the D test costs $`O(h^2/r^2)`$ by the second moment; otherwise a nearby jump at a knot places the phase in an enlarged $`O(|r|)`$ neighborhood of a jump throughout the following cell, of length bounded below. Now use (8) and $`|r|\le\epsilon`$. The same estimates hold with any fixed enlargement of the comparison windows. This proves (14) and allows $`J(\theta_j)`$ on a leaf to be replaced in square norm by $`J(\phi)`$ throughout the cell at cost $`O(\sqrt\epsilon)`$. In particular

```math
        \left\langle\sum_j e_j(H_j-H_j^0)\right\rangle
             =\frac{\Lambda r^2}{M} E[eJ(\phi)]+O(h^2\sqrt\epsilon).
                                                                    \tag{15}
```

Replacing $`1/y`$ in the conversion to spatial averages by $`1/M`$ costs $`O(r^2(|r|h+h^2))`$, absorbed above.

### 4. Removing the two local responses

For A and Z as in (10), write $`Z_j=Z(\theta_j)`$. We need two changes to (13):

```math
 \begin{split}
       \left\langle\sum_j Z_j H_j^0\right\rangle
                                     &=O(h^2\sqrt\epsilon),\\
                 \|H^0\|_*&\le .9M\lfloor k^2/4\rfloor
                                \mathcal X_A^{1/2}+O(h|r|).
 \end{split}                                                       \tag{16}
```

For the first, replace $`H_j^0`$ by $`Q_M P(s_j)`$, incurring pointwise error $`O(D|e_j|)`$ before multiplying by Z. Factor the double zero as in [L, (14)]:

```math
              Q_M P(s)=T(s+M)-T(s),\qquad |T|+|T'|=O(D)
```

on the neighborhood, since T is a fixed linear combination of integer translates with coefficients summing to zero. Replacing $`T(s_j+M)`$ by $`T(s_{j+1})`$ now costs $`O(D(|r|+|e_j|))`$ pointwise. The remaining marked sum after reindexing uses the difference of successive Z values. This is $`O(h|r|)`$ outside the exceptional set in §3, and $`O(h)`$ on it; its product with T satisfies the first bound by Cauchy–Schwarz.

For the second, in the test at $`v_j=s_j+\eta e_j`$ change the integer steps to $`d_j=1+A(\phi(v_j))`$, so the translations become $`iMd_j`$. The difference of the full Q expressions is $`O(hD+h^2)`$, by zero first moment and the derivative comparison. Telescope between the nearer ends as in [L, §4], using $`M\lfloor k^2/4\rfloor`$ unit weights of steps, including half weights in a tie. At each step the starts $`v_j+u d_j`$, u a fixed integer, are separated by at least $`1/2`$ for sufficiently small h. The difference of P over that step is at most

```math
                      L\max_{x}|x-d_j|
```

over root cells met, by [L, (17)]. In this maximum the correction $`A(\phi(v_j))`$ can be moved to the root starts at cost $`O(h(D+|r|))`$, by the Lipschitz bound on A. A root cell x meets at most $`1+2(x+1+O(h))`$ such steps in the list, less than $`9(x+2)/4`$. Taking square norms and summing them proves the second estimate of (16).

Finally clipping costs at most $`7Ck\mathcal X_A/72+O(h^3)`$ since the clipped root gaps have marked mass $`O(h^2)`$. Replacing $`R_j(e_j)`$ by $`R_j(e_j-Z_j)`$ costs $`O(h^2(|r|+h))`$ in total, by (12). After subtracting (15) as in (10), the mixed part involving $`H_j^0`$ can use $`e_j-Z_j`$ by (16). Thus the very same absorption as below (13), with the new centered charges and $`H^0`$ throughout, proves (10): the bound on $`H^0`$ on small leaves is unchanged and $`|e_j-Z_j|\ge M/4-O(|r|+h)`$ there.

### 5. Optimal displacement and recovery

Take

```math
             A=-\frac{Cu}{6M^2}V,\qquad
             Z=-\frac C6\left(\frac{\Lambda r^2}{M}J-u V\right).
                                                                    \tag{17}
```

These meet the requirements of (10). In the separate charges the change from centering at zero to centering at A and Z is, in the order old minus new,

```math
  3M^3 E[2\xi A-A^2]+3 E[2eZ-Z^2]+O(h^2\sqrt\epsilon).             \tag{18}
```

Indeed in spatial means replace the factors $`(x+2)/x,(y+2l)/y`$ by 3 at cost $`O(h^3)`$, and $`l^3`$ by $`M^3`$ at cost $`O(h^2|r|)`$. A and Z can be moved from cell starts to a uniform location at the claimed precision by their Lipschitz and jump bounds, (8) and the exceptional set estimate in §3.

Combining (6),(7),(10),(11),(18), the linear terms in $`\xi,e`$ cancel by (17). The excess is bounded below by

```math
        -3\int_0^1(M^3 A^2+Z^2)
              +c_*(\mathcal X_A+\mathcal Y_Z)-O(h^2\sqrt\epsilon), \tag{19}
```

using (8) for the remaining quadratic functions of phase. This gives the upper estimate for (2), and will imply (3) once we exhibit a matching law.

For this law use a generating phase $`\vartheta`$ with velocity

```math
             v(\theta)=1-M/l-A(\theta)+Z(\theta)/M .
```

Since $`h=o(|r|)`$, this has the sign of r and is bounded away from zero for each fixed nonzero r sufficiently small. Use the increasing or decreasing flow given by integrating $`1/v`$ and inverting, starting with invariant circle density proportional to $`1/|v|`$. Denote averaging in this law by $`\mathbb E`$; the density is $`1+O(\epsilon)`$. Assign generating lifts with derivatives

```math
       \widehat F_0'=1-A(\vartheta)-s,\qquad
       \widehat F_1'=1/l-Z(\vartheta)/M^2-s/M,\qquad
       s=-\frac{\mathbb E[A+Z/M^2]}{1+1/M}=O(h\epsilon).
```

The bound follows from the zero means in (17). The phase relation
$`\widehat F_0-M\widehat F_1-\delta M=\vartheta`$ holds on the circle after anchoring, since the s corrections cancel. Choose the initial leaf phase independently and uniformly, recovering the initial root phase by this relation. The grids of integer crossings are then jointly stationary as in [L, §5]; their mean total intensity is precisely $`1+1/l`$ by the choice of s. Both derivatives are within $`O(h)`$ of their constant reference values, so both gaps have deviations $`O(h)`$, and the true piecewise linear lifts from these crossings differ from the generating ones by $`O(h)`$ on every cell. Thus the observed phase $`\phi`$ differs from $`\vartheta`$ by $`O(h)`$.

Integrating the derivatives on each cell, we get

```math
                  \xi=A+O(h\epsilon),\qquad e=Z+O(h\epsilon)
```

except for the second estimate when the phase comes within $`O(|r|)`$ of a jump; there both sides of that estimate are $`O(h)`$. Indeed phase changes along a cell are $`O(|r|)`$, and $`l^2/M^2=1+O(|r|)`$ in solving for the second gap. Hence $`\mathcal X_A=O(h^2\epsilon^2)`$, $`\mathcal Y_Z=O(h^2\epsilon)`$. There is no clipping or small leaf. Moreover $`C\mathcal T_k(U)`$ equals the term subtracted in (10) up to $`O(h^2\sqrt\epsilon)`$ in absolute error. To see this use (15) for the moving part, (16) for the product of $`H^0`$ and e, and (12) for the remainders which are now $`O(h^2(|r|+h))`$ pointwise. This proves attainment of (19) up to the claimed error, giving (2) and (3).

### 6. Location of the minimum

Integration of (1) gives

```math
 \int J^2=\frac1{a(1-a)},\qquad
 \int JV=-\int (P_1')^2=-\frac1{12},\qquad
 \int V^2=\frac{1+2a-2a^2}{720}.
```

For the last identity split the half-cell at $`(1-a)/2`$, giving
$`\int P_1^2=(3+6a-a^2)/960`$ before centering. In particular the polynomial in $`r^2,u`$ in (2) is positive definite, as is already clear from its expression as a sum of squares. Thus (5) holds in the inner regime. On any remaining sequence approaching the origin one can either pass to a subsequence in that regime or take $`|d|\ge c' r^2`$ for a positive constant $`c'`$. In the latter case apply [L, Theorem 1] with $`t=\sqrt{|d|}`$, $`\sigma=\operatorname{sgn}(d)`$, $`\tau=r/t`$. Its coefficient of gain is continuous and strictly positive on this compact parameter range, giving $`G\asymp |d|`$ there. This proves (5) by the sequential criterion, including $`r=0`$.

The gain is continuous near the origin: in the fixed total intensity normalization this follows by [P, Theorem 2] as the locally uniform limit of finite minimum costs, which are continuous by taking the minimum over compact grid simplices. For small fixed $`d_0`$, minimizers on $`[-d_0,d_0]`$ exist. By (5) and comparison with zero offset they have $`d=O(|r|^3)`$. Put $`d=s r^3`$ with s bounded. Dividing (2) by $`r^4`$ gives uniform convergence to

```math
           \frac{C^2}{12}
           \left\{\frac{\Lambda^2}{M^2 a(1-a)}
                 +\frac{\Lambda s}{6M}
                 +\frac{M+1}{M}\frac{1+2a-2a^2}{720}s^2\right\}.
```

Its unique minimizer and its relative drop from the value at zero are exactly those of Corollary 2. This proves the assertions, without claiming uniqueness at a fixed nonzero r. $`\square`$
