# When independent grid phases are optimal
## The complete two-grid test and a many-grid obstruction

*Research draft. This paper concerns the local interval problem of [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md). It has not been externally reviewed or formally verified.*

> **导读**　两把刻度尺的最优耦合何时一点也不值钱？除了两种天然不相干的斜率，唯一的情形是某个伸缩比恰为整数、两个格距同时落在指定的半格上。这里的“最优”允许任意不等距、任意长周期甚至非周期的联合布局；只证明等距排列的一阶导数消失并不够。
>
> 后半篇给出排除不等距改进的证明：把整数伸缩变成有限差分，将误差分给两把尺的格距偏差。多把尺共用一把母尺时得到必要条件和一个带预算的充分条件，不声称一般的充要判据。应用仍是连续实验的局部常数。

### 1. The classification

We recall the problem so the tests can be used without any stochastic control notation. For a grid G write

```math
           e_G(t)=(t-u)(v-t)\qquad (u\le t\le v)
```

between consecutive knots u and v. On an interval take one root grid $`G_0`$ and h leaf grids $`G_i`$, all including both endpoints. With $`c_0,c_i,b_i>0,\ \beta_i\ne0`$, minimize the integral of

```math
 f(t)=c_0 e_{G_0}(t)+
 \sum_{i=1}^h \min_d\{c_i[d^2+e_{G_0}(t+d)]
                +b_i[d^2+\beta_i^2 e_{G_i}(t+d/\beta_i)]\},        \tag{1}
```

where each shifted argument must stay in the interval. Write $`\alpha`$ for the infimum of the **average** cost on $`[0,N]`$ over integer N and grids of total N cells. We use [P, Theorems 1–2]: equivalently take the minimum of $`E f(0)`$ over jointly stationary grids on the line, locally finite and unbounded in both directions, of total intensity one. Some minimizing law has every gap in a fixed compact subinterval of $`(0,\infty)`$. The value is also the limit of the finite minimum averages as $`N\to\infty`$.

The exact minimum when the root grid is independent of each leaf is

```math
 \begin{split}
 {\cal I}&=\left(\sum_{j=0}^h w_j^{1/3}\right)^3,\\
 w_0&=c_0/6+\sum_i c_i(2-p_i)/12,\qquad
 w_i=\beta_i^2 b_i(1+p_i)/12,\qquad p_i=\frac{c_i}{c_i+b_i}.
 \end{split}                                                       \tag{2}
```

It uses uniform grids with independent phases. Throughout we measure length in units in which the regular root spacing is one; the regular leaf spacings are then

```math
       l_i=(w_0/w_i)^{1/3}.
```

This multiplies the total intensity by $`\sum_{j=0}^h w_j^{1/3}/w_0^{1/3}`$ and rescales both competing costs by the same factor squared in the opposite direction. In particular, one cannot lower the cost at this intensity just by changing the common scale.

Use the two **signed** parameters

```math
       B_i=p_i+(1-p_i)\beta_i,\qquad A_i=B_i/\beta_i.              \tag{3}
```

Call a pair *neutral* if $`B_i=-1`$ or $`A_i=-1`$, and *registered* if

```math
       k_i=|B_i|\in\{2,3,\ldots\},\qquad
       2l_i\in\mathbb Z,\qquad (k_i-1)l_i\in\mathbb Z.              \tag{4}
```

Thus an even k requires an integer spacing, whereas an odd k also allows a half-integer spacing.

**Theorem 1.** For a single leaf,

```math
   \boxed{\quad \alpha={\cal I}\quad\Longleftrightarrow\quad
                     \text{the pair is neutral or registered}.\quad}     \tag{5}
```

In these cases every stationary minimizer with bounded gaps bounded away from zero consists of regular grids at the prescribed spacings, with no condition on relative phase beyond stationarity. In every other case $`\alpha<{\cal I}`$, and moving the knots of just one grid with a displacement depending on the other gives a strict gain.

For example at $`c_1=b_1=1,\ \beta_1=3`$, we have $`B_1=2`$. Equality occurs exactly when
$`c_0=6(9j^3/8-1/8)`$ for a positive integer j. The three-cell example of [P] instead has $`c_0=3/32,\ l_1=1/2`$.

**Theorem 2.** With any finite number of leaves, equality with $`{\cal I}`$ requires **every** pair to be neutral or registered. This is sufficient if at most one pair is registered. More generally §6 gives an explicit sufficient total budget test. For the moving data in [G, Fixed score bins in a rare feedback event](fixed-score-bins-in-a-rare-feedback-event.md), the inequality is strict at all but at most finitely many regular root positions having any leaves.

For comparison the lower benchmark in [P] is

```math
 {\cal N}=\left(\sum_{j=0}^h n_j^{1/3}\right)^3,\qquad
 n_0=c_0/6+\sum_i c_i/12,\qquad n_i=\beta_i^2 b_i/12 .
```

Here there is a simple full classification with any number of leaves:

```math
         \alpha={\cal N}
    \quad\Longleftrightarrow\quad
          \text{all }\beta_i=1\text{ and all }n_i=n_0.              \tag{6}
```

Indeed [P, (4)] excludes any $`\beta_i\ne1`$. In a bounded-gap stationary minimizer the nearest-knot bound and the regular-spacing inequalities of [P, §4] must then all be equalities. To spell this out, at a typical time the cell length X in any grid has $`E X^{-1}`$ equal to that grid's intensity, and the nearest squared distance has expectation $`E X^2/12`$; the unshifted error uses $`E X^2/6`$. Equality in Jensen and allocation forces regular spacing with intensities proportional to $`n_j^{1/3}`$. Conditional on their lengths the cells contain the typical time uniformly, so nearest knots are unique almost surely. Each bracket in (1) is an average of squared distances to knots, using the two neighboring knots with the indicated shifted mean. For slope one equality requires both grids to have the very same nearest knot. By stationarity this holds for almost every t on each realization up to a null set. Hence their knot sets coincide, giving the necessity in (6). Identical regular grids realize the converse.

### 2. The correlation term

For one pair suppress i and write $`p=c/(c+b), q=1-p`$, $`D=1-1/\beta`$. If X and Y denote the root and leaf cell lengths at zero, the contribution of the pair in (1), in expectation, is

```math
            \frac{c(2-p)}{12} E X^2+w_i E Y^2+\mathcal M .       \tag{7}
```

For a real a and a grid G define

```math
 L_{G,a}(x)=m+a(x-m),\qquad
 \psi_{G,a}(z)=\int_{\mathbb R}
      ({\bf1}_{L_{G,a}(x)>z}-{\bf1}_{x>z})\,dx ,
```

where m is the midpoint of the cell at x. Since the pushforward on each cell is unchanged by reversing the sign of a, $`\psi_{G,a}=\psi_{G,|a|}`$. For $`\beta\ne1`$ the registration identity of [P, (9)–(10)] says

```math
        \mathcal M=\frac{2(c+b)}{D^2}
                   E[\psi_{G_0,A}(0)\psi_{G_i,B}(0)].             \tag{8}
```

We only use the identity with bounded gaps. Its derivation there under the convenient hypothesis $`\beta>1`$ needs no change of substance here: for $`x=t+d,\ y=t+d/\beta`$, the half derivative in d is $`(c+b)(L_{G_0,A}(x)-L_{G_i,B}(y))/D`$. The absolute value of this quotient and the change of variables each supply $`1/|D|`$, and the terms linear in the displacements cancel as in [P]. This allows zero dilations too. In particular $`\mathcal M=0`$ for a neutral pair, for **arbitrary** jointly stationary grids of bounded gaps.

For slope one let $`E_G(x)=m-x`$. The continuous limit of (8) is

```math
               \mathcal M=-2(c+b)pq\,E[E_{G_0}(0) E_{G_i}(0)] .    \tag{9}
```

In fact at nonknots $`\psi_{G,a}(x)/(1-a)\to E_G(x)`$ as $`a\to1`$, uniformly bounded in terms of the gap bound, by the cellwise change of length. Use $`1-A=pD,\ 1-B=-q\beta D`$. Zero is almost surely not a knot, and the left side of (7) is continuous at slope one by the uniform bound on minimizing shifts. This proves (9).

We will use the identity with the grids interchanged as well. Changing from d to $`d/\beta`$ replaces

```math
            (c,b,\beta)\longmapsto (b\beta^2,c\beta^2,1/\beta).
```

This interchanges A and B and the two weights within the pair. The total weights $`w_j`$ continue to include the unshifted term and all other pairs at the actual root.

### 3. When the first variation vanishes

Keep the root on the integer lattice, and put the selected leaf at spacing $`l=l_i`$ with independent uniform phase. We give it a small bounded continuous displacement $`\tau G(x)`$ at each old knot x, with G one-periodic. All other leaves begin with independent uniform offsets too. Apply a common uniform shift in a unit interval at the end, making the system jointly stationary by integer stationarity before this shift. The intensity of the perturbed grid is unchanged. The other leaves are independent of the root. Exactly the same construction works with the selected leaf and root interchanged, in units of the selected leaf's spacing: displacing the root based on the chosen leaf does not create correlations with the untouched leaves, since their initial uniform offsets are independent and remain so under the final common shift.

The separate costs in (7) and the unshifted term have zero first variation. Indeed the spatial integral uses the cubes of the gaps, and the first-order changes telescope over whole cells. Thus we need only check the mixed term in the chosen pair. Spatial means here and below can be obtained by taking expectations, dividing the integral over a long interval by its length and letting the length increase. Bounded end corrections are immaterial.

For $`\beta=1`$ displace the leaf. In the integral of $`E_{G_0}E_{G_i}`$ the derivative with respect to one leaf knot x is

```math
            \frac12\int_{x-l}^{x+l} E_{G_0}(s)ds-l E_{G_0}(x)
```

at noninteger x, by the changes of the two midpoints and their boundary. This is not zero as a function: its first harmonic is that of the nonzero sawtooth at frequency one times $`\sin(2\pi l)/(2\pi)-l`$. By (9) a continuous periodic G of the appropriate sign lowers the cost. In detail the first variation is the integral of this derivative times G over a unit interval, times the density $`1/l`$ and the constant in (9). This follows by averaging the initial uniform offset and dominated convergence, since the individual neighboring-cell integrals are Lipschitz in their endpoints. This averaging argument applies throughout this section.

Now suppose $`\beta\ne1`$, write $`a=|A|,\ k=|B|`$ (not yet assumed integral), and take a periodic primitive P of $`\psi_{\mathbb Z,a}`$. Such a primitive exists since the mean displacement is zero. It is Lipschitz also for $`a=0`$. Its Fourier coefficient at any positive integer n is nonzero precisely when

```math
       \operatorname{sinc}(\pi n a)\ne0,\qquad
                \operatorname{sinc}(x)=\sin(x)/x,\quad
                \operatorname{sinc}(0)=1 .
```

Indeed its second derivative is one minus the image density, using the image measure if $`a=0`$, whose nonconstant Fourier coefficients are $`(-1)^n\operatorname{sinc}(\pi n a)`$.

For $`k>0`$, (8) and [P, (11)] give the mixed spatial integral up to a fixed positive factor and bounded end corrections as the sum over leaf cells $`[u,v]`$ of

```math
 \frac1k\int_{m-k(v-u)/2}^{m+k(v-u)/2}P(s)\,ds-\int_u^v P(s)\,ds,
                      \qquad m=(u+v)/2.                           \tag{10}
```

For $`k=0`$ the first term is $`(v-u)P(m)`$. The derivative in an interior leaf knot, adding both adjoining cells, has harmonic n equal to the harmonic of P times

```math
 2{\rm i}\left\{\frac{\sin(\pi n k l)}{k}\cos(\pi n l)
                           -\cos(\pi n k l)\sin(\pi n l)\right\},  \tag{11}
```

with the continuous interpretation at $`k=0`$. This follows by differentiating the endpoints in (10), or at zero by differentiating the midpoint expression almost everywhere. Any nonzero harmonic yields a strict gain by a continuous displacement as above. The calculation does not require a rational ratio of spacings.

If $`a=k=0`$, already $`n=1,2`$ cannot both give zero. For $`x=\pi l`$ that would require $`\tan x=x,\ \tan(2x)=2x`$, impossible at positive x. The cases $`k=1`$ or $`a=1`$ here are neutral. Exclude them henceforth. Suppose $`a>0`$ is not an integer. Then both the first and at least one of the second and third harmonics of P are nonzero. Put $`u=\pi(k-1)l,\ v=\pi(k+1)l`$. The condition that the indicated products vanish is

```math
       (k+1)\sin(nu)=(k-1)\sin(nv)
```

at these n. If the two sines at $`n=1`$ are nonzero, dividing at $`n=2`$ forces equality of cosines, or dividing at $`n=3`$ forces equality of squared cosines. In either case the two sines have the same absolute value, a contradiction. Consequently vanishing requires, and plainly follows from,

```math
                     2l\in\mathbb Z,\qquad (k-1)l\in\mathbb Z.     \tag{12}
```

For $`\beta\ne1`$ with both dilations nonzero, at least one of their magnitudes is strictly between zero and one: for a positive slope take the contracting factor, and for a negative slope take the positive factor. First suppose $`0<a<1`$. If k is not integral and the opposite variation also vanishes, (12) in both directions requires $`2/l`$ to be integral and $`(a-1)/l`$ to be a negative integer. Thus $`l<1,\ 2l\in\mathbb Z`$, so $`l=1/2`$; but then (12) already forces k integral. If k is integral and not one, the opposite variation automatically vanishes and (12) is exactly registration.

If instead $`0<k<1,\ a\ge2`$ integral, the same reasoning interchanging grids would require $`1/l\ge1/2`$. This is impossible because in the reversed coordinates the additional root weight $`c_0/6`$ and all other leaves can only decrease the cubed spacing ratio. More explicitly, in the reversed pair write p for its own fraction and $`K=a`$, $`\varepsilon=\operatorname{sign}(A)`$. The ratio is bounded above by the ratio of the first separate weight to the second in (7), namely

```math
          \frac{p(1-p)(2-p)}{(K-\varepsilon p)^2(1+p)}
          \le \frac{p(1-p)}{(2-p)(1+p)}\le \frac19<\frac18.       \tag{13}
```

If $`0<k<1,\ a>1`$ nonintegral, the two nonintegral tests above already exclude simultaneous vanishing by exchanging the roles. This exhausts the cases, proving all the necessity assertions in (5) and Theorem 2.

### 4. A clipped primitive

We now prove sufficiency, where the absence of an infinitesimal improvement is not enough. In a registered pair write $`k=|B|`$, $`a=|A|`$, $`l=l_i`$, and $`\varepsilon=\operatorname{sign}(B)`$. Then

```math
      0<a=\frac{kq}{k-\varepsilon p}<1,\qquad 1-a=pD .
```

Take any jointly stationary grids as in §2 with gaps bounded above and away from zero. Write $`\langle\sum\rangle`$ for an expected sum over cells per unit length, using the cells with left endpoint in a unit interval. Equivalently use a long interval and divide by its length. In particular $`\langle\sum x^3\rangle=E X^2`$ on the root, with x the cell length. Assign the symbols

```math
 \begin{array}{ll}
      \mathcal X=\langle\sum (x-1)^2(x+2)\rangle&\text{on the root},\\
      \mathcal Y=\langle\sum (y-l)^2(y+2l)\rangle&\text{on this leaf}.
 \end{array}                                                       \tag{14}
```

All spatial arguments in §§4–6 are uniform for any fixed gap bounds. End effects in their average costs tend to zero.

Let U be a primitive of $`\psi_{G_0,a}/(1-a)`$, chosen zero at the knots. This is possible since $`a<1`$ contracts each root cell into itself and preserves its center of mass. With distances d and e to the left and right endpoints of a cell, its value is

```math
 U(d,e)=
 \begin{cases}
 \min(d,e)^2/(2(1-a)), & |d-e|\ge a(d+e),\\
 ((d+e)^2-(d-e)^2/a)/8, & |d-e|\le a(d+e).
 \end{cases}                                                       \tag{15}
```

This follows directly by integrating the piecewise linear displacement primitive in §2. U is nonnegative, vanishes at either axis, and is nondecreasing in each argument. Its two first partial derivatives have sum at most $`(d+e)/2`$. The cell integral is $`(1+a)x^3/24`$.

Put $`X_*=6/5,\ L=X_*/2=3/5`$, and clip U from below in the sense of replacing it by the smaller function

```math
 P(d,e)=\max\{U(d',e'):0\le d'\le d,\ 0\le e'\le e,\
                                            d'+e'\le X_*\}.
```

For $`d+e\le X_*`$ it agrees with U. Otherwise take $`d'+e'=X_*`$ and choose the permitted $`d'`$ closest to $`X_*/2`$. Thus P is L-Lipschitz in the maximum metric on the distance pair, as is seen on the finitely many pieces from (15). Along the line P is L-Lipschitz as well; it is continuous at all knots. Also $`0\le P\le X_*^2/8`$.

The loss on a root cell satisfies

```math
    \int_{\rm cell}(U-P)\le\frac{Q}{24}(x-1)^2(x+2),
     \qquad
          Q=\begin{cases}2,&a\le4/5,\\7/3,&a>4/5.\end{cases}        \tag{16}
```

Indeed the loss for $`x>X_*`$, times 24, is
$`(1+a)(x^3-X_*^3)-3X_*^2(x-X_*)`$, by the constant central strip of width $`x-X_*`$. Substituting $`u=9/5,2`$ respectively for the upper bounds on $`1+a`$, the required nonnegative difference is

```math
      (Q-u)x^3-3(Q-X_*^2)x+2Q-(3-u)X_*^3 .
```

Its minimum for $`x\ge0`$ is positive by substituting $`x=\sqrt{(Q-X_*^2)/(Q-u)}`$ and squaring the positive quantities.

If the successive leaf knots are $`z_j`$ and $`y_j=z_{j+1}-z_j`$, put

```math
 \mathcal T(U)=\left\langle\sum_j
     \left(\int_{z_j-\delta y_j}^{z_{j+1}+\delta y_j}U(s)\,ds
                             -k\int_{z_j}^{z_{j+1}}U(s)\,ds\right)\right\rangle ,
                   \qquad \delta=(k-1)/2 .
```

The integral formula (10) works with this nonperiodic bounded primitive too: integrate each leaf's signed displacement against its derivative, leaving only bounded corrections at the ends. Consequently

```math
 \mathcal M=w_i C_k\mathcal T(U),\qquad
 C_k=\frac{2(c+b)(1-a)}{kD^2 w_i}
     =\frac{24p(1-p)}{k(k-\varepsilon)(k-\varepsilon p)(1+p)} .
                                                                    \tag{17}
```

In particular $`\mathcal T(U)\ge\mathcal T(P)-kQ\mathcal X/24`$, by retaining just the negative term in the difference and using (16).

### 5. The discrete cancellation

Write $`m=(k+1)/2=1+\delta`$, $`\zeta_j=y_j-l`$, and $`s_j=z_j-\delta l`$. In $`\mathcal T(P)`$ replace the subtracted k integrals on the j-th cell by their translates

```math
       \sum_{r=0}^{k-1}\int_{s_j+rl}^{s_{j+1}+rl}P(t)\,dt.
```

Indeed for each r the intervals tile the line, so the average is unchanged. This is the step that keeps the comparison local even if phases drift an unbounded distance. Use an antiderivative F of P and write $`\zeta=\zeta_j,\ s=s_j`$. The resulting j-th summand is

```math
 F(s+kl+m\zeta)-F(s-\delta\zeta)
                   -\sum_{r=0}^{k-1}\big(F(s+(r+1)l+\zeta)-F(s+rl)\big).
```

Define the finite difference

```math
       Q_l P(t)=\delta(P(t)+P(t+kl))-\sum_{r=1}^{k-1}P(t+rl).
```

The summand is bounded below by

```math
             -L m\delta\,\zeta^2+\zeta\int_0^1 Q_lP(s+v\zeta)\,dv .       \tag{18}
```

In fact replace the first two terms at $`s+kl,s`$ by linear extrapolations from the values at those points and at their translates by $`\zeta`$, with factors m and $`-\delta`$, respectively. Each error is at most $`L m\delta\zeta^2/2`$, by the Lipschitz bound for $`F'=P`$ or comparison with quadratics of second derivative $`\pm L`$. What remains is precisely the integral term.

For the small gaps $`0<y<3l/4`$, use $`|Q_lP|\le(k-1)X_*^2/8`$. After multiplying by $`C_k`$, the negative part of (18) is strictly smaller than the gap charge $`(y+2l)\zeta^2`$. We give the numerical comparisons together in §6. For the other gaps we use the entire cancellation in $`Q_l`$.

**Unit differences on separated points.** For any collection of test points t separated by at least $`3l/4`$, hence at least $`3/8`$, we claim

```math
        \sum_t |P(t+1)-P(t)|^2
                 \le \frac94 L^2\sum_x (x-1)^2(x+2).               \tag{19}
```

On bounded testing intervals include in the sum on the right the root cells meeting the intervals $`[t,t+1]`$. In fact

```math
 |P(t+1)-P(t)|\le L\max_x \min\{|x-1|,X_*/4\}
```

over cells intersecting $`[t,t+1]`$. The cap follows from the range of P. If there is a single intervening root knot, each of the two endpoint distances changes, in absolute value, by the deviation of the corresponding gap from one. If there is none, the first and last points are each within $`x-1`$ of the outer ends of their common cell. If there are at least two, a whole intervening gap x leaves at most $`1-x`$ distance to a knot on each side. Use nonnegativity and the zero boundary values in these last two cases. Equalities at knots follow by continuity using closed cells. A gap x can be counted by at most $`1+8(x+1)/3`$ points. Finally

```math
 \frac{1+8(x+1)/3}{x+2}\min\{1,X_*^2/(16(x-1)^2)\}\le9/4 :
```

the uncapped ratio increases up to $`x=13/10`$, and after that the product decreases. This proves (19).

Write $`Q_l`$ as a sum of translates of unit differences with total absolute coefficients at most

```math
      A_k=\begin{cases}l,& k=2,\\
                    (k^2-1)l/2,& k\ge3 .
             \end{cases}
```

Indeed for even k, l must be integral. Pair each negative term with the nearer extreme, sharing the middle one equally. This uses $`k^2l/4`$ unit differences by telescoping, which suffices. For odd k pair each negative term of even index with 0 and each odd one with k. The displacements are integer multiples of $`2l`$; the total length is $`(k^2-1)l/2`$.

For fixed v the points $`s_j+v\zeta_j`$ over the other gaps $`y_j\ge3l/4`$ are separated by at least $`3l/4`$: before the common translation these points interpolate between $`z_j`$ and $`z_{j+1}-l`$, and both lists have that separation even when some indices have been dropped. Applying (19) after each translation and using the triangle inequality for the square norm, we get

```math
 \left\langle\sum_{y_j\ge3l/4}
     \left|\int_0^1 Q_lP(s_j+v\zeta_j)\,dv\right|^2\right\rangle
                  \le \tfrac94 L^2 A_k^2\,\mathcal X .             \tag{20}
```

Indeed take the points from a long interval, with the root sum including fixed-width end enlargements, then take expectations and divide by the length. Thus after Cauchy–Schwarz, and with
$`\mathcal Y_2=\langle\sum_{y_j\ge3l/4}\zeta_j^2\rangle`$, (18) for these gaps contributes at worst

```math
                 - Lm\delta\,\mathcal Y_2
                   -\tfrac32 LA_k\sqrt{\mathcal X\mathcal Y_2}
```

to $`\mathcal T(P)`$.

### 6. Paying for the deviations

At the prescribed total intensity, the excess of the sum of separate terms over its optimum, in the present units, is exactly

```math
                   w_0\mathcal X+\sum_i w_i\mathcal Y_i.           \tag{21}
```

Indeed $`x^3-(x-1)^2(x+2)=3x-2`$, and $`y^3-(y-l)^2(y+2l)=3l^2y-2l^3`$. The lengths integrate to one per grid, and the terms counting cells have common coefficient $`-2w_0`$ since $`w_i l_i^3=w_0`$.

A registered pair can be paid using its entire leaf charge and just a fraction of the root charge. More precisely put

```math
 \begin{split}
       T_k&=11l/4-C_k Lm\delta,\\
       \theta_i&=\frac1{l^3}\left\{
              \frac{C_k k Q}{24}+
                 \frac{(3 C_k L A_k/2)^2}{4T_k}\right\}.
 \end{split}                                                       \tag{22}
```

We claim $`T_k>0,\ 0<\theta_i<1`$, and

```math
           \mathcal M+w_i\mathcal Y_i+
                               \theta_i w_0\mathcal X\ge0.         \tag{23}
```

If $`\mathcal X=0`$ equality requires $`\mathcal Y_i=0`$. Indeed use (16)–(18) and (20). After paying for small gaps by their own charge, the others leave at least $`T_k\mathcal Y_2-(3 C_k L A_k/2)\sqrt{\mathcal X\mathcal Y_2}`$ in units of $`w_i`$. Completing the square gives exactly (22)–(23).

Here are the arithmetic details, including the small-gap comparison. We use

```math
 \begin{array}{c|ccc}
 k&2&3&k\ge4\\ \hline
 C_k\ \text{at most}&4/3&.268& 4.8/[k^2(k-1)]\\
 l\ \text{at least}&1&1/2&1/2 .
 \end{array}
```

Take the positive sign in (17) for an upper bound. For $`k=2`$ use the last inequality in (13); for $`k=3`$ maximize $`4p(1-p)/((3-p)(1+p))`$, obtaining $`2-\sqrt3`$. For $`k\ge4`$, $`5kp(1-p)\le(k-p)(1+p)`$ follows from the negative discriminant $`-4k^2+12k+1`$. Further for $`k=3`$ we have $`C_k Q\le.536`$: if $`a>4/5`$, necessarily $`p<3/11`$ since $`a\le3(1-p)/(3-p)`$, and then $`C_k\le8/35`$.

For the small-gap charge it suffices that

```math
       C_k\{Lm\delta+(k-1)X_*^2/[8(l-y)]\}<y+2l
                       \qquad (0\le y\le3l/4).                    \tag{24}
```

By convexity of the difference in y only the two ends need checking. For $`k=2`$ the left sides are at most .84 and 1.56, respectively; for $`k=3`$ at most .516 and 1.094. For $`k\ge4`$ use $`C_k Lm\delta\le .225,\ C_k(k-1)\le .3`$ to get at most .657 at either end. All comparisons are strict.

For (22) it suffices to check the smallest l throughout, since $`A_k/l`$ is fixed, $`T_k`$ increases, and the two contributions to $`\theta_i`$ decrease. The needed inequality is

```math
     (3 C_k L A_k/2)^2
             <4(l^3-C_k k Q/24)(11l/4-C_k Lm\delta).             \tag{25}
```

For $`k=2,\ l=1`$ the left side is at most 1.44 and the right side exceeds 6, with both factors positive. For $`k=3,\ l=1/2`$ the left side is at most $`(.9\cdot .268\cdot2)^2<.233`$, and the right side is at least $`4(.125-.536/8)(1.375-.268\cdot1.2)>.244`$. For larger k use $`C_k k\le.4,\ C_k A_k\le.8l`$ and $`C_k Lm\delta\le.225`$. The right side is at least $`4(.68 l^3)(2.30 l)`$, exceeding $`(.72l)^2`$. This proves (25).

It follows by summing (23) that neutral and registered pairs suffice for equality in (2) whenever

```math
                   \sum_{i\ \rm registered}\theta_i\le1.
```

When the sum is strictly less than one, (21) forces all gap deviations to vanish in any bounded minimizer as in Theorem 1. Conversely the regular grids at these spacings always give zero mixed terms under stationarity: for a registered pair the k-fold dilation of regular leaf cells covers the line with multiplicity k almost everywhere, so its $`\psi`$ is constant, necessarily zero by averaging a period. The neutral cases have already been checked. Since a bounded minimizer exists this proves Theorem 1 and the sufficiency claims of Theorem 2. The argument does not decide all multiply registered stars exceeding the budget.

### 7. A consequence for turning score boundaries

We give the short application claimed in Theorem 2. Recall from [G, Lemma 2 and §5] that the split lags y occupy a nonempty finite union of bounded open intervals with two positions $`u(y),v(y)`$ on each. They extend analytically through the endpoints from that interval, $`u'>0`$ up to the endpoints, v equals one at both endpoints and is less than one inside, and $`u<.68<v`$. The critical points of v are finite. At a regular position z supporting leaves the inverse branches $`y_i(z)`$ solve $`v(y_i)=z`$ and

```math
       \beta_i=u'(y_i)/v'(y_i),\qquad
       c_i=C(y_i)/|v'(y_i)|,\quad b_i=H(y_i)/|v'(y_i)|.
```

Here C,H are the strictly positive analytic factors of [G, (13)], regular up to the ends of each split interval. The unpaired weight $`c_0`$ remains positive and bounded near all critical values **inside** the unit interval, by the location of u and the regular nonsplit inverse there.

On any one monotonicity interval of v an exceptional pair must satisfy either

```math
       A(y)=-1\quad\text{or}\quad B(y)\in\mathbb Z,\qquad
    B(y)=p(y)+(1-p(y))u'(y)/v'(y),\quad p=C/(C+H),
```

where $`A=Bv'/u'`$. Neither function can give an identical exception: each monotonicity interval has at least one endpoint where $`v'=0`$, since the two endpoint values of v on a full split interval coincide. There B has a pole and A tends to $`1-p\in(0,1)`$. Thus only finitely many exceptions are possible bounded away from the poles: B is bounded there, and all relevant analytic functions extend through noncritical endpoints. It remains to exclude accumulation through $`v'=0`$, including the possibility of a critical endpoint with $`v=1`$.

For any sequence of regular positions with some inverse derivative tending to infinity, let $`M=\max_i1/|v'(y_i)|`$. Then $`M\to\infty`$. The unpaired weight stays bounded also as $`z\to1`$: for the late nonsplit lag $`s(y)=z`$, [G, (10)] gives $`1-z\asymp e^{-y/2},\ s'(y)\asymp e^{-y/2}`$ by the positive analytic factor at zero. In [G, (13)] the factor $`q_y=O(e^{-y/2})`$ thus cancels the inverse derivative and $`k_y(s(y))`$ is bounded by [G, (7)]. Consequently $`w_0=O(M)`$, whereas for a maximizing branch $`w_i\gg M^3`$, because $`u'`$ is bounded below. On this branch $`l_i\to0,\ |B_i|\to\infty`$, while $`A_i`$ stays away from $`-1`$. This violates both exceptional tests. All possible equality positions having leaves therefore form a finite set, as claimed. $`\square`$
