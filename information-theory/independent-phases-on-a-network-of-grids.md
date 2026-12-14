# Independent phases on a network of grids
## A complete criterion and a stability estimate

*Research draft. We study a deterministic interval problem, including the stars arising from shared boundaries in a continuous feedback experiment. No conclusion here exchanges the coding and grid limits. This manuscript has not been externally reviewed or machine verified.*

> **导读**　许多把尺共用母尺，甚至接成有环的网络时，独立的均匀相位是否仍最优？答案完全由逐边检验决定。真正的难点在充分性：同一把母尺的价钱不能沿每条边反复使用。本文只用一条边自己贡献的那一小份费用，就能排除异步、不等距布局带来的改进，并给出离最优值的定量下界。
>
> 证明中最紧的是三倍伸缩、半格配准。只数相交区间不够；还要利用测试点靠近区间端点时，能造成的误差随之变小。由此可去掉前文的总预算限制。

### 1. Statement

Use a finite simple graph. At each vertex v place a grid $`G_v`$, writing
$`e_v(t)=(t-u)(w-t)`$ between successive knots $`u,w`$. Sum the following costs at t:
* at v the term $`c_v^0 e_v(t)`$, with $`c_v^0\ge0`$;
* on an edge oriented from u to v the term

```math
          f_{uv}(t)=\min_d\left\{c[d^2+e_u(t+d)]
                         +b[d^2+\beta^2e_v(t+d/\beta)]\right\},
                    \qquad c,b>0,\quad\beta\ne0.                   \tag{1}
```

The three parameters can vary with the edge. Reversing the edge and replacing
$`(c,b,\beta)`$ by $`(b\beta^2,c\beta^2,1/\beta)`$ has no effect on the problem. Denote the total by f. Assume each isolated vertex has positive cost.

On $`[0,N]`$ include the endpoints in every grid, take a total of N cells, and require both displaced arguments in (1) to remain in the interval. Denote the infimum of the average cost by $`\alpha_N`$. On the line, use jointly stationary locally finite grids unbounded in both directions, of total intensity one. We minimize $`E f(0)`$. We will not need to assume ergodicity or deterministic intensities in the ergodic components.

Write $`p=c/(c+b),\ q=1-p`$ on an edge. Form the **vertex weights** $`w_v`$ by starting with $`c_v^0/6`$ at each vertex, and adding, for each edge,

```math
             w_u^{e}=c(2-p)/12,\qquad
             w_v^{e}=\beta^2 b(1+p)/12                          \tag{2}
```

to the corresponding weights. Put

```math
          S=\sum_v w_v^{1/3},\qquad s_v=S/w_v^{1/3},\qquad I=S^3 .
```

Regular grids with spacings $`s_v`$ and independent uniform phases have cost I, the least possible under pairwise independence along the edges. Indeed on an independent edge the expected cost is $`w_u^e E X_u^2+w_v^e E X_v^2`$, where $`X_v`$ is the length of the cell at zero. This is the two-grid calculation in [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md), §4; for shifts, the two displacement laws there still do not depend on d for either sign of the slope. The unshifted mean uses $`E X_v^2/6`$, and the intensity of a grid is $`E[X_v^{-1}]`$, by integration over the cells. Hence the assertion by convexity. Finite expected cost guarantees finite second moments here even without independence: the minimum squared distance to a knot has mean $`E X_v^2/12`$, and (1) bounds the corresponding two terms with weights c and $`b\beta^2`$ from below, by writing each bracket as the cost of rounding to two neighboring knots.

In a chosen orientation put

```math
                  B=p+q\beta,\qquad A=B/\beta,\qquad l=s_v/s_u .
```

An edge passes the test if at least one of the following holds:
1. $`A=-1`$ or $`B=-1`$;
2. in **one of the two orientations**,

```math
          k=|B|\in\{2,3,\ldots\},\qquad
                  2l\in\mathbb Z,\qquad (k-1)l\in\mathbb Z.       \tag{3}
```

Call these neutral and registered edges, respectively.

**Theorem 1.** If every edge passes, then

```math
      \inf E f(0)=\lim_{N\to\infty}\alpha_N=I .
```

All stationary minimizers have regular grids at the prescribed spacings, with no further restriction on their joint phases other than stationarity. More precisely, for a constant $`d_*>0`$ depending only on this weighted graph,

```math
 E f(0)-I\ \ge\
      d_* \sum_v w_v E\left[\frac{(X_v-s_v)^2(X_v+2s_v)}{X_v}\right] .
                                                                    \tag{4}
```

For **every** finite configuration the same inequality holds with the spatial average cost and a uniform location instead of zero. If some edge fails, then

```math
                      \inf E f(0)< I,\qquad
                      \limsup_{N\to\infty}\alpha_N<I .
```

Thus for the star in [R, When independent grid phases are optimal](when-independent-grid-phases-are-optimal.md), the necessary conditions there suffice, with **no** total budget restriction. Indeed [R, (13)] already excludes reverse registration on that star. For a general graph one may need to use both orientation choices at a vertex.

For the easy direction of the theorem, on a failing edge apply the displacement in [R, §3]. That argument up to and including (12) tests each endpoint in turn. More explicitly, for $`\beta=1`$ a displacement always improves the cost; if $`A=B=0`$ use one of the first two harmonics. For the remaining nonneutral cases, at least one dilation magnitude is in $`(0,1)`$. Take it to be $`|A|`$ by reversal. Absence of a profitable infinitesimal displacement of v requires $`2l,(|B|-1)l`$ integral, by [R, (11)–(12)]. If $`|B|`$ is not integral, testing u also requires $`2/l,(|A|-1)/l`$ integral. This forces $`l=1/2`$, hence $`|B|`$ integral after all. If $`|B|`$ is integral it must be at least two, so this is (3). Thus a failing edge admits a displacement of one grid by a bounded periodic function of the other, with strictly negative first variation. Start with independent regular phases; every other edge retains independence, since the graph is simple. Separate terms change only to second order, and intensities are preserved.

For these competitors and the independent regular grids the count on an interval of length L is $`L/s_v+O(1)`$ on each grid, uniformly over phases, with a common bound on gaps. Restrict to length $`N-C`$ for a sufficiently large fixed C, add endpoints and extra knots to reach N cells and rescale by $`N/(N-C)`$. Outside bounded end strips the restriction and additions cannot increase the unscaled cost, since minimizing shifts are bounded by comparison with zero shift; even on the strips the zero-shift cost is bounded. Rescaling multiplies the average by $`1+O(1/N)`$. This proves the desired upper conclusions by taking expectations.

### 2. An edge needs only its own share

We normalize the lengths on a registered edge to $`s_u=1,\ s_v=l`$; both costs and bounds scale quadratically. Write

```math
 \varepsilon=\operatorname{sign} B,\quad
 a=|A|=\frac{kq}{k-\varepsilon p}\in(0,1),\quad
 r=\frac{w_u^e}{w_v^e}=\frac{pq(2-p)}{(k-\varepsilon p)^2(1+p)},\quad
 C=\frac{24pq}{k(k-\varepsilon)(k-\varepsilon p)(1+p)} .
```

Let $`\langle\sum\rangle`$ denote the expected sum over cells per unit length, marked at their left endpoints. Equivalently take a long interval, divide by its length, take expectations and pass to the limit. Denote root and leaf gap lengths by x and y, and put

```math
       \mathcal X=\left\langle\sum_x(x-1)^2(x+2)\right\rangle,\qquad
       \mathcal Y=\left\langle\sum_y(y-l)^2(y+2l)\right\rangle .
```

These are the two expectations in (4) in the new units, without weights. For now suppose the grids have bounded gaps. The excess $`\mathcal M`$ of the edge cost over its separate terms in (2) satisfies, by [R, (15)–(17)],

```math
             \mathcal M/w_v^e=C\,\mathcal T(U),\qquad
 \mathcal T(U)=
 \left\langle\sum_{[z,z+y]}
    \left\{\int_{z-\delta y}^{z+(1+\delta)y}U
                                 - k\int_z^{z+y} U\right\}\right\rangle,
                    \quad\delta=(k-1)/2.                         \tag{5}
```

Here $`U=U(d,e)`$ is a continuous function of location in the root grid, using the distances d and e to the two ends of its cell:

```math
 U(d,e)=
 \begin{cases}
 \min(d,e)^2/(2(1-a)),& |d-e|\ge a(d+e),\\
 ((d+e)^2-(d-e)^2/a)/8,& |d-e|\le a(d+e).
 \end{cases}                                                       \tag{6}
```

The formulas in [R] do not need a positive lower gap bound here. With gaps bounded above and finite expected counts per unit length, the discarded end terms have bounded expected cost on fixed-width end strips. All computations below with marked sums can likewise be performed on long intervals with fixed-width enlargements where needed.

**Proposition 2.** For a constant $`\epsilon_*>0`$ depending on this edge and l, for *all* intensities,

```math
             r\mathcal X+\mathcal Y+C\mathcal T(U)
                \ \ge\ \epsilon_*(r\mathcal X+\mathcal Y).         \tag{7}
```

In particular the full root charge $`l^3\mathcal X`$ used for an isolated pair is unnecessary. It is important that r can be much smaller than $`l^3`$.

For a neutral edge the excess vanishes by [R, (8)]. Thus (7) suffices for (4). Indeed after undoing the scaling and summing, the excess of all separate terms over I at total intensity one equals precisely the sum on the right of (4) before multiplication by $`d_*`$, using
$`x^2-(x-s)^2(x+2s)/x=3s^2-2s^3/x`$ and $`w_v s_v^3=I`$. Use the minimum of one and the finitely many constants from the edges. More generally the same argument with arbitrary total intensity $`\nu`$ uses $`3I-2I\nu`$ in place of I on the left. To remove the upper gap bound, subdivide each cell of length $`x>K`$ into $`\lceil x/K\rceil`$ equal cells. This cannot increase any cost, increases each intensity by at most $`1/K`$, and the separate second moments converge by domination in the finite-cost case. This proves (4) in general. Regular grids have zero excess on each registered edge, since a k-fold dilation of regular cells covers the line k times almost everywhere. Finally the periodic extension of any finite configuration, shifted uniformly over its period, has the same gap charges but can cost less because of the extra available shifts. This gives the finite assertion as well.

### 3. Two localized bills

Set

```math
              b_*=\sqrt2,\qquad L=b_*/2,\qquad \gamma=18/25 .
```

As in [R, §4] clip (6) by taking its maximum over smaller nonnegative distance pairs of sum at most $`b_*`$; call the result P. Thus on a gap longer than $`b_*`$ insert a flat central strip of height $`1/4`$ into the profile of a gap of length $`b_*`$. P is L-Lipschitz along the line, by (6). Unlike a bound on total clipping loss alone, we keep the remaining bill for **each** gap. Every expanded leaf covers its original interval. Consequently

```math
       r\mathcal X+C\mathcal T(U)
                \ \ge\ r\left\langle\sum_x D(x)\right\rangle+C\mathcal T(P),
```

where, writing $`R=24r/((k-1)C)`$,

```math
\begin{split}
 D(x)&=(x-1)^2(x+2)-R^{-1}J_a(x),\\
 J_a(x)&=
   \begin{cases}
      0,&x\le b_*,\\
      (1+a)(x^3-b_*^3)-6(x-b_*),&x>b_* .
   \end{cases}                                                     \tag{8}
\end{split}
```

Indeed $`J_a`$ is 24 times the cell integral of $`U-P`$. Here and below for lower estimates we may replace $`\varepsilon`$ by $`+1`$: this increases a and decreases R, hence decreases D. It also increases C and $`C^2/r`$. In this worst case

```math
  R=k(2-p)/(k-p),\quad
  D(b_*)=2-b_*,\quad D'(b_*+)=3p/(2-p),\quad
  1-(1+a)/R=p/[k(2-p)] .
```

It follows that

```math
  D(x)\ge\frac p{k(2-p)}(x-1)^2(x+2),\qquad
  D(x)\ge 2-b_*+\frac{3p}{2-p}(x-b_*)\quad (x\ge b_*).              \tag{9}
```

For the first inequality the difference on the right-hand piece has nonnegative slope and positive initial value. For the second use convexity on that piece.

On a leaf cell with left endpoint z set

```math
 \zeta=y-l,\quad s=z-\delta l,\quad m=1+\delta,\qquad
 Q_lP(t)=\delta(P(t)+P(t+kl))-\sum_{i=1}^{k-1}P(t+il).
```

As in [R, (18)] the j-th summand of $`\mathcal T(P)`$, after translating the k subtracted copies by $`(i-\delta)l,\ 0\le i<k`$, is at least

```math
                  -Lm\delta\,\zeta^2+
                     \zeta\int_0^1 Q_lP(s+\tau\zeta)\,d\tau .     \tag{10}
```

In brief, the translates still tile the line separately. In the antiderivative of P, extrapolate the two enlarged endpoints from $`s+kl,s`$ and their translates by $`\zeta`$, using factors m and $`-\delta`$. Each error is at most $`Lm\delta\,\zeta^2/2`$ in absolute value. This gives (10) without any cumulative phase drift.

For $`y<\gamma l`$ the leaf bill $`(y+2l)\zeta^2`$ pays (10) times C with a strict margin. In fact

```math
             C\{Lm\delta+(k-1)/(4(l-y))\}<y+2l .
```

Use $`|Q_lP|\le(k-1)/4`$ and check just the two ends by convexity. For $`k=2,3,\ge4`$ respectively we have
$`C\le4/3,\ .268,\ 4.8/[k^2(k-1)]`$ by [R, §6]. For $`k=2`$ take $`l=1`$ for the worst comparison, and for $`k=3`$ take $`l=1/2`$; the upper bounds at the two ends are respectively $`(1.05,1.90)`$ and $`(.65,1.337)`$. For $`k\ge4`$ the left side stays below .81.

For all other cells the points $`s+\tau\zeta`$ at fixed $`\tau`$ are separated by at least $`\gamma l`$. Indeed before a common translation they interpolate between z and $`z+y-l`$, both lists having this separation. Put

```math
                   T=(2+\gamma)l-CLm\delta,\qquad
                   \mathcal D=\left\langle\sum_x D(x)\right\rangle .
```

We have $`T>0`$. To prove (7) it suffices to show, for some constant $`\omega<1`$,

```math
       \left\langle\sum_{y\ge\gamma l}
           |Q_lP(s+\tau\zeta)|^2\right\rangle
                           \le\omega\,\frac{4Tr}{C^2}\,\mathcal D . \tag{11}
```

Indeed use Cauchy–Schwarz in (10). The mixed charge is bounded in absolute value by $`\sqrt\omega`$ times the sum of $`r\mathcal D`$ and $`T\langle\sum_{y\ge\gamma l}\zeta^2\rangle`$. The actual leaf remainder after the first term of (10) retains an additional $`(y-\gamma l)\zeta^2`$ on such cells, so a fixed fraction of their full bill survives. Use (9) for the root.

### 4. Long differences

For an integer j at least one consider $`P(t+j)-P(t)`$. Let
$`h(x)=\min(|x-1|,1/2)`$. We can select **at most j** of the root cells meeting $`[t,t+j]`$ so that

```math
                 2|P(t+j)-P(t)|\le\sum_{\rm selected} h(x).        \tag{12}
```

Also, when $`j=1`$ and a selected cell has $`x>1`$, we can require that it contains the test point with the **higher** value of P.

Here are the details. Ignore coincidences at knots by a limiting translation. The function P is nondecreasing in each distance. We have $`2P(d,e)\le de`$ by (6). Denote the sum of the largest j absolute deviations $`|x-1|`$ in this range (or of all if fewer) by H. If $`H\ge1/2`$ the claim without the extra requirement follows from the range of P. Otherwise let n be the number of intervening knots.
* For $`n=j`$, each of the two distances changes by at most H, since it involves j full gap deviations. In the cell of higher value both arguments can be decreased by H, stopping at zero, to give a value at most the lower one. If the smaller distance is below H, use $`2P\le de`$ and $`d+e\le1+H`$ to get $`2P\le H`$. Otherwise (6) shows that the sum of partial derivatives of U is at most $`(d+e)/2`$. The same bound holds for P: on a clipped cell the nonconstant part uses the derivative along the cell of length $`b_*`$. Integration on the diagonal therefore bounds the decrease by $`H(d+e-H)/2\le H/2`$.
* For $`n<j`$, the two outer distances sum to at most H by adding up the $`n+1\le j`$ gap lengths. For $`n=j+1`$, the two inner distances sum to at most H by subtracting the j full internal gaps. In either case the bound $`2P\le de`$ just used suffices.
* For $`n\ge j+2`$, the $`n-1`$ internal gaps have total length at most j, so their largest j absolute deviations sum to at least $`j(1-j/(n-1))\ge1/2`$.

For $`j=1`$ one can use just favorable deviations. If both points are in a single cell this is immediate. With exactly one knot, the differences of the distances (higher minus lower, in corresponding order after reflection if necessary) are $`x_{\rm high}-1,\ 1-x_{\rm low}`$ in some order. Use their maximum and zero in place of H in the diagonal argument, with $`x_{\rm high}\le1+H`$; if this new H is at least $`1/2`$ just use the range. With at least two knots choose any full intervening gap w. The higher point is within $`1-w`$ of a knot and the same bound works with $`H=\max(1-w,x_{\rm high}-1)`$. This proves the extra requirement, including for closed cells by limits.

Define

```math
             M=\frac{(1+p)(2-p)}{9pq}\ge1,\qquad
       \frac{r}{C^2}\ge\frac{k^2(k-1)^2 M}{64}.
```

For any j and points t separated by $`\gamma l`$, the sum of the squared left sides in (12) is at most

```math
                   j\,M\cdot .427\left(1+\frac{b_*+j}{\gamma l}\right)
                                 \sum_x D(x).                      \tag{13}
```

Here take any bounded test interval and count all cells met in the comparison. Indeed by Cauchy–Schwarz a cell x is charged at most
$`j(1+(x+j)/(\gamma l))h(x)^2`$. For $`x\le b_*`$,
$`h(x)^2\le .4D(x)`$, by splitting at $`1/2`$. For $`x\ge b_*`$, (9) gives

```math
             MD(x)\ge 2-b_*+(x-b_*)/3 .
```

Thus use $`h^2\le1/4,\ 1/(4(2-b_*))<.427`$ and
$`(2-b_*)/(\gamma l+b_*+j)<1/3`$. This proves (13). In contrast with telescoping into unit differences, only one overlap count appears for the whole displacement.

Each of the $`k-1`$ interior terms of $`Q_l`$ can be paired with an endpoint, half to each in a tie when l is integral. Pair to the nearer end for integral l; otherwise k is odd and we pair an even index to the first end and an odd index to the last. This uses integer displacements j, with total length

```math
     A_l=(k-1)l\,d_k,\qquad
     d_k=
     \begin{cases}
        \lfloor k^2/4\rfloor/(k-1),& l\in\mathbb Z,\\
        (k+1)/2,& l\notin\mathbb Z .
     \end{cases}
```

The half-tie convention means two terms of weight $`1/2`$ with the same absolute length. Apply weighted Cauchy–Schwarz to this sum with weights proportional to the lengths, then apply (13) on each translated test list. The left side of (11) is bounded by

```math
        \frac{A_l M\cdot .427}4
               \left((k-1)(1+b_*/(\gamma l))+A_l/(\gamma l)\right)
                                                      \mathcal D .
```

All translations and enlargements are bounded here with parameters fixed, so the same estimates hold in expected sums per unit length.

It follows that (11) holds whenever

```math
       \frac{4\cdot .427\,d_k}{k^2(T/l)}
                  \left(1+\frac{b_*}{\gamma l}+\frac{d_k}{\gamma}\right)<1 .
                                                                    \tag{14}
```

For integral l, $`d_k\le k/2,\ T/l>2.01`$, using the bounds on C in §3. Substitute $`l=1,\ k=2`$ after these estimates to get an upper bound below .926. For nonintegral l with $`k\ge5`$ use $`T/l>2.31`$, since $`CLm\delta/l\le 2.4L(k+1)/k^2`$; the corresponding bound decreases with k and is below .809 at $`k=5,\ l=1/2`$. For $`k=3,\ l\ge3/2`$ use $`T/l>2.46`$, giving a bound below .787. This leaves one case.

### 5. The half-spacing estimate

Take $`k=3,\ l=1/2`$ and write

```math
   h_0=\gamma l=9/25,\qquad
   Z=\frac{4Tr}{C^2}\ge
                 \frac{.98(1+p)(2-p)}{4pq}\ge 2.205,               \tag{15}
```

since $`T\ge1.36-.268\sqrt2>.98`$. The two displacements in $`Q_l`$ are both one. By Cauchy–Schwarz, to get (11) it suffices for either translated list of $`h_0`$-separated test points to prove

```math
                  \sum_t 4|P(t+1)-P(t)|^2
                              \le\omega Z\sum_x D(x),\qquad \omega<1 .
                                                                    \tag{16}
```

Charge each test point to one cell according to (12). We prove (16) cell by cell.

For $`x\le1`$, at most $`1+\lfloor (x+1)/h_0\rfloor`$ points charge the cell, and the ratio of this number to $`x+2`$ is at most $`15/7`$, by checking zero and the jump points $`.08,.44,.80`$. Thus (12) suffices. For $`x>1`$ put the cell at $`[0,x]`$. Its tested intervals have $`t\in[-1,x]`$, and the larger value is attained inside the cell. Besides the bound $`h(x)^2`$ for each contribution, we can therefore use

```math
       \min\{V(t+1)^2,V(x-t)^2\},\qquad
       V(d)=
          \begin{cases}
            2U(d,b_*-d),&0\le d\le b_*/2,\\
            1/2,&d\ge b_*/2 .
          \end{cases}                                              \tag{17}
```

Indeed for fixed distance to one end, twice the clipped value cannot exceed V of that distance, and V is nondecreasing. This is where assigning a long cell only to the higher point matters.

For a nonnegative unimodal envelope the sum over $`h_0`$-separated points is at most its maximum plus its integral divided by $`h_0`$, by integrating the counts of points in superlevel intervals. Apply this to the minimum of (17) and $`h(x)^2`$.
For $`1<x\le b_*`$, use $`V(d)\le b_*d`$. Relative to a flat envelope of height $`(x-1)^2`$ this saves at least the integral of $`(x-1)^2-b_*^2d^2`$ from zero to $`(x-1)/b_*`$ at each end. The total charge is thus at most

```math
               (x-1)^2\left(1+\frac{x+1-4(x-1)/(3b_*)}{h_0}\right)
                          < 2.20\,D(x)
```

by comparing the value at one and the slope of the linear factors.

For $`x\ge b_*`$ the two ramps in (17) have disjoint interiors. Their combined squared integral is

```math
          2\int_0^{b_*/2} V(d)^2\,dd=\frac{b_*}4 f(a),\qquad
                         f(a)=\frac15+\frac{2a}5-\frac{a^2}{15},
```

by splitting at $`b_*(1-a)/2`$ in (6). We may ignore the cap $`h(x)^2`$ on the ramps, obtaining the upper bound

```math
             H(x)=\frac{(x+1-b_*+h_0)\min((x-1)^2,1/4)
                                             +b_* f(a)/4}{h_0}.     \tag{18}
```

We compare with the affine lower bound from (9) and (15):

```math
                ZD(x)\ge L_p(x)=
           \frac{.98(1+p)(2-p)}{4pq}
                 \left(2-b_*+\frac{3p}{2-p}(x-b_*)\right).          \tag{19}
```

At $`x=b_*`$ we have $`H<1.18`$ using $`f(a)\le8/15`$, while $`L_p>1.28`$. Between $`b_*`$ and $`3/2`$ the upper bound (18) is convex. Beyond $`3/2`$ its slope is $`1/(4h_0)`$, smaller than the slope $`.735(1+p)/q`$ of (19). Thus only $`x=3/2`$ remains.

For transparency an integer check of that last inequality follows. Replace $`b_*`$ by 1.415 in (19), by 1.414 in (18), and take $`a=3q/(3-p)`$ in (18); all changes are unfavorable. With $`v=p/q`$ the resulting lower bound for $`L_p-H`$ is

```math
    \frac{296352 v^4+585608 v^3-461364 v^2-593844 v+464373}
                                 {180000v(2v+3)^2}.
```

For $`v\ge3/4`$ all coefficients of the numerator in $`v-3/4`$ are positive. For $`0\le v\le3/4`$ put $`u=3/4-v`$. The numerator is at least

```math
                   401175/4-404835 u/2+750444 u^2>0
```

by keeping the constant and linear coefficients and bounding the combined quadratic and cubic from below. This proves strict inequality also at $`3/2`$. The ratio of (18) to (19) has limit less than one at infinity, so a single $`\omega<1`$ works for this fixed edge, completing (16). Together with §4 this proves Proposition 2 and the theorem. $`\square`$

### 6. Consequences for the test

The result excludes a collective gain from cycles whose individual edges pass, even if many edges spend the root shares of one vertex. For instance, use three leaves with $`c=b=1,\ \beta=5`$ at a common root. Here $`k=3,\ a=3/5,\ w_v^e=25/8,\ w_u^e=1/8`$. For $`c_u^0=3/32`$ and all other vertex costs zero, the total root weight is $`25/64`$; hence all three spacings have ratio $`1/2`$. All edges are registered, and equality holds. In contrast, the sufficient fractions (22) of [R] sum to more than one: even their clipping terms alone are $`8/15`$ each. Holding the edge costs fixed and varying $`c_u^0`$ slightly in either direction gives strict inequality, by the necessity part, because none of the half-spacings persist.

For any graph passing the test, (4) shows that if excess cost tends to zero the expected sum of weighted squared gap deviations at a uniform location tends to zero as well. Each individual vertex intensity also converges to its prescribed value. Indeed the second moment of its gap length converges to $`s_v^2`$, so the identity following (7) applied at that vertex yields convergence of the inverse moment to $`1/s_v`$. These conclusions do not require compactness assumptions or discard negligible but very densely knotted regions. They do not imply any independence of phases.
