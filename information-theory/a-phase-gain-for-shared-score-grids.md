# A phase gain for shared score grids
## Stationary couplings, finite truncation and a critical slope

*Research draft, not externally reviewed or formally verified. Sections 1–6 are independent interval geometry. Section 7 applies them to a continuous feedback experiment.*

> **导读**　两把刻度尺各自等距、相位独立，平均效果已经比各自取整好。但这仍不是最优方案。一把尺的格点轻轻挪一下，让挪动量依赖另一把尺的相位，一阶就有收益。文中有一个全有理数的例子，周期内只用三格。应用中的关键是，两道门槛在回折点附近必然经过这样的共振。
>
> 最优常数还能从有限段双向逼近。固定分支数和系数的紧范围，所需格数是精度倒数的一次量级；用有限距离的动态规划即可，不用枚举长网格的所有排法。多项式时间只针对局部系数问题，不是编码算法，也不主张全局积分同样复杂度。

### 1. The linked grid problem

Fix an integer $`h\ge0`$. On an interval $`[0,L]`$, take a root grid $`G_0`$ and $`h`$ leaf grids $`G_i`$. Each includes both endpoints and is finite. Size counts cells; denote the sum of the sizes by N. Put

```math
    e_G(t)=(t-u)(v-t)\qquad(u\le t\le v,\ [u,v]\text{ a cell}).
```

It is the variance when rounding t to neighboring knots while preserving its mean. Use positive coefficients $`c_0,c_i,b_i`$ and nonzero signed slopes $`\beta_i`$ for $`1\le i\le h`$. The cost is the integral of

```math
 \begin{split}
 f(t)&=c_0 e_{G_0}(t)+\sum_{i=1}^h \min_d L_i(t,d),\\
 L_i(t,d)&=c_i[d^2+e_{G_0}(t+d)]
             + b_i[d^2+\beta_i^2 e_{G_i}(t+d/\beta_i)] .
 \end{split}                                                        \tag{1}
```

The shift d is allowed when both arguments are in the interval. It is chosen separately for each i and t. The same definitions on the full line, with locally finite grids unbounded both ways, use arbitrary real d. For either domain the functions of d are convex piecewise linear: the two brackets interpolate squared distances to t, with the second scaled by $`\beta_i^2`$. In particular the minima can be evaluated at shifted knots. We always use **one** root grid, not a fresh grid for each pair.

Write $`H=h+1`$. For $`N\ge H`$ let

```math
    D_N=\min_{\text{total size }N\text{ on }[0,N]}
                         \frac1N\int_0^N f(t)\,dt,\qquad
                   \alpha=\inf_{N\ge H}D_N .                       \tag{2}
```

On an arbitrary interval the least integral at count N is $`L^3 D_N/N^2`$. This $`\alpha`$ is precisely the local constant of [G, *Fixed score bins in a rare feedback event*](fixed-score-bins-in-a-rare-feedback-event.md), (14)–(15).

For positive vectors v use $`{\cal A}(v)=(\sum_{j=0}^h v_j^{1/3})^3`$. Define

```math
 \begin{array}{ll}
 \ell_0=c_0/6+\sum_i c_i/12, & \ell_i=b_i\beta_i^2/12,\\[2pt]
 w_0=c_0/6+\displaystyle\sum_i
       \left(\frac{c_i}{6}-\frac{c_i^2}{12(c_i+b_i)}\right),&
 w_i=\beta_i^2\left(\frac{b_i}{6}-\frac{b_i^2}{12(c_i+b_i)}\right).
 \end{array}                                                        \tag{3}
```

Sums with index i run from 1 to h. A joint law of grids on the line is called stationary if translating them all by the same amount preserves the law. Use simple point sets and total intensity one: the expected total number of knots in $`[0,1)`$, counting between-grid multiplicities, is one.

**Theorem 1.** The minimum of $`E f(0)`$ over stationary laws is $`\alpha`$; some minimizer has all gaps bounded above and away from zero. If the root grid must be independent of each individual leaf, the exact minimum is $`{\cal A}(w)`$. Further:

```math
 \begin{split}
 \alpha&\ge {\cal A}(\ell)+
       10^{-4}\min(c_i,b_i|\beta_i|)\,|1-\beta_i|
                   &&\text{for each i},\\
 \alpha&< {\cal A}(w)
                   &&\text{under the resonance condition in §5}.
 \end{split}                                                        \tag{4}
```

The condition is sufficient, not necessary. For example, at
$`(c_0,c_1,b_1,\beta_1)=(3/32,1,1,3)`$,

```math
          \alpha\le\frac{60777}{16384}
                      <\frac{243}{64}={\cal A}(w).
```

In [G] the resonance condition occurs at a sequence of root positions. By continuity there is a strict gain on open intervals. The resulting **integrated** constant there is strictly between the two benchmarks obtained from (3).

**Theorem 2.** Fix h and rational bounds

```math
   0<a\le1\le A,\qquad a\le c_0,c_i,b_i,|\beta_i|\le A .
```

Uniformly in these parameters,

```math
                0\le D_N-\alpha\le C/N\quad(N\ge H).               \tag{5}
```

Every minimizing configuration in (2) has all gaps in a common compact subinterval of $`(0,\infty)`$. Given rational parameters in this range, $`\alpha`$ can be approximated within $`\epsilon`$ in time polynomial in their bit lengths and $`1/\epsilon`$. The polynomial may depend on the fixed bounds and h.

### 2. An exchange of knots

The minimum in (2) exists: with fixed counts compactify by allowing coincident knots. Collapsing them gives the same limit of $`e_G`$, uniformly, since consecutive gaps converging to zero have interpolation errors tending uniformly to zero. Cost is then continuous by (1). Duplicate knots at an optimum are impossible: the unused count could subdivide a root cell, strictly decreasing the first term since $`c_0>0`$, and not increasing any of the other terms.

Use the data of Theorem 2 and write $`U=2HA^3`$. If the gaps at t are all at most l, the zero shifts give $`f(t)\le U l^2`$. Conversely, for **any** one of the grids,

```math
                   f(t)\ge a^3\operatorname{dist}(t,G_j)^2,        \tag{6}
```

because each bracket is an expected squared distance, possibly scaled. For $`N\ge2H`$ one can use equal gaps within each grid and divide the counts as equally as possible, giving $`D_N\le 4UH^2`$. For $`H\le N<2H`$ the same bound follows from the interval length alone.

Set $`l=16H`$. When $`N\ge4H`$ there are at least $`N/2`$ interior knots whose two adjacent gaps are both at most l. Indeed at most $`HN/l`$ gaps exceed l. For each such knot estimate the integral cost of its deletion by **retaining** the old minimizing shifts at each t. Measurable choices exist by the finite comparison in (1). A term involving $`e_G`$ changes only if its argument is within the two neighboring cells. The increase there is at most the product of their lengths, by subtracting the two quadratics. Summing the estimates over the eligible knots costs at most $`2Ul^2N`$ since each argument is affected by at most two deletions with nonzero effect. Hence at least $`N/4`$ knots have estimated cost at most $`D=8Ul^2`$ each. We can select at least $`N/12`$ of these no two adjacent in the same grid. The estimates add on simultaneous deletion, because their two-cell interiors are disjoint within each grid.

Suppose a gap of length g occurs. Choose an integer $`K\ge 8U/a^3`$ and put $`P=H(K+1)`$. If $`N\ge\max(4H,12P)`$, delete P knots as above and place a K-cell mesh including both ends of this gap on **every** grid. Add spare knots if needed. On its middle half the old cost was at least $`a^3 g^2/16`$ by (6), and the new cost is at most $`U g^2/K^2`$ by zero shifts. The change outside is at most $`P D`$. Thus $`a^3 g^3/64\le P D`$. Smaller N are bounded outright. For example all gaps are at most the integer

```math
                   B=\lceil 12P+4H+1+64P D/a^3\rceil .
```

This loose choice is only to give effective constants.

For grids with this bound, all minimizing shifts satisfy

```math
           |d|,\ |d/\beta_i|\le L_*:=\lceil 2BU/a^2\rceil ,
```

by the zero choice and the quadratic cost in (1). If a gap g has an interior endpoint, deleting that endpoint affects only terms with arguments in its two-cell neighborhood, by at most $`g B`$ before weighting. The t's involved lie within $`B+L_*`$ of the knot, so the total estimated cost is at most
$`2 U B(B+L_*)g`$. Insert one new knot at the midpoint of a largest root cell **after** deletion. Its length is at least one, and the unshifted term alone saves $`c_0/8`$ or more, by integrating the interpolation error. Hence all gaps are at least

```math
                 b_*=\frac{a}{16UB(B+L_*)}.
```

A cell without an interior endpoint already has length $`N\ge1`$. This proves both spacing assertions.

### 3. Cutting by count and computing a finite minimum

Copying an N-cell configuration into consecutive intervals of length N, sharing their endpoints and allowing only within-copy shifts, gives an upper bound for any multiple of N. For other large totals M copy $`\lfloor M/N\rfloor`$ times after rescaling to equal intervals filling $`[0,M]`$, and refine with the remaining counts. This proves $`D_M\to\alpha`$.

Fix $`N\ge2H`$ and take an optimizer at total M much larger than N. Cut from the left at the $`(N-H)`$-th interior knot of the remaining interval, counting multiplicities between grids. Put all equal-location knots on the boundary, advancing past them. Repeat until fewer than $`N-H`$ remain. Insert the cut endpoints on every grid. The number j of resulting intervals satisfies $`j\le M/(N-H)+1`$, and each interval contains at most N cells in total, including the effect of its two boundaries. On restricting (1) to any of these intervals, the old shifts still work outside boundary strips of width $`L_*`$; inserting endpoints only decreases interpolation errors there. In the strips use zero shifts. Thus, writing $`L_i`$ here for the lengths,

```math
     \frac{D_N}{N^2}\frac{M^3}{j^2}
       \ \le\ \sum_i D_N L_i^3/N^2
       \ \le\ M D_M+2j U B^2 L_* .
```

For the second inequality, refine to N cells if necessary and use the scaling law. Divide by M and let it grow:

```math
        D_N(1-H/N)^2\le \alpha+\frac{2 U B^2 L_*}{N-H}.
```

Together with the trivial estimate for $`N<2H`$ this gives (5), for example with $`C=32U(H^3+B^2L_*)`$.

**Finite range.** Here are details of the computational assertion, so that (5) need not be followed by a search over exponentially many tables. Take $`N\ge4/b_*`$. Round all knots of an optimizer to the nearest $`1/N`$ lattice on $`[0,N]`$, keeping the endpoints exact. It suffices to consider gaps between $`b_*/2`$ and $`2B`$. The interpolation errors change by at most $`10B/N`$ uniformly: linearly transport each old cell to its new one, changing both gaps at corresponding positions by at most $`2/N`$, then use the $`2B`$-Lipschitz bound on the new error. This changes the minimum average by at most $`10UB/N`$.

On these new grids minimizing shifts and their rescaled versions have magnitude at most $`2L_*`$. The integrand is uniformly Lipschitz in t. To compare at two t's, project an old minimizer onto the new allowed d interval. Both interval endpoints are maxima or minima of affine functions of slopes of magnitude at most A, including for negative $`\beta_i`$. For $`|\Delta t|\le1`$ the shift therefore changes by at most $`A|\Delta t|`$. The quadratic terms and the interpolation errors give, for instance, Lipschitz bound $`32U L_* A/a`$ after summing, by comparison in both directions. Use a left-endpoint sum of spacing $`1/N`$; this adds at most that constant divided by N to the error. Each sampled value uses rational comparisons at shifted knots only.

Take an integer $`J>2L_*+2B+3`$. The samples in $`[j,j+1)`$ for integer j require just the knot lists in $`[j-J,j+1+J]`$ intersected with $`[0,N]`$. Indeed all needed shifted arguments have distance at most $`2L_*`$, and both neighbors are at distance at most $`2B`$. One can restrict the knot comparisons in (1) to those shifts. For each window enumerate lists for every grid. They contain only a bounded number of lattice points by the lower gap bound. Require exact agreement on overlaps, the two endpoints when present, and the gap bounds. In detail, check consecutive points within the window and require its part in $`[0,N]`$ to have no empty subinterval longer than $`2B`$. These checks suffice globally: any forbidden long gap has a subinterval longer than $`2B`$ in one window and all shorter gaps are seen together with their endpoints somewhere. A left-to-right minimum-sum recursion keeps the current lists and the cumulative count of cells whose left endpoints have passed, counting each in the unique unit interval containing that endpoint, left closed and right open. Charge that interval's samples exactly once and accept only total N. The overlap tests are exact since each position belongs to a consecutive set of windows. There are polynomially many lists, pairs of lists and counts, and the rational operations and path sums have polynomial bit length. Taking N a sufficiently large constant times $`1+1/\epsilon`$ proves Theorem 2.

### 4. Stationary laws and separate phases

Periodize the minimizers in (2) on the line and shift them all by one common uniform phase over a period. The law is stationary of total intensity one. Allowing shifts between periods can only lower the cost. Conversely take any stationary law with finite $`E f(0)`$. For a grid write l for the length of its cell at the origin. By stationarity the origin is a.s. not a knot, and conditional on l its position in the cell is uniform. Indeed the expected counting measure of left endpoints marked by length has the form $`dx\,\nu(dl)`$ by translation invariance. Integrate over the cells containing the origin: the law of l is $`l\,\nu(dl)`$, with uniform location as asserted. Thus the intensity is $`E(1/l)`$, and the expected nearest squared distance is $`E(l^2)/12`$. By (6) these second moments are finite.

Restrict to $`[0,L]`$ and insert endpoints. If N is the new random total size, $`E N=L+H`$. The expected integral divided by L is at least $`\alpha E(L^2/N^2)\ge\alpha L^2/(L+H)^2`$. Its upper limit is at most $`E f(0)`$: the separate zero-shift cost dominates the restricted one and is integrable in expectation by the cell moments. Outside endpoint strips of fixed width R, if the old minimizing shifts in both coordinates are at most R, the old value bounds the new one from above. The complementary event has vanishing contribution as R increases, by stationarity and domination (one can bound the shifts just in terms of the zero-shift cost). This proves the equality of infima. It is attained: take a weakly convergent subsequence of the periodized laws with $`N\to\infty`$. Grids with gaps in $`[b_*,B]`$ form a compact space for local convergence of counting measures, by bounded counts on compacts and the two gap constraints. The limit is stationary, with unchanged intensity by testing continuous compactly supported functions. The function $`f(0)`$ is bounded and continuous here, by convergence of interpolation errors on compact sets and the uniform shift bound. This proves the first assertion of Theorem 1.

For clarity we compute exactly the independent minimum. Define $`E_j(x)`$ as the displacement from x to the midpoint of its cell in grid j; values at knots do not affect the calculation. For one pair write $`c=c_i,\ b=b_i,\ \beta=\beta_i`$, and suppress i on the integrand. Its derivative in d away from knots is

```math
         2[(c+b)d+cE_0(t+d)+b\beta E_i(t+d/\beta)] .
```

By convexity, integration of the derivative with the wrong sign gives the drop from $`L(t,0)`$ to its minimum: integrate the negative part on the right of zero and the positive part on the left. At fixed t and d, under the independence assumption the sum of the two displacement terms has one common law Z. Hence the expected drop is

```math
       E\int_{\mathbb R} 2[-\operatorname{sign}(d)((c+b)d+Z)]_+\,dd
        =\frac{E Z^2}{c+b}
        =\frac{c^2 E l_0^2+b^2\beta^2 E l_i^2}{12(c+b)}.
```

Subtract from the zero-shift mean using $`E e_{G_j}(0)=E l_j^2/6`$. The answer for all grids is $`\sum w_j E l_j^2`$. This is at least $`\sum w_j/(E(1/l_j))^2`$, minimized at intensities proportional to $`w_j^{1/3}`$ by Hölder. Independent uniform shifts of regular grids attain the result. In particular the benchmark includes arbitrary stationary irregular spacings, not just a specified family of uniform grids.

**The lower gap in (4).** Work on $`[0,N]`$ at total count N. The lower bound using nearest knots for the two shifted terms and retaining the unshifted cost has average at least $`{\cal A}(\ell)`$: integrate the cubic cell lengths divided by 12 for the former, by 6 for the latter, then use equal-length and count allocation inequalities. For a pair with $`\beta\ne1`$, mark all midpoints of both grids. On the resulting at most $`N+1`$ open intervals the two nearest knots $`r,s`$ are fixed. For each such interval also mark the real point $`(r-\beta s)/(1-\beta)`$, whether inside the interval or not. Discard neighborhoods of radius $`\delta=1/100`$ of these marks and the midpoints. More than half of $`[0,N]`$ remains. At a remaining t, a root knot q has

```math
             (q-t)^2-(r-t)^2\ge 2\delta|q-r|
```

by separation from nearest-cell boundaries, and likewise on the leaf. Average over neighboring knots rounding each shifted argument to its prescribed mean. The excess over nearest costs is at least

```math
  2\delta\,[ c|t+d-r|+b\beta^2|t+d/\beta-s|]
     \ge 2\delta\min(c,b|\beta|)\, |(1-\beta)t-r+\beta s|.
```

The last absolute value is at least $`\delta|1-\beta|`$. Integrate and take the infimum, proving (4)'s first line.

### 5. A registration identity

We prove the strict gain by moving just one leaf's knots. Normalize the root spacing to one; the independent optimal spacings in this scale are

```math
                      h_i=(w_0/w_i)^{1/3}.                          \tag{7}
```

For the selected pair continue to write c, b and $`\beta`$ as in §4. Our sufficient resonance condition is

```math
 \boxed{\quad
   \beta>1,\qquad 0<h_i<1,\qquad
   B h_i\in\mathbb Z,\qquad B=\frac{c+b\beta}{c+b} .
       \quad}                                                       \tag{8}
```

Here B and A below are local factors, not the bounds in Theorem 2. Put

```math
              A=B/\beta,\qquad D=1-1/\beta .
```

Thus $`0<A<1<B`$. For any grid G on the line with bounded gaps, define a cellwise dilation about the midpoint m of the current cell:

```math
         L_{G,a}(x)=m+a(x-m),\quad
         \psi_{G,a}(z)=\int_{\mathbb R}
                  ({\bf1}_{L_{G,a}(x)>z}-{\bf1}_{x>z})\,dx .
                                                                    \tag{9}
```

This integral is local and bounded at fixed dilation. With $`E_G`$ the midpoint displacement, the dilation is $`x+(1-a)E_G(x)`$.

Consider a jointly stationary random pair of grids of bounded gaps, not necessarily independent, and allow any positive intensities. Its shifted term in (1) has expectation

```math
 \begin{split}
   E\min_d L_i(0,d)
     ={}&\left(\frac c6-\frac{c^2}{12(c+b)}\right) E l_0^2
         +\beta^2\left(\frac b6-\frac{b^2}{12(c+b)}\right) E l_i^2\\
        &+\frac{2(c+b)}{D^2}\,
                 E[\psi_{G_0,A}(0)\psi_{G_i,B}(0)] .
 \end{split}                                                       \tag{10}
```

To verify it, for fixed grids first integrate in t over $`[0,T]`$. Write $`x=t+d,\ y=t+d/\beta,\ L_0=L_{G_0,A},\ L_1=L_{G_i,B}`$. The half derivative of the pair cost, divided by $`c+b`$, is

```math
       d+\frac{cE_0(x)+b\beta E_i(y)}{c+b}
                    =\frac{L_0(x)-L_1(y)}D .
```

For a scalar z the wrong-sign contribution is $`|z|-\operatorname{sign}(d)z`$. In the formula for the drop in §4 subtract the contributions with just the first and just the second displacement. After division by $`c+b`$ and changing variables to x,y the remaining integral has factor $`1/D^2`$ and integrand

```math
         |L_0(x)-L_1(y)|-|L_0(x)-y|-|x-L_1(y)|+|x-y| .
```

The linear terms disappeared; the zero-displacement contribution is zero. The last display equals

```math
   -2\int_{\mathbb R}
      ({\bf1}_{L_0(x)>z}-{\bf1}_{x>z})
      ({\bf1}_{L_1(y)>z}-{\bf1}_{y>z})\,dz
```

by expanding the squared difference of two indicators. On the support of this product, x and y and hence t are within a bounded distance of z. Replacing $`0\le t\le T`$ by $`0\le z\le T`$ therefore costs $`O(1)`$ in the integral, uniformly over grids with a common gap bound. Now integrate in x,y first, take expectations, divide by T and pass to infinity. Each single-displacement contribution gives its own variance formula from §4 by stationarity alone. The mixed term in the drop changes sign in the final cost. This proves (10).

For root grid $`\mathbb Z`$, write $`\psi=\psi_{\mathbb Z,A}`$. It is continuous, periodic of period one and has mean zero: integrate one cell's signed displacement, which averages to zero. Its derivative in the sense of distributions is one minus the image density, the latter $`1/A`$ on a centered subinterval of length A in each unit cell and zero elsewhere. Thus a periodic primitive P exists and its first Fourier coefficient is nonzero because $`\sin(\pi A)\ne0`$.

For any bounded-gap leaf grid G, the integral of $`\psi\psi_{G,B}`$ on $`[0,T]`$ is, up to $`O(1)`$, the sum over whole leaf cells $`[u,v]`$ there of

```math
         I(u,v)=\frac1B\int_{m-B(v-u)/2}^{m+B(v-u)/2} P(t)\,dt
                        -\int_u^v P(t)\,dt,\qquad m=(u+v)/2 .      \tag{11}
```

Indeed integrate (9) against $`\psi`$ and use its primitive. End corrections are bounded as before.

### 6. A phase-dependent displacement

Start the selected leaf at spacing $`l=h_i`$ with independent uniform offset in $`[0,l)`$, relative to $`\mathbb Z`$. Its cells are not required to have a common period with the root. At a knot x the derivative of the sum of (11) for the two adjoining cells with respect to that knot is

```math
 \begin{split}
 G(x)={}&\frac{B+1}{2B}\left[P(x+(B-1)l/2)-P(x-(B-1)l/2)\right]\\
        &-\frac{B-1}{2B}\left[P(x+(B+1)l/2)-P(x-(B+1)l/2)\right].
 \end{split}
```

The two inner integrals without dilation give zero together. Since $`Bl\in\mathbb Z`$, the second bracket equals minus the first, and

```math
               G(x)=P(x+(B-1)l/2)-P(x-(B-1)l/2).
```

This is not identically zero. Indeed $`P`$ has a nonzero first Fourier coefficient and $`(B-1)l\notin\mathbb Z`$.

Move each leaf knot x to $`x-\tau G(x)`$ for small positive $`\tau`$, preserving order and leaving the other grids untouched. Give the other leaves independent uniform offsets at their prescribed spacings. Finally shift the entire system by a common uniform amount in $`[0,1)`$. It is jointly stationary: before the final shift the law is invariant under simultaneous integer translations, since G is periodic. Each unmoved leaf remains independent of the root. Intensities do not change since the displacements are bounded.

Here is the change in (10). Average (11) over a long interval before the final common shift. Taylor expansion about each old cell, with uniform remainder $`O(\tau^2)`$ since P has bounded derivative, yields a first-order change $`-\tau G(x)^2`$ per interior knot after combining the two neighbors. The independent initial offset gives expected sum of $`G(x)^2`$ on $`[0,T]`$ equal to $`l^{-1}\int_0^T G(x)^2dx`$. Thus after division by T and passage to infinity the mixed expectation changes by

```math
                   -\frac{\tau}{l}\int_0^1 G(x)^2dx+O(\tau^2).
```

The average used here equals the expectation after the final shift, by integer stationarity. The old mixed expectation is zero by (10) and §4. In contrast the term $`E l_i^2`$ changes by only $`O(\tau^2)`$: in the spatial integral it counts the **cubes** of the new gaps. The sum of their linear changes over whole cells telescopes to a bounded end displacement. Hence (10) gives a strictly smaller expectation for small $`\tau>0`$.

Finally dilate the whole construction by $`1+\sum_i h_i^{-1}`$ to get total intensity one. Costs scale by the square of this fixed number. The unmoved starting system after this dilation had value $`{\cal A}(w)`$. Theorem 1's stationary characterization proves strict improvement and the second assertion of (4).

**An explicit three-cell period.** Take the example in Theorem 1. Here $`w_0=9/64,\ w_1=9/8`$ and the optimal independent spacings in this normalization are $`1,1/2`$. The dilation factors are $`A=2/3,\ B=2,\ D=2/3`$. Use the integer grid and a periodic leaf with cells centered at half-integers of length $`1/2+\delta`$, and at integers of length $`1/2-\delta`$, for $`0\le\delta\le1/6`$. Apply a common uniform shift. Choose $`P(0)=0`$; integrating the density difference in §5 twice gives

```math
           P(x)=x^2/2,\qquad P(1/2+x)=1/24-x^2/4
                                  \quad(|x|\le1/6).
```

By (11) the mixed expectation is

```math
         \tfrac12\int_{-\delta}^{\delta}
                         [P(x)-P(1/2+x)]dx=\delta^3/4-\delta/24 .
```

Indeed one doubled cell adds a band around zero while the other loses a band around $`1/2`$, relative to two unit intervals. Thus (10), including the unshifted root term, gives before rescaling

```math
     \frac{27}{64}+\frac{27}{8}\delta^2+9(\delta^3/4-\delta/24).
```

Use $`\delta=1/16`$ and multiply by nine for the final dilation. This gives the claimed rational comparison.

### 7. The moving thresholds force resonance

We now specialize to the coefficients of [G, (13)]. The high-resolution constant there is

```math
 {\cal C}=\left(\int_{\cal Z}\alpha(z)^{1/3}dz\right)^3.
```

At each root position z freeze the data as in [G, §5]. Put

```math
 {\cal C}_{\rm near}=\left(\int_{\cal Z}{\cal A}(\ell(z))^{1/3}dz\right)^3,
 \qquad
 {\cal C}_{\rm ind}=\left(\int_{\cal Z}{\cal A}(w(z))^{1/3}dz\right)^3 .
```

These are benchmarks using individual nearest-knot costs as in (3), and the optimal independent stationary costs, respectively. By [G, §5] all the integrals are finite.

**Theorem 3.** In this experiment,

```math
                {\cal C}_{\rm near}<{\cal C}<{\cal C}_{\rm ind}.    \tag{12}
```

All three constants are computable. The polynomial guarantee of Theorem 2 concerns a fixed compact parameter range of the local problem, not this final integration.

We recall the needed geometry. For each split lag y, let $`u(y),v(y)`$ be the two arm locations of [G, §2], in the common mass coordinate. By [G, Lemma 2] the split set is nonempty, consists of finitely many bounded open intervals, and

```math
 u(y)<.68<v(y)<1,\qquad u'(y)>0.
```

Both functions extend analytically through the endpoints on the split side, with $`v=1`$ there and $`u'>0`$. Let $`z_*`$ be the minimum value of v on the split set. At every minimizing lag $`y_*`$ there is a finite even integer k and $`d>0`$ with

```math
         v(y)=z_*+d(y-y_*)^k+O(|y-y_*|^{k+1}).
```

There are finitely many such lags; take one of **maximal** k and the branch to its right. For z just above $`z_*`$, the list $`y_i(z)`$ of all inverse branches is fixed and comes only from these minima, by compactness. In [G, (13)] each such pair of weights $`c_i,b_i`$ is a positive smooth factor in $`y_i`$ times $`|y_i'|`$, and $`\beta_i=u'(y_i)y_i'`$. The unpaired weight $`c_0`$ stays bounded and positive since the corresponding lag is regular and nonsplit.

Write $`r=(z-z_*)^{-(k-1)/k}`$ for our maximal k. For the selected branch,

```math
           c_i\asymp b_i\asymp\beta_i\asymp r,\qquad \beta_i>0 .
```

The corresponding quantities in absolute value for all other branches are $`O(r)`$. Thus $`w_0\asymp r,\ w_i\asymp r^3`$, and for this pair

```math
         h_i\asymp r^{-2/3},\qquad
         \frac{c_i+b_i\beta_i}{c_i+b_i}\,h_i\asymp r^{1/3}.
```

By continuity the product takes arbitrarily large integer values as $`z\downarrow z_*`$. At those positions (8) holds. Strict improvement persists on open subintervals by continuity of the local value [G, §5]. The lower inequality in (4) is strict over the nearest benchmark throughout this neighborhood since $`\beta_i>1`$. This proves (12).

**Effectivity of the integral.** We detail how to avoid an oracle for the exact number, multiplicity or spacing of transitions. All references in this paragraph to $`K,q,R,s,\omega,k_y`$ use [G, (2), (7), (10), (13)]. On compact intervals of positive lags these data and their needed derivatives at positive positions can be evaluated with rigorous enclosures of arbitrary precision by elementary series and interval subdivision. For (10) of [G], use monotone lower and upper sums for the fixed factor f there, with the endpoint limits given there. The other factor has argument in a compact subset of $`[0,1)`$, even after differentiating in m; the removable singularity of f at zero is treated by Taylor expansion. The same denominator gives the normalization $`\sigma^2`$ by the change of variables in [G, §4]. These descriptions also give shrinking interval bounds as the arguments range over shrinking boxes.

One can enumerate closed intervals of regular root positions together with certified inverse branches. Here are precise tests sufficient for this enumeration.

* Invert $`s(y)=z`$ by strict increase, certifying that the lag is nonsplit by the strict tests of [G, §2]. This is the right test: u and s have the same split ranges, by increase and equality at the component endpoints.
* For $`z>.68`$, search the compact parameter interval $`.50\le m\le .82`$ of [G, Lemma 2] for all solutions of

```math
          F_y(z-R(y))+F_y(z)=0,\qquad z-R(y)>0,
                       \qquad y=-2\log m .
```

At $`z<1`$ these are precisely the split preimages: the first argument is strictly less than $`s(y)`$, and both terms decrease strictly in position. Uniformly exclude $`z-R`$ near zero using $`K_y(0)>0`$ on the compact m range and uniform boundedness at $`z\ge.68`$. For $`z<.68`$ there is no search.
* Subdivide the m interval into rational boxes, proving exclusion by the preceding bounds or a nonzero interval sign, or bracketing a simple root with opposite signs and derivative bounded away from zero. Take these tests uniformly on the chosen closed z interval. One may use overlapping exclusion boxes outside the disjoint root brackets. For all but finitely many z this works on some neighborhood: inverse branches are regular there by Lemma 2, and compactness gives exclusion away from those roots. No decision at a critical value is required.

On such certified compact intervals the slopes and weights have effective compact bounds by further subdivision and implicit differentiation. For integration, (5) and the lattice rounding argument give a uniform approximation by a finite minimum of continuous functions of the parameters. More explicitly, use lattice knots with the rational spacing bounds in §3 and its left sums; the minima in d can be evaluated continuously by parametrizing the feasible interval by $`[0,1]`$ and using increasingly fine subdivisions. Its endpoints are finite maxima and minima of known continuous functions on the fixed slope-sign range. This avoids deciding equality of parameters at a knot. The finite expressions have effective uniform continuity on those boxes, immediately from the interval formulas, so rational upper and lower integrals to any accuracy are available.

Finally, uncovered positions can be charged by **lag length**. From (3) and the cube-root subadditivity bound, each of the integrals before cubing on an omitted set is at most the sum over the omitted lag branches of

```math
            \int \big(\omega(y)k_y(t(y))\,|t'(y)|^2\big)^{1/3}dy,
                       \qquad t=s,\ u,\ \text{or}\ v,             \tag{13}
```

using s on nonsplit and both u,v on split lags. In particular no inverse derivative blows up in this bound. It has effective integrable tails. For example at $`0<y<.01`$, use $`y/3\le s\le 2.5y,\ 0<s'\le2.5,\ x(s)\asymp\sqrt s`$, and [G, (7)] near $`x\le .15`$; at $`y>4`$ use $`s\ge 1-e^{-y/2}`$ and $`q_y\le \varphi(1)e^{-y/2}`$. Bounds $`10^5 y^{-1/2}`$ and $`10^5 e^{-y/6}`$ respectively suffice: at the first end the density arguments in [G, (7)] have numerators at least .85, so $`|K|,|\partial_x K|\le10`$ there, and at the second $`x(s)>.5,\ V>.98`$ gives the same bounds. Use $`k_y=A(K-x\partial_x K)/(x^3\varphi(x))`$ and $`\sigma>.15`$ from [C, §5]. Here [C] denotes [*One cut or two in a rare feedback event*](one-cut-or-two-in-a-rare-feedback-event.md).

On any remaining compact lag range a finite upper bound in (13) is effective. For split positions u is bounded effectively away from zero by the same exclusion near zero, and the denominator in implicit differentiation has a positive lower bound by strict decrease with negative derivative on this compact set. Subdivision finds such a bound. For nonsplit positions use s directly. For a finite disjoint list of certified root intervals the covered lags have disjoint interiors, with computable endpoints, counting all listed branches. The omitted length on the compact lag range can therefore be bounded from above to arbitrary precision. Enumerate finite such lists until the omitted-length charge is sufficiently small; this terminates since the regular intervals cover all but finitely many lags via their branches. Along with the tail cutoffs, this proves computability without a prescribed rate of approach to any critical position. $`\square`$
