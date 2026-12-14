# The winding factor in the marked length spectrum of a convex billiard
## Return multipliers, several minimizing orbits and flat maxima

*Research draft. Not externally reviewed or formally verified. The comparison in §1 is with two specified, publicly accessible author texts. It is not a claim about the wording of the typeset journal article.*

> **导读**　从按绕数和边数标记的最长周长，能读出周期轨道的收缩倍数吗？关键在于区分沿边界的相邻点和反弹一次的下一点。一个绕两圈的五角星，每次反弹都跳过一个点。这一差别会把对数收敛率除以二。
>
> 本文对每个给定有理数求极限。若最长轨唯一，极限就确定回归乘子。若并列，读出的是若干回归指数的倒数和，通常分不出各项。只要有一条抛物型轨道，对数极限就为零；在有限阶退化时，还能求出多项式主项。所需的次序、变分与渐近估计在文内证明。

### 1. The limit and its normalization

Take a bounded strictly convex planar table with regular $`C^3`$ boundary $`\gamma:\mathbb R/\mathbb Z\to\mathbb R^2`$, parametrized once in the positive direction. No arclength normalization is needed. For $`0<P<Q`$ integers define

```math
 \begin{aligned}
 L_{P,Q}&=\max\left\{\sum_{i=0}^{Q-1}|\gamma(x_{i+1})-\gamma(x_i)|:
        x_Q=x_0+P,\quad 0\le x_{i+1}-x_i\le 1\right\},\\
 \beta(P/Q)&=-L_{P,Q}/Q.
 \end{aligned} \tag{1}
```

The maximizing polygons obey the billiard law. For a reduced fraction this is the maximal marked length, using the indicated orientation; reversal interchanges $`P`$ and $`Q-P`$. We show below that fractions need not be reduced in the second line, and use the continuous convex extension to $`(0,1)`$. This is the billiard convention for Mather's function.

Fix coprime $`0<p<q`$ and write $`v=p/q`$. Let $`\mathcal O_v`$ be the set of maximizing periodic orbits, counting cyclic shifts once. Each has return multipliers $`e^{\pm\ell_O}`$, $`\ell_O\ge0`$, for **q** iterations of the billiard map. We call the case $`\ell_O=0`$ parabolic. Put

```math
 T=q\sum_{O\in\mathcal O_v}1/\ell_O,\qquad
 A=\frac1{qT},\qquad
 f_\epsilon(u)=\beta(v+\epsilon u)-\beta(v)-\epsilon u\beta'_\epsilon(v),
 \quad \epsilon=\pm1,\quad u>0,                                  \tag{2}
```

where the derivative is from the indicated side. A parabolic term makes T infinite and A zero. In the absence of such a term the set of orbits is finite.

**Theorem 1.** On both sides $`f_\epsilon(u)>0`$ for sufficiently small u. There is always a limit

```math
                 \lim_{u\downarrow0}u\log\frac{f_\epsilon(u)}{u}=-A .
                                                                    \tag{3}
```

If all maximizing orbits are hyperbolic, there are two-sided bounds

```math
                    f_\epsilon(u)\asymp u e^{-A/u}.                 \tag{4}
```

If any is parabolic, $`f_\epsilon(u)\ge c u^6`$ for small u. Constants may depend on the table and on $`p/q`$. No condition on the intersections of invariant manifolds is required.

In particular define

```math
 \mathfrak B=v\beta'_+(v)-\beta(v),\qquad
 D_N=N L_{p,q}-L_{Np,Nq-1}-\mathfrak B .
```

Then $`D_N>0`$ eventually, $`D_N\to0`$, and

```math
 \boxed{\displaystyle
 \lim_{N\to\infty}\frac1N\log D_N
            =-\frac1{p\sum_{O\in\mathcal O_v}1/\ell_O}.}            \tag{5}
```

Indeed $`u=Np/(Nq-1)-v=p/[q(Nq-1)]`$ and $`D_N=(Nq-1)f_+(u)`$. Thus even the centering constant can first be found by taking a limit of marked lengths. One may restrict to $`N`$ with $`(Np,Nq-1)=1`$, for instance multiples of p, and use reversal if necessary. For just one maximizing orbit, with contracting or neutral multiplier $`\lambda`$, the right side is $`(\log\lambda)/p`$. This is invertible. The same limit does not in general determine the separate multipliers when there are ties (§8).

**Comparison.** The question on existence and recovery is from Huang, Kaloshin and Sorrentino, *On the marked length spectrum of generic strictly convex billiard tables* (HKS), [Remark 4, p. 4](https://arxiv.org/pdf/1603.08838#page=4). We address the limit centered as in their Theorem 15, not the separate inverse problem for arbitrary nonmaximizing orbits. For a single hyperbolic maximizer, (5) agrees at $`p=1`$ but differs at $`p>1`$ from the rate in both of the following texts:

* [HKS, arXiv:1603.08838v2, pp. 12–13](https://arxiv.org/pdf/1603.08838#page=12), Theorem 15 and the opening of §6;
* [HKS, revision 2 archived at YMSC, p. 13](https://archive.ymsc.tsinghua.edu.cn/pacm_download/335/9075-Huang-Kaloshin-Sorrentino-Billiards_revision2.pdf#page=13), same locations, with the coprimality restriction on the sequence.

Both use the multiplier of the q-fold return and state $`\log\lambda`$ for normalization by N. We take the minus sign in (1) as in [the latter text, (7)](https://archive.ymsc.tsinghua.edu.cn/pacm_download/335/9075-Huang-Kaloshin-Sorrentino-Billiards_revision2.pdf#page=10). The issue survives the coprimality restriction. Section 8 gives an open set of examples and an elementary density argument. The distinction can be seen already between [the neighboring lifts on p. 9](https://archive.ymsc.tsinghua.edu.cn/pacm_download/335/9075-Huang-Kaloshin-Sorrentino-Billiards_revision2.pdf#page=9) and [the one-iterate change of phase in (11)–(12), p. 12](https://archive.ymsc.tsinghua.edu.cn/pacm_download/335/9075-Huang-Kaloshin-Sorrentino-Billiards_revision2.pdf#page=12). Along a single orbit an iterate moves by **p places** in spatial order. Thus those iterates are not the two adjacent lifts for a positive connection when $`p>1`$. Our proof does not use a choice of homoclinic orbit or the identification of a Peierls barrier. The [journal reference](https://doi.org/10.1215/00127094-2017-0038) is Duke Math. J. 167 (2018), 175–209; we have not checked the publisher's text against the above versions.

For a related **upper** estimate under uniform hyperbolicity in a Tonelli setting, compare [Shi and Xue, Theorem 3.2 and §3.2](https://arxiv.org/pdf/2605.00305#page=11). Our conclusions are pointwise at a fixed rational. Truncating connecting paths will give an upper bound; the lower bound comes from charging every crossing for inserting one more block.

**Theorem 2 (finite-order parabolic case).** For x fixed let $`F(x)`$ be the minimum negative perimeter in (1) with $`P=p,Q=q,x_0=x`$; put $`e=\min F`$. Let $`\mathcal A`$ consist of the zeros of $`F-e`$ modulo one, including every cyclic phase. Suppose this set is finite and at each a the first nonzero Taylor term of $`F-e`$ has finite order $`m_a`$, with coefficient $`c_a>0`$. We assume $`F`$ is $`C^{m_a}`$ locally there; all orders are even. Write $`m=\max_a m_a>2`$, and let $`B_a`$ be the positive mixed stiffness in (11) below. Put

```math
 \begin{aligned}
 \mathcal D(z)&=\sum_{m_a=m}\sqrt{2B_a}\int_{\mathbb R}
                  \left(\sqrt{c_a |s|^m+z}-\sqrt{c_a|s|^m}\right)\,ds,
                 \quad z>0,\\
 \mathcal C&=\max_{z>0}\{\mathcal D(z)-z\},\qquad
                 \nu=\frac{m+2}{m-2}.
 \end{aligned}
```

Then on **both** sides

```math
                f_\epsilon(u)\sim q^\nu\mathcal C\,u^{\nu+1}.       \tag{6}
```

In particular $`D_N\sim (p/q)^{\nu+1}\mathcal C N^{-\nu}`$ by substitution. The integral converges and $`\mathcal D(z)=\mathcal D(1)z^{1/2+1/m}`$, so $`\mathcal C`$ is finite and strictly positive. The contributions in this formula come only from the flattest sites.

### 2. Order and a nonnegative block cost

Use the strip $`0\le y-x\le1`$ and the cost $`S(x,y)=-|\gamma(y)-\gamma(x)|`$. A finite path of n edges with given ends of net displacement strictly between 0 and n minimizes only with interior steps. Indeed a step of size 0 or 1 has zero chord. If it is next to an interior step, move the common vertex slightly to make both steps interior. The triangle inequality is strict since distinct boundary points cannot be collinear in triples. For adjacent 0 and 1 one gets two nonzero chords in place of zero chords. These cases exhaust the possibilities, and the same proof works cyclically. All minima exist by compactness, taking the initial site modulo one when it is free. For fixed n and total displacement in any compact subset of $`(0,n)`$, all minimizing steps stay uniformly interior. One can see compactness of the minimizing family by continuity of the minimum: the step vectors with the required sum vary continuously as compact sets, by mixing with all-zero or all-one vectors.

At interior pairs the entries of the gradient of S are respectively the tangential component of the directed chord unit vector at its start and the negative one at its end, with tangent vectors in the chosen parametrization. Thus

```math
 S_2(x_{i-1},x_i)+S_1(x_i,x_{i+1})=0,\qquad
 S_{12}(x,y)=
 \frac{(\gamma'(x)\cdot n)(\gamma'(y)\cdot n)}{|\gamma(y)-\gamma(x)|}<0, \tag{7}
```

where n is a unit normal to the chord. The equation is reflection, with uniquely determined forward and backward continuation. The opposite signs follow from strict convexity. In particular the maximizing polygons give actual billiard orbits.

If two paths minimizing with fixed ends have both ends weakly ordered in the same direction, with at least one strict, all their interior sites are strictly ordered. Indeed take pointwise minimum and maximum: both are admissible and total cost does not increase. A strict interchange across an edge would give strict decrease by integrating $`S_{12}<0`$ on the rectangle of the interchange, contained in the strip since the extreme steps are the original ones. Thus the two new paths also minimize. At an interior contact their equations (7) force both neighbors to coincide, hence both ends. This excludes even contact. Exactly the same proof, with cyclic comparison including the last edge, shows any two periodic minimizers of the same type $`(P,Q)`$ are strictly ordered as lifts or identical. This applies to all time translates and integer shifts of a single periodic minimizer.

Consequently on such an extended periodic path every l-step displacement lies between the floor and ceiling of $`lP/Q`$. Compare with the l-shift minus an integer and use the average displacement to decide the order. In particular a reduced $`(p,q)`$ has q distinct sites modulo one, and their spatial order is translated by p ranks on taking one billiard step. Indeed the lift of this permutation preserves order by the same comparison, and its q-th power is translation by p periods. Different maximizing orbits cannot share a starting site. Periodic minimizers are also uniformly away from steps 0 and 1 for **all periods** as long as $`P/Q`$ stays in a compact subinterval of $`(0,1)`$. Otherwise, along a subsequence with one step tending to 0 (respectively 1), every fixed number of following steps tends to 0 (respectively 1) by reflection. To see the boundary limit, the tangential component divided by the local speed tends to $`1`$ (respectively $`-1`$), impossible for any interior limiting chord or for a step at the opposite boundary. This contradicts the l-step bound for a large fixed l.

Fix $`p,q`$ from now on and put

```math
 h(x,y)=\min_{x_0=x,\ x_q=y+p}\sum_{i=0}^{q-1} S(x_i,x_{i+1}),
                   \qquad -p\le y-x\le q-p .
```

Thus $`F(x)=h(x,x)`$. The function h is continuous on the strip, locally Lipschitz in its interior (vary the ends alone), and periodic by simultaneous integer translation. For each s choose a minimizing path from s to $`s+p`$, periodically by translation, and let $`g(s)`$ be its last momentum $`S_2(x_{q-1},s+p)`$. This is bounded and measurable because the intermediate sites are monotone in s. Define

```math
 \bar g=\int_0^1 g(s)\,ds,\qquad
 J(x,y)=h(x,y)-e-\int_x^y g(s)\,ds .
```

We have, with a fixed $`c>0`$,

```math
 \begin{aligned}
 J(x,y)&\ge F(x)-e+c|y-x|^2,\\
 h(a,d)+h(b,c')-h(a,c')-h(b,d)&\ge c_1(b-a)(d-c')
                      \quad(a<b,\ c'<d).
 \end{aligned} \tag{8}
```

The second line is for rectangles of feasible endpoints whose displacements $`p+y-x`$ lie in a compact subinterval of $`(0,q)`$, with $`c_1>0`$ depending on that subinterval.

For the proof take two minimizing paths from $`x<x'`$ to a common end. On such compact ranges the site differences $`d_i\ge0`$ obey

```math
                   b_{i-1}d_{i-1}+b_i d_{i+1}=a_i d_i
                   \quad(0<i<q),
```

by integrating the derivative of (7) on the segment between the two paths. Each $`b_i`$ is an average of $`-S_{12}`$, bounded below by a positive constant, and the diagonal coefficients are bounded. Thus $`d_{q-1}\ge c_2(x'-x)`$. The terminal momentum with start x exceeds that with start $`x'`$ by at least $`c_1(x'-x)`$. At a common start, increasing the end similarly decreases the initial derivative $`S_1`$ by at least a positive constant times the increment. These statements are for *any* minimizing paths. For fixed x at differentiability points in y, $`h_2(x,y)`$ equals the final momentum of every minimizing path, by using that path as a trial. Integration gives the rectangle inequality. Comparing $`h_2(x,s)`$ with $`g(s)`$ gives a difference of the sign of $`s-x`$, with magnitude at least $`c_3|s-x|`$ for $`|s-x|`$ sufficiently small. Integrate from x to y. Even on longer intervals the initial piece gives the required quadratic bound after reducing the constant since displacements are bounded. Pass to boundary points by continuity.

For a path with $`Nq`$ steps of net integer displacement P, subtract $`ip`$ from its sites at times $`iq`$. The resulting N block steps have net displacement $`P-Np`$. For fixed block sites their exact minimum action is the sum of h, thus at least $`Ne+(P-Np)\bar g`$, with equality for repetitions at $`P=Np`$. In particular (1) is well defined with unreduced fractions. Repeating cycles to a common length now proves, by (8) and Cauchy–Schwarz,

```math
                 \beta(w)\ge\beta(v)+\bar g(w-v)+cq(w-v)^2          \tag{9}
```

for every rational w in $`(0,1)`$. At every rational v this gives a supporting line. Their supremum is finite by interpolation, agrees with (1), and gives its continuous convex extension. It is strictly convex since an affine interval would contradict (9) at an interior rational.

### 3. The local return and a crossing inequality

Write $`\mathcal A`$ also for the periodic lift when working on the line. At a site $`a\in\mathcal A`$ the minimizer defining $`h(a,a)`$ is unique, since it extends periodically and periodic minimizers meeting at a site coincide. The full cyclic Hessian is positive semidefinite and the Hessian on the $`q-1`$ interior variables is **positive definite**, even if the orbit is parabolic. Indeed its failure would give a nonzero vector with zero component at the pinned site and zero quadratic form for the cyclic Hessian. Taking absolute values cannot increase that form by the negative nearest-neighbor entries, including both edge contributions for $`q=2`$. The resulting nonnegative vector is in the kernel. At a zero component the kernel equation forces both neighbors zero, a contradiction.

The implicit function theorem and compactness now give a unique minimizing branch near $`(a,a)`$ with $`C^2`$ intermediate coordinates. The action h there is $`C^3`$ by its first derivative formula. The diagonal g there is $`h_2(s,s)`$. In particular for nearby x,y,

```math
 J(x,y)=F(x)-e+\int_x^y\int_x^s -h_{12}(t,s)\,dt\,ds,             \tag{10}
```

also for $`y<x`$ with oriented integrals. By (8),

```math
 B_a=-h_{12}(a,a)>0,\qquad
     2\cosh\ell_a=\frac{h_{11}(a,a)+h_{22}(a,a)}{B_a}
                 =2+\frac{F''(a)}{B_a}\ge2 .                      \tag{11}
```

Indeed the equation $`h_2(x,y)+h_1(y,z)=0`$ gives a $`C^2`$ local invertible map $`(x,y)\mapsto(y,z)`$, with eigenvalues $`e^{\pm\ell_a}`$ by linearizing. It is the q-fold billiard return in these coordinates, since the second site y may be exchanged for the initial momentum $`-h_1(x,y)`$, by the nonzero mixed derivative. The intermediate sites solve (7), and the momentum at the end determines the continuation. In particular a pair in this neighborhood along a globally minimizing periodic path forces its succeeding and preceding pairs to follow the local map and inverse, by uniqueness of the one-step dynamics. Multipliers are the same for every cyclic phase of the orbit. If all $`\ell_a>0`$, (11) gives isolation and hence finiteness by compactness.

For a sign $`\epsilon`$, with $`N`$ a sufficiently large integer, define

```math
 \begin{aligned}
 E_N&=\min_{x_N=x_0+\epsilon}\sum_{i=0}^{N-1}J(x_i,x_{i+1})
    = Nq\{\beta(v+\epsilon/(Nq))-\beta(v)\}-\epsilon\bar g,\\
 E_\infty&=\epsilon\{\beta'_\epsilon(v)-\bar g\},\qquad
 \Delta_N=E_N-E_\infty=Nq f_\epsilon(1/(Nq)).
 \end{aligned} \tag{12}
```

The minimum uses admissible block steps. Undoing the block translations proves the equality; convexity gives $`E_N\downarrow E_\infty`$. Any minimizing block path lifted by translation is strictly monotone in the direction of $`\epsilon`$. Compare the original $`Nq`$-periodic path with its q-shift minus p using the order in §2. Its block displacements, before subtracting p, stay in a compact subinterval of $`(0,q)`$ by the uniform interior bound.

At any crossing step x to y straddling any lift a of a minimizing site (an endpoint may equal a), let $`d=\max(|x-a|,|y-a|)`$. Then

```math
                    E_N-E_{N+1}\ge c_a' d^2.                       \tag{13}
```

The constant is independent of N; estimates for one fixed a suffice when the set is not finite. To prove this, insert a. The action improvement is at least $`c_1|x-a||y-a|`$ by the rectangle in (8), since $`h(a,a)=e`$ and the integrals telescope. Displacements in the rectangle lie between p and the original net block displacement. This proves (13) for comparable distances.

Suppose $`x\le a\le y`$ and $`|x-a|\le\tau|y-a|`$ for a sufficiently small fixed $`\tau`$. Since the step is at most one, $`(x,a)`$ is in the smooth neighborhood. Hold any minimizing intermediate sites of the two inserted blocks fixed, and vary their common site. At a, the left derivative contribution is $`h_2(a,a)+O(\tau |y-a|)`$; the right is at most $`h_1(a,a)-c_1|y-a|`$ by the common-start comparison in §2. Their sum is at most $`-c_1|y-a|/2`$ since $`F'(a)=0`$. The trial second derivative is bounded over a uniform neighborhood by the fixed-length interior bound. Moving the inserted site towards y by a small fixed fraction gains at least a constant times $`|y-a|^2`$. If the other distance is the smaller, use the common-end comparison and move towards x. For a descending crossing both derivative signs reverse and the shift is again toward the farther end. This proves (13).

### 4. Time spent at each minimum

Equation (13) implies $`\Delta_N>0`$ and $`d=O(\sqrt{\Delta_N})`$ at each fixed minimizing site. First consider the case of only hyperbolic sites. Near a, in an eigenbasis, the norm r of the displacement of a block pair from $`(a,a)`$ satisfies $`r_{\rm next}\le e^{\ell_a}r+Cr^2`$ both forward and backward. Iteration gives $`r_i\le 2e^{i\ell_a}r_0`$ as long as $`e^{i\ell_a}r_0\le c`$ for small fixed c: divide by $`e^{i\ell_a}`$ and sum the geometric bounds on the quadratic terms. From each crossing pair the path must therefore stay near a for at least

```math
               \ell_a^{-1}\log(1/\sqrt{\Delta_N})-O(1)
```

steps in **each** direction. Choose disjoint neighborhoods of all lifts. Counting on the infinite path modulo its period, the visits to distinct lifts are disjoint and those to translates of one site repeat with period N. Thus

```math
         N\ge T\log(1/\Delta_N)-O(1),\qquad
         \Delta_N\ge c\exp(-N/T),                                 \tag{14}
```

since $`\sum_{a\ {\rm mod}\ 1}1/\ell_a=q\sum_O1/\ell_O=T`$.

For parabolic sites we record a local estimate also useful later. For a monotone segment in the smooth neighborhood put $`s_i=|x_i-x_{i-1}|`$, $`r_i=|x_i-a|`$. The stationarity equation at $`x_i`$ gives

```math
 b_i^+ s_{i+1}= b_i^- s_i+\epsilon F'(x_i),\qquad
 b_i^\pm=B_a+O(r_i+s_i+s_{i+1}),\quad
 |b_i^+-b_i^-|\le C(s_i+s_{i+1}),                                  \tag{15}
```

where $`\epsilon`$ denotes direction of motion. The coefficients are averages of $`-h_{12}`$ on the incoming horizontal and outgoing vertical segments ending or beginning at $`(x_i,x_i)`$, respectively. In reverse time the same statement uses transposed h. They are positive and products of their ratios over any subsegment are bounded above and below by constants, by summability of the step sizes on a monotone visit.

If $`F''(a)=0`$, then $`|F'(x)|\le C|x-a|^2`$ there. Starting at a crossing pair of size d, the path stays local at least $`c d^{-1/3}`$ steps, for all small d. Here is a direct bound. Until exiting the neighborhood, iteration of (15) gives $`s_{i+1}\le C_0(d+\sum_{j=1}^i r_j^2)`$, with the crossing at indices $`0,1`$. Induct on $`s_j\le 2C_0d`$, increasing $`C_0`$ if needed. Then $`r_j\le C_2(j+1)d`$ and $`\sum_{j=1}^i r_j^2\le C_3(i+1)^3d^2\le d`$ up to the asserted time if c is small. The calculation is valid also for the first prospective exit from a smaller neighborhood, since the local return is continuous at the fixed pair. Such a stay has length at most N, up to a bounded endpoint adjustment, as the path moves one period in N steps. Thus $`d\ge c N^{-3}`$. Applying (13) for this same a for each integer between N and $`2N`$ and summing yields $`\Delta_N\ge c N^{-5}`$.

### 5. Connecting paths and upper bounds

Suppose $`\mathcal A`$ is finite modulo one. In the minimizing paths for (12), center a window at a crossing of the midpoint of each pair of consecutive lifts of $`\mathcal A`$, in the direction of travel. Consecutive centers separate by times tending to infinity, by (13) and continuity of finitely many forward and backward iterates at each fixed pair. Extract limits on all finite windows along a common subsequence. The resulting doubly infinite monotone paths stay in the indicated closed intervals: they lie between the two surrounding crossings of minimizing sites, whose distances from the respective sites tend to zero. Each limiting path straddles its midpoint. Their total J cost in one period is at most $`E_\infty`$, by disjointness on fixed windows, nonnegativity and continuity of J. Each path tends to its designated endpoints by monotonicity, (8) and finite cost. No endpoint can be attained in finite time: two consecutive identical sites there would force constant continuation, by the local return equation and its inverse. On the tails the smooth three-site equation holds by passage to the limit. These properties suffice; uniqueness of the connecting paths is not required.

On a tail approaching a hyperbolic site a, use indices going toward the endpoint. Then $`r_i=O(e^{-i\ell_a})`$. In fact linearization gives

```math
        r_{i-1}+r_{i+1}-2\cosh(\ell_a) r_i
                    = O(r_{i-1}^2+r_i^2+r_{i+1}^2).
```

For fixed $`\ell_a/2<u<\ell_a`$ the small linear multiples can first be absorbed to give $`r_{i-1}+r_{i+1}\ge2\cosh(u)r_i`$. Comparison gives $`r_i\le C e^{-ui}`$. Now the left hand side of the display is at least $`-C e^{-2ui}`$; compare from above by $`C'e^{-i\ell_a}-C''e^{-2ui}`$, choosing $`C''`$ large for the difference inequality and then $`C'`$ for the initial bound. Both comparisons follow by excluding a positive interior maximum of the difference, which tends to zero at infinity.

If all minimizing sites are hyperbolic, truncate each of the two tails at a at a distance in steps $`\lfloor N/(2\ell_a T)\rfloor-O(1)`$ from its center. Join the cut ends through a. The added J cost is $`O(e^{-N/T})`$ by (10); choose the fixed subtractions large enough to fit the joins. Unused steps can be spent at any minimizing site for zero. Thus $`\Delta_N\le C e^{-N/T}`$. With (14) and (12) this proves (4) on the sequence $`u_N=1/(Nq)`$. Monotonicity of $`f_\epsilon`$ and bounded ratio of the comparison at consecutive arguments give (4) everywhere near zero. The same interpolation transfers the parabolic lower bound from §4, and $`f_\epsilon(u)=o(u)`$ by the directional derivative. This proves Theorem 1.

For Theorem 2 we need further tail estimates. Suppose $`m_a=l>2`$ and use indices approaching a. Since $`s_i=r_{i-1}-r_i`$, the sign of the last term in (15) is negative there. The product bound in (15) and the Taylor hypotheses give

```math
              s_i\asymp \sum_{j\ge i} r_j^{\,l-1},\qquad
              r_i\le C i^{-2/(l-2)},\qquad
              s_i\le C r_{i-1}^{\,l/2}.                             \tag{16}
```

For the first statement iterate (15) backwards, using $`s_i\to0`$. To get the second, an interval of distances $`[r/2,r]`$ can contain at most $`C r^{1-l/2}`$ consecutive sites: summing the first inequality over all but the entering step of such a run of length L costs at least $`c(L-1)^2r^{l-1}`$ out of at most r. Sum the geometric series over dyadic intervals down to $`r_i`$. For the third, first $`s_j\le C s_i`$ for $`j\ge i`$. At least a constant times $`r_i/s_i`$ successive sites starting at i therefore have distance at least $`r_i/2`$. Hence $`s_i^2\ge c r_i^l`$. Substitute back to obtain $`s_i\le C\sum_{j\ge i} s_j r_j^{l/2-1}\le C r_{i-1}^{l/2}`$. These estimates hold in either time orientation.

In particular

```math
                          \Delta_N=O(N^{-\nu}).                      \tag{17}
```

Indeed reserve a fixed small positive fraction of N for each tail and for each join to the endpoint. For $`l>2`$ the cut is then at distance $`r=O(N^{-2/(l-2)})`$; use equal steps to the endpoint at total J cost $`O(Nr^l+r^2/N)=O(N^{-(l+2)/(l-2)})`$ by (10). The hyperbolic cuts and joins cost exponentially little. The sum is bounded as claimed.

### 6. The scaled passage through a flat site

We prove the lower bound on the constant in (6). In this and the next section use

```math
 r=N^{-2/(m-2)},\qquad r^m=r^2/N^2=N^{-1-\nu}.
```

At each site with $`m_a=m`$ use $`s=(x-a)/r`$ and the scaled interval $`[-R,R]`$, with $`R>1`$ fixed as $`N\to\infty`$. During a passage of the minimizing paths of (12) through this interval the mesh in s tends to zero, including the two steps crossing the outer ends. Indeed the step at a has size $`O(N^{-\nu/2})=O(r/\sqrt N)`$ by (13),(17). Iterate (15) forwards and backwards from that step up to the first exits. The accumulated derivative contribution is at most $`C_R N r^{m-1}=C_R r/N`$, since the passage takes at most $`N+1`$ steps. This also covers the first exiting step by the local map as in §4. Thus we may use the entire segments from just outside one end to just outside the other, and their endpoints converge in scaled coordinates to the two ends $`-R,R`$ in the order of travel. All these segments are disjoint modulo N for large N.

For a local segment in bounded s, (10) gives

```math
 J(x_i,x_{i+1})=r^m(c_a+o(1))|s_i|^m
               +\tfrac12 r^2(B_a+o(1))(s_{i+1}-s_i)^2,              \tag{18}
```

where in §§6–7 the $`s_i`$ denote **scaled positions**, not step sizes. The errors are uniform for fixed R. Add a price $`z r^m`$ per step, for arbitrary fixed $`z>0`$. The arithmetic-geometric mean bound and monotonicity give

```math
 \liminf_N N^\nu\sum_{\rm passage}(J+zr^m)
               \ \ge\ I_a(R,z)
       :=\int_{-R}^R\sqrt{2B_a(c_a |s|^m+z)}\,ds.                  \tag{19}
```

Indeed $`N^\nu r^{1+m/2}=1`$ and the lower sums converge by the mesh bound. The same comparison works for pieces on one side and for $`z=0`$.

Here is the reverse construction on a fixed scaled segment. Traverse from one end to the other, in the required direction, at speed

```math
             |\dot s|=\sqrt{2(c_a |s|^m+z)/B_a},\qquad z>0 .
```

Its time from $`-R`$ to R, or conversely, is $`\partial_z I_a(R,z)`$. Sample the trajectory on each half in equal times with the number of steps rounded up from N times that half's duration. This includes a as a site. Endpoints tending to the required scaled endpoints can be used instead. By (18) and Riemann sums, the scaled total J cost tends to

```math
              I_a(R,z)-z\,\partial_z I_a(R,z).                    \tag{20}
```

In detail the sums have time mesh $`(1+o(1))/N`$; their limiting integrand is $`c_a|s|^m+B_a\dot s^2/2`$, which after adding z has integral $`I_a(R,z)`$. For the same passage with **no length constraint**, letting $`z\downarrow0`$ after taking limits gives an upper cost $`I_a(R,0)`$, since $`z\,\partial_z I_a(R,z)\le C_R\sqrt z`$.

Replace the chosen segments of the minimizing paths by these free-length passages with exactly the same endpoints. The outside sites are left unchanged. Whatever the new number of steps, a path making one turn in the block coordinates costs at least $`E_\infty`$ by (12) and the supporting slope at v, or simply by convexity. It follows that the original excess is at least the sum of the original segment costs minus the sum of the replacement costs. The original price charge in (19), summed across all segments, is at most $`Nzr^m`$. Taking the free-length limit for the replacements gives

```math
         \liminf_N N^\nu\Delta_N\ge
                \sum_{m_a=m}\{I_a(R,z)-I_a(R,0)\}-z .
```

Let $`R\to\infty`$ and then maximize over z. This proves the lower bound $`\mathcal C`$.

### 7. Fitting all passages into a single period

Let $`z_*>0`$ be the unique maximizer defining $`\mathcal C`$, so $`\mathcal D'(z_*)=1`$. First fix $`z>z_*`$. We use the infinite paths of §5 with total J cost at most $`E_\infty`$.

For each $`m_a=m`$, cut the two tails going into a at the first distance at most Rr from a, counting from their respective midpoints. Their scaled cut positions tend to $`\pm R`$, and on each omitted tail the mesh tends uniformly to zero by the last part of (16). In fact each such step is at most a constant times the previous distance to the power $`m/2>1`$, so at entry the ratio of distances tends to one. By (18)–(19) at zero price, the scaled cost of the two omitted tails together is at least $`I_a(R,0)-o(1)`$. For the infinite sums one can first stop at an arbitrarily small positive scaled distance and then let that distance tend to zero. The number of steps retained up to the cuts at the sites of order m is bounded by $`C N R^{1-m/2}+O(1)`$ with C independent of R, by (16). This counts both sides and all such sites.

At any lower order $`2<l<m`$, use $`O(N^\delta)`$ steps each for a retained tail and a join to its site as in (17), with $`\delta<1`$ so close to one that $`\delta(l+2)/(l-2)>\nu`$ for all such l. The total added cost at lower orders is $`o(N^{-\nu})`$; the same holds at hyperbolic sites using $`N^\delta`$ steps. Join the two cuts at each flattest site by (20) at the fixed price z. The limiting fraction of N required for these joins is

```math
              \sum_{m_a=m}\partial_z I_a(R,z)
                       \le \mathcal D'(z)<1 .
```

Indeed differentiation integrates an $`O(|s|^{-m/2})`$ tail. Thus for all large fixed R and then large N the retained parts and all joins fit, with unused steps spent at a minimizing site. They make exactly one turn. Subtracting the omitted costs,

```math
 \limsup_N N^\nu\Delta_N\le
    \sum_{m_a=m}\{I_a(R,z)-I_a(R,0)-z\,\partial_z I_a(R,z)\}.
```

Sending R to infinity and then z down to $`z_*`$ gives $`\mathcal C`$, as required. Equation (12) yields (6) at $`u_N`$; between consecutive such points the ratios of the power comparison tend to one. This completes Theorem 2. $`\square`$

### 8. Examples and the single-orbit case

**An open dense condition at any one rational.** In the class of positively curved $`C^j`$ boundaries for each integer $`j\ge3`$, uniqueness and hyperbolicity of the maximizing orbit at a fixed reduced $`p/q`$ are open and dense. Openness follows from the positive definite cyclic Hessian (its pinned submatrix is positive definite, and its remaining scalar Schur complement is $`F''(a)>0`$), the implicit function theorem and compactness. To see density choose one maximizing polygon, put an interior point at the origin, and take a smooth nonnegative periodic function $`\psi`$ with zeros exactly at its q parameter values, all quadratic. Perturb the parametrization to

```math
                          (1-t\psi(x))\gamma(x),\qquad t>0
```

for arbitrarily small t. For a maximizing polygon the derivative of perimeter with respect to moving each vertex radially **out** is strictly positive: its gradient in that vertex is normal by (7), points outward with positive magnitude by strict convexity, and the radial vector has positive outward projection. These derivatives remain uniformly positive near the compact set of maximizers for small t. Elsewhere the uniform initial gap excludes competition. Thus no nearby polygon remains maximizing unless all its vertices are zeros of $`\psi`$ and it was already maximizing. Such a polygon is the chosen one up to cyclic shift by §2. At that polygon the Hessian of negative perimeter gains a strictly positive diagonal matrix, since the positions and first derivatives of the parametrization are unchanged and each second derivative acquires $`-t\psi''\gamma`$. The new maximum is hyperbolic by (11). This proves the assertion. In particular the normalization discrepancy for $`1<p<q/2`$ is not confined to exceptional tables.

**Explicit tables.** In polar angle $`\varphi=2\pi x`$ take the radius

```math
                       1-H(q\varphi)
```

where H is smooth nonnegative of period $`2\pi`$, sufficiently small in $`C^2`$ and with a nonempty finite zero set. These are positively curved tables. For the unit circle the chord at angular increment d is $`2\sin(d/2)`$, strictly concave on $`[0,2\pi]`$. For the fixed type $`(p,q)`$ only regular stars maximize, with all increments $`2\pi p/q`$; there is a uniform gap away from a small neighborhood of these increments. Near them each chord increases strictly in each radius close to one, since the partial derivative at the unit radii is $`\sin(d/2)>0`$. Hence the maximizing orbits are exactly the regular stars based at zeros of H, one orbit per zero $`\varphi_*`$ modulo $`2\pi`$ of the argument of H.

Write $`s_0=\sin(\pi p/q)`$. In angular coordinates, the two pure second derivatives of the negative chord length at such a star are $`s_0/2+q^2 H''(\varphi_*)s_0`$, and the mixed derivative is $`-s_0/2`$. Thus the one-step linear recurrence has characteristic roots $`e^{\pm\mu}`$, where

```math
               \cosh\mu=1+2q^2H''(\varphi_*),\qquad \ell_O=q\mu.   \tag{21}
```

For $`p=2,q=5,\ H(\varphi)=t(1-\cos\varphi)`$ the rate in (5) is $`-\tfrac52\operatorname{arcosh}(1+50t)`$ for all sufficiently small $`t>0`$, including along the even N required by coprimality.

At two prescribed zeros we can realize arbitrarily small positive values of the two second derivatives. For example with $`h_i(\varphi)=1-\cos(\varphi-\varphi_i)`$ at distinct $`\varphi_1,\varphi_2`$, take $`H=h_1h_2(t_1h_2+t_2h_1)`$; the second derivatives are $`t_1h_2(\varphi_1)^2,\ t_2h_1(\varphi_2)^2`$. Thus by (21) the pairs of return exponents $`(2l,2l)`$ and $`(3l,3l/2)`$ for small $`l>0`$ give the same limit (5), even with the same number of orbits and the same $`L_{p,q}`$. This is a statement about that scalar rate, not about information in the rest of the marked length spectrum.

Finally a zero with $`H(\varphi_*+z)=h_* z^m+O(z^{m+1})`$, $`h_*>0`$, m even and greater than two, gives

```math
              c_a=2q s_0 h_* (2\pi q)^m,\qquad
              B_a=(2\pi)^2s_0/(2q).
```

Indeed the regular star rotated by $`2\pi(x-a)`$ has this leading cost increment. Its gradient in the intermediate sites is $`O(|x-a|^{m-1})`$ by comparison with the circle; the invertible pinned Hessian makes the reoptimization error $`O(|x-a|^{2m-2})`$. The quadratic form for pinned endpoint variations at a is that of q identical edges of stiffness $`s_0/2`$ in angular coordinates; equal increments minimize their sum of squares. This yields the stated mixed stiffness. Taking $`H=t(1-\cos\varphi)^{m/2}`$ gives every even order in Theorem 2.
