# A six-bounce response determines three analytic scatterers
## One mark, translations of one obstacle, and the number of sampled positions

*Research draft. Candidate proof. No claim of external review, formal verification or priority.*

> **导读**　有三座互不相交的凸障碍物。移动第三座，只量一条封闭光路的长度。光路先从第一座垂直出发，碰第三座，再碰第一座，垂直到达第二座，然后原路折返。把长度当作第三座平移量的函数，只知道它在任意小的开圆盘上的值，能复原哪几座障碍物？
>
> 下面证明，在边界解析、正曲率和无遮挡的条件下，**三座都能复原**。长度的梯度先给出碰到第三座的两条射线，却没标明哪条直达、哪条先反射了一次。先不分这两条射线，固定其中一个方向，转动另一个方向，就能量出第三座的曲率半径。接下来把射线延拓到所有方向。直达射线给出一张图，反射射线却在有向直线空间里绕两圈，并且恰好包含某条切线。这条切线把剩下的平行偏移也定死了。
>
> 还有一个定量版。在有统一解析界的紧类中，把误差压到 $`\varepsilon`$ 的量级，只需预置 $`O(\log(1/\varepsilon))`$ 个平移位置并把每处测到固定幂精度。这个位置数的量级即使换成任意连续实数读数，一般也不能再减。这里没有把「不移动时只量一个数」和「量这一个数对移动的响应」混为一谈。

### 1. The measurement and results

Consider three labelled pairwise disjoint compact convex bodies $`D_1,D_2,D_3`$ in the Euclidean plane with nonempty interiors, regular real analytic boundaries and strictly positive curvature. No line meets all three bodies. The physical table is the exterior. We translate just $`D_3`$ by a known vector u, keeping the coordinates fixed. For all u in a disk about zero the same hypotheses hold.

Denote by $`2f(u)`$ the perimeter of the periodic trajectory with cyclic word

```math
                             1\,3\,1\,2\,1\,3.                     \tag{1}
```

In the notation of [Osterman, *On length spectrum rigidity of dispersing billiard systems*](https://doi.org/10.3934/jmd.2023025), [author version, pp. 2–3, 23–24](https://arxiv.org/pdf/2208.12244), this is $`\ell_{1,2}`$, since rotating the word gives $`3\,1\,3\,1\,2\,1`$. Section 6, Conjecture 3 there asks about identifying the three scatterers by the collection of responses $`\ell_{m,n}`$ as individual isometries vary in a submanifold, mentioning translations and motion of a single scatterer. We treat the submanifold consisting of translations of scatterer 3 alone, on any open patch in the admissible region. A common translation of the table is invisible. Our labelled conclusion uses the same known translation vectors in both experiments and leaves **only** this freedom. We do not treat every submanifold, in particular not a single fixed configuration. We need no dynamical inverse result about the unperturbed table.

**Theorem 1.** The germ of f at zero determines the three labelled obstacles up to common translation. In fact, write $`e_1,e_2`$ for any two independent unit directions in the translation plane. It suffices to give the values, gradients and Hessians of f along the two short lines $`u=t e_i`$. For each line it suffices to know these quantities on any infinite subset with limit point zero.

The same conclusion holds for the values alone on

```math
                      u_j=s_j e_1+\exp(-1/s_j^2)e_2,
                    \qquad s_j>0,\quad s_j\longrightarrow0.         \tag{2}
```

Thus even a single smooth one-dimensional path of translations can suffice. This path is not analytic at zero.

**Theorem 2.** At any one table, a differentiable deformation with real analytic first variations of the three support functions has zero first variation of the response germ if and only if the first variation is a common translation. Differentiability in the $`C^3`$ norm suffices. Here it is enough to assume the variation of the values is zero on (2).

Here and below write

```math
 n(a)=(\cos a,\sin a),\quad t(a)=(-\sin a,\cos a),\qquad
 C_i(a)=h_i(a)n(a)+h_i'(a)t(a),\quad \rho_i=h_i+h_i''.
```

Thus $`h_i`$ is the support function, $`C_i`$ is the point with outward normal $`n(a)`$ and $`C_i'=\rho_i t`$, with $`\rho_i>0`$. We normalize $`C_3(0)=0`$ by common translation; zero in this normalization is the **normal angle**, not a translation parameter.

Call a collection of normalized tables a compact analytic class if, on some common closed strip $`|\Im a|\le\sigma`$, $`\sigma>0`$, the three periodic support functions form a compact set in the uniform norm, are holomorphic inside, and every member satisfies the table hypotheses. Equivalently for our estimates one can use a uniform bound on a wider strip and take a compact closure on a narrower strip with the geometric conditions maintained. Write $`d_0=\max_i\|h_i-\widetilde h_i\|_\infty`$ on the real circle after normalization. This is the maximum of the three Hausdorff distances in that frame.

**Theorem 3.** Fix a compact analytic class. Inside any prescribed disk about zero small enough to be admissible for the class, for each $`N\ge1`$ one can choose at most N translation vectors $`u_j`$, independently of the unknown table, such that

```math
             d_0\ \le\ C\left(e^{-cN}+
                      \max_j|f(u_j)-\widetilde f(u_j)|^{\,c}\right)  \tag{3}
```

for any two members of the class. The constants $`C,c>0`$ are independent of N and the two tables. In particular, the inverse from the uniform norm of f on a disk is Hölder continuous. The sampling assertion concerns information, not computational complexity.

For some such compact class and all $`N\ge1`$, **any** N continuous real-valued measurements on the class agree on two tables with $`d_0\ge c' e^{-C'N}`$. Thus with exact samples the exponential scale in (3) is optimal in general. Even for the entire response on a disk one cannot replace the Hölder term by a Lipschitz estimate in general.

We first describe the global argument giving uniqueness, then make it quantitative. All use of analytic continuation for the main result is in one real variable.

### 2. Seeing an unordered pair of rays

The half perimeter is the minimum

```math
  f(u)=\min\{|A-z|+|z-B|+|B-Q|:
             A,B\in D_1,\ z\in D_3+u,\ Q\in D_2\}.                  \tag{4}
```

Indeed at a minimum all points lie on the respective boundaries. At the free endpoints A and Q the gradients have length one; at either intermediate point the gradient can vanish only if the point is between its neighbors. For z this contradicts convexity of $`D_1`$, and for B it contradicts the no-line condition. The gradient at each vertex is therefore a strictly negative multiple of its outward unit normal. This gives normal incidence at A and Q and the specular laws at z and B, with the open legs outside the bodies. Reversing the path completes (1). Conversely a periodic billiard orbit with a prescribed word minimizes the convex sum of lengths over the closed bodies, by the same first order condition. For (1) each vertex of any minimizer must be on its boundary by the argument just used, or its version with the two neighbors on the same body. Strict convexity of the bodies and the midpoint test give uniqueness, both for (4) and for the full cyclic path.

The Hessian of the sum in boundary arclengths at the solution is positive definite: the ambient Hessian is positive semidefinite, and restricting to the boundaries adds the positive diagonal entries given by the product of curvature and the magnitude of the normal gradient. Consequently the vertices and f vary real analytically with u. Differentiability with respect to $`C^3`$ perturbations follows by the implicit function theorem as well.

Let

```math
 v=\frac{z-A}{|z-A|}=n(a),\qquad
 w=\frac{z-B}{|z-B|}=n(b),\qquad
 r=\frac{B-Q}{|B-Q|},\qquad
 n(c)=-\frac{v+w}{|v+w|}.
```

Here $`A=C_1(a)`$, $`z=C_3(c)+u`$, and r is the outward normal at Q. Differentiation of (4) gives

```math
                             \nabla f(u)=v+w.                       \tag{5}
```

The two unit vectors cannot be opposite since z cannot be between A and B. Nor can they be equal: the first encounter of the backwards ray from z with $`D_1`$ would then be both A and B. Normal incidence at this common point would put Q on the same line, impossible. Thus their sum has norm strictly between zero and two. In the plane (5) determines the unordered pair; either ordering is locally analytic and the two branches stay separate. In local angles

```math
                     dc=(da+db)/2,\qquad n(c)\cdot v\ne0,\quad
                                             n(c)\cdot w\ne0.       \tag{6}
```

For the ray in direction v, its line is specified by

```math
                       z\cdot t(a)=h_1'(a).
```

For the ray in direction w we need a second, initially local, line family. For every normal angle y on $`D_1`$, including angles not used in (4), set

```math
 \begin{gathered}
   P=C_1(y),\qquad P=C_2(d)+l\,n(d),\qquad l>0,\\
   r(y)=n(d),\qquad
   w(y)=r(y)-2(r(y)\cdot n(y))n(y)=n(\beta(y)),\\
                   b_*(y)=P\cdot t(\beta(y)).                      \tag{7}
 \end{gathered}
```

The second displayed representation of P uses the nearest point on $`D_2`$. It is unique by convexity and analytic by $`\rho_2+l>0`$. If $`P=B`$, then $`C_2(d)=Q,\ r(y)=r,\ w(y)=w`$ by reflection. The angle d can be lifted to a periodic function of y: the line strictly separating the two convex bodies forces r into a fixed open semicircle. A lift of the other angle satisfies

```math
       \beta=2y+\pi-d,\qquad
       d'=\frac{\rho_1(y)\,n(y)\cdot r(y)}{\rho_2(d)+l}.             \tag{8}
```

At the physical reflection B the dot product is strictly negative, so $`\beta'>2`$ and $`d'<0`$. In particular the line

```math
                    z\cdot t(b)=b_*(y(b)),\qquad \beta(y(b))=b,
```

is a local analytic function of b alone (using compatible lifts).

The map $`u\mapsto(a,b)`$ has nonsingular derivative. Indeed for nearby $`a,b`$ the two lines above have a unique intersection z, analytically depending on $`a,b`$. The formula $`u=z-C_3(c)`$ gives a local left inverse, hence the claim. In particular each of $`a,b,c`$ has nonzero differential with respect to translation.

### 3. The third obstacle, before assigning either ray

Locally hold a fixed and differentiate the intercept of its ray in b. By (6) and $`z=C_3(c)+u`$ we get

```math
        \rho_3(c)=-\frac{2\,t(a)\cdot\partial_b u}{n(c)\cdot v}.
                                                                     \tag{9}
```

The right side uses only the gradient and Hessian of f: differentiate the angles extracted from (5) and invert the Jacobian. It gives the same answer upon exchanging the roles of the rays, since the other intercept also depends only on its own angle. Differentiation in (9) is in the open translation plane. But to evaluate that derivative **at** a point we need only the indicated jet at that point, not values on an open set.

By nonsingularity, on at least one of our two lines the angle c varies with nonzero derivative at zero. Thus matching two-jets there and on the other line give matching $`\rho_3`$ on an arc, hence everywhere by analyticity. Integration of $`C_3'=\rho_3 t`$ gives $`D_3`$ up to translation. With our normalization z is known.

The ray data now consist of two line families given on arcs. In fact for each of a and b one of the lines of translations makes that angle vary with nonzero derivative. The branches can be followed on the two lines starting from either common choice at the origin. Their intercepts are read as $`z\cdot t(a),z\cdot t(b)`$.

### 4. A graph and an immersed circle

Use coordinates $`(e,p)`$ on the cylinder of oriented lines, where e is a unit direction and p is the signed intercept against its counterclockwise quarter-turn. The two relevant analytic curves in the cylinder are

```math
       \mathcal A:a\mapsto (n(a),h_1'(a)),\qquad
       \mathcal B:y\mapsto (n(\beta(y)),b_*(y)).                    \tag{10}
```

The first is a graph defined for all directions. The second is an immersion. Indeed if $`\beta'=0`$ then by (8) the dot product $`n(y)\cdot r(y)`$ is positive and

```math
               b_*'=\rho_1(y)\,n(y)\cdot w(y)\ne0 .
```

The projection of $`\mathcal B`$ to directions has degree two. There is also a y where $`n(y)\cdot r(y)=0`$, because y increases by $`2\pi`$ while d has a periodic lift. At such a y the corresponding line is tangent to $`D_1`$.

These facts have two consequences.

* No open arc of the second curve is part of **any** globally analytic graph over direction. Otherwise an analytic identity in y holds on the whole circle. In particular the tangent line just found would have to contain another point $`P=C_1(y')`$, because every direction has at least two distinct preimages by degree two. More explicitly, starting the lift of $`\beta`$ at that y, its net change is $`4\pi`$, so it attains the intermediate angle increased by $`2\pi`$ in the open interval. This contradicts strict convexity.
* If arcs of the second type coincide for two tables, their complete images coincide. Parametrize both immersions by arclength from a common arc point and choose matching orientations. They give analytic maps of the real line, agreeing near zero, hence agreeing globally. For the metric use the product of the unit circle metric and the real intercept metric. No assumption of global injectivity or monotone projection to direction is required.

It follows that matching line data identify the direct branch without any global ray labelling assumption. Equality of this branch gives equality of $`h_1'`$ on an arc, hence everywhere. The two first obstacles are parallel bodies with supports differing by a constant. A strictly positive constant in either order is impossible. Indeed the image of the second curve for the larger body contains one of its tangent lines, disjoint from the smaller body. But every line in the image for the smaller body passes through that body. The images agree. This gives $`D_1`$ exactly.

For clarity, the physical ray fits inside the analytic curve (7); the rest of that curve is a mathematical continuation, not an assertion about physical trajectories meeting the far side of a scatterer.

### 5. The last obstacle and first variations

For the true reflected branch, B is now visible as the first intersection of the backwards ray from z in direction $`-w`$ with $`D_1`$. The intersection is transverse. Recover r from w by reflecting again at B. The remaining length in (4) gives

```math
       Q=B-l r,\qquad
          l=f(u)-|z-A|-|z-B|,\qquad h_2(d)=Q\cdot r .               \tag{11}
```

Along a line where b varies, the angle d varies as well by (8). This recovers $`h_2`$ on an arc, and analytic continuation finishes the proof for the two lines. An infinite subset accumulating at zero suffices on each line, by the analytic identity theorem.

To see the assertion for (2), a nonzero analytic scalar germ in coordinates $`(s,t)`$ relative to $`e_1,e_2`$ has the form

```math
       t^k(a(s)+O(t)),\qquad a(s)=a_0s^j+O(s^{j+1}),\quad a_0\ne0,
```

by taking the first nonzero coefficient in t. It cannot vanish on the sequence (2). Thus those values determine the whole germ of f. This proves Theorem 1.

For Theorem 2, use a dot for the first variation at a fixed argument. By stationarity in (4), $`\dot f`$ is analytic, being a sum of the normal velocities evaluated at the four analytic angles with multipliers equal to the signed normal gradients. Thus (2) suffices. Suppose $`\dot f=0`$. Differentiating (5) at fixed u gives $`\dot a=\dot b=\dot c=0`$ since the directions are distinct and not opposite. By (9), $`\dot\rho_3=0`$ on an arc and thus everywhere, so we may translate to have $`\dot C_3=0`$. The two ray lines are stationary at each u. As before $`\dot h_1'=0`$; write $`\dot h_1=k`$, a constant.

At fixed reflected direction b, differentiating the intercept gives, on the physical arc in (7),

```math
                    \beta'\dot b_*-b_*'\dot\beta=0 .                \tag{12}
```

Here the dots in the formula are at fixed y. Formula (12) extends around the whole circle, since the variations of (7) are analytic by its nonsingular projection equation. At a tangent line as in §4, $`\beta'=2`$. In (12) the terms from differentiating $`t(\beta)`$ cancel, and $`C_1'\cdot t(\beta)=0`$. Hence

```math
                  0=2\dot C_1(y)\cdot t(\beta)=\pm2k.
```

Now B and r in the actual path have zero variation by transversality, as do l and Q by (11). Thus $`\dot h_2=0`$ on an arc, then on the circle. Common translations plainly give zero variation. This proves Theorem 2.

### 6. Uniform continuation and the two-line estimate

We give the estimates in some detail because the step with a tangent line uses the whole continuation of a ray family, beyond the angles tested in the experiment.

Here are two elementary analytic estimates.

1. For bounded holomorphic functions on a fixed complex neighborhood of a real interval, a bound $`\delta\le1`$ on a real subinterval of fixed positive length gives $`C\delta^\theta`$ on the full interval, for some $`\theta>0`$, also for any fixed finite number of derivatives on the real interval. Everything is uniform given a common bound and the indicated lengths and neighborhood. To verify it, start on a small interval of radius a centered at the origin with a disk of radius $`10a`$ available (translate as needed). Interpolate at the L roots of the Chebyshev polynomial $`T_L(s/a)`$. On the complex disk of radius $`2a`$ the interpolation polynomial has size at most $`C^L\delta`$: each fundamental polynomial is a product of $`L-1`$ linear factors divided by the derivative of the monic node polynomial at the node, of magnitude at least $`L(a/2)^{L-1}`$. The contour remainder on radius $`9a`$ is bounded by $`C(3/8)^L`$, by the Cauchy interpolation formula. Choose L of order a sufficiently small constant times $`\log(1/\delta)`$ and use the trivial bound for larger $`\delta`$. For zero use the identity theorem. Move the center by at most a and repeat finitely many times. Cauchy estimates yield the derivative assertion.
2. On a sufficiently short real interval, data at these L nodes, bounded by $`\delta`$, give a bound $`C(L^C\delta+e^{-cL})`$ on the interval for derivatives up to order two, assuming the same a priori complex bound. Indeed on the interval the fundamental polynomials have size at most L by $`|T_L'|\le L^2`$ on $`[-1,1]`$ and the derivative bound at their roots. For the first two derivatives of the interpolant one may use the polynomial Markov inequality twice, or expand in the Chebyshev basis with coefficients bounded by twice the supremum and use the same derivative estimate twice. The analytic remainder still has exponential decay by the disk estimate above.

Use orthogonal unit directions $`e_1,e_2`$ hereafter. For a small fixed $`a_0>0`$ let $`\delta`$ bound the differences of the responses and their first and second partial derivatives on both segments $`u=s e_i,\ |s|\le a_0`$. We claim

```math
                            d_0\le C\delta^\theta                   \tag{13}
```

for the compact analytic class. We use "power small" for a bound $`C\delta^\theta`$ with constants allowed to change in finitely many successive uses.

We explain the uniformity conventions. The real solution of (4) is continuous in the tables and the translation: use strict uniqueness, compactness and continuity of the bodies. Angles can be lifted in local intervals. All formulas (4)–(9) on a small disk have uniform bounds in fixed complex neighborhoods after choosing finitely many such charts. For (4) this follows from the nonsingular Hessian, the holomorphic support bounds, and a positive minimum leg length. More explicitly, the real equations in boundary normal parameters are analytic, with all derivatives bounded on smaller complex polydisks, using the branch of the square root through each positive length. The real inverse Jacobians are uniformly bounded by compactness. Freezing the inverse at the center gives a contraction for the implicit equations on a uniform smaller polydisk, proving the asserted bounds. The same reasoning applies to (7) over the entire y-circle, using nearest points and $`\rho_2+l>0`$. All the nonvanishing differentials or transverse intersections on the measured arcs have uniform margins upon shrinking $`a_0`$ and localizing near each member of the class. In particular for each of $`a,b,c`$ we can choose one of the two lines separately on which the corresponding derivative is bounded away from zero. At the origin this follows from invertibility and (6), and the bounds persist on a small segment. Only a finite cover of the compact class is needed.

As $`\delta\to0`$ the two normalized tables approach each other in the compact class by Theorem 1 and continuity. Otherwise two distinct limits would have identical measured jets. This observation is used **only** to make the qualitative branch choices: for small $`\delta`$, the two tables have the direct rays paired to each other, and the same for the reflected rays, in (5). It supplies no rate. The two directions are uniformly distinct and uniformly away from being opposite. They and their first derivatives with respect to u then differ by $`O(\delta)`$. Using the inverse Jacobian in (9) gives $`|\rho_3(c)-\widetilde\rho_3(\widetilde c)|\le C\delta`$. The argument error in c is $`O(\delta)`$, and first derivatives of the radii are bounded. Using the line where c varies, and then estimate 1 above, proves that the radii differ by a power small amount globally. This gives the same bound on $`C_3-\widetilde C_3`$, hence on $`z-\widetilde z`$, with its first derivative on the lines.

Along the line where a varies we get a power small difference of $`h_1'`$ on an arc, then globally by estimate 1. Consequently

```math
                   h_1-\widetilde h_1=k+O(\delta^\theta)            \tag{14}
```

in $`C^2`$ for a real constant k.

To control k, first compare the two curves of type $`\mathcal B`$ on an arc, using the line where b varies. The functions of the translation parameter s

```math
                      (w,z\cdot t(b)),\qquad
                      (\widetilde w,\widetilde z\cdot t(\widetilde b))
```

are power close in $`C^1`$, with speeds bounded above and below. Start their arclengths at $`s=0`$, oriented along increasing s. Their arclength coordinates are power close by integration, hence so are their inverse parametrizations on a fixed shorter interval, by the speed bound. This gives a power small difference at common arclength, on that interval.

The full periodic arclength parametrizations in the cylinder, viewed in $`\mathbb R^3`$, have bounded holomorphic extensions in uniform neighborhoods of every fixed bounded real interval. Indeed (7) has such bounds, the real speeds have a positive lower bound by the immersion and compactness, and integrating the analytic square root of the sum of squares of the real coordinate derivatives then inverting locally gives the claim by the same implicit argument. The periods in arclength are bounded above. Thus estimate 1 propagates the arc comparison to an interval long enough to contain a full traversal of both curves; the periods need not agree.

Suppose for example $`k\ge0`$. Take a tangent line to the first $`D_1`$ from its curve $`\mathcal B`$. Within a power small error in both direction and intercept there is a line meeting $`\widetilde D_1`$. The bodies lie in a uniformly bounded region. Hence the support of $`\widetilde D_1`$ against the outward normal at this tangency is at least that of $`D_1`$ minus a power small error. By (14) this bounds k. For negative k reverse the roles. We now have a power bound on all of $`h_1-\widetilde h_1`$ in $`C^2`$.

Finally the backwards intersection defining B is uniformly transverse, so all terms in (11) are power close on a segment where b varies. On this same segment d changes with speed bounded away from zero by (8). The uniform derivative bound on $`\widetilde h_2`$ handles the small argument difference again. Estimate 1 on $`h_2-\widetilde h_2`$ now gives (13).

### 7. Sampling and the obstruction to faster recovery

Shrink the two segments in §6 so estimate 2 holds for f on them and on their small parallel translates. For each dyadic $`L=1,2,4,\ldots`$ with $`12L\le N`$, take, on each segment and its two translates through distances $`\pm d_L`$ in the orthogonal direction, the L Chebyshev nodes in the segment parameter, where

```math
                           d_L=d_*e^{-\beta L}.
```

Choose $`d_*>0`$ so that all positions lie inside the given disk and all uniform complex bounds apply. This uses at most N readings, by the geometric sum. For $`N<12`$ just use the origin.

Let $`\varepsilon`$ be the maximum absolute difference of the readings. Estimate 2 bounds differences of the tangential jets through order two by

```math
                        C(L^C\varepsilon+e^{-c_0 L})
```

on all six segments at level L. Use centered differences transversally on values to get the first and second transverse derivatives and on first tangential derivatives to get the mixed derivative. The a priori third derivative bound gives error $`O(d_L)`$ or better. Taking $`0<\beta<c_0/4`$ gives for the quantity in (13)

```math
                     \delta\le C(e^{-\beta L}+e^{C_1 L}\varepsilon).
```

Use the largest dyadic L no greater than the smaller of $`N/12`$ and $`\log(1/\varepsilon)/(2C_1)`$, omitting the latter restriction for zero error. When there is no such L, enlarge the constant using compactness. This proves (3) by (13); the multiple levels avoid needing to know the error when choosing the positions.

For sharpness start with well separated disks centered at the vertices of an equilateral triangle, normalized as above. Perturb only the support of obstacle 2. For $`N\ge1`$ include all perturbations

```math
              a_N\sum_{j=2}^{N+2} y_j\cos(j a),\qquad
              \sum_{j=2}^{N+2}y_j^2=1,\qquad a_N=\eta e^{-K N}
```

for fixed $`K>0`$ and sufficiently small $`\eta>0`$. These tend uniformly to zero on a closed strip of sufficiently small positive width, and the union with the original table is a compact analytic class. Indeed positive curvature and strict separation, including no eclipse, persist by smallness in $`C^2`$; a support perturbation with $`h+h''>0`$ defines a strictly convex curve by the normal-angle parametrization above. On each parameter sphere any N continuous readings take the same values at two antipodal points by the [Borsuk–Ulam theorem](https://www.math.uchicago.edu/~may/CONCISE/ConciseRevised.pdf#page=149). By trigonometric orthogonality the supremum distance of those two supports is at least $`\sqrt2\,a_N`$.

Finally let $`d_0^*`$ be the normal angle at Q in (4) for the original table at zero. Enlarge the class by the perturbations of the same support

```math
                 a_N\left(\frac{1-\cos(a-d_0^*)}{2}\right)^N.
```

Compactness and admissibility still hold upon reducing the strip and $`\eta`$. On a fixed sufficiently small disk, along the straight interpolation from zero to each perturbation, the normal at Q stays close enough to $`d_0^*`$ that the quantity inside parentheses there is at most $`\lambda<1`$. By stationarity in (4) the derivative with respect to the interpolation parameter is precisely minus the support perturbation at that normal. The full responses therefore differ in supremum by at most $`a_N\lambda^N`$, whereas the normalized support distance is $`a_N`$. This disproves Lipschitz stability. In fact for any prescribed $`0<\alpha\le1`$ we can make $`\alpha(K+\log(1/\lambda))>K`$ by choosing the disk and perturbation scale small enough; no single positive exponent works across all such experiments.
