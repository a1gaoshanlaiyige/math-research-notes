# Three unknown obstacles from a single visit
## Sparse rigidity and sharp precision for a dispersing billiard with a symmetric pair

*Research draft. Proposed proof, not externally peer reviewed or formalized. No priority claim.*

> **导读**　平面上三座凸障碍物，前两座互为镜像，并且各自关于最短连线对称。没有一座的位置、大小或曲率是已知的。只测一类周期轨道的周长：它碰第三座一次，其余时间在前两座之间来回。任取无穷多个标号，哪怕极稀疏，仍足以恢复全部三座，差一个整体刚体运动或反射。
>
> 若可选 N 个标号，每个周长的绝对误差不超过 $`e^{-H}`$，则在有统一解析性和几何余量的类上，能保证恢复的位数与 **N 和 √H 中较小者** 同阶。只需连续一段标号。不要求最短周期轨道的第一个非线性系数非零。
>
> 核心是把一个带误差的指数采样表解到比最终精度高得多。这样，按阶反解曲线时即使每一阶都损失一个指数，仍有足够的精度。这个办法也容许前两座由同一个未知偶函数分别经已知的非线性坐标变换生成。不能因此把两座曲线当成完全独立的未知函数。

### 1. A sparse measurement

Let $`D_1,D_2,D_3`$ be disjoint compact convex bodies in the plane, with nonempty interiors and real analytic boundaries of positive curvature. No line meets all three. The exterior billiard reflects specularly, and $`L(w)`$ denotes the perimeter marked by the cyclic word w on the obstacle labels, with consecutive labels distinct also at the join. Repetitions are measured with their full length. Our data are

```math
                    l_m=L(3(12)^{m-1}1),\qquad m=1,2,\ldots .          \tag{1}
```

Thus there is one visit to the third obstacle **per measurement**, not one visit in total. All tables are static.

Normalize by putting the closest points of the labelled pair $`1,2`$ at $`(-d/2,0),(d/2,0)`$, respectively, with $`D_3`$ above the horizontal axis. The closest points are unique by strict convexity; the whole third body is strictly on one side by the line condition. Distance between normalized tables means the maximum of the three Hausdorff distances.

The **symmetric pair** assumption means that $`D_1,D_2`$ are images of each other by reflection in the vertical axis and each is invariant by reflection in the horizontal axis. No symmetry is imposed on $`D_3`$.

**Theorem 1.** Among such tables, the measurements (1) on any infinite set of indices determine the normalized table. In fact it suffices that

```math
               |l_m-\widetilde l_m|=O_B(e^{-Bm})
                       \quad\text{for every }B>0                      \tag{2}
```

along that set. The same conclusion of zero difference holds for first variations: a variation in the normalized class with the first variations of (1) satisfying (2) against zero is zero. Here the variations can be taken along paths differentiable in a common analytic strip for the support functions.

**Theorem 2.** Let $`\mathcal K`$ be a compact class of normalized tables as above. More precisely we require compactness in Hausdorff distance, support functions holomorphic and uniformly bounded on a fixed strip about the real normal-angle circle, and a common positive lower bound for the radii of curvature. The class consists entirely of admissible tables, including its limits. Put

```math
 \mathcal E(N,H)=\inf_{\#\mathcal J\le N}
     \sup\{\operatorname{dist}(D,\widetilde D):
        D,\widetilde D\in\mathcal K,\ 
        |l_m-\widetilde l_m|\le e^{-H}\ (m\in\mathcal J)\}.
```

Here D denotes a table, $`\mathcal J\subset\mathbb N`$, and $`H=\infty`$ or $`N=\infty`$ is allowed. With $`T=\min(N,\sqrt H)`$ sufficiently large and finite,

```math
                        e^{-C T}\le\mathcal E(N,H)\le e^{-c T}.         \tag{3}
```

For the **lower** bound suppose the class contains a table with the pair fixed and all sufficiently small real support perturbations of its third body in some fixed analytic strip. The constants may depend on the class. The upper bound uses consecutive indices $`m=O(T)`$. The lower bound holds even allowing every cyclic word with at most one occurrence of 3, and for deterministic adaptive measurements with absolute noise bounded by $`e^{-H}/2`$. For this last formulation use worst reconstruction error; it is comparable with diameter by giving two tables the same answers or choosing any compatible table.

No coefficient of positive degree in the exponent of the two-step hyperbolic normal form is assumed nonzero.

Here is a wider class in both theorems. Write the facing boundary arcs as graphs

```math
          x=-d/2-f_1(y),\qquad x=d/2+f_2(y),\qquad
       f_i(0)=f_i'(0)=0,\quad f_i''(0)>0 .                             \tag{4}
```

In the symmetric case $`f_1=f_2=f`$ is an unknown even germ. In place of that case fix **two known** real analytic local changes of coordinates

```math
 \begin{gathered}
 (y,z)\longmapsto (Y_i(y,z),Z_i(y,z)),\quad (0,0)\longmapsto(0,0),\\
  (Y_i)_y(0,0)=a_i\ne0,\qquad
  (Z_i)_y(0,0)=0,\qquad (Z_i)_z(0,0)=b_i>0.                           \tag{5}
 \end{gathered}
```

Require the graph of each $`f_i`$ to be the image under (5) of the graph of a **common unknown even** real analytic germ f, with $`f(0)=0`$. These are conditions only on the arcs in the normalized placement. They include unequal known scale factors, and permit neither graph itself to be even. They do not include two arbitrary independent graphs.

**Theorem 3.** Theorems 1 and 2 hold under (4)–(5) in place of the symmetric pair assumption.

**Context.** The symmetric pair is the geometric condition of [De Simoi, Kaloshin and Leguil, Definition 1.3](https://arxiv.org/pdf/1905.00890v4#page=7). Their Main Theorem and Remark 1.5 use the full marked length spectrum and an open dense nondegeneracy condition. Their §6.2 uses the idea of recovering the symmetric jets from the normal form, related to the work of Colin de Verdière. See also [Osterman, author version, pp. 3–4](https://arxiv.org/pdf/2208.12244#page=3), on a two-index array of marks and in Theorem B the case of a known pair up to isometry. We use a **single** sequence and do not infer geometry from bare conjugacy. There are two separate issues: getting all orders of the periodic invariant from this sequence even when nonlinear coefficients vanish, and getting usable finite-precision estimates after both the local inversion and analytic continuation.

We use the following companion arguments:
* [A, *Analytic conjugacy near the whole trapped set of an open billiard*](analytic-conjugacy-near-the-whole-trapped-set-of-an-open-billiard.md), §§2–3, for coding and the base normal form;
* [V, *One visit or two*](one-visit-or-two-the-precision-of-a-static-billiard-measurement.md), Theorem 1 and §§2, 6, for fixed-pair uniqueness, placement and lower bounds;
* [R, *One ray of lengths at a billiard homoclinic orbit*](one-ray-of-lengths-at-a-billiard-homoclinic-orbit.md), §2, for the length representation;
* [E, *Exact coincidences at the logarithmic offset of an open billiard*](exact-coincidences-at-the-logarithmic-offset-of-an-open-billiard.md), §3, for the analytic chart construction. We use neither a jet submersion nor a genericity assertion from that paper.

### 2. Two scalar functions

All uses of compactness below can be in a smaller fixed strip. Indeed bounded holomorphic support functions converging on the real circle converge on every strictly smaller strip by normal families. The support parametrization $`h n+h' n'`$, $`n(\theta)=(\cos\theta,\sin\theta)`$, has nonzero derivative by the curvature bound, so the facing graphs are holomorphic and bounded on fixed smaller disks. So is f by the inverse of (5). The gap d has a strictly positive minimum, and the line exclusion and contact transversality have uniform margins.

Use canonical collision coordinates consisting of a position parameter and its momentum, the scalar product of the outgoing velocity with the positional derivative. Incoming velocity has the same momentum. On obstacle 1 near its closest point the two-step return has a symplectic chart in which the return and reversal are

```math
       N(X,Y)=(X e^{-\phi(I)},Y e^{\phi(I)}),\qquad
       I=XY,\qquad (X,Y)\longmapsto(Y,X).
```

Here $`\phi(0)=\lambda>0,\ \mu=e^{-\lambda}`$. The ordered chart commuting with reversal is determined up to simultaneous sign. In particular the exponent is intrinsic: comparing two charts in increasing degree leaves only terms $`Xc(I),Yd_0(I)`$ by the distinct linear weights, and area preservation makes $`c d_0=1`$. Reversal then makes the scaling a sign. The same weight argument before imposing reversal gives invariance of the product between charts on the two phases related by a single flight.

Use one large odd integer $`b_0`$ to cut the homoclinic itinerary with 3 at time zero and identical alternating strings starting at 1 in both directions, at times $`-b_0,b_0`$. The two cuts are on 1. Take the sign to have positive a for the cut points $`(0,a),(a,0)`$. The finite excursion map from one cut to the other has graph

```math
 (I/Y,Y)\longmapsto (X',J/X'),\qquad dS=\log Y\,dI+\log X'\,dJ,
                    \quad S(0,0)=0,\quad S(I,J)=S(J,I).             \tag{6}
```

The independence of I and J here is the transversality of the incoming unstable and outgoing stable directions, and the symmetry is reversal. These are the cuts of [R, §2]. The exact correction to the primitive in the chart is written $`p\,ds=Y\,dX+dB`$, with $`B(0)=0`$. The length of the finite excursion minus the terminal-minus-initial difference of B is

```math
                         C+I\log Y+J\log X'-I-S(I,J).
```

The corresponding corrected length of one return is
$`2d-I\phi(I)+\int_0^I\phi(v)\,dv`$.

Define two scalar germs

```math
             G(x)=2d+\int_0^x\phi(v)\,dv,\qquad
             U(x)=C-S(x,x),\qquad A=e^{-U'(0)}=a^2 .
```

For $`k=m-b_0`$ large we have exactly

```math
 \begin{split}
       l_m&=kG(x)+U(x)+x(\log x-1),\\
       x&=\exp(-k G'(x)-U'(x)),\qquad
          x=A\mu^k(1+O(k\mu^k)).                                    \tag{7}
 \end{split}
```

Indeed, in (6) set both products equal to x. Then $`Y=X'=\exp(-U'(x)/2)`$, and closing with k returns gives the second line. The corrections telescope and the logarithms combine by the closing equation. The small solution is the physical branch by coding, equivalently by halving the equal-wait case of [R, (7)–(9)].

The germs are bounded on fixed disks, $`A,\lambda`$ are bounded above and away from zero, and one cut and all estimates can be taken uniform on the compact class. Here are details about uniformity. The base chart is analytic in the local graphs on smaller fixed disks by the coefficient-sum construction [E, (13)] and its area correction. The same argument works with graphs in place of radial parameters: flight is given by the chord generating function with nonzero mixed derivative, analytic by implicit solution, followed by linear normalization. The chart equation uses just that local analytic map. Finite excursion and cut graphs then persist analytically near each table by transversality, and the continuations are the specified orbits by coding. A sufficiently remote common cut is possible by compactness and contraction on the axes: once in a smaller return box one can lengthen both ends by any common even number. Finitely many neighborhoods suffice. Signs can be fixed continuously on each. In particular on nearby pairs of tables, chart and primitive on a smaller box depend locally Lipschitz continuously on the **base** graphs and gap, regardless of changes to the third body, when the same chart sign is used. The box may be chosen to contain the two cuts with room to spare.

Equations (7) also apply algebraically to a linear interpolation of the **functions** $`G,U`$ between two tables. For the small solution, divide x by $`A\mu^k`$ and solve by the implicit function theorem in $`\mu^k,k\mu^k`$ near zero; the Jacobian at the unit solution is one. Uniformity follows from the same bounds on the interpolated functions. Thus with tildes minus originals denoted by $`\Delta`$, and interpolation parameter $`\sigma`$,

```math
 \begin{split}
 l_m&=kG(0)+U(0)-A\mu^k+O(k\mu^{2k}),\\
 \Delta l_m&=\int_0^1 \{k\Delta G(x_\sigma)+\Delta U(x_\sigma)\}\,d\sigma .
                                                                         \tag{8}
 \end{split}
```

The second formula is stationarity, with no derivative of $`x_\sigma`$. No intermediate table is required.

For (2), division by k gives $`G(0)`$, then subtraction gives $`U(0)`$. The k-th root of the absolute residual gives $`\mu`$, then the leading coefficient gives A. For a first remaining difference in degree h, the second formula has leading behavior

```math
             (A\mu^k)^h\big(k\Delta G_h+\Delta U_h+o(1)\big),
```

where subscripts denote Taylor coefficients. This contradicts (2). Thus both scalar germs agree. For first variations use the differential form of (8) directly: if either differential germ were nonzero, the same first-difference argument, now including degrees zero and one, would apply.

### 3. Finite readings at a receding block

We give the quantitative part of (8) separately. Given two systems with the uniform bounds just stated, fix a large integer q, set $`K=\lceil Mq\rceil`$ for sufficiently large fixed M, and use

```math
                      k=K+i,\qquad 0\le i\le 2q+1 .
```

There are constants $`C_0,c_0>0`$ such that

```math
 \max_i|\Delta l_{b_0+K+i}|\le e^{-C_0 q^2}
   \quad\Longrightarrow\quad
   |\Delta G_h|+|\Delta U_h|\le e^{-c_0 q^2}
             \quad(0\le h\le q/2).                                    \tag{9}
```

In particular the precision of the low coefficients here is exponential in the **square** of the block size.

For brevity write $`H_0=C_0 q^2`$, $`\lambda_-\le\lambda\le\lambda_+`$ with $`\lambda_->0`$, and use C for constants not depending on M (for all large q after M is fixed). Take the second differences starting at $`K,K+1`$. By (8) each is

```math
               -A(1-\mu)^2\mu^k(1+O(k\mu^k)).
```

Taking their ratio and then the size of the first gives

```math
 |\Delta\lambda|+|\Delta\log A|
         \le C K^2(e^{-\lambda_-K}+e^{\lambda_+ K-H_0}).
```

Thus throughout the interpolation, uniformly for the chosen k and $`0\le h\le q`$,

```math
     \int_0^1 x_\sigma^h\,d\sigma
                  =(A\mu^K)^h z_h^i(1+\epsilon_{ih}),\qquad
     z_h=\mu^h,\qquad |\epsilon_{ih}|\le e^{-cK},                       \tag{10}
```

using A and $`\mu`$ of the first table and e.g. $`c=\lambda_-/2`$. The perturbation is zero at $`h=0`$.

Truncate the integral in (8) at order q. Put $`s_h=2(q-h)`$. The columns of the resulting matrix, two per h, are

```math
                z_h^i(1+\epsilon_{ih})\,(1,\ i-s_h) ,                  \tag{11}
```

acting on the two unknowns

```math
        (A\mu^K)^h\big(\Delta U_h+(K+s_h)\Delta G_h,\ \Delta G_h\big).
```

In row i the right hand side is bounded by

```math
                   e^{-H_0}+C^q\mu^{(K+i)(q+1)}                      \tag{12}
```

by Cauchy estimates and (7),(10), absorbing the linear k in $`C^q`$. Importantly, the change to $`i-s_h`$ centers **both** columns at their preferred rows; the relative error multiplier is common to the pair.

Set $`D=\prod_{h=0}^q z_h^{2s_h+1}`$. At zero perturbation the absolute determinant is

```math
          \prod_h z_h\prod_{h<j}(z_h-z_j)^4
             =D\prod_{h<j}(1-\mu^{j-h})^4\ge D e^{-Cq}.               \tag{13}
```

Indeed, coalesce two columns of the ordinary Vandermonde at each node, using the logarithmic derivative there, then subtract the indicated multiple of the first column. The last estimate uses the positive product for all positive powers of $`e^{-\lambda_-}`$.

We need relative control of this tiny determinant. In a permutation term assign node $`h_i`$ to row i. Each h occurs twice, so the fixed sum of $`s_{h_i}^2`$ gives

```math
       \frac{\prod_i z_{h_i}^i}{D}
           =\exp\left(\frac{\lambda}{4}
                    \left(q+1-\sum_i(i-s_{h_i})^2\right)\right).       \tag{14}
```

Indeed the ordered assignment puts the two copies at $`s_h,s_h+1`$. Include an upper factor $`1+|i-s_{h_i}|`$ for either choice of column. The sum of these product bounds over permutations is at most $`D e^{Cq}`$, since in each row even the unrestricted sum of the Gaussian times the linear factor over all columns is bounded. The perturbation of the determinant in (11) is therefore at most $`D e^{Cq-cK}`$, allowing for the number of factors in the difference. The same product estimate bounds an absolute cofactor omitting row i and a column at h by $`D e^{Cq}z_h^{-i}`$: put back the missing entry with artificial value $`z_h^i`$, covered by the same bound. This also works if the actual entry vanishes.

Choose M large enough. By (13) the absolute inverse-matrix entries for either unknown at h, applied to row i, are at most $`e^{Cq} z_h^{-i}`$. This last factor poses no difficulty for the second term of (12). Undoing the scaling of the two unknowns gives

```math
 |\Delta G_h|+|\Delta U_h|
     \le e^{Cq}\left(e^{-H_0}\mu^{-(K+2q+1)h}
                               +\mu^{K(q+1-h)}\right).                \tag{15}
```

Taking $`C_0`$ sufficiently large after M proves (9). With a further fixed reduction of radius, (9) also yields an $`O(e^{-cq})`$ bound for the differences of the functions and their first derivatives, by summing the coefficients and using a geometric bound for the tail.

### 4. A variation at the shortest orbit

Here we show how the scalar periodic invariant G sees the two boundaries. The argument is local and requires neither the third obstacle nor a global completion of the arcs. Use the graphs (4), initially independent. Take any variation of d and the two graphs preserving their horizontal-site conditions $`f_i(0)=f_i'(0)=0`$. Write

```math
       \langle F\rangle(I)=\sum_{j\ge0}[X^jY^j]F\, I^j.
```

This operation is invariant under N and any scaling $`(Xc(I),Y/c(I))`$. We may calculate at either phase of the two-cycle using its own chart intertwining reversal with swap: the one-flight transition intertwines the two returns, so it gives just such a scaling after the charts.

Use y for position in both phases. Let $`y_i(X,Y)`$ be its expression in the chart at phase i, and $`w_i`$ the positive reflection cosine, that is, the positive normal projection of the outgoing unit velocity. Put

```math
          W_i=\frac{w_i}{\sqrt{1+f_i'(y_i)^2}} .
```

Then $`W_i(0,0)=1`$, and

```math
       \dot G(I)=2\sum_{i=1}^2
         \left\langle W_i\left(\frac{\dot d}2+\dot f_i(y_i)\right)
         \right\rangle(I).                                           \tag{16}
```

The variation is at fixed canonical product, not at fixed physical impact.

To check (16), use the chart at phase 1 to describe the two flights, with initial coordinate $`z=(X,Y)`$ fixed and final coordinate $`Nz`$. At a collision, the explicit boundary velocity at a fixed physical parameter has normal component

```math
             -(\dot d/2+\dot f_i(y))/\sqrt{1+f_i'(y)^2}.
```

Its full two-leg length contribution is minus twice this times the cosine: the length gradient is incoming minus outgoing velocity. At the intermediate vertex the parameter changes cancel by reflection. At the two endpoints the normal terms count once each; the tangential terms from explicit boundary velocity are a terminal-minus-initial difference, since the tangential velocity is unchanged upon reflection. The variations of the position parameter at fixed chart coordinates also give a terminal-minus-initial difference, with coefficient the momentum. All these differences disappear on taking the indicated average.

There is one extra motion of the terminal point from $`\dot N`$. In the primitive $`p\,dy=Y\,dX+dB`$ it gives

```math
                   -I\dot\phi(I)+dB(Nz)\dot N(z).
```

Both terms cancel exactly on differentiating the actual two-flight length

```math
                   G(I)-I\phi(I)+B(Nz)-B(z).
```

The explicit derivatives of B are again an endpoint difference. Averaging the two endpoint normal terms makes them equal, and the intermediate contribution can be averaged in its own chart. This proves (16); in particular $`\dot G(0)=2\dot d`$. All identities of averages can equally be taken in power series at zero.

In the reversal-compatible chart,

```math
                        y_i(X,Y)=v_i(X+Y)+O(|(X,Y)|^2),
                            \qquad v_i\ne0 .                          \tag{17}
```

Indeed reversal fixes position, and the positional differential is nonzero. These coefficients and their reciprocals are uniformly bounded on compact families of local graphs with positive curvatures and gaps, by the chart construction in §2. We make no assertion of evenness in the chart variables.

### 5. Triangular inversion, including distorted pairs

For two candidate tables interpolate d and the common even profile f **linearly**, applying (5) at each intermediate value. We need only the local arcs. Their second derivatives at zero stay strictly positive, since

```math
 f_i''(0)=\frac{(Z_i)_{yy}(0,0)+b_i f''(0)}{a_i^2}.
```

Along all such interpolations, there are fixed local analytic bounds and positive lower bounds for the gap and these curvatures. Indeed the profiles at the ends range in a compact family on a smaller disk, also after interpolation, and the change of graph parameter always has the same nonzero derivative at zero. Thus the local returns and charts use fixed smaller boxes. The integrals below need no continuity in a choice of simultaneous chart sign.

Write $`u=\Delta f`$ and $`\delta=\Delta d`$. At any intermediate profile, put $`g_i(y)=Y_i(y,f(y))`$ using f now for that profile. At fixed physical position parameter t the variation of the image graph is

```math
   \dot f_i(t)=B_i(t)u(g_i^{-1}(t)),\qquad
   B_i(t)=\big((Z_i)_z-f_i'(t)(Y_i)_z\big)
                     (g_i^{-1}(t),f(g_i^{-1}(t))) .                  \tag{18}
```

This follows by differentiating the graph equation including its argument. In particular $`B_i(0)=b_i`$.

In (16) for the monomial $`u(y)=y^{2j}`$, $`j\ge1`$, and $`\delta=0`$, no coefficient below degree j appears. The coefficient of degree j is

```math
                   2\binom{2j}{j}\sum_{i=1}^2 b_i(v_i/a_i)^{2j}.      \tag{19}
```

All terms have the **same sign**, without any relation between the two $`v_i`$. More generally the coefficient of degree h, for $`1\le j\le h`$, is bounded in absolute value by $`C^{h+1}`$. On a fixed chart bidisk the composed functions of (16),(18) other than this power are bounded, the power costs at most $`C^{2j}`$, and Cauchy's formula takes the coefficient of $`X^hY^h`$. The same bound holds for unit $`\delta`$ with $`u=0`$.

Integrating along the interpolation gives an exact triangular system

```math
 \begin{split}
       \Delta G_0&=2\delta,\\
       \Delta G_h&=c_{h0}\delta+\sum_{1\le j\le h} c_{hj}u_{2j},
                         \qquad h\ge1,\\
       |c_{hj}|&\le C^{h+1},\qquad c_{hh}\ge C^{-h-1}.                \tag{20}
 \end{split}
```

Here $`u_{2j}`$ is the coefficient of $`y^{2j}`$. The same bounds hold for a differential at a single table. In particular equality of G already gives the same gap and profile, hence equality of the two normalized bodies by analyticity. This last step can be made in support functions: a facing graph determines the support on an interval by the Gauss map, and the circle is connected.

Quantitatively, solving (20) through degree r costs at most $`e^{C_1(r+1)^2}`$ in maximum norm. At step h one multiplies the maximum of the input size and previous answers by at most $`1+(h+1)C^{2h+2}`$. Use (9) through $`r=\lfloor\delta_0 q\rfloor`$ with $`\delta_0>0`$ small enough. We retain $`e^{-c q^2}`$ accuracy on the gap and on the first r even coefficients. On a fixed smaller disk this gives

```math
                 |\Delta d|+\|\Delta f\|\le C e^{-c q}               \tag{21}
```

by the geometric bound for the omitted powers. Thus there was no need to assume that the formal triangular inverse preserves an analytic radius.

The same bound on smaller disks holds for both physical graphs by (5) and analytic inverse function estimates. It holds also for their support functions on small disks around the facing normals. Indeed the normal angle has derivative bounded away from zero there on the real arc, by positive curvature at the sites; inverse branches on a common smaller complex disk and the projections on normal directions depend locally Lipschitz continuously on the graphs, with the required derivatives supplied by Cauchy estimates. These statements hold uniformly for sufficiently close graphs by compactness. Finally such a bound propagates around the circle on a smaller strip with possibly smaller positive c. For example, use a finite chain of disks of radii $`r_1,2r_1,4r_1`$, applying three circles with a common outer bound and moving centers by at most $`r_1`$. This proves the required accuracy for the first two bodies.

### 6. Reading off a curve on the third body

For Theorem 1 we can now apply [V, Theorem 1] with the identical pair in place and both third bodies on the same side. The first variations use its differential assertion: (20) first makes the variations of the pair vanish, and stationary length variations depend only on the first variations of the obstacles. This proves uniqueness, including (5).

For Theorem 2 it is important **not** simply to replace the pair by its approximation (21) in the noisy input readings and then run a second noisy inverse problem. That would reduce the power of the precision. Instead we use the already recovered function U.

For the two tables satisfying (9), the entire tables are uniformly close as q grows, without yet asserting a rate for body 3. Otherwise take convergent subsequences. By continuity of (6) with the common cut, the limiting scalar germs coincide by (9), so the limiting pair agrees by (20). The limits have equal lengths (1) for every sufficiently large m by (7), forcing equality also of the third bodies by [V]. This proves the claim. Thus local comparisons can always use the same continuously signed charts: the sign making a positive is locally constant relative to a continuous frame, since the cut point never vanishes. All comparisons can be made on finitely many slightly reduced neighborhoods.

For real x near zero, set

```math
       Y(x)=e^{-U'(x)/2},\quad
       z_-(x)=(x/Y(x),Y(x)),\qquad z_+(x)=(Y(x),x/Y(x)).
```

These are exactly the two states in (6) for equal products, whether or not any integer wait closes the orbit. The physical length of the excursion between them is

```math
               U(x)-x U'(x)-x+B(z_+(x))-B(z_-(x)).                   \tag{22}
```

The excursion is symmetric in time: its reversal has the same initial state since the terminal state is the swap of the initial state. Thus the middle impact on 3 is perpendicular.

Here is a geometric reconstruction using only those quantities. From $`z_-(x)`$ in the chart on body 1 follow the known alternating reflections to the last vertex before 3. There are $`b_0-1`$ known flights. Denote the point then reached by P, the outgoing unit direction by v and the sum of these flight lengths by b. Let L denote (22). The point and outward normal on body 3 are precisely

```math
                   P+(L/2-b)v,\qquad -v .                            \tag{23}
```

This uses the **ordinary** length, not the corrected action. The known flights are a fixed finite number, with all impacts transversal, and the chart and B require just the base pair. Equations (9),(15),(21) therefore give differences at most $`Ce^{-cq}`$ in both entries of (23) on a common small real interval. In detail U and its derivative have that accuracy by §3, and the base graphs, chart and correction by §§2, 5. Solving for the next intersection and reflecting is analytic with uniform bounds near the actual legs; the fixed number of compositions changes only the constants.

The normal angle in (23) has nonzero derivative at zero. Otherwise positive curvature would give zero derivative also of the impact point. Since the incidence is normal, the entire middle collision state would have zero derivative. Invertibility of the finite flight and reflection maps would give $`z_-'(0)=0`$, whereas the first component has derivative $`1/Y(0)`$. By compactness, on a sufficiently small interval the derivative has absolute value bounded below and the normal angles cover an arc of uniformly positive length. Taking scalar products in (23) thus gives the same accuracy for the two support functions on a real arc: a change of angle at the matched parameter costs only a bounded multiple of the angle error.

To propagate from an arc rather than a disk, choose a half-disk in the strip with diameter on the arc. On a disk strictly inside it the harmonic measure of the diameter is bounded below by a fixed positive constant. The maximum principle for the logarithm of the modulus, with the common outer bound, gives $`C e^{-c' q}`$ on that disk. The disk chain of §5 then gives the asserted accuracy on the whole real circle, since a uniform reduction of the radii also allows the centers to return to the real axis. This finishes the geometric estimate.

### 7. Precision, additional obstacles and scope

Choose q a sufficiently small fixed fraction of $`T=\min(N,\sqrt H)`$, rounded down, so $`2q+2\le N`$ and $`C_0 q^2\le H`$. Then §§3, 5, 6 prove the upper bound of (3). In particular no separately supplied gap, two-cycle length or multiplier is needed. The block is chosen in advance. The case of infinitely many exact measurements is covered already by Theorem 1.

For the lower bound hold the first two bodies fixed at a table from the hypothesis. This preserves (5) and both symmetries when present. Use [V, §6] with $`s=1`$. For clarity, in the finite measurement obstruction the support of 3 is increased by a small nonnegative analytic product with a double zero at each original visit normal, costing at most N factors. For the precision obstruction one uses $`O(\sqrt H)`$ factors simultaneously for all words with at most one visit: include all short words and use multiplicity $`O(\sqrt H)`$ at the finitely many limiting normals for long alternating gaps. Coding gives exponential approach in the gap, and evaluation at the original normals bounds the change of the minimized length from the other side by convexity. The logarithmic means of the factors give separation at least $`e^{-C N}`$ and $`e^{-C\sqrt H}`$, respectively. The exact adaptive and absolute-error versions follow as in [V]. The lower bound also works for distance modulo isometries: the mean support of body 3 is invariant under translations and orthogonal maps, and its change has the same lower bound by the logarithmic mean argument. This proves (3) and Theorem 3.

**More labels.** In the symmetric-pair case take finitely many obstacles $`D_1,\ldots,D_p`$, $`p\ge3`$, with the same pair assumption, the same regularity and no line meeting three. Use one infinite set as in Theorem 1 for each of $`3,\ldots,p`$, replacing 3 in (1) by that label. Also use $`L(3i)`$ for $`4\le i\le p`$, or the distances of these pairs. These data determine the normalized table, now with 3 fixing the upper side. Indeed deleting other obstacles leaves the selected trajectories unchanged by the line condition. Each further body is determined on putting it above the axis, since reflection in that axis preserves the first two bodies. To tell which side is actual, for every pair of points with heights $`y,y'>0`$, reflecting the second increases the squared distance by $`4yy'`$. This comparison is uniform on the two compact bodies, so also detects the side by the distance between them. Here $`L(3i)`$ is twice that distance.

The same argument gives the **upper** rate in (3) on compact classes for fixed p, with these extra distances also measured at the given precision. The side comparison has a common strict margin and one splits the available block budget among the finitely many labels. In particular the full marked length spectrum suffices throughout the analytic symmetric-pair class, not just on its open dense nondegenerate subset.

This last implication uses the symmetry of the distinguished pair to handle the independent reflections. For a general three-body table (5) is still a strong relation between the two facing arcs. Without a relation of this kind the two unknown curves need not contribute in the same direction to (16). The argument does not establish geometric rigidity for arbitrary independent scatterers, nor does it give the consecutive-block rate on arbitrarily sparse preassigned sets.
