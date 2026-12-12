# Overlapping patterns in simple triangulations
## Gaussian law, a finite test for the lattice, and a unit step for chordless discs

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 在随机三角剖分里数一个小图案，最麻烦的情况是两次出现会共用一些三角形。本文不要求它们彼此分离，甚至可以数有洞的图案，或同时计入周围的局部构型。任意固定闭曲面上，得到同一套联合高斯极限与格点概率公式。哪些方向的波动真的有平方根那么大？哪些看起来不同的余数其实不可能？把一条边翻过去，或把一个面分成三个面，考察有限种邻域里的计数改变量，就能决定。外边界是简单多边形、内部有顶点而且没有弦的单个图案，步长恰为一。

## 1. Local scores

Fix a closed connected surface $`S`$. Use uniform flag-rooted simplicial triangulations with $`2m`$ faces. A flag selects a face, one of its edges and an endpoint. Our observations do not require a choice of orientation. On orientable surfaces we also allow the **oriented convention**: give the triangulation a uniform orientation and let the observation read it. Equivalently use the vertex-labelled law with an independent choice of orientation, forgetting labels. As usual, weights on unrooted unlabelled objects are inverse automorphism weights; choosing flags or labellings and then forgetting them gives this law. A flag has trivial stabilizer.

A radius $`R`$ window at a flag records the closed triangles within distance $`R`$ of its face across edges, with all their mutual incidences, including identities of vertices, and the initial flag. It may include the induced cyclic orders at the vertices, restricted to the displayed incidences and interpreted in the surface. On an unoriented surface these can be recorded by the embedding of a small regular neighbourhood, without a global choice of side. It does **not** ask if two vertices are adjacent by an unseen edge. For fixed $`R`$ there are only finitely many windows. Let

```math
                X=\sum_{\text{flags }d}\omega(W_R(d)),             \tag{1}
```

where the table has values in $`\mathbb Q^b`$. We can scale to integer weights, or retain the rational units (including division by symmetry orders). Work in a fixed rational grid containing the weights.

Examples include:
* numbers of occurrences of any finite list of prescribed triangulated discs, with arbitrary interior chords and arbitrary mutual and self-overlaps;
* counts of fixed patches with several apertures, connected across edges; one can ask for particular incidences on the other side of the rim;
* finite lists of vertex degree counts, or joint counts of neighbouring small stars.

Indeed, from a single fixed flag of a patch connected across edges one can propagate a proposed embedding uniquely. Check each face and all the required incidences, counting once per permitted embedding and dividing by the symmetry order for images. No bound on the degrees of the enclosing triangulation is assumed. The patch may overlap other copies in any way. For a prescribed planar disc on the sphere one sometimes requires that the root face of the ambient map lie outside the occurrence. This changes only $`O(1)`$ counts, since an occurrence covering that face lies in a bounded dual neighbourhood of it. In the oriented convention one can use the orientation with the root face on the left of a directed root edge; the equivalent uniform law on oriented edge roots follows by counting flags.

Compare [Drmota–Hainzl, Definitions 3–4](https://drops.dagstuhl.de/storage/00lipics/lipics-vol381-aofa2026/LIPIcs.AofA.2026.17/LIPIcs.AofA.2026.17.pdf#page=9) and [their Theorem 7 and §4](https://drops.dagstuhl.de/storage/00lipics/lipics-vol381-aofa2026/LIPIcs.AofA.2026.17/LIPIcs.AofA.2026.17.pdf#page=13). For the simple-boundary disc patterns this removes the non-self-intersection condition in the counting problem. We do not assert the analogous perturbation theorem for general functional equations. Nor do we put unbounded searches around a cut vertex into (1).

**Theorem 1.** There are a vector $`\mu`$, a positive semidefinite matrix $`\Sigma`$, a vector $`a`$ and a lattice $`\Lambda`$, all rational, computable by finite rational operations and independent of $`S`$, with the following properties. Write $`L=\operatorname{span}_{\mathbb R}\Lambda`$, $`r=\dim L`$.

```math
 \begin{gathered}
 Z=(X-m\mu)/\sqrt m\ \Longrightarrow\ N(0,\Sigma),\qquad
 \mathbb E X=m\mu+o(\sqrt m),\\
 \operatorname{im}\Sigma=L,\qquad \mu-a\in L,\qquad
 \Pr(X\notin ma+\Lambda)=O_S(m^{-1/4}).                         \tag{2}
 \end{gathered}
```

Here $`\Sigma`$ is the covariance of the limiting Gaussian. In lattice coordinates take a basis matrix $`B_0`$ of $`\Lambda`$ and any left inverse $`D_0`$; put $`u=D_0(\mu-a)`$, $`V=D_0\Sigma D_0^{\mathsf T}`$. Let $`g_m(y)`$ be zero off $`ma+\Lambda`$, and there set

```math
         g_m(ma+B_0 l)=\phi_V((l-mu)/\sqrt m),\qquad l\in\mathbb Z^r.
```

With $`\phi_V`$ the centred Gaussian density, including value one in rank zero,

```math
      \sup_y |m^{r/2}\Pr(X=y)-g_m(y)|\longrightarrow0.             \tag{3}
```

In particular all points of this lattice at bounded rescaled distance from the mean eventually occur, and if one component has zero Gaussian variance it is exactly linear in $`m`$ with probability $`1-O_S(m^{-1/4})`$.

**Theorem 2.** In total variation the joint law of $`X`$ and the high degree and marked codegree processes in [Gaussian degree vectors, Theorem 2](gaussian-degree-vectors.md) is approximated, with error $`o(1)`$, by their independent Poisson model there times the law

```math
             ma+B_0\,\operatorname{round}(mu+\sqrt m\,N(0,V)).
```

Round each coordinate separately. In particular the statement covers all levels simultaneously in the three logarithmic ranges of that theorem, and retains the full ordered sector lists and adjacent gap positions.

**Corollary 3.** For the count of images of a fixed triangulated disc with simple boundary, at least one interior vertex and no interior edge joining two boundary vertices, $`\mu>0,\Sigma>0,\Lambda=\mathbb Z`$. This holds counting unoriented copies, or a given oriented disc on an oriented surface. It still holds if, on the sphere, one excludes the occurrences covering the root face.

The proof uses the local comparisons in [Gaussian degree vectors](gaussian-degree-vectors.md), denoted by [G], and its inputs [Extreme degrees](degree-extremes-on-surfaces.md) and [Common-neighbour extremes](common-neighbour-extremes.md), denoted by [D] and [C]. We specify the modifications for general scores. There are three points in this extension: carry one scalar size error through the peeling equation, count arbitrary apertures to first order without marking several overlapping copies, and turn the group of possible local changes into an actual limiting support lattice. The last step needs a short-cycle bound, proved in [Short essential cycles, Lemma 1](simple-counts-and-short-cycles.md).

## 2. Local observations and their means

Use the notation of [G, §§1–3]. In particular $`\rho=27/256`$; $`a_m`$ counts unrooted mass except on the sphere where it counts maps with an ordered cap (a rooted face); $`Y_j`$ counts degrees, $`J_j=2jY_j`$; $`F_j=2jp_j`$ is the leading directed count of degree $`j`$ per unit $`m`$. The series $`b_i(z)`$ counts ordered $`i`$-gon fillings by **coned** half-face count; use $`b_2=z`$ for a bare edge. $`K(w,z),F(w,z),\mathcal L`$ are as in [G, §1]. Unless indicated otherwise evaluate series in $`z`$ at $`\rho`$, and use primes for their $`z`$-derivatives there.

We extend the local observation of [G, §4]. In the following let $`f`$ be a bounded Lipschitz test on the centred scores at scale $`\sqrt m`$, allowing additional coordinates of the same kind and any fixed centring per unit size for now. Smaller sizes always use the fixed full centring and scale. For each fixed window $`P`$, or patch test as in §1 with a distinguished initial flag, its total count $`X_P`$ satisfies

```math
                m^{-1}\mathbb E[X_P f]=\mu_P \mathbb E f+o(1).     \tag{4}
```

The same holds with any bounded weights on these patch types. Here and below errors for bounded smooth tests are uniform under fixed bounds on the indicated norms.

We give the details that permit arbitrary patches.

1. Expand into finitely many exact flagged incidences with local orders. A face-connected union has two-connected graph: add triangles along shared edges. The initial triangle has this property, and an added vertex has at least two old neighbours. Apart from a polylogarithmic expected number of marks, all cycles are null homotopic, by [C, §4; D, §2] for short essential cycles and the maximum degree bound [G, (4)]. Indeed an exceptional mark is within bounded distance of a short essential cycle; on the negligible maximum-degree exceptional set use a polynomial bound. In that case of null cycles the patch lies in a disc by [G, §4]: a connected regular neighbourhood is orientable of genus zero by triviality on fundamental groups, and all complementary components except the active side cap off. The planar apertures have simple polygonal rims by two-connectivity. On the sphere exclude the cap as a patch face and take its side as active. This loses only $`O(1)`$ marks. Retaining the cap also when boundary incidences are shared causes no problem.
2. Fill ordinary apertures by simple discs; cone the active aperture on the exterior side as in [G, §4], meaning replace the patch and filled-in side by a cone to count the remaining exterior. An ordered rim of size $`k`$ on that side is specified by a degree-$`k`$ cone point with directed link edge (off the cap on the sphere). The only simplicity conflicts are repeated nonrim chords, including conflicts between different fillings, or a chord duplicating a patch edge. A double face without such a conflict would exhaust a bounded sphere. Use inclusion-exclusion on the finite list of chord events. Chords split ordinary apertures into polygons; in the active aperture the chord circles through the cone point must separate, except at the marked short essential triangles bounded in [D, §2]. Thus the required chords are noncrossing; split along them choosing one remaining active region. These splits have no extra choices beyond their polygon data and the active region by [G, §4]. Additional sign restrictions in the oriented convention are described below.
3. For each signed term $`\tau`$ let $`k`$ be the final active rim, $`i_1,\ldots,i_t`$ the ordinary rims, $`f_P`$ the number of patch triangles and $`\varepsilon_\tau`$ the inclusion-exclusion sign. Absorb fixed multiplicities into the list. The shift $`s=m-r`$ to the retained coned size $`r`$ has generating function

```math
        H_\tau(z)=z^{(f_P-k-\sum i_l)/2}\prod_l b_{i_l}(z).
```

The exponent is integral by parity. Shifts are bounded below, not necessarily positive. If the test is read on the retained map only, the contribution is

```math
   \varepsilon_\tau
   \sum_s [z^s]H_\tau(z)\frac{a_{m-s}}{a_m} A_k(m-s;f),           \tag{5}
```

where $`A_k`$ is as in [G, (5)–(6)], counting $`J_k`$ with the off-cap correction $`1-k/(2r)`$ on the sphere. We will account for reading the test on the actual glued map in §4. For (4) the change at any fixed shift is $`O(1/\sqrt m)`$ per mark: the patch and the inserted polygons change only boundedly many faces and their bounded dual neighbourhoods, regardless of the degrees. This applies also to a degree-three insertion. More generally changing or adjoining $`u`$ faces by these surgeries costs $`O(1+u)`$ in $`X`$. No identifications amongst distinct old rim vertices are made.
4. In the oriented convention a prescribed handedness of the initial patch costs $`1/2`$ in (5): the link edge at the exterior cone must have a specific direction relative to the orientation, giving exactly $`k`$ rather than $`2k`$ choices on each full star. This holds with the invariant oriented test still present, since it does not use the selected mark. The direction propagates throughout the patch and fixes the induced orientations of all the ordinary pieces. For unrestricted handedness sum both choices. Thus the normalization in (5) is maintained by putting any such factor in $`\varepsilon_\tau`$. Sampling an auxiliary ordered cap and an independent orientation on the sphere does not change the orientation-weighted law. All identities for insertion, cap factors and directed peeling carry over by transporting the chosen orientation on both sides. When summing oriented increments over disc choices one likewise respects the forced orientation on the disc.
5. The critical coefficients $`\rho^s [z^s]H_\tau`$ are $`O((1+|s|)^{-5/2})`$ by [G, (3)] and the largest summand in a fixed convolution. Use cutoff $`J=\lfloor m^{2/5}\rfloor`$. The tail in (5) and the corresponding frozen tail have mass $`O(m^{2/5}+\log m)`$ by [G, (4)]. The same bound applies **before** chord splitting with all ordinary fillings of total shift above $`J`$. For the remaining terms the essential-chord exceptions cost only a polylogarithm: at the active cone there are only boundedly many prescribed chords and the essential-triangle bound is uniform through $`m-J-O(1)\le r\le m+O(1)`$; the ordinary weights and shifted ratios are summable there. After successful splitting the resulting larger shifts may again be discarded by (5). This costs $`o(\sqrt m)`$ in all cases.
6. At fixed shift the ratio of counts tends to $`\rho^s`$. The expectation of $`f`$ changes by $`o(1)`$ at bounded size distance by the degree-three insertion bias [G, §2]. By [G, (5)], $`A_k(m;f)=mF_k\mathbb E f+O(\sqrt m\,P(m))`$, where $`P(m)`$ denotes variable polylogarithmic factors. These facts and the tail bounds prove (4), with the rule

```math
                  \mu_P=\sum_\tau\varepsilon_\tau H_\tau F_k.     \tag{6}
```

Fixed-shift convergence can first use any fixed large cutoff and the tail bound in [G, (4)]. The signs in (5) can be applied with the full test throughout by the convention in §4.

Thus $`\mu=\sum_P\omega(P)\mu_P`$ is rational. Moreover $`X/m\to\mu`$ in $`L^2`$: use (4) with a clipped linear test of $`X/m`$, uniformly Lipschitz in the scaled coordinates and equal to the coordinate on its whole range. These facts apply to all auxiliary finite local scores as well.

## 3. First-order comparison at a marked star

Include $`Y_3`$ as an auxiliary score if not already present. The count of centres with given bounded degree is a local score: recognize the whole link from a flag and give each incident directed link mark weight $`1/(2j)`$. We now use bounded $`C^2`$ tests $`f(Z)`$ with bounded first and second derivatives. Write $`G_m=\mathbb E\nabla f(Z)`$. Let $`\alpha`$ be the limiting mean change in $`X`$ on inserting a new centre in a uniform face. The change is a bounded local function of the selected face, since only flags within bounded dual distance can change their score. Thus (4) gives the rational value of $`\alpha`$ by summing at faces and dividing by $`2m`$ (equivalently average over all flags).

Put

```math
 U_j=(A_j(m;f)-mF_j\mathbb E f)/\sqrt m,\qquad
 \xi_m=U_3/(12\rho)-\alpha\cdot G_m .
```

Here $`A_j`$ is directed as in (5), including both directions. Let $`C=(C_j)_{j\ge3}`$ be the vector-valued increment series of [G, §4] with changes now taken in $`X`$:
* $`C_3=0`$. For $`C_{j+1}`$ count the allowed flip of the peeled link edge to a new spoke with positive sign, on the local marked law (6).
* Count the blocked inverse gluings of types $`(3,j),(j,3)`$ with positive sign (the first entry denotes the discarded rim). Their weights are $`b_i/\rho`$ on the discarded side and $`F_k`$ on the retained side. Count the two placements of the old-corner gluings with negative sign at each $`i+k=j+1,\ i\ge2,\ k\ge3`$, with weights $`b_i,F_k`$. These are exactly the placements in [D, (11)].
* Use the change **after minus before** on each operation, starting from the marked map or retained map, respectively. Integrate over actual discarded discs in their prescribed boundary order with the given critical weights, and over any needed further retained neighbourhoods with their (6) masses. In the oriented convention average the two possible directions of the retained marking and use the determined handedness throughout each gluing.

For $`H`$ equal to a weight series of [G, (6)] or an $`H_\tau`$ above, denote its tested shift sum as on the right of (5), without $`\varepsilon_\tau`$, by $`H*A_k`$. Then

```math
 \begin{split}
   H*A_k&=H A_k(m;f)+\sqrt m\,\rho H' F_k\xi_m+o(\sqrt m),\\
   U&= F\,\alpha\cdot G_m+\rho F'\,\xi_m+
                                K^{-1}C\cdot G_m+o_{\ell^1}(1),\\
   \xi_m&=v\cdot G_m+o(1),\qquad
                 v=-\tfrac54(\alpha+\mathcal L(K^{-1}C)).
                                                                  \tag{7}
 \end{split}
```

As in [G], the series $`U,F,C`$ start with index 3 as the constant term in $`w`$. Products with $`K^{-1}`$ are convolutions in $`w`$, and $`\mathcal L U=\sum_{j\ge3}U_j/(2j)`$.

Here is a verification of the extension, including a way to avoid any rate assumption in (4). At an intermediate size $`r-1`$, insert a centre, denoting pre- and post-insertion objects by minus and plus. With bars for unrestricted masses without cap, the exact identity is

```math
 \frac{\bar a_{r-1}}{\rho\bar a_r}\mathbb E[J_k^+ f(Z^+)]
       =\mathbb E_r\left[\frac{Y_3}{2\rho(r-1)}J_k f(Z)\right].
```

As in [G, §3], subtract the unrestricted count at $`r`$, replace $`J_k`$ by $`rF_k`$ in the bias term using the coarse $`L^1`$ estimate and concentration of $`Y_3`$, and use Taylor expansion on the left. In the linear term use the conditional mean increment of $`X`$, denoted by $`\widehat\alpha`$. By (4) and the $`L^2`$ consequence there,

```math
  \mathbb E_{r-1}\|\widehat\alpha-\alpha\|\le\epsilon_m\longrightarrow0
        \quad(m-J-O(1)\le r\le m+O(1)).
```

Thus compared with [G, (7)] the unit comparison has at most the additional error $`O(\epsilon_m\sqrt m\, F_k)`$ after $`J_k^-`$ is replaced by $`(r-1)F_k`$. The test changes by $`O(1/\sqrt m)`$; the variation of $`\xi(r)`$ is still $`O(P(m)/\sqrt m)`$ by the same bias argument as there, using fixed $`\alpha`$. Hence [G, (7)] holds for $`-O(1)\le s\le J,\ k\le\lceil200\log m\rceil`$ with total error

```math
         O(P(m)(1+|s|)^2+\epsilon_m\sqrt m\, |s| F_k).
```

For negative shifts telescope forward instead of backward. Restoring the cap still costs only a polylogarithm per step. Summing with the critical weights proves the first line of (7), since the first moment converges and the truncated second moment is $`O(\sqrt J)`$. For the peeling weights the extra error after division by $`\sqrt m`$ is summable over the output degrees with sum $`O(\epsilon_m)`$, by [G, (3)] and $`\sum F_k<\infty`$.

For a fixed inserted disc the increment depends on only a bounded patch in the retained cone, since only a bounded dual neighbourhood of the changed faces is affected. The change in a gluing of shift $`s`$ is bounded by $`O(1+s)`$ uniformly in the rim lengths: the elementary surgeries of [D, §4] retain the old fan outside the modified local sector and change or add $`O(1+s)`$ faces. On a flip it is bounded. Consequently the proof of [G, (10)–(11)] applies by (4), first at each fixed disc and then by summation with $`(1+s)`$ times the coefficient bounds of [G, (3)]. In detail, for $`s\le J`$ the total Taylor error divided by $`\sqrt m`$ is $`O(P(m)(1+\sqrt J)/\sqrt m)`$; larger shifts cost $`O(P(m)m^{-1/10})`$. For the linear term the normalized retained masses are bounded by $`C_1(k+1)^2((3/4)^k+0.995^k/m)`$ and the coefficients for discarded size $`s`$ and rim $`i`$ by $`C_1(i+1)^{C_1}(3/4)^i(1+s)^{-5/2}`$. The resulting summable majorant suffices, with the analogous flip bound. In particular $`\|C_j\|\ll(j+1)^{O(1)}(3/4)^j`$.

This proves the input of [G, §5] for $`X`$. The initial condition is unchanged because $`U_3=12\rho(\xi_m+\alpha\cdot G_m)`$. Differentiating the homogeneous star recurrence absorbs all $`\rho H' F_k`$ terms into $`\rho F'`$; the remaining source is multiplied by $`K^{-1}`$ of bounded $`\ell^1`$ norm. The tails beyond the logarithmic cutoff are negligible for the assertion by [G, (3)–(4)]. Finally Euler's formula gives $`\mathcal L U=O(m^{-1/2})`$, and [G, (13)] gives $`\mathcal L F=1,\ \rho\mathcal L F'=4/5`$. This proves all of (7).

## 4. First-order comparison for any pattern

Go back to a patch $`P`$ and the terms $`\tau`$ of (5). Write

```math
 \begin{split}
  \mu_P' &=\sum_\tau\varepsilon_\tau (H_\tau F_k)',\\
  R_P &=\sum_\tau\varepsilon_\tau
        \left(H_\tau (K^{-1}C)_k + I_\tau\right).                 \tag{8}
 \end{split}
```

The prime in (8) differentiates the given series, not a limiting surface density as a function of the surface. Here $`I_\tau`$ integrates the vector increment in $`X`$ from retained cone to glued object with the exact critical weights of $`H_\tau`$ and the directed retained law of mass $`F_k`$, using (6) for extra retained tests.

The following convention makes this rule unambiguous even in inclusion-exclusion. Before splitting chords, glue the indicated fillings and count their triangles and edges as map incidences, without identifying any conflicting chords. For this step only, extend the local table to maps with multiple edges by assigning zero on **windows** that are not simplicial, keeping the usual table on all other windows. This is a bounded local function, not a requirement to test simplicity of a whole map. It agrees with (1) on every valid gluing. Its value is independent of which conflicts have been selected in inclusion-exclusion: selected chords split a filling only for enumeration and are sewn back to one edge in that very filling. Thus the tested inclusion-exclusion is exact except for the previously bounded short essential configurations. Only the changed faces and a bounded dual collar can affect the comparison with the retained map; in particular the aperture rim is simple in the retained piece, and the cyclic order of the retained incidences does not change when the sector on its other side is replaced.

For the retained test use the first line of (7). To correct it, Taylor-expand at the retained map. Up to $`J`$ the quadratic errors after division by $`\sqrt m`$ are $`O((1+\sqrt J)/\sqrt m)`$ by the same calculation, allowing any bounded negative shift. The linear terms after that division have limit $`I_\tau\cdot G_m+o(1)`$ by (4) for each fixed filling and then by the absolute first-moment bound; a fixed size change alters the expectation of $`\nabla f`$ by $`o(1)`$. The larger shifts and all omitted marks are $`o(\sqrt m)`$ before division as proved in §2. Therefore, with $`A_k=mF_k\mathbb E f+\sqrt m U_k`$,

```math
     \mathbb E\left[\frac{X_P-m\mu_P}{\sqrt m}f(Z)\right]
       =\mu_P\,\alpha\cdot G_m+\rho\mu_P'\,\xi_m+R_P\cdot G_m+o(1).
                                                                    \tag{9}
```

The same formula holds for stars obtained as degree tests; for the auxiliary $`Y_3`$ we can simply use $`U_3/6`$ up to $`o(1)`$.

Combine (9) linearly over the windows of each coordinate, and use the last line of (7). This gives

```math
     \mathbb E[Z f(Z)]=\Sigma G_m+o(1),\qquad
       \Sigma_{P,\cdot}=\mu_P\alpha+\rho\mu_P' v+R_P               \tag{10}
```

with rows combined by the same weights as the counts. The row for $`Y_3`$ is $`2\rho(\alpha+v)`$. The errors are uniform on bounded sets of the test norm. The constant test gives the asserted expectation. Taking $`f(z)=e^{it\cdot z}`$, by real and imaginary parts, the characteristic functions satisfy
$`\nabla\varphi_m=-\Sigma t\,\varphi_m+o(1)`$
uniformly on compact sets. Integrate along segments from zero. The resulting limit $`\exp(-t^{\mathsf T}\Sigma t/2)`$ is a characteristic function, and by passing to the limit in the gradient identities the matrix is symmetric. It is positive semidefinite. This proves the Gaussian assertion, including all singular cases.

**Calibration.** The vector $`v`$ of (7) is $`-\mu`$. All constants up to now are independent of the surface (for oriented tables, among orientable surfaces). Work on the sphere. Tilt by $`\exp(tY_3/\sqrt m)`$, $`t>0`$. Precisely as in [G, §6] the mixture by number $`l`$ of marked insertions has weights proportional to

```math
       \frac{\bar a_{m-l}}{\bar a_m}\binom{2(m-l)}{l}
                    (e^{t/\sqrt m}-1)^l ,
```

so $`l/\sqrt m\to 2\rho t`$ in probability and the centred tilting factors are uniformly integrable by the same bound for $`2t`$. The limiting Gaussian is therefore translated by $`t\Sigma_{\cdot,3}`$. The alternative construction starts from the law at $`m-l`$ and inserts centres in $`l`$ distinct random faces. For $`l=O(\sqrt m)`$, the sum of individual changes has conditional mean $`l\widehat\alpha`$ and variance $`O(l)`$ per coordinate. The discrepancy from the actual increment has bounded mean norm: a given insertion can differ only if its face is within bounded original dual distance of an earlier one, and the expected number of such pairs is $`O(l^2/m)`$. Indeed a path across subdivided faces projects to a dual walk, with steps allowed to stay put. Thus by §3 and the Gaussian limit at size $`m-l`$, the translation is also $`2\rho t(\alpha-\mu)`$. Comparing with the $`Y_3`$ row and using symmetry proves the calibration.

## 5. Rational evaluation without a pair of distant marks

Consequently the row in (10) is

```math
             \boxed{\ \mu_P\alpha-\rho\mu_P'\mu+R_P\ }.           \tag{11}
```

We verify that (11) requires only a finite list of rational calculations. In particular (7)'s infinite functional need not be evaluated on $`C`$.

The critical weights $`b_i,b_i',F_k,F_k'`$ at any finite indices and the required finite coefficients of $`K^{-1}`$ are rational by [G, §7]. The derivatives $`b_i'`$ are taken before evaluation. For a bounded observation on a **numbered ordinary polygon filling** within bounded dual distance of some of its rim edges, including the joint observation along the entire rim, use its coned sphere with the cone point and a directed link edge marked. Adjoin the inspected collars to this fan, and list the finite flagged patches as in §2, but now all remaining apertures are ordinary. This gives the critical sum by the same inclusion-exclusion, with a whole bounded sphere counted directly. To be precise, if a full-sphere gluing would consist of just two copies of a triangle, discard it; this exception is never a triangulation in the simplicial law. The same calculation gives the derivative of such a statistic's series at $`\rho`$ for a fixed bounded inspection. All shifts have integral parity when adding the coning fans and all first moments converge. For an oriented observation one uses the orientation fixed relative to the directed rim edge.

To evaluate a gluing increment, subtract from the score of the resulting map the scores of **all** the individual coned pieces, not only that of the retained cone. This difference is a bounded collar calculation for each fixed list of rim lengths. The pieces retain their internal identifications, and each meets the others only in the named rims. A dual search of bounded radius at a modified triangle uses only bounded collars in the pieces, including their coincidences with the rim. This argument holds for the local extension used in §4. Such corrections, and those for flips, can therefore be evaluated by the finite rules of §§2 and 5. It remains to put back the ordinary coned scores. This is an unconditioned sum for each piece, times the masses of the others; no independence of boundary scores within a piece is assumed.

For one coordinate let $`U_X(z)`$ be the spherical unrooted mass marked by $`X`$, averaging orientations if applicable, and $`M_i`$ its critical mass marked by $`J_i X`$ for $`i\ge3`$. Both $`U_X(\rho)`$ and $`U_X'(\rho)`$ are given by the preceding all-ordinary aperture rule applied to the initial flagged windows themselves. Indeed the flag kills automorphisms, and no further cap is needed. Also use the unrooted critical mass $`D_{\rm ins}`$ with one face marked and weighted by its insertion increment in $`X`$. This is another bounded flagged rule, dividing by six. When $`X`$ uses orientation, a prescribed sign of a directed link edge on a coned disc gives the same total $`M_i`$: the directed mark has $`i`$ positions for each orientation, not $`2i`$, but the prescribed sign **fixes** the orientation rather than averaging it. Equivalently the sum over all numbered discs with their induced orientation is the sum over spheres with both orientations and $`i`$ marks per vertex per orientation. The unrestricted convention also gives $`M_i`$.

Write $`M_2=0`$. Deletion at degree three gives

```math
        M_3=6\rho\left(2\rho U_X'(\rho)+D_{\rm ins}\right)
                           +\rho^2 X(\text{tetrahedron}).
```

The tetrahedral term is $`J_3/|\operatorname{Aut}|=24/24`$; average over orientations if needed. Apply [G, (19)] on spheres with $`X`$ in place of the single degree coordinate:

```math
 \begin{split}
 M_{j+1}={}&M_j+\Delta_{\rm flip}
  -\sum_{i+k=j+1,\ i,k\ge2}
        (M_i b_k+b_i M_k+\Delta_{\rm old}(i,k))\\
    &+\rho^{-1}(M_3 b_j+b_3 M_j+\Delta_{\rm block}(3,j)).
                                                                  \tag{12}
 \end{split}
```

Here the deltas are the sums weighted as in that equation of the flip change, or of the score of the glued map minus **both** scores on the coned pieces. An empty edge has no score. These are exactly the finite collar calculations above; the two fan constructions and their placements do not use the nature of the observed statistic. The sums $`M_i`$ converge by linear growth of $`X`$ and the first-moment bound on $`b_i`$. This induction gives all required critical disc scores. Hence (8), including the finite initial segment of $`C`$ used there, is computable as claimed.

## 6. The lattice from two elementary moves

A move is either a legal diagonal flip or a face insertion. Its increment in $`X`$ is determined by a bounded patch in the **old** map. For definiteness take all faces within dual distance $`2R+5`$ of the original face or pair. Outside the affected faces dual paths are unchanged, and any path of relevance meeting the changed part uses at most $`R`$ further steps on either side of it. The specified patch therefore determines the comparison by carrying along all window identities and local orders; it also suffices when a face is created or removed. For a flip, global absence of the proposed diagonal is a requirement on the completion, not part of the score.

List these increments only on proper planar patches, meaning patches in a disc with at least one aperture. This is an effective finite test. Enumerate the bounded marked triangle complexes and their planar local orders. Check the prescribed reach by a dual search, checking that all faces at smaller distances have all the required neighbours. For flips check distinct corners and absence of the new diagonal in the patch. Completion to a sphere is possible by coning each aperture separately with a fresh vertex. This introduces no edge between old vertices and creates no duplicate triangle. One may insert arbitrarily much padding in any such cone before using the move. Conversely every increment from an actual move with such a neighbourhood is on this list. In the oriented convention include the two choices of orientation.

Choose one insertion increment $`a`$. Define

```math
 \Lambda=\left\langle\text{flip increments},\
           \text{insertion increments minus }a\right\rangle_{\mathbb Z}.
                                                                   \tag{13}
```

The finite list also gives a rational basis of this lattice by integer elimination after clearing denominators. The residues of $`X-ma`$ are unchanged by all these moves.

We claim that 

```math
               X-ma\in\Lambda                                     \tag{14}
```

on every sufficiently large triangulation with no short essential simple cycle, where the length cutoff is a fixed constant depending only on $`R`$. We give details since a planar switch lattice alone would not imply a single coset on each surface.

One barycentric subdivision can be performed by first inserting a centre into every face, and then, at each old edge, inserting a vertex in one of the two small incident triangles and flipping the old edge to join that vertex to the opposite centre. The opposite centre is not already adjacent to the new vertex, and the operations for distinct old edges change disjoint triangle interiors. At every stage the new edges can be projected to old edges or points, compatibly up to homotopy: assign a face centre to any of its old corners, an edge point to either endpoint, and keep old vertices. The interpolations lie in the old triangles; before the flip assign the prospective edge point already to the old edge. Thus no shorter essential walk can appear. Iteration preserves this property. A noncontractible closed walk contains a noncontractible simple circuit of at most its length, by splitting at repetitions. Taking the cutoff larger than the total edge count of any move patch ensures that each such patch throughout is contained in a disc, by §2, and is proper for sufficiently large starting size. Therefore $`X-ma`$ is unchanged modulo $`\Lambda`$ through arbitrarily many subdivisions.

Fix a sufficiently large **constant** number $`h`$ of these subdivisions. Write $`T'`$ for the result on $`T`$. There exist a fixed vector $`c`$ and a function $`H(j)`$, zero for all sufficiently large $`j`$, with

```math
               X(T')=2mc+\sum_{v\in T} H(\deg v).                 \tag{15}
```

Here is a construction. Put the unit equilateral metric on the old triangles. The maximum diameter of a refined triangle is at most $`(2/3)^h`$ by barycentric subdivision. Use the barycentre of the flag face to classify its location within an old face. If it is within $`1/10`$ of an old corner there, the full window is inside the star of that old vertex, far from the opposite old edges. Otherwise, for sufficiently small $`(R+2)(2/3)^h`$, it lies in one old face or the union with just one edge-neighbour. Indeed away from the corner zones the distinct old sides have a positive separation; the same assertion applies on crossing a side. All identities among the displayed triangles in these latter cases are determined by the one or two old triangles. In a corner zone the pattern is determined by the cyclic fan of $`j`$ sectors. A bounded dual walk crosses a bounded number of sector boundaries, hence for $`j>2R+5`$ the window agrees with that in an unwrapped fan, including any identities of vertices (the central vertex remains a single vertex). In the oriented convention use consistently oriented equilateral triangles. The sum of the noncorner contributions and the three unwrapped corner contributions per old triangle is $`c`$; subtract the unwrapped predictions at each actual vertex to get $`H`$. This proves (15), including finite support, and it uses no metric property of the rest of the surface.

To see that $`H(j)\in\Lambda`$, take the equal-size spherical flip examples of [G, §8, (20)] for all degrees through an upper bound for its support, with as much exterior padding as needed. For each $`j`$ those examples decrease one degree $`j+1`$ to $`j`$ and all other changed degrees stay above the support. Comparing after subdivision, since the original flip and every subdivision move preserve $`X-ma`$ modulo $`\Lambda`$, gives $`H(j)-H(j+1)\in\Lambda`$. Descend from the zero tail. The subdivided size is $`6^h m`$; hence the residue of $`X-ma`$ on the original map is just $`m(2c-6^h a)`$. Apply one insertion on a sufficiently large sphere to see $`2c-6^h a\in\Lambda`$. This proves (14) on every surface, with no additional topological constant.

### Buffered switches

Each nonzero generator in (13) can be realized on a pair of equal-size triangular discs with fixed ordered boundary, giving that generator as the change in every surrounding map. To construct a flip pair, complete the marked patch as above, choose a face outside the patch and remove an inner triangle after adding a long triangular annulus there. Each layer can use three quadrilaterals with consistent diagonals. Leave a collar longer than $`4R+20`$ layers between the move and the new rim, and make the same change to the surrounding region for both versions. For the difference of insertions use two such separate charts placed in distinct faces inside one larger disc, varying which one receives its insertion. The collars ensure additivity. In the oriented convention place the charts with the required signs. All changed edges and vertices are strictly internal. One can distinguish the boundary corners and the different types by their degrees inside the discs, marking them by sufficiently large private stacks as in [G, §8]. Add padding by interior insertions away from all relevant zones to give every disc the same positive number of inner vertices. All modifications of the padding respect the comparisons. There is no automorphism fixing the ordered rim, and the two versions cannot coincide under the prescribed matching since the increment is nonzero.

Count these sites as cells as in [G, §8]. In the oriented convention require the appropriate handedness of the degree-marked boundary, so each version has three rather than six admissible numberings. For each type there are at least $`2\eta m`$ sites except with exponentially small probability, for some $`\eta>0`$. Indeed the same subset expansion as [G, (21)] uses $`1+\kappa(e^s-1)z^d`$ for common size $`d`$, with $`\kappa=12`$ or $`6`$ by the preceding convention. A sufficiently small negative $`s`$ increases the evaluation radius, and the polynomial envelope gives the claim. On the sphere count the cells off the cap as there. Equal size gives disjoint interiors; switching cannot create a new site depending on that interior except at the original cell. Fix matching bijections on each pair of internal vertex sets, transporting labels, with the inverse matching for the reverse switch. The conditional choices in a switch orbit are independent fair bits. This proof works for all generators simultaneously; if the list is empty no switches are needed.

## 7. Oscillations and the lattice limit

By (14) and the [short-cycle estimate](simple-counts-and-short-cycles.md), $`X\in ma+\Lambda`$ with probability $`1-O_S(m^{-1/4})`$. The law of large numbers gives $`\mu-a\in L`$. Every linear functional vanishing on $`L`$ therefore vanishes on $`Z`$ with probability tending to one, so $`\operatorname{im}\Sigma\subset L`$.

On the high-probability coset put $`\ell=D_0(X-ma)`$. In fact on **every** switch orbit the differences are in $`\Lambda`$; in lattice coordinates let $`g_i\in\mathbb Z^r`$ be the generators (13). On the event of enough sites the conditional characteristic function in the lattice coordinates has modulus bounded by

```math
       \prod_i |\cos(\theta\cdot g_i/2)|^{2\eta m}
                  \le \exp(-c_0m\|\theta\|^2),
                        \qquad \theta\in[-\pi,\pi]^r.               \tag{16}
```

The $`g_i`$ generate $`\mathbb Z^r`$ over the integers. Thus the only simultaneous zero of the circle distances is the origin in this box, and near it the sum of their squares dominates $`\|\theta\|^2`$. At frequency $`t/\sqrt m`$, (16) and the Gaussian convergence show that $`V`$ is positive definite for $`r>0`$, proving $`\operatorname{im}\Sigma=L`$.

Restrict to the indicated coset and enough sites, both invariant on orbits. The rescaled characteristic functions centred at $`mu`$ have limit $`e^{-t^{\mathsf T}Vt/2}`$, and (16) controls the full rescaled box. Fourier inversion and dominated convergence give (3) there, since the count exception is exponentially small. For a point $`y`$ off the coset, the probability of its own coset is $`O_S(m^{-1/4})`$. Conditional on each orbit in it with enough sites, translate by any orbit member and use (16) to bound each atom by $`O(m^{-r/2})`$. Thus (3) holds off the coset as well. In rank zero this uses no inversion.

For Theorem 2 use [G, §9], multiplying the high-process comparison tests by $`\exp(it\cdot D_0 Z)`$. The only changes to that proof are as follows.

* This additional factor has magnitude one and changes by $`O_t((1+s)/\sqrt m)`$ on all the surgeries there of shift $`s\ge0`$, by the bounded dual radius. The retained ranges $`s\le m^{0.004}`$ for degree peeling and total $`O(m^{0.001}+1)`$ for strip insertion and restoration therefore give exactly the allowances there. Hence [G, (23)] holds with $`D_0 Z,V`$ in place of $`Z,\Sigma`$, in the norm of measures on all the marks.
* No vertex affected by a switch can be high or a pole of a high pair: only interior vertices of bounded degree change incidences. The outer boundary and an interior collar are fixed, so even paths of length at most two from a high vertex cannot meet the region changed by the switch. Retain the exterior labels when matching internal labels. The high paths and their relative classes are unchanged. Declare a site free if its changing region, chosen inside its fixed collar, is disjoint in triangle interiors from all recorded spans. One may use the whole inner subdisc behind the collar as the region: its interior is disjoint from high paths and therefore inside or outside each span independently of the switch state. The blocked sites are bounded by the sum of the span areas, of expectation $`O_S(m^{10^{-4}}P(m))`$ by [C, (15)]. On free sites the full marks with their frames can be kept. Thus the event of at least $`\eta m`$ free sites per generator has probability $`1-o(1)`$ and is invariant under these switches.

Restrict also to the main coset. Equation (16) with halved site threshold now holds in the norm of measures on the marks for that restriction. Fourier inversion gives the uniform local limit in this norm on the restricted event. Sum on a fixed bounded rescaled box, comparing Gaussian cell integrals with density values. Tightness then allows the box to grow, and the excluded event is restored at one $`o(1)`$ total cost, exactly as in [G, §9]. This includes $`r=0`$.

### Proof of Corollary 3

Let $`P`$ have $`l\ge1`$ interior vertices. Its interior vertices are connected by edges among themselves: every triangle has an interior corner, and every edge shared across two of its triangles has an interior endpoint, by absence of chords. In particular $`P`$ is the union of the closed stars of its interior vertices, and in every occurrence these are complete ambient stars.

First $`a\in\Lambda`$ for this count. If one interior degree is not four, arbitrarily large bipyramids over cycles avoid $`P`$, since all degrees are four or tend to infinity. They give consecutive sizes $`m`$. If all interior degrees are four, use a large regular triangular-grid refinement of the icosahedron (degrees five and six), and the same triangulation with one stellar insertion, still with no degree four. In either case apply (14) to the two consecutive sizes on the sphere.

Next form a spherical example by gluing a disc to the outside of $`P`$, initially coning the boundary. Make all rim vertices have degrees above the maximum interior degree of $`P`$, even counting just the exterior contribution. Use repeated face insertions on that side; they introduce no chord between rim vertices. The exterior may be arbitrarily padded. Compare with the sphere obtained by replacing $`P`$ by a polygon triangulated by diagonals alone (one face if triangular). No conflicts are introduced. Since the rim has excessive degrees, the interior vertices of any occurrence must be wholly on one side. Those on the outside give exactly the same occurrences in both maps, by the complete-star description. Inside, an occurrence before the change must use all $`l`$ interior vertices and therefore the whole prescribed disc; after the change there is none. For a prescribed orientation choose the correct side at construction. Thus the two counts differ by one, giving $`1\in\Lambda`$ by (14) and $`a\in\Lambda`$. All generators are integers. The variance assertion follows, and positivity of $`\mu`$ follows either from planting copies or from nonnegativity and a nondegenerate Gaussian limit.

Excluding occurrences covering the root face costs only a bounded amount and preserves all the switch comparisons after choosing the collars longer than the dual diameter of $`P`$ and keeping the cap exterior. The excluded count does not depend on the switches. The Gaussian argument, (16) and the argument with marks thus apply directly to the modified count, now with full lattice $`\mathbb Z`$. This proves the corollary. $`\square`$
