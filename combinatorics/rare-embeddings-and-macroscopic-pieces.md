# Rare embeddings in simple triangulations
## Macroscopic pieces, finite clusters and conditional local limits

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 随机三角剖分里，某个小图如果非得占一个交叉帽才能嵌入，它的出现概率是 $`m^{-1/4}`$ 量级；如果非得占一个把手，概率是 $`m^{-3/2}`$ 量级。罕见的小图可能成团出现，所以平均份数一般不能直接当概率。我们给出团大小的极限律，区分先选一张有图案的地图与先标一份图案这两种取样。标出多个切口以后，剩余地图有时分成几块同阶的大块，所占比例服从狄利克雷分布。全图的高斯波动并不跟着切口改变；但落在哪个格点陪集上，可以变。最后算出 $`K_6,K_7`$ 的出现概率首项。

## 1. The rare-event law

Let $`S`$ be a fixed closed connected surface and take a uniform flag-rooted simplicial triangulation with $`2m`$ faces. Write $`\gamma(S)=2-\chi(S)`$ for its **Euler genus**. For any such surface $`T`$ let $`\bar a_{T,m}`$ be the sum of inverse automorphism orders without the root. Use

```math
 \rho=27/256,\qquad A_T=5\gamma(T)/4-7/2,\qquad
                  \rho^m\bar a_{T,m}\sim c_T m^{A_T}.                \tag{1}
```

Indeed the uniform flag convention divides the rooted count by $`12m`$, since a flag (face, edge, endpoint) pins the map. For (1) see [Simple counts and short cycles, §§1–3](simple-counts-and-short-cycles.md), denoted by [S]. On a nonsphere $`c_T`$ is the constant of [Bettinelli, Proposition 1 and Table 1](https://arxiv.org/pdf/1512.02208#page=6) times $`4^{A_T+1}/12`$; for the sphere use the simple count directly. In particular

```math
 c_{\mathbb S^2}=\frac{\sqrt{2/(3\pi)}}{128},\qquad
 c_{\mathbb{RP}^2}=\frac{(3/2)^{1/4}}{32\Gamma(3/4)},\qquad
 c_{\mathbb T^2}=\frac1{96}.
```

Fix a finite connected simple graph with named vertices and a specified regular neighbourhood $`P`$, including its attachment to the graph. This specifies the local order and side data, not the topology of the complement. Write $`\widehat P`$ for the closed surface obtained by capping all its boundary walks; let $`h=\gamma(\widehat P)>0`$. We count injective embeddings as subgraphs. Some specified triangular walks may have to be actual faces. Leave at least one walk free. We may require induced embeddings. Fixing the side of one specified dart as part of a mark or counting modulo finite symmetries is permitted; we will explain the convention below. Let $`N`$ be the count. Set

```math
 \zeta=5h/4-1,\qquad
 L_S(P)=\frac1{c_S}\sum_{T:\,\widehat P\#T\cong S} c_T .             \tag{2}
```

The sum is over homeomorphism types. A sphere summand is allowed. If the list is empty the count is zero. Requiring every walk to be a face gives only bounded sizes.

**Theorem 1.** Suppose the list in (2) is nonempty. There are positive rational $`u_k`$, $`k=1,2,\ldots`$, and a random positive integer $`N_*`$ independent of the choice of ambient surface in the following sense:

```math
 \begin{split}
 m^\zeta\,\mathbb E N^k&\longrightarrow L_S(P)u_k,\\
 m^\zeta\,\Pr(N>0)&\longrightarrow L_S(P)u_1\,\mathbb E(1/N_*),\\
 \Pr(N=j\mid N>0)&\longrightarrow
                   \frac{\Pr(N_*=j)}{j\,\mathbb E(1/N_*)}\quad(j\ge1).
 \end{split}                                                        \tag{3}
```

The $`u_k`$ are computable by finite rational operations. The law of $`N_*`$ is the limit under sampling with weight $`N`$ and then marking a uniform occurrence. Its moments are $`u_{k+1}/u_1`$; the convergence of both count laws holds with all moments. Its masses, and hence $`\mathbb E(1/N_*)`$, can be computed to arbitrary precision. We do not require moment determinacy or assert the latter expectation is rational.

With conditional probability tending to one, every two occurrences have a common vertex. Under the marked sampling, all of the surface except a tight number of faces belongs on the other side of **one** boundary walk, after cutting at the mark. The topology there, capped, is $`T`$ chosen in proportion to the terms of (2). The same topology weights apply if one first conditions on $`N>0`$ and then marks uniformly. A simultaneous limit for other subgraph counts, including a lattice local limit, is given in §5. The count itself need not be Poisson even in the sense of a first-order approximation to its positive tail.

For example, if two prescribed distinct copies are forced to occur together by symmetry of the naming, they cannot be treated as independent rare events. There are also genuine clusters with different vertex sets: take the projective $`K_6`$ with a pendant edge in a specified corner. Filling that corner with two or more possible new neighbours of the specified vertex gives several copies. Even a fixed finite such filling has positive limiting probability for an ordinary, nonmacroscopic corner, as will follow from the proof.

We first treat an arbitrary finite network with topology prescribed also in the complement. This gives the constants for (3), and works for embeddings with planar neighbourhoods but essential cycles as well.

## 2. Networks and exact weights

Take a finite named simple graph with $`d\ge1`$ connected components, each with at least two edges. Write $`e`$ for its number of edges. For every component specify a regular neighbourhood $`P_i`$, with a marked side on a fixed dart. Retain one representative of each desired isomorphism type, respecting all names and the marked side. The side fixes all local sides by continuation in a connected graph. Thus the individual boundary walks, called **apertures**, are distinguished even when they have the same vertex list. Choose for each a starting corner and a traversal direction by any deterministic convention on the representative. A walk can pass through a vertex repeatedly, and a bridge edge is traversed twice. Each length $`l`$ is at least three: a length-two walk would be a bridge with both endpoints leaves.

For ordinary counts with no marked side, sum over compatible types with this additional datum, then divide by $`2^d`$. Indeed each assignment has two choices per component, even if the two choices give isomorphic decorated neighbourhoods. There is no further factor of two from coincident cyclic lists. Dividing by a finite free renaming group gives the corresponding image convention.

Fix a partition of the apertures into $`c`$ nonempty blocks. Block $`j`$ is to be filled by a connected complementary surface with $`b_j`$ boundary circles, yielding the specified $`T_j`$ when capped, of Euler genus $`g_j`$. For orientable $`T_j`$ prescribe also which of the chosen traversals agree with an induced orientation of the boundary, up to simultaneous reversal. We call this a sign class. There are $`2^{b_j-1}`$ possibilities. No such data are taken on nonorientable blocks. Require that the bipartite incidence multigraph of the $`d+c`$ pieces is connected. Put

```math
 b=\sum_j b_j,\quad \beta=b-d-c+1,\quad
 h_i=\gamma(\widehat P_i),\quad H=\sum_i h_i .
```

We keep just data yielding $`S`$. Explicitly

```math
                     \gamma(S)= H+\sum_j g_j+2\beta,                 \tag{4}
```

by additivity of Euler characteristic along circles. Orientability holds exactly when all pieces are orientable and orientations can be chosen so their induced boundary directions cancel in pairs. These tests suffice by the classification of closed surfaces. They do not require a parametrization of a mapping class group. A forced triangular face must be its own block, a disc filled with that triangle.

Cut along the marked graph, splitting every visit in a boundary walk into a distinct terminal. Put a private cone over each resulting rim. In each block this gives a simplicial triangulation of $`T_j`$ with $`b_j`$ ordered, vertex-disjoint closed stars of marked vertices of specified degrees, each with a directed rim edge specifying the traversal. The directed datum is one flag, with the marked vertex as its distinguished vertex: take either order of its two adjacent rim vertices on the indicated triangle. In particular, degree $`l`$ gives $`2l`$ choices. Each split edge incidence is still unique on its endpoints: the two sides of an old edge cut apart could coincide as edges only on a length-two rim. The cap on a single triangle gives the tetrahedron. If the coned sizes, in half-faces, are $`r_j`$, then

```math
                             \sum_j r_j=m+e .                        \tag{5}
```

There are $`2e`$ fan faces that have been added.

Here are all the restrictions in the inverse construction, in addition to the signs, prescribed degrees, disjointness of the stars and any forced faces.

1. A nonrim edge between terminals must give a pair of different original labels not joined in the marked graph. These added pairs must be distinct, also across blocks. For an induced copy no such pair is allowed. We may forbid only a specified sublist of pairs instead.
2. An interior vertex of the remaining piece must not be joined to two terminals with the same original label. This includes terminals on different rims in one block.

Deleting the fans and identifying the labelled visits by the given neighbourhood now reconstructs the embedding. Indeed fans of triangles at the visits concatenate in exactly the prescribed links. The two tests exclude every possible loop or duplicate edge. If two faces then have the same triple of vertices they exhaust the two sides of all three edges; the connected map is the sphere of two faces. We exclude that bounded size throughout. The marked dart and side give a flag and kill all automorphisms fixing the mark. Conversely there is no symmetry remaining on any coned piece with its directed flags. Thus multiplying the inverse-automorphism weights with their numbers of marks and summing on isomorphism types counts exactly the required mass.

Call the set of added pairs in block $`j`$ its **profile** $`B_j`$. Let $`w_j(r,B_j)`$ be $`\rho^r`$ times the marked mass of coned maps of size $`r`$ satisfying the within-block tests and having that profile. A forced triangle has the one weight $`\rho^2`$ at $`r=2,B_j=\varnothing`$. Write $`M`$ for the count with the full network data, including the side marks. Then

```math
 \rho^m\bar a_{S,m}\mathbb E M
 =\rho^{-e}\sum_{(B_j)}^{*}
       \sum_{\sum r_j=m+e}\prod_j w_j(r_j,B_j),                       \tag{6}
```

where the star means pairwise disjoint profiles. This is an equality of positive counts, without any cancellation at the level of the network.

## 3. Limiting aperture weights

Use the notation [I](connected-subgraphs-on-surfaces.md), [II](effective-lattice-for-connected-subgraphs.md) and [U](uniform-moments-and-disconnected-subgraphs.md) for the connected-template and moment results. An observation flag in a large $`T`$ has asymptotically universal, rational probabilities of all fixed rooted graph balls, with the complete stars through the chosen radius. More precisely their empirical distribution given the map converges in expected total variation by [II, §9]. The result applies also given one of the two handednesses of a directed flag on an orientable map: fix the corresponding direction with respect to the orientation in the rooted prescription. On forgetting ambient orientation and retaining the flag the limits are the same, by reversal. All fixed moments of the size and total degree of an observed ball are bounded, by [I, §2]. We use the following form with several observations.

Choose a fixed number of flags independently on a map, with replacement. On an orientable map the sign conditions alone have exactly their uniform proportions, and leave the observations independent given the individual signs and map. The empirical assertion just recalled and a product bound give independent limiting ball laws. The probability of two observations within any fixed distance is $`O_T(1/r)`$ by the degree moment bound. Thus even conditional on a sign class, the tests on different stars become separate tests at leading order. In particular a chord joining different rims, or a common neighbour of two rims, can occur only at bounded distance. This argument also gives independence in the limit of the balls from any other map statistics: the estimate in expected total variation is conditional on the map before choosing the flags.

For a single aperture $`a`$ let $`F_{a,B}`$ be twelve times the limiting probability of the specified degree and the two single-rim tests with profile $`B`$ at a uniform flag, numbering the rim by the directed flag. The unrestricted value at perimeter $`l`$ is $`2l p_l`$, with $`p_l`$ as in [Gaussian degree vectors, §1](gaussian-degree-vectors.md). Put

```math
 \alpha_j=A_{T_j}+b_j,\qquad
 a_j=\alpha_j+1=\frac{5g_j+4b_j-10}{4}.
```

There is no $`a_j=0`$. Directly from (1) and the flag experiment,

```math
 \begin{split}
 w_j(r,B)&\ll (1+r)^{\alpha_j},\qquad
 r^{-\alpha_j} w_j(r,B)\longrightarrow \lambda_{j,B},\\
 \lambda_{j,B}
 &= c_{T_j}\,s_j
     \sum_{\bigsqcup_{a\in j} B_a=B}\ \prod_{a\in j} F_{a,B_a},
 \quad
 s_j=\begin{cases}
 2^{1-b_j}& T_j\text{ orientable},\\
 1&\text{otherwise}.
 \end{cases}                                                       \tag{7}
 \end{split}
```

The last formula is for an unforced block; a forced one has $`\lambda=0`$. Indeed the pretest mass with flags is exactly $`\rho^r\bar a_{T_j,r}(12r)^{b_j}`$. The bounds apply without an assertion about the relative error at zero limiting mass.

For clarity about constants, there are two finite **rational** evaluations:

* $`F_{a,B}`$ for a fixed rim, even with repeated labels;
* $`W_{j,B}=\sum_r w_j(r,B)`$ for a single disc, including the case of a forced face.

Here and below a single disc means a genus-zero block with one rim, not a surface of positive genus with a disc removed. To see these assertions, in the first use the sphere as the large input. A uniformly marked auxiliary outer face off the cone changes the probability by $`O_l(1/r)`$ when testing the prescribed degree. The desired count is a polygon with a single active side carrying that outer face. In the second we have just the ordinary polygon with the factor $`\rho^{l/2}`$ for coning. List the exact chord sets on the numbered rim realizing $`B`$, and apply [I, §3] in each case. We spell out why this finite rule applies to the present test, which need not be a finite list of exact balls. The only unbounded exclusion is that an interior vertex should not witness any of the equal-label pairs. Its inclusion-exclusion is exactly the signed star skeleton there. The terminals are distinct positions before the test. The bounded exceptional regions, runs of binary hubs and finite exclusion of additional terminal diagonals in those regions depend just on these terminals. Each extra ordinary square in a run costs at most $`13/27`$ in absolute critical weight, with one possible active region in an active computation. Consequently one sums geometric series and their first derivatives. Ordinary regions use the simple polygon values $`D_i(\sqrt\rho)`$; an active region of length $`i`$ uses $`\rho^{-i/2}2i p_i`$, converting the retained directed cone back to its unfilled aperture. Multiply by $`\rho^{l/2}`$ for the input fan in both computations. This active evaluation follows from [I, (7)–(9)] with constant test one, dividing by the input size; the auxiliary face is the reason for retaining exactly one region. The spherical cap convention in [I] applies here. The factor $`\rho^{-i/2}`$ compensates for the $`i`$ triangles added there. All half-powers cancel by perimeter parity, since $`\rho^{i/2}D_i(\sqrt\rho)`$ is rational. This proves both assertions. For general $`a_j<0`$ the quantity $`W_{j,B}`$ is still finite but we do not assert rationality.

The empty profile has positive limiting coefficient in (7) for every unforced block. For one rim of length $`l`$, put a private $`l`$-cycle just inside and triangulate the annulus by corresponding spokes and one consistently directed diagonal per quadrilateral. Each new vertex sees at most two old terminals, consecutive and therefore of different labels. Fill the new $`l`$-gon arbitrarily by a simple polygon. In the large sphere this collar costs only a fixed size shift with positive limiting ratio by (1), and the unrestricted directed-cone value is positive. Equivalently insert it into a given marked aperture, keeping the cone on the outer rim; the old inside is recovered by peeling that collar. The multiple-rim assertion follows from (7). The empty profile also has positive total weight on every small block, forced or unforced.

## 4. Cutting at a prescribed network

Assume at least one unforced block, and put $`J=\{j:a_j>0\}`$. All forced blocks are outside $`J`$. Define $`D`$ and a profile coefficient $`Q`$ as follows.

* If $`J\ne\varnothing`$, set $`A_+=\sum_{j\in J}a_j`$ and

```math
 D=A_+-1,\qquad
 Q(B_1,\ldots,B_c)=
 \frac{\prod_{j\in J}\lambda_{j,B_j}\Gamma(a_j)}
      {\Gamma(A_+)}\prod_{j\notin J}W_{j,B_j}.                       \tag{8}
```

* If $`J=\varnothing`$, put

```math
 D=\max_{\text{unforced }j}\alpha_j,\qquad
 Q(B_1,\ldots,B_c)=\sum_{\alpha_i=D}
                       \lambda_{i,B_i}\prod_{j\ne i}W_{j,B_j}.       \tag{9}
```

A term with zero leading coefficient is dropped. In particular a forced block cannot supply the large map.

**Theorem 2 (network law).** For the marks of §2,

```math
     \mathbb E M\sim
      m^{D-A_S}\frac{\rho^{-e}}{c_S}
                           \sum_{(B_j)}^{*}Q(B_1,\ldots,B_c).        \tag{10}
```

Under the $`M`$-weighted law with a uniform mark, choose profiles, and in (9) the summand, in proportion to the starred weights. In (8) the blocks in $`J`$ have joint limiting fractions $`r_j/m`$ with the Dirichlet law of parameters $`(a_j:j\in J)`$; use mass one at 1 for a singleton. In (9) the indicated block has limiting fraction 1. Call these the large blocks. All other blocks are tight, with independent discrete limiting fills of critical mass normalized by $`W_{j,B_j}`$. This mass means each coned, flagged isomorphism class has weight $`\rho^r`$, since the flags pin it.

These statements hold jointly with fixed-radius observations at the large flags. In each large block split its profile as in (7) with weights proportional to the indicated products. Use independent limiting flag balls conditional on each single-rim test, with the recorded relative directions if appropriate. These discrete data and the finite fills are independent of the Dirichlet fractions conditional on the choices. Joint convergence of the discrete data alone is in total variation.

**Proof.** We include the convolution argument, in particular the endpoint cases. For powers $`a_i-1`$ with $`a_i>0`$, the sum at total $`n`$ of their products is bounded by $`C(1+n)^{\sum a_i-1}`$ using $`1+r_i`$ in the powers. For two factors split at the midpoint and sum the shorter argument, then iterate. At positive fractions (7) gives the ordinary Riemann sum. The same bound with any one $`r_i\le\epsilon n`$ saves $`O(\epsilon^{a_i})`$ for two or more factors, so the integrated constant is precisely the beta integral in (8), even if some limiting coefficient is zero.

Convolving one summable factor of exponent $`\alpha<-1`$ into this bound, its terms up to $`n/2`$ are handled by dominated convergence; the rest cost $`O(n^{\alpha+A_+})=o(n^{A_+-1})`$. Repeat for all summable factors. If they are all summable, select a largest argument, breaking ties deterministically. Its weight is bounded by $`C(1+n)^D`$; restricting any other argument to exceed a fixed cutoff gives the tail of a convergent sum. With all others bounded, (7) gives (9). This proves (10) by (5)–(6) and strict positivity by the empty profiles. Applying the same argument with the flags and finite pieces observed proves the distributional assertions: the flag experiments of §3 apply along every sequence of diverging retained sizes. Tightness of the finite pieces and of discrete balls gives total variation on these data. $`\square`$

The only possible summable block topologies are a disc, an annulus and a Möbius band. Their respective $`a_j`$'s are $`-3/2,-1/2,-1/4`$. In particular the finite side of a rare cut need not have finite expected limiting size.

## 5. What the cut changes in a local limit

Let $`X`$ be a fixed vector of rational connected-template scores of [I, Theorem 1], with no orientation of the ambient map used. These scores are finite linear combinations of injective counts with the neighbourhood, edge and face tests there. Write $`Z_m=(X-m\mu)/\sqrt m`$ and $`Z\sim N(0,\Sigma)`$. Use the lattice $`\Lambda`$ and offset

```math
        b_m(S)=ma+\chi(S)h_0,\qquad
        \mu-a\in\operatorname{span}_{\mathbb R}\Lambda
                               =\operatorname{im}\Sigma
```

of that theorem. The vector $`a`$ here is unrelated to the exponents $`a_j`$. With a basis matrix $`B_0`$ of $`\Lambda`$ and left inverse $`D_0`$ put

```math
 \begin{split}
 q&=\operatorname{rank}\Lambda,\qquad
 V=D_0\Sigma D_0^{\mathsf T},\qquad u=D_0(\mu-a),\\
 G_m(S)&= b_m(S)+B_0\operatorname{round}(mu+\sqrt m\,N(0,V)),\\
 g_m(b_m(S)+B_0 t)&=\phi_V((t-mu)/\sqrt m),\quad t\in\mathbb Z^q.
 \end{split}
```

Round coordinatewise, use the centred Gaussian density, define $`g_m=0`$ elsewhere, and use density one for rank zero. Let $`\mathcal H_m`$ be the three **unmarked** high-count vectors (degrees, adjacent and nonadjacent codegrees) at the thresholds of [Gaussian degree vectors, Theorem 2](gaussian-degree-vectors.md), and $`P_m`$ their independent Poisson model there. We make no claim here about retaining the full sector maps of high pairs through this surgery.

Write $`X_j`$ for the count on a coned block, and set

```math
 \Delta=X-\sum_j X_j,\qquad
 U= e a +\left(\sum_j\chi(T_j)-\chi(S)\right)h_0
     +\Delta+\sum_{\text{small }j}\big(X_j-b_{r_j}(T_j)\big).        \tag{11}
```

Use **the limiting discrete data of Theorem 2** to evaluate the right hand side defining $`U`$. This works because $`\Delta`$ depends just on fixed graph balls of the flags. Occurrences gained, lost or altered use an identified, added or removed vertex, or a seam vertex incident to a changed edge or face. An excursion of a connected template off the seam is contained in the ball of its size at one of the flags, increasing the radius by a fixed amount for incidence tests. A union of such balls, with all identifications specified, thus determines the difference. In the limit the different large flags' balls are disjoint before gluing. This description makes sense without sampling any full infinite map.

**Theorem 3.** Under the marked law of Theorem 2, $`Z_m`$ tends to $`Z`$ independently of all the limiting data there, with all mixed polynomial moments of the normalized vector and of the sizes and degree sums of fixed flag balls. Here the macroscopic sizes are observed as fractions; no moment assertion is made for unscaled total sizes of small blocks. In total variation the law of $`(X,\mathcal H_m)`$ is at distance $`o(1)`$ from

```math
                       (G_m(S)+U,\ P_m),                            \tag{12}
```

using independent inputs except for the dependence of $`U`$ on the limiting data. Indeed one may retain any fixed collection of the discrete observations just used. Moreover under the same law

```math
              \sup_y\left|m^{q/2}\Pr(X=y)
                              -\mathbb E g_m(y-U)\right|=o(1).       \tag{13}
```

One can replace $`U`$ by any representative of its class modulo $`\Lambda`$: a fixed translate in $`\Lambda`$ costs $`o(1)`$ in these approximations, and one can first truncate the discrete law. The possible offsets in (11) need not belong to $`\Lambda`$. For example the count of a specified positive-genus neighbourhood has zero Gaussian variance and may be positive under the tilted law.

**Proof.** The following argument justifies both the small-probability conditioning and the atom estimate. Before testing the flags, use at block sizes $`r_j`$ independent maps and independent uniform flags on each map as in §3. Sum with weights

```math
      \prod_j \rho^{r_j}\bar a_{T_j,r_j}(12r_j)^{b_j},               \tag{14}
```

still imposing (5) and $`r_j=2`$ for a forced triangle. For each forced block its exact directed prescription is imposed in the test; indeed the single flag in the tetrahedron suffices. The full weight in (14) is $`O(m^D)`$ by the same convolution bounds; after testing, the total is asymptotic to a strictly positive multiple of $`m^D`$. Thus errors can be controlled before conditioning. In particular all moment bounds for a fixed number of uniform ball observations carry over. The same holds for fixed moments of $`Z_m`$ since on legal outcomes

```math
            Z_m=\sum_j\sqrt{r_j/m}\,Z_{r_j}^{(j)}
                           +(\Delta+e\mu)/\sqrt m
```

and [U, Theorem 1] gives uniform moments in every piece. The local difference is polynomially bounded in the ball sizes and degree sums. Taking higher moments gives uniform integrability including for products.

Along a sequence of sizes on which the small sizes are fixed and the large ones have positive limiting fractions $`t_j`$, [I, Theorem 1] gives independent Gaussians on the large blocks in the limit. The ball experiments are asymptotically independent of these scores and of the high counts by the conditional empirical law of §3. Thus the standardized sum has the original covariance since $`\sum t_j=1`$, also conditionally on the fractions. This argument applies to the pretest sum: by §4 we may first bound all small sizes and stay away from zero in all large fractions, at arbitrarily small cost. The only failures of a fixed-radius description of the tests there are near coincidences of observations in large maps, of probability $`o(1)`$.

For total variation, [I] gives independent rounded vectors in the large pieces, by the very same conditional empirical argument with ball observations. The sum of their rounded lattice coordinates is within $`o(1)`$ in total variation of rounding the continuous sum. For instance reserve one size comparable to $`m`$ and condition on the continuous samples at all the others. Their rounding gives a bounded translation error, absorbed by the $`O(m^{-1/2})`$ translation bound for the reserved Gaussian density, before its final rounding. Replacing $`\sum_{\rm large}r_j`$ by $`m`$ in this Gaussian uses only a bounded alteration for fixed small sizes. The difference of the offsets, including the actual small scores and seam change, is precisely (11). The high counts superpose with probability $`1-o(1)`$: only a bounded-radius neighbourhood of the seam could affect the degree of a vertex or either pole of an affected pair with high codegree. The sizes and degrees in that neighbourhood are tight. The thresholds at the global size may be used by projection from the local thresholds, as large blocks have size at most $`m+e`$. In the possible case $`r_j>m`$, instead note that the unfilled piece loses its $`l`$ fan triangles per rim. To avoid any threshold-rounding issue in this bounded excess case we give a separate argument just below. The Poisson intensities at the global thresholds are linear in size, and their sum differs from that at $`m`$ by total mass $`o(1)`$ for a bounded discrepancy in total sizes. This proves (12) on truncation, and hence without truncation.

Here is one way to handle a threshold dropping by a level in the bounded excess case. For any fixed integer $`s\ge0`$, the invariant score and count laws at sizes $`m`$ and $`m+s`$ are coupled up to $`o(1)`$ total variation error by $`s`$ successive uniform face insertions of a degree-three vertex. Indeed the one-step output is biased by $`Y_3/\mathbb E Y_3`$, at distance $`o(1)`$ by the concentration of that degree; see [S, §1]. The local insertion does not affect high counts except with probability $`o(1)`$ by the ball bounds, and changes the score by a tight local amount. For the joint total variation statement with the score, the local correction at the independent face is asymptotically independent of both score and highs by [II, §9], in total variation. Each insertion increment belongs to $`a+\Lambda`$ with probability tending to one by the two typical coset assertions [I, (1)] and the coupling. Thus after subtracting $`a`$, the correction translates a rounded Gaussian within its lattice by a tight amount. This preserves the joint approximation in total variation. Repeating a bounded number of times proves the required assertion at the lower thresholds with the appropriate new centring.

Finally we justify (13), not just total variation. At **every** size vector of (14) a largest block has size at least $`m/c`$. On this block use the disjoint switch sites of [II, §9] for $`X`$, with unchanged collars thicker than the radii to be observed; take the finite set of generators there. The required linearly many sites exist except at exponentially small probability. A bounded number of flags block at most a bounded number of sites: keep unchanged the sites containing any such flags and use the unchanged collars at all others. Flags may be transported in the common exterior. Equivalently, condition on which sites contain an observation before allowing the remaining independent switches; equal sizes keep the flag measure unchanged. All joint observations, including whether the flags are too near, sign tests, legality, the seam correction, and any fixed ball data, are then constant on the smaller orbits. When testing whether balls coincide use their full union to a sufficiently large fixed radius. Everything in small blocks is untouched. Each remaining switch still translates $`X`$ by its prescribed lattice generator. As in [II, §9] this gives a per-atom bound $`O(m^{-q/2})`$ times the mass of the orbits under consideration, plus an exponentially small error on the full pretest law. This also applies to any union of classes of the total score modulo $`\Lambda`$.

Consequently all the truncations above are valid at the scaled atom bound, and we can omit exceptional cosets of the large blocks at that bound as well. For each fixed choice of the retained discrete data the limit on the specified translate of the lattice is now the local Gaussian density with the weight of that choice. Indeed in lattice coordinates the orbit characteristic functions on $`[-\pi,\pi]^q`$ are bounded by $`\exp(-c' m\|\theta\|^2)`$ on the good orbits by [II, §9]. Fourier inversion after scaling and the weak joint Gaussian limit just proved give the assertion by dominated convergence, uniformly in the lattice site. The same proof works with any fixed ball event retained in (13), weighting both sides. If $`q=0`$ this is the discrete assertion. Removing truncations gives (13). $`\square`$

## 6. Removing the mark

We prove Theorem 1 including the corresponding conditional conclusions of Theorem 3. The basic exponent comparison for any admissible network is

```math
                            D-A_S\le d-\tfrac54 H.                  \tag{15}
```

Indeed $`D`$ is the maximum, over an unforced choice $`i`$, of
$`\alpha_i+\sum_{j\ne i}\max(a_j,0)`$. Subtract this candidate minus $`A_S`$ from the right side of (15), and use (4). The result is

```math
           \tfrac32\beta+
                 \sum_{j\ne i}\min\{b_j-1+\tfrac54g_j,\tfrac32\}.    \tag{16}
```

Equality therefore requires a tree of incidences and that all but the indicated complementary component are single discs.

For $`d=1`$ equality says exactly that each aperture is its own block, all but one being filled by discs and the remaining one carrying the complementary topology $`T`$ of (2). On the sphere side, when all are discs, sum over the possible distinguished large blocks as in (9), not over a second choice of the same mark. Every such term has one factor $`c_T`$ times a positive rational, independent of $`T`$, in the numerator of (10): the factors for the other apertures are disc sums, and all signs are vacuous. Feasible $`T`$'s exist for every embedding: if a complementary piece joins multiple boundaries, connecting the holes adds tubes contributing handles or crosscaps in (4). More explicitly, for orientable $`\widehat P`$ in an orientable $`S`$ the genus difference is an even nonnegative integer; for a nonorientable $`\widehat P`$ the ambient surface must be nonorientable and the difference nonnegative. If $`\widehat P`$ is orientable but $`S`$ is not, difference zero would force only planar discs, impossible. These are exactly the conditions for a complement in (2). Conversely each term in the list can be achieved by a one-block choice on any free aperture and independent discs on the others. Its empty-profile coefficient is positive. This proves (3) at $`k=1`$.

For $`N^k`$ take the finite list of unions, identifying vertices across an ordered list of copies in every injective-compatible way. Record the induced order and side conditions on each copy. An edge demanded absent cannot already be required by the union, and any remaining absent pairs are forbidden in the two profile tests. If a face prescribed by a copy is possible, the specified side still forms a triangular aperture and that aperture must be filled by the face. This gives exactly a finite positive sum of networks with rational normalization, including for overlapping occurrences and repeated choices. One can use a deterministic naming for the union vertices via the first positions in the ordered list and mark a side on a fixed dart of each union component, dividing for the extra choices as in §2.

Every union component has $`h_i\ge h`$. Indeed take its capped regular neighbourhood and find within it a smaller neighbourhood of any contained copy. Cutting along the latter's boundary gives (4) on that closed surface. Equality $`h_i=h`$ requires discs all around it, hence also the same orientability of the capped neighbourhood. For $`d\ge2`$, (15) now gives $`O(m^{-2\zeta})`$, strictly smaller than the one-copy order. For $`d=1`$ only genus $`h`$ with the equality conditions of (16) can contribute, and the same complementary list (2) applies. This proves the moment constants $`u_k`$; they are positive by repeating an occurrence. All the rational parts are finite calculations by §3. In particular

```math
        \mathbb E\#\{(P_1,P_2):P_1,P_2\text{ disjoint copies}\}
                                      =O(m^{-2\zeta}),             \tag{17}
```

where disjoint means vertex-disjoint. This argument does not assume that touching a chain of other copies implies touching the first.

Let $`\mathbb P_*`$ denote the finite-size law weighted by $`N/\mathbb E N`$, with one occurrence distinguished. Under this law (17) makes a disjoint extra occurrence negligible. Every remaining copy is read in a fixed-radius graph ball around the distinguished one. Such balls have a limiting distribution by Theorem 2: the leading networks have just one large flag, and their finite fills and that flag's neighbourhood determine the ball after sewing. For all leading choices of $`T`$ the conditional law of these data is the same. In particular the number of copies visible there tends to a finite positive integer $`N_*`$ of universal law. This also proves moment convergence of the marked statistic, by the ratios of the moment estimates above and uniform integrability at each order.

The limiting law is computable without a tail-rate input. The finite fills can be listed individually and their total critical masses are the rational disc weights. For the large flag, one can enumerate finite complete-star observations of the required radius; their rational probabilities follow from [II, §9]. Indeed the within-rim test is determined by finitely many stars at this fixed radius, enlarged to at least two. Local completeness can be tested by the cyclic links; partial records may equivalently be enumerated as positive prescriptions with forbidden incidence data by [I, §1]. The total probability for the aperture is already given by (7). Increasing the lists until their normalized total exceeds $`1-\varepsilon`$ terminates. The constants $`c_T`$ cancel from this computation because the observation law is the same in every leading topology.

For a bounded observable $`f`$ on the map with a uniform mark we have

```math
 \mathbb E[\,\mathbf1_{\{N>0\}} f\,]=
               \mathbb E N\ \mathbb E_*[f/N].                       \tag{18}
```

The left side means zero when no mark is available. This proves the rest of (3) and the asserted topology and intersection properties, since $`\mathbb E(1/N_*)>0`$. It proves the same moment convergence for the conditional law. The finite weighting correction is essential when the cluster size is not constant.

**Corollary 4 (conditional version of Theorem 3).** In Theorem 1 under marked sampling, use for (11) the leading choices just described. Under conditioning on $`N>0`$ and then marking uniformly, bias this limiting discrete law by $`(1/N_*)/\mathbb E(1/N_*)`$. Then the Gaussian, mixed moment, total variation and scaled atom conclusions of Theorem 3 hold, also retaining $`N`$ and using its corresponding limiting count. The distribution of the correction in (11), relative to $`b_m(S)`$, is independent of $`S`$ in both cases.

Indeed in the one-large-block case (11) reduces to

```math
           e a + h h_0+\Delta+
                   \sum_{\text{small }j}(X_j-r_j a),
```

using $`\chi(T)-\chi(S)=h`$. The other factors are local. Nonleading networks are negligible even for scaled atoms by the largest-block switch bound. The same holds for the error of reading $`N`$ in the marked ball: count disjoint pairs in (17) at a specified atom of $`X`$, gaining the further factor $`O(m^{-q/2})`$ by the proof of Theorem 3 for each network. Thus the scaled-atom proof applies with the bounded weighting in (18) and with the observed count. Ordinary mixed moments, including with $`N`$, use the higher moment bounds and Hölder's inequality.

## 7. Two complete graphs

Here count vertex sets spanning the indicated clique. We show that on any nonorientable $`S`$,

```math
       \Pr(K_6\subseteq M_m)\sim
            \frac{2^{14}}{3^{15}}\,L_S(\mathbb{RP}^2)m^{-1/4}.        \tag{19}
```

Here $`M_m`$ denotes the random map; in $`L_S`$ we indicate the capped neighbourhood instead of the full $`P`$. In particular on $`\mathbb{RP}^2`$ the constant is

```math
                    \frac{2^{12}}{3^{15}}\,
                 \frac{\Gamma(3/4)(2/3)^{3/4}}{\sqrt\pi}.
```

On every $`S`$ admitting a torus summand,

```math
       \Pr(K_7\subseteq M_m)\sim
                  \frac{2^{19}}{3^{21}}\,L_S(\mathbb T^2)m^{-3/2}.   \tag{20}
```

Each conditional count tends to one, with all moments. Thus a handle and a crosscap have very different costs even in the same ambient surface.

For $`K_6`$, at most ten apertures are possible by total length 30, requiring Euler genus at least one. Equality makes every aperture triangular and caps to a projective triangulation. To count these labelled triangulations, fix the undirected link cycle of a distinguished vertex $`\infty`$, writing its other vertices cyclically modulo 5. Of the other five faces each has at least one cycle edge, since the complementary graph is another five-cycle. Their total number of cycle edges is five, so each has just one. The face on $`i,i+1`$ must be $`i,i+1,i+3`$. These lists give cycles as all vertex links, hence the required triangulation. There are twelve labelled lists, one isomorphism type with automorphism order 60. A second $`K_6`$ on the projective plane is impossible: if it uses an interior vertex of an aperture disc of the first, all its vertices lie in that closed disc by adjacency, contradicting planarity. The interiors of the ten polygon fillings are disjoint and they glue freely.

For $`K_7`$ the length bound gives fourteen apertures, hence Euler genus at least two. In equality fix the six-cycle of $`\infty`$ similarly, numbering modulo 6. Eight faces remain and have six cycle incidences. Only two triples without cycle edges are possible, the two parity triples. Both must occur, and the other six have exactly one cycle edge each. On $`i,i+1`$ the third vertex must be $`i+3`$ or $`i+4`$; let $`f_i=1`$ in the first case and 0 in the second. Each edge $`j,j+2`$ has one further face beyond the parity triple, giving $`f_{j-1}=f_{j+2}`$. The antipodal edge at $`i`$ gives

```math
                    f_i+f_{i+3}+2-f_{i-1}-f_{i+2}=2 .
```

Thus $`f_i`$ is constant. Reversal exchanges the choices. In the first choice the link at zero is $`\infty,1,3,4,2,5`$, cyclically, and the translates give all the others. Orient the six faces at infinity consistently, the next six by the orders $`(i,i+1,i+3)`$ opposite them along cycle edges, and the parity triangles to cancel the remaining edges of step two. This gives a torus and not a Klein bottle. There are $`60\cdot2`$ labelled lists and automorphism order 42. As before, on that minimal surface at most one $`K_7`$ occurs.

For both calculations write $`l=10`$ or 14 for the number of faces of the minimal triangulation, $`a=60`$ or 42 for its automorphism order. The simple triangle series by interior vertices is

```math
   A(z)=\sum_{j\ge0}\frac{6(4j+1)!}{j!(3j+3)!}z^j,\qquad
   A(\rho)=32/27,\qquad
   \rho^j[z^j]A(z)\sim
                  \frac89\sqrt{\frac{2}{3\pi}}\,j^{-5/2},
```

by Tutte's formula in [Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3) after dividing by $`j!`$, or [Common-neighbour extremes, §2](common-neighbour-extremes.md). On the minimal surface the exact unrooted numerator with a marked vertex set is

```math
                         [z^m]\ z^{l/2}A(z)^l/a .
```

This uses the group action on independent numbered disc fillings, with inverse stabilizer weights; no generic asymmetry assumption is needed. By the summable convolution in (9), division of the leading numerator coefficient after critical normalization by $`c_{\mathbb S^2}`$ gives

```math
             u_1=\frac{l}{a}\rho^{l/2}(32/27)^{l-1}
                               \frac{8\cdot128}{9}.
```

On the minimal surface the cluster consists of one occurrence. Theorem 1 transports this fact, and the same $`u_1`$, to every surface in the respective assertion. Higher-genus neighbourhoods are negligible to all fixed moment orders by (15), or by applying Theorem 1 to each of their finitely many types and using Hölder on conditional moments. This proves (19) and (20). $`\square`$
