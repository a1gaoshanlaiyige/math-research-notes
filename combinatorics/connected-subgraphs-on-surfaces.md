# Every connected subgraph in simple triangulations
## Nonsimple boundary walks, a computable lattice and a local central limit theorem

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**Part I** · [Part II, §§7–9: effective support, high marks and roots](effective-lattice-for-connected-subgraphs.md)

**中文导读。** 在一张随机的简单三角剖分里，任取有限个连通图，数它们各自出现多少次。图里可以有桥、割点，图案的边界可以多次经过同一个顶点，也允许不同的副本恰好重叠在最难处理的位置。即便只数一条两步路，所求的量也是所有顶点度数的二次函数，不是有限个面能看完的。本文给出联合高斯极限，算出真正的格点步长，并在任意固定闭曲面上得到格点概率。核心是在切开同一个顶点之后，既要禁止不同切口指向同一个内部邻点，又不能枚举无穷多个邻点。把这些禁配压成一串串四边形，临界时每多一格，连容斥的绝对质量也只乘 $`13/27`$。另一个变化是格点余数可能记住曲面的欧拉示性数。

## 1. Results

Consider uniform flag-rooted simplicial triangulations of any fixed closed connected surface $`S`$, with $`2m`$ faces. A flag is a face, a side, and an endpoint of the side. As in [Overlapping patterns](overlapping-patterns-on-surfaces.md), denoted by [O], invariant statistics have the inverse-automorphism law, equivalently the uniform vertex-labelled law with labels forgotten. We may on an orientable surface give the map a uniform orientation, and read that orientation. Otherwise we do not distinguish a global side.

A **template** is a finite nonempty connected simple graph with named vertices. Count injective embeddings as subgraphs, once per vertex assignment. Optionally prescribe any of:

* the embedding of a small regular neighbourhood up to homeomorphism respecting the graph, with orientation if used; in particular cyclic orders restricted to displayed edges and their relative sides;
* selected triangular regions of that neighbourhood's boundary walks that must be actual faces, on the indicated sides;
* incidences or nonincidences among the displayed vertices, edges and faces.

Here the last option consists of finite Boolean tests of edges, faces and the preceding local order data. It includes induced copies. Expand into finite linear combinations by inclusion-exclusion: inserting an edge between displayed vertices does not disconnect the graph. There is no test of the topology of a complementary region. An unmarked image convention is obtained by division by the finite symmetry order. Arbitrary overlaps are allowed. This class includes [O]'s finite scores: list the complete incidence data in a window, enforcing the closed internal adjacencies by its prescribed faces. It also includes any fixed **polynomial** in the degree summed over the vertices, by counting stars.

Let $`X`$ be a vector of finite rational linear combinations of such counts, valued in a fixed rational grid. The marks $`\mathcal M_m`$ below are the full logarithmic high-degree and high-codegree processes of [Gaussian degree vectors, Theorem 2](gaussian-degree-vectors.md), denoted by [G]; they may retain the ordered sectors and gaps of every high good pair. Write $`P_m`$ for their independent marked Poisson model. We also refer to [C](common-neighbour-extremes.md), [D](degree-extremes-on-surfaces.md) for the high-pair and degree estimates, respectively, and [S](simple-counts-and-short-cycles.md) for the fixed-length essential cycle probability.

**Theorem 1.** The following data, independent of $`S`$, are computable by finite rational operations: vectors $`\mu,a,h_0`$, a positive semidefinite matrix $`\Sigma`$ and a lattice $`\Lambda`$, all rational. Put $`L=\operatorname{span}_{\mathbb R}\Lambda,\ r=\dim L`$. Then

```math
 \begin{gathered}
 \mathbb E X=m\mu+o(\sqrt m),\qquad
 Z=(X-m\mu)/\sqrt m\ \Longrightarrow\ N(0,\Sigma),\\
 \operatorname{im}\Sigma=L,\quad \mu-a\in L,\qquad
 \Pr(X\notin b_m+\Lambda)=O_S(m^{-1/4}),\quad b_m=ma+\chi(S)h_0 .
                                                                    \tag{1}
 \end{gathered}
```

In particular a direction of zero Gaussian variance is deterministic up to an event of the displayed small probability. In a lattice basis matrix $`B_0`$ with left inverse $`D_0`$ put $`V=D_0\Sigma D_0^{\mathsf T},\ u=D_0(\mu-a)`$, and set

```math
 g_m(b_m+B_0j)=\phi_V((j-mu)/\sqrt m),\quad j\in\mathbb Z^r,\qquad
 g_m(y)=0\quad(y\notin b_m+\Lambda).
```

Use the centred normal density, equal to one in dimension zero. Then

```math
 \sup_y|m^{r/2}\Pr(X=y)-g_m(y)|\longrightarrow0.                     \tag{2}
```

In total variation the joint law of $`(X,\mathcal M_m)`$ is at distance $`o(1)`$ from the independent product of

```math
                   b_m+B_0\,\operatorname{round}(mu+\sqrt m\,N(0,V))
                                                                    \tag{3}
```

and $`P_m`$; rounding is coordinatewise. We use $`\Sigma`$ for the covariance of the limiting law.

**Theorem 2 (root convention).** One may exclude occurrences in which a distinguished uniform face is one of the prescribed faces. More generally subtract any fixed grid-valued function $`J`$ of the rooted graph ball of fixed radius, recording full stars up to that radius. Use an independent uniform flag given the triangulation with its orientation if present, and use separate auxiliary randomness for the high marks. Then $`J`$ has a limiting discrete law $`\pi`$ given by the rooted ball probabilities of §9. Formula (2) for $`X-J`$ uses

```math
                             \sum_j \pi(j) g_m(y+j),                \tag{4}
```

and (3) uses subtraction of an independent variable of law $`\pi`$. In particular the same Gaussian weak limit holds. The extra discrete shift matters for a proper sublattice.

For the combinatorial problem compare [Drmota–Hainzl, Definition 4](https://drops.dagstuhl.de/storage/00lipics/lipics-vol381-aofa2026/LIPIcs.AofA.2026.17/LIPIcs.AofA.2026.17.pdf#page=9), [Theorem 7 and §4](https://drops.dagstuhl.de/storage/00lipics/lipics-vol381-aofa2026/LIPIcs.AofA.2026.17/LIPIcs.AofA.2026.17.pdf#page=13), and the discussion in [Hainzl, §5](https://arxiv.org/pdf/2603.19485#page=20). In a simple planar triangulation a fixed plane near-triangulation is specified by its incidence data and by requiring its non-root faces, with the ambient root face outside those faces. The completion in the root region is unrestricted subject to simplicity. Thus the Gaussian assertion holds without a restriction on self-intersection or simplicity of the boundary walk. The pattern itself must be embeddable; loops or multiple edges give zero under subgraph inclusion. Symmetry factors and orientation must use the chosen occurrence convention; the ambient edge count is $`3m`$. This is not an extension of any general perturbation theorem for functional equations. The cited §4 reports related work in progress.

For example let $`W`$ count two-edge paths up to reversal. Then

```math
 W=\sum_v\binom{\deg v}{2},\qquad
 \mu_W=81/4,\quad \Sigma_{Y_3,W}=81/64,\quad
                      \Lambda_W=\mathbb Z .
```

Here $`Y_3`$ is the number of degree-three vertices. We verify these claims below. At the opposite extreme, the single-vertex count $`m+\chi(S)`$ illustrates the topological shift in (1).

We give the extension of [O] in detail where unbounded valence, boundary repetitions and effective lattice determination enter. No limit in the theorem is obtained by simply increasing a fixed radius in the dual graph.

## 2. Opening a vertex more than once

We use the analytic notation of [G, §1] and [O, §§2–5]. Briefly, $`a_m`$ is the mass on $`S`$, retaining an ordered cap on the sphere; $`\rho=27/256,\ c=\sqrt z`$. Numbered simple polygons of length $`i`$ have series $`D_i(c)`$ by number of triangles, $`b_i(z)=c^i D_i(c)`$ by half the number of triangles after coning. Use $`D_2=1`$. The one-star quantities are

```math
 \begin{split}
  J_k&=2kY_k,\qquad A_k(m;f)=\mathbb E_m[J_k f]\cdot
       \begin{cases}1-k/(2m)& S\text{ a sphere},\\1&\text{otherwise};\end{cases}\\
 B(w,z)&=\sum_{i\ge2} b_i(z)w^{i-2},\quad
 K=1-(1+b_3/z)w+2w^2B,\quad F=12B/K=\sum_{k\ge3} F_k(z)w^{k-3}.
 \end{split}
```

Unspecified $`z`$ means evaluation at $`\rho`$. The cap correction excludes the marked vertex from the cap for a test independent of the cap. We recall [G, (3)–(5)]:

```math
 \begin{gathered}
 \mathbb E\sum_{\deg v\ge j}\deg v\ll_S m e^{-.020 j},\quad
 \mathbb E|J_k-mF_k|\ll_S \sqrt m\,P(m)\quad(k\le201\log m),\\
 \rho^s[z^s]b_i\ll (1+i)^C (3/4)^i(1+s)^{-5/2},\qquad
 \sum_{s>J,\ r=m-s}
     \rho^{-s}\frac{r a_r}{a_m}(1+s)^{-5/2}
           \ll_S mJ^{-3/2}+\log(m+1).
                                                                       \tag{5}
 \end{gathered}
```

Here $`P(t)`$ denotes a possibly varying polylogarithm in $`2+t`$.

**Polynomial local costs.** In a map of maximum valence $`\Delta`$, there are at most $`(1+\Delta)^C`$ occurrences of a fixed connected graph touching any one specified vertex, by extending along a spanning tree. Globally one can charge an embedding to its highest-degree vertex, with a fixed tie rule, giving the bound $`C\sum_v(1+\deg v)^C`$ since all displayed degrees are at most the charged degree. These estimates include counting incidences with a choice of edges even in a map with parallel edges: allow a further degree factor for each edge. Any fixed power of the number of such rooted extensions, summed over the possible root vertices, obeys the same bound with a different $`C`$, by taking the connected union. This also bounds walks of fixed length, the size of fixed-radius graph balls with local degrees, and all fixed moments of those quantities at a uniform flag. Thus (5) gives uniform bounds for every fixed moment of $`X/m`$ and of all these local costs. The event $`\Delta>\log^2m`$ is negligible to every polynomial order.

For a template $`P`$ we first use positive prescriptions, i.e. named edges, specified local orders and some required triangular faces. Treat a single vertex and a single edge directly by Euler and edge counts. Otherwise every boundary walk of a plane embedding has length at least three, since a length-two one would traverse a single bridge in both directions with both endpoints leaves.

Except for marks of expected number at most $`P(m)`$, all cycles in $`P`$ are null homotopic. Indeed such exceptions meet a bounded length simple essential circuit, and we use [C, §4; D, §2] and the degree bound. On the sphere one can also exclude occurrences using the cap as a prescribed face at this cost. As in [G, §4], the remaining marks have a planar regular neighbourhood. Exactly one complementary side carries the topology, or on the sphere the cap; call it active. Consider the finitely many admissible planar orders. Cut along the marked graph and separate the different visits in each facial walk. The result is a list of polygons: simple abstract circles of **terminals**, each terminal bearing its original vertex label. Two different terminals can bear the same label. A bridge gives two boundary sides. A prescribed triangular face is its own ordinary filling with one triangle. Fill each other ordinary polygon by a numbered simple disc. The active piece is counted by placing a cone of degree its perimeter on the cut boundary, with the cone point off the cap. All these individual pieces from an actual triangulation are simple. For example occurrences of the same bridge do not give parallel sides after splitting into visits, as the perimeter is at least three.

For normalization, mark an orientation of the planar neighbourhood, divide by two, and sum all compatible plane embeddings of the named graph. Even if both neighbourhood orientations give identical cyclic lists there is no factor of two in the list: the directed traversal of an aperture encodes the chosen side. On an orientable map with oriented testing use the ambient orientation instead, with no auxiliary choice, and the directed mark on the retained cone now has prescribed handedness, costing $`1/2`$ of $`J_k`$ as in [O, §2]. This gives the same normalization. More explicitly a chosen dart of the initial graph and the side on its left determine a flag, killing all automorphisms; the boundary dart of the active piece is deterministically specified by the lists (e.g. lexicographically first directed traversal there). The prescribed direction propagates on every numbered disc. For an unrooted spherical calculation with **all** polygons ordinary divide by two for the auxiliary orientation, or average the two ambient orientations by the same factor. No cap appears in that calculation.

Sewing the pieces back gives a simple map exactly under the following tests, apart from the sphere made of two copies of a single triangle:

1. Chords between terminals join different labels not adjacent in the original graph, and all such added label pairs are different over all pieces.
2. An interior vertex of a piece is never joined to two terminals bearing the same label.

Indeed the graph edges are restored as single edges in the assigned order. Every further edge is tested if it could become a loop or duplicate. With no edge conflict a repeated triangular face would use both sides of all of its edges, exhausting the sphere. The two-face sphere, possible only in bounded size, will always be subtracted in all-ordinary computations.

The second test cannot be treated by a bounded list of chord conditions. Its exact resummation is next.

## 3. The signed skeleton of a polygon

Start by choosing the **exact** sets of all terminal chords, satisfying test 1. In one ordinary polygon of perimeter $`l`$ do inclusion-exclusion over the bad pairs in test 2. For each interior vertex involved in a selected pair, keep all the legs to terminals used by its selected pairs. Call it a hub. A hub with terminal set $`A`$ has the integer weight

```math
 \zeta(A)=\sum_{E}(-1)^{|E|},
```

where $`E`$ runs through sets of equal-label pairs in $`A`$ covering all of $`A`$. In particular a two-leg hub needs equal labels and has weight $`-1`$. Extra unselected incidences may still occur. This is inclusion-exclusion on an actual simple polygon filling; it does not require numbering the hubs.

Draw the terminal cycle, the chosen chords and all the selected stars. This is the skeleton. It is two-connected since each hub joins at least two distinct terminals. Its inner regions have simple boundary. Fill each region independently with the **only** extra restriction that no chord joining two terminals may be used. Thus the original prescribed chords are exact. To see why no other conflicts arise, if one endpoint is a hub, deleting both endpoints leaves the skeleton connected: the surviving terminals are connected and every other hub still has a neighbour there. Two parallel arcs in different regions, or one arc duplicating an existing skeleton edge, would separate the two nonempty arcs of intermediate vertices of one of the region boundaries, a contradiction. This uses the Jordan curve of the two arcs, disjoint from the rest of the skeleton off its endpoints. A region internal vertex belongs only to that region. The same proof works when gluing an active piece with a planar skeleton, provided the relevant separating arcs are in a disc. We give the precise treatment of the active case below.

If $`v_R`$ is the number of terminals of region $`R`$, then

```math
 \sum_R(v_R-2)=l-2-\sum_A(|A|-2),                                 \tag{6}
```

counting a term for every hub. Indeed start at the terminal polygon, add chords and then stars in their regions; a star of degree $`d`$ adds $`d`$ terminal visits and $`d-1`$ regions. Each inner region has at least two terminals and length at most $`2l`$, since no two hubs are joined.

There are boundedly many hubs of degree greater than two, boundedly many regions having more than two terminals, and boundedly many regions incident to a high hub or a terminal-terminal edge. The remaining regions are **ordinary ladder squares**, alternating two terminals and two binary hubs. Their links in the graph of binary hubs give disjoint paths: link two hubs when they bound such a square. Along a path the same two terminals occur, and the paths of length two between those terminals are linearly ordered in the disc starting at one of the two boundary arcs. Each square occupies the interval between two consecutive paths. There is consequently no cyclic run. Contract each maximal run to one of its binary hubs by suppressing these intervals. The non-square regions keep their perimeters and types: a remaining region cannot touch both extreme paths of a nonempty run since either path separates the disc. Each remaining binary hub meets a bounded exceptional region, so the reduced list is finite. It can be enumerated by the bound (6) and planar orders. Expansion consists exactly of independently inserting $`t\ge0`$ squares into each of those paths, adding $`t`$ binary hubs and hence a sign $`(-1)^t`$. Keep the first hub in the indicated linear order to make this canonical. The terminal order pins the skeleton, including its unnamed hubs.

In any resulting region forbid the additional terminal chords by **finite** inclusion-exclusion over those diagonals. For noncrossing selections, split into ordinary polygons, with one active region if applicable; a chosen chord is sewn back as one edge, not as two. In an ordinary ladder square only one diagonal is forbidden. Its signed filling series and an absolute majorant are respectively

```math
          D_4-D_3^2,\qquad D_4+D_3^2.
```

The absolute majorant at $`c=\sqrt\rho`$ is $`1/3+4/27=13/27`$ by [D, (8)]. This strict inequality to one is crucial. It holds before any cancellation with the sign of a hub.

### The active piece and the cost of nonplanar arcs

In a coned active polygon with simple boundary call a path of one or two edges between different terminals short if its interior is off the boundary. Test it by closing through the cone point. If some test is essential, the mark is on an essential cycle of length at most four. For a fixed perimeter the expected number of such directed marks is at most $`P(m)`$ by [C, §4]. Ignore such active inputs before expanding the first inclusion-exclusion, with the error estimated just below. On all remaining inputs, the selected skeleton is planar with one active inner region. In fact the fan at the cone point together with the skeleton has trivial image on fundamental groups: the fan contracts, each additional chord adds its test, and each star's other legs add their tests relative to the first leg. Thus the regular-neighbourhood argument of §2 applies. On removing the fan the terminal cycle is the outside, with the topology or cap in just one inner region.

For this cut, a potential duplication involving a hub is still impossible. Even on a nonsphere one could draw the two offending arcs separately in their prescribed regions of the **planar drawing of the skeleton**; it is not necessary to realize their homotopy classes. This gives the same separating-pair contradiction. The enumeration after the cut uses all ordinary regions and one active region subject to the no-extra-terminal-chord rules. Removing the initial short-path restriction from these products costs only an error at the new active cone. Indeed its exterior is unchanged. The rest of that first coned surface has been exchanged for a disc. If one of the original short tests is essential, it has an excursion in the new exterior, between rim points, which is essential when closed through the new apex: otherwise contract every excursion into the replacement disc, then contract the resulting walk. An excursion uses at most two edges. This gives a short essential cycle at the new apex. We do this estimate with genuine individual fillings still having no extra terminal chords, so the surface on which the original test is read really is the same simple coned surface. Then, in the second inclusion-exclusion for absent extra chords, all essential selected diagonals are also charged **before** splitting that region, at the current cone. The nonessential selected diagonals split by the ordinary polygon rule with one active child, as in [O, §2]. Distinct child interiors are disjoint, and different regions of a diagonal dissection share at most a vertex or one side, so gluing those children recovers a simple parent.

Here is the summability argument that permits all these errors. A term $`\tau`$ in the final expansion has a retained coned rim of length $`k=k_\tau`$, ordinary numbered polygons of lengths $`i_1,\ldots,i_t`$, and possibly some prescribed triangular faces of total number $`f_0`$ not included in these polygons. Denote its signed multiplicity by $`\varepsilon_\tau`$, including normalization and the hub weights. Then the series for the shift $`s=m-r`$ to the retained coned size $`r`$ is

```math
        H_\tau(z)= z^{(f_0-k-\sum i_j)/2}\prod_{j=1}^t b_{i_j}(z).
                                                                    \tag{7}
```

The exponents are integral by parity of all boundary lengths. All rims are bounded in terms of the template; the number of rims need not be. Shifts are bounded below. Distinguishing one active region in a ladder costs at most a linear factor in its length; one can simply mark that square and sum the two residual runs independently.

For every fixed $`A`$,

```math
         \sum_\tau |\varepsilon_\tau|(1+t)^A
                       \rho^s[z^s]H_\tau\ll_A (1+|s|)^{-5/2}.         \tag{8}
```

The same bound with another $`P(1+|s|)`$ on the right holds if one weights by any fixed moment of the largest valence in the ordinary coned pieces. To prove (8), group the bounded exceptional regions and each unmarked regular square as individual factors in the convolution of **actual face numbers**. Use (5) for fixed perimeters. For a regular square the total critical mass of its two unsigned choices is $`13/27`$. If there are $`N`$ factors, one contributes at least a $`1/N`$ fraction of the total face count. Use its pointwise bound and the total critical weights of the others, and sum over the possible distinguished factor. The polynomial loss in $`N`$ is absorbed by geometric decay since there are boundedly many runs, hence only polynomially many allocations of a fixed total length. A valence moment in one of the coned polygons costs at most a polylogarithm in that polygon's size at the coefficient bound: root an unrooted sphere at its indicated cone using at most $`12r`$ choices at size $`r`$, then use (5) and the spherical rooted count $`O(\rho^{-r}(1+r)^{-5/2})`$. Sum the choice of that polygon. This proves both assertions. At intermediate stages before further chord expansions use $`D_4`$ as a majorant in an untreated regular square; before any expansion there are just boundedly many polygons. The same estimates apply, including the version with all polygons ordinary and no factor $`z^{-k/2}`$.

In particular in any short-test error estimate the shifts $`s>J=\lfloor m^{2/5}\rfloor`$ have total absolute marked mass $`O(m^{2/5}+\log m)`$, by (5), before any further splitting. On the other shifts the critical ratios $`a_{m-s}/(a_m\rho^s)`$ are bounded by [G, (4)] and the polylogarithmic essential-cycle costs at the current cone remain polylogarithmic after summation by (8). This proves the $`o(\sqrt m)`$ error assertions for bounded tests. All estimates apply also if several ordinary polygons have been expanded first. One may count at fixed size before rearranging terms; all sums there are finite.

## 4. Marked laws and the comparison with a cone

Write $`X_P`$ for one template count. Test by a bounded Lipschitz function $`f`$ of any fixed list of the counts centred and divided by $`\sqrt m`$, always using the same full-size centring and denominator even on smaller maps. Use different fixed centring per unit size if necessary. In signed terms read the test on the completely sewn map. During inclusion-exclusion, distinct map-edge incidences are retained even if their endpoints coincide after identifying visits. Extend the count to this map by vertex injections with a choice of the indicated edge incidences, using the same local orders and required faces. Ignore loops as images of template edges. For a linear combination use its specified expansion. This gives a function even on invalid outputs and it is independent of which stars or chords were selected in the expansions: on sewing, a cut arc becomes its one original edge. Thus the inclusion-exclusions with this test are literal. The count agrees on valid outputs and no assertion about the law of an invalid output is needed.

On replacing the test by its value on the retained coned map, the expression is

```math
       \sum_\tau\varepsilon_\tau
         \sum_s [z^s]H_\tau(z)\frac{a_{m-s}}{a_m}A_{k_\tau}(m-s;f).
                                                                    \tag{9}
```

In the oriented case the $`1/2`$ of §2 is valid for this invariant test; for the change back to the marked map use the indicated direction relative to its orientation.

We record precise change bounds. Let $`\Delta X`$ be the glued score minus the score on the retained cone. Only three kinds of contributions need be counted: those wholly in new pieces, those using the seam, and those affected by deleting the old fan or identifying its vertices. A seam is the collection of the boundary vertices and edges at which the pieces are joined. In the present surgery the number of seam vertices, counted with repetitions, is $`O(t+1)`$. Any occurrence not meeting them or the removed or added part is unchanged. For an old vertex identification, every lost injective assignment must also have used such a vertex. In particular if all input degrees are at most $`\log^2 m`$, the absolute change is at most

```math
                C(1+|s|)(1+t)^C P(m).
```

Indeed $`O(1+|s|)`$ new faces occur, and the maximum degree after sewing is bounded by the sum of the input maximum degrees plus the template size. The same argument before taking maxima gives

```math
 \|\Delta X\|\ \le\
   C(1+|s|)(1+t)^C(1+\Delta_{\rm ord})^C(1+Q_o),                   \tag{10}
```

where $`\Delta_{\rm ord}`$ is the largest ordinary valence and $`Q_o`$ is a fixed polynomial in the size and degree sum of a fixed graph ball at the retained cone point $`o`$, taken large enough for the templates. Use a spanning tree, observing that all retained excursions of a connected template meeting the seam are within that ball. In (10) the same bounds hold for any fixed number of additional powers of the local degree factors by increasing $`C`$. By §2 the sums of all fixed moments of $`Q_o`$ over directed cone marks have expectations $`O(r)`$ at retained size $`r`$.

At fixed shift the change in the tested argument therefore has mean $`O(m^{-1/2})`$ on normalized marks. At bounded size distance the expectations of the tests differ by $`o(1)`$: compare sizes by a uniform degree-three insertion and the bias $`Y_3/\mathbb E Y_3`$ in [G, §2]. Use (5) for the bias, and the polynomial local cost for the increment. Combining (5), (8)–(10) and the large-shift bound gives

```math
 \frac1m\mathbb E[X_P f]=\mu_P\mathbb E f+o(1),
       \qquad \mu_P=\sum_\tau\varepsilon_\tau H_\tau F_{k_\tau}.
                                                                   \tag{11}
```

For instance, one can first discard shifts above a large fixed constant at cost bounded, after normalization, by $`O(J_0^{-3/2}+\log(m+1)/m)`$ with cutoff $`J_0`$, then pass to the limit at each fixed shift. The constants are universal. The first two moments of $`X_P/m`$ converge to $`\mu_P,\mu_P^2`$ by (11) using a clipped linear test and uniform integrability from §2. This argument applies to any fixed additional connected templates.

Here is a useful observation about localized changes, used repeatedly below. For fixed combinatorial surgery data and fixed ordinary pieces, summing an increment at the retained cone is a finite linear combination of connected counts on the retained map. Adjoin the entire cone fan to the portion of a counted template in that map. Every component of this portion meets the fan: otherwise the occurrence would be unaffected and would have cancelled, or would lie wholly elsewhere. Isolated prescribed vertices on the rim are allowed. List the finitely many identifications with the fan, including which of several preimages of a repeated vertex each incident edge uses. Require all necessary distinctness before or after the identification as appropriate. Retained incidences, positions in the cyclic orders, and sides are decided by the recorded regular neighbourhood of this union. Extra terminal edges or incidences, if needed, are finite Boolean tests. A term with no retained part uses just the cone mark. The same argument works on an ordinary polygon by adjoining its cone fan. One can also use a face or a pair of faces as the fixed anchor for an insertion or flip. Legality of a flip is a bounded adjacency test on the four vertices. In all cases one is listing embeddings, not exploring the ambient neighbourhood by a bounded number of steps around a link.

The off-cap restriction on the sphere changes such fixed localized sums by $`O(P(m))`$ in mean, since the cap has only three vertices. Thus (11) also computes the tested means of all these increments. In particular if $`\widehat\alpha`$ is the conditional mean increment of $`X`$ on a uniform face insertion, then

```math
                    \widehat\alpha\to\alpha\quad\text{in }L^2        \tag{12}
```

with computable $`\alpha`$: sum the localized counts and divide by the $`2m`$ faces.

## 5. Gaussian comparison

Include $`Y_3`$ among the coordinates. For bounded $`C^2`$ tests with bounded derivatives let $`G_m=\mathbb E\nabla f(Z)`$, and use

```math
 U_j=(A_j(m;f)-m F_j\mathbb E f)/\sqrt m,\qquad
 \xi=U_3/(12\rho)-\alpha\cdot G_m .
```

We verify that [O, (7)–(11)] apply with our new signed terms. Here $`C`$ as a series denotes exactly the vector increment series of [O, §3], after minus before for the legal flip, the two positive blocked gluings, and the negative old-corner gluings, with the weights and placements of [G, (6)]. For each change use (11) for the retained marked law, and sum over the actual ordinary polygons at their given critical weights. Use $`C_3=0`$. With series starting at index three, and prime denoting the $`z`$-derivative before critical evaluation, the resulting identities are

```math
 \begin{split}
 U&= F\,\alpha\cdot G_m+\rho F'\xi+K^{-1}C\cdot G_m+o_{\ell^1}(1),\\
 \xi&=v\cdot G_m+o(1),\qquad
 v=-\tfrac54(\alpha+\mathcal L(K^{-1}C)),\quad
 \mathcal L U=\sum_{j\ge3}U_j/(2j).
 \end{split}                                                        \tag{13}
```

We spell out the estimates affected by unbounded degrees.

* The exact unit-shift identity in [O, §3] still holds. Outside negligible exceptions all graph-local insertion costs are $`P(m)`$; on the exceptions use a polynomial bound. Thus the changes of the test and its gradient are $`O(P(m)/\sqrt m)`$. The replacement of $`J_k`$ by $`r F_k`$ in the bias or linear term costs $`P(m)`$ by (5) and [G, (4)], and (12) adds at most $`O(\epsilon_m\sqrt m F_k)`$ in the linear term, where $`\epsilon_m=o(1)`$ uniformly at distances $`\le J+O(1)`$ with $`J=\lfloor m^{2/5}\rfloor`$. Hence the size transport of [O, §3] has the same error $`O(P(m)(1+|s|)^2+\epsilon_m\sqrt m |s| F_k)`$ for shifts from bounded negative values up to $`J`$. Summing with (8) proves that the inner sum of (9) is $`H_\tau A_k(m;f)+\sqrt m\,\rho H_\tau' F_k\xi`$ up to total $`o(\sqrt m)`$ error in absolute weighted sum. As in [G, §3] the missing derivative tail is $`O(P(m)\sqrt{m/J})`$. The same transport holds for the fixed peeling weights $`b_i,b_i/z`$ with summable errors over all output levels up to $`200\log m`$.
* In the peeling comparisons [G, (6)], bound the increments as in (10) with one ordinary piece, allowing a polynomial in the two rim lengths. Those lengths need not be fixed. The normalized retained marked moments with $`Q_o`$ are $`O(\theta^k)`$ for some $`\theta<1`$ at rim $`k`$, by Cauchy–Schwarz on the directed flags, §2 and (5). For discarded rim $`i`$, weight the coefficient of $`b_i`$ or $`b_i/z`$ at shift $`s`$ by any fixed power of the maximum degree. The bound becomes $`O((1+i)^C\theta^i(1+s)^{-5/2}P(s))`$, enlarging $`\theta<1`$: above $`\log^2(s+2)`$ use the negligible tail on all rooted spheres of the given size, and combine with the unweighted exponential bound in (5) by Cauchy–Schwarz. These estimates also cover the flip with no discarded piece. Thus (10) gives an absolutely summable first-moment bound in all three indices after normalization by $`m`$. The Taylor remainder after division by $`\sqrt m`$ sums to $`O(P(m)(1+\sqrt J)/\sqrt m)`$ on the retained shifts, by the squared version of (10). All larger shifts cost $`o(\sqrt m)`$ before division by (5). Each fixed linear term uses (11) applied to $`\nabla f`$ and the anchored expansion of §4. Consequently [G, (11)] holds, and $`C_j`$ decays exponentially. The linear recurrence [G, §§4–5] with $`K^{-1}=(1-3w/4)^{-3/2}`$ and Euler's identity now give (13).
* For the change from the retained test to the sewn test in (9), the same proof uses (8), (10) with their moment bounds. The normalized Taylor remainder is again $`O(P(m)(1+\sqrt J)/\sqrt m)`$. Write $`I_\tau`$ for the critical integral of $`\Delta X`$ against the ordinary weights of (7) and the directed retained law of mass $`F_k`$, averaging over required directions with the normalization of §2. The linear correction after division by $`\sqrt m`$ is $`I_\tau\cdot G_m`$ up to total $`o(1)`$ in absolute weighted error. Indeed one first takes fixed pieces by (11), then uses the summable majorant $`(1+s)^{-3/2}P(s)`$ at positive shifts.

For a template put

```math
 \mu'_P=\sum_\tau\varepsilon_\tau(H_\tau F_k)',\qquad
 R_P=\sum_\tau\varepsilon_\tau\big(H_\tau(K^{-1}C)_k+I_\tau\big).
```

Thus $`\mathbb E[Z f(Z)]=\Sigma G_m+o(1)`$ with rows combined linearly from

```math
             \Sigma_{P,\cdot}=\mu_P\alpha+\rho\mu'_P v+R_P,          \tag{14}
```

and row $`2\rho(\alpha+v)`$ for $`Y_3`$; deterministic counts can be appended directly. The constant test gives the mean, and integration of the characteristic-function gradient on segments gives the Gaussian limit exactly as in [O, §4]. All these estimates are uniform for bounded test norms.

Finally $`v=-\mu`$ as there. In the spherical tilt by $`\exp(tY_3/\sqrt m)`$, $`t>0`$, the same mixture [G, §6] inserts $`l`$ points in distinct faces with $`l/\sqrt m\to2\rho t`$; the centred tilt is uniformly integrable. For $`l=O(\sqrt m)`$ the conditional variance of the sum of the individual changes is $`O(lP(m))`$ on the usual maximum-degree event. The discrepancy of that sum from the true increment is $`O_{\mathbb P}(P(m))`$: only pairs of faces within bounded initial graph distance interact, with conditional expected number $`O(P(m)l^2/m)`$. New paths project to paths no longer than themselves, and the degrees at most double. Thus (12) gives translation $`2\rho t(\alpha-\mu)`$; comparing with the tilted Gaussian and its $`Y_3`$ row proves the assertion.

## 6. Finite rational evaluation

Here are details ensuring that infinite sums do not enter the output algorithm.

* Evaluate (11), its indicated derivative and the all-ordinary spherical analogue by §3. The only free lengths are finitely many independent ladder lengths. An indicated active square cuts its run into two runs. The geometric factors have argument $`-(D_4-D_3^2)`$, of modulus less than one. All required $`b_i,b_i',F_k,F_k'`$ are rational by [G, §7]; every remaining power of $`c`$ combines by parity as in (7). This also computes $`\alpha`$, and the unrooted spherical series $`U_X`$ marked by $`X`$ and its derivative at $`\rho`$, by the all-ordinary rule. For the latter count include the two-face exclusion of §2.
* To evaluate an increment, subtract the scores of **all** the coned pieces from the sewn score. What is left uses only occurrences touching a changed incidence or a seam. On each indicated piece adjoin the cone fan as in §4. The resulting anchored count is connected; its integral is given by (11) or by the all-ordinary rule. This works for changes to invalid outputs too: one records incidences before identification and tests the prescribed identifications explicitly. At a fixed index the peeling has bounded rims and at most two pieces. For (7) with a long ladder, a residual occurrence can indicate only boundedly many pieces and hubs, since it has fixed size. To enumerate this, mark the positions of its used incidences, including both sides of a used seam and the ends of its used paths in the skeleton. List coincidences and relative orders, separating adjacent positions from gaps. All boundary labels, identifications and cyclic orders on displayed incidences are then determined: along each run the binary hubs occur consecutively in linear order at the two terminals, in reverse orders on the two sides. Unmarked gaps involve no test and sum geometrically; bounded exceptional end positions may be included explicitly. More formally each prescribed vertex, side or face occurrence in a run is either one of the fixed terminals or belongs to one cell or to two consecutive cells. List the weak order of these cell indices with the endpoints and any active index, requiring successive differences to be zero, one, or at least two. The third options leave independent geometric tails. Each needed piece has bounded perimeter; taking the finite chord split inside a marked square does not change this description. Thus no bound on the original valence or number of selected hubs is needed.
* It remains to put back each ordinary coned score, independently of the other pieces' untested masses. Marking one such position also just divides a run. Use [O, (12)] for the ordinary critical masses $`M_i`$ of $`J_i X`$. Its proof is an exact spherical peeling at a directed cone, and all its differences, including the insertion correction at $`M_3`$, are the anchored calculations just described. Its series converge absolutely by (5) and §2, or by multiplying the weighted coefficient estimate in §5 by $`O(1+s)`$. This determines every required $`M_i`$ inductively from $`U_X'`$, including the tetrahedron exception and $`M_2=0`$. For oriented tests use the directed-rim convention of [O, §5]; a specified direction fixes the orientation in place of its average.

Only finitely many $`C_j`$ enter (14) since $`k`$ is bounded and $`v=-\mu`$. This proves rational computability of the entire covariance.

For the two-edge example, the one aperture is a quadrilateral with the middle label repeated at opposite terminals. Between these terminals the selected binary hubs form one run. Put $`T=D_3/c`$. Every ordinary square has weight $`D_4-D_3^2=T-1`$; an active square has weight $`z^{-2}F_4-2z^{-3/2}D_3F_3=12/z`$ from [D, (8)] and $`F=12B/K`$. These are series identities before critical evaluation. There are $`t+1`$ choices of active square with $`t`$ selected hubs. Division by two for auxiliary orientation and again by two for reversal gives

```math
                  \mu_W=\frac{3}{\rho T(\rho)^2}=\frac{81}{4}.
```

The insertion change is three plus the sum of the old corner degrees. Thus $`\alpha_W=3+\lim\mathbb E\sum_v(\deg v)^2/(2m)=6+\mu_W`$, proving the stated mixed covariance.

The remaining assertions of Theorems 1 and 2, including the example's lattice, are proved in [Part II, §§7–9](effective-lattice-for-connected-subgraphs.md).
