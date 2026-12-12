# Surviving flat subgroups and the probability of hyperbolicity in random 2-complexes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. Uses the small-image estimates in the companion [Simple connectivity at the triangulation constant](simple-connectivity-threshold.md), denoted by [S].*

**中文导读。** 给完全图的每个三角圈独立地以 $`c/\sqrt n`$ 的概率贴面，固定 $`0<c<\sqrt{27/256}`$。[S] 用锥把罕见小闭曲面上的圈全部填掉，再证仍有圈不收缩。那一步故意不问被填掉的东西有多少。这里倒过来证明：每一张小闭曲面的基本群原本都完整地活着；尤其环面和克莱因瓶里的二维整数格没有被外面的三角形消掉。更强的是，它们恰是群不双曲的全部障碍。所以在同一个固定密度系数下，双曲概率趋于一个严格介于 0 和 1 之间的常数。证明有两个不同的锥：先在底空间加锥、看球面关系；再到原空间的覆盖上加锥、控制圆盘填充。交换这两步会把要证明的单射误当成前提。

## 1. The law and the deterministic assertions

Write $`Y=Y_2(n,c/\sqrt n)`$ for the Linial–Meshulam complex, with full graph and independent triangles, and $`G=\pi_1Y`$. Fix

```math
  0<c<c_*=\sqrt{27/256},\qquad
  u=\log n,\quad F=\lceil u^{12}\rceil,\quad P=\lceil u^5\rceil .
```

A **sheet** is the union of at most $`4F`$ triangles and their subfaces, nonempty, connected by edge adjacency, with every edge incident to exactly two triangles and Euler characteristic zero. A **flat sheet** is one homeomorphic to the torus or Klein bottle. There are no metric assumptions on the triangulation. In particular a pinching at vertices can give a sheet that is not flat.

**Theorem 1.** With probability tending to one the following conclusions hold together.

1. Every sheet injects on fundamental groups. The group $`G`$ is hyperbolic relative to the fundamental groups of the flat sheets. Distinct such sheets give distinct conjugacy classes of peripheral groups.
2. $`G`$ is word hyperbolic if and only if there are no flat sheets. With a flat sheet its Dehn function is quadratic. In this criterion one can equivalently test for *all* simplicial copies of tori and Klein bottles, without a size bound.

Consequently, with the sum over unlabelled finite simplicial triangulations of the two closed surfaces,

```math
 \lim_{n\to\infty}\Pr(G\text{ is word hyperbolic})
  =\exp\left(-\sum_{S\cong \mathbb T^2\ {\rm or}\ {\rm Klein}}
          \frac{c^{f(S)}}{|\operatorname{Aut}S|}\right)\in(0,1),       \tag{1}
```

where $`f`$ counts triangles. Indeed the two numbers of copies have independent Poisson limits with the corresponding means. This is not a zero-one law at a fixed positive subcritical coefficient. For the sparser range compare [Babson–Hoffman–Kahle, Theorem 1.5](https://arxiv.org/pdf/0711.2704#page=2).

Here is more information on precisely what coning kills. Write $`S_i`$ for all sheets, $`H_i=\pi_1 S_i`$ and

```math
 N=\langle\!\langle\operatorname{im}(H_i\to G):i\rangle\!\rangle_G,
 \qquad Q=G/N .
```

The connected cover of $`Y`$ corresponding to $`N`$ contains a disjoint family of copies $`A_j`$ of the $`S_i`$, one for each lift of a chosen base vertex of each $`S_i`$. These are the components of the inverse images of the individual sheets. For every $`j`$ choose a base path in this cover, with a common initial point and terminal point the marked vertex of $`A_j`$. Use the resulting map

```math
              \psi:\ *_{j}\pi_1(A_j)\longrightarrow N.               \tag{2}
```

**Theorem 2.** On the same event the map (2), for *any* such choices, is injective and gives isomorphisms on every integral lower central quotient. In particular it gives the same homomorphisms into any nilpotent group. It induces an isomorphism on integral group homology in dimensions one and two. Thus $`H_2(N;\mathbb Z)`$ is free abelian with one generator per lifted torus. No assertion that (2) is onto as a group is necessary.

We give a simultaneous filling consequence in §6, including killing arbitrary sublattices in any or all of the torus groups, with no depth restriction. All assertions before the Poisson computation will hold deterministically on the event specified next.

## 2. What is used from the small-image argument

Take the event of [S, Lemma 3], with $`n`$ sufficiently large depending on $`c`$. We recall the inputs in detail, to separate the old diagram estimate from the new applications.

* The sheets are vertex-disjoint with total number of triangles at most $`u`$. Put $`T=\bigcup_i S_i`$. By [S, Lemma 4], delete redundant faces outside $`T`$, keeping the whole graph, to get $`Y_0\subseteq Y`$ inducing an isomorphism on fundamental groups. Define $`X`$ by adjoining to $`Y_0`$ a separate cone on each $`S_i^{(1)}`$, the **graph**, retaining the triangles. Then $`\pi_1X=Q`$; passing to $`Y_0`$ does not change (2). Every null edge walk in $`X`$ fills with at most $`P`$ times its length in triangles by [S, (17)]. We count combinatorial area: backtracking is free.
* Given $`T`$ together with at most $`F`$ old triangles outside $`T`$ in $`Y_0`$, [S, §5] chooses a subunion $`E`$ containing $`T`$. Each of its edge-connected components is either a sheet or an ordinary piece. Different pieces can meet only at vertices. Null walks in each ordinary piece fill in that piece at cost $`O(u^2)`$ per edge. For any union $`W`$ of the chosen triangles outside $`E`$, with degree $`d_a(W)`$ at an edge $`a`$, one has

```math
 2\#\{a\notin E:d_a(W)>0\}-3f(W)
 +\eta\#\{a\notin E:d_a(W)=1\}
 \ \ge\ \theta f(W)/u,                                           \tag{3}
```

where $`\eta=1/40`$ and $`\theta>0`$ depends only on $`c`$. This is [S, (12)].
* Here is the consequence for any diagram of at most $`F`$ triangular occurrences, with faces mapping nondegenerately into $`X`$. It also works when the old faces map to a cover of $`Y_0`$ and then project, and only some sheets are coned. Choose $`E`$ on the projected old image outside $`T`$ together with $`T`$. In a patch count the multiplicities $`m_\sigma`$ of projected triangles outside $`E`$ and all cones. At any edge $`a\notin E`$ in $`Y_0`$, list the multiplicities of incident faces in decreasing order $`M_1,M_2,\ldots`$, padding by zeros. Require that paired sides over $`a`$ have **different projected** triangles. If $`b_a`$ sides over $`a`$ are unpaired in this patch, $`M_1\le b_a+\sum_{i>1}M_i`$. No side of a cone or of $`E`$ occurs over $`a`$. With $`\beta=1-2\eta`$, integrating (3) on the sets $`m_\sigma^\beta>s`$ gives

```math
 \frac{\theta}{u}\sum m_\sigma^\beta
 \le \sum_{a\notin E}
 \left(M_1^\beta-\sum_{i>1}M_i^\beta+\eta(M_1^\beta-M_2^\beta)\right)
 \le (1+\eta)\sum b_a .                                          \tag{4}
```

Indeed for $`0<M_1\le\sum_{i>1}M_i`$, the sum of the other powers is at least $`M_1 M_2^{-2\eta}`$, which dominates $`M_1^\beta+2\eta(M_1^\beta-M_2^\beta)`$ by the exponential tangent inequality. Otherwise lower $`M_1`$ to the sum of the others at a cost at most $`(1+\eta)b_a`$. This is [S, (14)]. In particular the argument needs neither a minimal disk nor a disk at all when applied to a closed diagram.

Splitting all vertex fans of a sheet gives a single closed connected surface: adjacency across edges is unchanged. Its Euler characteristic is the number of extra vertices produced by splitting, hence is $`0,1`$ or $`2`$. Re-identifying vertices adds a free factor of rank that number to the fundamental group. The list of sheet groups is therefore

```math
 \mathbb Z^2,\qquad \mathbb Z\rtimes_{-1}\mathbb Z,\qquad
 C_2*\mathbb Z,\qquad F_2 .
```

In the last two cases null walks on the sheet fill with $`O(u)`$ triangles per edge. On a sphere, split the walk at repeated vertices and fill simple circuits by subdisks; on a projective plane use its spherical double cover. For the vertex identifications one can use connecting trees of intervals, collapsing them to recover the sheet. Every jump between identified points costs only a tree path. In the graph of spaces with point attachments, a null walk reduces by null excursions within pieces and inverse interval cancellations; no original piece traversal need be paid for twice. The same argument applies to components of $`E`$ or of a covering preimage that meet only at vertices.

## 3. A cut on spheres, not a change of fundamental group

Write $`\widetilde X`$ for the universal cover of $`X`$ and $`B`$ for the full preimage of $`Y_0`$. It is connected since $`\pi_1 Y_0\to Q`$ is onto, and $`\pi_1 B=N`$. Each $`A_j\subset B`$ maps homeomorphically to its sheet since the sheet loops are killed in $`Q`$, **not** because we know any injectivity into $`G`$. The rest of $`\widetilde X`$ is precisely the private graph cones, one per $`A_j`$. Write $`A_j^+`$ for $`A_j`$ together with that cone.

**Lemma 3.** The integral group $`H_2(\widetilde X)`$ is generated by the images of the spherical classes of $`B`$ and the images of $`H_2(A_j^+)`$.

By simple connectivity and Hurewicz it suffices to handle spheres. Suppose there is a spherical class outside the indicated sum. Minimize the number $`f`$ of triangular chambers among spherical maps with such a class. We spell out the diagram convention because cancellation on a sphere and cancellation on a disk need not have the same formulation.

A chamber is a closed disk mapped to a target triangle with its three sides labelled in cyclic order, of degree $`+1`$ or $`-1`$ there, the rest of the domain mapping to the graph. We can use disjoint chambers by shrinking triangles in their domains and sending the surrounding collars to the sides. Simplicial approximation produces such maps; conversely any ordinary disk diagram can be put into this form, with the prescribed boundary walk and no increase in area. For the latter, thicken the planar disk diagram along its outside walk, including both sides of each tree edge; the added sectors map into the graph.

There is a minimizing diagram with all sides paired, no collapsed faces, and all adjacent faces mapping to different triangles. Indeed, on the complement of the chamber interiors put the map to the graph in piecewise linear general position over one point of each open edge. The preimages consist of arcs pairing the chamber sides and possibly circles. Use thin disjoint bands along the arcs, ignoring the circles. Each component of the chambers with their bands is a planar orientable surface; capping its boundary gives a sphere. The bands can equivalently be read as identifications of triangle sides with opposite directions, the boundary circles becoming vertices: each such circle has a single vertex label inherited from the endpoint labels along the bands. This is the usual disk-and-band construction of the dual cellulation. The resulting spheres together give exactly the old signed cellular 2-chain. At least one therefore still violates generation. It has $`f`$ triangles by minimality. If two incident triangles have the same image, their chambers with a connecting band across that side form a disk whose boundary word cancels in the graph. Replace it by a map into the graph. The opposite signs leave the cellular chain unchanged, a contradiction. This reasoning permits parallel sides; a single triangle cannot pair two of its own sides since their labels are different edges of a simplex.

If $`f\le F`$, projection into $`X`$ still distinguishes adjacent triangles, since incident cells lift uniquely along any given side. Apply (4) to the whole sphere: the right side is zero. Thus every face is over $`E`$ or a cone. Edge adjacency forces them all to lie either in $`B`$ or in one $`A_j^+`$, because the ordinary pieces and cone-enlarged sheets have disjoint edge sets. This contradicts the choice of class.

Suppose $`f>F`$. The planar triangle dual of the sphere has degree at most three. By [Dujmović–Morin–Wood, Theorem 14 and Lemma 1](https://arxiv.org/pdf/1306.1595#page=14) there is a separator of $`O(\sqrt f)`$ vertices leaving components of size at most $`2f/3`$. Parallel edges can be ignored in finding it. Taking the separator triangles singly and the other components intact, group the triangles into two colours, each of size at most $`2f/3`$: take one part in $`[f/3,2f/3]`$ if present, otherwise accumulate up to the first crossing of $`f/3`$. There are $`O(\sqrt f)`$ sides between colours.

Cut along the colour interface. To see explicitly that the caps will cancel, smooth the interface at each mixed vertex in a small neighbourhood mapped to that vertex, pairing the ends around successive sectors of the first colour. This gives disjoint Jordan circles, with no cost in faces: one can first trim the corners of each triangle into the vertex label. Each circle reads an edge walk with the intervening pauses deleted. The total length is $`O(\sqrt f)`$. Every cut piece has genus zero. Cap both copies of each circle by the **same** filling with opposite orientations, obtained from (17) of [S] by projecting to $`X`$ and lifting back. All spheres produced have at most

```math
                        2f/3+O(P\sqrt f)<f
```

chambers since $`P/\sqrt F\to0`$. Their classes add to the original one. This contradicts minimality and proves the lemma.

## 4. Testing the kernel by nilpotent groups

Attach 3-cells to $`B`$ along representatives of all spherical classes, obtaining $`B'`$. Then $`\pi_1B'=N`$, and $`H_2(B')=H_2(N;\mathbb Z)`$: this is the usual spherical quotient, as seen by first attaching cells along all elements of $`\pi_2 B`$, then only cells in dimensions at least four to build a classifying space. We may use all elements already in the first attachment. Now attach full cones, one on each $`A_j`$, to $`B'`$. The resulting space $`Z'`$ is obtained from $`\widetilde X`$ by the 3-cells just described and those coning the individual triangles of $`A_j`$. It is simply connected, and Lemma 3 gives $`H_2(Z')=0`$, since every $`A_j^+`$ now lies in a contractible cone.

For the pair $`(Z',B')`$ relative chains split over the cones. The long exact sequence gives

```math
 \bigoplus_j H_1(A_j)\xrightarrow{\ \sim\ } H_1(B'),\qquad
 \bigoplus_j H_2(A_j)\twoheadrightarrow H_2(B').                  \tag{5}
```

Join abstract copies of the $`A_j`$ to a single base vertex by intervals mapped by the chosen paths; call the source $`A_*`$. For the empty family it is just a point. The map $`A_*\to B'`$ still induces (5). Its fundamental group map is (2).

For clarity, the standard nilpotent consequence can be proved in a few lines. For every abelian group $`M`$, the universal coefficient sequence gives an isomorphism on $`H^1(-;M)`$ by restriction from $`B'`$ to $`A_*`$, and an injection on $`H^2(-;M)`$. The same is true on group cohomology: degree one is unchanged, and in degree two the natural map from group to space cohomology injects, by the construction of classifying spaces using cells of dimension at least three. For a nilpotent target $`D`$, induct on its class using a central factor $`M`$. Any map $`\pi_1(A_*)\to D`$ extends modulo $`M`$ uniquely to $`N`$. The obstruction to lifting this extension is the class of the pullback central extension in $`H^2(N;M)`$, zero by restriction. In elementary terms the multiplication defects of set-theoretic lifts form a 2-cocycle; a coboundary can be corrected to give a homomorphism. Two lifts differ by a homomorphism to $`M`$, so the required adjustment is possible and unique by the degree-one isomorphism. Thus restriction

```math
                   \operatorname{Hom}(N,D)\xrightarrow{\ \sim\ }
                   \operatorname{Hom}(\pi_1 A_*,D)                 \tag{6}
```

is bijective. Testing on the two lower central quotients of each fixed class gives inverse isomorphisms, by their universal property. This is the elementary central-extension form of the integral [Stallings comparison theorem](https://doi.org/10.1016/0021-8693%2865%2990017-7).

Here (6) gives **actual injectivity**. All sheet groups are residually finite 2-groups: use reduction modulo $`2^k`$ on both coordinates of the Klein bottle semidirect product, and the following free-product argument. A nontrivial reduced word uses only finitely many factors. Pass to finite 2-group quotients keeping all its syllables nontrivial. The free product of these finite groups maps to their direct product with a finite-index free kernel: it acts freely on the free-product tree, since the kernel intersects all conjugates of the factors trivially. The free kernel is finitely generated and residually 2. Indeed substituting $`x_i\mapsto1+X_i`$ into noncommutative series over $`\mathbb F_2`$ detects every reduced product of nonzero powers with adjacent indices distinct: the monomial with those runs and run lengths $`2^{v_2(a_i)}`$ for the respective exponents $`a_i`$ occurs once. Omitting any run cannot give so many runs. Truncation gives a finite 2-group of principal units. Taking the intersection of finitely many conjugates of a separating normal subgroup of the free kernel still gives 2-power index, now normal in the whole free product. This proves the assertion and applies also to $`C_2*\mathbb Z`$. Every nontrivial element on the left of (2) is therefore detected by (6).

Finally, in dimension two the only nonzero contributions to the **group** homology of the free product are the torus factors. Indeed the two flat surfaces are aspherical, the Klein bottle has zero integral top homology, and for $`C_2`$ one can use infinite real projective space. Wedges of classifying spaces give the free-product formula. This proves surjectivity on group $`H_2`$ by (5); each torus generator stays independent since the projection onto its $`\mathbb Z^2`$ factor extends over $`N`$ by (6). This proves Theorem 2.

## 5. Cones upstairs

There is a second, different coning construction. Choose a set of sheet indices $`I`$ containing all flat ones. For $`i\in I`$ choose any normal subgroups $`R_i\lhd H_i`$, allowing $`1`$ and $`H_i`$. Set

```math
       L=\langle\!\langle R_i:i\in I\rangle\!\rangle_G,\qquad
       \bar G=G/L .
```

Take the regular cover $`V\to Y_0`$ with $`\pi_1 V=L`$. For each component of the preimage of each $`S_i`$, $`i\in I`$, add one cone on its entire graph. Denote the resulting complex by $`D`$ and its graph by $`K`$. Thus for $`L=1`$ the cones are on the graphs of the lifted sheets in the universal cover of **$`Y_0`$**. The graph $`K`$ need not be locally finite. Project to $`X`$ by sending the cones to the corresponding graph cones. This need not be a covering at their apices.

The complex $`D`$ is simply connected. In fact a based loop representing a conjugate of an element of $`R_i`$ lifts to a path followed by a closed walk in a selected lifted sheet followed by the inverse path. These generate $`L`$ and all contract after coning. Adding the cones creates no generators, since the individual graphs are connected.

**Lemma 4.** Every edge walk in $`K`$ that closes has a disk in $`D`$ of area at most $`P`$ times its length.

Take a reduced least-area diagram of area at most $`F`$ and boundary length $`b`$. Use (3) on the projected data. For old edges outside $`E`$ the paired sides project to different triangles because $`V\to Y_0`$ is a cover there and the diagram is reduced. Let $`\widehat E`$ be the inverse image of $`E`$ together with all the new cones. Null walks within $`\widehat E`$ fill there at cost $`O(u^2)`$ per edge:

* Ordinary pieces upstairs are covers of the corresponding ordinary pieces. Project the null walk, fill downstairs **in that piece**, and lift back.
* A selected sheet component with cone has cost at most one per edge: replace its old edges by paths through the apex, then cancel in the star tree. An unselected sheet is nonflat, and the estimate of §2 lifts to each of its covers.
* The pieces meet only at vertices. The point-attachment argument of §2 applies, also for an infinite collection since the walk uses finitely many pieces.

From (4) the number $`m`$ of triangles outside $`\widehat E`$ is at most $`C u F^{1/20} b`$. More importantly, any circuit in the diagram mapping to $`\widehat E`$ encloses only faces over $`\widehat E`$, by applying (4) inside it with zero right hand side. Thus the $`\widehat E`$-faces have no holes. For each connected component of their planar graph split the outer walk at cut vertices into simple circuits. Their interiors cover those faces without overlap, exactly as in [S, §6]. Their total perimeter is at most $`b+3m`$. Their walks are null in $`\widehat E`$ by what they enclose, and least area allows replacement. Hence the total area is bounded by

```math
                   m+Cu^2(b+3m)\le C'u^{3.6} b .
```

This is the local hypothesis of [S, Appendix]: it is below $`Pb/10`$ for large $`n`$, and $`F/P^2\to\infty`$. The proof there involves only finite planar diagrams, not local finiteness of the target. It gives the asserted global bound.

It follows that $`K`$ is a hyperbolic graph by [Bowditch, Proposition 3.1](https://bhbowditch.com/papers/bhb-relhyp.pdf#page=15). For a simple circuit a least diagram has simple outside walk and is a disk, with all face lengths three. Circuits suffice in that criterion. We record the quantitative angle bound. If $`x,y`$ are distinct neighbours of a cone apex $`o`$, and a path of length $`h`$ between them avoids $`o`$, then in the corresponding lifted sheet graph

```math
                       d_{\rm sheet}(x,y)\le P(h+2).              \tag{7}
```

Take a simple such path and close it through $`o`$. In a disk filling the resulting circuit the fan at the boundary occurrence of $`o`$ reads, on the opposite sides, a walk from $`x`$ to $`y`$ in the sheet graph. This gives (7), regardless of any further occurrences of $`o`$ in the interior. In particular the lifted sheets are undistorted in the old graph upstairs.

Every old vertex has finite degree. At an apex, on a simple circuit of length at most $`b`$, the arriving edge leaves only finitely many choices for the departing one by (7), since the sheet graph itself is locally finite. Hence $`K`$ is fine: a fixed edge is on only finitely many simple circuits of each length. The deck action of $`\bar G`$ extends to $`K`$, with finitely many edge orbits and trivial edge stabilizers. The infinite vertex stabilizers are exactly the conjugates of the infinite images of the selected $`H_i`$: the stabilizer of a connected lifted sheet is the image of its group, by path lifting. They are finitely generated. This proves relative hyperbolicity by [Bowditch, Definition 2](https://bhbowditch.com/papers/bhb-relhyp.pdf#page=1).

Different apices have stabilizers with finite intersection. Indeed between fixed distinct vertices there are finitely many simple paths of any fixed length: compare each with a fixed reference path, splitting off excursions between consecutive visits to that reference path. Each excursion with interior off the path either is an edge of it or forms a circuit with its intervening segment, to which fineness applies. Thus the joint stabilizer permutes finitely many geodesics, with trivial kernel by the edge stabilizers. In particular distinct orbits of apices with infinite stabilizers give distinct conjugacy classes.

## 6. Consequences for groups and fillings

First take $`L=1`$ and select precisely the flat sheets. By Theorem 2 their groups inject, so §5 proves the relative statement in Theorem 1. Without flat sheets the graph is just the old universal-cover graph, on which $`G`$ acts freely and cocompactly, hence $`G`$ is word hyperbolic.

We include the area comparison when there is a flat sheet. Fill a closed old walk of length $`b`$ in $`D`$ using at most $`Pb`$ triangles. The domain stars of the apices are internal fans; their link walks lie in universal covers of flat sheets by injectivity. Cut vertices of a planar diagram can first be split into disk pieces, discarding trees. No apex occurs on the outside walk and no triangle has two apices. The sum of the lengths of these link walks is at most $`Pb`$. Each fills in its old sheet cover at quadratic cost, since it is a plane with a cocompact rank-two lattice action. Concretely, choose finitely many vertex orbit representatives and paths to lattice vertices. Each edge can be replaced at bounded cost by its two connectors and a bounded lattice path, using finitely many edge orbits and simple connectivity. Each lattice commutation costs a fixed disk, so sorting steps costs at most quadratically many triangles. Replacing all the fans gives $`O(b^2)`$ old area, with constants now allowed to depend on the finite complex.

For the matching lower bound, use the translation subgroup $`\mathbb Z^2`$ of a lifted flat sheet (index two in the Klein bottle case). Choose coordinate functions on vertices by assigning the finitely many orbit representatives coordinates zero and extending by translation. They are Lipschitz in the sheet graph, hence by (7) Lipschitz for the ambient old graph metric. Extend each real coordinate to all its vertices by taking $`\inf_z(g(z)+C d(z,\cdot))`$ over sheet vertices, with $`C`$ a Lipschitz bound. Join a chosen sheet vertex to its two unit translates by fixed paths. The translated commutator walk for the two $`k`$-th powers has length $`O(k)`$ and signed coordinate area $`k^2`$: opposite sides are translates, so the nonstraight contributions cancel. Each old triangle has bounded signed area, and internal sides cancel. Thus every old filling costs $`\Omega(k^2)`$. This also rules out graph hyperbolicity directly by Bowditch's criterion, since cells of any fixed bounded perimeter have bounded signed coordinate area too. Passing between the universal-cover graph and the group uses the proper cocompact action; for filling area, collapse a fixed maximal tree downstairs to obtain a finite presentation. Tree detours between consecutive letters have bounded length and cost no faces, and each translated relator disk costs one triangle. This proves the quadratic assertion and both directions of the hyperbolicity criterion.

There is a further simultaneous conclusion for the quotients $`\bar G`$ of §5. For unselected indices put $`R_i=1`$. For any nilpotent $`D_0`$, (6) descends to a bijection

```math
 \operatorname{Hom}(N/L,D_0)\ \longrightarrow\
 \operatorname{Hom}\left(*_j\big(\pi_1(A_j)/R_{i(j)}\big),D_0\right). \tag{8}
```

Indeed the conjugates used to generate $`L`$ are exactly, up to conjugation within $`N`$, the based subgroups $`R_i`$ over all those lifts. Lift the conjugating path to the $`N`$-cover and compare it there with the chosen path in (2); conversely each such path projects to a conjugator. Consequently any individual $`H_i/R_i`$ separated by nilpotent quotients injects into $`\bar G`$, irrespective of the other choices. This includes every unfilled sheet group and every quotient of a torus group, even at index one or for a nonprimitive sublattice. The relative statement of §5 applies to the actual images without any separation hypothesis. Neither (8) nor the proof asserts a free product description of the entire kernel.

## 7. Counting the obstruction

For a fixed triangulated torus or Klein bottle $`S`$, one has $`v=f/2`$. The expected number of copies is

```math
 \frac{(n)_{v}}{|\operatorname{Aut} S|}
          (c/\sqrt n)^f\longrightarrow \frac{c^f}{|\operatorname{Aut} S|},
```

using the falling factorial. Every nonempty proper subcomplex $`J`$ has $`v(J)-f(J)/2>0`$ by [S, proof of Lemma 3]. For any fixed finite family of isomorphism types, mixed factorial moments therefore give independent Poisson limits. Disjoint placements give the products of the limiting means. In any overlapping placement order an overlapping pair first: its union already has strictly negative $`v-f/2`$ since the copies are distinct and neither can contain the other. Further copies cannot increase that exponent, since any intersection has nonnegative $`v-f/2`$, including the entire copy. There are only finitely many overlap patterns at fixed sample sizes.

By [S, Lemma 2], the numbers of these unlabelled surfaces at size $`f`$ are at most

```math
    c_*^{-f}\exp(\epsilon f+C_\epsilon\log^6(f+2)).
```

Choosing $`\epsilon<\log(c_*/c)`$ gives a summable bound after multiplication by $`c^f`$, uniformly in $`n`$, even without truncation at $`4F`$. The large-size tails vanish in probability. This proves the Poisson assertion and (1); the sum is positive since triangulated tori exist. It also justifies dropping the truncation from the criterion, on an event of probability tending to one. No conclusion at $`c=c_*`$ is used.
