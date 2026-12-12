# Involutions, proper classifying spaces and a Whitehead test in the Linial–Meshulam model

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. The probabilistic and planar inputs are the companion manuscripts linked below.*

**中文导读。** 这里要同时看随机复形里的**每一个**子复形。只要还在下面指定的亚临界区，任一子复形基本群的非平凡有限子群都恰有两个元素，并且就是自己的正规化子。高维群上同调可由这些二阶群逐个读出。还有一个不必先算基本群的判据：找小块三角形，要求每条边出现偶数次且小块不能再分。只要其中有一块不是环面或克莱因瓶，所在的子复形就不是非球面的；反之亦然。因此非球面性传给所有子复形。这里说的是这个随机模型中的统一结论，不是一般的 Whitehead 猜想。

## 1. Results

Let $`Y`$ be the random simplicial complex with $`n`$ vertices, full graph and independent triangles of probability $`p`$. Put

```math
 \Gamma=256/27,\qquad c_*=\Gamma^{-1/2},\qquad
 u=\log n,\qquad h=1-\Gamma n p^2.
```

We use either of the following ranges.

* **Fixed:** $`p\le c/\sqrt n`$ for fixed $`0<c<c_*`$. Here take $`\gamma>0`$ small enough that $`c/c_*\le e^{-5\gamma}`$ and put $`F=\lceil u^{12}\rceil`$.
* **Moving:** $`h\ge n^{-a}`$, with a sufficiently small absolute constant $`a>0`$. Here take $`\gamma=n^{-a}/20`$ and $`F=\lceil n^{100a}\rceil`$.

A **binary circuit** is a minimal nonempty collection of triangles in which every edge has even multiplicity. Regard it as a simplicial complex, including its subfaces. It is **short** if it has at most $`6u/\gamma`$ triangles. A circuit is **flat** if it is a triangulation of a torus or Klein bottle. Minimality here is by inclusion, not cardinality.

**Theorem 1.** In either range, with probability tending to one the following hold *simultaneously* for every connected subcomplex $`J\subseteq Y`$, with $`G=\pi_1J`$.

1. $`J`$ is aspherical if and only if every short binary circuit in it is flat. In particular every subcomplex of an aspherical subcomplex is aspherical, componentwise.
2. Every nontrivial finite subgroup of $`G`$ has order two and is its own normalizer. There are finitely many conjugacy classes of such subgroups. The group admits a cocompact model of dimension at most two for the classifying space for proper actions.
3. For any left $`G`$-module $`M`$ and $`q\ge3`$, restriction is an isomorphism

```math
            H^q(G;M)\ \xrightarrow{\ \sim\ }\
               \bigoplus_{[C]} H^q(C;M),                           \tag{1}
```

where $`C`$ runs over one subgroup from each nontrivial finite conjugacy class. In the absence of involutions, $`G`$ has a finite classifying space of dimension at most two.

The proof also describes $`\pi_2J`$ over $`\mathbb ZG`$ and counts the conjugacy classes geometrically, after deleting redundant relations. These distinctions matter: two embedded projective planes need not give different classes, and not every projective plane in the original complex must survive.

For comparison, [Costa–Farber, Theorems C and D and Corollary E](https://arxiv.org/pdf/1307.3614#page=3) treat the range $`p\ll n^{-1/2-\epsilon}`$ for fixed $`\epsilon>0`$, ruling out each fixed odd prime torsion and giving a bounded-size asphericity test and Whitehead conclusion. The result here uses a growing test size; it does not assert that a uniform constant number of triangles suffices at fixed positive $`p\sqrt n`$.

**Dependencies.** Write [S] for [Simple connectivity at the triangulation constant](simple-connectivity-threshold.md), [W] for [A polynomial window](simple-connectivity-window.md), and [H] for [Surviving flat subgroups and the probability of hyperbolicity](sheet-subgroups-and-hyperbolicity.md). The fixed range uses only [S] and [H]. The moving range additionally uses [W, §§2–5]. The argument uses no counting of pinched discs and no supercritical estimate.

## 2. A common event, and what passes to subcomplexes

Use the following event from [S, Lemma 3] in the fixed case and [W, §5] in the moving case. Here **small** means at most $`4F`$ triangles in the first case or $`n^{200a}`$ in the second. For every small pure edge-connected complex with Euler characteristic $`\chi\le2`$, write $`f,v,e`$ for its numbers of faces, vertices and edges, $`l`$ for the number of degree-one edges and $`L=2e-3f`$. Then, for $`\eta=1/40`$,

```math
 L+\eta l\ \ge\ \gamma f/u-6,\qquad
 L+\eta l<\eta\ \Longrightarrow\ 
 \mu:=v-f/2=\chi+L/2\ge0.                                          \tag{2}
```

The **sheets**, small pure edge-connected complexes of Euler characteristic zero with every edge of degree two, are pairwise vertex-disjoint. In the fixed range their total number of faces is at most $`u`$. These statements pass to subcomplexes; for the fixed upper bound one may first sample at $`c/\sqrt n`$ and then thin.

A binary circuit is edge-connected and has $`b_2=1`$ over $`\mathbb F_2`$, so $`\chi\le2`$. All its edge degrees are at least two. Thus (2) shows that **every small binary circuit is short** and has nonnegative $`\mu`$. In particular sheets are short. We take $`n`$ large enough that $`12u/\gamma<F`$.

Fix $`J`$. Let $`T`$ be the union of its sheets. By [S, Lemma 4] delete redundant triangles outside $`T`$, keeping the graph, to get $`J_0`$ such that

```math
 H_2(T\cup R,T;\mathbb Q)=0
 \quad\text{for at most }2F\text{ remaining triangles outside }T.      \tag{3}
```

Here $`R`$ includes those triangles and their subfaces. In that deletion procedure each removed face belongs to an **absolute** support-minimal rational cycle of at most $`2F`$ faces outside $`T`$. In particular if $`r`$ triangles were removed then $`J\simeq J_0\vee\bigvee^r S^2`$, since each reverse attaching loop is null already at the time of reattachment. No step needs a complete graph: all walks used to justify deletion are in the indicated supports.

Given $`T`$ and at most $`F`$ additional triangles in $`J_0`$, choose the minimizing subunion $`E`$ containing $`T`$ of [S, §5]. Each strong (edge-connected) component is a sheet alone or an ordinary piece. An ordinary piece is of size $`O(u/\gamma)`$, with $`\chi=1`$, $`b_2(\mathbb Q)=0`$. Its null walks fill in the piece at cost $`O((u/\gamma)^2)`$ per edge. For every subunion $`W`$ outside $`E`$ in the specified image one has

```math
  2\#\{a\notin E:d_a(W)>0\}-3f(W)
   +\eta\#\{a\notin E:d_a(W)=1\}\ge (\eta\gamma/20u) f(W),         \tag{4}
```

using $`d_a`$ for the face degree at an edge. These are [S, (11)–(12)] and their consequences. The moving versions follow with the size checks of [W, §5]: at most $`6F`$ sheets are met along edges by $`2F`$ new faces, so the relevant components use $`O(Fu/\gamma)<n^{200a}`$ triangles. In particular no upper bound on the *number* of sheets is needed there.

We record two outputs of the deterministic arguments of [H], with the details of uniformity to avoid any union bound over subcomplexes.

* Sheets of $`J`$ inject on fundamental groups into $`G`$. This is [H, §§2–4], applied to $`J_0`$: cone all sheet graphs downstairs and take the universal cover. The graph and cone arguments use connectedness of $`J_0`$, not completeness of its graph.
* In the universal cover $`\widetilde J_0`$ cone the entire graph of each lifted component of a **flat** sheet, leaving all other components unchanged. Denote this space by $`D`$. It is simply connected. Every closed walk in $`D`$ has area at most $`P`$ times its length, $`P=\lceil u^5\rceil`$ or $`P=\lceil n^{100a/3}\rceil`$ respectively. This is [H, §5].

Indeed in both coning arguments (4) gives [H, (4)] on projected multiplicities outside $`E`$ and the cones. The paired triangles over an old edge outside $`E`$ are distinct downstairs by local uniqueness of lifting. Ordinary null walks fill at the cost above, also in any cover by lifting a filling in the piece. Nonflat sheets are vertex pinchings of a sphere or a projective plane and have cost $`O(u/\gamma)`$ per edge, again inherited by covers. Thus in the local area range $`\le F`$ the linear constant is $`O((u/\gamma)^3 F^{1/20})=o(P)`$ in either regime. The argument of [S, Appendix] applies since $`P^2=o(F)`$. The other use of these parameters in [H, §3] is $`P\sqrt f=o(f)`$ when $`f>F`$, true for the same reason. The remaining steps in [H, §§3–4] are topological. This verifies both applications also in the moving regime.

## 3. The binary cores left by deletion

An important use of (4) needs no multiplicity estimate. If a binary circuit is included among the supplied faces and sheets, it lies entirely in $`E`$. In fact the faces of the circuit outside $`E`$ have even degree at every edge not in $`E`$. If any existed the left side of (4) would be nonpositive.

Consider an ordinary piece of $`E`$. Repeatedly collapse a free edge together with its face. No binary cycle can lose a face this way, since the free edge detects its coefficient. In the residue each strong component $`U`$ of the remaining triangles has all edge degrees at least two. It has $`b_2(U;\mathbb Q)=0`$ by (3), as it does not share even an edge with a sheet. Thus $`\chi(U)\le1`$ and (2) gives $`\chi(U)=1`$, since $`\chi(U)\le0`$ would force another sheet. Also the branching excess

```math
                        \sum_e(d_e-2)=-L\le2 .
```

Odd-degree edges form a mod-two cycle as the boundary of the sum of the faces. A nonempty such cycle in a simple graph uses at least three edges. Consequently either all degrees are two or a single exceptional edge has degree four.

We describe this last reduction explicitly, following [S, §5]. Contract the exceptional edge if present, retaining the labels of every surviving edge: the four incident triangles become digons, not identifications of their other two sides. The remaining polygons have distinct corners within each and all sides are two-sided. Split the vertex fans to give closed connected surfaces. Before splitting, the space is homotopy equivalent to $`U`$; restoring the vertex identifications adds only a graph of point attachments. Since $`b_1(U;\mathbb Q)=b_2(U;\mathbb Q)=0`$, all these surfaces are projective planes and the attachment graph adds no free generator.

The individual surfaces give disjoint **face sets** in the original $`U`$. Each is a binary circuit: at every nonexceptional edge the incident pair is either entirely present or entirely absent, and the mod-two boundary cannot be supported on the exceptional edge alone. Conversely coefficients must propagate across every nonexceptional edge, and this adjacency connects the polygons of each surface. Take the subcomplex $`R`$ on any one such face set. It has $`b_2(R;\mathbb Q)=0`$, while (2) gives $`\chi(R)\ge0`$, with equality impossible since it would be a sheet. Thus $`\chi(R)=1`$. If all degrees in $`R`$ are two, even if it uses the old exceptional edge twice, fan splitting directly in $`R`$ gives one projective plane with no splitting needed. If $`R`$ has a degree-four edge, contract that edge in $`R`$; degree-two adjacency connects the resulting polygons. Splitting the fans gives one projective plane and again no vertex re-identifications are possible, by the Euler characteristic. Hence $`R`$ is homotopy equivalent to a projective plane, via contraction of at most one edge.

Write $`\mathcal R`$ for the short binary circuits of $`J_0`$ other than sheets. The analysis proves two facts:

1. Each member is one of the projective-plane cores just described, with either all degrees two or just one degree-four edge.
2. Different members have disjoint face sets, also disjoint from all sheets. To compare any two use **one** $`E`$ containing them both, which is possible since $`12u/\gamma<F`$. After the collapses, the minimal nonzero binary supports are precisely the individual surface face sets; in a sheet component the only one is the entire sheet.

The same argument says that in any one of our minimizing regions, every terminal surface face set is in $`\mathcal R`$, by (2). Disjointness here is of triangles. It is not an assumption that the corresponding projective planes have no vertex or edge in common.

## 4. The whole spherical module

A nonflat sheet normalizes to a sphere with two vertex identifications or a projective plane with one. This follows by splitting vertex fans: the connected surface has Euler characteristic equal to the number of additional vertices. We count identifications with multiplicity, so two identifications can include making a triple point. Its universal cover is a tree of copies of the universal cover of the normalized surface glued at vertices. To see this, first replace the identifications by trees of intervals between the points; the cover is the usual tree of spaces for a graph of spaces with trivial edge groups. Collapsing the lifted intervals gives the asserted description. In particular each spherical piece embeds upstairs. The same holds inside $`\widetilde J_0`$ by sheet injectivity from §2.

Consider in $`\widetilde J_0`$ the following collection of pieces, each with the indicated old faces:

* all spherical pieces over nonflat sheets;
* for every $`R\in\mathcal R`$, all components of its preimage **if** $`\pi_1 R\to G`$ is injective.

Each piece is simply connected with $`H_2=\mathbb Z`$. For the second kind it is the universal double cover: contracting the disjoint lifts of the exceptional edge if necessary gives the spherical double cover. The top generator uses all faces with coefficients of absolute value one, since contraction here turns triangles into digons without losing any faces. The pieces have disjoint face sets. Components over a core with trivial group image would instead be copies of $`R`$ itself, with zero integral second homology.

**Lemma 2.** The integral second homology of $`\widetilde J_0`$ is the direct sum of the top homologies of the indicated pieces.

**Proof.** First work in $`D`$ of §2. Its second homology is generated by spherical diagrams by simple connectivity. Apply the same sphere reduction as [H, Lemma 3], now using $`D`$ itself. More explicitly, consider the subgroup generated by the classes supported on the listed pieces and on individual cone-enlarged flat lifts. If a sphere lies outside this subgroup, minimize its triangular area. Separating chambers by bands across paired sides and discarding cancelling pairs gives an edge-connected nondegenerate reduced sphere with the same minimal area, as in [H, §3]. For area $`f>F`$, the planar triangle dual separator gives two colours with at most $`2f/3`$ triangles each and $`O(\sqrt f)`$ interfaces. Smooth at the vertices and cap every interface circle on both sides by opposite copies of a filling in $`D`$ costing at most $`P`$ per edge. The new spheres have areas at most $`2f/3+O(P\sqrt f)<f`$ and their classes sum to the old one, impossible.

For area at most $`F`$, use (4) as in [H, §2, (4)] on the projected old triangles outside $`E`$, where $`E`$ is chosen on the image together with $`T`$. Over every old edge outside $`E`$ all paired projections are distinct as required there. The zero-perimeter inequality shows that no such exterior faces occur. Thus the sphere lies over one strong component of $`E`$, including its cone if present. The flat case is already among the chosen generators. Over a nonflat sheet the tree of spherical pieces gives the assertion.

Over an ordinary piece the relevant component is a cover. The collapses of §3 lift. In a component of the terminal residue every edge not exceptional is two-sided, and for each individual core any integral 2-cycle restricts to one on that core's lifted components: its restricted boundary can only be supported on disjoint lifts of a single edge, hence is zero, since a forest supports no nonzero 1-cycle. This holds also for finite chains in infinite covers. Faces removed by free collapses necessarily have zero coefficient. A lifted core contributes no integral 2-cycle when it is a one-sheeted copy, and contributes just its spherical generator in the universal case. We have proved generation in $`D`$.

Now $`D`$ is obtained from $`\widetilde J_0`$ by adding only graph cones, so integral second homology injects and can be compared by literal cellular chains. A combination from the cone-enlarged flat components that has no new triangle left must vanish: different cones have disjoint triangle sets, and each old lifted flat surface is a plane by injectivity, with zero second homology. Hence the indicated old generators suffice upstairs. They are independent by disjoint face supports. $`\square`$

**No projective core disappears in $`J_0`$.** If $`\pi_1 R\to G`$ were trivial for one of its short projective cores, a lifted copy of $`R`$ would give a mod-two 2-cycle with coefficient one on its faces. In the simply connected $`\widetilde J_0`$, the reduction map from integral to mod-two second homology is onto by the universal coefficient theorem. But no generator of Lemma 2 uses any such face. As there are no 3-cells, this is a contradiction. Thus every member of $`\mathcal R`$ injects.

For each member of $`\mathcal R`$ and each projective-normalized sheet, choose one lifted spherical piece. Write $`C_i`$ for its stabilizer, an order-two subgroup acting by sign on the top generator. This follows from the orientation double cover of the projective plane, including after contraction of the exceptional edge. For a normalized sheet it follows from the point-attachment description: the stabilizer of a vertex space is its surface group. There is one orbit per core or normalized sheet. A sphere-normalized sheet gives a trivial stabilizer; write $`s`$ for their number. By Hurewicz and the deleted faces,

```math
 \boxed{\displaystyle
 \pi_2J\ \cong\ (\mathbb ZG)^{r+s}
      \ \oplus\ \bigoplus_i
           \mathbb ZG\otimes_{\mathbb Z C_i}\mathbb Z_{\rm sign}.}     \tag{5}
```

In particular there are no hidden summands in (5) from long spherical diagrams.

## 5. A proper model and uniqueness of the surviving involutions

In $`\widetilde J_0`$ remove the open faces of all pieces in Lemma 2, keeping every edge, and add a private cone on the graph of each such piece. Call the result $`U`$. The action extends, and there are only finitely many cell orbits. This is an ordinary simplicial operation because the pieces embed, meet only in the old graph, and use distinct apices.

The space $`U`$ is contractible. To check this, let $`W`$ be obtained from $`\widetilde J_0`$ by attaching the **full** cones on those pieces. They are simply connected, so $`W`$ is simply connected. By the exact sequence of the pair and Lemma 2, its reduced integral homology vanishes: the relative groups are the sums of the shifted reduced homologies of the pieces and their boundary maps give exactly the basis isomorphism in degree two. Therefore $`W`$ is contractible. Collapsing the tetrahedra of the cones along their private old triangular bases retracts $`W`$ onto $`U`$. These collapses can be performed at once, since the retractions fix the other faces and the old graph.

The only nontrivial cell stabilizers in $`U`$ occur at cone vertices and are the indicated $`C_i`$ and conjugates. A lifted old cell cannot have a nontrivial stabilizer in a deck group; any new edge or triangle has a distinguished old vertex or old edge. In particular there are no inversions.

Here is the finite-subgroup argument with no bound on the order of the subgroup under examination. Let $`D_0\le G`$ be finite, and restrict the augmented cellular resolution of $`U`$ to it:

```math
   0\longrightarrow C_2(U)\longrightarrow C_1(U)
       \longrightarrow C_0(U)\xrightarrow{\epsilon}\mathbb Z
       \longrightarrow0 .
```

The first two modules are free over $`\mathbb Z D_0`$, hence have zero positive cohomology, since for a finite group even arbitrary free sums are coinduced from the trivial subgroup. Thus $`\ker\epsilon`$ has zero positive cohomology. In particular the map on invariants $`C_0(U)^{D_0}\to\mathbb Z`$ is onto. These invariant chains are linear combinations of orbit sums; each orbit has size $`|D_0|`$ or $`|D_0|/2`$, the second option available only for even order. The only nontrivial possibility is $`|D_0|=2`$, and then there must be a fixed vertex.

There cannot be two such vertices. The difference of two fixed vertices is the boundary of an invariant 1-chain by $`H^1(D_0;C_2(U))=0`$. But the coefficient of its boundary at a fixed vertex must be even, by the free action on oriented edge orbits. Consequently the fixed point is unique. Its stabilizer is $`D_0`$; its normalizer must fix the same point. This proves both the self-normalization and the exact bijection

```math
 \{\text{conjugacy classes of involutions of }G\}
 \ \longleftrightarrow\
 \mathcal R\ \amalg\ \{\text{projective-normalized sheets in }J\}.    \tag{6}
```

In particular $`U`$ is a model for proper actions: its fixed spaces for finite groups are contractible and all infinite-subgroup fixed spaces are empty.

To see (1) use the same augmented resolution over $`\mathbb ZG`$. The module $`\ker\epsilon`$ has projective dimension at most one. Applying $`\operatorname{Ext}^q_{\mathbb ZG}(-,M)`$ to the remaining short exact sequence therefore identifies $`H^q(G;M)`$ with $`\operatorname{Ext}^q_{\mathbb ZG}(C_0(U),M)`$ for $`q\ge3`$. By the vertex permutation decomposition and induction–restriction adjunction this is exactly the direct sum in (1), with map the restrictions. There are only finitely many orbits, so a product-versus-sum issue does not arise.

## 6. The hereditary test

If a redundant face was removed, then $`\pi_2J\ne0`$ by (5). Also the rational minimal cycle responsible for any such removal gives a short nonflat binary circuit in $`J`$: clear denominators, take a primitive integral multiple, reduce modulo two and extract a minimal nonzero support. It is small, hence short by (2). All its faces lie outside $`T`$, so it cannot be a sheet.

If nothing was removed, the short binary circuits in $`J=J_0`$ are exactly the projective cores and the sheets. The nonflat ones are precisely the contributors to (5). This proves the equivalence in Theorem 1 because a connected 2-complex with $`\pi_2=0`$ has contractible universal cover by Hurewicz and Whitehead. The condition of containing one of the forbidden face sets passes to supercomplexes, as binary minimality is internal to the face set. This establishes the simultaneous hereditary conclusion.
