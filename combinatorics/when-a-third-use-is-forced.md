# When a third use is forced
## The first negative level, the exact list, and why four is sharp

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 把一个三角圈填成盘，允许盘上不同位置的顶点同名。一张面会被迫用多少遍？若拿掉一个帽子后，每两个所需三角形至少有一个顶点，此前的结论是每张面至多用两遍。把这个条件只放宽半个单位，答案不是三，而是四。三张盘绕两条三边圈，前一条关系把下一条的绕数翻倍，两次翻倍就得到四。我们给出这个层级的完整分类。关键在于从一个实际的球面图提取有理二链之前，先排除代数消去和几何消去不一致的情形。

## 1. The three forms

Use the conventions of [Two uses suffice at nonnegative level][TR]. A triangular filling is a simplicial triangulated disc with vertex names, each face nondegenerate on the names, and three distinct outside names prescribing the circuit $T$. Write $X$ for the set of required triples, $K=|X|$ and $A$ for the number of triangles in the source disc. A filling is **irredundant** if no other one weakly decreases the multiplicity of every named face, zeros included, and strictly decreases at least one. The bare face needs no discussion. For a nonbare irredundant filling, $T\notin X$. Adjoin $T$ as a cap and split each vertex according to the components of its link. This is the normalized closed image $Y$. Edges and faces correspond bijectively under the projection to the actual names. Use
$$
             \mu(U)=v(U)-|U|/2,\qquad
           \mu(Y)=\mu(X)-1/2+w,                                    \tag{1}
$$
where a face list uses just its incident vertices and $w$ is the number of extra vertices on normalization.

Here are the forms, stated on $Y$. Cut along the graph $\Gamma$ of edges of degree at least three, separating the local fans. Record each piece by its rim word on the graph. The cap in the table is always in the **first** piece. Multiplicities in the last column are per face of the corresponding pieces, with the cap counted once.

| Form | Graph | Words in piece order | Multiplicities |
| --- | --- | --- | --- |
| I | triangle, all degrees four | $x^3,\ x$ | $1,3$ |
| II | two triangles | $x^2,\ x^{-1}y^2,\ y$ | $1,2,4$ |
| III | two triangles meeting | $xy^{-2},\ xy,\ x$ | $1,2,3$ |

The conventions for this table are as follows.

* Two triangles can be vertex-disjoint, meet at one vertex, or meet in one edge. In the last case the common edge has degree four in $Y$ and all other graph edges have degree three. With two triangles and no common edge all graph edges have degree three.
* For a connected graph all pieces are discs. Contract a spanning tree of the graph for reading words, retaining one private edge of each triangular loop, and in the common-edge case contracting the common edge. The letters $x,y$ are the two non-tree edges with chosen directions; for form I use just $x$. Read words cyclically up to inversion, with a consistent choice of letter directions and loop order. The words describe the circuits in the graph, **not** a requirement to identify two different physical rim sides at will.
* With disjoint triangles, the middle piece of II is an annulus joining the two loops; its word records one power on each rim, with the two basepoints joined along a path in the annulus. The end pieces are discs.
* Use actual simplicial complexes with connected links and the stated cut data. In the converse one may simply take distinct names on their vertices. No existence assertion is needed for arbitrary separate assignments of the geometry and the word orientations.

**Theorem 1.** Suppose $\mu(Y)\ge-1$. If an irredundant filling uses any face at least three times, then $\mu(Y)=-1$ and it has one of the three forms in the table. In particular no face occurs more than four times. Conversely in each form **with distinct names** the indicated multiplicities are necessary on every noncap face in **any** filling using only those requirements, and are simultaneously attainable.

Equivalently the same bound holds for $\mu(X)\ge-1/2$, with equality examples for the bound on uses already at that threshold. At this first negative level any witness forcing three uses has $w=0$. The distinction between signed chain coefficients and actual multiplicities matters: a bound on the coefficients alone would give a lower, not an upper, bound on the cost.

For instance take two triangular loops with one common vertex and attach three discs as in II, with coherent rim traversals in the indicated directions. The two successive substitutions $x=y^2,\ y=1$ use the middle disc twice and the last disc four times to fill $x^2$. The final disc can be just one triangle. To realize the longer words simplicially, on each rim give each edge a different private inner point, fill the triangles at the rim edges and the fans to consecutive inner points at the rim corners, and cone the resulting inner polygon to a fresh centre. This creates no unintended identifications. Links are connected: along each loop the passages join the two directions at a vertex, and at the joint the mixed word joins the two loops (the first piece and the last disc already join the two directions within each). This construction also works for I and for III with one common vertex. In III the last disc joins the $x$ directions, a $y^{-2}$ passage joins the $y$ directions, and a mixed passage joins the loops.

## 2. Inputs and reduction to a rational circuit

Work on the normalized complex. The following facts are used from [TR, §§2–4][TR] and the results cited there.

* The capped sphere lifts to $Y$. Its face adjacency across edges is connected, each edge has degree at least two, and the common edge graph of the two sides of any nontrivial face partition contains a cycle. Across an ordinary edge (degree two) the actual multiplicities agree, since two source faces with that same edge in common cannot have the same image. Multiplicities include the cap.
* A word expression of the cap in the edge graph by conjugates of triangular relators or their inverses gives a filling with at most the indicated individual face counts. In particular a spherical map built from discs and surfaces carrying the chosen faces once each, with remaining regions mapped to the graph, suffices when the cap occurs once. This uses the surgeries of [A rank charge, §3][R]. We may project the resulting words back to the names. Conversely the lifted map kills the cap rim in $Y$ punctured in $T$: remove the open source cap. The signed push-forward gives an integral two-cycle with coefficient one on the cap. Its coefficients are bounded in absolute value by the actual counts, with the same parities.
* For every nonempty proper face subset $P$ of $Y$,
$$
                    \mu(Y)-\mu(P)\le-1/2 .                          \tag{2}
$$
In particular the **loss** of the remaining set over $P$, its number of faces divided by two minus the number of new vertices, is at least $1/2$. Loss adds over successive extensions.
* For a minimal nonzero relative two-cycle support $D$ over old faces $P$, over $\mathbb Q$ or $\mathbb F_2$, with contact on old edges, let $r$ count the incidences on old edges and $b$ the sum of degrees minus two on fresh edges (i.e. the sum of the individual excesses). Then its loss satisfies
$$
          l(D\mid P)=\frac{r+b}{2}-1+\beta_1(P\cup D,P).             \tag{3}
$$
In particular $r\ge2$ and $b\ge0$. At equality $l=r/2-1$ the fresh edges are ordinary and cutting the old incidences gives a disc, with all interior vertices distinct, new and unrepeated. The rim maps to a closed walk. For a simple rim the disc is simplicial and meets $P$ precisely there.

A **rational circuit** here means the minimal support of a nonzero rational two-cycle. The main reduction will be

**Proposition 2.** If $\mu(Y)=-1$ and an irredundant filling has a face of multiplicity at least three, $Y$ is a rational circuit.

This is not assumed of the image. To prove it take a minimal binary cycle support $Z$ through the cap, by reducing the signed cycle modulo two. Minimality through the cap is absolute minimality, by subtraction. Therefore all degrees in $Z$ are even, its dual face adjacency is connected, and its binary second Betti number is one. Writing $B_Z=\sum_e(\deg_Z e-2)$,
$$
                  \mu(Z)=2-\beta_1(Z;\mathbb F_2)-B_Z/2             \tag{4}
$$
is integral. If $Z=Y$, it is also a rational circuit: any nonzero rational cycle on a proper subset can be cleared to primitive integers and reduced modulo two, a contradiction. Otherwise (2) gives $\mu(Z)\ge0$. At level two and at level one apart from a genuine projective plane, [TR, §2][TR] gives a sphere map using each face of $Z$ just once. This contradicts irredundancy. Section 3 handles a projective plane and §§4–5 handle level zero. Above $\mu(Y)=-1$ the conclusion on multiplicities already follows from [TR, Theorem 1][TR].

### One attachment fact

We will use [TR, Lemma 5][TR] in the following form. If the remaining loss over a nonempty old face set is $1/2$, the remainder is a disc with new interior on a simple triangle. The proof there only uses the remaining loss and the general properties in this section. Here are details also needed when the loss is one.

As long as the remaining loss is at most one, a touching minimal relative binary support exists. Indeed if none exists, the union of the relative supports has no old-edge incidences. Let $k$ count its components under adjacency across fresh edges and $\beta$ the relative two-cycle dimension. In each component take a first minimal support and extend by minimal nonzero restrictions of relative cycles on the faces not yet taken, each touching a previously taken edge. Restrictions are spanned by their minimal supports; hence one can continue by adjacency and each step raises the dimension on the taken faces by one. After each first step the new contribution pays at least two incidences at previously used edges: new edges start with at least two incidences, and one old incidence alone cannot support a binary boundary. Thus the fresh excess pays at least $2(\beta-k)$. Residual faces off this union touch the old faces in at least three incidences, and the $k$ components in at least three each, by the cyclic interface. The latter payments are additional fresh excess. The relative Euler formula with second Betti number $\beta$ gives loss at least
$$
            (2(\beta-k)+3+3k)/2-\beta>1 ,
$$
a contradiction.

Take such a minimal touching support. If not last, it has loss at most the remaining loss minus $1/2$ by (2). Fresh excesses are even by parity. With loss at most $1/2$, (3) leaves only:

* two incidences on the same edge, cost zero. This is an absolute binary circuit. Its own level is at most two by (4), so it meets the old part in exactly the one edge and its two vertices and is a sphere;
* three incidences on a triangle, cost $1/2$, an ordinary disc as in (3).

At the last step there must be at least three **different** old edges in the interface. For loss $1/2$ the result is the triangular disc. No earlier sphere on an edge can be present in this case: the last such sphere is joined at just one edge, and any triangle of the union lies entirely on one side, leaving an acyclic interface. This proves the attachment fact.

## 3. The projective-plane alternative

Let $Z=P$ be a projective plane containing the cap. Write $V$ for the rational relative two-cycle space supported on the exterior faces, with boundary on the edges of $P$. Restriction to the exterior gives an isomorphism
$$
                        H_2(Y;\mathbb Q)\simeq V,
$$
since both positive-dimensional homology groups of $P$ vanish rationally. Normalize the generator of the punctured plane's first homology so that the cap rim is twice the generator, choosing the sign of the boundary functional $\xi:V\to\mathbb Q$ so the signed exterior chain $v$ of the given sphere has $\xi(v)=2$. The sign has no effect on support.

First suppose $\dim V\ge2$. Then every minimal nonzero relative support is a proper subset of the exterior.

### Compatible choices with the same sign

A rational vector in a rational subspace can be written as a sum with positive rational coefficients of vectors on minimal supports in the same closed orthant, with no new nonzero coordinates. To see this, take a smallest support among nonzero vectors agreeing weakly with the signs. A smaller subspace support in it, even of other signs, would allow a perturbation up to the first zero, impossible. Subtract a positive multiple up to a first zero and repeat.

Thus $v$ admits a sign-compatible minimal relative cycle with positive $\xi$. Its support $U$ has loss at most $3/2$ over $P$, by (2) and $\mu(P)-\mu(Y)=2$. Apply the proof of [TR, Lemma 4][TR] at this bound. The old boundary has a nonzero punctured-plane class. With $r+b\le5$, it gives a once-only disc relation on a simple circuit of length at most five, after cyclic reduction of backtracks. To make the use precise: at three old incidences and cost $3/2$, the proof there rules out a punctured projective plane by a rational chain supported on the chosen faces with nonzero old boundary; we have this chain by construction. There is a small point about the bound for a **sub**support in that proof. In the exceptional three-incidence case $b=0$ or $2$, the only possible fresh exceptional edge is one of degree four. A proper binary subchain with boundary the old triangle would consume all three incidences, so its nonempty complement has no old incidence and meets it on at most that one exceptional edge. The chosen signed chain restricted to the complement has boundary supported on this one edge, hence zero. This contradicts rational minimality. Thus the binary subchain step needs no improved cost bound. The other cases only use (3), the upper bound on the cost, and minimality. The signed chain of the relation is a relative cycle and has nonzero boundary in the punctured plane. By minimality it uses the entire support with coefficients of absolute value one, and after choice of sign it is the desired sign-compatible vector up to rescaling.

The resulting circuit must be essential. If not, its plane disc must contain the cap, so that disc and the relation fill $T$ omitting the complementary Möbius band, with no increase anywhere. A simple essential circuit in the punctured plane has class $\pm1$ (cut along the one-sided loop). Hence the chosen vector with entries of absolute value one on $U$ has functional one. Subtract it **once** from $v$. The remainder is sign-compatible and integral and has functional one. Repeat the choice on that remainder to obtain $U'$. Occurrences used in the two choices together are now paid by the original multiplicities, including any overlap.

For the two resulting essential circuits, if identical, cut the plane along that circuit and use the two relations. For distinct circuits we claim the overlap graph has at most two components. This holds for lengths at most four by [TR, §3][TR]. If one has length five, say the first, its five different old incidences exhaust the bound; its support has loss $3/2$. By the attachment fact the rest off $P\cup U$ is an ordinary disc on a triangle. If $U'=U$ we may use the same relation and circuit, since their signed supports and positive normalizations agree. Otherwise $U'$ must use the whole remaining disc by ordinary propagation. Its boundary on $P$ can use, off the five-cycle, only edges of this last triangle that lie in $P$. If all three lie there, the last disc by itself is a relative cycle, so it is all of $U'$ by minimality. A triangle and a five-cycle have at most two intersection components: if all three vertices are common, two are consecutive on the five-cycle. If at most two edges of the triangle lie in $P$, the second circuit has at most two edges outside the first, also giving the claim.

Perturbing each common path or point in a separate small disc leaves at most one crossing there. The number of crossings is odd by mod-two intersection in the plane, so there is exactly one. Cutting along the first circuit gives a disc split by the second into two discs, each with one copy of each circuit in its boundary. Keep the disc containing the cap centre. As in [TR, §3][TR], make the perturbations in a thin neighbourhood of the graph and collapse it back, retaining one inner disc per old face. This fills $T$ using both relations once and no other plane face twice. We have thus contradicted any irredundant multiplicity above two.

### A possible zero on the plane

If $\dim V=1$, the actual signed cycle is minimal on its support, but might have zero coefficients, even in the plane. This is why we distinguish its support from $Y$. If proper, its level is at least $-1/2$ by (2), also after separating its own vertex links. By the elementary classification of rational circuits in §6 below, either a sphere expression realizes the absolute signed counts (impossible by irredundancy), or this normalized support is a torus with every signed magnitude one. In the latter case the support before normalization has integral level at least zero, so there were no vertex splits and the level is zero. It is also a minimal binary support containing the cap by connected face adjacency across ordinary edges. This returns us to the case in the next section. These applications of §6 use no assertion of Proposition 2.

## 4. At most two attachments at binary level zero

Suppose $Z$ in (4) has level zero. We prove directly that no irredundant count above two is possible. If there is no exterior, ordinary adjacency is connected as in [TR, §4][TR]: the at most two exceptional edges form a forest, on which the binary boundary of any such component vanishes. The cap then forces all multiplicities one. Otherwise the remaining loss is exactly one.

### The attachment list

Follow §2 with $Z$ as old faces. Any first step not a sphere on just one edge is either a triangular disc leaving loss $1/2$, hence followed by the last triangular disc, or itself the last step. In the latter case (3), parity and a cyclic interface force $r=4,b=0$ and an ordinary disc on a simple square. Indeed $r=3$ gives half-integral nonintegral loss, a fourth incidence duplicating a triangular edge would leave exactly two singly used edges in the binary boundary, and four distinct edges forming a circulation give a square.

Here are all the possibilities for the exterior.

1. Two successive triangular discs. No preceding sphere is possible: across the separation of the last such sphere at its edge, place each new disc successively on the side containing its triangle, as in §2.
2. A square disc on $Z$.
3. One sphere attached on a single edge $ab$ of $Z$, then a square disc along $aubv$, with $u$ exclusive to the sphere and $v$ exclusive to $Z$.

For the last assertion suppose spheres on edges precede a square. Assign each sphere to a parent among previously attached spheres and $Z$ containing its joining edge, making a rooted tree. Across each tree cut, the two unions before the square meet exactly at the corresponding edge with its ends: this follows inductively since an entire new sphere meets the preceding union in just that edge. The square must use vertices exclusive to both sides, or its disc could be put on one side leaving an acyclic interface. Thus the joining edge is one of the two diagonals, with the other two vertices of the square exclusive to opposite sides. Take the last attached sphere and call its exclusive vertex $u$. This vertex is new at its attachment, so no earlier joining edge uses it. Consequently **all** joining edges are the other diagonal $ab$. Each sphere now has private vertices off $a,b$, and so does $Z$. Each of these blocks must contain a square vertex off $a,b$, or it meets the rest in only the edge. There are only two such vertices, giving case 3.

### How many times to use an attaching disc

We reduce the list to one or two simple circuits on $Z$. Work in the surface model below. For a single circuit $\alpha$ we will use a relation at most twice, and only require two if $\alpha$ is nonzero in $H_1(Z;\mathbb F_2)$. In case 2 the relation is the square disc. If $\alpha$ is nonzero, its disc uses are even by the binary push-forward: all disc coefficients agree, and coefficient one would make the rim bound on $Z$.

In case 3 split the sphere along the triangle $a$–$u$–$b$–$a$ into two discs. A relation on the triangle $avb$ is obtained by adjoining either one to the square disc. At most two copies can be made, using a different side of the sphere each time. If $avb$ is nonzero in binary first homology on $Z$, the square uses are even: modulo two, replace the two-edge path through $u$ by $ab$ in its rim, using one of the sphere discs. Equivalently retract the sphere into $ab$ fixing that edge and push forward the rim. Thus both copies are paid if needed. Homotopically, in the original punctured complex the sphere contributes no relations on $Z$ and the square adds just that triangle relation, by van Kampen.

In case 1 let $D_1$ attach on $\alpha$ and $D_2$ on $\beta$. The latter triangle is entirely in $D_1$ or entirely in $Z$, since the intersection is a complete triangle graph. If in $D_1$ (including $\beta=\alpha$), it bounds a subdisc $D_0$ there. This second attachment gives no further relation. One may use $D_1$ once and another copy with $D_0$ replaced by $D_2$. If $\alpha$ is homologically nonzero, every face of $D_1$ outside $D_0$ has even multiplicity: replace the binary chain from $D_2$ by the corresponding multiple of $D_0$. This verifies the individual budget even if $D_0$ touches the outer boundary. Otherwise in case 1 there are two different triangles on $Z$, each with its own disc and constant binary coefficient. Their classes with these coefficients sum to zero on $Z$.

In all cases the cap rim must be trivial in the punctured $Z$ with these one or two relations imposed. All uses here and below can be taken in either orientation, with graph conjugations. Replacing a cyclic word by another homotopic in the graph has no face cost.

## 5. Cutting the level-zero surface

Use the surface reduction of [TR, §4, (9)][TR]. Cut $Z$ along its exceptional forest, separate fans and cap the new rims into that forest. Ordinary adjacency gives a connected closed surface $S$. Its Euler characteristic is at least that of $Z$; indeed each cut incidence gives one corner, at least one cap per forest component pays for the old vertices minus the old edges there, and additional fan splits only help. A sphere would already fill the cap within $Z$ with one use per face. By (4) this leaves precisely the following possibilities:

* $Z=S$ is a torus or Klein bottle;
* $Z$ is obtained from a projective plane $S$ by identifying one pair of vertices;
* $S$ is a projective plane with one artificial capping disc over a single degree-four edge $ab$ of $Z$. Its four rim vertices go alternately to $a,b$, and outside this rim there are no other identifications. Indeed here $\chi(Z)=1$, so equality is necessary in the Euler bound.

The centre of $T$ is kept as a puncture in all these models. We give separate arguments for the price constraints; a statement that the group relation vanishes would not by itself give those constraints.

### An ordinary surface

For one simple circuit cut along it and cap the resulting rims. The closed component containing the puncture must be a sphere. Indeed collapsing the circuit, which computes the disc attachment up to homotopy, gives the capped cut surfaces with their cap centres identified, up to homotopy. The punctured component group is a free factor, and its puncture rim is nontrivial in positive Euler genus by the surface presentation. The sphere uses the other old faces at most once and the new relation once, or twice in the nonseparating case; in that case the circuit is nonzero in binary homology.

For two distinct triangles, their graphs are disjoint or meet in one vertex or one edge. Contract a shared edge if present. The union is now two disjoint circles or a bouquet, and imposing the two relations amounts to collapsing each connected component of the union. Cut out its thin regular neighbourhood, keeping a smaller disc in each old face. After capping the complementary pieces the component of the puncture must again be a sphere by the same free-factor argument. Indeed the neighbourhood collapses to the graph, and after the graph contraction the boundary circles on each component of the complement collapse to points, with some of these points identified. Trace each boundary of the puncture component on the graph. For each of the two circuits, the number of required traversals is the number of sides of a fixed unshared edge along this component: it is at most two. This follows by following each of the two loops from one visit to the bouquet point to the next; a collapsed common path is restored on lifting, up to conjugation. Each traversal can be filled with one copy of its disc. Collapsing the thin neighbourhood back as in §3 costs at most one occurrence of every other old face.

If two copies of a relation are requested, the two sides of that unshared edge abut the same complementary component. On the binary chain of the actual sphere the old-face coefficients are constant on that component, by propagation across edges off the two circuits. At the unshared edge they therefore agree, forcing the attached disc's coefficient to vanish modulo two. Thus both uses are available. This argument includes tangencies and shared edges.

### One identified pair

Write $p,p'$ for the two preimages. A simple circuit lifts either to a simple circuit or to a simple arc from $p$ to $p'$. In the fundamental group use an extra interval joining the two points and then contract it: before imposing the new relations the identification adds one free generator, also with $T$ punctured. A nonlifting circuit uses that generator just once, up to conjugation and inversion.

For one circuit a nonlift would simply eliminate the free generator and would not kill the cap. A lift is handled in the ordinary surface. With two triangles, two lifts are likewise handled there. With just one nonlift the other must kill the cap by itself; if that other relation needs two uses, the nonlift has coefficient zero modulo two by the free generator, and the binary class of the lift is nonzero, so its coefficient also vanishes.

If both are nonlifts, use both arcs from $p$ to $p'$. Their difference reduces to a simple circuit. Indeed both paths have length three, and a common internal vertex next to $p$ on one cannot be next to $p'$ on the other: the two distinct edges would have been identified, whereas splitting preserved edges bijectively. Common portions are therefore initial or final, and the paths are not identical. Eliminating the free generator using one relation leaves just this difference up to conjugation. Each traversal of the reduced circuit can be paid with one copy of each disc in the original graph. If the circuit is nonseparating on $S$, its binary class remains nonzero on identification, and the two attaching classes are independent: both have free coordinate one and their sum is nonzero. Thus in this case both discs are available twice. The surface argument now applies.

### One artificial disc

Here one can identify the fundamental groups, also punctured, by comparing the contraction of the artificial disc on $S$ with contraction of $ab$ on $Z$. Both are homotopy equivalences to the same quotient. Any added arcs inside the artificial disc map into $ab$ and have no face cost.

A triangular circuit lifts to a simple curve after at most one joining arc in the artificial disc: if it uses both ends it uses the edge itself, and otherwise there can be a break only at one of the ends. Use a straight chord between distinct required positions of the four-corner rim in a round model, or just the single position if it is unchanged. The same holds for a square except possibly if it contains $a,b$ as opposite vertices. In that case use up to two joining arcs. If there is a crossing, the lifted walk splits there into two simple loops meeting once. Indeed only two alternating pairs of distinct rim positions can produce the crossing. The loops are both essential by binary intersection in the projective plane. The two exterior paths in this case run from $a$ to $b$; between successive visits to the crossing each one closes by the arcs inside the artificial disc.

Cut along these two loops as in §3. They divide the plane into two discs, each using the two loops once in its boundary. In the punctured plane the two simple loops give classes $\pm1$ in the infinite cyclic group. The square word must kill the cap class of magnitude two, so its sum of these two classes is not zero; the orientations agree in this group. The disc containing the puncture has that same pair of orientations up to simultaneous reversal, since its boundary too has magnitude two in the punctured plane. Its boundary is therefore the square relation up to conjugation and inversion, not a sum requiring two uses. This gives a once-only expression. Without the crossing use the ordinary single-circuit argument, including the binary payment since the contraction comparison also identifies binary homology.

For two attaching triangles the lifted simple curves have at most two components of common graph, allowing interior crossings of chords as intersection points. Outside the artificial disc the intersection away from its rim is contained in at most one common edge or a vertex, since the two original triangles were distinct. If that edge is incident to the rim, its ends lift consistently, since each nonexceptional edge is preserved. If it is off the rim, any common exterior vertex belongs to it. On the closed artificial disc each curve meets it in at most a single chord or point, so their intersection there is connected if nonempty. These claims also apply to a curve disjoint from the artificial disc.

If either lifted curve bounds a disc containing the puncture, use that relation once. A curve bounding a disc missing the puncture imposes no relation in the punctured group. If just one essential lift is available, it needs two uses and these are available by binary homology. If both are essential use both once by the at-most-two-components argument of §3. If neither is essential and neither encloses the puncture, its rim cannot have been killed. This exhausts the cases, and proves Proposition 2 subject only to the rational classification used in §3. $\square$

## 6. Small rational circuits

We give the promised classification independently of the preceding reduction.

**Lemma 3.** Let $W$ have connected links and be a rational circuit of level at least $-1$, and let a primitive integral cycle have coefficient one at a chosen cap. Then either:

* all magnitudes are one, all faces are connected across ordinary edges, and, if $\mu(W)\ge-1/2$, either $W$ is a torus or there is a sphere expression using each face once;
* the circuit has a sphere expression at that cap with counts bounded by the absolute coefficients, all at most two;
* $\mu(W)=-1$ and $W$ has one of the three forms in §1, with the same conclusion on attainment of its indicated counts.

In the lemma a sphere expression includes a map into the edge graph off the specified faces. Only the existence of the expression at the chosen cap is asserted.

**Proof.** All edges have degree at least two. Face adjacency is connected and $\beta_2(W;\mathbb Q)=1$ by minimality. With $B$ the sum of edge excesses,
$$
              \chi(W)=2-\beta_1(W;\mathbb Q),\qquad
                       B=2(\chi(W)-\mu(W))\le6 .                    \tag{5}
$$
Use $\Gamma$ for the exceptional graph as in §1. Its odd-degree-in-$W$ edges form an even subgraph, as the binary boundary of the sum of all faces. If $\Gamma$ is empty, $W$ is a closed orientable surface: orientation follows from propagation of the everywhere nonzero signed cycle. Its Euler characteristic is at least $-1$, giving the first two alternatives. Otherwise cut as in §1. All pieces have boundary and are orientable by the same propagation. At a vertex off $\Gamma$ the connected link is a circle. At one on $\Gamma$ its link is connected with one or more branch points, so cutting leaves intervals, and no isolated uncut circle. Thus all vertices over $\Gamma$ on the pieces are rim corners.

Let $m$ be the number of pieces, $k$ the number of graph components, $q=\beta_1(\Gamma)$, $h$ the total number of rims and $g$ the sum of Euler genera of the pieces. For each piece take the sum of its oriented rim chains, regarded as a vector of the cycle space of $\Gamma$. The $m$ columns so obtained have a one-dimensional relation space, generated by the signed fundamental coefficients of the pieces in our cycle. Indeed coefficients are constant in oriented faces of each piece, and only the graph conditions remain. Also the incidence graph of pieces and graph components joined by the rims is connected. Therefore
$$
  m\le q+1,\qquad h\ge k+m-1,\qquad
  \chi(W)=k-q+2m-g-h\le1+m-q-g\le2-g.                              \tag{6}
$$
The characteristic formula follows by gluing along circles, or counting interior cells of the cut pieces. For $\chi(W)=2$ all inequalities are equalities: in particular all pieces have genus zero and the incidence graph is a tree.

We detail how we use words from this cut. A disc supplies its rim relation at the expense of each of its faces once. Conversely if this word is expressible by other relations, a marked face in the disc can be isolated using every other face once. The analogous expression for an annulus uses one joining path between the rims, traversed in opposite directions. It can be chosen in its edge graph. In making a substitution on a rim one may cyclically permute, invert, or conjugate the whole relation. Collapsing a forest to read the graph loops amounts to a choice of free generators, so a word identity there gives the corresponding graph identity without using extra faces. If a piece itself has the cap, use the punctured version of its relation. In the only case below with an annulus bearing a mark and both rims on one graph circle, cap each rim separately with a disc instead of forgetting the joining path.

### Rank at most one

When $m=1$ all signed magnitudes are one and the sum of the oriented rims is zero. Thus all edge degrees are even. There are at most three graph edges, so the graph is a forest or a triangle. Here $B\ge2$ and $\chi(W)\ge0$. If the graph is a triangle then $B=6$, $\chi(W)=2$, impossible by (6) with $q=1,m=1$. For a forest, (6) and $g$ even leave the following possibilities. If $g=0$, all rim words die in the forest, so capping them gives the required sphere. If $g\ge2$, then necessarily $g=2,\chi(W)=0$, $B=2$ and a single edge of degree four, and there is exactly one rim. This is allowed in the first alternative since its level is $-1$. In all one-piece cases the actual counts on an irredundant normalized image are forced equal across ordinary edges.

We may now assume $m\ge2$; hence $q\ge1$. List the possible graphs using (5). The odd-excess edges are empty, a single simple circuit of length three to six, or two triangles with disjoint edge sets. In the empty case at most three edges are available, giving just a triangle to achieve positive rank. With one odd circuit at most one extra edge is possible, giving a second independent circuit only if the odd circuit is a square and the extra edge a diagonal. Thus $q\le2$; at rank two we have $B=6$ and exactly the graphs of §1 with two triangles.

Let $q=1$. Then $m=2$, and the columns in a cycle basis are nonzero integers $a,b$. There is a degree-three edge on the graph cycle unless the graph is just a triangle with three degree-four edges. For any cycle edge the sum $|a|+|b|$ is bounded by its degree and has the same parity. Thus at a degree-three edge the exponents have magnitudes one and two, and in the degree-four case they have magnitudes $1,1$ or $2,2$ or $1,3$ up to order. The absolute cycle coefficients, in their primitive ratio $|b|:|a|$, include a one at the marked piece.

Since $B\ge3$, we have $\chi(W)\ge1$. If $\chi(W)=2$, there are two discs when $k=1$. If $k>1$ the second graph component must be a lone edge. Both pieces must reach the graph cycle, so one is a disc and the other is an annulus with its second rim mapping to this lone edge. Cap that rim in the edge. In all cases we have the two power relations: the exponent at the mark is a multiple of the other. Make the substitution the required number of times. This gives the sphere expression, with more than two uses only for form I.

If $\chi(W)=1$ we have $B\le4$, so the graph is a single triangle or square, all degrees three. By (6) the pieces are a disc and an annulus, of total rim count three. The exponents of magnitudes one and two saturate every edge. In particular no two occurrences of the same edge cancel in the same oriented piece. Every rim thus traverses the cycle at least once, and they each traverse just once. The annulus carries the exponent of magnitude two and thus the mark. Cap each of its rims separately using the disc once. This gives exactly the claimed sphere.

### Rank two

Here $\chi(W)=2$, $m=3$. For a connected graph we have three discs. If there are two graph components, there is an annulus joining the two circles and two discs. One disc must be on each circle: otherwise the other circle would give a single nonzero column entry in its row (three rim incidences on a private edge, of odd total), contrary to a relation with full support.

Read the two rows of the coefficient matrix using the private non-tree edges, one from each triangle. Each has three rim incidences; its absolute row sum is odd and must be at least two, since its nonzero entries cannot be supported on just one piece. Thus the sum is three and the signed row realizes **all** its incidents without cancellation. Each nonzero letter occurring in the word for one piece has consistent sign in that piece, including for the joining annulus where one reads its rims separately. Each row, up to signs and order, is either $(2,1,0)$ or $(1,1,1)$. Both cannot be full: up to row signs two full independent rows of signs differ in just one entry, and subtraction forces a zero coefficient in the relation.

Suppose both rows omit one entry. They omit different entries since a zero column would itself be a proper relation. Up to signs and order, the two pure words are $x^i,y^j$, $1\le i,j\le2$, and the mixed piece has $3-i$ occurrences of $x$, $3-j$ of $y$. For the disconnected graph this mixed piece is the joining annulus. The cases are:

* $i=j=1$. In order pure, mixed, pure the magnitudes are $2,1,2$. For a mark in the mixed piece use the two pure discs once per occurrence of their letters, regardless of interleaving. For an annulus do this on each rim.
* $i=j=2$. The magnitudes are $1,2,1$. Use the mixed relation twice, one for each letter of the marked power, to replace it by the other power up to inversion and conjugation. Use the remaining disc once. In an annulus use the joining path for the conjugation.
* $i=2,j=1$ up to interchange. The magnitudes are $1,2,4$, and the cyclic mixed word has one $x$ and two $y$ of the same sign. This is II, and substitution as in §1 gives the counts. The same proof works for the annulus.

Finally suppose one row is full. The graph is connected. Invert and rotate the three words and choose letter signs to write
$$
                    x,\quad xy,\quad xy^{2\epsilon},\qquad
                                \epsilon=\pm1 .
$$
For the positive sign the magnitudes are $1,2,1$. Either end can be marked: use $(xy)x^{-1}(xy)=xy^2$ or $(xy)(xy^2)^{-1}(xy)=x$. For the negative sign the magnitudes are $3,2,1$. This is III after reversing order. Use the middle word twice to replace both occurrences of $y^{-1}$ by $x$, then use $x$ three times. This completes Lemma 3. $\square$

**Proof of Theorem 1.** Proposition 2 reduces the only outstanding case to Lemma 3. Ordinary propagation on a single piece precludes a third use. In the other cases the sphere expression uses no more of each face than the original filling, since the signed cycle itself is primitive (the cap has coefficient one) and bounds these prices from below. Irredundancy forces attainment with those exact counts, and only the three stated forms allow a third use.

Conversely, for the simplicial models in the table the column conditions used in the proof give a one-dimensional space of cycles and the indicated absolute coefficients, uniquely after fixing the coefficient at the cap. The word substitutions yield a filling with these prices, so they are attained. With distinct names, every filling using only the given requirements has a signed push-forward to this same complex, hence must pay at least these counts individually. Finally if $\mu(X)\ge-1/2$ then (1) gives $\mu(Y)\ge-1$, and in the case of three uses necessarily $\mu(X)=-1/2$ and $w=0$. $\square$

## References

* [R] [A rank charge for repeated faces of a filling disc][R], §3.
* [TR] [Two uses suffice at nonnegative level][TR], §§1–4.

[R]: logarithmic-reuse.md
[TR]: two-uses-are-enough-above-zero.md
