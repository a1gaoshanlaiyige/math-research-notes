# Exact spectra of essential triangles
## A sharp clipping scale on closed surfaces

*Research manuscript. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 给定闭曲面，要求各类本质三角圈的数目**恰好**等于给定向量。我们证明一个有限表就够：除去每个圈一份的顶点成本后，把每个数截到同一个上限不改变答案，连无解的情形也保留。上限的最优量级是欧拉亏格的 $`3/2`$ 次方，与类型的个数无关。困难在反向压缩：合并一条边虽然可以把一对圈合为一个，却可能让先前消失的别类圈复活。我们在生成史中找到长链的内部边，两端都只看见同一组三个祖点，从而排除复活。

## 1. Exact data

Let $`S`$ be a closed connected surface of Euler genus $`g=2-\chi(S)>0`$. Use finite simplicial triangulations and count simple, unoriented, non-null-homotopic three-cycles. Partition them into $`h`$ types invariant under homeomorphisms of pairs (surface, cycle). For $`q\in\mathbb Z_{\ge0}^h`$, let $`N(q)`$ be the minimum number of vertices of a triangulation with **exactly** $`q_i`$ such triangles of each type $`i`$; put $`N(q)=\infty`$ for impossibility. Write $`|q|=\sum q_i`$ and $`q\wedge l=(\min(q_i,l))_i`$.

**Theorem 1.** Set $`A=\lceil130g^{3/2}\rceil`$. For all $`q`$,

```math
 -A\le N(q)-|q|\le1500A\quad\text{if finite},\qquad
 N(q)-|q|=N(q\wedge L)-|q\wedge L|,\qquad L=10000A .            \tag{1}
```

The identity uses extended integers, so it decides feasibility as well. The order $`g^{3/2}`$ of the uniform clipping level cannot be reduced, even with just one type and even considering orientable and nonorientable surfaces separately.

There is a stronger quantitative statement about **each** realization. Let $`T`$ have $`n`$ vertices and profile $`q`$; write $`d=n-|q|`$. Up to $`7A+6(d+A)`$ exceptions, the triangles can be charged to distinct contractible edges of $`T`$, so that contracting any one of the latter decreases its type count by exactly one and leaves the other counts unchanged. At any such edge there is also a single split which increases just that count by one. This is a supply of individual moves, not a statement that all can be performed simultaneously.

Arithmetic consequences are given in §6. In particular the number of distinct profiles at order $`n`$ is eventually polynomial in $`n`$ without periodic corrections. Our proof uses [Finite certificates for essential triangles, §§2–3](finite-certificates-for-essential-triangles.md), abbreviated [F]. Its lower-bound certificates alone would not imply (1), since they allow arbitrary extra triangles.

## 2. Histories with all eventual triangles marked

Here are the facts from [F] we use. A contractible edge has precisely the two common neighbours of its two incident faces; the tetrahedral sphere exception does not occur. Its inverse operation splits a vertex between two distinct neighbours, the **anchors**. Its closed link arcs between them go to the two copies; add their joining edge and the two triangular faces at the anchors. Every essential triangle after a split projects to a nondegenerate essential triangle of the same type before it. A triangle can have zero, one or two lifts. Only the triangle on the split centre and both anchors can double; a loss requires alternating endpoints in the old link.

Reversing a complete contraction sequence gives a split history from an irreducible triangulation $`I`$, with $`i\le13g-4`$ vertices by [Joret–Wood, Theorem 1](https://arxiv.org/pdf/0907.1421#page=2). There are at most $`42g`$ edges by Euler's formula. Thus there are at most $`A`$ triangles even counting all graph triangles: if $`B`$ is the adjacency matrix and $`e`$ the edge count, their number is

```math
 \tfrac16\operatorname{tr}B^3\le\tfrac16(2e)^{3/2}\le A,
```

by the real eigenvalues and the second moment. Give every eventual essential triangle the colour of its individual ancestor in $`I`$; a colour determines the type, but is not intrinsic.

Mark all the final essential triangles, and at each intermediate stage mark just their images without repetitions. A step is productive if it increases the number of marks, necessarily by one. If $`b`$ colours survive, there are $`|q|-b`$ productive steps; hence the number of remaining steps is

```math
 u=n-i-|q|+b=d+b-i\le d+A .                                     \tag{2}
```

In particular $`d\ge-A`$. By the interchange lemma of [F] one may place all productive steps first and group them into successive runs by colour, preserving the final triangulation, all marks at the two ends and the composite projection. Indeed a later productive split can be moved across any preceding split. In the two-step terminal map the preceding split edge has a unique lift. Contract that lift first: the other edge remains contractible on projection, and the two marked copies of the later triangle still have distinct images. Thus productivity moves earlier, and if both steps were productive the colours of their increments exchange.

For a surviving colour $`t`$ with $`r+1`$ final triangles, its run has $`r`$ steps. Before the run the colour has exactly one essential representative $`\tau=ABC`$, not just one marked representative. This is because no earlier step in the grouped prefix could have doubled any triangle of this colour. After the run there are exactly $`r+1`$ representatives and all are marked. In fact each step can add at most one, and the marked count for the colour has already increased by $`r`$.

## 3. Three paths in a run

Project the run to its initial triangulation $`T_0`$, so that its three special vertices are $`A,B,C`$. Each step splits one vertex over one of these, with anchors over the other two. Call a vertex outside the three fibres exterior during this run.

**Lemma 2.** At the end $`T_1`$ of the run the edges within the three fibres form three paths, allowing isolated vertices, with $`r`$ edges in total. No internal vertex of these paths has an exterior neighbour. Every path edge is contractible and has a marked twin pair: for its endpoints $`z,z'`$ and its common neighbours $`p,q`$, both $`zpq`$ and $`z'pq`$ are marked triangles of colour $`t`$.

**Proof.** For a vertex over $`A`$, the cyclic link consists of a nonempty block over $`B`$, a sector, a nonempty block over $`C`$, and a second sector. Each sector consists of a string of exterior neighbours, possibly empty, or one neighbour over $`A`$ and nothing else. The assertion holds initially. A split over $`B`$ or $`C`$ changes a neighbour in its block to one or two consecutive copies. A split of the vertex itself assigns one sector to each child, with its two nonempty blocks ending at the anchors, and supplies the other sector as the singleton consisting of its twin. A split of a same-fibre neighbour merely replaces that neighbour by one child, not both. This proves the assertion cyclically in the three roles. In particular a degree-two vertex in its own fibre has no exterior neighbours. Splitting extends a path at an end or replaces one internal vertex by two consecutive ones, since the two path neighbours lie in different sectors.

Each created path edge has a unique lift throughout the rest of the run. To see the full assertion about it, move all subsequent productive steps of this run ahead of its creation by adjacent interchanges, keeping their relative order. In each interchange the earlier edge, now created later, is exactly its unique lift by the proof recalled in §2. Thus its final lift is the last split edge in another history with the same run endpoints and projection. Both final copies of that doubled triangle are marked, by productivity. This works for each of the $`r`$ distinct edges, since old edges project to edges while each newly created one projects to a vertex at its creation. $`\square`$

There is a useful permanence property. Over any internal path vertex $`z`$ every later vertex has neighbours projecting into the three fibres at $`T_0`$, since split projections take edges to edges or vertices. Consequently **every later essential triangle using any descendant of $`z`$ has colour $`t`$**: it must project to $`ABC`$. In particular after this run no operation in the rest of the productive prefix can use $`z`$ as centre or anchor, since it would have to double a triangle of that colour. Thus $`z`$ persists unchanged through that prefix. The sets of internal vertices so obtained in different runs are disjoint: each is on a marked triangle at the end of its run and only its own colour can contain it.

If $`r\ge4`$, there is at least one internal vertex among three paths. By marking, some final triangle of colour $`t`$ uses a descendant of this vertex. We call such a descendant **private to the colour**; it can be on many triangles, but none of any other colour.

## 4. Clean contraction, without resurrecting old triangles

Discard path edges touching either end of their path. This costs at most six per run. Every remaining edge has two internal endpoints. They persist untouched through the rest of the productive prefix. Project the three vertices (centre and anchors) of each of the $`u`$ suffix operations back to the end of that prefix. Discard all remaining edges incident to any of these at most $`3u`$ projected vertices. This costs at most $`6u`$ more, since the relevant paths across runs have disjoint internal vertices. Call the remaining edges clean.

For clarity, the two endpoints of a clean edge are never used as centres or anchors after their run. They remain joined and have precisely two common neighbours throughout. Indeed a common neighbour can only be replaced by one copy, since it cannot use either endpoint as anchor. The two endpoints are consecutive in the link of that neighbour by the incident face, so they go to the same copy. A vertex not previously common cannot furnish a new common neighbour. Both marked twin triangles survive with this same pair of common neighbours, updated at each step: their marked lifts exist and are unique since the endpoints cannot be used to double either. Splitting one endpoint between these two neighbours now doubles its marked triangle without losing any essential triangle. The short link arc has just the other endpoint inside, and no essential triangle uses the joining edge.

**Lemma 3.** Contracting a clean edge in the final triangulation removes precisely one copy of its type, making no other change to the exact profile.

**Proof.** Write $`e=zz'`$ for the edge, $`T_0,T_1`$ for its run endpoints, and $`Z`$ for the merged vertex. Two essential triangles coincide after the contraction only if their other two vertices are the common neighbours of $`z,z'`$. Thus the marked twin pair gives the one and only loss by identification. The issue is whether contracting $`e`$ revives triangles not present in the final map.

Contract $`e`$ throughout the sequence from $`T_1`$ onwards. This gives a history of the quotients by the same subsequent splits, with $`Z`$ never a centre or anchor. Indeed each later split edge still has distinct endpoints and two distinct anchors disjoint from $`Z`$. Its contraction gives the previous quotient by commuting the two vertex identifications, and the edge count drops by three, proving contractibility. This reasoning does not assume that the later step was productive.

By Lemma 2 and interchange, $`T_1/e`$ is obtained from $`T_0`$ by $`r-1`$ steps of this colour, with the old projection factored through $`T_1/e`$. The number over $`\tau=ABC`$ in $`T_1/e`$ is exactly $`r`$: at most that by the number of splits, and at least that by projecting all $`r+1`$ marked representatives with only one coincidence. Hence every essential representative of $`\tau`$ in $`T_1/e`$ already comes from a marked one in $`T_1`$, and has an eventual essential lift in the final quotient coming from the original final map.

A triangle in the final quotient not obtained from the final map must use $`Z`$, since all edges off $`Z`$ are unchanged. If essential, its projection to $`T_0`$ is exactly $`\tau`$, by the internal-vertex property of both endpoints and nondegeneracy. Thus in $`T_1/e`$ it projects to one of the representatives just considered, through $`Z`$. Such a representative has at most one lift throughout the quotient history, since $`Z`$ never serves as centre or anchor. That lift was already accounted for. This rules out resurrection. $`\square`$

For each run at most $`1+6`$ of its final $`r+1`$ triangles are unpaid by path edges before the suffix charge; this also covers a colour with $`r=0`$. The clean edge count by type therefore proves the quantitative statement of §1, using $`b\le A`$ and (2). The charge only means that there are enough distinct edges of the corresponding type; no extra incidence assertion is needed.

## 5. A bounded cost for every feasible profile

We still need to control $`d`$ independently of the requested profile. Simply discarding the suffix in (2) can leave extra triangles. Instead we sparsify on the surface itself.

**Lemma 4.** If a simple graph $`G`$ embedded in $`S`$ is a union of simple triangles with at most $`E`$ edges, there is a simplicial triangulation of $`S`$ containing that embedded graph and having **exactly** the essential triangles of $`G`$. For $`E>0`$ and $`G\ne\varnothing`$ one may use at most $`65g+113E`$ vertices; for $`G=\varnothing`$ one may use at most $`65g+60`$.

**Proof.** Assume $`G`$ is simple, as it is throughout the application, with no other vertices. For each edge put a separate new point on each local side and use a triangle joining that point to the ends of the edge. Around each old vertex put a new point in each sector between consecutive side points. Join this sector point to the old vertex and the two side points, filling the two incident triangles at the old vertex. This triangulates a closed regular neighbourhood of the graph. The construction uses the actual local sides and sectors, without requiring an orientation. At most $`4E`$ points are added. The boundary consists of simple cycles of alternating side and sector points, of lengths at least four: the two sectors met by an edge-side point belong to different original endpoints, and a sector uses two distinct side points. Every three-cycle here containing a new point is a face. The old vertices number at most $`E`$ by minimum degree two.

For the complementary compact surfaces, write $`b'`$ for the total number of boundary circles, so $`b'\le E`$, and cap temporarily. The sum of their Euler genera is at most $`g`$, by Euler characteristic and connectedness of the gluing graph (each surplus gluing adds two to the Euler genus). For each component with capped Euler genus $`g_j`$, take a closed model with at most $`10(g_j+1)`$ vertices. This follows by connected sums with a six-vertex projective plane or a nine-vertex torus, starting from a sphere. Explicit models use the projective plane with vertices $`\infty,0,\ldots,4`$ and faces $`(\infty,i,i+1),(i,i+1,i+3)`$ modulo five, and the torus of §6 with $`m=3`$.

To make the holes of a component, first ensure at least as many faces as holes by insertions in faces, using at most one new vertex per hole. In each selected face create a private inner triangle and triangulate the annulus by splitting the three quadrilateral strips. Remove the inner face and subdivide its rim edges, also splitting incident faces, to reach the specified length. This gives the required topology with disjoint holes; choose the boundary identifications to match the original surface, including any twists. The number $`V`$ of complementary triangulation vertices, including boundary vertices, is at most

```math
 V\le10g+14b'+4E\le10g+18E .
```

Use barycentric subdivision relative to the boundary in these complements. A simplex of the subdivision consists of a boundary simplex (possibly empty) joined to a chain of nonboundary cofaces; a triangle in its graph involving a barycentre of a nonboundary simplex is automatically a face, since the barycentres are comparable and the original vertices of such a three-cycle span a boundary simplex. Among boundary vertices no new edge is introduced. The two triangulations therefore meet in just their common boundary, and no three-cycle can mix the two interiors. In a triangulated compact surface the total number of edges and faces here is at most $`5V+5g`$, by Euler's formula before capping and the face-edge incidence count. The bound is consequently $`5E+6V+5g\le65g+113E`$. With the empty graph just take an ordinary barycentric subdivision of the closed model. $`\square`$

Now take any realization of $`q`$. For a type having a colour with at least five representatives, keep just **one** triangle, chosen with a private vertex of that colour as in §3. For all other types keep every triangle. There are at most $`4A`$ kept triangles: charge one to a chosen large colour, and at most four to each remaining colour of an entirely kept type. Take $`G`$ to be their edge union. Any triangle in $`G`$, even one assembled from different kept triangles, was present in the original triangulation. Thus the profile after Lemma 4 is at most $`q`$ and agrees with it on every entirely kept type. Each designated private vertex has degree two in $`G`$, since no other kept triangle uses it. In the new triangulation its chosen triangle is the only essential one through it.

Restore each shortage by splitting at that vertex between the two other corners of the triangle, and then continuing along the resulting twins as in §4. There is no loss at the first split because no other essential triangle uses its centre. The other chosen triangles avoid this vertex, so their private vertices retain the same property in the lift: every essential triangle still projects to an old one and no double is made through another type's private vertex. The total cost of these restoring splits is at most $`|q|`$. As $`E\le12A`$, Lemma 4 gives a realization on at most $`1500A+|q|`$ vertices. This proves the finite-case upper bound of (1).

## 6. Clipping, counting, and sharpness

In a minimum realization $`d\le1500A`$. Therefore whenever $`q_i\ge L`$ at least one clean edge of type $`i`$ exists, since $`7A+6(d+A)<L`$. Pump at that edge for the upper bound on $`N(q+e_i)`$, and apply Lemma 3 to a minimum realization of $`q+e_i`$ for the lower bound, where $`e_i`$ is the corresponding unit vector. These operations prove feasibility in either direction if the other side is feasible. Thus

```math
                N(q+e_i)=N(q)+1\qquad(q_i\ge L)
```

even allowing infinity. This proves (1). Inserting a vertex in a face adds no essential triangle and loses none, so all larger orders are attained. Given a type rule, a finite table can be computed by testing face sets through order $`hL+1500A`$, using the link and connectedness tests and cutting along three-cycles to test topological types. The constants are not intended as practical enumeration bounds.

In fact any realization of excess $`d\le d_0`$ can be reduced, one clean contraction at a time, until the total number of essential triangles is at most $`7A+6(d_0+A)`$, since each contraction keeps $`d`$ fixed. This bounds the order of the remaining seed by $`13A+7d_0`$. The statement concerns exact profiles, not the uniqueness of any reduction or an assertion that every inverse split is a free arbitrary choice.

For each finite row $`r\in\{0,\ldots,L\}^h`$ put $`J(r)=\{i:r_i=L\}`$. Counting each achievable pair (order, profile) **once**, with $`{\bf y}^r=\prod_i y_i^{r_i}`$, gives

```math
 \sum_{q}\sum_{n\ge N(q)} x^n{\bf y}^q
 =\frac1{1-x}\sum_{r:\,N(r)<\infty}
       \frac{x^{N(r)}{\bf y}^r}{\prod_{i\in J(r)}(1-xy_i)} .          \tag{3}
```

In particular for all sufficiently large $`n`$ the number of distinct profiles is exactly the sum over the finite rows of $`\binom{n-N(r)+|J(r)|}{|J(r)|}`$.

For sharpness use three vertex classes of size $`m\ge3`$, indexed separately modulo $`m`$, and all faces

```math
 (i,j,i+j),\qquad (i,j,i+j+1)
```

in class order. Each link is a single alternating cycle since moving between the two families shifts an index by one. Give the two families opposite orientations in class order; this triangulates an orientable surface of Euler genus $`(m-1)(m-2)`$, with graph $`K_{m,m,m}`$. Every nonfacial graph triangle is essential: a contractible nonfacial triangle would have vertices strictly on both sides (a side with only its three boundary vertices could only be the face), contrary to connectedness after deleting its three vertices. There are $`m^3-2m^2`$ such triangles.

For either desired orientability and each sufficiently large admissible $`g`$, take $`m=\lfloor\sqrt g\rfloor`$ and add the leftover Euler genus by connected sum along faces. The remainder is $`O(\sqrt g)`$, positive and even for an orientable target, and may be supplied by projective planes for a nonorientable target. The old essential triangles remain essential, since there is a continuous map back to the original surface, unchanged outside the gluing region and sending the added punctured surface into the old missing face with prescribed boundary. Thus some total count $`q\ge m^3-2m^2`$ has $`N(q)=O(\sqrt g)`$. Any scalar clipping level $`L'\le q`$ would give

```math
 L'=q-N(q)+N(L')\ge q-N(q)=\Omega(g^{3/2}).
```

If $`L'>q`$ this lower bound already holds. This concludes the proof.
