# Hidden involutions and the integer corrections in a random two-complex

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. Uses the moving subcritical estimates and topological reductions in the companion papers below.*

**中文导读。** 一个二阶群元可能确实来自某张射影平面，却找不到任何一张嵌入的射影平面来代表它。把相距至少三步的两个点捏成一点，或者把只有一个公共邻点的两个不相邻点压在一起，就给出全部漏掉的共轭类。前者在靠近阈值时越来越多，后者总量仍紧。我们也算出前稿中两层高斯之后剩下的整数误差：它们是由很小的局部矩阵标记的复合泊松过程。证明的核心是一个独立的确定性事实：在任意域上，极小二维循环支撑只要去掉部分面又至少留一面，顶点数减去面数之半就必然升高。

## 1. The conclusions

In $`Y_2(n,p)`$ keep the complete graph and put independent uniform birth times on the triples. Use

```math
  c=p\sqrt n,\qquad \rho=27/256,\qquad z=c^2,\qquad h=1-z/\rho .
```

Our interval is $`0\le c\le\sqrt{\rho(1-n^{-a})}`$ for an absolute sufficiently small $`a>0`$. All statements about a whole path refer to this interval. Counts are of subcomplexes, not maps. A **plane** is a simplicial triangulation of the real projective plane. Counting these as subcomplexes misses no embedded copies as subsets: a compact embedded surface meets the interior of each triangle in a closed and, by invariance of domain, open subset of that interior. The used triangle interiors are dense in the image since no surface patch embeds in a graph. Put

* $`Z=`$ number of planes; $`X=`$ number of conjugacy classes of involutions in the fundamental group;
* $`K=`$ number of planes with trivial image on fundamental groups; $`B=`$ number of different nontrivial classes represented by planes;
* $`M=Z-K-B`$, the number of repetitions, and $`H=X-B`$, the number of **hidden** classes.

Use arbitrary default values for infinite counts on exceptional samples. As in [G, §2], let $`W_1,W_2`$ count unions of a plane with a disc meeting it precisely in the triangular boundary of the disc, according as this circle is essential or inessential in the plane. Attribute only one count per union, even in type 2 where the two possible planes play symmetric roles.

For a plane $`P`$ let $`d(P)`$ be the number of unordered vertex pairs at graph distance at least three, and $`e(P)`$ the number of nonadjacent pairs with exactly one common neighbour. Define

```math
   \mathcal D(z)=\sum_P\frac{d(P)z^{m(P)}}{|\operatorname{Aut}P|},
   \qquad
   \mathcal E(z)=\frac12\sum_P\frac{e(P)z^{m(P)}}{|\operatorname{Aut}P|},
   \qquad m(P)=v(P)-1=f(P)/2 .                                      \tag{1}
```

All such sums run over isomorphism types. The factor $`1/2`$ is geometric.

**Theorem 1 (hidden classes).** With probability $`1-O(n^{-1/6})`$, simultaneously in the interval, $`H`$ equals the number of subcomplexes obtained from a plane by identifying one of the pairs in (1). Each such image has one hidden class, and these are all distinct. In particular $`H`$ is then nondecreasing in this interval. Its two count processes are within $`O(n^{-1/6})`$ in total variation of independent Poisson counting processes with cumulative means $`\mathcal D(z),\mathcal E(z)`$.

The function $`\mathcal E`$ stays bounded at $`\rho`$. Put

```math
       d_0=3^{1/4}2^{-25/4},\qquad d_1=\frac{2057}{23328}\sqrt{2/3}.
```

As $`h\downarrow0`$,

```math
   \mathcal D(z)=d_0h^{-3/4}-d_1 h^{-1/2}+O(h^{-1/4}),\qquad
   \frac{H-d_0h^{-3/4}+d_1h^{-1/2}}{\sqrt{d_0h^{-3/4}}}
          \ \Longrightarrow\ \mathcal N(0,1)                       \tag{2}
```

for the distributional assertion as $`n\to\infty`$ in our interval. Both centring terms matter on this scale.

**Theorem 2 (the remaining integers).** On the same event, besides the two hidden processes there is an independent-in-the-Poisson-model correction with values in $`\mathbb Z^2`$:

```math
     (K-W_1,M-W_2)=\sum_{U\ {\rm present}} (k_U-w_{1U},m_U-w_{2U}).
                                                                    \tag{3}
```

The shapes $`U`$ and marks on the right are defined in §§3–4. They are specified by finite matrix tests, not group word problems. The possible jump vectors form a finite set. The whole joint law of the three counts $`H,K-W_1,M-W_2`$, including the split of $`H`$, is approximated within $`O(n^{-1/6})`$ in total variation by independent **shape** processes: for each type $`U`$ in (3) take a Poisson process of cumulative mean

```math
                          \frac{c^{f(U)}}{|\operatorname{Aut}U|},     \tag{4}
```

and add its mark at each birth. This shape representation alone does not establish independence of the two coordinates of (3). The Poisson processes for the flat surfaces of [F] can be included independently in the same approximation. In particular at fixed subcritical $`c`$, after the leading and second-order counts one obtains a compound Poisson limit for

```math
        X-Z+W_1+W_2=H-(K-W_1)-(M-W_2).
```

This is an integer correction to **random** counts, not a claim that the earlier Gaussian approximation has pointwise integer accuracy.

We use [S] [Simple connectivity at the triangulation constant](simple-connectivity-threshold.md), [W] [A polynomial window](simple-connectivity-window.md), [I] [Involutions and the Whitehead test](involutions-and-the-whitehead-test.md), [G] [Three birth scales and the Gaussian shift](involutions-and-the-gaussian-shift.md), and [F] [The exponent 13/96](flat-sheets-at-the-threshold.md).

## 2. A strict balance lemma over any field

Use $`\mu(A)=v(A)-f(A)/2`$ for finite simplicial two-complexes, including all vertices in intersections. For a pure one put $`l=\#\{e:\deg e=1\}`$ and $`b=\sum_e(\deg e-2)_+`$, using face degrees. Then $`\mu=\chi+(l-b)/2`$. A circuit over a field means a minimal nonempty support of a simplicial two-cycle over it, with subfaces included. It is strongly connected (by edge adjacency), all its edges have degree at least two, and its second Betti number over that field is one.

**Lemma 3.** For a circuit $`C`$ over any field and any proper subcomplex $`I\subset C`$ containing at least one face,

```math
                         \mu(I)\ge\mu(C)+1/2 .                      \tag{5}
```

Equality implies that the missing faces make one embedded disc with triangular boundary, meeting $`I`$ precisely there.

**Proof.** Partition the omitted faces into strong components. In each component split the vertices belonging to $`I`$ according to the connected components of their links there. This keeps all edge adjacencies, so the resulting piece is connected, and it has zero second homology: a nonzero cycle would push forward on the unchanged faces to a cycle on a proper support. Thus $`\chi\le1`$. Let $`m`$ count split old vertices (with multiplicities) and $`s`$ the remaining vertices in the piece. We have $`m\ge3`$: restricting a full-support cycle to the component gives, before splitting, a nonzero boundary by minimality, and that boundary is a cycle on the old simple graph.

Every leaf edge has both endpoints old. In the connected link of an old vertex the number of degree-one nodes is at most two plus the sum of the excesses over two. Adding over old vertices gives $`2l\le 2m+2b`$, because each branching edge has at most two old endpoints. Hence on this piece

```math
               s-f/2=\chi+(l-b)/2-m\le1-m/2\le-1/2.
```

Every vertex absent from $`I`$ is counted at least once among the $`s`$'s. Adding proves (5).

For equality there is just one piece, $`m=3`$, and $`l=3+b`$. All old vertices are distinct, so $`l\le3`$; hence $`b=0`$. The three leaves make the triangle. No remaining vertex can have disconnected link, since splitting it would raise $`\chi=1`$ and still leave a connected piece with vanishing second homology. Thus this is a surface with triangular boundary and Euler characteristic one, a disc, and there is no additional common vertex or edge. $`\square`$

We use two kinds of circuits, rational and binary, over $`\mathbb Q`$ and $`\mathbb F_2`$, respectively. Every circuit with $`\mu\ge0`$ has $`0\le\chi\le2,\ b\le4`$. Another useful consequence of (5) is that if a circuit of either kind meets a complex in at least one face and adds at least one new face, adjoining it **decreases** $`\mu`$ by at least $`1/2`$. The ambient complex need not be a circuit or support a cycle over the same field.

## 3. The list of zero-excess shapes

A **block** will mean any of the following pure complexes:
1. a plane;
2. a rational circuit of nonnegative excess other than a torus;
3. a quotient from (1).

Here and below excess means $`\mu`$. We verify first the last item, including its multiplicities.

Identifying a pair at distance at least three preserves all edges and faces, and gives a sheet whose normalization by splitting vertex fans is the plane. The normalization recovers the unordered pair. Conversely any projective-normalized sheet of Euler characteristic zero comes from exactly this construction: exactly two vertices were identified and it lost no edges. Its rational second homology vanishes.

For a pair with unique common neighbour, one edge is lost and no face is lost: a duplicated face would require two common neighbours. The image has Euler characteristic one with one edge of degree four and all others of degree two. The faces still propagate by adjacency across the ordinary edges alone. Indeed in the plane the two edges excluded from propagation form a forest: a separated component would have binary boundary on this forest, hence zero, impossible for a proper nonempty face set. The image is therefore a binary circuit. It has no rational cycle: the same forest argument applied before identification to any rational cycle in the image would orient the plane over $`\mathbb Q`$.

Conversely take such an exceptional binary circuit with one degree-four edge and $`\chi=1,\ b_2(\mathbb Q)=0`$. All its vertex links are connected, since splitting disconnected links preserves strong connectivity, raises $`\chi`$, and cannot create a rational two-cycle. At either endpoint of the exceptional edge the link is two circles meeting at the other endpoint: a connected graph with one vertex of degree four and all others of degree two. Split the chosen endpoint into two according to those circles. This splits the exceptional edge and adds a vertex, leaving Euler characteristic unchanged. Connectivity holds since the two new vertices have the other endpoint as common neighbour. For strong connectivity one can also note that propagation across all ordinary edges must already have been connected: the binary boundary of a component would be supported on the one exceptional edge. All edges are now two-sided, and no link can be disconnected by the same Euler argument. We have a simple triangulated projective plane, with a marked pair having only the indicated neighbour in common. Either endpoint can be split and these are the only choices.

Thus the two quotient families, denoted by $`\mathscr D,\mathscr E`$, are binary circuits of zero excess. For the second family there is a canonical bijection between planes with a marked unordered pair of the specified kind and images with a marked endpoint of the exceptional edge. This is compatible with isomorphisms and stabilizers. Summing inverse-automorphism weights gives precisely the factor $`1/2`$ in (1), even if an automorphism interchanges the endpoints.

Now define $`\mathscr U`$ as all isomorphism types of zero-excess unions starting with a plane and obtained by at most two successive adjunctions of blocks, each meeting a previous face and adding a face. Test the union itself, with **no** order or chosen decomposition retained. This list is disjoint from $`\mathscr D,\mathscr E`$ and from flats: those are binary circuits containing no plane. In fact no member of $`\mathscr U`$ can meet a hidden block in a face while containing it. Starting from the hidden block and adding the connected list would strictly decrease excess on the first extension.

Every shape in the joint list

```math
       \mathscr V=\mathscr U\ \amalg\ \mathscr D\ \amalg\ \mathscr E
                    \ \amalg\ \{\text{tori and Klein bottles}\}      \tag{6}
```

is strictly balanced in the sense that any proper subcomplex containing a face has excess at least $`1/2`$. Indeed from it add the blocks covering the shape, starting at a shared face and continuing by face contact. Skip already covered blocks. Some addition is strict, so (5) proves the assertion. For a flat use (5) directly.

## 4. Reducing involutions to binary matrices

We work on the following event at the latest sample.

1. The common topological event in [F, §4] holds, with the consequences [I, §§2–5] for all subcomplexes.
2. All blocks and flats have at most $`n^{2a}`$ faces.
3. Every union of at most six blocks or flats, connected by sharing faces, has nonnegative excess.

We verify the probability in §5. The event is used at **every** time. The argument also applies to connected subcomplexes $`J`$ at each time.

Let $`L(J)`$ be the subspace of the binary triangle space spanned by the following vectors. For each block of the second kind in §3 contained in $`J`$, take the primitive integral cycle generating the kernel on its support and reduce modulo two. This is a definition by matrices only. In general one must **not** use the whole support as the binary vector.

**Lemma 4.** The space $`L(J)`$ is the mod-two image of integral spherical classes. For any map of the projective plane to $`J`$, its mod-two fundamental class modulo $`L(J)`$ determines the conjugacy class of the image of its generator: the zero vector signifies the identity, and distinct nonidentity classes have linearly independent vectors.

**Proof.** Each primitive relation in the definition is spherical by the proof of [S, Lemma 4]. To make explicit the primitivity: with edge degrees two, the normalized surface is an oriented sphere, since a torus without identifications was excluded and a pinched torus has negative excess. Its fundamental cycle has coefficients of absolute value one. In the branching case that proof selects a face whose removal leaves a complex collapsing to a graph of cycle rank at most one. The boundary of the face fills there; closing the filling with the face gives an integral sphere cycle with coefficient one on it, hence primitive. This is a property of the support itself.

Conversely use the redundant deletions $`J\to J_0`$ of [I, §2], meaning removal of open faces, and the geometric generators of [I, §4, (5)]. Each deletion gives a primitive relation as above, supported when the deletion is made. It comes from a block since [I, (2)] forces nonnegative excess for each such small rational circuit. The other projected spheres are the normalized spheres of pinched sheets, also rational circuits, and the double covers over projective cores or projective-normalized sheets. The last group projects to zero integrally since the relevant supports have zero rational second homology. Taking translates upstairs does not change projected cellular chains. This proves the claimed image equality and gives the smaller generating list consisting of the deletion relations and sphere-normalized sheets.

Two maps inducing conjugate elements agree up to free homotopy on the one-skeleton of the projective plane in its one-cell-per-dimension model. Arrange literal agreement by homotopy extension. Gluing the two characteristic discs gives a sphere whose binary image is the sum of the two fundamental images. This can be seen by triangulating the discs compatibly over the double traversal of the common circle. The constant map gives zero.

Finally by [I, (6)] a full list of the nontrivial classes is furnished by the surviving cores and the projective-normalized sheets. For a core with a degree-four edge use a homotopy inverse to the edge contraction there; otherwise use the plane or normalization map itself. Each fundamental image is the sum of the faces of its support, by top homology over $`\mathbb F_2`$. These supports have disjoint face sets in $`J_0`$, also disjoint from the sphere-normalized sheets. In a combination of deletion relations, the first used deletion has coefficient one on its deleted face and no later relation uses it. Thus their span meets the triangle space of $`J_0`$ trivially. This proves independence and the lemma. $`\square`$

Take the graph on the blocks in $`J`$, adjoining two when they share a face. The binary calculation separates over its components: the triangle coordinates involved are disjoint and every generator of $`L(J)`$ lies in a single summand. A hidden block, having excess zero, cannot be extended by any block meeting it in a face, by (5) and the event. Nor does it contain a plane or a rational circuit, by binary minimality and vanishing rational second homology. It survives all deletions and gives exactly one of the representatives in [I, (6)]. Conversely those representatives which are not actual planes are all hidden blocks by §3. They cannot agree modulo $`L(J)`$ with an actual plane. This proves the deterministic identification of $`H`$.

In a component containing a plane, start there and adjoin blocks by face contact, skipping covered blocks. Each extension costs at least $`1/2`$ in excess; three strict extensions are impossible. A component with positive excess therefore consists in union of just a plane, or a plane with one triangular disc attached precisely at its boundary by (5). In the latter case use [G, §2]: an essential attachment gives one plane and its binary class is killed by the primitive relation (the cap disc occurs twice); an inessential attachment gives two planes whose sum is the spherical relation, leaving one nonzero class. In either case this is the entire rational cycle space on that union, and no distinct union of either kind is contained in it by [G, §3]. Conversely both kinds are connected assemblies of blocks: in type 1 the whole union is a rational circuit, in type 2 the two planes share the band. Thus these positive components contribute identically zero to (3).

The remaining plane components are precisely the copies of $`\mathscr U`$, each taken once. Indeed any such copy, given by at most three blocks, already has excess zero, so any further extension by face contact would violate the event. For each such $`U`$ perform the following finite test:

* Reduce the all-ones face vectors of its planes modulo $`L(U)`$.
* Let $`k_U`$ count the zero results and $`m_U`$ count the nonzero results minus the number of **distinct** nonzero results.
* Let $`w_{iU}`$ count the distinct subunions of type $`i`$ of [G, §2].

Lemma 4 and the direct sum give (3). No order for the deletion procedure occurs in the test.

Here is a further restriction on these shapes useful for enumerating the marks. They are a plane with either two successive triangular disc additions or one quadrangular disc addition. In the quadrangular case the disc may also share an old diagonal. To see this, only a single extension of cost one needs discussion. In the proof of (5), if there are two omitted components they both give equality, with no common new vertices, hence the two triangular discs. For a single component we have $`3\le m\le4`$ and $`\chi=1,\ l-b=2m-4`$ by the same estimates. For $`m=3`$, either two leaves and no branching, or three leaves and one edge of degree three, contradict the even-subgraph condition on odd degrees (in the latter case the three leaves already form a triangle). For $`m=4`$ every branching edge must have both endpoints old by equality in the link bound. There are at most six distinct edges on those vertices. Five leaves and a single branch of degree three would give all six as odd, impossible; six leaves leave no room for a branch. Thus there are four leaves and no branching, giving a simple four-cycle. Splitting any remaining disconnected link is impossible as in Lemma 3. The four-cycle already uses four distinct old vertices; the disc may include at most one of its two diagonals by planarity. This proves the restriction without asserting that every such assembly belongs to the list.

## 5. Counting whole components

For the following estimates one can mark the constituents of an ordered list of at most six blocks or flats, provided the list is connected by common faces. Let the union have $`f`$ triangles and excess $`\mu`$, and put $`j=(-\mu)_+`$. The number of possible isomorphism types, including the marks, is at most

```math
                        \rho^{-f/2}(f+2)^{O(1+j)}.                \tag{7}
```

Here are details for the only slightly delicate point, that the exponent is uniform. A subgraph of an individual block or flat has $`e'\le3v'+O(1)`$. To see this, separate the sides of all edges of degree greater than two, then separate vertex fans. These operations retain all triangles and add a bounded number of edges, since $`b\le4`$ and there are no leaves. There are a bounded number of resulting surface components with boundary allowed: removing adjacency at an edge of degree $`r`$ can add at most $`r-1`$ strong components. The original Euler characteristic is nonnegative and the final one is bounded above, so only boundedly many vertices have been added, and the total Euler genus is bounded. Lift the subgraph by choosing one copy of each edge, adding at most this bounded number of vertices. It is simple and the elementary Euler bound on graphs embedded in the capped surfaces gives the assertion.

Order the list by face contact. Each intersection with the previously assembled union has excess $`t\ge0`$ by (5), including the case when the entire new block is covered. The sum of these $`t`$'s is the sum of the constituent excesses minus $`\mu`$, hence $`O(1+j)`$. On each intersection the graph bound just proved gives $`-\chi\le2t+O(1)`$, counting also edges not belonging to shared faces. Thus $`\chi`$ of the union is at most $`O(1+j)`$. There are no leaves, so $`\chi\ge\mu`$ and $`b=2(\chi-\mu)=O(1+j)`$. Apply [W, Lemma 3]. Removing face adjacencies at all branching edges of the union leaves $`O(1+j)`$ parts. Every subunion without leaves, in particular each specified constituent, is a union of entire parts: it must propagate across each edge of degree two. Marking costs at most $`2^{O(1+j)}`$. This proves (7). It also proves that the four integers on a zero-excess union in (3) are bounded by an absolute constant, and hence that only finitely many jump vectors occur.

At the latest sample the expected number of embeddings of a fixed union is at most

```math
             n^\mu c^f \le n^\mu\rho^{f/2}e^{-n^{-a}f/2}.
```

For a single block or flat, $`\mu\le2`$, and for (6) it is zero. Thus (7) gives tails smaller than every negative power of $`n`$ above $`n^{2a}`$ faces, also for the corresponding ideal intensities of (6). For a negative-excess union with $`f\le6n^{2a}`$ the expected count at each $`j`$ is at most

```math
                          n^{-j+(1+j)/100}
```

after summing the sizes and shrinking $`a`$. Sum from $`j=1/2`$ in half-integer steps to obtain $`O(n^{-0.48})`$. Together with [F, §4] these estimates prove the claimed common event, including its error.

For completeness, apply [F, Lemma 1] and its replacement argument to the list (6). Any two distinct copies in the list sharing a triangle have union of negative excess by strict balance: neither can contain the other, and the intersection has excess at least $`1/2`$. Their union is a connected list of at most six blocks or flats as above. Thus the whole off-diagonal simultaneous-occurrence sum at the size cutoff is $`O(n^{-0.48})`$, by (7) including the marks. Conditional marks are birth times with their types. Replacing by independent marks, then Poissonizing, costs at most a constant times this off-diagonal sum plus the sum of squared occurrence probabilities, by [F, (12)] and its proof. The latter sum is $`O(n^{-1/2+1/100})`$: each probability is at most $`p`$ and the total mean is $`O(n^{1/100})`$ by (7). For a shape with $`v`$ vertices and $`f`$ faces, $`v=f/2`$, the exact cumulative mean is (4) times $`(n)_v/n^v`$, and the ratio differs from one by $`O(n^{-1+4a})`$. The total omitted intensity thus costs $`o(n^{-2/5})`$, including the tails. This proves the joint process approximation with error $`O(n^{-2/5})`$ for the raw shapes. Substitution of the identities in §4 gives the asserted $`O(n^{-1/6})`$ for the group statistics.

One may also add the Gaussian vector of [G, (2)] at a given time with $`c`$ bounded below, in the characteristic-function sense of [G, (15)]. Allow arbitrary terminal phases on (6). A mixed overlap with a plane or a union counted by $`W_i`$ has excess at most zero: if the latter is not contained, start with the zero shape and add its connected block description by face contact. The mixed sum is therefore $`O(n^{1/100})`$ using (7) and the same negative part bound. In [G, (16)] it is multiplied by $`O(n^{-1/4})`$ or smaller. All other terms are as there or covered by the preceding paragraph. Thus the joint characteristic function is the Gaussian factor times the independent shape-process expression, up to $`o(1)`$. This does not assert total variation convergence to a continuous normal law.

## 6. The scale of hidden classes

Use the series of rooted simple projective triangulations counted by vertices, with root a flag (face, edge, endpoint):

```math
                    R(z)=\sum_P\frac{12m(P) z^{m(P)+1}}
                                            {|\operatorname{Aut}P|}.
```

The flag stabilizer is trivial by propagation. The simple maps here are precisely the simplicial triangulations: a doubled triangular face on the same vertices would already be a whole sphere. We use [Jianyu Wang (1998), Theorem 7.1, printed p. 138](https://www.collectionscanada.gc.ca/obj/s4/f2/dsk2/ftp02/NQ37082.pdf#page=145); see also the [Gao–Wang paper](https://doi.org/10.1016/S0166-218X(03)00375-5). With $`z=t(1-t)^3,\ 0\le t\le1/4`$, the expression in this convention is

```math
 R(z)=\tfrac12(1-t)^3\big(1-3t-(1-t)\sqrt{1-4t}\big)
      -\frac{t^3(1-5t+12t^2-14t^3+4t^4+3t^5)}
                  {(1-2t)(1-t)^3}.                                  \tag{8}
```

It starts $`z^6+33z^7+615z^8`$, consistent with the single flag-rooted six-vertex type of [G, §2]. In particular $`R(\rho)`$ is finite.

The generating function of **all** unordered vertex pairs with the weights in (1) is $`R'(z)/24`$. The pairs to be removed have bounded mass up to $`z=\rho`$. Indeed for each plane they number at most

```math
                  3m+\sum_{v}\binom{\deg v}{2}.
```

The first term sums to $`R(z)/(4z)`$. For the second, split the marked vertex along the chosen two neighbours on its link circle into adjacent twins, one for each of the two arcs. Each twin keeps the faces on its arc, and the new edge makes one new triangle with each chosen neighbour. This is simple even for consecutive neighbours. The inverse contracts the marked edge and deletes its two incident faces; the unordered pair is precisely the pair of opposite corners there. On this image the automorphisms correspond: the two arcs prescribe the two new corners, interchanged if the arcs are interchanged. Hence the weighted sum for the second term is at most $`R(z)/(4z^2)`$, counting all edges at the new size. In particular

```math
                \mathcal D(z)=R'(z)/24+O(1),\qquad
                \mathcal E(z)=O(1)                                  \tag{9}
```

as $`z\uparrow\rho`$.

For clarity put $`u=\sqrt{1-4t}`$. Direct substitution in (8) yields

```math
 \begin{split}
    h&=(18u^4+8u^6+u^8)/27,\\
    R(z)&=211/6912-81u/512+2057u^2/6912-27u^3/128+O(u^4).
 \end{split}
```

Thus $`u=(3h/2)^{1/4}(1+O(h^{1/2}))`$ with an analytic factor in $`h^{1/2}`$ by local inversion. Differentiating the resulting convergent expansion using $`dz=-\rho\,dh`$ gives $`R'(z)/24=d_0h^{-3/4}-d_1h^{-1/2}+O(h^{-1/4})`$. This proves the first part of (2). The error is $`o(h^{-3/8})`$, so the Poisson central limit theorem and the total variation bound prove the second.

An additional size conclusion follows. With probability tending to one there is a hidden class when $`h\downarrow0`$ in the interval. Select one uniformly from the classes present, taking its size $`m`$ from its unique quotient shape. Then

```math
                             hm\ \Longrightarrow\ {\rm Gamma}(3/4,1)
                                                                    \tag{10}
```

with unit rate. Indeed in the approximating process the Laplace transform, conditional on a nonempty sample, is

```math
     \frac{(\mathcal D+\mathcal E)(z e^{-s h})}
          {(\mathcal D+\mathcal E)(z)}
       \ \longrightarrow\ (1+s)^{-3/4},\qquad s\ge0.
```

Use (2), (9) and $`1-z e^{-s h}/\rho\sim(1+s)h`$. The same empirical law holds in probability by conditioning on the Poisson count, which tends to infinity in probability. This calculation samples classes, not their chosen vertex labelings.

## 7. The first hidden birth

At fixed $`0<c<\sqrt\rho`$ the limiting probability that no hidden class has yet appeared is

```math
                         e^{-\mathcal D(c^2)-\mathcal E(c^2)}.      \tag{11}
```

It tends to zero at the right endpoint, so the first hidden birth, in $`c`$ units, has a limiting distribution supported up to this endpoint with no atom there. The left tail has the explicit normalization

```math
              \mathcal E(z)=\tfrac12 z^7+O(z^8),
              \qquad \mathcal D(z)=\Theta(z^8)\qquad(z\downarrow0).
                                                                    \tag{12}
```

Thus the exceptional-edge mechanism comes first in the small-$`c`$ expansion even though it contributes only a tight count at the opposite end.

Here are the small enumerations. A vertex of degree three can be removed, restoring the triangular face on its link: that face cannot already be present, as it would close off a tetrahedral sphere. A qualifying nonadjacent pair in at most seven vertices would require seven vertices, both of degree three, by counting their neighbours. Removing both would give a plane on five vertices, impossible by [G, §2]. On eight vertices a pair with no common neighbour would again consist of degree-three vertices. Removing both would leave two disjoint faces in the six-vertex plane. But each of its ten faces meets all nine others: three at edges and six at single vertices, by degree five at each corner. Conversely the seven-vertex plane obtained by inserting one vertex into a face of that plane has two disjoint faces. Indeed choose one new face, then an old face avoiding its two old corners; there are $`10-5-5+2=2`$ choices. Insert a vertex in each of the disjoint faces to witness $`d(P)>0`$ on nine vertices. This proves the assertion for $`\mathcal D`$.

On eight vertices a pair with a unique common neighbour has degrees $`(3,3)`$ or $`(3,4)`$. Pairs of the former kind arise by inserting vertices in two faces of the six-vertex plane meeting at a single vertex. Their total weight is $`30/60=1/2`$ **before** the factor $`1/2`$ in (1): there are $`10\cdot6/2`$ choices and the automorphism group has order 60. Pairs of the latter kind correspond to a seven-vertex plane with a marked degree-four vertex $`q`$ whose two nonneighbours are adjacent, and the choice of either face incident to their common edge. Insert the degree-three vertex into that face. The third vertex of the face is necessarily adjacent to $`q`$. These correspondences preserve the indicated markings in both directions.

For the remaining mass calculation the total seven-vertex weight is $`33/72=11/24`$ by (8). There are three disjoint families:

* Inserting into a face of the six-vertex plane gives weight $`10/60=1/6`$ with one degree-three vertex and no degree-four vertex.
* Take a four-clique and three independent vertices, each with link one of the three different Hamilton cycles on the clique. Every clique edge occurs twice, and at a clique vertex the link is a simple two-regular bipartite graph on three plus three vertices, hence a six-cycle. This gives planes of weight $`\binom73 3!/7!=1/24`$. The three degree-four vertices have nonadjacent nonneighbours.
* Split a vertex of the six-vertex plane along two nonconsecutive neighbours in its five-cycle link, as in §6. The complement graph consists of a two-edge path centred at the unique degree-four vertex $`q`$, a disjoint edge and two isolated vertices. In particular the nonneighbours of $`q`$ are adjacent in the plane graph. The weight with the split edge marked is $`6\cdot5/60=1/2`$. At most two possible marked edges give a fixed unmarked output: contraction must merge $`q`$ with an endpoint of the disjoint missing edge for the result to be complete. Hence the weight after forgetting is at least $`1/4`$.

These lower bounds add to the total, so equality holds throughout. The second kind of marked pair on eight vertices contributes $`2\cdot1/4=1/2`$ before the endpoint factor. The two kinds together give (12). Every automorphism weight in these small counts is for an unlabelled shape with just the stated marks. No independence assumption between different pair choices in a fixed triangulation is used.
