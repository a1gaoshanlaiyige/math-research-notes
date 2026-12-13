# One reusable face and the Borel cluster
## How often does a triangular filling actually need a third copy?

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 给完全图随机贴三角面。试着把一个三角圈填成盘，可以有一张面反复使用，其余每张只能用一次。只准这张面用两次，跟准它无限重复，通常没有区别。我们算出有区别的概率是常数乘 $n^{-1/2}$，并证明一旦有区别，出现的通常是一簇相关的圈。在临界值左侧逼近时，这一簇的平均大小趋于 $64/27$。最小骨架是一张九边形盘，边界绕同一三角圈三遍；每个后继圈来自在一个三角洞中再填一层，留下一个新洞。把三遍换成任意固定的 $h\ge3$，稀有事件的阶随之改变，但给定事件发生，整簇的分枝规则竟完全相同。

## 1. The count and the probability of a nonzero count

The graph on $[n]$ is complete. Give the unordered triples independent uniform birth times on $[0,1]$, and include them as faces up to time $p=c/\sqrt n$. Alternatively, in **uniform order**, include the first $\lfloor\binom n3 p\rfloor$ triples in the random order. Use the following terminology from [T][T]. A filling of an unordered three-cycle is a simplicial triangulated disc whose vertices are named in $[n]$, with the specified outside circuit, every face mapping nondegenerately onto a present face. Names may repeat. Write $A$ for the number of source triangles and $K$ for the number of distinct required triples. A bare face counts as a filling.

Write $\mathcal U_b$ for the family in which **at most one** face image may occur more than once, and even that face may occur at most $b$ times. In particular $\mathcal U_1$ forbids face reuse, while $\mathcal U_\infty$ only restricts the number of reusable images. Also write $\mathcal R_j$ for the family with $A-K\le j$, with no restriction on how the excess is distributed.

Fix an integer $h\ge3$. At price at most $L\in\{1,2,\ldots,\infty\}$ let $D_h$ count the circuits fillable in $\mathcal U_\infty$ but not in $\mathcal U_{h-1}$. We also allow the second test to be replaced by $\mathcal R_{h-2}$. This comparison is of actual sets of circuits, not a difference of two counts. Price means either $K$ in both tests or $A$ in both. If not specified, use $L=\infty$.

Here are the constants:
$$
 \rho=\frac{27}{256},\qquad c_*=\sqrt\rho,\qquad
 q_h=4-\frac32 h,\qquad f_{h,k}=2k+3h-2.
$$
For $0\le z\le\rho$ let
$$
 z=t(1-t)^3,\quad 0\le t\le 1/4,\qquad
 H(z)=\frac1{(1-t)^3},\qquad E(z)=1-\frac1{H(z)}.                 \tag{1}
$$

Consider a simplicial triangulation of an ordered $3h$-gon, its boundary positions coloured $a,b,c,a,b,c,\ldots$ (here the third colour is unrelated to time). Require that

1. there is no edge between nonconsecutive boundary positions;
2. no interior vertex sees two boundary positions of the same colour.

Let $b_{h,k}$ count these triangulations with $k$ interior vertices, up to isomorphism fixing all boundary positions. Put
$$
 B_h(c)=\frac1{6h}\sum_{k\ge0} f_{h,k}\, b_{h,k} c^{f_{h,k}},
 \qquad P_h(c)=\frac{B_h(c)}{H(c^2)}.                            \tag{2}
$$
Both functions have nonnegative Taylor coefficients and are finite on $[0,c_*]$, strictly positive away from zero.

**Theorem 1.** For some $a=a(h)>0$ let
$$
           0<c_n\le c_*(1-n^{-a}),\qquad c_n\longrightarrow c>0 .
$$
For either clock and either comparison, at terminal parameter $c_n$ and unlimited price,
$$
 \begin{split}
 \mathbb E D_h&\sim n^{q_h} B_h(c),\\
 \Pr(D_h>0)&\sim n^{q_h}P_h(c),\\
 \Pr(D_h=j\mid D_h>0)&\longrightarrow
       e^{-jE(c^2)}\frac{(jE(c^2))^{j-1}}{j!},\qquad j=1,2,\ldots .
 \end{split}                                                       \tag{3}
$$
The last law is the Borel distribution. In particular when $c=c_*$, the offspring mean is $37/64$ and the conditional mean tends to $64/27$. In that case $27/64$ of the leading *expected count* comes from the initial circuits of the clusters, not $27/64$ of the probability.

The event that a difference occurs at **some** time up to $c_n$ and **some** price, for **any** of the four comparisons, differs from each terminal event above by probability $o(n^{q_h})$. For the mean at restricted price use
$$
 \mathbb E D_h(L,c')=
   \frac{n^{q_h}}{6h}
    \sum_{k:\, f_{h,k}+\sigma\le L}
       f_{h,k}\, b_{h,k} (c')^{f_{h,k}}+o(n^{q_h}),
 \qquad \sigma=
 \begin{cases}
 0&\text{for }K,\\
 h-1&\text{for }A,
 \end{cases}                                                       \tag{4}
$$
uniformly for $0\le c'\le c_n$ and all $L$. Section 6 describes the joint conditional limit, including the price and time of each member of the cluster.

For $h=3$ both comparisons are the same. Thus the probability that *one reusable face* gives more than *one extra use* is of order $n^{-1/2}$. These assertions do not compare either class with all possible null-homotopies.

## 2. The least loss for a single repeated image

A **record** on a specified circuit $T$ is the set of required faces of an irredundant filling: no other filling can weakly decrease all multiplicities and strictly decrease one. Every existence test above admits descent to such a witness, since prices and allowances do not increase. A nonbare irredundant witness never requires $T$ itself. Use
$$
          \mu(X)=v(X)-|X|/2
$$
for a face set, counting only vertices on its faces. We distinguish the source triangulation from the complex on the actual names.

**Lemma 2.** Suppose that an irredundant witness has one repeated face image $F$, with $\lambda\ge3$ occurrences. Its record $X$ satisfies
$$
                     \mu(X)\le 4-\frac32\lambda.                   \tag{5}
$$
At equality, take a polygon as in §1 for $h=\lambda$. Give the three colours three distinct names, and the interior vertices distinct names different from those three. Mark any one polygon face as the cap $T$. Then $X$ consists of the remaining polygon faces and $F=abc$. These are all the equality cases. They require each noncap polygon face at least once and $F$ at least $\lambda$ times in **any** filling using only $X$. Those multiplicities are attainable simultaneously.

**Proof.** We use the multiplicity-nonincreasing word surgeries of [R, §3][R]: a relation expressing the boundary as a product of conjugates of triangular relators gives a filling using at most the indicated copies. One takes a planar van Kampen diagram and removes digons, folds and vertex excursions; the boundary has three different names. In particular two equal-image faces sharing a source edge could be cancelled and hence cannot occur in an irredundant witness.

Cap the source disc to a sphere by $T$. The $\lambda$ copies of $F$ are edge-disjoint triangles. Take any connected component of their union, with $l$ copies, using ordinary connectivity, **not** just edge adjacency. Its graph has $3l$ edges, none a bridge. The complementary region containing the cap is a disc after separating boundary visits, with boundary walk of length at most $3l$ and no repeated edge. This uses just the embedded graph of the chosen component, ignoring all other components, as in [R, §3][R].

This walk maps into the three-edge circuit of $F$ and has winding $w$, with $3|w|\le3l$. Keep the faces in the cap region, apart from the cap itself, and fill its perimeter word with $|w|$ copies of $F$. This gives a filling of $T$: on the disc with marked cap the two boundary words agree up to conjugation and the other face relators, each used once. This argument works also when the cap touches the perimeter. The only other copies of $F$ still used are those in the open region. Irredundancy forces $|w|=l$. Therefore the walk has length $3l$ and goes coherently around the three colours; in particular every graph edge is on that region. The other complementary regions are precisely the $l$ triangles, since every edge already has its two sides accounted for. Euler's formula gives $2l+1$ graph vertices.

If there are $r$ components, at least $2\lambda+r-3$ names are lost from the source vertex count, since all their vertices together have just three names. With $A$ source faces there are $(A+5)/2$ source vertices, and $K=A-\lambda+1$. Thus
$$
          \mu(X)\le 5-\frac32\lambda-r.
$$
Equality in (5) requires one component and no further naming losses. The cap region is now the required $3\lambda$-gon with a marked face. Splitting visits produces a genuine simple triangulation: original vertices off the rim are unchanged and splitting vertices introduces no parallel edges.

A chord would cut off a part away from the cap. Keeping the part with the cap gives a strictly shorter perimeter on the same three colours, hence a smaller absolute winding. Likewise if an interior vertex sees two visits of the same colour, cut along the two-edge path through it. That path maps to a backtrack, and the omitted boundary arc has length at least three. In either case the retained region would give an improvement by the same word argument. This proves both conditions of §1.

Conversely, in such a polygon $D$ the only coincident edges under the naming are rim edges of the same colour pair. All polygon faces are distinct as triples and none is $F$: a face has at most one rim edge, and any repeated triple would give an interior vertex seeing two same-coloured positions. The perimeter winds $\lambda$ times, so the multiplicities in the lemma suffice. For necessity push the capped source sphere of any such filling to an integral two-chain on the named complex. The cap has coefficient one after orienting. The edges internal to $D$ are all ordinary and distinct, so propagation across them forces coefficient one on every polygon face in coherent orientations. The boundary of this chain of polygon faces is $\lambda$ times the rim circuit, forcing coefficient of absolute value $\lambda$ on $F$. This proves the last assertion and irredundancy. Finally $v(X)=k+3$ and $|X|=f_{\lambda,k}$, giving equality. $\square$

### Counting supports rather than presentations

The degree-one edges of $X$ are exactly the sides of the marked triangle away from the rim. There are at least two, recovering $T$. Restore it. The three edges of degree $\lambda+1$ identify $F$. Remove $F$ and glue faces together only across ordinary edges, separating vertex fans. This recovers $D$: around each original rim position the fan is an interval; different visits of the same colour cannot share an interior edge, and interior vertices retain their full links. Thus this is recovery from the **open** support, with no choice of a lift.

All $6h$ dihedral orders of the rim preserve the partition into colours, up to permutation of the three names. Fixing an order pointwise kills the automorphism group by face propagation. Consequently the sum of inverse automorphism orders of the open supports of size $f_{h,k}$ is $f_{h,k}b_{h,k}/(6h)$. It is immaterial whether the missing circuit is marked separately.

For bounds, use the counts of triangulated triangular discs with fixed boundary and unlabelled interior, by [Luria–Peled, Theorem 2.1][LP] divided by $i!$:
$$
 t_i=\frac{6(4i+1)!}{i!(3i+3)!}=O(\rho^{-i}(i+1)^{-5/2}).
$$
Coning the rim of $D$ to a new vertex and marking the ordered triangle on the first rim edge gives an injection into triangular discs with $k+3h-2$ interior vertices: remove the marked face, and recover the original rim by the cone link after restoring it. Thus
$$
                    b_{h,k}=O_h(\rho^{-k}(k+1)^{-5/2}).             \tag{6}
$$
Examples exist: use one interior vertex per rim edge, join consecutive such vertices around their common rim vertex, and cone the inner ring to another interior vertex. This proves the asserted bounds and positivity for $B_h$.

## 3. From actual tests to the leading supports

Call the open supports in Lemma 2 at $\lambda=h$ **polygons**, always counting a named face set only once. For the price and time in (4) let $X_h(L,c')$ count present polygons with $|X|+\sigma\le L$. We claim, simultaneously in our comparisons and price conventions,
$$
 \mathbb E\sup_{L,c',\,\mathrm{choices}}
                   |D_h(L,c')-X_h(L,c')|=O(n^{q_h-1/4}).            \tag{7}
$$
We can even sum absolute discrepancies over individual circuits inside the supremum.

Here are details of the application of [T, §§2–4][T] to this claim. In the notation there $\mathcal U_\infty=\mathcal S_1$. A bounded $\mathcal U_b$ is also an admissible test for that argument: descent preserves the predicate, all its records are in the class for the same long-record estimate as $\mathcal S_1$, and the estimates for extensions concern all irredundant records. The prices on the same record need not be unique. Take $q=q_h$, write $M=\lceil n^{2a}\rceil$, and use $a$ small enough for the bounds at this fixed $q$. For a circuit $T$ and the Boolean test $g_T$ of the difference, form
$$
 \beta_T(V)=\sum_{U\subseteq V}(-1)^{|V|-|U|} g_T(U).
$$
By [T, (15)][T] the actual counts can be replaced by the sum of these coefficients over present named $(V,T)$ with $\mu(V)\ge q$ and $|V|\le M$, with the right-hand error of (7). For the individual-circuit version, the proof there counts the stopped chains **before** summing over circuits, including all high-level subassemblies for which a further record crosses the truncation, so it bounds the sum of absolute errors as well. Terminal discard costs for sums of indicators use the same bound $n^3$. This works also with the smaller terminal $c_n$ of this paper.

If a coefficient is nonzero, $V$ is a union of records at this same $T$, since an unused face cancels in inversion. Some subset satisfies the difference test. It supplies an irredundant record in $\mathcal U_\infty$ with multiplicity $\lambda\ge h$, since otherwise it passes the excluded test at the same price. Lemma 2 gives level at most $q_h$. Every strict enlargement by a further record on $T$ loses at least $1/2$ by [T, Lemma 3][T]. Thus at retained levels the sole possibility is the polygon itself, with $\lambda=h$. By necessity of its multiplicities, no proper subset can pass, even allowing any number of reusable images. At allowed price the coefficient is one for both comparisons: $A-K\ge h-1$ is necessary on that support. The tail of polygon counts at sizes $>M$ is negligible to every power by (6) and the terminal margin, proving (7).

In either clock a set of $f$ prescribed faces has probability at most $(c'/\sqrt n)^f$, and for fixed $f$ the error after multiplication by $n^{f/2}$ tends uniformly to zero. Summing injective namings, using $\mu=q_h$ and then (6), proves (4). In particular an incorrect count anywhere in (7) has probability $o(n^{q_h})$. The polygon counts themselves are increasing in both parameters; this proves the comparison of events in Theorem 1 once we identify the nonzero probability at terminal time.

## 4. A unique primitive polygon

A nonempty sublist means a nonempty subset of faces, counting only the vertices used. We call a polygon **primitive** if every proper nonempty sublist has $\mu>q_h$. Here it matters that $h\ge3$.

**Lemma 3.** Every nonempty sublist $I$ of a polygon $X$ has $\mu(I)\ge q_h$. The equality sublists are exactly the polygons obtained by replacing a triangular subdisc of $D$ containing the marked face by one marked triangle. This includes doing nothing. In particular there is a unique primitive subpolygon.

**Proof.** Write $S$ for the selected polygon faces, $k'$ for the number of their interior vertices of $D$, and $b$ for the number of their rim positions. First include $F$. Cone the entire rim to a new apex. On the resulting sphere take the cone faces and $S$. A proper nonempty face set of a simple triangulated sphere with $v$ used vertices has at most $2v-5$ faces: its binary boundary is nonempty by face adjacency, hence has at least three edges, and there are at most $3v-6$ edges. At equality the chosen graph is maximal planar with exactly one missing facial triangle in its embedding. The complement is a triangular disc in the original sphere. These statements include the three-vertex case with the two sides of a triangle.

Our set misses the cap, so
$$
       3h+|S|\le 2(3h+1+k')-5,\qquad
       \mu(I)=5/2+k'-|S|/2\ge q_h.                                  \tag{8}
$$
Equality means the complementary disc $\Delta$ lies in $D$ and contains the mark. None of the original rim vertices can be in its interior. Its perimeter uses at most two rim positions, and any two are consecutive, by the no-chord condition. Contracting the filling of $\Delta$ to a single marked triangle preserves both polygon rules. Conversely such a replacement plainly gives equality.

If $F$ is absent and three colours occur, adding $F$ lowers the level by $1/2$, so equality is impossible. With $r\le2$ colours, $b\le rh$. For $b\ge3$ we have $|S|\le 2k'+b-2$: complete the outside on the $b$ used positions by their cyclic polygon and cone these positions from outside, then use the planar bound on the total number of facial triangles. Equivalently, draw the consecutive joins along the rim outside the drawing, using existing joins if present. The same bound for $b\le2$ follows from $|S|\le 2(k'+b)-4$. Thus
$$
             \mu(I)\ge 1+r-b/2>4-3h/2
$$
for $h\ge3$.

For two equality sublists, use
$\mu(I\cup J)+\mu(I\cap J)\le\mu(I)+\mu(J)$,
where $\mu(\varnothing)=0$. As $q_h<0$, the intersection is nonempty and has level $q_h$. Taking all intersections leaves the unique primitive subpolygon. $\square$

Conversely start at a primitive polygon $C$ and replace its missing triangle by **any** triangulated triangular disc $W$ with fresh interior names and any one of its faces marked as the new cap. This preserves the two polygon conditions, since the replaced triangle meets the original rim in at most two consecutive positions of different colours. It adds $d$ vertices and $2d$ required faces if $W$ has $d$ interior vertices. Every polygon arises uniquely this way: its primitive face set is intrinsic, the intrinsic missing triangle of that set is the boundary of $W$, and the polygon with the cap restored determines the whole replacement. In particular there are no hidden choices of rim lifts.

One can multiply the inverse-automorphism masses in this construction by first working with injective names on the actual vertices. For each named primitive with fixed names on its missing triangle, the number of extensions on an additional prescribed set of $d$ names is $(2d+1)t_d d!$. Thus if $P$ denotes the series of inverse-automorphism masses of primitives, weighted by $c$ per required face,
$$
           B_h(c)=P(c)\sum_{d\ge0}(2d+1)t_d c^{2d}=P(c)H(c^2).
                                                                    \tag{9}
$$
Indeed Lagrange inversion, with $z=t(1-t)^3$, gives
$$
 \sum t_d z^d=(1-2t)/(1-t)^3,\qquad
 (1+2z\partial_z)\sum t_d z^d=(1-t)^{-3}.
$$
This proves $P=P_h$ and the sign and positivity claims in §1.

The presence of at least one polygon is exactly the presence of a primitive. For a bounded size cutoff the expected primitive count is asymptotic, after scaling by $n^{-q_h}$, to the corresponding partial sum of $P_h(c)$. The expected number of ordered pairs of distinct such primitives is $o(n^{q_h})$. Pairs with no common face contribute $O(n^{2q_h})$; otherwise a common face set must be proper in both, by primitivity, and has level at least $q_h+1/2$. Additional common vertices only decrease the union exponent. These bounds sum over finitely many overlap patterns, and the union probability in uniform order has the same upper bound as in independent time. Finally the expected number of primitives beyond the cutoff divided by $n^{q_h}$ is bounded by the corresponding tail of $B_h(c_*)$, uniformly in $n$. Taking the cutoff to infinity proves the second line of (3) and asymptotic uniqueness given occurrence.

## 5. Growth from one missing triangle

In this section the outer triangle is ordered, its three names fixed. A **shell** is a triangulated triangular disc $W$ with a marked face removed from its requirements. The removed face gives the terminal triangle. If $d$ is the number of internal vertices, the shell has $2d$ required faces. It is **elementary** if $d>0$ and there is no intermediate three-cycle which encloses the marked face, other than the outer and the marked triangles themselves. Here enclosing refers to the closed region on the side away from the exterior, and we allow these circuits to touch.

The shells have a unique decomposition as an ordered sequence of elementary shells, empty for $d=0$. Indeed the triangular circuits enclosing the interior of the mark are nested. In a simple planar triangulation two triangles are disjoint, meet at one vertex, share one edge, or coincide. Their inside regions must be disjoint in their interiors or nested, by separation along the two simple boundaries (in the shared-edge case use the other two paths between its ends). Cut successively along the nesting chain, replacing the inner region by a marked triangle at each stage. Conversely filling that triangle with the next shell restores the chain: a three-cycle cannot mix a strict interior vertex with an exterior vertex off the separating triangle. Fix the order on each new terminal triple by any deterministic convention. An ordered outer face leaves no automorphisms. Hence with $e_d$ the number of elementary shapes,
$$
              \sum_{d\ge1}e_d z^d=1-H(z)^{-1}=E(z).                \tag{10}
$$

We record two facts used to prove independence of successive growth steps.

* Every elementary shell uses all three old vertices. In fact each outer vertex is in at least two faces before removal of the mark: otherwise the outer triangle itself would be a face and $d=0$. Every required face uses a new vertex. The new terminal contains a new vertex and therefore has at least two new edges.
* For a proper nonempty set $J$ of its required faces, let $s(J)$ count the vertices it uses outside the outer triple. Then
$$
                  s(J)-|J|/2\ge1/2.                               \tag{11}
$$
For the whole shell this difference is zero. For (11) add the outer triangular cap on the other side, forming a simple sphere since $d>0$. Apply the planar inequality of §4 to $J$ and the cap. Equality in the weak inequality would give a complementary triangular disc containing the mark, strictly between the outer and marked triangles, contrary to elementarity.

### Simultaneous insertions

Fix a named primitive $C$ of bounded size and condition on its presence at terminal time. Its missing triangle is $O$. Each polygon extension of $C$ is a path of elementary shells with the next shell at the previous terminal triangle; require its new names to be fresh off $C$ and all ancestors on this path. This includes the path of length zero. The set of extensions is a tree by the unique decomposition. Restrictions to fresh names on a path do not impose any condition across different branches.

Call a finite family of paths, closed under prefixes, **separated** if each shell's internal names are fresh even across branches. Each child is taken only once at its parent. Add the shells in parent-before-child order. We show that the first failure of separation costs $O(n^{-1/2})$ in the sum of conditional probabilities for fixed finite shapes.

For a new shell let $J$ be its required faces already among those of $C$ and the preceding shells. If $J$ is nonempty and proper, the new number of free names is at most $d-s(J)$, and (11) pays at least $1/2$ in the exponent. If $J$ is empty but an internal name is old, at least one power is lost. For fixed shapes the number of ways to specify collisions with previous names is bounded. Conditional on the previously required faces, each new face costs at most $c_n/\sqrt n$ also in uniform order. After any first loss, later steps cost $O(1)$ even if $J$ is the entire shell. We must exclude an all-old shell at the **first** failure.

Suppose it occurred. Follow its path back to $C$. The required faces along the full path, excluding $C$, are a subset of the preceding separated tree of shells. Indeed each step uses a new vertex off $C$ in every triangle, so these faces cannot be in $C$. They have relative level zero, counting names outside $C$ minus half the face count. In any subset of a separated tree this level is at least the sum over its shells of the left sides of (11), with zero allowed for empty and full selections. This is because the new vertices of different shells are disjoint, and a name of an unselected ancestor might also be used. Consequently our subset consists of **whole** shells.

Take binary boundaries. For a shell from $O_i$ to $U_i$ the boundary of the required faces is the sum of the two triangular circuits. Thus the boundary of the supposed path is $\partial O+\partial U$, where $U$ is its terminal triangle. The root and all terminals of the previous separated tree have linearly independent triangular boundaries. In fact, in a nonempty sum the latest terminal used contributes two edges at a vertex fresh at its birth. If the sum is itself a triangle, it must be that terminal, since the two edges determine it; all the remaining summands must then cancel, so there are none. The same statements hold if only the root is used.

Apply this to $\partial U$ expressed by adding $\partial O$ to the boundaries of the selected whole shells. It follows that $U$ is a previous terminal (not $O$, by freshness on the path). In a tree there is only one subset of its edges with binary boundary the root and this terminal: the path between them. So the selected shells are exactly that previous path. Its required triples together with $U$ recover the filled triangular disc on the actual names, since all interior names on each path are distinct and off the outer triple. The unique elementary decomposition recovers the same path, contradicting distinctness of the new child. This proves the claimed saving. In particular duplicate terminal circuits from genuinely different paths have vanishing probability at bounded sizes.

## 6. The conditional tree, with times and prices

Condition on any of the equivalent terminal occurrence events of Theorem 1. Measure time by $c'/c_n\in[0,1]$. The following finite random tree describes the joint limit.

* Choose one unlabelled primitive $C$, with probability
$$
              \frac{c^{|C|}}{|\operatorname{Aut} C| P_h(c)} .
$$
Give it an independent time mark distributed as the maximum of $|C|$ independent uniforms on $[0,1]$.
* Independently at every node, for each elementary shape of size $d$ use a Poisson number of children of mean $c^{2d}$, independently over shapes. Give each child an independent mark distributed as the maximum of $2d$ uniforms. All these marks are independent given the shapes.
* The birth of a node is the **maximum along the path**, including its own mark and that of the root. Its $K$ price is $|C|+2\sum d_i$ over the shells of the path; its $A$ price is this plus $h-1$.

For each comparison, time and price cut, count exactly the nodes born by that time and within the cut. Thus the two comparisons have the same limiting answers for the same price convention, even as functions of time and cut. One formulation of convergence is in the time Skorokhod space with supremum norm over all discrete price cuts including infinity. At fixed price the limiting jumps need not have size one.

**Proof.** First fix $C$ with specified names of bounded size and condition just on its presence. Truncate to paths with sum of sizes at most $D$, fixed. There are finitely many shape types at this cutoff. Fix an order on the outer triple of each shell, for instance increasing order of the actual names. At any stage a shape with its outer vertices fixed has no automorphism fixing these vertices pointwise, by face propagation. A separated child of size $d$ therefore has $(n-O(1))_d$ choices, even if the parent order depends on previous names. For a fixed finite tree pattern, requiring specified children distinctly and in order at each parent, the sum over separated realizations of its conditional presence probabilities tends to
$$
                              \prod_i c^{2d_i}.                    \tag{12}
$$
There is no factorial denominator for these ordered choices. The conditional probability for a bounded number $l$ of new distinct faces is exactly $p_n^l$ in independent time, and $(1+o(1))p_n^l$ in uniform order, where $p_n=c_n/\sqrt n$. Nonseparated realizations contribute $o(1)$ by §5. Conditional on presence, the times on boundedly many distinct faces, including those of $C$, are asymptotically independent uniforms after normalization. In uniform order these are distinct random ranks in the first $\lfloor\binom n3 p_n\rfloor$ positions divided by $\binom n3 p_n$. Hence (12) also holds with the corresponding factors for arbitrary fixed interval tests on the individual marks.

These are the factorial pattern expectations of the proposed branching tree. To detail why they suffice, partition the marks into finitely many intervals and count vertices according to their full sequences of shapes and mark bins. Any mixed power of these counts expands by identifying the *genealogically identical* prefixes of its lists of paths and summing the resulting finite tree patterns. The number of patterns is finite at every fixed moment order, and children prescribed as distinct can be ordered by their first occurrence in the lists. Thus all mixed moments converge. The limiting truncated total population has finite exponential moments of every positive order, by finite-depth iteration of the Poisson generating function. This determines the joint law. Equivalently one can retain the tree itself: count any given depth-truncated pattern together with the total population and use the same moment argument, weighting the population law by the number of ordered occurrences of that pattern. This weight is polynomially bounded in the population for a fixed pattern, and at population equal to the pattern's size the occurrence count tests for the whole tree up to a fixed symmetry factor.

Letting the bin mesh vanish gives joint convergence with real marks. For example, truncate the population as well using its bounded first moment, then separate the finitely many different independent marks by bins with probability arbitrarily close to one. Equality of path maxima coming from the same mark is preserved exactly. An increasing time change aligning the distinct marks gives convergence in the stated process space.

Truncation in $D$ is uniform. For a fixed named $C$, the expected number of extensions of total size $d$ conditional on presence is at most
$$
                           (2d+1)t_d\,c_*^{2d},
$$
by the single replacement description of §4 and the uniform-order bound on conditional face probabilities. The series is summable. In the limiting tree the offspring mean is $E(c^2)\le37/64<1$, and the expected number of paths of total size $d$ is the same coefficient with $c$ in place of $c_*$ by (10). Thus the infinite list of possible shapes and depths causes no additional limit term.

Finally we may mix over the primitive. For bounded primitive sizes, the probability of two distinct present primitives in that range is $o(n^{q_h})$ by §4. The probability of any larger primitive divided by $n^{q_h}$ tends uniformly to zero with the cutoff. We can therefore sum the conditional calculation for each bounded primitive with its ordinary occurrence weight and let the cutoff tend to infinity. More explicitly, for a bounded functional the discrepancy of this sum from the expectation on the event of at least one primitive is bounded, up to a constant, by the expected number of pairs among bounded primitives plus the probability of any larger one, since on an outcome with just one bounded primitive and no larger one every polygon extends that primitive. Equation (7) gives another $o(n^{q_h})$ discrepancy, also for conditioning on actual occurrence. Division by the second line of (3) proves the asserted conditional convergence.

The generating function $G(x)$ of the total population satisfies $G=x\exp(E(c^2)(G-1))$ by independence. Lagrange inversion gives the last line of (3). The convergence of conditional means follows separately from the first two lines of (3), so no uniform integrability is being presumed. $\square$

The distinction between a circuit count and an occurrence probability is crucial here. The former marks any admissible polygon face; the latter marks only a primitive hole. Their ratio measures the entire population generated from one hole, not the number of ways of mapping one disc onto the same support.

## References

* [T] [A third Brownian family and all the mean coefficients][T], §§2–4, especially Lemma 3 and (15).
* [R] [A rank charge for repeated faces of a filling disc][R], §3, the disc surgeries with separate bounds on the multiplicities.
* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1, for the labelled triangular disc counts.

[T]: a-third-brownian-family-and-all-mean-coefficients.md
[R]: logarithmic-reuse.md
[LP]: https://arxiv.org/pdf/1806.03351#page=3
