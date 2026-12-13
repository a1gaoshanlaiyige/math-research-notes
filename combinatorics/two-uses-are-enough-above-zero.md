# Two uses suffice at nonnegative level
## A sharp five-edge allowance and the pentagonal Poisson law

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 让一张填盘里不同的三角面可以落到同一位置。把一个面多用两遍，和把两个面各多用一遍，算不算同样的代价？我们给出一个确定性的分界：只要像的顶点数不小于所需面数的一半，任何不能继续删减的填盘中，每张面最多出现两次。这让两套随机预算不仅主项相同，而且在临界值左侧的移动区间，整个过程以高概率完全相同。还有一条更小的界：只数碰上三张不同面的边，最多允许五条，就能保住大预算下的所有可填性与两种价格。四条却不够。差别来自沿着射影平面的一条本质五边圈贴上一张盘；我们算出这样一簇例外何时出现、如何生长。以下结果限于给定的稀疏预算，不声称已处理任意复杂的零伦。

## 1. Statements

A triangular filling is a simplicial triangulated disc with vertex names, three distinct boundary names giving a circuit $T$, and every face nondegenerate on the names. Write $X$ for the set of required triples, $K=|X|$ for the number of distinct ones, $A$ for the number of source triangles. A bare face is allowed. A filling is **irredundant** if no other filling of $T$ weakly decreases every face multiplicity and strictly decreases at least one, including zero multiplicities in the comparison. Define
$$
                 \mu(X)=v(X)-K/2
$$
with $v$ counting the vertices on the listed faces. Restore $T$ as a cap. A **branch edge** is an edge in at least three distinct triples of $X\cup\{T\}$; let $u$ be their number.

Use a normalized version $Y$ of the capped image, splitting a vertex into one copy for each connected component of its link. Edges and faces correspond bijectively. In the nonbare irredundant case $T\notin X$; write $w$ for the number of extra vertices obtained by splitting. Then
$$
                   \mu(Y)=\mu(X)+w-1/2.
$$

**Theorem 1 (deterministic).** Suppose a nonbare filling is irredundant and $\mu(Y)\ge-1/2$. In particular this hypothesis holds if $\mu(X)\ge0$.

1. Every face occurs at most twice.
2. There is a filling using only the required triples, with **both** $K$ and $A$ no greater, for which $u\le5$.
3. If no such replacement has $u\le4$, then $\mu(Y)=-1/2$ and $Y$ is a simplicial projective plane $P$ containing the cap, with a simplicial disc $D$ attached along a simple essential five-cycle of $P$. The intersection is exactly this cycle.

Both $P$ and $D$ can have chords of the cycle, but not the same chord. Conversely, on such an attachment with distinct names on its vertices, omit any plane face $T$ from the requirements. Every filling of $T$ using this list needs all the noncap plane faces at least once and the disc faces at least twice, and these multiplicities are attained together. The branch allowance five is therefore necessary. The bound on multiplicities in part 1 fails already at $\mu(X)=-1/2$, by the nine-gon construction of [M, Lemma 2][M].

The distinction in part 2 is deliberate: a replacement to reduce the branch count may change *which* faces are used twice. Part 1 applies to the given irredundant filling itself.

### Random consequences

Keep the complete graph on $[n]$. As in [T][T], take either independent uniform birth times on unordered triples up to $p=c'/\sqrt n$, or the first $\lfloor\binom n3p\rfloor$ triples in uniform order. Use the following families of fillings:
$$
 \begin{split}
 \mathcal R_j &: A-K\le j,\\
 \mathcal S_j &: \text{at most }j\text{ distinct triples occur more than once},\\
 \mathcal B_s &: u\le s .
 \end{split}
$$
We also use these symbols for the **sets of circuits** admitting such a filling, specifying the price bound $L\in\{1,2,\ldots,\infty\}$ and the choice of price $K$ or $A$. Count circuits without order.

**Theorem 2.** For every $\epsilon>0$ there exist $a,\delta>0$ such that for
$$
      0<c_n\le c_*(1-n^{-a}),\qquad c_n\to c>0,\qquad
      c_*=\sqrt{27/256},
$$
the following equalities hold with failure probability $O(n^{-1/2+\epsilon})$, simultaneously for $0\le c'\le c_n$, both prices and all price bounds:
$$
 \begin{split}
       \mathcal R_j&=\mathcal S_j
                           &&(0\le j\le J=\lfloor n^\delta\rfloor),\\
       \mathcal R_J&=\mathcal B_s
                           &&(5\le s\le\lfloor n^{1/200}\rfloor).
 \end{split}                                                       \tag{1}
$$
In the first line the probability of any failure is $\Omega(n^{-1/2})$. When $c<c_*$ the upper error in both lines is $O(n^{-1/2})$.

There is a genuine gap between four and five. Let $Z_n$ be the number of circuits in $\mathcal B_5\setminus\mathcal B_4$ at terminal parameter $c_n$ and unlimited price. To state the constants, a **pentagon support** is the unmarked face set
$$
                         X=(P\setminus\{T\})\cup D
$$
in Theorem 1, with distinct vertex names before forgetting names. Call it primitive if every nonempty proper face subset has positive $\mu$. Let $\mathscr C$ be the set of isomorphism classes of primitive pentagon supports, with **no** cap specified. For $C\in\mathscr C$, let $m(C)$ count distinct triples which can be the missing cap in this description. Put
$$
 \lambda_C=\frac{c^{|C|}}{|\operatorname{Aut} C|},\qquad
 \Lambda(c)=\sum_{\mathscr C}\lambda_C,\qquad
 M(c)=\sum_{\mathscr C}m(C)\lambda_C .                              \tag{2}
$$
These are convergent sums, even at $c=c_*$, with $0<\Lambda(c)\le M(c)<\infty$. Set
$$
  c^2=t(1-t)^3,\quad 0\le t\le1/4,\qquad
  H=(1-t)^{-3},\qquad E=1-1/H .
$$
Let $G(x)$ be the probability generating function of the total population, including the ancestor, of a branching process with Poisson offspring of mean $E$. Thus $G=x\exp(E(G-1))$.

**Theorem 3.** For either clock,
$$
 \begin{split}
 \Pr(Z_n>0)&\longrightarrow 1-\exp(-\Lambda(c)),\\
 \mathbb E Z_n&\longrightarrow H M(c),\\
 \lim_n\mathbb E x^{Z_n}
       &=\exp\left(\sum_{\mathscr C}\lambda_C
                   \big(G(x)^{m(C)}-1\big)\right),\qquad 0\le x\le1 .
 \end{split}                                                       \tag{3}
$$
The first limit also holds for a difference anywhere in the interval, at any price cut in either convention. Section 7 gives the limiting process, including its birth times. The powers in the last line are important: a set of faces is sampled just once, no matter how many choices of a missing cap it permits.

## 2. A relative cost

All complexes of faces are generated by those faces, and a puncture in a cap can be at its centre. Here are the only general inputs about the image that we use.

* By [T, §2][T] and [B, §2][B], the capped source sphere lifts to $Y$, every edge has degree at least two, and face adjacency across edges is connected. The interface of any partition of the faces into two nonempty classes contains a cycle. Adjacent source faces cannot have the same image by cancellation. In particular across a degree-two edge the two image faces have equal multiplicity, by pairing the preimages on opposite sides.
* By [T, Lemma 3][T], for **every** nonempty proper set of red faces in $Y$, the white faces add at most $-1/2$ to $\mu$:
$$
        v_{\rm off\ red}-\tfrac12 f_{\rm white}\le-1/2 .             \tag{4}
$$
Here the vertices counted are those not used in red. This is the first inequality in [T, (11)]; its proof on the normalized complex uses only the cyclic interface and the edge degrees, not a bound on the number of branch edges or on the sizes.
* To give an upper bound on multiplicities it suffices to express the prescribed triangle word as a product of conjugates of face words or their inverses with these bounds. We use the planar surgeries of [R, §3][R]. In particular a disc with a marked face gives an expression of that face using the other faces once and the rim relation once. A closed sphere using the cap exactly once gives an expression of the cap using the other faces. These statements allow collapsed regions mapping to the graph, and maps need not be injective on the names. One can puncture the noncollapsed faces and read the boundary relation in a punctured sphere or disc. Its planar diagram can be made simplicial at the three distinct outside names, without increasing any individual count.

Take a minimal binary two-cycle support $Z$ containing the cap, which exists by pushing forward the source modulo two. It is a minimal nonempty support: a smaller cycle missing the cap could be subtracted. Thus $Z$ has connected face adjacency, $\beta_2=1$, and even edge degrees. With homology over $\mathbb F_2$,
$$
      \mu(Z)=2-\beta_1(Z)-\tfrac12\sum_e(\deg_Z e-2)
                    \in\{0,1,2\}.                                 \tag{5}
$$
The lower bound follows from (4) and $\mu(Y)\ge-1/2$; when $Y=Z$ use integrality.

We will use the following elementary classification, also in [N, Lemma 2][N]. At level two $Z$ is a sphere. At level one either $Z$ is a projective plane, or there is a sphere mapping onto it using every face once. Indeed, with no exceptional edges separate the vertex fans; the connected surface obtained has Euler characteristic at least that of $Z$, increasing by one for each extra vertex. At level one the only other possibility is a single edge of degree four and $\chi(Z)=2$. The ordinary edges still connect the faces: a component has binary boundary on that single edge, necessarily zero. Cutting this edge and separating fans increases the edge count by three and the vertex count by at least two, from the four boundary corners over the two ends. The result is a disc whose four rim sides alternate on the one edge. Cap by a disc mapped into that edge. This proves the assertion with the spherical map, which is all we need. In particular, except for the projective plane, these cases already give a one-use replacement with at most one branch edge, so irredundancy proves part 1 as well.

### Minimal relative supports

Take old faces $P$ containing the cap, and a nonempty set $D$ of remaining faces which is minimal supporting a nonzero two-chain with boundary on the old edges, over $\mathbb F_2$ or $\mathbb Q$. Write
$$
 r=\#\{\text{incidences of }D\text{ on old edges}\},\qquad
 b=\sum_{\text{fresh edges of }D}(\deg_D e-2),\qquad
 l=|D|/2-v_{\rm new}.
$$
Fresh means not in $P$; new vertices are those not in $P$. The faces of $D$ connect across fresh edges, and every such edge has at least two incident faces by the boundary condition. The relative two-cycle space on $D$ has dimension one by minimality, so Euler characteristic gives
$$
 l=\frac{r+b}{2}-1+\beta_1(P\cup D,P).                              \tag{6}
$$
We use this when there is old contact, so relative degree-zero homology vanishes. In particular $b\ge0$. If there is contact then $r\ge2$, since a boundary carried by one edge is zero and one incidence cannot cancel.

When $l=r/2-1$, all fresh edges have degree two. Split the edges with old incidences into one rim side each, meaning one separate copy per incidence; separate vertex fans as well. This gives a connected surface with $r$ rim sides, and at least $v_{\rm new}$ interior vertices. Its Euler characteristic is therefore at least $r/2-l=1$. Hence it is a disc, with distinct fresh interior vertices and no old vertex in the interior. Its boundary walk may visit the same old vertex more than once. If that walk is simple, it is an actual simplicial disc meeting $P$ in just the circuit.

A useful variation is to choose the support minimally subject to a nonzero value of a linear functional on its boundary. The support is still minimal for a nonzero relative cycle. Otherwise a smaller cycle has functional zero, and a multiple of it can be subtracted to cancel one of the original nonzero coordinates.

## 3. The projective plane: two compatible discs

Assume $Z=P$ is a projective plane and $T$ the cap. There are further faces: the rim of a punctured projective plane is not null-homotopic. On the exterior faces, let $V$ be the space of relative binary cycles with boundary in $P$. Consider the map
$$
                \omega: V\longrightarrow H_1(P;\mathbb F_2)
                               \simeq\mathbb F_2 .
$$
Let $A_0$ be the restriction to the exterior of the binary push-forward of the given capped sphere. Then $A_0\in\ker\omega$ because its boundary is the boundary of the chain on $P$ as well. There is also a rational relative chain whose boundary is nonzero in the first homology of $P$ punctured in $T$. Indeed the signed sphere push-forward has coefficient one on the cap, whose rim represents twice a generator of this punctured surface. The other plane faces cannot change this class.

We need a short-boundary observation over either field. In the binary case take a minimal relative support with $\omega\ne0$; in the rational case take a minimal support with the punctured-surface functional nonzero. In both cases the boundary is nonzero even as a chain on the graph, so $r\ge3$. By (4),
$$
                    l\le3/2,\qquad
                l\le1\text{ if }P\cup D\ne Y.                     \tag{7}
$$

**Lemma 4.** Each such support supplies a disc relation with boundary a simple circuit of $P$ and using the faces of $D$ at most once each. The circuit has the indicated nonzero class. A proper exterior support supplies a genuine disc on a three- or four-cycle and uses all its faces. For a full exterior support the circuit has length at most five; $r+b\le5$. If there are five branch edges in $P\cup D$, it is a genuine disc on a simple five-cycle, meeting the plane exactly there.

**Proof.** Formula (6) gives $r+b\le5$, or $\le4$ for a proper support. With $r=3$ the three incidences are a triangle; $b=1$ is impossible, since the binary boundary of the sum of all faces of $D$ would then be that triangle plus a lone fresh edge. For $r=4$, the old edges carrying the nonzero boundary must include a circuit. If four distinct edges occur, they all have nonzero coefficient, so the graph of those edges is a four-cycle. Indeed a simple graph supporting a circulation nonzero on all four edges has no leaves or bridges. Then $b=1$ is again impossible. Otherwise there is a triangle with one edge repeated. The two singly used edges would need a fresh edge to complete the binary boundary into a cycle if $b=1$, and that required edge is old. If $b=0$ the two singles alone cannot be a cycle. This exhausts the four-incidence case.

Thus a proper support has $l=r/2-1$ by (6)–(7), giving the stated disc. For the full support, the same conclusion applies at $r=4,5$, allowing a walk at $r=5$. Cyclically reducing a nontrivial closed walk of length at most five in a simple graph gives a simple circuit: otherwise there are two closed segments each of length at least three. The boundary of the disc supplies the class in question since coefficients propagate across the ordinary edges, giving a scalar multiple of the oriented rim, or its binary version. Free backtracks add no face cost. Five distinct branch edges require five distinct old edges here, hence a simple rim.

It remains to consider $r=3$ when (6) does not give the ordinary disc. Then $l=3/2$ and $b=0$ or $2$. In the latter case there is a single fresh edge of degree four, since two of degree three would not give a binary circulation together with the old triangle. Write $\alpha$ for the old triangle. Thus the sum of $D$ modulo two has boundary $\alpha$. If some proper subset has that boundary, choose one minimal with it. This is a minimal relative binary support, as its boundary is on the only three contact edges. The proof for proper supports gives a disc there, without needing an essential homology class. Its rim $\alpha$ carries the required nonzero class, irrespective of orientation. Otherwise $D$ with a triangle added along $\alpha$ is a minimal absolute binary cycle support. The added triangle was not already in $D$, since it alone would be a proper relative support in this exceptional case. Its level is at least $5/2-l=1$, allowing also isolated old vertices. By §2 it gives the required once-only relation unless it is a projective plane. But in that case the rim of the puncture at $\alpha$ is nonzero in rational homology of $D$. The rational chain noted at the start of this section is supported on $D$ since it is the full exterior, and its boundary is a nonzero multiple of $\alpha$. This contradiction completes the proof. $\square$

### Choosing the second support

If $\omega=0$, take the rational option in Lemma 4. Its simple circuit cannot be essential: a disc relation for an essential circuit gives a binary relative cycle of nonzero class. Thus it bounds a disc on the plane, necessarily containing the cap by the punctured-surface condition. Use that region and the supplied relation to fill $T$ once per face at most. In fact this would omit the faces in the complementary Möbius band, contrary to irredundancy.

Suppose $\omega\ne0$. Choose a binary cycle $U$ of minimal support with $\omega(U)=1$. Choose a second such minimal cycle $U'$ **inside the support of $U+A_0$**, which also has class one. We identify cycles with their supports. Then
$$
                        U\cap U'\cap A_0=\varnothing.               \tag{8}
$$
Thus every face the two discs might both need occurs at least twice in the given filling, since its positive multiplicity is even. This avoids having to sort all possible intersections of the two discs outside the plane.

If the two supports coincide, take the same relation twice. Cut the plane along its essential circuit. The resulting disc has boundary going twice around that circuit. Use both copies of the relation; isolating $T$ uses each other plane face once at most. The same argument applies for identical circuits on distinct supports, using one relation of each kind.

If the supports differ they are both proper, by minimality, and both circuits have length at most four. For two distinct simple essential circuits of these lengths one can fill $T$ using each circuit relation once and each other plane face at most once. We give details since merely prescribing algebraic intersection would not control individual face costs.

Their common graph has at most two components. With three shared vertices, each circuit uses at least two edges among them, so there is at least one shared edge. With four, they have at least two common edges. A component of the overlap is a point or a common path. In a small disc neighbourhood of each such component, the two traversals can be perturbed to be disjoint or have one transverse crossing, according to their four ends. Their mod-two intersection number in the projective plane is one, so just one crossing remains. Cutting along the first circuit now gives a disc in which the other is a simple arc between the two copies of the crossing point. Each of the two resulting discs has one copy of each circuit as its boundary arcs. Use the one containing the centre of $T$. To return to the unperturbed graph, do all perturbations in a thin regular neighbourhood of the graph, leaving smaller closed discs inside every face untouched. Collapse the neighbourhood back to the graph, expanding those inner discs to the original faces. The perturbed boundary arcs trace the old loops up to graph homotopy and choice of starting point. Thus no other face is needed twice. This construction also handles tangencies at vertices of $T$.

By (8), all these fillings weakly decrease each multiplicity, and none uses a face more than twice. This proves part 1 for the plane case. For the **branch** assertion, choose the shorter of the two disc relations in face count and use it twice on its own essential circuit. At most $|P|-1$ plane faces and at most $2\min(|U|,|U'|)$ exterior occurrences suffice. The original filling paid at least $|P|-1+|U|+|U'|$, by (8). Thus both price bounds hold, and the branch count is at most the one in Lemma 4 on the chosen support together with the plane. When both supports are proper this gives at most four. Otherwise the bound is five, and the only remaining obstruction to four is the simple five-cycle case of the lemma. It has $l=3/2$ and $\mu(Y)=-1/2$.

## 4. Level zero for the initial cycle

Suppose $\mu(Z)=0$ in (5). There are at most two exceptional edges, forming a forest. Ordinary edges alone connect the faces of $Z$: any component has binary boundary in the forest, hence zero, and minimality applies. If $Y=Z$, the actual multiplicities agree across all ordinary edges. From the cap they are all one, so assume $Y\ne Z$.

**Lemma 5.** The remainder of $Y$ is a single disc with fresh interior attached on a simple triangular circuit of $Z$.

**Proof.** Use $Z$ as old faces. By (4) the remainder has loss exactly $1/2$, where loss is minus its increment to $\mu$. We explain why a relative binary support touching an old edge always exists until the faces have been exhausted, if at intermediate stages the remaining loss is $1/2$.

If none exists, let $k$ count the components, across fresh edges, of the union of all relative binary supports. None has any old edge incidence, since minimal supports span the relative cycle space. As in the proof of [T, (12)][T], in each component start with a minimal nonempty support and then take minimal supports in the restriction of the relative cycle space to faces not yet taken, each touching an earlier edge. Every step raises the dimension supported so far by one. Except at the $k$ starts, each pays at least two incidences on previously taken edges, charged to the fresh degree excess $b$. Indeed edges had at least two incidences at first use, and a single incidence on old or taken edges cannot be the boundary of the step. Thus with $\beta$ the relative second Betti number this pays at least $2(\beta-k)$. There must be residual faces: the interface with the old faces is cyclic and no relative support touches it. Residual incidences on old edges pay at least three there, and they pay at least three more on each of the $k$ components by the same interface rule. All latter charges are on distinct sets of previously taken fresh edges. Hence the full $r+b$ for the remainder is at least $2\beta+3+k$. The relative Euler calculation gives loss at least $(r+b)/2-\beta>1/2$, a contradiction.

Take a minimal relative support touching an old edge. If it does not finish the construction, its loss is at most zero by (4) applied to the enlarged old set, and at least zero by (6). Thus $r=2$ and both incidences are on one edge by parity. The support is an absolute minimal binary cycle meeting the old complex in that edge and possibly isolated vertices. Its own level is at most two by (5)'s Euler calculation, so equality of the loss forces a sphere meeting in exactly the edge and its two ends. Repeat. The last step has at least three old incidences by the cyclic interface and gives the stated triangular disc by equality in (6).

No such intermediate sphere is possible. If there was one, separate the last sphere at its common edge. Any three-cycle before the last disc addition lies on one side: there is no edge between exclusive vertices of the two sides. Put the disc on the side of its rim. This leaves just a one-edge interface, a contradiction. $\square$

Let $\alpha$ denote the rim in this lemma. Since there were at most two exceptional edges in $Z$, we already have $u\le5$. We show that this case also permits $u\le4$, and that no more than two copies of any face are needed within the individual multiplicities.

Cut $Z$ along its exceptional edges and separate vertex fans. Cap every resulting rim by a disc mapped into the exceptional forest. The result $S$ is a connected closed surface by ordinary adjacency. If there are $u_0$ exceptional edges in $s$ nonempty forest components, $p_0$ total face incidences on them and $r_0$ rims, the change of Euler characteristic satisfies
$$
        \chi(S)-\chi(Z)
        \ge p_0-(u_0+s)-(p_0-u_0)+r_0=r_0-s\ge0.                  \tag{9}
$$
Indeed the $u_0+s$ old ends as distinct vertices are replaced by at least $p_0$ boundary corners, each edge is replaced by one per incidence, and every component has at least one rim. With no exceptional edges this is just the splitting of isolated vertex identifications.

A sphere $S$ immediately gives a one-use replacement within $Z$, which would omit the added disc. This includes all cases of degree excess four, since then $\chi(Z)=2$. Hence $Z$ has at most one exceptional edge and $u\le4$. The possibilities left for $S$ and the seam are as follows.

* With no exceptional edge, $\chi(Z)=0$. Either $Z=S$ is a torus or Klein bottle, or $S$ is a projective plane with one pair of vertices identified in $Z$. In the latter case $\alpha$ must lift to a simple circuit. Otherwise its two edges through the identified point use different preimages. Identifying the two points adds a free generator to the punctured surface group (join them by an interval and contract that interval). The rim word uses this generator just once, so the added disc eliminates it without imposing any relation on the surface group. The cap would remain nontrivial, impossible.
* With one exceptional edge of degree four, $\chi(Z)=1$. Equality must hold in (9) with one rim, and there are no further vertex splits. The surface is a projective plane with a single artificial capping disc. Lift $\alpha$ off the exceptional edge. If it uses both ends, it uses the edge itself because it is triangular; if it uses just one end, any break is at that end. Thus at most one arc across the artificial disc is needed to obtain a simple circuit on $S$, joining distinct rim positions only when needed. Its projection agrees with $\alpha$ up to homotopy in the edge. Contracting that artificial disc on $S$ and contracting the exceptional edge on $Z$ give the same space. Both contractions are homotopy equivalences, also with the cap punctured. This identifies the loop classes.

In these cases the attachment along the simple lifted circuit must kill the cap in the punctured surface. In the identified-points case an extra free generator, when present, cannot change this necessity. Cut the surface along the circuit and fill each resulting boundary circle by a disc. In the component of the cap the resulting closed surface must be a sphere. Indeed collapsing the seam to a point gives the capped cut surfaces with the new disc centres identified up to homotopy: equivalently collapse the capping discs to points and identify those points. This leaves the component's punctured surface group as a free factor. The rim of a puncture is nontrivial for every closed surface of positive Euler genus, by its usual polygon presentation. Here collapsing the seam computes attachment of one disc, not a claim that a one-sided seam has two boundary circles.

The sphere just obtained uses each old face at most once and needs the added disc at most twice. A separating seam needs only one copy on the cap side. In the nonseparating case the lifted circuit is nonzero in binary first homology (a transverse loop crosses it once); this persists in $Z$ by the descriptions above. Hence every added disc face has even multiplicity: its binary coefficient is constant across the disc, and a coefficient of one would bound the seam in $Z$. This pays for two copies, also when a single rim traverses the seam twice. The word surgeries of §2 apply, proving part 1 also in this last case.

Finally, for the simple essential pentagonal attachment in Theorem 1, the sole nonzero binary cycle in the capped image is the plane. Any binary cycle using part of $D$ must use all of it and would make the seam bound in the plane. Thus the plane faces are necessary, and all disc uses are even. Omitting a disc face leaves a map back to the punctured plane by retracting the added disc minus an interior point onto its rim, fixing the rim. This cannot kill the cap. All disc faces are therefore necessary, and cutting the plane along the seam realizes the stated counts. This proves the converse and completes Theorem 1. $\square$

## 5. Uniformity over time and prices

We recall the charge estimates of [T, §2][T]. For all irredundant supports admitted by $\mathcal B_{\lfloor n^{1/200}\rfloor}$ or $\mathcal S_J$, sizes $K>b_n=\lceil n^{2a}\rceil$ have total terminal probability smaller than every inverse power of $n$, for sufficiently small fixed $\delta,a>0$. For smaller sizes the sum of terminal probabilities at prescribed $K$, $d=2-\mu(Y)$ and $w$ is bounded by
$$
 n^{5/2-d-w}\,(C(K+1))^{C(d+w+1)}(c_n/c_*)^K.                     \tag{10}
$$
Here and in applying the long-record estimate we may use the upper endpoint $c_*(1-n^{-a})$. For (10) the actual terminal tilt follows from paying at most $(c_n/\sqrt n)^K$ in either sampling rule. These bounds count possible supports with circuits, not an unbounded number of maps.

Take $2a<\delta$. With $d+w\ge3$, summing (10) costs $O(n^{-1/2+\epsilon})$ by first taking $a$ small enough to sum geometrically in the half-integer losses beyond three. If the terminal parameters stay bounded below $c_*$ the size polynomial at loss three is absorbed by the tilt and the result is $O(n^{-1/2})$. Consequently, outside this one exceptional event, **all** nonbare irredundant witnesses under the indicated allowances have $\mu(X)\ge0$ and $K\le b_n$. They include every such witness at an earlier time.

The three allowances and both prices can only decrease under descent to irredundancy. Apply Theorem 1. Since the actual multiplicities are at most two, the number of repeated images is exactly $A-K$. This proves the first line of (1). Every such witness with at most $J$ repetitions admits the five-edge replacement with both prices no larger. Conversely any irredundant witness under the largest branch allowance has $A-K\le K\le b_n\le J$. This proves the second line, including the bare cases. The failure probability for the first line is at least that for $j=1$ at unlimited price and terminal time, which is asymptotic to $n^{-1/2}P_3(c)$ with $P_3(c)>0$ by [M, Theorem 1][M]. This proves Theorem 2. $\square$

### The random approximation at level zero

For a pentagon support with specified missing circuit $(X,T)$, the plane is recovered by the unique nonzero binary cycle on restoring $T$, and the remaining faces give $D$. Thus there is only one decomposition for each choice of $T$. Its obligatory prices are
$$
                    K=|X|,\qquad A=|X|+|D|.                        \tag{11}
$$
Let $X_n(L,c')$ count the present named pairs with price (11) at most $L$, and use $Z_n(L,c')$ for the number of circuits in $\mathcal B_5\setminus\mathcal B_4$ at the same cut. We claim
$$
          \mathbb E\sup_{L,c',\,\mathrm{price}}
                |Z_n(L,c')-X_n(L,c')|=O(n^{-1/4}).                 \tag{12}
$$

Use [T, §4, (15)][T] at level zero. For clarity, in the coefficients for this application keep **both fixed branch allowances**. The argument there applies verbatim up to this convention: descent preserves the predicates; all their records satisfy the long-record bound; at the temporary size and deficit truncations each retained assembly of level at least zero has every contained record of bounded deficit. The fixed allowances are tested on those records, not replaced by an unlimited allowance. In particular the inversion and the stopped chains for errors are unchanged. We recall why the leading coefficients identify pairs, not presentations.

At one circuit $T$, let $g_T$ be the indicator of the set difference as a function of the available faces. The coefficient on $V$ is the alternating subset sum
$$
                   \sum_{U\subseteq V}(-1)^{|V|-|U|}g_T(U).
$$
If nonzero, $V$ is a union of irredundant records on this same circuit, since unused faces cancel. Some subset supplies an irredundant five-edge record admitting no four-edge replacement there at the given price. Every strict enlargement of this record to $V$ by further records loses at least $1/2$ in $\mu$, by [T, Lemma 3][T] with fixed boundary. Thus if $\mu(V)\ge0$ the first record has nonnegative level. Theorem 1 forces it to be a pentagonal attachment on normalization. This has normalized level $-1/2$, so there is no extra name loss and $\mu(V)=0$ with no enlargement. Conversely such a pair has coefficient one precisely at (11) and above, since no proper subset can fill $T$. Formula (15) of [T] now gives (12) up to the size cutoff $b_n$; larger pentagons are negligible by the long-record estimate. This also proves (12) with a sum of absolute errors over the separate circuits inside the supremum, since the stopped-chain estimate there counts each affected circuit.

## 6. What the Poisson atoms count

We give the balance and summability details. They are essential at level zero, where two different primitive supports need not intersect.

**Lemma 6.** Each pentagon support $X$ has $\mu(X)=0$. Every nonempty face subset has nonnegative level. For any fixed presentation $(P,T,D)$, the equality subsets are precisely $D$ together with the plane faces outside a triangular disc in $P$ containing $T$ and having no seam vertex in its interior. In particular they are themselves pentagon supports, and $X$ contains a unique primitive one.

**Proof.** A triangulated disc on five sides with $i$ interior vertices has $2i+3$ faces. Thus the level of $P$ is one, deleting $T$ gains $1/2$, and adjoining the disc costs $3/2$. Write a subset as $S\cup J$, with $S$ in the punctured plane and $J$ in the added disc. A nonempty $S$ has
$$
                       \mu(S)\ge3/2 .                              \tag{13}
$$
Indeed its simple graph embeds in the projective plane, so for $v$ vertices it has at most $3v-3$ edges; one can lift to the double covering sphere and use the planar bound there. Its nonzero binary boundary has at least three edges. Equality requires the lifted graph to be maximal planar and the boundary to have length three. The lifted faces fill all but two triangular regions of that graph, interchanged by the deck transformation. Thus the missing region downstairs is a triangular disc containing $T$, with interior disjoint from all used vertices. In more detail, a face of the lifted graph cannot be invariant: it would give a fixed point in a closed disc, or a fixed vertex of its triangle. Its three different corners also have different projections since adjacent vertices cannot be paired. No vertex or edge on that boundary is identified with another of the same boundary. Hence the triangle closes to an embedded disc downstairs.

Let $i'$ be the number of interior vertices of $D$ used in $J$. If $J$ is proper, coning the whole rim to an exterior apex and including those five cone faces with $J$ gives a proper set of faces on a simple sphere with $i'+6$ vertices. As in [M, (8)][M],
$$
                 |J|+5\le 2(i'+6)-5,\qquad
                      i'-|J|/2\ge-1 .
$$
With $J=D$ this last difference is $-3/2$. When $S$ is empty a nonempty $J$ alone has strictly positive level by planarity. Otherwise add the two estimates, charging also for rim vertices newly used by $J$. This proves the inequality and forces equality to have $J=D$, equality in (13), and all seam vertices retained. No edge of the seam can then be lost: an edge inside a triangular disc joining two surviving boundary vertices is already a boundary edge, by simplicity. Replacing the missing disc by a single marked face gives the claimed presentation. There is no duplicate face: a second triangular face on that same rim in the plane would make the surface a sphere, and $D$ has no triangle all of whose edges are seam edges.

Conversely the described subsets give equality. All equality subsets contain $D$ in the chosen presentation. Their intersection is therefore nonempty, and has level zero by submodularity of $\mu$: for face sets $I,J$,
$\mu(I\cap J)+\mu(I\cup J)\le\mu(I)+\mu(J)$.
Taking the intersection of all equality subsets gives the unique primitive support. $\square$

### The marks at one primitive

A cap in any presentation contains at most two seam edges. The degree-one edges of the open support are exactly its nonseam sides, so they include at least one edge. Every possible cap contains every such edge. With at least two of them the cap is unique. With one, the different possible triples all contain this same edge and have distinct third vertices. In particular their triangular boundaries are linearly independent over $\mathbb F_2$.

Given a marked pair $(X,T)$, Lemma 6 recovers its primitive $C$ and the missing triangular region in the recovered plane. Replace that region by a single marked face $O$. We have obtained a specific mark of $C$. Conversely, at **any** such mark of $C$ one may insert an arbitrary triangular disc with fresh interior names, marking any one of its faces as the new hole. This preserves the essential cycle and the intersection condition, even if the old mark met two consecutive seam edges. In this way each larger marked pair has exactly one ancestor mark and one replacement. This is a statement about actual named sets and marks, before passage to isomorphism classes.

### Convergence and positivity

Put $\rho=c_*^2=27/256$. At plane face count $2s$, the inverse-automorphism mass of planes with distinguished simple essential five-cycle is $O(\rho^{-s}(s+1)^{-5/2})$. To see this, cut along the one-sided cycle to get a simple triangulation of a ten-gon. All interior edges survive distinctly and visits on the rim are separated. The result is simple because the original graph was simple and the two copies of any rim edge have distinct endpoints. Recover the gluing by opposite positions. Ordering the rim costs at most a constant, and for an upper bound we may count all ordered ten-gons. Coning the ten-gon and deleting a specified ordered cone face bounds this by the triangular disc count at $s+O(1)$ interior vertices, as in [M, §2][M]. Similarly the number of ordered five-sided discs with $i$ interior vertices is $O(\rho^{-i}(i+1)^{-5/2})$. Marking $T$ costs $2s$. Since the total required size is $2s+2i+2$, we have
$$
       \sum_{[(X,T)]}\frac{c_*^{|X|}}{|\operatorname{Aut}_T X|}
                          <\infty,                                 \tag{14}
$$
where the sum is over all pentagon supports with an admissible mark. All uses of automorphism mass here can equivalently be made on injectively named realizations divided by the factorial of the vertex count.

A concrete nonempty example is the six-vertex projective plane with faces
$$
             012,\ 013,\ 025,\ 034,\ 045,\
             124,\ 135,\ 145,\ 234,\ 235 .
$$
Each link is a five-cycle and the Euler characteristic is one. Use the rim $012340$, cone it to vertex 6, and omit $012$. The rim is homologous modulo two to the nonfacial triangle $023$, using faces $012$ and $034$. This triangle is essential: in the complete graph no two vertices off it can lie on opposite sides, and a disc with no interior vertices on that triangular boundary would itself be a face. The other side, a Möbius band if the triangle were contractible, cannot have just the three rim vertices either. Hence the rim is essential. This example is primitive, since the same argument excludes any nonfacial triangle bounding a disc in that plane.

By the orbit formula, (14) majorizes both sums in (2). With $t_d=6(4d+1)!/[d!(3d+3)!]$ as in [M, §2][M], the replacement rule gives exactly
$$
       \sum_{[(X,T)]}\frac{c^{|X|}}{|\operatorname{Aut}_T X|}
            = M(c)\sum_{d\ge0}(2d+1)t_d c^{2d}=M(c)H .               \tag{15}
$$
Indeed for a given primitive with names and a given mark, on $d$ further specified names there are $(2d+1)t_d d!$ choices, with $2d$ new required faces. This proves the mean assertion in (3) by (12), (14) and dominated convergence: a type of bounded size $f$ and with $v=f/2$ vertices has $(n)_v$ possible injections before division by its symmetry order, and presence probability asymptotic to $(c/\sqrt n)^f$ in either clock.

## 7. A forest on the marks

Here is the full process behind (3), with time rescaled to $c'/c_n\in[0,1]$.

1. For each $C\in\mathscr C$, take independently a Poisson number of occurrences of mean $\lambda_C$. Each occurrence receives an independent mark distributed as the maximum of $|C|$ independent uniforms on $[0,1]$. It starts $m(C)$ trees, one at each missing cap $O$, **sharing** that time mark.
2. Grow the trees independently, even those from one occurrence. At each node, independently for each elementary ordered shape with $d\ge1$ interior vertices, take Poisson offspring of that shape with mean $c^{2d}$. Each child has an independent time mark, the maximum of $2d$ uniforms.
3. Each node contributes one circuit at the maximum time along its path including the occurrence mark, at prices
$$
              K=|C|+2\sum_{\rm path}d,\qquad A=K+|D_O|,
$$
where $D_O$ is the attached five-sided disc in the decomposition of the primitive at that particular root. Count all nodes born by the requested time and satisfying the price cut. Roots are included with an empty path sum.

An elementary shape is a triangular disc with ordered outer vertices, with a marked face and no intervening three-cycle enclosing its interior strictly between the outer triangle and the marked face. Its required faces are those other than the mark. The elementary shapes are used exactly as in [M, §5][M]: an arbitrary marked disc decomposes uniquely along the nested chain of intervening triangles, installing the next shell at the current mark. Fix the order of each outer triple deterministically from the names. If $e_d$ counts the shapes, their ordinary generating function is
$$
               \sum_{d\ge1}e_d c^{2d}=1-H^{-1}=E\le37/64 .
$$
For a nonempty proper subset $I$ of the required faces of one elementary shell, with $s(I)$ the number of its vertices off the outer triangle, we have
$$
                         s(I)-|I|/2\ge1/2                           \tag{16}
$$
by [M, (11)][M]; the whole shell has difference zero. Every required face involves an interior vertex, and the new mark also has at least one such vertex.

**Proof of the process assertion.** We prove convergence of the two price-indexed count functions jointly, in time Skorokhod topology with supremum norm over all discrete price cuts, including infinity. By (12) it suffices to use pairs $(X,T)$. Lemma 6 and the elementary decomposition give exactly the paths above on actual occurrences. The interior names are required to be fresh along each path relative to the primitive and the earlier shells on that path, but not a priori across different paths. We explain why this relaxation does not change the limit.

Truncate to pairs of required size at most a fixed integer $b$. For any bounded list of paths identify identical primitive occurrences, retaining all the different marks of each, and then identical genealogical prefixes, so that children listed separately at one parent must be distinct. Call the resulting pattern separated on a realization if primitive occurrences are disjoint on vertices and every shell introduces names fresh off all primitives and other shells. Reveal all primitives first, then all shells with parents before children.

For fixed patterns, the total weight of nonseparated realizations is $O_b(n^{-1/2})$, with the constant also depending on the number of paths. Indeed, a new primitive meeting earlier ones in a nonempty proper face subset loses at least half a power by strict balance. If there is only a vertex collision it loses at least a full power. At the first failure it cannot be wholly old, since the earlier occurrences are disjoint and a selection of level zero must take whole primitives, whereas the new primitive has no proper zero-level subset. At a shell insertion the corresponding losses follow from (16) and the loss of any new name when no face repeats. These estimates sum over the finitely many ways of identifying names at bounded sizes. After the first failure no step has positive exponent, even if all old: we use the weak versions of the balance inequalities, paying at most $c_n/\sqrt n$ per new required face also in uniform order.

It remains to exclude an all-old shell at the first failure. Follow its path from its own mark $O$ of its primitive $C$ to the proposed terminal $U$. The required faces on that path, excluding $C$, use no face of $C$, and are of level zero relative to its vertices. Consider them as a selection from the preceding separated forest, which contains all the faces of this path by assumption. The relative level is bounded below by the sum of the individual selection levels on all other primitives and the differences in (16) on the shells, allowing zeros for full and empty selections. This just counts disjoint sets of fresh vertices, possibly ignoring some vertices inherited from an unselected step. Consequently only whole primitives and whole shells could be selected. But the selection is a subset of a simple planar disc on the path's actual names. Every nonempty sublist of such a disc has strictly positive absolute level by planarity, so no other primitive occurs.

The binary boundary of a whole shell from $O_i$ to $U_i$ is $\partial O_i+\partial U_i$. The boundaries of all root marks and of the terminals in the separated forest are linearly independent. Indeed the root assertion follows from §6 and disjointness, and the latest terminal in a nonempty sum involving terminals contributes two edges at a vertex fresh at its insertion. Such a sum, if itself a single triangular circuit, must be precisely that terminal with no other summands, since the two edges determine the triangle.

Add $\partial O$ to the sum from the selected whole shells. This gives $\partial U$. A nonempty edge subset of a rooted forest has a nonroot vertex of odd incidence, by taking a deepest selected child. Thus after cancellation there is a terminal summand. The preceding argument forces $U$ to be that terminal, and by independence the selected edges give exactly the old path from $O$ to $U$. The required faces of the path together with its terminal recover the marked disc, and hence its entire elementary decomposition. This contradicts distinctness of the proposed new child. This exclusion is why it is necessary to handle the different roots of one occurrence together.

For ordered choices of distinct primitive occurrences the limiting factors are the $\lambda_C$ in (2), by injection counting. The marks of a chosen occurrence are all taken, not sampled again. A separated shell of size $d$ has $(n-O(1))_d$ choices, since an automorphism fixing its outer vertices pointwise is trivial by propagation across faces. The limiting factor for this child is therefore $c^{2d}$. All these factors multiply: the probability for the bounded list of distinct faces is asymptotic to $(c/\sqrt n)^{\#\mathrm{faces}}$ in either clock. Conditional on presence their times are asymptotically independent uniforms, in uniform order by sampling boundedly many distinct ranks among the available ones. The calculation thus holds also with fixed interval tests on the individual time marks.

These factorial pattern expectations give convergence at the truncation. To see this directly, partition the marks into finitely many bins. Any mixed power of the path counts with prescribed shape and bin data expands by the prefix identifications just used; there are finitely many patterns at fixed order. For a primitive considered up to symmetry take all choices of its marks required by the list, with equality or distinction as specified, which is invariant under its automorphisms. The calculation gives the mixed moments of the proposed finite-depth forest. Its total number of nodes has exponential moments of all orders by finite-depth iteration of Poisson generating functions, so the moments determine the joint law. One may retain the whole binned forest: the expectation of the number of occurrences of any specified prefix-closed pattern times any power of total population converges by the same calculation. The pattern count is polynomially bounded in population; the limiting weighted moments again determine the measure. At population equal to pattern size, occurrence tests identify the whole forest up to fixed symmetry factors. Here count the occurrence itself as a vertex in addition to its root marks. To remove binning first bound population using its first moment. With arbitrarily high probability distinct generating time marks are then separated by fine enough bins in the limit, while shared marks and ties caused by path maxima are preserved exactly. Aligning the ordered marks by an increasing time change gives the claimed convergence.

Finally (14) bounds the expected number of present pairs of size above $b$ by a tail tending to zero uniformly in $n$. The corresponding limiting tail also tends to zero by (15) and the elementary generating function. This proves process convergence without truncation. Each root has total population with generating function $G$, independently conditional on the occurrence list. Multiplying the generating functions for the Poisson occurrences gives (3). Every primitive supplies a root, and the pair counts are nondecreasing in time and price cut. By (12) the probability that the actual counts differ anywhere from the pair counts tends to zero, proving also the all-time assertion. $\square$

## References

* [B] [Filling discs with a sparse set of branch edges][B], §2.
* [M] [One reusable face and the Borel cluster][M], §§2, 4–6.
* [N] [Which triangular circuits need a repeated face?][N], Lemma 2.
* [R] [A rank charge for repeated faces of a filling disc][R], §3.
* [T] [A third Brownian family and all the mean coefficients][T], §§2–4.

[B]: branch-edges.md
[M]: one-reusable-face-and-the-borel-cluster.md
[N]: first-repeated-face-law.md
[R]: logarithmic-reuse.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
