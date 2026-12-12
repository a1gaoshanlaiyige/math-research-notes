# The cost of using a face twice in a random filling

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 在随机二维复形中，一张填盘可以多次使用同一条边，甚至多次使用同一个面。这里给出一个同时限制这张盘的面积和重用面次数的不等式。只禁重面、不禁重边，得到的临界点及典型最小面积与禁重边时相同。临界点下方，如果一个典型三角圈还能收缩，就必须有至少三次多余的面使用，且足够大的盘需要更多次。证明中要防止把一张大盘局部改写成很小的盘，导致面积与重用次数的比例失控。解决方法是在一批小胞外保留尚未揭示的顶点名，检验外面的复形是否真能接住这些名字。这不是普通单连通性的反向阈值定理。

## 1. Statements

Let $Y=Y_2(n,p)$ have all edges on $[n]$ and independent triangular faces of probability $p$. Use
$$
 \Gamma=256/27,\quad \rho=1/\Gamma,\quad c_*=\sqrt\rho,\quad
 B=(295/729)c_*,\qquad L=\log n,\qquad
 p=c_*n^{-1/2}\exp\{x/(2\sqrt n)\}
$$
for fixed real $x$. A disc at a three-cycle $T$ is a finite simplicial triangulation of a closed disc with three boundary vertices labelled by $T$. Internal names in $[n]$ may repeat, including the use of boundary names. Every face must map onto a face present in $Y$. In particular, no face may collapse. For a disc $D$ put
$$
 k=k(D)=\#\{\text{internal vertices in the source}\},\qquad
 m=m(D)=2k+1-\#\{\text{distinct image faces}\}.
$$
The two numbers are the size and the number of **extra uses**. Edge repetitions are free throughout. A disc with $m=0$ is called face-injective. The size-zero disc is allowed.

**Theorem 1.** For a fixed three-cycle $T$ and fixed $\epsilon>0$, with probability tending to one, **every** disc at $T$ satisfies
$$
             \boxed{\displaystyle
             \frac m2+(x-B+\epsilon)\frac{k}{\sqrt n L}
                       \ \ge\ \frac54-\epsilon.}                    \tag{1}
$$
If $x<B$ and $0\le\tau<2(B-x)$, the fraction of three-cycles admitting any disc with $m\le\tau k/(\sqrt n L)$ is
$$
                           (32/27+o_{\mathbb P}(1))p.               \tag{2}
$$

Taking $\epsilon<\min(1/4,B-x)$ in (1), when $x<B$ a prescribed three-cycle needs at least three extra uses, if it can be filled at all. The statement applies in particular to ordinary least-area van Kampen fillings of a simple triangular boundary: such a diagram can be taken to be a triangulated disc as here, by the digon removal and free reduction in [S, §6][S]. It does **not** assert the absence of unrestricted fillings below $B$.

**Corollary 2.** In the process giving independent uniform birth times to all triples, at the first time that every three-cycle admits a face-injective disc,
$\sqrt n\log(\Gamma np^2)=B+o_{\mathbb P}(1)$. If $x>B$, the minimum size of a face-injective disc at a fixed $T$, taken as infinite if none exists, is
$$
                    \left(\frac{5}{4(x-B)}+o_{\mathbb P}(1)\right)
                            \sqrt n L .
$$
Indeed the lower estimates follow from (1)–(2). For the upper estimates use [E, Theorem 1][E]: an edge-injective disc is face-injective. Sandwich the hitting time using monotonicity.

We prove Theorem 1 below. The new points are that the possible sizes now extend to order $n^{5/2}$ before the elementary tail bound takes over, and that the relevant budget for $m$ need not be preserved by size reduction.

## 2. Scores on the starting shape

For a chosen order of the three boundary labels, the number of shapes of size $k$ up to isomorphism fixing those positions is
$$
 a_k=\frac{6(4k+1)!}{k!(3k+3)!},\qquad b_k=\rho^k a_k\asymp (k+1)^{-5/2},
 \qquad \mathcal A(z)=\sum_{k\ge0}a_kz^k,\qquad
 \mathcal A(\rho)=32/27.                                          \tag{3}
$$
This is Tutte's formula in [Luria–Peled, Theorem 2.1][LP], forgetting internal labels; see also [E, (2)][E]. In estimates of fractions of diagrams, take a uniform such shape and independent uniform internal names with no restrictions imposed. We condition on occurrence in $Y$ only when explicitly stated.

Cap a positive-size shape by the outside face. Each three-cycle other than the cap cuts off a **cell** on its side away from the cap, of size equal to the number of vertices in that side's interior. These are source notions, not label tests. Cell interiors are disjoint or nested; the number of cells is $O(k)$ by planar degeneracy. Each vertex is interior to at most $J$ cells of sizes $1,\ldots,J$, and is on the boundaries of at most $O_J(d)$ such cells if its degree is $d$, since on either side of an edge the cells there are nested.

Choose real label costs linearly independent over the rationals, and order discs first by size and then by total cost of their internal names. For a cell $U$ of size $j$ let $u(U)$ be the probability that $j$ independent uniform names have strictly smaller total cost than its interior. We will use two estimates from [E, Lemmas 2–3][E]:

* For every $\delta>0$, all sufficiently large **fixed** $J$ give, except for a fraction $e^{-\Omega(k)}$ of diagrams,
$$
  \sum_{1\le |U|\le J}\left(\sum_{0\le i<|U|} b_i+b_{|U|}u(U)\right)
                      \ge(B/c_*-\delta)k .                          \tag{4}
$$
* For any fixed $\delta>0$ there is a finite $D_\delta$ such that, except for a fraction $e^{-\Omega(k)}$ of shapes, the total degree of vertices of degree above $D_\delta$ is at most $\delta k$.

Both estimates are for the unrestricted distribution just described; neither requires any bound on $k/n$.

**Lemma 3 (large cells).** Given $\eta>0$, for all sufficiently large fixed $J$, the number of cells of size $>J$ is at most $\eta k/J$ except for a fraction $e^{-\Omega(k)}$ of shapes.

**Proof.** Give every such cell weight $e^s$, $s>0$, excluding the outside boundary itself at each recursion root. Let $F$ be the resulting generating series. Write $A_J(z)=\sum_{j=0}^J a_j z^j$. Expanding the weights as $1+(e^s-1)$ and contracting the outermost marked cells gives
$$
 F=1+P(\mathcal A(zP^2)-1),\qquad P=1+(e^s-1)(F-A_J).               \tag{5}
$$
The coefficient of an insertion of size at most $J$ is unweighted. A contracted positive-size disc of size $l$ has $2l+1$ face slots. The constant term is separate, since contracting a proper cell cannot leave just the outside face. This is also the contraction rule of [E, (4)][E].

Set $u=\eta/(2J)$, $r=\rho e^{-us}$. Choose $J$ so large that $\mathcal A(\rho)-A_J(\rho)<u/8$, possible by (3). At $r$, if $F$ is bounded by $M=\mathcal A(\rho)+u/8$, then the corresponding $P$ is at most $1+us/3$ for all sufficiently small fixed $s$. Thus $rP^2\le\rho$ and the right hand side of (5) is at most $M$. Iterate from $F=\mathcal A$ to see that this bound holds for the full series: iteration adds one allowed level of marked nesting, with all terms nonnegative. Hence the exceptional fraction is at most
$M r^{-k}e^{-2usk}/a_k=O(k^{5/2}e^{-usk})$. $\square$


## 3. Local moves and the very large tail

Write $F(D)$ for the set of unordered image faces. Call a shape-name pair *valid* if no face collapses; call it *present* if additionally $F(D)\subseteq Y$. For a present pair, allow the following move at a cell of size $1\le j\le J$.

Replace it by an embedded disc present on the same three labels, of size $i<j$ or of size $i=j$ with strictly smaller cost. Require its faces to be disjoint from $F(D)$. Its internal names may already occur anywhere else in the diagram. This includes the bare triangle as an option when available.

Use fresh abstract vertices for the replacement. This preserves the simplicial disc: the only possible old-to-old edges are the three retained sides, and the bare triangle cannot already be an exterior source face. Indeed that would leave only that face on the side containing the cap, hence the cycle would be the excluded cap itself. The number of extra uses cannot increase: at most $2j+1$ distinct faces are lost and exactly $2i+1$ new ones are gained. The pair (size, cost) decreases strictly, so the process terminates at a **normal** diagram, one permitting no such move.

Fix a constant $C>0$ and put
$$
                    M(k)=C\big(1+k/(\sqrt n L)\big).
$$
Among pairs with $m\le M(k)$, the expected count of present pairs of size $k$ at a fixed $T$ is at most
$$
  a_k n^k p^{2k+1-M(k)}
   =p b_k e^{xk/\sqrt n}p^{-M(k)}
   \le p b_k\exp\big(O_{C,x}(L+k/\sqrt n)\big).                      \tag{6}
$$
For a restriction imposed on shapes and names multiply by its probability in the unrestricted distribution of §2. More generally, one may include tests on the remaining faces of $Y$ by weighting the corresponding valid pairs with their conditional probabilities given presence.

**Lemma 4.** With $C_0$ sufficiently large depending on $C,x$, the expected count with $m\le M(k)$ and $k>C_0 n^{5/2}$ is smaller than every negative power of $n$.

**Proof.** Necessarily $k=O(n^3)$ by the total number of available triples. Discard the exceptional degree mass in §2 with threshold $1/10$. There is then a family of at least $c_1 k$ source faces with disjoint vertex sets avoiding the three prescribed positions: first remove faces touching high-degree vertices or those positions, and greedily choose from the remaining bounded-degree family. The unordered triples of names on these faces are independent. On a valid pair in our range, deleting at most $M(k)$ of them gives distinct noncollapsed triples. The deletion sets cost at most $\exp(O_C(L+k/\sqrt n))$. For any one deletion set, the probability is at most $\exp(-c_2 k^2/n^3)$ by sampling without collisions from $\binom n3$ choices, or zero if there are too many faces. Taking $C_0$ large in (6) proves the claim by summation; the discarded fraction $e^{-\Omega(k)}$ is harmless there as well. $\square$

## 4. The cost of being normal

**Lemma 5.** Fix $\xi,\alpha,C_0>0$. Take $J$ sufficiently large and fixed. For $\alpha\sqrt n\le k\le C_0 n^{5/2}$ and any real $M'\ge0$, the expected number of present normal diagrams at $T$ with size $k$ and $m\le M'$ is at most
$$
             p b_k e^{xk/\sqrt n} p^{-M'}
           \left(e^{-(B-\xi)k/\sqrt n}+e^{-c k}\right)               \tag{7}
$$
for some $c>0$ and all sufficiently large $n$.

**Proof.** We justify the replacement test even when the same edge of $Y$ may occur many times. Make a list of triples of source positions: all source faces and all boundaries of cells of sizes $1,\ldots,J$, called tested cells. These triples are distinct before assigning names. There are $O(k)$ entries and a vertex of degree $d$ occurs $O_J(d)$ times. Each entry contributes its three singleton positions and its three pairs as well.

After naming the positions, let the load of a singleton, pair or triple of names be its multiplicity in these respective lists, counting unordered multisets. Fix any small $\delta>0$. A singleton with load at least $\delta n^2$ or a pair with load at least $\delta n$ is heavy. For any fixed $\beta>0$, except for a fraction $e^{-\Omega(k)}$ of the unrestricted choices, at most $\beta k$ entries of the triple list contain a heavy singleton or pair or have a repeated triple of names (multiplicity at least two).

To see this, temporarily remove triples meeting vertices of degree above a sufficiently large constant $D$ or the three prescribed positions. By §2 this removes at most an arbitrarily small fixed multiple of $k$, outside an exponential exception. In the trimmed list a singleton occurrence sees expected load $O_{J,D}(1+k/n)$ on its name; a pair sees expected load $O_{J,D}(1+k/n^2)$. Indeed only boundedly many other occurrences meet the positions in question. Markov gives $o(k)$ expected occurrences above half the respective heavy thresholds. For triples the expected number of entries with duplications is $O_{J,D}(k(1/n+k/n^3))=o(k)$, since two overlapping but different position triples coincide in names with probability $O(1/n)$.

For each of the three lists use the statistic $\sum_a(\operatorname{load}(a)-b)_+$, with $b$ equal to half the heavy threshold for singletons and pairs, and to $1$ for triples. Its expectation is $o(k)$; changing one name in the trimmed list changes it by at most a constant. The bounded differences inequality gives an exponential tail above any fixed positive multiple of $k$. Restoring one deleted triple adds at most three to each statistic, and twice the statistic bounds the number of occurrences at or above the relevant full threshold. This proves the assertion.

Outside these exceptions and the one in (4), use only tested cells with none of the stated faults. At each one the bare triangle is not in $F(D)$. On prescribing an embedded alternative of size $1\le i\le j$, the fraction of independent choices of its internal names that is lost by requiring distinct names and avoiding $F(D)$ is at most
$$
                          O_J(1/n+\delta+k/n^3).
$$
Every face uses at least one new position. If two old corners are used, their pair has load below $\delta n$; if one, its load is below $\delta n^2$; otherwise use the size of $F(D)$. This is an absolute error before any cost test. Using $a_i n^i p^{2i+1}=p b_i(1+O_{J,x}(n^{-1/2}))$, (4) thus gives a sum of probabilities of allowed moves at least $(B-\xi/2)k/\sqrt n$. Take first the error of (4) small enough and $J$ large, then $\beta$ and finally $\delta$ sufficiently small. All probabilities are conditional on the original pair being present.

For clarity, the joint probability calculation of [E, Lemma 4][E] applies as follows. If two candidate replacements have $s>0$ common faces on $v$ vertices, then $v-s/2\ge5/2$. Indeed the common subcomplex generated by these faces is planar with at least three one-sided edges in each component by the nonzero mod-two boundary; use the planar edge bound. Equality when all three vertices of a replacement boundary are in that subcomplex forces the entire disc: each such vertex is incident to at least two one-sided edges by its link, and the resulting three edges determine the filling uniquely over $\mathbb F_2$. If the two tested boundaries share $q$ names, at most $q$ of the $v$ vertices are prescribed on both sides. For fixed sizes $i,i'$ and intersection pattern there are at most $O_J(n^{i+i'-v+q})$ choices, each of joint probability $p^{2i+2i'+2-s}$. Per boundary pair we get $O_{J,x}(n^{-1-(5/2-q)})$ for $q=0,1,2$, and $O_{J,x}(n^{-1})$ for distinct alternatives when $q=3$. In the last case, equality in the planar bound with all three prescribed vertices would give identical embedded alternatives. Count each just once; distinct retained cells have different boundary triples.

The numbers of ordered boundary pairs for $q=0,1,2,3$ are bounded respectively by
$$
                    O(k^2),\quad O(k\delta n^2),\quad
                    O(k\delta n),\quad O(k).
$$
Thus the dependent joint sum is $O_{J,x,C_0}(k/n)+O_{J,x}(\delta k/\sqrt n)$. On shrinking $\delta$ if necessary, Janson's inequality on untested faces [Zhao, Theorem 8.1.2][Janson] (the bound $\exp(-\mu+\Delta/2)$ with ordered pairs in $\Delta$) gives the first exponential in (7). Applying (6) with the actual budget $M'$ and adding the exceptional fraction proves the lemma. $\square$

## 5. Small cells that can change

To use (7), one needs a lower bound for the normal size **in terms of the original size**. A later move can use faces of the original diagram that have since disappeared. We accordingly call a tested cell *exposed* if it admits an embedded alternative of size at most $J$ in $Y$ sharing no image face with that cell's original filling. There is **no** cost test here, and the alternative may freely use faces of the rest of the original diagram.

**Lemma 6.** Fix $C,C_0,\alpha,\zeta>0$ and $J\ge1$. With probability tending to one, simultaneously for all three-cycles, every present diagram with
$$
       \alpha\sqrt n\le k\le C_0 n^{5/2},\qquad m\le M(k)
$$
has at most $\zeta k$ exposed cells.

**Proof.** We first impose a single global, decreasing event $\mathcal G$ on $Y$. For every nonempty subcomplex $W$ generated by a subset of the faces of a simplicial disc of size at most $J$, call the vertices on one-sided edges of $W$ its boundary positions. If there are $b$ such positions, require that at most $n^{b-1/4}$ injective assignments to them extend to an embedding of $W$ in $Y$.

There are only finitely many tests. If $i$ denotes the number of remaining vertices of $W$, then $f(W)\ge2i+1$. Indeed split disconnected vertex fans. All components have boundary, since a nonempty closed component would give a mod-two cycle in a disc. Each boundary circle has at least three edges since edges were not split. A connected piece with $i'$ internal vertices and boundary length $l$ has $2i'+l-2\chi\ge 2i'+1$ faces. Each of the $i$ vertices gives an internal vertex since its nonempty link has no ends. Thus the expected number of full embeddings is at most $n^{b+i}p^{f(W)}=O_J(n^{b-1/2})$, and $\Pr(\mathcal G)\to1$ by Markov. This event is inherited by every subcomplex.

For each valid diagram $D$, the conditional law of $Y$ given its presence is that of
$$
                          Y^*=Y'\cup F(D),                           \tag{8}
$$
with $Y'$ an independent copy of the ambient complex. We bound the fraction of unrestricted shapes and names, weighted by the probability over $Y'$, for which $D$ is valid, $\mathcal G$ holds on $Y^*$, and there are more than $\zeta k$ exposed cells there.

**Bounded neighbourhoods.** Around the three corners of a tested cell take the ball of radius $R=2J+5$ in the graph of the capped sphere. Refer to this set of positions as the neighbourhood of the cell. Except for a fraction $e^{-\Omega(k)}$ of shapes, all but $\zeta k/4$ of the tested cells have neighbourhoods of bounded size, with bounded degrees there, avoiding the three prescribed positions. Moreover each of these neighbourhoods meets only boundedly many others of this family.

Here are details of the uniformity. Choose successively degree bounds $D_0,\ldots,D_R$ at distances $0,\ldots,R$. Cells first failing at distance zero number at most a constant depending on $J$ times the degree mass above $D_0$. At distance $j>0$, trace a shortest path backwards from the first failure. From its final vertex there are at most its degree times a constant depending on the preceding bounds and $R,J$ choices of path and starting cell, using the corner incidence bound of §2. Apply the second estimate of §2 with a suitably small mass threshold at each step. The analogous backwards count for a specified vertex in any retained neighbourhood is bounded by a constant, proving both the intersection assertion and the negligible cost of excluding prescribed positions. Finally, except for a fraction $e^{-\Omega(k)}$ of namings, at most another $\zeta k/4$ of these neighbourhoods have repeated names **within** them. This follows by bounded differences, since the per-neighbourhood failure probability is $O(1/n)$ and each position affects only boundedly many tests.

**Reserving names.** If the event under consideration occurs outside these exceptions, select a family of at least $c_1 k$ exposed cells with disjoint good neighbourhoods, for some constant $c_1>0$. Choose a witnessing alternative at each. For every face of it that belongs to $F(D)$, select one preimage face of $D$; none can belong to the cell being replaced. The other faces must belong to $Y'$. Draw arrows from the cell to all *other* chosen neighbourhoods met by the selected preimage faces for its alternative. The outdegree is bounded by $3(2J+1)$, so there is a subfamily of at least $c_2 k$ cells with no arrows between them. Indeed the underlying graph and every induced subgraph have bounded average degree. We retain just this subfamily.

For each retained cell there is a radius $r\in\{0,\ldots,2J+1\}$ such that no selected preimage for that cell straddles the ball of radius $r$. Each triangular face forbids at most one radius, as the distances at its vertices differ by at most one. Reserve the positions in this ball. A chosen preimage lying inside makes the corresponding alternative face *local*. All other selected preimages avoid **all** reserved positions by the choice of radii and absence of arrows.

Not all faces of a witnessing alternative can be local. If they were, their selected preimages would, over $\mathbb F_2$, fill the same source boundary as the original cell: its three corners and all local preimages lie in a neighbourhood with injective naming. The two chains would be disjoint and nonempty, contradicting the vanishing of the second homology of a disc. Thus the nonlocal faces generate a nonempty $W$ of the kind tested in $\mathcal G$. Every one-sided edge of $W$ is either on the alternative boundary or adjacent to a local face, so **all** its boundary positions have names coming from the reserved ball of this cell. They can be associated with distinct positions there by embeddedness of the alternative.

**Conditional count.** Fix the shape, guess the retained cells and radii, and for each guess the abstract $W$ and an injection of its boundary positions into the corresponding reserved ball. The number of these specifications is at most $\exp(O(k))$, since there are $O(k)$ tested cells and only bounded choices per retained cell. We do **not** guess the preimages in the rest of the diagram.

Reveal $Y'$ and all names outside the reserved balls. Put
$$
 Z=Y'\cup\{\text{noncollapsed image faces of }D
                  \text{ with all three source positions revealed}\}.
$$
In the event being counted, $Z$ has $\mathcal G$, as it is a subcomplex of $Y^*$, and every guessed $W$ embeds in $Z$ on the indicated boundary names. If $Z$ fails $\mathcal G$ the specification is impossible. Otherwise for each cell at most $n^{b-1/4}$ of the $n^b$ assignments to its indicated hidden positions work. The positions are independently named, disjoint across cells, and none is prescribed. We have imposed no conditioning on validity or injectivity when taking this upper bound. We obtain, after summing the specifications,
$$
                  \exp(O(k))\, n^{-c_2 k/4}=e^{-\Omega(k\log n)}.
$$
Together with the exceptions this costs at most $e^{-c k}$ in the unrestricted experiment with (8).

Multiply by (6) and sum over the polynomially many sizes and boundary triples. This tends to zero even at the lower end of the size range. The probability of failure of the single event $\mathcal G$ was charged only once, not once per diagram. This proves the lemma. $\square$

## 6. Size is retained under arbitrary sequences of moves

**Lemma 7.** Fix $C,C_0,\alpha>0$ and $0<\eta<1$. For all sufficiently large fixed $J$, with probability tending to one every present diagram in the range of Lemma 6 retains at least $(1-\eta)k$ of its original internal vertices under any sequence of the moves of §3.

**Proof.** By Lemma 3 and (6), simultaneously for the diagrams in question there are at most $\eta k/(2J)$ original cells of size above $J$. Apply Lemma 6 with $\zeta=\eta/(2J^2)$.

We give the deterministic accounting. Use the original embedding of the disc, inserting each new triangulation inside the region it replaces. At every time the regions already replaced are contained in patches with mutually disjoint interiors bounded by original three-cycles, each patch having only new positions in its interior. A later three-cycle involving a new vertex is contained entirely in one patch: both edges incident to that vertex are in the patch, and if the opposite edge joins two boundary corners, it is their unique side there. Its side away from the cap is in that same patch. In particular it cannot remove an original position. A cycle wholly on surviving original vertices consists of original edges, since no operation introduces a new edge between old positions. Such a cycle is an original cycle, containing the current versions of any original patches on its inner side. The nesting property shows that a move on it simply supersedes the patches there. These observations prove the invariant by induction, starting with no patches.

Each original cycle can remove original internal vertices at most once; it then removes at most $J$, regardless of its initial size. Thus cycles of initial size above $J$ remove at most $\eta k/2$ original vertices. Each original cycle of positive size at most $J$ that removes an original vertex contains, possibly as itself, an initially exposed cell: consider the first move in its region, including moves on the cycle itself. Until that move the triangulation there is the original one, and its replacement has faces disjoint from those of the cell it changes. A previous move strictly enclosing that whole region would already have erased its interior original vertices. Each initially exposed cell is contained in at most $J$ such original positive-size cells counting itself, by strict nesting and size. This charges at most $J^2\zeta k=\eta k/2$ more original vertices. $\square$

## 7. Paying for extra uses

**Proof of (1).** We may assume $0<\epsilon<1/4$. For size $k\le\sqrt n$, failure requires $m\le2$ for large $n$. Among valid assignments the event $m>0$, measured as a fraction of all assignments, has probability
$$
                   O(k/n+k^2/n^2)=O(k/n).
$$
Indeed there are $O(k)$ source face pairs sharing two positions; pairs sharing at most one require at least two additional coincidences for their noncollapsed images to be the same. The prescribed positions have distinct names so do not increase these bounds. Thus the expected number in this range at the specified $T$ is at most
$$
                  O_x\left(p\sum_{k\le\sqrt n} b_k(1+k)\right)=O_x(p)
$$
after paying at most $p^{-2}=O(n)$ for repetitions.

For $k\ge\sqrt n$, a violation requires $m\le M(k)$ for a sufficiently large fixed $C$. Use Lemma 4 to discard sizes above $C_0 n^{5/2}$. Choose $\eta$ small enough that for $1-\eta\le a\le1$,
$$
                  a(x-B+\epsilon/2)\le x-B+\epsilon,
                 \qquad a\ge1/2 .
$$
Take $J$ sufficiently large for Lemmas 5 and 7, with $\xi<\epsilon/4$. Except on an event of probability tending to zero, a violating disc therefore produces a present normal diagram of size $k'\ge\sqrt n/2$ with
$$
                m'/2+(x-B+\epsilon/2)k'/(\sqrt n L)<5/4-\epsilon/2 .
$$
In (7) skip sizes where this is impossible, and otherwise take the rightmost allowed real budget for $m'$. Since $-\log p=L/2+O_x(1)$, its factor $p^{-M'}$ is bounded by
$$
        \exp\left((5/4-\epsilon/2)L+(B-x-\epsilon/2)k'/\sqrt n
                        +O_{C,x}(1+k'/(\sqrt n L))\right).
$$
The resulting exponent linear in $k'/\sqrt n$ after (7) is negative for large $n$. Consequently the expected number is bounded by
$$
         O\left(n^{5/4-\epsilon/2}p
                     \sum_{k'\ge\sqrt n/2} b_{k'}\right)
                           =O(n^{-\epsilon/2}).
$$
This proves (1).

**Proof of (2).** Choose $\eta<1/2$ so small that $\tau'=\tau/(1-\eta)<2(B-x)$. For original sizes $k\ge\sqrt n$ the same reduction, now simultaneously for all boundaries, gives normal diagrams of size $k'\ge\sqrt n/2$ with $m'\le\tau' k'/(\sqrt n L)$, apart from an event of probability tending to zero. Here Lemma 4 permits the union bound over all boundaries. Choose $\xi<B-x-\tau'/2$ positive. By (7) the expected fraction of boundaries of these normal candidates is $O(n^{-5/4})=o(p)$, whence the same negligibility in probability for the original large-size contribution.

For $k<\sqrt n$ the budget forces $m=0$. The expected fraction from $j_0<k<\sqrt n$ is at most $O_x(p\sum_{k>j_0}b_k)$. At sizes at most a fixed $j_0$, embedded discs alone give a fraction
$$
                 p\left(\sum_{k=0}^{j_0} b_k+o_{\mathbb P}(1)\right)
$$
by [E, §4][E]. Nonembedded assignments in this fixed range with $m=0$ add at most $O_{j_0,x}(p/n)$ in expectation since they require a repeated name. Now apply Markov and let $j_0\to\infty$, using (3). This proves (2) and concludes the proof. $\square$

[E]: edge-injective-disc-threshold.md
[S]: simple-connectivity-threshold.md
[LP]: https://arxiv.org/pdf/1806.03351#page=3
[Janson]: https://yufeizhao.com/pm/8.pdf#page=2
