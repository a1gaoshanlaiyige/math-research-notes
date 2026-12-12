# A polynomial window for simple connectivity, and a singular correction from pinched discs

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 在临界点附近，把“高、低一个任意固定比例”缩到“高、低某个固定的负幂”。这个幂没有优化，所得是窗口的上界，不是窗口真宽度。证明先在任意曲面上剥三角形。临界权下，不降低拓扑复杂度的两种剥法总权至多为一。因此每多一个把手、交叉帽或分叉，只需在球面的指数底数之外付多项式代价。这个估计还说明：从下方趋近阈值时，能缩但不围嵌入盘的三角圈有一个发散的修正项，主因是把盘内相距很远的两点压成一点。最后单独给出嵌入盘问题的单侧阻碍，不把它当作单连通性的阻碍。

## 1. Results

Use the notation of [Simple connectivity in the Linial–Meshulam model][S]. In particular $Y=Y_2(n,p)$ has complete graph and independent triangles, $C$ counts unoriented triangular circuits null-homotopic in $Y$, and $D$ counts those bounding an embedded triangulated disc. Write
$$
 \Gamma=256/27,\quad \lambda=\sqrt\Gamma,\quad c_*=\lambda^{-1},
 \quad c=p\sqrt n,\quad h=1-\Gamma c^2.
$$
A pinched disc in the family $\mathcal P$ of [S, §1] is obtained by identifying two vertices in a triangulated disc with triangular boundary, keeping all three boundary vertices distinct, all its triangles distinct and nondegenerate, and losing at most one edge. Its boundary circuit is marked. We count marked images up to isomorphism, not ways to present them.

**Theorem 1.** There is an absolute $a>0$ such that, with probability tending to one,

* if $h\ge n^{-a}$ then $Y$ is not simply connected;
* if $h\le -n^{-a}$ then every triangular circuit bounds an embedded triangulated disc, in particular $Y$ is simply connected.

Moreover, if $h\to0$ with $h\ge n^{-a}$ then in probability
$$
 \frac{D}{n^{5/2}},\ \frac{C}{n^{5/2}}\ \longrightarrow\ \frac{\sqrt3}{27},
 \qquad
 \frac{\sqrt h}{n^{3/2}}(C-D)\ \longrightarrow\ \frac{\sqrt2}{72}.        \tag{1}
$$
These estimates do not decide simple connectivity at $h=0$. The first limit for $D$ alone does hold there. We refer to [Luria–Peled][LP], Theorems 1.1 and 1.2 and Conjecture 1.3, for the fixed-factor formulation. The polynomial window uses a counting estimate uniform in the Euler genus. We give that estimate first, then check explicitly where [S] is used with varying parameters.

## 2. Peeling on arbitrary surfaces

A type II triangulation here is a finite triangulation as a map on a compact connected surface, with distinct vertices on each triangle, no loop edges, and with parallel edges allowed. We allow nonorientable surfaces. Holes are boundary components, disjoint simple cycles of lengths at least two, including digons. Mark one directed boundary side per hole and number the holes $1,\ldots,k$, where $k\ge1$. Equivalence is by homeomorphisms respecting these data. For peeling we also allow the empty disc of perimeter two, with one edge traversed twice. Let $g=2-\chi_{\rm capped}$ be the Euler genus and set
$$
                   d=g+k-1,\qquad x=2/27 .
$$
Give a triangulation with $n_0$ interior vertices and perimeters $p_1,\ldots,p_k$ weight
$$
                   \frac{x^{n_0}9^{-\sum_i p_i}}{(k-1)!}.                 \tag{2}
$$
Let $U_d(F)$ be the maximum over fixed $g,k$ and perimeter lists with this $d$ of the sum of (2) for at most $F$ triangles. In the disc case our root fixes the orientation by the convention that the interior lies to its left. Thus the planar partition function for perimeter $p$ with only the factor $x^{n_0}$, from [Angel–Schramm, Proposition 2.4][AS], is
$$
       Z_{p-2}=\frac{(2p-4)!}{(p-2)!\,p!}\left(\frac94\right)^{p-1}.
$$
In particular $Z_0=9/8$ and
$$
 \sum_{p\ge2}9^{1-p}Z_{p-2}
   =\frac14\sum_{m\ge0}\frac{\operatorname{Cat}_m}{4^m(m+2)}
   =\frac16.                                                             \tag{3}
$$
For the last evaluation integrate $z\sum_m\operatorname{Cat}_m(z/4)^m=2(1-\sqrt{1-z})$ from 0 to 1. In particular $U_0(F)$ is bounded.

**Lemma 2.** For an absolute constant $A$ and all $d\ge1$,
$$
                       U_d(F)\le (F+2)^{A(2d-1)}.                        \tag{4}
$$

**Proof.** Remove the triangle on the first root side $ab$. Write $p=p_1$. Keep the two exposed sides in order, splitting the fan at the third corner if it is already on the boundary. An exposed side already on the boundary cuts off an empty digon on that side: its old and new copies stand for the two traversals of the same edge. This convention includes peeling the one-triangle disc. In topological terms, open the remaining sectors at the third corner, making an interval for each fan; where one sector along a boundary side is empty, keep that side alone as the trivial disc. The other boundary components not involved in the move keep their numbers and roots (renumber increasingly after any split, after the distinguished hole).

If the third corner is interior, the new first perimeter is $p+1$, and the interior count drops by one. Mark the exposed side starting at $a$ directed towards the third corner. Its successor in this boundary walk is the other exposed side, so the inverse is unique. The weight multiplier from child to parent is $9x=2/3$.

If the third corner lies on the same boundary and the result separates, the two distinguished perimeters are $i+1,p-i$ for $1\le i\le p-2$, according to the two old boundary arcs. Root at the exposed sides from $a$ and from $b$ to their respective copies of the third corner; keep the two children in this order. These two directed roots specify exactly how to glue back the triangle, also for nonorientable children: identify their terminal vertices and attach the triangle on the two indicated sides, with new directed root $ab$. There is no orientation factor at this step. The other $k-1$ holes are partitioned between the two children. Here $g_1+g_2=g$, $k_1+k_2=k+1$, hence $d_1+d_2=d$. The binomial choice of old labels is absorbed exactly by the factorials in (2). The remaining multiplier is 9 since the total perimeter has increased by one and no interior vertex is lost. If one child is an ordinary disc, the other has complexity $d$; summing over the disc perimeter and the two choices of side gives at most
$$
                        2\sum_{s\ge2}9^{1-s}Z_{s-2}\,U_d(F-1)
                        =\tfrac13 U_d(F-1).
$$

All other steps are cheaper topologically. For a boundary hit leaving a connected result, one vertex has been split, the root edge and face removed, so the Euler characteristic goes up by one and $d=1-\chi$ drops by one. A hit on a different hole merges the two holes. A hit on the same hole can split it into two or leave one in the twisted case. In every case the total perimeter increases by one and the interior count is unchanged. Positions and directions of the two exposed sides, a lost old root if any, the assignment of at most two involved hole numbers, and the orders for reattachment cost at most a fixed power of $F+2$. Indeed the inverse identifies the indicated corner copies and restores the triangle on the indicated sides; all unaffected holes are retained in order. The factorial ratio contributes at most $k$, and all lists in these choices have length $O(F+1)$.

Consequently the two operations that can retain complexity $d$ in a single child have combined coefficient at most one. For some absolute $B$ we get
$$
 U_d(F)\le U_d(F-1)+(F+2)^B
 \left(U_{d-1}(F)+\sum_{j=1}^{d-1}U_j(F)U_{d-j}(F)\right).
$$
For the positive splits we summed each child's budget independently up to $F$; possible cut positions, genera and numbers of holes are polynomially many. Start at $U_d(0)=0$ for $d\ge1$. Summing the recurrence in $F$ and inducting in $d$ proves (4): every product costs at most the power $A(2d-2)$, and $d=O(F+1)$ when any parent occurs. Increase $A$ to absorb the polynomial and the bounded disc case. $\square$

## 3. Passing to simple triangulations and branched complexes

**Lemma 3.** The number of isomorphism classes of closed connected simplicial surface triangulations of Euler genus $g$ with $f$ faces is at most $\lambda^f(f+2)^{O(g+1)}$. More generally the number of strong simplicial complexes with specified $f,l,B,\chi$ is at most
$$
                  \lambda^f(f+2)^{O(1+l+B+(-\chi)_+)}.                  \tag{5}
$$
Here strong means pure with edge-connected faces; $l$ counts degree-one edges and $B=\sum_e(\deg(e)-2)_+$.

**Proof.** Mark an ordered face on the closed triangulation. Its pointwise stabilizer is trivial by propagation across edges. On a representative fix for every edge which direction and which incident face to use first. Slit that edge and insert a rooted type II digon, matching the directed root and its side according to these choices. The empty digon leaves the edge untouched. All internal decoration vertices are private. Finally open the ordered face, leaving a single rooted hole of length three.

This map on decorated rooted types is injective. Restore the root face. Given a recovered old triangle and one of its edges $ab$, inspect the cyclic link at $a$, beginning at that occurrence of $ab$ and going away from the recovered face. The last occurrence of a neighbour $b$ before returning to the starting corner (possibly the starting edge itself) is the opposite side of the inserted digon. Indeed the original graph is simple and an insertion on any other edge introduces no further $ab$. The next face across the last occurrence is the old neighbour. Traversing the old dual graph recovers the original rooted triangulation, then the digon interiors and their fixed rooting conventions. In particular there is no independent binary ambiguity per edge.

At weight $x$ the expected number of interior vertices in a random digon is $1/3$. For example [AS, Proposition 2.4][AS] gives $Z_0(t)=(1-3\theta)/(1-2\theta)^2$ at $t=\theta(1-2\theta)^2$, so $Z'_0(t)=(1-2\theta)^{-4}$ up to the critical endpoint. There are $3f/2$ edges. By Markov's inequality at least half the mass of independent decorations has at most $f$ new vertices, hence at most $3f$ total triangles. The original surface has $f/2+2-g$ vertices, so each original rooted type contributes at least
$$
 \tfrac12\,9^{-3}x^{f/2-1-g}(9/8)^{3f/2}
              \ \ge\ \tfrac12\,9^{-3}\lambda^{-f}
$$
to the partition function of Lemma 2, since $x(9/8)^3=27/256$. This proves the first assertion.

For (5) use just the initial splitting in [S, §2], without a separator. Keep gluings across degree-two edges and split all vertex fans. There are $O(J)$ surfaces, $O(J)$ boundary sides, $O(J)$ added vertices, and the total capped Euler genus is $O(J)$, with $J=1+l+B+(-\chi)_+$. As there, subdivide each boundary edge once, retriangulate the affected triangles using private centres, and cap the subdivided circles with private cone vertices. This gives **simple** closed triangulations: parallel copies arise only from copies of an original boundary or branching edge and are separated by the midpoints. The method works in all genera and costs $O(J)$ extra faces. Lists of the altered objects, boundary identifications with orientations, and extra vertex identifications take $O(J\log(f+2))$ bits by [S, §2]. Applying the first assertion to the capped surfaces proves (5). $\square$

## 4. Uniform overlap estimates

Use $\mu(V)=v(V)-f(V)/2$ for any subcomplex, allowing isolated edges and vertices. A sheet is a strong complex with $\chi=0$ and all edge degrees two. Here and in the next section we impose a size bound separately.

**Lemma 4.** Let $A,B$ be embedded triangulated discs with triangular boundary, members of $\mathcal P$, or sheets; each may be of any of these kinds. Suppose their intersection $I$ contains an edge, and put $m=\mu(I)$. For fixed union face count $f$, the number of unlabelled possibilities for the union with the two ordered constituent complexes and any indicated boundary circuits is at most
$$
                           \lambda^f(f+2)^{O(1+m)}.                  \tag{6}
$$
The following bounds on $m$ will be used.

1. For distinct sheets, $m\ge1/2$.
2. For two discs or pinched discs, $m\ge1$. For distinct images with the same marked circuit, $m\ge2$ if both are pinched and $m\ge3$ if one is an embedded disc.
3. For two distinct embedded discs with the same boundary, if $m=3$ then in each disc the omitted faces form the entire subdisc on the inner side of a three-cycle, possibly the whole disc.

**Proof.** The intersection inequalities in 1 and 2 are the omitted-surface and planar inequalities of [S, §§3, 7–8]. Recall that a proper intersection in an embedded disc containing the entire boundary has omitted pieces with boundary after fan splitting. In each piece the number of interior vertices minus half the face count is $\chi_i-b_i/2\le-1/2$, where $b_i\ge3$ is the boundary length. Every omitted vertex contributes at least one such interior vertex. The intersection is proper in each disc for two distinct discs on that circuit, by uniqueness of the mod-two filling inside a disc. It is proper in the disc in a mixed pair, since a pinched disc contains no disc on the marked circuit. For two pinches on that circuit use the same estimate on lifting the intersection to one of the defining discs, losing at most one vertex; properness follows from [S, §7]. For 3, equality forces just one omitted piece, a disc with boundary length three. Its boundary edges are distinct, so they give a three-cycle in the original. Cap the original disc: the mod-two two-chain with this boundary avoiding the cap is unique on the resulting sphere, and is exactly the side not containing the cap. The one-face original can instead be checked directly.

For (6), first note that $e(I)\le3v(I)+O(1)$. On the disc side lift to a simple planar graph, adding at most one vertex. For sheets, splitting vertex fans adds at most two vertices, since the resulting closed surface is connected by edge adjacency and has Euler characteristic at most two. The lifted graph lies on this surface of nonnegative Euler characteristic. For instance discard vertices of degree at most one successively. For a nonempty remaining simple graph, boundary walks of a regular neighbourhood have length at least three, so the complement has Euler characteristic at most $2e/3$; Euler's formula yields $e\le3v$ there. Restoring discarded vertices preserves this bound. Consequently
$$
                 -\chi(I)=e(I)-v(I)-f(I)\le2m+O(1).
$$
Let $U=A\cup B$. It is strong, $\mu(U)=\mu(A)+\mu(B)-m$, $\chi(U)\le2+2m+O(1)$, and $l(U)\le6$. The identity $\mu=\chi+(l-B_{\rm exc})/2$, with $B_{\rm exc}$ the branching excess, now gives
$$
                   B_{\rm exc}(U)+(-\chi(U))_+=O(1+m).
$$
Use Lemma 3. It remains to pay for the two face subsets. Mark the boundary circuits and mark all edges of either constituent of degree other than two in that constituent: these number $O(1)$, since a pinch loses at most one edge. Remove face adjacencies along the marked edges and all edges of degree different from two in $U$. This leaves $O(1+m)$ components since the sum of the degrees on removed edges is $O(1+m)$ and $U$ was strong. Along each remaining adjacency membership in each constituent is constant. Two bits per component and the above edge indices suffice to recover both subcomplexes. This proves (6). $\square$

We spell out the uniform convention for polynomial costs. Choose a sufficiently small absolute $b>0$, put $a=b/100$, and write $u=\log n$, $F=\lceil n^b\rceil$. Use (5) and (6) only for face counts at most $n^{2b}$, taking $b<1/100$. Any fixed product of the polynomial factors below of the form
$$
 (f+2)^{O(1+s)}
$$
can then be bounded by $n^{(1+s)/100}$, also **after** summing polynomially many parameter choices up to $n^{2b}$ for fixed $s\ge0$. The constants inside these $O$'s come only from (5), (6), counting a bounded number of integer parameters and the fixed numerical inequalities below. Thus they are independent of $a,b$ and one choice of $b$ works throughout.

For example when $c\le c_*$ and $m$ is fixed, the expected number of pairs in (6) in this size range is at most
$$
          n^{\mu(A)+\mu(B)-m+(1+m)/100}.                         \tag{7}
$$
Indeed at most $n^{v(U)}$ placements are possible and the face factor is $(c/\sqrt n)^{f(U)}$. If the same marked triangle is prescribed on three fixed labels, the bound gains $O(n^{-3})$. When $c>c_*$ retain in addition the maximum allowed $(c\lambda)^{f(U)}$. We can sum in half-integer steps in $m$ by a geometric series whenever the other terms are bounded independently of $m$.

## 5. The subcritical reduction with moving parameters

Assume $h\ge n^{-a}$. Set $\gamma=n^{-a}/20$, so $c\lambda\le e^{-5\gamma}$, and call complexes of at most $n^{2b}$ faces small. We check the reduction of [S] with these scales, since simply inserting a vanishing $\gamma$ into a fixed-parameter result would not suffice.

With probability tending to one all small strong complexes with $\chi\le2$ satisfy
$$
 \begin{split}
 L+\eta l&\ge\gamma f/u-6,\qquad L=l-B,\qquad \eta=1/40,\\
 L+\eta l<\eta&\quad\Longrightarrow\quad \mu\ge0.                \tag{8}
 \end{split}
$$
In fact by (5) the logarithm of the expectation for each parameter choice is at most
$$
 -5\gamma f+u\chi+(u/2-a_f)L+2a_fl+a_f(1+(-\chi)_+),
                 \qquad a_f=A_1\log(f+2),
$$
for an absolute $A_1$. Take $b$ small enough that $a_f/u$ is uniformly below $\eta/1000$. For a failure of the first inequality substitute $L<\gamma f/u-6-\eta l$; the leaf coefficient is negative and the bound is at most $-4\gamma f-u/2$. For a failure of the second put $s=-\mu\ge1/2$. Then $L\le0$, $|L|\le2s+4$, $(-\chi)_+\le s$ and $l<1+|L|/\eta$, giving at most $-5\gamma f-su/2$. The polynomial number of parameter choices costs $n^{O(b)}$, proving (8).

The small sheets are pairwise vertex-disjoint with probability tending to one. For intersections containing an edge use (7) with $m\ge1/2$ and $\mu(A)=\mu(B)=0$. For intersections only in vertices enumerate the two shapes by (5), specify a common vertex and bound the label count by $n^{v(A)+v(B)-1}$. This costs at most $n^{-1+1/100}$ after summation. By (8) each such sheet has at most $6u/\gamma$ faces. We do **not** need a bound independent of $n$ on the number of sheets.

Finally, for small strong complexes with $\chi\le1,l\le3,\mu<3/2$, the expected sum of $(3f)^3$ is $O(n^{1+1/100})$. Indeed $s=1-\mu\ge0$ and $B+(-\chi)_+=O(1+s)$; apply the polynomial cost convention and sum $n^{1-s+(1+s)/100}$.

We now apply the deterministic steps of [S, §§4–7], recording the needed size checks.

* Keep the union $T$ of the small sheets and perform the relative rational cycle deletion [S, Lemma 4] for at most $2F$ outside faces at a time. Such a set meets at most $6F$ sheets along edges. Its union with those sheets has $O(Fu/\gamma)<n^{2b}$ faces, so (8) above covers the proof. In particular the resulting $Y_0$ preserves null loops and has no nonzero relative rational two-cycle on at most $2F$ outside faces. Cone the sheets as in [S] to obtain $X$.
* In [S, §5] minimize $L+\eta l-\theta f/u$ with $\theta=\eta\gamma/20$, adjoining at most $F$ outside faces to $T$. Each strong component is either one untouched sheet or has at most $O(Fu/\gamma)$ faces by the preceding edge count. The comparison with its sheets, or with the empty set, and (8) force $f\le6u/(\gamma-\theta)$ in each component. As in [S], an ordinary component has $\chi=1$, $-2\le L\le0$ and $l+B=O(1)$ with absolute constants. The coned minimizing region therefore has linear filling constant $O((u/\gamma)^2)$: [S, §5] uses one factor of its maximum component size in the free-edge replacements and one in filling in the projective planes. The exterior inequality [S, (12)] has coefficient $\theta/u$.
* The integrated multiplicity inequality [S, (14)] on a least diagram of area at most $F$ now bounds the exterior area by $O((u/\gamma)F^{1/20})$ times the perimeter. Its zero-exterior-perimeter consequence is unchanged, so the local linear constant is
$$
               O((u/\gamma)^3 F^{1/20})=o(n^{b/3}).
$$
Use the local-to-global argument of [S, §6 and Appendix] with $P=\lceil n^{b/3}\rceil$; in particular $150000P^2<F$ for large $n$. The global linear constant for $X$ is $O(P)$.
* Hence a null triangular circuit in $Y$ has a filling in $X$ of area $O(P)$. The replacement by whole sheets and addition of edge-adjacent sheets in [S, §7] use $O(Pu/\gamma)$ faces, still small, with at most $2F$ outside faces. As there, the resulting strong old image has $\chi\le1,l\le3$. At $\mu=5/2$ it gives an embedded disc, $\mu=2$ is impossible, and at $\mu=3/2$ a non-disc circuit is realized by a member of $\mathcal P$. This classification is deterministic given the stated relative homology and degree conditions.

We conclude that, apart from $O_{\mathbb P}(n^{1+1/100})$ circuits, all null triangular circuits not bounding embedded discs are marked boundaries of members of $\mathcal P$. Every such marked boundary is indeed null by construction.

## 6. Evaluating the two counts

Put
$$
 a_k=\frac{6(4k+1)!}{k!(3k+3)!},\qquad
 b_k=\sum_{\substack{P\in\mathcal P\\ f(P)=2k+1}}
             \frac1{|\operatorname{Aut}_\partial(P)|}.
$$
By Tutte's count as stated in [LP, Theorem 2.1][LP], $a_k$ is the number of discs with $k$ interior vertices and fixed ordered triangular boundary, up to isomorphism fixing that order. We claim
$$
 a_k\sim \frac89\sqrt{\frac{2}{3\pi}}\,k^{-5/2}\Gamma^k,\qquad
 b_k=\frac{a_k}{6}\left(\frac{k^2}{2}+O(k+1)\right).                  \tag{9}
$$
The first formula follows by Stirling. For the second, first count pairs of vertices in such discs. Capping the boundary for $k\ge1$ gives a uniform rooted simple sphere triangulation, the ordered cap being the root. The expected number of pairs at graph distance at most two is $O(k+1)$. In fact the second moment sum $\sum_v\deg(v)^2$ has expectation $O(k+1)$: divided by the deterministic sum of degrees this is the expected degree at a uniformly rerooted vertex biased by degree, uniformly bounded by [Angel–Schramm, Lemma 4.1][AS4]. Rerooting uniformly at an ordered face preserves the rooted law, since the action of automorphisms on ordered faces is free.

Every pair at distance at least three is admissible, since it has neither an edge nor a common neighbour. For these pairs no edges merge. The image then recovers the source pair uniquely: split the two disconnected link fans at the merged vertex. The mark identifies the boundary, and the automorphisms of the marked image correspond to those of the original disc preserving the pair. Therefore the weighted image count from these pairs is the ordered-boundary count divided by six. The other admissible pairs can only add $O((k+1)a_k)$: every automorphism of a source preserving the pair descends faithfully, since the map is one-to-one on faces and separately on each triangular face. Thus the inverse image-automorphism order is no larger than the inverse source-pair stabilizer order, even when there are several lifts. Equivalently apply orbit-stabilizer to the six orderings of the source boundary before mapping. This proves (9).

In the range $h\ge n^{-a}$ one has, uniformly,
$$
 \begin{split}
 n^{-5/2}D&=\frac c6\sum_{k\ge0}a_kc^{2k}+O_{\mathbb P}(n^{-1/3}),\\
 n^{-3/2}(C-D)&=c\sum_{k\ge0}b_kc^{2k}+O_{\mathbb P}(n^{-1/3}).          \tag{10}
 \end{split}
$$
Indeed count all marked images at first, without requiring different boundary circuits. The two expected counts divided by their respective powers of $n$ are the displayed series with factors $(n)_v/n^v$, $v=k+3$ or $k+2$ respectively. These are zero for $v>n$. By (9), the expected raw counts for $k>n^{2a}$ are smaller than any negative power of $n$ since $(1-h)^k\le e^{-n^a}$ there, with the tail summable by keeping half the exponent. For the truncated range the falling factorial factor is $1+O(n^{-1+4a})$, and the larger of the two series is $O(n^{a/2})$.

The variance of each truncated raw count is bounded by the expected number of ordered pairs sharing faces, including the diagonal. Use (7) with $m\ge1$ for both counts; the variances are $O(n^{5-1+2/100})$ and $O(n^{3-1+2/100})$, respectively. For repetitions on the same marked boundary, (7) with $m\ge3,2,3$ gives expected numbers $O(n^{2+4/100}), O(n^{1+3/100}), O(n^{1+4/100})$ for disc-disc, pinch-pinch and mixed pairs, respectively. These estimates include pairs having no common faces since the boundary edges already connect them. The mixed estimate removes competition from embedded discs; the tail estimate covers competitors outside the truncation with probability tending to one. Together with §5, Chebyshev's and Markov's inequalities prove (10).

To evaluate the first series let $z=\theta(1-\theta)^3$, $0\le\theta\le1/4$. Then
$$
               \sum_{k\ge0}a_k z^k=\frac{1-2\theta}{(1-\theta)^3}.
$$
Indeed the derivative of the right side with respect to $z$ is $(1-\theta)^{-6}$, whose coefficients by Lagrange inversion are $(k+1)a_{k+1}$. The value at $z=1/\Gamma$ is $32/27$. For the second series use (9) and
$$
       \sum_{k\ge1}k^{-1/2}(1-h)^k\sim\sqrt{\pi/h}\qquad(h\downarrow0),
$$
by a Riemann sum. This gives exactly (1). At $h=0$ the first series still dominates the expected raw disc count divided by $n^{5/2}$. First use any fixed cutoff and (7) for concentration and distinctness, then let the cutoff grow, giving the claimed limit for $D$. Finally (10) shows that $C=o_{\mathbb P}(n^3)$ for $h\ge n^{-a}$, proving the nonsimply connected side.

## 7. Above the centre

By monotonicity it suffices to take $c=c_*\sqrt{1+n^{-a}}$. Fix a labelled triangular circuit. Take $s=\lceil n^{2a}\rceil$, $k=3s+1$, and insert one central interior vertex joined to the three corners. Decorate each of the three new triangles by any triangulated disc with exactly $s$ internal vertices, all fresh and distinct. There are at least
$$
                         (n-3)_k\,a_s^3/k
$$
resulting disc images: given the centre the decorations are recovered, and the centre has at most $k$ choices. Every three-cycle other than the outside boundary cuts off on its inner side at most $2s+1$ faces. Indeed a triangle involving a new vertex is contained in one decoration, and a triangle of the four original vertices is one of the three interfaces or the boundary. This uses the same obstruction to large nested fillings as the balanced family in [LP].

Put $z=c\lambda>1$, $f=2k+1$. The expected number $M$ of the displayed discs present satisfies
$$
                 M\ge n^{-1/2}z^f(k+2)^{-O(1)}.                    \tag{11}
$$
Here $k^2=o(n)$ and we used (9). In particular $M$ grows faster than every fixed power of $n$.

For the Janson sum $\Delta$ over ordered distinct pairs sharing a face, set $m=\mu(I)$, $j=f(I)$. Lemma 4 gives $m\ge3$. The contribution for fixed $m$ is at most
$$
 n^{2-m} (k+2)^{O(1+m)}
              \max_{\mathrm{allowed}} z^{2f-j}.                       \tag{12}
$$
The exponent uses $5-m$ for the union and subtracts three for the specified labels. If $m>3$, then $m\ge7/2$. After dividing by (11) squared this part is at most $O(n^{-1/3})$ by the polynomial cost convention (shrink $b$ once to include the powers in (11)). If $m=3$, the omitted side of Lemma 4 cannot be the whole disc since $j>0$. Thus $j\ge f-(2s+1)$ and $z^{-j}\le \exp(-\Omega(n^a))$, absorbing all polynomial losses. This proves $\Delta/M^2=O(n^{-1/3})$.

By [Janson's inequality, as in LP, Theorem 2.5][J], the probability of no such disc is at most $e^{-M/2}+e^{-M^2/(2\Delta)}$, interpreting the second term as zero if $\Delta=0$. The bound survives a union bound over all circuits. Triangular circuits generate the fundamental group of the complete graph up to conjugacy, completing the proof. $\square$

## 8. A separate lower obstruction for embedded discs

It is important not to infer nonsimple connectivity merely from the absence of an embedded filling. To illustrate the remaining gap, for fixed $0<A<5/2$, suppose
$$
                       \log(\Gamma c^2)\le \sqrt{A\log n/n}.
$$
Then $D=o_{\mathbb P}(n^3)$, even on the upper side of the central value. Indeed, put $d=\sqrt{A\log n/n}$. The expected disc count at one prescribed boundary is at most
$$
       O(n^{-1/2})\sum_{k\ge0}(k+1)^{-5/2}
                              \exp(kd-k^2/(2n)).
$$
For $k\le\sqrt n$ this is $n^{-1/2+o(1)}$ after summation. For larger $k$ complete the square and use a Gaussian sum of order $\sqrt n$, giving $O(n^{-5/4+A/2})$. Markov's inequality proves the assertion. This estimate alone places no upper bound on $C$.

## References

- [S] [Simple connectivity in the Linial–Meshulam model: a lower bound at the triangulation constant][S], companion research manuscript, especially §§2–8 and the appendix.
- [LP] Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorems 1.1, 1.2, 2.1 and 2.5, Conjecture 1.3.
- [AS] O. Angel and O. Schramm, [Uniform infinite planar triangulations][AS], Proposition 2.4 (type II), §3 and Lemma 4.1.

[S]: simple-connectivity-threshold.md
[LP]: https://arxiv.org/pdf/1806.03351
[J]: https://arxiv.org/pdf/1806.03351#page=5
[AS]: https://arxiv.org/pdf/math/0207153#page=14
[AS4]: https://arxiv.org/pdf/math/0207153#page=19
