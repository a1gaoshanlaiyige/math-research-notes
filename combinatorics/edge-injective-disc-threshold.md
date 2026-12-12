# The threshold and minimum size for edge-injective discs

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 如果只要求边不重名、允许远处的顶点重名，填盘的临界点在哪里？这个要求比嵌入弱，却比一般的可缩证书强。这里给出这一中间问题的临界常数，也求出超过临界点后，固定三角圈所需最小盘的渐近大小。下界中的常数来自最小盘必须拒绝的小块替换，且必须排除任意大的盘。上界中，一张能避开指定稀疏边集的盘，可以安全地和其他盘拼接；要得到这种稳健性，需要在盘的外圈做局部改造。所得下界只针对边单射盘，并没有把任意零伦都化成这种盘。

## 1. Statements

In the Linial–Meshulam complex $Y=Y_2(n,p)$ the graph is complete and the triangular faces are present independently with probability $p$. An **edge-injective disc** at a three-cycle $T$ is a simplicial triangulation of a closed disc with boundary $T$, mapped into $Y$ by labelling its vertices in $[n]$. No edge may collapse and no two different edges may have the same unordered pair of labels. Vertices, including those on the boundary, are allowed to have names repeated elsewhere. The size is the number of internal vertices **in the source**. Let $K(T)$ denote the minimum size, with value $+\infty$ if no such disc exists. The disc of size zero is allowed.

Set
$$
 \Gamma=256/27,\quad \rho=1/\Gamma,\quad c_*=\sqrt\rho,\quad
 B=(295/729)c_*,\quad L=\log n,\qquad
 p=c_* n^{-1/2}\exp\big(x/(2\sqrt n)\big).
$$

**Theorem 1.** For fixed real $x$ the following hold.

* If $x<B$, the fraction of all three-cycles with $K(T)<\infty$ is $(32/27+o_{\mathbb P}(1))p$.
* If $x>B$, with probability tending to one **every** three-cycle has $K(T)\le C_x\sqrt n L$. For a fixed three-cycle,
$$
               \frac{K(T)}{\sqrt n L}\ \xrightarrow{\mathbb P}\
                         \frac{5}{4(x-B)}.                            \tag{1}
$$

By monotonicity this locates the hitting time for all three-cycles to admit edge-injective discs: under independent uniform birth times on faces, at that time $\sqrt n\log(\Gamma np^2)=B+o_{\mathbb P}(1)$. We do not determine the law at $x=B$, nor claim the same lower bound for simple connectivity.

The counting input for ordinary embedded discs is Tutte's formula, as stated in [Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3). Write $a_j$ for the number before assigning the internal names, with ordered triangular boundary. We use
$$
 a_j=\frac{6(4j+1)!}{j!(3j+3)!},\qquad b_j=a_j\rho^j\asymp(j+1)^{-5/2},
 \qquad \mathcal A(z)=\sum_{j\ge0}a_jz^j,\quad \mathcal A(\rho)=32/27.
                                                                    \tag{2}
$$
For the last identity see [D, (5)]. Our companion references are:

* [D] [The fine window for triangular discs](triangular-disc-poisson-window.md);
* [E] [Simple connectivity strictly before all triangular discs](separated-filling-windows.md).

Sections 2–4, proving the lower bounds, use no two-disc estimate from [E]. Sections 5–7 refine [E, §§3–6]; we specify the changes to its moment argument. Section 8 is a separate amplification argument.

## 2. Local patterns in an unrestricted random shape

Cap the disc of size $k\ge1$ by its ordered outer face. Every three-cycle other than its outer boundary cuts off a **cell**, the side not containing the cap. Its size counts internal vertices on that side. Cell interiors are disjoint or nested. This follows for disjoint or vertex-touching boundary triangles from Jordan separation and for triangles with a common edge by comparing the other two paths between its endpoints. There are $O(k)$ cells by planar degeneracy, and cells of positive size at most $J$ whose interior contains a given vertex form a chain of length at most $J$.

Take a uniform shape and independent uniform internal labels, without requiring edge injectivity. Pick deterministic real costs on $[n]$ such that two sums of equal length agree only for identical multisets (rational independence suffices). For a cell $T'$ of size $j$, let $U_{T'}$ be the probability that the sum at $j$ new independent uniform names is strictly smaller than the sum at its internal positions. For fixed $J$ put
$$
 H_J=\sum_{1\le |T'|\le J}
          \left(\sum_{0\le i<|T'|} b_i+b_{|T'|}U_{T'}\right),
 \qquad g_j=\sum_{0\le i<j}b_i+\tfrac12 b_j.
$$

**Lemma 2.** For each fixed $\epsilon>0$, if $J$ is sufficiently large but fixed, then uniformly for large $n,k$,
$$
              \Pr\big(H_J<(B/c_*-\epsilon)k\big)\le e^{-c k}          \tag{3}
$$
with some $c>0$.

**Proof.** First assign cost $g_j$ to each such cell, summing to $H^0$. Define $\mathcal A_t$ by the same enumeration as $\mathcal A$ with weight $e^{tH^0}$, with the outside boundary never scored. Put
$$
 P_t(z)=1+\sum_{j=1}^J (e^{t g_j}-1)z^j [z^j]\mathcal A_t(z).
$$
Here the coefficient operation in each summand applies only to $\mathcal A_t$. Expansion over marked cells and contraction of the outermost marked cells give the formal identity
$$
                 \mathcal A_t(z)=1+P_t(z)\big(\mathcal A(zP_t(z)^2)-1\big).
                                                                    \tag{4}
$$
Indeed a contracted shape of size $l\ge1$ has $2l+1$ face positions; inside an insertion we keep all further weights. An ordered convention for each face fixes the gluing without a factorial. The excluded term $l=0$ would enable scoring the outer disc itself.

For real $t$ near zero, $zP_t(z)^2$ increases from zero up to $\rho$ at a positive analytic function $z=r(t)$ near $\rho$, with $r(0)=\rho$. The radius of the nonnegative series on the left of (4) is at least $r(t)$: the right side is analytic at every positive real point below $r(t)$ and continues the original germ there. This uses the elementary positive-radius singularity principle: if a nonnegative series with finite positive radius continued analytically at that radius, its derivatives there would equal the monotone limits from below, and summing the Taylor expansion a little farther by nonnegative rearrangement would contradict the radius. The radius is positive here by $H^0=O(k)$. At $t=0$,
$$
             -(\log r)'(0)=2\sum_{j=1}^J b_jg_j=:m_J,
 \qquad m_J=\left(\sum_{j=0}^J b_j\right)^2-1\longrightarrow B/c_* .
$$
Given $\epsilon$, take $J$ with $m_J>B/c_*-\epsilon/3$. Bound $[z^k]\mathcal A_t$ by evaluating at $r(t)e^{-t^2}$ for a small fixed $t<0$. Division by $a_k$ and exponential Markov give
$$
 \Pr(H^0\le (m_J-\epsilon/3)k)
       \le O_t((k+1)^{5/2})\exp\big(k(t\epsilon/3+O_J(t^2))\big).
$$
Choose $t$ so this decays exponentially. Given the shape, $\mathbb E U_{T'}=1/2+O_J(1/n)$, by the tie condition. Changing one name changes $H_J$ by $O_J(1)$ by the chain bound. The bounded differences inequality finishes (3). $\square$

We also need to suppress shapes with high-degree mass, not merely bound the maximum degree in a typical shape.

**Lemma 3.** For every $\epsilon>0$ there are $D<\infty$ and $c>0$ such that, on the capped sphere of a uniform shape, the probability that vertices of degree at least $D$ have total degree at least $\epsilon k$ is at most $e^{-c k}$ for large $k$.

**Proof.** Six-colour the planar graph by degeneracy. On a bad sphere choose deterministically an independent set of $m$ high-degree vertices of degrees $d_i$ summing to at least $\epsilon k/6$. Here $m\le6(k+1)/D$. Fix $C=100$ and take $D\ge4C$. In the link polygon of each selected centre choose $r_i=\lfloor d_i/C\rfloor$ break vertices in cyclic order. Replace the fan by a smaller fan at the same centre, on a private ring of $r_i$ new vertices, with one ring vertex per gap. Join this vertex to every old link vertex from the start to the end of its gap inclusive, filling by triangles. At a break join its two incident ring vertices to it by a triangle. This is a simple triangulated patch. The patches have disjoint interiors because the chosen centres are independent, even if they share some boundary edges. The old cap need not survive.

Put $u=\sum_i r_i$. Then $u\ge\epsilon k/(12 C)$, $u\le6(k+1)/C$. There are at least $\prod_i\binom{d_i}{r_i}\ge C^u$ choices on each input. The output sphere has parameter $k+u$. Mark the set of centres, not the new rings. Each ring is exactly the link of its marked centre. Triangles incident to ring vertices and the centre recover the patch, its breaks and its boundary, even if two patches meet at the boundary. Contracting the patches then gives the original sphere, with $O(k)$ choices for its ordered cap. These statements are up to isomorphism; a fixed ordered cap has trivial stabilizer by propagation across faces. Thus, for fixed $m,u$, the number of inputs is bounded by
$$
                  O(k)\,a_{k+u}\binom{k+u+3}{m}\, C^{-u}.
$$
Use (2), $C>\Gamma$, and $\log\binom{k+u+3}{m}=O(k\log D/D)$ for large fixed $D$. Taking $D$ sufficiently large and summing over $m,u$ proves the lemma. $\square$

## 3. Minimal discs at every size

Fix a boundary and an edge-injective diagram of size $k\ge1$. In its capped sphere distinct faces have distinct supports in labels: two copies of a face would use exactly the same edges. A positive proper cell does not have its bare boundary triangle among the faces. Indeed all three edges would be the boundary of that face in the source, which is impossible on the side away from the cap by positivity, and on the other side since the face there would have to be the cap.

Order discs by size and then by total cost of their internal labels. Consider a minimum one in this order. Each proper cell of size $1\le j\le J$ must reject the following improvements:

* the bare triangle;
* a cheaper disc of positive size $i\le j$ on the same boundary, with all its vertices distinctly named, using no edge of the original anywhere except the three boundary edges.

Every such replacement, if present, preserves edge injectivity. The new internal names may have occurred elsewhere in the original, which matters for sizes larger than $n$. Gluing a new abstract disc along the boundary preserves simplicity, since the boundary has length three and internal vertices are taken as new source vertices. The required faces of a replacement are disjoint from the originally tested faces.

**Lemma 4.** For every $\xi>0$ and fixed $C_0$, uniformly for $\sqrt n\le k\le C_0 n^{3/2}$ the expected number of minimum diagrams of size $k$ at a given boundary is at most
$$
        p b_k e^{x k/\sqrt n}
                 \left(e^{-(B-\xi)k/\sqrt n}+e^{-c k}\right)           \tag{5}
$$
for some $c>0$ and all sufficiently large $n$. For $C_0$ sufficiently large depending on $x$, all larger sizes together have negligible expected count, smaller than any negative power of $n$.

**Proof.** Before testing edge injectivity the number of shape-name pairs is $a_k n^k$. On any edge-injective pair, occurrence has probability $p^{2k+1}$, giving the first factor of (5).

Choose small $\epsilon>0$ and $J$ as in Lemma 2. Call a label heavy if incident to at least $\delta n$ edges of the diagram, for a small fixed $\delta>0$ to be chosen after $J$. Except for an exponentially small fraction of all shape-name pairs, every edge-injective one has at most $\epsilon k$ scored cells with a heavy boundary label. To prove this, a vertex of degree $d$ is on at most $O_J(d)$ scored cells: each incident edge lies on at most $2J$ such boundaries, by nesting separately on the two sides. Use Lemma 3 with sufficiently small degree-mass threshold. On the remaining vertices it suffices to bound the number of positions with heavy labels by a sufficiently small fixed multiple of $k$, since degrees there are bounded. There are at most $6(k+1)/(\delta n)=O_{\delta,C_0}(\sqrt n)$ heavy names and the three prescribed positions are harmless. Take a union bound over these sets of names, at cost $n^{O_\delta(1+k/n)}$. For a fixed set, the chance to hit it at a positive fraction of the $k$ positions is $\exp(-\Omega(k\log n))$, by independent sampling. This proves the assertion, without conditioning the sampling on injectivity.

For all except the exponential exceptions here and in (3), use just the scored cells with no heavy boundary label. With $i\le J$ fresh positions sampled independently and uniformly from $[n]$, the fraction of choices lost to the restrictions on a new size-$i$ disc is at most
$$
                        O_J(1/n+\delta+k/n^2).
$$
Indeed equal names cost $O_J(1/n)$, a new edge hitting an old one at a fixed boundary label costs at most $\delta$, and two random ends hit one of $3(k+1)$ old edges with probability $O(k/n^2)$. This bound applies to absolute fractions, so is valid also after imposing the strict sum comparison on equal sizes. Since $a_i n^i p^{2i+1}=p b_i(1+O_{J,x}(n^{-1/2}))$, the sum of the probabilities of all the listed improvements is at least
$$
                     p\big(H_J-O(\epsilon k)-O_J(\delta k)-o(k)\big).
$$
The coefficient in $O(\epsilon k)$ can be absolute by (2). Take $\epsilon$ and then $\delta$ small enough to give at least $(B-\xi/2)k/\sqrt n$.

Here is the dependence estimate, allowing the same old names to be used again. For any two listed alternatives sharing at least one required face, let $s$ be the number of common faces and $v$ their number of vertices. In a simplicial disc any nonempty pure subcomplex on $v$ vertices with $s$ triangles satisfies $v-s/2\ge5/2$: on each connected component its graph has at most $3v'-6$ edges, and at least three edges see only one triangle, by the nonzero mod-two boundary. Equality requires a single component with exactly three such edges. If it contains all three vertices of the original boundary, then in the equality case it is the entire disc. Indeed each of those vertices has nonempty link a union of paths in the original boundary-vertex link, so is incident to at least two degree-one edges in the subcomplex. The three such edges must then give the outer boundary. Uniqueness of the mod-two filling proves the assertion.

If the two alternatives have $q$ common boundary labels, at most $q$ vertices of the common faces can be prescribed on both sides. For fixed boundaries, sizes $i,i'\le J$ and intersection pattern, there are at most $O_J(n^{i+i'-v+q})$ choices. Their joint probability, even conditional on the original occurrence, is $p^{2i+2i'+2-s}$. Thus for $q=0,1,2$ the contribution per boundary pair is $O_{J,x}(n^{-1-(5/2-q)})$. For $q=3$ and distinct alternatives it is $O_{J,x}(n^{-1})$: either fewer than three prescribed labels occur in the intersection or $v-s/2\ge3$ by the equality argument. Identical faces and identical ordered outer boundary determine an embedded disc. Also different original cells have different boundary triples by edge injectivity.

There are $O_J(k^2),O_J(kn),O_J(k),O_J(k)$ ordered boundary pairs for $q=0,1,2,3$ respectively. For the middle two bounds use at most $n-1$ edges per label and at most $2J$ cells per edge. The sum of dependent joint probabilities is $O_{J,x,C_0}(k/n)$. Janson's inequality for the as yet untested faces gives (5).

For the last claim, discard again the exponential exception from Lemma 3 with, say, threshold $1/10$. Among edges not touching the high-degree vertices or the three prescribed positions, there is a matching of size at least $c_1 k$ for some fixed $c_1>0$, by greedy selection under the bounded degree. Its unordered pairs of names are independent. The chance that there are neither loops nor duplications is at most $\exp(-c_2 k^2/n^2)$ by the birthday bound. Thus $C_0$ large enough makes the tail exponentially small in $k/\sqrt n$ after paying $e^{xk/\sqrt n}$. There are at most $\binom n2/3$ possible positive sizes by edge injectivity. $\square$

## 4. Consequences for the lower bounds

When $x<B$, take $\xi$ in (5) smaller than $B-x$. For a fixed boundary the probability of any minimum of size at least $\sqrt n$ is $O(n^{-5/4})$ by summing (5). Between any fixed $j_0$ and $\sqrt n$ the crude first moment is $O_x(p\sum_{j>j_0} b_j)$ for sizes $>j_0$.

For sizes $j\le j_0$ the probability of a filling is
$$
                          p\sum_{j\le j_0} b_j+O_{j_0,x}(n^{-1}).
$$
For the upper bound use $a_j n^j$ assignments. For the lower bound use embedded discs only. The loss from requiring distinct names is $O_{j_0}(1/n)$ relatively; intersections of distinct face events for this finite range cost $O_{j_0,x}(n^{-1})$ in total by the same-boundary estimate in Lemma 4, and the sum for disjoint pairs is $O_{j_0,x}(p^2)$. This gives the assertion by Bonferroni.

The fraction filled by embedded discs of sizes at most $j_0$ concentrates on the scale $p$. Indeed the number of *witnesses* has mean of order $n^3p$, and pairs with a face in common have total joint expectation $O_{j_0,x}(n^{5/2})$: two marked discs on $i+3,i'+3$ vertices with $s>0$ common faces on $v$ vertices contribute at most
$$
                         O_{j_0,x}(n^{5-(v-s/2)}).
$$
Disjoint face sets are independent. Expected overcount on a given boundary is $O_{j_0,x}(n^{-1})$ as above. Chebyshev and Markov suffice. For fixed $j_0$ the additional filled fraction from all other witnesses has expectation at most $O_x(p\sum_{j>j_0}b_j)+o(p)$, including the nonembedded small assignments. Let $j_0\to\infty$ and use (2).

Now let $x>B$ and $A(x-B)<5/4$ with $A>0$. Up to $\sqrt n$ the first moment is $O_x(p)$. From there through $A\sqrt n L$ apply (5), taking $\xi$ small enough that $A(x-B+\xi)<5/4$. The upper bound for the probability is
$$
                      O_x(n^{-5/4} n^{A(x-B+\xi)})+o(1)=o(1).
$$
This proves the lower half of (1).

## 5. The fixed-boundary upper bound: summing a short interval of sizes

Here and below assume $x>B$. For $A(x-B)>5/4$ set
$$
 k_0=\lfloor A\sqrt n L\rfloor,\qquad
 \mathcal K=[k_0,k_0+\lfloor\sqrt n\rfloor]\cap\mathbb Z,\qquad
 J=\lceil L^4\rceil .
$$
The cutoff $J$ now grows, unlike in the preceding sections. We use [E, §§3–6] with test diagrams of **all** sizes $k\in\mathcal K$. We explain why the interval gains the full factor $\sqrt n$ despite dependence.

For a specified ordered boundary the tests of [E, §3] impose edge injectivity, no repetition on outer labels, multiplicity at most two and at most $J$ repeated names. On shapes they impose degree at most $L^2$, proper cells of size at most $k^{4/5}$ with at most $k/L^2$ larger than $J$, a side of at most $10 k^{4/5}$ faces at each simple cycle of length $\le\sqrt L$, and at most $k^{1/10}$ four-cycles with the cap on their smaller side. They compare small cells with cheaper replacements having all internal names distinct and absent from the whole original diagram. Unlike §3 we test only these fully fresh replacements.

Take the family and the deterministic costs of [E, Lemma 3] in aggregate: (4) of [E] holds uniformly for each retained diagram in the interval, and the total family size at the separate sizes, weighted by $1/(a_kn^k)$, sums to $(27/64+o(1))|\mathcal K|$. Indeed all error bounds in that lemma are uniform on the interval, so average the exceptional fractions over sizes before choosing the common label costs. We do not require a lower bound for each size separately. We may and do retain only costs with no ties between distinct multisets. Write $Z$ for the number of successes, requiring all faces present and all tested alternatives absent. With
$$
 M_k=a_kn^k p^{2k+1},\qquad
 M_*=M_{k_0}\asymp M_k,\qquad U_0=e^{-Bk_0/\sqrt n},
$$
we have
$$
                \mathbb E Z\asymp\sqrt n\,M_* U_0
                        =n^{A(x-B)-5/4+o(1)}\longrightarrow\infty.   \tag{6}
$$

We detail the second moment for unequal sizes. For distinct diagrams of sizes $k_1,k_2$ sharing $s>0$ faces, colour the common faces and cap red and all others white in each sphere. Neither red can be the whole sphere: a full red sphere has even boundary zero, forcing all faces in the other by connected duality, hence the identical diagram by link recovery [E, §3]. Take $H_i$ the red-white interfaces and $b$ their common edge count. Order the diagrams so that $h=\#\operatorname{comp}H_1\le\#\operatorname{comp}H_2$, ignoring isolated vertices. On splitting white fans let $r_i,g_i$ be the counts of boundary circles and components; put
$$
 \ell_i=r_i-g_i,\quad u=r_2-h,\quad q=b-3r_2,\quad
 \ell=\ell_2,\quad R=u+q+\ell .
$$
With $v_i$ the red vertex counts in the abstract spheres and $o_i=k_i+3-v_i$, the white Euler identities give
$$
          2(v_i-3-s/2)=-1+b-2r_i+4\ell_i.                          \tag{7}
$$
In particular these identities do not involve $k_i$. Mark a triangle component of $H_1$ if it uses a repeated label of the first diagram or is a proper cell of size at most $J$ with a repeated label inside. Let $t$ be the number marked and $h_0$ the number of unmarked triangle components.

Fix the first diagram and its occurrence. At fixed second size, [E, Lemma 4] bounds the conditional sum for second occurrences divided by $M_{k_2}$ by
$$
 n^{(1-R-t)/2} L^{O(1+R+t)}
       \frac{(C A L)^{h_0}}{h_0!}
           \left(\frac{k_2}{o_2+1}\right)^{5/2} e^{-xy/\sqrt n},
                    \qquad y=v_2-3 .                              \tag{8}
$$
As there, take a supremum of the last factors if they vary. Indeed use $k_1^{h-t}$ to enumerate the first interface, $k_2^{3\ell}$ for joining and marking circles of the second, and $n^{o_2}$ free assignments. Division by $M_{k_2}$ cancels the unrestricted terms as in [E], since $k_2-o_2=y$ still holds. The truncations $R+t=O(1), h\le L^2$ follow just as in [E, (11)] even with arbitrarily large fixed polynomial accuracy by increasing the fixed bound. The normalization before charging either avoidance test costs $O(U_0^{-2})$ and the raw bound is **averaged** over the two sizes, by (6).

As in [E, (12)–(13)], $\ell_1=O(1)$ by recovery of complete red links. The mod-two sum of small sides shows that either $s=O(L^2 k_0^{4/5})$ or $2k_1+1-s=O(L^2 k_0^{4/5})$. In the first case both red parts are small, (8) has bounded last factors, and [E, §5] applies without change. In particular the two avoidance bounds together are at most
$$
                         \exp(-B(k_1+k_2)/\sqrt n+o(1))
$$
after discarding a superpolynomially small fraction of assignments with too many extra common labels. For $s=0$ the same bound gives at most $(1+o(1))(\mathbb E Z)^2$ in total, using the actual separate size weights; for $s>0$ in the small-red case the normalized contribution is $o(1)$. The impossibility there of all second white pieces being triangular discs uses $s>0$ and their combined size, not equality of the two sizes.

For the other case one must still ensure that $o_2$ is small. All but $O(1)$ of the unmarked triangular interfaces bound proper white discs on **both** spheres by the proof of [E, §6]. For any remaining variation, (7) itself gives $v_1-v_2=O(1)$ since $h\le r_i\le b/3$ and $\ell_i=O(1)$. Thus when $2k_1+1-s=O(L^2 k_0^{4/5})$, we have
$$
     y=k_0+O(L^2 k_0^{4/5}+\sqrt n),\qquad
     o_2=O(L^2 k_0^{4/5}+\sqrt n).
$$
The collision bound in [E, §6] would now fail if applied naively to **all** free positions. We give the needed modification.

Classify the paired triangular discs as in [E] into first size $>J$, first size $\le J$ but second size $>J$, or both sizes $\le J$. For each triangle of the last class, simultaneous survival requires one of the following:

* a label in that second interior repeats within it or hits the first diagram;
* a label from anywhere in the free positions of the second diagram hits that first interior.

This is precisely the cheaper-exchange argument in [E], since the first interiors in question have no repeated names anywhere in the first diagram. For any fixed $z$ triangles in this last class, at least $\lceil z/2\rceil$ distinct free positions are required to witness the conditions, a position serving at most once by its location and once by its value. Expose the positions in a fixed order, assigning a within-interior repetition to the later occurrence. The sum of conditional bounds for a position to witness **any** of these requirements is at most
$$
                   z J\frac{k_1+3+J}{n}+o_2\frac{zJ}{n}
                          \le n^{-1/2+o(1)}.                       \tag{9}
$$
Indeed the first kind concerns only $zJ$ candidate positions; for the second there are only $zJ$ target names. Here $z\le L^2$. These bounds are deterministic per position, so multiplying along subsets gives an upper bound $n^{-z/6}$ on the fraction of assignments, for $z>0$.

We now sum the second sizes **inside** the completion count, before using a supremum. At a fixed first interface the red list fixes $s$. Equations (7) and the second boundary data fix $y$, independently of any white interior counts. At each choice of those counts the sum $o_2$ determines the only possible $k_2=y+o_2$. Thus after taking out $\Gamma^{o_2}$, and summing the polynomial weights $(z'+1)^{-5/2}$ of the individual pieces as in [E, (10) and §6], there is **no factor $|\mathcal K|$**. More explicitly one sums over all vectors of white interior counts, keeping only totals for which $y+o_2\in\mathcal K$; replace $k_2$ in the numerator of (8) by $\max\mathcal K$, use the uniform $e^{-xy/\sqrt n}=n^{-Ax+o(1)}$, and drop the restriction on totals after applying (9). The tail for every paired disc of second size $>J$ still saves $O(J^{-3/2})$. With the first choices saving $O(L^{-2})$ for each first size $>J$, the full unmarked factorial sum costs at most
$$
           L^{O(1)}\exp\big(C A L(L^{-2}+J^{-3/2}+n^{-1/6})\big).
$$
The first avoidance bound $O(U_0)$, [E, (16)], applies even conditional on both occurrences. Therefore after normalization the contribution has upper bound
$$
              n^{1/2+5/4-Ax+AB+o(1)}/|\mathcal K|=o(1).
$$
The diagonal is negligible by (6). This proves the upper half of (1).

## 6. A local shield at the outer triangle

A second moment at a single boundary does not by itself give simultaneous edge-injective maps. We need a supply of discs avoiding an adversarial set of forbidden edges. There is a particular obstacle: the two discs can agree on a whole small triangulation linking one edge of the cap to a single new vertex. We prevent this by restricting the shape near the cap.

Call a cap **shielded** if whenever it lies on the smaller side of a simple cycle of length three or four, that side is just the cap or the cap and a single adjacent face, respectively. For ties one may test both sides.

**Lemma 5.** For every sufficiently large $K\asymp\sqrt n L$ there is a $k\in[K,K+C]$ for an absolute constant $C$, with a positive constant fraction of the $a_k$ shapes meeting all shape conditions of §5, with shielded cap and with only $L^{O(1)}$ cycles of lengths at most nine containing the cap on their smaller sides.

**Proof.** Start at size $K$. By the counting argument of [E, §3] one may require, still with probability $27/64+o(1)$, the following:

* degree at most $L^2/20$, all proper cells of size at most $K^{4/5}/(100L)$ and at most $K/(2L^2)$ cells of size $>J/2$;
* at every simple cycle of length at most $\sqrt L$, one side with at most $K^{4/5}/(10L)$ faces.

Indeed the same estimates lose at most powers of $L$ in the vanishing errors. For fixed $3\le d\le9$ the chance of a simple $d$-cycle with cap on its smaller side and that side having more than $M$ faces is $O_d(M^{-1/2})$. As in [E, §3], cut at the cycle and mark the cap on a side of $s$ internal vertices; this gives the tail sum of $O_d((s+1)^{-3/2})$. Fix a large absolute $M$ so that excluding all these events leaves a positive constant fraction.

Modify only a bounded dual neighbourhood of the cap, as follows. Mark all edges of faces at dual distance at most $M+5$ from it. Bisect every marked edge. In every affected face other than the cap add a new centre and join it to all the vertices on the subdivided boundary, including the midpoints. On faces with all edges marked this is the barycentric subdivision.

The cap opening is now a six-cycle; index its vertices modulo six, the original ones at $0,2,4$. Put four more six-cycles concentrically inside. Between successive six-cycles triangulate the annulus by joining each inner vertex $i$ to the outer vertices $i,i+1$ and using the resulting triangles. At the centre put a new ordered cap with vertices indexed $0,2,4$. Join its vertex $i$ to the innermost six-cycle at $i-1,i,i+1$. The three sectors at the cap vertices and three triangles on the cap edges give the desired patch. Each noncap edge in the collar changes the angular index by at most one, and a cap edge by two.

Here are details verifying that no unwanted shortcut has been created. Map the new sphere simplicially to the old one. Old vertices are unchanged, midpoints go to an endpoint and new face centres to any original vertex of their face. On the old cap choose the midpoint following $2j$ to go to $2j$; use this same assignment at each six-cycle, with the new cap mapping bijectively to the old one. Over each old face exactly one new face maps nondegenerately: outside the collar it uses the side opposite the chosen vertex, and inside the collar it is the new cap. The others collapse. Thus a face set projects as a mod-two chain, losing at most a bounded number of faces, and cap membership is preserved.

Project the boundary of a side of any new simple cycle of length at most $\sqrt L$. It gives an even graph of no greater length. Decompose it into simple cycles and sum the old small sides modulo two. The result or its complement is the projected chain. Thus one new side has at most $O(1)+\sqrt L K^{4/5}/(10L)$ faces. If the cap lies on the smaller side for a cycle of length at most nine, some old small side in the decomposition contains the old cap. It has at most $M$ faces, so all its edges are in the protected zone by dual connectivity of a disc. A new edge projecting to any such edge belongs to a subdivided incident face or to the collar. There are boundedly many possibilities for that edge. The new degree is at most $L^2$, since degrees at old vertices increase by at most a constant factor, with a bounded extra cost at the cap. Tracing the rest gives $L^{O(1)}$ choices of the cycle.

Suppose the new cycle has length at most four and contains the cap on its smaller side. The projected even graph is nonempty by the preceding chain argument. It must be a single triangle or quadrilateral. Hence all but at most one new edge project nondegenerately onto this old cycle. They lie in the collar or in the fully barycentric region, with all neighbouring faces of the relevant old faces also fully subdivided. A possible collapsed edge lies there too: it has an endpoint other than an old vertex, which is either a face centre, a midpoint or a vertex inside the collar; all faces incident to that new vertex are still in the protected patch.

We classify the short cycles there.

* In the barycentric region, three pairwise incident simplices of distinct ranks form a flag and hence a face. A four-cycle with a chord splits into two such faces. A chordless four-cycle in a barycentric subdivision must alternate two incomparable lower simplices and two incomparable upper ones, since a monotone two-step chain gives a chord. Its lower ones can only be two vertices and its upper ones the two incident triangles of their common edge. It bounds the four triangles about the midpoint. None of these small sides contains the new cap. This argument also applies on the outside of the six-cycle opening: the original cap two-simplex has no face centre there, and no other pair of incident triangles is missing its common midpoint.
* A cycle using edges strictly on both sides of the opening has an excursion of length at least two on each side, by absence of chords of the opening on either side. With only four edges both excursions have length two. The inner one joins consecutive vertices of the opening by the annular construction. The common chord then splits off an outer flag and one collar triangle, not containing the cap.
* A cycle entirely in the collar, including the new cap, must surround the cap to have it on the smaller side: the other side towards the old exterior has unbounded size. Around the centre it has winding number of absolute value one. For example, draw the concentric regular polygons, taking the centre in the open cap. A three-cycle thus uses all three cap edges, and a four-cycle uses at least two. The only possible fourth vertex completing two cap edges to a simple quadrilateral is the intervening odd-indexed neighbour of the other two cap vertices.

This proves the shield condition. Any proper three-cycle now has the side *away* from the cap small, so the cell size condition holds. All but $L^{O(1)}$ new three-cycles use only unaffected edges. At those the size changes by at most a constant by the chain projection. Hence the cell count cutoff holds as well.

Finally the number of new vertices is bounded absolutely: the face-dual has degree three. In the new dual all changed faces are connected to the new cap within bounded distance through changed faces. An inverse can mark them in boundedly many ways, recording the old triangulation on their bounded boundary with all needed vertex identifications and the ordered old cap, also at bounded cost. Therefore the map has bounded multiplicity. Some size in the indicated interval gives the conclusion by (2). $\square$

## 7. A robust supply at a typical boundary

For a boundary $T$ call an edge a spoke if it has just one endpoint in $T$, and an interior edge in labels if it has neither. These terms are only about labels. Call $T$ **robust** if for every graph $F'$ with at most $\sqrt n\,L^2$ edges and maximum degree at most $L^3$, containing none of its three boundary edges, it admits an edge-injective disc avoiding all edges of $F'$ and satisfying the conditions of §5, at a common size $k$ specified below.

**Lemma 6.** At each fixed $x>B$, one can take $k\asymp_x\sqrt n L$ such that the fraction of nonrobust three-cycles tends to zero in probability.

**Proof.** Take $A(x-B)>5$, $K=\lfloor A\sqrt n L\rfloor$, and use the size and shapes of Lemma 5. Restrict [E, Lemma 3] to those shapes. Its exceptional fraction is $o(1)$ among all choices, so we retain a positive fraction with the same uniform alternative cost and avoidance bounds. The resulting successful family at a fixed triangle has size $Z$ with
$$
      \mathbb E Z\asymp M_k e^{-Bk/\sqrt n}=n^{A(x-B)-7/4+o(1)},
      \qquad Z/\mathbb E Z\longrightarrow1\quad\text{in probability}. \tag{10}
$$
This is exactly [E, §§3–6] at one size: its small-red estimates and diagonal and small-white savings require only this constant fraction. One may choose the costs separately at each boundary.

For ordered pairs of successes at this boundary, let $V$ count pairs sharing at least one spoke and $W$ count pairs sharing at least one interior edge in labels. Both count pairs, not edge multiplicities. We claim
$$
          \frac{\mathbb E V}{(\mathbb E Z)^2}\le n^{-1/2+o(1)},
         \qquad
          \frac{\mathbb E W}{(\mathbb E Z)^2}\le n^{-1+o(1)}.          \tag{11}
$$
We check the refinement of the pair argument explicitly. Discard the diagonal, the truncated tails of [E, (11)] and all small-white pairs. Their contribution is $o(n^{-1})$ by (10), sufficiently large fixed truncation and the bound $n^{7/4-A(x-B)+o(1)}$ of [E, §6].

When $s=0$ the uniform two-list avoidance bound in [E, §5] cancels the normalization, except for a superpolynomially small tail with more than $J$ extra collisions. Given a first diagram and a second shape, independent naming of the second interior gives expected overlap $O(L^4/n)$ on spokes by the degree bound and $O(k^2/n^2)$ on interior edges. These estimates may be used in full before restricting to the valid names.

For $s>0$ small red, retain (7)–(8), with both sizes equal. For later use note the following refinements.

1. After truncation $h\le L^2$, the circle merger cost is $r_2^{2\ell}\le L^{O(\ell)}$, rather than $O(k^{2\ell})$, so (8) saves an extra $n^{-\ell+o(1)}$ for bounded $\ell$. The small-red localization of [E, §5] permits a further truncation $h=O(1)$ with cost $o(n^{-3})$, increasing this bound if necessary: all but boundedly many triangle components have choices among $O(k^{4/5}L^{O(1)})$ positions instead of $O(k)$, giving a factor $n^{-1/10+o(1)}$ per such component. A bounded interface need **not** bound $v_i$, which is why we count intersecting pairs, not the total number of common edges.
2. With $R+t\le2$ there is a saving $n^{-1/2+o(1)}$ beyond (8). Some cycle of the small-side decomposition of $H_1$ encloses the cap on its small side, by the mod-two argument of [E, (13)]. A component of $H_1$ has length at most $3+3u+q\le9$. Thus that cycle has only $L^{O(1)}$ choices by Lemma 5. Start its component at a known edge and trace the rest at cost $L^{O(1)}$, replacing one $O(k)$ starting-position factor in [E, (9)]. If it is itself a triangle component it must be the cap boundary by the shield and is unmarked; in particular it has not already received the marked saving. If a nontriangular component contains it, that component always had an initial position factor. The bounded number of designations does not matter.

The two-list avoidance again cancels the normalization. For $R+t\ge3$ the power in (8) is already at most $-1$; for $R+t=2$ use refinement 2. As in [E, §5], $q=\ell=0$ is impossible in small red with $s>0$. Thus it remains to handle $R+t=1$, $u=t=0$, $q+\ell=1$. For $\ell=1$ refinement 1 suffices. For $q=1$ refinement 2 gives the claimed bound for $V$; we must still check $W$.

In this last case $b=3h+1$, so $H_1$ consists of triangles and one quadrilateral, $r_1=r_2=h$, and $\ell=0$. The four vertices of the quadrilateral have distinct names, since opposite repeats would repeat edges. Its names are different from all the other mixed names, since triangle components are unmarked. Thus all mixed positions have distinct names. Every red vertex with complete red link in the first diagram persists as a separate red vertex of the second, even at a name occurring also at a mixed position. Therefore $v_1\le v_2$ and (7) gives $\ell_1=0$. All first white pieces are discs, each bounded by an entire interface component. Their sides are the sides away from the cap. No triangular one can bound the entire original disc since $s>0$, so their small sides are white. The quadrilateral must enclose the cap on its small side. By the shield that side consists of the cap and one adjacent face. The other side is a single white disc; therefore $s=1$ and there are no other components.

The sole shared face has two boundary labels and a third label $z$ outside the boundary. Hence **no** common interior edge in labels is forced. In the count of second completions there is only one prescribed position with an interior name, namely $z$. An edge at this position and a free one hits an interior edge of the first diagram with probability $O(L^2/n)$ under independent naming, and there are at most $L^2$ such edges. All free-free edges together cost $O(k^2/n^2)$. This extra fraction can be applied before restricting names and using the uniform avoidance estimate. It is more than sufficient for $W$. This proves (11).

With probability tending to one, (10)–(11) give
$$
                         V/Z^2\le n^{-1/3},\qquad W/Z^2\le n^{-2/3}.
$$
For a forbidden graph as in the definition, at most $3L^3$ of its edges are spokes. If at least half the successes meet a forbidden spoke, assign one such witness to each. Two independent uniform successes then share a spoke with probability at least $1/(12L^3)$ by Cauchy–Schwarz. If at least half meet a forbidden interior edge, similarly the probability of a common interior edge is at least $1/(4\sqrt n\,L^2)$. Both contradict the displayed bounds. Thus a success avoiding the whole graph exists, simultaneously for every allowed forbidden graph. The fixed-boundary conclusion gives the asserted fraction by exchangeability and Markov. $\square$

## 8. Simultaneous gluing

We prove a deterministic implication on a high-probability event of the random face set. In particular the choice of the robust triples need not be independent of that set. Use $p\ge c_0/\sqrt n$ for a fixed $0<c_0<c_*$, and set $\lambda=c_0/20$.

With probability tending to one the following properties hold.

* Every edge has at least $2\lambda\sqrt n$ vertices completing it to a present triangle.
* In every vertex link, any two disjoint sets of at least $\lambda\sqrt n/4$ vertices have at least $c n$ common neighbours, for a fixed $c>0$. By a common neighbour we mean a vertex adjacent to some member of each set. It suffices to check sets of the smallest allowed size. Each outside vertex then works independently with probability bounded below, and there are $\exp(O(\sqrt n L))$ choices in a link.
* Put $U=[n]\setminus H$ for any $|H|\le n/10$ and let $Q$ be any graph on $U$ of maximum degree at most $n/4$. For a pair $a b$ in $[n]$, count the vertices $w\in U\setminus\{a,b\}$ with $abw$ present and neither $aw$ nor $bw$ in $Q$ (edges meeting $H$ are automatically outside $Q$). The number of pairs with fewer than $\lambda\sqrt n$ such choices is at most
$$
         C\bigg(\log\binom n{|H|}+ (|Q|+1)L\bigg)/\sqrt n,             \tag{12}
$$
where $|Q|$ counts edges and $C$ is an absolute constant for fixed $c_0$.

The first two statements use binomial lower tails. For the third, every tested pair has at least $n/3$ eligible vertices before checking the faces. For $m$ pairs there are at least $mn/9$ distinct eligible triples since a triple is counted at most three times. If all pairs are deficient, fewer than $m\lambda\sqrt n$ of these triples are present; this costs $\exp(-\Omega(m\sqrt n))$ by a lower tail. Sum over $H,Q$ and the list of $m$ pairs using at most $\binom n{|H|} n^{2|Q|+2m}$ choices. With $C$ large this proves (12), summing over all three sizes as well.

Call an edge initially good if at most $10^{-5}n$ possible third vertices give nonrobust triples. By Lemma 6 all but $o(n^2)$ edges are initially good with high probability. In what follows work on such outcomes, with all $o$ bounds interpreted along outcomes where the bad fraction tends to zero. Take $H$ to be the vertices incident with at least $n/4$ initially bad edges. Then $|H|=o(n)$ and on $U$ the graph $Q_0$ of initially bad edges has maximum degree less than $n/4$. Starting at $Q_0$, let $Q_{i+1}$ consist of those edges in $Q_i$ deficient for $U,Q_i$ in (12). Thus an edge removed at this round has at least $\lambda\sqrt n$ present substitutions through $U$ using only pairs outside $Q_i$. Since $\log\binom n{|H|}=o(n)$, four applications give
$$
                   |Q_4|=o(\sqrt n)+O(n^2(L/\sqrt n)^4)=o(\sqrt n).
$$

Call a pair from $H$ to $U$ usable if nondeficient for $U,Q_4$. All but $o(\sqrt n)$ such pairs are usable by (12). A pair in $H$ is usable if it has at least $\lambda\sqrt n/2$ present substitutions via $U$ with both new pairs usable. All but $o(\sqrt n)$ pairs in $H$ are usable as well, by the same bound and discarding the exceptional mixed pairs. In $U$ use precisely the pairs outside $Q_4$. There are therefore only $o(\sqrt n)$ unusable pairs altogether.

Start from an arbitrary three-cycle and expand its boundary in the following steps, using new distinct vertices each time. The number ever required before attaching the robust discs is bounded by an absolute constant.

1. Replace each of its three edges by a path of length two across a present face using two usable pairs. This is possible by the first random property and the total exceptional bound. Replace every resulting $H$–$H$ edge by a usable mixed pair path of length two via $U$ across a present face.
2. No two remaining $H$ vertices are consecutive. At each such vertex $v$ with current neighbours $a,b\in U$, replace the corner $a,v,b$ by a path of length four in $U$, using edges outside $Q_4$, and attach the four triangles of its fan at $v$. Indeed in the link of $v$ there are at least $\lambda\sqrt n$ choices of the first neighbour of $a$ in $U$ with the required edge condition, and similarly at $b$. Take disjoint subsets of size $\lceil\lambda\sqrt n/4\rceil$ avoiding all used names. They have $\Omega(n)$ common neighbours; choose one in $U$ avoiding used names, the two subsets and **every endpoint** of $Q_4$. This gives the path with three fresh vertices.
3. On the resulting polygon in $U$ go backwards through the four rounds, replacing each edge in $Q_i\setminus Q_{i+1}$ by a path of length two across a present face through $U$ outside $Q_i$, for $i=3,2,1,0$. The final polygon has initially good edges only. Its length is at most $12\cdot2\cdot16=384$. Pick a single fresh cone vertex giving a robust triple on each of its sides; the excluded set has size at most $384\cdot10^{-5}n+O(1)$.

These operations describe a triangulated disc with distinct vertex labels, the last cone faces being placeholders. Indeed one can start from the final cone and reverse the steps, attaching fans and triangles along the corresponding arcs, with no extra identifications. The initial forward expansion uses fresh vertices at every step; a one-edge replacement never reintroduces the old edge, and a corner replacement removes its middle vertex from the polygon for good. For each placeholder use a robust disc in turn, forbidding all edges of the template and of already inserted discs other than its own three boundary edges. There are $O(k)$ forbidden edges of maximum degree $O(L^2)$ since there are boundedly many discs, each name used at most twice in each. These fit the limits of Lemma 6. In the abstract disc use fresh interior **vertices**, irrespective of their assigned names. Thus every edge is mapped injectively and the glued disc has size $O_x(\sqrt n L)$. This works for every initial three-cycle under the same event and proves Theorem 1. $\square$
