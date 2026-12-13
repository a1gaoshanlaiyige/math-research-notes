# A noncomputable rate function
## Logarithmic reuse in a random triangular filling

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 在完全图上随机贴三角形。一个三角圈可以用一张盘来填，盘上不同的面允许落到同一张三角形上。限制「至多重用 $j$ 张面」与限制「总共多用至多 $j$ 次」有什么不同？当 $j$ 在对数尺度上增长，存在分歧的概率有一个分段线性的幂指数。任意有界区间上只需有限多条有理直线，第一段甚至显式。然而把自变量限制到正整数，连统一算到误差一都足以判定停机问题。这里有两处容易把有限误当成可计算：同一支撑可能另有更省的填法，而在随机环境中，还要排除借用外面的三角形走捷径。前者靠同时在每个替换盘中穿一个最省的孔，后者靠沿着同一条外圈增加支撑必有半阶损失。

## 1. The law

Put $c_*=\sqrt{27/256}$, fix $0<c<c_*$, and set $\xi=\log(c_*/c)>0$. All logarithms are natural. Take the complete graph on $[n]$ and include each unordered triple independently as a face with probability $p=c/\sqrt n$. Alternatively choose exactly $\lfloor p\binom n3\rfloor$ faces uniformly.

Count triangular circuits $T$ without ordering. A filling is a simplicial triangulation of a disc with this three-edge boundary, its vertices named in $[n]$, each triangle mapped nondegenerately onto a present face. Names can repeat; a single triangle is allowed. For the numbers $a_f$ of uses of faces, put
$$
 K=\#\{f:a_f>0\},\quad A=\sum_f a_f,\quad
 s=\#\{f:a_f\ge2\},\quad r=A-K=\sum_f(a_f-1)_+.
$$
Let $D_j$ be the set of $T$ having a filling with $s\le j$ but **none** with $r\le j$. These are two existence tests, with no price cutoff. In particular we are not comparing two costs of some predetermined least-area filling.

**Theorem 1.** There is a single function $R:[0,\infty)\to[1/2,\infty)$ with the following property in both models. For integers $j\to\infty$ with $x_n=\xi j/\log n$ in a fixed compact interval,
$$
 (\log n)^{-C}n^{-R(x_n)}
 \ \le\ \Pr(D_j\ne\varnothing)
 \ \le\ \mathbb E|D_j|
 \ \le\ (\log n)^C n^{-R(x_n)} .                                  \tag{1}
$$
The constants can depend on $c$ and the interval. The function is continuous, strictly increasing, concave, unbounded, and piecewise affine. On each compact interval it is the minimum of finitely many lines with half-integral intercepts and positive rational slopes. In particular it takes rational values on rational arguments. For some $\epsilon>0$,
$$
 R(x)=\tfrac12+x/3\quad(0\le x\le 3/2+\epsilon).
$$
It has infinitely many breakpoints and is $O(\log(2+x))$.

**Theorem 2.** On rational inputs $R$ is upper semicomputable and is computable exactly with a halting oracle. In the other direction **any** oracle giving $R(l)$ to additive error one at positive integers $l$ computes the halting problem. In fact:

* There is no unbounded lower semicomputable minorant of the integer sequence.
* For every computable nondecreasing sequence of integers tending to infinity, $R(l)$ is eventually smaller than that sequence.

The distinction between local finiteness and an effective truncation is essential. The proof of (1) is in §§2–4. The reduction in §5 uses a separate, direct bound, not the ability to recognize an optimizing topological type. §6 proves the upper computability bound and the statements on slow growth. §7 gives a finite-size counterpart: the rational probabilities themselves can encode the halting problem even on a sequence in the explicit first phase of (1).

## 2. Finite topological data, with no decision assumption

A filling is irredundant if one cannot decrease at least one face multiplicity while weakly decreasing all, **including zeros**. Its list of distinct required faces at its $T$ is called a record. Descent always terminates, and preserves either upper budget bound. A nonbare irredundant filling does not use the face $T$.

We use the elementary multiplicity convention of [A rank charge, §3][R]. In the fundamental group of a graph, a word expression of the circuit as a product of conjugates of triangular relators and their inverses gives a filling with at most the specified number of occurrences of each face. For clarity, lay out the relator discs with their conjugating paths in the given order, freely folding cancelling boundary steps as in the planar van Kampen construction. One may use the graph itself for paths (or first expand the tree paths of a based graph presentation). Graph-valued regions add no relators. In a planar diagram of least area subject to the individual bounds, edges cannot be loops since they map to edges of a simple graph. Two parallel edges with the same ends would enclose a lens: erase its interior and identify its two sides, which map to the same edge, retaining the outside. The outside walk is a simple triangle, so the bounded lens has no exterior excursion and this surgery keeps that walk. There is at least one face inside. Nor can there be a cut or dangling excursion on the outer walk. Thus the planar disc has a simplicial triangulation; two faces with the same three actual source vertices would already close a sphere. Conversely cutting paths to interior points in the faces of a disc gives just such a product. In a simplicial map collapsed faces can always be ignored in this direction: they map into the graph. In particular nullhomotopy of a triangular circuit in a simplicial two-complex is equivalent to fillability in our convention, by the graph presentation of its fundamental group.

Write $\mu(X)=v(X)-|X|/2$ for a list of triangles with only its incident vertices counted. For a nonbare record $X$ add the outside face as a cap. Normalize by splitting each vertex according to the components of its link, obtaining $Y$. Write
$$
 w=v(Y)-v(X),\quad d=(K+5)/2-v(Y),\quad b=d-5/2.
$$
Thus $\mu(Y)=2-d$ and $\mu(X)=-b-w$. Edges and faces project bijectively. Any alternative filling using only $X$, even a proper sublist, lifts on adding the cap: each vertex link of the source sphere has connected image in the target link. The boundary lifts to the specified cap. Conversely a filling upstairs projects back. Consequently the lifted record is still irredundant, with the same prices, and we can use distinct names on $Y$.

We recall the deterministic part of [A third Brownian family, §2, (8)][T] and [When a third use is forced, §§1–2][F].

* The normalized complex has connected links and connected face adjacency across edges. Every edge has degree at least two. At an ordinary edge (degree two), the two actual multiplicities in the irredundant capped diagram coincide: immediate face cancellation is forbidden.
* The graph $\Gamma$ of the remaining edges has at most $18d$ edges, and the sum of their degrees is at most $54d$. Cutting on these edges and separating fans gives compact connected surface pieces of capped Euler genus at most one. Each has boundary when $\Gamma$ is nonempty. The pieces are precisely the components of face adjacency across ordinary edges. With no branch edges all multiplicities are one.
* If any face is used at least three times then $b\ge1/2$. In case $b=1/2$ the three possibilities are the types I, II, III of [F, Theorem 1][F]. The lists of uses, with the marked piece first, are respectively $(1,3),(1,2,4),(1,2,3)$. In those types the counts are attained simultaneously and required individually as lower bounds for every filling on the same list.

Use only **realized** schemes: take a normalized record with some face used at least three times, retaining the graph, the surface pieces with all boundary identifications to the graph, and the choice of marked piece containing the cap. One can label the graph and pieces and keep cyclic rim words with directions, using induced boundary directions for an oriented piece, and the attaching data up to boundary-parametrized homeomorphism. There are no additional isolated gluings: the visits glued at a vertex off the branch graph are already connected through ordinary edges, by connected links. Only the interior position of a point in the cap, not the location of its three sides, will matter.

There are finitely many schemes for bounded $b$. Even an **ambient** finite list is effective: enumerate the bounded graphs, words of total length at most $54d$ recording every rim edge, their grouping into pieces, the two allowed surface types and the mark. One may keep repetitions and all orientation choices; classification of compact surfaces with boundary gives the required finite descriptions. The number $b$ itself can be read from this data since
$$
 \mu(Y)=\chi(Y)-\tfrac12\sum_{e\in\Gamma}(\deg_Y e-2),\qquad
 \chi(Y)=\chi(\Gamma)+\sum_i\chi(S_i),
$$
where $S_i$ are the pieces. This does **not** assert that we can decide which descriptions are realized.

### All competitors on one list

Index the pieces by $0,1,\ldots,h$, with $0$ marked. Remove one interior point of each piece, the first one in the cap. In the fundamental group of this punctured space let $p_i$ denote the meridian, up to inversion and conjugacy. Define $M$ to be the set of nonnegative integer vectors $(m_1,\ldots,m_h)$ for which $p_0$ is a product of conjugates of $p_i^{\pm1}$, $m_i$ factors of type $i$ for each $i>0$. This makes sense independent of the chosen positions of the punctures by moving the points within the pieces. In particular it is a property of the scheme.

Here is a useful graph model. In each piece glue its triangles only along the ordinary edges of a spanning tree in their dual adjacency. The result before the other identifications is a polygonal disc: start with one triangle and at each step attach one along a boundary edge with a fresh third vertex. The remaining identifications are all on the boundary. A once-punctured polygon retracts to that boundary fixing it pointwise, so the punctured space retracts to a graph. This works also for nonorientable pieces and for pieces with more than one rim. Each meridian becomes the word of the polygon boundary, not just one of the rim words.

Let $f_i$ be the number of faces in piece $i$ before omitting the cap. Then the **minimum excess** for the given circuit on this list, allowing omissions, is exactly
$$
             r_{\min}(X,T)=\min_{m\in M}\sum_{i=1}^h f_i(m_i-1)_+ .    \tag{2}
$$
To prove the upper bound, read a meridian expression in the retract graph and then in the full edge graph. Each polygon boundary is a product of conjugates of its triangles, once each, by the tree construction. Isolate the cap in the first polygon. The graph convention gives a filling using at most one of each other marked-piece face and at most $m_i$ of each face of piece $i$.

For the converse lift the alternative disc with its cap. In each unmarked piece choose a point in the interior of a triangle of **least** multiplicity, possibly zero. In the marked piece choose a point inside the cap, with one preimage. Puncture the source sphere at all the preimages. The fundamental relation of a punctured sphere, read by cutting paths to the holes, gives a vector in $M$ with precisely these least multiplicities. Each preimage contributes one meridian or its inverse. For this vector the actual excess is at least the displayed sum in (2). In the marked piece the cost on the right is zero, and across its ordinary edges even a competing filling has the same parity of counts, by the binary sphere cycle. In particular all marked-piece faces are used at least once. This proves (2).

In any realization the actual irredundant multiplicity vector is constant per piece, one in the first piece and a positive vector in $M$ on the others. It is minimal in $M$ in the coordinatewise order: an improvement would give a cheaper diagram by the upper-bound construction. Conversely any such minimal positive vector is attained with exactly those multiplicities and is irredundant. Indeed a saving in any of its unmarked faces would decrease the least multiplicity there; the marked piece is protected by parity. These statements hold as well after subdividing a face of a nonmarked piece by an arbitrary triangular disc with fresh interior names. This changes neither the scheme nor the punctured-space test. In particular such subdivisions always give records.

## 3. A max-min over the pieces

For a realized scheme $\sigma$ set
$$
 \theta_\sigma =
 \max_{\alpha_i\ge0,\ \sum_{i=1}^h\alpha_i=1}
       \ \min_{m\in M}\sum_{i=1}^h\alpha_i(m_i-1)_+ .
                                                                    \tag{3}
$$
Here $h\ge1$ by the third use. The coordinatewise minimal members of $M$ are finite by Dickson's lemma: an infinite sequence of nonnegative integers has a nondecreasing infinite subsequence, and iterating coordinate by coordinate rules out infinite antichains. Descent places a minimal member below each member. Thus (3) is a finite rational linear program (maximize a common lower bound for finitely many linear forms), attained at rational weights. **No bound for the entries of the minimal vectors is being assumed.** By (2), using weights proportional to $f_i$ for $i>0$,
$$
             r_{\min}(X,T)\le\theta_\sigma\sum_{i=1}^h f_i
                                \le\theta_\sigma K .                \tag{4}
$$

Define
$$
       R(x)=\inf_{\sigma:\ \theta_\sigma>1}
                           \left(b_\sigma+x/\theta_\sigma\right).   \tag{5}
$$
At $b=1/2$, the three types give respectively $2,3,2$ for $\theta$: the attained and necessary counts apply to (2), or one may concentrate the weight on a face class whose count is largest. In fact if a meridian expression undercut any of the individual bounds the polygon construction would contradict [F]. Type II exists. Thus on $[0,L]$ we need only $b\le1/2+L/3$, with a finite list by §2. This proves attainment, continuity, concavity, strict increase and the asserted rationality. Strict increase follows by using a minimizing line at the larger argument. All other levels have $b\ge1$ and positive slope, so the initial line remains optimal slightly beyond $3/2$ by finiteness on $[0,2]$. The same finiteness for any bounded intercept gives $R(x)\to\infty$.

For a concrete family, wedge $q\ge2$ triangular loops at one vertex and attach discs with words
$$
      x_1^2,\quad x_i^{-1}x_{i+1}^2\ (1\le i<q),\quad x_q.
$$
Use one cap in the first disc. On each long word put a private inner ring with one vertex per rim step, join it to the rim as in §5 below, and cone the ring. The last disc may be a single face. The edges in the graph have degree three. The links are connected: the two directions of each loop meet through a double passage, and successive loops are joined by a mixed passage. The Euler characteristic is $1-q+(q+1)=2$, so $b=3q/2-5/2$. The signed sphere boundary equations force absolute coefficients $1,2,\ldots,2^q$ on the successive discs (successive powers of two). Substitution of the words attains them, by the graph convention, giving an irredundant witness. Hence $\theta=2^q-1$. Taking $q$ of order $\log(2+x)$ proves the logarithmic upper bound. Unboundedness and sublinearity force infinitely many breakpoints.

## 4. Counting, including outside shortcuts

We give the probability argument in some detail. In particular the individual realization used to generate a positive term of the lower envelope need not be effectively found as a function of the test interval.

### Counting inputs

Charge $p$ per distinct required face, not per use. This bounds probabilities also in uniform order, including conditional probabilities for the additional faces after forcing a list $Q$ of old faces. Indeed the conditional probability of $l$ prescribed new faces is $(M_0-|Q|)_l/(N-|Q|)_l\le p^l$ for $N=\binom n3$, $M_0=\lfloor pN\rfloor$, with falling factorials. For $|Q|+l=O(\log n)$ the ratio is $(1+o(1))p^l$ uniformly.

We spell out the consequences of [T, §§2–3][T] used here. Take $j=O(\log n)$.

1. At any prescribed $K,d,w$ the charge summed over all circuits and nonbare records is at most
   $$
       n^{5/2-d-w}\,(C(K+1))^{C(d+w+1)} e^{-\xi K}.                  \tag{6}
   $$
   This is [T, (9)][T] with the exact tilt in the $K$ distinct faces.
2. Given any $B>0$ one can discard, at total charge $O(n^{-B})$, the records for the $s\le j$ test with either $K>C_0\log n$ or $d+w>D_0$. Here $C_0,D_0$ are sufficiently large fixed constants. For the first cut use the raw estimate in [T, §2, Long records][T]. With $s$ repeated images its sum at fixed $K,T,s$ is bounded by
   $$
    C n^{-1/2}(K+1)^{-5/2}e^{-\xi K}
               \sum_{g\ge h\ge0}\binom{C K}{h}(s+2)^{C g}n^{-g}
    \ \le\ C' n^{-1/2}(K+1)^{-5/2}e^{-\xi K+C' K n^{-3/4}},
   $$
   where $g$ runs over half-integers and $h$ over integers. This sums since $(j+2)^C\le n^{1/4}$ eventually. The ordinary disc count also suffices for $s=0$. Sum over $K>C_0\log n$, $T$ and $s$. For the second cut in the remaining range use the geometric suppression in $d+w$ in (6). The same cuts apply to $r\le j$, since $s\le r$.
3. For **any fixed list** $Q$ of $O(\log n)$ old faces with bounded $\beta(Q)=\dim H_2(Q;\mathbb F_2)$, conditional on its presence, the following sums of charges for retained records hold:
   $$
    \begin{array}{ll}
     \text{arbitrary circuit, at least one common required face:}
                                  &(\log n)^{O(1)},\\
     \text{specified circuit on old names, at least one new face:}
                                  &n^{-1/2}(\log n)^{O(1)}.
    \end{array}                                                     \tag{7}
   $$
   These are upper bounds. For the first use [T, (13)][T] with the cap white, even if all requirements are old; for the second colour the cap red, which raises the binary dimension by at most one. A new bare face costs $p$ and an old bare choice on a free circuit has $O(|Q|)$ possibilities. To check the logarithmic substitution explicitly, the encoding before [T, (13)][T] with size bound $L=C'\log n$ costs
   $2^{\beta(Q)} L^{O(m+t+1)} n^\Delta$
   per choice of the numerical parameters, where $m$ is the number of mixed edges and $t$ counts old or repeated name hits away from the red faces. Its white-face tilt is at most one. By [T, (11)][T], $\Delta$ is at most $0$ or $-1/2$ respectively, and also at most $O(D_0+1)-(m+t)/6$. Summing beyond a fixed bound on $m+t$ is therefore geometric. This proves the asserted uniformity; no property of the triangulation of a particular old patch enters (7).

### Upper bound

An exceptional circuit has an irredundant $s\le j$ witness with at least one third use, since otherwise $r=s$. Even on that witness's own list the minimum excess exceeds $j$. By (4), $K>j/\theta_\sigma$. If $\theta_\sigma\le1$ this gives at least the suppression $n^{-1/2-x_n}$ from the name power and tilt in (6). Otherwise
$$
                n^{5/2-d-w}e^{-\xi K}\le n^{-b_\sigma-x_n/\theta_\sigma}
                                           \le n^{-R(x_n)}.
$$
Sum (6) after the cuts with $B>2+\sup R(x_n)$; only polylogarithmic factors remain.

### A planting lemma

Start with **any fixed** finite list $X_0$ of faces at a circuit $T$, using only the incident vertices, with $\mu(X_0)=-b<0$. Replace any of the old triangles by triangular discs with prescribed numbers $u_a$ of interior vertices, keeping the old boundary edges. Use disjoint fresh names for all new vertices, and use distinct names on the old vertices. The sizes may depend on $n$; $u_a=0$ means no change. Suppose for every such replacement the list $Q$ of
$$
                    K=|X_0|+2\sum_a u_a=O(\log n)
$$
triangles is a record at $T$, admits $s\le j$, but admits no $r\le j$ filling of $T$ using only $Q$. Then
$$
          \Pr(D_j\ne\varnothing)\ \ge\
                  n^{-b} e^{-\xi K}(\log n)^{-C}.                  \tag{8}
$$
The constants may depend on the seed and the fixed upper bound for $K/\log n$.

Indeed $\mu(Q)=-b$, and the old dimension $\beta(Q)$ is constant since the replacements are homeomorphisms relative to the old boundaries. Let $Z$ count distinct named pairs $(T,Q)$ obtained this way that are present. For a disc with fixed rim the number of choices on $u$ specified distinct interior names is $u!\,t_u$, where
$$
    t_u=\frac{6(4u+1)!}{u!(3u+3)!}
                  \asymp (u+1)^{-5/2} c_*^{-2u}
$$
by [Luria–Peled, Theorem 2.1][LP]. Thus before removing overcounts the number of choices is
$(n)_{v(Q)}\prod_a t_{u_a}$:
the factorials for unordered sets of fresh names cancel. There are at most $(K+3)^{O_{X_0}(1)}$ parameterizations of the same pair. Record the old vertex images, costing only this factor. The interior graph of each nontrivial triangular disc is nonempty and connected: every interior edge has an inner endpoint since all three possible outer pairs are already rim edges, the face dual is connected, and every triangle contains an inner vertex. Hence deleting the old vertices leaves exactly the nontrivial interior components. Each sees precisely the three old names of its rim, identifying its old face uniquely. All replacement triangles are then recoverable as face sets. It follows that
$$
       n^{-b}e^{-\xi K}(\log n)^{-C}
            \le \mathbb E Z\le n^{-b}e^{-\xi K}(\log n)^C .
$$
We used $(n)_{v(Q)}\sim n^{v(Q)}$ uniformly. Constants for the unchanged seed are harmless.

Increase the cut constants so all these pairs are retained: $d+w=b+5/2$ is fixed. For the second moment, pairs with disjoint required lists cost at most the product of their probabilities, also under uniform sampling without replacement. Conditional on one pair, the free-circuit estimate of (7) bounds the sum for all intersecting pairs by $(\log n)^C$. Thus
$\mathbb E Z^2\le(\mathbb E Z)^2+(\log n)^C\mathbb E Z$.
Cauchy–Schwarz gives the desired order up to a logarithmic power for existence of at least one planted pair.

It remains to protect the circuit at that pair, not some other mark. If an external $r\le j$ filling exists, descend to an irredundant one. It **must still use a new face** by the hypothesis on $Q$. The probability of any plant with such a retained competitor is bounded by
$\mathbb E Z\cdot n^{-1/2}(\log n)^C$
by the fixed-circuit part of (7), uniformly for all lists in the sum. This is negligible. Discarded competitors are excluded **globally**, at cost $O(n^{-B})$ with $B$ chosen larger than $b+\sup \xi K/\log n+2$. This proves (8).

### Lower bound in (1)

Choose a minimizing scheme of (5) and a normalized realization as in §2. Only finitely many choices are needed on the given compact interval; fix one representative and an optimizing $\alpha$ for each. Take as seed the normalized open requirement list, with the same marked circuit. For each unmarked piece choose a single old face in it and give its replacement disc
$$
                   u_i=\left\lceil\alpha_i(j+1)/(2\theta_\sigma)\right\rceil
$$
interior vertices. The topology is unchanged. Each resulting list is a record by the last paragraph of §2. By (2)–(3), the minimum excess is at least $j+1$: the new contribution from just the $2u_i$ additional faces suffices. Yet $K=j/\theta_\sigma+O(1)\le j$ eventually, so $s\le j$ is attainable. Apply (8). The finite list of schemes gives uniform constants, completing Theorem 1. $\square$

## 5. From a large value of the exponent to a word-length test

This section gives a direct reduction. In particular it does not assume any algorithm recognizing the schemes, computing their feasible sets, or producing the constants in (1).

### Simultaneous punctures in arbitrary replacement discs

Let $L$ be a finite simplicial two-complex with $k\ge1$ triangles. Suppose a triangular circuit $T$ is nullhomotopic in it. Choose an inclusion-minimal sublist $X$ of triangles supporting a filling, and write
$$
       k'=|X|,\qquad e=\min\{A:\ T\text{ filled using only }X\}-k'.
$$
This is an existence argument; the algorithm below does **not** have to find $X$ or $e$. Every such filling uses the entire list. Thus $e$ is also its minimum excess. Suppose $e>k'$. In particular $T$ itself is not on the list.

Replace **all** $k'$ faces by triangular discs, each of the same odd size $f$ in faces, with private interior names. For the resulting list $Q$,
$$
 \begin{split}
 &\text{every filling on }Q\text{ uses all its }k'f\text{ faces},\\
 &\min_{Q} A=f(k'+e),\qquad \min_Q r=fe .                          \tag{9}
 \end{split}
$$
Here the minima always refer to the **original** $T$.

In fact take any competing disc on this list. For each old triangle $a$ choose a triangle in its replacement disc where the number of uses is smallest, say $m_a$, and a point in its interior. These choices are made simultaneously; they need not be compatible with any decomposition of the competing source. That source need not be a union of copies of replacement discs. There are exactly $m_a$ preimages of the point, each locally mapping with degree $1$ or $-1$. This count also works if collapsed triangles are permitted on the source and one counts only noncollapsed occurrences. Such degeneracies map into the one-skeleton and do not meet any chosen point.

Delete small discs about **all** preimages, taking none for a missed triangle. The target with the chosen points deleted retracts onto the old graph: each punctured replacement disc retracts to its own rim relative to that rim. The retractions agree on every overlap. Cutting the punctured source disc along paths to the holes expresses the old outside circuit in the graph as a product of conjugates, with exactly $m_a$ factors of the old triangle $a$ or its inverse. Paths across other patches merely enter the conjugators. By the individual area convention in §2 this gives an old filling using at most $m_a$ of each $a$. Hence $m_a\ge1$ for **all** $a$, by minimality of $X$, and $\sum_a m_a\ge k'+e$. The actual new excess is at least
$$
    \sum_{a\in X}\sum_{g\in D_a}(a_g-1)_+
              \ \ge\ f\sum_{a\in X}(m_a-1)\ \ge\ fe ,
$$
where $D_a$ is the replacement disc and $a_g$ is the new usage count. Substituting copies of $D_a$ for occurrences in a least-area old disc gives the reverse inequality, proving (9). Extra graph edges without triangles cannot affect the argument: a nondegenerate filling uses only edges belonging to required faces, and adjoining graph edges also preserves injectivity on the old fundamental group.

The old minimum-area disc on $X$ is irredundant. It has a third use since $e>k'$, so $\mu(X)=-b$ with $1/2\le b=k'/2-v(X)\le k/2$, by §2 including the possible splitting of names. By (9) every replacement list is likewise a record. Take $f$ the smallest odd integer **strictly greater** than $j/e$. Then
$$
       j/e < f \le j/e+2,\qquad k'f\le j \quad\text{eventually}.
$$
Thus a filling with $s\le j$ exists, and **no** filling with $r\le j$ exists on the list. Outside assistance is handled by (8), whose uniform conditional estimate applies also when all $k'$ old faces are replaced. The planting is counted over the whole entropy of triangular discs, not using just one particular subdivision. Fix $x>0$, take $j=\lfloor x\log n/\xi\rfloor$ and compare (8) with (1), dividing the logarithms by $\log n$ and using continuity. This proves the promised inequality
$$
          R(x)\le b+xk'/e\le k/2+xk/e \qquad (e>k').               \tag{10}
$$

**Consequence.** If a positive integer $l$ satisfies $R(l)>k+1$, then every fillable triangular circuit in every complex of at most $k$ triangles has a filling of area at most
$$
                                k(1+l).                            \tag{11}
$$
Indeed $e\le k'$ already suffices. Otherwise $e>kl$ would contradict (10). There is a finite algorithm testing existence up to (11): enumerate finite labelled triangular discs with at most this many faces, checking the maps into the given complex. One can check a disc by its links, connectedness, one prescribed boundary and Euler characteristic. The area bound controls the number of source vertices; the target is finite. The use of (11) is one-sided: a false positive is impossible for **any** cutoff.

### The graph encoding and its size

Given an arbitrary finite group presentation $\langle x_1,\ldots,x_a\mid u_1,\ldots,u_d\rangle$ and a nonempty word $w$ in generators and inverses, take a wedge of triangular loops, each with two private vertices. Read each nonempty relator on these loops as a cyclic edge path $v_0,\ldots,v_{h-1},v_0$ of length $h=3|u_i|$. Make an inner ring of $h$ fresh vertices $z_i$ and add the triangles
$$
                v_i v_{i+1} z_i,\qquad v_i z_{i-1} z_i
$$
with cyclic indices. Cone the ring to a fresh vertex. Omit empty relators. These are actual simplicial cells after identification of repeated visits: every rim step has distinct endpoints, each $z_i$ sees only those two old vertices, and the ring has length at least three. In particular a repeated or reversed step does not fold two collar faces together. This realizes the attaching disc with just the prescribed outer identifications, costing $3h$ faces.

Follow the word $w$ in the same way with the two-triangle-per-step collar, **without** the cone. Attach an annulus between its private ring and a new triangular circuit $T$. Explicitly divide the ring into three consecutive paths of positive lengths, cone each path to its own new apex, and at each joint add a triangle from the joint to the two successive apices. Their three edges form $T$. This uses $3|w|+3$ further faces. The total number of triangles is the computable integer
$$
                      k=9\sum_i |u_i|+9|w|+3 .                      \tag{12}
$$
The capped collars present precisely the given group, and the last two annuli give a mapping cylinder from $T$ to the word. Hence $T$ fills if and only if $w=1$ in the presentation. An empty input word needs no test.

With an oracle of additive accuracy one, search for $l$ with reported value greater than $k+2$. Termination follows from unboundedness. Apply (11)–(12). Likewise an unbounded lower semicomputable minorant would suffice by dovetailing until one lower estimate exceeds $k+1$.

### Hardness level

Now use [Boone, *The Word Problem*, Result b, p. 208][Bo]. It gives an effective transformation of a finite Thue system and a pair of words to a finite group presentation and a word equality. One takes the difference of the two group words for the preceding encoding. For clarity about the degree of undecidability, here is the preceding step from halting. Encode a deterministic one-tape machine configuration between end markers as $L u q a v R$, with $q$ the unique state marker and $a$ the scanned symbol. The finite window extends by a blank when crossed. For a right move writing $b$ and changing state to $q'$ use
$$
 qa d\ \to\ bq'd,\qquad qaR\ \to\ bq'\square R ,
$$
and for a left move use
$$
 dqa\ \to\ q'db,\qquad Lqa\ \to\ Lq'\square b ,
$$
where $d$ ranges over tape symbols. Use $qa\to q'b$ for a stationary move. Arrange a unique halting state $q_H$ and then use cleanup rules
$$
 d q_H a\to q_H a,\quad Lq_H a\to Lq_C a,\quad
 q_C a d\to q_C d,\quad q_C a R\to q_F\square R
$$
with new states. Allow all these rules in both directions in the Thue system. Valid configurations with one scanned symbol remain valid in both directions. In the forward direction every configuration has at most one successor, and $Lq_F\square R$ has none. Reaching that specific sink is invariant along every undirected edge, so Thue equality with it is exactly halting from the encoded initial word. This proves the full halting lower bound, and already rules out the minorant above.

## 6. What is and is not effective

Realizations can be enumerated. Run through finite named discs. Irredundancy of a given disc is decidable by finite search at strictly smaller area using the individual upper bounds. Normalize, cut, and extract the scheme as in §2. The procedure need not announce when a bounded list is exhausted.

For each known realization the test
$$
                     \exists m\in M:\quad m_i\le B_i\quad(1\le i\le h)
                                                                    \tag{13}
$$
is decidable for a given box. Indeed it is equivalent, by the two directions in (2), to a filling with at most $B_i$ uses per face of piece $i$, and at most one use per other marked-piece face. This bounds the entire area. Thus for strictly positive rational weights $\alpha$ one can compute the minimum in (3): an initial feasible vector is known, every potential improvement lies in an explicit finite box, and one can minimize over the integer upper corners passing (13). The use of upper corners is legitimate since the objective is coordinatewise nondecreasing. These rational minima approach the maximum arbitrarily closely from below by density and continuity, the latter following from finiteness of the minimal vectors. Each value $q>1$ so obtained supplies an upper line $b+x/q$. Running through the realizations and weights, starting with the known first line, proves upper semicomputability.

With a halting oracle, at any prescribed rational argument use the effective finite ambient list from §§2–3. For each description ask whether a realization will ever be enumerated and, if so, run until one appears. To exhaust its minimal vectors, start with an empty list. Ask if there is some integer box with upper corner satisfying (13) and not dominating any vector already listed. This is an enumerable question. If yes, find one and descend within it by (13) to a minimal vector, which necessarily lies in $M$. Iterate. Dickson's lemma proves termination. Rational linear programming now gives the exact value of (5). Together with §5 this proves the degree assertions.

There is an even stronger slow-growth conclusion. Use binary descriptions of deterministic machines together with inputs. Choose a computable strictly increasing $k(s)$ bounding (12) after the explicit reductions for all descriptions of length at most $s$, by taking a running maximum over that finite list and adding $s+1$. Trivial instances may be handled directly. For **every** computable function $l(s)$ with positive integer values one has
$$
                  R(l(s))\le k(s)+1\quad\text{eventually}.           \tag{14}
$$
Indeed, at each $s$ run the area tests with cutoff $k(s)(1+l(s))$ on the whole list. Simulate to completion the machines marked positive, and output their maximum running time, or zero for an empty set. This defines a total computable function $t(s)$, since the tests never give a false positive. At a violation of (14) this would bound **all** halting times of descriptions of length at most $s$, by (11). But one fixed program on the binary input $s$ computes $t(s)$ and then runs for at least $t(s)+1$ steps and halts. Its combined description has length $O(\log(s+2))$, impossible at any sufficiently large violation.

Given a computable nondecreasing divergent integer sequence $g$, take
$l(s)=\min\{l\ge1:g(l)>k(s+1)+1\}$.
For large $l$, choose $s$ with $l(s-1)\le l<l(s)$, skipping empty intervals. By (14) and monotonicity,
$R(l)\le R(l(s))\le k(s)+1<g(l)$.
This completes Theorem 2. $\square$

## 7. Exact finite-size probabilities

**Proposition 3.** For either model, let $n=4^m$, $j=m$, $c=1/4$, $m\ge1$. The sequence of rational numbers $\Pr(D_j\ne\varnothing)$ has the Turing degree of the halting problem. This is so even for an oracle giving arbitrary prescribed absolute precision. Yet $x_n=\log(4c_*)/\log4<3/2$, where the limiting exponent is explicit.

**Proof.** For each finite complex the $r\le j$ test is decidable: $A\le \binom n3+j$. The $s\le j$ test is enumerable, by increasing source area. Thus the positive cases of the difference event on the finite sample space can be enumerated without duplicates, and a halting oracle suffices to compute the probability. Conversely an exact probability permits deciding the event for **every** outcome of positive mass: enumerate positive cases until their total probability reaches the supplied value. This works also at zero. The denominator divides $2^{(m+2)\binom n3}$ in the independent model, since $p=2^{-m-2}$, and divides $\binom N{M_0}$ in uniform order. Approximation to less than one third of the reciprocal of the given denominator bound therefore suffices for exact recovery.

It remains to encode a test at a specified circuit into the existence event. Take the complex of (12), and perform barycentric subdivision **relative to** the three edges and vertices of $T$, leaving them untouched. The resulting simplices consist of a possibly empty face of that retained subcomplex and a possibly empty strict chain of nonretained nonempty faces containing it, represented by their barycentres. This is the usual successive coning of subdivisions on boundaries of all nonretained faces. It preserves nullhomotopy. In the resulting graph the only unfilled three-clique is $T$. Indeed new vertices of a clique form a chain, and one or two retained vertices form a retained simplex contained in every member of the chain. Three retained vertices give precisely $T$.

Take $m$ so large that the resulting complex fits in $4^m$ vertices and has at most $m$ faces. In uniform order also pad to exactly $M_0$ faces with vertex-disjoint complete two-skeleta disjoint from the complex. This is effective for large $m$: greedily subtract the largest $\binom a3$ not exceeding the remaining total $u$. It requires $a=O(u^{1/3})$ vertices and leaves less than $\binom a2=O(u^{2/3})$. The total vertex cost is $O(1+M_0^{1/3})=o(n)$, by summing the geometrically decreasing cube roots above a fixed threshold. One can simply increase $m$ until the construction fits. Complete the one-skeleton in either model, adding no further faces.

A triangular circuit using an edge outside all chosen faces cannot have a nondegenerate filling. Otherwise it is bare or is $T$, by the subdivision and the disjoint padding. Face adjacency in a disc prevents using any padding to fill $T$. Hence the $s\le m$ test at $T$ is equivalent to nullhomotopy, since the entire original subdivided component has at most $m$ faces. First run the decidable $r\le m$ test there. If positive, the word is trivial. If negative, the word is trivial exactly when the difference event holds on this outcome. Every constructed outcome has positive probability in the chosen model. The reduction of §5 now applies. $\square$

The logical distinction is worth emphasizing. The rate result is not inferred from the difficulty of exact probabilities. Its lower reduction uses many possible choices of *shapes*, the entropy in (8), and a simultaneous lower bound for all competitors on each list, followed by exclusion of genuinely new requirements. Proposition 3 alone would imply nothing about the computability of a limiting exponent.

## References

* [R] [A rank charge for repeated faces of a filling disc][R], §3.
* [T] [A third Brownian family and all the mean coefficients][T], §§2–3, in particular (8), (9), the long-record estimate and (11)–(13).
* [F] [When a third use is forced][F], Theorem 1 and §2.
* W. W. Boone, [The Word Problem][Bo], *Annals of Mathematics* (2) **70** (1959), 207–265, Result b on p. 208; proof in §32.
* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.

[R]: logarithmic-reuse.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
[F]: when-a-third-use-is-forced.md
[Bo]: https://lib.ysu.am/articles_art/4892d52a0e151740bdd6ab20ffe9b62f.pdf#page=3
[LP]: https://arxiv.org/pdf/1806.03351#page=3
