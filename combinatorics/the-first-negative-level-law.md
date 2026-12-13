# The first negative level law
## One interval of budgets, one Borel tree, and independence of the Brownian background

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 随机贴三角形时，“最多让 $j$ 张面重用”和“总共多用至多 $j$ 次”的差别很罕见。我们算出整个过程中出现差别的概率主项；条件在确有差别时，通常所有反例共用同一批重用的面，甚至逐张的次数也相同。会出问题的预算恰是一个整数区间。同一时刻和同一价格下，区间中的每个预算都给出完全相同的一组例外圈。圈数服从一棵分枝树的总人口律，和大规模计数中的三组布朗噪声渐近独立。更出人意料的是，若区间的左端点为偶数，就必须有一张面用四遍；否则三遍恰好。这里的限制是重用的面稀疏，或分支边稀疏，并不把有这些限制的填盘与任意零伦等同。

## 1. Results

Give the triples of $[n]$ independent uniform birth times in $[0,1]$. Keep all edges, and include faces up to time $p=c'/\sqrt n$. Alternatively include the first $\lfloor\binom n3 p\rfloor$ faces in the random order, the **uniform-order clock**. Set
$$
 c_*=\sqrt{27/256},\qquad 0<c_n\le c_*(1-n^{-a}),\qquad
 c_n\longrightarrow c>0,\qquad 0\le c'\le c_n .
$$
Count triangular circuits without ordering. A filling of one is a simplicial triangulated disc with this boundary, named in $[n]$, taking each triangle nondegenerately to a present triple. Other names may repeat. A bare face is allowed. Write $K$ for the number of distinct triples used and $A$ for the number of source faces. For a filling put
$$
 s=\#\{\text{triples used more than once}\},\qquad r=A-K,\qquad
 h=\max\{\text{multiplicities}\}.
$$
Use $u$ for the number of edges incident to at least three **distinct** triangles in the required list with the outside triangle restored. Our tests on circuits are existence of a filling of price at most $L$ in one of the following families; price is either $K$ or $A$, and $L$ is a positive integer or infinity:
$$
 \mathcal S_j:\ s\le j,\qquad \mathcal R_j:\ r\le j,\qquad
 \mathcal A:\ s\le J\ \text{or}\ u\le \lfloor n^{1/200}\rfloor,
 \qquad J=\lfloor n^\delta\rfloor .
$$
Write $\mathcal A_{\le b}$ for the last family with the additional condition $h\le b$. We use the same symbols for the corresponding sets of circuits at time $c'$ and price cut $L$. Compare
$$
        D_j=\mathcal S_j\setminus\mathcal R_j\quad(0\le j\le J),
 \qquad V_b=\mathcal A\setminus\mathcal A_{\le b}\quad(b=2,3,4).      \tag{1}
$$
Let $\mathscr E_n$ be the event that some $D_j$ is nonempty somewhere, with either price and any allowed cut and time in the chosen clock. With no arguments, terminal counts use $c_n$ and unlimited price.

### Constants from three kinds of support

A **model** is an open support $X$ of one of the three forms of [When a third use is forced, Theorem 1][F], using distinct names before taking isomorphism classes. Here open means the cap has been deleted. To recall the data, cutting the capped image along its branch edges gives the following words and per-face counts. The cap is in the first piece, and the second and third pieces have $b,d$ faces respectively when there are three pieces; in the first row $d$ is the size of the final piece.

| Form | Words | Counts | $s$ | $r$ | $h$ |
| --- | --- | --- | --- | --- | --- |
| I | $x^3,x$ | $1,3$ | $d$ | $2d$ | $3$ |
| II | $x^2,x^{-1}y^2,y$ | $1,2,4$ | $b+d$ | $b+3d$ | $4$ |
| III | $xy^{-2},xy,x$ | $1,2,3$ | $b+d$ | $b+2d$ | $3$ |

The letters describe triangular loops, meeting in a vertex or edge when there are two, with disjoint loops also possible in II. Pieces are discs except that the middle piece for disjoint loops is an annulus. Use exactly the graph degrees, word conventions and connected-link requirement of [F, §1][F]. These are tests on finite simplicial complexes. Each model recovers a unique cap, and hence exact data $s,r,h$ and an interval
$$
                           I(X)=[s,r)\cap\mathbb Z .
$$
We prove uniqueness in §2. The table also gives the **actual least counts**, simultaneously on each required face, for filling the missing circuit on this list.

Set $\mu(U)=v(U)-|U|/2$ on a face set, counting only its incident vertices. Models have $\mu(X)=-1/2$. A model is **primitive** if $\mu(U)>-1/2$ on every proper nonempty face subset. Use inverse-automorphism weights, and let $\mathcal C$ denote the set of isomorphism classes of primitive models. Define
$$
 \begin{split}
   c^2&=t(1-t)^3,\qquad 0<t\le1/4,\qquad
   H=(1-t)^{-3},\qquad E=1-1/H,\\
   \lambda_C(c)&=c^{|C|}/|\operatorname{Aut}C|,\qquad
   \Lambda(c)=\sum_{C\in\mathcal C}\lambda_C(c).
 \end{split}                                                       \tag{2}
$$
The sums are finite in value even at $c_*$; each of the three forms has strictly positive mass. Restrict the sum to write $\Lambda_{\rm II}$ for form II or $\Lambda_j$ for $j\in I(C)$. One can dispense with the primitivity test in computing the constants:
$$
 \sum_{\text{all models }[X]}\frac{c^{|X|}}{|\operatorname{Aut} X|}
                     = H\Lambda(c),                               \tag{3}
$$
also after restriction to any set of profiles (form, $s,r,h$). These definitions give convergent combinatorial series, not limits of probabilities. Section 3 includes a truncation bound and the closed reduction for form I.

**Theorem 1 (rare event and common budget).** For some absolute $a,\delta>0$ the following hold in either clock:
$$
 \begin{split}
     \Pr(\mathscr E_n)&\sim \Pr(V_2\ne\varnothing)
                               \sim n^{-1/2}\Lambda(c),\\
     \Pr(V_3\ne\varnothing)&\sim n^{-1/2}\Lambda_{\rm II}(c),\\
     \Pr(D_j\ne\varnothing)&= n^{-1/2}\Lambda_j(c)+o(n^{-1/2})
                                      \quad\text{for fixed }j .
 \end{split}                                                       \tag{4}
$$
For each terminal event here, allowing **any** time, price convention and price cut instead changes the event by probability $o(n^{-1/2})$. Terminal expected counts $|V_2|,|V_3|,|D_j|$ have the same expressions on the right multiplied by $H$. The probability of any $V_4$ anywhere is $O(n^{-1+\varepsilon})$ for any prescribed $\varepsilon>0$ by choosing $a,\delta$ sufficiently small.

Given $\mathscr E_n$, with conditional probability tending to one there is a **single** nonempty integer interval $I=[s,r)\subseteq[1,J]$ such that, simultaneously for every $j,c',L$ and both prices,
$$
           D_j=\begin{cases}V_2&j\in I,\\ \varnothing&j\notin I,\end{cases}
 \qquad    V_3=\begin{cases}V_2&s\text{ even},\\
                             \varnothing&s\text{ odd},\end{cases}
 \qquad    V_4=\varnothing .                                      \tag{5}
$$
Here and below intervals of budgets only include integers. At terminal time and unlimited price $V_2$ is nonempty. The sets $V_2$ increase in time and price cut. In every one of these exceptional circuits the least face-by-face counts within $\mathcal A$ at the indicated time and cut are simultaneously attained. The **same named triples**, with the **same counts**, constitute their entire repeated parts. In particular the interval and parity statements concern sets, not just equality in law. They are assertions on a high conditional probability event, not deterministic inclusions for all complexes.

**Theorem 2 (conditional limit).** Given $\mathscr E_n$, choose in the limit one $C\in\mathcal C$ with probability $\lambda_C(c)/\Lambda(c)$. Use its profile in (5). Independently of that choice, the limiting terminal size of $V_2$ has law
$$
             \Pr(Z=l)= e^{-lE}\frac{(lE)^{l-1}}{l!},
                                \qquad l=1,2,\ldots .                \tag{6}
$$
The conditional means of the terminal size converge to $H$. Section 5 gives the joint process of all times and prices: each exceptional circuit is a node of one random tree, and descendants can be born simultaneously with their parent. One may equivalently condition on terminal $V_2\ne\varnothing$; terminal $V_3\ne\varnothing$ or $D_j\ne\varnothing$ just restrict the choice of $C$ to the corresponding profiles whenever the restricted mass is positive.

For $c_n=c_*(1-n^{-a})$ the conditional limit is independent of the joint Brownian limits of [T, Theorem 1][T] and [P, Theorem 1][P], **with their ordinary unconditional centring and scaling**. This includes the fluctuations of edge-injective counts at scale $n^{5/4}$, the increase from forbidding only face reuse at scale $n^{3/4}$, and the further increase allowing sparse reuse at scale $\sqrt n$. It holds for the price-indexed processes, with the usual deletion of the bare-face Brownian motion in uniform order. In particular at that endpoint the small exceptional cluster has mean $64/27$ in the limit and offspring parameter $37/64$.

## 2. Recovering the cap

An irredundant filling is one for which no other filling weakly decreases every multiplicity, zeros included, with at least one strict decrease. A record is its required face set on a specified circuit. Descent to irredundancy preserves all upper bounds here, including the branch bound. Indeed restoring the specified circuit and passing to fewer requirements cannot increase the degree of any edge. A filling irredundant on its own list stays irredundant when other faces become available: a strict improvement in this definition must use only the list.

By [F, Theorem 1][F], a record of level at least $-1/2$ using any face at least three times is a model, with level exactly $-1/2$ and with no splitting of vertex links needed after restoration of the cap. Conversely, in a model with specified cap every filling of this circuit using the given requirements needs every face and at least the indicated counts. These counts can be attained together. Thus its irredundant multiplicity vector is unique. In particular it satisfies the branch bound in $\mathcal A$ for large $n$, as the number of branch edges is at most six.

**Lemma 3.** The face set $X$ alone determines the missing cap, the form, and the pieces. The lower end $s$ of $I(X)$ is even exactly in form II.

**Proof.** The edges of degree one in $X$ are precisely the ordinary sides of the removed cap. There is at least one: otherwise in the capped image the cap would form a piece by itself, whereas its piece has at least four rim sides. For this last assertion a private edge of each loop is used at least as many times as the magnitude of the corresponding exponent, and the same holds along the entire private path by circulation. In I and II the first piece runs around a triangle three or two times, respectively; in III it uses one and two traversals of the two private paths, each of length at least two. In II, even in a graph with a common edge, the first piece uses no private edge of the second loop: the other two pieces already exhaust all three incidences there. Two degree-one edges determine the cap.

Suppose just one edge $ac$ has degree one. Then the cap uses two branch edges $ao,oc$. They cannot be in a single graph triangle, since that would put the third side on the graph too. Thus we must be in III by the preceding observations, and the two sides are private to different loops. In particular neither can be a common edge of the loops.

If the graph is a figure eight, the remaining edges of degree at least three form a path $a,b,o,d,c$ with five distinct vertices. Any other choice of cap is $avc$ with $v\ne o$. If $v=b$ or $d$, one end of the path remains a leaf in the resulting branch graph, impossible. If $v$ is off the path, then it makes a six-cycle, also impossible. Here any proposed cap has to use the two sides other than $ac$ on the branch graph, since there is only one degree-one edge in $X$.

If the loops meet in an edge $ou$, the remaining branch edges are $au,cu,ou$. The leaf $o$ cannot be left a leaf of the restored branch graph, forcing the original choice again. The set of degree-one edges has therefore recovered the missing cap also in the one-edge case.

The capped graph and the ordinary adjacencies of faces now recover the pieces. The signed chain with cap coefficient one is unique, by [F, §6][F], and its magnitudes distinguish and order all the pieces. The final piece has a triangular rim. Indeed in I this is immediate by saturation of the cycle edges; in II and III its exponent uses a private path once and no other private edge. In the common-edge case the three contributions along that edge have absolute sums
$$
                 2+|2\pm1|+1\qquad\hbox{or}\qquad
                 |1\pm2|+|1\mp1|+1 ,
$$
respectively, at least four, so that edge too is saturated. Thus the last piece is a disc with $d$ odd. Since $K$ is odd by the level and $A$ is odd for any triangular filling, $r$ is even. Applying the table gives exactly the stated parity. $\square$

### Balance and replacement

**Lemma 4.** For every nonempty subset $U$ of a model $X$,
$$
                          \mu(U)\ge-1/2.                            \tag{7}
$$
Each equality subset is again a model and is obtained by replacing a triangular disc containing the cap, within the first piece, by a single cap. The repeated triples and their counts are unchanged. In particular $X$ contains a unique primitive model.

**Proof.** Restore the cap to get $Y$. Since $\mu(Y)=-1$, the relative loss bound [F, (2)][F] gives (7) and equality requires the complementary faces of $Y$ to have loss exactly $1/2$ over $U$. By [F, §2, attachment fact][F], these faces are an ordinary triangular disc with new interior attached to $U$ exactly along the three sides. All branch edges are retained in $U$ and none runs in the interior of the disc: an edge outside the attaching triangle belonging to the disc has degree two. The disc is in the piece of the cap, by adjacency through those degree-two edges. Its rim cannot itself be a triangle of $U$, since that triangle together with the disc would be a rational cycle support, contrary to minimality in $Y$ by [F, §6][F]. More explicitly, if that support were all of $Y$, no branch edges could exist.

Replacing the disc by a single triangle preserves the branch graph, connected links (at each rim vertex one link path becomes an edge), and the cut data. To see this directly in the first piece, the adjacent fan corners of the embedded disc at each rim vertex are consecutive and not split from one another by a branch edge, so lift to one corner there. Thus $U$ is a model with unchanged repeated part. A replacement of this kind clearly gives equality. In the other direction at any cap one may insert **any** triangulated triangle with fresh interior vertices, leaving any one of its faces as the new cap. This preserves the same data, even at a cap with two branch sides.

For two equality subsets $U,V$ use submodularity
$$
           \mu(U\cap V)+\mu(U\cup V)\le\mu(U)+\mu(V).
$$
Their intersection cannot be empty since its level would then be zero. Thus it too is an equality subset. Intersecting all of them proves uniqueness. $\square$

The replacement of the missing face of a **named** primitive $C$ inside $X$ is unique: Lemma 3 identifies both caps, and the new disc consists of the new requirements and the final cap. This is not counting lifts of a planar diagram.

## 3. Critical summability and coefficient weights

We justify convergence including $c=c_*$. Ordered simple triangulated triangular discs on $i$ internal vertices are counted, without internal names, by
$$
          t_i=\frac{6(4i+1)!}{i!(3i+3)!}
             =O\big(c_*^{-2i}(i+1)^{-5/2}\big)
$$
as recalled in [M, §2][M]. Each piece has bounded total rim length, and the total number of patterns for gluing the rims into the small graph is bounded absolutely. For a disc with $f$ faces and bounded rim length the number of possibilities is $O(c_*^{-f}(f+1)^{-5/2})$. For an annulus the corresponding bound is $O(c_*^{-f}(f+1)^{-3/2})$. To verify these bounds, subdivide each rim edge by a private midpoint, triangulating by successive splits of the incident face, in a chosen order. Cone each rim separately and root at a triangle on the first cone. We obtain a simple sphere: the interior edges of the pieces before subdivision are distinct also in the original graph of $Y$, and different visits on the rim have been separated. No interior edge can be a copy of a cut edge. Subdivision also separates any parallel rim sides. Marking the other cone vertex in the annulus case costs $O(f+1)$. With bounded choices on the cone links for direction, starting point and midpoint designation one recovers all split edges and the inverse order for undoing the splits. Removing the root face leaves an ordered triangular disc with $f+O(1)$ faces. This gives the bounds.

The annulus is never marked. Marking a cap in a disc costs $O(f+1)$, hence still yields a summable bound. In particular
$$
             \sum_{\substack{[X]\ {\rm model}\\ |X|>b}}
                 \frac{c_*^{|X|}}{|\operatorname{Aut} X|}
                              =O\big((b+1)^{-1/2}\big) .            \tag{8}
$$
Indeed some piece then has more than $b/3$ faces. This also gives a finite enumeration for every coefficient: list the capped simplicial complexes of the three forms, deleting one admissible cap, and retain the open sets up to isomorphism. Examples of each kind exist by [F, §1][F], so Lemma 4 implies strict positivity for each kind even among primitives.

For a primitive with specified vertex names, the number of extensions on $i$ further specified names is $(2i+1)t_i i!$, since the rim of the hole is determined and the new mark can be any face of the inserted disc. It adds $2i$ required faces. Dividing named counts by the vertex factorial, or using orbit-stabilizer, proves (3) since, by [M, §4][M],
$$
           \sum_{i\ge0}t_i c^{2i}=\frac{1-2t}{(1-t)^3},\qquad
           \sum_{i\ge0}(2i+1)t_i c^{2i}=H .
$$
The repeated part does not depend on the extension, so (3) also has the claimed restrictions.

For example, the entire contribution of form I to $\Lambda(c)$ is
$$
          \Lambda_{\rm I}(c)=
             \frac{B_3(c)}{H}\,\frac{1-2t}{(1-t)^3}
                         =(1-2t)B_3(c),                             \tag{9}
$$
where $B_3$ is the ordered nine-gon series of [M, (2)][M]. Indeed in the second disc with triangular rim one can always replace the single triangle of that construction by an arbitrary such disc. No other change is possible: saturation makes the first rim exactly the threefold triangle, with no chords or repeated-vertex neighbours as in [M, §2][M], since either would violate simplicity or the distinctness of interior edges under gluing. The choice of a triangle disc on fixed rim names has generating function $\sum t_i c^{2i}$ relative to the single-triangle requirement. In particular the $j=1$ contribution of I is $B_3(c)/H$, and $\Lambda_1$ has no other contributions since the other forms repeat at least two faces.

## 4. Isolation at a negative level

Fix $0<\varepsilon<1/2$. We choose $\delta$ first, then $a$ sufficiently small. For use throughout the proof put
$$
                  m=\lceil n^{2a}\rceil,\qquad 3m\le J .
$$
Here and below a constant exponent in $m^{O(1)}$ is fixed before making $a$ small. We prove a more quantitative form of (4). At terminal time, one may use $c_n$ instead of $c$ on the right and take **additive** errors $O(n^{-1+\varepsilon})$, uniformly over $0\le j\le J$, also for the expected counts. With the same error probability all the descriptions by unique least vectors below hold simultaneously. An additive estimate need not give a relative asymptotic for growing $j$.

We recall the counting inputs used here, to specify the truncation and the power savings. For a record $U$ write $D=5/2-\mu(U)$, equal to $d+w$ of [T, (8)][T]. Under the terminal bounds of §1, [T, §2][T] gives the following for **all** admissible records, not just the winners of price comparisons:

* The total expected number with $K>m$ is negligible to any polynomial order. Also those with $K\le m$ but $D>D_0$ have total expectation $O(n^{-12})$ by fixing a sufficiently large $D_0$ and then taking $a$ sufficiently small.
* At $K\le m,D\le D_0$ the expected number at any one level $\mu$ is bounded by $n^\mu m^{O(1)}$ by [T, (9)][T].
* Over any old face set $Q$ of size at most $m$, use [T, (13)][T] for a further such record. With the same circuit as an old record, and at least one new face, the total conditional charge costs at most
$$
             2^{\beta(Q)}m^{O(1)}n^{-1/2},                          \tag{10}
$$
where $\beta$ is the binary second Betti number. A bare new face also has this bound. With a free circuit and at least one common required face, the bound is $2^{\beta(Q)}m^{O(1)}$; an additional restriction that the union level increases by at most $-1/2$ restores (10). Free-circuit charges permit even a totally old required list: the cap is coloured new for the counting convention. All constants in the exponents may use the same $D_0$ independently of $Q$.

Here charge is an upper bound using $c_*(1-n^{-a}/2)/\sqrt n$ per fresh face. Uniform order has the same bound since conditioning on the presence of the old requirements can only reduce the probability of all specified further distinct faces. The first input applies to the union defining $\mathcal A$ by addition: the long-record estimates there treat the two families separately, with $\delta$ small enough independently of sufficiently small $a$. All circuits and price cuts are covered by terminal availability.

For a model $X$, $\beta(X)$ is absolutely bounded. Indeed even on the capped complex the coefficients of any binary cycle are constant on each of at most three pieces by ordinary propagation; any cycle on $X$ extends by zero.

### Which records can compete?

Use only records with $K\le m,D\le D_0$ for the moment. If a record in $\mathcal A$ has an irredundant realization in that family with at least three uses of a face, it is a model or has $\mu\le-1$, by [F, Theorem 1][F]. The latter records have total expectation $O(n^{-1}m^{O(1)})$. A model is never a proper superset of another record for its specified circuit, by necessity of its counts. For each model the total cost of all *other* records on that circuit is therefore bounded by (10). By (3) and injective namings the total expected number of models is at most $n^{-1/2}(64/27)\Lambda(c_*)$. Thus the expected number of such ordered competing pairs is $O(n^{-1}m^{O(1)})$.

Discarding the long or high-deficit records changes actual circuit counts in supremum expectation by at most $n^3 O(n^{-12})$, since all counts are bounded by the number of circuits. More precisely, evaluate the tests using just the retained records and their admitted multiplicities. In these tests an exceptional circuit in any $D_j$ needs some irredundant filling with $h\ge3$, since otherwise $r=s$ and the very same filling passes the second test. This necessity holds for every $V_b$ as well. A present retained model **without a competitor** gives a unique least vector: every admitted irredundant vector at this circuit is its own vector from §1. Its eligibility is exactly presence of the model with
$$
                 K=|X|,\qquad A=|X|+r .                            \tag{11}
$$
It contributes to $D_j$ if $s\le j<r$, and to $V_b$ if $h>b$. In bounding absolute errors against these model counts, a circuit with $l$ competing models contributes at most $l+1$; if $l>0$ and another record is present this is at most twice the number of ordered pairs from a model there to a different record. If no model is present, any error has a record of level at most $-1$. Consequently the supremum of discrepancies, even summing absolute errors over circuits, has expectation $O(n^{-1+\varepsilon})$. This also bounds the probability of **any** failure of the description by isolated models and their least vectors, by the same discarded-record and pair estimates.

Here all test parameters can be used simultaneously, because every charge was made at terminal time with no prices imposed. All models of size at most $m$ have $D=3$ and $r\le3m\le J$. Larger models have negligible expectation to every power by (8) and the factor $(1-n^{-a})^m$. In particular $V_4$ occurs only in the error.

### How many primitives?

At bounded or growing cut $m$, the expected number of ordered pairs of distinct present primitives of size at most $m$ is $O(n^{-1}m^{O(1)})$. With no common face this follows by the product bound on charges, including in uniform order. Otherwise the intersection is a proper nonempty subset of both, by strict balance (7) for primitives. Its level is at least zero, so the second primitive increases the union level by at most $-1/2$. Use the free-circuit version of (10).

For a specified collection of profiles the expectation of the present primitive count is
$$
       n^{-1/2}\sum_{\substack{C\in\mathcal C\\
                           \text{selected profiles}}}
                    \lambda_C(c_n)+O(n^{-1+\varepsilon}).          \tag{12}
$$
For bounded-by-$m$ sizes, injection of $v$ names gives $(n)_v=n^v(1+O(m^2/n))$ and the probability of $f$ requirements is $(c_n/\sqrt n)^f(1+O_c(m^2/n^{5/2}))$ in uniform order, exactly the main expression in independent time. The latter estimate follows by taking the ratio of falling factorials at the terminal sample size and at $\binom n3$. The tails have just been bounded. For all models instead of primitives, multiply the main term in (12) by $H$ at $c_n$, using (3). This proves the terminal expected-count estimates.

Existence of a model of any selected profile is equivalent to existence of a primitive with that profile by Lemma 4. By the distinct-pair bound, (12) is also the probability of such existence to the stated additive accuracy. With the same error there is at most one primitive overall. Each of its extensions carries exactly the same actual repeated triples with the same counts, by Lemma 4. The nonempty interval in (5) lies inside the tests because $3m\le J$. All models grow monotonically in presence and obey (11). This proves (4)–(5) and the assertion on exceptional events throughout the process. Continuity on $[0,c_*]$ in (12) follows from (8). $\square$

## 5. What can grow from one negative support

Use the rescaled time $c'/c_n\in[0,1]$. Conditional on $\mathscr E_n$, the following process is the joint limit of the **counts** in (1), including their time and price dependence.

* Draw $C$ with the probabilities of Theorem 2. Give it a mark distributed as the maximum of $|C|$ independent uniforms on $[0,1]$.
* At every node, independently for each elementary shell shape with $i\ge1$ internal vertices, take a Poisson number of children of that shape, of mean $c^{2i}$. The new mark at each child has the law of the maximum of $2i$ uniforms. These marks are independent given the shapes.
* A node appears at the maximum of all marks along its path, including the root and itself. Its prices are
$$
               K=|C|+2\sum_{\text{path}}i,\qquad A=K+r .            \tag{13}
$$
Count all nodes passing the time and price cuts to obtain $|V_2|$. Take $I=I(C)$ and use (5) for all the other counts.

The price- and budget-indexed counts converge in the time Skorokhod space with supremum norm over these cuts. For definiteness fill in zeros for $|D_j|$ at $j>J$, and work in the separable closed span of arrays eventually constant in each cut, recording infinite prices as well.

Here a shell on an ordered triangle is a triangular disc with a face removed, keeping every other face. The removed face is its terminal triangle. An elementary shell has positive size $i$ and no intervening triangular circuit strictly between the outer triangle and the terminal triangle enclosing the interior of the terminal. The elementary shell argument of [M, §§5–6][M] applies to **each** of the present primitives. We explain the hypotheses and the needed independence.

For a fixed named primitive its extensions are in bijection with paths of elementary shells with fresh names along the path. This follows from Lemmas 3–4 and nesting of the intervening triangles of a simple planar triangulation. Consecutive shells meet at the new outer triple, which can be ordered by increasing name. This is a deterministic convention, not three more choices. The empty path is the primitive. The number $e_i$ of elementary shapes of size $i$ has
$$
                    \sum_{i\ge1}e_i c^{2i}=1-H^{-1}=E ,
$$
by (3) or the ordered decomposition of [M, (10)][M]. A shell has $2i$ required faces, each using some interior name. For elementary shells any nonempty proper subset $R$ of them satisfies
$$
 \#\{\text{vertices of }R\text{ off the outer triple}\}
                         -|R|/2\ge1/2                              \tag{14}
$$
by [M, (11)][M]; the full shell gives zero.

Start with an actual bounded-size named $C$, conditioned present. Truncate total path size at a fixed bound. In a finite pattern of paths identify identical prefixes. When all new names off their ancestors are fresh across branches as well, the contribution to the ordered pattern expectation from a child of size $i$ tends to $c^{2i}$: there are $(n-O(1))_i$ placements, since the ordered outside triangle fixes all disc automorphisms by face propagation. Birth marks on all required faces, root included, are independent uniforms after rescaling, asymptotically so in uniform order. The weights multiply, since the number of distinct requirements in a fixed pattern is bounded.

At the first loss of freshness across branches, a child with some but not all old requirements costs a half power by (14), and one with no old requirement costs at least a full power. Later steps have no positive increment, even when all old. An all-old first failure is impossible: its whole path off $C$ would select faces in the previously separated tree, at relative level zero. No selected face is in $C$ because of freshness along its own path. By (14) the selection takes whole shells only, since their fresh vertex sets are disjoint. A shell's binary boundary is the sum of its starting and terminal triangles. In the separated tree their triangular boundaries, taking each node once including the root hole, are linearly independent. Indeed in any sum the latest new terminal contributes two edges on a fresh vertex. If the sum itself is a triangle it must be that terminal, and all other coefficients are zero. Thus the terminal of the proposed path is already a node, and the selected shell edges are the unique tree path to it. These faces with its terminal determine the same disc and recover the same elementary decomposition. This contradicts distinctness of the proposed child. This proof needs just one ordered hole at the root, not a special choice of the topology of $C$.

As in [M, §6][M] these finite ordered pattern expectations, also with arbitrary finitely many time bins, give convergence at every fixed path-size cutoff. Explicitly, mixed powers of the counts indexed by paths of shapes and bins expand into finitely many ordered pattern counts by identifying genealogical prefixes. Their limiting moments are determinate, since the finite-depth Poisson branching tree has total size with all exponential moments. To remove binning, first bound population with its first moment. Different independent marks are in different bins with probability arbitrarily near one as the mesh decreases, and ties caused by taking path maxima are preserved. Aligning marks by an increasing time change then gives process convergence.

Truncation is uniform by the one-disc replacement count: conditional on $C$, the expected number of extensions of total size $i$ is at most
$(2i+1)t_i c_*^{2i}$, a summable bound. The same holds in the limit. To mix over primitives, multiply the fixed-root result by the corresponding occurrence probabilities. For bounded test functions the error in using the sum for bounded primitive sizes is bounded up to constants by the expected number of ordered pairs of distinct bounded primitives, plus the probability of any larger primitive. Divide by the leading probability in (4), use §4 and (8), then let the size cutoff tend to infinity. The same applies with a profile restriction of positive mass. All estimates involving rare conditioning have been made before passing to the limit; no high-probability event is transferred at an unspecified rate.

The total population generating function satisfies $G=x\exp(E(G-1))$. Lagrange inversion gives (6). Conditional means on terminal occurrence follow by dividing expectations by probabilities. For conditioning on $\mathscr E_n$ itself, the only possible omitted terminal contributions come from the approximation errors of §4. To spell this out, outside discarded-record outcomes, a terminal isolated model of size at most $m$ necessarily gives a terminal $D_j$ as well. Thus on $\mathscr E_n^c$ the expected terminal $|V_2|$ is $O(n^{-1+\varepsilon})$ by the same competing-pair and low-level bounds, counting the discarded-record outcomes with the deterministic bound $n^3$. This proves the assertion for that conditioning too.

## 6. Conditioning the background on the rare event

For this section take $c_n=c_*(1-n^{-a})$ and use the same $J$ as in [T, Theorem 1][T]. Write $Y_n$ for the vector of the three centred and scaled processes in [T, (4)][T] and [P, (3)][P], including the indicated families and prices. The ordinary joint limit is denoted by $Y_\infty$. We show that the rare-event calculation of §5 may be carried out jointly with these processes by simply inserting an independent $Y_\infty$. The fact that a conditional event has probability of order $n^{-1/2}$ makes an unconditional $o(1)$ error by itself insufficient.

### A finite insertion estimate

Consider a **fixed** separated pattern in §5: a primitive, then finitely many specified shells on the tree. Denote the union of its required faces by $Q$, with any injective names. The primitive can be the whole pattern. We have
$$
                    \mu(Q)=-1/2,\qquad
                    \mu(V)\ge -1/2\quad(\varnothing\ne V\subseteq Q).
                                                                    \tag{15}
$$
Indeed the primitive satisfies (7); any selection from a shell contributes nonnegatively by (14), counting its fresh names only. All these fresh name sets are disjoint. In particular the expected number of injections of the pattern present at terminal time is of order $n^{-1/2}$, and its second moment is $O_Q(n^{-1/2})$. In the latter calculation a common face subset contributes a subtracted level at least $-1/2$ and extra shared vertices only lower the exponent. These claims apply to the unmarked required sets, with slots for all the vertices, **without** demanding any order on their names.

Let $B$ be the event that a discarded record of §4 is present. Its probability is $O(n^{-12})$. By exchangeability, summing over the injections above and applying Cauchy–Schwarz gives
$$
 \Pr(B\mid Q\text{ present})
   \le\frac{O_Q(n^{-1/4})\Pr(B)^{1/2}}{\Theta_Q(n^{-1/2})}=o(1).
                                                                    \tag{16}
$$
This works for patterns of arbitrarily large fixed size without changing $a,\delta,D_0$ with the pattern. The event $B$ is invariant under relabelling, so (16) applies also to individual injections used with ordered shell conventions.

Condition just on terminal presence of $Q$. Couple this process with an ordinary independent copy of the background (the **baseline**) so as to have
$$
                  \|Y_n^{\rm cond}-Y_n^{\rm base}\|_\infty
                          \longrightarrow0\quad\text{in probability},
                                                                    \tag{17}
$$
with the conditional time marks on $Q$ independent of the baseline. In the independent clock simply resample the times on $Q$ uniformly in the terminal interval. For either process, the total expected number of retained records present at the endpoint that use any face of $Q$ is $O_Q(m^{O(1)})$, by the free-circuit version of (10). This includes the bare case. For the baseline the same bound follows by monotonicity in availability. Here $\beta(Q)$ is a fixed number affecting only the constant, not the power of $m$. By (16) we may ignore discarded-record outcomes for (17). Every affected existence test at any time and any cut needs a record involving one of the changed faces; differences of two existence tests cost at most the sum of the two bounds. The smallest fluctuation scale is $\sqrt n$. Taking $a$ sufficiently small proves (17).

For uniform order, let $N=\binom n3$, $M=\lfloor N c_n/\sqrt n\rfloor$ and $l=|Q|$. Choose an ordered sample of $l$ distinct target positions in $[M]$ independently of a uniform baseline permutation of all faces. Swap each prescribed face to its target position in succession, updating positions after each swap. This permutation has the conditional law: given the original and target positions of the $l$ faces, the remaining faces have only been permuted by a fixed position permutation, so are still uniformly ordered. In particular in the resulting permutation those other faces, conditionally on the target positions, are independent of the original positions of the prescribed faces.

On each side we have already bounded the cost of records using a face of $Q$. Any other affected face in the baseline was at a target position, and in the conditional permutation is at one of the original positions occupied by $Q$. Conditional on the baseline, each retained record of size $k$ there has probability at most $kl/M$ to meet a target position. Conditional on the final permutation with targets, a record avoiding $Q$ has probability at most $kl/N$ to use an original position of $Q$. The expected count of retained records on the baseline side is $O(n^{5/2}m^{O(1)})$ by [T, (9)][T], as is the count on the conditional side avoiding $Q$, since the presence of other prescribed faces does not help such a record. As $M\asymp n^{5/2}$ and $k\le m$, these extra expected costs are $O_Q(m^{O(1)})$ as well. This proves (17) with the very same deterministic centring in both components of the coupling, without having to differentiate the means.

### Joint passage

For a finite separated pattern in §5, the marks on its faces in (17) are independent of the baseline and asymptotically uniform and independent of one another. Thus inserting any bounded Lipschitz test of $Y_n$ in its ordered expectation multiplies the limit by the expectation of that test on $Y_\infty$, also after imposing the time-bin requirements. This follows from (17) under presence alone by multiplying by bin indicators bounded by one. The estimate is uniform over injections of the fixed pattern by exchangeability. Nonseparated patterns are negligible as before, using boundedness of the test.

For precision, conditional on a fixed primitive being present, tightness of $Y_n$ follows from (17) for the primitive alone. At bounded path size and fixed binning, all mixed powers of the finite count vector are uniformly integrable by the next higher even moment estimate in §5. Thus in every subsequential joint limit its mixed moments against bounded Lipschitz tests of the process factor. Moment determinacy from the finite-depth exponential bound gives independence, for instance by first taking nonnegative tests and normalizing the resulting weighted laws. The same truncation and mixing argument of §5 then applies to bounded continuous joint tests. This proves the last assertion of Theorem 2. $\square$

## References

* [F] [When a third use is forced][F], Theorem 1 and §2.
* [M] [One reusable face and the Borel cluster][M], §§2 and 4–6.
* [P] [Independent noise of pinched fillings][P], Theorem 1.
* [T] [A third Brownian family and all the mean coefficients][T], Theorem 1 and §§2–4.

[F]: when-a-third-use-is-forced.md
[M]: one-reusable-face-and-the-borel-cluster.md
[P]: independent-noise-of-pinched-fillings.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
