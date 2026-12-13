# The coefficients know halting
## An all-orders expansion for a global, nonmonotone filling event

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 固定一条重用预算，问整份随机复形里是否至少有一个三角圈，按“几张面重用过”能填，按“总共多用了几次”却不能填。这里只取一个密度常数。该事件概率有任意阶半整数展开。每一项单独都是可计算实数，但对足够大的固定预算，给出整列系数的任意有效精度答复，恰好需要停机问题的计算能力。困难不在于把一个词塞进某一阶，而在于这一阶还夹杂别的词、竞争和正负抵消。下面证明每一个非零差分的所有真子表都严格早于它。因而可以逐阶去掉抵消，再从非负权中读出所问的一个比特。

## 1. One density, one budget

Let
$$
 n=4^m,\qquad N=\binom n3,\qquad c=1/4,\qquad
 x=n^{-1/2},\qquad p=cx,\qquad c_*=\sqrt{27/256}.
$$
In a complete graph on $[n]$, use either independent triangular faces of probability $p$, or a uniformly random set of $\lfloor Np\rfloor$ faces. These models will be treated separately, not by converting one coefficient oracle to the other. For $m\ge3$ the latter sample size is exactly $Np$ since it is $2^{m-3}(4^m-1)(4^m-2)/3$.

A filling of a triangular circuit is a simplicial triangulation of the disc with that boundary and with vertex names, each triangular face mapping nondegenerately to a present triple. Names may repeat. Write $a_e$ for the number of uses of the unordered triple $e$, and put
$$
             s=\#\{e:a_e\ge2\},\qquad r=\sum_e(a_e-1)_+ .
$$
Fix an integer $j\ge0$. Write $f(X)=1$ if **some** triangular circuit has a filling on the set $X$ of faces with $s\le j$ and has **none** there with $r\le j$; put $f(X)=0$ otherwise. Such a circuit is called discrepant. All vertex counts use only the names incident to the faces in question. Extra names do not affect $f$, since every vertex and edge of the disc is on at least one of its faces. Let $P_m$ be the probability that $f=1$.

**Theorem 1.** In either model there are unique real coefficients $a_l$, $l\ge1$, such that, for every integer $L\ge1$,
$$
                    P_m=\sum_{l=1}^L a_l x^l+O_L(x^{L+1}).          \tag{1}
$$
Every individual $a_l$ is computable. For every fixed $j\ge J$, with $J$ the absolute constant in [A fixed reuse budget, (4)][K], the sequence of coefficients has exactly the halting degree in the following sense.

* A name for the sequence answers an input $(l,t)$, $l,t\ge1$, with a rational at distance at most $2^{-t}$ from $a_l$. **Every** such name computes the halting set.
* Some such name is computable with a halting oracle.

This is a statement about plain Cauchy names, with no modulus for the asymptotic error, no bits of the probabilities supplied, and no variation of $c$ or $j$. Computability of individual coefficients is nonuniform in $l$. The theorem does not follow just from noncomputability of the finite probabilities in [K]: information might have been confined to a remainder smaller than every power.

Here are the formal coefficients. For any face set $U$ put
$$
 k=|U|,\quad v=v(U),\quad q(U)=k-2v,\quad
 b(U)=\sum_{V\subseteq U}(-1)^{|U\setminus V|}f(V).
$$
In particular $q(\varnothing)=b(\varnothing)=0$. The automorphisms of $U$ are the permutations of its incident vertices preserving its face set, with **no circuit marked**. Write
$$
 \begin{split}
 R_{v,k}(x)&=\prod_{i=0}^{v-1}(1-i x^2)\ \cdot\
 \begin{cases}
 1,&\text{independent},\\
 \displaystyle\prod_{i=0}^{k-1}
 \frac{1-6i x^5/[c(1-x^2)(1-2x^2)]}
      {1-6i x^6/[(1-x^2)(1-2x^2)]},&\text{uniform}.
 \end{cases}
 \end{split}
$$
Then
$$
 a_l=\sum_{q=1}^l\ \sum_{[U]:\,q(U)=q}
          \frac{b(U)c^k}{|\operatorname{Aut} U|}
                        [x^{l-q}]R_{v,k}(x),                       \tag{2}
$$
with inner sums over isomorphism types. The sums are absolutely convergent with computable tail bounds, uniformly in $l$; this alone is not computability of their summands. The main steps are a strict support property for $b$, a decidable envelope for those supports, and an error argument justifying (2) for a global existence test.

## 2. Responses with a strict cost

We recall the inputs about fillings. An irredundant filling allows no coordinatewise decrease of its face counts, with at least one strict decrease, by another filling on the same boundary. Zeros are included. Descent gives such a filling without increasing either budget. Its required triples form a record $W$, with the boundary specified. A bare record is just its boundary face. Any other record omits its boundary face; add this face as a cap and split each vertex into the components of its link, obtaining the closed image $Y$. We use [A noncomputable rate function, §2][A] and [A third Brownian family, §§2–3][T]. Set
$$
 \mu(U)=-q(U)/2,\qquad
 d=(|W|+5)/2-v(Y),\qquad w=v(Y)-v(W).
$$
Then $d,w\ge0$, $d+w=(5+q(W))/2$. In $Y$ the faces are connected by adjacency across edges, links are connected, and all edges have degree at least two. Edges of degree greater than two are called branch edges; there are at most $18d$, of total degree at most $54d$. Edges and faces correspond bijectively with those before splitting. A heavy record, meaning one realized irredundantly with a face used at least three times, has $\mu(W)\le-1/2$ by [When a third use is forced, Theorem 1][F]. A witness to a discrepancy after descent is necessarily heavy: otherwise $s=r$.

For a state $Q$ (a set of old faces), define the following finite family of **responses** on any finite ambient set of names.

* If $f(Q)=0$, take all inclusion-minimal $R$ outside $Q$ with $f(Q\cup R)=1$.
* If $f(Q)=1$, fix one discrepant circuit of $Q$ once and for all at that state. Take all inclusion-minimal $R$ outside $Q$ giving that circuit an $r\le j$ filling in $Q\cup R$.

These are nonempty sets, not necessarily single faces. If $X\supseteq Q$ and $f(X)\ne f(Q)$, at least one response is contained in $X$. Every response has a generating record $W\subseteq Q\cup R$ with $R=W\setminus Q$. In the first case descend a witness at a discrepant circuit of $Q\cup R$: restricting to its faces together with $Q$ cannot create an $r\le j$ filling. In the second descend the $r\le j$ filling at the specified circuit. In both cases use minimality of $R$. We can fix one generating record for each response. These choices are not required to be effective.

**Lemma 2.** For every $Z\supseteq Q$, if $R\not\subseteq Z$, then
$$
                         q(Z\cup R)\ge q(Z)+1.                     \tag{3}
$$

**Proof.** The new faces are precisely $W\setminus Z$. In the second case the circuit is fixed on old names. A new bare face costs one unit of $q$; for a nonbare record use the fixed-circuit loss [T, (11)][T], with the cap counted as red. The loss for $\mu$ is at least $1/2$.

In the first case $W$ is heavy. By [Logarithmic islands, Lemma 3][I], the increment of $\mu$ is nonpositive and at equality the new faces are a shell. More precisely they form a triangulated triangle with fresh interior, minus one face whose boundary is the discrepant terminal circuit. The initial rim has an $s\le j$ filling using only $W\cap Z$, by the shell erasure in that lemma. The case of disjoint face sets is already strict by heaviness.

But $Q\cup(R\cap Z)$ is a proper partial addition to $Q$ and so has $f=0$. It contains $W\cap Z$. Hence there is an $r\le j$ filling of the initial rim there. Adding the shell to it uses each shell face just once and adds nothing to the excess, since these faces are outside $Z$. This gives an $r\le j$ filling of the terminal circuit in $Q\cup R$, a contradiction. This gluing assertion uses the individual face upper bounds of [A, §2][A], so it also holds for a shell whose two rims touch. $\square$

The quantifier over $Z$ is essential: (3) is not just a cost bound at the state where the response was chosen.

## 3. Strict support and a finite code

Use the notation $I_R(X)=1_{\{R\subseteq X\}}$. For $X\supseteq Q$ we have
$$
 f(X)-f(Q)=(f(X)-f(Q))
                  \left(1-\prod_{R\text{ at } Q}(1-I_R(X))\right). \tag{4}
$$
Expand the factor in parentheses by a fixed ordering of the responses. A nonempty selection has sign $(-1)^{1+\#\text{selected}}$. Drop in pairs the selections for which, at some index, the response there is already contained in $Q$ together with the earlier selected responses: toggle the **first** such index, whether selected or not. Neither the final union nor anything before that index changes. Thus one may scan the product, skipping or selecting, pruning a branch when the item to be scanned is already covered. All selections that remain add faces at each selected step.

For the resulting union $Q'$ including $Q$, split the remaining factor into
$$
                     f(Q')-f(Q) + f(X)-f(Q')
$$
on $X\supseteq Q'$. Recurse on the second term, starting initially at $Q=\varnothing$. Every block of selections enlarges the state. The finite recursion gives signed paths with a specified partition into nonempty blocks, a factor $f(Q')-f(Q)$ from the last block, and monomial $I_U$ for the endpoint $U$. Grouping by $U$ gives exactly $b(U)$ by uniqueness of subset inversion. No independence is used here.

**Lemma 3.** Every nonempty endpoint $U$ of such a path, including a prefix ending inside a block, satisfies
$$
            q(U)>q(V)\qquad\text{for every }V\subsetneq U.           \tag{5}
$$
It has at most $q(U)$ selected responses. In particular (5) holds whenever $b(U)\ne0$.

**Proof.** Keep the original responses and replay the additions starting with $V$ already present. When an addition is not swallowed, apply (3) with $Z$ the union so far, which contains the original state of its block. At least one addition is not swallowed. Taking $V=\varnothing$ counts all additions. $\square$

We next give a **decidable** outer class $\mathcal K_q$ for these endpoints, where $q\ge1$. Decidability at given size is important; the definition will not use a word problem. Set
$$
 H=10^6(q+5)^3,\qquad
 P_q(k)=[1000(k+H+1)]^{H^5}.
$$
Require $q(U)=q$, (5), and the existence of an ordered partition of $U$ into at most $q$ nonempty layers with the following properties in each layer.

1. At most $H$ vertex names are old, i.e. also used in earlier layers.
2. Mark at most $H$ exposed triangle sides, counting incidences. Each unexposed side is paired with another via the equal named edge, and that edge occurs exactly twice in the layer. Glue only along these pairs, keeping vertex visits distinct unless identified by these gluings. This gives surfaces with nonempty boundary in each component, planar after separating the visits. Their total number of vertices exceeds the distinct names in the layer by at most $H$.

All tests are finite, using links, boundaries and Euler characteristics. The pairing prescription includes the option of exposing both sides of a two-sided edge. A single triangle can have all sides exposed.

**Lemma 4.** Every nonempty path endpoint of level $q$ belongs to $\mathcal K_q$. At size $k$ this class has at most $P_q(k)c_*^{-k}$ isomorphism types. For each member,
$$
              |b(U)|\le P_q(k).                                    \tag{6}
$$
The latter bound also bounds the number of surviving paths to $U$ with fixed orderings and tie choices, even if one starts by omitting some responses at each state.

**Proof.** Use the individual additions as layers. Every generating record $W$ lies inside $U$, hence $d+w\le(q+5)/2$ by (5). The increment $\Delta$ of $\mu$ at this addition is at least $-q/2$, by (3). The old list $Z$ includes the selections earlier in the same block.

For clarity, in the free-circuit case with a shared face, colour the shared faces red on $Y$, the cap and remaining faces white. In the fixed case also colour the cap red, using its already old names. Let $a$ be the number of mixed edges and $t$ the number of hits, on vertices off the red faces, on old names or on names earlier in that naming. The proof of [T, (11)–(12)][T] gives explicitly
$$
                   \Delta\le 54d+\tfrac12-a/6-t .                   \tag{7}
$$
Indeed the relative binary cycle dimension is at most one third of the white incidences on mixed edges plus $54d$, by propagation, and the Euler estimate subtracts half those incidences. At a vertex incident to both colours a transition occurs in its connected link. Thus at most $2a+t$ old names occur on new faces. With no shared face in the free case, the number of old names is just $\mu(W)-\Delta$; take $a=0$. A new bare face is immediate.

Cut all incidences on branch edges and mixed edges and omit the cap, exposing the ordinary surviving sides formerly paired to it. The number of exposed sides is at most $54d+a+3$: each ordinary mixed edge exposes only one white side. There is no closed component by connected face adjacency to the omitted cap. These regions are planar by [The powers beside the rate, Lemma 3][B]: they are subsurfaces of the planar pieces cut on branch edges, taking a slight inward displacement at split visits. A normalized vertex giving several visits in the layers' current surface has all those visits on the boundary: a closed link cycle untouched by the cuts would be a whole connected link of $Y$. Thus the vertex surplus over the actual names in this layer is at most $w+54d+a+3$. All bounds fit $H$.

To count an arbitrary member of the outer class, in every layer subdivide each exposed side with a private midpoint, splitting its incident triangle, one after another. Cone the doubled boundary circles to private apices. The results are simple triangulated spheres. Indeed different copies of an edge could occur only at exposed sides, which now have private midpoints; there are no loops, and the separated boundaries are circles, of length at least two before doubling. Distinct original faces have different named triples. This is the subdivision device of [T, (10)][T]. At most $H$ spheres per layer are produced, with at most $3H$ extra faces in total per layer.

At $F=2i+2$ faces the number of unlabelled simple triangulated spheres is at most
$$
            t_i=\frac{6(4i+1)!}{i!(3i+3)!}\le c_*^{-F}.
$$
Indeed mark an ordered face and remove it, using the ordered triangular-disc count recalled in [T, §1][T]; the marking only increases the count. For the bound use $\binom{4i}{i}\le(256/27)^i$ and the remaining rational factor at most one.

Here are crude bookkeeping details to make the tail effective. Order the components, record their sizes, and use canonical vertex indices within each chosen sphere. Give the lists of apices and, in reverse subdivision order, the midpoints with the two ends of the side to restore. Delete the cone stars, then undo the subdivisions in this order. Identify at most $H$ pairs of vertices to recover the names within this layer, then give at most $H$ correspondences to earlier names. Remaining fresh names need no ordering. Even with list lengths and the layer sizes this uses at most $100(H+1)$ integers per layer bounded by $100(k+H+1)$: vertices of the current spheres number at most $3(k+3H)$ and old names at most $3k$. These data suffice even if some lists describe inadmissible objects, which one can discard. The surface factors multiply to at most $c_*^{-k-3qH}$. With $c_*^{-1}<4$ the asserted count follows.

Write $\beta(U)=\dim H_2(U;\mathbb F_2)$ on the generated complex. In a layer coefficients of a binary cycle propagate across all paired edges except possibly those already used by earlier layers, when counting the increase of the dimension on adjoining that layer. There are at most $H^2$ such interruptions since both ends are old and each paired edge occurs just twice. There are at most $H$ components before the interruptions. Restriction to the layer has kernel the old cycles, so
$$
                         \beta(U)\le q(H+H^2).
$$
In a generating record the binary boundary of the set of required faces, **ignoring multiplicity**, is supported on the cap edges and at most $18d$ branch edges. Thus inside $U$ the number of choices for a record with its circuit is bounded by
$$
           D=(3k+1)^{18(q+5)+10}\,2^{q(H+H^2)}.
$$
Indeed choose the circuit and the short boundary; a boundary specifies a chain up to a binary cycle, and the bare choice fits as well. With the record list and block breaks given, the responses are determined by taking differences from the state at the start of each block. Skipped entries are determined by the ordering. At most $\sum_{i=1}^q (2D)^i$ paths result, below $P_q(k)$. This proves (6) and its path version. $\square$

## 4. From finite inversion to an asymptotic expansion

The formal summand in (2) comes from
$$
 \frac{b(U)(n)_v}{|\operatorname{Aut} U|}
       \begin{cases}
          p^k,&\text{independent},\\
          (Np)_k/(N)_k,&\text{uniform}
       \end{cases}
   =\frac{b(U)c^k x^{q(U)}}{|\operatorname{Aut} U|}R_{v,k}(x)        \tag{8}
$$
for $v\le n$ and $m\ge3$, with falling factorials. This is counting by the **unmarked** face image under injective naming, not by discs or by discrepant circuits. Finite subset inversion gives $P_m$ by summing the left side over all those $[U]$. We do not estimate the tail in $q$ by termwise absolute values in this finite identity.

First consider any fixed $q$. On $|x|\le1/[100(k+1)]$ the product $R_{v,k}$ has modulus at most $2$ for $v\le3k$. For example the sum of the perturbations of the first factors from $1$ is at most $9k^2|x|^2/2$, and the numerator and denominator factors in the second product have total perturbation at most $40k^2|x|^5$ there. Thus
$$
              |[x^h]R_{v,k}(x)|\le 2[100(k+1)]^h.                 \tag{9}
$$
For (2) a tail at fixed $q$ is bounded by the corresponding tail of
$$
             \sum_{k\ge1}2 P_q(k)^2[100(k+1)]^l(4/5)^k,             \tag{10}
$$
since $c/c_*=4/\sqrt{27}<4/5$. This is effective: the successive ratio is decreasing to $4/5$, so one can go to a rational ratio at most $9/10$ and then use the geometric bound.

### Stopping the products

Fix $L$ and put $h=L+1$. By [A, §4, (6) and the two cuts following it][A], for any prescribed $B_0$ we may retain only records with
$$
                   |W|\le C_0\log n,\qquad d+w\le D_0               \tag{11}
$$
besides the bare choices; the probability that the sample contains any discarded irredundant record from either budget is $O(n^{-B_0})$. Take $B_0>10h+20$, $D_0>(h+5)/2$, and enlarge both cutoffs as needed. The statement concerns all circuits at once. In (4) keep only responses with a retained generator, choosing such a generator. The states and responses are defined by the **actual** deterministic $f$, not by a modified filling test. On samples containing no discarded record the identity remains true at every $Q\subseteq X$: any required response present in $X$ has its generator there.

Stop when a selection first makes the level exceed $h$, including in the middle of a block. There is a useful precise interpretation of this stop. In expanding the product in (4), at a crossing leave the product of **all unscanned factors** intact. Its modulus on any sample is at most one. The earlier pruning is exact, since a covered factor is zero. A first crossing has absolute contribution at most the indicator of presence of the selected union, with no factor for subsequent choices. This follows by using the term from the product with the overall minus sign; the separate $1$ in (4) cancels the selection of nothing. Recurse only after completed nonempty blocks as in §3. In this way paths ending at level at most $h$ give a polynomial $D_n(X)$, and on the good event
$$
     |f(X)-D_n(X)|\le \sum_{\text{first-crossing prefixes}} I_U(X). \tag{12}
$$
No crossing prefix contains more than $h+1$ selections.

### Bounds for the stopped calculation

We detail the uses of [T, (13)][T] to control (12) and the discarded samples. Charge $p$ per distinct new face. Products of such charges upper-bound joint presence in both models, since sampling without replacement only decreases the successive probabilities when forcing presences. Old lists $Z$ during a bounded number of steps have $O(\log n)$ faces. For a **fixed** $b\ge0$, charge also $2^{b(\beta(Z\cup W)-\beta(Z))}$ for one step. For any fixed positive integer $u$, the total such charge when $q(Z\cup W)-q(Z)\ge u$ is at most
$$
                    2^{\beta(Z)}(\log n)^C n^{-u/2},               \tag{13}
$$
for retained heavy records on a free circuit, or retained records at a specified old circuit. Without the restriction on the increment one can use the same estimate with $n^3$ in place of $n^{-u/2}$. Here the old list can contain earlier selections in the same block, or even all the selections from a different path.

Indeed for a free circuit meeting $Z$ in a required face, and for a fixed circuit with any new requirements, use [T, (13)][T] with the loss cut $\Delta\le-u/2$. The size parameter there may be replaced by $C'\log n$: before summation the bound is $2^{\beta(Z)}(\log n)^{O(a+t+1)}n^\Delta$ by the white-surface count and the red binary boundary count, with (7) paying for all large $a+t$. The all-old cases use the same binary boundary count, and bare cases are direct. For free records without shared faces start with [A, (6)][A], at most $(\log n)^C n^{\mu(W)}$ at the specified parameters. In naming the actual vertices, each of $t'$ hits on old names costs at most $(C\log n)^2/n$ including choices of positions, and $\Delta=\mu(W)-t'$. The dimension increase is $O_{D_0}(1+t')$: cut the bounded branch incidences and the cap, and interrupt propagation across old edges in the new pieces. Their endpoints occupy $O_{D_0}(1+t')$ positions after splitting, and there are only linearly many such edges by simplicity and planarity after the boundary subdivisions. Thus the dimension weight causes only a constant to the power $1+t'$. The resulting sum has bound (13) by geometric summation, and the unrestricted bound follows too.

In applying (13) successively we can absorb the extra factors of $2^{\beta(Z)}$ backwards, increasing the fixed dimension multiplier by one at each reverse step. The initial dimension is zero. To count a path it suffices to sum over its generating records with block breaks. In the final, unfinished block of a crossing prefix the last selected item determines the point of stopping. In (12) all increments are positive integers. Specify the increments before the crossing, with sum $i\le h$, then ask for increment at least $h+1-i$ at the crossing. There are boundedly many specifications. Consequently the expected right side is
$$
                         O(n^{-(h+1)/2}(\log n)^C).
$$
For $\mathbb E|D_n|^2$ take two paths, adding all records of one before the other, and use the unrestricted version of (13) at most $2h$ times. This gives $O(n^{6h}(\log n)^C)$. The specified circuit in a killing block is always determined by that path's own earlier state; if necessary one could pay a further logarithmic power to choose it on old names. Cauchy–Schwarz with the discarded probability now gives
$$
                        P_m=\mathbb E D_n+O(x^{L+1}).              \tag{14}
$$

### Recovering the coefficients

For endpoints $U$ of size at most $C_0\log n$ and level at most $h$, the coefficient in $D_n$ equals $b(U)$. In fact, any contributing path in either expansion implies (5). Every response in the scan with its union still inside $U$ has its generating record inside $U$, and thus meets (11) by (5) and $d+w=(5+q(W))/2$ for nonbare records. A response outside $U$ cannot be selected on such a path or be covered by its earlier selections. No contributing path to $U$ crosses the stop by (3). This proves the equality, using the same relative order in both scans.

Larger endpoints still at these levels have negligible total expected absolute contribution by the path version of Lemma 4 and the geometric tail in (10), taking $C_0$ large. Here $(n)_v\le n^v$ and the uniform-order charge is at most $p^k$, so no Taylor approximation for large endpoints is needed. On sizes at most $C_0\log n$, use (8) and (9), with $100(k+1)x<1/2$ for large $m$. The remainder after total order $L$ sums to $O(x^{L+1})$ by (10) with the power of $k+1$ increased by one. The omitted coefficient tails are just as small by enlarging $C_0$. Together with (14) this proves (1)–(2); uniqueness follows by taking successive limits along $x=2^{-m}$.

## 5. What is effective, and what needs a table

For a finite input $U$ the predicate $f(U)=1$ is computably enumerable. Only finitely many circuits on the incident vertices need to be considered. The $r$ test is decidable by enumerating to area $|U|+j$. For the $s$ test enumerate finite triangulated discs and their vertex namings without an area limit. A halting oracle thus evaluates every $b(U)$ by finite subset inversion. To compute (2) to a given accuracy, use (10) and enumerate all unlabelled sets at the remaining finite sizes. Their vertex counts are at most three times their sizes; isomorphism and automorphism orders can be found by permutation search. This gives the degree upper bound.

For fixed $l$ alone no oracle is needed. In evaluating the terms of (2) it suffices to consider $U$ satisfying (5), and therefore all records contained in any such $U$ have $d+w\le(l+5)/2$ apart from the bare case. By [A, §2][A] there are only finitely many topological schemes at this bound for heavy records. On each scheme the meridian-count problem has only finitely many minimal vectors in the coordinate order, by Dickson's lemma. As detailed in [K, §2][K], the puncture test and realization back in the edge graph imply a finite common upper bound $C_l$ on all individual multiplicities of these irredundant witnesses. We need not find the schemes for the particular input. Hard-code just one such bound.

For **every** subset of the $U$ being tested, a positive discrepancy would admit such a heavy witness after descent. So the area bound $C_l|U|$ suffices for the positive test in computing $f$ on all those subsets. Keep the exact finite $r$ test. This computes $b(U)$ on all needed sets. The tail calculation was already effective, proving computability at each fixed $l$. Nothing here gives an algorithm producing the hard-coded constants as $l$ varies.

## 6. Removing all cancellations

Suppose a name for the entire coefficient sequence is given. We show by effective induction on $q$ how to decide $b(U)$ on any particular finite input of level $q$, **not** just sums of $b(U)$ at that level. At levels $q\le0$ the answer is zero by Lemma 3. At positive levels it is also zero outside the decidable class $\mathcal K_q$.

Assume we already have the procedure through level $l-1$. Subtract from $a_l$ all lower-level contributions in (2), using that procedure and (10). The constant term of every $R_{v,k}$ is one, so the remaining number is
$$
                 \sum_{[U]\in\mathcal K_l}
                           b(U)\frac{c^{|U|}}{|\operatorname{Aut}U|}.
$$
For each such $U$ compute the integer
$$
                  h(U)=\sum_{V\subsetneq U}b(V).
$$
This sum is over actual subsets, not isomorphism types. Every term is known by strictness (5). Since $h(U)=f(U)-b(U)$, its absolute value is at most $1+P_l(|U|)$ even though the naive evaluation has exponentially many terms. Hence we can **add back** the corresponding weighted sum of $h(U)$ with an effective tail, for example twice (10). We now have a Cauchy name for
$$
             H_l=\sum_{[U]\in\mathcal K_l} f(U)\omega(U),\qquad
                    \omega(U)=\frac{4^{-|U|}}{|\operatorname{Aut} U|}.
                                                                      \tag{15}
$$
Each use of a lower-level procedure on a finite truncation requires only finitely many recursive calls, at strictly decreasing levels. There is no need to decide which members of the outer class actually support a nonzero Möbius coefficient.

Given a target $U\in\mathcal K_l$, run the following tests in parallel.

1. Search for the positive witness to $f(U)=1$.
2. Enumerate all positive members of $\mathcal K_l$ **other than** the isomorphism type of $U$, without duplication. Let $s_t$ be their accumulated rational mass after $t$ steps, using dovetailing. From the name for (15) request a rational $r_t$ at error at most $2^{-t}$. Answer $f(U)=0$ as soon as
   $$
                           r_t+2^{-t}-s_t<\omega(U).                \tag{16}
   $$

All comparisons in (16) are exact rational strict comparisons. If $f(U)=1$, the left side is always at least the positive weight of the target and the first test eventually succeeds. If $f(U)=0$, the accumulated mass tends to $H_l$, so the second test succeeds. There is no comparison of a real number with zero for equality and no possible false negative. Now $b(U)=f(U)-h(U)$, completing the induction.

Finally, for an arbitrary finite face set $X$ compute $f(X)$ by summing $b(U)$ over **all** its subsets. No level beyond $|X|$ is required, even if $q(X)$ is small or negative. Use [K, §3, (4)–(5)][K]: from a halting input one effectively obtains a finite list $X$ with a triangular circuit $T$, the only unfilled three-clique of its face-generated graph, such that on halting $T$ has an $s\le J$ filling, and otherwise it has no filling. Here “unfilled three-clique” means not itself a face. A circuit with a filling must be a clique in that graph. For $j\ge J$ first perform the finite $r\le j$ test at $T$. If positive answer halting. Otherwise answer halting precisely when the computed $f(X)$ equals one. This proves the lower degree assertion and finishes Theorem 1. $\square$

The argument used only the fixed finite encoding from [K], not any uniform access to its sequence of finite probabilities. The degree survives passage to the asymptotic coefficients because the equal-level obstruction was removed before decoding, not because the expansion could be evaluated at a nonasymptotic size.

## References

* [A] [A noncomputable rate function][A], §§2 and 4.
* [B] [The powers beside the rate][B], Lemma 3.
* [F] [When a third use is forced][F], Theorem 1.
* [I] [Logarithmic islands and exponential tails][I], Lemma 3.
* [K] [A fixed reuse budget and a sharp precision test][K], §§2–3.
* [T] [A third Brownian family and all the mean coefficients][T], §§1–3.

[A]: a-noncomputable-rate-function.md
[B]: the-powers-beside-the-rate.md
[F]: when-a-third-use-is-forced.md
[I]: logarithmic-islands.md
[K]: a-fixed-reuse-budget.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
