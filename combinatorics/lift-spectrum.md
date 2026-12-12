# The divisibility spectrum of exact lifts of fractional MDS codes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 把每个字母均匀拆成 $H$ 个小字母，要求一个分数码的每一格都恰好细分成指定数目的真码字。总量为整数只是第一关：固定几位小字母后，相应的局部表仍要能整分。我们给出一族可算的整格检验，判定一张固定有理表的所有充分大倍率。若只知道表的公分母 $D$，则对任意大的原字母表，充分大倍率的普适条件恰好是：线和问题看 $D\mid H^2$，其余情形看 $D\mid H$（强度一也看后者）。还给出同时适用于全部原阶的标号细分数的对数公式。这里「充分大」的起点可依赖 $D$，不是说最小倍率一定就是上述整除条件允许的第一个数。

## 1. Exact lifts

Let $d=k+t$ with $k,t\ge1$. A rational fractional MDS code on $[N]^d$ is an array of nonnegative rational numbers $w_P$ indexed by words $P$, summing to one over every fibre with $k$ coordinates fixed. Thus $\sum_P w_P=N^k$. Let $\mathcal P$ be its positive support. A **lift of factor $H$** is an index-one orthogonal array of strength $k$ on the fine alphabets $[N]\times[H]$: every tuple on any $k$ positions occurs exactly once, and precisely $H^k w_P$ words have coarse word $P$. The coordinates and symbols remain labelled.

For a set $I$ of $u$ positions, $1\le u<k$, fix coarse letters $a$ there. Form the integer matrix $A_{I,a}$:

* the columns are $P\in\mathcal P$ extending $a$;
* the rows are all coarse $k$-tuples on sets of positions containing $I$, extending $a$;
* the entry is one for containment of the row in the column, zero otherwise.

Let $\ell_{I,a}$ be the order of the all-one vector modulo the integer column span, with order one for the zero class. It is finite and divides any common denominator $D$ of $w$, as seen by using column coefficients $D w_P$. The orders can be computed by integer elimination.

**Theorem 1 (one fixed array).** The following tests are necessary at every $H$ and sufficient for all sufficiently large $H$ depending on the array:
$$
 H^k w_P\in\mathbf Z\quad\text{for all }P,\qquad
             \ell_{I,a}\mid H^{k-|I|}\quad\text{for all }I,a .          \tag{1}
$$
Consequently the set of feasible factors agrees, up to finitely many exceptions, with the multiples of one computable integer. For each prime take the maximum of the ceilings of its valuations in the least denominator divided by $k$ and its valuations in the link orders divided by the respective $k-|I|$.

**Theorem 2 (uniform over the original order).** Fix $k,t$ and a common denominator $D$. For every sufficiently large $H$, with threshold depending only on $k,t,D$, **every** array with $D w_P$ integral, of every order $N$, has an exact lift of factor $H$ if and only if
$$
 \begin{cases}
                D\mid H^2,& t=1,\ k\ge2,\\
                D\mid H,& t\ge2\text{ or }k=1.
 \end{cases}                                                       \tag{2}
$$
The obstructions proving necessity hold even without a largeness hypothesis on $H$. In both theorems one can also require a prescribed single fine word above each coarse cell of value one.

When $d=3$, $k=2$, the first case of (2) already holds for **every** factor by Hilton's outline Latin square theorem [H, Theorem 2.5]. The issue here is a criterion across dimensions and strengths. The explicit construction [F, Theorem 3] supplies particular factors bounded in terms of $d,t,D$ but does not characterize the spectrum. Our sufficient thresholds use an asymptotic decomposition theorem; no small numerical threshold is intended.

**Theorem 3 (enumeration).** Put $m=\binom dk$ and write $\mathcal L_H$ for the number of lifts. Under the sufficient conditions of either theorem,
$$
 \log\mathcal L_H =
        (NH)^k\big(t\log H-(m-1)\big)
            -H^k\sum_{P\in\mathcal P}w_P\log w_P
            +O(N^k H^{k-\xi})                                       \tag{3}
$$
for some $\xi>0$. In the uniform case the exponent, constant and threshold depend only on $k,t,D$, with no restriction on the growth of $N$. For a fixed array they may depend on that array. All logarithms are natural. The estimate concerns the logarithm, not a relative-error asymptotic for the count.

**First observations.** To see necessity of (1), fix *fine* values over $a$ and count the words through them by coarse pattern. On each row of $A_{I,a}$ the sum is $H^{k-u}$. The volume condition is immediate. For $k=1$ distribute the $H$ fine letters above each coarse letter into groups of sizes $H w_P$ for the incident patterns. Match the groups of each pattern arbitrarily across the positions. This gives
$$
                         \mathcal L_H=\frac{(H!)^{dN}}
                                     {\prod_P(H w_P)!}.
$$
Stirling's formula proves (3) since $|\mathcal P|\le DN$. An array of order $D$ supported on $D$ disjoint perfect matchings with weight $1/D$ gives necessity of $D\mid H$; for example take cyclic shifts in the second coordinate of the diagonal matching. We assume $k\ge2$ below.

## 2. Compatible integer data for the fine faces

For every $P\in\mathcal P$ and every set $I$ of $u<k$ positions we first construct integer arrays $M_{P,I}$ on $[H]^I$. These will count the fine words of coarse pattern $P$ through the indicated fine letters. They have the following properties:

1. $M_{P,\varnothing}=H^k w_P$, and summing $M_{P,I}$ in any one coordinate gives the corresponding smaller array.
2. For each coarse $k$-tuple $b$ on $B\supset I$ and each tuple $z_I$ of fine indices,
$$
                 \sum_{P\supset b}M_{P,I}(z_I)=H^{k-u}.             \tag{4}
$$
3. Entrywise,
$$
                     M_{P,I}=H^{k-u}w_P+O(1).                       \tag{5}
$$
The constants have the dependence in Theorem 3. In particular the entries are positive for sufficiently large $H$.

For the first theorem we use (1) and induct on $u$. Fix $I,a$ and write $A=A_{I,a}$. We regard the unknown array as vector-valued, one component for each column of $A$. Take an integer vector $v$ with $Av=H^{k-u}{\bf1}$. Starting at the constant table $v$, the required changes to its line sums belong to the integer kernel of $A$, by (4) at the preceding stage. These changes are compatible on intersections by induction.

We recall two elementary facts about prescribing line sums.

* With coefficients in any abelian group, compatible line sums have a table. For each axis use the basis consisting of one unit vector at an anchor and the differences of other unit vectors from the anchor. In the tensor product, each proper set of difference coordinates has its coefficients prescribed by any supplied margin retaining those coordinates, consistently. Set the remaining coefficients to zero. This is an integral change of basis, so the argument works also with group coefficients.
* For real vector data whose required line sums are $O(1)$ entrywise there is a solution of size $O(1/H)$. For each nonempty set $J$ of axes take the common projected data with those axes summed out, divide by $H^{|J|}$, extend constantly on $J$, and add with sign $(-1)^{|J|+1}$. Summing in a direction cancels all terms except the required line sum. Each term is $O(1/H)$, and if the data lie in a subspace, so does the result.

The first fact gives an integer solution after adding the changes to $v$. Applying the second fact to changes from the real constant vector $(H^{k-u}w_P)_P$ gives a real solution within $O(1/H)$ of that vector: its line errors are $O(1)$ by induction, and lie in the real kernel of $A$. The two solutions differ by a zero-line-sum array with values in $\ker_{\mathbf R} A$. Expand the difference in products of consecutive differences $e_j-e_{j+1}$ on all axes, times a fixed integral basis spanning this real kernel. Such a basis exists by rational elimination; the consecutive differences form a basis of the sum-zero space on each axis. Round the expansion coefficients to integers. At a cell only $2^u$ products at most contribute, and the kernel basis is fixed. Adding this rounded difference to the integer solution proves (5) while preserving all equations.

For Theorem 2 the argument can be made uniform. If $D\mid H$, simply use the constant arrays in (5). For $t=1$ and $D\mid H^2$ use those arrays up to $u=k-2$. At $u=k-1$ each link is bipartite: the columns are the possible pairs of remaining letters, and $w_P$ on them is a doubly stochastic matrix $W$. Split
$$
                    H^2 W=V_0+\cdots+V_{H-1}
$$
into integer matrices with row and column sums $H$ and every entry within one of $HW$. To see this subtract $H\lfloor HW\rfloor$ entrywise first. The residual has entries between zero and $H$, and margins $H$ times integer margins. With $j$ layers still needed, divide the current residual by $j$ and round to a zero-one matrix preserving its integral margins. Such rounding follows by alternating adjustments around even cycles of fractional entries, since no vertex has just one fractional entry. Entries zero or $j$ in the residual force zero or one respectively, so subtraction leaves entries in $[0,j-1]$. Iterate and restore $\lfloor HW\rfloor$ to each layer.

Use $V_{\sum_{i\in I} z_i\bmod H}$ at the tuple $z_I$. Summing in any axis sweeps through all the layers, giving the required constant lower margin. This proves (4)–(5) with uniform bounds.

## 3. Splitting each coarse face

For each coarse $k$-tuple $b$ on $B$, the fine faces above it form a table on $[H]^B$. Colour its cells by the patterns $P\supset b$. They number at most $D$, with probabilities $w_P\ge1/D$ summing to one. We need exactly the prescribed margins $M_{P,I}$ for $I\subsetneq B$ in each colour. By (4) these are consistent with the fibre sizes, and the line targets are within a bounded distance of their expectations by (5).

Start all tables independently, colouring the cells independently using the given probabilities. A one-colour table is deterministic. By [R, Theorem 1 and §5], for each table with probability $1-o(1)$ there is a repair achieving the targets while changing only $O(\sqrt{H\log H})$ cells on each line. Use the same constant for every table in the uniform setting. In the fixed setting all data are fixed except $H$. The one-colour case automatically has its required counts by (4).

For each pattern $P$ consider its $m$ incident tables, one per $k$-set, before repair. They are independent. In the $d$ parts of $H$ fine labels, let $G_P$ be the $k$-faces coloured $P$. In its full labelled complex we require two estimates.

* For each fixed face the number of words through it with all **other** faces in $G_P$ is
$$
                  H^t w_P^{m-1}\big(1+O(H^{-1/3})\big).               \tag{6}
$$
* For each bounded rooted extension test of [K, Definitions 2.8–2.10] at the rank of [K, Theorem 7.3], at least a fixed positive fraction of all part-respecting injections of the free vertices satisfy its requested $G_P$ tests.

For (6) the stated main term is the expectation. In the second case each newly tested face contains a free vertex. Each injection succeeds with probability at least $D^{-r}$ if there are $r$ tested faces, because repetitions impose the same colour. For each normalized test, resampling one cell affects at most the fraction of injections querying it. This is $O(1/H)$ by exposing one free letter last, and the sum of these fractions is bounded by the number of queries per injection. Thus the sum of their squares is $O(1/H)$. The bounded differences inequality gives failure probability at most $2\exp(-c H^{1/3})$ for an additive tolerance $H^{-1/3}$ in any normalized count. The number of tests per pattern is polynomial in $H$. Moreover the line bound on the repairs shows that **any** such repairs affect at most an $O(\sqrt{(\log H)/H})$ fraction of injections in each test, by the same exposure. This is $o(H^{-1/3})$.

We need not take a union bound over $N$. Treat repair failure for a table and test failure for a pattern as separate bad events in the initial independent experiment. Link events that share a table. Each pattern uses $m$ tables and each table belongs to at most $D$ patterns. Thus the dependency degree is bounded in terms of $m,D$ alone, and all probabilities are uniformly $o(1)$ in the setting of Theorem 2. The symmetric local lemma yields good choices with probability at least
$$
                              \exp(-O_{d,D}(N^k)).                   \tag{7}
$$
Indeed if the degree is at most $\Delta$, fix $0<x<1$ with $x(1-x)^\Delta$ above every bad-event probability for large $H$. Conditional on avoidance of any collection of other events the bad probability is at most $x$, by induction: discard the at most $\Delta$ neighbours at a denominator cost at most $(1-x)^{-\Delta}$ and use independence of the rest. Multiply the conditional avoidance bounds for the $O_{d,D}(N^k)$ events.

Fix good choices and repair the tables. The $k$-face sets for a pattern have compatible lower margins by construction. Therefore they lie in the integer span of complete transversal $k$-graphs on $d$ vertices: apply the anchor-difference calculation of §2, supplying the coefficients for every difference set of size at most $k$ from these common margins. There are exactly $H^k w_P$ edges per projection class of $G_P$. Give every word with all faces in this graph the weight
$$
                             H^{-t} w_P^{1-m}.                       \tag{8}
$$
By (6) the sums at live faces are $1+O(H^{-1/3})$. We have verified the remaining hypotheses of [K, Theorem 7.3] for the complete $k$-graph on $d$ labels in the full part-respecting complex (exactly adapted to the trivial group). The vertex count is $dH$. One may take a sufficiently small fixed density parameter, then $H$ sufficiently large, since the extension densities and the bounds on (8) times $H^t$ are uniform. Decompose each pattern independently. A fine $k$-face belongs to exactly its selected colour, so the union of the decompositions is a lift. This proves the sufficiency assertions.

## 4. Counting and unit cells

Set $S=-\sum_P w_P\log w_P$. The good repaired colourings of §3 number at least
$$
                   \exp\big(m H^k S-O(N^k H^{k-1/3})\big).           \tag{9}
$$
Indeed every repaired table at $b$ has exactly $H^k w_P$ cells of colour $P\supset b$. The initial colouring differs at only $O(H^{k-1/2}\sqrt{\log H})$ entries per table, by counting lines in one direction. Since all positive probabilities are at least $1/D$, its log probability is $-m H^k S$ up to an error $O(N^k H^{k-1/2}\sqrt{\log H})$; each pattern enters $m$ tables. The possible initial tables per repaired table number at most $\exp(O(H^{k-1/2}(\log H)^{3/2}))$ by choosing the changes and their colours. Use (7), fixing one good repair per initial outcome. This proves (9).

Within a pattern let $M_P=H^k w_P$. The weighted deletion argument of [E, §§5–6], with the initial tolerance as in [O, §2], gives at least
$$
 \exp\left(M_P\big(t\log H+(m-1)\log w_P-(m-1)\big)
                         -O(H^{k-\xi})\right)                       \tag{10}
$$
decompositions. To specify the application, all available words have weight (8); the projection classes have equal size $M_P\asymp H^k$. The initial degree errors are $O(H^{-1/3})$. Two distinct faces lie in $O(H^{t-1})$ common words, and a requested face in a rooted extension involves a free letter, so the coefficient bounds in [E, (10)] are $O(1/H)$. All the extension and integer span hypotheses were checked in §3. Thus the stopped greedy argument applies with initial error exponent, for instance, $1/10$ and some positive stopping exponent as in [O, §2]. A completed list uses weight (8) at every step, giving the entropy term $-M_P\log(H^{-t}w_P^{1-m})$ before the ordering correction $-(m-1)M_P$. This is precisely (10). The constants are independent of the pattern in the uniform setting.

A lift recovers each colouring: at a fine face look at the coarse pattern of its unique word. Thus (9) multiplies the product of (10). The term $mH^k S$ in (9) loses $(m-1)H^k S$ to (10), leaving $H^k S$, as in (3).

For the upper bound expose a uniform lift by the $k$-faces of one projection class, in decreasing order of independent uniform priorities [E, §3]. For a word above pattern $P$ use comparison weight $w_P H^{-t}$ rather than (8). These positive weights on the allowed words sum to one at each fine face. Their negative logs summed over a lift give $(NH)^k t\log H+H^k S$ deterministically.

Here is the needed uniform codegree count in this exposure. At a fixed root face $e$ on $B$ there are at most $D$ possible coarse patterns. For each such pattern, consider competitors for which two distinct faces are covered in the lift by a common word. Let $U$ be the union of their coordinates and $b=|U\cap B|$. There are at most $H^{k-b}$ possible covering words: prescribe the $b$ fine letters of the overlap and choose the fine indices on any $k-b$ further positions in $U$, whose coarse letters are specified. Each covering word leaves at most $H^{d-|U|-k+b}$ choices for the competitor. Thus these exceptions number $O_{d,D}(H^{t-1})$ and have total comparison weight $O_{d,D}(1/H)$. All other competitors are available with probability $u^{m-1}$ given root priority $u$. The entropy chain rule compared with the normalized available weights, then Jensen, gives the upper correction per face
$$
         \int_0^1\log\big(u^{m-1}+O_{d,D}(1/H)\big)\,du
                  =-(m-1)+O_{d,D}(H^{-1/(m-1)}),
$$
as in [E, §3]. This proves (3).

If $w_P=1$, all coarse $k$-faces of this pattern have no other incident pattern. Its part of the lift is an independent full array of order $H$. One can relabel its fine indices within this part of the solution alone to include any designated word. By transitivity the fraction of choices containing that word is exactly $H^{k-d}=H^{-t}$. For $k=1$ the same argument applies to the independent matching. Requiring one word in every unit cell therefore costs at most $tN^k\log H$ in the logarithm, absorbed in (3).

## 5. An integer padding lemma

To prove that (2) is sharp we use partial arrays with a denominator obstruction detected on a few saturated fibres. The following lemma preserves the denominator under enlargement. It differs from an exact lift: here we add entirely new symbols and need only preserve the old entries.

**Lemma.** Fix any nonnegative integer array $U$ on the old alphabets $[s]^d$ with every $k$-margin at most $D$. For every sufficiently large outer order $N$ it extends to an integer array with every $k$-margin exactly $D$ by adjoining only words with at most $k$ old positions, with nonnegative multiplicities. Here the threshold may depend on the prescribed finite data.

*Proof.* Use the complex of part-respecting choices having at most $k$ old letters, with $d$ labels, and the complete transversal $k$-graph as template. The required multiplicity at a $k$-face is $D$ minus its usage by $U$ (zero usage outside the old faces). These data are consistent. Taking new anchors in every part in the tensor calculation of §3 gives the integer span in the complex: every retained term has at most $k$ differences, hence uses at most $k$ old positions.

Give an eligible word with exactly $k$ old positions the weight of the required multiplicity on its old face divided by $(N-s)^t$. Give any other eligible word weight $D/(N-s)^t$. The sums on old faces are exact. At any other face, extensions using only new letters in the remaining coordinates give sum $D$, and the additional contributions are $O_{d,D}(s/N)$ for large $N$. Every rooted test admits all injections taking free vertices to new letters outside the fixed images: restrictions on the fixed subfaces are already satisfied, and any newly tested $k$-face has positive multiplicity. Thus the integer span, regularity and extension conditions hold with a sufficiently small fixed density parameter for large $N$.

Use [K, Theorem 3.1] with one trivial-group template, scalar one on its $k$-sets. This permits a target with multiplicities: at each face the only nonzero atom is one, and the regularity sum is compared with the required integer multiplicity [K, Definitions 2.22, 2.25, 2.37]. The resulting decomposition gives the claimed array. $\square$

## 6. Exact obstructions for every denominator

Assume $D\ge2$; $D=1$ gives no restriction. All partial weights below have denominator dividing $D$. Apply the padding lemma to the partial weights times $D$, then divide by $D$. An old $k$-face of weight one is saturated: every positive word through it is one of the original words. Thus all equations on such faces survive in the padded support. We will produce arrays of least denominator exactly $D$.

**At least two coordinates outside each face: $t\ge2$.** Fix $k-1$ positions at specified old symbols, and use the following fractional matching on three of the remaining positions, with index $j$ cyclic modulo $D$. The three alphabets have labels $A_j,A_*$; $B_j,B_*$; $C_j,C_*$. Use
$$
 \begin{array}{c|c|c}
          &\text{triple}&\text{weight}\\ \hline
    X_j &(A_j,B_{j-1},C_*)&1/D\\
    Y_j &(A_j,B_j,C_j)&1-1/D\\
    Z_j &(A_*,B_*,C_j)&1/D .
 \end{array}                                                        \tag{11}
$$
If more positions remain, copy the third coordinate into each. Every one-letter marginal on the free positions is one. In particular the resulting partial array is valid, since any $k$-set uses at least one free position.

In a lift fix one fine tuple above the $k-1$ specified letters. The counts $x_j,y_j$ of words above $X_j,Y_j$ through it must satisfy
$$
              x_j+y_j=H,\qquad x_{j+1}+y_j=H,\qquad \sum_j x_j=H .
$$
Indeed these are precisely the saturated equations at $A_j,B_j,C_*$. Thus $D\mid H$.

**One coordinate outside each face: $t=1$.** Fix $k-2$ old letters and use three free coordinates. We now realize the same equations as **line sums** on a three-dimensional partial table. This step is necessary: in such a table two positions rather than one are fixed in a saturated test. The desired equations are
$$
                 X_j+Y_j=1,\qquad X_{j+1}+Y_j=1,\qquad
                                  \sum_j X_j=1,                     \tag{12}
$$
with $X_j=1/D$, $Y_j=1-1/D$. Assign the three families of equations respectively to directions $1,2,3$. Each variable occurs at most once per direction. Put each variable $V$ at its own central cell, using distinct fresh symbols in each coordinate. For each equation $E$ of direction $a$ designate a line parallel to $a$ with fresh constant symbols $b_E,c_E$ in the other two directions $b,c$, in cyclic order $(a,b,c)$.

For each incidence $(V,E)$ insert the following path of five cells, the first its existing centre, written in that order of axes:
$$
 \begin{array}{c|ccccc}
    &0&1&2&3&4\\ \hline
  a &a_V&u&u&v&v\\
  b &b_V&b_V&b_E&b_E&b_E\\
  c &c_V&c_V&c_V&c_V&c_E\\
 \text{weight}&V&1-V&V&1-V&V .
 \end{array}                                                        \tag{13}
$$
The letters $u,v$ are fresh and private to that incidence. All fresh symbols on an axis are mutually distinct except for the specified reuses. Take the original alphabet size large enough to accommodate the labels.

The only lines containing at least two occupied cells are the consecutive steps of these paths and the designated lines of (12). Indeed within a path this follows from (13). Across distinct paths, two common centre symbols are possible only at the same centre and the first steps, which use distinct directions. Two common equation symbols occur only at the last cells of incidences of the same equation. Sharing both a centre symbol and an equation symbol would require the same incidence. Private symbols never agree across paths. Consequently every line has sum at most one; the path steps and the designated equations all have sum exactly one. Any $k$-set uses at least two free coordinates, so this too defines a valid partial array.

After padding, fix fine indices at the $k-2$ original fixed positions. On a saturated line the counts of lifted words through these indices have total $H^2$. The four successive pair equations force equality of the counts at the centre and at the last cell of each path. The designated lines therefore impose (12) on the central counts with $H^2$ in place of one. As in (11), this forces $D\mid H^2$. This includes $k=2$, when no fine index was fixed.

These obstructions prove necessity in Theorem 2. For example, when $t\ge2$, $k\ge2$, a denominator four array can force $4\mid H$ even though the volume test only asks for $2\mid H$. For line sums with $k\ge3$, denominator eight can force $4\mid H$ while the volume test permits $H=2$ and every integer congruent to two modulo four. The obstructions persist at arbitrarily large factors failing the relevant link test.

## References and dependencies

* [F] [Fractional MDS embeddings and exact lifts of rational distributions](fractional-mds-lifts.md), especially §§4–5.
* [R] [Repairing dense coloured arrays one margin at a time](dense-margins-repair.md), Theorem 1 and §5.
* [E] [Entropy of MDS completions with prescribed entries](counting-mds-extensions.md), §§3–6.
* [O] [Counting incomplete orthogonal arrays up to the first admissible order](entropy-one-large-hole.md), §2.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900), especially [Definitions 2.8–2.10](https://arxiv.org/pdf/1802.05900#page=11), [Theorem 3.1](https://arxiv.org/pdf/1802.05900#page=18) and [Theorem 7.3](https://arxiv.org/pdf/1802.05900#page=54).
* [H] A. J. W. Hilton's outline-square theorem as stated in T. Kemp and J. Lefevre, [Further results on latin squares with disjoint subsquares using rational outline squares](https://arxiv.org/pdf/2505.07252#page=4), Theorem 2.5.
