# Compression at the missing corner
## Two independent diagonals of short cycles

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　从三阶排列矩阵删去右下角，再禁止单位阵。穿过缺口的两个短圈可能在所有保留位置上互不相交，不能靠旧的标记秩估计把它们一起删掉。这里保留这些短圈，证明两条对角线的标记各自能认出原子句；一枚边标签几乎能同时读出相邻两角的标记。把长圈当成条件信息，用三步计数和张杨非香农信息不等式排除饱和。所得相对不可删数上界为 $`n^{70/53+o(1)}`$，不要求相邻角点对的数量另受限制。下界仍为 $`n^{5/4}`$ 量级；本文不处理仅要求照顾较早子句的有序版本。

## 1. The distinction at the hole

Let Q consist of the six words obtained by erasing the starred position of a permutation matrix:

```math
                      \begin{pmatrix}
                       x & a & s\\ b & y & u\\ w & v & *
                      \end{pmatrix}.                                  \tag{1}
```

Omit from Q the word with $`x=y=1`$ to obtain P. Put $`R=(P\times\{0\})\cup(Q\times\{1\})`$. An eight-tuple of Boolean variables, possibly repeated, is a clause. A list counted by $`\operatorname{NRD}(P\mid Q,n)`$ on n variables has, for each clause, a witness giving the omitted word on it and a word of P on **all** other clauses. For ordinary non-redundancy the witness must violate the chosen clause and satisfy all others.

**Theorem 1.** For the above three predicates,

```math
 \operatorname{NRD}(P\mid Q,n)\le n^{70/53+o(1)},\qquad
 \operatorname{NRD}(R,n)\le n^{123/53+o(1)} .                          \tag{2}
```

The same relative bound holds after permuting positions provided the erased bit of the target permutation is one.

These are $`P_1,Q_1,R_1`$ of [Brakensiek et al., §5.2](https://arxiv.org/pdf/2610.38664v1#page=20), which gives upper exponents $`5/3,8/3`$. See [Two visible entries](two-visible-entries-of-a-punctured-permutation.md) for $`4/3,7/3`$, and [Two parabolas](two-parabolas-for-the-punctured-identity.md) for lower exponents $`5/4,9/4`$. The proof will use the sign installation from [Intersecting cycles](intersecting-cycles-in-boolean-bck.md), cited as [C]. It adapts the side argument of [Three-step counts](three-step-counts-without-complete-links.md), cited as [T]; the distinction here is that most edges in that argument will be **virtual**. The proof does not give (2) with only an upper triangular witness condition.

It suffices to prove the first bound. Indeed on witnesses to ordinary non-redundancy of R, violations of Q account for $`O(n^2)`$ clauses: test the first two row and column sums against one, then test $`su=0`$. These equations characterize Q on Boolean inputs, and a failed test on one clause gives a nonzero multiple of its unit vector, in the common space of evaluations of polynomials of degree at most two. Group all remaining clauses by the variable used in the switch. Within a group all its witnesses set the switch to zero and give relative non-redundancy.

Separate the labels of variables by position (at most $`8n`$ labels). We use real column vectors of bit values on the witnesses. In each clause i the product of the columns in any two nonaligned positions (different rows and different columns) is

```math
            \pm e_i+\text{an affine column},                          \tag{3}
```

where $`e_i`$ is the ith unit vector. Indeed the product specifies one permutation; indicators of permutations related by one swap sum to the entry they share, and the erased entry is affine. Consequently one may discard $`O(n)`$ clauses to ensure every pair of labels at nonaligned positions identifies at most one clause. For each position pair the count of repetitions beyond first occurrences is at most the dimension of the affine space by (3), and we take the union of these deletions. This property is hereditary, as is the witness condition.

We call $`x,a,y,b`$ the corners, in that cyclic order, and $`s,u,w,v`$ the sides, corresponding respectively to $`xa,by,xb,ay`$. All four side bits are one minus the sum of the bits at their endpoints. Exchanging x with y or a with b, independently, with the corresponding permutation of sides, preserves all the conditions.

## 2. When two cycles are cheap

Call the nine positions the edges of the bipartite graph with row and column vertices. A cycle means a simple cycle; its **trace** consists of its edges other than the star. For a set U of labels a clause is double if the labels in U contain the traces of two distinct cycles on that clause. We first record the local estimate

```math
             \#\{\text{double clauses}\}\ll N^{5/3}\log(2N),
                        \qquad N=\# U\ge1 .                           \tag{4}
```

There is no bound on labels off U. The loss here compared with estimates for nine bits is harmless. Work separately for each fixed choice of the two cycles, restricting to the corresponding clauses and witnesses. The omitted positions form a forest. Indeed the union before erasure has at least six edges; with six it is a two-by-three rectangle or its transpose, and one full omitted line plus at most the star contains no cycle. With more than six at most three positions are omitted. Thus the missing entries are affine in the retained ones by solving at leaves.

Here are the counting details. On each position we may identify labels with identical columns on this sublist. On a fully retained line (row or column), the distinct pairs of columns opposite a fixed column z of that line form a matching since any two entries determine the third. If its size is at least J, the z columns from such triples have rank $`O(N\log(2N)/J)`$ for $`1\le J\le N`$. Indeed pick a basis modulo constants and insert the entire matching of each pivot in turn into a graph on the other two sets of labels. Regard one endpoint column as negated. If an inserted edge were within an old component, the difference of its endpoint potentials, namely $`1-z`$, would already be in the old span with constants. Charge an endpoint of a smaller old component: it is charged at most once per insertion and its component size at least doubles. This proves the assertion, as also used in [Six fifths, §2](six-fifths-for-boolean-bck.md).

Consider first two rows with the left row (in a two-line description) fully retained and at least two positions retained on the right, **including** the color other than the two target colors. Columns as lines work identically. Rename the colors so that the left and right target colors are 0 and 1 and the retained third color is 2. Group by the left target column's matching size in dyadic intervals $`[J,2J)`$. The w clauses in one group satisfy

```math
                w\ll N^2\log(2N)/J .
```

Indeed the product of the two target indicators is the unit vector, and the right target indicator is affine in retained columns. There are at most $`2NJ`$ distinct left triples. In each such group of equal left triples name every earlier-later pair by the right color-2 label of the earlier clause. At the later witness the earlier right color must be 2. For fixed name the later right color-1 indicators are independent: there is at most one pair for each later clause (test two proposed earlier clauses at one of their own witnesses), and at any other later witness with this name the earlier right color is 2. The common left triple of that pair cannot have color 2 there, so its later right color cannot be 1: that would force another target. This gives at most $`O(N^2)`$ pairs. Cauchy gives $`w^2\ll NJ(w+N^2)`$. Using this when $`J\le N^{1/3}`$ and the first estimate otherwise, with the geometric sums, proves (4) in this case.

If a full row and column meet in a retained corner z and all four corners are retained, the same conclusion holds. A matching size above $`N^{1/3}`$ on either line suffices by (3) applied at z and the opposite corner. Otherwise for each z the two lines together have at most $`N^{2/3}`$ possible triples of data (z and the two pairs). They determine the two corners adjacent to z and hence, by (3) with the affine terms also determined by the lines and the remaining corner, the number of clauses is at most $`N^{5/3}+O(N)`$. Here we are counting distinct products plus the dimension of the available affine columns, not assuming raw uniqueness after identifying columns.

There is one more case: the retained positions are the complement of a perfect matching containing the star. For example, omit $`a,b,*`$. Then

```math
                         x-y=u-w=v-s.
```

In the other case interchange the first two columns for this calculation only. Thus whenever one of the six real entries in a homogeneous solution has magnitude c, there are two mutually nonaligned retained entries each of magnitude at least $`c/4`$ (the pair need not contain the specified entry): either its own paired entry suffices, or in each pair some entry is large and the three cannot all be aligned. For this argument keep the **original** labels, not identified columns. We include the rank argument below.

For exhaustion, the union of two cycles has at least six edges. In the six-edge case it is a two-by-three rectangle or its transpose and the first argument applies even if one target bit was erased. In the seven-edge case the two absent positions cannot be aligned (a vertex of degree one is impossible). If one is the star use the first argument on rows one and two (the third color is retained on each). Otherwise, when neither is aligned with the star we have the perfect-matching case. When exactly one is aligned with the star, choose the two parallel lines avoiding the line through it and the star: one is intact, and the common third color is retained on both. When both are aligned with the star all four corners are retained and an intact row and column meet in a corner. With at least eight edges there are two intact parallel lines after erasure, or the first argument applies with the third color retained.

**A projection estimate.** For the six entries above, or all eight with the usual flow equations, take the homogeneous real space of assignments to the retained labels giving zero row and column sums after completion on every clause. In the eight-entry case we need the following property: if c is the largest retained magnitude in a clause then there is a nonaligned pair of entries each of magnitude at least $`c/9`$. Orient the signed circulation according to its signs and decompose it into at most nine directed simple cycles, with positive coefficients, removing at least one edge at each subtraction. An entry of magnitude c belongs to a cycle of weight at least $`c/9`$. Some other retained edge of this cycle is nonaligned with it, **except** that the corner of a rectangle through the star may have only the two adjacent sides as retained neighbors. In that case the two sides are nonaligned with one another.

In both settings, if w clauses use m retained labels of minimum degree $`D=w/m`$ or higher, then the dimension r of this space satisfies

```math
                          r\le m^{o(1)} w/D^2 .                       \tag{5}
```

The requirement is $`d_z\ge D`$, not that the degrees equal the average number of occurrences, which is six or eight times D. To see the point of the exceptional corner, consider a threshold set U and count clauses admitting a whole cycle trace in U in the eight-entry case. For any one label in U, the number of **such cycles through it** might exceed $`O(|U|)`$ at that exceptional corner. But the large-value sum can be charged instead to nonaligned pairs, as follows.

Give a nonzero solution f weighted norm $`\sum_z d_z|f_z|^2=1`$. Put $`P=\lceil\sqrt{\log(2m)}\rceil+2,\ c=\max_z|f_z|`$ and $`U=\{z:|f_z|\ge c m^{-3/P}/9\}`$. We have $`w=O(m^2)`$ by nonaligned uniqueness. Clauses whose maxima are below $`c m^{-3/P}`$ contribute $`o(c^P)`$ to $`\sum_z d_z|f_z|^P`$. For each other clause take the pair guaranteed above. Its contribution is at most $`8\cdot 9^P`$ times the P-th power at the first member. A given label can be this first member in at most $`\#U`$ clauses by uniqueness. Thus

```math
        D\ll 9^P\# U,\qquad \# U\le81m^{6/P}/(D c^2).
```

The squared norm of evaluation at every label is at most $`m^{o(1)}/D^2`$. The sum of these squared norms weighted by $`d_z`$ equals r by an orthonormal basis, proving (5).

The centered witnesses (subtract $`1/3`$) belong to the homogeneous space, so $`w\le(1+r)^2`$ by (3), since all omitted entries are affine in the retained ones. In either setting this gives $`O_\xi(m^{4/3+\xi})`$ for arbitrary lists, for every $`\xi>0`$: otherwise take a sublist maximizing the ratio to that power. Its size parameter m must be unbounded; deleting a label with its clauses proves the required minimum degree. Equations (5) and $`w\le(1+r)^2`$ then contradict the ratio. This finishes (4).

## 3. Installing signs at the appropriate scale

Suppose the relative estimate in (2) fails. After the linear deletions in §1 take sublists maximizing $`t/m^p`$, where t is the number of clauses, m the number of used position labels, and p fixed strictly between $`70/53`$ and a violating exponent. Along a subsequence

```math
 D=t/m\longrightarrow\infty,\qquad
       \log_D m\longrightarrow g,\qquad 3\le g<53/17,\qquad
                d_z\ge D .                                          \tag{6}
```

The lower bound on g follows from (5). Use original volumes $`|U|_d=\sum_{z\in U}d_z`$ with total $`M=8t`$, unchanged throughout further deletions.

Fix a small $`\epsilon>0`$ and put

```math
      s_0=mD^{-1+\epsilon},\qquad R_0=mD^{-1+2\epsilon}.
```

By (4), whenever $`|U|_d\le R_0`$, the number of double clauses in U is at most

```math
    C\log(2m)\, |U|_d R_0^{2/3}/D^{5/3}\le m^{-a}|U|_d               \tag{7}
```

for a sufficiently small fixed $`a>0`$, since $`2g-7+4\epsilon<0`$. We can and do take $`a<\epsilon/100`$.

Here are the precise consequences of [C, §§3–6] that we use. After discarding $`o(t)`$ clauses, the flow space on the survivors, still on the m labels, is a sum

```math
                      K\oplus H,\qquad
       \dim H\le 2m^{a/6} M/s_0 .                                    \tag{8}
```

The space K is spanned by a family of signed marks. A mark is supported on labels of volume at most $`s_0`$; its values on each surviving clause vanish or alternate with absolute value one around a single cycle, then restricted to the retained positions. Each label lies in at most $`Q_0=m^{\kappa+o(1)}`$ supports, with $`\kappa=a^2/10^9`$.

We detail the adaptation, including what happens at the erased position. Use [C, (7)–(11)] with $`s_0,R_0`$ as cutoffs, $`M=8t`$, and the same powers of m in [C, (9)]. The required inequalities are $`s_0(1+m^{3a/100})\le R_0,\ R_0<m^2`$, and (7). An exact sign now means a sign on the retained positions **whose completion is also a sign**, so a forced magnitude two at the star is an error. A sign satisfying this condition and the flow equations is zero or a single cycle since no two vertex-disjoint cycles fit. In [C, (8)] apply the circulation decomposition to the completed matrix but take c to be the maximum on retained edges. If b and e are the largest and second largest cycle weights, every cycle has retained edges, $`b\le c\le b+8e`$, and for $`8e<u\le b`$ the threshold on the retained entries gives exactly the trace of the largest cycle with its signs. Its completion is valid. If $`e\ge u>0`$, we see two traces on the threshold set. This proves the same integrated cost bound as [C, (8)], without charging a label for the star.

Use [C, §4] verbatim on the retained supports, taking the clique of the **trace** in the splitting graph. A failed trimming requires two distinct traces in the union since equal traces are removed in full. The same applies in the proof of [C, Lemma 3]: off the failed and double clauses the rounded product on a clique is constant. Thus the installation, overflow and splitting costs [C, (10)–(11)] and the rejected-sign approximation [C, (13)] hold with these conventions. No use is made here of the complementary forest argument in [C, §5] for the rank of a product against one mark. That argument would fail at two short cycles meeting only at the erased entry.

At a fully split normal stage take K to be the span of the active signs restricted to their individual parts, as in [C], and H its weighted orthogonal complement in the current flow space. If (8) fails, by the trace identity choose a unit vector in H with maximum magnitude $`c\ge(2m^{a/6}/s_0)^{1/2}`$. Apply [C, §6] to this vector, with $`\lambda=c m^{-a/12}`$ and $`P=\lceil120/a\rceil`$. The volume above $`\lambda`$ is at most $`s_0`$, and $`M\lambda^P\le m^{-8}c^P`$ for large m. The threshold [C, (14)] therefore exists; a rejection gives exactly the final Hölder contradiction there. The finiteness estimate [C, (10)] forces a stop with (8). This uses the original measure even when labels become unused. Restricting a mark to its individual parts does not increase multiplicities at any label.

## 4. Two diagonals and a short description at each position

For every original label z write its witness column as

```math
 z=\tfrac13{\bf1}+h_z+\widetilde z,\qquad
              \widetilde z=\sum_\beta \sigma_\beta(z)c_\beta .        \tag{9}
```

Here $`\sigma_\beta`$ are the final marks, and the columns use **all** original tests in the list of (6). Indeed the centered tests are exact even before deletion. Apply (8) and take a fixed linear choice of coefficients in the spanning family for K. In particular all the coefficient columns $`c_\beta`$ and residual columns $`h_z`$ together span a space of dimension at most $`r\le m^{o(1)}t/D^2`$ by (5) on the original list. The residual columns alone span dimension at most $`\dim H`$.

On this test set take a common error space F spanned by constants, the coefficient and residual columns, their products involving a residual column, and the products $`c_\beta c_\gamma`$ for marks sharing a label, including equal marks. Products are entrywise. Its dimension is bounded by

```math
                   1+r+r\dim H + mQ_0^2=o(t).
```

In fact $`r\dim H/t\ll m^{a/6+o(1)} D^{-\epsilon}`$. Products of raw columns therefore agree modulo F with products of the corresponding tilded columns. Retain a sublist on which the $`e_i`$ are independent modulo F, losing only $`o(t)`$ clauses. For one additional purpose, fix any total order on the clauses, write $`N_i`$ for the space of functions vanishing at the ith and all later tests, and discard also the indices with $`e_i\in F+N_i`$. There are at most $`\dim F`$ of these by triangularity. We continue to evaluate on all the same tests, not restricting the quotient.

Fix an orientation for each of the fifteen cycles. Its **signature** at a clause is the list of all marks using that cycle on the clause, signed according to agreement with that orientation. A cycle with nonempty signature is active there. The four rectangles through the star are called short. Write $`X,A,Y,B`$ now for their signatures, indexing them by their unique corner in the upper left square. For instance X has trace $`xsw`$, and Y has trace $`yuv`$. All other cycles are called long. Each long cycle meets every other cycle on a retained edge: for a rectangle avoiding the star this follows from the forest complement, and a six-cycle and a rectangle share at least two edges (a rectangle meets the omitted matching in at most two). For two distinct short cycles only opposite corners have disjoint traces.

It follows that the products $`x_i y_i`$ modulo F use only the X and Y signatures. Likewise $`a_i b_i`$ uses only A and B. By (3) we have the following facts on the retained clauses:
* All four short signatures are nonempty.
* Each pair $`(X,Y)`$ and $`(A,B)`$ separately identifies the clause.
* The pair of tilded column values at any nonaligned positions also identifies the clause.

We next show that a raw label allows very few choices for **all** the signatures passing through it. This is not a consequence just of the low multiplicity, since an arbitrary subset of the marks could have appeared.

Take $`b_0=a/10,\ J=\lceil3/b_0\rceil`$. For any set S of at most J marks, let $`V(S)`$ consist of all labels belonging to every support in S. For nonempty $`V(S)`$ let its closure $`\mathcal C(S)`$ consist of the marks covering at least an $`m^{-b_0}`$ fraction of this set by d-volume. In particular $`S\subset\mathcal C(S)`$. For every active signature, ignoring the signs for a moment, there is a seed S among its marks such that its entire list belongs to $`\mathcal C(S)`$. Indeed start from the empty seed and insert an uncovered mark whenever necessary. Each insertion reduces the volume by a factor greater than $`m^{b_0}`$, while it starts at $`M<m^2`$ and always contains the labels on this trace. Thus at most J insertions are needed. Fix such a choice for each active signature on each clause.

For each mark $`\beta`$, let $`U_\beta`$ be the union of all $`V(S)`$ for the seeds of size at most J with $`\beta\in\mathcal C(S)`$. Then

```math
       |U_\beta|_d
          \le m^{b_0}(1+Q_0)^J|\operatorname{supp}\sigma_\beta|_d .
                                                                    \tag{10}
```

Indeed sum the intersection volumes with that support, observing that each label participates in at most $`(1+Q_0)^J`$ seeds. The factor on the right is below $`m^{a/4}`$, so (7) applies to every $`U_\beta`$. If two active signatures in one clause have intersecting closures of their chosen seeds, this clause is double in the corresponding $`U_\beta`$. Discard all such clauses, losing at most $`m^{-3a/4}Q_0 M=o(t)`$.

Now given a position label, indicate the cycles using it and list their seeds. Each full signature through the position is recovered by intersecting the marks through the label with its seed closure, since the closures are disjoint on this clause. The signs at this position determine the orientations. Thus the number of possible joint signatures through any fixed position label is at most

```math
                         2^{15}(1+Q_0)^{15J}.                         \tag{11}
```

We pass to limits in the following way. Let $`\epsilon\downarrow0`$, taking $`a\downarrow0`$ accordingly. For each fixed choice take m in the sequence of (6) sufficiently large for all the estimates just proved, with total loss below $`t/2`$, and so that the exponent in (11) relative to m tends to zero (since $`J\kappa=O(a)`$). Keep the most frequent pattern of active cycles, costing only a constant factor. All subsequent entropies are in base D, with limits taken along a further subsequence. In these units (11) costs zero.

## 5. Counting with virtual corners

The raw label in position z will be denoted by $`Z_z`$. Let $`\mathcal L`$ be the joint list of long signatures. For any fixed value of $`\mathcal L`$, the four tilded corner columns on a clause are determined by the respective short signatures separately. On such a class count the different pairs of tilded corner columns in the side positions s, u, w, v. We allow each pair to be refined by the raw side label as well; in particular **require** this refinement for the counted side w. Call the four counts $`e_s,e_u,e_w,e_v`$ and let the class have length l. We claim

```math
       l\ll e_w\quad\hbox{or}\quad
       l^4\ll e_w e_u e_v^2(e_s+e_u)\log(2m).                         \tag{12}
```

We will use all four versions under the exchanges in §1.

Take groups of tips k and centers i with equal tilded x and b columns and the same actual w label, $`k\ne i`$. For a fixed **tilded** y column run through all centers i having that column. At i insert the edges from the tilded a to the tilded y columns of all its tips in a bipartite graph. This is a matching by nonaligned uniqueness for tilded columns. We check carefully why the old-component argument of [T, §3] is still available.

On every witness for which $`y_i=1`$ except the ith, one has $`x_i=b_i=0`$, so $`w_k=w_i=1`$, forcing $`x_k=b_k=0`$ and $`v_k=0`$. On the ith witness $`w_k=0`$, so $`y_k=0`$ since otherwise k also attains the target. If $`a_k=1`$, then $`x_k=0`$ and $`b_k=1`$. This would give $`y_i b_k=e_i`$, impossible because $`y_i b_k\equiv y_i b_i=0\pmod F`$ by (9). Consequently $`a_k=0`$ on the ith witness and

```math
    e_i=y_i v_k=y_i(1-a_k-y_k)
            \equiv\widetilde y_i(-\widetilde a_k-\widetilde y_k)
                                                        \pmod F .
```

For the fixed tilded y of the centers this last expression is a difference of endpoint potentials **in the quotient space**. A path of earlier edges could express it only in the span of earlier unit classes. Each inserted edge therefore connects different old components, and a smaller-component charge gives at most
$`N_y(N_a+N_y)\log_2(2m)`$ insertions, where $`N_a,N_y`$ count tilded columns at the indicated positions. This proof works unchanged in every sublist.

To derive (12), remove the occurrences of each class of v-pairs having fewer than $`l/(2e_v)`$ occurrences. At least half the clauses remain. As in [T, (5)], on these clauses $`N_y\le 2e_v e_u/l,\ N_a\le 2e_v e_s/l`$ since all the b's, and likewise all the x's, in any fixed v-class are distinct as tilded columns. Cauchy on w-classes and the insertion count prove (12). For the exchanged versions the same calculation uses only the four corners with the side relation; it does not use the particular names of the two other sides in (1).

**Passage to conditional entropy.** For clarity, regularize the finite family of random variables consisting of the clause index, all raw labels by position and all cycle signatures. For each joint projection bin the fiber sizes in dyadic intervals on the current list, using one common initial list for all projections. Keep a simultaneous bin combination with at least an inverse polylogarithmic fraction of the clauses, and take the uniform probability on this sublist. For each projection its entropy differs from the base-D logarithm of its support size by $`o(1)`$: if the bin starts at b on a list of size l, support size is at most $`l/b`$, and each atom on the new list has probability at most $`2b\,\mathrm{polylog}(l)/l`$. The number of projections is absolute. Write H for the limits of all these entropies, passing to a common subsequence; conditional entropies are differences. All elementary entropy inequalities therefore still hold. In particular the clause index has entropy $`g+1`$, both opposite signature pairs have this same entropy, each raw label has entropy at most g, and from (11) all signatures using it have zero joint conditional entropy given this raw label.

Put

```math
             T=g+1-H(\mathcal L),\qquad
                    h_z=H(Z_z\mid\mathcal L)
                         \quad(z=s,u,w,v).
```

We obtain

```math
       T\le h_w\quad\hbox{or}\quad
       4T\le h_w+h_u+2h_v+\max(h_s,h_u),                             \tag{13}
```

and its three exchanged versions. Indeed choose one value of $`\mathcal L`$ supporting $`D^{T+o(1)}`$ clauses with at most $`D^{h_z+o(1)}`$ distinct raw side labels of each type. To see existence, the fiber counts for $`\mathcal L`$ are bounded by a polylogarithmic factor times their average by the bin argument. Discard fibers whose projection size onto some raw side exceeds its fiber average by a sufficiently large polylogarithmic factor; they carry less than half the clauses. Take a largest remaining fiber. For each z the average in question is the joint support size of $`(\mathcal L,Z_z)`$ divided by that of $`\mathcal L`$. Within the chosen fiber the two neighboring short signatures, hence both tilded corners, have at most $`D^{o(1)}`$ choices for each such raw label by (11). Apply (12) with all four refinements to obtain (13).

## 6. The long signatures

If no long cycle is active then $`T=g+1,\ h_z\le g`$ for all four sides. Relation (13) would give $`4(g+1)\le 5g`$, impossible. Now take any active long signature L and set

```math
                t_L=g+1-H(L).
```

A given signature uses at least one mark on its entire fiber, and this mark touches at most $`s_0`$ clauses. Hence $`t_L\le g-1`$ by the support-size interpretation of entropy in §5. For any position z in its trace,

```math
             H(Z_z\mid L)\le g-H(L)=t_L-1 .
```

Every short cycle meets the trace of L, so each of $`X,A,Y,B`$ has conditional entropy at most $`t_L-1`$ given L. Opposite pairs have conditional entropy exactly $`t_L`$, giving

```math
        2\le t_L\le g-1,\qquad
        1\le H(X\mid L),H(A\mid L),H(Y\mid L),H(B\mid L)
                     \le t_L-1.                                     \tag{14}
```

Whenever a side of L joins two short signatures, their joint conditional entropy is also at most $`t_L-1`$, by (11). In particular either one given the other and L costs at most $`t_L-2`$.

A six-cycle contains two adjacent sides of our corner square, say s and w after symmetry. The two raw labels there recover A and B, and each recovers X, with zero entropy loss in the limit. Thus

```math
           t_L\le H(Z_s,Z_w\mid L)\le 2(t_L-1)-1,
```

contrary to (14).

Call the rectangle on $`x,a,b,y`$ the inner rectangle. The four remaining long rectangles are outer rectangles, each using two opposite sides. Suppose one is active, say L on $`x,s,b,u`$. No perpendicular outer rectangle can be active. Indeed such a rectangle $`L'`$ shares with L a corner, say x by symmetry (if b is shared instead, trace the same argument from b via y to a). The raw label at x recovers X, L and $`L'`$ at zero cost. Given X and L one gets A at cost at most $`t_L-2`$; given A and $`L'`$ one gets Y at cost at most $`t_{L'}-2`$. Then the whole index would cost at most $`g+2(g-3)<g+1`$.

The possible other parallel outer signature is available on both s and u. Consequently its conditional entropy given L is at most

```math
          H(Z_s\mid L)+H(Z_u\mid L)-H(Z_s,Z_u\mid L)
                              \le t_L-2 ,
```

since together the two labels recover X and Y. The possible inner signature is shared by the labels at x and b, which together recover X and B. Since $`H(Y\mid B,L)\le t_L-2`$, one has $`H(X,B\mid L)\ge2`$, so the inner signature costs at most $`2(t_L-1)-2`$ given L. Thus

```math
       T\ge6-2t_L,\qquad h_s,h_u\le t_L-1,\qquad h_w,h_v\le T .
```

Use (13) counting on side s instead of w, so its opposite u is the repeated term. Its first alternative is impossible and the second gives $`4T\le3(t_L-1)+2T`$. Hence $`7t_L\ge15`$, contradicting $`t_L\le g-1<36/17`$.

## 7. The inner rectangle: a non-Shannon obstruction

Suppose L is the inner rectangle, with no other active long cycle. We have $`T=t_L\ge2`$. Put $`G=g+1`$, and abbreviate

```math
       r_Z=H(Z),\qquad c_Z=H(Z\mid L),\qquad
       p_{ZW}=H(Z,W),\qquad d_{ZW}=H(Z,W\mid L)
```

for short signatures. We write $`\bar p,\bar d`$ for the respective averages on the four adjacent pairs. In particular $`1\le c_Z\le T-1`$ by (14). Write

```math
    r_+=(r_X+r_Y)/2,\quad r_-=(r_A+r_B)/2,\quad
    c_+=(c_X+c_Y)/2,\quad c_-=(c_A+c_B)/2 .
```

Each $`r_\pm\ge G/2`$ by the opposite-pair property.

**Two charges for a side.** Return to the insertion proof of (12) before the last pruning. For a fixed value of L it gives, with the original classes on w,

```math
           l^2\ll e_w\big(l+N_y(N_y+N_a)\log(2m)\big).
                                                                    \tag{15}
```

There is a second choice for the count $`e_w`$: group by the two virtual endpoints and the **actual b label**, regardless of the w label. Use only tips $`k<i`$ for center i. On the suffix at i, if $`y_i=1`$, we have $`b_k=b_i=0`$. Hence $`v_k=x_k`$ there: if x alone among x and b is one, y at k must be zero since k cannot be the target, and if both are zero then exactly one of a and y is one. Thus

```math
 y_i v_k\equiv y_i x_k\equiv y_i x_i=e_i\pmod{F+N_i}.
```

The first equivalence uses the suffix, the second uses equality of the virtual x columns. We get the same potential difference as in §5. At each new center all earlier potential differences vanish modulo the current $`F+N_i`$, whereas the new ones do not. The doubling charge gives (15) again, now with $`\binom d2`$ instead of $`d(d-1)`$ insertions per class of size d.

Take the regularized fiber as in §5, requiring the projection-size estimates also for individual short signatures and for tuples such as $`(X,B,Z_b)`$; there are only finitely many extra projections. The two endpoint counts on the right of (15) have exponents at most $`T-1`$ by (14). Since $`T\ge2`$, the exponent of the bracket on the right is at most $`2T-2`$. Thus each of the two possible class counts has exponent at least two. For the first count we have the exponent bound $`h_w`$ from §5. For the second we have $`H(X,B,Z_b\mid L)`$. In particular

```math
 \begin{split}
      2&\le h_w\le d_{XB}+g-p_{XB},\\
      2&\le H(X,B,Z_b\mid L)\le d_{XB}+T-1-c_B.
 \end{split}                                                        \tag{16}
```

The first upper bound uses $`H(Z_w\mid X,B,L)\le H(Z_w\mid X,B)`$ and recovery of both X and B at w. For the second, the corner b recovers B and L, so $`H(Z_b\mid B,L)\le g-H(B,L)=T-1-c_B`$. Averaging over the four sides gives

```math
             \bar d\ge \bar p+2-g,\qquad \bar d\ge 3-T+c_- .          \tag{17}
```

In the second charge always take the actual label at the endpoint from $`\{a,b\}`$.

**The information inequality.** We use [Zhang–Yeung in the form of Dougherty, Freiling and Zeger, Theorem 3](https://arxiv.org/pdf/1104.3602#page=4):

```math
 I(X;L)\le 2 I(X;L\mid A)+I(X;A\mid L)+I(L;A\mid X)
                         +I(X;L\mid B)+I(A;B).
```

It applies before passage to limits and is homogeneous in the logarithmic units. The non-Shannon input is important: the two conditional entropies $`H(L\mid X,A)`$ and $`H(L\mid Y,A)`$ cannot in general be jointly bounded by $`H(L\mid A)+I(X;Y\mid A)`$. For instance take A constant, X and Y independent fair bits and L their sum modulo two.

Expanding the displayed inequality and using $`H(A,B)=G`$ gives

```math
 2r_X+r_A+G
       \le 3p_{XA}+p_{XB}-4d_{XA}-d_{XB}+3c_X+3c_A+c_B .
```

For example $`I(X;L\mid A)=p_{XA}-r_A-d_{XA}+c_A`$. Average over the exchanges of X with Y and A with B:

```math
 \frac52G\le 2r_++r_-+G
       \le 4\bar p-5\bar d+3c_++4c_- .
```

Use four copies of the first bound in (17) and one of the second. Then

```math
 \frac52(g+1)\le 4g-11+T+3c_++3c_-
                  \le 4g-17+7T\le 11g-24.
```

It follows that $`17g\ge53`$, contradicting (6). This proves (2). $`\square`$

The proof uses simultaneous tests in the construction of (9) and the common product error space F. The additional restriction to suffixes in the second count of (15) is deliberate: the earlier tip's own witness is not supposed to obey the displayed equality $`y_i v_k=y_i x_k`$.
