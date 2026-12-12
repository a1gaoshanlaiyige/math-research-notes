# Raising a Jordan line by three and the moving matrix minimum

> **导读**　设 $W=\lceil\sqrt{12p}\rceil$。只看矩阵、让矩阵幂数和根基幂数合用一份预算，已知下界是 $W-3$。这里证明：只要整数取整留下的余量至少为四，这个下界就能取到。余量为一时却要再多一格。
>
> 难点在于最低阶的循环必须避开一整类箭头。把每一个顶点和步长同时加一，再在许可的位置插入一个带负号的端点，可以避开它们。证明这次移动没有消去循环，要把一条三余循环的误差推到最后，化为一次乘积求导。本文讨论矩阵，不把它自动认作有限平坦代数上的乘法作用。这是未经同行评议的研究稿。

## 1. The two budgets

Let $k$ be a field of prime characteristic $p\ge211$. Let $d_{\rm mat}(p)$ be the least $d$ such that there are a commutative local Artin $k$-algebra with residue field $k$ and radical $\mathfrak n$, and a matrix $X$ of any size over it, with

```math
\begin{split}
  \mathfrak n^u X^v&=0\quad (u,v\ge0,\ u+v\ge d),\\
  S(X)&=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p}
       \ne0 .
\end{split}                                                       \tag{1}
```

The quotient in the second line is formed over the integers first. Set

```math
W=\lceil\sqrt{12p}\rceil,\qquad
s=\lfloor W^2/12\rfloor-p.
```

**Theorem.** One has

```math
\begin{array}{ll}
 d_{\rm mat}(p)=W-3 & (s\ge4),\\
 d_{\rm mat}(p)=W-2 & (s=1).
\end{array}                                                       \tag{2}
```

For $s=2,3$ the two displayed values are the candidates. In the first row put $n$ nearest to $W/6$, $H=W-3n,\ l=3n-1$. The matrices can be taken over the prime field with at most

```math
        l H\big(2\lceil (H-6)/g_0\rceil+2\big),
        \qquad g_0=\lfloor(s-2)/2\rfloor
```

rows. In particular the rank is $O(p)$ when $s/H$ is bounded below by a positive constant. For example $p=211,227,229,239$ all satisfy the first row, and $p=233,251,269$ satisfy the second.

We use the following earlier results.

* [R: *The exact radical depth of a nilpotent Witt trace*](exact-radical-depth-of-a-nilpotent-witt-trace.md).
* [D: *Two consecutive candidate thicknesses for a single transfer*](two-consecutive-candidate-thicknesses.md).
* [G: *Which Jordan lengths see the first nonzero Witt trace?*](jordan-gaps-and-the-first-nonzero-witt-trace.md).

Indeed [D, §§1–2] gives $d_{\rm mat}\ge W-3$: a unit entry of $X^{h-1}$ for the largest residual length $h$ supplies the other radical condition there. It suffices to exclude $d=W-4$. Conversely $nH=p+s,\ H+l=W-1,\ 1\le s<H/3$ by [G, §7]. Thus [R, Theorem A] gives $X^H=\mathfrak n^{l+1}=0$ with $S\ne0$, implying $d_{\rm mat}\le W-2$. The proof of [G, §8] from (16) onwards for the matrix case rules out $W-3$ at slack one. None of these arguments requires $X$ itself to be a multiplication matrix.

For slack at least four we shall attain the same separate bounds with

```math
 \mathfrak n^{l-1}X^{H-1}=\mathfrak n^lX^{H-2}=0 .               \tag{3}
```

These are exactly the two additional vanishings required in (1) at $d=W-3$. The corresponding question for one finite flat transfer has the further constraint that the matrix come from a commutative algebra action; we make no converse to the rectangular switch of [D].

## 2. The detection line and smaller sets of vertices

Use $a=n-1,\ l=3a+2$. In intermediate steps we use a line of height $M$, slack $r$, with

```math
        M\ge12,\qquad 1\le r\le M/3,\qquad
        d'=aM+2r,\qquad w=(a+1)M-r .
```

Thus $d'=lM-2w$. The **characteristic stays $p$**; the auxiliary weight $w$ need not be prime. In our range $l+1<p$.

Write $\Pi=\Pi_M$ for the doubled-line algebra of [R, §§2,8]. Read indices in matrix order. A path $i\leftarrow j$ has counts $u,v\ge0$ with $v-u=j-i,\ u<i,\ v<M-i$, and degree $u+v$. Products add counts, with zero if out of bounds. The reflection $\Omega$ interchanges the counts and sends $i$ to $M-i$. Put $B=\Pi[t;\Omega]$. Its degree-one letters at indices $i,j$ are $x t$ for paths $x:i\leftarrow M-j$; write

```math
       d=i-u,\quad v=M-j-d,\qquad
       \max(0,i-j)<d\le\min(i,M-j).                            \tag{4}
```

We call $d$ the step. Its sum on closed strings of $l$ letters in path degree $d'$ is $w$. At consecutive steps $b,c$ with vertices $i,j,k$, multiplication in $B$ is nonzero just if

```math
                  b+c>i,\qquad b+c+k>M.                         \tag{5}
```

The product is then determined by the outside vertices and $b+c$.

A **top cycle** will mean a rotation-invariant linear combination of closed $l$-strings of this kind, killed separately by multiplication at every neighboring pair, including the seam. Use the section and the comparison of [G, §2], with $\epsilon=(-1)^{l-1}$. Its image is the class of

```math
 (x_0;\ \Omega^{l-1}x_1,\ldots,\Omega x_{l-1})
        \quad\text{in } HH_{3a+1}(\Pi;\Pi_{\Omega^l})_{d'}
          \text{ modulo }\epsilon\Omega .                       \tag{6}
```

Here the coefficient has twisted right action. The section gives the input itself, since the rotation sign on these strings is positive and all polynomial degrees are one.

The group before coinvariants is one-dimensional. The $a$ successive three-step caps of [G, §3] are isomorphisms down to $HH_1(\Pi)_{2r}$, which is the line of constant flows on the edges $r\le q\le M-r-1$ described there. We prove in §3 that $\Omega$ changes each cap by a minus sign. It reverses flow, so it acts on the original line by $(-1)^{a+1}=\epsilon$.

Here are two details about using fewer vertices. Let $C$ be symmetric under reflection, let $e$ be the sum of its idempotents, $A=e\Pi e$, and let $g$ be the largest gap in $C\cup\{0,M\}$. When $2g\le r$, the inclusion on chains induces an isomorphism

```math
 HH_{3a+1}(A;A_{\Omega^l})_{d'}\longrightarrow
                  HH_{3a+1}(\Pi;\Pi_{\Omega^l})_{d'}.           \tag{7}
```

To check it use the cut-resolution spectral sequence [G, §§4–5]. Its column $3m+b$ ($b=0,1,2$), row $j$, is a sum of ordinary $\operatorname{Tor}_j^A(N_z,M_i)$ shifted by $mM+b$, with notation as there. The comparison to the full resolution in row zero is multiplication of paths. Indeed one may form the double complex by the relative two-sided bar construction for the trace of each cut bimodule, with the indicated twist. The inclusion into the corresponding full construction is a chain map. Augmenting the cut resolution gives the claimed inclusion on Hochschild chains, while taking bar homology first gives these Tor groups and, in the full construction, only row zero.

For total index $3a+1$ or $3a$, any term with $m<a$ has degree at most

```math
 (m+1)M-2+b+jg\le aM-2+4g<d',
```

by [G, (9)] and $3g\le M$. At $m=a$ the only remaining positive row for these indices has $b=0,\ j=1$. Its degree after removing $aM$ would be $2r$. We record a useful refinement: if a missing vertex $i$ lies in a gap $(u,v)$ of width $b_0$, then $\operatorname{Tor}_1^A(N_z,M_i)$ is supported in degrees at most $3b_0-2$ or at least $M$. In fact [G, (10)] embeds it in $N_z\otimes_A M_{u+v-i}$ shifted by $b_0$. The kernel of multiplication there has unshifted degrees at most $2b_0-2$. A surviving image path has both composites to the two endpoint tests zero. If its counts are $U,V$, this says $U+v-i\ge z,\ V+i-u\ge M-z$, since the added counts are respectively $(v-i,0),(0,i-u)$. At an outer endpoint the corresponding inequality is automatic. Thus $U+V+b_0\ge M$. At a retained vertex the Tor group vanishes. This excludes $2r$.

In row zero, columns $3a,3a+1,3a+2$, multiplication is an isomorphism in the degree in question: the unshifted degrees $2r-b$ exceed $2g-2$, the kernel bound in [G, §4], and exceed the top degree $g-2$ of the quotient by the retained vertices. This computes the horizontal homology at $3a+1$. No higher differential enters row zero, and a higher differential leaving there would land in the excluded positive rows of total index $3a$. This proves (7).

Second, every class on the line has a top cycle representative on $C$ under (7); this also holds on the whole line without a gap condition. To see it, include a twisted Hochschild representative into the cyclic quotient by putting $t^l$ in the initial slot and using polynomial degree zero in all others. The section and comparison [G, §2] return its class modulo $\epsilon\Omega$. Now successively remove the largest number of zero-degree slots as in [R, §6]. With at least one such slot the remaining positive stretches form linear bar complexes, with homology only when the number of positive slots is $l$. In the degree at hand there are only $l$ slots in all. Thus all parts with a zero slot can be removed by boundaries, leaving a cyclic tensor of positive slots. Lift it by averaging. The distinct positions of the merged degree-two slot in the Hochschild differential of the section give the separate adjacent kernels, the two terms at the initial slot contributing equally after the cyclic signs. Equivalently in the cyclic quotient mark the unique merged slot; rotating any one of the $l$ faces to this marking gives the same term with the same sign, and $l$ is a unit. The result is a top cycle.

## 3. A usable cap

On an ordinary segment of paths from row $i$ to column $j$, add up both counts ignoring truncation and denote the totals by $U,V$. Let $P$ mean $U\ge i$, and $Q$ mean $V\ge M-i$, equivalently $U+j\ge M$. Write $0,A,B,Z$ for the types neither, only $P$, only $Q$, both. A subscript gives the consecutive slots being tested. Each failure persists on extending the segment in either direction.

On three ordinary paths in matrix order define $\kappa$ with output in $\Pi_\Omega$ by taking the path from row $i$ to column $M-j$ with counts

```math
 U+j-M,\quad U-i
 \quad\text{and coefficient}\quad
                    \mathbf1_{A_{12}}-\mathbf1_{A_{23}} .     \tag{8}
```

If the path is unavailable the value is zero. The degree is lowered by $M$.

**Lemma.** This is a cocycle giving the periodicity cap up to a unit, and $\Omega$ acts on its class by $-1$.

For the cocycle identity it suffices to test a four-slot input with the overall reflected output available. Each triple used by an end term then already satisfies its two upper bounds: for the first triple use monotonicity of the two totals, and for the last use that removing an initial path decreases the first total and decreases the second total. Explicitly the upper bounds are $U<M,\ V<M$. The lower bounds for either triple mean exactly type $Z$. Suppress the indicator symbol. The five terms of the identity give

```math
\begin{split}
 &Z_{234}(A_{23}-A_{34})-0_{12}(A_{123}-A_{34})\\
 &\quad+0_{23}(A_{123}-A_{234})-0_{34}(A_{12}-A_{234})
                         +Z_{123}(A_{12}-A_{23}).
\end{split}
```

Here $0_{12}$, for instance, denotes the indicator of type zero. The two terms involving $A_{123}$ and $Z_{123}$ together give $A_{12}-A_{23}$, by separating the four possible types of 123. Likewise the corresponding terms for 234 give $A_{23}-A_{34}$. The residue is $A_{12}(1-0_{34})-A_{34}(1-0_{12})$, zero since $P_{12},Q_{34}$ cannot coexist, nor can $Q_{12},P_{34}$: one of the total counts would reach $M$.

The three-step resolution [R, §8] bounds the dimension of this degree of cohomology by one. Indeed degree-preserving bimodule endomorphisms of $\Pi_\Omega[M]$ are scalar, by the vertex units and adjacency. Take positive $i,j,k$ with sum $M$. On the ordinary paths $x_1,\Omega x_2,x_3$ coming from the successive letters with vertices $i,j,k,i$ and steps $i,j,k$, the adjacent products vanish. Formula (8) gives the identity at $i$. No coboundary can do that: the two end paths have positive degree, and the internal products are zero. The reflected triple gives minus the identity. This proves the lemma.

There is a convenient way to evaluate the $a$ caps in (6). Divide the $3a$ slots between the outside slot and the last slot into consecutive triples. On each triple of letters $x,y,z$, use $\kappa(x,\Omega y,z)$. The result is an ordinary path between the two outside vertices of the triple. In terms of vertices $i,j,k,g$ and steps $b,c,d$, its counts and coefficient are

```math
\begin{split}
 U_* &= M+i-g-b-c-d,\qquad V_*=M-b-c-d,\\
 K &= [b+c+k\le M][b+c>i]
                    -[c+d\le j][c+d+g>M].
\end{split}                                                       \tag{9}
```

In this formula and below, square brackets denote truth values. To justify the convention, a triple in (6) is either the indicated ordinary triple or its simultaneous reflection. On a reflected triple take the conjugate cocycle; this changes only an overall sign by the lemma. Multiplication into the initial slot uses the current right twist, toggled after each cap. Thus the outside path is $x_0$ followed by the reflected outputs of (9), with the reflected last letter $\Omega x_{l-1}$ as the bar slot. Equivalently reflect everything once and read a closed path

```math
       \Omega x_0,\quad \text{outputs of (9) in order},
                           \quad x_{l-1}.                       \tag{10}
```

The last entry is the one on which the crossing is measured. Reflection reverses the sign of flow and does not affect nonvanishing.

The counts on (10) sum to $r,r$. On an edge $q,q+1$ of the detection interval the crossing weight of the final entry with endpoints $I,J$ is

```math
                      [I\le q]-[J\le q].                        \tag{11}
```

As in [G, §3], this signed count is independent of the choice of a representative walk. In evaluating (11) one can discard negative counts at once. If all counts are nonnegative and the final endpoints straddle this edge, no upper bound on the complementary product, or on any of its factors, can fail. Indeed, if a complementary segment starts at $z$ and has at least $z$ first steps (the ones decreasing the vertex as read in matrix order), its end vertex is at most the number of second steps on that segment. All vertices of the complementary arc to that segment are then at most $r$. This excludes the crossing. Reflection gives the other bound. Likewise if the final entry starts at $r<I<M-r$, the whole product based at $I$ is available whenever the counts are nonnegative.

## 4. Raising the line

We now send $(M,r)$ to $(M+3,r+1)$, leaving $a,l$ fixed. Suppose $M\ge2r+5$. Fix $e=1$ or $2$; if $e=2$, require that every old letter has $v\ge1$.

**Raising lemma.** There is a linear operation on top cycles that carries nonzero flow to nonzero flow. The new vertices are old vertices increased by one, together with the possible vertex $e$. Every new letter has $v\ge1$.

First increase every vertex and every step by one. In the **old** cycle call an intermediate vertex $j$ eligible if its two steps $b,c$, with outer vertices $i,k$, satisfy

```math
                     b+c=i,\qquad i+k>M.                        \tag{12}
```

Sum over all subsets of eligible positions with no two neighboring on the circle. For each chosen position replace the new middle vertex and the two steps by

```math
              j_{\rm new}=e,\qquad
                b_{\rm new}=i+2-e,\quad c_{\rm new}=e,           \tag{13}
```

and take sign minus one for each such choice. Call these marked vertices. The step sum rises by $l$, as required. Conditions (4) and $v\ge1$ follow directly: for the incoming step its first count is $e-1$, and the outgoing last count is $M+2-k-e$. In the case $e=2$ one has $k\le M-2$ from the old incoming letter. The unmarked steps have their old $u$ and $v+1$.

The operation is rotation equivariant. In the adjacent-kernel check a pair with a marked **outer** vertex has zero product. For a marked right vertex this follows from the preceding step bound $d_0+i\le M$ and the new sum $d_0+1+i+2-e+e\le M+3$. For a marked left vertex it follows from the next step bound $d_3+g\le M-(e-1)$ and $e+d_3+1+g+1\le M+3$. If both outer vertices are marked the sum with the right vertex is $e+i+2-e+e$ with $i\le M-1$, still at most $M+3$. For unmarked outer vertices the new product test is $b+c\ge i,\ b+c+k>M$. The equality case cancels by toggling the mark at the middle. The strict case cancels by the old adjacent kernel: all marks away from these three positions are independent of the middle vertex and the division into the two steps. This proves that the answer is a top cycle.

### Comparing flows

Take an edge $q$ with $r+3\le q\le M-r-1$ in the new line. Marked vertices at **exposed** positions in (10), meaning those not strictly inside a capped triple, cannot contribute: a closed walk with $r+1$ steps in each direction cannot both reach that edge and visit $e$ or its reflection $M+3-e$. For this observation the chosen edge may be taken with $q\ge r+3$, since its upper endpoint is then at least $r+4$.

All remaining marking choices are independent between triples. Counts of the triple outputs in (9) are unchanged by the move, including the internal markings. The outside and last paths each gain one step, of opposite types. For an unmarked triple the new coefficient differs from (9) by

```math
      [b+c=i][i+k\le M]+[c+d=j][j+g>M].
```

A mark in its first interior position gives zero, since the first pair fails the first bracket in (9) and the second pair has sum greater than $e$. A mark in the second interior position gives coefficient one: $b+j\le M$, $b+j>i$, and (13) give the first term one and the second zero. Its minus sign cancels the second displayed error. Thus only

```math
                         [b+c=i][i+k\le M]                      \tag{14}
```

remains. In the unraised line this is the operation

```math
        \eta(x,\Omega y)\,\Omega z
```

in place of the cap, where $\eta$ is zero unless (14) holds and otherwise is the exponent-zero path $i\leftarrow M-k$. Indeed its counts are $0,M-k-i$, and adding those of $\Omega z$ gives precisely (9). This identity uses actual truncated paths when applied in the old line.

The two endpoints of the last path in (10) change from $I,J$ to $I+1,J+2$. The new crossing (11) is the old crossing on edge $q-2$ plus $[I=q-1]$. For either of these old tests, the observation after (11) justifies using the old actual products in the expansion into old caps and errors (14). More explicitly, whenever the new crossing or either old test contributes, no old upper bound on the complementary factors can be violated with nonnegative counts; the old test with $I=q-1$ is strictly interior. Conversely the same upper-bound check applies to the new line whenever the new crossing is nonzero. A negative triple count gives zero on both sides.

The isolated endpoint term is zero after summing. At this fixed interior vertex the full product exists. The two original letters across the seam, the last and the outside one, multiply to zero on the input sum. The remaining operations are on disjoint triples, and the vertex $I$ is not the one between these two letters.

Finally, every term with at least one error (14) gives zero old flow. To see this take the **last** error, which ends with a free original factor, possibly reflected. Push this factor through all succeeding caps. On an adjacent-kernel tensor the cocycle identity reads

```math
          x\,\kappa(y,z,w)=-\kappa(x,y,z)\,\Omega w,
                                                                    \tag{15}
```

since the three terms with a merged pair vanish. The same identity holds for a reflected cocycle. Hence a free factor reaches the position immediately preceding the last bar slot. All these operations leave the last and outside slots untouched. In ordinary coordinates the pair at the left of that last slot is an original adjacent pair, possibly reflected together: the output twist in (15) is the same twist passed on to the next factor. In detail, in (10) the error ends with $\Omega z$; the next triple is $\kappa(x,\Omega y,z')$, so (15) leaves $\Omega z'$. The last three consecutive factors around the seam are therefore $Y=\Omega x_{l-2}, X=x_{l-1}, Z=\Omega x_0$, with both adjacent products zero on the input sums.

Marking the last path to measure flow is the universal relative differential $D$ in the first arrow term, modulo differentiated relations [G, §3]. In that bimodule

```math
                      YD(X)Z=D(YX)Z-D(Y)XZ=0
```

on the tensor sum, by the two adjacent kernels. Multiplying in the remaining factors and taking the trace therefore gives zero flow. This proves that the new flow equals the old one up to the harmless choice of cap signs, and proves the raising lemma.

## 5. From the raised cycle to an actual matrix

Start with $M=H-6,\ r=s-2$. We have $M\ge 18,\ 2\le r<M/3$; the two successive lines satisfy the hypothesis of the raising lemma. Choose a symmetric set $C_0$ on this line with gaps at most $g_0=\lfloor r/2\rfloor$, for example multiples of $g_0$ strictly between the endpoints together with their reflections. By (7) and §2 take a top cycle with nonzero flow on these vertices.

Raise twice, first with $e=1$, then with $e=2$. On the final line all letters have $v\ge1$ and all vertices lie in the symmetric set

```math
 C=\{2,H-2\}\ \cup\ (C_0+2)\ \cup\ (C_0+4).
```

Its largest gap is at most $\max(2,g_0)$: from $2$ to the last point of $C_0+2$ its gaps are at most $g_0$, and the reflected bound from the first point of $C_0+4$ to $H-2$ covers the rest, since these intervals overlap. Thus (7) applies on the final line. The weight is now precisely $p$. Denote the resulting top cycle by $T$.

We explain why its nonzero class is sufficient, including the issue of possible extra leading relations when cyclic words are lifted. Work in the slice of [R, §§3–5] on $C$, with completed coefficient path algebra modulo the obstruction relations denoted by $U$, and arrow ideal $I$. Since $C$ is symmetric, all the three-step comparison and filtered basis arguments there apply on these vertices: the unit arrow out of $i$ ends at $H-i$, which is retained. By [G, Theorem A], the first nonzero cyclic trace on this set occurs in order $l$. Indeed the maximum gap is at most $s$, and $s<H/3$. Equivalently, for the mixed-necklace sum $Z$ of [R, §5] there is a weight-$p$ representative $Z_l$ of order $l$ nonzero modulo $I^{l+1}$ and commutators. This equivalence uses the slice in one direction and the labeled realization in the other, as in [G, §2].

In this weight the top cycles modulo the additional boundaries with zero-degree slots have dimension at most one by [R, §6], [G, §2] and (7); $T$ spans by its nonzero image. A word sum of order $l$ invariant under the open cut [R, (7)] pairs with top cycles through this quotient, as proved there. In particular the leading word sum of $Z_l$ does so. It pairs nontrivially with some top cycle by ordinary duality, hence with $T$.

Now impose in addition the vanishing of **every word of length $l$ containing a letter with $v=0$**. If the class of $Z_l$ disappeared, it would agree in the old cyclic quotient through degree $l$ with a sum $P$ of such words. The order-$l$ leading term of $Z_l-P$ also satisfies the open cut. To verify this last point, apply the marked conjugation of [R, §5] directly to the equality $Z_l-P=0$ modulo commutators and $I^{l+1}$. It preserves the old-arrow filtration, and degree $l$ with one marker has precisely the ordinary cut-path relations by [R, §4]. Thus the variation is zero on every internally adjacent-kernel sum, which is the open-cut condition. This does not assume that an arbitrary leading commutator relation comes from a commutator of leading terms.

Choose a functional on the old cyclic quotient through order $l$ nonzero on $Z_l$. Its restriction to order $l$ defines a top cycle $T_0$ by [R, (5)], and $T_0$ has nonzero homology class because it detects $Z_l$. The leading term of $Z_l-P$ kills $T_0$, hence by the open cut kills $T$. But $P$ kills $T$ by its support, whereas $Z_l$ does not. This contradiction proves survival in the new quotient.

Use the labeled realization [R, §9], with $l$ copies of every color and with the extra forbidden monomials imposed entrywise. Its distinct-label functional still vanishes on the ideal: the new relations are individual top-degree words, not sums requiring any new contraction. This gives $X^H=0,\ \mathfrak n^{l+1}=0,\ S(X)\ne0$. The largest residual block is at most $H-2$, so $\mathfrak n^l X^{H-2}=0$. Finally, in the linear part of $X^{H-1}$ a last-vector jump of exponent $u$ from $j$ to $i$ on input 1 has output exponent $H-1-j+u=i-1+v$. Other inputs only increase that exponent. Thus only $v=0$ can occur. To impose the entrywise vanishing after multiplying by $\mathfrak n^{l-1}$, one may kill **all** degree-$l$ monomials containing a forbidden variable: if they contribute to the distinct-label functional, they form a cyclic word already killed. This proves (3).

The cardinality of $C_0$ is at most $2\lceil(H-6)/g_0\rceil$. By symmetry the rank is $l\sum_{i\in C}i=lH|C|/2$, giving the stated bound. All linear choices can be made over the prime field. This proves the theorem.
