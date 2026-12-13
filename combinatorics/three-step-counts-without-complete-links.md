# Three-step counts without complete links
## The punctured identity with a budget on adjacent pairs

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　方格不用补全，边也不用预先标号。只计四类角点之间实际出现的相邻点对，预算为 e。依次让每一格达到缺角的单位阵，先前各格仍须对应别的排列。长度至多是 $`e^{5/4}`$ 乘对数的四次方根；即使每格的边比特各自私有也一样。证明先删去少量对角重合，再把每条边上的早晚两格记在一张小图上。新一轮允许同时添很多边，但它们组成匹配，而且每条边都须跨越原来的连通分支。

## 1. Which budget?

Write Q for the six permutation matrices of order three with the bottom right entry erased, and P for Q without the punctured identity. We use the positions

```math
                       \begin{pmatrix}
                         x&a&s\\ b&y&u\\ w&v&*
                       \end{pmatrix}.                               \tag{1}
```

In row order these are $`P_1\subset Q_1`$ of [Brakensiek et al., §5.2](https://arxiv.org/pdf/2610.38664v1#page=20). Each position of a clause names a Boolean variable. At step i an assignment must give the punctured identity on clause i and a word of P on each earlier clause. Requiring this on all other clauses instead is relative non-redundancy. In both versions an ordered sublist inherits the property.

Use separate vertex sets $`X,A,Y,B`$ for the variables appearing in the four corners of the top left two-by-two array, distinguishing by position even if a variable is repeated. Count the distinct **pairs** appearing at adjacent corners:

```math
       e_s=\#\{(x_i,a_i)\},\quad e_u=\#\{(b_i,y_i)\},\quad
       e_w=\#\{(x_i,b_i)\},\quad e_v=\#\{(a_i,y_i)\},
                   \qquad e=e_s+e_u+e_w+e_v.
```

Thus the relevant graph has cyclic order $`X,A,Y,B`$. We omit unused vertices.

**Theorem 1.** For either version the number t of clauses is

```math
                       O\big(e^{5/4}\log^{1/4}(2+e)\big).           \tag{2}
```

The exponent cannot be reduced, even with relative non-redundancy and one separate bit for each vertex and side. No requirement on completing a path of two edges to a square is imposed.

The [two-parabola construction](two-parabolas-for-the-punctured-identity.md), §§3–4, gives the lower bound: it has $`e=4q^4`$ and $`t=q^5`$ at every odd prime power q, and prime q suffice for the asymptotic exponent. That note obtained a sharp constant assuming complete links, and without ordering the witnesses. Here the upper bound applies even if every occurrence of the other four entries in (1) has its own private variable.

The distinction between e and a budget n on the original variables matters. A variable in position w, for instance, may be used with many pairs $`x,b`$. The theorem gives the upper exponent $`5/4`$ on n if $`e\le n^{1+o(1)}`$, not for arbitrary lists on n variables. Section 5 gives a second estimate that counts actual side variables instead.

## 2. Removing diagonal repetitions

On every prefix through the tested clause, the selected corners (those with value one) form an independent set in the graph of its sides, meeting every square of the prefix. Indeed each of s, u, w, v equals one minus the sum of the corresponding two corner bits, and selecting no corner would give two ones in the last row. The target occurs exactly when x and y are both selected. Consequently the pairs $`(x_i,y_i)`$ are distinct.

We can also make the pairs $`(a_i,b_i)`$ all distinct by discarding at most $`1+|X|+|A|+|Y|+|B|`$ clauses. Indeed, since the number of selected corners is $`1+xy+ab`$, the indicator is

```math
                       xy=x+a+y+b-1-ab .                          \tag{3}
```

Across the chosen witnesses take the raw bit columns of all variables. Evaluate the right side for every clause. The columns are independent: the matrix is triangular with unit diagonal, regardless of what the earlier witnesses do on later clauses. Their span is contained in the affine columns plus one product per distinct pair $`a,b`$, proving the claim. We retain the diagonal uniqueness after any further deletions. The initial cost is $`O(e)`$, since there are no isolated vertices.

## 3. Counting two clauses on a side

Work after this deletion, in any nonempty ordered sublist with unused vertices again omitted. For each pair $`p=(x,b)`$ let $`d_p`$ count its occurrences. We prove

```math
              \sum_{p}\binom{d_p}{2}
               \ \le\ |Y|(|A|+|Y|)\log_2(|A|+|Y|).                \tag{4}
```

It is enough to count all pairs of steps $`k<i`$ with $`x_k=x_i,\ b_k=b_i`$, fixing $`y_i=y`$ in advance. Call the later step a center and the earlier step a tip.

For the chosen y start with an empty graph on the disjoint union of A and Y. Process the centers in chronological order. For each i insert simultaneously the edges $`a_k y_k`$ from **all** its tips. These edges form a matching by the uniqueness of both diagonals: the tips share b and also share x.

At a center witness j use the bit at an A vertex and the **complement** of the bit at a Y vertex as potentials. Every edge of round j has unequal potentials: at each tip x is selected, excluding a, and y at the tip cannot be selected since that would be another target. Thus both tip bits are zero. On every edge inserted at a center $`i<j`$, the potentials agree. Indeed $`y_i=y_j`$ is selected, so $`b_i=0`$ and $`x_i=0`$, by adjacency and the ban on an earlier target respectively. The same holds for $`b_k,x_k`$, leaving exactly one selected corner among $`a_k,y_k`$.

Consequently every new edge joins distinct **old** components. Charge one endpoint in a smaller old component, breaking ties arbitrarily. No vertex is charged twice in a round by the matching property. Its component size at least doubles on each charge, proving (4).

For relative non-redundancy one can insert also the tips with $`k>i`$, with the identical proof, replacing the binomial coefficient by $`d_p(d_p-1)`$. This improvement is not needed for (2).

## 4. Passing from sides to vertices

Let T be the length after §2, and continue to use $`e_s,e_u,e_w,e_v`$ from the initial list. Suppose $`T>0`$. As long as a used pair of class z has fewer than $`T/(8e_z)`$ remaining occurrences, remove its occurrences. At most $`T/2`$ clauses are removed, since each used pair is charged only once. Put $`T'\ge T/2`$ for the final length.

Every remaining y belongs to a pair $`a,y`$, which occurs at least $`T/(8e_v)`$ times. All the corresponding $`b,y`$ pairs are different by uniqueness of $`a,b`$. Counting globally gives the first of

```math
                  |Y|\le {8e_v e_u\over T},\qquad
                  |A|\le {8e_v e_s\over T}.                        \tag{5}
```

For the second use the distinct x's in the same argument, by uniqueness of $`x,y`$.

Cauchy–Schwarz on the remaining pairs of class w and (4) give

```math
 (T')^2\le e_w\sum_p d_p^2
  \le e_w\big(T'+2|Y|(|A|+|Y|)\log_2(2e)\big).
```

If $`T'\le 2e_w`$ we already have $`t=O(e)`$. Otherwise (5) gives

```math
                    T^4\ll e_w e_u e_v^2(e_s+e_u)\log(2e).        \tag{6}
```

This proves (2). The same estimates hold under either exchange $`X\leftrightarrow Y`$ or $`A\leftrightarrow B`$ and the induced exchange of side classes. This follows directly from the independent-set rule. In particular along sequences with $`t/e\to\infty`$ one may use the smallest of the four bounds (6) for t as well.

## 5. When only the side bit agrees

Return to arbitrary lists, with at most m position labels in total, including the side labels. For this estimate write $`d_w(z)`$ for the number of occurrences of the actual label z in position w. After deleting $`O(m)`$ clauses we have

```math
 \sum_z\binom{d_w(z)}2
       \le |Y|\big(2|A|+|Y|+|U|\big)\log_2(2m),                    \tag{7}
```

where U denotes the labels of position u. We do not assume that agreeing in w forces either endpoint to agree.

To justify the deletions, any pair of nonaligned positions (different rows and different columns) can be made unique at cost at most $`m+1`$. The product of the two bits indicates a particular permutation. If that is not the target, connect the two permutations by successively exchanging two entries of the permutation. At each exchange the two permutation indicators sum to the entry they share, since exactly two permutations use it. Every entry is affine in the retained bits. Thus up to sign and an affine term the product indicates the target, and §2 applies. Do this for the pairs $`(w,a),(w,y),(w,u)`$, retaining the deletions for all three pairs.

As in §3 take centers i with a common label $`y_i=y`$, now using every earlier tip k with $`w_k=w_i`$. On the witness for i, $`w_k=0`$. We necessarily have $`y_k=0`$, since otherwise $`b_k=0`$ and $`x_k=1`$, impossible at an earlier clause. If $`a_k=0`$ put the edge $`a_k y_k`$ into the first graph as before. Otherwise $`a_k=1`$, so $`x_k=0`$, $`b_k=1`$, $`u_k=0`$. In that case put the edge $`a_k u_k`$ into a second graph, using the actual bits on A and U. In both graphs the potentials differ on each new edge and the edges form a matching in each graph.

At any later center with the same y, the earlier center i has $`x_i=b_i=0`$, hence $`w_i=1`$. Then $`w_k=1`$, so $`x_k=b_k=0`$, $`a_k+y_k=1`$, and $`u_k=a_k`$. All earlier edges of both graphs therefore have equal potentials. The doubling argument in both graphs proves (7).

In particular if a list on n variables has the number of different y labels bounded by $`n^{1/2+o(1)}`$, its length is at most $`n^{5/4+o(1)}`$ even with no restriction on adjacent pairs. Indeed $`m\le8n`$, and Cauchy–Schwarz with (7) applies after the linear deletion. This also holds with x in place of y by the corner symmetry. Inequality (7) alone does not close the gap between the general lower exponent $`5/4`$ and the [upper exponent $`4/3`$](two-visible-entries-of-a-punctured-permutation.md).
