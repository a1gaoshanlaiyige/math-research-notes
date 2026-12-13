# Exact private families after erasing one entry of a permutation

## 1. A parity correction and a one-test difference

Use a common set of $`n`$ Boolean variables. A test puts a variable in each of eight visible entries of a $`3`$ by $`3`$ array. Repetitions are allowed; there are no constants. It uses one of four modes:

* $`Q_1,Q_2`$ ask whether the array can be completed to a permutation matrix. The hole is at $`(3,3)`$ or $`(3,2)`$, respectively.
* $`P_1,P_2`$ have the same holes but disallow the identity permutation.

These are the two kinds of single-entry projection in [Theorem 22 and Lemma 23 of arXiv:2605.19055](https://arxiv.org/pdf/2605.19055#page=16). Here we study **ordinary**, not relative, non-redundancy. The failed test may receive *any* forbidden output, not necessarily the deleted identity. Specifically, for a prescribed finite word of modes, we seek tests, one of each indicated mode in order, and for each test a witness assignment which it rejects and **every other** test accepts. Such a list is called private. Merely requiring the earlier tests to accept is a different problem.

**Theorem 1.** Put

```math
k=\lfloor(n-1)/2\rfloor,\qquad h=n-2k-1\in\{0,1\},\qquad B=\binom k2 .
```

For $`k\ge 10000`$, a prescribed word of length $`t`$ has a private realization if and only if

```math
t\le B+h,\qquad\text{or}\qquad
  t=B+h+1\ \text{ and the word has at most }h+1\text{ occurrences of }P_1 .
  \tag{1}
```

In particular the maximum is $`B+h`$ for $`P_1`$ alone, and $`B+h+1`$ for each of the other three modes alone. The cutoff here is for convenience, not asserted to be optimal. The upper bound is a stability argument: even reaching $`B`$ forces a star of $`k`$ exact-one triples, which leaves at most one variable to analyze separately.

## 2. Normalization and the constructions

Swap columns 2 and 3 in the second kind of array. Write the normalized array as

```math
\begin{pmatrix} x&a&s\\ b&y&u\\ w&v&* \end{pmatrix}.
```

All modes require the two complete rows and two complete columns to have sum one. These four equations give $`s+u=w+v`$. Thus $`Q`$, the common unrestricted completion test, fails under these equations just when $`su=1`$, equivalently $`wv=1`$. The additional exclusion for $`P_1`$ is $`xy=1`$ and for $`P_2`$ is $`xu=1`$.

Consequently each failed test can be replaced by a failed $`Q`$ test without disturbing any accepted assignments in the witness list. If $`Q`$ itself passed, use instead

```math
\begin{pmatrix}w&b&x\\ b&r&l\\ x&l&*\end{pmatrix},
 \qquad(l,r)=(y,u)\text{ or }(u,y)
```

respectively. Its four equations hold wherever the original four did and its failed product is $`xl`$. We retain the original tests as well: this replacement is only for finding the star.

For the lower bound take variables $`z,A_i,B_i`$ for $`1\le i\le k`$, and a variable $`e`$ if $`h=1`$. On each pair $`i<j`$ use

```math
\begin{pmatrix}z&A_i&B_i\\ A_j&z&B_j\\ B_j&B_i&*\end{pmatrix}.           \tag{2}
```

When $`z=0`$ and the arms $`A_i+B_i=1`$ are complementary, this imposes $`A_i\lor A_j`$ in *every* mode. Take the witness $`B_i=B_j=1`$, all other $`B`$'s zero, $`e=0`$ if present. For $`h=1`$ include an exact-one test on $`A_1,B_1,e`$. It is privately missed by $`z=0`$, all $`A_i=1,B_i=0`$, and $`e=1`$. An exact-one test in any mode is obtained by putting its three inputs on the three disjoint permutation matrices of the parity opposite to the forbidden permutation, and erasing the last entry. For a $`Q`$ mode either parity works.

For the final increment give (2) only modes other than $`P_1`$, placing all occurrences of $`P_1`$ in the extra tests. Use one further test on $`A=A_1,B'=B_1,z`$ imposing $`z=0`$ and $`A+B'=1`$. In normalized arrays take the following first two rows and visible part of the last row:

```math
\begin{array}{c|ccc}
  &\text{row 1}&\text{row 2}&\text{row 3}\\ \hline
 Q_1,Q_2&(A,B',z)&(B',A,z)&(z,z)\\
 P_1&(z,B',A)&(A,z,B')&(B',A)\\
 P_2&(z,B',A)&(B',A,z)&(A,z)
\end{array}                                                         \tag{3}
```

Here the $`P_2`$ row is in normalized column order as throughout. The private witness for this last test sets $`z=1`$, all $`A_i=B_i=0`$, and $`e=1`$ if present. Every pair array then completes to the identity, which is allowed in the three indicated modes. In (3) the truth tables follow by checking the four line sums, the conflict and the excluded permutation. Permuting the tests and taking subfamilies proves sufficiency.

## 3. The large component

Work over the reals with the list of $`t\ge B`$ private witnesses. A variable gives a column of bits across this list. Identify equal columns. A centered column $`c`$ is three times its bit column minus the all-ones vector, so takes values $`-1,2`$ and is never the zero vector. Build the hypergraph of **all** unordered triples of these columns with centered sum zero, equivalently with bit sum one identically. Two different triples cannot share two entries. A triple with repetition can only be $`(0,0,1)`$ in bit notation with both columns constant, and the constant-one column belongs to no other triple. Include isolated columns as singleton components.

For a connected component with $`m`$ vertices write $`d`$ for its centered column rank. Then

```math
d\le \lceil m/2\rceil,\qquad
 \dim\operatorname{span}\{1,c_i,c_i c_j:i,j\text{ in the component}\}
          \le \binom d2+2.                                          \tag{4}
```

The same is true on restricting to any nonempty subset of witness rows, keeping the original components, with $`d`$ the restricted rank. Products are entrywise. Indeed, starting with one vertex, adjoin triples meeting the vertices already seen and giving at least one new vertex. One new vertex adds no rank, two add at most one. Choose a basis along this exploration. Each basis vector after the first has an earlier neighbor whose column is a nonzero combination of preceding basis vectors. Its product with that neighbor is affine in the two columns, as the two bit columns are disjoint. This eliminates one independent mixed product per basis vector after the first: the eliminated products have different later indices. Squares are affine since $`c^2=c+2`$. This proves (4).

Let $`\delta_i`$ be the indicator of witness $`i`$. In the normalized $`Q`$ test that rejects it, if any complete line fails there, a nonzero multiple of $`\delta_i`$ is a sum of centered columns. Otherwise all slots are in a single component and $`\delta_i=su=wv`$ in bit notation. Thus (4) bounds $`t`$ by the sum of the component bounds. The same reasoning bounds the number of remaining rows after any restriction.

There is a component with $`m\ge n-4`$. Indeed $`\binom{\lceil m/2\rceil}2\le m^2/8`$. If the largest size $`m`$ is at most $`n/2`$, the total bound is at most $`n^2/16+2n`$. If $`n/2\le m\le n-5`$ it is at most

```math
m^2/8+2+(n-m)^2/8+2(n-m).
```

By convexity check the two endpoints. Both bounds are less than $`B\ge(n-2)(n-4)/8`$ for the stated range. Even after removing 18 rows this large component has rank at least $`k`$: otherwise (4) bounds the remaining rows by $`\binom{k-1}2+2+10<B-18`$. In particular $`m\ge 2k-1`$, and at most three original variable positions are outside this component, counting even copies of columns if not needed for its $`m`$ representatives.

Trim the row set as follows. Whenever a nonzero affine combination of bit columns on the current rows has support of size at most three, delete that support. At most five deletions are possible. The affine span here means the linear space generated by the columns and the constant one; it has initial dimension at most $`(k+1)+3+1=k+5`$. Each deletion lowers the dimension and after six deletions it would still be at least $`k`$ by the preceding bound. Denote the surviving set by $`S`$; at most 15 rows have been removed.

For $`i\in S`$, the normalized $`Q`$ test has its four exact-one equations valid on **all original rows**: otherwise a linear failure would isolate $`i`$ on $`S`$. Each such $`i`$ comes from a component as above. At most 10 of them are outside the large component, by (4) and independence of the indicators. The hypergraph and equality of columns will continue to refer to the original rows, even after this trimming.

## 4. How many exceptional triples can occur?

In the large component, the following defect controls two different kinds of exception. For a partition into blocks $`C`$ put

```math
\Delta=\sum_C\big(|C|+1-2\operatorname{rank}(C)\big)
```

using centered columns and including every vertex. Start with singletons, defect zero, and successively merge the blocks hit by any true triple. The final defect is $`m+1-2d\le3`$. It never decreases: a triple hitting $`j=2`$ or $`3`$ blocks lowers the sum of their ranks by at least one. This follows because, in the abstract direct sum of their spans, the triple has a nonzero projection in each block (a sum of two entries equals the negative of the remaining nonzero entry). The defect increases by at least $`2-(j-1)`$.

A cost-free merger of three blocks has just **one** crossing triple among the merged blocks. Indeed the kernel from the direct sum onto the actual sum is then one-dimensional. Any crossing triple gives a nonzero kernel vector, so also meets all three blocks, once each. Its three centered columns are proportional, with the same scalar, to the respective columns of the chosen triple. In any row the two triples have the same multiset of values $`(-1,-1,2)`$, so the scalar is one. Equal columns were identified.

View the triples as nodes of the bipartite incidence graph with one edge to each distinct column they contain. In the graph of all triples internal to the current blocks, a cost-free merger thus adds just a bridge between three disjoint parts, creating no cycle. If a connected configuration in which **each triple node lies on a cycle** is added, and it uses a vertex previously isolated, the defect must increase by at least one. Indeed, if there is no increase, no new cycle appears in the internal graphs throughout these mergers, yet a triple containing the new vertex has to lie on a cycle. We use this observation twice, each time starting again with singleton blocks.

* A configuration of four triples on eight distinct columns as in the normalized array has an incidence cycle through all four triple nodes, via the four corner columns $`x,a,y,b`$. Successively add such a configuration whenever it touches an as yet unused vertex. At most three are added, so the union of **all** these configurations uses at most 24 columns.
* Regard a triple as its row of multiplicities in $`\mathbb R^m`$. Consider a minimally linearly dependent family of $`s_0`$ such rows on $`v_0`$ vertices. It cannot use the repeated triple since the constant-one column occurs nowhere else. Every vertex occurs at least twice, so $`v_0\le 3s_0/2`$. In a dependence with nonzero coefficients there must be at least three triples of each sign: each vertex of any positive triple needs a negative triple, and these three triples are distinct; likewise for the other sign. Thus $`s_0\ge6`$. The incidence graph is connected by minimality, and every triple node lies on a cycle. In fact, deleting that node cannot separate off a part containing just one of its three neighbors: restricting the dependence to the part and evaluating against the actual columns would force the lone neighbor's centered column to vanish. The three neighbors are therefore connected after the deletion.

  These $`s_0`$ rows have rank $`s_0-1`$ as relations, so the rank of their columns is at most $`v_0-s_0+1`$. Their defect alone is at least $`2s_0-v_0-1\ge s_0/2-1\ge2`$. Thus $`s_0\le8`$ and $`v_0\le12`$. Start with one such family if any, and add another if it meets a new vertex. At most two families are needed, as the first cost at least two and each enlargement at least one. All triple rows involved in any dependence are therefore on at most 24 vertices (a dependent row in the span of others belongs to a minimal dependence). Their number is at most $`\binom{24}2/3=92`$ by uniqueness on a given pair.

In particular the total number $`E`$ of ordinary three-distinct-entry triples in the component satisfies

```math
E\le m-d+92\le k+94 .                        \tag{5}
```

Indeed rows outside the indicated union are independent, and all rows annihilate the actual centered column assignment.

## 5. The star forced by near equality

Consider a surviving row $`i`$ in the large component. Its normalized $`Q`$ test has

```math
s=u=w=v=1,\qquad x=a=b=y=0
```

at that row. No line can have a repeated entry, since it would make a peripheral column constant and $`su`$ or $`wv`$ would be affine, impossible on $`S`$. Neither $`s=u`$ nor $`w=v`$ can hold as columns, for the same reason. No corner can equal a peripheral column by the displayed values. Adjacent corners are distinct. Any equality between a member of $`\{s,u\}`$ and one of $`\{w,v\}`$ forces an equality of opposite corners by the line sums.

Thus either all eight columns are distinct, or a pair of opposite corners coincide. In the first case $`i`$ uses one of the four-triple configurations of §4. There are at most 300 such rows, since each indicator is a product of two of the at most 24 involved bit columns and $`24\cdot25/2=300`$.

In the other case two distinct triples meet at a common vertex $`z`$ (the equal corners), and the indicator is the product of one of the other two entries of each triple. Call such a pair of incident triples a wedge. Each wedge serves **at most one** surviving row. Indeed its four products, corresponding to the two choices in each arm, agree up to sign modulo affine functions: changing one choice makes the old and new products add to the unchanged bit since that bit vanishes when $`z=1`$. Two indicators from the same wedge would give a nonzero affine function supported on at most two surviving rows.

Consequently the number of occupied wedges in the component is at least $`B-325`$. Let $`b_0`$ be the largest vertex degree in the three-distinct-entry triples. It is at most $`k`$ by disjointness of the arms away from their common vertex. Since the sum of the degrees is $`3E`$, the wedge count is at most $`3E(b_0-1)/2`$, so $`b_0\ge k/4`$ by (5). On the other hand, a triple outside a largest star meets at most three of its arms. Therefore

```math
B-325\le\binom{b_0}{2}+\binom{k+94-b_0}{2}+3(k+94-b_0).
```

If $`k/4\le b_0\le k-1`$, convexity and substitution at $`k/4`$ and $`k-1`$ contradict this inequality for $`k\ge10000`$ (use the quadratic polynomial for nonintegral arguments). Thus $`b_0=k`$.

Write the arms as $`\{z,U_i,V_i\}`$, $`1\le i\le k`$. The graph on the arms with an edge for each occupied wedge of this star misses at most

```math
325+\binom{94}2+3\cdot94=4978
```

pairs. At least $`k-9956\ge44`$ arms are clean, meaning adjacent to every other arm. In fact the endpoint choices in the indicator products are consistent: at a given arm, all its incident edges choose the same bit. To see this, suppose the edges from arm $`i`$ to $`j,l`$ choose opposite bits at $`i`$, and the other endpoints choose bits $`J,L`$. Then $`JL`$ is supported on at most the two corresponding witness rows, since $`J=L=1`$ implies $`z=0`$ and one of the two bits of arm $`i`$ is one. If $`jl`$ is present its indicator is equal to $`\pm JL`$ modulo affine functions. This gives a nonzero affine function supported on at most three surviving rows, a contradiction. Finally an opposite choice, if present, could always be compared to the choice on an edge to a clean neighbor at $`i`$.

Name the chosen bits $`B_i`$ and the others $`A_i`$. On the whole witness list

```math
A_i=1-z-B_i .
```

The witness for any occupied pair $`i,j`$ with $`j`$ clean has $`z=0`$ and $`B_i=B_j=1`$, all other $`B`$'s zero: any third one would also trigger its occupied pair with $`j`$. This supplies many clean two-bit witnesses.

## 6. Evaluating the original tests

Return to the prescribed tests (before replacement, but with the columns normalized). The distinct labels of the star use $`2k+1`$ representatives from the original variables. There is at most one variable outside this list. If present and used, call it $`e`$. Take a complete line of any original test containing $`e`$ and remove the witness for this test only. On every remaining row the line determines $`e`$ as an affine function of $`z,B_1,\ldots,B_k`$, involving at most two arms, by solving the line sum with repetitions counted. If there is no such variable, no removal is needed. This last restriction starts with the original list, **not** just $`S`$.

Substitute that expression, when necessary, into all tests. On the slice $`z=0`$, consider the virtual assignments $`O`$ (all $`B_i=0`$) and $`O_i`$ (only $`B_i=1`$). Every original test accepts every one of these virtual assignments. Indeed each substituted test reads at most ten arms. To copy $`O`$, take the witness on a pair of clean arms outside this list; to copy $`O_i`$, take the pair of $`i`$ and a clean arm outside the list and different from $`i`$. In either case we can avoid the one removed row and the test's own witness. Thus the substituted bits at these virtual assignments are genuine bits and give accepted arrays. For the extra variable itself, if used, the same argument applies to any test using it.

Every complete line sum now holds identically on $`z=0`$ by affine interpolation. A rejection on this slice is therefore detected by one of the products $`su,xy,xu`$, using only the relevant exclusions. For every remaining witness here choose the detecting product for its own test; it vanishes on all other remaining witnesses of the slice. After multilinearization this polynomial of degree at most two has no constant or linear terms because it vanishes at $`O`$ and all the $`O_i`$. Hence the number of such witnesses is at most $`B`$, by independence of their indicators. At $`z=1`$ every $`A_i,B_i`$ vanishes and $`e`$ is determined, so at most one witness remains there. This proves $`t\le B+h+1`$.

Suppose now that $`t>B+h`$, so in particular the remaining rows include the $`z=1`$ row, denoted by $`Z`$. We show that no $`P_1`$ test can have its private rejection at a remaining row with $`z=0`$. Suppose it does. The test accepts at $`Z`$, $`O`$ and all $`O_i`$, hence at each it has a unique completed permutation matrix. Call these matrices $`M_Z,M_0,M_i`$. Completion is always by the affine formula $`*=1-s-u`$, even if for a rejected row this value could be negative.

At the rejected row let $`I=\{i:B_i=1\}`$. Its completed array is precisely

```math
M_0+\sum_{i\in I}(M_i-M_0).
```

At least two summands are nonzero, since otherwise this is an accepted matrix. In each nonzero move from $`M_0`$ at least two of its three ones disappear. Two such moves cannot remove the same **visible** one because the actual visible entries are bits. Therefore $`M_0`$ has a one at the hidden position, and two moves each exchange that one with a different visible one: they are the transpositions of the corresponding row images. In particular $`M_0`$ is the transposition of 1 and 2, not the identity. The four newly occupied cells in these two moves are exactly the four visible cells in the last row or last column.

A visible variable changing from zero at $`O`$ to one at some $`O_i`$ has value zero at $`Z`$. This is immediate for the star variables. For $`e`$, such a change in its determining line is only possible if it occurs once, since the other terms have sum at most one at $`O`$. Of those two other terms the one at $`O`$ must be $`A_i`$, which falls to zero, and the other is either $`z`$ or some $`B_j`$ with $`j\ne i`$. The latter choice gives $`e=1-A_i-B_j`$ negative at $`O_j`$, impossible. Thus $`e=B_i`$ on the remaining witnesses in this case.

All four newly occupied cells are therefore zero at $`Z`$. The last position must be occupied there, and the only accepted $`P_1`$ permutation with this property is $`M_0`$. Its two visible ones must stay one at $`Z`$. Neither can be a star variable, since only $`A_i`$'s are one at $`O`$ and they vanish at $`Z`$. Both would thus have to be the **same** extra variable $`e`$. But one of the two moves removes just one of these two ones, which is impossible for equal entries.

This contradiction leaves room for $`P_1`$ only at the $`Z`$ row and the at most $`h`$ removed rows, proving the necessity in (1). $`\square`$
