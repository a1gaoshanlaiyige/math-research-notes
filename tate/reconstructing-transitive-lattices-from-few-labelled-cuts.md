# Reconstructing transitive lattices from few labelled cuts
## A three-colour certificate at ambient size of order rank times log rank

> **导读**　同一合数可以反复用，不必逐个询问所有切口。取较小秩 r，维数超过常数倍 r log r 时，三个随机标签池让两张局部坐标表按行拟阵的所有连通块粘合。若已知 r，验证通过才输出，期望只用 O(gr²) 次切秩查询；这里数的是查询，不是合数的位长。本文为研究稿，未经同行评议。

For a small saturated Frobenius relation lattice, the [single-modulus argument](a-single-modulus-and-the-duality-obstruction.md) [D] reads every maximal minor from a cut by showing that the complement of every small set is injective. That argument uses an ambient size larger than the square of the rank. Here we do not require all small sets to behave well. Two large charts suffice, provided we can recognize that the signs on their overlap can be glued.

The new size condition is of order rank times log rank. With the rank given, the number of adaptive cut queries can also be polynomial, even though the modulus may be very large. The proof does not assume that the row matroid is connected, that its decomposition is supplied or that the group giving transitivity is known.

### 1. The result

Let L be a saturated lattice in $\mathbf Z^g$ of rank $r\le g/2$, $r\ge1$, stable under a group of signed permutations transitive on coordinates. Let $A\in\mathbf Z^{g\times r}$ be a basis matrix, with lattice vectors written as columns. Fix an integer bound $H\ge1$ on the absolute values of its maximal minors. Set

```math
\begin{aligned}
 N&=(H+1)!, & c&=\tfrac13\log(3/2),\\
 \varepsilon&=4r\exp(-cg/r)
             +2r\log_2(H)\exp(-2cg/r).
 \end{aligned}                                                        \tag{1}
```

Logarithms without a subscript are natural. For each set S of labels write $R(S)$ for the rank across $S\mid S^c$ of the indicator tensor of the full image of L modulo N. Thus if C is that image, [D, §2] gives

```math
R(S)=|\pi_S C|\,|\pi_{S^c} C|/N^r.
 \tag{2}
```

**Theorem.** If $\varepsilon<1$, the labelled cut ranks at this one modulus determine r and L up to independent coordinate signs. With r given, a randomized algorithm which never accepts an incorrect answer uses at most

```math
O\big(gr^2/(1-\varepsilon)\big)
 \tag{3}
```

cut queries in expectation. It uses only cuts with a side of size at most r, except for two tests per attempt. If $2\varepsilon<1$ and r is given, even the labelled cuts with one side of size **exactly** r suffice for uniqueness, without the two large tests.

As usual the last uniqueness assertion compares two inputs in the stated class with the common bound H. The complexity in (3) counts queries, not the bit cost of forming N or its code tensor.

For [D, Theorem A], take the lattice of smaller rank among a saturated Frobenius relation lattice and its integral orthogonal complement. Use $H=g^g$, as proved there; (2) is unchanged on exchanging the two. For any fixed

```math
C_0>\frac{3}{\log(3/2)}
```

and $g\ge C_0 r\log r$, (1) tends to zero as r tends to infinity. Indeed the term $g\log_2 g\exp(-2cg/r)$ is decreasing above this lower endpoint for all large r, and $c C_0>1$. Hence the labelled cuts recover the unordered pair in this range and determine the integral source threshold once we know which rank is the relation rank. The examples in [D, Theorem B] show that the last qualification cannot simply be dropped, even with common Frobenius field and ordinary geometric simplicity.

This question uses more information than just a connectivity function over one field: we use high divisibility to read absolute integral minors. For context on reconstruction problems from matroid connectivity alone see [Seymour, On the connectivity function of a matroid](https://www.sciencedirect.com/science/article/pii/0095895688900524).

### 2. What a pair of full cuts certifies

Call a set of labels **integrally spanning** if its rows generate $\mathbf Z^r$. The whole ground set E does: L is a direct summand. By (2), $R(S)=N^r$ if and only if both projections are injective on C. This happens precisely when the rows on both sides are integrally spanning. To see the nontrivial direction, reduction of the map over $\mathbf Z/N$ on each side must be injective at every prime dividing N, by testing elements of prime order. Thus the rows have full rational rank and the index of their integral span is coprime to N. This index divides a nonzero maximal minor of size at most H in absolute value, so is one.

Partition E into disjoint parts $T,U,V$ with $R(U)=R(V)=N^r$. On either chart

```math
T\cup U,\qquad T\cup V
```

the rank of the cut of any subset S is $|\pi_S C|$, since the complement contains a whole integrally spanning part. For $|S|=h\le r$ the rows on S are independent over the rationals exactly when $R(S)>N^{h-1}$ (the empty set is independent by convention). In fact if independent they extend to a rational basis using rows of A. The index of the image of $A_S:\mathbf Z^r\to\mathbf Z^h$ divides the determinant of that extension by expansion in h-row minors. Hence every nonzero Smith factor divides N and their product is at most H. In the dependent case at most $h-1$ factors of the image contribute a factor N. In particular we read the absolute maximal minor by

```math
|\det A_S|=
 \begin{cases}
 N^r/R(S)&\text{if }R(S)>N^{r-1},\\
 0&\text{otherwise},
 \end{cases}
                         \qquad |S|=r.
 \tag{4}
```

### 3. Connectivity on the overlap

Assume T spans over the rationals and choose a rational row basis B in T. Multiply A on the right by the inverse of $A_B$, with rows of B ordered, so these rows become the identity. For any $Y\supset B$, partition the r basis positions by joining all positions in the support of each normalized row in Y. Let $k(Y)$ be the number of resulting parts, including isolated positions.

These parts, with each nonbasis row put in the part of its support, are precisely the connected components of the row matroid on Y: here connectivity means the equivalence relation generated by belonging to a common minimal linearly dependent set. First, a nonbasis row and the basis rows in its support constitute just such a set. Conversely distinct parts span a direct sum, so minimal dependence cannot cross between them. No rows are zero by transitivity and $r>0$. In particular the number and the partition of the **row labels** do not depend on the chosen basis.

Call T **rigid** if it spans rationally and $k(T)=k(E)$. Testing this equality needs no knowledge of $k(E)$. Since the charts cover E, it is enough to check

```math
k(T)=k(T\cup U)=k(T\cup V).
 \tag{5}
```

Indeed each individual row in either chart then touches only one T-component. No combination of such rows can join two different components.

The absolute maximal minors on each chart determine the normalized rows there up to row and column signs, as also follows by [D, §4] on that chart. The normalized rows on T have the same support in both reconstructions. Align the signs on T. This can be done because the data are realizable. To see why the choices do not affect the result, suppose a collection of row and column sign changes fixes the normalized T rows. On each incident row-column pair the signs must agree. The column signs are therefore constant on every T-component, possibly different on different components. By (5) each remaining row in either chart is supported in one such component, so a change of this choice only changes that row by one overall sign. The charts thus specify a unique rational subspace up to independent coordinate signs. Intersect it with $\mathbf Z^g$ to recover L. In particular disconnected configurations do not require guessing signs relating different components.

### 4. Why the three parts exist

We give the probability estimates to account for two potential issues: there need not be a common unimodular row basis, and a rational basis alone need not be a rigid overlap.

**Sampling rule.** Let $D(Y)\ge0$ be a nonincreasing deficiency, perhaps after adjoining a fixed starting set to Y. Suppose

```math
\sum_{i\in E}\big(D(Y)-D(Y\cup\{i\})\big)
                     \ \ge\ (g/b)\,D(Y).
 \tag{6}
```

For a random subset obtained by including each element independently with probability $1-e^{-s}$, its expected deficiency is at most $D(\varnothing)e^{-sg/b}$. Indeed give each element an independent exponential clock of rate one and keep all rings up to time s, using one first ring per element. Conditional on the current set, the remaining clocks have rate one. Thus the derivative of the expected deficiency is minus the expectation of the left side of (6), and the bound follows by integration. This finite-state calculation can equivalently be obtained by differentiating the probability polynomial of the sampled subset.

First use $D(Y)=r-\operatorname{rank} A_Y$ over the rationals or over any prime field. The ground set has rank r in each case, by saturation. Signed permutations preserving L act by invertible changes of basis on the right and row signs and permutations on the left. Thus every translate of a basis of r labels is again a basis, and each label belongs to a uniform translate with probability $r/g$. At least $D(Y)$ positions of that translate are outside the span of Y. Averaging proves (6) with $b=r$.

Second fix any rationally spanning starting set $Y_0$. Use

```math
D(Y)=k(Y_0\cup Y)-k(E).
```

With a basis in $Y_0$, adjoining one row merges the parts touched by its support; the decrease is the number of parts touched minus one. This marginal decrease never increases as more rows are added. There exists a rigid witness W of size at most $2r-1$: start from any rational basis and while the partition is too fine add a row merging at least two parts. Every translate of W is again rigid by the intrinsic description of components. For each translate, the sum of the current single-row decreases on its elements is at least the entire remaining deficiency by the marginal inequality. Averaging proves (6) with $b=2r-1$. This single calculation handles all the final components simultaneously.

**Colouring.** Colour each label independently and uniformly with one of $T,U,V$. Each one of the three parts separately has the distribution of the union of two independent layers sampled at times c and $2c$ in the sampling rule, since

```math
1-e^{-3c}=1/3 .
```

This is a marginal representation for estimating an individual failure probability. We do not, and cannot, assume that the three disjoint colours are independent.

For each part the first layer fails to span over the rationals with probability at most $r e^{-cg/r}$. Conditional on a spanning first layer of T, the second layer fails to make T rigid with probability at most

```math
r e^{-2cg/(2r-1)}\le r e^{-cg/r}.
```

In a spanning first layer of U, choose a rational basis as a function of that first layer only. Every prime not dividing its determinant already gives full rank. There are at most $\log_2 H$ distinct remaining primes, **after** the choice. Conditional on the first layer, the independent second layer fails to span over any given one of these prime fields with probability at most $r e^{-2cg/r}$. The union bound for these primes suffices. Full rational rank and full rank modulo all primes imply integral spanning by Smith reduction. The same argument applies to V. Summing the three first-layer bounds, the rigidity bound and the two arithmetic bounds gives exactly the upper bound in (1).

In particular if $\varepsilon<1$ some three-colouring has rigid overlap T and integrally spanning U and V. Equation (2) gives $N^r=\max_S R(S)$, so all labelled cuts recover r without prior knowledge of a basis or group. Sections 2 and 3 now show uniqueness. If only the r-element cuts are given together with r, compare any two possible input lattices in the class. For $2\varepsilon<1$ a single colouring succeeds for both by one more union bound. On each chart (4) now gives the same absolute maximal minors, and their T is rigid. This proves the last assertion of the theorem.

### 5. A certified query algorithm

Here are details of the smaller query count, to distinguish it from just the existence of the charts.

1. With r given, try a uniform random colouring. Reject unless $R(U)=R(V)=N^r$. Greedily select a rational basis B in T using the independence test in §2; reject if none exists. These steps take at most $2+g$ queries.
2. Query B and every single-row replacement of a basis row by a row outside B. Every such r-set lies in at least one chart. The absolute replacement determinant divided by the absolute determinant at B gives the corresponding absolute entry of the normalized matrix. These $O(gr)$ queries suffice to test (5) by support alone. Reject if it fails.
3. Recover the signs in each chart. Form a bipartite graph on the r basis positions and the nonbasis rows of that chart, joined by the nonzero normalized entries. Vertex signs are precisely column and nonbasis-row signs; resetting the basis rows to the identity costs only allowed row signs. Along a spanning forest fix the signs arbitrarily. Each additional edge requires the product of signs on its fundamental cycle.
4. A chordless cycle of length $2h$ uses h rows and h basis positions. Replace those h basis rows simultaneously by the cycle rows. Formula (4) and division by the absolute determinant at B give the absolute determinant of the corresponding normalized square submatrix. There are exactly two perfect matchings in this submatrix because the cycle is induced. The determinant is the signed sum of the two matching products with known permutation signs. The sum and absolute difference of their positive magnitudes are distinct, so this one query gives the sign product around the cycle. A chord splits a longer cycle into two whose sign products multiply to the original, since the chord occurs twice. At most $h-1$ chordless cycles are needed, as the quantity half-length minus one is additive under this split. Thus this step uses $O(gr^2)$ queries.
5. Align the T signs as in §3, and intersect the recovered rational space with the integral lattice. Existence of a consistent alignment follows from the actual input; it can also be found by propagating vertex signs along a forest of the common graph. The output is correct for every accepted partition.

The success probability at each independent attempt is at least $1-\varepsilon$, so the number of attempts has expectation at most $1/(1-\varepsilon)$. This proves (3). The two large tests are useful for a checkable stopping rule. Removing them in the uniqueness statement above does not by itself give that stopping rule.

### 6. Scope

The estimate depends logarithmically on the number of possible bad primes in one chosen determinant, not linearly on the determinant or on the number of bases. A bound H is used twice: for that prime count and for the divisible modulus which makes the oracle read integer minors. The arithmetic threshold is read only after the lattice is located on the correct side of the dual pair. No claim is made here that prime-field connectivity alone, or that an unsaturated lattice with a hidden phase, can be treated by the same argument.
