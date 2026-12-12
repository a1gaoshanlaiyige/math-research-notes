# Repairing dense coloured arrays one margin at a time

*Research manuscript, 12 December 2026. Proposed proofs, not externally refereed.*

> **导读**　在一个每格独立上色的稠密多维表里，可以把所有轴线的颜色计数精确调到相容的目标。目标只要在通常的最大涨落量以内，每条线改动的格数也只需在这个量级。即使看完整张随机表后再由对手指定少量位置的颜色，仍可做到。若只规定低维边缘，修补还会更省。关键是先把整误差拆成许多正负交替的小方盒，且不能让这些盒子都挤在同一个锚点。

## 1. Prescribing margins

Fix the dimension d, a finite alphabet of at least two colours, and constants $`c,C,\epsilon>0`$. The coordinate sets $`V_i`$ have sizes between $`cN`$ and $`CN`$. Each cell of $`V=\prod_i V_i`$ has a probability distribution on colours assigning every colour probability at least $`\epsilon`$. The distributions need not agree. Colour the cells independently from these distributions.

For a set S of coordinates write $`V_S=\prod_{i\in S}V_i`$. An **S-margin** records, for each $`a\in V_S`$, the count of each colour in the fibre with coordinates $`a`$ on S. Write $`s=|S|`$. A line is a fibre for $`s=d-1`$. Prescribe margins for a nonempty downward-closed family $`\mathcal F`$ of proper subsets of the coordinate set. They must be consistent:

* the counts are integers, summing over colours to the fibre size;
* summing a prescribed margin over a coordinate gives the prescribed margin on the smaller set.

The second condition in particular matches totals in overlapping families. We may start with just the maximal sets provided their restrictions agree. The empty coordinate set corresponds to the counts in the entire array.

**Theorem 1.** Fix $`C_0>0`$. With probability tending to one the initial array has the following property **simultaneously** for all consistent prescribed margins within

```math
              C_0 N^{(d-s)/2}\sqrt{\log N}                                  \tag{1}
```

of their expectations in every entry and for all the following extra requests. An adversary may specify colours on an arbitrary set of cells using at most $`\rho N`$ cells of every line, where $`0\le\rho\le\rho_0`$ and $`\rho_0>0`$ is a sufficiently small fixed constant. These requests and all the margins can be met together. If $`r=\max_{S\in\mathcal F}|S|`$, the number of changes in **every** line, including the adversary's changes, is at most

```math
     O\left(1+N^{1-(d-r)/2}\sqrt{\log N}+\rho N\right).                       \tag{2}
```

Constants depend only on the fixed data. The high probability can be taken as $`1-O(N^{-K})`$ for any fixed K by allowing constants to depend on K.

For a binary array with constant success probability in $`[\epsilon,1-\epsilon]`$, one may in particular prescribe all line sums within a fixed additive constant of the expected ones, subject only to consistency. Here the condition on the smaller sets in (1) need not be supplied: the line-sum hypotheses alone suffice, even with arbitrary cell probabilities and any fixed number of colours. We prove this extension in §5. Without extra requests the per-line cost is $`O(\sqrt{N\log N})`$; if only margins of codimension at least three are prescribed under (1), it is $`O(1)`$.

We give the details because an integer representation of a margin in terms of single arrays can easily have large congestion. Neither a real right inverse nor direct rounding of a dense fractional array would by itself yield the assertion.

## 2. A balanced decomposition into signed boxes

On a product of h sets, an elementary box is the signed array

```math
                   \pm\bigotimes_{i=1}^h (\mathbf e_{a_i}-\mathbf e_{b_i}),
                           \qquad a_i\ne b_i .
```

For h zero take just a signed unit. The load of a list of boxes at a cell counts boxes using that cell, without cancellation.

**Lemma.** Suppose an integer array E on these h sets has zero sum on every line, with no condition for $`h=0`$, and $`\|E\|_\infty\le B`$, where $`B\ge N^{1/4}`$. The side sizes are as in §1 and h is fixed. E is a sum of elementary boxes with load $`O_h(B)`$ at every cell. Constants can also depend on c,C.

We use the following elementary concentration estimate. For independent variables bounded in absolute value by one with total second moment at most V, the probability their sum differs from its mean by $`u>0`$ is at most

```math
                         2\exp(-c_1\min(u^2/V,u)).                            \tag{3}
```

Indeed for a centred summand multiply by $`\lambda`$ with $`|\lambda|\le1/2`$ and use $`e^x\le1+x+x^2`$ for $`|x|\le1`$. Multiply the expectations and apply Markov's inequality with $`|\lambda|=\min(1/2,u/(2V))`$. We use the evident convention when $`V=0`$.

**A preliminary logarithmic bound.** First prove the weaker load bound
$`O_h(B\log^h N)`$ assuming merely $`B\ge N^{1/10}`$. The assertion for one axis follows by pairing positive units with negative units, and for no axes it is immediate. For the induction separate the first axis into its slices $`E_i`$ on the other axes. Each has zero line sums, and $`\sum_i E_i=0`$. Recursively bisect the first axis in nearly equal halves in a fixed binary tree. At a node the current residual slices $`F_i`$ on that node sum to zero and still have zero line sums individually. We maintain $`\|F_i\|_\infty\le3B`$, justified below.

Let the children be A and D. Decompose $`\sum_{i\in A}F_i`$ by induction in the other axes with load at most $`O_h(|A|B\log^{h-1}N)`$ at each cell. For each of its boxes, independently choose an index uniformly in A and one uniformly in D, multiply the box by the corresponding first-coordinate difference (A positive), and subtract it from the residual. The residual slices now sum to zero on each child.

For a given slice and cell, the mean of the signed amount subtracted is the mean residual on its own child before the operation, using that the two child sums are opposite. The expected load and the total second moment in this operation are $`O_h(B\log^{h-1}N)`$, since child sizes are comparable. By (3) we can choose the endpoints so that every load in this operation is $`O_h(B\log^{h-1}N)`$, and the signed amounts differ from their means by at most $`B^{2/3}`$ everywhere. Indeed the failure probabilities are superpolynomially small and there are only polynomially many cells. This applies conditionally at each node.

To check the bound on residuals, at each depth the operation on the first axis subtracts the means on the child blocks, up to an additive error of sup norm at most $`B^{2/3}`$. On each path the product of such nested centring operators is just the last centring operator, of norm at most two. Equivalently, within any descendant node, subtracting its mean cancels all previously subtracted means on its ancestors. Thus through all $`O(\log N)`$ levels the norm is at most $`2B+O(B^{2/3}\log N)\le3B`$. Singleton residuals vanish by the zero-sum property. Adding the loads over the depths proves the preliminary bound.

**Removing the logarithms.** For every unit of $`|E(a)|`$, independently choose a uniform anchor $`b`$ in the product. Add the box with first endpoints a, second endpoints b, and sign that of $`E(a)`$, treating coincident endpoints as the zero array. The expected sum is E. Indeed on each axis the operator taking $`\mathbf e_i`$ to $`\mathbf e_i`$ minus the uniform vector acts as the identity on arrays summing to zero in that axis. At each fixed cell the expected load is at most $`2^h B`$: for each subset of coordinates where a rather than b must equal the cell, summing over the other coordinates of a cancels the reciprocal probabilities there. By (3) choose the boxes with simultaneous load $`O_h(B)`$ and sup norm of the outstanding error $`O_h(\sqrt{B\log N})`$. The latter error still has integer entries and zero line sums. Apply the preliminary bound with an upper limit of a sufficiently large constant times $`\sqrt{B\log N}`$, which exceeds $`N^{1/10}`$ and gives extra load $`o(B)`$. This proves the lemma.

## 3. What randomness must provide

Here are two properties of the starting array that suffice, with probability $`1-O(N^{-K})`$.

1. Every proper margin differs entrywise from its expectation by $`O(N^{(d-s)/2}\sqrt{\log N})`$.
2. Fix any proper S, a signed box on $`V_S`$, and two distinct colours. There are at least $`\tau N^{d-s}`$ choices of coordinates outside S for which the entire box has the first colour at its positive cells and the second at its negative cells. The constant $`\tau>0`$ depends only on the fixed data.

For the first assertion apply (3) to each count. For the second, different choices of outside coordinates test disjoint sets of cells, and the prescribed colouring on at most $`2^d`$ cells has probability at least $`\epsilon^{2^d}`$. Thus (3) again applies. Both lists of tests have polynomial size. The second property also applies to singletons for S empty, with the appropriate choice of sign.

We now work deterministically with any such array. Recolour the adversary's set as requested and protect those cells. During subsequent corrections use only previously untouched cells, and never use a protected cell, even one whose colour did not change. A set of at most $`\rho N`$ protected cells per line has at most $`O(\rho N^{d-s})`$ cells in each proper fibre, by partitioning it into lines.

## 4. Placing the boxes

Process the sets $`S\in\mathcal F`$ in nondecreasing order of size. Reserve one colour as the base. For each S, process each other colour once. In this operation let E be the discrepancy in its S-margin, desired minus current. All smaller prescribed margins are exact, so E has zero line sums. For S empty no such condition is needed. Decompose E by the lemma with a bound $`B_S`$ specified below. For each signed box choose the outside coordinates and interchange the base and the current colour on that box: the initial colours must be base at positive entries and current at negative entries. This adds the box to the S-margin of the current colour. Other than the base no other colour is affected. A margin on T not containing S sees zero change, by cancellation in an omitted box direction. Therefore earlier constraints are preserved. The base colour is right once the others are.

We show how to place the boxes so that during this one operation the number of used cells in any proper T-fibre is

```math
                       O\big(\max(1,B_S N^{s-|T|})\big).                     \tag{4}
```

The implicit constant is uniform. Process the boxes in any order. In choosing outside coordinates, prohibit the use of a T-fibre already loaded in this operation at least
$`K_1\max(1,B_S N^{s-|T|})`$ times, for all proper T, with $`K_1`$ a sufficiently large constant. This gives (4), allowing an overshoot of at most $`2^s`$.

In fact, for any one endpoint (one signed cell of the box), consider the T-fibres it could hit. They have specified coordinates on $`S\cap T`$. The load already incurred with these specified coordinates is at most $`O(B_S N^{|S\setminus T|})`$ by the box lemma, even over the entire list. Hence at most $`O(N^{|T\setminus S|}/K_1)`$ of these fibres are prohibited in the operation. Each such prohibition rules out at most $`O(N^{d-s-|T\setminus S|})`$ choices of outside coordinates. Summing over endpoints and T rules out at most $`\frac14\tau N^{d-s}`$ choices for sufficiently large $`K_1`$.

One must also avoid the protected cells and all earlier placements, including those in this operation. Each endpoint in the S-margin has at most $`O(B_S)`$ previous uses in this operation. If the combined protected and previously used sets have small enough density in every S-fibre, summing over the endpoints costs at most another $`\frac12\tau N^{d-s}`$. Property 2 in §3 then gives a valid placement.

For clarity, put

```math
              b_s=N^{(d-s)/2}\sqrt{\log N}+\rho N^{d-s}.
```

At every operation we may take $`B_S=C_S b_s`$, with fixed sufficiently large constants independent of $`\rho`$. Indeed the initial discrepancies are bounded as required by (1) and §3. A preceding operation on u coordinates, $`u\le s`$, contributes by (4) at most

```math
                       O(1+b_u N^{u-s})=O(b_s)
```

changes in any S-fibre. This fixes the constants successively through a bounded number of operations. They can be chosen before $`\rho_0`$: estimate (4) uses only the box lemma and the fixed $`K_1`$. Finally take $`\rho_0`$ small enough so that $`O(b_s)=O((N^{-1/2}\sqrt{\log N}+\rho_0)N^{d-s})`$ gives the density needed in the preceding paragraph, in every operation. This closes the induction without any stochastic assumption on the targets. Summing (4) for lines proves (2).

## 5. A maximum-margin test and the line scale

One may replace (1) by requiring it **only on the maximal members** of $`\mathcal F`$, with (2) unchanged. Indeed the error of the smaller targets relative to their expectations is then $`O(N^{d-s-(d-r)/2}\sqrt{\log N})`$ by consistency. Replace $`b_s`$ in §4 by

```math
                    (N^{-(d-r)/2}\sqrt{\log N}+\rho) N^{d-s}.
```

It still covers property 1 on the prescribed margins, satisfies the same induction and gives (2). The lower bound needed in the box lemma holds because $`s\le r\le d-1`$. In particular an arbitrary consistent specification of all line sums within $`O(1)`$ of their respective expectations satisfies this test. With no lower targets specified, consistency means exactly that the induced counts in every common lower margin agree and that each line has the required total over colours.

The square-root logarithmic factor for all lines cannot in general be dropped from the high-probability per-line bound. For example let $`d\ge2`$, take even side length N everywhere and independent fair binary colours, and require $`N/2`$ ones on each line. Consider N disjoint parallel lines. For $`j=\lfloor\delta\sqrt{N\log N}\rfloor`$, a given line has exactly $`N/2+j`$ ones with probability at least $`c_2 N^{-1/2}\exp(-C_2 j^2/N)`$, by the central binomial coefficient and the product

```math
                      \prod_{i=1}^j\frac{N/2-i+1}{N/2+i}.
```

For fixed sufficiently small $`\delta>0`$, with probability tending to one at least one such line occurs. It alone requires at least j changes.

More generally, if only a prescribed uniform relative tolerance $`\lambda`$ on the maximal margins is known, the same proof with
$`(N^{-(d-r)/2}\sqrt{\log N}+\rho+\lambda)N^{d-s}`$
gives an extra $`O(\lambda N)`$ in (2), for sufficiently small fixed upper bounds on $`\lambda,\rho`$. Here the allowed absolute error on a maximal S is $`\lambda |V_{S^c}|`$. Neither strict positivity of a target tensor with these margins nor an initial integer solution is needed.

## 6. Prescribed parity at each cell

The proof permits a vector version in which a colour is a vector and only sums of the vectors, not separate counts of the colours, are prescribed. Here is the precise common-step hypothesis we use.

Fix a finite subset $`\mathcal C\subset\mathbf Z^m`$ and a lattice with basis $`g_1,\ldots,g_l`$ in $`\mathbf Z^m`$. Each cell a has a nonempty set $`\mathcal C_a\subseteq\mathcal C`$ of permitted values. Assume all differences within $`\mathcal C_a`$ belong to the lattice and **each** $`g_i`$ is the difference of two permitted values at a. The pairs realizing it may depend on the cell. Use independent draws assigning each permitted value probability at least $`\epsilon`$.

Prescribe consistent vector sums on the margins. In place of the total-over-colours condition require that for each prescribed fibre the target minus the sum of any one choice of permitted values there belongs to the lattice. It suffices to check this on the maximal prescribed sets. Then Theorem 1 and its maximum-margin version in §5 hold unchanged, measuring errors componentwise and counting changed cells. Protected assignments must use permitted values.

Indeed every discrepancy is in the specified lattice. Its coordinates in the fixed lattice basis are integral and bounded by a constant times the sup norm of the discrepancy. On each margin operate separately in these coordinates. For any signed box and any $`g_i`$, choose at each constituent cell a pair realizing the change $`+g_i`$ or $`-g_i`$ according to the sign. For each possible outside tuple these pairs can be fixed before sampling. The starting colours needed for the whole switch have probability at least $`\epsilon^{2^d}`$, independently over different outside tuples. Thus property 2 holds for these operations, and property 1 follows by the boundedness of the values and (3) after a fixed rescaling. Each operation changes exactly its intended coordinate on the current margin. The load proof counts changed cells, not values, and the size of the effect on subsequent margins is bounded by a fixed multiple of this count. All arguments therefore apply.

**Binary vectors with a parity field.** Let $`m\ge3`$, independently of the array dimension. At each cell a specify a bit $`\sigma_a`$, and allow exactly the vectors in $`\{0,1\}^m`$ with sum of coordinates congruent to $`\sigma_a`$ modulo two. Use the basis

```math
                    \mathbf e_i-\mathbf e_m\quad(1\le i<m),\qquad
                    \mathbf e_{m-1}+\mathbf e_m .
```

It generates the lattice of vectors of even coordinate sum: the differences generate the sum-zero lattice and the last vector has sum two. Each step is available at either parity, since a coordinate outside its two affected positions can be used to set the parity. Thus the lattice condition on any line is simply

```math
       \sum_{i=1}^m \text{target}_i\equiv
                          \sum_{a\ \mathrm{on\ the\ line}}\sigma_a\pmod2 .
```

For consistent line sums within $`O(\sqrt{N\log N})`$ of their expectations no further conditions are needed. This includes unequal side lengths throughout the range $`[cN,CN]`$. The conclusion concerns each fixed parity field, with probability bounds uniform in it; the random trials are taken conditional on that field.
