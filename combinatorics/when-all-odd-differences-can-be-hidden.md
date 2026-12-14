# When all odd differences can be hidden

## A three-column constraint on the mass of a single birthday collision

*内部候选证明。未外审，未形式化。*

> **导读**　表中每列是一个颜色和一个二进制地址。给蓝列的地址统一加上任意一个向量，然后擦掉所有颜色。对每个加数，剩下的地址表必须恰好独立均匀。问：在两色各占一半的极限层上，恰有一对完整列重合，最多可以分到多少概率？
>
> 若只要求沿一组基方向擦除，最优系数是 2。这次所有奇方向都可擦除，小强度下首项变成 $`4/3`$。控制上界的是三列重合，尽管这种事件的概率趋于零。仅按每种重复次数分配权重，可以得到 $`4/3`$；为了**严格超过它**，要利用其他列的地址相加后落在哪里。下面给出一个带符号的图反演，证明改善正好是一阶量。对不平衡的颜色，这一改善还让普通泊松上界的可达区间向内扩张。

## 1. One collision, with a specified imbalance

Put $`G=\mathbb F_2^d,\ q=2^d`$. A random table has $`b`$ labelled columns
$`(\epsilon_i,z_i)\in\mathbb F_2\times G`$. Call 0 red and 1 blue. Assume

```math
(z_i+\epsilon_i D)_{i\le b}
               \quad\text{is uniform on }G^b\quad\text{for every }D\in G .
                                                               \tag{1}
```

The *same* D is used on all columns. The projected tables for different D need not be independent. Write

```math
X=\#\{i<j:(\epsilon_i,z_i)=(\epsilon_j,z_j)\},\qquad
 H=\left|b^{-1}\sum_i(-1)^{\epsilon_i}\right|,\qquad
                \binom b2/(2q)\longrightarrow\lambda\in(0,\infty)
```

as $`d\to\infty`$. For $`0\le h\le1`$ define

```math
c=(1-h)/2,\quad a=1-c,\quad
                  m_h=2\lambda\exp[-2\lambda(a^2+c^2)].
```

Let $`P_\lambda(h)`$ be the largest possible mass at $`(1,h)`$ in a weak limit of $`(X,H)`$, divided by $`m_h`$. One can take limits along subsequences. Equivalently use successively $`\limsup`$ on closed shrinking neighborhoods and let the radius tend to zero: this follows by a diagonal selection and tightness, since $`X`$ is bounded by the projected collision count. The bounds below work on every sequence of table sizes as above.

**Theorem 1.** For all $`\lambda>0`$,

```math
\frac1{\max(1,3c)}\ \le\ P_\lambda(h)\ \le\ 1 .          \tag{2}
```

In particular $`P_\lambda(h)=1`$ throughout $`1/3\le h\le1`$. For some absolute $`\delta,\lambda_0>0`$, whenever $`0<\lambda\le\lambda_0`$ and $`0\le h\le1/3`$,

```math
\frac1{\max(1,3c-\delta\lambda)}
 \ \le\ P_\lambda(h)\ \le\
          \min\left(1,\frac{\exp[-4\lambda ac]}
                                  {3c-2\lambda(1+h^3)}\right).    \tag{3}
```

For the lower bounds at $`h<1`$, all remaining probability can be placed on the layer $`H=1`$.

Thus in the balanced case the optimal mass is

```math
\lambda e^{-\lambda}
                   \left(\frac43+\Theta(\lambda)\right)
                              \qquad(\lambda\downarrow0).          \tag{4}
```

Here the birthday limit is taken **first**. More generally there is an absolute $`c_1>0`$ such that $`P_\lambda(h)=1`$ for $`h\ge1/3-c_1\lambda`$, but $`P_\lambda(h)<1`$ for $`h\le1/3-2\lambda`$, for all sufficiently small fixed $`\lambda>0`$. We do not identify the exact boundary or assume monotonicity. The constants in this assertion follow immediately from (3).

### How many projections?

Condition (1) means that one can quotient each column by any odd direction $`(1,D)`$, using the same quotient for the whole table. Compare the problem with just a basis of odd directions. Changing coordinates sends those directions to the unit vectors and the color to the sum of the bits. With only that basis, $`P_\lambda(h)=1`$ for every h by the inverse theorem of [Which birthday laws occur with one hidden row](which-birthday-laws-occur-with-one-hidden-row.md), Theorem 1. Indeed the second variable there is $`H^2`$ here. Insert mass $`m_h`$ at $`(1,h)`$ and make up the remainder at $`H=1`$ by subtracting the completed law from the Poisson law of mean $`2\lambda`$. At count j the fraction subtracted is $`j(2ac)^{j-1}\le1`$ for $`j\ge1`$, with zero subtracted at 0. This comparison is not used in the proof.

One can also realize (1) as an ordinary one-row condition on a larger table with a specified *linear image* read out. Send the q unit vectors of $`\mathbb F_2^q`$ to the q odd directions. They span the target. Taking this image of a table uniform on every deletion gives (1). Conversely, given (1), lift each column independently uniformly in its fiber. On deleting coordinate D, the projected fiber maps bijectively to the fiber in the quotient diagram: a kernel vector supported only on that coordinate has to vanish, and the two kernels have the same order. Thus the remaining rows are uniform. In this interpretation the collisions counted in the theorem are in the image, not among the full lifts.

## 2. What one projection misses

We supply the Poisson argument here because we will need it conditional on the original table, with no assumptions on its geometry. Let $`C_D`$ count the pairs of opposite colors with address difference D. With D uniform given the table we have, in probability over the table,

```math
\left\|\mathcal L_D(C_D)-
                  {\rm Poi}\big(\lambda(1-H^2)\big)\right\|_{\rm TV}
                          \longrightarrow0.                        \tag{5}
```

In particular, conditional on the table, the projected collision count at a fresh uniform D is X plus this asymptotically Poisson variable.

Here is a proof. For an iid uniform address table W let $`N_s(W)`$ be the number of unordered pairs with difference s. Its empirical distribution over $`s\in G`$ tends in probability in total variation to $`{\rm Poi}(2\lambda)`$. In fact for any two distinct targets the two counts converge jointly to independent Poisson variables. In the mixed factorial moments disjoint pairs give the main terms. For any remaining consistent pattern with v vertices and l nontrivial components, a forest costs $`q^{-(v-l)}`$, against $`O(b^v)`$ choices, with $`v>2l`$. This proves joint convergence by moments, and averaging the indicators at each count gives the empirical assertion by the second moment and truncation. Also $`E N_s^2=O(1)`$ uniformly.

Write $`S_s`$ for same-color pairs with difference s in the original table. Average the empirical distribution in (1) over D. It is exactly the convolution of the empirical laws of $`S_s`$ and $`C_s`$, because for independent uniform s,D the variables s and $`s+D`$ are independent uniform. By bounded convergence this convolution tends in probability to $`{\rm Poi}(2\lambda)`$. The two factors have tight laws as random probability measures; their empirical second moments are bounded in expectation by the same argument. Thus any joint subsequential limit, retaining H as well, has convolution $`{\rm Poi}(2\lambda)`$ almost surely. Their means pass to the limit by truncation and the second moment estimate, and $`q^{-1}\sum C_s=b^2(1-H^2)/(4q)`$.

For completeness, each factor of a Poisson distribution is Poisson. Its generating function is entire by coefficient comparison using the other factor's positive constant term, is zero free and has growth at most exponential in the radius. Its entire logarithm is affine: on a circle of radius r the real part is bounded above by $`O(1+r)`$ and has fixed mean, so its Fourier coefficients are $`O(1+r)`$; send r to infinity at every order at least two. This proves (5) by subsequences, since convergence to a probability on a countable discrete set is also convergence in total variation.

The projection has count one with probability tending to $`2\lambda e^{-2\lambda}`$. In a joint limit a mass w at $`X=1,H=h`$ contributes $`w e^{-4\lambda ac}`$ to that probability, by (5) and weak convergence. This gives the upper bound in (2).

## 3. The cost of making a triple

Work on $`X=1`$, calling the unique true pair the anchor. Count its own color as red for this paragraph, exchanging the names if needed. Center all addresses on the anchor. There are $`n=b-2`$ other labels, B of them blue. A shift acts on their centered addresses by adding D precisely at blue labels.

For the other n labels, let $`T_D`$ count triples of distinct labels whose three centered addresses sum to zero after the shift. Let L count such triples with an even number of blue labels. Their condition is independent of D. Exactly

```math
E_D T_D=L+\frac{B\binom{n-B}{2}+\binom B3}{q}.              \tag{6}
```

In the following $`L^1`$ statement expectations are restricted to $`X=1`$; no division by its probability is needed:

```math
E\left[{\bf1}_{X=1}
           \left|E_D T_D-\binom n3/q\right|\right]=O_\lambda(\sqrt b).
```

Indeed at each fixed D sum the bound over every possible projected equal pair, ignoring all other restrictions. Each pair costs $`1/q`$, and conditional on it the remaining centered addresses are iid uniform by (1). The triple indicators are pairwise independent there, since distinct binary triples give independent linear forms.

Each blue label can be brought to the anchor by one shift, different for different labels. At that shift an additional projected pair, away from the anchor triple, requires two other labels of opposite colors. Together with the blue label they form one of the L triples, with two blue members. Thus the number of shifts producing **one triple and no other collision** is at least $`B-2L`$. On $`H`$ close to h, $`B/b`$ is close to c or a. From (6),

```math
\frac{B-2L}{b}\ \ge\
       c-\frac{2\lambda}{3}(1+h^3)
                    -O_\lambda(|H-h|)-o_{L^1}(1)                  \tag{7}
```

on this event. Indeed at blue fraction x the fraction of even triples is asymptotically $`(1+(1-2x)^3)/2`$, and $`x\ge c-O(|H-h|)`$.

On the other hand the unconditional probability of the displayed pattern at a random shift is exactly

```math
\binom b3 q^{-2}\prod_{j=1}^{b-3}(1-j/q).
```

Multiply by $`q/b`$, apply (7) on shrinking neighborhoods of the target atom, and take limits. We get

```math
w\{3c-2\lambda(1+h^3)\}
                               \le 2\lambda e^{-2\lambda}.
```

This proves the upper bound in (3). In particular a triple that disappears from every fixed weak limit still changes the answer.

## 4. Packing and the elementary lower bound

An invariant measure below means one unchanged when all blue addresses are shifted by the same vector. For such a nonnegative measure with projected density at D=0 bounded by one relative to the iid uniform law, all the projections in (1) have that same density. Put the residual address measure on the all-red table. This completes the measure to an invariant probability satisfying (1) exactly.

We will pack measures supported on $`X=1`$ with a red anchor. Here and in §7 the following recipe specifies the normalization. For each pair of indices put mass $`1/q`$ on its being the anchor. Give it a uniform address and choose the n remaining centered addresses iid uniform. Generate colors and multiply by weights as specified. Retain only $`X=1`$. Sum over the pairs. We will always obtain invariant measures, with projected density at most a constant K. Divide by K and complete as above.

Suppose that on an iid projected table with exactly one doubleton and no other collision, the weight integrated over colors for this anchor, before division by K, tends to one in mean, and the imbalance concentrates at h under that weight. In particular the proposed anchor is then automatically the unique true pair. For a convergent subsequence of the packed parts the limiting mass is precisely $`m_h/K`$, all at $`H=h`$, if K is constant. To see this, test any bounded continuous function of H on projected count one. Invariance lets us average D; by (5), applied under the completed law, the limit is the integral of that test times $`e^{-\lambda(1-H^2)}`$ against the limiting H measure of the packed part. On the other hand it is the test at h times $`2\lambda e^{-2\lambda}/K`$. The exponential factor is bounded away from zero. This proves the assertion; (5) is used as an $`L^1`$ approximation, not by conditioning a convergence statement on a small event.

For the bound (2), color the remaining labels independently with blue probability c. For a projected table with $`j+1`$ doubletons and otherwise distinct, the density before division is

```math
(j+1)(2ac)^j .
```

Indeed pick the anchor in one of $`j+1`$ ways and the other j pairs must be split. With one triple and j doubletons it is $`3c(2ac)^j`$, since one of three pairs in the triple must be the anchor. Every other pattern has zero density. Thus $`K=\max(1,3c)`$ works and the imbalance on the single-doubleton pattern concentrates at h. This proves (2). For $`h=1`$ one simply uses an all-red iid table.

The point of the rest of the proof is that the two prices 1 and $`3c`$ can be changed **unequally**. We will raise the a priori red proportion a little, then push it back by recoloring pairs of columns whose difference is a third address. The extra label in a projected triple does not admit this correction.

## 5. A graph inversion with a uniform sign

All graphs in this section are finite and simple. Write $`\beta(F)`$ for the number of edges of F outside a spanning forest and $`V(F)`$ for their full incident vertex set, that is, the endpoints of **all** edges of F. For an edge parameter $`t>0`$ put

```math
R(G')=(1-t)^{|E(G')|},\qquad
 B(G')=\sum_{F\subseteq E(G')}(-1)^{|V(F)|+\beta(F)}t^{|F|}.       \tag{8}
```

For any graph on a vertex set U we have the exact inversion

```math
\sum_{D\subseteq U}R(G'[D]) B(G'[U\setminus D])
                                   =2^{|U|}.                     \tag{9}
```

Indeed in the expansion any selected nonempty edge set splits by its connected components. Putting a component on the R side gives sign $`(-1)^{\#\text{edges}}`$; putting it on the B side gives the opposite sign. Every nonempty term therefore cancels. Both functions are multiplicative over components.

**Lemma 2.** Given a fixed integer L there is a fixed $`0<t<1/10`$ for which every graph whose components have excess $`\beta\le L`$ satisfies

```math
B(G')>0,\qquad B(G')\le3 B(G'-v)
                                    \quad(v\text{ any vertex}).    \tag{10}
```

*Proof.* First, for a forest T, use binary spins $`\xi_i\in\{0,1\}`$ with weights 2 and $`-1`$. Then

```math
B(T)=\sum_{\xi}\prod_i w(\xi_i)
                  \prod_{ij\in T}(1+t\xi_i\xi_j),
 \qquad w(0)=2,\quad w(1)=-1 .                                   \tag{11}
```

Expansion proves this. Root the trees and sum upwards. The ratio of the two subtree sums with an extra parent 1 versus parent 0 is

```math
\frac{2-(1+t)r}{2-r},\qquad
          r=\text{product of the child ratios}.
```

It belongs to $`[1-t,1]`$ by induction, and the parent-0 sum is positive. This gives positivity, and $`B(T)/B(T-v)=2-r\in[1,2]`$ on rooting at v. Deleting edges of a forest never increases B: adding an edge between two components multiplies B by one plus t times the product of the two signed means of the endpoint spins, each $`-r/(2-r)`$.

We will need a stable estimate for (11) with spins at a set A of sites prescribed to be 1. Its absolute value is at most $`9^{2|A|}B(T)`$. Indeed the normalized signed law in (11) is a tree Markov law by the same recursion. A child, given a parent of spin z, has signed probability of 1 equal to

```math
-(1+tz)r/(2-(1+tz)r).
```

The row sums are one, the absolute row sums are at most 4, and the difference of the two probabilities of 1 is bounded in absolute value by $`2t/(1-t)<1/2`$. The root uses $`z=0`$. Along any path the probability of 1 evolves by affine maps with slope of absolute value below $`1/2`$ and constant term of absolute value at most one; thus all path products have absolute row sums at most 9. Keep the marked vertices and the branch points of their minimal subtree, rooting at a mark; empty subtrees sum to one. There are at most $`2|A|`$ retained sites in total, so summing absolute values gives the assertion.

For a connected graph write its edges as a spanning tree T plus at most L chords. For a fixed nonempty selection E of chords let A be its endpoints. The cycle sign of $`F\cup E`$, for $`F\subseteq T`$, depends only on the connectivity partition induced by F on A: contract the components of F before adding E. Any function on these partitions bounded by one is a linear combination, with total absolute coefficients bounded solely in terms of L, of indicators requiring specified pairs of A to be connected. For instance expand the inequalities between classes by inclusion-exclusion. Each such indicator requires a fixed union P of tree paths to belong to F.

The corresponding sum of $`(-1)^{|V(F)\cup A|}t^{|F|}`$ over these F is $`t^{|P|}`$ times (11) on $`T\setminus P`$ with the spins at $`A\cup V(P)`$ required to be 1. Its absolute value is at most

```math
9^{2|A|}(9^4t)^{|P|}B(T).
```

Take $`t\le9^{-4}`$. Summing also the factors $`t^{|E|}`$ of the selected chords shows $`B(G')/B(T)=1+O_L(t)`$. This also holds for a forest plus at most L chords internal to its components. Choose T using a spanning tree of each component of $`G'-v`$ and one link from v to each such tree. Then $`T-v`$ is a spanning forest of $`G'-v`$, with at most L chords omitted there too. The two comparisons and the forest bound prove (10) for small enough t. Other components cancel in the ratio. $`\square`$

## 6. Sparsity in every translated graph

We describe the good event needed for (10). Let $`z_1,\ldots,z_n`$ now be iid uniform centered addresses. In this section take $`\lambda>0`$ sufficiently small but fixed. Make **any** of the following choices:

* $`D\in G,\ e_i\in\{0,1\}`$, and translated labels $`v_i=z_i+e_iD`$;
* disjoint sets of vertex indices A and control indices C;
* form the graph whose vertices are the different values $`v_i,\ i\in A`$ (collapse equal values), joining distinct values if their sum is a value $`v_j,\ j\in C`$.

**Lemma 3.** There are absolute L and $`C_0`$ such that with probability tending to one every resulting graph has all components of size at most $`C_0\log b`$ and excess at most L. The failure probability for the size bound alone can be made $`O_\lambda(b^{-10})`$.

*Proof.* Select distinct vertex representatives and one control representative per distinct edge color (the sum of the two endpoint values). Write m for the number of vertices in a connected witness. Root and order a spanning tree with $`l=m-1`$ edges. For fixed D and bits, its l equations, each equating two vertex labels summed to its control label, have rank l by successively using leaves. Thus the probability cost is $`q^{-l}`$, even if colors repeat. There are at most $`4^l`$ rooted plane tree shapes, $`b^m b^l`$ choices of indices and $`2^{m+l}`$ choices of bits. Including q shifts, a tree of size m therefore has probability at most

```math
2qb(16 b^2/q)^l .
```

This rules out large components by using a subtree of size $`\lceil C_0\log b\rceil`$ for sufficiently small $`\lambda`$. In the rest take $`m\le C_0\log b+1`$.

If there are c tree colors, let $`r=l-c`$. For the additional edges, define their cycle vectors in the binary space on **all colors**: add the chord color basis vector to the sum of the color basis vectors along its tree path. Let u be the rank of these vectors. Selecting u basis chords imposes u further independent equations, since eliminating the tree vertex variables gives exactly the cycle equations on the control labels. Every color outside the tree occurs in a basis chord, so there are at most u such colors.

We claim that with high probability $`r+u\le4`$ simultaneously. For given r,u, choose repeat positions and earlier colors on the tree in at most $`m^{2r}`$ ways, and the basis chord endpoints in at most $`m^{2u}`$ ways. Allow b arbitrary indices for each new tree color and each basis chord, and two choices of bit on each selected index. Accounting for the choices of vertices, shapes and D, this gives the bound

```math
2qb(16 b^2/q)^l
                  (m^2/b)^r (2m^2 b/q)^u .                       \tag{12}
```

This is an overcount; only descriptions with the indicated ranks need be used. Summing for $`r+u\ge5`$ gives $`o(1)`$ since $`q\asymp_\lambda b^2`$.

It remains to show that low rank also bounds the **number** of chords. Let R be the positions in the tree occupied by colors used more than once there, so $`|R|\le2r`$; let U be the other positions. Classify a chord by its cycle vector and by the subset of R on its path. When its color is absent from U, its tree path is determined: the U positions are given by the U coordinates of the vector. There is at most one such chord per class.

Otherwise toggle the unique tree edge of that color on the path, in the sense of symmetric difference. The resulting edge set P is common to this class of chords with a U color. Its edge colors sum to zero as actual elements of G by the chord equation. Its odd-degree boundary is the symmetric difference of the chord's two endpoints and the two endpoints of the toggled tree edge. This boundary cannot have size two since vertex values are distinct. Nor can it be empty since the chord is not a tree edge. Thus it consists of four vertices, and the toggled edge must join two of them. There are at most six choices, each determining the path and the chord. Consequently the total number of chords is at most $`7\cdot2^{u+2r}`$; $`L=7\cdot 2^8`$ suffices. $`\square`$

## 7. Moving the triple price

Fix $`h\in[0,1/3]`$, take $`t>0`$ from Lemma 2 for the L of Lemma 3 and set $`\alpha=1/1000`$. Only sufficiently small fixed $`\lambda>0`$ will be used. Independently put each of the n non-anchor labels into A with probability $`\alpha`$, otherwise into C. Color each control label in C independently red with probability $`(1+\eta)/2`$, where

```math
h\le (1-\alpha)\eta,\qquad 0\le\eta<1/2.
```

The labels in A initially have independent fair colors. Use the graph of §6 on their centered values, with the **red** controls furnishing the allowed sums. For each color form the corresponding induced graph using just the vertices with that color in A. We use the weight

```math
R(G_{\rm red})B(G_{\rm blue}).                \tag{13}
```

Retain $`X=1`$, so there is never a duplicate value within one color. Only use the weight if at **every** common blue shift the collapsed graph has the bounds of Lemma 3; otherwise retain nothing. These instructions concern the actual chosen colors and sets, not the larger family of simultaneous choices in that lemma.

The measure is invariant: sums of like-colored values do not change with the shift, the controls used do not move, and the test over all shifts is unchanged. The induced graphs meet (10), and hence this is a nonnegative weight. At a projected table with no collision away from the proposed pair and none with it, the color integral is at most one by (9), and exactly one whenever the simultaneous good event in Lemma 3 holds. To justify dropping the test when taking an upper bound, fix the sets and the colors on C. If there is any retained coloring at all, the current collapsed graph is good, so (10) applies to every induced subgraph at this projection. This argument is also used below.

**Bounding the density.** Let

```math
c'=\frac{1-(1-\alpha)\eta}{2},\qquad
     D_*=(1-\alpha)^2(1-\eta^2)/2+
                   (1-(1-\alpha)^2)\,3/2
                      \le (1-h^2)/2+.002 .
```

For a projected pattern with $`j+1`$ doubletons and no other collision the density is at most $`(j+1)D_*^j`$. Indeed fix the proposed anchor pair. Each other doubleton within C must split, costing probability $`(1-\eta^2)/2`$. Each other doubleton meeting A must split too, costing $`1/2`$ even with any control colors fixed. Remove the A vertices of these doubletons from the weight. For a red vertex this costs at most one as a factor, for a blue vertex at most three by (10), hence at most three per such doubleton. Now all remaining A values are distinct, and (9) integrates the rest to one. Averaging the independent membership choices proves the bound.

With one triple and j additional doubletons, its third label must be blue and has centered value zero. For $`j\ge1`$, charging another removal if this label belongs to A gives the bound

```math
3(c'+\alpha)D_*^j < 1 .
```

For $`j=0`$ the cost is at most **$`3c'`$**: if the zero label is in A, it is an isolated vertex. Indeed any edge there would identify another A value with a control, which is impossible. No other projected pattern contributes.

For $`j\ge2`$, $`(j+1)D_*^j<1`$, and for $`j=1`$ it is at most one when $`h\ge1/5`$; otherwise $`3c>1.2`$. Thus, if

```math
(1-\alpha)\eta\ge h+\delta'\lambda                 \tag{14}
```

for an absolute $`\delta'>0`$, the density is at most $`K=\max(1,3c-\delta\lambda)`$ for a sufficiently small absolute $`\delta>0`$ and sufficiently small $`\lambda`$. We will achieve (14) without changing the limiting h.

**Tuning the color balance.** First work with unconditional iid centered addresses, the independent sets and the control colors. When necessary for this estimate, define the graph on A **indices** by the same rule, ignoring zero sums. Once the addresses are distinct this is the graph above. Define U to be the expected signed sum (red $`+1`$, blue $`-1`$) over A using the color law (13) with fair reference measure. For each connected component that fails the graph bounds of Lemma 3 define its contribution to U to be zero instead. The good components have independent normalized color laws, by (9) and multiplicativity. In particular an isolated vertex contributes zero and a component consisting of a single edge contributes $`-t`$, since the two monochromatic weights are $`1-t,1+t`$.

Let $`N_e`$ be the number of edges of the index graph. Direct counting gives

```math
\begin{split}
 E N_e &=\binom n2\alpha^2(1-1/q)
        \left[1-\left(1-\frac{(1-\alpha)(1+\eta)}{2q}\right)^{n-2}\right],\\
 b^{-1} E U&=-t\alpha^2(1-\alpha)(1+\eta)\lambda
                                      +O(\lambda^2)+o(1).          \tag{15}
 \end{split}
```

For the second line, the expected number of adjacent edge pairs is $`O(b^5/q^2)=O(\lambda^2 b)+o(b)`$, by summing over their two control witnesses (possibly the same), since the two distinct triple equations are independent. Both the number of edges and the number of vertices in components with at least two edges are bounded by a constant times that count. The constants are uniform in $`\eta`$.

Choose $`\eta`$ for each sufficiently large b to make

```math
n(1-\alpha)\eta+ E U=nh.               \tag{16}
```

The left side is continuous. By (15), first taking $`\lambda`$ small enough and then b large, it brackets the right side as $`(1-\alpha)\eta-h`$ ranges from $`t\alpha^2\lambda/2`$ to $`2t\alpha^2\lambda`$. These choices give the required range of $`\eta`$ and (14).

Here are the concentration details. Resampling one independent record (address, membership and control coin) changes at most the edges witnessed by a triple involving the record, before or after the resampling. The number of such triples has bounded second moment: there are $`O(b^2)`$ possibilities per record, each of probability $`1/q`$, with distinct equations pairwise independent. Even on the unconditional sample, any affected component contributing to U has size at most $`C_0\log b`$. Before and after the change, only components touching changed edges or the changed vertex can contribute to the difference. Thus the squared change of U has expectation $`O(\log^2 b)`$. Summing these estimates gives $`{\rm Var}(U)=O(b\log^2 b)`$, by the independent-coordinate variance inequality. The control signed sum concentrates on the same scale or better. Consequently their combined conditional center divided by b tends in probability to h.

Condition now on the projected anchor being the only doubleton, with no other collision. This amounts to the n other addresses being nonzero and distinct, an event of probability tending to $`e^{-2\lambda}>0`$. The concentration just proved persists and Lemma 3 applies with probability tending to one. On its simultaneous good event (13) is used without any further deletion on this projection; all colorings in A are allowed. Conditional on the graph, the remaining variance of the signed sum is at most the sum of squares of component sizes, $`O(b\log b)`$. Including the two anchor labels and taking absolute value therefore gives the desired concentration of H. The exceptional projected tables have color integral at most one as shown above.

Section 4 now gives the lower bound in (3), completing the proof. $`\square`$

The graph parameter t in this argument may be very small. No numerical approximation to the optimal coefficient of $`\lambda`$ in (4) is intended. The bounds separate two phenomena: a Poisson comparison surviving arbitrary shifts, and a stricter requirement caused by very rare projections of a single repeated column pair.
