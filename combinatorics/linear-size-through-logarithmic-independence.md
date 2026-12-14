# Linear size through logarithmic independence

*内部研究稿。未经外部评审或形式化，不作优先性主张。*

独立阶数随输入长度增长时，能否仍只花线性门数？在本文的计费下，阶数直至输入位数的对数，答案都是肯定的。再往上，门数下界来自必须容纳多少张不同电路。合并前两篇的结果后，这两道下界在等长输入、输出时给出全部阶数的量级。

这里能把前一稿的 $`\log k`$ 项去掉，靠的是让中间层越走越窄，然后反向逐级放宽。窄层未必能记住每组输入。证明区分两种代价：一个计数描述这组输入要多少个字，一个衡量能从中抽出几批已有熵的坐标。两者相差很大时，一个**只能几乎加法地保持熵**的接线仍能被迫增长。结构部分必须把损失按位数算清，不能先丢掉一个固定比例的样本。

## 1. Cost and statement

Write $`\log=\log_2`$. All gates have fan-in at most two; constants, wiring and fan-out are free. We charge the largest circuit size **among members of the support** of a law on functions. The circuits may differ, and the problem does not include the cost of drawing one. This is not an assertion on the number of seeds, the algebraic degree or a common circuit taking a seed as input.

**Theorem 1.** For $`m\ge1,\ 2\le k\le 2^m`$, the least cost of a law on functions from $`m`$ bits to $`m`$ bits with exactly uniform independent values on every $`k`$ distinct keys is

```math
\Theta\left(m+\frac{mk}{\log(2+m+k)}\right).       \tag{1}
```

The upper bound holds for any output length from 1 to $`m`$. For each fixed $`0<\epsilon<1`$ it is optimal up to constants depending on $`\epsilon`$ even for a single output, throughout $`2\le k\le 2^{(1-\epsilon)m}`$.

Here are the inputs.

* [E, *Linear and nonlinear independence from a permuted code*](linear-and-nonlinear-independence-from-a-permuted-code.md), Lemma 3 (popular sums). The structural input there is [Gowers–Green–Manners–Tao, Conjecture 1.1 and Theorem 1.2](https://arxiv.org/pdf/2311.05762v2#page=2). We also use the fixed orders of [E, Theorem 1]; alternatively use [Brehm–Ishai–Resch, Theorem 4.3](https://arxiv.org/pdf/2606.07009#page=19) for fixed-order laws, for which they also bound seed length.
* [D, *One running sum for all orders of independence*](one-running-sum-for-all-orders-of-independence.md), §§2–8, for extension beyond logarithmic orders and the final conversion to exact independence.
* [S, *Short labels, temporary collisions, and locally independent hashing*](short-labels-temporary-collisions-and-locally-independent-hashing.md), Theorem 1, for $`k>m^{1/10}`$.

For the lower bound, even one output must for each input coordinate change with probability $`1/2`$ on a fixed pair differing just there. Thus some member depends on at least $`m/2`$ inputs, costing $`\Omega(m)`$ for large $`m`$. On $`k`$ fixed keys the support must realize $`2^{mk}`$ tables in the equal-length problem. For one bit the signs given by products over sets of $`\lfloor k/2\rfloor`$ keys are orthonormal, so the support has log size at least $`\log\binom{2^m}{\lfloor k/2\rfloor}=\Omega_\epsilon(mk)`$ in the indicated range. Circuit descriptions of size $`l\le mk`$ require $`O((l+m)\log(2+m+k))`$ bits including output wires. Combining the two bounds proves the lower estimates, in the asymptotic sense of (1).

### The new step

For a vector map on keys and a set $`S`$ of $`s`$ keys we consider the row vector of its bits on the keys of $`S`$, taking the bit position uniformly. Its entropy is denoted by $`H(X(S))`$ for a map $`X`$. Repeating every position equally does not affect the row law. All sums of bits are over $`\mathbb F_2`$, and $`\odot`$ is coordinatewise product. We use Shannon entropy and relative entropy in bits.

**Proposition 2.** For any fixed $`0<\xi<.01`$, there exist $`s_*,c_*>0`$ such that for all large power-of-two $`m`$ a map on $`m`$-bit keys of length $`C_*m`$ and gate cost $`O(m)`$ satisfies

```math
H(X(S))\ge (1-\xi)s\qquad(s_*\le s\le c_*\log m) .           \tag{2}
```

Here $`C_*`$ can be any sufficiently large integer multiple of a fixed integer. One can take $`c_*\le 1/100`$ arbitrarily small.

The entropy in (2) is for the actual uniform row index, with no deletion. The extension and conversion in §9 use deletions. We emphatically do not prove the linear-map analogue of (2).

## 2. How much a list costs

Use a starting table $`X_0`$ of length $`C_0 m`$ before repetition, with the following two properties, for a sufficiently large fixed integer $`s_1`$ to be chosen. Any two key columns differ on at least $`.4`$ of the positions. On every list of size $`s\le s_1`$, the entropy on every coordinate projection of rank $`j`$ and every rank-$`j`$ linear image is at least $`j-1/10`$. Also each single key bit has entropy at least $`.9`$. These follow by stacking $`C_0`$ independent fixed-order maps of [E], of order $`s_1`$. On a fixed list of size $`\le s_1`$ the sampled rows are independent uniform strings. A binomial bound on each atom and a union bound give arbitrary fixed closeness to uniform on all these lists by taking $`C_0`$ sufficiently large. Fix the table. In particular it costs $`O(m)`$.

Set $`\delta=1/16`$. Let $`r(S)`$ be the least number of arbitrary binary columns of length $`C_0m`$ from which each column on $`S`$ can be predicted with error fraction at most $`\delta`$. The predictor may be any Boolean function of those columns, applied separately at each row with the same function, different functions for different keys. This price is monotone, between 1 and $`s`$ on nonempty lists. For $`s\le c_*\log m`$, the number of such lists with price at most $`r\le s`$ is bounded by

```math
2^{C_0mr+s2^r}.                            \tag{3}
```

Indeed after specifying the $`r`$ columns and the truth tables, the predictions identify the keys by distance. No decoder has to be built.

Call $`I`$ independent for packing if every $`J\subseteq I`$ has $`H(X_0(J))\ge\delta|J|`$. If $`i`$ cannot be added to $`I`$, a violating sublist and conditioning show $`H(X_0(i)\mid X_0(I))<\delta`$; the conditional majority predicts $`i`$ within the budget by the binary entropy bound. All lists of size at most $`s_1`$ are independent for packing.

Let $`g_j(S)`$ be the maximum number of keys in a union of $`j`$ disjoint such independent sets inside $`S`$, with $`g_0=0`$. Use linear interpolation to define $`g_p`$ for real $`p\ge0`$. These functions are monotone, subadditive in the list, and gain at most one per added key. Moreover $`g_p(S)/p`$ is nonincreasing for $`p>0`$ by dropping a smallest part at integer endpoints. We have $`g_1(S)\ge r(S)`$. More generally, if $`A`$ is a maximum packing for a positive integer $`j`$, then

```math
r(S\setminus A)\le |A|/j .                      \tag{4}
```

In fact each remaining key is predictable using any one part, so use a smallest part.

Choose a small constant $`\tau>0`$, put $`\lambda=1+\tau`$ and $`p_t=\delta\lambda^t`$ for integer $`t\ge0`$. For a small constant $`\varepsilon>0`$ define

```math
F_t(S)=g_{p_t}(S),\qquad x_t(S)=\varepsilon\lambda^t r(S)/F_t(S),
 \qquad P_t(S)=F_t(S)(1+x_t(S))^{-100}.                             \tag{5}
```

Set all three to zero on the empty list. Suppress $`S`$ when clear. Although $`P_t`$ need not be monotone in $`S`$, we have

```math
\begin{gathered}
  F_{t+1}\le\lambda F_t,\quad P_{t+1}\le\lambda P_t,\qquad
  P_t(S)-P_t(S\setminus J)\le |J|,\\
  F_t(U)\ge aF_t(S),\ U\subseteq S,\ 0<a\le1
               \quad\Longrightarrow\quad P_t(U)\ge a^{101}P_t(S).   \tag{6}
 \end{gathered}
```

Indeed $`x_t`$ cannot decrease with time. The derivative in $`F`$ of $`F(1+d/F)^{-100}`$ for $`d\ge0`$ is at most one, since $`(1+101x)/(1+x)^{101}\le1`$; decreasing $`r`$ only helps after a deletion. The last assertion uses $`x_t(U)\le x_t(S)/a`$. There is a witness sublist of size at most $`32F_t(S)`$ with unchanged $`F_t`$: take the union of maximizing packings for the two adjacent integers, using $`p_t\ge\delta`$. If keys come in disjoint pairs we can close this witness under mates at twice the cost.

The price in the denominator of (5) is used solely on the way down to shorter tables. We record a useful alternative.

**Lemma 3 (fast growth).** Suppose $`0<\tau<10^{-3}`$, $`\varepsilon`$ is sufficiently small depending on $`\tau`$, $`x_t\ge1`$, and $`P_{t+1}>P_t`$. One can remove a set of at most $`.12 F_t`$ keys, closed under mates if prescribed, leaving $`U`$ with $`P_t(U)\ge .7F_t`$.

*Proof.* Write $`F=F_t,\ F'=F_{t+1},\ p=p_t`$. If $`F'\le(1+.95\tau)F`$, then

```math
P_{t+1}/P_t\le(1+.95\tau)
              [1+.05\tau/(2(1+.95\tau))]^{-100}<1 ,
```

a contradiction. Since $`r\le g_1`$, $`x_t\ge1`$ requires $`p\ge\delta/\varepsilon`$ (first exclude $`p<1`$). Write $`b=\lfloor p\rfloor,\ b'=\lceil\lambda p\rceil,\ a=\lfloor.005\tau p\rfloor`$. Take a maximum $`a`$-packing $`A`$. Add the largest $`b-a`$ parts of a $`b'`$-packing attaining $`g_{b'}`$ after deleting from its parts the keys in $`A`$. Thus

```math
F\ge |A|+\frac{b-a}{b'}(F'-|A|),\qquad
 F'-F\le1.01\tau(F-|A|)
```

for the stated choice of $`\varepsilon`$. Hence $`|A|\le .06 F`$. Remove $`A`$ and any mates. Equation (4) gives $`r(U)\le |A|/a`$, while $`F_t(U)\ge .88 F`$. Thus $`x_t(U)=O(\varepsilon/\tau)`$, proving the lemma. $`\square`$

## 3. Wiring with a joint price

Take $`q_0=\lfloor c_*\log m\rfloor`$ and stop at the first $`T`$ with $`p_T\ge q_0`$. At depth $`t`$ use length

```math
N_t=C_* m\, 2^{-\lfloor\log(\lambda^t)\rfloor}.
```

These are even integers for large power-of-two $`m`$. Repeat $`X_0`$ to the full initial length. A forward step makes $`X_{t+1}`$ from $`X_t`$, for $`0\le t<T`$. Put $`Y_T=X_T`$, and make $`Y_t`$ from $`Y_{t+1}`$ with $`X_t`$ as an auxiliary table, for $`T-1\ge t\ge1`$. We do not return to depth zero. $`N_1=N_0`$.

In a step between $`t,t+1`$ call the main input the old table and the output the new table, regardless of orientation. Make $`n=N_{\rm new}/2`$ tuples. A group has $`b=N_{\rm old}/n\in\{1,2,4\}`$ entries per tuple, with all $`nb`$ slots filled by a permutation of the old positions. Use $`2g`$ single groups in $`g=100`$ pairs, and $`2D`$ more groups arranged in $`D`$ pairs for products. In a reverse step also use one auxiliary group, permuting the positions of $`X_t`$ with two slots per tuple. Make **two** output rows per tuple.

* In the linear view, add every entry.
* In the product view, add the single and auxiliary entries as before. For each product pair replace the two groups by the $`b`$ products of the entries in matching slots, then add.

We use $`D`$ a large absolute constant (depending on the desired precision). The total cost of all these steps is $`O(m)`$, since $`\sum_{t\ge0}\lambda^{-t}<\infty`$. The bit operations in these descriptions act simultaneously on columns when analyzing a list; the actual circuit evaluates on a single key.

Fix the old and auxiliary tables for a step. We need three properties. Probability for a *row test* will mean a uniform tuple and, when individual slots in groups are read, a uniform common slot index $`f\in[1,b]`$. Each selected old entry then has exactly the old row law, even though distinct entries need not be independent. A selected auxiliary entry uses its own uniform slot index.

1. The $`g`$ matchings of single groups, aligning slots, give $`g`$ directed permutations of the old positions. For every subset of at most half the positions at least $`1/20`$ of its outgoing edges leave it.
2. In the $`D`$ matchings of product groups, from the first entry to the second in each pair, every set of at least a quarter of the old positions receives at least $`D/8`$ edges from each vertex except at most a fraction $`\zeta`$ of the vertices. Here $`\zeta>0`$ is fixed first and $`D`$ is large enough depending on $`\zeta`$.
3. Take any list $`S`$, $`1\le s\le q_0`$, and one view. Select at most three entries from distinct groups, selecting both members of any product used in the product view. Let $`U_i`$ be their values on the list, $`R`$ the sum of the remaining terms, and include the slot indices in the side information $`G`$ along with $`R`$. If $`\mu_i`$ is the corresponding old or auxiliary row law, we require

```math
D_{\rm KL}(\mathcal L((U_i)_i,G)\|
                          (\bigotimes_i\mu_i)\otimes\mathcal L(G))
                       \le \ell_S:=\kappa\lambda^t r(S) .            \tag{7}
```

Here $`\kappa>0`$ is an arbitrarily small fixed constant. One can apply any maps separately to the entries and to the side information. In particular we can take differences on disjoint pairs of keys in a single group entry.

**Lemma 4.** There are wirings satisfying all three requirements at every step, for large enough $`C_*`$.

*Proof.* Use independent uniform permutations of positions in the groups. For the first property, a fixed set of $`a\le N_{\rm old}/2`$ positions has probability at most

```math
2^{g a H_2(.05)}(a/N_{\rm old})^{.95ga}
```

of violating the requirement, by marking exceptional edges and using sampling without replacement. Here $`H_2`$ is binary entropy. Summing over the sets gives $`o(1)`$. For a fixed source set of size $`\lceil\zeta N_{\rm old}\rceil`$ the probability of fewer than $`1/8`$ of its edges entering a fixed set of density $`\ge1/4`$ is $`\exp(-\Omega(D\zeta N_{\rm old}))`$. Indeed the exponential moment of the number of misses is bounded by that for independent trials by expanding the product of $`1+c1_{\rm miss}`$ for $`c>0`$. A union bound proves the second property with high probability.

For (7) expose all groups except the selected groups, keeping product groups in pairs if using their products. The sum contributed by exposed groups on each tuple is now fixed. Temporarily fill the **whole** selected groups by independent samples from their respective row laws. Conditioning on their exact marginal counts gives the desired law; this conditioning costs a factor at most
$`(1+\max_i N_i)^{3\cdot 2^s}`$, where the $`N_i`$ here are the corresponding input lengths. This is the multinomial type bound, since the prescribed counts attain a mode. Under the independent experiment the empirical distribution across the $`n`$ tuples of the at most twelve values and the fixed exposed sum has divergence $`> \ell_S`$ from the independent product with that same exposed marginal with probability at most

```math
(n+1)^{2^{13s}}2^{-n\ell_S}.
```

Use the multinomial upper bound separately within each exposed letter, then count joint types. Appending an independent uniform slot choice and retaining the indicated entries and $`G`$ cannot increase divergence. Under the reference law the retained entries are independent of the side information, as it uses only the remaining slots and their indices. Replacing the reference marginal of $`G`$ by its actual marginal can only decrease divergence. This proves the asserted test bound, including terms of $`R`$ from unused slots in the selected groups.

The logarithms of the type and conditioning factors are $`o(m)`$ uniformly for $`c_*\le 1/100`$. We have $`n\ell_S\ge C_*\kappa mr(S)/(2\lambda)`$. Equation (3) therefore pays for every list, by taking $`C_*`$ sufficiently large after $`C_0,\kappa`$; there are only constantly many choices of groups. Choose a successful wiring at each step in the indicated order. $`\square`$

One consequence of the first property is that for any real-valued function of an old position the mean absolute difference on two independent uniform positions is at most a constant times the mean absolute difference across a uniform single-group edge. Indeed this holds for cuts by expansion (for larger cuts take the complement), and then by integrating cuts. It holds also for Hamming distance by adding coordinates.

## 4. What small entropy growth says about old positions

Apply either the identity or the linear map $`\Delta`$ of pairwise differences in a perfect matching on $`S`$. Denote the chosen map by $`J`$. In particular in the product view we take $`J`$ **after** multiplication. Write $`\mu`$ for the law of $`J`$ of a uniform old row on $`S`$, $`h`$ for its entropy, $`h'`$ for the analogous entropy of the new table, and $`\gamma_v`$ for the new law within view $`v`$. Define

```math
L=1+\ell_S+(h'-h)_+ .
```

Every $`O(L)`$ in §§4–6 has an absolute constant independent of $`\zeta,D`$ and the constants used in the induction.

For any slot added linearly in a view, write the projected output $`Y=U+R`$ where $`U`$ is its projected value and $`G`$ contains the rest $`R`$ and the indices. For a main input this gives

```math
H(Y\mid G)=H(U\mid G)\ge h-\ell_S,\qquad
  h'\ge h-\ell_S,\quad H(\gamma_v)\le h+2L,\quad I(Y;G)\le 3L.       \tag{8}
```

Indeed both views have singles and their average entropy is at most $`h'`$. For a random letter drawn from a law $`\rho`$, call $`-\log\rho`$ at that letter its information. The mean negative part of a log likelihood ratio under its numerator is at most $`1/\ln2`$, by integrating its tail bound $`2^{-t}`$. Thus (7),(8) imply

```math
\mathbb E|-\log\mu(U)+\log\gamma_v(Y)|=O(L)
```

by inserting the conditional probabilities given $`G`$, equal under the translation. Apply this in the linear view to the two slots of a single-group edge. By the last comparison in §3 and Jensen, and then by using one single in each view,

```math
\mathbb E|-\log\mu(U)-h|
               +\mathbb E|-\log\gamma_v(Y)-h|=O(L).                \tag{9}
```

Use the metric $`\operatorname{dist}(W,W')=\dim W+\dim W'-2\dim(W\cap W')`$ on subspaces of the projected space.

**Lemma 5 (labels at variable widths).** Each old position $`u`$ can be labelled by a coset $`a_u+W_u`$ containing its projected value. For a uniform position the entropy of this label and the mean of $`|\dim W_u-h|`$ are $`O(L)`$. For **any two distinct main groups** in a tuple, their aligned positions $`u,v`$ satisfy

```math
\mathbb E\operatorname{dist}(W_u,W_v)=O(L). \tag{10}
```

More precisely labels have positive integer widths with mean $`O(L)`$, at most $`2^{O(w)}`$ possibilities through width $`w`$, and dimension within $`O(w)`$ of $`h`$.

*Proof.* For each positive integer $`w`$ restrict $`\mu`$ to points with information within $`w`$ of $`h`$, without renormalizing. Use [E, Lemma 3] with this restriction $`\rho`$, $`Z=2^h`$, $`K=2^{4w}`$. We get at most $`K^b`$ pairs of cosets of a common direction per pair, of dimension $`\le h+12w`$, covering all but $`1/K`$ of the $`\rho\times\rho`$ mass of pairs with
$`(\rho*\rho)(U+V)\ge1/(KZ)`$. Here $`b`$ is absolute. These lists are fixed at each width.

Use any two main groups in the linear view, so $`Y=U+V+R`$. Restrict both inputs and the output to information within $`w`$ of $`h`$, and their joint log likelihood ratio with $`G`$ in (7) to at most $`w`$. The output set has size at most $`2^{h+w}`$. Under the reference in (7) nonpopular sums reaching that set have probability at most $`2^w/K`$ after restriction of the inputs, even for a fixed shift. Uncovered popular pairs cost at most $`1/K`$. The actual probabilities on the restriction are at most $`2^w`$ times these. Discard also rectangles of dimension $`<h-Cw`$, for a sufficiently large absolute constant $`C`$. Already the old marginal on typical points of each such coset is at most $`2^{-(C-1)w}`$. Thus except for $`O(2^{-w})`$ additional probability, there is a covering pair at that width.

Give this edge its least passing width and a corresponding pair of labels. That width has expectation $`O(L)`$: sum the failure bounds over $`w`$, charging the actual three information deviations by (9) and the positive part of the log likelihood ratio by (7). No integration of a bound proportional to $`L/w`$ is used. Choose for each vertex an incident label of least width from the $`g`$ single-group matchings. This has the same mean bound since a uniform outgoing edge samples a uniform vertex. Encoding the width in unary and the label within its list proves the entropy bound.

To compare labels, on a typical old position at width $`w`$ the probability of lying in the intersection of **any** two listed cosets through width $`w`$ with intersection dimension $`<h-C'w`$ is $`O(2^{-w})`$, by the same atom estimate and the list size, increasing $`C'`$. Thus for a vertex label and an incident edge label, their subspaces have expected distance $`O(L)`$. Indeed sum the failure probabilities at every $`w`$ for the two widths to be at most $`w`$, for typicality and for this intersection test. On success the distance is $`O(w)`$. The labels of both endpoints on the tested edge have identical direction, giving (10) by the triangle inequality. $`\square`$

We give two consequences. First, order the projected coordinates in any way. Write $`B(W)`$ for the set of pivot coordinates, keeping successive coordinate functionals if they increase rank on $`W`$. Inclusion of spaces implies inclusion of pivot sets: independence of a functional from earlier ones persists on enlarging the space. Thus symmetric difference size is at most subspace distance. From (10) and the Hamming comparison in §3 there is a single set $`B`$ with

```math
\mathbb E |B\triangle B(W_u)|=O(L),\qquad
  |B|=h+O(L),\qquad H(U\mid U_B)=O(L).
```

For the last assertion first give the label, and then at most the missing pivots. If a set $`I`$ is ordered first, $`H(U_I)\le |B\cap I|+O(L)`$ by the same encoding and the definition of pivots. If each bit on $`I`$ has probability of one less than $`1/4`$, then
$`h\le |B|-(1-H_2(1/4))|B\cap I|+O(L)`$. In particular

```math
H(U_I)=O(L).                           \tag{11}
```

Second, for any further linear test $`K`$ of the projected letters, (8) applied to a single gives

```math
H(KY_{\rm new})\le H(KU)+O(L),                                \tag{12}
```

including the one bit for the random view. Indeed condition on $`G`$ within each view and then pay $`I(Y;G)`$. In a reverse step write the projected linear view as $`Y=U+V+R`$ with $`V`$ the auxiliary entry. By (7), $`H(KV)\le H(KV\mid G)+\ell_S`$, while $`H(KV\mid G)\le H(KY)+H(KU)`$. The within-view version of (12) therefore gives

```math
H(KV)\le 2H(KU)+O(L).                    \tag{13}
```

## 5. Forcing a partition when the full list stalls

A partition space on $`s`$ bits has one free common bit for each of a collection of disjoint nonempty blocks. Uncovered bits are zero. It is closed under $`\odot`$.

**Lemma 6.** If a subspace $`W\subseteq\mathbb F_2^s`$ satisfies

```math
\Pr_{u,v\ {\rm iid\ uniform\ on}\ W}
                           (u\odot v\in W)\ge 2^{-l},
```

then its distance to some partition space is $`O(l)`$.

*Proof.* In systematic coordinates write $`W=\{(z,zA)\}`$ with row inputs $`z`$. For uniform $`z`$ the conditional probability in question equals

```math
2^{-\operatorname{rank}(\operatorname{diag}(z) A
                                     -A\operatorname{diag}(zA))}.
```

Choose a maximum set $`J_0`$ of $`d`$ columns of $`A`$ having two disjoint row bases $`I_1,I_2`$: the two $`d\times d`$ submatrices are invertible. Conditional on $`(zA)_{J_0}`$, the $`d`$ bits $`z_{I_1}`$ are still uniform independent, by $`I_2`$. Restrict the matrix to $`I_1,J_0`$ and multiply on the right by $`(A_{I_1,J_0})^{-1}`$. This gives a fixed matrix plus an independent uniform diagonal. As the successive leading square submatrices grow the rank cannot decrease and increases with conditional probability at least $`1/2`$: extend a nonsingular minor by the new row and column and use its determinant. The expected negative power of two above is therefore at most $`(3/4)^d`$, so $`d=O(l)`$.

For each remaining column subtract a combination of $`J_0`$ agreeing on $`I_1`$, or one agreeing on $`I_2`$. Outside $`I_1\cup I_2`$ the two residuals cannot have a nonzero entry each in **distinct** rows, or the new column would extend both bases. Thus some choice leaves zero or a unit vector there. Change the $`2d`$ designated rows of the residuals to zero, and set the columns $`J_0`$ to zero. The total matrix change has rank at most $`3d`$, since all subtractions, including zeroing $`J_0`$, use the same column span. The new graph is a partition space, with distance at most $`6d`$. $`\square`$

**Lemma 7.** For $`J`$ the identity in §4 there is a partition space $`P`$ with

```math
|\dim P-h|=O(L),\qquad H(KU)\le \dim K(P)+O(L)                 \tag{14}
```

for every linear map $`K`$, with $`U`$ the uniform old row on the list.

*Proof.* Select a single slot and an aligned product pair in the same tuple and write the product view

```math
Y=X+U\odot V+R .
```

Use the old labels at the three positions. Each pair of positions satisfies (10), by looking at this same wiring in the **linear** view. Thus at a variable integer width of mean $`O(L)`$ all three labels have width at most $`w`$, pairwise distances at most $`w`$, and dimensions within $`O(w)`$ of $`h`$. We can require also the three old information deviations, the new one and the positive log likelihood ratio of (7) to be at most $`w`$, with the same mean bound.

Here is a precise additional test at each width. For any such triple of labels pass to the common intersection $`W`$ of their directions, of dimension $`h+O(w)`$; each coset splits into $`2^{O(w)}`$ translates of $`W`$. For fixed side information consider each triple of these translates with independent uniform points on them. Call it bad if its probability of producing an output in the typical set of size at most $`2^{h+w}`$ is below $`2^{-Cw}`$. On typical inputs their independent old masses are dominated on these translates by $`2^{O(w)}`$ times the independent uniform masses (use the atom bound $`2^{-h+w}`$). The cost for all choices of labels and translates is $`2^{O(w)}`$, and transfer to the actual law costs at most $`2^w`$ on the likelihood restriction. Thus the probability of a bad triple there is $`O(2^{-w})`$ for large enough absolute $`C`$, uniformly after integrating the side information. This union does not require labels to be functions of the values. Taking the least width passing all the tests still costs $`O(L)`$ in expectation by tail summation.

For a passing triple, the independent uniform $`X`$ smooths the product on cosets of $`W`$. Since $`2^{h+w}/|W|=2^{O(w)}`$, some coset contains $`U\odot V`$ with probability at least $`2^{-O(w)}`$ under the uniform experiment. By two applications of Cauchy–Schwarz the four products of two independent copies on each side all lie in this coset with probability at least the fourth power of that probability. Their sum is $`(U+U')\odot(V+V')`$. The two differences are independent uniform on $`W`$, so Lemma 6 applies. Thus each of the three directions is within $`O(w)`$ of a partition space. In particular, choosing a nearest partition space at **each old position**, its expected distance from the label direction is $`O(L)`$, since the position of $`X`$ is uniform.

The symmetric difference of the collections of blocks of two partition spaces has size at most three times their subspace distance. Indeed join blocks on the two sides when they intersect. In each connected component the intersection of the spaces has at most one free bit, and has none if any coordinate in that component is uncovered on one side. A component of size two with one free bit is a common block, and $`j\le3(j-2)`$ for $`j\ge3`$. Conversely the distance is at most the symmetric difference, by keeping the common blocks. Thus (10) and the cut comparison of §3 give a single partition space $`P`$ within expected distance $`O(L)`$ of the label directions: use a best fixed member of the collection against the uniform vertex. Its dimension is $`h+O(L)`$. Given a vertex label, the image on $`K`$ is supported on a coset of dimension at most $`\dim K(P)+\operatorname{dist}(W_u,P)`$. Paying the label entropy as well proves (14). $`\square`$

## 6. Revealing one side of a pair

For a perfect matching on $`S`$, let $`U,V`$ be the old values in an aligned uniform product pair (also choose the pair index uniformly in $`[1,D]`$). Call a pair of keys active if its old difference is 1 with probability at least $`1/4`$. On each active pair designate either endpoint, making a sublist $`C`$. Let $`h=H(\Delta U)`$ and $`h'=H(\Delta Y_{\rm new})`$. Then

```math
2h'\ \ge\ \tfrac18 H(U_C)-h-\ell_S
                                  - O(s\zeta\log(2/\zeta)).        \tag{15}
```

Indeed, include the pair index in (7); both marginals are exact. Include $`V`$ as well as the remaining sum and indices in $`G_1`$, so $`I(U;G_1)\le\ell_S`$. For $`A(V)\subseteq C`$ keep the designated endpoint precisely if the difference of its pair in $`V`$ is one. From $`G_1,\Delta U`$ and the differences of the product view one reads $`U_{A(V)}`$. For two bits the difference of the products is

```math
U_1\Delta V+V_1\Delta U+\Delta U\Delta V.
```

Therefore $`2h'\ge H(U_{A(V)}\mid G_1)-h`$, since the entropy of the product view of the differences is at most $`2h'`$.

Order $`C`$, and put $`a_i(U)=-\log\Pr(U_i\mid U_{<i})`$ with the previous coordinates in $`C`$. By the entropy chain rule, giving **all** preceding bits for each selected bit only lowers conditional entropy. Replacing the conditional information given $`G_1`$ and those preceding bits by $`a_i`$ costs at most $`\ell_S`$ in the sum: the differences in expectation are the conditional divergences, nonnegative for each value of $`G_1,U_{<i}`$, and their full sum without the selection indicators is $`I(U_C;G_1)`$. Thus

```math
H(U_{A(V)}\mid G_1)\ge
                    \sum_{i\in C}\mathbb E[1_{i\in A(V)}a_i(U)]-\ell_S .
```

For each $`i`$ separately, property 2 of §3 gives exposure on at least $`1/8`$ of the edges from every position except a fraction $`\zeta`$. Under the uniform old law $`\Pr(a_i>t)\le 2^{1-t}`$, so on any such exceptional fraction the integral of $`a_i`$ is at most $`O(\zeta\log(2/\zeta))`$. This proves (15) without any assertion that the product pair is independent after conditioning on wiring.

## 7. The downward pass

Here are the parameters, in order. Write

```math
\beta=1-\xi/4,\qquad a_0=4^{-101},\qquad c=10^{-8}a_0 .
```

Choose $`\zeta`$ sufficiently small in (15) so the whole $`O`$-term is at most $`c 2^{-110}s`$, and choose $`D`$ as in §3. Choose $`\tau>0`$ sufficiently small depending on $`c,a_0,1-\beta`$ and the absolute constants of §§4–6. In particular $`0<\tau<10^{-3}`$ and $`\lambda\beta<1`$. Take $`0<e_Y<\xi/100`$. Take $`\varepsilon`$ sufficiently small for Lemma 3 and at most $`10^{-10}e_Y`$; then $`0<e\le c a_0 2^{-120}\varepsilon`$. Use $`B\ge1/\tau,\ B_Y\ge 10^6 B/(ca_0)`$, and take $`s_1`$ sufficiently large after these choices, in particular

```math
2B/(\delta s_1)\le ca_0 2^{-120},\qquad
                 \delta s_1/2\ge B_Y.
```

Take $`0<\kappa\le \tau e/100`$, then choose $`C_0,C_*`$. For a list define

```math
E_t=\lambda^t(B+e r(S)),\qquad E^Y_t=\lambda^t(B_Y+e_Y r(S)).
```

Thus $`E_t\le10^{-6}ca_0 E^Y_t`$ and $`\ell_S\le\tau E_t/100`$. All bounds below hold simultaneously on the fixed wirings of Lemma 4.

For $`s\le q_0`$ we claim

```math
\begin{array}{ll}
  H(X_t(S))\ge \beta P_t(S)-E_t & (t\ge0),\\
  H(\Delta X_t(S))\ge c P_t(S)-E_t & (t\ge1)
                \quad\text{for every perfect matching on }S .
 \end{array}                                                        \tag{16}
```

At $`t=0`$ the full entropy is at least $`\delta g_1=F_0`$. For $`s\le s_1`$ both claims follow directly by summing the losses in (8) from depth zero: their sum through depth $`t`$ is bounded by $`\kappa r(S)(\lambda^t-1)/\tau`$. Use §2 for the initial rank $`s`$ or $`s/2`$. Also the full test cannot fail at the first step since $`\beta P_1\le \beta\lambda F_0`$.

Suppose a first failure occurs in passing from $`t`$ to $`t+1`$, and consider the failing kind of test, with coefficient $`a=\beta`$ or $`c`$. Take a list and test maximizing the positive deficit $`a P_{t+1}-E_{t+1}-h'`$, with the smallest possible list among ties. For the full test this gives

```math
h'-H(X_{t+1}(S\setminus J_0))\le\beta |J_0|
                     \quad(J_0\subseteq S),                       \tag{17}
```

by (6) and monotonicity of the error in the list. Also $`s\le64F_{t+1}\le65F_t`$ in either case: pass to the witness of §2 and retain mates for the second test. This cannot decrease the deficit.

Put $`F=F_t,\ P=P_t,\ x=x_t`$. Necessarily $`P_{t+1}>P`$ by (8), the old bound and $`E_{t+1}-E_t=\tau E_t`$; in the only missing old case ($`t=0`$, differences) this inequality holds directly since $`p_1<1`$. Thus $`F_{t+1}>F`$. As $`s>s_1`$ and $`F<s`$, packing arbitrary parts of size $`s_1`$ gives

```math
F\ge p_t s_1/2 .                           \tag{18}
```

For $`p_t<1`$ use $`F=p_tg_1`$; otherwise use $`\lfloor p_t\rfloor`$ parts, which cannot already cover $`S`$.

If $`x\ge1`$, use Lemma 3. On its remaining sublist $`U`$ the old estimates apply, since $`p_t\ge\delta/\varepsilon`$. Its error $`E_t(U)\le .01 c F`$ by (18), $`x_t(U)=O(\varepsilon/\tau)\le1`$ and the choice of $`e/\varepsilon`$. The old entropy on the full list for the same test is at least $`.69 aF`$, by projection. But $`h'<a\lambda 2^{-100}F`$; furthermore $`\ell_S\le\tau E_t/100\le\tau aP/100`$ by positive deficit and $`P_{t+1}\le\lambda P`$. This contradicts (8).

We may therefore assume $`x<1`$, so

```math
P\ge2^{-100}F,\qquad E_t\le .01ca_0 P,\qquad
        s\le65\cdot2^{100}P.                                      \tag{19}
```

The error bound follows again from (18) and $`x<1`$. For either test with the old estimate, $`h'-h\le\tau P`$, and $`1\le\tau E_t`$, so $`L\le3\tau P`$.

**Full test.** Let $`J_0`$ be the singleton blocks of the partition from Lemma 7, identified with their coordinates. From (14), then (12),

```math
H(X_{t+1}(S\setminus J_0))\le h-|J_0|+O(L).
```

Apply (17) and $`h'\ge h-\ell_S`$. Thus $`|J_0|\le O(L)/(1-\beta)<F/4`$. The remaining coordinates are covered by the uncovered (zero) bits of the partition space and the endpoint sets of two matchings internal to its nonsingleton blocks: alternate the edges of a path on each such block. At least one of these three sets $`U`$ has $`F_t(U)\ge F/4`$ by subadditivity. On it the old entropy, of the full test on zero bits or of differences on matching edges, is $`O(L)`$ by (14). Yet it is at least $`ca_0P-E_t`$ by the old (16) and (6). We are at $`t\ge1`$, so both bounds are available. This is impossible for small enough $`\tau`$.

**Difference test.** If $`t\ge1`$, the endpoints of the inactive pairs have $`F_t`$-value below $`F/4`$: otherwise (11) would contradict the old difference bound as just argued. At $`t=0`$ there are no inactive pairs by initial distance. In either case designate one endpoint on each active pair so $`F_t(C)\ge F/4`$, by taking the better of two complementary choices. Then $`H(U_C)\ge\beta a_0 P-E_t\ge a_0P/2`$. Both $`h'`$ and $`h`$ are at most $`2cP`$ by failure and (8), without needing the old difference bound at zero. By (19) the last error of (15) is less than $`cP`$. Equation (15) now gives a contradiction to the choice of $`c`$. This proves (16).

## 8. The return to large tables

We prove, for $`1\le t\le T`$,

```math
H(Y_t(S))\ge\beta s-E^Y_t .                   \tag{20}
```

At $`T`$, $`F_T=s`$ and $`P_T\ge s-100\varepsilon\lambda^T r(S)`$, so (16) suffices. In the step from $`t+1`$ back to $`t`$, let $`h,h'`$ be the corresponding old and new entropies on a list maximizing the positive deficit if one exists. Again (17) holds for the new table. With $`E^*=E^Y_t`$,

```math
E^*<\beta s,\qquad h\ge\beta s-\lambda E^*,\qquad
           L\le 3\tau E^* .
```

Here the main old table is $`Y_{t+1}`$, while the extra single is drawn from $`X_t`$.

We first show $`F=F_t(S)\ge .005 E^*`$. For $`p_t<1`$, $`g_1\ge\max(r(S),\min(s,s_1))\ge \max(r(S),B_Y)`$, which suffices. For $`p_t\ge1`$ we can assume $`F<s`$; as in (18), $`F\ge p_t s_1/2\ge\lambda^t B_Y`$. Remove a maximum $`\lfloor p_t\rfloor`$-packing of size at most $`F`$, leaving $`U`$. By (4), $`r(U)\le 2F/p_t`$. By projection, the old (20), then (8),

```math
h'\ge \beta(s-F)-\lambda^{t+1}(B_Y+2e_Y F/p_t)-\ell_S
                  \ge \beta s-4F-\ell_S.
```

If $`F<.005E^*`$ this is impossible. In particular

```math
x_t\le200\varepsilon/e_Y,\quad
   P_t\ge .99 F,\quad E_t\le .001 c a_0 F,\quad L\le600\tau F .
```

Apply Lemma 7 to the main old positions. The same deletion of singleton blocks as in §7 costs $`O(L)/(1-\beta)<F/4`$ keys. Again there is a set $`U`$ with $`F_t(U)\ge F/4`$ of zero bits or pairs carrying zero differences in that partition. On **the auxiliary table** the corresponding entropy is $`O(L)`$ by (14) and (13). But (16) at $`t\ge1`$ bounds it below by $`ca_0 P_t-E_t`$, again impossible for small $`\tau`$. Thus (20) holds, and $`Y_1`$ satisfies (2) for sufficiently large fixed $`s_*`$, by $`r\le s,\ \beta=1-\xi/4`$ and the choice of $`e_Y`$. This proves Proposition 2.

## 9. The conversion without a logarithmic loss

We specify the interface with [D] since its cost with the original initialization would not give (1). First work at large power-of-two $`m`$, $`k\le m^{1/10}`$. Use the constants of [D, §§2–3], independent of the letters used for the proof of Proposition 2. In particular

```math
d_s=\max(d_0,\lceil As/\log m\rceil),\quad
  \eta=10^{-5},\qquad \alpha=.2 .
```

Use Proposition 2 with $`\xi=10^{-8}`$ and $`c_*\le\min(.01,d_0/A)`$. Take $`s_0`$ in [D] also at least $`\max(s_*,10^9)`$, and $`C_*=3C_1 d_0`$ a sufficiently large multiple as in Proposition 2, by choosing $`C_1`$ sufficiently large and divisible. For large $`m`$, $`q_0\ge 10s_0`$ and $`d_{q_0}=d_0`$.

Take the table of Proposition 2 and add a permuted stack of independent maps of fixed order $`10s_0`$ from [E], using a uniform independent permutation of the stack's rows. We fix a choice satisfying both of the following.

* The undeleted small tests (17) of [D] hold on all lists through $`10s_0`$. Indeed for each such list the stack gives independent uniform strings, also conditional on the permutation. Use bounded independent concentration on each nonzero sign, as there.
* Through $`q_0`$ the entropy on all lists of size $`s\ge s_0`$ is at least $`(1-2\xi)s`$. Indeed condition instead on the entire stack. As in the proof of Lemma 4 the probability, on one list, of mutual information $`>\xi s`$ between the two row values for the empirical joint law is at most

```math
2^{O(2^{2s}\log(C_*m))-C_*m\xi s}.
```

This is summable even over $`2^{ms}`$ lists. The entropy of a sum is at least its conditional entropy given the second term, giving the claim.

For each such list delete rows at values of full mass $`>2^{-.8s}`$. Their total fraction is at most $`(2\xi s+1/\ln2)/(.2s)<\eta`$, by bounding the mean positive part of the log likelihood ratio to uniform. With the unchanged denominator, the surviving row subprobability $`\mu`$ satisfies

```math
M_1(\mu)=2^s\sum_z\mu(z)^2\le 2^{.2s},\qquad
       M_{d_s}(\mu)=\sum_b|\widehat\mu(b)|^{2d_s}\le M_1(\mu)
```

by binary Fourier orthogonality and $`|\widehat\mu|\le1`$. This is exactly [D, (3)] at the new initial level $`Q=q_0`$, of length $`3C_1md_Q`$.

If $`2k>q_0`$, use the extension steps of [D, §§3–7] through $`H=2k`$, keeping the intermediate levels. Each nonfinal order increases by a fixed factor bounded away from one. Now **every** order $`Q`$ used satisfies $`Q\ge c_*\log m/2`$, so $`d_Q=O(Q/\log m)`$. Consequently the total of the lengths, and the cost of the fixed tables, are $`O(m+mk/\log m)`$. If $`2k\le q_0`$, use just the initial table. For either choice, the first level $`Q\ge s`$ on any test $`s_0\le s\le2k`$ has $`d_Q\le 2d_s`$, including tests below $`q_0`$.

Thus [D, §8] applies without other changes. To recall the roles of the estimates: two independent permutations of each level are summed in packets of $`3d_Q`$, multiplied bitwise between the sides, and sent through a transpose code. The character estimate [D, (20)] uses the first level covering the support size $`s`$, so the price for sampling without replacement is paid at length at most $`6 C_1m d_s`$. The smaller nonzero supports are killed by one further exact fixed-order map. The positive Gram correction there only reweights the resulting support. This proves exact independence at the same cost.

For general input length pad to the next power of two, using zeroes, and project the outputs. For larger $`k>m^{1/10}`$ use [S, Theorem 1] directly on the original lengths: for large $`m`$, $`k\ge \log^8(2+m)`$ and $`\log k\asymp\log(2+m+k)`$. The remaining bounded lengths are covered by truth tables. This finishes the proof of (1). $`\square`$
