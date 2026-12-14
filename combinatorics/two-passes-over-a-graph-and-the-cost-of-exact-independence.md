# Two passes over a graph and the cost of exact independence

*内部研究稿。尚未经外部同行评议或形式化检查，不主张优先权。*

给定输入和输出都是 $`m`$ 位，联合独立的阶数为 $`k`$。在 $`k\le(\log_2 m)/100`$ 的范围，本文把前稿中任意固定正幂的附加开销降到对数幂：线性无关输入用 $`O(m\log^2(2k))`$ 个异或门，任意不同输入用 $`O(m\log^3(2k))`$ 个布尔门。还可放大 $`k`$ 的范围，代价是常数依赖于离端点的距离。独立性精确，但门数逐个函数计算，允许不同接线；并未给出短种子或高效抽样。文中的度数是绝对常数，指每次更新一行所读的旧行数，并非总电路深度。

## 1. The two costs

Logs are binary. Gates have fan-in at most two. Constants, wiring and fan-out are free. For a distribution on functions, a size bound means that **every** member of the support has such a circuit. There is no charge for selecting this member.

**Theorem 1.** Fix $`0<\epsilon<1`$. With input and output space $`\mathbb F_2^m`$, the following laws exist.

1. If $`1\le k\le\max(1,(1-\epsilon)\log m)`$, there is a law on linear maps of XOR size $`O_\epsilon(m\log^2(2k))`$ whose values on every set of at most $`k`$ linearly independent vectors are jointly uniform.
2. If $`1\le k\le\max(1,(1-\epsilon)(\log m)/2)`$, there is a law on functions of Boolean size $`O_\epsilon(m\log^3(2k))`$ whose values on every set of at most $`k`$ **distinct** vectors are jointly uniform.

Both laws give exact independence. The bounds apply also to shorter outputs by projection. They are nonuniform and say nothing about efficient sampling. For the fixed-order background and other criteria, including degree, see [Brehm, Ishai and Resch, Theorem 1.1 and §4](https://arxiv.org/pdf/2606.07009#page=3).

In [Linear and nonlinear independence from a permuted code](linear-and-nonlinear-independence-from-a-permuted-code.md), abbreviated [E], the cost was $`O_\alpha(mk^\alpha)`$ for each fixed $`\alpha>0`$ in a smaller logarithmic range. We keep its permutation, adjustment of density, and quadratic rank amplification. We use its popular-sums lemma and elementary initial code. The new part replaces its encoder proposition. We give the final deductions, since the ranks and the margins in the estimates have changed.

Write

```math
\eta=10^{-4},\qquad \beta_0=\tfrac12+\epsilon/20,\qquad
 \beta_1=\tfrac12+\epsilon/10 .
```

For a binary $`N\times m`$ encoder $`E`$ and a full-column-rank $`m\times h`$ matrix $`X`$, let $`\mu_{E,X}`$ be the law of a uniform row of $`EX`$, counting indices.

**Theorem 2.** There is an integer $`h_b=h_b(\epsilon)`$ such that, for $`1\le H\le 2(1-\epsilon)\log m`$ and any sufficiently large integer $`C=C(\epsilon)`$ or larger, an encoder exists of length $`N=Cm`$, relative distance at least $`1/4`$, and XOR size $`O_{\epsilon,C}(m\log^2(2H))`$, with

```math
\mu_{E,X}(A)\le\eta\quad
 \big(h_b\le h\le H,\ X\text{ as above},\ A\subseteq\mathbb F_2^h,\
                       |A|\le 2^{\beta_0h}\big).                 \tag{1}
```

In particular we may delete up to $`\eta N`$ row indices, depending on $`X`$, and have no remaining multiplicity above $`N2^{-\beta_0 h}`$.

Two difficulties are distinct. A sparse graph has to obstruct simultaneous local concentration even when the labels, the metric and a deletion set are chosen **after** its edges. We sample the graph in two passes. A small collection of representatives in the first pass reduces the description cost for the second. This costs a factor $`O(\log h)`$ in the metric radius. Consequently a single encoder update is expected to gain only $`\asymp h/\log h`$ bits of dispersion. A failure probability exponential in $`Nh/\log h`$ will not pay for the $`2^{mh}`$ choices of $`X`$ at fixed rate. Instead we track the same $`X`$ through many updates. We price a large backwards step in proportion to the size of the loss, not just as a failed update. Only after accumulating a whole trajectory do we pay for the choice of $`X`$.

## 2. A graph with a second pass

Here the scale $`\log h`$ corresponds to a double logarithm of the allowed alphabet size $`2^h`$. For the metric Poincaré bound for random regular graphs, and compression of maps in that context, see [Altschuler, Dodos, Tikhomirov and Tyros, Theorem 1.5 and §8](https://arxiv.org/pdf/2509.25489v4#page=5). We need an assertion with a success subset, deleted vertices, and a simultaneous choice of the metric. We prove it directly.

There are $`N`$ old and $`N`$ new vertices. Each new vertex, also called a row, independently samples $`2D`$ old vertices uniformly with replacement. The first and last groups of $`D`$ samples are the two passes. Mass of an old set always means its size divided by $`N`$.

**Lemma 3.** There is an absolute integer $`D`$ for which the following hold with probability at least $`1-\exp(-cN)`$ for all large $`N`$, where $`c>0`$ is absolute.

- Any set of at least $`\eta N/2`$ rows contains a row with at least two sample positions in any prescribed old set of mass at least $`\eta`$, simultaneously for all these choices.
- For every integer $`1\le h\le 2\log N`$, let $`r=\lceil\log(2+h)\rceil`$. Label all but at most $`3\eta N`$ old vertices by at most $`\min(2^h,N^{1/5})`$ symbols in an arbitrary metric; the others are blank. Suppose that for some $`R>0`$, every ball of radius $`(6r+1)R`$ centered at a used symbol has mass at most $`\eta`$, counting the old vertices with labels there. Then fewer than $`.8\eta N`$ rows have their nonblank samples at pairwise distances at most $`R`$. The assertion is simultaneous over all the data, including $`R`$.

*Proof.* For the first part the probability of at most one hit in a given row is at most $`(2D+1)(1-\eta)^{2D-1}`$. Take the product over the indicated rows and sum over at most $`2^{2N}`$ pairs of sets. Choose $`D`$ sufficiently large for this and the following estimates.

Put $`\delta=.01`$. For a row set $`S`$ of size at least $`\eta N/2`$, join old vertices if they occur in the first pass of a common row of $`S`$. With exponentially high probability, for every such $`S`$, any two disjoint old sets of size at least $`\delta N`$ have a joining edge. Indeed a fixed triple fails with probability at most

```math
(2\exp(-\delta D))^{\eta N/2},
```

and there are at most $`2^{3N}`$ triples. Fix a first pass with this property.

For fixed $`S`$ and blank set, remove the blanks. Repeatedly peel off a nonempty set of at most $`\delta N`$ vertices having fewer than its own size of external neighbors in the remaining graph. Use a fixed tie-breaking rule. The union peeled never reaches $`\delta N`$: at the first crossing it would have size at most $`2\delta N`$ and at most $`2\delta N`$ neighbors still in the graph, leaving another set of size at least $`\delta N`$ with no joining edge. Thus there is a core omitting at most $`(3\eta+\delta)N<.02N`$ vertices, within which every set of size at most $`\delta N`$ doubles on taking a closed neighborhood. All graph distances below are within this core.

Every graph ball of radius $`r`$ contains at least $`2^r`$ vertices since $`2^r\le 2(2+h)<\delta N`$ for large $`N`$. Choose by a fixed rule a maximal set of centers at pairwise distances greater than $`2r`$. Their radius $`r`$ balls are disjoint. There are at most $`N/2^r`$ centers, and each core vertex can be assigned a center at distance at most $`2r`$ by a rule independent of the labels. This assignment depends on $`S`$, on the blank set and on the first pass, not on the second pass.

If all rows of $`S`$ satisfy the distance condition, each graph edge in the core has label length at most $`R`$. Consequently each core label is within $`2rR`$ of its assigned center label. On the alphabet of center labels put the relation of distance at most $`(4r+1)R`$. It has the following two properties:
 
1. For each used center symbol, the core vertices whose assigned symbols are related to it have mass at most $`\eta`$, by the ball hypothesis and the additional $`2rR`$.
2. In each row of $`S`$, the assigned symbols of all core samples of the second pass are pairwise related.

Conditioned on the first pass, sum over $`S`$, blanks, center labels and relations, **not** over the remaining old labels. With a fixed alphabet of the maximum allowed size (rounded down), the number of choices for each $`h`$ is at most

```math
2^{2N}\,2^{hN/2^r}\,2^{N^{2/5}}
                          \le 2^{3N+o(N)} .                    \tag{2}
```

Retain only assignments satisfying property 1, already determined. For one row the probability of property 2 is at most $`(D+1)(.02)^{D-1}`$. Either there is no core sample, or we can designate one of the $`D`$ positions as a core sample. Given its value each other sample must be outside the core or in the indicated neighborhood, of total mass at most $`\delta+4\eta<.02`$. Independence across rows of this second pass pays for (2) since $`|S|\ge\eta N/2`$ and $`D`$ is a sufficiently large absolute constant. Sum over $`h`$. This rules out in particular $`.8\eta N`$ successful rows. No union over possible real distances is required. $`\square`$

## 3. Measuring the dispersion of one projection

An update of the encoder replaces each row by the XOR of its $`2D`$ samples from Lemma 3. Updates are independent; the labels will be functions of the old rows. Call a graph good if the two conclusions of Lemma 3 hold.

For $`h_b\le h\le H`$, put

```math
A_h=\lfloor\beta_1 h\rfloor,\qquad
 a(E,X)=\max\big\{a\in\{-1,0,\ldots,A_h\}:
       \mu_{E,X}(B)\le\eta\text{ for all } |B|\le 2^a\big\}.
                                                               \tag{3}
```

The value $`-1`$ is always allowed, meaning that only the empty set was tested. We will use a gain

```math
g=g(h)=\left\lfloor\frac{c_* h}{1+\log h}\right\rfloor
                                                               \tag{4}
```

with $`c_*>0`$ a small absolute constant. The base rank $`h_b`$ will be sufficiently large; in particular the floor in (4) leaves at least half the displayed real value at the ranks in use.

Here is the additive input, [E, Lemma 3], a popular-sums covering by pairs of cosets. Its structural theorem is [Gowers, Green, Manners and Tao, Conjecture 1.1 and Theorem 1.2](https://arxiv.org/pdf/2311.05762v2#page=2). If $`\rho`$ is a subprobability on a finite binary vector space and

```math
K\ge 10,\quad Z\ge1,\quad
 \|\rho\|_\infty\le K/Z,\qquad
 \mathcal R=\{s:(\rho*\rho)(s)\ge 1/(KZ)\},
```

then at most $`K^b`$ rectangles

```math
(u_i+W_i)\times(v_i+W_i),\qquad |W_i|\le ZK^3
                                                               \tag{5}
```

cover all but $`1/K`$ of the $`\rho\times\rho`$ mass of pairs with sum in $`\mathcal R`$, with $`b\ge1`$ an absolute constant. In particular the two cosets in each rectangle are of one subspace. Only this input from the additive argument is needed.

**Lemma 4 (one fixed test).** Fix the old encoder $`E`$, a rank $`10h_b<h\le H`$, and $`X`$ as in Theorem 2. Suppose (1) holds for the old encoder at rank $`d=\lfloor h/10\rfloor`$, for every test of that rank. Let $`E'`$ be obtained by one update, and write $`a=a(E,X)`$, $`a'=a(E',X)`$. Define the loss

```math
B=
 \begin{cases}
 0,& a'\ge\min(A_h,a+g),\\
 g+(a-a')_+,& a'<\min(A_h,a+g).
 \end{cases}                                                   \tag{6}
```

For each positive integer $`v`$, for all sufficiently large $`m`$ and all $`N=Cm`$, $`C\ge1`$,

```math
\Pr\{\text{good graph and }B=v\}\le 2^{-cNv}             \tag{7}
```

with an absolute $`c>0`$. This is an intersection, not a bound after conditioning on graph goodness.

*Proof.* Projection to any $`d`$ columns gives $`a\ge\lfloor\beta_0 d\rfloor`$, by the hypothesis. Set

```math
t=\min(A_h,a+g),\qquad K=2^g,\qquad Z=2^t .
```

We first prove that a failed gain on a good graph costs a factor $`2^{-cNg}`$. The scale in the atom cutoff is chosen **relative to the attempted gain**, even when the latter is clipped at $`A_h`$.

**Labels.** Write $`\mu=\mu_{E,X}`$. Delete values of mass $`>K/Z`$, leaving a subprobability $`\rho`$. Their number is at most $`2^{t-g}\le 2^a`$, so their old mass is at most $`\eta`$. Choose (5) for $`\rho`$, independently of the new graph. Use the metric on subspaces

```math
d_*(W,V)=\dim W+\dim V-2\dim(W\cap V)
```

(the triangle inequality follows from the dimension formula in an intermediate subspace). Put $`A_*=10b+40`$. Declare the deleted values blank, and also those lying in two listed cosets whose subspaces are at distance more than $`A_*g`$. Each such intersection has size at most $`2^{t+3g-A_*g/2}`$, and there are at most $`4K^{2b}`$ pairs of cosets. Thus the extra blank mass is at most

```math
4K^{2b}(K/Z)2^{t+3g-A_*g/2}\le 1/K .
```

Every remaining value in some listed coset gets as label its subspace, choosing one of the eligible cosets arbitrarily. Retain the values in no coset as *unassigned* for the moment. In particular they are not blank yet.

For $`r=\lceil\log(2+h)\rceil`$, $`R=2A_*g`$, choose $`c_*`$ in (4) sufficiently small and then $`h_b`$ sufficiently large that

```math
1+bg+(6r+1)R\le \beta_0d,\quad
     1+bg\le h/20,\quad A_h+3g\le h-d .                         \tag{8}
```

These choices are possible since $`r=O(1+\log h)`$, $`\beta_0\ge 1/2`$ and $`\beta_1\le .6`$. Thus the number of labels is at most $`2K^b\le\min(2^h,N^{1/5})`$, as $`h\le 2\log N`$.

Take a ball of radius $`(6r+1)R`$ about a used subspace $`W`$. Choose a rank $`d`$ linear projection killing $`W`$, possible by (8). A listed coset of a subspace $`V`$ in the ball has at most $`2^{(6r+1)R}`$ images since $`\dim V-\dim(V\cap W)\le d_*(V,W)`$. The image of the underlying old values with labels in the ball has size at most

```math
2K^b\,2^{(6r+1)R}\le 2^{\beta_0 d}.
```

The projected test still has rank $`d`$. By (1) at this lower rank, the mass of the ball is at most $`\eta`$.

**Prices of exceptions.** Fix $`A\subseteq\mathbb F_2^h`$ with $`|A|\le Z`$, and call a row a hit if its new value lies in $`A`$. At a hit, consider any two distinct sample positions with nonblank values, including unassigned ones. Call the hit exceptional if for some such pair either their sum lies outside $`\mathcal R`$, or it lies in $`\mathcal R`$ but the pair lies in none of (5). For fixed positions, the first alternative together with a hit has probability at most $`1/K`$: condition on all the other positions and sum $`\rho*\rho`$ on the appropriate translate of $`A`$ outside $`\mathcal R`$. The second has probability at most $`1/K`$ without the hit condition. Hence one row is an exceptional hit with probability at most $`2(2D)^2/K\le K^{-1/2}`$.

Suppose more than $`\eta N`$ hits occur, with fewer than $`\eta N/10`$ exceptional. At the remaining hits every pair of nonblank samples is covered. If the unassigned mass is at least $`\eta`$, the first graph property forces one remaining hit to have two unassigned samples, impossible. Otherwise declare the unassigned values blank as well, for total blank mass at most $`2\eta+1/K\le 3\eta`$. At the remaining hits every pair of labeled samples lies in a common rectangle. Each of their chosen subspaces is within $`A_*g`$ of that rectangle's subspace by the intersection deletion. Thus all labels in such a row are pairwise within $`R`$. On a good graph this contradicts Lemma 3. Notice the order: the probability of an exception was bounded **before** blanking any unassigned values.

For fixed $`X,A`$ the exceptional-hit indicators are independent across rows under the original update law. For every $`h\le H`$, the number of possible targets of size at most $`2^{A_h}`$ is at most $`2^{O(h2^{A_h})}`$, with

```math
h2^{A_h}\le 2(\log m)\,m^{(1-\epsilon)(1+\epsilon/5)}
                           =o_\epsilon(m).                    \tag{9}
```

If $`a'<t`$, some such target with $`|A|\le Z`$ violates the mass condition. On a good graph it requires at least $`\eta N/10`$ exceptional hits. Summing over targets and sets of rows costs at most $`2^{o_\epsilon(m)+N}`$, so

```math
\Pr\{\text{good graph and }a'<t\}
                 \le 2^{o_\epsilon(m)+N-\eta Ng/20}\le 2^{-c_1Ng}.
                                                               \tag{10}
```

Here as throughout we increase $`h_b`$ so that $`g`$ suffices to absorb the fixed overhead. No sum over $`X`$ occurs in (10).

**A large drop.** If $`a'=a-\Delta`$ with $`\Delta>g`$, there is a target of size at most $`2^{a-\Delta+1}`$ of new mass greater than $`\eta`$, also when $`a'=-1`$. Old values of mass $`>2^{-a}`$ have total mass at most $`\eta`$. On a good graph fewer than $`\eta N/2`$ rows sample exclusively these heavy values, by the first property applied to the complement. For a fixed target, the probability of a hit with at least one nonheavy sample is at most

```math
2D\,2^{1-\Delta}\le 2^{-\Delta/2}
```

by designating that position and conditioning on the others. Sum over targets and choices of at least $`\eta N/2`$ such rows as above. This gives $`2^{-c_2N\Delta}`$ for the event with this drop and a good graph. If $`v\le 2g`$ use (10); otherwise $`v=g+\Delta\le 2\Delta`$ and use the large-drop estimate. This proves (7). $`\square`$

## 4. Paying once for a whole trajectory

We prove Theorem 2. All choices through (10) precede the choice of $`C`$. Increase $`h_b`$ also so that

```math
A_h-\beta_0h\ge \epsilon h/40,\qquad
             2^{-(1-\beta_1)h}\le\eta/4
                     \qquad(h\ge h_b).                         \tag{11}
```

Give each rank a starting time by

```math
\begin{split}
   T(h)&=0\qquad (h_b\le h\le10h_b),\\
   T(h)&=T(\lfloor h/10\rfloor)+L_h,\qquad
         L_h=\lceil 2h/g(h)\rceil\qquad(h>10h_b).
 \end{split}                                                    \tag{12}
```

The maximum $`T_*`$ over the ranks through $`H`$, taken as zero for an empty set, is $`O(\log^2(2H))`$. In fact $`L_h=O(1+\log h)`$, and the arguments in the recursion decrease geometrically.

**Initialization.** Use the elementary linear-size code from [E, §4], of length at most $`128m`$ and relative distance at least $`1/8`$. A random check equal either to zero or to a uniform code coordinate with equal probabilities has sign expectation in $`[0,7/8]`$ on every nonzero input. XOR enough independent such checks to make this at most $`\zeta/2`$, where $`\zeta=\eta 2^{-10h_b-4}`$. Produce $`N`$ independent rows this way. Hoeffding's inequality and a union bound over nonzero inputs show that, for $`C`$ sufficiently large, there is such an initial $`E_0`$ with

```math
\left|N^{-1}\sum_i(-1)^{(E_0 x)_i}\right|\le\zeta
                              \qquad(x\ne0).                   \tag{13}
```

This costs $`O_{\epsilon,C}(m)`$ gates.

Take $`T_*`$ fresh independent updates to get the successive encoders $`E_j`$. Conditional on all previous rows with (13) still valid, the sign mean of the next row on nonzero input has magnitude at most $`\zeta^{2D}`$. By the same concentration estimate, except with probability $`T_*\exp(-c_{\epsilon}N)`$, (13) holds throughout. Also, except with probability at most $`T_*\exp(-cN)`$, all update graphs are good. When (13) holds we have the desired distance and $`a(E_j,X)=A_h`$ at $`h_b\le h\le10h_b`$: each projected atom is at most $`2^{-h}+\zeta`$ by Fourier inversion.

**A window of updates.** We want

```math
a(E_j,X)\ge\beta_0h
                  \quad\text{for all }T(h)\le j\le T_*         \tag{14}
```

simultaneously for all tests with $`h_b\le h\le H`$. On the event of (13) throughout and all graphs good, if (14) fails take the least failing rank $`h`$, some $`X`$ and a failing time $`j`$. Then $`h>10h_b`$, and in all $`L_h`$ updates ending at $`j`$ the hypothesis of Lemma 4 holds at their start times, by (12) and the smaller rank. For this test write $`a_i=a(E_i,X)`$ and let $`B_i`$ be the loss at the update from $`i`$ to $`i+1`$. By (6),

```math
a_{i+1}\ge\min(A_h,a_i+g)-B_i .
```

The clipped increase map is increasing and 1-Lipschitz. Iteration therefore gives

```math
a_j\ge\min(A_h,a_{j-L_h}+L_h g)-\sum_{i=j-L_h}^{j-1}B_i
             =A_h-\sum_{i=j-L_h}^{j-1} B_i .
```

Even starting at $`-1`$ the uncluttered increase reaches the ceiling. Failure of (14) thus requires a sum of losses at least $`\epsilon h/40`$.

For fixed $`h,X,j`$ and a specified list of values $`v_i`$ of the losses, the probability of that list **together with** goodness of the corresponding graphs and the lower-rank hypothesis at the start of each update is at most

```math
2^{-cN\sum_i v_i}.                  \tag{15}
```

Indeed apply conditional expectation one update at a time. The lower-rank hypothesis is measurable before that update, and (7) bounds the intersection with the new graph event on every history meeting the hypothesis. For zero loss take the bound one. We have not conditioned on the choice of a least failing rank or on any future success.

The number of loss lists is at most $`(2h+2)^{L_h}=2^{O(\log^2(2h))}`$. Including the choices of $`X`$ now, the probability of some failure in (14), apart from the graph and bias exceptions, is at most

```math
(1+T_*)\sum_{10h_b<h\le H}
        2^{mh+O(\log^2(2h))-cN\epsilon h/40}.
```

This tends to zero for all sufficiently large $`C=C(\epsilon)`$ or larger. Fix a successful set of wirings. At time $`T_*`$, (14) gives (1). Each update costs at most $`(2D-1)N`$ gates. Together with initialization this proves Theorem 2 for sufficiently large $`m`$. For the bounded remaining $`m`$ we can increase the lower bound on $`C`$ and use just (13) with bias chosen small enough for every required rank, at bounded cost per row. $`\square`$

## 5. Linear maps with exact output laws

We record how to turn (1) into exact independence, following [E, §5]. In any finite binary vector space, write $`\chi_v`$ for its sign characters, with indices in the dual. Given a preliminary law and a set $`\mathcal I`$ of indices containing zero, form

```math
G_{vw}=\mathbb E\chi_{v+w},\qquad
     \max_{w\in\mathcal I}\sum_{v\in\mathcal I,\ v\ne w}
                         |G_{vw}|\le 1/10.                     \tag{16}
```

If the inequality holds, $`a=G^{-1}e_0`$ has $`\|a-e_0\|_1\le1/9`$ by the Neumann series in column norm. Therefore $`\sum_v a_v\chi_v`$ is positive, integrates to one and makes all nonzero characters indexed by $`\mathcal I`$ have mean zero. This density introduces no new circuits.

For $`k\ge2`$ in the linear range, apply Theorem 2 at $`H=2k`$. For a uniform permutation matrix $`\Pi`$ take the preliminary random map $`E^{\mathsf T}\Pi E`$. Each such map costs $`O_{\epsilon,C}(m\log^2(2k))`$. For the transpose propagate weights backwards, with additions over former fan-out; the wire count including outputs is bounded by twice the gate count plus the number of outputs.

A rank $`h`$ matrix character with index $`XY^{\mathsf T}`$, for $`X,Y`$ of full column rank $`h`$, has mean

```math
\operatorname{per}\big((-1)^{u_i\cdot v_j}\big)_{ij}/N!,
             \qquad u_i=(EX)_{i,*},\quad v_j=(EY)_{j,*}.         \tag{17}
```

For $`h_b\le h\le2k`$, mark on either side those indices whose value occurs more than $`N2^{-\beta_0h}`$ times on that side. There are at most $`\eta N`$ marked on each side by (1). Reveal the matching edges touching any mark. The remaining matching is uniform of size $`M\ge(1-2\eta)N`$. The remaining sign matrix $`U`$ has norm at most

```math
(N2^{-\beta_0h})^{1/2}2^{h/2}
                  (N2^{-\beta_0h})^{1/2},
```

by row and column selection with repetition from the Walsh matrix. Its permanent is bounded by $`\|U\|_{\rm op}^M`$, as a matrix coefficient of $`U^{\otimes M}`$ against the normalized sum of all $`M!`$ permutations of the elementary tensor with indices $`1,\ldots,M`$. Since $`M!\ge(M/e)^M`$, the conditional mean in absolute value, hence also the absolute mean, is at most

```math
\left(\frac{e}{1-2\eta}2^{-(\beta_0-1/2)h}\right)^M
                  \le 2^{-c_\epsilon Nh}                       \tag{18}
```

after enlarging $`h_b`$ in the proof of Theorem 2. Here $`e`$ is the base of natural logarithms.

Every nonzero test matrix $`U_0`$ gives $`EU_0E^{\mathsf T}`$ of weight at least $`N^2/16`$, by applying the distance first to a nonzero column and then to the nonzero rows. Fix a list of $`O(mh_b)`$ position pairs hitting a one for all ranks $`1\le h<h_b`$, possible by sampling and the bound $`2^{2mh}`$ on the number of tests of rank $`h`$. Add to $`\Pi`$ a matrix with a fresh independent fair bit at each listed occurrence, summing repeats. This adds $`O(mh_b)`$ gates and kills the nonzero low-rank characters without increasing (18).

Use (16) on all matrices of rank at most $`k`$. In a fixed column the differences are distinct and have rank at most $`2k`$, so the off-diagonal sum is at most $`\sum_{h=1}^{2k}2^{2mh-c_\epsilon Nh}`$, sufficiently small for large $`C`$. Every nontrivial character test on at most $`k`$ independent inputs has a nonzero index of rank at most $`k`$, since the index is a sum of output masks times the transposed inputs. Fourier inversion gives joint uniformity. When $`k=1`$ the hitting-list construction alone suffices, using the initial code.

## 6. Distinct keys

Take $`k\ge2`$ in the second range of Theorem 1. Put $`n=C_1m`$ for a sufficiently large absolute integer $`C_1`$, so the first assertion gives linear laws of order $`2k`$ on $`n`$ bits. As in [E, §6] we build a deterministic feature $`v(x)`$ of length $`n`$ for which any $`j\le2k`$ distinct keys give a column matrix of rank at least $`.9j`$.

Start with $`v(x)=(1,x,0,\ldots,0)^{\mathsf T}`$, which works through three keys. Given the property through $`h`$, advance to $`h'=\min(2k,\max(h+1,\lfloor1.2h\rfloor))`$. Every subset of $`s\le h'`$ distinct keys has old rank at least $`.75s`$, by taking up to $`h`$ of them and using the integer rank bound for $`h=3,4`$. Take independent order $`2k`$ linear maps $`M_1,M_2`$, and use the entrywise product

```math
v'(x)=(M_1v(x))\odot(M_2v(x)).
```

On a fixed matrix $`V`$ of $`j\le h'`$ old feature columns, the resulting rows are independent because the maps have independent uniform values on a basis of their span. For a row $`Y`$ and a mask $`a`$ of weight $`s`$,

```math
\mathbb E(-1)^{Ya}
    =2^{-\operatorname{rank}(V\operatorname{diag}(a)V^{\mathsf T})}
    \le 2^{-s/2}.                                               \tag{19}
```

Indeed the row is a product of two independent uniform linear readings of the columns. Average over one reading first, then use the product rank bound $`2(.75s)-s`$ on the selected columns. For a relation space of dimension $`d`$, the probability that the row annihilates it is at most $`((1+2^{-1/2})/2)^d`$, by averaging (19) over the space and keeping just $`d`$ pivot positions in the weight. If the new rank is below $`.9j`$, all rows annihilate some space of dimension $`\lceil j/10\rceil`$. The union bound over at most $`2^{mj+j^2}`$ choices of keys and space at each $`j`$ works for $`C_1`$ large. Fix successful maps and repeat for $`O(\log(2k))`$ rounds.

Use now a linear-size elementary encoder $`E_*`$ from $`m`$ to $`n`$ bits of distance at least $`1/16`$, repeating full copies of the initial elementary code and padding by zeros. Take two fresh linear maps and output

```math
E_*^{\mathsf T}\big((M_1v(x))\odot(M_2v(x))\big).
```

For a character of the output table supported on $`j\le2k`$ keys, each nonzero mask is encoded by $`E_*`$ to weight at least $`n/16`$. Independence of rows and (19) give a mean in modulus at most $`2^{-nj/32}`$. There are at most $`2^{2mj}`$ such tests for each $`j`$. Apply (16) to table characters supported on at most $`k`$ keys, using that differences involve at most $`2k`$. Taking $`C_1`$ sufficiently large gives exact joint uniformity on distinct keys after the change of density. For $`k=1`$ a uniformly random constant works.

Each round uses $`O_\epsilon(m\log^2(2k))`$ gates, and the final product and transpose obey the same bound. The total is $`O_\epsilon(m\log^3(2k))`$, proving Theorem 1. $`\square`$

The three logarithmic factors occur for different reasons: the radius of the first-pass compression, the succession of projection ranks in (12), and the growth of feature rank in §6. This argument does not show that any of them is necessary.
