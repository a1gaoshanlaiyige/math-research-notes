# One running sum for all orders of independence

*内部研究稿。未经同行评议或形式化，不作优先性主张。*

给定互不相同的 $`k`$ 个输入，要求散列函数的输出精确独立、均匀。一次造好一张特征表后，评价它的一列时，电路并不需要知道其他输入。为什么能在整个定义域上同时保证独立？这里的关键是一串异或前缀和。面对小组输入，只看短区间提供的新随机性；面对大组输入，改看长区间。各尺度取用的是同一串中间结果，电路也只付一次钱。

当输入、输出都是 $`m`$ 位，本文给出布尔门数上界 $`O(m\log(2k)+mk/\log(2+m))`$，在 $`k`$ 大于约 $`\log m\log\log m`$ 后与计数下界接上，直到 $`k`$ 接近指数级时再用已有的大阶构造。这里计每个固定函数的门数，不计抽哪一张电路；小阶尚未消去对数，不含线性映射版。

## 1. Scope

Write $`\log=\log_2`$. Gates have fan-in two; constants, wiring and fan-out are free. A cost bound on a law of functions means a gate bound on **each function in its support**, not a single circuit with a seed input. We do not count the cost of selecting the circuit.

**Theorem 1.** For integers $`m\ge1,\ 1\le k\le m^{1/10}`$, there is a law on functions $`\mathbb F_2^m\to\mathbb F_2^m`$ of Boolean cost

```math
O\left(m\log(2k)+\frac{mk}{\log(2+m)}\right)                 \tag{1}
```

giving independent uniform outputs on every list of at most $`k`$ distinct keys.

**Corollary 2.** For fixed $`0<\epsilon<1`$, throughout

```math
\log(2+m)\log\log(4+m)\le k\le 2^{(1-\epsilon)m},
```

the least cost, even for one output bit, has order $`\Theta_\epsilon(mk/\log(2+m+k))`$. The upper bound allows any output length up to $`m`$.

Indeed (1) suffices up to $`m^{1/10}`$, since $`\log(2k)/k`$ is decreasing for $`k\ge2`$. For larger $`k`$ use [S, Theorem 1]; $`\log(2+k)\asymp\log(2+m+k)`$ there. The lower bound is the counting argument of [S, §3]: the sign characters on the first output bit indexed by key sets of size at most $`\lfloor k/2\rfloor`$ are orthonormal under the law. Hence the support has log size $`\Omega_\epsilon(mk)`$. A one-output circuit of size $`l`$ can be described in $`O((1+l)\log(2+m+l))`$ bits; one can assume $`l\le mk`$. This is an asymptotic statement.

The companions used as inputs are:

* [E, *Linear and nonlinear independence from a permuted code*](linear-and-nonlinear-independence-from-a-permuted-code.md), Lemma 3 and fixed orders in Theorem 1. Its additive covering input is [Gowers–Green–Manners–Tao, Theorem 1.2](https://arxiv.org/pdf/2311.05762v2#page=2).
* [C, *A cut of coordinates and a quadratic update*](a-cut-of-coordinates-and-a-quadratic-update.md), Lemmas 3 and 4.
* [S, *Short labels, temporary collisions, and locally independent hashing*](short-labels-temporary-collisions-and-locally-independent-hashing.md), only for the large orders in the corollary.

The ideas of smooth convolution moments, packets on affine subspaces in frequency space, fractional separation and blocking come from the companion *A shared sum and the cost of exact independence*. We give the arguments needed here. Instead of controlling all linear projections we only control sublists of the keys. We use the cut from [C] in frequency space, with a new **running** multiplier for the regular case. Both the multiplier and the independent slots will be sampled from the same old feature map. No result about a sampler, degree, or the corresponding linear-map problem is claimed. For different guarantees at fixed order see [Brehm, Ishai and Resch, Theorems 1.1 and 4.3](https://arxiv.org/pdf/2606.07009#page=3).

## 2. A moment, and the two kinds of directions

For a subprobability $`\mu`$ on $`\mathbb F_2^s`$, set

```math
\widehat\mu(b)=\sum_x(-1)^{b\cdot x}\mu(x),\qquad
 M_d(\mu)=\sum_b|\widehat\mu(b)|^{2d}=2^s\sum_x\mu^{*d}(x)^2
                                                        \tag{2}
```

for integer $`d\ge1`$, with additive convolution. This moment cannot increase on decreasing $`\mu`$ or increasing $`d`$. Also $`\|\mu^{*2d}\|_\infty\le2^{-s} M_d(\mu)`$. On every frequency subspace $`B`$, the partial sum defining $`M_d`$ is at least its analogue on any translate of $`B`$. Indeed summation on $`B`$ retains, with weight $`|B|`$, precisely the terms of $`\mu^{*2d}`$ in $`B^\perp`$; a translate adds signs. The partial sum on $`B`$ is the moment of the projection specified by a basis of $`B`$. In particular on a coordinate subspace both the monotonicity and the translation bound apply using just the corresponding marginal.

Use the constants

```math
\alpha=.2,\qquad \gamma=.01,\qquad
 \eta=10^{-5},\qquad \delta=10^{-7}.
```

Put $`\ell=\log m`$, taking $`m`$ sufficiently large. For a sufficiently large absolute constant $`A`$ and a fixed positive integer $`d_0`$ put

```math
d_s=\max\{d_0,\lceil As/\ell\rceil\},\qquad T_s=s/d_s.
```

A feature map $`v:\mathbb F_2^m\to\mathbb F_2^N`$ gives, on a list of $`s`$ distinct keys, an $`N\times s`$ matrix. Its row law gives mass $`1/N`$ to every row index including repetitions. Deletions leave the original denominator unchanged.

**Proposition 3.** For all sufficiently large fixed integers $`C_1`$, and $`1\le H\le 2m^{1/10}`$, one can construct $`v`$ of length $`N=3C_1m d_H`$ and cost $`O_{C_1}(m\log(2H)+md_H)`$ such that on every list of $`s_0\le s\le H`$ distinct keys one may delete at most $`\eta N`$ rows to obtain

```math
M_{d_s}(\mu)\le 2^{\alpha s}.         \tag{3}
```

Here $`s_0`$ is fixed before $`C_1`$. The deletions can depend on the list.

Call a frequency subspace $`B\subseteq\mathbb F_2^s`$ regular when

```math
r_B(J):=\dim(B|_J)\ge .01\gamma s\qquad (|J|\ge\gamma s).
```

We record two tools from [C]. First there is an absolute $`c_0>0`$ such that for independent $`X,Y`$ with each point probability at most $`2^{-.79s}`$, and regular $`B`$,

```math
\Pr(X\odot Y\in B^\perp)\le 2^{-c_0s}.      \tag{4}
```

Here $`\odot`$ denotes coordinatewise multiplication. To see this as a direct instance of [C, Lemma 3], apply it to the average of the two laws, with its $`\gamma=.01`$, and absorb a factor of two by reducing $`c_0`$. We only use large $`s`$.

Second, let $`J_B(\lambda)`$ be the largest minimizer of $`r_B(J)-\lambda|J|`$, for $`\lambda`$ uniform on $`[.05,.06]`$. For irregular $`B`$ it has size $`\ge .8\gamma s`$ and rank $`\le.06|J_B(\lambda)|`$. Moreover by [C, Lemma 4],

```math
\mathbb E_\lambda |J_B(\lambda)\triangle J_{B'}(\lambda)|
      \le C_0 \sqrt{\Delta(B,B')/s}\ s,\qquad
 \Delta(B,B')=\dim B+\dim B'-2\dim(B\cap B'),                     \tag{5}
```

in the range $`\Delta\le s`$; $`C_0`$ is absolute. The rank is submodular and these cuts are increasing in the price. We will use (5) to produce a *single* coordinate sublist, so that (3) is needed for that sublist just once.

## 3. Labelling the old rows

Here is an order for the constants, each absolute. Take $`0<a<c_0/100`$, with $`2a<1`$, so small that

```math
32 C_0\sqrt{2a}/\delta^2\le\delta.
```

Choose successively

```math
0<\xi<\min(10^{-6},a/1000),\qquad
 0<\kappa<\xi/(1000(b+1)),\qquad 0<\tau<\kappa/1000,
```

where $`b\ge1`$ is the exponent in [E, Lemma 3]. Take $`d_0\ge1000/\kappa`$, then $`A`$ sufficiently large depending on these constants (including $`\eta`$), then a large integer $`D`$ with $`D\tau\delta\ge10^6`$, then $`s_0\ge A d_0`$ sufficiently large, and finally $`C_1`$ sufficiently large. We may increase each constant at its choice step. In particular for $`s\ge s_0`$, writing $`d=d_s,\ T=T_s,\ z=\tau T`$, we have

```math
A/2\le T\le\ell/A,\qquad T\le s/d_0
```

for sufficiently large $`m`$.

Suppose a map of length $`N'=3C_1m d_Q`$ satisfies (3) through order $`Q\ge10s_0`$. We aim for an order $`Q'>Q`$ with $`Q'\le(1+\kappa/4)Q`$, and are testing a fixed list of

```math
10s_0<s\le Q'
```

distinct keys, including the orders to be rechecked. First delete rows for (3) for any one sublist of size $`r=\lfloor(1-\kappa)s\rfloor`$. This is an old order. For the remaining **full** row subprobability $`\mu`$, and any $`0\le\nu\le\mu`$,

```math
M_d(\nu)\le 2^{(\alpha+2\kappa)s}.          \tag{6}
```

Indeed split the frequencies into $`2^{s-r}`$ translates of the coordinate space on that sublist, and use (2), its translation bound and $`d\ge d_r`$.

We give a consequence of [E, Lemma 3] that will be used throughout. Let $`U,V`$ have the same subprobability law $`\rho`$ on frequencies, taken independently, with $`\|\rho\|_\infty\le2^{-(\alpha-\kappa)s}`$. Event probabilities with them are masses under $`\rho\times\rho`$. If

```math
|\Omega|\le2^{(\alpha+3\kappa)s},
          \qquad \Pr(U+V\in\Omega)>2^{-\kappa s},                  \tag{7}
```

then some translate of a subspace $`B`$ of dimension in
$`[(\alpha-\xi)s,(\alpha+\xi)s]`$ contains at least $`2^{(\alpha-\xi)s}`$ members of $`\Omega`$. To see this, set $`Z=2^{\alpha s},\ K=2^{6\kappa s}`$. Sums with mass below $`1/(KZ)`$ cost at most $`2^{-3\kappa s}`$ on $`\Omega`$. On the remaining sums, except for mass $`1/K`$, the lemma covers pairs by at most $`K^b`$ rectangles of two cosets of the same subspace per rectangle, of size at most $`ZK^3`$ per side. Thus some coset of sums has mass at least $`2^{-(6b+2)\kappa s}`$ on $`\Omega`$. Each point costs at most $`\|\rho\|_\infty`$, proving the assertion.

Call a real function

```math
p(x)=\sum_u c_u(-1)^{u\cdot x},
        \qquad \sum_u|c_u|\le1,\quad \max_u|c_u|\le2^{-(\alpha-\xi)s}
```

a packet of direction $`B`$ if the coefficients are supported on a translate of $`B`$ in this dimension range. If packets $`p,p'`$ have directions $`B,B'`$ with $`\Delta(B,B')\ge as`$, then

```math
\int p^2 {p'}^2\,d\mu\le 2^{-aT/5}.         \tag{8}
```

In fact each coefficient of $`pp'`$ has at most $`2^{\dim(B\cap B')}`$ representations, so its magnitude is at most $`2^{-(\alpha+a/2-3\xi)s}`$. This bound persists on squaring, since the coefficient absolute sum stays at most one. Apply Hölder with (6): a coefficient vector of absolute sum at most one and maximum $`u`$ contributes at most $`(u M_d(\mu))^{1/(2d)}`$.

Call the initially deleted rows red. As long as a packet $`p_i`$ has $`|p_i|\ge 2^{-z}`$ on a set of still unassigned nonred indices of mass at least $`2^{-z}`$, put all such indices in class $`i`$, recording its direction $`B_i`$. There are at most $`2^z`$ classes. Call the remainder white, class 0, unless its mass is below $`2^{-z/10}`$, in which case add it to the red set. Thus red has mass $`\le2\eta`$. For nonred classes let $`\nu_i`$ be their **normalized** row laws, and $`\nu_*`$ the normalized law of all nonred rows. Define

```math
\Sigma_i=\{u:|\widehat\nu_i(u)|>2^{-z/10}\}
```

for each nonred class including white when present. By (6) each such set has size $`\le 2^{(\alpha+3\kappa)s}`$, since normalization costs at most $`2^{2dz}`$ and the threshold $`2^{2dz/10}`$.

If a translate of $`B`$ in the dimension range above contains at least $`2^{(\alpha-\xi)s}`$ members of $`\Sigma_i`$, average their characters with signs chosen to obtain a packet with mean $`>2^{-z/10}`$ under $`\nu_i`$. For white this is impossible: the second moment of every packet under $`\nu_0`$ is at most $`2^{z/10}(2^{-z}+2^{-2z})`$ by termination. For a numbered class $`i\ge1`$ we must have $`\Delta(B,B_i)<as`$: otherwise its second moment there is at most $`2^{3z-aT/5}`$ by (8) and the defining test for $`i`$. Consequently for $`\theta=U+V`$ as in (7),

```math
\Pr(\theta\in\Sigma_0)\le2^{-\kappa s},\qquad
 \Pr(\theta\in\Sigma_i\cap\Sigma_j)\le2^{-\kappa s}
                  \quad\text{if }\Delta(B_i,B_j)\ge 2as.           \tag{9}
```

This uses (7) and the triangle inequality for $`\Delta`$, immediate by bounding the codimension of a triple intersection in the middle space.

## 4. A multiplier and a common cut

For a row $`y\in\mathbb F_2^s`$, let

```math
\Sigma_\times(y)=\{u:|\widehat\nu_*(u\odot y)|>2^{-z/10}\}.
```

We will not need to bound the size of this set. Call $`y`$ suitable if for every numbered class of regular direction,

```math
\frac{1}{|B_i|}\sum_{u\in B_i}|\widehat\nu_*(u\odot y)|^{2d}
                              \le 2^{-c_0s/2}.                     \tag{10}
```

If $`Y`$ is the sum of $`2d`$ independent rows of law $`\nu_*`$ plus any fixed vector, then

```math
\Pr(Y\text{ unsuitable})\le 2^{-c_0s/3}.
```

Indeed $`Y`$, and independently $`X`$ of law $`\nu_*^{*2d}`$, have point probabilities at most

```math
(1-2\eta)^{-2d}2^{-(1-\alpha-2\kappa)s}
                            \le 2^{-.79s}
```

by (2) and (6). The expected left side in (10) is exactly $`\Pr(X\odot Y\in B_i^\perp)`$. Apply (4), Markov and the bound $`2^z`$ on the number of classes.

For suitable $`y`$ and regular $`B_i`$ we have

```math
\Pr(\theta\in\Sigma_i\cap\Sigma_\times(y))\le2^{-\kappa s}.
                                                                    \tag{11}
```

Otherwise (7) supplies a translate of $`B`$ meeting both spectra simultaneously in at least $`2^{(\alpha-\xi)s}`$ frequencies. By the packet argument, $`\Delta(B_i,B)<as`$. That translate is covered by at most $`2^{as}`$ translates of $`B_i`$. For the row law of $`x\odot y,\ x\sim\nu_*`$, the translation bound from (2) and (10) apply. Thus the translate of $`B`$ contains at most

```math
2^{as+(\alpha+\xi)s-c_0 s/2+2dz/10}
                         < 2^{(\alpha-\xi)s}
```

frequencies in $`\Sigma_\times(y)`$, a contradiction.

For irregular directions we need the following different obstruction. There is **no single set** $`J\subseteq[s]`$ with

```math
|J|\ge .79\gamma s,\qquad
               r_{B_i}(J)\le .06|J|+20\delta s                     \tag{12}
```

on numbered classes covering at least half the old indices. Indeed $`I=[s]\setminus J`$ has size $`\ge\dim B_i-r_{B_i}(J)\ge .13s`$, and $`|I|\le Q`$. Invoke (3) once on the sublist $`I`$, losing at most another $`\eta`$ of all indices. Write $`\sigma`$ for the remaining submeasure of $`\mu`$. The coefficients of $`p_i^2`$ are supported on $`B_i`$, itself covered by at most $`2^{.06|J|+20\delta s}`$ translates of the coordinate frequency subspace on $`I`$. By (2), (3) and Hölder as in (8), for every class in (12),

```math
\int p_i^2\,d\sigma\le
          2^{[-(\alpha-\xi)s+.06|J|+20\delta s+\alpha|I|]/(2d)}
                      \le 2^{-.0004 T}.
```

Thus the original total fraction of indices in these classes is at most
$`\eta+2^{3z-.0004T}<1/2`$. In particular the extra exceptional set here is **not** chosen separately for different labels.

## 5. Wiring the update

Take $`N=3 C_1 m d_{Q'}`$ new rows. At each row take three lists of $`D`$ old row indices, all draws uniform, independent and with replacement across all slots and rows. Denote their values by $`x_{ir},u_{ir},v_{ir}`$ for $`1\le i\le N,\ 1\le r\le D`$. The new row is

```math
Y_i=\sum_{j\le i}\sum_{r=1}^D v_{jr},\qquad
          w_i=\sum_{r=1}^D x_{ir}+Y_i\odot\sum_{r=1}^D u_{ir}.       \tag{13}
```

These formulas are over the binary field, coordinatewise on a list of keys. For evaluating one key the running sum takes just one bit at each step; there are $`O(DN)`$ additional gates. Call the three lists singles, multipliers and increments, respectively.

With probability $`1-\exp(-\Omega(N))`$ the wiring has both of these properties:

1. For every set of at least $`\delta N'`$ old indices, all but $`\eta N/100`$ new rows have at least $`\delta D/2`$ singles in it.
2. For every set of at most $`2\eta N'`$ old indices, all but $`\eta N/100`$ new rows have at least $`D/2`$ multipliers outside it; the same assertion holds separately for increments.

Indeed, for fixed old set the failure of a given row in each test has probability $`\exp(-\Omega_\delta(D))`$ by binomial concentration. Sum over at most $`2^{N'+N}`$ choices of old set and failed rows using $`N'\le N`$ and $`D`$ sufficiently large. Call such a wiring good.

With the marking of §3 on our test list, call a new row aligned if after dropping at most $`\delta D/4`$ single slots all its remaining nonred singles have numbered irregular labels, pairwise at distance $`\Delta\le2as`$. An empty collection is allowed. We claim that on a good wiring fewer than $`\eta N/10`$ rows are aligned.

Suppose there is a collection $`F`$ of at least that many aligned rows. Choose once the dropped slots witnessing each alignment. The old mass of white and regular classes together must be $`<\delta`$, by property 1. For each price $`\lambda`$ in (5) consider the cuts $`J_{B_i}(\lambda)`$ of the irregular classes. Say a coordinate is split if both bits of cut membership occur on at least $`\delta N'`$ old irregular indices each. At every split coordinate, by property 1, at least half the rows in $`F`$ have, among the retained singles, at least $`\delta D/4`$ occurrences of each bit from irregular classes. Therefore summing disagreements between pairs of retained irregular singles in each row gives at least

```math
|F|\delta^2D^2/32
```

per split coordinate. By (5) the expected total over all coordinates is at most $`|F|D^2 C_0\sqrt{2a}\,s`$. Hence there is a price with at most $`\delta s`$ split coordinates. This argument uses many neighbors for each bit, so the required smallness of $`a`$ does not depend on $`D`$.

Choose the majority cut $`J`$ over the old irregular indices at this price. The sum of the symmetric differences from $`J`$, counted with index multiplicities, is at most $`2\delta sN'`$: use the bound on the split coordinates and the minority size on every other coordinate. Since the irregular mass is $`\ge1-2\eta-\delta`$, at least half of all old indices are irregular with difference at most $`20\delta s`$. By the size and rank bounds on the minimizing cuts, $`J`$ satisfies (12) on their classes: for rank one can use

```math
r_{B_i}(J)\le .06|J_{B_i}|+|J\setminus J_{B_i}|
              \le .06|J|+|J\triangle J_{B_i}|.
```

This is the required contradiction.

## 6. Testing the new rows

### Fractional deletion

If the desired (3) fails, then for the empirical row law of $`w_i`$ no fractional deletion of at most $`\eta/2`$ of its mass can give
$`M_d\le 2^{(\alpha-\kappa/4)s}`$. Otherwise delete all rows retained with fraction less than $`1/2`$, and restore the others in full. By (2) this increases the fractional moment by at most $`2^{2d}`$, absorbed since $`T\ge8/\kappa`$.

The convex compact set of Fourier transforms of all allowed fractional remainders therefore misses the closed $`\ell^{2d}`$ ball of radius $`2^{(\alpha-\kappa/4)T/2}`$. By separation there is a vector of dual norm at most one pairing with every such transform above this radius. Divide the vector by $`2^{T/2}`$ to give absolute sum at most one, and discard entries of magnitude greater than $`2^{-(\alpha-\kappa)s}`$. There are at most $`2^{(\alpha-\kappa)s}`$ discarded entries, of total magnitude at most $`2^{-(1-\alpha+\kappa)T/2}`$ by Hölder. The retained coefficients give a test

```math
g(w)=\sum_b c_b(-1)^{b\cdot w},\qquad
          \sum_b |c_b|\le1,\qquad \max_b|c_b|\le 2^{-(\alpha-\kappa)s}.
                                                                    \tag{14}
```

Its integral under every allowed remainder exceeds $`2^{-.45T}`$, since the divided lower bound was $`2^{-(1-\alpha+\kappa/4)T/2}`$. Thus at least $`\eta N/2`$ rows have $`g(w_i)>2^{-.45T}`$, or we could simply delete those rows.

We can take the test from a predetermined net of log size $`O(2^{2T}(s+1)^3)=o(m)`$ at the relaxed threshold $`2^{-.5T}`$. Indeed average $`\lceil 2^{2T}(s+1)^2\rceil`$ independent signed characters sampled with probabilities $`|c_b|`$ and with remaining probability assigned to zero. Bounded independent concentration and a union bound on all $`2^s`$ points give an approximant within $`2^{-.6T}`$ everywhere. For each such possible average take a single valid (14) admitting that approximation, if any. The double error is admissible. Here $`s\le2m^{1/10}`$ and $`T\le\ell/A`$.

### Conditional row estimate

Fix the list and a net test. Reveal the classes of the singles, including red, and just the red status of multipliers and increments. All slots remain independently sampled according to their revealed categories, **not conditioned on goodness of the wiring**. In bounding failure together with goodness, we can insist that these flags satisfy the necessary numerical consequences just proved: fewer than $`\eta N/10`$ aligned rows, and each of the multiplier and increment exceptions in property 2 for the red set occurs in at most $`\eta N/100`$ rows.

Consider an unaligned row with at least $`D/2`$ nonred multipliers. Conditional also on the increments, if $`y=Y_i`$ is suitable, then

```math
\mathbb E\, g(w_i)^2\le2^{-20T}.        \tag{15}
```

To prove it expand the square and use absolute values. Frequencies are $`\theta=U+V`$ as in (7), with $`\rho(b)=|c_b|`$. A nonred single in class $`j`$ contributes $`|\widehat\nu_j(\theta)|`$, and a nonred multiplier contributes $`|\widehat\nu_*(\theta\odot y)|`$. Say they pass when $`\theta`$ belongs to $`\Sigma_j`$ or $`\Sigma_\times(y)`$, respectively. Red slots always pass and cost at most one. More than $`\delta D/4`$ failures contribute at most $`2^{-z\delta D/40}`$. Otherwise at least one nonred multiplier passes, and among the passing nonred singles there is a white slot, a pair of labels at distance $`\ge2as`$, or a regular label. Indeed if none occurred then dropping the failing singles would certify alignment. By (9) and (11) this exceptional frequency mass is at most $`(D+1)^2 2^{-\kappa s}`$. This proves (15) by $`D\tau\delta\ge10^6,\ s\ge d_0 T,\ \kappa d_0\ge1000`$ and the choice of $`s_0`$ after $`D`$.

### Reusing increments at the right scale

Partition the new rows into consecutive intervals of $`d`$ rows, allowing a shorter final interval. Ignore the first interval and any interval whose immediately preceding interval contains more than $`d/2`$ bad increment rows (fewer than $`D/2`$ nonred increments). This costs at most $`d+\eta N/50`$ rows. Also ignore aligned rows and bad multiplier rows. Of the $`\eta N/2`$ rows above the relaxed threshold, if present, at least $`\eta N/8`$ then remain in intervals of one parity. The exceptional counts and this test of eligibility depend only on the flags, not on the values of the remaining draws.

Fix a potential set of that many or more eligible rows in intervals of one parity. Suppose $`t>0`$ of the chosen rows lie in a given interval. Conditional on all draws before the preceding interval, we may fix all the increments in the target interval and all but $`2d`$ nonred increments in the preceding interval. There are at least $`dD/4`$ such nonred slots available. The remaining $`2d`$ slots are independent with law $`\nu_*`$. Each target $`Y_i`$ is their sum plus a fixed vector. By §4 the probability of even one unsuitable $`Y_i`$ among the targets is at most

```math
d\,2^{-c_0s/3}\le2^{-c_0s/4}.
```

We do not multiply these probabilities. Given all the increments and suitability, the tests of the $`t`$ rows are independent, each with probability $`\le2^{-19T}`$ by (15) and Markov. Hence the joint cost on this interval is at most

```math
2^{-c_0s/4}+2^{-19Tt}\le 2^{-c_2Tt},\qquad
                        c_2=\min(c_0/8,1),                        \tag{16}
```

since $`Tt\le s`$. The estimate is uniform in the earlier history, and the successive pairs of intervals are disjoint. Iterated conditioning therefore gives the product bound.

For these flags, summing over both parities and all subsets costs at most $`2^{N+1}`$. Average over the flags, retaining only the necessary numerical conditions. This bounds the joint event of goodness and a failed test; there is no cost for the number of possible flags. Summing also over the net and lists at the present $`s`$ gives at most

```math
2^{N+1+o(m)+ms-c_2\eta NT/8}.
```

Since $`T\ge A/2`$ and $`NT\ge3C_1ms`$, this is summable over the orders with total $`o(1)`$ for the chosen large $`A,C_1`$. This is where the same circuit gains from intervals of different lengths for different tests.

## 7. Building the map

Set $`H_0=10s_0`$ and $`\zeta=2^{-H_0-5}`$. Maintain for every $`1\le s\le H_0`$ and every list of $`s`$ distinct keys

```math
|\widehat\mu_{\rm full}(b)|\le\zeta\qquad (b\ne0),       \tag{17}
```

using the row law without deletion. This implies (3) for $`s_0\le s\le H_0`$ by (2). Initialize at $`Q=\min(H,H_0)`$ by stacking $`3C_1 d_Q`$ independent maps from [E, Theorem 1, second part] of fixed order $`H_0`$. Take $`m`$ sufficiently large. For any such test the initial row signs are independent and unbiased. Bounded independent concentration and a union over at most $`\sum_{s\le H_0}2^{(m+1)s}`$ choices show that (17) holds for a choice of these maps once $`C_1`$ is large enough. In (13), conditional on the entire multiplier and increment lists, the signs for any such test are independent across new rows with means bounded in absolute value by $`\zeta^D`$, using the singles. Thus (17) persists except with probability $`o(1)`$.

Whenever $`Q<H`$ take

```math
Q'=\min(H,\lfloor (1+\kappa/4)Q\rfloor).
```

The cost of failing goodness is $`o(1)`$; by §6 the cost of good wiring but failure of any of the higher tests is $`o(1)`$. Together with (17) this permits a fixed choice of the wiring at each step. All nonfinal steps increase the order by a factor $`\ge1+\kappa/8`$. Denote the sequence of orders including the first and last by $`\mathcal Q`$. The sum of lengths, hence also the total cost including initialization, is

```math
O_{C_1}\left(m\sum_{Q\in\mathcal Q}d_Q\right)
                      =O_{C_1}\left(m\log(2H)+md_H\right).          \tag{18}
```

This proves Proposition 3. We have access to **all** the intermediate maps $`v_Q`$ at this cost, which will matter when a small test is applied to a high-order law.

## 8. Uniform values, exactly

Take $`H=2k`$. Let $`M=C_1m`$. Choose a linear encoder $`E_*:\mathbb F_2^m\to\mathbb F_2^M`$ of relative distance at least $`.49`$ and XOR cost $`O_{C_1}(m)`$. Indeed stack $`C_1`$ independent linear maps from [E, Theorem 1, first part] at order one and apply a binomial bound at each nonzero input. The transpose has the same order of cost by adding weights backwards along the edges of the XOR circuit.

For each $`Q\in\mathcal Q`$ with $`s_0\le Q`$, independently permute the $`N=3M d_Q`$ positions of $`v_Q`$ on two sides. On each side add positions in consecutive packets of $`3d_Q`$ to get $`M`$ output bits. Denote this summing operator by $`P_Q`$ and the uniform independent permutations by $`\Pi_Q,\Pi'_Q`$. Take the XOR, over these levels, of the functions

```math
E_*^{\mathsf T}\big((P_Q\Pi_Qv_Q)\odot(P_Q\Pi'_Q v_Q)\big).     \tag{19}
```

All feature maps are fixed before drawing permutations. The extra cost in (19) is bounded by (18).

Consider any nonzero sign character of the truth table supported on $`s_0\le s\le2k`$ keys, with a nonzero $`m`$-bit mask at each key. Use the **first** level $`Q\ge s`$. Then $`d_Q\le 2d_s`$, including the case of the initial level where $`d_Q=d_0`$ for sufficiently large $`m`$. Only this level is needed for the estimate; the character expectations at other levels have magnitude at most one and multiply independently. Apply $`E_*`$ to the $`s`$ masks, giving rows $`b_j\in\mathbb F_2^s`$, $`1\le j\le M`$. At least $`.06M`$ have weight $`\ge .45s`$ since their average weight is at least $`.49s`$.

On each side mark the at most $`\eta N`$ deleted indices given by (3). Reveal the destinations of those indices. The unmarked indices on each side are now uniformly bijected to the free positions, independently on the two sides. A packet with fewer than $`2d_s`$ free positions has more than $`d_Q`$ marked ones. Thus at least $`(.06-6\eta)M`$ packets have the stated large mask weight and at least $`2d_s`$ free positions on **each** side.

Use as reference on each side the law of filling the free positions by independent uniform draws from the unmarked indices with replacement. For $`m'`$ free positions the density of the bijection law is $`(m'^{m'}/m'!)`$ times the indicator of distinct draws and has $`L^2`$ norm $`\le e^{m'/2}`$, with the natural base. The conditional character expectation is a pairing between these two densities with a tensor product of sign kernels, one per packet. For packet $`j`$, writing $`u,w`$ for the $`s`$-bit sums on its two sides, the kernel is

```math
(-1)^{b_j\cdot(u\odot w)} .
```

Each integral operator has norm at most one. On the specified packets the two reference laws of $`u,w`$ have atom bound

```math
(1-\eta)^{-2d_s}2^{-(1-\alpha)s}\le 2^{-.79s}.
```

This follows by using (2), (3) on just $`2d_s`$ free draws, then convolving with the other independent draws and shifting by the fixed marked terms. Conditional averaging over each sum fiber is contractive. In counting norm the remaining sign matrix has norm $`2^{s-\mathrm{wt}(b_j)/2}`$ by the Walsh tensor product; the two diagonal square roots of point probabilities then give norm at most

```math
2^{(1-.79-.45/2)s}=2^{-.015s}.
```

Hence the paired expectation is bounded in absolute value by

```math
e^N\,2^{-.015s(.06-6\eta)M}\le2^{-c_3 M s},           \tag{20}
```

say with $`c_3=.0004`$, by $`N\le6Md_s`$ and $`T_s\ge A/2`$. This is uniform in the revelations. Using the very last level alone would not justify absorbing $`e^N`$ for all smaller $`s`$.

XOR in a further independent map with exact independence through order $`s_0`$ from [E] to kill all smaller nonzero tests, at cost $`O(m)`$. Denote this preliminary law by $`\mathcal D`$. Let $`\mathcal I`$ consist of all truth table masks supported on at most $`k`$ keys, including zero. Form

```math
G_{ab}=\mathbb E_{\mathcal D}\chi_{a+b},
                             \qquad a,b\in\mathcal I ,
```

with $`\chi`$ denoting the sign characters. The matrix has diagonal one and the absolute off-diagonal sum in any column is bounded by $`\sum_{s=s_0}^{2k}2^{2ms-c_3Ms}\le1/10`$ by (20) for large $`C_1`$. Thus $`z'=G^{-1}e_0`$ exists with $`\|z'-e_0\|_1\le1/9`$ by the Neumann series in column norm. Changing density relative to $`\mathcal D`$ by $`\sum_{a\in\mathcal I}z'_a\chi_a`$ is a strictly positive reweighting. The defining equation gives normalization and zero mean of every nontrivial test in $`\mathcal I`$. Fourier inversion gives the exact uniform laws. No new circuits enter the support.

By (18) this is (1). For bounded remaining $`m`$ a uniform truth table, realized at bounded cost, suffices. $`\square`$
