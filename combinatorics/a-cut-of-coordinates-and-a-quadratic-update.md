# A cut of coordinates and a quadratic update

*内部研究稿。未经同行评议，未经形式化验证；不作优先权主张。*

从一个 $`m`$ 位输入，计算 $`m`$ 位输出。对至多 $`k`$ 个不同输入，我们要求所有输出精确独立且均匀。这里问的是：能否只用便宜的函数，就让这样的联合分布成立？成本逐个函数数门，不把择取函数的过程做进电路。

当 $`k`$ 不超过约 $`\tfrac23\log_2 m`$ 时，本文给出 $`O(m\log(2k))`$ 的布尔门上界（离端点的相对距离固定）。一步同时做异或和按位乘。若异或受困于某些仿射子空间，乘积往往可以脱困；剩下的子空间分别提供一个坐标集，把许多不同的局部证据变成同一个证据。这次只用常数度数的图，不用多层放大控制子空间之间的距离。没有给出高效采样器，也没有把非线性的上界声称为线性变换的上界。

## 1. The assertion

All logarithms are binary. Costs count fan-in-two Boolean gates; wiring, constants and fan-out are free. A distribution has cost at most $`s`$ if **each function in its support** has a circuit with at most $`s`$ gates. This need not be a single circuit with a seed input.

**Theorem 1.** For $`0<\epsilon<1`$, positive integer $`m`$, and integer

```math
1\le k\le \max(1,\tfrac23(1-\epsilon)\log m)
```

there exists a distribution on functions $`\mathbb F_2^m\to\mathbb F_2^m`$, of cost $`O_\epsilon(m\log(2k))`$, giving jointly uniform values at every set of at most $`k`$ distinct keys. In particular all these distributions are exact. The same result holds for shorter outputs by projection.

For a different requirement concerning fixed order, with other guarantees including degree, see [Brehm, Ishai and Resch, Theorem 1.1 and §4](https://arxiv.org/pdf/2606.07009#page=3). We use [E, *Linear and nonlinear independence from a permuted code*](linear-and-nonlinear-independence-from-a-permuted-code.md), only for Lemma 3, the fixed-order case of its Theorem 1, and ideas of the final permutation and correction. The popular-sums lemma there uses [Gowers, Green, Manners and Tao, Conjecture 1.1 and Theorem 1.2](https://arxiv.org/pdf/2311.05762v2#page=2). No degree or short-seed assertion is made here.

In place of first constructing a linear map law and using it repeatedly to raise the rank of nonlinear features, we study the actual row values at distinct keys throughout. A cut of the **keys** will detect the only obstructions left after a quadratic test. Passing from separate cuts to a shared cut uses the rank function of a binary matrix. It is important to randomize the price per coordinate at which we take the cut: cuts minimizing at one given price can be unstable.

Write

```math
\gamma=\epsilon/50,\qquad \beta=3/4+\gamma,\qquad
 \eta=\gamma/1000,\qquad [s]=\{1,\ldots,s\}.
```

For a map $`v:\mathbb F_2^m\to\mathbb F_2^N`$ and a list $`S`$ of $`s`$ distinct keys let $`\mu_S`$ be the distribution of a uniform row of the $`N\times s`$ matrix of values (the keys index its columns). All masses of old or new rows below are fractions of the $`N`$ indices, including repetitions of their values. Our main construction is as follows.

**Proposition 2.** For every sufficiently large integer $`C=C(\epsilon)`$ or larger, put $`N=Cm`$. There is an $`s_0=s_0(\epsilon)`$, independent of $`C`$, such that for $`1\le H\le\tfrac43(1-\epsilon)\log m`$ there is a map $`v`$ of cost $`O_{\epsilon,C}(m\log(2H))`$ with

```math
\mu_S(A)\le\eta
       \qquad(s_0\le s\le H,\ S\text{ as above},\
                      A\subseteq\mathbb F_2^s,\ |A|\le2^{\beta s}).       \tag{1}
```

In particular we may remove at most $`\eta N`$ rows, depending on the list, leaving no row value of multiplicity more than $`N2^{-\beta s}`$.

We prove the proposition first for sufficiently large $`m`$; the fixed-order law in [E] covers bounded $`m`$ by the same initialization given in §5, increasing $`C`$ if necessary.

## 2. A product test and its alternative

For a subspace $`W\subseteq\mathbb F_2^s`$, put $`B=W^\perp`$, and write

```math
r_B(J)=\dim(B|_J)\qquad (J\subseteq[s])
```

for the rank of its projection. Call $`W`$ **regular** if

```math
r_B(J)\ge .01\gamma s\qquad\text{whenever } |J|\ge\gamma s .
                                                                        \tag{2}
```

Entries of $`x\odot y`$ are the products of corresponding entries. Denote Hamming weight by $`{\rm wt}`$.

**Lemma 3.** Let $`\rho`$ be a subprobability on $`\mathbb F_2^s`$ with $`\|\rho\|_\infty\le 2^{-(\beta-\theta)s}`$, where $`0<\theta\le\gamma/4`$. If $`W`$ is regular, then for all $`z`$

```math
(\rho\times\rho)\{(x,y):x\odot y\in z+W\}\le 2^{-c_0s},          \tag{3}
```

where $`c_0>0`$ depends only on $`\epsilon`$, and $`s`$ is sufficiently large depending only on $`\epsilon`$.

*Proof.* While at least $`\gamma s`$ coordinates remain, take $`\lfloor .01\gamma s\rfloor`$ of the remaining coordinates on which a uniform $`b\in B`$ has independent fair bits. This is possible by (2), and the sets can be chosen in advance. Remove each set after use. The number of sets is $`O_\gamma(1)`$, and they cover more than $`(1-\gamma)s`$ coordinates. By a binomial tail bound on each set, except with probability $`2^{-\Omega_\epsilon(s)}`$ the fraction of ones in every set is at least $`1/2-\gamma/4`$. In particular $`{\rm wt}(b)\ge(1/2-\gamma)s`$.

For any $`b`$, the matrix with entries $`(-1)^{b\cdot(x\odot y)}`$ is the tensor of a Walsh matrix on the support and an all-ones matrix on the other bits, up to reordering. Its operator norm is $`2^{s-{\rm wt}(b)/2}`$. Thus the absolute value of the sum of these entries weighted by $`\rho(x)\rho(y)`$ is at most

```math
\min(1,2^{s-{\rm wt}(b)/2}\|\rho\|_2^2)
            \le\min(1,2^{(1-\beta+\theta)s-{\rm wt}(b)/2}).
```

For the stated large weights the exponent is at most $`-\gamma s/4`$. Average over $`B`$ with the signs $`(-1)^{b\cdot z}`$ and use character orthogonality. $`\square`$

For an irregular $`W`$, we record a cut $`J_B(\lambda)`$ for each

```math
\lambda\in I=[.05,.06].
```

It is the largest minimizer, by inclusion, of $`r_B(J)-\lambda|J|`$. The rank function is submodular: span the columns in a generator matrix of $`B`$ and use the dimension formula. Hence minimizers are closed under union and intersection. The cut is well-defined, is measurable as a function of $`\lambda`$ (even piecewise constant), and satisfies

```math
|J_B(\lambda)|\ge .8\gamma s,\qquad
          r_B(J_B(\lambda))\le\lambda |J_B(\lambda)|.              \tag{4}
```

Indeed compare with a violating set in (2) and with the empty set.

**Lemma 4.** For any subspaces $`W,W'`$ at distance

```math
d(W,W')=\dim W+\dim W'-2\dim(W\cap W')\le \alpha s
                    \quad(0<\alpha\le 1)
```

we have, defining the same minimizing cuts also for regular spaces,

```math
\mathbb E_{\lambda\ {\rm uniform\ on}\ I}
                   |J_B(\lambda)\triangle J_{B'}(\lambda)|
                                   \le C_0\sqrt\alpha\,s             \tag{5}
```

with $`C_0`$ absolute and $`B'=(W')^\perp`$.

*Proof.* This distance is preserved by taking orthogonal complements, is a metric by the dimension formula, and bounds the difference of the two ranks on every subset. The minimizing cuts can be defined for all real prices. For arbitrary $`\tau>0`$, put $`A=J_B(\lambda+\tau)`$, $`D=J_{B'}(\lambda)`$. Compare $`A`$ with $`A\cup D`$, and $`D`$ with $`A\cap D`$. We obtain

```math
(\lambda+\tau)|D\setminus A|
 \le r_B(A\cup D)-r_B(A)
 \le r_B(D)-r_B(A\cap D)
 \le \lambda|D\setminus A|+2\alpha s .
```

In particular, taking identical spaces shows that the cuts are increasing in price. By integration the mean of $`|J_B(\lambda+\tau)\setminus J_B(\lambda)|`$ is at most $`\tau s/|I|`$, by cancellation of the integrals on the overlap (or the trivial bound when $`\tau\ge |I|`$). Apply the display in both directions and take $`\tau=\sqrt\alpha`$. $`\square`$

## 3. The update graph

Fix

```math
\delta=10^{-5}\gamma .
```

Independently for each of the $`N`$ new rows take $`D`$ single indices and $`D`$ pairs of indices, all $`3D`$ indices sampled independently and uniformly from the old rows, with replacement. The update at that row is the XOR of the $`D`$ single values and the $`D`$ products of paired values. More precisely, on any list of keys the new row is

```math
\sum_{i=1}^D x_i+\sum_{i=1}^D u_i\odot v_i ,         \tag{6}
```

where $`x_i,u_i,v_i`$ are the old rows of values at their respective indices. This costs $`O_D(N)`$ gates across all rows. A pair and a single always refer to different sample positions, but their indices need not be distinct.

Choose an even $`D`$, sufficiently large depending only on $`\epsilon`$. A graph is good if:

* For every two old sets of mass at least $`\delta`$ each, fewer than $`\eta N/10`$ rows fail to sample the first set with a single in the first half and the second set with a single in the second half.
* For any old set of mass at least $`1-\eta`$, fewer than $`\eta N/10`$ rows have no pair with both indices in this set.

These properties hold with probability $`1-\exp(-\Omega_\epsilon(N))`$. For fixed sets the row failure probabilities are at most $`2(1-\delta)^{D/2}`$ and $`(2\eta)^D`$. Take a product over at least $`\eta N/10`$ specified rows and then sum over the at most $`2^{3N}`$ choices of sets and rows in each assertion.

The following deterministic consequence avoids counting assignments of subspaces to vertices.

**Lemma 5.** Fix $`D`$ as above. There is an $`\alpha=\alpha(\epsilon)>0`$ such that the following holds on any good graph. Label at least $`(1-4\eta)N`$ old vertices by irregular subspaces of $`\mathbb F_2^s`$, leaving the rest blank. Suppose on at least $`\eta N/2`$ new rows, the labels of the nonblank single samples in that row are at pairwise distance at most $`\alpha s`$. Then there is one set $`J\subseteq[s]`$, of size at least $`.79\gamma s`$, such that labels $`W`$ on at least $`N/2`$ old vertices satisfy

```math
r_{W^\perp}(J)\le .06|J|+20\delta s.             \tag{7}
```

*Proof.* For each price $`\lambda`$ replace labels by the incidence vectors of their cuts. Call a coordinate split if both values occur on at least $`\delta N`$ labeled old vertices each. Let $`F`$ be the set of rows in the hypothesis. Each split coordinate accounts for at least $`|F|/2`$ disagreements over the pairs of labeled single samples on those rows, by the first graph property. But by (5) the total number of disagreements, averaged over $`\lambda`$, is at most $`|F| D^2 C_0\sqrt\alpha\,s`$. Choose $`\alpha`$ so small that $`2D^2 C_0\sqrt\alpha\le\delta`$. Fix a price with at most $`\delta s`$ split coordinates.

Take the majority cut $`J`$ of the labeled old vertices, coordinate by coordinate. Its sum of symmetric differences from their cuts is at most $`2\delta Ns`$: at most $`\delta N`$ disagreements per nonsplit coordinate and at most $`N`$ per split coordinate. At least $`N/2`$ labeled vertices therefore have difference at most $`20\delta s`$. This gives the size assertion by (4). On those vertices,

```math
r_{W^\perp}(J)
      \le \lambda|J_{W^\perp}(\lambda)|+|J\setminus J_{W^\perp}(\lambda)|
      \le .06|J|+20\delta s ,
```

as claimed. $`\square`$

## 4. Escaping small sets in one step

Use the following input [E, Lemma 3]. For a subprobability $`\rho`$ on $`\mathbb F_2^s`$ with $`\|\rho\|_\infty\le K/Z`$, $`K\ge10,\ Z\ge1`$, form

```math
\mathcal R=\{z:(\rho*\rho)(z)\ge 1/(KZ)\}.
```

There is an absolute $`b\ge1`$ such that at most $`K^b`$ rectangles

```math
(c_i+W_i)\times(c'_i+W_i),\qquad |W_i|\le ZK^3,          \tag{8}
```

cover all but $`1/K`$ of the $`\rho\times\rho`$ mass of pairs whose sum belongs to $`\mathcal R`$.

Fix $`A_*=10b+40`$. Choose $`\theta>0`$ sufficiently small that

```math
\theta\le\gamma/4,\qquad 2A_*\theta\le\alpha,\qquad
             (b+3)\theta\le\min(.001\gamma,c_0/2).                    \tag{9}
```

All these choices precede that of $`s_0`$, which will be taken sufficiently large depending only on $`\epsilon`$.

**Lemma 6.** Suppose the old map satisfies (1) for all lists with $`s_0\le s\le h`$, where $`h\ge10s_0`$. For any fixed list of $`10s_0<s\le(1+\theta)h`$ distinct keys and any fixed $`A\subseteq\mathbb F_2^s`$ of size at most $`2^{\beta s}`$, the probability that the graph is good and more than $`\eta N`$ of the rows in (6) fall in $`A`$ is at most $`2^{-cNs}`$, for $`c=c(\epsilon)>0`$.

*Proof.* Put $`Z=2^{\beta s},\ K=2^{\theta s}`$ and write $`\mu=\mu_S`$. Delete values of mass more than $`K/Z`$, calling their indices heavy, and write $`\rho`$ for the remaining subprobability. There are at most $`Z/K`$ deleted values. Their projections onto any $`\min(s,h)`$ keys give at most

```math
Z/K\le 2^{\beta\min(s,h)}
```

values, so the deleted mass is at most $`\eta`$. Here $`\beta s-\theta s\le\beta s/(1+\theta)`$. Fix (8) for $`\rho`$ without using the new graph.

**Expensive hits.** Call a row a hit if its value (6) is in $`A`$. Count the following as exceptions, only at hits:

1. For some two single positions $`x,y`$, both nonheavy, the sum $`x+y`$ is outside $`\mathcal R`$, or it is inside and the ordered pair is uncovered by (8).
2. For some two single positions $`x,y`$, both nonheavy, their pair is in a rectangle with regular $`W_i`$, and there is a paired term $`u\odot v`$ with both its indices nonheavy.

For specified single positions the first alternative costs at most $`2/K`$: fix the other samples and sum $`\rho*\rho`$ on the translate of $`A`$ outside $`\mathcal R`$, and use (8) without the hit restriction on the uncovered part. For a specified rectangle and specified positions in the second alternative, condition on all other samples. Write $`z`$ for their contribution to the sum. The constrained sum $`x+y`$ is in $`c_i+c'_i+W_i`$ and its mass at each point is at most $`K/Z`$ by the atom bound. The hit probability with these restrictions is thus at most

```math
\frac KZ\sum_{a\in A}
     (\rho\times\rho)\{(u,v):u\odot v\in a+z+c_i+c'_i+W_i\}
                    \le K\,2^{-c_0s}                              \tag{10}
```

by Lemma 3. This uses independence of the different sample positions, without conditioning in advance on which of them are nonheavy. Sum over the at most $`K^b`$ rectangles and the bounded number of choices of positions. By (9) each row is an exceptional hit with probability at most $`2^{-c_1 s}`$ for some $`c_1=c_1(\epsilon)>0`$.

**The common cut.** Suppose the graph is good, there are more than $`\eta N`$ hits and fewer than $`\eta N/10`$ of them are exceptional. By the second graph property at least $`.8\eta N`$ hits remain after excluding both the exceptions and rows with no nonheavy paired term (meaning both factors nonheavy). At every such hit, every two nonheavy single samples are covered by a rectangle with irregular $`W_i`$.

Leave blanks on heavy old vertices and also on nonheavy vertices whose value lies in two of the listed cosets in (8) with subspace distance greater than $`A_*\theta s`$. The latter vertices have total mass at most

```math
4K^{2b}(K/Z)\,ZK^3\,2^{-A_*\theta s/2}\le 1/K .
```

Indeed the dimension of the intersection of the subspaces is half the sum of their dimensions minus half their distance. For each remaining vertex in an irregular listed coset choose one such subspace as its label. If more than $`\delta N`$ vertices still neither have a label nor are blank, apply the first graph property to them and to the set of nonheavy vertices. Some remaining hit has a single of the unassigned kind and another nonheavy single at a different position, impossible. Thus we can blank the unassigned vertices too, leaving at most $`4\eta N`$ blanks.

Each pair of labeled singles at a remaining hit has labels at distance at most $`2A_*\theta s`$: each is within $`A_*\theta s`$ of the subspace of their covering rectangle. Lemma 5 now supplies a common $`J`$ and (7). For $`U=[s]\setminus J`$, all those labels satisfy, writing $`B=W^\perp`$,

```math
\begin{split}
       \dim(W|_U)
        &=|U|-\dim B+r_B(J)\\
        &\le\beta|U|-(1-\beta-.06)|J|+(3\theta+20\delta)s\\
        &\le\beta|U|-.1\gamma s .                                \tag{11}
 \end{split}
```

The identity counts the annihilators supported inside $`U`$; the last inequality uses $`\beta<.77`$, $`|J|\ge.79\gamma s`$ and (9). Also $`|U|\ge\dim B-r_B(J)\ge .15s`$, since $`\dim B\ge(1-\beta-3\theta)s`$. Hence $`s_0\le |U|\le h`$, the latter because $`|U|\le(1-.79\gamma)s`$.

At least $`N/2`$ old vertices thus project on $`U`$ into a set of at most

```math
2K^b 2^{\beta |U|-.1\gamma s}
                                    \le 2^{\beta |U|}
```

values by their listed cosets and (9). This contradicts (1) **for the sublist of keys $`U`$**. In particular no escape guarantee for arbitrary linear projections of the current feature is used.

Thus failure on a good graph requires at least $`\eta N/10`$ exceptional hits. They are independent across the new rows for the fixed old map, keys and target, before imposing the graph condition. The bound $`2^N 2^{-c_1s\eta N/10}`$ gives the lemma. $`\square`$

## 5. Geometric growth in the number of keys

We prove Proposition 2. Fix $`s_0`$ large enough for the preceding arguments and for $`2^{-(1-\beta)s_0}\le\eta/4`$. Set $`\zeta=\eta\,2^{-10s_0-3}`$. On all $`s\le10s_0`$ distinct keys we will maintain the additional condition

```math
|\widehat\mu_S(b)|\le\zeta
              \qquad(0\ne b\in\mathbb F_2^s),\qquad
           \widehat\mu(b)=\sum_x\mu(x)(-1)^{b\cdot x}.               \tag{12}
```

By Fourier inversion every atom then has mass at most $`2^{-s}+\zeta`$, giving (1) for $`s_0\le s\le10s_0`$.

For initialization stack $`C`$ independent maps with exact independence on distinct keys through order $`10s_0`$, by [E, Theorem 1, second part] for sufficiently large $`m`$. For each fixed test the $`N`$ row values are independent uniform vectors. Hoeffding's bound and a union over at most $`\sum_{s\le10s_0}2^{(m+1)s}`$ tests show that (12) holds for some choice, taking $`C`$ sufficiently large. The starting map costs $`O_{\epsilon,C}(m)`$. Also the expected sign in a new row in (6) has absolute value at most $`\zeta^D`$ for such a test, using the $`D`$ singles and independence. Thus given any old map satisfying (12), except with probability $`\exp(-\Omega_\epsilon(N))`$, (12) holds again by the same concentration argument.

Start with $`h=10s_0`$. When $`h<H`$, advance to

```math
h'=\min(H,\lfloor(1+\theta)h\rfloor)
```

by (6). We may take $`s_0`$ so large that each nonfinal step increases $`h`$ by a factor at least $`1+\theta/2`$. For a fixed $`10s_0<s\le h'`$, there are at most $`2^{ms}`$ lists, and at most $`2^{O(s2^{\beta s})}`$ target sets needed for (1). The latter exponent is $`o_\epsilon(m)`$, since

```math
\beta H\le (1+4\gamma/3)(1-\epsilon)\log m .
```

Thus by Lemma 6, summing also over $`s`$, the probability of any violation of (1) **on a good graph** is $`o(1)`$, taking $`C`$ sufficiently large. The graph failure and (12) failure each cost $`o(1)`$ separately. Fix successful wirings for this step, and repeat. There are $`O_\epsilon(\log(2H))`$ steps, each of cost $`O_{\epsilon,C}(m)`$. This proves Proposition 2. For bounded $`m`$, initial independent uniform truth tables may be used instead at bounded extra cost and $`s_0`$ may be replaced in the initialization only by any larger bounded cutoff required.

## 6. Two permutations and an exact adjustment

For $`k\ge2`$ take $`H=2k`$ and $`v`$ as in Proposition 2. We may suppose $`m`$ sufficiently large depending on $`\epsilon`$, taking a uniform truth table in the bounded remaining range. Let $`E_*`$ be a linear encoder from $`m`$ to $`N=Cm`$ bits of relative distance at least $`1/2-\gamma/4`$ and XOR cost $`O_{\epsilon,C}(m)`$. Indeed stack $`C`$ independent linear maps from [E, Theorem 1, first part] at order one, and apply a binomial tail bound to each nonzero input, summing over those inputs. Take $`C`$ large. The transpose has the same order of cost: sum weights backwards over the original fan-out, with at most twice the gate count plus the number of outputs many edges.

For independent uniform permutation matrices $`\Pi_1,\Pi_2`$ consider

```math
f(x)=E_*^{\mathsf T}
                      \big((\Pi_1 v(x))\odot(\Pi_2 v(x))\big).         \tag{13}
```

A nonzero character of the truth table supported on $`s`$ keys $`S`$ is specified by a nonzero $`m`$-bit mask at each of them. Apply $`E_*`$ to each of the masks. The resulting $`N\times s`$ matrix has rows $`b_i`$. The character at (13) is

```math
\prod_{i=1}^N (-1)^{b_i\cdot(u_i\odot w_i)},     \tag{14}
```

where $`u_i,w_i`$ are the rows of $`v`$ on the list, independently permuted on the two sides. At least $`\gamma N`$ positions have $`{\rm wt}(b_i)\ge(1/2-\gamma)s`$: the average weight is at least $`(1/2-\gamma/4)s`$.

We claim that for $`s_0\le s\le2k`$, enlarging $`s_0`$ in the construction if needed, the absolute expectation of (14) is at most $`2^{-c_2 Ns}`$ with $`c_2=c_2(\epsilon)>0`$. Mark on each side the old indices of values occurring more than $`N2^{-\beta s}`$ times. By (1) there are at most $`\eta N`$ such indices. Reveal, on each side separately, the destinations of all its marked indices. The remaining assignments on the two sides are independent uniform bijections to their respective free positions.

For one side with $`M`$ free positions, first fill them by independent uniform choices of the $`M`$ remaining indices, with replacement. The density of the desired permutation law relative to that experiment is

```math
(M^M/M!)\,{\bf1}_{\text{all chosen indices distinct}}.
```

Its $`L^2`$ norm is $`(M^M/M!)^{1/2}\le e^{M/2}`$ with $`e`$ the natural base. The two densities depend on separate arguments. Thus the conditional signed expectation in (14) is a bilinear pairing of the two densities with the integral operator of the product of the signs, in the independent reference laws on the two sides. Marked positions are fixed, i.e. given one-point spaces. By the tensor product rule its absolute value is at most

```math
e^N \prod_{i=1}^N \|K_i\|,              \tag{15}
```

where $`K_i`$ has sign kernel $`(-1)^{b_i\cdot(u\odot w)}`$ in the two reference probability spaces for that position. Each norm is at most one by the Hilbert–Schmidt bound.

At least $`(\gamma-2\eta)N`$ positions have both sides free and mask of weight at least $`(1/2-\gamma)s`$. Each free argument has value probabilities at most $`2^{-\beta s}/(1-\eta)`$. Summing first within each fiber is an $`L^2`$ contraction for the corresponding probabilities. The remaining operator on the value spaces is represented in ordinary counting norm by the sign matrix with its rows and columns multiplied by square roots of the probabilities. By the Walsh norm used in Lemma 3,

```math
\|K_i\|\le (1-\eta)^{-1}
                      2^{(1-\beta)s-{\rm wt}(b_i)/2}
                     \le (1-\eta)^{-1}2^{-\gamma s/2}.
```

This proves the claim by (15), uniformly over all revelations.

XOR into (13) an independent map with exact independence on distinct keys through order $`s_0`$, again of cost $`O_\epsilon(m)`$ by [E]. It kills all nonzero characters of support below $`s_0`$, without increasing the bounds for greater supports. Call this preliminary law $`\mathcal D`$.

For completeness let $`\mathcal I`$ be all truth table mask arrays of support at most $`k`$, including zero, and put $`G_{ab}=\mathbb E_{\mathcal D}\chi_{a+b}`$ for $`a,b\in\mathcal I`$, writing $`\chi`$ for the sign characters. Each column has diagonal one. The differences from its index are distinct masks of support at most $`2k`$; thus the sum of the off-diagonal absolute values in any column is at most

```math
\sum_{s=s_0}^{2k}2^{2ms-c_2Ns}\le 1/10
```

for sufficiently large $`C`$. In particular $`z=G^{-1}e_0`$ satisfies $`\|z-e_0\|_1\le1/9`$ by the Neumann series in column norm. Change density relative to $`\mathcal D`$ by $`\sum_{a\in\mathcal I}z_a\chi_a`$, which is strictly positive. The equation $`Gz=e_0`$ says that this density integrates to one and gives every nonzero character in $`\mathcal I`$ mean zero. Fourier inversion on each list proves the desired exact joint laws. This adjustment adds no new functions to the support.

The gate count in (13), including the final independent correction map, is $`O_\epsilon(m\log(2k))`$. For $`k=1`$ use a random constant function. This proves Theorem 1. $`\square`$

The cutoff in the theorem comes from counting the possible small targets in §5 at order twice the requested independence. The product estimate and the two-permutation step used the margin above $`3/4`$ in $`\beta`$. Neither restriction is asserted to be necessary.
