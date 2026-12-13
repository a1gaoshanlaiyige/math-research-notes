# Independent Pratt fragmentation
## A total-variation law with adaptive stopping and exact prime names at the frontier

> **导读**　只知道根的一代符合 PD(1)，并不意味着往下各代会独立。本稿把能观察的东西精确化：可以揭开一个素数的孩子所在的二进区间，也可以封住该点、读出它的素数原值，但不能先知道原值再要求它独立分裂。对整个自适应记录给出总变差比较，固定幂阈值只用前稿 V，移动阈值用 Bansemer–Breyer 的有条件算术级数估计。应用包括 φ、λ 任意混合迭代的共同大素因子和截断树高；不包含完整树高的精确分布。本文为研究稿，未经同行评议。

### 1. Which independence?

At a prime p put one child q for each distinct prime divisor of $p-1$, in decreasing order. Continue downwards, including a fresh occurrence of q for each path reaching it. An alternative convention puts one child per prime factor counted with multiplicity. The assertions below hold for either convention. The labels in the resulting Pratt tree are deterministic given p.

[Ford, Konyagin and Luca, §6][F] propose modelling the **logarithmic sizes** in this tree by independent Poisson–Dirichlet splits. [OpenAI's introduction][O] distinguishes their root law from this additional recursive assumption. On a bilinear hypothesis, [Bansemer–Breyer, Theorem 8.13][BB8] give the distribution of the *largest* prime at each fixed generation and an application to iterates of Euler's function, building on Lamzouri. See also [their discussion on p. 90][BB90]. Here we consider the **joint** observation of a genealogy, with integer prime labels still available along a stopping line. In particular we do not assume that conditioning on the exact value of a prime leaves randomness in its children.

We give two input options:

* **V**, for a fixed power cutoff: the conclusion of [Visible prime labels, (1)][V] for every fixed cutoff. That note gives the specified preprint inputs and a comparison of two routes to V.
* **A**, also for a moving cutoff: the conclusion of [Bansemer–Breyer, Theorem 4.1][A] for residue 1, their exponent $1/2$. They assume T1(1). We restate exactly what we use in §3.

These alternatives are not two independently verified theorems on primes. All arithmetic applications are conditional on the indicated inputs. No priority is claimed.

Let $L=\log x$, take the root uniformly from primes $x<p\le 2x$, and fix a threshold $z=x^\delta$, $0<\delta<1$. Retain primes **above** z. A dyad is $(2^i,2^{i+1}]$. The root is expanded without revealing p. After every expansion the observer receives the ordered list of the children's dyads, not their names. At any stage the observer may select any pending occurrence and do one of the following:

1. expand it, as at the root;
2. close it, learning its exact prime, but not expanding it.

The observer may also terminate. These decisions may depend on x, all previous answers (including other closed primes), and auxiliary randomness independent of the tree. Empty expansions are answers. We compare the laws of the entire ordered records, including the answers to closures.

**Ideal experiment.** Start with logarithmic weight L. At each vertex of weight a split a into the weights $aP_1,aP_2,\ldots$, with a fresh independent $P\sim{\rm PD}(1)$ in decreasing order. Equivalently, rank the pieces obtained by successively breaking off a uniform fraction of what is left. Keep weights $b>\log z$, reporting the dyad containing $\exp b$. At closure supply a prime q in that dyad above z with probability proportional to $1/q$, independently conditional on the dyads. For an empty prime cell assign a failure symbol. The weights themselves are hidden; the splits use the continuous weights, **not** the sampled names.

**Theorem 1.** Under V, for each fixed $\delta$, the total variation distance between the real and ideal transcript laws is $o_\delta(1)$, uniformly over the above strategies. Under A it is

```math
O_\epsilon\big(L^{-1/2+\epsilon}\delta^{-2}\big)
                  \qquad (L^{-1/4}\le\delta<1).                 \tag{1}
```

In particular it tends to zero for $\delta\ge L^{-\gamma}$ at any fixed $\gamma<1/4$. An integer root, uniform on $x<n\le2x$, is allowed if its first split is into prime factors of n rather than of $n-1$.

One can ask, for instance, for all terminal prime names at generation h, the entire ancestry in dyadic cells, and an arbitrary joint Boolean test on these data. One cannot first read a name and then request its children. For example the test whether every child divides that name minus one is then automatic in arithmetic and is not a property of independent sampling. Nor are we assigning independent names to dead ends **after** checking that they have no visible children.

### 2. One step: from products to sampled names

Here and below primes are denoted by q, including in products and sums over q. We first take z to be a dyadic boundary. Let $y\ge z$, $M=\log y$, $t=(\log z)/M$. The parent is either a uniform prime in $(y,2y]$, a prime there with probabilities proportional to its reciprocal, or an integer with the root convention in §1. For squarefree d with $P^-(d)>z$ write $b(d)$ for the probability that all its prime labels occur; this means divisibility of the relevant integer. Put

```math
E(y,z)=\sum_{d\ {\rm squarefree},\ P^-(d)>z} 2^{\omega(d)}
          \left|b(d)-{\bf1}_{d\le y}/d\right|.                     \tag{2}
```

We include $d=1$. This is a comparison of inclusion probabilities, not yet of exact lists.

**Lemma 2.** The variation distance for the list of exact child names, compared to a single ideal split at any $a\in[M,M+\log 2]$ with all children named, is

```math
O\big(E(y,z)+t^{-4}/M\big)                \tag{3}
```

when $M$ is large and $M^{-1/4}\le t\le1$, or at any fixed positive lower bound for t and large M. In the ideal split the order is by continuous weights. The estimate includes the probability cost of excluding two children in the same dyad in either law.

**Proof.** We recall the [factorial density of PD(1), Arratia–Kochman–Miller (14)][AKM]. At parent weight a, for ordered k-tuples of distinct occurrences, it is

```math
{\bf1}_{b_1+\cdots+b_k<a}\prod_{i=1}^k db_i/b_i
                 \quad (b_i>0).
```

For every log cell $I=(j\log 2,(j+1)\log 2]$ above $\log z$, let $c_I=\int_I db/b$, $Z_I=\sum_{\log q\in I}1/q$. By the classical quantitative prime number theorem and partial summation, $Z_I=c_I(1+O(1/(tM)))$ uniformly. There are no empty cells here for large M. Sampling a name q in this cell uses probability $1/(qZ_I)$.

For a squarefree d composed of k visible labels, let $I_*(d)$ be the expected product of their multiplicities under ideal naming. Integrate the factorial density over the k specified cells and multiply by the k corresponding sampling probabilities. With $K=\lceil2/t\rceil$, neither model has more than K visible children. For $k\le K$ the result is at most $O(1/d)$; for
$\left|\log d-M\right|>(K+2)\log 2$
it is ${\bf1}_{d\le y}(1+O(1/(t^2 M)))/d$. In fact the simplex indicator is constant there and the product involves at most K ratios $c_I/Z_I$. Only primes up to $4y$ are relevant. The elementary bounds

```math
\prod_{z<q\le4y}(1+j/q)\ll_j t^{-j}\quad (j=2,4),\qquad
 \sum_{\substack{z<q\le4y\\ \log q\in J}}\frac1q
                         \ll \frac{1+|J|}{tM}                   \tag{4}
```

for intervals J follow from Mertens' theorem and the prime number theorem. In the exceptional strip distinguish one prime of d, fixing the others. Its permitted log interval has length $O(1/t)$, hence reciprocal cost $O(1/(t^2 M))$. The other factors, with their weights 2, cost $O(t^{-2})$. Thus

```math
\sum_d2^{\omega(d)}|I_*(d)-{\bf1}_{d\le y}/d|\ll t^{-4}/M .
```

Conditional on the continuous weights, a repeated ideal name has probability $O(K^2 M/z)$ by the largest atom in each cell. On this event the total weight $\sum_d 2^{\omega(d)}\prod_{q\mid d}N_q$ is at most $3^K$, since $1+2N_q\le3^{N_q}$ for integral multiplicities $N_q$. Consequently $I_*$ can be replaced by true inclusion probabilities at negligible total cost. Repetition on the arithmetic side costs $O(M/z)$ by the union bound on $q^2$ and the trivial integer count.

Invert inclusion probabilities on subsets of the visible primes. A column indexed by a set S has absolute sum $2^{|S|}$, so the resulting variation for the two **sets** is bounded by (3). Two ideal children in one dyad have probability at most $\frac12\sum_{I:\inf I<a}c_I^2\ll1/(tM)$, by the same factorial formula. Outside ties and repetitions the ordering agrees with descending dyads. This proves the lemma. $\square$

### 3. The arithmetic estimates

Under V, (2) is $o_\rho(1)$ for $t\ge\rho>0$ fixed, uniformly as $y\to\infty$. For a uniform prime parent this follows from the first line of [V, (1)][V] at any smaller fixed cutoff, replacing $1/\varphi(d)$ by $1/d$; (4) bounds the cost, and the extra reciprocal interval $y<d\le2y$ costs $O_\rho(1/M)$ by distinguishing a prime. For the harmonic parent we detail why the change of weight is legitimate. Restrict d to $d\le2y$, test an arbitrary signed sum of its divisibility indicators with coefficient bounds $2^{\omega(d)}$, and compare its empirical mean with the sum against ${\bf1}_{d\le y}/d$. Both the test and its target are $O_\rho(1)$: each sampled integer has boundedly many visible prime factors. On $(y,uy]$, $1\le u\le2$, write the count as a difference of two initial sums. Decompose each into dyads down to $2^{-m}y$ for fixed m, with at most a bottom remainder of size $O(2^{-m}y)$ in endpoint. On each retained dyad V applies with the same z by restriction from a smaller fixed cutoff. Replacing the reciprocal bound at its lower endpoint by y costs $O_{\rho,m}(1/M)$ by (4). The prime number theorem bounds the normalized bottom error by $O_\rho(2^{-m})$. First take $y\to\infty$, then $m\to\infty$. This gives the comparison for partial sums uniformly in u, normalized by the full dyad's prime count; partial summation gives it with normalized weights $1/p$. This argument does not require V for short intervals.

For the moving case we use A in the following form. For fixed $\epsilon>0,R>0$ there is an exceptional set $\mathcal E$ with $O_R(Q(\log Q)^{-R})$ members up to Q (constants may also depend on $\epsilon$ and the input) such that for $d\ge2$ outside it

```math
\pi(v;d,1)=\frac{\operatorname{li}(v)}{\varphi(d)}
         \{1+O((\log d)^{-1/2+\epsilon})\},
       \qquad v\ge d\exp(\sqrt{\log d}).                         \tag{5}
```

In particular the same exception works throughout the dyad. A is not a consequence asserted here of V.

**Lemma 3.** Under A, for $M^{-1/4}\le t\le1$,

```math
E(y,z)\ll_\epsilon t^{-2}M^{-1/2+\epsilon}.     \tag{6}
```

The integer case uses neither A nor V.

**Proof.** Set $D=y\exp(-\sqrt M)$. For $1<d\le D$ outside $\mathcal E$, subtract at both endpoints of the interval or use partial summation in (5). With the ordinary prime number theorem, the relative error against $1/\varphi(d)$ is $O_\epsilon((\log d)^{-1/2+\epsilon})$, where it suffices to take $0<\epsilon<1/4$. Here $d/\varphi(d)=1+O(K/z)$. Write $J=\log z$ and group d by
$H/2<\log d\le H$ with H successively halved starting at M. Necessarily $H\ge J$, and the Euler product for the weights $2^{\omega(d)}/d$ costs $O((H/J)^2)$ on this group. Thus the interior error for nonexceptional d is

```math
\ll_\epsilon \sum_H H^{-1/2+\epsilon}(H/J)^2
                 \ll_\epsilon M^{3/2+\epsilon}/J^2 .
```

For exceptional d the trivial bound $b(d)\ll M/d$ and Cauchy–Schwarz give

```math
\ll M\left(\sum_{d\in\mathcal E,\ d>z}1/d\right)^{1/2}
              \left(\prod_{z<q\le2y}(1+4/q)\right)^{1/2}
       \ll_R M(tM)^{(1-R)/2}t^{-2},
```

negligible with $R=12$. For the uniform integer the interior pointwise error is $O(1/y)$, summably small using $d\le D$ and (4).

The reference tail $D<d\le2y$ is $O(t^{-2}M^{-1/2})$. Insert the majorant $2\log d/M$ and expand $\log d=\sum_{q\mid d}\log q$. For each choice of all the remaining factors the distinguished prime lies in an interval of log length at most $\sqrt M+\log 2$, so its $(\log q)/q$ cost is $O(\sqrt M)$ by partial summation. Apply (4) to the remaining factors. The integer tail is bounded by this estimate up to a constant.

For the prime tail write $p-1=md$, $m\le2\exp(\sqrt M)$, and let q be the largest prime of d. Write $d=aq$, so $2^{\omega(d)}=2\cdot2^{\omega(a)}$. Group q by $\sqrt B<q\le B$ with $\log B$ successively halved from $\log(2y)$; hence $\log B\ge J$. Necessarily $ma\le2y/\sqrt B$, all prime factors of a are in $(z,B]$, and both q and $maq+1$ avoid every prime from 5 to $z_0=B^{1/100}$. With m and a fixed, a dimension-two upper sieve bounds the count of q by

```math
\ll \frac{y}{ma(\log B)^2}\frac{ma}{\varphi(ma)}
                         +B^{1/10}\log(2B).
```

For details one can use the [block sieve of O, §2][S] as in [V, §2][V]: the densities for a sieving prime l are $2/l$ or $1/l$ according as $l\nmid ma$ or $l\mid ma$; the squarefree remainder is bounded by $2^{\omega(d')}$ at modulus $d'$ by the Chinese remainder theorem. The Euler product is bounded by the square of Mertens' product times $O(ma/\varphi(ma))$. The additive remainder can be absorbed in the first term since $y/(ma)\ge\sqrt B/2$. Sum using

```math
\sum_{m\le 2\exp(\sqrt M)}1/\varphi(m)\ll\sqrt M,\qquad
 \sum_{a\ {\rm as\ above}}\frac{2^{\omega(a)}}{\varphi(a)}
       \le\prod_{z<q'\le B}(1+2/(q'-1))\ll(\log B/J)^2 .
```

The first follows by expanding $m/\varphi(m)$, the second by Mertens. Thus each group costs $O(y\sqrt M/J^2)$; there are $O(\log(2M))$ groups. Normalize by $O(M/y)$ to obtain (6). $\square$

### 4. Adaptive exposure, including arbitrary marks

First let z be a dyadic boundary. There is a useful general transfer rule. At a pending occurrence either close it, or request the children **above a chosen dyadic boundary**, possibly different for each occurrence. In the latter case we use the rule only for boundaries between z and the lower endpoint of the pending dyad; the root uses x as lower endpoint. Once screened out, a branch cannot later be recalled. In both experiments the chosen boundary is part of the strategy. Suppose the error in (3), including ties, is at most e for every possible expansion of an ideal vertex. Then

```math
d_{\rm TV}(\text{records})\le C e\,\mathbb E_{\rm ideal}(\#\text{expansions}).       \tag{7}
```

In this formula e denotes an error bound, not Euler's number.

To prove this, include hidden prime names in an auxiliary simulation. In the arithmetic simulation a pending occurrence has an actual name; expanding it is deterministic. In the ideal one give pending occurrences independent harmonic names when their cells are generated, but keep these secret until closure. Compare two hybrids using the ideal transitions for the first j and $j+1$ expansions respectively, switching thereafter to the deterministic arithmetic rule on the pending names. One may assign arbitrary continuous latent weights to later arithmetic vertices since no transition reads them. Up through the first j ideal expansions, conditional on the exposed history, the latent weights and the random seed of the strategy, the pending names are still independent harmonic samples in their cells. Indeed, drawing them can be deferred until they are needed. A closure only samples that one occurrence. The choice of the next occurrence and test boundary, even if made using previously closed names, is now fixed. On the event of a next expansion, at its parent the actual logarithm is in the same log cell as the ideal a. Integrating out this **still secret** name makes the arithmetic answer a split of a harmonic prime in the cell. Compare the complete lists of child names and cells by Lemma 2, independently of the other pending names. At the first expansion use the root version instead. The future arithmetic computation is a common stochastic map on these data; it cannot increase variation. Thus the j-th difference costs at most $Ce$ times the ideal probability of more than j expansions. Summing gives (7), first for bounded work and then by truncation. It is not necessary that a pending occurrence conditioned on a **real** arithmetic history have a harmonic distribution.

For the full experiment, expected work is finite. If $w_v$ is the ideal weight at v divided by L and $S_v=-\log w_v$, the expected measure of the displacements in one split is Lebesgue measure on the positive line. Hence at depth h,

```math
\mathbb E\,\#\{v:|v|=h,\ S_v<r\}=r^h/h!\quad(r>0),\qquad
 \mathbb E\,\#\{v:w_v>\delta\}=1/\delta.                         \tag{8}
```

This follows by convolution, including the root in the second expression. With fixed $\delta$, all local t are bounded below for every ideal expansion and all local M tend uniformly to infinity, so (7) proves Theorem 1 under V. Under A put $J=\log z$. In the ideal simulation $J\le M\le L$ at every expansion. As $J\ge L^{3/4}$, (3),(6) bound the local cost at v by

```math
\ll_\epsilon M^{-1/2+\epsilon}(M/J)^2
 \le C_\epsilon L^{3/2+\epsilon}w_v^{3/2}/J^2 .
```

Here $M\le Lw_v$ is the log lower endpoint. In the proof of (7) simply retain this cost inside the expectation instead of taking a supremum. By the one-split intensity and independence,

```math
\mathbb E\sum_v w_v^{3/2}
            =\sum_{h\ge0}\left(\int_0^1 u^{3/2}\frac{du}{u}\right)^h=3 .
```

This proves (1) at dyadic boundaries.

For z not a dyadic boundary, start one dyadic rounding below it. The estimates just proved are unaffected by a bounded factor in the lower limit $t\ge M^{-1/4}$: the same proofs work with $t\ge \frac12 M^{-1/4}$. The ideal expected number in the straddling cell is $O(L/J^2)$ by subtracting the two values from (8), omitting the root if necessary. The corresponding arithmetic probability has the same upper bound plus the comparison error, by first exploring the rounded tree fully (one can test for occurrence of a cell without closing any vertices). In the absence of that cell there is no change of answers, including exact prime names. This proves the theorem. $\square$

In particular, when a whole generation is closed, its names may be tested against arbitrary tables varying with x, including tables of their actual descents. In the ideal experiment these tests use **independent primes in the specified dyads**, not independent random truth values of prescribed means unless the table probabilities justify those means. This is what permits later use of arithmetic success labels, rather than a postulate about growing generations.

### 5. Recovering the recursive model

At a vertex labelled q record the decreasing list of $\log r/\log q$ for its children r, padded by zeros. Index vertices by finite words of positive integers, the letters being child ranks. At missing vertices record zero lists. Give each list its $\ell^1$ topology and take the product topology on the countably many vertices.

**Corollary 4 (recursive law).** Under V these records converge jointly in distribution to independent ${\rm PD}(1)$ lists. For an integer root use $\log n$ at the first split. In either case one can instead average up to x.

Indeed the tree above a fixed threshold, with all visible nodes expanded, converges after replacing each log cell by its lower endpoint and dividing by L: by Theorem 1 the finite tree can be coupled with matching cells, and the rounding is $O(1/L)$. For a fixed finite set of vertex and child addresses, the ideal weights are strictly positive and all are retained with probability tending to one as $\delta\downarrow0$. Omitting smaller children does not change the ranks of larger ones. Ratios are continuous away from parent weight zero, so the joint coordinate limits follow. The arithmetic sums of local coordinates are bounded by 1; in the limit they equal 1. Hence the tails after any large fixed number of coordinates are small in probability, by first taking the limit on the retained coordinates. This gives the finite-list $\ell^1$ convergences and then product convergence by the summably weighted product metric. The same proof applies to absolute logs divided by the log of the root, sorted within each generation: the limiting lists consist of the products of the consecutive proportions. For averaging up to x, use finitely many successive dyads and discard the bottom remainder of vanishing relative mass.

These are statements about prescribed addresses and weak convergence. Deducing a height of order $\log\log p$ from this corollary alone would be invalid.

**Corollary 5 (absence of mergers).** In the ranges where Theorem 1 gives $o(1)$, with probability tending to one no visible prime occurs twice in the whole tree, even if factors are counted with multiplicity.

Here it is important not to count collisions only within a single sibling list. In the ideal tree, excluding the root, the expected measure in normalized weight u is $du/u^2$ on $(0,1)$ by (8). From a vertex at w the expected measure of all proper descendants is $w\,du/u^2$ on $(0,w)$. For $u\ge\delta$, log cells have normalized width $\Delta=\log2/L$. The expected number of ancestor–descendant pairs sharing a cell is

```math
\ll \Delta+\int_\delta^1\frac{dw}{w^2}\,
                                      \frac{\Delta}{w}
                 \ll \Delta/\delta^2 .
```

For incomparable pairs, condition on their last common ancestor at w. The ordered distinct child intensity is bounded by $da\,db/(ab)$ for $a,b<w$. In a child branch at a include the child itself. The integrated one-branch measure is

```math
\int_0^w\frac{da}{a}
       \left(\delta_a(du)+a{\bf1}_{u<a}\frac{du}{u^2}\right)
                           =w\,\frac{du}{u^2},\quad 0<u<w ,
```

where $\delta_a$ is point mass at a. Independence after the split thus bounds the pair measure by $w^2\,du\,dv/(u^2v^2)$. Its integral over shared cells above $\delta$ is $O(w^2\Delta/\delta^3)$. The expected sum of $w^2$ over all vertices, including the root, is 2. Thus even a repeated dyad has probability $O(1/(L\delta^3))=o(1)$ in the ideal tree. Apply Theorem 1, expanding every vertex under the multiplicity convention. Repeated arithmetic names force repeated cells (and the true prime root is larger than all its descendants). $\square$

### 6. A common part for every order of iterations

Let $\varphi$ denote Euler's totient and $\lambda$ the exponent of the unit group modulo its argument; both send 1 to 1. For a word W of length h over these two operations write $W(n)$ for the resulting integer. There are $2^h$ choices, not just the two pure iterates.

**Corollary 6.** With $z$ as in Corollary 5 and with probability $1-o(1)$, simultaneously for every $h\ge0$ and every such W, the complete part of $W(p)$ supported on primes $>z$ equals

```math
\prod_{\substack{|v|=h\\q_v>z}}q_v.    \tag{9}
```

It is squarefree and independent of W. For an integer root n replace $W(p)$ by $W(n)$ and the generation by $h+1$. For each fixed h the decreasing lists of the logs of prime factors with multiplicities divided by the log of the root converge jointly to **the same** ideal generation, under V.

To see (9), if $q\mid m$ then $q-1\mid\lambda(m)\mid\varphi(m)$ by reduction modulo q and the group order. The full totient is the product of $q^{e-1}(q-1)$ over $q^e\parallel m$. A prime at most z contributes nothing above z. For $q>z$ the extra power is absent by the inductive squarefreeness, and the visible children from all the $q-1$ are distinct by Corollary 5. Thus their product divides even the exponent, and exhausts the visible part of the totient. This proves the simultaneous induction. For the limiting lists, the total log mass of any output is at most the initial one, and the ideal generation has total mass 1. Let $\delta\downarrow0$ after taking the limit at fixed cutoff, as in Corollary 4.

For instance for fixed $h\ge1$ and $1/2\le t<1$, the probability that $W(p)$ has a prime divisor $>p^t$ tends to

```math
\frac{(\log(1/t))^h}{h!} .
```

There can be at most one such limiting prime and the weight boundary is null; use (8). The same formula with $h+1$ holds for integers.

There is a simultaneous growing-depth statement under A. For every fixed $0<c<1/4$, for either root r,

```math
\min_{0\le h\le c\log\log x}
     \frac{\log\gcd\{W(r): |W|=h\}}{\log r}
                      \ \longrightarrow\ 1
                \quad\hbox{in probability}.                      \tag{10}
```

Take $c<\gamma<1/4$ and $\delta=L^{-\gamma}$. In the ideal tree visible mass is nonincreasing in the generation. At depth $k=\lfloor c\log L\rfloor+1$ the expected lost mass equals the tail at $\gamma\log L$ of a sum of k independent mean-one exponentials: on weighting by child proportion, the displacement measure $ds$ becomes $e^{-s}ds$, and convolution proves the assertion. This tail tends to zero by the variance bound. Couple by Theorem 1; at every generation there are at most $1/\delta$ ideal visible vertices, so total rounding error is $O(1/(L\delta))$ there, uniformly, including normalization by $\log r=L+O(1)$. Equation (9) now implies (10).

### 7. A cutoff height, not the full height

Let $D_z$ be the last depth containing a label $>z$, the prime root at depth zero. For the ideal tree write $M_h=\min_{|v|=h}S_v$. The last depth above relative cutoff $\delta$ is at least h exactly when $M_h<\log(1/\delta)$. In the real experiment the same question is observable by expansions alone. Thus (1) transfers this probability with absolute error at most (1), uniformly in h. Under V and fixed cutoff the corresponding uniform error is $o_\delta(1)$.

[Addario-Berry and Ford, Theorems 1.1–1.2][AB] give

```math
M_h=\frac{h}{e}+\frac{3}{2e}\log h+O_P(1)
```

with uniform exponential tails. Here e is the base of the natural logarithm. Their [stick-breaking example][ABP] applies: before decreasing rearrangement the i-th child has log loss distributed as a sum of i independent exponentials, and reordering the siblings does not change the minimum law. Consequently, writing $r=\log(1/\delta)$,

```math
D_z=e r-\tfrac32\log r+O_P(1)                 \tag{11}
```

under V **in the iterated limit** $x\to\infty$ then $\delta\downarrow0$; under A the same holds in the single limit for $\delta\to0,\ \delta\ge L^{-\gamma}$ with fixed $\gamma<1/4$. Indeed take the two adjacent integer roundings at $er-\frac32\log r\pm B$; the median formula differs from r by $\pm B/e+O(1)$ as r grows at fixed B, after which the tail estimates allow $B\to\infty$. The arithmetic work in this deduction is the comparison, not the branching-walk estimate. Equation (11) does not take $z=2$, and says nothing of that precision about the full height.

[V]: visible-prime-labels-in-a-prime-predecessor.md
[F]: https://arxiv.org/pdf/0904.0473#page=20
[O]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/01-introduction.tex#L121-L126
[A]: https://zenodo.org/records/24986033/files/Bansemer-Breyer_Multiplicative-functions-on-shifted-primes.pdf?download=1#page=30
[BB8]: https://zenodo.org/records/24986379/files/Bansemer-Breyer_Shifted-primes-further-consequences.pdf?download=1#page=77
[BB90]: https://zenodo.org/records/24986379/files/Bansemer-Breyer_Shifted-primes-further-consequences.pdf?download=1#page=90
[AKM]: https://arxiv.org/pdf/1401.1555#page=8
[AB]: https://arxiv.org/pdf/1012.2544#page=3
[ABP]: https://arxiv.org/pdf/1012.2544#page=5
[S]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/02-preliminaries.tex#L237-L271
