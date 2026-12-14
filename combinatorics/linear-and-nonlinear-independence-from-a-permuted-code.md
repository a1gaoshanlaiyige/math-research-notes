# Linear and nonlinear independence from a permuted code

*内部研究稿，尚未经外部同行评议或形式化检查，不主张优先权。*

当独立阶数 $`k`$ 随输入位数 $`m`$ 增长到正比例的 $`\log m`$ 时，能否既保留全部输出位的**精确**独立性，又避免每升一阶就多付一遍输入长度？本文给出候选构造，对每个固定的 $`\epsilon>0`$，门数至多 $`O_\epsilon(m k^\epsilon)`$。线性版只要求线性无关的输入，非线性版允许任意不同输入。计量对象是一旦抽中函数后，实现它的电路；不同函数可用不同接线。这不是带种子输入的统一电路，也未给出高效的抽样算法。

## 1. Statement and plan

All vector spaces in the construction are over $`\mathbb F_2`$, logs are binary, and vectors are columns unless specified otherwise. Constants, fan-out and wiring are free; gates have fan-in at most two. A distribution of functions has cost at most $`s`$ if **each** member of its support has some circuit of size at most $`s`$. We do not charge for choosing the circuit. In particular the distribution need not come from a uniformly random string of any prescribed length.

**Theorem 1.** For every $`\epsilon>0`$, positive $`m`$, and integer $`1\le k\le\max(1,(\log m)/100)`$, each of the following distributions exists.

1. A distribution on linear maps from $`m`$ bits to $`m`$ bits, of XOR cost $`O_\epsilon(mk^\epsilon)`$, whose values at any at most $`k`$ linearly independent vectors are jointly uniform.
2. A distribution on functions from $`m`$ bits to $`m`$ bits, of Boolean cost $`O_\epsilon(mk^\epsilon)`$, whose values at any at most $`k`$ distinct points are jointly uniform.

Both assertions are exact, not statistical approximations. Any smaller output length follows by projection. The numerical cut in the statement is for convenience.

For fixed order, [Brehm, Ishai and Resch, Theorem 1.1 and §4](https://arxiv.org/pdf/2606.07009#page=3) give fast independent hashing and address additional criteria such as algebraic degree. We are interested in the dependence on growing order under the support-wise cost convention. As in the code/transpose approach discussed in §1.2 there, we start and end with linear circuits. In between we will simply permute the wires and add a low-rank-test correction. It is the distribution on these inexpensive operations that is more complicated.

Here is the main intermediate assertion. Fix

```math
\eta=10^{-4},\qquad \beta=4/5 .
```

For a binary $`N\times m`$ matrix $`E`$ and an $`m\times h`$ full-rank matrix $`X`$, let $`\mu_{E,X}`$ be the distribution of a uniformly chosen row of $`EX`$, repetitions counted.

**Proposition 2 (small-set escape).** For every fixed $`0<\alpha\le1/4`$ there is an integer $`h_0=h_0(\alpha)`$. For $`1\le H\le(\log m)/10`$ there is a linear encoder $`E`$ of length $`N=Cm`$, relative distance at least $`1/4`$, and XOR cost $`O_{\alpha,C}(mH^\alpha)`$ such that, simultaneously for every $`h_0\le h\le H`$, every $`X`$ as above and every set $`A\subset\mathbb F_2^h`$,

```math
|A|\le 2^{\beta h}\quad\Longrightarrow\quad
             \mu_{E,X}(A)\le\eta .                              \tag{1}
```

Here $`C`$ can be any sufficiently large integer depending only on $`\alpha`$.

In particular one may discard $`\eta N`$ rows, depending on $`X`$, and then no row value occurs more than $`N2^{-\beta h}`$ times. The inequality $`\beta>1/2`$ is important: after these deletions, the spectral norm of a Walsh matrix with both indices repeated according to such row distributions saves an exponential in $`h`$. Its permanent controls the error of **one** random permutation. A change of density makes the small errors vanish identically (§5). To remove linear independence of the inputs, we first build a feature vector with a uniform rank guarantee on all small sets of points (§6).

The proof of (1) is by increasing the dimension that has already been treated. A failed increase gives many rows with pairwise structured neighbors. An additive argument produces a list of subspaces; the subspaces governing one row have small mutual distance. We cannot simply group nearby subspaces by picking the closest member of a separated net: a row may straddle several cells. Instead a sparse graph compresses the **number** of covering balls in successive applications, with only a fixed number of increases of their radii.

The elementary initial code below and the quadratic rank amplification in §6 arose in work on the companion problems *An interval for every load and a circuit for local independence* and *Short labels, temporary collisions, and locally independent hashing*. We give the arguments here; neither companion is needed as an input. The external structural result used below is the polynomial Freiman–Ruzsa theorem in characteristic two.

## 2. Popular sums and covered pairs

**Lemma 3.** Let $`\rho`$ be a subprobability on a finite binary vector space, $`K\ge 10,\ Z\ge 1`$, with $`\|\rho\|_\infty\le K/Z`$. Put

```math
R=\{s:(\rho*\rho)(s)\ge 1/(KZ)\}.
```

There are at most $`K^b`$ pairs of cosets

```math
(a_i+W_i,\ b_i+W_i),\qquad |W_i|\le ZK^3,       \tag{2}
```

with $`b`$ an absolute constant, such that the $`\rho\times\rho`$ mass of pairs $`(x,y)`$ with $`x+y\in R`$ not in any of the corresponding rectangles is at most $`1/K`$.

*Proof.* We have $`|R|\le KZ`$. In any remaining graph of mass greater than $`1/K`$ on such ordered pairs, delete vertices of mass less than $`1/(ZK^3)`$ on either side. For each fixed opposite endpoint the deleted mass is at most $`|R|/(ZK^3)`$; both deletions together lose at most $`2/K^2`$. Thus each part now has at most $`n=ZK^3`$ vertices and there are at least $`Z^2/K^4`$ edges, by the atom bound. In particular the edge count is at least $`a n^2`$ for $`a=K^{-12}`$. We show that a single rectangle as in (2) captures at least $`n^2/K^{O(1)}`$ of these very edges.

Discard left vertices of degree less than $`a n/4`$. For a uniformly chosen right vertex let $`A`$ be its neighborhood in the remaining graph. Two left vertices are called bad partners if their common neighborhood has size less than $`a^3 n/1000`$. The expected size of $`A`$ is at least $`3an/4`$. The expected number of ordered bad pairs in $`A`$ is at most $`a^3 n^3/(1000 n_R)`$, where $`n_R`$ is the number of right vertices, and $`n_R\ge an`$ by the original edge count (keep isolated right vertices). Hence by averaging $`|A|^2-100\,\#\{\text{bad pairs in } A\}`$ there is a choice with $`|A|\ge an/2`$ and at most $`|A|^2/100`$ bad pairs. Remove from $`A`$ the vertices with more than $`|A|/4`$ bad partners in $`A`$, leaving $`A'`$ of size at least $`.9|A|`$.

The set $`D`$ of sums of good partners has size at most $`1000|R|^2/(a^3 n)`$: each such sum has at least $`a^3 n/1000`$ representations as an ordered sum from $`R`$, by passing through common right neighbors. Any two points of $`A'`$ have at least $`|A|/2`$ common good partners in $`A`$, giving that many representations of their sum from $`D`$. Consequently

```math
|A'+A'|\le 2|D|^2/|A|\le K^{O(1)}|A'|.
```

By [Gowers, Green, Manners and Tao, Conjecture 1.1 and Theorem 1.2](https://arxiv.org/pdf/2311.05762v2#page=2), doubling constant $`L`$ permits a cover by $`2L^{12}`$ cosets of a subspace of size at most $`|A'|`$. One coset $`a_0+W`$ contains at least $`n/K^{O(1)}`$ points of $`A'`$. Each still has degree at least $`an/4`$ in the graph after the low-degree pruning.

There are thus at least $`c n^2`$ edges out of those points for some $`c\ge K^{-O(1)}`$. Retain right vertices receiving at least $`cn/2`$ of them; this preserves at least half the edges. For every retained vertex $`y`$, the coset $`y+a_0+W`$ meets $`R`$ in at least $`cn/2`$ points. Only $`K^{O(1)}`$ different cosets can do this. A single right coset therefore gives the required rectangle. The mass of its remaining edges is at least $`K^{-O(1)}`$ by the lower vertex weights. Removing covered edges and repeating proves the lemma, since the starting mass is at most one. $`\square`$

## 3. A metric obstruction on a sparse random graph

Fix $`\alpha`$ as in Proposition 2. Take $`N`$ old vertices and $`N`$ new vertices. For each new vertex take $`D=\lceil h^\alpha\rceil`$ independent uniform samples, with replacement, from the old vertices, independently between new vertices. Neighbors in statements involving counts are counted with multiplicity. Mass always means the fraction of **all** old vertices. Put

```math
r=\lceil 2/\alpha\rceil,\qquad \xi=\eta/(100(r+1)).
```

**Lemma 4.** For $`h`$ sufficiently large in terms of $`\alpha`$, $`h\le(\log N)/10`$, the following property holds with probability at least $`1-\exp(-c_\alpha N)`$, simultaneously over labelings and metrics. Label all but at most $`2\eta N`$ old vertices by points of an arbitrary metric space, using at most $`2^h`$ distinct labels. Other vertices are blank. Assume that for some $`R_0>0`$, every ball of radius $`8^{r+2}R_0`$ centered at a used label has mass at most $`\eta`$. Then fewer than $`.8\eta N`$ new vertices have all their nonblank neighbor labels at pairwise distances at most $`R_0`$.

*Proof.* We first establish three properties of the graph independent of the metric.

- For any old set of mass at most $`4\eta`$, fewer than $`\eta N/10`$ new vertices have at least $`D/8`$ samples there.
- Any set of at least $`\eta N/2`$ new vertices reaches all but at most $`\xi N`$ old vertices.
- For every integer $`1\le s\le h`$, any labeling of old vertices by at most $`2^s`$ symbols and a blank, and every relation on the nonblank symbols, put

```math
t'=C_g(1+s/D).                             \tag{3}
```

Fewer than $`\eta N/10`$ new vertices have at least $`3D/4`$ samples in some one relation neighborhood of mass at most $`2^{-t'}`$. The neighborhood can be different at each vertex. For $`s`$ bounded by a fixed $`s_*=s_*(\alpha)`$ chosen below, the same assertion holds with the mass bound $`\eta`$ in place of $`2^{-t'}`$.

For the first property use a binomial tail $`\exp(-c D)`$ for one new vertex, independence across new vertices and at most $`2^{2N}`$ choices of the two sets. For the second, an empty pair of the designated sizes has probability at most $`\exp(-\xi\eta ND/2)`$; again take the union bound. For the third, fix the symbols on the old side and the relation. At one new vertex the probability is at most

```math
2^{s+D-3Dt'/4}.
```

There are at most $`2^{(s+1)N+2^{2s}}`$ choices of labeling and relation and at most $`2^N`$ choices of new set. As $`2^{2s}\le N^{1/5}`$, the union bound works with an absolute $`C_g`$ sufficiently large in terms of $`\eta`$. For bounded $`s`$ replace $`2^{-t'}`$ by $`\eta`$ in the binomial estimate; $`D`$ tends to infinity. These bounds give the stated exponential probability after summing over $`s`$.

Suppose that there are at least $`.8\eta N`$ successful vertices as in the lemma. Start with all nonblank labels covered by balls of radius $`R_0`$ at the used labels. At step $`j`$, suppose there are at most $`2^s`$ balls of radius $`R=8^jR_0`$, centered at used labels, with blank and uncovered mass at most $`2\eta+j\xi`$. Give each covered vertex a symbol for a covering center, choosing one arbitrarily; label the others blank for this step. Use as relation distance at most $`3R`$ between centers.

Except at fewer than $`\eta N/10`$ new vertices, at least $`7D/8`$ samples are covered. At each successful vertex of this kind take the center assigned to a first covered sample. Every other covered sample has its assigned center within $`3R`$ of this one. By the third property, omitting fewer than another $`\eta N/10`$ vertices, the resulting relation neighborhood has mass greater than $`2^{-t'}`$.

Take a maximal disjoint family of the resulting neighborhoods, as sets of symbols. There are at most $`2^{t'}`$ of them. Every rejected center is within $`6R`$ of a chosen center by intersection of neighborhoods. The **actual labels** of all covered samples at such a successful vertex are within $`R+R_0\le2R`$ of its first assigned center, not just within $`R`$ of some center in its neighborhood. They are therefore within $`8R`$ of a chosen center. Since at least $`\eta N/2`$ new vertices remain, the second property loses at most $`\xi`$ further old mass, giving the induction step.

Starting with $`s_0=h`$, we may thus take

```math
s_{j+1}=\lceil C_g(1+s_j/D)\rceil .
```

For $`h`$ sufficiently large these stay at most $`h`$ and $`s_r`$ is bounded by a constant $`s_*(\alpha)`$, since $`h/D^r\le1`$. At this stage each relation neighborhood has mass at most $`\eta`$: its assigned labels are in a ball of radius $`4R\le 8^{r+2}R_0`$. The bounded-symbol case of the third property contradicts the first property and the number of successful vertices. This argument uses no count of possible ambient metric spaces. $`\square`$

## 4. An encoder for many ranks

We first recall an elementary linear-size code. For powers of two $`m`$ construct an encoder of length $`64m`$ and relative distance $`1/8`$. At $`m=1`$ repeat the input. At larger sizes choose an $`m/2`$ by $`m`$ matrix $`A`$ by putting eight taps independently with replacement in each column, summing modulo two. A kernel vector of weight $`j`$ uses at most $`4j`$ rows among its $`8j`$ taps. For a sufficiently small absolute $`a>0`$ the probability of any such nonzero vector of weight at most $`am`$ is bounded by

```math
\sum_{1\le j\le am}\binom mj\binom{m/2}{4j}(8j/m)^{8j}
 \le \sum_{1\le j\le am}[e^5\,8^4(j/m)^3]^j<1.
```

Fix a successful $`A`$. Concatenate the input and the previous encoder applied to $`Ax`$; for nonzero $`x`$ the fraction of ones in these $`33m`$ bits is at least $`a/33`$. Each of $`64m`$ fresh checks takes the XOR of a fixed sufficiently large odd number of independent uniform samples of those bits. At fraction $`u`$ of ones, an odd number $`b`$ gives success probability $`(1-(1-2u)^b)/2`$, at least $`1/4`$ here. The probability of falling below $`1/8`$ is at most $`e^{-2m}`$ by Chernoff, so a union bound suffices. The cost recurrence is $`T(m)\le T(m/2)+O(m)`$. Zero-padding the input to the next power of two gives at most $`128m`$ outputs, without changing distance.

**Initialization and constants.** Let $`b`$ now denote the exponent in Lemma 3. Choose $`A_*>0`$ sufficiently large relative to $`b`$, say $`A_*=10b+40`$. Choose a fixed $`\kappa>0`$ so small that

```math
2\cdot8^{r+2} A_*\kappa+(b+4)\kappa<.01.             \tag{4}
```

Take $`h_0`$ sufficiently large depending on these choices, in particular $`2^{-(1-\beta)h_0}\le\eta/4`$; write $`H_b=10h_0`$. Put $`\zeta=\eta\,2^{-H_b-4}`$. All constants here precede the choice of $`C`$ in $`N=Cm`$. We maintain the auxiliary bias assertion

```math
\left|N^{-1}\sum_{i=1}^N(-1)^{(Ex)_i}\right|
                 \le\zeta\quad (x\ne0).                      \tag{5}
```

It implies relative distance at least $`1/4`$ and (1) for $`h_0\le h\le H_b`$, by Fourier inversion: each atom has mass at most $`2^{-h}+\zeta`$.

For the initial encoder, sample either zero or a random output of the elementary code with probability half each. Its sign expectation on each nonzero $`x`$ lies in $`[0,7/8]`$. XOR enough such independent samples to have bias at most $`\zeta/2`$. Take $`N`$ independent outputs this way. Hoeffding's inequality and a union bound over the $`2^m-1`$ nonzero inputs establish (5) for $`C`$ sufficiently large. This initialization uses $`O_{\alpha,C}(m)`$ gates.

**One increase.** Suppose (1) has been achieved through $`H_-\ge H_b`$, as well as (5). Increase to

```math
H_+=\min\{H,\lfloor(1+\kappa/2)H_-\rfloor\}.
```

Take each new row to be the XOR of $`\lceil H_+^\alpha\rceil`$ independent uniform old rows, independently over all $`N`$ new rows. The expected sign in (5) has absolute value at most $`\zeta^2`$; thus (5) holds again with failure probability exponentially small in $`N`$. Reprove all ranks $`H_b<h\le H_+`$, including old ones. For rank $`h`$ apply Lemma 4 to just the first $`D=\lceil h^\alpha\rceil`$ samples in each row. The graph conclusion holds simultaneously for all these ranks with failure probability $`\exp(-\Omega_\alpha(N))`$.

Fix $`h,X`$, write $`\mu=\mu_{E,X}`$ for the old law, and set

```math
Z=2^{\beta h},\qquad K=2^{\kappa h}.
```

Delete values of mass $`>K/Z`$, obtaining a subprobability $`\rho`$. The deleted mass is at most $`\eta`$. Indeed there are at most $`Z/K`$ deleted values; their projection on $`d=\lfloor (1-\kappa)h\rfloor`$ coordinates has size at most $`2^{\beta d}`$. Here $`h_0\le d\le H_-`$, so old (1) applies to the corresponding columns of $`X`$.

Apply Lemma 3 to $`\rho`$. On the set of subspaces use the metric

```math
d(W,V)=\dim W+\dim V-2\dim(W\cap V).
```

The triangle inequality follows by intersecting with an intermediate subspace and using the dimension formula there. Make blank the previously deleted values, and also every value lying in two of the cosets in (2) whose subspaces are at distance more than $`A_*\kappa h`$. A nonempty intersection of such cosets has size at most $`2^{(\beta+3\kappa-A_*\kappa/2)h}`$. Using the cap $`K/Z`$ and at most $`4K^{2b}`$ pairs, the extra mass is at most $`1/K`$. Thus total blank mass is at most $`2\eta`$.

At each nonblank value in a listed coset choose any one such coset and use its subspace as label. For each nonblank value in **no** listed coset use a distinct extra label. Take distances from extra labels to all other labels, including distinct extras, to be $`10h`$. This is a metric extension; there are at most $`2^h`$ labels since the choices depend only on the row value.

Put $`R_0=2A_*\kappa h`$. All balls in Lemma 4 have the required mass bound. For extras use $`K/Z<\eta`$. For a center $`W`$ from the list, every listed coset with subspace $`V`$ at distance at most $`8^{r+2}R_0`$ lies in at most $`2^{8^{r+2}R_0}`$ cosets of $`W`$. Since $`\dim W\le(\beta+3\kappa)h`$, we can project by a surjective linear map killing $`W`$ onto $`\lfloor h/10\rfloor`$ bits. Under this projection the labels' **underlying values** in the ball have image of size at most

```math
2K^b\,2^{8^{r+2}R_0}\le2^{\beta\lfloor h/10\rfloor}
```

by (4). The projection corresponds to a full-rank subcollection of linear combinations of columns of $`X`$. Its rank lies between $`h_0`$ and $`H_-`$, proving the mass bound by old (1).

**The exceptional successful rows.** Fix a target $`A`$ with $`|A|\le Z`$, and call a new row a hit if its complete XOR, evaluated on $`X`$, belongs to $`A`$. For a given pair of distinct sample positions among the first $`D`$, the probability that both are nonblank, their sum lies outside $`R`$, and the row is a hit is at most $`1/K`$: fix all other samples and sum the subprobability convolution over the translate of $`A`$ outside $`R`$. The probability of a nonblank pair with sum in $`R`$ but outside the rectangles is at most $`1/K`$ even without the hit condition. Thus for one row the probability of a hit with any such exception is at most $`2D^2/K\le K^{-1/2}`$.

The events just bounded are independent between new rows for each fixed choice of data. There are at most $`2^{mh}`$ matrices $`X`$, at most $`2^{O(h2^{\beta h})}`$ target sets, and at most $`2^N`$ choices of an exceptional set of rows. Hence the failure bound for at least $`\eta N/10`$ exceptional hits at this rank is

```math
2^{mh+O(h2^{\beta h})+N-\kappa h\eta N/20}.        \tag{6}
```

Choose $`h_0`$ so that the last term absorbs the $`N`$, then $`C`$ so that it absorbs $`mh`$. The target-set term is $`o(N)`$ for $`h\le(\log m)/10`$. No conditioning on the random graph properties is used in (6); we take a union bound with the graph failures.

For every other hit, all nonblank samples in the first $`D`$ have labels at pairwise distances at most $`R_0`$. In fact a covered pair lies in cosets of one common subspace, and the labels at its two endpoints differ from that subspace by at most $`A_*\kappa h`$ each, by deletion of incompatible intersections. Thus by Lemma 4 there are fewer than $`.8\eta N`$ such hits. Together these estimates give (1). The combined failure probabilities over all ranks are less than one, so the new wiring can be fixed.

If $`H\le H_b`$, initialization suffices. Otherwise iterate the increase. Except possibly at the last step the ranks grow by a factor at least $`1+\kappa/4`$. The sum of the added costs $`O(N\lceil H_+^\alpha\rceil)`$ is $`O_{\alpha,C}(mH^\alpha)`$. This proves Proposition 2. $`\square`$

## 5. The permutation and exact linear independence

We will use the following elementary adjustment. Let $`\{\chi_v:v\in V\}`$ be real binary characters on a finite vector space, where $`V`$ is any set of indices containing zero. Under a preliminary distribution form their Gram matrix $`G_{vw}=\mathbb E\chi_{v+w}`$. If

```math
\max_{w\in V}\sum_{v\in V,\ v\ne w}
                     |\mathbb E\chi_{v+w}| \le 1/10,             \tag{7}
```

put $`a=G^{-1}e_0`$. The Neumann series in the column sum norm gives $`\|a-e_0\|_1\le1/9`$. Therefore $`f=\sum_{v\in V}a_v\chi_v`$ is strictly positive everywhere and

```math
\mathbb E(f\chi_w)=1_{w=0}\quad(w\in V).
```

In particular $`f`$ is a probability density. No new function has been introduced into the support. The density need not be efficiently computed.

We prove the linear assertion for the slightly larger range $`1\le k\le(\log m)/20`$, at cost $`O_\alpha(mk^\alpha)`$. Apply Proposition 2 with $`H=2k`$. First take the random matrix

```math
S=E^{\mathsf T}\Pi E                \tag{8}
```

with a uniform permutation matrix $`\Pi`$. The encoder transpose has cost $`O_{\alpha,C}(mk^\alpha)`$: propagate formal weights backwards through the circuit, copying across each reversed XOR gate and adding over original fan-out. The number of additions is bounded by the number of original wires including outputs. Each fixed permutation just rewires the circuit.

Index a character on matrices by a matrix $`D`$, using entrywise dot product in the exponent of $`(-1)`$. Factor a rank $`h`$ test as $`D=XY^{\mathsf T}`$ with $`X,Y`$ of full column rank $`h`$. With $`u_i,v_j`$ the rows of $`EX,EY`$, the expected character in (8) is

```math
\frac{\operatorname{per}
                      \big((-1)^{u_i\cdot v_j}\big)_{ij}}{N!}.   \tag{9}
```

Suppose $`h_0\le h\le2k`$. Mark all indices on either side whose row value occurs more than $`N2^{-\beta h}`$ times on that side. By (1) there are at most $`\eta N`$ such indices on each side. Reveal all edges of the matching incident to marked indices, including their other endpoints. The unrevealed part is a uniform matching on $`M\ge(1-2\eta)N`$ rows and columns.

The remaining sign matrix $`B`$ is obtained from the $`2^h`$-by-$`2^h`$ Walsh matrix by selection and repetition. The two incidence operators each have norm at most $`(N2^{-\beta h})^{1/2}`$, since the multiplicities are their Gram diagonal entries. Therefore

```math
\|B\|_{\rm op}\le N2^{-(\beta-1/2)h}.
```

For any $`M`$-by-$`M`$ matrix one has $`|\operatorname{per} B|\le\|B\|_{\rm op}^M`$: the permanent is the matrix coefficient of $`B^{\otimes M}`$ between two copies of the unit vector

```math
(M!)^{-1/2}\sum_\sigma
                      e_{\sigma(1)}\otimes\cdots\otimes e_{\sigma(M)} .
```

Using $`M!\ge(M/e)^M`$, the conditional absolute expectation is at most

```math
\left(\frac{e}{1-2\eta}2^{-(\beta-1/2)h}\right)^M
                   \le 2^{-cNh}                                \tag{10}
```

for an absolute $`c>0`$ after enlarging $`h_0`$ if necessary. Revealed signs have modulus one, so this also bounds (9).

To handle $`0<h<h_0`$, every nonzero $`D`$ gives an $`EDE^{\mathsf T}`$ with at least $`N^2/16`$ ones. Indeed one nonzero column of $`D`$ produces at least $`N/4`$ nonzero rows in $`ED`$, each of which is encoded once more. A list of $`O(mh_0)`$ position pairs $`(i,j)`$ hits the ones of every such test: sample uniformly and use the union bound with at most $`2^{2mh}`$ tests of rank $`h`$. Fix a successful list. Add to (8) the independent matrix

```math
E^{\mathsf T}
                      \left(\sum_{(i,j)}\xi_{ij}e_i e_j^{\mathsf T}\right)E,
```

with an independent fair bit for every list occurrence. This costs $`O(mh_0)`$ extra XOR gates between the same encoder and transpose. All characters of ranks $`1,\ldots,h_0-1`$ now have expectation zero, and (10) remains valid for the larger ranks.

Take $`V`$ in (7) to be all matrices of rank at most $`k`$. Differences in any column are distinct matrices of rank at most $`2k`$. The sum in (7) is at most

```math
\sum_{h=1}^{2k}2^{2mh-cNh}
```

which is small enough by taking $`C`$ large. The adjusted distribution kills every nonzero test of rank at most $`k`$. This is precisely the desired linear assertion: a nontrivial test on the images of independent vectors $`x_i`$ has matrix $`\sum_i a_i x_i^{\mathsf T}`$, nonzero when some output mask $`a_i\ne0`$, and of rank at most the number of vectors. Conversely every such low-rank test has this form. Fourier inversion completes the proof for linear maps.

## 6. Distinct keys without a rank hypothesis

We first build a fixed map $`v:\mathbb F_2^m\to\mathbb F_2^n`$, $`n=C_1m`$, with $`C_1`$ a sufficiently large absolute constant, whose columns on any $`j`$ distinct keys have rank at least $`.9j`$ for all $`j\le2k`$. This is not itself a claim of independence. We may assume $`k\ge 2`$ and $`k\le(\log m)/100`$, so the preceding linear assertion with order $`2k`$ applies at dimension $`n`$. When $`k=1`$ a uniformly random constant works for the nonlinear result, and the single-input linear result follows from the elementary code and the rank-one list above.

Initially $`v(x)=(1,x,0,\ldots,0)^{\mathsf T}`$ works through three keys. If the property holds through $`h`$, advance to $`h'=\min(2k,\max(h+1,\lfloor1.2h\rfloor))`$ by trying

```math
v'(x)=(M v(x))\odot (N v(x)),              \tag{11}
```

where $`\odot`$ denotes coordinatewise product and $`M,N`$ are fresh independent linear maps of order $`2k`$ from §5 on $`n`$ bits (here $`N`$ is a matrix). Every subset of $`s\le h'`$ columns on distinct keys has **old** rank at least $`.75s`$. For $`h'\le1.2h`$ this follows by taking a subset of size $`\min(s,h)`$; for $`h=3,4`$ use the integer rank at the previous step.

Fix $`j\le h'`$ distinct keys and let $`V`$ denote the $`n`$-by-$`j`$ matrix of their old feature columns. The rows of the resulting matrix in (11) on these keys are independent: both maps are uniform on a basis of the span and independent of each other. A single row $`Y`$ has the distribution of $`(a^{\mathsf T}V)\odot(b^{\mathsf T}V)`$ for independent uniform $`n`$-bit $`a,b`$. Thus, for a mask $`d`$ of weight $`s`$,

```math
\mathbb E(-1)^{Yd}
   =2^{-\operatorname{rank}(V\operatorname{diag}(d)V^{\mathsf T})}
   \le 2^{-s/2}.                                                 \tag{12}
```

For the identity average first over $`a`$; for the inequality restrict to the support of $`d`$ and use the product rank bound $`2(.75s)-s`$. In particular, for any relation subspace $`B\subset\mathbb F_2^j`$ of dimension $`\ell`$,

```math
\Pr(Y\in B^\perp)
   \le |B|^{-1}\sum_{d\in B}2^{-\operatorname{wt}(d)/2}
   \le \left(\frac{1+2^{-1/2}}{2}\right)^\ell .                  \tag{13}
```

Indeed the projection onto $`\ell`$ pivot coordinates is bijective on $`B`$. If the rank after the step is below $`.9j`$, some subspace of dimension $`\lceil j/10\rceil`$ is in the kernel. Apply (13) for every row and take a union bound over at most $`2^{mj+j^2}`$ choices of keys and such a subspace for each $`j`$. For $`C_1`$ large the sum of failure probabilities is less than one. Fix a successful pair of maps at this step and continue. In $`O(\log(2+k))`$ steps we obtain the promised $`v`$.

Let $`E_0`$ be an elementary encoder from $`m`$ bits to $`n`$ bits of absolute positive distance $`\delta_0`$ and linear cost, by repeating full copies and padding the last remainder by zeros; we can keep $`\delta_0\ge1/16`$ as $`C_1`$ increases. With two fresh independent linear maps as before, start with the following preliminary law:

```math
F(x)=E_0^{\mathsf T}\big((M v(x))\odot(N v(x))\big).
```

A nontrivial character on its table, supported on $`j\le 2k`$ distinct keys with nonzero masks $`a_1,\ldots,a_j`$, presents the independent rows of the product with masks whose weights sum to $`\sum_i\operatorname{wt}(E_0a_i)\ge\delta_0 nj`$. By (12) its expectation has modulus at most $`2^{-\delta_0 nj/2}`$. There are at most $`2^{2mj}`$ such characters for each $`j`$. Apply (7) to all characters supported on at most $`k`$ keys, now on the space of tables. Differences have support at most $`2k`$; the same column-sum argument works for large $`C_1`$. Fourier inversion on any $`k`$ distinct keys gives exact joint uniformity after reweighting.

Each product round costs $`O_\alpha(m k^\alpha)`$, including its two linear maps and $`n`$ bit products. Taking $`0<\alpha<\min(\epsilon,1/4)`$ absorbs the factor $`O(\log(2+k))`$, completing Theorem 1. The proof does not convert the density adjustment into a circuit accepting a short random seed, nor give a linear bound with a constant independent of the growing order. $`\square`$
