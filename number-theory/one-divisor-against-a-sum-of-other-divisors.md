# One divisor against a sum of other divisors
## The reciprocal sum for the second primitive sequence of Benkoski and Erdős

> **导读**　这是 Benkoski–Erdős 1974 年第 620 页的第二列 vᵢ。只允许一个正约数等于若干别的不同约数之和，按整除取极小后，倒数和依然发散；避开任意固定有限素集、只取奇无平方因子数也有相同对数指数。这里左边可以小于原数，因而不是要求原数本身为和的伪完全数问题。本文不声称优先权。本文为研究稿，未经同行评议。

### 1. Question and result

Let $\mathcal D(n)$ be the set of positive divisors of n. Call n **represented** if

```math
a=\sum_{d\in E} d,\qquad
       a\in\mathcal D(n),\quad E\subseteq\mathcal D(n)\setminus\{a\}.
                                                               \tag{1}
```

The terms on the right must be distinct. Let $\mathcal V$ consist of the represented integers no proper divisor of which is represented. Thus (1) itself need not use n as its left side. For instance $15=1+5+9$ witnesses $45\in\mathcal V$.

This is the failure of [property $P'$ on p. 619 of Benkoski and Erdős (1974)](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=3); the primitive integers here are their second sequence $v_i$ on [p. 620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). They expect convergence of the sum of the reciprocals. We obtain divergence. The [easier two-subset collision problem](primitive-divisor-sum-collisions.md) is their first sequence $u_i$. Divergence for that sequence does not prove the result here. Neither argument concerns primitive pseudoperfect numbers, for which the target divisor is required to be n. We make no priority claim.

All logarithms are natural. Put

```math
\delta=\log2,\qquad \alpha=\frac{1+\log\delta}{\delta}
                       =0.913928\ldots,\qquad \kappa=1-\alpha .
```

Write $\mathcal S$ for the odd squarefree integers.

**Theorem.** For each fixed $\epsilon>0$,

```math
(\log X)^{\alpha-\epsilon}
       \ll_\epsilon\sum_{\substack{m\le X\\m\in\mathcal V\cap\mathcal S}}\frac1m
       \le\sum_{\substack{m\le X\\m\in\mathcal V}}\frac1m
       \ll (\log X)^\alpha .                                       \tag{2}
```

In the lower bound one can further require $P^+(m)>X^{c_\epsilon}$ for a constant $c_\epsilon>0$, where $P^+$ is the largest prime factor. One can also exclude **any fixed finite set of primes** from m, with the constants then allowed to depend on this set.

We give the mechanism first. Choose a product b of k medium-sized primes so that all its divisor subset sums are distinct. For many divisors $T_i\mid b$, form random coefficients $s_i$ that are subset sums of divisors of b, just a little larger than $T_i$. We look for rough integers $q_i$ satisfying

```math
bq_0=\sum_{i=1}^L s_i q_i,\qquad
          q_0\asymp_L P,\qquad q_i\asymp P b/T_i .                    \tag{3}
```

Here L is a sufficiently large **constant**, chosen before k tends to infinity. Once the factors are pairwise coprime, (3) makes $bq_0\cdots q_L$ represented. Two problems have to be solved.

* An average count of equalities can overcount a small set of products. We use a second moment. For two coefficient rows one must control both the common factors of the minors and the angle between the rows. The divisors used in $s_i$ will include small initial pieces for the congruences and copies of initial pieces at many scales for the angle.
* Roughness costs one factor comparable to $1/\log b$ for each variable. We recover all these factors by varying the scales $P,T_1,\ldots,T_L$. We then show that passing from the represented products to the primitive ones costs at most a fixed power of k.

No distribution theorem about primes in linear forms is needed. Section 5 includes the sieve argument. The only prime estimates needed below are consequences of [Mertens's theorem with error, Theorems 2 and 4, pp. 3–4](https://arxiv.org/pdf/math/0504289#page=3):

```math
\sum_{p\le x}\frac1p=\log\log x+c+O(1/\log x),\qquad
       \prod_{p\le x}(1-1/p)^{-1}\asymp\log x.
```

### 2. The last prime and the upper bound

Call an integer dissociated if all the sums over subsets of its positive divisors are different (Erdős's property P). Let $\mathcal U$ denote the divisibility-minimal integers that are not dissociated. Write $\tau$ for the divisor count. In either $\mathcal U$ or $\mathcal V$, call m thin if $\tau(m)\le(\log P^+(m))/10$.

For either sequence we have

```math
\sum_{\substack{m\ {\rm thin}\\P^+(m)>Y}}\frac1m
                          \ll Y^{-1/2}.                               \tag{4}
```

Indeed, on $y<p=P^+(m)\le y^2$, repeated largest primes contribute at most $O((\log y)/y)$ by the Euler product and $\sum_{p>y}\sum_{a\ge2}p^{-a}\ll1/y$. Otherwise $m=pu$ and the equality reads $B_0+pB_1=0$, from the divisors without and with p. Both coefficients are nonzero. For $\mathcal U$ this follows from dissociativity on u. For $\mathcal V$, if both vanished, the side of the split containing the single target would already give (1) on u, after dividing through by p if necessary. The other part consists only of terms of one sign. Thus at most $3^{2\tau(u)}\le y^{(\log 3)/5}$ choices for p can occur for a given u allowing a thin exception. Sum at cost $1/p\le1/y$ and use $\sum_{u:\ u=u_{\le y^2}}1/u\ll\log y$, where $u_{\le z}$ is the part supported on primes up to z. Sum the resulting estimates over $y=Y,Y^2,Y^4,\ldots$.

For the rest, put $\beta=1/\delta$ and $t=(\log\beta)/\log2$. In the same interval the sum of the reciprocals is at most

```math
\left(\frac{10}{\log y}\right)^t
 \prod_{p\le y^2}\left(1+\sum_{j\ge1}\frac{(j+1)^t}{p^j}\right)
      \ll (\log y)^{\beta-t}=(\log y)^\alpha,
```

since $2^t=\beta$. Summation down from X in successive square-root steps gives the upper bound of (2). The finitely many small primes left at the bottom have finite total Euler product.

### 3. A core with many distinguishable scales

Fix a positive integer D, eventually large depending on $\epsilon$. Take k tending to infinity through multiples of D. Use a sufficiently large constant C depending on D and on any primes to be excluded. For $1\le v\le k/D$, choose D primes in the block

```math
C2^{D(v-1)}<\log p\le C2^{Dv}.
```

Number their positions in block order; the order inside a block can be arbitrary. Put $b_j=p_1\cdots p_j,\ b_0=1,\ b=b_k$. Uniformly in the choices, for fixed constants $c_1=C2^{-D}$, $c_2=C2^D$,

```math
c_1 2^j\le\log p_j\le c_2 2^j,\qquad
    \log b_j\le 2c_2 2^j,\qquad \log b\asymp 2^k .                  \tag{5}
```

For a squarefree b let

```math
Q(b)=\#\{(T,U)\in\mathcal D(b)^2:1/2\le T/U\le 2\}.
```

There is a family $\mathcal B_k$ of distinct odd squarefree, dissociated b as above with

```math
Q(b)\ll_D k2^k,\qquad
        \sum_{b\in\mathcal B_k}\frac1b
                \gg_D \left(\frac{(D\delta)^D}{D!}\right)^{k/D}.
                                                                    \tag{6}
```

To see this, independently sample each position with probability proportional to $1/p$ within its block. The block masses are
$H_v=D\delta+O(1/(C2^{D(v-1)}))$.
For C large, the chance of any repeated prime is at most
$\sum_v\binom D2/(H_v e^{C2^{D(v-1)}})<1/8$.
For distinct primes, failure of dissociativity forces a divisor $m\in\mathcal U$ whose largest prime is in some block v. Then
$\tau(m)\le2^{Dv}\le(\log P^+(m))/10$
by the choice of C. For prescribed squarefree m, the chance of containing all its primes is at most $C_3^{\omega(m)}/m$, by assigning each prime to one of the D positions in its block and using the lower bound on $H_v$. Here $\omega$ counts distinct prime factors and $C_3$ can be fixed independently of large C. For thin squarefree m the extra factor is at most a fixed power of $\log P^+(m)$. Thus (4), summed with that factor, bounds the chance of failure on distinct primes by $1/8$ for large C.

Count pairs of subsets of the k positions with comparable products, even if some primes repeat. Equal index sets contribute $2^k$. If j is the last index at which the sets differ, there are at most $2^{k+j}$ choices of the sets. Conditional on every other prime, $\log p_j$ must lie in an interval of length at most $2\log 2$, inside its block. By the prime reciprocal estimate and (5), this has probability $O_D(2^{-j})$. The expected number of comparable pairs is therefore $O_D(k2^k)$. Markov's inequality leaves positive probability satisfying all three requirements. For each squarefree product, exactly $(D!)^{k/D}$ ordered choices give that product, and $\prod_v H_v^D\asymp_D(D\delta)^k$ by the summable errors. This proves (6).

In what follows choose one labeling for each retained b. All implied constants from now on may depend on D, C and L, but not on k or the particular retained product.

### 4. Two small-ball estimates from the same divisor set

Take L large but fixed. We first specify the scales for (3). Use ordered L-tuples of divisors $T_i\mid b$ such that

* $p_k$ occurs in all $T_i$;
* each $p_j$ occurs in at least $L/3$ of the $T_i$.

If $1-\xi_L$ is the fraction of subsets of $\{1,\ldots,L\}$ of size at least $L/3$, then $\xi_L\to0$ by the elementary variance bound for a binomial variable. There are exactly $\big(2^L(1-\xi_L)\big)^{k-1}$ tuples. Put each into the cell indexed by $(\lfloor\log_2 T_i\rfloor)_{i=1}^L$. The sum of squared cell occupancies is at most $Q(b)^L$. Cauchy–Schwarz gives at least

```math
\gg 2^{kL}(1-\xi_L)^{2k} k^{-L}               \tag{7}
```

occupied cells. Keep one representative per occupied cell, then keep the largest class of common coordinatewise parities of the cell indices. This costs at most $2^L$, a constant, and two remaining tuples differ in some scale by a factor of at least two.

Fix one tuple. We construct independent random $s_i$ as follows. Choose a fixed integer $H\ge1$ large enough that $4c_2 2^{-H}\le c_1/2$. Whenever $j\ge H$ and $p_j\mid T_i$, put

```math
r_{ij}=\frac{T_i}{\gcd(T_i,b_j)},\qquad
       \mathcal A_{ij}=r_{ij}\mathcal D(b_{j-H}).
```

Each element is a divisor of b. The sum of the set is at most

```math
r_{ij} b_{j-H}^2
               \le T_i\exp(-c_1 2^j/2) .
```

Here we used $r_{ij}\le T_i/p_j$, (5), and $\sigma(a)\le a^2$. By enlarging H we have $\sum_{j\ge H}\exp(-c_1 2^j/2)<1/100$. Form the **union** $\mathcal A_i$ of these sets, counting a divisor just once, and let

```math
s_i=T_i+\sum_{d\in\mathcal A_i}\varepsilon_{id} d,\qquad
       \varepsilon_{id}\in\{0,1\}
```

with independent fair bits throughout. Consequently $T_i\le s_i\le1.01T_i$, and each $s_i$ uses distinct divisors. The construction includes the entire $\mathcal D(b_{k-H})$ in each column because $r_{ik}=1$. We take k sufficiently large compared with H.

**Residues.** For some constants $C_4,c_4>0$ independent of L,

```math
\max_a\mathbb P(s_i\equiv a\bmod m)
               \le \min(1/2,C_4m^{-c_4})\qquad(2\le m\le b^3).       \tag{8}
```

The bound $1/2$ uses the bit at 1. For the other bound choose $0\le j\le k-H$ as large as possible with $4c_2 2^j<\log m$. Bounded m can be absorbed into $C_4$. We have $2^j\gg\log m$, even at the cap, by (5). The sums on $\mathcal D(b_j)$ are distinct integers by dissociativity and they range from 0 to $\sigma(b_j)<m$. Condition on the bits outside this particular set. Each residue has conditional probability at most $2^{-2^j}$, proving (8).

**Separation at the scale of each coefficient.** Let $s'$ be an independent copy of $s=(s_1,\ldots,s_L)$ and put

```math
\rho=\max_{1\le i\le L}\frac{|s_i-s_i'|}{T_i}.
```

For constants $c_5>0$ independent of L and $C_L$ allowed to depend on L,

```math
\mathbb P(\rho\le e^{-u})\le C_L e^{-c_5Lu}
                         \quad(0\le u\le\log b).                    \tag{9}
```

For $u$ larger than a fixed constant choose the largest $H\le j\le k$ with $2c_2 2^j+\log 3\le u$. Then $2^j\gg u$. In every column containing $p_j$, the block $\mathcal A_{ij}$ has $2^{j-H}$ terms and its subset sums are distinct multiples of $r_{ij}$. Moreover

```math
r_{ij}\ge T_i/b_j\ge T_i\exp(-2c_2 2^j)
                                    \ge 3T_i e^{-u}.
```

Condition on $s'$ and on all bits outside these blocks. In each of at least $L/3$ independent columns at most one choice of the block lies in the required interval of length $2T_i e^{-u}$. This proves (9); no disjointness between different j within a column is required, since j is fixed in this argument.

**Usable rows and moment bounds.** Retain rows satisfying

```math
\sum_i s_i\equiv1\pmod2,\qquad
       \#\{i:p\nmid s_i\}\ge4\quad\text{for every prime }p.
                                                               \tag{10}
```

The parity has probability $1/2$. The chance of any failure of the second test is bounded by

```math
\binom L3\sum_{2\le m\le b^3}\min(1/2,C_4m^{-c_4})^{L-3}=o_L(1)
```

as L grows, uniformly in large k. For $p>b^3$ no $s_i$ is divisible by p. To see the uniform smallness, use a fixed sufficiently large exponent to make the series summable and bound the remaining powers by those of $1/2$. Thus (10) has probability at least $1/4$ for sufficiently large L. Each retained row $(-b,s)$ is primitive. In what follows we use the original probabilities with indicators, not a new product law conditional on (10).

For distinct rows $(-b,s),(-b,s')$ let G be the positive gcd of all their two-by-two minors. It is at most $b^3$ for large b. If the first row is primitive and $m\mid G$, the second row is a scalar multiple of the first modulo m, including for composite m: combine the minor congruences using any integral linear combination of the first row's entries equal to 1. Given s there are at most m choices of scalar, so (8) and independence give, for L sufficiently large,

```math
\begin{aligned}
   \mathbb E[G^4;\ s\ne s',\ s\text{ satisfies (10)}]
       &\le 1+\sum_{2\le m\le b^3} m^5(C_4m^{-c_4})^L\ll1,\\
   \mathbb E[\rho^{-4};\ s\ne s']&\ll1,\qquad
   \mathbb P(s=s')\le b^{-20}.
 \end{aligned}                                                       \tag{11}
```

For the second line, distinct rows have $\rho\ge1/b$; sum (9) over unit intervals of u, and apply it at $u=\log b$ for the diagonal. Increase L if needed.

Call a distinct pair fragile if deleting some two columns of the two-row matrix leaves rank less than two over $\mathbb Q$. Its probability is $O_L(b^{-c_6})$ for some $c_6>0$. If column 0 survives, the other $L-2$ entries must agree. If column 0 is removed, one surviving pair of entries fixes the proportionality and the other $L-2$ entries of the second row are prescribed. In each case apply (8) with modulus $b^3$ to the prescribed entries. In particular (11) and Hölder give

```math
\begin{aligned}
   \mathbb E[G/\rho;\ s\ne s',\ s\text{ satisfies (10)}]&\ll 1,\\
   \mathbb E[G/\rho;\ \text{fragile},\ s\text{ satisfies (10)}]
                                      &\ll b^{-c_6/2}.
 \end{aligned}                                                       \tag{12}
```

### 5. A uniform sieve for the one- and two-row systems

Put $d=L+1$, $b^{10}\le P\le b^{11}$, and $X_i=Pb/T_i$ for $1\le i\le L$. Use integer points in the box

```math
LP\le q_0\le1.05LP,\qquad X_i\le q_i\le1.01X_i,
     \qquad V=P\prod_{i=1}^L X_i .
```

Thus the volume is a positive constant depending on L times V. We will require all coordinates to be rough, meaning divisible by no prime at most $z=b^{1/S}$ for a sufficiently large fixed S depending on L.

For a retained s the number of rough solutions of (3) in the box is

```math
\asymp_L \frac{V}{bP(\log b)^d}.                  \tag{13}
```

For two distinct retained rows, when they are not fragile, the number of common rough solutions is at most

```math
\ll_L \frac{V}{b^2P^2}\frac{G}{\rho}\,
                    \frac{(\log\log b)^d}{(\log b)^d}.              \tag{14}
```

For fragile pairs the same bound with the **entire logarithmic fraction omitted** holds without sieving. Here the estimates are uniform over the box shapes and over all the admissible rows.

**Projection and congruence counts.** For one row solve for $q_0$. Every choice of the other coordinates in their intervals gives a rational value of $q_0$ in its interval, since $1.01^2<1.05$. We need just its integrality. For two rows solve for $q_0,q_j$ with $|s_j-s_j'|/T_j=\rho$, dropping their interval restrictions for the upper bound. In each case let r be the number of rows, $\Delta$ the absolute determinant in the solved columns, and g the gcd of the maximal minors. Thus

```math
(\Delta,g)=(b,1)\quad\text{or}\quad
                 (b|s_j-s_j'|,G).
```

In particular $1\le\Delta\ll b^2$. Let $\Lambda\subset\mathbb Z^d$ be the exact integral kernel. Its projection onto the remaining coordinates is one-to-one, with image a sublattice of index $\Delta/g$ containing $\Delta\mathbb Z^{d-r}$. Indeed the lattice generated by the solved columns has index $\Delta$ in $\mathbb Z^r$, while that generated by all columns has index g by Smith normal form. The free coordinates map onto the quotient of the latter by the former, and their kernel is precisely the projected lattice.

Write W for the volume of the free rectangle. Its unsieved main term $M=Wg/\Delta$ equals, up to positive constants depending only on L,

```math
V/(bP)\quad\text{or}\quad
                   V G/(b^2P^2\rho)
```

respectively, using $X_jT_j=Pb$. For a prime p let $g_p$ be the fraction of $\Lambda/p\Lambda$ on which some coordinate vanishes modulo p. For squarefree m let $g(m)=\prod_{p\mid m}g_p$. The number of points of the projected lattice in the free rectangle for which $m\mid\prod_{i=0}^L q_i$ is

```math
M g(m)\left(1+O_L(m\Delta/P)\right),
                  \qquad m\le b .                                  \tag{15}
```

In fact the Chinese remainder theorem on the free abelian group $\Lambda$ gives precisely this fraction $g(m)$ of the residue classes modulo $m\Lambda$. Projection identifies them with unions of classes modulo $m\Delta\mathbb Z^{d-r}$, since the latter grid lies in the projection of $m\Lambda$. Every grid class has the same volume main term with the indicated relative error, by counting separately in each interval of length at least $P/100$. This proves (15), including at primes dividing the determinant. Taking $m=1$ already proves the claimed unsieved bound.

**Local densities.** For a single row its reduction is nonzero at every prime. For a nonfragile pair, for each deletion of two columns choose a nonzero remaining determinant of size two. Let F be the absolute product of the chosen determinants; $1\le F\le b^{O_L(1)}$. Ignore the primes dividing F for the upper bound. Outside them the pair has rank two even after deleting any two columns. A single row has the analogous rank-one property everywhere by (10); in that case put $F=1$.

At all primes used, $\Lambda/p\Lambda$ is the full kernel over $\mathbb F_p$ by rank (the integral kernel is saturated). Projection onto any two coordinates is surjective. Thus

```math
d/p-\binom d2/p^2\le g_p\le d/p
```

by the first two inclusion-exclusion bounds. In the one-row case $g_p<1$ for every prime. At 2 the all-ones vector works by (10) and oddness of b. At an odd prime one can assign the nonzero summands in the row relation to pairs $1,-1$ and, if necessary, one triple $1,1,-2$; divide by the respective nonzero coefficients, and give every remaining coordinate value 1. In the two-row case we can additionally ignore all primes $p\le 2d$ for an upper bound.

Consequently, over the primes used up to z the product of $1-g_p$ is $\asymp_L(\log z)^{-d}$ for one row, and $\ll_L(\log z)^{-d}(\log\log b)^d$ for two rows. Indeed the omitted factors cost at most a constant times $\prod_{p\mid F}(1-1/p)^{-d}$. The primes up to $\log b$ cost $O_L((\log\log b)^d)$ by Mertens; the rest cost $O_L(1)$ since $\log F=O_L(\log b)$.

**Sieve justification.** Split the used primes $p\le z$ into blocks

```math
z^{2^{-j-1}}<p\le z^{2^{-j}},\qquad j=0,1,\ldots
```

ignoring empty blocks. In every block $\sum g_p=O_L(1)$ by Mertens, and $v_j=\prod(1-g_p)\gg_L1$ there. The latter uses the union bound for large p and the positive local factor, at least $p^{-d}$, for each remaining small prime.

Let $N_j$ count primes of the block dividing the coordinate product. For a large fixed integer R and $r_j=2(R+j)$ put

```math
U_j=\sum_{a=0}^{r_j}(-1)^a\binom{N_j}a,\qquad
       V_j=\binom{N_j}{r_j+1}.
```

The binomial identity for alternating partial sums gives
$0\le U_j-\mathbf 1_{N_j=0}\le V_j$.
Consequently upper and lower bounds for the sieve indicator are

```math
\prod_j U_j,\qquad
              \prod_j U_j-\sum_j V_j\prod_{i\ne j}U_i
```

respectively, by telescoping.

In a model with independent Bernoulli events of probabilities $g_p$, we have
$v_j\le\mathbb E U_j\le v_j+\mathbb E V_j$
and
$\mathbb E V_j\le C_L^{r_j+1}/(r_j+1)!$.
Choose R depending only on L so that $\sum_j\mathbb E V_j/v_j<1/4$. Independence across blocks shows that the upper model expectation is at most $e^{1/4}\prod v_j$, and the lower at least $(3/4)\prod v_j$.

Each expanded bound is a linear combination of the tests $m\mid\prod_i q_i$ with coefficients of absolute value at most one: the chosen primes uniquely determine their block counts, and a correction term has exactly one block at its extra count. All m are squarefree and at most $z^S=b$ on taking

```math
S=\sum_{j\ge0}(2(R+j)+1)2^{-j}=4R+6 .
```

For either bound, (15) therefore gives M times the corresponding model expectation with total additive error

```math
O_L\left(M\Delta b^2/P\right)=O_L(Mb^{-6}).
```

Since the used-prime product is bounded below by a positive constant times $(\log b)^{-d}$, the error is negligible. As $\log z=(\log b)/S$, this proves (13) and (14).

### 6. Distinct products from the second moment

For each integer point q of the original box, let $Z(q)$ be zero unless the point is rough; otherwise it is the probability over the independent row choices in §4 that (10) and (3) both hold. By (13),

```math
\sum_q Z(q)\gg\frac{V}{bP(\log b)^d}.
```

To sum the squares, take two independent rows. For distinct nonfragile pairs use (14) and the first bound in (12). For fragile pairs the unsieved bound suffices by the second bound in (12). On the diagonal we use (11) and the unsieved one-row bound: $b^{-20}V/(bP)$ is negligible since $bP\le b^{12}$. Hence

```math
\sum_q Z(q)^2\ll
          \frac{V}{b^2P^2}\,\frac{(\log\log b)^d}{(\log b)^d}.
```

Cauchy–Schwarz now gives

```math
\#\{q:Z(q)>0\}\gg
                  \frac{V}{(\log b)^d(\log\log b)^d}.                \tag{16}
```

This counts points, not equations or representations with multiplicity.

We can require the $q_i$ to be squarefree, mutually coprime and coprime to b. Indeed, among rough points of the **whole box** those failing one of these conditions number

```math
\ll_L V\left(\sum_{p>z}p^{-2}+
                           \sum_{\substack{p\mid b\\p>z}}p^{-1}\right)
                       \ll_L V(1+k)/z .
```

For a divisibility condition on a coordinate use the total count of multiples from 1 through its upper endpoint, not a short-interval estimate. The resulting loss is negligible in (16) since $z=b^{1/S}$ and $k\asymp\log\log b$. Thus $N=b\prod_{i=0}^L q_i$ is odd and squarefree. In (3) the terms on the right, when expanded, are divisors of N and pairwise different: different columns carry coprime private factors $q_i>1$, and each column uses each divisor of b at most once. They differ also from the left-hand divisor $bq_0$. So (1) holds.

Use the tuples from (7) and all powers of two P in $[b^{10},b^{11}]$. The latter give $\gg\log b$ choices with disjoint $q_0$ intervals. For each P, different retained tuples have disjoint boxes because of the factor-two separation in at least one $T_i$. Each point contributes at least a constant times $1/(bV)$ in reciprocal weight. Since $\log b\asymp 2^k$ and $d=L+1$, the total for this b, before identifying products, is at least

```math
\gg \frac1b\,
         \frac{2^{kL}(1-\xi_L)^{2k}\, k^{-L}\,\log b}
              {(\log b)^{L+1}(\log\log b)^{L+1}}
   \gg \frac{(1-\xi_L)^{2k}}{b\,k^{2L+1}} .                           \tag{17}
```

In particular it is necessary here to vary P as well as the divisors.

There are constants $a_0,A_0>0$ independent of k with

```math
N\le\exp(A_0 2^k),\qquad
       p\mid \prod_{i=0}^L q_i\ \Longrightarrow\
                       \log p> a_0 2^k.                              \tag{18}
```

These follow from (5), the box sizes and the roughness threshold. Therefore any fixed N has at most $A_0/a_0$ primes that could belong to the q coordinates; all others must belong to b. Assignment of these few large primes to b or the ordered coordinates has bounded multiplicity. For each assignment b and the tuple q are fixed and the boxes were disjoint. Hence we may sum (17) over (6), retaining up to a constant the following reciprocal mass of **distinct** represented odd squarefree products:

```math
\gg k^{-2L-1}(1-\xi_L)^{2k}
                          \left(\frac{(D\delta)^D}{D!}\right)^{k/D}.
                                                                    \tag{19}
```

### 7. Taking divisibility-minimal witnesses

For every N just constructed, a divisor $m\in\mathcal V$ exists by minimality. Every such m uses at least one prime from a q coordinate because b is dissociated. Hence $P^+(m)>\exp(a_0 2^k)$. In particular, by (4), the entire reciprocal mass of products N having even one thin such divisor is at most

```math
O\left(e^{-a_0 2^k/2}
                     \sum_{u\le\exp(A_0 2^k)}\frac1u\right)
                         \ll 2^k e^{-a_0 2^k/2},
```

negligible compared with (19). Delete these products.

For any remaining primitive witness m, squarefreeness gives

```math
2^{\omega(m)}=\tau(m)>\tfrac1{10}\log P^+(m)>
                      (a_0/10)2^k .
```

But N has at most $k+A_0/a_0$ prime factors. Thus $N/m$ has at most a fixed number J of prime factors. For any given m the reciprocal sum of the possible cofactors is at most

```math
\sum_{i=0}^J\frac1{i!}
                  \left(\sum_{p\le\exp(A_0 2^k)}\frac1p\right)^i
                            \ll (1+k)^J .
```

This is the passage from many represented integers to many primitive ones. It does **not** assert that N itself is primitive.

Choose k maximal among multiples of D with $A_0 2^k\le\log X$. Then $\log X\asymp 2^k$ and $P^+(m)>X^{a_0/(2^D A_0)}$. By (19) and the cofactor estimate, the logarithm of the reciprocal sum of the primitive witnesses is at least

```math
k\left(\log(D\delta)-\frac{\log D!}{D}
                             +2\log(1-\xi_L)\right)-O(\log k).
```

As D grows the first two terms in parentheses tend to $1+\log\delta=\alpha\log2$. Choose D large, then C, H and finally L large, all **fixed** in this order before letting k grow. In particular all lower bounds on L in §4 can be met while making $2|\log(1-\xi_L)|$ arbitrarily small. This proves (2) with the stated refinements. Avoidance of a prescribed finite set of primes follows from the initial choice of C and (18).

The divergence thus occurs even when the displayed representations on the auxiliary products use divisors much smaller than those products. Nothing here forces a representation of an integer by its own proper divisors. This distinction is essential for comparing the conclusion with the primitive pseudoperfect question.
