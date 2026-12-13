# Power towers that still separate their last inputs
## A lower tail for mixed iterates of orders, Fibonacci ranks and arithmetic functions

*Research draft for internal review. No claim of priority or external verification.*

### 1. A common exceptional set

Let $`X`$ tend to infinity, $`L=\log X,\ T=\log L`$, and $`P^+(1)=1`$. All logarithms are natural unless a base is displayed. Fix $`0<\eta<1`$. For $`y\ge5`$ consider these operations on positive integers:

* Euler's $`\varphi`$, Carmichael's $`\lambda`$, and Dedekind's $`\psi(n)=n\prod_{p\mid n}(1+1/p)`$;
* the Fibonacci rank $`z(n)=\min\{j\ge1:n\mid F_j\}`$ and the Pisano period $`\Pi(n)`$, with $`\Pi(1)=1`$;
* for **every** integer $`2\le a\le y^{1-\eta}`$, the order $`O_a(n)`$ of $`a`$ modulo the largest divisor of $`n`$ coprime to $`a`$, with order one modulo one.

Here $`F_0=0,F_1=1`$ and $`F_{j+2}=F_{j+1}+F_j`$. A word applies operations in the written order and may be empty. Its letters, including the bases in the third item, need not agree from one step to the next.

**Theorem 1.** For every $`0<\epsilon<1/2`$ there is $`c=c(\epsilon,\eta)>0`$ such that, for all sufficiently large $`X`$, uniformly for $`5\le y\le X`$, the proportion for which

```math
          P^+(W(n))\le y
        \quad\text{for at least one word of length at most }cT \tag{1}
```

is at most

```math
                  \exp\!\left(-\frac{L^{1-\epsilon}}{\log y}\right)
                    \qquad\text{if }\log y\le L^{1-2\epsilon}.         \tag{2}
```

For larger $`y`$ use the quantitative version (10) below instead. The proportion can be taken either over integers $`n\le X`$ or over primes $`n\le X`$, with denominators $`\lfloor X\rfloor`$ and $`\pi(X)`$ respectively. In particular for any fixed $`0\le\alpha<1`$, and any $`0<\epsilon<1-\alpha`$, with $`y=\max(5,\exp(L^\alpha))`$ the bound can be taken to be

```math
                   \exp(-L^{\,1-\alpha-\epsilon})                     \tag{3}
```

with a suitable $`c>0`$.

**Corollary 2.** Fix $`0\le\alpha<1`$ and take $`y`$ as in (3). For each integer $`h=h(X)\ge0`$ with $`h=o(T)`$, the proportion of **integers** in (1) with cutoff $`h`$ is

```math
                   \exp\{-L^{\,1-\alpha+o(1)}\}.                      \tag{4}
```

The same formula holds for **any one** word of length at most $`h`$, even if selected as a function of the input. At $`\alpha=0`$ the formula also holds on primes. This asserts an exponent on the logarithmic scale, not an equivalent for the probability. For fixed $`\alpha>0`$ no matching lower bound on primes is asserted.

The common set permits a statement about a very different iteration. Put $`f_a(t)=a^t`$ for positive integers $`t`$.

**Corollary 3 (varying towers).** Under (3), except on the same exceptional proportion, for **every** list $`a_1,\ldots,a_k`$ from $`[2,y^{1-\eta}]`$ of length $`k\le cT`$, the function

```math
               u\longmapsto f_{a_1}\circ\cdots\circ f_{a_k}(u)\pmod n  \tag{5}
```

is injective on every interval of $`\lfloor y\rfloor`$ consecutive positive integers. In particular the truncations at adjacent heights $`k,k+1`$ differ, for every infinite list from that range. The assertion for an empty range of bases is understood as vacuous. With $`y=\exp(L^\alpha)`$, $`0<\alpha<1`$, this includes all bases up to $`\exp((1-\eta)L^\alpha)`$ at once.

For comparison, for every modulus $`n`$ and every list of bases at least two, (5) is constant on the positive integers when $`k\ge\mathcal L(n)+1`$, where $`\mathcal L`$ is the number of iterations of $`\lambda`$ to reach one. Thus any independent upper estimate for $`\mathcal L`$ also gives an upper estimate for the end of this separation. No upper estimate of order $`T`$ is used in this note.

The constant-base level and iterated orders are studied in [Hittmeir, Lemma 4.1, Definition 4.2 and §5](https://arxiv.org/pdf/1707.04919#page=6). For the two separate Fibonacci dynamics see [FitzGibbons, Miller and Verga, Theorems 1.3–1.5 and Lemmas 2.1–2.9](https://arxiv.org/pdf/2309.14501#page=1) and the account of the Pisano fixed points and termination in [Benfield and Lippard, Theorems 1.1–1.2](https://arxiv.org/pdf/2404.08194#page=1). In particular with $`y=5`$, neither individual trajectory reaches a fixed point by $`cT`$ steps outside (2). The bound on how many adjacent tower heights are distinct does not directly answer the factoring question in Hittmeir's Problem 4.3.

Here is the mechanism. Except at a power-sparse set of primes, **every** operation propagates a positive fraction of the logarithm of each large input prime to a set of distinct child primes, all dividing one of the two neighbors of the parent. For a short trajectory to end smooth, all those children must fail at the next depth. Expanding an exponential weight gives a part carried by single paths and a genuinely quadratic remainder. It is important not to bound the first part one edge at a time.

### 2. Large products of child primes

Write $`\operatorname{rad}(d)=\prod_{q\mid d}q`$ over primes. There exist a set $`E=E_\eta`$ of primes, $`\rho=\eta/16`$, and $`\delta>0`$ such that

```math
             \sum_{p\in E}p^{-1+\delta}<\infty                         \tag{6}
```

and the following holds. Whenever $`p>y,\ p\notin E,\ p\mid n`$, for every allowed operation $`f`$ there is a sign $`\sigma\in\{-1,1\}`$ such that

```math
           \prod_{\substack{q>5\ {\rm prime}\\ q\mid p-\sigma\\
                                   q\mid f(n)}}q\ \ge\ p^\rho .       \tag{7}
```

The set E is independent of $`y`$ and X.

For a proof take a dyadic interval $`P<p\le2P`$. Exclude primes for which $`z(p)<p^{\eta/4}`$ or $`\operatorname{ord}_p(a)<p^{\eta/4}`$ for some $`2\le a\le p^{1-\eta}`$. Such primes divide

```math
   \prod_{j\le(2P)^{\eta/4}}
       \left(F_j\prod_{2\le a\le(2P)^{1-\eta}}(a^j-1)\right).
```

Its logarithm is $`O_\eta(P^{1-\eta/2}\log(2P))`$ since $`F_j\le2^j`$. This bounds the number of excluded primes by $`O_\eta(P^{1-\eta/2})`$. Next exclude primes for which $`d/\operatorname{rad}(d)>p^{\eta/8}`$ with $`d=p-1`$ or $`p+1`$. Such a $`d`$ is divisible by $`b^2`$ for some $`b>P^{\eta/16}`$, taking half the exponents rounded down. Counting multiples of each square up to $`2P+1`$ costs $`O_\eta(P^{1-\eta/16})`$. Thus (6) follows, for instance with $`\delta=\eta/32`$, also excluding finitely many small primes.

If $`p>5`$, the matrix $`Q=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)`$ has two distinct nonzero eigenvalues over $`\mathbb F_{p^2}`$. The order of their ratio is $`z(p)`$: for $`j\ge1`$, $`Q^j`$ has off-diagonal entries $`F_j`$ and diagonal difference $`F_j`$, so is scalar precisely for $`p\mid F_j`$. Frobenius fixes the ratio or inverts it, according as 5 is or is not a square modulo p. Consequently $`z(p)\mid p-1`$ or $`z(p)\mid p+1`$, and $`z(p)`$ divides both $`z(n)`$ and $`\Pi(n)`$ for $`p\mid n`$. The latter uses that the period is the order of $`Q`$: fixing the initial state also fixes its next state, a second basis vector.

The other operations propagate $`p-1`$, $`p+1`$, or $`\operatorname{ord}_p(a)\mid p-1`$, by their definitions and reduction to p. In the order case $`a<p`$, so the p-part has not been removed. These propagated divisors have size at least $`p^{\eta/4}`$ for large nonexceptional p. Taking radicals loses a factor at most $`p^{\eta/8}`$; deleting $`2,3,5`$ loses at most 30. This proves (7). Every child in (7) is smaller than p, because both neighbors are even.

### 3. The cost of a short path

For nonnegative functions on the primes $`5<p\le X`$ set

```math
 \|f\|=\sum_{5<p\le X} f(p)/p,\qquad
 (Af)(p)=\sum_{\sigma=\pm1}\ \sum_{\substack{q>5\\q\mid p-\sigma}} f(q),
```

with q always prime. We shall use

```math
 \|A^j f\|\le C(1+T)L^\theta(C/\theta)^j\|f\|
                  \quad(0<\theta\le1/4,\ j\ge0).                     \tag{8}
```

The bound is elementary. It refines the signed-difference summation of [A nearly linear bound for Pratt trees, §3](a-nearly-linear-bound-for-pratt-trees.md) for short paths and keeps both signs. We supply the details to separate the result from any further height bounds. For background on ordinary one-sign prime chains see [Ford, Konyagin and Luca, §§1.2–1.3](https://arxiv.org/pdf/0904.0473#page=2).

For $`k=1,2`$, take k positive-slope integral linear forms with distinct roots over the rationals, and let $`\Delta`$ be the absolute product of their slopes and all pair determinants. On $`e^R\le m<e^{2R}`$ the harmonic weight of m where all the forms are primes exceeding $`e^{R/1000}`$ is

```math
         \ll R^{1-k}(\Delta/\varphi(\Delta))^k \quad(R\ge1/2).
```

Indeed, sieve by primes $`2k<p\le e^{R/1000}`$ outside $`\Delta`$; write $`I_p`$ for the k forbidden classes. Put $`Z=e^{R/10}`$ and use the square of

```math
 \frac{\sum_{d\le Z}\prod_{p\mid d}\frac{k/p-I_p}{1-k/p}}
      {\sum_{d\le Z}\prod_{p\mid d}\frac{k}{p-k}},
```

where $`I_p`$ is used as an indicator and d is squarefree on these primes. This is one on the survivors and has square mean the inverse denominator under uniform independent residues, by orthogonality. The denominator is $`\gg(R\varphi(\Delta)/\Delta)^k`$ by the elementary Mertens bounds: the full product puts mean log divisor at most $`kR/1000+O(1)`$ on d, so truncation retains at least half its mass for large R. In the unsquared expression the coefficient of $`\prod_{p\mid l}I_p`$ has modulus at most one: in the denominator take all complementary divisors up to $`Z/l`$ coprime to l and their products with all divisors of l. After squaring, at most $`Z^2`$ terms appear before collection, each with at most $`Z^2`$ residue classes. Thus harmonic discrepancy is $`O(Z^4e^{-R})`$, enough. Bounded R needs no sieve.

Read paths in increasing order, starting at a fixed q. An edge $`q\mapsto mq+\sigma`$ has m even, at least two, and $`q/(mq+\sigma)\le2/m`$. Group m by $`u=\lfloor\log_2\log m\rfloor`$, where the inner log is natural and the outer is base 2. In a given group the sum of $`1/m`$ is bounded absolutely, uniformly in q, by the one-form bound. For a consecutive drop $`u>v`$, the two steps together cost $`O(2^{v-u})`$. Indeed fix the second multiplier n and signs and apply the two-form estimate in m to $`qm+\sigma,n(qm+\sigma)+\sigma'`$. The bad primes divide $`q n(n\sigma+\sigma')`$, up to sign. Here $`n\sigma+\sigma'\ne0`$. The harmonic sum in n of the squared bad-prime ratios is $`O(2^v)`$, by Cauchy–Schwarz and $`\sum_{d\le Y}(d/\varphi(d))^4\ll Y`$ applied also to $`n\pm1`$. This mean bound follows on expanding the Euler product: each prime has an extra term $`O(1/p)`$ and divides a proportion at most $`1/p`$.

If total downward variation of a profile is D, take disjoint drops of one parity totaling at least $`D/2`$. Summing paths gives a bound $`C^j2^{-D/2}`$ for that profile with both signs and the factors two included. Total upward variation U is at most $`D+J`$, where $`J\le \log_2 L+O(1)`$ is the available range. Use

```math
         2^{-D/2}\le 2^{\theta J}
                2^{-\theta U-(1/2-\theta)D}.
```

The first group costs $`O(1+T)`$ choices; the remaining differences have a summable two-sided geometric weight of total $`O(1/\theta)`$ each. This proves (8), including paths ordered by their terminal prime after interchanging the sums.

### 4. Propagating the exponential weight

Define $`B_0`$ to consist of the primes $`5<p\le X`$ in E or at most y. Given $`B_i`$, let $`B_{i+1}`$ contain $`B_0`$ and exactly those additional primes having a set of **distinct** children in $`B_i`$ as in (7), for some common sign and with product at least $`p^\rho`$. The sets are increasing. If (1) occurs with length at most h, every prime $`p>5`$ dividing n belongs to $`B_h`$: argue one step at a time by (7). Only descendants of the original primes are traced, all at most X. This works even if the intervening integers exceed X.

For $`0<t\le\min(\delta/2,1/\log y)`$ define

```math
 w_i(p)={\bf1}_{p\in B_i}(p^{t\rho^i}-1),\qquad
 b(p)={\bf1}_{p\in B_0}(p^t-1).
```

Then $`\|b\|\le C_\eta t\log y`$, by (6) and $`\sum_{p\le y}(\log p)/p\ll\log y`$. By multiplying the child contributions we obtain the pointwise inequality

```math
 w_{i+1}\le b+A w_i+R(w_i),\qquad
 R(f)(p)=\sum_{\sigma=\pm1}
   \sum_{\substack{D\subset\{q>5:q\mid p-\sigma\}\\|D|\ge2}}
                  \prod_{q\in D}f(q).
```

For $`d=\prod_{q\in D}q`$ the total reciprocal mass of $`5<p\le X`$ with $`p\equiv\sigma\bmod d`$ is $`O((1+T)/\varphi(d))`$, by the above one-form estimate in the multiplier, since $`p=md+\sigma,\ m\ge2`$. Thus

```math
   \|R(f)\|\le C(1+T)\sum_{\ell\ge2}\frac{(2\|f\|)^\ell}{\ell!}
             \ll(1+T)\|f\|^2 \quad(\|f\|\le1).                       \tag{9}
```

Here $`1/\varphi(d)\le2^{|D|}/d`$; the factorial is the cost reversal from ordered distinct primes to sets. No hypothesis on correlations between different children is used.

Take $`F=C(1+T)L^\theta(C/\theta)^h`$ large enough to bound $`\sum_{j=0}^h\|A^j\|`$ by (8), and put $`t=c_\eta/[(1+T)F^2\log y]`$ for a sufficiently small constant $`c_\eta>0`$. Iterating the pointwise inequality and using positivity proves by induction that

```math
       \|w_i\|\le 2F C_\eta t\log y\le1 \qquad (0\le i\le h).
```

Indeed the next upper bound after summing the powers of A is at most $`F[C_\eta t\log y+C(1+T)(2F C_\eta t\log y)^2]`$, no larger than the claimed one. Treating every single edge using the one-form estimate instead of (8) would have lost a factor of order $`(1+T)^h`$.

Write $`\tau=t\rho^h`$. For integers in (1), use the Rankin bound with exponent $`1-\tau`$ and allow arbitrary powers of all the primes in $`B_h\cup\{2,3,5\}`$. Their counting function is at most

```math
 X^{1-\tau}\prod_{p\in B_h\cup\{2,3,5\}}(1-p^{-1+\tau})^{-1}
       \le X^{1-\tau}\exp(O(1+T)),
```

since the linear term costs at most $`\sum_{p\le X}1/p+\|w_h\|+O(1)`$ and $`\tau\le1/4`$. The same count divided by $`\pi(X)\gg X/L`$ bounds the prime proportion. For either proportion this gives, with positive constants depending only on $`\eta`$,

```math
 \exp\!\left(C(1+T)-
 \frac{c\,L^{1-2\theta}}{(1+T)^3\log y}\left(\frac{\theta}{C}\right)^{2h}
           \right) \qquad(0<\theta\le1/4).                           \tag{10}
```

For (2) choose $`\theta=\epsilon/8`$, then $`h\le c(\epsilon,\eta)T`$ so small that the negative term dominates $`L^{1-\epsilon/2}/\log y`$ for large X. The same argument with $`\epsilon`$ replaced by a smaller positive number proves (3).

### 5. Sharpness of the exponent

Every operation in §1 preserves the class of y-smooth integers for $`y\ge5`$. This is clear for the orders and the three classical functions, since $`p+1`$ for odd p has no prime factors larger than p, and $`2+1=3`$. For Fibonacci, $`\Pi(p^a)\mid p^{a-1}\Pi(p)`$ follows by successively taking p-th powers of a matrix congruent to the identity. For $`p>5`$, the eigenvalues are units of $`\mathbb F_{p^2}`$, so $`\Pi(p)\mid p^2-1`$; for $`2,3,5`$ the periods are $`3,8,20`$, by direct multiplication. For composite moduli use least common multiples and $`z(n)\mid\Pi(n)`$.

Consequently all y-smooth integers are in the exceptional set even for one prescribed word. For fixed $`0<\alpha<1`$, put $`m=\lceil L/\log y\rceil,\ Y=e^{L/m}`$. A product of m distinct primes at most $`Y\le y`$ is admissible and at most X. For large X there are at least

```math
       \binom{\pi(Y)}{m}\ge(\pi(Y)/m)^m
                      \ge X\exp(-O(m\log L))
```

such integers. At $`\alpha=0`$, it suffices to take the integer 1 or the prime 2. Combining with (3) for every fixed positive loss proves (4).

### 6. The tower consequence

For positive u and v, if $`a^u\equiv a^v\bmod n`$, then $`O_a(n)\mid u-v`$, by reduction to the part coprime to a. Therefore equality in (5) implies

```math
               O_{a_k}\circ\cdots\circ O_{a_1}(n)\mid u-v .
```

Outside (1) the divisor on the left has a prime factor greater than y. This proves injectivity and, by taking $`u=1,v=a_{k+1}`$, the assertion on adjacent heights.

Finally put $`n_i=\lambda^i(n)`$ and $`l=\mathcal L(n)`$. Every prime exponent in $`n_i`$ is at most $`2(l-i)`$ for $`i<l`$, since under $`\lambda`$ an exponent can decrease by at most two, including at 2. Starting with the vacuous congruence modulo $`n_l=1`$, work from $`i=l-1`$ down to zero. When the entire list has $`k\ge l+1`$ bases in total, the two exponents above base $`a_{i+1}`$ are congruent modulo $`n_{i+1}`$ and are each at least $`2^{k-i-1}\ge2(l-i)`$. At each prime power in $`n_i`$ the outputs are therefore congruent, either by the unit group exponent or by both vanishing. This proves the asserted deterministic upper bound for arbitrary lists. $`\square`$
