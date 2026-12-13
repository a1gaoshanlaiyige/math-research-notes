# The reciprocal sum of primitive divisor-sum collisions diverges
## Erdős's property P, the first witness and a totient analogue

> **导读**　这里相等的是两组不同正约数的和，和本身不预先指定。把由整除关系定义的极小反例按倒数加权，和不仅发散，而且仅取奇无平方因子数就能达到相同的对数指数。第 2–4 节可独立读作对 Erdős 1970 年式 (34) 的否定回答；不涉及要求一边只有一个约数的版本，也不声称优先权。本文为研究稿，未经同行评议。

For a positive integer n let $\mathcal D(n)$ denote its set of positive divisors. In the first instance the question is whether two distinct subsets of $\mathcal D(n)$ have the same sum. The integer is a **primitive collision** if there is such an equality but no proper divisor of n has one. For example 45 is primitive, by $15=1+5+9$ and inspection of its proper divisors.

In [Erdős (1970), §3, pp. 130–132](https://www.renyi.hu/~p_erdos/1970-21.pdf#page=8) the absence of a collision is called property P. His Theorem 2 proves positive natural density for P. His proposed inequality [(34), p. 131](https://www.renyi.hu/~p_erdos/1970-21.pdf#page=9) asks for a stronger summability property of the primitive exceptions. [Benkoski and Erdős (1974), p. 620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4) explicitly expect convergence for their sequence $u_i$. We obtain divergence, even using only odd squarefree exceptions.

This is the [A119425](https://oeis.org/A119425) question, also noted alongside [problem 469](https://www.erdosproblems.com/469). It is **not** the main primitive pseudoperfect-number question on that page. Here the common sum is unrestricted, and either side can contain many divisors. Nor do we settle the second sequence $v_i$ of Benkoski and Erdős, where one side must be a single divisor. We make no claim of priority.

### 1. Results

Take either of the two weights

```math
f(d)=d\quad\text{or}\quad f(d)=\varphi(d).
```

A collision now means equality of sums of f over distinct subsets of $\mathcal D(n)$, or equivalently

```math
\sum_{d\mid n}\varepsilon_d f(d)=0,\qquad
    \varepsilon_d\in\{-1,0,1\},\quad\text{not all zero}.
```

Let $\mathcal M_f$ be the primitive collisions for this weight and $\mathcal S$ the odd squarefree integers. All logarithms are natural. Put

```math
\beta=\frac1{\log2},\quad
  \kappa=1-\frac{1+\log\log2}{\log2}=0.086071\ldots,\qquad
  \alpha=1-\kappa=\beta(1-\log\beta).
```

**Theorem 1.** Both sums below have order $(\log X)^{\alpha+o(1)}$ in the logarithmic-exponent sense. More precisely,

```math
(\log X)^{\alpha-o(1)}
 \ \le\ \sum_{\substack{m\le X\\m\in\mathcal M_f\cap\mathcal S}}\frac1m
 \ \le\ \sum_{\substack{m\le X\\m\in\mathcal M_f}}\frac1m
 \ \ll\ (\log X)^\alpha.                                           \tag{1}
```

In particular convergence in (34) fails. So does the corresponding expectation of bounds $O_k(X/(\log X)^k)$ on the counting function for every k, since even one such bound with $k>1$ would imply convergence by partial summation.

**Theorem 2.** Define $R_f(n)$ as the smallest possible largest prime dividing a divisor used with nonzero coefficient in a collision, and put $R_f(n)=\infty$ if there is none. Equivalently,

```math
R_f(n)=\min_{\substack{m\mid n\\ m\in\mathcal M_f}} P^+(m),
```

where $P^+(m)$ is the largest prime factor. Indeed the least common multiple of the participating divisors carries the collision and is divisible by a primitive one. The cutoff is on **prime factors**, not the sizes of the divisors or of the sum.

Use natural density either on all integers or relative to $\mathcal S$; write $\mathbb P$ for either convention. All the following densities exist, and

```math
\begin{gathered}
                0<\mathbb P(R_f<\infty)<1,\\
 (\log y)^{-\kappa-o(1)}
 \ \le\ \mathbb P(y<R_f\le y^2)
 \ \le\ \mathbb P(y<R_f<\infty)
 \ \ll\ (\log y)^{-\kappa}.                                        \tag{2}
 \end{gathered}
```

Here first one takes natural density with **fixed** y, and only then lets y tend to infinity.

The constant is the one occurring in the multiplication-table problem; compare [Ford, p. 2](https://arxiv.org/pdf/math/0401223#page=2). No multiplication-table estimate is used. Our ingredients are the last-prime argument of Erdős, an elementary moment estimate and a deterministic arrangement of prime factors. The key to divergence is to force a collision very late **without paying for many irrelevant prime factors** when passing to a primitive divisor. Sections 2–4 alone prove divergence and the lower bound of (1).

### 2. Sparse primitive exceptions have tiny reciprocal mass

We use [Mertens's prime reciprocal theorem](https://arxiv.org/pdf/math/0504289#page=3) in the form

```math
\sum_{p\le x}\frac1p=\log\log x+c+o(1).
```

In particular $\prod_{p\le x}(1-1/p)^{-1}\asymp\log x$, by taking logarithms. Write $\tau$ for the number of divisors. Fix $\eta=1/10$ and call $m\in\mathcal M_f$ thin if

```math
\tau(m)\le\eta\log P^+(m).
```

We claim, for large y,

```math
\sum_{\substack{m\in\mathcal M_f\ {\rm thin}\\
                            y<P^+(m)\le y^2}}\frac1m
                         \ll y^{-1/2}.                             \tag{3}
```

Write $m=p^a u$ with $p=P^+(m)$ and $p\nmid u$. The terms with $a\ge2$, even without any collision restriction, contribute at most

```math
\prod_{q\le y^2}(1-1/q)^{-1}
                   \sum_{p> y}\frac{1}{p(p-1)}
                       \ll(\log y)/y ,
```

where p and q are primes. For $a=1$, primitivity implies that u has no collision. Separating the divisors with and without p gives

```math
B_0+f(p)B_1=0,\qquad
       B_i=\sum_{d\mid u}\varepsilon_{i,d} f(d),\quad
       \varepsilon_{i,d}\in\{-1,0,1\}.
```

We must have $B_1\ne0$, or a nonzero coefficient vector on u would already give a collision. Since $f(p)=p$ or $p-1$, each coefficient pattern determines at most one p. This is the squarefree-last-prime version of [Erdős's argument, (44)–(47)](https://www.renyi.hu/~p_erdos/1970-21.pdf#page=10). If a thin m occurs for u, the number of patterns is

```math
3^{2\tau(u)}=3^{\tau(m)}
                      \le y^{2\eta\log3}.
```

For every possible u, sum at cost $1/p\le1/y$ per pattern; then sum $1/u$ over all integers supported on the primes at most $y^2$. This gives $O(y^{-1+2\eta\log3}\log y)$, proving (3). Taking successive intervals with endpoints $y,y^2,y^4,\ldots$ gives the same bound for the entire tail $P^+(m)>y$.

### 3. A large family with a delayed collision

Set

```math
W=\log\log y,\quad B=\sqrt W,\quad b=\lfloor W/B\rfloor-3,
      \quad w_0=W-bB,\qquad z=\exp(\exp w_0).
```

Thus $3B\le w_0<4B$. We take y sufficiently large. Split the primes in $(z,y]$ into b consecutive blocks of equal length B in the variable $\log\log p$, left endpoints excluded and right endpoints included. Form odd squarefree N by these rules:

* choose exactly $k=\lfloor\beta B\rfloor$ distinct primes from each of the b blocks;
* choose exactly $l=K-bk$ distinct primes from $(y,y^2]$, with

```math
K=\lceil\beta W+2\log W\rceil ;
```

* use no other primes.

Here $l=\beta w_0+O(b+\log W)$ and $l>0,\ l=O(B)$. Write $\mathcal F$ for this family.

**Every N has a collision.** There are $\tau(N)=2^K$ divisors, and all subset sums are integers between zero and $\sigma(N)=\sum_{d\mid N}d$, since $f(d)\le d$. Now

```math
\begin{aligned}
  \log\big(2^{\tau(N)}\big)
       &=2^K\log2\ \ge\ (\log2)(\log y)W^{2\log2},\\
  \log(\sigma(N)+1)
       &\le \log(2N^2)\ \le\ \log2+4K\log y.
 \end{aligned}
```

As $K=O(W)$ and $2\log2>1$, the first line exceeds the second for all sufficiently large y. Thus $2^{\tau(N)}>\sigma(N)+1$, as required.

**Any early primitive collision is thin.** For $p\mid N,\ p\le y$ in the i-th block, the count of factors of N up through p is at most $ik$. For any $m\mid N$ with largest prime p we therefore have

```math
\tau(m)\le2^{ik}\le e^{iB}
             \le e^{B-w_0}\log p\le e^{-2B}\log p .
```

This is deterministic, including primes near a left endpoint. No assumption of independence after conditioning on absence of earlier collisions is involved.

**The family has large reciprocal mass.** For a prime block of harmonic mass $H=\sum 1/p$ and least prime at least z, the reciprocal sum of products of q distinct members is between

```math
\frac1{q!}\prod_{i=0}^{q-1}(H-i/z)
                         \quad\text{and}\quad\frac{H^q}{q!},       \tag{4}
```

provided the factors in the lower bound are nonnegative. Indeed, after choosing i primes in order we lose at most $i/z$ of the mass. The b ordinary blocks each have $H=B+o(1)$ uniformly by Mertens, and the last has $H=\log2+o(1)$. Consequently all the products in (4) have relative error $o(1)$ from $H^q/q!$, even after multiplication over the blocks, since $b,k,l=O(B)$ and z grows faster than every power of B.

Using $\log(k!)=k\log k-k+O(\log k)$, each ordinary block contributes

```math
k(1+\log(B/k))+O(\log B)
                         =\alpha B+O(\log B)
```

to the logarithm of the reciprocal mass, and the last contributes $O(B\log B)$ in absolute value. Unique factorization and $bB=W-O(B)$ give

```math
\sum_{N\in\mathcal F}\frac1N
                       =\exp\{\alpha W+O(\sqrt W\log W)\}.         \tag{5}
```

### 4. Extracting primitive witnesses at subexponential cost

Delete every N divisible by any thin primitive collision. Every such primitive divisor has largest prime $>z$, and all remaining prime factors of N are at most $y^2$. Thus the reciprocal mass deleted is at most

```math
\left(\sum_{\substack{m\in\mathcal M_f\ {\rm thin}\\P^+(m)>z}}
               \frac1m\right)
      \prod_{p\le y^2}(1-1/p)^{-1}
                   \ll z^{-1/2}\log y=o(1)                        \tag{6}
```

by (3). Call the remaining family $\mathcal F_0$. In particular (5) still holds for it.

Every $N\in\mathcal F_0$ has a primitive collision divisor m by the pigeonhole argument and divisibility minimality. Each such m is odd squarefree and has $y<P^+(m)\le y^2$, since every earlier one would have been thin. Moreover,

```math
2^{\omega(m)}=\tau(m)>\eta\log P^+(m)>\eta\log y,
        \qquad \omega(m)>\beta W+\beta\log\eta ,
```

where $\omega(m)$ counts distinct prime factors. The cofactor $N/m$ therefore has at most $K-\beta W-\beta\log\eta=O(\log W)$ prime factors. For each given m, the reciprocal mass of possible cofactors is bounded by

```math
\sum_{r\le C\log W}\frac{1}{r!}
                    \left(\sum_{p\le y^2}\frac1p\right)^r
                \le \exp\{O((\log W)^2)\}=\exp(o(W)).              \tag{7}
```

The bound uses squarefreeness. We may count N once for every possible m to obtain an upper bound on the mass of $\mathcal F_0$. Dividing (5) by (7) now gives

```math
\sum_{\substack{m\in\mathcal M_f\cap\mathcal S\\
                 y<P^+(m)\le y^2,\ m\le y^{2K}}}\frac1m
                    \ge\exp\{\alpha W-O(\sqrt W\log W)\}.         \tag{8}
```

In particular this tends to infinity on its own. For the lower bound at an arbitrary sufficiently large X in (1) set

```math
\log y=\frac{\log X}{8\log\log X}.
```

Then $2K<8\log\log X$ and $W=(1+o(1))\log\log X$. This proves the lower bound there.

### 5. The matching upper exponent

Let $s=\log\beta/\log2>0$, so $2^s=\beta,\ \beta-s=\alpha$. For nonthin m in $y<P^+(m)\le y^2$, multiply its reciprocal weight by $(\tau(m)/(\eta\log y))^s\ge1$. Without any other restriction this gives the bound

```math
(\eta\log y)^{-s}
  \prod_{p\le y^2}\left(1+\sum_{a\ge1}\frac{(a+1)^s}{p^a}\right)
                        \ll (\log y)^{\beta-s}.                   \tag{9}
```

Indeed each local factor is $1+\beta/p+O(p^{-2})$. This estimate allows arbitrary prime powers. Add (3) and sum over successive shells with lower endpoints $X^{1/2},X^{1/4},\ldots$ down to a fixed constant. The corresponding powers of $\log y$ form a geometric sum since $\alpha>0$. All integers supported on the finitely many primes left over have finite total reciprocal mass. This finishes (1).

### 6. Natural densities and their truncation

For a finite set of primes, divisibility to prescribed exact exponents has natural density given by independent geometric laws

```math
\mathbb P(v_p(n)=a)=(1-1/p)p^{-a}
```

under the unrestricted convention. This follows by the Chinese remainder theorem; truncating the exponents incurs an upper-density error bounded by the sum of the discarded prime-power reciprocals. Restricting n to $\mathcal S$ gives independent choices on odd primes with inclusion probabilities $1/(p+1)$: first exclude finitely many squares and the prime two, then let the square cutoff grow, using $\sum_{p>Z}1/p^2\to0$. In particular $\mathcal S$ has positive natural density. Thus $\mathbb P(R_f\le y)$ exists for every fixed y in either convention. For the squarefree case it is a finite sum over subsets of the odd primes up to y.

**Uniform tail bound.** For $y<P^+(m)\le y^2$ the upper natural density of integers divisible by some thin primitive m is at most (3), by counting multiples up to any X. If n has a nonthin such divisor, then its part $n_0$ supported on primes at most $y^2$ satisfies $\tau(n_0)>\eta\log y$. The truncated moment bound is uniform in X:

```math
\frac1X\sum_{n\le X}\tau(n_0)^s
  \le\prod_{p\le y^2}
      \left(1+\sum_{a\ge1}
             \frac{(a+1)^s-a^s}{p^a}\right)
             \ll(\log y)^{\beta-1}.                               \tag{10}
```

Expand the product over prime powers dividing n with the indicated nonnegative differences and use $\lfloor X/d\rfloor\le X/d$. By (10) the proportion with such a large divisor count is $O((\log y)^{\beta-1-s})=O((\log y)^{-\kappa})$. Summing at $y,y^2,y^4,\ldots$ is now a convergent geometric estimate, uniformly before taking the limit in X. This also controls the relative upper density on $\mathcal S$ by its positive density. Consequently $\mathbb P(R_f<\infty)$ exists and is the limit of $\mathbb P(R_f\le y)$; the asserted upper bound in (2) follows.

**Both densities are nontrivial.** A collision occurs already on an odd squarefree integer for each weight: (8) suffices. For the converse, require n to avoid every prime at most a fixed large z. This has positive density in either convention. In the finite-prime laws, conditioned on these exclusions, the other exponents keep their distributions. The probability of a multiple of a given m is still at most $1/m$; (10) for the conditional moment still holds by the same expansion. Thus for any finite $Y>z$ the conditional probability of $R_f\le Y$ is $O((\log z)^{-\kappa})$, uniformly in Y, using the same shells starting at z. Passing to the limit with z fixed is valid by the unconditioned tail bound and positivity of the conditioning probability. Taking z sufficiently large proves that a positive proportion have no collision.

**Lower bound for the first occurrence.** Prescribe the part of n supported on primes at most $y^2$ to equal any one of the numbers $N\in\mathcal F_0$. Under the unrestricted convention its exact probability is

```math
\frac1N\prod_{p\le y^2}(1-1/p).
```

Under the relative squarefree convention it is

```math
\frac1N\prod_{2<p\le y^2}(1+1/p)^{-1}.
```

Both are comparable to $1/(N\log y)$. The events are disjoint, and primes above the cutoff cannot affect the statement $y<R_f\le y^2$. Summing with (5)–(6) gives the lower bound in (2).

### 7. What this says about the dihedral width obstruction

For the application use $f=\varphi$ and odd squarefree n. For example $n=105$ already has the collision $\varphi(7)=\varphi(3)+\varphi(5)$. Equivalently the event for a general n is that two different monic divisors of $X^n-1$ over the rationals have equal degrees, by cyclotomic factorization.

By [the index-two obstruction](../tate/an-index-two-cyclic-subgroup-and-the-first-dihedral-gap.md), §2, in dimension $4n$, for ordinary geometrically simple classes with Galois CM Frobenius field of degree $8n$ and abelian maximal real subfield, a half-rank **saturated** signed relation lattice cannot have width different from that of its integral orthogonal complement unless there is such a collision. Theorem 2 makes the exclusion set a positive proportion of the odd squarefree parameters, rather than merely the parameters having at most two prime factors. It quantifies how often looking only at primes through y misses the first possible collision. A collision is a necessary test here, **not** a sufficient condition for a geometric realization or a gap. The exponent in (2) is for this combinatorial test, not for the set of CM realizations.
