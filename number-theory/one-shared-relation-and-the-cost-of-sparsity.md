# One shared relation and the cost of sparsity
## Counting a balanced sum of primes for three divisor weights

> **导读**　若三种权的唯一等式相同且只涉及素数，给出固定偶数个素因子的计数渐近式，及个数可变时的指数。限制每一项所含的素因子数，和限制整条等式的总项数，是两个问题；固定总项数另有多项式节省。三权同时原始的倒数和主阶可以全部来自每条关系都很稠密的整数。本文为研究稿，未经同行评议。

### 1. Two notions of sharing

Take $\mathcal F=\{\operatorname{id},\varphi,\sigma\}$: identity, Euler's totient and divisor sum. A **relation** for f on n is a vector of signs $\epsilon_d\in\{0,1,-1\}$ on the positive divisors of n, not all zero, with

```math
\sum_{d\mid n}\epsilon_d f(d)=0 .
```

Its terms are the divisors with nonzero sign. This convention removes common summands from any equality of subset sums. Say n is primitive for f if it has a relation but no proper divisor does. Write $\mathcal I$ for the odd squarefree integers primitive for all three f.

By [Simultaneously primitive][T] the reciprocal sum over $\mathcal I$ diverges. There the three relations need not coincide. Here we demand something else: after removing common summands there is **only one** relation up to sign for each f, and it is the **same** for all three f, using the primes themselves. That class has convergent reciprocal sum, despite containing $X^{1-o(1)}$ integers up to X. This does not decide what happens for general shared relations with no sparsity constraint.

For $k=2s\ge4$, let $\mathcal C_k$ consist of odd squarefree products of k primes admitting a labelling such that

```math
p_1+\cdots+p_s=p_{s+1}+\cdots+p_{2s}.            \tag{1}
```

Let $\mathcal C_k^\circ$ be the subclass where these signs and their negatives are the only relations for **each** of the three f. Indeed $f(p)=p+c$ with $c=0,-1,1$; the shifts cancel in (1). Every member of $\mathcal C_k^\circ$ belongs to $\mathcal I$, because (1) uses every prime. None has a relation with just one term on one side. Conversely a common relation supported on primes alone for a member of $\mathcal I$ must use all its prime factors, and comparison with the totient forces the two sides to be balanced.

Write $A(X)$ for the count up to X of a set A. All logarithms without a subscript are natural.

**Theorem 1.** For each fixed even $k=2s\ge4$,

```math
\mathcal C_k^\circ(X)\sim\mathcal C_k(X)
       \sim \frac{k^k\Gamma(1/k)^k}{2(s!)^2\pi(k-1)}
                  \prod_{\ell\ {\rm prime}}\left(1+\frac1{(\ell-1)^{k-1}}\right)
                     \frac{X^{1-1/k}}{(\log X)^k}.                  \tag{2}
```

For example the four-prime class has order $X^{3/4}/(\log X)^4$. Section 2 gives the lower bound by a direct counting argument, without the analytic estimates used for the constant.

**Theorem 2.** Put $L=\log X,\ W=\log L$. The union $\mathcal C^\circ=\bigcup_{s\ge2}\mathcal C_{2s}^\circ$ satisfies

```math
\mathcal C^\circ(X)
                =X\exp\left(-(\log2+o(1))\,L/W\right).             \tag{3}
```

The same estimate holds in each of the following two cases. Count the members of $\mathcal I$ up to X which, for **at least one** weight, have a relation such that

1. every term is a product of at most h primes, for any fixed $h\ge1$; or
2. the total number of terms is at most $K(X)$, where

```math
\lceil\log_2 L\rceil\le K(X)
                                      =o\big(L/(W\log W)\big).
```

The same conclusions hold if we require the witnessing relation to work unchanged for all three weights. Each of the two conditions separately gives the claimed count. For the second condition we make **no** matching lower-bound assertion below its indicated range. In particular a fixed bound on the **total** number of terms has a different effect (§5).

For either condition the reciprocal sum converges, interpreting the second with the threshold evaluated at the integer itself. The results do not concern primitive pseudoperfect numbers.

### 2. Removing accidental relations

Consider the linear form

```math
L_0(x)=\sum_{j=1}^s x_j-\sum_{j=s+1}^{2s}x_j.
```

For given c every signed pattern is the multiaffine polynomial

```math
Q(x)=\sum_{I\subseteq[k]}\epsilon_I
                                          \prod_{j\in I}(x_j+c).
```

The products form a basis for multiaffine polynomials. A polynomial vanishing identically after solving $L_0=0$ for $x_k$ is a multiple of $L_0$, by division in $x_k$. Its multiplier must be constant: the degree in each variable adds under multiplication, and $L_0$ has degree one in **each** variable. Consequently the only such patterns are zero and the two orientations of (1). The same argument works for any fixed finite list of multiplicative weights with prime values $a p+b,\ a\ne0$.

On any integer grid with at most M values per coordinate a nonzero polynomial of total degree at most k in $k-1$ variables has at most $kM^{k-2}$ zeros. This is the elementary induction using the leading coefficient in the last variable. Thus among solutions of (1) with all primes in an interval of length Y, repetitions and unwanted relations cost at most

```math
\big(k^2+3k\cdot3^{2^k}\big)
                                      (\lfloor Y\rfloor+1)^{k-2}.    \tag{4}
```

Here equality of two coordinates is also nontrivial on our hyperplane. We counted the union of the three sets of exceptions, not just relations common to all weights.

For $Y=X^{1/k}/2$ there are at least $c_0Y/\log Y$ odd primes in $[Y,2Y]$ for large Y by the prime number theorem, with absolute $c_0>0$. Pair the ordered s-tuples by their sums. There are at most $kY+1$ possible sums, so Cauchy–Schwarz gives at least

```math
\frac1{kY+1}
                         \left(\frac{c_0Y}{\log Y}\right)^k          \tag{5}
```

ordered tuples before deletion. For fixed k this dominates (4). The same is true if k is the largest even integer with $2^k\le L/W^2$: then $k\sim W/\log2$, $\log Y\sim(\log2)L/W$, while
$2^k+k\log\log Y+k\log k=o(\log Y)$. Dividing by at most $k!$ and using $(2Y)^k=X$ proves the lower bound of (3), including both sparse subclasses.

Here is a concrete certificate. The four primes of $61\,343\,257=41\cdot67\cdot137\cdot163$ satisfy $41+163=67+137$. For each weight, changing the two prime terms while keeping any of the other twelve divisor positions fixed accounts for $2^{12}$ disjoint pairs of equal sums. The following check gives exactly $65\,536-4\,096=61\,440$ distinct sums for each weight, so there are no other equalities apart from such swaps.

```js
for (const c of [0, -1, 1]) {
  const w = [1], sums = [0];
  for (const p of [41,67,137,163]) w.push(...w.map(x => x*(p+c)));
  for (const a of w) sums.push(...sums.map(x => x+a));
  console.log(w.length, sums.length, new Set(sums).size);
}
// All three lines: 16 65536 61440
```

### 3. Fixed k: a prime count on a product region

Now k is fixed and $Y=X^{1/k}$. Start with a fixed rectangular box $\prod I_i$ whose closure is contained in $(0,\infty)^k$, and count ordered primes with $p_i/Y\in I_i$ solving (1). Denote by $\nu$ the measure on $L_0=0$ obtained by solving for the last coordinate and using Lebesgue measure on the others. The ordered count is

```math
\frac{Y^{k-1}}{(\log Y)^k}\left(
        \mathfrak S_k\,\nu\left(\prod I_i\right)+o(1)\right),\qquad
         \mathfrak S_k=\prod_\ell(1+(\ell-1)^{1-k}).                 \tag{6}
```

We include the argument to specify the constant and the tail in passing to the unbounded region. Write $e(z)=\exp(2\pi i z)$, $\epsilon_i=[x_i]L_0$ for the signs, and

```math
S_i(\theta)=Y^{-1}\sum_{p/Y\in I_i}(\log p)e(p\theta)
```

over primes. Integrate $\prod_i S_i(\epsilon_i\theta)$ on the unit circle.

Take $R=(\log Y)^{100}$ and arcs $\theta=a/q+t/Y$, with $(a,q)=1,\ q\le R,\ |t|\le2R$, disjoint for large Y. Outside these arcs Dirichlet approximation with bound $\lfloor Y/R\rfloor$ gives denominator between R and $Y/R$. The elementary Vaughan estimate [W, (5)][W], whose proof applies to any fixed intervals as here, gives
$\sup|S_i|\ll(\log Y)^{-40}$ there. By Parseval $\int|S_i|^2\ll Y^{-1}(\log Y)^2$. Applying Cauchy–Schwarz to two factors and the supremum bound to the rest, the contribution is $o(1/Y)$.

On each arc, by [Siegel–Walfisz in Thorner–Zaman, §1.2](https://arxiv.org/pdf/2108.10878#page=3) and partial summation as in [W, §3],

```math
S_i(\epsilon_i\theta)=\frac{\mu(q)}{\varphi(q)}
                             \int_{I_i}e(\epsilon_i t u)\,du
                                            +O((\log Y)^{-1000}).
```

Here $\mu$ denotes Möbius. The unit-class sum uses the coprime numerator $\epsilon_i a$. The integrated error from the $O(R^2)$ arcs is $o(1/Y)$. After multiplying by Y we can extend the t integral and q sum absolutely. The integral is $\nu(\prod I_i)$ by Fourier inversion (the integrand is $O((1+|t|)^{-k})$); the series is $\sum_q\mu(q)^k/\varphi(q)^{k-1}=\mathfrak S_k$ since k is even. Removing the logarithm weights proves (6). Repetitions and other signed relations cost $O_{k,I}(Y^{k-2})$ by (4). Finite inner and outer box approximation gives the same formula for the region $\prod_i x_i\le1$ truncated to $[2^{-A},2^A]^k$ for fixed A: the boundaries are null for $\nu$, by the nonzero polynomial test on the hyperplane.

**Uniform tail.** Permute coordinates into increasing order, allowing $O_k(1)$ sign choices. Take $2^{u_i}\le p_i<2^{u_i+1}$, $M=\lfloor\log_2 X\rfloor$, and write

```math
j=M-\sum_i u_i\ge0,\qquad v_i=u_k-u_i\ge0,\qquad v=\sum_i v_i .
```

Solving for $p_k$, the volume of the free box is

```math
V=2^{\sum_{i<k}u_i}
         =2^{(k-1)M/k}\,2^{-((k-1)j+v)/k}.                         \tag{7}
```

For $u_1<M/(2k)$, we have $j+kv_1>M/2$ from $ku_k=M-j+v$. Thus even counting all integer tuples costs $o(X^{1-1/k}/(\log X)^k)$ in these boxes, by the geometric tail of (7).

For the other boxes the prime count is $O_k(V/(\log X)^k)$. To see this, sieve the $k-1$ free integer coordinates and the signed linear form giving the last coordinate. For a prime $\ell>2k$ the fraction with some coordinate zero is $g_\ell=k/\ell+O_k(1/\ell^2)$ by pairwise independence modulo $\ell$. Set $B=2^{M/(8k)}$. For squarefree $m\le B$ on the sieving primes, the grid count imposing these bad conditions has main term $V\prod_{\ell\mid m}g_\ell$ with relative error $O_k(m/2^{u_1})$. Apply the upper block sieve of [V, §5][V] to primes $2k<\ell\le B^{1/S}$ for a fixed sufficiently large S. Its coefficients have modulus at most one and support $m\le B$, and in the independent model it costs at most a constant times $\prod_\ell(1-g_\ell)\ll_k(\log X)^{-k}$ over the used primes. The sum of grid errors is $O_k(V B^2/2^{u_1})$, negligible. Every prime tuple under consideration survives since $p_i\ge2^{u_1}>B$. This gives the bound.

Now $j,v_1,\ldots,v_{k-1}$ determine the box, and the sum of the last factor in (7) over all such nonnegative indices converges. For fixed indices, the ratios $p_i/Y$ remain bounded above and away from zero. Thus the normalized limsup of the count outside the truncated region tends to zero as $A\to\infty$.

**The integral.** Put $\Omega=\{x_i>0:\prod_i x_i\le1\}$. Write a point of the hyperplane as

```math
(t u_1,\ldots,t u_s,t v_1,\ldots,t v_s),\qquad
                          \sum u_i=\sum v_i=1 .
```

Using the first $s-1$ coordinates in each open simplex gives $d\nu=t^{k-2}\,dt\,du\,dv$. The upper limit on t is $(\prod u_i v_i)^{-1/k}$. Hence

```math
\nu(\Omega)=\frac{1}{k-1}
                 \left(\frac{\Gamma(1/k)^s}{\Gamma(s/k)}\right)^2
                     =\frac{\Gamma(1/k)^k}{\pi(k-1)} .
```

Here the simplex integral is the beta integral, obtained by separating the sum variable in the product of s gamma integrals. Each product with a unique relation has exactly $2(s!)^2$ ordered presentations by (1). The discarded tuples are negligible by the compact count and the tail. Substituting $\log Y=(\log X)/k$ proves (2).

### 4. The price of a short relation

The following upper bounds even hold for the union of the three primitive sets, restricted to odd squarefree integers, with the sparse relation for the same weight for which n is primitive. Fix a weight f witnessing primitivity and write $k=\omega(n)$ for its number of distinct prime factors. If $n\le X$, deletion of one prime leaves $2^{k-1}$ divisors with all subset sums distinct. Because $f(d)\le d(1+\log d)$,

```math
2^{\,2^{k-1}}\le1+2^k X(1+\log X).
```

Using $k\le L/\log2$ first gives $2^k=O(L)$ and then
$k\le W/\log2+O(1)$.

Remove the largest prime p, leaving $b=n/p\le X^{1-1/k}$. For fixed b, each possible signed pattern, indexed by the subsets of the k prime positions with p placed last, determines at most one p. In fact the relation splits as

```math
A+f(p)B=0,
```

with A and B determined by b and the signs. Both must be nonzero since b is clean, and $f(p)=p+c$.

For terms with at most h prime factors there are at most $3^{\sum_{i\le h}\binom{k}i}=\exp(O_h(W^h))$ patterns. For at most K terms the number is bounded by

```math
\sum_{i=0}^{\min(K,2^k)}\binom{2^k}i2^i
                  \le \exp(O(K\log(2+L/K))).
```

If $1\le K=o(L/(W\log W))$ the exponent is $o(L/W)$. Both estimates therefore give (3) from above, by summing over the $O(W)$ choices of k and the three weights. Combined with §2 this proves Theorem 2. On each dyadic shell, a threshold depending on n is bounded by its supremum on that shell, still of the indicated little-oh order even without monotonicity. Summing the resulting reciprocal bounds converges, since $\sum_{m\ge3}\exp(-c m/\log m)<\infty$ for $c>0$.

### 5. A fixed total number of terms

For an integer $s_0\ge2$, the number of odd squarefree primitive n up to X admitting a relation with at most $s_0$ terms is

```math
\begin{cases}
     \displaystyle\ll X^{\,1-1/(2^{s_0-1}-1)+o(1)}
                 & (f=\operatorname{id}),\\
     \displaystyle\ll X^{\,1-1/(2^{s_0}-2)+o(1)}
                 & (f=\varphi,\sigma).
 \end{cases}                                                        \tag{8}
```

These are upper bounds, not proposed exact orders. In particular the varying threshold in (3) cannot simply be replaced by a constant.

To see this, label the terms and group the primes by their incidence vectors on those terms. An all-zero or all-one incidence vector is impossible by primitivity, deleting a missing prime or factoring out a common weight. There are at most $2^{s_0}-2$ groups. Choose one whose prime product M is largest; it is at least $n^{1/(2^{s_0}-2)}$. List the complementary product $n/M$ and assign incidence vectors to its primes in $O_{s_0}(1)^{O(W)}=X^{o(1)}$ ways. With the signs and selected vector specified we know $f(M)$, because all terms containing M are multiples of its weight and the coefficient cannot vanish: after removing M those terms are distinct divisors of the clean integer $n/M$.

For completeness a positive value of $f(M)$ of size $X^{O(1)}$ gives at most $X^{o(1)}$ candidate M. There are $O(W)$ prime positions and each must contribute a single positive integer $p+c$. Consider ordered factorizations of the prescribed value into this many factors. For primes up to $\sqrt L$ distribute the exponents in at most $(O(L))^{O(W\sqrt L)}$ ways. The total number of larger prime factors with multiplicity is $O(L/W)$, so assigning them to ordered positions costs $(O(W))^{O(L/W)}$. Both factors are $X^{o(1)}$. This proves the second line of (8).

For the identity, group together each pattern and its complement. Select the largest combined product $MM'$, taking the empty product as one. There are at most $2^{s_0-1}-1$ combined groups. The remaining data determine a relation $A M+B M'=0$. Both coefficients are nonzero by the same cleanness argument, now on $n/(MM')$: within one side of the split the positions of all removed primes were identical. As $(M,M')=1$, the ratio determines both. This gives the first line of (8).

### 6. Dense relations without the prime-only restriction

There is a contrasting consequence of [T, (1)][T]. For some absolute $c>0$, we have

```math
\sum_{\substack{n\le X,\ n\in\mathcal I\\
                   \text{every relation for each weight uses at least }
                                c\log n\ \text{terms}}}\frac1n
           \asymp \frac{(\log X)^{(1+\log\log2)/\log2}}
                             {(\log\log X)^{3/2}}.                   \tag{9}
```

Indeed use the lower bound there with $p=P^+(n)>X^{.16}$. The pattern count in §4, with $K=\lfloor c L\rfloor$ for sufficiently small fixed c, is at most $X^{.08}$. Each pattern and $b=n/p$ give at most one p, hence reciprocal cost at most $X^{-.16}$ before summing over b. Summation contributes $O(1+L)$; any additional factor $O(W)$ for k is harmless. Thus the exceptions lost from this lower bound have negligible reciprocal weight. The upper bound follows from [the parking upper bound][P].

In fact one can insist on $\gg\log n$ terms **inside**

```math
\left|\omega(d)-\tfrac12\omega(n)\right|
                                \le A\sqrt{\omega(n)}
```

for some absolute A, for every such relation. Since n is squarefree, at most $2^k/(4A^2)$ of its divisors fall outside by the variance of a binomial variable. Use $2^k\ll L$, $\log n\ge.16L$ on the selected family, and choose A large. Thus the prime-only examples illustrate sparsity, not the source of the main reciprocal mass.

[T]: simultaneously-primitive-for-three-divisor-weights.md
[W]: a-narrow-window-for-a-single-divisor.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
[P]: parking-upper-bound.md
