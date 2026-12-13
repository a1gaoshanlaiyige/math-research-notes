# When a named prime enters a Pratt graph
## A polylogarithmic window for almost all targets, without a distribution hypothesis

*Research draft. Uses the elementary one-step estimate from [W], and the classical results specified below. No external verification or priority claim.*

> **导读**　给一个很大的素数 q。随机取素数 p，反复走向前一项减一的素因子，能否在某个分支碰到 q？这里的 q 是预先点名的，不是随机数树中重新抽取的一个节点。我们按 q 分组给出一个无额外分布假设的上阈：除了占比趋零的一批 q，所需的根位长至多是 q 乘以对数的固定次幂。证明把所有迟迟不出现的 q 合成一张颜色表。若每种颜色依旧稀少，同色在兄弟子树间的重复就很少，因而不同颜色的总对数质量几乎守恒。通过一个单侧截断估计，这个信息可以从小根传到大根。结论不决定临界窗中的常数或出现概率，也不保证一棵树同时命中全部目标。

### 1. Statement

Write $`q\preceq p`$ for primes if q can be reached from p by going to prime divisors of the preceding label minus one, allowing the empty path. For an integer N let $`\mathcal D(N)`$ be the union of the sets reached from its prime factors. Thus $`\mathcal D(p)`$ includes p. Multiplicity is not counted.

For a nonempty finite set G of prime targets define

```math
 S_G=\{p:\mathcal D(p)\cap G=\varnothing\},\qquad
 B_G=\prod_{p\in S_G}(1-1/p)^{-1},\qquad
 W_G(y)=\sum_{\substack{\log p\le y\\ p\notin S_G}}1/p.
```

For $`G=\{q\}`$ write the subscript q. The product is finite by [Ford, Theorem 1](https://arxiv.org/pdf/1212.3498v2#page=1): each $`S_G`$ is hereditary under taking prime divisors of $`p-1`$ and omits every prime in G. All logarithms are natural.

Choose a uniform prime $`Q<q\le2Q`$, writing $`R=\log Q`$. The constants below are absolute.

**Theorem 1.** There exist $`C,c>0`$ such that for $`U\ge R^C`$

```math
             \Pr_q(B_q>QU)\ll U^{-c}.                                 \tag{1}
```

In the other direction $`\Pr_q(B_q<Q/V)\ll1/V`$ for $`V\ge1`$. In particular for each fixed $`0<\epsilon<1`$ all but $`O(Q^{1-c'\epsilon})`$ primes q in the interval satisfy

```math
                 Q^{1-\epsilon}\le B_q\le Q^{1+\epsilon}               \tag{2}
```

with an absolute $`c'>0`$. One also has $`\mathbb E_q|\log B_q-\log Q|=O(\log R)`$.

**Corollary 2.** Take N independently, uniformly on the primes or integers either through X or in $`(X,2X]`$, and set $`L=\log(2X)`$. Then

```math
 \begin{split}
     \Pr_{q,N}(q\in\mathcal D(N))&\ll L/Q,\\
     \Pr_{q,N}(q\notin\mathcal D(N))&\ll (L/Q)^{-c'}
                          \qquad(L/Q\ge R^{2C}).
 \end{split}                                                          \tag{3}
```

Moreover, outside **one** exceptional set of q of relative size $`O(U^{-c})`$ the conditional miss probability is $`\ll QU/L`$ for every X and all four populations. For example if $`0<\epsilon<1`$ is fixed, the exceptional set for $`U=Q^{\epsilon/2}`$ has a power saving and the probability of a miss for every other target is $`O(Q^{-\epsilon/2})`$ as soon as $`L\ge Q^{1+\epsilon}`$. The lower side of (2) also has an individual small-hit interpretation; see §6.

The order of a total count of distinct labels alone would not locate them on a prescribed dyad. Compare the related manuscript *Counting the distinct primes in a Pratt tree*. We do not obtain the precise scale $`q\log q`$ here. We will only use one companion estimate as input: [W, *The weighted span of a Pratt tree*](the-weighted-span-of-a-pratt-tree.md), Lemma 3 with zero preceding multipliers, and its elementary sieve (7)–(8). We state the exact uses below. The centered square there and the idea of differentiating the tail above a cap in §4 below come from the manuscript *Contraction of logarithmic prime averages*, §§3,5. The latter argument is given here in a one-sided form; no concentration theorem for prime averages is required.

### 2. An omission estimate

Write $`S=S_G,\ B=B_G,\ W=W_G`$ in this section. We need only the following modest uniform exponent, which we prove to specify the inputs:

```math
 W(y)\ll(y/B)^\beta\quad(1\le y\le B),\qquad
 \beta=1/8,\qquad
 \Pr(\mathcal D(N)\cap G=\varnothing)\ll B/L.                          \tag{4}
```

The second estimate holds for all four populations.

For primes in $`(x,2x]`$, $`t=\log x`$, the elementary square [W, (7)] omitting primes at most 3, with forbidden residue 0 and also 1 at every prime outside S, gives

```math
 \Pr_x(p\in S)\ll t^{-1}\prod_{\substack{\ell\le x^{.001}\\\ell\in S}}
                                  (1-1/\ell)^{-1}\ll B/t .
```

Indeed take level $`x^{.01}`$, using only primes through $`x^{.001}`$; the mean log of the index in the unrestricted product is at most $`.002t+O(1)`$. The two forbidden residues give a second inverse log saving relative to integer counting, except for the displayed product. This also shows $`\sum_{p\in S,\ \log p>B}1/p\ll1`$ by dyadic summation, so $`W(B)\ll1`$ by Mertens. For integers with all factors in S the same square with only residue 0 forbidden at primes outside S gives the required bound. To include samples through X, sum the dyads above $`\sqrt X`$ and bound the rest trivially.

Here is a short derivation of the first estimate of (4). Put $`a=\log 2`$. On $`(e^t,2e^t]`$ test divisibility of $`p-1`$ by each omitted prime $`r\le e^{t/4}`$. A hit excludes p. Write $`M=W(t/4)`$. By [Bombieri–Vinogradov in maximal form, Vaughan, pp. 1–3](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=3) and partial summation, the sum of the single test weights $`1/p`$ equals

```math
 \log(1+a/t)\sum_{\substack{r\notin S\\r\le e^{t/4}}}\frac1{r-1}
           +O(t^{-11}).
```

Distinct pairs cost $`O(M^2/t)`$ in total by the single-form sieve [W, (8)] on the progression modulo their product, which is at most $`e^{t/2}`$. Hence while $`W(t)<m_*`$ for a small absolute $`m_*>0`$, for sufficiently large t,

```math
 W(t+a)-W(t)\ge(a/t)(.8M-O(t^{-10})).
```

On the other hand if $`M\ge m_*`$, the second moment bound for these same tests and Cauchy–Schwarz give an increment $`\gg1/t`$ regardless of the size of M. Consequently the first threshold $`t_*`$ with $`W(t_*)\ge m_*`$ satisfies $`B\ll\max(1,t_*)`$, by summing the latter increments on an a-grid from $`\max(4t_*,C_0)`$ to B. The threshold exists by finiteness of B.

Take $`1\le y\le B,\ m=W(y)>0`$ and $`t_1=C_1\max(y,m^{-1/10})`$ with $`C_1`$ large. On $`t_1\le z<t_*`$,

```math
        (W(z)-W(z-a))/a\ge .6 W(z/5)/z .
```

Integrate from $`t_1`$ to t: the left integral is at most $`W(t)-W(t_1-a)`$. Monotonicity gives $`W(v)\ge m(v/t_1)^{1/4}`$ on $`[t_1/5,t_1]`$. Successively extending by a factor of 5 proves the same bound up to $`t_*`$, since $`.6/5^{1/4}>1/4`$. Thus $`B\ll t_1 m^{-4}`$, also when $`t_*\le t_1`$ since $`m\ll1`$. In the first case of the maximum we obtain $`m\ll(y/B)^{1/4}`$; in the other $`m\ll B^{-1/4.1}`$, proving (4).

### 3. Two costs of simultaneous hits

On a prime dyad $`x<p\le2x,\ t=\log x`$, put $`\theta_r=(\log r)/\log p`$ for primes $`r\mid p-1`$, and use

```math
             P f(p)=\sum_{r\mid p-1}\theta_r f(r).
```

In this and all similar sums r runs over distinct primes. We have $`P1\le1`$ and

```math
                  \mathbb E_x(1-P1)\ll 1/t.                            \tag{5}
```

For (5) sum the missing log divided by $`\log p`$. Beyond $`O(1)`$ in its numerator it costs at most $`\sum_{r^v\mid p-1,v\ge2}\log r`$. For $`r^v\le\sqrt x`$ use [W, (8)] to bound the probability by $`O(1/r^v)`$, for larger powers use $`O(t/r^v)`$. Both give bounded mean numerator since $`\sum_{r,v\ge2}(\log r)r^{-3v/4}<\infty`$.

For a set A of primes let $`w=\sum_{r\in A,\ r\le2x}1/r`$ and $`N_A=\#\{r\mid p-1:r\in A\}`$. For $`0<\nu\le1/10`$ we claim

```math
 \begin{split}
 \mathbb E_x\binom{N_A}2
   &\ll\min\{t w^2,\ w^2/\nu+(\nu+1/t)w\},\\
 \mathbb E_x\sum_{\substack{r\ne s,\ r,s\mid p-1\\r,s\in A}}
                    \theta_r\theta_s
   &\ll d^2/\nu+(\nu+1/t)d
         \quad\text{if A has prime density at most d on every earlier dyad}.
 \end{split}                                                          \tag{6}
```

For the second line take x a power of 2 and full dyads with endpoints powers of 2. Constants are independent of $`\nu`$. The crude $`t w^2`$ follows by counting integers. For $`rs\le x^{1-\nu}`$, the one-form sieve gives probability $`O(1/(\nu rs))`$, also true by the integer bound when $`\nu t`$ is bounded. In the weighted version use
$`\sum_{r\in A,\ r\le x}(\log r)/(tr)\ll d`$.

For $`rs>x^{1-\nu}`$, fix the smaller prime r, necessarily at most $`\sqrt{2x}`$. Write $`p=1+mrs,\ m\le2x^\nu`$. The variable s has scale $`x/(mr)\gg x^{.4}`$. The two-form sieve [W, (8)] applied to s and $`1+mrs`$ gives at most

```math
           \ll \frac{x}{mrt^2}\left(\frac m{\varphi(m)}\right)^2
```

choices. Use $`\sum_{m\le Y}(m/\varphi(m))^2/m\ll 1+\log Y`$ by squarefree divisor expansion. Relative to the prime sample this costs $`O((\nu+1/t)/r)`$. For the second bound simply keep $`\theta_r\le(\log r)/t`$. This proves (6) without requiring independence at siblings.

### 4. Transporting a small positive error

All dyads here have endpoints powers of two. For $`s\ge1`$ fixed and $`0\le z(r)\le t^{1/8}`$ of mean at most 1 on each earlier prime dyad, we use

```math
                \mathbb E_x\sum_{r\mid p-1}\theta_r^s z(r)
                            \le C/s+o(1),                             \tag{7}
```

with C absolute. This follows from [W, Lemma 3, (5)] with $`h=1,\ i=0`$, adding the small-multiplier event [W, (6)], which costs $`O(t^{-1+1/8}(1+\log t)^{O(1)})`$, since the sum of weights is at most one. All little-oh terms are uniform for the indicated test functions.

**Lemma 3.** For some fixed, sufficiently large integer k and all large x, whenever $`v\ge0`$ has $`\mathbb E v^k\le1`$ on each earlier prime dyad and $`v^k\le t^{1/8}`$ pointwise there,

```math
                  \mathbb E_x(Pv-100)_+^k\le 1/8.                     \tag{8}
```

Let $`G_b=P\min(v,b)`$. For a distinguished label r with $`v(r)>b`$,

```math
 G_b/b\le (1+\theta_r)/2+
               \sum_{s\mid p-1,\ s\ne r}\theta_s{\bf1}_{v(s)>b/2}.
```

The left side is at most 1. Raising it to $`k-1`$ therefore costs at most the first term to that power plus k times the sum, by the derivative bound on $`[0,1]`$. The expression in (8) before averaging is at most $`G_\infty^k-G_{100}^k`$. Differentiate $`G_b^k`$ and integrate from 100 to the maximum label value (zero cost if smaller). The first term contributes at most

```math
 \mathbb E_x\sum_{r\mid p-1}\theta_r v(r)^k
                            ((1+\theta_r)/2)^{k-1}
                        \ll 1/k+o(1).
```

Indeed for $`\theta_r<1/2`$ use (7) at $`s=1`$ and geometric decay. For $`\theta_r\in[1/2,1]`$ use $`(1+\theta_r)/2\le\theta_r^{1/3}`$ and (7) at $`s=1+(k-1)/3`$.

For the other term both primes have $`v>b/2`$, so (6) applies with $`d=(2/b)^k,\ \nu=\sqrt d/10`$. Its integrated cost is at most

```math
 \ll k^2\int_{100}^{\max(100,t^{1/(8k)})}
                b^{k-1}\left((2/b)^{3k/2}+t^{-1}(2/b)^k\right)\,db
     \ll k(2^{3/2}/10)^k+O_k((\log t)/t).
```

Choose k, then the lower bound on x, proving (8).

**Lemma 4.** Suppose $`0\le u\le1`$ vanishes for $`\log p\le t_0`$. On dyads $`x=2^n`$, for $`n_0=\lfloor t_0/\log 2\rfloor\le n\le n_1`$, suppose

```math
  u(p)\le Pu(p)+e(p),\qquad
     \|e\|_{k,x}\le\delta/(4k),\quad
     0<\delta\le1,\quad\delta^{-k}\le(t_0/2)^{1/8}.                    \tag{9}
```

Here and below k is fixed as in Lemma 3. For large $`t_0`$, uniformly through this range,

```math
          \mathbb E_x u\ll_k \delta(1+\log(n_1/n_0)).                  \tag{10}
```

Group indices into successive epochs $`[N,\lceil(1+\rho)N\rceil)`$, starting with $`N=n_0`$, for a sufficiently small fixed $`\rho>0`$. If a child lies in the present epoch, then $`\theta_r\ge1-2\rho`$ for all large N. The sum Y of its weights over these children satisfies

```math
       0\le Y\le1,\qquad \mathbb E_x Y\ll\rho+o(1)
```

by (7) with $`z=1,\ s=1/\rho`$. Choose $`\rho`$ so small that $`100\|Y\|_{k,x}\le1/(4k)`$ on all sufficiently large dyads.

At the beginning of an epoch let $`b_0\ge0`$ be such that $`\|(u-b_0)_+\|_k\le\delta`$ on every preceding dyad. Initially $`b_0=0`$. We claim the same bound in the current epoch with $`b_1=b_0+100\delta`$. Induct dyad by dyad. On earlier labels put

```math
 v(r)=\delta^{-1}(u(r)-b_i)_+,
 \quad i=0\text{ before this epoch},\quad i=1\text{ within it}.
```

This has the bounds of Lemma 3 by (9) and the induction. As $`P1\le1`$,

```math
 \delta^{-1}(u-b_1)_+\le (Pv-100)_++100Y+|e|/\delta .
```

The right side has k-norm at most $`8^{-1/k}+1/(2k)<1`$, by (8) for large fixed k. This proves the claim. Each epoch therefore charges one shift, **not** one per dyad. The number of epochs is $`O_k(1+\log(n_1/n_0))`$, proving (10).

### 5. Combining the late targets

The primes in $`(Q,2Q]`$ form an antichain for large Q: a child of any such prime is at most Q. For any subset G of these primes put

```math
 f(p)=\frac1{\log p}\sum_{\substack{q\in G\\q\preceq p}}\log q .
```

Then $`0\le f\le1`$. Indeed at a vertex in G no other target contributes, and elsewhere apply induction using the union of the child label sets and $`P1\le1`$. Thus for every $`y\ge1`$

```math
                    \sum_{q\in G}W_q(y)\ll y/R                       \tag{11}
```

by summing against $`1/p`$ and Mertens. At a prime above $`2Q`$ the exact defect is

```math
 P f(p)-f(p)
      =\frac1{\log p}\sum_{q\in G}(\log q)(N_q(p)-1)_+,\qquad
 N_q(p)=\#\{r\mid p-1:q\preceq r\}.                                    \tag{12}
```

Only inter-child repetitions matter. There is no restriction on further meetings or splits below a repeated label.

By (4) at $`y=2R,\ W_q(y)\ge1/(2Q)`$ we have $`B_q\ll R Q^{1/\beta}`$, including the case $`B_q<2R`$. Hence for (1) we need only $`R^C\le U\le Q^8`$. Suppose the primes with $`B_q>QU`$ form a set G with

```math
 |G|\ge (Q/R)U^{-b},\qquad a=\beta/16,\qquad b=a\beta/4 .
```

Write $`y_0=U^{a/2},\ t_0=U^a`$. Enlarge C as required below; k has already been fixed. Applying (4) to G at $`2R`$, since $`W_G(2R)\ge |G|/(2Q)`$, gives

```math
 B_G\ll R^{1+1/\beta} U^{b/\beta}\ll U^{3a/8},
```

choosing $`C`$ so that $`R^{1+1/\beta}\le U^{a/8}`$. In particular the mean probability of failing to see **any** target on a prime dyad with $`t=\log x\ge y_0/2`$ is $`O(U^{-a/8})`$.

On the other hand for every individual $`q\in G`$ we have

```math
 W_q(y)\ll U^{-\beta}\qquad (y\le4Q).                                 \tag{13}
```

On dyads $`t_0/2\le t\le 3Q`$, use (6) for the set of primes having q as a descendant, with $`w=W_q(t+\log 2),\ \nu=U^{-\beta/2}/10`$. Equations (6) and (13) give

```math
 \mathbb E_x (N_q-1)_+\ll w\,\min(tU^{-\beta},U^{-\beta/2}+1/t)
                         \ll w U^{-\beta/2}.
```

Here the crude integer term in (6) handles even $`t<U^{\beta/2}`$. Using (11) in (12) now yields

```math
                 \mathbb E_x(Pf-f)\ll U^{-\beta/2}.                    \tag{14}
```

For the lower transport put $`A=t_0/R,\ h(p)=\min(1,A f(p))`$, and let
$`u(p)=(1-h(p)){\bf1}_{\log p>t_0}`$.
On $`y_0<\log p\le t_0`$, a single target gives $`h(p)=1`$. For $`\log p>t_0`$, $`P h\le\min(1,A P f)\le h+A(Pf-f)`$. Consequently (9) holds for this u with the nonnegative error

```math
 e(p)=(u(p)-Pu(p))_+
  \le 1-P1+A(Pf-f)+
         \sum_{\substack{r\mid p-1\\\log r\le t_0}}\theta_r(1-h(r)).
```

Use the displayed bound only above $`t_0`$; otherwise the error is zero. On the dyads of (14), the first two terms have mean $`O(t^{-1}+A U^{-\beta/2})`$. The part up to $`y_0`$ in the last sum has mean $`O(y_0/t)`$ by the one-form sieve since $`e^{y_0}<\sqrt x`$. In the remaining interval $`1-h(r)`$ is at most the indicator of missing G. On each earlier dyad the mean of this indicator restricted to $`\log r>y_0`$ is $`O(U^{-a/8})`$, by (4). Applying (7) to this last test divided by $`U^{-a/16}`$ is legitimate, since $`U^{a/16}\le t^{1/8}`$ for large U. This proves

```math
                 \mathbb E_x e^k\le\mathbb E_x e\ll U^{-a/16}.
```

Take $`\delta=U^{-a/(32k)}`$, $`n_1=\lfloor 3Q/\log2\rfloor`$, so all requirements in (9) hold. The factor in (10) is $`O(R)`$, absorbed with room to spare by increasing C. Thus $`\mathbb E_x u=o(1)`$ uniformly on dyads $`Q\le t\le2Q`$. On each such dyad
$`\mathbb E_x f\ge(1-o(1))R/t_0`$.

This is impossible: on these complete dyads the sum of $`f(p)/p`$ is then $`\gg R/t_0`$ by the prime number theorem and summation. By the very definition of f and (13) it is

```math
                   \ll (R/Q)\sum_{q\in G} W_q(3Q)
                   \ll U^{-\beta}.
```

Since $`a<\beta`$, this is a contradiction, proving (1).

### 6. The lower side and the two sampling orders

By Mertens,

```math
           W_q(y)\ge\log(y/B_q)-O(1)\quad(y\ge1).
```

Thus $`B_q<Q/V`$ implies $`W_q(C_2 Q/V)\ge1`$ for a large absolute $`C_2`$; if $`Q/V\le1`$ there is nothing to show. Equation (11) over all targets proves the other tail bound in Theorem 1. Equation (2) follows on taking $`U=V=Q^\epsilon`$, and integration of the two tails, bounding the initial upper range by one, gives the claimed log estimate.

For an arbitrary integer N,

```math
             \sum_{Q<q\le2Q,\ q\in\mathcal D(N)}\log q\le\log N
```

by the same antichain argument on its starting primes. This gives the first bound of (3), even at a fixed N. By (4), if $`B_q\le QU`$ then the miss probability is $`O(QU/L)`$ for all four populations, proving the fixed-exception assertion. Setting $`U=(L/Q)^{1/2}`$, applying (1) and decreasing $`c'`$ if necessary proves the second estimate of (3).

For clarity, at an individual target and $`L\le B_q`$, on integer samples the hit probability is $`O(W_q(L))`$ by summing the divisibility probabilities of the starting primes. On prime samples it is

```math
                    \ll (L/B_q)^{\beta/2}+1/L.                        \tag{15}
```

Indeed on a prime dyad of scale x, treat the root q itself separately. For a child with $`q\preceq r`$ and $`r\le x^{1-\nu}`$, the one-form sieve costs $`O(W_q(\log(2x))/\nu)`$. For $`r>x^{1-\nu}`$, ignore its color and count r and $`1+mr`$ prime, $`m\le2x^\nu`$, by the two-form sieve as in (6). The cost is $`O(\nu+1/t)`$. Take $`\nu=\frac1{10}(L/B_q)^{\beta/2}`$ on all dyads above $`\sqrt X`$, using the integer count for the first part if $`\nu t`$ is small. For partial dyads with $`\log(2x)>L`$ one restricts the inner list to $`r\le e^L`$. This gives (15), since the contribution below $`\sqrt X`$ is negligible.

In particular, outside the exceptional set in (2) with $`\epsilon`$ replaced by $`\epsilon/2`$, each q has small hit probability when $`L\le Q^{1-\epsilon}`$, tending to zero uniformly as $`Q,X\to\infty`$. On the other side each q has small miss probability by Corollary 2. These conclusions concern the same deterministic set of good targets for all cutoffs. They are not an assertion about simultaneous coverage by one root.
