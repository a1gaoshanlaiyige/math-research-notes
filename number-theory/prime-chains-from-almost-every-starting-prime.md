# Prime chains from almost every starting prime
## A maximal estimate with the endpoint chosen after the start

*Research draft. No conjecture on primes in arithmetic progressions. Uses the sieve estimates in [W] and [T] specified below. No external verification or priority claim.*

> **导读**　点名起点素数 q，第一步选满足 q 整除 p−1 的素数 p，以后重复。把终点限定在 qx 以内，**不同的链分别计数**，不只数可达的终点。Ford、Konyagin 和 Luca 猜测总数对每个起点都至多是 x 的常数倍。这里处理几乎所有起点：扣除原地不动的一条链后，即使先看起点再任意挑 x，平均仍能省掉一个固定的对数幂。例外起点不能逐个排除。证明把最坏尺度相近的起点分为一组，证明每组的足够大的峰值必在所有更高尺度留下固定比例的质量，因而可把各组放到同一尺度结账。

### 1. Statement

Use the convention of [Ford, Konyagin and Luca, §§1.1–1.2](https://arxiv.org/pdf/0904.0473#page=1). A prime chain from q to p is a finite list of primes starting at q and ending at p, with each entry dividing the next one minus one. Write $`C_q(p)`$ for the number of such chains, counting the singleton. Put

```math
     N(x;q)=\sum_{p\le qx} C_q(p),\qquad
     D_q=\sup_{x\ge1}\frac{N(x;q)-1}{x}.
```

Choose q uniformly from the primes in $`\mathcal Q=(Q,2Q]`$, and put $`R=\log Q/\log 2`$. Throughout, log itself is natural.

**Theorem 1.** There is an absolute $`c>0`$ such that

```math
                 R^{-1}\ll\mathbb E_q D_q\ll R^{-c}.                    \tag{1}
```

In particular, outside a **single** set of starting primes of relative size $`O(R^{-c/2})`$, for all real $`x\ge1`$

```math
                     N(x;q)\le 1+xR^{-c/2}.
```

This is a density-one version of [their Conjecture 1, p. 3](https://arxiv.org/pdf/0904.0473#page=3), not the assertion for every starting prime. The supremum is **inside** the average. We have not identified its precise order. The lower bound follows already from the two-entry chains with $`x=Q^3/q`$, by [Bombieri–Vinogradov, Vaughan, pp. 1–3](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=3) at moduli at most $`2Q`$, followed by the prime number theorem. Indeed $`\sum_q q\pi(Q^3;q,1)/Q^3\sim \#\mathcal Q/(3\log Q)`$, where here and below set sizes in prime intervals count primes.

**Corollary 2.** Let $`B_q=\prod_{p:C_q(p)=0}(1-1/p)^{-1}`$ as in [T]. Then

```math
                 \mathbb E_q(Q/B_q)\ll R^{-c}.                         \tag{2}
```

For a prime P chosen independently through X or on $`(X,2X]`$, the probability of a **nontrivial** chain from q to P, conditional on q, is $`O(D_q\log(2X)/q)`$. The same holds for a nontrivial chain to some prime divisor of a uniform integer in either sample. Thus the joint bounds have a saving $`R^{-c}`$ over $`\log(2X)/Q`$. For the direct appearance of q itself, add $`\Pr(P=q)`$ or $`O(1/q)`$, respectively. In combination with [T, Theorem 1], the lower and upper bounds on $`B_q`$ for almost all q now both contain **positive** powers of log q times q, not necessarily the same power.

Indeed the prime bound follows by dividing the chain count by the sample size. For the integer bound use the union bound and partial summation:

```math
          \sum_{q<p\le Y}C_q(p)/p\le(D_q/q)(1+\log Y).
```

Taking $`Y=\exp(q/D_q)`$ and including the singleton, Mertens' product gives $`B_q\gg q/D_q`$ when $`q/D_q\ge2`$, which is all we need. One can take $`B_q=\infty`$ if $`D_q=0`$.

Here are the two companion references:
- [W, *The weighted span of a Pratt tree*](the-weighted-span-of-a-pratt-tree.md), Lemma 3 for $`h=1`$ and its proof, in particular (6)–(9).
- [T, *When a named prime enters a Pratt graph*](when-a-named-prime-enters-a-pratt-graph.md), (5)–(7) and the one-sided truncation argument in §4.

We will use neither the conclusion on span nor the upper bound on $`B_q`$ to prove (1). The use of a cap is related to *Contraction of logarithmic prime averages*, §5, but we need no theorem on normal orders. We prove a one-sided persistence principle rather than convergence to a constant.

### 2. Averaging and two cutoffs for short links

Use dyads $`2^n<p\le2^{n+1}`$, indexed by integers $`n\ge0`$, with prime averages $`E_n`$ and corresponding norms $`\|\cdot\|_{k,n}`$. For $`n\ge1`$ put

```math
  J_f(n)=\frac1n\sum_{0\le j<n} E_j f,\quad
  Pf(p)=\sum_{r\mid p-1}\theta_r f(r),\quad \theta_r=\log r/\log p,
  \quad f_q(p)=\frac{\log q}{\log p} C_q(p).
```

In P take distinct prime divisors. The sums defining P have mass at most one. Put $`F_G=\sum_{q\in G}f_q`$ for any set $`G\subset\mathcal Q`$, and $`F=F_{\mathcal Q}`$. The interval is an antichain for large Q since for an odd prime in it every child is at most Q. Thus by induction

```math
                f_q={\bf1}_{p=q}+P f_q,\qquad
                0\le F_G\le F\le1.
```

**Lemma 3.** There are nonnegative errors with

```math
  E_n P f_q\le C J_{f_q}(n)+e_{q,n},\qquad
  \sum_{q\in\mathcal Q}\sum_{n\ge1} e_{q,n}\ll R^{-1/10}.              \tag{3}
```

The errors are for **all** dyads together. In particular, one can select a different dyad for every q.

Write $`X=2^n`$; only $`n\ge R`$ can contribute. At the first step $`p=mr+1`$ call m small if $`m\le\exp(n^{1/8})`$; at each subsequent step call the multiplier small up to $`\exp(n^{3/4})`$. Stop at the first non-small multiplier, at the target, or after 12 steps. The chain masses along a fixed prefix to r carry weight $`\log r/\log p`$.

For a non-small first multiplier use [W, §3 (9)] with $`i=0`$. In a dyad $`V<r\le2V,\ V=2^j`$, put $`M=X/V`$, necessarily at least $`\frac12\exp(n^{1/8})`$. For $`V>X^{.2}`$, except for $`O(V n^{-10})`$ integers r, the number of multipliers is $`O(M/n)`$. For $`V\le X^{.2}`$ the same bound holds without exceptions by [W, (8)]. In the former case the cutoff here exceeds every fixed power of n, so the stated exceptional exponent is permitted. For each exceptional r count $`O(M)`$ possibilities, sum over targets using $`F(r)\le1`$, and divide by $`\gg X/n`$. The total error for this n is $`O(n^{-8})`$ over all V. The good part is bounded by

```math
           C\sum_{j<n}\frac{j+1}{n V}
                         \sum_{V<r\le2V} f_q(r)\ll J_{f_q}(n).         \tag{4}
```

If $`1\le i<12`$ steps were small, fix these i multipliers of product U. At the new step ending in r put $`M=X/(UV)`$. The $`i+1`$ prime values above r are nonproportional affine forms in the new multiplier m, with slopes $`u_v r`$ and positive constants $`c_v`$ from composing the maps $`z\mapsto az+1`$. Thus $`u_v,c_v\le (i+1)U`$. As $`U\le\exp(O(n^{3/4}))`$, all these values are at least $`X/(2U)`$, and $`M/4\le m\le 2M`$. The product of slopes and determinants is a power of r times a nonzero integer of absolute value at most $`\exp(O(n^{3/4}))`$; its ratio to its totient is $`O(1+\log n)`$, by Mertens up to n and counting the larger prime divisors separately. As $`\log M\ge n^{3/4}-O(1)`$, [W, (8)] bounds the count by

```math
                \ll M(1+\log n)^C n^{-3(i+1)/4}.
```

Summing $`1/U`$ costs $`O(n^{1/8+3(i-1)/4})`$. The resulting exponent is $`-11/8<-1`$, so (4) still applies. This is the reason for using two different cutoffs. No exceptional estimate for simultaneous high sieves is needed.

If the first 12 steps are small, sieve in the bottom prime with all 13 forms, as in [W, (6)] using (8). The proportion of roots with such a path is

```math
       \ll (1+\log n)^C n^{-12+1/8+11\cdot3/4}.
```

The masses on the stopped paths, summed over all targets, are bounded by one, so this is summable with room. If a nonempty all-small prefix of at most 12 steps actually ends in the target interval, necessarily $`n=R+O(R^{3/4})`$ by the product bound. On each such dyad the first small step alone costs $`O((1+\log n)^C n^{-7/8})`$ in prime proportion: use (8) of [W] in r for the two forms $`r,mr+1`$ and sum $`1/m`$. Summation over these dyads gives $`O(R^{-1/10})`$. This proves (3).

### 3. A relative moment estimate above a fixed cap

We record exact forms of the estimates [T, (5)–(7)] used below. For each fixed $`s\ge1`$, if z has mean at most one on every earlier dyad and $`0\le z\le n^{1/8}`$, then

```math
 \begin{split}
 E_n(1-P1)&\ll1/n,\\
 E_n\sum_{r\mid p-1}\theta_r^s z(r)&\le C/s+o(1),\\
 E_n\sum_{\substack{r\ne r',\ r,r'\mid p-1\\ r,r'\in A}}\theta_r\theta_{r'}
       &\ll d^{3/2}+d/n ,
 \end{split}                                                          \tag{5}
```

where A has prime proportion at most $`d\le1`$ on every earlier dyad. The last bound uses $`\nu=\sqrt d/10`$ if $`d>0`$; the second allows a fixed constant multiplying the pointwise envelope by the same proof ([W, Lemma 3] with a slightly larger exponent, and the small-step bound there). C is absolute. We also use, for all $`z\ge0`$ without any envelope, the one-form bound

```math
  E_n\sum_{\substack{r\mid p-1\\r\text{ on dyad }j}}\theta_r z(r)
                  \ll n^{-1} E_j z\qquad (0\le j<n/3).                 \tag{6}
```

Indeed the probability of the divisibility is $`O(1/r)`$ by [W, (8)] on the progression, and $`\theta_r\le(j+1)/n`$.

Fix a sufficiently large absolute integer k. For each fixed $`C_0\ge1`$ there is a constant B such that if $`v\ge0`$ on earlier dyads and

```math
           v^k\le n^{1/8},\qquad E_j v\le C_0,\qquad E_j v^k\le H
                  \quad(j<n,\ H\ge1),
```

then for all sufficiently large n, uniformly in H,

```math
 E_n\big((Pv)^k-(P\min(v,B))^k\big)\le H/16.                           \tag{7}
```

In particular $`E_n(Pv-B)_+^k\le H/16`$.

For clarity, the linear dependence on H matters. Write $`G_b=P\min(v,b)`$. For $`v(r)>b`$,

```math
 G_b/b\le(1+\theta_r)/2+
          \sum_{\substack{s\mid p-1\\s\ne r}}\theta_s{\bf1}_{v(s)>b/2},
                    \qquad G_b/b\le1 .
```

As in [T, §4], bound its $`(k-1)`$-st power by the first term to that power plus k times the sum. Differentiate $`G_b^k`$ and integrate from B upwards. The first term gives

```math
      E_n\sum_{r\mid p-1}\theta_r v(r)^k
                     ((1+\theta_r)/2)^{k-1}\ll H(1/k+o(1)).
```

Use (5) for $`z=v^k/H`$, with $`s=1`$ on $`\theta_r<1/2`$ where the last factor decays geometrically, and $`s=1+(k-1)/3`$ on the remainder, where $`(1+\theta_r)/2\le\theta_r^{1/3}`$.

For the sum, both labels exceed $`b/2`$, so in (5) we may take

```math
                   d=\min(1,2C_0/b,2^k H/b^k).
```

Use the second bound in $`d^{1/2}`$ and the third in d. The integral is at most

```math
     \ll k^2 2^k H\left((C_0/B)^{1/2}
                                   +(\log n)/n\right).
```

Thus choose k first, then B. This proves (7).

### 4. A summable one-sided shift

There is a constant $`K_0`$ with the following property. Suppose $`0\le u\le1`$, and on dyads with $`n\ge N`$

```math
                      u\le Pu+1-P1.
```

Take $`1\le N_-<N`$, and suppose

```math
       \|u\|_{k,j}\le\delta\quad(N_-\le j<N),\qquad
       \delta^{-k}\le N^{1/16},\qquad
       N_-/N\le c_0\delta^k,\qquad 0<\delta\le1.                     \tag{8}
```

Here $`c_0>0`$ is a sufficiently small absolute constant. For all sufficiently large N,

```math
                        E_n u\le K_0\delta\qquad(n\ge N).             \tag{9}
```

Unlike a fixed shift charged at every epoch, this bound persists for arbitrarily many epochs.

Take B from (7) with $`C_0=1`$. Choose $`\lambda>0`$ so small that $`16^{-1/k}+4\lambda<1`$. Put $`N_0=N,\ N_{i+1}=\lceil(1+\rho)N_i\rceil`$. In epoch $`N_i\le n<N_{i+1}`$ let Y be the sum of weights of children on dyads at least $`N_i`$. These have $`\theta_r\ge1-2\rho`$ for large N; by (5) with $`s=1/\rho,\ z=1`$, $`E_nY\ll \rho+o(1)`$. Fix $`\rho>0`$ small so $`2B\|Y\|_{k,n}\le\lambda`$.

We shall prove

```math
       \|(u-b_i)_+\|_{k,n}\le\delta_i\quad(N_i\le n<N_{i+1}),\qquad
       \delta_i=\delta e^{-\gamma i},\quad b_{-1}=0,\quad
       b_i=b_{i-1}+A B\delta_i.                                      \tag{10}
```

Choose constants $`J`$ large and then $`\gamma>0`$ small, with $`A=e^{\gamma J}\le2`$, $`A16^{-1/k}\le16^{-1/k}+\lambda`$ and $`k\gamma\le\frac1{16}\log(1+\rho)`$. The initial band $`[N_-,N)`$ has index $`-1`$ with radius $`\delta`$. The induction is in increasing order of n.

On earlier dyads of the current epoch and up to J preceding epochs including the initial band if within range, use $`v=(u-b_l)_+/(A\delta_i)`$ for their index l, setting v to zero elsewhere. By the induction, (8) and the choices just made, $`E_j v^k\le1,\ v^k\le n^{1/8}`$. Thus $`\|(Pv-B)_+\|_{k,n}\le16^{-1/k}`$.

The more distant epochs $`l\ge-1,\ d=i-l>J`$ contribute their positive parts divided by $`\delta_i`$. Their **combined** image under P has k-th moment

```math
        \ll\sum_{d>J}(1+\rho)^{1-d} e^{k\gamma d}
```

by Jensen using $`P1\le1`$, (6), and $`N_{l+1}/n\le(1+\rho)^{1-d}`$. Choose J large enough that these dyads all have $`j<n/3`$ and this norm is at most $`\lambda`$, using the upper bound on $`k\gamma`$. For $`j<N_-`$ allow the full bound one. By (5), (6) and Jensen the term from there plus $`1-P1`$, divided by $`\delta_i`$, has k-th moment $`O((N_-+1)/(n\delta_i^k))`$, so its norm is at most $`\lambda`$ by decreasing $`c_0`$.

Indeed in the inequality for u we can charge a baseline $`b_{i-1}`$ everywhere and an additional $`A B\delta_i Y`$ for the current epoch. Since all older baselines are at most $`b_{i-1}`$, subtracting $`b_i`$, taking positive parts and dividing by $`\delta_i`$ leaves at most $`A(Pv-B)_++ABY`$ plus the two more distant costs just estimated. Their norms sum to less than one. This proves (10). The sum of the shifts is $`O(\delta)`$, proving (9).

### 5. The whole interval and a nonconcentration bound

First we show that for some absolute $`\sigma>0`$

```math
              \sup_{n\ge1}J_F(n)\ll R^{-\sigma},\qquad
              E_n F\ll R^{-\sigma}\quad(n\ge 2R).                     \tag{11}
```

Indeed $`\sum_{j<n}E_j F`$ vanishes for $`n<R-1`$. By (3) it is at most a constant times $`(n/R)^C`$ thereafter: its increment is at most $`C/n`$ times its current value plus nonnegative terms of total $`O(1)`$, including the singleton on at most two dyads. This gives $`J_F(n)\ll R^{-1/2}`$ up to $`N=\lceil R^{1+\eta}\rceil`$ for a small fixed $`\eta>0`$. On $`N_-=\lceil2R\rceil\le n<N`$ we have $`E_n F\ll R^{-1/10}`$ by (3). Since $`F^k\le F`$, (8) holds with $`\delta=R^{-\sigma}`$ for sufficiently small $`\sigma>0`$, decreasing it if necessary. Apply (9) to F, which equals PF above $`2Q`$. This proves (11), including averages straddling the two ranges.

We now give an estimate for a **subset** of the targets whose average has a peak at a much later time. Let $`T\ge R^6`$ be an integer, $`f=F_G`$ and suppose, for a parameter m with $`T^{-a}\le m\le 1`$, that

```math
               J_f(n)\le m\quad(n\ge1),\qquad J_f(2T)\ge m/4,          \tag{12}
```

where $`a>0`$ is sufficiently small and absolute. We first prove

```math
                     E_n(f/m)^k\ll1\qquad(T/8\le n<2T).               \tag{13}
```

Put $`w=f/m`$. By (3), for $`T^{1/3}\le n\le2T`$,

```math
                           E_n w\le C_0 .
```

Here $`C_0`$ is absolute: the all-small path ending early in the target interval is impossible, and the other errors at each n are $`O(n^{-3})`$ by §2. There is no singleton on these dyads. We prove by induction for $`0\le n<2T`$

```math
        E_n w^k\le H_n=H_0'\,(2T/\max(1,n))^\xi
```

with $`H_0'`$ sufficiently large and $`\xi>0`$ small. Choose $`\varepsilon<1/4`$ first, then $`0<\xi<1/2`$ with $`\varepsilon^{-\xi}\le2`$, then $`ak<\min(\xi/4,1/32)`$. Up to $`n<\sqrt T`$ this follows from $`w^k\le T^{ak}`$. Above it $`w=Pw`$. On earlier dyads $`j<\varepsilon n`$, Jensen and (6) bound the k-th moment of their combined contribution by

```math
        \ll \frac1n\sum_{j<\varepsilon n}H_j
                    \ll \varepsilon^{1/2} H_n ,
```

uniformly for large T. On the rest $`j\ge T^{1/3}`$ for large T and $`H_j\le2 H_n`$. Thus (7) with this $`C_0`$, $`H=2H_n`$ applies to the labels restricted to these dyads, since $`w^k\le n^{1/8}`$. Their contribution has k-norm at most $`B+(H_n/8)^{1/k}`$. Take $`\varepsilon`$ so small that the first norm divided by $`H_n^{1/k}`$ is less than $`(1-8^{-1/k})/2`$, then choose $`H_0'`$ large to absorb B. This proves the induction and (13).

### 6. A peak persists

We claim that (12) implies, with absolute $`c_1,C_1>0`$,

```math
                       E_n f\ge c_1 m \qquad(n\ge C_1 T).              \tag{14}
```

First (12) gives $`\sum_{T/8\le j<2T} E_j f\ge Tm/4`$ for large T, by subtracting the prefix. From (13) and Hölder, the primes in these dyads with $`f(r)\ge m/16`$ have reciprocal mass bounded below by a positive absolute constant: the sum of their dyadic proportions is $`\gg T`$ and each such proportion at j contributes $`\gg1/T`$ times itself. Call these primes the seed. Their total reciprocal mass is $`O(1)`$.

Fix a large constant A to be chosen. For $`10T\le n<AT`$, count divisors of $`p-1`$ in the seed. The mean is bounded below by a positive absolute constant by Bombieri–Vinogradov, as all seed primes are at most $`(2^n)^{.2}`$. The second moment is bounded absolutely by the one-form progression sieve [W, (8)] on individual primes and their pair products, all at most $`(2^n)^{.4}`$. Hence on a fixed positive proportion of every such dyad a seed is hit. On a hit, $`f(p)=Pf(p)\gg m/A`$. The constants in this step are independent of A; the threshold on T may depend on A. In particular the primes there with $`f\ge c_2 m/A`$ for a fixed small $`c_2>0`$ have reciprocal mass $`\gg\log(A/10)`$, say for $`A\ge100`$.

For $`n\ge1000 AT`$ the probability of missing all these new primes is $`O(A^{-c_3})`$ with $`c_3>0`$ absolute. For completeness, for primes in any set $`\mathcal S`$ of odd primes up to $`X^{.001}`$, apply [W, (7)] to $`p\in(X,2X]`$ forbidding 0 at primes $`5\le\ell\le X^{.001}`$ and also 1 at those in $`\mathcal S`$. Use level $`X^{.01}`$; in the unrestricted product the mean log of the index is at most $`.002\log X+O(1)`$, so at least half survives. Dividing the resulting upper bound by the prime count gives $`\ll\exp(-\sum_{r\in\mathcal S}1/r)`$ by Mertens, as required.

Choose a fixed $`0<\delta<1/(2K_0)`$ with $`\delta\le1`$. Now take A sufficiently large that the last miss probability is at most $`\delta^k`$, and then $`C_1`$ sufficiently large for $`N_-=\lceil1000AT\rceil,\ N=\lceil C_1 T\rceil`$ to satisfy the ratio in (8). On every hit in this band $`f(p)\ge c_4 m/(A C_1)=:b`$ by the minimum weight of a new prime. Use

```math
                              u=(1-f/b)_+ .
```

Since f equals Pf here and later, $`u\le Pu+1-P1`$. It vanishes on hits in the initial band, so (8) holds and (9) gives $`E_n u\le1/2`$ thereafter. Hence $`E_n f\ge b/2`$, proving (14). Notice that only the first amplification required a **lower** estimate in arithmetic progressions. The second used just an upper sieve, and the infinite continuation used the summable shifts.

### 7. Grouping by the location of the maximum

For every q let $`m_q=\sup_{n\ge1} J_{f_q}(n)`$, and choose an integer $`n(q)`$ with $`J_{f_q}(n(q))\ge m_q/2`$. Group the primes by $`T\le n(q)<2T`$, where T is a power of two. Write $`G_T`$ for a group, $`m(T)=\sum_{q\in G_T} m_q`$. Positivity gives

```math
          J_{F_{G_T}}(n)\le m(T),\qquad
          J_{F_{G_T}}(2T)\ge m(T)/4 .
```

By (11), every $`m(T)\ll R^{-\sigma}`$ and thus is less than one for large Q. The groups $`T<R^6`$ contribute $`O(R^{-\sigma}\log R)`$. For larger T the groups of mass below $`T^{-a}`$ contribute $`O(R^{-6a})`$ by geometric summation.

For **all** other groups use (14) on one common dyad n later than all the resulting thresholds, possible since there are only finitely many targets. The groups are disjoint. Their total $`m(T)`$ is therefore bounded by $`c_1^{-1} E_n F\ll R^{-\sigma}`$, regardless of how far apart the peaks were. We have proved

```math
                 \sum_{q\in\mathcal Q} m_q\ll R^{-c}
```

for some $`c>0`$, which we may decrease to be below $`1/10`$. By (3),

```math
            \sum_{q\in\mathcal Q}\sup_{n\ge1} E_n P f_q\ll R^{-c}.      \tag{15}
```

On each prime dyad the count of nonsingleton chains from q to its primes is at most $`C2^n E_n P f_q/\log q`$, by the prime number theorem and the definition of $`f_q`$. Summing dyads up to $`qx`$, rounding the last one outwards, yields $`D_q\ll(q/\log q)\sup_n E_n P f_q`$. Since $`\#\mathcal Q\asymp Q/R`$, (15) proves (1).

This argument permits the endpoint scale to depend on the starting prime without requiring uniform distribution in the progression of each individual starting prime. It does not remove the exceptional set, and makes no assertion of simultaneous coverage by one terminal tree.
