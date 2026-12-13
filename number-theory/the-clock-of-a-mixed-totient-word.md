# The clock of a mixed totient word
## A random Poisson profile for the size of every order of Euler and Carmichael iteration

> **导读**　在文中逐模素数分布假设 A 下，对随机整数或素数，所有长度至多 $(\log\log x)^2$ 的 Euler 与 Carmichael 运算次序共用一张泊松质量表；参数含同一个非退化随机平移。由此可把纯 Carmichael 迭代抵达给定正幂的首时刻定位到整数，不能将目标替成 1。本文为研究稿，未经同行评议。

### 1. Statements

Write $\varphi$ for Euler's totient and $\lambda$ for the exponent of the group of units. Both fix 1. For a word $W$, number its operations **in execution order** from 1, and write $\Lambda(W)$ for the set of indices at which the operation is $\lambda$. For example, $\lambda(\varphi(n))$ has $\Lambda(W)=\{2\}$.

Take $N$ uniformly in $(x,2x]$, either among primes or among integers. Put

```math
L=\log x,\quad T=\log L,\quad r=T-\log T,\quad
 d=\begin{cases}0&\text{prime sample},\\1&\text{integer sample}.\end{cases}
```

For $u\ge0$ write $p_u(k)=e^{-u}u^k/k!$ on the nonnegative integers, zero elsewhere. Use a point mass at zero if $u\le0$.

Our arithmetic input is **A**, the progression estimate in [Independent Pratt fragmentation, §3 (5)][F]. For every $\epsilon,R>0$, outside one set of moduli with $O_{\epsilon,R}(Q/(\log Q)^R)$ members up to Q, the estimate

```math
\pi(y;b,1)=\frac{\operatorname{li}(y)}{\varphi(b)}
             (1+O_{\epsilon,R}((\log b)^{-1/2+\epsilon}))
       \qquad (b\ge 2,\ y\ge b\exp(\sqrt{\log b}))
```

holds simultaneously in y. This is [Bansemer–Breyer, Theorem 4.1][BB] for the indicated parameters, **conditional on T1(1)**. We do not verify the hypothesis. Our results for iterations are conditional.

**Theorem 1.** Assume A. There is an absolutely continuous, nondegenerate law D, the same for both samples, such that one can couple N with a variable of this law and obtain, for every fixed $C>0$,

```math
\sup_{|W|\le CT}
 \left|\frac{\log W(N)}{\log N}-1+
              \sum_{j\in\Lambda(W)}p_{r+D}(j+d-1)\right|
                         =o_{\mathbb P}(T^{-1/2}).                    \tag{1}
```

The coupling is allowed to depend on x; D has the fixed law in §3. In fact the supremum may run up to $T^2$. It includes words chosen after seeing N. There is no restriction to the large-prime part of the output.

For instance define $R_h=\log\lambda^{h-d}(N)/\log N$ for $h\ge d$, with superscripts denoting iteration. In either sample, uniformly over the indicated integers h,

```math
\sup_{h\ge d}\left|R_h-\sum_{k\ge h}p_{r+D}(k)\right|
                   =o_{\mathbb P}(T^{-1/2}).                         \tag{2}
```

Thus $R_{\lfloor T+z\sqrt T\rfloor}\to\Phi(-z)$ in probability for each real z, with $\Phi$ the standard normal distribution function. The random translation is needed for the next term. If $0<a<1,\ u=\Phi^{-1}(a)$, then in this coupling, with probability tending to one,

```math
\min\{j\ge0:\lambda^j(N)\le N^a\}
   =\left\lceil r-u\sqrt r+\frac13+\frac{u^2}{6}+D\right\rceil-d.     \tag{3}
```

The statement holds jointly for finitely many a. These are times to reach **fixed positive powers**, not the time to reach 1.

[Martin–Pomerance, Theorem 1][MP] and [Harland, pp. 1–2, Theorems 1–2][H] study much finer relative losses at **fixed** iteration counts, including mixed words in the latter paper. Formula (1) addresses a different range and would not recover their asymptotics there. [Bansemer–Breyer, companion §8][BC] treats, among other things, primes at fixed levels of predecessor trees and lower bounds for the number of iterations to 1. The preceding [fragmentation note][F] compares full records above a power cutoff and obtains a growing-depth lower bound on the common log mass. Here the transition is around depth T, well past the direct range of that full-record comparison. No priority is claimed.

### 2. The crossing measure

Make a tree starting at N. From a prime p use the factors of $p-1$, **with multiplicity**; only at an integer root use the factors of N itself. Duplicate all occurrences, even where two branches reach the same prime. Assign mass $\log q/\log N$ to each occurrence q, with mass 1 at the root. A random path chooses each child with probability its mass divided by the parent's; it dies with the leftover probability. Thus the chance of visiting an occurrence is its mass. At the integer root the transition has no loss, and is not an operation of the word.

Use three thresholds, all powers of two, choosing their logarithms to within $\log 2$:

```math
\begin{split}
 J_-=\log Y_-&=T-8\log T+O(1),\\
 J_+=\log Y_+&=T+(\log T)^3+O(1),\\
 U=\log Z&=T^{200}+O(1).
 \end{split}                                                       \tag{4}
```

Let $\nu_i$ be the probability, **conditional on N**, of first arriving at $q\le Y_-$ at depth i, counting death as arrival. It is a probability distribution on the positive integers. At an integer root the first step has index 1, so the j-th operation brings the tree to depth $j+1$.

We prove two assertions, with $\|\cdot\|_1$ denoting the sum of absolute values:

```math
\begin{split}
 &\big\|(\nu_i)_{i\ge1}-(p_{r+D}(i-1))_{i\ge1}\big\|_1
                 =o_{\mathbb P}(T^{-1/2}),                         \tag{5}\\
 &\sup_{|W|\le T^2}
  \left|\frac{\log W(N)}{\log N}-1+\sum_{j\in\Lambda(W)}\nu_{j+d}\right|
                 =o_{\mathbb P}(T^{-1/2}).                         \tag{6}
 \end{split}
```

In (5) we only need to sample a polynomial number of paths. We hand over from one regime to another at Z. A crossing of Z may be labelled by an arbitrary test of its **actual prime**: at that point its ideal sampling is finished. The errors below Z need not be as small as the right side of (5); they are convolved with a smooth distribution of crossing times. For (6) the two lower thresholds in (4) have separate jobs. Below $Y_-$, new mass from the large primes almost disappears in a $\lambda$ step but accumulates in a $\varphi$ step. Above $Y_+$, almost no mass is lost to duplicate occurrences. We must show that little mass ever visits the intervening strip, not just that there is little at a given depth.

### 3. Time smoothing in the ideal tree

Independently at each vertex split its log weight a into $aP_1,aP_2,\ldots$, where P has law ${\rm PD}(1)$, the decreasing rearrangement of pieces broken off successively by uniform fractions of the remainder. Start with log weight L. Write $w_v$ for log weight divided by L and $S_v=-\log w_v$. A path chosen by mass has independent exponential increments of mean one in S, since the proportion intensity is $dt/t$ for $0<t<1$; see [F, §2][F]. At the first crossing below log weight U, its time and its new log weight have laws

```math
1+\operatorname{Poi}(\log(L/U)),
                    \qquad \operatorname{Unif}(0,U),              \tag{7}
```

independently. These are unconditional laws, by the arrival times and forward excess of a rate-one Poisson process. Conditional on the tree the law is random.

Set

```math
D_m=\sum_{|v|=m}w_v(m-S_v).
```

This is a mean-zero martingale. A one-step increment at a vertex before scaling is $1+\sum_i P_i\log P_i$, of finite second moment by Jensen and the exponential law. Since $\mathbb E\sum_{|v|=m}w_v^2=2^{-m}$, the martingale converges in mean square to a variable D. In distribution

```math
D=V D'+(1-V)D''+V+V\log V+(1-V)\log(1-V),
```

where V is uniform on $(0,1)$, and $D',D''$ are independent copies independent of V. Indeed the first split gives $1+\sum_i P_i(\log P_i+D_i)$ with independent copies $D_i$, by mean-square convergence. Separate the first broken stick and use the same identity on the remainder. Conditional on the two copies the displayed function is strictly convex in V with derivative nonzero except at one point, proving absolute continuity.

We record a smoothing fact. Write $P_s$ for the sequence $p_s$ on the integers, $\tau_j$ for translation by j towards larger indices, and $\Delta=\tau_1-1$. Then

```math
\frac{d}{ds}P_s=\Delta P_s,\qquad
  \|\Delta P_s\|_1\le s^{-1/2},\qquad
  \|\Delta^2 P_s\|_1\ll s^{-1}\qquad(s>0).                          \tag{8}
```

The first difference is $p_s(k)(k-s)/s$. For the second bound on differences one may also convolve the two first differences at $s/2$.

Put $m=\lceil60\log T\rceil$. Suppose the path on reaching weight $a\le U$ is assigned an additional nonnegative integer delay with distribution $K_a$, possibly depending on x. Allow one independently sampled mark per crossing occurrence, so the delay law can be conditional on that mark. In formulas $K_a$ denotes its **mean** over the mark, given a. Suppose

```math
\frac1U\int_0^U\|K_a-K_a^0\|_1\,da=o(1/\log T),\qquad
 \frac1U\int_0^U\sum_{\ell>b}(K_a(\ell)+K_a^0(\ell))\,da
                                  =o(T^{-1/2}),                    \tag{9}
```

where $b=\lceil2000\log T\rceil$ and $K_a^0$ is the additional ideal time to reach log weight at most $J_-$: zero for $a\le J_-$, otherwise $1+\operatorname{Poi}(\log(a/J_-))$.

**Lemma 2.** In the marked ideal tree the law of the total time conditional on the tree and marks differs in $\ell^1$ from $\tau_1P_{r+D}$ by $o_{\mathbb P}(T^{-1/2})$.

**Proof.** Condition first only on the splits producing generation m. Apart from vertices with $S_v>T/2$, whose total expected mass is exponentially small by the gamma law, these vertices are still above U. Replace the conditional-on-tree contributions of their independent subtrees by their conditional means. On the first $I=\lfloor T^2\rfloor+1$ coordinates and one overflow coordinate, the expected $\ell^1$ error is at most

```math
\big((I+1)2^{-m}\big)^{1/2},
```

by summing conditional variances of vectors of norm at most one in $\ell^2$ and then using Cauchy–Schwarz. The discarded vertices can be charged their full mass even if a crossing happened before m.

Write $s_v=\log(L/U)-S_v$. The conditional mean for a surviving vertex, before scaling by $w_v$, is

```math
\tau_{m+1}P_{s_v} *\left(\frac1U\int_0^U K_a\,da\right).
```

Here (7) applies afresh, and $s_v\gg T$. In the convolution we can replace $K_a$ by $K_a^0$ at cost $o(T^{-1/2})$. Indeed the signed difference has total sum zero. Subtract the untranslated Poisson law from each translate, using the cost $\min(2,\ell/\sqrt{s_v})$ at delay $\ell$ from (8), and apply (9). With $K_a^0$ the result is just $\tau_{m+1}P_{r_- - S_v}$ where $r_-=\log(L/J_-)=r+O((\log T)/T)$. We can replace $r_-$ by r.

By Taylor expansion and telescoping translations in (8),

```math
\tau_m P_{r-S_v}
  =P_r+(m-S_v)\Delta P_r+O_{\ell^1}((m+S_v)^2/T)
          \qquad(S_v\le T/2).
```

Averaging with the weights $w_v$, the expected remainder is $O(m^2/T)$ by the gamma moments, and the omitted tail of the linear term is exponentially small. Replace $D_m$ by D, then use (8) again to replace $P_r+D\Delta P_r$ by $P_{r+D}$, with error $o_{\mathbb P}(T^{-1/2})$. The approximating law gives negligible mass past I by the ordinary Poisson tail and tightness of D. Thus the overflow mass is negligible as well and the comparison holds on the entire line. $\square$

### 4. Sampling and handing over the prime names

A log cell has width $c=\log 2$, corresponding to a dyad $(y,2y]$, with lower log endpoint $M=\log y$. The root uses $M=L$. Work first in a region $M\ge M_*\to\infty$. A **screened** mass path requests the list of children with log weight above $c\lceil M^{9/10}/c\rceil$. Given their lower cell endpoints $m_i$, choose child i with probability $m_i/(M+c)$, otherwise abort. These probabilities are minorants of the actual mass transitions in either model, and use no exact names. The thresholds will be used only until a specified lower cell is crossed. Children crossing that boundary may be included in the answer.

By [F, Lemmas 2–3 and the proof of (7)][F], each request in an ideal-to-real hybrid costs

```math
O(M^{-7/40})                                      \tag{10}
```

in variation: take $\epsilon=1/8$ and $t\asymp M^{-1/10}$. This includes ordering, ties and multiplicity. The root is uniform, a lower ideal occurrence has a secret prime name sampled with probability proportional to its reciprocal in the cell. In particular we may expand a vertex once and use the record for many paths, and we may **close** a pending occurrence, meaning that we reveal its prime instead of expanding it. Any function of that prime can then be evaluated as a mark. To recall the hybrid justification: ideal transitions precede the changed request; at this request the pending name is still secret and harmonic conditional on all revealed information and latent weights. Subsequent transitions are deterministic arithmetic given the pending names and the sampling coins. Compare the entire child list at this one request and sum. There is no assertion about harmonic conditional probabilities in an already revealed arithmetic tree.

Use A throughout with an exceptional set $\mathcal E$ for $\epsilon=1/8,\ R=2000$. Call a chosen edge to q **regular** if the child was on the screened list, has multiplicity one at that parent, $q\notin\mathcal E$, and, with p its parent,

```math
\log p\ge\log q+(\log q)^{3/4}.              \tag{11}
```

Use the same size condition at an integer root. In a single arithmetic split with harmonic prime parent, or at a uniform root, the expected chance of abort in the minorant sampling or of using a nonregular edge is $O(M^{-1/10})$. In detail, the mean omitted ideal mass is $O(M^{-1/10})$ by the one-child intensity, and rounding the retained probabilities costs $O(M^{-9/10})$. The abort estimate transfers by (10). A failure of (11) lies in a terminal band of relative log width $O(M^{-1/4})$; the chance of any such retained child is $O(M^{-1/4}+M^{-7/40})$ by the same intensity and comparison, allowing a cell at the edge. Repetitions cost $O(M\exp(-M^{9/10}))$ by counting multiples of squares. Exceptional children cost at most

```math
O\left(M\sum_{q\in\mathcal E,\ q>\exp(M^{9/10})}1/q\right)
```

by counting multiples, negligible by partial summation.

Consequently, during at most n steps before leaving $M\ge M_*$, the **expected** mass discarded in arithmetic by screening, rounding or rejecting nonregular edges is

```math
O\big(n M_*^{-1/10}+n^2 M_*^{-7/40}\big).               \tag{12}
```

For clarity, sample the screened path up to each step without any regularity test. At that step close the current vertex and compute its one-step bad probability from its prime; the comparison through the preceding steps costs $O(n M_*^{-7/40})$. At the root use the uniform estimate directly. Summing gives (12), because the minorant can be obtained by thinning the true mass transition, counting all remaining probability including death as abort. The estimate is also valid for a harmonic starting cell. No name at an intermediate vertex of a continuing sampled path was required in this argument.

**The handover.** Stop the upper part of a path at the first log weight at most U. At that occurrence with name q use as mark the whole distribution of the additional arithmetic time to reach a prime at most $Y_-$ or die, starting from q. If already there use zero delay. In the ideal tree use a harmonic prime in the crossing cell, independently at each crossing occurrence, with the same arithmetic mark. Denote the mean mark at ideal log weight a by $K_a$, using a zero delay also for any empty cell below $J_-$.

We can couple the arithmetic and ideal conditional time distributions, **including** these delays, up to I with overflow, to within $o_{\mathbb P}(T^{-1/2})$ in $\ell^1$. Indeed use $\lceil T^8\rceil$ independent paths given the tree and marks, stopping each by depth I. Use the screened probabilities in the upper part, not in the marked part. Return a special symbol at abort. The two sampled records can be made equal except with probability $O(T^8 I U^{-7/40})=o(1)$ by (10). A repeated request uses the same answer, including the crossing name. Given a tree with its marks, the paths can still be sampled independently; use fresh delay coins. In each experiment the expected empirical $\ell^1$ error is $O(\sqrt{(I+2)/T^8})$. Screening itself has expected cost $o(T^{-1/2})$ in either law by (12) and the ideal estimate. This proves the coupling claim by lifting a coupling of the sampled records to the full experiments. In particular D from the ideal tree can be used on the same space.

We will also use the following consequence for a single path: any test bounded by 1 of its crossing prime, conditional on crossing by I, **with the test taken as zero if there is no such crossing**, has arithmetic expectation differing from the ideal one by $o(T^{-1/2})$. This is an unnormalized assertion. For nonnegative tests we may upper bound the ideal expectation by ignoring the time constraint, hence by using the uniform a of (7). In particular it costs $o(T^{-1/2})$ to discard upper paths with any nonregular edge, and the mass not crossing by I is negligible by (7) and (12).

### 5. The lower band: powers, visits and delays

Here we average the arithmetic marks from §4. For $a\le J_-$ both delays in (9) are zero. For $J_-<a\le U$ the starting cell has $M\ge J_-$. Up to b steps or arrival at $Y_-$, use (10), (12) with $M_*=J_-$. On the ideal side the threshold $Y_-$ is a cell boundary, so crossing for the unrounded path gives $K_a^0$. This proves that the two laws **with overflow at b** differ by $O((\log T)^2 T^{-1/10})$ in $\ell^1$. The ideal overflow probability is $O(T^{-10})$ by the exponential moment at 1 in (7), as $\log(U/J_-)\le201\log T$. In particular the first bound in (9) already follows, since a tail costs at most its total mass.

We need a better estimate for the arithmetic overflow on average. We also need the chance of *ever* entering

```math
Y_-<q\le Y_+                            \tag{13}
```

to be $o(T^{-1/2})$. Directly adding the errors in (10) would be too expensive. The following estimates are for a uniform $a\in(0,U)$ with the harmonic starting name of §4. By the prime number theorem the initial measure on $Y_-<p\le Z$ is bounded by a constant times $\mu(p)=1/p$: the log cell has probability $c/U$ and reciprocal prime mass $\gg1/M$. We can ignore repeated children above $Y_-$ during b steps at negligible cost. Indeed for a fixed starting dyad the probability of such a square anywhere in these generations is at most

```math
O\big((U+3)^{b+3}/Y_-\big).
```

Sum $q^{-2}$ over $q>Y_-$; each step up from modulus d costs at most $(U+2)/d$ in reciprocal weight by counting $md+1$, and normalization of the starting dyad costs $O(U)$.

On the primes of the lower band $Y_-<p\le Z$, use the substochastic transition

```math
K(p,q)={\bf1}_{q\mid p-1}\frac{\log q}{\log p}
```

with a **single** copy. A path not using a repeated edge has precisely the indicated weight. Split K into G and B. In G require only $q\notin\mathcal E$ and $\log p\ge v+\sqrt v$, where $v=\log q$; B contains the other entries. These are not the regularity conditions (11).

For $j=1,2$ let $\mu_j(p)=1/(p(\log p)^{j-1})$, so $\mu_1=\mu$. We have

```math
\mu_j G\le (1/j+O(T^{-3/8}))\,\mu_j,\qquad
 \left\|\frac{\mu B}{\mu}\right\|_{L^2(\mu)}
                      \ll T^{-1/2}(\log T)^{3/2}.                 \tag{14}
```

For the first estimate, at a nonexceptional q apply A by partial summation to

```math
qv^j\sum_{\substack{p\equiv1\bmod q\\p\ge\exp(v+\sqrt v)}}
                                 \frac1{p(\log p)^j}.
```

The main integral is bounded by
$(q/\varphi(q))v^j\int_{v+\sqrt v}^\infty u^{-j-1}du$; the relative-error bound of A contributes $O(v^{-3/8})$ in absolute size, including the lower endpoint.

For the second estimate, exceptional q give negligible cost: the ratio is $O(1+U)$ there by the trivial multiplier sum and $\mu(\mathcal E\cap(Y_-,Z])\ll J_-^{1-2000}$. On a dyad $y<q\le2y$, $M=\log y$, the remaining ratio is bounded by

```math
\sum_{\substack{2\le m\le e^{2\sqrt M}\\
                                      mq+1\ {\rm prime}}}1/m .
```

Square and sum with weight $1/q$. For distinct $m,n$ the three forms $q,mq+1,nq+1$ are prime for at most $O(y(\log M)^3/M^3)$ choices; on the diagonal the two-form bound is $O(y(\log M)^2/M^2)$. These follow from [Tight links, §2 (6)][S] with determinant product at most $\exp(O(\sqrt M))$, using Mertens for its ratio to the totient. In fact the primes dividing any integer $D\le e^{O(M)}$ give $D/\varphi(D)\ll\log M$ by splitting at M. The two reciprocal sums off the diagonal cost $O(M)$ together and the diagonal sum is bounded. Thus the contribution is $O((\log M)^3/M^2)$. Sum in M, with mesh c, to get (14).

In particular on functions $G^i$ has $L^2(\mu)$ norm $O(1)$ for $i\le b$, by Jensen and the first bound. Also

```math
\|B{\bf1}\|_{L^2(\mu)}^2
   \le\mu B{\bf1}\ll T^{-1/2}(\log T)^2
```

by the second bound and $\mu{\bf1}\ll\log T$. For two specified first B steps, before which and between which all steps are G, the probability cost is at most

```math
O(\mu G^i B G^j B{\bf1})
                   \ll T^{-3/4}(\log T)^{5/2}.
```

Summing over $O(b^2)$ choices is $o(T^{-1/2})$. Visits to (13) before a second B step cost at most

```math
O\left(b\mu(E)+b^2\left\|\frac{\mu B}{\mu}\right\|_2
                              \sqrt{\mu(E)}\right)
                    =o(T^{-1/2}),                                 \tag{15}
```

where E denotes (13) and $\mu(E)\ll(\log T)^3/T$ by the prime number theorem. This includes a visit at the starting point.

For survival for b steps with at most one B, there must be a consecutive stretch of at least $(b-1)/2$ G steps. For an initial such stretch use

```math
\mu G^i{\bf1}\ll U(0.51)^i
```

by (14) for $j=2$. If the long stretch is after B, use

```math
\mu G^\ell B G^i{\bf1}
        \ll \left\|\frac{\mu B}{\mu}\right\|_2\sqrt{U(0.51)^i},
```

by Cauchy–Schwarz and $0\le G^i{\bf1}\le1$. The choice of b beats even the factor U. Thus the arithmetic overflow has average $o(T^{-1/2})$, proving (9). The handover and Lemma 2 now prove (5), including the removal of overflow at I.

We have also proved a fact for the actual root N. Up to depth I, we may charge to discarded paths the first occurrence of any of these events:

* a nonregular edge in the upper part, down to and including the crossing of Z;
* a visit to (13), a repeated child above $Y_-$ on the lower path, or more than b steps below the handover before arrival at $Y_-$.

The total conditional mass of these paths is $o_{\mathbb P}(T^{-1/2})$, by (12), (14)–(15), the single-test consequence of §4 and Markov's inequality. A visit to (13) cannot occur before crossing Z. We may also charge any natural death before hitting the threshold: at most $O(I/Y_-)$ mass, since a prime $p>Y_-$ loses only $\log(p/(p-1))/\log p$ in its split. For the b-step rule, a path still above $Y_-$ at b may be charged immediately.

### 6. Counting possible mergers

We must still control different good paths ending at the same large prime. We cannot do this just by a coupling of a few sample paths. We estimate the **log mass** of collisions rather than their probability of occurring somewhere.

For a prime root, at negligible probability cost, impose one extra condition. For every pair of distinct children a and b' on the screened list at the root require

```math
ab'\notin\mathcal E,\qquad
                 \log(ab')\le L-L^{3/4}.                           \tag{16}
```

For the exceptional products use $O(L\sum_{d'\in\mathcal E,\ d'>\exp(L^{9/10})}1/d')$, counting each product only once. For the upper strip use (10) and the ordered two-child intensity ${\bf1}_{u+v<1}du\,dv/(uv)$ in normalized proportions. The two proportions are at least $L^{-1/10}$ up to rounding, and their sum must exceed $1-O(L^{-1/4})$; the mass is $O(L^{-1/4}\log L)$. This proves (16) with probability tending to one. There is no such obligation at an integer root.

For $q>Y_+$ and $v=\log q\le H\le L+1$, consider upward paths from q through primes at most $e^H$, satisfying the upper-part restrictions in reverse, or just nonexceptionality of the smaller prime and (11) at each step. Including the path of zero length, their reciprocal weight, charging $1/p$ at the last prime p, is at most

```math
\frac{2H}{qv}.                      \tag{17}
```

Prove this by descending induction in q. For an exceptional q there is no step. Otherwise the required estimate after using the inductive hypothesis is

```math
\frac1q+2H\sum_{\substack{e^{v+v^{3/4}}\le p\le e^H\\p\equiv1\bmod q}}
                    \frac1{p\log p}\le\frac{2H}{qv}.
```

If the interval is empty this holds. If not, after multiplying the sum by q, A and partial summation bound it by

```math
\frac q{q-1}\left(\frac1{v+v^{3/4}}-\frac1H\right)
                          +O(v^{-1-3/8})\le \frac1v-\frac1H .
```

The larger gap in (11) provides the strict saving here.

Now allow at the beginning of the upward route at most b unrestricted steps within the lower band, and a step from that band out to an upper parent. Such a crossing step in the actual path must obey the upper rules; it is included in (17). Thus the bound for either arm of a fork, ending anywhere below log H in the sense $\log p\le H$, is

```math
\frac{F H}{qv},\qquad
          F=\exp(C_1(\log T)^2),                                  \tag{18}
```

where $C_1$ is an absolute constant. Indeed unrestricted lower steps cost at most $U+2$ each in the multiplier sum, and the denominator $\log p$ at the start of (17) is at least v. The bound allows the upper part to be empty.

For a prime a immediately below the root, the probability of divisibility by a in the root's split is $O(1/a)$ if the final link obeys the upper rules. For a prime root this follows by A at $2x$, since $2x\ge a\exp((\log a)^{3/4})$ when the link is possible. For an integer root it is trivial. With two distinct prime children the corresponding bound is $O(1/(ab'))$ using (16), or trivially for integers. Hence for a specified nonroot prime p of log size in $(H/2,H]$ the sum of probabilities of permitted paths from the root down to p is at most

```math
O(FL/(Hp)),                         \tag{19}
```

by applying (18) to the trunk up to the child just below the root, allowing the empty trunk.

Fix q and consider pairs of distinct retained paths ending at q; at every retained step above $Y_+$ there is no sibling repetition. The two arms begin below their fork with distinct primes $a,b'$. For the fork at the root, apply the two-child bound and (18) twice to obtain $O(F^2 L^2/(qv)^2)$ in expected pair count. For a nonroot fork p in the band of (19), the remaining sum over p uses

```math
\sum_{\substack{p\le e^H\\p\equiv1\bmod ab'}}\frac1p
                        \ll \frac{1+T}{ab'} .
```

Indeed apply the one-form upper sieve to $mab'+1$ for $m\le R$, obtaining $O(R/\log(2R))$ uniformly since $ab'/\varphi(ab')\ll1$, and sum by partial summation. As usual one may first count the $O(R^\xi)$ inputs with prime value at most the sieving limit $R^\xi$ separately, for a sufficiently small fixed $\xi>0$. Combine this with (19) and (18) twice to get
$O(F^3 L H(1+T)/(qv)^2)$.
There is no assumption of independence: given the arms their divisibility constraints at the fork are simultaneous, and additional restrictions can only reduce the count. In particular arms meeting again are allowed. A proper extension of a path cannot end at the same prime.

Sum over H by successive halvings from $L+1$, multiply by the log mass $O(v/L)$, and sum over $q>Y_+$. The expected total duplicate mass on (16) is at most

```math
O\left(F^3 L(1+T)\sum_{q>Y_+}\frac1{q^2\log q}\right)
                           =o(T^{-1/2})                            \tag{20}
```

by (4). This bound is why the upper edge of (13) has a growing correction in its logarithm. At every depth we can now delete all but one occurrence of each repeated large prime, deleting with that occurrence its entire subtree. Even the sum of the masses so deleted is $o_{\mathbb P}(T^{-1/2})$, by (20) and the fact that descendant mass cannot increase.

### 7. What the two operations do at the crossing

We give the deterministic accounting to pass from the tree to **all** words. We use one further high-probability event: no power $q^j$ with $j\ge2$ and $q^j>\exp(T^4)$ divides the initial integer or a prime predecessor in the first I steps. Indeed

```math
\sum_{\substack{q^j>\exp(T^4),\ j\ge2\\q^j\le2x}}
                              q^{-j}\ll L e^{-T^4/2}
```

by integral comparison for each j. Each step to a parent costs at most $L+2$ in the reverse harmonic sum, and converting reciprocal weight to root probability costs $O(L)$. Allowing all lengths up to I thus costs only $\exp(O(T^3))$ in front of $e^{-T^4/2}$. For this existence test it suffices to consider distinct-child paths. In the integer case include direct divisibility as the top step.

After the deletions of §§5–6, use the remaining tree to depth I, stopping each branch at its first small prime, meaning $q\le Y_-$. Equivalently, at a large parent keep all its small children as terminal factors, even if a screening rule would have dropped them. This last convention only reduces the mass discarded. At a large parent p let $u_p$ denote the complete small part of $p-1$, or of N for the initial integer split. Thus $u_p$ includes multiplicities. All remaining internal vertices and other surviving children are large, meaning $q>Y_+$, and these primes are distinct within each generation. At depth i let $A_i$ be the product of the retained large primes and $B_i$ the product of the $u_p$'s from the preceding depth. Empty products are 1. For the integer root use $A_0=N$ formally; it is only split once, without applying either arithmetic operation.

For $1\le i\le I$ put

```math
e_i=\log A_{i-1}-\log A_i-\log B_i\ \ge0 .
```

This includes the natural log loss at every split. From §§5–6, charging only the first deletion on a branch,

```math
\frac1{\log N}\sum_{i=1}^I e_i=o_{\mathbb P}(T^{-1/2}),
 \qquad
 \sum_{i=1}^I\left|\nu_i-\frac{\log B_i}{\log N}\right|
                           \le\frac1{\log N}\sum_{i=1}^I e_i.       \tag{21}
```

For the second assertion, the retained terminal small occurrences are actual first crossings with their full weights; all missing crossing probabilities, including death, are charged to the discarded mass.

We implement a word by a lower divisor $A_i S_i$ of its true value after $i-d$ operations. Start with $S_0=1$ for primes or $S_1=B_1$ for integers. All prime factors of the S's are small. At an actual operation bringing us to depth i, use

```math
S_i=\begin{cases}
      \varphi(S_{i-1}) B_i,&\text{operation }\varphi,\\
      \lambda(S_{i-1}),&\text{operation }\lambda .
                       \end{cases}                               \tag{22}
```

The divisor assertion follows by induction. Large parents are distinct, and distinct retained large children of those parents occur in the product of their predecessors and also in its least-common-multiple counterpart $\operatorname{lcm}_p(p-1)$. The input $S_{i-1}$ is coprime to $A_{i-1}$. Both operations preserve divisibility.

Here are explicit bounds for the possible logarithmic errors. For $f=\varphi,\lambda$ and $a\mid b'$,

```math
f(b')/f(a)\le b'/a .
```

This follows by surjectivity on unit groups and the bound $b'/a$ for the kernel, also bounding the change of exponent. The previous error is therefore not amplified. For $\varphi$ the error added by deleting omitted children is at most $e_i$. For $\lambda$ the additional error is at most $e_i+\log\operatorname{lcm}_p u_p$: the omitted large or intermediate factors can be charged to their product, and **only** the lcm of the new small contributions is needed. By the power event the latter term is at most $Y_- T^4$. Finally each old small part loses at most $O(Y_-\log(2Y_-))$ in its log under either map. Indeed $\lambda(S)$ contains $q^{a-1}$ for each odd $q^a\parallel S$, and loses at most two factors of 2. By (4), even after I steps all these errors together, apart from $\sum e_i$, are $O(L/T^2)$.

Thus up to $o_{\mathbb P}(L/\sqrt T)$, uniformly in the word and length, the log output is the log of its retained large part plus the sum of $\log B_i$ at all $\varphi$ steps so far, including the formal initial split for integers. The $\lambda$ steps contribute no new small mass at this precision. Telescoping the definition of $e_i$ and using (21) proves (6), hence (1). $\square$

### 8. Reading the clock

For the pure word, (1) proves (2) through $\lfloor T^2\rfloor$, since the missing index zero in the integer case has mass $e^{-r-D}$ when $r+D>0$. The remaining values follow by monotonicity and the Poisson tail. Also, for **every** integer N the gcd over all words of the same length j equals $\lambda^j(N)$: the latter divides every output by induction and is itself one of the outputs. Thus (2) is also the common-divisor profile.

For $h=r+O(\sqrt T)$ put $z=(r-h)/\sqrt h$ and denote the standard normal density by $\phi_0$. Then

```math
R_h=\Phi(z)+\frac{\phi_0(z)}{\sqrt h}
                  \left(D+\frac{1-z^2}{3}\right)
                                   +o_{\mathbb P}(T^{-1/2}),       \tag{23}
```

uniformly in bounded standardized windows. Indeed the tail on the right side of (2) is the probability that a sum of h mean-one exponentials is at most $r+D$ on $r+D>0$. Its standardized density at t is

```math
\phi_0(t)\left(1+\frac{t^3/3-t}{\sqrt h}
                    +O((1+|t|^6)/h)\right)
                      \qquad (|t|\le h^{1/12}),
```

by Stirling and Taylor expansion of the gamma density. The tails outside this range are exponentially small in $h^{1/6}$ by the exponential moment. Integrate and shift by $D/\sqrt h$, first on bounded D, then by tightness. This proves (23) and the stated leading profile. To solve for the threshold put $h=r-u\sqrt r+b'$ with bounded $b'$. The coefficient of $\phi_0(u)/\sqrt r$ in $R_h-a$ is

```math
D+\frac13+\frac{u^2}{6}-b'.
```

For a fixed a the crossing location on the right of (3) before taking the ceiling stays away from integers except on events of arbitrarily small probability as the requested distance goes to zero, uniformly in deterministic shifts. Indeed D modulo 1 has no atoms. Test the adjacent integers in (23), using tightness of D and monotonicity. This proves (3).

Finally, (1) can distinguish orderings even with exactly the same number of each letter. For $j=\lfloor T\rfloor$, applying j copies of $\lambda$ followed by j copies of $\varphi$ leaves log ratio tending to $1/2$, as does the opposite order in this symmetric choice of j. Taking instead $j=\lfloor T-\sqrt T\rfloor$ gives respectively $\Phi(1)$ and $1-\Phi(1)$. If the $\lambda$'s occupy every other index up to $2T$, the limit is $1/2$, by Poisson parity. None of these conclusions estimates an iteration count all the way to 1.

[F]: independent-pratt-fragmentation.md
[S]: tight-links-in-pratt-trees.md
[BB]: https://zenodo.org/records/24986033/files/Bansemer-Breyer_Multiplicative-functions-on-shifted-primes.pdf?download=1#page=30
[BC]: https://zenodo.org/records/24986379/files/Bansemer-Breyer_Shifted-primes-further-consequences.pdf?download=1#page=8
[MP]: https://arxiv.org/pdf/math/0406335#page=2
[H]: https://arxiv.org/pdf/1111.3667#page=1
