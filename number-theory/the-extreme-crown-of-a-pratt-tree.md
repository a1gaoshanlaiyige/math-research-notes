# The extreme crown of a Pratt tree
## A simultaneous comparison down to every fixed logarithmic power, and the phase law of the last generation

> **导读**　考察 Pratt 树时，若只保留每一代接近最大素因子的那些分枝及其祖先，就能比整树耦合走得更深。以 Bansemer–Breyer 的有条件逐模估计为输入，对每个固定 α>0、log z≥(log x)^α，本文给出这部分整段记录的总变差比较，进而得到截断末代的混合 Gumbel 相位律和多代极值点过程。分枝随机游走的极值定理取自已有文献；这里不声称解决未截断树高。本文为研究稿，未经同行评议。

### 1. Near the edge one can go much deeper

For a prime p let the children be the distinct prime divisors of $p-1$, and iterate. We keep different occurrences along different paths. Alternatively count the children with multiplicities throughout. Use either convention, ordering by decreasing prime. The root, at generation zero, is drawn uniformly from the primes in $(x,2x]$. An integer root is also allowed, drawn uniformly from the integers in this interval with **its first split only** given by the prime factors of the integer itself.

We assume input **A** of [Independent Pratt fragmentation, (5)][F] throughout the arithmetic results. This is the residue 1 estimate from [Bansemer–Breyer, Theorem 4.1][BB], on their hypothesis T1(1). In particular it implies (AP) of [Tight links in Pratt trees][T]. We use both manuscripts. This is a conditional argument, not a verification of the underlying prime-distribution hypothesis. No priority is claimed.

Put

```math
L=\log x,\qquad T=\log L,\qquad J=\log z,\qquad r=\log(L/J),
                  \qquad L^\alpha\le J\le L,\quad 0<\alpha<1.        \tag{1}
```

Here $\alpha$ is arbitrarily small but **fixed**. Use a strict cutoff: only labels $>z$ are retained. Write $D_z$ for the last occupied generation above this cutoff. In the ideal tree start with weight L, and at each vertex of weight a take a fresh independent ${\rm PD}(1)$ split of a, i.e. rank the pieces from successively breaking off independent uniform proportions of the remainder. A weight b corresponds to a label of size $\exp b$. We give precise disclosure rules in §2.

A path first moment counts many descendants of rare roots, and is not a law for the last occupied generation. The complete-tree comparison of [F] has a different limitation: it eventually becomes expensive to reveal all siblings at every level. We prove a comparison for an observable **subtree**, simultaneously retaining the extremes at all the generations in range. In particular we obtain the following.

**Theorem 1 (last generation).** In (1), as $r\to\infty$, uniformly in integers $n\ge1$,

```math
\mathbb P(D_z<n)=
     \mathbb E\exp\{-c_* Z_\infty\exp(er-n-\tfrac32\log n)\}
                    +o(1).                                         \tag{2}
```

Here e is the base of the natural logarithm. The constant $c_*>0$ and the a.s. positive finite random variable $Z_\infty$ are those of a single branching random walk specified in §5, independent of the root convention. Thus, for $a_r=er-\tfrac32\log(er)$ and along any sequence $\{a_r\}\to\theta$, $0\le\theta\le1$,

```math
\mathbb P(D_z-\lfloor a_r\rfloor<m)
       \ \longrightarrow\ \mathbb E\exp\{-c_*Z_\infty e^{\theta-m}\}
                        \qquad (m\in\mathbb Z).                      \tag{3}
```

The phase dependence is strict. This is not a limit law for the full height: the last primes here still exceed $\exp((\log x)^\alpha)$.

In §6 we give the corresponding **point process** of the biggest generation-n prime factors, including the joint process at consecutive generations. In particular the particles are not modelled as an undecorated Poisson process of independent paths. Our input on the probability side is the existing extremal-process theorem for branching random walks. The arithmetic issue is transferring the process, rather than just transferring its mean.

### 2. The observation and its accuracy

For the comparison itself take z dyadic (a power of two). Cells, also called dyads, are $(2^j,2^{j+1}]$; report the cell of a label, or in the ideal case that of $\exp b$. In the following thresholds, round **logarithms** upwards to a multiple of $\log2$, denoting this operation by brackets $[\,\cdot\,]_+$. Set

```math
\kappa=\alpha/64,\qquad \eta=\kappa^2/10,\qquad
 h_0=\max(1,\lceil er-\eta T\rceil),\qquad
 U_i=[\max(J,L\exp(-(i+\eta T)/e))]_+\quad(i\ge1).                 \tag{4}
```

For $i\ge h_0$, $U_i=J$.

* At **each** $1\le i\le h_0$, take every path of length i ending above $\exp U_i$. Report the union of these paths, with the dyads of all their **nonroot** vertices (at the root report only the common starting range $(x,2x]$), and mark which vertices passed their respective tests. Addresses are words of child ranks in the original tree; an ancestor need not pass its own test.
* All the generation-$h_0$ vertices above z are now pending. From them continue by the rules of [F, §1][F] at cutoff z. On any pending vertex one may request its children's cells above z, or close the vertex and request its **exact prime**. The strategy may adapt to the entire returned record. It may not inspect the name and then expand that same occurrence. In the ideal experiment the name on closure is sampled in its cell with probabilities proportional to $1/q$ on the primes q, independently for each closure conditional on the cells. The continuous weights are used for splits and are not revealed.

**Theorem 2 (joint crown law).** In (1) with z dyadic the total variation distance between these records, for any such strategy, is $O_\alpha(L^{-c_\alpha})$ for some $c_\alpha>0$, uniformly in the threshold and the strategy.

The tests and all reported ancestors matter: the result sees which near-maximal labels at different generations come from the same branch. With a fixed generation as the final target one can choose z so as to close its entire visible frontier. Conversely one cannot use this theorem to see all prime names at all generations jointly. There is no assertion of a path-by-path independent arithmetic transition conditional on the exact parent.

### 3. A cheaper exploration in the ideal tree

Use a second, lower threshold at generation j:

```math
B_j=[\max(J,L\exp(-j/e-\kappa T))]_+,\quad j\ge1.
```

In particular $B_j\le U_j$, and $B_j=J$ from $h_0$ onwards. Explore in breadth-first order to $h_0$, at step j taking all children above $\exp B_j$, regardless of which $U_i$ their ancestors passed. At $h_0$ form the requested record and continue as in §2. We may keep internal data until this record is made; these data are not all returned to the observer. Cutting off smaller children preserves the original ranks of those kept.

Use one further safeguard. At any retained vertex at generation $i\le h_0$, let M be the log lower endpoint of its cell. If

```math
\log(L/M)<i/e-\kappa T,                  \tag{5}
```

abort with a special symbol. At the root $M=L$ and there is no abort. In the ideal tree with normalized weights $w_v=b_v/L$ we have

```math
\mathbb E\!\sum_{|v|=i} w_v^s=s^{-i}\quad(s>0),\qquad
 \mathbb E\,\#\{|v|=i:\ w_v>e^{-u}\}=\frac{u^i}{i!}
                   \quad(i\ge1,\ u>0).                              \tag{6}
```

Indeed the one-step expected measure in $-\log(w_{\rm child}/w_{\rm parent})$ is Lebesgue measure on the positive line; convolve, as in [F, (8)][F]. Since $M\le Lw_v$, taking $s=e$ shows the probability of any abort in the ideal exploration is at most $h_0 e^{-e\kappa T}$.

For $1\le i<h_0$, the expected number of retained ideal vertices at generation i, before the safeguard, is at most

```math
\frac{(i/e+\kappa T)^i}{i!}
            \ \le\ \exp\{(e\kappa-\kappa^2/2)T\}.                   \tag{7}
```

For the last inequality use $i!\ge(i/e)^i$ and
$\log(1+u)\le u-u^2/(2(1+u))$, with $i\le eT+1$. For $i\ge h_0$ use (6) at $s=e$; even in the full tree the sum of the expected counts above z at these generations is

```math
\le \sum_{i\ge h_0}e^{er-i}\ll e^{\eta T}.
```

Thus all work estimates can be made on ideal prefixes.

If the safeguard has not fired, at every expansion of an ideal parent at depth $j-1$ we have

```math
L^\alpha\le M\le L,\qquad
              1\ge t=B_j/M\ge \exp(-1/e-2\kappa T).
```

For $j-1\le h_0$ this follows from (5) and the nonincreasing sequence $B_j$ (with the obvious root convention). For later expansions everything is below a generation-$h_0$ cell, so the lower ratio at the last transition remains valid. Hence $t\ge M^{-1/4}$ for large x. For such a parent, a hidden harmonic prime in its cell, or the actual uniform root at the first step, has its **complete list of child names above the new boundary** within

```math
O_\alpha(L^{-3\alpha/8+4\kappa})               \tag{8}
```

in variation of the names produced by one ideal split at the actual latent weight with independent harmonic naming. This is [F, Lemmas 2 and 3][F] with $\epsilon=1/8$, including ties within dyads. In view of (7), the accumulated cost of (8) is a negative power of L.

### 4. Why the missing branches do not matter

The exploration in §3 may discard a small child which has a very successful future. One must control this on the **arithmetic** side too. We do so without assuming a law for the actual primes conditional on reaching a given stage.

Consider an expansion following a nonaborted ideal prefix, with parent at depth $j-1$ and log lower endpoint M. Suppose $B_j>J$; then $j<h_0$ and

```math
B_j\le Le^{-j/e-\kappa T}+\log2\le 0.8 M .
```

For $j>1$ use $M\ge B_{j-1}$, and for $j=1$ use $M=L$. For each $z<q\le\exp B_j$, the probability q appears as a child of an arithmetic parent sampled as in (8) is $O(1/q)$. Indeed, writing $y=\exp M$, sieve $mq+1$ for $m\le 2y/q$ by [T, (6)][T] and normalize by the dyad's prime count; $\log(y/q)\ge0.2 M$. Harmonic weights change the bound by at most a constant, and for an integer root use divisibility directly. One occurrence suffices for the event, even with repeated factors.

If such a child contributes to the observable prefix it has, for some $j\le i\le h_0$, a path of length $i-j$ to a prime $>\exp U_i$. Its label q is itself $>\exp U_i$ in that event. For any fixed i the probability is therefore at most a constant times

```math
\sum_{\exp U_i<q\le\exp B_j}
          \frac{\mathbf1_{\{D_{\exp U_i}(q)\ge i-j\}}}{q}
 \ \ll_{\alpha,A}\ (B_j/U_i)^e e^{-(i-j)}+J^{1-A} .              \tag{9}
```

Here and below empty ranges cost zero. To see the inequality, sum over whole dyads $(u,2u]$ of q. With $\ell=\log u$, their reciprocal mass is $O(1/\ell)$, and the unweighted fraction is bounded by [T, Theorem 2 (3)][T] at $s=e$, since
$\ell^\alpha\le L^\alpha\le U_i\le\ell$.
That theorem allows equality at the floor, which is sufficient here, and its height event does not depend on the multiplicity convention. Sum $\ell^{e-1}$ up to $B_j$, and use its arbitrary power saving for the remainder (we have weakened the latter in (9)). No decorrelation of overlapping arithmetic branches was used.

The first term on the right of (9) is at most
$C\exp((\eta-e\kappa)T)$, by the *two different* sizes of the offsets in the definitions of $U_i$ and $B_j$. The same bound holds for the conditional probability of a lost path to i after a full ideal split: integrate $(b/U_i)^e e^{-(i-j)}$ against $db/b$ on $(U_i,B_j]$ using (6). In particular, after the union over i, the product of the conditional failure bound and the expected number of opportunities in (7) is

```math
\ll_{\alpha,A} (1+T)^2
         \left(e^{(\eta-\kappa^2/2)T}
              +L^{e\kappa}J^{1-A}\right).                           \tag{10}
```

Take $A>2+1/\alpha$. The small quadratic improvement in (7) is the reason both the work and the risk can be paid.

Here are details of the comparison. Make a hybrid in which the first m expansions are as in §3, ideal with screening and the safeguard. After those m expansions, complete every still requested part by **ordinary arithmetic above z**, with no further screening or safeguard. This is possible by drawing independent harmonic names for the pending ideal cells; the root if still unexpanded has its stipulated law. Use the recorded true ranks of children. Before reaching $h_0$ the exploration has a fixed order; afterwards it follows the actual strategy, including closures and possible termination. In each case unrealized names of pending ideal vertices can be drawn at first need. In particular, conditional on the prefix, all latent weights, any closures so far, and a choice of the next occurrence, the still hidden name there has the correct harmonic law. A decision to expand it does not condition on any of its descendants.

Compare hybrids m and $m+1$. First screen this **one** arithmetic split. A discrepancy in the eventual observations due to this screening requires the event bounded by (9) for some i, since before $h_0$ the extra children are not visible on their own unless they pass a test or have a descendant passing one. From $h_0$ onwards there is no such screen. Now replace the screened split by an ideal split with the same boundary, using (8) on the entire retained list, including the hidden names. The common arithmetic continuation is a function of these names and the outstanding data and cannot increase variation. The new safeguard can be charged on its ideal side, once at the first abort. Crucially, in (9) the future of a removed child is **arithmetic**, not assumed independent under a fitted splitting law.

Sum the differences: the local bounds are multiplied by expected numbers of expansions of the ideal prefix, giving (7)–(10) and the abort probability from §3. One may first truncate at a deterministic number of expansions and then let it tend to infinity, since ideal work has finite expectation and the arithmetic continuation terminates. The limiting screened ideal experiment differs from the full ideal experiment by at most the ideal version of (10) and the abort probability, by using the same splits on retained branches. All errors are $O_\alpha(L^{-c_\alpha})$. This proves Theorem 2. $\square$

### 5. The last occupied generation

Write $S_v=-\log w_v$ in the full ideal tree. At generation n define

```math
V(v)=eS_v-n,\qquad
 Z_n=\sum_{|v|=n}V(v)e^{-V(v)},\qquad m_n=\tfrac32\log n\quad(n\ge1).
```

This is a branching random walk with offspring intensity given by
$v=es-1,\ ds,\ s>0$.
Thus it is nonlattice, supercritical, and in the boundary case:

```math
\mathbb E\sum_{|v|=1}e^{-V(v)}
       =\mathbb E\sum_{|v|=1}V(v)^2e^{-V(v)}=1,\qquad
        \mathbb E\sum_{|v|=1}V(v)e^{-V(v)}=0.
```

Moreover $\sum_{|v|=1}(1+V(v)_+)e^{-V(v)}$ is deterministically bounded because each term is $O(w_v)$. The same moment checks work before or after ranking siblings. Infinite offspring are allowed; see [Aïdékon, pp. 1–2][A]. The derivative martingale $Z_n$ tends a.s. to $Z_\infty\in(0,\infty)$. We use [Aïdékon, Theorem 1.1][AM] and [Madaule, Theorem 1.1][M] in the formulation of [Mallein, (1.1)–(1.5), Fact 1.1][D]. With vague convergence of point measures,

```math
\sum_{|v|=n}\delta_{V(v)-m_n}\ \Longrightarrow\
        \mathcal E=\sum_j\sum_{d\in\mathcal D_j}\delta_{\xi_j+d}.       \tag{11}
```

Conditional on $Z_\infty$ the centers $\xi_j$ form a Poisson process of intensity $c_*Z_\infty e^u\,du$, with independent, identically distributed decorations $\mathcal D_j$, independent of centers and shift, supported on $[0,\infty)$ with minimum zero. Convergence also holds for the minimum: Aïdékon gives its tightness after centering, so the minimum law follows from (11) by compact truncation and has survival function
$s\mapsto\mathbb E\exp(-c_*Z_\infty e^s)$.
In particular no equality convention at a deterministic endpoint affects the limit.

For dyadic z, if $n\ge h_0$, the existence of an occupied vertex at n above z is an observable event in Theorem 2. In the ideal experiment this event is exactly
$\min_{|v|=n} V(v)<er-n$.
Since the centered minimum has a continuous limiting law, the distribution functions converge uniformly in the real argument. For bounded n and $r\to\infty$ the same comparison with (2) has error tending to zero by the endpoint tending to infinity. If $n<h_0$, bound the nonexistence probability by that at $h_0$: when $h_0>1$, $er-h_0-m_{h_0}\ge\eta T-O(\log T)\to\infty$. This proves (2) uniformly for dyadic z. For general z bracket it between the adjacent dyadic endpoints; they change r by $O(1/J)$, and (1) holds for the rounded endpoints with $\alpha/2$ in place of $\alpha$ for large x. Use uniform continuity of the limiting survival function. Substitution gives (3), completing Theorem 1. $\square$

### 6. Extremes at and around a growing generation

Use all labels at generation n in the full arithmetic tree, not just a deterministic choice of one path. Form

```math
\mathcal E_{x,n}=\sum_{|v|=n}
         \delta_{e\log(L/\log q_v)-n-m_n},                           \tag{12}
```

where $q_v$ denotes the prime at v. A point farther to the left means a **larger** prime.

**Theorem 3 (point process and short time evolution).** Suppose

```math
n\to\infty,\qquad n\le e(1-\alpha)T .
```

Then $\mathcal E_{x,n}\Rightarrow\mathcal E$ as in (11), including convergence of its minimum (use $+\infty$ for the empty process). More generally, for any fixed integer $d\ge0$,

```math
(\mathcal E_{x,n+i})_{0\le i\le d}
        \ \Longrightarrow\ (\mathcal E^{(i)})_{0\le i\le d}.          \tag{13}
```

Start $\mathcal E^{(0)}=\mathcal E$. At each step independently replace each point u by the cloud
$\{u-e\log P_j-1:\ j\ge1\}$ from a fresh ${\rm PD}(1)$ vector. This evolution is stationary in law. At the final time one may mark each point by

```math
\left(q_v\bmod b,\ \{\log q_v/\log 2\}\right)
```

for any fixed integer $b\ge1$. The limiting marks are independent uniform on the reduced residue classes times Lebesgue probability on $[0,1)$, independent of the entire unmarked record in (13).

**Proof.** For the single time and for a prescribed compact position window with right endpoint C, take z to be a dyadic rounding down of

```math
\exp\!\left(L\exp(-(n+m_n+C+2)/e)\right).
```

This has $J\ge L^{\alpha/2}$ for large x, and (4), formed with parameter $\alpha/2$, gives $h_0\le n$. Therefore one can read the cells of **every** possible point in the window, and close them all if desired, with a vanishing joint TV error. Coordinates computed from a matching cell in the two models differ by $O(1/J)$ uniformly. Counts in a slightly enlarged window are tight by (11); hence the rounding error against any fixed continuous test function of compact support vanishes in probability. The same argument compares the absence of any point below any fixed level, using the ideal minimum limit. This also handles points very far to the left, which vague convergence alone would not control.

For a finite block of times use $n+d$ in the choice of z. Compare the dyads at all the indicated times, closing only at the last. In the ideal experiment transition of positions from $n+i$ to $n+i+1$ is exactly as in the statement except for a further displacement $-(m_{n+i+1}-m_{n+i})=o(1)$. For any fixed C, points initially above $C+2d+2$ cannot influence the observations below C in this block, since an increment is at least $-1-o(1)$. Points initially below $-K$ occur with probability uniformly small for large K, by minimum tightness. From the intervening compact interval there are tightly many starting points. In d steps, only finitely many descendants of each can affect the observed window: along each relevant edge the proportion is bounded below by a positive constant depending only on K, C and d. One can thus pass to the limit by matching finitely many starting positions and using the same independent splits, choosing continuity endpoints for the truncations. The limit marginals are the same by (11), proving stationarity for the stated evolution.

For the marks, condition on the ideal cells and latent weights before naming at the final time. Harmonic primes in every cell $(y,2y]$ in question have the asserted asymptotic distribution, uniformly for $y\ge z$, by partial summation of the prime number theorem in fixed reduced classes on $(y,2^t y]$, $0\le t\le1$. For example the reciprocal weight in a single class is $(t\log 2+o(1))/(\varphi(b)\log y)$. The marks are drawn separately even for simultaneous closures. Tightness of the number of points on compact sets proves joint convergence; the difference between the measured position and that from the continuous weight is still $O(1/J)$. This proves (13) and the marked version. $\square$

### 7. The same edge for every totient–exponent word

The following elementary estimate is useful beyond the depth at which one can afford total variation for the full tree.

**Lemma 4.** For either root convention and any fixed $C>0$, the probability of two occurrences of the same prime greater than Y at depths at most CT, counting multiplicities, is

```math
\ll_C \exp(O_C(T^2))/Y .                      \tag{14}
```

Here we count prime nodes, not the initial integer as a prime node.

**Proof.** Bound root probability by a constant times L times reciprocal weight, since the root has size between x and $2x$. From a fixed prime q the sum of reciprocal weights of possible parents $mq+1\le2x$ is at most $(L+2)/q$, by dropping primality. The same bound holds at an integer root $mq$. Thus the sum of reciprocal weights of all upward paths of length j from q is at most $(L+2)^j/q$; we count divisibility paths with no edge repetitions here.

First exclude any occurrence of a repeated visible child: $q^2$ divides a predecessor, or the initial integer. The same estimate at the first upward step then costs $(L+2)/q^2$. Sum up the trunk as above. For a repetition without such an edge, the two paths must fork, since labels strictly decrease along prime paths. Sum their two arms upwards from q to the distinct prime children a and b of the fork. For given arm lengths the total cost in weights $1/(ab)$ is at most $(L+2)^{2CT}/q^2$. From a and b the fork parent has predecessor divisible by $ab$ (or is an integer root divisible by $ab$), so its reciprocal sum costs at most $(L+2)/(ab)$. Finish with the trunk, and sum over the polynomially many length choices and over $q>Y$, using $\sum_{q>Y}q^{-2}\ll1/Y$. This proves (14). $\square$

Let W be any composition of Euler's $\varphi$ and the Carmichael function $\lambda$. For the prime root take all words of length $n+i$; for the integer root take all words of length $n+i-1$. For every such word use the prime factors of its value, with multiplicity, in (12) at time $n+i$.

**Corollary 5.** The limits in Theorem 3 hold for these lists. On any fixed half-line $(-\infty,C]$ all words at each indicated time give **exactly the same points**, with probability tending to one, even when the words are chosen after seeing the root.

Indeed apply Lemma 4 at $Y=\exp(L^{\alpha/3})$. With probability $1-o(1)$ all the relevant primes at these depths exceed Y and the part above Y is free of mergers and repetitions. More precisely, the former assertion concerns the positions in the given half-line. Starting at the prime root (or at the factored integer), induct on the steps as in [F, §6][F]. Every prime factor q contributes $q-1$ as a divisor of either output; the output divides the totient, which adds only the possible powers $q^{a-1}$ from $q^a$ in the input. Small primes cannot produce larger ones. Visible parents have exponent one and their visible children are disjoint and squarefree. This proves the simultaneous assertion with no union bound over words.

For example, let $P^+(1)=1$. For any fixed m and any choice of words of the indicated lengths at generation n,

```math
\mathbb P\left(P^+(W(\mathrm{root}))\le
       \exp\!\left(L e^{-(n+m_n+m)/e}\right)\right)
       \ \longrightarrow\ \mathbb E\exp(-c_* Z_\infty e^m).
```

This assertion concerns large prime factors, not the equality of the iterates or the remaining time to reach 1.

[F]: independent-pratt-fragmentation.md
[T]: tight-links-in-pratt-trees.md
[BB]: https://zenodo.org/records/24986033/files/Bansemer-Breyer_Multiplicative-functions-on-shifted-primes.pdf?download=1#page=30
[A]: https://arxiv.org/pdf/1101.1810#page=2
[AM]: https://arxiv.org/pdf/1101.1810#page=3
[M]: https://arxiv.org/pdf/1107.2543#page=3
[D]: https://arxiv.org/pdf/1606.01748#page=3
