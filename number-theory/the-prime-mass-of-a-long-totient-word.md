# The prime mass of a long totient word
## A moving uniform distribution, and how many distinct primes remain

> **导读**　反复施行欧拉函数，素因子连同重数贡献的对数质量会搬到多小的尺度？本文以 Plasma 的单素数、双素数带权估计 P 为输入。固定 $0<\gamma<1$，从典型整数或素数起步，迭代 $\lfloor(\log x)^\gamma\rfloor$ 次后，按输入对数归一，质量在 $\log q/\log\log x$ 的 $[0,1-\gamma]$ 上趋于均匀；不同素因子个数是 $(\log x)^{1-\gamma+o(1)}$。更一般地，有限制的长分块可以把欧拉与 Carmichael 操作交替使用，块的顺序会改变留存质量。分布律取决于 P，第二节的支撑上界则不需要它。本文为研究稿，未经同行评议。

*Research manuscript, 13 December 2026. Proposed proofs, not externally refereed. No priority claim.*

### 1. What survives after many operations?

Use execution order for words in Euler's $\varphi$ and Carmichael's $\lambda$. Both fix 1. Choose $N$ uniformly in $(x,2x]$, either among primes ($d=0$) or among integers ($d=1$). Put

```math
L=\log x,\qquad T=\log L,\qquad r=T-\log T .
```

All logarithms are natural. Write $\omega(n)$ for the number of distinct prime factors and ${\rm rad}(n)$ for their product. For $a\ge0$ define

```math
\nu_N(n;a)=\frac1{\log N}\sum_{\substack{q\ {\rm prime}\\
                 \log q\le a}} v_q(n)\log q .
```

The normalization is at the **input**; the cutoff acts on the prime, not its power.

Our distributional input is **P**, the weighted one- and two-prime estimate of [Plasma AI, Proposition 3.2][P], restated in §3. We take that estimate as an input, not its full proof or any assertion about formal verification. The conclusions marked P are implications. We do not assume the separate pointwise progression hypothesis of [The clock of a mixed totient word][C]. That note treats a random second term in a short transition; here we give a leading-order result under P through much longer blocks. For the distinct-prime question at **fixed** iteration count see [De Koninck and Kátai, §1][DK]. A law of mass is not a bound on the largest individual prime factor.

**Theorem 1 (P).** Fix $0\le\gamma<1$. For
$h=\lceil 2T\rceil+\lfloor L^\gamma\rfloor$,

```math
\begin{split}
 \sup_{a\ge0}\left|\nu_N(\varphi^h(N);a)
                      -\min\{1,a/((1-\gamma)T)\}\right|
                       &\xrightarrow{\mathbb P}0,\\
   \frac{\log(1+\omega(\varphi^h(N)))}T,\quad
   \frac{\log(1+\log{\rm rad}(\varphi^h(N)))}T
                       &\xrightarrow{\mathbb P}1-\gamma .
 \end{split}                                                         \tag{1}
```

If $\gamma>0$ the initial $\lceil2T\rceil$ may be omitted. In particular the mass in (1) is asymptotically uniform on a log-prime interval shrinking with the duration, and is not concentrated at the largest prime. We give a deterministic upper bound for the support in §2.

Here is a uniform version with both operations. Let $v_*=v_*(x)$ be arbitrary deterministic with

```math
(\log T)^2\le v_*\le T,\quad \ell=\log v_*,\quad
       H_0=\lceil2T\rceil,\quad
       k_*=\left\lfloor\min\left(10^{-4}\frac{\log T}{\log\log T},
                   \frac{v_*}{\ell^6\log T}\right)\right\rfloor .
```

Allow any prefix of length **exactly** $H_0$, followed by $k\le k_*$ blocks. Block $j$ repeats just one letter $h_j\ge1$ times with $\log(1+h_j)\le T-v_*$. The case $k=0$ is included. For this word $W$ define $V_0=T$,

```math
\begin{split}
 P_u(l)&=e^{-u}u^l/l!\quad(l\ge0\text{ integral}),\\
 M_0&=1-\sum_{\substack{1\le j\le H_0\\
                   \text{prefix letter }j=\lambda}}P_r(j+d-1),\\
 V_j&=\min(V_{j-1},\,T-\log(1+h_j)),\\
 M_j&=
 \begin{cases}
 M_{j-1}&\text{for a }\varphi\text{ block},\\
 M_{j-1}V_j/V_{j-1}&\text{for a }\lambda\text{ block}.
 \end{cases}
 \end{split}                                                         \tag{2}
```

**Theorem 2 (P).** In both samples,

```math
\sup_{W,\ a\ge0}
       |\nu_N(W(N);a)- M_k\min(1,a/V_k)|
                   =O_{\mathbb P}(\ell^{-4}).                         \tag{3}
```

The supremum includes words chosen after seeing $N$. For any fixed $c>0$, uniformly for these words with $M_k\ge c$, the two quantities

```math
\frac{\log(1+\omega(W(N)))}{V_k},\qquad
         \frac{\log(1+\log{\rm rad}(W(N)))}{V_k}
```

tend to 1 in probability. If $f(n)=\min\{j\ge0:\varphi^j(n)=1\}$, then also

```math
\sup_W |f(W(N))/\log N-\alpha M_k|
                    =O_{\mathbb P}(\ell^{-3/2}),                      \tag{4}
```

where $\alpha$ is the constant in [Plasma AI, §5][F]. This does not evaluate $\alpha$.

For example after a prefix of $\varphi$'s, blocks $\varphi^{\lfloor L^\gamma\rfloor}$, then $\lambda^{\lfloor L^\beta\rfloor}$, with $0<\gamma<\beta<1$, retain the log fraction $(1-\beta)/(1-\gamma)+o_{\mathbb P}(1)$. In reverse order they retain $1-\beta+o_{\mathbb P}(1)$, though the two terminal log-prime scales agree. No assertion about a general rapidly alternating long word is intended.

### 2. A deterministic support bound

Let $H$ be the largest Pratt height of a prime dividing $n>1$, counting vertices on a longest descending chain $p\succ q$ with $q\mid p-1$. For **every** word $W$ of length $h\ge1$,

```math
h\log {\rm rad}(W(n))\le H^2\log n.                 \tag{5}
```

Indeed its value divides $\varphi^h(n)$, by divisibility preservation and $\lambda(a)\mid\varphi(a)$. Build the forest with root labels the prime factors of $n$ **with multiplicity**, and at every $p$ children the prime factors of $p-1$, again with multiplicity. Denote the total occurrence count of $p$ by $C_p$. Then $\sum C_p\log p\le H\log n$ by summing over generations.

In one $\varphi$ step serve one occurrence of every currently present prime $p$, replacing it by its children for the next step. Other occurrences wait. The rule is exactly $\varphi(p^a)=p^{a-1}(p-1)$. If $q$ is still present after $h$ steps, trace back one such occurrence. At each step a prime on this line of descent had an occurrence served, even when our own occurrence waited. Thus $h\le\sum_{p:\ p\succeq q}C_p$, allowing all ancestors and $p=q$. For a given $p$ the log sum of all its distinct descendants, including itself, is at most $H\log p$, by the same generation bound on one copy of its tree. Sum over the surviving distinct $q$ to prove (5).

By [A nearly linear bound for Pratt height][A], outside probability tending to zero $H\le T^{1+o(1)}$ in both samples. For integers discard multiples of exceptional primes by the **reciprocal** estimate in [A], §§5–6, applied with $X=2x$; merely bounding the number of those primes would not do. Consequently

```math
\log(1+\log {\rm rad}(W(N)))\le V_k+O(\log T)
```

simultaneously, since $h\ge H_0$ and $h\ge\max h_j$. The analogous bound for $\omega$ follows too. This direction does not use P.

### 3. The arithmetic input and a pair of sampled paths

At a prime $p$ split into occurrences of the prime factors of $p-1$. At a formal integer root split $N$ into all its prime factors, without consuming a letter. Start at depth zero and assign a child $q$ probability $\log q/\log p$ at a prime, or $\log q/\log N$ at the formal root. The missing probability kills the path. The chance to visit any particular occurrence is precisely its log mass relative to $\log N$. Two paths on this same arithmetic tree use independent choices given the root.

Take a parent in $(y,2y]$, put $M=\log y,\ t=\log M$, and for $j=1,2$ use ordered lists of distinct primes $q_i$, with $Q=\prod q_i$, satisfying

```math
b_i=(\log q_i)/M\ge2t^{-6},\qquad
                            \sum b_i\le 1-2t^{-6}.                    \tag{6}
```

Input **P** states for a uniform prime parent that on these lists

```math
\sum_{\boldsymbol q}
                 |\Pr(Q\mid p-1)-1/Q|\ll t^{-7}.                      \tag{7}
```

This is contained in [P] by taking the coefficient to be the sign, since their grid of width $t^{-20}$ up to rounding covers (6). It holds also for the distribution proportional to $1/p$ on the same interval. In fact for any upper endpoint between $y$ and $2y$, sum dyads ending there down to $y\exp(-\sqrt M)$, using their versions of (7); throughout these dyads the original region (6) is contained in the source grids. The remaining prime count costs $O(y e^{-\sqrt M} t^{12})$ in absolute error since at most $O(t^{12})$ lists divide a given predecessor, and the sum of $1/Q$ is $O(t^{12})$ as well. Subtract the formula up to $y$, and use partial summation. For a uniform integer root test $Q\mid N$ instead: the floor error gives (7) directly since $Q\le y^{1-2t^{-6}}$ has at most two such ordered representations for each $j$.

In the ideal tree split log weight $a$ by successive independent uniform stick breaks, independently at different vertices. The single sampled child proportion has law $du$, and for two independent samples at the same vertex the common-child sublaw is $u\,du$, the distinct-child sublaw $du\,dv$ on $u+v<1$. For instance the intensity of all pieces is $du/u$: log remainders after the first and subsequent breaks form a rate-one Poisson process on the negative log scale, with the starting remainder added. For an ordered pair of pieces with the first earlier, summing over the residual mass $r$ just before that break gives density

```math
\frac1v\int_{r>u+v}\frac1r\left(\delta_1(dr)+\frac{dr}r\right)
                 =\frac1{v(u+v)}.
```

Add the opposite orientation and weight by $uv$. Along a single sampled line the successive decreases in log of log weight are independent exponentials of mean one. Starting at weight $L$ the proper visited weights form a Poisson process of intensity $da/a$ on $0<a<L$.

Use cells $(2^i,2^{i+1}]$ for prime names; a weight $a$ is assigned the cell of $e^a$. When a label is needed, sample a prime there with probabilities proportional to its reciprocal, independently given the cells at distinct occurrences. Empty cells can return failure. With parent log weight $M+O(1)$, the one- or two-path transition of chosen **names**, including common versus distinct occurrence, differs in total variation from the arithmetic transition by $O(t^{-6})$. Here the arithmetic parent is sampled harmonically within its cell except at the original uniform root.

To verify this, restrict first to full cells inside (6) (allowing only distinct cells for a distinct pair, losing $O(1/M)$ area). In a cell of lower log endpoint $v\ge M t^{-6}$, the reciprocal prime mass is $(\log 2)/v+O(v^{-2})$ by the [prime number theorem with remainder][PNT]. Thus the ideal masses at names $q$ or $(q_1,q_2)$ are
$b_1/q,\ b_1^2/q,\ b_1 b_2/(q_1q_2)$
respectively for one, common or distinct, up to relative errors $O(t^6/M)$. The same arithmetic masses to that accuracy are obtained by weighting the corresponding divisibility probabilities, selecting the first occurrence in a fixed order for each named prime. Use (7) and $\log p=M+O(1)$. The retained ideal mass is $1-O(t^{-6})$, so every omission on either side, including death and additional copies of prime factors, is covered by nonnegativity. Names reported at a cell boundary can instead be tested by the cell itself.

We use this comparison only in the following way. Start with actual continuations and replace successive splits from the root by ideal splits. The remaining frontier is labelled by fresh harmonic names, using one name if the two paths are still together. Conditional on the ideal history, a new replacement costs the preceding variation bound because the continuation after the split is a test of the actual child names. Do not condition on the exact name of the parent being replaced. Distinct arithmetic paths after separation use independent coins even if they later coincide in prime value. In particular this procedure does not assert a random law for the children of a fixed known prime.

With a stop at the first weight below $b\gg1$ (round $b$ up to a cell boundary), the cumulative error for either experiment is

```math
O\left(T^{-6}+\int_b^L\frac{da}{a(\log a)^6}\right)
                          =O((\log b)^{-5}),                          \tag{8}
```

by summing the costs over the two ideal marginal visits, counting their shared steps only once if desired. One can truncate at a finite depth first and pass to the limit. The arithmetic continuation can run beyond the handover at $b$. Exact log weights instead of cells at a finite set of boundaries above $b$ cost at most $O(1/b)$ per boundary by the same intensity; we use rounded boundaries in the proof.

### 4. Simultaneous choice of a time set and forbidden intervals

Round the log thresholds below to multiples of $\log 2$, with error $O(1)$. Put

```math
b=v_*/\ell^{10},\qquad V=T-100\log T,\qquad
        Y_0=e^V,\quad Y_+=\exp(T+100\log T),\qquad I=H_0+d .
```

Thus $\log b\sim\ell,\ b\gg\log T$. In this section $\mathcal J$ is a union of at most $4k_*+10$ intervals of log weights in $(b,V]$, using whole cells. Let $Z_i(\mathcal J)$, conditional on $N$, be the probability of first reaching log weight $\le V$ at depth $i$, avoiding $\mathcal J$ throughout the path and reaching weight $\le b$ before death. The visit at depth $i$ counts for avoidance. Write $m(\mathcal J)=\int_{\mathcal J}da/a$. We claim

```math
\sup_{\mathcal J}\sum_{1\le i\le I}
  |Z_i(\mathcal J)-P_r(i-1)\exp(-m(\mathcal J))|
                              =O_{\mathbb P}(\ell^{-5}).              \tag{9}
```

One may require that the crossing of $b$ also occur by depth $I$. Indeed its ideal depth is $1+{\rm Poi}(\log(L/b))$; the upper tail at I is exponentially small in T, and (8) controls the expected lost probability, independently of $\mathcal J$. The same argument bounds deaths before that crossing. For the means in (9), (8) and independence of the Poisson process above and below $V$ give the assertion even summed over all $i$. Replacing $\log(L/V)$ by $r$ costs $O((\log T)/T)$ in total by Poisson coupling.

We cannot use the error in (8) at $b$ and multiply by the number of possible tests. Instead, for a fixed $\mathcal J$ hand over at log weight $U=\exp(\sqrt T)$, rounded as above. Use the ideal tree down to the first crossing of $U$, then at each such occurrence give the harmonic name and run the actual arithmetic continuation. Given this marked tree, write $\widetilde Z$ for the vector of the same path probabilities (without a time limit at $b$). By (8) down to $U$, the mean vectors differ in $\ell^1$ by $O(T^{-5/2})$; the expectations of $\sum_i Z_i^2$ and $\sum_i\widetilde Z_i^2$ differ by the same amount. The latter comparison uses two independent coins on the very same tree and tests equality of crossing times, both paths satisfying the conditions. The terminal name at the handover is shared if the occurrence is shared. Hence the sums of the coordinate variances differ by $O(T^{-5/2})$.

Reveal the first $m=\lceil60\log T\rceil$ ideal levels, working with a full auxiliary tree even when a path has crossed $U$. The expected mass already crossing is exponentially small in T, since on a mass path the loss $S_m$ in log of log weight is a sum of m mean-one exponentials. Discarding those paths changes sums of second moments and squared means by at most twice their expected mass each. The remaining subtrees are independent. The expected sum of squared relative weights of their roots is at most $2^{-m}$ by the common-child law, so this bounds the sum of conditional variances in expectation.

A surviving vertex of relative weight $e^{-S}$ at depth $m$ contributes to the conditional mean its weight times the distribution of

```math
m+1+{\rm Poi}(\log(L/U)-S)
```

convolved with a fixed subprobability on nonnegative delays. The latter contains the entire arithmetic continuation and the test $\mathcal J$: the ideal crossing weight of $U$ is uniform in $(0,U)$, independently of the crossing time and start. The delay may be zero. For $S\le T/2$ this convolution differs from that with $S=0$ by $O(S T^{-3/4})$ in $\ell^2$. Indeed

```math
\partial_u P_u(j)=P_u(j-1)-P_u(j),\qquad
  \|\partial_u P_u\|_2^2
       \le \max_j P_u(j)\sum_jP_u(j)(j/u-1)^2\ll u^{-3/2},
```

and convolution is contractive. Larger losses again have exponentially small expected mass. Comparing to the fixed vector for $S=0$, by convexity and $\mathbb E S_m^2=m^2+m$, gives

```math
\sum_i {\rm Var}\,Z_i(\mathcal J)
                   \ll (\log T)^2 T^{-3/2}.
```

In particular the expected $\ell^1$ deviation from the mean through $I$ is $O((\log T)T^{-1/4})$.

On the log of log-weight axis from $\log b$ to $\log V$ use a grid of step $(\log T)^{-12}$, rounding to cells and including the two ends. There are $O((\log T)^{13})$ grid points and at most $T^{1/20}$ unions with the stated interval count, for large $T$, by listing endpoints. The last deviation estimate therefore holds simultaneously up to $o_{\mathbb P}(\ell^{-5})$ at the grid tests. The mean approximation is deterministic and uniform. Sandwich any union between grid unions, using coordinatewise monotonicity and the change $O((k_*+1)((\log T)^{-12}+1/b))=o(\ell^{-5})$ in $m(\mathcal J)$. Indeed if $\ell\le3\log\log T$, then $k_*/b\le\ell^4/\log T$, and otherwise $b\ge(\log T)^3/(3\log\log T)^{10}$, with $k_*\ll\log T$. This proves (9).

In particular, the mass of all paths ever visiting any such union is at most $m(\mathcal J)+O_{\mathbb P}(\ell^{-5})$ simultaneously. The strip between $Y_0$ and $Y_+$ in prime size also has mass $O_{\mathbb P}(\ell^{-5})$, by (8) and its ideal cost $O((\log T)/T)$.

### 5. Controlling repeated occurrences

Keep the arithmetic tree through depth $I$, stopping each branch also upon reaching log weight $\le b$. We will delete entire subtrees. Their cost is the probability for a mass path to hit the first deletion on its line. We can arrange, at total cost $O_{\mathbb P}(\ell^{-5})$, that

* every retained path terminates by $I$ at log weight $\le b$, apart from the small loss by death;
* no prime in $(Y_0,Y_+]$ occurs, and primes above $Y_+$ occur at most once in the whole tree;
* for every prime $q$ of log weight $>b$, its retained occurrence count is at most $T^{50}(1+L/q)$.

The unique-root exception to counting is the formal integer root, never treated as a prime. Here are details.

First impose local restrictions. At a nonroot parent in a cell $(y,2y]$ use (7) for the harmonic parent law on that cell; at the root use its actual sampling law. Keep only children satisfying (6) singly, of multiplicity one, with

```math
\Pr(q\mid p-1)\le(1+1/t)/q.
```

At an integer root replace $p-1$ by $N$. For every pair $a,c$ of the remaining distinct children require (6) for the pair and
$\Pr(ac\mid p-1)\le2/(ac)$; when either condition fails, delete the smaller child. The probabilities defining these tests are for the entire cell or original sample, not conditional on previous choices.

The expected single-path cost of these local restrictions per split in §3 is $O(t^{-6})$. For the single cutoff this was shown there; extra loss from deleting the first copy in a repetition is no more than the mass of the omitted extra copies. A violation of the single upper bound costs at most $1+t$ times the absolute discrepancy of that label. Pair-bound violations inside (6) cost at most twice the absolute discrepancy. For the remaining violations of (6), the two log proportions have sum near one, hence their maximum is at least $1/3$. The mass of the smaller is at most three times the paired product, which was counted among the omissions in §3. Use the same one-path replacement as in (8), killing a path at the first local violation, to see that their combined expected cost is $O(\ell^{-5})$.

To count retained paths in reverse, for $q=e^v,\ v>b$, let $R_H(q)$ be their summed reciprocal weight $1/p$ at the last prime $p$ in the upward direction, allowing all lengths (zero included) to primes of log size at most $H$, where $v\le H\le L+2$ and $H$ is a cell boundary. Enforce only the individual nonroot-parent restrictions. We have

```math
R_H(q)\le\frac{H}{qv}
                        \left(\frac{\log H}{\log v}\right)^4.         \tag{10}
```

Indeed by descending induction use this bound after the first upward step. For $f(a)=(\log H/\log a)^4$, an eligible parent in a cell of lower log endpoint $M$ has $M>v$ by (6). The sum of $f(\log p)/(p\log p)$ over eligible parents p in that cell is at most

```math
\frac{1}{q}\frac{(\log2) f(M)}{M^2}
                (1+1/\log M)(1+O(1/M)).
```

For large $b$ this is at most $1/q$ times the integral over that cell of
$f(a)(1+4/\log a)/a^2$, by the derivative bounds on each fixed-length log cell. Over $v\le a\le H$ the integral equals $f(v)/v-1/H$. After multiplying by $H$, the missing $1/q$ pays for the zero-step term.

Let $C_q'$ count all locally retained occurrences of $q$ up to $I$ below the root. We claim

```math
\mathbb E C_q'(C_q'-1)
                         \ll \frac{T^{12} L^2}{(qv)^2}.               \tag{11}
```

For a fork at the root use the root pair probability bound and (10) separately on the two arms, extending the top cutoff to the next cell boundary above $\log(2x)$. For a fork at a nonroot prime $p$ with log in $(M,M+\log2]$, the probability sum for its trunks from the root is $O(T^4 L/(pM))$ by the root single bound and (10). For its two specified distinct children $a,c$, the sum of $1/p$ over that cell subject to the fork condition is $O(1/(Mac))$ by the pair test. Each arm upward from $q$ to that cell costs $O(T^4 M/(qv))$ in reciprocal endpoint weight by (10). Thus the contribution is $O(T^{12}L/(qv)^2)$ per cell; sum $O(L)$ cells. Sibling repetitions were removed, and a path cannot properly extend to its own final prime. The arms were summed independently as an upper bound, without a probabilistic independence assumption.

The expected total log mass relative to the root of repeated labels above $Y_+$ is at most
$O(T^{12} L\sum_{q>Y_+}1/(q^2\log q))=O(T^{-88})$.
Dropping labels violating the third requirement costs in expectation at most

```math
O\left(T^{-38}\sum_{q>e^b}\frac{L}{(q+L)q\log q}\right)
                      =O(T^{-38})
```

by (11). No descendant repeats a prime root itself. Finally use §4 for the strip, deaths and depth cutoff, removing incomplete branches at their depth-$I$ leaves. Any resulting leaf above the floor with all its children removed accounts for no successful continuation. This proves the deletion bounds, with missing log mass charged at the split where a deletion or natural loss occurs. In particular a whole-tree sum of these losses equals the initial log mass less the mass of the terminal leaves at the floor.

### 6. A deterministic computation on the pruned forest

For positive integers use the distance

```math
\mathfrak d(a,c)=\log\frac{{\rm lcm}(a,c)}{(a,c)}
                   =\sum_q |v_q(a)-v_q(c)|\log q .
```

Both operations are contractions in this distance. For $a\mid c$ the reduction on unit groups is onto by the Chinese remainder theorem; its kernel has order at most $c/a$. Thus $f_1(a)\mid f_1(c)$ and $f_1(c)/f_1(a)\le c/a$ for $f_1=\varphi,\lambda$, using orders or exponents. Now compare through the gcd. In particular mistakes from discarding factors or from freezing a small part are not subsequently amplified.

Use the tree of §5, pruning away any internal occurrence with no surviving terminal leaf below it. For a chosen list of block lengths put $B_0=Y_0$, and use rounded thresholds

```math
B_j=\min\left(B_{j-1},\frac{L T^{-100}}{1+h_j}\right),\qquad
                  B_j^+=\frac{L T^{100}}{1+h_j}.                    \tag{12}
```

Here and below one may round prime-size thresholds down to powers of two. Thus $\log B_j=V_j-100\log T+O(1)$, by monotone rounding. Also delete all paths that visit the strips
$(L T^{-100}/(1+h_j),B_j^+]$ within prime sizes at most $Y_0$, rounding both ends the same way. The log intensity of their union is $O(k_* \log T/v_*)=o(\ell^{-5})$; this uses $v_*\ge(\log T)^2$ and $\ell=\log v_*$. Hence by (9) the cost is still $O_{\mathbb P}(\ell^{-5})$ **uniformly**, without multiplying that error by the number of blocks. Prune again as necessary. We may work on the event of a nonempty surviving tree, of probability tending to one. Write $\mathcal E$ for the sum over internal occurrences of the difference between its log and the sum of the logs of its retained children. Use $\log N$ at the root. By telescoping,

```math
0\le\mathcal E/\log N=O_{\mathbb P}(\ell^{-5})       \tag{13}
```

uniformly, including the natural loss at the splits.

**Prefix.** Split the tree at each step until the first prime $\le B_0$ on each path. At the formal integer split and the $\varphi$ steps keep the new small factors, freezing them; at $\lambda$ steps delete the new small factors. A formal split consumes no operation. The first crossing occurs by $I$ on each retained path. After the prefix the resulting product consists exactly of the retained first crossings at depths $i$ with $i=1$ for the formal split or $i-d$ a $\varphi$ position.

To check the approximation in $\mathfrak d$, large parents are distinct and so are the new retained large children. They contribute their product for either map. At each step charge the omitted factors to the corresponding local losses in $\mathcal E$; for the formal split do just this. Freezing the old small stock costs $O(B_0 T)$ in distance: for either operation at most two powers of each prime in it need be lost, and the operation cannot increase its size. At a $\lambda$ step the old small stock and all retained large children are coprime across the two groups. The lcm of all new retained small contributions costs at most $O(B_0 T)$ since each parent's retained list has no repeats. Thus no bound on unretained prime powers is needed. All errors besides the local losses sum to $O(I B_0 T)$.

**Blocks.** Inductively the frozen factors are occurrences at the first crossing of $B_{j-1}$ on a subset of paths. At a $\varphi$ block follow these paths to their first occurrence $\le B_j$, freezing occurrences already below or at $B_j$ as well as new arrivals. At a $\lambda$ block simply throw away every current occurrence above $B_j$ and keep the rest frozen.

For either rule, if any current prime is above $B_j$, then $B_j<B_{j-1}$ and it exceeds $B_j^+$ by the strip deletion. In particular $1+h_j\gg T^{200}$. Throughout the part of the retained forest visited above $B_j$ from this stock all labels satisfy

```math
C_q'\ \text{on the retained tree}\
                \le T^{50}(1+L/q)<h_j/(2I)                          \tag{14}
```

for large $x$, by (12) and §5. For $\varphi$ serve one occurrence per occupied prime per step, as in §2, dispatching just the retained children and not serving primes at or below $B_j$. All dispatches finish within $h_j$: in the directed graph of prime **labels** with edges used by this procedure above $B_j$, the last arrival at a label is no later than the latest finish of its possible parents, with initial arrivals at time zero. The finish time is at most the last arrival plus the total number at that label. Here a path in the graph of labels need not be a path of occurrences in the original tree if equal labels have been identified. To avoid using any depth assertion for that graph, serve occurrences of each prime in order of increasing **tree depth**, giving priority at every step to the smallest depth currently present. All initially active occurrences have depths between 1 and $I$; all those through depth $s$ have been served by time $s\max_q C_q'$ with the maximum restricted to active labels. Indeed after the bound for $s-1$, all occurrences of depth $s$ have arrived and none can be delayed by deeper ones. This proves the claim by (14). At a step this rule differs from $\varphi$ on the simulated product by at most the charged local losses and $O(B_j T)$ for freezing the small part.

For $\lambda$ no scheduling is required. On the frozen input to the block all primes are $\le B_0$. For each prime its exponent after $h_j$ steps is bounded by the maximum of its initial exponent minus $h_j$, zero, and $O(T/\log q)$ from all other prime labels. Indeed the inherited part loses at least one when present and each new source comes from a divisor of $p-1$ with $p\le B_0$; take maxima, not sums. Conversely at most $2h_j$ powers of any prime are lost. By (14) every exponent above $B_j$ has exhausted its inherited part. The distance to the frozen product of the initial factors $\le B_j$ is therefore $O(B_0 T+h_j B_j T)$. This also holds when no label is active above $B_j$.

Write $S(W)$ for the final simulated product, with one factor per surviving occurrence, not per descendant. Contraction, (13), and disjointness of the charged internal occurrences across the prefix and blocks give

```math
\mathfrak d(S(W),W(N))
                  \le\mathcal E+O((I+k_*+1)L T^{-99})
                  = O_{\mathbb P}(L\ell^{-5})                        \tag{15}
```

uniformly. We used $h_j B_j\le L T^{-100}$ even when that block does not set a record.

### 7. Reading the terminal labels

Every factor of $S(W)$ occurs at the first crossing of $B_k$, on a path with an allowed prefix crossing and **no visit** to

```math
\bigcup_{\lambda\ {\rm blocks}\ j}
                          (\log B_j,\log B_{j-1}] .                    \tag{16}
```

Conversely every such path in the retained tree passes through the counted factor. To see this, a $\lambda$ block accepts exactly those paths whose previous crossing already lands at or below the new threshold. Because labels decrease on each path, that is equivalent to the corresponding interval in (16) being missed. Empty intervals do nothing. A $\varphi$ block always advances to the next threshold.

For $\nu_N(S(W);a)$ add the forbidden interval $(a,\log B_k]$ if $b\le a<\log B_k$. These intervals are disjoint from the interior of (16). Testing successful paths rather than retained terminal occurrences changes the total by at most $\mathcal E/\log N$: below the terminal occurrences the log loss telescopes too. Returning to the unpruned tree costs at most the same order by (13). Apply (9), which allows **every subset** of prefix times simultaneously. The exponential of minus the intensity of (16) is the product of $(\log B_j)/(\log B_{j-1})$ over the $\lambda$ blocks; the last interval supplies $\min(1,a/\log B_k)$. Replacing the rounded log thresholds by $V_j$ costs $O((k_*+1)(\log T)/v_*)=o(\ell^{-5})$ by (12). The ideal prefix weight is $M_0$ up to the Poisson tail, since $i=j+d$ for operation j. This proves (3) even with error $O_{\mathbb P}(\ell^{-5})$, first for $S(W)$ and cell endpoints and then by (15) and monotonicity everywhere. The range $a<b$ costs at most the value at $b$, with $b/v_*=\ell^{-10}+o(\ell^{-10})$.

For $M_k\ge c$ the interval $((1-1/\ell)V_k,V_k]$ carries relative mass at least $c/(2\ell)$ in $S(W)$, simultaneously with probability tending to one. By (15) at least $c/(3\ell)$ is common with the actual output, counting the smaller exponent at each label. By the occupancy cap of §5 each individual label in this interval supplies at most

```math
O(T^{51}\exp(-(1-1/\ell)V_k))
```

in relative mass. Thus $\log(1+\omega)\ge(1-1/\ell)V_k-O_c(\log T)$, proving the two support limits by §2. Theorem 1 follows by taking the all-$\varphi$ word, splitting off its $H_0$-letter prefix, and choosing for instance $v_*=(1-\gamma)T/2$. In the variant without an added prefix the remaining block length is $\lfloor L^\gamma\rfloor-H_0>0$ eventually and $V_1\sim(1-\gamma)T$.

### 8. The remaining Euler time

Let $F$ be completely additive with $F(2)=1,\ F(p)=F(p-1)$ for odd primes. For even $n$, $f(n)=F(n)$; for odd $n>1$, $f(n)=F(n)+1$. Indeed a $\varphi$ step decreases $F$ by one on even inputs and preserves it on odd inputs above one, and $\varphi(n)$ is even for $n>2$. In particular $F(n)\ll\log n$, either inductively or by the elementary halving bound on $f$.

The [prime moments][PM] and [renewal calculation][F] of Plasma AI give, for primes on $(y,2y]$,

```math
\mathbb E_y|F(p)/\log p-\alpha|^2
                           \ll(\log\log y)^{-5}.                       \tag{17}
```

For precision on inputs, the prime moment formulas there use just (7) with the log weights: on (6) the selected diagonal and pair terms of the squared total log have mass $1-O(t^{-6})$ after normalization as in §3, and omitted terms are nonnegative. This controls the omissions for $F$ by $F(q)\ll\log q$, including multiplicities. Thus the same formulas hold with their $O(t^{-6})$ relative errors from (7) in the slightly narrower region here. Their subsequent calculation uses the cumulative prime moment formulas and Mertens estimates; it yields $B(y)=\alpha M+O(M t^{-5})$ and $C(y)+D(y)=\alpha^2M^2+O(M^2 t^{-5})$ in their notation. These suffice for (17). The same bound up to an absolute factor holds under reciprocal weighting in a dyad.

For each sampled path consider the largest value of $|F(q)/\log q-\alpha|$ at a prime visited with $b<\log q\le V$, defaulting to zero. This is a bounded test of the actual names. Its expectation is $O(\ell^{-3/2})$: apply (8), keeping the name at each visit as follows. For this particular upper bound one need **not** compare the joint law of all exact names along a line. Instead at each depth replace the ideal-to-arithmetic step and charge the nonnegative deviation of the new name separately in the ideal experiment. More explicitly, the expected future maximum given an arithmetic child is bounded by its deviation at this child plus its expected future maximum excluding that child. In a replacement apply the single-step comparison to the bounded maximum function of the child name (including its actual continuation), then use this inequality on the ideal side, keeping the sampled name only in the first term and continuing the second term with its harmonic law. Starting at the root and iterating, this bounds the original expectation by the (8) error plus the sum of expected deviations at ideal visits. By (17), Cauchy and the Poisson intensity, the latter is

```math
\ll\int_b^{V+2}\frac{da}{a(\log a)^{5/2}}
                     \ll \ell^{-3/2}.
```

The comparison concerns a bounded maximum, not an unbounded number of tests of the same path.

For each $S(W)$, weight its terminal deviations by their log masses. The contribution at $\log q\le b$ is $O_{\mathbb P}(\ell^{-5})$ by §7. For the rest, replace the mass of each terminal occurrence by the mass of its surviving paths to the floor, losing at most a constant times (13). The resulting sum is bounded by the conditional expected path maximum, independently of the word. Markov's inequality and (15) now give (4), since complete additivity and the bound for $F$ imply $|F(a)-F(c)|\ll\mathfrak d(a,c)$. $\square$

[P]: https://github.com/plasma-ai/erdos-408/blob/8ff35f2226e581306b082f30f383afe92e04b4a2/paper/totient_iterates.tex#L123-L233
[PM]: https://github.com/plasma-ai/erdos-408/blob/8ff35f2226e581306b082f30f383afe92e04b4a2/paper/totient_iterates.tex#L263-L297
[F]: https://github.com/plasma-ai/erdos-408/blob/8ff35f2226e581306b082f30f383afe92e04b4a2/paper/totient_iterates.tex#L298-L370
[DK]: https://www.jeanmariedekoninck.mat.ulaval.ca/fileadmin/Documents/Publications/2017_on_the_number_of_prime_factors_of_the_k-fold_iterate_of_the_euler_function_at_consecutive_arguments.pdf#page=1
[PNT]: https://arxiv.org/pdf/2206.12557v2#page=1
[A]: a-nearly-linear-bound-for-pratt-trees.md
[C]: the-clock-of-a-mixed-totient-word.md
