# A large deviation for the full work of a Pratt certificate
## Recovering the logarithmic correction even at the critical cost

*Research draft. Upper bounds on actual primes and integers; no distribution hypothesis on primes in progressions. No external verification or priority claim.*

> **导读**　按每个节点的对数收费，同一个素数在不同分支出现几次就算几次。这是整棵展开树的工作量，不是最长路径，也不是实际找因子的耗时。除以根的对数后，它的典型尺度已经是两次对数，不能照搬跨度从常数起步的尾界。但到足够远的上尾，连第二项也能恢复。第一步得把所有小子树合起来计费，重复出现的根也不能漏。第二步沿着工作密度最高的分支走：如果前进时没有足够的缩减，旁边就得有另一棵昂贵的子树，两份代价足够在这里停下。

### 1. Work and statement

Start a tree at each distinct prime factor of N. The children of p are the distinct prime factors of $`p-1`$. Continue to 2. In this **expanded** forest count all occurrences, even when their labels coincide. Define

```math
  W(N)=\sum_{\rm occurrences}\log p,\qquad
  U(N)=\sum_{\rm distinct\ labels}\log p,\qquad
  F(N)=W(N)/\log N ,
```

with value zero for empty forests and at $`N=1`$. Logs are natural. Let $`L=\log(2X)`$, $`T=\log L`$. Sample uniformly among primes or integers through X or in $`(X,2X]`$.

**Theorem 1.** Put $`B=L^{1/2}/T^{70000}`$. Uniformly in the four samples as X tends to infinity,

```math
 \begin{array}{ll}
 \displaystyle\Pr(F>u)\le\exp\{-u(\log u+\log\log u-O(1))\},
                  &T^{30000}\le u\le B,\\[2mm]
 \displaystyle(\mathbb E F^k)^{1/k}\le(1+o(1))\,k/(e\log k),
                  & T^{30001}\le k\le B/T .
 \end{array}                                                        \tag{1}
```

These one-sided bounds apply also to $`W/L`$, to U with either denominator, and with bit lengths used consistently. No matching lower bound is asserted. In particular every fixed power $`L^\delta,\ 0<\delta<1/2`$, lies in the range. The log powers in the endpoints are chosen for convenience.

The cost here is critical in the sense of [*Serial work and the savings from merging a Pratt tree*](serial-work-and-the-savings-from-merging-a-pratt-tree.md): the fixed positive moments of $`W/L`$, after taking their roots, have order T. We will not use that result. For higher costs one has an immediate comparison to weighted **span**. At p follow each child q with probability $`\theta_q=\log q/\log p`$, stopping with the remaining probability; start in the same way on the prime factors of N. The chance to reach any given occurrence is $`\log q/\log N`$, by telescoping. Thus expanded work with charges $`(\log q)^\alpha`$, divided by $`\log N`$, is at most the maximum path sum of $`(\log q)^{\alpha-1}`$. At $`\alpha=1`$ this gives just the ordinary height H (maximum number of vertices), which we will use but only as a preliminary bound. To obtain (1) we keep the averaging in

```math
 F(p)=1+\sum_{q\mid p-1}\theta_q F(q),\qquad
 F(p)\le1+\theta_q F(q)+(1-\theta_q)F(m),\quad m=(p-1)/q.             \tag{2}
```

Sums indexed by q here and below are over primes. The inequality allows a second occurrence of q in m. It uses $`\log m\le\log(p/q)`$, and is valid also for $`m=1`$. On integers $`F(N)=\sum_{p\mid N}(\log p/\log N)F(p)`$.

The two inputs are:

* [C, *A common power window for all positive costs*](a-common-power-window-for-all-positive-costs.md), Proposition 2 and the upward estimates in its proof, §§2–6.
* [S, *Sifting a whole word before the first large multiplier*](sifting-a-whole-word-before-the-first-large-multiplier.md), Lemma 2 and (15).

We state the precise uses below. The first pass gives a bound with a loss of order $`u\log T`$ in the exponent. A second pass removes this loss. The first pass is needed on **both** factors of $`p-1`$ when there is real competition for the work.

### 2. Path estimates and scales

By [C], for $`P\ge T^{20}`$, the event $`H>C P T^{500}`$ has probability at most $`e^{-P}`$. Consequently, on any complete dyad of primes or integers up to $`4X`$, for $`y\ge T^{523}`$,

```math
             \Pr(F>y)\le e^{-c y/T^{500}}.                           \tag{3}
```

Use the local version with parameter $`y/(C' T^{500})`$; bounded dyads are immediate. The same estimate holds on full initial intervals. We may enlarge the constant in the ambient upper endpoint by any fixed factor. In particular, if $`a\le c/(2T^{500})`$ is nonnegative, integration gives

```math
 \mathbb E[{\bf1}_{F>y}e^{aF}]\le C e^{-c y/(2T^{500})}.
```

Here is the downward estimate of [S]. On a prime dyad $`(x,2x]`$, $`x=2^d,\ t=\log x`$, use uniform probability and expectation $`\Pr_d,\mathbb E_d`$. Write

```math
   J=\log t,\qquad K=\sqrt t/J^{20},\qquad h=\lfloor K/J^{40}\rfloor,
   \qquad a_t=t^{-1/2}/J^8 .
```

Only apply this test for large t. Write the multipliers in $`p_{j-1}=1+m_jp_j`$ in boxes $`[M_j,2M_j)`$ with dyadic left endpoints. Stop at the first $`b\le h`$ with a suffix of $`1,\ldots,b`$ of length at most $`\max(1,b/J^2)`$ whose sum of $`\log M_j`$ is at least $`K/J^5`$. Before a stop the multiplier product is below $`e^{2K}`$. With R the maximum running prefix length (capped at h, and excluding a stopping step), there is a bad set containing $`R=h`$, with

```math
 \Pr_d(R\ge i)\ll a_t^i,\qquad
 \mathbb E_d\bigg[{\bf1}_{\rm not\ bad}\sum_{q\in\mathcal B_i(p)} f(q)\bigg]
            \le C a_t^i\sum_{j<d}\frac{\mathbb E_j f}{j+1}.          \tag{4}
```

Here $`0\le i\le h`$ in the first estimate and $`0\le i<h`$ in the second. The list $`\mathcal B_i`$ counts endpoints at a stop at $`b=i+1`$, with path multiplicity; f is any nonnegative function on primes. With a lower cutoff $`t_0`$ on dyad base logs, in any of the four samples the probability of reaching any bad vertex at or above the cutoff is at most

```math
                      L^C e^{-c h(t_0)\log t_0}.                     \tag{5}
```

The product bound also implies that at the end of any running prefix with multiplier product A, the current prime lies in $`[x/A-1,2x/A]`$ and its log is $`t+O(K)`$. Given the prefix multipliers it determines the original prime. For i such positions,

```math
                          \sum 1/A\le (C K)^i                         \tag{6}
```

by the harmonic sum over each multiplier separately.

### 3. A first estimate: the large vertices

We claim in all four samples

```math
 \Pr(F>v)\le\exp\{-v(\log v-\log T-O(1))\},
 \qquad T^{10000}\le v\le \sqrt L/T^{52000}.                         \tag{7}
```

Put

```math
                  R_0=v^2 T^{101000},\qquad P=vT^2 .
```

Call a prime high if its dyad base log is at least $`R_0`$. We have $`R_0\le L/T^{3000}`$. Use (4) with this cutoff. The exceptional probability in (5) is at most $`e^{-2P}`$, since $`h(R_0)\log R_0\gg\sqrt{R_0}/T^{59}`$.

The high part of F, by the path experiment, is bounded by the longest path of high vertices. On each prime let D be that longest length, set to zero if any high bad vertex is reachable. Below the cutoff set D to zero. With $`s=\log(v/T)`$, write $`V_d=\mathbb E_d e^{sD}`$. On a clean start either the path terminates its high portion by the first stop or it continues from an endpoint of (4). The first possibility costs at most $`(1+R)s`$ in the exponent. The second costs $`(1+i)s`$ before that endpoint. Taking the sum as an upper bound on the maximum gives

```math
              V_d\le C e^s\left(1+\sum_{j<d} V_j/(j+1)\right)
```

by (4), since $`a_t e^s=o(1)`$ uniformly. Iterating on the parenthesis gives $`\log V_d\ll T e^s\ll v`$. To take the maximum over the prime factors of an integer, sum over p with weight $`O(1/p)`$, at a cost at most $`O(1+L)`$ outside the exponential. Covering a prime sample by dyads costs only a constant factor. Thus the probability that the high part exceeds $`v-5v/T`$ is at most the right side of (7), up to a constant in the exponent.

To handle **all** low subtrees simultaneously we need a small upward cost. There is an event $`\mathcal A`$ with complementary probability at most $`e^{-2P}`$ on which the following hold:

1. Every high path has fewer than $`M=\lceil32P\rceil`$ edges and avoids a fixed exceptional set E.
2. From each high q, summing over all upward paths of at most M edges through high vertices outside E up to $`2X`$, including the path of length zero when allowed,

```math
          \sum_{\rm paths} q/p_{\rm top}\le A_0=\exp(v/T^{700}).     \tag{8}
```

For clarity these assertions follow from the proof of [C], not from just its height statement. Run its band construction in a larger ambient scale $`T_*=T^{200}`$, i.e. with upper log $`L_*=\exp T_*`$. We have $`P\ge T_*^{20}`$ and $`P T_*^{500}<R_0`$. Use [C], Lemma 3 and (4), in its bands starting at $`P T_*^{500}`$, then restrict the paths to the high vertices here. The exceptional sets together have reciprocal mass at most $`e^{-7P}`$. With $`k_0=\lceil P/T_*^{10}\rceil`$, the bound for any specified length $`l\le M`$ from [C], §6 before summing lengths, is

```math
                    \exp\{O(T_*^6+k_0 T_*^6)-l/10\}.
```

Indeed the $`O(T_*^5)`$ bands require choices of lengths and crossing steps costing $`O(T_*^6)`$ in the log, and the internal pieces cost $`O(k_0T_*)`$ per band besides the negative length term. As $`T_*^6=T^{1200}`$ and $`P/T_*^4=v/T^{798}`$, summation gives (8). For paths of M edges without exceptions the same estimate summed from the lower end against $`1/q`$ gives top reciprocal mass at most $`(1+L)A_0 e^{-M/10}`$, by telescoping. In this use take the specified-length bound with its positive factor bounded by $`A_0`$. In the presence of E, take the highest exception on the first M edges, or anywhere if the path is shorter. A first step above it costs at most $`1+L`$, then apply (8); include the case of no such step. Thus the cost is at most $`e^{-7P}(1+(1+L)A_0)`$. Converting top reciprocal mass to probability costs $`O(L)`$ on primes and $`O(1)`$ on integers, proving the assertions.

### 4. Marking an antichain with repetitions

Mark the boundary consisting of the **first** low occurrences on all descending paths, including initial low primes. The boundary log weights sum to at most $`\log N`$, since the sum does not increase on replacing a vertex by its children. Put

```math
    Z=\frac1L\sum_{q\ {\rm on\ boundary}}
           (\log q) F(q){\bf1}_{F(q)>v/T},
    \qquad \sigma=\frac{L}{C_0 R_0 T^{500}} .
```

The sum counts occurrences. Since $`\log q\le 2R_0`$ on the boundary, (3) with $`C_0`$ sufficiently large gives

```math
 \begin{split}
   w(q)&={\bf1}_{F(q)>v/T}(\exp\{\sigma(\log q) F(q)/L\}-1),\\
   \sum_{\rm low\ } w(q)/q&\le \exp(-c' v/T^{501}).                  \tag{9}
 \end{split}
```

We used $`O(L)`$ complete dyads, charging at most a constant times the mean per dyad.

We claim $`\mathbb E[{\bf1}_{\mathcal A} e^{\sigma Z}]\le1+o(1)`$. Expand into nonnegative products of w on subsets of boundary occurrences. A set of r chosen occurrences, $`r\ge1`$, determines the union of their paths to the initial roots. Remember the order of children and roots, say by increasing label. Suppress unary vertices, including unary stretches at the top. The resulting ordered forest has r leaves and fewer than r branching vertices, hence at most $`C^r`$ possible shapes (encode a depth-first walk with a dummy root).

For each shape, sum over labels and the suppressed stretches, requiring only the necessary conditions below. The target weight at each selected initial root p is $`1/p`$: on integers the probability for all those distinct roots is at most $`C/\prod p`$ by divisibility, and on a prime sample there is just one root, with probability at most $`CL/p`$. Thus an extra factor $`CL`$ suffices. Now work from the top down in this sum.

* For a fixed high vertex $`r'`$ at the lower end of a unary stretch, summing the reciprocal weight of the top gives at most $`A_0/r'`$ by (8). An empty stretch is included. At a low leaf q, allow a direct stretch of length zero, or first move upwards once from q to a high p, then use (8). Since $`\sum_{p\le 2X:\ q\mid p-1}1/p\le (1+L)/q`$, the cost including the mark is at most $`C L A_0 w(q)/q`$.
* At a branching vertex p whose **immediate** children in the selected forest have labels $`z_1,\ldots,z_j`$, these labels are distinct primes, so

```math
             \sum_{\substack{p\le2X\\ \prod z_i\mid p-1}}\frac1p
                       \le\frac{1+L}{\prod z_i}.                   \tag{10}
```

Apply this after bounding the stretch above p. Only now forget the distinctness condition and sum the descendant contributions separately.

Every subset in the expansion is represented: labelled paths distinguish occurrences even in branches that later have the same label. There is no need to assume that two branches never meet again. After (10) the separate sums include choices with equal labels as well as with different ones. In particular no independence of subtrees is being used. The contribution for size r is bounded by

```math
                   \left[(C L A_0)^C\sum_{\rm low\ }w(q)/q\right]^r.
```

This proves the claim by (8)–(9). Since $`\sigma\gg T^{2500}`$, on $`\mathcal A`$ the probability of $`Z>v/T`$ is at most $`e^{-2P}`$. For $`N\ge\sqrt X`$, the low part of F is at most $`v/T+3Z`$, by grouping the low subtrees at the boundary. The smaller N have probability $`e^{-\Omega(L)}`$. Together with §3 this proves (7).

### 5. Which path to follow

We now prove the sharper estimate on a **complete prime dyad** $`(X,2X]`$, with X a power of two. In this section and the next two we allow the extra range

```math
             T^{20000}\le u\le \sqrt L/T^{60000}.
```

Take

```math
 \begin{split}
  &s=\log u+\log\log u,\qquad \tau=T^{-600},\qquad t_0=L/T^{3000},\\
  &V=u T^{503},\qquad \delta=\frac{40\log T}{\log u}.
 \end{split}                                                       \tag{11}
```

Thus $`0<\delta\le.002`$. A dyad is exposed if its base log $`t\ge t_0`$. Whenever $`t_0\le t\le L`$,

```math
               C e^s a_t\,t^\delta=o(1)                              \tag{12}
```

for any fixed C. Indeed for $`\log u\le T/4`$ there is a fixed power saving in L. Otherwise $`\delta\le 160\log T/T`$, which is absorbed by our upper endpoint even at $`t=t_0`$.

With probability at least $`1-e^{-3uT}`$, the following hold at the root and throughout the exposed part of its tree:

* $`H(N)\le V`$, so every descendant prime, exposed or not, has F at most V.
* No exposed bad label is reached.
* At every exposed p,

```math
           \sum_{\substack{q\mid p-1\\ \theta_q<\tau}}\theta_q F(q)
                          \le u/T^3 .                               \tag{13}
```

The first two claims follow from [C] with $`P=uT^2`$ and (5). For (13), the part with $`F(q)\le T^{523}`$ is at most $`T^{523}`$ by the sum of the weights. On each exposed dyad, exponentiate the rest with parameter $`T^7`$, majorizing each $`\theta_q`$ by $`\tau`$. For any set of distinct prime divisors q required in $`p-1`$, discarding primality gives probability at most $`Ct/\prod q`$. Expanding the exponential as a product shows that its mean is at most

```math
   C t\exp\left\{\sum_{q\le 2X}
        \frac{{\bf1}_{F(q)>T^{523}}}{q}(e^{T^7\tau F(q)}-1)\right\}
                         \ll t
```

by (3). Hence local failure has probability at most $`e^{-uT^3}`$.

To transport this estimate, restrict to trees avoiding exposed bad labels. In an initial running prefix of length $`i\ge100u`$ use the first estimate in (4), giving at most $`e^{-20uT}`$ for the existence of such a prefix. For shorter running prefixes use (6): the local probability of failure at their end must be multiplied by at most $`C/A`$ for each specified prefix. This follows from the dyad location and uniqueness just before (6), or directly by comparing the prime counts at $`x/A`$ and x. Thus the sum costs $`e^{O(uT)}`$ times the local failure probability. After a stop use (4) for the indicator of reaching a failure without reaching any exposed bad label. The resulting probabilities are bounded by

```math
                 Z_d\le e^{-15uT}+C\sum_{j<d} Z_j/(j+1).
```

They vanish below the cutoff and iteration loses only $`L^C`$. This proves the three claims. The short-prefix restriction here avoids multiplying a local exceptional probability by the cost of arbitrarily many tiny moves.

At each exposed p select, among the prime factors with $`\theta_q\ge\tau`$, one maximizing $`F(q)`$; break ties by label. If there is none, stop. Otherwise abbreviate $`\theta=\theta_q,\ m=(p-1)/q`$. Call this a **fork** when

```math
  \theta\le1-\tau
       \quad\hbox{and}\quad
    \left(\theta\le1/2\ \text{or}\ F(m)>F(q)/2\right).
```

At a fork stop, charging the whole current F. On every continuing edge, (2) gives

```math
 F(p)\le1+\theta^{1/4}F(q)
                  +{\bf1}_{\theta>1-\tau}(1-\theta)F(m).             \tag{14}
```

For the middle range use $`(1+\theta)/2\le\theta^{1/4}`$ on $`[1/2,1]`$; in the top range use $`\theta\le\theta^{1/4}`$.

Define the auxiliary score Y on primes recursively, setting it to zero below the cutoff, wherever an exposed bad label is reachable or (13) fails locally, and when there is no selection. Otherwise take

```math
 Y(p)=
 \begin{cases}
   (\log p)^{1/4}\min(F(p),V) &\text{at a fork},\\
   (\log p)^{1/4}\big(1+{\bf1}_{\theta>1-\tau}(1-\theta)F(m)\big)+Y(q)
            &\text{on a continuing edge}.
 \end{cases}
```

The exceptions just estimated ensure, outside their union, that

```math
                       F(N)\le Y(N)/(\log N)^{1/4}+O(u/T).          \tag{15}
```

Indeed a vertex without a selection has F at most $`1+u/T^3`$, an unexposed terminal costs at most $`V((t_0+\log2)/\log N)^{1/4}=o(u/T)`$ after scaling, and a fork is paid in full. Equation (14) telescopes on all previous edges.

### 6. Two bills at a fork

Fix a starting exposed dyad d and a running prefix of length i in its stopping test. Write p' for the prime there. A fork can occur only on a stopping step: indeed $`\log m\ge\tau\log p'-o(1)\gg\tau t`$, far above $`K/J^5`$. At such a fork both q and m have logs between $`L/T^{4000}`$ and L, for large X. Thus, for either prime q or integer m, on every complete dyad meeting this range, (7) implies

```math
             \Pr(F>v)\le\exp\{-(1-\delta/20)v\log v\},
              \qquad u/(3T)\le v\le 2V.                             \tag{16}
```

Indeed the lower endpoint exceeds the required local log power, and the available upper endpoint is at least $`\sqrt L/T^{55001}`$. Also $`(\log T+O(1))/\log v\le\delta/20`$. The dyads can be taken all the way to the actual q and m separately, without any joint distribution assertion.

Let $`u/T\le y<V`$. We claim that the probability, starting on a nonbad root in this dyad, of a fork after i running steps with (13) valid at p' and $`F(p')>y`$ is at most

```math
       e^{O(T)}(C a_t\,t^\delta)^i
                  \exp\{-(1+\delta/4)y\log y\}.                     \tag{17}
```

The prefix in this estimate is not prescribed; any chosen path qualifies. By (13) and the choice of the child,

```math
              F(q)> y-1-u/T^3\ge (1-\delta/100)y .
```

If $`F(m)\le F(q)/2`$, the fork must have $`\theta\le1/2`$. Equation (2) then gives $`F(q)>1.3 y`$. Apply (4) to the indicator of this last event restricted to the relevant dyads, and use (16). This gives (17) directly.

Otherwise $`F(m)>.49y`$. Keeping just the test on q and using (4) and (16) gives

```math
                  CT a_t^i e^{-(1-\delta/10)y\log y}.                \tag{18}
```

For a second bound, prescribe all i prefix multipliers of product A. In dyads with $`q\asymp Q,\ m\asymp M'`$ admitting a choice, $`QM'\ll x/A`$. Each pair determines the root. Forget all joint conditions, including primality of p', and count q and m separately using (16). Both tests together now cost at most

```math
             C(x/A)\exp\{-1.4 y\log y\}
```

pairs on a dyad pair, since the two lower thresholds are $`(1-\delta/100)y`$ and $`.49 y`$. There are $`O(L^2)`$ pairs of dyads. Divide by the prime count and sum (6), giving the second bound

```math
                   e^{O(T)}(C K)^i e^{-1.4 y\log y}.
```

Take its power $`\delta`$ and that of (18) to $`1-\delta`$. Since $`K/a_t\le t`$ and
$`(1-\delta)(1-\delta/10)+1.4\delta\ge1+\delta/4`$, this proves (17). The power is small: enough to recover the logarithmic correction but not enough to destroy (12).

### 7. One block of the score

Set $`v_0=s/L^{1/4}`$, $`s_d=v_0((d+1)\log2)^{1/4}`$ and $`U_d=\mathbb E_d e^{v_0 Y}`$. We will prove

```math
                   U_d\le e^{C u}+ C e^{s_d}\sum_{j<d} U_j/(j+1).    \tag{19}
```

Below the cutoff $`U_d=1`$. On an exposed dyad $`s_d\le s`$. Read only the selected path until the first stop in (4), or until the score terminates, whichever comes first. For each initial portion of i steps still running, the sum of the side charges from (14), before multiplication by log weights, is at most

```math
                      \frac C t\sum_{l\le i}(\log m_l)^2
                            \ll K^2/t=J^{-40} .
```

Here $`F(m_l)\ll\log m_l`$ by halving, $`1-\theta\ll(\log m_l)/t`$ for these moves, and their product is at most $`e^{2K}`$. Thus the factor in the exponential from these i steps is at most $`C e^{i s_d}`$, because $`J\sim T`$. If the score terminates with no stopping step of (4), the expectation is bounded by (4) and (12). Failure to stop within h moves cannot matter on a nonbad root.

At a fork after i such moves, the part up to $`y=u/T`$ in the layer-cake integral for the terminal exponential costs at most $`e^{O(u)}`$ after summing i by (4) and (12). For the remainder integrate (17) against $`s_d e^{s_d y}`$ up to V, multiplying by $`C e^{i s_d}`$. The i series is bounded by (12). Since

```math
           s\le\log y+2\log T,\qquad \delta\log y\ge39\log T
           \quad (y\ge u/T),
```

this contribution is at most $`e^{O(u)}`$ too.

It remains to continue at a stopping step $`b=i+1`$. Besides the continuation $`e^{v_0 Y(q)}`$ and the factor $`C e^{b s_d}`$, we owe a possible side factor, only if $`\theta>1-\tau`$. If it is absent or $`F(m)\le b T^{530}`$, it costs at most $`e^b`$ since $`s\tau T^{530}=o(1)`$. Apply (4) to the continuation and sum using (12), obtaining the second term in (19).

For the other case one must not just apply (4) to a function depending on m as well as q. Fix the i prefix multipliers and q. Discard primality of p' and all remaining constraints except the upper bound $`m\le 2x/(Aq)`$ and the large value of $`F(m)`$. By (3) for integers,

```math
              \sum_{\substack{m\le 2x/(Aq)\\ F(m)>bT^{530}}}
                      e^{s\tau F(m)}
                    \ll\frac{x}{Aq} e^{-b T^{20}} .
```

Each term specifies at most one root. Thus after normalization and summing (6), this part at index i costs at most

```math
        C t(C K)^i e^{b s_d-b T^{20}}\sum_{j<d}U_j/(j+1).
```

Here the remaining sum used $`1/q`$ on complete dyads. The bound is more than sufficient even after summing i. This proves (19).

Iterate (19) on $`1+\sum_{j<d}e^{-Cu}U_j/(j+1)`$ with C large. The log growth is at most

```math
           C'\sum_d e^{s_d}/(d+1)
                     \ll T+\int_1^s e^w\,dw/w\ll T+e^s/s\ll u.
```

The sum runs up to the starting dyad. Terms below unit tilt cost $`O(T)`$; above it use integral comparison to the right with the last term separately. Hence $`\log\mathbb E e^{v_0Y(N)}\ll u`$. By (15), on a complete prime dyad $`\log N/L=1+O(1/L)`$, so Markov's inequality gives

```math
                   \Pr(F(N)>u)\le e^{-s u+O(u)}+e^{-3uT}.          \tag{20}
```

### 8. Changing the root and taking moments

Return to the range in (1). Discard $`N<\sqrt X`$ at cost $`e^{-\Omega(L)}`$. On primes apply (20) to covering dyads with their own upper log scales, using the slack in (11). On integers first discard the possibility of

```math
             \sum_{\substack{p\mid N\\ \log p<\tau\log N}}
                    \frac{\log p}{\log N} F(p)>u/T^3 .
```

This costs at most $`e^{-uT^3}`$ by the same product argument as for (13), with divisibility of N instead of $`p-1`$. For the other primes one has $`\log p\ge L/T^{601}`$. If $`F(N)>u`$, some such prime has $`F(p)>u(1-T^{-3})`$. On each dyad meeting this range (20) applies at that threshold, since
$`\sqrt{L/T^{601}}/T^{60000}\gg B`$. Sum the divisor probabilities $`O(1/p)`$, losing $`O(T)`$ outside the exponential by the dyadic prime counts. This proves (1) for the probabilities.

The deterministic bound $`F\ll L`$ and the tail at B make the contribution beyond B to the k-th moment $`o(1)`$, uniformly up to $`k=B/T`$. Below $`k/(\log k)^2`$ the k-th root costs $`o(k/\log k)`$. This last threshold exceeds $`T^{30000}`$ for the asserted k. In the remaining integral the coefficient $`\log u+\log\log u-O(1)`$ is at least $`(1-o(1))\log k`$. Bounding by the full gamma integral and using Stirling gives (1).

Finally there are $`O(\log N)`$ occurrences deterministically. Indeed the number of odd occurrences below and including an odd root p is at most $`\log_2 p`$ by induction: the odd children have product at most $`(p-1)/2`$. Each odd occurrence contributes exactly one child labelled 2, and at most one extra 2 occurs as an initial root. Thus using bit lengths multiplied by $`\log 2`$ changes normalized work by at most a bounded amount, including a possible relative change $`O(1/\log N)`$ in the denominator since $`F\ll\log N`$. The proof with its slack also applies at the endpoints after a bounded shift. For $`W/L`$ and U use pointwise domination. These are sums for specified factors; no cost of discovering the factors is being estimated.
