# Serial work and the savings from merging a Pratt tree
## The critical bit cost, and a count of the repeated work itself

*Research draft. No additional prime-distribution hypothesis. The finite sieve inputs are from the two companion papers W and T below; there is no use of a conjectured asymptotic for the number or height of chains. No external review or priority claim.*

> **导读**　给 Pratt 树的每个素数节点收取位长的 α 次幂。比较三笔账：所有出现各做一次，同名节点合并后各做一次，以及最长依赖路径。单看最长路径，任意固定正 α 都只有根成本的量级。但当 α = 1 时，前两笔都要多一个 $`\log\log X`$ 因子；单独算合并省下的部分，它只多一个 $`\log\log\log X`$ 因子。两笔同阶的量直接相减得不到这条结论。这里的时间模型只给节点指定费用，不计求因数分解的实际时间；同阶不代表归一化后趋于一个常数。

### 1. The accounting identity

A prime v has one child for each **distinct** prime dividing $`v-1`$. For an integer N take one tree rooted at each prime dividing N, with no charge for a formal root; a prime input gives just its own tree. Write $`C_q(N)`$ for the number of occurrences of a prime q. Put

```math
 W_\alpha=\sum_q C_q(\log q)^\alpha,\qquad
 U_\alpha=\sum_{C_q>0}(\log q)^\alpha,\qquad
 D_\alpha=W_\alpha-U_\alpha .
```

The span $`S_\alpha`$ is the maximum sum of the same costs on one path. Merging identical labels changes no path options below them, and so preserves the span. For instance 43 has children 2, 3 and 7; 7 has children 2 and 3. Each occurrence of 3 gives another 2. The eight occurrences have just four labels and $`D_\alpha=3(\log 2)^\alpha+(\log 3)^\alpha`$.

Here is a short argument for one side of the transition, independent of §§2–6. Use natural logs. From v go to each child q with probability $`(\log q)/\log v`$, stopping with the remaining probability. This is legitimate since the product of the children is at most $`v-1`$. For an integer first choose a prime factor p with probability $`(\log p)/\log N`$, again allowing a stop. This gives **every individual occurrence** of q visit probability $`(\log q)/\log N`$, by telescoping on its unique route in the forest. Thus for $`N>1`$

```math
 W_\alpha(N)=\log N\ \mathbb E_{\rm path}
                    \sum_{q\ {\rm visited}}(\log q)^{\alpha-1}
       \ \le\ \log N\, S_{\alpha-1}(N).                              \tag{1}
```

Take N uniform on the primes or on the positive integers, through X or in $`(X,2X]`$. Set $`L=\log(2X),\ T=\log L`$. By [W: The weighted span of a Pratt tree, Theorem 1](the-weighted-span-of-a-pratt-tree.md), for every fixed $`\alpha>1,\ k>0`$,

```math
  \|S_\alpha\|_k\asymp \|U_\alpha\|_k\asymp\|W_\alpha\|_k
               \asymp L^\alpha,\qquad \|Z\|_k=(\mathbb E|Z|^k)^{1/k}.
```

Indeed $`S_\alpha\le U_\alpha\le W_\alpha`$; the only use of (1) is for the upper bound. For $`0<\alpha<1`$, [Ford, Konyagin and Luca, (1.4)–(1.5) and Theorem 2(i)](https://arxiv.org/pdf/0904.0473#page=3) give $`W_0(p)>.378\log p`$ for almost all primes and $`W_0(p)\le 2\log p/\log 2`$ for all primes. Thus already $`W_\alpha\ge(\log 2)^\alpha W_0\gg L`$ with probability tending to one. For integer inputs this follows too: the expected log sum of exceptional prime divisors is $`o(L)`$ by partial summation, and

```math
          \mathbb E\big[L-\log\operatorname{rad}N\big]\ll1              \tag{2}
```

by summing $`(\log p)/p^j`$ over $`j\ge2`$ and averaging $`L-\log N`$. Estimate (2) also holds for prime inputs by the prime number theorem. Hence $`W_\alpha/S_\alpha\to\infty`$ in probability for $`0<\alpha<1`$, using W. This argument does **not** handle the boundary $`\alpha=1`$: (1) then averages a stopping time.

**Theorem 1.** For all four samples, all fixed $`k>0`$ and each fixed $`\alpha\ge0`$, the three $`k`$-moment scales are as follows. Each entry is up to two positive constant factors.

```math
\begin{array}{c|ccc}
 &\|W_\alpha\|_k&\|U_\alpha\|_k&\|D_\alpha\|_k\\ \hline
 0\le\alpha<1 & L& L T^{\alpha-1}& L\\
 \alpha=1 & LT& LT& L\log T\\
 \alpha>1 & L^\alpha& L^\alpha& L T^{\alpha-1}
\end{array}                                                            \tag{3}
```

For all entries **other than** $`L^\alpha`$ in the last row, two fixed positive constant bounds on the random quantity divided by the entry hold with probability tending to one. The two remaining ratios and their reciprocals are bounded in probability. In particular, for $`0<\alpha\le1`$ even $`U_\alpha/S_\alpha`$ tends to infinity in probability. Ratios may be defined arbitrarily on $`N=1`$.

At $`\alpha=1`$ the fraction saved by merging is thus of order $`(\log T)/T`$, although the fraction of **vertices** saved tends to one. The results also hold up to constant factors with bit length in place of logarithm, since the three work quantities separately are nonnegative weighted counts. These are costs on a prescribed dependency graph, not claims about factoring, certificate construction or processor scheduling.

For context, the companion *Counting the distinct primes in a Pratt tree* gives the prime-dyad order for $`U_0`$; $`U_1`$ is the logarithm of the product of the distinct primes in the graph, also studied by other methods in this series. The clipping argument below is related to the one for polynomial upper bounds in *Which prime chains can inflate a maximal average?* We supply its two-sided version and the pruning argument here. Our only companion estimates are in W and [T: When a named prime enters a Pratt graph, §3](when-a-named-prime-enters-a-pratt-graph.md); in particular neither a fixed-label limit nor a distribution result for lists of prime factors is needed.

### 2. A transition with a short stopping rule

Let $`b=\log 2,\ x=2^n,\ l=nb,\ l_n=(n+1)b`$, and let $`E_n`$ and $`\|\cdot\|_{k,n}`$ use prime average in $`(x,2x]`$, including $`E_0 f=f(2)`$. Write

```math
    Pf(p)=\sum_{r\mid p-1}\theta_r f(r),\qquad
    \theta_r=(\log r)/\log p ,
```

where r ranges over prime divisors. Thus $`P1\le1`$. By T, (5)–(6),

```math
 E_n(1-P1)\ll 1/n,\qquad
 E_n\sum_{\substack{r\ne s,\ r,s\mid p-1\\ r,s\in A}}
       \theta_r\theta_s\ll d^{3/2}+d/n                                  \tag{4}
```

if the fraction of primes in A is at most d on every earlier dyad. The second estimate uses $`\nu=\sqrt d/10`$ when $`0<d\le1`$.

Use fixed integers h and D. On this short stretch call an edge small if its multiplier $`(v-1)/r`$ is at most $`l^D`$ with the **starting** l. Let $`S_i f`$ sum the terminal values $`f(r)`$ on paths with i small steps then one non-small step, with weights $`\theta_r`$ relative to the starting p. Put $`S=\sum_{0\le i<h} S_i`$; this is a substochastic operator. Its mass is missing only when the stopping rule fails to reach a non-small step, including paths killed by the missing mass of P. By W, (6), the probability of any path of h small steps is $`O(n^{-h+o(1)})`$; any small first step costs $`O(n^{-1+o(1)})`$. In particular

```math
              E_n(1-S1)\ll n^{-1+o(1)}.                               \tag{5}
```

Indeed $`S\ge S_0`$ on nonnegative functions and $`P-S_0`$ is supported on the latter event. For large n all children are on earlier dyads.

Here are column estimates, including their exceptional sets. Fix the i small multipliers of product U, and let $`V=2^j,\ M=x/(UV)`$ for a terminal prime $`V<r\le2V`$. By W, §§2–3, (8)–(9), the number of next multipliers ending at this r is

```math
  \ll_h \frac{M P_i}{n(\log M)^i},\qquad
     P_0=1,\quad P_i=(1+\log n)^{O_{h,D}(1)}\ (i>0),                    \tag{6}
```

except for $`O(V n^{-E})`$ **integers** r per prefix and dyad; E can be made arbitrarily large by choosing D. When the transition is possible $`M\ge l^D/2`$. For $`V\le x^{.2}`$ one has $`\log M\gg n`$ and no exceptions. At $`i=0`$ the implied constant is absolute. For given multipliers and r at most one starting p is possible. Thus the fraction of starts having **any** such exceptional transition is $`O(n^{2-E+o(1)})`$: on the exceptions count $`O(M)`$ possibilities, divide by $`\gg x/n`$, sum over $`j<n`$ and use $`\sum 1/U\le (1+D\log l)^i`$.

In particular for tests $`0\le z\ll n^a`$ on earlier dyads and fixed $`s\ge1`$ we have, with arbitrary fixed F by choosing E large in terms of a and F,

```math
\begin{split}
 E_n\sum_{r\mid p-1,\ (p-1)/r>l^D}\theta_r^s z(r)
   &\le \frac Cn\sum_{j<n}\left(\frac{j+1}n\right)^{s-1} E_j z+O(n^{-F}),\\
 E_n(S-S_0)z
   &\ll\frac{(1+\log n)^{C'}}n\sum_{j<n}\frac{E_j z}{1+n-j}
                   +O(n^{-F}).
\end{split}                                                            \tag{7}
```

Here C is absolute. On the good columns use $`\theta_r\le(j+1)/n`$, with $`\ll V/(j+1)`$ prime choices for r. For $`i>0`$ we have $`\log M\gg n-j`$ unless $`n-j=O_{h,D}(\log n)`$, where a power of $`1+\log n`$ suffices.

### 3. Clipping a polynomial envelope

Write $`u_+=\max(0,u)`$. Fix a sufficiently large integer k, a fixed polynomial envelope $`0\le v\ll n^a`$ on preceding dyads and $`E_j v^k\le1`$ there. We will use the following estimate, with $`D`$ always large enough for (7) on the indicated powers. For $`t\ge b/2`$, put

```math
  d_j=\min\{1,(t/(4l_j))^\gamma\},\qquad
  Rv=S[(d_j/d_n)v],
```

where j denotes the dyad index of the terminal label. There exist $`B>0,\ \epsilon>0,\ 0<\gamma<1/(10k)`$ such that, uniformly in t and v, for n sufficiently large,

```math
                      \|(Rv-B)_+\|_{k,n}\le1-5\epsilon.                \tag{8}
```

The threshold in n can depend on the envelope and fixed parameters. The constants in (8) can be taken to depend only on k.

First treat $`S_0`$ without the tilt. Set $`G_u=S_0\min(v,u)`$. For a contributing $`v(r)>u`$ one has

```math
  G_u/u\le(1+\theta_r)/2+
       \sum_{s\ne r,\ s\mid p-1}\theta_s{\bf1}_{v(s)>u/2},\qquad G_u/u\le1.
```

Differentiate $`G_u^k`$ almost everywhere, integrating from $`B_0`$ to infinity. In $`(G_u/u)^{k-1}`$ take the first term to that power plus k times the remaining sum. The first part of the integrated expectation costs $`\ll 1/k+o(1)`$ with absolute leading constant: for $`\theta_r<1/2`$ use $`(3/4)^{k-1}`$, and otherwise $`(1+\theta_r)/2\le\theta_r^{1/3}`$, then (7) applied to $`v^k`$, since $`n^{-1}\sum_{j<n}((j+1)/n)^{(k-1)/3}\ll1/k+1/n`$. For the other part use (4) with $`d=\min(1,2/u,2^k/u^k)`$; integrating $`k^2u^{k-1}(d^{3/2}+d/n)`$ up to the polynomial envelope costs

```math
                  \ll_k B_0^{-1/2}+O_{k,a}((1+\log n)/n).
```

We used $`d^{1/2}\le(2/u)^{1/2}`$ and $`d\le 2^k/u^k`$; the threshold in n may absorb the implicit envelope constant. Choosing k sufficiently large, then $`B_0`$ large, gives

```math
      E_n (S_0 v-B_0)_+^k
         \le E_n[(S_0 v)^k-G_{B_0}^k]\le1/16 .
```

This uses a bound for the **increment**, not just for the whole moment.

For the tilt note $`1\le d_j/d_n\le((n+1)/(j+1))^\gamma`$. By Jensen for subprobabilities and (7), terminals $`j+1<(n+1)/A`$ in $`S_0`$ contribute at most $`O(A^{-.9})+o(1)`$ in kth moment, and $`S-S_0`$ with the tilt contributes $`o(1)`$ by the second line of (7), even bounding the ratio to power k by $`(n+1)^{.1}`$. The remaining part is at most $`A^\gamma S_0 v`$. First take A large in terms of k, then $`\gamma>0`$ sufficiently small. Since $`16^{-1/k}<1`$, the triangle inequality proves (8) with $`B=A^\gamma B_0`$.

For later use let $`Y=S{\bf1}_{l_j>(1-\eta)l_n}`$ for a small fixed $`\eta>0`$, and put

```math
      J=1-S1+S(d_j/d_n-1).
```

The estimates (7) give $`E_n Y\ll\eta+o(1)`$ and $`E_n S{\bf1}_{l_j<2t}\ll t/l_n+n^{-1+o(1)}`$. Whenever $`l_n>t`$, with $`0<\eta<1/2`$,

```math
             J\ge c_{\eta,\gamma}(1-Y),                                \tag{9}
```

since all other terminals have $`d_j/d_n\ge(1-\eta)^{-\gamma}`$, even under clipping at one.

### 4. Two barriers for the number of visits

Put

```math
     N_t=\sum_{\log q>t} C_q,\qquad
     M_t=\sum_{\log q>t}{\bf1}_{C_q>0},\qquad g_t(p)=\frac{tN_t(p)}{\log p}.
```

We first prove a general upper barrier. Let $`g\ge0`$ vanish on $`l_n\le t`$ and satisfy $`g\ll(1+n)^a`$, with fixed $`a\ge1`$. Suppose on $`l_n>t`$, for all sufficiently large n,

```math
  g\le Sg+K t/l_n+O(n^a){\bf1}_{\mathcal E_n},\qquad
       \Pr_n(\mathcal E_n)\ll n^{-H},\qquad H>k(a+2).                   \tag{10}
```

Here K is fixed, and (8) applies for the envelope of degree $`a+1`$. Then

```math
                      \|(g-C)_+\|_{k,n}\ll(t/l_n)^\gamma               \tag{11}
```

with constants independent of t. Indeed set $`v=(g-A(2-d_n))_+/d_n`$ on each dyad and induct on n to show $`E_n v^k\le1`$. The gap between $`2-d_n`$ and $`S(2-d_j)`$ is at least $`d_n J`$, and $`(t/l_n)/d_n\le4^\gamma`$ when $`l_n>t`$. Thus for A sufficiently large in terms of $`\eta,\gamma,B,K`$, (9) gives

```math
 v\le(Rv-B)_+ +(B+4^\gamma K){\bf1}_{Y>1/2}
                        +O(n^{a+\gamma}){\bf1}_{\mathcal E_n}.
```

Use (8), choosing $`\eta`$ small so the second term has norm at most $`\epsilon`$ for large n. The last is $`o(1)`$. The starting threshold is independent of A since $`v\le g/d_n\ll(1+n)^{a+\gamma}`$ on every preceding dyad. Enlarge A to cover the finite initial segment and obtain (11) with $`C=2A`$.

For $`g=g_t`$, the deterministic node bound in §1 gives $`g_t\ll1+n`$. The exact one-step recursion is $`g_t=Pg_t+{\bf1}_{\log p>t}\,t/\log p`$. Unrolling until the first non-small multiplier or h steps gives

```math
       Sg_t\le g_t\le Sg_t+O_h(t/l_n)+O(n){\bf1}_{\text{some h-small path}} .
```

Indeed each prefix consisting only of small steps retains log size $`l_n-O_{h,D}(\log n)`$; the weights at any depth sum to at most one. Choose $`h>H+1`$, then D, so (10) holds.

For the lower barrier put $`v=(A(1+d_n)-K_0g_t)_+/d_n`$ on $`l_n\ge2t`$, zero otherwise. From $`g_t\ge Sg_t`$ and $`1+d_n-S(1+d_j)=(1+d_n)(1-S1)-d_n S(d_j/d_n-1)`$, for $`l_n>C_0 t`$, $`C_0>2`$, we obtain

```math
 v\le (Rv-AJ)_++\frac{3A}{d_n}
                       (1-S1+ S{\bf1}_{l_j<2t}).
```

Induct again on $`E_n v^k\le1`$. Choose $`\eta`$ small and A large so that (8)–(9) bound the norm of the first summand by $`1-4\epsilon`$ for large n. By (5) and the estimates before (9), the other norm is

```math
       \ll A\big((t/l_n)^{1/k-\gamma}+o(1)\big);
```

the error is uniform since $`t\ge b/2`$. Choose $`C_0`$ and the starting n large enough, independently of $`K_0`$. Finally choose $`K_0`$ large enough that v vanishes on $`2t\le l_n\le C_0t`$ or on the finite initial segment: when $`l_n\ge2t`$ the root alone gives $`g_t\ge t/l_n`$. With $`c=A/K_0`$ we have $`\|(c-g_t)_+\|_{k,n}\ll(t/l_n)^\gamma`$, also when $`l_n<2t`$ trivially.

Consequently for the four samples of §1,

```math
   \left\|\left(\frac{t N_t}L-C\right)_+\right\|_k+
   \left\|\left(c-\frac{t N_t}L\right)_+\right\|_k
                   \ll_k(t/L)^\gamma,\qquad b/2\le t\le L .             \tag{12}
```

For integers use $`tN_t/L=\sum_{p\mid N}(\log p/L) g_t(p)`$, Jensen and $`\Pr(p\mid N)\ll1/p`$. The kth power error from the dyads is at most a constant times

```math
              \frac1L\sum_{j\le L/b}(t/l_j)^{k\gamma}
                               \ll(t/L)^{k\gamma},
```

and the missing mass on the lower side costs $`O(1/L)`$ by (2). For primes with $`\log p>L/2`$ it suffices to sum the dyad estimates, weighted by the numbers of primes, and use (2) again. The lower part has exponentially small probability and the bound $`tN_t/L\ll L`$. In both cases one may enlarge the upper and reduce the lower constant.

### 5. Prune first, then count collisions

For every fixed $`M_0>0`$ and sufficiently large fixed integer k, there is a constant $`B_*>1`$ such that

```math
       \left\|\frac{t}{L}(N_t-M_t)\right\|_k
               \ll_{k,M_0}t^{-M_0},\qquad B_*T\le t\le L.               \tag{13}
```

We need this polynomially small error only **above a constant multiple** of T. A sharp transition for any one label is not required.

Fix $`a>M_0+1,\ H>k(a+2)`$. Use $`h>H+5`$ and then E and D sufficiently large for (6)–(10). Call a prime bad if, **on its own dyad**, it starts any path of h small steps, or has any transition in S using an exceptional column in (6). We may also declare a fixed initial collection of dyads bad. By §2 the fraction bad is $`O(n^{-H-2})`$ on large dyads. Delete every path containing a bad prime, including as its last vertex. Denote counts of surviving paths by $`C_q^\circ,N_t^\circ`$.

For a root in dyad n put $`\mathcal E_n=\{\text{some bad prime occurs after fewer than h small steps}\}`$, allowing the empty prefix and using the root's threshold for these steps. This event has probability $`O(n^{-H})`$: for a fixed prefix of product U the endpoint is on $`O(1)`$ dyads at scale $`x/U`$, and determines the start, so the proportion is $`O(n^{-H-2}/U)`$. Now sum over prefixes. Apply (10) to

```math
               g(p)=t^{M_0}\frac{t(N_t(p)-N_t^\circ(p))}{\log p}.
```

The deterministic envelope is $`O((1+n)^a)`$ since the count is zero unless $`t<l_n`$. Outside $`\mathcal E_n`$ every deleted path has already taken a non-small step by the first bad prime: it cannot first take h small steps since its start is good. The prefix before that non-small step is clean, so the **entire deletion** is charged to the remaining suffix, starting at the terminal label of the step. This gives (10) with zero toll. By (11) and the transfer to the four samples, $`\|(t/L)(N_t-N_t^\circ)\|_k\ll t^{-M_0}`$.

Now fix $`q>e^t`$, and set

```math
    a_n=\sum_{2^n<p\le2^{n+1}}\frac{C_q^\circ(p)}p,\qquad
    A_m=\sum_{n\le m}a_n,\qquad m\le L/b .
```

We show $`A_m\ll L^{C_1}/q`$ with a fixed exponent, uniformly. For a clean starting p cut its paths to q at the first non-small step. A path reaching q beforehand has fewer than h edges. Denote its aggregate contribution to $`a_n`$ by $`e_n`$, including the singleton. Over all n in range,

```math
                   \sum_n e_n\ll(1+D\log L)^h/q,
```

since a multiplier list determines p, all the multipliers are $`\le L^D`$, and $`p\ge Uq`$. For each other path apply (6) for the prefix up to the cut and count clean suffixes. For each r this costs $`\ll_h P_i/(Ur n(\log M)^i)`$ in reciprocal weight. Summing $`1/U`$ as in §2 gives

```math
          a_n\le e_n+\frac{C_2}n\sum_{j<n}a_j+
            \frac{C_2(1+\log n)^{C_2}}n\sum_{j<n}\frac{a_j}{1+n-j}.
                                                                         \tag{14}
```

For each j with $`a_j>0`$ we have $`j+1>t/b`$; the sum over $`n>j`$ of the last coefficients is $`O((1+\log j)^{C_2+1}/j)<1/2`$ for large X, splitting at $`2j`$. Sum (14) to m, absorb the last term, and iterate the resulting $`A_m\le 2\sum_n e_n+2C_2\sum_{1\le n\le m}A_{n-1}/n`$. The product of $`1+2C_2/n`$ is polynomial, as asserted.

For any $`r>e^t`$, the probability of a surviving visit to r is therefore $`\ll L^{C_1+1}/r`$, by summing over prime starts p with probability at most $`O(L/p)`$ in all four samples. Two surviving visits to the same q either use different initial primes in an integer forest, or have a common path up to some r and then choose two different children u and v. Regardless of subsequent meetings, the latter probability is bounded by

```math
  \ll L^{C_1+1}\sum_{u\ne v} C_q^\circ(u) C_q^\circ(v)
                         \sum_{\substack{r\le 2X\\uv\mid r-1}}\frac1r
  \ll \frac{L^{3C_1+2}}{q^2}.
```

Here $`r>1`$ and the inner sum is $`O(L/(uv))`$ even over integers. Different initial primes are easier by $`\Pr(uv\mid N)\ll1/(uv)`$. This is a union bound, not independence of branches. Summing over $`q>e^t`$, the probability of any surviving collision is $`O(L^{3C_1+2}e^{-t})`$. Since $`tN_t/L\ll t`$, choosing $`B_*`$ sufficiently large proves (13): the original excess is bounded by the deletion count plus the surviving excess.

### 6. Reading off the three scales

Use the geometric grid $`s=(b/2)2^i,\ i\ge0,\ s<L`$. For $`\alpha>0`$ the three quantities $`W_\alpha,U_\alpha,D_\alpha`$ are respectively comparable to

```math
       \sum_s s^\alpha N_s,\qquad
       \sum_s s^\alpha M_s,\qquad
       \sum_s s^\alpha(N_s-M_s).                                      \tag{15}
```

Indeed a label of log size y contributes at grid points $`s<y`$, the last of which is at least $`y/2`$. For $`\alpha=0`$ take the single point $`s=b/2`$ instead. Use any sufficiently large fixed k in (12)–(13); a smaller moment order will follow by monotonicity and the lower bounds.

For the full tree the moment upper bound follows from $`L\sum_s s^{\alpha-1}`$. At $`\alpha\le1`$ this upper order holds with fixed constants with probability tending to one: by (12) the norm of the excess over the corresponding constant multiple is bounded, up to fixed factors, by

```math
            L\sum_s s^{\alpha-1}(s/L)^\gamma ,
```

which is little-oh of the claimed order. For the distinct count discard all labels of log size $`\le T/2`$ at deterministic cost $`O(\sqrt L\,(1+T^\alpha))`$. For the others it suffices to sum the full count over $`s\ge T/4`$, giving $`O(LT^{\alpha-1})`$ for $`0<\alpha<1`$ and the unchanged bounds for $`\alpha\ge1`$; again the excess norm is little-oh when $`\alpha\le1`$. For $`U_0`$ simply use $`N_{T/2}`$ for the upper tail.

For the repeated count use (12) up to $`B_*T`$, then (13) with $`M_0>\alpha+2`$. The latter sum costs $`O(L T^{\alpha-1-M_0})`$ in norm. On the former range the upper orders in the last column of (3) follow by summing a geometric series, or counting $`O(\log T)`$ terms when $`\alpha=1`$; the excess is negligible since $`(B_*T/L)^\gamma=o(1)`$. This also covers exponent zero under the single-point convention.

For matching lower bounds, with probability tending to one we have simultaneously

```math
 \begin{array}{ll}
        c' L/s\le N_s\le C' L/s & (s\le\sqrt L),\\
        M_s\ge c'L/(2s)& (B_*T\le s\le\sqrt L)
 \end{array}
```

on the grid. Use (12) and (13) with fixed slack, Markov's inequality and the summable geometric errors. Include also $`T/2`$ and $`B_*T`$ themselves. Hence for $`s\le c''T`$ with small fixed $`c''>0`$,

```math
             N_s-M_s\ge N_s-N_{T/2}-e^{T/2}\gg L/s .
```

Indeed the distinct labels above $`T/2`$ number at most $`N_{T/2}`$, and below that level there are at most $`e^{T/2}`$ integers. The first range for $`N_s`$, the second for $`M_s`$, and this last range for the difference give all lower bounds in (15) and at exponent zero except the $`L^\alpha`$ entries. For those entries (1) and W already give the moment assertions. On primes the root suffices for the lower tail in probability. On integers the expected log mass of prime divisors $`\le e^{\delta L}`$ is $`O(\delta L+1)`$ by Mertens' estimate, so by (2) the probability of no prime divisor larger than $`e^{\delta L}`$ is $`O(\delta)+o(1)`$ for fixed small $`\delta>0`$. This proves the remaining assertion about reciprocals and completes the proof.

In particular the logarithm in the saving at $`\alpha=1`$ comes from summing over log sizes **below order T**, whereas most of the work at this exponent comes from much higher labels. Nothing here identifies a pointwise cutoff for the repeated appearance of a named prime.
