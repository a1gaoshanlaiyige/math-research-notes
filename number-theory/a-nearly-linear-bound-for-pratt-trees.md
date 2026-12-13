# A nearly linear bound for Pratt height on the double-logarithmic scale
## A centered link, a descending pair and a sieve after an anchor

> **导读**　置 $T=\log\log X$。取任意固定 $B>0$，除去各自总体中 $O_B(e^{-BT})$ 的比例后，素数的 Pratt 高度和整数的 Carmichael 迭代时间都不超过 $T\exp(O((\log\log T)^2))=T^{1+o(1)}$。证明不假设大模数素数分布。对 $\log p>T^{500}$ 的高段已经得到 $O_B(T)$，这里用单边中心化、相邻下降与大乘子后缀筛；余下低段调整前文的参数。本稿不主张整个高度为 $O(T)$。本文为研究稿，未经同行评议。

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

### 1. Two cutoffs

For primes put $q\prec p$ if $q\mid p-1$. Write $H(p)$ for the number of vertices on a longest path descending from $p$ to $2$, and $H_{>z}(p)$ for the maximum number of vertices above $z$ on such a path. Write $\mathcal L(n)$ for the number of iterations of Carmichael's function $\lambda$ to reach $1$. Throughout,

```math
L=\log X,\quad T=\log L,\quad W=T^{500},\qquad
 D=\exp((\log\log T)^2).
```

All thresholds concern sufficiently large $X$; unadorned logarithms are natural. Exceptional proportions refer to primes up to $X$ for the prime assertions, and to integers up to $X$ for the integer assertions.

**Theorem 1.** Given fixed $B>0$, outside exceptional proportions $O_B(e^{-BT})$ we have

```math
H_{>\exp W}(p)\ll_B T,\qquad
 H(p)\le T D^C,\qquad
 \mathcal L(n)\le T D^C                                                \tag{1}
```

with an absolute $C$. For the same good integers, every word in Euler's $\varphi$ and Carmichael's $\lambda$ of length at least $C_B T$ has output with no prime factor above $\exp W$.

In particular both full-height upper bounds are $(\log\log X)^{1+o(1)}$. We do not obtain a constant times the double logarithm for the full heights. For background see [Ford, Konyagin and Luca, Theorem 4](https://arxiv.org/pdf/0904.0473#page=5) and [Harland, Corollary 4](https://arxiv.org/pdf/1203.4791#page=3). Our lower range uses [Centering a sieve separately on each link](centering-a-sieve-on-each-pratt-link.md), denoted by [C], with a change of parameter justified in §6. The high range in §§2–5 does not require that multi-link estimate. No equidistribution hypothesis for the primes is used.

Write $\mu(E)=\sum_{p\in E}1/p$. The proof runs in the direction of **increasing** primes. A single centered square controls a large multiplier for virtually every starting prime. Small multipliers can cost far too much if treated independently. A drop in size from one multiplier to the next pays back part of this cost, and a whole string with many very small multipliers can be sieved in the first large variable. This latter variable is the anchor.

### 2. A convenient elementary sieve

For $k$ linear forms $a_i n+b_i$ with positive integral slopes and distinct ratios $b_i/a_i$, let $\Delta$ be the absolute product of the slopes and of all pair determinants. Write $P_s=\prod_{p\le s}p$. For $R/k$ sufficiently large and $y=\exp(R/(50k))>2k$, the sum of $1/n$ over
$e^R\le n<e^{2R}$ where all values are primes exceeding $y$ is at most

```math
C R\left(\frac{Ck}{R}\frac{P_{2k}\Delta}{\varphi(P_{2k}\Delta)}\right)^k
       + C e^{-R/3}.                                                   \tag{2}
```

Here and below numerical constants in estimates may change from one occurrence to another.

Indeed keep just the primes $2k<p\le y$ not dividing $\Delta$, each with $k$ forbidden classes. Let $I_p$ indicate their union for $p$. For squarefree $d\le Z=e^{R/10}$ supported on these primes use

```math
G=\sum_d\prod_{p\mid d}\frac{k}{p-k},\qquad
 \Lambda=\frac1G\sum_d\prod_{p\mid d}\frac{k/p-I_p}{1-k/p}.
```

This equals one on the sifted set. In independent uniform residues the square has mean $1/G$, by orthogonality. The coefficient of $\prod_{p\mid l} I_p$ has magnitude at most one: in $G$ one may take all eligible $d'\le Z/l$ coprime to $l$, and multiply each by each divisor of $l$. This accounts for the full factor $\prod_{p\mid l}(1-k/p)^{-1}$ in that coefficient. Thus the discrepancy for the square on any interval is $O(Z^4)$, using at most $Z^2$ pairs and at most $Z^2$ classes per pair. Partial summation gives the stated error.

The unrestricted Euler product for $G$ assigns mean $\sum_{p}^{*} k(\log p)/p\le R/50+O(k)$ to $\log d$, where the star denotes the retained primes. Hence $G$ is at least half that product. Use $1-k/p\le(1-1/p)^k$ and Mertens' bounds to get (2). We also use the elementary consequence $N/\varphi(N)\ll1+\log\log(3N)$, by splitting at $\log(3N)$. Thus when $v\ge W/2,\ k\ll_B T$ and $\log(2\Delta)\ll k^2v$, the ratio in (2) is $O(\log v)$. These Mertens estimates can for example be read from [Villarino, §§1.3–1.4](https://arxiv.org/pdf/math/0504289#page=4).

### 3. The cost of climbing backwards

Write $p_i=m_i p_{i-1}+1$, $p_0=q$. For every prime $q\le X$ and every $h\ge0$,

```math
\sum_{q=p_0\prec p_1\prec\cdots\prec p_h\le X}\frac{q}{p_h}
            \le \exp(C(T+h)).                                         \tag{3}
```

To prove this, majorize the summand by $\prod m_i^{-1}$. Group each $m\ge2$ by $j=\lfloor\log_2\log m\rfloor$, putting $m=1$, possible only in $2\prec3$, in group $-1$. The indices lie between $-1$ and $O(T)$. The following costs hold uniformly in the prime immediately before a group:
* one step in group $j$ costs $O(1)$;
* two successive steps in groups $j>j'$ cost $O(2^{j'-j})$.

For the first use (2) with slope a prime. For the second fix the second multiplier $n$, and apply (2) in the first multiplier $m$, with forms $qm+1,n(qm+1)+1$. The bad primes divide $qn(n+1)$. The multiplier $n$ contributes the harmonic sum of $((n/\varphi(n))((n+1)/\varphi(n+1)))^2$ in its group, which is $O(2^{j'})$. Indeed $\sum_{n\le Y}(n/\varphi(n))^4\ll Y$ follows by expanding over squarefree divisors, with convergent Euler product for the mean bound, then use Cauchy and partial summation. Bounded groups needing a larger sieve parameter cost only a change to the constants.

Put $D_0=\sum_{i<h}(j_i-j_{i+1})_+$. Among the two parities choose disjoint successive drops totaling at least $D_0/2$. The fixed-profile cost is at most $C^h 2^{-D_0/2}$, by applying the preceding bounds successively. Since
$\sum_{i<h}|j_i-j_{i+1}|=2D_0+j_h-j_1\le2D_0+O(T)$,
summing the first position and a geometric series for each signed difference proves (3).

We need a version without paying for the first position. For $q>e^W$ call a link starting at $q$ **tiny** when $\log m<(\log q)^{7/10}$. Use this definition at the current prime, not the first one. For fixed $b>0$, a nontiny link and the next $r$ tiny links, $1\le r\le bT$, together cost at most

```math
C^{r+1}.                                \tag{4}
```

Here $C$ is absolute for $X$ sufficiently large in terms of $b$. Number the groups $j_0,\ldots,j_r$ for these links, and let $j_*=\lfloor(7/10)\log_2\log q\rfloor$. We have $j_0\ge j_*$. During the subsequent tiny links the log prime stays below $2(\log q+\log m_0+1)$: up to a first crossing the total further increase is at most $r(1+(2(\log q+\log m_0+1))^{7/10})=o(\log q+\log m_0)$. Hence $j_r\le\max(j_*,(7/10)j_0)+O(1)$. The total drop is at least $(3/10)(j_0-j_*)-O(1)$, and the total variation is at most twice the total drop plus $O(1)$. Split the discount $2^{-D_0/2}$ in two: one part sums $j_0-j_*$, the other all signed differences. This proves (4).

### 4. Pointwise control outside a very small set

For $w\ge W/2$, $w^{7/10}\le u\le w$, all but a set of primes $e^w<q\le e^{2w}$ of reciprocal mass at most $e^{-w^{11/20}}$ satisfy

```math
\sum_{\substack{e^{w^{7/10}}\le m\le e^u\\qm+1\ {\rm prime}}}
                \frac1m \le C u/w .                                    \tag{5}
```

We need only two values of $u$ per band. Here is the one-link centering argument, included to quantify the exception.

Write $z=e^{w^{3/5}}, Z=e^{w/40}, V_z=\prod_{p\le z}(1-1/p)\asymp1/\log z$ and $r=2\lceil100\log w\rceil$. Let $U_m(q)$ be even inclusion-exclusion through order $r$ for the forbidden events $p\mid mq+1$, $p\le z$. It is nonnegative, and one on the desired primes. For $q$ prime in our band, each small prime excludes one class of $m$. Thus

```math
\sum_m U_m(q)/m\ll V_z u ,                            \tag{6}
```

where henceforth the $m$ range is that of (5) without primality. Indeed the complete mean as a function of $m$ is $V_z+O(w^{-10})$ by the factorial tail with parameter $\sum_{p\le z}1/p\le\log w+O(1)$. The discrepancy in (6) is $O(z^{r+1}e^{-w^{7/10}})$.

On the high primes use

```math
G=\sum_d1/\varphi(d),\qquad
 \Lambda_m(q)=G^{-1}\sum_d\prod_{p\mid d}Y_{p,m},
 \qquad Y_{p,m}=\frac{1/p-{\bf1}_{p\mid mq+1}}{1-1/p},
```

with $d\le Z$ squarefree supported on $p>z$. Then $G\ge V_z\log Z$: strip all primes at most $z$ in the harmonic sum up to $Z$, and then group the rough part by its radical, extending the exponent sums to infinity. Again $\Lambda_m=1$ on solutions. Let $\mathbb E_*$ denote expectation in independent uniform residues of the **integer** $q$, and put

```math
C_m=\mathbb E_* \Lambda_m^2,\qquad
                 F_m=\Lambda_m^2-C_m .
```

For $p\nmid m$ the local factor has zero mean and second moment $1/(p-1)$; for $p\mid m$ it is constant $1/(p-1)$. By grouping the terms of $\Lambda_m$ by the part of $d$ coprime to $m$ and using orthogonality,

```math
C_m\le G^{-1}\prod_{p\mid m,\ p>z}(1+1/(p-1))^2\ll G^{-1}.
```

Consequently the uncentered contribution $\sum_m U_m(q) C_m/m$ on a prime $q$ is $O(u/w)$.

For fixed $m,n$ we claim

```math
|\mathbb E_* F_m F_n|\le
 \begin{cases}w^{O(1)}/z,&m\ne n,\\ w^{O(1)},&m=n.\end{cases}            \tag{7}
```

Expand the squares, writing $Y_{p,m}$ and $Y_{p,m}^2$ each as a constant of size $O(1/p)$ and a bounded multiple of
${\bf1}_{p\nmid m}({\bf1}_{p\mid mq+1}-1/p)$.
Centering removes the empty active set. Only identical nonempty active sets survive in the two expansions. At each common active prime the covariance has magnitude at most $1/p^2+{\bf1}_{p\mid m-n}/p$. There are at most three divisor-incidence choices on each side at any used prime. Summing the inactive factors absolutely costs at most $\prod_{p\le Z}(1+C/p)=w^{O(1)}$; for the active factors use

```math
\prod_{z<p\le Z}(1+C/p^2+C{\bf1}_{p\mid m-n}/p)-1 .
```

For $m\ne n$ this is $O((1+w)/z)$ by the number of prime divisors of the difference. This gives (7). The low-factor mean $\mathbb E_* U_m U_n$ is also $w^{O(1)}$, by absolute expansion since at each prime the intersection of any nonempty set of conditions costs at most $1/p$. By the disjoint prime ranges and $\sum_m m^{-2}\ll e^{-w^{7/10}}$,

```math
\mathbb E_* \left|\sum_m U_m F_m/m\right|^2
                         \ll w^{O(1)}/z .
```

The same bound holds on each dyad $Q/2<q\le Q$ of all integers with $Q\ge e^w$. Indeed the four divisors and low-prime terms give at most $O(Z^4 z^{2r+2})$ bounded periodic terms per pair, of period at most $Z^4 z^{2r}$; the constants $C_m$ cause no difficulty. The average discrepancy is $O(w^2 Z^8 z^{4r+2}/Q)=O(e^{-w/2})$. Exclude $|\sum_m U_m F_m/m|>1/w$, and sum the reciprocal costs over $O(w)$ dyads. This proves (5).

### 5. Linear time above the high cutoff

We prove that for any fixed $A>0$, for a suitable fixed $b=b(A)$, the mass of all top primes admitting a path of $h=\lceil bT\rceil$ edges entirely above $e^W$ satisfies

```math
\mu(\text{such primes up to }X)\ll e^{-AT}.         \tag{8}
```

Use bands $w<\log q\le2w$, $w=W,2W,\ldots$ up to $L$, and (5) with $u=3w^{9/10}$ and $u=\eta w$ where $0<\eta<1$ is a small fixed absolute constant. The union of the exceptional primes and all their ancestors within $h$ links has mass $\ll e^{-W^{1/2}}$ by (3). We henceforth require good primes throughout.

A nontiny link from $q$ is **medium** if $\log m<(\log q)^{9/10}$, and **large** otherwise. Give it the usual weight $q/p$ times $(\log q/\log p)^s$; give tiny links the same tilt. Uniformly from any good $q$, the medium cost is $O(W^{-1/10})$ by (5). The total nontiny cost can be made at most $10^{-3}$. First choose $\eta$ so the cost through $\log m\le\eta w$ is at most half this bound. For larger $\log m$, use the one-group estimate of §3 and take the fixed $s$ large: on group $j$ in that tail the tilt is at most $(1+2^j/(2w))^{-s}$, with $2^j\ge\eta w/2$. These choices precede the choice of $b$.

Fix a word in the three types. Split it into the initial run with no large link, and blocks consisting of a large anchor and all the following links up to but not including the next large one. Costs below drop the tilt when convenient.

**After an anchor.** A block with no followers costs at most $10^{-3}$. With $r\ge1$ followers, $n$ of them tiny, we assert a cost at most $10^{-3(r+1)}$, uniformly in the input prime. If $n<r/4$, pair each maximal tiny run with the preceding nontiny link and use (4). At least $r-2n\ge r/2$ unpaired medium links remain. This gives the assertion by multiplication.

For $n\ge r/4$, fix the input prime $q$, denote the anchor multiplier by $m_0$ and the prime it produces by $p_1$. Group

```math
v\le\log p_1<2v,\qquad R\le\log m_0<2R
```

in powers of two, with $v\ge W/2$. Then $R\gg v^{9/10}$: either $\log q\ge v/3$ and we use the anchor definition, or $\log m_0\gg v$. All following primes have logarithms below $3v$, since $r\le h$ and $h v^{-1/10}=o(1)$, by the same first-crossing argument as in (4). Fix the $r$ following multipliers. Sieve all $k=r+1$ prime forms in $m_0$ by (2), starting with $qm_0+1$. The intercept-to-slope ratios strictly increase; the slopes and intercepts are $\le \exp(O(v))$, so $\log(2\Delta)\ll k^2v$. All prime values are above the sieving range. The weight of the other multipliers is at most
$(Cv^{9/10})^{r-n}(Cv^{7/10})^n$. Thus for these two groups the cost is at most

```math
(Ck\log v)^k v^{-n/5}+O(e^{-c v^{9/10}}).            \tag{9}
```

Indeed the discrepancy term in (2) absorbs $\exp(O(h\log v))$. Since $n\ge k/8,\ v\ge W/2,\ \log v\ll T,\ k\ll_b T$, even the $O(T^2)$ choices of groups leave $O(T^{-5k})$, proving the assertion.

**Initial run.** Here sum over the starting prime with weight $1/q$. For length $r\ge1$ sieve in $q$, including $q$ itself among the $k=r+1$ forms. On $v\le\log q<2v$ the cost is at most

```math
v(C k\log v/v)^k(Cv^{9/10})^r+O(e^{-v/4}).
```

The same slope and first-crossing estimates justify this bound. Summed over the $O(T)$ groups this is $O(T^{-5r})$. An empty initial run costs $O(1+T)$ by Mertens.

There are at most $3^h$ type words. The tilt telescopes and its removal costs at most $e^{sT}$. The initial reciprocal and the link ratios telescope to the final reciprocal. Summing gives $O((1+T)e^{sT}(3/1000)^h)$, proving (8) upon choosing $b$ large. In particular this proves the high prime assertion in (1).

### 6. The lower range, with a relative parameter

Apply the band argument of [C] below $e^W$, but the $K$ in its proof is to be a small power of $w/T$, not of $w$. We give the uniformity check, as using its final theorem at the smaller scale would leave an inadequate exceptional probability.

Take $\delta$ as in [C], $w_i=W/(1+\delta)^{i+1}$, $t_i=\log w_i$. Stop after the first band with $w_i\le U=T D^a$, for a large **fixed** absolute $a\ge1$ to be chosen. Within one band omit the indices and set

```math
K=(w/T)^{1/25},\qquad
                \theta=1-10(\log t)/\log K .
```

Uniformly $t^b=o(K)$ for every fixed $b>0$, and $K\le w^{1/25}$. For $1\le J\le\delta w/K^6$, define $\mathcal B$ to be the band primes from which $J$ descending edges stay in the band. For any set of primes $E$ up to $e^w$, let $E^+$ add to it the band primes admitting at most $J$ descending internal edges and then one edge to $E$. We have

```math
\mu(\mathcal B)\le e^{O(t)-J},\qquad
          \mu(E^+)\le e^{O(t)}\mu(E)^\theta+e^{-w/(2K^5)} .            \tag{10}
```

Here is the verification against [C], (2)–(13).

* For $k\le\delta w/K^6$ the quantity $R=\delta w/k$ there is at least $K^6$, so the path sieve in [C], §2 is in range $k+1\ll w/(t\log t)$ with a vanishing implied ratio. Its relative errors $O(\sqrt k+k^2t/w)$ are absorbed exactly as there; the additive error uses $t\ge10\log K$. With $r_0=2\lceil100t\rceil,\ \log z=R/K,\ u_*=\lceil4r_0\log z\rceil$, one still has $t^2\log t+u_*=o(RK^{-3/4})$. Thus [C], (4) holds with this $K$.
* For [C], §3, $\log z\ge K^5,\ \log(2+u_*)=O(t)$ suffice for the low-prime truncation, the large-prime mean, and negligibility of primes dividing the slopes. The cap $e^{A_0R}$ there, with $A_0=1/(100\delta)$ fixed, still allows at most $A_0K$ prime factors greater than $z$, giving the same coefficient and pointwise costs. In §4 the low-prime modulus and term count have log $O(kt\log z)=O(wt/K)=o(w)$, and $kKt\le\delta wt/K^5$. In (11) there, for at least $k/(Kt^2)$ centered links, the saving in the exponent is at least $\delta w/(2A_0K^3t^2)$, dominating both $w/K^4$ and all $O_{A_0}(kKt)$ costs. For fewer such links the pointwise loss is still $\exp(O_{A_0}(k/t))$. Thus both lines of [C], (2) hold, including the additive $e^{-w/K^5}$.
* In [C], §6, bound the sum of the additive terms by $J e^{-w/K^5}\le e^{-w/(2K^5)}$, **not** by its further relaxation to $e^{-w^{3/4}}$. As there, the primes with a child in $E$ cost at most $(1+O(w))\mu(E)$ before powering, by counting multiples plus one. This proves (10).

Here the product of powers is much larger than one would need for a fixed-power-of-$T$ conclusion. Indeed the numbers $s_i=\log(w_i/T)$ are equally spaced, between $a(\log\log T)^2-O(1)$ and $499\log T$. Consequently

```math
\sum_i-\log\theta_i\ll_\delta
            \sum_i\frac{\log\log T}{s_i}
            \le C_0(\log\log T)^2,\qquad
        \prod_i\theta_i\ge D^{-C_0} .                                 \tag{11}
```

Take $C_0\ge1$ absolute, independent of $a$. Set $a=4C_0+20$ and $J=\lceil T D^{C_0+3}\rceil$. These choices give

```math
\delta w/K^6=\delta T(w/T)^{19/25}\gg J,\qquad
            w/(2K^5)=T(w/T)^{4/5}/2\gg J .
```

Starting with each $\mathcal B$ carry it through every higher band up to $e^W$ by (10), and take the union $E_*$. The subadditivity of $x^\theta$ propagates the additive terms separately. There are $O((\log T)^2)$ terms and at most $O((\log T)^2)$ total log cost per term. Each decay exponent retains at least $TD^3$ by (11), hence

```math
\mu(E_*)\ll e^{-TD^2}.                           \tag{12}
```

The first band on a descending path exceeding its budget is covered, including paths skipping bands. Thus any prime at most $e^W$ outside $E_*$ starts paths of at most $O(J\log T)=o(U)$ vertices above $e^U$.

Lift $E_*$ to primes up to $X$ by allowing at most $h+1$ upward edges. By (3) this costs $\exp(O_b(T))$ times (12). In conjunction with (8), the union of these bad primes has mass $O_A(e^{-AT})$, and outside it every descending path has at most

```math
K_*=h+O(J\log T)=o(U)                              \tag{13}
```

vertices above $e^U$. Here the first entrance into the lower range takes at most $h+1$ steps if it occurs at all. Below the cutoff at most $2+U/\log2$ vertices remain since all but possibly the last descending step reduce the prime by a factor at least two. Taking $A>B+2$, multiplying the reciprocal bound by $X$, and increasing $C$ gives both prime estimates of (1).

### 7. Iteration, without paying a logarithm per edge

We spell out the integer transfer at this smaller scale. Suppose all but reciprocal mass $E_0$ of the primes up to $X$ have paths with at most $j$ vertices above $e^V$. Exclude integers divisible by any bad prime. Form the forest starting at the distinct prime factors of an integer at level zero, taking as children of $p$ the distinct prime factors of $p-1$. Make two more exclusions:

1. some $q^a>e^V,\ a\ge2$, divides the integer or divides $p-1$ at a vertex $p$ in the first $j$ levels;
2. some prime $q>e^V$ occurs twice down to level $j$, counting from zero.

The proportion excluded altogether is at most

```math
E_0+\exp(O(j+T)-V/2).                               \tag{14}
```

Indeed, starting at any modulus $d$, the first prime $p\le X$ with $d\mid p-1$ costs at most $(1+L)/d$ in reciprocal weight. All *further* upward steps of total length at most $j+1$ cost a factor $\exp(O(j+T))$, by (3) and a sum over lengths. Also $\sum_{q^a>e^V,\ a\ge2,\ q^a\le X} q^{-a}\ll (1+L)e^{-V/2}$, by comparison with integer sums for each exponent. This handles the first exclusion. For a repeat, follow both arms backwards from $q$ to the distinct immediate children $c,d$ of a fork, costing in reciprocal product at most $\exp(O(j+T))/q^2$, allowing either arm to have length zero. At the fork use modulus $cd$, either directly on the integer or in a first prime step followed by the trunk. The two arms can be overcounted independently since the distinctness of the two children is used before dropping restrictions. Summing $1/q^2$ for $q>e^V$ proves (14).

Without these exclusions being triggered, the large primes are squarefree while present and advance exactly one generation per letter, for either map. No small prime power can create a larger prime. Thus every word of length at least $j$ gives an $e^V$-smooth output. For pure $\lambda$, the maximum rule for exponents in a least common multiple also keeps each prime-power component at most $e^V$ once the large primes are gone: initially this holds at each small prime, inherited powers only shrink and new powers from $p-1$ are covered by the first exclusion. Since $\lambda$ preserves least common multiples, at most $2+V/\log2$ further steps suffice. Indeed after one application a value above one is even, and then shrinks by at least a factor two per step.

Apply (14) first with $V=W,\ j=h$, and then with $V=U,\ j=K_*$. Both satisfy $j+T=o(V)$. The two applications prove the mixed-word and pure-iteration assertions of Theorem 1. $\square$
