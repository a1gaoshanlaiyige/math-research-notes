# Binary cores for a one-divisor identity
## Nearly full entropy, separated real scales and simultaneous modular estimates

> **导读**　要把众多约数子集和塞进很短的整数区间，同时又不准有任何两组和相等，一个自然的起点是二进制。这里仅用一个固定的 2 的幂，其余因子全是互异奇素数。这样的整数不仅足够多，还能同时在实区间和复合模数下控制随机子集和的集中程度。这是下一篇四素数计数所需的算术构造。本文为研究稿，未经同行评议。

### 1. A family of random coefficients supported on divisors

A positive integer is dissociated if all the sums over subsets of its positive divisors are distinct. This forces a size condition: there are $2^{\tau(b)}$ distinct integers between zero and $\sigma(b)$, where $\tau$ and $\sigma$ count and sum the positive divisors. Here we need many b close to this entropy limit, and more than dissociativity. Their divisors should supply coefficients that are not too concentrated either in real intervals or in residue classes.

The simplest binary example is a power of two. We use **one fixed power of two**, followed by a growing number of different odd primes. A final, bounded list of primes makes the full entropy close to optimal. The logarithms of their subset products are nearly a grid, of which we randomize the mesh.

Write $\delta=\log2,\ \alpha=(1+\log\delta)/\delta$, and

```math
H(x)=\frac{(\log x)^\alpha}{(\log\log x)^{3/2}}.
```

All logarithms are natural unless a base is shown. Set $\eta=10^{-7}$.

**Core theorem.** There are fixed integers $L,r_0$ such that, for every fixed integer $r\ge r_0$ and all sufficiently large k, there is a family of distinct dissociated integers

```math
b=2^{r-1}\cdot\big(\text{product of }k+L\text{ distinct odd primes}\big) .
```

For $t=r2^{k+L}=\tau(b)$ they satisfy

```math
\delta t\le\log b\le(1+4\eta)\delta t,\qquad
 \sigma(b)\le3b,\qquad
 \sum_b\frac1b\gg (e\delta)^k/k^{3/2}\asymp H(\exp(t)).                \tag{1}
```

For each b we have at least $c\log b$ divisors T with
$b^{.999}\le T\le b$, their logarithms separated by at least $\delta$. For each such T choose a set $\mathcal A_T$ of distinct divisors of b, with sum at most $.01 T$, and put

```math
U_T=\sum_{d\in\mathcal A_T}\varepsilon_d d,\qquad
                  \Pr(\varepsilon_d=0)=\Pr(\varepsilon_d=1)=1/2
```

independently. Write $U_*$ for the same sum using **all** divisors. These laws have the following properties.

* Every atom of $U_T$ or $U_*$ has mass $\le b^{-.999}$.
* For each fixed $C>0$, in any real interval of length $CT e^{-v}$,

```math
\Pr(U_T\ \text{in the interval})\ll_C e^{-.38v}
                                 \qquad(0\le v\le .4\log b).          \tag{2}
```

* Every $\mathcal A_T$ contains the whole set of divisors up to $b^{.1}$. For the sum W using just those divisors,

```math
\max_z\Pr(W\equiv z\bmod m)\ll m^{-.90}
                                 \qquad(2\le m\le b^{.05}).           \tag{3}
```

The same is true after adding independent integer variables. All estimates are uniform in k and the chosen b; constants may depend on r. We do not require a density assertion for individual b outside this family.

The exponent .38 in (2) is chosen to exceed one third. It is not meant to be optimal. In the application, three independent real comparisons suffice to integrate a reciprocal angle; a separate set of small bits pays for the modular condition. We give details of both estimates.

### 2. The first k primes and their near pairs

We use the occupancy estimates of [Parking and one divisor, §2][S]. Write

```math
R=r\delta,\qquad z=2^k,\qquad U=Rz,\qquad M=2^L,
                       \qquad \delta t=MU .
```

In §2 the letter u denotes the product of the first k odd primes. These are chosen in bins

```math
C R\,2^{i-1}<\log p\le C R\,2^i,\qquad 1\le i\le k,
```

where C is a sufficiently large constant chosen before L and r. Choose occupancies $a_i$ with probability proportional to $1/\prod a_i!$ under the constraint
$h_j=j-\sum_{i\le j}a_i\ge0,\ h_k=0$. Given them, sample independently with replacement within each bin in proportion to $1/p$.

By the proof of [S, (2)–(3)], with $\nu_j=1+\min(j,k-j)$, off probability at most $1/100$ we have

```math
h_j\le C_0\nu_j^{2/3},\quad a_j\le C_0\nu_j,\quad
   \sum_j a_j 2^{-j}\le C_0,\quad \log u\le D U,\qquad D=C_0 C.
                                                                    \tag{4}
```

Also $\mathbb E\sum_j 2^{-h_j}\ll1$ under the occupancy law. We can take $C_0$ independent of sufficiently large C and r.

We need the following refinements. Put $K=1000/\eta$. With an additional probability loss at most $1/100$, require u squarefree, $2^{r-1}u$ dissociated and

```math
\begin{aligned}
 \#\{d\ne d':d,d'\mid u,\ |\log(d/d')|\le2R\}&\le .005z,\\
 \#\{d\ne d':d,d'\mid u,\ |\log(d/d')|\le K U\}
                                      &\le \eta z^2/1000 .           \tag{5}
 \end{aligned}
```

Indeed, regarding divisors first as subsets of the k labelled positions, the expected count for log distance at most B, $B\ge1$, excluding equal index sets, is

```math
\ll \frac{B z}{C R}.
```

To see this, number positions in bin order. For last differing position j there are at most $2^{k+j}$ choices of index sets. In bin i, conditional on all other primes, its log must belong to an interval of length $2B$, of probability $O(B/(CR2^i))$ by [Mertens with error, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3). In that bin $\sum_j2^{j-i}\le2^{1-h_i}$. Summing and then taking expectation proves the estimate. Now enlarge C and use Markov's inequality.

For the dissociation check, the probability of containing a prescribed squarefree odd product v is at most
$(1+\omega(v))(2/\delta)^{\omega(v)}/v$, by the [parking deletion estimate, (9)][F] and the lower bound $\delta/2$ on bin masses. Here $\omega$ counts distinct prime factors. Repetitions cost $O(\sum_{p>\exp(CR)}p^{-2})$ by the same estimate. Any minimal failure m on $2^{r-1}u$ must have an odd prime, by binary uniqueness. If its last prime is in bin i then

```math
\tau(m)\le r2^i\le(2/(C\delta))\log P^+(m).
```

Choose $2/(C\delta)<1/10$. By [V, (4)][V] for the first primitive sequence, the sum of $1/m$ over these possible m with $P^+(m)>Y$ is $O(Y^{-1/2})$. The extra factor in the displayed probability bound, apart from $2^r$ for the allowed power of two in m, is at most a fixed power of $\log P^+(m)$, since $2^{\omega(m)}\le\tau(m)$. Partial summation at $Y=\exp(CR)$ thus bounds the loss by $O(2^r e^{-CR/3})$. This proves the assertions. We can also ensure $\sigma(2^{r-1}u)/(2^{r-1}u)<5/2$ by the bin sizes and $a_i\le i$.

### 3. L more primes and the total reciprocal mass

Choose A uniformly in $[(1+\eta)U,(1+2\eta)U]$. Conditional on A, draw L independent primes $\pi_i$ whose logarithms lie in

```math
[2^{i-1}A,\,2^{i-1}A+\eta U/L],\qquad 1\le i\le L ,
```

in proportion to $(\log p)/p$. These choices are independent of the preceding sample. Put $b=2^{r-1}u\pi_1\cdots\pi_L$. We choose L large enough for the conditions below, in particular $D/M<\eta/100$, and r sufficiently large after L.

We use $\sum_{p\le x}(\log p)/p=\log x+O(1)$: expand $\log(\lfloor x\rfloor!)$ in prime powers, bound the terms of exponent at least two by $O(x)$, and the rounding at the first powers by $\sum_{p\le x}\log p\ll x$ (Chebyshev). Thus the sampling mass of any tail prime is $O_L(1/p)$. Moreover, using common uniform quantiles, we can write

```math
\log\pi_i=2^{i-1}A+V_i+O(1)                            \tag{6}
```

with absolute error, where $V_i$ are uniform in $[0,\eta U/L]$ independently of A and each other: the cumulative unnormalized mass to any offset x differs from x by $O(1)$.

The tail primes are distinct and avoid u except with probability $o(1)$. At step i, provided all earlier steps are dissociated, any signed collision after adjoining $\pi_i$ forces it to divide a nonzero signed sum from the earlier divisors. This follows by splitting the collision according to whether that prime occurs. Grouping all powers of two with their odd part, there are at most

```math
(2^{r+1}-1)^{z2^{i-1}}
```

different such sums: each binary block gives an integer between $1-2^r$ and $2^r-1$. Each nonzero sum has $O_{L,C}(1)$ prime factors in the required range by its size. Since $\log\pi_i\ge(1+\eta)R z 2^{i-1}$, choosing $1/r<\eta/2$ makes the failure probability $o(1)$. Here it is important to count distinct **values** of signed binary blocks, not distinct choices of signs.

The size and divisor-sum bounds in (1) follow from (4), (6), the choice of L and the fact that the first bin of each of the last L choices has logarithmic scale at least U. More explicitly,

```math
(M-1)(1+\eta)U\le\log b
          \le (M-1)(1+2\eta)U+\eta U+D U+R .
```

The lower bound exceeds $MU$ by the choice of L. Also, for $0<x\le\log b$, all powers of two times all divisors of u belonging to a tail subset of binary index j are below $e^x$ if
$j(1+2\eta)U+(D+2)U\le x$. Consequently

```math
\delta\#\{d\mid b:\log d\le x\}
                           \ge x/(1+2\eta)-(D+3)U .                \tag{7}
```

Here j runs from 0 to $M-1$, and each complete group contributes $rz$ divisors. The inequality also holds if the right side is negative or all groups are used, by the size bound just given.

Any further tests retaining an absolute positive probability of the labelled samples give the reciprocal lower bound in (1). Indeed, for the first k primes the normalizing sum of occupancy weights is $(k+1)^{k-1}/k!\asymp(e)^k/k^{3/2}$ by [F, (8)]. Permutations within the bins cancel their factorials. The bin masses $H_i=\delta+O((CR2^i)^{-1})$ have $\prod_i(H_i/\delta)^{a_i}\asymp1$ under (4). The resulting probability for a prescribed successful u is $\ll k^{3/2}/((e\delta)^k u)$. The L extra factors contribute $O_L(1/\prod\pi_i)$ even after averaging A. The number of ways to designate the tail primes of a fixed b is bounded in terms of the fixed constants: each has log at least U whereas $\log b\le 2MU$. The fixed multiplier $2^{r-1}$ changes the estimate by a constant only. This proves the reciprocal assertion once the remaining tests are imposed.

### 4. Modular estimates at all small moduli

Write W for the random sum of divisors up to $b^{.1}$. We show that (3) can be imposed with a further cost at most $10^{-4}$ in sampling probability. For each m it suffices to find a set of at least $.90\log m/\delta$ eligible bits with all their subset sums distinct modulo m, and to condition on the other bits. We may absorb bounded m in the constant in (3).

For $\log m\ge K_1 U$, where $K_1=10^4(D+3)$, take the divisors up to $m^{.96}$. By (7) these give enough bits. Their sum is at most $t m^{.96}<m$ for large k, and they are dissociated as integers. This takes care of these m up to $b^{.05}$.

Here are details for the smaller m. Write

```math
j=\lfloor\log_2(\log m/R)\rfloor,\qquad
      n_m=\lceil .90\log m/R\rceil .
```

We may take $j\ge J_0$ for an arbitrarily large fixed $J_0$. We shall use a low product B of odd primes and 40 pairwise disjoint groups of high prime positions; they are all disjoint from the low positions. For each group, the low primes and the group's high primes together must supply at least $n_m$ odd divisor indices. All indices so obtained, even multiplied by $2^{r-1}$, must be under $b^{.1}$. We need

```math
\log B\le .001\log m,\qquad
        \log p>2\log m\quad\text{at each high position}.             \tag{8}
```

**Positions.** For $J_0\le j\le k-J_0$, put
$v=\lceil C_1\nu_j^{2/3}\rceil$ for a sufficiently large multiple $C_1$ of $1+C_0$. Increase $J_0$ so that $250v<\nu_j-1$ and $C_0(\nu_j+250v)^{2/3}<v$. Through bin $j-v$ there are at least $j-2v$ positions. Use the first $j-2v$ of them for B. Their product satisfies (8), since for the product through any bin $i$, by (4),

```math
\log u_{\le i}\ll C_0 CR(\nu_i+1)2^i .
```

Here the subscript indexes bins. The estimate follows from
$\nu_{i-h}\le\nu_i+h$ by geometric summation. The bins from $j+3$ through $j+250v$ contain at least $250v-2-h_{j+250v}$ positions, enough for 40 disjoint groups of $3v$ each. They satisfy (8). Within each group there are at least $j+1$ positions counting the shared low ones, and $n_m\le2^{j+1}$. These products use only the first k primes, so lie within the size restriction by $D/M<\eta/100$.

For $j>k-J_0$, still under $\log m<K_1 U$, take B through bin $k-J_1$, where $J_1$ is sufficiently large depending on $J_0,D,C_0$. The last display guarantees (8), and there are at least $k-2J_1$ low positions. Now take the 40 groups from tail positions i with $2^{i-1}>3K_1$ and $i\le L-6$. Each group needs just $2J_1+\lceil\log_2 K_1\rceil+1$ positions. This is a fixed lower requirement on L. Their total log size, even over all groups together, is $\le (1+2\eta)MU/64+\eta U$. Hence (8) and all size conditions hold in this case too.

**Probabilities.** In each case condition only on occupancies satisfying their constraints in (4), the low primes, and A. Use the original independent law at the high positions. All index choices can be made using the occupancies alone. We may assume $2^{r-1}B$ dissociated and B squarefree, as required by every sample ultimately retained. For a group, take $n_m$ odd divisor indices and their full r binary bits each. A signed collision modulo m gives a nonzero formal combination with coefficients in $[1-2^r,2^r-1]$ on the odd indices. As a multiaffine polynomial in the high primes it is not identically zero: at a high monomial where some low coefficient is nonzero, the resulting coefficient cannot vanish by dissociativity of $2^{r-1}B$. Each such coefficient has absolute value at most $2^r B^2\le m^{.005}$ on taking $J_0$ sufficiently large.

For a high prime X, a divisor $d\mid m$ and any residue a we have

```math
\Pr(X\equiv a\bmod d)\le K_m/d .
```

In the first case we may use $K_m\ll_C R 2^{j+250v}$; in the second we may use $K_m\ll_{L,J_0} \log m$. For the first, sum reciprocals over **all integers** in the progression in its bin, using the lower bound $\delta/2$ for the bin mass and (8). For the second use the same argument with the pointwise weight $O_L(1/p)$, logarithmic interval length $O_L(U)$ and $U\le2^{J_0}\log m$.

It follows that for fixed integers a and c,

```math
\mathbb E\gcd(aX+c,m)
       \le\sum_{d\mid m}d\,\Pr(d\mid aX+c)
       \le K_m \tau(m)\gcd(a,m).
```

Indeed the congruence is empty or a single class modulo $d/(d,a)$. Peel successively the high variables in an inclusion-maximal nonzero monomial, replacing the polynomial by its coefficient in that variable. The final coefficient is constant even in the unpeeled variables. If h is the group size, the probability that the original polynomial vanishes modulo m is therefore at most

```math
m^{-.995}(K_m\tau(m))^h \le m^{-.98}.            \tag{9}
```

For the last inequality in the first case, $h=O(j^{2/3})$, $\log K_m=O_C(j+\log R)$, and $\log\tau(m)=O(\log m/\log\log m)$, uniformly for large $J_0$. The divisor estimate follows by bounding the exponents of the primes up to $\sqrt{\log m}$ by $O(\log m)$, and the sum of the other exponents by $O(\log m/\log\log m)$. In the second case h is fixed and $k\to\infty$. Thus no increase in $J_0$ after choosing L is required.

There are at most $(2^{r+1}-1)^{n_m}\le m^{.91}$ coefficient patterns, for sufficiently large $J_0,r_0$. All nontrivial bit differences give nonzero patterns by binary uniqueness. Hence any one group fails with probability at most $m^{-.07}$. The failures are conditionally independent across groups. Summing $m^{-2.8}$ over all integers $m\ge\exp(R2^{J_0})$ gives the promised loss. This tests formal indices before imposing squarefreeness and dissociativity on the final product; conditioning on those later events would not give the independence used in (9).

### 5. A long chain near the top

We need an adequate supply of real scales in the **same** products as in §4. Take the interval I of integer tail indices in

```math
[(1-900\eta)M,(1-400\eta)M]
```

and let $n=|I|$. For $j\in I$ let $v_j$ be the log of the product of the tail primes in its binary expansion (the units bit uses $\pi_1$). Above each point

```math
v_j+\log d,\qquad j\in I,\quad d\mid u ,
```

place an interval of length R extending to the right. Along this interval the divisors with the same odd part give a string spaced by $\delta$, starting at its left endpoint and stopping one step short of its right endpoint. Denote the number of covering intervals by $N(x)$.

Condition on a core u satisfying (4)–(5) and the other §2 tests, but not on any test involving the tail. We have

```math
\int N(x)\,dx=nzR,\qquad
                     \mathbb E\int N(x)^2\,dx\le2.05\,nzR .          \tag{10}
```

Here is the overlap computation. The terms with equal tail indices contribute at most $1.005\,nzR$ by (5). For different indices $j,j'$ put $h=j'-j,\ \Delta=\log(d/d')$. Use (6) and condition on all continuous offsets $V_i$, independent of A. The overlap is bounded by

```math
(R+C_2 L-|hA-\Delta+v|)_+
```

with $|v|\le\eta U$ independent of A and $C_2$ absolute. Averaging over A costs at most $(R+C_2 L)^2/(\eta U|h|)$, by the area of a triangle. It vanishes unless h has the sign of $\Delta$ and, with $x=|\Delta|/U$,

```math
\frac{x-2\eta}{1+2\eta}\le |h|
                         \le\frac{x+2\eta}{1+\eta}.
```

For sufficiently large k this follows since $R+C_2 L<\eta U$. If $x\ge K$, the sum of $1/|h|$ in this range is at most $1.01\eta$: divide the length of the displayed interval plus one by its left endpoint. For smaller x the sum is at most 3 by the same estimate with the lower endpoint replaced by its maximum with 1. The second case involves at most $\eta z^2/1000$ ordered pairs by (5), since $\Delta=0$ cannot contribute. Thus the total over unequal tail indices is at most

```math
n z^2\,\frac{(R+C_2 L)^2}{\eta U}(1.01\eta+.003\eta)
                                  <1.04\,nzR
```

on taking $r_0$ large. This proves (10).

By Markov's inequality the event $\int N^2\le2.10 nzR$ has conditional probability at least $1-2.05/2.10$, leaving positive probability after all the additional deletions in §§3–4. Cauchy–Schwarz then gives a union of length at least $nU/2.10$. All its points lie between $.999\log b$ and $\log b$ and in an interval of length $\le1.001 nU$, by (4), (6), $D/M<\eta/100$, and the choice of I.

There is a chain of at least $.47 nU/\delta$ of the divisor logs inside this union with spacing at least $\delta$. Indeed on each connected component a minimal subcover uses at most twice its length divided by R, since the first and third intervals, the second and fourth, and so on in a minimal subcover have disjoint interiors. Assign consecutive pieces of the component to the successive intervals of the subcover, using the right endpoints as cuts. In each piece retain its own grid points at distance at least $\delta$ from the ends. This loses at most four points per piece relative to length divided by $\delta$, and $r=R/\delta$ is sufficiently large.

Fix a sufficiently large constant $v_0$. There are $\gg\log b$ chain points $x=\log T$ at which

```math
\#\{\text{chain points in }[x-v+3,x-10]\}
                       \ge .38 v/\delta
             \quad(v_0\le v\le 50\eta\log b).                        \tag{11}
```

Indeed take the rightmost failing x and one offending v, delete all failing points in $[x-v,x]$ and repeat. These disjoint intervals have total length at most $1.11 nU$, allowing for the possible left overhang. Each contains at most $.38v/\delta+30$ chain points by the spacing. For $v_0$ large the deletions cost less than $.45 nU/\delta$. Here and below L can be taken sufficiently large that $n$ differs from $500\eta M$ by a negligible relative amount.

### 6. Combining the scales

For each surviving T take the **union** of all divisors $d\le T/(1000t)$ with all chain divisors $d\le T e^{-10}$. The first set has sum at most $T/1000$; the second has sum $\le 2Te^{-10}$. They avoid T. By (7), for large k their union satisfies

```math
\delta|\mathcal A_T|\ge\log T-4\eta\log b .
```

In particular $\delta|\mathcal A_T|\ge .999\log b$, since the lower endpoint from I is at least
$(1-900\eta)MU$ and $\log b\le(1+4\eta)MU$.
Dissociativity gives the bound on each atom. The whole low set in (3) lies in the first set for large k.

For $v_0\le v\le50\eta\log b$, condition on the bits outside the interval of (11). The remaining weights increase by ratios at least two, so their distinct subset sums differ by at least the smallest weight, $\ge T e^{-v+3}$. At most $O_C(1)$ such sums lie in an interval of length $CTe^{-v}$; (11) gives (2). For larger v in (2), count the integers in the interval and use the stronger atom bound just proved:

```math
O_C(T e^{-v})\cdot e^{4\eta\log b}/T
                        \ll_C e^{-.38v}.
```

Bounded v is harmless. This proves all the assertions, with parameter order $C_0,C,J_0,J_1,L,r_0$, then fixed $r\ge r_0$ and finally $k\to\infty$.

[S]: parking-and-one-divisor.md
[F]: forced-prime-core.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
