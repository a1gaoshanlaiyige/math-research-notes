# Odd squarefree cores for the one-divisor sequence
## An odd seed, a repeated chain of logarithmic scales and four more primes

> **导读**　Benkoski–Erdős 第二原始列中，仅取奇无方整数仍可保住全部倒数和阶；每个大 y，要求截至 y² 的素因子部分本身原始、且恰有四个素因子落在 (y,y²]，密度仍达 D(y) 阶。局部计数给出一组正下对数密度的尺度，并非任意 X。本文为研究稿，未经同行评议。

### 1. Statement

Call an integer represented when **one of its positive divisors** is the sum of distinct other positive divisors. Let $\mathcal V_o$ be the odd squarefree integers that are represented but no proper divisor is represented. This is an odd squarefree subfamily of the second primitive sequence of [Benkoski and Erdős, p. 620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). The target need not be the integer itself.

Use natural logarithms, write $P^+$ for the largest prime factor, and set

```math
\delta=\log2,\quad\alpha=\frac{1+\log\delta}{\delta},\qquad
 H(X)=\frac{(\log X)^\alpha}{(\log\log X)^{3/2}},\quad D(X)=H(X)/\log X .
```

**Theorem.** For every sufficiently large X and y,

```math
\sum_{\substack{m\in\mathcal V_o,\ m\le X\\P^+(m)>X^{.1}}}\frac1m
           \gg H(X),\qquad
 \sum_{\substack{m\in\mathcal V_o\\y<P^+(m)\le y^2}}\frac1m\gg H(y).
                                                                     \tag{1}
```

In fact for some constant $.82<A<.85$, for every sufficiently large integer j and every X satisfying

```math
A+4\cdot2.604\ \le \frac{\log X}{2^j}\le A+4\cdot2.606,
```

we have

```math
\#\{m\in\mathcal V_o:\ .67X<m<.86X,\ \tau(m)=16\cdot2^j\}
                              \gg X D(X).                            \tag{2}
```

Here $\tau$ counts divisors. In each estimate we may require exactly four primes above $m^{.2}$, all between $m^{.23}$ and $m^{.24}$.

The scales in (2) have positive lower logarithmic density; we do not deduce that estimate for **every** X. The earlier [four-prime construction][Q] covers every X by permitting a bounded power of two. Our goal here is to remove this power without any loss of logarithms in the reciprocal sum. We make no priority claim.

The difficulty is numerical. To prevent deletion of a prime, a sufficient lower bound on the logs of our four final primes is $3.75\delta t$, with $t=2^j$ divisors in a smaller integer b. But our five independent subset sums have only $5\delta t$ nats in total, so we should keep $\log b<(5-3.75)\delta t$. And the distribution of these sums on the real line and modulo integers must both be controlled, even though the log of their largest value may now exceed their entropy by almost a quarter of that entropy.

### 2. An odd fixed seed and the core assertions

An integer is **dissociated** if all subset sums of its divisors are different. Starting from

```math
D_5=3\cdot5\cdot29\cdot727\cdot524171,\qquad S_i=\sigma(D_i),
```

adjoin to $D_i$ one prime in $(1.1 S_i,2.201 S_i)$ to obtain $D_{i+1}$, using [Bertrand's postulate](https://math.stanford.edu/~ksound/Math155W10/Bertrand.pdf#page=1) at $\lceil1.1S_i\rceil$. Here $\sigma$ sums divisors. Each prime exceeds the sum of all divisors of the preceding product, so every $D_i$ is odd, squarefree and dissociated. Indeed, when two subset sums agree, their contributions divisible by the new prime agree because the difference of their other parts has smaller absolute value than that prime.

For the initial checks the partial sums of divisors before the fifth prime end in $24,720,524160$; the prime 524171 can be checked by trial division up to 724. Thus $S_5=274749995520$. In particular

```math
.823<2^{-5}\log S_5<.8231,\qquad
    \frac{\log S_i}{2^i}<.8231+\frac{\log 2.202}{32}<.848 ,
```

by $S_{i+1}<2.202 S_i^2$. Also $S_i/D_i<2$ by the product formula: the factor at $D_5$ is less than 1.67 and the later changes have bounded log sum $\le\sum_{i\ge5}1/S_i<10^{-10}$.

Fix a sufficiently large index a, put

```math
D_0'=D_a,\qquad r=2^a,\qquad R=\log(2S_a+1),\qquad
           A=R/r,\quad \gamma=\delta/A,\quad \eta=10^{-7}.
```

Thus $.82<A<.85,\ \gamma>.815$. The use of $2S_a+1$ pays for **all possible signed values** on each copy of the seed, with no assertion that all are attained.

We prove the following core statement. For fixed sufficiently large L and then a, with k tending to infinity and
$t=r2^{k+L}$, there are distinct odd squarefree dissociated b, each the seed times $k+L$ primes, satisfying

```math
At\le\log b\le(1+4\eta)At,\qquad \sigma(b)\le3b,\qquad
                          \sum_b1/b\gg H(\exp(t)).                    \tag{3}
```

Each b has $\gg\log b$ divisors T in $[b^{.9999},b]$ separated by ratios at least two. For each T there is a divisor set $\mathcal A_T$ of sum $\le .01T$, not including T, containing all divisors up to $b^{.96}$. Write $U_T$ for the sum formed by retaining its elements independently with probability one half and $U_*$ for the corresponding sum over all divisors.

* Every atom of either law is at most $b^{-\gamma+.001}$.
* For $2\le m\le b^{.97}$, every residue modulo m has probability $O(m^{-.76})$ for either law, **even conditional on all bits at divisors above** $\max(b^{.02},m^{.98})$.
* For every fixed $C'>0$, every real interval I of length $C'T e^{-v}$ satisfies

```math
\Pr(U_T\in I)\ll_{C'} e^{-.34v}\qquad
                                   (0\le v\le .97\log b).            \tag{4}
```

All constants can depend on the fixed parameters. The real exponent only just exceeds one third; the residue exponent only just exceeds three quarters. We need both margins.

### 3. Dissociation and congruences

We give the adaptations of [Binary cores, §§2–4][B]. Use the same occupancy and tail laws, writing
$z=2^k,\ U=Rz,\ M=2^L$, so $MU=At$. In the proof of [B] replace the initial $2^{r-1}$ by $D_0'$, and the log block length $r\delta$ by R. We spell out the changes of normalization.

Choose a product u of k primes with logarithms in the bins $(CR2^{i-1},CR2^i]$, $1\le i\le k$. Use the weights $1/\prod a_i!$ on occupancies $a_i$ of sum k with prefix sums at most the prefix lengths; conditional on the occupancies use independent reciprocal-prime draws within each bin. Fix $C_0$ as in [B, (4)], C sufficiently large and write $D=C_0C$. As there, with probability at least .98 require (4)–(5) of [B], in particular $\log u\le DU$, and require that $D_0'u$ be squarefree and dissociated. The near-pair estimates concern u only and are unchanged. For a minimal collision on $D_0'u$ with largest prime p in bin i the divisor count is at most $r2^i\le2\log p/(CA)$; the multiplier from the seed in the deletion estimate is at most $D_0'\le e^R$. Thus the thin-obstruction bound in [B, §2] still costs $O(e^{R-CR/3})$. There is no possible minimal collision contained in the seed alone.

Let B be a uniform real mesh parameter in $[(1+\eta)U,(1+2\eta)U]$, independent of u. Independently given B sample L tail primes $\pi_i$ with log ranges $[2^{i-1}B,2^{i-1}B+\eta U/L]$, using weights $(\log p)/p$. Set $b=D_0'u\prod_i\pi_i$. By [B, (6)] there are independent offsets uniform on $[0,\eta U/L]$, independent of B, giving

```math
\log\pi_i=2^{i-1}B+V_i+O(1).
```

For each tail step, conditional on dissociation so far, a collision forces the new prime to divide a nonzero signed value on the preceding product. There are at most
$\exp(Rz2^{i-1})$ possibilities by grouping digits according to the part outside the seed. Each value has $O_{C,L}(1)$ prime divisors in the prescribed range by size. Each prime is sampled with probability $O_L(1/p)$. Their log lower bound $(1+\eta)Rz2^{i-1}$ makes the total failure probability $o(1)$, as is the cost of repetitions. In these statements one applies the independent draws before imposing any further tests.

The size and reciprocal weight calculation of [B, §3] now gives (3) for any further tests retaining a fixed positive probability. The fixed seed changes the implied constant; its divisor sum ratio is below two and the primes in the bins and tail increase that ratio by a factor less than $3/2$ for sufficiently large C. For $0\le x\le\log b$ the whole-group count in [B, (7)] becomes

```math
\delta\#\{d\mid b:\log d\le x\}
           \ge\gamma\left(x/(1+2\eta)-(D+3)U\right),               \tag{5}
```

because each complete tail-index group contributes $rz\delta=\gamma U$. We take $D/M<\eta/100$.

**The residue test.** When $\log m\ge K_1U,\ K_1=10^5(D+3)$, use all divisors up to $m^{.98}$. Their sum is less than m and (5) gives at least $.76\log m/\delta$ bits with distinct sums modulo m. They are all below $b^{.96}$.

In the other range set $j=\lfloor\log_2(\log m/R)\rfloor$, ignoring $j<J_0$ by the implied constant. For each group of positions in [B, §4] use

```math
n_m=\lceil .94\log m/R\rceil
```

indices outside the seed with all r bits on each. This again gives enough bits, since $.94\gamma>.76$. Use **100 disjoint groups** of high positions. To see that the construction fits, in the middle range $J_0\le j\le k-J_0$ replace $250v$ by $1000v$ throughout the position argument there. Namely, $v=\lceil C_1(1+\min(j,k-j))^{2/3}\rceil$ with $C_1$ fixed large and $J_0$ sufficiently large afterwards. Take $j-2v$ low positions through bin $j-v$ and $3v$ high positions per group from bins $j+3$ through $j+1000v$. At the top end $j>k-J_0$, use low primes through bin $k-J_1$ with $J_1$ sufficiently large, and groups of $2J_1+\lceil\log_2 K_1\rceil+1$ tail positions with $2^{i-1}>3K_1,\ i\le L-7$. These fixed requirements are met by choosing L large. As in [B, (8)] the low product has log at most $.001\log m$, and high primes have log exceeding $2\log m$. All bits used are at divisors below $b^{.02}$, since the total tail log through $L-7$ is at most $(1+2\eta)MU/128+\eta U$ and the other factors cost at most $DU+R$.

In testing a signed collision the polynomial in the high primes is nonzero for every nonzero signed pattern on the bits: dissociation of the low product times the seed suffices. Its coefficients are bounded by $S_a$ times the square of the low product, hence by $m^{.005}$. The congruence estimate [B, (9)] therefore remains $m^{-.98}$ for each test. The number of tests is at most $\exp(Rn_m)\le m^{.945}$ for large $J_0$, by grouping seed digits. Thus simultaneous failure of all groups costs at most $m^{-3.5}$: the high positions are conditionally independent given occupancies, low primes and mesh, without conditioning on final dissociation. We may require low dissociation for this estimate since any retained product has it. The sum of the failure probabilities is less than $10^{-4}$ on taking $J_0$ large. The successful group gives the conditional residue bound of §2 by fixing all other bits. As in [B], $J_0$ can be chosen before L and a: in the middle range the cost in the exponent of (9) there is $O(j^{2/3}/(j+\log R))$; in the upper range the number of variables is fixed and k tends to infinity.

### 4. The repeated chain

Here the real estimate cannot be obtained by counting integers in an interval using the atom bound, even at many fairly small scales. We produce a chain valid over almost the whole log range.

**Inside the seed.** Fix $5<i_*<a$, with $i_*$ sufficiently large and a sufficiently large after it. Write

```math
r_*=2^{i_*},\qquad s_*=\log S_{i_*}.
```

The divisors of $D_0'$ are copies $g\{d:d\mid D_{i_*}\}$ indexed by the divisors g of $D_0'/D_{i_*}$. The consecutive starts $\log g$ run from 0 to $R-s_*+O(1)$ with gaps in

```math
[s_*+\log1.1,\ s_*+2].                     \tag{6}
```

Indeed successive products in binary order have ratio $p D_{i_*}/D_i$, where p was adjoined to $D_i$ and all the lower optional primes reset to zero. Use $1.1S_i<p<2.201S_i$ and $1\le S_i/D_i<2$ with the ratio $S_i/D_i$ nondecreasing in i. This proves (6), as well as the estimate at the end by $S_a/D_a<2$. Every copy has $r_*$ bits, total weight $g\exp(s_*)$ and all distinct subset sums at mutual distance at least g.

**One short period.** Choose a fixed $J$ with $N=2^J$ so large that $(D+10)/N<10^{-4}$, and enlarge L so $N/M<10^{-6}$. Use only the first J tail primes for now. For $0\le j<N$ let $v_j$ be the log of the corresponding subset product in binary order. Then
$jB\le v_j\le jB+\eta U$.
Above each

```math
v_j+\log d,\qquad d\mid u,\quad 0\le j<N,
```

place an interval of length R extending to the right, and write $N(x)$ for the number of these intervals covering x. Conditional on the initial product satisfying the tests through the first k primes,

```math
\int N(x)\,dx=NU,\qquad \mathbb E\int N(x)^2\,dx\le2.05 NU.
```

This is exactly [B, (10)]: its proof only uses at most N pairs of tail indices at each fixed difference, the mesh interval, the two near-pair bounds of [B, (5)] and the quantile error $O(L)$, taken small relative to R. It applies to this shorter index interval, including 0. The conditioning does not impose any tail test.

With probability at least $1-2.05/2.10$ the second integral is at most $2.10NU$, so the union has length at least $NU/2.10$. This still leaves positive probability after the further tests of §3. Keep only the portion between $2U$ and $NB-2U$; the loss is at most $(D+8)U$ by the size bounds. Each original interval has the translated sequence of starts (6) in it. We can extract

```math
\ge .47NU/s_*                               \tag{7}
```

starts in the retained portion with gaps at least $s_*+\log1.1$. To verify this, cover each original union component by a minimal subcover as in [B, §5], and assign consecutive pieces to its covering intervals, then intersect the pieces with the retained portion. There are at most $2NU/R$ pieces. In a piece of length w take the assigned interval's starts at least $2s_*$ from its ends. There are at least $w/(s_*+2)-10$ by (6) and the endpoint bound there. This gives (7) by taking $s_*$ large and $R/s_*$ sufficiently large. Each start is the logarithm of a divisor of b, with its entire copy of the smaller seed available.

**Why the period can be used repeatedly.** First extend this pattern of starts periodically in both directions with artificial period

```math
P_0=NB+\eta U.
```

Its density is at least $.469/s_*$. For a fixed sufficiently large $v_0$, there are $\gg P_0/s_*$ starts x per period satisfying

```math
\#\{\text{earlier starts in }[x-v,x)\}\ge .44v/s_*
                       \quad(v_0\le v\le .97\log b).               \tag{8}
```

Indeed in any H consecutive periods take the rightmost failing start and an offending v, remove all failing starts in $[x-v,x]$, and repeat to the left. The disjoint intervals cost at most
$(.44/s_*+1/v_0)(HP_0+.97\log b)$ starts. Divide by H and let H tend to infinity; failure depends only on the phase in the period. We take $v_0$ sufficiently large compared with $s_*$.

In the true log coordinates translate period h by the subset-product log $v_{hN}$ from tail positions $J+1,\ldots,L$, for $0\le h<M/N$. Thus its translation is in
$[hNB,hNB+\eta U]$ rather than exactly $hP_0$. Distances between starts in different periods can only **decrease** relative to the artificial pattern. The unused end strips guarantee that their order is unchanged and (6)'s lower spacing still holds. Use surviving starts in the last period as $x=\log T$. They satisfy $x\ge(M-N)U\ge.9999\log b$, and no negative-index period is required to count back by $.97\log b$ in (8). Thus (8) also holds at those actual starts, of which there are $\gg\log b$ since $N/M$ is fixed. This use of a common low pattern avoids paying a separate probability loss for each macroscopic portion of the log range.

**Small intervals.** For each such T let $\mathcal A_T$ consist of all divisors up to $T/(1000t)$, together with the **whole** smaller-seed copies at starts $y\le x-s_*-10$ of the true chain. Take a union, not a multiset. The first part has sum at most $.001T$; the second at most $2e^{-10}T$ by (6). The first includes all divisors up to $b^{.96}$ for large k. Its bit count times $\delta$ is at least $(\gamma-.001)\log b$ by (5), so dissociation proves the atom estimate for both laws.

Given $v_0\le v\le .97\log b$, (8) gives at least $.43v/s_*$ copies starting in $[x-v,x-s_*-10]$, after at most a constant number are discarded by the spacing. Fix all bits except those in these copies. For two different remaining choices let y be the largest differing start. Its change has magnitude at least $e^y$. All lower contributions together have magnitude at most

```math
e^y\,\frac{e^{s_*}}{1.1e^{s_*}-1}<.92 e^y.
```

Thus possible sums are separated by at least $.08T e^{-v}$. At most $O_{C'}(1)$ fit in I; each has conditional probability at most
$\exp(-.43r_*\delta v/s_*)\le e^{-.34v}$ by the bound $s_*/r_*<.848$. Bounded v is harmless. This proves (4) and completes the core statement. The choices are consistent: the occupancy constants and C, then $J_0,J_1,J$, then L, then $i_*,a$, are fixed before k tends to infinity.

### 5. The prime boxes

Take $j=k+L+a$, so $t=2^j$. For X in (2) write $(\log X)/t=A+4\lambda$, where $2.604\le\lambda\le2.606$. For each b fix one scale $T_1$ and range over all triples $T_2,T_3,T_4$ of scales in §2. Use exactly the boxes of [Q, §2] with

```math
P=\left(\frac{X\prod_{i=1}^4 T_i}{4b}\right)^{1/4},\qquad
 Y_1=3P/T_1,\quad Y_i=P/T_i\ (i=2,3,4),\qquad V=\prod_iY_i .
```

The prime ranges are $[.9Y_1,1.1Y_1]$ and $[Y_i,1.01Y_i]$ for $i>1$. We have

```math
\left|\frac{\log q_i}{t}-\lambda\right|<.0002,\quad
 b^{3.06}<Y_i<b^{3.19},\quad
 b^4<P\le\exp((A+2.607)t),\quad
                      .67X<b\prod_i q_i<.86X .                     \tag{9}
```

Indeed each $\log Y_i$ differs from $\lambda t$ by $O(1)$, a term of size at most $\eta At$, and the difference of one $\log(T_i/b)$ from the average of those four logs, of size at most $.0001\log b$. The boxes are disjoint as ordered boxes since $q_i/q_1$ recovers the scale ratio $T_i/T_1$ within a multiplicative range of ratio less than two.

For five independent variables put

```math
x_0=U_*,\qquad x_1=T_1-U_{T_1},\qquad x_i=T_i+U_{T_i}\quad(i=2,3,4)
```

and let $Z(q)$ be the probability of

```math
x_0-x_1q_1+\sum_{i=2}^4 x_i q_i=0 .            \tag{10}
```

With distinct prime entries this is a representation of $T_1q_1$ on $b\prod q_i$. All coefficients are in $[0,3b]$; those of the primes are within one percent of $T_i$ in absolute value. We will show

```math
\sum_q Z(q)\gg\frac{V}{P(\log b)^4},\qquad
 \sum_q Z(q)^2\ll\frac{V}{P^2(\log b)^4}.                             \tag{11}
```

We follow [Q, §§3–5], giving the needed checks since the entropy loss is substantial here. Write $\beta=\gamma-.001>.814$. For each coordinate the maximal residue probability is

```math
\ll\begin{cases}
      m^{-.76} &2\le m\le3b,\\
      m^{-.65} &2\le m\le b^{1.22},\\
      m^{-.24} &2\le m\le b^3 .
 \end{cases}                                                       \tag{12}
```

These are overlapping valid bounds, using §2 up to $b^{.97}$, and $O((1+b/m)b^{-\beta})$ above that.

**First moment.** Use the averaged transforms $F_i$ of [Q, §3] (prime sums weighted by logs and normalized by $Y_i$, and the characteristic function of the constant entry). The arcs now have
$\theta=a'/q+v/P,\ (a',q)=1,\ q(1+|v|)\le b^{1.22}$;
(9) gives disjointness by fraction spacing. The letter q in this paragraph denotes a denominator.

Outside them approximate $\pm x_i\theta$ by Dirichlet with parameter $\lfloor Y_i b^{-.21}\rfloor$. A denominator $r'<b^{.21}$ would imply $q(1+|v|)\ll b^{1.21}$ by division as in [Q], a contradiction. Thus [W, (5)] gives $|F_i|\ll b^{-.10}$ for each $i>0$. The squared integral in [Q, (9)] is now $O((\log b)^2 b^{1-\beta}/P)$, by the atom bound and uniqueness of the large prime in $x_i q_i$. Two suprema and two such squared-integral bounds by Cauchy–Schwarz save a power since $1-\beta<.186<.20$.

On the arcs the prime sum for fixed $x_i$ is bounded by

```math
O\left((\log b)^5((q/(q,x_i))(1+|v|))^{-1/2}\right).
```

Indeed the second-fraction argument of [Q, (10)] requires $b^{2.44}=o(Y_i)$ and $Y_i^{1/5}\ge b^{.61}$, both true by (9). By (12),
$\mathbb E(q,x_i)^{1/2}\ll q^{.01}$ and
$\sum_{a'\bmod q}|F_0(a'/q+v/P)|\ll q^{.675}$
by orthogonality. Thus the absolute sum of products over reduced numerators is
$O((\log b)^{20}q^{-1.285}(1+|v|)^{-2})$.
Only $q,|v|\le(\log b)^{200}$ remain, where the narrow-arc argument of [Q, §3] applies with this same summable q exponent and no power of $\log b$ in the majorant for the main term. In particular for fixed $q>1$ the bit sum $x_0$ includes at least $2^{k-O_q(1)}$ weights coprime to q. Its transform tends to zero there for each fixed v. At $q=1$ the scaled integral is uniformly positive by the same strict containment of the forced first coordinate. This proves the first estimate of (11).

### 6. Common factors and very small angles

With an independent second row, write $D_{ij}=x_i x'_j-x_jx'_i$, let G be the gcd of **all** minors including the constant column when the variable columns have rank two, and put

```math
\rho=\max_{1\le i<j\le4}|D_{ij}|/(T_iT_j).
```

We need $\mathbb E[(G/\rho)^{1.01};\rho>0]\ll1$. The two estimates below hold for $1\le m\le b^3,\ 0<h\le1$, with the indicated extra restriction for the first:

```math
\Pr(m\mid D_{ij}\text{ for all }i,j,\ 0<\rho\le h)
 \ll
 \begin{cases}
     \tau(m)m^{1-5\cdot .76} h^{3\cdot .34} &m/h\le b^{.965},\\
     b^{1.86}\tau(m)m^{-4}h^3 &\text{always}.
 \end{cases}                                                       \tag{13}
```

For the first bound, the real estimate (4) on $x'_2,x'_3,x'_4$, given the first row and $x'_1$, supplies the h power. To retain this while testing divisibility, treat only divisors $\le\max(b^{.02},m^{.98})$ as low bits, separately for each m. Their total size per column is

```math
\le t\max(b^{.02},m^{.98})
                    \ll t h b^{.985}=o(h\min_i T_i).
```

Indeed $h\ge b^{-.965}$ and $m\le hb^{.965}$. If any choice realizes $\rho\le h$, all choices on these bits give $\rho\le2h$. Thus high-bit configurations allowing the event cost $O(h^{1.02})$. Given such a configuration, set $d=\gcd(m,x_0,\ldots,x_4)$; simultaneous divisibility by d costs $O(d^{-5\cdot .76})$ by §2. The second row must be a scalar multiple of the first divided by d modulo $m/d$, since the latter row is primitive there. This gives at most $m/d$ residues to try, each costing $O((m/d)^{-5\cdot .76})$. Both divisors of m require at most the low bits set aside for m. Summing over d gives the first bound, as in [Q, (12)].

For the second use [Q, (13)]: the five coordinate pairs lie in one of at most $m\tau(m)$ planar lattices of index m. After specifying one of $O(1/h)$ bins for their common approximate variable slope, the four variable points lie in a parallelogram of area $O(hb^2)$ containing two independent lattice vectors, while all five lie in a square of area $O(b^2)$. The triangle argument there gives at most $O(hb^2/m)$ choices per variable point and $O(b^2/m)$ for the constant one. The product of ten atom bounds is $b^{-10\beta}$, giving $10(1-\beta)<1.86$ in (13).

Now sum the bounds times $m^{1.01}h^{-1.01}$ for integral m and dyadic h down to zero. In the first range the exponents $-1.79$ and $.01$ on m and h before $\tau(m)$ suffice. In the remaining range, where $m/h>b^{.965}$, the second estimate costs

```math
\ll b^{1.86-.965\cdot1.95}
      \sum_{m\ge1}\tau(m)m^{-2.99+1.95}
                     \sum_{h\text{ dyadic}\le1}h^{1.99-1.95}\ll1 .
```

This uses the ratio cutoff, not separate cutoffs. Hence the required moment follows by summing over divisors of G.

For clarity the remaining passages to the second estimate of (11) are as follows.

* The chance of a zero variable minor is $O(b^{-\beta})$ for the union over the six pairs, by prescribing one entry. If F is the product of absolute nonzero variable minors, $\mathbb E(F/\varphi(F))^C\ll_C1$ for each fixed C. Use [Q, (14)] with (12), which changes the single-minor divisibility bound for squarefree m to $O(3^{\omega(m)}m^{-.08})$; the Euler product still converges.
* If $\rho>0$, the unsieved grid bound [Q, (16)] is $O(VG/(P^2\rho))$. The inclusion of the constant column in G is legitimate on solvable pairs because this column is in the integral span of the variable columns. On pairs without a zero variable minor the affine-plane sieve there supplies the additional factor $O((F/\varphi(F))^4/(\log b)^4)$. Its grid error for moduli up to $b^{1/4}$ is relatively $O(b^{1/2} b^2/b^{3.06})$ by (9), still negligible. Use Hölder with exponents $1.01,101$ for the sieve factor or the exceptional indicator.
* If $\rho=0$, put $h_0=\gcd(x_1,\ldots,x_4)$. Then $\mathbb E h_0^2\ll1$ by the first bound in (12) since $4\cdot .76>3$. Compatibility forces the entire second row to be a rational multiple of the first in a fixed bounded ratio range with denominator dividing $h_0$. Its conditional probability is $O(h_0 b^{-5\beta})$. The one-row unsieved bound is $O(Vh_0/P)$ as in [Q, §5]. The diagonal is negligible, because

```math
\log(P b^{-5\beta})\le(A+2.607-5\delta+.005 A)t<-.004t .
```

This proves (11). Its two bounds and Cauchy–Schwarz give $\gg V/(\log b)^4$ ordered prime tuples with a representation per box, even after omitting repeats since these cost $O(V/b^{3.06})$.

### 7. Deletion and the two windows

We apply [Q, §6] to exclude every proper divisor, keeping the losses in terms of t instead of $\log_2 b$. Removing one of the four large primes leaves at most three large primes and t core divisors. Removing **any** prime of b leaves all four but at most $t/2$ core divisors. Suppose the resulting integer is represented. Strip out common large primes and those absent from the relation. Upon collecting the terms, with d active large primes and target index set J,

```math
-A' q_J+\sum_{S\ne J}B_S q_S=0,\qquad
             q_S=\prod_{i\in S}q_i,\quad A'>0,\quad B_S\ge0.
```

Indeed a relation entirely on the remaining core is impossible by dissociation. All coefficients are at most $3b$, and $B_S$ is a subset sum; the positive $A'$ is a divisor minus a subset sum. By (9), a product with one more large prime dominates every relevant coefficient times a product of fewer: $2.603-3(2.607-2.603)>.851$. Thus $1\le |J|<d$ and only sets of size at most $|J|$ can occur.

For $|J|=1$ the target prime divides a positive sum from the constant and the other singleton columns. Given all other primes there are at most $2^{3t}$ such sums, each of size $e^{O(t)}$, each allowing $O(1)$ primes of log at least $2.603t$. For $|J|\ge2$ fix two target prime positions. The coefficient choices number at most

```math
t\,2^{\max(7,15/2)t},
```

since the full set of active primes cannot occur. Fixing all other entries and one such choice leaves at most $\exp(o(t))$ pairs of primes by [Q, (18)]: the product of two integral linear factors is a nonzero integer of size $e^{O(t)}$. Nonvanishing follows there from the sign of the target and the removal of all common large primes. All other entries, including inactive or removed ones, can be counted over their full integer ranges.

Consequently the proportion lost relative to V, summed over all choices of deletions and positions, is at most

```math
\exp((3\delta-2.603)t+o(t))+
                    \exp((7.5\delta-2\cdot2.603)t+o(t)).
```

Both decay exponentially. If a represented proper divisor remained, some one-prime deletion would be represented. Hence the surviving products **themselves** lie in $\mathcal V_o$; no cofactor is dropped.

The four large primes are recoverable from the product up to $4!$ orderings: by (9), their logarithms lie between $2.603t$ and $2.607t$, the product log is between $11.23t$ and $11.28t$, and all other primes have log $<.851t$. Each ordering gives at most one box. Thus the number of distinct integers in (2) is

```math
\gg \sum_b(\log b)^3\frac{X}{b(\log b)^4}
                          \gg X D(X)
```

by (3). This proves (2).

For a fixed t, restricting $\lambda$ to any fixed subinterval of positive length of $[2.604,2.606]$ gives reciprocal weight $\gg H(\exp(t))$: use $\gg t$ successive values of X with ratio two there, whose counting intervals in (2) are disjoint. For the first bound in (1) take the largest $t=2^j$ with $(A+4\cdot2.606)t\le\log X$. All those products then have largest prime $>X^{.1}$.

For the second take $s=\log y$ and choose $s\le2.605t<2s$ with $t=2^j$. If $s\le2.604t$, restrict $\lambda$ to $[2.6043,2.6046]$; otherwise use $[2.6054,2.6057]$. By (9) **all four** primes now belong to $(y,y^2]$. This proves (1).

There is also a first-prime consequence. Write $n_{\le z}$ for the prime-power part supported at primes $\le z$ and let $R'$ be the first prime at which this part is represented, or infinity. In either natural density or relative density among odd squarefree integers,

```math
\mathbb P\{n_{\le y^2}\in\mathcal V_o,\ 
               \text{exactly four prime factors in }(y,y^2]\}
                       \asymp D(y).                                \tag{14}
```

Indeed prescribe $n_{\le y^2}$ to equal each product just constructed. The disjoint events have probabilities comparable to the reciprocal weights divided by $\log y$, by [the finite-prime laws][P, §5] and Mertens. Conversely the event in (14) implies $y<R'\le y^2$, since $n_{\le y^2}$ itself is primitive. Use the upper bound in [The last logarithm, (1)][U]. That result also upgrades both bounds in (1) to exact orders, as well as (2) within its indicated range. The lower bounds do not require that upper-bound result.

[B]: binary-cores-for-a-one-divisor-identity.md
[Q]: four-primes-and-pointwise-counting-for-one-divisor.md
[W]: a-narrow-window-for-a-single-divisor.md
[P, §5]: parking-upper-bound.md
[U]: the-last-logarithm-for-one-divisor.md
