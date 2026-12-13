# The last logarithm for one divisor against a sum
## A probabilistic parking barrier from repeated trials at strict ladder times

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** 一个整数的约数子集和全不相同时，数一数可能的和，就能限制它在每个素数前缀中容纳多少个素因子。但若只禁止“一个约数等于其他不同约数之和”，这个抽屉原理不再适用。本文改用反复试验：每逢素数个数比通常的分箱上限多出一层，就删去最早的一批素数，留下一个刚好停满的核。在足够多互不重叠的时段，这个核都有固定正概率被下一批素数触发。关键是连同“在指定长度停止”的概率一起估计，不能先丢掉这项，再把一次成功的概率乘很多遍。由此得到第二列原始障碍的计数和倒数和上界，与四素数构造吻合。这里的目标约数不必是原整数；不涉及以原整数为目标的另一问题。

### 1. The missing factor

Call $n$ **represented** if one of its positive divisors is a sum of distinct other positive divisors. Let $\mathcal V$ consist of represented integers with no represented proper divisor, the second sequence in [Benkoski–Erdős, pp. 619–620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). Write $n_{\le y}$ for the full part on primes at most $y$, and let $R'$ be the least prime $p$ with $n_{\le p}$ represented, or infinity if there is none. Use
$$
 \delta=\log2,\qquad \alpha=(1+\log\delta)/\delta,\qquad
 H(x)=(\log x)^\alpha(\log\log x)^{-3/2},\qquad D(x)=H(x)/\log x.
$$
Logs without a subscript are natural. Write $\tau$ for the divisor count, $\sigma$ for the divisor sum, and $P^+$ for the largest prime factor, setting $P^+(1)=1$.

**Theorem.** We have
$$
 \begin{aligned}
 \#\{m\le x:m\in\mathcal V\}&\ll xD(x),&
       \sum_{\substack{m\le x\\m\in\mathcal V}}\frac1m&\ll H(x),\\
 \sum_{\substack{m\in\mathcal V\\y<P^+(m)\le y^2}}\frac1m&\ll H(y),&
                 \mathbb P(y<R'<\infty)&\ll D(y).
 \end{aligned}                                                       \tag{1}
$$
Here $\mathbb P$ is natural density, or relative density among odd squarefree integers. Combining with [Four primes][PV] and [Two first failures][J], all four orders in (1) are attained. For the first three lower bounds no oddness restriction is intended; the fourth holds also with the relative convention. The shell lower bound follows by integrating the local count with the four large factors in [PV, (1)] over $y^5\le x\le y^7$: the fixed-proportion interval $(cx,x]$ stays inside the desired shell in largest prime, and integration with $dx/x^2$ costs $O(1/m)$ per integer.

We prove the upper bounds without invoking either of those lower theorems. Apart from the box calculation of [J, §4][J], the ingredients from other notes are [P, §§2–5][P], [S, §§2–5][S], [V, §§2, 5][V] and [W, §§2–3, 7][W]. We use [Mertens, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3) throughout. The issue is the power of $\log\log x$: a single test of $\tau(m)$ at the largest prime, as in [PV, §7], would lose one such factor.

Fix a sufficiently large absolute $C$. In bins
$$
             \mathcal I_i=\{p:C2^{i-1}<\log p\le C2^i\},
                     \qquad i\ge1,                                   \tag{2}
$$
let $Z_i$ be independent Poisson variables of mean 1. Given the counts, put $Z_i$ independent prime labels in bin $i$, in order, each with law proportional to $1/p$. The labels in different bins are independent. Repetitions are allowed. Set
$$
          S_0=0,\quad S_j=\sum_{i\le j}(Z_i-1),\qquad
          A_l=\{\text{the product of all labels through }l
                                         \text{ is not represented}\}.
$$
Our main estimate is, for any integer $a\ge0$,
$$
            \Pr(A_l,\ S_l\ge-a)\ll (1+a)^2(1+l)^{-3/2}.                \tag{3}
$$
We use $\Pr$ for the auxiliary randomness. On $A_l$ every subproduct is unrepresented. In contrast with two-subset collisions, we have no deterministic barrier on the $S_j$. Our replacement bounds a large positive maximum even with the factor $(1+l)^{-3/2}$ retained.

### 2. A trial at a strict record

A strict record at time $k$ means $S_k>S_i$ for $0\le i<k$. Put $r=S_k$ and retain just the **last $k$ labels** through bin $k$, throwing away the first $r$. Write $b$ for their product. The number retained through bin $i\le k$ equals $i-h_i$ with
$$
              h_i=\min(i,S_k-S_i),\qquad 0\le i\le k.                 \tag{4}
$$
Thus $h_k=0$, all $h_i\ge0$, and the last bin is used. A divisor index means a subset of retained positions, even before checking the labels.

Here is a sufficient condition for a trial. Fix $C_0$ large and require
$$
                S_k-S_{k-v}\le C_0(v+1)^{2/3}
                              \qquad(0\le v\le k).                     \tag{5}
$$
In particular the original counts satisfy $Z_{k-v}\ll_{C_0}v+1$ for $0\le v<k$, by taking the difference at $v+1,v$ and using nonnegativity at $v$. Write $b_{\le j}$ in §§2–3 for the subproduct through **bin** $j$. Then
$$
 \tfrac12 C2^k<\log b\le C_2 C2^k,\qquad
        \log b_{\le i-v}\le C_2 C(k-i+v+1)2^{i-v}
                                   \quad(0\le v\le i\le k)             \tag{6}
$$
with $C_2$ fixed in terms of $C_0$, by geometric summation. Fix $H_0$ sufficiently large for $\log b_{\le k-H_0}\le C2^k/32$ and put $\mathcal A=\{d:d\mid b_{\le k-H_0}\}$.

Require also the following.

* The labels retained are distinct, and $b$ is dissociated, i.e. all subset sums of its divisors are distinct.
* For a fixed constant $C_3$ the number $Q$ of **ordered distinct** divisor-index pairs with $|\log(d/d')|\le1$ is at most $C_3 2^k$.
* For fixed $\xi>0,m_0$, for each integer $m_0\le m\le b^3$ the set $\mathcal A$ contains at least $\xi\log m$ terms with all their subset sums distinct modulo $m$.

Call such a record good for the specified constants. There exist fixed $K,L$ with $L\ge K$ and $\epsilon_0>0$ such that, for every sufficiently late good record, if
$$
 Z_{k+1}=\cdots=Z_{k+K-1}=0,\qquad Z_{k+K}=L+1,                       \tag{7}
$$
then with conditional probability at least $\epsilon_0$ over the fresh labels the product through $k+K$ is represented. Notice that (7) is a **single** strict ascending ladder block: its endpoint is the first strict improvement on the current record.

To verify this, apply [S, §3] to the divisors using one fixed last-bin prime. By (6), Cauchy–Schwarz and $Q\ll2^k$, their logs meet $\gg2^k$ unit intervals. Keeping one residue class of intervals modulo ten, retain a set $\mathcal T$ with log spacing at least nine. As proved there, for $\gg2^k$ targets $T\in\mathcal T$ the independent fair-bit sum
$$
          s(T)=T+\sum_{d\in\mathcal T,\ d<T}\epsilon_d d
                           +\sum_{d\in\mathcal A}\epsilon'_d d
$$
lies in $[T,1.01T]$ and has probability $O(e^{-\gamma u})$ in any interval of length $2T e^{-u}$, $0\le u\le\log b$. Indeed the left-interval deletion there ensures $\gg u$ smaller separated weights above $T e^{-u/4}$ for all sufficiently large $u$. The $\mathcal A$ block is disjoint and has sum at most $b_{\le k-H_0}^2$. By the modular requirement and the bit at 1, the largest residue probability modulo $2\le m\le b^3$ is at most $\min(1/2,C_4m^{-\gamma})$, decreasing $\gamma>0$ if necessary.

Choose $K$ so large that $2^K>10^4 C_2$, and take powers of two $P$ with
$$
          .65 C2^{k+K}\le\log P\le .75 C2^{k+K}.
$$
Thus $b^{1000}\le P\le b^{A_0}$ for a fixed $A_0$. Choose $L$ large **after** these constants. For each ordered choice of $L$ targets $T_i$, allowing repeats, set $Y_i=Pb/T_i,\ V=P\prod_iY_i$. In the box
$$
       LP\le q_0\le1.05LP,\qquad Y_i\le q_i\le1.01Y_i\quad(1\le i\le L)
$$
there are $\gg V/(\log b)^{L+1}$ ordered tuples of distinct primes satisfying
$$
                  bq_0=\sum_{i=1}^L s(T_i) q_i                         \tag{8}
$$
for some choice of the bits, separately for each column.

For precision, this is the box argument of [J, §4] with left coefficient $b$; it needs no statement about the frequency of good cores from that paper. Take independent rows, keeping those with odd sum of positive entries and at least $L/4$ positive entries nonzero modulo each prime. These have probability $\ge1/4$ by the bit at 1 and the modular bound: use Chebyshev on a fixed initial segment of primes and $2^L\sum_{m>m_1}(C_4m^{-\gamma})^{3L/4}$ beyond. Each retained row has $\gg V/(bP(\log b)^{L+1})$ prime solutions by [W, §§2–3] with base parameter $P$. The second-moment upper bound is $O(V/(b^2P^2(\log b)^{L+1}))$ for the sum over prime tuples of the squared probability of satisfying a retained row. Indeed [S, §5, (13)–(16)] gives this argument with the following range checks: the matching-row probability is at most $(C_4 b^{-3\gamma})^L\le b^{-A_0-5}$, the one-row integer bound is $O(V/(bP))$, and the relative sieve-grid remainder in [V, §5] is $O(b^4/P)$. All constants are fixed. Explicitly the fourth moments of the gcd of the minors and of the reciprocal normalized angle are bounded as in [S, (13)], and every fixed moment of the exceptional-prime factor is bounded by [S, (14)]; Hölder with exponents $4,4,2$ suffices. Cauchy–Schwarz gives the claim after discarding $O(V/P)$ repeated-prime tuples.

The entire box lies in $\mathcal I_{k+K}$ for large $k$, by (6) and the choice of $K$. These ordered boxes are disjoint, first by $q_0$, then by the log spacing, and there are $\gg(\log b)^{L+1}$ of them. Every tuple counted has product $\asymp V$, so summing its reciprocal weight gives a positive constant. Dividing by the $(L+1)$-st power of the bin mass proves the assertion: (8) expands into a representation on the subproduct of the retained core and the fresh primes.

### 3. Modular dispersion despite throwing away the earliest primes

Fix the occupancies through a strict record satisfying (5). The probabilities here use the **original independent labels**, not a law conditioned on earlier failures. We show that for some fixed $\xi>0,m_0$ the chance that the retained product is squarefree and dissociated but fails the modular requirement is $O(e^{-c k})$. This is where the removal in (4) needs special care. In particular one cannot presume any labels at all in the early bins.

We first record a bound for a high label $X$ from a bin of lower endpoint at least $m^{10}$ in prime size. For $d\mid m$ and any residue $a$,
$$
                          \Pr(X\equiv a\bmod d)\ll1/\varphi(d).       \tag{9}
$$
For clarity this follows already from the elementary upper sieve of [V, §5]. In $[Y,2Y]$, $Y\ge m^{10}$, count the progression modulo $d$ by sieving out primes not dividing $d$, ignoring 2. A squarefree product $v\le Y^{1/4}$ of used primes has count $Y/(dv)+O(1)$. The block upper polynomial there, sifting to $Y^{1/(4S)}$ with $S$ fixed sufficiently large, has coefficients of modulus at most 1 and indices at most $Y^{1/4}$. Its independent model has size $O(\prod_{\ell\ \mathrm{used}}(1-1/\ell))\ll d/(\varphi(d)\log Y)$. Hence the count is $O(Y/(\varphi(d)\log Y)+Y^{1/4})$. Bound a partial last dyadic interval by the whole one. The reciprocal sum over the bin is $O(1/\varphi(d))$ by summing $1/\log Y$ over successive doubling points in a log range of ratio two; the bin's total prime mass is bounded below. This proves (9), including nonunit classes.

For integers $a,c'$ we obtain
$$
     \mathbb E\sqrt{\gcd(aX+c',m)}
         \le \sqrt{\gcd(a,m)}\exp(O(\sqrt{\log m})).                 \tag{10}
$$
Indeed a congruence modulo $d\mid m$ costs at most one class modulo $d/(a,d)$, where $(a,d)$ denotes gcd. Using (9) and bounding $t/\varphi(t)$ for $t\mid m$ by $m/\varphi(m)$, the bound reduces to
$$
 \sum_{d\mid m}\frac{(a,d)}{\sqrt d}
       \le\sqrt{(a,m)}\prod_{\ell\mid m,\ \ell\ {\rm prime}}\left(1+\frac2{\sqrt\ell-1}\right).
$$
This follows by summing prime exponents outwards from the exponent in $(a,m)$. Both product losses have logarithm $O(\sqrt{\log m})$, comparing the distinct primes with successive integers. In contrast with a divisor-count loss per peeled variable, this suffices even for groups of size comparable to $\log\log m$.

Put $j=\lfloor\log_2\log m\rfloor$. Take $J_0$ sufficiently large and $m_0=\lceil\exp(2^{J_0})\rceil$. We use the following test. Fix some low positions with squarefree dissociated product $B$ satisfying $B^2\le m^{1/10}$; the empty set is allowed. Use disjoint groups of high positions as in (9), disjoint also from the low positions, all among the retained labels through bin $k-H_0$. Together with the low positions each group is to have $j-8$ positions and hence $2^{j-8}$ divisor indices.

Given just the low labels, the probability that the subset sums of these indices are not distinct modulo $m$ is at most $m^{-7/20}$ per group. Indeed a nonzero signed test on the indices is a multiaffine polynomial in the high labels. At least one coefficient is nonzero by dissociation of $B$, and all have absolute value $\le B^2$. Peel by (10) the variables of an inclusion-maximal nonzero monomial as in [S, (11)]. Its coefficient remains constant after these steps, so the divisibility probability is
$$
         \le m^{-1/2+1/20}\exp(O(j\sqrt{\log m}))\le m^{-2/5}
$$
for large $J_0$. The number of tests is at most $3^{2^{j-8}}\le m^{1/100}$. Failures of the groups are independent under this conditioning. The tests are on formal divisor indices; when the entire retained product is squarefree, successful indices give actual divisors.

* For $J_0\le j\le k/500$, use **no low positions**. Bins between $\lceil k/3\rceil$ and $\lfloor2k/3\rfloor$ contain at least $k/4$ retained positions by (4)–(5) for large $k$. All are high enough. Make at least $k/(5j)$ disjoint groups of $j-8$ positions each. The sum of failure probabilities over all $m$ in this range is $O(e^{-c k})$: for each $j$ it is at most
$$
               \exp\left(2^{j+1}-\frac{7 k}{100j}2^j\right).
$$

* For $k/500<j\le k-J_0$, put $w=\lceil C_5(k-j+1)^{2/3}\rceil$ with $C_5$ a sufficiently large multiple of $1+C_0$. Enlarge $J_0$ so $40w+H_0<k-j$ and $C_0(k-j+w+1)^{2/3}<w$. Take $j-2w$ retained positions through bin $j-w$, possible by (4)–(5); $j>2w$ uniformly for large $k$. They satisfy the low bound by (6), increasing $J_0$ if needed. From bins $j+6$ through $j+40w$ choose ten disjoint groups of $2w-8$ retained positions each. Indeed there are at least $40w-5-h_{j+40w}>39w-5$ positions there and each prime exceeds $m^{10}$. Failure of all ten costs $\le m^{-7/2}$. Summing over these $m$ costs $O(e^{-ck})$.

* For $j>k-J_0$ take the whole retained product through $k-J_1$, where $J_1>J_0+H_0$ is a sufficiently large fixed constant. Its square is less than $m$ by (6); all subset sums are distinct as integers when $b$ is dissociated. By (4)–(5) there are $\gg 2^k\gg\log m$ divisor indices there since $m\le b^3$.

The selection of positions uses only occupancies and $m$. In the middle case if the low product fails its own check then the entire product cannot be squarefree and dissociated. Thus the preceding unconditional estimates prove the modular assertion. No test at an earlier record was included in the conditioning.

### 4. Returns and their local data

Here we collect the probability estimates used to combine trials. Put $a_n=(1+n)^{-3/2}$; its convolution with itself is $O(a_n)$ by splitting the sum at $n/2$. We use the elementary bounds, for $t\ge0$,
$$
 \begin{split}
 \Pr(\max_{i\le n}S_i\le0,\ S_n=-t)&\ll(t+1)a_n,\\
 \Pr(\min_{i\le n}S_i\ge0,\ S_n=t)&\ll(t+1)^2a_n.                   \tag{11}
 \end{split}
$$
The first expression equals $e^{-n}(t+1)(n+1)^{n-t-1}/(n-t)!$ for $t\le n$, by the parking ballot count [F, (8)][F]. Divide by its value at zero to get the bound. For the second, append $(t+1)^2$ steps from height $t$ returning nonnegatively to zero. By reversing the steps, their probability is the first expression at $n=(t+1)^2$, hence $\gg(t+1)^{-2}$ by the same formula and Stirling. The resulting nonnegative bridge probability is $O(a_{n+(t+1)^2})$. Reversing a path ending at its strict maximum bounds the probability of a strict record at $n$ of height $t$ by the second bound of (11). By splitting at the first time of the maximum we also have
$$
       \Pr(\max_{i\le n} S_i\le R,\ S_n=R-t)
                          \ll (1+R)^3(1+t)a_n\qquad(R,t\ge0).        \tag{12}
$$
Indeed sum the product of (11) and the record bound over maxima $0\le u\le R$ with $u\ge R-t$, allowing the time-zero maximum.

Split an infinite path into successive **strict ascending ladder blocks**, each ending the first time its increment sum is positive. These are independent, identically distributed finite words: this follows from independence by conditioning on any finite initial list of words. Finiteness holds almost surely, since (11), summed over $t\le n^{2/3}$, and the Poisson tail beyond that, give probability tending to zero of staying nonpositive through $n$. For length $N$ and height $T$ of a block,
$$
           \mathbb E(e^T;\ N=n)\ll a_n,\qquad \mathbb E e^T<\infty .  \tag{13}
$$
Indeed the first $n-1$ increments stay nonpositive and end at $-t$; use (11) and $\mathbb E[e^{Z_n-1-t};Z_n-1>t]\le e^{-t}\mathbb E e^{Z_n-1}$.

The following suffix estimate avoids any stationarity assumption at ladder times. Concatenate $u$ independent blocks of total length $U$. For any fixed $v\ge1$ and prescribed suffix of $v$ increments with sum $h$, the reversed partial sums of this suffix must be strictly positive. The probability of $U\ge v$ and this suffix is bounded above by
$$
              O((h+1)^2)\times
                  \Pr(\text{this word of }v\text{ ordinary increments}).
                                                                         \tag{14}
$$
Indeed at the start of the suffix the walk is $t$ below its current record, $0\le t<h$. For fixed $t$ and word, the number of strict records made in the suffix is determined. So the number of full blocks before the unfinished block is fixed, and their lengths can be summed out at cost one. The unfinished prefix of the next block, possibly empty, stays nonpositive relative to its start and ends at $-t$. Summing its probability over all lengths costs $O(t+1)$ by (11). Now sum over $t$. This proves (14).

Consequently at the end $k$ of any $u$ such blocks, for every $v\ge1$, the reversed height $D_v=S_k-S_{k-v}$ has
$$
   \Pr(U\ge v,D_v=h)\ll(h+1)^4 a_v,\qquad
   \Pr(U\ge v,D_v=h)\ll(h+1)^2\exp(-c\min(h^2/v,h)).                 \tag{15}
$$
Use (14) with (11) for the first assertion and the single Poisson upper tail for the second. This tail follows by exponential Markov applied to $\mathbb E e^{tS_v}=\exp(v(e^t-1-t))$. Hence with probability at least $3/4$ we have both
$$
  D_v\le C_0(v+1)^{2/3}\ (0\le v\le U),\qquad
                         \sum_{v=0}^{U-1}2^{-D_v}\le C_6               \tag{16}
$$
for fixed sufficiently large $C_0,C_6$, independent of $u$. For the second condition sum the expectations by the first bound in (15) over all $v$; for the first use the summable tail in the second bound.

Choose $C_0,C_6$ accordingly, then the bin constant $C$ large enough for the label estimates. The constant $C_3$ of §2 will be chosen large in terms of $C_6$ in §5; the modular constants of §3 have no dependence on $K,L$. Then $K,L$ and the positive success probability in §2 are fixed.

### 5. Long history at a prescribed stopping time

We prove (3). In this section $M\ge1$ is a candidate overall record height and $n$ a candidate time of its first attainment. Write
$$
              B(n,M)=\{S_n=M,\ S_i<M\ (0\le i<n)\}.
$$
It suffices to show
$$
                    \Pr(B(n,M),A_n)\ll a_n (1+M)^{-8}.              \tag{17}
$$
For bounded $M$ this follows from (11); henceforth take $M$ large. We track the factor $a_n$ even on rare exceptional sets. Put
$$
                   u=\lceil(\log(2+M))^6\rceil .
$$

**Removing long-history exceptions.** Fix a small constant $\theta>0$ for now. We will use records $k$ of heights $\theta M\le r\le M$ on $B(n,M)$. The following exclusions together cost $O_\theta(a_n M^{-10})$; thus they may be made **once**, over all these records.

(i) All such records have $k>\lfloor\theta M/4\rfloor=:i_0$ and no label retained in the first $i_0$ bins. Indeed the opposite requires at least $\theta M$ labels in those bins, of mean $i_0$. Take $i_0\wedge n$ bins if necessary. The probability is exponentially small in $M$ by the Poisson tail. To keep $a_n$, if $n\le2i_0$ absorb the polynomial loss directly. If $n>2i_0$, conditional on an initial path staying below $M$, the remaining path must end at a strict record of height at most $M+i_0$. By (11) this costs $O((M+1)^2 a_n)$.

(ii) Condition (5) holds for every $u<v\le k$ at these records. To see this, prescribe $r,k,v$ and the reversed height $h=S_k-S_{k-v}$, which is positive. Split the path into lengths $k-v,v,n-k$. On the first use (12) with $R=r,t=h$; on the third use the record bound from (11) at height $M-r$ (allowing a zero-length final segment). The middle piece has increment $h$ and need only pay the ordinary Poisson upper tail. For $h>C_0(v+1)^{2/3}$ the sum over such $h$, with the factor $1+h$ in (12), costs
$$
                         O(a_v\exp(-c v^{1/3})),
$$
absorbing fixed polynomial factors into the exponential. Summing the three lengths by convolution and extracting $\exp(-c u^{1/3})$ gives the required bound even after summing over $r$ and allowing fixed powers of $M$.

(iii) At every such record let $Q_{\mathrm{far}}$ count the pairs in $Q$ whose **last differing** bin $i$ has $S_k-S_i\ge u$. Require
$$
                 Q_{\mathrm{far}}\le(C_3/2)2^k.                       \tag{18}
$$
For fixed occupancies the expected contribution to $2^{-k}Q$ from last differing bin $i$ is $O(2^{-h_i})$: if the differing position is the $j$-th retained one, there are at most $2^{k+j}$ possible pairs, and the probability of the prescribed unit log window is $O(2^{-i})$ by Mertens. Sum over the positions in that bin, whose numbering ends at $i-h_i$. For an occupied retained bin $h_i=S_k-S_i$. Thus for a bin in (18) we pay $O(2^{-h})$ with $h=S_k-S_i\ge u$. Split into lengths $i,k-i,n-k$ as in (ii), using now the record bound $O((1+h)^2a_{k-i})$ for the middle. Summing by convolution and over $h\ge u$ costs at most $a_n$ times a fixed polynomial in $M$ times $O(2^{-u/2})$. Markov and the sum over $r$ prove the exclusion. The same last-position expectation bound for any set of recent bins holds even conditional on every earlier label, because the final differing prime is still independent.

(iv) For records satisfying (i) and (5), the retained product is squarefree, dissociated and passes the modular test. Given occupancies the failure probability is $O(e^{-c_\theta M})$. For repeats use at most $i$ retained positions in any bin $i>i_0$ and largest single-label mass $O(e^{-C2^{i-1}})$. For a nonzero signed relation on divisor indices let $i$ be the last bin containing a variable used in a nonzero monomial. Write the relation as a multiaffine polynomial in the labels through $i$. If the coefficient of its last used variable vanishes upon evaluation, this coefficient gives a signed relation earlier in position order. By taking the relation with earliest possible last position we can therefore assume that this coefficient does not vanish. For at most $3^{2^i}$ patterns through bin $i$, the resulting cost is $O(3^{2^i}e^{-C2^{i-1}})$ per bin. Sum above $i_0$ with $C$ large. For the modular condition use §3. To sum these estimates over records condition only on occupancies, then use the record bounds at lengths $k,n-k$ and heights $r,M-r$ and convolution. There is no factor $n$ in the resulting bound.

**Choosing independent blocks of occupancies.** On $B(n,M)$, the path consists of $m\le M$ complete ascending ladder blocks through $n$. For some fixed small $\lambda>0$, the case $m<\lambda M$ costs $O(a_ne^{-cM})$. Indeed bound the probability at a given $m$ by
$$
                     e^{-M} C_7^m m^{5/2} a_n .                       \tag{19}
$$
By (13) we can take the exponential height moment on each block. One block has length at least $n/m$; specify its index in $m$ ways, and sum over all other lengths. The specified length is then fixed and its exponential moment with this length prescribed is $O(m^{3/2}a_n)$. This proves (19).

Fix $\theta=\lambda/4$ in (i)–(iv). For each $\lambda M\le m\le M$, take consecutive disjoint chunks of $u+1$ blocks in the last half of these $m$ blocks, ignoring a possible remainder. In each chunk let $k$ be the end of its first $u$ blocks. Then $r=S_k\ge\theta M$. Require (16) on all $U$ ordinary increments in those $u$ blocks, and require the last block of the chunk to be exactly (7). These two tests depend on that chunk only. A chunk passing both is called available. In the unconditioned sequence of blocks they are independent tests across chunks, with probability at least
$$
                          \tfrac34\, e^{-K}/(L+1)!>0.
$$
In particular we have not imposed the total length $n$ when using (16).

Except at cost $O(a_nM^{-10})$ on $B(n,M)$, there are at least $c_8 M/u$ available chunks for some fixed $c_8>0$. For the exact-time estimate designate a longest block as in (19), discarding its entire chunk from the tests if necessary. For every choice of the other blocks its prescribed length has probability $O(m^{3/2}a_n)$ regardless of its height. Ignore the total height restriction. The remaining full chunks still have the independent unconditioned tests, so by the binomial lower tail the cost is bounded by
$$
               O(m^{5/2}a_n\exp(-c M/u)).
$$
Summing over $m$ proves the assertion. Availability uses no labels and no absolute bin location.

**Exposing the labels.** Fix the occupancies satisfying $B(n,M)$, (i), (ii) and the stated availability count. Do **not** condition on (iii) or (iv). Expose labels from left to right. At each available chunk, call the bins of its first $u$ complete blocks recent. All earlier bins $i\le k-U$ have $S_k-S_i\ge u$, since the starting point was a record and each block raises its height by at least one. The expected contribution to $2^{-k}Q$ of pairs last differing in recent bins, conditional on the entire past before this chunk, is at most a constant times
$$
                   \sum_{v=0}^{U-1} 2^{-D_v}\le C_6
$$
by the last-position calculation in (iii). Choosing $C_3$ sufficiently large, this contribution is at most $C_3/2$ with conditional probability at least $1/2$. Condition (5) holds by (16) and (ii), since $U\ge u$.

Count a **modified success** if the recent contribution meets this bound and either the record is not good, or the fresh labels in (7) give a representation as in §2. The conditional probability is at least $\epsilon_0/2$ whatever the earlier labels: test goodness only after exposing the recent ones. Therefore the chance of no modified success is at most $\exp(-c M/u)$. Outside the exceptions to (iii) and (iv), a modified success is a genuine one: the recent bound and (18) imply the full bound on $Q$. This precludes $A_n$ by divisibility. Multiply the probability of no modified success by $\Pr(B(n,M))\ll (1+M)^2 a_n$ and add all the preceding exceptions. This proves (17).

For (3) split at the first time $n$ of the maximum $M$ through $l$, allowing $M=n=0$. The prefix must satisfy $A_n$; the suffix stays nonpositive relative to its start, ending at $d-M$ with $-a\le d\le M$. By independence, (11), (17) and convolution, the probability is
$$
        \ll a_l \sum_{M\ge0}\frac{(1+a+M)^2}{(1+M)^8}
         \ll (1+a)^2 a_l .
$$

A weighted variant used below holds for any $w_i\ge0$ with $\sum_{i\le l} w_i\le K_0$:
$$
     \mathbb E\left[e^{\sum_{i\le l}w_i Z_i};\, A_l,\ S_l\ge-a\right]
                                  \ll_{K_0}(1+a)^2a_l.                \tag{20}
$$
Expand each weight as $\sum_{r\ge0}\binom{Z_i}r(e^{w_i}-1)^r$. After deleting the $r_i$ selected labels in each bin the remaining law is the original product law with multiplier $\prod_i1/r_i!$, by the Poisson formula and independence of the labels. The residual product remains unrepresented and its endpoint is at least $-a-\sum r_i$. Apply (3) and sum: the total of the new exponential parameters $\sum_i(e^{w_i}-1)$ is bounded in terms of $K_0$, absorbing the quadratic loss.

### 6. Back to integers

Write $s=\log y$, $\nu=1/(16s)$. The substitute for [P, (5)] is
$$
       \sum_{\substack{v=v_{\le y^2},\ \tau(v)\ge c_0s\\
                           v_{\le y}\ \mathrm{unrepresented}}}
                  v^{-1+\nu}\ll_{c_0} H(y)                             \tag{21}
$$
for every fixed $c_0>0$.

Take $l=\lfloor\log_2(s/C)\rfloor$, using only complete bins. Factor $v=D_0tu$, where $D_0$ contains all prime powers with exact exponent at least two and $u$ contains all the singleton primes in the first $l$ bins. The prime factors of $t$ are at most $e^C$ or in $(\sqrt y,y^2]$ and have bounded total available reciprocal mass. For fixed $D_0,t$, if $u$ uses $n_i$ labels per bin then $k=\sum n_i$ satisfies
$$
          k\ge l-a,\qquad
 a=\left\lceil 2+|\log_2 c_0|+\log_2(\tau(D_0)\tau(t))\right\rceil
$$
since $2^k\tau(D_0)\tau(t)\ge c_0s$. Also $u$ must be unrepresented.

To sum $u^{-1+\nu}$, order its labels within each bin and divide by $\prod n_i!$. Dropping restrictions on repetitions and coprimality can only increase the sum, keeping the condition $A_l$. The shift costs at most $\exp(\nu C\sum_i2^i n_i)$. The ordinary bin masses are $\le\delta\exp(C_9 2^{-i})$ by Mertens. Hence for the given counts the sum is at most
$$
       \delta^{l-a}\exp\Big(\sum_i w_i n_i\Big)
       \Pr(A_l\mid Z_i=n_i,\ 1\le i\le l)\prod_i1/n_i!,
           \qquad w_i=C_9 2^{-i}+\nu C2^i .
$$
Here $\delta<1$ and $\sum w_i=O(1)$. Summing with (20) bounds the result by
$$
       O\left((e\delta)^l\delta^{-a}(1+a)^2a_l\right)
                      \ll H(y)(\tau(D_0)\tau(t))^{C_{10}} .
$$
As in [P, §3], the outer sum with weights $(D_0t)^{-1+\nu}$ costs a bounded factor. For $D_0$ use the convergent product with local excess $\sum_{j\ge2}(j+1)^{C_{10}}p^{-3j/4}$; for $t$ use $p^\nu\le e^{1/8}$ and the bounded reciprocal mass above. This proves (21).

For completeness we detail the transfers to (1). In the shell $y<p=P^+(m)\le y^2$, $m\in\mathcal V$, exceptions $p^2\mid m$ or $\tau(m)\le(\log p)/10$ have total reciprocal weight $O(y^{-1/2})$ by [V, (4)] and its proof. The other integers are $m=pv$ with $v$ unrepresented and $\tau(v)>s/20$. Apply (21) and the bounded sum of $1/p$ over this shell. This proves the shell estimate. Summing downwards with $s_j=2^{-j}\log x$ gives the harmonic estimate: for $s_j\ge\sqrt{\log x}$ sum a geometric series with ratio $2^{-\alpha}$ up to a fixed factor, and the smaller shells down to a fixed cutoff contribute $O((\log x)^{\alpha/2})$. The finitely many remaining primes have bounded Euler product.

For the count restrict to $\sqrt x<m\le x$. As in [P, §4], take shells $s=2^{-j}\log x$ for $j\ge1$ down to $\tfrac12\sqrt{\log x}$. The exceptions cost $O(xy^{-1/2})$ per shell. In the other case $v>\sqrt x/y^2$ and there are $O(x/(vs))$ choices of $p$ for given $v$ by Chebyshev. By (21) this costs at most
$$
           O\left(x D(y)\exp(-(\log x)/(32s))\right)
$$
after absorbing an absolute factor. Sum using $\log s\asymp\log\log x$ and the convergence of $\sum_{j\ge1}2^{(1-\alpha)j}e^{-2^j/32}$. The remaining $m$ have all prime factors at most $z=\exp(\sqrt{\log x})$. Taking $\nu'=1/(4\log z)$ bounds their count by
$$
        x\,x^{-\nu'/2}\prod_{p\le z}(1-p^{-1+\nu'})^{-1}
              \ll x\, e^{-\sqrt{\log x}/8}(\log z)^{O(1)} .
$$

Finally the density of $y<R'\le y^2$ exists by [P, §5]. With upper density $O(y^{-1/2})$ some exceptional witness in this shell divides the integer, by the reciprocal estimate. In all other cases $v=n_{\le y^2}$ satisfies $\tau(v)>s/10$ and $v_{\le y}$ is unrepresented. The finite-prime laws give each exact $v$ mass $O(1/(vs))$ under either convention, by Mertens. Apply (21) to obtain $O(D(y))$. As in [W, §7], there is no escape of mass from the fixed cutoffs: with $t=\log_2(1/\delta)$ the fraction of integers up to any $x$ with $\tau(n_{\le y^2})>s/10$ is bounded by
$$
 (10/s)^t\prod_{p\le y^2}\left(1+\sum_{a\ge1}
               ((a+1)^t-a^t)p^{-a}\right)\ll s^{\alpha-1}.
$$
This follows by expanding nonnegative differences at prime powers, and uses $2^t-t=\alpha$. This coarser bound and the exception bound are summable over the shells starting at $y,y^2,y^4,\ldots$, uniformly in $x$. Restriction to odd squarefree integers costs a bounded factor since they have positive density. Thus the density of $R'<\infty$ exists and is the limit of the fixed-cutoff densities. Summing the sharper $O(D(y))$ bounds now gives (1).

[P]: parking-upper-bound.md
[S]: parking-and-one-divisor.md
[J]: joint-first-windows.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
[F]: forced-prime-core.md
[W]: a-narrow-window-for-a-single-divisor.md
[PV]: four-primes-and-pointwise-counting-for-one-divisor.md
