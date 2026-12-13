# A polynomial secondary loss for one-divisor representations
## Many separated scales and uniform small balls on a parking core

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** Benkoski 与 Erdős 的第二列只准把**一个**正因子写成若干别的不同正因子之和。配套稿已经给出原始障碍倒数和的主指数。本文把其中任意小的对数幂损失降成固定的二重对数幂。先在“停车”约束内选核，再筛选许多相隔很远的约数。实数尺度上，位值从前往后天然分离；复合模数下，利用几组相互独立的大素数，把同余碰撞压到足够少。两者解决的是不同的重数问题。取按整除极小的障碍时仍可能丢去有界个核素，本文不声称已经确定剩余的二重对数指数。

### 1. The bounds

Call $n$ represented if one of its positive divisors equals the sum of a subset of the **other** positive divisors, with each term used at most once. Let $\mathcal V$ consist of the represented integers all of whose proper divisors are unrepresented. This is the second sequence on [p. 620 of Benkoski and Erdős](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4), not the primitive pseudoperfect sequence. Define
$$
 R'(n)=\min\{P^+(m):m\mid n,\ m\in\mathcal V\},\qquad\min\varnothing=\infty,
$$
where $P^+$ is the largest prime factor. Let $\mathcal S$ comprise the odd squarefree integers. All logarithms are natural unless a base is displayed. Put
$$
 q=\log 2,\qquad \alpha=(1+\log q)/q,\qquad
 H(X)=\frac{(\log X)^\alpha}{(\log\log X)^{3/2}} .
$$

**Theorem.** There exist constants $A>1$, $\theta>0$ and a nonnegative integer $J$ such that for all sufficiently large $y,X$,
$$
 \begin{split}
   \mathbb P\{y<R'\le y^A\}&\gg H(y)/\log y,\\
   \sum_{\substack{m\le X,\ m\in\mathcal V\cap\mathcal S\\
                               P^+(m)>X^\theta}}\frac1m
      &\gg H(X)(\log\log X)^{-J}.
 \end{split}                                                        \tag{1}
$$
The first assertion holds in natural density and in relative natural density on $\mathcal S$. One may avoid any given finite set of primes (require $n$, respectively $m$, coprime to them), allowing the constants to depend on that set.

The lower bound for the **represented products before taking minimal divisors**, with no loss of $(\log\log X)^J$, is important here; we will also require that their small-prime part is unrepresented. The first assertion is not a claim for $A=2$. The second improves the factor $(\log X)^{-\epsilon}$ against the main power in [One divisor against a sum of other divisors][V], abbreviated [V]. We use its projected-lattice sieve, but **not** its family of cores or its selection of scales. We also use the parking count and deletion estimate of [A forced prime core][F], abbreviated [F]. The prime reciprocal estimate throughout is [Mertens's theorem with error, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3):
$$
          \sum_{p\le x}1/p=\log\log x+c+O(1/\log x).
$$

### 2. Two properties of a parking core

Take $k$ large. A word of occupancies $a_1,\ldots,a_k$ is sampled with probability proportional to $\prod_i1/a_i!$ under
$$
   h_j=j-\sum_{i\le j}a_i\ge0,\qquad h_k=0 .
$$
Use prime bins
$$
                C2^{j-1}<\log p\le C2^j,\qquad 1\le j\le k,
$$
with $C$ a sufficiently large **fixed** constant. Conditional on the occupancies choose an ordered sample of $a_j$ primes independently with replacement from bin $j$, each with probability proportional to $1/p$. Write $b$ for the product of all $k$ primes and $b_{\le j}$ for the product through bin $j$. In this section a divisor index means a subset of the $k$ positions even before checking squarefreeness.

Let $t_j=1+\min(j,k-j)$. For any fixed small $\varepsilon_0>0$, outside probability at most $\varepsilon_0$, one has, for a fixed $C_0$,
$$
 \begin{gathered}
       h_j\le C_0 t_j^{2/3},\qquad
       a_j\le C_0 t_j,\qquad
       \sum_j a_j2^{-j}\le C_0,\qquad
       (C/2)2^k<\log b\le C_0 C2^k,\\
       Q(b):=\#\{(d,d'):\ d,d'\text{ divisor indices},\
                   |\log d-\log d'|\le 1\}\le C_0 2^k .
 \end{gathered}                                                      \tag{2}
$$
Here and below a divisor index in a formula for real numbers stands for its product. The constants in (2) can be taken independent of sufficiently large $C$.

We give details for the two nontrivial estimates in (2). Before conditioning, take independent Poisson variables of mean 1. Write $p_s(u)$ for the probability of nonnegative heights through time $s$ ending at $u$ from zero, and $r_s(u)$ for the probability of staying nonnegative and reaching zero from $u$. By [F, (8)] (with the common bin factor divided out),
$$
 p_s(u)=e^{-s}(u+1)(s+1)^{s-u-1}/(s-u)!\quad(0\le u\le s).
$$
Thus $p_s(0)\asymp(s+1)^{-3/2}$ and $p_s(u)\ll (u+1)(s+1)^{-3/2}$, by division by $p_s(0)$. Prepend $a=(u+1)^2$ steps from zero ending at $u$. The formula gives $p_a(u)\gg (u+1)^{-2}$: the ratio to $(u+1)p_a(0)$ is the product of $1-i/(a+1)$ for $1\le i\le u$, bounded below. Hence
$$
       r_s(u)\le p_{a+s}(0)/p_a(u)\ll (u+1)^2(s+1)^{-3/2}.
$$
The conditioned height law $p_j(u) r_{k-j}(u)/p_k(0)$ is therefore
$\ll (u+1)^3 t_j^{-3/2}$. In particular
$$
             \mathbb E\sum_{j=1}^k 2^{-h_j}=O(1).                   \tag{3}
$$
For the height tail, use the same bound for the longer piece and on the shorter piece the single Poisson tail for reaching height difference $u$, at most $\exp(-c\min(u^2/t_j,u))$ by exponential Markov. This bounds the conditioned probability of height $u$ by $O((u+1)^2\exp(-c\min(u^2/t_j,u)))$. Summation over $u>C_0t_j^{2/3}$ and then $j$ gives the first bound in (2). This also bounds $a_j=1+h_{j-1}-h_j$ after adjusting the constant. Alternatively, [F, (9)] gives $\mathbb E a_j\le 2$, proving the two weighted upper bounds by Markov. Bin $k$ is nonempty.

Number the positions in bin order. For the last differing position $r$ of a pair of indices, there are at most $2^{k+r}$ choices. Given the other primes, its log must be in an interval of length two. In bin $j$ the probability is $O(2^{-j})$ by Mertens. Sum over $r$ from the same bin using $\sum_r 2^{r-j}\le2^{1-h_j}$. Now (3) and the $2^k$ equal-index pairs prove the last assertion of (2).

We can also require $b$ to be squarefree and **dissociated**, meaning all subset sums of its divisors are distinct, at an additional probability loss at most $\varepsilon_0$ by increasing $C$. Indeed the bin masses $H_j=q+O(C^{-1}2^{-j})$ are at least $q/2$. By [F, (9)] the probability of containing a prescribed squarefree divisor $m$ is at most
$(1+\omega(m))(2/q)^{\omega(m)}/m$, using $\omega$ for the number of distinct prime factors. The analogous ordered-pair estimate makes any repeat cost $O(\sum_{p>\exp C}p^{-2})$. If there is a minimal two-subset collision on a divisor $m$ of squarefree $b$ ending in bin $j$, then
$$
          \tau(m)\le2^j\le (2/C)\log P^+(m)
$$
by the prefix constraint, with $\tau$ the divisor count. Thus [V, (4)] for its first sequence applies, for $C\ge20$. The extra weight $(1+\omega)(2/q)^\omega$ is only a fixed power of $\log P^+(m)$ on those thin squarefree exceptions. This proves the assertion.

On samples passing (2), $\prod_j(H_j/q)^{a_j}\asymp1$. Consequently **any further conditions leaving a fixed positive probability** among the good samples above give a family of distinct squarefree products with
$$
                            \sum_b1/b\gg (eq)^k/k^{3/2}.               \tag{4}
$$
Indeed the total occupancy weight before normalization is $(k+1)^{k-1}/k!$, and the within-bin permutations cancel the factorials, as in [F, §§2–3]. It suffices that each product kept has one successful labelling.

### 3. A separated scale set

For a product from (2) take the divisors using one specified prime in the last bin. These $2^{k-1}$ products have logs in $[(C/2)2^k,C_0C2^k]$. By Cauchy–Schwarz in unit log intervals and (2), they occupy $\gg 2^k$ intervals. Keep one representative in each occupied interval, and then one residue class of the interval indices modulo ten retaining at least a tenth. We obtain a set $\mathcal T$ of $\gg 2^k$ divisors with logs separated by at least nine.

For a sufficiently small constant $\gamma>0$ there are $\gg 2^k$ choices $T\in\mathcal T$ such that
$$
 \#\{d\in\mathcal T:\ d<T,\quad\log(T/d)\le u/4\}\ge\gamma u
                  \qquad(u_0\le u\le\log b) .                      \tag{5}
$$
Here $u_0$ is any sufficiently large fixed constant. To verify this, take the rightmost failing log and a witnessing $u$, delete all failing points in the closed interval of length $u/4$ ending there, and iterate to the left. The deleted intervals are disjoint, each covering fewer than $1+\gamma u$ points. Their total length is $O(2^k)$ and their number at most $O(2^k/u_0)$. Take first $\gamma$ small, then $u_0$ large. Write $\mathcal T_*$ for the survivors.

For each such $T$ take
$$
 s(T)=T+\sum_{d\in\mathcal T,\ d<T}\varepsilon_d d+
                     \sum_{d\in\mathcal A}\varepsilon'_d d           \tag{6}
$$
with independent fair bits. Here $\mathcal A$ will be a set of divisors containing 1, with $\sum_{d\in\mathcal A}d<\min(\mathcal T)/1000$, hence disjoint from $\mathcal T$. The separation gives $T\le s(T)\le1.01T$. Moreover for any real interval $I$ of length $2Te^{-u}$,
$$
          \mathbb P\{s(T)\in I\}\le C_1 e^{-c_1u}
                      \qquad (0\le u\le\log b).                     \tag{7}
$$
Indeed condition on all but the bits in (5). Two different choices differ, at their largest differing divisor $d$, by at least $0.99d\ge0.99Te^{-u/4}$. For $u\ge u_0$ at most one choice can work. This estimate, unlike [V, (9)], requires no column-by-column incidence constraints.

### 4. Simultaneous estimates for composite moduli

Take $\mathcal A=\mathcal D(b_{\le k-H_0})$, writing $\mathcal D$ for the positive divisors. Here $H_0$ is a sufficiently large constant. Indeed, (2) implies
$$
 \log b_{\le j-u}\ll C_0 C (t_j+u+1)2^{j-u}
                  \qquad(0\le u\le j\le k),                          \tag{8}
$$
by summing $a_i2^i$ and using $t_i\le t_j+j-i$ for $i\le j$. At $j=k$ we can take $\log b_{\le k-H_0}\le (C/32)2^k$. Thus $\sum_{d\in\mathcal A}d\le b_{\le k-H_0}^2$ satisfies the requirement following (6).

**Lemma.** After discarding samples of probability at most $\varepsilon_0$ in addition to the previous exclusions, we have for every $T\in\mathcal T_*$ and integer $2\le m\le b^3$
$$
             \max_z\mathbb P(s(T)\equiv z\bmod m)
                   \le\min(1/2,C_2m^{-c_2})                         \tag{9}
$$
with fixed positive $C_2,c_2$. This last probability is over the bits with the core fixed.

*Proof.* It suffices to find, for each $m$, a subset of $\mathcal A$ of size $\gg\log m$ whose subset sums are distinct modulo $m$. Condition on the bits outside that subset. Also, 1 lies in $\mathcal A$, giving the bound $1/2$ separately.

Let $j=\lfloor\log_2\log m\rfloor$. Bounded $m$ can be absorbed into $C_2$. Fix a large threshold $J_0$, to be chosen below independently of $k$. For $j>k-J_0$ take a still larger fixed $J_1>H_0$ so that by (8)
$$
    \log(b_{\le k-J_1}^2)<2^{k-J_0}.
$$
The entire divisor set of this subproduct works: dissociativity gives distinct integer sums in $[0,m)$, and by (2) the number of terms is $2^{k-J_1-h_{k-J_1}}\gg2^k\gg\log m$.

Now take $J_0\le j\le k-J_0$. Put $t=t_j$ and $w=\lceil Kt^{2/3}\rceil$ with $K$ a sufficiently large fixed multiple of $1+C_0$. Increase $J_0$ so that $40w+H_0<t-1$ and $C_0(t+40w)^{2/3}<w$ throughout. By (2), at least $j-2w$ positions occur through bin $j-w$. Take the first $j-2w$ of them, with product $B$. By (8),
$$
                     B^2<m^{1/10}.                                  \tag{10}
$$
Also bins $j+3$ through $j+40w$ contain at least $40w-h_{j+40w}-2$ positions. From these select ten disjoint groups of $2w-8$ positions each. All choices of **positions** depend only on the occupancy vector. Each group, together with the selected low positions, supplies $2^{j-8}$ divisor indices for $\mathcal A$.

Condition solely on the occupancies and low primes, using the original independent law of the other prime positions. Assume that the low product $B$ is squarefree and dissociated; all ultimately retained products already require this. In a group any collision modulo $m$ gives a nonzero formal signed combination of its $2^{j-8}$ terms divisible by $m$. As a polynomial in the $2w-8$ high primes this combination is multiaffine. At least one coefficient is nonzero by dissociativity on $B$; every coefficient has absolute value at most $B^2$.

For a high position $X$, a divisor $d\mid m$ and any residue $r$ one has
$$
 \mathbb P\{X\equiv r\bmod d\}\le K_m/d,\qquad
                       K_m\ll_C 2^{j+40w}.
$$
Indeed the lower endpoint of its prime bin exceeds $m^2$; sum reciprocals over all integers in the progression in the bin, and divide by the prime mass $\ge q/2$. For fixed integers $a,b'$ this yields
$$
 \mathbb E\sqrt{\gcd(aX+b',m)}
 \le \sum_{d\mid m}\sqrt d\,\mathbb P\{d\mid aX+b'\}
 \le K_m\tau(m)\sqrt{\gcd(a,m)} .                                    \tag{11}
$$
For the last step the congruence is empty or one class modulo $d/\gcd(d,a)$, and $\gcd(d,a)/\sqrt d\le\sqrt{\gcd(a,m)}$.

Peel by (11) the variables in any inclusion-maximal monomial of nonzero coefficient. After peeling the coefficient is constant, even in the remaining variables. Markov's inequality and (10) bound the probability of divisibility by
$$
               m^{-1/2} (K_m\tau(m))^{2w} m^{1/20}\le m^{-2/5}
$$
on enlarging $J_0$. In fact $w=O(j^{2/3})$ and $\log\tau(m)=O(\log m/\log\log m)$: primes up to $\sqrt{\log m}$ cost $O(\sqrt{\log m}\log\log m)$ in this logarithm, and for larger primes use the sum of their exponents times $\log2$.

The number of choices of signs (including zeros) is at most $3^{2^{j-8}}<m^{1/100}$. Thus failure of a group costs at most $m^{-7/20}$. The ten failure events are independent under the stated conditioning; the groups share only the fixed low primes. For this argument one tests signed combinations at the level of indices, without presupposing distinctness of the high primes. The probability of failure for all ten groups is at most $m^{-7/2}$. Sum over **every** integer $m\ge\exp(2^{J_0})$, choosing $J_0$ large enough to absorb the resulting loss. It is legitimate to do this before imposing the other exclusions: the occupancy constraints and the low-prime check are the only hypotheses on the conditioned samples. After imposing squarefreeness every successful group gives $2^{j-8}\gg\log m$ distinct elements of $\mathcal A$ as required. This proves the lemma.

Fix henceforth $\varepsilon_0=1/20$ in making all the choices above, then fix the resulting constants. We have a family as in (4). For each distinct $b$ keep just one successful labelling and scale construction.

### 5. Averaging the exceptional primes of the sieve

Choose $L$ sufficiently large but fixed **after** (7) and (9). For each ordered tuple $(T_1,\ldots,T_L)\in\mathcal T_*^L$ take independent $s_i=s(T_i)$, even at repeated scales. Consider the row $(-b,s_1,\ldots,s_L)$, calling it usable under
$$
 \sum_i s_i\equiv1\pmod2,\qquad
                  \#\{i:p\nmid s_i\}\ge4 \quad\text{for every prime }p.
                                                                         \tag{12}
$$
It then has primitive integral entries. The first condition costs a factor two by the bit at 1. The probability of failure of the second is at most
$\binom L3\sum_{m\ge2}\min(1/2,C_2m^{-c_2})^{L-3}=o_L(1)$, by (9) and $s_i<b^3$. Hence usable rows have probability at least $1/4$.

For two independent rows on the same tuple, put $\rho=\max_i|s_i-s'_i|/T_i$, and for distinct rows let $G$ be the gcd of their two-by-two minors. As in [V, §4],
$$
 \begin{gathered}
    \mathbb E[G^4;\ \text{distinct, first usable}]\ll1,\qquad
    \mathbb E[\rho^{-4};\ \text{distinct}]\ll1,\qquad
    \mathbb P\{s=s'\}\le b^{-20}.                                     \tag{13}
 \end{gathered}
$$
Indeed, $G\le b^3$, and $m\mid G$ forces the second row to be a scalar multiple of the first modulo $m$, by primitivity. Sum $m^5(C_2m^{-c_2})^L$ for $m\ge2$. For the other bounds use (7) to get $\mathbb P(\rho\le e^{-u})\le (C_1e^{-c_1u})^L$ up to $u=\log b$, observing that distinct rows have $\rho\ge1/b$. Enlarge $L$ if needed.

Call a distinct pair exceptional if after deleting some two indices among $1,\ldots,L$ the surviving columns **without column zero** have rank less than two over $\mathbb Q$. Its probability is $O_L(b^{-c})$ for a constant $c>0$: one surviving coordinate fixes the ratio, and conditional on the first row and this coordinate of the second, the other $L-3$ entries are prescribed. Use (9) at $m=b^3$.

Write $Z_{ij}=s_i s'_j-s_j s'_i$ for $1\le i<j\le L$, and let $F$ be the product of $|Z_{ij}|$ over all nonzero such minors, with an empty product equal to 1. A useful improvement to the unsummed estimate in [V] is
$$
                   \mathbb E[(F/\varphi(F))^{2(L+1)}]\ll_L1.          \tag{14}
$$
Here $\varphi$ is Euler's totient. By Hölder it suffices to bound every fixed positive moment for a single minor, with the factor taken as 1 at zero. For squarefree $m\le b^3$,
$$
                 \mathbb P\{m\mid Z_{ij}\}\ll 3^{\omega(m)}m^{-c_2/3}.
$$
Partition the primes of $m$ into those not dividing $s_i$, those dividing $s_i$ but not $s_j$, and those dividing both. At least one part has product $\ge m^{1/3}$. For each possible partition, modulo the product of the first part $s'_j$ is prescribed given $s_i,s_j,s'_i$; for the second part use $s'_i$ instead, given $s_i,s_j,s'_j$; on the third part $s_i$ itself must vanish. Apply (9) to a largest part and sum over the partitions. All variables here have the original product law; there is no conditioning on usability. For any fixed $D>0$ and nonzero $Z=Z_{ij}$,
$$
   (|Z|/\varphi(|Z|))^D
       \le\sum_{\substack{m\mid Z\\m\ \mathrm{squarefree}}}
                       C_D^{\omega(m)}/m .
$$
As $|Z|\le b^3$, the resulting expectation is bounded by the convergent product $\prod_p(1+3 C_D p^{-1-c_2/3})$. This proves (14).

Use the boxes of [V, §5]. Namely put $d=L+1$, $b^{10}\le P\le b^{11}$, $X_i=Pb/T_i$, and $V=P\prod_{i=1}^L X_i$. Seek integers
$$
   LP\le q_0\le1.05LP,\qquad X_i\le q_i\le1.01X_i,\qquad
               bq_0=\sum_{i=1}^L s_i q_i .                           \tag{15}
$$
Require the coordinates to be rough, i.e. to have no prime factor $\le b^{1/S}$ for a sufficiently large constant $S=S(L)$. The projected-lattice sieve [V, §5, (13)–(15)] gives:

* For a usable row, the number of rough solutions is $\asymp_L V/(bP(\log b)^d)$.
* For a distinct pair of usable rows, the number of common solutions without roughness is $\ll_L VG/(b^2P^2\rho)$.
* If the pair is not exceptional and roughness is required, one may multiply this last upper bound by $(F/\varphi(F))^d/(\log b)^d$.

For clarity, in the third assertion we use the product bound in the proof of [V, (14)], **before** estimating the exceptional primes separately for every pair. After any two columns are removed, at least one minor in $F$ survives by nonexceptionality. Thus outside primes dividing $F$ the joint rank stays two after such removal. Exactly as there one sieves away from $F$ and primes $\le2d$, with local products bounded above by a constant times $(\log b)^{-d}\prod_{p\mid F}(1-1/p)^{-d}$. The grid error is unaffected. All hypotheses in that proof involve only the box sizes, (12), $b$ odd and $T_i\le s_i\le1.01T_i$ with $T_i\le b$.

For each lattice point of the box, let $Z$ be the probability of usability and (15), set to zero at nonrough points. The one-row bound gives $\sum Z\gg V/(bP(\log b)^d)$. For $\sum Z^2$, (13) and (14) with Hölder exponents $4,4,2$ sum the third bound. For exceptional pairs replace $(F/\varphi(F))^d$ by the exceptional indicator and use the second bound: the extra saving $b^{-c/2}$ is more than enough. Equal rows cost at most $O_L(b^{-20}V/(bP))$ by the one-row bound. We obtain
$$
             \sum Z^2\ll_L\frac{V}{b^2P^2(\log b)^d},\qquad
             \#\{Z>0\}\gg_L V/(\log b)^d .                          \tag{16}
$$
The latter is Cauchy–Schwarz. Among rough points of the whole box, failure of squarefreeness of $N=b\prod_{i=0}^L q_i$ costs $O_L(V(1+k)b^{-1/S})$, by summing $p^{-2}$ for repeated factors in the large coordinates and $p^{-1}$ for those dividing $b$, over primes $>b^{1/S}$. This can be discarded in (16).

### 6. First occurrences and primitive products

Every remaining point gives an odd squarefree represented product $N$: each $s_i$ is a sum of distinct divisors of $b$ and multiplying by $q_i$ separates all terms from the other columns and from $bq_0$. The boxes are disjoint for the $\gg\log b$ choices of $P$ that are powers of two, and for each $P$ the $\gg 2^{kL}$ ordered tuples from $\mathcal T_*^L$ have disjoint boxes. Since $2^k\asymp\log b$, (16) and $1/N\gg_L1/(bV)$ give total weight $\gg1/b$ at each $b$ **before** identifying products.

For fixed constants $A_0>a_0>0$ we have
$$
  N\le\exp(A_0 2^k),\qquad
     p\mid\prod_{i=0}^L q_i\quad\Longrightarrow\quad\log p>a_0 2^k.  \tag{17}
$$
Indeed use (2), (15) and the roughness condition. There are at most $A_0/a_0$ candidate primes of a given $N$ that could be assigned to the $q_i$, all others being forced into $b$. Thus over **all** cores the multiplicity is bounded by a constant. We have proved
$$
    \sum_{\text{distinct }N}1/N\gg (eq)^k/k^{3/2},                    \tag{18}
$$
by (4). Every represented divisor of such an $N$ uses a prime above the threshold in (17), since $b$ is dissociated.

Take $k$ least with $a_0 2^k\ge\log y$, and $A>2A_0/a_0$. Prescribe that the entire factor of the sampled integer supported at primes $\le y^A$ be exactly one of these $N$. This gives disjoint events, each implying $y<R'\le y^A$. By the Chinese remainder theorem and Mertens their individual densities are $\asymp 1/(N\log y)$. In relative density on $\mathcal S$ the same holds, since one uses $\prod_{2<p\le y^A}(1+1/p)^{-1}/N$ instead. The latter local factors follow by first excluding squares through any finite cutoff, then using $\sum_{p>M}p^{-2}=o(1)$ as $M\to\infty$. The events involving $R'$ themselves have densities: they depend only on valuations at primes through $y^A$, and the error of truncating the finitely many valuations tends to zero. This proves the first bound of (1).

For the primitive sum use [V, (4)]. The products having even one primitive represented divisor $m$ with $\tau(m)\le(\log P^+(m))/10$ have total weight
$$
      \ll 2^k\exp(-a_0 2^k/2),
$$
by (17) and the harmonic sum over cofactors. Remove them. Any remaining minimal witness then satisfies $2^{\omega(m)}=\tau(m)>(a_0/10)2^k$. Since $\omega(N)\le k+A_0/a_0$, the cofactor $N/m$ has at most a fixed number $J$ of prime factors. At a given $m$ the sum of the reciprocal cofactors is therefore at most
$$
      \sum_{i=0}^J\frac1{i!}
             \left(\sum_{p\le\exp(A_0 2^k)}1/p\right)^i\ll (1+k)^J.
$$
Take $k$ maximal with $A_0 2^k\le\log X$. Then (17) gives $P^+(m)>X^{a_0/(2A_0)}$ and $(eq)^k/k^{3/2}\asymp H(X)$. Division in (18) by the cofactor bound proves the second assertion. We can avoid any prescribed finite prime set by increasing $C$ at the start.

In particular it is **only** the last passage to minimal divisors that still has a polynomial secondary cost in this proof. The fact that at most $J$ primes are removed does not bound the reciprocal weight of the possible cofactors by a constant.

[V]: one-divisor-against-a-sum-of-other-divisors.md
[F]: forced-prime-core.md
