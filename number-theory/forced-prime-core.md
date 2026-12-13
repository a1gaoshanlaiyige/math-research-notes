# A forced prime core for primitive divisor-sum collisions
## Parking with deletions and a one-sided last-prime test

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** 把正因子随意分成两个不同的子集，允许两边各有任意多个因子。两边的和能否相等？若能，而这个整数的每个真因子都不能，就叫它原始碰撞。前稿证明这些数的倒数和发散；这里把下界做到与上界同阶，连二重对数的 $3/2$ 次幂也保留。关键不是尽量多造碰撞，而是保证**删去任何较早的素因子都不行**。这样每个造出来的数只有一个原始见证，并且恰是一个完整前缀。

The unweighted sequence is [A119425](https://oeis.org/A119425), concerning property P in [Erdős, pp. 130–131, (34)](https://www.renyi.hu/~p_erdos/1970-21.pdf#page=8) and the first sequence $u_i$ in [Benkoski–Erdős, p. 620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). This is **not** the primitive pseudoperfect-number problem or the single-divisor variant. See [Primitive divisor-sum collisions](primitive-divisor-sum-collisions.md) for the basic divergence argument and [Parking upper bound](parking-upper-bound.md) for the complementary estimates. The lower bounds here are independent of both.

### 1. Results

All logarithms are natural. Fix an integer $h\ge1$ and a positive integer-valued multiplicative function $f$. Assume
$$
    f(m)\ll m^A,\qquad
    \max_v\#\{p\le x:p\ {\rm prime},\ f(p)=v\}\le x^{o(1)}             \tag{1}
$$
for some fixed $A>0$. A collision on $m$ is a nonzero relation
$$
                  \sum_{d\mid m}\epsilon_d f(d)=0,\qquad
                  \epsilon_d\in\{-h,\ldots,h\}.
$$
Equivalently two different vectors with entries in $\{0,\ldots,h\}$ give the same sum. Write $\mathcal M$ for the divisibility-minimal integers with a collision, $\mathcal S$ for the odd squarefree integers, and
$$
 R(n)=\min\{P^+(m):m\mid n,\ m\in\mathcal M\},\qquad \min\varnothing=\infty,
$$
where $P^+$ denotes the largest prime factor. Put
$$
 q=\log2,\qquad \alpha=\frac{1+\log q}{q},\qquad
 \kappa=1-\alpha,\qquad \Phi(X)=\frac{(\log X)^\alpha}{(\log\log X)^{3/2}}.
$$

**Theorem.** Under (1), in natural density on all integers or in relative natural density on $\mathcal S$,
$$
           \mathbb P(y<R\le y^2)\gg
                   \frac{1}{(\log y)^\kappa(\log\log y)^{3/2}}.        \tag{2}
$$
If, in addition,
$$
                 A<\frac{2\log(h+1)}{\log(2h+1)},                     \tag{3}
$$
then for some constant $\theta>0$ and every sufficiently large $X$,
$$
       \sum_{\substack{m\le X,\ m\in\mathcal M\cap\mathcal S\\
                                      P^+(m)>X^\theta}}\frac1m
                                \gg \Phi(X).                           \tag{4}
$$
All constants may depend on $f,h,A$. In particular both assertions apply to $f(m)=m,\varphi(m),\sigma(m)$, with any fixed $h$: on primes the functions are injective, and $\sigma(m)\le m(1+\log m)$. Here $\varphi$ is Euler's totient and $\sigma$ the sum of positive divisors. The threshold (3) is a condition on the proof, not an obstruction asserted beyond it.

The power in (4) also occurs in [Ford's divisor-in-an-interval problem](https://arxiv.org/pdf/math/0401223#page=2). We use no estimate from that problem. The argument starts with equal-prime-mass boxes, then uses the freedom to delete marked entries **inside the parking count**. For (4) the last few primes will be placed in a different way from (2).

### 2. A sparse set to avoid

Choose $\epsilon>0$ so small that $\epsilon\log(2h+1)<1/8$. Call $m\in\mathcal M\cap\mathcal S$ thin if
$$
                       \tau(m)\le\epsilon\log P^+(m),
$$
where $\tau$ counts positive divisors. We need the summable estimate
$$
       \sum_{\substack{m\ {\rm thin}\\P^+(m)>Z}}
               \frac{(1+\omega(m))q^{-\omega(m)}}{m}=o(1)
                                          \quad (Z\to\infty).        \tag{5}
$$
Here $\omega$ counts distinct prime factors. Write $m=p u$ with $p=P^+(m)$. A certificate reads
$$
            B_0+f(p)B_1=0,\qquad
            B_i=\sum_{d\mid u}\epsilon_{i,d}f(d).                     \tag{6}
$$
Both $B_i$ are nonzero, since $u$ has no collision. On $T<p\le 2T$, each $u$ giving a thin exception allows at most
$(2h+1)^{2\tau(u)}\le(2T)^{1/8}$
patterns, and each pattern determines $f(p)$, giving at most $T^{o(1)}$ choices of $p$ by (1). The factor in the numerator of (5) is $T^{o(1)}$ because $2^{\omega(m)}=\tau(m)\ll\log T$. Finally $\sum_{P^+(u)\le2T}1/u\ll\log T$ (including $u=1$), by the Euler product and [Mertens's theorem, Theorem 2, pp. 3–4](https://arxiv.org/pdf/math/0504289#page=3). This gives $T^{-7/8+o(1)}$ per dyadic interval and proves (5).

### 3. A parking family stable under deletion

Take a sufficiently large **fixed** $Z$ and arrange the primes above $Z$ in increasing order as adjacent intervals of lengths $1/p$ on the positive real axis. Split the axis into consecutive bins of length $q$. A piece of a prime interval in bin $j$ has mass its length. Use just bins $1,\ldots,n$, allowing a prime at a cut to contribute pieces to both neighbouring bins. Mertens's theorem shows that every prime represented in bin $j$ satisfies
$$
       c_Z 2^j\le\log p\le C_Z 2^j,\qquad c_Z\longrightarrow\infty.   \tag{7}
$$
Indeed the cumulative length through $p$ equals $\log\log p-\log\log Z+o(1)$ uniformly for $p>Z$ as $Z\to\infty$.

For a nonnegative occupancy vector $(a_1,\ldots,a_n)$ impose
$$
                      \sum_{j\le i} a_j\le i\quad(1\le i\le n).
$$
Within each bin take ordered samples with replacement from its pieces, weighting by the product of the masses divided by $a_j!$. At total size $k\le n$ the weight is
$$
 U(n,k)=\sum_{\substack{\text{allowed}\\\sum a_j=k}}\prod_j\frac{q^{a_j}}{a_j!}
          =q^k\,\frac{(n+1-k)(n+1)^{k-1}}{k!}.                      \tag{8}
$$
For completeness use [Pollak's circular proof](https://math.mit.edu/~rstan/transparencies/pf.pdf#page=9) with $k$ cars on $n+1$ spaces, moving to **smaller** indices cyclically. By rotation the last space stays empty for a fraction $(n+1-k)/(n+1)$ of the preference words. This is equivalent to our prefix inequalities on indices $1,\ldots,n$ with no preference at $n+1$: they are necessary, and if the last space was used, take the first empty space after the initial occupied stretch in $1,\ldots,n$ at the end. Cars preferring this empty space or a larger ordinary index could not have entered that stretch or wrapped around, so a prefix was overfull. Group the words by occupancy to obtain (8).

At $k=n$ normalize to a probability. Stirling's formula and (8) give
$$
 U(n,n)\asymp\frac{(eq)^n}{n^{3/2}},\qquad
 \frac{U(n,n-r)}{U(n,n)}=
    (r+1)q^{-r}\frac{n(n-1)\cdots(n-r+1)}{(n+1)^r}
                           \le (r+1)q^{-r}.                          \tag{9}
$$
Consequently for any $r$ prescribed sets of pieces of masses $w_1,\ldots,w_r$, the expected number of ordered selections of **distinct positions**, one in each set, is at most
$(r+1)q^{-r}\prod w_i$.
Indeed delete the selected positions. The remaining word still satisfies the inequalities, and the insertion multiplicities cancel the corresponding factorials, also when several selected positions are in the same bin. The assertion for $r>n$ is immediate.

For a repeated prime the union bound therefore costs at most $3q^{-2}\sum_{p>Z}p^{-2}$. The probability of containing a thin exception is at most (5), by prescribing one position for each of its primes. Also $\mathbb E a_j\le2$ by taking all pieces of one bin. Thus
$$
      \mathbb E\sum_{\text{positions}}\log p
                   \le 2C_Z\sum_{j\le n}2^j\le4 C_Z 2^n .
$$
Choose $Z$ so the first two losses together are below $1/4$ and $c_Z\epsilon>1$, then choose a constant $C\ge16C_Z$. Retain only products $b$ of distinct primes with no thin exception and $\log b\le C2^n$. At least half the total weight remains. If a divisor of $b$ with largest prime in bin $j$ were a primitive collision, its number of divisors would be at most $2^j\le\epsilon\log p$, a contradiction. Here the bin is the one actually selected for that prime, and the ordering of distinct prime intervals respects the prefix bound.

Thus a family $\mathcal B_n$ of odd squarefree products, each with $n$ prime factors, satisfies
$$
 b\text{ has no collision},\qquad \log b\le C2^n,\qquad
                  \sum_{b\in\mathcal B_n}\frac1b\gg
                              \frac{(eq)^n}{n^{3/2}} .               \tag{10}
$$
Indeed for each product the total retained weight is at most $1/b$, since summing the pieces of each prime gives at most its full mass, and all within-bin orders cancel the factorials. No extra penalty is needed for split prime intervals.

### 4. A density window for the first witness

Take $n$ maximal with $C 2^n\le\log y$. To $b\in\mathcal B_n$ append $L$ distinct primes from $(y,y^2]$, for a fixed sufficiently large integer $L$. Since their harmonic mass tends to $\log 2$ and their largest individual weight tends to zero, the sum of reciprocals of the resulting products $N$ is $\gg_L U(n,n)$. The products are squarefree, with distinct factorizations into the two groups.

All these $N$ have a collision. In fact there are $(h+1)^{2^{n+L}}$ choices of coefficient vector in $\{0,\ldots,h\}$, whereas the logarithm of the number of possible sums is at most
$$
            A\log N+O(n+L+1)\le A(1+2L)\log y+O(n+L+1).
$$
Take $L$ so that $2^L\log(h+1)>2CA(1+2L)$ and use $2^n>(\log y)/(2C)$. Since $b$ has no collision, prescribing the entire part supported on primes $\le y^2$ to equal $N$ ensures $y<R\le y^2$.

The density of the prescription is
$$
           \frac1N\prod_{p\le y^2}(1-1/p)
 \quad\text{or}\quad
           \frac1N\prod_{2<p\le y^2}(1+1/p)^{-1}
$$
respectively. These are the finite-prime laws from the Chinese remainder theorem; for the relative law first exclude squares at finitely many odd primes and then use $\sum_{p>t}p^{-2}\to0$. The event in (2) itself also has a density, by truncating the finitely many relevant exponents and bounding the discarded probability by a sum of prime-power reciprocals. The displayed prescriptions are disjoint, each with density $\asymp1/(N\log y)$. Since $n=(\log\log y)/q+O(1)$, (9) gives exactly the lower order in (2).

### 5. Keeping the whole prefix

Now assume (3). Choose constants $a,b_*$ such that
$$
            \tfrac12\log(2h+1)<a<b_*<2a,\qquad A b_*<\log(h+1).
                                                                    \tag{11}
$$
The first inequality is the price of a **single** coefficient vector, and the last is the pigeonhole budget. Choose an integer $L\ge1$ large enough that
$$
                A\big(b_*+(L+1)C2^{-L}\big)<\log(h+1).
$$
Append to each $b\in\mathcal B_n$ exactly one prime $p_i$ from each interval
$$
             C2^n+a 2^{i-1} < \log p_i\le C2^n+b_*2^{i-1},
                     \qquad n<i\le K=n+L.                            \tag{12}
$$
The common shift puts the new primes beyond all old ones even for large $C$. The intervals are disjoint by (11); each has harmonic mass bounded above and below by positive constants as $n\to\infty$, since $i-n$ takes only finitely many values.

Call the resulting product $N$. Put $D=b_*+(L+1)C2^{-L}$. We have
$$
              \log N\le D2^K,\qquad
       \sum_N\frac1N\gg\frac{(eq)^n}{n^{3/2}}.                      \tag{13}
$$
Again $(h+1)^{2^K}$ choices force a collision, since the logarithm of the number of possible sums is at most $AD2^K+O(K)$ and $AD<\log(h+1)$. It remains to prove the retention claim. Write $p_1<\cdots<p_n$ for the old primes.

**Prefix lemma.** Outside a subfamily of reciprocal mass $o(1)$, each $N$ has exactly one divisor in $\mathcal M$. It is $p_1\cdots p_i$ for some $n<i\le K$.

**Proof.** A primitive witness $m\mid N$ exists and its largest prime must be a new $p_i$. Suppose some one of the preceding primes is missing from $m$. Write $m=p_i u$, so $\tau(u)\le2^{i-2}$. By (6) we have
$$
              0\ne B_0,\qquad f(p_i)\mid B_0.
$$
For fixed $u$ we need only count possibilities for $B_0$; we do **not** enumerate $B_1$. Their number is at most
$$
          (2h+1)^{2^{i-2}}\le
                 \exp\big(\xi a 2^{i-1}\big),\qquad
                   \xi=\frac{\log(2h+1)}{2a}<1 .                   \tag{14}
$$
For each such $B_0$, (1) and (13) give $\log|B_0|=O(2^K)$ uniformly. Hence it allows at most $\exp(o(2^K))$ candidate primes $p_i$: first choose a positive divisor of $|B_0|$, then use the prime-fibre condition in (1) up to $\exp(D2^K)$. Here $\tau(v)\ll_\delta v^\delta$ for every $\delta>0$, directly by bounding $e+1\le p^{e\delta}$ at all primes $p\ge2^{1/\delta}$ and allowing one constant at each smaller prime.

To sum, ignore compatibility and let $u$ and the cofactor $N/m$ each range up to $\exp(D2^K)$; each reciprocal sum is $O(2^K)$. By (12) each candidate prime costs at most $\exp(-a2^{i-1})$. The total reciprocal mass having such a defective witness is bounded by
$$
      O(4^K)\sum_{i=n+1}^K
           \exp\big(-(1-\xi)a2^{i-1}+o(2^K)\big)=o(1),
$$
since $L$ is fixed. The remaining primitive witnesses are complete prefixes. There can be only one, as two prefixes would be comparable by divisibility. $\square$

For a fixed such prefix $m$, all possible cofactors are products of one prime from each remaining interval in (12). Their total reciprocal mass is $O(1)$, even if the prefix ends before most of the new primes. Since $(eq)^n/n^{3/2}\to\infty$, (13) proves the same lower order for the distinct primitive witnesses.

Given $X$ take $K$ maximal with $D2^K\le\log X$ and put $n=K-L$. Then $m\le X$ and
$$
        \log P^+(m)> a2^n>
                     \frac{a}{D2^{L+1}}\log X .
$$
Finally $n=(\log\log X)/q+O(1)$, proving (4). The constants above are not optimized. In particular no uniformity in $h$ or in the distance from the threshold (3) is claimed.
