# The weighted span of a Pratt tree
## One root-sized cost in every fixed moment

*Research draft. The main argument uses just the prime number theorem, Mertens estimates and finite sieves proved below. No hypothesis on primes in progressions, and no height or normal-order theorem, enters it. The appendix is an independent comparison with Ford, Konyagin and Luca. No external verification or priority claim.*

> **导读**　从素数 p 走到 p−1 的任一素因子。设 α 是任意固定正数。若每个节点的代价是位长的 α 次幂，平行处理不同子树时，最贵一条路径要花多少？这里按所有路径取最大值，不把最大素因子当成最优策略。对典型输入，在任意固定矩的意义下，总跨度与根节点一次代价同阶。更具体地，直到字长降到初始字长的任意固定正次幂，缩短 j 个二进数量级以前的总步数同时至多是 j 的常数倍加一个有尾界的误差。证明先给每条前缀的终点加权，再把所有前缀一起求和。跨度衡量的是给定代价表下的并行关键路径，不是实际的因数分解时间。总工作量是另一项指标，不能由跨度替代。

### 1. Statement and interpretation

Logs are natural. From a prime p one can go to any **distinct** prime divisor of $`p-1`$. Stop at 2. Write

```math
 S_\alpha(p)=\max_{\text{paths from }p}\sum_{q\text{ on path}}(\log q)^\alpha,
 \qquad F_\alpha(p)=S_\alpha(p)/(\log p)^\alpha
 \qquad(\alpha>0).                                                     \tag{1}
```

For a general integer N start at any prime dividing N, maximizing over the starting prime too, with value zero for 1. This convention does not charge a formal root. It agrees with (1) on primes. For example, at 151631 the path through the largest child has labels 151631, 257, 2, while another path goes through 59, 29, 7, 3, 2 after the root. Thus even for some strictly positive powers (by continuity at zero) always following the largest child fails.

Take N uniform among the primes or among the integers, either up to X or in $`(X,2X]`$. Write

```math
 L=\log(2X),\qquad T=\log L,\qquad W=S_\alpha(N)/L^\alpha .
```

**Theorem 1.** For each fixed $`\alpha>0`$, for any fixed $`a,B>0`$,

```math
 \Pr(W>u)\ll_{\alpha,a,B} e^{-au}+L^{-B}\qquad (u\ge0).                 \tag{2}
```

In particular for every fixed $`k>0`$ we have $`\mathbb E W^k\asymp_{\alpha,k}1`$. On prime samples the same conclusions hold with $`F_\alpha`$ in place of W. For any fixed $`c,A>0`$ the expectations of $`\exp(c\min(W,AT))`$ stay bounded. None of these statements asserts an untruncated exponential moment bound. For the span $`S_\alpha^{[m]}`$ counting only the first m vertices of a path, for $`k\ge1`$ there is $`c_{\alpha,k}>0`$ such that

```math
 \limsup_{X\to\infty}
   \mathbb E\left|\frac{S_\alpha(N)-S_\alpha^{[m]}(N)}{L^\alpha}\right|^k
   \ll_{\alpha,k} e^{-c_{\alpha,k}m}.                                  \tag{3}
```

**Theorem 2.** Fix $`0<\varepsilon<1`$ and $`a,B>0`$. Let $`D_j`$ be the largest number of vertices on one path with $`\log q>2^{-j-1}L`$. There is a constant K such that for $`u\ge0`$,

```math
 \Pr\{\exists\,0\le j\le(1-\varepsilon)T/\log 2:
              D_j>K(j+1)+u\}\ll_{\varepsilon,a,B}e^{-au}+L^{-B}.          \tag{4}
```

Here j runs over integers. This is a simultaneous bound on entire prefixes, not just visits in one shell.

If node costs are prescribed as a fixed positive power of bit length, all child computations can proceed in parallel and the dependencies are the edges above, this is the scale of the critical path. Bit lengths and natural logs differ by bounded factors on primes. Identifying equal labels in a directed acyclic graph does not change the maximum: the successors of an occurrence depend only on its label. No estimate for finding the factorizations, constructing the certificates or scheduling on a bounded number of processors follows without additional assumptions. Nor does the normalized prime cost tend to one; see §6.

### 2. First large multipliers

Here $`x=2^n,\ l=\log x`$, and $`\mathbb E_x`$ denotes the average on primes $`x<p\le2x`$. For a path write $`p_0=p,\ p_j=m_j p_{j+1}+1`$. Fix positive integers h and D. A multiplier is small if $`m_j\le l^D`$, with the **original** l used throughout this short path. Let $`\mathcal B_i(p)`$ be the list, with multiplicity over paths, of primes q reached after i small multipliers and then one non-small multiplier, $`0\le i<h`$. Write $`\theta=\log q/\log p`$.

**Lemma 3.** Fix $`h\ge1,\ d\ge0`$, and take D sufficiently large in terms of $`h,d`$. For all fixed $`s\ge1`$, uniformly for $`0\le z(q)\le l^d`$ on $`q\le x`$, with $`M_z=\max_{0\le j<n}\mathbb E_{2^j}z`$,

```math
 \mathbb E_x\sum_{q\in\mathcal B_i(p)}\theta^s z(q)
 \ \le\
   \left({\bf1}_{i=0}\frac{C}{s}+o(1)\right)M_z+o(1).                  \tag{5}
```

C is absolute, including independence of h, D and d. The proportion of p admitting a path of h small multipliers is

```math
 \ll_{h,D} l^{-h}(1+\log l)^{C_{h,D}} .                               \tag{6}
```

The two errors in (5) may depend on the fixed parameters, not on z. In particular z may depend on a depth that is not bounded in terms of x.

We prove this using a centered square as in the related manuscript *Contraction of logarithmic prime averages*, §3, including the argument here. We allow any fixed polynomial envelope in l, and allow earlier small multipliers before doing the centering. The envelope matters: a bound for the density of exceptional labels alone is not enough to close a recursive estimate.

We first record the elementary square. For a list of primes with $`\nu_\ell`$ forbidden residues each, $`1\le\nu_\ell\le\ell/2`$, let $`I_\ell`$ be the indicator of these residues. At level z put

```math
 Y_\ell=\frac{\nu_\ell-\ell I_\ell}{\ell-\nu_\ell},\quad
 G=\sum_{a\le z}^{*}\prod_{\ell\mid a}\frac{\nu_\ell}{\ell-\nu_\ell},
 \quad U=G^{-2}\left(\sum_{a\le z}^{*}\prod_{\ell\mid a}Y_\ell\right)^2, \tag{7}
```

using squarefree indices supported on the list, including 1. On avoidance, $`U=1`$. Under independent uniform residues, each factor has mean zero and second moment $`\nu_\ell/(\ell-\nu_\ell)`$; thus $`\mathbb EU=1/G`$. The sum on an interval of length H is $`H/G+O(z^4)`$, by period at most $`z^2`$ for each of at most $`z^2`$ terms of absolute value at most one. Also $`U\le z^2`$.

For b pairwise nonproportional integral affine forms with nonzero slopes let $`\Delta\ne0`$ denote the product of slopes and pairwise determinants. Use all primes $`\ell\le z,\ \ell>2b,\ \ell\nmid\Delta`$ with the b roots as forbidden residues. Then

```math
 G\gg_b(\log z)^b\left(\varphi(|\Delta|)/|\Delta|\right)^b .
```

Indeed in the unrestricted product on these primes only up to $`z^{1/(4b)}`$, the index has mean log at most $`\frac14\log z+O_b(1)`$, by $`\sum_{\ell\le t}(\log\ell)/\ell=\log t+O(1)`$ over primes. At least half the product survives truncation for large z, and Mertens' product gives the claim. Taking $`z=H^{.0001}`$, the count on any such interval with all b values prime above z is

```math
 \ll_b\frac{H}{(\log H)^b}
             (|\Delta|/\varphi(|\Delta|))^b .                          \tag{8}
```

All lengths in these estimates may be taken sufficiently large.

For (6) fix the h multipliers of product U (we reuse U for a product when no square is mentioned). In the last prime r all $`h+1`$ vertex labels are affine forms, including r itself. Two are never proportional since the earlier one is a positive multiple of the later plus a strictly positive constant. Slopes and constants are bounded by $`(h+1)U`$. The final r lies between $`x/(2U)`$ and $`2x/U`$ for large x, and $`U\le l^{Dh}`$. Apply (8) on an interval of length $`2x/U`$. The determinant factor is at most $`(1+\log l)^{O_{h,D}(1)}`$, even by multiplying over all primes up to $`l^{O_{h,D}(1)}`$. Summing $`1/U`$ costs only $`(1+D\log l)^h`$. Division by the number of root primes proves (6).

### 3. Sifting the last link of the prefix

Fix the i preceding multipliers $`a_0,\ldots,a_{i-1}`$ of product U, with $`U=1`$ for $`i=0`$. Partition q into $`Q<q\le2Q,\ Q=2^j,\ 0\le j<n`$; every first child is at most x for large x. Put $`M=x/(UQ)`$. For $`p_i=mq+1,\ m>l^D`$ the necessary range is

```math
 M\ge l^D/2,\qquad M/4\le m\le2M.
```

Indeed $`p=Umq+c_0`$ with $`0<c_0\le(i+1)U`$. The required prime forms in m are $`b=i+1`$ in number. They are $`u_v q m+c_v`$, $`0\le v\le i`$, obtained backwards starting with $`u_i=c_i=1`$, multiplying by $`a_{v-1}`$ and adding 1. Their $`\Delta`$ is a power of q times a nonzero integer $`\Delta_0`$ of size at most $`l^{O_{h,D}(1)}`$. This last integer is 1 if $`i=0`$. Each prime value here must exceed $`x/(2U)`$.

Write $`P_i=(1+\log l)^{C_{h,D}}`$ for a sufficiently large power, except $`P_0=1`$. If $`Q\le x^{.2}`$, (8) bounds the count of m for each prime q by

```math
 \ll_h M P_i/(\log M)^{i+1}.
```

The implied constant for $`i=0`$ is absolute, since $`q/\varphi(q)\le2`$.

For $`Q>x^{.2}`$ and any desired fixed E, choosing D large enough in terms of h and E, the bound is

```math
 \ll_h \frac{M P_i}{l(\log M)^i},                                      \tag{9}
```

again with absolute constant for $`i=0`$, except for $`O(Q l^{-E})`$ **integers** q in the dyad. We prove (9).

Take $`z=M^{.0001},\ Z=x^{.001}`$. For $`\ell\le z,\ \ell>2b,\ \ell\nmid\Delta_0`$, use the b roots in m when $`q\ne0\bmod\ell`$, and a fixed set of b distinct residues otherwise. This artificial rule is never needed for an actual prime q in the dyad. Let $`U_m(q)`$ be (7) at level z, on those primes. For every fixing of the low residues of q,

```math
 0\le U_m(q)\le z^2,\qquad
 \sum_{M/4\le m\le2M} U_m(q)\ll_h M P_i/(\log M)^{i+1}.                 \tag{10}
```

No high prime enters this estimate.

For $`z<\ell\le Z`$ apply (7) at level Z in q, to **only** $`mq+1`$, using $`\nu_\ell=1`$. If $`\ell\mid m`$, set $`Y_\ell=0`$ in the numerator but keep that prime in the common denominator $`G_+`$. Denote this high square by $`H_m(q)`$. We have $`G_+\gg l/\log M`$: restrict first to primes up to $`Z^{1/4}`$, apply the same log Markov argument, and use $`z\le Z^{1/10}`$. Removing any one divisor $`\ell\mid m`$ from indices divisible by it bounds its relative loss on avoidance by $`1/(\ell-1)`$. The sum over such high divisors is $`o(1)`$ uniformly, so on required values $`H_m(q)\ge1/2`$. Its independent high-residue mean $`C_m`$ is at most $`1/G_+`$.

Hold the low residues fixed and consider

```math
 V(q)=M^{-1}\sum_{M/4\le m\le2M} U_m(q)(H_m(q)-C_m).
```

Its second moment over independent high residues is $`O_h(l^{100}/z)`$. To verify this, expand a pair of indices in a single high square; on $`\ell\nmid m`$ use

```math
 Y_\ell^2=(\ell-1)^{-1}
                    -\frac{\ell-2}{\ell-1}Y_\ell .
```

Centering removes exactly the empty support. In the covariance for $`m,m'`$, supports of the remaining products must match. On an active prime the absolute local expectation of the two centered factors is at most

```math
 (\ell-1)^{-2}+{\bf1}_{\ell\mid m-m'}(\ell-1)^{-1}.
```

Indeed the two forbidden residues coincide precisely for congruent m when both are units. Dropping zero terms, taking absolute values and then ignoring index cutoffs, inactive choices cost at most $`(1+1/(\ell-1))^2`$, and active choices at most nine times the displayed expression (three ways per square). The product of the sums is $`O(l^{30})`$ by Mertens, since the local sum is at most $`1+11/\ell+O(1/\ell^2)`$. Off the diagonal mark one active prime; summing its factor costs $`O(l/z)`$, as $`m-m'\ne0`$ has $`O(l)`$ prime divisors. Thus the diagonal contributes $`O(l^{30} z^4/M)`$ to the second moment of V, and off the diagonal each sum of low weights is $`O(M)`$ directly by the interval estimate following (7) and $`G\ge1`$. This proves the asserted estimate.

Average also over the low residues. For the return to actual integers q, expand $`V^2`$. For each pair $`m,m'`$ the number of terms and their periods are both $`O(z^4Z^4)`$, with absolute coefficients and factors bounded by constants. The error in the normalized mean is therefore $`O(z^8 Z^8/Q)`$, a negative power of x. Since $`z\ge(l^D/2)^{.0001}`$, Chebyshev gives $`|V|\le l^{-h-2}`$ off the claimed exceptional set, by taking D large. The means $`C_m`$ in combination with (10) give (9), since each m counted has $`U_m=1,\ H_m\ge1/2`$. In particular the high square pays for a factor $`(\log M)/l`$, even when M is far shorter than Q.

### 4. Summing, including the exceptional labels

Use $`E>d+5`$ in (9). For each fixed preceding vector and Q the exceptional integers q can be charged at the trivial bound $`O(M)`$ choices of m, with z-weight at most $`l^d`$ (here z again denotes the test in Lemma 3). Relative to $`\gg x/l`$ root primes their contribution is at most $`O(l^{1+d-E}/U)`$. There are $`O(l)`$ dyads and
$`\sum 1/U\le(1+D\log l)^i`$. Thus the total exceptional contribution is $`o(1)`$. We do **not** require the exceptional sets to agree for different vectors, and do not multiply an unweighted exceptional probability by the number of vectors.

On the remaining labels use

```math
 \theta\le(j+1)/n,\qquad
 \sum_{Q<q\le2Q}z(q)\ll M_z Q/(j+1).
```

For $`i=0`$, the two estimates of §3 both give $`O(M/l)`$ with an absolute constant. Their total relative contribution is at most

```math
 C M_z\sum_{j=0}^{n-1}\frac{((j+1)/n)^s}{j+1}
       \le C M_z(1/s+1/n).
```

For $`i\ge1`$, dyads with $`Q\le x^{.2}`$ have an extra factor $`O_h(P_i/l^i)`$. Larger Q with $`\log M\ge\sqrt l`$ have an extra $`O_h(P_i/l^{i/2})`$. These bounds absorb the harmonic sums over the preceding vectors. For fixed vector only $`O(\sqrt l)`$ dyads remain with $`0<\log M<\sqrt l`$; each has $`j+1\gg l`$. Even using just $`O_h(P_i)`$ for the extra factor still gives $`o(1) M_z`$ after summation. This proves (5).

### 5. Large moments of terminal lengths

With t a nonnegative integer define

```math
 G_{t,s}(p)=
 \sum_{p=p_0\to\cdots\to p_t}
     \left(\frac{\log p_t}{\log p}\right)^s .
```

This includes all paths, even if they meet again. $`G_{0,s}=1`$; a sum with no such path is zero. Since
$`\sum_{q\mid p-1}\log q\le\log p`$ over prime divisors, we have $`0\le G_{t,s}\le1`$ pathwise in the choice of the root whenever $`s\ge1`$.

**Lemma 4.** Given $`b>0,\ d\ge1`$, take $`s=d+s_0`$ with $`s_0\ge1`$ sufficiently large depending only on b. With $`\lambda(p)=1+\log p`$, uniformly in t,

```math
 \mathbb E_x G_{t,s}(p)\ll_{b,d,s_0} e^{-bt}+(1+\log x)^{-d}.           \tag{11}
```

Indeed choose $`s_0`$ so that $`e^b C/s_0<1/4`$ in (5), then $`h>d+1`$, and D as in Lemma 3 with envelope exponent $`d+1`$. Induct over dyads on the means, for all t, of

```math
 z_t(p)=\frac{G_{t,s}(p)}{e^{-bt}+\lambda(p)^{-d}}.
```

Small x and $`t\le h`$ have a fixed bound. If $`t>h`$, partition paths by their first non-small multiplier among the initial h. The part with h small multipliers is at most one before division, and after division contributes $`O(l^d)`$ times (6) in mean, hence $`o(1)`$. The remaining terms before division are exactly the sums of $`\theta^s G_{t-i-1,s}(q)`$ over the lists of Lemma 3. After division each summand is at most

```math
 e^{b(i+1)}\theta^{s-d} z_{t-i-1}(q),
```

because $`\lambda(p)/\lambda(q)\le1/\theta`$. Every child test is bounded by $`l^{d+1}`$ for large x, independently of the induction bound. If the supremum of earlier means is M, (5) bounds the new mean by

```math
 \left(e^b C/s_0+o(1)\right)M+o(1).
```

Only $`i=0`$ contributes to the leading coefficient. Thus there is a uniform bound, proving (11). This is why polynomially small exceptions in the last-link sieve suffice even when t is arbitrary.

For the four samples of §1, let

```math
 \mathcal G_t(N)=\sum_{\substack{p\mid N\\p\ {\rm prime}}}
              \left(\frac{\log p}{L}\right)^s G_{t,s}(p).
```

We have

```math
 \mathbb E\mathcal G_t(N)\ll e^{-bt}+L^{-d}.                             \tag{12}
```

For primes, cover the portion above $`\sqrt X`$ by dyads, bounding by entire dyads even for partial ones, and use the negligible proportion below. For integers use $`\Pr(p\mid N)\ll1/p`$; a dyad $`2^j<p\le2^{j+1}`$ costs at most

```math
 \ll\left(\frac{j+1}{L}\right)^s
                \frac{e^{-bt}+(j+1)^{-d}}{j+1}
```

by (11). Sum using $`s>d`$.

### 6. From moment bounds to critical paths

A path contributing more than t vertices to $`D_j`$ has an initial segment of t edges ending above the threshold. Its **single** summand in $`\mathcal G_t`$ exceeds $`2^{-s(j+1)}`$. This remains true when the path that maximizes a weighted cost depends on the entire tree. By (12),

```math
 \Pr(D_j>t)\ll 2^{s(j+1)}(e^{-bt}+L^{-d}).                              \tag{13}
```

Take $`b=a,\ d`$ so large that $`\varepsilon d>(1-\varepsilon)s_0+B`$, and $`K>(s\log 2+1)/b`$. Use $`t=\lfloor K(j+1)+u\rfloor`$, and sum. The geometric sum of the second errors is $`O(L^{s(1-\varepsilon)-d})`$. This proves (4).

Choose $`\varepsilon<\alpha/(1+\alpha)`$. After the last threshold, remaining log sizes are at most $`L^\varepsilon`$, so the total remaining cost divided by $`L^\alpha`$ is deterministically $`O(L^{\varepsilon(1+\alpha)-\alpha})`$. Indeed each link at least halves the prime except possibly the final link $`3\to2`$, and the last assertion also holds for paths starting at prime divisors of integers. On the complementary event to (4), each shell $`2^{-j-1}L<\log q\le2^{-j}L`$ has at most $`K(j+1)+u`$ visits. Hence

```math
 W\le \sum_{j\ge0}2^{-\alpha j}\{K(j+1)+u\}+o(1).
```

Take the rate in (4) larger by the fixed coefficient of u to obtain (2), absorbing the constant intercept in the implicit constant. To handle $`F_\alpha`$ on prime samples, use $`\log p\ge L/3`$ above $`\sqrt X`$ and the negligible probability of smaller primes. Each normalized cost is $`O(L)`$ deterministically; choosing $`B>k+1`$ gives the upper moment estimates by integration. The same argument up to $`AT`$ with $`a>c,\ B>Ac`$ gives the truncated exponential bound.

For (3) use (4) with $`u=m/3`$ and $`B>2k+1`$. For large m no vertex after the first m can lie in a shell with $`j+1\le m/(2K)`$ on the good event. The remaining geometric sum, even with the linear factor, is exponentially small in m, plus the vanishing bottom term. On the bad event use Cauchy–Schwarz and the just-proved moment of order $`2k`$. Take the upper limit in X for each m.

The prime lower bound is given by the root. On integers the expected total log, with multiplicity, of prime factors at most $`(2X)^\rho`$ is
$`\ll\sum_{q\le(2X)^\rho}(\log q)/(q-1)\ll\rho L+O(1)`$.
Thus except with probability $`O(\rho)+o(1)`$ there is a starting prime of log at least $`\rho L`$, by Markov and discarding $`N<\sqrt X`$. Fixing $`\rho>0`$ small gives the lower moment bound, and letting $`\rho`$ decrease gives a lower bound in probability.

On prime dyads the same reasoning also separates the span from the cost of the root alone. For $`q^v\le\sqrt x`$, apply (8) to $`q^v m+1`$ to obtain $`\Pr_x(q^v\mid p-1)\ll q^{-v}`$. For $`q\le x^\rho,\ \rho<1/4`$, powers above $`\sqrt x`$ contribute $`o(1)`$ in total expected log: use $`O(l/q^v)`$ for $`q^v\le2x`$, and sum the geometric tails. Thus with probability $`1-O(\rho)-o(1)`$ there is a child above $`x^\rho`$, and $`F_\alpha(p)\ge1+(\rho/2)^\alpha`$. In particular the scale statement is not convergence to one.

### Appendix. A separate short proof for powers above 21

This comparison requires only [Ford–Konyagin–Luca, Theorem 7, p. 16](https://arxiv.org/pdf/0904.0473#page=16), the prime number theorem, and the halving observation. It does not use the preceding sieves. On primes $`X<p\le2X`$, for fixed $`\alpha>21`$ there is a $`c_\alpha>0`$ such that for every fixed $`B>0`$

```math
 \Pr\{S_\alpha(p)>u(\log(2X))^\alpha\}
         \ll_{\alpha,B}e^{-c_\alpha u}+(\log(2X))^{-B}\quad(u\ge0).
```

Write $`x=2X,\ L=\log x,\ T=\log L`$. Put $`\eta=1/7`$, so $`2\eta e^{1+\eta}<1`$. Choose

```math
 1/(\alpha+1)<\delta\eta,\qquad \delta<1/(3+\eta)=7/22.
```

For $`0\le j<J=\lceil\delta\eta T/\log2\rceil`$ take
$`r_j=\lceil 2^{(j+1)/\eta}\rceil,\ l_j=\lceil A(v+j+1)\rceil`$,
with $`0\le v\le T`$ and A large and fixed. If a path has more than $`r_j l_j`$ vertices with log exceeding $`2^{-j-1}L`$, after that many **edges** its endpoint exceeds $`x^{(r_j+1)^{-\eta}}`$. Apply their theorem at these parameters.

The first term, as a proportion, is $`O(e^{-c l_j})`$ for absolute $`c>0`$. In the second term the individual summands after normalization are bounded by

```math
 C\exp\{T+O(k\log T)\}
     (k^{3+\eta}/L)^{\lfloor k/(\log\log k)^2\rfloor},
 \qquad k=i l_j,\quad 1\le i\le r_j .
```

Here the paper's subscript 2 on log denotes iteration. Uniformly $`A\le k\ll_A L^\delta T`$; the log of the parenthesized base is at most $`-c_\delta T`$. Since $`\log\log k\le\log T+O(1)`$, the positive $`O(k\log T)`$ term is absorbed by half of this negative contribution for large X. Increasing A makes each summand $`O(L^{-B-3})`$, enough even for $`O_A(L^\delta T)`$ summands over all j. The sum of first errors is $`O(e^{-c A v})`$. The normalized cost on the good event is at most

```math
 C_\alpha A(1+v)
    +O\left(L^{(1-\delta\eta)(1+\alpha)-\alpha}\right),
```

by summing $`2^{-\alpha j}r_j l_j`$ and using deterministic halving below the last threshold. The exponent of L is negative.

Choose A also so that $`c A>B`$. For $`2 C_\alpha A<u\le 2 C_\alpha A(1+T)`$ take $`v=u/(2 C_\alpha A)-1`$, enlarging $`C_\alpha`$ if needed; the rate after this substitution is a positive constant depending on $`\alpha`$, not a freely prescribed rate. For larger u use $`v=T`$, and for smaller u enlarge the implicit constant. This proves the comparison.
