# The critical prime count for divisor sums
## A soft parking barrier, identical crossover shapes and two different constants

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** 给整数指定不同素因子个数，在这个切片里问两种性质：约数的所有子集和互异，或者只要求没有一个约数等于其他不同约数之和。两个条件的临界线都是 $\log_2\log x$，临界左侧距离为 $d$、$1\ll d\ll\log\log x$（下文精确要求 $d\to\infty$ 且 $d=o(\log\log x)$）时，两种存活比例都是常数乘距离除以临界值，且两常数严格不同。证明先看独立选择素数的模型，再把同一个常数转回真正的整数计数。误差控制必须在单个素因子个数上成立，不能只用概率分布的弱收敛。这里并不要求被表示的约数是整数本身。

### 1. Results

Following [Benkoski–Erdős, pp. 617, 619–620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=3), write $P$ for the property that all subset sums of the positive divisors are distinct, and $P'$ for the property that no divisor is a sum of distinct other divisors. Both are inherited by divisors, and $P$ implies $P'$. Use $E$ for either property. Take one of the three ambient sets
$$
         \mathcal D=\mathbb N,\qquad
                  \{\text{squarefree integers}\},\qquad
                  \{\text{odd squarefree integers}\}.
$$
Write $\omega(m)$ for the number of distinct prime factors of $m$. Put
$$
       \delta=\log2,\qquad z_*=\delta^{-1},\qquad
       N=N(x)=\log_2\log x,\qquad
       \phi(t)=e^{-t^2/2}/\sqrt{2\pi}.
$$
Unsubscripted logs are natural.

**Theorem 1 (integers).** There are constants
$$
                    0<c_P<c_{P'}<\infty
$$
depending on the ambient set. Choose $m$ uniformly among $m\le x$ in that set with $\omega(m)=k$. Whenever $d=N-k\to\infty$ and $d=o(N)$,
$$
                         \Pr(E(m))\sim c_E\,d/N .                      \tag{1}
$$
In particular this is a local estimate, with no requirement that the deficit $d$ exceed a positive power of $N$. No equivalent at bounded $d$ is asserted.

Instead give each $m\le x$ in $\mathcal D$ weight $z^{\omega(m)}$. For $z=z_*(1+\lambda/\sqrt N)$ the probability is
$$
          \Pr(E(m))\sim\frac{c_E}{\sqrt N}
                        \int_0^\infty t\phi(t+\lambda)\,dt ,           \tag{2}
$$
uniformly for $\lambda$ in compact real intervals. Given survival, $(N-\omega(m))/\sqrt N$ has limiting density proportional to $t\phi(t+\lambda)$ on $t>0$ when $\lambda$ is fixed. In particular the density at critical weighting is Rayleigh.

Here is an independent-prime interpretation of the **same** constants. For each prime $p$ independently give exponent 0 weight 1 and each allowed exponent $a\ge1$ weight $z/p^a$, normalizing locally; $z>0$. In the squarefree case this selects $p$ with probability $z/(p+z)$, excluding 2 in the odd convention. Write $\mathbb P_z$ for this law, $M_x$ for the product through $x$, and
$$
           Q_E(z)=\mathbb P_z(E(M_x)\ \text{for all }x).
$$

**Theorem 2 (prime process).** We have
$$
 \begin{gathered}
     Q_E(z)>0\quad(0<z<z_*),\qquad Q_E(z)=0\quad(z\ge z_*),\\
     Q_E(z)\sim c_E(1-\delta z)\qquad(z\uparrow z_*).                 \tag{3}
 \end{gathered}
$$
Formula (2), with the same conditional limit, holds for $M_x$ as well. For fixed $z>0$, the weighted probability on integers from Theorem 1 tends to $Q_E(z)$. At $0<z<z_*$ the first finite failures beyond $x$ satisfy
$$
 \mathbb P_z(E(M_x))-Q_E(z)
    \asymp_z
   (\log x)^{(1+\log(\delta z))/\delta-z}(\log\log x)^{-3/2}.         \tag{4}
$$
The lower bound here can require **both** first failures to be in $(x,x^2]$. The estimates on the two sides of (3) do not give a fixed-supercritical equivalent for the finite-time probability.

The hard input is the strict-record estimate [L, (17)][L] for $P'$. A deterministic pigeonhole barrier for $P$ on its own would not justify applying one to $P'$. For (4) we also use the construction in [J, §§3–5][J]. We use standard Stirling and prime number estimates and [Mertens' reciprocal-prime estimate with error, Theorems 2, 4](https://arxiv.org/pdf/math/0504289#page=3). All constants below may depend on a fixed choice of initial cutoff. The constants $c_E$ are given by limits, not by formal Euler products of independent failures.

### 2. A walk and its finite barriers

Use the bins of [L], with $C$ a sufficiently large fixed constant:
$$
        x_i=\exp(C2^i),\qquad I_i=(x_{i-1},x_i]\qquad(i\ge1).
$$
Take independent Poisson counts $Z_i$ of mean $\mu$, and independently label their positions by primes in $I_i$ with probabilities proportional to $1/p$. Denote this law by $\Pr_\mu$, reserving $\mathbb P_z$ for the prime process. Let $S_j=\sum_{i\le j}(Z_i-1)$, $S_0=0$, $a_j=(1+j)^{-3/2}$. Write $A_j$ for $P'$ on the product of all labels up to $j$, with repetitions allowed. Let $B(j,m)$ be the event $S_j=m$ with every earlier value strictly smaller, including $B(0,0)$ as the sure event at time zero. The input and two ordinary walk estimates from [L, (11)–(12), (17)][L] are
$$
 \begin{split}
  \Pr_1(B(j,m),A_j)&\ll a_j (1+m)^{-8},\\
  \Pr_1(B(j,m))&\ll a_j(1+m)^2,\\
  \Pr_1(\max_{i\le j} S_i\le R,\ S_j=R-b)&\ll_R (1+b)a_j .
 \end{split}                                                         \tag{5}
$$
Here $m,b,R$ are nonnegative integers. At any endpoint $S_j=s$ the likelihood multiplier from mean 1 to mean $\mu$ is
$$
              \exp(-j(\mu-1-\log\mu))\mu^s.
$$
In particular the first two bounds hold without change for $0<\mu\le1$.

The probability of staying nonpositive up to $j$ and ending at $-t$ is, by [L, (11)][L] or the parking ballot count there,
$$
 q_j^\mu(t)=\frac{e^\mu(t+1)}{j+1}
             \Pr\{\operatorname{Pois}((j+1)\mu)=j-t\},\quad 0\le t\le j,
                                                                         \tag{6}
$$
and zero outside this range. For $1/2\le\mu\le1$ this is $\ll(t+1)a_j$ for $t\ge0$. Summing gives
$$
       e^\mu \mathbb E(1-\operatorname{Pois}((j+1)\mu)/(j+1))_+ .
$$
This is $O(1-\mu+(1+j)^{-1/2})$ by the variance bound, and gives exactly $e^\mu(1-\mu)$ for survival forever by taking the limit.

For the local estimates use integer $d\to\infty$ with $d=o(n)$ and
$$
                  \mu=1-(d+O(1))/n .                                \tag{7}
$$
For any fixed integer shift $b$ and fixed $r\ge0$, Stirling's formula gives
$$
      q_{n-r}^\mu(d+b)\sim e\,d a_n/\sqrt{2\pi}.
$$
For the infinite-horizon estimates take $\mu\uparrow1$ and replace the endpoint event by survival forever. We call $d a_n/\sqrt{2\pi}$ and $1-\mu$ the respective **scales**.

For a walk starting at zero with fixed upper barrier $R$, the two probabilities (stay below or at $R$ with the indicated endpoint $-d$, or stay below or at $R$ forever) divided by their scales tend to the same constant
$$
                    e\sum_{m=0}^R\sum_{j\ge0}\Pr_1(B(j,m)).            \tag{8}
$$
Indeed split at the first maximum; at finite time the remaining factor is $q_{n-j}^\mu(d+m)$, and at infinite time it is $e^\mu(1-\mu)$. In the latter case the maximum is attained almost surely for $\mu<1$ by negative drift. For the former, $j>J$ has contribution divided by scale
$$
             O_R((1+J)^{-1/2}+d^{-1/2}).
$$
Split at $n/2$ using $a_j a_{n-j}$ and the fact $n-j\ge d$ is required. This also proves (8) under fixed changes of time or deficit in the local version. Without passing to the limit, the finite-barrier quantities are $O_R((d+1)a_n)$ locally and $O_R(1-\mu)$ for infinite time. The local upper bound holds for all $1/2\le\mu\le1$ and $d\ge0$, without (7).

### 3. Replacing the divisor test

Fix a positive integer $v$ supported on primes up to $x_0$. Define $G_j$ to require no repeated label and property $E$ for $v$ times the product of the labels through $j$. Set $G_\infty=\bigcap G_j$. The same arguments work starting at any fixed later cutoff $x_i$ by relabelling bins and replacing $C$ by $C2^i$. If $v$ fails $E$, all these events are empty.

We claim there is a common finite limit, in the two respective regimes, of
$$
       \frac{\Pr_\mu(G_n,S_n=-d)}{d a_n/\sqrt{2\pi}},
       \qquad
       \frac{\Pr_\mu(G_\infty)}{1-\mu}.                               \tag{9}
$$
Moreover this holds on inserting an exponential weight $\exp(\sum_i w_iZ_i)$ in each probability, with fixed real $w_i$ and $\sum_i |w_i|<\infty$; stop the sum at $n$ for the first probability.

First do not insert weights. Both $G_j$ and its restrictions to earlier times imply $A_j$ and the corresponding earlier conditions. On restricting the first maximum to height $>R$, split as in (8) but use the **first** bound of (5) on the prefix. The resulting error is $O((1+R)^{-6})$ times scale, by $\sum_j a_j a_{n-j}\ll a_n$ and $d+m+1\le(d+1)(1+m)$. This argument also gives the unscaled bounds
$$
 \Pr_\mu(A_n,S_n=-d)\ll (1+d_+)a_n,\qquad
 \Pr_\mu(A_\infty)\ll 1-\mu,                                         \tag{10}
$$
for all integer $d$, $1/2\le\mu\le1$, with $d_+=\max(d,0)$; for $\mu=1$ in the infinite bound use monotonicity. In addition at mean 1 the sum over **all** $d\le b$ is $O((1+b)^2a_n)$ for $b\ge0$ by [L, (3)][L].

Keep the maximum at most $R$ and replace $G$ by $G_J$ for fixed $J$. We show the error divided by scale tends to zero as $J\to\infty$, taking the limsup in (9) first. If the first failure is in bin $j>J$ with $S_j\le-D$, condition on all occupancies. There are at most $j$ labels through $j$. A repeat in this bin costs $O(j^2/x_{j-1})$. A new forbidden relation uses a last prime position in this bin. In the case of $P$, splitting the signed pattern at that position gives $A+pB=0$ with $B\ne0$ by earlier dissociation. For $P'$ the same assertion holds without dissociation: if $B=0$, the sole target either takes part in that subtotal and already gives a representation after division by $p$, or all terms there have the same sign. Take the first violating position, not merely the first violating bin. There are at most $3^{\tau(v)2^{j-D}}$ signed patterns, where $\tau$ counts divisors. The last prime has maximum point probability $O(1/x_{j-1})$. For $D$ large in terms of $v,C$, the resulting bound
$$
               O\left((j^2+j3^{\tau(v)2^{j-D}})/x_{j-1}\right)
$$
is summable in $j$; since it is conditional on the occupancies it multiplies the finite-barrier bounds of §2.

If instead $-D<S_j\le R$, the prefix staying below the barrier and ending there has probability $O_{D,R}(a_j)$ by (5) and the likelihood multiplier. The suffix has barrier at most $D+R$ above its start. Its infinite cost is $O_{D,R}(1-\mu)$, and its local cost is $O_{D,R}((1+d)a_{n-j})$ for large $d$, with $n-j\ge d-D$. Summing gives the same vanishing error as in (8).

For fixed $R,J$ the restricted prefix has finitely many occupancy lists and prime choices. Apply (8) beyond this prefix, with barrier $R-S_J$. The two normalized limits coincide. The errors just proved, first choosing $R$ then $J$, prove (9). In particular no assumption about a stationary distribution of labels at late records was needed.

To include weights, keep them first only through some fixed bin. The proof works unchanged. For an absolute bound expand the exponential with $w_i$ replaced by $|w_i|$, using
$$
           e^{|w_i|Z_i}=\sum_{r_i\ge0}\binom{Z_i}{r_i}(e^{|w_i|}-1)^{r_i}.
$$
Deleting the selected labels leaves the original Poisson law with multiplier $\prod_i\mu^{r_i}/r_i!$. The property persists, and the remaining deficit is $d+\sum r_i$. Apply (10). Thus the weighted bounds in (10) hold with a constant depending on the sum of the absolute weights. The contribution with any selected position beyond bin $j_0$ costs at most another factor $O(\sum_{i>j_0}|w_i|)$, by summing the exponential series with the linear deficit bound. This controls the difference between full and truncated weights of either sign by the absolute expansion. For infinite time use monotone convergence in that expansion; deletion at finitely many positions still preserves $A_\infty$. The same argument with a quadratic loss gives the mean-1 endpoint sum bound after (10). This completes the claim.

### 4. Prime exponents and the critical window

For a squarefree product on the first $n$ bins set $\mu=\delta z$. Put $b_i=\sum_{p\in I_i}1/p$ and $w_i=\log(b_i/\delta)=O_C(2^{-i})$. On any event concerning these bins, its probability under the independent-prime law with no exponents above one is the Poisson expectation restricted to no repeats and multiplied by
$$
          D_n(z)\exp\left(\sum_{i\le n}w_i Z_i\right),\qquad
          D_n(z)=\frac{e^{n\mu}}{\prod_{x_0<p\le x_n}(1+z/p)}.          \tag{11}
$$
Indeed the orderings cancel the Poisson factorials. The constant converges uniformly on compact positive $z$-intervals to a positive continuous function, by summability of $|b_i-\delta|$ and of $1/p^2$. The formula at infinite time follows by limits with the integrable absolute weight. Hence (9) holds with the prime law and these same scales, for squarefree upper bins. Conditioning on the part up to $x_0$ adds only a fixed shift in the endpoint for each fixed initial product.

Here are the details for all integers and for uniform bounds. At $x_n$, put $k=n-d$. Under any convention and $1/2\le\mu\le1$ we have
$$
 \mathbb P_z(E(M_{x_n}),\ \omega(M_{x_n})=k)
                     \ll(1+d_+)a_n,\qquad Q_E(z)\ll1-\mu .            \tag{12}
$$
At $\mu=1$ the sum of the local left sides over $d\le b$, $b\ge0$, is $O((1+b)^2a_n)$. Indeed one may pass to the radical retaining the same prime count. In the unrestricted case the odds become $z/(p-1)$ instead of $z/p$. Relative to (11) the extra numerator is at most $\exp(C'\sum_i2^{-i}Z_i)$ and the normalizer only decreases. Below $x_0$ the number of distinct primes is bounded. This proves all the bounds by (10). If $x_n\le x<x_{n+1}$ the same bounds hold at $x$ with $d=N(x)-k$ and $a_n$ unchanged, by conditioning on the additional count: its exponential moments of any fixed order are uniformly bounded and $N(x)-n=O_C(1)$.

To pass from bounded initial powers and a squarefree tail to unrestricted exponents, discard the event that a prime $p>T$ has exponent at least two. Its cost in (12) is bounded by a constant times $\sum_{p>T}p^{-2}$ times the corresponding bound. Indeed deleting this entire prime power preserves the required property, decreases the count by one and has probability ratio $z/p^a$ for exponent $a$. The same argument permits truncating exponents at each of the finitely many primes up to $T$. One can take $T=x_i$ and use (9) from that point on, multiplying by the probability that no higher prime occurs with exponent at least two. This probability tends to the corresponding infinite product as the cutoff tends to infinity and $z\to z_*$, the same factor as in the infinite calculation. Thus there is a constant $c_E\ge0$ giving (3) near $z_*$ from below and
$$
 \mathbb P_z(E(M_x),\ \omega(M_x)=k)
             =(c_E+o(1))\frac{d}{\sqrt{2\pi}N^{3/2}},\qquad
       d=N-k\to\infty,\quad d=o(N),\quad \delta z=1-(d+O(1))/N .     \tag{13}
$$
So far (13) follows directly for $x=x_n$; the fixed shift between $n$ and $N$ makes no change. We justify arbitrary endpoints just below.

**Positivity and separation.** Prescribe precisely $v=1$ or $195=3\cdot5\cdot13$ below $x_0$ and take the upper part squarefree. The latter $v$ fails $P$, since $1+15=3+13$, but satisfies $P'$ by checking the list $1,3,5,13,15,39,65,195$. For $v=1$ use $P$, and for $v=195$ use $P'$. Restrict the walk to the hard barrier zero. Conditional on any such occupancies the probability of a repeat or new failure is less than $1/2$ if $C$ is large enough: use the low-endpoint calculation of §3 with $D=0$ and sum from the first bin. Also $\sum_i 2^{-i}Z_i\le\sum i2^{-i}$ there, so the weight in (11) is bounded below. These two disjoint events give strictly positive constants for $P$ and the difference $P'\setminus P$ respectively, by (6). Conditioning on the required initial product and squarefree tail costs a fixed positive factor as $z\to z_*$. Thus $0<c_P<c_{P'}$. The remaining assertions on positivity and vanishing in (3) follow by monotonicity: exponent tails are increasing in $z$, and the events are decreasing.

**Last bins.** In (13), survival through any fixed number of bins short of the end may replace the full test, with error $o(dN^{-3/2})$ when the full prime count is still required. To see this, first restrict to bounded exponents on a fixed initial segment and no higher powers after that, at arbitrarily small relative cost by the deletion proof of (12), applied also to the shorter event with total count prescribed. For the latter one conditions on the extra bins as after (12). Every relevant product of $k$ primes counted without multiplicity has at most $C_T 2^k$ divisors under this restriction, hence $3^{C_T2^k}=x^{o(1)}$ signed patterns. A first violating prime after the shortened test is $p>x^\eta$ for some fixed $\eta>0$. For each preceding product $b$ with $\omega(b)\le k$, every pattern which can be a first violation forces at most one $p$ by §3. The probability of the prefix $b$ and the next selected prime $p$ is at most
$$
                     O_\eta(1/p)\mathbb P_z(M_x=b),
$$
since dropping the conditions on further primes costs a bounded Euler product in this range. Thus the total cost is $x^{-\eta+o(1)}$. This proves the replacement after removing the truncation. Conditioning on the number of primes in the partial last bin now proves (13) for general $x$: each fixed extra count gives the same main term at the shortened endpoint, and (12) controls the tail.

In particular, in the conditional law of (13) the label configuration on the last fixed number of bins, including any partial bin, is asymptotically unchanged in total variation from its unconditioned law. Indeed after shortening, the relative likelihood for such a configuration depends only on its count; for each fixed count it tends to 1, and the tails are uniformly small. The same assertion holds **without** the survival test: the corresponding probability is
$$
                     \mathbb P_z(\omega(M_x)=k)\sim1/\sqrt{2\pi N}.    \tag{14}
$$
For this standard local estimate the independent indicators have mean and variance $\delta z N+O(1)$ in total. The characteristic function has modulus at most $\exp(-cN\sin^2(t/2))$ on $[-\pi,\pi]$ by multiplication, and the centred logarithm at $t=u/\sqrt N$ is $-u^2/2+o(1)$ for fixed $u$, by the summed third-order remainders. Fourier inversion gives (14), also after changing the endpoint by a bounded number of bins and shifting the count by a bounded amount.

**Summing local estimates.** For the critical window put $z=z_*(1+\lambda/\sqrt N)$. On an exact count $k$, passage from $z_0$ to $z$ has multiplier
$$
    (z/z_0)^k\exp\big(-(z-z_0)\log\log x+O(|z-z_0|)\big),             \tag{15}
$$
uniform on compact positive intervals, by logarithmic differentiation of the Euler products. For $d/\sqrt N=t$ in a compact subset of $(0,\infty)$ use $z_0=k/\log\log x$ in (13). The resulting probability is
$$
                     (c_E+o(1))\,t\phi(t+\lambda)/N .
$$
For $0\le d\le N/2$, (12) and the same multiplier give an upper bound
$O((d+1)N^{-3/2}e^{-c d^2/N})$ by the second derivative bound for $s\log s$ on compact positive intervals. For $d>N/2$ use the unconditional exponential lower tail of the prime count, by (15) or exponential Markov. For $d<0$ use Cauchy–Schwarz from $z_*$: the second moment of the likelihood multiplier is bounded by (15) and the product formula, and at $z_*$ these events with survival have total probability $O(N^{-3/2})$ by (12). Thus the negative deficits cost $O(N^{-3/4})$. Riemann summation proves (2) and the endpoint limit for the prime process.

### 5. Transferring a local count to integers

We give details because a weak limit on the prime process does not by itself give (1). Put
$$
          Z_z(x)=\sum_{P^+(m)\le x,\ m\in\mathcal D} z^{\omega(m)}/m,
$$
where $P^+(1)=1$. The probability of $M_x=m$ in this range is exactly $z^{\omega(m)}/(m Z_z(x))$. We use the following fact:
$$
                  \frac{\log M_x}{\log x}\ \Longrightarrow\ Y_{z_*}
                                                                    \tag{16}
$$
under **each** conditioning in (13) and (14). Here $Y_v$ denotes the sum of points of a Poisson process on $(0,1]$ of intensity $v\,du/u$. It is finite almost surely, has no atoms and has $\Pr(Y_v\le1)>0$. Indeed the expected sum below $\eta$ is $v\eta$; the part above $\eta$ is a finite Poisson sum with continuous summands, apart from the no-point atom of mass $\eta^v$. Independence of these parts and Markov's inequality also give positivity.

For (16) the unconditioned part on $(x^\eta,x]$ converges to the corresponding sum by Mertens: its Laplace transform tends to
$$
                  \exp\left(z_*\int_\eta^1(e^{-t u}-1)\,du/u\right),
                        \qquad t\ge0 .
$$
Take logs of the local factors, using $\sum_{p>x^\eta}p^{-2}=o(1)$; the remaining reciprocal-prime sum is a Riemann sum against $du/u$. This part is within a bounded number of final bins, so §4 applies also conditionally. The smaller primes have conditional expected contribution $O(\eta)+o(1)$: delete an exponent $a\ge1$ at $p\le x^\eta$ and use the probability ratio $z/p^a$ as before. The remaining event is contained in the same test at count $k-1$, whose probability is at most a constant times that at $k$, by (12)–(14). Now sum $a\log p/\log x$ times the ratio, using $\sum_{p\le y}\log p/p=O(1+\log y)$. This proves (16).

For either $E$ or the empty test, let $T$ denote the respective conditioning event of (13) or (14) and use $z=k/\log\log x$. We claim
$$
 \sum_{\substack{m\le x,\ m\in\mathcal D\\ \omega(m)=k,\ E(m)}}
               z^k\log m
       \sim z x Z_z(x)\mathbb P_z(T)\Pr(Y_{z_*}\le1).                 \tag{17}
$$
Write $\log m=\sum_{p^a\parallel m}a\log p$. For each prime-power summand remove that power, leaving $b$ with count $k-1$, passing the test. For $b\le x^{1-\eta}$ the sum over the removed powers, without their factor $z$, is **at most** $(1+o(1))x/b$ by the prime number theorem, uniformly: powers $a\ge2$ cost $O(\sqrt{x/b}\log^2(x/b))$. For a lower bound use only exponent one. Truncate the higher powers of $b$ as in §4, losing arbitrarily little normalized mass, and omit primes dividing $b$ and those spoiling the test. There are at most $k+3^{C_T2^k}=x^{o(1)}$ of them, by the same pattern argument, since $b$ passes the test. Thus the same asymptotic lower bound holds there. Here and in (17) an excluded prime 2 has no effect.

In the remaining range $x^{1-\eta}<b\le x$ use the upper bound $O(x/b)$ from Chebyshev, also for prime powers. The mass of $b$ in either range is measured by (16) at count $k-1$, since (13)–(14) have the same equivalent for $k$ and $k-1$. Let $\eta\downarrow0$ and use absence of an atom at 1. This proves (17). Removing $\log m$ costs a factor asymptotic to $1/\log x$: the contribution from $m\le x^{1-\eta}$ even without that logarithm is negligible by $z^k=x^{o(1)}$, and one can again let $\eta\downarrow0$. Taking the ratio of (17) to its empty-test version proves (1).

For (2), at $z=z_*(1+\lambda/\sqrt N)$, the empty-test sum of $z^{\omega(m)}\log m$ over $m\le x$ is asymptotic to
$z x Z_z(x)\Pr(Y_{z_*}\le1)$ by the same prime removal without fixing the count. Indeed the unconditional analogue of (16) follows directly by the same calculation; primes dividing $b$ cost at most $O(\log x)$ in the lower range. For the numerator at any exact $k$ we have the upper bound
$$
        O\left(x Z_z(x)\mathbb P_z(E(M_x),\ \omega(M_x)=k-1)\right)
$$
even without truncations, by the upper-bound part of (17). Thus outside compact positive intervals of $t=(N-k)/\sqrt N$ use the summable tails from §4. Inside, (17) with its factor $z^k$ removed and then restored at the new $z$ applies by the exact count tilt (15); the old to new ratio of the isolated factor $z$ on the right tends uniformly to one. This proves the claimed Riemann sum also on integers. For these sums and those below the initial segment $m\le x^{1-\eta}$ costs at most $x^{1-\eta}Z_z(x)$ without $\log m$, so removing that weight is again legitimate.

For fixed $z>0$, the unconditional limit in (16) becomes $Y_z$. Jointly the survival indicator tends to a Bernoulli variable of parameter $Q_E(z)$ independent of $Y_z$: approximate the indicator by that on a fixed finite initial segment, with error tending to zero by nestedness, and the initial segment contributes negligibly to the log size. Thus the same prime removal upper bound gives a limiting weighted proportion at most $Q_E(z)$. When this is positive we have $\delta z<1$. Take $\delta z<r<1$. In the lower-bound range of the removal argument, one may restrict to $b$ with at most $rN$ prime factors counted without multiplicity, losing $o(1)$ probability by the mean and variance of the count. Truncating higher powers again costs arbitrarily little, and the pattern bound is $3^{O(2^{rN})}=x^{o(1)}$. This proves the matching lower bound, completing the transfer.

### 6. First failures below criticality

Let $0<\mu=\delta z<1$ be fixed. We prove the upper bound for the first failure in $(x,x^2]$. The probability that some prime in that window has exponent at least two is $O_z(1/x)$. If the prime of first failure occurs simply and the full product $M_{x^2}$ has fewer than $(\log x)/10$ divisors, the first violating pattern on its preceding product forces that prime, as in §3. For each possible preceding product there are at most $3^{(\log x)/10}$ such patterns. As in the last-bin argument the prefix and prime cost at most $O_z(1/x)$ times the probability of the same preceding product alone through $x^2$, since the prime window has bounded reciprocal mass. These exceptions are negligible.

In the remaining case take $n$ with $x_n\le x<x_{n+1}$ and split $M_{x^2}=Dtu$. Put all exact powers $p^a$ with $a\ge2$ in $D$, all singleton primes in the first $n$ complete bins in $u$, and the remaining singleton primes in $t$. Then $P'(u)$ holds and
$$
          \omega(u)\ge n-b,\qquad
   b=\left\lceil C'+\log_2(\tau(D)\tau(t))\right\rceil
$$
for a sufficiently large fixed $C'$. For fixed $D,t$ drop coprimality with $u$. Its unnormalized harmonic sum with weight $z^{\omega(u)}$ is bounded by
$$
             O\left((e\mu)^n\mu^{-b}(1+b)^2 a_n\right).
$$
Indeed use the mean-one ordered labels in (11) with the factor $\mu^{\sum Z_i}\le\mu^{n-b}$, and the weighted endpoint sum bound of §3. The outer factors cost only a constant after absorbing $\mu^{-b}(1+b)^2$ into a fixed power of $\tau(D)\tau(t)$: use the convergent Euler product on powers of exponent at least two and the bounded prime reciprocal mass outside the complete bins. Divide by $Z_z(x^2)\asymp_z (\log x)^z$. This gives the right side of (4), with exponent $(1+\log\mu-\mu)/\delta<0$ on $\log x$. Summation over the successive windows starting at $x,x^2,x^4,\ldots$ is geometric.

For the lower bound, [J, §§3–5][J] constructs odd squarefree products $m$ of primes through $x^2$ with
$$
 \begin{gathered}
       P(m_{\le x}),\qquad \neg P'(m),\qquad
                         \omega(m)=N(x)+O(1),\\
 \sum_m 1/m\gg(\log x)^{(1+\log\delta)/\delta}(\log\log x)^{-3/2}.
 \end{gathered}
$$
Here $m_{\le x}$ is the part on primes up to $x$. The count condition is the core count $2^k\asymp\log x$ there plus a bounded number of new primes; use the wide case $u=\log x$ in that proof. Prescribe each $m$ as the exact $M_{x^2}$. The disjoint probabilities are $z^{\omega(m)}/(m Z_z(x^2))$. Summing proves (4), with both first failures in the stated window.

The constants in (1)–(3) therefore encode a difference between the two divisor tests which their common transition scale and the entire crossover shape do not detect.

[L]: the-last-logarithm-for-one-divisor.md
[J]: joint-first-windows.md
