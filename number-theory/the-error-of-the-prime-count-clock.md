# The error of the prime-count clock
## A tight comparison on the unscaled double-logarithmic axis, with a sharp square-root tail

> **导读。** 从一个尚无约数和冲突的整数开始，继续随机添素因子。只看不同素因子的总数，第一次追上 $\log_2\log p$ 时就拉响警报。上一篇的时间单位是初始缺口的平方；这里不再除以这个量。警报和两种真实首次失败在原始时间轴上相差有界（概率意义下），却不能把这个有界理解为轻尾：误差大于 $u$ 的概率恰是 $u^{-1/2}$ 量级。两种失败彼此的时差得到上界，不主张它们在同一素数发生，也未证明二者之差有同阶下界。研究稿，未经外部同行评议。

### 1. Result

Use one of the sets of positive integers, squarefree integers, or odd squarefree integers. Let $P$ mean that all subset sums of positive divisors are distinct and $P'$ that no positive divisor is a sum of distinct other positive divisors. Fix $E=P$ or $P'$. Put
$$
 \delta=\log 2,\quad z_*=\delta^{-1},\quad
             N=\log_2\log x,\qquad d=N-k\longrightarrow\infty,
             \qquad d=o(N).
$$
Take either initial sample of [Three scales, Theorem 1][T].

* **Integer:** uniform on the chosen set through $x$, conditional on $E(m)$ and $\omega(m)=k$, counting distinct primes.
* **Prime:** use independent exponents at primes up to $x$ with weight 1 for exponent zero, $z/p^a$ for each allowed positive exponent $a$, normalizing at each prime. Condition the product $m$ on the same two tests, without a bound on its size. This does not depend on $z>0$.

In either case continue at primes $p>x$ by independent exponents as above, with
$$
                            z'=z_*(1+\theta/d)
$$
for fixed real $\theta$, or $\theta$ tending to a fixed value. Write $m_s$ for the product including this continuation up to $\exp((\log x)2^s)$, $s\ge0$. Define
$$
  H(s)=\omega(m_s)-N-s,\qquad
  \sigma_a=\inf\{s\ge0:H(s)\ge a\},\qquad
  L_F=\inf\{s\ge0:F(m_s)\text{ fails}\}.
 \tag{1}
$$
An empty infimum is $\infty$. Retain both clocks $F=P,P'$ if $E=P$, just $F=P'$ otherwise. In the first case $L_P\le L_{P'}$; denote the earliest and latest retained times by $L_-,L_+$. Write $\sigma=\sigma_0$. Let $R$ be the range of $\{\sigma,L_-,L_+\}$, counting all infinite as range zero and mixed finite and infinite as infinite.

**Theorem.** There are positive constants $c,C$ such that, for every $u\ge1$,
$$
 \frac{c}{\sqrt u}
 \ \le\ \liminf_{x\to\infty}\Pr\{\sigma+u<L_-\le L_+<\infty\}
 \ \le\ \limsup_{x\to\infty}\Pr\{R>u\}
 \ \le\ \frac C{\sqrt u}.
 \tag{2}
$$
The constants can be taken uniform on compact sets for $\theta$. In particular the probability of mixed finiteness is $o(1)$, and for either test retained the unscaled absolute error is tight. Every weak limit of this error has finite positive moments of order $<1/2$ and infinite moments of order $\ge1/2$. This last assertion concerns limiting laws, not convergence of moments at finite $x$.

For comparison [T, Theorem 2] gives the common limiting time on dividing by $d^2$: the first zero of $1+B(t)-\theta t$ for standard Brownian motion $B$. Here we do **not** divide by $d^2$. Nor does (2) say that the error in ordinary prime size, or even its logarithm, is tight.

The proof has two distinct ingredients. At a new prime one counts only the **old**, nonzero part of a relation, not all coefficients on both sides of that prime. In the other direction the trials of [The last logarithm][L] must still work after the first passage from a prescribed deficit. In particular an estimate conditional on a typical endpoint cannot simply be divided by the probability of an atypical endpoint.

### 2. The early side

Write $\tau$ for the number of positive divisors and put $U=\tau(m)/2^k$. We have
$$
             \limsup_{x\to\infty}\Pr(U>T)\ll 1/T\qquad(T\ge1).
 \tag{3}
$$
For the prime version use $z_0=k/\log\log x$. By [Critical count, (12)–(13)][C] the normalizing probability is $\asymp d N^{-3/2}$; the probability at count $k-j$ is $O((1+d+j)N^{-3/2})$. Expand $U$ as a product with terms $1+(a-1)/2$ at exponents $a\ge2$. Removing every selected whole power preserves the divisor test. Thus the expected value is bounded by
$$
  O\left(\sum_{\mathcal J}(1+|\mathcal J|)
      \prod_{p\in\mathcal J}\sum_{a\ge2} z_0(a-1)/(2p^a)\right)=O(1),
$$
summing over finite prime sets. For integers use the logarithmic marking of [T, (9)]: after an $o(1)$ total variation change, one marked prime power is removed; the cofactor distribution is dominated by a constant times the prime version at $k-1$. Indeed the normalized inner mass in that formula is bounded by Chebyshev and its average on the conditioned cofactor is bounded below by [T, §3]. A marked exponent above one is negligible there. This proves (3).

With probability $1-o(1)$ there are no future exponents above one, by $\sum_{p>x}O(p^{-2})=o(1)$. At a first violation at prime $p$ write the relation as
$$
                              A+pB=0.
$$
Here $A$ is a signed sum of divisors of the previous product $m'$, and **$A\ne0$**. For $P$ this follows from the previous test after separating the two groups. For $P'$ the single target lies in at most one group, so zero subtotals would require an earlier violation. In either case
$$
      p\mid A,\qquad \#\{A\}\le 3^{\tau(m')},\qquad
                      \tau(m')=U\,2^{\omega(m_s)-1}.
 \tag{4}
$$
This counts $A$ alone; indeed, for $P'$ one could even use $(1+\tau(m'))2^{\tau(m')}$ up to a fixed factor.

If $U\le T$ and $H(s)\le a$, then $\tau(m')\le T2^{a-1}\log p$. Whenever $T2^{a-1}\log 3<1$, the probability of a first violation under these restrictions tends to zero. To check this uniformly over the infinite tail, use windows $(y,y^{1+\eta}]$ starting at $x$, choosing fixed $\eta>0$ with $(1+\eta)T2^{a-1}\log 3<1-\eta$. For any earlier product there are at most $y^{1-\eta}$ patterns in (4) on the indicated count range. Each nonzero A has $O_{T,a,\eta}(1+\log\log y)$ prime divisors above y since $\log|A|\le\log\tau(m')+\omega(m')\log(y^{1+\eta})$ in the squarefree case. With initial powers allowed, add $O_T(\log x)$: the sum of the excess exponents is $O_T(1)$, by $\prod_{b\ge2}((b+1)/2)$ over such exponents being at most T. Conditional on the past before the window, each possible prefix within that window followed by a specified next prime $p$ has probability at most $O(1/y)$ times the probability of the prefix as the **entire** selection in that window. This uses the bounded sum of the prime odds there. Sum over prefixes and windows; $\sum_y(1+\log\log y)y^{-\eta}=o(1)$.

Consequently, for $J\ge1$,
$$
 \limsup_x\Pr(L_-<\infty,\ H(L_-)\le-J)\ll 2^{-J/2},
 \qquad
 \Pr(U=1,\ L_-<\infty,\ H(L_-)\le1/2)=o(1).
 \tag{5}
$$
Use $T=2^{J/2}$ and $T=1$ respectively. The second assertion uses $\log3/\sqrt2<1$. It will give the lower bound in (2).

### 3. A stopped record estimate

We give the main estimate in a labelled walk model. Take a sufficiently large fixed $C_*$, later chosen as in [L], and use
$$
       x_i=\exp(C_*2^i),\qquad I_i=(x_{i-1},x_i]\quad(i\ge1).
$$
For counts $Z_i$ give their positions independent prime labels in $I_i$ proportional to $1/p$, with replacement. Let $S_j=\sum_{i=1}^j(Z_i-1)$ and $S_0=0$. Write $A_j$ for $P'$ on the product of the labels through bin j, even when there are repetitions.

Take independent Poisson counts of common mean $\mu\le1$ up to bin $n$, put $Z_{n+1}=0$, then use independent Poisson counts of mean one. Write
$$
 a_n=(1+n)^{-3/2},\quad
 b\to\infty,\quad b=o(n),\quad \mu=1-(b+O(1))/n,\quad
 J_M=\inf\{j\ge n+1:S_j\ge M\}.
$$
Here $b$ is integral, and $M\ge1$ is a fixed integer when taking limits in $n$. The empty bin will accommodate a cutoff through part of a bin.

**Lemma 1.** For constants $c,C>0$ independent of $M$ and of any fixed bounded shift in $n(1-\mu)-b$,
$$
 \limsup_n\frac{\Pr(S_n=-b,\ A_{J_M-1})}{b a_n}
                                \le C\exp(-cM^{1/4}).
 \tag{6}
$$
The label assertion stops strictly **before** the first high bin.

We recall the walk facts used in the proof. For iid mean-one Poisson counts let $B(k,h)$ denote a strict record of height $h$ at $k$, including $B(0,0)$. For means $1/2\le\mu\le1$, write $\Pr_\mu$ for a homogeneous segment. By [L, (11)–(13), (17)] and [C, §2],
$$
 \begin{split}
 \Pr_\mu(B(k,h),A_k)&\ll a_k\exp(-c h^{1/4}),\\
 \Pr_\mu(\max_{i\le k} S_i\le R,\ S_k=R-t)
                 &\ll(1+R)^3(1+t)a_k \qquad(R,t\ge0).
 \end{split}
 \tag{7}
$$
The first line records a rate already implicit in [L, §5]. To verify it, in that proof take the chunk parameter $u=\lceil h^{3/4}\rceil$ instead of $\lceil\log^6(2+h)\rceil$. The four long-history exclusions there cost $a_k$ times a fixed polynomial in $h$ times respectively $e^{-c h}$, $e^{-c u^{1/3}}$, $2^{-u/2}$ and $e^{-c h}$. The small block-count exception costs $O(a_ke^{-ch})$; the others use $\gg h/(u+1)$ disjoint chunks, losing at most the one containing a designated longest block. Their costs have the same polynomial prefactor times $\exp(-c h/(u+1))$. The trial constants are independent of u by [L, (16)]. This gives (7) at mean one; the likelihood at $S_k=h\ge0$ only decreases on lowering the mean. The second line follows by splitting at the first maximum of height $r\le R$, using $\Pr_\mu(B(i,r))\ll(1+r)^2a_i$ and [C, (6)] for the nonpositive suffix. Use $\sum_i a_i a_{k-i}\ll a_k$.

A strict ascending ladder block is the count word ending at the first strict increase over the starting height. For mean one these blocks are iid, finite almost surely; their heights have an exponential moment. At the end of **any fixed number of blocks** with total length $l$, the reversed height $D_v$ over $v$ steps has
$$
 \Pr(l\ge v,D_v=h)\ll
      \min\{(1+h)^4 a_v,\ (1+h)^2 e^{-c\min(h^2/v,h)}\},\quad v\ge1,
 \tag{8}
$$
by [L, (13)–(16)]. In particular $\mathbb E\sum_{v=0}^l2^{-D_v}\ll1$.

**The first passage segment.** Start after the empty bin at $-b-1$ and let T be the absolute bin index of first reaching a nonnegative height. Conditional on $S_n=-b$ this future piece is independent of the past. For its reversed increments the analogue of (8) holds with one extra factor $1+h$, uniformly in b. Indeed prescribe the last v increments, with sum h, and terminal overshoot $o$. All reversed partial sums are positive and $0\le o<h$. The prefix before this word, measured from its own start, stays at most b and ends at $b+1+o-h$. Split it at its first maximum $r$, between $\max(0,b+1+o-h)$ and b. Summed over its possible times the strict record of height r costs at most one, and the nonpositive remainder summed over its lengths costs $O(h+1)$ by (7). Thus the entire probability, summing over r and o, is $O((1+h)^3)$ times the ordinary probability of the word. Use [L, (11)] on the reversed word, or the ordinary Poisson upper tail, to prove the analogue of (8). It gives
$$
 \mathbb E\sum_{i=n+1}^{T}2^{S_i-S_T}\ll1,\qquad
                          \Pr(S_T>z)\ll e^{-cz}
 \tag{9}
$$
(the latter by the final step). Also $T-n-1\ge b^{5/3}$ with probability $1-o(1)$, by a union bound on Poisson upper deviations through $\lfloor b^{5/3}\rfloor$ steps.

**The past segment.** We shall restrict to the event
$$
             \mathcal B=\{S_n=-b,\ \max_{i\le n} S_i\le R_0\},
             \qquad R_0=\lfloor\epsilon M\rfloor ,
$$
where $\epsilon>0$ will be a sufficiently small constant. In (6) the excluded mass is $O(b a_n e^{-c_\epsilon M^{1/4}})$, by splitting at the first maximum and applying the first line of (7) and its second line with barrier zero. Moreover
$$
 \begin{split}
 \Pr(\mathcal B)&\ll (1+R_0)^4 b a_n,\\
 \mathbb E\left[\mathbf1_{\mathcal B}\sum_{i=0}^n 2^{S_i}\right]
                  &\ll (1+R_0)^4 2^{R_0} b a_n .
 \end{split}
 \tag{10}
$$
For the latter split at position i with $S_i=R_0-t$, apply (7) with barriers $R_0$ and t on the two sides, and sum using $\sum_t(1+t)^4 2^{-t}<\infty$.

Outside a loss $o_M(b a_n)$ on $\mathcal B$, for every $0\le w\le n$,
$$
                     S_n-S_{n-w}\le b+w^{2/3}.                     \tag{11}
$$
Here and below $o_M$ tends to zero after normalization as $n\to\infty$ for fixed M. For $w\le n/2$ split at $n-w$ with the last increment sum h. The first part costs $O_M((1+b+h)a_n)$ for positive h by (7). Multiply by the unrestricted upper tail mass at h in w steps, bounded by $e^{-c\min(h^2/w,h)}$, ignoring $w=0$. The sum over $w\ge1,\ h>b+w^{2/3}$ with weight $1+h$ tends to zero by summability. For $w>n/2$ the unrestricted tail costs $O(n e^{-c n^{1/3}})$.

### 4. Trials above the first passage

Recall the sufficient conditions for a trial from [L, §§2–3]. At a strict record k of height r retain the last k labels so far, discarding the first r. The retained count through $i\le k$ is $\max(0,i+S_i-r)$. Require the following:

1. $S_k-S_{k-v}\le C_0(v+1)^{2/3}$ for $0\le v\le k$.
2. The retained product is squarefree and has property $P$, and satisfies the modular test of [L, §2]. In particular, conditional on the counts in item 1, the cost of failing the modular test **while satisfying the other two conditions of item 2** is $O(e^{-ck})$ under the original label law.
3. There are at most $C_3 2^k$ ordered pairs of distinct retained divisor indices whose logs differ by at most one.

There are fixed $K,L$, $L\ge K$, and $\epsilon_0>0$ such that at a sufficiently late such record, if the next ladder block has word $(0,\ldots,0,L+1)$ of length K, the probability of failure of $P'$ by the end of that block is at least $\epsilon_0$ over its fresh labels. All constants can be chosen as in [L]: first $C_0$ and a reversed occupation constant $C_6$ large, next $C_*$ large and $C_3$ sufficiently large, then the trial parameters. Enlarging $C_0$ in advance for concatenating three segments is harmless.

After T take $m=\lfloor\lambda M\rfloor$ new ascending ladder blocks, with $\lambda$ sufficiently small. By (9) and the exponential block-height moment the probability of reaching height M by their end is $O(e^{-cM})$, given the initial endpoint. Take $\epsilon<\lambda/10$ in (10). On $\mathcal B$, in the last half of the m blocks the endpoints are genuine strict records for the whole walk, of heights at least $\lambda M/3$ for M large.

Put $u=\lceil M^{3/4}\rceil$. Take disjoint consecutive chunks of $u+1$ blocks in this last half, ignoring a remainder. The trial record k is the end of the first u blocks of a chunk. Call a chunk available if its last block is the specified trial word and if, writing U for the total length of the first u blocks, their reversed heights satisfy
$$
        D_v\le C_0(v+1)^{2/3}\quad(0\le v\le U),\qquad
                      \sum_{v=0}^{U-1}2^{-D_v}\le C_6 .
$$
The independent availability indicators each have probability bounded below, by (8) and independence of the last block. Thus except at probability $O(e^{-c M^{1/4}})$ we have $\gg M^{1/4}$ available chunks. This uses the original blocks after T, without a total height or length condition.

Here are details verifying that the earlier history does not spoil these trials. All costs below are relative to $b a_n$, retaining $\mathcal B$ but **not** conditioning on that event. Fixed polynomial factors in M times $e^{-c M^{1/4}}$ are absorbed by decreasing c.

* For any of the first m block endpoints after T the reversed heights back to T obey $D_v\le C_0\max(v,u)^{2/3}/10$ except at cost $O(e^{-cM^{1/4}})$. In fact sum (8) for $v\ge u$ and use the threshold $C_0 u^{2/3}/10$ for smaller v; then use (10) and a union bound over at most m endpoints. The same assertion holds back from T to $n+1$ by §3. Joining these estimates gives item 1 beyond the current chunk: the total length is then at least u. If we go back into the past segment, include also (11) and the empty bin. Since $T-n-1\ge b^{5/3}$ except for a relative $o_M(1)$, the added term b is absorbed. The available chunk itself gives item 1 inside it.
* At each trial r is at least $\lambda M/3$. Since $S_i\le R_0$ through the past, none of the first $\lfloor\lambda M/8\rfloor$ bins has a retained position, for large n. Through any bin i at most i positions are retained. Thus the conditional cost of a repeat or signed relation is at most the sum over $i>\lfloor\lambda M/8\rfloor$ of
$$
              O\big((i^2+3^{2^i})e^{-C_*2^{i-1}}\big).
$$
Indeed an earliest last position in a signed relation has nonvanishing coefficient, as in [L, §5(iv)]. Use also the bound in item 2. Even summed over the m possible endpoints, all these exceptions have cost $O(e^{-cM^{1/4}})+o_M(1)$.

* Write $Q$ for the count in item 3. Given all occupancies, the expected contribution to $2^{-k}Q$ from pairs last differing in bin i is $O(2^{S_i-S_k})$. Indeed if the last differing position is the j-th retained one, there are at most $2^{k+j}$ pairs, and the prime there must be in a specified log interval of length two. It has probability $O(2^{-i})$ by Mertens, even conditional on all earlier labels. Sum geometrically up to $j=i+S_i-S_k$ in an occupied retained bin.

For each available chunk let r now denote the bin index just **before** the chunk. Contributions from $i\le r$ are old. We have $S_k-S_r\ge u$, $S_r\ge \lambda M/3$ and $S_r\ge S_T$. Thus after extracting $2^{-u}$ the total old expectation is bounded by a constant times the integral on $\mathcal B$ of
$$
  2^{-\lambda M/3}\sum_{i\le n}2^{S_i}
          +\sum_{i=n+1}^T2^{S_i-S_T}
          +\sum_{i=T}^r2^{S_i-S_r}.
$$
For a prescribed chunk number use respectively (10), (9), (8), dropping all other conditions for these nonnegative bounds. Consequently, by Markov and summation over the prescribed chunks, the old contribution to $2^{-k}Q$ is at most $C_3/2$ at every available trial except at relative cost $O(e^{-cM^{1/4}})$.

Finally fix counts satisfying the count conditions and availability quota above, **without** imposing label tests. Reveal labels from left to right. At an available trial the expected recent contribution, from $r<i\le k$, conditional on every label through r, is $O(C_6)$ by availability and the last-position estimate. It is at most $C_3/2$ with conditional probability at least $1/2$ on choosing $C_3$ large. Count a modified success if this recent bound holds and either one of items 1–3 fails or the fresh labels in the last block provide the representation in [L]. Determine items 1–3 before seeing those last labels. The conditional probability of a modified success is at least $\epsilon_0/2$, regardless of earlier labels. Hence no modified success costs $\exp(-cM^{1/4})$, to be multiplied by the first line of (10). Outside the exceptions already paid for, every modified success is genuine and occurs before $J_M$, so is incompatible with $A_{J_M-1}$. This proves Lemma 1.

### 5. Crossing with the divisor test still intact

We claim, for integer $J\ge1$,
$$
       \limsup_{x\to\infty}\Pr(\sigma_J<\infty,\ L_+>\sigma_J)
                      \ll \exp(-c J^{1/4}).
 \tag{12}
$$
In either case $L_+=L_{P'}$. First use the critical continuation $\theta=0$.

For the prime initial law use tilt $z_0=k/\log\log x$ before conditioning. For integers, apply the marking in §2, keeping the independent future, to bound by a constant times the corresponding prime calculation at count $k-1$, plus $o(1)$. It is enough that the cofactor with its continuation pass $P'$ through **some** height at least $J-1$, since removing the mark costs one in height and preserves the test. In this version use tilt $(k-1)/\log\log x$ on the initial law. In both versions the normalizer costs $\asymp d a_n$, where
$$
                n=\lfloor N-\log_2 C_*\rfloor .
$$

Drop primes through $x_0$, of which there are at most a fixed number, and the two partial bins $(x_n,x]$, $(x,x_{n+1}]$. Denote the distinct counts in these last two pieces by $j,r$ respectively. Their conditional tails are $O(e^{-c(j+r)})$ as a bound on point probabilities. Indeed both have bounded exponential moments of every fixed order under the unconditioned law, by Mertens. For the past piece, forgetting its test while keeping the inherited test on the preceding prefix costs an extra factor at most $O(1+j)$ after division by the normalizer, by [C, (12)][C]. Hence we may require $j+r\le J/4$, paying $O(e^{-c'J})$. Take J larger than a fixed constant below.

Given the omitted counts under the unconditioned product law, the initial complete bins must end at $S_n=-b$ with $b=d+O_{J,C_*}(1)$, and use mean $\mu=1-(b+O_{J,C_*}(1))/n$ in the comparison below. Insert the empty bin $n+1$. There cannot have been the required future crossing through it, since $d\to\infty$. A crossing anywhere in bin $i\ge n+2$ implies $S_i\ge J/2$ for large J: the endpoint includes all primes up to the crossing except the omissions just listed, and $\log_2\log p\ge i-1+\log_2 C_*$ there. With $M=\lfloor J/2\rfloor$, we need $A_{J_M-1}$ in the retained bins. We deliberately do not require survival to the **end** of the crossing bin.

For clarity, the comparison with Lemma 1 does not lose the small endpoint probability. Retain only radicals and randomly order each bin. As in [C, (11)–(12)][C], on distinct labels the density relative to the model in §3 with $\mu=\delta$ times the initial tilt, then mean one in the complete future bins, is at most
$$
                     C e^W,\qquad W=\sum_i C'2^{-i}Z_i.
$$
The constants are uniform for finite truncations. Indeed each bin reciprocal mass is $\delta+O_{C_*}(2^{-i})$, and replacing prime odds $z/p$ by $z/(p-1)$ when powers are allowed adds at most this order of log error per label. The local normalizer ratios have summable log errors. Use finite truncations requiring $J_M$ within them and then increase the cutoff; for upper bounds drop distinctness in the labelled model. There
$$
              \mathbb E[e^{2W};\,S_n=-b,A_n]\ll (1+b)a_n .
$$
The future exponential moment is bounded. For the past expand each exponential as $(1+(e^{2C'2^{-i}}-1))^{Z_i}$ and delete the marked positions. The residual product still passes $P'$, its endpoint decreases by the number deleted, and the new masses are Poisson factorial weights with bounded sum of parameters. Use [C, (10)][C] with that larger deficit. Cauchy–Schwarz with (6) now costs $O(b a_n e^{-c M^{1/4}})$ in limsup, decreasing c. Sum over the omitted counts with their original probabilities and divide by the normalizer. For each fixed J there are finitely many retained possibilities and $b/d\to1$ for all of them. This gives (12) at criticality.

For the stated continuation, at each fixed possible crossing prime the log likelihood of the future up to that prime relative to criticality is
$$
             K\log(1+\theta/d)-(\theta/d)\sigma_J+O_\theta(1/\log x),
$$
where K counts new distinct primes. The error is uniform even on the infinite time axis by [Mertens, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3) and $\sum_{p>x}p^{-2}\ll1/x$. At the crossing $d+J\le K-\sigma_J<d+J+1$, since a jump has size one. Thus the log likelihood is bounded above by $O_\theta(1+J/d)$ by $\log(1+t)\le t$. Both crossing and survival through that prime are known by then. Sum over the possible crossing primes and take the limsup for each fixed J. This proves (12), locally uniformly in $\theta$.

### 6. The time tail

After any finite stopping prime in the continuation, the counts on any fixed list of fresh intervals on our time axis tend to rate-one Poisson counts, uniformly in the starting prime and independently of its history. Here the intervals are disjoint, contained in a bounded window, and their endpoints may be specified from the history. This is the ordinary Poisson approximation with error $O(\sum_{p>x}p^{-2})$ and the same Mertens estimate as in §5, with rate factor $1+\theta/d\to1$.

In particular, the conditional probability of failing to gain height a above the present value within v more time units has uniform limsup
$$
                    \ll \frac{(1+a)^3}{\sqrt{1+v}}
                \qquad(a,v\ge0\text{ fixed}).
 \tag{13}
$$
Test only the next $\lfloor v\rfloor$ integer times, with walk barrier $\lceil a\rceil$. Split the limiting Poisson walk at its first maximum up to that time. The record at i costs $O((1+\lceil a\rceil)^3 a_i)$ summed over heights by §3, and the nonpositive suffix of length j costs $O((1+j)^{-1/2})$ by [C, (6)][C]. Their convolution gives (13). At barrier zero, remaining nonpositive for j steps actually has probability $\asymp(1+j)^{-1/2}$ by the expectation formula there and the Poisson central limit theorem.

If $R>u$, either $L_-<\infty$ and $\sigma>L_-+u/2$, or $\sigma<\infty$ and $L_+>\sigma+u/2$. In the first case group $-H(L_-)$ into intervals $[j,j+1)$, $j\ge0$, as the count has not yet caught up. Use (5) and, conditionally, (13) with $a=j+1$. First truncate at fixed J, bounding the discarded tail by (5), then take the limsup and send J to infinity. This costs $O(u^{-1/2})$.

For the second case let $w_j=6/(\pi^2(j+1)^2)$ for $j\ge0$. For any fixed positive integer J, either $\sigma_J<\infty$ and $L_+>\sigma_J$, or there is some $0\le j<J$ with
$$
          \sigma_j<\infty,\qquad L_+>\sigma_j,\qquad
                         \sigma_{j+1}>\sigma_j+u w_j/2 .
$$
Indeed otherwise one reaches $\sigma_J$ with survival by adding the bounds on successive increments. The first two tests in the display are known at $\sigma_j$. It is enough to gain one more unit of height to hit the next threshold. By (12) and (13), the total limsup is therefore bounded by
$$
     C e^{-cJ^{1/4}}+\frac{C}{\sqrt u}
                           \sum_{j=0}^{J-1}(1+j)e^{-c j^{1/4}}.
$$
Send J to infinity. This proves the upper bound including mixed finiteness.

For the lower bound the initial event $U=1$ has probability bounded below. This is immediate in the squarefree conventions. In the unrestricted prime case take the ratio of the squarefree and unrestricted unnormalized masses: their Euler product normalizers have ratio tending to
$\prod_p(1+z_*/p)/(1+z_* /(p-1))>0$, and the probabilities at the prescribed endpoint with survival are comparable by [C, §4][C]. In the integer case use the corresponding comparison from [C, (17)][C].

Independently, $\sigma_{-2}$ is finite with probability bounded below: already $H(d^2)/d$ tends to a normal of mean $\theta-1$ and variance one by [T, (12)][T]. Write $H(\sigma_{-2})=-v$, $1<v\le2$. Require the next three distinct primes selected to arrive, in time measured from this stopping prime, in the interval
$$
                           [2.55-v,\ 2.65-v].
$$
This costs a probability bounded away from zero uniformly in v by the fresh Poisson comparison; require none before the interval and at least three in it. The event is determined by the third arrival on success. Before that arrival the height stays negative, and at the arrival it is in $[0.35,0.45]$. This is precisely $\sigma$.

Now require no new primes in the next two time units. Starting then, require at most j new primes through each integer time $j=1,\ldots,\lceil u\rceil$ relative to that new origin. For fixed u this fresh event has limiting probability $\gg u^{-1/2}$ by the zero-barrier estimate above. Between consecutive integer times the upper bound on height incurs at most one extra unit, absorbed by the two empty units. Thus $H(s)\le1/2$ throughout $0\le s\le\sigma+u$. By (5), apart from probability $o(1)$ no retained violation has occurred by then. Mixed finiteness has vanishing probability by the upper bound, so we may also require $L_+<\infty$. This proves (2).

For each retained error use zero on joint infinities and infinity on mixed finiteness. For any subsequential weak limit the open upper tails and closed lower tails inherit the respective bounds by the Portmanteau theorem. Changing u to $2u$ if needed to avoid atoms, tail integration gives the moment statements.

[C]: the-critical-prime-count-for-divisor-sums.md
[L]: the-last-logarithm-for-one-divisor.md
[T]: the-three-scales-of-a-critical-integer.md
