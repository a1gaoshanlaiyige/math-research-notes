# The factor two in noisy residue decoding
## Upper and lower envelopes without a continuity assumption on the interval sieve

> **导读**　带噪自粗筛记录恢复所有小素数剩余时，长度以 Banks–Ford–Tao 的极端筛逆函数度量。上下界在函数内的常数同趋于 2；不假设逆函数连续，不把包络写成无条件等价式。本文为研究稿，未经同行评议。

### 1. The scale inside the inverse function

Let $I_d(t)$ test $t\not\equiv d\bmod q$ for every prime $q\le d$. Use

```math
\begin{split}
 L(n)&=\sum_{1\le d<n}I_d(n)/d,\qquad
 R(\xi)=\lim_{D\to\infty}\sum_{1\le d\le D}\frac{I_d(\xi)-V(d)}d,\qquad
 V(d)=\prod_{q\le d}(1-1/q).
 \end{split}
```

Here $\xi$ consists of independent uniform residues at the primes, primes are denoted by p or q, and the limit is in $L^2$. Count H increments, or $H+1$ levels, at times 0 through H starting at n or $\xi$. The target is the list of starting residues at all $p\le Y$. Robust success means correctness for every input within the prescribed sup distance of the record. Probability bounds for arbitrary decoders are understood for measurable sets of robustly decoded points.

Use the [Banks–Ford–Tao interval sieve][B]. Let $W_y$ be the minimum number of survivors in $\{0,\ldots,y\}$ on deleting a residue class at each prime up to $w=(y/\log y)^{1/2}$, and $g(v)=\max\{y:W_y\log y\le v\}$, over integers $y\ge3$ for v large. Write $l=\log Y$; $\log_j$ denotes the j-fold iterated logarithm.

**Theorem.** Fix $0<\varepsilon<1$. In the stationary experiment with input R:

* If $H\ge Y g((2+\varepsilon)l^2)$, a deterministic decoder succeeds robustly with probability $1-o(1)$ at error $1/(50Y)$ per increment, hence also at $1/(100Y)$ per level with arbitrary common offset.
* If $H\le Y g((2-\varepsilon)l^2)$, every decoder succeeds robustly with probability $o(1)$, even at error $\alpha/Y$ per level for any fixed $\alpha>0$, without any unknown offset.

Both results hold for the integer experiment with input L, n uniform on the integers in $(N,2N]$, if $Y^2l^2=O(\log N)$. For the upper bound alone $\log Y\le c_\varepsilon\sqrt{\log N}$ suffices with a small positive fixed constant. All limits are as Y tends to infinity. The lower assertion remains true with the same side information as in [Invisible swaps][I], namely the starting residues outside $(Y/2,Y]$ up to Y, or even all primes outside that band in the stationary case.

The factor 2 is **inside** g. For example if the regularity asked for in [Banks–Ford–Tao, §1.7(2)][Open] holds, the least record length for robust success with probability at least $1/2$ at level error $1/(100Y)$ is asymptotic to $Yg(2l^2)$ in the common ranges above. This follows by taking $\varepsilon$ slowly to zero. No such regularity is assumed or asserted here. The noise scale and the use of L rather than the optimized packing matter.

The earlier constant-factor bounds in [Decoding prime residues][D] and [Invisible swaps][I] are used below. For the upper envelope we reverse the test: only the **true** residue needs a supply of potential jumps. Rival residues cannot imitate many cancellations at distinct times without using many different larger primes. For the lower envelope we first find individual invisible tracks and only then pair them, so the probability cost is not squared.

For either sign take $y=g((2\pm\varepsilon)l^2)$. Recall from [D, (1)–(2)][D] that

```math
W_y\log y=(2\pm\varepsilon)l^2+O(\log l),\quad
 l^2\ll y\ll l^2\log_2Y/\log_3Y,\quad \log y\sim 2\log l,\quad
        w=o(l),\qquad w'=y^8=Y^{o(1)}.                            \tag{1}
```

Constants may depend on the fixed parameters. We use [Banks–Ford–Tao, Corollary 6.2][Cor] throughout with $x=\exp\sqrt{W_y\log y}$, satisfying their [condition (5.2)][Hyp]. Given any sieve classes through w leaving m positions, independent uniform classes through $w'$ leave $(1/16+o(1))m$ except with probability $O(x^{-100})$. The error bound and the little-oh are uniform in the early classes.

### 2. True jumps

Here take the plus sign in (1). By [D, Theorem 1][D], the primes up to $\sqrt Y$ can already be decoded at the stated resolution with probability tending to one; the required length is $o(Y)$. For the subsequent argument use the correct earlier residues at each step and bound the probability that any such step fails. Induction then proves simultaneous correctness; we do not condition on earlier decoding being successful.

At each prime $\sqrt Y<p\le Y$, try every starting residue. For each candidate take the first y positive times for which the current value t would be zero modulo p. Thus these times are $j=j_0+ip,\ 0\le i<y,\ 1\le j_0\le p$. Here $t=\xi+j$ or $n+j$. At a selected time call the test **eligible** if

```math
I_{p-1}(t-1)=1 .
```

It depends only on the earlier residues, since it tests $t\not\equiv p\bmod q$ for $q<p$. First apply these requirements just through w. They each exclude one class of i. If m times remain then $m\ge W_y-1$, since only the last index of the interval $[0,y]$ was omitted. Put

```math
\tau=(W_y-1)/m,\qquad k=\left\lceil500 l/\log l\right\rceil .
```

Write T for the number of eligible times after applying **all** the earlier tests. Accept the candidate precisely when $\tau T\ge k$ and at all its eligible times the observed residual after subtracting the earlier increments is at most $1/(24p)$. Keep a unique accepted candidate, or declare failure.

Indeed the noiseless residual is [D, (3)][D]

```math
\frac{I_p(t)}p-\sum_{d\ge p}\frac{I_d(t-1)}{d(d+1)}
   -\sum_{\substack{q>p\\t\equiv0\bmod q}}\frac{I_{q-1}(t-1)}q ,   \tag{2}
```

with the integer endpoint convention of that paper. For the true candidate the residual is nonpositive, so only the size of T can cause failure. For a false candidate every eligible time has $I_p(t)=1$. The middle sum is at most $5/(6p)$ by parity. Uniformly over the times used, the tail from $q>Z=Y^{10}$ in (2) is at most $1/(100Y)$ with probability tending to one, by [D, §3][D]. Thus on this event any accepted false candidate must at every eligible time have

```math
\sum_{\substack{p<q\le Z\\ t\equiv0\bmod q}}
                       \frac p q\ \ge\ \frac1{12}.                \tag{3}
```

Here $1-5/6-1/50-1/100-1/24>1/12$.

Condition on the true residue modulo p and on the early residues through w. Start with independent remaining residues. For the true track, after the extra exclusions through $w'$ we have at least $(1/16-o(1))m$ times still present, except with probability $O(x^{-100})$; the possible loss of the endpoint is absorbed since $m\to\infty$. All subsequent primes remove at most one time each. Put $\lambda=\tfrac12\log_3Y,\ a=\tau(1-e^{-\lambda})$. The backwards estimate of [D, §4][D], with marking probability a, gives

```math
\begin{split}
 \Pr(\tau T<k)&\le e^{\lambda k}\mathbb E(1-a)^T,\\
 \mathbb E(1-a)^T
 &\le O(x^{-100})+
     \exp\left\{-(1/16-o(1))\, m a\frac{V(p-1)}{V(w')}\right\}.
 \end{split}                                                       \tag{4}
```

The first inequality uses $e^{-\lambda\tau}\le 1-a$. Since
$V(p-1)/V(w')=(1+o(1))8\log y/\log p$, the positive magnitude of the exponent is at least
$(1+\varepsilon/2-o(1))l$ by (1). Also $\lambda k=o(l)$. Thus the true-track failure bound sums to $o(1)$ over p.

For integers the second line of (4) holds with an added $O(Y^{-4})$. To be explicit, the progression after the conditioning has length at least $N^{.9}$, since $w=o(l)$. For T the factorial moments times $a^i$ in the independent case are at most $(C l)^i/i!$: ignore the tests up to $w'$ after w, and use
$(1-i/q)\le(1-1/q)^i$ for the i distinct indices at each $q>w'$, together with $m a\le W_y$. The uniform sieve [A moving center, (5)][M] through $p-1$ compares moments in the progression with relative error $O(\exp(-c\log N/l))$ and absolute error $O(N^{-.45}\binom mi)$ for $i\le C'l$. Use an even Bonferroni cutoff within two of $C'l$, for a sufficiently large fixed $C'$, on the absence of an a-marked eligible position. The last independent moment is $O(Y^{-5})$, and the sum of comparison errors is $O(Y^{-5})$ on choosing $c_\varepsilon$ small, exactly as in [D, §5][D]. This proves the needed upper bound.

### 3. False jumps

Keep the early conditioning of §2, now on a fixed false track. Let $\mathcal K$ consist of k of its m early times. The requirements (3) there imply

```math
\sum_{p<q\le Z}\frac p q\,
             1_{\{q\ \mathrm{hits\ one\ of\ the\ k\ times}\}}
                         \ge k/12 .
```

In this sum a hit means $t\equiv0\bmod q$; a prime q cannot hit two times because their nonzero difference is divisible by p with quotient smaller than $y<p<q$. Take $d=\lfloor k/24\rfloor$. The sum of products of these summands over ordered d-tuples of distinct primes is at least $(k/24)^d$: even after removing any $d-1$ summands the remaining total is at least $k/24$.

For a fixed tuple of such primes the conditional probability that all hit, and every member of $\mathcal K$ is eligible, is at most

```math
\ll\left(\prod_{i=1}^d\frac{k}{q_i}\right)
             \left[\left(\frac{V(p-1)}{V(w')}\right)^k+N^{-1/3}\right],
                                                                      \tag{5}
```

omitting the last term for the independent case. Indeed in the latter case ignore the sieve from w to $w'$, and then use the distinct indices as in §2. For integers fix one of the k hit classes at each $q_i$. The progression has been refined by a factor at most $Z^d=\exp(O(l^2/\log l))=N^{o(1)}$, so its length is still at least $N^{.8}$, and the probability cost of the refinement is at most twice the reciprocal of its index. Its step is invertible modulo all primes in $(w',p)$. Thus [M, (5)][M] applied to the k tests there yields (5), after allowing all $k^d$ choices. This is why a separate long-modulus equidistribution theorem is not necessary.

If $\tau T\ge k$, then $\tau^k\binom{T}{k}\ge1$. Sum (5) over tuples weighted by $\prod p/q_i$, divide by $(k/24)^d$, and then sum over $\mathcal K$ with weight $\tau^k$. Thus the probability of having $\tau T\ge k$ and (3) at all eligible times is

```math
\ll
   \left[\frac{(C l)^k}{k!}+ N^{-1/3}y^k\right]
                 \left(C\sum_{q>p}p/q^2\right)^d
             \le Y^{-5}                                             \tag{6}
```

for large Y, again omitting the integer error when appropriate. Here
$\sum_{q>p} p/q^2\ll 1/\log p\ll 1/l$ by the elementary prime upper bound. The first factorial expression is $\exp(o(l))$, and the log of the last factor is at most $-(500/24-o(1))l$. This proves (6). Fewer than $Y^2$ false tracks need testing. Together with (4) and the uniform tail event this proves the upper envelope.

### 4. Extending the interval a little for the lower bound

Now use the minus sign in (1), $H=\lfloor Yy\rfloor$, and the finite record

```math
S_t=\sum_{1\le d\le J+t} I_d(\xi+t)/d,\quad
         J=\lfloor c_1 Y^2l^2\rfloor,\qquad 0\le t\le H,            \tag{7}
```

with any fixed $c_1>0$. We will prove the lower bound here first. The index $j=d-t$ of a test is common to all shifts, with exclusion $\xi_q\equiv j\bmod q$ whenever $q\le j+t$.

Write

```math
h=l^{-3/2},\qquad K=\lceil h y\rceil,\qquad P=\prod_{q\le w}q.
```

Use primes $p\in((1-h)Y,Y]$; there are $\sim hY/l$ such primes by the [prime number theorem with exponential remainder][PNT]. Fix all residues through w. Having chosen classes $a_q\bmod q$ attaining $W_y$, take all $1\le r<p$ with

```math
r\equiv \xi_q-p(a_q-y)\bmod q\qquad(q\le w).
```

There are $\asymp p/P$ choices, with $P=Y^{o(1)}$. Each r gives the **single** track

```math
j=r+kp,\qquad -y-3K\le k\le K .                    \tag{8}
```

The interval $-y\le k\le0$ has exactly $W_y$ survivors through w. The extra ends add at most $4K=o(W_y)$, by (1). Every lower index $k<-y-3K$ is irrelevant since $H/p\le y+2K$ and hence $j+t<p$. The shorter positive end $K\gg l^{1/2}$ will suffice for the tail estimate.

Expose residues next through $w'$, then through $B=\exp(\sqrt l)$. Write $\mathcal N$ for the surviving positions on (8), $M=\#\mathcal N$. For any fixed small $\beta>0$, uniformly for p and r and the initial classes through w, with probability $1-o(1)$ we have

```math
M\le (1+\beta)\frac{W_y}{16}\frac{V(B)}{V(w')}.
                                                                      \tag{9}
```

For the main interval use Corollary 6.2 as in §1. At most $4K=o(W_y)$ positions need to be added at $w'$. Thereafter the conditional number surviving has mean the current count times $V(B)/V(w')$ and variance at most its mean: distinct positions have distinct residues at each of these primes and their survival indicators are nonpositively correlated. The comparison mean $(W_y/16)V(B)/V(w')\asymp l^{3/2}$ tends to infinity, proving (9). Call a track satisfying it good. Markov's inequality twice shows that, with probability tending to one, for all but a vanishing fraction of the primes in the band at least half of the tracks are good.

### 5. Empty tracks at the full exponential rate

Let $\mathcal Q$ be the primes in $(B,Y/2]$, and put

```math
\theta=\prod_{q\in\mathcal Q}(1-1/q)
                            =(1+o(1))l^{-1/2}.
```

Fix the residues through B and a good track. Require that each of the M positions of $\mathcal N$ be hit by **at least one** prime of $\mathcal Q$, and write $\pi$ for the conditional probability. We claim, uniformly in the choices,

```math
\pi=(1+o(1))(1-\theta)^M,\qquad
 \Pr(\text{both empty})\le(1+o(1))(1-\theta)^{M+M'}                \tag{10}
```

for any two different good tracks at the same p. Here empty means that no position survives. The smallness of $\pi$ makes an additive error estimate inadequate.

For one track every q in $\mathcal Q$ sees distinct residues; its choices are none with probability $1-M/q$ and each one of the positions with probability $1/q$. The backwards induction of [D, §4][D] with unit marking probability gives the upper bound. For the lower bound temporarily use independent Bernoulli hits of probability $1/q$ on each position at q. In this comparison model every position is hit somewhere with probability $1-\theta$, independently. Given this occurs for all positions, the probability of any multiple hit by one q is at most

```math
\sum_{\mathcal Q}\binom M2/(q^2(1-\theta)^2)
                                       =O(M^2/B)=o(1),
```

since conditioning separates by position. On an outcome with no such collision the likelihood ratio of the true model to this comparison model is at least $1-o(1)$: for single hits the ratio is $(1-1/q)^{1-M}\ge1$, and for no hit it is $(1-M/q)/(1-1/q)^M\ge1-O(M^2/q^2)$. Multiply over q. This proves the first estimate.

For two tracks exclude temporarily those primes in $\mathcal Q$ with a coincidence of positions across tracks modulo q. There are $O(MM'l)$ such primes: the corresponding integer differences are nonzero by reduction modulo p and are $O(Y^2)$. Expose these exceptional primes first. If b of them hit anything, at most $2b$ positions have been hit. On all remaining primes use the single-track upper bound on the combined set: distinctness at each such prime is all that argument needs. The no-hit probability at one position with the remaining primes is at least $\theta$. Thus the conditional upper bound is at most

```math
(1-\theta)^{M+M'}(1-\theta)^{-2b}.
```

The independent exceptional primes hit anything with probabilities at most $(M+M')/B$. By (9) and $B=\exp(\sqrt l)$, the mean of the last factor is $1+o(1)$. This proves (10).

It follows from (9) and Mertens' product estimate that

```math
M\theta\le(1+\beta)(1-\varepsilon/2+o(1))l .
```

Take $\beta=\varepsilon/16$. Since $M\theta^2=o(l)$, (10) gives $\pi\ge s_0=Y^{-1+\varepsilon/4}$ for large Y. Independently thin the empty event of each good track to probability $s_0$, conditional on the exposures through B, by another coin of probability $s_0/\pi$. Call the retained tracks successful. At each p with at least half its tracks good, we have
$\gg s_0 p/P$ successes with probability $1-o(1)$ conditionally. Indeed the mean is $\gg s_0 p/P\to\infty$, and (10) bounds off-diagonal joint probabilities above by $(1+o(1))s_0^2$. This is enough by the second moment inequality. Hence with probability tending to one these success counts hold at all but a vanishing proportion of the band.

Only now pair the successful tracks at each p in a fixed order, discarding at most one. As in [I, §3][I], call p active when $\xi_p$ belongs to one of the pairs. The pairs depend only on the independent randomizers and the residues up to $Y/2$. Thus with probability tending to one the number of active primes is

```math
\gg s_0 hY/(P l)\to\infty .           \tag{11}
```

The toggles to the paired residues preserve the law and commute.

### 6. Far coordinates after first-hit conditioning

All positions of a successful track (8) are already hit by a smaller prime. Thus the change in (7) on swapping two paired residues at p is up to sign the difference of

```math
D_t(r)=\sum_{\substack{k>K\\j=r+kp\le J}}
      \frac{1_{\{\xi_q\not\equiv j\bmod q\
                         \text{for all primes }q\le j+t,\ q\ne p\}}}{j+t}.
```

Since pairing was done after seeing the successes, compare every r to a **common deterministic reference given the early classes**, not to its random partner. Take $d_p$ to be the unforced conditional mean of $D_0$ given the residues through w for the first candidate r. We have uniformly for each candidate

```math
\mathbb E\left(\max_{0\le t\le H}|D_t(r)-d_p|
                                   \ \middle|\ \xi_{\le w}\right)=o(1/p).
                                                                      \tag{12}
```

Indeed the unforced means at time zero differ by $O(1/(p K))$ by telescoping, since the early indicators agree across the candidates. The variance bound of [I, §4][I] at time zero is

```math
\ll \frac1{p^2}\left(\frac1K+
                    \frac{(\log w)^2(\log J)^2}{l^2 w}\right).
```

For clarity, the off-diagonal cost there comes from summing the product
$\prod_{q>w,\ q\mid (i-k)}(1-1/q)^{-1}-1$ against $1/(ik)$ for $i>k>K$; the product minus one has partial sums $\ll x/w$ in the difference through x. Both estimates apply without any conditions on how a candidate will be paired. For the expected decrease in t of this nonincreasing sum, the previous coarse bound involving $H/(pK)$ needs modification. Drop the early indicators from the nonnegative expected differences and telescope the decreasing weights $V(j)/((1-1/p)V(w)j)$ over steps $\lceil H/p\rceil$. The cost is at most

```math
\ll\frac{\log w}{p l}
                 \sum_{K<k\le K+\lceil H/p\rceil}\frac1k
        \ll\frac{\log w}{p l}\log(2+y/K)=o(1/p).
```

This proves (12).

Given the residues through B and goodness, force the track to be empty by conditioning on its list of **first** hits, in increasing prime order in $\mathcal Q$. Sample that list with its true distribution conditional on emptiness, independently of the original residues beyond B. The M assigned primes must be changed to prescribed residues. At any other q the only constraint is to miss those positions whose first hits come later. These constraints factor over q because the list is now fixed. As in [I, §5][I], keep any old allowable value at such a q, and otherwise resample uniformly on the allowed classes. The expected number of these additional changes is at most $M\sum_{\mathcal Q}1/q\ll M\log l$.

A residue hitting any one of the M positions can meet that **same** track again beyond K only at $k>l^4$, since $q>B$ and the indexing span in (8) is $O(l^3)$. This bounds the far weight it affects by $O((l^{-4}+(\log J)/B)/p)$. For a uniform value or one uniform off at most M specified classes the expected weight is $O((\log J)/(p B))$. Apply the two bounds to the forced and old values respectively at assignments, and in reverse order at other changes. These costs are uniform over t by domination by the weights $1/(pk)$, and total $o(1/p)$, since $M\ll l^{3/2}$. No separation from the future partner is needed.

Multiplying by $s_0$ on good tracks and averaging as in [I, (10)][I], we therefore get

```math
\mathbb E\left(1_{\{r\ \mathrm{successful}\}}
         \max_{0\le t\le H}|D_t(r)-d_p|\ \middle|\ \xi_{\le w}\right)
                              =s_0\,o(1/p).                        \tag{13}
```

Here dropping goodness for the unforced nonnegative expression permits the use of (12). No condition was put on any other success. For fixed $\gamma>0$, any pair with record difference larger than $\gamma/Y$ has one member exceeding $\gamma/(2Y)$ in (13). Sum the resulting probability bounds over individual tracks, multiplying by $2/p$ for activation of their pairs; this is allowed because $D_t(r)$ excludes p. The expected number of bad active edges is $o(s_0 hY/(P l))$.

Now [I, §5][I] applies directly. A fixed number b of uniformly marked distinct active primes gives an invariant cube of toggles. By (11)–(13) and invariance, with probability $1-o(1)$ all its edges change the record by at most $\gamma/Y$. Take $\gamma=\alpha/(3b)$, giving overlapping error balls even at half the stated radius. The $2^b$ different lists give success probability at most $2^{-b}+o(1)$; then let b tend to infinity. Finally [I, §6][I] transfers from (7) to the two true records, using $Y^2\log J/J=o(1)$ and $YH/(J\log J)=o(1)$, both still valid by (1). For the integer case choose $c_1$ there small enough for the stated range. This proves the lower envelope. $\square$

[B]: https://arxiv.org/pdf/1908.08613v3#page=5
[Open]: https://arxiv.org/pdf/1908.08613v3#page=8
[Cor]: https://arxiv.org/pdf/1908.08613v3#page=30
[Hyp]: https://arxiv.org/pdf/1908.08613v3#page=24
[D]: decoding-prime-residues-from-rough-increments.md
[I]: invisible-swaps-in-a-self-rough-record.md
[M]: a-moving-center-for-the-self-rough-sum.md
[PNT]: https://arxiv.org/pdf/2206.12557v2#page=1
