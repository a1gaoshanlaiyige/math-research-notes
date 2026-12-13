# The three scales of a critical integer
## A prime-factor bridge, a Poisson–Dirichlet partition and the time of the next divisor-sum failure

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** 指定不同素因子个数，选一个还没有约数和碰撞的整数。从小到大读它的素因子，可以同时看到三个极限：小素数的生存条件改变了，沿途的计数曲线变成正桥，而最大的素因子仍按泊松–狄利克雷律分割总长度。三者相互独立。更意外的是，若继续按临界强度加入新素数，原本强弱不同的两道禁令会在同一个布朗首达时刻失效。这里的“同一个”指归一化后的联合极限，不指同一个触发素数。本文既处理通常整数，也处理无方和奇无方整数。

### 1. Statements

An integer has property $P$ if all subset sums of its positive divisors are distinct. It has property $P'$ if no divisor is a sum of distinct other divisors. Thus $P$ implies $P'$. Take $E=P$ or $P'$ and work throughout in any one of three sets $\mathcal D$: the positive integers, the squarefree integers, or the odd squarefree integers. Put
$$
 \delta=\log 2,\qquad z_*=\delta^{-1},\qquad
 N=\log_2\log x,\qquad d=N-k,\qquad d\to\infty,\quad d=o(N).
 \tag{1}
$$
Here $\log$ is natural, $k$ is an integer and $\omega$ counts distinct primes. Choose $m$ uniformly in
$$
                \{m\in\mathcal D:m\le x,\ \omega(m)=k,\ E(m)\}.
$$
By [Critical count, Theorem 1][C] the fraction passing the test on this count slice is asymptotic to $c_E d/N$, where $0<c_P<c_{P'}$ depend on $\mathcal D$.

We use an auxiliary independent-prime law $\mathbb P_z$. At each prime independently give exponent zero weight 1 and each positive exponent $a$ allowed by $\mathcal D$ weight $z/p^a$, normalizing locally. Let $M_x$ be the product through $x$ under this law. Under the **prime version** of our sampling rule take $m=M_x$ conditional on $\omega(M_x)=k$ and $E(M_x)$, with no constraint on the size of the product. This conditional law is independent of $z>0$.

Write $m_{\le u}$ for the part at primes at most $u$, $v_p(m)$ for the exponent, and consider
$$
 \begin{split}
  \mathbf a_x&=(v_p(m):p\text{ prime}),\\
  D_x(t)&=\frac{tN-\omega(m_{\le \exp((\log x)^t)})}{\sqrt N},
                         \qquad 0\le t\le1,\\
  \mathbf L_x&=\left(\frac{\log p}{\log x}:\ p\mid m,\
                      \text{repeated }v_p(m)\text{ times}\right)^\downarrow .
 \end{split}
 \tag{2}
$$
The arrow ranks in decreasing order and pads by zeros. Use the product of the discrete topologies for exponents, Skorokhod $J_1$ for paths, and $\ell^1$ for ranked masses. All path limits are continuous.

**Theorem 1 (separation).** If $d/\sqrt N\to s\in[0,\infty)$, the four random objects
$$
                  (\mathbf a_x,\ D_x,\ \mathbf L_x,\ m/x)
$$
converge jointly to independent limits as follows.

1. The exponent law is $\nu_E$, the limit as $z\uparrow z_*$ of $\mathbb P_z$ conditioned on $E(M_y)$ for every $y$. It is supported on sequences passing every finite test.
2. The path is the unit-time Brownian bridge from 0 to $s$ conditioned to be nonnegative, in the entrance-law sense of [Caravenna–Chaumont, Theorem 2.4](https://arxiv.org/pdf/1204.6148#page=4). For $s=0$ it is the normalized Brownian excursion.
3. The ranked masses have law $\operatorname{PD}(z_*)$: break a unit stick repeatedly by independent $\operatorname{Beta}(1,z_*)$ fractions of the remainder and rank the pieces.
4. The last variable is uniform on $[0,1]$.

If instead $d/\sqrt N\to\infty$, replace the path by $D_x(t)-td/\sqrt N$. Its limit is the ordinary Brownian bridge from 0 to 0, and the other assertions are unchanged.

For the prime version omit $m/x$ and replace the ranked limit by the ranked points of a Poisson process on $(0,1]$ of intensity $z_*\,du/u$, **without** fixing their sum.

Under $P'$ conditioning one may include the first prime through which $P$ fails, taking the value $\infty$ if none exists. It converges jointly, even with the value $\infty$ isolated, to this test on the limiting exponent sequence. In particular
$$
     \nu_{P'}(P\text{ holds forever})=c_P/c_{P'},\qquad
     \nu_{P'}(\,\cdot\mid P\text{ holds forever})=\nu_P .             \tag{3}
$$
Only the first of the three scales distinguishes the two conditioning rules.

Without either divisor test the unusual-count Poisson–Dirichlet limit for distinct prime factors of ordinary integers is [Arratia–Kochman–Miller, Theorem 4](https://arxiv.org/pdf/1401.1555#page=23). Here a vanishing fraction of the slice remains. The change of measure and joint assertions below do not follow by conditioning a weak limit on a null event.

**Theorem 2 (the next failure).** Starting with either sampling rule of Theorem 1, append independent exponents at primes $p>x$, of law $\mathbb P_{z'}$ there, where
$$
       z'=z_*(1+\theta/d),\qquad
       x(t)=\exp((\log x)2^{t d^2}),\qquad
       m(t)=m\prod_{x<p\le x(t)}p^{a_p},\qquad \theta\in\mathbb R.
$$
Let $T_F$ be the first time at which $F(m(t))$ fails, with $\inf\varnothing=\infty$. For $E=P$ one has joint convergence
$$
    \left(\frac{N+t d^2-\omega(m(t))}{d},\,T_P,\,T_{P'}\right)
       \Longrightarrow
       \big(1+B(t)-\theta t,\ \tau,\ \tau\big),
 \qquad
       \tau=\inf\{t\ge0:1+B(t)-\theta t=0\}.                           \tag{4}
$$
Here $B$ is standard Brownian motion independent of all limits in Theorem 1. For $E=P'$ keep only $T_{P'}$. Use paths on compact intervals and times in $[0,\infty]$. The assertions hold for $\theta$ tending to any fixed value. In addition, for each clock retained,
$$
              \Pr(T_F=\infty)\longrightarrow(1-e^{2\theta})_+.          \tag{5}
$$
This is a statement about prime **extensions** of the sampled integer, not re-sampling an integer at the later bound.

**Corollary 3.** Replace the exact count rule by weighting integers through $x$ by $z^{\omega(m)}$, or using the prime version at $z$, in each case conditioning on $E$, where $z=z_*(1+\lambda/\sqrt N)$. Mix the finite-$s$ conclusion of Theorem 1 with the density
$$
              \frac{s\phi(s+\lambda)}
                   {\int_0^\infty r\phi(r+\lambda)\,dr},\qquad s>0,
 \qquad \phi(u)=(2\pi)^{-1/2}e^{-u^2/2}.                              \tag{6}
$$
On appending at $z'=z_*(1+\theta/\sqrt N)$, run the future clock at $x(t)=\exp((\log x)2^{tN})$ and scale the future deficit by $\sqrt N$. Conditional on the limiting endpoint $s$ the corresponding limit in (4) starts at $s$ instead of 1 and has drift $-\theta$; the same Brownian motion serves both clocks. In particular at $\lambda=\theta=0$, the limiting probability of retaining the initial property up to time $t$ is
$$
                              (1+t)^{-1/2}.                            \tag{7}
$$
No statement here identifies the two first violating primes at finite $x$.

### 2. The initial segment and the bridge

Here and below we specify which estimates of [C] are used, since survival at the exact count has small probability. In the prime version take $z_0=k/\log\log x$ so $\delta z_0=1-d/N$. By [C, (12)–(13)][C],
$$
 \mathbb P_{z_0}(E(M_x),\,\omega(M_x)=k)
            \sim \frac{c_E d}{\sqrt{2\pi}N^{3/2}},\qquad
 \mathbb P_{z_*}(P'(M_x),\,\omega(M_x)\ge N-b)
            \ll (1+b)^2 N^{-3/2}\quad(b\ge0).                       \tag{8}
$$
At any $z$ with $1/2\le\delta z\le1$ the first probability is at most $O((1+d_+)N^{-3/2})$ for arbitrary counts. In (8) one may change $k$ and $N$ by bounded amounts while keeping the original $z_0$.

Fix a sufficiently large $C$ and use the bins
$$
    x_i=\exp(C2^i),\qquad I_i=(x_{i-1},x_i],\qquad
    n=\lfloor N-\log_2 C\rfloor .
$$
Temporarily suppose $x=x_n$. Write $Z_i$ for the count of distinct primes in $I_i$ and $S_j=\sum_{i\le j}(Z_i-1)$. In an auxiliary law the $Z_i$ are independent $\operatorname{Pois}(\delta z)$ and the labels in each bin are independent with probabilities proportional to $1/p$. The count $S_j$ in that law is defined before any repeat check.

We recall the finite approximation underlying [C, (9)–(13)][C]. It applies also after multiplying by **any** function of modulus at most one on the sample, even if the function varies with $x$. On the prime law event in the first part of (8), relative to the scale $dN^{-3/2}$, one can incur arbitrarily small absolute error by the following successive restrictions and replacements.

* Fix the product up to an initial bin boundary (a finite sum of possibilities after truncating exponents), require the later part squarefree, and start the indexing anew at that boundary. Indeed the cost of any power $p^a$, $a\ge2$, after a fixed cutoff $T$ is $O(\sum_{p>T}p^{-2})$ on the relative scale, by deleting that whole power and applying (8) at $k-1$. Similarly truncate the finitely many earlier exponents.
* Pass to the auxiliary law on the remaining bins, imposing no repeated prime. Up to a deterministic positive normalizer the exact multiplier is
$$
 e^{\sum w_i Z_i},\qquad
 w_i=\log\left(\frac{1}{\delta}\sum_{p\in I_i}\frac1p\right)
         =O_C(2^{-i}).
$$
It may be stopped at a fixed bin, with relative error bounded by a constant times the omitted sum of absolute weights. This is the absolute Poisson deletion estimate of [C, §3][C].
* Keep the exact endpoint. Impose a fixed barrier $\max S_i\le R$; the cost of the complement tends to zero with $R$ by splitting at the first maximum and [C, (5)][C]. Check the divisor property on the specified product and the no-repeat condition only through a fixed $J$, taken sufficiently large after $R$. In replacing the rest by an unrestricted labelled path under the barrier, the relative error tends to zero as $J\to\infty$, in the limsup over (1). For clarity, the low-endpoint failure costs a summable tail of
$$
           O\big((j^2+j3^{\tau(v)2^{j-D}})/x_{j-1}\big),
$$
where $v$ is the specified initial product, $\tau$ the divisor count and $D$ large in terms of $v,C$. For a failure near the barrier at $j>J$ the relative bound after summation is $O_{R,D}((1+J)^{-1/2}+d^{-1/2})$, using the mandatory remaining length at least $d-O(1)-D$.

All these errors are absolute bounds on removed mass or on the absolute change of weight. A bounded functional may be extended arbitrarily with the same bound to the removed no-repeat test, using occupancies rather than distinct counts there. The identical approximation applies to conditioning on survival forever for $z\uparrow z_*$, without an endpoint and on the scale $1-\delta z$, by [C, §§2–4][C]. The normalized limits of each fixed-prefix term agree between the two procedures, using $d/(\sqrt{2\pi}N^{3/2})$ as the local scale, by [C, (8)–(9)][C]. Thus every bounded cylinder test on the exponent sequence has the same limit after either conditioning. There is no escape at a fixed prime, by the exponent truncation just given. This proves existence of $\nu_E$ and convergence in the countable product; every fixed finite test passes almost surely in the limit.

For the path, fix all finite cutoffs and one prefix in the approximation. The remainder under the barrier, after reflection about $R$, is a nonnegative bridge of $1-\operatorname{Pois}(1)$ increments starting at a fixed nonnegative integer and ending at $d+O(1)$, of length $n-O(1)$. The Poisson parameter need not be tilted: its likelihood depends only on the endpoint. If $d/\sqrt N$ stays bounded, [Caravenna–Chaumont, Hypotheses 2.1–2.2 and Theorem 2.4](https://arxiv.org/pdf/1204.6148#page=4) apply: the increments are aperiodic lattice, mean zero and variance one. Their Corollary 2.5 identifies the limit for $s=0$.

For completeness the diverging-endpoint case uses a different elementary observation. Split off the segment up to the first maximum of $S$ after the fixed prefix. By the tail estimate following [C, (8)][C] the length split off is tight under this conditional law: the maximum is bounded and the denominator has positive asymptotic constant by [C, (8)][C]. For each fixed such initial word the remaining reflected walk now starts at zero, has length $l=N+O(1)$ and ends at $b-1=d+O(1)$. Prepend a $+1$ step. This is exactly a strictly positive bridge of length $h=l+1$ ending at $b$, since such a bridge must start with $+1$.

Start with a bridge with this endpoint but **no** positivity condition, and let its partial sums be $Y_0,\ldots,Y_h$, with minimum $u$. Exactly $b$ cyclic starting positions give a strictly positive path: the last visits before $h$ to
$$
                            u,\ u+1,\ldots,u+b-1 .
$$
Indeed an upward step is at most one, so after a last visit to such a level the walk stays strictly higher. The wrapped segment is above the starting level because its heights increase by $b$. Conversely strict positivity forces both the last visit and this range. Choosing one of these $b$ positions uniformly and rotating gives the desired law by cyclic invariance, counting positions even for periodic words.

The unrotated bridge has downward counts with the multinomial law of $h-b$ balls uniformly placed in $h$ boxes. The centered path $(Y_j-jb/h)/\sqrt h$ converges after interpolation to an ordinary Brownian bridge. Indeed it is a negative centered empirical process on the mesh, $h-b\sim h$; the finite-dimensional limits follow by the bounded-summand central limit theorem and the fourth moment of each normalized mesh increment is $O(|t-s|^2+|t-s|/h)=O(|t-s|^2)$ for distinct mesh points. Interpolation preserves this bound, giving tightness. To choose the level use $u+\lfloor bV\rfloor$ with $V$ uniform on $[0,1]$ independently. Its last visit divided by $h$ is $V+o_{\Pr}(1)$ since the maximal deviation from the linear path is $O_{\Pr}(\sqrt h)=o_{\Pr}(b)$. Centering commutes with rotation. Rotating the limiting bridge by an independent uniform shift, subtracting its value there, preserves its law, as seen from the Gaussian increment covariances. This proves the ordinary bridge assertion after undoing the prepended step and bounded changes of length.

In both cases the centered or uncentered mesh process as appropriate has a continuous limit, hence the largest single bin occupancy divided by $\sqrt N$ tends to zero in probability. The true count path in (2) differs from its interpolation by at most this quantity plus $O(1/\sqrt N)$, allowing the bounded shift $\log_2 C$ in the bin indexing and the fixed prefix. In particular the limit does not depend on any of the fixed-prefix data. Summing and removing the cutoffs proves independence of the first two scales. The same argument treats a cutoff short of $x$ by a bounded number of bins and a count changed by a bounded amount.

Under $P'$ conditioning consider also the first failure of $P$. The probability that $P$ holds up to a fixed large prime bound but fails later in the sample tends to zero as that bound grows, in the limsup over (1). Indeed truncate powers and weights and impose the barrier using $P'$; now the two late-failure estimates above apply to the first failure of $P$ itself. Taking differences of fixed-prefix tests therefore proves convergence also of the mark $\infty$ and gives (3), by the ratio of (8) for the two tests. The same tail estimate for the limiting sequence follows by first testing failure up to a finite bound, then letting that bound increase. Nothing requires the first failure to be a continuous function of an infinite sequence.

### 3. The large factors and transfer to integers

Now $x$ need not be a bin boundary. Shorten the test to the last complete bin or any fixed number of bins before that, still imposing the full count. By [C, §4, Last bins][C] this changes the conditional law by $o(1)$ in total variation. In brief, after exponent truncation the product in question has at most $O(2^k)=o(\log x)$ divisors. Any signed pattern giving a first failure at a new prime $p>x^\eta$ forces that prime once the previous product is specified. There are $3^{O(2^k)}=x^{o(1)}$ patterns, while the prime costs $O_\eta(x^{-\eta})$ relative to the probability of that previous product alone through $x$. Here $\eta>0$ is fixed. The argument applies also to $P$ when this test has passed on the shortened sample under $P'$ conditioning.

The terminal bins thus have their unconditioned law up to $o(1)$ in total variation: given their count $j$, the earlier likelihood is at count $k-j$, with the same equivalent in (8) for every fixed $j$ and a relative bound $O(1+j)$; the counts have bounded exponential moments. Conditional on each such $j$ the prefix law and path limit of §2 are unchanged. The terminal bins affect the path by $o_{\Pr}(1)$, so they are asymptotically independent of both earlier scales.

It follows that for fixed $\eta>0$ the log masses above $\eta$ converge jointly and independently of those scales to the corresponding Poisson points. This follows directly by multiplying the local Laplace factors: for a nonnegative continuous function $f$ on $[\eta,1]$ the limit is
$$
              \exp\left(z_*\int_\eta^1(e^{-f(u)}-1)\,du/u\right)
$$
by Mertens' theorem, and repeated factors above $\eta$ have negligible probability. The expected remaining log mass is $O(\eta)+o(1)$ conditionally, by deleting one entire prime power and using the bounded ratio of the probabilities at $k-1$ and $k$ as in [C, §5][C]. This proves the ranked $\ell^1$ assertion for the prime version. Write $\mathbf L$ for those Poisson points and $Y$ for their sum. The sum has no atoms and $\Pr(Y\le1)>0$ by [C, (16)][C].

To transfer all variables at once, temporarily weight the integers additionally by $\log m$ and mark $p^a\parallel m$ with probability $a\log p/\log m$. The cofactor $b=m/p^a$ must pass the same divisor test and have $k-1$ primes. The exact removal formula is
$$
 \sum_{\substack{m\le x,\ m\in\mathcal D\\ \omega(m)=k,\ E(m)}}
           z_0^k \log m\, f(m)
 =
 z_0 x Z_{z_0}(x)\,
 \mathbb E_{z_0}\left[
  {\bf1}_{b\le x,\,\omega(b)=k-1,\, E(b)}
  \frac{b}{x}\sum_{p^a\ {\rm admissible}}a\log p\,f(bp^a)
 \right],\quad b=M_x ,
 \tag{9}
$$
where $Z_z(x)=\prod_{p\le x}(1+\sum_{a\ge1\ {\rm allowed}}z/p^a)$ and admissibility means $p\nmid b$, $bp^a\le x$, $bp^a\in\mathcal D$ and $E(bp^a)$. Use bounded tests. For $b\le x^{1-\eta}$ the inner weighted measure has mass $1+o(1)$ uniformly after the exponent truncation of §2: powers $a\ge2$ are negligible; so are excluded primes, of which at most $1+k+3^{O(2^k)}=x^{o(1)}$ need be lost, by the same last-position argument applied to the removed prime, regardless of its size relative to the cofactor primes. The prime number theorem gives a uniform $[0,1]$ limit for $bp/x$ there, by evaluating at each fixed fraction of $x/b$. In the full range the inner mass is $O(1)$ by Chebyshev, so the discarded segment costs arbitrarily little as $\eta\downarrow0$ by the sum limit at $k-1$ and absence of an atom at 1.

Adding the new prime changes no fixed exponent with probability tending to one and alters the path by at most $1/\sqrt N$. If $b$ still passed $P$ and one tests $P'$ in (9), primes introducing a failure of $P$ are equally negligible. If $P$ already failed at a bounded label, the first such label is unchanged when $p$ is larger; the mark is tight apart from its atom at infinity by §2. The added log mass is $1-\log b/\log x+o_{\Pr}(1)$. Ranking does not increase $\ell^1$ matching distance. Thus the limits are the first two scales from the prime version, independently of a fresh uniform variable and the ranked list
$$
                   (\mathbf L,1-Y)^\downarrow\ \big|\ Y\le1.           \tag{10}
$$
This argument may be applied first to products of bounded Lipschitz tests of the separate variables; tightness follows from the same truncations. The $\log m$ weight is removable even in total variation: integers up to $x^{1-\eta}$ contribute negligibly relative to (9) at $f=1$ even after replacing their logarithm by $\log x$, by (8) and $z_0^k=x^{o(1)}$. On the remainder $\log m/\log x\in[1-\eta,1]$.

Here is a verification of the stick-breaking identification. Conditional on $Y\le1$, $Y$ has distribution function $t^{z_*}$ on $[0,1]$, independently of the normalized list $\mathbf L/Y$: for $Y\le t$ there are no points above $t$ and the rescaled smaller points have the original law conditioned on sum at most 1. Select a point from this list by size. Before normalization, the joint expectation of a test of the selected point $u$ and remaining list $\mathbf L'$ with the total restriction has measure
$$
      z_*\,\frac{du}{u}\;\mathbb P(\mathbf L\in d\mathbf L')
               \frac{u}{u+Y'}\,{\bf1}_{u+Y'\le1},
               \qquad Y'=\sum\mathbf L'.
$$
This is just summing over the selected point in the Poisson distribution, first for selections above a positive cutoff with the smaller points independent, then removing the cutoff. Set $t=u+Y'$ and $v=u/t$. The factor involving $v$ is $z_*(1-v)^{z_*-1}\,dv$ independently of $t$ and of the normalized remaining list, which has the original conditional normalized law. Iteration yields the stated independent fractions, leaving no residual mass by the geometric decay of its expectation. In (10), $1-Y$ can be taken as a fresh first fraction of this law, proving Theorem 1.

### 4. A continuation bound for large deficits

This section handles the cost of using an atypical initial count in a longer prime process. When $d/\sqrt N\to\infty$ its likelihood under a single critical law can be exponentially small. A bound for the unconditioned endpoint alone cannot then be divided by that likelihood.

We use the labelled bins of §2 at a fixed sufficiently large $C$. Recall $S_0=0$. Let $A_l$ mean that the product of the labels through $l$ passes $P'$. It makes sense even before excluding repeated labels. Use arbitrary independent Poisson counts of means at most one through $h$, and independent mean-one Poisson counts thereafter, with the same independent harmonic labels.

**Lemma 4.** Fix $\epsilon>0$ and $D_0>0$. Uniformly for $0\le h<l\le D_0 d^2$, the probability of
$$
             \max_{i\le h} S_i\le \epsilon d/4,\qquad
             S_l\ge\epsilon d,\qquad A_l                             \tag{11}
$$
is $O_{B,\epsilon,D_0}(d^{-B})$ for every fixed $B$ as $d\to\infty$.

**Proof.** We use the record trial of [The last logarithm, §§2–5][L], explaining the changes for an inhomogeneous prefix. At a strict record time $k'$ of height $r$ the trial retains just the last $k'$ labels through that time. It needs the following conditions:

* reversed heights $D_v=S_{k'}-S_{k'-v}$ at most $C_0(v+1)^{2/3}$ for all $0\le v\le k'$;
* squarefreeness and dissociation of the retained product and the modular dispersion condition of [L, §2];
* at most $C_3 2^{k'}$ ordered pairs of distinct retained divisor indices whose log ratio has absolute value at most one.

Then a following word of counts $(0,\ldots,0,L+1)$ of fixed length $K$, $L\ge K$, produces failure of $P'$ with probability at least a fixed $\epsilon_0>0$ over its own labels for all sufficiently late records. Constants are chosen in the order in [L, §§4–5]: $C_0$ and a reversed occupation bound $C_6$, then $C$ large, $C_3$ large and fixed $K,L$. This trial is conditional on the actual retained product and is independent of the laws of the earlier occupancies.

Put $u=\lceil\log^6(2+d)\rceil$. With exceptions of probability $O_B(d^{-B})$ all individual counts up to $l$ are at most $u$, and every reversed increment over $v>u$ steps ending by $l$ is at most $C_0(v+1)^{2/3}$. These are ordinary upper tails, by domination by Poisson of mean $v$, and there are $O(d^4)$ intervals. In particular the latter failure costs $O(d^4 e^{-c u^{1/3}})$.

Divide the mean-one suffix starting immediately after $h$ into strict ascending ladder blocks relative to its own running record, extending independently if needed. A block ends at the first strict increase of that record. These blocks are almost surely finite and independent, by [L, §4]. Partition from their beginning into chunks of $u+1$ blocks. A chunk is available if its final block is the trial word above and if at the end $k'$ of its first $u$ blocks, of total length $U$, one has
$$
 D_v\le C_0(v+1)^{2/3}\quad(0\le v\le U),\qquad
                       \sum_{v=0}^{U-1}2^{-D_v}\le C_6.
$$
By [L, (16)][L] the independent availability indicators have probability bounded below by a fixed positive constant. Except with probability $O_B(d^{-B})$, in **every** interval of at least $\epsilon d/(20u^2)$ chunks among the first $l$ chunks a fixed positive proportion is available. This follows by the binomial lower tail and union bound, before imposing any total length.

On the first two events in (11) the suffix records cross the interval of absolute heights $[\epsilon d/2,3\epsilon d/4]$. Since each jump is at most $u$, there are at least $\epsilon d/(20u^2)$ consecutive complete chunks with all their record endpoints in that interval, for large $d$. These records beat the initial maximum and are therefore genuine strict records. They occur at times $\gg d/u$. At the trial records in available chunks the reversed height bounds hold also outside the chunk by the long increment estimate.

It remains to justify using the fresh labels repeatedly. First exclude three exceptional events at all such records, always with cost $O_B(d^{-B})$ and **without** conditioning on the label checks at other records.

1. The first $\lfloor\epsilon d/8\rfloor$ bins contain at least $\epsilon d/2$ labels, an exponentially small Poisson tail. Otherwise no retained label comes from these bins, since the first $r$ were discarded.
2. The retained product is not squarefree and dissociated, or fails the modular test. Given the counts satisfying the conditions above, repeats and signed relations cost a summable tail starting beyond $\lfloor\epsilon d/8\rfloor$: through bin $i$ at most $i$ positions are retained. A relation with earliest possible last position fixes that prime unless its earlier coefficient already vanishes by a smaller signed relation. The cost per bin is $O((i^2+3^{2^i})e^{-C2^{i-1}})$. For the modular check the conditional error on squarefree dissociated products is $O(e^{-c k'})$ by [L, §3][L], which uses only the counts and the original independent labels. Sum over at most $l$ records.
3. More than $(C_3/2)2^{k'}$ of the pairs in the last trial condition have last differing position **before** the current chunk. The reversed height at any such occupied bin $i$ is at least $u$, since the chunk started after the prefix maximum had been exceeded and $u$ further record increases have occurred. The expected contribution per bin to the pair count divided by $2^{k'}$ is $O(2^{S_i-S_{k'}})$ by [L, §5(iii)][L]. Indeed if the last differing position is retained position $j$, at most $2^{k'+j}$ pairs are possible and that label is confined to a unit log interval up to a constant, of mass $O(2^{-i})$; sum geometrically to $j=i+S_i-S_{k'}$ for a bin with retained positions. Markov gives a total cost $O(l^2 2^{-u})$.

Now fix just the counts meeting the necessary occupancy bounds and availability assertion. In chronological order expose labels for the available chunks. The expected normalized pair count with last differing position within the first $u$ blocks of the chunk, even given all earlier labels, is at most a constant times $C_6$ by the same calculation. Hence it meets the remaining half of the budget with probability at least $1/2$. Declare a success if this happens and either the record fails the trial conditions or the fresh labels produce the representation. Each conditional success probability is at least $\epsilon_0/2$. The chance of no success is at most $\exp(-c_\epsilon d/u^2)$. Outside the exceptions every success implies failure of $A_l$ by divisibility. This proves the lemma. $\square$

### 5. Following the barrier after the cutoff

Write $\Delta(t)=N+t d^2-\omega(m(t))$. First, on every fixed compact time interval,
$$
                         \Delta(t)/d\ \Longrightarrow\ 1+B(t)-\theta t.
 \tag{12}
$$
Indeed the future prime indicators can be replaced on the entire tail by independent Poisson variables with means $z'/p$ at total variation cost $O(\sum_{p>x}p^{-2})$. By [Mertens' estimate, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3) the cumulative time change to a rate-one Poisson process is
$$
           (1+\theta/d)t d^2 + O(1/\log x)
$$
uniformly over the full tail. The standard Poisson central limit gives (12), with sign reversed for the count. For instance the independent unit increments have bounded fourth moments, giving the same tightness argument on the $d^{-2}$ mesh as in §2; the maximal count per unit interval there is $o_{\Pr}(d)$ on compact times. This motion is independent of the initial sample.

We show that a macroscopic margin prevents a first failure too early, whereas a negative margin makes continued survival unlikely. Here $F$ denotes either test retained in Theorem 2.

**Early failures.** For every $\epsilon>0$,
$$
      \Pr(T_F<\infty,\ \Delta(T_F)\ge\epsilon d)\longrightarrow0.       \tag{13}
$$
The ratio $\tau(m)/2^k$ is tight, by the exponent truncation of §2, or by the cofactor rule (9) and the negligibility of a marked exponent above one. Fix an upper bound $A$ on this ratio, discarding arbitrarily little probability. With probability $1-O(1/x)$ all future exponents are at most one. Consider the window $(y,y^2]$ with $y=x^{2^j}$, $j=0,1,\ldots$. For a first failure there with the indicated margin, the number of possible signed patterns on the prefix with its last prime included is at most
$$
                    3^{A2^{N+j+1-\epsilon d}}
                          = y^{2A\log(3)\,2^{-\epsilon d}} .
$$
For each previous product the pattern forces that prime by [C, §3][C], at the first violation of the test $F$. This includes $P'$ even without $P$. Given the product through $y$, the probability of a specified within-window prefix and next prime $p$ is bounded by a constant times $1/y$ times the probability of that prefix alone as the whole selected product in the window, since the reciprocal mass of the window is bounded. Sum over prefixes, then over $j$, to get (13). The infinite range here will matter for (5).

**Late survival.** For each fixed $t>0$ and $\epsilon>0$ we have
$$
               \Pr\big(P'(m(t)),\ \Delta(t)\le-\epsilon d\big)=o(1).
 \tag{14}
$$
It suffices to take the future law at $z_*$, leaving the initial sample unchanged. The second moment of the likelihood of $z'$ relative to $z_*$ through $x(t)$ is bounded by
$\exp(O_\theta(d^{-2}\sum_{x<p\le x(t)}1/p))=O_{\theta,t}(1)$, by multiplication of the local second moments. Use Cauchy–Schwarz.

If $d\le\sqrt N$, use $z_*$ for the initial exact-count law too. Its normalizing probability in (8) at this parameter is $\gg dN^{-3/2}$ by [C, (15)][C]. In the prime version forget the initial endpoint and apply the second bound of (8) at the extended cutoff with $b=0$. The two pieces of the prime process have joined into one. Division costs only $O(1/d)$ for the conditional probability.

For the integer version use (9) at $z_*$, which is legitimate at fixed count (the normalized law is unchanged). If the event in (14) holds, removing the marked prime power **still** gives $P'$ through the extended cutoff, and at most one distinct prime is lost. Drop the initial count condition in the numerator and bound the inner mass in (9) by a constant. Thus that numerator is
$$
            \ll x Z_{z_*}(x)\mathbb P_{z_*}
            \big(P'(M_{x(t)}),\ \omega(M_{x(t)})\ge N+t d^2-1\big).
$$
By (8) this is $O(x Z_{z_*}(x) N^{-3/2})$. The denominator is $\gg x Z_{z_*}(x)dN^{-3/2}$ by [C, (15),(17)][C] or (9) at $k-1$ with the bounded change of tilt. This also proves (14), since adding the logarithmic weight changes the law in total variation by $o(1)$.

If $d>\sqrt N$, use $z_0$ through $x$ and $z_*$ thereafter. On the initial segment the positive maximum of $S_i$ through the complete bins is tight under the conditioned laws, by the barrier approximation in §2 (the finitely many initial bins add only a tight shift) and by (9) for integers. Thus except for $o(1)$ we can require this maximum at most $\epsilon d/32$. Let $h$ be the first bin ending at or beyond $x$ and $l$ the last complete bin at $x(t)$. The number of new primes up to $x_h$ and that in the final partial bin at $x(t)$ are each at most $\epsilon d/32$ with probability tending to one, by bounded mean. Thus in the prime version, and also after deleting the marked power in the integer version, (14)'s event requires
$$
            \max_{i\le h}S_i\le\epsilon d/8,\qquad
            S_l\ge\epsilon d/2,\qquad A_l .
$$
Here use distinct prime counts in the bins and drop primes up to $x_0$, of which there are at most a fixed number. We used that deleting a power cannot increase any earlier count. In the integer case apply (9) as before with the inner mass bounded, dropping the endpoint constraint but retaining these conditions on the cofactor and the future.

These events on the joined prime law have probability $O_B(d^{-B})$ for every $B$. Indeed pass to the radical, and order each bin's distinct labels uniformly. Use the labelled Poisson comparison [C, (11)–(12)][C], with mean $\delta z_0$ before bin $h$ and mean one from bin $h$ on. The crossing bin itself may be bounded above by the all-critical bin law times a constant: all its local odds are no larger and the whole normalizer ratio is bounded by its bounded reciprocal mass. The remaining density on distinct labels is bounded by a constant times $\exp(C'\sum 2^{-i}Z_i)$ with bounded second moment. Drop the distinctness and apply Cauchy–Schwarz and Lemma 4, since $l=O_t(d^2)$. Finally divide by the cost in (8), which is $\gg dN^{-3/2}\ge d^{-2}$, or by its counterpart in (9) after the common factor $x Z_{z_0}(x)$ is removed. This proves (14) in all cases.

### 6. Identification of the clocks

Take any subsequential joint limit with the clocks compactified. The initial data have the limits of Theorem 1 and (12) supplies independent Brownian noise. By (13) and continuity of the limiting path, no finite limiting clock can be strictly earlier than its first hit of zero: on that open time segment the continuous deficit is strictly positive. By (14), at every fixed positive rational time of strictly negative limiting deficit, the limiting $P'$ clock is no later than that time. These implications follow, for instance, by a joint almost-sure representation on a subsequence and testing margins $1/j$. After any finite first hit the Brownian path with drift visits negative values arbitrarily soon almost surely, by the strong Markov property and immediate sign changes. Thus the $P'$ clock is exactly the first hit. Under $P$ conditioning the $P$ clock is bounded above by it and has the same lower bound. This proves (4), also if $\theta$ tends to a fixed value.

For a fixed negative limiting $\theta$, the probability of **any** visit to deficit at most $\epsilon d$ after $T d^2$ units of unscaled log-log time tends uniformly to zero as $T\to\infty$, for $0<\epsilon<1$. Indeed use the Poisson comparison on the whole tail in (12), now with rate factor at most $1-c/d$. On each interval $[2^jT d^2,2^{j+1}T d^2]$ such a visit requires the centered Poisson process to reach at least $c\,2^jT d/2$ by Poisson time $2^{j+1}T d^2+1$. The exponential martingale with parameter a sufficiently small fixed multiple of $1/d$ bounds this by $\exp(-c'2^jT)$. Sum in $j$ and apply (13). Late finite failures have therefore not been folded into the atom at infinity. The probability of ever hitting zero for the limiting path started at 1 is $e^{2\theta}$ when $\theta<0$, and one otherwise, by the Brownian exponential martingale or reflection. When the limiting parameter is $\theta\ge0$ (nonpositive path drift), the absence of a limiting atom already suffices by (4). This proves (5).

Finally (6) is the endpoint law in [C, Theorems 1–2][C]. On compact subintervals of $0<s<\infty$ condition on the count and use the results for every sequence $d/\sqrt N\to s$. For the new future clock the parameter in (4) is $\theta d/\sqrt N$, the time is multiplied by $N/d^2$ and the path by $d/\sqrt N$. Brownian scaling gives precisely the conditional limit stated. The kernel of limiting laws is weakly continuous there: this follows also by a diagonal sequence from convergence for every such endpoint sequence. Thus bounded continuous tests may be integrated on these compact intervals with uniform error, and the two tails then removed by (6). At zero tilt and drift the endpoint has density $s e^{-s^2/2}$. Reflection gives conditional survival probability $2\Phi(s/\sqrt t)-1$ for $t>0$, with $\Phi$ the standard normal distribution function. Integrating by parts gives (7).

[C]: the-critical-prime-count-for-divisor-sums.md
[L]: the-last-logarithm-for-one-divisor.md
