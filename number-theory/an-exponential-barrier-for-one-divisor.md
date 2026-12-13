# An exponential barrier for one divisor
## Supercritical weights, a gamma endpoint and the size of the minimal exceptions

> **导读。** 在素因子数偏多的一侧，一个约数仍不能写成其他约数的和，代价有多大？关键是把经过许多次局部试验仍未触发的概率，从伸展指数压到真正的指数。做法是把每条过近的约数对，记在它最后一个不同素因子所在的块上；一笔坏账要拖累很远的将来，就得先大得足够离谱。由此进入严格超临界开区间。轻微越过临界窗时，存活后剩余的素因子缺口服从二阶伽马律；固定越过时，存活者和原始反例竟已是同一数量级。本文没有得到单项禁式在任意大权重下的估计。研究稿，未经外部同行评议。

### 1. Laws and scales

Let $P$ mean that all sums over subsets of the positive divisors are distinct. Let $P'$ mean that no positive divisor is a sum of distinct other positive divisors. Write $E$ for either property, and $\mathcal U,\mathcal V$ for the integers minimal under divisibility among the failures of $P,P'$, respectively, as in [Benkoski and Erdős, pp. 619–620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=3). The target for $P'$ need not be the integer itself.

Take any of the ambient sets $\mathcal D$ of positive integers, squarefree integers or odd squarefree integers. Use either of the following probability laws with $z>0$, writing $\omega$ for the number of distinct prime divisors:

* weight $m\in\mathcal D$ through $x$ by $z^{\omega(m)}$ and normalize;
* choose exponents independently through primes $p\le x$, with weight 1 for zero and $z/p^a$ for each allowed $a\ge1$, normalized at each prime, and take their product $m$ without a size cutoff.

Write $\Pr_z$ in both cases. Put
$$
 \delta=\log 2,\quad z_*=\delta^{-1},\quad \mu=z\delta,\quad
 \beta=\log\mu,\quad I(\mu)=\mu-1-\log\mu,\quad
 N=\log_2\log x,\quad d=N-\omega(m).
$$
Unsubscripted logarithms are natural. A star in place of $z$ means $z_*$.

**Theorem 1.** There is an absolute $\beta_0>0$ such that for $E=P'$ uniformly over $0\le\beta\le\beta_0$, and for $E=P$ uniformly over any compact nonnegative $\beta$-interval,
$$
       \Pr_z(E)\asymp
           \frac{\exp(-NI(\mu))}{\sqrt N(1+\beta\sqrt N)^2}.            \tag{1}
$$
For $\beta$ bounded away from zero in these ranges, the deficit $d$ given $E$ has a uniformly bounded exponential moment of its absolute value. Throughout the intermediate range
$$
                   \beta\to0,\qquad\beta\sqrt N\to+\infty ,
$$
there is an equivalent and a limit law:
$$
       \Pr_z(E)\sim
       \frac{c_E}{\sqrt{2\pi}}\frac{\exp(-NI(\mu))}{N^{3/2}\beta^2},
       \qquad \mathcal L_z(\beta d\mid E)\ \Longrightarrow\
                       1_{t>0}t e^{-t}\,dt .                           \tag{2}
$$
Here $c_E$ is precisely the constant of [Critical prime count][C], the same in both laws, depending on $\mathcal D$, with $0<c_P<c_{P'}$. In (2) the endpoint is asymptotically independent of the three scales of [Three scales, Theorem 1][T], with their endpoint-zero limits: in particular the count path tends to the normalized Brownian excursion.

**Theorem 2.** Set
$$
      D_z(x)=(\log x)^{(1+\log\mu)/\delta-1}
                      (\log\log x)^{-3/2}.
$$
For $z$ in compact subintervals of $0<z\le z_*e^{\beta_0}$,
$$
              \sum_{\substack{m\in\mathcal V\cap\mathcal D\\m\le x}}
                        z^{\omega(m)}\asymp xD_z(x).                  \tag{3}
$$
The lower bound can still require $m$ odd squarefree, in any fixed reduced class, with $\sigma(m)/m<1+\epsilon$ for any fixed $\epsilon>0$. For $\mathcal U$ in place of $\mathcal V$, (3) holds on every compact subinterval of $z>0$ for the full set of integers; its lower bound may require oddness and squarefreeness off one fixed prime. The upper bound holds also in the other ambient sets. In these estimates the portion with $|d|\ge t$ is at most $C e^{-ct}xD_z(x)$ for $t\ge0$.

Here $\sigma$ is the sum of divisors. The lower bounds in (3) use previously constructed families. It is the **upper** bound at the full weight, even for $z$ just above $z_*$, that requires controlling the overfilled side of $P'$. By (1), for each fixed $\beta>0$ in the common range, the weight through $x$ of all $P'$-integers and the weight of the minimal failures of $P'$ are comparable. For $\beta$ as in (2) the latter is of order $\beta^2$ times the former. Neither comparison identifies a limiting ratio for fixed $\beta>0$.

### 2. An estimate at an exact time

We use the trial mechanism of [The last logarithm][L], giving below the modifications needed here. In bins
$$
    \exp(C2^{i-1})<p\le \exp(C2^i),\qquad i=1,2,\ldots ,
$$
with a sufficiently large fixed $C$, take independent mean-one Poisson counts $Z_i$. Independently given the counts, take that many independent labels in each bin, in order and with replacement, each with law proportional to $1/p$. Put $S_k=\sum_{i\le k}(Z_i-1)$, $S_0=0$ and $A_n=\{P'\text{ on the product through bin }n\}$. Here $\Pr,\mathbb E$ refer to this walk with labels. Write $a_n=(1+n)^{-3/2}$. The key estimate, for positive integers $M,n$, is
$$
         \Pr(A_n,\ S_n=M>S_i\ (0\le i<n))\le C_1 a_n e^{-c_1 M}.    \tag{4}
$$
The prescribed-time factor cannot be dropped before tilting: we need the cost of arriving at a precise late bin *together* with the exponential cost in height.

**Trial input.** At a strict record $k$ of height $r=S_k$, throw away the first $r$ positions through bin k; the retained k labels have product b. Write $h_i=\min(i,S_k-S_i)$, so there are $i-h_i$ retained positions through bin i. Require
$$
            S_k-S_{k-v}\le C_0+\epsilon_1 v\quad (0\le v\le k),
                      \qquad\epsilon_1=10^{-6}.                      \tag{5}
$$
The constant $C_0$ will be fixed in §3. Define $Q_k$ to count ordered distinct pairs of subsets of the k retained positions whose products have logs differing by at most one. For fixed $C_0$ and a sufficiently large fixed $C_3$, [L, §§2–3][L] gives the following, with the envelope change verified below:

* For a late record satisfying (5) and $Q_k\le C_3 2^k$, if b is squarefree, has $P$ and passes the modular test below, there is conditional probability at least $\epsilon_2>0$ of a failure of $P'$ on its product with the next ladder block. This probability is over both the next counts and their labels, with the past fixed.
* For given counts satisfying (5), the probability over the **original** labels that b is squarefree and has $P$ but fails the modular test is $O(e^{-c k})$.

The test asks that for each $m_0\le m\le b^3$ the divisors of the retained product through bin $k-H_0$ include $\gg\log m$ terms all of whose subset sums are distinct modulo m. All constants are fixed. The trial in [L] uses $K-1$ empty bins followed by one bin of $J+1$ fresh labels, $J\ge K$. These counts form a single strict ladder block and their fixed positive probability is included in $\epsilon_2$. No word in the past has to be specified.

To verify the change, the original counts at bin $k-v$ are $O_{C_0}(1+v)$ by (5) and the strict record condition. This gives [L, (6)][L] unchanged:
$$
  C2^{k-1}<\log b\ll_{C_0}C2^k,\qquad
  \log b_{\le i}\ll_{C_0} C(1+k-i)2^i ,
$$
where the subscript restricts to bins through i. These bounds, squarefreeness, $P$, $Q_k$ and the modular test are all that enter the box argument [L, §2][L]. For the modular proof put $j=\lfloor\log_2\log m\rfloor$. For $J_0\le j\le k/500$, the middle third of the bins still contains at least $k/4$ retained positions for large k. For $k/500<j\le k-J_0$ use
$$
             w=\lceil C_4+10^{-5}(k-j)\rceil .
$$
Choose $C_4$ large after $C,C_0$, then $J_0$ large. We have $40w+H_0<k-j$, $2w<j$, $h_{j-w}<w$ and $h_{j+40w}<w$. Thus $j-2w$ low labels through bin $j-w$ can be used, their product squared at most $m^{1/10}$ by the prefix bound, and in bins $j+6$ through $j+40w$ there are more than enough labels for ten disjoint groups of $2w-8$ high positions. For $j>k-J_0$ use all positions through $k-J_1$ for fixed $J_1$ sufficiently large compared with $J_0,H_0,C,C_0$: their product squared is less than m, and there are $\gg 2^k\gg\log m$ divisor indices. This verifies the three range checks in [L, §3][L]; the per-modulus estimates and their summation there now apply verbatim. Take $m_0=\lceil\exp(2^{J_0})\rceil$.


### 3. Charging bad records to intervals

Split the walk at successive strict ascending ladder times $\kappa_1,\kappa_2,\ldots$, with $\kappa_0=0$. In block i write $B_i,H_i$ for its length and height gain. Use $B,H,s_t$ for a generic block, with $s_0=0$, $s_B=H$. The words of counts are iid; the laws of the labels still use their absolute bins. We use [L, (11), (13)][L]:
$$
\begin{split}
 \Pr(\max_{i\le n} S_i\le0,\ S_n=-w)&\ll(1+w)a_n,\\
 \Pr(S_n=w>S_i\ (i<n))&\ll(1+w)^2a_n\qquad(w\ge0),\\
 \mathbb E(e^H;B=n)&\ll a_n.
\end{split}                                                        \tag{6}
$$
Also $\mathbb E B=\infty$: take a nonpositive bridge of length $n-1$ followed by a unit up-step, of probability $\gg a_n$ by the same ballot formula.

Two marks on a block will be useful:
$$
 D=\max_{0\le v\le B}(H-s_{B-v}-\epsilon_1 v),\qquad
 W=\sum_{t=1}^{B}2^{s_t-H}.
$$
For some $\lambda>0$ we have
$$
 \mathbb E(e^{\lambda D}+W;B=n)\ll a_n,\qquad
 \rho=\mathbb E e^{\lambda Y}<1,\quad Y=H-\epsilon_1 B .             \tag{7}
$$
For $D>u\ge0$, prescribe the witnessing suffix of length $v\ge1$ starting at $-w\le0$. The prefix costs $O((1+w)a_{n-v})$. Ignore the record constraint on the suffix; its ordinary increment sum must be $H+w>u+\epsilon_1 v$. By exponential Markov with a sufficiently small fixed parameter, the point probability is $O(\exp(-c(v+u+H+w)))$, since the log moment generating function per step is quadratic at zero. Sum in $w,H,v$, using $\sum_{v\le n}a_{n-v}e^{-cv}\ll a_n$. For W the last term is one; at $t<n$ the suffix must end at its strict maximum of height $H+w$ from $-w$. Sum
$$
  \sum_{t<n}\sum_{w\ge0,H\ge1}
       (1+w)a_t\, (1+H+w)^2 a_{n-t}\,2^{-H-w}\ll a_n .
$$
Finally $Y$ has negative infinite mean and an exponential moment on its positive side, proving the last assertion for small enough $\lambda$ by truncation.

Throughout we may **designate a longest block** among m blocks on $\kappa_m=n$. For a specified index, sum over the lengths of all the others without constraint; its own required length is fixed and at least $n/m$. Any of the local expectations in (6), (7) on that block costs $O(m^{3/2}a_n)$; the choice of index costs at most m. This device works directly for products of nonnegative block weights. We will use a separate argument in §4 for history-dependent trials.

**Envelope.** At the end of block i, failure of (5) gives an interval $[a,i]$ of block indices such that
$$
                 D_a+\sum_{a<j\le i}Y_j>C_0 .
$$
Indeed start the violating suffix in block a. If at least $m/10$ endpoints fail, some disjoint family of such intervals has total length at least $m/10$: take the rightmost failing endpoint, choose its interval and discard all endpoints covered, continuing to the left. For any prescribed disjoint family, on $\kappa_m=n$ exponential Markov and (7) give the bound
$$
                  C' m^{5/2} a_n\prod_I C'e^{-\lambda C_0}
                                            \rho^{|I|-1}.
$$
Designation changes at most one factor from its unrestricted moment, at bounded relative cost after extracting the displayed prefactor. Keep $\rho^{m/20}$ and sum the remaining half-powers by allowing arbitrary interval lengths at any starting indices. This gives at most $(1+C'' e^{-\lambda C_0})^m$ for the remaining sum. Thus with $C_0$ large, the exceptional probability is $O(a_n e^{-cm})$.

**Close pairs.** At endpoint $k=\kappa_i$ consider all possible later advances in height, integers $b'\ge0$. Apply a further deletion of the first $b'$ of its k retained labels. Let $Q_{i,b'}$ be the number of ordered close pairs as in §2 on these remaining positions, **last differing in block i**, divided by $2^{k-b'}$; take zero for $b'\ge k$. Conditional on all counts and the labels before block i,
$$
                       \mathbb E Q_{i,b'}\ll 2^{-b'} W_i.            \tag{8}
$$
Indeed for last difference at position l among the remaining labels, in bin j, there are at most $2^{k-b'+l}$ possible pairs. With all earlier labels fixed this difference has probability $O(2^{-j})$ of meeting the unit log window, by [Mertens, Theorem 4][M]. The numbering in an occupied remaining bin ends at $j+S_j-S_k-b'$. Sum geometrically in l and then over j in this block.

At any later record $\kappa_h$, $h\ge i$, the contribution of pairs last differing in block i to $2^{-\kappa_h}Q_{\kappa_h}$ is **exactly** $Q_{i,b'}$ for $b'=S_{\kappa_h}-S_{\kappa_i}\ge h-i$. Subsequent identical choices cancel from the difference and contribute the same factor to the numerator and denominator. Thus define
$$
 R_i=1+\max\{b'\ge0: Q_{i,b'}> C_5\,2^{-b'/2}\},
                   \qquad\max\varnothing=-1.
$$
Outside the union of the intervals $[i,i+R_i)$ the normalized count is at most $C_3=C_5/(1-2^{-1/2})$. For some $c_2>0$, (8) and a union bound give
$$
 \mathbb E(e^{c_2 R_i}\mid\text{all counts and pre-block labels})
                             \le 1+C' W_i/C_5.
$$
If $m/10$ or more endpoints fail the close-pair bound, then $\sum R_i\ge m/10$. Take conditional expectations backwards, then integrate the counts using (7) and designation. The cost on $\kappa_m=n$ is at most
$$
           O\left(m^{5/2}a_n e^{-c_2m/10}
                              (1+C'\mathbb E W/C_5)^m\right).
$$
Choose $C_5$ large to obtain $O(a_n e^{-cm})$. This fixes the two thresholds in the trial input without using its success probability.

### 4. Exposures and the exact-time constraint

On the event of (4), the first n bins comprise $m\le M$ whole blocks. The part $m<\lambda_0 M$ for sufficiently small fixed $\lambda_0>0$ costs $O(a_n e^{-cM})$: use $e^{-M}$ times the height moment on each block with designation, giving $O(e^{-M}C'^m m^{5/2}a_n)$. Take now $\lambda_0 M\le m\le M$ and test the records with $\lceil m/2\rceil\le i<m$. They have heights at least $\theta M$ for $\theta=\lambda_0/4$. We assume M large, the bounded cases following from (6).

Except at cost $O(a_n e^{-cM})$, all such records have times above $i_0=\lfloor\theta M/4\rfloor$ and have discarded all labels in the first $i_0$ bins. Failure requires at least $\theta M$ labels there (or through n if earlier), an exponential Poisson tail. For $n\le 2i_0$ absorb the polynomial loss directly; for $n>2i_0$ the remaining path after $i_0$ must end at a strict record of height at most $M+i_0$, so (6) supplies the local factor.

Given counts meeting these requirements, at any tested record satisfying (5) the chance of a repeated retained prime or a failure of $P$ or the modular test is $O(e^{-cM})$. For the first two use at most j retained labels through bin j and the union bound
$$
                 \ll\sum_{j>i_0}(j^2+3^{2^j})e^{-C2^{j-1}}.
$$
For a signed relation choose the earliest possible last variable. Its coefficient cannot vanish, else that coefficient alone gives an earlier relation. The last label therefore has at most one choice for each pattern, as in [L, §5(iv)][L]. Take C sufficiently large, and use §2 for the modular error. There are at most M tested endpoints; the cost of the count constraint in (4) is $O((1+M)^2a_n)$ by (6).

Together with §3, this leaves at least $m/5$ tested records meeting all conditions of the trial input, apart from errors $O(a_n e^{-cM})$ summed over m. Call such records good. Their goodness is determined at the time of testing. **Do not condition on any of the exclusions** to run the following trials.

For fixed m, designate block l as before. First discard the case
$$
                  \sum_{i\ne l}B_i>\exp(\gamma m)
$$
for a small fixed $\gamma>0$. By (6) and a union bound on these other blocks, their cost is $O(m^{3/2}e^{-\gamma m/2})$; the prescribed length of block l still supplies $O(m^{3/2}a_n)$. Otherwise there are at most $1+e^{\gamma m}$ possible values t of $B_l$, in $[n-e^{\gamma m},n]$ and at least $n/m$.

For each such t condition **only** on $B_l=t$, discarding the trial entering block l, and forget the total time, height and longest-block requirements. Given the past, every other next block still has its original word law and fresh labels at the appropriate absolute bins. Thus the chance of no success with at least $m/5-1$ good trials is at most $(1-\epsilon_2)^{m/5-1}$. Indeed the no-success indicator through any stage times $(1-\epsilon_2)^{-g}$, for g good trials conducted so far, is a supermartingale. Success contradicts $A_{\kappa_m}$ by divisibility. Multiply by $\Pr(B_l=t)\ll m^{3/2}a_n$, sum in t and l, and take $\gamma<-\log(1-\epsilon_2)/10$ (decrease $\epsilon_2$ first if needed). Summing over m proves (4). Isolating the near-n lengths avoids treating trials after the longest block as independent of its adaptively determined duration.

Split now at the first maximum M through time n, including the possibility of maximum zero at time zero. The suffix ending at $-d$ in absolute coordinates costs $O((1+M+d)a_{\rm suffix})$ by (6) when $M\ge\max(0,-d)$. Convolution with (4) and summation in M give
$$
      \Pr(A_n,S_n=-d)\ll a_n G_c(d),\qquad
      G_c(d)=(1+d_+)\exp(-c(-d)_+),                                 \tag{9}
$$
where $t_+=\max(t,0)$. The same bound with a changed constant holds for the expectation on this event of $\exp(\sum w_i Z_i)$, $w_i\ge0,\ \sum w_i=O(1)$. Indeed expand as in [L, (20)][L] by marking and deleting positions. After r deletions $A_n$ persists, the deficit becomes $d+r$ and $G_c(d+r)\le(1+r)e^{cr}G_c(d)$. The weights for r deletions sum to $(\sum_i(e^{w_i}-1))^r/r!$.

### 5. Critical local bounds in the two models

Write $R(m)=\tau(m)/2^{\omega(m)}\ge1$, with $\tau$ the divisor count, and
$$
        Z_z(x)=\sum_{m\in\mathcal D,\ P^+(m)\le x} z^{\omega(m)}/m ,
$$
where $P^+(m)$ denotes the largest prime factor, $P^+(1)=1$. For any fixed $s\ge0$, in the independent-prime model
$$
       \mathbb E_*[R(m)^s m^{1/\log x};\ E,\ \omega(m)=k]
                       \ll_s a_N G_c(d),\qquad d=N-k.               \tag{10}
$$
Here and below $a_t=(1+t)^{-3/2}$ also for real $t\ge0$. In (10) c can be the same positive constant for all s, and for $P$ it can be arbitrarily large.

Indeed let $n=\lfloor N-\log_2 C\rfloor$. Separate out exact powers of exponent at least two, singleton primes through $\exp C$ and those in the last partial bin. Calling their product v, their unnormalized mass with the extra weights in (10) is bounded even after multiplication by $\exp(A\omega(v))$ for any fixed A: use the convergent product with local terms
$$
     O_{A,s}\left(\sum_{a\ge2}(a+1)^s p^{-a(1-1/\log x)}\right)
$$
and the bounded reciprocal-prime mass of the outer ranges. We can drop coprimality for this upper bound. On the remaining product the test persists. For singleton labels in a full bin, the unnormalized weights are obtained by ordering the positions, with a factor $1/Z_i!$ for the ordering. Relative to the walk of §2, after extracting $e^n$, they cost at most $\exp(\sum w_i Z_i)$ with
$$
 w_i=\left|\log\left(z_*\sum_{p\text{ in bin }i}p^{-1}\right)\right|
                       + C2^i/\log x
          \ll_C 2^{-i}+2^{i-n}
$$
by [Mertens][M]. This comparison initially restricts labels to distinct primes; then relax that restriction, retaining the event $A_n$. Now use (9), with deficit $d+n-N+\omega(v)$, and $e^n\asymp Z_*(x)$ by the same prime estimate. This proves (10) for both tests with a common c.

For $P$ use additionally
$$
              2^{2^k}\le 2^{\tau(m)}\le1+\sigma(m)\le1+m^2 .
$$
The argument for (10) allows $2/\log x$ in place of $1/\log x$. Using the extra factor for $d<0$ saves $\ll\exp(-c'2^{-d})$, as asserted.

For ordinary integers we have the unnormalized estimate
$$
 \sum_{\substack{m\in\mathcal D,\ m\le x\\ E,\ \omega(m)=k}}
             z_*^k R(m)^s
             \ll_s \frac{x Z_*(x)}{\log x}\,a_N G_c(d).             \tag{11}
$$
**The same is true replacing E by membership in the corresponding minimal exception set.** For $m\ge\sqrt x$, multiply by $\log m=\sum_{p^a\parallel m}a\log p$ and remove the indicated exact power. The remaining integer b satisfies E in either case. For $Y\ge2$ we have
$$
 \sum_{p^a\le Y}a(\log p)((a+1)/2)^s\ll_s Y
$$
by Chebyshev and an elementary bound for powers $a\ge2$. Apply this at $Y=x/b$ and sum over b using (10) at count $k-1$; the deficit is shifted by one. For $m<\sqrt x$ the total even with an extra $\exp(c k)$ is $O_s(\sqrt x (\log x)^{O_s(1)})$ for fixed c, by majorizing with $\sqrt x/m$ and using the Euler product. This proves (11), including the assertion about c.

### 6. Tilting in the supercritical direction

For z ranging through compact subintervals of $(0,\infty)$ the total mass under ordinary integer weighting is
$$
        Y_z(x):=\sum_{m\in\mathcal D,\ m\le x} z^{\omega(m)}
              \sim \frac{x Z_z(x)}{\log x}\, z\Pr(L_z\le1),         \tag{12}
$$
where $L_z$ is the sum of the points of a Poisson process of intensity $z\,du/u$ on $(0,1]$. This is the empty-test argument in [C, §5][C]: along any sequence $z\to z_0>0$ its Laplace-transform computation gives the continuous, atomless limit at $z_0$, and prime removal gives (12). The probability factor is positive and continuous in z. Also $Z_z(x)\asymp(\log x)^z$, with
$$
         \log(Z_z(x)/Z_*(x))=(\mu-1)N+O(|z-z_*|)
$$
by Mertens and differentiation of the logarithms of the local factors.

Thus, for both laws,
$$
      \Pr_z(E)=F(z,x)e^{-NI(\mu)}
                    \sum_k e^{-\beta d}\Pr_*(E,\omega(m)=k),
               \qquad F(z,x)\asymp1,                               \tag{13}
$$
with $F\to1$ when $\beta\to0$. In fact F is $\exp((\mu-1)N)$ times the ratio of the total masses at $z_*$ and z. Choose $\beta_0<c/2$ with c in (9); for $P$ choose c in (10)–(11) larger than twice the desired upper bound on $\beta$. By (10)–(12) the negative d terms in the sum cost $O(a_N)$ uniformly.

For $d\to\infty$, $d=O(\sqrt N)$ we have
$$
          \Pr_*(E,\omega(m)=k)
            \sim \frac{c_E d}{N^{3/2}}\phi(d/\sqrt N),
              \qquad\phi(u)=e^{-u^2/2}/\sqrt{2\pi}.                 \tag{14}
$$
Indeed take the weight $z=k/\log\log x$ in [C, (13), (17)][C], then tilt back by [C, (15)][C] and (12). The local equivalent applies also when $d/\sqrt N\to0$ provided $d\to\infty$.

For $0\le\beta\sqrt N\le1$ the critical survival probability is $\asymp N^{-1/2}$ by [C, (2)][C], giving the upper bound in (1) by (13), and the terms $\sqrt N\le d\le2\sqrt N$ give the lower bound. For $\beta\sqrt N\ge1$ the upper bound follows by summing $O(a_N(1+d)e^{-\beta d})$ for nonnegative d. For the lower bound note that there exist fixed $D_0,N_0$ such that
$$
 \Pr_*(E,\omega(m)=k)\gg d\,a_N\qquad
                        (D_0\le d\le 2\sqrt N,\ N\ge N_0).
$$
Otherwise one could take a contradicting sequence with $d\to\infty$ in (14). Sum on $D_0\le d\le D_0+1+1/\beta$ to get $\gg a_N/\beta^2$ on the prescribed compact range. The same upper sums give the asserted exponential moment for $\beta$ separated from zero.

In the range of (2) restrict first to $\epsilon\le\beta d\le B$ with $\epsilon>0$ and B fixed. Then (14) gives the Riemann sum for the indicated density, with $\phi(d/\sqrt N)\to\phi(0)$ uniformly. In units $a_N/\beta^2$ the remainder costs $O(\epsilon^2+(B+1)e^{-B})+o(1)$ by (10)–(13). This proves (2). Conditional on each such count, the distribution is unchanged by the tilt. The joint convergence in [T, Theorem 1][T] applies along every sequence of these counts, hence uniformly for each bounded continuous test of the three scales. The same mixture proves the independence assertion, with the respective ranked-size limits of the two sampling rules.

### 7. Minimal exceptions

Denote the corresponding minimal set by $\mathcal M$. At critical weight, for every fixed $A>0$ we claim
$$
 \sum_{\substack{m\le x,\ m\in\mathcal M\cap\mathcal D\\
                               \omega(m)=k}} z_*^k
    \ll_A \frac{x Z_*(x)}{\log x}\, a_N
             \exp\big(-A d_+-c(-d)_+\big).                          \tag{15}
$$
The negative side is (11). Assume d positive and sufficiently large. As before $m<\sqrt x$ is negligible, since $d\le N$. For $R(m)>2^{d/3}$ take s sufficiently large in (11). Put
$$
           y=x^{2^{-d/3}},\qquad N(y)=N-d/3\ge 2N/3 .
$$
If $P^+(m)\le y$ insert the weight $m^{1/\log y}$, saving $\exp(-2^{d/3}/2)$. In the log-removal argument of §5 we may still bound the inner sum by $O(Y)$: restrict $p\le y$ and insert $p^{a/\log y}$; for $a=1$ this costs at most e, and powers $a\ge2$ cost at most $O(Y^{1/2+1/\log y}\log^3(2Y))=O(Y)$. On b use (10) through y at count $k-1$. The local factor is $O(a_N(1+d))$ and $Z_*(y)\le Z_*(x)$, proving the desired saving.

In the remaining case write $m=bp^a$ at its largest prime $p>y$. A witnessing signed relation on divisors of m must have a nonempty part on divisors not divisible by p, else division by p witnesses on a proper divisor. This part has nonzero sum: for $P$ use cleanliness of b, and for $P'$ either all its signs agree or a zero sum already witnesses on b. Thus p divides a nonzero signed sum of divisors of b. There are at most $3^{\tau(b)}$ patterns, each yielding $O(\log x)$ prime choices since the sum has size at most $b^2$, and there are $O(\log x)$ exponents. But
$$
               b\le x/y,\qquad
               \tau(b)\le 2^{d/3} 2^k=(\log x)2^{-2d/3}.
$$
The total weighted cost is at most
$$
     \frac{x}{y}(\log x)^{O(1)}
                    \exp\!\left((\log3)(\log x)2^{-2d/3}\right),
$$
which is negligible: $\log y\ge(\log x)^{2/3}$, and the positive exponent is at most $(\log y)/2$ for d large. This proves (15).

To pass to z multiply the left-hand summands by $e^{\beta N-\beta d}$. Taking A large enough for the prescribed compact set and summing (15) gives (3) from above with the exponential tails, since
$$
         e^{\beta N}\frac{x Z_*(x)}{\log x}a_N\asymp xD_z(x).
$$
For $\mathcal V$ the construction of [Every reduced class, §6][A] supplies $\gg x D_1(x)$ integers with $\omega(m)=N+O(1)$ and all the stated restrictions. For $\mathcal U$ take $h=1$ and the identity in [Every scale, §§2–5][E]. The initial factor there is $3\cdot7^{r-1}$ with bounded r, and the number n of subsequent core primes satisfies $2r\,2^n\asymp\log x$. Two further primes are added; extraction loses only a divisor of the initial factor. Again $\omega(m)=N+O(1)$. On either family $z^{\omega(m)}\asymp z^N$, and $z^N D_1(x)=D_z(x)$. This completes the proof. $\square$

[C]: the-critical-prime-count-for-divisor-sums.md
[L]: the-last-logarithm-for-one-divisor.md
[T]: the-three-scales-of-a-critical-integer.md
[A]: every-scale-in-every-reduced-class-for-one-divisor.md
[E]: every-scale.md
[M]: https://arxiv.org/pdf/math/0504289#page=4
