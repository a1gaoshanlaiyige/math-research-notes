# The harmonic bias of a long gap
## A rare-event law for two divisor tests, including escape and the path in between

> **导读。** 先有两组约数的和相同，再等到单个约数能写成其他约数的和。长等候挑选什么样的第一次碰撞？答案是按一个非负函数重新加权。它是从当前状态续走到第二次响铃时，扣掉精确补偿后的素因子数的期望增量。这个函数给出任意增长尺度下的尾部首项，也定出微弱负漂移时「只响第一声」的概率。条件在长等候下，重新加权的过去和有漂移的布朗正游程在极限中分离。本文不把随初始截断变化的首项系数当成已知的常数极限。研究稿，未经外部同行评议。

### 1. Statements

Write $P$ for distinctness of all sums over subsets of the positive divisors, and $P'$ for absence of a representation of one positive divisor by a sum of distinct other positive divisors. In either test, failure persists under taking multiples. Use the experiment of [When the two divisor clocks separate][S]. We recall all the sampling conventions.

Work throughout with all positive integers, with squarefree integers, or with odd squarefree integers. Write
$$
 \delta=\log 2,\qquad z_*=\delta^{-1},\qquad N=\log_2\log x,\qquad
 d=N-k\longrightarrow\infty,\quad d=o(N)
$$
where $k$ is an integer. Use natural logs if no base is given. Take an initial product $m_0$, conditional on $P$ and $\omega(m_0)=k$, where $\omega$ counts distinct prime factors. Before conditioning use either the uniform distribution on the chosen set up to $x$, or independent prime exponents through $x$, with weights 1 at zero and $z/p^a$ at each permitted exponent $a\ge1$, normalized at each prime. In the latter model the choice of $z>0$ does not matter after conditioning.

Continue above $x$ by independent exponents with the same weight rule. Put
$$
 x(s)=\exp(2^s\log x),\qquad
 H(s)=\omega(m_s)-N-s,\qquad
 L=\inf\{s\ge0:\neg P(m_s)\},\qquad
 T=\inf\{s\ge0:\neg P'(m_s)\},
$$
where $m_s$ includes the continuation through $x(s)$ and an empty infimum is infinity. Thus $L\le T$. Use the parameter
$$
   z_*(1+\theta/d)\quad\text{through }L,\qquad
   z_*\exp(\beta/h)\quad\text{strictly after }L .
   \tag{1}
$$
Here $\theta,\beta$ are fixed real numbers or tend to such numbers, and $h\to\infty$ at **any** rate relative to $x$. Generate the continuation even after $T$. Write $G=T-L$ if $L<\infty$ and zero otherwise. The history through $L$ includes $m_0$, the waiting times, all exponents and the prime at $L$.

Here is a function of that history, not of $\beta$ or $h$. For a current product $m$ with primes through a cutoff $y>1$, take an independent continuation with critical parameter $z_*$. Up to a later cutoff $b\ge y$ let
$$
  M_y(b)=\sum_{y<p\le b}(\mathbf1_{\{a_p>0\}}-\pi_p),
 \qquad \pi_p=\frac{z_*\sum_{a\ge1}p^{-a}}{1+z_*\sum_{a\ge1}p^{-a}},
$$
summing only allowed exponents. For either test $F$ put
$$
     A_F(m,y)=\mathbb E_*\big[M_y(b_F)\big],
   \qquad b_F=\text{cutoff of first failure of }F,               \tag{2}
$$
using $b_F=y$ if the state already fails. Use states in the chosen set, supported at primes at most $y$.

**Theorem 1 (history and time).** Formula (2) is well defined. It is zero on failed states, positive on passing ones, and harmonic for examining the next prime at criticality. Set
$$
 A=\mathbf1_{\{L<\infty\}} A_{P'}(m_L,x(L)),\qquad
 a_x=\mathbb E A,\qquad
 \nu(ds)=\frac{ds}{\sqrt{2\pi}\,s^{3/2}}\quad(0<s<\infty).
$$
Then $a_x\asymp1$. Uniformly over all functions $|f|\le1$ of the history through $L$, with zero contribution assigned on $\{L=\infty\}$, one has for fixed $r>0$
$$
 \begin{aligned}
 h\,\mathbb E[f;\ rh^2<G<\infty]
     &=\mathbb E[f A]\int_r^\infty e^{-\beta^2s/2}\nu(ds)+o(1),\\
 h\,\mathbb E[f;\ G=\infty]
     &=2(-\beta)_+\,\mathbb E[f A]+o(1).
 \end{aligned}                                                    \tag{3}
$$
In particular the history conditional on $G>rh^2$ is within $o(1)$ in total variation of its law biased by $A$. That biased law assigns a probability bounded away from zero to the event that every proper divisor of $m_L$ passes $P$.

For example use the **same** parameter $z_*(1+\theta/d)$ throughout, taking $h=d$ and $\beta=d\log(1+\theta/d)$. Then
$$
 \Pr(L<\infty,\ T=\infty)=\frac{2(-\theta)_+ a_x+o(1)}d.
$$
For $\theta\ge0$ constant the probability is exactly zero. With critical continuation after $L$, for any $u\to\infty$ one has
$$
                   \Pr(G>u)\sim\sqrt{2/\pi}\, a_x/\sqrt u .
   \tag{4}
$$
The coefficient is a conditional-moment formula with order-one bounds; no convergence of $a_x$ is assumed. The difference from [S] is the relative asymptotic at moving scales, the change of measure on histories and the escape term.

**Theorem 2 (path).** On $G>rh^2$ consider the path
$$
   W_h(t)=\frac{H(L)-H(L+t h^2)}h,\qquad t\ge0 ,
$$
interpolated continuously within $1/h$ of this formula, for example by joining its values at consecutive selections, starting at zero. The joint law of $(W_h,G/h^2)$ given this event tends to the following probability law, independently of the biased history in the sense specified below. Use uniform convergence on compact time intervals and compactify the time mark at infinity.

For any $0<t\le r$, take a starting value $y>0$ at time $t$ with finite measure
$$
             k^\beta_t(y)\,dy
       =\sqrt{\frac2\pi}\frac{y}{t^{3/2}}
         \exp\!\left(-\frac{(y+\beta t)^2}{2t}\right)dy .           \tag{5}
$$
Continue it by Brownian motion of variance rate one and drift $-\beta$. Retain the paths not hitting zero through $r$, mark their first subsequent zero (possibly infinity), and use the **whole** continuing path, not a path stopped at the mark. Divide by
$$
           K_\beta(r)=\int_r^\infty e^{-\beta^2s/2}\nu(ds)
                                +2(-\beta)_+ .
$$
This describes the limit restricted to times from $t$ onwards; it starts continuously at zero. In particular at $\beta=0$ the first $r$ units are a Brownian meander of length $r$. The terminal density then is $y e^{-y^2/(2r)}/r$, $y>0$.

Precisely, for each bounded continuous test of the path and mark, the conditional expectation of its product with $f$ differs by $o(1)$ from its limiting expectation times $\mathbb E[f A]/a_x$, uniformly in $f$ as in (3). For varying parameters use the limiting $\beta$ in (5).

The proof needs two-sided height estimates, strengthened below from [The error of the prime-count clock][E]. After that the square root comes from a change of prime odds at a stopping time. The second hitting time is not a level crossing of $H$, even after the first history is fixed.

### 2. Uniform bounds at stopped heights

Write $\mathbb P_*$ for the initial sample followed by critical continuation throughout. Constants below can depend on compact bounds for the parameters. We prove, uniformly for all sufficiently large $x$ and all $J\ge1$,
$$
 \begin{aligned}
 \mathbb P_*\{\sup_{0\le s\le T}H(s)>J\}&\ll e^{-cJ^{1/6}},\\
 \Pr\{L<\infty,\ H(L)<-J\}+
 \Pr\{T<\infty,\ H(T)<-J\}&\ll e^{-cJ}.
 \end{aligned}                                                    \tag{6}
$$
The second bound holds even when fresh prime parameters are chosen from the past in a fixed bounded positive range, including both stages in (1). In a separate assertion, if we begin with a deterministic passing state $m$ at $x$ and consider one test $F$, the same bounds hold for its failure time, with constants allowed to depend on $m$, uniformly as the cutoff $x$ increases. In that case $H(s)=\omega(m_s)-N-s$ as before, and the upper bound is again for critical continuation.

**Early failures.** Let $U(m)=\tau(m)/2^{\omega(m)}$, where $\tau$ is the number of positive divisors. For our initial samples
$$
          \mathbb E[U(m_0)+m_0^{1/(4\log x)}]\ll1.                \tag{7}
$$
For the prime sample use $z_0=k/\log\log x$ before conditioning. By [Critical count, (12)–(13)][C] the probability of the initial tests is $\asymp d(1+N)^{-3/2}$, and at count $k-j$ it is $\ll(1+d+j)(1+N)^{-3/2}$. Expand the extra product as a sum over sets of marked primes, replacing each marked local factor $w$ by $w-1$. Delete each marked prime power entirely. The test persists on the remaining product. Thus the expectation is bounded by a constant times
$$
  \sum_{\mathcal J}(1+|\mathcal J|)\prod_{p\in\mathcal J}
             z_0\sum_{a\ge1}p^{-a}(w_{p,a}-1),
$$
over prime sets through $x$. This is bounded for $w_{p,a}=(a+1)/2$ and for $p^{a/(4\log x)}$. In the latter case use $\sum_{p\le x}(\log p)/p=O(\log x)$ and sum the higher powers absolutely. The same estimates hold at count $k-1$.

For integers the second term in (7) needs no argument. We give a uniform transfer principle for the first term and the late side of (6). Use [Three scales, (9)][T] with test divided by $\log m_0$, marking $p^a\parallel m_0$ and leaving $b=m_0/p^a$. For each $b\le x$,
$$
       \frac b x\sum_{bp^a\le x}
               \frac{a(a+1)\log p}{\log(bp^a)}
                             \ll \frac1{\log x}.                     \tag{8}
$$
Indeed $\sum_{p^a\le y}a(a+1)\log p\ll y$ by Chebyshev and the elementary higher-power bound. For $bp^a\ge\sqrt x$ use the denominator, and below it use $b/x$ and the same estimate at $\sqrt x/b$. The factor $a+1$ permits the deletion in $U$. After normalization, (8) therefore dominates any nonnegative cofactor test by a constant times its expectation under the prime sample at count $k-1$, also allowing an independent future. More explicitly, the numerator for this comparison uses the weight $a+1$ on the mark when needed, and the denominator is the **unweighted** count of admissible integers. The lower bound on that denominator is [C, (17)][C] with the log weight removed; equivalently the inner mean without $a+1$ in (8), with admissibility restored, has order $1/\log x$ under the initial cofactor law, by [T, §3][T]. This proves (7).

The supremum of $U(m_s)$ over the future still has bounded expectation. Its extra local factors have conditional means at most $1+C/p^2$; use monotonicity and finite products. Hence we may take $U\le 2^{J/2}$ up to the failure, paying $O(2^{-J/2})$.

At a first failure with a new power $p^a$, divide the witnessing relation by its common power of $p$ and collect the terms not divisible by $p$. This gives a nonzero signed sum $A_0$ on the previous product, divisible by $p$. It is nonzero by the previous test; for $P'$ either the single target occurs in this sum or every term in it has the same sign. At height below $-J$ the number of old divisors is at most $2^{-1-J/2}\log p$. There are at most three to this power possible sums. Also $\log p\ge2^J$.

Apply the geometric-window argument of [E, §2][E] on $(y,y^{1+\eta}]$, beginning at $\max(x,\exp(2^{J-1}))$ and iterating, with a sufficiently small fixed $\eta>0$. There are at most $y^{1-\eta}$ patterns for each earlier product on this count range. The number of prime divisors above $y$ of each nonzero sum is $O(1+\log\log y+2^{J/2})$: the previous excess of total over distinct exponents is at most $2(U-1)$ by expanding $U$. Given the past before the window, each possible prefix followed by a specified next prime has probability at most $C/y$ times that of the same prefix with no later selection in the window. This is still true for adapted odds: the probability of no more selections after any prefix is bounded below by a fixed positive constant by [Mertens, Theorems 2 and 4][M]. Sum over prefixes with their disjoint no-later-selection events. The error summed over all windows is $O(\exp(-c\,2^J))$. This proves the second line of (6), including future repeated powers, and proves its fixed-state version.

**The upper height.** We supply the uniformity details for [E, Lemma 1][E], since just taking a limsup for each fixed height would not suffice. Use its labelled comparison walk with bins $I_i=(x_{i-1},x_i]$, $x_i=\exp(C_*2^i)$ for a sufficiently large fixed $C_*$. In each bin draw independent prime labels proportional to $1/p$, allowing repetitions. Let $Z_i$ be the counts, $S_j=\sum_{i\le j}(Z_i-1)$, $A_j$ the event that the product of labels through bin $j$ passes $P'$, and $a_n=(1+n)^{-3/2}$. Use Poisson mean $\mu\in[1/2,1]$ up to bin $n$, one empty bin $n+1$, and Poisson mean one afterwards. For $1\le b\le n$ and integer $M\ge1$, put $J_M=\inf\{j\ge n+1:S_j\ge M\}$. The version needed is
$$
     \Pr(S_n=-b,\ A_{J_M-1})\ll(1+b)a_n e^{-cM^{1/6}}.             \tag{9}
$$
There is no relation required between $M,b,n$. With the first $n$ bins deterministically empty the estimate holds with prefactor one in place of $(1+b)a_n$, taking $b=n$.

Here is a check of (9) using the proof in [E, §§3–4][E]. All probabilities below are charged relative to $(1+b)a_n$, or to one for the deterministic empty prefix. A bounded range of $M$ follows directly from [C, (10)][C] on the initial segment. For large $M$ the initial maximum cutoff $R_0=\lfloor\epsilon M\rfloor$ and the two estimates [E, (10)][E] are unchanged, with costs polynomial in $1+M$ in the first and that polynomial times $2^{R_0}$ in the second. The excluded maximum costs $O(e^{-cM^{1/4}})$ by splitting at the first maximum, as there. These estimates use [E, (7)][E] only for $\mu\in[1/2,1]$, with no endpoint tuning. In the empty case the maximum is zero and $\sum_{i=0}^n2^{S_i}\le2$.

We detail the three scale restrictions in that proof.

* Replace [E, (11)][E] by $S_n-S_{n-w}\le b+M^{1/2}+w^{2/3}$. For $1\le w\le n/2$ the mass with increment $h'>M^{1/2}+w^{2/3}$ is bounded, after division, by a polynomial in $1+M,1+h'$ times $\exp(-c\min((h')^2/w,h'))$. This is the split at $n-w$ using [E, (7)][E] on the prefix. The minimum is at least a constant times $(h')^{1/2}+w^{1/3}$, giving a summed error $O(e^{-cM^{1/4}})$. For $w>n/2$ the same tail for the last part alone supplies also $\exp(-c n^{1/3})$, absorbing the division and the sum over $w$. The condition is automatic for an empty prefix.
* From bin $n+1$ at height $-b-1$ the first nonnegative passage takes at least $b^{5/3}$ further bins except at conditional probability $O(e^{-c b^{1/3}})$ by Poisson upper deviations. Use this only for $b>M^{1/2}$, paying $O(e^{-cM^{1/6}})$ times the polynomial cost of the maximum cutoff. Otherwise the extra $b$ and in all cases the extra $M^{1/2}$ in the preceding bullet are absorbed by $u^{2/3}$ for $u=\lceil M^{3/4}\rceil$. This is enough when checking the reversed height envelope beyond a chunk of $u$ ladder blocks, increasing its fixed constant in advance. For large $b$ the segment length contributes $(b^{5/3})^{2/3}\ge b$.
* In [E, §4][E] the records used have height at least $\lambda M/3$ for a small fixed $\lambda$ with $\epsilon<\lambda/10$. After discarding the initial labels to that height, the first $\lfloor\lambda M/8\rfloor$ bins have no retained labels. This follows as there from the maximum cutoff if those bins lie in the prefix. Otherwise $n<\lambda M/8$, and the total labels there are bounded by $n$ plus a Poisson variable of mean at most $\lambda M/8$. Exceeding $\lambda M/3$ costs $O(e^{-cM})$ times the polynomial prefactor. This also guarantees the trial index exceeds the discarded bin cutoff.

The rest of [E, §4][E] has quantitative bounds independent of $b,n$. To spell out the accounting: use $\lfloor\lambda M\rfloor$ fresh ladder blocks after first reaching zero or higher. The overshoot and their total advance cost $O(e^{-cM})$ for reaching $M$ by then. The last half contain $\gg M^{1/4}$ available disjoint chunks except at cost $O(e^{-cM^{1/4}})$, by [E, (8)–(9)][E] and independence. The reversed history exclusions back to the first passage and then the empty bin use the same two bounds summed beyond $u$, or at threshold of order $u^{2/3}$ for shorter lengths. The discarded early bins above give the repeat and signed-relation error by the sum starting at $\lfloor\lambda M/8\rfloor+1$ there. The modular error is exponentially small in the trial index. For old close pairs one extracts $2^{-u}$, with remaining expectation bounded by [E, (8)–(10)][E], including the factor $2^{-\lambda M/3}$ on the initial segment. Each of these errors, even with the polynomial costs, is $O(e^{-cM^{1/6}})$. The fresh-label modified successes of [E, §4][E] have a fixed conditional lower bound without conditioning on any label tests. Avoiding all successes therefore costs $O(e^{-cM^{1/4}})$, decreasing $c$ as necessary. This proves (9).

Pass to actual prime exponents as in [E, §5][E]. For the integer model apply (8): removal of the mark loses only one unit in height and preserves $P'$ wherever it held. For the prime model or the cofactor put $n=\lfloor N-\log_2 C_*\rfloor$ and use the initial tilt giving $\mu=k/N$ or $(k-1)/N$. Omit primes through $x_0$ and the partial pieces $(x_n,x]$, $(x,x_{n+1}]$. The latter two counts together exceed $J/4$ at cost $O(e^{-cJ})$: before conditioning they have bounded exponential moments, and retaining the cofactor test on the preceding bins costs at most a factor $O(1+j)$ after normalization if $j$ initial selections were omitted there, by [C, (12)][C]. The number of distinct primes through $x_0$ is bounded absolutely. For large $J$ the endpoint deficit in the remaining initial bins thus satisfies
$$
                 d-O(1)\le b\le \min(n,d+O(1+J)).
$$
If $H$ exceeds $J$ by $T$, there was a crossing of $J-2$ strictly before failure, since jumps have size one. After omissions the partial future bin cannot contain that crossing. The crossing forces an endpoint of height at least $M=\lfloor J/2\rfloor$ and requires $A_{J_M-1}$, not survival through the crossing bin.

For clarity the density upper bound from [E, §5][E] is $C\exp(W)$ with $W=\sum_i C'2^{-i}Z_i$, on taking radicals and ordering the labels, first on finite truncations. The bound $\mathbb E[e^{2W};\, S_n=-b,A_n]\ll(1+b)a_n$ there holds for every $b$ above by deletion and [C, (10)][C]; the future factor has bounded second moment. Thus Cauchy–Schwarz in (9) preserves the prefactor and only reduces $c$. Summing with the original omitted-count probabilities and dividing by the normalizer $\asymp d a_n$ loses at most $O(1+J)$, absorbed into the exponential. Taking larger finite truncations proves the first line of (6). For a deterministic initial $m$ simply drop it, start with the deterministic empty prefix, and allow the fixed loss of $\omega(m)$ in height; the same proof works for either test since passing $P$ implies passing $P'$. For bounded cutoffs the same conclusion follows by omitting through a fixed sufficiently large bin and allowing the bounded number of omitted primes.

At criticality the walk exceeds every fixed height almost surely. Indeed the counts in successive unit intervals can be coupled to independent mean-one Poisson variables with summable errors by Mertens and $\sum p^{-2}<\infty$. The centered Poisson walk has unbounded supremum almost surely, by the central limit theorem and the tail zero-one law. Thus failure is almost sure by (6), including from any fixed state. Increasing the parameter preserves this conclusion by coupling the prime exponents in increasing order.

### 3. The harmonic weight and its integrability

For the new primes over **any** interval of length $s\ge0$ on our time axis, starting at ordinary cutoff $y$, one has
$$
    \sum\pi_p=s+O(1/\log y),\qquad \sum\pi_p^2\ll 1/y                \tag{10}
$$
for $y\ge2$, uniformly even over unbounded choices of $s$, by [Mertens][M]. Thus compensated increments and height increments differ by a bounded amount. At fixed state $(m,y)$, (6) bounds the positive maximum and the negative terminal part of the compensated process until failure, with constants depending only on $m$ for large $y$. The variable in (2) is integrable. Stop first with a finite deterministic time cap. The positive parts of the stopped variables are dominated by an integrable random variable, while Fatou applies to the negative parts. Since the capped expectations vanish, $A_F\ge0$. Conditioning on the next prime and using the zero mean of its compensated increment gives harmonicity, including when the prime triggers failure. All terms of this identity are integrable, by the terminal bound and the bounded first increment.

For passing $m$ and increasing cutoff $y$ with $m$ held fixed, (6), (10) even give
$$
                    A_F(m,y)=\log_2\log y+O_m(1).
$$
Indeed the terminal height has bounded first absolute moment. By harmonicity and the positive probability of skipping finitely many primes, $A_F$ is strictly positive from every passing state.

We now restore the first tilt in (1). Write $\mathbb P_0$ for the experiment with this tilt through $L$ and critical continuation thereafter; write $\mathbb E_0$ for its expectation. On histories with $L<\infty$ its density relative to $\mathbb P_*$, including any critical tail after $L$, is
$$
    B=\exp\{u_0(d+H(L))-\psi(u_0)L+O(|u_0|/\log x)\},
      \qquad u_0=\log(1+\theta/d),\quad\psi(u)=e^u-1-u.             \tag{11}
$$
To see this, sum the exact local log likelihoods
$$
             u\mathbf1_{\{a_p>0\}}-\log(1+\pi_p(e^u-1))
$$
at a possible stopping prime and use (10). The formula is for the subprobability on finite stops; no mass at an infinite stop is implicitly moved across a change of law.

For every fixed $q\ge1$, $\mathbb E_* B^q\ll_q1$ for large $x$. If $u_0\le0$ this follows from (6). For $u_0>0$ we give the extra argument, since the upper height tail in (6) is only stretched exponential. On $j\le L<j+1$, $j\ge0$ integral, the product $b$ just before $L$ passes $P$, whence
$$
    2^{2^{\omega(b)}}\le 2^{\tau(b)}\le 1+\sigma(b)\le 1+b^2 .
$$
Here $\sigma$ is the sum of positive divisors. Thus $2^{H(L)}\ll 1+\log m_{j+1}/\log x(j+1)$, since $\omega(b)=\omega(m_L)-1$. Under $\mathbb P_*$ the latter ratio has bounded exponential moment at parameter $1/4$, uniformly in $j$. For the initial part use (7); for the fresh primes use the unconditioned product estimate from its proof at cutoff $x(j+1)$. Consequently
$$
             \mathbb P_*(j\le L<j+1,\ H(L)>M)
                             \ll\exp(-c 2^M) .
$$
On $H(L)\le u_0^{-1}$ the density is bounded. Above that height sum over integer height intervals and over $j$, the latter costing $O_q(u_0^{-2})$ by (11). The double exponential beats this loss and $\exp(q u_0 H(L))$. This proves the moment claim.

Use $D=M_{x(L)}(x(T))$ on $L<\infty$ under $\mathbb P_0$, putting $D=0$ otherwise. There is no mixed finiteness under this reference law. We have $A=\mathbb E_0[D\mid\mathcal F_L]$, with $\mathcal F_L$ the first history. By (6), (10), (11) and Cauchy–Schwarz,
$$
 \mathbb P_0\!\left(L<\infty,\
     |D|+|H(L)|+\sup_{L\le s\le T}|H(s)|_{\rm up}+|H(T)|>J\right)
                         \ll \exp(-cJ^{1/6}),                      \tag{12}
$$
where $|u|_{\rm up}=\max(u,0)$, **not** an absolute value. In particular $A$ and $D$ have bounded moments of each fixed order. Downward fluctuations between $L$ and $T$ need not have such bounds.

### 4. The likelihood at the second prime

For a fresh log tilt $v$ after $L$ write $\mathbb P_v$ for the law and $\mathbb E_v$ for its expectation, retaining the first parameter. Thus (1) uses $v=\beta/h$; all $\mathbb E_v[fA]$ agree. For $L<\infty$, the density over a further time interval of length $s$ relative to $\mathbb P_0$ has logarithm
$$
    v M_{x(L)}(x(L+s))-\psi(v)s
               +O\!\left(\frac{v^2}{\log x}\right),\qquad |v|\le1.
   \tag{13}
$$
This follows directly from the local formula above and (10), keeping the **exact compensator** in the linear term. The bound is uniform in $s$ and also holds at each possible finite stopping prime. Put $R_v$ equal to this density at $T$ when $L<\infty$ in the reference law. The error at $G=0$ may be taken zero.

For $|v|\le C/h$ and any measurable $|g|\le1$ at $T$, the following expansion is uniform:
$$
 \mathbb E_v[g;\, L,T<\infty]
      =\mathbb E_0[g e^{-\psi(v)G};\, L<\infty]
          +v\,\mathbb E_0[gD e^{-\psi(v)G}] +o(h^{-1}).             \tag{14}
$$
In fact take $M=(\log h)^{12}$. By (12) the reference probability of the exceptional heights is $o(h^{-q})$ for each fixed $q$. This remains true for the relevant tilted exceptions, for the following reasons.

* The first history has not changed. The negative terminal tail is controlled directly by (6) under the new law.
* If $|H(L)|\le M/2$, stop at the first height $>M$ after $L$, requiring no failure of $P'$ **before** that crossing. Its height is at most $M+1$, so the likelihood there is bounded by (13), since $-\psi(v)s\le0$. The reference crossing probability is bounded by (12). This pays for the full upper excursion under the tilted law even in the case $T=\infty$.

Together with (10) this permits restricting (14) to $|D|=O(M)$, using the exact terminal density on finite stops and no density at infinity. On that set Taylor expansion of $\exp(vD+O(v^2/\log x))$ has remainder $O((1+M)^2/h^2)$. Bounded second moments cover the discarded linear term. This proves (14).

Take $v>0$. Then $T$ is finite after every finite $L$, by §2. Use $g=f$ in (14), with $f=0$ on infinite first stops. For any fixed $q>0$ choose $v>0$ by $\psi(v)=q/h^2$, so $hv\to\sqrt{2q}$. At $f=\mathbf1_{\{L<\infty\}}$ we get
$$
                 \mathbb E_0[1-e^{-qG/h^2}]=O(1/h).
$$
Hence by Cauchy–Schwarz the exponential in the linear term can be removed for every $f$, with error $o(1/h)$ after multiplication by $v$. Thus
$$
       h\,\mathbb E_0[f(1-e^{-qG/h^2})]
                      =\sqrt{2q}\,\mathbb E[f A]+o(1).              \tag{15}
$$
All estimates apply as well to bounded nonnegative $q$ varying with $x$: for $q\to0$ use monotonicity of the majorant with $|f|\le1$, and otherwise squeeze its differences between fixed endpoints. This proof of (15) does not require a limit for $\mathbb E[fA]$.

Since $\int_0^\infty(1-e^{-qs})\nu(ds)=\sqrt{2q}$, the finite measure given by the law of $G/h^2$ weighted by $hf(1-e^{-G/h^2})$ may be replaced in continuous tests on $[0,\infty]$ by
$$
                  \mathbb E[fA]\,(1-e^{-s})\nu(ds)
$$
with $o(1)$ error, uniformly in $f$. Indeed take differences of (15) at successive integers, and approximate continuous functions by polynomials in $e^{-s}$. The total variations are bounded by the result for $f=\mathbf1_{\{L<\infty\}}$. Cutoffs at positive finite points, and also the endpoint infinity, are allowed by approximation using this same positive majorant, since the limiting comparison measure has no atoms there.

For $v=\beta/h$ put $g=f\mathbf1_{\{G>rh^2\}}$ on finite stops in (14). Its linear term after multiplication by $h$ tends to zero, by the second moment bound and the $O(1/h)$ reference probability just proved. The first term uses $h^2\psi(v)\to\beta^2/2$. Even when this limit is zero there is no problem at infinity by the majorant argument. This proves the first line of (3). For the second line subtract (14) with $g=f$ from $\mathbb E[f;\ L<\infty]$, using (15) at $q=h^2\psi(v)$. The two terms after scaling are $|\beta|\mathbb E[fA]$ and $-\beta\mathbb E[fA]$, up to $o(1)$, as asserted.

It remains to rule out a vanishing amplitude. Let $B_1$ be the event that $L<\infty$ and all proper divisors of $m_L$ pass $P$. For each fixed $u\ge1$, [S, (1)][S] gives
$$
             \liminf_x\Pr_0(B_1,\ G>u)\ge c/\sqrt u .
$$
Indeed [S] uses the first tilt throughout, but on any fixed length $u$ after $L$ the difference from the reference continuation tends to zero in total variation uniformly in the stopping prime, by summing the differences in the local probabilities and using (10). If $\mathbb E[A;B_1]$ could tend to zero along a subsequence, take along it $h\to\infty$ sufficiently slowly that $h\Pr_0(B_1,G>h^2)\ge c/2$, by a diagonal choice at integral $h$. This contradicts the already proved (3) with $r=1$, $\beta=0$. Thus $\mathbb E[A;B_1]\gg1$ and (12) supplies $a_x\ll1$. This completes Theorem 1.

### 5. Entrance and the path law

Fix $t>0$. At elapsed time $t h^2$ use (13) to compare two tilts, $\beta/h$ and $(\beta+b)/h$, for arbitrary real $b$. Since $W_h(t)$ is minus the height increment divided by $h$, the density of the second relative to the first is
$$
       \exp\!\left(-bW_h(t)
         -\tfrac12((\beta+b)^2-\beta^2)t+o(1)\right).
$$
Use the uninterpolated path value in this density calculation; the subsequent interpolation incurs a uniformly $o(1)$ additive error in the exponent. The event $G>th^2$ is known at that time on finite first stops. By (3) this yields
$$
 \begin{split}
 h\,\mathbb E_{\beta/h}[f e^{-bW_h(t)};\ G>th^2]
   &= e^{((\beta+b)^2-\beta^2)t/2}K_{\beta+b}(t)\,\mathbb E[fA]+o(1)\\
   &= \mathbb E[fA]\int_0^\infty e^{-by} k_t^\beta(y)\,dy+o(1).
 \end{split}                                                       \tag{16}
$$
Indeed $\int_0^\infty k_t^\beta(y)\,dy=K_\beta(t)$, by integrating the Gaussian once: the integral has derivative $-e^{-\beta^2t/2}/(\sqrt{2\pi}\,t^{3/2})$ and limit $2(-\beta)_+$ at infinity. Completing the square gives (16). This is convergence in bounded continuous tests of the endpoint with the indicated weight. For instance, along any subsequence with $\mathbb E[fA]$ convergent use exponential tightness and uniqueness of the two-sided Laplace transform, first for nonnegative $f$. The use of all real $b$ also controls the negative tail. This subsequence argument gives uniformity over $|f|\le1$ by taking positive and negative parts (and real and imaginary parts if needed).

Take $0<t\le r$ and weight the law by $hf\mathbf1_{\{G>th^2\}}$, first for $0\le f\le1$. Conditionally at the corresponding prime cutoff, all future selections are independent with the **second** parameter. Uniformly in that cutoff the path increments from time $t$ onwards converge to Brownian increments with drift $-\beta$. Here are details on the uniformity. On the original time axis, in successive unit intervals couple the counts to independent Poisson variables of mean $e^{\beta/h}$. The sum of the coupling errors over the infinite future is $O(1/\log x)$ by (10): each local Bernoulli variable has Poisson replacement cost at most a constant times its squared parameter, and the mean errors sum geometrically. On bounded rescaled time intervals the maximum of the unit counts divided by $h$ tends to zero in probability. The centered Poisson sums divided by $h$ have the Brownian limit on the time scale $h^2$: expand the characteristic function on each increment, and use the fourth centered moment $3\lambda^2+\lambda$ at mean $\lambda$ for tightness of the linearly interpolated sums. The second tilt gives drift $-h(e^{\beta/h}-1)\to-\beta$. We used this conditional coupling only **after** the event at time $t$ was determined, so no approximation error has been multiplied by an unbounded rare-event factor.

The marked time is asymptotically the first zero after $t$. Indeed, under the bounded-mass weighting just described, by §4 the following hold except on sets of mass tending to zero:
* $|H(L)|\le M$ and the upper excursion of $H$ through $T$ is at most $M$ (including an infinite interval if necessary);
* if $T<\infty$ then $|H(T)|\le M$.

Here $M=(\log h)^{12}$, with harmless fixed factors. The cutoff argument in §4 bounding the crossing probability was for the whole tilted process. Thus $W_h$ stays above $-o(1)$ through the mark, and at a finite mark is within $o(1)$ of zero. In any joint subsequential limit of the continuous paths on $[t,\infty)$ and the compactified marks, the limiting path is nonnegative up to the mark and is zero there when finite. Its starting value at $t$ is strictly positive almost surely by (16). Brownian motion with fixed drift, on hitting zero, takes negative values arbitrarily soon almost surely, by reflection, the strong Markov property and absolute continuity on bounded intervals. Hence the limiting mark can only be the first zero, including the option of never hitting zero. These closed-path implications can equivalently be checked by uniform convergence on compact intervals along convergent path and mark sequences.

The first zero has no atom at any specified finite time after $t$, since the Brownian value there has a density. We may therefore restrict to marks greater than $r$. This proves the asserted path law away from zero, still with factor $\mathbb E[fA]$ on the unnormalized measure of mass scaled by $h$. In particular the prescriptions at different $t$ agree. For the identification at drift zero, the transition density killed at zero from $z>0$ at time zero is the difference of the Gaussians centered at $z$ and $-z$, by reflection. Division by $z$ and passage to $z\downarrow0$ gives (5) at drift zero. Conditioning on survival to $r$ divides this entrance measure by $K_0(r)$. These are the Brownian meander distributions.

We finish by checking tightness at zero. For $0<s\le r$,
$$
               h\,\Pr_{\beta/h}(G>s h^2)\ll_r s^{-1/2}.            \tag{17}
$$
For bounded $h\sqrt s$ this is trivial. Along any sequence with $h\sqrt s\to\infty$, use (3) at scale $h\sqrt s$ and parameter $\beta\sqrt s$ in place of $\beta$, with threshold one; a convergent subsequence of these bounded parameters suffices. This proves (17) by contradiction.

For $0<\eta<\min(1,r)$ use intervals $[s,2s]$ with $s=\eta\,2^{-j}$ for $j\ge1$, retaining $s h^2\ge1$. Start each interval on survival through $s h^2$. From this point the centered counting increments divided by $h$ have conditional expected squared maximum $O(s)$ by the martingale maximal inequality and (10); the deterministic drift part has supremum $O(s+1/h)$ on the interval, including compensation error and interpolation. Thus for $0<\gamma<1/4$ the conditional probability of oscillation greater than $\epsilon (s/\eta)^\gamma$ is at most $C\epsilon^{-2}s(\eta/s)^{2\gamma}$. Multiplying by (17) and summing gives $O(\epsilon^{-2}\sqrt\eta)$ for the scaled mass with any such oscillation and $G>r h^2$. The initial omitted interval of original length at most two has scaled mass $O(\epsilon^{-2}/h)$ for oscillation greater than $\epsilon$, by the same second moment bound from $L$, without a survival condition. The tolerated oscillations have sum $O_\gamma(\epsilon)$. This proves tightness at zero. Dividing by the estimate in (3) using $a_x\asymp1$, and using the subsequence argument of (16), proves Theorem 2. $\square$

### 6. Starting at an individual state

The same calculation applies with a fixed product $m$ passing one test $F$, a fixed cutoff $y>1$ and the elapsed time
$$
                 G=\log_2\log b_F-\log_2\log y
$$
in place of the gap. Use parameter $z_* e^{\beta/h}$ from that state. Equations (3) with $f=1$ and (5) for the surviving path hold with $a_x$ replaced by $A_F(m,y)$, without an initial limit in $x$. Indeed (6) for a deterministic state was proved separately. In (13) the error is $O_y(v^2)$, still sufficient. For the increment limit from a positive rescaled time the new cutoff tends to infinity; in (17) take only the limit in $h$. Positivity was proved directly in §3.

Consequently, for critical continuation from that state, the law through any fixed finite list of subsequent primes, conditional on no failure through time $u$, tends as $u\to\infty$ to the critical law with each transition probability multiplied by
$$
        \frac{A_F(\text{next product},\text{next cutoff})}
             {A_F(\text{current product},\text{current cutoff})}.
$$
Indeed apply (4) in its fixed-state form after each specified finite prefix. Bounded shifts in $u$ do not affect the equivalent. The limiting probabilities sum to one by harmonicity, giving even total variation convergence on these countable prefix spaces. Conditioning instead on never failing at parameter $z_* e^{-1/h}$ gives the same finite-prefix limit as $h\to\infty$, by the second line of (3). Thus the bias in (2) governs two ways of prolonging a single test as well as the rare separation of two tests.

[M]: https://arxiv.org/pdf/math/0504289#page=3
[C]: the-critical-prime-count-for-divisor-sums.md
[T]: the-three-scales-of-a-critical-integer.md
[E]: the-error-of-the-prime-count-clock.md
[S]: when-the-two-divisor-clocks-separate.md
