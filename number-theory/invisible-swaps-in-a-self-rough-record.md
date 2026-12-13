# Invisible swaps in a self-rough record
## Matching the noisy reconstruction length, in the stationary model and on integers

> **导读**　在平稳剩余类模型中，大量素数各有两条筛过的轨道，互换后近项不变、远项变化小于噪声。把交换组合成立方体，可给任意译码规则同阶的必要记录长度。整数上也成立，但这里只在比正向定理更窄的范围内转移。本文为研究稿，未经同行评议。

### 1. A converse for arbitrary decoders

Use the notation of [Decoding prime residues][D]. In particular,

```math
\begin{gathered}
 I_d(t)=1_{\{t\not\equiv d\bmod q\ \text{for all primes }q\le d\}},
 \qquad V(d)=\prod_{q\le d}(1-1/q),\\
 L(n)=\sum_{1\le d<n}I_d(n)/d,\qquad m_J=\sum_{d\le J}V(d)/d,\qquad
 R_J(\xi)=\sum_{d\le J} I_d(\xi)/d-m_J,\qquad R=\lim_{J\to\infty}R_J .
 \end{gathered}
```

Here $\xi$ consists of independent uniform prime residues and the limit exists in $L^2$. The target at scale Y is the list of all starting residues modulo the primes $p\le Y$, not prime powers. Our input consists of the $H+1$ levels of the process, starting at time zero. For an error radius $\varepsilon/Y$, call a starting point **robustly decoded** if the decoder outputs the correct list for every real input within that sup distance of the true record. The decoder can be any deterministic function; statements on probability are bounds on every measurable set of robustly decoded points. No unknown offset is needed for our lower bound.

For integer $y\ge3$ write $w(y)=(y/\log y)^{1/2}$ and let $W_y$ be the fewest survivors in $\{0,\ldots,y\}$ after excluding one class at each prime up to $w(y)$. As in [Banks, Ford and Tao][B] set $g(u)=\max\{y: W_y\log y\le u\}$, with integer y.

**Theorem.** There is an absolute $c>0$ such that, as $Y\to\infty$, for each fixed $\varepsilon>0$ and

```math
H\le cYg((\log Y)^2) ,                          \tag{1}
```

the probability of robust decoding is $o(1)$, uniformly in the decoder, in either of the following cases:

1. the input is $R(\xi+t),\ 0\le t\le H$;
2. the input is $L(n+t),\ 0\le t\le H$, with n a uniform integer in $(N,2N]$, where $Y^2(\log Y)^2=O(\log N)$ and the implied bound is fixed.

In fact the assertion concerns only the task of decoding the primes in $(Y/2,Y]$; we may supply all other starting residues up to Y for free. In the first case we can even supply the residues at **all** primes outside that band.

Together with [D, Theorem 1][D] this fixes the length up to constant factors at noise $1/(100Y)$ in the stationary model and in the stated integer range. The positive integer theorem there applies in a larger range. We do not claim a converse throughout that larger range, a constant for the threshold, or a lower bound for unlimited precision. This is about the self-rough sum, not the optimized packing.

First we prove the bound for a finite record on independent residues. The feature essential to the proof is not a single rare gap. For many large primes p, there are many *pairs* of possible residues which produce the same holes among all near terms. We show that conditioning on these holes has little cost for the remaining far terms, so that even their values cannot reliably separate the pairs at the specified resolution.

### 2. Aligning pairs

Take $\delta\in(0,1)$ a sufficiently small absolute constant and set

```math
\begin{split}
 y&=g(\delta(\log Y)^2),\quad w=w(y),\quad
 P=\prod_{q\le w}q,\quad K=\lfloor y/4\rfloor,\quad
 H=\lfloor Yy/20\rfloor .
 \end{split}                                                       \tag{2}
```

Products and sums over p or q will be over primes. It suffices to prove the theorem at this H by [D, (2)][D] and monotonicity in the number of observations. By [D, (1)–(2)][D],

```math
\begin{gathered}
 W_y\log y\sim\delta(\log Y)^2,\quad
 \log y\sim2\log_2Y,\qquad
 (\log Y)^2\ll_\delta y\ll\frac{(\log Y)^3}{\log_3Y},\\
 w\to\infty,\qquad w=o(\log Y),\qquad P=Y^{o(1)}.                   \tag{3}
 \end{gathered}
```

We use iterated logarithms $\log_j$. For any fixed $\lambda>0$ put $J=\lfloor\lambda Y^2(\log Y)^2\rfloor$ and consider the record

```math
S_t=\sum_{1\le d\le J+t}I_d(\xi+t)/d,
                              \qquad 0\le t\le H .                \tag{4}
```

The moving cutoff makes $j=d-t\le J$ the common index of a test at different times. At that index the forbidden equality for q is $\xi_q\equiv j\bmod q$ whenever $q\le j+t$.

Fix the residues through w. Choose classes $a_q\bmod q,\ q\le w$, attaining $W_y$. For each $Y/2<p\le Y$, choose all $r\in[1,p-1-P]$ in the class

```math
r\equiv \xi_q-p(a_q-K)\pmod q\quad(q\le w).
```

Use every other r in increasing order, and pair r with $r+P$. There are $\asymp p/P$ disjoint pairs of distinct residues modulo p. In each pair, consider the tracks

```math
j=r_i+kp,\quad r_1=r,\quad r_2=r+P,\quad
                                      -K\le k\le K .             \tag{5}
```

For the test against all primes through w there are at most $2W_y$ surviving positions on the two tracks combined: k corresponds to the index $k+K\in[0,y]$. We are sieving positions formally even if the integer j is negative. Only terms with $j+t\ge p$ will matter.

Next expose all residues through $B=\sqrt Y$. Write M for the number of positions in (5) still surviving. For **each** p at least half the pairs satisfy

```math
M\le C_0\delta\log Y                    \tag{6}
```

for an absolute $C_0$, for all sufficiently large Y depending on $\delta$. Indeed the early surviving positions do not depend on which pair we take. For each such position, along the progression of r of step $2P$ and length $\asymp p/P$, the remaining tests for $w<q\le B$ avoid one class per prime. The same elementary upper sieve as in [D, §2][D], used only up to $Y^{c_0}$ for a sufficiently small fixed $c_0$, bounds the surviving proportion by $O(\log w/\log Y)$. Average and use (3). This works for arbitrary residues already exposed. Call pairs meeting (6) good.

### 3. Many possible swaps at once

Let $R_0=\lceil(\log Y)^4\rceil$, so $K<R_0$. For each p in the band take

```math
\mathcal Q_p=\{B<q\le Y/2:q\nmid P+kp
                         \text{ for every integer }|k|\le2R_0\}.
```

Only $O(R_0)$ primes in this range were omitted, since $0<P<p$ and every nonzero integer $P+kp$ here has magnitude $O(Y^2)$. Thus
$\sum_{q\in\mathcal Q_p}1/q=\log2+o(1)$.
At every such prime q the positions in the two tracks are distinct modulo q, even allowing $|k|\le R_0$. Within a track use $q>2R_0$ and $q\ne p$; across tracks use the omitted factors.

Conditional on the residues through B, consider a good pair. Require that **each of the M remaining positions** be hit exactly once by the residues at $\mathcal Q_p$. Each prime can hit at most one. The conditional probability $\pi$ of the event satisfies

```math
\begin{split}
 \pi&=\sum_{\text{injections }\rho:[M]\to\mathcal Q_p}
          \prod_{i=1}^M\frac1{\rho(i)}
          \prod_{q\notin\operatorname{im}\rho,\ q\in\mathcal Q_p}
                                            (1-M/q)
          \ \ge\ \exp(-C_1 M).
 \end{split}                                                       \tag{7}
```

In the first product sum, drawing primes independently with masses proportional to $1/q$ gives a repeat with probability $O(M^2/B)$; the second product is bounded below by $\exp(-O(M))$. This gives the last inequality with an absolute constant, including $M=0$. Choose $\delta$ in (2) small enough that $\pi\ge s=Y^{-1/20}$ for every good pair. Use further independent uniform random numbers, one per good pair, to keep this event with probability $s/\pi$. Call the resulting pair successful. The randomization is only for proving indistinguishability, not a change in the observed data.

For a fixed p the number of successful pairs is $\gg s p/P$ with probability $1-o(1)$, uniformly given the residues through B. Here are the dependence details. For two distinct good pairs, at a given $q\in\mathcal Q_p$ record which of the M and $M'$ positions are hit, allowing the answer none for either pair. If the two sets are disjoint modulo q, the joint distribution differs in total variation from independent copies by $O(M M'/q^2)$, by inspecting just the two hit lists and the no-hit cases. Otherwise the trivial bound is $O((M+M')/q)$. For only $O(M M')$ such primes can the second case occur: the two tracks of one pair are disjoint as integers from those of the other by reduction modulo p, and each cross-difference is $O(Y^2)$ and nonzero. Summing the variation bounds yields
$O((\log Y)^3/B)=o(s^2)$.
The same bound applies to the covariance of the two success indicators. The variance estimate now follows by summing over pairs of pairs and using $sp/P\to\infty$, and proves the claim by Chebyshev.

All these successes depend only on the auxiliary random numbers and on residues through $Y/2$. By the preceding uniform bound and Markov's inequality, all but a vanishing proportion of primes of the band have the stated number of successful pairs, with probability tending to one. Call p **active** if $\xi_p$ belongs to such a pair, meaning any successful pair at that p. Conditional on the success lists, these decisions are independent and each successful pair contributes probability $2/p$. It follows by the prime number theorem and conditional variance that with probability tending to one

```math
\#\{\text{active primes}\}\gg \frac{sY}{P\log Y}.      \tag{8}
```

The right-hand side tends to infinity. At an active prime we can toggle $\xi_p$ to its mate. These operations preserve the law, the entire list of active primes, and each other's available swaps.

### 4. What an unforced far tail looks like

Changing one prime residue affects only positions $j\equiv r_i\bmod p$ with $j+t\ge p$. If the pair was successful, at all the positions (5) at least one strictly smaller prime already hit j. Indices with $k<-K$ cannot enter: $j+t\le -Kp+H<p$ by (2). For $k>K$ all $j+t\ge p$ and all positions have $j>0$. Thus the change in (4) is, up to sign, the difference of

```math
D_t(r_i)=\sum_{\substack{k>K\\j=r_i+kp\le J}}
    \frac{1_{\{\xi_q\not\equiv j\bmod q\ \forall q\le j+t,\ q\ne p\}}}{j+t}
                       \qquad(i=1,2).
```

These expressions do not involve $\xi_p$. Put $E_{p,r}=\max_{0\le t\le H}|D_t(r_1)-D_t(r_2)|$.

First we assert, uniformly in the residues through w and in the candidate pair,

```math
\mathbb E(E_{p,r}\mid \xi_{\le w})=o(1/p).       \tag{9}
```

Here there is no conditioning yet on goodness or success. For either track, the conditional mean of a term is a fixed early survival indicator times

```math
b(j+t)=\frac{V(j+t)}{(1-1/p)V(w)(j+t)}.
```

The indicators agree across the tracks at equal k. This sequence b is decreasing, so the difference of the two means at time zero is $O(1/(pK))$ by telescoping, since $r_2-r_1<p$. A possible last unmatched term is covered by the same bound. Each $D_t$ is nonincreasing in t; its expected decrease from 0 to H is at most

```math
\sum_{k>K,\ j=r_i+kp\le J}\big(b(j)-b(j+H)\big)
            \ll (1+H/p)\frac{\log w}{pK\log Y}=o(1/p).
```

For this bound telescope over steps $\lceil H/p\rceil$, using (2), (3) and Mertens' product estimate.

It remains to bound the variance at time zero. The diagonal terms cost $O(1/(p^2 K))$. For $K<k<l$ with both early indicators one, the ratio of joint survival to the product of marginal probabilities is at most

```math
\prod_{\substack{q>w,\ q\mid(l-k)}}(1-1/q)^{-1}
               =1+A(l-k),\qquad
       A(h)=\sum_{\substack{d\mid h,\ d>1\\ P^-(d)>w}}
                                         \frac{\mu^2(d)}{\varphi(d)} .
```

Indeed a common forbidden class matters only at primes dividing $p(l-k)$ other than p; distinct forbidden classes have nonpositive correlation at that prime. Including p on the right if it divides $l-k$ is harmless. By summing multiples,

```math
\sum_{h\le x}A(h)\le x\left(\prod_{q>w}(1+1/(q(q-1)))-1\right)\ll x/w .
```

As $\sum_{k\ge1}1/[k(k+h)]\ll\log(2h)/h$, the off-diagonal contribution is bounded above by

```math
\ll \frac{1}{p^2}\left(\frac{\log w}{\log Y}\right)^2
                       \frac{(\log J)^2}{w}=o(p^{-2}).
```

Here $\log J\asymp\log Y$. Taking square roots and using the mean and monotonicity estimates proves (9).

### 5. The cost of forcing and the hidden cube

Simply dividing (9) by the small probability of success would not suffice. We prove instead

```math
\mathbb E(1_{\{\text{pair successful}\}} E_{p,r}
                         \mid \xi_{\le w}) = s\,o(1/p),            \tag{10}
```

with the same uniformity.

Fix the residues through B for which the pair is good. Couple the original process to the one conditioned on success of this pair, leaving all primes outside $\mathcal Q_p$ unchanged. Independently of the old residues at those primes, choose the injection in (7) with probabilities proportional to its summands. For the assigned primes use the prescribed new residues. At each other prime of $\mathcal Q_p$ keep an old residue missing the M positions, and if it hit one of them resample uniformly from the complement of those M classes. These resamplings are independent. This gives exactly the forced law on the primes: the extra coin only equalizes probabilities and is independent of the assignment.

A fixed residue at q affects, in each far track, at most one class of k modulo q. If that residue hits one of the M positions, all affected far indices have $k>R_0$, by the exclusion in $\mathcal Q_p$. Their total weight uniformly over t is then

```math
\ll \frac1p\left(\frac1{R_0}
                                      +\frac{\log J}{B}\right)
```

by spacing. A uniform residue, or one uniform off the M classes, affects expected total weight $O((\log J)/(pB))$, bounding each potential term by $1/(pk)$. For assigned primes use these two bounds for the new and old residues respectively; for unassigned resamplings use them in the opposite order. There are M assignments and the expected number of other resamplings is at most $M\sum_{\mathcal Q_p}1/q=O(M)$. Thus the expected absolute difference between the two versions of $E_{p,r}$ is $o(1/p)$, uniformly given these first B residues, by (6) and the choice of $R_0$.

Multiply by s on the good event, and average over the residues from w to B. For the unforced nonnegative quantity the good indicator can now be dropped, so (9) applies. The pair has success probability zero when not good. This proves (10).

For any fixed $\theta>0$, call an active edge bad if its toggle changes the record in sup norm by more than $\theta/Y$, that is, if $\max_t|S_t^{\rm new}-S_t|>\theta/Y$. The expected number of bad active edges at the random starting point is

```math
\le\sum_{Y/2<p\le Y}\sum_{\text{pairs at }p}
                         \frac2p\frac{Y}{\theta}\,s\,o(1/p)
                =o\left(\frac{sY}{P\log Y}\right).                \tag{11}
```

One can first condition on the initial residues through w in the sum over pairs. The factor $2/p$ comes from the independent choice of $\xi_p$. By (8) and (11), a uniformly chosen active edge is bad with probability $o(1)$.

Fix any positive integer l. Choose l different active primes uniformly without replacement if possible, which fails with probability $o(1)$. The joint law including the marked choices is invariant under toggling any of the l primes: the success lists and active set stay the same, and each conditional pair has equal probabilities for its two orientations. Hence all edges of this l-dimensional cube are good with probability $1-o(1)$, by the union bound over its fixed number of edges. Take $\theta=\varepsilon/(2l)$. The sup diameter of the records at its vertices is then at most $\varepsilon/(2Y)$; all the desired lists are distinct. The error balls have a common input, for instance the clean record of one vertex. Thus at most one vertex can be robustly decoded, even with side information unchanged by all these toggles. Averaging over the symmetric cube bounds the success probability for (4) by $2^{-l}+o(1)$. Let l increase **after** taking the limit in Y. This gives $o(1)$ for (4), at every fixed positive error constant.

### 6. Returning to the two processes

We show that in each experiment one can replace the whole observed vector by (4) plus a common deterministic constant at cost $o_{\Pr}(1/Y)$ in sup norm. The notation means that Y times the error tends to zero in probability. The bound depends on the record but not on the decoder. We have from (2) and (3)

```math
Y^2\log J/J=o(1),\qquad YH/(J\log J)=o(1).              \tag{12}
```

**Stationary record.** At time zero
$\mathbb E|R-R_J|^2\ll\log J/J$ by [Two questions, (15)][T]. To handle all times do not use a union bound with H events. Write

```math
R(\xi+t)-(S_t-m_J)=
              \lim_{D\to\infty}
        \left[\sum_{J<j\le D}\frac{I_{j+t}(\xi+t)}{j+t}
                                      -(m_{D+t}-m_J)\right].
```

The sum in brackets before subtracting its deterministic term decreases in t, since the avoidance requirements can only increase for fixed j. Its expected decrease is at most
$\sum_{J<j\le J+H}V(j)/j\ll H/(J\log J)$, by telescoping. The subtracted term varies by $O(H/D)$. Thus the expected maximum change of the bracket from its initial value is $O(H/(J\log J))$ in the limit, using convergence in $L^1$ at this fixed finite set of times for each Y. Apply (12).

**Integer record.** Write $S=\log N$ in this paragraph. Choose the fixed constant $\lambda>0$ in J small enough in terms of the fixed bound in the theorem that $J+H\le S/10$ for large Y. Then $\prod_{q\le J+H} q\le N^{1/4}$ by the prime number theorem. The uniform integer n can be coupled to $\xi$ with the same residues through $J+H$ except with probability at most $N^{-3/4}$, by counting a progression. On this coupling event (4) agrees for n and $\xi$, as do all target coordinates.

At time zero [A moving center, (2)][M] gives a deterministic function F and a cutoff $D=\exp(S^{1/6}(\log S)^{1/3})$ with

```math
\mathbb E|L(n)-F(\log n)-R_D(n)|^2\ll e^{-c S^{1/6}}.
```

Also

```math
\mathbb E|R_D(n)-R_J(n)|^2
                       \ll \log J/J+e^{-c S^{1/6}}.               \tag{13}
```

Indeed expand the square. For every one- or two-test probability through D use [the sieve (5)][M] with at most two forbidden classes per prime, obtaining the independent-residue value with absolute error $O(e^{-cS/\log D}+N^{-1/2})$. The sum of the absolute weights is $O((1+\log D)^2)$. Use [T, (15)][T] at J and D. Finally $F(\log n)=F(S)+O(1/S)$ by [M, (1)][M]. This and (12) give the claimed initial approximation by $S_0+F(S)-m_J$ on the coupling.

The residual uncentered tail

```math
\sum_{J<j<n}\frac{I_{j+t}(n+t)}{j+t}
```

again decreases in t. Its expected decrease through H from changing the weights alone is $O(H/(J\log J))$: each starting indicator is bounded by the test $n\not\equiv j\bmod q$ at all primes through J, having probability $O(1/\log J)$ by [M, (5)][M]. For a lost indicator there must be a prime $j<q\le j+H$ with $n\equiv j\bmod q$. For each q there are at most H such indices j, with $1/j\le 2/q$. Thus the additional expected loss is at most

```math
\ll H \sum_{J<q\le 3N}\frac1q\left(\frac1q+\frac1N\right)
                          \ll \frac H{J\log J}+\frac{H\log N}N
```

by the elementary upper bound on the prime counting function. By (12) this proves the simultaneous approximation.

In either case, robust success for the original record on a coupling with discrepancy $\le\varepsilon/(2Y)$ implies robust success at radius $\varepsilon/(2Y)$ for (4), by applying the original decoder after adding the deterministic constant. The targets and allowed side information agree. For the stationary case one can directly intersect the given measurable success set with the event of small discrepancy and use the same cube averaging, since that event transfers the error balls there. This requires no measurability of a projected success set. For integers the coupled finite states already suffice. The finite-record result now proves the theorem. $\square$

[D]: decoding-prime-residues-from-rough-increments.md
[B]: https://arxiv.org/pdf/1908.08613v3#page=5
[T]: two-questions-on-shifted-rough-numbers.md
[M]: a-moving-center-for-the-self-rough-sum.md
