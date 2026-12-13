# The second term for spread Pratt height
## A logarithmic correction, bounded fluctuations and the right tail

> **导读**　固定 0<θ<1，每步只走到 p−1 的不超过 p^θ 的素因子，按边数记最长链。T=log log X，d=1+e log(1/θ)。素数起点与整数各素因子取最大值这两种模型，中心都是 (eT−1.5 log T)/d，偏差在概率意义下有界。本文给出双侧指数上界，并在远离硬端点的区间把右尾定到常数倍。θ≤1/2 时不加分布假设；θ>1/2 时用 (4)。这里不含 θ=1 的完整 Pratt 树；未将一处的不同子树视为独立。本文为研究稿，未经同行评议。

### 1. Statements

Take either a uniform prime or a uniform integer in $(X,2X]$. Put

```math
L=\log X,\qquad T=\log L,\qquad
   a=\log(1/\theta)>0,\quad d=1+ea,\quad x_*=\frac{e}{d},
              \qquad e=\exp(1),
```

where $0<\theta<1$ is fixed. From a prime $p$ allow a link to a prime $q$ if $q\mid p-1$ and $q\le p^\theta$. Write $H$ for the largest number of successive links from the sampled prime. For an integer, take the maximum over its prime factors, without charging a link to choose a factor. In particular a prime has the same height under either convention.

**Theorem 1.** For $0<\theta\le1/2$, without additional distribution assumptions, we have

```math
H=m(T)+O_{\mathbb P}(1),\qquad
                m(T)=x_* T-\frac{3}{2d}\log T.                    \tag{1}
```

In fact $\Pr(|H-m(T)|\ge u)\ll_\theta\exp(-c_\theta u)$ uniformly for $u\ge0$, so the error is bounded in every fixed absolute moment. For each fixed $1/2<\theta<1$ the same assertions hold under the progression input below.

**Theorem 2.** Under the same conditions, define

```math
\begin{split}
 g_n(j)&=\tfrac32\log\frac{n+1}{n-j+1},\\
 b&=\max(e,n/(T-an)),\qquad l=\log(b/e),\\
 Z&=g_n(n)+(1+l)n-b(T-an).
 \end{split}                                                       \tag{2}
```

For any fixed $0<\epsilon<1/a$, uniformly for positive integers $n\le(1/a-\epsilon)T$ with $Z\ge0$,

```math
\Pr(H\ge n)\asymp_{\theta,\epsilon}
                                              (1+Z)\exp(-Z).        \tag{3}
```

Constants may also depend on the assumed distribution estimate where used. In particular:

* For $0\le u\le C\sqrt T$, $\Pr(H\ge m(T)+u)\asymp_{\theta,C}(1+u)e^{-du}$.
* For $x=n/T$ in a compact subinterval of $(x_*,1/a)$, this probability at height $n$ is of order

```math
T^{-1/2}\exp\{T x(1+\log(1/x-a))\}.
```

Here and below logarithms are natural. For the first consequence observe that $Z=dn-eT+g_n(n)$ on the lower branch, and on the upper branch it equals $n\log(n/(e(T-an)))+g_n(n)$. Taylor expansion at $x_*T$ gives $Z=du+O_{\theta,C}(1)$, including rounding. If $Z<0$ use monotonicity and a bounded increase of the threshold. The second consequence follows by direct substitution.

**Input.** For every $A>0$, some $B>0$ gives

```math
\sum_{q\le X^\theta(\log X)^{-B},\ q\ {\rm prime}}
       \max_{y\le 2X}\left|\pi(y;q,1)-
              \frac{\operatorname{li}(y)}{q-1}\right|
                                \ll_A X(\log X)^{-A} .               \tag{4}
```

This is classical Bombieri–Vinogradov for $\theta\le1/2$ and implied by Elliott–Halberstam for fixed $\theta<1$; see [Ford–Konyagin–Luca, (1.1)][BV]. We use classical Bombieri–Vinogradov on composite moduli also in §8. We do **not** assume a distribution hypothesis for the product of two large children.

**Scope and comparisons.** Compare [Ford–Konyagin–Luca, Theorem 3(a)][FKL] and the preprints of [Bansemer–Breyer][BB] and [their companion][BC] for the first-order scale and spread bounds. We use neither preprint as an input. The logarithmic correction and the use of constrained paths are motivated by branching random walks; see e.g. [Addario-Berry–Ford, Theorems 1.1–1.2][AB]. Our proof does not assert an independent offspring law. It uses one-path comparison up to the first fork, then a fractional moment at that fork, with an arithmetic estimate on the event that one specified branch even has a competing branch of the relevant size. We do not obtain [the conjecture for the full Pratt tree][CONJ]: $\theta=1$ is excluded, and all constants may deteriorate there. No priority claim is made.

### 2. Elementary walk estimates

Write $Y_i$ for the walk starting at zero with independent increments of law $\mathrm{Exp}(1)-1$, and use $g_n$ of (2). For bounded $l\ge0$, $z\ge0$, the reference boundary at step $j$ is

```math
B_j=g_n(j)+lj-z .
```

All estimates below allow fixed bounded changes in barriers and unit endpoint intervals.

We give details of a survival estimate. For either this walk or its negative $W$, any fixed $c\ge0$, and $s,t\ge0$, the probability of

```math
W_j\ge-s-c\log(1+j)-tj
                                    \quad(1\le j\le k)
```

is $\ll_c\min(1,(1+s)((k+1)^{-1/2}+t))$. Indeed let $P_j$ be the probability to survive to $j$, $P_0=1$, and $h(j)=c\log(1+j)+tj$. At the first failure the mean overshoot is at most one, by the lower bound on the increments or the memorylessness of the exponential. Stopping the mean-zero walk at that failure or $k$, the expectation of $W_k+s+h(k)$ on survival (unnormalized) is at most

```math
s+1+\sum_{j=1}^k(h(j)-h(j-1))P_{j-1}=D_k.
```

The density after $r\ge1$ steps is $O(1/\sqrt r)$ by the gamma formula and Stirling. Thus, using the last half of the steps to estimate the interval $0\le W_k+s+h(k)\le\eta\sqrt k$, we have

```math
P_k\ll\eta P_{\lfloor k/2\rfloor}+D_k/(\eta\sqrt k).
```

A sufficiently small fixed $\eta$ gives $P_k\ll D_k/\sqrt{k+1}$ by induction. Hence $D_k\le (s+1)\exp(O(\sum_{j\le k}(h(j)-h(j-1))/\sqrt j))$, which is $O_c(s+1)$ for $t\sqrt k\le1$. For larger $k$ use the initial $\lfloor t^{-2}\rfloor$ steps only.

Suppose $z\ge nl$. The probability of staying above $B_j-O(1)$ through $i\le n$ and ending within $O(1)$ of $B_i+w$, with $w\ge0$, is

```math
\ll\frac{(1+z)(1+w)}{(i+1)^{3/2}}.             \tag{5}
```

In fact use the first third with flat barrier $-z-O(1)$, the reversed last third with barrier $-w-O(1)-\tfrac32\log(1+j)-lj$, and the middle for its density. These are independent tests on the two ends followed by an interval test in the middle. With $r=\sqrt{i+1}$ the product of the two survival bounds is
$\ll \min(1,(1+z)/r)(1+w)(1/r+l)\ll (1+z)(1+w)/r^2$
since $il\le z$. Bounded $i$, including zero, cause no problem. Without the condition $z\ge nl$, we will also use the flat-slope estimate at $l=0$, for every $z\ge0$.

Conversely if $z\ge4$ and $|g_n(n)+ln-z|\le\sqrt n$, then

```math
\Pr(Y_j\ge B_j,\ 1\le j\le n,\quad B_n\le Y_n\le B_n+1)
                           \gg \frac{1+z}{(n+1)^{3/2}} .             \tag{6}
```

The endpoint interval alone costs $\asymp(n+1)^{-1/2}$, for large $n$, by the gamma density. Condition on the endpoint there; the increments are cyclically exchangeable. Subtract each increment from $l+g_n(n)/n$. The resulting increments have a common upper bound and positive total at least $z-1$. In reverse order, at least $\gg 1+z$ cyclic cuts have all partial sums nonnegative. Indeed extend periodically in both directions and take the future infimum of the partial sums. It increases by the total in a period, each jump is bounded by the upper step bound, and just before a jump the walk is at its future minimum. Returning to forward order, every corresponding cut has $Y_j\ge (l+g_n(n)/n)j-z\ge B_j$, by convexity. This proves (6).

### 3. From primes to volumes, stopping at the first error

We first work on prime cells

```math
I_i=(2^{i+\gamma},2^{i+1+\gamma}],\quad
 u_i=(i+\gamma)\log2,\quad v_i=\log u_i,\quad
               \Delta_i=v_{i+1}-v_i .
```

The common phase $0\le\gamma<1$ is arbitrary and all estimates are uniform in it. On each use the probability measure proportional to $1/p$ on primes, denoting its expectation by $\mathbb E_i$. It is comparable with uniform prime sampling with absolute constants. Put $H_i'=\sum_{p\in I_i}1/p$. The prime number theorem with its classical error gives $H_i'=\Delta_i(1+O(1/u_i))$.

Choose once for all a large exponent $A$ with $a A>4$. With $B$ sufficiently large, call $j$ a safe child cell of $i$ if

```math
u_{j+1}\le\theta u_i-B\log u_i .
```

Call it possible if $u_j\le\theta u_{i+1}$; all other cells are irrelevant. We use a large fixed lower cutoff $u_i\ge U/2$ for every cell, and only consider large $U$. Safety implies the desired size restriction throughout the two cells.

For any test $0\le F(q)\le C u_i^2$ on child primes in safe cells,

```math
\mathbb E_i\sum_{\substack{q\mid p-1\\{\rm safe}}}F(q)
  =\sum_{j\ {\rm safe}} H'_j\,
                   \mathbb E_j\!\left(\frac{q}{q-1}F(q)\right)
                        +O(u_i^{-A}).                              \tag{7}
```

This follows by (4) at a sufficiently high exponent and partial summation with $1/p$, since $H_i'\asymp1/u_i$. In replacing the population by its PNT main term the error is also negligible by $\sum_{q\le 2^{i+1+\gamma}}1/(q-1)\ll\log u_i$. For possible but unsafe cells the corresponding contribution is at most $C_\theta\sum H'_j\mathbb E_j F$, by Brun–Titchmarsh. This latter estimate only costs a constant on the thin edge, **not** on a full step.

We spell out how (7) is iterated. A prefix has cell indices $i_0,\ldots,i_j$; its score is

```math
S_j=b(v_{i_0}-v_{i_j}-aj)-j,\qquad S_0=0 ,
```

where $e\le b\le b_{\max}$ is fixed for the entire calculation. We test constraints on the successive cells, possibly depending on the previous indices. At a stopping prefix take a nonnegative payoff depending also on the final prime. Suppose the actual sum of descendant payoffs at every prime along the recursion is $\ll u_i^2$. Ordinary path counts satisfy this: in any one generation the sum of the log labels, with repetitions, is at most the initial log, since the children at a vertex are distinct. We will check the same requirement at a fork.

For upper bounds assign each step from $i$ to $j$ mass

```math
(1+C/u_j)\Delta_j
   \begin{cases}
   1 &\text{safe},\\
   C_\theta &\text{possible but unsafe}
   \end{cases}                                                       \tag{8}
```

with suitable constants at least one. For a lower bound use only safe cells and $(1-C/u_j)\Delta_j$. The main term is computed with the product of these masses and the harmonic-cell average of the terminal payoff. To this add for an upper bound, or subtract for a lower bound, the following error: at **each nonterminal prefix**, take the product mass so far times $O(u_{i_j}^{-A})$ and sum. This rule follows by applying (7) to the actual continuation first, then expanding the expectations in its main term. Thus no prime-distribution estimate is applied to an accumulated error and the errors do not require any uniform lower bound on the density of the tested sublists. A sum over separate terminal indices can simply pay the prefix errors with the corresponding multiplicity.

Here is a precise volume comparison for these rules. On the upper side place disjoint intervals of lengths $\Delta_j$ or $C_\theta\Delta_j$, according to (8), consecutively from zero in decreasing order of possible child index. For a point $t$ of the interval for $j$,

```math
|t-(v_i-a-v_j)|\ll \frac{\log u_i}{u_i}+\frac1{u_j}.
```

Indeed the top discrepancy is $O(1/u_i)$, the unsafe cells occupy width $O((\log u_i)/u_i)$, and the remaining lengths telescope. Use all possible cells down to the cutoff before imposing any other tests. All indices decrease geometrically in $u$, since $\theta<1$ is fixed. Thus along any prefix the total error in its scores on replacing the steps by $bt-1$ is $O((\log U)/U)$. The product of the smooth correction factors in (8) is $1+O(1/U)$. Consequently prefix masses are bounded by the corresponding Lebesgue volumes in the $t$'s with score constraints widened by, say, one and an absolute constant factor.

For the lower comparison, starting in cell $i$, assign $t\ge0$ to the unique $j$ with

```math
v_i-a-t-C'\frac{\log u_i}{u_i}\in[v_j,v_{j+1})
```

as long as we stay above the cutoff. Here $C'$ is sufficiently large, so the child is safe; the length assigned to any cell is at most $\Delta_j$. Again the score changes by $O((\log U)/U)$ in total. In particular this construction is valid on ideal paths ending at continuous log size at least $U\exp(2/b)$: earlier sizes are larger by at least $e^a$ per step, and the cumulative discrepancy up to a first attempted exit is smaller than the margin, for $U$ large. Equivalently, before that exit the shift of the next continuous log-log coordinate is $O((\log U)/U)$, and rounding down its log size loses at most $\log2$.

Under Lebesgue volume the transformed scores $Y_j=\sum_{\nu\le j}(bt_\nu-1)$ are evaluated by the centred walk of §2 with weight

```math
dt_1\cdots dt_j
                               =e^{Y_j-lj}\,d\mathbb P,\qquad
                                    l=\log(b/e).                    \tag{9}
```

This is a change of density on a single path; it postulates no arithmetic independence.

### 4. Prefix and continuation estimates

Fix $n$, $b$ and the root cell. In this section put $T_0=v_{i_0}$, and suppose $z\ge nl$ and

```math
z=g_n(n)+(1+l)n-b(T_0-\log U-an)+O(1).                   \tag{10}
```

The bounded error here will be zero or four. Use the barriers $B_j=g_n(j)+lj-z$ of §2, call $S_j-B_j$ the slack and require

```math
u_{i_j}\ge (U/2)e^{a(n-j)}                         \tag{11}
```

at each step. This is necessary for any actual path ending in a cell of log size at least $U$, by the definition of spread and cell widths. The requirement implies the following upper bound on slack, with $r=n-j$:

```math
S_j-B_j\le (1+l)r+\tfrac32\log(r+1)+O(1).           \tag{12}
```

For error estimates below enlarge $A$ in §3, if necessary, to have $a A>4+l_{\max}$, where $l_{\max}=\log(b_{\max}/e)$, before fixing $B$ and $U$.

Use paths with slacks at least a fixed negative constant. For slacks at $j$ in $[w,w+1]$, the upper product mass of these prefixes is

```math
\ll (1+z)(1+w_+)e^{-z+w}
                            \frac{e^{g_n(j)}}{(j+1)^{3/2}},
                            \qquad w_+=\max(0,w),                  \tag{13}
```

by (5), (8)–(9), with the harmless enlargement of barriers. This includes $j=0$. It also applies to a first passage below the barrier at step $j$ if the overshoot is bounded. In particular the **total error** of §3 for these prefixes, even with multiplicity $n-j+1$ at step $j$, is

```math
\ll U^{-A}(1+z)e^{-z}.                    \tag{14}
```

Indeed by (11) the error is $\ll U^{-A}e^{-a A r}$ per unit prefix mass. Sum (13) over the unit intervals allowed by (12); the added cost is at most $(1+r)^{O(1)}e^{(1+l)r}$. Finally

```math
\sum_{j=0}^n\frac{e^{g_n(j)}}{(j+1)^{3/2}}
        =\sum_{j=0}^n\left(\frac{n+1}{(j+1)(n-j+1)}\right)^{3/2}
                          \ll 1.                                   \tag{15}
```

All constants used in (13)–(14) are independent of sufficiently large $U$.

We need also the estimate from an intermediate cell, with the prefix indices fixed. If the current slack at $i$ is $w\ge-O(1)$, the average number, for a harmonic prime in that cell, of continuations satisfying (11), keeping slack at least a fixed negative constant and ending within bounded slack at $n$, is

```math
\ll(1+w_+)e^{-7w/8}.                       \tag{16}
```

To prove it, restart the walk at that cell with length $m=n-i$, using $g_n(i+j)-g_n(i)=g_m(j)$. Its new barrier is $g_m(j)+lj-w$. The condition $w\ge lm$ is not available.

For a relative prefix of length $j$ ending at new slack $v\ge-O(1)$ in a unit interval, its product mass is at most

```math
C(1+w_+)(1+v_+)e^{-7w/8+v}
                                      \frac{e^{g_m(j)}}{(j+1)^{3/2}}.
                                                                    \tag{17}
```

In (9) tilt the centred exponential increments with density multiplier $\exp(tY_j-j\Lambda(t))$, where

```math
t=\min\{l/(1+l),1/8\},\qquad \Lambda(t)=-t-\log(1-t).
```

The new mean is $l'=t/(1-t)$, and the walk after centering and division by $1+l'$ again has the original law. Besides the weight $O(e^{g_m(j)-w+v})$, changing the probability in (9) costs at most

```math
O\big(\exp\{tw-j(tl-\Lambda(t))\}\big),
```

using $g_m(j)\ge0$ and the lower bound on $v$. If $l'=l$, then $tl-\Lambda(t)\ge0$. The centred walk now has the flat-slope version of (5), with $g_m$ divided by $1+l$, a change allowed by the very same reversed logarithmic bound in its proof. This gives (17). If $l'<l$, then $tl-\Lambda(t)$ is bounded below by a positive absolute constant, so even ignoring all walk restrictions gives the factor $(j+1)^{-3/2}$. This proves (17) in either case. At $j=m$ the quotient $e^{g_m(j)}/(j+1)^{3/2}$ is one. The prefix errors are absorbed exactly as in (14), since (11) and (12) depend only on the remaining length and hold on the same histories. This proves (16).

### 5. A fractional moment at one fork

Here is the arithmetic estimate for competing branches. Given a parent cell $i$, put $u=u_i,\ R=e^u$, and give primes $q\le R^\rho$ arbitrary nonnegative weights $F_q$, where $\theta<\rho<1$ is fixed. Write $D=\sum F_q/q$. Then

```math
\mathbb E_i\sum_{q\mid p-1} F_q
          \left(\sum_{\substack{r\mid p-1\\ r\ne q}}F_r\right)^{1/3}
                               \ll_\rho D^{4/3}.                    \tag{18}
```

All children here denote primes. By nonnegativity the weights can be zero for all excluded labels.

Group the ordered pairs by dyadic size
$\nu\asymp (1+\log(2R/(qr)))/u$; only $qr\le2R$ need be included, so $1/u\ll\nu\ll1$. On one bin

```math
\mathbb E_i\sum_{q,r\mid p-1}^{\rm bin} F_q F_r\ll D^2/\nu .
```

Indeed Brun–Titchmarsh gives the required bound $O(1/(\nu qr))$ for a pair with $2R/(qr)\ge2$, and direct counting gives it in the tiny remaining range. We also have

```math
\mathbb E_i\sum_{q\mid p-1} F_q\,
      {\bf1}_{\{\text{some competitor }r\mid p-1\text{ in this bin}\}}
                                  \ll \nu D .                       \tag{19}
```

For $\nu$ bounded away from zero, this is single-modulus Brun–Titchmarsh. For small $\nu$ fix $q$ and write $p=mqr+1$, $m\le\exp(C\nu u)$. Take the small-bin threshold so that $mq\le R^{(1+\rho)/2}$. A two-linear-form upper sieve on $r,mqr+1$, up to $2R/(mq)$, gives

```math
\ll_\rho \frac{R}{mq\,u^2}
                                           \frac{mq}{\varphi(mq)}
```

possibilities at each $m$. For instance use [Ford–Konyagin–Luca, Lemma 5.1][S]: off primes dividing $mq$ the roots are distinct, the singular product is $O(mq/\varphi(mq))$, and the sum of $(\log p')/p'$ on primes dividing $mq$ is $O(\log(2u))$ by splitting at $u^2$. The parity obstruction when $mq$ is odd precludes a pair of large primes. Since $\sum_{m\le V}1/\varphi(m)\ll1+\log V$ by expansion over squarefree divisors, division by the prime population gives $O_\rho(\nu/q)$. This proves (19).

On the measure weighting a parent and a present child by $F_q$, Hölder between (19) and the pair bound costs

```math
O((\nu D)^{2/3}(D^2/\nu)^{1/3})
                                =O(\nu^{1/3}D^{4/3}).
```

Subadditivity of the cube root and geometric summation prove (18). In contrast, the pair bound by itself is not summable as $\nu$ decreases.

### 6. Upper and lower probabilities in a root cell

At first fix $b$ anywhere in $[e,b_{\max}]$, not necessarily the optimizer of (2), and let

```math
Z_0=g_n(n)+(1+l)n-b(T_0-an).
```

If $z=Z_0+b\log U\ge nl$, the probability of a path of length $n$ ending above the cell floor $u_{i_n}\ge U$ is

```math
\ll(1+z)e^{-z}.                    \tag{20}
```

Indeed its score at $n$ is at most $B_n$, so there is a first weak passage under the boundary. Prior slacks are positive and the overshoot is bounded: each score increment is at least $-1-O(1/U)$ and each barrier increment at most $l+\tfrac32\log 2$. Impose (11) through the passage. Use (13) on the bounded slack interval at the crossing and sum by (15), with (14) covering all errors. If the initial slack is zero, the probability bound is trivial. This proof counts prefixes, not descendants of a failed prefix.

Now take $T=T_0$, $b$ as in (2) with $Z_0\ge0$, $b\le b_{\max}$. For the lower bound use

```math
z=Z_0+b\log U+4,\qquad z\ge nl,\qquad
                  B_n=b(T_0-\log U-an)-n-4 .
```

If $b>e$ the last expression is $-b\log U-4$; otherwise $0\le e(T_0-an)-n\le g_n(n)$. Thus $|B_n|\le\sqrt n$ once $U$ is fixed and $n$ sufficiently large.

Count by $N$ the safe paths satisfying (11), with every slack at least $-1$ and final slack in $[-1,2]$. All end above the floor. By (6) and (9) the ideal volume with slacks nonnegative and final slack in $[0,1]$ is

```math
\gg e^{g_n(n)-z}\frac{1+z}{(n+1)^{3/2}}=(1+z)e^{-z}.
```

Every point of this ideal set ends at continuous log size at least $U\exp(3/b)$, so the lower comparison of §3 applies. Taking $U$ large enough makes (14) less than half the resulting bound. On the upper side use (13) at $j=n$. We obtain

```math
\mathbb E_{i_0}N\asymp (1+z)e^{-z}.           \tag{21}
```

We claim

```math
\mathbb E_{i_0}N^{4/3}\ll(1+z)e^{-z}.         \tag{22}
```

For each successful path, partition the other paths according to the first vertex at which the **next** steps differ, using the sum of the cube roots of the part sizes as an upper bound for the cube root of their total. Charge the identical path separately by one. This bounds $N^{4/3}$ by $N$ and a sum of fork contributions. At a specified depth $j<n$, follow one common prefix and, at its last prime $p$, take $F_q$ to be the number of successful completions after using child $q$. These depend on that child and the prefix cells, not on the particular $p$ in the current cell, since we used safe cells. Thus the fork contribution there is the integrand of (18), **even if later portions meet**. When propagating this contribution down the common prefix the pointwise bound needed for (7) holds: the number of path pairs with this first split is at most the square of the number of possible continuations, and a nonnegative integer is at least its cube root.

If the slack at the parent cell $i=i_j$ is $w\ge-1$, then

```math
\sum_q F_q/q\ll(1+w_+)e^{-7w/8}.               \tag{23}
```

In fact, in a safe child cell $r$ write $t=v_i-v_r-a\ge0$. The slack changes by $bt-O(1)$, so (16) gives the bound on the harmonic child average with an additional factor $O((1+t)e^{-7bt/8})$. The sum with weights $H'_r$ of these factors is bounded, by the consecutive log-log intervals of lengths $\Delta_r$. Excluded child cells contribute zero.

Use (18) at the split, then (13) on the common prefix, summing its slack in unit intervals. The sum is bounded by a constant times

```math
(1+z)e^{-z}
 \sum_{j=0}^{n-1}\frac{e^{g_n(j)}}{(j+1)^{3/2}}
                \sum_{w=0}^{\infty}(1+w)^{7/3}e^{(1-7/6)w}.
```

The bounded negative slack interval is included at $w=0$. This is finite uniformly by (15). Earlier errors are covered by (14), because each prefix can be charged at most once per possible later split index. This proves (22), and Hölder now gives

```math
\Pr_{i_0}(N>0)\ge
                  \frac{(\mathbb E_{i_0}N)^4}
                       {(\mathbb E_{i_0}N^{4/3})^3}
                           \gg (1+z)e^{-z}.                         \tag{24}
```

### 7. Passing to height and to integers

For a prime root choose the phase so that $T_0=T$. The lower bound follows from (24), as $z-Z$ is bounded. For the upper bound choose a fixed integer $c_U$ with $\theta^{-c_U}\log 2\ge 2U$. Any spread path of length $n$ has, at depth $n'=n-c_U$, log size at least $2U$, hence cell log size at least $U$, for $n\ge c_U$. Use (20) at $n'$, retaining $b,l$ from $n$. Its parameter is

```math
z'=Z+b(T-T_0)+b\log U-(1+l+ab)c_U+g_{n'}(n')-g_n(n).
```

For $T_0=T$ this is $Z+O_{\theta,\epsilon,U}(1)$. It is at least $n'l$ except possibly when $Z$ is bounded: if $l>0$, $Z-nl=g_n(n)$ tends to infinity, and if $l=0$ the claim is immediate. In the bounded exceptional range use the trivial upper bound. Since $U$ was fixed in terms of the theorem parameters, this proves (3) for prime sampling, replacing the harmonic law by the comparable uniform one.

For integers a prime factor $p$ occurs with probability at most $3/p$. Keep the same $b,l$ as for size $X$ and use (20) at $n'$ on each prime cell with $u_i\le L+\log 2$. Cells below the large cutoff cannot contribute once $n$ grows. Here $T_0=v_i$; the added term $b(T-v_i)$ is nonnegative up to $O(1/L)$. We can again suppose $Z$ exceeds a sufficiently large constant. Summing the upper bounds costs at most a constant times

```math
(1+Z)e^{-Z}\sum_{u_i\le L+\log 2}
            \Delta_i (1+|T-v_i|)e^{-b(T-v_i)}
                    \ll(1+Z)e^{-Z},                               \tag{25}
```

where the sum starts at the cutoff. For the lower bound use complete cells in $X^{0.6}<p\le X^{0.8}$. These prime divisors are mutually exclusive and each occurs with probability $\gg1/p$. The prime result applies with its own optimizing $b$ on each such cell, since $v_i=T-O(1)$, $n/v_i$ is still bounded away from $1/a$, and the corresponding $Z$ is between $Z$ and $Z+O(1)$. Indeed its derivative with respect to $T$ is $-b$ on both branches. The cells have total harmonic prime mass $\gg1$. This proves Theorem 2.

For the exponential upper tail in Theorem 1 one may use (20) and the same floor removal and summation with $b=e,l=0$ at **all** $n\ge m(T)$, without any upper cutoff on $n/T$. The unshifted parameter $g_n(n)+dn-eT$ is at least $d(n-m(T))-O_\theta(1)$. The bounded range is harmless, and the factor $1+z$ is absorbed into a smaller exponential.

### 8. Amplification for the other tail

A consequence of (24) is an absolute-in-scale positive probability, depending on $\theta$, that the height from a prime in a cell of log size $u_i$ is at least $m(v_i)$. Indeed use a bounded increase of that threshold to have $Z\ge0$; keep the change bounded as $i$ grows. Call such primes good, using the threshold $m(v_i)$.

It suffices to treat $s$ large with $s\le m(T)$, aiming for height at least $m(T)-s$. In a fixed grid take all good primes in complete cells inside the band

```math
L\exp(-s/(4x_*))\le\log q\le L/(As).
```

Here $A$ is a sufficiently large constant to be fixed. The lower endpoint is at least $L^{3/4}$, and every such prime has height at least $m(T)-s/4$, by the formula for $m$. The links from the prime root satisfy the spread bound. Write $w_q=1/(q-1)$ or $1/q$ for prime or integer sampling, respectively. By the good proportion in each cell and the prime number theorem, $\mu=\sum w_q$ over this list satisfies $c s\le\mu\le C s$ once $s$ is large enough in terms of $A,\theta$. Here $c,C$ may be fixed independently of $A\ge1$, since the log-log width is $s/(4x_*)-\log(As)$.

Apply even Bonferroni to the absence of all these divisors of the predecessor of the root, or of the integer itself. Truncate at $k=2\lceil K s\rceil$, with $K$ large in terms of $C$, and take $A$ large in terms of $K$. Every product modulus in the expansion is at most $\exp(kL/(As))< X^{1/3}$ and occurs only once. The total error in replacing the divisibility probabilities by products of the $w_q$ is $O(L^{-2})$ by classical Bombieri–Vinogradov or $O(X^{-2/3})$ by rounding. Thus the probability of no hit is at most

```math
e^{-\mu}+\frac{\mu^{k+1}}{(k+1)!}+O(L^{-2})
                                   \ll e^{-c' s}.
```

The truncation cost here is the first omitted elementary symmetric sum in the independent model, at most the indicated factorial expression. Any hit suffices, with no assumption on independence of descendant trees. This proves the lower-tail assertion and completes Theorem 1. $\square$

[BV]: https://arxiv.org/pdf/0904.0473#page=2
[FKL]: https://arxiv.org/pdf/0904.0473#page=5
[S]: https://arxiv.org/pdf/0904.0473#page=12
[CONJ]: https://arxiv.org/pdf/0904.0473#page=6
[AB]: https://arxiv.org/pdf/1012.2544#page=3
[BB]: https://aixiv.online/abs/2612.03055
[BC]: https://aixiv.online/abs/2612.03111
