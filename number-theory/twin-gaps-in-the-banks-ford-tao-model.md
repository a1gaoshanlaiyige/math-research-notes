# Twin gaps in the Banks–Ford–Tao model
## A pattern sieve, a log-count law and the two extremal limits

> **导读**　Banks、Ford 与 Tao 在 §1.7(3) 问随机筛模型中的双生起点最大间隙。这里把其上、下极限分别化为一个确定性区间筛的下、上极限，并给任意固定可容许星座的大隙对数计数和第 j 大隙。筛极值本身尚未求出；不涉及真实双生素数间隙。本文为研究稿，未经同行评议。

### 1. The question and the result

At every prime p, independently, delete one uniform residue class $a_p\bmod p$. Write

```math
S_z=\{m\in\mathbb Z:m\not\equiv a_p\bmod p\ (p\le z)\},\qquad
 V(z)=\prod_{p\le z}(1-1/p).
```

For $t\ge e^2$ let $z(t)$ be the largest prime for which $V(z(t))^{-1}\le\log t$. The [Banks–Ford–Tao model, (1.7)–(1.10)][B] is

```math
\mathcal R=\{m\ge e^2:m\in S_{z(m)}\}.
```

In particular one random class per prime is used **globally**, not resampled for different windows.

Fix $A\subset\mathbb Z_{\ge0}$ of size $k\ge2$, with $\min A=0,\ \max A=h$, admissible in the sense that $\nu(p)=|A\bmod p|<p$ for every prime. Put

```math
\mathcal R_A=\{m:m+A\subset\mathcal R\},\quad
 \mathfrak S(A)=\prod_p\frac{1-\nu(p)/p}{(1-1/p)^k},\qquad
 \kappa_k=(k+1)^k e^{-k\gamma}.
```

Here $\gamma$ is Euler's constant. In [§1.7(3)][O], Banks, Ford and Tao ask in particular about the largest gaps for $A=\{0,2\}$. We give a deterministic extremal problem governing these gaps, including the exact lower and upper limits at the cubic-log scale. More generally we count large gaps, on the logarithmic scale, for every such A.

For integers $y\ge3$ define

```math
\begin{split}
 w=w(y)&=(y/\log y)^{1/(k+1)},\\
 W_A(y)&=\min_{(a_p)_{p\le w}}\#\{i\in[0,y]\cap\mathbb Z:i+A\subset S_w\},\\
 D_A(y)&=W_A(y)(\log y)^k/\kappa_k,\qquad
 R_A(y)=W_A(y)(\log y)^k/y .
 \end{split}                                                     \tag{1}
```

The minimization still deletes **one** class for p; the resulting exclusions on starts are the translate $a_p-A$, not arbitrary k classes. For twins the cutoff is $(y/\log y)^{1/3}$ and $\kappa_2=9e^{-2\gamma}$.

Use the [empty-interval convention][Gap] for $G_A(x)$: the largest $b-a$ for integer $1\le a\le b\le x$ with no point of $\mathcal R_A$ in $[a,b]$. Let $N_A(x,y)$ count **distinct gaps between consecutive points** of $\mathcal R_A$ up to x, both endpoints included in the record, of distance at least $y+2$. Repetitions of a distance count separately. Set $L=\log x$, and use $\log_j$ for j iterates of the natural logarithm.

**Theorem 1.** Almost surely, for each $c>0$ and $0<\varepsilon<1$, with some deterministic $\delta=\delta(A,c,\varepsilon)>0$, the following hold for all sufficiently large x and all integers

```math
c L^{k+1}\le y\le \delta L^{k+1}\log L/\log_2 L:
```

```math
\begin{split}
 \left|\frac{\log(1+N_A(x,y))}{L}
             -\left(1-\frac{D_A(y)}{L^{k+1}}\right)_+\right|&\le\varepsilon,\\
 D_A(y)\ge(1+\varepsilon)L^{k+1}&\ \Longrightarrow\ G_A(x)<y,\\
 D_A(y)\le(1-\varepsilon)L^{k+1}&\ \Longrightarrow\ N_A(x,y)>0 .
 \end{split}                                                     \tag{2}
```

Thus the error in the first line is $o(1)$ on any fixed compact range of positive ratios $y/L^{k+1}$. Also $G_A(x)\ll_A L^{C_k}$ eventually, with finite $C_k$ depending only on k.

**Theorem 2.** Almost surely, with the reciprocal of zero understood as positive infinity,

```math
\begin{split}
 \limsup_{x\to\infty}\frac{G_A(x)}{(\log x)^{k+1}}
      &=\frac{\kappa_k}{\liminf_{y\to\infty}R_A(y)},\\
 \liminf_{x\to\infty}\frac{G_A(x)}{(\log x)^{k+1}}
      &=\frac{\kappa_k}{\limsup_{y\to\infty}R_A(y)}
        \ \ge\ \frac1{\mathfrak S(A)}.
 \end{split}                                                     \tag{3}
```

For the j-th largest complete gap between consecutive points, with any positive integer $j=j(x)=x^{\alpha+o(1)}$, $0\le\alpha<1$, the same two equalities hold with the right sides multiplied by $1-\alpha$.

These are results for the random model only. In particular they do not give a theorem on the gaps between actual twin primes. We do not evaluate the deterministic extrema in (3), assume they are positive, or claim a first-order equivalent on scales beyond (2). We make no priority claim.

### 2. A uniform local sieve estimate

Use the notation

```math
V_A(s)=\prod_{p\le s}(1-\nu(p)/p)
                \sim\mathfrak S(A)e^{-k\gamma}(\log s)^{-k}.        \tag{4}
```

Indeed $\nu(p)=k$ for $p>h$, so the singular series converges absolutely to a positive number, and we use Mertens' product estimate. In particular $W_A(y)\le(y+1)V_A(w)$ by averaging.

Here and below constants can depend on A. We recall the elementary estimate [Moving center, (5)][M]: in an interval of Y indices with at most k forbidden classes at each prime through s, the proportion avoiding all is

```math
(1+O_k(e^{-c_0 u\log u}))\prod_{p\le s}(1-g(p))
                 +O_k(Y^{-1/2}),\qquad u=\log Y/\log s
```

for u sufficiently large in terms of k, where $g(p)$ is the fraction forbidden. This is just truncated inclusion-exclusion on consecutive prime ranges cut at $s^{2^{-i}}$. It applies on any progression of Y terms with step coprime to the sieving primes by changing to the progression index.

In particular, if all primes through $s=y^\eta$ have been applied, with $\eta>0$ sufficiently small and fixed depending only on k, at most $O(y/(\log y)^k)$ starts remain in any interval $[n,n+y]$. In each single residue class modulo a prime $s<p\le\sqrt y$ there remain at most

```math
O\left(\frac{y}{p(\log y)^k}\right)        \tag{5}
```

such starts: the original progression has length at least $\lfloor\sqrt y\rfloor$, and there are exactly $\nu(q)$ excluded classes at each prime $q\le s$. We can take $\eta<1/(2(k+1))$, so $s\le w$. The same estimate gives a lower bound $\gg y/(\log y)^k$ for the number of starts after sieving **only** through $s=y^\eta$, uniformly over all classes, on taking $\eta$ small enough.

### 3. Through a fixed power of the window

Put $Z=y^{10}$. For a block of starts in $[n,n+y]$ let m be the number surviving through w, and M the number surviving through Z. In this paragraph all starts may be considered, or a fixed subset may be taken, for example only those $\ge\lceil e^2\rceil$. At a common cutoff s, survival of i always means $i+A\subset S_s$.

For each fixed $c,\beta>0$, throughout the range of Theorem 1 with $\delta>0$ sufficiently small in terms of $A,c,\beta$, set

```math
m_*=\frac{L^{k+1}}{(\log y)^k}.
```

Uniformly conditional on **any** classes through w, except with probability at most $\exp(-10L)$,

```math
\left|M-m\,\frac{V_A(Z)}{V_A(w)}\right|
                              \le \beta m_* .                      \tag{6}
```

To see this, first expose the classes through $w'=w(\log y)^3$. By (5), each prime in this extra range loses at most $C y/(p(\log y)^k)$ starts, since only k classes of starts can be hit. By the elementary Chebyshev upper bound summed on dyadic intervals the total loss is

```math
\ll\frac{y\log_2 y}{(\log y)^{k+1}}\ll \delta m_* .
```

This bounds the effect on the conditional mean at Z as well: both the actual and the averaged counts through $w'$ lie in this same interval of possible counts and are then multiplied by $V_A(Z)/V_A(w')$.

Expose the subsequent primes in order and use the martingale of conditional means at Z. At p, writing b for the current count before this exposure and H for the number newly hit, the difference is

```math
-(H-kb/p)\prod_{p<q\le Z}(1-k/q).
```

Indeed $p>h$, and the conditional average of H is $kb/p$. For $w'<p\le\sqrt y$, the sum of the squared uniform bounds from (5) is

```math
O\left(\frac{y^2}{w'(\log y)^{2k}}\right).
```

Its ratio to $m_*^2$ is $o(1/L)$: we have $w\gg_c L/(\log L)^{1/(k+1)}$, $y\ll L^{k+1}\log L$, and $\log y\sim(k+1)\log L$. A martingale bounded-difference estimate thus gives failure probability $\exp(-\omega(L))$ at deviation $\beta m_*/3$, where $\omega(L)/L\to\infty$.

For $\sqrt y<p\le Z$, use $H\ll y/p+1$ and $\mathbb E(H\mid\mathrm{past})\ll y/p$. Each difference is $O(\sqrt y)$ and the sum of conditional variances is $O(y^{3/2}+y\log y)$. The failure probability here is at most

```math
2\exp\left(-c_\beta
                  \frac{m_*^2}{y^{3/2}+\sqrt y\,m_*}\right)
                      =\exp(-\omega(L)).
```

Indeed $m_*\gg y/(\log y)^{k+1}$ and $k\ge2$. For clarity, if centered martingale differences are bounded by B and have total conditional variance at most V, their sum has two-sided tail $\le 2\exp(-c t^2/(V+Bt))$ at t: use $e^u\le1+u+C u^2$ for $|u|\le1$ and iterate the conditional exponential bound with parameter $\asymp t/(V+Bt)$ small enough. For squared deterministic bounds the analogous Gaussian tail used on the previous segment follows by bounding each conditional exponential moment by $\cosh(\lambda B_i)\le\exp(\lambda^2 B_i^2/2)$ by convexity. Choosing $\delta$ for the first segment proves (6).

We record a larger scale for use in counting distinct gaps. With $C_k$ sufficiently large let $y=\lceil L^{C_k}\rceil$, and condition only through $s=y^\eta$ in §2, choosing $C_k\eta>2$. There are $\gg y/(\log y)^k$ surviving starts in each full block (also after discarding at most eight starts). The multiplier $V_A(Z)/V_A(s)$ stays bounded below. The same two martingale estimates, starting directly at s instead of $w'$, give

```math
M\gg y/(\log y)^k                            \tag{7}
```

except with probability $\le\exp(-10L)$ per block. Here the first exponent is $\gg s$, and the second is $\gg\sqrt y/(\log y)^{2k}$.

### 4. A relative comparison for the last primes

In either regime of §3 take a common final cutoff

```math
z=z(x+h)\quad\text{or}\quad z=z(x/2),\qquad
             \theta=\prod_{Z<p\le z}(1-1/p)
                   =(1+o(1))e^\gamma\log Z/L .                      \tag{8}
```

This uses [BFT (1.7)][B] and Mertens' estimate. Throughout §§4–5, condition on all classes through Z. Later prime choices are still independent. We compare survival of **sites**, not of starts.

Consider $r=O_A(y)$ distinct sites and a subset of the late primes such that for every chosen prime the sites are distinct modulo that prime. Write $\theta_0$ for the product in (8) on this subset, assumed to be at most $1/2$. For any event on final survival indicators, the true probability differs from the probability in independent Bernoulli site survival of parameter $\theta_0$ by a multiplicative factor

```math
1+O_A(y^2/Z).                          \tag{9}
```

In particular this works even for exponentially rare events. Compare with the one-block sieve in [BFT, Lemma 6.3][Late]. We give the argument for the form needed here.

In an auxiliary experiment each site is hit independently at p with probability $1/p$, independently for all chosen primes. Condition in this experiment on a particular final vector of surviving and nonsurviving sites. The prime histories of the sites are still mutually independent. A nonsurviving site has conditional probability at most $2/p$ to be hit at p, as the probability of at least one hit was at least $1/2$. Thus except on conditional mass $O(r^2/Z)$ no prime hits two sites. On histories without such a collision, the likelihood ratios of true to auxiliary probabilities at p are

```math
\frac{1-r/p}{(1-1/p)^r}\quad\text{for no hit},\qquad
        (1-1/p)^{1-r}\quad\text{for one hit}.
```

The first is at most one and at least $1-O(r^2/p^2)$; the second is at least one for $r\ge1$. This proves the lower comparison. For the upper comparison discard the no-hit factors, and dominate by multiplying $(1-1/p)^{1-r}$ for every hit, including on collision histories. For each site the unconditional expectation of this product is

```math
\prod_p\left(1+\frac{(1-1/p)^{1-r}-1}{p}\right)
                           =1+O(r/Z)
```

over the chosen primes. The excess over one increases by at most a factor two on conditioning on nonsurvival; on survival it vanishes. Multiply over the r independent histories to get (9) for each vector, hence also for a union. The empty list is immediate.

Apply this to all sites used by the M remaining starts of one block. Their diameter is at most $y+h<Z$. Let $P_n$ be the conditional probability of no start surviving to z in this block. Then

```math
\log P_n=-(1+O_A(\theta))M\theta^k+O_A(y^2/Z).             \tag{10}
```

To verify the independent-site calculation, consider each start in turn. Its success means all k sites survive. Conditioning on earlier failures can only reduce its probability from $\theta^k$: in a product of Bernoulli variables, increasing and decreasing events have nonpositive covariance. This last fact follows by induction on the variables, conditioning on one and using the opposite monotonicities of the two conditional probabilities.

For the opposite inequality condition first only on failures at earlier disjoint translates. These do not affect the start. Given also its success, any earlier overlapping translate still needs at least one new site, so by the same monotonicity its success probability is at most $\theta$. There are at most $k^2$ such translates. Consequently the probability of the current success conditional on all earlier failures is at least $\theta^k(1-k^2\theta)$, by the union bound and bounding the further conditioning denominator by one. Multiplying the successive failure probabilities, taking logarithms and applying (9) proves (10).

### 5. Two separated blocks

For any two blocks in $[1,x]$ whose full site intervals $[n,n+y+h]$ are disjoint, we have the uniform upper bound

```math
\Pr(\text{both blocks empty at }z\mid\text{classes through } Z)
            \le (1+O_A(y^3 L/Z))P_n P_{n'}.                        \tag{11}
```

A collision across blocks need not be impossible. For the site sets used by the two lists at Z let $\mathcal E$ consist of the late primes identifying some pair across the two lists. Each difference is nonzero of absolute value at most $2x$, so $|\mathcal E|=O_A(y^2 L)$. Removing these primes increases the product in (8) only by a relative $O_A(y^2 L/Z)$, and the resulting product is less than $1/2$.

Expose the primes of $\mathcal E$ first. Each hits at most one site in each block, and has probability $O_A(y/p)$ of hitting anything. Let b count the primes that do so, and remove their at most $2b$ hit sites, disabling every translate using a removed site. Apply (9) to the remaining sites and primes. For an upper bound on the probability of joint emptiness in the independent model, decrease the remaining survival parameter to $\theta$. In this last model removal of d sites is the same as conditioning them absent and therefore raises the probability by a factor at most $(1-\theta)^{-d}$. Before removal the independent models on the two disjoint lists factor. The mean extra factor is bounded by

```math
\mathbb E(1-\theta)^{-2b}
                    \le \prod_{p\in\mathcal E}(1+C_A y/p)
                       =1+O_A(y^3L/Z).
```

Apply (9) again to each full list separately for the reverse comparison with its $P_n$, proving (11).

### 6. From empty blocks to actual gaps

First take $x=e^j$, j a positive integer. In (7) choose $C_k>k+2$ also. Use $z=z(x+h)$, at least as large as every cutoff actually needed on any block of starts in $[1,x]$. Ignore starts before $e^2$. If there is no true start then there is none for this common cutoff. By (7), (8), (10) and a union bound over the blocks, with failure probability $O(e^{-8L})$ there is no empty interval of length $\lceil L^{C_k}\rceil$ in $[1,x]$. Indeed $M\theta^k\gg y/L^k\gg L^2$. On this event, in particular, there are true starts in both $[x/3,2x/5]$ and $[4x/5,9x/10]$.

Work now in the range of (2). For any $\rho>0$ small, take $\beta$ sufficiently small, then $\delta$ accordingly in (6). For a fixed y that estimate holds simultaneously for all the at most x blocks except with probability $O(e^{-9L})$. On this event, for either z, (6), (8), (10) give

```math
\left|-\frac{\log P_n}{L}
          -\frac{m(\log y)^k}{\kappa_k L^{k+1}}\right|
             \le \rho\left(1+\frac{m(\log y)^k}
                                         {\kappa_k L^{k+1}}\right). \tag{12}
```

Indeed $V_A(Z)/V_A(w)\sim(\log w/\log Z)^k$, and $\log w\sim\log y/(k+1)$; the absolute contribution of $\beta m_*\theta^k/L$ is $O_A(\beta)$. The asymptotics are uniform in y. Put

```math
d=D_A(y)/L^{k+1}.
```

For the upper bound take $z=z(x+h)$. Every complete gap counted by $N_A(x,y)$ contains an empty block of $y+1$ integers. The number of empty true blocks is at most the number of common-cutoff empty blocks, excluding starts below $e^2$ in both tests. We have $m\ge W_A(y)-8$. Thus the latter count has conditional expectation at most

```math
\exp\{L(1-d+2\rho(1+d))\}.                    \tag{13}
```

For $d\ge 1+10\rho$ and small $\rho$ there is no such block except with probability $O(e^{-3\rho L})$. For $d<1+10\rho$ its logarithmic count, taking $\log(1+\text{count})/L$, is at most $(1-d)_++10\rho$ except with probability $O(e^{-3\rho L})$, by Markov's inequality.

For the lower bound use $z=z(x/2)$, no larger than any necessary cutoff on blocks in $[x/2,3x/4]$. An empty block at z is now empty for the true process. Whatever classes through w occurred, the Chinese remainder theorem gives a full progression of n realizing $m=W_A(y)$, by translating a minimizing set of classes. The period is

```math
Q_w=\prod_{p\le w}p=\exp(O(w))=x^{o(1)}
```

since $w\ll L/(\log_2 L)^{1/(k+1)}$ throughout the stated range. Choose, depending only on these classes, a subcollection with disjoint full site intervals in $[x/2,3x/4]$. There are at least $\gg x/(Q_w(y+h+1))=x^{1-o(1)}$ such intervals.

For $d\le1-10\rho$, let B count common-cutoff empty blocks among this subcollection. Conditional on classes through Z satisfying (6), its mean $\mu$ and variance obey, by (11)–(12),

```math
\mu\ge x^{1-d-3\rho},\qquad
             \operatorname{Var} B\le \mu+O_A(y^3 L/Z)\mu^2.
```

Thus $B\ge\mu/2$ except with probability $O_A(e^{-6\rho L}+y^3L/Z)$. On the large-scale event proved at the beginning of this section, each of these empty blocks belongs to a complete gap and no gap accounts for more than $O(L^{C_k})$ blocks. Hence $N_A(x,y)>0$ and

```math
\log(1+N_A(x,y))/L\ge 1-d-4\rho .
```

For $d>1-10\rho$ the trivial lower bound zero suffices for the log-count.

All failure bounds sum over j and the $O(L^{k+2})$ possible y for each j, since $y^3 L/Z=L/y^7$. Borel–Cantelli proves the assertions on this sequence. For real x use the neighboring exponential endpoints and monotonicity of $G_A,N_A$ in x for fixed y. Start with $c/2$, halve the resulting $\delta$, and choose $10\rho<\varepsilon/3$; the changes in L and in d are relative $O(1/L)$, with no change to zero d. When d is unbounded use the no-block assertion directly. Countably many rational margins suffice. This proves (2), as well as the large-scale bound.

### 7. Reading off the two limits

Let $r_-=\liminf R_A(y)$, $r_+=\limsup R_A(y)$. Both are finite, and (4) and the averaging bound give $r_+\le\kappa_k\mathfrak S(A)$. For any fixed $v>0$, taking $y=\lfloor v L^{k+1}\rfloor$ gives

```math
d=(v+o(1))R_A(y)/\kappa_k .
```

For the j-th largest complete gap with $\log j/L\to\alpha<1$, if $d<1-\alpha$ by a fixed margin then eventually $N_A(x,y)\ge j$; if $d>1-\alpha$ by a fixed margin then $N_A(x,y)<j$. For $\alpha=0$ the latter uses the no-block implication, which also bounds $G_A$. The lower implication gives $G_A\ge y$. In particular the required number of complete gaps exists eventually by taking v small.

For $v>(1-\alpha)\kappa_k/r_-$ the upper test applies uniformly, and for $v<(1-\alpha)\kappa_k/r_+$ the lower test applies uniformly. Conversely, to test any $v<(1-\alpha)\kappa_k/r_-$, take integers y along a sequence realizing $r_-$ and put $x=\exp((y/v)^{1/(k+1)})$, using those y directly in (2). This gives the required subsequential lower bound. Taking $v>(1-\alpha)\kappa_k/r_+$ along a sequence realizing $r_+$ gives the subsequential upper bound in the same way. The harmless two-unit difference in the conventions vanishes on normalization. The tests involving division by zero are read using all finite positive v on the lower-bound side. This proves (3) and the order-statistic statement, without any continuity assumption on an inverse sieve function. $\square$

[B]: https://arxiv.org/pdf/1908.08613v3#page=4
[Gap]: https://arxiv.org/pdf/1908.08613v3#page=1
[O]: https://arxiv.org/pdf/1908.08613v3#page=8
[Late]: https://arxiv.org/pdf/1908.08613v3#page=30
[M]: a-moving-center-for-the-self-rough-sum.md
