# The number of primitive divisor-sum collisions at every scale
## A bounded initial prime power and three blocks of divisors

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** 倒数和的正确量级不自动给出每个 $X$ 的计数下界。这里把此前只在一部分尺度上达到的下界推到**所有充分大的 $X$**，而且只数奇数就够。先用一个有界的初始素数幂，既调整约数个数，又把带符号和的候选数压低；再添两个大素数，却只用由它们给出的四块约数中的三块。这样总有碰撞，一旦删掉任一非初始素因子就没有碰撞。取原始见证时只能丢掉有界的初始因子。所得不是无平方数的逐点下界，也不承诺每个二倍区间都有这么多。

### 1. The order of the counting function

Fix an integer $h\ge1$. Let $f$ be any of
$$
                    f(n)=n,\qquad \varphi(n),\qquad \sigma(n)
$$
(the identity, Euler's totient, the sum of divisors). Call $v$ **clean** if the sums
$$
                 \sum_{d\mid v}c_d f(d),\qquad c_d\in\{0,\ldots,h\}
$$
are all different. Let $\mathcal M_f$ consist of the non-clean positive integers all of whose proper divisors are clean. For $h=1$ and the identity these are the primitive exceptions to distinct subset sums of the positive divisors, [A119425](https://oeis.org/A119425); see [the divergence note](primitive-divisor-sum-collisions.md) for the historical question.

Put
$$
 \delta=\log 2,\qquad \alpha=\frac{1+\log\delta}{\delta},\qquad
 D(X)=\frac{(\log X)^{\alpha-1}}{(\log\log X)^{3/2}} .
$$
All logarithms without a subscript are natural.

**Theorem.** For every sufficiently large real $X$,
$$
          \#\{m\in\mathcal M_f:m\le X\}\asymp_h X D(X).               \tag{1}
$$
In the lower bound we may require simultaneously:

* $c_h X<m\le X$ for a fixed $c_h>0$;
* $m$ is odd and squarefree outside a **single fixed** prime $P=P(h)$, with $v_P(m)\le1998$;
* the two largest distinct prime factors of $m$ are in $(X^{0.33},X^{0.34})$.

The upper bound is [Parking upper bound, (2)](parking-upper-bound.md). The hypotheses there hold since on primes the three functions are respectively $p,p-1,p+1$ and on all integers they are at most $n(1+\log n)$. For the lower bound we use the deletion estimate from [Forced prime core, §3](forced-prime-core.md), but not that paper's main theorem. In fact the three lower bounds come from the **same** odd squarefree outer products, with possibly different bounded initial factors left after taking a minimal witness. Thus the conclusion is not that the three primitive sets have large common intersection.

### 2. Two tasks for the initial factor

Write $\ell=\log(h+1)$. Take $1000\le r\le1999$ an integer, to be chosen later. Define
$$
  (P,d,t)=
  \begin{cases}
      (7,\ 3\cdot7^{r-1},\ 2r), & h=1,\\
      (P,\ P^{r-1},\ r), & h\ge2.
  \end{cases}
$$
Here for $h=2,3$ take $P=5$; for $h\ge4$ fix a prime $h+1<P<2(h+1)$ by [Bertrand's postulate](https://users.renyi.hu/~p_erdos/1932-01.pdf#page=1). In particular $d$ is odd and $\tau(d)=t$, where $\tau$ counts the positive divisors.

**Digit lemma.** Each $d$ is clean for all three functions. For each function the set
$$
   \mathcal B_f(d)=
       \left\{\sum_{a\mid d}\epsilon_a f(a):\ -h\le\epsilon_a\le h,\
                                     \epsilon_a\in\mathbb Z\right\}
$$
satisfies
$$
                  \log|\mathcal B_f(d)|<1.470\,t\ell .               \tag{2}
$$

For $h\ge2$ the weights $f(P^j)$ each exceed $h$ times the sum of their predecessors. For $\varphi$ their ratio to that preceding sum is $P-1$ for $j\ge1$, for the identity it is larger, and for $\sigma$ it is larger as well since consecutive weights grow by a factor greater than $P$. For $h=1$ take the weights in pairs $f(7^j),f(3)f(7^j)$. The sum of earlier pairs is less than $f(7^j)$: for the identity and $\sigma$ this follows from growth by at least 7 and $1+f(3)\le5$; for $\varphi$ it is $3\cdot7^{j-1}$ if $j\ge1$. The second weight of the pair exceeds the first plus all earlier pairs. These strict inequalities prove cleanness by the last differing digit.

In both cases $\sum_{a\mid d} f(a)\le P^r$: for $h\ge2$ bound by $\sum_{j<r}\sigma(P^j)<P^{r+1}/(P-1)^2$, and for $h=1$ use $5\cdot7^{r+1}/36<7^r$. The signed set therefore has at most $(2h+1)P^r$ elements. For $h\ge2$,
$$
    \frac{\log P}{\ell}\le
     \max\left(\frac{\log5}{\log3},1+\frac{\log2}{\log5}\right)<1.466;
$$
for $h=1$ use $\log7/(2\log2)<1.404$. Since $\log(2h+1)<2\ell$ and $t\ge1000$, this proves (2).

The important point is not that $d$ has many prime factors. We can tune $t$ on almost a full octave, while the signed sums cost strictly less than $\tfrac32\ell$ per divisor. For $h=1$ the uncompressed cost $\log3$ is **greater** than $\tfrac32\log2$.

### 3. The starting products

For each $d$ as above, for every large $k$ we have a family of squarefree $b$ on exactly $k$ primes above a large fixed $Z>\max(7,P)$ such that
$$
 d b\text{ is clean for all three functions},\qquad
 \log(db)\le C 2^k,\qquad
              \sum_b\frac1b\gg \frac{(e\delta)^k}{k^{3/2}}.          \tag{3}
$$
The constants can be taken uniformly over this finite list of $d$.

Here are the details of the adjustment to [Forced prime core, §§2–3](forced-prime-core.md). Use $k$ bins of prime reciprocal mass $\delta$, splitting the interval of an individual prime at a bin edge if necessary. With total occupancy $k$ and each prefix through $j$ of occupancy $\le j$, use the product mass divided by the factorials of the bin occupancies on ordered samples, as there. The total weight has the order on the right of (3), and in the normalized measure the chance to contain $s$ specified distinct primes of product $w$ is at most $(s+1)\delta^{-s}/w$. Repetitions cost $o_Z(1)$ in probability, and $\mathbb E\log b\ll_Z 2^k$ with multiplicities, by the same deletion estimate.

Take $\epsilon>0$ so small that $\epsilon\log(2h+1)<1/8$. If $d b$ has a primitive witness it must be $a w$ for some $a\mid d$ and $1<w\mid b$ since $d$ is clean. For distinct sampled primes, if $p=P^+(w)$ falls in bin $j$, then $\tau(a w)\le t 2^j\le\epsilon\log p$ by taking $Z$ large in [Forced prime core, (7)](forced-prime-core.md). The reciprocal sum of the deletion bounds for all such thin witnesses tends to zero. Indeed, in $T<p\le2T$, fix $a$ and $w/p$. A nontrivial signed relation splits as
$$
                  B_0+f(p)B_1=0,\qquad B_0 B_1\ne0                  \tag{4}
$$
by minimality. Each of at most $(2h+1)^{\tau(aw)}\le(2T)^{1/8}$ patterns fixes at most one prime. The deletion factor $(s+1)\delta^{-s}$ is $T^{o(1)}$ since $2^s=\tau(w)\ll\log T$. Summing $1/(w/p)$ by the Euler product costs $O(\log T)$, so this dyadic interval costs $T^{-7/8+o(1)}$ including $1/p$. Sum over the finite list of $a,f$ and the dyadic intervals. Rejecting repetitions, witnesses and then overly large products by Markov's inequality leaves a fixed positive fraction. As in that note the sampled weight of each retained product is at most $1/b$, proving (3).

### 4. Matching an arbitrary scale

Let $\nu=2$ if $h=1$ and $\nu=1$ otherwise. Given $X$, choose $n$ such that
$$
       1000\le \frac{\log X}{4.46\,\nu\ell\,2^n}<2000
$$
and take $r$ to be the floor of the middle expression. Thus $t=\nu r$, and with $M=t2^n$ we have
$$
                   4.46\le\frac{\log X}{M\ell}<4.465.               \tag{5}
$$
This is the reason for allowing a bounded prime power in the conclusion. Here and below the terminating decimals denote exact rationals.

Increase $C$ in (3) to be at least $2t\ell$ and choose a fixed large $L$ with $(L+1)C2^{-L}\le0.001\,t\ell$, uniformly in our finite range of parameters. Put $k=n-L$. Starting from $db$ in (3), append one prime $p_i$ from each of the intervals
$$
   C2^k+1.480\, t\ell\,2^{i-1} <\log p_i
                \le C2^k+1.481\, t\ell\,2^{i-1}
                           \qquad(k<i\le n).                       \tag{6}
$$
These intervals are strictly ordered and above the old primes. Put $u=db\prod_{k<i\le n}p_i$. Geometric summation gives
$$
           \tau(u)=M,\qquad 1.480<\frac{\log u}{M\ell}\le1.482,
          \qquad \frac{\log p_n}{M\ell}<0.75 .                      \tag{7}
$$
For the lower inequality the common shifts alone cover the missing bottom term $1.480\, t\ell\,2^k$. Each interval in (6) has prime reciprocal mass bounded above and below by positive constants, by Mertens's theorem with $L$ fixed.

Now take two more primes $p,q$:
$$
     1.476<\frac{\log p}{M\ell}\le1.478,\qquad
                  \frac X{T u p}<q\le \frac X{u p}                   \tag{8}
$$
for a sufficiently large **fixed** number $T$. From (5)–(8),
$$
          1.499<\frac{\log q}{M\ell}<1.509
$$
for all large $X$. In particular $X^{0.33}<p<q<X^{0.34}$. The mass for $p$ is again bounded below. For $q$ it is $\gg1/M$: [Mertens's theorem with error, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3) gives, for $Y=X/(up)$,
$$
  \sum_{Y/T<q\le Y}\frac1q
        =\log\frac{\log Y}{\log Y-\log T}+O(1/\log Y)
        \gg 1/\log Y
$$
on first taking $\log T$ larger than twice an absolute error constant, then taking $Y$ large. The constant in the error can be taken absolute once $\log Y\ge2\log T$.

Consequently the distinct products $N=upq$ in $(X/T,X]$ satisfy
$$
            \sum_N\frac1N\gg \frac{(e\delta)^k}{M k^{3/2}}
                                  \asymp_h D(X).                     \tag{9}
$$
Indeed the factor $1/d$ is bounded below, the sorted primes outside $d$ recover all choices, and $k=(\log\log X)/\delta+O_h(1)$ while $M\asymp_h\log X$.

### 5. Three blocks force a collision; every outer prime must remain

Use just these three of the four blocks of divisors of $N$:
$$
                     a,\quad pa,\quad qa\qquad(a\mid u).
$$
There are $(h+1)^{3M}$ coefficient vectors on them. The logarithm of the number of possible sums for each $f$ is at most
$$
 \log\big(1+3Mh\,qu(1+\log X)\big)
     \le (4.465-1.476)M\ell+o(M)<3M\ell
$$
by (5) and (8). So $N$ is non-clean for each $f$.

Discard the $N$ admitting, for any of our functions, a primitive witness $m\mid N$ which fails to contain **every** prime outside $d$ as a factor. More precisely this means at least one prime dividing $N/d$ is missing from $m$. We prove that the discarded reciprocal mass is $o(D(X))$. The largest prime $z$ of the witness must be one of the appended primes, by (3). Put $v=m/z$. The primes in $v$ outside $d$ occur to the first power; let their number be $j$.

* For $z=p_i$ from (6), we have $j\le i-1$ and $\log z>1.480\,t\ell\,2^{i-1}$.
* For $z=p$ or $q$ from (8), we have $j\le n$: there were $n+2$ outer primes, and one is missing besides $z$ itself being removed. In either case $\log z>1.476\,M\ell$.

In (4) with $p$ replaced by $z$, we have $f(z)\mid B_0\ne0$. To count possible $B_0$, group the divisors of $v$ by their part $e$ outside $d$. The contribution of each group belongs to $f(e)\mathcal B_f(d)$ by multiplicativity, even if only a proper divisor of $d$ is present. Thus for fixed $v$ the number of values of $B_0$ is at most
$$
       |\mathcal B_f(d)|^{2^j}
                \le \exp\!\left(1.470\,t\ell\,2^j\right).            \tag{10}
$$
Every such nonzero value has magnitude at most $X^{O(1)}$ and so has $\exp(o(M))$ positive divisors by the elementary divisor bound [Forced prime core, §5](forced-prime-core.md). Each divisor gives at most one possible prime $z$ for this $f$. Multiplying by the cost $1/z$ and using the two cases above gives a bound
$$
           \exp\!\left(-0.006\cdot 2^{-L} M\ell+o(M)\right)
$$
for each possible position of $z$. Here the number $L$ is fixed. Even allowing $v$ and $N/m$ to range independently up to $X$ costs only $O((1+\log X)^2)$ in reciprocal weights. This proves the claimed negligible loss.

Each remaining $N$ therefore gives, for each $f$, a primitive integer $m=(N/d)d_f$ with $d_f\mid d$. Necessarily $m>X/(Td)$, and the part on primes above $Z$ is exactly $N/d$, so distinct $N$ still give distinct $m$ for that function. By (9) there are $\gg_h X D(X)$ such $N$, and all the extra restrictions in the theorem hold. Taking the minimum of $1/(Td)$ over the finite list of possible initial factors finishes the proof. $\square$
