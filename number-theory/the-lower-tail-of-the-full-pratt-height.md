# The lower tail of the full Pratt height
## A conditional one-sided estimate at the second-order center

> **导读**　这里把末端截断完全去掉，但只研究矮的一侧。先在越来越窄的通道里找一条合格长链，再利用低高度素数的前驱必须只由低高度素数组成，把常数差放大为双指数尾界。所需的唯一素数分布输入是 Bansemer–Breyer 在 T1(1) 下给出的算术级数估计；在该输入下得到 Ford–Konyagin–Luca 猜想 3 的下尾方向，并未证明上尾或完整树高的正常阶。本文为研究稿，未经同行评议。

### 1. Statement

For a prime p set

```math
H(2)=1,\qquad H(p)=1+\max_{q\mid p-1}H(q)
                             \quad(p>2)
```

where q denotes a prime. Thus we count vertices. For an integer $n>1$ put
$H_0(n)=1+\max_{q\mid n} H(q)$.
These are **full** heights: no lower cutoff on prime labels is imposed in the conclusion.

We assume the progression input **A** of [Independent Pratt fragmentation, §3 (5)][F]. Explicitly, for every $\epsilon,R>0$ we require

```math
\pi(y;d,1)=\frac{\operatorname{li}(y)}{\varphi(d)}
        (1+O_{\epsilon,R}((\log d)^{-1/2+\epsilon})),
            \qquad y\ge d\exp(\sqrt{\log d})
```

for all $d\ge2$ outside a single exceptional set with $O_{\epsilon,R}(Q(\log Q)^{-R})$ members up to Q. This is the indicated case of [Bansemer–Breyer, Theorem 4.1][BB], where it is conditional on T1(1). We do not verify that hypothesis. The proof here only needs this input through the **one-step** estimates in [F]; in particular we will not require a path estimate to a moving lower cutoff.

Use natural logarithms, with $\log_j$ denoting the j-th iterate and $\log^* z$ the number of iterations needed to reach a value at most 1 (zero for $0\le z\le1$). Set

```math
L=\log x,\quad T=\log L,\qquad f(L)=e\log L-\tfrac32\log\log L .
```

Here e is the base of the natural logarithm.

**Theorem 1.** Under A, for p uniform prime in $(x,2x]$, for large x and **all** $z\ge0$,

```math
\mathbb P\{H(p)\le f(L)-z\}
       \ll \exp\!\left\{-c\exp\left(\frac{z+\log^* z}{e}\right)\right\}
                                                                   \tag{1}
```

with a fixed $c>0$. The same estimate holds for $H_0(n)$ for a uniform integer in the interval. It holds as well up to x, with the center evaluated at x or at the sampled argument (above 2).

In particular the bound is $O(\exp(-c\exp(z/e)))$. The small iterated-log refinement in (1) can be ignored for comparison with [Ford–Konyagin–Luca, Conjecture 3][C], which asks, on this side, for a bound $O(\exp(-\exp(c_0 z)))$ with some $c_0>0$. This proves that **one side conditionally**. It does not bound the upper tail of H and does not establish its normal order. There is no priority claim. For the distinction from the first-order lower bound, see [Bansemer–Breyer's companion, §8.1][BC]. For an explicit limit law with a floor on the prime labels see [The extreme crown of a Pratt tree][E].

There are two arguments. First, the probability of falling below the center by a sufficiently large constant is small. We will keep only paths in a prescribed region; success there suffices and an arithmetic path outside it cannot hurt. Second, a prime of very small height has a predecessor made entirely out of other primes of small height. We amplify the fixed-error result using this deterministic fact. When a total-variation error is too large even in a **single** split, we keep the exact large factors, sieve their common cofactor, and treat repeated factors separately.

### 2. An ideal path in a narrowing region

In an independent ${\rm PD}(1)$ fragmentation, start with weight L and split each weight into parts in decreasing order according to an independent copy of the ranked proportions from uniform stick-breaking. At a vertex v of generation i and weight b set

```math
V(v)=e\log(L/b)-i,\qquad m_n=\tfrac32\log n .
```

This is the boundary-case branching random walk checked in [E, §5][E]. In particular the first-generation intensity is the image of $ds,\ s>0$, by $s\mapsto es-1$. The offspring law is nonlattice. The sums of $(1+V_+)e^{-V}$ over the offspring of the root are bounded almost surely by an absolute constant, and $\mathbb E\sum_{|v|=1}V(v)^2e^{-V(v)}=1$. The tilted single-step law is that of an exponential of mean 1 minus 1. We use [Aïdékon, Theorem 1.1][A] and estimates from the same paper; [its assumptions][AI] allow infinitely many children. In particular the minimum at generation n minus $m_n$ is tight.

Fix $\kappa=1/100$. We claim that for every $\epsilon>0$ there are fixed $A_0,R>0$ such that with probability at least $1-\epsilon$ for all large n, some path to n satisfies at every $0\le i\le n$

```math
-A_0+m_n\mathbf1_{i\ge n/2}
                \ \le V_i\le\ m_n+R+\kappa(n-i).                    \tag{2}
```

Here $V_i$ is the position at the indicated time on the path. The statement is for each n individually.

First restrict the minimum to $[m_n-C,m_n+C]$ for a sufficiently large C. With probability at least $1-e^{-A_1}$ every position in the entire tree is above $-A_1$; stop at the first crossing on each line and use the expected sum of $e^{-V}$, as in [the proof of Corollary 3.5][A5]. Choose $A_1$ large. For paths above this lower bound ending in the indicated interval, we may also require all positions from $n/2$ onwards to be at least $m_n-A_0$, at arbitrarily small probability cost by taking $A_0$ sufficiently large.

We give details of this last use of [Aïdékon, Lemma 3.3][A3], because its endpoint parameter is nonnegative. Translate the walk to start at $A_1$, killing below zero. The endpoint is now within a fixed distance of $m_n$, possibly *above* it. If any such bad endpoint exists, choose one measurably and continue along children of increments in $[-1,-1/2]$ for a fixed number b of steps, with $b>2(A_1+C+3)$. This has positive probability bounded below independently of n, by the offspring law and fresh splits. For large n the continuation stays positive, ends in $[m_{n+b}-C',m_{n+b})$ for a fixed $C'$, and the low visit still occurs after $(n+b)/3$. Cover the new endpoints by finitely many unit intervals below $m_{n+b}$. For each, partition the late minimum into unit intervals as in that lemma, with the extra downward offset at least $A_0-O_{A_1,C,b}(1)$. Its bound decays exponentially in this offset. Sum the geometric tail and divide by the fixed continuation probability. This proves the claim about the late lower bound.

Here is also a useful count for the remaining upper restriction. If $S_i$ is the sum of i independent mean-one exponentials minus i, then for nonnegative path tests g,

```math
\mathbb E\sum_{|v|=i}g(V_1,\ldots,V_i)
             =\mathbb E[e^{S_i}g(S_1,\ldots,S_i)].                  \tag{3}
```

This follows by iterating the one-step tilt. Under the walk law, for $3n/4\le i\le n$ the probability that the lower restrictions in (2) hold up to i and $S_i\le m_n+B$ is

```math
\ll_{A_0}(1+B)^2 n^{-3/2},\qquad B\ge0.       \tag{4}
```

Indeed use [Aïdékon (2.9)][A2] starting at $A_0$, with the late barrier $m_n$ for times at least $2i/3$; these times are all at least $n/2$.

Suppose the endpoint is at most $m_n+C$ and the upper restriction fails at $i=n-d$, where $R>C$. The last d increments then sum to less than $C-R-\kappa d$, a probability $\ll_C e^{-c_1(R+d)}$ by the exponential Markov bound at a small fixed negative parameter. Also $S_i\le m_n+C+d$ because each increment is at least $-1$. Apply (3) at n, paying $e^{m_n+C}$, and use independence of the last increments. For $i\ge3n/4$, (4) with $B=C+d$ cancels $e^{m_n}$ at cost $O_{A_0,C}((1+d)^2)$. Otherwise $n<4d$, so even the trivial prefix bound costs only $O_C((1+d)^2)$ after this multiplication. Sum over d and increase R. This proves (2).

We record the work estimate: the expected number at i meeting both restrictions up to i is

```math
\ll_{A_0,R} (1+d)^2 e^{\kappa d},
                      \qquad d=n-i.                               \tag{5}
```

Apply (3) at i with the upper bound for $V_i$, and (4) with $B=R+\kappa d$, or $n<4d$ as before. The same estimate holds with $A_0,R$ increased by 1.

### 3. One-sided transfer with a constant final size

Take

```math
n=\lfloor f(L)-B\rfloor,\qquad J_*=L e^{-(n+m_n)/e}
```

with B a sufficiently large fixed constant. As x tends to infinity at fixed B, $J_*\asymp e^{B/e}$ with absolute comparison constants. It need not tend to infinity. We show that a path of length n exists with probability tending uniformly close to 1 as B is taken large.

We recall exactly the one-step rule we need. Given a parent log weight $a\in[M,M+\log2]$ and a dyadic cutoff $\exp(tM)$ with $M^{-1/4}/2\le t\le1$, name the children of a single ideal split above that cutoff by sampling independent harmonic primes in their dyads. A dyad means $(y,2y]$, y a power of two, and the prime probabilities are proportional to $1/q$. By [F, Lemmas 2 and 3 and the end of §4][F], for M sufficiently large the ordered list of these exact names differs in total variation by at most

```math
C M^{-3/8}t^{-2}                     \tag{6}
```

from the children of a harmonic prime in $(e^M,2e^M]$, or of a uniformly sampled prime there. At the root $(x,2x]$, $M=L$, one may also use a uniform integer, taking the prime factors of that integer itself. All other real splits take the prime factors of the prime minus one. We can count with or without multiplicities.

Let $A_0,R$ be as in §2. For position tests use the log lower endpoint M of a reported dyad in place of b; at the root use L. Keep a vertex only if the tests (2), with both bounds relaxed by $1/2$, hold for these cell values all the way to the vertex. Here is a precise way of producing those cells. To reach generation j retain first only the children above the dyadic cutoff whose log is

```math
U_j=\log2\left\lfloor
             \frac{J_*}{\log2}\exp\left(\frac{(1-\kappa)(n-j)-R-1}{e}\right)
                         \right\rfloor .
```

If $U_j$ exceeds the log lower endpoint M of a retained parent, **replace** it for this split by M. In that case M is from a dyadic cell; at the root $U_1<L$. After receiving the list apply the relaxed tests. This procedure cannot lose a path satisfying (2) in the ideal tree: its weights exceed the stated thresholds and the error in V from replacing b by M is $O(1/M)$. For sufficiently large B every retained ideal vertex passes the test with the relaxation 1 in its **true** positions as well. Indeed the upper restriction alone on the cell gives, at $i=n-d$,

```math
c_R J_* e^{(1-\kappa)d/e}\le M
 \le C_{A_0}J_*e^{(1+\kappa)d/e} .                                  \tag{7}
```

The right inequality uses the late lower restriction, or, when $i<n/2$, $m_n\le\kappa d+O_\kappa(1)$. We use (7) only for such n large and fix B before sending x to infinity.

At the next split $t\gg_{A_0,R}e^{-2\kappa d/e}$, by (7) and the definition of the cutoff, including if it was reduced to M. Thus $t\ge M^{-1/4}/2$ throughout once B is sufficiently large. Comparing the screened breadth-first explorations by the hybrid of [F, §4][F] costs at most the ideal sum of (6) over the retained parents. Explicitly, switch the first j expansions to ideal ones with the names of pending occurrences drawn independently in their cells but still hidden. To switch one more, condition on the ideal prefix and its weights; only the hidden name of the next occurrence need be integrated out. Cell tests did not use it. The remaining arithmetic continuation is the same function of the full lists in both hybrids. This justifies summing the costs **on the ideal side**, without supposing that actual children of a known prime are random. By (5)–(7) the total is

```math
\ll_{A_0,R} J_*^{-3/8}
       \sum_{d\ge1}(1+d)^2
            \exp\left\{\left(\kappa+\frac{4\kappa}{e}
                         -\frac{3(1-\kappa)}{8e}\right)d\right\}
    \ll_{A_0,R} J_*^{-3/8}.
```

This can be made at most $\epsilon$ by the choice of B. No matter how many genuine paths may have been discarded, a surviving one is genuine. We have proved for primes

```math
\lim_{B\to\infty}\limsup_{x\to\infty}
           \mathbb P\{H(p)\le f(L)-B\}=0,                          \tag{8}
```

and the same assertion for $H_0(n)$ on integers. An n-step path yields at least $n+1$ vertices, with the integer root counted if present. The use of n for a depth in this proof ends here.

### 4. The induction for the tail

Write $D$ for the given height, either H or $H_0$. The essential deterministic implication for $h\ge1$ and a large root is

```math
D\le h\quad\Longrightarrow\quad H(q)\le h-1
        \quad\text{for every prime dividing the split integer}.    \tag{9}
```

The split integer is $p-1$ or n. In particular it is at least $x/2$ and at most $2x$.

For clarity, the basic double exponential uses only a cost proportional to $e^{z/e}$. We include an increasing supplement slow enough to keep a strict gain in (9) even at its smallest relevant q. Define $F$ on $[1,\infty)$ by

```math
F(w)=\log w\quad(1\le w\le e),\qquad
 F(w)=1+F(\log w)\quad(w>e).
```

This is continuously differentiable, with

```math
\log^* w-1\le F(w)\le\log^* w,\qquad F'(w)\ge w^{-2}.
```

For the derivative use induction and $(\log w)^2\le w$. In particular $F(w)=o(\log w)$.

We will prove the following for all $x\ge x_0$ and all real $h\ge1$, with one common large constant B:

```math
\begin{gathered}
 w=f(L)-h-B\ge1,\qquad m=\exp((w+F(w))/e)\\
          \Longrightarrow\qquad\mathbb P(D\le h)\le e^{-m}.         \tag{10}
 \end{gathered}
```

Fix a large absolute $w_0$, to be specified by the estimates below. For $1\le w\le w_0$ the assertion follows from (8) by taking B large enough. We can increase B further so that (10) is vacuous on any required fixed initial range of x. This will allow all estimates to be applied beyond their large-size thresholds. For the prime assertion first prove (10) on dyads $x=2^j$ by induction on j. Every prime q dividing the predecessor is $<x$ for these roots. General x follows by exactly the same argument using these established dyads. For integers use the already proved prime assertion at all child dyads, allowing $q\le2x$.

In what follows $w>w_0$; put

```math
\nu=\frac1{100\log w},\qquad t=\frac{w^{9/10}}m .
```

Uniformly we have

```math
m\le L T^{-3/(2e)+o(1)},\qquad
       tL\to\infty,\qquad tm=w^{9/10}.                              \tag{11}
```

Indeed $w\le f(L)$ and $F(w)=o(\log T)$. These estimates also show that $tL$ is uniformly much larger than $\nu^{-1}$. All bounds here can be used for $B\ge0$ independent of its eventual size.

Call a prime bad if $H(q)\le h-1$. In a child dyad of log lower endpoint M with

```math
tL/2\le M\le L+\log2 ,
```

put $v=M/L$. On replacing h by $h-1$ and L by M the new argument w is

```math
w'=w+1+e\log v-\tfrac32\log(\log M/T).
```

It is at least $2\log w$ for $w_0$ sufficiently large: the lower bound from $v\ge t/2$ is
$(9e/10)\log w-F(w)-O(1)$, and $\log M/T\le1+O(1/(LT))$.
Consequently

```math
F(w')-F(w)\ge -1+F(2\log w)-F(\log w)
                       \ge-1+\frac1{2\log w}.
```

By the already available prime assertion the fraction of bad primes in this dyad is at most

```math
\exp(-(1+10\nu)m v).                                   \tag{12}
```

Indeed the new cost divided by $mv$ is
$\exp((1+F(w')-F(w))/e)(T/\log M)^{3/(2e)}$.
If $h-1<1$ the bad set is empty; otherwise the child scale is above the fixed initial threshold since $tL\to\infty$. The constant $1/(2e)$ exceeds $10/100$. The small gain in (12) will pay for the remaining errors.

### 5. The range where one split suffices

Suppose $m\le T/10$. For the parent use a single split with cutoff the dyadic rounding **up** of $\exp(tL)$. The log threshold relative to L lies between t and $2t$. Here t is at least $1/T$ for large x and sufficiently large $w_0$; thus (6) applies. By (9), the event in (10) requires all named children in the list to be bad. This is a test on the list of prime names alone, however complicated the table of heights defining it may be.

For an ideal child at proportion u above the cutoff, its name is bad with conditional probability at most $\exp(-(1+8\nu)m u)$: use (12), the factor at most 2 for harmonic weights, and $v\ge u-(\log2)/L$. The losses are absorbed since $\nu m u\ge\nu w^{9/10}$ and $tL\gg \nu^{-1}$ with ratio tending to infinity. The names are sampled independently given the continuous split. With $P_j$ the proportions and $R_*=\sum_{P_j\le2t}P_j$, the probability all the names are bad is at most

```math
e^{-(1+8\nu)m}\mathbb E\exp((1+8\nu)mR_*).
```

The logarithm of the expectation is bounded by

```math
\int_0^{2t}\frac{\exp((1+8\nu)m u)-1}{u}\,du
           \le \exp(4w^{9/10})=o(\nu m)
                         \quad(w\to\infty).
```

For the integral bound expand the product of $1+(\exp((1+8\nu)mP_j)-1)$ over small parts, use the PD factorial densities from [F, §2][F], and drop the simplex constraint. Monotone convergence justifies the expansion. The TV cost in (6) is $O(L^{-3/8}T^2)=o(e^{-m})$. Increasing $w_0$ and the initial size threshold gives (10) in this range.

### 6. The range below the error of a split

Now $m>T/10$. Put $Q=\exp(tL)$. For a split integer write $d$ for the product of the primes $>Q$ which occur **exactly once**. Write the integer as $dr'$. In the estimate for the remaining part $r'$, we must permit arbitrary prime powers $q^j,\ j\ge2$, even if $q>Q$. An unconditional error of order $1/Q$ for a repeated prime would not in general be small enough here.

**A substantial remaining part.** If $d<x^{1-\nu}$ then $r'\ge x^\nu/2$. Put

```math
\sigma=\frac{100m}{\nu L}=o(1)
```

by (11). The integers admissible as $r'$ have

```math
\begin{split}
  \sum_{r'}(r')^{-1+\sigma}
      &\le\prod_{q\le Q}(1-q^{-1+\sigma})^{-1}
             \prod_{q>Q}\left(1+
                  \frac{q^{-2+2\sigma}}{1-q^{-1+\sigma}}\right)\\
      &\ll L\exp(o(m)).
 \end{split}                                                        \tag{13}
```

Indeed all second and higher powers contribute $O(1)$ in the logarithm when $\sigma\le1/4$. The first powers cost at most

```math
\sum_{q\le Q}\frac1q+
      \sigma e^{\sigma\log Q}\sum_{q\le Q}\frac{\log q}{q}
      \ \le\ T+O(1)+O(\sigma\log Q\,e^{\sigma\log Q})
             = T+O(1)+o(m)
```

by Mertens' estimates, since $\sigma\log Q=100 w^{9/10}/\nu=o(w)$. For this part forget primality of the root and even forget (12). Sum $1/d$ over all squarefree d with primes in $(Q,2x]$, at cost $O(1/t)$ by the Euler product. Each admissible integer can be charged at most $2x/(dr')$ as it is $\le2x$; there is at most one root for it. Divide by the root count, which is $\gg x/L$. Rankin's bound using (13) gives a probability

```math
\ll (L^2/t)\exp(-100m+o(m))=o(e^{-m})
```

since $T<10m$, $\log(1/t)=O(\log m)$. This estimate includes the case $d=1$.

**Almost all logarithmic weight in d.** Let $d\ge x^{1-\nu}$, and write $d=q_1\cdots q_k$ with distinct bad primes, $1\le k\le 2/t$. For a prime root the number of candidates with this d is at most

```math
\ll\frac{x}{d(1+\log(2x/d))}.                   \tag{14}
```

Indeed apply the one-linear-form upper sieve, for example [T, (6)][T], to $dr'+1$ up to $r'\le2x/d$, using the trivial bound for bounded $2x/d$. We need only prime values exceeding x. Here $d/\varphi(d)\le\exp(O(1/(tQ)))=O(1)$. For an integer root the bound $2x/d$, with no primality factor in the normalization, gives the same normalized majorant as in (14), namely

```math
\ll\frac{L}{d(1+\log(2x/d))}.
```

Assign $q_i$ to a dyad with log lower endpoint $M_i$. Always
$tL/2\le M_i\le L+\log2$. Since $k/L\ll1/(tL)=o(\nu)$,

```math
\sum_i M_i/L\ge1-2\nu .
```

By (12) and the prime number theorem the reciprocal sum of bad primes in the i-th cell is
$\ll M_i^{-1}\exp(-(1+10\nu)mM_i/L)$.
Its exponential part multiplied over the cells is at most $e^{-(1+6\nu)m}$. Count ordered tuples and divide by $k!$ before dropping distinctness. We explain the remaining logarithmic factor: it is not permissible just to replace the denominator in (14) by 1.

Set $D=L+\log2-\sum_i M_i\ge0$. Then

```math
(1+\log(2x/d))^{-1}
             \le \left(1+\max(0,D-k\log2)\right)^{-1}.
```

For fixed $M_1,\ldots,M_{k-1}$, summing the right side over $M_k$ with $D\ge0$ costs $O(k+T+1)$: the near end contains $O(1+k)$ grid points, and the rest is a harmonic sum. Bound $1/M_k\le2/(tL)$. Each of the other reciprocal endpoint sums is $O(1+\log(1/t))$. Thus the probability in this case is bounded by

```math
\ll e^{-(1+6\nu)m}
     \sum_{k\ge1}\frac{C^k(k+T+1)}{t\,k!}
                           (1+\log(1/t))^{k-1}
         =o(e^{-m}).                                                \tag{15}
```

Indeed the sum is at most a fixed polynomial in m since $T<10m$. This establishes (10) in the remaining range. The induction is complete.

### 7. Restoring the center and applications

Take $h=f(L)-z$. Unless the event is empty $h\ge1$. For all sufficiently large z, $w=z-B\ge\log z$, so

```math
m\ge \exp\left(\frac{z-B+\log^*z-2}{e}\right).
```

Taking a constant factor for bounded z gives (1). For the version up to x sum over dyads down to $\sqrt x$. The centers change by at most an absolute constant there, which is absorbed into c and the implied constant by the same inequality for an additive shift of z. The bottom remainder costs $O(Lx^{-1/2})$, negligible since for $z\le f(L)$,
$\exp((z+\log^*z)/e)=o(L)$.
The center at the sampled argument is no larger than the one at x for all sufficiently large x and arguments above 2, giving the other version.

As an application choose a word of any length in Euler's totient and the Carmichael exponent, in any order, even after seeing the integer. For each prime q dividing the input, $q-1$ divides both possible outputs by reduction to the unit group modulo q. Thus no word of length less than $\max_{q\mid n}H(q)$ can send n to 1. This gives (1), with changed constants, for the **shortest** word sending n to 1, in particular for the iteration count of the Carmichael exponent. The assertion is a simultaneous lower bound, not an estimate for equality of different iterates.

The distinction between the two sides of the height question remains. To prove (8) it was legitimate to abandon any arithmetically inconvenient branch. An upper bound at this center would have to exclude precisely such paths, including the possibility of exceptionally long descents among small prime labels. Nothing in the proof does that.

[F]: independent-pratt-fragmentation.md
[E]: the-extreme-crown-of-a-pratt-tree.md
[T]: tight-links-in-pratt-trees.md
[BB]: https://zenodo.org/records/24986033/files/Bansemer-Breyer_Multiplicative-functions-on-shifted-primes.pdf?download=1#page=30
[BC]: https://zenodo.org/records/24986379/files/Bansemer-Breyer_Shifted-primes-further-consequences.pdf?download=1#page=71
[C]: https://arxiv.org/pdf/0904.0473#page=6
[A]: https://arxiv.org/pdf/1101.1810#page=3
[AI]: https://arxiv.org/pdf/1101.1810#page=2
[A2]: https://arxiv.org/pdf/1101.1810#page=6
[A3]: https://arxiv.org/pdf/1101.1810#page=14
[A5]: https://arxiv.org/pdf/1101.1810#page=16
