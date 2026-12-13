# A double-exponential amplifier for Pratt height
## From positive density to a uniform lower tail, with an application of two weighted prime estimates

> **导读**　只要一个单调中心在每次取平方时至多增加 K，而且各充分大尺度都有正比例的素数达到它，就能把 Pratt 树高度左尾压到双指数级。这个放大定理不需要算术级数分布假设，但没有证明实际中位数满足所需增长条件。第二个结果另以 Plasma AI 的加权素数估计为输入，给出距离 e log log x 一个显式次主项的可用中心。本文为研究稿，未经同行评议。

*Research manuscript, 13 December 2026. Proposed proofs, not externally refereed. No priority claim.*

### 1. Two results with different hypotheses

For primes let

```math
H(2)=1,\qquad H(p)=1+\max_{q\mid p-1} H(q)\quad(p>2),
```

where $q$ runs over primes. For integers $n>1$ set $H_0(n)=1+\max_{q\mid n}H(q)$. These are full heights counting vertices, including the indicated root. Write $D$ for $H(p)$ on primes or $H_0(n)$ on integers. Take

```math
L=\log x,\qquad T=\log L .
```

Logs are natural, and $\log^* z$ counts iterations to reach a value at most one, with zero iterations for $0\le z\le1$.

**Theorem 1 (amplification; no progression hypothesis).** Let $h(x)$ be eventually nondecreasing, $h(x^2)-h(x)\le K$ for large $x$, with $K>0$. Suppose that for some fixed $\delta>0$ and all large $x$,

```math
\#\{p\le x:H(p)\ge h(p)\}\ge\delta\pi(x).          \tag{1}
```

Values on a fixed initial interval may be ignored. Put $A=K/\log 2$. For either sample, uniform in $(x,2x]$ or up to $x$ (omitting 1), uniformly for $z\ge0$,

```math
\Pr\{D\le h(x)-z\}
                  \ll \exp\{-c\exp(z/A)\}.                          \tag{2}
```

If $A>1$ and $h(x)\le AT-\beta\log T$ for some fixed $\beta>0$, we also have

```math
\Pr\{D\le h(x)-z\}
                  \ll \exp\{-c\exp((z+\log^*z)/A)\}.                \tag{3}
```

Constants may depend on the hypotheses. The center can instead be evaluated at the sample, for arguments in its domain.

[Ford, Konyagin and Luca, Theorem 6][FKL] give a single-exponential estimate for a slowly growing deficit under such positive-density and growth assumptions. Here the deficit need not be a function of the scale. In particular, if a median growing as in that theorem is given, one gets a double-exponential left tail. We do not assume or prove that the actual medians have bounded increments. Likewise, at the conjectural center $eT-\tfrac32\log T$, the positive-density premise alone would give the left-tail assertion in their Conjecture 3. The input (1) there is **not** proved unconditionally here.

For the next result we assume **P**, the one- and two-prime estimate from [Plasma AI, Proposition 3.2][P], specified in §5. It is an input, not a proof of that estimate or a claim about its verification. We do not use the separate progression assumption A of [The lower tail of the full Pratt height][R], which gives a smaller loss from $eT$. For earlier first-order conclusions under respective arithmetic hypotheses see also [Ford–Konyagin–Luca, Corollary 1][FC] and [Bansemer–Breyer, companion §8.1][BB].

**Theorem 2 (P).** For some absolute $C>0$, the center

```math
h(x)=eT-\frac{e\pi^2}{98}\frac{T}{(\log T)^2}
                    - C\frac{T\log\log T}{(\log T)^3}               \tag{4}
```

satisfies (1), and hence (3) with $A=e$. In particular $D\ge eT-(e\pi^2/98+o(1))T/(\log T)^2$ with probability tending to one. This is a one-sided estimate, not a second-order asymptotic or a proof of normal order. We do not assert optimality of the correction.

Theorem 1 adapts the induction of [R, §§4–7][R]. The change is that even the **moderate** deviations are now obtained by an elementary sieve, with no distributional comparison. Theorem 2 uses a truncated oscillatory subsolution, scaled to the **absolute** error in P. It never requires an independent model of a large arithmetic tree.

### 2. A sieve and the initial amplification

We use this elementary upper bound. In an interval of length $Y$ forbid $\rho_l\le 2$ residue classes at each prime $2<l\le Z$, where $2\le Z\le Y^{1/100}$. The number avoiding them is

```math
\ll Y\prod_{2<l\le Z}(1-\rho_l/l).          \tag{5}
```

For completeness, write $a_l=\rho_l/l$, let $I_l$ indicate the forbidden classes, and sum over squarefree $d\le Y^{1/10}$ supported on these primes. Square

```math
\frac1G\sum_d\prod_{l\mid d}\frac{a_l-I_l}{1-a_l},
                 \qquad G=\sum_d\prod_{l\mid d}\frac{a_l}{1-a_l}.
```

This majorizes the desired indicator and averages to $1/G$ on uniform independent residues. The coefficient on each product of indicators before squaring is at most one in magnitude: for a prescribed product with index $b$, compare $G$ with the sum on $d'\le Y^{1/10}/b$ coprime to $b$, each times all divisors of $b$. Thus the total rounding error is $O(Y^{2/5})$ using at most $Y^{1/5}$ pairs and at most $Y^{1/5}$ classes per pair. In the unrestricted Euler product the mean of $\log d$ is at most $2\log Z+O(1)$ by [Mertens' estimates][M], so $G$ captures at least half. The product in (5) is $\gg (1+\log Z)^{-2}$, which absorbs the error. This is the same square as in [A nearly linear bound, §2][S].

Replace $h(x)$ by $f(T)$ where $f$ is nondecreasing and $A$-Lipschitz and differs by at most $K$ from $h(\exp(\exp T))$. Indeed take the infimum of
$h(\exp(\exp u))+A(T-u)$ over $t_0\le u\le T$ for a fixed sufficiently large $t_0$. The increment assumption at steps $\log 2$ shows the loss is at most $K$; monotonicity and the slope bound follow directly. This replacement only shifts the final deficit by a constant. In particular $f(T)\le AT+O(1)$. Call the primes counted in (1) good.

For fixed large $J$ the good primes in

```math
\exp(L e^{-J})<q\le\exp(L/200)
```

have reciprocal sum $\gg_\delta J$ by partial summation of (1) and the prime number theorem. If any divides $p-1$ or, in the integer sample, $n$, then $D\ge 1+f(T)-AJ$. For a prime root, sieve out the zero residue for all odd primes through $\exp(L/200)$, and the residue 1 for these good primes. For an integer root sieve out just the zero residue at the good primes. By (5), Mertens' product and the respective sample sizes, in either case

```math
\lim_{B\to\infty}\limsup_{x\to\infty}
                       \Pr(D\le f(T)-B)=0.                         \tag{6}
```

Only (6) is needed to start the induction below.

### 3. The cost passed to each prime factor

Use $F=0$ for (2); for (3) use the smooth correction from [R, §4][R],

```math
F(w)=\log w\quad(1\le w\le e),\qquad
       F(w)=1+F(\log w)\quad(w>e).
```

In the latter case $\log^* w-1\le F(w)\le\log^* w$, $F(w)=o(\log w)$, and $F$ is continuously differentiable with $F'(w)\ge w^{-2}$ by induction using $(\log w)^2\le w$. For the first case choose $\theta=1/2$; for the second fix $1/A<\theta<1$. We prove for a common large constant $B$, whenever $a\ge1$,

```math
\begin{split}
     w=f(T)-a-B\ge1,\quad m=\exp((w+F(w))/A)
           \quad\Longrightarrow\quad \Pr(D\le a)\le e^{-m}.          \tag{7}
 \end{split}
```

For $1\le w\le w_0$ this follows from (6) by choosing $B$ large enough, where the fixed $w_0$ can be taken arbitrarily large first. Enlarging $B$ makes (7) vacuous on any necessary initial interval. Prove the prime assertion first by induction on $x=2^j$: all prime factors of $p-1$ are $<x$ for large $x$. For general prime-parent intervals $(x,2x]$, rerun this argument with the child dyads already established; for an integer parent use the prime result as well. Only the child scales in (9) need to be dyadic.

For $w>w_0$ put

```math
t=w^\theta/m,\qquad Q=\exp(tL),\qquad
         \nu=\nu_0\ \text{for (2)},\qquad
         \nu=\nu_0/\log w\ \text{for (3)} .
```

Choose $\nu_0>0$ sufficiently small in terms of $A,\theta$, below $10^{-3}$. We can and do arrange uniformly that

```math
m\le 10^{-5}\nu L,\qquad t<\nu/100,\qquad
                    tL\ge 10^5 w^\theta/\nu .                       \tag{8}
```

For (2) use the additive constant $B$ with $f(T)\le AT+O(1)$. For (3) use $m/L\le T^{-\beta/A+o(1)}$ and $\log w\ll\log T$. The second inequality follows by taking $w_0$ large. Also $tL\to\infty$ uniformly as $x\to\infty$, separating bounded and unbounded $w$.

A necessary condition in (7) is that every prime factor of the split integer, $p-1$ or $n$, be bad, meaning $H(q)\le a-1$. In a dyad with log lower endpoint $M$ satisfying $tL/2\le M\le L+\log2$, let $v=M/L$. The new parameter is

```math
w'=f(\log M)-(a-1)-B
                       \ \ge\ w+1+A\min(\log v,0).
```

If $a-1<1$ the bad set is empty. Otherwise for (2), $w'\ge A\theta\log w-O_A(1)$ and $m'/(mv)\ge e^{1/A}/(1+(\log2)/L)$. For (3) choose $1<c_1<A\theta$. We have $w'\ge A\theta\log w-F(w)-O_A(1)\ge c_1\log w$, and therefore

```math
F(w')-F(w)\ge -1+\frac{1-1/c_1}{\log w}.
```

It follows in both cases, with our small choice of $\nu_0$, that $m'\ge(1+10\nu)mv$. Thus by induction and the prime number theorem

```math
\sum_{\substack{e^M<q\le2e^M\\q\ {\rm bad}}}\frac1q
                       \ll M^{-1}\exp(-(1+10\nu)mv).                 \tag{9}
```

### 4. The three cofactor ranges

Write the split integer as $dr$, where $d$ is the product of the primes $>Q$ that occur exactly once. In particular $d$ is squarefree and $Q$-rough, but **no** smoothness assumption is made about $r$. In each range we prove a bound $o(e^{-m})$ as $w_0\to\infty$, uniformly beyond a fixed initial threshold. In all ranges we may use

```math
\log(1/t)=O_A(\log m),\qquad \log m\asymp_A w,\qquad
                              \log m=o(\nu m).
```

**Large cofactor: $r\ge x^\nu/2$.** The probability of a repeated prime greater than $x^{\nu/10}$ is $\ll L x^{-\nu/10}=o(e^{-m})$, by counting multiples of squares and (8). Here $T=\log L=o(\nu L)$ since $w\ll_A T+1$. In the remaining case, group the factors of $r$ above $Q$ into squares and cubes of individual primes, and leave those at most $Q$ separate. Every piece is at most $x^{3\nu/10}$. Stop multiplying at the first crossing of $x^{\nu/2}$, obtaining a divisor $b$ of $r$ satisfying

```math
x^{\nu/2}\le b\le x^{4\nu/5}\le\sqrt x,
          \qquad q>Q,\ q\mid b\ \Longrightarrow\ q^2\mid b .
```

Let $\sigma=100m/(\nu L)<1/4$. Take a nonnegative multiplicative function $g$ with
$g(q^j)=q^{j\sigma}-q^{(j-1)\sigma}$ for $j\ge1$, except that for $q>Q$ use $g(q)=0,\ g(q^2)=q^{2\sigma}-1$. Then
$\sum_{a'\mid b}g(a')=b^\sigma\ge e^{50m}$.
For every $a'\le\sqrt x$, the probability $a'$ divides the split integer is $\ll 1/\varphi(a')$. For primes apply (5) in the variable $(p-1)/a'$, sifting the form $a'n+1$ with $Z=(x/(2a'))^{1/100}$; the integer case is immediate. Consequently the remaining probability is

```math
\ll e^{-50m}\sum_{a'\ge1}\frac{g(a')}{\varphi(a')}
                     \le \exp(-50m+o(m)).
```

Indeed second and higher prime powers cost $O(1)$ in the logarithm of this product, and first powers cost

```math
\ll \sigma e^{\sigma\log Q}
                 \sum_{q\le Q}\frac{\log q}q
            \ll \sigma\log Q\ e^{\sigma\log Q}=o(m),
        \qquad \sigma\log Q=100 w^\theta/\nu=o(w).
```

**Tiny cofactor: $1+\log r<\xi L$, where $\xi=t e^{-3m}$.** The case is empty unless $\xi L>1$. Fix $r<x^\xi$ and sieve the variable $d$, varying in an interval of length $\asymp x/r$. Exclude $0\bmod l$ for odd primes $l\le Q$, and, at a prime root, the residue with $rd+1\equiv0\bmod l$ when $l\nmid r$. We can use (5) with $Z=Q$ by (8). The probability summed over $r$ for prime roots is at most

```math
\ll \frac{L}{(tL)^2}\sum_{r<x^\xi}\frac1r
                              \left(\frac r{\varphi(r)}\right)^2
       \ll\frac{\xi}{t^2}=o(e^{-m}).
```

We used $\sum_{r\le y}(r/\varphi(r))^2\ll y$, which follows by expanding over squarefree divisors and taking an absolutely convergent Euler product for the mean. At an integer root use just one class and no factor $L$ in normalization, for the bound $O(\xi/t)$. It is essential here that we can count **all** rough $d$, not merely those with a given number of prime factors.

**Other cofactors.** Here $d\ge x^{1-\nu}$ and $1+\log r\ge\xi L$. Write $d=q_1\cdots q_k$ with distinct bad primes, so $1\le k\le2/t$. At prime roots apply (5) to $dr+1$ over $r\le2x/d$, with trivial counting at bounded length. Since $d/\varphi(d)\le\exp(O(1/(tQ)))\ll1$, the normalized cost for this $d$, also valid by direct counting for integers, is

```math
\ll \frac{L}{d(1+\log(2x/d))}.                  \tag{10}
```

The same normalization is used after imposing the cofactor restrictions simply by discarding any infeasible $d$.

Assign the $q_i$ to dyads with log lower endpoints $M_i$. We have $\sum M_i/L\ge 1-2\nu$ by (8). Thus the exponential factors in (9) cost together at most $e^{-(1+6\nu)m}$. Count ordered tuples and divide by $k!$ before dropping distinctness. For
$J=L+\log2-\sum_i M_i\ge0$ we have

```math
1+\log(2x/d)\ge\max(1,\xi L,1+J-k\log2).
```

For fixed $M_1,\ldots,M_{k-1}$, summing the reciprocal of this last maximum over the possible $M_k$ costs only $O(1+k+\log(1/\xi))$: the grid spacing is $\log 2$, and after $O(k+1)$ points the bound follows by integrating $1/\max(1,\xi L,u)$ up to $L+\log 2$. Now $1/M_k\le2/(tL)$; each other reciprocal endpoint sum is $O(1+\log(1/t))$. By (9)–(10) the total probability is

```math
\ll e^{-(1+6\nu)m}\!
          \sum_{k\ge1}\frac{C_1^k(k+1+\log(1/\xi))}{t\,k!}
                      (1+\log(1/t))^{k-1}=o(e^{-m}).                \tag{11}
```

The sum is polynomially bounded in $m$ **even when $T$ is much larger than $m$**. This completes the induction.

For (2) restore the original center, losing only a constant factor inside the outer exponential. For (3) also note that $w\ge z-O(1)$ gives $F(w)\ge\log^*z-2$ for large $z$, since $w\ge\log z$. Bounded $z$ is harmless. On passing to samples up to $x$, sum dyads down to $\sqrt x$, where the centers have moved by at most a constant. The leftover proportion is $O(Lx^{-1/2})$, absorbed after reducing $c$ since for nonempty events $z\le h(x)$ and the inner exponential in either conclusion is $O(L)$. This proves Theorem 1. $\square$

### 5. Two weighted estimates and a boundary sieve

We specify all the prime-distribution input for Theorem 2. For a parent prime in $(y,2y]$ write $M=\log y,\ t=\log M$, and for a prime $q$ put $b_q=(\log q)/M$. For $j=1,2$, take ordered lists of distinct primes satisfying

```math
b_{q_i}\ge2t^{-6},\qquad
                  \sum_i b_{q_i}\le1-2t^{-6}.
```

Our input **P** is

```math
\sum_{\boldsymbol q}\left|
             \Pr_y(q_1\cdots q_j\mid p-1)
                            -\frac1{q_1\cdots q_j}\right|\ll t^{-7}. \tag{12}
```

We use harmonic sampling of the prime parent, proportional to $1/p$. This version follows from the uniform-parent weighted estimate of [P] by choosing signs and partial summation, as detailed in [The prime mass of a long totient word, §3][W]. More explicitly, the grid in [P] has lower exponent and end margin $t^{-6}$ and mesh at most $t^{-20}$. Sum its estimate over dyads ending at a variable point in $[y,2y]$ down to $ye^{-\sqrt M}$; throughout, the indicated lists still lie inside the source grid. Lower prime counts cost $O(ye^{-\sqrt M}t^{12})$ even with all the lists since each integer at most $2y$ has at most $O(t^{12})$ such lists and their reciprocal sum is $O(t^{12})$. Subtract the analogous formula up to $y$ and integrate, obtaining (12).

Let $a(q)\in[0,1]$ be supported on $u\le b_q\le1-2t^{-6}$, with $u\ge4t^{-6}$, and $I_0=\sum_q a(q)/q$. Independently mark each distinct prime dividing $p-1$ with this probability. Then

```math
\Pr_y(\text{some mark})\ \ge\
       I_0(1-O(t^{-6}u^{-2}))-\tfrac12 I_0^2-O(t^{-7}).              \tag{13}
```

The first moment and the ordered second factorial moment inside the pair region follow from (12). For pairs outside it put $p-1=qrm$; then $m\le2y^{2t^{-6}}$. Fix $q,m$, discarding the mark condition on $r$. If feasible, $Y=y/(qm)\ge y^u/2$. Sieve $r$ and $qmr+1$ with (5) through $\min(y^u/2,(Y/2)^{1/100})$; its logarithm is $\gg uM$. Thus the count is

```math
\ll \frac{Y}{(uM)^2}
                               \left(\frac{m}{\varphi(m)}\right)^2 .
```

Harmonic prime sampling costs at most $O(M/y)$ per parent. Summing $m^{-1}(m/\varphi(m))^2$ up to the indicated bound costs $O(t^{-6}M)$. This proves the relative boundary error in (13), by the two-term inclusion-exclusion inequality. Counting that region with an absolute $O(t^{-6})$ error instead would lose precision where the probability of a mark is very small.

### 6. A moving lower profile

For every large $T$ set $U=\log T$, and keep fixed throughout the following induction

```math
\begin{split}
        t_0&=T/U^4,\qquad R=7U-50\log U,\qquad b=\pi/R,\\
        a&=b\cot b,\qquad c=(1-b^3)e^a\sin(b)/b,\qquad
                              \epsilon=U^{-5}.
 \end{split}
```

Only in §§6–7, $c$ denotes the speed, not the constant of Theorem 1. Put

```math
\psi(z)=
     \begin{cases}
         \epsilon e^{a(z-R)}\sin(bz)&0\le z\le R,\\
          0&\text{otherwise}.
     \end{cases}
```

Write $P_y(j)=\Pr_y(H(p)\ge j)$ for harmonic prime sampling on $(y,2y]$. We claim for every $j\ge1$, integral, and every $t=\log\log y\le T+1$ with large enough $y$,

```math
P_y(j)\ge\psi(z),
               \qquad z=c(t-t_0)-j.                                 \tag{14}
```

Small scales with $t\le t_0$ require nothing, and $j=1$ is immediate.

Suppose $0\le z\le R$, $j\ge2$. The continuous first moment at the previous level would be

```math
I=\int_0^\infty\psi(z+1-cs)\,ds
                         =c^{-1}\int_{-\infty}^{z+1}\psi(v)\,dv .
```

Extending the exponential times sine to the whole real line instead of clipping it would give $\psi(z)/(1-b^3)$. Indeed
$e^{ib}/(a+ib)=\sin(b)/b$. The deleted integral through 0 is
$-\epsilon e^{-aR}b/(a^2+b^2)$ before division by $c$, and any deleted interval from $R$ to $z+1$ has nonpositive integrand. Hence, for an absolute $c_2>0$,

```math
I\ge\frac{\psi(z)}{1-b^3}+c_2\epsilon b e^{-aR}.
                                                                         \tag{15}
```

We also have $I\ll\epsilon$ and

```math
I\gg \epsilon b e^{a(z-R)}.                  \tag{16}
```

For (16), integrate over $[z+1/4,z+3/4]$ if $z\le R-1$, and over $[z-1,z-1/2]$ otherwise.

To implement $I$, use the **whole** dyads $(e^m,2e^m]$, $m=i\log2$, whose log-prime intervals $(m,m+\log2]$ lie inside

```math
u M\le\log q\le(1-3t^{-6})M,\qquad
                               u=T^{-2.7}.
```

For all large $T$, the lower cutoff leaves a margin since
$(R+1)/c<2.65 U$. For each such cell take $s=\log(M/m)$. Its previous-height target is

```math
\psi(c(\log m-t_0)-(j-1))=\psi(z+1-cs).
```

By induction the harmonic fraction of primes $q$ in it with $H(q)\ge j-1$ is at least this value. Mark **only those successful primes**, thinning by a constant in the cell to make their harmonic marking probability exactly this target. A cell with target zero uses no marks. This constructs actual coefficients in $[0,1]$ for (13), depending on the entire table of child heights but not on the parent name. The argument makes no assumption that the descendants of distinct child primes are independent.

The resulting sum is

```math
I_0=I+O(t^{-6}I/b)+O(T^{-20}).                  \tag{17}
```

Indeed in a cell the reciprocal prime mass is
$(\log2)/m+O(m^{-2})$ by the [prime number theorem with remainder][N]. Replace it by $\log((m+\log2)/m)$, the exact length in $s$. The profile has bounded derivative away from its two corners and is globally Lipschitz. Summing the quadrature errors and the losses of partial cells gives $O(1/(uM))=O(T^{-20})$, since $t\ge t_0$. The interval lost near $s=0$ is of length $O(t^{-6})$ and its integrand is $O(\epsilon e^{a(z-R)})$, giving the other error by (16).

A single mark implies $H(p)\ge j$. In (13)–(17),

```math
t^{-6}(u^{-2}+1/b)+\epsilon=o(b^3),\qquad
    t^{-7}+T^{-20}=o(\epsilon b e^{-aR}).
```

For the first use $T^{-6+5.4}U^{24}$; for the second, $t^{-7}\le T^{-7}U^{28}$ whereas $\epsilon b e^{-aR}\gg T^{-7}U^{44}$. Thus

```math
P_y(j)\ge (1-o(b^3)) I-o(\epsilon b e^{-aR})
                      \ge\psi(z).
```

This completes the induction. The width $R$ was set using the additive accuracy in (12), not a relative estimate for rare child primes.

### 7. From a thin profile to positive density

Let $g_0(t)=c(t-t_0)-R$. For integer $1\le j\le g_0(t)$, apply (14) at $j'=\lceil g_0(t)\rceil+1$; its argument lies in $(R-2,R-1]$. Thus

```math
P_y(j)\ge c_3 U^{-6}
```

for a fixed $c_3>0$. To increase this to a constant, suppose we already have $P_y(j)\ge v$ for $1\le j\le g_0(t)-16i$, where $c_3U^{-6}\le v\le1/10$. For the next range, $1\le j\le g_0(t)-16(i+1)$, take just the complete cells with $1\le s\le5$, discarding an end cell if needed. Then $j-1\le g_0(\log m)-16i$ since $5c<16$; $j=1$ requires no argument. Thin successes at height $j-1$ to harmonic proportion $v$ in each cell. The first moment in the reciprocal model is $4v+O(T^{-20})$, and all pairs lie in the interior since $2/e<1$. By (12) and inclusion-exclusion the new probability is at least

```math
4v-8v^2-O(t^{-7}+T^{-20})\ge2v .
```

In $O(\log U)$ such rounds we get probability at least $1/10$ uniformly up to $g_0(t)-O(\log U)$.

At $t=T$,

```math
c=e(1-b^2/2+O(b^3)),\qquad
   g_0(T)-O(\log U)
      = eT-\frac{e\pi^2}{98}\frac{T}{U^2}
                       +O\left(\frac{T\log U}{U^3}\right).
```

Therefore for sufficiently large $C$ this height exceeds (4) by more than 2. On $(x,2x]$ the center varies by $o(1)$; replacing harmonic by uniform prime sampling costs at most a factor two in the positive proportion. Taking $x$ half as large establishes (1). The center (4) is eventually increasing with derivative at most $e$ in $T$ and satisfies the extra condition of (3). This proves Theorem 2. $\square$

For either theorem a simultaneous lower bound also follows for the length of **any** sequence of Euler and Carmichael operations sending an input integer to 1. Indeed for every prime $q\mid n$, $q-1$ divides both possible outputs. A chain starting there thus forces at least $H(q)$ operations. Replacing $D$ by $H_0(n)-1$ costs a shift of one in the deficit.

[FKL]: https://arxiv.org/pdf/0904.0473#page=6
[FC]: https://arxiv.org/pdf/0904.0473#page=5
[P]: https://github.com/plasma-ai/erdos-408/blob/8ff35f2226e581306b082f30f383afe92e04b4a2/paper/totient_iterates.tex#L123-L233
[N]: https://arxiv.org/pdf/2206.12557v2#page=1
[M]: https://arxiv.org/pdf/math/0504289#page=4
[BB]: https://zenodo.org/records/24986379/files/Bansemer-Breyer_Shifted-primes-further-consequences.pdf?download=1#page=71
[R]: the-lower-tail-of-the-full-pratt-height.md
[S]: a-nearly-linear-bound-for-pratt-trees.md
[W]: the-prime-mass-of-a-long-totient-word.md
