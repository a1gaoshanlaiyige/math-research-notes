# Covering every reduced class in a Pratt generation
## A width profile, simultaneous small divisors and a factorial

> **导读**　固定 0<θ<1，每步从素数 p 只走到 p−1 中不超过 p^θ 的素因子。令 L=log X，T=log L。对 h/T 在指定区间内的各代，路径数、不同标签数、同时覆盖每个小模数全部既约类的范围，这三者的对数除以 T 有同一个轮廓。θ≤1/2 时无附加分布假设，更大 θ 需正文 (2)。由此，几乎所有素数或整数起点在一整段迭代次数上，对 φ、λ 的任意排列，最后一步用 φ 时都含有阶乘 ⌊L^c⌋!，最后一步用 λ 时都含有从 1 到 ⌊L^c⌋ 的最小公倍数。无条件可取 0<c<0.64118…（上限满足 α·2^α=1），EH 下可取 0<c<1。本文为研究稿，未经同行评议。

### 1. Results and inputs

Let $X$ grow, $L=\log X$, $T=\log L$, with natural logarithms. Choose either a uniform prime in $(X,2X]$ or a uniform integer there. For a prime start generation zero with the prime itself. For an integer start it with the distinct prime factors of the integer. At a prime $p$ take the distinct children

```math
r\mid p-1,\qquad r\le p^\theta,\qquad r\ \text{prime}
                              \qquad(0<\theta<1).
```

Call these the spread links. In generation $h$, write $P_h$ for the number of paths (occurrences), $Z_h$ for the number of distinct prime labels, and $R_h$ for the largest integer $D$ such that for every $1\le d\le D$, every reduced class modulo $d$ contains a label in this generation. Put $R_h=0$ for an empty generation. All three quantities use the displayed restriction at **each** link.

Set

```math
a=-\log\theta,\quad x_\theta=(a+e^{-1})^{-1},\qquad
 \psi_\theta(x)=x\left(1+\log(1/x-a)\right)
                            \quad(0<x<1/a).
```

It is positive precisely for $0<x<x_\theta$.

**Theorem 1.** For any compact interval $I\subset(0,x_\theta)$ and any $\epsilon>0$, outside probability $O(L^{-b})$ for some $b>0$, simultaneously for every integer $h$ with $x=h/T\in I$,

```math
L^{\psi_\theta(x)-\epsilon}\ \le R_h\ \le 4 Z_h\ \le 4P_h\
                        \le 4 L^{\psi_\theta(x)+\epsilon}.             \tag{1}
```

For the lower bound each class has witnesses through $\gg T$ different first children of the prime root, or $\gg T$ different starting prime factors of the integer. We do not demand disjoint paths after that. For $h\ge(x_\theta+\epsilon)T$ the generations are all empty except on another event of probability $O(L^{-b})$.

For $0<\theta\le 1/2$ everything in Theorem 1 is unconditional. For larger $\theta$ assume the following distribution estimate for each fixed $\rho<\theta$, $0<\rho$, and every $B>0$, with $\mathcal P(y)=\{p:e^y<p\le2e^y\}$ and uniform probability on it:

```math
\sum_{r\le e^{\rho y},\ r\ {\rm prime}}
   \left|\Pr_{p\in\mathcal P(y)}(r\mid p-1)-\frac1{r-1}\right|
                             \ll_{\rho,B} y^{-B}.                    \tag{2}
```

This is all the extra distribution input to both sides of (1). We use the ordinary Bombieri–Vinogradov theorem also for composite moduli in two subpower ranges. [Ford–Konyagin–Luca, (1.1)–(1.2)][BV] record the classical theorem and Brun–Titchmarsh. In particular (2) holds up to the indicated threshold $1/2$; Elliott–Halberstam (EH), even just its fixed class 1 version, gives (2) for every $\theta<1$. Using the exact prime population instead of the logarithmic integral costs less than any power of $1/y$ by the prime number theorem.

**Corollary 2.** Write $\alpha_\theta$ for the positive solution of

```math
\alpha_\theta=\theta^{\alpha_\theta}.
```

For any $0<c<\alpha_\theta$, there is a fixed interval of positive length of values $h/T$ on which the following holds simultaneously, with the same type of exceptional bound as in (1). Take **any** word of $h+1$ successive applications of Euler's function $\varphi$ or Carmichael's function $\lambda$ to the starting number. With $m=\lfloor L^c\rfloor$, the result is divisible by

```math
\begin{cases}
    m! &\text{if the last application is }\varphi,\\
    \operatorname{lcm}(1,\ldots,m)&\text{if the last application is }\lambda .
 \end{cases}                                                         \tag{3}
```

Unconditionally we may take every $c<\alpha_{1/2}=0.64118\ldots$ with $c>0$. Under EH we may take every $0<c<1$. These are not assertions of the optimal unconditional exponents for unrestricted chains.

[Theorem 4.5 of Erdős–Granville–Pomerance–Spiro][EGPS] gives simultaneous divisibility of a totient iterate by all primes up to a small fixed power of the logarithm for almost all integers. Their proof already uses one common iterate; compare [Ford–Konyagin–Luca, p. 3][FC] for prime chains. The spread height threshold and the fixed-block method are not put forward as new. See [Ford–Konyagin–Luca, Theorem 3 and §4][FKL] and, for spread height, the preprints of [Bansemer–Breyer][BB] and [their companion paper][BC]. We use neither preprint as an input. Our focus is the simultaneous coverage **inside** the profile, including all reduced classes, and the effect of identifying equal labels. No priority is claimed.

### 2. Upper estimates by tilting

Fix $z>0$, and write $F_z(p)=\sum_{h\ge0}z^h P_h(p)$ for a prime root. For any

```math
\beta>0,\qquad z\theta^\beta/\beta<1
```

we have

```math
\mathbb E_{p\in\mathcal P(y)} F_z(p)
                                  \ll_{\theta,z,\beta} y^\beta
                           \qquad (y\ge1).                             \tag{4}
```

The same bound holds for integer roots. Indeed the sum of log labels in any one generation is at most the log of the root, by multiplication of distinct factors at each occurrence. Also the number of levels is $O_\theta(1+\log y)$ since at every step log size drops by at least a factor $\theta^{-1}$. Thus $F_z(p)\ll(1+\log p)^C$ pointwise for fixed $z,\theta$.

For primes, induct with bound $K y^\beta$ and $K\ge1$ large. All descendants used in the induction step have log size at most $\theta(y+\log 2)<y-1$ for large $y$, so one may induct on integer strips in $y$, proving the assertion at all real points of a strip. For $v$ between $\rho y$ and $\theta(y+\log 2)$ with $0<\rho<\theta$ fixed, the induction assumption yields

```math
\sum_{r\le e^v}F_z(r)\le(1+o(1))K e^v v^{\beta-1},\qquad
 \sum_{r\le e^v}\frac{F_z(r)}{r-1}
                         \le (1+o(1))K v^\beta/\beta .
```

Here and below a letter indexing prime labels runs over primes. For the first inequality sum dyads **ending at** $e^v$, using the prime number theorem, with $r\le e^{v-\sqrt v}$ negligible by the pointwise bound. For the second use partial summation, with the first estimate available in just the same way at every large intermediate log size. Restricting that partial summation to $e^{\rho y}<r\le e^{\theta(y+\log 2)}$ gives an upper bound

```math
K y^\beta\left((\theta^\beta-\rho^\beta)/\beta+o(1)\right)
```

by dropping the negative lower endpoint. The errors here are uniform in $K\ge1$.

Use $F_z(p)=1+z\sum_r F_z(r)$ over children. Up to $e^{\rho y}$ apply (2), multiplying its error by at most $O(y^C)$. On the remaining interval Brun–Titchmarsh gives probability at most $C_\theta/(r-1)$. The leading coefficient in units $K y^\beta$ is therefore at most

```math
\frac z\beta\left(\rho^\beta+
                               C_\theta(\theta^\beta-\rho^\beta)\right).
```

Take $\rho$ sufficiently close to $\theta$, then start the induction above a fixed threshold. This proves (4). For integers average the sum over the initial factors using probability $\ll1/r$ and partial summation.

Apply Markov to (4) with $y=L$. The infimum of $\beta-x\log z$ under the strict restriction in (4) is $\psi_\theta(x)$: take $\beta=x/(1-ax)$ and let $z$ approach $\beta\theta^{-\beta}$ from below. Indeed this minimizes $\beta(1-ax)-x\log\beta$. A finite cover of $I$ gives a strict choice with exponent $<\psi_\theta(x)+\epsilon/2$ in each patch. The union costs $O(T L^{-\epsilon/2})$. Further, if $R_h\ge1$, the largest power of two at most $R_h$ has at least $R_h/4$ reduced classes, giving the deterministic comparison in (1). For the empty-generation conclusion apply the same estimate at a single fixed $x\in(x_\theta,\min\{1/a,x_\theta+\epsilon\})$ where the exponent is negative, and use that a missing generation has no successor.

### 3. A small-probability inequality

Fix a reduced class modulo $d$; let $b_j(y)$ be the probability that a prime in $\mathcal P(y)$ reaches this class in exactly $j$ spread links. Only presence is counted. In particular if several paths merge, none of the following estimates needs their events to be independent.

Fix $a<A<C$, $0<\delta<1$. There is an $\eta>0$ such that for each fixed $B$, uniformly in $d$, the class and $j$, for large $y$,

```math
b_{j+1}(y)\ge (1-\delta)\min\left\{\eta,\int_A^C b_j(ye^{-s})\,ds\right\}
                                -O_B(y^{-B}).                        \tag{5}
```

Choose $e^{-A}<\rho<\theta$. Take the set of primes $r$ successful at depth $j$ in the union of the dyads $\mathcal P(u)$, $y e^{-C}\le u\le y e^{-A}$. Every such $r$ is at most $e^{\rho y}$. Write $W=\sum_r 1/r$ on this set. Then

```math
W\ \ge\ \int_{y e^{-C}}^{y e^{-A}}
          e^{-u}\#\mathcal P(u)\, b_j(u)\,du
      \ \ge\ (1-o(1))\int_A^C b_j(y e^{-s})\,ds .
```

Indeed any single prime contributes at most the integral of $e^{-u}$ from $\log(r/2)$ to $\log r$, exactly $1/r$. This avoids any loss in passing from dyadic probabilities to harmonic mass.

Retain the candidates independently with probability $t=\min(1,\eta/W)$, taking $t=1$ for $W=0$. The expected number dividing $p-1$ is at least $tW-O_B(y^{-B})$ by (2). Put $X'=e^y$. For distinct $r,r'$ with $rr'\le(X')^{1-\nu}$, Brun–Titchmarsh bounds the sum of their pair probabilities after retention by $O_\nu((tW)^2)$. Here $0<\nu<(1-\rho)/3$. In particular for $\theta\le1/2$ the following second pair estimate could be omitted by taking $\nu$ small enough.

For the remaining pairs fix the first successful prime $r$ but drop the success condition on the other one. We must have

```math
p=m r r'+1,\quad 1\le m\le2(X')^\nu,\quad
             r'>(X')^{1-\nu-\rho}.
```

For fixed $m,r$, sieve $u,mru+1$ for $u\le 2X'/(mr)$. The number is

```math
\ll_\rho \frac{X'}{mr\,y^2}\frac{mr}{\varphi(mr)} .
```

For example apply [Ford–Konyagin–Luca, Lemma 5.1][SI] to these two forms. At every prime not dividing $mr$ the roots are distinct. The bad-prime sum of $(\log\ell)/\ell$ over $\ell\mid mr$ is $O(\log(2y))$, by splitting at $y^2$, and the log of the sifting length is $\gg_\rho y$. The singular product is $O(mr/\varphi(mr))$, with the parity obstruction harmless since both primes exceed two. On summing in $m$, using $\sum_{m\le z}1/\varphi(m)\ll 1+\log z$ by expansion over squarefree divisors, and dividing by the prime population, we obtain $O_\rho((\nu+1/y)/r)$. Hence these pairs cost at most $O_\rho((\nu+1/y)tW)$ even dropping one retention factor. Choose $\nu$ small in terms of $\rho,\delta$, then $\eta$ small. Bonferroni through pairs proves (5). The independent retention here is auxiliary; a retained hit implies an actual hit.

### 4. Many steps at one prescribed generation

Fix $x_0\in(0,x_\theta)$ and $0<\gamma<\psi_\theta(x_0)$. We prove that on a neighborhood of $x_0$ the lower estimate with target $L^\gamma$ works. In §§4–5 let $h$ be the target generation for a prime root and **one more** than the target generation for an integer root: the last sampling of its initial prime factors is a virtual link, not a spread link. Thus $h/T$ differs from the requested ratio by at most $1/T$; work on a slightly smaller neighborhood if necessary. We reserve two final steps at the root end. We first prove that for some fixed $0<\sigma_1<\sigma_2<1$, $b_*>0$, for every class in question,

```math
b_{h-2}(y)\ge b_*
                \quad(L^{\sigma_1}\le y\le L^{\sigma_2},\quad d\le L^\gamma).
                                                                       \tag{6}
```

Thus even when the terminal class is small on the scale of the original prime population, it has a fixed positive success probability on a broad band.

Work in $v=\log y$. Choose $A>a$ sufficiently close to $a$, $\delta>0$ small, and then a large **fixed** integer $k$. For real $Q$ in a fixed small neighborhood of $k/x_0$ take $C>Q+1$ uniformly and put

```math
G(Q)=\tfrac12(1-\delta)^k
                       \frac{(Q-1-kA)^{k-1}}{(k-1)!}.
```

We can and do have $Q-1>kA$, $G(Q)>1$ and

```math
(x_0/k)\log G(Q)>\gamma                         \tag{7}
```

with a positive margin. Indeed at $Q=k/x_0$ the limit of the left side as $k$ grows is $x_0(1+\log(1/x_0-A)+\log(1-\delta))$ by Stirling. All constants of (5) may now be fixed.

Here is the block estimate. Suppose on a shell $v\in[v_0,v_0+1]$ there is a lower bound $b$ at some generation, with $b\le b_*$, $b\gg L^{-\gamma}$. Assume all log sizes $y$ used below are at least $L^{\tau/2}$, with a fixed $\tau>0$. After $k$ more steps on the shell translated by $Q$ there is a lower bound

```math
\min(b_*,G(Q)b).
```

To see this, start with $b$ on the given shell and zero outside. Iterate the positive operator $f(v)\mapsto (1-\delta)\int_A^C f(v-s)\,ds$ $k$ times. In the comparison with (5) all formal integrals stay below $\eta$ if $b_*(1+C)^k<\eta$. At each step the comparison error satisfies a recursion with multiplier at most $1+C$ and added error $O_B(L^{-\tau B/2})$; take $\tau B/2>\gamma+1$. At a point of the new shell the sum of the $k$ steps must lie in an interval of length one inside $[Q-1,Q+1]$. Its volume density with respect to Lebesgue measure in the step variables is $(s-kA)^{k-1}/(k-1)!$ there, by simplex volume; the upper cuts at $C$ are inactive. Hence the formal value is at least $2G(Q)b$, absorbing the error. This comparison only uses large log sizes: below the starting shell the formal functions vanish, and the bounded shifts needed at its edge can be included within the stated margin.

Write

```math
h-2=kJ+\ell,\qquad 0\le\ell<k .
```

Take the initial shell $[\tau T,\tau T+1]$ and

```math
Q=\frac{\log y-\tau T}{J}.
```

Choose $\tau>0$ sufficiently small, $\sigma_1,\sigma_2$ sufficiently close to 1, and the neighborhood of $x_0$ sufficiently narrow. Then $Q$ stays in the chosen range and $J\log G(Q)>(\gamma+\epsilon_0)T$ for some $\epsilon_0>0$, by (7). At generation zero, [Siegel–Walfisz][SW] gives a lower bound $1/(2d)$ on the initial shell enlarged to the left by $kC$: the moduli are at most a fixed power of the log size, since $L^\gamma\le y'^{\,2\gamma/\tau}$ for $y'\ge L^{\tau/2}$. Using (5) a bounded number $\ell$ of times, integrating over a fixed positive-length subinterval at each step, gives a bound $c_0/d$ on the initial shell at generation $\ell$, with $0<c_0\le b_*$ fixed. In all these steps the additive errors are negligible relative to $L^{-\gamma}$. Now apply the block estimate $J$ times. As each comparison amplifies by $G(Q)>1$ before clipping, we reach $b_*$. This proves (6).

### 5. Amplification and the simultaneous event

Choose $\sigma_2<\sigma_3<\sigma_4<1$. For the class under study let $\mathcal R_1$ be its successful primes at depth $h-2$ in

```math
L^{\sigma_1}\le\log r\le L^{\sigma_2}.
```

Their sum of $1/(r-1)$ is $\gg T$, by (6) and the integral comparison before (5) with endpoints shortened by $\log 2$. For $L^{\sigma_3}\le y\le L^{\sigma_4}$, count the divisors of $p-1$ in $\mathcal R_1$, $p\in\mathcal P(y)$. These links satisfy the spread restriction. Write $\mu=\sum_{\mathcal R_1}1/(r-1)$. The first moment is $\mu+O(y^{-2})$ and the second factorial moment is at most $\mu^2+O(y^{-2})$. Indeed the moduli for the latter are products of two distinct primes, bounded by
$\exp(2L^{\sigma_2})<\exp(y/3)$, with multiplicity two. Apply ordinary Bombieri–Vinogradov to these two sums, using the exact dyadic prime population as in (2). The implied constants are independent of the chosen sublist. Chebyshev gives

```math
b_{h-1}(y)\ge 1-O(1/T)
                     \qquad(L^{\sigma_3}\le y\le L^{\sigma_4}).         \tag{8}
```

For the last step take **all** primes $\mathcal R_2$ with $L^{\sigma_3}\le\log r\le L^{\sigma_4}$. At a prime root count those dividing $p-1$; at an integer root count those dividing the integer itself. Let $N$ be this count. Use the weights $w_r=1/(r-1)$ or $1/r$, respectively. By the prime number theorem and (8),

```math
\mu_2=\sum_{\mathcal R_2}w_r=(\sigma_4-\sigma_3)T+o(T),\qquad
                       \sum_{\mathcal B} w_r\ll1 ,                   \tag{9}
```

where $\mathcal B$ denotes the primes in $\mathcal R_2$ failing at depth $h-1$ for this class. Indeed on each dyad with lower endpoint $e^v$ in the indicated log range the latter sum is $O(1/(vT))$; a partial last dyad and a possible first endpoint do not matter.

Here it is important to separate a common event from a class-specific one. We have for some $b_1>0$

```math
\Pr(N<\mu_2/4)\ll L^{-b_1}.             \tag{10}
```

Take an even $k=10T+O(1)$ and truncate
$2^{-N}=\sum_j(-1/2)^j\binom Nj$ after $j=k$, an upper bound by Bonferroni. On taking expectations, replace the binomial moments by elementary symmetric polynomials in $(w_r)$. All moduli are squarefree and at most $\exp(kL^{\sigma_4})< X^{1/3}$. Each occurs only once, not once per permutation. For prime roots the total absolute error is $O_B(L^{-B})$ by ordinary Bombieri–Vinogradov; for integer roots it is $O(X^{-2/3})$ by rounding. Completing the same expansion on the independent model costs at most $(\mu_2/2)^{k+1}/(k+1)!$. Thus

```math
\mathbb E 2^{-N}\le e^{-\mu_2/2}
                    +\left(\frac{e\mu_2}{2(k+1)}\right)^{k+1}
                    +O(L^{-5}),
```

and (10) follows by Markov.

On the complementary event there are at least $\mu_2/4$ candidate first branches. If fewer than $\mu_2/8$ of them succeed, the number in $\mathcal B$ is at least $k'=\lfloor\mu_2/8\rfloor$. For a specified $k'$-set the probability they are all present is $\ll\prod w_r$ by Brun–Titchmarsh in the same modulus budget, or trivially for integers. By (9) this gives the bound

```math
\ll \frac{O(1)^{k'}}{k'!}
                              = \exp(-\Omega(T\log T)).              \tag{11}
```

Here $O(1)^{k'}$ denotes a fixed positive constant to that power. In particular the union over all our $O(T)$ generations and at most $O(L^{2\gamma})$ pairs of moduli and classes costs

```math
O(L^{-b_1}) + O(T L^{2\gamma})
                                      \exp(-\Omega(T\log T)).
```

The first term is paid **once**, since (10) does not mention the target or generation. Nor did the proof multiply probabilities of continuation from different children. For each target the bad list is a deterministic subset of primes, regardless of how many of the lower trees overlap; only simultaneous divisibility of the root by specified first factors (of the shifted root for prime sampling) was tested.

Finally, to obtain the stated uniform lower bound take $\epsilon$ smaller if necessary, then at each $x_0\in I$ take $0<\gamma<\psi_\theta(x_0)$ so that $\gamma>\psi_\theta(x)-\epsilon$ on the chosen neighborhood, shrinking it as needed. A finite subcover allows all constants and all powers of saving to be fixed. This proves Theorem 1.

### 6. Distinct parents, not path counts

The profile is largest at $x=\alpha_\theta/(1+a\alpha_\theta)$ and its maximum is $\alpha_\theta$, by differentiation. Also $\alpha_\theta\to1$ as $\theta\uparrow1$. Choose an interval where the exponent left in (1) exceeds $c$ by a fixed margin. Thus $R_h\ge 8m$ throughout that interval with the claimed exceptional bound.

For any integer $s$, both $\lambda(s)$ and $\varphi(s)$ are multiples of $r-1$ for every prime divisor $r$ of $s$, by reduction of the unit group onto the units modulo $r$. So after **any** $h$ choices, every terminal prime of generation $h$ divides the resulting integer $s$. In particular the class 1 modulo each $d\le m$ supplies a terminal prime whose predecessor is divisible by $d$, giving the least common multiple in (3).

For a last application of $\varphi$, the stronger input is

```math
\prod_{r\ {\rm distinct\ terminal}}(r-1)
                                                   \ \mid\ \varphi(s).
```

Fix a prime $q\le m$ and let $d=2^j q$ with $j$ maximal subject to $d\le8m$. Among the units modulo $d$, exactly $\varphi(d)/\varphi(q)\ge 2^{j-1}$ lie over 1 modulo $q$. The corresponding terminal primes are different. Hence

```math
v_q(\varphi(s))\ge 2^{j-1}>2m/q
                    \ge m/(q-1)\ge v_q(m!).
```

We use distinctness separately for each $q$; a terminal may contribute to several valuations. Repeated paths to the same prime would not justify the product. This proves Corollary 2.

### 7. A variant with a prescribed list of shifts

Here is a version of the **lower** estimate only, requiring no more than the classical theorem in the unconditional range. Take a fixed finite family of tables $b$ of nonzero bounded integers on the reduced classes of a fixed modulus $D$; extend the tables arbitrarily with nonzero bounded values elsewhere. At each of $h$ stages use one chosen table on the whole generation, replacing $r\mid p-1$ by

```math
r\mid p-b(p\bmod D),\qquad r\le p^\theta .
```

Only use this rule at primes exceeding twice the largest absolute table entry and $D$; count smaller primes as leaves. The integer starting convention is unchanged.

For $\theta\le1/2$, the lower estimate in (1), including the number of different first branches, holds simultaneously for every word in these tables and all the indicated $h$, still with failure probability $O(L^{-b_2})$ for some $b_2>0$. For larger $\theta<1$ the same holds assuming EH in the [maximum over reduced classes form, (1.3)][MAX]. We make no assertion here that a prime dividing a shifted number must divide the multiplicative order of a specified element.

To verify this, use only the large intermediate primes of §§3–5. In the single-link estimate sum over the reduced parent classes $i\bmod D$. For a candidate child $r$ coprime to all fixed data, the congruences $p=i\bmod D$, $p=b(i)\bmod r$ give a single reduced class modulo $Dr$. Thus the main probabilities sum to $1/(r-1)$. The total discrepancy is smaller than any power of $1/y$ as in (2), using a slightly larger distribution exponent still below the threshold and [the same classical maximum form][MAX]. The pair bound in (5) can drop the class condition on the parent and sum over the finitely many shifts. With $mru+b(i)$ instead of $mru+1$, a common divisor of $mr$ and $b(i)$ makes a large prime impossible; otherwise the additional bad primes divide fixed integers, leaving the same sieve estimate. These bounds are uniform in the remaining word used to define the successful children.

In (8) and (10) similarly insert a factor $D$ in the prime-root modulus budgets, still below $e^{y/3}$ and $X^{1/3}$, respectively, for large parameters. Thus (10) needs to be paid only for the finitely many root tables, not for the whole words. In (11) the extra union factor is $\exp(O(T))$, absorbed by the factorial saving. For integers, the virtual link of §4 uses no table; there are exactly as many real table choices as the requested generation, so the same argument works. This proves the variant. $\square$

[EGPS]: https://math.dartmouth.edu/~carlp/iterate.pdf#page=31
[FC]: https://arxiv.org/pdf/0904.0473#page=3
[FKL]: https://arxiv.org/pdf/0904.0473#page=5
[BV]: https://arxiv.org/pdf/0904.0473#page=2
[SI]: https://arxiv.org/pdf/0904.0473#page=12
[SW]: https://arxiv.org/pdf/2108.10878#page=3
[MAX]: https://arxiv.org/pdf/1311.4600#page=1
[BB]: https://aixiv.online/abs/2612.03055
[BC]: https://aixiv.online/abs/2612.03111
