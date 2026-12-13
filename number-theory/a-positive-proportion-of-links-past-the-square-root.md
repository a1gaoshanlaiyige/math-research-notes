# A positive proportion of links past the square root
## Two small improvements using a published one-sided progression estimate

> **导读**　每步从素数 p 走到 p−1 的素因子。只许走到平方根以下时，几乎所有素数的链长主项系数为 1/(log 2+1/e)。如果再允许一个固定的、位于 1/2 与 17/32 之间的指数区间，本文给出的链长下界系数严格更大，且所取长链中有正比例的步子越过平方根。所有既约类的同时覆盖和 φ、λ 混合迭代中的阶乘范围也严格增大。用到 Fouvry 论文引理 7 的正下界，未把增量写成未知常数之外的具体小数。本文为研究稿，未经同行评议。

### 1. Result and scope

Use the two samplings of [Covering every reduced class in a Pratt generation][X], denoted by [X]: a uniform prime or a uniform integer in $(X,2X]$. For a prime, generation zero consists of that prime. For an integer it consists of its distinct prime factors. Put $L=\log X,\ T=\log L$, with natural logarithms.

Fix constants

```math
\tfrac12<\theta_1<\theta_2<K<17/32.
```

At a prime $p$ use the following two disjoint types of child primes $r$, in both cases requiring $r\mid p-1$:

```math
\text{ordinary:}\quad r\le p^{1/2},\qquad
  \text{marked:}\quad p^{\theta_1}<r<p^{\theta_2}.
```

In particular we allow no intermediate ratios between $1/2$ and $\theta_1$. Let $\kappa=\min(1,\alpha_K)>0$, with $\alpha_K$ as in [Fouvry, Lemma 7][F]. Define

```math
\begin{split}
 a&=\log 2,\qquad w=\kappa\log(\theta_2/\theta_1),\\
 \psi(x)&=x(1+\log(1/x-a)),\qquad \beta(x)=x/(1-ax),\\
 D(x)&=\frac{\log 2}{12}\,xw\beta(x),\qquad
 M(x)=xw\beta(x)/20\qquad(0<x\le1).
\end{split}                                                          \tag{1}
```

**Theorem.** On any compact interval in $0<x\le1$ with $\psi(x)+D(x)>0$, for any $\epsilon>0$, the following holds with failure probability $O(L^{-b})$ for some $b>0$. Simultaneously for every generation $h$ with $x=h/T$ in the interval, every modulus

```math
1\le d\le L^{\psi(x)+D(x)-\epsilon}
```

and every reduced class modulo $d$, there is a path to a prime in that class at exactly generation $h$, with at least $M(x)T$ marked links. Moreover one can start such paths through $\gg T$ different first children for prime sampling, or $\gg T$ different initial factors for integer sampling.

This uses no distribution conjecture. We take a published lemma as an input, not reprove or numerically optimize it. In particular $D(x)$ is **positive**, not an explicit decimal improvement independent of the unspecified $\alpha_K$.

Two consequences are worth stating. Write

```math
x_*=(\log 2+1/e)^{-1},\qquad \alpha=2^{-\alpha}>0,\qquad
                         x_0=\frac{\alpha}{1+\alpha\log2}.
```

* There is a constant $c_1>x_*$ such that outside the same type of exceptional set a prime has Pratt height at least $c_1\log\log X$. Here height counts links in a longest chain down to 2. One can already attain this lower bound on the length of a partial chain with just the two allowed types. This is an almost-all assertion, not about the limsup.
* For every fixed $0<c<\alpha+D(x_0)$, throughout some interval of $h/T$ of fixed positive length, every word of $h+1$ applications of $\varphi,\lambda$ ends at a multiple of $\lfloor L^c\rfloor!$ if the last map is $\varphi$, and of $\operatorname{lcm}(1,\ldots,\lfloor L^c\rfloor)$ if the last map is $\lambda$. Both samplings apply.

Indeed $\psi(x_*)=0$, $\psi(x_0)=\alpha$; use continuity and in the second case the distinct-terminal argument of [X, §6], with $8\lfloor L^c\rfloor$ within the modulus budget. The small shift from a real multiple of $T$ to an integer is absorbed by strict margins.

The comparisons are with the [Ford–Konyagin–Luca, Theorem 3(a)][FKL] constant from Bombieri–Vinogradov, and the square-root case of [X], respectively. The gain is not an increase in the height of the tree **restricted** to square-root links. Compare [Bansemer–Breyer][BB] on an infinite chain using Mikawa and on spread height. We do not need that preprint or any almost-all result for unrestricted heights. We make no priority claim.

### 2. The two colours have different errors

For a prime chosen in $\mathcal P(y)=(e^y,2e^y]$, let a child be successful according to either of two arbitrary deterministic lists of primes, one list for each colour. For $i=0,1$ let $b_i(u)$ be the density of the corresponding list among primes in $\mathcal P(u)$. Write $b(y)$ for the probability of at least one successful child at the parent. Fix

```math
A>a,\quad C>A,\quad
 I\subset(-\log\theta_2,-\log\theta_1)
```

with $I$ a closed interval of positive length. For every fixed $0<\delta<1$ there is $\eta>0$ such that

```math
b(y)\ge(1-\delta)\min\left\{\eta,\
       \int_A^C b_0(ye^{-s})\,ds+\kappa\int_I b_1(ye^{-s})\,ds\right\}
                    -O(1/y).                                        \tag{2}
```

If the marked list is empty the error can instead be $O_B(y^{-B})$ for every fixed $B>0$, by [X, (5)].

For the ordinary list use the union of the dyads corresponding to $s\in[A,C]$, and likewise for the marked list with $s\in I$. For large $y$ these give the required prime-size restrictions throughout the parent dyad, and every candidate is $\le e^{\rho y}$ for some fixed $\rho<K$. Let $W_i$ denote the sum of $1/r$ over the resulting candidates of colour $i$. As in [X, §3] each $W_i$ dominates $1-o(1)$ times the corresponding unweighted integral, by integration of $e^{-u}$ over $[\log(r/2),\log r]$.

For the ordinary candidates the expected number present is at least $W_0-O_B(y^{-B})$ by Bombieri–Vinogradov. For the others apply [Fouvry, Lemma 7, printed p. 1212][F] with $s=1$ there. This is the dyadic lower-bound formulation in that paper, not just existence of a least prime. In any dyad $R<r\le 2R$ meeting our marked range, all but at most $R/(\log R)^2$ moduli satisfy

```math
\pi(2e^y;r,1)-\pi(e^y;r,1)
                  \ge \alpha_K \frac{e^y}{\varphi(r)y}.
```

The exceptions have total reciprocal mass $O(1/y)$ since $\log R\asymp y$ and there are $O(y)$ dyads. Thus the expected marked count is at least $(1-o(1))\kappa W_1-O(1/y)$, with absolute, not relative, error.

Retain candidates independently with probability $t=\min(1,\eta/W)$, $W=W_0+\kappa W_1$, using $t=1$ if $W=0$. The pair estimates of [X, §3] require only the common size restriction $\rho<1$, not any distribution input for two large factors. For $0<\nu<(1-\rho)/3$ they give total retained pair cost

```math
O_\nu((tW/\kappa)^2)+
                      O_\rho((\nu+1/y)tW/\kappa).
```

The first term covers $rr'\le e^{(1-\nu)y}$; for the others one freezes $r$ and sieves $r'$ and $mrr'+1$ for $m\le 2e^{\nu y}$, dropping the other list restriction. Choose $\nu$ and then $\eta$ sufficiently small. Subtraction of the pair cost proves (2).

### 3. Fixed blocks with specified marks

Use $v=\log y$ and shells $[v_0,v_0+1]$ as in [X, §4]. Suppose a lower bound $b$ on such a shell for reaching a specified target with a specified number of steps and marks is available. Apply $k$ further steps from the parent end, asking for exactly $m$ extra marks in this block. Here $k$ is large but fixed, $0\le m\le k/2$. For a translation by $Q$ set

```math
E=Q-1-kA>0,\qquad Q+1<C,\qquad w'=\kappa |I|.
```

The gain factors we shall use are

```math
G_0=\tfrac12(1-\delta)^k \frac{E^{k-1}}{(k-1)!},\qquad
 G_m=G_0\binom{k}{m}(w')^m
                              \frac{(k-1)!}{(k-m-1)!\,E^m}.           \tag{3}
```

Starting with $0<b\le b_*$ for sufficiently small fixed $b_*$, the new shell has a lower bound $\min(b_*,G_m b)$, provided the accumulated error is $o(b)$ and $Q$ ranges in a fixed compact subinterval of the stated range.

Indeed, keep a separate function for each exact number of marks. For $j$ marks after a step, the two lists refer to continuations with $j$ and $j-1$ marks respectively; out-of-range functions are zero. Use initial data $b$ on the starting shell at zero extra marks and zero elsewhere. In the formal linear recursion from (2) all integrals are below $\eta$ by taking $b_*(2+C+|I|)^k<\eta$. The error in comparing to the actual probabilities is at most a constant depending on the block times the largest one-step error, by positivity and the Lipschitz bound for the minimum. The zero-mark component can use the ordinary-only error.

At a point of the translated shell, the total of the step lengths must lie in an interval of length one in $[Q-1,Q+1]$. Fix the $m$ marked lengths. They are each $<A$, so after their removal and subtraction of the ordinary minima $A$, the lower endpoint is at least $E$. No upper cut at $C$ is active. The remaining simplex has volume density at least $E^{k-m-1}/(k-m-1)!$ across the unit interval. Integrating the marked lengths and summing all $\binom{k}{m}$ positions gives at least $2 G_m b$, proving (3) with room for the error. This is an expansion of a **lower recursion for presence**; we have not added probabilities for disjointness of witness paths with different markings.

### 4. Where to switch

Fix a point $x$ in the stated range and choose

```math
0<\gamma<\psi(x)+D(x).
```

All calculations in (4)–(6) use this centre $x$. The actual ratio of generation to $T$ may vary in a sufficiently small fixed neighborhood. The goal is modulus $L^\gamma$ throughout it.

Choose $I$ so that $w'>0.9w$. For a large fixed $k$ take

```math
m=\lfloor kw\beta(x)/6\rfloor .
```

Here $w<\log(17/16)$, $\beta(x)<3.26$, so $1\le m<k/2$ for large $k$. With $Q$ near $k/x$, $A$ just above $a$, and $\delta$ sufficiently small, (3) gives

```math
\frac{x}{k}\log G_0\ \text{arbitrarily close to }\psi(x),\qquad
 \frac{G_m}{G_0}\ \ge\ \binom{k}{m}(w\beta(x)/3)^m
                                  \ \ge\ 2^m.                        \tag{4}
```

For the first claim use Stirling at $Q=k/x$, then continuity. For the second, $E\le 1.1k/\beta(x)$, each of the $m$ factorial factors is at least $k/2$, and $\binom{k}{m}\ge(k/m)^m$. In particular $(x/(2k))m\log 2$ approaches $D(x)$ as $k$ grows. All subsequent constants, including the choice $C>Q+1$ and the small clipping level $b_*$, are fixed independently of $X$.

Let $h$ denote the requested generation, and put $H=h$ for primes and $H=h+1$ for integers. The extra step for the latter means sampling the initial factors, **not** a marked or ordinary link. Reserve two steps at the root end and set

```math
H-2=kJ+\ell,\quad 0\le\ell<k,\qquad J_0=\lfloor J/2\rfloor,
                       \qquad Q=\frac{\log y-\tau T}{J}.
```

Here $L^{\sigma_1}\le y\le L^{\sigma_2}$, for fixed $\sigma_1<\sigma_2<1$ close to 1 and $\tau>0$ small. First fix the block so that (4) has the desired accuracy at $Q=k/x$. Then choose these three parameters and the neighborhood so that $Q$ stays sufficiently close to this value. By the strict margin for $\gamma$ and by (4), we can ensure, with some fixed $\xi>0$,

```math
\begin{split}
 J_0\log G_0+(J-J_0)\log G_m &>(\gamma+\xi)T,\qquad G_m>1,\\
 (J-J_0)m&>M(h/T)T,\\
 J_0\log G_0/T&>\psi(x)/2-0.01.
\end{split}                                                         \tag{5}
```

Indeed the available limiting lower bounds for the first two left sides divided by $T$ are $\psi(x)+D(x)$ and $xw\beta(x)/12$; the limiting lower bound for $(x/k)\log G_m$ is $\psi(x)+2D(x)>0$. If necessary extend the formulas continuously to a neighborhood of 1 for this choice, using the theorem only up to 1.

Start on $[\tau T,\tau T+1]$. For any reduced class modulo $d\le L^\gamma$ and the initial $\ell$ unmarked steps there is a lower bound $c_0/d$, $0<c_0\le b_*$, by Siegel–Walfisz on a fixed enlargement and [X, §4]: $d$ is at most a fixed power of the local log size, and one may integrate on any fixed subinterval of $[A,C]$ at each of these boundedly many steps. Use the first $J_0$ blocks without marks. The predicted lower bound at the switch is

```math
b_{\rm mid}=\min(b_*,(c_0/d)G_0^{J_0})
                              \ \gg\ L^{-0.4}.                      \tag{6}
```

In fact $\max\psi=\alpha<0.65$, $D(x)<0.012$, so that $\gamma-\psi(x)/2+0.01<0.35$. The expression with a single minimum is valid whether $G_0$ increases or decreases the input. All predicted starting values through these blocks are at least a constant times $L^{-0.7}$, by monotonicity in the block index and the two endpoints. All relevant log sizes are at least $L^{\tau/2}$, including the fixed margins for the linear comparison. Thus the unmarked errors in §2, with $B$ large enough, justify each of the first $J_0$ blocks.

At the switch the log sizes are at least $L^{0.48}$, even allowing for fixed block margins, by taking $\sigma_1>0.98$ and using the formula for $Q$. Hence the weaker error $O(1/y)$ of (2) is now $o(b_{\rm mid})$. Use $J-J_0$ blocks with exactly $m$ marks each. The predicted bounds never decrease, so (3) applies at every block, and we reach $b_*$ by (5). In particular the $O(1/y)$ error was **not** used starting at the initial class density. At the end we have probability at least $b_*$ throughout the entire indicated log-size band at depth $H-2$, with the desired number of marks.

### 5. Retaining all targets

Use the two remaining steps of [X, §5] with ordinary links only, apart from the virtual step for integers. To specify the probability bookkeeping, take $\sigma_2<\sigma_3<\sigma_4<1$. The successes just obtained have reciprocal mass $\gg T$ in the first band. In the second band $L^{\sigma_3}\le\log r\le L^{\sigma_4}$ the failure mass at depth $H-1$ is $O(1)$, by the same two-moment argument with moduli at most $\exp(2L^{\sigma_2})$; all these trial links have child below the square root. The common count of available branches out of the root is $\gg T$ except on an event of probability $O(L^{-b_1})$, by [X, (10)] with moduli at most $\exp(O(T)L^{\sigma_4})$. The class-specific loss of a fixed proportion of these branches to bad labels has probability $\exp(-\Omega(T\log T))$, as in [X, (11)]. None of these steps requires two paths to stay disjoint. The latter error absorbs a union over $O(TL^{2\gamma})$ tests, and we pay the common error only once per neighborhood.

Finally take $\gamma$ close enough to $\psi(x)+D(x)$ and shrink the neighborhood so that $\gamma>\psi(h/T)+D(h/T)-\epsilon$ there. A finite subcover gives the theorem. $\square$

[X]: covering-every-reduced-class-in-a-pratt-generation.md
[F]: https://msp.org/ant/2013/7-5/ant-v7-n5-p07-p.pdf#page=7
[FKL]: https://arxiv.org/pdf/0904.0473#page=5
[BB]: https://aixiv.online/abs/2612.03055
