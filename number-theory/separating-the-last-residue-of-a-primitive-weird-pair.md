# Separating the last residue of a primitive weird pair
## A sharp count without any lower cutoff on the smaller prime

> **导读**　固定 $M=2^{k+1}-1$。对原始怪数 $2^kpq$，当过剩量不小于较大素数 $q$ 时，不限制两素数的比值，整层计数也恰为 $M/\log M$ 量级。其他情形中，上界里唯一尚未控制到这个量级的部分落在 $p-M$ 小于任意预先指定的正幂的近端；本文不声称已经得到整层所有情形的同阶上界。本文为研究稿，未经同行评议。

### 1. The distinction inside one layer

Write $M=2^{k+1}-1,\ P=\log M$, and let p and q be odd primes with $p<q$. We consider primitive weird numbers $2^kpq$: the proper divisors have sum greater than the number but no subset summing to it, and no proper divisor is weird. The excess is

```math
\Delta=M(p+1)-(p-M)q,\qquad t=\lfloor\Delta/q\rfloor .
```

Let $W_k^+$ count these numbers when $t\ge1$ and $W_k^0$ when $t=0$. Thus the former count requires a whole progression of forbidden residues, with at least two terms; the latter only tests its first term. There is **no** upper cutoff on $2^kpq$.

**Theorem.** As $k\to\infty$,

```math
W_k^+\asymp M/\log M .                           \tag{1}
```

More precisely put $\ell=\operatorname{nearest}(q/p)$, and $R=|q-\ell p|$. For $1\le Y\le M$, the count in $W_k^+$ with $Y\le R<2Y$ and $Y^2\ge M\ell$ is

```math
\ll M/P^2.
```

Within this count, requiring $\ell\ge K$ improves the bound to

```math
\ll M\big(P^{-2}K^{-1/2}+P^{-4}\big)
                     \quad(1\le K\le P^4).                        \tag{2}
```

All pairs in $W_k^+$ with $R^2<M\ell$ together number $O(M(\log P)^2/P^2)$. In contrast, for every fixed $0<\delta<.49$ we obtain

```math
W_k^0\ll_\delta\frac M P\left(1+
         \sum_{\substack{2\le d\le M^\delta\\M+d\ {\rm prime}}}
                                             \frac1d\right)
        \ll_\delta \frac{M\log P}{P}.                              \tag{3}
```

Thus the **entire** count with $p-M\ge M^\delta$ has order $M/P$ for every fixed $0<\delta<1$, extending the previous cutoff at a fixed fraction of M in [the counting paper][C]. We do not claim that the sum over small shifts in (3) is bounded, or that it gives a matching contribution. The direction of these shifts is to the right of M, unlike the left shifts of [the prime-distance problem][D].

The lower bound of (1) follows from [the triangular distribution][T], which counts the branches with $t\ge1$ in a fixed exponent band. Its branch $\ell=1$ has $p\sim2M$, also proving the lower bound with $p-M\ge M^\delta$. Below we prove the upper bounds, independently of the local prime asymptotic. We always use positive constants independent of k unless indicated otherwise.

### 2. Complementary counts

Put

```math
d=p-M,\quad Q=M(p+1)/d,\quad D=Q-q,\quad
 i=\lfloor\Delta/p\rfloor,\quad q=\ell p+r,\quad R=|r|.
```

By [C, §1][C], $M<p<2M,\ Q/2<q<Q,\ \ell\asymp M/d$, and the residue test gives

```math
0<\Delta-ip-M=(M-i)p-dq<d.                              \tag{4}
```

In particular each choice of $(p,i)$ gives at most one q:

```math
q=\left\lfloor(M-i)(1+M/d)\right\rfloor .         \tag{5}
```

When $t\ge1$, [C, proof of (5)][C] shows $tR<d$ and $t\le\ell+R+1$.

Work in the part $t\ge1$, without prescribing its value. Take $Y\le R<2Y,\ H=M/Y$. The integer $M-i-\ell d$ is nonzero: after multiplication by p it equals $dr+\Delta-ip-M$ by (4). Hence

```math
\ell\ll \min(Y,H),\quad |M-i-\ell d|\ll Y/\ell,\qquad
    t\ll \min(Y,H/\ell).
```

Indeed the first bound uses both nonvanishing and $R<d$. Also $\Delta<(t+1)q$, so

```math
\begin{split}
      i&\ll\min(\ell Y,H),\qquad D\ll\ell H,\\
      |d-M/\ell|&\ll Y/\ell^2+\min(Y,H/\ell).                     \tag{6}
 \end{split}
```

For each d there are $O(\min(Y/\ell,H))$ choices of i, hence of q. All widths in which we count integers may be increased by an absolute factor to absorb endpoints. In particular the bound for the number of d is valid even when $Y/\ell^2<1$, since the other summand is bounded below. Multiplication gives

```math
\#\{\text{pairs at fixed }Y,\ell\}\ll M/\ell^2 .         \tag{7}
```

Use $H$ with the first summand of the d-width and $Y/\ell$ with the second. This argument requires no prime sieve. Summing over $\ell>P^4$ costs $O(M/P^4)$ per dyadic range. From now on let $\ell\le P^4$.

### 3. The primes in the two windows

We use the elementary upper sieve of [the existence paper, §3][E] and [C, §3][C]. In particular the number of primes in an interval of length $V\ge M^{.09}$ above $M/2$ is $O(V/P)$ in the polynomial ranges here. The corresponding bound on a progression of step $g\le 2P^4$ with V consecutive indices is $O(Vg/(\varphi(g)P))$, where $\varphi$ denotes Euler's totient. Indeed discard nonunit classes and restrict the squared sieve weights of [E] at level $M^{.0001}$ to indices coprime to g, recomputing the weights on this restriction. Their denominator
$\sum_{a\le M^{.0001},(a,g)=1}\mu^2(a)/\varphi(a)$
loses a factor at most $\sum_{a\mid g}\mu^2(a)/\varphi(a)=g/\varphi(g)$, by separating factors dividing g. Here $\mu$ is the Möbius function. The congruence conditions in the index have the same densities and the same $O(1)$ rounding error as without a progression.

**Small R.** If $Y\le\sqrt{M/\ell}$, d and then q each lie in intervals of length $O(Y)$ by (6) and the definition of R. Apply the sieve twice when $Y\ge M^{.1}$ and count trivially otherwise. The sum over these dyadic ranges at this $\ell$ is $O(M/(\ell P^2))$, by geometric summation. For

```math
\sqrt{M/\ell}<Y\le\sqrt{M\ell}
```

the d-width in (6) is $O(H/\ell)$, and the q-width is still $O(Y)$. The two widths used as upper bounds exceed $M^{.1}$. Applying the sieve twice gives $O(M/(\ell P^2))$ per dyadic interval. There are $O(1+\log\ell)$ such intervals. Summation in $\ell\le P^4$, together with (7) for the tail, proves the stated bound for $R^2<M\ell$.

**Large R with a long second window.** Suppose $Y^2\ge M\ell$ and $H\ge M^{.1}$. Then the d-width is $O(Y/\ell^2)$. At fixed p a direct sieve on the interval of length $O(\ell H)$ for q would lose a factor $\ell$. Put $g=\ell+1$. Since

```math
\frac{gd}p=1+\frac{\ell d-M}{p},\qquad
       \left|\frac{gd}p-1\right|D\ll\frac{Y}{\ell M}\,\ell H=1,
```

we have $g\Delta/p=D+O(1)$. By (4), $\Delta/p$ has distance at most $d/p$ from the next integer. Consequently D is within a bounded distance of a multiple of g. Hence $q=Q-D$ belongs to $O(1)$ possible classes modulo g, in each of which there are $O(H)$ consecutive indices to sieve. The resulting bound is

```math
\ll \frac{M}{\ell^2 P^2}\frac{g}{\varphi(g)}. \tag{8}
```

**Large R with a short second window.** For $H<M^{.1}$ fix any possible i, of which there are $O(H)$. On the d-interval of length $O(Y/\ell^2)$ apply the two-prime sieve (proved in §4 below) to (5) and $p=M+d$. This costs $O(Y/(\ell^2 P^2))$ per i, which again suffices for (8).

Finally $\varphi(g)\ge\sqrt{g/2}$ by the prime-power formula. Summing (8) for $\ell\ge K$ gives (2), including the tail (7). Summing the dyadic ranges now gives (1): if $R^2\ge M\ell$ but the left endpoint Y of its bin has $Y^2<M\ell$, that bin was included in the small-R estimates.

### 4. A two-prime sieve on the reciprocal curve

We record the elementary uniformity needed for both counts. Let $\mathcal I\subset[B,2B]$ be an interval of length at most V, and $0\le i\le M/2$. Put $F(d)=(M-i)(1+M/d)$. In either of the following ranges the number of integral d in $\mathcal I$ for which $M+d$ and $\lfloor F(d)\rfloor$ are both primes greater than $M/2$ is $O(V/P^2)$:

```math
\begin{array}{ll}
       M^{.49}\le B\le M,\qquad V=B;\\
       M^{.98}\le B\le M,\qquad M^{.8}\le V\le 2B .
 \end{array}                                                       \tag{9}
```

The last use in §3 has $d\asymp M/\ell$ and $Y/\ell^2\gg M^{.8}$; one may split at a bounded number of dyadic boundaries and cap the individual containing lengths at B.

For $1\le a,b\le M^{.001}$, the joint divisibility count is

```math
\#\{d\in\mathcal I:\ a\mid M+d,\ b\mid\lfloor F(d)\rfloor\}
                   =\frac{|\mathcal I|}{ab}+O(V M^{-.0003}).      \tag{10}
```

Put $d=aj-M$ and use the circle interval $[0,1/b)$ for $F(d)/b\bmod1$. At frequency $1\le l\le M^{.001}$ the m-th derivative in j has magnitude comparable to

```math
\lambda_m=\frac{l a^m M^2}{b B^{m+1}}.
```

According as $B\ge M^{.70}$, $M^{.55}\le B<M^{.70}$, or $M^{.49}\le B<M^{.55}$, take $m=2,3,4$. In these ranges respectively,

```math
M^{-1.001}\le\lambda_2\le M^{-.097},\quad
  M^{-.801}\le\lambda_3\le M^{-.196},\quad
  M^{-.751}\le\lambda_4\le M^{-.445}.
```

Difference $m-2$ times with shifts between 1 and $J=\lfloor M^{.015}\rfloor$. By integration and constant sign, the final second derivative has size comparable to $\lambda_m$ times the product of the shifts. The second derivative estimate used in [C, §3][C] therefore bounds every final sum in absolute value by

```math
\ll V \sqrt{\lambda_m J^{m-2}}
                                       +1/\sqrt{\lambda_m}
                      \ll V M^{-.04}.
```

Indeed the lower bounds on V in the three ranges are $M^{.70},M^{.55},M^{.49}$ respectively. At each backward step the square of the sum divided by $V^2$ is at most a constant times $J^{-1}$ plus the largest corresponding differenced sum divided by V. This follows by zero extension, averaging J translates, Cauchy and expansion; $J\le V$. Thus the starting sum is $O(V M^{-.003})$, including for truncated intervals.

Convolve the circle interval enlarged or contracted at either end by $M^{-.0003}$ with a smooth positive probability kernel supported in that radius, using the full or empty set when necessary. The means differ from $1/b$ by $O(M^{-.0003})$. For frequencies above $M^{.001}$, the absolute coefficient tail is $O(M^{-.001})$ by four integrations by parts on the kernel. For lower nonzero frequencies use the last exponential sum bound. This proves (10). Apply [C, §3][C] with two squared sieve weights of cutoff $M^{.00002}$. The main term is $O(V/P^2)$, the moduli are within range and the total error is $O(VM^{8\cdot .00002-.0003})$. This proves (9).

### 5. Where the small-shift sum enters

For $t=0$ we have $0\le i<q/p\ll M/d$. At $d\ge M^{.49}$, split d into doubling intervals $[B,2B]$ starting at $M^{.49}$. There are $O(M/B)$ choices of i, all at most $M/2$ for M sufficiently large. By (5) and (9) this costs $O(M/P^2)$ per interval and $O(M/P)$ in total.

For $d<M^{.49}$, fix the prime $p=M+d$. Write $i=j d+b$ with $0\le b<d$. By (5),

```math
q=\left\lfloor (M-b)p/d\right\rfloor-jp.
```

For each b this is one progression of length $O(M/d^2)$ and step p. Here $M/d^2\ge M^{.02}$, and the upper sieve gives $O(M/(d^2 P))$ primes $q>p$. Indeed the small sieve factors are automatically coprime to p, and the total rounding cost $O(M^{.0004})$ with level $M^{.0001}$ is negligible. We may enlarge the interval in the index to the indicated length, since we only need to count values with no small prime divisor. Summing b gives $O(M/(dP))$.

It remains to bound the reciprocal weights. By (2) of [the distance paper][D], or the single upper sieve in §3 with the interval length as parameter,

```math
\#\{B\le d<2B:M+d\ {\rm prime}\}\ll B/\log(2B)
```

for $B\ge1$. Summing over doubling intervals gives $O_\delta(1)$ for the reciprocal sum between $M^\delta$ and M, and $O(\log P)$ for all $2\le d<M$. This proves (3), and the asserted cutoff extension follows. $\square$

[C]: counting-two-prime-primitive-weird-numbers.md
[E]: primitive-weird-numbers-in-every-large-dyadic-layer.md
[T]: all-resonances-of-a-primitive-weird-pair.md
[D]: two-moments-and-every-short-scale.md
