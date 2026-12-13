# A parking upper bound for primitive divisor collisions
## The factor of order three halves, a pointwise counting bound and the first witness

> **导读**　在每个更小的素数前缀上，约数系数和都必须仍然互异。用有指数权的停车计数追踪偶尔越界的情形，得到精确的二重对数损失，并保留逐点计数上界。与配套下界合用，奇无平方因子数中的半长区间计数在正下对数密度的尺度上达到此阶；最后这一推论本身不保证每个尺度。本文为研究稿，未经同行评议。

In [the divergence note](primitive-divisor-sum-collisions.md) a factor of order smaller than any fixed power of the logarithm was left undetermined. Here we give sharper upper bounds. A key constraint is that **all smaller prime prefixes must still have distinct sums**. They impose a barrier on the count of prime factors, but not quite a hard barrier: several large primes close to a prefix endpoint can pay for an overshoot. We keep their effect in a weighted probability estimate.

### 1. Setup and bounds

Fix an integer $h\ge1$ and a positive integer valued multiplicative function f, with $f(1)=1$. Suppose

```math
f(n)\ll n^A\quad(A>0),\qquad
 \max_{a\ge1}\#\{p\le X:p\ {\rm prime},\ f(p)=a\}\le X^{o(1)}.
 \tag{1}
```

Examples include $f(n)=n,\varphi(n),\sigma(n)$, and positive integer powers of any of these. A collision on n is an equality between two distinct sums

```math
\sum_{d\mid n}a_d f(d),\qquad a_d\in\{0,\ldots,h\},
```

that is, the coefficient vectors are different but the values coincide. Say n is clean if it has no collision. Let $\mathcal M$ be the integers that are not clean but all of whose proper divisors are clean. Define

```math
R(n)=\min_{\substack{m\mid n\\m\in\mathcal M}}P^+(m)
 \quad(\min\varnothing=\infty),\qquad
 \delta=\log2,\quad \alpha=\frac{1+\log\delta}{\delta},\quad
 \kappa=1-\alpha .
```

Here $P^+$ is the largest prime factor and all logarithms are natural. We have $0<\kappa=0.086071\ldots<1$. For large x set

```math
H(x)=\frac{(\log x)^\alpha}{(\log\log x)^{3/2}},
 \qquad         D(x)=\frac{H(x)}{\log x}.
```

**Theorem.** With constants allowed to depend on the fixed data,

```math
\begin{aligned}
   \sum_{\substack{m\le x\\m\in\mathcal M}}\frac1m &\ll H(x),&
   \#\{m\le x:m\in\mathcal M\}&\ll xD(x),\\
   \sum_{\substack{m\in\mathcal M\\y<P^+(m)\le y^2}}\frac1m&\ll H(y),&
   \mathbb P(y<R<\infty)&\ll D(y).
 \end{aligned}                                                     \tag{2}
```

The last estimate uses natural density, either on all integers or relative to the odd squarefree integers. Existence is included; y is fixed in taking the density. The count in (2) is pointwise, not recovered by merely multiplying the reciprocal bound by x.

For $h=1,\ f(n)=n$ or $\varphi(n)$, the [companion lower construction](forced-prime-core.md) gives the matching orders of the first and last expressions in (2), already with the odd squarefree restriction. Section 6 explains the consequent sharpness of the counting upper bound along a sequence. We do **not** infer a matching counting bound from below for every x.

Compare the exponents in [Ford's multiplication-table estimate](https://arxiv.org/pdf/math/0401223#page=2). Neither a multiplication-table theorem nor an assertion that the two counting sets coincide is used here.

### 2. A weighted parking estimate

Let $Z_i$ be independent Poisson variables of mean one. For $0\le j\le l$ put

```math
S_j=\sum_{i=1}^j Z_i-j,\qquad
 L_j=\sum_{i=1}^j 2^{i-j}Z_i .
```

Both start at zero. We use the following elementary bound: for any integers $b\ge0,\ d\le b$ and deterministic $w_i\ge0$ with $\sum_{i\le l}w_i\le K$,

```math
\mathbb E\left[e^{\sum w_iZ_i};
                 \max_{0\le j\le l}S_j\le b,\ S_l=d\right]
               \ll_K C^{2b-d}(1+l)^{-3/2}.                          \tag{3}
```

The semicolon denotes multiplication by the event indicator. The constant C may be taken absolute.

First take $b=d=0$ without weights. Reverse the increments of the nonpositive bridge to obtain a nonnegative bridge, then append a step $-1$, whose probability is $e^{-1}$. The resulting path first hits $-1$ at its last step. Of the cyclic rotations, counted with positions, of any integer increment string with steps at least $-1$ and sum $-1$, exactly one has this property. It starts just after the first occurrence of the minimum of the partial sums including the end, with cyclic indexing: partial sums before that minimum are strictly larger, and the rest are no smaller. Conversely both conditions are necessary. Thus the desired bridge probability equals

```math
\frac e{l+1}\mathbb P({\rm Poisson}(l+1)=l)
                     \ll (1+l)^{-3/2}
```

by Stirling. For general b and d prepend b steps $-1$ and append $b-d$ steps $+1$; the result is a nonpositive bridge. The prescribed steps cost at most a factor $(2e)^{2b-d}$ in the bound.

To insert the weights, write $e^{w_i}=1+u_i$ and expand each $(1+u_i)^{Z_i}$. After marking $r_i$ of the $Z_i$ objects, removal of the marked objects leaves a Poisson sum multiplied by $\prod u_i^{r_i}/r_i!$; explicitly this follows from
$\binom{n}{r}/n!=1/(r!(n-r)!)$.
The residual path still respects the upper barrier and now ends at $d-\sum r_i$. The extra factor in (3) is at most
$\exp(C\sum u_i)\ll_K1$, proving (3).

Here is the form that allows a soft barrier. For fixed $c>0$, nonnegative integer a and the same weights as in (3),

```math
\mathbb E\left[e^{\sum w_i Z_i};
       \ S_l\ge-a,\quad 1+L_j\ge c\,2^{S_j}\ (1\le j\le l)\right]
                         \ll_{c,K} C_1^a(1+l)^{-3/2}.               \tag{4}
```

Indeed take a maximum $b\ge0$ of the path including time zero, let j be a time attaining it and fix endpoint $d\in[-a,b]$. An upper bound may sum over all such triples. Up to j the barrier is b and the endpoint is b. On this part multiply the weight by $e^{L_j}$ and pay $e^{1-c2^b}$ by the condition at j. If $j=0$, then $b=0$, so we can simply allow a further constant. The new coefficients have additional sum at most 2. On the remaining part the path relative to its starting value has barrier 0 and endpoint $d-b$. Independence and (3) give the bound

```math
\ll_{c,K}
       \frac{e^{-c2^b} C^{2b-d}}{(1+j)^{3/2}(1+l-j)^{3/2}} .
```

Summing over j costs $O((1+l)^{-3/2})$ for the denominator, by splitting at $l/2$. The sum over d costs at most a constant times $C^a$ for the factor $C^{-d}$; the sum over b converges. This proves (4).

### 3. The weighted prefix estimate

Write $v_{\le y}$ for the part of an integer v supported on the primes at most y, retaining the full exponents. For $s=\log y$, set $\theta=1/(16s)$. For every fixed $c_0>0$ we claim

```math
\sum_{\substack{v=v_{\le y^2},\ \tau(v)\ge c_0s\\
                     v_{\le y}\ {\rm clean}}}
            v^{-1+\theta}\ll_{c_0} H(y),                             \tag{5}
```

where $\tau$ counts the positive divisors. The small positive shift in the exponent is useful when passing to pointwise counts.

Split $v=D_0tu$, where $D_0$ consists of all prime powers in v of exact exponent at least two, t of the remaining primes above y, and u of the remaining primes at most y. Thus $D_0$ is powerful (possibly 1), t and u are squarefree, and all three factors are coprime. First fix $D_0,t$. Take $l=\lceil\log_2 s\rceil$, where $\log_2 s=(\log s)/\log2$. Put the primes up to y in bins $1,\ldots,l$ by

```math
\log p\le 2\quad(i=1),\qquad
        2^{i-1}<\log p\le 2^i\quad(i\ge2).
```

For large y the last bin may be shortened on the right. If $n_i$ primes of u occur in bin i, set

```math
k=\sum_i n_i,\qquad
      S_j=\sum_{i\le j}n_i-j,\qquad L_j=\sum_{i\le j}2^{i-j}n_i .
```

We reuse the path notation for deterministic counts. Since
$\tau(v)=2^k\tau(D_0)\tau(t)\ge c_0s$, we have $S_l\ge-a$, where one can take

```math
a=\left\lceil 2+|\log_2 c_0|+
                             \log_2(\tau(D_0)\tau(t))\right\rceil .
```

The product $u_j$ of the primes of u through bin j is clean by divisibility. Its coefficient vectors give distinct integers in $[0,h\sum_{d\mid u_j}f(d)]$. By (1),

```math
(h+1)^{\,2^{j+S_j}}
       \le 1+h\sum_{d\mid u_j} f(d)
       \ll u_j^{A+1},\qquad
       \log u_j\le 2^j L_j .
```

Taking logarithms and dividing by $2^j$ gives exactly the barrier $1+L_j\ge c\,2^{S_j}$ for some fixed $c>0$.

By [Mertens's theorem with error, Theorems 2 and 4, pp. 3–4](https://arxiv.org/pdf/math/0504289#page=3), each bin has prime reciprocal mass at most $\delta+O(2^{-i})$, including the first bin by increasing the constant. Its mass with exponent $-1+\theta$ is therefore at most

```math
\delta e^{w_i},\qquad
          w_i=C_2 2^{-i}+\theta\,2^i,\qquad
          \sum_{i\le l}w_i=O(1).
```

The sum of $u^{-1+\theta}$ with given counts is at most

```math
\delta^k e^{\sum w_i n_i}\prod_i\frac1{n_i!}.
```

This is an upper bound even without enforcing coprimality with $D_0$, by first allowing ordered choices with repetitions. Since $\delta<1$ and $k\ge l-a$, bound $\delta^k$ by $\delta^{l-a}$. Now $e^{-l}\prod_i 1/n_i!$ is the independent Poisson probability of these counts. By (4), the total for u is

```math
\ll (e\delta)^l (1+l)^{-3/2} (C_1/\delta)^a
       \ll H(y)\big(\tau(D_0)\tau(t)\big)^{C_3}.                     \tag{6}
```

The logarithmic exponent here is $\log(e\delta)/\log 2=\alpha$.

Finally for large y,

```math
\begin{aligned}
 \sum_{D_0\ {\rm powerful}}\frac{\tau(D_0)^{C_3}}{D_0^{1-\theta}}
 &\le\prod_p\left(1+\sum_{j\ge2}\frac{(j+1)^{C_3}}{p^{3j/4}}\right)
 \ll1,\\
 \sum_t\frac{\tau(t)^{C_3}}{t^{1-\theta}}
 &\le\prod_{y<p\le y^2}(1+2^{C_3} e^{1/8}/p)\ll1 .
 \end{aligned}
```

The first product converges since the local excess is $O(p^{-3/2})$; the second uses the bounded harmonic mass of the top interval. This proves (5).

### 4. From a prefix to a primitive number

Fix a small $\eta>0$ with $2\eta\log(2h+1)<1/4$. For $y<p=P^+(m)\le y^2$, $m\in\mathcal M$, call m exceptional here if $p^2\mid m$ or $\tau(m)\le\eta\log p$. As in [the divergence note, §2](primitive-divisor-sum-collisions.md),

```math
\sum_{m\ {\rm exceptional}}\frac1m\ll y^{-1/2}.       \tag{7}
```

Indeed a repeated largest prime costs $O((\log y)/y)$ after summing the other factors by the Euler product. Otherwise write $m=pv$. Since v is clean, the equation $B_0+f(p)B_1=0$ for a nontrivial collision has $B_1\ne0$. If any thin exception arises for a given v there are at most $(2h+1)^{2\tau(v)}\le y^{1/4}$ coefficient patterns. Each prescribes $f(p)$, hence at most $y^{o(1)}$ choices for p. Summing $1/v$ over integers supported on the primes up to $y^2$ by the Euler product gives $O(\log y)$, proving (7).

In the nonexceptional case v is clean and $\tau(v)>\eta s/2$. The reciprocal sum over v is at most a constant times $H(y)$ by (5), and the sum of $1/p$ on the interval is bounded. This gives the shell bound in (2). Summing shells downwards from x gives the first assertion. In detail, writing $s_j=2^{-j}\log x$, those $s_j\ge\sqrt{\log x}$ give a convergent geometric factor after extracting $H(x)$. Those below this range down to a fixed large constant contribute $O((\log x)^{\alpha/2})$. The remaining finitely many primes have finite total Euler product.

**Pointwise count.** It suffices to consider $\sqrt x<m\le x$. Use shells $y<p\le y^2$ with $\log y=2^{-j}\log x$, $1\le j\le J$, stopping at the last value at least $\tfrac12\sqrt{\log x}$. The remaining m have all prime factors at most $z=\exp(\sqrt{\log x})$. Their total number is negligible: with $\nu=1/(4\log z)$,

```math
\#\{\sqrt x<m\le x:m=m_{\le z}\}
          \le x\,x^{-\nu/2}\prod_{p\le z}(1-p^{-1+\nu})^{-1}
          \ll x\, e^{-\sqrt{\log x}/8}(\log z)^{O(1)} .
```

Here $p^\nu\le e^{1/4}$ on this range. All exceptional m in the selected shells likewise contribute a negligible amount, by (7) multiplied by x and summed over $O(\log\log x)$ shells.

For the rest use $m=pv$ as before. For fixed v in this shell the number of possible primes p is at most $O(x/(vs))$ by the elementary Chebyshev upper bound, since either $x/v\le y$ and there are none, or $\log(x/v)\ge s$. For completeness, $\prod_{n<p\le2n}p\le\binom{2n}n\le4^n$ implies $\sum_{p\le t}\log p\ll t$ by dyadic summation, and separating the primes up to $\sqrt t$ gives $\pi(t)\ll t/\log t$. In addition $v>\sqrt x/y^2$, so (5) yields the shell bound

```math
\ll \frac{x}{s}\left(\frac{\sqrt x}{y^2}\right)^{-\theta}H(y)
          \ll x D(y)\exp\left(-\frac{\log x}{32s}\right).
 \tag{8}
```

In this range $\log s\asymp\log\log x$. Summing (8) costs only the convergent factor $\sum_{j\ge1}2^{\kappa j} e^{-2^j/32}$ times $xD(x)$. The shift in (5) thus prevents small largest primes from costing an extra power of the logarithm.

### 5. Densities: the order of limits

For a finite list of primes, exact valuations have independent geometric laws with masses $(1-1/p)p^{-j}$ at exponent j in natural density. Relative to the odd squarefree integers the odd primes are included independently with probabilities $1/(p+1)$, and 2 is excluded. This follows from the Chinese remainder theorem with truncation of large exponents, respectively truncation of the square divisibility conditions with error at most $\sum_{p>Z}p^{-2}$. Thus $R\le y$ has a density for every fixed y: it depends only on $n_{\le y}$.

On $y<R(n)\le y^2$ there is a primitive divisor with largest prime in that interval. The upper natural density coming from any exceptional one is $O(y^{-1/2})$ by (7), counting multiples; the positive density of the odd squarefree integers allows the same upper bound in the relative case. Otherwise $v=n_{\le y^2}$ satisfies $\tau(v)>\eta s$, while $v_{\le y}$ is clean. The finite-prime laws give each admissible v probability at most $O(1/(v\log y))$ in either convention by Mertens's theorem. Therefore (5) gives

```math
\mathbb P(y<R\le y^2)\ll D(y).
```

We must still justify that no positive density escapes the finite cutoffs. Here a coarser uniform estimate suffices. Put $\beta=1/\delta$, $b=(\log\beta)/\log2>0$; then $2^b=\beta$ and $\beta-b=\alpha$. For every x the fraction of $n\le x$ with $\tau(n_{\le y^2})>\eta s$ is at most

```math
(\eta s)^{-b}
       \prod_{p\le y^2}\left(1+\sum_{j\ge1}
                     \frac{(j+1)^b-j^b}{p^j}\right)
                          \ll s^{-b+\beta-1}=s^{-\kappa}.
```

The product follows by expanding the nonnegative differences at the prime powers dividing n, using $\lfloor x/d\rfloor\le x/d$ in the average divided by x. Its local factor is $1+(\beta-1)/p+O(1/p^2)$. Adding (7) and summing this uniform estimate over the shells starting at $y,y^2,y^4,\ldots$ shows that the upper density past y tends to zero, also on restricting to the positive-density squarefree set in question. Hence $\mathbb P(R<\infty)$ exists and equals the limit of the finite cutoffs. Now sum the **sharper** fixed-shell densities. Since $D(y^{2^i})\le 2^{-i\kappa}D(y)$, this proves the last assertion of (2).

### 6. How often is the counting upper bound attained?

Assume additionally $A<2\log(h+1)/\log(2h+1)$. Write $M_o(t)$ for the count of odd squarefree members of $\mathcal M$ up to t. By the [forced-prefix lower bound, (4)](forced-prime-core.md), for some fixed $0<\gamma<1$ and all large X,

```math
H(X)\ll\sum_{\substack{X^\gamma<m\le X\\
                     m\in\mathcal M,\ m\ {\rm odd\ squarefree}}}\frac1m
              \le \frac{M_o(X)}X+
                     \int_{X^\gamma}^X\frac{M_o(t)}{t}\frac{dt}t .
```

The first term is $O(D(X))=o(H(X))$ by (2). On this interval $D(t)\asymp_\gamma D(X)$. Hence, for a sufficiently small fixed $c>0$, the subset of $t\in[X^\gamma,X]$ with

```math
M_o(t)\ge c\,tD(t)
```

has logarithmic measure $\gg\log X$: otherwise the displayed integral cannot reach the lower bound, since $M_o(t)/t\ll_\gamma D(X)$ everywhere on the interval. This is a positive lower logarithmic density of scales, rather than just a limsup. It need not by itself supply a lower estimate at an individually prescribed x.

One can even replace $M_o(t)$ here by $M_o(t)-M_o(t/2)$. Indeed integrate that difference against $dt/t^2$ on $[X^\gamma,2X]$. Each m in the preceding sum contributes $\int_m^{2m}dt/t^2=1/(2m)$. The upper bound in (2) still applies to the difference, and the extra interval $[X,2X]$ contributes $O(D(X))$. The same positive-proportion conclusion follows.
