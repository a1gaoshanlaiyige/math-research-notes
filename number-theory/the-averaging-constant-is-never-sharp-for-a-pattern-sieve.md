# The averaging constant is never sharp for a pattern sieve
## One affine choice of the deleted classes and a missing even moment

> **导读**　对任意固定可容许星座、任意固定幂级筛限，构造严格优于均匀平均的删类方案。平面格保证混合矩不变，同一位置却无法同时承载指定偶数个大素数，因而上界出现严格缺口。这使随机筛的最大星座隙常数严格高于朴素预测，不是关于真实素数的断言。本文为研究稿，未经同行评议。

### 1. A strict inequality for all admissible patterns

Let A be a fixed admissible set of k distinct nonnegative integers, $k\ge2$, with $\min A=0$. Thus $\nu(p)=|A\bmod p|<p$ at every prime p. Let

```math
V_A(w)=\prod_{p\le w}(1-\nu(p)/p),\qquad
 \mathfrak S(A)=\prod_p\frac{1-\nu(p)/p}{(1-1/p)^k}.
```

Write $W(A;y,w)$ for the minimum number of integer starts $i\in[0,y]$ for which every site of $i+A$ survives deletion of one residue class at each prime through w. The minimum is over all such deletions. Independent random deletions give the averaging bound

```math
W(A;y,w)\le (y+1)V_A(w)
```

for integer y. We prove a strict constant improvement at every fixed power cutoff.

**Theorem 1.** Suppose $w\to\infty,\ y\to\infty,\ y\le w^{\lambda+o(1)}$, where $\lambda>0$ is fixed. Choose any positive even integer r with $r>\lambda$, and any b with

```math
0<b<\log\frac{r}{\max(r-1,(r+\lambda)/2)}.
```

Then

```math
\begin{split}
 \limsup\frac{W(A;y,w)}{(y+1)V_A(w)}
 &\le C_k(r,b),\\
 C_k(r,b)&=e^{kb}
       \left(\sum_{j=0}^r\frac{(-kb)^j}{j!}-\frac{k b^r}{r!}\right).
 \end{split}                                                       \tag{1}
```

In particular $0<C_k(r,b)<1$ for all sufficiently small b, with the strict upper inequality as soon as $k^r b<r+1$. The latter follows by Taylor's formula with the remainder bounded by $(kb)^{r+1}/(r+1)!$. One may take limits in b on the right of (1).

For the [Banks–Ford–Tao question about special elements][B], take $w=(y/\log y)^{1/(k+1)}$, so $\lambda=k+1$. If $G_A(x)$ is the largest empty interval among starts of A in their random set, [Twin gaps, Theorem 2][T] and (1) give almost surely

```math
\liminf_{x\to\infty}\frac{G_A(x)}{(\log x)^{k+1}}
                    \ge\frac{1}{C_k(r,b)\mathfrak S(A)}
                    >\frac1{\mathfrak S(A)}                         \tag{2}
```

with b chosen sufficiently small. For every two-point admissible A, $r=4,\ b\to\log(8/7)$ gives a factor greater than $1.000020$ over $1/\mathfrak S(A)$. This is not an assertion about actual primes. We do not claim optimal constants or priority.

The construction uses a band of primes near w. A random affine map keeps all the mixed moments needed for an upper inclusion-exclusion bound, but the contribution in which the same site is hit by r distinct primes disappears. The crucial error estimate is two dimensional and does not require a distribution theorem on primes in short intervals.

### 2. The affine band

Put $a=e^{-b}$, and choose a fixed u such that

```math
\max\{r-1,(r+\lambda)/2\}<u<ar .
```

In particular $u>\lambda$. Put

```math
T=w^u,\qquad D=T/(y+1),\qquad
          \mathcal P=\{p:w^a<p\le w\}.
```

Both dimensions T and D grow as positive powers of w, and $TD\ge w^{r+\delta}$ for some $\delta>0$. Choose m and d independently and uniformly from the integers of $(T,2T]$ and $(D,2D]$ respectively. At each $p\in\mathcal P$ with $p\nmid d$, delete the class

```math
-m d^{-1}\pmod p .
```

Take uniform independent classes at the other primes, independently of m and d.

Fix any start $0\le i\le y$, and form the k integers

```math
L_j=m+(i+j)d\qquad(j\in A).
```

They are between T and $O_A(T)$. Their total number of distinct prime factors in $\mathcal P$, counted across all k integers, is bounded by a constant. No one integer can have r such factors since $w^{ar}/T\to\infty$.

At a prime of the band not dividing d, the event that the start is removed is exactly that some $L_j$ is divisible by p. At primes of the band dividing d the difference in probability between these two tests, summed over p, is

```math
\ll_A \sum_{p\in\mathcal P}\left(\frac{\Pr(p\mid d)}p+
                                            \Pr(p\mid d,\ p\mid m)\right)
                  \ll_A\sum_{p\in\mathcal P}p^{-2}=o(1).             \tag{3}
```

For this, divisibility of a uniform integer in $(D,2D]$ has probability $O(1/p)$ even if $p>D$, being impossible for $p>2D$, and similarly for m. Also the event that any p in the band hits two of the $L_j$ has probability $o(1)$, since $p>\max A$ and then $p\mid d,m$.

We will show that for any list of $1\le t\le r$ site labels $j_1,\ldots,j_t\in A$, with no label occurring r times,

```math
\sum_{\substack{p_1,\ldots,p_t\in\mathcal P\\\text{all distinct}}}
            \Pr\big(p_1\mid L_{j_1},\ldots,p_t\mid L_{j_t}\big)
                           = b^t+o(1),                             \tag{4}
```

uniformly in the start i. This includes repeated labels up to multiplicity $r-1$.

### 3. The lattice estimate

For a particular ordered list of distinct primes in (4), the homogeneous conditions give a lattice in the $(m,d)$-plane of index $P=p_1\cdots p_t$: each condition determines m modulo its prime once d is given. Scale the coordinates by $1/T,1/D$ respectively. The scaled lattice has covolume $P/(TD)$. Let $\mu$ be the length of its shortest nonzero vector.

The lattice count in the half-open unit square $(1,2]^2$ is

```math
TD/P+O(1+1/\mu).                          \tag{5}
```

Indeed, lines parallel to a shortest vector through the lattice points are spaced by $h_0=P/(TD\mu)$, since that vector is primitive and extends to a basis. A vector from the origin to the next line can be chosen in the lattice with parallel projection at most $\mu/2$ in absolute value. Minimality gives $h_0\ge\sqrt3\,\mu/2$. Rounding the chord counts now costs $O(1+1/h_0)$, and summing chord lengths divided by $\mu$ in place of the area term costs $O(1/\mu)$ by bounded variation of the chord-length function. An endpoint convention on a boundary line costs at most the same error.

We claim

```math
\sum_{p_1,\ldots,p_t}^{*}(1+1/\mu)
            \ll_{A,r,b,u} w^r+\sqrt{TD\,w^r}+T\log T+D w^{r-1}
                     =o(TD),                                      \tag{6}
```

where the star has the restrictions of (4). The first term pays for the ones and for $\mu>1$. Fix a shortest vector for each remaining lattice and denote its **unscaled** integer coordinates by $(m_0,d_0)$.

First suppose none of $m_0+(i+j_s)d_0$ vanishes. For a dyadic size $\mu\asymp v\le1$, $v\gg1/T$, the vector has $O(TDv^2+Tv)$ possible values. For each, all the nonzero integers tested have absolute value $O_A(T)$, hence only $O_{A,b,u}(1)$ possible band-prime divisors each. Thus the contribution on this scale is

```math
\ll v^{-1}\min(w^r,TDv^2+Tv).
```

Use $\min(w^r,TDv^2)$ plus $Tv$, splitting at $v=\sqrt{w^r/(TD)}$; summation gives the second and third terms of (6).

Otherwise $m_0=-(i+j)d_0$ for one of the tested labels j and $d_0\ne0$. All primes attached to the other labels divide $d_0$, as their differences of labels are nonzero and bounded. Thus

```math
1/\mu\le D\prod_{s:j_s\ne j}1/p_s.
```

There are at most $r-1$ primes at j, with at most $w^{r-1}$ choices, and the reciprocal sum on the band is $O_b(1)$. This proves the last term of (6), also when all labels coincide but $t<r$. To see the final little-oh, use $TD\ge w^{r+\delta}$, $D\gg w^\delta$ after decreasing $\delta$, and $u>r-1$.

By [Mertens' reciprocal-prime estimate][M] we have $\sum_{p\in\mathcal P}1/p=b+o(1)$, and the diagonal contributions with repeated primes are negligible. Sum (5), apply (6), and divide by the number $(1+o(1))TD$ of choices. This proves (4).

### 4. The missing contribution

Let X count the distinct primes in the band dividing at least one $L_j$. It is uniformly bounded. In computing $\mathbb E\binom Xt$, replace each prime hit by the sum of the k site-hit indicators. The error is $o(1)$ by (3) and the uniform bound on the total number of hits with multiplicity. Ordered prime lists contribute $t!$ times the unordered sum. Thus (4) gives

```math
\mathbb E\binom Xt=
 \begin{cases}
 (kb)^t/t!+o(1),&0\le t<r,\\
 ((kb)^r-kb^r)/r!+o(1),&t=r .
 \end{cases}
```

The subtraction removes precisely the k monochromatic label lists: their true contribution is zero. Since r is even, the upper Bonferroni bound now gives

```math
\Pr(X=0)\le
                  \sum_{t=0}^r\frac{(-kb)^t}{t!}
                              -\frac{k b^r}{r!}+o(1).
```

All errors are uniform in i. By (3) the actual band survival has this same upper bound. The lower primes were chosen independently, so each start survives with probability at most the displayed upper bound times $V_A(w^a)$. Sum over i and use

```math
V_A(w)/V_A(w^a)=\prod_{p\in\mathcal P}(1-k/p)
                          =e^{-kb}+o(1).
```

A minimum is no larger than the expectation. This proves (1); (2) follows since
$V_A(w)\sim\mathfrak S(A)e^{-k\gamma}/(\log w)^k$ and $\log w\sim\log y/(k+1)$ there. $\square$

For the numerical check, set $k=2,r=4$ and $b=\log(8/7)$ by passage to the limit. The reciprocal of (1)'s constant is

```math
\frac{49/64}{1-2b+2b^2-4b^3/3+7b^4/12}
                         >1.000020.
```

For instance $0.1335313926<b<0.1335313927$ by the series $2\sum_{j\ge0}(1/15)^{2j+1}/(2j+1)$, with the tail after $j=4$ bounded by the geometric tail, and these endpoints suffice.

The savings in disjoint bands can be multiplied. For example, below that first band take the top of a second one at $w^{7/8}$, with $\lambda=24/7,\ r=4$ relative to this new top and b tending to $\log(14/13)$ from below. For the first band use b strictly below $\log(8/7)$ before taking limits. Make the two affine choices independently and use uniform classes elsewhere. The proof gives a uniform bound at **each start**, so the normalized constants multiply before taking the minimum. The resulting factor over $1/\mathfrak S(A)$ is greater than $1.000022$; the second reciprocal uses $169/196$ in place of $49/64$ in the last display and $1/27$ in place of $1/15$ in the logarithm series.

[B]: https://arxiv.org/pdf/1908.08613v3#page=8
[T]: twin-gaps-in-the-banks-ford-tao-model.md
[M]: https://arxiv.org/pdf/math/0504289#page=4
