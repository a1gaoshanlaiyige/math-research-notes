# Decoding prime residues from rough increments
## Positive jumps, interval sieves and a finite noisy record

> **导读**　只看自筛倒数和相邻两项之差，就能逐个恢复起点在全部小素数下的剩余类。判据取正跳，容许每项受任意小扰动；所需记录长度由区间筛的极值函数控制。另证无穷记录的线性张成，但该线性结论本身不给抗噪保证。本文为研究稿，未经同行评议。

### 1. The inverse question

Set $P^-(1)=\infty$ and otherwise let $P^-$ denote least prime factor. For integers $n>1$ define

```math
L(n)=\sum_{1\le d<n}\frac{1_{P^-(n-d)>d}}d .
```

This self-rough sum is a feasible value in [Li's shifted packing problem][Li]. We look at the information in **differences** of nearby values. In particular, an unknown additive offset of the whole record is harmless.

There is an associated stationary process. Let $\xi=(\xi_p)_p$ consist of independent uniform residues modulo the primes. Translation by an integer h adds h to every coordinate. Put

```math
\begin{split}
 I_d(t)&=1_{\{t\not\equiv d\bmod q\text{ for every prime }q\le d\}},\\
 V(d)&=\prod_{q\le d}(1-1/q),\qquad
 R_D(t)=\sum_{d\le D}\frac{I_d(t)-V(d)}d,\qquad
 R(\xi)=\lim_{D\to\infty}R_D(\xi).
 \end{split}
```

The limit here can be taken in every finite moment norm, by [Two questions, §§5–7][T]. We use only this product of prime residue spaces, not extra digits modulo prime powers. In the integer setting take $I_d(t)$ to be zero for $d\ge t$; the remaining tests are exactly the same as in the display.

We use the interval sieve of [Banks, Ford and Tao, (1.11)–(1.14)][B]. For integer $y\ge3$ put $w(y)=\sqrt{y/\log y}$ and let

```math
W_y=\min_{(a_q)}\#\{0\le i\le y:i\not\equiv a_q\bmod q
                        \text{ for every prime }q\le w(y)\},
 \qquad g(u)=\max\{y:W_y\log y\le u\}.
```

We take the maximum over integers and use it for large u only. In particular, with $\log_j$ denoting j iterates of the natural logarithm,

```math
W_y\gg \frac{y\log_2 y}{(\log y)^2},\qquad W_y\ll\frac y{\log y},
 \qquad u\ll g(u)\ll\frac{u\log u}{\log_2 u}.                       \tag{1}
```

No conjectural asymptotic for this extremal problem is needed.

**Theorem 1.** For any fixed $A>0$ there are constants $C_A,c_A>0$ with the following property. For large Y take

```math
H=\left\lceil C_A Y g((\log Y)^2)\right\rceil .
```

There is one deterministic procedure, depending on Y and H, for both experiments:

* From the increments of $R(\xi+j)$, $0\le j\le H$, recover $\xi_p$ for every $p\le Y$.
* From the increments of $L(n+j)$, $0\le j\le H$, recover $n\bmod p$ for every $p\le Y$, when n is uniform among the integers in $(N,2N]$ and $\log Y\le c_A\sqrt{\log N}$.

In each case with probability $1-O_A(Y^{-A})$ the procedure works **simultaneously for all perturbations** of the H increments of size at most $1/(50Y)$ in each coordinate. In particular the displayed results hold given just the levels with arbitrary common offset and further errors of size at most $1/(100Y)$. The algorithm uses neither the unobserved part of the sequence nor the value of N.

Thus $O_A(Y(\log Y)^2\log_2Y/\log_3Y)$ increments suffice. The theorem concerns L itself, not the maximum over all feasible packings. The high probability in the integer assertion is with respect to the initial n; it is not a bound in every interval. We make no priority claim.

### 2. Scaling the extremal function

We will use

```math
W_{g(u)}\log g(u)=u+O(\log u),\qquad
                g(cu)\asymp_c g(u) \quad(c>0\text{ fixed}).          \tag{2}
```

For the first, $W_{y+1}\le W_y+1$ since $w(y)$ increases. Apply this at $y=g(u)$, where $W_{y+1}\log(y+1)>u$, and use (1). One must not assume monotonicity of $W_y$.

For the second, it suffices to treat $c>1$. Put $y=g(u)+1,\ z=g(cu)$; let $z\ge y$, so $z/y\ll_c\log y/\log_2 y$. Divide $[0,z]\cap\mathbb Z$ into complete blocks of length $y+1$ with a possible remainder. After any choice of excluded classes to $w(y)$, at least $W_y$ integers in each complete block remain. Each further class for $w(y)<q\le w(z)$ removes $O(y/(q\log y))$ of these. Indeed $q\le y^{.6}$ for large y, and on the progression of length $\asymp y/q$ one can sieve just through $y^{c_0}$, with a small absolute $c_0>0$. The uniform one-class upper bound follows from [A moving center, (5)][M] and Mertens' product estimate. We will also use the same argument with a subset of the primes: the product for those primes is then retained.

By [Mertens' estimate for reciprocal primes with $O(1/\log t)$ remainder][Mer], the total loss per block is at most $C y\log_2 y/(\log y)^2$, where C may depend on c. If $W_y$ is at most twice this bound, use $u<W_y\log y$ in the upper bound (1) for z. It gives $z\ll_c y$. Otherwise every complete block retains at least $W_y/2$, so the number of complete blocks is at most $2cu/(W_y\log z)\le 2c$. This proves (2).

### 3. The sign test

Use $\Delta F(t)=F(t)-F(t-1)$. Given the residues at primes less than p, the decoder can subtract
$\Delta\sum_{d<p}I_d(t)/d$ from the observed increment at $t=n+j$ or $t=\xi+j$, $1\le j\le H$. The noiseless residual is

```math
D_p(t)=\frac{I_p(t)}p-
       \sum_{d\ge p}\frac{I_d(t-1)}{d(d+1)}
       -\sum_{\substack{q>p\ {\rm prime}\\t\equiv0\bmod q}}
                                       \frac{I_{q-1}(t-1)}q .       \tag{3}
```

Indeed, at distance $d+1$ from t we test the same integer as at distance d from $t-1$. Only the new prime $q=d+1$ can spoil the test, precisely when $q\mid t$. The integer endpoint convention makes this exact also for the last distance. In the stationary case first truncate; the missing upper boundary term is at most the reciprocal cutoff. The last sum has finite expectation by comparison with $\sum_q q^{-2}$. Thus (3) follows in $L^1$ and holds almost surely at all the countably many p and shifts used here.

If $I_d(t-1)=1$ and $d\ge p\ge2$, then $d\equiv t\bmod2$. By monotonicity, the first sum subtracted in (3) is bounded by

```math
\frac1{p(p+1)}+\frac12\int_p^\infty\frac{du}{u(u+1)}
        \le\frac{5}{6p}.
```

Consequently the following two tests suffice.

1. At $t\equiv0\bmod p$ the residual is nonpositive.
2. Suppose $t\not\equiv0\bmod p$ and

```math
\begin{cases}
 t\not\equiv p\bmod q & (q<p),\\
 t\not\equiv 0\bmod q & (p<q\le Z)
 \end{cases}                                                       \tag{4}
```

for primes q, where $Z=Y^K$ with $K>A+10$ fixed. Then $D_p(t)\ge 1/(6p)$ minus the tail of the last sum for $q>Z$.

Simultaneously at every j, that tail is at most $1/(100Y)$ except with probability $O_A(Y^{-A-3})$. For the stationary case this follows from Markov's inequality with expectation $O(1/Z)$ and $H\le Y^2$ for large Y. For integers the expectation is $O(1/Z+(\log N)/N)$, since $q\le 3N$ and the probability of the divisibility condition is at most $1/q+O(1/N)$.

Process the primes p in increasing order. For every observed residual strictly greater than $1/(12p)$, remove $-j\bmod p$ from the possible starting residues. Keep the unique unremoved residue, declaring failure if there is not exactly one. By (3) the true residue survives all errors allowed in Theorem 1. On the good tail event a time satisfying (4) with $t\equiv r\ne0\bmod p$ removes the candidate offset by $-r$ from the truth, since
$1/6-1/100-1/50>1/12$.
This proves the algorithm by induction once such a time is found for every $p\le Y$ and every nonzero r.

### 4. Finding the times in the independent model

Take a large fixed parameter $B>1$, to be chosen after A and K, and let

```math
y=g(B^2(\log Y)^2),\qquad w=w(y),\qquad w'=y^8,\qquad
                     x=\exp\sqrt{W_y\log y}.
```

Then (1) and (2) give

```math
\log y\sim2\log_2 Y,\qquad W_y\log y\sim B^2(\log Y)^2,\qquad
 w\ll_B\frac{\log Y}{\sqrt{\log_3 Y}},\qquad w'<Z.                  \tag{5}
```

Increase $C_A$ using (2) so that $H\ge Y(y+1)$.

Condition on the starting residue modulo p. For a fixed $r\ne0\bmod p$, use the first $y+1$ times with $t\equiv r\bmod p$, say $j=j_0+ip,\ 0\le i\le y$, with $1\le j_0\le p$. For every $q\ne p,\ q\le Z$, (4) excludes just one uniform residue of i modulo q, independently across q. For the proof **add** an artificial independent uniform exclusion at p. It is enough that some i survives this stronger sieve.

Expose the classes through w, including the artificial class if present there. Whatever these choices, m positions remain, with $m\ge W_y$. Additionally mark each of them independently with probability $\tau=W_y/m$, again only in the proof. By [Banks, Ford and Tao, Corollary 6.2][Cor], conditional on the exposed classes, at least $m/32$ positions remain before marking after the sieve through $w'$, except with probability $O(x^{-100})$. In fact the conclusion there is $m(1/16+o(1))$; its [hypothesis (5.2)][Hyp] holds with fixed comparison constants by our choice of x. No assertion about the large-prime part of the gap model is needed.

For the remaining primes each class strikes at most one position. Given k positions before these primes, the probability of having no marked survivor is at most

```math
(1-\tau V(Z)/V(w'))^k .
```

To see this, defer the independent marks and argue by backwards induction, starting with $(1-\tau)^k$. Passing one prime q earlier takes a bound $(1-a)^k$ to at most

```math
(1-k/q)(1-a)^k+(k/q)(1-a)^{k-1}\le (1-a+a/q)^k
```

by the binomial theorem, with the empty case understood separately. Thus for the number T of marked survivors at the end,

```math
\Pr(T=0)\ll x^{-100}+\exp\{-c W_y\log y/\log Z\}
                                      \ll_{A,K}Y^{-A-7},           \tag{6}
```

uniformly in the early exposures, choosing B large. We used Mertens' product estimate. The marks are not needed here, but they make the next estimate uniform.

Still conditional on the early choices, for every $k\ge1$,

```math
\mathbb E\binom{T}{k}
       \le\frac{(\tau m V(Z)/V(w'))^k}{k!}
       \le\frac{(C_{A,K}\log Y)^k}{k!}.                            \tag{7}
```

Indeed ignore the exclusions between w and $w'$. The k fixed positions avoid an exclusion at $q>w'$ with probability $1-k/q\le(1-1/q)^k$; without k available positions the left side is already zero.

### 5. Transfer without a long primorial

Now take n uniform as in Theorem 1. Condition on its residue modulo p and at all primes through w, and on the artificial class at p if $p\le w$. The initial m positions and $\tau$ are fixed. The possible n form a progression of length

```math
Y_0\asymp N/\operatorname{lcm}\left(p,\prod_{q\le w}q\right)
                        \ge N^{.9}
```

for large N, by (5) and the elementary Chebyshev bound. The indices i of the candidate times are the same throughout this progression.

For each k-subset of the m positions apply [the uniform sieve (5)][M] in the **progression index of n**. At every prime $w<q\le Z,\ q\ne p$, the simultaneous tests (4) omit at most k classes. Their number is exactly the number of distinct forbidden residues in the independent model: multiplication by the fixed nonzero step modulo q is invertible. The prime p, if still to be used, has an independent artificial test. Include it and the marks by multiplication of probabilities. Consequently the conditional factorial moments $M_k^{\rm int}=\mathbb E\binom{T}{k}$ and their independent versions $M_k^{\rm ind}$ with the same exposed classes satisfy

```math
\left|M_k^{\rm int}-M_k^{\rm ind}\right|
 \ll e^{-c u} M_k^{\rm ind}+Y_0^{-1/2}\binom{y+1}{k},
 \qquad u=\log Y_0/\log Z,\quad 1\le k\le c_0u.                    \tag{8}
```

In particular no assertion about the joint law of all classes through Z follows or is required.

Take an even $k_0$ within two of $C'\log Y$ for a sufficiently large fixed $C'$. By (7), $M_{k_0}^{\rm ind}\le Y^{-A-7}$. Choose $c_A$ in Theorem 1 small enough that $k_0\le c_0u$ and
$e^{-cu+C_{A,K}\log Y}\le Y^{-A-7}$.
This is possible since $u\ge .9\log Y/(K c_A^2)$. The additive errors summed through $k_0$ cost at most

```math
N^{-.45}\exp\big(O_{A,K}(\log Y\log_2Y)\big)\ll Y^{-A-7}.
```

Use the upper Bonferroni truncation at $k_0$ for the probability that $T=0$. By (8) it differs from the independent truncation by $O_A(Y^{-A-7})$, and the latter differs from (6) by at most $M_{k_0}^{\rm ind}$, using the lower truncation at $k_0-1$. This proves the desired conditional upper bound in the integer case as well.

If the original tests (4) have no witness then certainly $T=0$, regardless of the extra randomization. Remove the conditioning and take a union bound over fewer than $Y^2$ choices of $(p,r)$. Section 3 now proves Theorem 1. $\square$

### 6. What is observable in infinite time?

Theorem 1 on dyadic Y shows that almost surely the one-sided increment record determines **all** prime residues. No higher digit is detected, since the original functions already factor through this product. There is also a linear, nonquantitative counterpart.

**Theorem 2.** The closed complex linear span in $L^2$ of the forward translates of $\Delta R$ is the entire mean-zero subspace on $\prod_p\mathbb Z/p$ with its product law.

Indeed the nonconstant characters have the form $e(a\xi/q)$ where $e(t)=\exp(2\pi i t)$, q is squarefree with $q>1$, $(a,q)=1$, and $\xi\bmod q$ is obtained by the Chinese remainder theorem. They and the constant character are complete by approximation by finite-coordinate functions. At this character the Fourier coefficient of R equals

```math
\frac{\mu(q)}{\varphi(q)}
                 \sum_{d\ge P^+(q)}\frac{V(d)}d e(-ad/q),          \tag{9}
```

where $P^+$ denotes largest prime factor. This follows by independence: at each prime dividing q, the nontrivial local character averages to zero before that prime enters the test, and then its sum over the allowed classes is the negative of its value at d. Pass to the limit in $L^2$.

The series is nonzero. With $b_d=V(d)/d,\ m=P^+(q)$ and $z=e(-a/q)\ne1$, multiply by $1-z$ and divide by $z^m$. The resulting value is

```math
b_m-\sum_{d>m}(b_{d-1}-b_d)z^{d-m}.
```

The positive coefficients in the sum total $b_m$, and already the first phase has real part less than one. The extra multiplier $1-e(-a/q)$ for $\Delta R$ does not vanish either. Finally take the Cesàro average of its translates by j weighted by $e(-aj/q)$. Orthogonality of the distinct translation eigenvalues gives convergence in $L^2$ to the nonzero coefficient times the prescribed character, first on finite sums and then by contraction. This proves the assertion. $\square$

In particular even nonlinear square-integrable functions of the residues such as the centered limiting gain from optimizing the packing in [Two questions][T] can be approximated in mean square by linear filters of increments. This last statement gives no bound on filter length or sensitivity. Theorem 1 uses a different, nonlinear mechanism to give those controls for the prime residues.

[Li]: https://arxiv.org/pdf/2606.17955v2
[T]: two-questions-on-shifted-rough-numbers.md
[M]: a-moving-center-for-the-self-rough-sum.md
[B]: https://arxiv.org/pdf/1908.08613v3#page=5
[Cor]: https://arxiv.org/pdf/1908.08613v3#page=30
[Hyp]: https://arxiv.org/pdf/1908.08613v3#page=24
[Mer]: https://arxiv.org/pdf/math/0504289#page=4
