# A moving center for the self-rough sum
## All orders, growing shifts and residue tests almost as long as the sample

> **导读**　把每个间距 d 上筛掉小素数后的倒数和，分成随 n 缓慢变化的确定性中心与素数剩余类决定的随机波动。本文算出中心在对数倒数各阶的校正，并在多处平移与大模数余类加权下比较指数矩。误差按整段样本归一化，不表示在极短等差数列上也有相对误差。本文为研究稿，未经同行评议。

### 1. The comparison

For $n>1$ put

```math
L(n)=\sum_{1\le d<n}\frac{1_{P^-(n-d)>d}}d,\qquad P^-(1)=\infty,
```

where $P^-$ is the least prime factor. This is the self-rough sum from [Li's shifted packing problem][Li]. Let $\xi$ have the uniform law on the profinite integers: the residues modulo each positive q are uniform and compatible under reduction. Only its independent prime residues enter

```math
R_D(\xi)=\sum_{1\le d\le D}
   \frac{1_{\{\xi\not\equiv d\bmod p\ \text{for all primes }p\le d\}}-V(d)}d,
 \quad V(d)=\prod_{p\le d}(1-1/p),\qquad R=\lim_{D\to\infty}R_D.
```

The limit exists in every finite moment norm, is centered, nonconstant and non-Gaussian. See [Full variance][E] and [Two questions][T]. Use the same formula for $R_D(n)$ on integers.

Write $a=e^{-\gamma}$ and $\omega$ for Buchstab's function, with $u\omega(u)=1$ on $[1,2]$. Put

```math
c_*=\lim_{D\to\infty}\left(\sum_{d\le D}\frac{V(d)}d-a\log\log D\right),
 \qquad C=c_*+\int_0^1(\omega(1/v)-a)\frac{dv}{v}.
```

For $s>\log 2$ define

```math
\begin{split}
 F(s)&=a\log s+C-\frac{\log 2}s+
             \int_0^{\log 2}\frac{t\,dt}{s(s-t)(e^t-1)}\\
     &=a\log s+C-\frac{\log 2}s+
       \sum_{j\ge1}\frac1{s^{j+1}}\int_0^{\log 2}\frac{t^j\,dt}{e^t-1}.
 \end{split}                                                       \tag{1}
```

The series converges, not merely asymptotically. The nonconstant correction to the leading center comes from the upper endpoint of the prime tail.

Let N be an integer tending to infinity and set

```math
S=\log N,\qquad \ell=\log S,\qquad
 W=S^{1/6}\ell^{1/3},\qquad D=\exp(W),\qquad
 X(n)=L(n)-F(\log n).
```

**Theorem 1.** There is an absolute $c>0$ such that

```math
\frac1N\sum_{N<n\le2N}|X(n)-R_D(n)|^2\ll\exp(-cW).                \tag{2}
```

In particular, the truncation here is **far beyond** the cutoff at which direct simultaneous Chinese-remainder sampling of all the individual primes would apply.

**Theorem 2.** There are absolute constants $c_1,c_2>0$ with the following property. Take any finite list of integer shifts $h_j$, complex numbers $z_j$ satisfying $\sum_j|z_j|\le c_1W/\ell$, and an interval I of integers such that $N<n\le2N$ and $N<n+h_j\le2N$ for all $n\in I$ and each j. Take any $q\le N\exp(-W^2)$ and any $f:\mathbb Z/q\to\mathbb C$ with $|f|\le1$. Then

```math
\begin{split}
 &\frac1N\sum_{n\in I} f(n\bmod q)\exp\left(\sum_j z_j X(n+h_j)\right)\\
 &\quad=\frac{|I|}N\,
       \mathbb E\left[f(\xi\bmod q)
            \exp\left(\sum_j z_j R(\xi+h_j)\right)\right]
               +O\big(\exp(-c_2 W)\big).                          \tag{3}
 \end{split}
```

All parameters may vary with N. The normalization is by N, not by the length of an individual progression. In particular, selecting a single small residue class in a huge modulus does **not** give a useful relative error there. The law on the right keeps the dependence between the shifts and the residue test.

For every fixed nonnegative integer k, for example,

```math
\begin{split}
  \frac1N\sum_{N<n\le2N} X(n)^k&=\mathbb E R^k+O_k(e^{-c_2 W}),\\
  \frac1N\sum_{N<n\le2N} L(n)^k
     &=\int_1^2\mathbb E\big(R+F(S+\log v)\big)^k\,dv
                                   +O_k(e^{-c_3 W})               \tag{4}
 \end{split}
```

for some $c_3>0$. This gives the whole expansion in negative powers of $\log N$, with coefficients polynomial in $\log\log N$, and not just the limiting distribution. In particular the coefficient of $1/\log N$ in the mean, after subtracting $a\log\log N+C$, is $a(2\log 2-1)-\log 2$. The claims are about L, not about a pointwise bound or an expansion to this accuracy for the optimized packing. We make no priority claim.

### 2. Two scales of the sieve

We recall a quantitative form of the elementary box sieve [E, §2][E]. Suppose that in an interval of Y consecutive integers at most k classes are forbidden at each prime through z. Let $g(p)$ be the proportion forbidden, and $u=\log Y/\log z$. Then for fixed k and $u$ sufficiently large,

```math
\Pr(\text{avoid all})=
       \big(1+O_k(e^{-c u\log u})\big)\prod_{p\le z}(1-g(p))
                       +O(Y^{-1/2}).                              \tag{5}
```

For $1\le k\le c_0 u$, with a sufficiently small absolute $c_0$, one may use the relative error $O(e^{-c u})$ with absolute constants. Both statements work also on a progression of Y terms after removing the fixed tests at primes dividing its step.

Here is the uniformity check. A wholly forbidden prime makes the event empty. Otherwise use the boxes
$z^{2^{-i-1}}<p\le z^{2^{-i}}$, $i\ge0$, and the upper inclusion-exclusion polynomials cut at the even orders $K_i=2\lfloor u/100\rfloor+2i$. Their errors are bounded by their last elementary symmetric terms. In the independent model each such term has expectation at most $(C_0 k)^{K_i}/K_i!$ by Mertens' theorem. The avoidance probability in each box is at least $e^{-C_0 k}$, enlarging the constant if necessary: through $2k$ use the product of $1/p$ and $\sum_{p\le 2k}\log p\ll k$; above $2k$ use $\log(1-g(p))\ge-2g(p)$. The sum over boxes of these relative errors is $O_k(e^{-c u\log u})$ for fixed k, or $O(e^{-c u})$ for $k\le c_0u$, by the factorial bound. Multiplying the upper polynomials and subtracting each last-term times the remaining upper polynomials for the lower estimate gives the same orders of relative error. As in [E, (6)][E], all moduli of the expanded products are at most $Y^{1/5}$; a modulus d can have at most d residue patterns and multiplicity $O(\log Y)$. The total counting error in the normalized average is $O(Y^{-1/2})$. This proves (5) in both forms. For a progression, the other primes apply to its index by invertibility of the step.

Introduce a second, much larger cutoff

```math
T=S^{5/6}\ell^{2/3},\qquad Z=e^T,\qquad
             U=S/T,\qquad U\log U\asymp W .                         \tag{6}
```

In particular (5) has error $O(e^{-cW})$ for one or two tests per prime through Z on any interval of length comparable to N. We use it that way first. For $A_z(m)=1_{P^-(m)>z}$, the exact pair mean in the independent residue model at a common level z is $V(z)^2\mathfrak S_z(h)$ for shift $h\ne0$, where

```math
\mathfrak S_z(h)=\prod_{p\le z}\frac{1-(2-1_{p\mid h})/p}{(1-1/p)^2},
 \qquad \sum_{1\le h\le y}(\mathfrak S_z(h)-1)\ll \log(2y)
```

uniformly by [E, (9)][E]. With different levels one uses their separate V factors and the smaller level in the singular series.

It follows that

```math
\begin{split}
   \mathbb E_{N<n\le2N}|R_Z(n)-R_D(n)|^2 &\ll e^{-cW},\\
   \mathbb E|R(\xi)-R_D(\xi)|^2&\ll e^{-cW}.                       \tag{7}
 \end{split}
```

Indeed in the independent model the diagonal costs $O(1/D)$; for each $d>D$, summing over larger e with weight $V(e)/e$ gives error $O(\log(2d)/d)$ by partial summation of the displayed bound, as in [T, (12)][T]. With the outer weight this costs $O(\log(2D)/D)$. On integers use (5) on the sample of length N, at total extra cost $O((1+T)^2 e^{-cW})$, decreasing c thereafter.

We also have for $Z^{1/2}\le h\le N/10$

```math
h^{-1}\sum_{x-h<m\le x} A_Z(m)
             = V(Z)+ O_{L^2}(e^{-cW}) .                           \tag{8}
```

The norm uses $dx/N$ on $N/2\le x\le3N$. For integer h and x, expand the square and apply (5) **over x**, not on an interval of length h. The off-diagonal singular-series sum with weights $h-j$ for gaps $1\le j<h$ contributes $O(\log(2h)/h)$ after normalization. The diagonal is $O(1/h)$. Rounding x and h changes the mean by $O(1/h)$. This proves (8), and explains why the sieve parameter is $S/\log Z$ even when the window length is near Z.

### 3. A stretched error for a moving window

Write

```math
W_z(x)=\frac{\omega(\log x/\log z)}{\log z},\qquad
   Q=\exp(\tau W)
```

with a sufficiently small absolute $\tau>0$. In this proof Q is a scale, not an arithmetic modulus. We claim

```math
\frac1h\sum_{x-h<m\le x} A_z(m)
             =W_z(x)+O_{L^2}(Q^{-10})
 \quad\left(Z/Q^2\le h\le N^{.72},\
             Z\le z\le h Q^2\right).                              \tag{9}
```

The norm is as in (8), or its integer version. We give the changes of parameters in the least-prime-factor argument [Rough windows, §§2–5][A]; it is not legitimate just to let the fixed logarithmic powers in that result grow.

First, for $Z\le P\le 4N$, $I\subset(P,2P]$ an interval, and $|t|\le N^4$,

```math
\sum_{p\in I}p^{-1-it}-\int_I\frac{dv}{v^{1+it}\log v}
                                     \ll Q^{-1000}.                \tag{10}
```

Here and below p denotes a prime. Use the prime number theorem in the form
$\pi(v)=\int_2^v ds/\log s+O(v e^{-c\sqrt{\log v}})$, for example [Fiori–Kadiri–Swidinsky][PNT]. Partial summation proves (10) for $|t|\le Q^{10000}$, since $\sqrt T/W\to\infty$. For larger heights, the integral itself is $O(1/|t|)$. Smooth the endpoints in $I/P$ at width $Q^{-1100}$, divide the weight at v by $\log(Pv)$, and include the prime powers with the von Mangoldt function. These changes cost $O(Q^{-1100}+P^{-1/2}S^2)$. The Mellin integral as in [A, §2][A] is on $\Re s=1/S$, with factors

```math
-\frac{\zeta'}\zeta(1+it+s),\qquad
             P^s,\qquad \widetilde w(s)
              \ll Q^{4400}(1+|\Im s|)^{-4}
```

for the last factor throughout $|\Re s|\le1$. At $|\Im s|\le|t|/2$ move to $\Re s=-\delta$, where

```math
\delta=c' S^{-2/3}\ell^{-1/3}
```

with sufficiently small absolute $c'>0$. By the Vinogradov–Korobov region, e.g. [Khale, (1.2)][K] for the principal character modulo 4, the disk argument in [A, §2][A] gives $O(S^3)$ for the log derivative throughout the shift. Indeed the region is wider than $8\delta$ at all heights on the contour, and the removed elementary factor is harmless. Tails and horizontal segments are $O(S^3 Q^{4400}|t|^{-3})$; on the new line use $\delta\log P\ge c'W$. Choosing $\tau<c'/10000$ proves (10).

For $h_0=NQ^{-100}$, the long average at length $h_0$ is
$W_z(x)+O(Q^{-90})$ pointwise. To verify this, use the ordered product comparison in [A, §3][A] with bins of log-length $Q^{-220}$, for primes above z. Each bin, extending the last bin, has the correct prime integral up to relative $O(Q^{-500})$ by the same prime number theorem. Each product has at most $2S$ factors. Repeated primes in products through $4N$ cost $O(N/Z)$; product boundaries move by at most $O(NSQ^{-220})$; the exact continuous density is $W_z$ by the convolution identity there. The variation of that density on the long interval is $O(Q^{-100})$. These estimates prove the long-average assertion after dividing by $h_0$.

For the short-to-long comparison, partition $(Z,z]$ into bins $I=(P,P']$ of ratio $1+Q^{-30}$, shortening the last. There are at most $Q^{31}$ bins. Subtract from $A_Z$ the sum in each bin of

```math
\sum_{p j=m,\ p\in I} A_{P'}(j) .
```

The only difference from $A_z$ is at integers with their first two prime factors in a common bin, repetition allowed. This error is bounded by one and its support through $4N$ has size $O(NQ^{-29})$, by summing the reciprocal products within each bin, just as in [A, (10)][A]. Its normalized averages at either length therefore cost $O_{L^2}(Q^{-14})$.

In each bin replace the prime measure by $dv/\log v$. The error in either normalized window average is $O_{L^2}(Q^{-900})$ **per bin**. Indeed restrict the complementary factor to $N/(5P)\le j\le5N/P$. On a Mellin band $R_0<|t|\le2R_0$ or the initial band at height 1, the bound from [A, §4][A] is

```math
\ll \min(1,N/(h'R_0))
        \sqrt{R_0P/N+S}\ \sup_{\rm band}|\text{left side of (10)}|,
                  \qquad h'=h\text{ or }h_0 .
```

The square-root factor with the minimum is $O(Q+\sqrt S)$, since $P\le h Q^2$; sum (10) over $O(S)$ bands. The remaining bands beyond height $N^4/2$ cost $O(N^{-1})$ by the trivial prime bound. The continuous bin density varies by $O(h_0/N+P/N)$ between the two windows by [A, §5][A]. This costs $O(Q^{-60})$ even on summing over bins. Finally the baseline $A_Z$ has means within $O_{L^2}(e^{-cW})$ of the same constant by (8). Decrease $\tau$ once more so this is $O_{L^2}(Q^{-100})$. The long-average assertion now gives (9). Shifting x by a bounded amount changes the original mean by $O(1/h)$; this also gives the estimate on integer x, including with any fixed real translation of the integer grid inside the indicated range.

### 4. Integration and the endpoint correction

Throughout this section use the probability norm on $N<n\le2N$. We claim

```math
L(n)-L_Z(n)=
       \int_Z^{n/2} W_v(n-v)\frac{dv}v + O_{L^2}(Q^{-1/2}),         \tag{11}
```

where $L_Z$ restricts the sum to $d\le Z$.

For $Z<d\le N^{.70}$, split at successive ratios $1+1/Q$, dropping a final partial block of harmonic mass $O(1/Q)$. On a complete block $B<d\le B+B/Q$ the indicator is bounded by the two fixed-threshold indicators with levels B and $B+B/Q$. Apply (9) with $x=n-B,\ h=B/Q$. At most two endpoints change from the direction of the half-open interval, costing $O(1/h)$ in the normalized averages. The weight $1/d$ can be bounded at both endpoints with relative difference $O(1/Q)$. Both main densities differ from $W_v(n-v)$ for v in the block by $O(1/Q)$, since $|\omega'(u)|\le 2/u$ for $u>1$ off the junctions. The block therefore costs $O_{L^2}(Q^{-2})$ after weighting, and there are $O(SQ)$ blocks.

For $d>N^{.70}$, only $n-d=1$ or a prime greater than d can contribute. The term at 1 costs $O(1/N)$. Through $d<n/2$, use successive blocks of length $h=N^{.65}$ starting at $N^{.70}$. In a complete block the prime test is $A_{N^{.6}}(n-d)$; its main density is $1/\log(n-d)$, which also equals $W_d(n-d)$. Apply (9) on the event that the block is complete, restricting its squared error there. This is valid since $x=n-B$ then lies in $[N/2,2N]$. The weight and density errors are $O(N^{-.05})$ relative to a bounded density with weight $1/B$. The sum of the length-to-start ratios is $O(S)$, so the combined error is $O_{L^2}(SQ^{-10}+SN^{-.05})$. The incomplete block at $n/2$ costs $O(h/N)$, as does any endpoint convention there. This proves (11).

Let $s=\log n$. Replacing $W_v(n-v)$ by $W_v(n)$ below $v=n^{.6}$ costs $O(Sn^{-.4})$ in the integral. Above it the two densities are $1/\log(n-v)$ and $1/s$. Hence

```math
\begin{split}
 \int_Z^{n/2} W_v(n-v)\frac{dv}v
   &=\int_Z^{n}W_v(n)\frac{dv}v-\frac{\log 2}s\\
   &\quad+\int_0^{1/2}
       \left(\frac1{s+\log(1-x)}-\frac1s\right)\frac{dx}x
       +O(Sn^{-.4}) .
 \end{split}                                                       \tag{12}
```

Extending the correction to zero is permitted since its integrand is bounded there. The substitution $t=-\log(1-x)$ gives precisely the integral in (1).

For the first term on the right of (12) we need slightly more than bare convergence of $\omega$. One has

```math
\omega(u)=a+O(\exp(-c u\log u)),\qquad u\ge 2 .
```

Repeat the fixed-u comparison of [T, §2][T] with (5): on $(x,2x]$ at threshold $x^{1/u}$, multiply the mean by $\log(x^{1/u})$ and let x tend to infinity, using [A, §3][A] and Mertens' theorem. The constants of (5) are absolute for one test. Consequently

```math
\int_Z^n W_v(n)\frac{dv}v
       =a\log(s/T)+C-c_*+O(e^{-cW}),
```

by the change of variables $(\log v)/s$ and (6). The prime number theorem in §3 also gives

```math
\sum_{d\le Z}\frac{V(d)}d
                          =a\log T+c_*+O(e^{-c\sqrt T}).
```

Indeed partial summation in the prime reciprocal sum bounds the tail error after removing its logarithm and constant by $O(e^{-c\sqrt{\log d}})$, decreasing c to absorb polynomial factors. Higher prime powers in the logarithm of the product have tail $O(1/d)$. Mertens' leading constant thus gives $V(d)=a(1+O(e^{-c\sqrt{\log d}}))/\log d$ for $d\ge3$; sum the error to infinity and absorb the constant. Equations (7), (11) and (12) now yield (2).

### 5. Many residues at a cheaper cutoff

The fact that (7) has reduced the cutoff to D is important. We can now use $k\asymp W$ tests while conditioning on an arbitrary residue class modulo q as in Theorem 2. The constants implicit in that comparison will be chosen small.

Write $m_D=\sum_{d\le D}V(d)/d$, so $R_D(n)=L_D(n)-m_D$. Both $L_D$ and $m_D$ are $O(\ell)$ everywhere, including the residue model for the former: use [E, (7)][E] by a positive Chinese-remainder translate. The same bound holds for $L(n)$ and $|X(n)|$ on the sampling interval.

Suppose first that $|I|\ge N\exp(-W^2/2)$. For each residue class modulo q the sample restricted to that class contains $Y=|I|/q+O(1)$ consecutive progression indices, so

```math
\log Y/\log D \ge W/3
```

for N large. For $k\le c_4 W$ with $c_4>0$ small enough, take any k individual indicator terms from the shifted sums $L_D(n+h_j)$, with repetitions allowed. Their product is tested by at most k forbidden residues per prime. At primes dividing q the result of each test is fixed under both conditional laws. At all other primes (5) compares its conditional mean on the progression to that in the profinite model, with relative error $O(e^{-c W})$ and additive error $O(e^{-W^2/5})$.

Let $\rho=\sum |z_j|$, and in the two models define

```math
Y_0=\sum_j z_j L_D(n+h_j),\qquad
        Y_1=\sum_j z_j L_D(\xi+h_j).
```

Each conditional comparison of the k-th powers therefore has absolute error bounded by

```math
O\left(e^{-c W}(C_1\rho\ell)^k
             +e^{-W^2/5}\big(\rho(1+W)\big)^k\right).                \tag{13}
```

Indeed for the **relative** errors sum the nonnegative profinite expectations with the absolute coefficients: the resulting moment is bounded by the deterministic bound for $L_D$. Only the additive errors need the full bare harmonic sum. The estimate does not charge the number of shifts separately.

Assume $\rho\le c_1 W/\ell$. Sum (13) with weights $1/k!$ through $\lfloor c_4 W\rfloor$. The second term remains $O(e^{-cW^2})$; the first is $O(e^{-c'W})$ on decreasing $c_1$. For $|Y_i|\le C_1\rho\ell$, the exponential series tails are $O(e^{-c'W})$ as well, by the factorial bound, taking $c_1$ sufficiently small in terms of $c_4,C_1$. The common factor $\exp(-m_D\sum z_j)$ has modulus at most $e^{O(c_1 W)}$, which we can absorb by decreasing $c_1$ again. Multiply by f and sum over classes. Replacing the progression weights by $|I|/(Nq)$ costs $O((q/N)e^{O(c_1W)})$ in the normalized average. Thus (3) holds with $R_D$ on both sides. If $|I|<N\exp(-W^2/2)$, this same intermediate claim is immediate by the pointwise bounds.

### 6. Removing the cutoff and reading the moments

For complex w and v we use

```math
|e^w-e^v|\le |w-v|(e^{\Re w}+e^{\Re v}).
```

Here the exponentials are ordinary, not Fourier characters. On integers, (2) and the pointwise bounds imply that replacing the $R_D$ in the left average by X costs at most $O(\rho e^{-cW}e^{O(c_1 W)})$, by Cauchy. This uses (2) after translation and only sums over the subinterval I, with normalization by N.

For the right side, $\|R\|_k\ll\log(2+k)$ for $k\ge2$, by [E, (10)][E]. Hence

```math
\mathbb E\exp(t |R|)\le C_2\exp(C_2 t\log(2+t))
                        \qquad(t\ge0).
```

For example, expand the exponential and split the series at $C_3(1+t)^2$ with $C_3$ large. Below the split bound the norms by $O(\log(2+t))$, and above it sum a geometric majorant using $k!\ge (k/e)^k$. By convexity with weights $|z_j|/\rho$ and translation invariance this also bounds the corresponding expectation of $\exp(2\sum_j |z_j||R(\xi+h_j)|)$ with $t=2\rho$. Apply (7), the exponential difference inequality and Cauchy again. After a final choice of $c_1>0$ sufficiently small the error is $O(e^{-c_2 W})$ with $c_2>0$. The case $\rho=0$ is immediate. This proves (3).

Cauchy's formula at the origin gives every fixed joint moment version of (3), uniformly over the shifts, interval and residue test. The expectations are entire in any fixed finite list of variables by the exponential bound. For (4), set $q=1,\ f=1$. The first line follows directly. For the second, expand $L^k=(X+F(\log n))^k$. Sum by parts using the uniform subinterval estimates for each power of X, noting that the fixed powers of the center have sup norm and total variation $O_k((1+\ell)^k)$. Replacing their means by the integrals has error $O_k((1+\ell)^k/N)$. Decreasing $c_3$ absorbs these factors. Finally, the first correction in the mean follows from $\mathbb E R=0$ and $\int_1^2\log v\,dv=2\log 2-1$. $\square$

[E]: full-variance-and-the-price-of-packing.md
[A]: rough-numbers-at-their-own-threshold.md
[T]: two-questions-on-shifted-rough-numbers.md
[Li]: https://arxiv.org/pdf/2606.17955v2
[K]: https://arxiv.org/pdf/2210.06457#page=1
[PNT]: https://arxiv.org/pdf/2206.12557v2#page=1
