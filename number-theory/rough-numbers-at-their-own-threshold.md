# Rough numbers in windows at their own threshold
## The Buchstab mean and a local Fourier estimate

> **导读**　一个整数没有小于等于 z 的素因子时，称它为 z-粗数。若抽样窗长 H 与 z 同阶，甚至比它小一个固定的对数幂，典型窗口的密度仍可按 Buchstab 函数精确计算。把 z 降到 H 以下一个足够大的对数幂，还能在每段固定短频弧上控制误差，从而比较粗数与任一给定序列的平均移位相关。前者是均方结论，后者是先固定频弧、再积分，不是每个窗口任选频率。本文为研究稿，未经同行评议。

### 1. Statements

Let $P^-$ denote the least prime factor, with $P^-(1)=\infty$. Put

```math
a_z(m)=1_{P^-(m)>z},\quad V(z)=\prod_{p\le z}(1-1/p),
 \qquad e(t)=\exp(2\pi i t).
```

The Buchstab function $\omega(u)$ is zero below 1 and is defined for $u\ge1$ by

```math
u\omega(u)=1+\int_1^{\max(1,u-1)}\omega(v)\,dv .
```

It is bounded by 1 (induct on unit intervals), is Lipschitz on $[1,\infty)$, and satisfies $|\omega'(u)|\le 2/u$ there away from the endpoints of the pieces. Write

```math
W_z(x)=\frac{\omega(\log x/\log z)}{\log z}.
```

All limits are as $N\to\infty$. Fix

```math
2/3<\eta<\nu<1,\qquad 0<\epsilon<1,\qquad
 S=\log N,\quad z_0=\exp(S^\eta),\qquad
 \exp(S^\nu)\le H\le N^{1-\epsilon}.                              \tag{1}
```

All powers in the estimates below are fixed. Constants may depend on them and on the parameters in (1). In particular none of these estimates claims a uniform rate as $\eta\downarrow 2/3$.

**Theorem 1.** For any $A,C>0$, uniformly in $z_0\le z\le H S^C$, $1\le q\le S^C$ and $(b,q)=1$,

```math
\frac1H\sum_{x-H<m\le x}a_z(m)e(bm/q)
    =\frac{\mu(q)}{\varphi(q)} W_z(x)+O_{L^2}(S^{-A}).              \tag{2}
```

The norm is on $N/2\le x\le3N$ with measure $dx/N$, or on the integers in that interval with mass $1/N$ each. The Möbius function and totient are denoted by $\mu,\varphi$. The estimate includes $z=H$, and does not assert a pointwise asymptotic in every window.

For $z\ge z_0$, use the model

```math
a_z^\sharp(m)= W_z(m)\frac{a_{z_0}(m)}{V(z_0)}.
```

For $2\le z<z_0$ simply put $a_z^\sharp=a_z$. On the ranges in use the model is bounded by an absolute constant by Mertens' theorem. Using a small-prime cutoff without changing the mean to the Buchstab mean would give the wrong normalization in general.

**Theorem 2.** For each $A>0$ there is $B>0$ such that, for $2\le z\le H/S^B$, putting $F=(a_z-a_z^\sharp)1_{(N,2N]}$, one has

```math
\sup_{\alpha\in\mathbb R/\mathbb Z}
  \int_{\|\beta-\alpha\|\le 1/H}|\widehat F(\beta)|^2d\beta
                       \ll_A N S^{-A},\qquad
      \widehat F(\beta)=\sum_m F(m)e(\beta m).                      \tag{3}
```

Here $\|\cdot\|$ is distance to the nearest integer. In particular, uniformly for complex g with $\sum_m|g(m)|^2\le N$,

```math
\frac1H\sum_{|h|\le2H}
       \left|\frac1N\sum_m F(m)g(m+h)\right|^2\ll_A S^{-A}.         \tag{4}
```

These are fixed-arc and averaged-shift statements, not bounds for a supremum over frequencies taken separately at every x. Unlike (2), (3) is stated with a logarithmic gap between the threshold and the averaging scale.

We prove these results for use in the shifted divisor problem of [Li][Li]. The point of (2) is that the only prime factor we need to replace analytically is a **least** prime factor at most $H S^C$. It can be slightly longer than the window without spoiling the Mellin mean square. The point of (3) is that a logarithmic gap now lets us handle irrational minor arcs by a single bilinear estimate. We make no priority claim.

### 2. The prime input

For all fixed $A,C>0$, $z_0\le P\le4N$, any interval $I\subset(P,2P]$, $q\le S^C$, $(r,q)=1$, and $|t|\le N^4$, we use

```math
\sum_{\substack{p\in I\\p\equiv r\bmod q}}p^{-1-it}
     -\frac1{\varphi(q)}\int_I\frac{du}{u^{1+it}\log u}
                              \ll_{A,C} S^{-A}.                     \tag{5}
```

For $|t|\le S^T$ with T any fixed constant, this follows by partial summation from the classical prime number theorem with arbitrary logarithmic saving and Siegel–Walfisz. For the progression error one may equally take the individual q term in [the Bombieri–Vinogradov estimate (1.1) quoted by Pascadi][BV], using $\log P\ge S^\eta$. The constants need not be effective.

Here are details at larger heights. The integral in (5) is $O(1/|t|)$ there, by parts. For the prime sum smooth the endpoints of $I/P$ to within $S^{-D}$, where $D>A+5$, with functions between zero and one supported in $[1/2,3]$ with j-th derivatives $O_j(S^{Dj})$. The error is $O(S^{-D}+1/P)$ even by counting integers, and a very short interval can be omitted entirely on this bound. Divide the smooth weight by $\log(Pv)$ at argument v to get w. By character orthogonality and including higher prime powers at cost $O(P^{-1/2}S^2)$, it suffices to bound

```math
\sum_m\Lambda(m)\chi(m)m^{-1-it} w(m/P)
 =\frac1{2\pi i}\int_{(1/S)}
  -\frac{L'}L(1+it+s,\chi)\,P^s\widetilde w(s)\,ds ,
 \qquad
 \widetilde w(s)=\int_0^\infty w(v)v^{s-1}\,dv ,
```

where $\Lambda$ is the von Mangoldt function. On $|\Re s|\le1$ the transform is
$O_j(S^{Dj}(1+|\Im s|)^{-j})$ by parts.

Fix $2/3<\lambda<\eta$, $\delta=S^{-\lambda}$. For $|t|\ge S^T$, truncate at heights $\pm |t|/2$ and move the contour to $\Re s=-\delta$. Throughout the shift the log derivative is $O(S^3)$. Indeed [Khale, Theorem 1.1 (1.2)][Kh] gives zero-free width

```math
(10.5\log q+61.5(\log |t'|)^{2/3}(\log\log |t'|)^{1/3})^{-1}
```

for $q\ge3,\ |t'|\ge10$, much larger than $\delta$ at our heights. For $q=1,2$ use the principal character modulo 4 and the elementary factor at 2. To see the derivative bound directly, center a disk of radius $7\delta$ at $1+3\delta+it'$ for $|t|/2\le |t'|\le3|t|/2$. There is no zero or pole; $\log |L|\ll S$ by polynomial growth (partial summation with bounded periodic remainders in the character sums, separating their linear mean). Choose the branch of $\log L$ at the center by the Euler product, of size $O(\log(2/\delta))$. Borel–Carathéodory on radius $6\delta$, then Cauchy's estimate on radius $5\delta$, give $O(S/\delta)$, as required.

The discarded tails on the original line use the absolute series bound $O(S^2)$; the horizontal portions use the bound just proved. Both are $O(S^{-A})$ by taking, for instance, $j=4$ and then T sufficiently large. The new line has the additional factor
$P^{-\delta}\le\exp(-S^{\eta-\lambda})$. This proves (5).

### 3. Long means and the small-prime model

For $x\in[N/2,3N]$, $h_0=NS^{-J}$, $J>A+2$, uniformly for $z_0\le z\le N^{1-\epsilon/2}$, we have

```math
h_0^{-1}\sum_{x-h_0<m\le x}a_z(m)
                     = W_z(x)+O_{A,J}(S^{-A}).                     \tag{6}
```

We give the proof to avoid any fixed-ratio restriction on the Buchstab approximation. Count ordered products of j primes $>z$ with the weight $1/j!$. Repeated prime factors change the count by $O(N/z)$ over the whole range, by summing over multiples of prime squares. It suffices to take $1\le j\le 2S^{1-\eta}$. Partition the primes above z through $4N$ into bins of log-length $S^{-D}$, starting at z, with the last bin extended to full width. By the prime number theorem each bin count equals its integral of $du/\log u$ up to a relative $O(S^{-K})$ for any fixed K, since $\log z\ge S^\eta$; D is fixed and larger than $A+J+10$. Relative errors in each product of counts are $O(S^{1-K})$. Enlarge or shrink the product interval at each end by a factor within $\exp(\pm 2S^{1-D})$ to compare the sum with the continuous version, by positivity.

The continuous product measure has density $W_z(y)$ at y. In fact, on writing $u=\log y/\log z$, the density times $\log z$ is
$\sum_{j\ge1} f^{*j}(u)/j!$ with $f(u)=1_{u>1}/u$. This follows by changing to logarithmic variables in each $dv/\log v$, retaining the common product y. Multiplication by u in each convolution gives the defining integral equation of $\omega$ up to null endpoints. The increasing cutoff for j in the discrete argument already includes every contributing term here. Thus the boundary error is $O(NS^{1-D})$, and the variation of $W_z(y)$ on the interval is $O(h_0/N)$, proving (6) after choosing K large. The same comparison on $(N,2N]$ gives the integral mean with error $O_A(S^{-A})$ for any A.

For $h\ge\exp(S^{\nu'})$, with fixed $\eta<\nu'<\nu$, $h\le N/10$, we have uniformly for x as above and reduced $b/q$, $q\le S^C$,

```math
h^{-1}\sum_{x-h<m\le x}a_{z_0}(m)e(bm/q)
   =\frac{\mu(q)}{\varphi(q)}V(z_0)+O_{A,C}(S^{-A}).                \tag{7}
```

Indeed, in each unit residue class modulo q the small primes dividing q are automatically avoided. For the remaining primes, apply [Full variance, (6)][E] to the progression index. Its length is $\asymp h/q$, so the sieve ratio tends to infinity at least as a positive power of S. The main density within that class is $V(z_0)q/\varphi(q)$, and nonunit classes do not contribute. Summing the reduced exponentials gives $\mu(q)$. This works also for $q=1$. For future use, the upper polynomial in that proof, in the single forbidden class case without a progression, gives on every such interval

```math
0\le a_{z_0}(m)\le U(m)=\sum_{d\le h^{1/5}} c_d\,1_{d\mid m},
 \qquad |c_d|\le1,\qquad \sum_{x-h<m\le x}(U-a_{z_0})(m)
                  \ll_A h S^{-A}.                                \tag{8}
```

Indeed the even-order truncations are on disjoint prime ranges, so each squarefree index in the upper polynomial occurs at most once. The proof of the sieve estimate gives the same main term individually for the upper and lower polynomials. One may use integer h in (8).

### 4. A mean square for replacing a factor

Let $I\subset(P,2P]$ as in (5), with $P\le H S^C$, and take any coefficients $|c_j|\le1$ on integers $N/(5P)\le j\le 5N/P$. Define the complex measure $\sigma$ by summing with weights $c_j$ the images under $u\mapsto ju$ of

```math
\sum_{\substack{p\in I\\p\equiv r\bmod q}}\delta_p
                    -1_I(u)\frac{du}{\varphi(q)\log u}.
```

For $h=H$ and $h=h_0$ as in (6), we claim

```math
\left\|h^{-1}\sigma((x-h,x])\right\|_{L^2(dx/N;\,[N/2,3N])}
                                      \ll_{A,C,J} S^{-A}.          \tag{9}
```

In particular this is uniform in the choice of the coefficients, even for phases depending on the complementary factor j.

To see this, let $D(x)=\sigma((0,x])$. With $\mathcal F(t)=\int y^{-1-it}d\sigma(y)$, the Fourier transform in $\log x$ of $D(x)/x$ is $\mathcal F(t)/(1+it)$ (use angular frequency). This follows directly by integration, and inversion holds in mean square. Split the t axis into $|t|\le1$ and dyadic bands $T<|t|\le2T$, $T\ge1$; count the first band with $T=1$ as well. For the piece $D_T$ of D, Plancherel gives

```math
\|h^{-1}(D_T(x)-D_T(x-h))\|_2
       \ll \min(1,N/(hT))\|\mathcal F\|_{L^2(\text{band})}.
```

For the second bound use the triangle inequality with $x,x-h\asymp N$; for the first differentiate the band integral for $D_T$, canceling the factor $1+it$, and integrate over the shift. These applications use the same Plancherel bound on a slightly enlarged fixed multiple of the x interval.

Now $\mathcal F(t)$ is the expression in (5) times $\sum c_j j^{-1-it}$, whose latter factor has squared norm on the band

```math
\ll TP/N+S .
```

Indeed the diagonal has the first bound and the off-diagonal uses $1/|\log(j/j')|\ll (N/P)/|j-j'|$. The prime error is trivially $O(1)$ everywhere. The bands with $2T>N^4$ therefore cost $O(N^{-1})$ in total. On the rest, use (5) with a sufficiently large saving, since

```math
\min(1,N/(hT))\sqrt{TP/N+S}\ll \sqrt{P/h+S}
                                      \ll S^{C+1}.
```

There are $O(S)$ bands remaining. This proves (9) with an absolutely summable series of norm bounds.

### 5. Proof of Theorem 1

Partition $(z_0,z]$ into intervals $I=(P,P']$ of ratio $1+S^{-D}$, shortening the last as necessary; take $D>2A+20$. For integers in $[N/3,4N]$ decompose

```math
a_z(m)=a_{z_0}(m)-
         \sum_I\sum_{\substack{p j=m\\p\in I}} a_{P'}(j)
             +E(m),\qquad
   |E(m)|\le1,\qquad \sum_m |E(m)|\ll N S^{1-D}.                 \tag{10}
```

Indeed a term of the subtracted sum must use the unique least prime factor. The error comes from two factors in the same bin, with repetition allowed. Their reciprocal products sum to at most
$\sum_I (S^{-D}+O(1/P))^2\ll S^{1-D}$ by counting integers. This proves (10) with the error summed on the indicated range. Jensen and integration show that the error of either twisted or untwisted h-average is $O_{L^2}(S^{(1-D)/2})$.

In a given bin, split p by reduced classes $r\bmod q$. Apply (9) with $c_j=a_{P'}(j)e(brj/q)$, on the stated complementary range, which contains every possible contributor. The replacement has density, after summing r,

```math
\frac{\mu(q)}{\varphi(q)}G_P(y),\qquad
        G_P(y)=\sum_{j:\ y/j\in I}
                   \frac{a_{P'}(j)}{j\log(y/j)} .
```

This uses that j is a unit modulo q whenever $a_{P'}(j)=1$. For the untwisted sum use $q=1$ instead. For $y,y'\asymp N$ a distance at most $h_0$ apart, near the x interval, one has

```math
|G_P(y)-G_P(y')|\ll h_0/N+P/N .
```

The two endpoints for j change by $O(h_0/P)$, with each arriving or departing term $O(P/N)$; for the terms in common, differentiate the reciprocal logarithm. Choose $J>A+D+10$ in (6), so $H<h_0$ for large N. On summing over $O(S^{D+1})$ bins and at most $S^C$ residue classes, (9) can be taken with any required larger saving. Thus (10) and (7) show that the short twisted average equals $\mu(q)/\varphi(q)$ times the long untwisted one, with error $O_{L^2}(S^{-A})$. Use (6) to conclude. Moving x by at most one changes an original normalized average by $O(1/H)$ and the main term by $O(1/N)$, so the integer version follows too. This proves (2).

### 6. Proof of Theorem 2

Take $z\ge z_0$, the only nontrivial case. Use (10) with $D>2A+20$. Choose $T>4D+2A+30$ and $B>T+3$. By Dirichlet approximation write

```math
q\le\lfloor H/S^T\rfloor,\quad (b,q)=1,\qquad
   |\alpha-b/q|\le\frac1{q\lfloor H/S^T\rfloor}.
```

Here and below we can choose real representatives on the circle. A useful direct consequence of Plancherel is that for a sequence f supported on $(N,2N]$, any $\tau$, and any positive integer h,

```math
\int_{\|\beta-\tau\|\le1/(3h)}|\widehat f(\beta)|^2d\beta
 \ll \sum_{x\in\mathbb Z}
            \left|h^{-1}\sum_{x-h<m\le x}f(m)e(\tau m)\right|^2 .    \tag{11}
```

This follows because the normalized length-h geometric sum is bounded below in modulus by an absolute positive constant on that central interval.

If $q\le S^T$, use (11) with $\tau=b/q$ and $h=\lfloor H/(20 S^T)\rfloor$. Its arc contains the desired one. Away from the two endpoints of $(N,2N]$, Theorem 1 applies at length h with any fixed $\nu'$ strictly between $\eta,\nu$ in place of $\nu$, and $C>T+1$; the model gives the same main term by (7), since $W_z(m)/V(z_0)$ varies by $O(S h/N)$ or less over this interval. The $O(h)$ endpoint contributions are bounded, hence harmless. This proves (3) here.

Suppose $q>S^T$. First treat the baseline $a_{z_0}$ and its multiple $a_z^\sharp$ with (11), $\tau=\alpha,\ h=\lfloor H/5\rfloor$. In the interior, replace the baseline by (8) with arbitrarily small logarithmic error, and freeze the smooth multiplier as before. The unnormalized exponential sum with U in (8) is bounded by

```math
\ll\sum_{d\le h^{1/5}}\min(2h/d,1/\|\alpha d\|)
                    \ll (h/q+h^{1/5}+q) S^2.                       \tag{12}
```

Indeed $|\alpha-b/q|\le q^{-2}$. In blocks of length $\lfloor q/2\rfloor$ the points are $1/(2q)$-separated. Those with $1\le d\le q/2$ also stay at least $1/(2q)$ away from zero. In each successive block allow the closest point to cost $2h/d$ and use the harmonic sum for the others. Thus these two terms have the required savings.

In a prime bin, in place of $N<pj\le2N$ use $N/P<j\le 2N/P$. For the total of these changes, as for the error term in (10), the squared Fourier norm on the **whole** circle is $O(N S^{1-D})$: the endpoints move by $O(N S^{-D})$, and even in the enlarged range the prime has to be the unique least prime factor. Thus it suffices to estimate the complete rectangular sums one bin at a time. For coefficients of modulus at most one, let

```math
Z(\beta)=\sum_{p\in I} b_p
              \sum_{N/P<j\le2N/P} c_j e(\beta pj).
```

We claim

```math
\int_{\|\beta-\alpha\|\le1/H}|Z(\beta)|^2d\beta
         \ll N\left(\frac PH+\frac1q+\frac SP+\frac{qS}H\right).   \tag{13}
```

Apply Cauchy in p, paying $O(P)$, and extend the sum of nonnegative squares to **all integers** in $(P,P']$. Majorize the arc indicator by an absolute constant times

```math
K(\beta-\alpha)
           =\left|L^{-1}\sum_{a=1}^L e(a(\beta-\alpha))\right|^2 ,
                      \qquad L=\lfloor H/4\rfloor .
```

Its coefficients before translation are $L^{-1}(1-|k|/L)_+$. Open the j square and integrate. The diagonal costs $O(NP/H)$; at $d=|j-j'|>0$ only $d\le H/P$ contributes. For each such pair sum in the extended p variable, removing the triangular weight by partial summation at cost $O(1/H)$. This gives

```math
\ll \frac{NP}{H}+\frac NH
                  \sum_{1\le d\le H/P}\min(P,1/\|\alpha d\|).
```

The separation in (12) bounds the sum by $O((1+H/(Pq))(P+qS))$, proving (13). Since $z_0\le P\le H/S^B$, summing the square roots of (13) over $O(S^{D+1})$ bins is admissible with the choices above. This finishes (3).

To deduce (4), first truncate g outside the finite range that can contribute. Majorize $H^{-1}1_{|h|\le 2H}$ by a constant times
$H^{-1}(\sin(\pi h/(5H))/(\pi h/(5H)))^2$, with the limiting value at zero. Its Fourier series is bounded and supported on $\|\tau\|\le1/(5H)$, by the Fourier transform of the triangle function. Expanding the square by Fourier inversion therefore bounds the left side by a constant times

```math
\frac1{N^2}\iint_{\|\alpha-\beta\|\le1/H}
   |\widehat F(\alpha)\widehat g(-\alpha)
     \widehat F(\beta)\widehat g(-\beta)|\,d\alpha\,d\beta .
```

Pair $\widehat F(\alpha)$ with $\widehat g(-\beta)$ in Cauchy's inequality, and use symmetry. Estimate (3) and $\int|\widehat g|^2\le N$ give (4). $\square$

[E]: full-variance-and-the-price-of-packing.md
[Li]: https://arxiv.org/pdf/2606.17955v2
[Kh]: https://arxiv.org/pdf/2210.06457#page=1
[BV]: https://resolve.cambridge.org/core/services/aop-cambridge-core/content/view/D8E4EE07BDAA6D41CCD8C5455D81CD7A/S0010437X2500747Xa.pdf/smooth_numbers_in_arithmetic_progressions_to_large_moduli.pdf#page=3
