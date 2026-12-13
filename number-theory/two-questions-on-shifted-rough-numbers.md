# Two questions on shifted rough numbers
## A weighted two-point Buchstab law and the limit of the packing problem

> **导读**　对 Li 的问题 4.18，按假设 4.14 给出的加权量词，我们得到显式的双点 Buchstab 主项；这是合计误差估计，不是每一对平移都成立的相对渐近。对问题 4.19，中心化截断和趋于同一个非高斯随机变量。截断扩大到固定幂、乃至全长时，只增加一个显式的确定漂移；同一个剩余类模型也决定了最优互素选取的联合极限。这里仍不声称证明 Erdős 的逐点上界。本文为研究稿，未经同行评议。

### 1. Results

Sample an integer n uniformly on $N<n\le2N$, with N an integer tending to infinity. Set

```math
S=\log N,\quad \ell=\log S,\qquad
 I_d(n)=1_{P^-(n-d)>d},\quad M_N(d)=\mathbb E I_d(n),
 \qquad L_Y(n)=\sum_{1\le d\le Y}\frac{I_d(n)}d .
```

Here $1\le d<n,\ P^-(1)=\infty$, and the cutoff $Y\le N$ may be real. The full sum through $n-1$ is denoted by L. Write $\mathcal M_Y(n)$ for the maximum of $\sum_{a\in A}1/(n-a)$ over pairwise coprime subsets of $\{1,\ldots,n-1\}$ with $n-a\le Y$. Write $\mathcal M$ for the unrestricted maximum. The sample space, including the shifts in $I_d$, is that of [Li, §4.1][Li21].

Put $a=e^{-\gamma}$, $V(d)=\prod_{p\le d}(1-1/p)$, and let $\omega$ be Buchstab's function, normalized by $u\omega(u)=1$ on $[1,2]$. Define

```math
\begin{split}
   b_N(d)&=V(d)\,\omega(S/\log d)/a\quad (2\le d\le N),
                         \qquad b_N(1)=1,\\
   \mathfrak S_z(h)&=\prod_{p\le z}
                 \frac{1-(2-1_{p\mid h})/p}{(1-1/p)^2},\\
   B_N(d,e;h)&=b_N(d)b_N(e)\mathfrak S_d(h)\qquad(2\le d< e\le N).
 \end{split}                                                       \tag{1}
```

The cutoff in the singular series is the smaller of the two levels. For example, odd differences give zero, not a small negative error to be estimated in absolute value after centering.

**Theorem 1.** With $h=e-d$, write $N\mathbb E(I_d I_e)=NB_N(d,e;h)+E_N(d,e;h)$. Then

```math
\begin{split}
  \sum_{2\le d< e\le N}\frac{|E_N(d,e;h)|}{de}
      &\ll N\,\frac{\ell^3}{S},\\
  \sup_{2\le Y\le N}\left|\sum_{2\le d< e\le Y}
              \frac{B_N(d,e;h)-M_N(d)M_N(e)}{de}\right|&\ll1 .
 \end{split}                                                       \tag{2}
```

On any dyadic pair of blocks $D_1\le d<2D_1,\ D_2\le e<2D_2$ with
$N^\lambda\le D_1\le D_2\le N^\theta,\ 0<\lambda<\theta<1$ fixed, the first bound restricted to those blocks is $O_{\lambda,\theta}(N\ell^2/S^3)$. Thus the error averaged on power blocks is smaller than the natural two-point scale $N/S^2$.

This proves the **sharp weighted** [Hypothesis 4.14, (4.38)–(4.40)][Li22] asked for in [Question 4.18][Li23], including all fixed powers below $1/2$. The estimates are on exactly the indicated signed and absolute sums. We do not deduce pointwise relative precision at each shift; in particular there is no assertion about individual prime pairs. The enlargement to $e\le N$ in (2) treats the last short range of scales by bounds rather than claiming (1) is a good pointwise kernel there.

For the limiting law, put

```math
m(Y)=\sum_{d\le Y}\frac{V(d)}d,\qquad
 c_*=\lim_{Y\to\infty}(m(Y)-a\log\log Y),\qquad
 G(t)=\int_0^t\big(\omega(1/v)-a\big)\frac{dv}{v}\quad(0\le t\le1).
```

Choose independently one uniform residue $\xi_p$ modulo each prime p. On this common probability space write $I_d=1$ if $\xi_p\not\equiv d\bmod p$ for all $p\le d$, and zero otherwise. Use the same sum to define $L_D(\xi)$. The packing problem $\mathcal M_D(\xi)$ now maximizes the weight of a set of distances at most D, forbidding a pair d and e if both are congruent to $\xi_p\bmod p$ for any prime p dividing $e-d$. Define

```math
R=\lim_{D\to\infty}(L_D(\xi)-m(D)),\qquad
  B=\lim_{D\to\infty}(\mathcal M_D(\xi)-L_D(\xi)).
```

These limits exist in every finite moment norm; see [Full variance, §§3–5][E]. In particular both variables are prescribed explicitly on the same product space.

**Theorem 2.** There are couplings of n with the residue system such that, for any $D_N\to\infty,\ D_N\le N$,

```math
\sup_{D_N\le Y\le N}
 \left|(L_Y(n),\mathcal M_Y(n))-
       (m(Y)+G(\log Y/S))(1,1)-(R,R+B)\right|\longrightarrow0       \tag{3}
```

in every fixed finite moment norm. With $D_N=\lfloor S/8\rfloor$, the first coordinate of (3) has squared $L^2$ norm $O(\ell^5/S)$. In particular:

* For $Y=N^{\beta_N}$ with $\beta_N\to0,\ \beta_NS\to\infty$, the answer to [Li's Question 4.19][Li24] is R. It has mean zero and is nondegenerate and **not Gaussian**.
* For the full problem one has, in law and all joint moments,

```math
(L(n),\mathcal M(n))-a\log\log N\,(1,1)
     \ \Longrightarrow\ (R,R+B)+(c_*+G(1))(1,1).                   \tag{4}
```

This holds also for n sampled from $1\le n\le N$, defining both sums as zero at 1. Thus the possible independent common shift in [Full variance, (4)][E] is a deterministic constant.
* In [Hypothesis 4.16][Li22], the normalized variance is $o(1)$, uniformly over the entire family of cutoffs. In fact for $\sqrt{2N}\le Z\le N$ the prime sum before centering has profile $1-\log Z/S$, with a uniform maximal estimate below.

The results concern averages and limiting laws. The pointwise upper bound in [Erdős's problem][EP] is not proved. We make no priority claim.

### 2. Three elementary estimates

We use the notation and estimates of [Full variance][E] and [Rough numbers in windows][W]. For clarity, the input from the latter is a small-prime approximation in short Fourier arcs, not a bound on individual shifted pairs. First,

```math
\begin{split}
 V(z)&=a/\log z+O(1/\log^2 z),\\
 \sum_{1\le h\le x}(\mathfrak S_z(h)-1)&\ll\log(2x),\qquad
          \mathfrak S_z(h)\ll\ell\quad(1\le h\le N).               \tag{5}
 \end{split}
```

The first two estimates are [(5) and (9) there][E]. For the last, bound the product at primes through S by $1/V(S)$, then note that at most $S/\log S$ larger primes divide h and the other factors do not exceed one. We will also use that for $z'\ge z\ge3$

```math
|\mathfrak S_{z'}(h)-\mathfrak S_z(h)|
                  \ll \ell S/z\qquad(1\le h\le N,\ z\ge S).
```

Indeed the tail logarithms cost $O(\sum_{m>z}m^{-2}+\sum_{p\mid h,\,p>z}1/p)$.

We record $\omega(u)=a+O(e^{-cu})$ for $u\ge1$, with some absolute $c>0$. For each fixed large u set $z=N^{1/u}$ and let N tend to infinity. The long-interval estimate [W, §3][W] counts the z-roughs in $(N,2N]$ with density $\omega(u)/\log z+O(1/\log^2 z)$. The sieve [E, (6)][E] gives $V(z)(1+O(e^{-c u}))+O(N^{-1/2})$ with uniform constants. Multiplying by $\log z$ and taking the limit proves the assertion. This also proves convergence at zero in G.

Finally set

```math
Z_*=\exp(S/(K\ell)),\qquad Y_*=N/S^{20},\qquad
 M_N^0(d)=N^{-1}\sum_{N<m\le2N}1_{P^-(m)>d},
```

where K is an absolute constant sufficiently large that the exponential errors just discussed and in [E, (6)][E] are $O(S^{-30})$ for $d\le Z_*$. We have

```math
\sum_{d\le N}\frac{|M_N(d)-b_N(d)|+|M_N^0(d)-b_N(d)|}d
                          \ll\ell/S,\qquad
 \sum_{d\le N}\frac{b_N(d)}d\ll\ell .                              \tag{6}
```

For $d\le Z_*$ compare each density to $V(d)$ by the sieve. For $Z_*<d\le N^{3/4}$ use the long mean in [W, §3][W] with, for example, $\eta=3/4$ and a sufficiently small fixed $\epsilon$. This gives $\omega(S/\log d)/\log d+O(1/\log^2 d)$ for $M_N^0(d)$. For $N^{3/4}<d\le Y_*$ the same follows by the prime number theorem since only primes contribute and $W_d(N)=1/S$. Through $Y_*$, replacing the sampling interval by its shift costs at most $2d/N$. Above $Y_*$ both means are $O(1/S)$, by counting primes and the possible 1. These estimates, (5) and summation give (6).

### 3. Freezing only the large levels

Write $a_z(m)=1_{P^-(m)>z}$. Use $\eta=3/4,\ \nu=7/8,\ \epsilon=1/5$ in [W, Theorem 2][W], so $z_0=\exp(S^{3/4})$. Its model is $a_z^\sharp(m)=a_{z_0}(m)W_z(m)/V(z_0)$ at $z\ge z_0$. Choose B in that theorem for the squared saving $S^{-50}$; in this section the letter B in exponents refers to this fixed constant.

For a block $D\le d<2D$ of a dyadic partition, restricted to $d\le Y_*$, define a threshold $z_d$ by

```math
z_d=\begin{cases}
       d,&d\le Z_*,\\
       \min(D/S^B,N^{3/5}),&d>Z_* .
      \end{cases}
```

Thus on the second part it is a single constant, and it exceeds $z_0$ for N large. Put $J_d(n)=a_{z_d}(n-d)$. We compare in two steps. Uniformly on the block, with $r=\log(2D)$,

```math
\sum_d J_d(n)/d\ll1/r,\qquad
 \sum_d \mathbb E(J_d-I_d)/d
                \ll 1_{2D>Z_*}\,\ell/r^2.                         \tag{7}
```

For the first estimate all thresholds are at least $D^{1/(2C_0)}$ for D sufficiently large, with $C_0$ as in [E, (6)][E]. Apply that sieve to the entire interval of d. For the second estimate, if the cap $N^{3/5}$ is active then the indicators coincide: $n-d> d$ on our range for N large and the only survivors are primes. Otherwise take an omitted least prime $D/S^B<p\le d$ and write $n-d=pj$. Then j ranges through $\asymp N/p$ integers and has no prime factor below p. Here $p\le2N^{3/5} S^B$ and $\log p\asymp r$, so the sieve through $\min(p^{1/2},(N/p)^{1/(2C_0)})$ bounds the probability by $O(1/(pr))$. The reciprocal sum of p on the indicated range is $O(\ell/r)$ by Mertens' theorem. This proves (7).

On a pair of blocks write $r_i=\log(2D_i)$, $D_1\le D_2$, and $u_i=1_{2D_i>Z_*}$. By (7) and positivity, replacing the actual pair by $\mathbb E(J_d J_e)$ costs, in the sum of absolute errors with weight $1/(de)$, at most

```math
O\left(\frac{\ell}{r_1r_2}
                         \left(\frac{u_1}{r_1}+\frac{u_2}{r_2}\right)\right).
                                                                      \tag{8}
```

In particular the change of one threshold has been charged together with the full saving for the other slot; summing the single-threshold error against a bare harmonic series would not suffice.

### 4. The Fourier comparison and the two-point model

Put $J'_d=J_d$ for $d\le Z_*$, and $J'_d(n)=a_{z_d}^\sharp(n-d)$ otherwise. The small threshold in the first case need not be a constant on its block. We claim on every dyadic pair as above that

```math
\sum_{d<e}\frac{|\mathbb E(J_d J_e-J'_d J'_e)|}{de}
                                                   \ll S^{-18}.    \tag{9}
```

Split each block into its small and large parts. If both are small there is nothing to do. Otherwise $e>Z_*$ and we take $H=\min(D_2,N^{7/10})$. It satisfies [W, (1)][W]. Each large slot has $z_d$ or $z_e$ at most $H/S^B$, since for $H=N^{7/10}$ the cap suffices.

Replace the large slots one at a time, first e and then d if necessary. In each difference the replaced factor, as a function of $m=n-e$ or $m=n-d$, is $a_z-a_z^\sharp$ for a **fixed** z. The sampling range for m can be changed to $(N,2N]$ at cost $O(Y_*/N)$ per pair, since both factors are bounded throughout the relevant range. Fix d and run e through its allowed set. The other factor is then a fixed function of $m\pm(e-d)$: for replacement of e it is $a_{z_d}$, and for replacement of d it is $a_{z_e}^\sharp$ with $z_e$ constant. These functions can be restricted to $[N/2,3N]$; they have squared norms $O(N)$ in counting measure.

For this fixed d the shifts are distinct in an interval of length at most $2D_2$. Cover it by $O(1+D_2/H)$ intervals of length at most H. In each, absorb a fixed translation into the other factor and use [W, (4)][W]. Cauchy's inequality and $H\le D_2$ bound the sum over e of the absolute differences after the endpoint change by $O(D_2 S^{-25})$. The factors $1/e$ and $\sum_d 1/d$ now prove (9).

We compute the new pair mean. At a small slot use exactly the cutoff d, and at a large slot use the cutoff $z_0$ with the extra multiplier $W_{z_d}(n-d)/V(z_0)$. Call these indicator cutoffs $w_d,w_e$; they are both at most $Z_*$. By [E, (6)][E] their joint probability is

```math
V(w_d)V(w_e)\mathfrak S_{\min(w_d,w_e)}(e-d)
                     +O(S^{-30}).
```

Indeed at a shared prime it is one or two classes that are forbidden according as the prime does or does not divide the gap. The singular series here may be replaced by $\mathfrak S_d(e-d)$ with $O(S^{-30})$ error by (5): either the minimum is d or both levels being compared are at least $z_0$.

At each large slot we have uniformly in n

```math
W_{z_d}(n-d)=b_N(d)+O(\ell/r_1^2)                           \tag{10}
```

and similarly for e. When the cap is inactive, use $0\le\log(d/z_d)\ll\ell$, $\log(n-d)=S+O(1)$, and $|\omega'(u)|\le2/u$. Indeed the derivative of $\omega(s/r)/r$ in r is $O(1/r^2)$ for $s/r\ge1$; this avoids losing a factor $S/r$ at the smaller levels. Use (5) for the Mertens factor. When the cap is active both Buchstab expressions are reciprocal logarithms of the sampling argument. For a small slot $b_N(d)=V(d)+O(S^{-30})$. All the constants and multipliers after dividing by $V(z_0)$ at large slots are bounded. Expanding each large multiplier about $b_N(d)/V(z_0)$, and bounding errors by the same nonnegative joint indicator probability, gives

```math
|\mathbb E(J'_dJ'_e)-B_N(d,e;e-d)|
    \ll S^{-25}+
       \frac{\ell\,\mathfrak S_d(e-d)}{r_1r_2}
             \left(\frac{u_1}{r_1}+\frac{u_2}{r_2}\right).          \tag{11}
```

This computation includes the case $d\le Z_*<e$ with $d>z_0$; there the smaller **indicator** cutoff may be $z_0$, not d.

On the block the sum of $\mathfrak S_d(e-d)/(de)$ is $O(1)$, by the partial-sum estimate (5) over e for each d. Thus (11) costs at most (8) plus $O(S^{-25})$ on the block. Together with (7)–(9) this proves the stated power-block estimate, in fact with just one factor $\ell$ in place of $\ell^2$. For the total, use

```math
\sum_D 1/\log(2D)\ll\ell,\qquad
              \sum_{2D>Z_*}1/\log^2(2D)\ll\ell/S
```

over the dyadic partition through N. The result is $O(\ell^3/S)$ after normalization. Pairs with $e>Y_*$ contribute $O(\ell^3/S)$ too. Indeed pointwise the actual weight in this tail is $O(\ell/S)$ and the full actual weight $O(\ell)$, by [E, (7)][E] on dyadic intervals. For the model use $b_N(e)\ll 1/S$, (6) and the pointwise singular-series bound in (5). This proves the first part of (2).

### 5. Signed sums and maximal variance

For any collection of disjoint consecutive intervals $\mathcal I$ of distances in $(D,N]$, $D\ge1$, the preceding comparison yields

```math
\sum_{I\in\mathcal I}\mathbb E
       \left|\sum_{d\in I}\frac{I_d(n)-M_N(d)}d\right|^2
                \ll\frac{\log(2D)}D+\frac{\ell^3}{S}.             \tag{12}
```

The diagonal is at most $1/D$. For the off-diagonal, use the first estimate of (2) with absolute errors. By (5) and (6) both b factors as well as both mean factors can be replaced by $M_N^0$ at total weighted absolute cost $O(\ell^3/S)$. The remaining expression has kernel

```math
M_N^0(d)M_N^0(e)(\mathfrak S_d(e-d)-1).
```

Sum in e to the end of the interval containing d, with the decreasing weight $M_N^0(e)/e$. From (5) and summation by parts the inner sum against this weight is $O(\log(2d)/d)$, by integrating $\log(2x)/(d+x)^2$ or by a dyadic split in $e-d$. Summation in d gives the first term in (12). The same calculation without the diagonal or the $E_N$ terms, at $D=1$, proves the signed estimate of (2). This completes Theorem 1.

We need a maximum over the upper endpoint in (12). Set $D=\lfloor S/8\rfloor$. Then

```math
\mathbb E\sup_{D\le Y\le N}
       \left|\sum_{D<d\le Y}\frac{I_d(n)-M_N(d)}d\right|^2
                                              \ll \frac{\ell^5}S . \tag{13}
```

Partition the range using endpoints $D(1+1/S)^j$ up to N, with one last partial interval. There are $O(S^2)$ intervals, each of harmonic weight $O(1/S)$ by the starting value of D. Thus it suffices to take maxima at the endpoints. Pad the list with empty intervals to a power of two. Each initial segment uses at most one dyadic group per level, so its squared sum is at most the number of levels times the sum of the squared sums of **all** the dyadic groups. Apply (12) on each level separately. There are $O(\ell)$ levels, proving (13). This argument uses no independence of the successive blocks.

### 6. The path limit

The deterministic drift is particularly simple. Uniformly for $1\le Y\le N$,

```math
\sum_{d\le Y}\frac{M_N(d)-V(d)}d
                 =G(\log Y/S)+O(\ell/S).                          \tag{14}
```

By (6) replace $M_N$ by $b_N$. Up to $Z_*$ both the correction to V and the matching integral are negligible by the exponential decay in §2. Above it the Mertens error contributes $O(1/\log Z_*)=O(\ell/S)$. Replace the remaining sum by the integral of

```math
\frac{\omega(S/\log x)-a}{x\log x}.
```

The error is $O(1/Z_*)$ by the derivative bound in §4, and substitution $v=(\log x)/S$ gives (14).

For the coupling, the product $Q=\prod_{p\le D}p$ is at most $N^{1/4}$ for N large by the prime number theorem. The law of $n\bmod Q$ is within $Q/N$ in total variation of the uniform law. Couple to $\xi$ by matching the common mass on these residue classes and sampling the remaining primes independently. Thus all terms through D, and the full finite packing through D, agree with the residue model except on an event of probability at most $N^{-3/4}$. Their sizes through D are bounded by $O(\log(2D))$ even trivially.

In the residue model the analogue of (12) has no $\ell^3/S$ term and works with any finite upper endpoint: the pair probabilities are exactly $V(d)V(e)\mathfrak S_d(e-d)$ by independence, and the proof of (5) is uniform for arbitrarily large arguments. In particular

```math
\mathbb E|R-(L_D(\xi)-m(D))|^2\ll\log(2D)/D.                 \tag{15}
```

Together (13)–(15), the coupling and $G(\log D/S)=O(S^{-30})$ give the claimed first-coordinate rate in (3).

For packing, write $B_Y(n)=\mathcal M_Y(n)-L_Y(n)$. By [E, §5][E] it is nondecreasing and

```math
\mathbb E[\,\mathcal M(n)-L(n)-B_D(n)\,]
           +\mathbb E[\,B-B_D(\xi)\,]\ll \frac{\log\log D}{\log D} . \tag{16}
```

For the moving D here, the proof of [(14) there][E] applies directly: the costs are $O(1/\log D)$ from small-prime charges, $O(\sum_{d>D}\log\log d/(d\log^2 d))$ from the relaxed minus true sieve through $N^{4/5}$, and $O(1/S)$ in the remaining prime range. In the residue model the middle estimate uses the Euler products without an upper limit. This proves uniform convergence in probability of the optimization excess to B. It holds in every finite moment norm since both the full excess and B are bounded in each such norm uniformly in N, by [E, Theorems 1–2][E].

For the first coordinate, the bound $O(\ell^5/S)$ on the squared norm also implies convergence in every finite moment norm: the supremum with $L_D(\xi)-m(D)$ in place of R is $O(\ell)$ pointwise by [E, (7)][E] and the corresponding bound for finite residue systems. The latter bound follows by the Chinese remainder theorem, applied to a positive translate. Now use convergence of the residue sum to R in every finite moment norm.

To lower the starting point below D to any $D_N\to\infty$, in the independent model take the maximum of the centered partial sums on each dyadic shell $w<d\le2w$. The same dyadic-group argument as for (13), now on individual terms using the independent version of (12), gives squared norm $O(\log^3(2w)/w)$. The sum of the norms on successive dyadic shells starting at $D_N$ tends to zero. Convergence in higher norms follows as well: on each such shell the maximum is bounded pointwise by a constant, so the interpolated bounds are still summable and their tails go to zero for each fixed moment. Monotonicity suffices for the corresponding claim about the excess. Use the coupling through D again; the deterministic drift throughout this initial range tends to zero. This proves (3).

### 7. Consequences

For the subpower cutoff in Question 4.19, $G(\beta_N)\to0$. The variable R is centered by construction and has positive variance by [E, §8][E]. Moreover $\|R\|_k\ll\log(2+k)$ for $k\ge2$ by summing the independent version of [E, (10)][E] on successive squaring shells. This excludes a nonconstant Gaussian, whose norms grow as $\sqrt k$.

Taking $Y=N$, the only possible contribution to L past N is $1/(n-1)$ from $n-d=1$; for the excess use (16). As $m(N)=a\log\log N+c_*+o(1)$, this proves (4). For uniform sampling up to N, split into a fixed number of the largest dyadic pieces and a remainder of arbitrarily small relative size. On each fixed piece the centers differ by $o(1)$ and rounding affects a vanishing proportion, so the same weak limit holds. The moment bounds for the whole initial interval in [E, §7][E] give convergence of all moments.

Finally take $\sqrt{2N}\le Z\le N$. The exact identity [Li, (4.37)][Li21] gives

```math
\sum_{\substack{n/2<p<n-Z\\p\ {\rm prime}}}\frac1{n-p}
     = L(n)-L_Z(n)-\frac{1_{Z<n-1}}{n-1}.
```

Since $\omega(1/v)=v$ for $1/2\le v\le1$, the difference between the deterministic profiles at N and Z equals

```math
m(N)-m(Z)+G(1)-G(\log Z/S)
                        =1-\log Z/S+O(1/S).
```

Subtract the first coordinates in (3) and use the quantitative form already proved. The squared norm of the supremum over Z of the difference of this prime sum from $1-\log Z/S$ is $O(\ell^5/S)$. Subtracting the expectations instead changes the bound by at most an absolute factor. This proves the assertion concerning Hypothesis 4.16 and completes Theorem 2. $\square$

[E]: full-variance-and-the-price-of-packing.md
[W]: rough-numbers-at-their-own-threshold.md
[EP]: https://www.erdosproblems.com/1210
[Li21]: https://arxiv.org/pdf/2606.17955v2#page=21
[Li22]: https://arxiv.org/pdf/2606.17955v2#page=22
[Li23]: https://arxiv.org/pdf/2606.17955v2#page=23
[Li24]: https://arxiv.org/pdf/2606.17955v2#page=24
