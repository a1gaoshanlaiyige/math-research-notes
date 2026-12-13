# Full variance and the price of packing
## A shifted pairwise-coprime problem of Erdős

> **导读**　在 $n$ 左边挑一批两两互素的数，让到 $n$ 的距离倒数和尽量大。Li 给出的直接选法与最优值有相同的主项。本文证明两者去掉主项后的各阶矩一致有界，包括 Li 在 (4.3) 提出的全方差界；两者之差还有极限分布，其大值概率在取三次对数后能读到素数倒数和常数。最后把联合波动拆成局部剩余类部分和一个独立的公共平移。没有得到 Erdős 第 1210 问要求的逐点上界。本文为研究稿，未经同行评议。

### 1. Results

For an integer $n\ge2$ write

```math
\mathcal M(n)=\max_{\substack{A\subset\{1,\ldots,n-1\}\\
                 a,b\in A,\ a\ne b\ \Rightarrow\ (a,b)=1}}
                   \sum_{a\in A}\frac1{n-a},\qquad
 L(n)=\sum_{\substack{1\le d<n\\ P^-(n-d)>d}}\frac1d ,
```

where $P^-$ denotes the least prime divisor and $P^-(1)=\infty$. The second sum packs a feasible set into the first: a common prime factor would divide the difference of two distances, smaller than the larger of them. Call $L$ the self-rough sum, following [Li][Li]. The letters M and L with a subscript D will indicate restriction to $1\le d\le D$, including in the maximization.

[Erdős's question][EP] asks for a pointwise upper bound by $\sum_{p<n}1/p+O(1)$. Li proved the average and normal order $a\log\log n$ of the optimum, with $a=e^{-\gamma}$, and a bounded variance estimate for a particular truncation of L. Here $\gamma$ denotes Euler's constant and p always denotes a prime. We prove the **untruncated** variance estimate proposed in [Li, (4.3)][Li10] and discussed in [Remark 4.10][Li20]. The pointwise question is not answered. These are research results, with no priority claim.

**Theorem 1 (all moments).** Take $N\ge3$ integral, n uniform on $N<n\le 2N$, and use probability norms. For every real $k\ge1$,

```math
\|L(n)-a\log\log N\|_k
 +\|\mathcal M(n)-a\log\log N\|_k\ll\log(2+k),                 \tag{1}
```

with an absolute constant. The covariance matrix of $(L(n),\mathcal M(n))$ has both eigenvalues bounded away from zero and infinity as $N\to\infty$. In particular (1) at $k=2$ has the right order, with or without centering at the actual means.

There is a local consequence. Fix

```math
\frac1{2-a}< b\le1.
```

In **every** consecutive interval of at least $\exp((\log N)^b)$ integers in $(N,2N]$, except for a proportion at most $\exp(-(\log N)^c)$, one has

```math
\mathcal M(n)\le (1-\delta)\log\log n         \tag{2}
```

for suitable $c,\delta>0$ depending only on b, for N large enough.

**Theorem 2 (the cost of optimization).** There is a nonnegative random variable B such that $\mathcal M(n)-L(n)$ converges to B in distribution and in all moments. Its tail satisfies

```math
\log\log\log \frac1{\Pr(B>y)}=y-B_1+o(1)\qquad(y\to\infty),
      \qquad B_1=\lim_{x\to\infty}
              \left(\sum_{p\le x}\frac1p-\log\log x\right).      \tag{3}
```

The law in (3) is taken **after** the sample-size limit. There is no uniform claim here for thresholds growing with N.

In fact the centered pair has a universal local component: for a random variable R on the same probability space as B, every subsequential limiting law of

```math
(L(n),\mathcal M(n))-a\log\log N\,(1,1)
```

has the form

```math
(R,R+B)+(Z,Z),                              \tag{4}
```

where Z is independent of $(R,B)$ and may depend on the subsequence. We do not assert that Z is constant or has a unique law. The convergence to B and the description (4) hold also on $1\le n\le N$, with both sums put equal to zero at 1.

The proof of the variance bound uses a different cutoff for **each** shell $D<d\le D^2$. What matters for the sieve error on this shell is $(\log N)/\log D$, not its value at a single common endpoint. The errors decrease geometrically or faster in the number of shells from the endpoint. The shells at which the sieve is too short cost only a bounded amount pointwise. To compare the two sums more precisely, a monotone truncation gives a random limit on independent residues. Its far tail in the distance variable has an exponential estimate from conditioning on the small primes.

### 2. Two elementary sieves

Write $V(z)=\prod_{p\le z}(1-1/p)$, including the empty product. We use the classical Mertens estimates

```math
\sum_{p\le z}1/p=\log\log z+B_1+O(1/\log z),\qquad
 V(z)=a/\log z+O(1/\log^2 z)                                   \tag{5}
```

for $z\ge3$; see [Villarino, Theorem 2, (1.3.1)–(1.3.3) and footnote 2][Mer]. Constants below are absolute unless indicated.

**Long sampling.** Let each prime $p\le z$, $z\ge2$, forbid at most two residue classes, the proportion forbidden being $g(p)$. For n sampled from any Y consecutive integers, suppose $\log Y/\log z=u\ge C_0$. The probability of avoiding them all is

```math
\left(1+O(e^{-c_0u})\right)\prod_{p\le z}(1-g(p))
                                +O(Y^{-1/2}).                     \tag{6}
```

Here and below $C_0$ can be taken sufficiently large and $c_0>0$ sufficiently small.

Here are details to make the level and shell uniformity explicit. A completely forbidden prime makes the assertion immediate. Otherwise $g(p)\le2/3$. Put primes into boxes $z^{2^{-i-1}}<p\le z^{2^{-i}}$ for $i\ge0$, omitting empty boxes. Each has $\sum g(p)\ll1$ by (5). In box i apply inclusion-exclusion through the even order $K_i=2\lfloor u/100\rfloor+2i$, calling the result U on this box and its last term W. The box avoidance indicator I satisfies $0\le I\le U$, $U-I\le W$. Hence the total indicator lies between

```math
\prod_i U_i-\sum_i W_i\prod_{j\ne i}U_j
                 \quad\text{and}\quad\prod_i U_i.
```

For independent uniform residues on the primes the expectation of $W_i$ is at most $C^{K_i}/K_i!$, and each box avoidance probability is bounded below by an absolute constant. Thus both bounds have the advertised relative accuracy in that model. On multiplying out, the moduli r are squarefree with
$\log r\le\log z\sum_i2^{-i}K_i\le(\log Y)/5$ for u large. The modulus r has error at most $2^{\omega(r)}/Y\le r/Y$ by counting residue classes, with $\omega(r)$ the number of prime factors. Its multiplicity is at most one plus the number of boxes, $O(\log Y)$. Summation proves (6).

**Short sampling.** The number of members of any pairwise coprime family in an arbitrary interval of w consecutive positive integers is at most

```math
\frac{2w}{\log w}
                    +O\left(\frac{w\log\log w}{\log^2 w}\right)
                    \qquad(w\ge 4).                              \tag{7}
```

We include the estimate since the constant enters (2). Remove at most z members divisible by some prime through $z=\sqrt w/\log^4 w$, and assume w large enough. Sieve the remaining interval, writing
$G=\sum_{r\le z}\mu^2(r)/\varphi(r)$, with $\mu$ the Möbius function and $\varphi$ Euler's totient. Define real weights on squarefree indices by

```math
\lambda_d/d=\sum_{d\mid r,\ r\le z}
                   \frac{\mu(r/d)\mu(r)}{G\varphi(r)} .
```

Then $\lambda_1=1$, $|\lambda_d|\le d/\varphi(d)\ll\log z$ by (5), and

```math
\sum_{d,e\le z}\frac{\lambda_d\lambda_e}{[d,e]}
        =\sum_{r\le z}\varphi(r)
              \left(\sum_{r\mid d,\ d\le z}\lambda_d/d\right)^2=1/G ,
```

where $[d,e]$ is the least common multiple. Indeed expand $(d,e)$ as a totient sum and use Möbius inversion. Summing the square of $\sum_{d\mid m,\ d\le z}\lambda_d$ over m in the interval bounds the survivors by $w/G+O(z^2\log^2 z)$. One has $G\ge\sum_{m\le z}1/m$ by grouping m by its radical and bounding with the unrestricted sum at each radical. This gives (7).

In particular the total weight of all chosen distances in $D<d\le D^2$ is $O(1)$ pointwise, by partial summation or dyadic subdivision. The same holds if we merely require $n-d$ free of prime divisors through $d/(2\log d)$: on $w<d\le2w$, use (6) up to $w^{1/(2C_0)}$, which suffices for $O(w/\log w)$. The latter argument also works for arbitrary translates or subsets of those distance intervals when applying the upper bound for the whole translated interval, and for fixed residues on each prime, by the Chinese remainder theorem.

### 3. The variance of one shell

Consider a random system of independent uniform residues $\xi_p\bmod p$, one for each prime. Use

```math
I_d(z)=1_{\{\xi_p\not\equiv d\bmod p\text{ for all }p\le z\}}.
```

The corresponding integer model means putting $\xi_p=n\bmod p$. On a shell $D<d\le D'\le D^2$, where $D$ exceeds a fixed absolute constant, let $z_d=d$ for the exact cutoff, or $z_d=d/(2\log d)$ for the relaxed cutoff. In either case $z_d$ increases. Put $r=\log D$ and

```math
S(D,D')=\sum_{D<d\le D'}\frac{I_d(z_d)-V(z_d)}d.
```

The pointwise bound $|S|\ll1$ follows from §2. We claim that

```math
\begin{array}{ll}
   \mathbb E S^2\ll e^{-c r}
               &\text{on independent residues},\\
   \mathbb E S^2\ll e^{-c r}+\exp(-c\log Y/r)
               &\text{over any Y consecutive integers},\quad D'\le Y .
 \end{array}                                                     \tag{8}
```

Indeed in the independent model the same-distance contribution is $O(1/D)$; for $d<e$ one has

```math
\mathbb E I_d(z_d)I_e(z_e)=V(z_d)V(z_e)\mathfrak S_{z_d}(e-d),
 \qquad
 \mathfrak S_z(h)=\prod_{p\le z}
         \frac{1-(2-1_{p\mid h})/p}{(1-1/p)^2}.
```

The essential cancellation is

```math
\sum_{1\le h\le x}(\mathfrak S_z(h)-1)
                               \ll \log(2x)\qquad(x\ge1,\ z\ge2). \tag{9}
```

To check it, $\mathfrak S_z$ vanishes for odd h and on even h equals

```math
2C_z\sum_{m\mid h}b_z(m),\quad
   C_z=\prod_{2<p\le z}\frac{p(p-2)}{(p-1)^2},
   \qquad b_z(m)=\prod_{p\mid m}\frac1{p-2}
```

on squarefree indices with all primes in $(2,z]$, and $b_z=0$ off those indices. We have $C_z\sum_m b_z(m)/m=1$ by Euler products, and $\sum_{m\le x} b_z(m)\ll\log(2x)$ by (5). Counting multiples of $2m$, the rounding error and the omitted tail $x\sum_{m>x} b_z(m)/m$ are both $O(\log(2x))$, proving (9). For each fixed d sum in e by parts with decreasing weight $V(z_e)/e$. The inner difference costs $O(r/d)$, and summing with $V(z_d)/d$ proves the first estimate in (8).

For integers put $s=\log Y$. When $s<2C_0r$ the second estimate follows just from the pointwise bound with a larger absolute constant. Otherwise apply (6) to each single and each pair, using $z\le D^2$. The total relative-error contribution is $O(\exp(-c s/r))$, since the corresponding **nonnegative** uncentered sums of model probabilities are bounded by the pointwise bound and $\sum V(z_d)/d\ll1$. The additive errors cost $O(r^2 Y^{-1/2})$, absorbed by (8). This proves the claim.

For $k\ge2$, (8) and the sup norm give

```math
\|S(D,D')\|_k\ll e^{-c r/k}
                      +\exp(-c\log Y/(rk)),                       \tag{10}
```

without the second term in the independent model. Take $r=r_0 2^j,\ j\ge0$, with $r_0$ fixed and large. In summing shells up to Y, either exponential contributes $O(\log(2+k))$: for the second one read the shells backwards. This is why an estimate only on the sum of *all* the distances beyond a single moving truncation is unnecessary. In the independent model any fixed k has a convergent series of norms, including arbitrary final partial shells.

### 4. Centering, and passing from L to the maximum

Write $m(T)=\sum_{d\le T}V(d)/d$. By (5),

```math
m(T)=a\log\log T+c_*+O(1/\log T).
```

The relaxed cutoff has the same expansion with a possibly different constant and $O(\log\log T/\log T)$ error, ignoring a fixed initial range. Thus both sums of indicators through $Y\le N$, over any window of Y consecutive n in $(N,2N]$, have distance $O(\log(2+k))$ in k-norm from $a\log\log Y$ for $Y\ge3$. This follows by (10) and the triangle inequality; use monotonicity of norms for $k<2$.

The true maximum through Y is between the exact and relaxed sums, up to a bounded error. For the upper bound charge each selected d not satisfying the relaxed condition to a prime $p\mid n-d$ with $p\le d/(2\log d)$. Such primes are all distinct and cost at most $1/(2p\log p)$ apiece, a convergent sum. For $d>D$ alone these charges total $O(1/\log D)$: primes through $\sqrt D$ cost $O(1/\sqrt D)$, and for larger primes sum by parts using (5). This is the bounded-cost comparison in [Li][Li], with its tail recorded. Consequently

```math
\|L_Y(n)-a\log\log Y\|_k+
 \|\mathcal M_Y(n)-a\log\log Y\|_k\ll\log(2+k) .
```

The rest of either sum raises its value by at most

```math
2\log\left(\frac{\log(2N)}{\log Y}\right)+O(1)       \tag{11}
```

by partial summation of (7): the number of chosen distances through w is bounded by (7) since the corresponding members are in an interval of length w. This proves (1) at $Y=N$. It also gives (2): for $Y\ge\exp((\log N)^b)$, the upper center including (11) is at most

```math
(2-(2-a)b)\log\log N+O(1).
```

The coefficient is strictly less than one. Take $k=\lfloor(\log N)^c\rfloor$ with c sufficiently small depending on b, apply Markov's inequality to the centered truncated maximum with threshold three times its k-norm, and absorb the constants. This proves the upper bounds of Theorem 1.

### 5. A monotone local observable

For fixed D, the pair $(L_D,\mathcal M_D)$, for $n>D$, depends only on the residues $\xi_p$ for $p\le D$. Indeed d and e are incompatible exactly when for some prime $p\mid d-e$ both are equal to $\xi_p\bmod p$. This rule also defines the model optimum on independent residues. Set

```math
B_D=\mathcal M_D-L_D .
```

These variables are nonnegative and nondecreasing in D for **every** residue system. A newly included distance that qualifies for L is compatible with every previous one and adds its full weight to both sums; otherwise it adds nothing to L. Also

```math
0\le B_D\le\sum_{p\le D}\frac1p.                    \tag{12}
```

In fact each selected d not qualifying for L has a prime witness $p\le d$ with $d\equiv\xi_p\bmod p$. No two selected distances can use the same witness. This also gives the following increment bound. For $D'>D$ subtract both L sums, and bound the part of the larger optimum through D by $\mathcal M_D$. After paying the small-prime charges of §4, the result for D large is

```math
B_{D'}-B_D\le\frac C{\log D}
          +\sum_{D<d\le D'}\frac{I_d(d/(2\log d))-I_d(d)}d .       \tag{13}
```

For integer realizations we take $D'\le n-1$.

On independent residues the expected sum in (13), even with infinite endpoint, is $O(\log\log D/\log D)$ by (5). Thus $B=\lim B_D$ is finite almost surely. In fact $B_D$ is bounded in every fixed moment by the two independent-residue shell estimates and the same comparison as in §4. The convergence holds in every finite moment norm by domination. Also

```math
R=\lim_{D\to\infty}\big(L_D-m(D)\big)
```

exists in each such norm by (10).

We check the tail of (13) for the finite integer sample. For $D<d\le N^{4/5}$, sum over the possible least prime $d/(2\log d)<p\le d$. The probability of this event for a specified p is $O(1/(p\log d))$. Indeed write $n-d=pm$; m lies in an interval of $\asymp N/p$ integers, free of prime divisors below p. Use (6) up to $\min(d^{1/4},(N/p)^{1/(2C_0)})$, whose logarithm is $\gg\log d$, then (5). For $d>N^{4/5}$ the condition forces $n-d$ to be a prime, since its least prime exceeds $\sqrt{2N}$ and is finite. This prime is at most d, so $d\ge n/2$ and the total weight in that range is $O(1/\log N)$ pointwise. Therefore

```math
\limsup_{N\to\infty}
   \mathbb E_{N<n\le2N}
          [\,\mathcal M(n)-L(n)-B_D(n)\,]
                          \ll\frac{\log\log D}{\log D}.           \tag{14}
```

Fixed D converges to the independent-residue model by the Chinese remainder theorem. Thus (14) proves the asserted weak convergence, and (1) yields convergence of all moments by uniform integrability.

### 6. Three logarithms of the upper tail

For independent residues we improve (13) at large D. Work first in a single shell $D<d\le D^2$, $r=\log D$. Expose all residues at primes $p\le\sqrt D$. Let T be the remaining distances in the shell, those surviving the exposed primes. Uniformly over this exposure,
$\sum_{d\in T}1/d\ll1$, by (6) applied to d on ordinary dyadic pieces with a cutoff $D^{1/(2C_0)}$. The indicator difference in (13) requires $d\in T$ and some
$d/(2\log d)<p\le d$ with $\xi_p\equiv d\bmod p$. All such p exceed $\sqrt D$. The shell sum is therefore at most $\sum_p Y_p$, where

```math
Y_p=\sum_{\substack{d\in T,\ d/(2\log d)<p\le d\\
                             d\equiv\xi_p\pmod p}}\frac1d .
```

Conditionally these are independent nonnegative variables, with

```math
\sum_p \mathbb E(Y_p\mid\text{exposure})\ll\frac{\log r}r,
       \qquad 0\le Y_p\le C r^2/D .
```

The first bound uses (5) on the indicated p-range for each d. For the second, $p\gg D/r$ and the reciprocal sum in a single class from p through $D^2$ is $O(r/p)$. If $b_0=C r^2/D$, convexity gives $e^{Y_p/b_0}\le1+(e-1)Y_p/b_0$. Multiplying expectations and applying Markov gives

```math
\Pr\left(\sum_pY_p>C'\log r/r\right)\le\exp(-D^{1/2})
```

for a sufficiently large absolute $C'$ and D sufficiently large, uniformly in the exposure. Start the shells at D and iterate squaring. A union bound, without independence between shells, and (13) now give

```math
\Pr\left(B-B_D>C''\frac{\log\log D}{\log D}\right)
                        \le 2\exp(-D^{1/2}).                     \tag{15}
```

On the other hand, on the event

```math
\mathcal E_0(D):\quad \xi_p=0\quad(p\le D)
```

one has $L_D=1$ and the feasible distances 1 and all primes through D attain equality in (12). The event has probability $\prod_{p\le D}p^{-1}\ge\exp(-D\log D)$.

For y large take
$D_\pm=\lfloor\exp(\exp(y-B_1\pm1/y))\rfloor$.
By (5) the sum in (12) is greater than y at $D_+$, and less than y by more than the tolerance in (15) at $D_-$. Hence

```math
\exp(-D_+\log D_+)\le\Pr(B>y)\le2\exp(-D_-^{1/2}).
```

Three logarithms prove (3).

### 7. The common shift in the two sums

Put $T_N=L(n)-a\log\log N$. By (1) and compactness of the countable product of finite residue spaces, we can take a subsequential joint limit $(T,\xi)$ of $T_N$ and $(n\bmod p)_p$, starting from any subsequence on which the centered pair has a limit. The residues have the product law. With $R_D=L_D-m(D)$, (14) implies that the limiting centered pair is distributed as $(T,T+B(\xi))$.

We show $T-R(\xi)$ independent of $\xi$. For fixed D, compare $L(n+1)-L_D(n+1)$ with $L(n)-L_D(n)$ by matching the same integer $n-d$, hence replacing d by $d+1$. The boundary term at D and the total change of weights are $O(1/D)$. A change of the indicator requires $P^-(n-d)=d+1$, so in particular $n\equiv d\bmod(d+1)$. The dyadic sample therefore satisfies

```math
\mathbb E\,\big|(L-L_D)(n+1)-(L-L_D)(n)\big|
                \ll 1/D+(\log N)/N .                            \tag{16}
```

There is no need for independence between different d here.

Test $T_N-R_D(n)$ by a bounded Lipschitz function and the residues by any bounded function on a finite list of primes. Shifting n by one changes the full sample average by $O(1/N)$ for bounded tests, using the same centering. By (16) the first test can be kept unchanged at cost $O(1/D+(\log N)/N)$ with a constant depending on the tests. Pass to the joint limit, then $D\to\infty$ by convergence of $R_D$. Thus the joint law of $T-R(\xi)$ and the finite residues is invariant under adding one to just the residues. This acts transitively on every finite product by the Chinese remainder theorem, proving independence and (4).

For sampling on $1\le n\le N$, the same bounded-moment estimate holds about $a\log\log N$ for each fixed k. Split into dyadic pieces down to $\sqrt N$, where the centers differ by $O(1)$, and use (7) and partial summation for the rest, at cost $O(N^{-1/2}(1+\log\log N)^k)$ in the kth moment. Rounding the dyadic endpoints changes at most $O(\log N)$ points. The weak convergence to B follows by taking a fixed number of dyadic pieces and then increasing that number, and moments follow as before. The argument for (16) works on the whole sample with $n\le D$ discarded at fixed D. This proves the final assertion of Theorem 2.

### 8. No affine degeneracy

We finish with the lower bound in Theorem 1. By (4) it suffices to show that the covariance of $(R,R+B)$ is positive definite. Indeed any subsequence along which the lower bound failed would have a further subsequence of convergent laws and convergent covariance matrices by (1). The independent common shift in (4) only adds a positive semidefinite matrix.

For $j=0,1$ condition on
$\mathcal E_j(D)=\{\xi_p\equiv j\bmod p\ \text{for all }p\le D\}$
and denote these expectations by $\mathbb E_j$. We record three estimates:

```math
\begin{split}
       \mathbb E_0(R-R_D)&=O(1),\\
       (\mathbb E_1-\mathbb E_0)(R-R_D)&=o(1),\\
       \mathbb E_j(B-B_D)&=o(1).                                 \tag{17}
 \end{split}
```

All expectations under a fixed positive-probability conditioning can be taken as limits of the finite sums.

For the first two, write $A_j(d)=1_{\{(d-j,\prod_{p\le D}p)=1\}}$. For $d>D$ the conditional expectation of $I_d(d)$ is $A_j(d)V(d)/V(D)$. Through $D^{C_0+1}$, the sums of the conditional probabilities weighted by $1/d$ are $O(1)$, by (6) on ordinary dyadic pieces using only primes through $D^{1/(2C_0)}$; the same holds for the unconditioned probabilities by (5). For $x\ge D^{C_0}$, (6) gives

```math
\left|\sum_{d\le x}(A_0(d)-V(D))\right|
      \ll x V(D)\exp(-c\log x/\log D)+\sqrt x .
```

On each dyadic piece $x<d\le2x$ this bounds the weighted difference, by partial summation with $V(d)/(dV(D))$, by

```math
O\left(\frac{\exp(-c\log x/\log D)}{\log x}
                      +\frac{\log D}{\sqrt x\log x}\right).
```

These estimates sum to $O(1)$, proving the first line. For the second, $A_1(d)=A_0(d-1)$, so the difference of the tails weighted by $V(d)/(dV(D))$ is $O(1/D)$ by monotonicity of these weights.

For the last line of (17), charge all selected new distances admitting a witness $p\le D$ at most $\pi(D)/D$ in total. Those with a witness $p\le d/(2\log d)$ cost $O(1/\log D)$ as in §4. All remaining selected nonqualifiers must have $A_j(d)=1$, and at least one witness

```math
\max(D,d/(2\log d))<p\le d .
```

Writing $z=\max(D,d/(2\log d))$, the conditional probability of having no smaller or equal witness through z and at least one in that range is at most

```math
A_j(d)\frac{V(z)}{V(D)}
                          \sum_{z<p\le d}\frac1p .
```

The contribution on a shell $T<d\le T^2,\ T\ge D$ is $O(\log\log T/\log T)$: for $A_j$ the count in $w<d\le2w,\ w\ge D$ is $O(w/\log D)$ by (6) with cutoff $D^{1/(2C_0)}$; use (5) on the other factors. Summing over iterated squares proves the last line.

On $\mathcal E_0(D)$, the raw pair is exactly

```math
(L_D,\mathcal M_D)=\left(1,\ 1+\sum_{p\le D}1/p\right).
```

It follows that

```math
\mathbb E_0(R,R+B)
           =(-a,1-a)\log\log D+O(1).
```

Thus R is not constant. If $R+B=\alpha R+\beta$ almost surely then necessarily $\alpha=1-1/a=1-e^\gamma>-1$.

On $\mathcal E_1(D)$ we have $L_D=1+1/2$. Among distances $d\ge2$ the compatibility rule is ordinary pairwise coprimality of the integers $d-1$: a common prime factor must divide their difference. Hence choose $d=2$ and $d=p+1$ for every $p\le D-1$; no other choice improves this, by charging each $d>2$ to a distinct prime divisor of $d-1$. The distance 1 is incompatible with every $d>2$, so for large D

```math
\mathcal M_D=1/2+\sum_{p\le D-1}1/(p+1).
```

Taking the difference of conditioned expectations and using (17) now gives

```math
(\mathbb E_1-\mathbb E_0)(R,R+B)
         \longrightarrow
           \left(1/2,\ -1/2-\sum_p1/(p(p+1))\right).
```

This direction has slope strictly less than $-1$, a contradiction. For the elementary numerical comparison used above, $\gamma< H_{10}-\log 10<\log 2$, where $H_{10}$ is the tenth harmonic number. This proves nondegeneracy and completes both theorems. $\square$

[EP]: https://www.erdosproblems.com/1210
[Li]: https://arxiv.org/pdf/2606.17955v2
[Li10]: https://arxiv.org/pdf/2606.17955v2#page=10
[Li20]: https://arxiv.org/pdf/2606.17955v2#page=20
[Mer]: https://arxiv.org/pdf/math/0504289#page=4
