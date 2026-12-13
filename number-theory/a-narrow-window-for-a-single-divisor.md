# A narrow prime window for one divisor against many
## Primitive witnesses, modular subset sums and the two first failures

> **导读**　仍问 Benkoski–Erdős 的第二列，左边只允许一个约数。本篇把粗整数换成真素数：在对数尺度可以缩窄的窗口内强迫许多大素因子，余下部分远低于窗口；而在每个大素数模下，最短的约数子集和碰撞都有定阶下界和上界。两个条件的首次失败都可落在此窗，不要求恰为同一素数。不作优先权声明。本文为研究稿，未经同行评议。

### 1. Statements

Call an integer represented if one positive divisor equals the sum of a set of distinct other divisors. Let $\mathcal V$ consist of the integers minimal for divisibility among those represented. This is the second primitive sequence on [p. 620 of Benkoski and Erdős](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). In contrast, $\mathcal U$ is the corresponding primitive sequence for two different subsets of divisors having equal sums. We call integers with no such two subsets dissociated. Define

```math
R(n)=\min_{\substack{u\mid n\\u\in\mathcal U}} P^+(u),\qquad
 R'(n)=\min_{\substack{v\mid n\\v\in\mathcal V}} P^+(v)
```

with the minimum of the empty set infinite, and $P^+$ the largest prime factor. Thus $R\le R'$.

The [one-divisor paper, hereafter V](one-divisor-against-a-sum-of-other-divisors.md), obtained the logarithmic exponent of the reciprocal sum over $\mathcal V$ by a system with **rough integer** coordinates. We replace them by **primes**. The price is a circle-method estimate, but there is now room to put every last prime in a prescribed window and to open a large gap beneath them. This is a window in logarithmic scale; we make no claim for intervals of bounded ratio.

All logarithms are natural unless a base is shown. We use [Mertens's estimates, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3) in the form stated in V. Put

```math
s=\log y,\quad w=\log s,\qquad
 \delta=\log2,\qquad \alpha=(1+\log\delta)/\delta=0.913928\ldots,
 \qquad \kappa=1-\alpha .
```

Fix $\epsilon,\lambda,\eta,\gamma>0$, an integer $J\ge1$, and a finite set of forbidden primes. Let $H=H(y)\ge1$ satisfy

```math
H\log w=o(w).
```

H can be constant. Call primes in $(y,y^{1+\lambda/H}]$ large.

**Theorem 1.** There are fixed constants $c,C>0$ such that for all sufficiently large y,

```math
\sum_{m\in\mathcal F_y}\frac1m
                        \gg s^{\alpha-\epsilon},                    \tag{1}
```

where $\mathcal F_y$ consists of members m of $\mathcal V$ satisfying all the following restrictions.

* They are odd and squarefree, avoid the forbidden primes, satisfy $\sigma(m)/m<1+\eta$, and are at most $y^{CH}$. Here $\sigma$ denotes the sum of positive divisors.
* At least $J+\lceil\log_2 H\rceil$ and at most $CH$ primes dividing m are large. Every other prime factor is at most $y^{\gamma/H}$. In fact the product of all these other primes is at most that bound and is dissociated.
* Write $\tau$ for the divisor count and put

```math
K_m=\frac{s}{1+\log^+(\tau(m)/s)},\qquad
             \log^+ t=\max(0,\log t).
```

Then $\tau(m)>s/10,\ K_m\ge c s/H$. For **every** large $p\mid m$, the least support of a nonzero vector $(e_d)_{d\mid m/p}$ with entries $0,\pm1$ and

```math
\sum_{d\mid m/p}e_d d\equiv0\pmod p
```

is between $cK_m$ and $CK_m$. The signs here are indexed by divisors, not by distinct residues.
* In **every** representation $a=\sum_{d\in E}d$ as above and for each large $p\mid m$, at least $cK_m$ divisors of $m/p$ occur on the right, and at least $cK_m$ divisors of $m/p$ are unused on either side.

In particular the conclusion does not come from short coincidences among a few divisors. Nor does the target need to be m, as would be required for pseudoperfect numbers. In fact for $\eta\le1$ it cannot be m.

**Theorem 2.** In natural density, either unrestricted or relative to odd squarefree integers,

```math
\begin{aligned}
 s^{-\kappa-\epsilon}
 &\ll \mathbb P(y<R\le R'\le y^{1+\lambda/H})
 \le \mathbb P(y<R'<\infty)\ll s^{-\kappa}/\sqrt w .                 \tag{2}
 \end{aligned}
```

The lower bound can require that **every** primitive represented witness counted by the cutoff $y^{1+\lambda/H}$ belongs to $\mathcal F_y$. The limits in natural density are taken with y fixed. In (2) the joint probability is also bounded by $O(s^{-\kappa}w^{-3/2})$ by the [two-subset parking bound](parking-upper-bound.md). We do not equate the two first failure times.

We give the prime estimate first. The constants implied below may depend on the fixed data, but not on H or y. Whenever a number of columns grows, we record explicitly the costs that matter in (1).

### 2. A uniform prime estimate

Suppose

```math
10000\le L\le w,\quad d=L+1,\quad
  1\le b\le y^{1/1000},\quad b\ \text{odd},\quad
  y\le P\le y^{1.01}.
```

Take positive integers $s_i$ and real $1\le T_i\le b$, for $1\le i\le L$, with

```math
1\le s_i/T_i\le1.01,\qquad \sum s_i\ \text{odd},\qquad
               \#\{i:\ell\nmid s_i\}\ge L/4
                      \quad\text{for every prime }\ell.            \tag{3}
```

Put $X_0=LP,\ X_i=Pb/T_i,\ V=P\prod_{i=1}^L X_i$. Use intervals
$I_i=[X_i,(1+h_i)X_i]$ where $h_0=.05$ and $h_i=.01$ otherwise.

**Lemma.** For all sufficiently large y, the number of prime tuples $q_i\in I_i$ satisfying

```math
bq_0=\sum_{i=1}^L s_i q_i                 \tag{4}
```

is at least $e^{-O(d)} V/(bP s^d)$, uniformly under the preceding assumptions.

Here is the needed exponential sum bound, including a proof to specify its uniformity. Write $e(v)=\exp(2\pi i v)$, and let

```math
S_i(\theta)=X_i^{-1}\sum_{\substack{p\in I_i\\p\ {\rm prime}}}
                            (\log p)e(p\theta).
```

For $1\le r\le X_i,\ (a,r)=1,\ |\theta-a/r|\le 1/r^2$, the classical Vaughan estimate in the following convenient form is

```math
|S_i(\theta)|\ll s^5
          \left(r^{-1/2}+X_i^{-1/5}+(r/X_i)^{1/2}\right).            \tag{5}
```

For completeness take $X=X_i,\ U=X^{2/5}$. Use the convolution identity

```math
\Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
          -\mu_{\le U}*\Lambda_{\le U}*1
          +\mu_{>U}*(1*\Lambda_{>U})
```

for the von Mangoldt and Möbius functions, where subscripts restrict the support. It follows by $\log=1*\Lambda$ and $\mu*1=\mathbf1_{\{1\}}$. Prime powers of exponent at least two cost $O(\sqrt X\log^2 X)$ in the unnormalized sum. For $r=1$ the estimate is trivial. For $r\ge2$, the residues $m\theta\bmod1$ on each block of $\lfloor r/2\rfloor$ consecutive m are separated by at least $1/(2r)$. On the initial block $1\le m\le\lfloor r/2\rfloor$ they are also this far from zero. Hence

```math
\sum_{m\le X^{4/5}}\min(2X/m,\|m\theta\|^{-1})
                      \ll (X/r+X^{4/5}+r)\log^2 X ,
```

where $\|\cdot\|$ is distance to the nearest integer. Each block costs $O(r\log(2r))$ apart from at most one term, bounded by $O(X/(jr))$ on the j-th block after the initial one. This bounds the two middle convolutions with one extra logarithm, by partial summation or $|\mu_{\le U}*\Lambda_{\le U}|\le 1*\Lambda=\log$.

For the last convolution take dyadic ranges of sizes $M,N\gg U,\ MN\ll X$ for the two factors. The coefficients are bounded by 1 and $O(\log X)$. Cauchy–Schwarz in the first variable, followed by expansion in the second, bounds the square of a block sum by

```math
\ll MN\log^2 X\left(M+\sum_{j\le 2N}\min(M,\|j\theta\|^{-1})\right)
 \ll MN\log^3 X\left(M+N+MN/r+r\right).
```

Indeed each inner sum in the first variable runs over an interval, and the same separation bound applies with exceptional term M. As $M,N\ll X^{3/5}$, taking square roots and summing over $O(\log^2 X)$ blocks proves (5).

### 3. Three ranges on the circle

Write $c_0=-b,\ c_i=s_i,\ \lambda_i=c_i X_i/(bP)$, so that
$\lambda_0=-L,\ 1\le\lambda_i\le1.01$ for positive i. We integrate
$\prod_{i=0}^L S_i(c_i\theta)$ over the circle. Consider the disjoint broad arcs

```math
\theta=a/q+t/(bP),\qquad (a,q)=1,\quad
                           q\le y^{.02},\quad |t|\le y^{.02}.
```

Here and below numerators are taken modulo their denominator.

Outside these arcs, apply Dirichlet approximation to each $c_i\theta$ with parameter $Q_i=\lfloor X_i y^{-.005}\rfloor$, obtaining a reduced fraction of denominator $r_i\le Q_i$ with error at most $1/(r_i Q_i)$. If $r_i<y^{.005}$, division by $c_i$ places $\theta$ on a broad arc: the denominator is at most $1.01 b y^{.005}$, and the scaled error at most $2 y^{.005}/(r_i|\lambda_i|)$. Therefore (5) bounds each factor by $y^{-.002}$ for large y. The resulting integral is negligible even compared with $e^{-10d}/(bP)$.

Inside a broad arc, let $r_i=q/(q,c_i)$ and write
$c_i\theta=a_i/r_i+\beta_i,\ \beta_i=\lambda_i t/X_i$. Then

```math
|S_i(c_i\theta)|\ll
                s^5\big(r_i(1+|t|)\big)^{-1/2}.                     \tag{6}
```

For $|t|\le1$ this follows from (5) directly. Otherwise approximate with parameter $Q=\lceil2/(r_i|\beta_i|)\rceil$. The new reduced fraction cannot be $a_i/r_i$, since $1/(r_i Q)<|\beta_i|$. Its denominator r satisfies

```math
1/(r_i r)\le |\beta_i|+1/(rQ),
                 \qquad r\asymp X_i/(r_i|\lambda_i t|).
```

For $r>X_i$ the desired estimate is trivial by this comparison. Otherwise use (5): the last term there gives (6), and the first two are smaller than the bound in (6) since $r_i,|t|\le y^{.02}$ and $|\lambda_i|\le w+1$.

At each prime power in q, (3) ensures that at least $L/4$ of the $r_i$ contain the full power. The integrand is thus at most

```math
(C_0 s^5)^d q^{-L/8}(1+|t|)^{-L/2}
```

in absolute value, for an absolute $C_0$. Summing at most q numerators and integrating in t shows that the portion outside
$q,|t|\le s^{200}$ contributes $o(e^{-10d}/(bP))$; the saving in the exponent of s is at least $200(L/8-2)-5d$.

On the narrow arcs $q,|t|\le s^{200}$ use [Siegel–Walfisz in Thorner and Zaman, §1.2, p. 3](https://arxiv.org/pdf/2108.10878#page=3). For coprime residue classes modulo $r_i\le s^{200}$, the prime logarithm sum up to $x\asymp X_i$ is
$x/\varphi(r_i)+O_K(x/s^K)$ for any fixed K. The case $r_i=1$ follows also from modulus 2. Partial summation costs a factor $O(1+w s^{200})$, and there are at most $s^{200}$ classes. With a sufficiently large fixed K we have, uniformly,

```math
S_i(c_i\theta)=
  \frac{\mu(r_i)}{\varphi(r_i)}
          \int_1^{1+h_i} e(\lambda_i t v)\,dv+O(s^{-2000}).
```

We used the Ramanujan sum at a unit numerator, and no nonunit prime occurs. Both sides without error are bounded in absolute value by 2 for large y. Multiplying and summing thus costs total error at most
$O(d2^d s^{600-2000}/(bP))=o(e^{-10d}/(bP))$.

We can extend the main t integral and q sum to infinity at the same precision: use $\varphi(r)\ge\sqrt{r/2}$ (prime by prime), and the bound $O((1+|t|)^{-1})$ for each integral. The full integral, excluding $1/(bP)$, is the product of a singular integral and a series. By Fourier inversion of the convolution of the interval densities the former is

```math
(.01)^L/L .
```

Indeed $L^{-1}\sum_{i=1}^L\lambda_i v_i\in [1,1.0201]$ throughout the other intervals; boundary equality has measure zero. The series is

```math
\sum_{q\ge1}\varphi(q)\prod_{i=0}^L\frac{\mu(r_i)}{\varphi(r_i)}
       =\prod_\ell\left(1+\frac{(-1)^{m_\ell}}{(\ell-1)^{m_\ell-1}}\right),
             \qquad m_\ell=\#\{0\le i\le L:\ell\nmid c_i\}.
```

Terms with a square factor vanish by (3). At 2 the factor is 2 by parity, and the remaining product is bounded away from zero uniformly since $m_\ell\ge L/4$. These computations give the required positive integral. Multiplying it by $\prod X_i=LV$ and dividing by at most $(2s)^d$ for the logarithm weights proves the lemma.

### 4. Dissociated cores and rows with growing length

We now use [V, §§3–4](one-divisor-against-a-sum-of-other-divisors.md) with the following order of parameters. Fix a large integer D depending on $\epsilon$, then a large starting constant depending on D, the forbidden primes and $\eta$. This gives constants $c_1,c_2>0$ and, for multiples k of D, a family of dissociated odd squarefree products $b=p_1\cdots p_k$ satisfying

```math
\begin{aligned}
 c_1 2^j\le\log p_j&\le c_2 2^j,\qquad
       Q(b):=\#\{(T,U):T,U\mid b,\ 1/2\le T/U\le2\}\ll k2^k,\\
                 \sum_b 1/b&\gg ((D\delta)^D/D!)^{k/D}.             \tag{7}
 \end{aligned}
```

We ensure avoidance of the forbidden primes and
$\prod_{p\mid b}(1+1/p)\le\exp(\sum_{j\ge1}e^{-c_1 2^j})<1+\eta/2$
by the starting constant. The fixed lag used to select divisors in V is unrelated to our varying H.

Choose

```math
0<a<\min(.0005,\gamma,\lambda/10,2^{-J-6}),\qquad
 k=\max\{j\in D\mathbb Z:2c_2 2^j\le as/H\}.
```

Thus for a fixed $a_1>0$

```math
a_1s/H\le\log b\le as/H,\qquad
     2^k\asymp s/H,\qquad k\delta=w-\log H+O(1).
```

Here we can and do assume $c_2\ge1$. Take $L=\lceil C_* H\rceil$ with $C_*$ sufficiently large **after** all these choices. Then $10000\le L\le w$ for large y. Independently take every power of two P in

```math
y^{1+2a/H}\le P\le y^{1+3a/H}.
```

There are $\gg s/H$ choices. All the intervals of §2 are in the large-prime window: $\log(1.05L)=o(s/H)$, and $bP\le y^{1+4a/H}$. Also $P\ge b^{10}$.

For each b, [V, (7)](one-divisor-against-a-sum-of-other-divisors.md) gives a set of L-tuples $T_i\mid b$, separated pairwise in at least one coordinate by a factor at least 2, of cardinality at least

```math
e^{-O(L)}2^{kL}(1-\xi_L)^{2k} k^{-L},
                   \qquad \xi_L=\mathbb P({\rm Bin}(L,1/2)<L/3).
                                                                    \tag{8}
```

Indeed each of the first $k-1$ prime positions can occur in any subset of at least $L/3$ columns; the last occurs in all. Cauchy–Schwarz on the cells of dyadic scales uses $Q(b)^L$ for the sum of squared occupancies, and restriction to one vector of cell-index parities costs at most $2^L$. These give precisely the stated dependence on L.

Use the independent random $s_i$ of [V, §4](one-divisor-against-a-sum-of-other-divisors.md); each is a sum of distinct divisors of b between $T_i$ and $1.01T_i$, in the sense that **the sum** lies in this interval. For an independent second row $s'_i$ put $\rho=\max_i|s_i-s'_i|/T_i$. The two estimates there are

```math
\begin{aligned}
  \max_v\Pr(s_i\equiv v\bmod m)&\le \min(1/2,C_1 m^{-c_3})
                                              &&(2\le m\le b^3),\\
              \Pr(\rho\le e^{-u})&\le e^{-c_4 L u}
                                              &&(C_2\le u\le\log b).
 \end{aligned}                                                       \tag{9}
```

All four constants are independent of L. For the second assertion, the proof in V chooses, for a given u, at least $L/3$ columns each having a block of at least $c_5 u$ independent bits with subset sums separated by $3T_i e^{-u}$. This applies for u above a fixed threshold and gives exactly (9).

Retain the rows satisfying (3), with probability at least $1/4$. Indeed parity is fair by the bit at 1. For each of finitely many small primes the other condition fails with probability $O(1/L)$ by independence and the first line of (9). For larger primes use
$2^L\sum_{\ell>B}(C_1\ell^{-c_3})^{3L/4}=o(1)$ as $L\to\infty$, for a sufficiently large fixed B, noting that primes above $b^3$ cause no failure. Our probabilities continue to refer to the original product law, inserting retention indicators as needed.

For a distinct pair of retained rows $(-b,s),(-b,s')$ let G be the gcd of the two-row minors; call it fragile if deleting two columns can reduce the rational rank. [V, (11)–(12)](one-divisor-against-a-sum-of-other-divisors.md) gives

```math
\mathbb E[G/\rho;\text{distinct retained}]\ll1,\qquad
   \mathbb E[G/\rho;\text{fragile retained}]\ll b^{-c_6 L},\qquad
                  \Pr(s=s')\le b^{-c_4 L}.                          \tag{10}
```

To see the uniform constants, the fourth moment of G on distinct retained rows is bounded by
$1+\sum_{m\ge2}m^5\min(1/2,C_1m^{-c_3})^L$:
the first row is primitive, hence the second is proportional modulo $m\mid G$, and $G\le b^3$. The fourth moment of $1/\rho$ there is bounded by (9), since $\rho\ge1/b$. Fragility requires $L-2$ prescribed entries in the second row, after fixing at most one entry to determine a ratio; (9) at $b^3$ and a factor $O(L^2)$ give a bound $b^{-c_7 L}$ for its probability. Hölder proves the claimed estimate. The diagonal uses (9) at $u=\log b$.

### 5. Uniform cost of the second moment

For two distinct retained rows we only need an upper bound. We verify that the sieve of [V, §5](one-divisor-against-a-sum-of-other-divisors.md) costs at most $\exp(O(d\log w))$ beyond the logarithmic prime factors, even with growing d. We do not use a prime asymptotic for simultaneous rows.

For a nonfragile pair the number of prime tuples satisfying both rows is

```math
\ll e^{O(d\log w)}\frac{V}{b^2P^2 s^d}\frac{G}{\rho}.
                                                                    \tag{11}
```

For any distinct pair the unsieved bound is $O(VG/(b^2P^2\rho))$, and for one retained row $O(V/(bP))$.

To check these claims solve in columns $0,j$ with
$|s_j-s'_j|/T_j=\rho$, dropping the interval restrictions in those columns. The determinant in absolute value is
$\Delta=b|s_j-s'_j|\le 2b^2$. The integral kernel projects bijectively onto a lattice of index $\Delta/G$ in the other coordinates containing $\Delta\mathbb Z^{d-2}$, by the index of the column span in $\mathbb Z^2$. Thus if M denotes the free rectangle volume times $G/\Delta$, we have $M\le VG/(b^2P^2\rho)$ since $X_j T_j=bP$. For squarefree $m\le b$, the additional condition $m\mid\prod q_i$ has count

```math
M g(m)(1+O(dm\Delta/P)).
```

Here $g(m)=\prod_{\ell\mid m}g_\ell$, with $g_\ell$ the fraction of kernel classes modulo $\ell$ having a zero coordinate. This is the Chinese remainder theorem on the integral kernel, then counting in each projected grid class of step $m\Delta$: all free intervals have length at least $P/100$, and $dm\Delta/P=o(1)$. This gives the unsieved bound, with the same proof in column 0 alone and determinant b for one row.

For nonfragile pairs take F the absolute product of one nonzero surviving minor for each two-column deletion. Then $\log F\ll d^2\log b$. Use primes $\ell>2d,\ \ell\nmid F$ up to $z=b^{1/S}$ with $S=4R_0+6,\ R_0=\lceil C_8 d\rceil$. At each prime used the integral kernel reduces onto the full kernel by saturation and full row rank. Any two coordinates project onto the full plane by the deletion property. Hence

```math
d/\ell-\binom d2/\ell^2\le g_\ell\le d/\ell<1/2 .
```

The product of $1-g_\ell$ over the primes used is

```math
\ll e^{O(d)}(\log z)^{-d}(C_9w)^d
          \le e^{O(d\log w)}s^{-d}.
```

Indeed the quadratic errors in the logarithm total $O(d)$. For omitted primes use Mertens up to $d^2\log b$; above that point the reciprocal sum over the factors of F is $O(1)$ by its size. Finally $\log z\gg s/(HS)$.

For clarity, split the used primes into the blocks
$z^{2^{-j-1}}<\ell\le z^{2^{-j}}$, $j\ge0$.
On each block the sum of $g_\ell$ is $O(d)$ by Mertens, so its product of $1-g_\ell$ is at least $e^{-O(d)}$. Use the even Bonferroni truncation at $2(R_0+j)$ in each block and multiply the nonnegative upper bounds. With independent model probabilities $g_\ell$, the additive error for that block is at most
$(C_{10}d)^{2(R_0+j)+1}/(2(R_0+j)+1)!$.
For $C_8$ large the sum of these errors relative to the respective block products is at most 1, by the factorial bound. Thus the upper model estimate costs at most a constant times the full product. In the expansion, coefficients have absolute value at most one and moduli are at most $z^{\sum_{j\ge0}2(R_0+j)2^{-j}}\le b$. The total grid error is $O(Md b^4/P)=o(Ms^{-d})$. Prime tuples have no excluded small divisors, proving (11).

For each prime tuple q in the box let Z be the probability of retention and (4) over the random row. The lemma and (10)–(11) give

```math
\sum_q Z(q)\gg e^{-O(d)}\frac{V}{bP s^d},\qquad
       \sum_q Z(q)^2\ll e^{O(d\log w)}\frac{V}{b^2P^2 s^d}.
```

For the second estimate the fragile contribution is negligible since $b^{-c_6 L}\le y^{-c_6 a_1 C_*}$. The diagonal contributes at most $O(b^{-c_4L}V/(bP))$, also negligible by choosing $c_4 a_1 C_*>4$. We used $d w=o(s)$.

Cauchy–Schwarz gives at least $e^{-O(d\log w)} V/s^d$ distinct prime tuples with $Z(q)>0$. Repetitions among the primes can be discarded: even for all integer points of the box their number is $O(d^2 2^d L V/P)$, by prescribing one coordinate as another. Form

```math
N=b\prod_{i=0}^L q_i .
```

This is odd squarefree with exactly d large primes. Equation (4) represents it: different columns use different private primes and the divisors inside a column are distinct. Its size is $\le y^{CH}$ for a fixed C, and $\sigma(N)/N<1+\eta$ since the large primes contribute a factor at most $(1+1/y)^d$.

Each tuple contributes reciprocal weight at least $e^{-O(d)}/(bV)$. Boxes for different P are disjoint by column 0; for each P those kept in (8) are disjoint by the separation of the scales. The product N determines b as its part below y, hence has multiplicity at most $d!$ in this count. Multiplying by (8), by $\gg s/H$ choices of P and by (7), we obtain for **distinct** products

```math
\sum_N\frac1N
       \gg e^{-O(d\log w)}
            (1-\xi_L)^{2k} \big((D\delta)^D/D!\big)^{k/D}.           \tag{12}
```

Indeed $2^k\asymp s/H$, and $H,k,d\ll w$, so the powers of H and k and the factorial all cost at most the displayed exponential. Choose D large, then the starting constant and a, then $C_*$ large as above. The coefficient
$\log(D\delta)-D^{-1}\log D!$ tends to $\alpha\delta$, and $\sup_{L\ge C_*}\xi_L\to0$. Since $d\log w=o(w)$, the right side of (12) is $\gg s^{\alpha-\epsilon/2}$.

### 6. Passing to primitive witnesses and controlling every representation

Every represented divisor of N has a large prime because b is dissociated. Even if $\lambda>1$, every prime of N is at most $y^2$ by the smaller boxes of §4. By [V, (4)](one-divisor-against-a-sum-of-other-divisors.md) we may delete products having any primitive represented divisor m with $\tau(m)\le(\log P^+(m))/10$. Their total reciprocal mass is $O(y^{-1/2}s)$, multiplying the thin bound by $\prod_{p\le y^2}(1-1/p)^{-1}\ll s$. From now on every primitive represented divisor m satisfies

```math
s/10<\tau(m)\le 2^{k+d},\qquad
       \#\{p\mid m:p>y\}\ge J+\lceil\log_2 H\rceil .                 \tag{13}
```

Indeed with h large primes $\tau(m)\le 2^h2^k\le 2^h a s/H$. Also $1+\log^+(\tau(m)/s)\ll H$, giving the asserted lower bound on $K_m$.

Here is the additional deletion that protects against short representations and accidental modular coincidences. For any divisor m of N with $\tau(m)>s/10$ and a large $p\mid m$, put $u=m/p,\ D_u=\tau(u)$. Disallow either of the following integers B being **nonzero and divisible by p**:

```math
\begin{array}{ll}
   B=\sum_{d\mid u}e_d d, &
        e_d\in\{0,\pm1\},\quad |\operatorname{supp}e|\le c_0 K_m,\\
   B=\sigma(u)-\sum_{d\in E}a_d d,&
        E\subseteq\mathcal D(u),\quad |E|\le c_0 K_m,\quad
                           a_d\in\{1,2\}.
 \end{array}                                                       \tag{14}
```

Here $\mathcal D(u)$ is the set of positive divisors, and $c_0>0$ is sufficiently small. For fixed u the threshold depends only on u and y since $\tau(m)=2D_u$. There are at most $y^{1/3}$ candidate integers in (14). Indeed put $A=1+\log^+(2D_u/s)$, so $D_u\le s e^A$ and $c_0K_m=c_0s/A$. For $c_0<1/100$ the latter is less than $D_u/2$. The logarithm of the count is at most

```math
O(\log(2+s))+
       \frac{c_0s}{A}\log\left(\frac{2eD_u A}{c_0s}\right)
       \le O(\log(2+s))+O(c_0(1+|\log c_0|)s).
```

This uses $\binom{D_u}{j}2^j\le (2eD_u/j)^j$ and monotonicity up to the cutoff. Moreover $|B|\le\sigma(u)\le y^{2CH}$, so each nonzero B is divisible by $O(H)$ primes exceeding y. Summing over u and then the remaining cofactor of N, both supported on primes up to $y^2$, the cost of all the deletions is
$O(H s^2 y^{-2/3})$, again negligible.

Consider a surviving N and $m\in\mathcal V$ dividing N. A nonzero signed vector of support $\le c_0K_m$ on divisors of $m/p$ cannot give a nonzero multiple of p by (14). It cannot give **zero as an integer** either. Otherwise take a minimal nonempty zero subsum. Some large prime $p'\mid m$ must occur in some but not all of its divisors: if not, division by the common large prime part gives a signed relation on b. The subtotal of terms not divisible by $p'$ is now nonzero by minimality and divisible by $p'$, contrary to (14) with the same m. This proves the modular support lower bound.

In any representation of m, split the signed relation into the terms without and with p. The first subtotal is nonzero: if it were zero then both subtotals vanish, and the part containing the unique target, divided by p if necessary, gives a representation on $m/p$. The subtotal without p is thus a nonzero multiple of p. The first test in (14) shows that the right side uses at least $c_0 K_m-1$ divisors without p. Taking right-hand terms positive, the same subtotal is the full $\sigma(m/p)$ minus the unused terms, minus twice the target if the target is not divisible by p. The second test in (14) proves the same lower bound for the unused divisors of $m/p$. Since $K_m\gg s/H\to\infty$, the stated claims follow with a smaller constant.

For the matching modular support upper bound the very same subtotal suffices if $D_u\le C_{11}s$ for a fixed large constant. Otherwise put $j=\lceil 10s/A\rceil$, with A as above. Taking $C_{11}$ sufficiently large gives
$\log(D_u/j)\ge A/2$, since $A=O(H)=o(s)$. Thus
$\binom{D_u}j\ge (D_u/j)^j>y^2\ge p$. Two distinct j-subsets have equal sum modulo p, proving the upper bound.

Finally choose one primitive represented divisor per surviving N. By (13) the cofactor $N/m$ has at most d prime factors (since $2^k<s/10$). For each m the reciprocal sum over such squarefree cofactors is at most

```math
\sum_{j\le d}\frac1{j!}
                 \left(\sum_{p\le y^2}\frac1p\right)^j
                           \le e^{O(d\log w)}=s^{o(1)}.
```

This and (12) prove (1). The argument did not assume that the full products N were primitive.

### 7. Two cutoffs and an endpoint bound

Write $n_{\le z}$ for the part of n supported on primes up to z. Natural density for fixed finite-prime conditions has the independent geometric laws $\Pr(v_p(n)=j)=(1-1/p)p^{-j}$; relative to odd squarefree integers one instead has independent inclusions of odd p with probability $1/(p+1)$. See the [parking bound, §5](parking-upper-bound.md) for the elementary truncation argument. In particular, for each surviving N the condition

```math
n_{\le y^{1+\lambda/H}}=N
```

has probability $\asymp_\lambda 1/(Ns)$ under either law. These are disjoint events. Their core below y is dissociated, but N is represented and all its primitive represented divisors obey §6. Summing (12) after the deletions proves the lower bound in (2).

We include the upper bound to distinguish the cost of passing a single threshold from that of staying dissociated on every smaller prefix. Put

```math
\beta=1/\delta,\qquad t=(\log\beta)/\delta,
                  \qquad 2^t=\beta,\quad \beta-t=\alpha .
```

For a fixed shell $y<R'\le y^2$, thin primitive witnesses cost $O(y^{-1/2})$ in upper density by [V, (4)](one-divisor-against-a-sum-of-other-divisors.md), counting multiples. In the remaining case $u=n_{\le y^2}$ has $\tau(u)>s/10$. Under either finite-prime law each u has probability $O(1/(s u))$ by Mertens. We claim

```math
\sum_{\substack{u=u_{\le y^2}\\\tau(u)>s/10}}\frac1u
                           \ll s^\alpha/\sqrt w .                    \tag{15}
```

Indeed weight u by $\tau(u)^t/u$, normalized by the total mass
$\prod_{p\le y^2}(1+\beta/p+O(1/p^2))\asymp s^\beta$. Under this law, every interval of length one for $\log\tau(u)$ has probability $O(1/\sqrt w)$. To see it, first expose the set E of primes of exponent at least two and their exponents. Each p is in E with probability $O(1/p^2)$ independently, so $\mathbb E\exp(\sum_{p\in E}1/p)=O(1)$. Except with probability $O(e^{-w/2})$ this reciprocal sum is at most $w/2$. The remaining exponents are independent Bernoulli variables of parameters $\beta/(p+\beta)$, with total variance $\gg w$ by Mertens. The maximum atom of their sum is $O(1/\sqrt w)$ by Fourier inversion: the modulus of its characteristic function at angle z is at most $\exp(-2\operatorname{Var}\sin^2(z/2))$. Conditionally, $\log\tau(u)$ is a translate of $\delta$ times this sum. This proves the interval estimate. Partition $\log\tau(u)>\log(s/10)$ into consecutive unit intervals and undo the weight, gaining $O(s^{-t}/\sqrt w)$ by geometric summation. This proves (15).

Finally there is no escape of density at infinity. Uniformly in x, the fraction of $n\le x$ with $\tau(n_{\le y^2})>s/10$ is at most

```math
(10/s)^t\prod_{p\le y^2}
        \left(1+\sum_{j\ge1}\frac{(j+1)^t-j^t}{p^j}\right)
                         \ll s^{-\kappa},
```

by expanding nonnegative differences over divisors. Thin witnesses have the same uniform upper bound as before. Summing these coarser bounds over shells starting at $y,y^2,y^4,\ldots$ controls all finite witnesses above y by a quantity tending to zero. The same holds on the odd squarefree set of positive density. Thus $R'<\infty$ has a density equal to the limit of its fixed cutoffs. Now summing the sharper fixed-shell estimates from (15) gives the upper bound of (2). This establishes the claimed logarithmic exponent, not a matching power of $\log\log y$.
