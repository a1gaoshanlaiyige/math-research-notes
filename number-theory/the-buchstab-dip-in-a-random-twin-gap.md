# The Buchstab dip in a random twin gap
## A rough-number mean square at the prime exponent and a weighted affine sieve

> **导读**　把粗数窗口的均方估计与三角加权的仿射删类结合，随机筛中孪生起点的最大空隙常数可严格超过朴素平均预测的 1.00227 倍。用到的是逐因子变阶矩，最后的两点计数只用区间平方和，不假设真实孪生素数的相关估计。本文为研究稿，未经同行评议。

### 1. Two results

Let $A=\{0,2\}$, let $w=(y/\log y)^{1/3}$, and let $W_A(y)$ be the least number of $i\in[0,y]\cap\mathbb Z$ for which both i and $i+2$ survive deletion of one residue class at each prime through w. Write

```math
\mathfrak S=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right),
    \qquad G_A(x)=\text{largest empty interval length up to x for
                twin starts in the Banks–Ford–Tao random set}.
```

See [Banks–Ford–Tao, §1.7(3)][BT] and [Twin gaps, §1][T] for the model and endpoint conventions. Let $\omega$ be Buchstab's function, zero below 1 and given by

```math
u\omega(u)=1+\int_1^{\max(1,u-1)}\omega(v)\,dv
                        \qquad (u\ge1).
```

**Theorem 1.** For any fixed $u>45/13$,

```math
\limsup_{y\to\infty}\frac{W_A(y)(\log w)^2}{y}
                     \le\mathfrak S\,\omega(u)^2.
                                                                    \tag{1}
```

In particular, almost surely

```math
\liminf_{x\to\infty}\frac{G_A(x)}{(\log x)^3}
       \ \ge\ \frac1{\mathfrak S}
          \left(\frac{e^{-\gamma}}{\omega(347/100)}\right)^2
       \ >\ \frac{1.00227}{\mathfrak S}.                             \tag{2}
```

This improves the elementary two-site example in [The averaging constant][E]. It is a statement about a sieve and a random model, **not** prime pairs. No claim of priority or optimality is made.

The argument needs a short-interval estimate in which the roughness threshold can be appreciably larger than the interval. Write $P^-(1)=\infty$, let $P^-(m)$ denote least prime factor for $m>1$, and put $a_z(m)=1_{P^-(m)>z}$.

**Theorem 2.** Fix $u>1$, $0<\epsilon<1/4$, and set $z=X^{1/u}$. Uniformly for $X^{2/15+\epsilon}\le H\le X^{1-\epsilon}$, for each fixed $A_0>0$,

```math
\frac1X\int_X^{3X}
   \left|\frac1H\sum_{x<m\le x+H}a_z(m)
                 -\frac{\omega(\log x/\log z)}{\log z}\right|^2 dx
                         \ll_{u,\epsilon,A_0}(\log X)^{-A_0}.         \tag{3}
```

The same holds with summation over integral x in place of integration.

The exponent $2/15$ here comes from the [Guth–Maynard zero-density estimate][GM], not from treating almost-prime products as primes. The density bound is applied to each factor separately, with the moment order adapted to the **lower** end of its range of logarithmic sizes. We first prove (3) and then give the affine construction.

### 2. A power mean for a single prime-power measure

Write $S=\log X$, and fix

```math
1-2/15-\epsilon<\tau<13/15 .
```

All Fourier transforms below use $e^{-itv}$ in the variable v. Take a smooth function f supported on a fixed compact interval $[a,b]\subset(0,\infty)$, bounded by 1, with derivatives of each fixed order bounded by fixed powers of S. The exponents may depend on the order. Let

```math
F_f(t)=\sum_{m\ge2}\frac{\Lambda(m)}{m\log m}f(\log m/S)m^{-it},
 \qquad C_f(t)=\int_0^\infty \frac{f(v)}v e^{-itSv}\,dv .
```

Here $\Lambda$ is von Mangoldt's function. For each fixed $q\ge2$ with

```math
aq>(30/13)\tau
```

one has

```math
\int_{|t|\le X^\tau}|F_f(t)-C_f(t)|^q dt
                         \ll_B S^{-B}\quad\text{for all fixed }B>0.    \tag{4}
```

Constants can depend on the fixed data, including the derivative bounds.

Use the [smoothed explicit formula, Exercise 22(iii)][Z], with test
$v^{-1-it} f(\log v/S)/\log v$ in the original positive variable. Thus the difference in (4) is a sum over nontrivial zeta zeros $\rho=\beta+i\gamma_\rho$, with multiplicities, of the negatives of

```math
\int \frac{f(v)}v \exp\big(Sv(\rho-1-it)\big)\,dv ,
```

plus an error $O(X^{-3a})$ from the smooth correction $1/(v^3-v)$ in the original variable. Equivalently, Mellin inversion against $-\zeta'/\zeta$ gives the pole term $C_f$, the indicated zeros and the trivial-zero terms. By integration by parts against the whole complex exponential the displayed integral is

```math
\ll_J S^{O_J(1)} X^{-a(1-\beta)}
                               (1+|t-\gamma_\rho|)^{-J}.             \tag{5}
```

This keeps the lower support endpoint in the estimate.

Put $T=X^\tau$. The zeros with $|\gamma_\rho|>2T$ contribute a negligible amount by (5) and the classical $O(\log(2+|v|))$ count per unit interval at height v. For the others take $J=3$. The sum of the decay kernels at any t is $O(\log(2T))$. Hölder's inequality and integration now bound the moment of this part by

```math
S^{O_q(1)}
           \sum_{|\gamma_\rho|\le 2T} X^{-aq(1-\beta)} .
```

The [form (13.3) of Guth–Maynard and the zero-free region immediately following it][GM] give, for $1/2\le\sigma\le1$,

```math
N(\sigma,2T)\ll (2T)^{(30/13+o(1))(1-\sigma)}(\log(2T))^{O(1)},
 \quad
 1-\beta\gg(\log T)^{-2/3}(\log\log T)^{-1/3}.
```

Here $N(\sigma,2T)$ counts those nontrivial zeros in this height range with $\beta\ge\sigma$. The placement of the little-oh **inside** the coefficient of $1-\sigma$ is useful. The zeros with $\beta<1/2$ cost $O(T\log T\,X^{-aq/2})$, a power saving. For the rest use intervals of width $1/S$ in $\beta$; each contributes at most
$S^{O(1)}\exp(-c S^{1/3}(\log S)^{-1/3})$ for some $c>0$, by the strict margin in (4). Also $T X^{-3aq}$ is negligible. This proves (4).

### 3. The logarithmic convolution and its support

For measures on the log axis let $*$ be ordinary additive convolution. Fix a large constant B, to be specified in terms of $A_0$. Use a smooth function $0\le f\le1$ equal to one on $[1/u,3/2]$, supported on $[1/u-S^{-B},2]$, with derivatives of order j bounded by $O_j(S^{Bj})$. Form

```math
\begin{split}
 \mu_f&=\sum_{m\ge2}\frac{\Lambda(m)}{m\log m}f(\log m/S)
                                        \,\delta_{\log m},\\
 \nu_f(dt)&=\frac1S\frac{f(t/S)}{t/S}\,dt,\\
 \mu&=\sum_{j=1}^{J}\frac{\mu_f^{*j}}{j!},\qquad
 \nu=\sum_{j=1}^{J}\frac{\nu_f^{*j}}{j!},
             \qquad J=\lceil4u\rceil .
 \end{split}                                                        \tag{6}
```

The transforms of the first two measures are $F_f,C_f$. The last two will only be tested near $t=S$, more precisely on $\log(X/2)\le t\le\log(5X)$.

On this range the following comparisons hold.

* The weights of $\mu$ are $c(m)/m$ at $\log m$ with $0\le c(m)\le1$. Moreover

```math
\frac1X\sum_{X/2\le m\le5X}|c(m)-a_z(m)|
                   \ll S^{1-B}+O_u(X^{-1/(3u)}).                    \tag{7}
```

Indeed the formal Dirichlet-series exponential of $\sum_{p,j\ge1}p^{-js}/j$ (p prime) has all coefficients one. Restricting to $p>z$ gives exactly $a_z$, whereas restricting the **prime power** by the smooth weight in (6) gives c away from 1. Terms with more than J factors cannot contribute here. The coefficients agree unless m is divisible by an integer in $[z\exp(-S^{1-B}),z]$, or by a prime power $p^j\ge z,\ j\ge2$ with $p\le z$. The sum of reciprocal integers in the former interval is $O(S^{1-B}+1/z)$; in the latter case sum the geometric tails, using $O(1/z)$ for each $p\le\sqrt z$ and $O(1/p^2)$ otherwise. This proves (7).
* The density of $\nu$ is

```math
\frac{\omega(t/\log z)}{\log z}+O_u(S^{-B-1}).            \tag{8}
```

To see this, replace $f(v)/v$ by $g(v)=1_{v>1/u}/v$. The distant upper cutoff is irrelevant and the change at the lower cutoff has $L^1$-norm $O_u(S^{-B})$. In a convolution of two or more factors use the bounded density of another factor, restricting all variables to $[0,2]$; for one factor the change near $t/S=1$ is zero. Now

```math
Q(v)=\sum_{j\ge1}g^{*j}(v)/j!,\qquad
         v Q(v)=1+\int_0^{v-1/u}Q(s)\,ds\quad(v>1/u).
```

The last identity follows by distributing v among the convolution factors, each time replacing one g by $v g(v)$. Thus $Q(v)=u\omega(uv)$ away from the initial endpoint. Scaling back proves (8).

We next justify passing to a product of the single-factor estimates. Take a nonnegative smooth partition of unity on the support of f into a **fixed** finite number of pieces, with supporting intervals $[a_i,a_i+\eta]$, all $a_i>0$, with $\eta>0$ sufficiently small. Write $f=\sum_i f_i$. In both sums in (6) retain only the ordered products $(i_1,\ldots,i_j)$ whose sum of supporting intervals, scaled by S, meets the test range above. Denote the resulting measures by $\mu_0,\nu_0$; on the test range they agree exactly with $\mu,\nu$. For every retained product

```math
b_*=\sum_{\ell=1}^j a_{i_\ell}\ge1-J\eta-O(1/S),
        \qquad 2b_*>(30/13)\tau .
```

For its $\ell$-th factor take $q_\ell=2b_*/a_{i_\ell}$. These values are at least two and range over a fixed finite list. The reciprocal sum is $1/2$, and each $a_{i_\ell}q_\ell=2b_*$. Thus all the inequalities needed for (4) hold. On $[-T,T]$ all the factors have $L^{q_\ell}$-norm at most a power of S, by (4) and Plancherel and the trivial sup bound for $C_{f_i}$. Telescoping each product and using Hölder gives

```math
\int_{|t|\le T}|\widehat\mu_0(t)-\widehat\nu_0(t)|^2dt
                            \ll_D S^{-D}\quad(D>0).                  \tag{9}
```

The truncation by total support is essential: we did not apply (4) with $q=2$ to each short prime factor.

### 4. Taking short moving windows

Use $B>A_0+10$. For any fixed $\Delta\asymp H/X$ convolve the two measures in (9) with

```math
\Delta^{-1}1_{[-\Delta,0)} * \psi_{\Delta S^{-B}},
       \qquad \psi_\delta(v)=\delta^{-1}\psi(v/\delta),
```

where $\psi$ is nonnegative smooth, supported on $[-1,1]$ with integral one. The multiplier is at most one in absolute value and is $O_j((1+|t|\Delta S^{-B})^{-j})$ for every j. Since $T\Delta\gg X^c$ for some $c>0$, the integral of its square beyond T is smaller than any fixed negative power of X. The total masses in (9) are bounded by powers of S; this follows even by majorizing the prime-power measure by the sum of $1/m$ on its support. Plancherel and (9) therefore bound the squared $L^2$-norm of the smoothed difference by $O_D(S^{-D})$ for every fixed D, uniformly in the indicated range of $\Delta$.

Partition $[X,3X]$ into $O(S^B)$ intervals of length at most $XS^{-B}$, and on each freeze $\Delta(x)=\log(1+H/x)$ at the left endpoint. In $v=\log x$ the preceding bounds sum to an arbitrarily high logarithmic saving in squared norm, since $dv\asymp dx/X$. All tests lie in the range where the measures agree with $\mu,\nu$ of (6). Undoing both the smoothing and the freezing costs
$O_u(S^{-B}+1/H)$ pointwise: the relative change of length is $O(S^{-B})$, the discrete ends contain $O(HS^{-B}+1)$ points of weight $O(1/H)$ each after normalization, and the continuous density is bounded by (8).

In the true window the discrete weights $1/(m\Delta(x))$ equal $(1+O(H/X))/H$. The continuous average equals the center in (3) to within $O_u(S^{-1-B}+H/X)$ by (8) and the Lipschitz property of $\omega$ on compact subintervals of $(1,\infty)$. Finally the squared cost in normalized mean of replacing c by $a_z$ is
$O_u(S^{1-B}+X^{-1/(3u)})$ by (7): bound each squared average of the errors by twice the average of their absolute values and reverse summation. This proves (3). Shifting x by at most one costs $O_u(1/H)$ in the integrand before squaring, proving its discrete version as well. $\square$

### 5. The triangular affine ensemble

Fix $u>45/13$, and now set

```math
X=w^u,\qquad
     D=\left\lfloor\frac{X}{y(\log y)^5}\right\rfloor,\qquad H=2D .
```

We have $D=X^{1-3/u+o(1)}$, so that (3) applies with $z=w$ and some fixed positive $\epsilon$. For $1\le d\le D$ set

```math
K(d)=1-d/D,\qquad
        F(d)=\prod_{\substack{2<p\le w\\p\mid d}}\frac{p-2}{p-1},
        \qquad \mathcal B=\sum_{d=1}^D K(d)/F(d).
```

Then

```math
\mathcal B\sim D/\mathfrak S.                       \tag{10}
```

Indeed, expand $1/F(d)$ over odd squarefree divisors q supported on primes at most w with coefficients $b(q)=\prod_{p\mid q}(p-2)^{-1}$. For each fixed such q the average $D^{-1}\sum_{d\le D,\ q\mid d}K(d)$ tends to $1/(2q)$ and is bounded by $1/q$. The full sum $\sum b(q)/q=\prod_{p>2}(1+1/(p(p-2)))=2/\mathfrak S$ converges, so dominated convergence gives (10).

Sample d with probability $K(d)/(F(d)\mathcal B)$. Choose m uniformly among integers $X<m\le2X$ coprime to every $p\le w$ dividing d. Their number is

```math
(1+o(1))X\prod_{\substack{p\le w\\p\mid d}}(1-1/p)
```

uniformly in d: inclusion-exclusion costs at most the divisor count of d, at most $d\le D$, and the product is $\gg1/\log w$ by Mertens' theorem. For $p\le w,\ p\nmid d$, delete the class $-m/d\bmod p$. For the other primes through w delete independent uniform classes. In particular the rule never calls for two separately chosen forbidden classes at a single prime.

At any fixed start $0\le i\le y$, the conditional probability of survival, given d, is

```math
\frac{1+o(1)}{X} F(d)\!
           \sum_{X<m\le2X}a_w(m+id)a_w(m+(i+2)d).                    \tag{11}
```

For $p\nmid d$ the sieve condition is precisely roughness at p on these two forms. At $p\mid d$ both forms already avoid p by the choice of m, while survival of the random deletion has probability $1-\nu(p)/p$, with $\nu(2)=1$ and $\nu(p)=2$ for odd p. Thus we can sum over all m as in (11): the product of indicators already enforces the conditioning. Dividing the extra local factors by the conditioning densities gives exactly $F(d)$.

In the d-average $F(d)$ cancels. Set $n=m+id$ and enlarge the range for n independently of d. With x integral,

```math
\begin{split}
 &\sum_{d=1}^D K(d)\!
       \sum_{X<n\le 2X+yD}a_w(n)a_w(n+2d)\\
 &\quad\le \frac1{4D}
       \sum_{X-2D\le x\le 2X+yD+1}
       \left(\sum_{x<m\le x+2D}a_w(m)\right)^2\\
 &\quad\le (1+o(1))XD\left(\frac{\omega(u)}{\log w}\right)^2 .        \tag{12}
\end{split}
```

In fact a pair at distance $2d$ occurs in $2D-2d$ windows, twice in each square; after division this is precisely $K(d)$. The diagonal is nonnegative. There is no penalty for other residue classes: rough numbers in play are all odd. For the last estimate use (3), Cauchy–Schwarz and the uniform relative asymptotic of its center to $\omega(u)/\log w$ on $[X,3X]$. There are $(1+o(1))X$ windows since $yD=o(X)$, and the $O(D+1)$ before X are negligible even with the trivial bound.

Divide (12) by $X\mathcal B$ and use (10) and (11). Each start survives with probability at most $(1+o(1))\mathfrak S(\omega(u)/\log w)^2$, uniformly. Summing over starts proves (1). Since $\log y/\log w\to3$, the first bound in (2) follows from [Twin gaps, (3)][T] with $\kappa_2=9e^{-2\gamma}$. $\square$

### 6. A numerical certificate

For $u=347/100>45/13$, iterating the defining integral gives

```math
u\omega(u)=1+\log(2.47)
                +\int_0^{.47}\frac{\log(1+t)}{2+t}\,dt .
```

For a rational upper bound on the logarithm take $s=147/347$ and use
$2\sum_{j=0}^{19}s^{2j+1}/(2j+1)+2s^{41}/(1-s^2)$. For the integral take

```math
\sum_{i=1}^{25}\sum_{j=0}^{16}
         \frac{(-1)^{i+j+1}(.47)^{i+j+1}}{i\,2^{j+1}(i+j+1)}
```

by multiplying the two positive alternating-series upper approximations. This gives $\omega(347/100)<.56082284$.

For the other constant, with $H_n=\sum_{i=1}^n1/i$,

```math
H_n-\log n-\gamma
       =\sum_{m=n}^\infty\left(\log(1+1/m)-1/(m+1)\right)
       \ge \frac1{2(n+1)}
```

by expanding in $1/(m+1)$ and integrating the lower bound for the tail of the square series. Hence

```math
\gamma\le Y=H_{2048}
           -22\sum_{j=0}^{19}\frac{(1/3)^{2j+1}}{2j+1}-1/4098,
 \qquad
       e^{-\gamma}\ge\sum_{j=0}^{11}(-Y)^j/j!>.5614594 .
```

Both comparisons use only rational arithmetic; $(.5614594/.56082284)^2>1.00227$.

[GM]: https://arxiv.org/pdf/2405.20552v2#page=50
[Z]: https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/
[BT]: https://arxiv.org/pdf/1908.08613v3#page=8
[T]: twin-gaps-in-the-banks-ford-tao-model.md
[E]: the-averaging-constant-is-never-sharp-for-a-pattern-sieve.md
