# One eighth of a logarithmic shell
## A local law for the two odd primes of a primitive weird number

> **导读。** 固定二进指数，把小素数从中心向左推到略低于三分之二次方的位置。大素数不设窗，原始怪数条件本身会把它压到一条薄带里。在这条带上，两个实坐标与一个余数坐标给出完整的局部极限律；每一单位自然对数宽度的常数是八分之一。解析上要在随尺度收窄的窗口里，把残留三素数分解的误差从一次压到二次。本稿不宣称固定幂差的素数均方误差趋零，也不把这段薄带当成全部原始怪数。研究稿，未经外部同行评议。

### 1. Statement

Write
$$
 M=2^{k+1}-1,\qquad X=2M,\qquad P=\log X,\qquad
 U=X^{2/3-\eta},\qquad H=X/U,\qquad L=U/H .
$$
All logarithms are natural. We use the range
$$
            4000\,\frac{\log P}P\ \le\ \eta\ \le\ 1/2000.                \tag{1}
$$
The numerical constants in (1) are for convenience. For primes $p<q$ put
$$
 u=X-p,\qquad v=q-X,\qquad
 s=\frac uU,\quad t=\frac{u-v}H,\quad z=\left\{\frac{uv}X\right\}
       \ \in\mathbb R/\mathbb Z
$$
where for inequalities the representative of $z$ is in $[0,1)$. Call an integer weird if its proper divisors sum to more than the integer but no subset of them sums to the integer. It is primitive weird if, additionally, none of its proper divisors is weird.

**Theorem 1.** Fix $0<a<b$. As $k\to\infty$, uniformly in (1),
$$
\begin{split}
 &\frac{P^2}{X}
   \sum_{\substack{p<q,\ p,q\ {\rm prime}\\
        a\le s<b,\ 2^kpq\ {\rm primitive\ weird}}}
                    W(s,t,z)\\
 &\qquad =
  \int_a^b \int_0^{1/(2s)}
        \int_{st/2}^{1/2-st/2} W(s,t,z)\,dz\,dt\,ds
                  +O_{a,b}(\eta).                                    \tag{2}
\end{split}
$$
Here $W$ is any function bounded by one with Lipschitz constant at most one for the sum metric, using circular distance in its last coordinate. No range on $q$ is imposed. In particular the count is
$$
             \frac X{P^2}\left(\frac18\log\frac ba+O_{a,b}(\eta)\right).
                                                                        \tag{3}
$$
Thus (3) is a relative asymptotic whenever $\eta=o(1)$ in (1). In the limiting probability law, $\log s$ is uniform; independently, $2st$ has density $2(1-y)$ on $0<y<1$, and conditionally $z$ is uniform on the displayed segment.

For a wider example, if $P^{4000}\le D_1<D_2\le X^{1/2000}$, the count with
$X^{2/3}/D_2\le X-p<X^{2/3}/D_1$ is
$$
 \frac X{P^2}\left(\frac18\log(D_2/D_1)
       +O\left((1+\log(D_2/D_1))\,\frac{\log D_2}P\right)\right).       \tag{4}
$$
Indeed concatenate adjacent factor-two shells and a final subshell. The error in (2) can be taken uniformly for subintervals of $[1,2]$, as its proof will show.

The starting point is [Primitive weird numbers in every large dyadic layer][E], hereafter [E]. That manuscript obtains a lower bound of order $X/P$ by summing many disjoint shells, with a small fixed exponent loss and a sufficient congruence window. Here we identify the whole allowed region for a specified smaller prime and give an asymptotic in a moving range. This does not assert a global asymptotic in $k$. The argument needs no assumption about prime gaps at prescribed points. All numbers considered are even.

### 2. Why the larger prime is trapped

We use a deterministic observation valid whenever $aU\le u<bU$. For large $X$, $p$ is odd, as is any prime $q>p$. Put $m=q-p=u+v$, which is positive and even, and write $n=2^kpq$. The excess satisfies
$$
 \Delta=\sigma(n)-2n=M(p+1)-(p-M)q
              =(u-m/2)p+M+um/2 .                                   \tag{5}
$$
If $0<m\le u$, the last expression lies between $ip$ and $iq+M$ for the integer $i=u-m/2\in[0,M]$. Every integer in this interval is a sum $A+Bp+Cq$ with $0\le A,B,C\le M$ and $B+C=i$: successive starting points differ by $m\le M$. Such a sum is attainable with distinct proper divisors, by binary writing in each of the three groups. By complementation among the proper divisors, representability of $\Delta$ rules out weirdness. Thus $v>0$ is necessary.

Abundance gives $q<M(p+1)/(p-M)$, so
$$
                       0<v<u+O_b(1+L).
$$
Consequently $m=o(X)$ and for each $0\le i\le M$ the interval $[ip,iq+M]$ is filled as above. Set
$$
                   w=(u-v)/2+\lfloor uv/X\rfloor .
$$
Then $\Delta=M+wX+Xz$. If $w<0$, then $\Delta<M$ and we cannot have a weird number. For $w\ge0$ we have $w=o(M)$, $0<\Delta<pq$ and
$$
                 wp\le\Delta<(w+1)q+M .
$$
No summand using $pq$ can enter. Sums with $B+C\le w$ are at most $wq+M$, those with $B+C\ge w+1$ at least $(w+1)p$. The two filled intervals with $i=w,w+1$ therefore prove that weirdness is **equivalent** to
$$
              w\ge0,\qquad
              wv/X<z<1/2-(w+1)u/X.                                 \tag{6}
$$
In the range $u,v>0$, $u,v=O_b(U)$ this equivalence needs no prior abundance test, since the right side implies it. The three maximal proper divisors have negative excess, namely $M-p,\ M-q$ and $(2^k-1)(1+p+q)-pq\sim -X^2/2$. Each smaller divisor is deficient as well, by monotonicity of $\sigma(d)/d$ under divisibility. Thus there is no further primitive test.

By (6), $w<X/(2u)$ and
$$
                    -O_b(L/H)\le t<1/a .
$$
In particular all the pairs are inside a fixed box in $s,t$. Conversely, in any such box with $s\in[a,b]$, $v>0$ for large $X$ and
$$
 \frac wH=\frac t2+O_{a,b}(L/H),\qquad
 \frac{wv}X=\frac{st}2+O_{a,b}(L/H+1/L),\qquad
 \frac{(w+1)u}X=\frac{st}2+O_{a,b}(L/H+1/L).                        \tag{7}
$$
Here and below one can take the box $-1\le t\le 2+1/a$. The errors are $o(1/P)$ in (1). These estimates determine the boundary layers we must control, including both sides of the cut at $z=0$.

### 3. A uniform version of the rectangle estimates

For this section and the next allow any real $X$ sufficiently large, and enlarge the range to
$$
                     2000\,(\log P)/P\le\eta\le 1/1000 .             \tag{8}
$$
Fix an even nonnegative smooth $\phi$ of integral one supported in $[-1,1]$, let $\phi_h(t)=\phi(t/h)/h$, and put
$$
 \nu=\sum_{X-U<n\le X+U}(\Lambda(n)-1)\delta_{n-X},\qquad
                 H/P\le h\le H ,\qquad f=\nu*\phi_h*\phi_h .
$$
Here $\Lambda$ denotes the von Mangoldt function. We prove
$$
                      \int|\nu*\phi_h|^2\ll_\phi \eta^2 U.           \tag{9}
$$
The estimate uses the proof of [E, §§3–7], not only its stated bound: neither the moving exponent, the shrinking test, nor the square on $\eta$ is automatic from that bound. We detail the uniformity. Constants may be ineffective.

The elementary upper sieve of [E, §3] gives $|\nu|(I)\ll h$ on each interval $I$ of length $h$. Indeed $h>X^{1/4}$ and prime powers with exponent at least two cost $O(P^2)$ there. Thus
$$
 \operatorname{supp} f\subset[-2U,2U],\qquad
              \|f^{(i)}\|_\infty\ll_{i,\phi}(P/H)^i \quad(i\ge0).
$$
For all fixed $A$ we also have
$$
            \sup_{\alpha,\beta}\left|\int f(x)e(\alpha x^2+\beta x)\,dx\right|
                              \ll_{A,\phi} UP^{-A},                 \tag{10}
$$
where $e(x)=e^{2\pi i x}$. Indeed the interval length $2U$ remains above $(X-U)^{5/8+.01}$ and below $(X-U)^{1-.01}$. Apply [Matomäki–Shao–Tao–Teräväinen, Theorem 1.1(ii), (1.6)][M] against each translated phase, with the filtered circle of degree two as in [E]. The estimate concerns $\Lambda-\Lambda^\sharp$, not $\Lambda-1$. The Cramér term $\Lambda^\sharp-1$ summed over any subinterval of length at most $h$ is $O_A(hP^{-A})$: in [E, §3] the Bonferroni rounding error before the normalizer is $X^{o(1)}$ independently of the length, and the main coefficient error gains arbitrarily many logarithms. Partial summation against the convolution kernel gives (10). Positivity and unit integral make the averaging of the translated phase estimates independent of $h$.

For $|a_m|,|b_n|\le1$ we claim, with $m\sim M_0$ meaning $M_0<m\le2M_0$,
$$
 \begin{split}
 \left|\sum_{m\le X^{.48}}a_m\sum_{n\ge1} f(mn-X)\right|&\ll UP^{-12},\\
 \left|\sum_{m\sim M_0,n\ge1}a_m b_n f(mn-X)\right|&\ll UP^{-12}
       \quad (H P^{500}\le M_0\le2\sqrt X).                         \tag{11}
 \end{split}
$$
For the first line use [E, §4, (5)]. Nonzero Poisson modes still truncate at $X^{.005}M_0/H$ on a dyadic interval: the loss $P^j$ after $j$ integrations by parts is harmless against $X^{-.005j}$ for sufficiently large fixed $j$. The separation and Plancherel bound are unchanged, and use (10) at zero.

For clarity here are parameters in the second line. Set
$A=M_0/H,\ B=U/M_0$, so $AB=L$ and $B\gg X^{.16}$. We have $L/H\le P^{-6000}$. By [E, (7)] it suffices to bound the rectangle sum there by $O(UL P^{-60})$. In its notation take shifts $|h'|\le20A,\ |j|\le10B$ and the function
$$
 G(x;a,b)=f(x)\overline{f(x+a)}\,\overline{f(x+b)}f(x+a+b).
$$
Dropping the second $m$ cutoff costs $O(UL/H)$; replacing the two perturbed arguments by those in $G(mn-X;mj,Xh'/m)$ costs $O(UL\cdot P L/H)$ by the first derivative bound. To replace the resulting discrete sum by an integral, take windows of length comparable to $V=M_0/(L P^{100})$. On each, the freezing cost divided by $U$ after summing the windows for fixed $h',j$ is $O(P^{-99})$; rounding their lengths costs $O(1/V)$ on the same scale. The nonconstant Fourier coefficients of the periodization in [E, §5] are bounded by
$C B(1+|\ell|/(AP))^{-3}$. Using the averaged elementary discrepancy bound [E, (10)], their total contribution divided by $U$ for these shifts is
$$
 \ll (AP)^{3/2}\sqrt{X/M_0^3}+AP^2/V
      =P^{3/2}\sqrt{L/H}+P^{102}L/H .
$$
All these errors suffice for the stated rectangle bound.

For the integral use [E, (11)], with frequency $\xi$ dual to $x$ and $a=mj$. Terms at $j=0$ have relative cost $O(1/B)$. Discard $|a|<UP^{-80}$ and $|\xi|>P^{80}/H$ as there, at relative cost $O(P^{-80})$: the latter uses
$\|(f(\cdot)\overline{f(\cdot+a)})'\|_2^2\ll UP^2/H^2$.
Approximate $\xi X/a$ by a reduced $c/d$ with $1\le d\le L/P^{160}$ and error at most $2P^{160}/(dL)$. For $d>P^{160}$ the geometric sum bound in [E, §6] divided by $L$ is
$$
 \ll (1+A/d)(B+d\log(2d))/L\ll P^{-150}.
$$
On the other arcs there are $O(P^{500})$ rationals, since $|\xi X/a|\le P^{160}$. The band width is $O(P^{160}/U)$; remove the quadratic phase $c x^2/(2dX)$ as in [E, §6]. Plancherel in $a$ after (10) gives $O(U^3P^{-1000})$ for the squared transform integrated over $a$ at each fixed frequency offset from that band centre. Multiplying by $O(L)$ for the kernel, $P^{80}/U$ for $1/|a|$, then by the width and number of bands, finishes (11). None of these steps uses a fixed positive power gap between $U$ and $X^{2/3}$.

### 4. The last two prime tests

In [E, (13)] expand by decreasing least prime factors down to $z_0=X^{1/(\log P)^2}$, stopping when the product first reaches $Y=X^{1/3+2\eta}$. Put $Z=X^{2/3-2\eta}$. The initial sum is $\sum_{p\ {\rm prime}} f(p-X)$. We recall why the first two kinds of terms have total cost $O(UP^{-6})$.

* Small-sieved terms have old product $m<Y$. Truncate inclusion-exclusion below $z_0$ through $\lceil100\log P\rceil$ factors; the resulting products are at most $Y X^{o(1)}<X^{.48}$ and each occurs at most once. The error estimate of [E, §7] gives $O(UP^{-10})$ (the factorial dominates $(2\log P)^j$ for $j$ at this cutoff by more than this amount, by Stirling's bound). Use the first line of (11).
* At a stop in $[Y,Z]$ the smaller dyadic scale after splitting at $\sqrt X$ is at least $Y/4\ge HP^{500}$. The history is determined by the product of the decreasing primes. Separating the comparison of last and residual least prime factors costs $O(P)$ in Fourier norm, with $O(P)$ dyadic intervals, as in [E]. Use the second line of (11).

For overshoots the three factors are prime and all belong to
$$
                      (X^{1/3-4\eta},2Y].
$$
Indeed the final prime exceeds $Z/Y$, the preceding product must be a single larger prime, and the residual is greater than one but at most $2X/Z=2Y$ with no smaller prime factor. We now save the **second** narrow factor, by sieving in both coordinates instead of sieving their product.

Fix the first prime $p$ in this range and use a dyadic range $Q<q\le2Q$ meeting it. Write $J=U/(pQ)$. Count the possible remaining pairs inside
$$
               Q<q\le2Q,\qquad |r-X/(p q)|\le2J .
$$
We have $J\gg X^{-.005}$ and $J\ll X^{.008}$. For any integers $1\le e_1,e_2\le X^{.001}$ the number of integer pairs with $e_1\mid q,\ e_2\mid r$ here is
$$
                   \frac{4QJ}{e_1e_2}+O(Q X^{-.014}).               \tag{12}
$$
To see this, write $q=e_1 w$ and sum the periodic count of integers within $2J/e_2$ of $X/(p e_1 e_2 w)$. Its mean is $4J/e_2$. After removing full periods only a circular interval remains, allowing endpoints or a singleton. Enlarge and shrink by $X^{-.015}$ at both ends, using the whole circle or the empty set if necessary, then convolve each bound with a smooth probability kernel supported in a circular interval of that radius about zero. The means change by $O(X^{-.015})$; the absolute coefficients are $O((1+|\ell| X^{-.015})^{-30})$. Their tail past $X^{.02}$ is $O(X^{-.1})$.

For $1\le\ell\le X^{.02}$ the phase in $w$ has second derivative comparable to
$$
        \lambda=\ell e_1^2 X/(p e_2 Q^3),\qquad
                       X^{-.36}\le\lambda\le X^{-.28}
$$
for large $X$. The second derivative estimate, for instance by the elementary proof of [Counting two-prime primitive weird numbers, §3][D], gives a bound
$$
 \ll (Q/e_1)\sqrt\lambda+1/\sqrt\lambda\ll QX^{-.13}
$$
for each exponential sum. This proves (12), including the $O(1+J)$ rounding cost at frequency zero. The moduli need not be coprime.

Apply two copies of the elementary upper sieve of [E, §3], of level $D=X^{.0001}$. Its coefficients $\lambda_a$ satisfy $\lambda_1=1,\ |\lambda_a|\le a$ and
$\sum_{a,b\le D}\lambda_a\lambda_b/[a,b]\ll1/P$.
The product of the two squared divisor sums majorizes the prime-pair test here. Formula (12) with two least common multiples therefore gives
$$
 \ll QJ/P^2+ D^8 Q X^{-.014}\ll U/(pP^2) .
$$
There are $O(\eta P)$ possible dyadic scales for $Q$, and
$\sum_p1/p\ll\eta$ on the indicated range by the same elementary upper sieve on each dyadic scale. Thus the total overshoot, using $\|f\|_\infty=O_\phi(1)$, is $O_\phi(\eta^2 U/P)$. This proves
$$
             \left|\sum_{p\ {\rm prime}} f(p-X)\right|
                                      \ll_\phi \eta^2 U/P .
$$

Finally $\int|\nu*\phi_h|^2=\int f\,d\nu$. The change from $\log p$ to $P$ costs $O(U^2/X)$ by the supremum bound. The endpoints of the support cost $O(HP)$, prime powers of exponent at least two $O(\sqrt X P^2)$ and the unweighted lattice $O(UP^{-12})$ by (11). All are $o(\eta^2 U)$ in (8). This proves (9).

### 5. Recovering the unsmoothed law

Return to (1). On either side of $X$ use the measures
$$
          \rho_- =P\sum_{p\ {\rm prime}}\delta_{X-p},\qquad
          \rho_+ =P\sum_{q\ {\rm prime}}\delta_{q-X}.
$$
Fix $B>10(1+b+1/a)$ and take smoothing length $h=H/P$. On $[-BU,BU]$ the densities $g_\pm=\rho_\pm*\phi_h$ satisfy
$$
              \|g_\pm\|_\infty\ll_B1,\qquad
              \int_{-BU}^{BU}|g_\pm(y)-1|\,dy\ll_B \eta U .         \tag{13}
$$
Apply (9) with $2BU$ in place of $U$, so the new complement is $H/(2B)$ and the new exponent loss is $\eta-(\log(2B))/P$ in (8). Our $h$ is admissible for large $X$. Cauchy's inequality gives the integral estimate; the lattice approximation error is $O(1/h)$, the prime-power error $O(P^2/h)$ and the change to $P$ in the prime weights $O_B(U/X)$ pointwise by the short upper sieve. The same sieve gives the supremum bound. From now on $\phi$ can be fixed once and for all.

Under $s=u/U,\ t=(u-v)/H$, ordinary area $du\,dv/X$ becomes $ds\,dt$ and $z=\{Ls^2-st\}$. On the box from §2, or on a slightly enlarged one keeping $s$ bounded away from zero, the normalized measure $g_-(u)g_+(v)\,du\,dv/X$ differs in total variation from $ds\,dt$ by $O_{a,b}(\eta)$. Indeed either coordinate, when fixed, leaves at most $O_{a,b}(H)$ length in the other one, so (13) and the common supremum bound apply.

We give the elementary error details for the cut and the unsmoothing. On a box as above, integration of a bounded Lipschitz function of $(s,t,\{Ls^2-st\})$ with the limiting indicator
$$
                   a\le s<b,\qquad t\ge0,\qquad
                          st/2<z<1/2-st/2                           \tag{14}
$$
differs by $O_{a,b}(1/L)$ from integration with a fresh uniform $z$. The same is true for bounded Lipschitz weights without the cut. Indeed for each fixed $t$, partition the $s$ axis into complete unit periods of $Ls^2-st$, with at most two unfinished ends in any subinterval. The periods have length $O_{a,b}(1/L)$; the reciprocal derivative varies by relative $O_{a,b}(1/L)$ on each. Freezing $s$ in the weight and the two endpoints of the $z$ interval incurs at most this order of relative-to-period-length error, even if the endpoints cross. This also bounds the area of a strip of width $\delta$ around any of the $s,t$ cutoffs, around $z=0$ on the circle, or around either moving endpoint in (14), by $O_{a,b}(\delta+1/L)$.

Pass now from $\rho_-\otimes\rho_+$ to the smoothed product by displacing each atom independently by at most $h$. On the enlarged box the coordinate changes in $s,t,z$ are all $O_{a,b}(1/P)$, using circular distance for $z$. A change between the exact test on an original prime pair and (14) on its displaced pair therefore places the **displaced** point in one of the indicated strips of width $O_{a,b}(1/P)$, by (7). This includes possible end atoms and the discontinuity of the representative of $z$; outside the enlarged box neither test contributes. In that box $p<q$ for the original primes automatically. By the supremum bound in (13), after normalization the mass thus lost or gained is $O_{a,b}(1/P+1/L)$. The Lipschitz error on the rest is $O_{a,b}(1/P)$, since the displaced mass on the enlarged box is bounded. Applying (13) and then the fresh-coordinate calculation proves (2), uniformly also for smaller intervals in $s$. Integration gives (3) and (4). $\square$

[E]: primitive-weird-numbers-in-every-large-dyadic-layer.md
[D]: counting-two-prime-primitive-weird-numbers.md
[M]: https://arxiv.org/pdf/2204.03754#page=3
