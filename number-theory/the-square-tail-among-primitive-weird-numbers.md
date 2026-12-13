# The square tail among primitive weird numbers
## Two pencils of primes and a power-saving remainder

> **导读**　只允许两种奇素因子时，几乎所有原始怪数的奇数部分都是无平方的。带奇平方的一小群还有更细的结构：除去有幂次节省的误差项，候选都在两簇显式线性素数对上，其中一个子族正好是围绕特定中心的哥德巴赫素数对。这里没有假定或证明这样窄的素对区间里一定有解。本文为研究稿，未经同行评议。

### 1. Statements and examples

Write $M=2^{k+1}-1,\ U=M+1$. A weird number n is abundant but not a sum of distinct proper divisors; it is primitive if no proper divisor is weird. Let $W_2(N)$ count primitive weird numbers

```math
2^k p^a q^b\le N,\quad p<q
```

with p and q **distinct odd primes**, $a,b\ge1$, and write $S_2(N)$ for those with $a+b>2$. We prove

```math
S_2(N)\ll \frac{N^{1/12}\log\log N}{(\log N)^2},
            \qquad W_2(N)\asymp\frac{N^{1/3}}{\log N}.              \tag{1}
```

The second estimate follows from the first by [the two-prime count][C]. Here we prove the first and, more precisely, a description by two families within a power-saving error. We do **not** count all numbers with a repeated odd prime and arbitrarily many other primes.

**Theorem.** Take $k\ge1,\ j\ge2$ and a positive integer $\ell$. Put $R=j(j-1)$. In either row below take z a positive **integer**, and require $p<q$ to be odd primes.

```math
\begin{array}{c|c|c|c|c}
  &z&p&q&n\\ \hline
  {\rm A}&(M+j)/\ell&U+z&\ell p-(\ell+1)j&2^kp^2q\\
  {\rm B}&(U-j)/\ell&M+z&\ell p+(\ell+1)j&2^kpq^2 .
\end{array}
```

Impose these further tests:

```math
\begin{array}{c|l}
 {\rm A}& \ell\ge2,\quad B=\left\lfloor
               \dfrac{R(p+1)+M}{q}\right\rfloor\ge1,
                 \quad R+B(\ell+1)j\le z,\\[4pt]
 {\rm B}& R(1+(\ell+1)j)<z .
 \end{array}                                                       \tag{2}
```

Every n obtained this way is primitive weird. Apart from
$O(N^{1/12-\delta})$ exceptions for some absolute $\delta>0$, this accounts for **every** number counted by $S_2(N)$. The exceptional estimate is an absolute error, not an assertion about relative density within the square tail.

In row B with $\ell=1$ the primes are $2U-1-j,\ 2U-1+j$. In particular distinct prime pairs with that midpoint within $U^{1/3}/2$ of it supply examples for large k. At $k=10,\ j=4$ we get $4091,4099$, giving
$70\,385\,835\,920\,384$ with excess 47156. Row A with
$k=12,\ell=9,j=8$ gives $9103,81847$, with $B=6$, and excess 436168. The primalities here can be checked by trial division through 286. Such square examples are not new as a phenomenon; in particular this last factorization is in [Amato et al., Table 5][AHMP].

If the symmetric prime pairs just specified number $\gg U^{1/3}/\log^2 U$ for every sufficiently large k then $S_2(N)\gg N^{1/12}/\log^2 N$, by using one layer $U\asymp N^{1/4}$ below the size cutoff. We do not assume or prove that prime-pair hypothesis. The unconditional upper bound and the power saving outside the two rows use no lower-bound sieve for pairs.

### 2. Two digits restrict a repeated prime

Set $\Delta(n)=\sigma(n)-2n$. By [the cube obstruction][O] it suffices to consider exponents $(2,1),(1,2),(2,2)$. As in that paper, every proper divisor must be deficient, $k\ge1,\ p>M$, and

```math
h=p-U,\quad s=q-U,\quad D=UM-hs>0.
```

In particular $1\le h<M$ since $s\ge h+2$, and $z=h$ or $h+1$ satisfies $z<M$ by parity. A representation of $\Delta(n)$ by proper divisors would represent n by taking complements; each available odd monomial can be used with any coefficient in $[0,M]$.

Start with a single square. For now make **no** assumption about j or $\ell$. Use the following parameters, distinct from the parametrization in the theorem:

```math
\begin{array}{c|cccc}
   &z&C&\epsilon&R\\ \hline
 {\rm A}\ (2,1)& p-U & M & 1 & Mp-zq\\
 {\rm B}\ (1,2)& p-M & U & -1& Up-zq.
 \end{array}                                                       \tag{3}
```

Thus $p=C+z+\epsilon$, $R=Cp-zq$, and R is even. We work out the excess in each case.

**A.** Direct expansion gives

```math
\Delta=R(p+1)+M-q,\qquad
            \Delta(2^kpq)=R+M-q<0.
```

Thus $R>0$,

```math
Mp/(z+1)<q<Mp/z,\qquad
         B=\lfloor\Delta/q\rfloor+1
           =\lfloor(R(p+1)+M)/q\rfloor .
```

Here $B\le M$: by cancelling p we have
$\Delta=p\Delta(2^kpq)+M(1+q)<Mq$. In particular $\Delta<pq$.
For $1\le m\le B$ put

```math
L_m=R(p+1)+M-mq=\Delta-(m-1)q.
```

Since $0\le L_m<Mq<Mp^2$, its leading digit of order $p^2$ is at most M. Either the units digit or the digit of order p in base p must exceed M, else the excess is represented. At most z indices can have a bad units digit, by distinctness modulo p.

We claim $B\le3z$. This is immediate for $z>M/2$. Otherwise $R/p<M/(z+1)$ by the lower bound on q. When we advance by z indices, the digit of order p changes, modulo p, by

```math
-M+i,\qquad 0\le i\le\lceil R/p\rceil
                                            \le(M+1)/2
```

because $zq=Mp-R$. The two circular distances $z+1+i$ and $M-i$ are both at least z. Thus both digits of order p cannot be bad at indices m and $m+z$. There are at most $(B+z)/2$ bad indices of this type, by separating indices modulo z. This proves the claim.

On the **last** $\min(z,B)$ indices, $L_m<zq<Mp$, so the units digit must be bad:

```math
1\le (R-mq)\bmod p\le z .                   \tag{4}
```

Only this short terminal segment will be needed for most of the argument.

**B.** This time

```math
\Delta=R(q+1)-z,\qquad
        \Delta(2^kpq)=R-z<0.
```

Write $B=R$, so $2\le B<z$. We have $q\asymp M^2/z$, and $\Delta<pq$. For each $1\le m\le B$ the amount

```math
L_m=\Delta-(B-m)q=mq+R-z
```

is nonnegative and $<zq<Up$. The coefficient of p upon division is at most M. Thus the bad units digit forces

```math
1\le(R+mq)\bmod p\le z-1.                  \tag{5}
```

**Converses.** In B, (5) for all the indicated m prevents every sum for the excess, since $\Delta<zq<pq$ and the only possible odd monomials are $1,p,q$. In A, (4) on the **full** range suffices, since $q^2$ is not available, $\Delta<pq$, and terms involving p do not affect the units digit.

In the two rows of (2), substitution into (3) gives exactly $R=j(j-1)$. In B the stated inequality gives (5), and in A the test gives (4) for every m. In both rows $p>M$ and $\Delta(2^kpq)<0$; B has positive excess, and in A the excess is nonnegative by $B\ge1$ and cannot vanish by (4). The upper bounds used in the converses follow as before. Cancelling the singly occurring prime leaves a deficient integer, as in [O, §1][O]. On cancelling 2 the divisor-sum ratio divided by 2 is at most
$(1-2/U)(1+1/U)^2<1$. All proper divisors are therefore deficient. This proves the direct assertion of the theorem.

### 3. The integer correction

Within one layer M work on dyadic bins $Z\le z<2Z,\ T\le B<2T$ with $Z,T\ge1$. All estimates have absolute implied constants. In either case A or B,

```math
q\asymp M^2/Z,\qquad T\ll Z,\qquad
          0<R\ll V:=MT/Z\ll M .                                    \tag{6}
```

For A the estimate on R follows by the definition of B; for B it is immediate. Write $q=\ell p+r$ with $|r|<p/2$. Then $\ell\asymp M/Z$. Define

```math
i=C-\ell z,\qquad w=r-(\ell+1)i .
```

The key identity, with no rounding error, is

```math
R=i(i+\epsilon)-wz,\qquad ip=zr+R .                   \tag{7}
```

We record two bounds:

```math
|i|\ll 1+Z/V,\qquad
   \#\{q\text{ in the bin for fixed }p\}
                                      \ll \min(T,1+Z/T).           \tag{8}
```

When $B,z\ge2$, (4) or (5) has $\min(B,z)\gg T$ consecutive residues in a common interval of length less than $p/2$. They step by r or $-r$ as ordinary integers, proving $|r|\ll Z/T$, hence the first bound by (7). For $z=1$ the first bound follows from $|r|<p/2$; for $B=1$ use (4) to give $|r|\le R+z$, again sufficient. At fixed p there are only $O(1)$ possible $\ell$, since $q=Cp/z+O(M/z)$. This gives $O(1+Z/T)$ choices when $B,z\ge2$.

For $O(T)$ choices, fix B. In case B this determines q. In A the last index in (4) requires

```math
1\le (-(z+B)q)\bmod p\le z .
```

The possible q lie in an interval of length $O(M/z)$, so the progression before reduction travels only $O(M)$, crossing $O(1)$ translates of the target interval. Each translate admits at most one q, since the step exceeds z. This completes (8), including $z=1$ or $B=1$.

Fix a sufficiently small absolute $c_0>0$. First take bins where $V\ge c_0 Z$. Then $|i|=O(1)$, so $z\mid C-i$ gives $M^{o(1)}$ choices by the elementary divisor bound. Here and below bounded M can always be omitted in estimates. The bound used is $\tau(m)\le m^{o(1)}$ as m grows: for any fixed $\gamma>0$, $a+1\le p^{a\gamma}$ for large p, and the finitely many remaining primes cost bounded factors. Now (8) bounds the bin count by

```math
M^{o(1)}\min(\sqrt Z,M/Z)\le M^{1/3+o(1)}.                 \tag{9}
```

Indeed $Z/T=M/V\ll M/Z$. This also shows a power saving relative to $M^{1/3}$ when $Z\ge M^{.998}$.

Henceforth $V<c_0 Z$. Choose $c_0$ small enough that $R< Z/10$ in (6). Then $w\ge0$ in (7), by integrality and $i(i+\epsilon)\ge0$.

**The zero correction.** Suppose $w=0$. Then

```math
|i|\ll\min(\sqrt V,Z/V)\ll Z^{1/3}.
```

In particular $R=o(M)$, and in A every $L_m<Mp$, so (4) holds for **all** m. In either case $|r|<p/2$ and $z<p/2$, and $R<p/2$ for large M. We may therefore read the conditions as ordinary inequalities on $R\mp mr$: at $m=1$ wrapping to the allowed interval is impossible, and the subsequent consecutive values must stay on the same lift.

In B this forces $r>0$, since $R+Rr$ must be positive. Thus $i=j\ge2$, and the last inequality is just the one in (2). In A, if $i>0$, the condition $R>r$ gives $i>\ell$, using $R=i(i+1),\ r=(\ell+1)i$. Then $q<(\ell+1)p$ gives $B\ge i+1$, contradicting $R>Br$. So $i=-j,\ j\ge2$ and (4) at B gives the first row of (2); $q>p$ forces $\ell\ge2$.

Thus zero correction produces only the stated pencils. This already costs $O(M^{1/3+o(1)})$ per bin, by $z\mid C-i$, with q determined. We sieve the pencils in §6.

### 4. Nonzero correction and curvature

In the remaining bins with $w>0$ we have

```math
1\le w\le W:=C_1 Z/V^2
```

for an absolute $C_1$, by (7)–(8). Each fixed R has only $M^{o(1)}$ possibilities since $z\mid MU-R$, and R determines q given z. On the other hand for fixed $\ell,w$ the quadratic

```math
i^2+(\epsilon+w/\ell)i-wC/\ell=R                        \tag{10}
```

has $O(1+V/\sqrt{wZ})$ possible integer arguments, by its two inverse branches on the positive range. Summing over w costs
$O(W+V\sqrt{W/Z})=O(W)$ per $\ell$. Thus each bin has at most

```math
M^{o(1)}\min\{V,(M/Z)W\}\ll M^{o(1)}\min\{V,M/V^2\}
                                  \le M^{1/3+o(1)}                 \tag{11}
```

solutions. We need a genuine power saving in this estimate when $Z\ge M^{.998}$. By (11) we can then assume

```math
M^{1/3-.002}\le V\le M^{1/3+.002}.
```

Now $\ell\ll M^{.002}$ and $W\le M^{.339}$ for large M. The terms $w\le M^{.319}$ in (10) cost $O(M^{.319}+1)$ per $\ell$, by the same summation. On a dyadic interval $Y\le w<2Y$ in the remaining range, one of the functions

```math
f_\pm(w)=-\frac{\epsilon+w/\ell}{2}
       \ \pm\sqrt{\frac{(\epsilon+w/\ell)^2}4+wC/\ell}
```

has distance $O(V/\sqrt{YZ})\le M^{-.30}$ to an integer. Split the first or last interval at the endpoints of the range if needed. A bounded change of factors in the inequalities $M^{.319}\le Y\le M^{.339}$ is immaterial.

On $[Y,3Y]$ the third derivative of either branch has constant sign and magnitude comparable to

```math
\lambda=\sqrt Z\,Y^{-5/2},
                   \qquad M^{-.36}\le\lambda\le M^{-.29}.
```

For example scale $w=Yt$, pull $\sqrt{YC/\ell}$ out of the square root, and the remaining function tends to $\sqrt t$ with three derivatives on $[1,3]$, since $Y/(\ell C)=o(1)$ and $\ell/(YC)=o(1)$.

Here are details of the discrepancy estimate. Write $e(u)=\exp(2\pi i u)$. For $1\le v\le M^{.03}$ and either branch f,

```math
\left|\sum_w e(vf(w))\right|\ll YM^{-.04},     \tag{12}
```

where the sum can be restricted to any subinterval of the dyadic range. Extend its summands by zero and average over $H=\lfloor M^{.08}\rfloor$ translates. Cauchy–Schwarz, followed by expansion, bounds the square after division by $Y^2$ by a constant times

```math
H^{-1}+\frac1H\sum_{a=1}^H
           \left(\sqrt{va\lambda}+\frac1{Y\sqrt{va\lambda}}\right).
```

Indeed the differenced phase $v(f(w+a)-f(w))$ has second derivative comparable in absolute value to $va\lambda$; apply the second derivative estimate proved in [C, §3][C]. Here $va\lambda\le M^{-.18}$ and $Y\sqrt{va\lambda}\gg M^{.139}$, proving (12).

For $J=\lfloor M^{.03}\rfloor$ the nonnegative function

```math
J^{-2}\left|\sum_{v=1}^J e(vt)\right|^2
```

is bounded below by a positive constant within $M^{-.30}$ of integers, has constant coefficient $1/J$, and has Fourier coefficient sum one. Apply it to each branch using (12). This gives $O(YM^{-.03})$ candidate w per $\ell$, with at most one i per branch and w. Together with the smaller w and the ranges already covered by (11), we have proved that all the nonzero-correction terms for $Z\ge M^{.998}$ in this section cost $O(M^{1/3-.001})$ per bin.

### 5. Two squares

For $2^kp^2q^2$, keep $h,s,D$ from §2. Put

```math
H=h(p+1)+1,\quad F=M(p^2+p+1)/H,\quad E=D(p+1)-s .
```

Here $\Delta(2^kp^2q)=H(F-q)<0$, so

```math
0<\Delta=qH(F-q)+HF=E(q+1)-H,\qquad
    F<q<F+1,\quad Mp/h-F=MU/(hH).                                \tag{13}
```

Thus q is unique given p. Put $B=\lfloor\Delta/q\rfloor+1$; since $q-F>0$, (13) gives $B\le H$.

We give a window argument which takes account of a potential problem: if one subtracts a large multiple $bq$ from the excess, b itself may exceed M. It does not automatically define an available coefficient.

First suppose $B<4h$. By (13), $E\ll h$, and

```math
D=(s+E)/(p+1)\ll M/h,\qquad
   |M-(D+1)h|\ll 1+h^2/M.                                         \tag{14}
```

For the second bound use $q=(D+1)p+D-h-E$,
$Mp-hq=D-h$, and the first bound. For $h\ge M^{2/3}$ count the possible values of D, each giving $M^{o(1)}$ possibilities since $h\mid MU-D$. For $h<M^{2/3}$ count the possible values $v=M-(D+1)h$, using $h\mid M-v$. Either way the cost is $O(M^{1/3+o(1)})$.

Suppose now $B\ge4h$. As usual let $q=\ell p+r,\ |r|<p/2$. The cases of bounded h or bounded $|r|$ cost $M^{o(1)}$, with any fixed bound: h determines q, and for bounded r,

```math
|M-\ell h|\le h(|F-Mp/h|+1+|r|)/p\ll1
```

by (13), so use the divisor bound. We may therefore assume both h and $|r|$ larger than any absolute threshold used below.

For $0\le a\le M$ set

```math
b_a=\lfloor(\Delta-a p^2)/q\rfloor .
```

Whenever $b_a\ge h-1$, test the h consecutive values
$b=b_a-h+1,\ldots,b_a$. For all of them

```math
0\le b<H,\qquad
    0\le\Delta-ap^2-bq<hq<Mp+h<Up.
```

If $b\bmod p\le M$, then $b=b_0+b_1p$ has both digits at most M since $H-1=h(p+1)$. So $bq$ is available using q and pq. The residual amount now **must** have residue greater than M modulo p, else we represent it using 1 and p, disjoint from $p^2,q,pq$. Hence on each consecutive run of b with $b\bmod p\le M$ the residual residues step by $-r$ within an interval containing just h integers, as in §3. There are at most two such runs in the window; their total length is $O(1+h/|r|)$.

Consequently modulo p, each h-window lies except for $O(1+h/|r|)$ points in the same h-element arc $\{M+1,\ldots,p-1\}$. Since $2h<p$, two arcs of length h overlapping in $h-e>0$ points have their endpoints at circular distance e. Comparing to the zeroth window gives

```math
\operatorname{dist}(a p^2/q,p\mathbb Z)
                       \ll 1+h/|r|                                \tag{15}
```

for all these a, allowing one unit for the floors.

In particular $a=1$ is available: $q>F,\ F\ge Mp/h-M/h^2$ implies $p^2/q<3h$ for large h and M. Since also $p^2/q\gg h$ by (13), the nearby multiple in (15) must be p, and $q/p$ is arbitrarily close to 1 by taking the absolute thresholds sufficiently large. Therefore $r=q-p>0$ and

```math
p-p^2/q\asymp r,\qquad r^2\ll h.
```

Here $r\ll1+h/r$ gives the latter bound. We have $h\asymp M$ by (13), and $M-h\ll r+1$ since $Mp/h-q=O(1)$.

If $r\le M^{1/3}$, this already restricts h to $O(M^{1/3})$ values. Otherwise $D\ll M^{1/3}$ as follows. We can omit bounded D, and now $s=O(M)$, $H=O(M^2)$ and $q\asymp p\asymp M$. Thus
$D=O(M)$ and $B=Dp+O(D+M)\gg Dp$ by (13). In particular all integers $0\le a\le cD$ are allowed for a sufficiently small absolute $c>0$. Every multiple $a(p-p^2/q)$ in this range is within $O(h/r)=o(p)$ of $p\mathbb Z$ by (15). The step is itself $O(h/r)$, so they all stay near zero on the real line: no step can cross the intervening gap. Hence $Dr^2\ll h$, proving the assertion. Again $h\mid MU-D$ completes the count. In total the two-square case costs $O(M^{1/3+o(1)})$ in a layer.

### 6. Sieve on the pencils and total cost

In the two pencils the parameter j satisfies

```math
j^3\ll z\ll M/\ell .
```

In B this follows directly from (2). In A we have $B\ge R/(2\ell)$ since the quantity being rounded down is at least one and at least $R/\ell$. Now (2) gives the first inequality, and $z=(M+j)/\ell$ gives the second. When $\ell\ge M^{.01}$, count j and then use $z\mid M+j$ or $z\mid U-j$, for a cost $O(M^{.33+o(1)})$.

For $\ell<M^{.01}$, the first prime p is in an interval of length

```math
Y=C_2 M^{1/3}\ell^{-4/3}\ge M^{.31}
```

with an absolute constant $C_2$ large enough. The second prime is

```math
q=K-\ell^2p,\qquad
          K=(\ell+1)(\ell(C+\epsilon)+C),                           \tag{16}
```

by substitution from either row. We bound the number of prime pairs on this interval by
$O(Y\log\log M/\log^2 M)$, uniformly in $\ell$.

Here are details for the possible common local factors in (16). Use odd primes $v\le D_0=M^{.01}$, forbidding the two root classes of the forms except at primes dividing $\ell K$, where we forbid just the root class of p. Thus our prime pairs avoid all these classes. Write $g(v)=2/v$ or $1/v$ respectively, $b(v)=g(v)/(1-g(v))$, and extend multiplicatively to odd squarefree indices. Put

```math
G=\sum_{d\le D_0} b(d),\qquad
 y_d=\mu(d)b(d)/G,\qquad
 g(d)\lambda_d=\sum_{d\mid i,\ i\le D_0}\mu(i/d)y_i ,
```

summing only on these indices, with $\mu$ the Möbius function. As in [the existence paper, §3][E], $\lambda_1=1,\ |\lambda_d|\le d$. Sum over the interval the square of the sum of $\lambda_d$ over d for which p falls in a forbidden class at **every** prime dividing d. Expansion and the Chinese remainder theorem give

```math
\le Y\sum_{d,i}\lambda_d\lambda_i g([d,i])+O(D_0^6)
          =Y\sum_h y_h^2/b(h)+O(D_0^6)=Y/G+O(D_0^6).
```

Indeed the rounding cost per pair before the weights is at most $[d,i]$, and the diagonalization uses $1/g(m)=\sum_{h\mid m}1/b(h)$.

To bound G below, take all subsets of the odd primes through $D_0^\xi$ with sufficiently small fixed $\xi>0$, weighted by b. Under the normalized product weights the mean log of their product is $\sum g(v)\log v\ll \xi\log D_0$ by Chebyshev's estimate, so at least half the weight has product at most $D_0$. By [Mertens' estimate][M],

```math
G\gg\prod_{3\le v\le D_0^\xi}(1-g(v))^{-1}
       \gg(\log M)^2\prod_{\substack{v\mid\ell K\\v>2}}
                                  (1-1/(v-1))
       \gg \frac{\log^2 M}{\log\log M},
```

with products over primes. Indeed the last factors differ from $1-1/v$ by a convergent positive product of ratios; primes through $\log M$ cost at most $O(\log\log M)$ in the reciprocal, and the others a bounded factor since $\ell K=M^{O(1)}$. This proves the sieve bound. Sum the convergent series $\sum_\ell\ell^{-4/3}$ to obtain, in each layer, a bound of order $M^{1/3}\log\log M/\log^2 M$ for both pencils together.

It remains to check the cutoff N, including the power saving. The two-square case has $n\gg M^5$ and costs $O(N^{1/15+o(1)})$. The single-square bins have $n\gg M^5/Z$ by (6). From (9), (11) and the zero-correction bound they cost $O(M^{1/3+o(1)})$ in a layer, even including the logarithmic number of bins. Those with $Z<M^{.998}$ thus cost

```math
O\left(N^{1/(3\cdot4.002)+o(1)}\right).
```

For larger Z, all contributions outside the pencils cost $O(M^{1/3-.001+o(1)})$ in a layer, by (9) and §4. Summing up to $M\ll N^{1/4}$ gives a power saving here too; for instance $\delta=10^{-5}$ works in the theorem. Finally sum the sieve estimate on the pencils up to this same cutoff, a geometric sum with logarithmic factors. This proves (1). $\square$

[C]: counting-two-prime-primitive-weird-numbers.md
[O]: no-odd-cube-with-two-odd-primes.md
[E]: primitive-weird-numbers-in-every-large-dyadic-layer.md
[AHMP]: https://arxiv.org/pdf/1802.07178#page=14
[M]: https://arxiv.org/pdf/math/0504289#page=4
