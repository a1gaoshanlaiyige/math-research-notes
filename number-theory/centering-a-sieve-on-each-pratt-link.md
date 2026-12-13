# A quasipolynomial bound in the double logarithm for Pratt height
## Centering a sieve separately on each link

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　几乎所有素数的 Pratt 树高度、几乎所有正整数的 Carmichael 迭代次数，都小于对数的任意固定正次幂。关键并非继续放大筛模，而是把素数链限在一条窄带里，再对每一条边单独减去大素数筛的均值。许多边同时带有中心化项时，先对乘子求和，再对起点取均方。每个出现的大筛素都要再次出现；再次出现时，或者多付一次素数倒数，或者迫使一个新乘子只剩一个剩余类。这个估计可以带着任意稀有的下层事件向上传递。本文不假设素数在大模算术级数中的分布，也没有证明猜测的双对数正常阶。

### 1. Statement and local objective

Write $q\prec p$ for primes with $q\mid p-1$. Let $H(p)$ count vertices of a longest path from $p$ down to $2$. Let $\mathcal L(n)$ be the number of iterations of Carmichael's function $\lambda$ to reach $1$ from $n$. Use natural logarithms and write
$$
        L=\log X,\qquad T=\log L,\qquad D=\exp((\log T)^2).
$$

**Theorem 1.** There is an absolute constant $C$ such that for sufficiently large $X$,
$$
 \#\{p\le X:H(p)>D^C\}\ll\frac X L e^{-D},\qquad
 \#\{n\le X:\mathcal L(n)>D^C\}\ll X e^{-D}.                        \tag{1}
$$
In particular either height is at most $(\log X)^\epsilon$ for every fixed $\epsilon>0$, with exceptional proportions smaller than any fixed negative power of $\log X$ in the respective populations. Outside the integer exception every word in Euler's $\varphi$ and Carmichael's $\lambda$ of length at least $D^C$ yields an integer with no prime factor above $\exp(D^C)$.

For the benchmarks in this notation see [Ford, Konyagin and Luca, Theorem 4](https://arxiv.org/pdf/0904.0473#page=5) and [Harland, Corollary 4](https://arxiv.org/pdf/1203.4791#page=3). Our inputs from [Two thirds for the height of a Pratt tree](two-thirds-for-the-height-of-a-pratt-tree.md), denoted by [M], are the elementary single-chain case of its sieve and the final integer transfer. The present argument does not need the improvement to the sieve level in [Past two thirds](past-two-thirds-by-sieving-a-forest-of-inverses.md). We use a single path and sieve its vertices separately, allowing a much smaller fixed band width.

Fix a sufficiently large absolute constant $A$ and put $\delta=1/(100A)$. In the proof absolute constants independent of $A$ are specified when needed to make this choice. For a sufficiently large $w$ write
$$
 t=\log w,\qquad K=w^{1/25},\qquad (1+\delta)w\le L,\qquad
 \mathcal I=\{q:e^w<q\le e^{(1+\delta)w},\ q\ \text{prime}\}.
$$
Write $\mu(E)=\sum_{q\in E}1/q$ on primes. For $q\in\mathcal I$ define
$$
        a_k(q)=\sum_{q=q_0\prec q_1\prec\cdots\prec q_k\in\mathcal I}
                             q/q_k,\qquad a_0(q)=1 .
$$
We will prove the following two estimates, uniformly for integers $1\le k\le\delta w/K^6$ and **arbitrary** $E\subset\mathcal I$:
$$
 \begin{split}
  \sum_{q\in\mathcal I}\frac{a_k(q)}q&\le \exp(O(t)-k),\\
  \sum_{q\in E}\frac{a_k(q)}q
      &\le \exp(O(t)-k)\mu(E)^\theta +\exp(-w/K^5),\\
       \theta&=1-\frac{10\log t}{\log K}.
 \end{split}                                                       \tag{2}
$$
The second line is the main point. The cost of propagating an exceptional set through $O(T)$ such bands, with $w$ changing geometrically, is a power at least $D^{-O(1)}$. By contrast a fixed power less than one per band could eventually leave only $L^{-O(1)}$.

For these estimates put
$$
       R=\delta w/k\ge K^6,\qquad \rho=1/R,\qquad
       z=\exp(R/K),\qquad r_0=2\lceil100 t\rceil,\qquad
       u_*=\lceil 4r_0\log z\rceil .
$$
For a path write
$$
    f_0(q)=q,\quad f_i(q)=m_i f_{i-1}(q)+1=A_i q+B_i,\quad
    A_i=m_1\cdots m_i,\quad R_i=\frac{B_i}{A_i}
              =\sum_{j=1}^i\frac1{A_j}.                              \tag{3}
$$
Here $m_i\ge2$, $\sum_i\log m_i\le\delta w=kR$ and $q/q_k\le\prod_i m_i^{-1}$. Call an index small when $\log m_i<u_*$, and write $a_{k,r}$ for the restriction to paths with exactly $r$ small indices. We take $q$ integral in (3); in discrepancy estimates it need not be prime.

### 2. A first estimate charging small multipliers

We have
$$
         \sum_{q\in\mathcal I}\frac{a_{k,r}(q)}q
                      \le \exp(O(t)-3k) K^{-r/2}.                   \tag{4}
$$
Here and below an $O(t)$ cost absorbs the $O(1+w)$ dyadic ranges $Q/2<q\le Q$ needed to cover the band, with $e^w\le Q\le e^{(1+\delta)w}$.

For details apply [M], §2 (6), **on the single path** with the local parameter $X'=e^{(1+\delta)w}$ in place of $X$. Thus $w\ge(\log X')^{1/2}$ as required there. Write $T'=\log\log X'=t+O(1)$ and use the small sieve level $z'=(\log X')^{10}$ and $W'=\prod_{p\le z'}(1-1/p)$ of that estimate, unrelated to $z$ in our present proof. The total multiplier log is below $w$, and $k+1\ll w/K^6$ lies below the permitted range. For $k$ above an absolute constant the bound per dyad after division by $Q$ is
$$
 S_{z'}\left(\frac{2k}{ew}\right)^k
         \exp(O(T'+\sqrt k+k^2 T'/w)) + e^{-16kT'}.
$$
Here $S_{z'}$ is the mean of the product of the unit tests on the $k+1$ forms divided by $(W')^{k+1}$, with the root uniform modulo the product of the primes up to $z'$. The additive error summed with the path weights is at most $e^{-16kT'}(1+\delta w)^k$, which suffices by $T'\ge 10\log K$ even at the bottom.

In the main term tilt by
$$
                    \prod_i m_i^{-1}\le e^k\prod_i m_i^{-1-\rho}.
                                                                         \tag{5}
$$
Sum backwards in the auxiliary unit tests as in [M], (4)–(5): on a surviving parent exactly one residue per prime is forbidden. A normalized multiplier sum is at most $(1+o(1))R$, uniformly in the residues. With $\log m_i<u_*$ it is at most
$$
              O\big((T')^2\log T'+u_*\big)
                           \le R K^{-3/4}.
$$
Indeed sum trivially up to $\exp(10^4 T'\log T')$, and then by the even inclusion-exclusion and partial summation of [M], (4). Since $R\ge K^6$ the displayed inequality is uniform. Allowing $2^k$ choices of the small indices gives the main bound
$(4\delta)^k K^{-3r/4}\exp(O(t+\sqrt k)+o(k))$, sufficient for (4). Bounded $k$ costs only $e^{O(t)}$ trivially, absorbing $K^{r/2}$. This proves (4), and summing proves the first line of (2).

### 3. Two tests per link

We now treat a fixed pattern of small indices. Use (5) and allow all multipliers separately in $2\le m_i\le e^{\delta w}$ with the prescribed flags. No joint product restriction remains. We construct nonnegative majorants of the primality tests when all forms are actual band primes. We do **not** sieve the root.

**Low primes.** For a nonsmall index take the cutoff $z_i=z$. For a small one put $u=\lfloor\log m_i\rfloor$ and use $z_i=\min(z,\exp(u/(4r_0)))$. For each prime $p\le z_i$ exclude exactly one class of $m_i$, namely $-1/f_{i-1}(q)$ if the parent is invertible modulo $p$, and zero otherwise. Put
$$
    U_i=\sum_{\substack{S\subset\{p\le z_i\}\\|S|\le r_0}}
              (-1)^{|S|}\prod_{p\in S}{\bf1}_{\text{exclusion at }p}.
$$
These factors are nonnegative by even Bonferroni and equal one on solutions. Uniformly given $q$ and the earlier multipliers,
$$
 \sum_{m_i}m_i^{-1-\rho} U_i\ \le\
 \begin{cases}
   C_0 K & \text{nonsmall},\\
   C_0 t^2 & \text{small},
 \end{cases}                                                       \tag{6}
$$
with an absolute $C_0$.

To check this for arbitrary $2\le y\le z$, the Bonferroni polynomial up to $y$ has mean $\ll1/\log y$ and discrepancy at most $O(y^{r_0+1})$ on any multiplier interval. In fact the omitted tail in the product is at most $\sum_{j>r_0}(\sum_{p\le y}1/p)^j/j!$. 
By Mertens $\sum_{p\le y}1/p\le t+O(1)$, so this error is $O(e^{-10t})$, smaller than $1/\log y$. The discrepancy follows termwise from the Chinese remainder theorem. In the nonsmall range partial summation therefore costs $O(R/\log z+z^{r_0+1}e^{-u_*})\ll K$. For small multipliers sum trivially for $u<4r_0\log 2$ (the cutoff there is below 2), and then in each log unit use $O(r_0/u+e^{-u/2})$. Indeed $u<u_*$ implies $u\le4r_0\log z$, and $\log(2+u_*)\ll t$. This proves (6).

**High primes.** Use these only on nonsmall indices. Let $\mathcal D$ consist of squarefree $d\le e^{AR}$ with all prime factors greater than $z$. Put
$$
  G=\sum_{d\in\mathcal D}1/\varphi(d),\qquad
  Y_{p,i}=\frac{1/p-{\bf1}_{p\nmid A_i,\ p\mid f_i(q)}}{1-1/p},
  \qquad \Lambda_i=G^{-1}\sum_{d\in\mathcal D}\prod_{p\mid d}Y_{p,i}.
$$
Since $AR\le w/100$, $\Lambda_i=1$ on every solution. Given the multipliers, denote the expectation in independent uniform root residues at the primes by $\mathbb E_*$. Split
$$
            \Lambda_i^2=C_i+V_i,\qquad C_i=\mathbb E_*\Lambda_i^2 .
$$
We claim, for absolute $C_1$,
$$
   C_i\le C_1/(A K),\qquad
        |V_i|\le\exp(O_A(Kt))\quad(1\le q\le e^{2w}).                    \tag{7}
$$
The second estimate will also be used in the coefficient version below.

Indeed $G\gg AK$: restrict the Euler factors to $z<p\le e^{AR/4}$, whose product is $\gg AK$ by Mertens. The normalized mean of $\log d$ there is $\sum(\log p)/p\le AR/4+O(1)$, so at least half the mass lies below the cap. For $p\nmid A_i$, $Y_{p,i}$ has zero mean and second moment $1/(p-1)$. For $p\mid A_i$ it is the constant $1/(p-1)$. Grouping the sum by the product of its nonsuppressed primes thus gives
$$
             C_i\le G^{-1}\prod_{p\mid A_i,\ p>z}(1+1/(p-1))^2
                      \le (1+o(1))/G ,
$$
by orthogonality and $\log A_i\ll w^2$. For a pointwise bound on $\Lambda_i$, separate primes actually hitting the form from the rest. There are $O(w^2)$ prime divisors of any form value here, and at most $AK$ primes in d. Thus the number of possible hitting subsets is at most $\exp(O_A(Kt))$. Their local factors have magnitude at most one; the remaining factors sum absolutely to at most the full product $\prod_{z<p\le e^{AR}}(1+1/(p-1))\ll AK$. This proves (7).

For later use put
$$
      X_{p,i}={\bf1}_{p\nmid A_i}
                   \left({\bf1}_{p\mid f_i(q)}-1/p\right).
$$
We have the expansion
$$
 V_i=\sum_{S\ne\varnothing} b_i(S)
                          \prod_{p\in S}X_{p,i},\qquad
 \prod_{p\in S} p\le e^{2AR},\quad |S|\le 2AK,\quad
 |b_i(S)|\le\exp(O_A(K+t)).                                       \tag{8}
$$
Only primes $z<p\le e^{AR}$ occur. The coefficients may depend on the multipliers, not the root. Indeed $Y_{p,i}$ and $Y_{p,i}^2$ are a constant of size $O(1/p)$ plus $O(1)$ times $X_{p,i}$. Expand the two divisors in the square. On S there are at most three choices per prime, and the constant factors off S sum absolutely at cost $\prod_{z<p\le e^{AR}}(1+O(1/p))$. The empty set contributes exactly $C_i$.

### 4. Many centered links

Fix a small-index pattern. For a subset $I$ of nonsmall indices define
$$
 F_I(q)=\sum_{\boldsymbol m}
   \left(\prod_{i=1}^k m_i^{-1-\rho}U_i\right)
      \left(\prod_{i\in I}V_i\right)
      \left(\prod_{i\notin I,\ i\ {\rm nonsmall}} C_i\right).
$$
The ranges here are the independent ones of §3. For a dyad $Q/2<q\le Q$ with $e^w\le Q\le e^{(1+\delta)w}$ we claim
$$
 |I|\ge k/(Kt^2)
   \quad\Longrightarrow\quad
 \frac1Q\sum_{Q/2<q\le Q}|F_I(q)|^2\le \exp(-w/K^4).                \tag{9}
$$
The mean in (9) is over **all integers** in this range. Two copies of a multiplier at the same position are separate summation variables.

**Complete averages suffice.** Expand the square. In its two paths together the low tests have at most $\exp(O(k(r_0+1)\log z))=\exp(o(w))$ terms, each a bounded function of the root modulo a product of small primes. Expand (8) as well. There are at most $\exp(4AkR)$ choices of all the sets, since each set is specified by its product. The joint modulus of each term is at most
$$
                \exp(4AkR+2kr_0\log z)=\exp(w/25+o(w)).
$$
The average of a bounded periodic function divided by $Q$ differs from its complete average times the relative interval length by at most twice the period divided by $Q$, when the bound is one. Coefficients in (8) and the total multiplier weights cost $\exp(O_A(k(K+t)))=\exp(o(w))$. Thus replacing the full square by its complete average with the interval length factor costs at most $\exp(-w/2)$. The inequality $R\ge K^6$ is used here and below.

In the complete average the entire low-prime factor separates from all high primes. For **fixed** multipliers the mean of the product of the $2k$ low factors is nonnegative and at most $\exp(O(k t^2))$. Indeed compare its complete average alone with an interval average over the same integers, by the preceding discrepancy estimate for just the low terms. On this interval every forbidden prime at i divides $m_i f_i(q)$, which has logarithm $O(w^2)$, so the truncated polynomial has pointwise magnitude at most $(1+C w^2)^{r_0+1}$. This argument does not require any primitivity or nonsingularity of the fixed forms.

**Cost of a repeated prime.** Use a label for each of the two copies of every index in $I$, ordered first by path and then by increasing position. Put $l=|I|$. In (8) a prime must occur in at least two labels, since a single $X_{p,i}$ has mean zero. For each occurring p let $S_p$ denote its set of labels, $j_p=|S_p|\ge2$. Let
$$
                     M=\sum_p j_p,\qquad 2l\le M\le4AKl .
$$
If any involved slope vanishes modulo p the local contribution is zero. Otherwise expand the centered factors for p by choosing a subset $B_p\subset S_p$ as hits, and constants $-1/p$ at the others. If $B_p$ is nonempty the absolute averaged contribution is at most
$$
           \frac1p\, p^{-(j_p-|B_p|)}
         \prod_{i\in B_p\setminus\{a_p\}}
                      {\bf1}_{R_i\equiv R_{a_p}\pmod p},
            \qquad a_p=\min B_p .                                 \tag{10}
$$
Here the ratios $R_i$ use the path of the specified label. Formula (10) follows because all the hits must prescribe the same root residue. For empty $B_p$ the contribution is $p^{-j_p}$. Thus after extracting $1/p$ there are exactly $j_p-1$ charges, each either another $1/p$ or one ratio congruence at a later label. This calculation includes modulus primes occurring at the same position on the two paths, even when the corresponding rational ratios happen to coincide.

For a label with a congruence, keep one such congruence. Given all earlier multipliers, it allows at most one class of its own multiplier modulo the corresponding prime: by (3)
$$
        R_i= R_{i-1} + 1/(A_{i-1} m_i)
$$
in that path, and all relevant denominators must be units. If a required earlier denominator is not a unit, the term is zero. The label is nonsmall, hence its tilted sum in that class is at most
$$
                 e^{-u_*}+ R/p\ \le\ 2R/z .
$$
This follows by comparison with the integral of $t^{-1-\rho}$, including a first term at the lower cutoff. The unrestricted sum is at most R. We may therefore multiply the savings, by summing the multipliers in reverse order after bounding the coefficients and low factors absolutely as above. There are at most $2AK$ congruences charged to any one label, and $\sum_p(j_p-1)\ge M/2\ge l$. The extra factors $1/p$ each save at least $1/z$. Consequently, for this fixed incidence and hit pattern with the primes specified, the bound including the multiplier sums is
$$
            \exp(O_A(k(K+t^2)))\, z^{-l/(2AK)}
                                      \prod_{p\ {\rm used}}\frac1p . \tag{11}
$$
An immaterial factor $2^{2k}R^{2k}$ is included. There is no requirement that the primes charged at one label yield independent constraints.

Order the distinct used primes increasingly. Listing their label sets and hit subsets costs at most $\exp(O_A(kKt))$: there are at most $4AKk$ incidences, each described by a label, a hit bit and a separator, with $\log(2+k)=O(t)$. Summing the reciprocal factors in (11) costs at most $(1+\sum_{p\le e^{AR}}1/p)^{4AKk}$, absorbed in the same bound. Finally
$$
 \frac{l\log z}{2AK}\ge\frac{\delta w}{2AK^3t^2},\qquad
             kKt\le \delta w t/K^5 .
$$
These estimates prove (9), absorbing the complete-average error as well.

### 5. Returning to an arbitrary test on the root

For the fixed pattern the path majorant on an actual root is $e^k\sum_I F_I(q)$ by (5). When $|I|\ge k/(Kt^2)$, (9) and Cauchy give a cost at most $O(\exp(-w/(2K^4)))$ per dyad for the reciprocal sum of $|F_I(q)|$, even restricted to $E$. The $e^k$, dyad count and $3^k$ pattern and subset choices together cost only $\exp(O(k+t))$.

For the other subsets, (6)–(7) give the following **pointwise** bound at the root:
$$
 |F_I(q)|\le (C_0 t^2)^r
           (C_0 C_1/A)^{k-r-|I|}
             (C_0 K\exp(O_A(Kt)))^{|I|}.
$$
Indeed take absolute upper bounds on the high factors, then sum backwards in (6). Since $|I|<k/(Kt^2)$, replacing the last factor per index by $C_0 C_1/A$ costs at most $\exp(O_A(k/t))$ in total. Take $A$ large enough once and for all that $3e C_0 C_1/A<e^{-5}$, and take $w$ sufficiently large in terms of $A$. Thus, for exactly r small positions but allowing all placements,
$$
       \sum_{q\in E}\frac{a_{k,r}(q)}q
          \le e^{-3k}t^{3r}\mu(E)+e^{-w/(3K^4)} .                  \tag{12}
$$
This uses only $e^k 3^k$ on the pointwise part, with fixed constants per small position absorbed by $t^r$.

Use (4) as a second bound for the same sum. For nonnegative $a,b,c$ we have
$\min(a+b,c)\le b+a^\theta c^{1-\theta}$. Here
$$
                t^{3\theta}K^{-(1-\theta)/2}\le t^{-2}.
$$
Sum the resulting estimates over $0\le r\le k$. This proves (2). The two bounds are essential in different ranges: (4) alone forgets the exceptional test, whereas (12) alone pays for every small link but makes no allowance for its rarity.

### 6. Changing the cutoff with the band

We give the transport details, in particular why $K$ need not be set by the largest scale. Fix an integer $1\le J\le\delta w/K^6$. For a set $E$ of primes up to $e^w$, let $E^+$ be its union with the primes in $\mathcal I$ from which a descending path of at most J internal edges and then one more edge reaches E. Let $\mathcal B$ consist of the band primes starting a path with at least J internal edges. Then
$$
 \begin{split}
       \mu(E^+) &\le \exp(O(t))\mu(E)^\theta+e^{-w^{3/4}},\\
       \mu(\mathcal B)&\le \exp(O(t)-J).
 \end{split}                                                       \tag{13}
$$
To see this, the primes $q$ in $\mathcal I$ with a child in $E$ have mass $O((1+w)\mu(E))$ by counting possible multiples plus one. Use the second line of (2) on this subset, summed through J, with $k=0$ handled directly. Both the old mass and the zero-edge term are absorbed since $\mu(E)\le1+w$. The additive term costs at most $J e^{-w/K^5}$ and $w/K^5=w^{4/5}$. The other estimate follows from the first part of (2) by counting paths backwards.

Use bands in decreasing order with $w_i=L/(1+\delta)^{i+1}$, $i=0,1,\ldots$, and write $t_i=\log w_i$, $K_i=w_i^{1/25}$, $\theta_i=1-10(\log t_i)/\log K_i$. As long as all $t_i$ are sufficiently large, their equal spacing gives, with an absolute constant $C_2\ge1$,
$$
          \sum_i-\log\theta_i
          \ll_\delta\sum_i\frac{\log t_i}{t_i}
              \le C_2(\log T)^2,\qquad
                 \prod_i\theta_i\ge D^{-C_2}.                       \tag{14}
$$
Here $C_2$ includes the implied factor. This is the reason for varying $K_i$ with the band.

Stop at the first band with $w_i\le U:=D^{4C_2+12}$, including it. Then $w_i\ge U/(1+\delta)$ everywhere and the number of bands is $O(T)$. Use
$$
                       J=\lceil D^{C_2+3}\rceil
$$
on all bands. It satisfies the condition of (13), since $\delta w_i/K_i^6=\delta w_i^{19/25}$. Start with $\mathcal B_i$ at each level and extend successively through the earlier bands using (13). By subadditivity of $x^\theta$ for $0<\theta<1$, the original bound and each additive error can be propagated separately. The log cost outside the powered terms is $O(T^2)$ since there are $O(T)$ applications each costing $\exp(O(T))$. By (14) each initial decay exponent J or $w_i^{3/4}$ leaves at least $D^3$ after all the powers, up to the already counted costs. Thus the union $\mathcal E$ of all these extended sets has
$$
                               \mu(\mathcal E)\ll e^{-D^2}.         \tag{15}
$$
There are only $O(T^2)$ terms. A descending path with a first over-budget band is covered by this union; the last step in an extension is permitted to skip arbitrary bands. Hence for primes outside $\mathcal E$ every path has at most $J_*=O(TJ)$ vertices above $e^U$. Below that floor at most $2+U/\log 2$ further vertices occur. Since $X\mu(\mathcal E)\ll(X/L)e^{-D}$ this proves the prime bound.

Finally $J_*T=o(U)$, so the integer transfer of [M], §6, applies. Discard integers divisible by a member of $\mathcal E$. Exclude a prime power above $e^U$ of exponent at least two at the root or in a predecessor in the first $J_*$ steps, and two occurrences of the same prime above $e^U$ through these steps. The latter test uses the forest with distinct children. The combined extra proportion is
$$
                 \ll\exp(O(J_*T)-U/2).
$$
Indeed each reverse step costs at most $1+L$ in the harmonic multiplier sum; at a fork use the product of the distinct immediate children as modulus. The two arms can then be bounded separately, and the sum of reciprocal prime powers of exponent at least two above $e^U$ and up to $X$ is $O(L e^{-U/2})$. After the exclusions all primes above $e^U$ remain squarefree while present and move one generation at each operation for either letter. After $J_*$ steps they are gone. For $\lambda$ alone, the least common multiple rule keeps even the remaining prime powers below or at $e^U$. Since $\lambda$ preserves least common multiples, at most $2+U/\log 2$ further iterations suffice. Taking for example $C=4C_2+14$ proves (1) and the assertion about mixed words. $\square$
