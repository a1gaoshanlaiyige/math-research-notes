# Past two thirds by sieving a forest of inverses
## A fixed improvement in the height exponent for Pratt trees

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　上一篇里，反向收集许多条素数链，把它们的共同起点当作筛变量。筛模碰到起点的大小，便损失一个二，最后得到高度指数 $2/3$。这里把模数再放大一点。先把每个顶点的模数单独封顶；在不分叉的尾链上切一刀，前段乘子积的逆元正好乘在整段后缀相位上。后缀的相位值可以逐步反读，前段则只让每个乘子的一颗大素因子活动。这样得到一个绝对但很小的指数改进。结论仍是几乎处处的上界，远未到猜测的双对数尺度。

### 1. Statement and parameters

Write $q\prec p$ when $q,p$ are primes and $q\mid p-1$. Let $H(p)$ be the number of vertices in a longest descending path from $p$. Let $\mathcal L(n)$ be the number of iterations of Carmichael's function $\lambda$ to reach $1$ from $n$. Write
$$
                 L=\log X,\qquad T=\log L .
$$

**Theorem 1.** There are absolute constants $1<\gamma<2$ and $c,C>0$ such that, for $X$ sufficiently large and
$$
 C(L^\gamma T^9)^{1/(1+\gamma)}\le V\le L,
        \qquad \Omega=\frac{V^{1+\gamma}}{L^\gamma T^8},
$$
one has
$$
 \#\{p\le X:H(p)>V\}\ll (X/L)e^{-c\Omega},
       \qquad
 \#\{n\le X:\mathcal L(n)>V\}\ll Xe^{-c\Omega}.                    \tag{1}
$$
In particular, for some absolute $\epsilon>0$, both heights are at most $(\log X)^{2/3-\epsilon}$ with exceptional proportions $O_B((\log X)^{-B})$ for every fixed $B>0$ in their respective populations.

For the original benchmarks see [Ford, Konyagin and Luca, Theorem 4](https://arxiv.org/pdf/0904.0473#page=5) and [Harland, Corollary 4](https://arxiv.org/pdf/1203.4791#page=3). We continue [Two thirds for the height of a Pratt tree](two-thirds-for-the-height-of-a-pratt-tree.md), denoted by [M], using its §§2–4 and §6. In particular all sieve inputs there are elementary. Our improvement is in a growing-dimensional sieve averaged over the multipliers, **not** a pointwise upper sieve for an arbitrary set of linear forms.

Take an absolute integer $A$ sufficiently large and fix
$$
 \xi=A^{-120},\qquad \nu=A^{-80},\qquad
 s=A^{130},\qquad \delta=\frac{1+\xi/10}{2s},
 \qquad \gamma=\frac{-\log(1-1/s)}{\log(1+\delta)} .                 \tag{2}
$$
Thus $1<\gamma<2$. We seek no useful numerical value of $\epsilon$. All limiting estimates are as $X\to\infty$ for fixed $A$; constants may depend on $A$. The notation $o(w)$ will always be uniform in the indicated band, path and tree parameters.

For
$$
 L^{1/2}\le w,\qquad (1+\delta)w\le L,\qquad
 \mathcal I=\{p:e^w<p\le e^{(1+\delta)w}\},
$$
let
$$
 A_h(q)=\sum_{q=q_0\prec q_1\prec\cdots\prec q_h\in\mathcal I}
             \frac{q}{q_h},\qquad q\in\mathcal I,\qquad A_0(q)=1.
$$
The main task is to prove that for every integer $1\le J\le w/T^8$,
$$
 \sum_{q\in\mathcal I}\frac{A_J(q)}q\le e^{O(T)-c_1J},
 \qquad
 \sum_{q\in\mathcal I}\frac{(\sum_{0\le h\le J} A_h(q))^s}{q}
                                  \le e^{O(T)}                    \tag{3}
$$
with $c_1>0$. The new point is that $2s\delta$ **exceeds one**. We explain the gain by proving (3) before transferring it to heights.

### 2. Removing exceptional multipliers

Expand a single $s$-th moment of $A_h$, $1\le h\le J$. As in [M], §3, the paths share only initial segments, because no prime in the band has two smaller neighbours in the band. A shape is a rooted tree with $s$ labelled paths of length $h$ covering its edges. It has $k$ edges, $N=k+1$ vertices, and there are $\exp(O(T))$ shapes. On a given shape attach multipliers $m_i\ge2$, indexed by nonroot vertices, and write
$$
 f_0(q)=q,\qquad f_i(q)=m_i f_{\pi(i)}(q)+1
             =A_i q+B_i,\qquad R_i=B_i/A_i,
 \qquad R_i=\sum_{u\in(0,i]}\frac1{A_u}.                             \tag{4}
$$
Here $\pi(i)$ is the parent and $(0,i]$ the nonroot vertices up to $i$ on its path. In particular $A_i$ is the product of those multipliers. The notation $A_i$ in (4) denotes a slope, not the path count with argument in (3). The constraints give
$$
 h\le k\le sh,\qquad
 \sum_i\log m_i\le b:=s\delta w,\qquad
 \prod_{\rm paths}\frac{q}{q_h}
           \le\prod_i m_i^{-1}\prod_{i\ {\rm shared}}m_i^{-1},
$$
where a shared edge occurs in at least two labelled paths. All vertex values must be distinct primes greater than $e^w$. This implies that all $R_i$ are distinct, including $R_0=0$: a nonprimitive form cannot contribute and proportional primitive forms coincide.

For a fixed shape use dyadic root ranges $Q/2<q\le Q$, $e^w\le Q\le X$, taking $2/Q$ for the outside weight. There are $O(1+L)$ of these ranges. For $k<A^{400}$ a trivial estimate $(1+L)^{k+1}$ suffices. Henceforth $k\ge A^{400}$, $k\le sw/T^8$. Put
$$
 z=L^{10},\quad P=\prod_{p\le z}p,\quad W=\varphi(P)/P\asymp1/T,
 \quad \rho=k/b,\quad H_1=\exp(10^4 T\log T),\quad R=w/k .
$$
In particular $R\ge T^8/s$ and $\rho\asymp 1/R$. Throughout, an expense $\exp(O(kT+kT\log T))$ is $\exp(o(w))$, allowed on **power-saving errors only**.

Call an edge adequate if
$$
        \log m_i\ge A^{-10}R,\qquad P^+(m_i)>\exp(A^{-18}R),
$$
where $P^+$ is the largest prime factor. Call it tiny if $\log m_i<A^{-45}R$. We may restrict to tuples satisfying
$$
 \#\{\text{shared edges}\}\le k/A^3,\qquad
 \#\{\text{inadequate edges}\}\le k/A^3,\qquad
 \#\{\text{tiny edges}\}\le k/A^{30}.                               \tag{5}
$$

Here are the details. Apply [M], (6), first for each fixed multiplier tuple, counting actual solutions. The additive error there sums to at most $e^{-16kT}(1+L)^k$ after division by $Q$. In the main term compare with the unrestricted estimates [M], (4)–(5), using
$\prod m_i^{-1}\le e^k\prod m_i^{-1-\rho}$. The main bound before any gain, for this range and shape, is
$$
 (2s\delta)^k\exp\{O(T+\sqrt{k})+o(k)\}.                             \tag{6}
$$
Indeed $kT/w,\rho T\log T,T^{-8}$ are uniformly $o(1)$. Against the auxiliary root residue modulo $P$ we can improve the uniform multiplier bound $(1+o(1))W/\rho$ independently on specified edges by summing from the leaves. For a shared edge the extra $m_i^{-1}$ gives relative cost $O(\rho/W)=o(1)$. For $\log m_i<aR$ with $a=A^{-10}$ or $A^{-45}$, the relative cost is $O(a)+o(1)$ with an absolute constant: sum trivially up to $H_1$, then use even inclusion-exclusion as in [M], (4), and partial summation.

For $m\ge\exp(A^{-10}R)$ with $P^+(m)\le Y:=\exp(A^{-18}R)$ insert the majorant
$$
                   \frac{1}{A^{-10}R}
                         \sum_{\substack{p^j\mid m\\p\le Y}}\log p .
$$
For each $p^j$ the quotient multiplier is subject to one forbidden class at each prime up to $z$ except possibly $p$. Its sum with exponent $-1-\rho$, including $1$, is at most $(2+o(1))W/\rho$, by omitting $p$ in the large range of [M], (4), and summing trivially below $H_1$. Thus the relative cost is $O(A^{-8})$, by $\sum_{p\le Y}(\log p)/(p-1)\ll\log Y$. All constants in these relative bounds are absolute once $X$ is sufficiently large in terms of $A$.

Choosing the offending edges in (5) now saves at least $\exp(-k/A^{31})$ against (6), up to a factor three: for $r$ specified edges use $\binom{k}{r}\le(ek/r)^r$, with $r$ just above the indicated threshold. This more than absorbs $\log(2s\delta)=O(\xi)$ and the errors, giving $e^{O(T)}$ for the excluded cases. The first bound of (3) also follows directly by the same argument **without** (5), with one path, $b=\delta w$, $\rho=h/b$, and $2\delta$ in (6) instead of $2s\delta$.

### 3. A labelled square with individual caps

On (5) drop the extra factors on shared edges. Partition each multiplier range into dyadic bins $M_i\le m_i<2M_i$, $M_i\ge2$, retaining only boxes with $\sum\log M_i\le b$. Remove the original product restriction inside the boxes; keep the three tests (5) as well as distinctness of the rational numbers $R_i$. We may separate the adequate and tiny flags of every edge, at cost $3^k$ on errors, without duplicating any tuple in the main term.

We first impose small prime conditions. For the root exclude zero modulo every $p\le z$. For a child with $M_i\ge H_1$, exclude the multiplier class $-1/f_{\pi(i)}(q)$ if the parent is a unit modulo $p$, and zero otherwise. At a genuine solution the parent is a unit. For each vertex on which these exclusions are imposed use the even Bonferroni polynomial
$$
       U_i=\sum_{\substack{S\subset\{p\le z\}\\ |S|\le r_0}}
                    (-1)^{|S|}\prod_{p\in S}{\bf1}_{\rm excluded\ at\ }p,
       \qquad r_0=2\lceil100\log T\rceil .
$$
Use $U_i=1$ at the remaining vertices. Thus $U=\prod_iU_i$ is nonnegative and is one at every solution.

For large primes use a labelled square. Let $\mathcal D$ consist of squarefree, pairwise coprime $d_0,\ldots,d_k$ with all prime factors above $z$ and
$$
 d:=\prod_i d_i\le e^{(1+\xi)w/2},\qquad d_i\le e^{AR}.
$$
Let
$$
 \begin{split}
 G&=\sum_{\boldsymbol d\in\mathcal D}\prod_{p\mid d}(p-N)^{-1},
   \qquad I_{p,i}={\bf1}_{p\nmid A_i,\ p\mid f_i(q)},\\
 \Lambda&=\frac1G\sum_{\boldsymbol d\in\mathcal D}
        \prod_i\prod_{p\mid d_i}\frac{1/p-I_{p,i}}{1-N/p}.
 \end{split}                                                        \tag{7}
$$
In particular $G\ge1$. These forms of the factors suppress the test on a nonunit slope. Since $e^{AR}<e^w$, all solutions have $\Lambda=1$, even with the caps. We majorize the count by $U\Lambda^2$ against a fixed nonnegative smooth function of $q/Q$ supported in $[1/3,2]$ and at least one on $[1/2,1]$.

We need
$$
             \frac{W^N}{G}\le e^{O(T)}
                \left(\frac{2k}{e(1+\xi/3)w}\right)^k.             \tag{8}
$$
For a single label use the squarefree probability law with local weights $p^{-\sigma}/(p-N)$ at primes $p>z$ and total mass before normalization $F(\sigma)$, where $\sigma=2N/((1+3\xi/4)w)$. Then
$$
 F(\sigma)=\frac{W}{\sigma}\exp(O(\sigma T+N/z)),\quad
 \mathbb E\log d_i=1/\sigma+O(T),\quad
 \operatorname{Var}(\log d_i)\ll\sigma^{-2}.
$$
These estimates follow by comparison with $\zeta(1+\sigma)$, removing primes up to $z$ and using the errors $O(N/p^2)$ above $z$ (for derivatives multiply by $\log p$ or $\log^2p$). By $F(\sigma/2)/F(\sigma)\ll1$, the probability of violating the individual cap is $O(e^{-A/2})$. Condition the $N$ labels independently to satisfy the cap, at cost at most $\exp(O(Ne^{-A/2}))$ in reciprocal probability. The mean for each changes by $O(e^{-A/4}/\sigma)$ by Cauchy, and its variance remains $O(\sigma^{-2})$. A common prime has probability $O(N^2/z)$ by summing over pairs of labels. Chebyshev therefore gives conditioned probability at least $1/2$ for pairwise coprimality together with
$$
                  (1+\xi/2)w/2\le\log d\le(1+\xi)w/2,
$$
since $N\ge A^{400}$. Untilt on this interval using $d^\sigma\ge \exp(\sigma(1+\xi/2)w/2)$. Relative to $N\log(2N/(ew))$, the upper bound on $\log(W^N/G)$ gains
$N(\xi/2+O(\xi^2+e^{-A/4}+\sigma T+N/z))$ up to an additive constant, giving (8).

Use $\mathbb E_*$ for exact independent uniform residues of the root at all relevant primes. For fixed multipliers with all $R_i$ distinct, put
$$
 \Delta=\prod_i A_i\prod_{i<j}|A_i B_j-A_j B_i|,
        \qquad \log\Delta\ll N^2 L .
$$
The latter estimate uses $\sum\log m_i\le b+k\log2$. At $p>z$ not dividing $\Delta$, the vector of $N$ local factors in (7) is centered, with covariance matrix of norm at most $1/(p(1-N/p)^2)$: the $N$ roots are distinct. Consequently
$$
               \mathbb E_* \Lambda^2\le (1+o(1))/G .               \tag{9}
$$
Here is the orthogonality argument with the caps. Fix the subset of primes dividing $\Delta$ used in (7), and their labels. Group the remaining sum by **unlabelled** good prime support. Different supports are orthogonal. For a given support the tensor product covariance bound multiplies the squared norm of the coefficient vector, which is the number of allowed labellings. Since $\prod_{p\mid d}(1-N/p)^{-1}=1+o(1)$ uniformly, the sum of squared norms on the good primes is at most $(1+o(1))G$ before dividing by $G^2$: dropping the fixed bad factors only loosens the caps. Each bad prime factor has norm at most $C/\sqrt p$ for any label, by the slope convention. Summing these norms by the triangle inequality costs at most $\prod_{p\mid\Delta,\ p>z}(1+CN/\sqrt p)=1+o(1)$. This proves (9).

Small and large primes are independent under $\mathbb E_*$. For the part with exact root averages, after applying (9) we may drop (5) and distinctness since $U\ge0$. Apply the tilt $\rho$ of §2 at cost $e^{k+\rho k\log2}$ and then sum the multipliers without restrictions, starting at the leaves. Each conditional sum of $U_i m_i^{-1-\rho}$ is at most $(1+o(1))W/\rho$. Indeed bins below $H_1$ give $O(\log H_1)$, and on the remaining ray the Bonferroni sum has mean $W+O(T^{-10})$ with discrepancy $O(z^{r_0+1})$ on every interval by the Chinese remainder theorem. Use partial summation. The same mean bound holds at the root. Including the smooth integral, the resulting bound for the exact-average part is
$$
 \ll G^{-1} W^N (e/\rho)^k e^{o(k)}
       \le e^{O(T)+o(k)}
                \left(\frac{1+\xi/10}{1+\xi/3}\right)^k.            \tag{10}
$$
No factor exponential in $k$ with fixed base greater than one was lost to boxing or to the flags in this estimate.

### 4. Reduction of the discrepancy to reciprocal phases

We now subtract the exact-average part of the normalized count (divided by $Q$). The following estimates are for this discrepancy only. All summations over multipliers have weight $\prod m_i^{-1}$, whose unrestricted mass on the boxes is at most $\exp(O(kT))$. Their number of boxes and flag patterns is also $\exp(O(kT))$.

Expand $U$. It has $\exp(o(w))$ terms, each depending only on the root and multipliers modulo some squarefree $P_0\mid P$ with $P_0\le z^{r_0N}=\exp(o(w))$. Sum separately over $q_0\bmod P_0$, retaining the corresponding tests on the multipliers. Expand $\Lambda^2$ on two labelled tuples. At each prime occurrence choose either the constant $1/p$ or the active test $-I_{p,i}$. Ignore $G^{-2}\le1$ in upper bounds on the errors; all factors $(1-N/p)^{-1}$ together cost $1+o(1)$. Write $b_0$ for the product of the chosen constants, $D$ for the product of the **distinct** active primes, and $r$ for the product of primes active with two **different** labels. Thus $D\le e^{(1+\xi)w}$.

Nonzero active tests fix one root class modulo $D$, and require $r\mid\Delta$. For fixed multipliers we have
$$
 \sum_{\rm expansions:\ r\mid\Delta}\frac{b_0}{D}\sqrt r
                         \le e^{o(w)} .                             \tag{11}
$$
Here the expansion sum is over the two labelled tuples and choices of active occurrences. To see this, a prime $z<p\le e^{2w}$ without a different-label double hit contributes local factor at most $1+O(N/p+N^2/p^2)$, including the same-label double hit. The exceptional double hits add $O(N^2/\sqrt p)$ only at $p\mid\Delta$. Use $\sum_{p\le e^{2w}}1/p=O(T)$ and $N^2\log\Delta/\sqrt z=O(1)$. Without fixing the multipliers, we also have
$$
                \sum_{r\le e^{\nu w}} b_0/D
                               \le e^{\nu w+o(w)} .                 \tag{12}
$$
Indeed the additional factor for fixed $r$ is at most $N^{2\omega(r)}/r\le1$ since $p>z$, and there are at most $e^{\nu w}$ choices. Both bounds include all caps by upper estimation.

A smooth interval sum in a single class modulo $P_0D$ differs from its integral average by $O(1)$ before dividing by $Q$, by bounded variation. Thus by (11) the terms with $D<e^{(1-\xi)w}$, or $r>e^{\nu w}$, cost at most
$$
            e^{-\xi w+o(w)}+e^{(\xi-\nu/2)w+o(w)}
$$
in normalized discrepancy. For the remaining terms use Poisson summation in the root. If $q_D$ is the required residue modulo $D$, the nonzero frequencies $a\in\mathbb Z$ have phases
$$
       e_D(a\overline{P_0}(q_D-q_0))\,e_{P_0D}(a q_0),
       \qquad e_m(t)=\exp(2\pi\mathrm i t/m),                        \tag{13}
$$
up to the immaterial choice of Fourier sign. The weight is bounded for any fixed $B$ by
$O_B((P_0D)^{-1}(1+|a|Q/(P_0D))^{-B})$.
The zero frequency gives exactly the integral average already treated. By (11) we can discard $|a|>e^{2\xi w}$ at cost $e^{-2\xi w+o(w)}$, taking $B=6$.

Fix the residue $q_D\bmod r$ by enumeration at cost at most $e^{\nu w}$; impose both active tests at these primes with that fixed root. At primes of $D$ not dividing $ra$, use the single active label $i$ and the congruence $q_D\equiv-R_i$ in (13). At primes dividing $a$ outside $r$, only the unit-slope test remains. Consequently the variable phase is
$$
                   \prod_{i=0}^k e_{d_i^*}(c_i R_i),                \tag{14}
$$
where rational denominators are read by inversion modulo the indicated modulus. The $d_i^*$ are pairwise coprime products of the remaining primes at label $i$, the $c_i$ are units modulo them, and
$$
 \log d_i^*\le 2AR,\qquad
       \sum_i\log d_i^*\ge(1-3\xi-\nu)w .                           \tag{15}
$$
A factor with modulus one is one. We must keep unit tests for every active label. They factor over individual multipliers, by (4). The only other modular tests retained are evaluations of forms at specified root residues modulo $P_0$ and at the double-hit primes dividing $r$. The rational distinctness test on the $R_i$ is not modular; it will be treated separately.

### 5. Cutting disjoint tails

Fix a box, flags, shape, the terms and root residues just described, and $d_i^*,c_i$ satisfying (15). We will save $\exp(-A^{-72}w)$ on the sum over the multipliers in (14), even with all the indicated tests. The private part of each path consists of its terminal edges not shared with any other path; these parts are disjoint, and may be empty. A good index is private, adequate and has $\log d_i^*\ge R/8$. There are at least $k/(4A)$ good indices. Indeed the root, shared and inadequate indices together account for at most $2AR(1+2k/A^3)$ of the logarithmic mass in (15), and the remaining indices below the modulus threshold account for at most $kR/8$.

Write $n_j$ for the number of good indices on private part $j$. Retain as candidates only parts with
$$
 n_j\ge k/(100As),\quad
 \#\{\text{inadequate there}\}\le n_j/20,\quad
 \#\{\text{tiny there}\}\le n_j/A^{26}.
$$
By (5) their $n_j$ sum to at least $k/(5A)$: the three loss bounds are $k/(100A),20k/A^3,k/A^4$. On each candidate start at the leaf and accumulate moduli backwards until the logarithm of their product first reaches $A^{-22}n_j R$. The resulting terminal suffix has product $D_j$ satisfying
$$
 A^{-22} n_j R\le\log D_j\le 2 A^{-22} n_j R,
 \qquad
 \sum_{i\ {\rm in\ suffix}}\min(\log M_i,\log d_i^*)
                             \ge A^{-69} n_j R.                      \tag{16}
$$
In fact $n_j\ge A^{400}/(100As)$, so one last modulus adds at most $2AR\le A^{-22}n_j R$. Tiny indices cost at most $2An_j R/A^{26}$ in total. At the other indices $\log M_i\ge A^{-45}R-\log 2\ge A^{-45}R/2$, giving (16) by $\log d_i^*\le2AR$. The suffix contains at most $16A^{-22}n_j$ good indices. Its complementary **private prefix** up to and including the cut vertex $u_j$ therefore has at least $0.9n_j$ adequate indices, including at least $n_j/2$ indices immediately followed by another adequate prefix index.

We give details to eliminate the possible dependence of rational distinctness across suffixes. Fix the shared multipliers. To a candidate prefix attach the interval
$$
           I_j=[R_{u_j},\,R_{u_j}+1/A_{u_j}].
$$
It contains all the ratios of its suffix by (4). Use the following bound, with the point $t$ fixed independently of this private prefix:
$$
 \sum_{\rm prefix}\ \prod_i m_i^{-1}
    {\bf1}_{|R_{u_j}-t|\le 2/A_{u_j}}
       \le \exp\!\left(O(\text{prefix length})-
                                  \tfrac13 A^{-10}n_j R\right).      \tag{17}
$$
Indeed at each of the consecutive adequate positions $i,i+1$ counted above, the condition requires
$$
 \big|A_{\pi(i)}(t-R_{\pi(i)})-1/m_i\big|
                              \le 4/(m_i M_{i+1}).
$$
Given earlier multipliers, at most $O(1+M_i/M_{i+1})$ integers in the bin can satisfy it, by the spacing of reciprocals there. Their total harmonic weight is $O(1/M_i+1/M_{i+1})$, saving the claimed factor by adequacy. These sequential tests need only earlier values and the bin of the next multiplier. All other bins cost $O(1)$.

Process candidate intervals in increasing order of actual length, with fixed tie-breaking. Keep one if it misses all those already kept. For each discarded candidate, its left endpoint is within $2/A_{u_j}$ of another candidate's left endpoint. Freeze the suffixes of all discarded candidates, as well as all noncandidate paths. Now also discard and freeze any kept candidate whose interval contains a point $R_i$ outside its own private part other than points of the other kept suffixes. The latter suffixes lie in disjoint intervals so need never be inspected. After this step, newly frozen suffix points cannot interfere with any surviving interval. Earlier ratios within a single path are strictly smaller. All comparisons can thus be made without inspecting the surviving suffixes.

Except at harmonic cost at most $\exp(-A^{-13}w)$ we retain a set $\mathcal J$ with
$$
                              \sum_{j\in\mathcal J}n_j\ge k/(10A).
                                                                         \tag{18}
$$
To prove this, if the bound fails, losses of total weight at least $k/(10A)$ each have a specified target as in (17): another private part's prefix or suffix point, or a fixed point of the shared tree. Split the private parts into two sets so sources of weight at least $k/(40A)$ lie in the first and have targets outside it. This is possible by independent fair colours, regarding the shared tree as outside. Sum trivially over the second set. Conditional on these values, each specified target is fixed, so (17) can be multiplied on the first set. Choices of sources, targets and partitions cost at most $(C(k+1))^{O(s)}$. The harmonic weights of all other bins contribute at most $e^{O(k)}$. This proves the claim, without conditioning on successful selection during the use of (17).

For the remaining sum, we may separate all choices of the retained and discarded sets (cost $\exp(O(s))$), freezing everything except the private prefixes and suffixes in $\mathcal J$. Selection and distinctness among the frozen and prefix points can be imposed by an arbitrary joint mask on the prefixes. No further distinctness mask is needed on the surviving suffixes. This is why (9) could be used only on distinct tuples without requiring an estimate of $\Lambda^2$ on proportional forms.

### 6. Bilinear saving

On a retained path write $U_j'=A_{u_j}$. For a suffix index $i$ put
$$
 B_{ji}'=\sum_{v\in(u_j,i]}\frac1{\prod_{t\in(u_j,v]}m_t},
          \qquad R_i=R_{u_j}+(U_j')^{-1}B_{ji}' .
$$
The suffix contribution to (14), apart from a prefix-only phase, is
$$
          e_{D_j}(\overline{U_j'}\,\Psi_j),
 \qquad
          \Psi_j\equiv c_i (D_j/d_i^*) B_{ji}'\pmod{d_i^*}
                      \quad(i\text{ in suffix}).                   \tag{19}
$$
All denominators used in a nontrivial modulus are units there, by the active-slope tests. Discard a prefix violating such a test. In particular $U_j'$ is a unit modulo $D_j$.

The other modular tests cost little to separate. For path $j$ let $r_j$ be the product of primes dividing $r$ with an active label in its suffix. Then $\prod_j r_j\le r^2$. Specify the value of $f_{u_j}$ at the chosen root modulo $P_0r_j$ for each retained path. This costs at most
$$
                       P_0^s r^2\le e^{2\nu w+o(w)}.                \tag{20}
$$
Now the recurrence (4) evaluates every suffix test at small or double-hit primes using only its suffix variables. All other modular tests are on the prefixes or frozen variables or factor into single-variable tests. Hence after separation, the suffix masks are independent across paths and independent of the remaining prefix choices.

Let $F_j(b')$ be the sum of the harmonic weights of the allowed suffixes at $\Psi_j=b'\bmod D_j$, with any bounded suffix-only factors of modulus at most one. Its $\ell^1$ norm is at most $\exp(O(\text{suffix length}))$. Moreover
$$
 \|F_j\|_\infty\le
     \exp\left(O(\text{suffix length})-A^{-69}n_jR\right).
                                                                         \tag{21}
$$
To see this, given earlier suffix variables, the residue (19) at $i$ determines $1/m_i$ modulo $d_i^*$ up to a unit coefficient and an additive constant. Thus it allows at most one class of $m_i$; if $d_i^*=1$ there is no restriction. Its harmonic cost is $O(1/M_i+1/d_i^*)$. Multiply over the suffix and use (16). With $\widehat F_j(v)=\sum_{b'}F_j(b')e_{D_j}(vb')$, Parseval gives
$$
              \frac1{D_j}\sum_{v\bmod D_j}|\widehat F_j(v)|^2
                 \le \exp(O(\text{suffix length})-A^{-69}n_jR).
                                                                         \tag{22}
$$

It remains to show that the prefix products can sample this complete average at subexponential cost. A bound for the worst ordered divisor function with $k$ slots would not suffice here. On each adequate private prefix edge write
$$
                      m_i=b_i p_i,\qquad p_i=P^+(m_i).
$$
Fix the cofactors $b_i$, and all inadequate prefix multipliers. For any remaining choices the product $Z_j=\prod p_i$ on this prefix satisfies
$$
       Z_{0j}:=\prod_i (M_i/b_i)\le Z_j<2^{\ell_j}Z_{0j},
       \qquad \log Z_{0j}\ge\ell_j(A^{-18}R-\log 2)>\log D_j ,
$$
where $\ell_j\ge0.9n_j$ is the number of adequate prefix edges and products here run only over them. The slope $U_j'$ is a fixed multiple of $Z_j$. The number of ways to form a given $Z_j$ is at most $(C L)^{\ell_j}$: each chosen prime is a divisor of $Z_j$, which has at most $O(L)$ prime factors. The weight of the prime choices is $1/Z_j\le1/Z_{0j}$. Each residue modulo $D_j$ has at most $1+2^{\ell_j} Z_{0j}/D_j$ representative integers in the indicated range. Inversion on units and multiplication by the fixed unit therefore give
$$
 \sum_{(p_i)} \frac{1}{Z_j}
            |\widehat F_j(\overline{U_j'})|
 \le \exp(O(\ell_j T))
        \left(\frac1{D_j}\sum_v|\widehat F_j(v)|^2\right)^{1/2}.
                                                                         \tag{23}
$$
Here we used the mean absolute value followed by Cauchy. Absolute values are taken **after** summing the suffixes. They allow the joint mask on prefixes to be dropped and (23) to be used separately on each path. The sums over fixed cofactors cost at most $(1+2L)^k$ with their harmonic weights. All other fixed multipliers are summed trivially with the same type of cost.

Combining (18), (20), (22), (23) gives a bound
$$
                 \exp\left(2\nu w+o(w)-A^{-69}w/(20A)\right)
                              \le \exp(-A^{-72}w)
$$
for the phase sum, including the losses of §5. Returning to (13), the factors $b_0/D$ sum as in (12), the root residue modulo $r$ costs at most $e^{\nu w}$ and the short frequencies at most $2e^{2\xi w}$. The $P_0$ and small-prime expansion costs and the box and flag counts are $e^{o(w)}$. Together with the previously discarded terms this bounds the total normalized discrepancy by $O(e^{-\xi w/2})$. Thus (10) and the excluded cases of §2 prove the second part of (3) separately for each $h$. Sum by Minkowski, including $A_0=1$ and using $J+1\le1+L$. This proves (3).

### 7. From local moments to heights

For clarity we spell out the change in the transport calculation of [M]. Put $\theta=1-1/s$ and let $\mu$ be reciprocal prime mass, $\mu(E)=\sum_{p\in E}1/p$. For $E$ below or at $e^w$, extend it by primes of the band having a descending path of at most $J$ internal edges followed by one edge to $E$. Then
$$
             \mu(E^+)\le e^{O(T)}\mu(E)^\theta,\qquad
             \mu(\mathcal B)\le e^{O(T)-c_1 J},                     \tag{24}
$$
where $\mathcal B$ is the set of band primes starting a descending path of $J$ internal edges. Indeed the mass of band primes having a child in $E$ is at most $(1+L)\mu(E)$ by counting possible multiples plus one; apply Hölder with (3) to this set. The second estimate counts the $J$-edge paths in reverse.

Take $U_0=V/10$, $\omega_0=U_0^{1+\gamma}/(L^\gamma T^8)$, $y_i=i\log(1+\delta)$, and stop at the first $m$ with $L e^{-y_m}\le U_0$. In bands $i=0,\ldots,m-1$ use
$$
       w_i=L e^{-y_{i+1}},\qquad
       J_i=\lceil c_2\omega_0 e^{\gamma y_i}\rceil ,
$$
with $c_2$ a sufficiently small absolute constant. Then $w_i\ge U_0/(1+\delta)\ge L^{1/2}$, $J_i\le w_i/T^8$, and the geometric series give
$$
          K=\sum J_i\ll U_0/T^8,\qquad
          J_i\theta^i\ge c_2\omega_0,\qquad \sum\theta^i\ll1 .
$$
Start with $\mathcal B_i$ in each band and apply the first part of (24) in bands $i-1,\ldots,0$. The final log mass is at most $O(T)-c_1 c_2\omega_0$. Take $C$ in Theorem 1 large to absorb this $O(T)$ and the union over $m=O(T)$ bands. The exceptional mass is $O(e^{-c_3\Omega})$. Any path with a first over-budget band is covered by this union, including paths skipping over bands. Thus outside the exception all descending paths have at most $K$ vertices above $e^{U_0}$. At most $2+U_0/\log2$ further vertices can occur. Bounding exceptional counts by $X$ times the mass and absorbing $L$ proves the prime estimate of (1).

The transfer of [M], §6, applies unchanged since $KT=o(U_0)$. Explicitly, after discarding multiples of the exceptional primes, remove integers whose prime-factor forests through the first $K+1$ levels have a repeated prime above $e^{U_0}$, or a prime power above $e^{U_0}$ with exponent at least two at the root or in a predecessor $p-1$ in the first $K$ steps. A fork is counted backwards on two arms using the product of the distinct children at the fork, and a large prime power by the sum of its reciprocal. The resulting additional proportion is at most $\exp(O(KT)-U_0/2)$, negligible since $\Omega\ll U_0/T^8$. For the remaining integers any mixed word in $\varphi,\lambda$ of length at least $K$ has no prime factor above $e^{U_0}$. For $\lambda$ alone all prime-power components at time $K$ are at most $e^{U_0}$ by least common multiples, so the remaining iteration count is at most $2+U_0/\log2$. This proves (1). $\square$

The gain in (2) uses the independent caps, the removal of atypical multipliers, and the tilted root sieve in different ways. In particular the cap cost must be small compared with $\xi$ **per vertex**, whereas the powers saved in discrepancy need only be large compared with $\xi$ **per unit of $w$**. Neither an asymptotic normal order for the height nor a distribution hypothesis for long paths is used or obtained.
