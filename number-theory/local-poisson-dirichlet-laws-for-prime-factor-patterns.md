# Local Poisson–Dirichlet laws for prime-factor patterns
## Short Gowers norms after centering, and an application to the pattern sieve

> **导读**　在长度为 X 的固定次幂的短窗内取起点，并取同阶步长。对绝大多数窗口与步长，沿不同斜率的固定线性模式，各项的素因子对数列渐近独立，服从泊松–狄利克雷律。这里必须去掉均值后重新论证，不能把乘法函数的定理直接套到中心化项上；结论不含指定步长 1。本文为研究稿，未经同行评议。

### 1. The two averages

Write ${\cal D}$ for the compact space of decreasing (not necessarily strictly) sequences of nonnegative real numbers of sum at most 1, with the topology of coordinatewise convergence. For $n>1$, let

```math
{\bf p}(n)=(\log p_1,\log p_2,\ldots)/\log n,
                \qquad n=p_1p_2\cdots,\quad p_1\ge p_2\ge\cdots,
```

including multiplicities and padding the log vector with zeros. Write $\Pi$ for the Poisson–Dirichlet law of parameter 1. By [Billingsley's theorem, as in Arratia–Kochman, (3)][AK] this is the limiting law for one uniform integer. Normalizing by the log of the integer itself, or restricting to a dyadic interval, makes no difference (by truncation at a fixed small fraction of the upper bound, or subtraction).

All interval lengths H below are integers, and, for any fixed $0<\theta<1/2$, may vary arbitrarily in

```math
X^\theta\le H\le X^{1-\theta}.
```

We use the interval norm from [Matomäki–Radziwiłł–Tao–Teräväinen–Ziegler, (8)][Z], the cube sum to power $1/2^s$ of the zero extension, divided by the value for the indicator of the interval.

**Theorem 1.** For every continuous $\psi:{\cal D}\to\mathbb C$, put $g(n)=\psi({\bf p}(n))-\Pi\psi$. For every fixed positive integer s,

```math
\frac1X\int_X^{2X}\|g\|_{U^s(x,x+H]}\,dx=o(1).           \tag{1}
```

**Theorem 2.** Let $a_1,\ldots,a_k\in\mathbb Z^r$ be distinct fixed vectors, let $\Psi$ be continuous on ${\cal D}^k$, and set $[H]=\{1,\ldots,H\}$. Then

```math
\frac1X\int_X^{2X}\mathbb E_{d\in[H]^r}
  \left|\frac1H\sum_{x<n\le x+H}
     \Psi\big(({\bf p}(n+a_j\cdot d))_{j=1}^k\big)
                     -\Pi^{\otimes k}\Psi\right|^2\,dx=o(1).         \tag{2}
```

This is convergence of the empirical law in probability over the window and the step vector. It also holds for bounded tests continuous almost everywhere under the limiting law. For instance, when $k=3$ and the slopes are $0,1,2$, the fraction of starts for which **all three** largest prime factors exceed the respective square roots approaches $(\log 2)^3$ in this sense. Indeed the one-point probability is $\log 2$ by the single factor count; the marginal has a density. A specified fixed step, such as 1, is not covered.

For related work see [Matthiesen–Wang][MW] on higher uniformity for integers with prime factors in a specified range, and [MRTTZ, Theorems 1.5 and 1.10][Z] on short averages. We use the latter paper's structural arguments extensively. Its multiplicative hypothesis does **not** apply directly after subtracting the mean. Sections 2–4 give the transfer, detailing what changes and where the unchanged parts of the proof are used. Section 6 gives a variational bound for the random-model question of [Banks–Ford–Tao, §1.7(3)][B]. No optimality or priority is asserted.

### 2. A criterion using small dilations

Consider a 1-bounded function g on the positive integers, not necessarily multiplicative. Suppose

```math
\lim_{\delta\downarrow0}\limsup_{Y\to\infty}
       \sup_{\substack{m\ge Y,\ p\le m^\delta\\ p\ \mathrm{prime}}}
                      |g(pm)-g(m)|=0,                              \tag{3}
```

and suppose for every fixed Dirichlet character $\chi$, every fixed $C>0$, and all the above power ranges,

```math
\sup_{|t|\le X^C}\frac1X\int_X^{2X}
        \left|\frac1H\sum_{x<n\le x+H}g(n)\chi(n)n^{it}\right|dx
                                  =o(1).                            \tag{4}
```

The supremum is **outside** the integral. These hypotheses are required as the scale runs through all large values, not merely on a subsequence. In particular $g(dm)=g(m)+o(1)$ for each fixed positive d.

**Transfer lemma.** Under (3)–(4), (1) holds for g. More precisely for $f=g\chi$ with any fixed character, a fixed filtered nilmanifold $G/\Gamma$ and a fixed Lipschitz F, one has

```math
\frac1X\int_X^{2X}\sup_{\alpha\in{\rm Poly}(\mathbb R\to G)}
     \left|\frac1H\sum_{x<n\le x+H}f(n)F(\alpha(n)\Gamma)\right|
                    \,dx=o(1).                                    \tag{5}
```

We use the same nilmanifold conventions as [MRTTZ §4][Z4]. As explained immediately before and after their Theorem 4.3, (5) gives (1) by the Gowers inverse theorem (compactness reduces the bounded Lipschitz tests to a finite list at any fixed correlation threshold). Integer starts instead of real starts and rounded lengths are harmless. For the norms this follows by the cube count: changing a bounded function at a fraction $\eta$ of sites changes the normalized $2^s$-th power by $O_s(\eta)$.

We first prove (5) for ordinary polynomial phases of all fixed degrees, and then by induction on the dimension of the nilmanifold, simultaneously for all characters, all fixed data and all power ranges. Dimension zero follows from (4). In either argument an integral bounded below along a sequence gives a family of $\gg X/H$ intervals of length H in $[X,3X]$, mutually separated by at least $500H$, each supporting a test of normalized absolute correlation $\gg1$. Indeed choose the starting points greedily from a set of measure $\gg X$. The implied constants here and below can depend on the initial positive threshold and the fixed data.

Here are the lower-dimensional exclusions used in the nilmanifold step. There is **no** preliminary replacement by a completely multiplicative function. At any fixed modulus q, restrict lower-dimensional estimates to a residue class. Split according to $d=(n,q)$; write $n=dm$, use $g(dm)=g(m)+o(1)$, absorb the constant $\chi(d)$, and expand the reduced class by characters. Dilating the polynomial by d keeps it a polynomial. This gives [MRTTZ (81)][Z45], also at all the scales $Y=X/P,\ L=H/P$ below, since for $P\le X^{2\epsilon}$ and sufficiently small fixed $\epsilon$, L is still between fixed positive powers of Y and $Y^{1-\theta/2}$, allowing constant factors by slightly decreasing the power margins.

Consequently the proofs of [MRTTZ Propositions 4.4, 4.5 and (83)][Z46] give the major-arc and invariant-component estimates there. They use only (81) and the lower-dimensional estimate: rational right factors give finitely many periodic cosets, and averaging over a nontrivial connected rational normal subgroup replaces the nilmanifold by a smaller quotient. In the major-arc estimate the compact set of left multipliers can lie in all of G: approximate it by a finite net and absorb each fixed multiplier into the Lipschitz test on the smaller manifold. This uses the right-invariant metric, so the net accuracy is independent of the polynomial. Invariant projections for any fixed finite collection obey the same estimate, by the product-of-projections identity in (83).

We use the subinterval form of Proposition 4.8 for both estimates: after deleting $o(Y/L)$ separated L-intervals, the estimates are $o(L)$ on every subinterval of their 500-fold enlargements. Indeed a fixed positive failure costs a positive fraction of L in positions of a sliding window of sufficiently small fixed relative length, with a positive normalized failure there. To see this integrate the sliding sum over the offending subinterval: its average times the subinterval length recovers the original sum up to twice the sliding length. The enlarged intervals have bounded overlap. This proves the assertion for any fixed data, hence for countably many fixed tests of the specified types by diagonalization (rational subgroups are countable and compact sets may be exhausted by balls). Only fixed finite lists are needed in the large sieve.

### 3. Proof of the transfer: the two prime dilations

We give the replacement for the multiplicative step in [MRTTZ Propositions 3.4][Z23] and [4.12][Z57]. At the current scale $Y,L$ we have $\ge cY/L$ separated intervals I with tests $A_I(n)$, of absolute value at most 1, such that

```math
\left|\sum_{n\in I} f(n) A_I(n)\right|\ge cL .
```

Here $A_I(n)$ is $e(-P_I(n))$ in the polynomial case or $F(\alpha_I(n)\Gamma)$ in the nilsequence case, after normalization. Write ${\cal P}$ for the primes from $Y^{\epsilon^2}$ to $Y^\epsilon$, and $\mu=\sum_{{\cal P}}1/p\sim\log(1/\epsilon)$ for fixed $\epsilon$. On $[1,10Y]$,

```math
\sum_n\left|\sum_{p\in{\cal P},\,p\mid n}1-\mu\right|^2
                      \ll \mu Y+Y^{2\epsilon},
```

by counting multiples of one or two primes. Align the interval sums by constant unit scalars. Inserting the divisor count instead of $\mu$ costs $O(\sqrt{\mu}Y+Y^{1/2+\epsilon})$ by Cauchy–Schwarz. Write $n=pm$. By (3) and complete multiplicativity of **the character only**, $f(pm)=\chi(p)f(m)+O(\eta_\epsilon)$, where $\eta_\epsilon\to0$ as $\epsilon\to0$, for sufficiently large Y; here $m\gg Y^{1-\epsilon}$. The total replacement cost is $O(\eta_\epsilon\mu Y)$. Thus for small enough fixed $\epsilon$ we have

```math
\sum_{p\in{\cal P}}\sum_I
           \left|\sum_{m\in I/p} f(m) A_I(pm)\right|
                      \gg_c \mu Y .                                \tag{6}
```

In particular the correlation cutoff and the retained weighted fraction below can be chosen independently of $\epsilon$.

For clarity, the passage from (6) to the precise families works as follows.

* Discard pairs below a sufficiently small fixed normalized cutoff, since $\sum_{p,I}L/p\ll\mu Y$. Partition the prime range into intervals of ratio $1+\delta$, where $\delta$ is much smaller than the cutoff. In one such interval, writing P for either endpoint, there are $\gg (Y/L)P/\log P$ retained pairs, by the prime reciprocal weights. One may use a last partially occupied interval, or first discard the two terminal pieces of $o(1)$ harmonic mass. Take the **lower** endpoint on the first pass and the **upper** endpoint on the second.
* Cluster $I/p$ by starting points on a grid of mesh $\delta L/P$; change all lengths in a cluster to $L/P$ and round starts to the grid. Each test still has positive normalized correlation bounded away from zero, since only $O(\delta L/P+1)$ terms change. The test polynomial itself is not changed. Each grid cell carries $O(P/\log P)$ pairs, by separation at the old scale for each p. Color the cells periodically with $O(1/\delta)$ colors so intervals within a color are separated by $500L/P$. Retain a color with a positive fraction, then cells each carrying $\gg P/\log P$ pairs. There are $\gg Y/L$ such cells. Starting from $[X,3X]$, both passes stay inside the fixed-factor scale range $[Y_{\rm new}/10,10Y_{\rm new}]$.
* On each such interval use [MRTTZ Proposition 3.3][Z23] or [Proposition 4.11][Z52]. These are large sieves for **arbitrary** bounded sequences. In the latter, the exceptional alternatives (iii) and (iv) are excluded after discarding $o(Y/L)$ cells by §2. Greedily selecting pairwise inequivalent tests, with the constants of the large sieve, leaves a bounded list covering the tests. One representative therefore attracts $\gg P/\log P$ pairs in the relation $\sim_1$ of MRTTZ Definitions 3.1 and 4.9. The original $I/p$ and its rounded version with the same polynomial are equivalent. The representative has the required correlation on the rounded interval itself.

The constants of this single pass need not deteriorate as $\epsilon\downarrow0$: the retained mass in (6), the bin widths, grid losses and large-sieve constants are controlled by c and the fixed tests, not by $\epsilon$. Thus we can fix $\epsilon$ small enough for **two** passes before letting X tend to infinity. This matters because (3) need not give any prescribed rate. Subsequent structural constants may depend on that fixed $\epsilon$.

### 4. Proof of the transfer: the structural conclusions used

We specify the remaining invocations of [MRTTZ §§3–4][Z] to make clear the distinction between using a proof and applying a multiplicative theorem to g.

Apply §3 twice, obtaining $P',P''\in[X^{\epsilon^2/2},X^\epsilon]$ and families at both scales. These are precisely the inputs (36), (38), (39) in [the proof of Proposition 3.6][Z25], with their nilsequence counterparts in [Proposition 4.15][Z59]. The right congruence adjustment in Proposition 3.5(i) or 4.14(i) preserves the integer test exactly. The remainder of Proposition 3.6 or 4.15, by Cauchy–Schwarz and counting the prime labels, gives (36)–(37). In the nilsequence case discard the exceptional cells of §2 at this last scale as in Proposition 4.15. Write

```math
Y=X/(P'P''),\qquad L=H/(P'P'').
```

In particular the final family has $\gg Y/L$ separated L-intervals with actual correlations, not merely an equivalence graph of formal tests.

**Polynomial case.** Use [MRTTZ Propositions 3.7–3.13 and intervening lemmas][Z27] in the argument from (37) through the paragraph preceding (76). These steps concern only the related polynomial phases: the graph and local splitting give (66)–(69), the bounded list and propagation give (71)–(72), and the common-frequency and bounded-denominator steps give the following data. On $\gg Y/L$ final intervals, the phase has the form

```math
P_I(v)=E_I(v)+(T_I/2\pi)\log v+\gamma_I(v),\qquad
       |E_I'|\ll 1/L,\qquad |T_I-T_0|\ll Y/L ,
```

where $|T_0|\le Y^{O(1)}$ is common and $e(-\gamma_I(n))$ has bounded integer period. No function f enters those structural steps; in particular the large products of primes in the congruences apply to the **phases**. Now (36) on those intervals, by [the averaging argument (76)][Z40] or §2, gives correlation in sliding intervals of length $c'L$ for a sufficiently small fixed $c'>0$. On each sliding interval freeze $E_I$ and $(T_I-T_0)\log v$, with cost $O(c')$ in normalized sums. Decomposing the periodic factor into bounded-modulus residue classes and summing gives, for some fixed q and r after subselection,

```math
\int_{Y/20}^{20Y}\left|\sum_{\substack{x<n\le x+c'L\\ n\equiv r\bmod q}}
                         f(n)n^{-iT_0}\right|dx\gg YL .
```

But (4) excludes this by the residue-class reduction in §2, since a fixed rescaling of n only adds a constant unit phase. One covers the indicated range by a bounded number of dyadic intervals. This replaces the final appeal to multiplicativity on [MRTTZ p. 41][Z41].

**Nilsequence case.** Abelian G reduces by trigonometric approximation to the polynomial case, as in Proposition 4.7. For nonabelian G, use [Propositions 4.16–4.25 through Corollary 4.26][Z60]. Here again the hypotheses used after the related-family construction are structural, not multiplicativity: the graph, splitting and dilation arguments control the continuous component, and the congruence argument controls the rational one. In particular by [MRTTZ (128)–(130)][Z76], on $\gg Y/L$ final intervals the test on integers factors as

```math
F\big(\epsilon_I(n)\alpha_I^*(n)\gamma_I(n)\Gamma\big).
```

Here $\gamma_I$ is rational with bounded denominator, $\alpha_I^*$ is polynomial into a fixed connected proper rational subgroup after passing to a positive fraction, and $\epsilon_I$ stays in a fixed compact subset of G and varies on scale L. Indeed the bounded horizontal character in (130) makes the corresponding additive coordinate have derivative $O(1/L)$, since $N\asymp Y/L$; lifting its polynomial coefficients and removing them on the left is the argument on pp. 76–77. The connected subgroup used here is the exponential of the kernel of the **differential**. Freeze the left factor on sliding subintervals of length $c'L$. Now (36) contradicts the major-arc estimate of §2, used on the actual final scale $Y,c'L$, with left multipliers in G. This closes the induction and proves the transfer lemma.

### 5. Prime-factor observables

On ${\cal D}$, use the functions

```math
\psi_\rho(z)=\prod_{j\ge1}(1-\rho(z_j)),
```

where $\rho:[0,1]\to[0,1]$ is Lipschitz and vanishes on $[0,a]$ for some $a>0$. Each is a continuous function of finitely many coordinates. Their real span is an algebra containing the constants (multiply by replacing the profiles with $1-(1-\rho_1)(1-\rho_2)$). It separates points by isolating an unmatched positive coordinate or multiplicity. By Stone–Weierstrass and the cube count it suffices to prove (1) for these functions. Write $c=\Pi\psi_\rho$.

For $g(n)=\psi_\rho({\bf p}(n))-c$, adjoining a prime $p\le n^\delta$ with $\delta<a$ has no direct effect and scales all previous coordinates by $1/(1+\log p/\log n)$. Their total displacement is at most $\delta$; this proves (3). For (4) we work on $[X,3X]$. Replace $\psi_\rho({\bf p}(n))$ there by the multiplicative

```math
f_X(n)=\prod_{\substack{p\mid n\\p\le X}}
                           (1-\rho(\log p/\log X)).
```

The mean absolute error is $o(1)$: the change of denominator costs $O_\rho(1/\log X)$, repeated prime factors above $X^a$ have density $o(1)$, and primes $>X$ occur only in $o(X)$ integers of this interval. Such a mean error is also negligible in the averaged short sums by counting multiplicity.

By [One large-prime band, §2][W] at $w=X$, for any fixed modulus q, the average over $(X,2X]$ of $f_X\chi_0$ is $c\varphi(q)/q+o(1)$, where $\chi_0$ is the principal character. Indeed the constant for $q=1$ is c by Billingsley. Moreover for $b=f_X$ or $b=1$ and $|v|\le X^{C+1}$,

```math
\frac1X\sum_{X<n\le2X} b(n)\chi(n)n^{iv}=o(1)
            \quad\text{if }\ \chi\ne\chi_0\ \text{or }\ |v|\to\infty . \tag{7}
```

For the second alternative the proof of (4) there uses no nonprincipality: discard products of selected primes $d>X^{1-\delta}$ at cost $O_a(\delta)+o(1)$ by Mertens' theorem, then the derivative test of fixed order $>(C+1)/\delta+2$ applies to the remaining cofactor on each residue class. Let $\delta\downarrow0$.

Apply [Matomäki–Radziwiłł II, Definition 1.6 and Theorem 1.7 (11)][MR] **separately** to $b(n)\chi(n)n^{it}$ for these two b. For $2\le H\le\sqrt X$ tending to infinity the theorem gives in mean absolute error $o(1)$, uniformly in these 1-bounded multiplicative inputs, the short-average main term

```math
\frac1H\int_x^{x+H}u^{it_*}\,du\
         \frac1X\sum_{X<n\le2X} b(n)\chi(n)n^{i(t-t_*)},
             \qquad |t_*|\le X .                                    \tag{8}
```

Here $t_*$ minimizes the distance (10) there. For nonprincipal $\chi$, (7) suffices. For principal $\chi$ and $|t|\le X$, both b are nonnegative, so both minimizers may be taken equal to t. Subtracting c times the $b=1$ expression cancels the main terms to $o(1)$. If $|t|>X$, each main term is $o(1)$: on any subsequence refine to $|t-t_*|\to\infty$ or $|t-t_*|=O(1)$; in the latter case the integral factor is $O(X/(H|t_*|))=o(1)$. For $H>\sqrt X$ split into intervals of length $\lfloor X^{1/3}\rfloor$ and a negligible remainder. The translated start average crosses a dyadic endpoint on at most an $O(H/X)$ fraction, which is negligible. This proves (4), hence Theorem 1.

### 6. Steps and the sieve

To prove (2), it suffices by uniform approximation to consider a product test. Expand each factor as a mean plus a centered bounded function. In any term other than the constant choose a centered factor, at slope $a_j$ say. In the square of the normalized sum use the two independent starts n and $n'$ in the window, with a common d. Averaging over d as well, the linear forms in $(n,n',d)$ are

```math
n+a_i\cdot d,\qquad n'+a_i\cdot d .
```

Their linear parts are pairwise nonproportional. Include also the interval indicators for n, $n'$ and each coordinate of d, merging identical forms when a slope is zero.

Here are details of the local norm estimate. Translate both starts by $\lfloor x\rfloor$. Embed the box in $\mathbb F_\ell^{r+2}$ with prime $\ell\asymp H$ larger than a sufficiently large fixed multiple of H. All forms with nonzero slope lie in $[-C_0H,C_0H]$ on the box for an integer constant $C_0$; use this support and zero extensions for their tests, and support $[1,H]$ for a merged zero slope. The normalizations differ by a bounded factor. The forms remain pairwise nonproportional. In the complete average, one Cauchy–Schwarz step per nontarget form bounds it by the cyclic $U^s$ norm of the target (after normalizing each factor to be 1-bounded), where s is the number of nontarget forms. Indeed, choose in the kernel of the next form a vector giving 1 on the target, average translations along it, and apply Cauchy–Schwarz off that line to eliminate the next form; the two translations differ by a uniform target increment. Iteration gives the cube average. Taking $\ell$ sufficiently large depending on s, a cube contained in the supporting interval lifts to an integer cube by lifting its origin and adjacent vertices. Thus the cyclic norm is bounded by a constant times the interval norm on that support. The latter, averaged over x, tends to zero by (1); the shift of the left endpoint by $O(H)$ and fixed enlargement of the length do not affect the result. This proves (2) for continuous tests. Weak convergence in probability follows using a countable dense family on the compact space. The usual continuity-set extension (or a subsequence with almost sure weak convergence) and boundedness give the asserted extension of (2).

For the application fix an admissible pattern $A\subset\mathbb Z_{\ge0}$ of size $k\ge2$ with $0\in A$. Let $W(A;y,w)$ be the minimum possible number of starts in $[0,y]$ for which all of the pattern survives deleting one residue class per prime through w. Write $V_A(w)=\prod_{p\le w}(1-|A\bmod p|/p)$. As in [One large-prime band][W], take a Riemann integrable profile $0\le\rho\le1$ on $[a,1]$, extended by zero outside that interval, with $0<a<1$, put $b=\int_a^1\rho(v)\,dv/v$ and

```math
F_\rho(u)=\sum_{j\ge0}\frac{(-1)^j}{j!}
        \int_{\substack{v_i\in[a,1]\\ \sum_i v_i\le u}}
                   \prod_i\rho(v_i)\frac{dv_i}{v_i}\qquad(u>0).
```

The empty term is 1. For $y,w\to\infty,\ \limsup\log y/\log w\le u$, we claim

```math
\limsup\frac{W(A;y,w)}{(y+1)V_A(w)}
                      \ \le\ \big(e^b F_\rho(u)\big)^k .             \tag{9}
```

Fix $0<\delta<\min(a/2,u/4)$, $D=\lfloor w^\delta\rfloor$, $X=\max(y,w^u)D^3$. Take m uniform among integers in $(X,2X]$ and d uniform on $[D]$. Independently at each prime p, with probability $\rho(\log p/\log w)$ delete the class $-m/d\bmod p$; otherwise delete a uniform class. For a prime with positive profile we have $p>D\max A$, so at most one $m+(i+a_j)d$, $a_j\in A$, is divisible by p. Conditional on $m,d$, the survival probability at i, divided by $V_A(w)$, equals

```math
(e^{kb}+o(1))\prod_{a_j\in A}\prod_{p\mid m+(i+a_j)d}
                                 (1-\rho(\log p/\log w))+o(1)
```

uniformly. Indeed at a nondividing prime in the band the ratio is $1+k\rho/p+O_k(p^{-2})$; at a dividing one it is $1-\rho$. Only boundedly many band primes divide the product. Use Mertens for the remaining Euler factors.

Replacing $m+id$ by an independent uniform start in $(X,2X]$ costs $O(yD/X)=o(1)$ in that bounded expectation. Now $\log X/\log w\to v=u+3\delta$. For an integer n of size X the product test is, up to $o(1)$ in mean absolute error, $\prod_i(1-\rho(v\,{\bf p}(n)_i))$. Indeed only finitely many top coordinates matter, the scaling converges uniformly, the limiting marginals have densities, and repeated primes in the band have negligible probability. The mean of this test under $\Pi$ is $F_\rho(v)$ by [the one-point count, §2][W]. Averaging (2) for $H=D$ gives the desired independence, since averaging the window starts over X recovers the long average up to $O(D/X)$. The power margin here may depend on the fixed $\delta$. Finally let $\delta\downarrow0$; the finite integral formula is continuous at positive u. This proves (9). As before, the bounds multiply for finitely many disjoint profiles with separate admissible u by making the random choices independently for the different bands.

For $w=(y/\log y)^{1/(k+1)}$ take any even integer $j\ge k+2$, let $u=j-1$, and take $\rho=1$ on $[a,1]$ with $(j-1)/j<a<1$. Exactly the first j terms of the exponential series for $e^{-b}$ remain. Their sum is positive and strictly below $e^{-b}$. Thus (9) gives a strict gain for **every** fixed admissible pattern; by [Twin gaps, Theorem 2][T], almost surely in the Banks–Ford–Tao model,

```math
\liminf_{x\to\infty}\frac{G_A(x)}{(\log x)^{k+1}}
        \ge\frac{(e^b F_\rho(u))^{-k}}{\mathfrak S(A)}
        >\frac1{\mathfrak S(A)} ,
```

where $G_A(x)$ is the largest empty interval length for pattern starts and $\mathfrak S(A)=\prod_p(1-|A\bmod p|/p)/(1-1/p)^k$. The same proof permits more general profiles in (9). This is not an assertion on actual prime tuples.

[AK]: https://arxiv.org/pdf/1401.1553#page=2
[MW]: https://arxiv.org/pdf/2211.16892#page=3
[Z]: https://arxiv.org/pdf/2007.15644v3#page=6
[Z4]: https://arxiv.org/pdf/2007.15644v3#page=43
[MR]: https://arxiv.org/pdf/2007.04290#page=7
[B]: https://arxiv.org/pdf/1908.08613v3#page=8
[W]: one-large-prime-band-for-every-fixed-pair.md
[T]: twin-gaps-in-the-banks-ford-tao-model.md
[Z23]: https://arxiv.org/pdf/2007.15644v3#page=23
[Z25]: https://arxiv.org/pdf/2007.15644v3#page=25
[Z27]: https://arxiv.org/pdf/2007.15644v3#page=27
[Z40]: https://arxiv.org/pdf/2007.15644v3#page=40
[Z41]: https://arxiv.org/pdf/2007.15644v3#page=41
[Z45]: https://arxiv.org/pdf/2007.15644v3#page=45
[Z46]: https://arxiv.org/pdf/2007.15644v3#page=46
[Z52]: https://arxiv.org/pdf/2007.15644v3#page=52
[Z57]: https://arxiv.org/pdf/2007.15644v3#page=57
[Z59]: https://arxiv.org/pdf/2007.15644v3#page=59
[Z60]: https://arxiv.org/pdf/2007.15644v3#page=60
[Z76]: https://arxiv.org/pdf/2007.15644v3#page=76
