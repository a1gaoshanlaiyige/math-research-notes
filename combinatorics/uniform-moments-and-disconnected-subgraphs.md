# Uniform moments, pointwise tails and disconnected subgraphs of random triangulations

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 已知图案数有高斯极限，能否把极限拿来算方差？不一定，弱收敛管不住罕见的大值。对任意固定的连通图案，下面给出对所有地图大小和所有矩阶同时成立的界。证明只递推到固定度数，不需要再解一次无穷维高斯方程。对不连通图案，主项可以是高斯变量的任意阶多项式。这里还有一道真正的例外：投影到通常出现的格点以后，最高次项可能消失。在射影平面的例子里，按这个投影看到的是普通高斯极限，均值却逃到了无穷。

## 1. Results and inputs

On a fixed closed connected surface take a uniform flag-rooted simplicial triangulation with $`2m`$ faces. Let $`X`$ count a fixed rational linear combination of connected templates as in [Part I](connected-subgraphs-on-surfaces.md) and [Part II](effective-lattice-for-connected-subgraphs.md), denoted by [I] and [II]. A template counts injective copies of a finite connected graph. Specified regular neighbourhood, edge and face tests, induced copies, stars, fixed powers of degree summed over the vertices and bounded dual windows are allowed as there. In particular an occurrence need not fit in any fixed-radius ball of the dual graph. A vector may contain several such scores. Use the notation

```math
             Z_m=(X-m\mu)/\sqrt m,\qquad Z\sim N(0,\Sigma)
```

of [I, Theorem 1]. We also use [G](gaussian-degree-vectors.md), [C](common-neighbour-extremes.md) and [S](simple-counts-and-short-cycles.md). The only limiting input from [I]–[II] needed for the moment **bound** is the formula for $`\mu`$ from the marked count, not the central limit theorem.

**Theorem 1.** For some constants $`C,A`$ depending on the templates and surface,

```math
                  \sup_m\|Z_m\|_{L^p}\le C p^A
                                      \qquad(1\le p<\infty).          \tag{1}
```

All mixed moments converge to the corresponding Gaussian moments. In particular $`{\rm Cov}(X)=m\Sigma+o(m)`$. In the local limit theorem [I, (2)], the supremum can be taken **after multiplication** by

```math
                   \exp\{c\|(y-m\mu)/\sqrt m\|^\delta\}              \tag{2}
```

for some $`c,\delta>0`$. The total variation approximation by the independent rounded normal and high-mark processes in [I, (3)] holds also with this weight on the absolute difference of the two measures. All three conclusions apply with a root correction as in [I, Theorem 2] provided it is polynomially bounded in the size and total degree of the fixed-radius ball inspected.

In §6 we apply this to arbitrary polynomial combinations, hence also to disconnected subgraph counts. Both the degree of the limiting Gaussian polynomial and its coefficients are effective. We separate moment convergence at the ambient scale from weak convergence at the typical scale. The two need not agree.

The exponent in (1) is not claimed sharp. Some dependence on the template is necessary. In the bipyramid on an $`m`$-cycle, the number of copies of the $`d`$-star, $`d\ge2`$, is at least $`2\binom{m}{d}`$. Its probability on the sphere is at least $`\exp(-C m)`$ by the spherical count. Taking $`m`$ comparable to $`p`$ gives a lower bound of order $`p^{d-1/2}`$ for the left side of (1) for that score. In particular even the positive exponential moment at a fixed parameter of a standardized wedge count need not be uniformly bounded.

### Why large pieces require care

Gluing in an ordinary polygon of size $`s`$ can change a count by order $`s`$. The critical mass has tail coefficients of order $`s^{-5/2}`$, not enough for high moments of this bound. Instead, on large shifts we centre **all** component scores at their own sizes and count the change at seams only. On small shifts we compare sizes by degree-three insertion. We also have to handle unboundedly many ordinary pieces in the signed expansion of [I]. A multinomial estimate in §3 keeps the moment cost of that step subexponential in their number, uniformly in the moment order.

## 2. Preliminary estimates

It suffices to prove (1) for a scalar $`X`$, simultaneously on the given surface and the sphere. Use the same orientation convention and the same $`\mu`$ for both. We use $`C,D`$ for varying fixed constants. The integer $`p\ge2`$ in the argument will be even. Write $`Q(t)=C(1+t)^D`$ for a varying polynomial bound with fixed constants, independent of the moment order.

Let $`a_r`$ denote inverse-automorphism mass, retaining an ordered cap on the sphere, and $`\bar a_r`$ the unrestricted mass. All sizes refer to half the face count. Put $`\rho=27/256`$. The number $`Y_3`$ of trivalent vertices satisfies

```math
                \|Y_3-2\rho r\|_{L^p}\le C\sqrt{p r}.               \tag{3}
```

Here are details to avoid a logarithmic factor. Inserting a new centre in a uniform face of a uniform map of size $`r-1`$ produces the size-$`r`$ law biased by $`Y_3/c_r`$, where

```math
             c_r=\mathbb E_r Y_3
                    =2(r-1)\bar a_{r-1}/\bar a_r
                    =2\rho r+O(\sqrt r).
```

This holds for large $`r`$ by [G, §3] and [S, (2)] (the sphere also follows from the explicit count). Insertion increases the count by at most one. Consequently, for a positive level $`y`$,

```math
 \Pr_r(Y_3\ge y)\le(c_r/y)\Pr_{r-1}(Y_3\ge y-1),\qquad
 \Pr_r(Y_3\le y)\le((y+1)/c_{r+1})\Pr_{r+1}(Y_3\le y+1).
```

The second bound holds at zero as well. Start at $`y=2\rho r\pm t`$ with $`C_0\sqrt r\le t\le 2r`$ for a sufficiently large fixed $`C_0`$, and take $`\lfloor t/8\rfloor`$ steps (stop if the event becomes impossible). All the ratios are at most $`1-c t/r`$ for some $`c>0`$: the levels stay on the indicated side of the new means by at least $`t/2`$. This gives (3) by tail integration, adjusting constants at bounded sizes.

We record several consequences of [I, §2], [C, §4] and the valence tail in [G, (4)].

* The maximum degree has $`L^p`$ norm at most $`C(p+\log(2+r))`$. The number of simple essential circuits of any fixed bounded length has norm at most $`Q(p+\log(2+r))`$. Indeed in the annulus proof of [C, §4] the maximal packing has tail bounded by a polynomial in $`r`$ times $`2^{-j}`$ for $`Cj+C`$ disjoint circuits. The proof works for any fixed length bound: coning the two rims still has bounded cost and the critical annular mass is still finite. A maximal packing meets every circuit and one multiplies its size by a fixed power of one plus the maximum degree. Use Hölder's inequality. A prescribed cap also affects only polynomially many local embeddings in that maximum degree.
* Root at a uniform flag or an incident vertex of that flag. Any fixed polynomial in the size and total degree of a fixed graph ball there has norm at most $`Q(p)`$, **without** $`\log r`$. For a direct check, dominate the polynomial by a sum of counts of bounded walks or finite connected patterns through the root. A term of the $`p`$-th power, including the root flag, is given by $`O(p)`$ vertices and steps with the root shared. Charge it to the highest-degree visited vertex $`v`$. There are $`O(p)`$ possible positions for the charge and at most $`(1+\deg v)^{Cp}`$ choices in a traversal from it, with at most $`C^p`$ choices of the individual patterns. Repeated positions are allowed. Summing over $`v`$, dividing by the $`12r`$ possible flags, and using the degree tail gives the assertion. In particular $`\|X\|_p\le r Q(p)`$ by averaging or the same charge. The change on a single uniform face insertion has norm at most $`Q(p)`$, by locality.
* The same local bound holds under a fixed directed cone mark of bounded prescribed rim, with the cap excluded where appropriate. The map with mark has the law of a uniform flag conditional on this degree at its indicated endpoint and the cap exclusion. The probability is bounded below at all admissible sizes: this follows at large sizes from [G, (5)] and $`F_i=2ip_i>0`$, and at bounded sizes by finiteness. Prescribing the direction relative to a chosen orientation costs at most a factor of two. The identical assertion holds for numbered simple ordinary polygons after coning on the sphere. In particular for a function $`U`$ of an unmarked map, the marked expectation of $`|U|^j`$ is bounded by a fixed constant **times the expectation**, not a constant to the power $`j`$. We only use finitely many possible rim lengths.

A digon in the ordinary weights of [G] can be treated as a bounded dummy, with zero centred score and a bounded discrepancy, not by forming a nonsimplicial coned sphere.

## 3. A size envelope and a product estimate

Fix $`N\ge1`$. Write

```math
   M_{p,N}=\sup_{r,S'}\frac{\|(X-r\mu)/\sqrt r\|_p}{1+r/N},
   \qquad B_r=M_{p,N}(1+r/N),                                        \tag{4}
```

where $`S'`$ ranges over our one or two surfaces. For each fixed $`p,N`$ the supremum is finite and attained by §2. We prove by induction over the even orders that $`M_{p,N}\le C_*p^A`$ with constants independent of $`N`$. Suppose instead that

```math
                   M_{p,N}>C_*p^A,\qquad C_*\ge1,\quad A\ge8,
```

at the first failing order for this $`N`$. Take an attaining size $`m`$. For an arbitrarily small fixed $`\epsilon>0`$ chosen below we may require

```math
                  m\text{ sufficiently large},\qquad p\le m^\epsilon.
                                                                    \tag{5}
```

Indeed $`\|(X-r\mu)/\sqrt r\|_p\le \sqrt r\,Q(p)`$ by §2, so the other cases can be included in the claim by choosing $`A,C_*`$ large enough. Constants below do **not** depend on these latter choices: the exponent for lower moments in the next bound is fixed.

At any size $`r`$, under the unconditioned law, put $`U=(X-r\mu)/(\sqrt r B_r)`$. Then

```math
       \mathbb E|U|^p\le1,\qquad
       \mathbb E|U|^j\le (j/p)^{4j}\quad(1\le j<p,\ p\ge4).          \tag{6}
```

For $`j\le p-2`$, round $`j`$ up to the next even integer $`j'`$, allowing equality. Then $`(j')^2\le jp`$, and (4) and the lower-order bounds give $`\|U\|_j\le(j'/p)^A`$. For $`j=p-1`$, use Cauchy–Schwarz between $`p`$ and the **unrounded** $`p-2`$ bound $`((p-2)/p)^{A(p-2)}`$, noting
$`(1-2/p)^{p-2}\le(1-1/p)^{p-1}`$ for $`p\ge4`$. Under any of the marked laws of §2 the right sides can be multiplied by a common constant $`C_0`$.

Suppose $`U_i`$ are independent such marked variables, not necessarily identically distributed, for $`1\le i\le d`$. Then

```math
                      \mathbb E\left(\sum_i |U_i|\right)^p
                              \le \exp(C\sqrt d).                   \tag{7}
```

Indeed for a fixed support of size $`j`$ and positive multiplicities $`l_i`$ summing to $`p`$, the contribution is at most $`C_0^j\binom{p}{(l_i)}^{-3}`$ since
$`\binom{p}{(l_i)}\prod_i(l_i/p)^{l_i}\le1`$.
The multinomial coefficient is at least $`p!/(p-j+1)!`$, by putting all excess in one entry. This bound dominates both $`\binom{p-1}{j-1}`$, the number of lists, and $`j!`$. Summing therefore costs at most
$`\sum_{j\ge0}(C_0d)^j/(j!)^2\le\exp(2\sqrt{C_0d})`$.
For $`p=2`$ the immediate $`O(d^2)`$ bound suffices.

Here is the use of (7). A product term in the marked expansion of [I, §§2–4] has one retained map with a cone and $`t`$ ordinary polygons, apart from a bounded number of prescribed triangular faces. It may be taken before an inclusion-exclusion step as well. All its rims are bounded. Let $`r_i`$ denote the sizes after putting a cone on each polygon, including the retained size $`r`$. We have

```math
              r_i\le m+C,\qquad
               \left|m-\sum_i r_i\right|\le C(1+t).                \tag{8}
```

Indeed a single coned piece uses only a subset of the faces and a bounded fan. The same holds in each product from the bounded-degree star peeling [G, (6)]. Ignore restrictions to obtain upper bounds on nonnegative sums. For fixed surgery data and fixed sizes, these are independent marked pieces. Choices of directions, if required, can be fixed first, retaining the distribution comparisons of §2.

Read the score on the sewn map, including invalid gluings by the incidence convention of [I, §4]. Subtract all coned scores. Every residual occurrence touches a seam or a cone, since otherwise its connected image lies in the unchanged part of a single piece. By (8), after centring each score at its own size the residual still has absolute value at most

```math
                      C(1+t)^C(1+\max_i\Delta_i)^C ,
```

where $`\Delta_i`$ are the maxima of valence. Indeed one may charge to any of $`O(1+t)`$ seam positions, and the new maximum valence is at most a constant plus the sum of the old ones. This also works for the partial expansions used when a short essential path is charged at the current cone. Thus the residual divided by $`\sqrt m`$ has $`L^p`$ norm at most

```math
                 m^{-1/2}Q(1+t)Q(p+\log(2+m)).
```

For $`t\le m^{2\epsilon}`$, by (5) this is at most $`m^{-1/4}`$ if $`\epsilon`$ was fixed sufficiently small. By (8) each $`\sqrt{r_i/m}\,B_{r_i}/B_m`$ is at most $`1+C/m`$. Hence (7) and Minkowski give

```math
 \mathbb E\left|\frac{X_{\rm sewn}-m\mu}{\sqrt m}\right|^p
                        \le B_m^p \exp(C\sqrt{1+t}).                \tag{9}
```

In fact taking the $`p`$-th root on the right of (7) and then adding $`O(m^{-1/4})`$ in these units costs only a bounded factor after raising back to $`p`$. The same estimate applies to the retained test alone with centring $`r\mu`$, denominator $`\sqrt m`$. All moment estimates on positive products are made before taking any signed sum.

## 4. Comparing to a marked star

For each size $`r`$ use the test

```math
                   f_r=\left((X-r\mu)/\sqrt m\right)^{p-1}.
```

The denominator is fixed. At sizes $`r\le m+C`$ the $`L^{p/(p-1)}`$ norm is at most $`C B_m^{p-1}`$, under either a marked or an unmarked law, by (4), (5) and §2. Write $`J_i=2iY_i`$ for the directed weight at degree $`i`$, and $`A_i(r)=\mathbb E_r[J_i f_r]`$, with the extra factor $`1-i/(2r)`$ on the sphere. Only fixed bounded values of $`i`$ are used.

### Changing size by one

For $`m-\lfloor m^{2/5}\rfloor-C\le r\le m+C`$,

```math
    \left|\frac{a_{r-1}}{\rho a_r}A_i(r-1)-A_i(r)\right|
                   \le \sqrt m Q(p) B_m^{p-1}.                       \tag{10}
```

Use first unrestricted masses and counts. By the insertion identity,

```math
 \frac{\bar a_{r-1}}{\rho\bar a_r}\,
       \mathbb E_{r-1}[J_i^+f_r^+]
       =\mathbb E_r\left[\frac{Y_3}{2\rho(r-1)}J_i f_r\right].
```

The difference on the right from $`\mathbb E_r[J_i f_r]`$ has the bound (10) by Hölder, $`J_i\le12r`$, and (3). For the left, the directed weight changes by $`O_i(1)`$; the standardized input changes in $`L^p`$ by $`Q(p)/\sqrt m`$ by §2, including the change in centring. Both input norms are bounded by $`(1+C/m)B_m+Q(p)/\sqrt m`$, whose $`p`$-th power is $`O(B_m^p)`$ by (5) on decreasing $`\epsilon`$. Use

```math
 |u^{p-1}-v^{p-1}|\le(p-1)|u-v|(|u|^{p-2}+|v|^{p-2})
```

and Hölder, giving (10) on this side too. Restoring the cap factors and the ratio $`a_r/\bar a_r=12r`$ in the spherical comparison costs $`O(B_m^{p-1})`$. Iterating (10) over $`s`$ steps in either direction costs at most $`C|s|`$ times this bound for $`-C\le s\le J=\lfloor m^{2/5}\rfloor`$, since the products of the normalized mass ratios stay bounded by [G, (4)].

### The discarded shifts

We give precise majorants, as discarding large shifts using bounded tests would not work here. The signed polygon expansion of a marked template in [I, (7)–(9)] assigns terms $`\tau`$, signed weights $`\varepsilon_\tau`$, and shift series

```math
  H_\tau(z)=z^{(f_0-i-\sum_l i_l)/2}\prod_{l=1}^t b_{i_l}(z),
```

where $`i`$ is the retained rim, $`f_0`$ counts fixed faces and $`b_{i_l}`$ counts a numbered polygon of rim $`i_l`$ by coned size. The following slightly stronger form of [I, (8)] follows by the same proof. For some $`\nu>0`$ and any fixed $`D`$,

```math
 \sum_\tau |\varepsilon_\tau| e^{\nu t+D\sqrt{1+t}}\,
                   \rho^s[z^s]H_\tau(z)
                         \ll_D (1+|s|)^{-5/2}.                    \tag{11}
```

Indeed each unmarked ladder square has total absolute critical mass $`13/27`$ before cancellations, giving at most two ordinary polygons, and there are boundedly many exceptional regions and runs. Take $`e^{2\nu}13/27<1`$. The largest-face-count bound in [I, §3] loses only a polynomial in the number of squares. This argument applies also at intermediate expansions with a cone at the current rim. The finitely many weights of the fixed-level peeling [G, (6)] satisfy (11) directly.

Discard $`t>m^{2\epsilon}`$ everywhere. The absolute error, even with the test, is negligible to every polynomial order: all counts on actual or sewn outputs are bounded by a fixed polynomial in $`m`$ (total face count $`2m`$), so tests cost at most $`\exp(O(p\log m))`$. The discarded mass has a factor $`\exp(-\nu m^{2\epsilon})`$, and the untested sum costs at most $`O(m+\log(m+1))`$ by [I, (5)] with bounded ratios at small shifts.

Now use (9), (11) and [I, (5)]. The absolute mass with test of all remaining shifts $`s>J`$ is bounded by

```math
 C B_m^{p-1}
 \sum_{\substack{s>J\\ r=m-s}}
        (1+s)^{-5/2}\rho^{-s}\frac{r a_r}{a_m}
       \ \ll\ B_m^{p-1}(m J^{-3/2}+\log(m+1)).
```

Here $`O(r)`$ directed marks per retained map suffice. The same bound holds for a test on the retained map and for the frozen tail where $`A_i(m)`$ is multiplied by the critical weights. All are $`O(\sqrt m B_m^{p-1})`$.

The cap and essential-path errors in [I, §§2–3; G, §2] require no extra uniformity on the retained sizes. At the original size the count of such marks has $`L^p`$ norm at most $`Q(p+\log(2+m))`$ by §2; multiply by the $`L^{p/(p-1)}`$ test bound. At an intermediate cone, for $`s\le J`$, the restriction to an exceptional mark has probability at most $`Q(\log(2+m))/m`$ under the fixed marked law, by the same estimates for its first moment. Here we use the fact from [I, §3] that every short-path error has a short essential circuit at the **current** apex. For clarity, one cannot simply use a $`1/p`$-th power of this probability for the whole sewn test. The following comparison treats exactly that issue.

### Small surgeries

On a product of retained size $`r=m-s`$ with $`-C\le s\le J`$, put $`u=(X_{\rm sewn}-m\mu)/\sqrt m`$, $`v=(X_{\rm retained}-r\mu)/\sqrt m`$. The local bound [I, (10)] and §2 give

```math
 \|u-v\|_p
     \le \frac{1+|s|}{\sqrt m}Q(1+t)Q(p+\log(2+|s|)).
```

Indeed the ordinary pieces have sizes $`O(1+|s|)`$, and the retained part uses only a fixed graph ball at the marked cone. Consequently

```math
 \mathbb E|u^{p-1}-v^{p-1}|
   \le B_m^{p-2}e^{C\sqrt{1+t}}
        \frac{1+|s|}{\sqrt m}Q(1+t)Q(p+\log(2+|s|)).
```

Use (9) and Hölder. This estimate also holds on restricting the integrand to any exceptional set. With the factor $`O(m)`$ for retained marks, its sum is $`O(\sqrt m Q(p)B_m^{p-1})`$ by (11) and convergence of $`\sum_{s\ge1}s^{-3/2}\log^D(2+s)`$. The analogous flip bound uses the single marked ball: the flip changes the unscaled score in $`L^p`$ by at most $`Q(p)`$. This uses only the legal flip subset and its increments; extend the change by zero off that subset.

For the remaining retained test on exceptional marks, sum the marks on the **unmarked** retained map first. As at the original size their number has $`L^p`$ norm at most $`Q(p+\log(2+m))`$; now Hölder bounds the tested mass by $`Q(p+\log(2+m)) B_m^{p-1}`$ without a factor $`m`$. Use (11) to sum. Thus every exception just considered is within the stated small-surgery error. The product estimates apply before any cancellations: the extensions to an intermediate sewn map do not depend on which incidences one has selected for inclusion-exclusion, as in [I, §4].

### Freezing

In every template expansion and fixed-level peeling we may therefore replace the tested sewn term by the retained test, then the retained shift by the unshifted $`A_i(m)`$ times the critical weight. The total error is at most

```math
                            \sqrt m Q(p) B_m^{p-1}.                 \tag{12}
```

For the last replacement use (10) and (11) with the first moment of the shift; large shifts were handled separately. We need neither a Taylor expansion to second order nor an approximation to the conditional mean increment.

## 5. Closing the moment estimate

Use the notation of [G, (3), (6)] at $`\rho`$. We have

```math
       A_i(m)=m F_i\mathbb E_m f_m+O(\sqrt m Q(p)B_m^{p-1})          \tag{13}
```

for every fixed required degree $`i`$. At $`i=3`$ this is immediate from (3), $`J_3=6Y_3`$, $`F_3=12\rho`$ and the cap correction. For subsequent fixed degrees use the peeling relation with replacements (12):

```math
 A_{j+1}(m)=(1+b_3/\rho) A_j(m)+(b_j/\rho) A_3(m)
          -2\sum_{i+k=j+1,\ i\ge2,\ k\ge3} b_i A_k(m)
          +O(\sqrt m Q(p)B_m^{p-1}).
```

The same relation without the error holds for $`F_j`$. Induct only up to the largest retained rim needed in [I, §3]; this bound does not depend on $`m`$ or $`p`$.

For every template $`P`$ used in $`X`$, (12) and (13) now give

```math
 \mathbb E_m[X_P f_m]
     =m\left(\sum_\tau\varepsilon_\tau H_\tau(\rho) F_{i_\tau}\right)
             \mathbb E_m f_m+O(\sqrt m Q(p)B_m^{p-1}).
```

The parenthesis is exactly $`\mu_P`$ of [I, (11)]. The single vertex and edge satisfy the same comparison directly by Euler's formula. Apply the fixed linear combination and subtract $`m\mu\mathbb E_m f_m`$. Dividing by $`\sqrt m`$ yields

```math
          B_m^p=\mathbb E_m|Z_m|^p\le Q(p) B_m^{p-1}
```

at the attaining size. Choosing $`A,C_*`$ also to dominate the last fixed polynomial contradicts the supposed failure of (4). To clarify the choices, all polynomial exponents in the local counts depend only on the finitely many template and rim sizes. Choose $`\epsilon`$ to meet (9) and (10), then $`A,C_*`$ to cover (5) and the last inequality. The induction used no other dependence on $`A,C_*`$. Let $`N\to\infty`$ and use monotonicity of norms between even orders. This proves (1).

### Tail consequences

Optimizing Markov's inequality in (1) gives $`\Pr(\|Z_m\|>t)\le C e^{-c t^{1/A}}`$. All mixed moments now converge by [I, (1)] and uniform integrability. A polynomially bounded root correction has $`L^p`$ norm at most $`Q(p)`$ by §2. Its normalized value tends to zero in all fixed moments, so the limiting root law inherits corresponding moment and tail bounds as well.

Write $`r`$ now for the rank of the lattice. We explain why a factor $`m^{-r/2}`$ can be retained in the pointwise tail. Use the switching orbits of [II, §9], without conditioning on high marks. Apart from an event of exponentially small probability, there are linearly many independent fair switches of each of finitely many increment types generating the lattice. If a root is observed, freeze the one protected site that can affect it, as there. Divide each type into two groups each of linear size, so each half of the sum has conditional maximal atom $`O(m^{-r/2})`$ by the Fourier bound there. Each half has conditional probability $`O(e^{-c t^2})`$ of deviating from its own mean by $`t\sqrt m`$, by the bounded independent increments. The orbit mean minus $`m\mu`$, normalized by $`\sqrt m`$, has the same $`L^p`$ bounds as the full variable by Jensen. Include exceptional maps as singleton classes for this statement.

For a target at distance $`t\sqrt m`$ from $`m\mu`$, either the orbit mean has distance at least $`t\sqrt m/2`$ or one half deviates by at least $`t\sqrt m/4`$. In the latter case leave the other half to supply the atom bound. Consequently

```math
                    \Pr(X=y)\le C m^{-r/2}e^{-c t^\delta}
```

for some $`\delta>0`$, also for the corrected score. The exceptional probability is absorbed by reducing $`\delta`$, since the possible scores are polynomially bounded in $`m`$. In rank zero only the tail bound is needed.

The approximating density and rounded model of [I] have the same kinds of tail bounds, also after an independent limiting root subtraction. For the density mixture split the shift at $`t\sqrt m/2`$ and use Gaussian decay on the lattice subspace, allowing its bounded displacement. Choose the exponent constant in (2) smaller than the tail constants. The local and total variation claims of Theorem 1 follow on bounded standardized balls by [I] and on their complements by these uniform tails. For total variation one integrates the tails of the score alone; no bound on the number of possible high marks is necessary.

## 6. Disconnected patterns and two fluctuation scales

Let $`Y=P(X)`$ for a scalar rational polynomial $`P`$ of a vector $`X`$ of the above counts; vectors of such polynomials work jointly. This includes the number of copies of any fixed finite graph, connected or not, induced or not. First expand absent edges by inclusion-exclusion. Multiply the counts of its connected components and remove identifications of vertices from different components. Each nontrivial identification either gives zero, or gives an occurrence with fewer components (discard duplicate edges). Iterate. The same works with specified actual faces and independent local order data, listing all compatible merges. This does not prescribe relative positions of disjoint components in the complementary regions of one another.

Use $`h_0,L=\operatorname{span}_{\mathbb R}\Lambda`$ from [I, Theorem 1]. Form the polynomial in $`t`$ with vector argument $`z'`$

```math
 \begin{split}
  B(t)&=t^2\mu+\chi(S)h_0,\\
  P(B(t)+t z')-P(B(t))&=\sum_{j\ge1} t^j P_j(z').                  \tag{14}
 \end{split}
```

Let $`D`$ be the highest nonzero index, or zero if none, and $`d`$ the highest index still nonzero after restriction to $`L`$, with the same convention. These are finite rational calculations. A deterministic size parameter may also be included as a coefficient polynomial in $`t^2`$.

**Theorem 2.** The exact distribution of $`Y`$ jointly with the high marks is approximated in total variation by applying $`P`$ to the rounded model of [I, (3)] with independent model marks. If $`D>0`$,

```math
                \frac{Y-P(B(\sqrt m))}{m^{D/2}}
                            \ \Longrightarrow\ P_D(Z)
```

with convergence of all moments, including when the limit is zero. At the typical scale, if $`d>0`$,

```math
                \frac{Y-P(B(\sqrt m))}{m^{d/2}}
                            \ \Longrightarrow\ P_d(Z),              \tag{15}
```

a nonconstant polynomial of a Gaussian vector. If $`d=0`$, $`Y=P(B(\sqrt m))`$ except with probability $`O(m^{-1/4})`$. For every $`d>0`$, (15) holds with all moments **conditional on the principal coset**. If $`d=D`$, the conditioning is not needed.

Indeed the total variation assertion follows by a deterministic pushforward. Set $`Z'_m=(X-B(\sqrt m))/\sqrt m`$. Its Gaussian and moment limits are unchanged, so substitution proves the first limit. On the principal coset $`ma+\chi(S)h_0+\Lambda`$ of [I] we have $`Z'_m\in L`$ exactly since $`\mu-a\in L`$. The exceptional probability tends to zero and conditioning on the coset preserves every fixed moment limit by (1) and Hölder. Substitute again, now on $`L`$. Every $`P_j`$ vanishes at zero, and $`Z`$ has full support on $`L`$, giving nonconstancy in (15). This proves the theorem.

**Why not assert unconditional moment convergence at the typical scale?** Take the projective plane and let $`U`$ count copies of $`K_5`$, $`W`$ the number of two-edge paths up to reversal. Set

```math
                           Y=W+m^2 U.
```

This is a rational linear combination of ordinary, possibly disconnected, graph counts since $`3m`$ is the edge count. There is no planar copy of $`K_5`$. Its coordinate in $`\mu,a,h_0`$ and on $`L`$ is zero, by the planar and mesh computations of [I, §§2–4; II, §7]. In contrast $`W`$ has nonzero limiting variance by [II]. Thus $`d=1`$, and the limiting law in (15) is centred Gaussian.

Here is a lower bound requiring no estimate on multiplicity of all embedded copies. Use the triangulation on $`\{\infty\}\cup\mathbb Z/5`$ with faces

```math
             \{\infty,i,i+1\},\qquad\{i,i+1,i+3\}\quad(i\bmod 5).
```

It has complete graph $`K_6`$, each edge used twice, and links which are simple two-regular graphs on five vertices and hence cycles. Its Euler characteristic is one. Open one face and root at a fixed flag of a remaining face. Sew in any numbered simple triangulated triangle of the required size. The rooted results are distinct: across each specified side the next face is determined, so traversing the connected dual of the retained patch from the flag recovers the patch and the numbering of its hole. The number of choices is of order $`\rho^{-m}m^{-5/2}`$ by the sphere count. The total number of rooted maps is of order $`\rho^{-m}m^{-5/4}`$ by [S, §3]. Thus $`\Pr(U>0)\gg m^{-5/4}`$, already enough to give

```math
 \frac{\mathbb E Y-P(B(\sqrt m))}{\sqrt m}
        \ \ge\ o(1)+m^{3/2}\Pr(U>0)\ \longrightarrow\ +\infty .
```

A gauge based on typical values alone would give the wrong mean. $`\square`$
