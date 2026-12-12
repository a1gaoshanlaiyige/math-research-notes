# Gaussian degree vectors on every closed surface
## A local limit theorem, an arithmetic covariance and independence from extremes

*Research manuscript. Proposed proof; not externally refereed. No priority claim is made.*

**中文导读。** 任意固定闭曲面上，数出度为三、四、五……直到任意预设上限的顶点各有多少。把这些数减去各自的线性主项再除以规模的平方根，会出现同一个多元高斯分布。更强的是，直接在整数格点上算概率也成立；协方差矩阵正定，每一项都能用有限次有理运算算出。把高位榜单也留下，低度计数和三类极值的联合分布仍可用独立的离散高斯与带标记的泊松过程近似。证明中的关键标量是 $`4/5`$：局部剥面会稍微改变地图的大小，欧拉公式却恰好给出确定这项误差所缺的一个方程。

## 1. Result and notation

Let $`S`$ be any fixed closed connected surface. Take a uniform flag-rooted simplicial triangulation with $`2m`$ triangular faces up to isomorphism. For $`j\ge3`$ write $`Y_j`$ for its number of vertices of degree $`j`$. Put

```math
 \rho=27/256,\quad q=3/4,\quad
 p_j=\frac{8(j-2)}{4j^2-1}\binom{-3/2}{j}(-q)^j,\qquad p_2=0 .
```

Fix $`b\ge3`$; in vector notation write $`Y=(Y_3,\ldots,Y_b)`$, $`p=(p_3,\ldots,p_b)`$, $`d_0=b-2`$, and $`Z=(Y-mp)/\sqrt m`$. In particular $`p_3=2\rho`$.

**Theorem 1.** There is a positive definite rational matrix $`\Sigma=\Sigma_b`$, independent of $`S`$, for which

```math
 \begin{split}
 Z &\ \Longrightarrow\ N(0,\Sigma),\\
 \sup_{y\in\mathbb Z^{d_0}}\left|
   m^{d_0/2}\Pr(Y=y)-\phi_\Sigma((y-mp)/\sqrt m)\right|&\longrightarrow0 .
                                                                    \tag{1}
 \end{split}
```

Here $`\phi_\Sigma`$ denotes the centred normal density. A finite procedure for the entries is given in §7. In particular

```math
 \Sigma_{3i}=2\rho\left(\alpha_i-p_i\right),
 \qquad \alpha_i=\mathbf1_{\{i=3\}}+
                        \frac{(i-1)p_{i-1}-i p_i}{2}.              \tag{2}
```

For example $`\Sigma_{33}=2\rho(1-5\rho)`$.

**Theorem 2.** Round $`mp+\sqrt m\,N(0,\Sigma)`$ coordinatewise to the nearest integers. Use independently the Poisson model of [Extreme degrees on a fixed surface](degree-extremes-on-surfaces.md), denoted by [D], including the independent marked common-neighbour processes of [Common-neighbour extremes](common-neighbour-extremes.md), denoted by [C]. The joint law of these models is within $`o(1)`$ in total variation of the corresponding joint law in the triangulation.

More explicitly, beside $`Y`$ keep the vertex counts at all degrees
$`j\ge\lceil(1-10^{-4})\log_{4/3}m\rceil`$, and all nonadjacent and adjacent pair counts at codegrees $`j\ge\lceil(1-10^{-4})\log_{32/5}m\rceil`$. Their independent Poisson means are, respectively,

```math
       mp_j,\qquad (81/4)m x^{j-1},\qquad
                        3m(j-1)(1-x)^2 x^{j-2},\qquad x=5/32.
```

The optional marks are the full ordered sector lists and gap positions with the laws in [C, Theorem 3], using the good pairs there. One may instead forget the marks and keep all high pairs.

For planar background see [Gao–Wormald on degree counts, Theorems 1–2](https://users.monash.edu.au/~nwormald/papers/degconcrev.pdf#page=2) and [their high-moment argument for copies of a subtriangulation, §4](https://users.monash.edu.au/~nwormald/papers/moments.pdf#page=6). A star of degree larger than three does not have triangular boundary. We use the one-centre peeling from [D] instead of enumerating arbitrarily many distinguished stars. The letter “local” in (1) refers to individual lattice probabilities, not just neighbourhoods in the graph.

### Inputs and conventions

We use [C, §§2–4, 6–8] and [D, §§2–7], with no exact asymptotic for the total number on a nonspherical surface. On a nonsphere write $`a_m`$ for mass with inverse automorphism weights, and on the sphere keep an ordered face called the cap, using the rooted count for $`a_m`$. Write $`\bar a_m`$ for the unrooted mass on either. There are $`12m`$ flags with trivial stabilizers. Thus the laws on invariant statistics are the same. On a sphere, when counting marked vertices **off** the cap the correction for degree $`j`$ is exactly $`1-j/(2m)`$ for such statistics.

Throughout, $`P(m)`$ denotes a bound $`C(1+\log m)^C`$, possibly different at each occurrence. Constants may depend on $`S,b`$ and fixed tests. A negligible error is $`O_A(m^{-A})`$ for every fixed $`A`$. Use $`\ell^1`$ for coefficient sequences indexed from three, represented by $`U(w)=\sum_{j\ge3}U_j w^{j-3}`$; convolutions with ordinary power series have their usual meaning. We write

```math
              \mathcal L U=\sum_{j\ge3} U_j/(2j)
                        =\tfrac12\int_0^1 w^2U(w)\,dw .
```

We recall the essential input. With $`D_i(c)`$ the series of simple triangulations of a numbered polygon of length $`i`$, $`c`$ per triangle, let $`D_2=1`$, $`z=c^2,\ b_i(z)=c^i D_i(c),\ d(z)=b_3/z`$. These $`b_i`$ are indexed disc series, not the fixed upper degree $`b`$. Set

```math
 \begin{split}
 B(w,z)&=\sum_{i\ge2} b_i(z)w^{i-2},\\
 K(w,z)&=1-(1+d)w+2w^2B,\qquad F(w,z)=12B/K .
 \end{split}
```

By [D, (8)–(9), (16)] at $`z=\rho`$,

```math
 \begin{gathered}
 d=1/8,\quad K=(1-qw)^{3/2},\quad F_j=2jp_j,\quad
                 \rho^s[z^s] b_i(z)\le C(i+1)^C q^i(1+s)^{-5/2}.   \tag{3}
 \end{gathered}
```

The coefficient bound also holds for $`b_i/z`$. Without an argument use the critical values. The mass ratios, disc tails and degree bounds we use are [D, (3)–(5), (13)]:

```math
 \begin{gathered}
 \frac{a_{m-1}}{\rho a_m}=1+O(\sqrt{\log m/m}),\qquad
 \sum_{s>J,\ r=m-s}
   \frac{r a_r}{a_m}\rho^{-s}(1+s)^{-5/2}
                   \ll mJ^{-3/2}+\log(m+1),\\
 \mathbb E\sum_{\deg v\ge j}\deg v\ll m e^{-0.020j},\qquad
 \mathbb E(2jY_j)\ll (j+1)^2(m q^j+0.995^j),\\
       |Y_3-2\rho m|\le\sqrt m\,\log m
                          \quad\text{with negligible exception}.    \tag{4}
 \end{gathered}
```

The last line follows by the same exponential-moment proof as [D, (5)] with $`s=\pm \epsilon\log m/\sqrt m`$ for sufficiently small fixed $`\epsilon>0`$: the quadratic loss is at most $`C\epsilon^2\log^2m`$ in the exponent, against $`\epsilon\log^2m`$. The first ratio applies also to $`\bar a`$. The degree estimate without cap exclusion follows from the one there by the cap factor at logarithmic degrees and the crude tail at larger ones. In all sums with smaller triangulations include only admissible sizes.

## 2. Coarse fluctuations

Here and below a test at a smaller size $`r`$ uses the **same** centring $`mp`$ and denominator $`\sqrt m`$, unless explicitly varied. Put

```math
 J_j=2jY_j,\qquad
 A_j(r;f)=\mathbb E_r[J_j f(Z)]\times
   \begin{cases}1-j/(2r)&S\text{ a sphere},\\1&\text{otherwise}.\end{cases}
```

First we show, uniformly through $`j\le 201\log m`$,

```math
       \mathbb E_m |J_j-m F_j|\le P(m)\sqrt m .                    \tag{5}
```

In this section a bounded Lipschitz test may even use a single other degree coordinate of index $`O(\log m)`$ in the same scaling, with bounded Lipschitz constant independent of that index.

Here is a reminder of the exact comparisons in [D, (11)]. Select a vertex $`o`$ of degree $`j`$ off the cap and a directed edge $`uv`$ of its link. Peel the triangle $`uvw`$ on the other side of $`uv`$. We retain $`w`$ also as a formal variable when no vertex is in question. For a series $`H`$ write

```math
   H*A_k=\sum_s [z^s]H(z)\frac{a_{m-s}}{a_m} A_k(m-s;f).
```

Suppressing $`m,f`$ on unshifted terms, we have

```math
 A_{j+1}=A_j+d*A_j+(b_j/z)*A_3
              -2\!\sum_{i+k=j+1,\ i\ge2,\ k\ge3} b_i*A_k
                            +\mathcal R_j(f).                        \tag{6}
```

There is an exception from the cap or an essential triangle through the centre of magnitude at most $`P(m)\|f\|_\infty`$ in this range, by [D, §§2, 4]. The other terms in $`\mathcal R_j`$ compare the test **after minus before** each of these moves, summing over directed marks:

1. Flip $`uv`$ to $`ow`$ if $`w`$ is not a link vertex, with positive sign.
2. At a blocked inverse, glue a discarded polygon to the retained cone. The two terms $`d*A_j,(b_j/z)*A_3`$ have positive sign. The discarded and retained rim lengths are $`3,j`$ or $`j,3`$.
3. If $`w`$ is an old corner, glue the discarded $`i`$-gon and the peeled face to the retained cone of length $`k`$. There are two placements, both with negative sign.

The gluing is from the smaller map to the larger one. This fixes all signs for the proof. In (6) the test counts the marked vertex too.

Write $`J=\lfloor m^{2/5}\rfloor`$ for the shift cutoff. In each convolution the terms with $`s>J`$, even ignoring the restrictions of a test or a comparison, have mass $`O(P(m)m^{2/5})`$. Indeed use (3), $`A_k(r;1)\ll r`$ and (4). The same bound holds for the corresponding frozen tails, using $`\sum_{s>J}(1+s)^{-5/2}=O(J^{-3/2})`$. For $`s\le J`$, a test changes by $`O((s+1)/\sqrt m)`$ in each gluing, since $`s`$ vertices are added and only boundedly many old vertices change degree. A flip costs $`O(1/\sqrt m)`$. Using the first-moment summability in (3) and $`a_{m-s}/(a_m\rho^s)=1+O(P(m)s/\sqrt m)`$ proves

```math
                         |\mathcal R_j(f)|\le P(m)\sqrt m .
```

For the size shift itself insert a new degree-three centre in a uniform face. The unrooted output law is biased by $`Y_3/\mathbb E Y_3`$. Thus up to a negligible error the relative bias is $`O(P(m)/\sqrt m)`$ by (4). A single insertion changes $`J_k`$ by $`O(k)`$, and $`f`$ by $`O(1/\sqrt m)`$. The cap correction contributes a smaller error. Consequently

```math
       |A_k(m-s;f)-A_k(m;f)|\le P(m)s\sqrt m\qquad (s\le J).
```

Summing as before allows replacement of $`H*A_k`$ by $`H(\rho)A_k`$ with error $`P(m)\sqrt m`$. Also $`A_3=12\rho m\mathbb E f+O(P(m)\sqrt m)`$.

Since $`[w^l]K^{-1}=O((1+l)^{1/2}q^l)`$, the frozen recurrence (6) now gives

```math
         A_j(m;f)=m F_j\mathbb E f+O(P(m)\sqrt m).
```

Indeed in series notation its exact leading equation is $`K A=(B/\rho) A_3`$. The cap factor may be removed at a cost $`O(j)`$. Use the bounded Lipschitz test obtained by clipping $`(Y_j-mp_j)/\sqrt m`$ to $`[-1,1]`$. Since $`u\,\mathrm{clip}(u)\ge |u|-1`$, this gives (5). The same coarse estimate applies with $`r`$ in place of $`m`$, from its own centring at $`r`$, for $`m-J\le r\le m`$ and $`j\le\lceil200\log m\rceil`$.

## 3. First-order size transport

Use a bounded test $`f`$ with two bounded continuous derivatives. Set

```math
 \begin{split}
   G_m&=\mathbb E_m\nabla f(Z),\\
   U_j&=\big(A_j(m;f)-mF_j\mathbb E_m f(Z)\big)/\sqrt m,\qquad
   \xi_m=U_3/(12\rho)-\alpha\cdot G_m ,
 \end{split}
```

where $`\alpha`$ is as in (2). In particular $`|\xi_m|\le P(m)`$. Uniformly for $`k\le\lceil200\log m\rceil`$ and $`0\le s\le J`$,

```math
 \frac{a_{m-s}}{a_m\rho^s} A_k(m-s;f)
    = A_k(m;f)+s\sqrt m\, F_k\,\xi_m+O(P(m)(s+1)^2).                \tag{7}
```

To prove this first omit the possible cap, and write $`r`$ for an intermediate size. If $`Y^-,Y^+`$ denote the before and after vectors under one random insertion at size $`r-1`$, then

```math
         \mathbb E[Y^+_i-Y^-_i\mid\text{starting map}]
         =\mathbf1_{\{i=3\}}+
                     \frac{(i-1)Y^-_{i-1}-iY^-_i}{2(r-1)}.
```

This differs from $`\alpha_i`$ in $`L^1`$ by $`O(P(m)/\sqrt m)`$, by (5). All increments are bounded. For

```math
        \xi(r)=
 \frac{\mathbb E_r[(Y_3-2\rho r)f(Z)]}{2\rho\sqrt m}
                          -\alpha\cdot\mathbb E_r\nabla f(Z),
```

one has

```math
            |\xi(r)-\xi(r-1)|\le P(m)/\sqrt m .
```

Indeed in the bias comparison the centred variable divided by $`\sqrt m`$ and the bias deviation are bounded by $`O(\log m)`$ and $`O(P(m)/\sqrt m)`$ respectively outside negligible events by (4). The insertion changes the centred variable and either test by $`O(1/\sqrt m)`$. Also $`\xi(m)=\xi_m+O(1/\sqrt m)`$ by the cap convention.

For the precise unit shift, let $`\bar A`$ denote the unrestricted weighted count. Then

```math
 \frac{\bar a_{r-1}}{\rho\bar a_r}
       \mathbb E[J_k^+ f(Z^+)]
     =\mathbb E_r\left[\frac{Y_3}{2\rho(r-1)}J_k f(Z)\right],
```

where the left expectation is under the insertion experiment. Subtract $`\bar A_k(r;f)`$ on the right. In the difference replace $`J_k`$ by $`rF_k`$ with error $`O(P(m))`$: use (4) for the bias deviation and (5) for the $`L^1`$ error. The deterministic difference between $`r`$ and $`r-1`$ costs only $`O(1)`$. To pass on the left from plus to minus, the direct change of $`J_k`$ costs $`O(k)`$. Taylor expansion of $`f`$ subtracts

```math
              \sqrt m\,F_k\,\alpha\cdot\mathbb E_r\nabla f(Z)
                         +O(P(m)).
```

Here the quadratic error is bounded after multiplication by $`J_k\le12r`$. The linear term uses (5) to replace $`J_k^-`$ by $`(r-1)F_k`$, the conditional mean just computed, the gradient comparison under insertion, and (4) for the ratio. The replacement of $`r/\sqrt m`$ by $`\sqrt m`$ costs $`O(1)`$ since $`m-r\le J`$. Thus the unit-shift difference is $`\sqrt m F_k\xi(r)+O(P(m))`$. On the sphere restoring the cap factors and mass ratio costs only $`O(P(m))`$, since $`a_r=12r\bar a_r`$. Telescoping these differences, with (4) for products of ratios and the displayed variation of $`\xi(r)`$, proves (7).

For $`H`$ any of the series in (6), we obtain

```math
      H*A_k=H(\rho) A_k+\sqrt m\,\rho H'(\rho) F_k \xi_m
                                      +O(P(m)m^{2/5}).              \tag{8}
```

For $`s\le J`$ the summed error of (7) is $`O(P(m)\sqrt J)`$ by (3). Use the large tail from §2 and $`\sqrt m \sum_{s>J}s(1+s)^{-5/2}=O(m^{3/10})`$ for the missing derivative tail. In particular (8) never assumes an asymptotic expansion of the ratio of consecutive surface counts to order $`1/m`$.

## 4. Local marks and the peeling increments

We detail the local input, including how to compute it. An **oriented occurrence** below starts with the centre of a prescribed degree $`j`$ and a directed link edge, thus with a fixed flag. The star and any further indicated faces are specified by their incidences, not just by their number.

**Local observation.** Take the full star at the centre and, if requested, the outer face at a specified link edge, permitting a test of whether its third corner is already on the link. We may further inspect the complete star of any one specified vertex in this patch when asking whether it has a specified bounded degree. For any fixed such test, the expected number of oriented occurrences divided by $`m`$ has a rational limit independent of $`S`$. If we weight occurrences by a bounded Lipschitz test $`g(Z)`$, the normalized expectation is this same constant times $`\mathbb E_m g(Z)+o(1)`$. This last notation means the product with $`\mathbb E_m g(Z)`$, plus an additive $`o(1)`$, without assuming that the expectations converge.

Here is a proof and evaluation rule.

* The patch $`P`$ has bounded size, counting a requested star of fixed degree. Expand the possible incidences and coincidences into a finite list, using only simplicial complexes. If a complete star is specified, its link cycle forces completeness, since an ambient vertex link is a single cycle. These patches have a two-connected graph: start with a wheel, then add a triangle along an edge or another wheel sharing an edge. Their faces are connected across edges, so fixing the initial flag kills every automorphism. One may list local orders in a regular neighbourhood, identifying isomorphic flagged patches with those orders. A particular occurrence fixes this information; there is no multiplicity for a choice of orientation of the surface.
* Apart from $`o(m)`$ expected marks, every cycle of the patch is null homotopic. Indeed any exception is within bounded distance of a simple essential cycle of bounded length. The proof of [C, §4] works for any fixed bound on the length, as noted in [D, §2]; the number of nearby flags is bounded by a fixed power of the maximum degree times the short-cycle count. On the sphere we may exclude patches meeting the cap at a vertex, also with $`o(m)`$ expected loss by (4). In using the cap as an exterior marker below it suffices to exclude the cap itself as a patch face; any incidences with its boundary may be retained.
* In the absence of essential cycles the graph lies in a disc. For example, a thin connected regular neighbourhood has trivial image on fundamental groups, as its graph is generated by simple cycles. It is orientable, and cannot contain a pair of curves with intersection one modulo two. It is therefore planar. Each of its boundary circles is separating and bounds a disc; the complementary pieces attach at a single boundary each. On a nonsphere exactly one carries the surface topology: two such pieces would make their separating circle essential, and none would make the surface a sphere. Fill the other disc components to see the assertion. On the sphere use the cap to specify the outside. The planar embedding of the two-connected graph has simple facial walks: a repeated vertex on one face separates its incident sectors and would be a cut vertex. Thus apart from the faces specified in $`P`$ there are polygonal apertures. One is active, carrying the rest of the surface or the cap. On the sphere the case of the whole surface already being specified cannot contribute at unbounded sizes.
* For a fixed choice of active aperture, fill each other polygon by a simple disc. Count the active exterior with rim length $`k`$ by coning that rim to a degree-$`k`$ vertex with a directed link edge. The boundary order is fixed by one predetermined directed edge on the aperture. Hence the number of exterior choices at size $`r`$ after coning is $`a_r A_k(r;1)`$, with the cone vertex off any cap. This is because a directed link edge fixes the entire cyclic order, and the flag has trivial stabilizer. Impose simplicity of the union. The only possible extra edge coincidences are chords joining two boundary vertices already joined elsewhere, including a chord used by two different fillings. Exclude these by finite inclusion-exclusion over the relevant chords in the apertures. No duplicate triangle remains: a duplicated triangle without a duplicated nonrim edge would have to occupy both sides of a triangular rim and exhaust the sphere. A closed exceptional sphere of bounded size can be ignored here.
* Any specified chords in an ordinary aperture must be noncrossing, in which case they give a product of the series $`D_i`$ over the resulting polygons. In the active aperture a chord making an essential triangle with the auxiliary cone point costs $`o(m)`$ in the marked count. Otherwise each chord separates, cutting off a disc, and the same polygon rule applies with a choice of exactly one remaining active polygon. To see the rule, cut successively along the disjoint chord interiors. A chord separates because the circle completed through the cone point bounds a disc. Thus endpoints cannot alternate, and after the cuts only one piece can carry the topology or the cap. Conversely the pieces glue with the chords counted once, since distinct polygon regions can share only an edge or a vertex. For a potential essential-chord error one may first truncate all the ordinary fillings at fixed size as justified next, then use the short-cycle estimate at the active cone.
* With all ordinary fillings fixed, let $`f_0`$ count the patch and ordinary faces and let $`k`$ now denote the final active rim length. The coned size is $`r=m-(f_0-k)/2`$. The limiting normalized count is

```math
                         (\sqrt\rho)^{f_0-k} F_k.                   \tag{9}
```

Use (4), (5) for this assertion; a Lipschitz test changes by $`O(1/\sqrt m)`$ for fixed pieces, and its expectation at sizes a bounded distance apart differs by $`o(1)`$ by the size bias. For an inclusion-exclusion term the test can be taken on the coned exterior alone after this replacement on the valid gluings. Thus no test of a nonsimplicial union is needed.

To justify summing (9), we may even ignore edge conflicts. For fixed rims the total critical weights in the ordinary polygons at total size $`s`$ have tail coefficients $`O((1+s)^{-5/2})`$ by (3) and the largest summand bound for a fixed convolution. Here one can sum their coned sizes and change the index by a fixed constant to count $`s=m-r`$. By (4), the normalized cost of shifts $`s>J_0`$ is $`O(J_0^{-3/2}+m^{-1}\log m)`$ for sufficiently large fixed $`J_0`$. This also justifies applying the same finite chord rules and then summing all the critical series. Thus in (9) the fixed patch costs $`(\sqrt\rho)^{f(P)}`$, ordinary polygons cost $`D_i(\sqrt\rho)`$ and the active one costs $`(\sqrt\rho)^{-k}F_k`$. By parity all powers of $`\sqrt\rho`$ apart from those already in the rational $`b_i`$'s combine to even powers. This proves the observation, including its finite rational rule.

**The increment series.** Define vectors $`C_l`$ with coordinates indexed by $`3,\ldots,b`$, using $`C_3=0`$. For $`l=j+1`$, take the three operations of (6) with their signs and with the exact placements specified there. Use the following weights:

* A flip uses the limiting oriented-occurrence mass just computed.
* In a gluing use this limiting mass on the retained cone (total $`F_k`$ for a given directed marking convention). For the ordinary disc multiply by the critical weight for its series $`H=b_i`$ or $`b_i/z`$, as in (6). The discarded $`i`$-gon has fixed boundary order.

In each case sum, with these weights, the vector **change in $`Y`$** from before to after. This is $`C_l`$, and $`C(w)=\sum_{l\ge3} C_l w^{l-3}`$. In a gluing each affected old vertex keeps its old incident edges and can gain edges. Its contribution in coordinate $`i'\le b`$ therefore requires only the old degrees through $`b`$. In a flip degrees change by one and old degrees through $`b+1`$ suffice. Add the contributions one vertex at a time; there is no need to specify two extra stars simultaneously. The definitions are thus covered by the local observation for each fixed discarded polygon and filling. By (3), the bound $`O(1+s)`$ on the change in a gluing with shift $`s`$ and $`F_k\ll(k+1)^2q^k`$,

```math
                          \|C_l\|\ll(l+1)^C q^l.                    \tag{10}
```

The sum over disc sizes in the definition is absolutely convergent; §7 makes it finite to evaluate.

For every bounded $`C^2`$ test as above, the contribution of $`\mathcal R_j(f)`$ in (6) satisfies

```math
       \sum_{3\le j<\lceil200\log m\rceil}
       \left|\mathcal R_j(f)/\sqrt m-C_{j+1}\cdot G_m\right|=o(1).    \tag{11}
```

To check this, use the large-shift error from §2, divided by $`\sqrt m`$, and discard the cap and essential exceptions the same way. At $`s\le J`$ the Taylor remainder per mark is $`O((1+s)^2/m)`$. By (3) the total remainder divided by $`\sqrt m`$ is bounded by $`P(m)(1+\sqrt J)/\sqrt m=o(1)`$, also allowing the flips. The linear terms now use the expected counts per unit size with test $`\nabla f`$ at the starting map; (9) and the local observation apply to each fixed $`j`$ and fixed inserted piece. For the sums, the normalized retained masses are bounded by $`C(k+1)^2(q^k+0.995^k/m)`$ by (4), and the small-shift ratios after dividing by $`\rho^s`$ are uniformly bounded. This and (3) give a summable majorant in the rim lengths and $`s`$ even with the factor $`1+s`$. The flip terms have the analogous bound directly. This proves (11) by truncation. All the $`o(1)`$'s here can be taken uniformly for a fixed bound on the test and its first two derivatives.

## 5. The scalar equation

Use primes for $`z`$-derivatives from below at $`\rho`$. They exist for the coefficients in (3) by first-moment summability, with bounds of a polynomial times $`q^j`$. For $`U(w)=\sum U_j w^{j-3}`$, (6), (8), (11) give

```math
           U=F\,\alpha\cdot G_m
              +\rho F'\,\xi_m+K^{-1} C\cdot G_m+o_{\ell^1}(1).     \tag{12}
```

Here products by a vector-valued series followed by a dot product are taken coefficientwise in the vector coordinate. To verify the formula, the recurrence for $`F(w,z)`$ is precisely the scalar homogeneous peeling relation with critical coefficients replaced by the coefficients at $`z`$, and initial value $`F_3(z)=12z`$. Differentiate that relation. Its inhomogeneous part consists of the derivatives of the convolution weights times $`F_k`$, exactly the shifts in (8) after multiplying by $`\rho\xi_m`$. The remaining initial value is $`U_3-12\rho\xi_m=12\rho\alpha\cdot G_m`$. A zero initial value and an additive source $`C_l`$ at each new level $`l`$ have solution $`K^{-1}C`$ by [D, (16)]. Through $`\lceil200\log m\rceil`$ the total residual tends to zero by (8) and (11), and multiplication by $`K^{-1}`$ has bounded $`\ell^1`$ norm. Beyond the cutoff use the exponential tail in (4) on the left and (3), (10) and $`|\xi_m|\le P(m)`$ on the right. This proves (12).

The vertex sum supplies the missing scalar. In fact,

```math
                        \mathcal L F=1,\qquad
                    \rho\,\mathcal L F'=4/5 .                       \tag{13}
```

For the first identity one can use (4)–(5) and the total $`m+\chi(S)`$ of vertices. For the second use [D, (8)] to write

```math
 \mathcal L F(w,z)=3\int_0^1
                \left(1-\frac{1-(1+d(z))w}{K(w,z)}\right)\,dw .
```

Here $`\mathcal L`$ acts in $`w`$. At the endpoint $`d'=16/9`$ by $`d=t(1-2t)`$, $`z=t(1-t)^3`$. Differentiating the squared kernel
$`K^2=(1-(1+d)w)^2+4zw^2(1-w)`$
gives

```math
 \rho\mathcal L F'=6\rho\int_0^1
     \frac{w^2(1-w)}{(1-3w/4)^{7/2}}\,dw=\frac45 ,
```

by $`u=\sqrt{1-3w/4}`$. The kernel is bounded away from zero on this interval.

By Euler's formula $`\mathcal L U=O(m^{-1/2})`$; omitting cap vertices can change the underlying sum by at most three. Thus, with a row vector $`v`$,

```math
    \xi_m=v\cdot G_m+o(1),\qquad
    v=-\tfrac54\big(\alpha+\mathcal L(K^{-1}C)\big).                 \tag{14}
```

For $`3\le j\le b`$ let $`\Sigma_{j,\cdot}`$ be the row

```math
        \frac{F_j\alpha+\rho F'_j v+(K^{-1}C)_j}{2j}.               \tag{15}
```

It follows from (12) that

```math
             \mathbb E[ Z_j f(Z) ]=
                          \Sigma_{j,\cdot}\cdot G_m+o(1).           \tag{16}
```

The cap factors contribute only $`o(1)`$ in these finitely many coordinates.

Apply (16) to $`f(z)=\exp(i t\cdot z)`$, by real and imaginary parts, and write $`\varphi_m(t)=\mathbb E e^{i t\cdot Z}`$. We have
$`\nabla\varphi_m=-\Sigma t\,\varphi_m+o(1)`$ uniformly on compact sets. Integrating along straight lines from zero gives the pointwise limit $`\exp(-t^\mathsf{T}\Sigma t/2)`$, also locally uniform. It is a characteristic function, and passage to the limit in the gradient equation shows $`\Sigma`$ is symmetric (compare with the derivative of the displayed function). Thus $`\Sigma`$ is positive semidefinite, and we have the asserted weak limit. Strict definiteness follows in §8.

## 6. A spherical calibration

We show $`v=-p`$. This eliminates the infinite sum in (14) and proves (2). It suffices to work on the sphere since all constants in (15) are universal.

Tilt the unrooted law of size $`m`$ by $`\exp(tY_3/\sqrt m)`$ for fixed $`t>0`$. Set $`u=e^{t/\sqrt m}-1`$. By subset marking at degree three as in [D, §2], at sufficiently large sizes the partition function is exactly

```math
           \sum_{r\ge0}\frac{\bar a_{m-r}}{\bar a_m}
                         \binom{2(m-r)}r u^r .
```

The tilted law is a mixture with these weights: at size $`m-r`$ choose $`r`$ distinct faces uniformly and insert one centre in each. The weight comparison with Poisson mean $`\lambda_m=2\rho m u`$ is particularly simple. On the sphere $`\bar a_m=t_{m-1}/(12m)`$, where $`t_l`$ is the Tutte number [C, (3)]. Feasibility implies $`r\le2m/3`$, so $`\bar a_{m-r}/(\bar a_m\rho^r)`$ is uniformly bounded by the factorial formula. Each term is therefore at most a constant times $`\lambda_m^r/r!`$, and for $`r\le C\sqrt m`$ it is bounded below by a positive constant depending on $`C`$ times the same number, by the falling products. Consequently $`r/\sqrt m\to 2\rho t`$ in the mixture, in probability, and

```math
             \sup_m \mathbb E_m e^{tZ_3}<\infty
```

because $`\lambda_m-2\rho t\sqrt m=O_t(1)`$. This holds also with $`2t`$, so tilting the Gaussian limit is justified. It translates that limit by $`t\Sigma_{\cdot,3}`$.

On the other hand the mixture translates it by $`2\rho t(\alpha-p)`$. Indeed at the smaller size use its own Gaussian limit, with centring difference $`-rp`$ in the unscaled counts. Summing individual insertion changes computed on the smaller map gives mean $`r(\alpha+o_{\mathbb P}(1))`$, by (5) and the conditional means in §3. Conditional sampling without replacement of bounded entries gives variance $`O(r)`$ in each coordinate. The error from corners hit more than once is bounded by a constant times the number of sampled face pairs sharing a vertex. At $`r=O(\sqrt m)`$ and maximum degree at most $`(\log m)^2`$, its conditional expectation is $`O((\log m)^2)`$, by counting incident pairs. The excluded degree event is negligible. Thus the net insertion change is $`r\alpha+o_{\mathbb P}(\sqrt m)`$. All these estimates hold uniformly on bounded ranges of $`r/\sqrt m`$; convergence in law at the smaller size is uniform there since its minimum tends to infinity. This proves the second description of the tilt.

Comparison of translations proves (2). Since $`F_3=12\rho,\ F'_3=12,\ C_3=0`$, equation (15) now gives $`v=-p`$.

## 7. Finite computation of the covariance

The resulting formula is

```math
      \boxed{\displaystyle
        \Sigma_{ji}=p_j\alpha_i-\frac{\rho F'_j}{2j}p_i
                       +\frac{(K^{-1} C^{(i)})_j}{2j}.}              \tag{17}
```

Here $`C^{(i)}`$ is coordinate $`i`$ of the increment series. The series for $`K^{-1}, B`$ and their critical derivatives to any fixed degree in $`w`$ require only rational operations by [D, (8)] and its parametrization: $`d'=16/9`$ and $`B`$ satisfies a quadratic with constant term of the linearized kernel equal to one.

We explain why $`C_l^{(i)}`$ too is computable by finitely many rational operations. In §4 the sums of marks on the retained pieces already have this property. For a discarded disc with prescribed rim $`a\ge3`$, cone off the rim. Its fixed boundary order corresponds to a directed link edge at the cone point on a sphere. The critical mass of such objects is $`b_a=b_a(\rho)`$, counting all faces of the coned sphere. The mass with an extra bounded local star test at a specified rim vertex is rational by the same finite-patch calculation: now **all** apertures are ordinary, weighted by $`D_l(\sqrt\rho)`$. If the patch fills the sphere there are no apertures and it is counted directly. Unlike (9) this is a sum at critical weight on the sphere, not a normalized limit. A tested patch in this calculation is again connected across edges and its initial flag has trivial stabilizer.

It remains to count occurrences of degree $`i`$ deep inside the discarded disc. For a fixed $`i\ge3`$ define

```math
      M_a=\sum_{A}\frac{\rho^{m(A)}}{|\operatorname{Aut} A|}
                                  (2aY_a(A))Y_i(A),\qquad a\ge3,
```

over unrooted simplicial spheres. These sums are finite: the first marked series is $`b_a`$ and $`Y_i\le m+2`$, so use (3). Use $`M_2=0`$ for the formal edge with **no** counted vertices. Write

```math
           U_i=b_i/(2i),\quad U_2=0,\qquad
           U_*=(B(1,\rho)-\rho)/6 .
```

Here $`U_i`$ now denotes a scalar spherical mass, distinct from the fluctuation sequence in §3. The mass of $`2m`$ over spheres is $`U_*`$, by summing $`2aY_a`$ over $`a\ge3`$. With the derivative taken before evaluation,

```math
 M_3=6\rho\left(2\rho U'_i+
       \mathbf1_{\{i=3\}} U_*+(i-1)U_{i-1}-i U_i\right)
                             +4\rho^2\mathbf1_{\{i=3\}} .            \tag{18}
```

Indeed delete the marked degree-three vertex. In reverse sum over all $`2m`$ insertion faces and use (2)'s one-insertion counting rule. The sole exception for one deletion is the tetrahedron, giving $`6\cdot4\cdot4/24`$ at its weight for $`i=3`$.

For $`j\ge3`$, peel in the **unpunctured** sphere at a marked degree-$`j`$ centre. The old-corner split now has two ordinary polygons with their order fixed, and the blocked inverse has ordinary lengths $`3,j`$. Thus

```math
 \begin{split}
 M_{j+1}={}&M_j+\Delta_{\rm flip}
  -\sum_{a+k=j+1,\ a,k\ge2}
             (M_a b_k+b_a M_k+\Delta_{\rm old}(a,k))\\
   &+\rho^{-1}(M_3 b_j+b_3 M_j+\Delta_{\rm block}(3,j)).            \tag{19}
 \end{split}
```

In $`\Delta_{\rm flip}`$ sum the change of $`Y_i`$ on allowed flips with the original critical weights. In the two product corrections use the product of the coned weights and sum $`Y_i`$ after gluing minus the two coned counts before gluing, including no count at all for an empty edge. The factor $`\rho^{-1}`$ in the blocked term accounts for the loss of two fan faces. Each product has a specified placement at the directed mark as in the ordinary polygon recurrence of [D, §3], not a choice of active side.

All three corrections use just the finite patch rules: on a flip only four vertices matter. In a gluing all nonempty child fans keep their spokes, sharing old vertices or acquiring extra neighbours only at the interfaces. Count any identification by removing its old contributions separately and adding its new contribution once. At each seam vertex in the coned children the degrees up to $`i`$ suffice, since no incident edge in an individual child is lost; across children the common seam edges are counted once, explicitly from the gluing. The contribution of a centre is immediate from its fixed rim length. An empty side is only an edge, already part of the indicated gluing. These prescriptions also cover $`j=3`$ and two empty sides in the old-corner split.

Equations (18)–(19) compute $`M_a`$ to any required finite level. Subtract the contributions of the cone point and rim if only the strictly interior counts are needed. For an ordinary gluing in §4 these interior vertices keep their degrees; the rim counts use just the indicated local tests. The additional factor for $`b_a/z`$ is the rational $`\rho^{-1}`$. Thus all terms through index $`b`$ of $`C^{(i)}`$ are obtained by a finite procedure. This proves rationality in (17).

## 8. Independent switches and lattice probabilities

Here is a family of local moves of full lattice span. Write $`\mathbf e_i`$ for a unit vector in the low counts and set $`\mathbf e_{b+1}=0`$. For each $`j=3,\ldots,b`$ we build two triangulations of a triangular disc differing by a single internal flip, such that the change in $`Y`$ in **any** surrounding map is

```math
                         \mathbf e_j-\mathbf e_{j+1}.              \tag{20}
```

Only the four internal vertices of the flip change their degrees. The pairs can all have the same number $`J_*`$ of internal vertices, with recognizably different types and an unambiguous matching of their individual vertices.

To see this, start on the sphere with a square of cyclic order $`A,C,B,D`$, diagonal $`AB`$ and opposite cone $`W`$ over the square. Currently $`A,B`$ have degree four and $`C,D`$ degree three. Subdivide faces by degree-three insertions, retaining both faces on $`AB`$ untouched:
* Use $`j-3`$ successive insertions on the $`ACW`$ side, each incident to $`A`$. 
* In $`BCW`$, then in $`BDW`$, stack more than $`b+3`$ times each along $`BC`$, respectively $`BD`$. Thus $`B,C,D`$ have degrees greater than $`b+2`$. The degree of $`A`$ is now $`j+1`$.
* Inside a descendant face on the $`BCW`$ side, use further insertions to obtain a face containing none of $`A,B,C,D`$: after each insertion drop one remaining unwanted corner when selecting the next face. Replace this last face by a triangular annulus and a new inner cap, for example using three quadrilaterals with consistent diagonals between matching triangular rims. Remove the cap. Each new cap corner has a private incident face with no other cap corner and no flip vertex. By stacking there, prescribe three sufficiently large, pairwise different disc degrees at the boundary, with a different unordered triple for every $`j`$. Finally pad to a common size by insertions away from both the boundary corners and the four flip vertices. A suitable face remains behind the first private stacking.

Flip $`AB`$ to $`CD`$, which was absent. This gives (20). The fixed boundary degrees distinguish the three corners internally to the disc, and distinguish types even after the flip. No automorphism fixing the three boundary corners can survive, by propagation across triangles. The two versions cannot be isomorphic, by (20).

A site of type $`j`$ is a cell of [C, §3] with exactly one of these two fillings of that type, with no boundary numbering required. Cells are taken away from the cap on a sphere, excluding its boundary. Write $`N_j^*`$ for the count of such sites. All these cells have disjoint interiors, since they have one size and cells are nested or interior-disjoint. Switching any site preserves all sites with their types: the old cell remains, and a new cell depending on the internal change would also have to meet its interior. This forces equality since the size is unchanged.

For some positive constants $`\epsilon,c_1`$,

```math
                \Pr\{\min_j N_j^*<2\epsilon m\}\le e^{-c_1m}        \tag{21}
```

for sufficiently large sizes. Indeed, for one type put $`P(z)=1+12(e^s-1)z^{J_*}`$: there are six boundary numberings per version. Subset expansion and simultaneous contraction, as in [C, §§2–3], give the series for $`a_m\mathbb E_m\exp(sN_j^*)`$:

```math
       \mathcal A(zP(z)^2)\quad\text{or}\quad
             zP(z)\{T(zP(z)^2)-1\}
```

on a nonsphere or the sphere, respectively; $`\mathcal A=\sum_m a_m z^m`$. The latter uses $`2r-1`$ available faces at core size $`r`$. The formula applies also when several seams share an edge: the contracted faces are distinct by the cell convention. For a sufficiently small fixed negative $`s`$, the inner argument at $`\rho`$ is strictly below $`\rho`$, and remains so up to some $`u>\rho`$, with $`P`$ positive there and the argument increasing. The same nonnegative-coefficient continuation argument as in [C, §2] makes the weighted series finite at $`u`$. The polynomial envelope [C, (4)] and Markov's inequality now give (21) by taking $`\epsilon`$ small.

Use vertex-labelled maps (retaining the cap on the sphere). Flipping at a site keeps its labels and is an involution. Every orbit of the switches on a map has $`2^{\sum_j N_j^*}`$ equally likely members, since the sites are preserved and a changed internal diagonal identifies that a choice has changed. Thus conditional on the orbit, the choices are independent fair bits. With $`\theta_{b+1}=0`$, on the event complementary to (21) the conditional characteristic function for $`Y`$ has modulus at most

```math
       \prod_{j=3}^b\left|\cos\frac{\theta_j-\theta_{j+1}}2
                           \right|^{2\epsilon m}
            \le \exp(-c_2 m\|\theta\|^2),\qquad
                            \theta\in[-\pi,\pi]^{d_0}.              \tag{22}
```

Indeed each factor before exponentiation is at most $`\exp(-c\,\operatorname{dist}(\theta_j-\theta_{j+1},2\pi\mathbb Z)^2)`$; telescoping on the circle controls each $`|\theta_j|`$ by the sum of those distances.

At $`\theta=t/\sqrt m`$ the limiting Gaussian characteristic function has modulus at most $`\exp(-c_2\|t\|^2)`$. Hence $`\Sigma`$ is positive definite. Fourier inversion on the rescaled box and dominated convergence now prove (1), uniformly in $`y`$, since the omitted term from (21) contributes at most $`O(m^{d_0/2}e^{-c_1m})`$. This completes Theorem 1.

## 9. Retaining the extreme processes

Let $`\mathcal M`$ be the vector of high degrees and high marked good pairs of Theorem 2, and write $`P_m`$ for its independent Poisson model. These count vectors take values in a countable space. For a signed or complex measure on this space let $`\|\cdot\|_1`$ denote the sum of the absolute masses. We first establish, for every fixed $`t\in\mathbb R^{d_0}`$,

```math
    \left\|\mathbb E_m[e^{it\cdot Z};\,\mathcal M\in\cdot]
                   - e^{-t^\mathsf{T}\Sigma t/2}P_m\right\|_1=o(1).  \tag{23}
```

The dependence of both the cutoff and the means on $`m`$ makes a weak limit at fixed coordinates inadequate.

Here are details of the changes to the two Poisson comparisons. Multiply each test by $`g=e^{it\cdot Z}`$, keeping $`mp,\sqrt m`$ fixed for smaller sizes. Always evaluate $`g`$ on the **full** low histogram, without any removal of the marked vertex or pair.

* In [D, §§5–6] this auxiliary factor costs $`O_t(1/\sqrt m)`$ in one face insertion or one flip. In a gluing of shift $`u\le m^{0.004}`$ it costs $`O_t((u+1)/\sqrt m)`$. For [D, (14)] the first cost multiplies the untested marked count, bounded there by a polylogarithm times $`M_k(m)=m q^k+0.995^k`$. It is smaller than the $`m^{-0.02}`$ allowance. The flip cost has this same bound at the original degree. The small-gluing cost can be bounded by $`O_t(m^{-0.496})`$ times the summed positive marked masses before gluing, at most $`P(m)M_{j+1}(m)`$ by step 1 of [D, (15)]. The larger shifts are already discarded with absolute bounds there. The initial degree-three estimate uses only boundedness. Thus [D, (17), (19)] hold with the factor $`g`$ on both sides, by splitting into real and imaginary parts as necessary. The Poisson equation after [D, (19)] then replaces the high-degree vector in the complex measure by its independent model times $`\mathbb E_m g`$, with $`o(1)`$ error in norm.
* For [D, §7] and [C, §8], first keep the actual high degrees as a background variable. In the strip insertion and the size restoration on the retained range the total effect on the low counts is $`O(m^{0.001}+1)`$, hence the extra error per coupled comparison is $`O_t(m^{-0.499})`$. Larger insertions are already treated absolutely. The errors are summed with a prefactor $`O(m^{10^{-4}}\log m)`$, so [D, (23)] still holds with this extra factor and $`o(1)`$ error. The strip Poisson equation holds with the high degrees fixed as an argument of the test. It replaces the strips by the independent model times the actual $`g`$-weighted high-degree measure.

In each use, the bounds are uniform over all bounded tests of the remaining high coordinates of norm at most one, since the auxiliary factor has modulus one and the indicated change bounds. The first differences of the Poisson solution are bounded independently of the number of types; finite projection and exhaustion apply as in [C, §8]. Perform the strip replacement first, then the degree replacement, then use (1)'s weak limit. This proves (23).

We can also control Fourier tails **as measures on the marks**. In §8 declare a site free when neither of the two faces changed by the flip belongs to the span of a recorded high pair. Unmarked high levels cannot change under the flip: the only vertices whose incident edges change have bounded degrees before and after, hence are neither high vertices nor poles of high pairs. In particular every high pair has the same paths, order and homotopy classes, since the move is inside a disc disjoint from all those paths except possibly at its boundary. The strips, as regions, are therefore the same. If a site is free, their recorded triangulations do not change either. To see that freeness is preserved, the interior of the flipped quadrilateral meets none of the high paths: such a path would have to use the old or new diagonal, whose endpoints are both bounded-degree vertices. Thus a span either contains both flipped faces or contains neither, on both sides of the switch. We may retain every random frame of [C] unchanged.

The expected total area of the recorded spans is $`O_S(m^{10^{-4}}P(m))`$ by [C, (15)]. Since the sites have disjoint interiors, the event $`\mathcal G`$ that there are at least $`\epsilon m`$ free sites of every type has probability $`1-o(1)`$ by (21). This one event is invariant under all free switches. Labels and frames being retained, the same orbit proof as for (22) gives

```math
      \left\|\mathbb E_m[e^{it\cdot Z};\,\mathcal M\in\cdot,\mathcal G]\right\|_1
                    \le e^{-c_3\|t\|^2},\qquad
                         t\in[-\pi\sqrt m,\pi\sqrt m]^{d_0}.
```

Importantly we restrict the measure **before** inversion, not charging the exceptional probability separately at every lattice point. Equation (23) is unaffected by that restriction. Fourier inversion in the low lattice, the triangle inequality for the measure norm and dominated convergence imply

```math
 \sup_y\left\|m^{d_0/2}\Pr_m(Y=y,\mathcal M\in\cdot,\mathcal G)
             -\phi_\Sigma((y-mp)/\sqrt m)P_m\right\|_1\longrightarrow0 .
```

For $`\|y-mp\|\le R\sqrt m`$ at fixed $`R`$ sum after dividing by $`m^{d_0/2}`$. Replacing the density values by the probabilities of the rounded normal uses uniform continuity on bounded sets. Outside this range use tightness from (1), then send $`R`$ to infinity. Finally restore $`\mathcal G^c`$ at a single $`o(1)`$ cost, and if desired forget marks and restore exceptional high pairs by [C, Lemma 2]. This proves Theorem 2. $`\square`$
