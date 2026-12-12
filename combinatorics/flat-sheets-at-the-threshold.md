# The exponent 13/96 for hyperbolicity and a Poisson clock for flat surfaces

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. The map enumeration inputs are published results. The probabilistic and group-theoretic reductions used here are companion manuscripts.*

**中文导读。** 从下方逼近随机二维复形的单连通阈值，基本群仍双曲的概率会按一个分数幂衰减。指数 $`13/96`$ 由两项相加：环面贡献 $`1/96`$，克莱因瓶贡献 $`1/8`$。如果已经很接近阈值、却还没失去双曲性，那么下一张平坦障碍是环面的概率趋于 $`1/13`$，是克莱因瓶的概率趋于 $`12/13`$。在合适的对数时间下，等待时间还有独立的指数律。证明要先弄清从允许重边的地图转回单纯复形会不会改掉系数，再把贯穿整个区间的例外概率压到小于待估的稀有事件。本文不讨论恰在阈值处的双曲性。

## 1. The law

Assign independent uniform birth times in $`[0,1]`$ to all triples of $`n`$ vertices. Let $`Y(p)`$ have the full graph and all triangles born by time $`p`$. Use the decreasing parameter

```math
   \rho=27/256,\qquad h=1-np^2/\rho,\qquad
   p(h)=\sqrt{\rho(1-h)/n},\qquad G(h)=\pi_1Y(p(h)).
```

Use $`S=T,K`$ for the torus and the Klein bottle. We count subcomplexes, not parameterizations; a copy need not be induced. Call them flats, with no metric condition. For either type put

```math
 A_S(z)=\sum_{R\cong S}\frac{z^{v(R)}}{|\operatorname{Aut}R|},
 \qquad
 \kappa_T=\frac1{96},\qquad \kappa_K=\frac18,\qquad
 \kappa=\kappa_T+\kappa_K=\frac{13}{96},                              \tag{1}
```

summing over isomorphism types of finite simplicial triangulations. Each has $`v=v(R)`$ vertices and $`2v`$ triangles. Take $`a>0`$ an absolute sufficiently small constant throughout.

**Theorem 1.** There are finite real $`b_T,b_K`$, specified in §3, such that as $`h\downarrow0`$

```math
                  A_S(\rho(1-h))=\kappa_S\log(1/h)+b_S+o(1).
                                                                    \tag{2}
```

As $`n\to\infty,\ h\to0,\ h\ge n^{-a}`$,

```math
       \Pr(G(h)\text{ is word hyperbolic})
                 \sim e^{-b_T-b_K}\, h^{13/96}.                    \tag{3}
```

Moreover on the whole interval $`1\ge h\ge n^{-a}`$, outside an event of probability $`O(n^{-1/6})`$, hyperbolicity is equivalent to the absence of flats. Each flat provides an undistorted subgroup, and distinct flats give distinct conjugacy classes of the peripheral subgroups in the relative description of §4.

**Theorem 2 (conditional clock).** Suppose $`h_0\to0`$ and $`n^a h_0\to\infty`$. Given that $`G(h_0)`$ is word hyperbolic, advance the process from there. Measure elapsed time by $`s=\log(h_0/h)`$. The first loss of word hyperbolicity, the type $`S`$ of the causing flat and its size $`v`$ satisfy

```math
 \left(s_{\rm first},\,S,\,h_{\rm first}v\right)
   \ \Longrightarrow\
  {\rm Exp}(\kappa)\ \otimes\
     \big(\tfrac1{13}\delta_T+\tfrac{12}{13}\delta_K\big)
           \ \otimes\ {\rm Exp}(1).                              \tag{4}
```

Here the exponential parameters are rates. With conditional probability tending to one there is such a first loss in the stated interval, caused by one flat. On exceptional outcomes use any fixed default. More generally all births on bounded time intervals have the independent marked Poisson limits in §5.

**Theorem 3 (size statistics).** Under the assumptions of (3) let $`N_S`$ count flats of type $`S`$ at $`h`$ and write $`v_j`$ for their vertex counts. Then

```math
 \left(\frac{N_S-\kappa_S\log(1/h)}{\sqrt{\kappa_S\log(1/h)}},
       \ \sum_j\delta_{h v_j},\ h\sum_j v_j\right)_{S=T,K}
 \ \Longrightarrow\
       \left(Z_S,\ \Xi_S,\ \int y\,\Xi_S(dy)\right)_{S=T,K}.        \tag{5}
```

Here the two standard normals and two Poisson random measures are independent. The intensity of $`\Xi_S`$ on $`(0,\infty)`$ is $`\kappa_S e^{-y}dy/y`$; use vague convergence there. In particular the last coordinate for type $`S`$ has a gamma law with shape $`\kappa_S`$ and rate one. The limits are also independent of the three Gaussian fluctuations for involutions in [G, Theorem 1].

**Companion references.** [W] is [A polynomial window](simple-connectivity-window.md), [H] is [Surviving flat subgroups](sheet-subgroups-and-hyperbolicity.md), [I] is [Involutions and the Whitehead test](involutions-and-the-whitehead-test.md), and [G] is [Three birth scales and the Gaussian shift](involutions-and-the-gaussian-shift.md). Only the last independence statement and a remark in §3 require [G]. The analytic statement (2) uses none of them.

## 2. The map convention and the terms we can afford to lose

A general triangulation is a cellular map with all faces triangular, possibly having loops or multiple edges. Automorphisms act on the incidences, with no choice of an orientation to be preserved. Let $`U_S(x)`$ be the analogue of (1) over general triangulations, $`x`$ marking vertices. Set

```math
       x_0=\frac1{12\sqrt3},\qquad t=1-x/x_0 .
```

We need a constant term, so we recall exact series rather than using a coefficient equivalence in a divergent harmonic sum.

In [Bettinelli, §1.2 and Propositions 1–2](https://arxiv.org/pdf/1512.02208#page=3), the root is an oriented corner. There are $`12v`$ possible roots for a general triangulation of $`S`$ with $`v`$ vertices: six corners per two faces and two directions. Fixing such a flag fixes the map by propagation. Thus the rooted series are $`R_S(x)=12xU'_S(x)`$, including for the torus. With $`x=\sigma(1-\sigma)(1-2\sigma)/2,\ \sigma(0)=0`$ and $`d=1-6\sigma+6\sigma^2`$, the [exact formulas, p. 7](https://arxiv.org/pdf/1512.02208#page=7) give

```math
 R_T=\frac{\sigma(1-\sigma)}{2d^2},\qquad
 R_K=6R_T\left(7-30\sigma+30\sigma^2-6(1-2\sigma)\sqrt d\right).
```

At $`\sigma_0=(1-1/\sqrt3)/2`$ we have
$`\sigma_0-\sigma\sim\sqrt{t/18}`$ and $`d=\sqrt{2t/3}+O(t)`$, by expansion of the cubic. Hence $`R_T=1/(8t)+O(t^{-1/2})`$ and $`R_K=3/(2t)+O(t^{-3/4})`$. Integration gives

```math
 U_S(x)=\kappa_S\log(1/t)+B_S+O(t^{1/4}),
 \qquad
 B_S=\int_0^{x_0}\left(\frac{R_S(x)}{12x}
                     -\frac{\kappa_S}{x_0-x}\right)dx .           \tag{6}
```

We also need that the rooted series for the projective plane is finite at $`x_0`$, by the same proposition or the summable exponent $`-5/4`$ in Proposition 1.

Write $`D(x)`$ for the generating series of general triangulations of a disc with simple two-edge boundary, rooted on the boundary with the outside on the left, counted by **internal** vertices. Include the trivial edge. From [Le Gall–Riera, §3, (8)–(12)](https://www.imo.universite-paris-saclay.fr/~jean-francois.le-gall/AIHP1470.pdf#page=10),

```math
       D(x_0)=3\sqrt3/4,\qquad D'(x_0)<\infty.                      \tag{7}
```

Indeed the digon coefficients at critical weight decay as a constant times $`j^{-5/2}`$ for $`j`$ internal vertices. The same reference gives finite critical mass for any fixed boundary length, and for annuli with two fixed positive simple boundary lengths, the boundaries disjoint and both rooted.

Let $`E_S(x)`$ be the part of $`U_S(x)`$ having an essential simple cycle of length at most two. Here simple includes a loop edge or two parallel edges between distinct vertices; essential means not null homotopic. We claim

```math
                            E_S(x_0)<\infty.                       \tag{8}
```

Cut along one such circle. A two-sided nonseparating cut gives an annulus. A separating essential cut gives two Möbius bands, and a one-sided cut gives a single Möbius band. These lists follow by Euler characteristic and the boundary counts, since a disc on either side is excluded. The boundary lengths are at most four. To count the Möbius bands, cap each with a cone to a new vertex, marking the centre by a root at it. This works even for a monogon, with the two radial sides identified. The result is a rooted projective triangulation; the incident fan specifies the cap. All regluings and boundary markings have boundedly many choices, and the change in vertex count is bounded. Rooted counts dominate the required inverse-automorphism weights. This proves (8). In particular these short **essential** circuits may be discarded even when computing the logarithmic coefficient, but must enter the constant term.

## 3. Removing the contractible shortcuts

We prove the exact identity

```math
                    U_S(x)-E_S(x)=A_S\big(xD(x)^3\big).             \tag{9}
```

Here the substitution acts on the unrooted weighted series. Substituting directly into a rooted series would not count roots lying in the inserted discs correctly.

Consider a general triangulation counted on the left. Each short simple circle bounds a unique closed disc, since the ambient surface is not a sphere. Consider all such discs, maximal for inclusion. We check the decomposition explicitly.

* If two boundaries meet in at most one vertex and have no common edge, their discs are nested or have disjoint interiors. In the universal cover, a plane for both surfaces, the discs lift homeomorphically to the bounded Jordan sides. If the interiors overlap, take lifts meeting at a lift of the common interior point. Two such planar Jordan discs, with at most one common boundary point, must be nested; then project back.
* For all parallel edges with given distinct endpoints, lift them from the same first endpoint. They all end at the same lift of the second endpoint, since every digon is contractible. The bounded sides between any pairs are contained in a single outer digon: the finite family of disjoint open arcs between the two vertices has an unbounded complementary region bounded by two of the arcs. The latter project to a simple digon, and its bounded side is a lift of its disc. Thus distinct maximal discs cannot have the same two boundary vertices, or have a common boundary edge.
* A maximal disc cannot have a loop $`e`$ as boundary. Take the triangle across $`e`$ from this disc and lift both to the plane. The triangle cannot use $`e`$ twice since the other side already lies in the disc. If its third vertex differs from the base of $`e`$, its other two edges enclose the disc together with the triangle. More explicitly, their mod-two sum bounds exactly this finite two-chain, by uniqueness of finite fillings in the plane; in particular they cannot coincide. This contradicts maximality. If the third vertex is the same, the two other edges are loops, lifting to loops at the same point. By the same finite-chain argument the sum of their disc chains is the original disc plus the outside triangle. Hence at least one has interior overlapping the original disc while lying on its outside along its own boundary edge. By nesting it strictly contains the original disc. In this last argument the other boundary edge has an incident open triangle outside the original disc and is distinct from $`e`$, so cannot lie inside it.

It follows that the maximal discs are digons and meet at most in vertices. Excise their interiors and sew each pair of sides to one edge with matching endpoints, the inverse of opening a slit along an edge. This preserves the surface, also at common end vertices: in each link the disjoint fan intervals are closed up separately. The remaining graph is simple. Indeed a loop or two parallel edges could be represented by old edges outside the open discs, choosing one boundary representative for each sewn edge. The resulting short circle must be contained in a maximal disc, on whose boundary the only surviving edges become just one. This is impossible. With a simple graph all triangular faces have three distinct vertices, and a double face on the same three vertices would be the whole sphere. Thus the core is simplicial.

Conversely take a simplicial core and insert a general rooted digon, possibly trivial, in each slit. Every short circle lies in one insertion: distinct inserted pieces, including unchanged edges, meet in at most one vertex and interior vertices are private. Its disc lies there too. Hence the nontrivial insertions are exactly the maximal discs, giving the inverse operation. On a fixed representative core choose a direction and side for each edge to identify the decoration with a rooted disc. The core automorphism group acts on these choices of decorations, changing the boundary identifications as required. The stabilizer is the full automorphism group of the decorated map, since a disc automorphism fixing its boundary flags is trivial. Orbit-stabilizer and the $`3v`$ core edges now give (9).

By (7),

```math
 x_0D(x_0)^3=\rho,\qquad
 1-\frac{xD(x)^3}{\rho}\sim L t,\qquad
 L=1+3x_0D'(x_0)/D(x_0).
```

The substitution is continuous and strictly increasing up to $`x_0`$. From (6), (8) and (9) we obtain (2) with

```math
                     b_S=B_S-E_S(x_0)+\kappa_S\log L.             \tag{10}
```

**Remark on the involution terms.** The same *insertion* on a simplicial projective plane with $`2m`$ faces, $`3m`$ edges and $`m+1`$ vertices is unambiguous by the converse argument. It gives a subseries of the general projective series with weights $`x(xD(x)^3)^m`$ over the simple cores, still divided by their automorphism orders. Multiplying each term by $`12m`$ is dominated by rooting the decorated map. Thus the plane series $`\alpha(c)`$ of [G, (5)] and its derivative are finite even at $`c=\sqrt\rho`$. The number of essential triangles of such a plane is $`O(m)`$: every simple subgraph on at least three vertices has at most $`3v-3`$ edges by the surface Euler bound, so a deletion ordering gives at most ten triangles per vertex. Hence $`\varepsilon(c)`$ of [G] is finite there too. The disc series $`d(c)`$ there converges at that point by its factorial formula. By [G, (6)] both shift constants $`\tau_i(c)`$ have finite positive limits. This statement concerns the constants only, not the validity of the central limit theorem exactly at the threshold.

## 4. From a single sample to a whole path

Work at the latest sample $`Y(p(n^{-a}))`$. Outside an event of probability $`O(n^{-1/6})`$ we have both inequalities [I, (2)] for all small strong complexes with Euler characteristic at most two, and vertex-disjointness of the small sheets there. Here small means at most $`n^{200a}`$ faces. Indeed in [W, §5] take $`b=100a`$; the two first-moment costs per parameter choice for failures of (8) there are at most $`n^{-1/2}`$ and $`n^{-1/4}`$, with $`n^{O(b)}`$ choices. For distinct sheets meeting in an edge the sum in [W, (7)] starts at intersection excess $`1/2`$ and costs $`O(n^{-0.48})`$; a vertex-only meeting costs $`O(n^{-0.99})`$. Shrink $`a`$ if necessary.

The deterministic conclusions of [I, §2] therefore apply to **all** the earlier complexes at once. In each the flat sheets inject on fundamental groups, and coning their lifted graphs in the universal cover after deletion of redundant relations gives the linear area bound of that section. As in [H, §§5–6], the angle bound [H, (7)] gives undistortion and fineness, with distinct conjugacy classes of peripheral groups. With no flat the group acts properly and cocompactly on the hyperbolic graph without cones. A flat gives a copy of $`\mathbb Z^2`$ (index two inside the Klein bottle group), so prevents hyperbolicity. These implications only require the given area constant to be finite for each sample. In particular the event applies to a continuum of times without any extra probability loss. We next rule out large copies and quantify all the small births.

Give a flat copy $`R`$ birth mark $`w=1-n\tau^2/\rho`$ where $`\tau`$ is the latest of its triangle times. Record its isomorphism type and $`w`$, for $`n^{-a}\le w\le1`$ only. Consider a Poisson random measure on these marks, independent between types, with intensity on the component for $`R`$

```math
      \frac{\rho^v}{|\operatorname{Aut}R|}\,
                        v(1-w)^{v-1}dw .                          \tag{11}
```

The expected count of this type by $`h`$ is $`(\rho(1-h))^v/|\operatorname{Aut}R|`$.

**Lemma 1.** The actual birth process is within $`O(n^{-2/5})`$ of (11) in total variation. In both processes the probability of any flat of more than $`n^{2a}`$ faces is smaller than every negative power of $`n`$.

For the tail, by [W, Lemma 3] the number of types on $`2v`$ faces is at most $`\rho^{-v}(v+2)^{O(1)}`$. At the latest sample the remaining factor is at most $`e^{-n^{-a}v}`$; this also bounds the actual expectation since the injective label ratio $`(n)_v/n^v`$ does not exceed one. Truncate at the given size.

Index the possible labelled copies by $`i`$, and let $`X_i`$ be the empty mark unless the copy has appeared by the latest sample, in which case it is the marked birth. Write $`I_i`$ for this occurrence and $`q_i=\mathbb E I_i`$. Join two different indices if they share a triangle. Each mark is independent of the whole collection outside itself and its neighbours. Replacing all marks by independent marks of their respective marginal laws costs at most

```math
                 2\sum_i\sum_{j\sim i}
                         (\mathbb E I_i I_j+q_iq_j)                 \tag{12}
```

in total variation. To see it, replace them successively. In the change of an event indicator subtract its value with the current coordinate empty. In the resulting difference suppress all still dependent neighbours. The difference of expectations is now zero by independence; the suppression costs only a simultaneous occurrence of the current mark and a suppressed neighbour, before or after replacement. This proves (12), with room in the constant.

For an overlapping pair the product of the means is at most the joint probability. By [W, Lemma 4 and (7)] the off-diagonal sum is $`O(n^{-0.48})`$, as above. Replace each independent mark by a Poisson measure of the same intensity at cost $`O(\sum_i q_i^2)`$, by coupling the zero or one count and then drawing the mark conditionally. This is $`O(n^{-1/2}\log n)`$ since $`\max q_i\le p(n^{-a})`$ and (2) bounds the total mean. The resulting intensity is exactly (11) times $`(n)_v/n^v`$: a copy has $`2v`$ independent face times. This ratio differs from one by $`O(n^{-1+4a})`$, so adding the omitted Poisson intensity costs $`O(n^{-1+4a}\log n)`$. This proves the lemma.

The tail bound completes the uniform topological statement in Theorem 1. In particular

```math
 \Pr(G(h)\text{ word hyperbolic})=
          \exp\left(-\sum_{S=T,K} A_S(\rho(1-h))\right)
                      +O(n^{-1/6})                               \tag{13}
```

uniformly on the interval. Since $`a\kappa<1/6`$, the absolute error is negligible compared with $`h^\kappa`$. Equations (2) and (13) give (3).

## 5. The clock seen from a late surviving sample

For type $`S`$ put

```math
  \nu_{S,h}=\sum_{R\cong S}\frac{(\rho(1-h))^v}{|\operatorname{Aut}R|}
                                      \delta_{hv}.
```

For any fixed $`r\ge0`$, (2) gives

```math
 \int(1-e^{-ry})\,d\nu_{S,h}
   =A_S(\rho(1-h))-A_S(\rho(1-h)e^{-rh})
              \ \longrightarrow\ \kappa_S\log(1+r).               \tag{14}
```

In particular, as finite measures on $`[0,\infty)`$,

```math
           (1-e^{-y})\nu_{S,h}
              \ \Longrightarrow\
           \kappa_S(1-e^{-y})e^{-y}\frac{dy}{y}.                    \tag{15}
```

Indeed the Laplace transforms follow by subtracting (14) at $`r`$ from (14) at $`r+1`$, including at zero; the stated limit follows by integrating the exponential over rates between one and two.

By (3), (13) and Lemma 1, given hyperbolicity at $`h_0`$, the conditional law of the subsequent flat births up to $`n^{-a}`$ is at total variation distance $`O(n^{-1/6}/h_0^\kappa)=o(1)`$ from the corresponding part of (11). In fact in the Poisson model the condition is simply no earlier marks and is independent of subsequent marks. For every event of subsequent marks the joint probability with the original conditioning event differs from the Poisson counterpart by $`O(n^{-1/6})`$. The probability of any exceptional topology in §4 under the conditioning is likewise $`o(1)`$.

Fix $`0<\delta<1`$ and make the change $`u=w/h_0,\ y=h_0 v`$. On $`\delta\le u\le1`$ the limiting intensity for each type in these coordinates is

```math
                           \kappa_S e^{-uy}\,du\,dy.                \tag{16}
```

For clarity, take $`b=\delta h_0/2`$ and use (15) at $`b`$, with its size variable now $`by/h_0`$. The ratio turning this finite measure times $`du`$ into (11) in the new coordinates is

```math
        \frac{y}{(1-uh_0)(1-e^{-\delta y/2})}
                     \left(\frac{1-uh_0}{1-b}\right)^{y/h_0}.
```

It is bounded uniformly, having a removable value at zero and an exponential upper bound times $`O(1+y)`$ at infinity. It converges uniformly on compact sets to $`y e^{-(u-\delta/2)y}/(1-e^{-\delta y/2})`$. This proves finite weak convergence and (16), hence convergence of the marked Poisson processes on that interval.

Finally let $`s=-\log u`$, and replace $`y`$ by the size $`x=uy=w v`$ at birth. The Jacobian in absolute value is one. Thus (16) becomes

```math
                           \kappa_S\,ds\, e^{-x}dx .
```

The first point has the independent coordinates in (4). There are no ties almost surely in the limit, and the probability of no point up to $`-\log\delta`$ tends to $`\delta^\kappa`$. Let $`\delta\downarrow0`$; the admissible observation intervals exhaust all bounded times by $`n^a h_0\to\infty`$. This proves Theorem 2. The use of conditioning is essential to the waiting-time interpretation, not to the Poisson intensity of the births.

## 6. Counts and total sizes

In the process (11), sizes $`hv`$ seen at $`h`$ give a Poisson measure of intensity $`\nu_{S,h}`$. Let $`g`$ be continuous with compact support in $`(0,\infty)`$ and let $`r`$ be real. Then

```math
 \int (e^{ig(y)+iry}-1)\,d\nu_{S,h}
      \ \longrightarrow\
       \kappa_S\int_0^\infty(e^{ig(y)+iry}-1)e^{-y}\frac{dy}{y},    \tag{17}
```

by (15), since after division by $`1-e^{-y}`$ the integrand on the left is bounded and extends continuously at zero. In particular this treats all the small sizes contributing to the total; vague convergence alone would not suffice.

Set $`D_S=\kappa_S\log(1/h)`$. Including the centred count with Fourier variable $`q`$ changes the Poisson characteristic exponent to

```math
 -iq\sqrt{D_S}
 + (e^{iq/\sqrt{D_S}}-1)\, A_S(\rho(1-h))
 + e^{iq/\sqrt{D_S}}\int(e^{ig(y)+iry}-1)\,d\nu_{S,h}.
```

The first two terms tend together to $`-q^2/2`$ by (2), and the last tends to (17). This proves the stated independence, with the two types treated separately. Tightness of the point measures on compact subintervals of $`(0,\infty)`$ follows from their bounded masses in expectation by (15). The total has Laplace transform $`(1+r)^{-\kappa_S}`$ for $`r\ge0`$, by (14) and the Poisson formula. Lemma 1 transfers the conclusions to actual counts. The same argument applied to [G, (15)], with these phases for flats and zero for other sheet types, gives exactly the additional independence in Theorem 3.

For example the probability that every flat of type $`S`$ at $`h`$ has fewer than $`x/h`$ vertices tends, for $`x>0`$, to

```math
                       \exp\left(-\kappa_S
                           \int_x^\infty e^{-y}\frac{dy}{y}\right).
```

Here (15) controls the upper tail as well. This scale concerns the *sizes* of the surviving subgroups' triangulated representatives, not their word metrics, and none of these estimates is an assertion at $`h=0`$.
