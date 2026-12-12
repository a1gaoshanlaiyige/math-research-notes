# Extreme common-neighbour counts on every fixed closed surface

*Research manuscript · 12 December 2026. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 随机三角剖分中，哪两个顶点拥有最多共同邻点？在任意固定闭曲面上，答案以高概率是一条边的两端。相邻与不相邻两类的极值都在以 $`32/5`$ 为底的对数附近，但前者多出一项双对数。原因可以在图上看出来：把两极间所有两步路按顺序排开，若两极间还有一条直边，就可以选在哪个空隙放它。这里不只计算最大值。我们给出两类在高位各层的联合泊松逼近，还可以保留极值邻域内每一格三角剖分的完整形状。证明不需要先有每种曲面的精细枚举渐近。

## 1. Results

Fix a closed connected surface $`S`$, orientable or not. All triangulations are finite simplicial complexes. Use the uniform law on triangulations of $`S`$ with $`2m`$ faces rooted by one flag (face, edge, endpoint), up to isomorphism. Equivalently, take a uniform vertex-labelled triangulation on $`m+\chi(S)`$ vertices and then forget its labels, for observables not using the root. Indeed the $`12m`$ flags have trivial stabilizers by propagation. Write

```math
 \rho=27/256,\qquad x=5/32,\qquad b=1/x,\qquad
 \delta=10^{-4},\qquad L=\left\lceil(1-\delta)\log_b m\right\rceil .
```

For two distinct vertices the codegree is their number of common neighbours. Let $`N_j,E_j`$ count unordered pairs of codegree $`j`$ which are respectively nonadjacent and adjacent. All limits keep the surface fixed.

**Theorem 1.** Jointly in **all** coordinates $`j\ge L`$, the law of $`(N_j,E_j)`$ is at total variation distance $`O_S(m^{-\epsilon_S})`$, for some $`\epsilon_S>0`$, from mutually independent Poisson variables with respective means

```math
 \boxed{\displaystyle
    \lambda_j=\frac{3m}{\rho}(1-x)^2 x^{j-1}
             =\frac{81}{4}m x^{j-1},
    \qquad
    \eta_j=3m(j-1)(1-x)^2x^{j-2}.}                                  \tag{1}
```

The assertion retains the complete ordered lists of intervening triangulated squares, with the independent marks described in Theorem 3 below.

For example write $`M_0,M_1`$ for the respective maxima. Summing (1) gives, uniformly for integers $`k,l\ge L`$,

```math
 \Pr(M_0<k,\ M_1<l)=
 \exp\{-24m x^{k-1}-3m x^{l-2}((l-1)(1-x)+x)\}+O_S(m^{-\epsilon_S}).
                                                                    \tag{2}
```

Thus $`M_0=\log_b m+O_{\mathbb P}(1)`$ and $`M_1=\log_b m+\log_b\log_b m+O_{\mathbb P}(1)`$; in particular every maximizing pair is adjacent with high probability. Formula (2) keeps the lattice oscillations and does not presuppose convergence of the two fractional parts.

The spherical pair count in [Counting pinched discs, §6](pinched-discs-in-closed-form.md) and its [projective version, Theorem 2](two-poles-on-a-projective-plane.md) give the same nonedge coefficient for fixed $`j\ge3`$. The proof here is independent of those bivariate series. Two estimates make it possible to work uniformly over a range of growing levels. A marking of arbitrary large triangular discs controls insertions of exceptional size. A short essential cycle estimate controls poles whose paths fall in different relative homotopy classes. We prove both below.

## 2. Three elementary estimates on size

On a nonsphere let $`a_m`$ be the sum of $`1/|\operatorname{Aut}|`$ over unrooted triangulations of size $`m`$ (size means half the face count). Use that normalized law and work without a root. On the sphere retain a root, called the ordered cap; $`a_m`$ is then the number with this root. An eligible edge is any edge except the three cap edges in the spherical case. For compact notation put $`\nu=1`$ on the sphere and $`0`$ otherwise, $`e_m=3m-3\nu`$. Marked counts always use stabilizer weights. In particular marking a choice on a representative and summing with the original inverse automorphism weight computes the corresponding marked mass. One may fix an order on a face or a flag on an edge in a gluing calculation and forget it on both sides, with the same factor.

The triangular-disc numbers with ordered boundary, by internal vertices, are

```math
 t_s=\frac{6(4s+1)!}{s!(3s+3)!}\asymp \rho^{-s}(s+1)^{-5/2},
 \qquad T(z)=\sum_{s\ge0}t_s z^s,\quad T(\rho)=32/27 .              \tag{3}
```

See [Tutte's formula in Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3) after removing the internal labels. For the evaluation use $`z=t(1-t)^3,\ T=(1-2t)/(1-t)^3`$, by Lagrange inversion. The sphere has $`a_m=t_{m-1}`$ for $`m\ge2`$, and no smaller triangulations. Interpret inadmissible indices as zero.

**Polynomial envelope.** For some $`C=C(S)`$ and every sufficiently large $`m`$,

```math
                      m^{-C}\le \rho^m a_m\le m^C .                \tag{4}
```

For the lower bound replace a prescribed face of a fixed triangulation by any ordered triangular disc. A marked seam recovers the pieces, with at most polynomial loss from marking the seam and its sides.

For the nonspherical upper bound allow arbitrary triangular maps with loops and multiple edges. By [Bettinelli, Proposition 1](https://arxiv.org/pdf/1512.02208#page=6) their mass at size $`m`$ is at most $`m^{O_S(1)} u_0^{-m}`$, $`u_0=1/(12\sqrt3)`$. Slit each of the $`3m`$ edges of a simplicial triangulation independently and insert a general triangulated digon with prescribed sides and ends, allowing the trivial edge. Its half-face count equals its internal vertex count. By [Le Gall–Riera, (8)–(10)](https://www.imo.universite-paris-saclay.fr/~jean-francois.le-gall/AIHP1470.pdf#page=10), the digon series $`D(u)`$ satisfies

```math
        D(u_0)=3\sqrt3/4,\quad D'(u_0)<\infty,\quad
        u_0D(u_0)^3=\rho .
```

Here prescribing the two ends and the first side is the boundary-root convention: the disc determines an orientation with the outside on the left of that directed side.

These insertions are recoverable. Distinct inserted pieces, including unchanged edges, meet at most at one vertex and have private interiors. Every loop or two-edge circle therefore lies in one piece. Its unique disc side is there too (the surface is not a sphere). Hence the maximal such closed discs are exactly the nontrivial insertions. Sew them back to recover the simplicial map. Automorphisms of inserted discs fixing their boundary flags are trivial; the inverse stabilizer count is therefore the sum over decorations divided by the core automorphism order. This is just the insertion direction in [Flat sheets, §3](flat-sheets-at-the-threshold.md); it works unchanged for the projective plane. At $`u=u_0\exp(-1/m)`$ the whole general series is polynomially bounded in $`m`$. Its contribution $`a_m(uD(u)^3)^m`$ is at least a constant times $`a_m\rho^m`$, proving (4).

**Smooth ratios.** For large $`m`$,

```math
                   a_{m-1}/a_m=\rho(1+O_S(\sqrt{\log m/m})).        \tag{5}
```

The sphere follows from (3). Otherwise let $`D_m^*`$ count vertices of degree three. Distinct such vertices are nonadjacent and have different links: the exceptions would give a whole tetrahedral or triangular bipyramid sphere. Deleting them and inserting their triangular links as faces preserves simplicity, even simultaneously. A link already filled on the other side would again be a tetrahedral sphere. Conversely insert new degree-three centres into distinct faces, with no other condition.

Writing $`\mathcal A(z)=\sum a_m z^m`$, subset marking gives

```math
     \sum_m a_m\mathbb E e^{s D_m^*}z^m
         =\mathcal A\big(z(1+(e^s-1)z)^2\big) .
```

At $`u=\rho\exp(-2\rho s-Ks^2)`$ with large fixed $`K`$ and small real $`s\ne0`$, the argument on the right is at most $`\rho\exp(-s^2)`$, and is increasing up to $`u`$. Thus the moment series converges there even for negative $`s`$: a nonnegative series cannot have a finite positive radius across which its sum has analytic continuation along the positive axis. This last fact follows by taking limits of its derivatives at the radius and rearranging the Taylor expansion a little farther by positivity. By (4) the right side is at most $`|s|^{-O_S(1)}`$. Taking $`s=\pm\sqrt{\log m/m}`$ and using (4) once more bounds $`\mathbb E D_m^*`$ within $`O_S(\sqrt{m\log m})`$ of $`2\rho m`$, by Jensen. Since $`\mathbb E D_m^*=2(m-1)a_{m-1}/a_m`$, this proves (5).

**Changing size by a small amount.** On the sphere count only degree-three vertices outside the cap in $`D_m^*`$. For either convention start from size $`m-q`$, choose an ordered list of $`q`$ distinct faces uniformly (omitting the cap), and insert degree-three centres. For $`0\le q\le m^{1/10}`$ the resulting unmarked law differs from the size $`m`$ law in total variation by $`O_S(m^{-1/6})`$. Indeed it is biased by $`(D_m^*)_q`$, using falling factorials. At these sizes the same simultaneous contraction works on the sphere. For $`0\le j\le2q`$,

```math
 \mathbb E(D_m^*)_j=(2(m-j)-\nu)_j a_{m-j}/a_m
      =(2\rho m)^j(1+O_S(m^{-2/5}\sqrt{\log m})).
```

In the square of the $`q`$-th falling factorial the coefficient at order $`2q-i`$ is $`\binom qi^2 i!`$, by counting overlaps. Relative to $`(2\rho m)^{2q}`$ the terms with $`i>0`$ therefore contribute $`O(q^2/m)`$. The stated bound follows by Cauchy–Schwarz on the normalized bias.

## 3. Large insertions and high degrees

Call a disc bounded by a three-cycle a cell. On the sphere take the side away from the cap and exclude the cap boundary. On any other surface there is at most one disc side. Let $`C_J`$ count cells with more than $`J`$ internal vertices. For $`1\le J\le m`$,

```math
 \sum_{\substack{s>J\\ r=m-s}}
    (2r-\nu)\frac{a_r}{a_m}t_s
       =\mathbb E C_J \ \ll_S\ m J^{-3/2}+\log(m+1).               \tag{6}
```

In sums with a size $`r`$, include only admissible $`r`$. The equality contracts the chosen disc to a face; conversely substitute in any face except the cap. No triangle already occupies the other side unless the whole surface is spherical and the deleted region was the excluded cell.

We include the uniform bound in (6), extending the marked-disc argument of [Face reuse, Lemma 3](face-reuse-in-fillings.md). Cells are nested or have disjoint interiors. For boundaries meeting in at most one point, this follows by Jordan separation: a single transverse crossing of a separating circle is impossible. With a common edge, compare the two complementary arcs joining its ends on the same or opposite sides. If a disc contains that arc in its interior except for the ends, the smaller disc there is forced by uniqueness of the disc side (on the sphere use the puncture in the cap). If neither complementary arc enters the other disc, the interiors are disjoint: they cannot be on the same side even locally along their common edge. This also shows that contracting maximal marked discs sharing just corners or sides works simultaneously.

Take $`s_0>0`$ small and weight each counted cell by $`e^{s_0}`$. For the triangular-disc series $`F`$ with this marking and outer boundary excluded, put $`T_J=\sum_{s\le J}t_s z^s`$. Subset expansion and contraction of the outermost selected cells give

```math
 P=1+(e^{s_0}-1)(F-T_J),\qquad
 F=1+P\{T(zP^2)-1\}.
```

Indeed the positive disc remaining after contraction has $`2s+1`$ slots, and a decoration has all its internal markings. The weighted closed series is $`\mathcal A(zP^2)`$ on a nonsphere and $`z(F-1)`$ on the sphere. There are no two different outermost cells contracting to the same triangle, by the disc-side condition.

For a direct bound let $`a=J^{-3/2}`$, $`u=\rho e^{-K s_0 a}`$. By (3), $`T(\rho)-T_J(u)\le C_1 a+C_2 K s_0 a`$, as $`T'(\rho)<\infty`$. Starting at $`F=T`$, iterate by depth of selected nesting. If $`F(u)\le T(\rho)+a`$, and $`K s_0\le1`$, then $`P(u)\le1+C_3 s_0a`$ with $`C_3`$ independent of $`K`$. Choose $`K>2C_3+1`$, then fix $`s_0`$ sufficiently small. We have $`uP(u)^2\le\rho e^{-s_0 a}`$, and the next iterate still satisfies the bound since $`C_3s_0(T(\rho)-1)\le1`$. Iteration is nonnegative and exhausts the marked series. The resulting weighted closed series at $`u`$ is polynomially bounded in $`m`$ by (4) and $`J\le m`$. Jensen and division by $`a_m u^m`$ now prove (6).

We will repeatedly use this consequence. Let $`X(z)`$ count a nonempty family of decorations with nonnegative coefficients, zero constant term, $`X(\rho)=x`$, and $`[z^s]X(z)\ll t_s`$. A random decoration has law proportional to $`\rho^s`$ at size $`s`$. For the sum $`u`$ of $`\ell`$ independent sizes let $`p_\ell(u)`$ denote its probability. By the largest summand, for $`\ell\ge1`$,

```math
 p_\ell(u)\ll \ell^{7/2}(1+u)^{-5/2}.
```

Indeed mark a summand of size at least $`u/\ell`$ and sum over the others. For $`r=m-u+d`$, $`d\in\{0,1,2\}`$, write

```math
                  W_{m,d}(u)=\frac{r a_r}{m a_m}\rho^{-u}.
```

Set this weight to zero at inadmissible $`r`$. By (3), (5), (6), for $`4\le J\le m`$,

```math
\begin{split}
 \sum_{u>J} W_{m,d}(u)p_\ell(u)
       &\ll_S (\ell+1)^{7/2}(J^{-3/2}+m^{-1}\log(m+1)),\\
 \sum_u(1+u) W_{m,d}(u)p_\ell(u)
       &\ll_S(\ell+1)^{7/2}\log(m+1).                              \tag{7}
\end{split}
```

In the first line use (6) with index $`J-d`$, comparing $`\rho^{-u}(1+u)^{-5/2}`$ with $`t_{u-d}`$; the second follows by summing the first and treating bounded shifts by (5). This includes $`\ell=0`$ with $`p_0(0)=1`$. For $`u\le m^{1/10}`$,

```math
       W_{m,d}(u)=\rho^{-d}\{1+O_S(m^{-2/5}\sqrt{\log m})\}.       \tag{8}
```

**Degree tail.** In either size law we have

```math
      \mathbb E\sum_{\deg v\ge D}\deg v\ \ll_S\ m e^{-0.020D}.
                                                                    \tag{9}
```

In particular the same exponential bound without the $`m`$ applies at a uniformly chosen edge endpoint or opposite corner, or a random face corner. For the latter bounds count incidences; excluding cap edges or the cap changes the upper bound by a bounded factor.

To prove (9) forget the root even on the sphere; this statistic is invariant. The unrooted mass there is $`a_m/(12m)`$, so (4)–(5) persist. At a marked vertex of degree $`d\ge400`$ select $`r=\lfloor d/100\rfloor`$ break vertices on its link. Insert a ring of $`r`$ new vertices, one per gap, joined to every link vertex of its gap including both ends. Join consecutive ring vertices to their common break and cone the ring to the old marked centre. The marked output recovers the ring as the link and recovers the breaks, so it recovers the input. This is the single-centre operation of [Edge-injective discs, Lemma 3](edge-injective-disc-threshold.md). If $`\bar a_m`$ denotes unrooted mass, the expected number of vertices of degree $`d`$ is at most

```math
         (m+r+O_S(1))\frac{\bar a_{m+r}}{\bar a_m}\binom dr^{-1}.
```

For $`d\le m^{1/10}`$ use (5); otherwise use (4), absorbing the polynomial factor into the exponential. Since $`\binom dr\ge100^r`$ and $`\log(100\rho)/100>0.023`$, summing with the degree factor proves (9). On the sphere the exact ratio given by (3) even gives the bound $`O(m e^{-0.020D})`$ on the probability of maximum degree at least $`D`$ directly for all sizes.

## 4. Short essential cycles

For any fixed nonsphere the number $`Z_m`$ of simple noncontractible cycles of length three or four is at most a power of $`\log(m+1)`$ except on an event of probability $`O_{A,S}(m^{-A})`$, for every fixed $`A`$. The implicit multiplier of the polylogarithm may depend on $`A,S`$. We only need a polylogarithmic bound on its expectation, also when multiplied by any fixed power of the maximum degree.

Here are details that avoid assuming an edge-width theorem. A family of disjoint simple essential cycles, disjoint also at vertices, contains at most the Euler genus $`g=2-\chi(S)`$ many one-sided members: their binary homology classes have identity intersection matrix, by disjointness and self-intersection one. Cut just along the two-sided members. No disc component appears. In the connected dual multigraph a complementary annulus has degree two; pieces of negative Euler characteristic have bounded total degree depending only on $`S`$, by additivity and the surface classification. The remaining pieces are Möbius bands of degree one. Their number too is bounded since the dual graph is connected and the only other unbounded supply of vertices has degree two. Consequently a packing of $`r`$ cycles with large $`r`$ contains a chain of $`\Omega_S(r)`$ successive annuli. In a cyclic chain take at most half the cycle, so the two ends are distinct original cycles.

Consider all simplicial annuli with ordered and individually numbered boundary components of lengths three or four. Their total mass at weight $`(\sqrt\rho)^f`$, $`f`$ faces, is finite. Indeed cone off the two rims by different new vertices to obtain a sphere with two marked centres and boundedly many extra choices to number the rims. At sphere size $`s`$ the rooted count is $`O(\rho^{-s}s^{-5/2})`$, and we need at most one additional marked vertex after rooting at the first centre. The weight changes by a constant factor. Thus the mass of annuli containing at least $`t`$ pairwise disjoint short circles **in their interiors**, with these circles not marked, tends to zero as $`t\to\infty`$.

Group the chain into blocks of $`t+1`$ annuli each, so every block contains at least $`t`$ such interior circles. The complement of a subchain of blocks with two distinct rims has one or two pieces with two boundary components in total. Cone their rims and mark as before. The possible capped surfaces belong to a fixed finite list. Their total counts up to size $`m+4`$ at critical weights, including the bounded number of marks, are polynomial in $`m`$ by (4). All pieces really are simplicial: the rims are disjoint simple cycles, cutting separates sides, and each cone uses a new vertex. Conversely the boundary orders cost only an absolute factor $`C`$ per block in gluing; allowing gluings that fail simplicity only increases an upper bound. Choose $`t`$ fixed so the mass per block times $`C`$ is at most $`1/2`$. The probability of a chain with at least $`q`$ blocks is bounded by $`m^{O_S(1)}2^{-q}`$, by (4). Indeed one may take just the first $`q`$ blocks and count their complement as two-rimmed pieces, without marking the short circles inside each block.

Thus the maximum packing has size $`O_{A,S}(\log m)`$ with the claimed exception. Its vertices meet every short essential cycle, and by (9) the maximum degree is $`O_{A,S}(\log m)`$ with the same kind of exception. Counting paths of length at most four through the selected vertices proves the assertion, including the expected bounds by a trivial polynomial estimate on the exception.

## 5. Paths, sectors and exceptional pairs

Between two poles $`u,v`$ take all the two-edge paths through common neighbours, and include the edge $`uv`$ itself if present. Regard these as arcs up to homotopy with ends fixed in the surface. On the sphere work off a single point in the interior of the ordered cap. The only edges for which this matters in the statements below are the three ineligible edges. Any one class has a linear order up to reversal. Consecutive arcs bound a disc, and no other class enters its interior.

For clarity, lift arcs of one class from a common lift of $`u`$ to a common lift of $`v`$. In the plane these internally disjoint arcs are ordered by taking the unbounded region as the outside: the union of any two bounds its Jordan disc. That disc projects injectively because the original circle is simple null homotopic and bounds an embedded disc, which lifts to the bounded side. The linear stack between extremes therefore embeds. This works also in the punctured sphere. For the projective plane use the spherical double cover and take a point on the disjoint other lifted stack as the outside; that entire other stack lies in the same complementary component. The disc side lifts on the side avoiding the opposite lifts of the endpoints. A path entering any intervening disc must stay there and hence belongs to the same class. Singletons need no order.

On a nonsphere there are at most $`2g`$ classes. In fact take one representative per class to form a graph with two vertices and $`q`$ arcs. If $`q\ge2`$ every complementary disc uses at least four arc sides: a length-two region would identify two classes, and a turn directly back along the same arc is impossible at either pole. All other complementary components have Euler characteristic at most zero. Using a regular neighbourhood of the graph,

```math
                   2-g\le 2-q+2q/4 .
```

In any class not containing a direct edge, consecutive paths enclose squares. When the direct edge is included, its class has a path immediately on each side, using the opposite corner of its incident face. For eligible edges on the sphere neither face is the cap, so this assertion remains true. The edge with the two incident faces forms a single **special gap** between successive two-step paths. All other gaps are squares with no pole edge and no additional two-edge route between the poles.

Number the square boundary as $`u,a,v,b'`$. Call its filling with these two exclusions a sector $`\sigma`$, of size $`s(\sigma)=f(\sigma)/2`$. Its exact series is

```math
       X(z)=\sum_\sigma z^{s(\sigma)}=1-1/T(z),\qquad X(\rho)=x.    \tag{10}
```

Indeed a square forbidding only the pole edge comes from peeling at a side of a nontrivial triangular disc, removing a face; its series is $`T-1`$. Cutting at all additional two-edge paths gives a unique nonempty sequence of sectors, with private interior vertices and distinct intervening middles. Thus $`T-1=X/(1-X)`$. A sector has positive size and its coefficients are bounded by $`t_s`$. Use the probability measure

```math
                         \pi(\sigma)=\rho^{s(\sigma)}/x.
```

Under $`\pi`$ the probability that any vertex in the sector has degree at least $`D`$ is $`O(e^{-0.020D})`$. Cone the numbered square to a sphere with a marked degree-four vertex. At size $`s+2`$ this costs at most a constant times the rooted spherical count. By (9), imposing a vertex of degree at least $`D`$ costs at most $`O((s+2)e^{-0.020D})`$ relatively to the **whole** rooted count. Multiply by $`\rho^s`$ and sum using (3).

**Lemma 2.** The probability that some pair of codegree $`\ge L`$ has more than one class, or is an ineligible edge, is $`O_S(m^{-\epsilon_S})`$ for some $`\epsilon_S>0`$.

**Proof.** For ineligible edges use (9) at the uniformly chosen cap. In the other case, on a nonsphere a longest class has at least $`k=\lfloor L/(2g)\rfloor`$ two-step paths. Mark $`k`$ consecutive ones, ignoring the direct edge for numbering. Take $`m`$ large so $`k\ge4`$. Compress the strip between its extreme paths in one of two ways.

* If it contains no special gap, replace it by the cone on its square boundary with a fresh centre. This does not introduce an edge between old vertices. The removed pieces are $`k-1`$ sectors; for total sector size $`u`$ the new size is $`r=m-u+2`$.
* If it includes a special gap, keep just a square triangulated by the direct edge, with the two extreme paths as sides. The direct edge was internal to the strip, hence no duplicate is introduced. The removed strip consisted of the special gap of size one and $`k-2`$ sectors, with at most $`k-1`$ choices for the location of the gap. Now $`r=m-u`$.

A different class survives outside the strip. One of its paths, together with an extreme path, is an essential three- or four-cycle in the compressed map. Thus the number of possible sites with a numbering in the compressed map is bounded by a constant times $`Z_r`$ times a fixed power of the maximum degree: the site is a coned square or a pair of neighbouring triangles meeting that cycle. By §4 its expectation is $`O_S((\log(r+2))^C)`$. The data of the compressed map, the site, the sector list and the gap position recover the original. The counting upper bound holds with stabilizer weights since the boundary numbering fixes the seams and determines the gluing, or equivalently one may root at the site.

For either case the resulting probability is bounded by a constant times

```math
       k(\log(m+2))^C x^\ell
        \sum_u \frac{m}{r}W_{m,d}(u)p_\ell(u),
     \qquad (\ell,d)=(k-1,2)\ \text{or}\ (k-2,0).
```

On $`r\ge m/2`$ use the second line of (7). On $`r<m/2`$ use the first with $`J=\lfloor m/2\rfloor`$, paying at most a factor $`m`$ for $`m/r`$. Both sums are polylogarithmic. Since $`x^\ell=O_S(m^{-(1-\delta)/(2g)})`$, the lemma follows. $`\square`$

## 6. Typical clean edges

Call an eligible edge **clean** if its only common neighbours are its two opposite corners. Write $`C(m)`$ for the number of clean edges. We will use

```math
          \mathbb E\left|C(m)/(3m)-(1-x)^2\right|=O_S(m^{-1/20}).
                                                                    \tag{11}
```

Here and below the law used for a spherical map includes the cap.

First count $`C^0(m)`$, requiring only that there be no extra two-step path in the class of the direct edge. This differs from $`C(m)`$ by at most $`3Z_m`$ on a nonsphere, since a foreign two-step path gives an essential triangle. On a sphere there is no difference. Order the endpoints and choose a first side, four choices for each edge. In the class of the direct edge there is at least one path on either side. The indicator in $`C^0`$ is one minus the two indicators of having at least two on a specified side, plus the indicator of both events together.

For a prescribed subset of $`\ell=0,1,2`$ sides, mark the nearest extra sector on each specified side. Compress those sectors so the direct edge now meets the outer paths immediately. Conversely expand any eligible edge of a smaller map this way: the original two sides are ordered, every added path middle is fresh, and sectors have no pole edge. There is no restriction on paths farther out. A sector with a chord between its two middle vertices is allowed because one of the middles is new. Compression and expansion preserve the cap.

Put $`Z=C^0(m)/(3m)`$, and let $`f`$ be either $`1`$ or the identity on $`[0,1]`$. The preceding bijections compute $`\mathbb E[Z f(Z)]`$ by summing, with signs $`(-1)^\ell`$, over these four subsets. For a given subset its unsigned term is

```math
        x^\ell\sum_u \frac{e_r}{3r}W_{m,0}(u)p_\ell(u)
                \,\mathbb E f(Z_{\rm expanded}),\qquad r=m-u .      \tag{12}
```

The expansion uses a uniform eligible edge in the size $`r`$ law, a uniform numbering, and independent sectors of law $`\pi`$ conditional on the total $`u`$. This follows since each numbered list of that size has the same probability. The four choices of numbering cancel on both sides of the bijection.

For $`u>m^{1/10}`$, (7) bounds the total by $`O_S(m^{-3/20})`$. The same unweighted tail bound follows from the largest-summand estimate. For smaller $`u`$, use (8) and compare the expansion with the size change of §2 on the **same** smaller map. Either operation changes the count $`C^0`$ by $`O(1+u)`$. In fact they retain all old edges; new two-step paths for old edges can only affect the edges between old vertices in the replaced patches. Relative homotopies of old paths are unchanged. Thus the expected $`f`$ differs from its size $`m`$ value by $`O_S(m^{-1/6}+m^{-9/10})`$. We conclude

```math
            \mathbb E[Z f(Z)]=(1-x)^2\mathbb E f(Z)+O_S(m^{-3/20}).
```

Taking the two functions in turn gives (11) by Cauchy–Schwarz and §4.

## 7. Marked strips

Call a high pair **good** if it has codegree at least $`L`$, is not an ineligible edge, and has just one class. Its full span is the closed disc between its two extreme paths. Number it by a fair choice of first pole and first extreme path, independently for each pair. Read the consecutive square sectors from that end, with the same pole first in all of them; when there is a special gap record its position and omit it from the sector list.

**Theorem 3 (marked version).** Keep in the high counts of Theorem 1 only good pairs with the marks just described. The resulting counting measure on this countable set of types is within $`O_S(m^{-\epsilon_S})`$ in total variation of the following Poisson measure:

* start with the independent variables (1);
* independently for each point of codegree $`j`$, draw $`j-1`$ ordered sectors with law $`\pi`$ for a nonedge;
* for an edge choose uniformly one of the $`j-1`$ gap positions to be special, and independently draw $`j-2`$ ordered sectors of law $`\pi`$ for the remaining positions.

In particular the split position divided by $`j-1`$ tends to a continuous uniform mark at levels $`j=\log_b m+\log_b\log_b m+O(1)`$, for a point chosen uniformly conditional on a nonempty level; there the probability of occupancy is bounded away from zero. On the sphere the root is used to choose the unfilled outside gap. There is no assertion of a distinguished linear order of the paths on an unrooted sphere.

**Exact marked count.** A full good span can be compressed to the two triangles at an eligible **clean** edge. For nonadjacent poles erase the strip and install the pole edge; for adjacent poles retain that edge. All interior vertices of the span are private, and the two extreme paths remain. Every common neighbour outside would have given another two-step path in the original, so the resulting edge is clean. Conversely replace the two triangles of any eligible clean edge by a specified strip of the appropriate kind. Remove its central edge in the nonadjacent case. Every identification in the gluing is prescribed. There is no chord between both exterior middles in the inserted strip since it has at least three paths, and in the edge case the only pole edge is in the special gap. Thus this is always simplicial. No extra common neighbour can appear: an inserted sector has no internal route between the poles, and the old edge was clean. The resulting poles are a good pair. The two operations are inverse, including for a strip abutting a cap edge: it is only the **central** edge that must be eligible.

Write $`\mathcal N_m`$ for the marked counts. A type $`a`$ records the adjacency bit, $`j`$, a gap position if appropriate, and the list of sectors. Denote the list length by $`\ell`$, its total size by $`u`$, and put $`d=1`$ for a nonedge and $`0`$ for an edge. The base size is $`r=m-u+d`$. The intensity at this type in Theorem 3 is

```math
            \theta_a=3m(1-x)^2\rho^{u-d}.                           \tag{13}
```

Indeed $`\pi`$-weights give $`\rho^u/x^\ell`$, and the split position cancels the extra $`j-1`$ in (1).

For $`0\le f_a\le1`$ an arbitrary test of the counts after deleting the distinguished type (one copy), we have the exact identity

```math
 \mathbb E[\mathcal N_m(a) f_a(\mathcal N_m-\mathbf e_a)]
   =\frac{a_r}{a_m} e_r\,
          \mathbb E_r[\mathbf1_{\{\text{clean}\}} f_a(\mathcal N_{\rm rem})].
                                                                    \tag{14}
```

On the right choose a uniform eligible edge and one of its four frame choices uniformly. On cleanliness perform the insertion with this frame, omitting the new marked pair from the remaining process. Frame choices for the remaining pairs are independent. The left side puts mass $`1/4`$ on each possible numbering of the chosen pair, exactly matching the averaging at the base edge, even when some lists are symmetric. Equivalently mark a flag at the site on both sides, use the bijection with trivial flag stabilizers, and divide both counts by four. The right side is zero for inadmissible size.

**How many faces might be disturbed?** In a size $`m`$ map let $`V_m`$ be the sum of the areas in faces of the good spans, counting overlaps repeatedly. From (14) with the cleanliness indicator bounded by one, and (7),

```math
                 \mathbb E V_m \ll_S m^\delta(\log(m+1))^C.       \tag{15}
```

Indeed for a fixed adjacency bit, codegree and split, summation over lists introduces the factor $`x^\ell p_\ell(u)\rho^{-u}`$. The span has at most $`2(1+u)`$ faces. Thus its total expected contribution is $`O_S(m x^\ell(\ell+1)^{7/2}\log(m+1))`$. Sum over $`j\ge L`$ and at most $`j`$ positions. The same estimate holds for a size $`r`$ with $`|m-r|\le m^{1/10}`$ keeping the **same** lower cutoff $`L`$, since $`r x^L=O(m^\delta)`$.

## 8. Stability and Poisson approximation

We prove

```math
 \sum_a\left|\mathbb E[\mathcal N_m(a)f_a(\mathcal N_m-\mathbf e_a)]
                 -\theta_a\mathbb E f_a(\mathcal N_m)\right|
                        =O_S(m^{-\epsilon})                       \tag{16}
```

for some absolute $`\epsilon>0`$, independently of the tests. All comparisons at nearby sizes below use the cutoff $`L`$ defined by $`m`$.

Fix the bit, $`j`$ and the position, if any; first suppose $`L\le j\le3\log_b m`$. Sum over lists of length $`\ell`$, averaging under the independent law $`\pi`$. Split off $`u>m^{0.001}`$. Relative to $`3m x^\ell`$ the total contribution of both terms there is $`O_S(m^{-0.001})`$ by (7) and the unweighted largest-summand bound, since $`\ell=O(\log m)`$. For smaller $`u`$, the ratio of the deterministic factor in (14) to $`3m\rho^{u-d}`$ is $`1+O_S(m^{-2/5}\sqrt{\log m})`$ by (8).

**A local coupling.** In the size $`r`$ map independently number the good pairs. We compare its marked counts with those after insertion, less the target, multiplying by the cleanliness indicator in (14). It suffices to bound failure for a uniform eligible edge, without conditioning on cleanliness. We may assume that none of the two triangles being replaced lies in an old good span. The failure probability is at most $`O_S(m^{-1+\delta}(\log m)^C)`$ by (15), since every face has just three edges.

Put $`D=\lfloor L/5\rfloor`$. By (9) the two poles and the two opposite corners all have old degree less than $`D`$, except for probability $`O_S(m^{-0.002})`$, since $`0.020(1-\delta)/(5\log b)>0.002`$. Require also every individual inserted sector to have maximum degree less than $`D`$. Its exception, **averaged over the lists** with the $`\pi`$ law, is $`O((\ell+1)m^{-0.002})`$ by §5. No independence of sector size from sector shape is needed; first bound the deterministic factor uniformly on the small-size range and then drop that range restriction on this exception.

Under these conditions:

* Every new vertex other than the poles has neighbours in at most two sectors or the corresponding special gap, hence degree less than $`2D+4<L`$. Each old opposite corner also has degree below $`L`$, by its former degree and the one end sector.
* Any other old vertex apart from the poles has no new neighbours. Paired with a pole it gains no additional common neighbour since any new one would have to lie inside the strip. The only possible deleted old edge is the pole edge, so any lost paths also involve a pole. No old high pair used a pole by the degree requirement.
* Hence no old good count changes except for adding the target. Paths of every other high pair, their homotopy classes and order remain the same: the replacement is in a topological disc fixed on its boundary. The numbered intervening triangulations for old good pairs are unchanged by the face-avoidance condition. Their independent frame choices can be kept.

For clarity, in the second item a possible new old-to-old edge inside the replaced patch would have to be a diagonal of its outer square. The only such edge allowed is the existing pole edge when retained. In particular a distant old vertex cannot acquire a new two-step route via a changed old edge.

Thus the test in (14) can be replaced by $`f_a(\mathcal N_r)`$ with the indicated errors after averaging. Now average over the site. This introduces instead the factor $`C(r)/e_r`$, which can be replaced by $`(1-x)^2`$ at cost $`O_S(m^{-1/20})`$ by (11), even for tests correlated with the clean-edge count.

**Restoring the size.** Couple the size $`r`$ sample to size $`m`$ by the $`q=u-d`$ face insertions of §2; the large cutoff ensures $`q\ge0`$. Its error in the unmarked law is $`O_S(m^{-1/6})`$, no larger after random independent frames. With probability $`1-O_S(m^{-0.001})`$ no chosen face meets a vertex of former degree at least $`D`$ and none is in an old good span, by (9), (15) and $`q\le m^{0.001}`$. Each new vertex has degree three, and only old adjacent pairs on inserted faces can gain common neighbours, at most two per pair. Such pairs had codegree below $`D`$. Thus the entire process, including the old square marks, can again be kept unchanged. This proves the replacement of the size $`r`$ expectation by that at $`m`$ uniformly in all the tests.

The contribution to (16) for the fixed bit, level and position is consequently $`O_S(m x^\ell m^{-0.0008})`$. Summing costs $`O(m^\delta\log m)`$ in place of the factor $`m x^\ell`$. For $`j>3\log_b m`$ bound both terms by their means without tests. The estimate in the proof of (15) sums there to $`O_S(m^{-2}(\log m)^C)`$, and the same holds directly for (13). This proves (16).

**Why the joint metric follows.** For completeness take a finite set of types and a test $`0\le F\le1`$ on the count vector. Run independent rate-one deaths of particles and immigration of each type at rate $`\theta_a`$. Its stationary law is the independent Poisson vector $`P`$, by thinning. Write $`P_sF(n)`$ for its expectation at time $`s`$ from $`n`$. Then

```math
   h(n)=-\int_0^\infty(P_sF(n)-\mathbb EF(P))\,ds
```

is finite by coupling the surviving initial and stationary particles. Its one-particle differences have absolute value at most $`\int_0^\infty e^{-s}ds=1`$, by coupling one extra initial particle. Integrating the generator identity gives

```math
 F(n)-\mathbb EF(P)
 =\sum_a \theta_a\Delta_a h(n)-\sum_a n_a\Delta_a h(n-\mathbf e_a),
 \quad \Delta_a h(n)=h(n+\mathbf e_a)-h(n).
```

The identity follows also by differentiating the independent binomial-survival and Poisson-immigration formula; the finitely many differences are integrable. Apply (16) to the positive and negative parts of $`\Delta_a h`$. This proves the claimed total variation bound on every finite projection. Since both measures have almost surely finite total counts, exhaustion of the countable types gives the same bound for the full process.

This proves Theorem 3. Forgetting the sector marks, adding back the exceptional pairs by Lemma 2 and summing the geometric tails establish Theorem 1 and (2). $`\square`$
