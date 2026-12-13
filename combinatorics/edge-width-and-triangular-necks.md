# Small edge-width in simple triangulations of closed surfaces
## The neck law and a geometric cluster of essential triangles

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 从一个固定曲面的所有带旗简单三角剖分中等概率取一张，面数为 $`2m`$。只问一件事：能否用很少几条边，绕出一个缩不掉的圈？把长度上限固定，答案在可定向曲面上约为常数乘 $`m^{-1/2}`$，不可定向时为常数乘 $`m^{-1/4}`$。我们给出首项和条件分布。小圈出现时，几乎总是挤在同一条环带或莫比乌斯带里。环面上恰有三条边就能绕过去的概率等价于 $`18\sqrt{2/(3\pi m)}`$；条件于此，能这样绕的三角圈数趋于成功率 $`27/64`$ 的正整数几何分布。平均圈数直接当概率，会把常数算大一倍还多。

## 1. Statement and constants

Take a fixed connected closed surface $`S\ne\mathbb S^2`$. Use the uniform flag-rooted simplicial triangulation with $`2m`$ faces, up to isomorphism. Count each simple non-nullhomotopic edge circuit once, with neither direction nor starting point. Write $`C_l`$ for the number of length $`l`$, $`C=\sum_{3\le l\le L}C_l`$ for a **fixed** $`L\ge3`$, and $`w`$ for edge-width, the minimum such length. Thus $`w\le L`$ if and only if $`C>0`$; a noncontractible closed walk of minimum length is simple by splitting at repeated vertices.

Use [Rare embeddings and macroscopic pieces](rare-embeddings-and-macroscopic-pieces.md), denoted by [R]. With $`\bar a_{T,m}`$ the unrooted inverse-automorphism mass, its normalization is

```math
 \rho=27/256,\qquad \gamma(T)=2-\chi(T),\quad A_T=5\gamma(T)/4-7/2,
 \qquad \rho^m\bar a_{T,m}\sim c_T m^{A_T}.
```

See [R, (1)] and [Simple counts and short cycles](simple-counts-and-short-cycles.md), denoted by [S]. In particular $`c_{\mathbb S^2}=\sqrt{2/(3\pi)}/128`$ and $`c_{\mathbb T^2}=1/96`$. Write $`c_i^+`$ for an orientable surface of **ordinary** genus $`i`$. Let $`\mathrm B`$ denote the beta integral.

The first factor in our laws is topological. For orientable $`S`$ of ordinary genus $`g\ge1`$, put

```math
 s=1/2,\qquad
 D_S=\frac{1}{c_g^+}
 \left(\frac{c_{g-1}^+}{2}+
      \sum_{i=1}^{g-1} c_i^+c_{g-i}^+
       \mathrm B\left(\tfrac{5i-3}2,\tfrac{5(g-i)-3}2\right)\right). \tag{1}
```

For nonorientable $`S`$ of Euler genus $`\gamma\ge1`$, put

```math
 s=1/4,\qquad D_S=\frac{1}{c_S}\sum_{\gamma(T)=\gamma-1} c_T,        \tag{2}
```

with one term per homeomorphism type. Use three classes $`\mathcal A,\mathcal P,\mathcal M`$ for orientable nonspheres, the projective plane, and the remaining nonorientable surfaces.

Here are the local constants. At a uniform flag take the distinguished vertex and number its rim by the flag (a directed rim edge sets the first two numbers). Use its large-map limit. Write $`F_{l,B}`$ for twelve times the probability of degree $`l`$ with the **exact** set $`B`$ of nonrim edges joining rim vertices. Write $`W_{l,B}`$ for the corresponding critical sum on the projective plane: sum the flagged masses at degree $`l`$ with the specified chords, weighting a coned map of half-size $`r`$ by $`\rho^r`$. Equivalently this is a Möbius band with ordered boundary, coned off. For $`F_{2l,*}`$ number the rim $`0,1,\ldots,l-1,0,1,\ldots,l-1`$ and use the following legality test instead of a fixed chord set. No chord joins equal or consecutive labels modulo $`l`$; no two chords give the same unordered label pair; no vertex off the rim other than the centre sees two copies of a label. Profile tests on an ordinary $`l`$-rim use distinct labels. The flag convention, including the factor twelve, is [R, §§2–3]. Put

```math
 \begin{array}{rl}
 b_l^{\mathcal A}
 &=\displaystyle\frac{\rho^{-l}}{4l}
       \sum_{B\cap B'=\varnothing}F_{l,B}F_{l,B'},\\
 b_l^{\mathcal P}
 &=\displaystyle\frac{\rho^{-l}}{4l}F_{2l,*},\\
 b_l^{\mathcal M}
 &=\displaystyle b_l^{\mathcal P}+
       \frac{2\rho^{-l}}{4l}\sum_{B\cap B'=\varnothing}F_{l,B}W_{l,B'} .
 \end{array}                                                        \tag{3}
```

Each sum uses the same cyclic labelling on the two rims, with reflected orders allowed by reflection symmetry. Write $`b=\sum_{l=3}^L b_l`$ in the appropriate class.

**Theorem 1.** All the coefficients $`b_l`$ in (3) are positive computable rationals. One has

```math
 \begin{split}
 m^s\,\mathbb E C_l&\longrightarrow D_S b_l,\\
 m^s\,\Pr(w\le L)&\longrightarrow D_S b\,\mathbb E(1/C_*),\\
 m^s\,\Pr((C_3,\ldots,C_L)=\mathbf j)
   &\longrightarrow D_S b\,
        \frac{\Pr(\mathbf C_*=\mathbf j)}{|\mathbf j|_1}
                  \qquad (\mathbf j\ne0).                            \tag{4}
 \end{split}
```

Here $`\mathbf C_*`$ is a finite random vector of nonnegative integers of sum $`C_*\ge1`$ depending only on $`L`$ and the class. Its construction and approximation to arbitrary accuracy are given in §§2–4. The last convergence holds in summable norm on nonzero vectors, even with any fixed polynomial weight. The coefficient for **exact** edge-width $`L`$ is strictly positive. Even the vector with a single $`L`$-circuit and nothing shorter has positive coefficient.

Conditionally on $`w\le L`$, with probability tending to one **all** these essential circuits lie in a common embedded annulus in class $`\mathcal A`$, or a common embedded Möbius band in classes $`\mathcal P,\mathcal M`$. The band can be chosen with a tight number of triangles. The meaning of tightness is the iterated limit, first $`m\to\infty`$, then the bound on this number tending to infinity.

In class $`\mathcal A`$ take one such circuit uniformly and distinguish a random side. The terms of (1), normalized by their sum, give the limiting probabilities of a nonseparating cut or a separating cut of the indicated ordered genera. In the latter case the fraction on the distinguished side is asymptotically beta with the two parameters in (1). These choices and macroscopic fractions are independent of the limiting counts. In the nonorientable classes the complementary **large** capped surface has law proportional to the terms of (2), again independent of the counts. A statement retaining the Gaussian local limit and extreme counts is in §5.

**Theorem 2.** On every orientable nonsphere,

```math
       \Pr(w=3)\sim 48D_S m^{-1/2},\qquad
       \Pr(C_3=j\mid w=3)\longrightarrow \theta(1-\theta)^{j-1},
       \quad j\ge1,\qquad \theta=27/64.                             \tag{5}
```

In particular the torus coefficient is $`18\sqrt{2/(3\pi)}`$.

In the nonorientable case write $`A`$ for the number of one-sided triangles and $`B`$ for the number of essential **separating** triangles. Then

```math
 \begin{split}
 m^{1/4}\mathbb E A&\longrightarrow \frac{122560}{6561}D_S,\\
 m^{1/4}\Pr(B>0)&\longrightarrow
       \mathbf1_{\{\gamma\ge2\}}\frac{1688}{729}D_S.                 \tag{6}
 \end{split}
```

In class $`\mathcal M`$, conditional on $`B>0`$, the limiting $`B`$ is again geometric as in (5), independent of the limiting $`A`$. The latter is the number of essential triangles of a critical flag-rooted projective plane, with mean $`1828/1899`$. All count limits here hold with all moments. We give the resulting expression for $`\Pr(w=3)`$ in §7; in particular the second line of (6) does not count all thin nonorientable maps.

## 2. Marking a cut

An occurrence with a chosen directed starting edge and side counts $`4l`$ times. The resulting neighbourhood is an annulus or a Möbius band. Apply [R, Theorem 2] to its two length-$`l`$ apertures or single length-$`2l`$ aperture. The conventions on the directed edge make the two apertures distinguishable, without another symmetry factor. Coning increases total half-size by $`l`$.

On an orientable surface, a nonseparating cut leaves the orientable surface of genus $`g-1`$ with two holes. One of the two relative sign classes yields $`S`$, giving the factor $`1/2`$ in [R, (7)]. The flags are asymptotically far apart, so the only remaining interaction of the profiles is disjointness. The exponent after division by the ambient mass is $`A_T+2-A_S=-1/2`$. A separating essential cut has positive genus on both sides. Both blocks are macroscopic; their parameters $`A_T+2`$ are exactly those in (1). Convolution gives the same exponent, with the stated beta law. This proves the first line of (4) for $`\mathcal A`$.

For a one-sided cut the exponent is $`A_T+1-A_S=-1/4`$, with all the types $`T`$ of (2). For a two-sided nonseparating cut the exponent is $`-1/2`$. A separating essential cut has two sides of positive Euler genus. If both genera are at least two, both parameters $`A_T+2`$ are positive, and again the exponent is $`-1/2`$. If one side is a Möbius band it has summable critical mass, with parameter $`-1/4`$. There is then one large side of Euler genus $`\gamma-1`$ and a finite side of Möbius type. Even when both are Möbius bands one must sum over the two choices of large side, as in [R, (9)]. Its exponent is $`-1/4`$. This proves the other cases of (3)–(4).

All the $`F`$'s are computed by [R, §3], including the repeated-label prescription. We include a finite evaluation for the Möbius weights, which need not be approximated by truncating a slowly convergent sum. Write $`c=\sqrt\rho`$, and let $`M_l`$ be the total $`c^{\#\mathrm{faces}}`$ mass **without** the cone on an ordered Möbius rim of length $`l`$. Thus $`c^l M_l=\sum_B W_{l,B}`$. For $`l=3`$,

```math
               c^3 M_3=R(\rho)=211/6912,                            \tag{7}
```

where $`R(z)`$ is the projective flag series by vertices in [Hidden involutions, §6](hidden-involutions-and-integer-corrections.md). Indeed replace the three fan triangles by one face with a flag. The number of vertices of this map is the coned half-size. The operation is reversible.

At any length $`l`$, the mass with a given **nonempty** chord set can be evaluated from chordless Möbius rims of strictly smaller size and ordinary polygons. One may additionally test that the face at a specified boundary edge has its third vertex on the boundary. Here are details of this reduction.

* If all chords are separating proper arcs, they cut off discs. Cut along them in a fixed order; there is one remaining Möbius region. The possible splittings can be listed by choosing for each separating cut which of the two subpolygons carries the band, whenever the piece being cut is a band. Ordinary regions split into two discs. A separating arc in a band has exactly one disc side, by Euler characteristic, so each choice is read back. At every step the two arcs have different endpoints not consecutive on the current rim; consecutive endpoints would already be joined. The resulting polygons have distinct terminal names. Fill the final regions without further chords. Each disc region has the ordinary chordless polygon mass; an old third vertex at the specified edge occurs just when its incident region is a single triangle with no interior. Here and below a triangulated Möbius piece with no chords cannot itself supply such a face: its whole boundary would have to be that triangle and it would then be a disc.
* Otherwise cut at the first nonseparating chord in lexicographic order of its endpoint pair. The result is a disc of rim length $`l+2`$, with a copy of each endpoint at either end of its two old boundary paths. Traverse each old path from the first endpoint to the second, crossing back on a copy of the chord in between and at the end. Identifying the two chord sides with like labels gives the band, so this is the unique ordered cut. List the remaining noncrossing chord sets with the repeated-label legality tests of [R, §§2–3], regarding the cut chord as already present. Retain the prescribed profile and check the first-chord convention on the finite skeleton after sewing. Separating versus nonseparating is determined there since the regions are discs. An old third vertex is again a triangular region at the specified edge filled by a single face. The no-duplicate-neighbour test in the remaining regions is precisely the ordinary polygon test of [R, §3]; vertices on the cut are just the repeated terminals. This construction counts also chords sharing an endpoint with the cut. Every nonseparating arc in a Möbius band cuts it to a disc.

Let $`H_l`$ be the total in $`M_l`$ with an old third vertex at edge $`01`$, and $`J_{l+1}`$ the total at the longer rim with a chord $`01`$ across one new terminal inserted between 0 and 1. Peeling a face with an interior third vertex gives, bijectively,

```math
                    M_l-H_l=c(M_{l+1}-J_{l+1}).                     \tag{8}
```

For the inverse add the triangle on that path; the forbidden chord is the only edge obstruction. The two terms $`H_l,J_{l+1}`$ have just been reduced to known data when $`M_l`$ and all its shorter predecessors are known: subtract the nonempty profiles at $`l`$ to get its chordless weight first. Thus (7)–(8) determine all the weights. The same rule with powers of $`c`$ shows rationality after coning: a polygon piece of perimeter $`p`$ has mass $`c^{-p}`$ times a rational, and cutting adds two to total perimeter per chord. Empty profiles have strictly positive large and total coefficients by [R, §3]. This proves the claimed positivity.

For the remaining proof the **marked law** means weight the random map by $`C/\mathbb E C`$, then choose one of its counted circuits uniformly and choose the directed start and side uniformly. Its limiting length has weights $`b_l/b`$, with the cut types, profile choices and finite fills above. Given a pair of compatible profiles, sample the large flags from the appropriate limiting ball laws of [R, Theorem 2]; if one side is finite take its whole flagged map with critical weights normalized at that profile. In the orientable case even the nonseparating option gives two independent large-flag experiments before the disjointness test. In the nonorientable case there is one large-flag experiment. We explain how these data determine the entire limiting cluster.

## 3. Keeping all short circuits in view

Here are two details needed because another short circuit need not touch the marked one. An annulus can support many mutually disjoint copies of the same essential curve.

**Uniform flags and enclosing discs.** Work first on a large closed coned map of size $`r`$ on $`T`$, before any tests, with a bounded number of uniform flags. A flag means an incident vertex, edge and face; use its vertex as centre. For any fixed $`j`$, the probability that a simple $`j`$-circuit bounds a disc containing a specified centre in its interior and having coned half-size at least $`K`$ satisfies

```math
 \limsup_{r\to\infty}\Pr(\text{such a disc exists})
 \ \le\ 4j\rho^{-j}\sum_{t\ge K}\rho^t\bar a_{\mathbb S^2,t}(12t)^2.
                                                                    \tag{9}
```

On the sphere require that the indicated side be no larger than the other. Cut, cone both sides and use a flag on each cone; the observation flag survives in the indicated disc. Ignoring all legality tests gives the convolution bound with first factor $`\rho^t\bar a_{\mathbb S^2,t}(12t)^2`$, second factor $`\rho^{r+j-t}\bar a_{T,r+j-t}\,12(r+j-t)`$, and denominator $`\rho^r\bar a_{T,r}\,12r`$, up to the displayed overcount and size shift. For $`t\le(r+j)/2`$ the ratio of the latter two factors is bounded and tends to one at fixed $`t`$; the first factor is summable. For $`T`$ not a sphere the other half costs at most

```math
 O\left(r^{-3/2-A_T-1}\sum_{u\le(r+j)/2}(1+u)^{A_T+1}\right)=o(1)
```

since $`A_T\ge-9/4`$. This proves (9). Its tail is effective: for $`t\ge2`$ the number $`12t\bar a_{\mathbb S^2,t}`$ is the number of triangular discs with $`t-1`$ internal vertices, hence the full sum starting at two is $`12\rho(48/27-1)=63/64`$ by (14) below.

By [S, Lemma 1] no large coned block has an intrinsic essential circuit of length at most $`L`$, with probability tending to one. A short circuit meeting the seam is already in bounded graph distance of it. One off the seam lies wholly in one complementary piece. In a large piece it bounds a disc after capping, taking the smaller side on a sphere. If that disc contains no cap centre then it remains a disc after deleting the open fans: the interior of each fan is connected and disjoint from the circuit. Otherwise (9) shows that the circuit is within a tight graph distance of a flag, since a disc of bounded size has bounded diameter. These estimates pass to the marked law of §2: they hold for every diverging size before testing, and on any leading profile of positive limiting mass the tests have probability bounded below. One can instead use the pretest majorant [R, (14)] and truncate the small blocks and the macroscopic fractions there. In particular the argument does not assume that the finite side has bounded expectation.

**The outside of a flag patch.** We describe how to tell which locally visible circuits are essential; merely knowing a finite ball without any way to distinguish its exterior would need justification. Around each flag in a large block take all closed triangular stars of vertices at distance at most a fixed $`R_0`$ from its centre. Denote the resulting patch, including its faces and the flag, by $`P`$. These patches are tight in size by [R, §3] and disjoint with probability tending to one. Each underlying graph is two-connected: start with a wheel and add vertex stars in distance order, sharing at least an edge with the earlier union. All incident faces of every vertex through radius $`R_0`$ are specified. Conversely a copy of a specified patch with those faces forced is the required observation, since the full links of the inner vertices leave no room for new incidences. We prescribe only this union of stars, not an induced graph on the frontier.

With probability tending to one each observed patch is planar in its regular-neighbourhood embedding. All but one of its unfilled apertures have ordinary finite disc fillings. There is one common exterior on the ambient capped surface $`T`$, with one distinguished aperture of each patch facing it. On a sphere with one patch take the largest filling as the exterior. To prove this, truncate to a finite list of patches and use the network identity [R, (15)–(16)] inside $`T`$. The number of ordered tuples of $`d`$ flags is $`(12r)^d`$; to reach exponent $`d`$ all neighbourhoods must be planar and equality must hold in that identity. Equality requires a tree of incidences with every complementary block a single disc except the designated large one. For more than one patch each must then be joined exactly once to this last block, by connectivity and the tree condition. The size assertion follows from [R, Theorem 2], including the convention for all summable blocks. This argument counts actual flag events: a flag and the forced faces determine the patch isomorphism by propagation. Alternatively one divides the named-graph count by the finite multiplicity for each observed type.

The resulting patch **with its ordinary holes filled** is a disc. Indeed the planar embedding of its two-connected graph has simple face boundaries, and all faces except the outside are now filled. The discs for distinct flags are disjoint and tight. Their joint limiting law is a product of universal flag experiments before the individual tests. To see this also for the exterior designation, (7) of [R] splits the large weight into one factor per aperture and a constant $`c_T`$ cancelled by the ambient mass. Profiles at distinct patches cannot conflict since their names are disjoint. Cross chords contribute zero to the leading coefficient. For orientable $`T`$, summing the direction classes cancels the factor $`2^{1-d}`$; conditioning on a specified relative direction of the original flags keeps exactly one class for given patch data and divides by the same probability. Indeed the flag determines the local orientation comparison between its own order and the traversal of the exterior aperture. Reversing the traversal does not alter its single-rim weight. There is no direction test on other $`T`$. This proves the asserted universality, as well as the independence of the designated observations from the macroscopic fractions. The test for a single profile at the initial cap is already determined at bounded radius. One can take $`R_0\ge 2`$ throughout.

Take $`R_0`$ large enough to contain the marked-side portions of the desired circuits, including paths using the seam, except for an arbitrarily small limiting probability by (9). More explicitly a circuit meeting the seam lifts in the large pieces to paths of length at most $`L`$ from some rim, hence within $`L+1`$ of its centre. An off-seam circuit bounding a disc counted with $`t<K`$ has all its vertices within $`2K+L`$ of such a centre. The initial cap rims are strictly internal to the filled patches. Remove the caps and sew. In class $`\mathcal A`$ the two punctured flag discs give an annulus; in the one-sided case identifying opposite halves of the inner rim of the punctured disc gives a Möbius band. In the remaining leading case a punctured disc is attached to the whole finite Möbius band. These give the claimed embedded bands. Here the discs for two flags in the same large component are disjoint **before** identification, and the original sewing tests ensure simplicity of the resulting subcomplex.

In the annulus, nonzero winding makes a circuit essential. For a nonseparating core one can use its intersection with a dual curve, and for a separating core each side is a surface with boundary other than a disc, so the boundary circle injects on both sides. In the Möbius band, nonzero winding about its core likewise suffices unless $`S`$ is the projective plane, when winding must be odd. Indeed in the first case the boundary of the band represents twice its generator and injects in the other side as well. These assertions follow also from van Kampen using the free groups of the bordered surfaces and the normal form for a free product with amalgamation; a one-boundary surface other than a disc has nontrivial boundary word, a product of commutators or of squares in a free basis. A projective cap by a disc imposes the relation of order two. These tests apply even to circuits touching the distinguished seam. In particular the annulus has only one unoriented essential simple curve type. In a Möbius band the simple essential curves are cores or boundary parallels, by cutting along them.

Consequently the count vector read in these finite bands has a limit for each fixed observation radius, and its error probability relative to the true vector tends to zero as that radius grows after $`m`$. The limiting laws are Cauchy in total variation by this comparison. Their limit defines $`\mathbf C_*`$. This proves convergence in the marked law and the class and independence assertions there. For computation use (9), increasing $`K`$ and then the radius as just indicated. The tests have explicit limiting probabilities from §2. At any fixed radius enumerate the finite patches with designated outside, summing the ordinary fillings by their critical disc series or listing them individually. The finite side of Möbius type has the known normalizer (7)–(8). All the local weights are given by [R, §§2–3] and the preceding cancellation, so one can stop once the enumerated limiting probability is sufficiently close to one. This computes the marked law, without assuming a moment problem is determinate.

## 4. All moments, unmarking and positivity

For the moment bound take every possible union of an ordered list of at most $`k`$ circuits, with lengths at most $`L`$, as a marked network of [R, §2]. This is a finite list allowing overlaps and repetitions. Record the full complementary topology and signs; in particular essentiality is decidable by testing for a disc side in the resulting surface. Write $`d`$ for the number of graph components, $`h_i`$ their capped regular-neighbourhood Euler genera, $`H=\sum h_i`$, and $`e_i`$ the number of incidences of component $`i`$ with **nondisc** complements, counting multiplicities. For a complementary block with $`b_j`$ apertures and capped Euler genus $`g_j`$ use $`a_j=(5g_j+4b_j-10)/4`$. Denote by $`P`$ the sum of $`b_j`$ over the positive $`a_j`$, and put $`\delta=\min(0,\max_j a_j)`$. There are no forced faces in this count. The exponent $`E`$ in the expectation (10) of [R] satisfies

```math
            4E=-5\sum_{i=1}^d(h_i+e_i-2)-P+4\delta.                 \tag{10}
```

In fact the nonsummable blocks contribute $`5g_j+4b_j-10`$ before subtracting the ambient exponent and using the Euler formula [R, (4)]. The summable blocks are a disc, an annulus and a Möbius band; the respective charges after subtraction are $`0,10,5`$, exactly five per nondisc incidence. The extra unit per incidence of a nonsummable block gives $`P`$.

Each $`h_i+e_i`$ is at least two: a planar piece with at most one nondisc incidence is contained in a disc or a sphere, after filling its ordinary holes. The only exception is $`h_i=1,e_i=0`$, which forces a single component in a projective plane with all complementary pieces discs. There (10) gives $`4E=5-6=-1`$. Otherwise in the nonorientable case $`4E\le-1`$ since either $`P\ge1`$ or $`4\delta\le-1`$. In the orientable case $`P=0`$ gives $`4\delta\le-2`$, and $`P=1`$ with all $`h_i+e_i=2`$ is impossible: $`\sum h_i`$ is even while $`\sum e_i`$ would be odd. Thus always

```math
                            \mathbb E C^k=O_{k,L,S}(m^{-s}).          \tag{11}
```

The ratio of (11) at $`k+1`$ to the mean bound with its positive constant controls the $`k`$-th moment in the marked law, for every $`k`$. This supplies uniform integrability at every order. With $`\mathbb E_*`$ denoting marked expectation at size $`m`$, the identity

```math
         \mathbb E[\,\mathbf1_{\{C>0\}} f\,]
                =\mathbb E C\,\mathbb E_*[f/C]                      \tag{12}
```

holds for bounded observations of the map with a uniformly chosen available mark. It proves (4), including polynomial weights and the independence statements, since the inverse tilt is a function of the cluster only. It also proves tightness of the enclosing bands after unmarking.

**Strict positivity for a single circuit of length $`L`$.** We give details since positivity for the cumulative law does not itself distinguish adjacent lengths. In the orientable case start on the surface of genus $`g-1`$ with two uniform flags. In the nonorientable case take any surface of Euler genus $`\gamma-1`$ with one flag. Work at size $`r`$ and denote this input surface by $`T`$ and the number of flags by $`b_0`$. With probability bounded away from zero the following hold simultaneously:

1. there is no intrinsic essential circuit of length $`\le4L`$;
2. no simple circuit of length $`\le4L`$ bounds a disc of coned size at least $`K`$ containing a flag centre; as in (9) on the sphere test the smaller side;
3. the filled patches of §3 at a fixed radius $`R_0>10K+10L`$ are disjoint discs of bounded size, with a common exterior.

Here choose $`K`$ sufficiently large in (9) first, then $`R_0`$ and the size bound. The outer rims of the patches have length $`q>4L`$: the path from the centre to the rim has length at least $`R_0`$, so their bounded discs are too large for item 2 at any shorter rim. Remove the open patch discs. Every closed walk in the retained exterior of length at most $`L`$ is null there. Indeed split it into simple circuits. Each bounds a disc in $`T`$, using the smaller side on a sphere. If this disc meets an open removed patch then it contains that open patch and is prohibited by item 2.

By the finite bound choose fixed patch types and fills on a subsequence with a positive fraction satisfying all three items. This is enough since the last limit in (4) has already been established. Replace the removed discs by the following fixed collars, identifying their inner boundaries to a single core cycle of length $`L`$. For the two-flag construction use a $`k=L`$ inner rim on each side, with orders preserving orientability of the result; for one flag take $`k=2L`$, identifying antipodal positions at the end to form a one-sided core.

To expand a ring of length $`k`$ to length $`2k`$, give vertex $`i`$ two consecutive children of label $`i`$. Join it to both children and to the first child of $`i+1`$, filling the resulting triangles. Expand the new ring to its outer length $`q`$ in the same manner with positive numbers of consecutive children per vertex summing to $`q`$; insert more than $`L`$ ordinary length-$`q`$ ring layers before attaching to the exterior. These collars have no chords on the old exterior. The repeated core labels cause no duplicates, since a child at the first expansion sees only one parent or two consecutive parents. Every short walk touching the exterior stays in it and the constant-width rings and retracts there without increasing length. In the inserted part project to the core by parent labels, modulo $`L`$. Edges advance at most one unit. The winding of a circuit is the winding of this projection, since the continuous ring maps are homotopic to the natural retraction, also after the double-rim identification. Essentiality forces length at least $`L`$; at equality orient the walk with every step positive. Such a walk cannot enter the core from outside, by the choice of diagonals. Avoiding the core it would have to wind already on a ring of length $`2k`$, by the same projection to that ring, which needs at least $`2k`$ steps. Thus the core is the only short essential circuit.

This gives size $`m=r+O(1)`$ with the shift fixed. Given the directed, side-marked core, the fixed attached strips are read by face propagation; reversing the surgery with the prescribed patches costs at most a bounded multiplicity. The marked input and output have trivial stabilizers, so the image has expected count at least a constant times $`r^{A_T+b_0-A_S}=r^{-s}`$ on the chosen subsequence, using the unrooted masses. Since the counted circuit is unique, the last limit in (4) gives strict positivity as claimed. This completes Theorem 1.

## 5. The local limit on thin maps

One can keep the ambient connected-subgraph counts and three extreme vectors of [R, Theorem 3]. Here is an explicit prescription. Use exactly its notation $`X,\mu,\Sigma,\Lambda,b_m(S),q,G_m(S),g_m,\mathcal H_m,P_m`$. Thus $`q`$ is the rank of the fluctuation lattice; $`G_m(S)`$ is the rounded Gaussian on the usual coset and $`g_m`$ its scaled lattice density extended by zero. The three unmarked high vectors are for degree and for adjacent and nonadjacent common neighbours. Form $`U`$ by [R, (11)] **at the original marked circuit**, with $`e=l`$, and use the same limiting pieces for $`U`$ and $`\mathbf C_*`$. Bias these discrete data by $`(1/C_*)/\mathbb E(1/C_*)`$ for conditioning on $`C>0`$; denote the resulting data by $`U^\circ,\mathbf C^\circ`$.

**Corollary 3.** Given $`C>0`$, $`(X,\mathcal H_m,\mathbf C)`$ has total variation distance tending to zero from

```math
              (G_m(S)+U^\circ,\ P_m,\ \mathbf C^\circ),              \tag{13}
```

using the independent Gaussian and Poisson inputs of [R]. Moreover, uniformly in $`x`$ and any set $`D`$ of count vectors,

```math
 \left|m^{q/2}\Pr(X=x,\mathbf C\in D\mid C>0)
        -\mathbb E\big[\mathbf1_{\{\mathbf C^\circ\in D\}}
                               g_m(x-U^\circ)\big]\right|=o(1).
```

The continuous normalized Gaussian limit, independent of the limiting discrete vector, holds with all mixed polynomial moments of the normalized scores and counts. The same rules hold under marked sampling without the bias, and by restricting to $`w=L`$ and normalizing. This last conditioning is legitimate by strict positivity.

**Proof.** For fixed filled flag patches the observations in §3 may include the designation of the exterior, not just the bare balls. To retain these in [R, Theorem 3], first work inside each large coned block $`T`$. Specify any fixed finite choices of these patches including their ordinary fillings by a network as in §3, using forced triangles. Equivalently mark the finite filled discs themselves, with their distinguished flags. Each record says which side is exterior; in a sufficiently large map with these bounded discs and connected complement this agrees with the designation in §3. Every leading record of positive probability is an event for the ordinary map and a fixed number of random flags, of limiting positive probability. Thus conditional on that record the ordinary score lies in its typical coset with probability tending to one, by domination by the unconditioned flag law divided by the probability of the record. By [R, Theorem 3] on the record, the offset in that theorem for this extra marking must then lie in $`\Lambda`$ almost surely, and so can be dropped. This yields the same rounded approximation and high-count approximation independent of the record. All this can also be done separately for finitely many relative directions. Now combine the large blocks as in [R, §5], keeping the seam change at the original circuit. The only surviving offset is the asserted $`U`$. Truncate first to fixed records and bounded finite pieces, staying away from zero limiting fractions. Equations (9) and (12) permit removal of the truncations in total variation. Mixed moments follow from (11), the normalized-score moment bound in [R, §5], and Hölder.

For the scaled atom assertion the probability errors must be controlled at that scale. Use the largest-block switch orbits of [R, §5] before testing profiles. Keep collars thicker than both $`L`$ and all fixed observed radii and freeze sites containing flags or any of the specified bounded patches. An essential circuit of length $`\le L`$ cannot use the changed region of any remaining site: it would lie in a disc, since it cannot cross the collar. All other circuits keep their essentiality by boundary-relative homeomorphism of the replacing discs. Thus the **whole** short essential count and the legality tests are constant on these orbits, even if the counts have not been recovered by a local observation. For the truncated patch records take the sites disjoint from their prescribed finite neighbourhoods, including the filled holes; sizes and incidences of the retained records then do not change. Hence an error in recovering the count from the records, as well as any discarded mass, contributes $`O(m^{-q/2})`$ times its probability plus the exponentially small switch failure, as in [R]. For each retained record, Fourier inversion with the orbit bound of [R] gives the displayed estimate, using the weak Gaussian convergence on the indicated coset. Summing the finite estimates and then removing truncations is uniform over $`D`$. The inverse weight in (12) is bounded on positive counts. This proves the corollary. $`\square`$

## 6. Triangular necks

For length three all ordinary chord profiles are empty. We have $`F_{3,\varnothing}=12\rho`$, by inserting a degree-three vertex in a face, and $`W_{3,\varnothing}=R(\rho)`$ by (7). It follows that the coefficients after removing $`D_S`$ in the **mean** are $`12/\rho`$ in class $`\mathcal A`$ and $`2R(\rho)/\rho^2`$ for the separating part in class $`\mathcal M`$.

We pass to the presence probabilities. The planar calculation needed for this step can be seen in [Triangular disc Poisson window, §3](triangular-disc-poisson-window.md); here is the argument with our naming convention. A triangular disc with boundary order fixed has $`i`$ interior vertices and $`2i+1`$ faces. Write $`T(z)`$ for the series by interior vertices. By [Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3), after forgetting interior labels, or by the usual simple disc count,

```math
 T(z)=\sum_{i\ge0}\frac{6(4i+1)!}{i!(3i+3)!}z^i
     =\frac{1-2t}{(1-t)^3},\qquad z=t(1-t)^3,\quad t(0)=0.
```

The parametrization follows by Lagrange inversion. Call such a disc with one marked face a **frame**, viewed with that face removed. It is primitive if $`i>0`$ and there is no intermediate triangle surrounding the marked face. The marked face and the outer boundary itself do not count as intermediate. Let $`r_i`$ be the number of primitive frames.

The enclosing triangles form a chain. Indeed two different triangular boundaries in a disc have disjoint interiors or one encloses the other: with a shared edge this follows by looking at the sides of that edge and the third vertices, and with at most one shared vertex the remaining arcs cannot cross. This applies even if the marked and outer triangles have a common edge. Decomposing by the chain, and using a fixed convention to order each new interface, gives

```math
       T(z)+2zT'(z)=\frac1{1-\sum_{i\ge1}r_i z^i},\qquad
       T(\rho)=32/27,\quad \rho T'(\rho)=16/27,\qquad
                     \kappa=\sum r_i\rho^i=37/64.                    \tag{14}
```

A frame removes $`2i`$ faces outside its marked face. In particular the correct mass is $`\rho^i`$, not the weight of all the faces of the original disc.

**Large arms.** In class $`\mathcal A`$ mark an essential triangle as in §2. In class $`\mathcal M`$ do so using only the separating essential triangles. In a large piece replace the coning vertex by a flagged triangular face. The resulting operation just lowers half-size by one per marked rim; the six orders of its vertices match the six choices at a degree-three cone. We now have one or two uniform flagged faces on the capped surface, with the indicated relative direction if necessary. Conditioning on disjointness of the faces in the two-mark case costs $`o(1)`$ in probability.

By §3, with probability tending to one up to an arbitrarily small truncation error, every additional essential triangle of the counted type in a large arm is precisely a triangle enclosing the flagged face in a bounded disc, different from that face. In the two-hole case the other flag is outside the disc. Here is a useful check at the seam. A distinct triangle has at least one vertex off the seam, since its three labels form a complete graph. Its off-seam part must be in one arm: two off-seam vertices would be adjacent and two seam vertices use their actual seam edge. Before gluing, different flag neighbourhoods on the same large surface are far apart. In a filled flag disc that triangle thus either encloses the marked face or is null in the sewn surface. The former represents the seam. This also covers touching along an edge. Conversely a bounded enclosing disc away from other flags indeed supplies such an essential triangle. On a sphere with two marks use the bounded side, not the complementary disc.

Starting from the flagged face and going outward, any prescribed finite prefix of primitive frames has limiting probability $`\rho^{\sum i}`$ per specified stack of shapes. Equivalently for prescribed successive sizes the probability is $`\prod_i r_i\rho^i`$, with the product taken over the list, including repetitions. To verify the multiplicities, contract the outermost disc of the prefix to a face. Given the smaller map and that face, fix any order of its corners; there are $`\prod r_i`$ ways to insert the stack, then six ways to order the innermost face, cancelling the six in the flagged denominator. Work in inverse-automorphism mass if this order is not invariant under automorphisms. With a relative direction prescribed the factors for that choice agree on the two sides as well: imposing it cuts both counts in half. The marked mass ratio at this fixed change of size tends to $`\rho^{\sum i}`$ by (1) of [R]. Two bounded stacks at far flags on the same surface contract simultaneously with the product ratio. Expansion in a face introduces no duplicate because all three pairs of its corners are already boundary edges. The prefix is read back by the nesting rule; a touching triangle coming from outside cannot be intermediate inside the inserted disc.

There is no escaping mass of prefixes for any fixed number of layers: with probability arbitrarily close to one the filled patches in §3 have bounded size and contain all the relevant triangles as just described. Summing over the finite prefixes and then lifting this bound proves that the number $`X`$ of additional triangles on a large arm has limiting tail $`\Pr(X\ge j)=\kappa^j`$. The two large arms in class $`\mathcal A`$ give independent copies, whether they are in the same large piece or not.

**The finite arm.** In class $`\mathcal M`$ the other side is a critical flag-rooted projective plane with its flagged face removed, by (7). The extra separating essential triangles in this side are exactly those enclosing the flagged face on their disc side, again excluding its boundary. For a distinct separating triangle in the projective plane there is just one disc side. If it does not contain the open face the triangle is null after sewing. If it does, it separates off the remaining Möbius band, while the inserted side is not a disc. The enclosing triangles are nested by the same argument (one can work in the outer disc). More explicitly, for two such circles the part of either off the other is connected. If it lies inside the other's disc that disc contains its own disc; if neither does, their disc interiors are disjoint. Contracting a prescribed prefix as above now gives the **exact** critical probability $`\prod r_i\rho^i`$, since there is no size conditioning. Thus the finite arm independently gives the same geometric tail.

In both classes the marked total of the counted type tends to $`1+X+Y`$ with $`X,Y`$ independent and $`\Pr(X=j)=\theta\kappa^j`$, $`j\ge0`$, $`\theta=1-\kappa`$. Consequently

```math
      \Pr(1+X+Y=j)=j\theta^2\kappa^{j-1},\qquad
                       \mathbb E\frac1{1+X+Y}=\theta .               \tag{15}
```

Apply (12) with the counted type alone. The conditioned total is positive geometric, not the size-biased law in (15). The mean coefficients above give

```math
       \theta\,12/\rho=48,\qquad
       \theta\,2R(\rho)/\rho^2=1688/729 .
```

For the torus $`48D_S=24c_{\mathbb S^2}/c_{\mathbb T^2}`$, as claimed.

The one-sided triangles when marking a separating triangle in class $`\mathcal M`$ are, with probability tending to one, exactly those on the finite projective piece. The same complete-triple check puts each on a single side. The large side has no intrinsic short essential circuit with high probability. Contracting any frame in the finite side preserves the one-sided count: such a triangle cannot use a vertex strictly inside a triangular disc, and the replacement face is contractible. Hence the exact prefix calculation for that side is unchanged if one also prescribes the one-sided count on the residual flag-rooted plane. It follows that the number on the finite side is independent of its geometric chain length, and of the other arm. This independence persists after the inverse tilt. The moment bound (11), divided by the positive presence probability when conditioning, gives the asserted moment convergence.

## 7. The one-sided coefficient and overlap

Use the series $`\varepsilon(c)`$ of [Skellam involution errors, §§3–4, 7](skellam-involution-errors.md). It counts unrooted projective planes with one unoriented essential triangular seam in inverse-automorphism weight $`c^{\#\mathrm{faces}}`$. Write $`E(z)=\varepsilon(\sqrt z)`$, $`v=t/(1-t)`$. The polygon computation there gives

```math
            12E(z)=\frac{v^5(2+10v-51v^2+33v^3-4v^4-2v^5)}{1-v}.
                                                                    \tag{16}
```

For the factor twelve, the disc after the cut is a hexagon with the labels repeated twice. There are six starting directed edges and two sides; no diagonal is legal and an interior vertex may not see an antipodal pair.

In class $`\mathcal P`$ every essential simple circuit is one-sided. By (3) and the first-moment calculation,

```math
      \rho^m[z^m]E(z)\sim c_{\mathbb S^2} b_3^{\mathcal P}m^{-5/2}.
```

Thus we only need a real endpoint expansion, with no assumption about nonreal singularities. Put $`h=1-z/\rho`$, $`u=1-4t`$. Substituting $`v=(1-u)/(3+u)`$ gives

```math
 \begin{split}
 h&=(18u^2+8u^3+u^4)/27,\qquad
 u=\sqrt{3/2}\sqrt h-h/3+O(h^{3/2}),\\
 E&=\frac{101}{236196}-\frac{914}{59049}u^2+
                            \frac{42304}{531441}u^3+O(u^4)\\
  &= E(\rho)-\frac{457}{19683}h+
                   \sqrt{3/2}\frac{7660}{59049}h^{3/2}+O(h^2).
 \end{split}
```

For coefficients $`a_m\sim c_0 m^{-5/2}`$, the sum of $`a_m((1-h)^m-1+mh)`$ is asymptotic to $`(4\sqrt\pi/3)c_0 h^{3/2}`$. This is the Riemann integral with integrand $`x^{-5/2}(e^{-x}-1+x)`$, using the bound $`\min((mh)^2,mh)`$ and integrating twice by parts. Matching the $`h^{3/2}`$ coefficient proves

```math
          b_3^{\mathcal P}=\frac{122560}{6561},
                \qquad F_{6,*}=\frac{17235}{65536}.
```

This gives the first line of (6) in every nonorientable class. The mean of the one-sided count under the critical flagged plane of §6 is

```math
                      \frac{12\rho^2 E'(\rho)}{R(\rho)}
                           =\frac{1828}{1899},
```

using the $`12m`$ flags of a plane of size $`m`$ and the extra factor of $`\rho`$ for the vertex convention in $`R`$. This proves Theorem 2.

For clarity the full nonorientable presence law can be written with just two universal probabilities. Let $`a_*`$ be the mean reciprocal of the marked total in class $`\mathcal P`$ at $`L=3`$, and $`v_0`$ the probability of no essential triangle on the critical flagged plane. Both are positive: the latter law gives positive probability to a barycentric subdivision in which every triangular circuit is facial. Then

```math
   \lim_{m\to\infty} m^{1/4}\Pr(w=3)
      =D_S\left(\frac{122560}{6561}a_*
          +\mathbf1_{\{\gamma\ge2\}}\frac{1688}{729}v_0\right).
                                                                    \tag{17}
```

Indeed under marking a one-sided triangle in any nonorientable class all other one-sided triangles meet it with probability tending to one by [R, (17)] for the projective regular neighbourhood. Their one-sidedness is read off the local orders, so the reciprocal tilt for the **one-sided** count is the same as on the large projective plane. Add the event of a separating essential triangle and no one-sided one, using the independence in Theorem 2. Two-sided nonseparating triangles have mean $`O(m^{-1/2})`$ and do not contribute here. Equations (7), (9) and §3 give arbitrary-precision evaluations in (17); we make no rationality claim for its two probabilities.
