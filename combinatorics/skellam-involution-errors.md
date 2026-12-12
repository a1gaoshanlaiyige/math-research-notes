# The two involution errors are independent Skellam processes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. The reduction to a random counting problem uses the companion results specified in §1. The finite shape calculation is deterministic.*

**中文导读。** 上一稿把两个整数误差写成带标记的泊松过程，但每个局部标记还要算矩阵。这一步其实可以完全去掉：每次恰好只改一个数，且只加一或减一。两种正误差都来自四边形，负误差来自两次三角形拼接。四个计数各自独立，强度全是代数函数。接近临界点，只有“同一共轭类被重复计算”的负误差会发散；它和没有嵌入射影平面代表的二阶共轭类一起，精确给出再下一层高斯涨落。

## 1. Statement

In the Linial–Meshulam process on $`n`$ vertices keep the complete graph and give the triangles independent uniform birth times. Write

```math
 c=p\sqrt n,\qquad z=c^2,\qquad \rho=27/256,\qquad c_*=\sqrt\rho,\qquad h=1-z/\rho.
```

Use $`0\le c\le\sqrt{\rho(1-n^{-a})}`$ for an absolute sufficiently small $`a>0`$. Limits with $`h\downarrow0`$ for random variables are taken in this window. For series alone take any $`0\le c<c_*`$.

We use [N] [Hidden involutions and the integer corrections](hidden-involutions-and-integer-corrections.md), especially its Theorems 1–2 and §§3–4, and [G] [Three birth scales and the Gaussian shift](involutions-and-the-gaussian-shift.md), §2. A **plane** is a simplicially triangulated real projective plane. Write $`Z`$ for the number of planes present and $`X`$ for the number of conjugacy classes of involutions in the fundamental group. Of these planes $`K`$ map trivially on fundamental groups; if $`B`$ distinct nonidentity classes are represented, there are $`M=Z-K-B`$ repetitions and $`H=X-B`$ hidden classes. As in [N] take arbitrary defaults on exceptional samples with infinite counts.

A **witness** is a plane with a triangular-boundary disc attached exactly along the boundary of the disc. Count the **union**, without a chosen plane. The seam is essential (type 1, count $`W_1`$) or separates (type 2, count $`W_2`$). Type 1 kills the plane generator. Type 2 lets one replace one disc by another while keeping the band, and gives two planes representing the same class.

**Theorem 1.** On the whole indicated time interval, the joint law of

```math
                 H,\quad K-W_1,\quad M-W_2
```

is within $`O(n^{-1/6})`$ in total variation of three independent processes

```math
            P_H,\qquad P_K^+-P_K^-,\qquad P_M^+-P_M^- .              \tag{1}
```

Here the five processes on the right are independent Poisson counting processes. Their cumulative means are $`\mathcal D(z)+\mathcal E(z)`$ of [N, (1)] for $`P_H`$, and the four **algebraic functions** $`\lambda_K^\pm(c),\lambda_M^\pm(c)`$ in (4), (9) and (12) below. The two signs mean two separate increasing clocks. One can include independently the two flat-surface processes of [N, Theorem 2]. At the endpoint the finite clocks have limits

```math
 \lambda_K^+(c_*)=\frac{133825}{229582512},\qquad
 \lambda_K^-(c_*)=\frac{261395}{1377495072},\qquad
 \lambda_M^+(c_*)=\frac{138911}{14348907}.
```

With $`R(z)`$ the rooted plane series of [N, (8)], the last clock has the sharper estimate

```math
 \lambda_M^-(c)=\kappa\,\frac{R'(z)}{24}
        +\frac{463112735}{176319369216}+O(h^{1/4}),\qquad
 \kappa=\rho(295/729)^2=\frac{87025}{5038848}.                       \tag{2}
```

Here $`R'`$ denotes a derivative in $`z`$, not $`c`$.

For example the entire first correction stays identically zero up to a terminal time with $`h\downarrow0`$ with probability tending to $`\exp(-\lambda_K^+(c_*)-\lambda_K^-(c_*))`$. In contrast $`W_2-M`$ tends to positive infinity in probability. For the net error define

```math
 S=X-Z+W_1+W_2,\quad
 L(h)=3^{1/4}2^{-25/4}h^{-3/4}
       -\frac{2057}{23328}\sqrt{2/3}\,h^{-1/2}.
```

Then

```math
 \frac{S-(1+\kappa)L(h)}{\sqrt{(1+\kappa)L(h)}}
                      \ \Longrightarrow\ \mathcal N(0,1).           \tag{3}
```

This is a correction to the **observed** counts, not a stronger error estimate for replacing those counts by their expectations.

We will prove the shape statement first, give a finite evaluation rule using polygons of at most eight sides, then verify the constants. We use inverse-automorphism weights $`c^f/|\operatorname{Aut}|`$, where $`f`$ is face count. Marking an object in all possible ways multiplies its weight by the number of choices, before passage to isomorphism types. The same rule applies to recoverable decorations, including coincident isomorphism types of distinct pieces.

## 2. Every jump is a signed coordinate vector

Recall the precise input from [N]. Set $`\mu=v-f/2`$, with $`v`$ the number of vertices. A block for the shape test is a plane, a rational circuit of nonnegative $`\mu`$ other than a torus, or one of the two hidden binary circuits there. A circuit is a nonempty minimal support of a simplicial 2-cycle over the indicated field. The list $`\mathscr U`$ consists of the unmarked unions of excess $`\mu=0`$ obtained from a plane by at most two block additions, each sharing a face and adding a face. For each union reduce the binary fundamental vectors of its planes modulo the span of mod-two reductions of the primitive integral cycles of the rational blocks it contains. Compute $`K,M`$ on these vectors by counting zeroes and repetitions of nonzeroes. The jump is $`(K-W_1,M-W_2)`$ computed in that union. By [N], the required approximation is by independent counts of such shapes with the weights above. The last paragraph of [N, §4] restricts the union to a plane with a quadrangular disc added, possibly sharing an old diagonal, or with two successive triangular discs added. In each of these descriptions the added disc is new off its attaching circle, with just the noted diagonal exception.

If there is a shared diagonal, cut the disc there: this is two triangular additions. Call a quadrangular addition with no such sharing **clean**. Conversely all the following clean and successive additions belong to the list. An essential clean addition gives a rational circuit on the full support: orient the plane cut along the circle and cap the double boundary by twice the added disc. Propagation off the seam shows minimality. For a separating addition take the second plane obtained by exchanging the discs as a block. Both arguments work for a triangulation with either three or four boundary edges. In the successive case, the second triangular seam lies in the original plane or in the first disc, since every edge between vertices of the triangular boundary is a boundary edge. For a seam inside the disc and different from its boundary use the ordinary sphere cut out by the interior replacement as the new block. These constructions have $`\mu=0`$ at the end by the disc Euler formula.

**Quadrangles.** In a clean quadrangular addition the conclusions of [G, §2] apply just as for triangles. If essential, the original plane is the only plane, and the primitive relation kills its binary class. If separating, the band and either disc give the two planes; their sum is the spherical relation and the common class is nonzero. These are all possibilities by propagation across edges off the seam, since the band cannot be rationally oriented. No witness is present: relative to either available plane, a disc outside it with boundary on it must use the whole complementary disc by propagation, and its boundary length is four. Thus the jumps are respectively $`(1,0),(0,1)`$.

**Triangles.** Write $`P`$ for the plane, $`A,B'`$ for the first and second new discs, $`a,b`$ for the seams. A seam called separating bounds a unique closed disc on $`P`$. If $`b`$ is inside $`A`$ and $`a`$ separates, use the plane containing $`A`$ instead, taking the displaced old disc as first new disc. Now both seams lie in the chosen plane. The remaining interior case has $`a`$ essential.

Here is the full table. The entry “killed” refers to every plane in the union, and the last two columns count witnesses, not choices of generating planes.

| Seams | Planes | Killed? | $`W_1`$ | $`W_2`$ |
|---|---:|:---:|---:|---:|
| essential $`a`$, $`b`$ inside $`A`$ or $`b=a`$ | 1 | yes | 2 | 0 |
| distinct essential seams on $`P`$ | 1 | yes | 2 | 0 |
| one essential and one separating on $`P`$ | 2 | yes | 2 | 1 |
| same separating seam | 3 | no | 0 | 3 |
| distinct separating, nested discs | 3 | no | 0 | 3 |
| distinct separating, disjoint interiors | 4 | no | 0 | 4 |

In all “no” rows there is just one nonzero class. Thus the first two rows give $`(-1,0)`$, the others $`(0,-1)`$. We give details to account for coincidences of edges and vertices.

For seams on $`P`$, a binary 2-cycle takes all or none of each added disc by its interior edges. Once these two choices are made there are at most two old face sets, differing by $`P`$; they exist exactly when the sum of the selected seams is zero in $`H_1(P;\mathbb F_2)`$. A separating seam allows the exchange of its old and new disc. The resulting sphere is a rational block, so exchanged planes agree in the test. Whenever both seams separate, $`P`$ is not killed even modulo all reductions of integral cycles: every integral cycle is an integral combination of those two spheres. Indeed subtract the signed disc coefficients first, then use $`H_2(P;\mathbb Z)=0`$.

In the first row, besides $`P`$ the only independent binary cycle is the sphere of the two alternative fillings at $`b`$. To see this for the interior case, subtract that sphere if necessary to remove $`B'`$; then the essential attachment permits only $`P`$. Their binary sum is not a plane: it retains the sphere as a separate part meeting $`P`$ only on a subcomplex of $`a`$, with any common edge then four-sided. The only choices of an essential cap outside $`P`$ are the two alternatives, since the two fillings at $`b`$ can be interchanged and no proper part of either can be chosen. More explicitly, a chain outside $`P`$ with a prescribed boundary on $`P`$ can differ from the first filling only by that sphere: its boundary is supported on $`a`$, hence if nonzero must be all of $`a`$.

For two distinct essential seams both discs must occur together in any cycle other than $`P`$. The seams intersect since cutting the plane open along one gives a disc. If they share only a vertex, cutting along $`a`$ makes the second loop a proper arc joining the two lifts of that vertex (closing at one lift would be null-homotopic). On each side is a disc with the two endpoints identified upon projection, of Euler characteristic zero, whose boundary is $`a\cup b`$. Attaching both caps gives Euler characteristic two, not one. If they share an edge, their symmetric difference is a separating quadrangle. Its disc cannot contain the common edge since either essential seam would then lie in a disc. The quadrangular disc with the two caps is a sphere; the band with the two caps has the common edge four-sided. Neither gives another plane. A witness off $`P`$ must take one cap only: taking both gives binary boundary of length four or six.

In the mixed case the essential seam stays in the band of the separating one. Indeed the part off the latter circle is connected and cannot be in its disc. There are exactly two planes by the binary test, and each is killed by the essential cap. As above, relative to either plane the two outside discs have distinct seams and taking both cannot give a triangular boundary. The two planes together give a single witness of type 2.

For the same separating seam there is a band and three interchangeable discs; choose one for a plane and two for a witness. For distinct separating seams the two old discs have disjoint interiors or are nested. The part of either boundary off the other is connected. If it is inside the other disc, its own disc is contained there; otherwise, unless the reverse containment holds, the two interiors are disjoint. This argument works also with a shared vertex or edge. With disjoint interiors the four independent replacements are all the planes. The other binary possibilities are spheres and the sum of the two spheres, which are disjoint or meet in at most an edge or vertex and do not together make a plane. Type 2 witnesses correspond precisely to changes of one choice: opposite choices already cover the whole union, of excess zero rather than $`1/2`$. With nesting the options are the two inner choices or the full outer replacement. In the binary span of $`P`$ and the two exchange spheres, the sum of the spheres is another sphere (the inner replacement on the disc side of the outer one); adding this sum to $`P`$ gives the fully replaced plane together with the inner sphere, not a plane. All three pairs give witnesses. This proves the table.

Finally the two main families cannot represent the same unmarked shape. Record each edge with multiplicity its face degree minus two. A clean quadrangle gives its four edges once. The successive family gives the multiset of two triangles, and these are recoverable: they coincide, share one edge, share one vertex or are disjoint. In the shared-edge case that edge has multiplicity two and the four other edges determine the two triangles.

## 3. Negative jumps, without marked overcounting

Let $`\alpha(c)`$ count planes, and $`\varepsilon(c),\varepsilon_{(2)}(c)`$ count the same planes with one essential triangular seam or an ordered pair of distinct such seams. Define $`d(c)`$ to count discs with a specified ordered triangular boundary. In all four functions count all triangular faces by $`c`$; in particular a one-face disc has weight $`c`$. In this section primes denote derivatives in $`c`$. Put $`r=d^2-c^2`$. Then

```math
\begin{split}
 \lambda_K^-&=\tfrac12\varepsilon d'r+
                    \tfrac12\varepsilon_{(2)}d^2,\\
 \lambda_M^-&=\tfrac18\alpha''r^2
        +\tfrac12\{\alpha'(d'-1)+\varepsilon'\}d r
        +\tfrac16\alpha'(d^3-3c^2d+2c^3).                           \tag{4}
\end{split}
```

We verify that these are the sums of unmarked weights for the table in §2. The boundary of each aperture can be labelled temporarily in any order: fixing a disc boundary pointwise fixes every triangle by propagation. Filling choices attached to different apertures have disjoint new vertices. Multiplication counts these choices correctly even if apertures share old edges: the only common faces possible for fillings with no extra intersection would be two one-face discs on the very same aperture. Orbit-stabilizer then removes any ordering. Filling an aperture by a pair of unordered discs costs $`r/2`$, excluding that duplication.

* In the first row the plane is unique. Mark its essential seam, prepare a cap with one face marked and its weight omitted ($`d'`$), and replace the marked face by a pair of fillings. If the original cap is one face we have parallel choices at the original seam. Otherwise we recover the original cap by compressing the two choices at the interior seam back to a face. Indeed the two type 1 witnesses have the same seam on the plane, and their caps differ exactly by the two fillings. The second row uses two distinct essential seams on that unique plane, with one filling each; forget the order. This proves the first line.
* In the last row, collapse each of the two pairs of interchangeable discs to one face. This gives a plane with two distinct marked faces, weighted by $`\alpha''`$ in order, with the two weights omitted. Conversely they are filled independently and we forget their order. The two pairs are intrinsic: the four planes form a square under the four witness exchanges, with the same disc pair on opposite edges.
* In the nested row, two exchanges are witnessed on the outer seam and one on the inner seam. The single outer replacement plane is distinguishable from the two inner choices by this incidence. Collapsing its outer disc gives $`\alpha'`$; putting that disc back costs $`d`$. The competing outer filling contains a marked face for the inner replacement and is not a one-face disc ($`d'-1`$); insert the pair at the inner face. The inverse collapses the two inner alternatives to a face in their common outer filling. There is no extra factor of two.
* The mixed row similarly has one exchange, and the common essential seam stays on the band. Restoring the deleted face gives a plane with this seam and a marked face ($`\varepsilon'`$); fill the two apertures with an essential cap and the pair of separating choices. In reverse the two killed planes determine the exchange and the two killing witnesses use the same cap.
* The remaining row has a band with three unordered discs on its boundary. Restore a face to the band to give $`\alpha'`$. At most one of the three discs can be a single face, giving the last term of (4).

The restorations are legitimate in a simple triangulation. A deleted three-sided region is replaced by its boundary face, which cannot already be present on the complementary side: otherwise that region and the face already make a closed sphere, impossible in a plane or inside a disc. Restoring an entire triangular-boundary disc by one face is likewise unambiguous. These arguments also distinguish the rows by their incidence or the location of the recovered seams.

## 4. A small polygon calculation

Here are explicit rules for the remaining input. They make all four clocks algebraic without a surface map enumeration with unspecified boundary conditions.

Take $`z=t(1-t)^3`$ with $`t(0)=0`$. By the triangular disc count in [Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3) after forgetting internal labels, and the rooted plane formula in [N, (8)],

```math
\begin{split}
 d&=c\sum_{i\ge0}\frac{6(4i+1)!}{i!(3i+3)!}z^i
     =c\frac{1-2t}{(1-t)^3},\qquad
 \alpha'=\frac{R(z)}{6c^3},\\
 R(z)&=\tfrac12(1-t)^3(1-3t-(1-t)\sqrt{1-4t})\\
 &\hspace{18mm}-\frac{t^3(1-5t+12t^2-14t^3+4t^4+3t^5)}
                       {(1-2t)(1-t)^3}.                            \tag{5}
\end{split}
```

The first parametrization follows by Lagrange inversion, or by differentiating $`d/c`$ in $`z`$ to obtain $`(1-t)^{-6}`$. For the second, each plane with $`2m`$ faces has $`12m`$ flags and contributes at power $`z^{m+1}`$ of $`R`$. Removable expressions at zero are always taken by continuity.

Let $`D_j`$ count simplicial discs by $`c`$ per face with $`j`$ specified boundary vertices in cyclic order. Put $`D_2=1`$ for an empty edge, $`D_3=d`$. For $`3\le j\le7`$,

```math
 D_{j+1}=D_j/c+d D_j-\sum_{i=1}^{j-2}D_{i+1}D_{j-i}.              \tag{6}
```

Peel the triangle on a specified boundary edge. An old third corner yields the product of the two side discs. An internal third corner gives a longer boundary, on which we forbid the peeled edge as a chord. Its presence would give $`dD_j`$. This proves (6), including $`D_4=d/c-1+d^2`$.

Write $`T_j`$ for the subseries with **no** boundary chords. A prescribed exact set of chords must be noncrossing. Cutting at it gives the product of $`T_{|F|}`$ for its polygonal regions $`F`$, with $`|F|`$ counting sides. Thus subtract all the nonempty chord sets from $`D_j`$ to obtain $`T_j`$, starting at $`T_3=d`$. Define

```math
 G_0=1,\qquad G_s=\sum_{i=1}^{s} T_{i+2}G_{s-i}\quad(1\le s\le6).
```

This fills a boundary arc of $`s`$ edges closed by the two edges to a new apex: chords between arc vertices are forbidden, chords incident with the apex are allowed. Split at the first such chord or the last apex edge. In particular $`G_2=D_4-d^2`$.

For some disjoint pairs of nonadjacent boundary vertices require that **no internal vertex be adjacent to both members of any one pair**. We need this only when any two specified pairs alternate around the boundary. In a chord-free $`j`$-gon write $`\mathcal T(j,\mathcal P)`$ for the resulting series. For a nonempty subfamily $`I`$ of the pairs, let $`s_1,\ldots,s_{2|I|}`$ be the successive cyclic gaps in edges between its endpoints. Then

```math
 \mathcal T(j,\mathcal P)=T_j+
 \sum_{\emptyset\ne I\subseteq\mathcal P}
 (-1)^{|I|}
 \frac{\prod_\nu G_{s_\nu}}{(1+G_2)^{\mathbf 1_{\{|I|=1\}}}}.       \tag{7}
```

In a single forbidden event, mark a nonempty subset of the common internal neighbours with alternating weights $`+,-,+,\ldots`$ by subset size. The two-edge paths are linearly ordered parallel arcs. The two ends give the two $`G`$'s. Between successive arcs is a quadrilateral with the old-endpoint diagonal forbidden, hence $`G_2`$. The seams are distinct and no other edge can be doubled. Summing gives the denominator in (7). If at least two forbidden events occur, two crossing paths must meet, hence their internal vertices are one and the same, necessarily unique. The resulting single star cuts off the indicated $`G`$'s. This proves (7) by inclusion-exclusion.

For an exact noncrossing chord set $`E`$ in a labelled polygon define

```math
     V(E;\mathcal P)=
       \prod_{F}\mathcal T\big(|F|,\{P\in\mathcal P:P\subseteq F\}\big).
                                                                    \tag{8}
```

Use the inherited cyclic order in each region. We never allow a chord joining the partners. In (8) a new internal vertex belongs to just one region, so the test is exact. In applications with some old boundary positions to be identified, we also filter the prescribed edges explicitly. No other interior coincidences are made.

## 5. The essential seams and the first positive jump

Cut a plane along an essential cycle of length $`j=3`$ or $`4`$. This gives a disc whose boundary positions are $`0,\ldots,2j-1`$, paired by the antipodal matching $`\mathcal P_{2j}`$. The quotient identifies the partners and the two traversals of the cycle. A chord can only join nonconsecutive, distinct **quotient** labels, with no such label pair used twice. For vertices off the boundary the only additional restriction is precisely (7). These conditions suffice: apart from the intended seam edges no two edges are identified, and a doubled face would have to use three doubled edges. In the triangle case there is no face supported on the three boundary labels since there are no allowed chords and the boundary length is six. In the square case the seam contains no triangle. This gives exactly the simple planes with the stated mark. Conversely a plane with this mark has $`4j`$ boundary numberings on its cut disc (choice of start with a lift and direction); automorphisms respecting a numbering are trivial.

Thus $`12\varepsilon=\mathcal T(6,\mathcal P_6)`$. Let $`Q_i`$ be the sum of (8) on the octagon with matching $`\mathcal P_8`$ over allowed sets of $`i`$ chords, $`0\le i\le2`$. These are the diagonals already used in the plane. A new clean disc forbids each of those diagonals. In a planar square the two diagonals cannot coexist, and a specified one contributes $`d^2`$. By §2 and uniqueness of the killed plane,

```math
                   \lambda_K^+=\frac1{16}\sum_{i=0}^{2}
                                  Q_i(D_4-i d^2).                  \tag{9}
```

For two ordered distinct essential three-cycles cut along the first. If they share an edge, the remainder of the second is a path of length two through one internal vertex of the hexagon, between positions two apart. Indeed adjacent positions give a null-homotopic loop, and the other lift of one end gives precisely the essential choice. There are six possible unordered position pairs. If they meet in one vertex we instead have a three-edge path through two distinct interior vertices between antipodes, with three position pairs. The essential criterion here and in §2 also follows by lifting to two copies of the cut disc glued crosswise in the orientation double cover. No disjoint case is possible.

For $`j=2,3`$ write $`X_j`$ for the count with prescribed endpoints $`0,j`$, using the path from 0 to $`j`$ to name its $`j-1`$ internal vertices. The following finite rule computes it.

1. Split the hexagon along that path. Close each boundary arc from one endpoint to the other by a copy of the path. In both resulting polygons enumerate exact noncrossing chord sets, never using old-to-old chords.
2. Check the listed edges (all polygon sides and the listed chords). For each new path vertex test its neighbours from **both** polygons, rejecting if these contain both ends of an original antipodal pair. Apart from the common path, no edge should occur twice. The last check is automatic: the only possible extra duplicates would join an endpoint to the remote path vertex for $`j=3`$, which already has the opposite endpoint as neighbour.
3. For each remaining choice multiply the two values (8), each with the original pairs entirely on its polygon. Sum these products.

All remaining vertices are private to their region. Therefore this counts the cut marked discs exactly, and

```math
                       12\varepsilon_{(2)}=6X_2+3X_3 .              \tag{10}
```

For example the coefficients of $`c^{10}`$ in $`12\varepsilon, X_2,X_3`$ are $`2,1,4`$, respectively. This gives $`18`$ in $`12\varepsilon_{(2)}`$, agreeing with the ten essential triangles on the six-vertex plane with automorphism group of order sixty.

## 6. A square-rimmed band and the second positive jump

Now there is a Möbius band with boundary $`1,2,3,4`$ and two interchangeable discs. Let $`M_{ij}`$ count these **bands alone**, with fixed ordered boundary, where $`i,j\in\{0,1\}`$ indicate presence of edges $`13,24`$, respectively. Let $`M_3`$ count bands with fixed ordered triangular boundary. Put $`\mathcal P=\{\{0,3\},\{2,5\}\}`$ on a hexagon with positions numbered from zero. Then

```math
\begin{split}
 M_3&=6\alpha',\\
 M_{10}=M_{01}&=2d M_3+\mathcal T(6,\mathcal P),\\
 M_{11}&=V(\{\{1,4\}\};\mathcal P)=T_4^2,\\
 M_{00}&=M_3/c-M_{10}.                                             \tag{11}
\end{split}
```

Indeed the triangular band is obtained by marking a face in a plane, omitting its weight and labelling it. In the band the third vertex of the face on a chosen boundary edge is internal: otherwise that face already uses the entire boundary. Peeling it gives a quadrangular band without the peeled diagonal, and the inverse adds a triangle there. Thus $`M_{00}+M_{01}=M_3/c`$.

If edge $`13`$ is present, cutting along it either separates a triangular disc and a triangular band or leaves a disc. This follows by the surface classification: the cut adds one to Euler characteristic and every piece has boundary. In the separating case either side can be the band and there is no $`24`$. In the other case the disc has boundary labels

```math
                         1,\ 2,\ 3,\ 1,\ 4,\ 3 .
```

Indeed the two copies of the slit must be glued in the same direction along the cut boundary to obtain a nonorientable band; the positions are specified by reading first the given arc from 1 through 2 to 3. There is no additional flag factor here. The only possible chord is the $`24`$ edge at positions $`1,4`$; the two duplicated labels give exactly the two restrictions $`\mathcal P`$. As in §5 this is sufficient: no edge other than the slit is doubled. This proves (11).

The new discs must avoid the $`i+j`$ occupied diagonals. In addition, two discs cannot both use the same remaining diagonal: then the two triangular additions, not a clean square, would be counted. Thus

```math
 \lambda_M^+=\frac1{16}\sum_{i,j\in\{0,1\}} M_{ij}
       \big\{(D_4-(i+j)d^2)^2-(2-i-j)d^4\big\}.                    \tag{12}
```

The divisor is the eight boundary numberings times the two orders of the discs. The separating band is intrinsic, as the common part of the two planes apart from their common boundary already in the band. Together with (4), (9) and §2 this proves the claimed process decomposition: partition the independent shape clocks of [N] according to their jumps and superpose within each part. All series have nonnegative coefficients as counts, and are finite at every subcritical $`c`$ by [N] or by their finite expressions. Superposition and the retained hidden and flat clocks do not increase the total variation bound. In particular no assertion of correlation between the two signed errors is needed in the more general compound Poisson representation of [N].

## 7. Endpoint evaluation and fluctuations

For reproducibility put $`s=t/(1-t)`$, so $`c=\sqrt s/(1+s)^2,\ d=\sqrt s(1-s)`$. The disk expressions (6)–(8) are rational in $`c,d`$, with denominators nonzero at the critical point ($`1+G_2=d/c`$). Their first derivatives in $`c`$ have finite limits since $`d'=d/c+2z(1-t)^{-6}`$. These derivatives admit expansions in $`\sqrt h`$ near the endpoint: $`1-4t`$ is analytic in $`\sqrt h`$ there, with

```math
          h=(18(1-4t)^2+8(1-4t)^3+(1-4t)^4)/27 .
```

For instance, (7) gives

```math
    12\varepsilon=
       \frac{s^5(2+10s-51s^2+33s^3-4s^4-2s^5)}{1-s}.
```

Here are intermediate substitutions at $`s=1/3`$:

```math
\begin{array}{lll}
 d/c=32/27,& d'=64/27,& D_4=1/3,\\
 \varepsilon=101/236196,& c\varepsilon'=914/19683,
                   &\varepsilon_{(2)}=4825/2125764,\\
 X_2=932/531441,&X_3=329/59049,& R=211/6912,\\
 Q_0=2099/177147,&Q_1=14272/531441,&Q_2=5792/531441,\\
 M_{00}=40331/19683,&M_{10}=13685/19683,&M_{11}=1/729.
\end{array}
```

For a direct small arithmetic check, the rule for (8) and the two sums in §5 can be written as follows. Here a polygon is its cyclic list of names; gap lengths for (7) are always recomputed in that list.

```text
choices(B, allowed):
  list the allowed diagonals of B in a fixed order
  enumerate subsets, skipping any with two crossing diagonals
  for each subset:
    start a list of regions with B alone
    for each selected diagonal:
      split the one region containing its endpoints along it
    return this choice with the list of regions and its selected edges
weight(choice, pairs):
  for each region keep only the pairs wholly in that region
  multiply (7) on the regions
Q:
  take B = (0,1,...,7), allow differences 2 mod 4
  skip any choice repeating the parity of the smaller endpoint
  add weight(choice, antipodal pairs) to Q[number of selected edges]
X[j]:
  L = (0,...,j, reversed word), R = (j,...,5,0, word)
  where word = (6) for j=2 and (6,7) for j=3
  allow a diagonal iff some endpoint is in the word
  for each pair of choices on L,R:
    use sides and selected edges for the joint neighbour test in §5
    if passed add product of the two weights, with original pairs
```

For a low-order check the four series $`\lambda_K^-,\lambda_K^+,\lambda_M^-,\lambda_M^+`$ start, respectively, with

```math
                       \tfrac34 c^{12},\quad
                       \tfrac{11}2 c^{14},\quad
                       \tfrac53 c^{14},\quad
                       \tfrac32 c^{14}.
```

All endpoint values except for $`\lambda_M^-`$ now follow by direct substitution. For the remaining one separate exactly the first term of its formula:

```math
 \frac{\alpha''r^2}{8}
    =\left(\frac{d^2}{z}-1\right)^2
                \left(z\,\frac{R'(z)}{24}-\frac{R(z)}{16}\right).    \tag{13}
```

In particular the coefficient of $`R'/24`$ includes a factor $`z`$. This coefficient differs from $`\kappa`$ by $`O(h)`$ since $`d'`$ is bounded. By [N, §6], $`R'/24=L(h)+O(h^{-1/4})`$ and $`R=R(\rho)+O(h^{1/4})`$. The remainder after subtracting $`\kappa R'/24`$ therefore has error $`O(h^{1/4})`$ from its limit. To evaluate the limit put $`U=32/27,\ v=U^2-1,\ A=R(\rho)/(6\rho)`$; it is

```math
 -v^2R(\rho)/16
 +\{A(64/27-1)+914/19683\}\,U\rho v/2
 +A\rho(U^3-3U+2)/6,
```

as stated in (2).

In the approximating process distinct clocks have no simultaneous jumps. The formula for the probability of the first error remaining zero follows. The two diverging clocks are $`P_H`$ and $`P_M^-`$, with means $`L(h)+O(h^{-1/4})`$ and $`\kappa L(h)+O(h^{-1/4})`$ by [N] and (2). The other three remain tight. Since

```math
                S=H-(K-W_1)-(M-W_2)
```

and $`h^{-1/4}=o(\sqrt{L(h)})`$, the ordinary Poisson central limit theorem gives (3). Equivalently $`H`$ and $`W_2-M`$, each centred by its own two diverging terms and divided by the square root of that centring, have independent standard normal limits. Their joint limit is independent also of the limiting first signed error. The total variation bound transfers all these assertions to the original process. $`\square`$
