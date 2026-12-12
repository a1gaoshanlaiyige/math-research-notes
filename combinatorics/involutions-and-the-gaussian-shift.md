# Three birth scales and the Gaussian shift for involutions in a random two-complex

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. The topological and enumeration inputs are companion manuscripts.*

**中文导读。** 在随机二维复形里找到一张射影平面，不代表基本群里一定多了一个二阶共轭类。给它的一条本质三角圈封个盘，会杀死这个类；给一条可缩三角圈再封一个盘，则可能多出一张射影平面，却仍代表同一个类。本文把这两种损失分别数清。亚临界固定密度下，两者都改变主计数的高斯中心，各自还有更小一阶、相互独立的高斯波动。在逐片长出的随机过程中，首次出现二阶元、首张被杀死的射影平面、首次两张平面给出同一个非平凡类，有三个不同的尺度；放缩后三个首次时间渐近独立。

## 1. Counts and statements

Let $`Y=Y_2(n,p)`$ have complete graph and independent triangles of probability $`p`$. Write

```math
 \Gamma=256/27,\qquad c=p\sqrt n,\qquad c_*=\Gamma^{-1/2},
 \qquad h=1-\Gamma c^2.
```

We count images in $`Y`$, not parameterizations. Put $`G=\pi_1Y`$. Paths to the basepoint are immaterial in the following definitions.

* $`X`$ is the number of conjugacy classes of involutions in $`G`$.
* $`Z`$ is the number of subcomplexes triangulating the real projective plane, hereafter called **planes**.
* $`K`$ counts planes whose fundamental groups map trivially to $`G`$.
* $`B`$ counts the different conjugacy classes obtained from the other planes, and $`M=Z-K-B`$ counts repetitions. For example, three planes giving the same nontrivial conjugacy class contribute two to $`M`$.

In formulas involving characteristic functions one may set $`X=0`$ if this count is infinite, an event of vanishing probability in our ranges. The rates below are absolutely convergent positive series on $`0<c<c_*`$, given in §2. In particular

```math
 \alpha(c)\sim c^{10}/60,\qquad
 \tau_1(c)\sim c^{11}/6,\qquad \tau_2(c)\sim c^{13}/6
                       \qquad (c\downarrow0).                       \tag{1}
```

**Theorem 1 (two fluctuation scales).** Suppose $`c`$ stays bounded away from zero and $`h\ge n^{-a}`$ for a sufficiently small absolute $`a>0`$. With

```math
       A=n\alpha(c),\quad U_1=\sqrt n\,\tau_1(c),\quad
       U_2=\sqrt n\,\tau_2(c),
```

we have

```math
 \left(\frac{X-A+U_1+U_2}{\sqrt A},
       \frac{K-U_1}{\sqrt {U_1}},\frac{M-U_2}{\sqrt {U_2}}\right)
        \ \Longrightarrow\ (N_0,N_1,N_2),                          \tag{2}
```

where the three limits are independent standard normals. Also
$`X-B=o_{\mathbb P}(n^{1/4})`$. For fixed $`0<c<c_*`$ this discrepancy is tight and the first conclusion in particular says

```math
       \frac{X-n\alpha(c)}{\sqrt n}
          \ \Longrightarrow\ \mathcal N\big(-\tau_1(c)-\tau_2(c),\alpha(c)\big).
                                                                    \tag{3}
```

Thus using the mean plane count alone as centre loses a nonzero term in the limiting law. The fluctuations in (2) are asymptotically independent also of the bounded-phase statistics of the sheets in §5. We use a distributional centre; no assertion about moments of the group counts on exceptional samples is required.

In the increasing process assign independent uniform $`[0,1]`$ times to the triples and include each at its assigned time. Let $`T_0,T_1,T_2`$ be the first times that $`X,K,M`$, respectively, are positive, with infinite waiting time allowed. Here actual positivity of $`X`$ includes infinity.

**Theorem 2 (three first hits).** For fixed nonnegative $`t_0,t_1,t_2`$,

```math
 \Pr\{n^{3/5}T_0>t_0,\ n^{6/11}T_1>t_1,\ n^{7/13}T_2>t_2\}
 \ \longrightarrow\
 \exp\left(-\frac{t_0^{10}}{60}-\frac{t_1^{11}}6-\frac{t_2^{13}}6\right).
                                                                    \tag{4}
```

The separate and joint lower-dimensional laws are included by setting unused thresholds to zero. In particular no global monotonicity of torsion is needed.

We use [I] for [Involutions and the Whitehead test](involutions-and-the-whitehead-test.md), [S] for [Simple connectivity at the triangulation constant](simple-connectivity-threshold.md), and [W] for [A polynomial window](simple-connectivity-window.md). We will use [I, §§2–5] with its simultaneous quantifier over subcomplexes, [S, Lemma 4] on the supports of deletions, and the polynomial shape bound [W, Lemma 3].

## 2. Count the union once

For a plane $`R`$, choose a simple three-cycle $`b`$ in its graph. Glue a triangulated disc $`D`$ along $`b`$, meeting $`R`$ precisely in the boundary of $`D`$. This includes a one-face disc if that face was not present. Write $`V=R\cup D`$. There are two kinds of **unmarked** unions:

1. $`b`$ is essential in $`R`$. Then $`V`$ kills the generator of $`\pi_1 R`$.
2. $`b`$ bounds a disc $`D_0`$ in $`R`$. Then $`V`$ contains two planes, the original one and the result of replacing $`D_0`$ by $`D`$. Their generators give the same class under inclusion, possibly trivial.

Indeed the classification of surfaces gives the following cuts along a simple closed curve of a projective plane. The essential case gives a disc with boundary twice around the curve; the curve is one-sided. The other case gives a disc and a Möbius band. Equivalently lift the curve under the antipodal double cover and use separation on the sphere. In case 2 the core of the Möbius band generates both plane groups.

The three edges of $`b`$ are distinguished as exactly the edges of degree three. Across every other edge a subcomplex which is a plane must contain both incident faces or neither. In the first case the old faces are connected by these adjacencies, as are the new disc faces; only the old faces give a plane. In the second case the three blocks are the band and two discs, and each choice of two gives one of the two planes or a sphere. Likewise the space of rational 2-cycles is one-dimensional. In the first case its support is all of $`V`$, by the oriented cut disc with twice the boundary, capped by twice the new disc. In the second it is the sphere $`D_0\cup D`$, since a nonzero consistent rational orientation of the band relative to its boundary is impossible. Write $`C(V)`$ for this unique minimal rational support.

Let $`W_i`$ count distinct subcomplexes of kind $`i`$. Each copy counts once, even in case 2. Write $`f`$ for the number of faces and put

```math
  \alpha(c)=\sum_R\frac{c^{f(R)}}{|\operatorname{Aut}R|},
   \qquad
  \tau_i(c)=\sum_{V\text{ of kind }i}\frac{c^{f(V)}}{|\operatorname{Aut}V|}.
                                                                    \tag{5}
```

All sums of this form are over isomorphism types. Convergence follows from [W, Lemma 3], since these are pure edge-connected complexes with bounded topology and branching.

There is also a marked formula. Let $`\varepsilon(c)`$ be the sum for $`\alpha`$ with each term multiplied by the number of essential three-cycles in the plane, and put

```math
       d(c)=c\sum_{j\ge0}\frac{6(4j+1)!}{j!(3j+3)!}c^{2j}.
```

The coefficients count discs with fixed ordered triangular boundary, by [W, §6]. Then

```math
       \tau_1(c)=\varepsilon(c)d(c),\qquad
       \tau_2(c)=\tfrac12\alpha'(c)(d(c)^2-c^2).                     \tag{6}
```

For the first equality use the unique plane and the distinguished triangle. For the second, put the original triangular face back on the Möbius band. Planes with a marked face and its weight removed give $`\alpha'`$. Insert two ordered discs into the aperture, excluding two one-face discs, then forget their order. These are exact inverse-automorphism weights by orbit-stabilizer: for a representative with a marked aperture, order its three vertices once to label the disc choices. The aperture stabilizer acts on these choices, and an automorphism of a disc fixing its boundary pointwise is trivial by propagation. The order-two interchange in the second construction works even for two isomorphic discs.

For (1), a plane has $`e=3(v-1)`$ and $`f=2(v-1)`$, where $`v,e`$ count vertices and edges. Thus $`v\ge6`$. With six vertices the graph is complete. The link of one vertex is a five-cycle; the five remaining triangles must each use exactly one cycle edge, since each uses at least one. Each is therefore forced: take that edge and the unique vertex of the five-cycle adjacent to neither endpoint. Conversely these triangles and the cone on the five-cycle give the surface: every other link is also a five-cycle, and the Euler characteristic is one. There are $`5!/10=12`$ copies on six fixed labels. Each of the ten nonfacial three-cycles is essential because a disc with interior vertices would separate them from the vertices of the complementary band, which has at least one vertex off the boundary. Now $`d(c)=c+c^3+O(c^5)`$ and (6) gives (1).

## 3. The only losses of positive excess

Write $`\mu(P)=v(P)-f(P)/2`$, allowing nonpure intersections and including all shared vertices. A plane has $`\mu=1`$, a disc with three boundary edges has $`\mu=5/2`$, and a union from §2 has $`\mu=1/2`$. We will use the following elementary bound.

**Omission bound.** Let $`P`$ be a triangulated closed connected surface, or a disc with triangular boundary. If $`I`$ contains some but not all faces of $`P`$, and in the disc case contains the boundary, then

```math
                       \mu(I)\ge\mu(P)+1/2                         \tag{7}
```

for $`I\subset P`$. The disc assertion also allows $`I`$ to have no faces. In the closed case equality means the omitted faces form one embedded disc of boundary length three meeting $`I`$ exactly in the boundary.

In fact split vertex fans of the omitted triangles to obtain surfaces with boundary. Each component has at least three boundary edges in total, since every boundary walk uses distinct edges in a simple graph. Each contributes at most $`\chi_i-b_i/2\le-1/2`$ to the number of missing vertices minus half the missing face count, where $`b_i`$ is its boundary length. Every missing vertex accounts for at least one interior vertex. In the equality case there is just one disc with three boundary edges, forming a simple triangle. All its interior vertices must be missing and distinct, and there are no other edges on the boundary vertices. This proves the assertion including the condition on intersection.

A **hit** is a pair of a plane $`R`$ and a support-minimal rational 2-cycle $`C`$ sharing at least one face; we regard $`C`$ as an unlabelled support within the complex, not a choice of coefficients. We restrict hits to $`\mu(C)\ge0`$. Its support is edge-connected with all degrees at least two, and $`b_2(C;\mathbb Q)=1`$. Thus

```math
 \chi(C)\le2,\qquad 0\le\mu(C)=\chi(C)-\tfrac12\sum_e(\deg_C(e)-2).
```

The sum, called branching excess, is at most four. It cannot equal one: the odd-degree edges support a mod-two 1-cycle.

**Lemma 3.** For any hit either $`\mu(R\cup C)\le0`$, or $`R\cup C`$ is a union $`V`$ of §2 with $`C=C(V)`$. In the latter case $`\mu(R\cup C)=1/2`$.

**Proof.** First suppose $`R\subset C`$. A nonzero rational 2-cycle of full support on $`C`$, restricted to the plane faces, has nonzero boundary since the plane is nonorientable. Its boundary is supported on branching edges, at least three of them. Thus $`\mu(C)\le1/2`$. In case of equality the branching edges are exactly a triangle, each of degree three, and the complementary faces have boundary there. Indeed there is one outside incidence on each such edge, all other edges of outside faces being two-sided and outside the plane. Each strong component of these faces must meet the triangle by edge connectivity. Its mod-two boundary is a nonempty cycle there, so uses all three edges; there is just one component. Split its vertex fans. This gives a connected surface with boundary length three, of excess at most $`1+3/2=5/2`$. But its unsplit image has

```math
       \mu(C)-\mu(R)+v(\text{intersection with }R)\ \ge\ 5/2 .
```

Consequently there was no splitting, no extra common vertex, and this surface is a disc. The attaching cycle must be essential since otherwise the sphere alone supports the rational cycle, contradicting minimality.

Suppose $`R\not\subset C`$, and write $`I=R\cap C`$. Then $`m=\mu(I)\ge3/2`$ by (7). If $`\mu(C)=2`$, all edges are two-sided and fan splitting yields a sphere with no splitting needed. Since it cannot lie in the plane, (7) in the sphere gives $`m\ge5/2`$. Positive excess of the union requires equality. The sphere is then a disc in the plane completed by a disc meeting the plane exactly in its triangular boundary. This is case 2 of §2.

In all remaining cases $`\mu(C)\le1`$. Positive excess requires $`\mu(C)=1,\ m=3/2`$; hence $`I`$ is a Möbius band with triangular boundary by (7) in the plane. Here $`C`$ has either no branching or a single degree-four edge. On restricting its rational cycle to $`I`$, the boundary can use only the triangular boundary and possibly that one extra edge. A 1-cycle on this graph cannot use the extra edge, since the graph is simple. This would orient the Möbius band consistently over the rationals relative to its boundary, impossible. $`\square`$

We need two further observations. First, for every proper subcomplex $`I`$ of a union $`V=R\cup D`$ of §2 containing a face,

```math
                              \mu(I)\ge1 .                           \tag{8}
```

If $`I`$ contains $`R`$, apply (7) to $`I\cap D`$ and subtract the three common vertices. Otherwise, if it contains a face of $`R`$, we start at $`3/2`$ or more on $`R`$; the disc adds at worst $`-1/2`$. Indeed with $`j`$ selected interior vertices, at most $`2j+1`$ disc faces can be selected by planarity with the three boundary vertices added. If $`I`$ contains no plane face, the same bound with the vertices actually used gives $`\mu(I)\ge5/2`$: a plane graph on $`v'\ge3`$ vertices has at most $`2v'-5`$ bounded triangular faces. The ambient disc is drawn with the boundary outside the interiors of all selected triangles.

Second, distinct unions cannot contain one another. Any plane in the smaller is one of the one or two listed planes in the larger. For such a plane, the complementary face set in the larger is a disc with exactly three boundary edges on the plane. The new disc in the smaller is made of complementary faces, has boundary on the plane and therefore uses the entire complementary disc by propagation across its internal edges. In particular, distinct unions containing the same plane have intersection of excess at least one, so their union has excess at most zero.

## 4. From geometric planes to group classes

Use the moving setup of [I, §§1–2], shrinking the absolute $`a`$ below whenever needed. Thus $`F=\lceil n^{100a}\rceil,\ u=\log n,\ \gamma=n^{-a}/20`$, and all statements work at once for every subcomplex on the high-probability event of [I]. In applying them we use connected complexes with the full graph. A sheet has all edges of degree two, is edge-connected and has Euler characteristic zero; for the topological test use sheets of size at most $`n^{200a}`$. Call a binary circuit short at $`6u/\gamma`$ faces as in [I].

Up to an event of probability tending to zero, all planes and all unions of §2 have at most $`n^{2a}`$ faces. This follows from [W, Lemma 3], using the number of placements at most $`n^v`$ and

```math
        (c\sqrt\Gamma)^f\le\exp(-n^{-a}f/2).                         \tag{9}
```

The bound applies to larger sizes with no cutoff; the corresponding expected tail is smaller than every negative power of $`n`$. The same holds for all sheets, and in particular a bounded simplicial surface type cannot escape into a large-size tail.

In any such complex perform the deletions to form $`J_0`$ as in [I, §2]. By [I, (6)] all surviving embedded planes represent distinct nontrivial classes. Indeed each is a small binary circuit, hence short by [I, (2)]. All remaining classes are counted by the projective-normalized sheets or the projective cores with a degree-four edge. Both types have $`\mu=0`$, with bounded Euler characteristic and branching excess. Write $`E`$ for the number of all these possible extra supports in the original complex, counting strong complexes of bounded size as above of either type, without requiring survival.

Let $`D_0`$ count planes lost by at least one deletion. Let $`Q`$ count hits with $`\mu(R\cup C)\le0,\ f(C)\le2F`$. Write $`P`$ for the number of unordered pairs of distinct unions of §2 containing a common plane. Deterministically on this event,

```math
 \begin{split}
 W_1+W_2-P &\le D_0\le W_1+W_2+Q,\\
 W_1-P &\le K\le W_1+2Q+2P,\qquad
 0\le X-B\le E,\qquad
 D_0-E\le K+M\le D_0 .                                             \tag{10}
 \end{split}
```

Here are the details. Every union $`V`$ forces at least one of its planes to be lost. In case 1 the plane is killed, hence cannot survive, regardless of which face in the union was removed. In case 2 the rational cycle on $`C(V)`$ cannot remain, by [I, (3)]: it has fewer than $`2F`$ faces and cannot be entirely on sheets. Indeed a nonempty cycle supported on sheets must include a whole sheet by propagation and disjointness, and a minimal such support would be a sheet, whereas $`C(V)`$ is not. Every face of this support belongs to one of the listed planes. Charging one lost plane per union proves the first lower bound, allowing for collisions. Unions of the first kind give the lower bound on $`K`$ directly.

Conversely, for every lost plane take its first deleted face and the absolute minimal rational support responsible, still present immediately before deletion by [S, Lemma 4]. It gives a hit as in Lemma 3 by [I, (2)]. Charge it either to a hit counted by $`Q`$ or to the resulting union $`V`$. A given union is charged at most once: in case 2 the deleted face belongs to exactly one of its two discs, hence just one of its planes, and the rational support cannot be used again. This proves the upper bound for $`D_0`$. Every killed plane was lost. A killed plane charged to case 2 forces the other plane of that union to be killed and lost as well; the latter is charged either to a bad hit or to a different union sharing that plane. The number of unions sharing a plane with any other is at most $`2P`$. For the other case-2 charges of killed planes the second plane must be assigned a bad hit, and these second planes are distinct. This yields the stated bound on $`K`$. Finally the surviving plane classes alone number $`Z-D_0`$, and $`Z-D_0\le B\le X\le Z-D_0+E`$. This proves (10).

## 5. Estimates and a joint Gaussian law

We spell out the overlap estimates. A strong complex here means a pure edge-connected one. Single shapes used above are strong, without degree-one edges and of bounded branching and bounded Euler characteristic. By [W, Lemma 3] their numbers at size $`f`$ are at most

```math
                         \Gamma^{f/2}(f+2)^{O(1)} .
```

For two such shapes $`A',B'`$ sharing a face write $`m=\mu(A'\cap B')`$. In the comparisons below at least one shape is a plane, a union from §2 or a sheet. For $`m\ge0`$ the same estimate for their union of size $`f`$, with the two face sets marked in order, is

```math
                        \Gamma^{f/2}(f+2)^{O(1+m)} .               \tag{11}
```

To see this, as in [W, Lemma 4], the intersection graph has $`e\le3v+O(1)`$. For a plane this follows from the surface Euler bound; in a sheet split at most two vertex fans, in the sense of adding at most two new vertices, and use the same estimate on the normalization. In a union apply it separately on the plane and disc sides, which share only three vertices. Thus $`-\chi(A'\cap B')\le2m+O(1)`$, so the union has $`\chi\le 2m+O(1)`$. Its excess equals $`\mu(A')+\mu(B')-m`$, hence its branching plus the negative part of its Euler characteristic is $`O(1+m)`$. Apply [W, Lemma 3] and specify the edges of degree different from two in the union and in each constituent, within the relevant edge sets. Removing their face adjacencies leaves $`O(1+m)`$ components, on which membership in each constituent is constant: the total number of incidences removed is $`O(1+m)`$. This proves (11).

For pairs with total size at most $`4F`$ and fixed $`m`$, their expected number is at most

```math
       n^{\mu(A')+\mu(B')-m+(1+m)/100},                             \tag{12}
```

for fixed excesses. Indeed use (11) and $`n^{v}p^f`$; all polynomial factors, including summing over sizes, are absorbed by choosing $`a`$ sufficiently small. This same convention applies to single shapes, with loss $`1/100`$. When $`c`$ stays below a fixed $`c'<c_*`$, the loss at any bounded $`m`$ may instead be removed at a cost $`O_{c',m}(1)`$, using the convergent sum over $`f`$. For $`m`$ large, sum (12) in half-integer steps. When $`c\to0`$, in any bounded-$`m`$ estimate with minimum face count $`f_0`$, one can also retain $`O(c^{f_0})`$ by comparison with a fixed $`c'`$.

Here is the full table for **distinct** copies sharing a face. In the first three rows the copies are of arbitrary sizes within the cutoff. The last entry uses [W, Lemma 4].

```math
\begin{array}{c|c|c}
   \text{pair} & \text{lower bound for }m &
                        \text{upper bound for union excess}\\ \hline
   R,R' & 3/2 & 1/2\\
   R,V  & 1   & 1/2\\
   V,V' & 1   & 0\\
   R,\text{sheet} &1&0\\
   V,\text{sheet} &1/2&0\\
   \text{sheet},\text{sheet} &1/2&-1/2
\end{array}                                                        \tag{13}
```

In fact (7) applies to distinct planes (no one contains another) and (8) to distinct unions. A plane itself has excess one, and a whole union has excess $`1/2`$, so the weak mixed bounds also cover containment.

For $`Q`$ use Lemma 3 with $`\mu(C)\in\{0,1/2,1,3/2,2\}`$: the bad-hit condition forces $`m\ge1+\mu(C)`$. For $`P`$ use (13). For $`E`$ use the single-shape estimate. More precisely, on the high-probability size event in §4 we may truncate all counts at $`2F`$, including the individual supports in hits, without changing (10). Thus

```math
           Q+P+E=O_{\mathbb P}(n^{1/20}),
```

using the bounds $`O(n^{4/100})`$ on the truncated expectations. At fixed $`c`$ this improves to $`O_{\mathbb P}(1)`$, and if $`c\to0`$ it improves to zero with high probability, by the bounded-$`m`$ observation and (12) for $`m>10`$. In all cases the same estimates control

```math
      |X-Z+W_1+W_2|+|K-W_1|+|M-W_2|+|X-B|                          \tag{14}
```

by (10).

For completeness we give the probability argument including the sheet statistic. For each isomorphism type $`S'`$ of sheet, let $`N_{S'}`$ be its number of copies, without a cutoff, and put

```math
             \kappa_{S'}=c^{f(S')}/|\operatorname{Aut} S'|.
```

For arbitrary deterministic real phases $`\theta_{S'}`$, even varying with $`n`$, and fixed $`s_0,s_1,s_2`$, the characteristic function of the vector in (2) at $`s=(s_0,s_1,s_2)`$, with the extra factor
$`\exp(i\sum_{S'}\theta_{S'}N_{S'})`$ **inside** the expectation, equals

```math
       \exp(-\|s\|^2/2)
       \exp\left(\sum_{S'}\kappa_{S'}(e^{i\theta_{S'}}-1)\right)+o(1).
                                                                    \tag{15}
```

In particular this includes asymptotic independence from any fixed finite sublist of the Poisson sheet counts at fixed $`c`$.

We use the following simple estimate. For a finite family of indicators $`I_j`$ of means $`q_j`$, give each an adjacency neighbourhood containing itself so that $`I_j`$ is independent of the whole family outside its neighbourhood. For real amplitudes $`|b_j|\le\pi`$, the characteristic function of $`\sum_j b_j I_j`$ at one differs from the independent Poisson expression $`\exp\sum_j q_j(e^{ib_j}-1)`$ by at most

```math
 \sum_j\sum_{l\sim j}|b_jb_l|\big(q_jq_l+
                                  {\bf1}_{j\ne l}\mathbb E I_j I_l\big).
                                                                    \tag{16}
```

Indeed differentiate the characteristic function at $`0\le t\le1`$. In the $`I_j`$ term factor off $`e^{itb_j}`$, omit all its other neighbours, use independence, then restore all neighbours in the remaining exponential. The errors sum to at most $`t`$ times (16), using $`|e^{ix}-1|\le|x|`$. The approximate differential equation has coefficient $`i\sum_j b_jq_j e^{itb_j}`$ with nonpositive real part throughout the interval. Its propagator thus has modulus at most one. Integrating proves (16).

Apply this to copies of planes, the two kinds of unions and sheets of size at most $`n^{2a}`$, with adjacency by a common face. Take amplitudes $`s_0/\sqrt A,\ s_i/\sqrt{U_i}`$ for planes and unions, respectively, and reduce the sheet phases to $`[-\pi,\pi]`$. For $`c`$ bounded below the first three amplitudes are $`O(n^{-1/2}), O(n^{-1/4}), O(n^{-1/4})`$. The product $`q_jq_l`$ for distinct neighbours is no larger than their joint probability. By (12)–(13) the off-diagonal contributions vanish: even the plane-union pairs cost $`O(n^{1/2+3/100}n^{-3/4})`$, and sheet-sheet pairs cost $`O(n^{-1/2+2/100})`$. Diagonal terms use $`\max q_j\le p`$ and the single-shape bounds.

The single-shape series without powers of $`n`$ are $`O(n^{1/100})`$ by truncation and (9). Their means use $` (n)_v/n^v=1+O(n^{-1+4a})`$ in the truncated range. Hence replacing actual means by $`A,U_1,U_2`$ costs $`o(1)`$ in the corresponding centred and scaled expressions, and the total absolute error in the sheet means is $`o(1)`$. The omitted tails of the means and series are negligible by (9). Taylor expansion of the three centred Poisson terms in (16) now gives (15) with $`Z,W_1,W_2`$ centred at $`A,U_1,U_2`$, respectively. To obtain exactly (15) use (14) and

```math
         (W_i-U_i)/\sqrt A=o_{\mathbb P}(1)
```

since $`U_i/A=O(n^{-1/2+1/100})`$. This proves Theorem 1.

## 6. The growing process

For any $`c=c(n)\to0`$, sample the process up to $`p=c/\sqrt n`$. With high probability the structural event of §4 holds for **every** earlier complex, by [I]. The bad supports and pairs $`E,Q,P`$ are absent even at the last sample, by §5, so are absent at all earlier samples. The tail restrictions are likewise hereditary. Thus with high probability, throughout this initial interval,

```math
          X=B=Z-W_1-W_2,\qquad K=W_1,\qquad M=W_2 .                  \tag{17}
```

In particular the merger count is increasing there, even though this monotonicity should not be assumed for the full process.

Take $`p_0=t_0n^{-3/5},\ p_1=t_1n^{-6/11},\ p_2=t_2n^{-7/13}`$. The joint law of $`Z(p_0),W_1(p_1),W_2(p_2)`$ converges to three independent Poisson laws with respective means $`t_0^{10}/60,t_1^{11}/6,t_2^{13}/6`$. We verify this directly. By (1), (5), and the label factor $`(n)_v/n^v`$, only the minimal shapes of 10, 11 and 13 faces, respectively, are needed in expectation: at each indicated scale the expected number of larger ones tends to zero. Use (16) on these minimal copies with bounded phases reduced modulo $`2\pi`$. Copy indicators at different times are still independent off common faces. For joint probabilities involving a plane and another copy, first expose the required ten plane faces by time $`p_0`$, then require all remaining faces by the largest of the three times. The first step supplies the factor $`(p_0\sqrt n)^{10}=O(n^{-1})`$ beyond the ordinary $`n^{-f/2}`$ cost of the union. By (13) its expected pair count is $`O(n^{-1/2})`$ or smaller. For distinct unions use the common largest time and union excess at most zero; their joint count is $`o(1)`$ since the largest time multiplied by $`\sqrt n`$ tends to zero. The product of individual probabilities is bounded by the joint probability also for different times, by independence of the underlying uniform variables across faces and the nested tests on a shared face. The diagonal term tends to zero by the vanishing individual probabilities and bounded totals. This proves the joint law.

Finally, up to $`p_0`$ the expected numbers of both kinds of unions tend to zero by (1). Thus throughout that interval $`X=Z`$ with high probability. Use (17) up to $`\max_i p_i`$ for $`K`$ and $`M`$. The joint event in (4) now agrees up to probability $`o(1)`$ with all three Poisson-count inputs being zero. This proves Theorem 2.
