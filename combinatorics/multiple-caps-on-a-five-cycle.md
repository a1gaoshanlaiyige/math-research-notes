# Multiple caps on a five-cycle
## An explicit compound Poisson parameter and the joint price vector

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**中文导读。** 在实射影平面上沿一条本质五边形再贴一张盘，最后删掉平面上的一个三角形。现在只看剩下的面，不告诉你删的是哪一面。有时有很多种补法；若把每个补法看成独立出现的事件，就会算错概率。本文把全部歧义放进一个十边形：补法恰为两指定角点间的二步内路。路数至少为二时，每多一种补法，生成函数就乘同一个因子。不同补法所需的最少用面次数严格有序，相邻差还具有独立同分布的精确描述。由此可以消去五条分支边临界律中的无穷同构类求和。

## 1. An unmarked problem

Let $`P`$ be a simplicial triangulation of the real projective plane, and $`D`$ a simplicially triangulated five-gon meeting $`P`$ in exactly its rim, a simple essential cycle of length five. Both pieces may have chords of the rim, but the same chord cannot occur in both. Fix a face $`T`$ of $`P`$. Retain the triangles

```math
                        X=(P\setminus\{T\})\cup D .
```

Call such an unmarked face set a **support**. A **cap** of $`X`$ is any triple that can be the omitted $`T`$ in such a presentation. Write $`m(X)`$ for their number. Here and below all complexes have distinct vertex names before names are forgotten.

Write $`K=|X|`$, and set $`\mu(X)=v(X)-K/2`$ where $`v(X)`$ counts vertices used by the triangles. Every support has $`\mu=0`$. It is **primitive** if every nonempty proper sublist has positive $`\mu`$. For $`m\ge1`$, put

```math
 \Lambda_m=\sum_{\substack{[X]\ \mathrm{primitive}\\m(X)=m}}
            \frac{c^{K}}{|\operatorname{Aut}X|},\qquad
 \Lambda=\sum_{m\ge1}\Lambda_m,\qquad M=\sum_{m\ge1}m\Lambda_m .
```

All automorphisms here act on the vertex set and preserve the face list. Our notation for $`\Lambda,M`$ is that of [Two uses suffice, (2)][TR]. We first solve this enumeration independently of the probability theorem there.

Use the parameters

```math
 \rho=27/256,\quad z=c^2=\frac{v}{(1+v)^4},\quad v(0)=0,\quad
 y=(1-v)(1+v)^2,\quad \eta=\frac{y-1}{y},\quad H=(1+v)^3 .
 \tag{1}
```

Take $`0<c\le c_*=\sqrt\rho`$; thus $`0<v\le1/3`$. These are also formal series identities. Let $`B,J`$ be the degree-thirteen polynomials with coefficient lists in increasing powers

```math
 \begin{split}
 B:\ &(96,5086,9904,-47220,-19904,88180,2274,-63505,\\
     &\qquad 11712,17721,-4068,-2330,390,120),\\
 J:\ &(4,140,328,-1922,-2828,5376,7140,-1929,\\
     &\qquad -3795,318,970,33,-107,-16).
 \end{split}
```

**Theorem 1.** The full mass with a distinguished cap, without requiring primitivity, is $`HM`$. For primitives put $`C=v^6J(v)/(2(1-v)^3(1+v)^4)`$. Then

```math
 \boxed{\quad
 M=\frac{v^7B(v)}{2(1-v)^2},\qquad
 \Lambda=M-Cy(y-1),\qquad
 \Lambda_m=C\eta^{m-1}\quad(m\ge2).\quad}                              \tag{2}
```

In particular $`\Lambda_1=M-C(y^2-1)`$. All the displayed series converge at $`c_*`$, where

```math
 \eta_*=\frac5{32},\quad C_*=\frac{573067}{68024448},\quad
 M_*=\frac{82155941}{129140163},\quad
 \Lambda_*=\frac{983005957}{1549681956},\quad
 (HM)_*=\frac{5257980224}{3486784401}.                                 \tag{3}
```

The first possible size is $`K=14`$; there the one-cap and two-cap masses are 44 and 2, and the cap-marked mass is 48, as coefficients of $`c^{14}`$. For every $`m\ge2`$ the smallest $`K`$ is $`2m+10`$, with mass 2.

In particular, if $`X`$ is drawn with weights $`c^K/|\operatorname{Aut}X|`$ among primitives conditional on at least two caps, then $`m(X)-2`$ has the geometric law with probabilities $`(1-\eta)\eta^j`$ for $`j\ge0`$.

## 2. First count a marked cap

The marked pair $`(X,T)`$ recovers its presentation. Adjoin $`T`$; the five edges of degree three are exactly the rim. Cut along them, i.e. glue triangles only along ordinary degree-two edges and separate local fans at vertices. The result is a pair of discs with boundary lengths ten and five: cutting the plane along an essential simple cycle gives the decagon, and the other component is $`D`$. Boundary positions five apart in the decagon are identified. In particular, even if the unmarked support admits several caps, each specified cap determines $`D`$.

Order the rim of the decagon, with labels $`0123401234`$. This induces an order $`01234`$ on the five-gon. There are 20 orders before quotient by symmetries; an automorphism fixing an order fixes both triangulated discs pointwise by face propagation. Thus we use ordinary ordered polygon counts and divide by 20. The passage to simplicial gluing imposes exactly these tests:

* No physical chord has endpoints with the same label or with a pair of labels already joined on the boundary. Each other unordered pair of labels occurs as a chord at most once across the two discs.
* No interior vertex sees two positions with the same label.

Indeed these rules exclude loops and unintended coincidences of edges. Also two triangles cannot coalesce. For triangles using an interior vertex, this follows by the spoke test. Two all-rim triangles on the same labels would share every nonrim chord. There is at least one as a cycle of length five is triangle-free. With two shared chords the triangles coincide already before gluing; with just one the two remaining sides would give a two-step boundary arc between the same positions, unique on either rim. The tests also suffice at the seams because opposite pairing is the standard plane identification.

For a list of ordered polygons let a *normalized* weight count each interior vertex by $`z`$; restoring the face weight multiplies by $`c^{l-2}`$ per polygon of length $`l`$. Index by sets of physical chord types (unordered label pairs), and let $`P_I,Q_J`$ be the normalized weights of the decagon and pentagon with precisely those chord types. Use the tests above within each polygon separately. To allow distinct weights $`a,b`$ for the required plane and added-disc faces respectively, set

```math
 A(a,b)=\frac{a^7 b^3}{20}
  \sum_{I\cap J=\varnothing}
    \left[(8+2z\partial_z)P_I(z)\right]_{z=a^2} Q_J(b^2).
 \tag{4}
```

The derivative marks the omitted face and the minimum plane exponent is reduced by one for that face. Thus this counts all marked supports with weight $`a^{K-|D|}b^{|D|}`$.

Here are details stripping off extra faces, also proving the reduction used in [TR, Lemma 6][TR]. In a nonempty set $`S`$ of plane faces missing at least $`T`$ the mod-two boundary is nonzero and has at least three edges. The lifted graph in the sphere is simple, so downstairs $`e\le3v-3`$. Hence $`3|S|\le2e-3`$ and $`\mu(S)\ge3/2`$. Equality requires a maximal planar lift. Its faces not used are exactly two triangles exchanged by the deck map (no invariant triangle can have a fixed-point-free involution). Each projects injectively on its closure as antipodal vertices are not joined. Thus the missing plane region is a single triangular disc $`\Delta`$ containing $`T`$. For a subset $`J'`$ of the added disc using $`i'`$ interior vertices, if $`J'\ne D`$, add the full five-sided rim and its exterior cone with five faces. The same boundary inequality on the sphere gives $`|J'|+5\le2(i'+6)-5`$. Thus $`i'-|J'|/2\ge-1`$, with equality in the weaker bound $`-3/2`$ only for the full disc. A nonempty subset of $`D`$ alone has positive level directly by planarity.

It follows that all nonempty face subsets of $`X`$ have nonnegative level. Those at zero are exactly $`D`$ together with the plane complement of a triangular disc $`\Delta`$ as above with no rim vertex in its interior. A rim edge cannot be lost either, by simplicity on the three surviving corners. Conversely these sets have level zero. Every one contains $`D`$, so their intersection is the unique primitive subset, by submodularity of the number of vertices used. Collapsing the missing disc to one triangular face yields the primitive with a designated cap. There is no second triangle on the same three names, since the two sides in the plane would form a sphere, and the common seam graph has no triangle.

The inverse operation inserts any ordered triangular disc with fresh interior vertices, designating one of its faces as the new hole. The same equality characterization shows that the old primitive is recovered: it is still present and contained in every minimal equality set by intersection and primitivity. The inserted disc with $`d`$ interior vertices contributes $`2d`$ new required plane faces and $`2d+1`$ choices of the hole. The ordered triangle series is $`y`$ by [Cyclic rim, §2][R]. Since $`y+2z y'=H`$, the resulting marked primitive series is

```math
             M(a,b)=A(a,b)/H(a^2),\qquad M=M(c,c),                  \tag{5}
```

where $`H`$ here is evaluated as a function of $`z`$. The operation respects inverse symmetry weights: on a fixed new name set of size $`d`$ each ordered filling has $`d!`$ labellings. In particular it is not necessary to divide a weight by a guessed number of possible original holes.

## 3. All possible caps on the same triangles

In a presentation let $`r`$ be the number of sides of $`T`$ on the seam. Then $`0\le r\le2`$, and $`X`$ has $`3-r`$ edges of degree one and $`5-r`$ edges of degree three. Every possible cap must contain every degree-one edge. Thus two or three such edges determine a unique cap.

If $`r=2`$, primitivity is automatic. A disc $`\Delta`$ in §2 would have to keep all three vertices of $`T`$ on its boundary because they are seam vertices. This forces that boundary to be exactly $`\partial T`$; the other side is not a disc.

Order the endpoints $`x,y`$ of the unique degree-one edge. The degree-three edges form a path $`x,w,z',y`$. In the following rim words write $`z'`$ as the letter $`\mathtt z`$, not the series variable. A cap has the form $`xay`$, and the seam is $`xayz'w`$ in that cyclic order.

**Lemma 2.** With the degree-one edge ordered, the unmarked support cuts canonically to **one** triangulated disc $`W`$ with the following ordered boundary positions:

```math
 \begin{array}{c|cccccccccc}
     &0&1&2&3&4&5&6&7&8&9\\ \hline
     &x&y&\mathtt z&w&x&w&\mathtt z&y&\mathtt z&w .
 \end{array}                                                        \tag{6}
```

Its caps are in bijection with the common interior neighbours of positions 4 and 7.

To see this, start with any cap. In the plane decagon remove the ear $`xay`$ at the first occurrence of the three letters, leaving the nine-gon

```math
             x_0\,y_1\,z'_2\,w_3\,x_4\,a\,y_7\,z'_8\,w_9.
```

The other two seam edges that ceased to branch, $`x_4a`$ and $`ay_7`$, join this nine-gon to the pentagon along a two-edge arc. They yield exactly (6), with $`a`$ interior. There is no extra identified edge, since the joint arc sees only those two sides and the pentagon cannot contain $`xy`$. Cutting $`X`$ along its degree-three edges, taking local fans as before, therefore recovers this disc independently of the cap. Its boundary order is fixed by $`x_0y_1`$. Only the labels of the boundary positions repeat.

The restrictions on $`W`$ are precisely the within-polygon tests of §2, and the existence of at least one such common interior neighbour. Indeed any chord must be of type $`xz'`$ or $`yw`$, each used at most once. Conversely take a common interior neighbour $`a`$. Cutting along $`x_4,a,y_7`$ separates off a pentagon on the side through positions 5 and 6. Insert the missing ear on the side $`x_0y_1`$ of the other piece, using the name $`a`$ again. The ear is new: $`a`$ cannot also see $`x_0`$ or $`y_1`$. The resulting decagon has the required opposite pairing. To check the tests of §2, the only new repeated label in the decagon is $`a`$: the ear copy sees exactly $`x_0,y_1`$, and the other copy has its only $`x,y`$ incidences at 4 and 7. The two pieces have disjoint remaining interiors, and the old prohibition of repeated chord types still holds. Even the label pair $`xy`$, now a possible chord type, is used only once. This proves sufficiency and the lemma.

The paths of Lemma 2 are ordered from the short arc $`4,5,6,7`$ to the long arc, because they are disjoint except at their endpoints. Suppose $`m\ge2`$. The first and last have distinct middle vertices $`p,q`$. The ends after cutting along all paths have words

```math
      U=\mathtt{xwzyp},\qquad V=\mathtt{xyzwxqyzw}.                  \tag{7}
```

These are a five-gon and a nine-gon. Apply the usual chord and spoke tests, **forbid** any $`xy`$ chord, and forbid a common interior neighbour of positions $`(0,3)`$ in $`U`$, respectively $`(4,6)`$ in $`V`$, numbering from zero. Chord types may not repeat across ends; $`p,q`$ are different symbols. These rules are needed even though the $`x,y`$ positions in question are joined by paths of length two. In particular a chord from $`q`$ to a second occurrence of a neighbour label must not duplicate any existing edge.

Between successive paths is a quadrilateral with no $`xy`$ edge or further common interior neighbour of its $`x,y`$ corners. Its series in face weight is exactly $`\eta`$, by [R, §2][R]: discarding $`xy`$ gives the nonempty sequence with sum $`y-1`$. The quadrilaterals and two ends may be assembled freely subject only to the tests just stated. In particular the shared middle vertices on consecutive paths can be joined by the other diagonal of their quadrilateral; no other region can supply this edge. Conversely separation at all paths recovers every piece, as no middle vertex inside a quadrilateral or end can supply an omitted path. Both orders of the degree-one edge give the same direction of the path stack from short arc to long.

Using $`U_I,V_J`$ for the normalized end weights, set

```math
      C(a,b)=\frac{a^7b^3}{2}
                 \sum_{I\cap J=\varnothing} U_I(b^2)V_J(a^2),
                        \qquad C=C(c,c).                            \tag{8}
```

The factor $`1/2`$ forgets the order of the leaf edge, not a choice of cap. Indeed fixing the two endpoints in order fixes the entire disc. Now $`\Lambda_m=C\eta^{m-1}`$ for $`m\ge2`$. Summation gives

```math
       \sum_{m\ge2}(m-1)\Lambda_m=C\,\eta/(1-\eta)^2=Cy(y-1),
```

as required for (2). The same computation with $`m`$ in place of $`m-1`$ gives $`C(y^2-1)`$. The factorization uses **distinct** end vertices $`p,q`$; applying it to a single cap would be wrong.

## 4. Prices and the limiting law

For the cap at path $`i`$, write $`F_i`$ for the number of faces in the attached disc. If $`u,v_0`$ are the face counts at the two ends and $`h_1,\ldots,h_{m-1}`$ the counts in the successive quadrilaterals, then

```math
          K=u+v_0+\sum h_j,\qquad F_i=u+\sum_{j<i} h_j .
                                                                    \tag{9}
```

In particular all the $`F_i`$ on a multiple-cap support are **different**. By [TR, Theorem 1][TR], on this face list the minimum price in total face uses is $`K+F_i`$ for that cap, whereas the minimum number of distinct faces is always $`K`$. The first assertion requires the sharpness part of that theorem; (9) itself is purely geometric.

**Theorem 3.** Under the weighted law in Theorem 1, conditional on any $`m\ge2`$, the vector $`(v_0,u)`$ has joint generating function $`C(cr,cs)/C(c,c)`$ in $`(r,s)`$, independent of the successive price gaps $`F_{i+1}-F_i`$. The gaps are independent with common generating function $`\eta(ct)/\eta(c)`$ in $`t`$, writing $`\eta(c)`$ for the face series $`\eta`$ at $`z=c^2`$. For the single-cap part, the unnormalized weight in $`a^{K-F_1}b^{F_1}`$ is

```math
 M(a,b)-C(a,b)
       \left(\frac1{(1-\eta(a))(1-\eta(b))}-1\right).                 \tag{10}
```

Indeed, placing one mark in a stack amounts to choosing arbitrary numbers of slots before and after the mark, not both zero. The earlier slots contribute to the added disc, and the later slots to the plane. Equations (8)–(9) give the rest.

For clarity about the probabilistic application, take the independent uniform birth process on triples at $`p=c_n/\sqrt n`$, or the corresponding fixed-size process, with $`c_n\to c>0`$ in the subcritical range $`c_n\le c_*(1-n^{-\alpha})`$ for a sufficiently small absolute $`\alpha>0`$ as in [TR]. At unlimited price $`Z_n`$ counts triangular circuits newly fillable by allowing five instead of four branch edges in the capped image. Set $`G=t\exp((1-1/H)(G-1))`$, $`0\le t\le1`$, the generating function of the total population including one ancestor. Substituting into [TR, Theorem 3][TR] gives

```math
 \lim_n \mathbb E[t^{Z_n}]
 =\exp\left((M-C(y^2-1))G+\frac{C\eta G^2}{1-\eta G}-\Lambda\right).
 \tag{11}
```

Thus at $`c=c_*`$ in this limit the probability of any gain is
$`1-\exp(-983005957/1549681956)`$, while the limiting mean is
$`5257980224/3486784401`$. This substitution removes all sums over unlabelled complexes; it does not assert the probabilistic comparison at the exact finite-$`n`$ time $`c_n=c_*`$.

## 5. Ordered polygons: the computation

Here are recursions and a finite integer certificate for the two polynomials. Besides supplying the constants, they evaluate (4) and (8) with separate variables.

Given a rim word, first enumerate sets of noncrossing *physical* chords obeying the tests. Cut along them. No physical chord remains in a cell, and an interior vertex belongs to exactly one cell. Consequently for each such chord set we multiply the cell weights; then we add within each chord type set. This works with normalized weights, as the sum of $`l-2`$ is unchanged by a cut. The only extra restriction in (7) is the designated forbidden pair of positions, which is tested in any cell containing both. Call two positions compatible if their letters are different and they are not that pair.

For completeness we specify the generalized form of the dissection in [R, (8)–(9)][R]. Put $`R_0=zy`$ and compute

```math
 R_i=\frac{(1+R_0)R_{i-1}-z\mathbf1_{i\le2}
          -\sum_{j=1}^{i-1}R_jR_{i-j}
          -\sum_{j=0}^{i-1}R_jR_{i-1-j}}{R_0}
                         \qquad(i\ge1).                             \tag{12}
```

Here $`R_i=z[t^i]F(1+t)`$ in [R, (8)][R]. On an ordered cell of size $`l`$ draw a virtual polygon for each hub, an interior vertex adjacent to at least two terminals (rim vertices of the cell). A two-terminal hub contributes just a side; a hub with more terminals occupies the polygon of **all** of them, not a triangulation of that polygon. Side multiplicities are suppressed. As in [R], the virtual sides cannot cross by the spoke paths. Each hub polygon of size at least three is an entire cell of the virtual dissection: the hub separates the disc into sectors, and a second hub must see only one of the intervening closed intervals. Thus every occupied cell has a pairwise compatible terminal set. Every virtual side must itself be compatible.

Here is the precise weight rule. For at least one interior vertex, the outer rim contributes $`(cy)^l`$ from the incident triangles and the stacks along the rim sides. A virtual diagonal contributes $`y`$, or $`y-1`$ when both incident cells are occupied, by summing the repeated two-step paths as in §3. Each occupied cell contributes 1. A free $`j`$-cell has a distinct incident hub on each side; insert arbitrary runs of vertices adjacent to just the one terminal in each gap, and triangulate the remaining polygon. With $`D_s`$ the unrestricted ordered $`s`$-gon face series the sum, including the fans, is

```math
        \sum_{s\ge j}\binom{s-1}{j-1}c^sD_s=R_{j-1}.
```

All gluings are reversible. In particular two possible filling regions cannot contain the same two distinct hubs on their boundaries: arcs joining them through the regions would form a simple closed curve separating two spokes at one of the hubs, even though both spokes must reach the rim without crossing that curve. This excludes a duplicated edge between hubs; all new vertices are private. The extra compatibility condition tests exactly co-occurrence at a hub, and so creates no new interaction between regions.

Compute the two totals $`O,F_0`$ with the virtual root cell occupied or free, omitting the outer rim factors. They are zero if the first and last positions are incompatible. Choose any subsequence of $`j\ge3`$ positions including those two endpoints. For $`O`$ require them all pairwise compatible; for $`F_0`$ start with $`R_{j-1}`$. A gap of one step costs 1. For a longer gap evaluate the corresponding sublist including its endpoints and multiply by $`(y-1)O+y F_0`$ for an occupied parent and by $`y(O+F_0)`$ for a free parent. Sum over subsequences separately. Thus the normalized physical cell weight is

```math
              \mathbf1_{l=3}+z y^l (O+F_0),                         \tag{13}
```

where the indicator restores the disc with no interior vertex.

Here is a precision bound for checking (2), so the computation below establishes polynomial identities, not a numerical fit. Each $`R_i`$, $`i\ge1`$, is bounded at infinity and has poles only at $`1,-1`$, of orders at most $`2i-1,2`$ respectively. This follows from (12), since $`R_0=v(1-v)/(1+v)^2`$; at zero use the series interpretation. For the virtual dissection, $`\sum(j-2)=l-2`$ and there are at most $`l-2`$ cells and $`l-3`$ virtual diagonals. The factor $`zy^l`$ cancels all poles at $`-1`$ and reduces the bound at 1 to $`2l-6`$. Growth at infinity is at most order $`6(l-2)`$. These bounds also hold for a polygon after restoring all physical chords, by summing the bounds over physical cells.

The operator $`2z\partial_z=2v(1+v)(1-3v)^{-1}\partial_v`$ introduces no pole at $`1/3`$: every term before differentiation is built using $`z,y,R_0^{-1}`$, all regular there with vanishing first derivative. Thus $`M`$ multiplied by $`(1-v)^{19}(1+v)^{23}`$ is polynomial of degree at most 90: before multiplication growth is at most $`6(8+3)-18=48`$. Likewise $`C`$ multiplied by $`(1-v)^{16}(1+v)^{20}`$ has degree at most 81. The proposed right sides satisfy these same bounds. Equality through degree 90 in $`v`$ therefore suffices. For the four polygons in the order of (4), (8), the numbers of admissible physical chord sets are $`483,11,8,83`$; the numbers of distinct type sets are $`32,11,8,16`$.

## 6. Why the multiple-cap tail is lighter

Write $`[z^s]`$ with $`z=c^2`$. A useful difference between the two populations is

```math
 \begin{split}
 [z^s]\Lambda
    &\sim\frac{a_0}{2\sqrt\pi}\rho^{-s}s^{-3/2},\\
 [z^s]\Lambda_m
    &\sim\frac{3}{4\sqrt\pi}
          \eta_*^{m-1}\big(a_1+(m-1)C_*a_2/\eta_*\big)
                      \rho^{-s}s^{-5/2}\qquad (m\ge2\ \text{fixed}),\\
 a_0&=\frac{815928107\sqrt6}{258280326},\qquad
 a_1=\frac{49458731\sqrt6}{25509168},\qquad
 a_2=\frac{9\sqrt6}{32}.
 \end{split}                                                         \tag{14}
```

The second estimate can also be summed with a fixed exponential mark $`r^m`$ for $`0<r<32/5`$, summing the entire right side, with the same relative error $`o(1)`$. In particular among size-$`2s`$ primitives the probability of a nonunique cap is asymptotically a positive constant times $`1/s`$. Conditional on this event the limiting mass at $`m\ge2`$ is proportional to the expression in the second line without $`\rho^{-s}s^{-5/2}`$.

Indeed put $`h=(1-z/\rho)^{1/2}`$. Inverting (1) gives
$`v=1/3-\sqrt{8/27}\,h+(10/27)h^2+O(h^3)`$.
Substitution gives $`[h]M=-a_0`$, $`[h]C=[h]\eta=0`$,
$`[h^3]C=a_1`$, $`[h^3]\eta=a_2`$.
Since $`y'(1/3)=0`$ in the $`v`$ parameter, the first coefficient for $`\Lambda`$ is unchanged. These series are analytic across the rest of the convergence circle and in a slit neighbourhood at $`\rho`$, by inversion of (1) and $`|v(z)|\le1/3`$ on the circle. For the summed assertion use $`Cr^2\eta/(1-r\eta)`$, regular there as a function of $`v`$ because $`|\eta|\le\eta_*`$ by the nonnegative slot series. Transfer of the half-powers gives (14) and the summed assertion, for example by the binomial theorem and the two-ray Cauchy estimate in [R, §3][R]. The summed assertion and the individual limits imply convergence of the conditional law even in total variation.

## Integer verification of (2)

The following Python 3 code uses only integer lists and the standard library. In (12) a division by $`R_0`$ loses at most one coefficient; we start with 100 coefficients for the nine successive steps. The cross-multiplied tests check $`20HM`$ and $`2C`$.

```python
from functools import cache
from itertools import combinations
N=100
def poly(*a): return (a+(0,)*N)[:N]
def A(*terms): return tuple(map(sum,zip(*terms))) if terms else O
def T(n,a): return tuple(n*x for x in a)
def S(a,b): return A(a,T(-1,b))
def P(a,b,*args):
    r=[0]*N
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:N-i]):
                if y: r[i+j]+=x*y
    a=tuple(r)
    return P(a,*args) if args else a
def powr(a,n):
    r=I
    for i in range(n): r=P(r,a)
    return r
O,I=poly(),poly(1)
u,w=poly(1,1),poly(1,-1)
v=poly(0,1)
inv=lambda a: tuple(a**i for i in range(N))
z=P(v,powr(inv(-1),4))
y=P(w,u,u)
R=[P(z,y)]
for i in range(1,10):
    s=P(A(I,R[0]),R[i-1])
    if i<=2: s=S(s,z)
    for j in range(1,i): s=S(s,P(R[j],R[i-j]))
    for j in range(i): s=S(s,P(R[j],R[i-j-1]))
    assert s[0]==0
    R.append(P(poly(*s[1:]),u,u,inv(1)))
def op(a):
    return A(T(8,a),P(tuple(2*i*x for i,x in enumerate(a)),u,inv(3)))
def group(word,bad=None):
    U=tuple(range(len(word)))
    pair=lambda i,j: ''.join(sorted((word[i],word[j])))
    good=lambda i,j: word[i]!=word[j] and (i,j)!=bad
    rim={pair(i,i-1) for i in U}
    if bad: rim.add('xy')
    @cache
    def step(b,H):
        if len(b)==2:
            return I if good(*b) else O
        h,f=cell(b)
        return S(P(y,A(h,f)),h if H else O)
    @cache
    def cell(b):
        if not good(b[0],b[-1]): return O,O
        k=len(b)
        sums=[O,O]
        for j in range(3,k+1):
            for e in combinations(range(1,k-1),j-2):
                l=(0,)+e+(k-1,)
                for H in (1,0):
                    if H and any(not good(b[i],b[h]) for i,h in combinations(l,2)): continue
                    a=I if H else R[j-1]
                    for i,h in zip(l,l[1:]): a=P(a,step(b[i:h+1],H))
                    sums[1-H]=A(sums[1-H],a)
        return sums
    @cache
    def wt(b):
        return A(I if len(b)==3 else O,P(z,powr(y,len(b)),A(*cell(b))))
    J=[(i,j,pair(i,j)) for i,j in combinations(U,2) if good(i,j) and pair(i,j) not in rim]
    sums={}
    def rec(bags,used,s):
        a=I
        for b in bags: a=P(a,wt(b))
        sums[used]=A(sums.get(used,O),a)
        for t in range(s,len(J)):
            i,j,l=J[t]
            if l in used: continue
            for b in bags:
                if i in b and j in b:
                    h,k=b.index(i),b.index(j)
                    rec([c for c in bags if c!=b]+[b[h:k+1],b[:h+1]+b[k:]],used|{l},t+1)
                    break
    rec([U],frozenset(),0)
    return sums
def join(D,E,f):
    return P(powr(z,5),A(*(P(f(a),b) for d,a in D.items() for e,b in E.items() if not d&e)))
B=join(group('0123401234'),group('01234'),op)
C=join(group('xwzyp',(0,3)),group('xyzwxqyzw',(4,6)),lambda a:a)
m0=poly(0,0,0,0,0,0,0,96,5086,9904,-47220,-19904,88180,2274,-63505,11712,17721,-4068,-2330,390,120)
c0=poly(0,0,0,0,0,0,4,140,328,-1922,-2828,5376,7140,-1929,-3795,318,970,33,-107,-16)
assert P(B,w,w)[:91]==T(10,P(m0,u,u,u))[:91]
assert P(C,powr(w,3),powr(u,4))[:91]==c0[:91]
print('OK')
```

[R]: discs-with-a-cyclic-rim.md
[TR]: two-uses-are-enough-above-zero.md
