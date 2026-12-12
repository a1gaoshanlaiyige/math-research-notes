# Two poles on a projective plane

*Research manuscript · 12 December 2026. Proposed proof; no external review or priority claim.*

**中文导读。** 在射影平面的一张三角剖分里，任选两个不相邻的顶点，它们有多少个共同邻点？沿这些两步路剪开，通常留下一个莫比乌斯带；若路分成两个不同的同伦类，则留下一个八边形。最棘手的反而是只标记一条路时：剪开会把中点分成两份，不能让这两份再有偷偷共用的邻点。本文给出精确的二元生成函数。它一方面把隐藏二阶元的两个泊松时钟都化成代数式，另一方面给出每种共同邻点数的期望，精确到常数项。主项与球面相同，常数项则能读出拓扑的差别。

## 1. The pair series and two applications

A plane $`P`$ is a finite simplicial triangulation of $`\mathbb{RP}^2`$. Put $`m=f(P)/2=v(P)-1`$, with $`f`$ the face count and $`v`$ the vertex count. Sum once per unlabelled isomorphism class. With $`j(u,v)`$ the number of common neighbours, set

```math
 H(z,y)=\sum_P\frac{z^m}{|\operatorname{Aut}P|}
       \sum_{\{u,v\}\text{ nonadjacent}} y^{j(u,v)},\qquad
 R(z)=\sum_P\frac{12m z^{m+1}}{|\operatorname{Aut}P|}.
```

The two poles in a summand are distinct. A root is a flag (face, edge, endpoint), hence has trivial stabilizer. The second series counts rooted planes by vertices. We use the formula of [Wang, Theorem 7.1, printed p. 138](https://www.collectionscanada.gc.ca/obj/s4/f2/dsk2/ftp02/NQ37082.pdf#page=145), in the convention checked in [N, §6](hidden-involutions-and-integer-corrections.md):

```math
\begin{split}
 z&=t(1-t)^3,\quad t(0)=0,\qquad \rho=27/256,\\
 R(z)&=\tfrac12(1-t)^3\big(1-3t-(1-t)\sqrt{1-4t}\big)\\
 &\hspace{12mm}-\frac{t^3(1-5t+12t^2-14t^3+4t^4+3t^5)}
                         {(1-2t)(1-t)^3}.                          \tag{1}
\end{split}
```

Write $`z=c^2`$; thus a face has weight $`c`$. The positive branch has $`0\le t\le1/4`$ for $`0\le z\le \rho`$. The polygon inputs below use only [S, §§4 and 6](skellam-involution-errors.md). Comparisons to the sphere refer to [D, §6](pinched-discs-in-closed-form.md).

**Theorem 1.** The full distribution series $`H`$ is given by (6) below, with only eight-edge or smaller polygon sums. It belongs to $`\mathbb Q(t,\sqrt{1-4t},y)`$. In particular the two clocks of [N, Theorem 1] are given by $`H(z,0)`$ and $`\tfrac12\partial_yH(z,0)`$. Writing $`h=1-z/\rho`$, as $`h\downarrow0`$ they satisfy

```math
 \begin{split}
 \mathcal D(z)&=\frac{R'(z)}{24}-\frac{5078101}{17006112}+O(h^{1/4}),\\
 \mathcal E(z)&=\frac{1367561}{17006112}+O(h^{1/4}).               \tag{2}
 \end{split}
```

The enumeration itself does not require a probability theorem for random complexes. Applying [N], the probability that **none** of the hidden conjugacy classes of involutions at the moving endpoint in that theorem comes from a plane quotient losing a single edge tends to $`\exp(-1367561/17006112)`$, when $`h\to0`$ in its stated window. The other kind of hidden class still proliferates.

**Theorem 2.** In a uniform rooted plane with $`2m`$ faces let $`N_j`$ count unordered nonadjacent pairs with exactly $`j`$ common neighbours. For every $`1<r<32/5`$, uniformly in $`j\ge1`$,

```math
 \mathbb E N_j=\lambda_j m+\beta_j+O_r(r^{-j}m^{-1/4}),\qquad
 \lambda_1=\frac{3427}{486},\qquad
 \lambda_j=\frac{81}{4}\left(\frac5{32}\right)^{j-1}
   -\frac{256}{243}\mathbf1_{\{j=2\}}\quad(j\ge2).                 \tag{3}
```

Formula (10) gives the $`\beta_j`$ explicitly by a rational derivative. In particular the expected number of vertices at distance two from a uniformly chosen vertex tends to $`9475/486`$, as on the sphere. This concerns a uniform vertex, not the initial vertex of the flag.

## 2. Polygon inputs

We give the finite rules explicitly. Let $`d=c(1-2t)/(1-t)^3`$ be the series for a disc with prescribed triangular boundary, by the [Tutte formula recorded in Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3). Let $`D_j`$ enumerate discs with $`j`$ individually specified boundary vertices in order. Put

```math
 D_2=1,\quad D_3=d,\quad
 D_{j+1}=D_j/c+dD_j-\sum_{i=1}^{j-2}D_{i+1}D_{j-i},\quad 3\le j\le7.
```

The step peels the face of a fixed side; the forbidden old side in the longer polygon contributes $`dD_j`$. Put

```math
           Q=D_4-d^2=d/c-1,\qquad L=(1+Q)^{-1},\qquad x=1-L.
```

Thus $`Q`$ counts square discs disallowing one specified diagonal. The square discs also disallowing an interior two-edge route between the endpoints of that diagonal have series $`x`$: cut at **all** such routes, in linear order, obtaining a nonempty sequence of these smaller sectors. The seams have distinct middle vertices and there is no pole edge, so no extra coincidence is possible. This gives $`Q=x/(1-x)`$; in particular $`x`$ has nonnegative coefficients and $`x(\rho)=5/32`$.

For brevity use the following two small routines from [S, (6)–(8)].

1. Let $`T_j`$ count the chord-free discs. Obtain $`T_j`$ from $`D_j`$ by subtracting the product of $`T_{|F|}`$ over polygonal regions $`F`$ for each **nonempty** noncrossing chord set; start at $`T_3=d`$. Put $`G_0=1,\ G_s=\sum_{i=1}^s T_{i+2}G_{s-i}`$ for $`1\le s\le6`$. These are arc fillings in which chords can only start at a distinguished apex; $`G_2=Q`$.
2. For disjoint nonadjacent pairs $`\mathcal P`$ of boundary positions, any two alternating, let $`\mathcal T(j,\mathcal P)`$ forbid, in a chord-free disc, an interior vertex adjacent to both endpoints of any specified pair. For $`I\subseteq\mathcal P`$ nonempty let $`s_\nu`$ be the cyclic gaps, in edges, between successive positions in the pairs of $`I`$. Then

```math
 \mathcal T(j,\mathcal P)=T_j+
    \sum_{\emptyset\ne I\subseteq\mathcal P}(-1)^{|I|}
        \frac{\prod_\nu G_{s_\nu}}{(1+Q)^{\mathbf1_{\{|I|=1\}}}} .
```

Indeed for one pair, inclusion-exclusion over two-edge routes with interior middles gives two ends and intervening squares of series $`Q`$. With two or more alternating pairs, the routes must meet at a single common middle, so only the arc fillings remain. For an **exact** chord set $`E`$ write $`V(E;\mathcal P)`$ for the product of $`\mathcal T`$ over its regions, retaining in each region just the pairs entirely there. No chord joining partners is used.

For a Möbius band with specified square boundary $`u,a,v,b`$ forbid $`uv`$. Write $`M`$ for the whole series, $`M_{10}`$ for the part with $`ab`$, $`M_{00}=M-M_{10}`$. By [S, (11)],

```math
 M=R/z^2,\qquad M_{10}=2dR/c^3+\mathcal T(6,\{\{0,3\},\{2,5\}\}). \tag{4}
```

Briefly, removing a labelled face of a plane gives a triangular band of series $`R/c^3`$, and peeling at one of its sides gives $`M`$. Cutting along $`ab`$ either separates a triangular disc and a triangular band in either order or gives a hexagon with the two indicated pairs to identify. The other diagonal $`uv`$ is forbidden in both cases.

## 3. The formula

In the octagon with positions $`0,\ldots,7`$ write the labels

```math
                    u,\ a_0,\ v,\ b_0,\ u,\ a_1,\ v,\ b_1 .
```

For $`i,j\in\{0,1\}`$ identify $`a_0,a_1`$ iff $`i=1`$, and $`b_0,b_1`$ iff $`j=1`$. Together with the repetitions of $`u,v`$, these give the pair list $`\mathcal P`$. Let $`B_{ij}^{ab}`$, $`a,b\in\{0,1\}`$, be the following sum of $`V(E;\mathcal P)`$:

* use only chords between odd positions, forbidding loops and repetitions of unordered edges after identification;
* $`a,b`$ are respectively the presence indicators for the chords $`a_0a_1,b_0b_1`$, with presence impossible when the corresponding endpoints are identified.

There are just six candidate chords before filtering. No pole-to-middle chord is possible: every such edge already occurs on a side. Define

```math
\begin{split}
 w&=y-1,\quad F_1(w,a)=w,\quad
 F_0(w,a)=w^2\left(\frac Q{1-wQ}-a d^2\right),\\
 A&=M_{00}+M(L^2-1)
          +\sum_{j,a,b}(L^2-a) B_{0j}^{ab}F_j(-1,b).                \tag{5}
\end{split}
```

All sums over the four indices are binary. Our answer is

```math
\boxed{\begin{aligned}
 H(z,y)={}&R'(z)/24-R(z)/(4z)+w A/4\\
     &+\frac{w^2}{4}\left(\frac{M Q}{1-wQ}-d^2 M_{10}\right)\\
     &+\frac18\sum_{i,j,a,b} B_{ij}^{ab}F_i(w,a)F_j(w,b).
\end{aligned}}                                                       \tag{6}
```

The first two terms count all unordered vertex pairs minus the $`3m`$ edges, since there are $`m+1`$ vertices. The derivative in $`R'`$ is in $`z`$. The other terms count choices of a nonempty **subset** of the two-step paths with weight $`w`$ per chosen path; summing subsets supplies $`y^{j(u,v)}`$. The terms are respectively for one path, several paths in a single homotopy class, and paths in two classes. All are formal series at the origin with removable expressions interpreted by continuity. Even total face count, or the parity of the disc perimeters in each term, removes $`\sqrt z`$; the derivative of (1) is in the same algebraic field as (1).

## 4. Several marked paths

Internally disjoint simple paths between distinct $`u,v`$ in the projective plane have at most two relative homotopy classes. Within a class the arcs form a linear stack with a disc between consecutive members. To see the order, fix a lift of $`u`$ in the spherical double cover. Paths of one class go to the same lift of $`v`$. Their lifts from the opposite $`u`$ are a connected disjoint copy. The cyclic digons of the first family therefore have a unique outside region containing that copy. All the other digons project injectively to discs, with disjoint interiors: their antipodes lie on the other copy, in the outside region. The union of any two arcs from different classes is an essential simple circle. Such an arc from the other class cannot enter one of the disc gaps since it would then be of the first class. Thus, in the mixed case, all the marked paths of each class are consecutive in the local cyclic order. Unmarked paths do not affect any cutting rule.

Suppose the $`k\ge2`$ chosen paths are in one class. Between them are $`k-1`$ discs counted by $`Q`$, and the outside region is a Möbius band counted by $`M`$. If $`k=2`$ both the square and the band could use the same edge joining the two middle vertices. Subtract $`d^2 M_{10}`$ in that case. No other unintended double edge is possible: the poles are nonadjacent, all middles are distinct, and a shared boundary of consecutive pieces has exactly its prescribed arcs, unless both extreme middles are in the same sector. The seams contain no triangle, so doubled triangles are excluded too. Ordering the poles and choosing an orientation locally at $`u`$ gives four markings and numbers the band by its position in the stack. With fixed boundary numberings the pieces have trivial stabilizer. Conversely the gluing recovers this marked object; division by four gives the homogeneous-stack contribution in the second line of (6).

Now let the two classes have sizes $`r,s\ge1`$. Keep just one path of each for a moment. Cutting along the essential square gives a disc with the square read twice in the same direction. Adding the remaining arcs peels off $`r-1`$ and $`s-1`$ ordinary square sectors, leaving the octagon of §3. Equivalently each stack was obtained by pushing apart the two copies of its original path along the cut square. Its extreme middles are identified iff its size is one. An orientation locally at $`u`$ and the choice of which class goes first fix the traversal: begin at the transition into the first block in cyclic order at $`u`$, follow its extreme path to $`v`$, then continue around the octagon. Even for a singleton block the two occurrences are distinguished by the sides of the path. With the order of the poles there are eight choices.

The chord filter of §3 and the interior-neighbour test of §2 impose exactly simplicity on the octagon apart from its intended seams. Inside an adjacent stack of size two the edge joining the extremes might be present a second time; when the corresponding bit $`a`$ or $`b`$ is set, subtract $`d^2`$ for that square. Larger stacks do not have this issue. No crossing-stack duplication is possible since the stacks share only the poles. As before a doubled face would require a triangle in the graph of intended shared edges, which is bipartite. Thus a singleton stack contributes $`F_1`$ and a longer one contributes $`F_0`$. Conversely the stacks glue to a simple plane of precisely the indicated marked type. This proves the last line of (6), including the case $`r=s=1`$.

## 5. The one-path slit

Cutting open a single chosen two-step path gives a square-rimmed Möbius band with boundary $`u,X,v,Y`$. The two copies $`X,Y`$ of the middle vertex must not be adjacent, nor may an internal vertex be adjacent to both. The only allowed shared neighbours are exactly $`u,v`$, and the edge $`uv`$ is forbidden as well. These conditions suffice to glue: only the two slit edges are intentionally doubled, so no triangle can double. With ordered poles and a choice of local orientation there are four markings. We show that the series of admissible bands with this fixed numbering is exactly $`A`$.

Start with both diagonals forbidden and use inclusion-exclusion over paths from $`X`$ to $`Y`$ through an internal vertex. Thus each additionally marked path has weight $`-1`$. To visualize their order, cap the band temporarily by a square disc with a new central vertex $`o`$ joined to the four corners. Give this cap no weight. In the resulting plane consider also the three paths through $`u,o,v`$. They form a consecutive substack in one class: the two intervening sectors are the two halves of the cap. All newly marked paths of that class therefore extend at the $`u`$-end or $`v`$-end. If they number $`l_1,l_2`$, their combined weight with their sectors is $`(-Q)^{l_1+l_2}`$.

First suppose there is no marked path of the other class. For $`l_1=l_2=0`$ we are left with a band of series $`M_{00}`$. For $`l_1+l_2>0`$ the residual band is counted by $`M`$: its two extreme middles can no longer be the pair $`u,v`$. Here and in the next case the $`X,Y`$ diagonal is always forbidden. The two halves of the cap have forced faces, so a $`uv`$ chord could only occur in the residual piece, and only if neither end has been extended. Thus this first sum is $`M_{00}+M(L^2-1)`$.

With at least one marked path in the other class there is instead an octagon. It is **numbered**, since the boundary $`X,u,Y,v`$ of the original band has fixed it; the first block is the one containing $`u,o,v`$, and the direction from $`u`$ through $`o`$ to $`v`$ orders it. In particular there is no divisor of eight. Its first bit is $`i=0`$; the original cap and its extensions have at least three paths. For fixed chord indicator $`a`$, the signed sum over the extensions is $`L^2-a`$ since only the empty extension can permit a forbidden $`uv`$ chord. The second block contributes $`F_j(-1,b)`$ by §4. Simplicity throughout this calculation is checked on the **band before closing the slit**: $`X,Y`$ are still distinct, with common interior neighbours being removed by the signed sum, not by a chord test. Removing the auxiliary cap is inverse to the construction. This proves (5) and the remaining term of (6).

## 6. Values and asymptotics

For reproducibility the octagon sum needs just the following table at $`z=\rho`$. Up to simultaneously interchanging $`i,j`$ and $`a,b`$, the only nonzero entries are

```math
\begin{array}{c|rrrrr}
 ijab&0000&0010&0100&0110&1100\\ \hline
 531441 B_{ij}^{ab}&39424&6912&22616&3240&13433 .
\end{array}                                                        \tag{7}
```

Here is pseudocode for checking the table, with the rules of §2.

```text
for i,j in {0,1} x {0,1}:
    P = [(0,4),(2,6)] plus (1,5) if i, plus (3,7) if j
    label = positions modulo identification of the pairs in P
    for E subset of all pairs from {1,3,5,7}:
        skip if any two chords alternate
        skip if any chord joins equal labels
        skip unless E has distinct unordered label pairs
        a = indicator((1,5) in E); b = indicator((3,7) in E)
        regions = [the full octagon]
        for chord in E:
            cut the region containing both ends, replacing it by its two parts
        add to B[i,j,a,b] the product over regions of the call
            T-with-restrictions(size, pairs of P retained in this region)
```

In the last line use cyclic gaps in that region, not in the original octagon. For example $`T_4=1/27`$ at the endpoint; with $`d=2\sqrt3/9`$, $`R=211/6912`$, one gets $`M=54016/19683`$, $`M_{10}=13685/19683`$, $`A=64961/52488`$. Substitution in (6) gives (2), since after subtracting $`R'/24`$ all remaining series there have expansions in $`h^{1/4}`$ with no negative powers. At the small end the same rules give

```math
 \mathcal E(z)=z^7/2+(335/8)z^8+O(z^9),\qquad
 \mathcal D(z)=(21/4)z^8+O(z^9).                                   \tag{8}
```

Here the factor $`1/2`$ for $`\mathcal E`$ comes **after** counting unordered pairs as in [N, §3]; there is no such factor for $`\mathcal D`$.

For Theorem 2 extract the $`y`$-dependent coefficient of $`R`$ in (6). The only such appearances are through (4). Put

```math
 \begin{split}
 C(z,y)&=\frac{1}{4z^2}
 \left[w(L^2-2cd)+w^2\left(\frac{Q}{1-wQ}-2cd\,d^2\right)\right],\\
 C_j(z)&=[y^j]C(z,y),\qquad j\ge1.                                 \tag{9}
 \end{split}
```

Then the two constants in (3) are

```math
       \boxed{\lambda_j=12\rho C_j(\rho),\qquad
       \beta_j=15\rho\big(C_j(\rho)+\rho C_j'(\rho)\big).}           \tag{10}
```

For instance $`Q/(1-wQ)=x/(1-xy)`$, $`x(\rho)=5/32`$, $`cd=1/8`$ at the endpoint, and $`(d/c)'=(1-t)^{-6}`$ in variable $`z`$. These give the stated $`\lambda_j`$ directly.

Here are details controlling the error, in particular its dependence on $`j`$. Both $`t`$ and $`\sqrt{1-4t}`$ continue to a disc slightly larger than $`|z|\le\rho`$ dented about the outward ray at $`\rho`$: the inverse polynomial has no other critical value except zero, where our branch is regular. On the closed circle away from $`\rho`$ use $`|t|\le1/4`$ by its nonnegative series, with equality possible only on the positive radius. Near $`\rho`$ we have expansions in $`\sqrt h`$ for $`t`$, and

```math
 R=211/6912-(81/512)(3h/2)^{1/4}+O(h^{1/2})
```

with a convergent series in $`h^{1/4}`$, by (1). The combinations of $`c,d`$ from the even polygons are single-valued since the total weight exponent has even parity. For fixed $`r<32/5`$, the denominators $`1-xy`$ are uniformly nonzero for $`|y|\le r`$ in a sufficiently small such enlargement by positivity of $`x`$, and $`1+Q=(1-2t)/(1-t)^3`$ stays nonzero as well. All expressions separated into summands may have poles at zero; remove finite Laurent parts without changing large positive coefficients.

Set $`r_m=[z^m]R(z)`$. The convergent local expansion and the binomial coefficient estimate (or [Flajolet–Odlyzko transfer](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf)) give $`r_m\sim b\rho^{-m}m^{-5/4}`$ for a constant $`b>0`$, and

```math
          r_{m+1}/r_m=\rho^{-1}\left(1-\frac5{4m}
                                  +O(m^{-5/4})\right).
```

For the ratio, expand through relative order $`m^{-1}`$ in quarter powers before taking the quotient. All factors rational in $`z,d/c`$ with denominator nonzero at the endpoint are a constant plus a linear term in $`h`$ plus $`O(h^{3/2})`$, since $`(d/c)'`$ is finite with an expansion in $`\sqrt h`$.

Consequently $`H-R'/24+R/(4z)-C R`$ has, at positive large powers $`m`$ of $`z`$, coefficients $`O_r(\rho^{-m}m^{-5/2})`$ uniformly on $`|y|=r`$. In $`C R`$, replacing $`C`$ by $`C(\rho,y)-\rho h C_z(\rho,y)`$ produces the same error. This follows either by the uniform dented-contour estimate for a remainder $`O_r(h^{3/2})`$, or by the convergent quarter-power expansion on a uniform neighbourhood. Since $`[z^m]hR=r_m-\rho^{-1}r_{m-1}`$, Cauchy's estimate in $`y`$ gives

```math
 [z^m y^j]H
  = r_m\left(C_j(\rho)+\frac{5\rho}{4m}C'_j(\rho)
                        +O_r(r^{-j}m^{-5/4})\right),\qquad j\ge1.
```

Multiplying by $`12m/r_{m+1}`$ proves (3) and (10). Finally $`\sum_{j\ge1}\lambda_j=9475/972`$; sum (3) and multiply by $`2/(m+1)`$ for the uniform-vertex assertion. $`\square`$
