# The projective triangle polynomial
## One moving logarithm, one rational correction, and exact edge-width constants

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 射影平面上任意两个单侧圈都要相交。从一张简单三角剖分中选定一个单侧三角圈，沿它剪开，别的单侧三角圈就只剩两种极小的图案。给每个这样的图案计一次价，全部地图的二元计数式可以缩成一个对数加一个有理式。由此算得：若面数 $`2m\ge16`$，这类三角圈最多有 $`m+3`$ 个，恰好达到上界的带旗地图共有 $`6m`$ 张。另一端，固定任意不可定向闭曲面，问大地图中是否有长度三的本质圈。首项中先前未知的两项概率都是有理数；出现很多单侧三角圈时，又有一个分离型三角圈的条件概率按两个依次极限趋于 $`17/54`$（曲面不是射影平面时）。

## 1. Statement

All triangulations are simplicial, up to isomorphism. We count every simple essential triangular circuit once, without starting point or direction. On the projective plane these are precisely the one-sided triangular circuits. Write $`m`$ for half the number of faces, $`a`$ for the number of these circuits, and

```math
 E(z,u)=\sum_{P\ {\rm projective}}\frac{z^{m(P)}u^{a(P)}}{|\operatorname{Aut}P|}.
```

For ordered root flags (face, edge, endpoint) multiply a coefficient of size $`m`$ by $`12m`$. Fixing a flag fixes every simplex by propagation. For the unrefined series one may use the projective plane enumeration in [Hidden involutions, (8)](hidden-involutions-and-integer-corrections.md): in its vertex convention $`R(z)=12z^2 E_z(z,1)`$. Our refinement below counts the difference from $`E(z,1)`$ directly.

Set

```math
 \begin{split}
 z&=\frac v{(1+v)^4},\qquad v(0)=0,\qquad
 y=(1-v)(1+v)^2,\quad d=y-1,\quad b=(1-v-v^2)(1+v)^2-(1-v),\\
 x&=d/y,\qquad P=\frac b{1-v+b}=1-\frac{zy}{y-1},\qquad
 w=u-1,\qquad \rho=27/256 .
 \end{split}                                                       \tag{1}
```

Here $`P`$ in formulas for series denotes the function, not a map. Both $`x`$ and $`P`$ have nonnegative coefficients in $`z`$; at $`z=\rho`$ their values are $`5/32`$ and $`13/40`$.

**Theorem 1.** There is an integer polynomial $`L(v,w)`$ of degree 13 in $`w`$, with 225 nonzero terms and $`L(v,0)=0`$, such that

```math
 \boxed{\quad
 12(E(z,u)-E(z,1))=
      3\log\frac{1-P}{1-uP}
       +\frac{L(v,w)}{10(1-wd)^3} .\quad}                            \tag{2}
```

Sections 2–4 specify the polynomial by finite recurrences. The appendix gives executable integer arithmetic. If $`m\ge8`$, the exact maximum is $`a=m+3`$, and there are exactly $`6m`$ flag-rooted maps at the maximum. This is a count of rooted types, **not** a claim about the number of unrooted maps.

Two further consequences use [Small edge-width](edge-width-and-triangular-necks.md), abbreviated [N]. Take a uniform flag-rooted simple triangulation with $`2m`$ faces on a fixed connected closed nonorientable surface $`S`$. Let $`A,B`$ count respectively one-sided and essential separating triangular circuits. Put $`\gamma=2-\chi(S)`$, and use the constants of [N, (2)]:

```math
 \rho^m\sum_{M\ {\rm on}\ T,\ m(M)=m}\frac1{|\operatorname{Aut} M|}
 \sim c_T m^{5\gamma(T)/4-7/2},
 \qquad D_S=\frac{\sum_{\gamma(T)=\gamma-1} c_T}{c_S}.
```

There is one term per connected closed surface up to homeomorphism. Write $`\operatorname{ew}`$ for edge-width.

**Theorem 2.** With the preceding conventions,

```math
 \lim_{m\to\infty}\frac{m^{1/4}}{D_S}\Pr(\operatorname{ew}=3)
 =
 \begin{cases}
     542744096/71744535,&\gamma=1,\\
     219926836/23914845,&\gamma\ge2.
 \end{cases}                                                        \tag{3}
```

The limiting generating function of $`(A,B)`$ on this event is rational and given in §6. In particular if $`\gamma\ge2`$, then for $`i\ge1`$

```math
 \lim_{j\to\infty}\lim_{m\to\infty}\Pr(B=i\mid A=j)
       =\frac{17}{54}\frac{27}{64}\left(\frac{37}{64}\right)^{i-1}.
                                                                    \tag{4}
```

The remaining limiting probability $`37/54`$ is at zero. The limits are in this order.

## 2. What the mark exposes

Write $`c=\sqrt z`$ and give each face weight $`c`$. Mark one essential triangle with a starting vertex, direction and local side. Cutting it open gives a disc with ordered rim $`0,1,2,3,4,5`$, with $`i,i+3`$ identified in the plane (indices modulo six). The mark has twelve choices. The disc has **no rim chords**, and no interior vertex is adjacent to both terminals of an antipodal pair. These tests are necessary and sufficient, as in [N, §7]. Indeed a chord would give a loop or duplicate a boundary edge. No further edge can be doubled. Two faces with coinciding vertex triples in a closed simple triangulated surface would form a whole sphere. Conversely the boundary pairing gives the marked plane and the order kills stabilizers. We must enumerate

```math
                          H=12E_u(z,u)
```

with a factor $`u`$ for each other essential triangle.

Call an interior vertex adjacent to a rim terminal a hub, and its set of such terminals its support. A support is an antipode-free subset. A **skip** is a pair at distance two on the hexagon. For two sets $`S,T`$ write $`a(S,T)=|\{i\in S:i+3\in T\}|`$.

* Charge every hub $`u`$ per skip in its support.
* Charge every edge joining two hubs of supports $`S,T`$ the factor $`u^{a(S,T)}`$.

These are all the factors. In fact any essential circuit must meet the marked seam: its complement is a disc. A distinct triangle using two seam vertices uses their unique seam edge. Its off-seam two-step path ends either at consecutive terminals (contractible) or a skip (essential). A triangle using one seam vertex is essential just when its off-seam edge and the two spokes run from that vertex to its other lift. The test in both cases follows also by lifting to the double cover: a closed lift is equivalent to triviality in the fundamental group of order two. Thus the rule includes each circuit once, even if several charges occur on the same edge.

### 2.1. Two elementary polygon series

Let $`D_j`$ be the disc series with specified cyclic boundary of length $`j`$, including $`D_2=1`$ for an empty edge. Then $`D_3=cy`$, by the simple disc count of [Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3) divided by the interior factorial; equivalently put $`t=v/(1+v)`$ in [N, (14)]. Peeling at one edge as in [Skellam involution errors, (6)](skellam-involution-errors.md) gives, for every $`j\ge3`$,

```math
 D_{j+1}=(c^{-1}+D_3)D_j-\sum_{i=1}^{j-2}D_{i+1}D_{j-i}.
```

The products are the possible old third corners. On the lengthened rim from a new corner, the removed edge must be forbidden as a chord; its restoration accounts for $`D_3 D_j`$.

A disc with rim $`A,X,B,Y`$ and no edge $`AB`$ has series $`D_4-D_3^2=y-1`$. Cutting along all paths of length two from $`A`$ to $`B`$ through interior vertices produces a nonempty chain of the same quadrilaterals with **no** such interior vertex. Thus a single such piece has mass $`x=d/(1+d)`$, proving its positivity.

We will also need

```math
 F(s)=\sum_{j\ge2}D_j c^{j-2}s^{j-1},\qquad
 zsF(s)^2+(1-(1+zy)s)F(s)=s-s^2 .
                                                                    \tag{5}
```

This is the peeling recurrence. All substitutions below are formal in $`z`$: apart from the empty edge, the $`j`$-term has order at least $`j-2`$. It follows that $`F(0)=0`$, $`F(1)=y`$ (the nonzero root), $`F'(0)=1`$, $`F'(1)=(y-1)/(zy)`$.

For an interpretation of $`F'(1)`$, distinguish one side of the polygon and choose a second among the $`j-1`$ others. Colour its vertices in two consecutive runs, changing colour just across the two distinguished edges. With boundary order fixed, the colouring is fixed by the colour at the first corner. The empty edge is the length-zero chain. All chords joining different colours cut the polygon in an ordered chain of pieces, each carrying again two end edges. Indeed any such chord separates the interiors of the two end edges, and these chords cannot cross. The inverse is ordinary ordered gluing along an end edge. Neighbouring pieces share only their edge; vertices persisting through several consecutive pieces are just the shared endpoints. The exponents $`j-2`$ are additive. Hence $`F'(1)=1/(1-P)`$ where $`P`$ counts a nonempty single piece with no such chord. This proves the other positivity in (1).

## 3. A hexagon reduced to a finite dissection

Keep the **multiple** hubs, those of support size at least two, with their spokes to the rim. Every rim edge has such a hub on its incident face since the rim is chordless.

In a convex hexagon draw the pair of each size-two support and the three sides of each size-three support, keeping only one copy of any side. These are noncrossing: alternating endpoints would force intersection of two spoke paths with distinct internal hubs. A triple occupies its triangular cell. Indeed its three spokes divide the disc into three sectors, and every other multiple hub sees terminals within a single closed rim interval of this division. In particular the same triple cannot occur twice. A triple has either three consecutive terminals or three alternating ones. All internal sides are skips. Thus the dissection is exactly described by choosing an independent subset $`I`$ of the cyclic six indices (skip $`i,i+2`$ for $`i\in I`$) and then marking an arbitrary subset of its triangular cells as occupied. The cells are the ears $`(i,i+1,i+2)`$ for $`i\in I`$, and the residual polygon on the terminals not of the form $`i+1`$. Each occupied cell contributes $`u`$ for each of its skip sides.

Here is the precise multiplicity along one drawn side with endpoints $`A,B`$. The different hubs seeing both endpoints give a linear stack of paths $`A,X,B`$. Each of the $`k`$ occupied neighbours supplies an end hub. The other $`m'`$ hubs have support exactly the pair. We require $`k+m'\ge1`$. Between consecutive hubs lies a quadrilateral of §2.1, since there is no further common neighbour there. These pieces have no additional terminal-neighbour restrictions; their internal hubs see at most one of $`A,B`$. Furthermore neither endpoint hub can have an extra terminal antipodal to $`A`$ or $`B`$. Hence no new edge charge arises unless **both** endpoint hubs have size three. In this case $`k=2,m'=0`$, and the two extra terminals are antipodal: an ear adjoins the alternating triangle. An edge joining the hubs then earns one extra $`u`$; the mass with this edge is $`D_3^2`$.

Outside the first path on every rim edge is just its incident triangular face. Summing its stack gives $`c/(1-x)=cy`$, whether or not the adjacent cell is occupied. The internal sides have the following summed weights:

```math
\begin{array}{c|c|c}
 k & \text{case} & \text{weight}\\ \hline
0&m'\ge1 & U=u/(1-ux)\\
1&m'\ge1 & xU\\
1&m'=0 &1\\
2&\text{all} & x/(1-ux)+(u-1)zy^2 .
\end{array}                                                        \tag{6}
```

Indeed the individual term before the possible edge correction is $`u^{m'}x^{k+m'-1}`$. When facing an unoccupied cell, its nearest hub is a pair hub, except in line three where it is the occupied neighbour's triple.

Every unoccupied cell is now a **chamber** with alternating boundary of terminals and specified multiple hubs, all distinct within the chamber. One way to see this description without deforming the embedded graph is to cut first at the size-three stars, then at the intervening two-edge paths in each sector. The spaces between consecutive parallel paths are exactly the quadrilaterals, not extra chambers. A triple cannot face the same other cell along two sides. The order of the stacks is fixed by the planar order, so the preceding data reconstruct the multiple spokes in exactly one way. In particular two different remaining regions of the spoke diagram cannot have two distinct multiple hubs in common: two arcs joining such hubs in the open regions would form a simple closed curve meeting the diagram only at those hubs, separating their intervening spokes from the rim. More explicitly, at the first hub its two distinct sectors leave at least one incident spoke on either side of the curve, while every such spoke ends on the exterior rim. Thus edges added between hubs in different regions cannot be duplicated. The only terminal-terminal edges are on the rim; all other spokes in the regions have new endpoints. This proves that the remaining fillings are independent subject to their specified supports.

## 4. Filling a chamber

For each terminal between consecutive multiple hubs insert any run, possibly empty, of hubs seeing that terminal alone. All its incident faces in the chamber form a fan. Removing these fans gives an ordinary polygon with one boundary vertex per hub, with a factor $`c`$ per boundary edge from the fans. No interior vertex of this polygon is a hub. This removal is reversible: single-terminal hubs cannot recur in another fan, the polygon has at least three vertices, and a hub at the end of a fan uses its already specified spoke. Every polygon chord and **every polygon side** carries the charge for its two supports. The side charge matters, for example, when an adjacent occupied triangle contributes a triple hub.

Use $`2k`$ ordered states for a chamber of $`k`$ terminals, numbered from zero:

```math
              H_1,S_2,H_2,S_3,\ldots,H_k,S_1 .
```

Here $`H_i`$ has the fixed support of the hub on side $`i\to i+1`$; $`S_i`$ is the singleton support of that terminal. Each even state appears once, an odd one may occur any number of times. Write $`T_i`$ for a state's support. Let $`X`$ be an upper triangular matrix with ones just at each transition to the next index, each even-to-next-even transition, and the odd diagonal entries. Thus it allows precisely the indicated words until the final closing edge. Put

```math
    e_i=X_{ii},\qquad W_{ij}=u^{a(T_i,T_j)}-1.
```

In particular $`W_{ii}=0`$. With $`\circ`$ denoting entrywise product, solve

```math
              A=X+W\circ Q,\qquad Q=X+F(A)-A .                      \tag{7}
```

The mass of the chamber is

```math
            z\big((1+W_{0,2k-2})Q_{0,2k-2}+Q_{0,2k-1}\big).          \tag{8}
```

The last singleton, if present, has no charge against $`H_1`$.

To verify this rule, specify the oriented chain along the polygon from the first to the last hub; its closing edge is left unpaid. Expand each edge weight, other than that of the closing edge, as $`1+W_{ij}`$. A chosen set of marked chords cuts off subpolygons. In the piece next to the closing edge each step is either a bare boundary edge with its two terms, or an outermost marked chord with a subpolygon attached, charging $`W_{ij}`$ for that chord. No other chord in this piece has a prescribed weight. Thus an empty one-step interval of $`Q`$ costs $`X`$; the nonempty polygons with at least two steps cost $`F(A)-A`$, with $`A=X+W\circ Q`$ including the marked version of a bare edge. All summations on intermediate states are ordinary matrix products. The scaling $`c^{j-2}`$ in (5) is additive in the exponent over any dissection. The final $`z`$ in (8) therefore supplies the remaining two factors of $`c`$. The entire word contains at least three multiple hubs, so cannot close an empty edge. This also justifies the use of (7) for formal series.

For finite computation let $`C_{i,j}`$ be the divided difference of $`F`$ on $`i`$ zeros and $`j`$ ones. On just one node value it is the Taylor coefficient of degree $`i+j-1`$; with both values put $`C_{i,j}=C_{i-1,j}-C_{i,j-1}`$. For off-diagonal indices $`i<j`$, let $`L_1=C_{2-e_i-e_j,e_i+e_j}`$, and set $`A_{ii}=e_i,\ Q_{ii}=F(e_i)=e_i y`$. Then

```math
 Q_{ij}=\frac{L_1X_{ij}+
    \displaystyle\sum_{i=i_0<\dots<i_s=j,\ s\ge2}
                 C_{s+1-r,r}\prod_{t=1}^s A_{i_{t-1}i_t}}
                   {1-(L_1-1)W_{ij}},
           \qquad r=\sum_{t=0}^s e_{i_t}.                           \tag{9}
```

For the off-diagonal expansion of $`F(A)`$, between successive strict steps sum the diagonal stays. For a monomial of degree $`h`$ this gives the complete homogeneous polynomial of degree $`h-s`$ in the visited diagonal values (zero for $`h<s`$), exactly its divided difference by the subtraction recursion. This proves (9) upon isolating the one-step term of (7). No index type needs more than six nodes. For two even states $`L_1=1`$; for one odd state $`L_1=y`$; for two odd states $`L_1=d/(zy)`$. Whenever there is an odd endpoint the exponent in $`1+W_{ij}`$ is at most one. Thus the only nonconstant denominators in $`u`$ are $`1-wd`$ and $`(1-v-wb)/(1-v)`$.

Multiply (8) over unoccupied cells, the entries of (6) over internal sides, $`u`$ per occupied skip incidence and the rim factor $`z^3y^6`$. Sum over the dissections and choices in §3. This gives $`H`$.

### 4.1. Simplifying the result

Write $`\Delta=1-wd,\ \Lambda=1-v-wb`$. The following are polynomial computations over the integers after clearing scalar denominators. We give the recurrence, checks and executable code so the cancellations are reproducible without any fitting of coefficients. With $`H`$ as just computed, set

```math
 N=\Delta^4\Lambda H,\qquad
 K=\frac{N-3b\Delta^4}{\Lambda}.
```

The first is polynomial, the second division is exact. The bidegrees in $`(v,w)`$ are respectively $`(34,14),(30,13)`$. For $`K_i=[w^i]K`$, use

```math
         L_0=0,\qquad
         (i+1)L_{i+1}=10K_i+(i-3)d L_i,\quad 0\le i\le13 .
```

All divisions are exact in the integer polynomial ring, $`L_{14}=0`$, and $`L=\sum_i L_i w^i`$. In particular $`\Delta L_w+3dL=10K`$. Integrating

```math
         H=\frac{3b}{\Lambda}+\frac{K}{\Delta^4}
            =\frac{3P}{1-uP}+\frac K{\Delta^4}                       \tag{10}
```

from $`u=1`$ proves (2). As a check $`H(z,1)=v^5(2+10v-51v^2+33v^3-4v^4-2v^5)/(1-v)`$, the single mark of [N, (16)].

## 5. The top of the support

Let

```math
 Z_i=\sum_{r=i}^{13}(-1)^i\binom ri K_r d^{13-r}.
```

This expresses $`K=d^{-13}\sum Z_i\Delta^i`$. For $`i=0,1,2`$ the initial terms of $`Z_i`$ as polynomials in $`v`$ are respectively $`36v^{13},24v^{12},6v^{11}`$; $`Z_3=0`$. These small integer checks are included below. The terms $`i\ge4`$ give a polynomial in $`u`$ of degree at most nine after division by $`\Delta^4`$. Consequently for $`j>10`$

```math
 12j[u^j]E
 =3P^j+x^{j-1}\sum_{i=0}^2
          \binom{j+2-i}{3-i}\frac{Z_i}{d^{13}y^{4-i}} .              \tag{11}
```

Although individual quotients are Laurent series at zero, $`x=z+O(z^2),\ P=2z+O(z^2),\ v=z+O(z^2)`$. The right side has order exactly $`j-3`$, its leading coefficient being $`6j`$ from $`i=2`$. This proves the sharp upper bound and equality count in Theorem 1. For example the flag-rooted counts at $`m=8`$, for $`j=4,\ldots,11`$, are

```math
                  20,\ 144,\ 264,\ 1648,\ 1392,\ 3376,\ 2056,\ 48.
```

Their sum is 8948, the full count there. The smallest size $`m=5`$ has one rooted map and ten such triangles; the large-size maximum formula is not asserted there.

## 6. The projective and nonorientable laws

We extract two rational functions, avoiding long numerator tables. Let $`\mathcal H(v,u)`$ be the right side of (2). With $`u`$ fixed, take its Taylor coefficients $`J_i(u)`$ in $`v-1/3`$ about $`1/3`$. Define

```math
       U(u)=-\frac{64}{27}J_2(u),\qquad
       V(u)=-\frac4{81}(80J_2(u)+32J_3(u)).
                                                                    \tag{12}
```

Here $`U`$ is unrelated to the stack entry in (6). The positive Taylor coefficients require only rational functions, since the logarithm is differentiated. The following table lists their needed values; the bottom row differentiates first in $`u`$.

```math
 \begin{array}{c|rr}
            & U & V\\ \hline
 u=0         & -49088108/71744535 & -542744096/71744535\\
 u=1         & 0&0\\
 \partial_u\big|_{u=1}&14624/6561&122560/6561
 \end{array}                                                       \tag{13}
```

To see the probabilistic meaning, set $`h=1-z/\rho,\ r=(1-3v)/(1+v)`$. Then

```math
  h=(18r^2+8r^3+r^4)/27,\qquad
  r=\sqrt{3/2}\sqrt h-h/3+O(h^{3/2}),\qquad v=(1-r)/(3+r).
```

Both $`z`$ and $`y`$ have zero $`v`$ derivative at $`1/3`$. All terms in the chamber calculation are rational in these two quantities, regular there for real $`0\le u\le1`$, so $`J_1=0`$ after integration. Thus

```math
           \mathcal H=J_0-\frac{U}{8}h
                 +\sqrt{3/2}\,\frac V{12}h^{3/2}+O(h^2).            \tag{14}
```

The projective law on all flag-rooted maps weighted by $`\rho^{m+1}`$ has generating function for the one-sided count

```math
            1+\frac{\rho}{R(\rho)}\frac{U(u)}8
               =1+\frac{U(u)}{b_0},\qquad b_0=1688/729,
                                                                    \tag{15}
```

by multiplying the size-$`m`$ difference by $`m\rho^{m+1}`$ and using $`R(\rho)=211/6912`$ from [N, (7)].

For the large plane, compare $`[z^m]\mathcal H=12\bar a_{\mathbb{RP}^2,m}(\mathbb E u^A-1)`$ with (14). By [N, Theorem 1] the limit of $`\rho^m m^{5/2}[z^m]\mathcal H`$ exists and equals $`12c_{\mathbb S^2}\lim m^{1/4}(\mathbb E u^A-1)/D_{\mathbb{RP}^2}`$. For any sequence with such a limit, the coefficient of $`h^{3/2}`$ after subtracting constant and linear parts is that limit times $`4\sqrt\pi/3`$, by the Riemann integral in [N, §7]. Since $`c_{\mathbb S^2}=\sqrt{2/(3\pi)}/128`$, we obtain

```math
           \lim_{m\to\infty}\frac{m^{1/4}}{D_S}
                           (\mathbb E u^A-1)=V(u).                 \tag{16}
```

This also holds for the other nonorientable $`S`$: under marking one one-sided triangle the limiting one-sided count is the same as for the large plane by [N, §§3, 7]. Applying the inverse mark gives the same normalized intensities.

Put $`g(s)=(27/64)s/(1-(37/64)s)`$ and $`\delta=\mathbf1_{\{\gamma\ge2\}}`$. The limiting generating function of $`(A,B)`$ conditional on edge-width three is

```math
      \frac{V(u)-V(0)+
          \delta\big\{(b_0+U(u))(g(s)-1)+b_0+U(0)\big\}}
           {-V(0)+\delta(b_0+U(0))}.                                \tag{17}
```

Indeed by [N, Theorem 2] total intensity $`b_0`$ on $`B>0`$ in class $`\gamma\ge2`$ has independent factors (15) and $`g`$. Start with $`A>0`$ at $`s=1`$, correct to the counting variable $`s`$ on $`B>0`$, and add the missing constant for $`A=0,B>0`$. Essential two-sided nonseparating triangles have smaller order. This proves (17), and its denominator gives (3). In particular the reciprocal mark and avoidance probabilities $`a_*,v_0`$ of [N, (17)] are respectively $`16960753/41881050`$ and $`29259103/41531130`$.

Finally at the endpoint, $`P=13/40`$ and its coefficients at $`-h,\sqrt{3/2}h^{3/2}`$ are $`459/400,243/100`$ by (1). The logarithm in (2) and (12) thus give

```math
 [u^j](U,V)=\left(\frac{1377}{50},\frac{2187}{25}\right)
                 (13/40)^{j-1}+O(j^3(5/32)^j).
```

The correction in (2) has only the pole $`u=32/5`$ in these two Taylor coefficients, of order at most four since $`d'(1/3)=0`$. Taking the ratio proves (4).

## Appendix. Exact arithmetic for §§4–6

Use Python 3 with SymPy. The five counters store powers of integer polynomial denominators without cancellation. Index zero represents an even (multiple) state in the alternating list. The skipped entries have zero edge increment and are not used for closing. The final two output rows are the first and last lines of (13): at $`w=-1`$ use the integrated formula; the $`w=0`$ branch instead uses its derivative (10). The program is included for arithmetic reproducibility; it does not enumerate large maps.

```python
from sympy.polys.rings import ring
from sympy import ZZ
from itertools import combinations
from functools import lru_cache
from math import prod
R,V,W=ring("v,w",ZZ)
D=[V,1-V,1+V,1-W*V*(1-V-V**2),1-V-W*((1-V-V**2)*(1+V)**2-(1-V))]
@lru_cache(None)
def pw(d):
    return prod(q**e for (q,e) in zip(D,d))
class F:
    def __init__(self,a,d=(0,0,0,0,0)):
        self.n=R(a)
        self.d=d
    def __bool__(self):return bool(self.n)
    def __neg__(self):return F(-self.n,self.d)
    def __add__(self,o):
        if not isinstance(o,F):o=F(o)
        if not o:return self
        if not self:return o
        d=tuple(map(max,self.d,o.d))
        return F(self.n*pw(tuple(a-b for a,b in zip(d,self.d)))+o.n*pw(tuple(a-b for a,b in zip(d,o.d))),d)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        if not isinstance(o,F):return F(o*self.n,self.d)
        return F(self.n*o.n,tuple(a+b for a,b in zip(self.d,o.d)))
    def __pow__(self,e):return F(self.n**e,tuple(a*e for a in self.d))
    __radd__=__add__
    __rmul__=__mul__
F.zero=F(0)
F.one=F(1)
u=F(1+W)
v=F(V)
z=F(V,(0,0,4,0,0))
y=F((1-V)*(1+V)**2)
x=F(y.n-1,(0,1,2,0,0))
iz=F((1+V)**2,(1,1,0,0,0))
cX=F(1,(0,0,0,1,0))
cP=F(1-V,(0,0,0,0,1))
q=1+z*y
C={}
for e in (0,1):
    b=[F(e)*y]
    for k in range(1,6):
        w=q*b[k-1]+(1-2*e if k==1 else -1 if k==2 else 0)
        w-=z*sum(b[i]*b[k-1-i] for i in range(k))
        if e:
            w-=z*sum(b[i]*b[k-i] for i in range(1,k))
            w*=iz
        b.append(w)
    for j,a in enumerate(b):
        C[(j+1)*(1-e),(j+1)*e]=a
for i in range(1,7):
    for j in range(1,7):
        C[i,j]=C[i-1,j]-C[i,j-1]
def comp(a,b):
    return sum((i+3)%6 in b for i in a)
def cyc(t):
    return list(zip(t,t[1:]+t[:1]))
def cell(t,H):
    rows=[]
    for i,j in cyc(t):
        rows.extend([H.get(tuple(sorted((i,j))),(i,j)),(j,)])
    def norm(a):
        return tuple(tuple(sorted((j-a[1][0])%6 for j in r)) for r in a)
    return value(min(norm(rows[k:]+rows[:k]) for k in range(0,len(rows),2)))
@lru_cache(None)
def value(r):
    n=len(r)
    Q,A={},{}
    for d in range(1,n):
        for i in range(n-d):
            j=i+d
            h=i%2+j%2
            L=C[2-h,h]
            X=int(d==1 or (i%2==0 and d==2))
            if not comp(r[i],r[j]) and (i or j<n-2):
                A[i,j]=F(X)
                continue
            def chain(t,b):
                s=F.zero
                for m in range(t[-1]+1,j+1):
                    b0=A.get((t[-1],m))
                    if not b0: continue
                    a=t+[m]
                    if m==j:
                        o=sum(k%2 for k in a)
                        s+=b*b0*C[len(a)-o,o]
                    else:
                        s+=chain(a,b*b0)
                return s
            W=u**comp(r[i],r[j])-1
            Q[i,j]=(L*X+chain([i],F.one))*((cX if h==1 else cP) if W and h else F.one)
            A[i,j]=X+W*Q[i,j]
    return z*(u**comp(r[0],r[-2])*Q[0,n-2]+Q[0,n-1])
def subsets(s):
    for k in range(len(s)+1):
        yield from combinations(s,k)
B=u*cX*y
G=x*cX*y+(u-1)*z*y*y
ans=F.zero
for e in subsets(range(6)):
    if any((i+1)%6 in e for i in e): continue
    faces=[(i,(i+1)%6,(i+2)%6) for i in e]
    faces.append(tuple(i for i in range(6) if (i+5)%6 not in e))
    for O in subsets([r for r in faces if len(r)==3]):
        P=u**sum(sum((i-j)%6 in (2,4) for i,j in cyc(r)) for r in O)
        M={}
        for i in e:
            a=tuple(sorted((i,(i+2)%6)))
            b=[r for r in O if set(a)<=set(r)]
            if len(b)==1: M[a]=b[0]
            else: P*=B if not b else G
        for S in subsets(list(M)):
            H={a:M[a] for a in S}
            ans+=P*(x*B)**(len(M)-len(H))*prod(cell(t,H) for t in faces if t not in O)
ans*=z**3*y**6

assert ans.d[3:]==(4,1)
N=ans.n.exquo(pw(ans.d[:3]+(0,0)))
b=(1-V-V**2)*(1+V)**2-(1-V)
d=y.n-1
K=(N-3*b*D[3]**4).exquo(D[4])
assert (K.degree(0),K.degree(1))==(30,13)
def row(Wpoly,i):
    return R.from_dict({(a,0):n for (a,j),n in Wpoly.items() if j==i})
L=R.zero
prev=R.zero
for i in range(14):
    prev=(10*row(K,i)+(i-3)*d*prev).exquo(R(i+1))
    L+=prev*W**(i+1)
assert not prev
assert 10*K==D[3]*L.diff(W)+3*d*L
print('K,L:',len(K),len(L))
from math import comb
for j in range(4):
    Z=sum((-1)**j*comb(i,j)*row(K,i)*d**(13-i) for i in range(j,14))
    print(j,min((e for e,_ in Z),default=None),Z.get((13-j,0),0))
from fractions import Fraction as Fr
def coef(f,a,j):
    return sum(n*comb(i,j)*a**(i-j) for (i,k),n in f.items() if i>=j)
a=Fr(1,3)
for w in (-1,0):
    den=R(1)-w*d
    if w:
        f=L.subs(W,w)
        S=10*den**3
    else:
        f=K.subs(W,0)
        S=R.one
    def quotient(f,g):
        q=[]
        for j in range(4):
            q.append((coef(f,a,j)-sum(c*coef(g,a,j-i) for i,c in enumerate(q)))/coef(g,a,0))
        return q
    q=quotient(f,S)
    t=quotient(b,1-V)
    assert q[1]==t[1]==0
    h=[q[j]+3*(w or 1)*t[j]/(1-w*t[0]) for j in (2,3)]
    print(w,-Fr(64,27)*h[0],-Fr(4,81)*(80*h[0]+32*h[1]))
```
