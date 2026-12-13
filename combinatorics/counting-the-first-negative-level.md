# Counting the first negative level
## A marked square, three short paths and a uniform budget tail

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**中文导读。** 比较两种限制：只让 $`j`$ 张不同的面被重复使用，或总共只准多用 $`j`$ 次。在最早能看出区别的一组稀有支撑上，第二型的枚举恰是一个平方：看起来不可避免的环带，只是一张六边形盘挖掉三角形后的结果。第三型则只要在九边形盘里挑一条短路。这给出全部价格的有限公式。在临界点，大预算下的例外有两种来源：最后一片很大，或者中片占去几乎所有预算，最后一片反而只有有限大小。第二种给出主项中将近一半的量；只数大末片会漏掉它。

## 1. Supports and constants

We evaluate the sums in [The first negative level law, (2)–(4)][N]. The counting and the large-budget estimates concern those **sums**; turning a small main term into a relative probability estimate also requires controlling the finite-size errors there.

Here is the setup. On a finite simplicial complex consisting of triangles and their subfaces, use $`\mu=v-f/2`$, where $`v,f`$ count its vertices and triangles. A closed model has $`\mu=-1`$, connected vertex links, and every edge of degree at least two. Cut it along the graph of edges of degree greater than two, separating the fans at vertices. The possibilities under consideration are precisely those of [When a third use is forced, §1][F]:

* In I the graph is a triangle $`x`$ with edge degrees four.
* In II and III there are two triangular loops $`x,y`$. They may share an edge, meet just in one vertex, or (only in II) be disjoint. A shared edge has degree four; all other graph edges have degree three.

Here are the words on this graph, in piece order, and the required multiplicities in a least filling after deleting a face of the first piece:

| Form | Words | Multiplicities |
|---|---|---|
| I | $`x^3,x`$ | $`1,3`$ |
| II | $`x^2,x^{-1}y^2,y`$ | $`1,2,4`$ |
| III | $`xy^{-2},xy,x`$ | $`1,2,3`$ |

The pieces are discs except that in the disjoint case the middle one is an annulus with the two powers on different rims. Read words up to cyclic order and inversion, with a consistent choice of letter directions, retaining one private edge on each triangle after contracting a spanning tree in each graph component. In the common-edge case the tree contains that edge. The actual rims are walks, not just words after contraction.

Remove the interior of a distinguished triangle (the cap) in the first piece. Count the resulting **open** face sets $`X`$, without labelling or marking, with weight $`1/|\operatorname{Aut}X|`$. They have level $`\mu=-1/2`$. Call them primitive when every proper nonempty face subset has strictly greater level. By [N, Lemmas 3–4][N] the set recovers the cap and the ordered pieces. Write $`a,b,d`$ for the face counts of the first **open** piece, the middle piece (zero in I), and the last piece. Thus the distinct price is $`K=a+b+d`$. Write $`\nu=2`$ in I and III, $`\nu=3`$ in II. The number of repeated faces is $`s=b+d`$; the number of extra uses is $`r=b+\nu d`$. Hence the interval of budgets distinguishing these costs is

```math
                            b+d\le j<b+\nu d .
```

Let $`\Lambda(c)`$ be the mass of primitive open sets with the extra weight $`c^K`$, with $`\Lambda_{\rm I},\Lambda_{\rm II},\Lambda_{\rm III}`$ restricting the form and $`\Lambda_j`$ imposing this budget interval.

Use the parameters

```math
 z=c^2=\frac{v}{(1+v)^4},\quad v(0)=0,\qquad
 y=(1-v)(1+v)^2,\quad H=(1+v)^3,\qquad
 \rho=\frac{27}{256},\quad c_*=\sqrt\rho.                            \tag{1}
```

Hereafter $`v`$ is this series parameter, not a vertex count. We take $`0<c\le c_*`$, so $`0<v\le1/3`$, or use formal series. The parameter $`t`$ of [N] is $`v/(1+v)`$. We write $`y(z), H(z)`$ to indicate arguments.

For $`h=1,2,3`$ let $`U_h(c)`$ be the series of triangulated discs with ordered rim $`(ABC)^h`$, no chords, and no interior vertex seeing two instances of a letter. Each triangle has weight $`c`$, and fixing the rim pointwise removes all automorphisms by propagation across edges. Then $`D(c)=U_1(c)=c y(c^2)`$, $`D'(c)=H(c^2)`$, and
$`U_h(c)=c^{3h-2} H_h(c^2)`$ with $`H_h`$ as in [Discs with a cyclic rim, (9)][R]. In particular $`H`$ and $`H_1`$ are **not** interchangeable.

We need one more function $`Z(p,q)`$. In an ordered disc counted by $`U_3`$, use one of these three pairs of rim positions and distinguish an interior path of the indicated length between them:

| Shorter rim distance | Path length |
|---|---|
| 3 | 3 |
| 4 | 2 |
| 2 | 2 |

For each row fix positions $`0`$ and the indicated distance, numbering from zero. All internal vertices of the path are distinct and interior to the disc. Give the triangles on the side containing the longer rim arc weight $`p`$; give the others weight $`q`$. Sum over the three rows, discs and paths, with **no** factor for a choice of direction. The small finite evaluation in §3 uses no path series of unbounded length.

**Theorem 1.** The primitive generating functions with weights $`p^a q^b w^d`$ are $`A_{\rm I}(p,q)D(w), A_{\rm II}(p,q)D(w), A_{\rm III}(p,q)D(w)`$, where

```math
 \begin{split}
 A_{\rm I}(p,q)&=\frac{U_3'(p)}{18H(p^2)},\\
 A_{\rm II}(p,q)&=\frac{U_2'(p)U_2'(q)}{24H(p^2)},\\
 A_{\rm III}(p,q)&=\frac{\partial_p Z(p,q)}{2H(p^2)} .
 \end{split}                                                         \tag{2}
```

For all models instead multiply by $`H(p^2)`$. Set $`A_2=A_{\rm I}+A_{\rm III}`$, $`A_3=A_{\rm II}`$, using Arabic subscripts for the value of $`\nu`$. Thus

```math
 \sum_{j\ge0}\Lambda_j(c)t^j
        =\sum_{\nu=2,3} A_\nu(c,ct)\,
                          \frac{D(ct)-D(ct^\nu)}{1-t}.              \tag{3}
```

In particular the right side is algebraic. The uncut mass is

```math
 \frac{\Lambda(c)}{c}=\frac{v^8(1+v)^2}{6(1-v)^4}\,P(v),\qquad
 \begin{array}{rl}
 P(v)={}&4266+25272v-77247v^2-156072v^3\\
 &+616800v^4-573930v^5+68256v^6+48404v^7\\
 &+198122v^8-193528v^9+27v^{10}+53670v^{11}\\
 &-9960v^{12}-6642v^{13}+1848v^{14}+138v^{15}.
 \end{array}                                                         \tag{4}
```

At the endpoint

```math
 \begin{split}
 \Lambda(c_*)&=\frac{555411266\sqrt3}{3486784401}=0.275899058\ldots,\\
 \frac{(\Lambda_{\rm I},\Lambda_{\rm II},\Lambda_{\rm III})}{\Lambda}(c_*)
   &=\frac{(42604164,20049504,215051965)}{277705633}.
 \end{split}                                                         \tag{5}
```

For example, only $`7.22\%`$ to two decimal places of the critical primitive mass requires four uses. Conditioning instead on a large budget being in the distinguishing interval substantially changes that proportion (§5).

## 2. Cutting and marking

We first count **all** models, including the cap in the closed geometry. Differentiation with respect to its piece price chooses one face and removes its weight. By [N, Lemma 4 and (3)][N], a model uniquely extends a primitive by replacing its cap by an ordinary triangular disc with a face marked for deletion. The operation changes only $`a`$, since no edge in the interior of the replacement is branched. With the three sides fixed the extra series is $`D'(p)=H(p^2)`$. This explains the division in (2) even with separate marks on all three price coordinates.

All along, rim positions mean the physical positions before their identification on the graph. No interior edge of a piece can duplicate a graph edge or another interior edge after identification. Conversely one checks simplicity by ruling out such duplications and loops, and checking that no two faces project to the same triple. In a disc counted by $`U_h`$, $`h>1`$, the rim condition and spoke restriction do this automatically: each face uses an interior vertex, whose neighbours retain distinct names. A bare disc on a single triangular loop can always be attached: no face already on that loop occurs in the other pieces in the constructions below.

In I the rim words must run exactly three times and once, by edge saturation. Choose the names $`A,B,C`$ on the loop in six ways. The first disc has three choices of starting $`A`$ at the rim for the same ordered cycle of letters, with direction then fixed. The last has no residual choice. This gives the divisor $`18`$.

In II, regard $`y`$ as the base triangle. The first piece runs exactly twice along $`x`$ and the last piece exactly once along $`y`$. For disjoint loops or a common vertex this follows by the three incidents on each private edge, the required powers, and flow conservation. For an edge in common, each private two-step path again has the required number of uses with no reversals. The common edge must be used at least twice in the first piece, once in the last and at least once in the middle, so exactly these numbers occur.

**Close the middle piece along $`x`$ by one auxiliary triangle.** The result before gluing the repeated $`y`$ positions is a disc on the six ordered rim letters $`(ABC)^2`$, with this triangle marked. In the annulus this fills the other boundary. If the loops meet at one point, the $`x`$-portion of the middle rim is a three-edge arc between two copies of that point. Identify the endpoints, leaving a triangular hole tangent to the rim at one vertex, and cap it. Equivalently glue two sides of the auxiliary triangle to the private arc and then zip the remaining single-side pair, joining the two fans at the common vertex. If they share an edge, the private path of $`x`$ has length two and the triangle simply replaces that path by the missing side of $`y`$. In all cases the auxiliary triangle sees respectively zero, one, or two rim vertices. There is no chord, since every pair of distinct $`y`$-labels is a graph edge and the only restored such edge, in the last case, is on the rim. No interior vertex sees two copies of a letter, by simplicity of the original model.

Conversely delete a marked face of such a hexagonal disc. It cannot see three rim vertices; if it sees two they are consecutive. Split the fan at a single contact point in the one-contact case. These are exactly the three middle pieces above. Identify the $`y`$ positions and attach the first disc on the marked triple $`x`$ and the last disc on $`y`$. Their private vertices cause no collisions. Every graph vertex has connected link: a pure passage joins the two directions around its loop, and at a joint the mixed passages or the common edge connect the two sets of directions. The disjoint case is joined by the annulus. The procedures are inverse.

The counting factor is $`6\cdot2\cdot2`$: six ways to name the $`y`$ vertices and two starts for each double rim. There is no further factor for the three vertices of $`x`$: they are supplied by a face already marked, so impose a fixed order on its actual vertices when enumerating attachments. Equivalently work with distinct vertex names, use increasing order there, and divide by the factorial at the end. The auxiliary triangle carries no weight; the first disc's own cap carries none either. This gives the second line of (2).

In III, now take $`y`$ to be the triple rim. The private part of $`x`$ occurs once in each of the first two pieces and once in the last. The private part of $`y`$ occurs twice, once and zero times respectively. Again there is no spare incidence. If the loops share an edge, the minimal common-edge counts in order are $`1,2,1`$ or $`3,0,1`$, since the two mixed words have opposite relative signs. Both lists sum to four. Hence the last piece is the ordinary triangle disc on $`x`$.

**Join the first two pieces along the private part of $`x`$**, matching its endpoint occurrences but not yet identifying visits on $`y`$. This private path has length three for the figure eight, and two for a common edge. The result is a nine-gon on the threefold traversal of $`y`$. Indeed in the figure eight the two surviving arcs have lengths six and three. For common-edge counts $`1,2,1`$ the lengths are five and four, and for $`3,0,1`$ they are seven and two. In all three cases they run in the same direction on $`y`$ around the joined disc: the signs on $`y`$ were opposite before reversing one piece for the join. No chord or repeated-colour neighbour is possible, by the same graph-edge test. The joined path is the distinguished interior path of §1.

Conversely cut along any indicated path. Its internal vertices become private vertices of the loop $`x`$; the endpoints already have the required same name in the first row and distinct names in the last two. The cut and the last attachment give exactly III. No triangle of the joined disc could already be the bare face on $`x`$. For the length-three path, its two internal vertices see different positions of the same rim letter and cannot see an additional copy. For a length-two path the two rim endpoints would need a chord. The link test at a single joint follows from the last pure disc, the consecutive $`y`$-passages of the first piece, and the mixed passages. For the common edge the last pure disc joins the private $`x`$-direction to the common one, and the consecutive $`y`$-passages join the private $`y`$-direction to it. The first piece always occupies the longer side.

There are nine unordered endpoint pairs per row, and the sum for each is the same by rotating the ordered rim. Divide by $`6\cdot3`$ for naming the vertices of $`y`$ and choosing the start. The resulting factor $`1/2`$ proves the third line of (2). These counts work without any assumption of a free action on unlabelled configurations, since they can all be performed with distinct names and divided by the vertex factorial. Finally (3) follows by summing $`t^j`$ over the budget interval.

## 3. Finite evaluation

For a word $`W`$ on rim letters write $`F_{W,L}(c)`$ for an ordered polygon disc with weight $`c`$ per triangle, **exactly** the set $`L`$ of unordered chord types, and the following rules.

* Chords must have differently named endpoints and must not project to graph edges. The graph edges are the rim types, together with $`uv`$ if the letter $`u`$ occurs. No type is repeated.
* A vertex interior to the polygon cannot see two positions of the same letter.

For pairs of words use

```math
 (F_W\star F_{W'})(p,q)=
            \sum_{L\cap L'=\varnothing}F_{W,L}(p)F_{W',L'}(q).
```

The three rows of $`Z`$, before summation, are exactly these products for

```math
 \begin{array}{c|c|c|c}
 W&W'&\#\text{ chord sets on the two sides}&
          \#\text{ distinct type sets on the two sides}\\\hline
 oabocdocd&oabodc&44,\ 12&16,\ 12\\
 uavbuvb&uavubv&3,\ 2&2,\ 2\\
 uavubvubv&uavb&3,\ 2&2,\ 2 .
 \end{array}                                                        \tag{6}
```

In the first pair $`o,c,d`$ are the three rim letters of the joined polygon and $`a,b`$ are the intermediate vertices of the path; in the last two pairs $`u,v,b`$ are the rim and $`a`$ the intermediate vertex. To check sufficiency of the rules, zip the copies of the prescribed path. The result is an ordinary triangulated polygon unless an edge connecting path vertices is duplicated. A nonconsecutive such edge is impossible: in the first row it has equal endpoints or duplicates a path type; in the other two rows it would be $`uv`$. No rim chord is possible, since these are precisely forbidden pairs. The only new repeated-neighbour risk is to a vertex of the path, and the restrictions against repeated chord types and graph edges rule this out. In the first row the two path endpoints at $`o`$ are distinct physical positions; each intermediate vertex already uses one of these positions and so cannot see any other $`o`$. Conversely the restrictions are necessary for every cut. This avoids any need to test simpliciality after the enumeration.

For reproducibility here are the finite rules of [Multiple caps on a five-cycle, §5][M] in the form used here. First take the noncrossing physical chords and enumerate their resulting polygonal cells independently. A common interior vertex of two rim terminals cannot lie across a physical chord. Normalise a physical cell of length $`l`$ by removing $`c^{l-2}`$; these exponents add. Define

```math
 \begin{split}
 R_0&=zy,\qquad
 R_i=\frac{(1+R_0)R_{i-1}-z\mathbf1_{i\le2}
                   -\sum_{j=1}^{i-1}R_jR_{i-j}
                   -\sum_{j=0}^{i-1}R_jR_{i-1-j}}{R_0}.
 \end{split}                                                        \tag{7}
```

On each cell draw a virtual dissection with no diagonal between equal letters. A virtual cell of size $`j`$ may be free, of weight $`R_{j-1}`$, or occupied, of weight 1 when all its letters are distinct and zero otherwise. Each virtual diagonal contributes $`y`$, except that it gives $`y-1`$ if both adjacent cells are occupied. Sum the products, multiply by $`zy^l`$, then add $`\mathbf1_{l=3}`$. The result is the normalized weight. These are the same rules for the pure rims in $`U_h`$, which have no physical chords.

For the mechanism of this recurrence, keep the stars of all interior vertices seeing at least two terminals of this physical cell. The polygon around a star of size three or more is one occupied cell. Spoke paths give noncrossing diagonals, with stacks of two-step paths on each side; the nonempty gap factor between prescribed end hubs is $`y-1`$, becoming $`y`$ if at least one end is free. Removing fans of single-terminal neighbours in a free $`j`$-cell leaves an unrestricted polygon, whose summed weight with the fans is $`R_{j-1}`$ by [R, (8)][R]. The absence of repeated letters in every occupied cell and on every side tests exactly the required restriction.

In particular

```math
 H_2(z)=
 \frac{v^3(1+v)^8(2+10v-51v^2+33v^3-4v^4-2v^5)}{1-v}.              \tag{8}
```

To check (4), (8) as rational identities, we detail the degree bound for the integer certificate below. By (7) each $`R_i`$, $`i\ge1`$, is bounded at infinity, has no pole at zero by its power series interpretation, and has possible poles only at $`1,-1`$ of orders at most $`2i-1,2`$ respectively. For the bound at $`-1`$, use the expansion of the numerator with the $`R_0`$-terms kept: the order before division is at most four. At 1 the mixed products of two positive indices add their pole orders, and division by $`R_0`$ adds one. A virtual dissection has $`\sum(j-2)=l-2`$, at most $`l-2`$ cells, and at most $`l-3`$ diagonals. Thus the factor $`zy^l`$ cancels the poles at $`-1`$, leaves pole order at 1 at most $`2l-6`$, and the growth at infinity is at most order $`6(l-2)`$. These bounds persist on multiplying physical cells for an entire $`l`$-gon.

When $`c^{l-2}f(v)`$ is differentiated, the new normalized factor after removing $`c^{l-3}`$ is

```math
                     (l-2) f+\frac{2v(1+v)}{1-3v}f'(v).
```

It has at most one more pole order at 1, the same infinity bound and no pole at $`1/3`$: every $`f`$ before differentiation was built regularly from $`z,y`$ there and both have zero first derivative. To check (4) clear $`H`$ and the factor $`c`$. Before simplification the terms are rational multiples of
$`z^i y`$ times products of these normalized factors, with respectively $`i=3,3,5,4,4`$ in I, II and the three III rows. Their combined order of growth at infinity is at most $`6\cdot11+3=69`$; poles at $`1,-1`$ have orders at most $`20,20`$, since the largest pair is $`(9,6)`$ and $`2(9+6)-12+1=19`$. Multiplication by $`(1-v)^{20}(1+v)^{20}`$ therefore gives a polynomial of degree at most $`109`$. The proposed rational expression and (8) satisfy these same bounds. Agreement through degree 109 after any clearing of denominators by factors invertible at zero suffices. The certificate checks on $`72H\Lambda/c`$; the nine steps of (7) lose at most one coefficient each. Substituting $`v=1/3`$ now gives (5).

## 4. A budget estimate uniform to the critical point

Here are explicit constants and functions for the tail. Write

```math
 \begin{split}
  A_{\nu,b}(c)&=[t^b]A_\nu(c,c_*t),\qquad
  D_d=[t^d]D(c_*t),\qquad A_\nu^*=A_\nu(c_*,c_*),\\
  A_2^*&=\frac{257656129}{387420489},\qquad
  A_3^*=\frac{6683168}{129140163},\\
  \kappa&=\frac4{3\sqrt\pi},\qquad
  \kappa_A=\frac{56009920\sqrt3}{129140163\sqrt\pi},\qquad
  M=\kappa_A c_*D'(c_*)=\frac{224039680}{387420489\sqrt\pi}.
 \end{split}                                                         \tag{9}
```

The first price in $`A_{\nu,b}(c)`$ is evaluated at $`c`$, **not** at $`c_*`$. For any integer $`l`$ let $`\epsilon_\nu(l)\in(0,2]`$ be the least odd integer strictly above $`l/\nu`$, minus $`l/\nu`$. It has period $`2\nu`$. Put

```math
 \begin{split}
 \alpha &= \log(c_*/c),\qquad \lambda=j\alpha,\qquad
 I_\nu(\lambda)=\tfrac12\int_{1/\nu}^{1}x^{-5/2}e^{-\lambda x}\,dx,\\
 \Phi_{\nu,j}(c)&=\frac{2\alpha}{1-e^{-2\alpha}}
   \sum_{b\ge0} A_{\nu,b}(c)
        \exp\{-\alpha[(1-1/\nu)b+\epsilon_\nu(j-b)]\}.
 \end{split}                                                        \tag{10}
```

At zero take the continuous value $`\Phi_{\nu,j}(c_*)=A_\nu^*`$. These sums are effective even arbitrarily near criticality: split $`b`$ into classes modulo $`2\nu`$, applying the finite roots-of-unity filter to $`A_\nu(c,c_*t)`$ at radius $`e^{-\alpha(1-1/\nu)}`$. All these series converge absolutely on the closed unit disc.

**Theorem 2.** Uniformly for $`c_0\le c\le c_*`$ with any fixed $`c_0>0`$, as $`j\to\infty`$,

```math
 j^{3/2}\Lambda_j(c)
 = \kappa\sum_{\nu=2,3} I_\nu(\lambda)\Phi_{\nu,j}(c)
     + M e^{-\lambda}
     + O_{c_0}\!\left(\frac{e^{-\lambda/3}}{\sqrt j(1+\lambda)}\right).
 \tag{11}
```

In particular the relative error is $`O_{c_0}(j^{-1/2})`$. At the critical point the limit is

```math
 \begin{split}
 C&=M+\tfrac{\kappa}{3}
       \big((2^{3/2}-1)A_2^*+(3^{3/2}-1)A_3^*\big)\\
  &=\frac{4(226383647+515312258\sqrt2+60148512\sqrt3)}
                {3486784401\sqrt\pi}
    =0.6856293358\ldots .
 \end{split}                                                        \tag{12}
```

For bounded $`\lambda`$ one can use $`A_\nu^*`$ in place of $`\Phi_{\nu,j}`$ in (11), with the same order of error. If $`\lambda\to\infty`$ and $`c\to c_*`$, then

```math
       \Lambda_j(c)\sim
       \frac{3^{5/2}\kappa A_3^*}{2\lambda j^{3/2}}e^{-\lambda/3}.
```

At fixed $`0<c<c_*`$ the result instead reads

```math
 \Lambda_j(c)\sim
   \frac{3^{5/2}\kappa}{1-e^{-2\alpha}}\,
   j^{-5/2} e^{-\lambda/3}
   \sum_{b\ge0} A_{3,b}(c)e^{-\alpha(2b/3+\epsilon_3(j-b))}.
 \tag{13}
```

The positive multiplier is six-periodic in $`j`$; no averaging over the integer threshold was taken.

### Coefficient estimates

Only odd $`d`$ and even $`b`$ for $`\nu=2`$, odd $`b`$ for $`\nu=3`$ occur, using $`b=0`$ also. On their respective progressions,

```math
 \begin{split}
 D_d&=\kappa d^{-5/2}+O(d^{-7/2}),\\
 A_{2,b}(c)&=O((1+b)^{-5/2}),\\
 A_{3,b}(c)&=\kappa_A(c)b^{-3/2}+O(b^{-5/2}),\\
 \kappa_A(c)&=\kappa_A\,
     \frac{U_2'(c)/H(c^2)}{U_2'(c_*)/H(\rho)}
              =\kappa_A+O(\sqrt\alpha).
 \end{split}                                                        \tag{14}
```

Indeed the middle disc in III is unmarked, of bounded rim length, and the first disc is marked. Dropping the chord tests and the primitive restriction only increases the count. The marked first disc is summable by the $`O((1+l)^{-5/2})`$ critical mass at size $`l`$ before marking, as in [N, §3][N]. This gives the second estimate.

For the other two estimates put $`h=\sqrt{1-z/\rho}`$. From (1) and (8),

```math
 \begin{gathered}
 v=1/3-\sqrt{8/27}\,h+(10/27)h^2+O(h^3),\\
 [h]y=[h]H_2=0,\qquad
 [h^3]y=\frac{32\sqrt6}{81},\qquad
 [h^3]H_2=\frac{1004011520\sqrt6}{14348907}.
 \end{gathered}
```

Both series are analytic through the rest of the convergence circle and in a slit neighbourhood of $`\rho`$, by (1), the bound $`|v|\le1/3`$ on the convergence circle and the local square-root expansion at $`\rho`$. Binomial transfer gives the leading normalized coefficients $`s^{-5/2}[h^3]/\Gamma(-3/2)`$ at $`z^s`$ after scaling by $`\rho^s`$, with remainder $`O(s^{-7/2})`$; see also [R, §3][R]. To convert to $`d`$ use $`D(c)=cy(c^2)`$; for $`b`$ use $`U_2'(c)`$, which multiplies at index $`s`$ by $`2s+4=b+1`$ and leaves $`c^{2s+3}`$. Hence the two constants are respectively

```math
 \frac{2^{5/2} c_*[h^3]y}{\Gamma(-3/2)},\qquad
 \frac{U_2'(c_*)}{24H(\rho)}
          \frac{2^{5/2} c_*^3[h^3]H_2}{\Gamma(-3/2)}.
```

These simplify to (9), and (2) gives the stated dependence on $`c`$. The bounds prove absolute convergence and the estimate
$`\Phi_{\nu,j}(c)=A_\nu^*+O_{c_0}(\sqrt\alpha)`$, by (14) and the square-root modulus of $`A_\nu(c,c_*)`$ from the finite formula. Indeed $`\sum_{b\ge1} b^{-3/2}\min(1,\alpha b)\ll\sqrt\alpha`$. On any such compact price interval both $`\Phi`$ are bounded above and below by positive constants.

### Proof of (11)

Sum $`A_{\nu,b}(c)D_d e^{-\alpha(b+d)}`$ over the integer interval of §1. First suppose $`b\le j/2`$ and put $`l=j-b`$. Uniformly for $`0\le\alpha\le\log(c_*/c_0)`$ the inner sum satisfies

```math
 \sum_{l/\nu<d\le l}D_d e^{-\alpha d}
  =\kappa\frac{2\alpha e^{-\alpha\epsilon_\nu(l)}}{1-e^{-2\alpha}}\,
           l^{-3/2} I_\nu(\alpha l)\big(1+O_{c_0}(1/l)\big).
 \tag{15}
```

To see this, divide the interval starting at $`l/\nu`$ into pieces of length two. Each contains a single odd integer at offset $`\epsilon_\nu(l)`$, counting the right endpoint but not the left. The power $`x^{-5/2}`$ varies within a factor $`1+O(1/l)`$ on one piece, and the exponential integrates exactly. The final partial piece costs at most $`O_{c_0}(1/l)`$ of the total by monotonicity, whether or not it contains an odd integer. Use (14).

Pull $`e^{-\alpha l/\nu}`$ out of $`I_\nu(\alpha l)`$. In the remaining $`l^{-3/2}e^{\alpha l/\nu} I_\nu(\alpha l)`$ one may replace $`l`$ by $`j`$ with relative error $`O(b/j)`$: the logarithmic derivative with respect to $`\log l`$ has magnitude at most $`5/2`$. Indeed besides $`3/2`$ it costs the mean of $`\alpha l(x-1/\nu)`$, bounded by one against the decreasing weight $`x^{-5/2}`$ times the shifted exponential. Summation now gives the two terms involving $`\Phi`$ in (11), since the weighted sum of $`b/j`$ up to $`j/2`$ and the omitted $`b`$-tail are $`O(j^{-1/2})`$ by (14). Here and below $`I_\nu(\lambda)\asymp e^{-\lambda/\nu}/(1+\lambda)`$.

Next take $`b>j/2`$, $`d\le j/6`$. The interval is

```math
                          j-\nu d<b\le j-d.
```

For $`\nu=2`$ this portion is $`O(j^{-5/2}e^{-2\lambda/3})`$ before the outside rescaling, by $`\sum dD_d=c_*D'(c_*)<\infty`$. For $`\nu=3`$ there are **exactly $`d`$ odd choices** for $`b`$. On them replace $`b^{-3/2}`$ by $`j^{-3/2}`$ and $`e^{-\alpha(b+d)}`$ by $`e^{-\lambda}`$. After multiplying by $`j^{3/2}`$, the errors including the remainder in (14) are

```math
    O\left(e^{-2\lambda/3}\sum_{d\le j/6}
              dD_d\,(d/j+\alpha d)\right)
      =O\left(j^{-1/2}(1+\lambda)e^{-2\lambda/3}\right).
```

Extending the sum over $`d`$ to infinity costs $`O(j^{-1/2}e^{-\lambda})`$; replacing $`\kappa_A(c)`$ by $`\kappa_A`$ costs $`O(\sqrt\alpha e^{-\lambda})`$. This gives the term $`Me^{-\lambda}`$. The remaining range $`b>j/2,\ d>j/6`$ has rescaled contribution $`O(j^{-1/2}e^{-2\lambda/3})`$ by (14) and separate summation of the two tails. These errors are all within (11). Finally for large $`\lambda`$, $`I_\nu(\lambda)\sim\nu^{5/2}e^{-\lambda/\nu}/(2\lambda)`$, proving the remaining assertions. $`\square`$

## 5. Sizes seen from a large distinguishing budget

Give the primitive models with $`s\le j<r`$ probabilities proportional to their weights at $`c`$. Define a decoration to be the form and the two counts $`a,b`$; one may also retain the entire first and middle geometry with its attaching instructions. When retaining geometry, use the same inverse-automorphism weighting and the ordered attachment convention as in §2.

**Theorem 3.** Suppose $`j\to\infty`$ and $`c\to c_*`$ with $`\lambda\to L<\infty`$. There are three alternatives with limiting probabilities proportional, in order, to

```math
              \kappa A_2^* I_2(L),\qquad
              \kappa A_3^* I_3(L),\qquad M e^{-L}.                 \tag{16}
```

1. In the first two alternatives $`b\le j/2`$, $`\nu=2,3`$ respectively. The decoration has its ordinary finite critical law $`A_\nu(c_*,c_*)`$ normalized by $`A_\nu^*`$, in total variation. Independently in the limit, $`d/j`$ has density proportional to $`x^{-5/2}e^{-Lx}`$ on $`(1/\nu,1)`$. In particular $`s/j,r/j`$ tend jointly to $`x,\nu x`$ in law.
2. In the last alternative $`b>j/2`$, the form is II with probability tending to one and the middle piece is an annulus with probability tending to one. The first size has the normalized critical law for $`U_2'(p)/H(p^2)`$. Independently, the last size has masses

```math
                   \frac{dD_d}{c_*D'(c_*)}\qquad(d\ \text{odd}).
```

Given the last size, $`j-s`$ is asymptotically uniform on $`0\le l<2d`$ with $`l\equiv j\bmod 2`$. These discrete assertions hold jointly in total variation, using the parity of the actual $`j`$. In particular $`s/j,r/j`$ both tend to one, although the interval is nonempty.

For $`c\to c_*`$ and $`\lambda\to\infty`$, the second of the three alternatives in (16) has probability tending to one, and the same decoration law holds. Now $`\alpha(d-j/3)`$ tends to a mean-one exponential variable independently of that decoration.

**Proof.** The parts of the proof of (11) give the respective masses, with negligible complement. In the first two alternatives, restricting to any fixed decoration gives the same computation (15). Restricting $`d/j`$ to a subinterval gives the corresponding incomplete integral; when $`\lambda\to\infty`$, starting the sum at $`j/3+x/\alpha`$ instead gives the factor $`e^{-x}`$ for $`x>0`$, since $`\alpha\to0`$ and $`1/\alpha=o(j)`$. The critical decoration masses sum to the full answer in each case, giving tightness and total variation convergence for the discrete part.

For $`b>j/2`$ only the last term of (11) matters when $`L<\infty`$. The first factor is independent by the product in (2); its critical law exists by absolute convergence and positivity. For each fixed $`d`$, the $`d`$ odd choices of $`b`$ have equal asymptotic weights by (14); equivalently $`j-b-d`$ runs through the indicated progression. The integrable sum of $`dD_d`$ gives the assertion without truncation. In the marked-hexagon construction the cases other than an annulus involve a marked face touching the rim. Alternatively count their middle pieces directly: they are **discs** of bounded perimeter, with no mark on them and only a bounded number of rim instructions. Their critical mass at size $`b`$ is $`O(b^{-5/2})`$, so they are negligible in this alternative. $`\square`$

Thus (12) has two qualitatively different contributions: a large last disc gives $`0.3593666\ldots`$, and a large annulus gives $`0.3262626\ldots`$. The width $`r-s`$ has finite mean under the unrestricted critical primitive law, although $`s`$ has infinite mean. Indeed $`d`$ is independent of the other prices under that law and has mean $`c_*D'(c_*)/D(c_*)=2`$, whereas $`b`$ has the heavy tail in (14) on a subpopulation of positive mass.

**Range of the probability interpretation.** As one application using [N, §4][N], take its terminal $`c_n`$ and integer $`j=j_n\le J`$ increasing to infinity. For the rare difference of the two tests at terminal time and unlimited prices, the probability is $`n^{-1/2}\Lambda_j(c_n)+O(n^{-1+\varepsilon})`$ in either clock with the choices there. If

```math
       j^{3/2}(1+\lambda)e^{\lambda/3}
                      =o(n^{1/2-\varepsilon}),
```

(11) therefore gives a relative equivalent. On conditioning on this difference, the corresponding limit assertions on the profile $`(\mathrm{form},s,r)`$ in Theorem 3 apply when their hypotheses on $`c_n,\lambda`$ hold. Indeed [N, (12) and the competing-pair estimate][N] give the same additive error uniformly on restriction to any set of profiles. No relative probability approximation beyond that range follows from the series alone.

## 6. Integer certificate

The following Python 3 calculation uses only the standard library. Each tuple contains the first 128 coefficients in $`v`$. The physical chord loop groups by types and the virtual recursion roots a cell at the closing side. In the check of (4), $`Q=72H\Lambda/c`$ and $`u,w`$ in the code denote $`1+v,1-v`$.

```python
from functools import cache
from itertools import combinations
N=128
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
def op(a,f):
    return A(T(f,a),P(tuple(2*i*x for i,x in enumerate(a)),u,inv(3)))
def group(word):
    U=tuple(range(len(word)))
    pair=lambda i,j: ''.join(sorted((word[i],word[j])))
    good=lambda i,j: word[i]!=word[j]
    rim={pair(i,i-1) for i in U}
    if 'u' in word: rim.add('uv')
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
def uncut(w):
    h=group(w)
    assert len(h)==1
    return h[frozenset()]
def join(a,b):
    D,E=group(a),group(b)
    return A(*(P(op(x,len(a)-2),y) for d,x in D.items() for e,y in E.items() if not d&e))
h2=uncut('abcabc')
J2=op(h2,4)
J3=op(uncut('abcabcabc'),7)
K=join('oabocdocd','oabodc')
L=A(join('uavbuvb','uavubv'),join('uavubvubv','uavb'))
Q=P(y,powr(z,3),A(T(4,J3),T(3,P(J2,J2)),T(36,P(z,A(P(z,K),L)))))
p=poly(4266,25272,-77247,-156072,616800,-573930,68256,48404,198122,
       -193528,27,53670,-9960,-6642,1848,138)
a=poly(2,10,-51,33,-4,-2)
assert P(w,h2)[:110]==P(powr(v,3),powr(u,8),a)[:110]
assert P(powr(w,4),Q)[:110]==T(12,P(powr(v,8),powr(u,5),p))[:110]
print('OK')
```

[F]: when-a-third-use-is-forced.md
[N]: the-first-negative-level-law.md
[R]: discs-with-a-cyclic-rim.md
[M]: multiple-caps-on-a-five-cycle.md
