# Independent noise of pinched fillings
## A second Brownian family and the competition term

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 在完全图上按随机顺序贴三角面，记录有多少三角圈可以用盘填起来。如果要求三角面不重用，却允许不同的边落在同一条边上，计数的波动会怎样变？在原先的尺度上，两个计数共用同一组布朗运动。把两者相减，再放大一层，会出现一组与原过程独立的布朗运动。要看清它，必须先扣掉比噪声还大的竞争项：同一个圈也许有两种填法。本文给出竞争项的代数闭式，包括一类看起来横穿了捏合点的三角圈。关键是，同一个捏合像有两种不同的球面复原；对于给定的三角圈，总有一种复原能把它变成普通的三角形边界。

## 1. The limit and its centring

Put independent uniform birth times on the triples of $[n]$ and take the complete graph as given. At $c$ include all faces born by time $p=c/\sqrt n$. A filling of a three-cycle is a simplicial triangulation of a disc with those three boundary names and arbitrary internal names in $[n]$. Each triangle must map nondegenerately onto a present face. At size $k$ there are $k$ internal positions and $2k+1$ triangles. Allow the bare triangle. Count three-cycles without ordering, fixing an order for each boundary when enumerating fillings.

Let $N_l(c)$ and $N_l^{\mathcal F}(c)$ count the circuits with some filling of size at most $l$ in which, respectively, all edge images are distinct or all face images are distinct. The former property implies the latter. Set
$$
   D_l(c)=N_l^{\mathcal F}(c)-N_l(c),\qquad
   l=0,1,2,\ldots,\infty .
$$
The last budget asks for mere existence in the stated family. In **uniform order** keep the first $\lfloor\binom n3 c/\sqrt n\rfloor$ faces instead, using the same random order. Neither question is about arbitrary null-homotopies.

Use the disc and pinch counts of [Luria–Peled, Theorem 2.1][LP] and [A, Theorem 1][A], with internal labels forgotten:
$$
 \begin{gathered}
 \Gamma=256/27,\qquad \rho=1/\Gamma,\qquad c_*=\sqrt\rho,\qquad
 z=c^2=t(1-t)^3,\quad 0\le t\le1/4,\\
 t_k=\frac{6(4k+1)!}{k!(3k+3)!},\qquad
 T(z)=\sum_{k\ge0}t_k z^k=\frac{1-2t}{(1-t)^3},\qquad
 H_l(c)=\sum_{0\le i\le l}(2i+1)t_i c^{2i},\\
 A_1(c)=\frac{c\,t^4(5-26t+48t^2-36t^3+9t^4-t^5)}
                 {2(1-t)^9(1-2t)^2}
       =\sum_{k\ge1}\alpha_k c^{2k+1},\qquad
 A_{1,l}(c)=\sum_{1\le k\le l}\alpha_k c^{2k+1}.
 \end{gathered}                                                     \tag{1}
$$
Thus $t_k$ counts shapes with specified boundary, dividing the labelled number by $k!$. We have $t_k\rho^k\asymp(k+1)^{-5/2}$ and $\alpha_k\rho^k=O((k+1)^{-3/2})$ by [I, (7)][I]. We give a nonnegative coefficient formula (5) for $L_l$ below.

**Theorem 1.** For some absolute $a>0$ put
$$
       c_n=c_*(1-n^{-a}),\qquad c=r c_n,\qquad 0\le r\le1 .
$$
In either time model, uniformly in $r,l$,
$$
              \mathbb E D_l(c)=n^{3/2}A_{1,l}(c)-nL_l(c)+o(n^{3/4}).
                                                                    \tag{2}
$$
Moreover, jointly with the centred edge-injective counts,
$$
 \begin{split}
 n^{-3/4}\{D_l(c)-n^{3/2}A_{1,l}(c)+n L_l(c)\}
     &\Longrightarrow \sum_{1\le j\le l}H_{l-j}(v)
                          W'_j(\alpha_j v^{2j+1}),\\
 n^{-5/4}\{N_l(c)-\mathbb E N_l(c)\}
     &\Longrightarrow \sum_{0\le j\le l} H_{l-j}(v)
                          W_j(t_jv^{2j+1}/6),\qquad v=r c_* .
 \end{split}                                                       \tag{3}
$$
Here the two families are mutually independent standard Brownian motions. **In uniform order delete only the $j=0$ summand of the second line.** The first line has the same limit in the two models, indeed their difference in this coupling tends to zero in supremum $L^1$. Use the Skorokhod space on $[0,1]$ with values in the convergent sequences with supremum norm, recording the limiting coordinate at $\infty$. The limits have continuous paths. One may use the exact means of $D_l$ in the first line.

At infinite budget the first limit is just $H_\infty(v)W'(A_1(v))$ in law. The gain from allowing pinches is zero before budget four. Our result loses distance from the threshold compared with [I, Theorem 1][I], which works at coarser error $o(n^{5/4})$ even slightly above $c_*$. It resolves a smaller fluctuation in the range stated here, not a continuation of that smaller fluctuation through the threshold.

**Theorem 2.** The competition term has the following closed form at infinite budget. Write $H=H_\infty(c)$, $T=T(z)$, and put
$$
 \begin{gathered}
 G_2=zT^3,\qquad G_1=T(T-1)-G_2,\qquad
 G_0=\frac{T-1}{zT}-T-2G_1-G_2,\\
 U_2(c)=\frac c2(1+z\partial_z)
              (G_0^2+4G_0G_1+2G_0G_2+2G_1^2).
 \end{gathered}
$$
Then, for $0\le c<c_*$,
$$
 \boxed{\displaystyle L_\infty(c)=cT(HA_1(c)+U_2(c))
                     +\frac{c^2}{2}(T^2-1)A'_1(c).}                \tag{4}
$$
The first terms are $\tfrac{35}{2}c^{10}+385c^{12}+\tfrac{22439}{4}c^{14}$. In particular the correction is not just the derivative term. As $c\uparrow c_*$ only that term diverges. Since $T(\rho)^2-1=295/729$, its leading singularity agrees with linearizing the argument shift in [I, (2)][I].

## 2. Three-cycles in a pinched image

A **list** is the set of required faces, not counting an added cap. For an edge-injective diagram call this an ordinary list; its vertices need not have distinct names. A triangular disc with all vertices distinct is called embedded. The size is read from the list length. A **pinch** in this paper has no extra name coincidences: take a simplicial sphere with a distinguished face, identify two nonadjacent vertices with exactly one common neighbour, and otherwise give all vertices distinct names; remove the distinguished face. The cap can be restored from the binary boundary of the list. All faces remain distinct. A size-$k$ pinch has $k+2$ different names.

For a positive-size ordinary list or a pinch, the cap is not a required face. In the capped image over $\mathbb F_2$ there is just one nonzero two-cycle, the whole sphere image: the faces upstairs are connected by crossing ordinary edges alone. Indeed a proper component would give a binary boundary on at most two edges of the sphere, necessarily zero, which is impossible. In particular the open list supports no nonzero cycle, and distinct lists for a given circuit never contain one another. The bare list obeys these last properties too.

Recall [A, §2][A]. A capped pinch has one edge $e=xy$ of degree four; all others have degree two. Its two possible lifts to a sphere split either $x$ or $y$ according to the two circles of its link. The two copies after splitting have the other endpoint as their unique common neighbour. In particular a pinch is not an ordinary list, even an ordinary list with vertex repetitions. We count **images** once: if $P$ runs over abstract pinches with cap preserved setwise, then $\alpha_k=\sum_{P:\, k(P)=k}1/|\operatorname{Aut}P|$; the number of named lists is $(n)_{k+2}\alpha_k$, with $(n)_i$ the falling factorial.

Every three-cycle $Q$ in the graph of the capped pinch lifts to an actual three-cycle in **some** sphere lift. If one of $x,y$ is missing, split that one. If both occur, split $x$; use the copy incident to the third vertex, which is also adjacent to $y$. Thus for any $Q$ there is a unique subset $A_Q$ of the open list with binary boundary $Q$. It is the image of the entire triangular cell away from the cap in such a lift, with the whole disc understood when $Q$ is the cap circuit. Uniqueness follows from absence of cycles on the open list. Let $a_Q=(|A_Q|-1)/2$ and let $r_Q$ be the number of the four face incidences of $e$ lying in $A_Q$.

Replace $A_Q$ by an embedded disc of size $i$ with fresh internal names off the entire capped image. The case $i=a_Q=0$ is excluded. This gives a filling of size $k-a_Q+i$. If $Q$ is the cap circuit it is just a new embedded disc. Otherwise one glues in the chosen lift. No unintended edge coincidences occur. In particular replacing a positive cell by the bare face is legal: any surviving face with that triple of names would use at least two actual rim edges, hence be the same rim bounding a single face on the cap side. This would require $Q$ to be the cap circuit. For the same reason a positive new disc has no old required faces, since all its faces contain an internal vertex.

The types can be read without choosing a lift. In the chosen lift the two edges over $e$ have zero, one or two incidences each inside the cell, with one precisely on the rim. At most one of the two is on the rim. Thus:

* For $r_Q=0,1$ neither split position is interior to the cell. Its interior names are private, and replacing it retains the pinch.
* For $r_Q=3,4$ the cell itself is a pinch and its exterior an embedded disc. Indeed both positions belong to the cell, at most one on the rim. Replacing it removes the doubling. This includes $Q$ the cap circuit, with the exterior then a single face.
* For $r_Q=2$ there is one whole doubled-edge preimage on each side, neither on the rim. Their common endpoint must be on $Q$, and the split positions lie one strictly inside each side. The replacement again gives an embedded disc.

Here a split position on the rim in the last case is impossible: its common neighbour is on the rim, and then their edge is a rim edge. In the first case a split position strictly inside would have supplied at least two incidences.

Define
$$
 \begin{split}
 L_l(c)=\sum_{P:\, k=k(P)\le l}\frac{c^{2k+1}}{|\operatorname{Aut}P|}
 \sum_Q w_Q\!
    \sum_{\substack{i\ge0,\ k-a_Q+i\le l\\ i+a_Q>0}} t_i c^{2i+1},
 \quad
 w_Q=\begin{cases}1/2&r_Q\le1,\\1&r_Q\ge2.\end{cases}
 \end{split}                                                       \tag{5}
$$
The inner index $Q$ is over actual triples in the abstract graph, not over orbits. This is a polynomial for finite $l$ and converges at every $c<c_*$ for $l=\infty$, by (1) and the polynomial bound on the number of triples. The factor $1/2$ will account for two orders of the same competition.

## 3. The closed form

First mark a $Q$ with $r_Q\le1$ and do not yet pick the replacement. Collapse its cell to one marked required face of a pinch. The inverse expansion into the face uses an arbitrary embedded triangular disc. The total generating function with the $c^{2k+1}$ weights, before the factor $1/2$, is $T c A'_1(c)$. Its part with $a_Q=0$ is $c A'_1(c)$. These products follow either by labelling distinct names and cancelling factorials, or by summing over marks before dividing by the exterior automorphism order. A prescribed boundary admits no nontrivial automorphism fixing its three vertices pointwise for the ordinary disc. The contribution to (5) is therefore $c^2(T^2-1)A'_1(c)/2$.

For $r_Q\ge3$ insert a pinch into a marked required face of an ordinary embedded disc, with the outer boundary retained, or into the bare face. This contributes $H A_1(c)$ before replacing the cell. To check the factors, for any fixed named inner pinch of size $j$ there are
$$
                      (2i+1)t_i(n-j-2)_i                           \tag{6}
$$
such extensions with outside size $i$, counting all possible outer circuits. Forbid the $j-1$ names off the inner rim. Among all embedded outer discs on the remaining names with a required face marked, divide their count by $\binom{n-j+1}3$ to prescribe its name triple by symmetry. The gluing gives just one list, not one per lift. The inverse collapse is determined by the inner list. Indeed the union of the two lists with the rim sealed on the appropriate sides recovers the same named exterior, and any unused interior names of the old cell are excluded. Dividing by $(n)_{i+j+2}$ and summing proves the product. All replacements are now allowed, giving an extra factor $cT$.

Here is the middle case $r_Q=2$. The endpoint on $Q$ is specified intrinsically; call it $x$. Order the other corners $a,b$. Split the other endpoint of the exceptional edge. We get two discs with boundary $xab$, one on each side, each with a marked internal neighbour of $x$. The subsets of $\{a,b\}$ also adjacent to the respective marked vertices must be disjoint. This is exactly the restriction that the two marks have no common neighbour other than $x$: the two interiors have disjoint names. Conversely such a pair of ordered discs with one face chosen as cap in the second gives a pinched image with $Q$ of the desired kind. The cap choice distinguishes the two sides, and splitting the endpoint outside $Q$ is forced. Forgetting the order of $a,b$ costs a factor $1/2$ in inverse-automorphism mass, since with the order the two discs are each rigid.

We compute by number of internal vertices. Let $G_i$ count one disc with an internal neighbour of $x$ marked and adjacent to a **specified exact subset** of size $i$ of the other corners. The three spokes to the corners give $G_2=zT^3$. The triangle on $xa$ and a marked common internal neighbour can be collapsed to the face at $xa$ in a nontrivial disc; conversely expand that face arbitrarily. This gives $G_1+G_2=T(T-1)$.

For the total let $Q_0(b)=\sum_{d\ge0}T_{d+2}(z)b^d$, where $T_j$ is the ordered polygon series by internal vertices, $T_2=1$ for the empty edge. Removing the face on a distinguished rim edge gives
$$
          Q_0=1+bQ_0^2+z\{(Q_0-1)/b-TQ_0\}.
$$
Indeed if the third vertex lies on the rim one obtains two smaller polygons. For an interior third vertex the newly exposed polygon must not contain the removed edge; otherwise a triangle along that edge and the original polygon would give the subtracted product. Removing the whole fan of faces at $x$ in a triangular disc gives a polygon of length $d+2$ for $d$ internal neighbours. Thus $Q_0(z)=T$ and $G_0+2G_1+G_2=zQ'_0(z)$, differentiating in $b$ only. The displayed identity gives $zQ'_0(z)=(T-1)/(zT)-T$.

The two discs together now give the four terms inside the definition of $U_2$. A second disc of size $j$ has $2j+1$ cap choices; by symmetry of the product one can replace this by one plus the total size, explaining $1+z\partial_z$. The open weight is $c$ times the size weight and we divide by two as above. The contribution to (5) is $cTU_2$. This proves (4); for example $U_2/c=15z^4+288z^5+3738z^6+O(z^7)$. The boundedness statements follow from $T'(z)=(1-t)^{-6}$ and (1), or the positive coefficients there. $\square$

## 4. Short lists and a meeting estimate

Take $a>0$ sufficiently small. In the estimates put
$$
       b=\lceil n^{2a}\rceil,\qquad
       c_0=c_*(1-n^{-a}/2),\qquad p_0=c_0/\sqrt n .
$$
We work through $c_0$ to leave a margin for the time change. In this proof $b^C$ denotes a fixed polynomial bound; the absolute exponent may increase from line to line, independently of $a$. We need only finitely many such bounds and choose $a$ small enough that all final errors of size $n^{1/2} b^C$ are $o(n^{3/4})$ and the geometric series below converge. No choice of $a$ depends on moment orders used later at fixed diagram sizes.

At each circuit and budget let $X_T$ count the present pinches, $Y_T$ the present ordinary lists, both cut at size $\min(l,b)$. Write $X=\sum_T X_T$. For readability the index $T$ here denotes a circuit, not the function $T(z)$. Then
$$
  \mathbb E\sup_{c\le c_0,l}
   \left|D_l(c)-\sum_T\mathbf1_{\{X_T>0,\ Y_T=0\}}\right|
                      \le C n^{1/2} b^C .                           \tag{7}
$$
To see this, the expected number of face-injective diagrams of size $k$ is at most $n^{5/2}t_k c_0^{2k+1}$. The sum beyond $b$ is smaller than every inverse power of $n$. Through $b$, diagrams with at most $k+1$ different names cost an additional factor $O((k+3)^4/n^2)$ by requiring two independent equalities. Counting those present at the final time suffices.

It remains to check a disc with one pair of equal names at a time when the bare face is absent. Cap it and let $u,v$ be the two equal-name positions. They are nonadjacent. No common neighbour gives an ordinary list, and exactly one gives a pinch. For two or more common neighbours take the sector containing the cap between two consecutive paths of length two from $u$ to $v$. This is a closed disc with rim $u,w,v,w'$: the paths are internally disjoint on the sphere. Keep just this sector, identify $u,v$ and glue each of the two pairs of sides meeting at $w,w'$. The result is a sphere: the boundary sectors become circular links, and edges and vertices decrease by two and one respectively. It is simplicial. Any other repeated edge would require a further path of length two in that sector; the two boundary paths were consecutive. No faces coincide by face injectivity and absence of the cap. Thus deleting the cap supplies an ordinary filling of no larger size. This proves (7), including all intermediate times.

### Meeting a fixed set of faces

Here and below weight a set of distinct faces by $p_0$ to the power of its size. Given an old set $Q'$ of at most $10(b+1)$ faces, charge a new list only for its required faces off $Q'$. Let $\beta$ be the dimension of the absolute binary two-cycle space of $Q'$. We will also use the dimension increase $\Delta\beta$ on adjoining the list. The following estimate holds with or without an extra factor $2^{\Delta\beta}$ in the charge.

* With **free circuit** take lists of either type meeting $Q'$ in at least one required face. The total charge is at most $2^\beta b^C$.
* With **fixed circuit** first adjoin its cap to $Q'$ for the counting argument, whether or not it is a present face. For positive-size lists this changes no charge; a bare list is charged on the original set. Positive-size lists with at least one new required face cost in total at most $2^\beta b^C/\sqrt n$, without any meeting requirement. Here one can use the dimension of the enlarged old set, at most one higher than before. Lists using only old required faces number at most $2^\beta$ for a fixed boundary, by binary linear algebra.

More precisely, for positive-size lists the contributions in the first and second bullets, excluding the all-old case in the second, come in classes with integers $h\ge1,D,t'\ge0$ and $\iota=1,0$ respectively, at cost at most
$$
                 2^\beta n^{\iota/2}
                      (b^C/\sqrt n)^{h+D+2t'}.                      \tag{8}
$$
In the leading class $h=1,D=t'=0$, the white faces specified below form one triangular disc with **all** interior names fresh and distinct. In the free case the cap counts as a white face, in the fixed case as a red one. A bare list meeting a free old set costs altogether $O(b)$; one on the prescribed circuit costs at most $p_0$ unless already old.

For the proof colour shared required faces red and new ones white, with cap convention as stated. The red list is nonempty and proper and its binary boundary is nonzero by §2. Write $m$ for its edge count on names, $h$ for the number of components of this boundary graph on incident vertices. It is simple even, so $m\ge3h$. Given the boundary, there are at most $2^\beta$ choices of red subset in the old set.

Choose a sphere lift of the new list. The number $m'$ of mixed edges upstairs is $m$ or $m+2$, the extra pair possible only over the doubled edge of a pinch. Even then its name pair belongs to an old face. Split the white fans at mixed vertices into separate visits, so the white pieces are planar surfaces with disjoint rims. Write $r'$ for the total number of rim walks, $r'-\ell$ for the number of pieces and $o$ for the number of interior positions. Every rim has length at least three, since its edges were distinct in the simple sphere. Euler's formula gives the number of new required faces and a nonnegative deficit:
$$
 w=2o+m'-2r'+4\ell-\iota,\qquad
 D=m'-2r'-h+\ell\ \ge\ (m'-3h)/3+\ell .
$$
This is the parity count of [I, §4.1][I]. In particular $m'\le3(h+D)$. An interior position is a hit if it uses an old name or one already assigned to an earlier interior position, in a fixed order. Their number is $t'$.

Choosing the boundary in the old graph, the optional doubled pair, the walks with their orders and orientations, and the grouping of rims costs at most $b^{C m'}$, apart from $2^\beta$. Rims are already named. By coning them with private vertices one gets simple spheres; marking and ordering the cone stars and using (1) costs at most $b^{C m'}\Gamma^o$ for all interiors. Indeed a piece with $j$ rims of total length $s$ and $o'$ interior positions gives a sphere on $o'+s+j$ vertices, with at most a polynomial per rim for the ordered marks. The possible size allocations and marking a white cap are absorbed as well. The names cost at most $n^o(C b^2/n)^{t'}$. No extra matching of red to white interiors is required: the named faces, with the cap distinguished, give the list itself. Since
$$
                 o-w/2=(\iota-h-D-3\ell)/2,
$$
multiplication by $p_0^w$ proves (8). Equality of indices $h=1,D=t'=0$ forces $m'=3,r'=1,\ell=0$, proving the leading description.

For the dimension assertion, a new cycle modulo old ones is determined by its restriction to the new faces. It is constant across their ordinary common edges not already in the old complex. In the white dual graph, start with $r'-\ell$ components, delete the white cap if present, and cut the possible exceptional pair of edges and all old edges. The latter edges between white faces have both endpoints in the $O(m'+t')$ white positions with old names. By planarity in the lift there are only $O(m'+t')$ such edges. There are thus $O(h+D+t')$ components after these cuts. This bounds the dimension increase, as required. For a fixed cap, adding it earlier rather than later changes the dimension bound by at most one. This completes the meeting estimate.

## 5. Which competitions survive?

Start with a pinch and compare it with a **different** pinch or ordinary list on the same circuit, truncated as in §4. Call this an ordered pair. Say the pair is principal if it is one of the replacements of §2, including the bare competitor on the whole circuit.

In the fixed-circuit count off the first list, all positive-size competitors have a new required face by noncontainment. Every leading comparison in (8) is principal. Indeed the triangular rim of the new white disc is a three-cycle $Q$ of the old capped graph. The rest of the new list, with its cap, is a subset of the old capped list with binary boundary $Q$ and containing the cap. Its complement in the old capped list is thus exactly $A_Q$. The white interiors are fresh by $t'=0$. Conversely in a principal comparison the new disc is exactly the set of new required faces; the bare substitution for a positive cell is also new by §2. This determines $Q$ uniquely by taking the binary boundary of the new faces. For a comparison of two pinches, being principal is symmetric: $r_Q\le1$ leaves the same pinch outside, and the old cell has fresh interior relative to the other list. There is no factor of two for lifts in either assertion.

Let $V_l(c)$ count present principal ordered pairs through $\min(l,b)$ with weights $1/2$ for two pinches and one for a pinch and an ordinary list. The first list weights sum to $O(n^{3/2})$ by (1). From (8) and the bare comparison,
$$
 \mathbb E V_\infty(c_0)\le n b^C,\qquad
 \mathbb E\#\{\text{nonprincipal ordered pairs at }c_0\}
                              \le n^{1/2} b^C .                    \tag{9}
$$

A principal pair has cycle dimension exactly one on the union of its **required** lists. Their binary difference gives a cycle. The first list has none, and a cycle on the union restricted to the fresh disc is constant across its interior edges, since they all contain a fresh name. Thus the increase is at most one, including when the fresh disc is a single triangle. The union cannot contain a third list for this circuit: there are only two binary fillings of this boundary inside it. The fixed-circuit estimate therefore gives total expected charge at most $n^{1/2}b^C$ for principal pairs accompanied by a third list at the terminal time. A third bare list, when possible, costs $p_0$.

For each circuit and budget the excess of $X_T$ over $\mathbf1_{\{X_T>0,Y_T=0\}}$ is at most $\binom{X_T}2+X_TY_T$. It equals that expression whenever there are at most two lists. The error on replacing this excess by the principal-pair count is bounded by twice the nonprincipal-pair count plus twice the principal-pair count with a third list. These bounds at the terminal time with the full truncated budget work simultaneously. By (7) and (9),
$$
          \mathbb E\sup_{c\le c_0,l}|D_l(c)-X_l(c)+V_l(c)|
                                   \le n^{1/2} b^C .                 \tag{10}
$$

For the means, writing $l'=\min(l,b)$,
$$
 \begin{split}
 \mathbb E X_l(c)
    &=\sum_{k\le l'}\alpha_k(n)_{k+2}p^{2k+1}
      = n^{3/2}A_{1,l}(c)+O(n^{1/2} b^C),\\
 \mathbb E V_l(c)
    &= n L_l(c)+O(b^C).
 \end{split}                                                       \tag{11}
$$
Indeed each summand in the truncated (5) acquires a multiplier $(n)_{k+2+i} n^{-k-1-i}=n(1+O(b^2/n))$, as the new disc uses $i$ fresh names. This counts all sizes of replacements, not just those reducing the cost. Truncation outside $l'$ has negligible cost: $k>b$ or $k+i>b$ gives exponential suppression in $b n^{-a}$ by (1) and the bound $O((k+2)^3)$ for the number of three-cycles. These tail bounds hold also for the first derivatives, since coefficients are nonnegative and the additional power factors are polynomial.

Finally the fluctuations of $V$ are small. The sum of union weights of two principal pairs with at least one shared required face is at most $n b^C$. Given the first pair, the second has one constituent meeting its union. Choose that constituent first by the free-circuit estimate (8), including the bare case. Then choose the other constituent by the fixed-circuit estimate on the enlarged set, now allowing all-old lists. The possible factor $2^{\Delta\beta}$ from the first choice has been budgeted in (8), and the initial dimension is one. This proves the bound by (9); the two constituents and their order determine the pair.

For any partition into time and budget rectangles, the sum of variances of the rectangular increments of $V$ is at most that same bound. Each pair contributes one nonnegative jump with weight at most one; disjoint required sets are independent, and simultaneous jumps into a common rectangle can be charged only once. On the dyadic grid of mesh at most $n^{-10}$ in rescaled time and unit final mesh on budgets through $b$, the maximum of the absolute centred rectangular increments at any two fixed subdivision levels has squared $L^2$ norm at most $n b^C$. Decompose each prefix into at most one rectangle per pair of levels and use the triangle inequality. Monotonicity at fixed budget gives the bound off grid too, adding the largest expected fine increment, at most $O(b n^{-10})\mathbb E V_\infty(c_0)$ by the degrees of the monomials. Hence
$$
       \left\|\sup_{c\le c_0,l}|V_l(c)-\mathbb E V_l(c)|\right\|_2
                                         \le n^{1/2} b^C .          \tag{12}
$$

## 6. The surviving random terms

For any nonempty subset $I$ of a pinch list, write $\mu(I)$ for the number of names used minus half the number of faces. Then
$$
             \mu(I)\ge3/2,\qquad
       \mu(I)=3/2\quad\Longleftrightarrow\quad I
                              \text{ is itself a pinch list}.       \tag{13}
$$
In a sphere lift the set is proper. Its numbers of vertices, edges and faces satisfy $3F\le 2E-3\le6V-15$, by binary boundary and planarity. At most one vertex is lost to identification. Equality requires both split positions and equality in both inequalities. In the sphere the selected faces must therefore triangulate an entire triangular disc away from the cap: the planar graph is maximal and all but one of its complementary triangles are taken (the single-face case cannot use both split positions). At most one split position lies on its rim, so at least one is interior and its common neighbour with the other belongs to the disc. The edge from the other position to that neighbour belongs to the disc too: either one end is interior or it is a rim edge. Thus the cell is pinched. Conversely every pinch has the displayed weight. A core $I$ in (13) collapses to a face of an embedded disc, by §2, and has exactly the extensions (6).

Use the orthogonal martingales of [CLT, §7][CLT]. For a triple $e$ with birth time $U_e$, a set of triples $I$, and the collection $\mathscr P_j$ of all named pinch lists of size $j$, put
$$
 M_e(c)=\frac{\mathbf1_{\{U_e\le p\}}-p}{1-p},\qquad
 M_I=\prod_{e\in I}M_e,\qquad
 Z_j(c)=n^{-3/4}\sum_{I\in\mathscr P_j}M_I(c).
$$
The filtration reveals births up to the current time. The remaining times are conditionally independent uniform on the remaining interval. Thus the products are martingales, different supports are orthogonal even at different times, and $\mathbb E M_I(c)^2=(p/(1-p))^{|I|}$.

Expand the face indicators of $X_l$ as $p+(1-p)M_e$. After centring, the part of $n^{-3/4}X_l$ from the equality supports in (13) is
$$
      \sum_{1\le j\le l'}(1-p)^{2j+1}Z_j(c)
               \sum_{i=0}^{l'-j}(2i+1)t_i (n-j-2)_i p^{2i}.         \tag{14}
$$
Here and below a centred variable means subtracting its expectation, so the empty support has been removed.

We bound the rest in supremum $L^2$. At each list size $k$ and nonempty subset size $s$ it has a scalar factor bounded by $n^{-3/4}p_0^{2k+1-s}$ multiplying a martingale sum. By Doob and orthogonality the squared supremum norm for this pair of indices is at most
$$
 C n^{-3/2}\sum_{P,P'\in\mathscr P_k}
     \sum_{\substack{I\subseteq P\cap P',\ |I|=s\\ I\ {\rm not\ a\ pinch}}}
                     p_0^{4k+2-s},                                 \tag{15}
$$
using $(1-p_0)^{-s}=O(1)$. For an intersection of size $u>0$, proper subsets altogether cost a factor at most $(1+p_0)^u-1=O(b/\sqrt n)$ against the union weight. For the whole intersection use the free-circuit count (8) for $P'$ off $P$. In its leading case the white disc including the cap of $P'$ has triangular rim, with all interior names fresh and distinct. Thus if it has $o$ internal positions, passing from $P'$ to the intersection removes exactly $o$ names and $2o$ required faces. The whole intersection has weight $3/2$ in (13) and was retained. All other cases cost at most $b^C/\sqrt n$ per first list by (8). Summing the bounds (15) over the indices and using Cauchy over at most $O(b^2)$ indices proves that the omitted part has squared joint supremum norm $O(b^C/\sqrt n)=o(1)$.

### Infinite budgets

Replacing the two multipliers of $Z_j$ in (14) by $H_{l'-j}(c)$ incurs relative error $O(b/\sqrt n+b^2/n)$ on nonzero coefficients. This is negligible even by triangle inequality over $j\le b$, since
$$
 \left\|\sup_{c\le c_0}|Z_j(c)|\right\|_2^2
      \le 4n^{-3/2}\alpha_j(n)_{j+2}(p_0/(1-p_0))^{2j+1}
      \le C(j+1)^{-3/2}.                                           \tag{16}
$$
But the square roots of these bounds are **not** summable. To control the price cutoff use a second maximal inequality. For $m$ dyadic, in the block $m\le j<2m$ restricted to $j\le b$, the $L^2$ norm of the largest absolute prefix sum of $Z_j$, also maximized over time, is at most
$$
                         C\log(2m)m^{-1/4}.                         \tag{17}
$$
Indeed each prefix is covered by at most one dyadic interval per level. At a fixed level use the sum of squared maximal bounds for the interval sums, applying Doob in time and orthogonality at the endpoint. This gives the square root of a constant times $\sum_{m\le j<2m}(j+1)^{-3/2}$ per level. By summation by parts, multiplication by the nonincreasing nonnegative sequence $H_{l'-j}(c)$ (zero beyond $l'$) costs only a bounded factor. The bounds (17) are summable over dyadic blocks. For each fixed $j$ the multiplier $H_{l'-j}(r c_n)$ approaches $H_{l-j}(r c_*)$ uniformly in $l,r$ wherever $j\le l$, by the uniform convergence of the series for $H_\infty$ on $[0,c_*]$. The same maximal estimates hold for the Brownian series in (3). In particular it converges uniformly almost surely and in supremum $L^2$, with continuous paths in the convergent sequences.

### Independence and the two clocks

For fixed finitely many indices take the $Z_j$ jointly with the embedded disc kernels of [CLT, (22)][CLT], normalized there by $n^{-5/4}$. Distinct supports are orthogonal, including across types by (13) and the embedded weight $5/2$. The limiting covariance within one index is the claimed time at the earlier parameter, by the exact variance formula in (16) before applying Doob. For higher cumulants, at fixed sizes and fixed order $h\ge3$, only tuples connected by shared faces contribute. The absolute unnormalized summand for any such tuple is at most $C_h p_0^f$ for union size $f$, with the constant also depending on the fixed sizes: every used face costs at least one absolute first moment in each product of moments where it appears, and the factors are bounded.

If the tuple contains a pinch, put one first and then adjoin the rest in connected order. Each pinch overlaps in a nonempty subset of weight at least $3/2$ by (13), and each embedded disc overlaps in weight at least $5/2$ by the planar argument before identifying any vertices. Additional shared names can only decrease the union weight. Thus the whole union has weight at most $3/2$, and the finitely many identification patterns cost altogether $O(n^{3/2-3h/4})$ after normalization. For only embedded discs use $O(n^{5/2-5h/4})$. This proves joint Gaussian finite-dimensional convergence with the stated independence.

For each fixed pinch index the variance has uniformly bounded derivative and fourth cumulants of increments are $O(n^{-3/2})$ by the same argument. On each of $M$ equal time intervals the fourth moment of the maximum increment from its left endpoint is $O(M^{-2}+n^{-3/2})$ by Doob. Summing over intervals and taking $n\to\infty$ then $M\to\infty$ gives a vanishing time modulus in $L^2$. Together with (17), (14)–(16) this gives the first functional limit for the centred $X$ and the same modulus on the slightly longer interval through $c_0$. The second line follows jointly from the embedded-kernel approximation in [CLT, §§6–7][CLT], restricted to our interval; its original upper endpoint also tends to $c_*$. Equations (10)–(12) give (2)–(3) for the independent clock.

Finally let $\hat c$ be $\sqrt n$ times the order statistic at rank $\lfloor\binom n3 c/\sqrt n\rfloor$, taking zero at rank zero. As in [CLT, (27)][CLT], $\|\sup_{c\le c_n}|\hat c-c|\|_2=O(n^{-5/4})$, and the probability of leaving the interval through $c_0$ is smaller than every inverse polynomial by a binomial tail bound. The bound also follows by applying Doob to the sum of the one-face martingales up to $c_0$ and using the exact rank identity. The deterministic centring in (2) has derivative bounded by $n^{3/2} b^C$ there by (11) and its tail bounds. Its change is therefore negligible in supremum $L^1$ after division by $n^{3/4}$. For the stochastic part use the time modulus just proved and the supremum errors (10)–(12). Off the time margin one need only bound the actual counts by $\binom n3$ and use the deterministic centring on the original interval. Thus the normalized first lines in (3) differ by $o(1)$ in supremum $L^1$ under the coupling. For the edge-injective line [CLT, §8][CLT] subtracts exactly the limiting $j=0$ process. This proves Theorem 1. $\square$

## References

* [A] [Counting pinched discs in closed form][A], §§1–2,6.
* [I] [The pinch shift in the Brownian window][I], §§1–2,4.1.
* [CLT] [A Brownian clock for triangular fillings][CLT], §§6–8.
* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.

[A]: pinched-discs-in-closed-form.md
[I]: the-pinch-shift-in-the-brownian-window.md
[CLT]: brownian-clock-for-triangular-fillings.md
[LP]: https://arxiv.org/pdf/1806.03351#page=3
