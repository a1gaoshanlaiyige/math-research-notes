# Counting pinched discs in closed form

*Research manuscript · 12 December 2026. Not externally refereed. No priority claim is made.*

**中文导读。** 把一张三角剖分圆盘中两个点捏在一起，所得图形可能有两种不同的复原方法。我们按捏完后的像计数。关键是把盘临时封成球，沿两点间所有长度为二的路剪开，得到一圈可独立填充的四边形。只有一条路和恰好两条路时各有一个例外；在总生成函数中，两个例外恰好抵消。这样，随机二维复形里“能缩却没有嵌入填盘”的第一项修正可以直接代公式计算。本文的枚举不依赖随机复形的阈值论证，也不能代替对那一论证的审查。

## 1. The image count

Triangulations below are finite simplicial complexes. Start with a triangulated disc having triangular boundary and $k\ge1$ internal vertices. Identify one unordered pair of vertices, keeping the boundary vertices distinct, the faces distinct and nondegenerate, and losing at most one edge. Keep the resulting **image** $P$, with the boundary circuit distinguished setwise. Let $A_i$ count the isomorphism classes losing exactly $i$ edges, with the weights
$$
 A_i(c)=\sum_P\frac{c^{f(P)}}{|\operatorname{Aut}_\partial P|},
 \qquad A=A_0+A_1.
$$
Here $f(P)=2k+1$ counts the triangular faces and the automorphisms must preserve the distinguished circuit, but may permute its vertices.

**Theorem 1.** Put $z=c^2=t(1-t)^3$, using the branch $t(0)=0$. Then
$$
 \boxed{\displaystyle
 A(c)=c\,\frac{t^4(5-2t)}{2(1-t)^5(1-2t)(1-4t)}.}                \tag{1}
$$
The two contributions separately are
$$
\begin{aligned}
 \frac{A_0(c)}c
 &=\frac{t^5(14-70t+120t^2-76t^3+9t^4)}
 {2(1-t)^9(1-2t)^2(1-4t)},\\
 \frac{A_1(c)}c
 &=\frac{t^4(5-26t+48t^2-36t^3+9t^4-t^5)}
 {2(1-t)^9(1-2t)^2}.
\end{aligned}                                                     \tag{2}
$$
These are formal identities and hold for $0\le c<c_*=\sqrt{27/256}$ with $0\le t<1/4$. As $h=1-c^2/c_*^2$ decreases to zero,
$$
 A_1(c)\longrightarrow \frac{1990}{3^9}c_*,
 \qquad
 A(c)=\frac{\sqrt2}{72\sqrt h}-\frac{19\sqrt3}{216}+O(\sqrt h).   \tag{3}
$$

**Application.** In the Linial–Meshulam model the graph on $[n]$ is complete, with each triangular face present independently with probability $p$. Let $C$ count the null-homotopic triangular circuits and $D$ those bounding an embedded triangulated disc, including a single face. The enumeration evaluates the series in [S, Theorem 1][S] and [W, (10)][W]. In particular, **using** the probabilistic estimate in [W], if $c=p\sqrt n$, $h\to0$ and $h\ge n^{-a}$ for the positive constant there, then
$$
 \frac{C-D}{n^{3/2}}-\frac{\sqrt2}{72\sqrt h}
      \ \xrightarrow{\ \mathbb P\ }\ -\frac{19\sqrt3}{216}.
$$
This follows because the normalized error in [W, (10)] is $O_{\mathbb P}(n^{-1/3})$, not merely small relative to the diverging term. The proof of Theorem 1 below is independent of that application.

## 2. Why one type counts once and the other twice

Cap the disc by filling its boundary circuit with a new triangular face. This gives a sphere with $k+3$ vertices, $3k+3$ edges and $2k+2$ faces. The cap was not a face before, since $k>0$. An admissible pair is nonadjacent, and its two vertices have either zero or one common neighbour: for a nonadjacent pair the number of edges lost is precisely the number of common neighbours. Conversely these conditions suffice. The pair cannot be contained in any triangle, and a duplicated face would require two common neighbours. This applies to the cap too, so in the image the marked boundary is **not** already a face. Adding or removing the distinguished cap is therefore reversible.

For an unmarked capped image of either type, **every** face can be chosen as the cap. Indeed choose a lifting sphere with its pair. Exactly one face lifts the desired cap, no two vertices of that face are identified, and deleting it before taking the quotient gives the desired disc. By orbit-stabilizer, the weight $1/|\operatorname{Aut}|$ of the capped image is thus multiplied by $2k+2$ when marking a face. No orientation or order is chosen. After deleting that face the weight in $c$ is $c^{2k+1}$, **not** $c^{2k+2}$.

If there is no common neighbour, the link of the merged vertex is the disjoint union of two circles and all other links are circles. Splitting these two fans recovers the sphere with its unordered pair. This is canonical, including for automorphisms exchanging the two fans.

Suppose now that the pair $u,v$ has exactly one common neighbour $w$. The capped image has Euler characteristic two. One edge $e$ has degree four in the faces; all others have degree two. Write $m$ for the merged vertex, so $e=mw$. Faces are connected by adjacency across the ordinary edges alone. Otherwise in the original sphere a nonempty proper component would have mod-two boundary supported on the forest $uw,wv$. This is a one-cycle, hence zero, impossible since on a triangulated sphere a mod-two two-cycle containing one face contains every adjacent face and thus every face.

Both endpoints of $e$ have links consisting of two circles meeting only at the other endpoint. For $m$ these are the links of $u,v$ meeting at $w$; for $w$ they arise by identifying $u,v$ on a circle. The arcs on this circle have length at least three, by nonadjacency and uniqueness of the common neighbour. The two circles are intrinsic: cut the figure eight at its degree-four vertex.

**Either** endpoint can be split into two vertices according to the two circles in its link. This adds one vertex and a second copy of the edge, so Euler characteristic remains two. All edges have degree two, and the adjacency just proved survives. If a link were disconnected, separating all circular link components would give a connected closed triangulated surface of Euler characteristic greater than two. Connectivity follows by crossing the ordinary edges at interior points, away from any split vertex. Thus no further splitting is needed and we have a sphere. This is a simple triangulation: the only doubled edge now has distinct endpoints on the split side, no triangle repeats, and all other edges are unchanged up to renaming. The two new vertices have only the opposite endpoint in common among their neighbours. No other lift is possible: the vertex to split is necessarily an endpoint of $e$, and splitting it into vertices with circular links forces exactly the two circles described above.

Consequently spheres with a pair of this kind correspond to their images **with one endpoint of $e$ marked**. The correspondences in both directions commute with isomorphisms: an automorphism preserving the endpoint lifts by permuting its two circles, and the induced action downstairs is faithful since every triangle has a unique lift. Forgetting the endpoint divides the total inverse-automorphism weight by two, even if the endpoints are exchanged by a symmetry. This is a count of two choices over a fixed image, not necessarily two nonisomorphic lifts. For a related distinction for the projective plane, see [Hidden involutions, §3][H].

## 3. Cut along all the two-edge paths

Let $T(z)=\sum_{k\ge0}a_k z^k$ count triangulations of a disc with three specified boundary vertices, by number of internal vertices. By Tutte's formula, as in [Luria–Peled, Theorem 2.1][LP],
$$
        a_k=\frac{6(4k+1)!}{k!(3k+3)!},\qquad
        T=\frac{1-2t}{(1-t)^3},\qquad z=t(1-t)^3.                  \tag{4}
$$
The stated labelled count there is divided by $k!$: fixing the boundary pointwise fixes each successive triangle across a known side. To check the parametrization, the derivative in $z$ is $(1-t)^{-6}$, with coefficients $(k+1)a_{k+1}$ by Lagrange inversion. The constant term is one. For background on a general two-point problem for triangulations see [Guitter][G]; below we need the multiplicity of the common neighbours for simple triangulations.

**Sectors.** In a quadrilateral disc with four specified corners in order $a,x,b,y$, call $a,b$ the poles. Continue to count only interior vertices. Let $Q$ forbid the diagonal $ab$, and let $P$ impose in addition that no interior vertex is adjacent to both poles. Then
$$
       Q=\frac{T-1}{z},\qquad
       Q=\frac{P}{1-zP},\qquad
       P=\frac{T-1}{zT}.                                          \tag{5}
$$
For the first formula remove the triangle on side $ab$ of a nontrivial triangular disc with boundary $a,b,y$. Its third vertex $x$ becomes the fourth corner and the edge $ab$ is removed. Conversely add the missing triangle and its side. For the second, cut along all paths $a,u,b$ with $u$ interior. These arcs, disjoint except at the poles, have a linear order between the two boundary paths. Each new separator adds one internal vertex; successive regions are independent $P$-discs. No two regions can double an edge other than a glued side, since $ab$ is forbidden and the successive middle vertices are distinct. In a $P$-disc the subclass containing $xy$ has series $T^2$: the diagonal cuts off two triangular discs and prevents every interior two-step path from $a$ to $b$.

Let $F_j(z)$ count triangulated spheres with an **unordered nonadjacent pair** having exactly $j$ common neighbours, by *all* vertices, with weight the reciprocal order of the pair stabilizer. We only need to enumerate $j\ge1$. Put $X=zP=1-1/T$.

**At least two common neighbours.** We claim
$$
 F_j=\frac{z^2}{4j}
       \left(X^j-\mathbf 1_{\{j=2\}} z^2T^4\right)
       \qquad (j\ge2).                                              \tag{6}
$$
Choose an order of the poles, an orientation of the sphere and a starting neighbour. Cutting along all $j$ two-step paths gives a list of $j$ sectors, with the two sides distinguished by the orientation and the direction from the first pole to the second. Conversely the list determines the decorated sphere. Each of the $j$ common neighbours counts once, besides the poles and sector interiors. The decoration has trivial stabilizer, since it specifies the starting path and a side, hence an ordered triangle by the face incident to its first edge on that side. Thus even for $j=2$ the divisor is $4j$. The only obstruction to simplicity is when $j=2$ and **both** sectors use the same diagonal joining the two middle vertices. Subtract the product of their two $T^2$ series. When $j\ge3$ every unordered pair of consecutive middle vertices occurs in only one sector. A repeated face with all its vertices on the cuts would also require the forbidden pole diagonal or a doubled middle diagonal.

**A unique common neighbour.** Here cutting along the one path gives a quadrilateral, with its two middle vertices $x,y$ copies of a single vertex. The series is
$$
 \begin{split}
 F_1&=\frac{z^3}4 R,\\
 R&=2P-Q-T^2+zT^4.                                                 \tag{7}
 \end{split}
$$
Indeed $ab$ and $xy$ are both forbidden and there must be no interior common neighbour of either opposite pair. For $a,b$ this is the specified uniqueness. For $x,y$ it is exactly the condition that gluing the two sides of the slit does not introduce an additional doubled edge. No two faces can then coincide: coincidence would require two common neighbours of $x,y$ joined by an edge, whereas only $a,b$ are available and $ab$ is forbidden. Gluing back the boundary paths gives a sphere (the two sides of a slit are identified); it remembers the order of the poles and a choice of side, giving the divisor four as above. Only three vertices lie on the path after gluing.

Among quadrilaterals without diagonals, the whole class has series $Q-T^2$, and the class forbidding an interior two-step path for one specified opposite pair has series $P-T^2$. Two interior paths for the two different opposite pairs must meet, hence use the same middle vertex. This vertex is then unique, joined to all four corners, splitting off four arbitrary triangular discs. Inclusion-exclusion gives $R=2(P-T^2)-(Q-T^2)+zT^4$.

## 4. Restoring the cap and extracting the series

Let $G$ count unmarked capped **images** by the number of vertices *before* the identification. The mass of all triangulated spheres on $k+3$ vertices is $a_k/[6(2k+2)]$ for $k\ge1$: a face and an order on it yield precisely the rooted triangular disc. Each such sphere has
$$
            \binom{k+3}{2}-(3k+3)=\frac{k(k-1)}2
$$
nonadjacent unordered pairs. By §2, we want all pairs with zero common neighbours and half the mass of those with one. Therefore
$$
 \begin{split}
 G&=\sum_{k\ge1}\frac{a_k k(k-1)}{12(2k+2)}z^{k+3}
                      -\frac12 F_1-\sum_{j\ge2}F_j,\\
 -\frac12 F_1-\sum_{j\ge2} F_j
   &=-\frac{z^3}{8}R+\frac{z^2}{4}\{\log(1-X)+X\}+\frac{z^4}{8}T^4\\
   &=\frac{z^2}{8}\{T-1+zT^2-2\log T\}.                            \tag{8}
 \end{split}
$$
In particular, the two exceptional terms involving $T^4$ cancel. To mark the cap and then remove it, use the operator
$$
      \mathcal M H=2c\,\frac{d}{dz}\left(\frac H{z^2}\right),
      \qquad z=c^2,
$$
sending $z^{k+3}$ to $(2k+2)c^{2k+1}$. We have $A_1=\mathcal M(F_1/2)$, $A_0=\mathcal M(G-F_1/2)$ and
$$
 \frac{A_1}{c}=\frac14(zR)',\qquad
 \frac{A}{c}=\frac{z^2T''}{12}+\frac14(T-1+zT^2-2\log T)' .       \tag{9}
$$
Primes here are in $z$. The two summands on the right for $A/c$ become
$$
       \frac{t^2}{2(1-t)^3(1-4t)},\qquad
       -\frac{t^2}{2(1-t)^5(1-2t)}.
$$
Combining them gives (1); differentiating $zR=2(1-1/T)-(T-1)-zT^2+z^2T^4$ gives (2). The radius in $z$ is at least $27/256$ by the crude bound $a_k\binom{k+3}2/6$ for either coefficient and (4). To check (3), put $v=1-4t$, so
$$
        h=1-(1-v)(1+v/3)^3=\frac23v^2+\frac8{27}v^3+\frac1{27}v^4.
$$
Then $v^{-1}=\sqrt{2/(3h)}+2/9+O(\sqrt h)$, and
$A/c=(2/27)(v^{-1}-59/9+O(v))$. This proves Theorem 1. $\square$

## 5. Small instances and a coefficient formula

Write $b_{i,k}=[c^{2k+1}]A_i$ and $b_k=b_{0,k}+b_{1,k}$. For $k\ge4$,
$$
          b_k=\frac12\left(
          5\binom{4k+1}{k-4}+
          \sum_{j=1}^{k-4} 2^{j+2}\binom{4k+1-j}{k-4-j}\right).     \tag{10}
$$
Indeed, changing variables in the coefficient residue gives
$$
 [z^k]\frac{H(t)}{1-4t}=[t^k]\frac{H(t)}{(1-t)^{3k+1}}.
$$
Apply it to (1), using $(5-2t)/(1-2t)=5+\sum_{j\ge1}2^{j+2}t^j$. The same rule applied to (2) gives each column below. The last column fixes the three distinct boundary labels in order and labels the remaining $k-1$ vertices of the **image**, not the $k$ vertices originally inside the disc. Its value is $6(k-1)!\,b_k$.

| $k$ | $b_{0,k}$ | $b_{1,k}$ | $b_k$ | labelled images |
|---:|---:|---:|---:|---:|
| 1, 2, 3 | 0 | 0 | 0 | 0 |
| 4 | 0 | $5/2$ | $5/2$ | 90 |
| 5 | 7 | $99/2$ | $113/2$ | 8,136 |
| 6 | 189 | 665 | 854 | 614,880 |
| 7 | 3,259 | 7,620 | 10,879 | 46,997,280 |

Here is a direct check of the first nonzero row. The two vertices to be identified each have degree at least three in the sphere and share at most one neighbour, requiring at least seven vertices in all. Equality forces degree three for each, and one common neighbour. Remove the two vertices and fill their link triangles. This gives a five-vertex sphere, necessarily a triangular bipyramid (its graph lacks just one edge, so both ends of that missing edge have degree three and are the poles). In reverse we subdivide two faces meeting at exactly one vertex. They have opposite poles and distinct base edges. All such choices are equivalent.

For example take base $abc$, poles $p,q$, subdivide $abp$ and $acq$ and identify the two new centres to $m$. The ten faces of the capped image are
$$
       bcp,\ cap,\ abq,\ bcq,\ abm,\ bpm,\ pam,\ acm,\ cqm,\ qam.
$$
The pairs $\{a,m\},\{p,q\},\{b,c\}$ are invariant: the first is the unique degree-four edge, the second the unique nonedge. Checking the list, exactly the even combinations of swapping the three pairs preserve it. Marking a cap gives mass $10/4$, as in the table.

## 6. Distance two in a uniform rooted sphere

The sector counts also retain the number of two-step routes. Choose a sphere triangulation with $k+3$ vertices uniformly up to isomorphism with an ordered face distinguished. Let $N_j$ count unordered nonadjacent pairs with exactly $j$ common neighbours. For every fixed $j\ge1$,
$$
 \begin{split}
 \mathbb E N_j &= k\lambda_j+O_j(1),\\
 \lambda_1&=\frac{3427}{486},\\
 \lambda_j&=\frac{81}4\left(\frac5{32}\right)^{j-1}
                 -\frac{256}{243}\mathbf1_{\{j=2\}} \quad (j\ge2).
 \end{split}                                                      \tag{11}
$$
In particular the expected number of vertices at distance exactly two from a uniformly chosen vertex of this sphere is $9475/486+O(1/k)$. The sampled vertex here is uniform among **all** vertices, not the first vertex of the ordered face. Also
$$
            b_k=\frac{a_k}6\left(\frac{k^2}2-\frac{121}{18}k+O(1)\right).
                                                                    \tag{12}
$$

For a proof, first consider $H(z,T)$ equal to one of the expressions $F_j$ or to $\sum_{j\ge2}F_j$, the latter written using $\log T$ as in (8). We claim, writing $\rho=27/256$ and $\tau=32/27$,
$$
         [z^n]H(z,T(z))=a_n\{\partial_T H(\rho,\tau)+O(1/n)\}.       \tag{13}
$$
Differentiate in $z$ and write the result as $B(t)=H_z+(1-t)^{-6}H_T$, evaluated at (4). This is analytic in $|t|<r$ for some $r>1/4$ by (5)–(7), with removable singularities at zero. By Lagrange inversion, for $N=n-1>0$,
$$
  [z^N]B(t(z))=\frac1N [u^{N-1}] B'(u)(1-u)^{-3N}.
$$
After dividing the coefficient on the right by $\binom{4N-2}{N-1}$, the multiplier of $[u^l]B'(u)$ is
$\prod_{i=0}^{l-1}(N-1-i)/(4N-2-i)$ for $l<N$, zero thereafter. This differs from $4^{-l}$ by $O(4^{-l}l^2/N)$ for $l\ge1$, by comparing the factors one at a time. Thus the normalized coefficient is $B'(1/4)+O(1/N)$. Do the same for $(1-t)^{-6}=T'(z)$. Since $dz/dt$ and $dT/dt$ both vanish at $t=1/4$, the ratio of the two derivatives in $t$ there is precisely $\partial_T H(\rho,\tau)$. This proves (13).

Finally $\mathbb E N_j=6(2k+2)[z^{k+3}]F_j/a_k$ by ordering a face. By (4), $a_{k+3}/a_k=\rho^{-3}(1+O(1/k))$, so $\lambda_j=12\rho^{-3}\partial_T F_j(\rho,\tau)$. Substitution gives (11). Applying (13) directly to the sum over $j\ge2$ gives the same constant as summing the geometric tail in (11); this avoids assuming a uniform error term in $j$. The total over $j\ge1$ is $9475/972$. Multiply by $2k/(k+3)$ for the asserted limit at a uniform vertex. For (12) subtract $\lambda_1/2+\sum_{j\ge2}\lambda_j=56/9$ times $k$, up to $O(1)$, from the nonadjacent-pair count $k(k-1)/2$. This is the mass correction of §2.

## References

- W. T. Tutte, *A census of planar triangulations*, Canadian Journal of Mathematics **14** (1962), 21–38. The precise labelled count used here is also [Luria–Peled, Theorem 2.1][LP].
- E. Guitter, [The distance-dependent two-point function of triangulations: a new derivation from old results][G]. Background only.
- [S] [Simple connectivity in the Linial–Meshulam model][S], §§1 and 7–8; [W] [A polynomial window for simple connectivity][W], §6. Companion manuscripts.
- [H] [Hidden involutions and integer corrections][H], §3. Comparison only.

[LP]: https://arxiv.org/pdf/1806.03351#page=3
[G]: https://arxiv.org/abs/1511.01773
[S]: simple-connectivity-threshold.md
[W]: simple-connectivity-window.md
[H]: hidden-involutions-and-integer-corrections.md
