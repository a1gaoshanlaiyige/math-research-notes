# Tangent and socle obstructions for one finite flat transfer

> **导读。** 第一个 Frobenius 层的厚度只剩相邻两个候选值。小的那个值对一般矩阵有时已经够了，但矩阵若真来自有限平坦代数里的乘法，还要看特殊纤维的结构。本文给出一项可数的必要条件：切空间和底层零化理想必须沿着相补的 Jordan 长度同时出现。在一个相对密度为一半的素数集合上，Gorenstein 特殊纤维一律不能达到较小值。结果不假设秩有界，也不把矩阵例子当成转移例子。本文为研究稿，未经同行评议。

## 1. Statement

Take the first-layer test of [L, §1] over a finite field of characteristic $p$: on the radical-valued points of smooth commutative formal Lie groups retain all pullbacks on finite algebras with radical of $D$-th power zero, and add one transfer along a finite flat map. The bound is required at both ends. At $2\le D\le p$ call the transfer *invisible* if it adds no condition for any pair of formal groups. Otherwise it cuts the tangent maps down to exactly those commuting with residual Cartier $F$. For formal Jacobians these are tests on relative $K_0$ with ordinary finite flat pushforward.

For $p\ge211$ the least sufficient thickness without restrictions is $W-2$ or $W-1$, where $W=\lceil\sqrt{12p}\rceil$, by [D]. Here we study the lower candidate and distinguish actual multiplication matrices from arbitrary matrices. We use the following papers.

* [L: *The leading constant for one finite flat transfer*](the-leading-constant-for-one-finite-flat-transfer.md).
* [D: *Two consecutive candidate thicknesses for a single transfer*](two-consecutive-candidate-thicknesses.md).
* [P: *Rank and thickness cannot both be small*](rank-and-thickness-cannot-both-be-small.md).
* [G: *Which Jordan lengths see the first nonzero Witt trace?*](jordan-gaps-and-the-first-nonzero-witt-trace.md).
* [M: *Raising a Jordan line by three and the moving matrix minimum*](raising-a-jordan-line-and-the-moving-matrix-minimum.md).

**Theorem.** Suppose
```math
       p\ge625,\qquad \Delta=W^2-12p\le W-4.                    \tag{1}
```
If a transfer at $D=W-2$ is not invisible, some local geometric special fibre $B_0$ has the following property. For some positive integers $H,n,r$,
```math
                  H+3n=W,\qquad p=nH-r,                         \tag{2}
```
write $b=\operatorname{rad} B_0$, and put
```math
      e=\dim b/b^2,\qquad t=\dim\operatorname{ann}_{B_0}(b),
      \qquad K(H,r)=\left\lceil\frac{H-2r-1}{2r}\right\rceil .
```
Then
```math
                 e\ge K(H,r),\qquad t\ge K(H,r)-1,\qquad
                 K(H,r)\ge3 .                                   \tag{3}
```
A more precise test on the locations of the two kinds of generators is given in §5.

In particular a transfer with Gorenstein geometric fibres is invisible here: an Artin local Gorenstein algebra has one-dimensional socle over its residue field. There is no analogous restriction on a general matrix in [M]. For example $p=641,\ W=88$ admits just $(H,r)=(46,3),(43,4)$, giving $K=7,5$, respectively. A non-invisible transfer at thickness 86 would require $e\ge5,\ t\ge4$ on one and the same component. Yet the moving matrix bound in [M, (1)] is attained at 85, enough for the purely numerical matrix condition after the switch in [D].

The primes in (1) have relative natural density $1/2$. Indeed $\Delta/W=(1-\{\sqrt{12p}\})(1+\sqrt{12p}/W)$, with second factor tending to 2. Apply [Bergelson, Kolesnik, Madritsch, Son and Tichy, Theorem 2.1](https://arxiv.org/pdf/1304.4641#page=3) to $\sqrt{12}\,x^{1/2}$, squeezing by fixed intervals. Moreover if $s=\lfloor W^2/12\rfloor-p=o(W)$, then $r\le s,\ H\sim W/2$ and both lower bounds are at least $(1-o(1))W/(4s)$, without asserting that a prescribed bounded slack occurs infinitely often.

## 2. The switched matrix and two flags

Split the residue fields, take local factors and use the criterion of [D, §2]. There are local rings $A,B$ with common finite residue field $k$, radicals $\mathfrak n,I$, and $B$ finite free over $A$. There is $x\in I$ with
```math
 X=m_x,\qquad
 S(X)=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p}\ne0
```
where the division takes place in the integral polynomial. We continue to write $B_0=B/\mathfrak nB$ before passage to a geometric point: the dimensions in (3) do not change. Let $h$ be the least index with $b^h=0$. We may arrange $\bar x^{h-1}\ne0$, extending the finite residue field if necessary. Indeed $h-1<p$, so polarization gives a nonempty open condition, to be intersected with the one from $S$. We have $\mathfrak n^{D-h+1}=0$ and $p\le h(D-h)$ by [D, (3)].

The monogenic case cannot occur: [P, (9)] with the single special chain of a tangent generator would give $p^2\le(7/2)pD+(8/27)D^3$, which with $D<\sqrt{12p}$ gives $\sqrt p<25$. Here the chosen $x$ is a tangent generator in the monogenic case and $D<p$, as required for that argument.

Use [D, §3] to factor $X=RT$ with $R:C\to B$ from a free module onto $I$ and $T:B\to C$; $R_0,T_0$ denote reductions modulo $\mathfrak n$. We recall the conclusions, writing $Y=TR$:
```math
 \begin{gathered}
 R_0 C_0=b,\qquad T_0(\operatorname{soc}B_0)=0,\qquad
 \operatorname{im}T_0=\operatorname{im}Y_0+kT_0(1),\\
 S(Y)=S(X),\qquad
        \mathfrak n^aY^b=0\quad(a+b\ge D-1).
 \end{gathered}                                                   \tag{4}
```
The letter $b$ in an exponent simply denotes an integer. The largest length of $Y_0$ is $h-1$: it is at most that by [D], and $T_0(1)$ starts such a chain since $R_0Y_0^{h-2}T_0(1)=\bar x^{h-1}\ne0$.

On $C_0$ put $J=Y_0$. Define a set of tangent lengths and a set of socle lengths by the strict changes in two flags:
```math
\begin{split}
 E_i&=(R_0\ker J^i+b^2)/b^2,\qquad
        \mathcal E=\{i\ge1:E_i\ne E_{i-1}\},\\
 F_j&=\ker J\cap\operatorname{im}J^{j-1},\qquad
 S_j=R_0(F_j)\cap\operatorname{soc}B_0,\qquad
        \mathcal S=\{j\ge1:S_j\ne S_{j+1}\}.
\end{split}                                                       \tag{5}
```
Thus $|\mathcal E|\le e,\ |\mathcal S|\le t$. Also $h-1\in\mathcal E$, since no vector mapping to $\bar x\bmod b^2$ is killed by $J^{h-2}$, as seen by applying $R_0$.

Choose a special Jordan basis, calling each starting vector a bottom and its last iterate a top. The tops split the flag $F_j$ compatibly with its intersections with $\ker R_0$ and $R_0^{-1}(\operatorname{soc}B_0)$. This is possible by choosing bases of $F_j/F_{j+1}$ adapted to the images of the two nested intersections and lifting within them. Keep $T_0(1)$ as a distinguished bottom; its top is in the larger intersection but not the smaller one. When $i\notin\mathcal E$, arrange that every length-$i$ bottom maps into $b^2$, subtracting elements of $\ker J^{i-1}$, which does not affect its top. Tops forming the chosen basis at each level guarantee a Jordan basis for any such choices of preimages.

Use the last-vector gauge of [L, §§3–4] over $A$, by a basis change reducing to the identity in these special coordinates; change $R,T$ accordingly. Thus the actual matrix shifts each non-top basis vector to the next. Its jumps from a length-$j$ top to position $u$ (bottom numbered zero) in a length-$i$ chain have matrices $q_{ij,u}$ in $\mathfrak n$, with $0\le u<\min(i,j)$. Empty blocks are permitted throughout.

## 3. A product of two almost maximal powers

Fix an order $3\le l\le D-h$, and set
```math
 H=D-l+1,\qquad H+l=W-1,\qquad H\ge h+1 .
```
Let $Z_{ij}$ be the block from length-$j$ bottoms to length-$i$ tops of $Y^{H-1}$. All these entries are in $\mathfrak n$ and
```math
                 \mathfrak n^{l-1}Z_{ij}=0.                     \tag{6}
```
The first assertion uses $J^{H-1}=0$, the second (4). Define
```math
 \mathcal C_H=\{h-1\}\ \cup\
                \{i\in\mathcal E:H-i\in\mathcal S\}.             \tag{7}
```
In particular $|\mathcal C_H|\le\min(e,t+1)$.

**Product lemma.** If $2\le i<H,\ j=H-i,\ i\notin\mathcal C_H$, then
```math
                     \mathfrak n^{l-3}Z_{ij}Z_{ji}=0.           \tag{8}
```
The product is matrix multiplication, not a claim about every separate product of entries.

**Proof.** For $\alpha$ an entry of $Z_{ij}$, take $a\in\mathfrak n^{l-3}\alpha$. Then $a\in\mathfrak n^{l-2}$, $a\mathfrak n^2=0$. From (4) the image of $aY^{H-1}$ lies in $\operatorname{soc}(A)\otimes\ker J$. After applying $R$ it is the image of
```math
                         a x^{H-1} R .
```
Since $x^{H-1}\in\mathfrak nB$, the element $a x^{H-1}$ already lies in $\operatorname{soc}(A)\otimes B_0$. It annihilates $I^2$ since $l-2+H-1+2=D$. Therefore $a x^{H-1}R$ takes values in $\operatorname{soc}(A)\otimes\operatorname{soc}(B_0)$, and vanishes on columns mapping into $b^2$ under $R_0$.

If $i\notin\mathcal E$, the length-$i$ bottom columns have that vanishing. If $j\notin\mathcal S$, the projection of $R_0^{-1}(\operatorname{soc}B_0)\cap\ker J$ to the length-$j$ tops in our splitting lies in $\ker R_0$. Indeed the extra quotient beyond the kernel tops is $S_j/S_{j+1}=0$. Thus in either case $a Z_{ji}$ is supported on length-$j$ tops in $\ker R_0$.

For a chain of that kind with bottom $v$ we have $X^{j-1}Rv\in\mathfrak nB$. Hence $Y^j v=T X^{j-1}Rv$ has its first-order part in $\operatorname{im}T_0$. Its length-$i$ bottom coordinates belong to $\mathfrak n^2$, since $i\ne h-1$ by (7) and (4) leaves just the distinguished bottom outside $\operatorname{im}J$. These coordinates are $q_{ij,0}$ on this column. As $i+j=H$, the linear part of $Z_{ij}$ is exactly $q_{ij,0}$: after the first jump there are $i-1$ shifts left. Thus these columns of $Z_{ij}$ lie in $\mathfrak n^2$. Their products with $\mathfrak n^{l-3}Z_{ji}$ vanish by (6); all other intermediate indices already gave zero by the preceding paragraph. This proves (8).

The same proof works with $\mathcal C_H=\{h-1\}$ if $x^{H-1}\in\mathfrak n^2 B$, because $a x^{H-1}=0$. It is important here to use the entries of the **whole** power in (6), not to give their individual linear terms an unwarranted extra annihilator.

## 4. The cubic relation at a missing length

We detail how (8) enters the moving calculation. At each order $2\le l\le D-h$ use all formal lengths $1,\ldots,H-1$, with last-vector variables as above and $H=D-l+1$. Assign step $i-u$ to $q_{ij,u}$. These are the variables in the descending-truncation proof of [L, §§3–4]. Call the letter forbidden if $v=H-j-i+u<0$; among the allowed letters discard also $v=0$. The latter are the linear terms of entries of $Y^{H-1}$, which are zero with $l-1$ outside factors by (4). The forbidden letters lift to entries of $Y^H$. The usual quadratic relations are the no-linear-part entries of $Y^H$ in degree two on allowed letters; they may be applied with $l-2$ outside factors since $H+l-2=D-1$.

Here is one additional relation, for $l\ge3$, at every $i\ge2$ outside $\mathcal C_H$. For a triple with vertices $i,j',k',i$ in matrix order and steps $b',c',d'$, impose the sum of the words satisfying
```math
                  b'+c'+d'=H,\qquad b'=i                       \tag{9}
```
using only $v\ge1$ and summing over the intermediate vertices as well as the steps. This is an entrywise matrix relation to leading order with $l-3$ outside letters.

To verify the lift, start with the length-$i$ bottom-to-bottom block of $Y^H$. It vanishes with $l-3$ outside factors: after multiplication by $\mathfrak n^{l-3}$ the output lies in $\operatorname{soc}(A)\otimes\ker J$, which has no bottom of length $i\ge2$. There are no terms below degree two. Its quadratic part is
```math
            \sum_{k\ge H-i}q_{ik,0}\,q_{ki,i+k-H}.
```
For $k>H-i$ the first factor is forbidden and the second has $v=0$. Subtract the full forbidden-letter lift times the second factor. The additional cubic terms still have a letter with $v=0$. At $k=H-i=j$ subtract the product in (8), whose quadratic part is precisely the indicated term, and whose extra cubic terms also have a letter with $v=0$. The original cubic part on $v\ge1$ is exactly (9), because the last jump must land at position zero on the final step. All corrections are homogeneous of weight $H$ on the three-letter relation. Discard any remaining forbidden or zero-$v$ occurrences using their full lifts as above.

For clarity, the products subtracted here are products of blocks with the intermediate multiplicities summed. They define formal path expressions independently of those multiplicities. Every correction evaluates to zero on the actual matrix with the indicated outside factors. Moreover every full correction just used includes an entry of $Y^H$ or of $Y^{H-1}$, so is zero on passing to the next and all smaller truncations. This last fact is needed for [L, §4]; mere equality at a single order would not suffice.

## 5. Detecting an edge

We recall the precise implication of the moving argument. Start with the sum of traces of one word per mixed necklace of length $p$ in the shift and the jumps. Its evaluation, after taking the multiplicity traces, is $S(Y)$. Suppose it has been rewritten to order $l$ by the preceding power corrections and cyclic rotations. At each step we may drop the lost largest formal length, since $H\ge h+1$ throughout. The expression still represents the universal necklace class at truncation $H$. If its order-$l$ part can be removed by the stated relations, subtract their full lifts to reach order $l+1$. This cannot continue past $D-h$, since $\mathfrak n^{D-h+1}=0$.

At a stage where it cannot be removed, [L, §3] gives
```math
        l=3\lfloor p/H\rfloor+1+[2(p\bmod H)>H].
```
Indeed non-removability with more relations implies non-removability with just the original relations. The first alternative would give $12p\le(W-1/2)^2$, contrary to (1). Hence
```math
         l=3a+2,\quad n=a+1,\quad r=nH-p>0,\quad H+3n=W .
```
Here $z=W-6n$ satisfies $12r=\Delta-z^2$. In particular
```math
        n-2r\ge(4+z^2-z)/6>0,\qquad
        H-6r\ge(4+z^2+z)/2\ge2 .
```
We have $H\ge12$ by (1) and $|z|\le\sqrt W$. In particular $a>2r-2$ and $l\ge3$.

As in [G, §8] and [M, §§2–3], ordinary duality gives a rotation-invariant tensor of closed $l$-strings on the allowed letters annihilated by each adjacent product. It is supported on $v\ge1$, kills (9) in all positions with fixed outside letters, and pairs nontrivially with the order-$l$ expression. The open-cut argument of [L, §3] uses only the original universal necklace class at $H$, so its image in the full cyclic homology is nonzero. We spell out how the resulting nonzero flow interacts with (9).

Use the comparison (5) of [G] and the $a$ caps of [M, §3]. In the convention of [M, (10)] there are two original outside letters, one reflected, and $a$ compressed triples. We measure the signed crossing by the last letter at any edge $q,q+1$ with $r\le q\le H-r-1$; the result is nonzero and independent of the edge by [G, §3]. One may use the representative before simultaneous reflection averaging: a nonzero class in coinvariants already requires the original class to be nonzero, and the successive caps into the degree-$2r$ flow line are injective. Every contributing path has $r$ steps of each orientation. Both outside letters cost at least one step. Thus at least one triple has output of length zero by $a>2r-2$.

Such a triple starts and ends at the same $i$, with step sum $H$. Its coefficient in [M, (9)] is $[d'=k']$ in the notation of (9): the inequalities $b'+j',c'+k',d'+i\le H-1$ give this directly. In pairing against the tensor it may be replaced by 1. In fact if $d'<k'$, the first pair has nonzero product, since $b'+c'>i,\ b'+c'+k'>H$. The sum over its factorizations is zero, with the third letter fixed. Likewise 1 may be replaced by $[b'=i]$: when $b'<i$ the last pair has nonzero product by $c'+d'>j',\ c'+d'+i>H$. These are precisely the multiplication rules [M, (5)]. Consequently (9) kills this contribution whenever $i\ge2$ is outside $\mathcal C_H$. This grouping is legitimate with several zero outputs: fix the first such triple, the outside letters and its endpoint and total, so all other factors of the flow calculation are fixed.

For $r+1\le q\le H-r-1$, any closed walk with $r$ steps of each orientation crossing that edge has all its vertices in $[q+1-r,q+r]$, in particular above 1. The nonzero flow therefore forces
```math
       [q+1-r,q+r]\cap\mathcal C_H\ne\varnothing
                    \qquad(r+1\le q\le H-r-1).                \tag{10}
```
Each fixed vertex can account for at most $2r$ edges. Thus $K(H,r)\le|\mathcal C_H|\le\min(e,t+1)$. Since $H\ge6r+2$, we have $K(H,r)\ge3$, as claimed.

There is one further consequence of the product lemma: for the same $H$ we must have $x^{H-1}\notin\mathfrak n^2B$, and in particular $x^h\notin\mathfrak n^2B$. Otherwise (10) would hold even with the singleton $\{h-1\}$. This requirement concerns the first-order deformation of multiplication, not just its special Jordan lengths.
