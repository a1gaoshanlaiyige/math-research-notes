# A first-order obstruction to short Gorenstein transfers

> **导读。** 一张有限平坦推前若要在较小的候选厚度读出 Frobenius，特殊纤维不能是 Gorenstein。这里不再对素数的取整余量作任何限制。核心是从接近消失的矩阵幂提取一阶形变，证明沿着零化理想的一次乘法只能落回旧链；再换一种三槽压缩，使闭路在一个方向上的步数不够。对一般特殊纤维，结论是一个带增广的一阶形变必须产生真正的新方向。本文为研究稿，未经同行评议。

## 1. Statement

Let $k$ be a finite field of characteristic $p\ge625$ and put $W=\lceil\sqrt{12p}\rceil$. Consider the first Frobenius layer for commutative smooth formal groups, retaining all pullbacks on radical-valued points of finite commutative $k$-algebras with radical of $D$-th power zero. Add one finite flat pushforward with the same restriction at both ends. In this range the test detects the residual Cartier operator precisely when the transfer is not invisible; for formal Jacobians these are relative $K_0$ tests. We use the notation and comparison results of the following papers.

* [L: *The leading constant for one finite flat transfer*](the-leading-constant-for-one-finite-flat-transfer.md).
* [D: *Two consecutive candidate thicknesses for a single transfer*](two-consecutive-candidate-thicknesses.md).
* [G: *Which Jordan lengths see the first nonzero Witt trace?*](jordan-gaps-and-the-first-nonzero-witt-trace.md).
* [M: *Raising a Jordan line by three and the moving matrix minimum*](raising-a-jordan-line-and-the-moving-matrix-minimum.md).
* [T: *Tangent and socle obstructions for one finite flat transfer*](tangent-and-socle-obstructions-for-one-transfer.md).

**Theorem.** Every transfer with Gorenstein geometric fibres is invisible at $D=W-2$. In particular the least sufficient thickness among transfers with this property is $W-1$ or $W$.

More generally, a non-invisible transfer at $W-2$ must admit the following configuration on one local component after a finite extension of the ground field. Write $B_0$ for the special fibre, $b$ for its radical, $h$ for the least index with $b^h=0$. There is a tangent vector in the base of the given deformation along which multiplication on $B_0$ lifts to an **augmented** algebra over the dual numbers. Write that multiplication in an augmentation-preserving linear splitting as
```math
                       vw+\epsilon D_1(v,w).
```
For some $x_0\in b,\ x_0^{h-1}\ne0$, and $s\in\operatorname{soc}B_0$, one must have
```math
                 D_1(s,x_0)\notin x_0 b+\operatorname{soc}B_0 . \tag{1}
```
We always choose splittings taking 1 to 1. Changing such a splitting while preserving the augmentation changes $D_1(s,x_0)$ by an element of $x_0 b$. This necessary condition concerns the actual deformation, not merely the existence of some endomorphism of a special fibre.

The unrestricted minimum is $W-2$ or $W-1$ by [D]; we do not decide between those possibilities here. To see the asserted upper bound $W$ in the Gorenstein case, take a witness $A\to B$ at thickness $W-1$ from [L, §2]. Replace $B$ by the square-zero extension $B\ltimes\operatorname{Hom}_A(B,A)$ with the usual dual module action. The new radical has $W$-th power zero. The special fibre is Frobenius by evaluation at 1 on the dual summand: the multiplication pairing pairs the two summands perfectly and is zero on either one by itself. Multiplication by the old witness has matrix $X\oplus X^{\mathsf t}$. Its integral Witt trace $S$ becomes $2S(X)$ because the additional mixed terms are in the $p$-th radical power. This suffices by [L, §1].

## 2. Extracting a tangent direction

Suppose that there is a witness at $D=W-2$. Use [T, §2], which needs no bound on $W^2-12p$. Thus $A\to B$ is local finite free with common residue field $k$ after splitting and selecting components, $\mathfrak n,I$ are the two radicals, $B_0=B/\mathfrak nB$ is nonmonogenic, and for some $x\in I$ reducing to $x_0$ as above, there is a rectangular switch
```math
\begin{gathered}
 X=m_x=RT,\qquad Y=TR,\qquad S(Y)=S(X)\ne0,\qquad
 S(X)=\big(\operatorname{tr}(X^p)-(\operatorname{tr}X)^p\big)/p,\\
 \mathfrak n^{D-h+1}=0,\qquad
 \mathfrak n^uY^v=0\quad(u+v\ge D-1).                            \tag{2}
\end{gathered}
```
The polynomial is formed over the integers. We have $R:C\to I\subset B$ onto, with $C$ finite free, and $T:B\to C$ has reduction $T_0$ killing $\operatorname{soc}B_0$. Put $J=Y_0$. The largest chain length is $h-1$; the distinguished chain starts with $T_0(1)$. Both $\ker R_0\subseteq\ker J$ and $\operatorname{im}T_0=\operatorname{im}J+kT_0(1)$ will matter.

Use the Jordan basis in [T, §2], with a chain running from its bottom to its top. In $\ker J$ the tops are a basis adapted first to $\ker R_0$ and then to $R_0^{-1}(\operatorname{soc}B_0)\cap\ker J$, compatibly with the filtration by chain length. Call these first two groups of basis vectors kernel tops and socle tops, the latter **excluding** the former. The distinguished top is a socle top. In the last-vector gauge $Y$ shifts every non-top to the next vector; its jumps from a top of length $j$ to position $u$ in length $i$ are matrices $q_{ij,u}$ over $\mathfrak n$, with $0\le u<\min(i,j)$, the bottom being position zero.

At an order $3\le l\le D-h$, put
```math
 H=D-l+1,\qquad Z_{jg}=(Y^{H-1})_{\text{top }j,\text{bottom }g}.
```
In particular $H\ge h+1,\ \mathfrak n^{l-1} Z_{jg}=0$ and $Z_{jg}$ has entries in $\mathfrak n$. Fix any $m\in\mathfrak n^{l-3}$. For any $a\in\mathfrak n$, the image of $maY^{H-1}$ lies in $\operatorname{soc}(A)\otimes\ker J$ by (2). Its image under $R$ is
```math
                       ma x^{H-1} R .                            \tag{3}
```
This is in $\operatorname{soc}(A)\otimes\operatorname{soc}B_0$ since its product with $I$ is zero. In particular a top of neither of our two kinds has zero coordinate in $maY^{H-1}$.

For an entry $\alpha$ of $Z_{jg}$ in a socle-top row and any $k$-linear functional $\lambda:\operatorname{soc}(A)\to k$, define
```math
           \mu:\mathfrak n/\mathfrak n^2\longrightarrow k,\qquad
                        \mu(a)=\lambda(ma\alpha).                \tag{4}
```
This is well-defined by the annihilator of $Z$. Moreover $\mu$ kills $\mathfrak n\cap I^2$, viewing $A\subset B$ via the structure map. Indeed if $a\in I^2$, then (3) is zero since $(l-3)+2+(H-1)+1=D$. Only kernel tops remain.

Base change $B$ along $A\to k[\epsilon]/\epsilon^2,\ a\mapsto\epsilon\mu(a)$ on $\mathfrak n$. The new algebra is augmented. To see this, choose a basis of $B_0$ consisting of 1 and radical vectors, adapted to $b^2$; lift the latter basis of $b^2$ into $I^2$ and the remaining radical vectors into $I$. For the product of two radical lifts, the scalar coordinate lies in $\mathfrak n\cap I^2$: the coordinates off $b^2$ are in $\mathfrak n$, and all the non-scalar terms therefore lie in $I^2$. Projection to the scalar coordinate is now multiplicative. We write $D_1$ for the resulting first-order term. In particular $D_1(b,b)\subset b$.

For $s\in\operatorname{soc}B_0$, the assignment
```math
                    P_s:b\to b,\qquad v\mapsto D_1(s,v)          \tag{5}
```
is $B_0$-linear. Apply associativity to $s,v,w$, using $sD_1(v,w)=0$ for $v,w\in b$.

If $B_0$ is Gorenstein then $P_s$ is multiplication by some $e\in B_0$. Indeed choose a linear form nonzero on the one-dimensional socle; its multiplication pairing is perfect, since every nonzero ideal meets the socle. Represent the composite of $P_s$ with this form by multiplication by $e$ on $b$, and use linearity over $B_0$ to test the equality after arbitrary further multiplication. In fact $e$ is a nonunit. It suffices to take $s=x_0^{h-1}$. Choose $v$ independent of $x_0$ modulo $b^2$, subtracting a multiple of $x_0$ so that $x_0^{h-2}v=0$. This is possible by the socle condition and nonmonogenicity. In the augmented deformation take radical lifts $x',v'$; then $x'^{h-2}v'\in\epsilon b$, so $x'^{h-1}v'\in\epsilon x_0b$. Computing the same product using $x'^{h-1}=s+\epsilon w,\ w\in b$, gives $ev+wv\in b^2$, as claimed.

Consequently (1) fails for Gorenstein fibres. From here on assume that it fails for all the tangent directions (4), with all the indicated socle vectors. We derive a contradiction.

## 3. Two products that disappear

For any direction (4) we have the following rule: the $\mu$-linear part of a jump from any kernel or socle top of length $j\ge2$ to any bottom of length $i\ge2$ vanishes.

Indeed let $w$ be that top in the lifted basis, and put $s=R_0\bar w\in\operatorname{soc}B_0$, possibly zero. Since $Rw=x^{j-1}Rv$ for the corresponding bottom $v$, it lies in $I^2$. In the augmented deformation $Rw=s+\epsilon c$ with $c\in b$, by the choice of splitting in §2. Write $x=x_0+\epsilon a$, not requiring $a\in b$. The coefficient of $\epsilon$ in $RYw=xRw$ belongs to
```math
                 D_1(s,x_0)+x_0c+as \ \in\ x_0b+\operatorname{soc}B_0 .
```
As $J\bar w=0$, this coefficient is $R_0$ applied to the $\mu$-linear part of the jumps. But $R_0(\operatorname{im}J)=x_0 b$, and $R_0^{-1}(\operatorname{soc}B_0)\subseteq\ker J$ because $T_0$ kills the socle. The preimage of the displayed space thus has no bottom component of length at least two. This proves the rule.

We claim, for $2\le i\le g<H$ and $H-g\le j\le H-i$,
```math
                        m q_{ij,0} Z_{jg}=0.                      \tag{6}
```
Empty actual blocks are zero. We can therefore take $g\le h-1$, so $j\ge2$; also take $j\le h-1$. In the intermediate length $j$, a top outside the two groups contributes zero by (3), and a socle top contributes zero by applying the rule to (4) with $\alpha$ the corresponding entry of $Z_{jg}$. These are entrywise statements before summing intermediate indices.

For a kernel top, the corresponding bottom $v$ satisfies $X^{j-1}Rv\in\mathfrak nB$. Thus $Y^jv=T X^{j-1}Rv$ has first-order part in $\operatorname{im}T_0$; the only bottom it can reach to first order is the distinguished one. Since $m\mathfrak n^2 Z_{jg}=0$, only a distinguished output row with $i=h-1$ remains. This forces
```math
                      g=i=h-1,\qquad j=H-i .
```
Here $Z_{ij}\equiv q_{ij,0}$ and $Z_{ji}\equiv q_{ji,0}$ modulo $\mathfrak n^2$ by counting the unique jump. First replace the left factor by $Z_{ij}$ using the annihilator of the right one. Now replace the right factor by $q_{ji,0}$ using the annihilator of the left one. Apply the rule with $\alpha$ the entry of the left factor in the distinguished row. This works for **every** length-$i$ input column on the right: all tops of length $h-1$ are kernel or socle tops since $x_0^{h-2}b\subseteq\operatorname{soc}B_0$. This proves (6) without identifying the two exterior multiplicity indices.

For later use, at $i=g,\ j=H-i$ we can equivalently use
```math
                             m Z_{ij} Z_{ji}=0.                  \tag{7}
```
No separate assertion that $m\mathfrak n^3=0$ has been used.

## 4. Longer cubic relations

We explain the order argument, including the power lifts. At order $l$, use the formal lengths $1,\ldots,H-1$ and jump variables of [L, §§3–4], irrespective of actual multiplicities. For a letter $i\leftarrow j$ write
```math
         b'=i-u,\qquad v=H-j-b',\qquad 0\le u<\min(i,j).
```
In the remaining path calculations we use $b,c,d$ as step sizes in place of $b'$; no ideal will be denoted by these letters there. The weight of a word is its step sum. As in [T, §4], remove forbidden letters $v<0$, letters with $v=0$, and the ordinary quadratic relations, by lifting them to entries of $Y^H,Y^{H-1},Y^H$, respectively. These lifts are used with at least $l-1,l-1,l-2$ outside factors, respectively.

For $l\ge3$ the following extra relations may be imposed. At endpoints $2\le i\le g<H$, sum all triples of jumps with vertices $i,j,k,g$ in matrix order and steps $b,c,d$ such that
```math
                b+c+d=H+i-g,\qquad b=i,\qquad j<H-g.            \tag{8}
```
Use only letters with $v\ge1$. This sum is zero to leading order with $l-3$ outside factors.

To prove the assertion, take the length-$i$ bottom from the length-$g$ bottom in $Y^H$. Multiplication by $m\in\mathfrak n^{l-3}$ puts the image of $Y^H$ in $\operatorname{soc}(A)\otimes\ker J$ by (2), so the indicated block vanishes. It has no term below degree two. The degree-two part is
```math
                     \sum_{j\ge H-g} q_{ij,0} q_{jg,j+g-H}.      \tag{9}
```
For $j>H-i$ subtract the full lift of the forbidden left factor times the right one. The extra cubic terms have a letter with $v=0$. For $H-g\le j\le H-i$ subtract $q_{ij,0}Z_{jg}$ using (6). Its quadratic part is exactly the corresponding summand in (9). At $j=H-i$ the left factor has $v=0$. At $j<H-i$ the surviving cubic terms of this correction are **all** the original cubic terms with that particular $j$: the last jump, into position zero, must take place at the final step. In the preceding $H-1$ steps the other two jumps reach the length-$j$ top. The original cubic terms with $j<H-g$ are exactly (8).

This reasoning also applies when an endpoint is absent: all the actual blocks then vanish, but the **formal** correction is still made. Use the ordinary lifts to remove any remaining cubic terms with forbidden or zero-$v$ letters. All the corrections contain entries of $Y^H$ or $Y^{H-1}$ and have the indicated common weight. In particular they vanish on every later, shorter truncation. The two properties of the moving induction [L, §4] are therefore preserved, just as in [T, §§4–5]. This is why replacing only the leading product of (9), without a power lift, would not suffice.

## 5. A choice of cap

By (2) elimination must stop at some $2\le l\le D-h$. As in [T, §5], since the usual relations are among those used, we then have
```math
 l=3a+1+[2b_0>H],\qquad p=aH+b_0,\quad 0<b_0<H,\quad H+l=W-1 . \tag{10}
```
Indeed $H+L(H)\ge W-1$ by [D, §1] and $l<L(H)$ is excluded by [L, §3]. The range $H\ge6$ follows already from $p\le h(D-h)$ and $D<\sqrt{12p}$. The bounds in §6 will give $H\ge12,\ l\ge3$ in both cases.

Ordinary duality and the open-cut argument of [G, §2], [T, §5] give a rotation-invariant tensor of closed $l$-strings killing every adjacent product, supported on $v\ge1$, annihilating (8) in each position with each choice of outside letters fixed, and with nonzero image under [G, (5)]. In using that argument the representative still agrees with the original necklace sum in the full slice at height $H$: every correction made **before** the current stage vanishes there. We work with the representative before reflection averaging, which must already be nonzero in homology.

Recall briefly the path notation of [M, §§2–3]. A letter from $i,j$ with step $b$ represents a path $x:i\leftarrow H-j$ with counts $i-b,H-j-b$. The two counts decrease and increase the vertex, respectively, when read in matrix order. Reflection $\Omega$ interchanges counts and replaces each vertex by its complement to $H$. Multiplication adds counts, with zero if the first count reaches the starting vertex or the second reaches its complement. Neighboring letters $x,y$ have product $x\,\Omega y$, which for steps $b,c$ and vertices $i,j,k$ is nonzero precisely for
```math
                     b+c>i,\qquad b+c+k>H .                      \tag{11}
```
When nonzero it depends only on the total and the exterior vertices.

By [G, §3] we cap $a$ consecutive triples of slots after the first one. In the convention of [M, (9)–(10)] the resulting product is read as $\Omega x_0$ followed by the $a$ triple outputs, and, for $l=3a+2$ only, one last unaltered bar slot $x_{l-1}$. In the $3a+1$ case this gives a path between complementary vertices rather than a closed walk: indeed the remaining right twist is $\Omega$. The same convention works in both cases by using the reflected cocycle on the reflected triples in [G, (5)] and reflecting the final product. The cocycles differ in class only by an overall sign.

For vertices $i,j,k,g$ and steps $b,c,d$, the ordinary path output of $\kappa(x,\Omega y,z)$ from [M] has counts
```math
               U=H+i-g-b-c-d,\qquad V=H-b-c-d
```
and coefficient
```math
                  K=[b+c+k\le H][b+c>i]-[c+d\le j][c+d+g>H].
```
An unavailable path gives zero. We may replace this coefficient in **all** the triples by
```math
              \widetilde K=K-[c+d\le j][c+d+g=H].                \tag{12}
```
This is a statement on the given tensor; we do not claim that the modified cochain is a cocycle.

Indeed the correction is the product of the free first path $x$ with a function of the last two letters: on the indicated condition that function is the path $H-j\leftarrow g$ with counts $0,j+g-H$, otherwise zero. Its counts are in range and multiplication gives the displayed $U,V$. In any expansion term containing a correction, take the **first** one, so the preceding triples use the original cocycle. Push the free path to the left across these triples, using
```math
         \kappa(A,\Omega B,C)x=-A\kappa(\Omega B,C,\Omega x),
```
which follows from the cocycle identity on adjacent-kernel sums, as in [M, (15)]. The three merged terms vanish because those four slots are still original consecutive slots, and the other operations are disjoint. Repeating, the free path reaches $\Omega x_0$, and the pair multiplies to zero on the sum by the same adjacent kernel. The last bar slot, when present, has not been touched. This proves (12).

Here is the point of this modification. When $U=0$, one has $t=g-i=V\ge0$ and $b+c+d=H-t$. Since $d+g\le H-1$,
```math
                 \widetilde K=[k\le d+t]-[b+j\ge H-t].          \tag{13}
```
In pairing with the tensor, replace the first indicator by 1: when $k>d+t$, the first pair has nonzero product by (11), and summing over all its factorizations gives zero. The remaining coefficient is $[c+d>j]$. If $b<i$, the last pair then has nonzero product since $c+d+g>H$; discard these terms by the same argument. At $b=i$ the remaining condition is $j<H-g$. This is precisely (8).

Thus, at a fixed exterior endpoint $i\ge2$, a triple with **zero first count** contributes nothing. This applies with all other letters and the output counts fixed. If several triples have that property, group terms by the first such position, its endpoints and its total, leaving all other factors fixed. This does not constrain the internal factorizations in either adjacent-kernel argument.

## 6. The two possible lengths

Write $\Delta=W^2-12p<2W-1$. Suppose first that $l=3a+2$, and put $n=a+1,\ r=H-b_0$. We have $H+3n=W$ and
```math
 z=W-6n,\quad 12r=\Delta-z^2,\quad
 12(n-r)>(z-1)^2,\qquad 6(H-2r)>W+1+3z+z^2 .
```
In particular $r\le a$, $H-2r\ge2$; also $H\ge12,\ a\ge1$ by $W\ge87,\ |z|<\sqrt{2W}$. The caps give nonzero flow across the edge $H-r-1,H-r$ by [G, §3]. A contributing walk has $r$ counts of each kind. All exposed vertices are at least $H-2r$, since the walk visits $H-r$ and can descend by at most $r$. The first outside path $\Omega x_0$ has first count at least one, because every letter has $v\ge1$. At most $r-1<a$ first counts are left for the $a$ triples, so one of them has first count zero. Section 5 makes the flow vanish, a contradiction.

Finally suppose $l=3a+1$, and put $w=H-2b_0,\ z=H-3a-3/2$. Then
```math
            6w=(W-1/2)^2-12p-z^2
                   < W-3/4-z^2=6a+11/4+z-z^2\le 6a+3 .
```
Thus $w\le a$. Here $H=(W-1/2+z)/2,\ |z|<\sqrt W$, so $H\ge12,\ a\ge1,\ b_0\ge2$ (use $W\ge87$). The capped class is nonzero in twisted degree zero by [G, §3]. Its paths of length $w$ go from a vertex $i$ to $H-i$, and any vertex $j$ on such a path satisfies $|H-2j|\le w$, by adding the distances to the endpoints. In particular all vertices are at least $b_0$. Again the first outside path uses at least one first count. Among the $a$ triples there must be one with zero first count, and §5 gives zero. This last contradiction proves the theorem.
