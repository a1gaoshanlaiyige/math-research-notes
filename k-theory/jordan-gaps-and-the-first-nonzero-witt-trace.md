# Which Jordan lengths see the first nonzero Witt trace?

> **导读**　同样的幂零长度，允许出现哪些 Jordan 块会改变第一层 Witt 迹吗？答案并不只看最长的一块。把允许的长度画在数轴上，补上两个端点；在最薄构造所处的余数区间里，是否还能达到最佳阶，恰好由数轴上最大的空档决定。例如特征 227 和 233 可以用相同的幂零长度 26；前者只需三种对称选取的块长，后者在对称约束下缺一种都不行。
>
> 证明把第一层迹压成一条线段上的流。跳不过某条缝，整条流就为零。反方向把完整的双模分辨切到保留的顶点；切后各项不再射影，额外的 Tor 恰好由缝宽控制。最后还得到一类素数的单张推前最小厚度，不假设这类素数有无穷多个。这是未经同行评议的研究稿。

## 1. The gap test

Let $k$ be a field of prime characteristic $p$, and $12\le H<p$. Write

```math
p=aH+b,\qquad 0<b<H,\qquad L=3a+1+\mathbf1_{2b>H}.
```

Let $C\subseteq\{1,\ldots,H-1\}$ be a set of permitted Jordan lengths, symmetric under $i\mapsto H-i$. Let $g$ be the largest difference between consecutive members of $C\cup\{0,H\}$.

For a commutative local Artin $k$-algebra with residue field $k$ and radical $\mathfrak n$, consider a square matrix $X$ such that

```math
X^H=0,\qquad X\bmod\mathfrak n
                    \ \text{has only lengths in } C .
```

There is no restriction on multiplicities. Define $\lambda_C$ to be the least $l$ for which such an example exists with $\mathfrak n^{l+1}=0$ and

```math
S(X)=\frac{\operatorname{tr}(X^p)
                              -(\operatorname{tr}X)^p}{p}\ne0,
```

where the integral polynomial is formed before reduction. Set the minimum to infinity if necessary.

**Theorem A.** If $g\le H/4$, then $\lambda_C$ is $L$ or $L+1$, and

```math
\begin{array}{c|l}
    & \text{necessary and sufficient for }\lambda_C=L \\ \hline
   2b\le H & C\cap[b,H-b]\ne\varnothing\\
   2b> H & g\le H-b .
 \end{array}                                                     \tag{1}
```

The second row, including the two alternatives for the depth, holds for $g\le H/3$. The **necessity** of both rows holds with no gap hypothesis. In the ranges giving a finite answer the examples can be taken over the prime field with exactly $\lambda_C$ blocks at every retained length.

**Corollary B.** For $H=3q,\ q\ge4,\ C=\{q,2q\}$,

```math
\lambda_C=\lceil p/q\rceil .          \tag{2}
```

In particular the smaller candidate in [*Two Jordan lengths give linear rank*](two-jordan-lengths-give-linear-rank.md) does not occur here.

We prove the assertions using the following papers in this series.

* [R: *The exact radical depth of a nilpotent Witt trace*](exact-radical-depth-of-a-nilpotent-witt-trace.md).
* [T: *Two Jordan lengths give linear rank*, §2](two-jordan-lengths-give-linear-rank.md).
* [L: *The leading constant for one finite flat transfer*](the-leading-constant-for-one-finite-flat-transfer.md).
* [D: *Two consecutive candidate thicknesses for a single transfer*](two-consecutive-candidate-thicknesses.md).

The last two will be used for finite flat transfers in §§7–8.

## 2. The two comparisons needed from the trace calculation

Set $R=k[x]/x^H,\ P_i=k[x]/x^i$, and use the stable endomorphism algebra

```math
\Pi=\underline{\mathrm{End}}_R\Big(\bigoplus_{1\le i<H} P_i\Big),
   \qquad e=\sum_{i\in C}e_i,\qquad A=e\Pi e .
```

Stable means modulo maps through free modules. Products follow matrix order: the $i,j$ entry consists of maps from $P_j$ to $P_i$. A basis is given by $1\mapsto x^u$ for
$\max(0,i-j)\le u<\min(i,H-j)$, with path degree $\delta=2u-i+j$. The involution $\Omega$ sends $i$ to $H-i$ and $u$ to $u+j-i$. Equivalently a basis element has up and down counts $u$ and $v=u+j-i$; products add both counts and vanish outside the displayed bounds. The involution swaps the counts. For $A_\theta$ the right action is twisted by $\theta$.

By [R, Theorem A], $\lambda_C\ge L$. When $g\le H/3$, there is a length $i\in C$ with $3\le i\le H/2$: otherwise a central gap would have width at least $H-4$. The companion example of [*Square-root thickness*, §§3–6](square-root-thickness-for-one-finite-flat-transfer.md) with that $i$ in place of its parameter $h$ has $X^{2i}=0$ and nonzero trace with radical power $2\lfloor p/i\rfloor+2$ zero. Thus $\lambda_C\le p-2$. The slice, trace and label arguments [R, §§3–7, 9], restricted as in [T, §2], give for $l=\lambda_C$

```math
HH_{l-1}(A; A_{\Omega^l})_{lH-2p}\ne0 .         \tag{3}
```

They also give the stated multiplicities. More explicitly, the least universal order in the cyclic quotient is a lower bound for the matrix minimum by the slice. The labeled realization at that very order gives the converse inequality. One can first use the prime field in this argument; the containment and the example both extend to $k$.

For necessity we need a stronger conclusion when $\lambda_C=L$, even without a gap hypothesis:

```math
HH_{L-1}(A; A_{\Omega^L})_{LH-2p}
       \longrightarrow HH_{L-1}(\Pi;\Pi_{\Omega^L})_{LH-2p}
                    \quad\text{is nonzero}.                    \tag{4}
```

The map here is inclusion of chains, not a unital extension of rings. We explain (4) and keep track of representatives for use in §8.

Write $B=\Pi[t;\Omega]$, with polynomial degree $m=\deg_t$, parity $m\bmod2$, and $\delta(t)=0$. Use relative chains over the vertex algebra, as in [R, §6]. At total polynomial degree $l>0$ the Hochschild wrap sign at entry $x_j t^{m_j}$ is $(-1)^j\epsilon^{m_j}$, with $\epsilon=(-1)^{l-1}$. The cyclic quotient complex has a section to Hochschild chains: sum the signed rotations, each weighted by the polynomial degree now in the first slot divided by $l$. Call it $\iota$. The following operation on Hochschild chains lands in the coinvariants for $\epsilon\Omega$ of the twisted complex of $\Pi$:

```math
F(x_0 t^{m_0},\ldots,x_jt^{m_j})
  =(x_0;\ \Omega^{m_1+\cdots+m_j}x_1,\ldots,
                                \Omega^{m_j}x_j).                \tag{5}
```

Moving all powers of $t$ to the first slot gives exactly this formula. It respects the internal products. At wrap-around the two answers differ by the simultaneous action of $(\epsilon\Omega)^{m_j}$, so it is a chain map. Coinvariants can equally be taken by averaging.

**Claim.** In the range $2\le l\le p-2,\ j\le l-1$, $F\iota$ is injective on homology. The same holds with $\Pi$ replaced by $A$.

Here are details to ensure that a dimension inequality is not used in place of a chain comparison. The inclusion $I$ of twisted chains sends the first entry $x_0$ to $x_0t^l$ and leaves the others unchanged. Its image is fixed by projection to the cyclic quotient followed by $\iota$. In the two-row calculation of [R, §7], the map from the row for $B\otimes_\Pi B$ to Hochschild homology of $B$ is induced by $I$: use the bar resolution of $\Pi$ between the two $B$'s, mapping to the bar resolution of $B$ by inclusion. Its image has dimension equal to the cokernel dimension $a_j$ there. By [R, (10) and the end of §7], $a_j$ is exactly the dimension of the cyclic homology in this bidegree. Hence this image is the image of $\iota$.

Moreover $I$ identifies a chain class with its $\epsilon\Omega$-translate on homology. Indeed the other row uses the bar resolution with last action twisted by $\Omega$, for $\Pi t$. The two lifts of multiplication of $t$ to the ends on an induced bar generator are

```math
(b_0t,\Omega x_1,\ldots,\Omega x_j,b'),
         \qquad (b_0,x_1,\ldots,x_j,t b').
```

They respect the two end actions and the differentials. After tensoring with the Hochschild coefficients, a first coefficient $x_0t^{l-1}$ gives respectively $(x_0;\Omega x_1,\ldots,\Omega x_j)$ and $(\epsilon\Omega x_0;x_1,\ldots,x_j)$ in the row for $\Pi$. The two outputs differ by the simultaneous action; the first identification is an isomorphism of row complexes. The long exact sequence kills their difference under $I$. Since $FI$ is projection to coinvariants, $F$ is injective on the image of $I$. This proves the claim.

Now take an order-$L$ representative of the universal mixed-necklace trace on **all** colors as in [R, §5]. Setting to zero all words visiting missing colors gives a representative on $C$: the slice projections and complements can be chosen block by block, and every equation and change of representative specializes. If $\lambda_C=L$, the leading term must pair nontrivially with a rotation-invariant tensor on $C$ killed by every adjacent product, as otherwise the order could be raised using the full relations [R, (5)]. On the full algebra the tensor still has these properties. Its cyclic homology class there is nonzero by the open-cut condition [R, §§5–6], using the **full** leading term. Applying (5) and averaging keeps all vertices in $C$, and the claim gives (4).

## 3. Necessity: a flow across the line

Use the three-step resolution in [R, §8]:

```math
0\longrightarrow\Pi_\Omega[H]\longrightarrow P'_2
    \longrightarrow P'_1\longrightarrow P'_0
    \longrightarrow\Pi\longrightarrow0 .                       \tag{6}
```

Brackets here raise path degree. The middle terms are projective bimodules. For any twist of the coefficient, capping with (6) lowers Hochschild degree by 3, subtracts $H$ from path degree and toggles the twist by $\Omega$. It is an isomorphism in degrees above 3 and injective in degree 3, by the connecting maps (at the last step the kernel is the image of positive Tor with a projective).

We use a specific feature of this map. It can be implemented on relative bar chains by a homogeneous three-cocycle with values in $\Pi_\Omega[H]$, applied to the first three bar slots following the outside coefficient, and then multiplied into that coefficient using its right action. Indeed represent the three-extension by a comparison from the relative bar resolution, resolving its leftmost term by $\Pi_\Omega\otimes_\Pi\mathrm{Bar}(\Pi)$. The cut after three bar entries followed by the cocycle on the first part is a lift: the cocycle identity handles the meeting face and the remaining faces are the shifted bar differential. In particular if all vertices are in $C$, they remain there. This uses a cocycle on the full algebra and does not presume projectivity after restriction.

Apply this map $a$ times to the nonzero image in (4). For $2b\le H$ this gives a nonzero class in $HH_0(\Pi;\Pi_\Omega)_{H-2b}$. Its possible coefficients are paths between $i$ and $H-i$. Since $|H-2i|\le H-2b$, the first condition of (1) is forced.

For $2b>H$, put $s=H-b$. We get a nonzero class in

```math
HH_1(\Pi)_{2s}.                    \tag{7}
```

Here is a chain description of this space for $1\le s<H/2$. In the first arrow term of (6) the two orientations of the edge $i,i+1$ can occur exactly for

```math
s\le i\le H-s-1,                   \tag{8}
```

since the closing path must have degree $2s-1$. The degree-$2s$ loops are available at the interior vertices $s<i<H-s$. The first differential therefore says that the signed net coefficients on the edges in (8) are constant along the interval. The second differential removes exactly the symmetric pairs of orientations. In detail, letters for opposite orientations have the same coefficient in the derivative of a backtrack; multiplying the relation at a vertex by its degree-$2s-2$ loop gives the difference of the symmetric pairs on the two incident edges, with only one at an endpoint of (8). The loops exist at all vertices from $s$ to $H-s$. Thus the constant flow determines the class.

For a two-slot bar tensor the flow on a given edge is, up to the overall sign convention, the signed number of crossings of the edge by the bar slot. Indeed the comparison in degree one differentiates a path by marking each arrow and puts the remaining factors in the outside coefficient. At an edge in (8) the complementary path of degree $2s-1$ is nonzero, independently of the chosen path representative: the two counts of steps are fixed by endpoints and degree, and the bounds for the basis in §2 are satisfied. A crossing followed by a reverse crossing contributes zero.

If a gap from $u$ to $v$ has width $v-u>s$, there is an edge of (8) with $u\le i<v$. Neither endpoint of a bar slot of our compressed cycle lies strictly in the gap. To have a nonzero signed crossing the two slots together must travel at least $2(v-u)>2s$, impossible. The constant flow would be zero. This proves both necessary conditions.

## 4. Cutting the resolution and paying for Tor

For the converse assume $g\le H/3$. Define a left and a right $A$-module at every vertex:

```math
M_i=e\Pi e_i,\qquad N_j=e_j\Pi e.
```

We show

```math
\operatorname{Tor}^A_t(N_j,M_i)_d=0
                      \quad \text{if } d>H-2+t g .              \tag{9}
```

When $i\in C$ this is immediate. For a missing vertex $u<i<v$ in a gap $(u,v)$ put $w=v-u,\ i'=u+v-i$. Use $P_0=0,\ P_H=R$, zero in the stable category. The exact sequence

```math
0\to P_i\xrightarrow{(1,x^{v-i})}P_u\oplus P_v
        \xrightarrow{(x^{v-i},-1)}P_{i'}\to0
```

uses reduction for the symbols $1$ on maps to shorter summands. It gives

```math
0\to M_{i'}[w]\to M_u[i-u]\oplus M_v[v-i]\to M_i\to0.        \tag{10}
```

Indeed maps from $P_i$ to a retained vertex factor through the indicated maps to the endpoints, by inspecting the monomials. The stable dimensions at a retained $j$ are $\min(i,j,H-i,H-j)$, affine in $i$ on this gap since $C$ is symmetric. Thus the dimensions match. For clarity, exactness at the middle before dimension counting holds even with arbitrary target $P_j$: if a map out of the middle term vanishes stably on $P_i$, subtract a map through a free module agreeing on $P_i$, then factor through $P_{i'}$. Free modules here are injective since $R$ is Frobenius.

Consider multiplication

```math
\mu:N_j\otimes_A M_i\longrightarrow e_j\Pi e_i .
```

Its kernel is a quotient of $e_j(\Pi/\Pi e\Pi)e_{i'}[w]$. To see this, present the tensor by (10). In the direct sum on the right prior to passing to the quotient, elements are pairs of stable maps out of $P_u,P_v$ into $P_j$, since the endpoints are retained or stably zero. The pairs annihilating $P_i$ come from $P_{i'}$ by the preceding middle exactness. Maps from $P_{i'}$ factoring through retained vertices give zero in the presented tensor.

The quotient $\Pi/\Pi e\Pi$ is the direct sum of the doubled-line algebras inside the gaps, with the same backtrack relations and zero end backtracks, by the presentation in [R, §8]. For a gap of width $w$ it has top degree at most $w-2$. Thus the kernel has degrees at most $2w-2$, while the image has degrees at most $H-2$. This proves (9) for $t=0$. Iterating (10), the $t$-th syzygy is $M_{i_t}[tw]$ with $i_t=i,i'$ alternately. Positive Tor is a subquotient of the tensor with that syzygy, proving (9). In particular we have **not** asserted that all positive Tor comes just from the low-degree kernel of $\mu$.

We need one refinement. Write $w_0$ for the width of the gap containing $H/2$ in its interior, or zero when there is no such gap. Then

```math
\operatorname{Tor}^A_1(N_i,M_i)_d=0
                      \quad \text{if } d>H-2+w_0 .             \tag{11}
```

For missing $i$, the tensor in question has first been shifted by $w$. Its low-degree kernel reaches at most $3w-2\le H-2$. Its image after removing the shift lies in $e_i\Pi e_{i'}$, of top degree $H-2-|i+i'-H|$. Off the central gap, $|u+v-H|\ge w$. On the central gap use $w=w_0$, proving (11).

## 5. Sufficiency: the last possible order

Cut the full periodic resolution (6) on both sides by $e$. The resulting complex still resolves $A$ by exactness of taking corners, but its terms need not be projective. Tensor it in the derived sense over the enveloping algebra of $A$ with $A_{\Omega^l}$. The first-quadrant hyper-Tor spectral sequence has terms of the following shape at column $j=3m+r,\ 0\le r\le2$, and row $t$:

```math
\operatorname{Tor}^A_t(N_z,M_i)[mH+r] .             \tag{12}
```

Indeed before twisting, the terms of (6) are the two outside projectives with vertices either equal or adjacent, and shifts $0,1,2$. Each three steps add the twist $\Omega$ on the right. After cutting, resolve the two remaining modules separately over $A$; the tensor over the enveloping algebra then contracts the middle copy of $A_{\Omega^l}$, giving ordinary one-sided Tor. The two vertices are related by the extra reflection $\Omega^{l+m}$ on one side. In particular at $j=3a,\ l=3a+2$, the vertices in (12) are equal.

Take $l=\lambda_C,\ d=lH-2p$. By (3), for some $j+t=l-1$ we must have

```math
d\le (m+1)H-2+r+t g .                    \tag{13}
```

For $l=3c+1+r_0,\ 0\le r_0\le2$, this implies

```math
d\le (c+1)H-2+r_0g,                   \tag{14}
```

since $r+t=3(c-m)+r_0$ and $3g\le H$. Equivalently $p>cH+r_0(H-g)/2$. Hence $l\le3a+3$; if $b\le H-g$ then $l\le3a+2$. This proves the second row of (1), with its alternative when the gap condition fails, by §3 and $l\ge L$.

Now suppose $g\le H/4,\ 2b\le H$. We already have $l\le3a+2$. To exclude $l=3a+2$ when $C$ meets the central interval, note first that at $m<a$,

```math
r+t=3(a-m)+1,\qquad (3(a-m)+1)g\le(a-m)H.
```

Then (13) gives $d\le(a+1)H-2$, impossible as $d=(a+1)H+H-2b$. For $m=a$, either $r=1,t=0$, again impossible, or $r=0,t=1$. In the latter case (11) gives $d\le(a+1)H-2+w_0$. Since $C$ meets $[b,H-b]$ we have $w_0\le H-2b$, a final contradiction. This proves Theorem A.

For (2), write $H=3q,\ g=q$. If $b\le q$, (14) rules out $l=3a+2,3a+3$, so $l=3a+1$. If $q<b\le 2q$, (14) rules out $3a+3$. We have $l\ge3a+2$ either by the full depth bound or because $C$ misses $[b,H-b]$ when $b\le H/2$. For $b>2q$ the second row of (1) forces $l=3a+3$. This is exactly (2).

## 6. How many lengths are necessary?

Suppose now that $p=nH-s,\ 1\le s\le H/3$. The optimal order on all colors is $3n-1$. For a symmetric set of colors it is attained **if and only if $g\le s$**: the necessity had no preliminary gap assumption, and the sufficient condition supplies its own.

Let $M=\lceil H/s\rceil$, increasing it by one if it is even and $H$ is odd. The fewest colors for a symmetric set is $M-1$. Indeed the gaps form a palindromic list of positive integers at most $s$ with sum $H$. Our lower bound on their number is immediate. For existence take $M$ gaps of the two nearest integer lengths to $H/M$ (one length if integral), with counts fixed by their total. At most one count is odd, so they can be ordered palindromically. This gives the asserted set. Without symmetry, a necessary test is to apply the same gap bound to $C\cup(H-C)$, because enlarging a set preserves attainment of the full minimum.

## 7. Consequences for a single transfer

Use the test of [L, §1] over a finite field: for smooth commutative formal groups, keep all pullbacks on the radicals of finite algebras whose radicals have zero $D$-th power, and require compatibility with one additive transfer along a finite flat algebra map between them. In the first layer $2\le D\le p$, a sufficient transfer cuts out precisely the tangent maps commuting with residual Cartier $F$. For formal Jacobians this is ordinary pushforward on relative $K_0$.

For $p\ge211$ put

```math
W=\lceil\sqrt{12p}\rceil,\qquad
 n=\text{a nearest integer to }W/6,\qquad
 H=W-3n,\quad s=nH-p .
```

As in [D, §1], $nH=\lfloor W^2/12\rfloor>p$. Also $s<H/3$: with $e'=W-6n$ we have

```math
12s<2W-1-(e')^2\le 2(W+e')=4H .
```

For $M$ as in §6, we get a sufficient transfer with

```math
D=W-1,\qquad
       \operatorname{rank}=H+(3n-1)\frac{(M-1)H}{2}.            \tag{15}
```

Indeed take the labeled realization with the $M-1$ lengths and their sum $(M-1)H/2$. For the finite free map use the square-zero extension of the length-$H$ polynomial algebra by this matrix module exactly as in [L, §2]. The special lengths are strictly below $H$, so the common thickness is $H+3n-1$. The length count is optimal for this symmetric, fixed-$H$, order-$(3n-1)$ calculation. The rank need not be optimal with variable multiplicities or a different construction.

For example $p=227,233$ both give $W=53,\ H=26,\ n=9$. For 227 one may retain $7,13,19$; for 233 one needs all lengths $1,\ldots,25$ in the symmetric problem. Thus the slack between $nH$ and $p$ affects the number of lengths even at identical $H$ and identical optimal order. Formula (15) gives rank $O(p)$ when $s/H$ stays away from zero. Even without invoking any equidistribution theorem, for every $\epsilon>0$ the rank in (15) is $O_\epsilon(p(\log p)^{1+\epsilon})$ on a set of primes of relative density one. In a dyadic interval $[X,2X]$ there are $O(\sqrt X)$ values of $W$; for each of them there are $O(1+\sqrt X/(\log X)^{1+\epsilon})$ integers with $s\le H/(\log X)^{1+\epsilon}$. Summing over dyadic intervals and comparing with the elementary lower bound $\pi(X)\gg X/\log X$ proves the assertion.

## 8. An exact transfer threshold when the slack is one

There is another use of the flow which places **no** Jordan restriction on the transfer.

**Theorem C.** Let $p\ge211$ be prime and suppose

```math
p=\lfloor W^2/12\rfloor-1,\qquad
                          W=\lceil\sqrt{12p}\rceil .
```

Then the least sufficient thickness over any finite field of characteristic $p$ is $W-1$. Every transfer at smaller thickness is invisible. Examples are $233,251,269$; there is no assertion about infinitude.

By [D], only $D=W-2$ needs to be ruled out. The strict estimate [D, (6)] for the monogenic case is no longer automatic at this value; we give the adjustment below. First treat the nonmonogenic case.

By the rectangular switch of [D, §3], a counterexample gives a matrix $Y$ over a commutative local Artin ring of radical $\mathfrak n$, with largest special Jordan length $h$, such that for $d=W-3$

```math
\mathfrak n^{d-h+1}=0,\qquad
         \mathfrak n^uY^v=0\quad(u+v\ge d),\qquad S(Y)\ne0.
                                                                    \tag{16}
```

We use the decreasing truncation proof of [L, §§3–4], with $d$ in place of the matrix bound there. The closed-walk estimate gives $p\le h(d-h)$. In particular $h>4$. At order $l=2,\ldots,d-h$ the active truncation is $H=d-l+2$. The universal mixed-necklace trace has already been rewritten to order $l$ by subtracting power entries times outside arrows and cyclic commutators; call the result $W_l$ for this paragraph. At this order [L, §3] allows the part of degree $l$ to be removed unless $l=L(H)$. Indeed the substitution still represents the universal trace at truncation $H$ since all previous power corrections vanish there.

Here $H+l=W-1$. If $l=3a+1=L(H)$, then $p\le(a+1/2)H$ and $12p\le(W-1/2)^2$, impossible since $12p>W^2-24$ and $W\ge51$. If $l=3a+2=L(H)$, then $(a+1)H>p$ and $H+3(a+1)=W$, forcing $(a+1)H=p+1$. So (7) applies with $s=1$.

In this last case we may discard one more kind of letter at order $l$. In the notation of [L, §3] the allowed last-vector jump from block $j$ to $i$ is indexed by $u$, with

```math
\max(0,i+j-H)\le u<\min(i,j),\qquad v=H-j-i+u .
```

Its $B_1$ representative is a path with counts $(u,v)$ followed by $t$. If $v=0$, the jump is the linear part of the entry of $Y^{H-1}(1_j)$ at $x^{i-1}$. There is no constant term. Such an entry times $l-1$ outside radical factors vanishes by (16), because $H-1+l-1=d$. It also vanishes at every subsequent truncation.

If the part of degree $l$ cannot be removed even with these extra letters discarded, duality as in [L, §3] gives a rotation-invariant sum of cyclic tensors killed by every adjacent product, supported on $v\ge1$, pairing nontrivially with that part. By the open-cut proof in [L, §3] and [R, §6] it is nonzero in full cyclic homology. Apply (5), including the section and averaging, then the $a$ caps of §3. The result must be nonzero in $HH_1(\Pi)_2$.

But the outside slot and the final bar slot already have path degree at least one each, and the cap operations only **add** nonnegative lengths into the outside slot. Thus both original slots must have $u=0,v=1$. They are consecutive in wrap order. If the last slot has left index $i$, its right index is $H-i-1$, so $i\le H-2$. The product of these two original degree-one entries has counts $(1,1)$ before $t^2$, and is nonzero if $i\ge2$. There is then a unique factorization into two degree-one entries with both down counts positive: the two equations $u_1+v_2=v_1+u_2=1$ force both letters, including the intermediate index. The adjacent-kernel condition therefore kills every such coefficient. Only $i=1$ remains. In (5) the final bar slot is a reflection of the original last path and is untouched by all caps. It therefore traverses only an end edge, even after averaging. No middle edge can carry flow, a contradiction to (7)–(8).

Hence the order-$l$ part can be removed: lift the quadratic relations to full $Y^H$ entries first and then remove forbidden and extra letters by their respective linear lifts. This is exactly the induction of [L, §4], since the new lifts vanish in the next and all smaller truncations. It ends in $\mathfrak n^{d-h+1}=0$, contrary to (16).

For the monogenic case keep the notation of [D, §4]. At ordinary degree $l$ put

```math
H=D-l+2=W-l,\qquad m=\min(h,H-h-1),\qquad G=\max(h,H-h),
```

where $h$ is the special fibre length. The reductions of [D] following its (5) give indices at most $m$, with any two above $G/2$ differing by at least two. For $\rho=m-G/2>0$ the weight bound [D, (7)] is

```math
lH/3-\rho(l/3-1-H/16).
```

If $lH<2p$, even $lm$ is too small. If $2p\le lH<3p$, the same argument as in [D] suffices: $l/H>0.26$ since $lH/(l+H)^2\ge2p/W^2>2p/(12p+24)$. Thus $l\ge 3+3H/16$ for $H\ge42$, while for $H\le41$ use $l\ge\lceil422/H\rceil$.

Otherwise $0\le lH-3p\le5$ and $|l-H|\le4$ by $W^2<12p+24$. Thus $l\ge24$. For $\rho>0$ the subtracted term is at least
$\tfrac12(l/3-1-(l+4)/16)>5/3$, enough. For $\rho\le0$ we have $m\le H/3$, and even $m\le(H-1)/3$ is impossible by $lm\ge p$. Equality $m=H/3$ with $\rho\le0$ forces $h=m,\ H=3m$. Then $lm=p+1$, since $lm=p$ contradicts primality. A surviving monomial must use at least three copies of $q_m$ in the monic relation $x^m=\sum_{i=1}^m q_i x^{m-i}$. But the coefficient of $x^1$ in $x^{3m+1}$ has weight $3m$ and starts with $q_m^3$, with coefficient one by three successive reductions. Multiply by the other $l-3$ factors; the result vanishes by $3m+1+l-3=D$. This removes the term modulo higher ordinary degree, completing the descending induction and the proof of Theorem C.
