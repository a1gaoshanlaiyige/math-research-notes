# Enlarging the switch: a socle test at the midpoint

> **导读。** 为了研究一张有限平坦推前的极限厚度，可以在两个矩形矩阵之间添一块不改变原乘积的自由空间。选对这块空间后，所有 Jordan 链的顶端都映进特殊纤维的零化理想。于是路径只要停一次，就能同时读出两个互补幂次，不再需要相邻停两次。另一个结论对每个足够大的素数都成立：零化理想至少要伸到停止高度的一半以下；若恰好卡在中点，必须有一类在根基滤过里处于中点、却不能由相应长度的单变量乘积给出。研究稿，未经同行评议。

## 1. The two conclusions

Let $p\ge4096$ be prime. Put
```math
        W=\lceil\sqrt{12p}\rceil,\qquad D=W-2,\qquad
        \Delta=W^2-12p .
```
Consider the first Frobenius test on smooth commutative formal groups over a finite field of characteristic $p$. In addition to all pullbacks retain one finite flat transfer between algebras whose radicals have zero $D$-th power. A transfer is invisible if it adds no condition on tangent maps. For formal Jacobians the operation is ordinary finite flat pushforward on relative $K_0$. With unrestricted rank the minimum sufficient thickness is either $D$ or $D+1$.

We use the following earlier results:

* [C: *Complementary socle degrees forced by a short transfer*](complementary-socle-degrees-for-a-short-transfer.md), §§2–6;
* [R: *A necessary resonance for the shortest level transfer*](a-necessary-resonance-for-the-shortest-level-transfer.md), §§1–4, in particular the depth calculation **before** imposing the level hypothesis;
* [L: *The lower transfer threshold is impossible for every level special fibre*](no-level-transfer-at-the-lower-threshold.md);
* [D: *Two consecutive candidate thicknesses for a single transfer*](two-consecutive-candidate-thicknesses.md), §3.

Suppose the test is not invisible. There is a local geometric special fibre $B_0$, with radical $\mathfrak b$ and socle $S=\operatorname{ann}_{B_0}\mathfrak b$, and a generic $x_0\in\mathfrak b$, as follows. Write
```math
 d=\max\{j:\mathfrak b^j\ne0\},\qquad
 e=\max\{j:S\subseteq\mathfrak b^j\}.
```
Thus $e$ is the **least** degree where the socle has a nonzero associated graded piece. We have $1\le e<d$; put
```math
 \begin{split}
  S_i&=S\cap x_0^{\,i-1}\mathfrak b,\\
  \mathcal C&=\{i\ge1:S_i\not\subseteq\mathfrak b^{i+1}\}.
 \end{split}                                                        \tag{1}
```
Here $\mathcal C$ records actual products of the right length. It can be smaller than the radical degree support of $S$.

**Theorem.** For some integer $H\ge d+2$, writing $p=aH+b,\ 0<b<H$,
```math
                H+3a+1+[2b>H]=W-1,                               \tag{2}
```
both of the following tests apply.

1. One has $2e\le H$. Equality is possible only in the case $2b>H$, and even then requires
```math
                   S\ne S_e+(S\cap\mathfrak b^{e+1}).             \tag{3}
```
In other words, although every socle vector has degree at least $e$, products $x_0^{e-1}v$ in the socle do **not** generate its whole degree-$e$ piece in the equality case.

2. For $2b<H$, the interval $[b,H-b]$ contains a point of $\mathcal C\cap(H-\mathcal C)$. For $2b>H$, put $r=H-b$. If $a>2r-2$, every interval
```math
          [q+1-r,q+r],\qquad r+1\le q\le H-r-1,                  \tag{4}
```
contains such a point. At each point $i$ so obtained, the tangent image of
$\operatorname{End}_{B_0}(\mathfrak b)x_0$ has a strict jump at $H-i$ for the flag specified in §2.

In particular, for $\Delta\le W-4$ we obtain
```math
 |\mathcal C\cap(H-\mathcal C)|\ \ge\
          K=\left\lceil\frac{H-2r-1}{2r}\right\rceil\ge3,\qquad
 \dim_k\operatorname{im}\left(\operatorname{End}_{B_0}(\mathfrak b)x_0
                \longrightarrow\mathfrak b/\mathfrak b^2\right)\ge K. \tag{5}
```
In [C] the corresponding complementary-degree bound required $2\Delta\le W+6$, and used degree support rather than (1). For example $p=4133$ has $W=223,\ \Delta=133$; the possible $(H,r)$ are $(115,7),(112,11),(109,9),(106,1)$. Therefore at least five distinct lengths in (1) are required in complementary pairs, allowing a fixed point.

## 2. Keeping every socle endpoint

As in [C, §2], split and select a non-invisible local component. Its fibre is not level by [L], applied to the component alone. The witness may be chosen over a finite extension, which we enlarge as necessary. Denote the common residue field by $k$. We have a local finite free map $A\to B$, radicals $\mathfrak n,I$, fibre $B_0=B/\mathfrak nB$, and $x\in I$ reducing to $x_0$ with $x_0^d\ne0$. The integral Witt polynomial $(\operatorname{tr}(X^p)-(\operatorname{tr}X)^p)/p$ of $X=m_x$ is nonzero. The nonvanishing conditions are open, so the reductions can be taken generic. The switch of [D, §3] gives
```math
 \begin{gathered}
       X=RT,\quad R:F\longrightarrow B,\quad R(F)=I,\qquad
       T:B\longrightarrow F,\quad T_0(S)=0,\quad T(I^{D-1})=0 ,
 \end{gathered}
```
with $F$ free. Subscripts 0 mean reduction.

**Change of switch.** Add zero columns to $R$ and add to $T$ rows lifting a basis of $(B_0/S)^*$, viewed as forms on $B_0$. The product $X$ does not change. The new rows still kill $I^{D-1}$ since this ideal is contained in $\operatorname{soc}(A)\otimes S$. Thus, with the same letters for the enlarged maps,
```math
                 \ker T_0=S,\qquad
                 \ker J=R_0^{-1}S,\qquad J=T_0R_0 .               \tag{6}
```
For $Y=TR$ the same rectangular trace identity, power bounds and maximal special length hold as in [C]:
```math
       \mathfrak n^u Y^v=0\quad(u+v\ge D-1),\qquad
       J^d=0,\quad J^{d-1}T_0(1)\ne0 .
```
The first assertion for $v\ge1$ follows from $Y^v=TX^{v-1}R$, and for $v=0$ from the bound on the base in [D, (3)]. The other assertions follow from (6) and $R_0J^{d-1}T_0(1)=x_0^d$. The potentially larger multiplicities do not affect the order argument. In particular $\operatorname{im}T_0=kT_0(1)+\operatorname{im}J$ as before.

Take the adapted Jordan basis of [C, §2], with $T_0(1)$ the distinguished length-$d$ bottom. Every top now maps into $S$. The length filtration on tops has images
```math
    R_0(\ker J\cap\operatorname{im}J^{i-1})
                    =S\cap x_0^{\,i-1}\mathfrak b=S_i.
```
Indeed $R_0\operatorname{im}J^{i-1}=x_0^{i-1}\mathfrak b$, and (6) gives the assertion on the kernel. Choose the non-kernel top images as a basis splitting **both** flags $S_i$ and $S\cap\mathfrak b^j$. This is ordinary simultaneous splitting of two finite flags: in each quotient $S_i/S_{i+1}$ take a basis adapted to the induced second flag and lift in that flag. Lift these chosen images to tops of the specified lengths, completing by kernel tops. At length $d$ we can include $x_0^d$ since this whole image is in degree $d$.

As in [C], at lengths $i\ge2$ the bottom images in the tangent space are chosen in fixed complements of $E_{i-1}$ in
```math
        E_i=(R_0\ker J^i+\mathfrak b^2)/\mathfrak b^2,\quad E_0=0.
```
These operations do not change the chosen tops. This is the flag in the theorem; equivalently $R_0\ker J^i$ consists of the $v\in\mathfrak b$ with $x_0^{i-1}v\in S$. A bottom combination with zero tangent image at length $i\ge2$ is arranged to map under $R$ into $I^2$. When $e\ge2$ the same is arranged on all length-one socle tops other than kernel tops, as in [L, §2]. This uses only their images lying in $\mathfrak b^2$, not the level hypothesis. The last-vector gauge leaves these properties intact.

## 3. Two formulas for the cost of a motion

Use the notation of [R, §2]. Thus $Y$ shifts a chain from its bottom to its top, and from a length-$j$ top it jumps to position $u$ of length $i$ with matrix $q_{ij,u}$ in $\mathfrak n$, $0\le u<\min(i,j)$, numbering bottoms by zero. Write $q_{ij}=q_{ij,0}$. At order $l$ put
```math
 H=D-l+1,\quad Z_{ij}=(Y^{H-1})_{\mathrm{top}\ i,\mathrm{bottom}\ j},
 \qquad
 U_{ig}=-\sum_{j<H-g}q_{ij}Z_{jg},\quad
 V_{ig}=-\sum_{j<H-i} Z_{ij} q_{jg}.                            \tag{7}
```
We work with $H\ge d+2,\ l\ge3$. The two sums have order at least three since $Z_{ij}$ has order at least one, and at least two for $i+j<H$. For $m\in\mathfrak n^{l-3}$ and $i,g\ge2$, the alternative formulas [R, (4)] read
```math
 mU_{ig}=\sum_{H-g\le j\le H-i}m q_{ij}Z_{jg},\qquad
 mV_{ig}=\sum_{H-i\le j\le H-g}m Z_{ij}q_{jg}.                  \tag{8}
```
In particular $mU_{ii}=mV_{ii}$ by [C, (9)] and its proof. The change in §2 preserved all hypotheses used here.

For clarity recall the depth test. If $\alpha$ is an entry of $Z$, and $\lambda:A\to k$ a linear functional, then $\mu(a)=\lambda(m\alpha a)$ on $\mathfrak n$ kills $\mathfrak n\cap I^2$. This follows by writing $maY^{H-1}=TmaX^{H-2}R$ and counting powers. In the resulting augmented deformation over the dual numbers $I^{H+1}$ maps to zero. If $\alpha\in\mathfrak n^2$, already $I^H$ maps to zero: it has zero special image, and $m\alpha I^H=0$ by $H+l-1=D$. We use the stronger observation for the **short sums** (7), not for every term of (8).

Concretely, let $v$ be a top lifting $s\in S$, with $Rv\in I^2$, and $s\in\mathfrak b^\nu,\ 2\le\nu\le d$. Under $\mu$ the outgoing jump to a length-$j$ bottom, $j\ge2$, vanishes for
```math
     j>H-\nu,\qquad\text{or for }j>H-1-\nu
                             \text{ if }\alpha\in\mathfrak n^2.    \tag{9}
```
A kernel top with $Rv\in I^2$ has no such jump at all. Indeed the first-order term in multiplication of $s$ by a radical element defines $P_s\in Q=\operatorname{End}_{B_0}(\mathfrak b)$ by associativity. The evaluated jump has image $P_s(x_0)$ modulo $x_0\mathfrak b+S$, by $RYv=xRv$. Replacing $Rv$ by a lift in $I^\nu$ changes the first-order term only by $x_0\mathfrak b$, since the lift difference is in $\mathfrak n B\cap I^2$. The new first-order term $y$ satisfies $y\mathfrak b^{H-\nu}=0$, with exponent reduced by one in the stronger case. Thus any preimage of $y$ under $R_0$ is killed by $J^{H-\nu}$, respectively $J^{H-1-\nu}$, by (6). This proves (9), since neither adding a non-bottom nor adding a kernel vector affects bottom coordinates of length at least two. This argument also works for length-one inputs with $Rv\in I^2$, and proves the kernel assertion by choosing the lift zero. For more detail see [C, §3] and [R, §2].

It follows that
```math
 \begin{array}{ll}
 mU_{ig}\ne0:& \text{some genuine socle top of length }j\ge H-g
                   \text{ has degree }\nu\le H-i,\\
 mV_{ig}\ne0:& \text{some genuine socle top of length }g
                   \text{ has degree }\nu\le i .
 \end{array}                                                      \tag{10}
```
Here a genuine top means that its image in $S$ is nonzero, and degree is the greatest radical exponent containing that image. In (8) every actual intermediate length $j$ is at least $H-d\ge2$. Apply (9) to the jump in a surviving summand, using its accompanying entry of $Z$ to form $\mu$. The input tops in the two sums have lengths $j,g$ respectively and **all** their images are in $S$. Thus every nonzero input image has degree at least that length. This gives (10).

In particular a single nonzero $mU_{ii}=mV_{ii}$ gives
```math
 i,\ H-i\in\mathcal C,\qquad
 \operatorname{im}(Qx_0)\cap E_{H-i}\ne
                 \operatorname{im}(Qx_0)\cap E_{H-i-1},            \tag{11}
```
where the image is taken in the tangent space. Indeed (10) forces exact degrees. For the last assertion take $j=H-i$ in $mZ_{ij}q_{ji}$. For every $a\in\mathfrak n$, $maZ_{ij}$ kills the length-$j$ tangent kernel by the choice in §2 and $T(I^{D-1})=0$. Therefore when contracting against the jump we can write a row of $mZ_{ij}$, modulo forms annihilating $\mathfrak n$, in a basis of the annihilator of that tangent kernel with coefficients in the span of its entries. Some such coordinate, tested by some $\lambda$, gives a direction for which the length-$j$ bottom projection is nonzero in the tangent complement. The representative $y$ in the proof of (9) has a preimage killed by $J^j$. Non-bottom images lie in $\mathfrak b^2$; the remaining lower lengths, and the possible socle correction, have tangent image in $E_{j-1}$. This proves the strict jump.

Finally, if $e\ge2$, the short formula for $U$ gives
```math
             m U_{ig}\ne0\ \Longrightarrow\
              i\le H-e,\qquad i\le H-e-1\ \text{or}\ i=d .       \tag{12}
```
The first bound is (10). In (7) each entry of $Z_{jg}$ has order at least two. Thus every genuine socle top, including length one, gives the stronger bound in (9). Kernel tops of length at least two give zero. For a length-one kernel vector $v$, write $Rv=a_v\cdot1+\xi$ with $a_v\in\mathfrak n,\ \xi\in\mathfrak n I$. Under $\mu$, $Yv=TRv$ has bottom projection only in the distinguished length $d$, since $T_0\mathfrak b=\operatorname{im}J$. This proves (12).

## 4. A single stationary triple

Apply [C, §5] and [R, §4] with no level assumption. Explicitly, allow the leading cubic of each full $U_{ig}$ or $V_{ig}$ whenever that matrix is killed by $\mathfrak n^{l-3}$, with $l-3$ outside letters. The lifts in (7) contain a block of $Y^{H-1}$ in every term and vanish on each later, shorter formal slice. They use no projections onto particular multiplicity vectors. All lengths $1,\ldots,H-1$ are retained formally, even absent ones; the same power-block argument permits the zero relation on a designated cubic with outside letters through an absent vertex. Thus the change of switch and the tests (10)–(12) preserve the moving argument without needing a cyclic complex for a subset of lengths.

At the stopping order (2) holds with $l=3a+1+[2b>H]$. We recall the precise walk consequences. A nonzero grouped contribution uses the first outside path, then $a$ triples, and a last outside path only if $2b>H$. A segment from $i$ to $g$ has downward and upward counts $u,v\ge0$, $g=i-u+v$, cost $u+v$. The first outside path has a downward step, the last when present an upward step. At a triple with $u=0$, called pure upward, we may use $U_{ig}$; at one with $v=0$, called pure downward, we may use $V_{ig}$. These identifications are of leading cubics up to sign on the adjacent-kernel tensor, with the exposed vertices and counts fixed, as in [R, §4]. A stationary triple has both counts zero, so either test can be used on the very same grouped contribution. It therefore implies (11).

* If $2b<H$, the path goes from $z_0$ to $H-z_0$, has length $w=H-2b\le a$, and stays in $[b,H-b]$. One triple is stationary, since the outside path has positive cost.
* If $2b>H$, the path is closed and uses $r=H-b\le a$ steps of each kind. For each $q$ in (4) take the nonzero flow for which the last outside path crosses the edge $q,q+1$, as in [C, §5]. Every vertex lies in $[q+1-r,q+r]$. At most $2r-2$ triples can be nonstationary.

In either case all the indicated vertices are at least two, and there is a pure upward triple because the first outside path spends a downward step. Consequently the exposed unreflected vertices are actual lengths by the designated-cubic rule above. This proves assertion 2. If $\Delta\le W-4$, only the second case occurs. Then $n=a+1,\ z=W-6n$ give
```math
    12r=\Delta-z^2,\quad 2H=W+z,\quad
    6(a-2r+1)=W-\Delta+z^2-z\ge4,\quad H\ge6r+2 .
```
Each point serves at most $2r$ of the $H-2r-1$ intervals; the distinct complementary indices give distinct tangent jumps. This proves (5).

## 5. Paying for departures from the centre

Suppose $2e\ge H$. Put $c=H-e$; then $c\le e<d$. The heights at issue are greater than four, so $e\ge2$. By (12) **every pure upward triple starts strictly below $c$**. By (10) every pure downward triple starts at or above $e$. These statements rule out all stationary triples, so the case $2b<H$ is already impossible.

We claim that if $2e>H$, or if $2e=H$ but (3) fails, then **every pure downward triple starts strictly above $c$**. Only the second case needs proof. A pure downward triple starting at $c=e$ must end at $g<e$ since a stationary triple is impossible. By (10) a genuine top at that shorter length has degree exactly $e$. But $S=S_e+(S\cap\mathfrak b^{e+1})$, and the simultaneous splitting in §2 places every genuine top of degree $e$ at length at least $e$. This is a contradiction.

Measure height by $f(i)=|i-c|$. In either of the claimed cases, every triple satisfies
```math
                   u+v-\big(f(g)-f(i)\big)\ \ge\ 2 .             \tag{13}
```
For a mixed triple use $u,v\ge1$ and $|g-i|=|u-v|$. For a pure triple its first unit step goes toward $c$, and all further steps can increase the distance by at most one each.

In the closed walk choose $q=H-r-1$ and put $M=H-r$; by [R, (11)] we have $H>3r$, so $M>c$. Each outside path has nonnegative cost after subtracting the change in $f$. Together they pay at least two. Indeed, if the walk starts at $z_0\ge M$, its first outside path either is mixed or starts by a descent above $c$. If $z_0<M$, the last outside path has visited height at least $M$ and returns to $z_0$, so it takes a downward step above $c$. Equivalently, as that path must also use an upward step, it is mixed in this latter case. Summing (13) and the outside costs around the walk gives $2r\ge2a+2$, contrary to $r\le a$. This proves assertion 1.

Thus the obstruction is sensitive not just to which radical powers contain socle classes, but to how far a class at a given degree can be produced along a single generic multiplication chain. No sufficiency is asserted for these tests.
