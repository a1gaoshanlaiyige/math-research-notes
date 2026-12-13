# One radical summand must carry the whole obstruction

> **导读。** 把局部特殊纤维的根基分解成互相乘积为零的直和。即使各块集中在不同的零化次数，把它们拼在一起，也不能冒充同一块里出现的许多互补次数。若每块的零化理想都集中在最后一层，且没有孤立的平方零切向量，较低的推前厚度一律不够。矩阵方面，另证在两种相邻长链旁边加任意多条长度一的链，仍不能达到该厚度。研究稿，未经同行评议。

## 1. The block test

Take a prime $p\ge4096$ and put
```math
 W=\lceil\sqrt{12p}\rceil,\qquad D=W-2,\qquad \Delta=W^2-12p.
```
Use the first Frobenius test on smooth commutative formal groups over a finite field: retain all pullbacks and one finite flat transfer on radical-valued points, with the $D$-th powers of both radicals zero. Invisibility means that the transfer puts no additional restriction on tangent maps. On formal Jacobians this tests the ordinary finite flat pushforward on relative $K_0$. Without restrictions the least sufficient thickness is $D$ or $D+1$.

Use the following earlier calculations:

* [D: *Two consecutive candidate thicknesses*](two-consecutive-candidate-thicknesses.md), §§1–3;
* [P: *Rank and thickness cannot both be small*](rank-and-thickness-cannot-both-be-small.md), §§2–3;
* [B: *A logarithmic saving for moving nilpotence bounds*](a-logarithmic-saving-for-moving-nilpotence-bounds.md), §4;
* [S: *Enlarging the switch*](enlarging-the-switch-a-socle-test-at-the-midpoint.md), §§2–5;
* [R: *A necessary resonance for the shortest level transfer*](a-necessary-resonance-for-the-shortest-level-transfer.md), §§2–6;
* [L: *The lower transfer threshold is impossible for every level special fibre*](no-level-transfer-at-the-lower-threshold.md), §§2–4;
* [T: *When the special fibre is level*](two-returns-at-the-level-transfer-bound.md), §§2–3.

Let $B_0$ be a local geometric special fibre, $\mathfrak b$ its radical. Fix any decomposition
```math
                         \mathfrak b=\bigoplus_\alpha V_\alpha
```
into nonzero ideals. Distinct summands have zero product. We can in particular take an indecomposable decomposition as a $B_0$-module. For a summand $V$ write
```math
 S(V)=\operatorname{ann}_V(V),\quad
 d(V)=\max\{j: V^j\ne0\},\quad e(V)=\max\{j:S(V)\subseteq V^j\}.
```
Call $V$ level if $S(V)=V^{d(V)}$. An isolated direction means a socle vector not in $\mathfrak b^2$, equivalently a one-dimensional direct summand with zero multiplication: complement the vector by a subspace containing $\mathfrak b^2$.

**Theorem.** Suppose a transfer is not invisible at $D$. There is a local geometric special fibre and a **single** summand $V$, in its chosen decomposition, with $d=d(V)\ge2$, for which the following hold. Choose $x_0$ generic in $V$, and set
```math
 \mathcal C_V=\{j\ge2:S(V)\cap x_0^{j-1}V\not\subseteq V^{j+1}\}.
```
For some $H\ge2+\max_\alpha d(V_\alpha)$, writing $p=aH+b,\ 0<b<H$,
```math
                    H+3a+1+[2b>H]=W-1 .                          \tag{1}
```

1. For $2b<H$, the interval $[b,H-b]$ contains a member of $\mathcal C_V\cap(H-\mathcal C_V)$. For $2b>H$, put $r=H-b$. If $a>2r-2$, every interval
```math
        [q+1-r,q+r],\qquad r+1\le q\le H-r-1                     \tag{2}
```
contains such a member. In particular when $\Delta\le W-4$,
```math
 |\mathcal C_V\cap(H-\mathcal C_V)|\ge
       \left\lceil\frac{H-2r-1}{2r}\right\rceil\ge3 .
```
These requirements hold even with isolated directions.

2. If there are no isolated directions in this fibre, $V$ is **not level**. Further, $2e(V)\le H$. In case of equality $2b>H$ and, with $e=e(V)$,
```math
     S(V)\ne (S(V)\cap x_0^{e-1}V)+(S(V)\cap V^{e+1}).            \tag{3}
```

Consequently a fibre product over the residue field of arbitrarily many local level algebras of radical depth at least two cannot serve, even if these depths vary. More precisely the transfer is invisible if all its local geometric special fibres have this form (fields are harmless). When $\Delta\le W-4$, even extra isolated directions are harmless. The fibre product condition concerns the **special fibre only**: we do not assume a decomposition of the family over the base ring.

## 2. Ignoring arbitrarily many short chains

We first give the matrix estimate needed at just one point of the proof. Let $A$ be a commutative local Artin algebra over a field of characteristic $p$, with residue field the ground field, radical $\mathfrak n$. Suppose $X$ is a matrix with
```math
 \mathfrak n^u X^v=0\quad(u+v\ge D),\qquad
             \mathcal W(X)=\frac{\operatorname{tr}(X^p)
                                 -(\operatorname{tr}X)^p}{p}\ne0 .
```
The polynomial on the right is evaluated after integral division. We claim the special Jordan lengths cannot all be in
```math
                         \{1,d,d+1\},                            \tag{4}
```
where $d+1$ is the maximum. The number of blocks has no bound.

Indeed $p\le(d+1)(D-d-1)$ by [P, (4)], so $d>1$. Write $Q(z)$ for the companion polynomial matrix of [P, §2]. Its row degrees are bounded by the respective lengths and its coefficients are in $\mathfrak n$. Split the indices into short ($s$, length one) and long ($b$, lengths $d,d+1$). Put
```math
 \begin{split}
 E&=Q_{bb}+Q_{bs}(1-Q_{ss})^{-1}Q_{sb},\\
 R&=(1-E)^{-1}-1=\big((1-Q)^{-1}\big)_{bb}-1 .
 \end{split}
```
All inverses are finite sums. Since $\det(1-Q)=\det(1-Q_{ss})\det(1-E)$ and the short logarithm has no term in degree $p$, [P, (7)] gives
```math
             \mathcal W(X)=[z^p]\sum_{j=1}^{p-1}
                                      \operatorname{tr}(E^j)/j .
```
The short logarithm vanishes in that degree because each step there has degree at most one, and $\mathfrak n^p=0$.

The two budgets are
```math
 \begin{array}{ll}
 [z^t]E \in\mathfrak n^{\max(1,t-d)},&
 \mathfrak n^u[z^t]R=0\quad(t>D-d-u).
 \end{array}                                                      \tag{5}
```
In a Schur term of $j$ factors, the one long row costs at most $d+1$ degrees and the other rows at most one each. The inverse estimate is just [P, (5)] on the long columns.

Let $L$ be maximal with $[z^p]\operatorname{tr}(E^L)\ne0$, so $1\le L\le D-d-1$. Put
```math
   \xi=p-D,\quad b_0=1+\lceil\log_2 L\rceil,\qquad K=D-d-L+3b_0 .
```
For $a+c=L$, the same coefficient of $\operatorname{tr}(E^a R^c)$ is unchanged by maximality. Thus
```math
                       Ld\ge\xi,\qquad L(D-d-L)\ge\xi .
```
For the first estimate use the orders in (5), whose sum on any nonzero product is below $D$. For the second use $L$ inverse leaves, each of degree at most $D-d-(L-1)$ in such a product, and $L<D$.

The useful numerical inequality is
```math
                        D+3b_0+1<4\sqrt{\xi}.                    \tag{6}
```
Indeed for $u=\sqrt p\ge64$, we have $4\sqrt{\xi}>3.89u$ and $D+1<\sqrt{12}\,u$. On $64\le u\le73$, $b_0\le9$. Above this interval use $b_0\le2+\log_2(\sqrt{12}\,u)$; three times this last bound is less than $(3.89-\sqrt{12})u$ at 73, and has smaller derivative. From $Ld,LK\ge\xi$ and $d+K+L=D+3b_0$, we have
```math
      \max(d/K,K/d)\le (D+3b_0)^2/(4\xi)-1<3 .
```
For example $K/d\le(D+3b_0)/d-1-\xi/d^2$.

Use the balanced product argument [B, §4, (11)–(12)] with parameter 3, costs $d,K$, and letters $E,R$. We spell out the small modification. When both exponents are positive expand
```math
                 E^aR^c=E^{a-1}R^c-E^aR^{c-1}
```
up to three times or to purity, then split remaining exponents by paired floors and ceilings of their halves. The maximum of the two weighted coordinates bounds the sum of the corresponding child maxima: in case of opposite dominances the parity error in twice the sum is at most $\max(d,K)$, paid for by the three removed letters. If both children have the same dominance the assertion is immediate. Reserve a last expansion at $(1,1)$. Along a branch there are at most $3b_0$ removals. Each leaf has at least $L-1-3b_0$ outside radical factors, counting siblings at a split by their orders **before** expanding them. Thus $K$ bounds each inverse degree **less one**. For a forward leaf of degree $t$, its excess over $d$ is charged to its radical order by (5). The extra one per inverse leaf is charged in the same way.

More formally one can expand one node at a time, keeping only nonzero products of coefficients with their outside factors. To apply an inverse degree bound before the other branches are expanded, one uses a product modulo the annihilator of the outside ideal. A leaf $R$ of degree $>K+1$ is then zero. A forward leaf of degree $t$ lies in order at least $\max(1,t-d)$, and an inverse leaf in order at least one. Addition of these order bounds in a split remains valid modulo the outside annihilator, since each unexpanded child already supplies its original order. In particular every coefficient above cost $c_*$ at a node lies in radical order at least its degree minus $c_*$, modulo that annihilator. To see this last assertion precisely, simultaneous representatives must also retain the original order of the child; this is possible because powers of $\mathfrak n$ are nested. One may take either the original coefficient or the representative with the stronger bound. This proves at the root
```math
                     \xi\le \max(ad,cK)\qquad(a+c=L).
```
It follows that $L\ge\lceil\xi/d\rceil+\lceil\xi/K\rceil-1$, since otherwise one can make both coordinates smaller than $\xi$. But now
```math
          D+3b_0=d+K+L\ge4\sqrt\xi-1 ,
```
contrary to (6). This proves the claim.

## 3. A witness supported on one summand

By [D, §2] reduce to a split local component $A\to B$ of the original family, with common residue field $k$, radicals $\mathfrak n,I$, and $B_0=B/\mathfrak nB$. One may enlarge the finite residue field to have the chosen decomposition defined, and again for generic choices. Put $d_*=\max d(V_\alpha)$. We have $\mathfrak n^{D-d_*}=0$. A witness is an $x\in I$ with $\mathcal W(m_x)\ne0$, using the notation of §2.

The function $x\mapsto\mathcal W(m_x)$ is Frobenius-semilinear on $I$ and vanishes on $\mathfrak nB$. To see additivity, expand the cross terms in the numerator of the integral polynomial **before dividing**. In the trace of the matrix power each mixed word belongs to a cyclic orbit of size $p$, and all words in that orbit have the same trace. After division and substitution the mixed products are zero since the multiplication matrices commute and $I^p=0$. The correction from scalar trace powers is zero because radical elements have trace in $\mathfrak n$ and $\mathfrak n^p=0$. Homogeneity and vanishing on matrices with all entries in $\mathfrak n$ are immediate.

It follows that one summand $V$ by itself has a witness. Take $x$ with $x_0\in V$ generic there, all other components zero. Put $d=d(V)$; by polarization $x_0^d\ne0$. Thus $m_x$ has maximum special length $d+1$. By the walk bound of [P, §2], $p\le(d+1)(D-d-1)$; in particular $d\ge3$ here. We may assume the whole fibre nonmonogenic by [D, §4] or [P, (9)] as in [S]. Write
```math
       \mathfrak b=V\oplus V',\qquad S=S(V)\oplus S(V') .
```
The zero summand is allowed for $V'$.

Apply the enlarged switch of [S, §2] to $X=m_x$. Thus
```math
 \begin{gathered}
 X=RT,\quad R:C\to B,\ R(C)=I,\quad
 T_0:B_0\to C_0,\quad \ker T_0=S,\quad T(I^{D-1})=0,\\
 Y=TR,\quad J=Y_0,\quad \mathfrak n^u Y^v=0\quad(u+v\ge D-1),\qquad
 \mathcal W(Y)=\mathcal W(X).
 \end{gathered}                                                   \tag{7}
```
A subscript zero denotes reduction. The construction only requires that the whole fibre is nonmonogenic; the proof in [D, §3] uses no genericity on the other summands. Here $J^d=0$ because $x_0^{d-1}\mathfrak b= x_0^{d-1}V\subset S(V)$, and the distinguished chain starting at $T_0(1)$ still has length $d$.

In the adapted basis of [S], every Jordan top maps into $S$ under $R_0$, and for $j\ge2$
```math
      R_0(\ker J\cap\operatorname{im}J^{j-1})
                         =S(V)\cap x_0^{j-1}V .                  \tag{8}
```
Hence **all genuine tops at length at least two lie in $V$**. Choose the simultaneous splitting with the radical degree flag in (8), completing separately at length one by socle vectors in $V,V'$ and kernel vectors as in [S]. In particular at length one a basis vector with image in $\mathfrak b^2$ and nonzero socle image can be chosen to map into $I^2$ under $R$.

## 4. What the stopping order sees

For clarity, use the actual bounds
```math
               l\le D-d_*-1,\qquad H=D-l+1\ge d_*+2
```
at all orders of the moving argument. At any higher order the base radical alone gives zero. Thus the comparisons with augmented deformations in [S, §3] use powers $I^H,I^{H+1}$ which already vanish in the entire special fibre. We never replace the depth of the entire fibre by its potentially smaller value on $V$ in these comparisons.

Recall [S, (7)–(10)]. For chains of lengths $i,j$, $q_{ij}$ is the jump from a length-$j$ top to a length-$i$ bottom, and $Z_{ij}$ is the block of $Y^{H-1}$ from length-$j$ bottoms to length-$i$ tops. Put
```math
      U_{ig}=-\sum_{j<H-g}q_{ij} Z_{jg},\qquad
      V_{ig}=-\sum_{j<H-i} Z_{ij}q_{jg},
```
where subscripted $V_{ig}$ are matrices, not ideal summands. At endpoints $i,g\ge2$, for $m\in\mathfrak n^{l-3}$,
```math
  mU_{ig}=\sum_{H-g\le j\le H-i}m q_{ij} Z_{jg},\qquad
  mV_{ig}=\sum_{H-i\le j\le H-g}m Z_{ij} q_{jg}.                 \tag{9}
```
Since every actual length is at most $d$, these ranges use only $j\ge2$. Consequently [S, (10)] holds with **socle degrees in $V$ itself**: a nonzero first expression requires a genuine top of length $j\ge H-g$ and degree at most $H-i$; a nonzero second expression requires one of length $g$ and degree at most $i$. Indeed (8) places the relevant inputs in $V$ and $\mathfrak b^\nu\cap V=V^\nu$.

The stopping proof [S, §4] now applies verbatim with (8)–(9). It uses all formal colors, even those missing from the actual matrices. The two cubic blocks, including at absent endpoints, are still the unprojected power lifts required there. In particular it gives (1), and any stationary triple requires $i,H-i\in\mathcal C_V$. The one-outside-path case has such a triple in $[b,H-b]$; the two-outside-path case with $a>2r-2$ has one for each specified crossing, with its length in (2). The numerical conclusion is exactly [S, §4], because no lengths in this use of (8) are one. This proves part 1.

For the rest assume there are no isolated directions. Thus $S\subseteq\mathfrak b^2$. In the augmented deformations of [S, §3] let $D_1$ be the first-order correction to multiplication, using basis lifts of $\mathfrak b^2$ in $I^2$. For $s\in S(V')$ we have
```math
                         D_1(s,x_0)\in (V')^2+x_0\mathfrak b .    \tag{10}
```
Indeed write $s$ as a sum of products $uv$ in $V'$. Then $v x_0=0$, so associativity gives
$D_1(uv,x_0)=uD_1(v,x_0)-x_0D_1(u,v)$, with both corrections inside $\mathfrak b$. The first term is in $(V')^2$. Since $x_0V'=0$, every preimage of $V'$ under $R_0$ lies in $\ker J^2$. Also $x_0\mathfrak b=R_0\operatorname{im}J$. Thus a jump from an external genuine socle top, necessarily at length one, contributes **no bottom coordinate at length at least three** under any of these directions. Here and in (10) there is no assumption about the depths of the other summands.

Suppose for the moment $e=e(V)<d$ and $2e\ge H$. Put $c=H-e$, so $3\le c\le e<d$. By (9), a pure upward triple starts at most at $c$, a pure downward triple at least at $e$. In fact the upward one starts **below** $c$: use the short formula for $U_{cg}$ with $Z_{jg}\in\mathfrak n^2$. Internal genuine tops are excluded by [S, (9)] with its one-step gain at depth $e$. External genuine tops are excluded by (10) and $c\ge3$, and kernel tops contribute only to $d$ by [S, (12)] and its proof. Thus [S, §5] applies. More explicitly if $c=e$ and (3) fails, every internal genuine top of degree $e$ occurs at length at least $e$ by the splitting in (8). Hence no pure descent can start at $c$ either. Subtracting the change of $|i-c|$ charges every triple two steps and, on the closed walk through $H-r$, the outside paths together at least two more. This contradicts $r\le a$, while the single outside path would already require a stationary triple. This proves the midpoint assertion conditional on nonlevelness.

## 5. The scalar obstruction on one ideal

Assume henceforth that $V$ is level. In the chosen basis of $B$ lifting 1 and the radical basis let $\operatorname{sc}$ denote the coordinate at 1. We claim
```math
                           \operatorname{sc}(I^{D-2})=0 .         \tag{11}
```
The point here is that the **whole** special fibre need not be level.

Repeat the derivation of [T, (3)] before using its level assumption. In detail, if $z\in I^{D-2}$ had a nonzero scalar coordinate, take a linear functional $\lambda:A\to k$ with $\tau=\lambda(\operatorname{sc}z)\ne0$. We have $z I^2=0$ and $zI\subseteq\operatorname{soc}(A)\otimes S$. Writing
```math
 \lambda(z)=\tau\cdot1+w,\qquad
             \lambda(a z)=\sum_s\mu_s(a)s\qquad(a\in\mathfrak n)
```
coordinatewise, with $s$ running over a basis of $S(V)$ and $S(V')$, gives directions $\mu_s$ killing $\mathfrak n\cap I^2$. They give augmented first-order corrections $D_s$. By associativity $P_s:v\mapsto D_s(s,v)$ is a $B_0$-endomorphism of $\mathfrak b$, and multiplying $z$ by a lift of $v\in V$ gives
```math
                      (\tau+w)v+\sum_s P_s(v)\in S .
```
This formula follows by weighting each coefficient in $\mathfrak n$ of the multiplication table by the corresponding coordinate of $\lambda(az)$. Project to $M=V/V^2$. The right side and the $w$ term vanish, as do all external $P_s$ by (10), valid with any $v\in V$ in place of $x_0$.

Put $Q_V=\operatorname{End}_{B_0}(V)$ and let $R_*$ be its image on $M$. As in [T, §2] this ring is commutative, since commuting two endomorphisms produces a map into $S(V)\subseteq V^2$. We have expressed a nonzero scalar on $M$ as a sum of elements of $R_*$, obtained from the internal $P_s$ by projection to $V$. Each $s$ is a sum of products of $d$ factors in $V$. Split it linearly into those products, **keeping its direction fixed**. For one product $s=u_1\cdots u_d$ the corresponding endomorphism has tangent image in $R_*\bar u_1$: in that augmented deformation
```math
       D_s(u_1\cdots u_d,v)
                  \equiv D_s(vu_2\cdots u_d,u_1)
                                      \pmod{\mathfrak b^2}.
```
This is grouping $d+1$ lifted factors; every first-order correction inside a group is radical and is multiplied by another radical factor. The element $v u_2\cdots u_d$ lies in $S(V)$, so the right side is evaluated by an endomorphism as required.

In every local factor of $R_*$ at least one of these summands is a unit. Combining the resulting cyclic vectors by the factor idempotents gives a cyclic vector on $M$. By genericity $\bar x_0$ is cyclic there, so $Q_V x_0=V$ by Nakayama. It follows that $V^2=x_0V$, since endomorphisms can be moved between the factors of a product. Also the kernel of multiplication by $x_0$ on $V$ is $S(V)$: an element killing $x_0$ kills $Q_Vx_0$. But $S(V)=V^d=x_0^{d-1}V$. All chains of $x_0$ on $V$ therefore have length $d$. On $B_0$ the unit extends one chain by one, and $V'$ contributes only chains of length one. This is exactly (4), impossible by §2. This proves (11).

## 6. The remaining midpoint

We verify that no other use of a level assumption on the whole fibre is necessary. By (8), all genuine tops of lengths at least two belong to $V^d$. Thus the off-midpoint argument [R, §§3–6] applies directly: the two-depth rule there for such a top uses $V^d\subseteq\mathfrak b^d$, and in the enlarged switch every top is either a kernel top or genuine. In particular (9) puts every pure upward triple through $t=H-d$, which excludes $t>d$. For $t<d$ the images and kernels of [R, (5)] still hold: now the spaces $P_i$ there are the entire multiplicity spaces. Its two further relations (7) and (8) only use jumps from tops of length at least two and the two depths in the base. The two walk counts therefore exclude $t<d$. The argument, as in [S], keeps all formal colors throughout.

It remains that $H=2d$. In this case [L, (3)] reads
```math
       \mathfrak n^{l-6} U_{id}U_{dd}=0,\qquad
       \mathfrak n^{l-4} q_{id}U_{dd}=0\qquad(2\le i\le d).       \tag{12}
```
To check its proof, a type II direction formed using an entry of $U_{id}$ and $l-4$ outside factors kills the outgoing jump to a length-$d$ bottom from every internal genuine top by the depth rule ($H-d-1=d-1$); external genuine tops are now covered by (10), since $d\ge3$. Kernel tops of length at least two contribute zero as before. In the first product of (12) expand only the right $U_{dd}$ by the short sum. Each $Z_{jd}$ with $j<d$ supplies two factors, so type II applies. The length-one kernel remainder is the distinguished column times the scalar row of [T, (10)], and vanishes by (11). In that scalar-row calculation all genuine length-one tops were lifted into $I^2$, including the external ones, as allowed in §3. For the second product, (9) moves $q_{id}U_{dd}$ to $U_{id} q_{dd}$ with the indicated outside factors, and type II finishes. This establishes (12) without requiring a level complement.

Finally [L, §§3–4] exclude the walk using only (12), the maximum length $d$, and the same numerical parameters (1): every pure upward triple ends at $d$, an identity requires a mixed predecessor unless first, and the first identity cannot follow an outside pure descent. These are exactly the hypotheses used by those counts. This contradiction proves part 2.

The isolated-direction qualification in part 2 is deliberate. If a socle input is not a sum of radical products, (10) has no reason to hold: its action in a first-order deformation may already be visible in a long tangent direction. The stationary test in part 1 never uses such an input.
