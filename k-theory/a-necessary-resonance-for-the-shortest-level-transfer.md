# A necessary resonance for the shortest level transfer

> **导读。** 设 $d$ 是几何特殊纤维根基的末个非零幂次。若它恰好承载全部零化理想，且单张有限平坦推前能在较低的候选厚度起效，那么上一份工作中移动的幂零界 $H$ 必须恰好停在 $2d$。这把不受限制的秩问题压到一个具体整数检验。证明需要同时控制压缩前后的相邻两步：先数出唯一可能的取整等号，再多用一阶形变中的一个消失幂次，将等号排除。中点本身另有约束，尚未据此断言中点可实现。研究稿，未经同行评议。

## 1. Statement and notation

Use the first Frobenius test on smooth commutative formal groups over a finite field of characteristic $p\ge4096$. In addition to pullbacks retain a single finite flat transfer between algebras on which the $D$-th powers of the radicals vanish. A transfer is invisible when it adds no condition on tangent maps. In the formal Jacobian case this is a statement about relative $K_0$ with ordinary finite flat pushforward.

Write
```math
 W=\lceil\sqrt{12p}\rceil,\quad D=W-2,\quad
 \Delta=W^2-12p.
```
The unrestricted minimum thickness is $D$ or $D+1$. In a local geometric special fibre $B_0$ let $\mathfrak b$ be the radical, $d$ its last nonzero power index (zero for a field) and $S=\operatorname{ann}_{B_0}\mathfrak b$. We assume that the local geometric special fibres are level: $S=\mathfrak b^d$.

**Theorem.** If the transfer at thickness $D$ is not invisible, there is a local geometric special fibre with $d\ge2$ for which the following test passes. Take $H=2d,\ p=aH+b,\ 0<b<H$. Then
```math
            H+3a+1+[2b>H]=W-1.                                  \tag{1}
```
Moreover, writing $w=H-2b$ if $2b<H$ and $r=H-b$ if $2b>H$, we have, respectively,
```math
        3w\ge 2a+1,\quad w\le a,\qquad\text{or}\qquad
        6r\ge a+3H/2-3,\quad r\le a.                             \tag{2}
```
In particular $3\Delta\ge5W-2$. These are necessary conditions, not a construction. The new part is that the stopping height is determined by the special fibre, with no exceptions even at the closest prime end of a rounding interval.

We use the following calculations:
* [A: *A first-order obstruction to short Gorenstein transfers*](a-first-order-obstruction-to-short-gorenstein-transfers.md), in particular §§2 and 5–6;
* [C: *Complementary socle degrees forced by a short transfer*](complementary-socle-degrees-for-a-short-transfer.md), §§2–5;
* [L: *When the special fibre is level*](two-returns-at-the-level-transfer-bound.md), §§2–4.

We recall the precise interface in order to keep track of the orders of vanishing. A non-invisible transfer gives, after splitting and choosing a local component, a finite free map $A\to B$ with common residue field $k$, radicals $\mathfrak n,I$, special fibre $B_0=B/\mathfrak n B$ and a multiplication matrix $X=m_x$ for $x\in I$ reducing to $x_0$ with $x_0^d\ne0$. There is an auxiliary free module $C$ and maps
```math
 X=RT,\quad R:C\longrightarrow B,\quad R(C)=I,\quad
 T(I^{D-1})=T_0(S)=0,\quad Y=TR,\quad J=Y_0.
```
A subscript 0 denotes reduction. The switched matrix has nonzero first integral Witt trace polynomial, $J$ has maximum Jordan length $d$, and
```math
                   \mathfrak n^uY^v=0\quad(u+v\ge D-1).
```
Use the adapted Jordan basis of [C, §2]. A bottom is the starting vector of a chain and a top its last vector. The matrix $Y$ shifts each non-top to the next position. From a length-$j$ top it jumps to position $u$ in length $i$, by $q_{ij,u}\in\mathfrak n$ with $0\le u<\min(i,j)$, bottom numbered zero. As usual these are matrices on the multiplicities. Put $q_{ij}=q_{ij,0}$, and let $P_i$ be the subspace of the length-$i$ multiplicity space whose corresponding tops reduce under $R_0$ into $S$, including zero. Components of a vector of $\ker J\cap R_0^{-1}S$ lie in the respective $P_i$'s.

## 2. Directions of two different depths

At order $l$ in the moving argument let
```math
 H=D-l+1,\qquad t=H-d,\qquad
 Z_{ij}=(Y^{H-1})_{\text{top }i,\text{bottom }j}.
```
Here $H\ge d+2$. At all potential stopping orders below, $l\ge 9$. Consider two families of matrices
```math
 \begin{split}
  U_{ig}&=-\sum_{j<H-g}q_{ij}Z_{jg},\\
  V_{ig}&=-\sum_{j<H-i}Z_{ij}q_{jg}.
 \end{split}                                                     \tag{3}
```
Both have order at least three even before evaluation: $Z_{jg}$ has no constant or linear part for $j+g<H$. We write $U_i=U_{ii}$.

For $m\in\mathfrak n^{l-3}$ and $i,g\ge2$, we have
```math
 \begin{split}
        m U_{ig}&=\sum_{H-g\le j\le H-i}m q_{ij} Z_{jg},\\
        m V_{ig}&=\sum_{H-i\le j\le H-g}m Z_{ij} q_{jg}.
 \end{split}                                                     \tag{4}
```
The first equality for $i\le g$ is [C, (7)] and the identical proof applies if the interval is empty. For the second, $m Y^H$ is zero on a length-$g$ top: this contributes $g-1$ more powers on a bottom, and $H+l-2=D-1$. If the first jump from that top goes to a positive position $u$, its entry supplies another $\mathfrak n$ against a block of $Y^{H-1+u}$, so all such terms vanish. Thus $\sum_j m Z_{ij}q_{jg}=0$. For $j>H-g$, the forbidden letter $q_{jg}$ is the linear part of a block of $Y^H$; its higher terms vanish by $\mathfrak n^{l-1}Z=0$, and the block itself disappears against $mZ_{ij}$ by the power bound. This proves (4). In particular all $m U_{ig},m V_{ig}$ have entries in $\operatorname{soc} A$.

Here is the first-order calculation we will use. For each linear functional $\lambda:A\to k$ form directions
```math
 \mu(a)=\lambda(\gamma a)\quad(a\in\mathfrak n)
```
of two kinds:
* type I: $\gamma=m\alpha$, with $\alpha$ any entry of $Z$ and $m\in\mathfrak n^{l-3}$;
* type II: $\gamma=m'\beta$, with $\beta$ any entry of $U_{ig}$ or $V_{ig}$ for $i,g\ge2$ and $m'\in\mathfrak n^{l-4}$.

Both kill $\mathfrak n\cap I^2$. For type I this is [C, §3], using $maY^{H-1}=TmaX^{H-2}R=0$ for $a\in\mathfrak n\cap I^2$. For type II apply (4) **after** including $a$ in the outside factors. Every term now has a jump which together with $m'$ supplies the $l-3$ powers needed for type I. In particular both directions kill $\mathfrak n^2$, giving an augmented base change to $k[\epsilon]/\epsilon^2$, via $a\mapsto\epsilon\mu(a)$ on $\mathfrak n$.

For type I the image of $I^{H+1}$ in the base change vanishes. For type II the image of $I^H$ already vanishes. Indeed both powers have zero special image, and $\gamma$ belongs to $\mathfrak n^{l-2}$, respectively $\mathfrak n^{l-1}$. It therefore kills the corresponding ideal, and testing the coefficients in a free basis proves the assertions. This is where the actual cubic order of (3) matters.

Let $v$ be a top of length $g\ge2$, possibly a linear combination at that length. We state the resulting bounds for its jump to a length-$i$ bottom, $i\ge2$. In the two directions set $e=H+1,H$, respectively.

* If $g\le c<e-1$ and $R_0\bar v\in S\cap\mathfrak b^c$, then the evaluated jump vanishes for $i>e-c-1$. At $i=e-c-1$ its image lies in $P_i$.
* The same conclusion with $c=g$ holds without the hypothesis on $R_0\bar v$.

For the second assertion $Rv\in I^g$ since the non-top steps are shifts. The image of $xRv$ is $\epsilon y$ with $y\in\mathfrak b,\ y\mathfrak b^{e-g-1}=0$. Indeed $xRv=RYv$ with $J\bar v=0$, so $y=R_0 w$ for the evaluated full jump $w$. Writing $a_0=e-g-1$, we have $x_0^{a_0-1}y\in S$ and $J^{a_0}w=T_0 x_0^{a_0-1}y=0$. The components of $J^{a_0-1}w$ lie in the prescribed top spaces; those of length $a_0$ are precisely the length-$a_0$ bottom components before shifting. For the first assertion replace $Rv$ by a lift in $I^c$ of the same special element. The difference belongs to $\mathfrak nB\cap I^2$, so its image is $\epsilon z$ with $z\in\mathfrak b$: the scalar coefficient belongs to $\mathfrak n\cap I^2$ in a basis lifting the radical into $I$. After multiplication by $x$ the change in $y$ is therefore in $x_0\mathfrak b=R_0\operatorname{im}J$. It can be removed from $w$ by a non-bottom correction, which changes none of the bottom coordinates. This proves both rules.

## 3. Adjacent pure motions off the midpoint

From now until §6 assume $t<d$. We record identities in the actual matrices. All endpoints in these identities are at least two.

For $m\in\mathfrak n^{l-3}$ one has
```math
 \begin{array}{ll}
  mU_{ig}\ne0\ \Longrightarrow\ i\le t\le g\le d,
     & \operatorname{im}(mU_{tg})\ \subseteq\operatorname{soc}(A)\otimes P_t,\\
  \operatorname{im}(mV_{ig})\ \subseteq\operatorname{soc}(A)\otimes P_i,
     & mV_{ig}(P_g)=0\quad(i<d).
 \end{array}                                                       \tag{5}
```
Also $mU_t(P_t)=0$. For the first line use [C, (8)] and the type I rule: in (4) the intermediate tops of $Z$ surviving multiplication by $m q$ are all in the spaces $P_j$, by [C, §3]. As $S=\mathfrak b^d$, the jump out of such a top goes no higher than length $t$ in bottom coordinates, with image in $P_t$ there. For $V$ the $Z$ factor gives the image assertion. If $i<d$, the input on $P_g$ would have to jump to length $j\ge H-i>t$, impossible by type I. Finally $mU_t=m Z_{td} q_{dt}$ by [C, (9)] and its proof, and the same argument applies since $d>t$.

In particular
```math
 \begin{array}{ll}
  \mathfrak n^{l-6}U_t C=0
       & (C=U_{tg}\text{ or }V_{tg}),\\
  \mathfrak n^{l-6}V_{ij} C=0
       & (i<d,\ C=V_{jg}\text{ or, if }j=t,\ U_{tg}).
 \end{array}                                                       \tag{6}
```
Indeed insert a constant projection onto $P_t$ or $P_j$, and its complement, between the factors. For one summand use the left kernel assertion, for the other the right image assertion. In either direction the opposite cubic matrix supplies the extra three factors of $\mathfrak n$. All statements with outside ideal powers here and below mean vanishing against every element of the indicated ideal.

We need two more identities. First,
```math
                        \mathfrak n^{l-4} U_t q_{t,d-1}=0 .        \tag{7}
```
Insert the projection onto $P_t$. Its part vanishes by the left kernel in (5). The complement vanishes by the type II rule tested with the left factor, since $H-(d-1)-1=t$.

Second, suppose $d=t+1$. For $2\le i\le t$ and $C=V_{tg}$ or $U_{tg}$,
```math
                   \mathfrak n^{l-7}q_{id} V_{dt} C=0 .           \tag{8}
```
Let $m'\in\mathfrak n^{l-7}$. We have
```math
 \begin{split}
 m'q_{id}V_{dt}C
    &=m'q_{id}\big(Z_{dt}q_{tt}+Z_{dd}q_{dt}\big) C\\
    &=m'\big(U_{it}q_{tt}+U_{id}q_{dt}-q_{it}U_t\big)C.          \tag{9}
 \end{split}
```
In the first line the outside factors supply $\mathfrak n^{l-3}$. In the second use (4) successively: the only actual summand for $U_{it}$ is $q_{id} Z_{dt}$, those for $U_{id}$ are $q_{it} Z_{td}+q_{id}Z_{dd}$, and $Z_{td}q_{dt}$ can be replaced by $U_t$. In each replacement the remaining jump and $C$ provide the four additional powers. The last term in (9) vanishes by (6). The middle term vanishes by type II on $q_{dt}$, using the entries of $m'C$ in $\mathfrak n^{l-4}$: the maximum output length is $H-t-1=d-1$. In the first term insert the projection onto $P_t$ immediately before $C$; the complementary component vanishes by (5). On $P_t$ use the first type II bound with $c=d$, so the output length is at most $H-d-1=t-1$. This proves (8).

## 4. How the identities enter the walks

We will also use this section with $t\ge d$, without imposing the off-midpoint identities unless stated. We spell out the reduction to paths because ignoring missing chain lengths too early could change the obstruction.

In the moving induction of [C, §5] retain all lengths $1,\ldots,H-1$ formally. One can impose the leading parts of (6)–(8) in any contiguous position with their stated numbers of outside letters, and the single cubic relations whenever $\mathfrak n^{l-3}U_{ig}=0$ or $\mathfrak n^{l-3}V_{ig}=0$. Indeed (3) gives homogeneous lifts in step weight, with every summand containing a block of $Y^{H-1}$, so the corrections vanish on every subsequent shorter slice. In (9) both terms of the first sum have the weight of $V_{dt}$, namely $H$; generally $U_{ig}$ has weight $H+i-g$. No constant projection used inside a matrix proof occurs in the formal corrections.

There is one further permission. If a cyclic word contains a designated cubic block of (3), we may set to zero the entire leading product with any fixed outside sequence for which **some outside vertex** is absent. The full product with (3) then evaluates to zero by that absence, and is again a valid correction with a power block. This does not allow the deletion of an isolated arrow through an absent vertex.

The order argument of [C, §5] therefore applies with these additional relations. A non-invisible transfer forces a stopping order
```math
     H+l=W-1,\qquad p=aH+b,\quad 0<b<H,\quad
                     l=3a+1+[2b>H].                              \tag{10}
```
Here $H\ge12$ and $l\ge9$ by the estimates of [A, §6] (indeed $W\ge222$ and $H$ differs from $W/2$ by at most $\sqrt{2W}$). At this order use the same modified cap as in [A, §5] and [L, §4]. In matrix order a triple from $i$ to $g$ contributes counts $u,v\ge0$, of downward and upward steps respectively; $g=i-u+v$. A pure upward triple means $u=0$, a pure downward triple $v=0$; both include the identity $u=v=0$. A mixed triple has both counts positive.

By [L, §4], grouping by exposed vertices and counts turns a pure upward triple into the leading part of $U_{ig}$, up to sign, and a pure downward triple into that of $V_{ig}$, again up to sign. Either description can be used for identities. These substitutions are on the adjacent-kernel tensor, not identities for individual interior factorizations. They are simultaneous for disjoint triples. The substitutions and the modified-cap argument use only the already valid adjacent kernels. In particular at a pure upward triple we may first hold **all** other raw slots fixed and apply the further permission above. Thus all actual exposed vertices, including the common unreflected vertex of the two outside letters when there are two, have lengths at most $d$. Reflected vertices need not satisfy this upper bound.

The two cases of [A, §§5–6] are as follows.

* When $l=3a+1$, a contributing walk goes from a vertex $z_0$ to $H-z_0$ and consists of the first outside path followed by $a$ triples. Its length is $w=H-2b\le a$, and all vertices lie in $[b,H-b]$, with $b\ge2$.
* When $l=3a+2$, put $r=H-b\le a$. A contributing closed walk consists of the first outside path, $a$ triples, and a last outside path which crosses the edge $H-r-1,H-r$. It has $r$ steps of each kind. All vertices are at least $H-2r\ge2$.

In either case the first outside path uses at least one downward step. If it goes from $z_0$ to $j$ by downward steps only, the raw letter is $q_{H-z_0,j}$: the unreflected first count is zero. The last outside path when present uses at least one upward step. Since in either case there are fewer than $a$ downward steps left for the triples, there is a pure upward triple. It goes through $t$ by [C, (8)], so $t\le d$. For $t=d$ we obtain the conditions of the theorem directly from (10) and [L, §4]. We exclude $t<d$ in the last two sections.

## 5. The walk with one outside path

Assume $t<d$ and $l=3a+1$. An identity must occur at $t$. By the first line of (6) it must be followed by a mixed triple unless it is the last triple. Each nonidentity costs at least one step, and each such mixed successor at least two. Together with the outside path this gives $w\ge a$, with equality requiring the outside path to cost one and the last triple to be an identity. But $w\le a$. Consequently $H-z_0=t$, so $z_0=d$. The outside path goes down to $d-1$: the corresponding raw letter is $q_{t,d-1}$. In cyclic order the last triple is immediately followed by this letter. Relation (7) kills exactly that contribution.

## 6. The walk with two outside paths

Suppose $t<d,\ l=3a+2$. Put $n=a+1,\ z=W-6n,\ M=H-r$. As in [A, §6],
```math
   H=3n+z,\qquad 12r=\Delta-z^2,\qquad
                            12(n-r)>(z-1)^2.                     \tag{11}
```
In particular $H-3r=3(n-r)+z>(z+1)^2/4$, so $M>2r$.

Call each pure upward triple a mark, including identities, and let $N\ge1$ be their number. Their starting vertices are at most $t$. Between the start of the first and the start of the last, each mark other than the last pays at least one upward step, either itself or, if it is an identity, in its immediately following mixed triple by (6). These payments are distinct. The remaining arc passes through height at least $M$, so pays at least $M-t$ upward steps. It follows that
```math
                 N-1\le 2r-d,\qquad d\le2r<M.                   \tag{12}
```
The endpoints of the list of triples are actual exposed vertices and hence at most $d$. The last outside path must cross the stated edge upwards, ending at $z_0\ge M$. The first outside path therefore pays at least $M-d$ downward steps, and every unmarked triple pays at least one. We obtain
```math
                        N\ge a+M-d-r .                           \tag{13}
```
Combining (12) and (13) gives $4r\ge a+H-1$, i.e. $4(n-r)\le 2-z$. By (11), with $u=n-r\ge1$,
```math
                  (4u-1)^2\le (z-1)^2<12u.
```
Thus $u=1,\ z=-2$; all inequalities in the count are equalities. In particular
```math
        H=3a+1,\quad r=a,\quad p=3a^2+3a+1,\quad
        N=M-d,\quad z_0=M=2a+1.
```

The first outside path descends to $d$ without an upward step, so its raw letter is $q_{a,d}$. Each unmarked triple has exactly one downward step. From the start of the last mark to $z_0=M$ we spend at least $M-t$ upward steps, and equality in (12) shows there are **no** upward steps from $z_0$ to the start of the first mark. The triples preceding the first mark are therefore successive descents by one from $d$, ending at some $f\le t$.

There are at most two such descents. Indeed if there were three, the second and third would violate the second line of (6). If there are two and $f=t$, the second and the first mark violate the same identity. Since $t<d$, it follows in all cases that $d=t+1$. The first triple is $V_{dt}$; the second triple is either a further descent or the first mark starting at $t$. Thus the outside letter and these two triples are precisely the product in (8) with $i=a$. Here $2\le a\le t$ by $N=M-d=t-a\ge1$. This contradicts the required nonzero crossing, completing the proof.
