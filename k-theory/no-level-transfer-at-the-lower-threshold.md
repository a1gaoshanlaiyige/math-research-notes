# The lower transfer threshold is impossible for every level special fibre

> **导读。** 设有限平坦推前的每个局部几何特殊纤维都满足：被整个根基杀掉的元素正好是根基最后一个非零幂中的元素。不要求纤维是 Gorenstein，也不限制秩。对特征至少 $4096$ 的有限域，这样的推前在两个一般候选厚度中的较低者必然失效。关键是把同一个矩阵积从两边估计：从左边只保留零化理想里的链顶，从右边再多省一个幂次，恰好把这些链顶的贡献杀掉。本稿封住此前剩下的中点情形，非水平纤维仍须另论。研究稿，未经同行评议。

## 1. Statement

Let $p\ge4096$ be prime and put
```math
       W=\lceil\sqrt{12p}\rceil,\qquad D=W-2,\qquad \Delta=W^2-12p.
```
Consider the first Frobenius test on smooth commutative formal groups over a finite field of characteristic $p$. Retain all pullbacks on radical-valued points and a single finite flat transfer, with the $D$-th powers of both radicals zero. In the formal Jacobian case this is the relative $K_0$ test with ordinary finite flat pushforward. As usual, invisible means that the transfer adds no condition on tangent maps.

**Theorem.** Suppose every local geometric special fibre $B_0$ of the transfer is level:
```math
       S=\operatorname{ann}_{B_0}(\mathfrak b)=\mathfrak b^d ,
       \qquad \mathfrak b=\operatorname{rad}B_0,
```
where $d$ is the last nonzero power index, zero for a field. Then the transfer is invisible. In particular the minimum sufficient thickness under this restriction lies in $\{W-1,W\}$.

There is no hypothesis on the rounding remainder $\Delta$, on the rank, or on the dimension of $S$. The upper bound $W$ uses the dual square-zero construction in [A, §1] below. Without the level condition the two candidates are $W-2,W-1$; this argument does not decide between them.

We use four earlier calculations:

* [A: *A first-order obstruction to short Gorenstein transfers*](a-first-order-obstruction-to-short-gorenstein-transfers.md),
* [C: *Complementary socle degrees forced by a short transfer*](complementary-socle-degrees-for-a-short-transfer.md),
* [L: *When the special fibre is level*](two-returns-at-the-level-transfer-bound.md),
* [R: *A necessary resonance for the shortest level transfer*](a-necessary-resonance-for-the-shortest-level-transfer.md).

## 2. An extra cubic block

Suppose we have a non-invisible transfer. Run the moving order argument of [R, §§1–4], with the additional relations proved below at the midpoint only. We recall the notation. After splitting and making the local reduction we have a finite free map $A\to B$ with common residue field $k$, radicals $\mathfrak n,I$, special fibre $B_0=B/\mathfrak n B$, an element $x\in I$ with $x_0^d\ne0$, and a switch
```math
  X=m_x=RT,\quad Y=TR,\quad J=Y_0,\quad
  R:C\to B,\ R(C)=I,\ T(I^{D-1})=T_0(S)=0.
```
Here $C$ is free and a subscript 0 denotes reduction. The special matrix $J$ has longest chain length $d$. We use exactly the adapted Jordan basis of [C, §2] with the length-one refinement of [L, §3]. In particular the tops (last vectors) in $\ker J$ are adapted to the flags of chain lengths, kernel tops (image zero under $R_0$), and socle tops (mapping to $S$, beyond those kernel tops). The length-one socle vectors $c$ satisfy $Rc\in I^2$. The lifted matrix $Y$ shifts each non-top to its successor. Let $q_{ij}$ denote the jump matrix from tops of length $j$ to bottoms (first vectors) of length $i$.

At an order $l$ set
```math
 H=D-l+1,\qquad Z_{jg}=(Y^{H-1})_{\mathrm{top}\ j,\mathrm{bottom}\ g},
 \qquad U_{ig}=-\sum_{j<H-g}q_{ij}Z_{jg}.
```
The sums are formal over all lengths $1,\dots,H-1$ and then evaluated at the actual multiplicities. Each $q$ has order at least one, each $Z$ at least one, and $Z_{jg}$ at least two if $j+g<H$. Thus every $U$ has order at least three. By [R, §§4–6], the only possible stopping order has $H=2d$ and $l\ge9$. Work at such an order. For $2\le i\le d$ and $m\in\mathfrak n^{l-3}$, [R, (4)] and [C, (9)] give the actual matrix identities
```math
        mU_{id}=m q_{id} Z_{dd},\qquad
        mU_d=mZ_{dd}q_{dd},\qquad U_d=U_{dd}.                     \tag{1}
```
Also
```math
  \mathfrak n^{l-1}Y^{H-1}=0,\qquad
  \mathfrak n^{l-2}Y^{H-1}(C)
       \subseteq\operatorname{soc}(A)\otimes
                     (\ker J\cap R_0^{-1}S)                       \tag{2}
```
by [C, §3].

Here is the required vanishing, for every $2\le i\le d$:
```math
            \mathfrak n^{l-6}U_{id}U_d=0,\qquad
            \mathfrak n^{l-4}q_{id}U_d=0.                         \tag{3}
```
The first assertion for $i=d$ alone was proved in [L, §3]. The new proof works for the whole column.

For any entry $\beta$ of $U_{id}$, any $m_0\in\mathfrak n^{l-4}$ and linear functional $\lambda:A\to k$, the direction
```math
                  \mu(a)=\lambda(m_0\beta a),\quad a\in\mathfrak n
```
is of type II in [R, §2]. Namely it kills $\mathfrak n\cap I^2$ by using (1) **after** including $a$ in the outside factors, then applying [C, §3] to $Z$ with the jump as an extra outside factor. It thus gives an augmented deformation over the dual numbers. The image of $I^H$ there vanishes because $m_0\beta\in\mathfrak n^{l-1}$ and $H+l-1=D$.

Consequently, under $\mu$, the jump to a length-$d$ bottom vanishes from every socle top, and from every kernel top of length at least two. Indeed if $c$ is any such vector then $Rc\in I^2$ and $R_0\bar c\in S=\mathfrak b^d$. This includes the length-one socle vectors by our refinement. Replace $Rc$ by a lift of its special value in $I^d$. The difference is in $\mathfrak nB\cap I^2$, so in the deformation it is $\epsilon z$ with $z\in\mathfrak b$. After multiplication by $x$ this changes the first-order term by an element of $x_0\mathfrak b=R_0\operatorname{im}J$. The replacement gives $\epsilon y$ with $y\in\mathfrak b$ and $y\mathfrak b^{d-1}=0$ since $H=2d$. Thus $x_0^{d-2}y\in S$; any $w$ with $R_0w=y$ satisfies $J^{d-1}w=T_0(x_0^{d-2}y)=0$. The evaluated jump vector has this property after subtracting a vector in $\operatorname{im}J$, which does not change its bottom coordinates. There is therefore no length-$d$ bottom component. This is the depth rule of [R, §2], with the length-one extension made explicit.

To prove the first identity in (3), take $m'\in\mathfrak n^{l-6}$ and expand **only the right-hand block**:
```math
                 m'U_{id}U_d=-\sum_{j<d}m'U_{id}q_{dj}Z_{jd}.       \tag{4}
```
On the left of $Z_{jd}$, all coefficients have order at least $l-6+3+1=l-2$. Hence (2) leaves only kernel and socle tops. On the other hand $m' Z_{jd}$ has order at least $l-6+2=l-4$. Testing each entry by $\lambda$, we can therefore apply the type II rule with $\beta$ from $U_{id}$ to the jump $q_{dj}$. Only length-one kernel vectors remain.

For each such vector $c$ write $Rc=a_c\cdot1+\xi_c$, with $a_c=\operatorname{sc}(Rc)\in\mathfrak n$, $\xi_c\in\mathfrak n I$, in the basis of [L, §2]. Its length-$d$ bottom jump modulo $\mathfrak n^2$ is $a_ce$, where $e$ is the length-$d$ bottom coordinate of $T_0(1)$: use $Yc=TRc$ and $T_0(\mathfrak b)=\operatorname{im}J$. Quadratic errors disappear by (2) since $m'U_{id}$ has order at least $l-3$. The remaining sum is
```math
          -m'U_{id}e\,\rho,\qquad
          \rho=\sum_c a_c(Z_{1d})_{c,*}.
```
It is zero by [L, (10)], namely $\mathfrak n^{l-3}\rho=0$. This last identity is where the scalar lemma for level fibres enters; it follows by taking the scalar coordinate of $m x^{H-1}R$ on length-$d$ bottoms. We have not assumed that $\mathfrak n^{l-2}x^{H-1}$ itself is killed by $\mathfrak n$.

For the second assertion of (3), take $m''\in\mathfrak n^{l-4}$. By (1), using the other jump as the extra factor at each replacement,
```math
                  m''q_{id}U_d=m''q_{id}Z_{dd}q_{dd}
                                   =m''U_{id}q_{dd}.
```
All length-$d$ tops map into $S$ under $R_0$. The type II rule just proved annihilates the last product. This completes (3).

## 3. How the central walk is charged

As in [R, §4], one may impose the leading parts of the two products in (3) with $l-6$ and $l-4$ outside letters respectively. The full lifts are homogeneous in the step weight and every term contains a block of $Y^{H-1}$, hence vanishes at every later shorter truncation. All projections in the proof of (3) were used on the actual matrices only. No multiplicity projection is included in the formal corrections. The earlier off-centre exclusions of [R] therefore remain valid: any surviving stopping order must be central.

Recall the walk description there. At such an order write
```math
  p=aH+b,\quad 0<b<H,\qquad l=3a+1+[2b>H],\qquad H+l=W-1 .
```
A nonzero contribution consists of a first outside path, then $a$ triples and possibly a last outside path. Each triple carries two nonnegative counts of downward and upward steps. A **mark** is a triple with no downward step, including an identity with neither step. The first outside path has at least one downward step; in either case the full downward budget is at most $a$, so there must be a mark. By the full-block rule of [R, §4], all unreflected exposed vertices are actual lengths, at most $d$, and the walk estimates put them at least two. Every mark ends at $d$ by [C, (8)], or directly by (1) and [R, (4)] since $H=2d$. Its grouped coefficient is given up to sign by the leading cubic of $U_{id}$ for its starting length $i$.

It follows from (3) that an identity, unless first in the list, must have a **mixed predecessor**: a preceding mark is excluded by the first product, and a strictly downward path cannot end at $d$ from an actual length at most $d$. Also a first identity is impossible immediately after a pure descent from $z_0$ to $d$ along the first outside path, provided $2\le H-z_0\le d$: the unreflected letter is precisely $q_{H-z_0,d}$, so the second product applies. These statements concern grouped contributions on the adjacent-kernel tensor, not individual triple factorizations.

If $l=3a+1$, the walk goes from $z_0$ to $H-z_0$ and has total length $w=H-2b\le a$. Each nonidentity triple pays at least one step. Every identity except possibly the first has a distinct predecessor paying an extra step. With the first outside path this costs at least $a$; equality requires a first identity and an outside path of length one. That path then descends from $d+1$ to $d$, which is excluded above.

## 4. The closed walk

If $l=3a+2$, put
```math
         n=a+1,\qquad z=W-6n,\qquad r=H-b,\qquad M=H-r .
```
By [R, §6],
```math
        H=3n+z,\qquad 12r=\Delta-z^2,\qquad
        12(n-r)>(z-1)^2,\qquad r\le a,\quad M>2r .               \tag{5}
```
The closed walk has $r$ steps of each kind, and its last outside path crosses the edge $M-1,M$.

Let $N\ge1$ be the number of marks. From the **end** of the first mark to the end of the last, each mark after the first pays an upward step, either itself or in its immediately preceding mixed triple. These payments are distinct. The complementary arc goes from $d$ back to $d$ through height at least $M$. Therefore
```math
                    N-1\le r-(M-d)=2r-d .
```
In particular $d\le2r<M$, so the last outside path must cross upwards and end at $z_0\ge M$. The first outside path costs at least $M-d$ downward steps, and each unmarked triple at least one. Hence $N\ge a+M-d-r$, giving $4r\ge a+H-1$.

For clarity, with $u=n-r\ge1$, this says $4u\le2-z$, so
```math
                  (4u-1)^2\le (z-1)^2<12u .
```
Thus $u=1,\ z=-2$, and equality holds in the two counts. We have $H=3a+1,\ r=a,\ M=2a+1$. The first outside path descends from $M$ to $d$ without any upward step. The last mark ends at $d$, so the climb from there to $M$ spends the entire exterior upward allowance. Consequently there is no upward step from $M$ to the **end** of the first mark. After the first outside path we are already at $d$; no unmarked descent can precede the first mark, and this mark is an identity. But the outside letter is $q_{a,d}$, with $2\le a\le d$, again excluded by (3). This contradiction proves the theorem.
