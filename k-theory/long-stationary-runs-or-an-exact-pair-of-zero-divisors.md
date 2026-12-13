# Long stationary runs or an exact pair of zero divisors

> **导读。** 一张推前若能在较低的候选厚度起效，同一条路径就要反复停在某些长度上。每次停步用的两个一阶方向虽然未必能一起变形，却在所有长度上给出同一个模自同态。这样，连续停步迫使特殊纤维具有很高的重数，或者具有一对互为全部零化子的元素。在舍入余量有界时，前一条路要求秩至少达到 $p^{3/2}$ 量级；后一条路还要求乘法链的重数关于一个指定的中点成镜像。研究稿，未经同行评议。

## 1. The alternative

Let $p\ge4096$ be prime, and put
```math
 W=\lceil\sqrt{12p}\rceil,\qquad D=W-2,\qquad
 \Delta=W^2-12p\le W-4.
```
Use the first Frobenius test for smooth commutative formal groups over a finite field: all pullbacks and one finite flat transfer on radical-valued points, with the $D$-th powers of both radicals zero. A transfer is invisible if it adds no condition on tangent maps. For formal Jacobians this tests ordinary pushforward on relative $K_0$. Without a rank restriction the least sufficient thickness is $D$ or $D+1$.

We use:
* [A: *One radical summand must carry the whole obstruction*](one-radical-summand-and-the-short-transfer-obstruction.md), §§1, 3–4;
* [S: *Enlarging the switch*](enlarging-the-switch-a-socle-test-at-the-midpoint.md), §§2–4;
* [C: *Complementary socle degrees*](complementary-socle-degrees-for-a-short-transfer.md), §§3–5;
* [J: *A deep jump in the image of a radical endomorphism*](a-deep-jump-in-the-image-of-a-radical-endomorphism.md), §§2–4.

After geometric splitting, choose any decomposition of each special radical into indecomposable ideals. The following conditions concern a **single** such summand $V$ over a residue field $k$. Put
```math
 S_V=\operatorname{ann}_V V,\quad d=\max\{j:V^j\ne0\},
 \qquad Q=\operatorname{End}_{B_0}(V),
```
where $B_0$ is the corresponding local special algebra. For generic $x\in V$ write
```math
 h_j=\dim_k\operatorname{im}\big(S_V\cap x^{j-1}V
                  \longrightarrow V^j/V^{j+1}\big),\qquad j\ge2. \tag{1}
```
These numbers count independent socle classes of the indicated degree attained by actual multiplication chains.

**Theorem.** If a transfer is not invisible, there is an active $V$ as above and a stopping height $H$ with
```math
 p=(a+1)H-r,\quad W=H+3(a+1),\quad
 12r=\Delta-(W-6(a+1))^2,\quad
 H\ge6r+2,\quad a>2r-2,\quad 2\le t=H-d\le2r .                \tag{2}
```
At least one of the following alternatives holds.

**Large multiplicities.** Put
```math
 M=\left\lfloor\frac{H-1-\lfloor H/2\rfloor}{2r}\right\rfloor,
 \qquad N=\left\lceil\frac{a-2r+2}{r}\right\rceil .
```
For each interval of $2r$ consecutive integers in $(H/2,H)$ one has
```math
             \sum_{j\text{ in the interval}}\min(h_j,h_{H-j})
                      \ \ge N,                                   \tag{3}
```
with $h_1=0$. In particular
```math
           \dim_k S_V\ge 2MN,\qquad
           \operatorname{rank}(\text{transfer})\ \ge\
                  1+\dim_k V\ \ge\ 1+HMN .                      \tag{4}
```
Here rank is the rank of the finite free algebra defining the transfer, not the rank of a homomorphism on groups.

**Exact pair.** One has
```math
 Qx=V,\qquad V^2=xV,\qquad \ker(x:V\to V)=S_V.
```
In this case $h_j$ is exactly the number of length-$j$ Jordan chains of $x$ on $V$, there are no length-one chains, and
```math
 h_j=h_{H-j}\quad(2\le j\le H-2),\qquad
       \min\{j:h_j\ne0\}=t,\qquad \max\{j:h_j\ne0\}=d.           \tag{5}
```
If the **whole** special radical has no isolated socle directions, then $h_d=h_t=1$. The image $R$ of $Q$ on $V^2$ is a commutative local algebra, identified with its regular module by $r\mapsto r x^2$. In it multiplication by $x$, denoted by $\tau$, has a partner $\alpha$ such that
```math
         \operatorname{ann}_R\tau=\alpha R,\qquad
         \operatorname{ann}_R\alpha=\tau R.                       \tag{6}
```
Neither member is a unit or zero. Also $V/V^2\simeq R/\tau R\simeq S_V$ as modules for $R$.

In the first case (4) is of order $p^{3/2}$ or larger for bounded $\Delta$ along any sequence with $p$ tending to infinity; existence of an infinite sequence in such a strip is not needed or asserted. Neither alternative is claimed sufficient. The distinction between (1) and the multiplicity of an arbitrary auxiliary matrix is important for this conclusion.

## 2. One operator for all lengths

Use the split local map $A\to B$ with radicals $\mathfrak n,I$, special fibre $B_0$, and $\mathfrak b=\operatorname{rad}(B_0)=V\oplus V'$ as in [A]. Thus $VV'=0$. We write $S=\operatorname{ann}_{B_0}\mathfrak b$. Take a witness $\hat x$ reducing to $x$, with $x^d\ne0$. Use the enlarged switch
```math
     m_{\hat x}=\mathcal R T,\quad Y=T\mathcal R,\quad J=Y_0,
     \qquad \mathcal R_0:F_0\twoheadrightarrow\mathfrak b,\quad
     \ker J=\mathcal R_0^{-1}S,\quad \mathcal R_0 J=x\mathcal R_0 .
```
The subscript denotes reduction. A chain goes from its bottom to its top. The notation $q_{ij}$ is for jumps from length-$j$ tops to length-$i$ bottoms in the last-vector gauge of [S]. At order $l$ put
```math
 H=D-l+1,\quad Z_{ij}=(Y^{H-1})_{\text{top }i,\text{bottom }j},
 \qquad U_j=-\sum_{u<H-j}q_{ju}Z_{uj}.
```
Here $H$ exceeds every special radical depth by at least two. In particular $Z$ has entries in $\mathfrak n$. The matrices $U_j$ have order at least three, and for $j\ge2,\ i=H-j\ge2$ we have, by [J, §2],
```math
      mU_j=mZ_{ji}Z_{ij},\qquad
        m\in\mathfrak n^{l-3},\qquad
      Z_{ji}\equiv q_{ji},\quad Z_{ij}\equiv q_{ij}
                        \pmod{\mathfrak n^2}.                   \tag{7}
```
As usual an absent block contributes zero.

For a direction $\mu(b)=\lambda(m\beta b)$ on $\mathfrak n$, with $\beta$ a linear combination of entries of $Z$ and $\lambda:A\to k$ linear, the dual-number deformation is augmented and the image of $I^{H+1}$ vanishes by [J, §3]. Let $\mathcal D$ be the span of **all** these directions at this order, with $m,\lambda$ allowed to vary. The same properties persist on the span: the functionals kill $\mathfrak n\cap I^2$ and the coefficients of $I^{H+1}$ in a free basis. We denote by $q^\mu$ the evaluated jumps.

Define $z_\mu\in\mathfrak b$ by the image $\epsilon z_\mu$ of $\hat x^{H-1}$ in this deformation, where $\epsilon^2=0$. Indeed the special image is zero and the augmentation is zero on $I^2$. Then $z_\mu\mathfrak b^2=0$, and
```math
        \Sigma_\mu(v)=z_\mu v\in S_V\cap V^2\quad(v\in V).
```
This map carries the action of $Q$ through multiplication: $\Sigma_\mu(Pv)=P\Sigma_\mu(v)$. In a second direction $\nu\in\mathcal D$ choose a radical-valued lift $\tilde z_\mu$ and form the endomorphism
```math
  L_{\mu\nu}(v)=\operatorname{pr}_V
        \big(\epsilon^{-1}\tilde z_\mu\tilde x\tilde v\big).
                                                                    \tag{8}
```
Division means identifying the square-zero module with $B_0$, not cancelling a zero divisor. Since $z_\mu x\in S$, this is precisely the restriction and projection of the socle operator $P^\nu_{\Sigma_\mu(x)}$ of [J, (6)] with the displayed choice of lift. In particular $L_{\mu\nu}\in Q$. We may regroup the product and instead use $P^\nu_{\Sigma_\mu(v)}(x)$, with lift $\tilde z_\mu\tilde v$. No tacit commutation of arbitrary radical endomorphisms is involved.

## 3. The spaces on which an evaluated jump acts

Write $M_j$ for the actual length-$j$ multiplicity space of $J$. It is the graded piece for $\ker J^j$ on $F_0/(\operatorname{im}J+\ker J)$, for $j\ge2$. This last space is $\mathfrak b/(x\mathfrak b+S)$ via $\mathcal R_0$, with filtration the images of
```math
             \{v\in\mathfrak b:x^{j-1}v\in S\}.
```
It is the sum of the corresponding quotient for $V$ and a space contributed by $V'$ entirely at $j=2$. Let $M_j^V$ be its active graded piece. In particular the action of $Q$ is defined on $M_j^V$. Write $C_j$ for the space in (1), of dimension $h_j$. There are natural surjections
```math
       \eta_j:M_j\twoheadrightarrow C_j,\qquad
               [v]\longmapsto [x^{j-1}v].
```
Adding a vector of the preceding filtration kills the product; adding $x\mathfrak b$ changes it only by a vector in $V^{j+1}$. These maps are already onto on $M_j^V$ and the external summand maps to zero. Each $C_j$ is a $Q$-module since its defining subspaces are preserved.

We claim that for $i+j=H,\ i,j\ge2$,
```math
 \begin{split}
       q^\mu_{ij}&:M_j\longrightarrow M_i
                   \ \text{factors through }C_j,\\
       \eta_i q^\mu_{ij}[v]&=[\Sigma_\mu(v)]\quad(v\in V),\\
       \operatorname{pr}_{M_j^V}q^\nu_{ji}q^\mu_{ij}|_{M_j^V}
                   &= L_{\mu\nu}|_{M_j^V}.                         \tag{9}
 \end{split}
```
Here and below an operator on a graded piece means the induced operator, rather than an assertion that a particular splitting is stable.

For the first line recall [J, (6)–(7)]. If the top has image $s$, choose a lift in $I^j$. The projected jump is the length-$i$ bottom of $y=P_s^\mu(x)$, and $y\mathfrak b^i=0$. If $s\in V^{j+1}\cap S_V$ take the lift one step deeper; then $y\mathfrak b^{i-1}=0$, leaving no such bottom. This includes the zero top image. For a representative $v$ with $x^{j-1}v\in S_V$, use specifically the lift $\hat x^{j-1}\hat v$ of $s=x^{j-1}v$. The identity
```math
              x^{i-1}y=\epsilon^{-1}\hat x^{H-1}\hat v
                         =\Sigma_\mu(v)
```
is the second line, since $y$ belongs to the $i$-th filtered subspace. The rule for the projected jump is valid for an arbitrary such representative: non-bottom positions of longer chains change the top image by socle elements in $V^{j+1}$, already shown immaterial. For the third line take the second jump using the lift of $\Sigma_\mu(v)$ from (8); by the first line only its class in $C_i$ matters. That output is $L_{\mu\nu}(v)$ on the active piece. This proves (9). In particular the pair induces the same action as $L_{\mu\nu}$ on $C_j$, with no external projection needed there.

For any $m,\lambda$ as above the entrywise evaluation
```math
             A_j(m,\lambda)=\lambda(mU_j)
```
is a **common** linear combination of these pairs in all complementary lengths. Indeed, restrict the form $(b,c)\mapsto\lambda(mbc)$ to the span of entries of $Z$ in both slots. It is a sum of tensors of its rows, by passage to its nondegenerate quotient. Each row comes from a direction in $\mathcal D$; applying the decomposition to (7) gives
```math
            A_j(m,\lambda)=\sum_{\mu,\nu} q^\nu_{ji}q^\mu_{ij}.   \tag{10}
```
Scalars may be absorbed in the directions. In particular all these matrices factor through $C_j$ and on $C_j$ act as one element $L(m,\lambda)=\sum L_{\mu\nu}\in Q$. We do not extend the row decomposition to a larger rectangle with only one slot in that span.

## 4. When a pair is invertible

The algebra $Q$ is local by indecomposability and the Fitting lemma. Suppose that some $L_{\mu\nu}$ is invertible. By (8) its image is contained in $Qx$; hence $Qx=V$. It follows that $V^2=xV$ and that $\ker(x|_V)=S_V$: for $u=P x$ one has $u v=xP(v)$. As $d\ge2$, indecomposability gives $S_V\subseteq V^2$ (otherwise split off a line by taking a complement containing $V^2$). Thus all Jordan chains have length at least two, $M_j^V=C_j$ under $\eta_j$, and their dimensions are the multiplicities of multiplication by $x$. This also follows directly from $V^j=x^{j-1}V$ and the Jordan basis.

By (9), $h_j\le h_{H-j}$ whenever $2\le j\le H-2$: the induced invertible operator factors through $C_{H-j}$. Interchange $j,H-j$ to get (5). In particular the least socle degree is $t$.

We verify the ring assertion. On $V^2$ any two members $P,Q'$ of $Q$ commute, as both orders send $v w$ to $P(v)Q'(w)$. Their image $R$ is commutative local, cyclic on $V^2$ with generator $x^2$. A member killing the generator acts as zero there, giving the regular representation. It also acts as zero on $V/V^2$: its lift sends $x$ into $\ker(x|_V)=S_V$, and for arbitrary $v$, $xP(v)=P(xv)=0$. Now $R\to V/V^2,\ r\mapsto r x\bmod V^2$ is onto with kernel $\tau R$. Indeed if $P(x)=x w$, $P$ acts on $V^2$ by multiplication by $w$, and for $w=Q'x$ this is $\tau Q'$ there.

Set $u=\Sigma_\mu(x)$. We have $S_V=Qu$: on $s\in S_V$, (8) is also the projection of $P^\nu_s(u)$, using a lift of $s$ in $I^2$; $L_{\mu\nu}$ is bijective on $S_V$. Moreover $\Sigma_\mu:V/V^2\to S_V$ is injective. If $\Sigma_\mu(v)=0$, then $\tilde z_\mu\tilde v$ in (8) is a multiple of $\epsilon$ with radical coefficient, so $L_{\mu\nu}(v)\in V^2$. Invertibility gives $v\in V^2$. Since $\Sigma_\mu$ commutes with $Q$, it is an isomorphism onto $Qu$. Under the regular representation take $\alpha$ corresponding to $u$; then $S_V=\operatorname{ann}_R\tau$ and the isomorphism just proved gives (6). Here $d\ge H-2r>2$ ensures that $\tau$ is nonzero, and it is nilpotent.

Finally, suppose some **sum** $L(m,\lambda)$ from (10) is a unit. Some pair is a unit, so all the preceding conclusions apply. In addition $A_d(m,\lambda)$ must act invertibly on $C_d$. Assume there are no isolated directions anywhere in $\mathfrak b$. In the short expression for $U_d$ each $Z_{ud}$, $u<t$, has order at least two. The corresponding directions therefore kill $I^H$, as in [S, §3]. All genuine tops of length at least two have special image in $S_V\subseteq V^t$, so cannot jump to a length-$d$ bottom by the strengthened depth rule. For length one we choose the genuine top images adapted to $S_V\oplus S(V')$. An external image in $S(V')\subseteq(V')^2$ also contributes nothing to that bottom: $P_s^\mu(x)$ has zero projection to $V$ modulo $xV+S_V$. To see this use lifts of two external factors for $s$; by grouping either external factor with $x$ first, the result after division by $\epsilon$ is external, since the first-order coefficient is radical. A change of lift in $I^2$ adds only $x\mathfrak b$. Kernel tops of length at least two give zero, and a length-one kernel top can contribute only the distinguished bottom, by [S, §3]. Thus the image of $A_d(m,\lambda)$ has dimension at most one. This proves $h_d=h_t=1$ in this case.

## 5. How much space a run requires

We may now assume that every $L(m,\lambda)$ in (10) is a nonunit. Write $\mathfrak r=\operatorname{rad}Q$. If $k_0\ge1$ and
```math
               \mathfrak n^{l-3k_0}U_j^{k_0}\ne0,                \tag{11}
```
where $3k_0\le l,\ 2\le j\le H-2$, we claim that
```math
                         \min(h_j,h_{H-j})\ge k_0.               \tag{12}
```

First consider the span $\mathcal A_j$ of the matrices $A_j(m,\lambda)$. Condition (11) implies that a product of $k_0$ elements of $\mathcal A_j$ is nonzero. Indeed choose $b\in\mathfrak n^{l-3k_0}$ and $\lambda$ detecting the product. Form the tensor with entries
```math
       \lambda\big(b (U_j)_{s_1t_1}\cdots(U_j)_{s_{k_0}t_{k_0}}\big).
```
In each slot with all others fixed we obtain an element of $\mathcal A_j$, since each other factor has order at least three. The tensor belongs to $\mathcal A_j^{\otimes k_0}$, as is immediate by extending a basis in each slot. Matrix multiplication applied to the tensor is nonzero by choice. This argument avoids the invalid step of supposing that (7) can simply be used $k_0$ times while losing an order at every substitution.

Each of the factors kills $\ker\eta_j$ and acts through $\mathfrak r$ on $C_j$. Thus a product of $k_0-1$ radical actions is nonzero there, since the final matrix still sees a nonzero input. On a space of dimension $h$ over $k$, $\mathfrak r^h$ acts by zero: the radical filtration drops strictly until zero. This proves $h_j\ge k_0$.

If any individual pair $L_{\mu\nu}$ is invertible we have (5) already, so the other bound follows. Otherwise all individual pairs, including those obtained by mixing directions in different decompositions, belong to $\mathfrak r$. Expand a nonzero product using (10) and choose a nonzero product of $2k_0$ alternating jumps. Remove the rightmost and leftmost jumps. The intervening $k_0-1$ pairs now act on $C_{H-j}$ through $\mathfrak r$, using (9) in the opposite order. Their action must be nonzero there because the leftmost jump kills the kernel of the projection to that space. This proves (12), including $k_0=1$ by the same factorization.

## 6. Counting runs without choosing matrix entries

We explain why (11) can be required for each run in a detecting walk. In the moving argument of [C, §5] add the leading term of $U_j^{k_0}$ whenever the left side of (11) vanishes. This is precisely the argument there for a square, applied to any number of factors. More explicitly the lift has order at least $3k_0$, is homogeneous in step weight, and contains a full block of $Y^{H-1}$ in each factor in each term. With $l-3k_0$ outside arrows it vanishes on the actual input; on a later shorter slice each power block vanishes. All lengths are retained formally. At the leading order the cap rule for the stationary triple is applied simultaneously on the disjoint triples, keeping the exposed vertices fixed. At the common boundaries the multiplication is full matrix multiplication. Hence a nonzero grouped contribution cannot contain a run forbidden by this relation. No projection to a particular coordinate is imposed in the moving argument.

With these extra relations included, take a stopping order. The argument of [A, §§3–4], [S, §4] still gives (2): the weaker relations remain available, the heights have the same numerical constraints, and the top crossing requires an actual length at least $H-2r$. For every $2r$-term interval in the statement we can therefore choose the corresponding crossing
```math
       [q+1-r,q+r],\qquad r+1\le q\le H-r-1 .
```
It gives a nonzero grouped walk with $a$ triple slots and two outside paths. It spends $r$ steps of each orientation. The outside paths consume at least one step of each orientation between them, so at least $a-2r+2$ slots are stationary. A stationary length $j$ satisfies $j\le d\le H-2$; absent contributions are excluded by the same power lift. Each maximal consecutive run at $j$ has length at most $\min(h_j,h_{H-j})$ by (11)–(12).

There are at most $r$ such runs at any **one** length $j$. Between two successive runs at that length within the list of triples, the path starts and ends at $j$ but uses a nonzero number of steps. It therefore uses at least one step of each orientation, and there are at most $r-1$ available of either orientation in the entire list. This proves (3).

Choose $M$ disjoint such intervals in the upper half. Their reflections lie in the lower half. The total number of independent socle vectors in (1) is at least $2MN$. Moreover
```math
                         \dim_k V\ge \sum_{j\ge2} j h_j .
```
Indeed the chosen socle representatives are linearly independent by the radical filtration. Take preimages under $x^{j-1}$; their chains are independent by applying the largest remaining power of $x$ to any relation and repeating. Pairing each index with its reflection gives the dimension bound (4). This proves the theorem.

The exact-pair alternative is about the **image of the endomorphism algebra on the radical square**. It does not assert that the full special algebra is a hypersurface, or that any pair of exact zero divisors lifts to a finite flat witness.
