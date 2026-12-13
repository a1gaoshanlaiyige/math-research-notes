# A deep jump in the image of a radical endomorphism

> **导读。** 在整数舍入的前半段，若一张有限平坦推前能达到较低的厚度，它的特殊纤维就不可能是标准分次代数，哪怕只有特殊纤维带分次、整个变形不保分次。更准确地说，必须有一个根基自同态，消去较浅的幂，却把更浅的输入送到很深的非零层；保持一个指定的首项后，换任何代表都避不开这一现象。证明要把同一次停步拆为两个真正的一阶变形，再用乘法结合律联结它们。研究稿，未经同行评议。

## 1. The obstruction

Let $p\ge4096$ be prime. Write
```math
 W=\lceil\sqrt{12p}\rceil,\qquad D=W-2,\qquad \Delta=W^2-12p.
```
Use the first Frobenius test on smooth commutative formal groups over a finite field: all pullbacks and one finite flat transfer on radical-valued points, the $D$-th powers of both radicals being zero. Invisibility means that the transfer puts no further condition on tangent maps. For formal Jacobians the operation is ordinary finite flat pushforward on relative $K_0$. The unrestricted least sufficient thickness is $D$ or $D+1$.

The inputs are:

* [A: *One radical summand must carry the whole obstruction*](one-radical-summand-and-the-short-transfer-obstruction.md), §§1, 3–4;
* [S: *Enlarging the switch*](enlarging-the-switch-a-socle-test-at-the-midpoint.md), §§2–4;
* [C: *Complementary socle degrees*](complementary-socle-degrees-for-a-short-transfer.md), §§2–4.

In each local geometric special fibre $B_0$, fix any decomposition of its radical into a direct sum of ideals. Distinct summands have zero product. A nonzero summand $V$ is **standard graded** if
```math
 V=\bigoplus_{a\ge1}V_a,\qquad V_aV_b\subseteq V_{a+b},
                  \qquad V^c=\bigoplus_{a\ge c}V_a.
```
The powers on the left are ordinary ideal powers. This condition involves only the algebra in the special fibre, not the base or the deformation.

**Theorem.** Assume $\Delta\le W-4$. If every local geometric special fibre is standard graded over its residue field, the transfer at $D$ is invisible. No restriction is placed on multiplicities of Jordan blocks, socle degrees or isolated socle vectors.

More precisely, if the transfer is not invisible, choose an active summand $V$ as in [A]. With $x\in V$ generic, put $d=\max\{a:V^a\ne0\}$. For some stopping height $H\ge d+2$ one has
```math
 p=(a+1)H-r,\qquad H+3(a+1)=W,\qquad
 12r=\Delta-(W-6(a+1))^2,\qquad H\ge6r+2.                    \tag{1}
```
There are integers
```math
               2\le t=H-d\le i\le2r,\qquad j=H-i\le d
```
and a nonzero vector
```math
                  \tau\in (S(V)\cap V^i)/(S(V)\cap V^{i+1}),
       \qquad S(V)=\operatorname{ann}_V(V),
```
with the following property. The set
```math
 \mathcal P_\tau=
 \{P\in\operatorname{End}_{B_0}(V):
       P(V^{i+1})=0,\quad P(x^i)\bmod V^{i+1}=\tau\}
```
is nonempty and **every** member satisfies
```math
                         P(V^t)\cap V^j\ne0 .                    \tag{2}
```
In particular $j-i\ge H-4r$. The depth jump in (2) cannot be removed by changing the endomorphism while preserving just the stated value. Even the extra fact that the chosen $x$ is generic will not be needed in the local calculation.

To deduce the graded assertion, take the entire nonzero radical as one summand. For any $P\in\mathcal P_\tau$, take its degree-preserving component $P_0$. This is again a module endomorphism: compare homogeneous parts in $P(uv)=uP(v)$. It kills $V^{i+1}$; since $P$ preserves all positive ideal powers, $P_0$ agrees with $P$ modulo $V^{i+1}$ on $V^i$. Thus $P_0\in\mathcal P_\tau$. But its image is concentrated in degrees at most $i<j$, contrary to (2). In particular we need neither a homogeneous witness nor a graded deformation.

## 2. The specific stationary product

We give the interface with the earlier stopping argument. Work in a split local component $A\to B$ with common residue field $k$, radicals $\mathfrak n,I$, and special fibre $B_0=B/\mathfrak nB$, of radical
```math
                 \mathfrak b=V\oplus V',\qquad S=\operatorname{ann}_{B_0}\mathfrak b .
```
The notation $x$ is reserved for the special element, and $\hat x\in I$ is its lift. By [A, §3] it can be taken in the indicated summand on reduction. As there, use the enlarged switch
```math
  m_{\hat x}=RT,\qquad R:F\to B,\qquad R(F)=I,\qquad Y=TR,\quad J=Y_0,
   \qquad \ker T_0=S,\qquad \ker J=R_0^{-1}S .                   \tag{3}
```
Here $F$ is free over $A$ and subscripts zero are reductions. Then $R_0J=xR_0$, the longest special chain has length $d$, and $T(I^{D-1})=0$. A chain goes from its bottom to its top; $q_{uv}$ is the matrix of jumps from length-$v$ tops to length-$u$ bottoms. Let
```math
                 Z_{uv}=(Y^{H-1})_{\text{top }u,\text{bottom }v}.
```
At order $l=D-H+1$, $\mathfrak n^{l-1}Z=0$. By [A, §4] and [S, §4] we have (1) and $a>2r-2$. Use the crossing at $q=H-r-1$ in [S, (4)]. At least one stationary triple is necessary, and its length $j$ belongs to $[H-2r,H-1]$. Since it occurs, $j\le d$; the complementary length $i=H-j$ too must occur. In particular $2\le t\le i\le 2r$ and $j>i$. The precise matrix condition, by [C, (9)] or [S, (8)], is that for some $m\in\mathfrak n^{l-3}$
```math
                            m Z_{ji} Z_{ij}\ne0 .                  \tag{4}
```
Indeed, in the alternate formula for the stationary cubic the sole summation index is $i$, and $q_{ji}$ may be replaced by $Z_{ji}$ because they agree modulo $\mathfrak n^2$ and $\mathfrak n^{l-1}Z=0$. The assertion (4) is for the **full product on multiplicity spaces**, not the nonvanishing of an individually chosen intermediate coordinate.

In fact the rest of the proof applies at any stationary triple with $j>H/2$ and $H\ge2+\max\{c:\mathfrak b^c\ne0\}$, independently of (1).

## 3. Taking two honest tangent directions

An entry $\alpha$ of $Z$ and a linear functional $\lambda:A\to k$ give the direction
```math
             \mu(b)=\lambda(m\alpha b),\qquad b\in\mathfrak n.
```
We allow $\alpha$ in the span of all entries. As in [S, §3], $\mu$ kills $\mathfrak n\cap I^2$, hence $\mathfrak n^2$. The base change to $k[\epsilon]/(\epsilon^2)$ by this direction is augmented, and $I^{H+1}$ maps to zero. For the latter, $I^{H+1}\subseteq\mathfrak n B$ and $m\alpha I^{H+1}=0$; for the former use $mbY^{H-1}=Tmb\,m_{\hat x}^{H-2}R=0$ for $b\in\mathfrak n\cap I^2$ by (3) and $l+H=D+1$.

Write $q^\mu$ for entrywise evaluation under $\mu$. There exist two such directions $\mu,\nu$ with
```math
                         q^\nu_{ji}q^\mu_{ij}\ne0 .                \tag{5}
```
To see this choose $\lambda$ nonzero on an entry of (4). On the $k$-span $E$ of the entries of $Z$, consider the symmetric form $(b,c)\mapsto\lambda(mbc)$. It is a sum of tensors in the tensor square of its row space, by passing to the quotient by its radical. Every element of the row space is the restriction of one of our directions. Apply this tensor expression to the two factors of (4) with the matrix summation intact. Some summand must give a nonzero matrix. Since $Z_{ji}\equiv q_{ji}$ and $Z_{ij}\equiv q_{ij}$ modulo $\mathfrak n^2$, this proves (5). In particular no assertion about arbitrary products of deformations over the dual numbers being simultaneously integrable is needed.

## 4. The intervening socle value

For $u\ge2$, let $\pi_u$ be the projection onto length-$u$ bottom coordinates, defined on $\mathfrak b$ by taking any preimage under $R_0$. The ambiguity is in $\ker J$, harmless at these lengths. Moreover $\pi_u$ kills $x\mathfrak b+S$, by (3). A vector $y\in\mathfrak b$ satisfying $x^{u-2}y\in S$ also has $\pi_u(y)=0$: all its preimages are killed by $J^{u-1}$.

Use a splitting of the augmented algebra in a direction $\mu$. If $s\in S\cap\mathfrak b^v$, $v\ge2$, choose a lift $s'\in I^v$. Products with radical vectors give an operator $P_s^\mu$ by
```math
                 s'\tilde w=\epsilon P_s^\mu(w),
                      \qquad w\in\mathfrak b .
```
Here $\tilde w$ is any radical-valued lift in the augmentation ideal. Such choices differ by a first-order radical vector, killed by $s$. The image of $I^2$ has no scalar coordinate, so $P_s^\mu$ maps into $\mathfrak b$. It is a $B_0$-endomorphism of $\mathfrak b$ by associativity, and
```math
                      P_s^\mu(\mathfrak b^{H+1-v})=0              \tag{6}
```
by lifting products and using the depth from §3. Changing the choice of lift of $s$ inside $I^2$ does not affect $\pi_u(P_s^\mu(x))$: the difference has form $\epsilon w'$, $w'\in\mathfrak b$.

We recall why this operator computes the jump. For a length-$v$ top $w$, $v\ge2$, reducing under $R_0$ to $s$, its chosen lift has $Rw\in I^2$ by the shift rule. In $RYw=\hat x Rw$ the evaluated first-order term on the left is the image under $R_0$ of the evaluated jump, since its reduction is zero already in $F_0$. On the right one obtains $P_s^\mu(x)$ modulo $x\mathfrak b+S$. This proves the rule
```math
                  q_{uv}^\mu w=\pi_u(P_s^\mu(x)),\qquad u,v\ge2 . \tag{7}
```
The top and bottom multiplicities of a given length are identified by the corresponding power of $J$. For a zero socle image one can choose the zero lift, so (7) includes kernel tops. Further, an input with image in $S\cap\mathfrak b^{H-u+1}$ contributes zero by (6): the output $y$ satisfies $x^{u-2}y\mathfrak b=0$. This last conclusion is for any such input, not only those of one chosen basis.

Choose a length-$j$ top combination with nonzero image in (5). Its special image $s$ belongs to $S(V)\cap V^j$, by (3) and $R_0\operatorname{im}J^{j-1}=x^{j-1}V$. Use $v=j$ in (6) and let $P_*$ be $P_s^\mu$ restricted to $V$ and projected back onto $V$. Thus
```math
          P_*(V^{i+1})=0,\qquad y=P_s^\mu(x),\quad
                   x^{i-1}y=P_*(x^i)\in S(V).                     \tag{8}
```
Indeed $i\ge2$, so external components disappear. The length-$i$ bottom result in (7), read as a top, has image in $S(V)$ equal to $P_*(x^i)$ modulo $V^{i+1}$. To see this apply $R_0J^{i-1}$ to a preimage of $y$. That preimage is killed by $J^i$ by (8). Shorter chains contribute zero, while longer ones can contribute only from non-bottom positions, whose images lie in $x\mathfrak b$ before the $i-1$ shifts.

The second jump in (5) therefore sees only $\tau=P_*(x^i)\bmod V^{i+1}$, and this class is nonzero by the vanishing after (7). This proves nonemptiness of $\mathcal P_\tau$. For **every** $P\in\mathcal P_\tau$, $P(x^i)$ is in $S(V)$, and if $D_1$ denotes the first-order multiplication correction in the direction $\nu$ then
```math
                    \pi_j\big(D_1(P(x^i),x)\big)\ne0 .             \tag{9}
```
In (9) take radical basis lifts from $I$, with the basis of $\mathfrak b^2$ lifted into $I^2$. This is permitted by the augmentation. Thus $D_1$ takes values in $\mathfrak b$ on radical entries, and gives the same projected value as (7).

## 5. The product calculation

Fix $P\in\mathcal P_\tau$ and write $z=P(x)$. Hence $zx^{i-1}=P(x^i)$, $zx^i=0$. Associativity on $z,x^{i-1},x$ gives
```math
     D_1(P(x^i),x)=D_1(z,x^i)+zD_1(x^{i-1},x)-xD_1(z,x^{i-1}).
                                                                    \tag{10}
```
The last term is killed by $\pi_j$. So is the middle term, since its product with $V^{j-1}$ is contained in $P(V^{j+1})=0$, and it belongs to $V$. By (9), the projection of the first term to $V$, say $y_1$, has $\pi_j(y_1)\ne0$. External components are killed by $x$, and $j\ge3$. It follows that $x^{j-2}y_1\notin S$, hence
```math
                              y_1V^{j-1}\ne0 .                     \tag{11}
```

We show that this nonzero space lies in $P(V^t)$. Write a product of $j-1$ factors as $w_1w_2$ with
```math
                     w_1\in V^{d-i},\qquad w_2\in V^{t-1}.
```
Both exponents are positive, since $d\ge j>i$ and $t=H-d\ge2$. The vector $u=x^i w_1$ belongs to $V^d\subseteq S(V)$. Associativity on $z,x^i,w_1$, using $zx^i=0$, gives
```math
         y_1 w_1 w_2=
             D_1(z,u)w_2+zD_1(x^i,w_1)w_2.                      \tag{12}
```
Let $Q:V\to V$ be the projection of $D_1(-,u)$ onto $V$. It is a $B_0$-module endomorphism by the same socle calculation as for (6), without needing its depth bound. The first term is
```math
                      Q(Px)w_2=P(Q(x)w_2)\in P(V^t).
```
For the equality use $Q(Px)w_2=(Px)Q(w_2)=P(xQ(w_2))$. This is where the nonempty second group of factors matters: we have not commuted two endomorphisms on a single tangent vector. The second term of (12) belongs to $P(V^{t+1})$, by moving $P$ out of $z=P(x)$ and using that the correction is radical-valued. Consequently
```math
                          0\ne y_1V^{j-1}\subseteq P(V^t)\cap V^j .
```
This proves (2) and the theorem.

For emphasis, the argument excludes a grading of the special algebra **without requiring any action of its grading torus on a family**. Conversely (2) is only a necessary condition. An endomorphism with a deep image, or even a pair of separate first-order deformations, does not construct a finite flat transfer.
