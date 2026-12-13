# Complementary socle degrees forced by a short transfer

> **导读。** 一个有限平坦推前能否在较短厚度读出第一个 Frobenius 层，不只受特殊纤维的切空间和零化理想维数限制。若它成功，零化理想必须分布在许多不同的幂次上；在更窄的取整区间里，这些幂次还必须成对互补。证明的关键是把三槽压缩写成真正从三阶开始的整幂差。这样连续两次压缩不必分开估计，可以在它们的公共重数空间上做一次矩阵乘法。研究稿，未经同行评议。

## 1. A numerical consequence

Let $p\ge625$ be prime and put
```math
    W=\lceil\sqrt{12p}\rceil,\qquad \Delta=W^2-12p,\qquad D=W-2 .
```
We consider the first-layer test over a finite field of characteristic $p$: in addition to all pullbacks on radical-valued points of smooth commutative formal groups, retain one finite flat transfer, imposing the condition that the $D$-th power of the radical vanishes on both algebras. A non-invisible transfer forces the residual Cartier operator to be respected. We use the reduction, terminology and cap calculation of

* [T: *Tangent and socle obstructions for one finite flat transfer*](tangent-and-socle-obstructions-for-one-transfer.md),
* [A: *A first-order obstruction to short Gorenstein transfers*](a-first-order-obstruction-to-short-gorenstein-transfers.md).

In particular, the unrestricted minimum is $D$ or $D+1$. Our restrictions are on the lower candidate. We do not assume a bound on the rank of the transfer.

**Theorem A.** Suppose $\Delta\le W-4$. A non-invisible transfer at $D$ must have a local geometric special fibre $B_0$ as follows. Write $\mathfrak b$ for its radical, $S=\operatorname{ann}_{B_0}\mathfrak b$ for its socle and set
```math
 \mathcal D=\{j\ge1:S\cap\mathfrak b^j\ne S\cap\mathfrak b^{j+1}\}.
```
For some positive integers $H,n,r$ with $H+3n=W,\ p=nH-r$, we have
```math
 \begin{split}
 |\mathcal D|&\ \ge K=\left\lceil\frac{H-2r-1}{2r}\right\rceil\ge3,\\
 \min\mathcal D&\ \le 2r,\qquad
 \max\mathcal D\ \ge H-2r .                                      \tag{1}
 \end{split}
```
In particular a level fibre, i.e. one whose whole socle is its last nonzero radical power, cannot serve. This excludes arbitrarily high socle dimensions.

If $2\Delta\le W+6$ then
```math
               |\mathcal D\cap(H-\mathcal D)|\ \ge K .             \tag{2}
```
In this smaller range choose $x_0\in\mathfrak b$ as in [T, §2]. Write
```math
       Q=\operatorname{End}_{B_0}(\mathfrak b),\qquad Qx_0=\{P(x_0):P\in Q\}.
```
Then the image of $Qx_0$ in $\mathfrak b/\mathfrak b^2$ has dimension at least $K$. In the range of (1) the same bound holds in $\mathfrak b/(x_0\mathfrak b+S)$.

For example, at $p=641,\ W=88,\ \Delta=52$, the choices in (1) are $(H,r)=(46,3),(43,4)$, as in [T]. Thus a single geometric special fibre must exhibit at least **five different socle degrees**, one at most 8 and one at least 35. The earlier socle-dimension estimate alone gave four, without any separation in degrees.

We give a more precise interval test in §5, also covering the other values of $\Delta$. The key extra information in (2) is not obtained by applying (1) twice: one needs two consecutive contractions at the **same** vertex.

## 2. The special fibre and its flags

We recall the switch in [T, §2], [A, §2]. After splitting, choosing a local component, and extending the residue field if needed, there is a local finite free map $A\to B$ with common residue field $k$, radicals $\mathfrak n,I$ and special fibre $B_0=B/\mathfrak nB$. The conclusions are unchanged by further extension of $k$. If $h$ is the least index with $\mathfrak b^h=0$, there is $x\in I$ with $x_0^{h-1}\ne0$ in the special fibre. There are maps $R:C\to B,\ T:B\to C$ of finite free $A$-modules with
```math
\begin{gathered}
   X=m_x=RT,\quad Y=TR,\quad R(C)=I,\quad T(I^{D-1})=0,\quad T_0(S)=0,\\
   \mathfrak n^{D-h+1}=0,\qquad
   \mathfrak n^uY^v=0\quad (u+v\ge D-1),
   \qquad
   \big(\operatorname{tr}(Y^p)-(\operatorname{tr}Y)^p\big)/p\ne0.       \tag{3}
\end{gathered}
```
The division is in the integral polynomial. The vanishing on $I^{D-1}$ is also immediate from $T_0(S)=0$ since $I^{D-1}\subset\operatorname{soc}(A)\otimes S$.

Let $J=Y_0$ on $C_0$. Its longest chain has length $h-1$. Take the Jordan basis of [T, §2], writing bottom for the first vector of each chain and top for its last. The tops at each length $j$ are chosen compatibly with the two subspaces of kernel tops and tops mapping into $S$, in that order. Call the latter beyond the former socle tops. Their lengths belong to
```math
   \mathcal S=\{j:S_j\ne S_{j+1}\},\qquad
   S_j=R_0(\ker J\cap\operatorname{im}J^{j-1})\cap S .
```
Keep the distinguished bottom $T_0(1)$ if desired. There is a refinement on choosing the other bottoms. Put
```math
       E_i=(R_0\ker J^i+\mathfrak b^2)/\mathfrak b^2,\quad
       \mathcal E=\{i\ge1:E_i\ne E_{i-1}\}.
```
At each length $i\ge2$, choose the images in $\mathfrak b/\mathfrak b^2$ of all its bottoms in a fixed complement to $E_{i-1}$ in $E_i$. This is possible by subtracting elements of $\ker J^{i-1}$, without affecting the chosen tops. For the distinguished length the complement can contain $x_0\bmod\mathfrak b^2$ by [T, §2].

Require further that any linear combination $v$ of length-$i$ bottoms, $i\ge2$, with zero tangent image lift to $\hat v$ with $R\hat v\in I^2$. In fact the map $C_0\to I/I^2$ is well defined since $R(\mathfrak n C)\subset I^2$. The kernel of $I/I^2\to\mathfrak b/\mathfrak b^2$ comes from $\mathfrak nB$, and is therefore covered by $\ker R_0$: use $R(C)=I$ to lift elements of $\mathfrak nB$. Subtract the requisite corrections in $\ker R_0$ linearly on the tangent kernel and extend to the full bottom space. This again leaves tops unchanged since $J\ker R_0=0$. The condition persists in the last-vector gauge, which preserves the special basis. As usual $Y$ shifts all non-tops and jumps from the length-$j$ tops to position $u$ in length $i$ by matrices $q_{ij,u}$ with entries in $\mathfrak n$, where $0\le u<\min(i,j)$.

Finally put
```math
  L=\mathfrak b/(x_0\mathfrak b+S),\qquad L_i=\operatorname{im}(R_0\ker J^i\to L).
```
Write $\mathcal A$ for the strict jumps of the intersections of $L_i$ with the image of $Qx_0$ in $L$, and $\mathcal A_{\rm tan}$ for the analogous jumps in $E_i$ with the tangent image of $Qx_0$. Since $R_0\operatorname{im}J=x_0\mathfrak b$ and $R_0^{-1}S\subset\ker J$, we have
```math
       C_0/(\operatorname{im}J+R_0^{-1}S)\simeq L .               \tag{4}
```
In particular the length-$i$ bottom coordinates for $i\ge2$ are well defined on $L$, and vanish on $L_{i-1}$.

## 3. Depth in an actual first-order deformation

At a stage of the moving argument take
```math
 \begin{gathered}
  3\le l\le D-h,\qquad H=D-l+1,\qquad m\in\mathfrak n^{l-3},\\
  Z_{jg}=(Y^{H-1})_{\text{top }j,\text{bottom }g}.
 \end{gathered}
```
We will use $H\ge h+1$, all entries of $Z$ in $\mathfrak n$, and $\mathfrak n^{l-1}Z=0$. As in [A, §2], for any $a\in\mathfrak n$,
```math
   maY^{H-1}(C)\subset\operatorname{soc}(A)\otimes
                              (\ker J\cap R_0^{-1}S).
```
We need two further observations. For **every** entry $\alpha$ of $Z$ and any linear functional $\lambda$ on $\operatorname{soc}(A)$, define
```math
                  \mu(a)=\lambda(ma\alpha).
```
This linear form on $\mathfrak n/\mathfrak n^2$ kills $\mathfrak n\cap I^2$, even in kernel-top rows. Indeed
```math
             maY^{H-1}=TmaX^{H-2}R=0
```
for these $a$, by (3) and $(l-3)+2+(H-2)+1=D-1$. Also, if $v$ is a length-$g$ bottom combination with $g\ge2$ and zero tangent image, then $maY^{H-1}\hat v=0$ for **all** $a\in\mathfrak n$: now use $(l-3)+1+(H-2)+2=D-1$ and the choice in §2.

By [A, §2], base change along $a\mapsto\epsilon\mu(a)$ on the radical gives an augmented algebra over $k[\epsilon]/\epsilon^2$; choose the linear splitting there, with radical basis lifting into $I$. For $s\in S$, the first-order multiplication term $P_s(v)$ in $s\cdot v$ for $v\in\mathfrak b$ defines $P_s\in Q$. Indeed first-order products of radical vectors have no scalar part, so associativity gives $P_s(vw)=P_s(v)w$.

Take a combination of top vectors of length $j\ge2$, with special image $s\in S$ under $R_0$. As in [A, §3], the length-$i$ bottom component of its outgoing jump under $\mu$, for $i\ge2$, is the corresponding component in (4) of $P_s(x_0)$. In brief, for the top lift $w$ one has $Rw\in I^2$; hence its image in the deformation is $s+\epsilon c$ with $c\in\mathfrak b$. In $RYw=xRw$ the first-order term is $P_s(x_0)$ modulo $x_0\mathfrak b+S$. It is also $R_0$ of the evaluated jump since $J\bar w=0$. In particular a kernel top contributes zero.

Suppose $s\in S\cap\mathfrak b^d$, $d\ge j$. We claim that this class of $P_s(x_0)$ belongs to
```math
                         L_{H-d}.                                 \tag{5}
```
More precisely it has a representative $y\in\mathfrak b$ with $x_0^{H-d-1}y\in S$. Lift $s$ to $s'\in I^d$; its image after base change again has first-order coefficient in $\mathfrak b$ as $d\ge2$. The image of $xs'$ is $\epsilon y$, with $y$ representing the claimed class. But $I^{H+1}$ maps to zero: it lies in $\mathfrak nB$, and $m\alpha I^{H+1}=0$ since $(l-2)+(H+1)=D$. In a free basis this kills every coefficient under $\mu$. Thus $y\mathfrak b^{H-d}=0$. For any $v$ mapping to $y$ we have $J^{H-d}v=T_0(x_0^{H-d-1}y)=0$, proving (5).

For future use, if $H-d=i$, the length-$i$ bottom component just found has its corresponding top in $R_0^{-1}S$. Indeed $J^{i-1}v\in\ker J\cap R_0^{-1}S$; its length-$i$ part remains there by the adapted basis. That part is exactly the top corresponding to the indicated bottom component. The other top components can have lengths greater than $i$ and need not be individually zero.

## 4. A cubic matrix and a square of it

For $2\le i\le g<H$ use the following full matrix, not just its leading polynomial:
```math
   U_{ig}=\sum_{j\ge H-g}q_{ij,0}Z_{jg}-
             (Y^H)_{\text{bottom }i,\text{bottom }g}
         =-\sum_{j<H-g}q_{ij,0}Z_{jg}.                            \tag{6}
```
The equality holds because a bottom can be reached only by a final jump. In the rightmost sum $Z_{jg}$ has no constant or linear term. Thus $U_{ig}$ is of order at least **three**, also formally in the jump variables. With $m$ as in §3,
```math
                    m U_{ig}=\sum_{H-g\le j\le H-i}
                                  m q_{ij,0} Z_{jg}.              \tag{7}
```
Indeed $mY^H$ lands in $\operatorname{soc}(A)\otimes\ker J$, which has no length-$i$ bottom. For $j>H-i$ the letter $q_{ij,0}$ is the linear part of a block of $Y^H$: start at the length-$j$ bottom and end in length $i$ at position $H-j$. This statement, with the last-vector range understood, follows by counting a single jump. Higher terms disappear by $m\mathfrak n^2Z=0$; the full block disappears by $m\mathfrak n Y^H=0$.


If $m U_{ig}\ne0$, then $i,g\le h-1$ and there are indices
```math
  g\in\mathcal E,\qquad j\in\mathcal S,\qquad d\in\mathcal D,\qquad
  t\in\mathcal A,\qquad
            i\le t\le H-d\le H-j\le g .                          \tag{8}
```
In fact $mU_{ig}$ is supported on tangent input columns as in §3. Choose a nonzero contribution to (7). We have $j\ge H-g\ge2$. An intermediate row that is neither a kernel nor a socle top is zero after multiplication by $mq_{ij,0}$. For a kernel top the contribution vanishes as well, by §3 applied with the corresponding entry of $Z_{jg}$ and testing the socle by all $\lambda$. So we are at a socle top $s\ne0$; take its largest depth $d$. The length-$i$ projection of $P_s(x_0)$ for the resulting $\mu$ is nonzero, so (5) and (4) give (8) by taking its first filtration index in $L$.

Now specialize to $g=i$, writing $U_i=U_{ii}$, $j=H-i$. In addition to (8) we have
```math
           mU_i=m Z_{ij} Z_{ji},\qquad
           mU_i\ne0\ \Longrightarrow\ j\in\mathcal E .           \tag{9}
```
Indeed a one-jump count gives $Z_{ij}\equiv q_{ij,0}\bmod\mathfrak n^2$; use the annihilator of the other factor. Using it in reverse order also gives $mU_i=mZ_{ij} q_{ji,0}$. If $j\notin\mathcal E$, all its bottom columns are tangent-zero, so this last product vanishes. Empty blocks cause no exception.

The genuinely new condition is
```math
 \begin{split}
 l\ge6,\quad \mathfrak n^{l-6}U_i^2\ne0\quad\Longrightarrow\quad
        i\in\mathcal D\cap\mathcal A_{\rm tan},\qquad
        H-i\in\mathcal D\cap\mathcal S\cap\mathcal E .            \tag{10}
 \end{split}
```
To see this, let $V_i$ be the multiplicity space of length $i$, and $P\subset V_i$ the subspace of bottoms whose corresponding tops map into $S$. Write $N\subset V_i$ for the tangent kernel. Every $m U_i$ is socle-valued by (7), kills $N$, and takes values in $P$ in the sense of tensoring with $\operatorname{soc}(A)$: (8) here forces $t=i,\ d=j$, so use the last paragraph of §3, entrywise after testing with $\lambda$.

If $i\notin\mathcal D$, all tops corresponding to $P$ map into $S\cap\mathfrak b^{i+1}$, as they already have depth at least $i$. Then every $m U_i$ kills $P$. Indeed use $m Z_{ij} q_{ji,0}$, applying §3 with the left factor. A kernel top gives zero, and a top of depth at least $i+1$ cannot jump to a length-$j$ bottom since $H-(i+1)<j$.

If $i\notin\mathcal A_{\rm tan}$, then every $m U_i$ has image in $N$. In fact in §3 the representative $y$ has preimage in $\ker J^i$; its tangent class differs from the length-$i$ bottom projection only by $E_{i-1}$, since non-bottom images are in $\mathfrak b^2$. Even changing $y$ by the socle changes the tangent class only by $E_1$. Thus a nonzero tangent projection, taken in the chosen complement, would exhibit a strict jump for $Qx_0$ at $i$.

In each missing-index case there is consequently a **fixed** $k$-subspace $P'$ containing the images and killed on the inputs, simultaneously for all $m U_i$. Insert a constant projection onto $P'$ and its complementary projection between the two factors of $U_i^2$. In the first term apply the kernel condition on the left, in the second the image condition on the right, using that the opposite factor lies in $\mathfrak n^3$. With $\mathfrak n^{l-6}$ outside this supplies exactly the needed $\mathfrak n^{l-3}$. This proves (10), with (8)–(9) for the other assertions. The projections are used only to prove vanishing of the **whole square**; no projection will be inserted in the formal trace calculation.

## 5. From full matrices to intervals

We spell out where these constraints enter the moving argument. Use all formal lengths $1,\ldots,H-1$, including absent ones, at each order $l$. An arrow $q_{ij,u}$ has step $b=i-u$, with $v=H-j-b$. Use the same power lifts for forbidden, zero-$v$, and quadratic relations as in [A, §4]. In addition, impose the leading cubic of (6) with $l-3$ outside letters whenever $\mathfrak n^{l-3}U_{ig}=0$. Impose the degree-six part of $U_i^2$ with $l-6$ outside letters whenever $l\ge6$ and $\mathfrak n^{l-6}U_i^2=0$. These are valid formal path corrections: the lifts (6) and their squares are homogeneous in step weight, evaluate to zero with their outside factors, and **every term of each full correction contains a block of $Y^{H-1}$**, so vanishes on each later shorter truncation. The leading lifts involve no choices of individual multiplicity indices. An empty actual block gives the same permission to impose the indicated formal relation, not permission to drop arbitrary words through a missing length.

For clarity, the cubic on $v\ge1$, up to sign, is exactly [A, (8)]. For three arrows with vertices $i,j,k,g$ and steps $b,c,d'$, its terms are
```math
               b=i,\qquad j<H-g,\qquad b+c+d'=H+i-g .          \tag{11}
```
Indeed the last jump lands at the length-$i$ bottom, and the other two reach the length-$j$ top in $H-1$ steps. For the square the leading term uses this same rule on two consecutive triples at the same $i=g$, summing the intermediate multiplicity. All corrections with forbidden or zero-$v$ letters can be handled by the ordinary full power lifts.

As in [A, §§5–6], elimination must stop, and at the stopping order
```math
 H+l=W-1,\quad p=aH+b_0,\quad 0<b_0<H,\qquad
             l=3a+1+[2b_0>H].                                  \tag{12}
```
In both cases $H\ge12,\ l\ge3$. For the dual closed-string tensor at that order use the modified cap [A, (12)]. Its use is unchanged: the preceding corrections still vanish in the full slice, and the proof moving the free path to the left uses only adjacent kernels. A triple has output counts
```math
                U=H+i-g-b-c-d',\qquad V=H-b-c-d'.
```
Here $U,V$ count decreasing and increasing steps respectively; these scalar counts are distinct from the matrices $U_{ig}$. With $U=0,\ i\ge2$, one has $V=g-i\ge0$; in evaluation the coefficient can be replaced by (11) by [A, (13)] and its adjacent-pair argument. This applies simultaneously on disjoint triples with the same outside data. In particular two consecutive identity outputs at $i\ge2$ use the **square** above. A contribution is grouped by exposed vertices and output counts, never by interior factorizations within a triple. Consequently a nonzero grouped evaluation forces (8) on a zero-first-count output, (8)–(9) on an identity output, and (10) on two consecutive identities.

Here is the resulting **interval test**.

* If $l=3a+2$, let $n=a+1,\ r=H-b_0$. For every $r+1\le q\le H-r-1$, in
```math
                         [q+1-r,q+r]                              \tag{13}
```
there are $i,g$ satisfying (8), with $g-i\le\lfloor(r-1)/(a+1-r)\rfloor$. If $a>2r-2$, one can take $g=i$ with (9); if $a>4r-3$, one also gets (10).
* If $l=3a+1$, in $[b_0,H-b_0]$ there is $i=g$ with (8)–(9). If $a>2(H-2b_0)-1$, one also gets (10).

For the first assertion, [A, §6] gives $r\le a$, and the nonzero flow across the last outside slot applies to every edge in (13), by [T, §5]. A walk crossing it has all exposed vertices in that interval and therefore above 1. It spends $r$ steps of each orientation. The first outside path uses at least one first step, the last uses at least one second step. Among the $a$ triples at least $a+1-r$ have zero first count. Their total second count is at most $r-1$, proving the stated aperture. At most $2r-2$ triples are non-identities; if no identities were consecutive there could be at most $4r-3$ triples altogether. This proves the extra assertions without wrapping the list around either outside slot.

For the second, [A, §6] gives a nonzero capped path between complementary vertices, of length $w=H-2b_0\le a$, with all vertices in the stated interval above 1. The one outside path consumes at least one step, so at most $w-1$ non-identities are possible, proving both assertions.

## 6. Counting and the level case

In the two-outside-slot case $l=3a+2$, each interval (13) contains a member of every one of
```math
                 \mathcal E,\quad\mathcal A,\quad
                   H-\mathcal D,\quad H-\mathcal S.
```
Each index covers at most $2r$ of the $H-2r-1$ edges. At $q=H-r-1$ we have $H-2r\le i\le H-d\le g\le h-1$; this gives both extreme bounds in (1) since $\max\mathcal D=h-1$. If $a>4r-3$, each interval also meets $\mathcal A_{\rm tan}$ and $\mathcal D\cap(H-\mathcal D)$.

When $\Delta\le W-4$, the one-outside-slot case of (12) cannot occur, by [T, §5]. There $z=W-6n$ satisfies $12r=\Delta-z^2,\ H=(W+z)/2,\ H\ge6r+2$, so $K\ge3$. If $2\Delta\le W+6$, then
```math
                  6(n-4r)=W-2\Delta+2z^2-z\ge-6 ,
```
so $a=n-1>4r-3$. This proves Theorem A.

There is some information also for level fibres beyond the first range. Suppose
```math
                             2\Delta\le3W-2.
```
If the chosen fibre is level, the two-outside-slot case is impossible: (1)'s two extreme bounds would imply $H\le4r$, whereas $6(H-4r)=3W-2\Delta+3z+2z^2>0$. In the remaining case write $z'=H-3a-3/2$ and $w=H-2b_0$. Necessarily
```math
      H/2\le h-1\le H-b_0,
      \qquad\text{and if }a\ge2w,\quad H=2(h-1).
```
Indeed the identity forces $j=H-i\in\mathcal D,\ i\le h-1$, and the pair forces $i\in\mathcal D$ as well. For instance $a\ge2w$ is automatic if $2\Delta\le3W-8$, since
```math
  6(a-2w)=3W-2\Delta-4-z'+2(z')^2\ge0
```
by $W=6a+7/2+z'$ and $6w=\Delta-W+1/4-(z')^2$. These are necessary resonances, not constructions of transfers at them.
