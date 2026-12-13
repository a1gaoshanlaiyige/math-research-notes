# Two flags kill the four-step flow

> **导读。** 最短候选厚度只剩四步可走时，停止并非靠增大 Jordan 块的重数就能实现。若特殊纤维没有孤立方向，则无论重数多大，这一层的流恒为零。关键是保留那些顶端映到零的链，把链底和链顶分别做成两个方向相反的滤过。停步的幂夹住一次偏移后，偏移造成的误差随之消失。这个结论用于真正的有限平坦推前；任意矩阵没有这里需要的两种滤过。研究稿，未经同行评议。

## 1. The obstruction

Take the first Frobenius recognition problem for smooth commutative formal groups over a finite field of prime characteristic $p$. Keep all pullbacks and one finite flat transfer between rings with radicals of $D$-th power zero. Invisibility means that the transfer gives no further condition on tangent maps. In the formal Jacobian case the operation is ordinary finite flat pushforward on relative $K_0$. Put
```math
 p\ge4096,\qquad W=\lceil\sqrt{12p}\rceil,\quad D=W-2,
               \quad \Delta=W^2-12p\le W-4 .
```
The threshold without restrictions on rank lies in $\{D,D+1\}$.

We use the following previous calculations.

* [R: Long stationary runs or an exact pair of zero divisors](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §§1–6.
* [C: A necessary resonance for the shortest level transfer](a-necessary-resonance-for-the-shortest-level-transfer.md), §§2 and 4, which give the two depths and the path conventions before using the level assumption.
* [P: Opposite parity at the four-step transfer cut](opposite-parity-at-the-four-step-transfer-cut.md), especially §5.
* [T: A product of two powers kills the stationary scalar](a-product-of-two-powers-kills-the-stationary-scalar.md), §1.
* [J: Enlarging the switch](enlarging-the-switch-a-socle-test-at-the-midpoint.md), §§2–3.

If the transfer is non-invisible, the order argument of [R] stops with an active indecomposable ideal $V$ of a geometric local special radical $\mathfrak b=V\oplus V'$, and
```math
 \begin{gathered}
 p=(a+1)H-r,\quad W=H+3(a+1),\quad
       12r=\Delta-(W-6(a+1))^2,\quad 2\le H-d\le2r,\\
 d=\max\{i:V^i\ne0\},\qquad H>90,\qquad l=3a+2,\quad l+H=D+1 .
 \end{gathered}                                                     \tag{1}
```
Here $l$ denotes the stopping order. As in [P] this includes the leading relations with valid lifts specified below. An isolated direction is a vector of $S=\operatorname{ann}_{\mathfrak b}\mathfrak b$ outside $\mathfrak b^2$.

**Theorem.** If $r=2$ in (1), then necessarily $d=H-2$ and this same geometric component has an isolated direction. More precisely, either some repeated-slot evaluation has nonzero stationary scalar, or some product of $\lfloor(a-3)/2\rfloor$ such evaluations acts nontrivially on $C_d=x^{d-1}V$, the nonzero subspace of $V^d$ containing $x^d$ for the generic witness $x\in V$.

In particular, if $\Delta<36$ and no geometric component has an isolated direction, the transfer at $D$ is invisible, without any bound on rank. Indeed $r\ge1$ by (1), and $r=1$ is impossible already by the unique adjacent factorization in [P, §5]: both outer letters would have counts $(0,1)$, all triples stationary, and the flow on a central edge would be zero. Neither assertion rules out the boundary case with isolated directions.

## 2. The two flags, including the kernel tops

We recall precisely the linear algebra on the actual multiplicity spaces. Work with the split local finite free map $A\to B$, radicals $\mathfrak n,I$, and algebraically closed residue field $k$. Write $B_0=B/\mathfrak nB$, with radical $\mathfrak b$. Let $\hat x\in I$ reduce to generic $x\in V$, so $x^d\ne0$. Put $Q=\operatorname{End}_{B_0}(V)$, a local algebra, $S_V=V\cap S$. In the enlarged switch
```math
  m_{\hat x}=\mathcal R T,\quad Y=T\mathcal R,\quad J=Y_0,\qquad
  \mathcal R_0:F_0\twoheadrightarrow\mathfrak b,\qquad
  \ker T_0=S,\quad \ker J=\mathcal R_0^{-1}S
```
we have $\mathcal R_0J=x\mathcal R_0$ and $JT_0=T_0x$. Use the last-vector gauge: a chain shifts up from position zero, and the jump from a length-$j$ top to position $u$ of length $i$ is a matrix $q_{ij,u}$ over $\mathfrak n$, $0\le u<\min(i,j)$. Its counts are $(u,H-i-j+u)$. Write $q_{ij}=q_{ij,0}$.

For clarity, the two filtered spaces on the active part are
```math
 \begin{split}
 \mathcal M&=V/(xV+S_V),&
 \mathcal M_{\le j}&=\operatorname{im}\{v:x^{j-1}v\in S_V\},\\
 \mathcal N&=\ker(x:V/S_V\to V/S_V),&
 \mathcal N_{\ge j}&=\mathcal N\cap\operatorname{im}
                       (x^{j-2}:V/S_V\to V/S_V)\quad(j\ge2).
 \end{split}                                                       \tag{2}
```
The grades at $j$ identify by $v\mapsto x^{j-2}v\bmod S_V$. Both are the actual multiplicity space $M_j$ for $j\ge3$. Indeed $T_0$ identifies $\mathfrak b/S$ with $\operatorname{im}J$. Removing the bottom of every chain gives the ordinary Jordan chains on this space, with the same lengths minus one. The summand from $V'$ has length one there. This proves both assertions, including equivariance of the graded identifications under $Q$. The map from a top to its image under $\mathcal R_0$ is multiplication by $x$ on $\mathcal N$. It need not be injective: replacing $\mathcal N$ by $xV\cap S_V$ would lose precisely the kernel tops.

For $r=2$ write $H=2q+1$, possible since $p+2=(a+1)H$ is odd. We will only need lengths $q-1,q,q+1$, all between 3 and $H-5$. Choose the splittings on (2) given by the actual bottoms and tops, so both induced graded bases match. On two consecutive grades, lower length first, any $P\in Q$ acts by
```math
             P_{\mathcal M}=\begin{pmatrix}L_-&X\\0&L_+\end{pmatrix},
       \qquad P_{\mathcal N}=\begin{pmatrix}L_-&0\\Y_*&L_+\end{pmatrix}.
                                                                    \tag{3}
```
Here $L_j$ means the action on $M_j$. The two off-diagonal entries need not agree.

## 3. Jumps as filtered maps

Write
```math
  Z_{ij}=(Y^{H-1})_{\mathrm{top}\ i,\mathrm{bottom}\ j},\quad
  U_{ig}=-\sum_{j<H-g} q_{ij} Z_{jg},\quad
  V_{ig}=-\sum_{j<H-i} Z_{ij} q_{jg},\qquad U_i=U_{ii}.
```
These last two families have order at least three. In type I evaluate jumps by a direction $\mu:\mathfrak n\to k$ in [R, §2], and in type II by $\delta$ in [C, §2] supplied by a stationary $U_i,\ i\ge2$. Thus a type I direction is spanned by $b\mapsto\lambda(m\alpha b)$ with $m\in\mathfrak n^{l-3}$, $\alpha$ an entry of $Z$; for type II use $m\in\mathfrak n^{l-4}$, $\alpha$ an entry of $U_i$. Here $\lambda:A\to k$ is linear. In both cases the deformation over $k[\epsilon]/\epsilon^2$ is augmented. Respectively $I^{H+1}$ and $I^H$ vanish in it. We write $\epsilon^{-1}$ for extraction of the coefficient of $\epsilon$ in expressions of zero special value.

For a type II direction abbreviate the following evaluated matrices:
```math
 \begin{array}{ll}
 E_{ij}=q^\delta_{ij}       & (i+j=H-1),\\
 A_{ij}=q^\delta_{ij}       & (i+j=H-2),\\
 B_{ij}=q^\delta_{ij,1}     & (i+j=H).
 \end{array}                                                      \tag{4}
```
The letters $A,B$ with matrix indices or in matrix products will not refer to the rings. For any neighboring pair of lengths $m,n=m+1$ and the opposite pair $m'=H-n-1,\ n'=H-n$, all in the central range just specified, the matrices
```math
       D_\delta=\begin{pmatrix}A_{mm'}&E_{mn'}\\ E_{nm'}&0\end{pmatrix},
       \qquad
       C_\delta=\begin{pmatrix}0&E_{mn'}\\ E_{nm'}&B_{nn'}\end{pmatrix}
                                                                    \tag{5}
```
intertwine the actions of $Q$, respectively from the opposite $\mathcal N$ to $\mathcal M$ and from the opposite $\mathcal M$ to $\mathcal N$. The assertion is also used with the two pairs exchanged.

Here is the verification for $D_\delta$. For $w\bmod S_V$ in the top flag let $s=xw\in S_V$. Send it to the class in $\mathcal M$ of the active projection of
$\epsilon^{-1}\tilde s\tilde x$, with a lift of $s$ in $I^2$ and a radical lift of $x$ in the augmentation ideal. A change of the former lift adds only an element of $x\mathfrak b$; a change of the latter by a first-order scalar would only add a socle vector. This is the evaluated bottom jump by [J, §3]. The depth rule there, with type II as in [C], sends level $j$ to level at most $H-1-j$. It gives the first matrix in (5).

For equivariance, let $P_s^\delta$ denote the endomorphism of $V$ obtained by multiplying radical lifts by $\tilde s$, dividing by $\epsilon$, and projecting to $V$; associativity gives $B_0$-linearity. Lift $Ps$ as $\widetilde{Px}\tilde w$ and $s$ as $\tilde x\tilde w$. Thus the value for $Ps$ is $P_s^\delta(Px)$ on the quotient. It equals $P P_s^\delta(x)$ there: the commutator of two members of $Q$ vanishes on $V^2$ and sends $V$ into $S_V$.

For $C_\delta$ take first the expression
```math
           \epsilon^{-1}\hat x^{H-3}\tilde v \pmod S                 \tag{6}
```
for a bottom $v$ of level $j$ in the central range. Use its actual lift under $\mathcal R$. If $b$ is the full evaluated jump from that chain, the expression is $x^{H-3-j}\mathcal R_0 b\bmod S$. After $T_0$ it is $J^{H-2-j} b$, which is a sum of tops because its image under $\mathcal R_0$ lies in $S$ by the type II bound on $I^H$. It lies at level at least $H-1-j$ in the top flag. Terms at length $i$ reaching the top use exactly $u=i+j+1-H$. This gives the second matrix of (5).

For the same formula on arbitrary representatives, a change of lift adds a multiple of $x^{H-3}\mathfrak b$ or $x^{H-3}$, and a special external contribution is in $x^{H-4}\mathfrak b$ after first extracting the coefficient of its product with $\hat x$. These changes, when in the kernel modulo $S$, are of level at least $H-2$, beyond the two grades being read. A representative in $xV+S_V$ gives zero there as well: for $xv'$ use the lift $\hat x\tilde v'$, whose product in (6) gives a socle coefficient by $I^H=0$; for $S_V$ first extract its product with $\hat x$. Lower levels miss the two grades by the bound just proved. Finally $x^{H-4}v=0$. Replacing $x(Pv)$ by $(Px)v$ inside (6) incurs only $x^{H-4}\mathfrak b$, using augmented lifts of $Pv,v,Px$. After this replacement the expression is $P$ applied to the active part of (6), as follows by extracting $\hat x^{H-4}\tilde v$ first. This proves equivariance. In particular each $E$ in (5) intertwines the indicated single grades.

## 4. How many stationary factors erase a first offset?

A repeated-slot evaluation is the tuple of matrices obtained by applying $\lambda(m\,\cdot)$ entrywise to all $U_i$, with
```math
        m=m_0\beta,\qquad m_0\in\mathfrak n^{l-6},\qquad
        \beta\text{ an entry of a stationary }U_j,\ j\ge2 .        \tag{7}
```
Allow their linear span. On the central grades, and on $C_d$ via the degree-$d$ socle quotient, these are actions of a single $P\in Q$ by [R, (9)–(10)]. More explicitly, on the central grades the tuple is a sum of products of two complementary jumps
```math
            W_{ij}^{\mu}=q^\mu_{ij},\qquad i+j=H,                  \tag{8}
```
in type I directions. We use the scalar of $P$ in $Q/\operatorname{rad}Q=k$; it is unambiguous by the nonzero space $C_d$.

Suppose all these scalars vanish. If $d=H-2$, suppose also that every product of $b$ such evaluations kills $C_d$. Set $b=0$ when $d<H-2$, with no additional hypothesis. Write $k_0=b+1$. For a fixed repeated-slot tuple $L$ we claim
```math
             L_i^{k_0}E_{ij}=E_{ij}L_j^{k_0}=0.                  \tag{9}
```
By (5) it suffices to prove one equality. Put $P$ for a lift of $L$ and $P_0=P^b$. We will show that $W^\mu_{j+1,i}P_0 E_{ij}=0$ for $i=H-1-j$, reading $P_0$ on $M_i$. The additional grade $j+1$, if needed, still lies strictly between 2 and $H-4$; the single-grade calculation of [R] applies.

For input $v$ of level $j$, the image under $\mathcal R_0$ of the top representing $P_0 E_{ij}[v]$, modulo $S\cap x^i\mathfrak b$, is
```math
             s=P_0\big(\epsilon^{-1}\hat x^{H-2}\tilde v\big).
```
This follows by multiplying (6) by $x$, using the active projection; higher top levels do not affect (8). In either case below we can write
```math
                        s=zv,\qquad z\in V,\qquad z V^2=0 .       \tag{10}
```
If $d<H-2$, use the active part of $z=\epsilon^{-1}\hat x^{H-2}$. For $d=H-2$, first note that $x^{d-1}P_0x=P_0x^d=0$ and $x^{d-1}v=0$. For $u=v,P_0x$ let $z_u$ be the active coefficient of $\hat x^{d-1}\tilde u$. Then
```math
            P_0(x z_v)=z_v(P_0x)=z_{P_0x}v
```
by computing the coefficient of $\hat x^{d-1}\tilde v\,\widetilde{P_0x}$ in two ways. Use $z=z_{P_0x}$. Both constructions have $z V^2=0$ by $I^H=0$ in type II.

Now change to type I, lifting $s$ as $\tilde z\tilde v\in I^2$. The next jump is represented by the active part $y$ of $\epsilon^{-1}\tilde z\tilde v\tilde x$. We have $x^{j-1}y\in S_V$: first extract the coefficient of $\tilde x^j\tilde v$, which has zero special product and radical coefficient, and use (10). Thus $y$ is already at level at most $j$, not $j+1$. This proves the claim and (9). The use of $S_V$ here is essential; annihilation by $x^j$ alone would not suffice.

We explain why the hypotheses hold in the cases asserted in §1.

* If $d<H-2$, [P] excludes an invertible pair of [R, (8)] at this $r$; hence all repeated-slot scalars vanish. There is no condition on isolated directions here.
* If $d=H-2$ and $S\subseteq\mathfrak b^2$, the scalars vanish by [T]. Moreover $b=2$ suffices. Indeed the last paragraph of [R, §4] gives the image bound on $C_d$ independently of the hypothesized invertibility there. In the short expression $U_d=-q_{d1}Z_{1d}$, the second factor has order at least two. The corresponding first-order directions kill $I^H$; all genuine length-one tops have lifts in $I^2$ and give zero at a length-$d$ bottom by the stronger rule of [J, (9)]. A kernel top can contribute only the distinguished bottom $T_0(1)$ modulo non-bottom positions. Its image in $C_d$ is $x^d$. Thus every evaluation has image in the **same** line $kx^d$; being nilpotent, it kills that line.

We proceed more generally with (9) and nilpotent $L_i$, assuming $a\ge2k_0+1$. This holds in both bullets by (1). The second bullet does not assume the multiplicity at $d$ is one.

## 5. Two adjacent equations and a trace calculation

Use the two pairs
```math
                     (m,n)=(q-1,q),\qquad(m',n')=(q,q+1).
```
A prime on a matrix will interchange pairs, and the indices of an unprimed block always refer to rows in the first pair. Products of blocks use matrix order. In the following two equations the first and second jump are evaluated on a tensor of two type II directions, in that order:
```math
          A_{mm'} E'_{m'n}+E_{mn'} B'_{n'n}=0,\qquad
          E_{nm'} A'_{m'm}+B_{nn'} E'_{n'm}=0.                    \tag{11}
```
Use also the two equations with primes exchanged. These are **not** assertions for arbitrary two directions. We need them on a certain subspace of tensors, as follows.

Apply a linear functional on $A$ to products of $a$ actual cubic entries and two jump entries. For the cubics allow stationary slots and at most one $U_{mn}$ or $V_{nm}$, or their counterparts for the other pair. Each remaining stationary slot takes values in the tuple space of (7) after the other entries are fixed, since there is another stationary slot. The two jump slots jointly take values in the tensor square of the space of type II evaluations: fix the other variables in each slot separately and use [C, §2]. We include all needed jump indices as simultaneous coordinates of each evaluation.

For the actual jumps, after multiplication by the $a$ cubic entries, (11) and its two counterparts hold. To see this, take the entries of $Y^H$ from bottom $n$ to position 1 at $m$, and from bottom $m$ to position 2 at $n$. These vanish against $\mathfrak n^{l-2}$. Neither has a linear term, since $m+n\le H$; the same holds for the opposite pair since $m'+n'=H$. Terms of order three and above vanish because a stationary entry times $\mathfrak n^{l-3}$ lies in $\operatorname{soc}A$ by [C, (4)]. For the quadratic terms only jumps of second count at least one survive, by the type II bound (or by the linear terms of $Y^H,Y^{H-1}$ with the remaining factors). In the first equation the two total counts in the twisted product are $1,2$; in the second they are $2,1$. The two factorizations in each are exactly those displayed. Equivalently in a quadratic term with intermediate length $s$ and jump positions $u,u'$ the target position from a bottom of length $j$ is $H-j-s+u+u'$; the four indicated possibilities meet the ordinary chain bounds.

Consequently the *pair* of jump slots belongs to the common kernel (11) including the exchanged equations, as a tensor factor separate from the stationary tuples and any single extra cubic slot. This is elementary linear algebra: extend a basis of each required subspace to a basis of its ambient space. Symmetry in the stationary slots now allows us to use equal tuples $L$ in them: the symmetric tensors are spanned by pure powers, since $a<p$. Thus we may prove vanishing after this replacement, keeping the two jump slots paired and satisfying (11). Write sums over their tensor decomposition implicitly below.

**Trace lemma.** In this situation
```math
      \operatorname{tr}(L_m^a A_{mm'} A'_{m'm})=0,\qquad
      \operatorname{tr}(L_n^a B_{nn'} B'_{n'n})=0.                 \tag{12}
```

For the first identity abbreviate $L=L_m,\ L'=L_{m'}$ and suppress the indices of $A,A'$. By (3)–(5) the error $L A-A L'$ is
```math
                         E_{mn'}Y'_* - X E_{nm'} .                \tag{13}
```
Here the off-diagonal blocks $X,Y'_*$ depend on the common lift in $Q$, not on the jump directions. In
```math
                  T_c=\operatorname{tr}(L^{a-c}A(L')^c A')
```
we have $T_c=T_{c+1}$ for $0\le c<k_0$. Indeed the first term of (13) meets $L^{a-c-1}$ and vanishes by (9). In the second, move $(L')^c$ across $E_{nm'}$ by equivariance. Replace $E_{nm'} A'$ by $-B_{nn'}E'_{n'm}$ using (11). Cyclically the new $E'$ now meets $L^{a-c-1}$ and vanishes too.

Finally $L^{k_0} A$ intertwines $L',L$ as a map
$\operatorname{im}(L')^{k_0}\to\operatorname{im} L^{k_0}$, by (13) and (9) on both sides. The analogous assertion holds for $(L')^{k_0} A'$. Thus $T_{k_0}$ is the trace on $\operatorname{im}L^{k_0}$ of their composite times $L^{a-2k_0}$, which is nilpotent since the composite commutes with $L$. This last step holds separately on each simple tensor. For the second identity of (12), use the other matrix in (5): the error for $B_{nn'}$ is $E_{nm'}X'-Y_* E_{mn'}$. This time replace $E_{mn'}B'_{n'n}$ by $-A_{mm'}E'_{m'n}$. The same proof applies.

We need also a product $A_{mm'} E'_{m'n}$ or $E_{nm'} A'_{m'm}$ cyclically followed by $a-1$ stationary factors and one extra cubic as above. There is a run of at least $k_0$ stationary factors on one side of the two jumps. If the $E$-block is on that side apply (9); otherwise use (11) to put it there. Hence these traces vanish as well.

## 6. Reading the crossing

As in [P, §4] use the vanishing cyclic products just proved as additional leading relations in the moving argument. Each product has two jump slots and $a$ cubic slots with matching full matrix contractions. The actual lift uses the full sums defining $U,V$ above; it has order at least $l$ and vanishes in every subsequent shorter slice because each summand contains a full $Y^{H-1}$. We use only the products of step weight $p$ below. In particular **no** individual projection, commutator error, or factor of the calculation with (11) is imposed as a formal relation. The new relations are vanishing full traces and are valid even if a length is absent.

At a stop there would be nonzero flow through the edge $q,q+1$. We recall the calculation of [P, §5], this time keeping the first offsets. In matrix order the two outside letters are $y:i\leftarrow j,\ x_0:j\leftarrow g$, of counts $(u,v),(u',v')$ with $v,v'\ge1$. Write
```math
                P_*=u+v',\quad Q_*=v+u',\quad
                g=i-P_*+Q_*,\qquad 1\le P_*,Q_*\le2 .
```
The crossing of the first path is from $i$ to $i-u+v$. Only $i=m,n$ can contribute. The other paths are $a$ triples with complementary totals $2-P_*,2-Q_*$. All grouping here is on the adjacent-kernel tensor. A stationary triple gives the leading cubic $U_i$ up to sign, and a single pure step gives $U_{mn}$ or $V_{nm}$ up to sign, by [C, §4]. Those replacements hold simultaneously with the other slots fixed.

For $P_*=Q_*=1$ there is a unique factorization of a nonzero adjacent product, giving zero. For $P_*=1,\ Q_*=2$ both factorizations cross at $i=n$, so they cancel; at $i=m$ only $A_{mm'}E'_{m'n}$ crosses. For $P_*=2,\ Q_*=1$ the sole crossing is at $i=n$ with $E_{nm'}A'_{m'm}$. These are precisely the last products of §5, hence vanish. If $P_*=Q_*=2$, all triples are stationary. At $i=m$ only $A_{mm'}A'_{m'm}$ crosses. At $i=n$ all factorizations except $B_{nn'}B'_{n'n}$ cross, so use the negative of this last one by the adjacent kernel. These are (12). The weights are $aH+H-2$ throughout: for the nonstationary products the two jump weights total $H-2,H-1$ respectively and the one extra cubic has weight $H,H-1$, respectively.

Thus the flow is zero, a contradiction. This excludes $d<H-2$, and excludes $d=H-2$ under the hypotheses of §4 for $b\le\lfloor(a-3)/2\rfloor$. Since $a\ge7$ by (1) and $W\ge222$, the second bullet of §4 finishes the theorem. $\square$
