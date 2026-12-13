# One isolated direction and a second trace congruence

> **导读。** 特征 223 的短推前问题里，孤立的零化方向已经不可缺少。只有一条这样的方向时，两个停步受同一乘法张量控制，不能各自任选矩阵。利用这个限制，本文把这条分支的必要秩从 152 提到 4952，并排除单生成的切向作用。没有给出满足条件的推前；多条孤立方向另当别论。研究稿，未经同行评议。

## 1. Statement

Use the first Frobenius test on radical-valued points of smooth commutative formal groups over a finite field of prime characteristic $p$, with all pullbacks and one finite flat transfer. For formal Jacobians this transfer is pushforward on relative $K_0$. Both radicals have $D$-th power zero. A non-invisible transfer imposes a new condition on tangent maps. Take
```math
 p\ge211,\qquad W=\lceil\sqrt{12p}\rceil,\qquad D=W-2,\qquad W^2-12p<36.
```
Use the notation and the four-step stop of [A: Characteristic 223 and the adjacent rank test](characteristic-223-and-the-adjacent-rank-test.md), §§1–3. Thus a non-invisible transfer requires, after splitting over an algebraic closure $k$, a local component $A\to B$ with radicals $\mathfrak n,I$, special fibre $B_0=B/\mathfrak nB$ and
```math
 \begin{gathered}
  \mathfrak b=\operatorname{rad}B_0=V\oplus V',\quad VV'=0,\quad
  S=\operatorname{ann}_{B_0}\mathfrak b,\quad S_V=S\cap V,\\
  x\in V,\qquad 0\ne x^d,\qquad \mathfrak b^{d+1}=0,\quad
  C=x^{d-1}V,\qquad O=S/(S\cap\mathfrak b^2)\ne0.
 \end{gathered}
```
Here $V$ is the active indecomposable ideal and $x$ is generic, with lift $\hat x\in I$. The parameters satisfy
```math
 p=(a+1)H-2,\quad W=H+3(a+1),\quad l=3a+2,\quad D=H+l-1,\quad
 d=H-2,\quad H\ge23,\quad a\ge8 .                                  \tag{1}
```
Indeed [A] gives $a\ge7$ and both $H$ and $a+1$ are odd.

**Theorem.** If the component at this stop has $\dim O=1$, the exact-pair alternative of [R, §4] holds, with
```math
 \dim C=1,\qquad H(k_V-4)+12\equiv0\pmod p,\qquad
 k_V=\dim_k V/V^2 .                                                  \tag{2}
```
The local algebra induced by $Q=\operatorname{End}_{B_0}(V)$ on $V/V^2$ has nonprincipal maximal ideal. Moreover
```math
   \operatorname{rank}\ge 2+\tfrac12 H k_V,\qquad
   k_V\ge 4+\frac{(2H-6)p-12}{H}.
```
For $p=223$ one has $H=25,\ a=8$, so $k_V\ge396$ and the rank is at least $4952$. Hence at $D=50$ every putative witness of smaller rank needs at least two independent isolated directions on the component carrying the stop. We do not decide existence in either case.

We use the following previous calculations:

* [I: The isolated return](the-isolated-return-at-a-four-step-cut.md), §§2–4;
* [F: Two flags kill the four-step flow](two-flags-kill-the-four-step-flow.md), §§3–6;
* [R: Long stationary runs](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §§2–4;
* [T: A trace congruence](a-trace-congruence-for-short-transfers.md), §§2–5;
* [B: The bottom corner](the-bottom-corner-and-a-nonprincipal-tangent-algebra.md), §§2–6.

We use the proofs in the ranges checked in [A]. The few additional uses of [T] and [B] are specified below. In particular we do not invoke their conclusions under a missing no-isolates hypothesis.

## 2. Taking two stationary slots at once

In the enlarged switch write $Y$ for the switched matrix, and $q_{ij}$ for the length-$j$ top to length-$i$ bottom jump. Put
```math
 Z_{ji}=(Y^{H-1})_{\mathrm{top}\ j,\mathrm{bottom}\ i},
 \qquad U_i=-\sum_{j<H-i}q_{ij}Z_{ji}.
```
Each $U_i$ has entries in $\mathfrak n^3$. We use one-slot and two-slot evaluations, always reserving another stationary entry $\beta$ from any $U_j,\ j\ge2$. They are
```math
 \lambda(m\,\cdot),\quad m=\beta m_0,\quad m_0\in\mathfrak n^{l-6};
 \qquad
 \lambda(m_2\,\cdot),\quad m_2=\beta m'_0,\quad m'_0\in\mathfrak n^{l-9},
                                                                         \tag{3}
```
with arbitrary linear $\lambda:A\to k$. For two slots keep the matrix indices separate, evaluating the products of their entries. Fixing either entry gives a one-slot evaluation in the other.

By [F, §4] a one-slot stationary tuple acts by a common member $L$ of $Q$ on the central grades and on $C$. We also write $L$ for its actions. For the latter, project the length-$d$ matrix to the socle quotient as in [R, §3]; any fixed linear section at the input will do. Its scalar $f$, in $Q/\operatorname{rad}Q=k$, is read from any diagonal entry in a fixed basis of $C$ adapted to radical powers. These actions and $f$ therefore have representatives with entries in $\mathfrak n^3$, fixed linear combinations of the actual entries. Two-slot notation such as $\langle L\otimes L\rangle_2$ means applying the indicated linear maps to the joint tensor (3), not multiplying separately evaluated matrices. In particular $\langle L L\rangle_2$ denotes its composition.

**Joint-slot lemma.** For some two-slot evaluation
```math
                         \langle L L\rangle_2|_C\ne0 .              \tag{4}
```

Suppose instead that all such compositions vanish. We explain the change to [F, §§4–6], because a statement about joint slots need not hold for two independently chosen tuples. Let $\mathcal H\subseteq Q$ be the kernel of the action on $C$. It is a proper ideal and lies in $\operatorname{rad}Q$. On the central grades all actions of $Q$ commute: commutators send $V$ into $S_V$. Every two-slot slice after composition acts on these grades by an element of $\mathcal H$. Indeed choose a linear lift to $Q$ of the space of simultaneous tuples on the grades and $C$, and compose there.

For a central first-offset arrow $E_{ij}$ of [F, (4)] and any $P_0\in\mathcal H$, the proof of [F, (9)–(10)] gives
```math
                L_i P_0 E_{ij}= E_{ij} P_0 L_j=0                   \tag{5}
```
for each one-slot tuple. Here $P_0$ acts at the appropriate grade. That proof only needs $P_0x^d=0$, not that $P_0$ is a power of $L$: the vector in [F, (10)] is obtained by first extracting the coefficient of $\hat x^{d-1}\widetilde{P_0x}$. The second equality follows by equivariance. Write $\mathcal J$ for the space of simultaneous actions spanned by the products $L P_0$, so (5) applies to $\mathcal J$.

In a trace of [F, §5], keep the two jumps paired, and use the actual tensor of the stationary slots, without replacing it by pure powers. With all other slots fixed, each two-slot composition belongs to the action of $\mathcal H$ and each three-slot composition to $\mathcal J$. For the second statement first compose two and keep the third independent. These assertions hold also with an extra nonstationary cubic in place of one of the $a$ cubics. Indeed all cubics cost three powers, each jump costs one, and the remaining factors supply the powers in (3) including a spare stationary entry. The two jump slots jointly satisfy [F, (11)] and its exchanged equations. The subspace restrictions on disjoint packets hold as tensor factors: extend bases of the indicated subspaces. This does not assert the restrictions for any factor inside a packet after its decomposition.

For clarity use $A,A'$ for the first pair of second-offset blocks in [F, (12)] and $B,B'$ for the other pair. In $\operatorname{tr}(L^a A A')$ slide three stationary slots through $A$, one at a time. Powers here only count slots. At the step with $c=0,1,2$ already moved, the error is [F, (13)] applied to the moving slot. The first term meets a packet of at least three among the $a-c-1$ stationary slots and vanishes by (5). In the other term commute the $c$ moved slots through the first-offset block by equivariance and use [F, (11)] to put the new first-offset block against that same long packet cyclically. This also gives zero. Every identity is linear in the moving tuple, using its fixed lift; no two tuples have been identified. The calculation for $B,B'$ is the second one of [F, §5] with the same packet sizes.

After the slides the packets on the two sides have sizes $a-3$ and 3. Split the former into 3 and $a-6\ge2$. The two triples act by members of $\mathcal J$, the rest by a member $P$ of $\mathcal H$. At each central grade let $I_i=\mathcal J M_i$, the span of the images in the multiplicity space $M_i$. These spaces are stable under $Q$. On them $J_i A:I_{i'}\to I_i$, $J\in\mathcal J$, intertwines the action of every element of $Q$: in [F, (13)] the error terms are killed by (5) at the output and on the input, respectively. The same holds in the reverse direction and for $B$. Thus the resulting trace is the trace on $I_i$ of a composite commuting with the nilpotent $P$, times $P$, and vanishes. For the products with one extra cubic there is a run of at least three stationary slots on one side of the jumps; move the first-offset arrow to that side by [F, (11)] if needed. These traces again vanish.

This is the full list in [F, §6]. Only full vanishing traces are used as leading relations, and every lift contains a full $Y^{H-1}$. The central crossing is therefore zero, contrary to the stop. This proves (4).

## 3. The two ways out of the isolated space

Use the directions and the basis of [I, §2]. Thus $S_V\subset V^2$, we identify $O$ with a complement in $S\cap V'$, and the linear lift on the radical, written with tildes, respects powers. We can and do use $\tilde x=\hat x$; write $\operatorname{sc}$ for the unit coordinate. Let $\mathcal D$ be the space of type II directions. In the corresponding augmented square-zero deformation the image of $I^H$ is zero. For $s\in S,\ w\in\mathfrak b$ set
```math
 D_\delta(s,w)=\epsilon^{-1}\tilde s\tilde w,\qquad
 P_s^\delta=\operatorname{pr}_V D_\delta(s,-)|_V\in Q.
```
Here $\epsilon^{-1}$ extracts the coefficient of $\epsilon$ from an element of special value zero. For $s\in S\cap\mathfrak b^2$, $P_s^\delta$ kills $C$ by the bound on $I^H$. Adjust isolated lifts by first-order scalars as in [I, §2], so $P_o^\delta\in\operatorname{rad}Q$ for every $o\in O$. Define
```math
 \begin{split}
   p_\delta(o)&=P_o^\delta|_C,\qquad
   B_\delta(o,o')=\operatorname{pr}_O D_\delta(o,o'),\\
   \chi(v)&=\hat x^d\tilde v,\quad
   \sigma_\delta(v)=\epsilon^{-1}\chi(v)\in S,\quad
   W_\delta(x^{d-1}v)=\operatorname{pr}_O\sigma_\delta(v),\quad v\in V .
 \end{split}
```
The maps $W_\delta:C\to O$ are well-defined by [I, (1)]. In this section $O$ has arbitrary dimension.

For $c\in\mathfrak n$ write the paired directions
```math
                 (b,b')\mapsto\lambda(mcbb')=\sum\delta\otimes\rho
                      \quad (b,b'\in\mathfrak n);
```
the notation on the right denotes evaluation on $b,b'$. Each slot belongs to $\mathcal D$ by [I, (5)]. For $s\in C,\ o\in O$ we claim
```math
 \begin{split}
       \sum p_\rho(W_\delta(s))&=0\qquad\text{in }\operatorname{End}(C),\\
       \sum B_\rho(W_\delta(s),o)&=\sum W_\rho(p_\delta(o)s).
 \end{split}                                                        \tag{6}
```

Take $s=x^{d-1}v$. For $t\in C$ expand $\lambda(mc\chi(v)\tilde t)=0$, zero by total degree. The scalar coordinate of $\chi(v)$ disappears by [I, (6)]. The special product of any radical vector with $t$ is zero. Hence all terms remaining are evaluated by the paired directions. Project onto $V$. The part of $\sigma_\delta(v)$ in $S\cap\mathfrak b^2$ contributes zero since $t$ lifts in degree $d$. This gives the first equality.

Instead take the $O$-projection of $\lambda(mc\chi(v)\tilde o)$. The same expansion gives the left side of the second equality: a vector of $S\cap\mathfrak b^2$ contributes nothing here either. To check this, represent it by products of radical lifts and group one factor with $\tilde o$ first. The first-order coefficient is radical, so multiplication by another radical vector gives zero modulo $\mathfrak b^2$; a change of lift within $I^2$ adds a radical multiple of $o$, hence zero. In the other order start with $\tilde v\tilde o\in\mathfrak n B$, then multiply by $\hat x^d$. The special projection to $O$ is always zero. The first coefficient $D_\delta(o,v)$ is radical. Its external part contributes zero: first multiply by $\hat x$, obtaining a radical first-order coefficient, then by $x^{d-1}$. Its active part contributes $W_\rho(x^{d-1}P_o^\delta(v))$, as asserted.

Now assume $\dim O=1$. In a fixed basis the first equality of (6) says every entry of $W$ paired with every entry of $p$ vanishes. Thus the right side of the second equality vanishes too. We have proved, in entrywise tensor notation,
```math
                 \langle W\otimes p\rangle_{mc}
                  =\langle W\otimes B\rangle_{mc}=0 .               \tag{7}
```
This is a statement about the indicated contraction, not a vanishing for arbitrary deformations.

## 4. The actual top power

Write $z=\hat x^H$ and
```math
       F=\lambda(m\operatorname{sc}z),\qquad
       G(o)=\operatorname{pr}_O\lambda(m z\tilde o),\qquad
       \eta=\operatorname{pr}_O z\in\mathfrak n^2\otimes O .
```
The projection on coordinates of $B$ is taken in our free basis. The order of $\eta$ follows from $z=\chi(x)\hat x$, since $\chi(x)\in\mathfrak n B$ and special multiplication by $x$ has zero isolated projection. To define $p(\eta)$ and $B(\eta,-)$, write $\eta$ as a sum of $b b'\otimes o'$ with $b,b'\in\mathfrak n$; on each term use the direction $\delta=\lambda(m b b'\,\cdot)\in\mathcal D$ and take $p_\delta(o')$ or $B_\delta(o',-)$. This is independent of the expansion.

In fact, still for arbitrary $O$,
```math
          L|_C=f\,1_C-p(\eta),\qquad
          G=-f\,1_O+B(\eta,-).                                    \tag{8}
```

To see this, for $t\in C$ write $0=\lambda(m z\tilde t)$ and project onto $V$. The unit coordinate gives $F t$. Against corrections in $\mathfrak n$ we need only socle coordinates of $z$ since
$m\mathfrak n z\subset I^{D-1}\subseteq\operatorname{soc}(A)\otimes S$.
There are no special products between $t$ and radical vectors. The isolated coordinates give $p(\eta)t$.

The other socle coordinates give $Lt$, as follows. Let $E$ span the entries of $Z$ and all coefficients of $I^H$. On $E\times E$ decompose $\lambda(m b b')$ as a sum $\sum\mu\otimes\nu$ of its rows, using the quotient by its radical. Use the type I extensions from [T, §4]. This decomposition applies because both the coordinates of $z$ and those of $\tilde s\tilde t$, $s\in S\cap\mathfrak b^2$, belong to $E$. In direction $\mu$ the first coefficient of $z$ is $z_\mu x\in S_V$, where $z_\mu=\epsilon^{-1}\chi(x)$ is radical and kills $\mathfrak b^2$. Thus the sum in question is the sum of $P^\nu_{z_\mu x}(t)$, now in type I. Replacing the chosen lift of $z_\mu x$ by $\tilde z_\mu\hat x$ changes nothing on $t$: the difference in first-order coefficients is radical. Hence [R, (8)–(10)] gives $Lt$. No identity of tensors has been extended from $E\times E$ to a larger rectangle.

It follows that $F\,1_C+L|_C+p(\eta)=0$. The last term acts by the radical, so $F=-f$. Finally expand $G(o)$. Again only the unit and socle coordinates matter. Each deep socle coordinate $e$ uses the actual type I direction $\lambda(m e\,\cdot)$. Its contribution to the isolated projection is zero by the same product grouping as in (6), which only required augmentation. The remaining terms are $F o+B(\eta,o)$. This proves (8).

## 5. The two-slot tensor

By [I, (7)], for the trilinear form $\lambda(m b b' b'')=\sum\delta\otimes\rho\otimes\nu$ on $\mathfrak n$ the action on $C$ has the expression
```math
            L(s)=-\sum\operatorname{pr}_V
                         D_\nu(W_\delta(s),\sigma_\rho(x)).
                                                                         \tag{9}
```
In particular it uses a $W$-entry carrying the input index. For a fixed coordinate formula one may apply a fixed projection onto $C$ after $\operatorname{pr}_V$; only the contracted sum has to be in $C$.

Suppose $\dim O=1$. In the notation of §2, use two slots and write
```math
 \begin{split}
   \langle L\otimes L\rangle_2|_{C\otimes C}
                         &=\langle f f\rangle_2\, 1_C\otimes1_C,\\
   \langle f G\rangle_2 &= -\langle f f\rangle_2\,1_O .             \tag{10}
 \end{split}
```
Here $G$ means the raw isolated matrix for multiplication by $z$, evaluated only as part of the product. To prove the formulas, apply (8) first in the second slot, keeping the cubic representative of the first slot fixed. The terms $p(\eta),B(\eta,-)$ are cubic evaluations, so we can now use (9) in the first slot. More explicitly, matrix entries linear in $\delta\in\mathcal D$ can be represented by elements of $\mathfrak n$ via finite-dimensional duality. All six entries are contracted by the symmetric form
```math
           (b_1,\ldots,b_6)\longmapsto\lambda(m_2 b_1\cdots b_6).
```
Any two slots with the other four fixed have the form in (6), with three of the four factors included in $m_0$ and the fourth used for $c$. Thus each term pairing $W$ with $p$ or $B$ is zero by (7). This proves the first equality with $f\,1_C$ in place of the second $L$; interchanging the two stationary slots gives the displayed equality. Reading a diagonal gives the second in the same way. The order of expansion avoids any assumption that the raw isolated matrix already has order three.

By (4), $\langle f f\rangle_2\ne0$ for some evaluation. But (9) applied in both slots shows that the tensor on the first line of (10) is unchanged by interchanging the two **input indices alone**. Indeed the scalar $W$-entries in the two slots can be interchanged in the symmetric six-linear form, keeping the other four entries and the output indices fixed. This uses precisely $\dim O=1$. The tensor $1_C\otimes1_C$ has this symmetry only if $\dim C=1$, by testing two different basis vectors. This proves the first assertion in (2).

## 6. The congruence and the rank

Some one-slot evaluation has nonzero scalar, since a double evaluation is nonzero. Thus [R, §4] gives the exact-pair alternative: $Qx=V,\ V^2=xV,\ \ker(x|_V)=S_V$. The multiplicities $h_i$ of the length-$i$ chains of multiplication by $x$ on $V$ satisfy $h_i=h_{H-i}$, $h_d=h_2=1$, $\sum h_i=k_V$ and $\dim V=H k_V/2$.

Now use [T, (13)], the version with the isolated correction. Its proof in [T, §§2–5] uses (3) in one slot, the height bounds and the two- and three-jump count, valid here by $l=3a+2,\ d=H-2,\ p>H>3$. In particular $m\mathfrak n^4=0$ by [T, (3)], and the scalar computation is also contained in (8). It gives
```math
                 (6-2H)\operatorname{tr}G
                     =\big(H(k_V-2)+6\big)f .
```
Insert the cubic representative of $f$ from the other slot as a multiplier and apply (10). Since some double scalar is nonzero, this yields (2).

Here $k_V$ is positive even by symmetry. Write $H(k_V-4)+12=t p$. The left side exceeds $-p$ and cannot be zero, so $t>0$; it is even. Since $p\equiv-2\bmod H$, $t\equiv-6\bmod H$, whence $t\ge2H-6$. The rank bound follows by counting the unit, $V$ and the isolated direction.

Finally [B, §§2–6] applies with two replacements. Its $h_d=1$ now follows from (10). Its exclusion of $k_V\equiv d-1\bmod p$ now uses
```math
                  H(d-1-4)+12=(H-3)(H-4)\not\equiv0\pmod p .
```
For precision, the filtration identities [B, (1)–(7)] use only the active projection, the exact pair and $h_d=1$. In the degree-raising calculation [B, (6)] the remaining positive power of $x$ kills any external component. In [B, (10)–(11)] at lengths at least two, an external output at a bottom lies in the socle and so vanishes in the bottom quotient; an external input to the shifted calculation contributes only to $V^d$ after the $d-1$ remaining multiplications by $x$. These arguments do not require that external socle vectors have degree two. Thus if the tangent maximal ideal were principal, [B, §4] would first exclude a shift to a unit by forcing $k_V=d-1$, and then give its two-step lowering bound. The interior flow [B, (14)] would make every interior multiplicity equal modulo $p$ by reflection and odd $H$, and different from one by the same exclusion. In particular $h_4>1$, so the corner [B, (12)–(13)] vanishes, contradicting the interior flow at the next edge. The indices used are present in (1). This proves nonprincipality. $\square$
