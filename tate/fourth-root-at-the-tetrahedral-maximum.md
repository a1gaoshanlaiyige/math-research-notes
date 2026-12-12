# A fourth-root phase at the tetrahedral maximum
## A binary lift over a cyclic cubic of conductor 397 and arithmetic Tate generation

*Research manuscript. The construction and proof below are proposed results, not externally refereed.*

> **导读**　考虑有限域上普通、几何单的阿贝尔簇，假设 Frobenius 角之间恰有三条独立关系。维数是 12 的奇数倍时，消去全部相位后，生成所有幂上的 Tate 类最多要用到约 $g^2/108$ 次幂。若不先扩域，格点计算允许一个更高的上限 $g^2/72$，但条件是某条关系的乘积必须恰为四次本原单位根。这里把这个相位做出来了。关键不是给 Frobenius 乘上 $i$，那样会相消；而是把四面体旋转群提升到它的二重覆盖，让两个半转的提升不再交换。最易出错的一步在素数 2：这里需要一个虚的不分歧提升和它的实二次扭转同时工作。

### 1. Statement and strategy

Use the notation of [Three relations](three-relations.md), abbreviated [3]. The angle defect is the difference between the dimension $g$ and the multiplicative rank of the normalized Frobenius roots. The arithmetic cost $J_t$ asks how many copies of the abelian variety suffice to generate the invariant Tate classes on all powers, over the extension of degree $t$, with the operations of [3, §1]. This is not a statement on algebraicity of these classes.

**Theorem.** There is a fixed set of rational primes $p\equiv1\bmod4$ of positive natural density among the primes with the following property. For every such $p$ and every sufficiently large $b$, there is an ordinary geometrically simple principally polarized abelian variety of dimension $g=12b$ and angle defect three over some finite field of characteristic $p$, with

```math
J_t=
 \begin{cases}
 2b^2+O(b),& t\text{ odd},\\
 b^2+O(b),& t\text{ even}.
 \end{cases} \tag{1}
```

The constants and the threshold for $b$ are absolute. The phase group is cyclic of order four.

Consequently, when $12\mid g,\ 24\nmid g$, for these characteristics the maximum of $J_t$ is

```math
g^2/72+O(g)\quad(t\text{ odd}),\qquad
             g^2/108+O(g)\quad(t\text{ even}).
```

Indeed [3, (13)] gives the upper bounds, and its phase-free examples give the second lower bound. We make no claim that all characteristics congruent to one modulo four work.

The standard tetrahedral representation of $G=A_4$ uses the even sign changes $1,s_1,s_2,s_3$ in dimension three ($s_j$ fixes the jth axis) and $r:e_j\mapsto e_{j+1}$ cyclically. Put $s=s_3,\ C=1+r+r^2,\ Q=3-C$ in the group ring. We write $Ru$ for group-ring action on multiplicative elements in additive notation, so for instance $(1-s)u=u/s(u)$. When there is danger of confusion we use ordinary products and exponents.

The relation that will read the fourth root is

```math
Z_0=C(s_1-s_2).
```

It annihilates both $C$ and $1+s$ on the right. Our aim is a norm-one element with divisor $(C+Q(1+s))A$ for a suitable anti-invariant ideal $A$, whose image under $Z_0$ is nevertheless $\pm i$. If $A$ itself has a norm-one generator this cannot work. We produce the obstruction first on a double cover.

### 2. A field certificate by three orthogonal columns

Let $B=\mathbf Q(x)$, where

```math
f(x)=x^3+2x^2-131x+412=0.
```

It is cyclic cubic: $f$ is irreducible modulo three, with discriminant $1588^2=(4\cdot397)^2$. It is Eisenstein after translation by $-133$ at 397. At 2 the roots $x_1,x_2,x_3$ are congruent to $247,340,435$ modulo 512, in some order. Indeed at these trial integers the valuation pairs for $f,f'$ are $(12,2),(9,0),(11,2)$, so Hensel's lemma applies. Thus 397 is the only ramified finite prime.

For a root $x$ set

```math
v(x)=(x^2+2x-79,\ 4x-28,\ 6x-50)^{\mathsf T},
 \qquad d(x)=v(x)^{\mathsf T}v(x)=25x^2-1290x+8701 .
```

The three columns are orthogonal: they are eigenvectors of the symmetric matrix

```math
\begin{pmatrix}0&4&6\\4&3&-8\\6&-8&-5\end{pmatrix}
```

with their respective roots as eigenvalues. Direct reduction or resultants give

```math
N_{B/\mathbf Q}d=2^{14}397^2,\qquad
       |N_{B/\mathbf Q}v_j|=2^{10},2^{12},2^{13}\quad(j=1,2,3).
```

At the three dyadic roots divide the respective columns by $2^3,1,2^4$; the resulting columns modulo eight are

```math
(6,0,3),\quad(1,4,6),\quad(4,3,0).
```

Their squared norms are $5,5,1$ modulo eight. Hence the three d's have precisely one square-class relation, their product. Set

```math
E=B(\sqrt{d(x_j)}:1\le j\le3),\qquad
   U=(v(x_j)/\sqrt{d(x_j)})_{j=1}^3,\qquad\det U=1 .
```

Here the parenthesis denotes a matrix of columns. The determinant condition can be imposed by signs. The field E is totally real, and its Galois group is G: $r$ cyclically permutes the roots and their square roots, and the $s_j$ act by the indicated column signs. The extension over B is unramified everywhere. At 397 the valuation of d is two in B. At 2 the local extensions are unramified of degree two; each of the three involutions occurs as a dyadic Frobenius over the three primes of B.

We claim that

```math
\lambda=397(1+\operatorname{tr}U),\qquad
       E_+=E(\sqrt\lambda),\qquad E_-=E(\sqrt{-\lambda}) \tag{2}
```

give two binary tetrahedral extensions of the rationals, the first totally real and the second unramified over E at all finite places.

Here are details of the lift. Use Hamilton's quaternions with pure coordinate axes $\mathbf i,\mathbf j,\mathbf k$, and the action of unit quaternions by conjugation on those axes. The preimage of our tetrahedral group consists of the eight signed quaternion units and the sixteen elements $(\pm1\pm\mathbf i\pm\mathbf j\pm\mathbf k)/2$. The preimage of the even sign changes is the quaternion group. For a real rotation U write $q=q_0+q_1\mathbf i+q_2\mathbf j+q_3\mathbf k$ for a unit quaternion above it. Recall the elementary rotation formulas

```math
4q_0^2=1+\operatorname{tr}U,\qquad
 4q_j^2=1+2U_{jj}-\operatorname{tr}U,\qquad
 4q_0q_1=U_{32}-U_{23}
```

and its cyclic companions; the symmetric off-diagonal sums are $4q_jq_k$. The first right side is nonzero, since the four sign conjugates of the trace sum to zero and cannot all be $-1$. It is therefore positive at every real place. For either choice of sign put $a=\pm397$. All coefficients of $\sqrt a\,q$ lie in $E(\sqrt{a(1+\operatorname{tr}U)})$ and generate that extension over E by the formulas.

The action on U is by right multiplication by the tetrahedral matrices. On the scaled quaternions the corresponding lifts are right multiplication by either of their rational unit quaternion lifts. In particular the field is normal: every conjugate scaled quaternion is one of these products, since its norm is a and its rotation is the conjugate rotation. The extension over E cannot be trivial, because either lift of $s_j$ squares to $-1$ on the scaled quaternion. Thus all lifts occur and give the asserted double cover.

At an odd prime the four numbers $a(1+\operatorname{tr}(U s_j))$, including $s_0=1$, have the same valuation parity by (2) and normality. By inverting the four sign sums, the minimum of their valuations is the valuation of a plus the minimum of those of 1 and the three diagonal entries of U. Away from 397 this is zero by the norms above. At 397 it is $3-1=2$. Hence there is no odd ramification over E. At 2 choose the order of the roots as in the residue calculation. Each normalized square root is 1 modulo 2 after dividing out the indicated powers of 2: the residue has square 1. Thus the diagonal of U is $2,0,0$ modulo four. It follows that $-\lambda\equiv1\bmod4$, sufficient for an unramified quadratic algebra (use the polynomial for $(1+\sqrt{-\lambda})/2$). Normality handles every dyadic place. This proves the claim.

### 3. A relative eigenvector of norm one

Put $F=\mathbf Q(i),\ K=E(i),\ T_0=E^{\langle s\rangle},\ T=T_0(i)$. Let a bar denote complex conjugation. The field K has group $G\times\langle\text{bar}\rangle$ and its roots of unity are exactly $\mu_4$. Indeed ramification rules out every odd prime except 397, which is too large, and $K/F$ is unramified at 2. The two fields $E_\pm(i)$ coincide; denote their common value by $\widetilde K$. It is unramified over K at all finite places. Use the lifts from the real field $E_+$, fixing i; they commute with the bar. Write $\widetilde s$ for either lift of s and $\widetilde r$ for the lift of r of order three. We need

```math
u\in\widetilde K^\times,\qquad
              u\bar u=1,\qquad \widetilde s u=i u . \tag{3}
```

Both $E_\pm/T_0$ are cyclic quartic. We check that $-1/4$ is a norm for $E_+/T_0$. Outside 2 this follows from unramifiedness at finite places and total reality. At 2 the local degree of $T_0/\mathbf Q$ is $f=1$ or 2. Under [local reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=117), the image in the unramified extension $E_-/T_0$ is Frobenius to the power $-2$. This is the nontrivial central sign if $f=1$, and trivial if $f=2$: the Frobenius in $E/T_0$ is nontrivial exactly in the first case. The action on i is also the sign $(-1)^f$. Indeed $-1$ is not a sum of two squares over $\mathbf Q_2$, by reduction modulo four after removing common denominators, whereas over the unramified quadratic extension it is $\omega^2+(\omega^2)^2$ for a primitive cube root $\omega$. The factor $1/4$ is a square. The two signs thus cancel on $\sqrt\lambda$. This is where using the **real twist** of the unramified lift matters.

By the [Hasse norm theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243) take $t\in E_+^\times$ of norm $-1/4$ over $T_0$. Then $(1+i)t$ has norm one in $\widetilde K/T$. Hilbert 90 gives $v$ with $\widetilde s v/v=(1+i)t$, and $u=v/\bar v$ gives (3).

### 4. Imposing two simultaneous conditions on a divisor

Use additive notation for fractional ideals, identifying them with finite divisors, and put

```math
{\cal M}=
 \{A\text{ on }K:\bar A=-A\}\big/
 \{\operatorname{div}_K(y):y\in K^\times,\ y\bar y=1\}.
```

This is a finite G-module. Indeed the ordinary class group maps onto it by $P\mapsto P-\bar P$: anti-invariant divisors are supported on pairs of distinct conjugate primes, and a principal divisor maps to the divisor of a norm-one element. Write ${\cal M}_2$ for its two-primary part.

We allow replacing u by $u t/\bar t$ with $t\in T^\times$, and by odd powers, so that the eigenvalue in (3) may change to $-i$. We claim that after such changes there are an anti-invariant divisor A on K and a norm-one $\gamma\in K^\times$ with

```math
(1+s)A=\operatorname{div}_{\widetilde K}(u),\qquad
 CA=\operatorname{div}_K(\gamma),\qquad
 [A]\in{\cal M}_2. \tag{4}
```

Divisors are extended to the larger field when compared.

First, $\widetilde K/T$ is cyclic quartic, unramified at all finite places. This follows from the unramified lift in §2 and unramifiedness of $E/B$, by base change. The divisor of u is invariant under this cyclic group by (3), so descends to an anti-invariant divisor $Y=J-\bar J$ on T. We can arrange that J has trivial Artin symbol in $K/T$. In fact at a dyadic place of E with Frobenius s, the underlying completion of $T_0$ is $\mathbf Q_2$; that of T is $\mathbf Q_2(i)$. This prime of T is fixed by the bar and inert in $K/T$, so adding it to J toggles the symbol without changing Y.

By [Hilbert class field theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168) and [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148), there is a prime in the class of J splitting in $K/T$: prescribe the class in the Hilbert class field of T, which contains K. A prime P above it therefore satisfies
$N_{K/T}P=J+\operatorname{div}_T(t)$.
Taking $A=P-\bar P$ and adjusting u by $t/\bar t$ gives the first equality in (4). An odd power on both sides removes the odd-order part of the class of A.

To obtain the second equality we need

```math
C(1-s){\cal M}_2={\cal M}_2^{\langle r\rangle}.
 \tag{5}
```

If not, take a nonzero binary character on the right killing the left, and pull it back along C. This pullback is still nonzero since C acts by three on the right. It is r-invariant, and s-invariant by its prescribed vanishing, hence G-invariant. Composing with two-primary projection and the map from the class group gives an unramified quadratic extension $L/K$, Galois over F, split at every prime fixed by the bar. These include the dyadic primes since $K/E$ is totally ramified there.

Here is the obstruction. The group over F is a central extension of G by a group of order two. The lifts of the three involutions all have the same square, since r permutes the involutions by conjugation. If the square is trivial, the inverse image of the four-group is elementary abelian of order eight. Its central line has a complement invariant under a lift of r of order three, by averaging a projection over that group of order three. Hence the extension splits. This would give $L=K F'$ with $F'/F$ quadratic and unramified at all finite places: the ramification indices of $K/F$ are odd. But F has class number one and no real places.

If the common square is nontrivial, compare with $\widetilde K/K$, which has exactly this square by §2. If distinct, the product of the two quadratic characters gives an unramified quadratic extension of K of the split type just excluded: in the fibre product of the two central extensions, quotient by the diagonal central involution to multiply the squares. Thus $L=\widetilde K$. This too is impossible. At 2 the Frobenius in the unramified field $E_-$ lifts an involution in E and has order four. Therefore $E_-/E$ is inert there, and remains so after the totally ramified base change to K. This proves (5).

By (5) add $(1-s)B'$ to A for a suitable anti-invariant divisor $B'$ representing a two-primary class, to make $C[A]=0$. This preserves the first condition and proves (4). Moreover $r\gamma/\gamma$ is a norm-one unit, hence a root of unity by Kronecker's theorem. Since r fixes $\mu_4$ and has order three, $r\gamma=\gamma$.

### 5. A stable fourth-root certificate

Write $d^\ast$ for inversion of group elements in a group-ring expression d. Define

```math
d_0=C+(1+s)Q,\qquad
 D_0=\gamma\cdot u^{\,3-\widetilde C},
 \qquad \widetilde C=1+\widetilde r+\widetilde r^2.
```

Here $y^R=\prod_g g(y)^{R_g}$ for $R=\sum R_g g$; thus $(y^R)^S=y^{SR}$. The central involution sends u to $-u$, and the exponent has augmentation zero. Hence $D_0\in K^\times$. By (4) we have

```math
D_0\bar D_0=1,\qquad
 \operatorname{div}_K D_0=d_0^\ast A,\qquad
                          D_0^{Z_0}=\pm i . \tag{6}
```

For the last identity choose $\widetilde s_2=\widetilde r\widetilde s_1\widetilde r^{-1}$ above $s_2$, with $\widetilde s_1$ above $s_1$. Since $\gamma$ is fixed by r, $\gamma^{Z_0}=1$. In the lifted group ring
$\widetilde C(\widetilde s_1-\widetilde s_2)\widetilde C=0$.
But $\widetilde s_2^{-1}\widetilde s_1$ is a lift of s, so
$\widetilde s_1(u)/\widetilde s_2(u)=\pm i$.
The exponent $3\widetilde C$ on this quotient gives its ninth power, proving (6).

Let $2^\nu$ be the order of $[A]$, and choose $U_0$ of norm one with $\operatorname{div}_K U_0=2^\nu A$. Choose p split completely in K, with a prime $\mathfrak P$ above it such that

```math
\mathfrak P-\bar{\mathfrak P}
                    =A+\operatorname{div}_K v_0,\qquad v_0\bar v_0=1 .
```

This is possible on a fixed positive-density set of rational primes. Prescribe any class of K mapping to $[A]$, and use Chebotarev over the rationals on the corresponding automorphism of the Hilbert class field over K. That class field is normal over the rationals by uniqueness, and one can pick a prime giving the chosen representative of the conjugacy class. Let $\pi$ generate the prime of F below $\mathfrak P$, so $\pi\bar\pi=p$.

For $d=\sum_{h\in G}d_h h\equiv d_0\bmod 2^{\nu+1}$ put

```math
D=\bar\pi^b D_0\,
 U_0^{(d^\ast-d_0^\ast)/2^\nu}\,v_0^{d^\ast}.
```

Then $D\bar D=p^b$, and the divisor of $D/\bar\pi^b$ is $d^\ast(\mathfrak P-\bar{\mathfrak P})$. In particular $v_{\mathfrak P}(hD)=d_h$, with complementary exponents $b-d_h$ at conjugate primes, so D is integral if $0\le d_h\le b$.

For any $Z\in\mathbf Z[G]$ of augmentation zero satisfying

```math
Zd^\ast=0,\qquad Z\equiv Z_0\bmod2,
```

we obtain $D^Z=\pm i$. Indeed the factors involving $\bar\pi$ and $v_0$ disappear. The ratio $D^Z/D_0^{Z_0}$ is a square of a norm-one element of K by the two congruences. It has zero divisor, since $Z_0 d_0^\ast=0$ and $Zd^\ast=0$. Its square root is thus a norm-one unit, hence in $\mu_4$, and its square is a sign. Now use (6).

### 6. Matrices at the extremal scale

Let $B_0=2^{\nu+4}$, and take m a multiple of $B_0$ with $m=b-O(1)$, leaving a sufficiently large constant gap. The image of $d_0$ in our three-dimensional representation is the all-ones matrix plus twice the matrix with last row $(-1,-1,2)$ and other rows zero. We choose $d\equiv d_0\bmod 2^{\nu+1}$, with all $0<d_h<b$, so that its matrix M has rows $u',u',w'$, where

```math
u'=(m+1,m+1+B_0,m+1),\qquad
 w'=(m-1,m-1,5-m). \tag{7}
```

In fact the leading matrix after division by m has rows $(1,1,1),(1,1,1),(1,1,-1)$. On each cyclic permutation support its three signs are either an even sign triple, or the sum of the three even sign triples other than its negative. Thus the leading part uses coefficients zero or m. The two extra entries $B_0$ cost only bounded multiples of $B_0/2$, since the sum of two sign representatives agreeing in just one position can give twice any matrix unit. A fixed sufficiently large multiple of $B_0$ added to every coefficient makes all coefficients strictly positive without changing M; reserving the gap makes them less than b.

The signed sum $\sum_h(2d_h-b)h$ is invertible on the complementary simple components. On the trivial character its value is $6-12b$ modulo eight, and on each nontrivial character of the cyclic quotient its value is 12 modulo 16, by the expression for $d_0$ and the stronger congruence modulo $B_0/2$ in the construction. The natural component has rank two. Indeed put $a=m+1,\ t'=m-1,\ c'=5-m$; the cross product of the independent rows is

```math
(a(c'-t')+B_0 c',\ a(t'-c'),\ -B_0 t').
```

Its gcd divides $B_0$, since it divides both $B_0t'$ and $B_0c'$ and the two odd numbers $t',c'$ have gcd one. The middle entry has two-adic valuation one and all entries are even. Thus the negative half of this cross product is a primitive right kernel X of M. It is congruent to $(1,-1,0)^{\mathsf T}$ modulo four. Its two largest absolute coordinates are $m^2+O(m)$ each, and the third is $O(m)$.

Take the group-ring element

```math
Z=\sum_{h\in G}\tfrac12(1,1,1)h X\, h .
```

It is integral and has augmentation zero. Replacing X by $(1,-1,0)^{\mathsf T}$ gives precisely $Z_0$, so the replacement is valid modulo two. Also $Zd^\ast=0$: by matrix coefficient orthogonality Z is supported on the natural component, with matrix proportional to $(1,1,1)^{\mathsf T}X^{\mathsf T}$, and $MX=0$. Thus §5 gives the primitive fourth root.

Finally apply the [relative norm lemma](two-relations.md) of *Two relations*, §5, to K, D and $Q_0=p$, taking sufficiently large field exponents congruent to one modulo four. The even-b local requirement is automatic by splitting. The resulting ordinary geometrically simple class of dimension $12b$ admits a principal polarization, and its block slopes are the signed coefficients $2d_h-b$ in the convention of [3, (4)]. The saturated relation lattice is exactly the three-dimensional kernel computed above. The augmentation of Z is zero, so normalizing the block products does not change its phase. By [3, (5)–(6)] with two odd coordinates, the phase quotient has order at most four, hence exactly four. The odd-degree width is the sum of the two largest absolute coordinates of X. In even degree it is the largest or half the sum of all three, according as the remaining phase order is two or one. This gives (1).
