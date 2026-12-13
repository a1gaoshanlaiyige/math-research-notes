# When the special fibre is level: two returns to the same vertex

> **导读。** 这里的“水平”指特殊纤维的零化理想全部集中在最后一个非零幂，不要求它是一维。对这类纤维，在两个候选厚度里，较低的一个至少对相对密度 $5/6$ 的素数都不可能。证明不靠限制秩：连续两次在同一点停留会给出一个零矩阵，而每次不向下走又必须经过同一点。第一个结论要分析矩形换序时多出的长度一的链；第二个结论让路径长度有了可数的额外开销。研究稿，未经同行评议。

## 1. Statement

Let $k$ be a finite field of prime characteristic $p\ge4096$, and put
```math
 W=\lceil\sqrt{12p}\rceil,\qquad \Delta=W^2-12p,\qquad D=W-2.
```
Use the first Frobenius layer of the test on smooth commutative formal groups: retain all pullbacks on radical-valued points on finite $k$-algebras and a single finite flat transfer. At thickness $D$ both radicals must have zero $D$-th power. In this range a transfer is invisible if it imposes no condition on tangent maps. A non-invisible transfer forces compatibility with the residual Cartier operator. For formal Jacobians one uses relative $K_0$ and ordinary finite flat pushforward.

For a local geometric special fibre $B_0$, put $\mathfrak b=\operatorname{rad} B_0$ and $S=\operatorname{ann}_{B_0}\mathfrak b$. Say it is **level** if $S=\mathfrak b^d$ for the last nonzero power, using degree zero for a field. This is a condition on the local algebra, not on its associated graded algebra.

**Theorem.** Suppose
```math
                           3\Delta<5W-2.                         \tag{1}
```
Every transfer at thickness $D$ with level local geometric special fibres is invisible, regardless of its rank. In particular the minimum sufficient thickness under this restriction is $W-1$ or $W$.

The primes in (1) have relative natural density $5/6$, by the fractional-part result used in [T, §1] below: $\Delta/W=(1-\{\sqrt{12p}\})(1+\sqrt{12p}/W)$, and the second factor tends to 2. The upper bound $W$ follows from the square-zero dual construction in [A, §1] with Gorenstein special fibre. The unconditional unrestricted minimum is $W-2$ or $W-1$; we do not decide it here.

We use the following notation and results.

* [P: *Rank and thickness cannot both be small*](rank-and-thickness-cannot-both-be-small.md).
* [T: *Tangent and socle obstructions for one finite flat transfer*](tangent-and-socle-obstructions-for-one-transfer.md).
* [A: *A first-order obstruction to short Gorenstein transfers*](a-first-order-obstruction-to-short-gorenstein-transfers.md).
* [C: *Complementary socle degrees forced by a short transfer*](complementary-socle-degrees-for-a-short-transfer.md).

## 2. A scalar which cannot occur

Suppose a non-invisible transfer exists. Make the local reduction of [C, §2]: we have a finite free local map $A\to B$, common residue field $k$ after extension, radicals $\mathfrak n,I$, special fibre $B_0=B/\mathfrak nB$ with radical $\mathfrak b$, and an element $x\in I$. Its reduction $x_0$ satisfies $x_0^d\ne0$, and the integral Witt polynomial
```math
            S_1(X)=\big(\operatorname{tr}(X^p)
                              -(\operatorname{tr}X)^p\big)/p
```
at multiplication $X=m_x$ is nonzero. Here $h=d+1$, $p\le h(D-h)$ [T, §2], so $d\ge2$. We may require the tangent class of $x_0$ to be generic in $\mathfrak b/\mathfrak b^2$; all the nonvanishing conditions are open and we may extend the field. In particular if this tangent space has a cyclic vector for
```math
       Q=\operatorname{End}_{B_0}(\mathfrak b),
```
after any field extension, we take $x_0$ to be one. Endomorphisms preserve $\mathfrak b^2$ and extension of the ground field commutes with their formation.

Choose a basis of the free $A$-module $B$ lifting 1 and radical vectors, with 1 lifted by 1, and with a basis of $\mathfrak b^2$ lifted into $I^2$. The other radical lifts belong to $I$. Write $\operatorname{sc}$ for projection onto the 1-coordinate in this basis.

**Scalar lemma.** For a level fibre in this situation,
```math
                         \operatorname{sc}(I^{D-2})=0.             \tag{2}
```

Take $z\in I^{D-2}$. As $D-2\ge h$, it belongs to $\mathfrak nB$. Moreover $z\mathfrak n^2=0$, and $z I\subset\operatorname{soc}(A)\otimes S$ since $I^D=0$. Suppose $\lambda:A\to k$ is a linear functional with $\tau=\lambda(\operatorname{sc} z)\ne0$. Write
```math
  \lambda(z)=\tau\cdot1+w,\quad w\in\mathfrak b,\qquad
  \lambda(a z)=\sum_\nu\mu_\nu(a)s_\nu\quad(a\in\mathfrak n),
```
where $\lambda$ is applied to coordinates, the $s_\nu$ form a basis of $S$, and the $\mu_\nu$ are linear functionals on $\mathfrak n/(\mathfrak n\cap I^2)$. The last fact uses $z I^2=0$.

Each $\mu_\nu$ gives an augmented deformation over the dual numbers as in [A, §2]. In the indicated basis write $D_\nu(u,v)$ for its first-order multiplication term. It belongs to $\mathfrak b$ when $u,v\in\mathfrak b$: the original scalar product coefficient belongs to $\mathfrak n\cap I^2$ after subtraction of the special product in our chosen lift. For $s\in S$, $P_{\nu,s}:v\mapsto D_\nu(s,v)$ belongs to $Q$, by associativity and $s\mathfrak b=0$. On multiplying $z$ by the basis lift of $v\in\mathfrak b$, we obtain
```math
               (\tau+w)v+\sum_\nu P_{\nu,s_\nu}(v)\in S.          \tag{3}
```
Indeed the special product gives the first term; for each correction coefficient $a\in\mathfrak n$ the other input is weighted by the corresponding coefficient of $\lambda(az)$. This gives exactly the remaining terms. In particular we did not assume $z$ itself is killed by $\mathfrak n$.

Let $V=\mathfrak b/\mathfrak b^2$, and $R_*$ be the image of $Q$ in $\operatorname{End}_k V$. It is commutative: for $P,L\in Q$ and $v,u\in\mathfrak b$,
```math
        PL(v)u=P(v)L(u)=LP(v)u
```
by moving endomorphisms between factors. Thus the commutator has image in $S\subseteq\mathfrak b^2$. Equation (3) writes a nonzero scalar operator on $V$ as a sum of the induced $P_{\nu,s}$ for products $s=u_1\cdots u_d$ of radical elements, since the fibre is level. Each such operator has image in $R_*\bar u_1$. In fact in the given augmented deformation, multiplying $d+1$ radical lifts and grouping them in two ways gives
```math
 D_\nu(u_1\cdots u_d,v)\equiv
 D_\nu(vu_2\cdots u_d,u_1)\pmod{\mathfrak b^2}.
```
The corrections inside each group of $d$ have values in $\mathfrak b$ and are multiplied by a further radical element. In each Artinian local factor of $R_*$, at least one summand of our scalar operator is a unit. Its cyclic image contains the whole corresponding summand of $V$; the idempotents now give a cyclic vector of $V$.

Consequently $\mathfrak b=Qx_0$ by genericity and Nakayama, since $Qx_0$ is a $B_0$-submodule. Thus $\mathfrak b^2=x_0\mathfrak b$ (move an endomorphism to the other input) and $\ker(x_0|\mathfrak b)=S=x_0^{d-1}\mathfrak b$ (an element killing $x_0$ kills $Qx_0$). Every Jordan chain on $\mathfrak b$ has length $d$. Passing to $B_0$ extends one such chain by 1 since $x_0^d\ne0$. But [P, §4, (13) and the deduction of Theorem B] applied to this very witness gives
```math
            D+1\ge 4\sqrt p-4p^{1/4}-2 .
```
This contradicts $D+1<\sqrt{12p}$, since $(4-\sqrt{12})u^2-4u-2>0$ for $u\ge8$. This proves (2).

## 3. Returns at the maximal length

Use the switched matrix of [C, §2], writing $X=RT,\ Y=TR$, with $R:C\to B$ onto $I$, and $T:B\to C$. We have
```math
 \begin{gathered}
 T(I^{D-1})=0,\quad T_0(S)=0,\quad
 \mathfrak n^aY^b=0\quad(a+b\ge D-1),\\
 J=Y_0,\qquad J^d=0,\quad J^{d-1}\ne0 .
 \end{gathered}                                                   \tag{4}
```
Use the Jordan basis and the last-vector gauge of [C, §2]. An ordinary step goes from a chain bottom toward its top. Write $q_{ij}$ for the matrix of jumps from length-$j$ tops to length-$i$ **bottoms**. Other jumps land at a positive position $u$ in length $i$, with $u<\min(i,j)$; all jump entries belong to $\mathfrak n$. When $j=1$ the only possible jumps are to bottoms.

We refine the choice of bases at length 1. Among the length-one vectors reducing under $R_0$ into $S$, take a basis of kernel vectors and complementary socle vectors as in [C]. Require the latter to map under $R$ into $I^2$. Indeed their images are already in $\mathfrak b^2$ on the special fibre. Their obstruction in $I/I^2$ can be subtracted using $\ker R_0$, as in [C, §2]; kernel vectors in $\operatorname{im}J$ already map to zero in $I/I^2$, so only length-one kernel vectors are needed for the correction. It does not change the requisite flag properties. Changing any lift by $\mathfrak n C$ leaves this condition intact.

Consider an order $3\le l\le D-h$, $H=D-l+1$, and put
```math
    Z_{ik}=(Y^{H-1})_{\text{top }i,\text{bottom }k},\qquad
    U_{ig}=-\sum_{t<H-g}q_{it}Z_{tg},\qquad U_i=U_{ii}.           \tag{5}
```
Here $U_{ig}$ is used for every pair of positive indices. It has order at least 3 since $Z_{tg}\in\mathfrak n^2$ if $t+g<H$. All $Z$'s are in $\mathfrak n$ and $\mathfrak n^{l-1} Z=0$. We prove the following sharpening of [C, (10)]:
```math
    \text{for }2\le i<H,\ l\ge6,\qquad
                        \mathfrak n^{l-6} U_i^2=0.                \tag{6}
```
Indeed by [C, (10)] the only case left for a level algebra is $i=d,\ H=2d$. We treat this case throughout the rest of this section.

Let $m'\in\mathfrak n^{l-6}$. All indices of actual chains are at most $d$, and $Y^H$ has order at least two. From [C, (9)] and $U_d\in\mathfrak n^3$,
```math
 \begin{split}
 m'U_d^2
  &=m'Z_{dd}\sum_{k\le d} Z_{dk}U_{kd}\\
  &=-m'Z_{dd}\sum_{t<d}
            (Y^H)_{\text{top }d,\text{top }t}\, Z_{td}.            \tag{7}
 \end{split}
```
In the first line the terms $k<d$ vanish: $Z_{dk}\in\mathfrak n^2$, giving $\mathfrak n^{l-1}$ against the first $Z_{dd}$. For the second line expand (5). The sum of $Z_{dk}q_{kt}$ over $k$ becomes the indicated block on allowing also the non-bottom jumps. Those added terms are zero here. Indeed the other factors $m'Z_{dd}$ and $Z_{td}$ give $\mathfrak n^{l-3}$ together; a jump to position $u\ge1$ contributes another $\mathfrak n$ against an entry of $Y^{H-1+u}$, so use (4).

All $t\ge2$ disappear: starting at their tops adds $t-1$ steps to $H$ starting at the corresponding bottoms, and the other factors supply $\mathfrak n^{l-3}$. Write
```math
                       B_1=(Y^H)_{\text{top }d,\text{top }1}.
```
For **every constant matrix** $P_1$ on the length-one space,
```math
       m'Z_{dd}B_1 P_1 Z_{1d}= m'U_d q_{d1} P_1 Z_{1d}.            \tag{8}
```
To see this, $B_1=\sum_k Z_{dk}q_{k1}$ exactly, and $k<d$ gives zero against $Z_{dd}$ by the same order count. Replace $Z_{dd}Z_{dd}$ by $U_d$ using [C, (9)], since the other factors now supply $\mathfrak n^{l-3}$. This second use of the order-three matrix is essential. In the right member of (8), the factors before $P_1$ are in $\mathfrak n^{l-2}$, not merely $\mathfrak n^{l-3}$. Therefore only kernel or socle vectors survive on the length-one side of $Z_{1d}$, by [C, §3]. We can take $P_1$ equal to the projection onto these vectors and then pass **back** to the left member.

For a socle vector $c$ at length one, $Rc\in I^2$, so
```math
                    \mathfrak n^{l-3}Y^Hc=
                    T\mathfrak n^{l-3}x^{H-1}Rc=0
```
by (4). For a length-one kernel vector $c$, write $Rc=a_c\cdot1+\xi_c$ with $a_c=\operatorname{sc}(Rc)\in\mathfrak n,\ \xi_c\in\mathfrak n I$. The second term disappears in the same way. Denote by $e$ the bottom length-$d$ coordinate of $T_0(1)$ and set
```math
             \rho=\sum_{c}a_c(Z_{1d})_{c,*} \ \in\ \mathfrak n^3 ,
```
using just the length-one kernel vectors. Thus (7) becomes
```math
                    m'U_d^2=-m'Z_{dd}Z_{dd}e\,\rho
                            =-m'U_d e\,\rho.                     \tag{9}
```
Indeed $T x^{H-1}=Y^{H-1}T$; the length-$d$ top projection of $Y^{H-1}T(1)$ is $Z_{dd} e$ modulo $\mathfrak n^2$. A shorter input chain needs two jumps and a non-bottom input contributes a block of $Y^H$ or higher, also in $\mathfrak n^2$. The resulting errors vanish against $m' Z_{dd}$ and $\rho$, and the final replacement again uses [C, (9)].

Finally, for $m\in\mathfrak n^{l-3}$ and any length-$d$ bottom $v$,
```math
                    m\rho(v)=\operatorname{sc}(m x^{H-1}Rv)=0.   \tag{10}
```
The last assertion follows from (2) since $(l-3)+(H-1)+1=D-2$. To check the equality, use $R Y^{H-1}=x^{H-1}R$. All scalar coordinates of $R$ belong to $\mathfrak n$, so only kernel and socle tops can contribute. All tops of length at least two, and the chosen length-one socle vectors, map into $I^2$; their scalar coordinates are in $\mathfrak n\cap I^2$ by our basis convention, and [C, §3] gives $m(\mathfrak n\cap I^2)Y^{H-1}=0$. This leaves exactly the indicated row. As $m'U_d$ has entries in $\mathfrak n^{l-3}$, (9) and (10) give (6).

## 4. Two restrictions on the walks

We use the moving argument of [C, §5], imposing (6) as there. We can also impose the degree-three part of
```math
                       -\sum_{k<H-i} Z_{ik} q_{kg}               \tag{11}
```
with $l-3$ outside letters whenever $i>d$ or $g>d$. Indeed (11) is a homogeneous full power lift of order at least three, zero at these absent endpoints, and all terms vanish in every subsequent shorter truncation. The same formal expression is used before restricting to actual multiplicities. Its weight is $H$. We do not remove arbitrary words through an absent length.

Recall that elimination stops at
```math
 H+l=W-1,\quad p=aH+b_0,\quad 0<b_0<H,\qquad
                    l=3a+1+[2b_0>H],                            \tag{12}
```
with $H\ge12$. Use the caps of [A, §5]. Write $U,V$ for the two nonnegative counts of a triple from $i$ to $g$, moving respectively down and up the line. An identity means $U=V=0$. For triples whose endpoints are at least 2, every nonzero grouped contribution has the following properties, with $t=H-d$.

1. When $U=0$, it goes upwards, possibly with zero length, through $t$:
```math
                           i\le t\le g\le d.                       \tag{13}
```
Indeed this is [C, (8)] since the unique socle degree is $d$. In particular each identity occurs at $t$. By (6) there are no two consecutive identity triples.
2. When $V=0$, both endpoints are at most $d$. To check this, write $i,j,k,g$ for the vertices and $b,c,f$ for the three step weights as in [A, (12)]. Then $b+c+f=H$. Since $b+j\le H-1,\ f\le k$, the coefficient of that modified cap becomes
```math
                             [k=f][k<H-i].
```
This is up to sign exactly the cubic leading term of (11): after the jump to the bottom at $k$, the two further jumps reach the length-$i$ top in $H-1$ steps. No assertion about a particular interior factorization is needed. Indeed the whole sum with fixed exposed endpoints and fixed counts is the relation, as for (13).

We now count. First suppose $l=3a+1$. By [C, §5] there is a nonzero contribution consisting of the one outside path and $a$ triples. The total length is $w=H-2b_0\le a$ and all exposed vertices are at least $b_0\ge2$. Its outside path costs at least one, so there are at least $a+1-w$ identity triples. Between two successive identities the nonempty intervening list goes from $t$ back to $t$, costing at least two. Hence
```math
                         w\ge1+2(a-w).
```
In particular $3w\ge2a+1$. With $z'=H-3a-3/2$, we have $6w=\Delta-W+1/4-(z')^2$ and $6a=W-7/2-z'$. Substitution gives
```math
 3\Delta\ \ge\ 5W-7-2z'+6-3/4+3(z')^2\ \ge\ 5W-2,              \tag{14}
```
where the last inequality uses $z'\in\mathbf Z+1/2$.

Next suppose $l=3a+2$. Put $n=a+1,\ r=H-b_0,\ z=W-6n$; then
```math
             12r=\Delta-z^2,\qquad H=(W+z)/2,\qquad r\le a.
```
Take the nonzero crossing at the edge $H-r-1,H-r$ as in [A, §6]. All exposed vertices are at least $H-2r\ge2$. The closed walk has $r$ steps of each orientation, and two outside paths. A vertex of height at least $M=H-r$ occurs at an end of the last outside path. Let $N$ be the number of triples with $U=0$; $N\ge a+1-r\ge1$ by the outside first count. Thus $t\le d$ by (13).

A drop **above** $d$ costs extra. More precisely, measure the positive decrease of $(i-d)_+$ on each step from one exposed vertex to the next. For each triple with $U>0$ this decrease is at most $U-1$: when $V=0$ use property 2, and when $V>0$ use the net decrease. It is zero for a triple with $U=0$, and at most the first count on either outside path. The total is at least $M-d$, since the walk visits a vertex at most $d$. Consequently
```math
                      N\ \ge\ a+(M-d)-r .                         \tag{15}
```

Mark a visit to $t$ on every triple with $U=0$, keeping the linear order of the triples and allowing marks to coincide. The exterior arc from the last mark to the first passes through height at least $M$; it spends at least $M-t=d-r$ upward steps. The arc from the first mark to the last therefore has at most $2r-d$ upward steps. Each of the $N-2$ interior marked triples which is not an identity spends at least one. Between any two neighboring interior marks which are both identities, there is also at least one upward step: the intervening unmarked triples include at least one downward step and must return to $t$. If $Q'$ of the interior marks are not identities, the total upward cost is at least
```math
                 Q'+\max(0,N-3-2Q')\ \ge\ (N-3)/2 .
```
For $N=1,2$ the last bound is automatic. Hence $N\le2(2r-d)+3$. Combining with (15) gives
```math
    6r\ge a+H+d-3\ge a+3H/2-3,\qquad
    \Delta\ge \frac{11W}{6}+z^2+\frac{7z}{6}-8
                    \ \ge\ \frac{11W-49}{6},                    \tag{16}
```
using $z$ integral. For $W\ge45$ the latter bound implies $3\Delta\ge5W-2$. Together with (14) this completes the proof.
