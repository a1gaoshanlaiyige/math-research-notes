# A forced Gorenstein tangent algebra

> **导读。** 外幂估计在临界秩差一时还留下一个非零的迹。这个迹起初取在一个商空间上，直接把它改成真乘积会丢掉三阶余项。若降层理想的零化子至少二维，便可在四个孤立方向中固定两列，用另外两列上的二阶伴随矩阵恰好消掉这些余项。于是特征 223、厚度 50 的真实推前若能在四孤立方向的分支可见，切向代数必须是嵌入维数四的 Gorenstein 代数，且降层理想就是极大理想。这是必要条件，不是存在性结论。研究稿，未经同行评议。

## 1. The local problem

Use the first Frobenius test on radical-valued points of smooth commutative formal groups over a finite field of characteristic 223. All pullbacks and a genuine finite flat transfer are tested, with zero fiftieth powers of the radicals on both sides. For formal Jacobians this is pushforward on relative $K_0$. Suppose the transfer is not invisible, meaning it imposes an additional condition on tangent maps. Take a geometric split local component carrying a nonzero crossing, with **four** isolated socle directions in its special fibre.

We use

* [D: Two layers at the price of one determinant](two-layers-at-the-price-of-one-determinant.md), §§1–3;
* [C: A two-periodic complex at the bottom corner](a-two-periodic-complex-at-the-bottom-corner.md), §§1–5;
* [P: Polarizing the trace](polarizing-the-trace-excludes-three-isolated-directions.md), §§2–4, and [I: A determinant budget](a-determinant-budget-for-the-isolated-trace.md), §§2–4.

The local identities from [P] are used with one longest chain, not with any inference of a numerical bound from the three-direction case. Work over the algebraically closed residue field $k$.

In [C, (1)] write $T$ for the commutative local tangent algebra, $\mathfrak m$ for its maximal ideal, $J\subseteq\mathfrak m$ for the ideal of the lowering multipliers $c_\delta$, and
```math
 U=\mathfrak m/\mathfrak m J,\quad Z=\mathfrak m J/\mathfrak m^2J,
 \quad Y=(0:_T J).
```
Write $r$ for the generic rank of multiplication $\mathfrak m/\mathfrak m^2\to Z$ by a linear combination of the $c_\delta$. We know from [D] that
```math
 \dim U=4,\quad \dim Z\le r+1,\quad
 \dim T/A_{11}=\tfrac12\dim T\ge49,\quad
 A_1=\mathfrak m,\quad JA_i\subseteq A_{i+1}.                     \tag{1}
```
Here $A_i$ are the chain filtration ideals of [C], in particular $A_{21}=k t_0$ is a socle line.

**Theorem.** Necessarily
```math
 \dim Z=r+1,\qquad Y=k t_0,\qquad
 T\text{ is Gorenstein},\quad J=\mathfrak m,\quad
 \dim\mathfrak m/\mathfrak m^2=4,\quad A_2=\mathfrak m .          \tag{2}
```

First, equality $\dim Z=r$ would give $\mathfrak m J=y\mathfrak m$ for a general linear combination $y$ of the lowering multipliers, by Nakayama. Then $\mathfrak m J^i=y^i\mathfrak m$, so each quotient by the next such term has dimension at most four. As $\mathfrak m J^{10}\subseteq A_{11}$, the length in (1) would be at most $1+10\cdot4=41$. This proves the first equality of (2).

## 2. Four columns and the remaining trace

Use the simultaneous commutative graded coefficient ring of [C, §2], writing $f$ for its cubic with $f^6\ne0$; all spaces and maps below carry the indicated scalar extension. Neither cancellation by $f$ nor freeness of a kernel is assumed. Let $O$ be the four-dimensional isolated quotient. With the notation of [C, §§2–4] put
```math
 \begin{gathered}
 \alpha:O\to\mathfrak m,\quad c\in J,\quad
 L:T\to O,\quad P:O\to T,\quad
 w=L(t_0),\quad a=\alpha(\eta),\quad M=a-f,\\
 \pi:T\to k,\quad\pi(t_0)=1,\quad L_0=L-w\pi,\qquad
 G=\Theta-(N1)\pi N .
 \end{gathered}
```
We write elements of $T$ also for their multiplication operators. The functional $\pi$ is first chosen over $k$. The identities we use are
```math
 \begin{gathered}
 \alpha(w)=-cN1,\quad cP=0,\quad c N(\mathfrak m)=0,\quad
 P(o)=N(\alpha(o))+t_0\phi(o,x),\\
 M=PL+Gc\quad\text{on }T,\qquad
 M=\alpha L_0 N+cG\quad\text{on }\mathfrak m,\qquad
 Pw=-f t_0 .                                                       \tag{3}
 \end{gathered}
```
These are [C, (5),(7),(9)–(11)]; $N$ is balanced on $\mathfrak m$, i.e. $zN(t)=tN(z)$ there. In particular
```math
                   a N(t)=tP(\eta)\qquad(t\in\mathfrak m).         \tag{4}
```
In this section the fifth coordinate in the column space $O\oplus k$ is needed even when we only take the trace on $Z$.

Let $A=[\,\alpha\ \ c\,]\bmod\mathfrak mJ$, mapping to $U$, and $B$ its counterpart obtained by projecting $[\,\alpha\ \ c\,]$ to $Z$, using any linear projection of $\mathfrak m$ agreeing with reduction on $\mathfrak mJ$. Write $\iota:Z\to\mathfrak mJ$ for a linear section. As in [D, §3] we have $f^i\in I_i(A)$ for $i\le4$, where $I_i$ denotes the ideal of $i$-rowed minors. Use the corrected column
```math
           K(t)=(-L_0 N(\iota t),-\operatorname{res}G(\iota t)).
```
Here $\operatorname{res}$ takes the scalar term in $T$. By (3),
```math
 \begin{split}
 AK&=0,\qquad f1_Z=BK+C,\\
 C(t)&=-c(G(\iota t)-\operatorname{res}G(\iota t))
                                      \bmod\mathfrak m^2J .
 \end{split}                                                       \tag{5}
```
Indeed $M\mathfrak mJ\subseteq\mathfrak mJ$ and $a\mathfrak mJ\subseteq\mathfrak m^2J$. The minors of order $r+1$ of $C$ vanish by the same linear-family argument as in [D, §3].

Put $v=\dim Z=r+1\le5$. In the determinant of $C=f1_Z-BK$, multiply by $f^{6-v}$. All terms with at least two columns from $BK$ vanish by [D, (5)]: $f^{6-j}\bigwedge^j(BK)=0$ for $2\le j\le v$. Thus
```math
                       f^6=f^5\operatorname{tr}(BK).              \tag{6}
```
Put $n=N1-\operatorname{res} N1$, and let a bar on $\mathfrak mJ$ denote reduction to $Z$. The column
```math
 W=(w,\operatorname{res} N1)
 \quad\text{satisfies}\quad AW=0,\qquad BW=-\overline{cn}.
```
The contraction in [D, §2] gives $f^4 W\wedge K(t)=0$. Apply the covector $-\pi P\operatorname{pr}_O$. Its value on $W$ is $f$, and its value on $K(t)$ is
```math
   \pi P L_0 N(\iota t)=\pi(a N(\iota t))=\pi(P(\eta)\,\iota t)
```
by (3)–(4), since $P L_0 N$ on $\mathfrak m$ is $M N+f t_0\pi N$. Applying $B$ and taking the trace in (6) proves
```math
                 0\ne f^6=-f^4\pi\big(P(\eta)\,
                                    \iota(\overline{cn})\big).     \tag{7}
```
The section cannot simply be omitted. In fact $P(\eta)cn=0$ by (3). Thus (7) gives
```math
                        f^4 P(\eta)\,\mathfrak m^2J\ne0 .         \tag{8}
```

## 3. Multiplication seen from the isolated space

Write $B_o$ for the multiplication operator by $o$ in the isolated product of [C, §2], distinct from the projection matrix $B$ of §2. We have
```math
       LP=B_\eta-f1_O,\qquad PB_\eta=aP,\qquad
       \operatorname{tr}B_\eta=\operatorname{tr}B_\eta^2=0 .        \tag{9}
```
Indeed [P, (9)] gives $B_\eta-f1_O=E\alpha+w\phi(-,x)$, which equals $LP$ by [C, (7),(10)]. Multiply by $P$ on the left and use (3). For the trace equalities, [I, (7)–(8)] with $u=e=4,\ h=1$ gives trace parameter zero and the power sums as asserted.

For $z\in\mathfrak m$, let $D(z)=L z P$ on $O$. We claim
```math
             D(z)=B_{E(z)}+\rho(Nz)1_O,\qquad f\rho(Nz)=0,        \tag{10}
```
where $\rho(t)=\phi(\psi t,x)$. Here $\psi:T\to S_V$ is the identification with the active socle and $E(z)=L N(z)$. We give the calculation to keep track of the scalar summand.

Denote the first-order multiplication by a socle vector $s$ by $D_s$ as in [C]. For $v\in V$ of tangent class $[v]$, we have
```math
                  \operatorname{pr}_O D_{\psi t}v=L(t[v]).
```
Indeed write $\psi t=xy$ with $y\in V$, using $S_V\subseteq V^2=xV$. If $P_v x=v$ for a special endomorphism $P_v$ of $V$, then $yv=P_v(xy)=\psi(t[v])$. In the augmented first-order deformation group the product of the three lifts in either order. Changing the lift of the intermediate special product adds a special product of radical vectors in the first correction, with zero isolated projection. This proves the formula.

Now put $t=Nz$, so $ct=0$. In $[D_o,D_{\psi t}]x$, the active output of $D_{\psi t}x$ is in $V^2$, hence the first term has isolated projection $B_o L(t)$. The second has projection $L(t\alpha(o))$, since an active socle multiplier on external socle has no isolated projection. By balance and (3) this is $L(zP(o))$. The right hand side of the commutator in [C, (3)] has isolated projection $-\rho(t)o$. This proves the first formula in (10). Apply it to $w$: we have $D(z)w=0$ by (3), and $B_o w=0$ by [C, (5)]. Thus $\rho(Nz)w=0$, which gives the second formula upon applying $-\pi P$.

The polarized trace [P, (7)] now gives $f\operatorname{tr}D(z)=0$. In addition,
```math
  D(z)B_\eta=B_\eta D(z)=D(az),\qquad
  D(z)D(u)=D(zu)(B_\eta-f1_O) \quad(u,z\in\mathfrak m).            \tag{11}
```
These follow from $PLP=MP,\ cP=0$ and (9). In particular, for every $D$ in the span of $B_\eta$ and all $D(z)$,
```math
                        f\operatorname{tr}D
                     = f\operatorname{tr}D^2=0.                   \tag{12}
```
The identities are linear in the inputs $z,u$ separately, so substitution of scalar-extended elements such as $az$ is legitimate.

## 4. A two-column adjugate

Suppose $\dim Y\ge2$. Choose a two-dimensional ideal $Y_0\subseteq Y$ containing $k t_0$, by taking a socle line in $Y/k t_0$. Let $P'$ be $P$ followed by reduction modulo $Y_0$. Use the two columns $X_1,X_2$ of $L|_{Y_0}$ in a basis starting with $t_0$. By (3)
```math
         P' X=0,\qquad f^2\in I_2(X),\qquad X=[\,X_1\ \ X_2\,],
```
since $P X$ on these inputs is the inclusion times $M|_{Y_0}$, triangular with diagonal $-f$.

For each $D$ in (12), $DX=X R$ for a strictly triangular two-by-two matrix $R$: indeed on $Y_0$, $D(z)L=L z M$ and $B_\eta L=L a$ by (3),(9). We show
```math
                             f^2 P'D^2=0 .                       \tag{13}
```
Here is a division-free argument. Put $Q=1+tD$ with $t$ a formal variable, and fix a volume form on $O$. For a row $\lambda$ of $P'$ and a two-rowed minor $\Delta$ of $X$, the row $\Delta\lambda$ is a linear combination of
```math
                         \det(X_1,X_2,v,-).
```
Indeed let $v_1,v_2$ be the complementary coordinate vectors giving that minor up to sign. Expand the contraction by $\lambda$ of the wedge of $X_1,X_2,v_1,v_2$; the first two contractions vanish. Since $QX_1\wedge QX_2=X_1\wedge X_2$, we have
```math
  (\det Q)\det(X_1,X_2,v,Q^{-1}u)
                       =\det(X_1,X_2,Qv,u).
```
Thus $(\det Q)f^2P'Q^{-1}$ has degree at most one. Its quadratic coefficient is
```math
   f^2P'\left(D^2-(\operatorname{tr}D)D+
         \tfrac12((\operatorname{tr}D)^2-\operatorname{tr}D^2)1_O\right),
```
which gives (13) by (12). No basis extending the columns of $X$ was used.

## 5. Paying for the error

The operators $D(z),B_\eta$ commute by (11). Polarizing (13) annihilates their mixed product as well. On the quotient $T/Y_0$ we have
```math
              P'D(z)=z(a-f)P',\qquad P'B_\eta=aP'.
```
Consequently $f^2 z^2(a-f)^2P'=f^2 z(a-f)aP'=f^2 a^2P'=0$. Multiply the second equation by $z$ and the third by $z^2$, and take the second difference. This gives $f^4 z^2 P'=0$. Polarizing once more,
```math
                     f^4\mathfrak m^2 P(O)\subseteq Y_0 .
```
Multiplication by $J$ contradicts (8). We conclude $Y=k t_0$.

Since $\operatorname{soc}T\subseteq Y$, the socle is this same line. A linear functional nonzero there gives a perfect multiplication pairing on $T$: every nonzero ideal contains a socle line. Thus $T$ is Gorenstein, and $J^\perp=Y$, since orthogonality to an ideal means its product ideal lies in the kernel of the functional. Hence $T/J$ has dimension one, so $J=\mathfrak m$ and (1) gives the embedding dimension. Finally [C, (2)] leaves room only for its term at $i=0$, so $J\subseteq A_2$. This proves (2). $\square$
