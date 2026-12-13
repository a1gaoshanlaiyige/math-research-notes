# A two-periodic complex at the bottom corner

> **导读。** 把最长链的首、末各去掉一条直线，原先只在分次上相对的两个算子就组成一个二周期复形。每个微分都对切向代数线性，但给出的同伦只对系数环线性。后者仍足以限制降层理想的零化子：特征 223、厚度 50、四个孤立方向的真推前若可见，零化子至多四维。由此，沿连续分次从单位出发的所有乘积，总计也至多占四维。本文给出必要条件，未判定最小厚度。研究稿，未经同行评议。

## 1. The setting

Consider the first Frobenius test for smooth commutative formal groups, using all pullbacks and a genuine finite flat transfer on radical-valued points of finite algebras over a finite field. Both radicals have zero fiftieth power and the characteristic is 223. For formal Jacobians the transfer is pushforward on relative $K_0$. We are interested in a non-invisible transfer, i.e. one imposing a further condition on tangent maps.

Assume we have a geometric split local component carrying the nonzero crossing, with exactly four isolated socle directions in the special fibre. Use [D: Two layers](two-layers-at-the-price-of-one-determinant.md), §1. Over the algebraic closure $k$ write
```math
 \mathfrak b=V\oplus V',\quad VV'=0,\quad
 S=\operatorname{ann}_{B_0}\mathfrak b,\quad S_V=S\cap V,\quad
 O=S/(S\cap\mathfrak b^2),\qquad \dim O=4.
```
Here $\mathfrak b$ is the radical of the special algebra $B_0$, $V$ the active indecomposable ideal, $x$ the distinguished element of $V$. We have just one longest chain, of length $23$, and
```math
 V^2=xV,\quad S_V=\ker(x|_V)\subset V^2,\qquad
 T=V/V^2,\quad 1=[x],\quad \mathfrak m=\operatorname{rad}T .
```
The regular action on the tangent space by the endomorphisms of $V$ makes $T$ a commutative local algebra. Put
```math
 A_j=\operatorname{im}\big(\ker(x^{23-j}|_V)\to T\big),\qquad
 H_j=A_j/A_{j+1},\qquad J=(c_\delta:\delta\text{ of type II}).
```
The $c_\delta$ are the lowering multipliers recalled below. We have
```math
 \begin{gathered}
 A_0=T,\quad A_1=\mathfrak m,\quad A_{21}=k t_0,\quad A_{22}=0,
 \qquad JA_i\subseteq A_{i+1},\\
 \psi:T\xrightarrow{\sim} S_V,\quad
 \psi(A_i)=S_V\cap V^{i+2},\quad \psi(t_0)=x^{23}.
 \end{gathered}                                                    \tag{1}
```
In particular $t_0$ is in the socle of $T$.

**Theorem.** There is a two-periodic complex on $T/k t_0$ and $\mathfrak m$, with scalar extension to the simultaneous coefficient ring. A multiplication by an element of $T$ with nonzero scalar coefficient in degree three is null-homotopic over that ring. The explicit homotopy and a factorization before passage to the quotient give
```math
 \sum_{i=0}^{21}\dim\big((J^i+A_{i+1})/A_{i+1}\big)
 \ \le\ \dim\operatorname{soc}T
 \ \le\ \dim(0:_T J)\ \le\ 4 .                                    \tag{2}
```
In particular $J^4\subseteq A_5$. If the image of $J$ in $H_1$ has dimension three, then $J^2\subseteq A_3$. The sum counts only products in precisely the indicated grades.

The local inputs, with no extension of earlier numerical exclusions to larger numbers of isolated directions, are:

* [B: The bottom corner](the-bottom-corner-and-a-nonprincipal-tangent-algebra.md), §§2–4;
* [E: An embedding-dimension cost](an-embedding-dimension-cost-for-isolated-directions.md), §§2–4;
* [P: Polarizing the trace](polarizing-the-trace-excludes-three-isolated-directions.md), §§2–4;
* [I: A determinant budget](a-determinant-budget-for-the-isolated-trace.md), §§1–4.

The hypotheses for (1), including the invertible type I pair, are supplied by [D] and [I], and the one-longest-chain identities apply because that chain count has already been proved. In particular [E, (2)] gives (1); [B, (2)] supplies its compatible identifications of opposite grades.

## 2. A scalar and two projections

All special-fibre spaces in homogeneous identities are extended to the commutative graded ring $R_*$ of [E, §2], chosen with $f^6\ne0$ by [I, §4]. The scalar $f$ has coefficient degree three. Entries of degree one can be read on type II directions; identities of degrees two and three can be tested by the paired and one-slot evaluations there. They need not be polynomial identities on arbitrary individual deformations.

Identify $O$ with a linear complement in $S\cap V'$. Use adapted lifts as in [P, §§1–2], choosing the lift of $x^{23}$ to be $\hat x^{23}$, where $\hat x$ is the lift of $x$. This is allowed in a power-adapted basis: $x^{23}$ is nonzero in the last radical power and we may choose it as a basis vector there. The isolated scalar adjustments are unchanged. On a type II direction, the augmented first-order deformation kills the twenty-fifth power of the target radical.

For $z\in S,\ v\in\mathfrak b$, write $D_z v$ for the first coefficient of the product of their lifts. We use the following identities of [P, §§2–3], which require only the single longest chain and the nonzero scalar, not the restriction to three isolated directions. The operator $D_z$ is $B_0$-linear, is symmetric on $S$, preserves $V^2,(V')^2$, and sends $V$ into $V+(S\cap V')$. In active tangent and active socle coordinates its multiplier is
```math
 A(\psi t)=ct,\qquad A(o)=\alpha(o)\in\mathfrak m\quad(o\in O),
                 \qquad A(S\cap(V')^2)=0 .
```
Here $c$ represents $c_\delta$, and $A$ takes all its values in $\mathfrak m$. In particular $D_z\psi t=\psi(A(z)t)$. With the quadratic representative $\phi(z,v)$ of the scalar correction we have
```math
 [D_z,D_{z'}]v=\phi(z,v)z'-\phi(z',v)z,\qquad
               A(D_z z')=A(z)A(z') \quad(z,z'\in S).              \tag{3}
```
The product on $O$ is denoted by $B_o o'$.

Put $z_0=\psi t_0=x^{23}$. Write
```math
 \sigma=D_{z_0}x,\quad w=\operatorname{pr}_O\sigma,\qquad
 D_{z_0}v\ \longmapsto\
       (w\operatorname{res}t,Nt)\quad(v\in V,\ t=[v]\in T)
                                                                    \tag{4}
```
in the coordinates $S/(S\cap(V')^2)=O\oplus T$, the second via $\psi$. Indeed $D_{z_0}v$ lies in $S$ by the power cutoff. Formula (4) follows from [E, §4], since $x^{22}v=x^{23}\operatorname{res}t$. By [P, (5)–(6)] and [E, (8)],
```math
 B_o w=0,\quad A(\sigma)=\alpha(w)+cN1=0,\quad
           cN(\mathfrak m)=0,\quad \phi(\sigma,x)=-f.              \tag{5}
```
We write $N1=N(1)$. The separate raising maps $N_\delta$ satisfy [B, (7)–(8)]
```math
 N_\delta(\mathfrak m)\subseteq\mathfrak m,\qquad
 N_\delta(t)u=N_\delta(u)t,\qquad
 N_\delta(tu)\equiv uN_\delta(t)\pmod{k t_0}
                           \quad(t,u\in\mathfrak m).              \tag{6}
```
The first inclusion here uses nonprincipality: otherwise a unit among the $N_\delta(t)$ would force $\mathfrak m=(t)$ by the middle identity. Nonprincipality is known from [I, (1)].

Define two more maps
```math
      L(t)=\operatorname{pr}_O D_{\psi t}x,\qquad
      P(o)=\psi^{-1}\operatorname{pr}_V D_\sigma o .
```
Thus $L(t_0)=w$. Since $B_w=0$, $D_\sigma o$ has no isolated output. By multiplicativity in (3), $cP=0$.

## 3. The missing composition

First we show
```math
   \phi(z_0,x)=0,\qquad N(cu)=-t_0\rho(u),\qquad
   P(o)=N(\alpha(o))+t_0\phi(o,x),\qquad
                       \rho(u)=\phi(\psi u,x).                    \tag{7}
```
Use $[D_o,D_{z_0}]x$ in (3). Its isolated output is zero: $D_o\sigma$ gives $B_o w=0$, and $D_{z_0}D_o x$ gives zero because $\alpha(o)$ has zero residue and $D_{z_0}$ kills the external socle. The latter assertion follows by symmetry from $D_z\psi t_0=\psi(A(z)t_0)=0$ for $z\in S$. Thus $\phi(z_0,x)o=0$ for all $o$, proving the first equality. The active projection of the same commutator gives the formula for $P$. In the commutator with $o$ replaced by $\psi u$, the term $D_{\psi u}\sigma$ is zero by $A(\sigma)=0$, and projection of the other term gives the formula for $N(cu)$.

Let $C:T/k t_0\to\mathfrak m$ denote multiplication by $c$, and $\bar N:\mathfrak m\to T/k t_0$ the reduction of $N$. Equations (5)–(7) give the complex
```math
      \cdots\xrightarrow{\bar N} T/k t_0
           \xrightarrow{C}\mathfrak m\xrightarrow{\bar N}
                         T/k t_0\xrightarrow{C}\cdots .           \tag{8}
```
Both maps are $T$-linear. In (7) the unprojected composition need not have been zero, so removing the line is important.

## 4. A common homotopy

Set $\eta=\operatorname{pr}_O D_\sigma x$ and $a=\alpha(\eta)\in\mathfrak m\otimes R_3$. Choose $b\in V\otimes R_2$ such that $xb=\operatorname{pr}_V D_\sigma x$, possible since $A(\sigma)=0$. Write $D'=D_\sigma-m_b$, subtracting special multiplication by $b$. This does not change its commutator with any $D_z$. We have $D'x\in S\cap V'$, and $x D'v=vD'x=0$ for every $v\in V$. Hence $D'V\subseteq S$ and $D'V^2=0$. In the two coordinates of (4) put
```math
                       D'v\longmapsto (E(t),\Theta(t)).
```
In particular $\Theta(1)=0$. On the external socle $D'=D_\sigma$.

Read $[D_{\psi u},D']x$ in its active socle coordinate. The first term gives $a u$: $D_{\psi u}\eta=\psi(a u)$, and the deep external part contributes zero. For the second, the active part of $D_{\psi u}x$ gives $\Theta(cu)$ and its external socle gives $P L(u)$. Equation (3), followed by (7), now gives
```math
   (a-f)u=P L(u)+G(cu),\qquad
   G=\Theta-(N1)\pi N,                                           \tag{9}
```
where $\pi:T\to k$ is any linear functional with $\pi(t_0)=1$. Indeed the extra term before absorbing it into $G$ is $(N1)\rho(u)$. This identity is on the **whole** algebra $T$.

For the other half of the homotopy we use, on $t\in\mathfrak m$,
```math
                   E(t)=L N(t),\qquad
                 (a-f)t=\alpha E(t)+c\Theta(t).                   \tag{10}
```
To verify the first identity compare the two associations of $\hat x^{23}\tilde v\hat x$ in the quadratic test of [E, §4]. For the final multiplication, no special product by $x$ or $v$ has isolated projection, including a scalar times either active vector. Thus only the two first corrections contribute. In the order starting with $\hat x^{24}$ we obtain $E(t)$; in the other order (4) gives $L N(t)$, since $\operatorname{res}t=0$. A deep external socle vector has zero isolated output against $x$: represent it by external products, group one factor with $x$ first, and use augmentation. A change of the lift contributes only a special multiple of $x$.

The second identity is [E, (6)]. To identify the quadratic difference there with $\Theta(t)$, let $P_v$ be an endomorphism of $V$ carrying $x$ to $v$. In the difference between the active projections of $\hat x^{24}\tilde v$ and $P_v$ applied to the corresponding projection at $x$, all special multiplications cancel, including the scalar term. The paired corrections give
$\operatorname{pr}_V D_\sigma v-P_v\operatorname{pr}_V D_\sigma x$.
The second term is $P_v(xb)=vb$, as required.

Let $\bar G:\mathfrak m\to T/k t_0$ be the restriction and projection of $G$, and let $U:T/k t_0\to\mathfrak m$ be induced by $\alpha(L-w\pi)$. Write $M$ for multiplication by $a-f$. Reduction of (9) via (7) gives the first of
```math
        M_{T/k t_0}=\bar N U+\bar G C,\qquad
                M_{\mathfrak m}=U\bar N+C\bar G .                 \tag{11}
```
Here $P(w)=-f t_0$ by (9) at $u=t_0$. For the second equality expand the right hand side and use $\alpha(w)+cN1=0$; what remains is (10). This proves the homotopy assertion. We claim only $R_*$-linearity of the two homotopy maps and do not invert $f$.

## 5. The annihilator and the grade count

Put $Y=(0:_T J)$. On $Y$, (9) reduces to $M=P L$, a factorization through four coordinates. If $\dim Y\ge5$, use five columns and the corresponding rows in a basis of $Y$ adapted to $\mathfrak m^iY$, extending the row functionals to $T$. The determinant on the left is $(-f)^5$, since $a$ acts strictly triangularly. The right determinant vanishes, contradicting $f^6\ne0$. This proves the last bound of (2). The middle bound is immediate.

For the first bound let $D=\operatorname{soc}T$. Every $N_\delta$ carries $D$ into $D$: apply (6) to $t\in D$ and arbitrary $u\in\mathfrak m$. We use the reflected isomorphisms $H_j\simeq H_{21-j}$ of [B, (2),(6)]. They identify each map of $c_\delta$ with the opposite map of $N_\delta$, with intermediate double identifications acting by a common unit of $T$. Starting at $1\in H_0$, the corresponding opposite input is a nonzero multiple of $t_0$. After $i$ steps the span of all results from this input therefore has dimension
```math
                   \dim((J^i+A_{i+1})/A_{i+1}).
```
Indeed the intermediate units commute with each multiplication and are the same for all words of length $i$; arbitrary coefficients in the ideal products reduce to scalars because $\mathfrak m J^i\subseteq A_{i+1}$. Each opposite output belongs to the grade at $21-i$ of $D$ for the induced filtration, by (6). Summing these dimensions proves (2). Finally a nonzero contribution at $i$ requires nonzero contributions at all smaller indices by $J A_j\subseteq A_{j+1}$, giving both stated inclusions. $\square$
