# A product of two powers kills the stationary scalar

> **导读。** 已有的迹同余给出一个看似可行的大秩分支。本稿证明，没有孤立方向时，这个分支中真正决定重复停步的标量总是零。关键是让两个不同高度的幂相乘：它们的积早已为零，逐项读出却会给出一个非零的零化理想元素。为了排除标量坐标的干扰，需要把三线性张量切成真正的一阶变形，而不是任选一个近似变形。研究稿，未经同行评议。

## 1. Statement and inputs

Let $p\ge4096$ be a prime and put
```math
 W=\lceil\sqrt{12p}\rceil,\quad D=W-2,\qquad \Delta=W^2-12p\le W-4.
```
Use the first Frobenius test on commutative smooth formal groups over a finite field of characteristic $p$, retaining all pullbacks and one finite flat transfer on radical-valued points, with the $D$-th powers of both radicals zero. Invisibility means the transfer gives no extra condition on tangent maps. In the formal Jacobian case this is ordinary pushforward on relative $K_0$.

We use the following earlier calculations:

* [R: *Long stationary runs or an exact pair of zero divisors*](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §§1–6;
* [T: *A trace congruence for short transfers*](a-trace-congruence-for-short-transfers.md), §§2–5;
* [C: *A necessary resonance for the shortest level transfer*](a-necessary-resonance-for-the-shortest-level-transfer.md), §2.

After passing to a geometric local component, use $A\to B$ with radicals $\mathfrak n,I$ and common residue field $k$, algebraically closed. Write $B_0=B/\mathfrak nB,\ \mathfrak b=\operatorname{rad}B_0,\ S=\operatorname{ann}_{B_0}\mathfrak b$. At a stopping order in [R], with active indecomposable ideal $V$, one has
```math
 \begin{gathered}
 \mathfrak b=V\oplus V',\qquad VV'=0,\qquad S_V=S\cap V,\\
 \hat x\in I,\quad x=\hat x\bmod\mathfrak nB\in V,\qquad
 x^d\ne0,\quad V^{d+1}=0,\qquad t=H-d,\\
 l=3a+2,\quad H+l=D+1,\quad
 p=(a+1)H-r,\quad W=H+3(a+1),\\
 12r=\Delta-(W-6(a+1))^2,\quad
 H\ge6r+2,\qquad 2\le t\le2r,\qquad H>90 .
 \end{gathered}                                                    \tag{1}
```
We assume there are no isolated directions in this component:
```math
                                S\subseteq\mathfrak b^2 .
```
Use the enlarged switch $m_{\hat x}=\mathcal R T,\ Y=T\mathcal R$ of [R, §2], the length-$i$ bottom jump $q_{ij}$ from a top of length $j$, and
```math
  Z_{ij}=(Y^{H-1})_{\mathrm{top}\ i,\mathrm{bottom}\ j},
          \qquad U_i=-\sum_{j<H-i}q_{ij}Z_{ji}.
```
Every $U_i$ has order at least three. Take
```math
             m=m_0\beta,\quad m_0\in\mathfrak n^{l-6},\quad
           \beta\text{ an entry of }U_i\text{ for some }i\ge2,   \tag{2}
```
and an arbitrary $k$-linear functional $\lambda:A\to k$. As in [T, §2], the entrywise evaluations $\lambda(m U_j)$, $2\le j\le H-2$, act on the respective socle quotients $C_j$ of [R, (1)] by a common element of $Q=\operatorname{End}_{B_0}(V)$. Its image in $Q/\operatorname{rad}Q=k$ is the stationary scalar $f$.

**Theorem.** Under these assumptions $f=0$ for every (2) and every $\lambda$.

In particular every stopping order here must satisfy the large-multiplicity conclusion [R, (3)–(4)], not just its rank consequence. Every evaluated stationary slot supplied by a second stationary slot acts through the radical. This does not say that two arbitrary first-order deformations cannot produce an invertible pair. Nor does it rule out long products of radical endomorphisms when the multiplicities are large.

## 2. What a nonzero scalar would supply

Suppose $f\ne0$. By [R, §§3–4] and [T, (2)] we have
```math
  Qx=V,\quad xV=V^2,\quad\ker(x|_V)=S_V\subseteq V^t,\qquad
   b:=\dim(V/V^2)\ge(1-6/H)p/r.                                 \tag{3}
```
In particular $b>d$: indeed $p\ge (W^2-W+4)/12,\ r\le(W-4)/12$, so $b\ge(1-6/H)W$; also $2H=W+(W-6(a+1))\le W+\sqrt W$ and $W\ge222$.

Identify $\mathcal T=V/V^2$ with the image of $Q$ acting regularly there by sending 1 to the class of $x$. This is a commutative local algebra, with maximal ideal $\mathfrak m$. Write $\mathcal T_j$ for the image of $\ker(x^j|_V)$; these are ideals. Write $G_j=\mathcal T_j/\mathcal T_{j-1}$ and $h_j=\dim G_j$. We have
```math
  h_j=h_{H-j},\quad h_d=h_t=1,\quad
    \mathcal T_{t-1}=0,\quad \mathcal T_{d-1}=\mathfrak m .
                                                                    \tag{4}
```
The length-$j$ active multiplicity space is identified with $C_j$ by
```math
  \eta_j:G_j\xrightarrow{\ \sim\ }
       (S_V\cap V^j)/(S_V\cap V^{j+1}),
                      \qquad [v]\mapsto [x^{j-1}v] ,
```
using representatives killed by $x^j$.

There is a $Q$-linear isomorphism $\psi:\mathcal T\to S_V$ from a type I direction in an invertible pair of [R, §4]. More precisely a type I direction $\mu$ here means an augmented first-order direction killing $I^{H+1}$. For directions used below define
```math
   z_\mu=\epsilon^{-1}\hat x^{H-1},\qquad
   \Sigma_\mu(u)=z_\mu v,\quad u=v\bmod V^2,\ v\in V .
```
All first-order formulas are read in the appropriate base change to $k[\epsilon]/\epsilon^2$; division means taking the coefficient when the special value is zero. The special value of $\hat x^{H-1}$ is zero by (1). We have $z_\mu\mathfrak b^2=0$, and $\Sigma_\mu$ is a $Q$-linear map into $S_V$. For one fixed direction $\mu_*$ this is $\psi$. Thus
```math
   \Sigma_\mu(u)=\psi(M_\mu u),\qquad M_\mu\in\mathcal T,\qquad
                  \psi(\mathcal T_j)=S_V\cap V^{H-j}.             \tag{5}
```
For the filtration equality take $x^j v=0$, extract the coefficient of $\hat x^j\tilde v$ first, and multiply by $x^{H-1-j}$. The coefficient is radical by augmentation. This gives inclusion, and equality follows by (4) and dimensions.

## 3. The three-linear form

Choose a free basis lifting 1 by 1 and a basis of $\mathfrak b$ into $I$, adapted to $V,V'$, the socles and the powers, with lifts in the corresponding powers of $I$. Denote the first coordinate by $\operatorname{sc}$. Apply $\lambda$ to vectors coefficient by coefficient. For $v\in\mathfrak b$ let $\tilde v$ denote the indicated linear lift. Define $D_\delta(v,w)$ as the first-order correction to the product for the chosen lifts in a direction $\delta$.

The form
```math
                (c,e,g)\longmapsto\lambda(m c e g),
                       \qquad c,e,g\in\mathfrak n,               \tag{6}
```
belongs to the tensor cube of the space of type II directions of [C, §2]. Indeed each slice with two arguments fixed is of that type by (2), since $m_0ce\in\mathfrak n^{l-4}$. Extend bases in each slot to get the tensor assertion. Each such direction kills $\mathfrak n\cap I^2$, in particular $\mathfrak n^2$, and in its augmented base change $I^H$ vanishes. For $c$ fixed, express the resulting form on the last two variables as $\sum\delta\otimes\delta'$ with both directions of type II; the sum throughout this calculation is for that $c$.

In this base change lifts of radical vectors are taken in the augmentation ideal. The initial lift $\hat x$ need not be among these: for powers of positive degree with zero special product at the top, a first-order scalar must be checked. We will do so explicitly. In particular in $\hat x^d\tilde v$ it contributes $d x^{d-1}v$ times a scalar, so replacing $\hat x$ by an augmentation-ideal lift would matter in general. We keep the given $\hat x$.

For $s\in S$, multiplication by a lift in $I^2$ gives the $B_0$-endomorphism of $\mathfrak b$ sending $v$ to $D_\delta(s,v)$, by associativity. Project its restriction to $V$ back onto $V$, giving $P_s^\delta\in Q$. Changing that lift inside $I^2$ adds multiplication by a radical vector, acting by zero both on $\mathcal T$ and on $S_V$. For $s=\psi(u)$ its action on either of these two modules is multiplication by
```math
                   c_\delta u,\qquad c_\delta\in\mathcal T .
```
Indeed take $c_\delta$ for $\psi(1)$, then use $D_\delta(\psi(u),\psi(1))=D_\delta(\psi(1),\psi(u))$ and (5). If $u\in\mathcal T_j$, take a lift of $\psi(u)$ in $I^{H-j}$. Multiplying by $\hat x^j$ gives zero. Equivalently $x^{j-1}P_{\psi(u)}^\delta(x)=0$ for $j\ge t$, using an augmentation-ideal lift of $x$ for this argument. Thus
```math
                c_\delta\mathcal T_j\subseteq\mathcal T_{j-1}
                    \quad(t\le j\le d),\qquad c_\delta\in\mathfrak m .
                                                                    \tag{7}
```

## 4. A balanced operator

Write
```math
       G_\delta(v)=\operatorname{pr}_V
                 \epsilon^{-1}(\hat x^d\tilde v),\qquad v\in V .
```
This is the projected socle operator for the lift $\hat x^d$ of $x^d$, hence belongs to $Q$. Its image is killed by $x^{t-1}$ since $I^H=0$ in the deformation. By (4) it has zero tangent action. Its unprojected values have external part in $S\cap V'$, since $V'V=0$. In particular
```math
    \chi=\hat x^{d+1}\in\mathfrak n B,\qquad
                  \delta(\chi)\in\mathfrak b^2 .                 \tag{8}
```
Here $\delta$ is applied to each coordinate. The use of $\hat x$ rather than $\tilde x$ in the final factor of $\chi$ can add a scalar multiple of $x^d$, harmless in (8).

Choose $r_\delta\in V$ with $x r_\delta=G_\delta(x)$. Then $G_\delta(v)-r_\delta v$ is killed by $x$, since $G_\delta\in Q$, and it kills $V^2=xV$. Therefore
```math
           G_\delta(v)=r_\delta v+\psi(N_\delta u),
               \qquad u=v\bmod V^2,\qquad N_\delta(1)=0 .         \tag{9}
```
For $u,u'\in\mathfrak m$,
```math
                         N_\delta(u)u'=N_\delta(u')u .           \tag{10}
```
In fact take representatives $v,v'$ killed by $x^{d-1}$, possible by (4). Extract the coefficient of $\hat x^{d-1}\tilde v$ and project to $V$, calling it $z$. Then $xz=G_\delta(v)$. Writing $v'=P x$, the active coefficient of $\hat x^{d-1}\tilde v\tilde v'$ is $zv'=P G_\delta(v)$. In (9) write $v=Q_vx$ and $r_\delta=L x$; then both $P(r_\delta v)$ and $Q_v(r_\delta v')$ are $P Q_v L(x^2)$, since all these operators commute on $V^2$ by [R, §4]. Interchanging the two representatives proves (10).

It follows for every two type II directions and $u\in\mathcal T_t$ that
```math
                           c_{\delta'}N_\delta(u)=0 .           \tag{11}
```
Indeed $\mathcal T_t$ is one-dimensional, hence annihilated by $\mathfrak m$. If $N_\delta(\mathfrak m)\subseteq\mathfrak m$, use (10) directly. Otherwise $N_\delta(y)$ is a unit for some $y\in\mathfrak m$, and (10) shows $\mathfrak m=(y)$. In this case $\mathcal T=k[y]/(y^b)$. The element $N_\delta(u)$ is killed by $\mathfrak m^2$ by (10). Every $c_{\delta'}$ lies in $\mathfrak m^2$: otherwise multiplication by it has rank $b-1$, but (7) gives $c_{\delta'}^{d-t+1}=0$, impossible for a generator of $\mathfrak m$ by (3). This proves (11).

## 5. Eliminating the scalar coordinate

For the fixed $c\in\mathfrak n$ of §3 and $v\in V$ put
```math
                         F_v=\lambda(m c\operatorname{sc}
                                       (\hat x^d\tilde v)).
```
We claim that
```math
                         \lambda(m c\operatorname{sc}\chi)
                                      =F_x=0 .                    \tag{12}
```
For the first equality, $\hat x-\tilde x\in\mathfrak nB$. The scalar coordinates of $\hat x^d$ times each basis vector lie in $\mathfrak n\cap I^2$ (subtract the other lifted terms, whose special contributions are in degree at least two). The cross terms therefore vanish by (6).

For the second equality compare $\hat x^d\tilde v\tilde w$ in the two orders, after applying $\lambda(m c\,\cdot)$ and projecting to $\mathcal T$. Put $u=[v], u'=[w]$ there. The expression
```math
                 F_v u' +\sum_{\delta,\delta'}
                        [D_{\delta'}(G_\delta(v),w)]              \tag{13}
```
is symmetric in $v,w$; brackets on outputs mean active tangent class. In detail $\hat x^d\tilde v$ is in $\mathfrak nB$. Using only special multiplication leaves the scalar contribution, and all corrections between radical basis vectors are read by (6). The external part of the first-order value is in $S\cap V'\subseteq(V')^2$, so gives zero active tangent in the correction: write an external product, group one factor with $w$ first, and use that the mixed first-order coefficient is radical. Changing the lift of that product in $I^2$ adds only a radical multiple of $w$.

In (13) the term from $r_\delta v$ in (9) is itself symmetric: in $D_{\delta'}(r_\delta v,w)$ one may first multiply the lifts of $r_\delta,v$, since the change after multiplication by $w$ has zero tangent class. By (7) and (9), taking $w=x$ now gives
```math
                      F_x u= F_v\,1+
                              \sum_{\delta,\delta'}c_{\delta'}N_\delta(u).
```
Take nonzero $u\in\mathcal T_t\subseteq\mathfrak m$. The sum vanishes by (11); reduction modulo $\mathfrak m$ gives $F_v=0$, then $F_x=0$. This proves (12) for every $c$.

## 6. A second set of type I directions

Write $\chi$ in the basis of §3 and let $e_v$ be the coefficients at the lifted basis vectors $v$ of $V$ representing tangent directions. For any $c\in\mathfrak n\cap I^2$,
```math
                      \lambda(m c e_v)=0 .                       \tag{14}
```
Indeed the vector $m c\chi$ lies in $I^{l-3+2+d+1}=I^{D+1-t}$, so is killed by $I^{t-1}$. After applying $\lambda$ its multiplication by any lifted product of $t-1$ radical vectors can be computed by special multiplication: every correction has coefficients in $\mathfrak n$, and
```math
                     \lambda(m c\chi\,\mathfrak n)=0
```
coefficientwise since every slice of (6) kills $c$. Thus the active component of $\lambda(m c\chi)$ is killed by $x^{t-1}$; here its scalar part vanishes by (12). Its tangent class is zero by (4). This gives (14).

Let $E\subseteq\mathfrak n$ be the span of the entries of $Z$ **and** the $e_v$. Each direction $\mu(a)=\lambda(m e a)$, $e\in E,\ a\in\mathfrak n$, is type I. For the old entries this is [C, §2]; for the new ones use (14) and $\mathfrak n^{l-2}I^{H+1}=0$. Decompose the form $\lambda(m e e')$ on $E\times E$ as a sum $\sum\mu\otimes\nu$ of its rows, by factoring out its radical. Only the restricted form is being decomposed, not the full form on $E\times\mathfrak n$. Each row is taken with one of the just described extensions to a type I direction.

Write $\bar M_\mu$ for the residue in $k$ of $M_\mu$ of (5). We have
```math
                        \sum_{\mu,\nu}\bar M_\mu\bar M_\nu\ne0.    \tag{15}
```
In fact [R, (7), (9)–(10)] now applies to this decomposition, since the entries of $Z$ were retained. On $G_d$ the paired jumps in the two directions are the two maps induced by $\Sigma_\mu,\Sigma_\nu$ through $\eta_t,\eta_d$, respectively. The one-dimensional spaces $G_t,G_d$ are killed by $\mathfrak m$; the maps for $\psi$ are isomorphisms by (5). Thus $f\ne0$ is a fixed nonzero constant times the sum in (15). The possible external input at length two is killed by the second jump as in [R, (9)].

For a type I direction $\nu$, write $u_\nu\in\mathcal T$ for the active tangent class of $\nu(\chi)$. Then
```math
                  u_\nu\in\mathcal T_t,\qquad
         \eta_t(u_\nu)=[\Sigma_\nu(1)]=[\psi(M_\nu)] .            \tag{16}
```
Indeed $\chi$ reduces to zero, and its coefficient is radical by augmentation. Multiplication by $x^t$ gives zero by the bound on $I^{H+1}$, while multiplication by $x^{t-1}$ reads the coefficient of $\hat x^H$, namely $z_\nu x$. External terms disappear since $t\ge2$. In particular $u_\nu=\bar M_\nu u_*$ with a fixed $0\ne u_*\in\mathcal T_t$.

## 7. The zero product

Put $\gamma=\hat x^{H-1}\in\mathfrak n B$. We compute the active projection of
```math
                             \lambda(m\gamma\chi)=0 .             \tag{17}
```
The vanishing follows already from $m\gamma\in I^{D-3}$ and $\chi\in I^{d+1}$. Expand **only** $\chi$ in the basis.

* Its scalar term disappears by (12), since every coordinate of $\gamma$ lies in $\mathfrak n$.
* The terms lifted in degree at least two vanish before applying $\lambda$: their coefficients lie in $\mathfrak n$ and $\mathfrak n I^{D-3}I^2=0$.
* For an external tangent vector $v'$ with coefficient $e'$, (8) says every type II direction kills $e'$. Hence $\lambda(m e' \mathfrak n^2)=0$ by (6). In the product of $\gamma$ with $\tilde v'$ only special multiplication remains, and that has zero active projection.
* For an active tangent vector $v$ with coefficient $e_v$, the coordinates of $\gamma\tilde v$ belong to $\mathfrak n$. The value $\lambda(m e_v\gamma\tilde v)$ is therefore its first-order coefficient for the **actual** direction $\mu_v(a)=\lambda(m e_v a)$. This is exactly $\Sigma_{\mu_v}([v])$.

In the last sum one must still justify using the decomposition on $E\times E$. Enlarge $E$ once more by all coordinates of $I^H$. As in [T, §4], they give type I directions because $\mathfrak n^{l-3}I^{H+2}=0$ and $\mathfrak n^{l-2}I^{H+1}=0$. Take the decomposition in §6 with this enlargement from the outset; (15) and (16) still hold. The coordinates of $\gamma\tilde v$ are now in $E$, so the entire sum can be read using the restricted form. The result of (17) is
```math
        0=\sum_{\mu,\nu}\Sigma_\mu(u_\nu)
          =\left(\sum_{\mu,\nu}\bar M_\mu\bar M_\nu\right)\psi(u_*),
```
contrary to (15). This proves the theorem.

The gain is the vanishing of the repeated-slot scalar, not merely the congruence [T, (2)]. The proof used the latter only to exclude a singly generated tangent algebra of short length in (11). It did not require $t=2$ or any special value of $r$. The subsequent run count is exactly [T, §2] and [R, §§5–6]: for runs of two or more stationary factors the other slots always supply a multiplier of the form (2).
