# An embedding-dimension cost for isolated directions

> **导读。** 在最短候选厚度上，孤立方向要同时供两种映射使用：它们既要承接最长链的末端，又要生成一个局部代数的极大理想。这两种用途受同一张矩阵约束。结果是，特征 223、厚度 50 的真有限平坦推前若可见，特殊纤维的相应分支至少要有两个孤立方向。若恰有两个，最长链只剩一条，切向代数的嵌入维数恰为二，秩至少 1853。这里只给必要条件，并未判定厚度 50 是否可达。研究稿，未经同行评议。

## 1. Statement

We use [J: Joint stationary slots](joint-stationary-slots-and-the-isolated-dimension.md), §§1–6. The test is first Frobenius recognition for smooth commutative formal groups over a finite field of characteristic $p$, using all pullbacks and one genuine finite flat transfer between rings whose radicals have $D$-th power zero. In the formal Jacobian case this is the pushforward on relative $K_0$. Non-invisibility means a further constraint on tangent maps.

Take $p\ge211$, $W_0=\lceil\sqrt{12p}\rceil$, $D=W_0-2$, $W_0^2-12p<36$. Suppose a non-invisible transfer is given. We work on a split local component $A\to B$ carrying the nonzero crossing of [J, §1], over the algebraic closure $k$. We retain the notation
```math
 \begin{gathered}
 p=(a+1)H-2,\quad W_0=H+3(a+1),\quad l=3a+2,\quad
 D=H+l-1,\quad d=H-2,\qquad H\ge23\ \text{odd},\quad a\ge8\ \text{even},\\
 \mathfrak n=\operatorname{rad}A,\quad I=\operatorname{rad}B,\quad
 B_0=B/\mathfrak n B,\quad \mathfrak b=\operatorname{rad}B_0=V\oplus V',
 \quad VV'=0,\\
 S=\operatorname{ann}_{B_0}\mathfrak b,\quad S_V=S\cap V\subset V^2,
 \quad O=S/(S\cap\mathfrak b^2),\quad C=x^{d-1}V,\quad
 e=\dim O,\quad h=\dim C .
 \end{gathered}
```
Here $V$ is the active indecomposable ideal, $x\in V$ the reduction of the test element $\hat x$, $x^d\ne0$, and $\mathfrak b^{d+1}=0$.

**Theorem.** If $1\le e\le a/4$, the exact-pair alternative of [J, §1] holds. For the local tangent action algebra $\mathcal T$ of that alternative, write $k_V=\dim\mathcal T$, $\mathfrak m=\operatorname{rad}\mathcal T$, and $s=\dim \mathfrak m/\mathfrak m^2$. Then
```math
 \begin{split}
    &s+h\le e+1,\qquad h<e;\\
    &s+h=e+1\quad\Longrightarrow\quad
                 H(k_V-2-2e)+6(e+1)\equiv0\pmod p .              \tag{1}
 \end{split}
```
Moreover $e=2$ forces $h=1,\ s=2$.

In particular $e=1$ is impossible. For $p=223,\ D=50$ the case $e=0$ is already excluded by [A: Characteristic 223](characteristic-223-and-the-adjacent-rank-test.md), §§1–4. Thus $e\ge2$, and when $e=2$ the congruence in (1) gives $k_V\ge148$ and rank at least $1853$. The old case $h=e=2$ in [J] has disappeared; the same numerical bound applies to the remaining case $h=1$.

We use the following local calculations with their hypotheses as in [J] and [O: One isolated direction](one-isolated-direction-and-a-second-trace-congruence.md):

* [B: The bottom corner](the-bottom-corner-and-a-nonprincipal-tangent-algebra.md), §§2–6;
* [F: Two flags](two-flags-kill-the-four-step-flow.md), §§4–6;
* [I: The isolated return](the-isolated-return-at-a-four-step-cut.md), §§2–3;
* [T: A trace congruence](a-trace-congruence-for-short-transfers.md), §§2, 4–5.

We use the identities of these notes, not their large-prime or no-isolated-directions conclusions. The applicability of the four-step identities at the present numerical cut is as in [A], [O, §§1–2, 6] and [J, §§1–4]. In particular, the identities of [B] concerning a single longest chain will be used only for $h=1$.

## 2. The simultaneous coefficient ring

Since $a\ge8$ and $2e\le a/2$, the quantity $t(e)$ of [J, (2)] satisfies $e+t(e)\le a/2-1$: use $t(1)=1$ and $t(e)\le e-1$ for $e\ge2$. Thus [J, (3)] gives $h\le e$ and the exact-pair alternative, including the invertible complementary pair of jumps. In particular
```math
 Q=\operatorname{End}_{B_0}(V),\qquad
 Qx=V,\quad V^2=xV,\quad \ker(x|_V)=S_V .
```
The image of $Q$ on $\mathcal T=V/V^2$ makes that space its regular module, with $1=[x]$. This image algebra is commutative and local. Write $\mathcal T_i$ for the image of $\ker(x^i|_V)$ and $h_i=\dim G_i$ for $G_i=\mathcal T_i/\mathcal T_{i-1}$. By [J, §§2, 6] and [B, §2], retaining the general value of $h$, we have
```math
 \mathcal T_1=0,\quad\mathcal T_d=\mathcal T,\quad
 h_i=h_{H-i}\ (2\le i\le d),\quad h_2=h_d=h,\quad
 \psi:\mathcal T\xrightarrow{\sim}S_V,\quad
 \psi(\mathcal T_i)=S_V\cap V^{H-i}.                              \tag{2}
```
The last isomorphism is $Q$-linear. In particular $k_V\ge2h$, so $s\ge1$.

As in [J, (5)] reserve one entry $\beta$ of a stationary matrix $U_i,\ i\ge2$. For $1\le j\le a-1$, let
```math
 m_j=\beta n_j,\qquad n_j\in\mathfrak n^{l-3j-3},\qquad
 \lambda:A\longrightarrow k\ \text{linear}.
```
Take the symmetric algebra of $\mathfrak n/\mathfrak n^2$ modulo the homogeneous annihilator of the $3j$-linear form
```math
             (b_1,\ldots,b_{3j})\longmapsto
                         \lambda(m_j b_1\cdots b_{3j}).
```
Denote the quotient by $R_*$. This is [J, §4]: an element of $\mathfrak n^u$ has a well-defined image in $R_u$, and equality in $R_u$ is tested against the remaining $3j-u$ inputs. We abbreviate a one-slot multiplier by $m=m_1$; in a test it includes the $3j-3$ fixed inputs. All identities of degrees at most three below apply to **any** such choice.

Let $L$ be the cubic matrix on $C$ from [J, §4], with scalar $f\in R_3$. There is a choice with
```math
                    j=a/2,\qquad f^{e+2}\ne0 .                   \tag{3}
```
Indeed the exact-pair part of the packet lemma [J, (6)] gives $L^j\ne0$ at this $j$, not just at $j=a/2-1$. For $h=e$, [J, (11)] kills every term containing the strictly upper triangular part, so $f^j\ne0$. For $h<e$, triangularity gives $f^{j-h+1}\ne0$ and $j-h+1\ge e+2$. Here $j\ge4$ also covers $e=1$.

Use the adapted lift of [O, §3] with $\tilde x=\hat x$. Identify $O$ with a complement in $S\cap V'$. For a type II direction $\delta$ of [I, §2] the first coefficient
```math
       D_\delta(z,w)=\epsilon^{-1}\tilde z\tilde w
          \qquad(z\in S,\ w\in\mathfrak b)
```
is radical-valued and $B_0$-linear in $w$. Every one-variable slice gives such a direction. Thus all linear functions of $\delta$ below have degree one in $R_*$. The same coefficient construction applies to type I directions from [T, §4], which need only kill $I^{H+1}$ in the augmented first-order deformation; type II kills $I^H$.

Write $P_z^\delta=\operatorname{pr}_V D_\delta(z,-)|_V\in Q$. For $z=\psi(u)$, the action of $P_z^\delta$ on $\mathcal T$ is multiplication by $c_\delta u$, where $c_\delta$ is the multiplier for $\psi(1)$: compare the products of these two socle vectors using (2). This calculation holds in both types of direction. For type II we also have
```math
              c_\delta\mathcal T_i\subseteq\mathcal T_{i-1}
                    \quad(2\le i\le d),                           \tag{4}
```
by lifting $\psi(u)$ in degree $H-i$ in [B, (3)–(4)]. It uses no multiplicity-one condition. Denote the type II multiplier for $o\in O$ by $\alpha_\delta(o)$; by the adjustment of isolated lifts in [I, §2] this is in $\mathfrak m$. We use $c,\alpha$ for their degree-one representatives. Deep external socle vectors have zero tangent multiplier in either type: represent such a vector by external products, grouping the last factor with the active input first. A change within the degree-two lifts contributes only a radical multiple, zero on the tangent space.

## 3. The active difference and a factorization

For $v\in V$ put $t=[v]\in\mathcal T$, choose $P_v\in Q$ with $P_vx=v$, and put
```math
 \chi=\hat x^{H-1},\qquad Z(v)=\chi\tilde v,\qquad
 \eta(v)=\operatorname{pr}_O Z(v),\qquad \eta=\eta(x).
```
These $Z(v)$ are elements of $I^H$, not the switch blocks of [J]. Since $\chi\in\mathfrak n B$ and special multiplication by $v$ has zero isolated projection, $\eta(v)$ has order at least two and defines an element of $O\otimes R_2$.

With a one-slot test fixed, let $F_v=\lambda(m\operatorname{sc} Z(v))$, where $\operatorname{sc}$ is the unit coordinate. For each vector $z$ of the chosen basis of $S_V$, put
```math
   \mu_z(v)(b)=\lambda(m Z(v)_z b)\quad(b\in\mathfrak n),\qquad
   Y_v=\sum_z c_{\mu_z(v)}\psi^{-1}(z).
```
Here $Z(v)_z$ is the coefficient at $z$. These are actual type I directions because the coefficients of $I^H$ are among the allowed rows in [T, §4]. In this test we have
```math
                  F_v 1+Y_v+\alpha(\eta(v))=0
                        \quad\text{in }\mathcal T .               \tag{5}
```
The last term means the cubic expression evaluated by the test. Indeed $mZ(v)\tilde w$ lies in $I^{D-1}\subseteq\operatorname{soc}(A)\otimes S$ for $w\in V$. Its active tangent projection is zero. Only the scalar contributes to this projection by special multiplication. In corrections with coefficients in $\mathfrak n$ only socle coordinates of $Z(v)$ matter, since $m\mathfrak n Z(v)\subseteq I^{D-1}$. Their active contribution is $Y_v$ by §2, their deep external contribution is zero, and the isolated term uses type II because its coordinates have order at least two. Taking $w=x$ gives (5).

The point is that $Y_v-tY_x$ uses **only** ordinary degree-three multiplication. Consider
```math
             D(v)=\operatorname{pr}_V Z(v)-
                         P_v\operatorname{pr}_V Z(x).
```
This belongs to $\mathfrak n^2\otimes V$. In fact, to first order only special multiplication by $v$ and by $x$ on the coefficients of $\chi$ occurs. These products agree after the indicated projection and action of $P_v$, even for a scalar coefficient since $P_vx=v$. The class of $D(v)$ in $V\otimes R_2$ belongs to $S_V\otimes R_2$: testing against $3j-2$ other inputs takes both $Z$'s to the socle, by the same $I^{D-1}$ inclusion. Write this class as $\psi\theta(v)$.

Now $P_v$ acts on $S_V$ as $t$ under $\psi$. In computing $Y_x$ and $Y_v$ we can ignore any mixing into socle coordinates from non-socle coordinates of $Z(x)$ under $P_v$, since the associated rows are zero against $m\mathfrak n$. Hence the difference is exactly
```math
                          Y_v-tY_x=c\theta(v)
```
in the one-slot test: expand the order-two coefficients of $D(v)$ in products of pairs and read the remaining direction as type II. No assertion that $Y_v$ itself has a cubic representative was needed.

By [O, (8)] we have $F_x=-f$ in each test. Thus $Y_x=f1-\alpha(\eta)$. If $t\in\mathfrak m$, reducing (5) modulo $\mathfrak m$ shows $F_v=0$ since $c\in\mathfrak m$. Consequently we have a cubic equality in $R_3\otimes\mathcal T$:
```math
           ft=t\alpha(\eta)-\alpha(\eta(v))-c\theta(v)
                            \qquad(t\in\mathfrak m).              \tag{6}
```
Take $v$ linearly in a system of lifts of $\mathfrak m/\mathfrak m^2$, and $P_v$ linearly as well. Write $\alpha_1,c_1$ for reduction modulo $\mathfrak m^2$, and $\operatorname{res}:\mathcal T\to k$ for reduction modulo $\mathfrak m$. In fixed bases we have
```math
 \begin{split}
  A_1&=[\,\alpha_1\ \ c_1\,]: O\oplus k\longrightarrow
                         \mathfrak m/\mathfrak m^2,\\
  f\,1_s&=A_1 K,\qquad
  K([t])=(-\eta(v),-\operatorname{res}\theta(v)).
 \end{split}                                                       \tag{7}
```
Here $A_1$ has linear entries, $K$ quadratic entries, and all free spaces are extended to $R_*$. In particular $f^s\in I_s(A_1)$, where $I_i$ denotes the ideal of minors of size $i$.

## 4. Two families of kernel columns

In type II put $\sigma_\delta(v)=\epsilon^{-1}\hat x^d\tilde v\in S$. Write
```math
 W(x^{d-1}v)=\operatorname{pr}_O\sigma(v),\qquad
 \psi(N[t])=\operatorname{pr}_V\sigma(v),\qquad
 B(o,o')=\operatorname{pr}_O D(o,o'),\qquad B_o=B(-,o).
```
Here $N[t]$ denotes a linear function of $t=[v]\in\mathcal T$. The first map is well-defined by [I, (1)], the second because $I^H=0$ in the type II deformation. We suppress the direction when using linear entries. The following equalities are in $R_2\otimes\mathcal T$:
```math
 \begin{split}
  \alpha(W(x^{d-1}v))+cN[t]&=0,\\
  \alpha(B(o,o'))+c\,\psi^{-1}\operatorname{pr}_V D(o,o')
                                   &=\alpha(o)\alpha(o').
 \end{split}                                                       \tag{8}
```
For the first, use a test $\lambda(m b\,\cdot)$ with $b\in\mathfrak n$. The product $m b\hat x^d\tilde v\hat x$ lies in $I^{D-1}$; project onto the active tangent space, exactly as in [I, (6)]. The scalar coordinate of $\hat x^d\tilde v$ contributes only a scalar multiple of 1. The remaining terms are the left side of the first line, since the first-order coefficient in the first factor is socle-valued. The scalar vanishes on taking residues, proving the identity.

For the second, use the same test and evaluate the active tangent projection of
```math
                  (\tilde o\tilde o')\hat x
                              =\tilde o(\tilde o'\hat x).
```
Both inner products have zero special value, so their corrections paired with corrections in the outer product use exactly the two free directions. On the left $D(o,o')\in S$ by $B_0$-linearity, and the result is the indicated left side plus a multiple of 1 coming from the actual scalar coordinate of $\tilde o\tilde o'$. On the right the scalar coordinate multiplies $o$ and has zero active projection. An external input in $D(o,-)$ has active output in $S_V$: multiplication by any element of $V$ kills it. Hence only the active input contributes, giving the right side. The remaining scalar on the left is again zero by residues. This proves (8).

Reduce (8) modulo $\mathfrak m^2$. Each column of $W$, and each column of $B_o$, extends by one coordinate to a vector killed by $A_1$. For $W$ use a linear section of $v\mapsto x^{d-1}v$ and last coordinate $\operatorname{res}N[t]$; for the second family use $\operatorname{res}\psi^{-1}\operatorname{pr}_V D(o,o')$. This works also for $B_\eta$ by linear combination. If $c_1=0$, one may delete the last column of $A_1$ and all the added coordinates.

## 5. Exterior powers and the trace

Let $r=e+1$, or $r=e$ if the last column can be deleted. The calculations below also work in the quotient of $R_*$ by the entries of $c_1$, with $r=e$, without requiring that a power of $f$ survive in that quotient. From [J, (9)–(10)] we need
```math
 \begin{gathered}
   f^h=\det L\in I_h(W),\qquad B_\eta W=W P(\eta),\qquad
   \operatorname{tr}P(\eta)=0,\\
   (6-2H)\operatorname{tr}B_\eta
                   =\big(H(k_V-2-2e)+6(e+1)\big)f .                \tag{9}
 \end{gathered}
```
Indeed $L$ factors through $W$, the action $P(o)$ of $P_o$ on $C$ is strictly upper triangular, and the isolated return there is $-f1_O+B_\eta$.

Here is the elementary exterior calculation. In a free module of rank $r$, take $s$ row covectors and $r+1-s$ vectors killed by every row, with $1\le s\le r$. Every $s$-rowed minor of the rows annihilates the wedge of these vectors. To see this, wedge the vectors with any $s-1$ basis vectors and contract by the $s$ rows. This is zero, as all rows annihilate the given vectors. On writing the top wedge in a basis, its coefficient times every $s$-rowed minor must therefore be zero. Varying the $s-1$ basis vectors reads all coefficients.

If $s>r$, (7) already gives $f^{r+1}=0$ by a principal minor. For $s\le r$ and $s+h>r$, apply the calculation to $r+1-s$ extended columns of $W$ and project to $O$. Thus $I_s(A_1)I_{r+1-s}(W)=0$. Using a principal triangular minor of $L$ of size $r+1-s$ gives
```math
                         s+h>r\quad\Longrightarrow\quad f^{r+1}=0 .
                                                                    \tag{10}
```

Suppose $s+h=r$. Put $\omega=w_1\wedge\cdots\wedge w_h$ for the columns of $W$. The same calculation applied also to the extended column of $B_\eta u$ gives, for every $s$-rowed minor $\Delta$ of $A_1$,
```math
                     \Delta\,\omega\wedge B_\eta u=0\qquad(u\in O).
```
Take $u$ successively in a basis of $O$, contract by the corresponding dual basis vector, and sum. Up to an overall sign this gives $\Delta$ times the trace of $B_\eta$ times $\omega$, less $\Delta$ times the sum with $B_\eta$ applied to one $w_i$ at a time. That last sum before multiplication is $\operatorname{tr}P(\eta)\,\omega=0$, by (9). Consequently
```math
   s+h=r\quad\Longrightarrow\quad
    f^r\operatorname{tr}B_\eta=0,\qquad
     \big(H(k_V-2-2e)+6(e+1)\big) f^{r+1}=0 .                      \tag{11}
```
For the first identity use $f^s\in I_s(A_1)$ and $f^h\in I_h(W)$; the second follows directly from (9).

For $r=e+1$ use (3) to obtain $s+h\le e+1$ and the congruence in case of equality. If $h=e$, we must have $s=1$, so $\mathcal T=k[y]/y^{k_V}$. For $e\ge2$, (4) gives $c_\delta\in\mathcal T_{d-1}=(y^h)$ and $c_1=0$. Now use (10) with $r=e$, contradicting (3). For $e=1$ the nonprincipality result [O, §6] rules out $s=1$ directly. This proves (1).

## 6. Why two isolated directions cannot pay for a principal algebra

We have $e=2,\ h=1$ and $s\le2$. Suppose $s=1$, writing $\mathcal T=k[y]/y^{k_V}$. We distinguish the type II maps $N_\delta$ according to their behavior on $(y)$. We use [B, (6)–(7)]:
```math
 \begin{gathered}
       N_\delta\mathcal T_i\subseteq\mathcal T_{i+1},\qquad
   L_{H-1-i}^{-1}\overline N_i=\overline c_{H-i}L_i
                              \quad(2\le i<d),\\
 N_\delta(uv)-N_\delta(u)v\in\mathcal T_2
                                    \quad(u,v\in\mathfrak m).      \tag{12}
 \end{gathered}
```
Here $L_i:G_i\to G_{H-i}$ are the isomorphisms of [B, (2)], and the bars read the maps raising or lowering the filtration by one. As in [O, §6], the positive remaining power of $x$ in the first calculation kills all external components. In the second, take representatives killed by $x^{d-1}$; changing a product lift contributes only to $V^d=\psi\mathcal T_2$. Neither identity excludes isolated directions.

**First case: every $N_\delta$ preserves $(y)$.** By (12) each $N_\delta$ agrees with multiplication by a fixed element of $\mathcal T$ on $(y)$ modulo $\mathcal T_2$. Hence $c_\delta$ lowers the filtration by at least two as in [B, (9)]. The interior calculation [B, (10)–(11), (14)] gives
```math
              0\ne\mathcal F=\kappa(h_i+h_{i-1})
                                     \quad (4\le i\le d-1).
```
This part does not use a trace congruence. Indeed the first-offset arrows vanish, the interior shifted arrows act through the common multiplier, and their paired traces are proportional to the interior multiplicities. In reading bottoms of length at least two, an external socle output is zero in the bottom quotient; an external input in the shifted calculation contributes only to $V^d$, as in [O, §6]. Subtraction and reflection give one common nonzero residue of the $h_i$ for $3\le i\le d-1$. In particular $h_3,h_4\ge1$, so [B, (9)] gives $\operatorname{ord}_y c_\delta\ge h_3+h_4\ge2$.

Thus $c_1=0$, and we can apply (11) at $r=2$ using $f^3\ne0$ from (3). We obtain
```math
                         H(k_V-6)+18=0\quad\text{in }k.            \tag{13}
```
This excludes $k_V\equiv d-1\pmod p$, since $H(d-1-6)+18=(H-3)(H-6)$ and $6<H<p$. Hence the common interior residue is not one, so $h_4>1$. At this point [B, (12)–(13)] kills the corner: the outgoing image lies in $y^{h_4-1}G_{d-2}$ and the returning arrow is linear over $\mathcal T$ with target $G_2$ killed by $y$. Reading the next edge gives $\mathcal F=\kappa h_3$, a contradiction.

**Second case: some $N_\delta(y)$ is a unit.** Now [B, §4] up to but not including its use of the trace congruence shows $h_i=1$ for all $2\le i\le d$. Briefly, for this $\delta$, $N_\delta(y^v)\equiv y^{v-1}N_\delta(y)$ modulo $\mathcal T_2=(y^{k_V-1})$, so every raising map in (12) has rank one. If $c_\delta$ has order $b$, the ranks of the lowering maps are $\max(0,h_i+h_{i-1}-b)$. Thus consecutive sums are constant, and the two end multiplicities are one with odd $d$. In particular $k_V=d-1$.

With these multiplicities, (12) at $i=2$ shows that $c_1$, now identified with the coefficient of $y$, is a fixed nonzero multiple of $\operatorname{res}N(y)$ as a linear form on directions. Indeed the raising map reads the coefficient of $y^{k_V-2}$ in $N(y^{k_V-1})$, and the lowering map reads the coefficient of $y$ in $c$. Represent $y$ by $v$ killed by $x^{d-1}$. The first line of (8) then gives $cN(y)=0$. Reducing modulo $y^2$ gives $c_1^2=0$ in $R_2$.

Apply (11) with $r=2$ in $R_*/(c_1)$. The scalar coefficient in (11) is $(H-3)(H-6)\ne0$, so $f^3\in(c_1)$ in $R_*$. We conclude that $f^6=0$ in every coefficient ring under consideration.

Here six simultaneous slots are available even when $a=8$. In fact all central grades are one-dimensional, so on each of them the stationary action in a one-slot test is the very same scalar $f$. The surviving full traces of [F, §6] have either $a$ stationary slots or $a-1$ stationary slots and another cubic. Choose six stationary slots, reserving a seventh as $\beta$. With all other entries fixed the product is a six-slot test: the other $a-7$ cubics and two jumps supply $3(a-7)+2=l-21$ powers. Each of the six entries can be replaced by the fixed cubic representative of $f$, since after fixing the other five the corresponding one-slot test applies. This does not require the slots to be consecutive. The just proved $f^6=0$ kills every such contraction, contradicting the nonzero crossing by [F, §6] and [J, §3]. Only full vanishing traces are used in that argument.

This proves $s=2$. Now (1) gives (13) without a principality assumption. At $H=25,\ p=223$, write $25(k_V-6)+18=b\cdot223$. As $k_V$ is positive even, $b>0$ is even and $b\equiv-9\bmod25$. Hence $b\ge16$, so $k_V\ge148$. The rank is at least $1+e+Hk_V/2$ by [J, (3)], as asserted. $\square$
