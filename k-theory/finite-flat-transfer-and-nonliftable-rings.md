# One finite flat transfer, non-liftable rings and the last Frobenius digit

> **导读**　沿有限平坦映射推一次，能把识别形式群所需的无穷小厚度降到多低？在固定特征 $p$ 下，允许提高这张映射的秩，本文把原来约 $p^r$ 的厚度降到约 $(2-1/p)p^{r-1}$。映射的秩可以只依赖于 $p$，而不随精度 $r$ 增长。
>
> 这里有一道意外的限制：降到原厚度一半以下时，推前所用的两个环，**哪怕只有一个能平坦提升到模 $p^2$**，这张箭头便一定不增加信息。单变量圆盘之间的推前甚至在整个区间里都无效。文中给出证据环、一个标准杨表判据与仍未闭合的上下界。本文为未经同行评议的研究稿。

## 1. What is measured

Take a finite field $k$ of characteristic $p$. Put

```math
r\ge1,\qquad N=p^r,\qquad m=N/p,\qquad m<D\le N.
```

Use finite commutative $k$-algebras $A$ with $I_A^D=0$, where $I_A=\operatorname{rad} A$. For a smooth commutative formal Lie group $G/k$ of finite dimension put $H_G(A)=G[I_A]$. Our first data are these abelian groups with all pullbacks; the additional measurement is the transfer from $B$ to $A$ along **one** free $A$-algebra $B$, with the same bound on both rings.

We use three previous results, with the following precise scope.

* [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md) identifies additive maps natural for pullbacks with

```math
\operatorname{Hom}_{W,V}(M_r(G),M_r(G')),
       \qquad M_r=M/V^r M,\quad W=W(k).
```

Here $M$ is the module of $p$-typical curves of $G$, $V\gamma(T)=\gamma(T^p)$, $VF=FV=p$. Equivalently these are the homomorphisms of the laws up to total degree $D-1$. This last equivalence follows by testing the coordinate tuples in one and two sets of variables with all terms of degree at least $D$ killed.
* [*Cubic transfers*, §§2–3](cubic-transfers-recover-frobenius.md), abbreviated [C], gives the transfer formula in §2 below **for every rank**. For $G$ the formal Jacobian of a smooth projective geometrically connected curve $X/k$, these are just

```math
K_X^\circ(A)=\ker(K_0(X_A)\longrightarrow K_0(X_{A/I_A}))
```

with actual pullbacks and direct images of vector bundles. We are not formally adjoining an operator to a group of the same cardinality.
* [*Sharp Verschiebung cutoffs*, Theorem C](linear-verschiebung-rigidity-and-two-pullbacks.md) describes the improvement in geometric reconstruction when the map is also required to commute with $F$; see §7.

Call a transfer **sufficient** if, for every $G,G'$, the maps respecting it in addition to all pullbacks are exactly $\operatorname{Hom}_{W,V,F}(M_r(G),M_r(G'))$. Such maps respect all transfers. Call a transfer **invisible** if it puts no condition on any pullback map. These notions refer to whole natural transformations, not just the isomorphism type of a group at one test ring.

**Theorem A.** For each fixed $p$ and all sufficiently large $r$ a sufficient transfer exists at

```math
D=\left\lceil\frac{N+d-1+(p-1)(m+2p-1)}p\right\rceil
           = (2-1/p)m+O_p(1),                              \tag{1}
```

where one can take

```math
d=2p-1+\max(3,p)\sum_{j=1}^{p-1}j
                            \left\lfloor\frac{p-1}j\right\rfloor .
```

It has rank $d$ and is monogenic, with both rings local and residue field $k$. The bound on $r$ in §6 is explicit. At the other extreme, $r=1,\ p\ge17$, rank $\lceil\sqrt{p-1/2}\rceil$ suffices at $D=p/2+2\sqrt p+O(1)$, with the integer formula in §5.

**Theorem B.** The following restrictions apply to transfers of arbitrary rank.
1. They are invisible if either ring embeds in a product of truncated one-variable disks over finite extensions, of **any** lengths.
2. For $D\le N/2$ they are invisible if either ring embeds in a product of finite $k$-algebras flatly liftable to $\mathbf Z/p^2$. No lift of the algebra map is required.
3. For $D=m+b\le2m$ they are invisible unless

```math
b\ge p,\qquad b>(p-1)\lfloor m/b\rfloor .             \tag{2}
```

In particular for fixed $p$ there is a barrier of size $\sqrt{(p-1)m}-O_p(1)$ above $m$.

Both rings constructed in Theorem A for $p\ge5$ and sufficiently large $r$ therefore fail even the individual lifting test in part 2. This is also a direct ring-theoretic consequence of their first nonzero Witt coordinate, independent of formal groups. We do not identify the optimal cutoff for unrestricted rank.

## 2. A transfer certificate

Write $X$ for the matrix of multiplication by $x\in I_B$ on a local free component over $A$, and use $\alpha_i$ for its formal characteristic roots. Denote by $S_j(X)$ the $j$-th Witt coordinate in $\sum_i[\alpha_i]$, starting with $S_0=\operatorname{tr}X$. These are integral polynomials of weight $p^j$ in the elementary coefficients $e_i(X)$, of weights $i$; in particular

```math
S_1(X)=\frac{\sum_i\alpha_i^p-(\sum_i\alpha_i)^p}{p}.
```

Use the polynomial **before** reducing modulo $p$. The $S_j$ also make sense on arbitrary square matrices. In characteristic $p$,

```math
S_j(X)^m=S_j(X^m).                    \tag{3}
```

These facts follow from the Witt polynomials and the identity on formal eigenvalues, or by the generic matrix. In the multiplication setting all the $e_i,S_j$ lie in $I_A$ by reduction. By [C, (3)] the transfer on a $p$-typical curve is

```math
\operatorname{Tr}_{B/A}\gamma(x)
                  =\sum_{j\ge0}(F^j\gamma)(S_j(X)).           \tag{4}
```

Only finitely many terms survive. The argument uses symmetric tensors and the determinant, not an assumption that the splitting algebra is allowed as a test. Such points generate $H_G(B)$ because typical curves lifting a tangent basis give formal coordinates.

For a map $f$ commuting with $W,V$, take a typical lift $\delta$ of $f\gamma$. Its error $fF^j\gamma-F^j\delta$ is in $V^{r-1}M'/V^rM'$. For $j=1$ apply $V$ and use its injectivity before truncation; then iterate. Thus this error on $S_j$ is evaluated at $S_j^m$ by a curve whose tangent records the whole error. A nonzero tangent is nonzero on every nonzero nilpotent, since one component is the argument times a unit. This proves two criteria:
* If $S_j(X)^m=0$ for every $x$ and $j\ge1$, the transfer is invisible.
* One $x$ with

```math
S_1(X)^m\ne0,\qquad S_j(X)^m=0\quad(j\ge2)          \tag{5}
```

suffices to force commutation with $F$.

## 3. Restrictions independent of rank

Work locally on the target of the transfer. All matrix tests below commute with arbitrary ring maps. If the assumed embedding is on the $B$-side, it is enough to compose it with $A\to B$, an injection on each positive-rank component. Rank zero gives the zero transfer.

**Disks.** Under a map to $K[t]/t^a$ lift $X$ to a matrix $\widetilde X$ over $K[[t]]$. Its $D$-th power has entries in $(t^a)$. Each eigenvalue has valuation at least $a/D$, because its $D$-th power divided by $t^a$ is an eigenvalue of an integral matrix. Hence $S_j(\widetilde X)^m$ has valuation at least $p^j m a/D$, which is at least $a$ for $j\ge1$. This proves part 1. For instance total-degree truncations of polynomial rings also embed in a product of disks, by restricting nonzero homogeneous parts to lines after finite field extension.

**Flat lifts.** Suppose $2D\le N$. Map $A$ to a finite algebra $C$ admitting a flat lift $\widetilde C$ over $\mathbf Z/p^2$ with reduction $C$. Lift the image of $X$ entrywise to $\widetilde X$ and put $\widetilde Y=\widetilde X^m$. Then $\widetilde X^N=0$ since $\widetilde X^D$ has entries in $p\widetilde C$. For every $h\ge1$ we have

```math
\big(\operatorname{tr}(\bigwedge^h\widetilde Y)\big)^p=0,
       \qquad
        \operatorname{tr}\big((\bigwedge^h\widetilde Y)^p\big)=0 .
```

In the first expression the **scalar** trace is raised to $p$: modulo $p$ it is the $m$-th power of $e_h(X)$. Lift $e_h(X)$ arbitrarily; its $N$-th power is zero by the same $2D$ estimate, and congruence modulo $p$ gives equal $p$-th powers modulo $p^2$. The second vanishing is functoriality of exterior powers. Subtracting yields $p S_1(\bigwedge^h\widetilde Y)=0$. Flatness says $\operatorname{ann}(p)=p\widetilde C$, so for $Y$ the image of $X^m$ in $C$,

```math
S_1(\bigwedge^h Y)=0.                 \tag{6}
```

Here the exterior powers dispose of **all higher** Witt digits. We show that every $e_i(Y)$ is a homogeneous polynomial in $e_1(Y),\ldots,e_{p-1}(Y)$, with coefficients in the prime field. Induct for $i\ge p$. If $p\nmid i$, the power sum $\operatorname{tr}(Y^i)$ is zero and Newton's identity has unit leading coefficient. If $i=ph$, (6) has leading coefficient a unit on $e_{ph}(Y)$. Indeed, before reduction, modulo products of positive-weight coefficients,

```math
e_h(\alpha_1^p,\ldots,\alpha_d^p)
       \equiv\frac{(-1)^{h-1}}h\sum_i\alpha_i^{ph}
       \equiv(-1)^{h+ph}p\, e_{ph}(\alpha).
```

These two linear-coefficient computations can be made over $\mathbf Q$; subtracting $e_h^p$ and dividing by $p$ gives the asserted coefficient $1$ or $-1$ in the integral polynomial. Here the $\alpha_i$ for this computation are the roots of $Y$.

For $j\ge2$, each remaining monomial of weight $p^j$ has at least $p$ factors. Each factor is the image of an $m$-th power of an element of $I_A$, so their product is zero. Together with (6) at $h=1$, this proves part 2, including for products of separating tests. The argument only uses a lift of the **target of each test**, not a lift of $X^D=0$.

**Small gaps.** Suppose $I_A=\mathfrak n$, $b=D-m\le m$, and $S_j(X)^m\ne0$ for some $j\ge1$. Then $\mathfrak n^m\ne0$ and $\mathfrak n^m X^b=0$. In particular $X^b$ has entries in $\mathfrak n$. All products of two characteristic coefficients die on raising to $m$, so $e_{p^j}(X)^m\ne0$ and $e_{p^j}(X)\notin\mathfrak n^2$. In the cotangent calculation write $X=X_0+Z\bmod\mathfrak n^2$ using a coefficient field, with $X_0^b=0$ and $Z$ in the square-zero ideal. Then

```math
\det(1+tX)=1+\operatorname{tr}\big((1+tX_0)^{-1}t Z\big)
                  \pmod{\mathfrak n^2}
```

has degree at most $b$. Thus $b\ge p^j$. Finally $Y=X^m$ has entries in $\mathfrak n^{\lfloor m/b\rfloor}$ and $\mathfrak n^bY=0$. Each monomial of $S_j(Y)$ has degree $p^j$ in the entries; all but one factor must not already supply order $b$. This proves (2).

## 4. A monogenic construction

Fix $2\le u\le d\le D$. Take the polynomial ring over $k$ in $e_u,\ldots,e_d$ of weights $u,\ldots,d$, and put $e_1=\cdots=e_{u-1}=0$. Write

```math
P(T)=T^d+\sum_{i=u}^d(-1)^i e_i T^{d-i},\qquad
 \sum_{s\ge0}H_s z^s=(1+\sum_{i=u}^d(-1)^i e_i z^i)^{-1}.
```

For a product $e_\lambda$ write $|\lambda|$ for its weight and $\ell(\lambda)$ for its number of factors. Define $A$ by killing all weights $>N$, and imposing

```math
e_\lambda H_s=0\quad\text{if}\quad
                    \ell(\lambda)+s\ge D-d+1 .
```

Put $B=A[t]/P(t)$. The coefficient functional $\rho=[t^{d-1}]$ in the standard basis has perfect multiplication pairing, by the anti-triangular matrix with units on the anti-diagonal. Also $\rho(t^{s+d-1})=H_s$ by recurrence. Thus $e_\lambda t^v$ of ordinary degree $\ell(\lambda)+v\ge D$ pairs to zero against every $t^i$, and so is zero. This proves $I_B^D=0$; indeed $(e_u,\ldots,e_d,t)$ is the radical and both rings are local. The free inclusion gives $I_A^D=0$ as well.

The weight-$N$ relations are spanned, for $|\lambda|\le N$, by

```math
e_\lambda H_{N-|\lambda|},\qquad
             |\lambda|-\ell(\lambda)\le c=N-D+d-1.           \tag{7}
```

Additional monomial factors are absorbed in $\lambda$. Higher $S_j^m$ have weight $>N$; hence it suffices to keep $S_1^m$ out of this span.

Here is a useful test. Use $d$ independent variables $x_i$, their elementary symmetric functions for the $e_i$, and $\Delta_d=\prod_{i<j}(x_j-x_i)$. In a truncated polynomial ring with $x_i^L=0$, suppose a multiplier $\Phi$ satisfies

```math
\Phi e_i=0\ (1\le i<u),\qquad
    \Phi \Delta_d S_1^m\ne0,\qquad
    N-\left\lfloor\frac{u c}{u-1}\right\rfloor+d-1\ge L .
                                                               \tag{8}
```

One may equally work in any further quotient of this test ring. Then (5) holds for $t$. Indeed $|\lambda|\le\lfloor u c/(u-1)\rfloor$, and

```math
\Delta_d H_s=\sum_i \pm x_i^{s+d-1}\Delta_{\widehat i}
```

by the alternant formula, or by partial fractions before specialization. Thus the linear test of multiplying by $\Phi\Delta_d$ annihilates (7). Killing lower elementary functions is only required **after multiplication by $\Phi$**. We do not pretend this linear test is a ring homomorphism out of $A$.

## 5. A Young tableau criterion

First take $u=2$. A sufficient condition is a partition of size $2N-1$ in a rectangle of

```math
d\ \text{rows},\qquad 2D-N-2d+1\ \text{columns}
```

whose number of standard Young tableaux has $p$-adic valuation **one**.

Here is a proof. Write its beta numbers in increasing order $b_1<\cdots<b_d=\ell$, so the parts in decreasing order are $b_d-d+1,\ldots,b_2-1,b_1$. Thus

```math
\sum_i b_i=2N-1+\binom d2,\qquad
         \ell\le2D-N-d<N.
```

Use (8) with $L=\ell+1$; the last inequality there is exactly the required bound on $\ell$. For the nonvanishing test set $x_d=-s$, $s=\sum_{i<d}x_i$, work modulo $x_i^N$ for $i<d$, and multiply by $(\prod_{i\le d}x_i)^v$ with $v=N-\ell-1$. This multiplication factors through the cap $L$, since $x_d^N=0$ as well. It kills $e_1$.

In this ring $S_1^m$ is the reduction of

```math
\frac{\sum_{i<d}x_i^N-s^N}{p}.
```

Indeed $s^N\equiv(\sum_{i<d}x_i^m)^p\bmod p^2$; for $p=2$ the possible added $s^N$ itself reduces to zero in the ring. Extract the coefficient with exponents $v+b_i$, $i<d$, after multiplying by the indicated factor and $\Delta_d$. They are all $<N$. Up to sign this is the reduction of the following integer divided by $p$:

```math
\begin{aligned}
 [x^{b_{<d}}]\ \Delta_{d-1}\prod_{i<d}(x_i+s)\,s^{N+v}
     &=
 \frac{(N+v)!\prod_{i<j<d}(b_j-b_i)}{\prod_{i<d} b_i!}
                       \prod_{i<d}(N+v+1+b_i).               \tag{9}
\end{aligned}
```

To check (9), expand the product, putting $R=N+v$. In $\Delta_{d-1}e_j(x_{<d})$ the exponents are $0,\ldots,d-1$ with $l=d-1-j$ omitted, in alternant form (multiply each row of the Vandermonde by $x_i+s$). The coefficient with $s^{R+l}$ is $(R+l)!/\prod_{i<d} b_i!$ times the falling-factorial determinant with that column omitted. Now $(R+l)!=R!(-1)^l(-R-1)_{\underline l}$. Appending the row at $-R-1$ and expanding the determinant proves the formula.

Since $N+v=2N-1-\ell$, the valuation in (9), **before** division by $p$, is the valuation of

```math
\frac{(2N-1)!\prod_{i<j\le d}(b_j-b_i)}
                     {\prod_{i\le d}b_i!}.                   \tag{10}
```

In fact $v_p(2N-\ell+b_i)=v_p(\ell-b_i)$ for $i<d$, and $\binom{2N-1}{\ell}$ is a unit by the base-$p$ digits. Expression (10) is the tableau count. To recall a direct proof, for size $s_0$ use the same expression with $s_0!$. At size zero it is one. Summing the expressions for removing a corner gives the original, since

```math
\sum_i b_i\prod_{j\ne i}\frac{b_i-1-b_j}{b_i-b_j}
                               =\sum_i b_i-\binom d2=s_0.
```

This identity is the coefficient at infinity of $z\prod_i(z-1-b_i)/(z-b_i)$; invalid removals have zero contribution. This is exactly the recursion by the largest entry. The criterion follows.

Two choices illustrate it.

* If $N=p$, all beta numbers in the rectangle are $<p$, so (10) automatically has valuation one. Take $d=\lceil\sqrt{p-1/2}\rceil$ and

```math
D=\left\lceil p/2+d-1/2+(p-1/2)/d\right\rceil .
```

Then the area is at least $2p-1$, so a partition exists. These choices have $d\le D\le p$ for $p\ge17$, giving the second assertion of Theorem A.
* For fixed $p$ one can always obtain a sufficient transfer of rank $2p+1$ at $D=(N+m)/2+2p$ once $m\ge2p$ and $D\le N$. Start from the beta numbers $0,\ldots,2p-1,m+2p-1$ of the one-row partition of size $m-1$. Move each of $0,\ldots,2p-2$ up by $m$. These numbers are distinct and the maximum is exactly $2D-N-d$. For each $p^i\le m$ the number of equal-residue pairs is unchanged, and the increases of the factorial floors in numerator and denominator of (10) cancel. The only additional contribution is one at $p^i=N$. This gives a smaller-rank alternative to (1), not the same asymptotic constant except at $p=2$.

## 6. Killing $p-1$ elementary functions at once

Take $u=p$. For $h=2p-1$ put

```math
c_0=\max(3,p),\qquad n_j=j\left\lfloor\frac{p-1}j\right\rfloor,\qquad
 d_0=c_0\sum_{j=1}^{p-1} n_j,\qquad d=h+d_0,\qquad
 B_0=h d_0+\binom{d_0}2 .
```

Use (1) and assume $m=pq$, $q>B_0$, $m>h$ and $d\le D\le N$. These are sufficient conditions on $r$, not optimized. Take $L=m+h$ in (8); the last inequality follows from $pD\ge N+d-1+(p-1)L$.

Write $P_j=\sum_{i=1}^d x_i^j$. Modulo $x_i^L$, use the multiplier

```math
\Phi=P_1^{m(p-1)}\prod_{j=1}^{p-1}P_j^{m-1}.
```

It kills each $P_j$ for $1\le j<p$, because $P_1^{mp}=0$ and $P_j^m=0$ for $j\ge2$. Thus it kills $e_1,\ldots,e_{p-1}$ by Newton's identities. Modulo these elementary functions $S_1=\pm e_p$: its linear coefficient follows from the same calculation as (6) at $h=1$. The $x_i^m$ are square-zero, so

```math
P_1^{m(p-1)} e_p^m=(p-1)!\binom{2p-1}p e_h^m .
```

The scalar is a unit in $k$, since $(1+z)^{2p-1}=(1+z^p)(1+z)^{p-1}$ there.

It remains to keep $\Delta_d e_h^m\prod P_j^{m-1}$ nonzero. In the first $h$ variables take exponents $m,m+1,\ldots,m+h-1$, and in every other variable an exponent $<m$. Then $e_h^m$ must use exactly the first $h$ variables. Their remaining total degree is precisely $\binom h2$, already needed by the internal Vandermonde. Consequently the desired coefficient is, up to sign, a coefficient of

```math
\left(\prod_{i=1}^{d_0} x_i^h\right)\Delta_{d_0}
             \prod_{j=1}^{p-1}\left(\sum_{i=1}^{d_0}x_i^j\right)^{m-1}
                  \quad\bmod (x_i^m)_{i=1}^{d_0}.             \tag{11}
```

Here the remaining variables have been renumbered. We prove nonvanishing by separating the sums of powers.

**A substitution.** Work over an algebraic closure solely for the coefficient test. For each $j=1,\ldots,p-1$ there are $n_j$ distinct nonzero scalars $\lambda_{j,b}$ such that

```math
\sum_b\lambda_{j,b}^{\,i}=\begin{cases}1&i=j,\\0&i\ne j\end{cases}
                       \qquad(1\le i<p).
```

Indeed use

```math
\prod_b(1-\lambda_{j,b}t)=
          \sum_{a=0}^{\lfloor(p-1)/j\rfloor}\frac{(-t^j/j)^a}{a!}.
```

The truncated exponential and its derivative have no common root (subtract the two truncations), and $j$ is a unit. The logarithmic derivative, through the indicated degrees, gives the power sums.

For each $j$ take $c_0$ blocks, substituting $\lambda_{j,b} y_{j,v}$ for the $n_j$ variables in the block $v$, $0\le v<c_0$. Now (11) becomes

```math
C(y)\prod_{j=1}^{p-1} U_j^{m-1},
          \qquad U_j=\sum_v y_{j,v}^j,\qquad y_{j,v}^m=0.    \tag{12}
```

Here $C$ is the substituted product of the pure powers and Vandermonde, of degree $B_0$. Its class modulo the $U_j$ alone is nonzero. To see this, each Fermat cone $U_j=0$ for $j>1$ is irreducible: two nonconstant homogeneous factors would meet in projective space since $c_0\ge3$, contradicting smoothness. For $j=1$ the hyperplane uses at least three coordinates. Thus on the product of these cones no coordinate or difference of the indicated scaled coordinates vanishes identically, using distinctness within a block. The product is irreducible over the algebraic closure, proving the assertion.

**Keeping the last powers.** Divide $C$ by the monic equations $U_j$ in the variables $y_{j,0}$. The remainder is

```math
\sum_{a_j<j} C_{\mathbf a}
                                       \prod_j y_{j,0}^{a_j},
```

with some $C_{\mathbf a}\ne0$ involving only the other variables. The degrees have not increased. The discarded multiples of $U_j$ do not contribute to (12) because $U_j^m=0$ in the truncated ring. Extract the exponent $a_j+j(q-1)<m$ on every $y_{j,0}$. Distinct remainders cannot interfere by congruence modulo $j$; the coefficient is, up to a unit,

```math
C_{\mathbf a}\prod_j
                        \left(\sum_{v\ge1}y_{j,v}^j\right)^{(p-1)q}.
```

Here $\binom{m-1}{q-1}$ is a unit. In each factor choose $p-1$ distinct slots of exponent $jq$, with coefficient $(p-1)!$. All exponents of the product of powers are multiples of $q$; each individual exponent in $C_{\mathbf a}$ is strictly less than $q$. Thus any nonzero monomial chosen in $C_{\mathbf a}$ gives an uncancelled coefficient, and after adding it every exponent is $<pq=m$. This proves (11), then (8), (5) and Theorem A.

## 7. A finite diagram and the geometric consequence

The quantifier over pullbacks can be removed if we ask which maps are seen on one distinguished disk. Take a finite extension $\kappa/k$ of degree prime to $p$ with $|\kappa|>D^2$, and set $R=\kappa[T]/T^D$. Mark the two automorphisms of [*Two automorphisms*, (2)](two-automorphisms-recover-all-bud-maps.md): primitive scaling, and $T\mapsto T/(1-T)$ combined with $z\mapsto z^{|k|}$ on coefficients. For a test constructed in §4 satisfying (5), attach $B_\kappa,A_\kappa$, the one transfer and the following pullbacks, specified by their algebra maps:

```math
R\to B_\kappa,\quad T\mapsto t;\qquad
      R\to A_\kappa,\quad T\mapsto S_j,\quad 0\le j\le r .
                                                               \tag{13}
```

There are only three objects. The image on the disk of all additive maps of these diagrams is precisely $\operatorname{Hom}_{W,V,F}(M_r,M'_r)$ under evaluation.

Indeed the disk restriction comes from a unique bud map over $k$ by the cited theorem. Thus (13) prescribes what happens on the points used on the two sides of (4). All $S_j$ for $j>r$ vanish by weight, not just their $m$-th powers. The error test in §2 still applies, forcing $F$; conversely a map commuting with $W,V,F$ gives the whole diagram map. No uniqueness of its values away from the disk is needed. The same proof applies to isomorphisms by taking inverses. One can instead use absolute $K_0$ as input for curves by including the maps to the reductions and then taking the kernels.

In particular with $r=2g-1,\ g\ge2$, in the range of Theorem A, this finite diagram determines the **geometric, unpolarized** $p$-divisible group of the Jacobian of a genus-$g$ curve. Its connected part has codimension at most $g$, so this follows from [*Sharp Verschiebung cutoffs*, Theorem C and Corollary B](linear-verschiebung-rigidity-and-two-pullbacks.md), using principal polarization for the étale part. At fixed $p$, for large $g$ the radical bound is at most $(2-1/p)p^{2g-2}+O_p(1)$.

There is a real difference between this theorem and testing only liftable rings. For fixed $p\ge5$ and large $g$, choose the pair of supersingular principally polarized abelian varieties in [*Sharp buds*, §§3–7](sharp-buds-for-supersingular-abelian-varieties.md). Their geometric groups differ but their order-$(N-1)$ buds are isomorphic. At (1), which is below $N/2$ in this range, the isomorphism automatically respects **all** transfers with even one liftable endpoint. The single map of Theorem A rules it out. This last lower example concerns abelian varieties; it does not assume that those high-dimensional examples are Jacobians.
