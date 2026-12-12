# One Jordan length and two unequal nilpotence bounds

> **导读**　把所有 Jordan 块都规定成同一个长度，矩阵的总大小仍可自由选择。第一层 Witt 迹最早出现的位置，恰好是两个端点的整除商之和再加一（最多取特征）。因此，允许某个块长和允许它连同反射伙伴一起出现，是两个确实不同的问题。
>
> 核心构造用两圈点，一圈控制原矩阵，一圈控制逆矩阵。一个外二次式把两圈连起来，保留多重线性。旋转一格时，两边的误差恰好相消；沿对角线求一个偏导数，却只剩一对相邻的顶点。这给出不等幂零指数的循环字精确公式。本文是未经同行评议的研究稿。

## 1. The exact depth

Let $k$ be a field of odd prime characteristic $p$. For $1\le h<H<p$ put $d=H-h$. Consider matrices $X$ over commutative local Artin $k$-algebras with residue $k$ and radical $\mathfrak n$. Require

```math
X^H=0,\qquad
 X\bmod\mathfrak n\ \text{has only Jordan blocks of length }h .
```

Allow the number of blocks to vary. Write $\lambda_{\{h\}}$ for the least $l$ at which one can have $\mathfrak n^{l+1}=0$ and

```math
S(X)=\frac{\operatorname{tr}(X^p)-
                                      (\operatorname{tr}X)^p}{p}\ne0 .
```

This is an integral polynomial evaluated after division.

**Theorem A.** One has

```math
\boxed{\displaystyle
 \lambda_{\{h\}}=\min\left(p,\;1+
    \left\lfloor\frac{p-1}{h}\right\rfloor+
    \left\lfloor\frac{p-1}{d}\right\rfloor\right).}            \tag{1}
```

The indicated number of blocks suffices, over the prime field.

For example, $p=73,H=17,h=5$ gives $1+14+6=21$, whereas if both 5 and 12 are available the answer is 15 by [*Large gaps and the exact first Witt trace depth*](large-gaps-and-the-exact-first-witt-trace-depth.md). Thus adjoining the reflected length need not preserve the answer. When $h=d\ge3$ the construction specializes to the depth in [*Square-root thickness for one finite flat transfer*, Theorem B](square-root-thickness-for-one-finite-flat-transfer.md), hereafter [S]. In (1) the blocks **all** have the same length; a monogenic algebra with a single block is a different restriction.

Here is the cyclic version. Put

```math
A_{h,d}=k\langle a,v\rangle/(a^h,(a+v)^d),\qquad
 J=(v),\qquad b=a+v.
```

In the vector space modulo commutators, let $Z$ be the sum of one representative of each mixed necklace in $a,v$ of length $p$. Denote by visibility through order $t$ nonvanishing modulo the linear span of commutators and $J^{t+1}$.

**Theorem B.** For $h,d\ge2$, $t<p$, the class $Z$ is visible through order $t$ if and only if

```math
t\ge s=A+B+1,\qquad
       A=\lfloor(p-1)/h\rfloor,\quad B=\lfloor(p-1)/d\rfloor.  \tag{2}
```

No restriction on $h+d$ is needed for Theorem B. The proof uses the enclosing-simplex cocycles from [*Cyclic Frobenius and the trigonometric moment curve*, §§3–5](cyclic-frobenius-moment-curve.md), hereafter [M]. We give the two-circle argument in full. Section 6 also gives a higher-layer version; its upper and lower tests need not coincide.

## 2. The two endpoint zeros

First consider Theorem B. In $A_{h,d}$ use the polynomial $U=a+Tv$. In any quotient killing $J^{t+1}$ for $t<p$, one has, modulo commutators,

```math
Z=\int_0^1 vU^{p-1}\,dT .                  \tag{3}
```

Indeed the necklace with $j$ marked sites contributes $jT^{j-1}$ times its class, and the all-marked word vanishes. Integration means coefficientwise division by the integers $1,\ldots,t$. The integrand is divisible by $T^A(1-T)^B$, since $U^h$ vanishes at zero and $U^d$ vanishes at one. Apply these facts separately, using coprimality. Its degree is at most $t-1$, proving necessity.

For Theorem A take $l<p$. Lift the starting vectors of the blocks and take their first $h$ iterates, counting the vectors themselves. These form a basis by reduction. Write $Q_i\in\operatorname{Mat}_c(\mathfrak n)$, $1\le i\le h$, for the coefficients from the last position to position $h-i$, numbering from zero, with $c$ blocks. Put $Q(z)=\sum Q_i z^i$. Then

```math
\det(1-zX)=\det(1-Q(z)),\qquad
 (1-Q(z))^{-1}=\sum_{j\ge0}H_j z^j,\quad H_j=0\ (j>d).        \tag{4}
```

For the determinant, factor off the pure shifts and interchange the remaining rectangular factors. For the inverse, $H_j$ records the last coordinates of $X^{h-1+j}$ applied to the starting vectors: paths between successive visits to the last position have generating matrix $Q(z)$. Conversely the vanishing on the right implies $X^H=0$. Indeed on each $X^H$ of a starting vector the last coordinates of all subsequent iterates vanish, including the zeroth. Successive shifts then show, from the last position backwards, that every coordinate vanishes.

Through ordinary degrees $<p$ in the $Q_i$,

```math
S(X)=-[z^p]\log\det(1-Q(z))
     =\int_0^1 [z^p]\operatorname{tr}\big(Q(z)(1-TQ(z))^{-1}\big)\,dT .
                                                                    \tag{5}
```

Lift to integral universal entries before applying the characteristic-zero trace logarithm; the subtracted $p$-th power has ordinary degree $p$, and all remaining denominators are units. The degree in $T$ is at most $l-1$. At zero a term of degree $j-1$ involves $j$ factors of $Q$, so is zero when $jh<p$. At one replace $Q$ by $Q(1-Q)^{-1}=(1-Q)^{-1}-1$ and $T$ by $T-1$; use the inverse bound in (4). Thus the integrand is divisible by the same $T^A(1-T)^B$, proving the lower bound (1).

## 3. A pair of alternating forms

We recall a consequence of [M]. On a circle of $p$ vertices let $e_i$, $i\in\mathbf Z/p$, be a basis of a vector space $E$, $R e_i=e_{i+1}$, and put

```math
C_E=\sum_i e_i\wedge e_{i+1},\qquad
      \sigma_E=\sum_i e_i^*.
```

For $A=\lfloor(p-1)/h\rfloor$ with $h\ge2$ there is an alternating form $u\in\bigwedge^{2A+1}E^*$ such that

```math
\begin{gathered}
 R^*u=u,\qquad \sigma_E\wedge u=0,\qquad
                   u(C_E^{[A]}\wedge e_i)=1,\\
 h<p,\ u_I\ne0\ \Longrightarrow\
       \text{no }h-1\text{ consecutive vertices are missing from }I .
 \end{gathered}                                                  \tag{6}
```

Here $R^*$ means precomposition by $R$, and divided wedge powers $C^{[j]}=C^j/j!$ may be taken integrally before reduction, by summing over unordered choices of $j$ distinct simple summands. If $2A+1<p$, choose also $w$ with

```math
(R^*-1)w=u,\qquad
                \operatorname{supp} w\subseteq\operatorname{supp}u . \tag{7}
```

Each proper nonempty subset has orbit length $p$; the cyclic signs in odd exterior degree are positive. Thus (7) follows by successive addition on each orbit.

Here are details of (6). For $A=0$ take $\sigma_E$; in this case $h\ge p$. For $2A+1=p$ take the top form with coefficient one on the increasing list: deleting any vertex leaves a unique pairing into adjacent pairs. Otherwise take the enclosing-simplex form on the $p$ equally spaced trigonometric points of frequencies $1,\dots,A$, as in [M, §3]. Its coefficients on increasing lists are one for a simplex containing zero and zero otherwise. The alternating boundary identity and the maximum gap bound $p/(A+1)<h$ are proved there. In $C_E^{[A]}\wedge e_i$ a potentially contributing term consists of $i$ and a facet not containing it. Facets are precisely the sets of $A$ disjoint neighboring pairs, with unique pairing. Exactly one such facet works, by following the ray from the point $i$ through zero, as in [M, §5]. All signs are positive: pairs commute and the cyclic shift of the odd total list is even. This gives the normalization.

Take a second circle with basis $f_i$, space $E'$, and the analogous $C_{E'},\sigma_{E'}$. Use the form $u'$ for $B,d$. Write $D$ for contraction by $\sigma_E+\sigma_{E'}$. In particular

```math
D C_E=D C_{E'}=0.
```

## 4. Joining the two circles

Assume $s=A+B+1<p$. At least one of $2A+1,2B+1$ is $<p$; take it to be the first, or interchange the roles of the two forms below. Set

```math
\begin{split}
 K_i&=(e_i-f_{i+1})\wedge(e_{i+1}-f_i),\\
 M(X)&=C_{E'}+\sum_i X_iK_i\\
     &=\sum_i\big(X_i e_i\wedge e_{i+1}
             +(1-X_i)f_i\wedge f_{i+1}
             +(X_{i-1}-X_i)e_i\wedge f_i\big),\\
 G(X)&=\langle w\wedge u', M(X)^{[s]}\rangle .
 \end{split}                                                     \tag{8}
```

If using $w'$ instead, take $u\wedge w'$. Each $K_i$ is decomposable and is killed by $D$. Thus $G$ is multilinear of degree at most $s$, and $D M^{[s]}=0$. In particular it is invariant under cyclic shifts of the variables: the change in (8) for one shift is the pairing with $u\wedge u'$, which vanishes. Indeed by (6), $u\wedge u'$ is divisible by $\sigma_E+\sigma_{E'}$ in the exterior algebra, as is seen by extending each $\sigma$ to a basis.

For $h<p$, if $X$ has $h$ consecutive zeros, none of the $h-1$ interior vertices on the first circle can occur in (8). Indeed both incident edge coefficients and the joining coefficient vanish. So $G(X)=0$ by (6)–(7). Likewise for $d<p$, $d$ consecutive ones force vanishing on the second circle. If $h=p$, the all-zero input gives $M=C_{E'}$ with no $e$-vertex; if $d=p$, the all-one input gives $M=C_E$ with no $f$-vertex. Both vanish upon pairing by the positive bidegrees. Bounds greater than $p$ impose no word relation at this length.

Use $G$ on Boolean strings as a cyclic functional on words of length $p$, taking the letters $a,b$ to zero, one. This kills the relations by the preceding checks. It kills words with more than $s$ letters $v$ in the alphabet $a,v$: a word marked at $I$ has functional value the coefficient of $\prod_{i\in I}X_i$ in $G$, by $v=b-a$ and multilinearity. To evaluate the functional on (3) we need just the partial derivative $\partial_{X_0}G$ at $X_i=T$ for every $i$. At these arguments the joining coefficients vanish and

```math
M=T C_E+(1-T)C_{E'} .
```

In $K_0\wedge M^{[s-1]}$, only the part

```math
T^A(1-T)^B(e_1\wedge f_1-e_0\wedge f_0)
                     \wedge C_E^{[A]}\wedge C_{E'}^{[B]}
```

has the right bidegree. By (6)–(7) its value under the two forms is **exactly** $T^A(1-T)^B$. The other choice $u\wedge w'$ gives the same answer. Hence

```math
G(Z)=\int_0^1 T^A(1-T)^B\,dT
                          =\frac{A!\,B!}{s!}\ne0 .             \tag{9}
```

Here $G(Z)$ denotes the induced linear functional, and the elementary integral is first evaluated over the rationals. This proves Theorem B.

## 5. The commutative matrix

Take $s<p$; under the hypotheses of Theorem A this implies $h,d\ge2$. Use $s$ labels, and let the $Q_i$ in (4) be generic $s$-by-$s$ matrices with commuting indeterminates. Entries have weight $i$ and ordinary degree one. Impose zero on weights $>p$, ordinary degrees $>s$ and all entries of $H_j$ for $j>d$. This is a finite local algebra and the length-$h$ companion matrix has zero $H$-th power by (4).

For clarity, the distinct-label argument of [S, §5] works without equality of the two bounds. Give a monomial of weight $p$ value zero unless it is a single directed cycle of $l\le s$ arrows on distinct labels. An entry of $Q_i$ is an arrow of length $i$. Place the $l$ vertices on the $p$-circle at the specified successive distances. The value is the coefficient of the marked monomial of $G$ on this set, divided by the falling factorial $(s)_l$. Use zero on all other weights.

For a matrix entry of $H_j$ with $j>d$, after fixing the complementary path of arrows one sums over all subdivisions of a stretch of length $j$. If the exterior path has $c$ arrows it fixes $c+1$ labels (one anchored label if $j=p$ with equal endpoints); for a contribution to exist $c<s$. The internal count $(s-c-1)_{l-c-1}$ cancels the denominator down to $1/(s)_{c+1}$, independent of the subdivision. Missing terms have coefficient zero, since a gap $>h$ gives $h$ consecutive unmarked letters, or because the degree exceeds $s$. Thus the sum inserts $b=a+v$ at all $j-1\ge d$ interior sites and vanishes. This proves descent. In the logarithm (5), the distinct labels cancel the falling factorial, and each marked necklace of size $l$ has $l$ possible initial marks, cancelling the logarithmic denominator. The resulting value is (9).

If $s\ge p$, take $p$ pure length-$h$ shifts and add $x_i$ times the identity to the $i$-th block over $k[x_1,\ldots,x_p]/(x_i^2:1\le i\le p)$. The $H$-th power is zero since $H\ge h+1$; the coefficient of $\prod x_i$ in $S$ is $-h^p(p-1)!\ne0$. Indeed the first trace term in its integral definition uses only one variable at a time. This proves Theorem A.

## 6. Unequal bounds at longer periods

Let $m=p^j,\ j\ge1,\ L=mp$. Write $Z_m$ for the sum of the $m$-fold repetitions of the same mixed necklaces, in the cyclic quotient of $A_{h,d}$. Let $h,d\ge2$ and

```math
a_0=\lfloor(L-1)/h\rfloor,\qquad
             b_0=\lfloor(L-1)/d\rfloor .
```

Necessarily the order of visibility is at least $\max(m,1+a_0+b_0)$. A refined necessary test through order $t<L$ is that some polynomial $P$ of degree $<t$, divisible by $T^{a_0}(1-T)^{b_0}$, satisfy

```math
\sum_{i=1}^{p-1}\frac1i[T^{mi-1}]P\ne0 .  \tag{10}
```

This follows from [M, (2)] applied to $vU^{L-1}$ and any functional detecting $Z_m$. Equivalently one may test the finitely many monomial multiples of the indicated divisor of degrees $<t$.

For a sufficient test, take nonnegative $A,B$ such that

```math
2A+1,\ 2B+1<p,\quad
  a=mA+(m-1)/2\ge a_0,\qquad b=mB+(m-1)/2\ge b_0 .
```

Then $Z_m$ is visible through order $a+b+1=m(A+B+1)$. Use (8) on $L$ sites, replacing $A,B,s$ by $a,b,a+b+1$. The two cocycles of lengths $2a+1,2b+1$ exist by [M, §3]: both lengths are $m$ times odd positive numbers less than $p$. Their maximum spacings are bounded by $L/(a+1),L/(b+1)$, strictly below $h,d$ respectively since $a+1,b+1$ are prime to $p$ and $>1$. The rotation primitive still exists on each orbit because each orbit size is a multiple of $p$.

For this argument use integral divided wedge powers. Multilinearity and the contraction calculation remain true: for a decomposable increment $K$,

```math
(M+XK)^{[s]}=M^{[s]}+XK\wedge M^{[s-1]},
           \qquad D M^{[s]}=(D M)\wedge M^{[s-1]} .
```

These are integral polynomial identities, checked over the rationals in universal entries. The value of the partial derivative at the diagonal is still $T^a(1-T)^b$: the same unique-facet calculation of [M, §5] applies to the $L$-site configuration, since [M, §3] proves affine independence and strict general position there. Thus (10) for this particular functional evaluates to

```math
\begin{split}
   & [T^{(m-1)/2}](1-T)^{(m-1)/2}\,
                 \int_0^1 T^A(1-T)^B\,dT\\
   &\hspace{25mm}=(-1)^{(m-1)/2}\frac{A!\,B!}{(A+B+1)!}\ne0 .
 \end{split}
```

Indeed after factoring out $T^{(m-1)/2}(1-T)^{(m-1)/2}$ the remaining polynomial is the substitution of $T^m$ in $T^A(1-T)^B$. This proves the assertion. In particular the two tests give equality whenever $a=a_0,\ b=b_0$ in this range. The long-period assertions are in the noncommutative cyclic space only; the denominators in §5 preclude using that argument unmodified at order $p$ or higher.
