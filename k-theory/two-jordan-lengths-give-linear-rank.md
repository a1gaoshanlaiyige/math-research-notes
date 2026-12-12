# Two Jordan lengths give linear rank at optimal leading thickness

> **导读**　第一层的最小厚度已经只差一个整数，但原先达到这个范围的推前要用约 $p^{3/2}$ 的秩。能不能把秩也压到已知下界的量级？可以。只保留长度 $q$ 和 $2q$ 的两种 Jordan 链，厚度取 $\lceil\sqrt{12p}\rceil$，秩不超过 $3p+O(\sqrt p)$。核心是这两个长度在取 syzygy 时交换，且稳定自同态代数分解成两个很小的因子。这里优化的是两个量的阶，不主张秩的常数 3 最优。本文为未经同行评议的研究稿。

## 1. The simultaneous bound

Let $k$ be a finite field of characteristic $p$. Test smooth commutative formal Lie groups on the radicals of finite commutative $k$-algebras, at a common thickness $D$: each radical has $D$-th power zero. Keep all pullbacks, and require compatibility with one additive transfer along a finite free algebra map. In the first layer $2\le D\le p$ the maps available before adding the transfer are exactly the linear maps on tangent spaces. Say that a transfer is **sufficient** if it cuts these down, for every pair of groups, precisely to the maps intertwining the residual Cartier operator $F$. For formal Jacobians these are the tests on relative $K_0$ with ordinary finite flat pushforward.

**Theorem A.** Let $p\ge211$, and put

```math
W=\lceil\sqrt{12p}\rceil,\qquad
                 q=\lfloor W/6+1/2\rfloor .
```

There is a sufficient transfer at thickness $W$ of rank at most

```math
3q(W-3q+1) < 3p+6q.                   \tag{1}
```

It is defined over the prime field, with local source and target and no residue field extension.

For comparison, with no rank constraint the least sufficient thickness is $W-2$ or $W-1$ by [*Two consecutive candidate thicknesses*](two-consecutive-candidate-thicknesses.md). The construction there uses order $p^{3/2}$ rank. In the other direction [*Rank and thickness cannot both be small*, Theorem A](rank-and-thickness-cannot-both-be-small.md) requires rank $>p/18$ at any thickness $(\sqrt{12}+o(1))\sqrt p$ for large $p$. Thus one can attain the optimal leading thickness and the optimal **order** of rank simultaneously. The exact trade-off is not determined.

We prove a matrix assertion. For a square matrix $X$ over a ring of characteristic $p$, take the integral polynomial

```math
S(X)=\frac{\operatorname{tr}(X^p)
                                    -(\operatorname{tr}X)^p}{p}
```

before reduction. It is the first positive Witt coordinate of the sum of the Teichmüller lifts of the characteristic roots.

**Theorem B.** Suppose $3\le q$ and $3q<p$. Put $H=3q$. There is an integer $l$ with

```math
\lfloor p/q\rfloor\le l\le\lceil p/q\rceil
                                                                    \tag{2}
```

and a local Artin algebra $A$ with residue field $\mathbf F_p$ and radical $\mathfrak n$ such that

```math
\mathfrak n^{l+1}=0,\qquad X^H=0,\qquad S(X)\ne0
```

for a matrix $X$ over $A$ whose reduction has exactly $l$ Jordan blocks of length $q$ and $l$ of length $2q$. In fact every matrix with $X^H=0$ and just these two allowed special lengths, in arbitrary multiplicities over local Artin $k$-algebras with radical of $p$-th power zero and residue field $k$, has $S(X)\in\mathfrak n^l$.

## 2. Why we may keep only two lengths

We give the precise restriction of the argument of [*The exact radical depth of a nilpotent Witt trace*](exact-radical-depth-of-a-nilpotent-witt-trace.md), called [R]. In that paper the size cost of realizing a trace of order $l$ was $l\sum_{i=1}^{H-1}i$. A restriction on lengths is not free: it changes the stable endomorphism algebra and the homological calculation.

Work over the prime field. Set $R=k[x]/x^H$ here with $k=\mathbf F_p$, and $P_i=R/(x^i)$. Let $C\subset\{1,\ldots,H-1\}$ be stable under $i\mapsto H-i$, take $P=\bigoplus_{i\in C}P_i$, and put

```math
\Pi_C=\underline{\operatorname{End}}_R(P),\qquad
 B_C=\Pi_C[t;\Omega],\qquad tf=\Omega(f)t.
```

The underline divides out maps through free modules. An $i,j$ entry of $\Pi_C$ is spanned by maps sending $1$ to $x^u$ with

```math
\max(i-j,0)\le u<\min(i,H-j),\qquad
         \delta=2u-i+j .
```

Here $\delta$ is path degree. The automorphism $\Omega$ sends $(i,j,u)$ to $(H-i,H-j,u+j-i)$; it preserves this degree. Give $t$ path degree zero and polynomial degree one.

The restriction of [R, §§2–7, 9] we use is the following. Suppose that for these special lengths a nonzero example $S(X)$ exists with $X^H=0$ and radical power $s+1$ zero, $s\le p-2$. Then the least surviving universal order $l\le s$ has

```math
HH_{l-1}(\Pi_C;(\Pi_C)_{\Omega^l})
                                    _{\,lH-2p}\ne0.             \tag{3}
```

The twist is on the right, and the subscript after the parentheses denotes path degree. All $S$ lie in radical power $l$, and one can realize a nonzero one with radical power $l+1$ zero using $l$ copies of each length in $C$. This does not assert any direct implication between a nonzero group in (3) and a surviving trace.

Here are the restriction checks.

* In [R, §3] start the matrix slice with multiplication by $x$ on this $P$. The two linear maps are the commutator with $x$ and the derivative of the $H$-th power. Their representatives, projections and complements are chosen separately in each block $i,j$. The odd and positive even spaces are still $(B_C)_1,(B_C)_2$. In particular, one constructs a **new** path algebra with the retained indices; one does not take all paths in the original algebra that merely start and end there.
* In the equations for $X^H=0$ the quadratic terms are dual to multiplication of two degree-one entries. All overlap identities of [R, §4] follow from $[X,X^H]=0$ on the new matrix itself. For every degree-two entry the factorization starting with a unit arrow $e_i t$ exists and is unique, since $H-i\in C$; the same holds for the two unit arrows in the cubic overlap. Thus the filtered basis argument applies. The same closure is exactly what is needed to expand a positive bar factor into unit arrows followed by an arbitrary last arrow in [R, §6].
* The universal mixed-necklace trace has weight $p$, hence path degree $lH-2p$ at order $l$. A given nonzero matrix example brings it to a nonzero multiplicity trace modulo order $s+1$, so the first order exists. There is no order-one term of weight $p$. The marked change of basis in [R, §5] runs over the new degree-zero algebra $\Pi_C$, giving exactly the open-cut identities for this algebra. The cyclic comparison in [R, §§6–7] uses the split vertex algebra, the bar calculation just checked, the skew polynomial presentation and $l+1<p$; it gives (3). The preprojective resolution in [R, §8] is **not** being restricted.
* The upper realization uses [R, §9] unchanged: give each retained vertex $l$ labels. A complementary simple path with $f_i$ labels fixed at $i$ contributes the same factor $1/\prod_i(l)_{f_i}$ to every term of a matrix relation, where $(l)_b=l(l-1)\cdots(l-b+1)$. These are units. Thus the nonzero cyclic functional descends to the commutative quotient. Containment at all multiplicities follows by the slice and extends by scalars.

Take now $C=\{q,2q\}$. We have the required initial example with only length $q$, by the block companion construction of [*Square-root thickness*, §§3–6](square-root-thickness-for-one-finite-flat-transfer.md) for $h=q$. It satisfies $X^{2q}=0$ and $S(X)\ne0$, with

```math
s=2\lfloor p/q\rfloor+1\le p-2.
```

Here $p\ge11$. We need just that matrix, not its subsequent realization by a finite flat map. Equivalently one may allow zero multiplicity at $2q$, or add a pure shift of length $2q$.

## 3. A two-factor degree computation

Let $E$ have two idempotents and one arrow in each direction, with the product of any two arrows zero. Give each arrow path degree $q$. Put $D_q=k[z]/z^q$ with $z$ of path degree 2. Then

```math
\Pi_C=E\otimes_k D_q,\qquad
                  \Omega=\iota\otimes1,                         \tag{4}
```

where $\iota$ swaps both vertices and arrows. In fact the two diagonal entries each have exponents $0,\ldots,q-1$. The two crossing generators have exponents $q,0$, degree $q$ in both cases, and each admits $q$ successive powers $z^r,\ 0\le r<q$, with $z$ acting by multiplication by $x$. Both crossing products are $x^q$, zero in the stable diagonal entries. This proves (4).

Tensoring bimodule resolutions over the ground field computes the group in (3) by the Künneth sum

```math
\bigoplus_{i+j=l-1} HH_i(E;E_{\iota^l})\otimes_k HH_j(D_q).
                                                                  \tag{5}
```

For the first factor take the normalized bar resolution relative to the vertex algebra; its internal $i$ slots must all be crossing arrows. The outside coefficient is an idempotent or an arrow according as $i+l$ is even or odd, by closure with the twist. Hence the only possible path degree is

```math
q\big(i+((i+l)\bmod 2)\big).              \tag{6}
```

For the second factor the degrees lie in the following list:

```math
\begin{array}{c|c}
   j & \text{possible degrees}\\ \hline
   0 & 2r,\quad 0\le r<q\\
   2b>0 & 2bq+2r,\quad 1\le r<q\\
   2b+1 & 2bq+2r,\quad 1\le r<q .
 \end{array}                                                    \tag{7}
```

Indeed over $D_q\otimes D_q$ use the rank-one resolution with alternating differentials $z_1-z_2$ and $\sum_{a=0}^{q-1}z_1^a z_2^{q-1-a}$. Their product is zero; the first has cokernel of dimension $q$, and the second has image of dimension $q$ by taking its multiples by $1,z_1,\ldots,z_1^{q-1}$ and using $z_1=z_2$ on its image. This proves exactness. The free generators are shifted by $2bq$ and $2bq+2$ in degrees $2b,2b+1$; tensoring down gives alternating $0,qz^{q-1}$, with $q$ a unit. This proves (7).

If $j$ is even the degrees in (5) are therefore $lq+2r,\ 0\le r<q$. If $j$ is odd they are $(l-2)q+2r,\ 1\le r<q$. Matching $3lq-2p$ in (3) forces respectively

```math
lq-p=r \quad\text{or}\quad (l+1)q-p=r.
```

Since $q\nmid p$, this gives exactly the two candidates in (2). The realization of §2 proves Theorem B.

## 4. Returning to the transfer

Use the matrix of Theorem B on a free module $M$, and set

```math
C_0=A[x]/x^{3q},\qquad B=C_0\ltimes M
```

with $M$ square-zero and $x$ acting by $X$. Write $J=(\mathfrak n,x)\subset C_0$. Then $J^{3q+l}=0$ and $J^{3q+l-1}M=0$: the only remaining candidate in the latter is $\mathfrak n^l X^{3q-1}M$, zero since the special lengths are at most $2q$. Thus both radicals are killed at $3q+l$. Multiplication by $x$ adds to $X$ only a pure shift, so $S$ is nonzero. Whenever $3q+l\le p$ this suffices by [*Square-root thickness*, §§1–2](square-root-thickness-for-one-finite-flat-transfer.md); higher Witt coordinates vanish in that range.

For the $q$ in Theorem A we have $3\le q,\ 3q<p$. Completing the square gives

```math
q(W-3q)=\lfloor W^2/12\rfloor\ \ge p .
```

Indeed the discrepancy from $W^2/12$ is $3(q-W/6)^2<1$. Both factors exceed one, hence the inequality is strict. Thus $3q+\lceil p/q\rceil\le W$, and equality follows from the arithmetic-geometric mean inequality. The rank is

```math
3q(l+1)\le 3q(W-3q+1)<3p+6q.
```

Scalar extension to any finite field of characteristic $p$ preserves the witness and the thickness. This proves Theorem A.
