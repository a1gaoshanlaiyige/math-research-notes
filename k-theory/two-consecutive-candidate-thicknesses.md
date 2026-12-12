# Two consecutive candidate thicknesses for a single transfer

> **导读**　设 $W=\lceil\sqrt{12p}\rceil$。第一层只加一张有限平坦推前的最小厚度，现在只剩 $W-2$ 与 $W-1$ 两种可能。证明下界时，单生成特纤维用对称二次关系拉开相邻指数；非单生成时则把乘法矩阵分解为两个矩形矩阵，再交换乘法顺序。正是这个换序让幂零长度缩短一格。本文为未经同行评议的研究稿。

## 1. Statement and the integer upper bound

Let $k$ be a finite field of characteristic $p\ge211$ and set

```math
W=\left\lceil\sqrt{12p}\right\rceil .
```

Use the first-layer test of [*The leading constant for one finite flat transfer*](the-leading-constant-for-one-finite-flat-transfer.md), abbreviated [L]. Thus one retains all pullbacks on $G[I_A]$ for smooth commutative formal Lie groups over $k$, with $I_A=\operatorname{rad}A,\ I_A^D=0$ for finite commutative $k$-algebras, and adds one transfer for a finite flat map $A\to B$ with the same bound at both ends. Sufficient means that for every pair the linear maps retained on tangent spaces are exactly those commuting with the residual Cartier operator. For formal Jacobians this uses the relative $K_0$ of the curves and ordinary finite flat pushforward.

**Theorem.** The minimum sufficient thickness $D_p$ satisfies

```math
W-2\ \le\ D_p\ \le\ W-1 .             \tag{1}
```

In fact **every** transfer below $W-2$ is invisible. No rank restriction is imposed.

We need the integer

```math
E_p=\min_{6\le H<p}\{H+L(H)\},\qquad
       L(H)=3\lfloor p/H\rfloor+1+\mathbf1_{2(p\bmod H)>H}
```

from [L]. It equals $W-1$. The lower estimate follows from $L(H)\ge3p/H-1$. For the other direction choose an integer $n$ nearest to $W/6$, and put $H=W-3n$. Then

```math
nH=\lfloor W^2/12\rfloor\ge p ,
```

by completing the square and checking $W\bmod 6$. Both factors exceed 1 and $6\le H<p$, so primality makes the inequality strict. Hence $L(H)\le3n-1$, as desired. The construction of [L, §2] gives the upper bound in (1).

## 2. A matrix consequence and the reduction

We will use the following direct matrix version of [L, §4]. Let $A$ be a commutative local Artinian algebra with residue field $k$ and radical $\mathfrak n$. Put

```math
S(X)=\big(\operatorname{tr}(X^p)
                            -(\operatorname{tr}X)^p\big)/p
```

for the integral polynomial evaluated on a square matrix $X$. If $h_X$ is its largest Jordan length modulo $\mathfrak n$ (the reduction being nilpotent), then

```math
\begin{gathered}
  \mathfrak n^{d-h_X+1}=0,\qquad
     \mathfrak n^a X^b=0\quad(a+b\ge d),\qquad S(X)\ne0\\
                               \Longrightarrow\quad d\ge E_p-2. \tag{2}
 \end{gathered}
```

Only $d<E_p-2<p$ needs to be excluded. In that case $p\le h_X(d-h_X)$ by counting radical entries in closed walks of length $p$. These are exactly (4) of [L]; from that display onwards its proof uses only the matrix, its special Jordan lengths, and the two power bounds, not that it acts on a ring.

Suppose now there is a non-invisible transfer at $D<W-2$. By [L, §1] one may split residue fields by finite separable extension, take local components with a common residue field (again denoted $k$), and find $x\in I_B$ with $X=m_x$ over $A$ satisfying $S(X)\ne0$. Write

```math
B_0=B/\mathfrak nB,\qquad
          \mathfrak b=\operatorname{rad}B_0,\qquad
          h=\min\{j:\mathfrak b^j=0\},\qquad t=D-h .
```

A nonzero product of $h-1$ radical elements in $B_0$ lifts to a member of an $A$-basis of $B$. Hence

```math
\mathfrak n^{t+1}=0,\qquad
       \mathfrak n^a X^b=0\quad(a+b\ge D),\qquad p\le ht.        \tag{3}
```

The last inequality follows again by counting radical entries, using that the special Jordan lengths are at most $h$. In particular $h,t\ge2$. We separate the two possible shapes of the special fibre.

## 3. The nonmonogenic case: switching the factors

Suppose $\dim_k\mathfrak b/\mathfrak b^2\ge2$. Choose an $A$-basis of $B$ starting with 1 and lifting a $k$-basis of $\mathfrak b$ in all remaining positions. Include among the latter a basis of the socle $\operatorname{soc} B_0=\operatorname{ann}_{B_0}\mathfrak b$. Call the coordinate at 1 the scalar coordinate.

For a lift $y$ of a socle vector, the scalar coordinate of $xy$ belongs to $\mathfrak n^2$. In fact $xy\in\mathfrak nB$. Choose $v\in I_B$ with tangent class outside the span of that of $x$. Compare

```math
(xy)v=(yv)x
```

in $\mathfrak nB/\mathfrak n^2B=(\mathfrak n/\mathfrak n^2)\otimes_k B_0$, and project the second factor of these products to $\mathfrak b/\mathfrak b^2$. Both $xy$ and $yv$ are in $\mathfrak nB$, so only their scalar coordinates contribute. This proves the assertion even when the tangent class of $x$ is zero.

Let $R:C\to B$ be the map from a finite free $A$-module whose columns are all the non-scalar basis vectors and a set of generators of $\mathfrak n$ times 1. Its image is $I_B$. Factor $X=RT$ by taking the non-scalar rows of $X$ unchanged in $T$, and expanding the scalar row in the given generators of $\mathfrak n$. On the chosen socle columns the coefficients in that expansion may be taken in $\mathfrak n$ by the preceding assertion. Thus the reduction $T_0$ kills $\operatorname{soc}B_0$, and

```math
T(I_B^{D-1})=0.                       \tag{4}
```

Indeed $I_B^{D-1}$ lies in the socle of $B$. In a free basis the subspace annihilated by $\mathfrak n$ is $(\operatorname{soc}A)\otimes_k B_0$, with action through $B_0$; the part also annihilated by $I_B$ is precisely $(\operatorname{soc}A)\otimes_k\operatorname{soc}B_0$. This proves (4) using the reduction of $T$.

Put $Y=TR$ on $C$. Rectangular cyclic trace gives $S(Y)=S(X)$, first over the integral polynomial ring in the entries of $R,T$, then after substitution. But now $h_Y\le h-1$, since $T_0 X_0^{h-2}R_0=0$ by $\mathfrak b^{h-1}\subseteq\operatorname{soc}B_0$. Also

```math
\mathfrak n^a Y^b=0\quad(a+b\ge D-1).
```

For $b\ge1$ use $Y^b=T X^{b-1}R$, $\operatorname{im}R=I_B$ and (4); for $b=0$ use (3). Finally $\mathfrak n^{(D-1)-h_Y+1}=0$ by (3). Taking $d=D-1$ in (2) gives $D\ge E_p-1=W-2$, a contradiction.

## 4. The monogenic case: straightening pairs of exponents

Suppose $\dim_k\mathfrak b/\mathfrak b^2=1$. We may choose the witness with nonzero tangent class. Indeed add a scalar multiple of a lift of a tangent generator, and take the scalar in a sufficiently large finite extension. The condition $S(X)\ne0$ is a nonempty polynomial open condition on this line, and the tangent requirement excludes at most one value. Extension preserves (3) and the local split fibres. Now $1,x,\ldots,x^{h-1}$ is an $A$-basis, and

```math
x^h=\sum_{d=1}^h q_d x^{h-d},
                   \qquad q_d\in\mathfrak n .
```

Give $q_d$ weight $d$. The value $S(X)$ is a polynomial homogeneous of weight $p$ in these variables, by the characteristic polynomial. We prove every monomial of this weight is zero.

Take a monomial of ordinary degree $l$. Only $2\le l\le t$ matters by (3) and $h<p$. Set

```math
H=D-l+2,\qquad
         g=\min(h,H-h-1),\qquad G=\max(h,H-h).
```

Here $H\ge h+2$. We work at degree $l$ modulo terms of the same weight and **higher** ordinary degree. This is legitimate by descending induction from $l=t$.

First, every factor has index $d\le g$ or the monomial vanishes at this stage. For $d>H-h-1$, the coefficient of $x^{H-1-d}$ in $x^{H-1}$ is $q_d$ plus higher-degree terms. Multiply by the other $l-1$ radical factors and use $H-1+l-1=D$. Next, for every $G<s\le2g$ the relation

```math
\sum_{a+b=s,\ 1\le a,b\le g}q_a q_b=0   \tag{5}
```

may be used with any $l-2$ outside factors. Indeed $2g\le H-1$; take the coefficient of $x^{H-s}$ in $x^H$. It has no linear term since $s>h$, and the power bound applies because $H+l-2=D$. Each indicated ordered pair occurs once since after the first reduction $H-a\ge h$, and after the second $H-s<h$. Other quadratic terms have a forbidden index and were removed in the first step.

Use (5) to replace the most balanced pair with fixed sum $s>G$ by the remaining pairs. Its coefficient is 1 or 2, invertible here. Each replacement strictly increases the sum of squares of the indices, so the process terminates. In a remaining monomial every two indices above $G/2$ differ by at least two.

We have

```math
lH\le (D+2)^2/4\le(W-1)^2/4<3p .            \tag{6}
```

If $g\le H/3$, the weight is already too small. Otherwise $G\le H-g$ and $G\ge H/2$, so $\rho=g-G/2>0$ and $\rho\le H/4$. By the spacing rule the weight is at most

```math
\begin{split}
 lG/2+\sum_{j\ge0}(\rho-2j)_+
  &\le lG/2+\rho+\rho^2/4\\
  &\le lH/3+\rho(1+H/16-l/3).
 \end{split}                                                    \tag{7}
```

In the last line we used $H/3-G/2\ge\rho/3$, which is just $g+G\le H$.

If $lH<2p$ there is no candidate since $g\le H/2$. Otherwise $lH\ge2p>(l+H)^2/6$ by (6), hence $l/H>2-\sqrt3$. This gives $l\ge3+3H/16$ for $H\ge38$; for $H\le37$ the same inequality follows from $l\ge422/H$. Thus (7) is at most $lH/3<p$. There is no surviving weight-$p$ monomial, proving the induction and the theorem.

The proof gives a separate obstruction in the monogenic case without the cyclic trace calculation. The latter enters the general lower bound only after the rectangular switch, on a matrix that need no longer be a multiplication matrix.
