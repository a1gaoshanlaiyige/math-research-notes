# Rank and thickness cannot both be small

> **导读**　一张有限平坦推前最少能把厚度压到多低？答案竟要看是否允许特殊纤维有许多条 Jordan 链。任意秩能到 $\sqrt{12p}+O(1)$，但特殊纤维单生成时，第一层至少要 $(3/2-o(1))p^{2/3}$。反过来，接近最薄的推前必须有线性于 $p$ 的秩下界，而且大量秩必须用在长链上。
>
> 方法是给特征多项式加一个可变指数。它的对数在次数 $p$ 有一个例外，但求两次指数导数就能避开这个例外。许多整数点同时成为高重根。另一个只用整数差分的论证适用于所有层，给出 Jordan 链长度必须相差多大的限制。这是未经同行评议的研究稿。

## 1. The two costs

Work over a finite field $k$ of characteristic $p$. We test smooth commutative formal Lie groups on the radicals of finite commutative $k$-algebras, retaining all pullbacks and adding a single transfer along a finite flat algebra map. At thickness $D$ the $D$-th power of the radical at **each** end must be zero. At the first layer $2\le D\le p$, all maps of tangent spaces are available before adding transfers. A transfer is *invisible* if it imposes no further condition for any pair of groups. It is *sufficient* if the surviving maps are exactly the maps commuting with the residual Cartier operator. For formal Jacobians these are tests on relative $K_0$ with ordinary finite flat direct image.

In the first layer the minimum sufficient thickness with unrestricted rank is $\lceil\sqrt{12p}\rceil-2$ or $\lceil\sqrt{12p}\rceil-1$ for $p\ge211$, by [*Two consecutive candidate thicknesses*](two-consecutive-candidate-thicknesses.md). Here are restrictions in the opposite direction.

**Theorem A.** Let $p$ tend to infinity.

1. If the local geometric special fibres are monogenic, a non-invisible transfer requires

```math
D\ge(3/2-o(1))p^{2/3}.                \tag{1}
```

In particular the difference from the unrestricted thickness is a difference of **exponents**. For comparison, the monogenic construction in [*A common denominator for transfer tests*](a-common-denominator-for-transfer-tests.md) gives $D=O((p\log p)^{2/3})$.
2. If $D=(\sqrt{12}+o(1))\sqrt p$, a non-invisible transfer must have rank greater than $p/18$ for all sufficiently large $p$. In fact this much rank is already needed in the longest $D$ Jordan chains of a single witness on one split local component. In particular $\gg\sqrt p$ chains of length $\gg\sqrt p$ are needed.

In the second assertion one takes the maximum rank over target components if the finite locally free rank varies. The same proof gives a trade-off for an arbitrary bound on the **number** of chains. We also prove a restriction on their **spread**, including at higher layers.

**Theorem B.** Put $N=p^r,\ m=p^{r-1}$ with $r\ge1$, and $m<D\le N$. If a transfer is not invisible, there is a split local component and a radical element whose multiplication has special Jordan lengths with minimum $u$ and maximum $h$ satisfying

```math
D+h-u\ \ge\ 4\sqrt N-4N^{1/4}-2. \tag{2}
```

In particular, equal lengths on a witness force at least $4\sqrt N-O(N^{1/4})$, even with arbitrarily many blocks. At the first-layer optimum, $h-u\ge(4-\sqrt{12}-o(1))\sqrt p$. A more precise trade-off than (2) will be used for Theorem A.

## 2. Matrix conventions and the two degree bounds

We use the transfer criterion in [*Cubic transfers*](cubic-transfers-recover-frobenius.md) and [*One finite flat transfer*](finite-flat-transfer-and-nonliftable-rings.md). In the range of Theorem B, pullbacks retain $W(k),V$-maps on the quotient of typical curves by $V^r$, and a sufficient transfer imposes exactly the additional commutation with $F$. For non-invisibility it is necessary that, after a finite separable extension splitting the residue fields, on some local component $A\to B$ there be an $x\in I_B=\operatorname{rad} B$ such that

```math
S_j(X)^m\ne0\quad\text{for some }j\ge1,      \tag{3}
```

where $X$ is multiplication by $x$ on the free $A$-module $B$ and $S_j$ is the $j$-th Witt coordinate of the sum of Teichmüller lifts of the characteristic roots. These are integral polynomials evaluated before reduction. In splitting products, cross terms in the positive coordinates from zeroth coordinates alone have degree at least $p$ in the radical, so their $m$-th powers vanish. We need only the necessary implication. When $r=1$ we can take $j=1$: every higher weight is at least $p^2$, while a radical entry in a closed walk can pay for at most $h$ positions as explained below.

Write $\mathfrak n=\operatorname{rad}A$; let $h_1\ge\cdots\ge h_c$ be the special Jordan lengths, $h=h_1,\ u=h_c$, and $d=\sum_i h_i$. We have

```math
\mathfrak n^{D-h+1}=0,\qquad
    \mathfrak n^a X^b=0\quad(a+b\ge D),\qquad
    N\le mp^j\le h(D-h).                                      \tag{4}
```

Indeed $x^{h-1}$ is nonzero modulo $\mathfrak n B$, hence a member of some basis, giving the first bound. The second follows from the thickness of $B$. To see the third one can expand principal minors in a lifted Jordan basis: every cycle of length $i$ needs at least $\lceil i/h\rceil$ radical entries since a run of $h$ constant shifts is zero. The polynomial $S_j^m$ is homogeneous of weight $mp^j$ for elementary symmetric coefficients of weight their index.

Choose the basis by lifting the starting vectors $v_i$ of the special chains and taking all $X^b v_i,\ 0\le b<h_i$. Write

```math
X^{h_j}v_j=\sum_i\sum_{b=0}^{h_i-1}q_{ib;j}X^b v_i,\qquad
 Q_{ij}(z)=\sum_{b=0}^{h_i-1}q_{ib;j}z^{h_i-b},\qquad
                  E(z)=\det(1-zX)=\det(1-Q(z)).
```

Here $q_{ib;j}\in\mathfrak n$. For the determinant identity, write $X=J+UP$ with $J$ the constant shift, $P$ reading off last coordinates and $U$ the columns of corrections. Then $Q=zP(1-zJ)^{-1}U$; use the rectangular determinant identity. Put $H=(1-Q)^{-1}$. The coefficient of $z^s$ in $H_{ij}$ is the last coordinate on chain $i$ of $X^{s+h_j-1}v_j$. Indeed the generating series of last coordinates starting at $v_j$ satisfies the recursion with initial term $z^{h_j-1}e_j$ and returns given by $Q$. Thus

```math
\begin{split}
      \deg E&\le d,\qquad \deg E^{-1}\le cD-d,\\
      \mathfrak n^a [z^s]H_{ij}&=0\qquad(s>D-h_j-a).
 \end{split}                                                    \tag{5}
```

The inverse determinant estimate uses the individual column bounds. We may also use

```math
\deg E\le d_*=\sum_{i=1}^{\min(c,D-h)}h_i,             \tag{6}
```

since principal minors of $Q$ with more than $D-h$ rows are zero.

If the special fibre is monogenic, a witness may always be taken with $c=1$. Over a split residue field the fibre is $k[x_0]/x_0^d$. Add to the witness a scalar multiple of a lift of $x_0$ in the radical. Nonvanishing in (3) is a nonempty polynomial open condition on this line, while generation excludes at most one scalar if $d\ge2$. A further finite extension supplies a simultaneous choice; the bounds and split local structure persist.

## 3. A polynomial in the exponent

In this section $r=1$, so $D\le p$ and $\mathfrak n^p=0$. We can assume $p\ge5$. Define

```math
Z=\log E,\qquad
             \Phi(T)=[z^p]\exp(TZ)\ \in A[T].
```

Use the logarithm and exponential truncated before radical order $p$. They are inverse and have the usual commutative identities by the integral identities through order $p-1$ over $\mathbf Z_{(p)}$. For $1\le s<p$,

```math
[z^s]Z=-\frac{\operatorname{tr}(X^s)}s,
               \qquad [z^p]Z=-S_1(X).                         \tag{7}
```

The second equality needs care. Over the integral polynomial ring of the entries of $Q$ the coefficient of $z^p$ in the full rational logarithm is $-\operatorname{tr}(X^p)/p$. In ordinary degrees below $p$ in those entries this equals $-S_1(X)$, since $(\operatorname{tr}X)^p$ has order at least $p$. These degrees are integral at $p$; discarded terms in the integral Witt polynomial vanish on substitution. This proves (7).

Now $\deg_T\Phi\le D-h<p$. It has zeros at 0 and 1 provided $d_*<p$; for the count with $d$ in place of $d_*$ it suffices that $d<p$. We have $\Phi'(0)\ne0$, so in this range $\Phi''\ne0$. Indeed a polynomial of degree less than $p$ with zero second derivative is linear, and two distinct roots would then contradict (7). A nonzero $k$-linear projection of its coefficients, meaning one not killing the polynomial, allows the ordinary root count over the residue field.

Let $b\ge2$ be at most $\lfloor D/2\rfloor$. For any integer $a$, including a negative one,

```math
\Phi^{(b)}(a)=[z^p]E^a Z^b .
```

As there are at least two factors of $Z$, no coefficient of index $p$ or higher in $Z$ contributes. In a surviving term from $Z^b$ each factor must have index at most $D-b$: the other $b-1$ belong to $\mathfrak n$, so use (4) and (7). Put $x_b=p-b(D-b)$. Hence the displayed derivative vanishes when

```math
0\le a,\quad a d_*<x_b
        \qquad\text{or}\qquad
  a<0,\quad (-a)(cD-d)<x_b .
```

These intervals are nested as $b$ increases. At $b=2$ all integers counted must be distinct modulo $p$, since otherwise the consecutive interval would already include all residues, impossible for $\Phi''$. The derivative orders are below $p$, so the nested intervals count multiplicities. We obtain the finite bound, for $d_*<p$,

```math
D-h-2\ \ge\
  \sum_{\substack{2\le b\le D/2\\ x_b>0}}
    \left(\left\lceil\frac{x_b}{d_*}\right\rceil+
          \left\lceil\frac{x_b}{cD-d}\right\rceil-1\right).      \tag{8}
```

The denominators are positive by (4).

Here is a simple consequence for bounded $c$. It suffices to work on sequences with $D=O(p^{2/3})$; then $d\le cD<p$ eventually. Use $b\le\lfloor p/D\rfloor\le D/4$ by (4), replace $d_*$ by $d$, and use

```math
\sum_{b=2}^{\lfloor p/D\rfloor}(p-bD)
                  \ge p^2/(2D)-3p/2 .
```

With $y=d/c\le h$, (8) implies

```math
\begin{split}
       p^2-3pD
       &\le 2c y(D-y)(D-h+p/D)\\
       &\le (8/27)cD^3+(c/2)pD .
 \end{split}                                                    \tag{9}
```

Here $y(D-y)^2\le4D^3/27$. Thus $D\ge(3/2-o(1))(p^2/c)^{1/3}$ for bounded $c$, proving Theorem A(1).

## 4. Integer differences without a restriction on the layer

Return to arbitrary $m,D$ in Theorem B, and put $P=mp^j$ for the nonzero coordinate in (3). We first turn this into a statement about **matrix** powers of $Q$, not scalar powers of its determinant:

```math
S_j(X)^m=[z^{P}]
                        \sum_{a=1}^{p-1}\frac{\operatorname{tr}(Q^{ma})}{a}.
                                                                 \tag{10}
```

Indeed, over the universal integral polynomial ring of the corrections, the ghost identity gives

```math
\operatorname{tr}(X^{p^j})
      =p^j S_j(X)+\sum_{i=0}^{j-1}p^i S_i(X)^{p^{j-i}} .
```

Every term in the sum has ordinary order at least $p$. Through order $p-1$ we can therefore read $S_j$ from the negative logarithm of $E=\det(1-Q)$ in weight $p^j$, giving the trace series as in (7). The error of order $p$ disappears upon taking the $m$-th power, since $\mathfrak n^{mp}=0$. In characteristic $p$, $(\operatorname{tr}U)^m=\operatorname{tr}(U^m)$, for instance by grouping cyclic words or by a universal matrix identity. This proves (10).

Fix a positive integer $R$. There is a nonzero product of entries

```math
\prod_{a=1}^k [z^{s_a}](Q^{r_a})_{i_a j_a},
       \qquad
           \sum s_a=P,\qquad
           1\le r_a<2R,\qquad \ell=\sum r_a,\qquad
                        k\le1+\ell/R.                          \tag{11}
```

We additionally require all but at most one block to have length at least $R$. Start with a nonzero term of (10); if its exponent is at least $R$, split it into blocks of length $R$, absorbing the remainder into the last one. Otherwise keep the single short block. Expand in intermediate indices and weights and retain a nonzero summand. Among all products (11) take one with $\ell$ maximal; it is at most $D-h$ by (4).

For one block put $r'=r_a,\ s=s_a$, and let $w$ be the product of the other factors. Set $v=D-u-\ell+r'$, positive since $\ell\le D-h$. For every integer $t$ use the finite expansion

```math
w[z^s](1-Q)^t
                    =\sum_{\nu\ge0}(-1)^\nu\binom t\nu
                                                   w[z^s]Q^\nu. \tag{12}
```

Binomial coefficients here are **integers reduced afterwards**. For $t\ge0$ the left side is zero if $th<s$. For $t<0$ it is zero if $(-t)v<s$, since every factor $H$ in $H^{-t}$ has its degree bounded by $v$ after multiplication by $w\in\mathfrak n^{\ell-r'}$, by (5).

If $\lceil s/h\rceil+\lceil s/v\rceil-1\ge r'+1$, this gives $r'+1$ consecutive integer zeros. The matrix of $\binom t\nu$ at those arguments and $0\le\nu\le r'$ has determinant one over the integers: take successive forward differences. Thus the term with $\nu=r'$ is a linear combination of terms with $\nu>r'$. In the designated entry one such term must be nonzero. If $\nu\ge R$, split it into blocks of length $R$ with the remainder absorbed into the last block, and retain a nonzero summand. If $\nu<R$, the block being replaced was itself short, so one may leave the new block unsplit. In both cases the block convention holds with strictly larger $\ell$, a contradiction.

Consequently $s/h+s/v\le r'+1$. Summing over (11) gives the stronger bound

```math
P\ \le\
       (\ell+1+\ell/R)
       \frac{h(D-u-\ell+2R-1)}{h+D-u-\ell+2R-1},
             \qquad 1\le\ell\le D-h.                          \tag{13}
```

The fraction is at most a quarter of its denominator. Completing the square in $\ell$ gives

```math
N\le P\le (1+1/R)(D+h-u+2R)^2/16 .
```

Use $R=\lceil N^{1/4}\rceil$ and $(1+1/R)^{-1/2}\ge1-1/(2R)$ to obtain (2). This argument does not require $\ell<p$, nor commutation of the coefficient matrices of $Q$.

## 5. Long chains at the first-layer optimum

Assume now $D=(C+o(1))\sqrt p,\ C=\sqrt{12}$. For each witness in (3) take $R=\lceil p^{1/4}\rceil$ in (13). We claim

```math
h/\sqrt p\ \ge\ 1/(C-2)-o(1).                   \tag{14}
```

Indeed pass to a subsequence where $h/\sqrt p\to x,\ \ell/\sqrt p\to y$; both are positive by (4) and (13). Dropping $u$ in (13) only increases the bound. Write $v=C-y$; we get

```math
1\le\frac{(C-v)xv}{x+v}.
```

In particular $C\ge v+1/v+1/x\ge2+1/x$. This proves (14).

Suppose $d_*\le p/18$ on a subsequence. For every $a=0,\ldots,17$ the multiplicity estimate in §3 gives a zero of $\Phi''$ at $a$ of multiplicity at least

```math
\left(\frac{C-\sqrt{C^2-4w_a}}{2}-o(1)\right)\sqrt p,
                    \qquad w_a=1-a/18.
```

Indeed take consecutive $b$ starting at 2 with $b(D-b)<p w_a$ and $b\le D/2$. For the smaller root $\rho$ of $\rho(C-\rho)=w$, one has $\rho=w/C+\rho^2/C\ge w/C+w^2/C^3$. Thus the degree of $\Phi''$, divided by $\sqrt p$, has lower limit at least

```math
\frac{19}{2C}+\frac{19\cdot37}{108 C^3}
                              > C-\frac1{C-2}.
```

This contradicts (14) and $\deg\Phi''\le D-h-2$. Therefore $d_*>p/18$ eventually, proving Theorem A(2). For example, among the longest $D$ chains those shorter than $\sqrt p/200$ contribute at most $D\sqrt p/200$, and each remaining chain contributes at most $D$. This gives the claimed number of long chains.

The rank conclusion is a lower bound, not an optimal construction. In particular it does not identify the least rank at the two possible extremal thicknesses. The gap between $p^{2/3}$ and $(p\log p)^{2/3}$ in the monogenic case is a different question.
