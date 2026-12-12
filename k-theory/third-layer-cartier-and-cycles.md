# Cartier extraction and a packing by permutation cycles

> **中文导读。** 对第三层 $N=p^3$，一张单生成的有限自由推前所需的厚度，这里从 $6p^2+O(p)$ 降到 $3p^2+O(p^{15/8})$。低位与高位可以重复使用同一批位置：低位先把各个剩余类里占用的位置数改成指定值，在这个分量中总权迫使留下唯一一个外幂基向量。它的系数由初等 Cartier 恒等式读出。高位则用置换的循环长度把所需的移动装进剩余类。没有证明常数 3 最优。本文为内部研究稿，未经同行评议。

## 1. Statement and reduction

Fix a finite field k of characteristic p and put $N=p^3,\ m=p^2$. Test smooth commutative formal Lie groups G of finite dimension by $G[I_A]$ on finite commutative k-algebras A with radical $I_A^D=0$. For $m<D\le N$, pullback-natural additive maps are maps of typical curves modulo $V^3$ respecting $W(k)$ and V. One transfer is called sufficient if additionally respecting that transfer imposes exactly F-compatibility, for all pairs of groups. Both endpoints of the transfer have to obey the radical bound. See [One finite flat transfer](finite-flat-transfer-and-nonliftable-rings.md) and [Packed alternants](packed-alternants-and-higher-frobenius-layers.md), denoted by [P].

**Theorem.** For all sufficiently large primes p there exists a sufficient monogenic finite free transfer of local k-algebras with unchanged residue field, of rank and thickness respectively

```math
d=\tfrac12 p^2+O(p),\qquad D=3p^2+O(p^{15/8}). \tag{1}
```

Here is the exact criterion from [P, §§2–3] that we will use. Set

```math
h=2p-1,\quad M=p^2-h,\quad E=k[x]/(x^M),\quad v_i=x^i .
```

On $\Lambda^{d_0}E$ let $D_j$ sum over the choices of one factor to move from $v_i$ to $v_{i+j}$, taking terms beyond the range to be zero. For $1\le U<p$, it suffices to show that the operator

```math
\mathcal L\mathcal H,\qquad
       \mathcal L=\prod_{j=1}^U D_j^{p-1},\quad
       \mathcal H=\prod_{j=1}^U D_{pj}^{p-1} \tag{2}
```

is nonzero, with

```math
d=d_0+h,\qquad
   D=\left\lceil\frac{p^3+d-1+U(p^2+h)}{U+1}\right\rceil\le p^3. \tag{3}
```

The operators commute: sending a list of distinct exponents to its alternant intertwines $D_j$ with multiplication by the power sum $P_j=\sum x_i^j$ in the truncated polynomial ring. This embedding of the exterior power is injective by disjoint monomial supports. Criterion (2) does not demand that we act on a specified vector.

## 2. The low digits

Use p lists, called lanes, one for each residue of a site $i\bmod p$; within a lane number the sites consecutively from zero. All lane lengths are at least $p-2$. Choose a nonnegative K with

```math
K+U\le p-2,\qquad d_0=pK+U.
```

Start with the exterior basis vector on the first $pK+U$ sites. Apply $\mathcal L$, and project onto the component with K occupied sites in each lane except lane $p-1$, which is to have $K+U$. In that component the **only** possible output fills the lowest sites in each lane. Indeed the least increase in total site index for the prescribed counts is that of replacing

```math
pK+j-1\quad\text{by}\quad pK+pj-1,\qquad 1\le j\le U,
```

which is exactly the weight $(p-1)\sum_{j=1}^U j$ of $\mathcal L$.

The coefficient of this vector is nonzero. All the first $pK$ sites have to stay fixed since jumps are positive. After translation what we have to evaluate is

```math
[x_1^{p-1}x_2^{2p-1}\cdots x_U^{Up-1}]
      \ \Delta_U \prod_{j=1}^U P_j^{p-1},\qquad
  \Delta_U=\det(x_i^{j-1})_{i,j=1}^U, \tag{4}
```

now in U variables. It equals 1 in k.

To verify this last claim, work over $\mathbf F_p$. In polynomial de Rham cohomology the assignments

```math
f\longmapsto[f^p],\qquad df\longmapsto[f^{p-1}df]
```

give a homomorphism of graded algebras from polynomial differential forms. Indeed the second expression is closed, obeys the required twisted product rule, and is additive modulo exact forms: differentiate the integral polynomial $((f+g)^p-f^p-g^p)/p$ before reduction. Applying this map to the two sides of

```math
dP_1\wedge\cdots\wedge dP_U
                        =U!\,\Delta_U\,dx_1\wedge\cdots\wedge dx_U
```

and cancelling the nonzero $U!$ gives equality modulo exact top forms of the polynomial in (4) times the volume form and

```math
\Delta_U^p\prod x_i^{p-1}
                          \,dx_1\wedge\cdots\wedge dx_U .
```

An exact top form has zero coefficient at any exponent list all of whose entries are $-1\bmod p$, by differentiation. This proves (4).

## 3. A packing problem in the high digits

The operator $\mathcal H$ preserves the component in §2. There it acts as a product of sums of within-lane jumps of lengths $1,\ldots,U$, each occurring $p-1$ times. The tensor product of the exterior powers of the individual lanes uses a fixed lane order. In this convention there are no signs on passing a within-lane operator to its own tensor factor.

It suffices to test $\mathcal H$ on **any** basis vector in that component. In fact the vector produced in §2 maps under the separate alternant embeddings to the product of the lane Vandermondes, up to a sign. Every other basis alternant is a polynomial multiple of it, by divisibility before truncation. The high operator acts by polynomial multiplication. Consequently, if nonzero anywhere on this component it cannot kill the vector produced in §2. Other components cannot contribute to its image there.

We will leave lane $p-1$ entirely fixed. In each of the other $p-1$ lanes place disjoint consecutive intervals, each containing strictly increasing lists of starts and finishes. In each interval require the lists to be of equal size, disjoint from each other, and pair them in order. Require the displacements over all these intervals and lanes to be precisely

```math
p-1\text{ copies of each }1\le j\le U . \tag{5}
```

If a lane has fewer than K starts, pad it with fixed sites in a prefix, so that it has exactly K starts and K finishes.

Such a packing proves nonvanishing. In any contribution to this exterior coefficient, fixed prefix sites and the last lane stay put, and each interval must match internally by positivity and equal counts. All moving slots have to receive at least one jump, hence exactly one by (5). The order pairing uniquely minimizes the sum of squared displacements in each interval: uncrossing an inversion strictly increases the sum of the products of matched coordinates. The total sum of squared displacements is prescribed by (5), so every one of these minima must be attained. The coefficient is thus up to sign $((p-1)!)^U$, a unit. Here jumps are assigned to the original slots before antisymmetrizing, exactly as in [P, §3].

## 4. Packing by cycles

Take p sufficiently large, and set

```math
b=\lceil 2p^{3/4}\rceil,\quad a=\lceil\sqrt{pb}\rceil,\quad
  K=\lfloor(p-2)/2\rfloor,\quad U=K-20a . \tag{6}
```

Then $a/b\to\infty,\ a/p\to0$. First assign each lane one copy of each displacement $1,\ldots,a-1$. This costs less than $3a$ sites in one interval: in increasing displacement order choose the least site not used so far as start or finish, as the next start. The finishes are strictly increasing, and the j-th start is at most $2(j-1)$.

Partition the integer interval $[a,U]$ into bins $[A,B]$ of sizes w between b and $2b$, merging any short remainder into the previous bin. In each lane independently take a uniform permutation of $U-3b$ letters. A cycle of length t in

```math
[A-3b,B-3b]
```

reserves room in this lane for up to A jumps from the bin $[A,B]$. The cycle intervals for distinct bins are disjoint.

**Capacity.** Write C for the number of reserved cycles for a fixed bin over all $p-1$ permutations. Then

```math
\mu=\mathbf E C=(p-1)\sum_{t=A-3b}^{B-3b}\frac1t
             \ \ge\ \frac{(p-1)w}{A-b},\qquad
                 \operatorname{Var} C\le\mu .
```

Indeed in one permutation the expected number of t-cycles is $1/t$; the expected count of ordered pairs of distinct cycles of specified lengths $s,t$ is $1/(st)$ if they fit and zero otherwise, by counting disjoint labelled cycles. Independence gives the stated variance bound. Hence by Chebyshev

```math
\Pr(AC<(p-1)w)\le\frac{A^2}{b^2\mu}\le\frac{2p^2}{b^3}.
```

There are at most $p/b$ bins and $2p^3/b^4<1$. Fix permutations for which every bin has enough room, and distribute all its jumps arbitrarily within the capacities.

**Space.** In one lane, a cycle actually used for k jumps in a bin $[A,B]$ gets its own interval of length $k+B$. Start at $0,\ldots,k-1$ relative to that interval, assigning the k jumps in nondecreasing order; the finishes are strictly increasing and disjoint from the starts because $k\le A$. For the used cycles

```math
\sum B\le \sum(t+5b)\le U+\frac{5bU}{a-3b}\le U+10a .
```

The last inequality uses $a\ge6b$ for large p and $a^2\ge pb$. In particular, including the small jumps, the number of starts is at most $a+U+10a<K$. Pad each lane to K as in §3. Even with this padding the required length is at most

```math
3a+K+\sum B\le K+U+13a\le p-2 .
```

This estimate covers partially filled cycles: each missing start saves one site in its interval before padding.

We have now established (5), hence (2). Formula (6) gives $U=p/2+O(p^{7/8})$; substituting in (3) gives (1), including $D\le p^3$ for large p. Randomness has only proved the existence of a nonzero matrix entry, not entered either algebra in the transfer.
