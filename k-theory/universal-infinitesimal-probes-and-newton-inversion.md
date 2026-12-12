# One infinitesimal test for the point groups of a Barsotti–Tate group

> **导读**　设 $G$ 是有限域上的 $p$-可除群。只给一个有限局部环上、约化为零的点组成的抽象有限阿贝尔群，可以知道多少？
>
> 本文给出三种答案。第一，选对测试环，就能读出指定深度以内所有有限局部环上这类群的同构类型，以及每一个 Frobenius 幂的初等因子。第二，只求 Newton 多边形时，一个普通截断圆盘已经够用。第三，若要求前一种完整的有限深度信息，圆盘有时无论怎样选长度都不够；我们给出反例和一类长度同阶的替代测试环。对任意光滑射影曲线，测试群可以直接换成一次幂零增厚的相对 $K_0$。这是未经同行评议的研究稿。

**Abstract.** We compare point groups as individual abstract groups, not as a functor. In a fixed Frobenius-depth range, a single truncated polynomial box encodes all the infinitesimal point groups of a Barsotti–Tate group of bounded dimension. The exact threshold on the number of variables is governed by carries. A different test, formed from a union of truncated axes, has asymptotically optimal length up to a constant. A single one-variable disk suffices for the weaker task of Newton polygon reconstruction. For Jacobians the same assertions hold for ordinary relative Grothendieck groups of curves.

## 1. The measurements

Let $k=\mathbf F_q$, $q=p^f$, and let $G/k$ be a $p$-divisible group of dimension $d$ and height $h$. A test $R$ is a finite commutative local $k$-algebra with maximal ideal $\mathfrak m$ and residue field $\kappa$, possibly larger than $k$. Its Frobenius depth is at most $s$ if

```math
x^{p^s}=0\qquad(x\in\mathfrak m).
```

We do not require that all products of $p^s$ elements vanish. Write

```math
\mathcal H_G(R)=\ker\{G(R)\longrightarrow G(\kappa)\},
      \qquad
      G(R)=\bigcup_{t\ge1}G[p^t](R).
```

This kernel is killed by $p^s$: the $s$-fold relative Frobenius vanishes on it and multiplication by $p^s$ factors through that Frobenius. Hence it is a finite abelian group. The test output retains **no** action of endomorphisms of $R$ and no marked elements.

Use the contravariant Dieudonné module $M=M(G)$, on which $F$ is Witt-Frobenius semilinear and $FV=VF=p$. The Smith data of $F^r$ mean the elementary divisors of $M/F^rM$; if $h$ is not specified we omit all unit factors.

**Theorem A (universal test).** For $s,b\ge1$ set

```math
R_{b,s}= k[T_1,\ldots,T_b]/(T_1^{p^s},\ldots,T_b^{p^s}),
       \qquad B=p^b.
```

If $B\ge d$, any one of the following data determines the other two, for fixed $k,s,b$:

1. The abstract group $\mathcal H_G(R_{b,s})$.
2. The isomorphism class of $\mathcal H_G(R)$ for each test of depth at most $s$.
3. The Smith data of $F^r$ for $1\le r\le s$.

The dimension is recovered from the data. The height is not: an étale factor contributes nothing. For $s\ge4$ the inequality $B\ge d$ is sharp among these boxes, even if one restricts to connected groups of dimension $d$ with no height prescribed. For $d>p,\ s\ge 2p$, no single test of embedding dimension one and depth at most $s$ is universal for that dimension.

**Theorem B (length).** For fixed $d\ge1$ there is an explicit test $R_s$, a union of truncated axes, which replaces the box in Theorem A for all groups of dimension at most $d$, and satisfies

```math
\dim_k R_s\le C_{p,d}\,p^s .
```

Any single universal test for these groups has length at least $p^{s-1}+1$ as a $k$-vector space. In particular the exponent of growth in $s$ is optimal. The construction does not bound embedding dimension independently of $s$.

**Theorem C (Newton polygon).** If the height $h\ge1$ is given and

```math
k_*=1+\lfloor\log_p h\rfloor,\qquad
                s>2h^2(h+k_*+2),
 \tag{1}
```

the single abstract group $\mathcal H_G(k[T]/T^{p^s})$ determines the entire Newton polygon. This statement has **no** condition $p\ge d$. For a smooth projective geometrically connected curve $C/k$ of known genus $g>0$ take $h=2g$. The same assertion holds with the single group

```math
\ker\{K_0(C_{k[T]/T^{p^s}})\longrightarrow K_0(C)\}
 \tag{2}
```

and the Newton polygon of $H^1_{\mathrm{cris}}(C/W(k))$. Here $K_0$ is ordinary integral K-theory of vector bundles, not coherent G-theory and not K-theory with finite coefficients. This bound is sufficient, not asserted optimal.

## 2. The point counts, with no group law to choose

For a finite commutative group scheme $H$ of $p$-power order over $k$, the underlying algebra of its identity component has the form

```math
k[H^0]\simeq k[x_1,\ldots,x_d]/
                   (x_1^{p^{a_1}},\ldots,x_d^{p^{a_d}}),
 \tag{3}
```

where $d=\dim_k\operatorname{Lie}H$, $a_i\ge1$. Here the isomorphism is only as augmented algebras. We include an argument to make clear that no group-scheme splitting into one-dimensional factors is being assumed.

Write $A=k[H^0]$, $\mathfrak n$ for its augmentation ideal, $A_r=A^{p^r}$, and $\mathfrak n_r$ for the augmentation ideal of $A_r$. These are local Hopf algebras since $k$ is perfect. The semilinear surjections

```math
\mathfrak n/\mathfrak n^2
           \longrightarrow \mathfrak n_r/\mathfrak n_r^2
```

are given by powering. Choose a basis adapted to the successive kernels, and lifts $x_i$. If a basis vector first dies at stage $a_i$, its lift has $x_i^{p^{a_i}}\in\mathfrak n_{a_i}^2$. This is the $p^{a_i}$-th power of an element of $\mathfrak n^2$; subtract that element from $x_i$. The resulting lifts give a surjection from the right side of (3) onto the left.

To count dimensions, for any such local Hopf algebra with $e$ generators forming a cotangent basis, the monomials in these generators with each exponent $<p$ form a basis over its subalgebra of $p$-th powers. They span by generation. For independence choose invariant derivations lifting the dual tangent basis, by applying a tangent vector to one factor of the comultiplication. Their matrix on the generators is the identity modulo the maximal ideal, so an invertible linear combination over the algebra gives derivations taking the values $\delta_{ij}$ on the generators. They kill $p$-th powers. In any putative relation, differentiate according to a nonzero term of maximal total degree. Only its coefficient times a unit factorial remains. Applying this argument at each $A_r$ gives

```math
\log_p\dim_k A=\sum_{r\ge0}\dim_k(\mathfrak n_r/\mathfrak n_r^2)
                      =\sum_i a_i.
```

This proves (3). The multiset is intrinsic: the scheme-theoretic kernel of the $r$-fold relative Frobenius of $H$ has log-order $\sum_i\min(r,a_i)$. Its étale part is trivial, and the formula on the local part follows by imposing $x_i^{p^r}=0$ in (3).

Apply (3) to $H=G[p^t]$, writing $a_i(t)$ for the entries. The number of them is always $d$. For a test $R$ put

```math
c_R(a)=\dim_k R^{p^a},\qquad
      L_R(t)=\log_q|\mathcal H_G(R)[p^t]|.
```

The dimension of a Frobenius image makes sense because $k$ is perfect. A point in the kernel must land in the identity component, and its coordinates in (3) can be chosen independently in the respective kernels of powering. Thus

```math
L_R(t)=d\dim_k R-\sum_{i=1}^d c_R(a_i(t)).
 \tag{4}
```

All the integers $L_R(t)$ together determine the abstract group: $f(L_R(t)-L_R(t-1))$ counts its cyclic summands of order at least $p^t$, with $L_R(0)=0$. For a test of depth at most $s$, $c_R(a)=[\kappa:k]$ for $a\ge s$, since Frobenius kills the maximal ideal and maps onto the residue field. Hence it suffices to know $a_i(t)$ clipped at $s$.

## 3. The Smith profile

Let $W=W(k)$. The relation with the two-parameter length table is

```math
\boxed{\quad
      T_r(t):=\operatorname{length}_{W} M/(F^rM+p^t M)
                =\sum_{i=1}^d\min(r,a_i(t)).
       \quad}                                                   \tag{5}
```

In particular $T_1(t)=d$. To recall the conventions, contravariant Dieudonné theory over a perfect field is exact, sends a finite group scheme to a module of Witt length its log-order, and gives the dual tangent space by quotienting by $F$; see [Pink, Theorem 28.3 and Proposition 28.4](https://people.math.ethz.ch/~pink/ftp/FGS/CompleteNotes.pdf#page=77). Passage along $G[p^t]$ gives the rank-$h$ free module with finite-level modules $M/p^tM$. Equivalently, the successive projections are onto and have kernels given by the corresponding powers of $p$, by the exact multiplication sequences. The lengths $ht$ give precisely $h$ free generators in the limit. Conversely, truncating a free Dieudonné lattice gives a $p$-divisible group by the same exact sequences.

For (5), the relative Frobenius induces, after linearizing the twist, $F$ on contravariant modules. On the local-local part this follows by Frobenius naturality in the description by maps into Witt vectors, [Pink, §§23 and 27](https://people.math.ethz.ch/~pink/ftp/FGS/CompleteNotes.pdf#page=73): precomposing a twisted map with relative Frobenius is postcomposition with Witt Frobenius. On the étale part both maps are invertible; on the multiplicative part one may pass to an algebraic closure and use products of $\mu_{p^j}$, where the image is multiplication by $p$ up to an invertible twist. Thus the module of the Frobenius kernel has length as on the left in (5), and the last observation of §2 gives the right side.

Since $p^r M\subset F^r M$, $T_r(t)=rd$ for $t\ge r$. For $r\le s$, the table with $1\le t\le s$ recovers the Smith data of $F^r$ by successive differences in $t$, and conversely. The successive differences in $r$ count $a_i(t)\ge r$. Thus it is equivalent to knowing all the multisets $\{\min(s,a_i(t))\}$ for $1\le t\le s$, and by (4) it determines every output in the proposed range.

For the box, $c_{R_{b,s}}(a)=B^{\max(s-a,0)}$. Accordingly

```math
dB^s-L_{R_{b,s}}(t)=
                    \sum_{i=1}^d B^{s-\min(s,a_i(t))}.
 \tag{6}
```

One first finds $d=L_{R_{b,s}}(s)/(B^s-1)$ from (5). If $d<B$, (6) is a base-$B$ expansion with no carries. If $d=B$, a carry is possible only when all $B$ exponents are identical, and is recognized by digit sum 1 rather than $B$. In either case the multiset is recovered. This proves the equivalences in Theorem A.

## 4. Two sharp failures of one measurement

For $j\ge1$ let $H_j$ be the one-dimensional connected group of height $j$ with lattice

```math
Fe_i=e_{i+1}\quad(0\le i<j-1),\qquad Fe_{j-1}=pe_0,\qquad V=pF^{-1}.
```

These formulas define integral operators, $F$ is nilpotent modulo $p$, and $F^jM=pM$, so its single entry in (3) at level $t$ is $jt$.

For $s\ge4$ compare

```math
H_{s-1}^{B+1},
                     \qquad H_s^B\times H_{s-2}.
```

At $t=1$ the two sums in (6) are $(B+1)B$ and $B+B^2$, respectively. For $t\ge2$ all entries are clipped at $s$. Thus the box cannot distinguish them, although the clipped profiles differ at $t=1$. Larger dimensions are obtained by adding identical factors. If connectedness is dropped, an étale factor on one side can also equalize the heights.

Now take **any** embedding-dimension-one test. A coefficient field is provided by lifting the roots of $X^{|\kappa|}-X$ through a nilpotent ideal; equivalently lift the finite étale $k$-algebra $\kappa$. A generator of the maximal ideal therefore identifies the ring with $\kappa[T]/T^n$, where $n\le p^s$. For $0\le r\le\lfloor s/2\rfloor$ put

```math
w_r=\left\lfloor\frac{n-1}{p^{s-r}}\right\rfloor ,
       \qquad w_0=0,\qquad w_r=pw_{r-1}+j_r,\quad 0\le j_r<p.
```

A factor $H_{s-r}$ contributes $1+w_r$ to the sum of $c_R(a_i(1))/[\kappa:k]$, and contributes 1 at all $t\ge2$. If $s\ge2p$, the first $p$ digits $j_r$ include a zero or two equal nonzero digits. In the former case

```math
w_r+(p-1)w_0=pw_{r-1};
```

in the latter case $j_i=j_j$, $i<j$, gives

```math
w_j+p w_{i-1}=w_i+p w_{j-1}.
```

Each equality compares two different multisets of indices, of the same size at most $p+1$. Replacing each index $r$ by $H_{s-r}$, and padding both products by the same factors as necessary, proves the last assertion of Theorem A.

## 5. Coding at length of order $p^s$

Take $d\ge1$ as a dimension bound. Construct a new sequence $w_0=0$, $w_r=pw_{r-1}+c_r$ with $c_r\ge1$. Choose the least $c_r$ for which any two distinct multisets of exactly $d$ indices from $0,\ldots,r$ have distinct sums of their $w$'s. This is an effective finite search: equal multiplicities of $r$ would give a collision at the preceding step, after padding by zeros. Unequal multiplicities exclude at most one value per pair. Hence

```math
c_r\le1+\binom{r+d}{d}^{\!2}.
```

Take the ring

```math
R_s=k\oplus\bigoplus_{r=1}^s
             \bigoplus_{j=1}^{c_r}\big(Tk[T]/(T^{p^{s-r}+1})\big)
```

with the displayed nonunital rings as ideals, products between different ideals zero, and diagonal scalars. This is a finite local $k$-algebra with residue $k$ and depth $s$. Counting powers on the axes gives

```math
\dim_k R_s=1+w_s,\qquad
        c_{R_s}(a)=1+w_{s-\min(a,s)} .
```

The actual dimension of the group is $L_{R_s}(s)/w_s$. Equation (4) now gives the sums of the $w$'s at each level; pad to $d$ terms with zeros, decode, then remove exactly as many zeros as were added. This proves universality and the stated upper bound with

```math
C_{p,d}=1+\sum_{r\ge1}
                        \left(1+\binom{r+d}{d}^{\!2}\right)p^{-r}.
```

Conversely, if $\dim_k R\le p^{s-1}$, every nilpotent element has $p^{s-1}$-st power zero. For $s\ge2$ the groups $H_{s-1}$ and $H_s$ then give equal outputs although their depth-$s$ profiles are different. At $s=1$ a field test cannot distinguish the zero group and $H_1$. This proves Theorem B.

## 6. A disk, the carry problem and the Newton polygon

List the slopes of $F$ with multiplicity as $0\le\lambda_1\le\cdots\le\lambda_h\le1$, using $v_p(p)=1$. The next lemma uses the original lattice, not an isogenous replacement.

**Separation lemma.** Set $T_0(t)=0$ in (5). If $r,t>0$ and $|r\lambda_i-t|>h$ for every $i$, then

```math
T_r(t)-T_{r-1}(t)=T_{r+1}(t)-T_r(t)
                           =\sum_{\lambda_i<t/r}\lambda_i .
 \tag{7}
```

**Proof.** After extending the coefficient ring we can put $F$ in upper triangular form with diagonal valuations the listed slopes in order. Indeed, pass to $W(\bar k)$ and apply the [Dieudonné–Manin classification, Kedlaya, Definition 3.1 and Theorem 3.2](https://arxiv.org/pdf/1606.01321#page=5) on the rational space. In a standard block of slope $a/b$ the operator cycles $b$ basis vectors and multiplies by $p^a$ on wrapping. Adjoin one root $\varpi^l=p$, with $l$ divisible by all the block lengths and with $\sigma(\varpi)=\varpi$. Multiply the $i$-th vector, numbered from zero, by $p^{-ia/b}$. Then $F$ is $p^{a/b}$ times the cycle with coefficient Frobenius. This last semilinear cycle admits a fixed basis with vectors

```math
(x,\sigma x,\ldots,\sigma^{b-1}x),
```

for lifts of a basis of $\mathbf F_{p^b}/\mathbf F_p$ in the degree-$b$ unramified integers. The reductions are independent by the Moore determinant, or by counting roots of additive polynomials. Take the resulting ordered rational flag and intersect it with the original extended lattice. Each intersection is saturated and an integral adapted basis exists. On each rank-one quotient a rescaling preserves the diagonal valuation. Throughout, lengths after extension are divided by the ramification degree.

Write the lattice as $U\oplus Z$, with $U$ the first $i$ terms for which $\lambda<t/r$; $Z$ is only a module complement. Write the diagonal operators as $F_U,F_Z$ and the upper-right operator as $D$. If both pieces are present let $\alpha$ be the largest slope of $U$ and $\beta$ the smallest slope of $Z$; simply omit bounds concerning an absent piece. Every entry of $F_Z^{r-1}$ has valuation at least

```math
(r-1)\beta-(h-i-1).
```

Indeed a path through upper triangular factors makes at most $h-i-1$ strict steps and each loses at most one from the diagonal bound. Similarly entries of $F_U^{-r-1}$ have valuation at least $-(r+1)\alpha-(i-1)$, since $pF^{-1}$ is integral. Semilinear twists preserve valuations. Our inequalities imply

```math
F_Z^{r-1} Z\subset p^t Z,
             \qquad p^t U\subset F_U^{r+1}U .
```

Let $W_j=\operatorname{pr}_U F^jM$ for $j=r-1,r,r+1$ after extension. Then

```math
F^jM+p^t M=W_j\oplus p^t Z,
             \qquad W_{j+1}=F_UW_j\quad(j=r-1,r).
```

For the first identity use $W_j\supset F_U^j U\supset p^tU$. For the second, the discrepancy in the upper component is $D$ applied to a vector in $p^t Z$; it belongs to $p^t U$, contained in both sides via $F_U^{j+1}U$. Taking the valuation of the determinant of $F_U$ gives (7).

**Reconstruction.** The classification also says that every reduced slope denominator is at most $h$ and divides the multiplicity of that slope. List all reduced fractions in $[0,1]$ with denominator at most $h$, in order. For the midpoint $x$ of each consecutive gap put $t=\lfloor sx\rfloor$. Its distance from either endpoint before scaling is at least $1/(2h^2)$. Under (1), all $s-k_*\le r\le s$ have $|r\lambda_i-t|>h$, with the same side of the gap as at $x$. In particular $t\ge1$.

By (5) the differences in (7) count the $a_i(t)$ at or above each successive threshold. Thus every $a_i(t)$ is either at most $s-k_*$ or at least $s$. In (6) with $B=p$, all the terms of the first type vanish modulo $p^{k_*}$, and the other terms are 1. Taking the least nonnegative residue gives the exact integer

```math
\boxed{\quad
    [-L_{k[T]/T^{p^s}}(t)]_{p^{k_*}}
        =\#\{i:a_i(t)\ge s\}=\sum_{\lambda_i<x}\lambda_i .
           \quad}                                               \tag{8}
```

There is no carry ambiguity because $p^{k_*}>h$. Differences across an interior fraction, divided by that fraction, give its multiplicity. Subtract the final partial sum from $d=L_{k[T]/T^{p^s}}(s)/(p^s-1)$ to find the multiplicity of slope 1, and fill the remaining places to height $h$ with zeros. This proves Theorem C for groups.

## 7. Curves and ordinary $K_0$

Let $C/k$ be smooth projective geometrically connected and let $J$ be its Jacobian. We claim for every test $R$ a natural identification

```math
\ker\{K_0(C_R)\to K_0(C_\kappa)\}
                           \simeq\mathcal H_{J[p^\infty]}(R).
 \tag{9}
```

No rational point on $C$ is required.

Here are details on the relative comparison. Use two affine opens of $C$ obtained by deleting two distinct closed points separately, with affine intersection. For a split nilpotent thickening of an affine, relative $K_0$ is zero by lifting idempotents. Relative $K_1$ is the kernel on units, via determinant: a stable matrix which is trivial in $K_1$ after reduction can be made congruent to the identity by lifting elementary matrices. Its diagonal pivots are units; elimination and the elementary determinant-one diagonal identities give the assertion. These kernel descriptions apply to the relative groups because the reduction splits by the coefficient field. The Mayer–Vietoris sequence for K-theory of perfect complexes, [Weibel, *The K-book*, V.7.10 and V.10.3](https://sites.math.rutgers.edu/~weibel/Kbook/Kbook.pdf#page=451), therefore identifies the left side of (9) with the Čech cokernel of the units $1+\mathfrak m\mathcal O$ on this cover. Perfect complexes give the ordinary vector-bundle $K_0$ here since these schemes are projective over Artin rings. The same cokernel computes relative Picard groups by gluing; line bundles trivial after reduction are trivial on each affine by nilpotent invariance of its Picard group. A global choice on the reduction can be lifted as needed since the coefficient field splits the reduction map. The identification is determinant.

The map from relative Picard classes to $\ker(J(R)\to J(\kappa))$ is an isomorphism. For instance, filter the thickening into square-zero steps with ideals $I$ killed by $\mathfrak m$. At each step the kernel on Picard groups is $H^1(C_\kappa,\mathcal O)\otimes_\kappa I$: global units lift and the obstruction in $H^2$ vanishes. This is the tangent description of the Jacobian, which is smooth, and the natural map on kernels is precisely this identification. Induction proves the assertion. The kernel is killed by $p^s$ already on the transition functions $1+\mathfrak m\mathcal O$, proving (9).

Finally, the contravariant Dieudonné module of the Jacobian's $p$-divisible group is $H^1_{\mathrm{cris}}(C/W(k))$ with its Frobenius; see [Booher, Fact 3.8 and the references there](https://arxiv.org/pdf/2601.14006#page=7). Its height is $2g$, and (9) gives (2).

For later use, rank and determinant give $K_0(C_R)\simeq\mathbf Z\oplus\operatorname{Pic}(C_R)$: this holds on the regular reduced curve by the dimension-one rank and determinant theorem, and the relative comparison gives it on the thickening. If $C$ has a $k$-point, the degree coordinate splits off, so

```math
K_0(C_R)\simeq\mathbf Z\oplus\mathbf Z\oplus J(R).
 \tag{10}
```

The first two coordinates are rank and degree. This information determines the lambda-ring as well. In rank and determinant coordinates the rank-zero ideal has square zero, by the determinant formula for tensor products. Every class of rank $n$ and determinant $L$ is $(n-1)[\mathcal O]+[L]$; its total exterior power series is $(1+z)^{n-1}(1+[L]z)$. Thus any group isomorphism on the last coordinate in (10), fixing the first two, is automatically a lambda-ring isomorphism. None of these assertions identifies the maps induced by arbitrary changes of the test ring from the abstract point counts alone.
