# A linear bound at every higher Frobenius layer

> **中文导读。** 设 $N=p^r,\ m=N/p$。要在最后一层逼出 Frobenius 相容性，这里用一张单生成的有限自由推前，对 $p\ge7$ 把所有 $r\ge3$ 的厚度统一压到 $O(m)$。第三层只需 $6p^2+O(p)$，再往上只需 $(2-1/p)m+O(p)$，常数与特征、层数都无关。秩也只需 $O(p^2)$。关键是把交错多项式翻译成外幂上的移动：把一次长跳和许多短跳严格区分，再用进位约束把任意多层压进固定个位置。本文为研究稿，未经同行评议。

## 1. Result

Let k be a finite field of characteristic p. Put $N=p^r,\ m=p^{r-1}$. Use all finite commutative k-algebras A whose radicals satisfy $I_A^D=0$, and the groups $G[I_A]$ for smooth commutative formal Lie groups G of finite dimension. In the range $m<D\le N$, additive maps natural for pullbacks are maps of typical curves modulo $V^r$ respecting $W(k)$ and V. A transfer along one finite free $A\to B$ is **sufficient** if also respecting this transfer cuts out exactly the maps respecting F as well, for every pair of such groups. Both rings must satisfy the radical bound. For the background, including the application to the relative $K_0$ of curves, see [One finite flat transfer](finite-flat-transfer-and-nonliftable-rings.md), abbreviated [F].

**Theorem A.** For $p\ge7,\ r\ge3$, or for any prime p and $r\ge6$, there is a sufficient **monogenic** transfer between local rings with unchanged residue field, of rank at most $6(p-1)^2+2p-1$. The thickness can be taken to satisfy

```math
\begin{array}{ll}
 D\le 6p^2+O(p),&r=3,\\
 D\le (2-1/p)m+O(p),&r\ge4 .
 \end{array} \tag{1}
```

All constants are absolute. In particular the order of magnitude of the least sufficient thickness, with or without the monogenic restriction, is m uniformly in the stated range. The lower bound in this comparison is just $D>m$; we do not determine the optimal leading constant.

For $p\ge41,\ r=4$, for $p\ge7,\ r\ge5$, and for all $p,\ r\ge6$, the explicit bound

```math
D\le\left\lceil(2-1/p)m+
 \frac{6(p-1)^2+2p-2+(p-1)(2p-1)}p\right\rceil \tag{2}
```

applies. A previous fixed-characteristic bound [F, Theorem A] reached the same leading coefficient as $r\to\infty$, using rank of order $p^3$ and a larger cutoff on r. The new point is uniformity, in particular at $m=p^2$, and the reduction of rank.

The second layer with no monogenic requirement is treated in [Second layer](second-frobenius-layer-transfer.md); it uses a different construction. The method here starts at the third layer.

## 2. A sufficient alternant

We record carefully the test from [F, §§2,4,6] with the parameter u left free. Take

```math
2\le u\le p,\qquad h=2p-1,\quad L=m+h,\quad m\ge h,\qquad
  d=d_0+h .
```

For $d_0\ge1$, consider the alternant in $d_0$ variables over k

```math
{\cal A}=\Delta_{d_0}\prod_{j=1}^{u-1}P_j^{m-1},\qquad
 P_j=\sum_i x_i^j,\quad
 \Delta_a=\prod_{1\le i<j\le a}(x_j-x_i).
```

If

```math
{\cal A}\not\equiv0\bmod(x_i^{m-h})_i,\qquad
 D=\left\lceil\frac{N+d-1+(u-1)L}{u}\right\rceil\le N, \tag{3}
```

then a rank d monogenic transfer suffices at D.

To see this, use the coefficients of

```math
E(z)=1+\sum_{i=u}^d(-1)^i e_i z^i,\qquad H_s=[z^s]E(z)^{-1},
```

with $e_i$ of weight i. In the polynomial algebra in these coefficients kill weights above N and impose

```math
e_\lambda H_s=0\quad(s+\ell(\lambda)>D-d),
```

where $\ell(\lambda)$ counts factors of the monomial, including the empty product. This is A. Use $B=A[t]/t^d E(1/t)$, with the relation understood as the monic polynomial. The coefficient of $t^{d-1}$ is a perfect multiplication pairing and takes $t^{d-1+s}$ to $H_s$. This gives the radical bounds: pair each monomial of ordinary degree at least D with $1,t,\ldots,t^{d-1}$; all pairings vanish. The rings are local with residue k, since all the variables are nilpotent. Under (3), $d_0\le m-h$ by the Vandermonde exponents, and $m<D$.

For the matrix of multiplication by t, the first Witt carry $S_1$ of the characteristic roots has weight p; every $S_j^m,\ j\ge2$, vanishes by weight. By [F, §2] it suffices that $S_1^m\ne0$. At weight N the relations are spanned by the displayed rows with $|\lambda|+s=N$; additional factors are absorbed in $\lambda$. Since the parts are at least u, each such row has

```math
(u-1)s\ge u(D-d+1)-N,\qquad s+d-1\ge L .
```

Work now with d variables $x_i$, truncated by $x_i^L=0$, and with $e_i,P_i$ their elementary and power-sum polynomials. Multiply by $\Delta_d$ and

```math
\Phi=P_1^{(p-1)m}\prod_{j=1}^{u-1} P_j^{m-1}.
```

This linear test kills $e_1,\ldots,e_{u-1}$ by Newton's identities, since $P_1^{pm}=P_j^m=0$ for $2\le j<u$ (the first equality with zero also holds if $u=2$). It kills all the weight-N rows by the alternant identity

```math
\Delta_d H_s=\sum_i \pm x_i^{s+d-1}\Delta_{\widehat i}.
```

Here one first treats all coefficients as present, since the test kills the omitted ones. The identity follows from partial fractions before truncation.

The $x_i^m$ are square-zero, and

```math
S_1^m=-\frac{(\sum x_i^m)^p}{p}
```

in the sense of reduction of the integral polynomial after cancellation of the pure powers: those pure powers are already zero in the flat monomial truncation. This is the formula for $S_1$ applied to the $m$-th powers, by the Frobenius identity [F, (3)]. Thus $S_1^m$ is a nonzero scalar times $e_p^m$, and $P_1^{(p-1)m}S_1^m$ is a nonzero scalar times $e_h^m$: the scalars involved are $-(p-1)!$, $(p-1)!$ and $\binom{2p-1}p$, all units.

Look at the coefficients with first h exponents
$m,m+1,\ldots,m+h-1$ and every remaining exponent below m. The $e_h^m$ must use exactly those h slots. Their residual total degree is $\binom h2$, already needed by their internal Vandermonde. The remaining polynomial, up to sign, is

```math
(x_1\cdots x_{d_0})^h{\cal A}
```

in the renumbered variables, modulo their $m$-th powers. Thus (3) proves nonvanishing and the transfer assertion. The construction uses the linear test only for this proof; the truncated variable algebra is not an endpoint of the transfer.

## 3. Detecting an alternant by moving exterior basis vectors

Write $M=m-h$. Let $V=k[x]/x^M$ with ordered basis $v_i=x^i$ indexed by $0\le i<M$, and let $Jv_i=v_{i+1}$, with out-of-range terms zero. For positive s let $D_s$ on $\Lambda^{d_0}V$ sum the effects of applying $J^s$ to one factor. The alternating embedding into the tensor power sends

```math
v_{i_1}\wedge\cdots\wedge v_{i_{d_0}}
               \longmapsto\det(x_a^{i_b})_{a,b}
                          \pmod{(x_i^M)_i}.
```

This is injective even in characteristic two, by disjoint monomial supports for strictly increasing index lists. The operators $D_s$ commute, and the embedding intertwines them with multiplication by $P_s$. In particular $D_s^p=D_{ps}$.

Every basis alternant in the image is a polynomial multiple of $\Delta_{d_0}$, by divisibility before truncation. It follows that (3)'s nonvanishing is equivalent to nonvanishing, **on some vector**, of the operator

```math
\prod_{j=1}^{u-1} D_j^{m-1}
       =\prod_{a=0}^{r-2}\prod_{j=1}^{u-1}D_{jp^a}^{p-1}. \tag{4}
```

Indeed, annihilating the Vandermonde would annihilate all basis alternants.

Think of applying $D_s$ as making one jump of size s. In expanding (4) keep each original exterior factor in its original slot until all jumps have been assigned, then sort once. This is legitimate by expanding the product of sums on the tensor power before projecting to the exterior power. Terms with a repeated terminal site vanish. Terms exceeding the bound M at any stage cannot later return.

**Single jumps.** Suppose $d_0=(r-1)(u-1)(p-1)$, and

```math
2d_0+(u-1)p^{r-2}\le M . \tag{5}
```

List the $d_0$ jumps in (4) with repetitions, in nondecreasing order $\delta_1,\ldots,\delta_{d_0}$. Choose the starting sites $i_l$ greedily as the least nonnegative integer unused by earlier starts or finishes, and set $b_l=i_l+\delta_l$. Both lists are strictly increasing and all sites are distinct. Indeed $i_l\le2(l-1)$, every previous start is smaller, and the ordering of jump lengths makes every previous finish smaller than $b_l$. Thus all sites are below M.

To get the exterior coefficient between these lists, every slot must jump at least once, hence exactly once. Among matchings from the starts to the finishes the increasing one uniquely minimizes the sum of squared displacements, since it uniquely maximizes the sum of the products of paired coordinates. This follows also by uncrossing one inversion. But the sum of the squared jump sizes is prescribed. Hence only the indicated matching can occur. Its coefficient is a product of factorials $(p-1)!$, one for each distinct jump size: there is no coincidence of sizes across different digits since $1\le j<p$. Thus it is a unit, proving (3)'s nonvanishing under (5).

## 4. Packing all higher digits

The estimate (5) is sufficient in the first few layers. If used for large r, however, it requires a rank growing with r. We now give a way to reuse the sites for arbitrarily many high digits.

Fix $u=p$ and put $b=(p-1)^2$. Choose $k_0\ge1$ with $r-1\ge k_0$, put $q=p^{k_0}$, and assume

```math
(2k_0+1)b+h\le q/p. \tag{6}
```

Use the single-jump lists of §3 for the first $k_0$ digits. These take $k_0 b$ slots. All their sites are strictly below $q-h-b$, because the largest of these jumps is $(p-1)q/p$ and (6) leaves room for the greedy choices.

If $m=q$ there are no further digits and we are done. Otherwise append b more starting sites

```math
q-h-b,\ldots,q-h-1 .
```

To each assign a finish by adding one of the following displacements in the indicated order:

```math
j(q+pq+\cdots +m/p),\qquad
                     1\le j\le p-1,\quad p-1\text{ copies each}. \tag{7}
```

The maximum displacement is $m-q$, so all sites are below $m-h$. The extra finishes are increasing and all starts and finishes are still distinct.

Consider any assignment of the jumps producing this list of finishes. The sum over slots of the integer parts of their displacements divided by q is **at least** the sum of the high jumps divided by q, since high jumps are multiples of q. On the other hand,

```math
\sum_{\rm slots}\left\lfloor\frac{\mathrm{finish}-\mathrm{start}}q\right\rfloor
 \le\sum_{\rm finishes}\left\lfloor\frac{\mathrm{finish}}q\right\rfloor.
```

The right side equals exactly that same sum of the high jumps divided by q. It follows that no slot borrows modulo q, i.e. the residue of its finish is at least its start. Every extra start is larger than all the low finishes, and the extra finishes have exactly the extra starts as their residues modulo q. Thus each extra start must be paired with its own finish. The low slots cannot receive even one high jump; all high jumps therefore go into the extra slots, which have no capacity left for any low jump.

Finally, in the extra slots the sum of the base-p digit sums of the displacements equals the sum of those of the high jumps, by (7). There can be no carries. For each digit at and above q there are exactly b jumps and all b slots need a positive digit. Thus every slot receives exactly one jump of the designated size at each such digit. The count is again a product of $(p-1)!$ factors. Together with the low-slot matching of §3 this gives a nonzero coefficient in (4), proving nonvanishing with $d_0\le(k_0+1)b$.

### Packing the fourth layer

For $r=4,\ p\ge41$ we can also use $u=p$, with $d_0=3b$. Here $q=p^2,\ M=p^3-h=(p-1)q+b$. There are $p-1$ full blocks of length q, indexed $0,\ldots,p-2$, and a final block of length b. We assign all the high jumps, those of size $jq$, by

```math
aq+t\longmapsto (p-1)q+t,\quad
              0\le t<b,\quad a=\lfloor t/(p-1)\rfloor.
```

This gives the prescribed multiplicities, with no repeated residue t among these starts.

Put low jumps only in blocks $7,\ldots,p-2$, making each stay in its own block. Reserve blocks 7 through 14, one each for the $p-1$ copies of $jp$ for $p-8\le j\le p-1$. Start them at residues $0,\ldots,p-2$. Their finishes have residues at least $(p-8)p>15(p-1)$ and less than q, avoiding all the high starts in those blocks. Distribute the remaining $(2p-10)(p-1)$ low jumps as evenly as possible over the remaining $p-16$ blocks. Each of these blocks gets at most $3(p-1)$ jumps, each of size at most $q-9p$.

Within each such block use the increasing greedy construction of §3, also skipping any proposed start whose finish would meet a high start. At most $p-1$ extra skips are needed, because the proposed finishes at such skips increase strictly. All low starting residues are therefore less than $7(p-1)$, so never meet the high starts in the same block, and the finishes are still within that block. This gives disjoint lists with one jump per slot.

Any matching contributing to the coefficient must again use one jump per slot. The sum of block-index differences is fixed by the lists and equals the sum of the high jump lengths divided by q. Each high jump contributes exactly its length divided by q, so no low jump can cross a block boundary. Thus the b finishes in the final block consume all b high jumps. Each high start with $t\ge7(p-1)$ is the only start of its residue, so must go to the corresponding finish there. The remaining high starts are in blocks 0 through 6, which contain no finishes, so they too must jump high and are forced. Among the low slots in each block the prescribed increasing matching uniquely minimizes the sum of squared displacements. The sum over all blocks is fixed, so every such minimum must be attained. The coefficient is again, up to an overall sign, a product of $(p-1)!$ factors. This verifies (3)'s nonvanishing for this packing.

## 5. Parameters and consequences

For $r=3,\ p\ge7$, take

```math
u=1+\left\lfloor\frac{(p-1)^2}{5p-4}\right\rfloor,
        \qquad d_0=2(p-1)(u-1).
```

Here (5) is immediate and $u=p/5+O(1)$. Formula (3) gives $D=6p^2+O(p)$. For $r=4,\ 7\le p<41$, take $u=p-5,\ d_0=3(p-1)(u-1)$. The left side in (5) is $p^3-42p+36\le m-h$. These finitely many cases are absorbed by the absolute constant in (1). For $r=4,\ p\ge41$ the fourth-layer packing of §4 gives (2).

For $r\ge5,\ p\ge7$ take $k_0=4$; then $9(p-1)^2+2p-1\le p^3$. For $r\ge6$ one may instead take $k_0=5$ for every prime: $11(p-1)^2+2p-1\le p^4$. Thus (6) applies, giving (2) by (3) with $u=p$. In every case $d\le m$; the required $D\le N$ follows from $d-1\le(u-1)((p-1)m-h)$, immediate for $p\ge3$ and for $p=2$ from $d\le9,\ m\ge32$. This proves Theorem A.

The use of the exterior space costs no extension of either algebra. All the variables in §§3–4 were used to prove the survival of one coefficient in the rank-d universal monogenic presentation. In particular there is no need for a common splitting algebra to meet the radical bound.
