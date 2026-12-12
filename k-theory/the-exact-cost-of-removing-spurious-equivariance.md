# The exact cost of removing spurious equivariant maps

> **导读**　只给一只总次数截断盘和它的两个可逆换元。若只求同构类，不必多看一阶；若要让盘上每条等变同态降下来都恰是真正的形式群同态，需要多看多少？在第 $M=p^r$ 阶，精确答案是 $\lfloor M/q^n\rfloor$ 阶。比如在二元域上取三个变量，只需多出八分之一，不必改变剩余域。
>
> 多出来的同态不是杂乱误差：它们组成平方零理想。逐层数其中的自同构，还能反推出模 $p$ 的 Verschiebung 秩序列。本文是未经同行评议的研究稿。

## 1. The optimal extra precision

Let $k=\mathbf F_q,\ q=p^f,\ n\ge2$. Write

```math
R_N=k[X_1,\ldots,X_n]/(X_1,\ldots,X_n)^{N+1},\qquad
 I=(X_1,\ldots,X_n),\qquad \Gamma_N=\operatorname{Aut}_k R_N .
```

We consider smooth commutative formal Lie groups $G,G'$ over $k$, of dimensions $g,g'$, and set

```math
\mathcal E_N(G,G')=\operatorname{Hom}_{\Gamma_N}(G[I],G'[I]),\qquad
  \mathcal H_N(G,G')=\operatorname{Hom}_k(\operatorname{bud}_N G,
                                             \operatorname{bud}_N G').
```

The former uses ordinary abelian group homomorphisms with the indicated symmetries. The latter uses maps of group laws through total degree $N$. Evaluation embeds $\mathcal H_N$ in $\mathcal E_N$.

For $M=p^r$, $r\ge0$, define

```math
K=M+\lfloor M/q^n\rfloor .
```

Evaluate at an order $M\le N<pM$, then **take the image of equivariant homomorphisms on the quotient of order $M$**. This means reducing the maps, not taking all maps between reduced groups. No second test algebra is needed: on each input group divide out by

```math
\left\langle (\sigma-1)z:
     \sigma\in\Gamma_N,\ \sigma\equiv1\bmod I^{M+1},\
     z\in G[I]\right\rangle .                                \tag{1}
```

**Theorem 1.** The resulting image equals precisely $\mathcal H_M(G,G')$ for every pair of groups if and only if $N\ge K$. In that range the reduction is a naturally split surjection on homomorphisms, with a square-zero ideal as kernel. In particular every isomorphism of the buds admits an equivariant isomorphism lifting it. Below $K$ **every pair of positive-dimensional groups** has extra maps after reduction; every positive-dimensional group also has extra automorphisms.

The entire procedure uses just two fixed substitutions except for $n=q=2$, where three suffice. Indeed the operators in [*Two symmetries*, §§4–5](two-symmetries-without-enlarging-the-field.md) generate $\Gamma_N$. Every operator in (1) is obtained by the corresponding word: the congruence condition is tested on the known algebra $R_N$, not on the unknown law.

For smooth projective geometrically connected curves these groups of formal Jacobian points are exactly the kernels of reduction on ordinary $K_0$, with the indicated pullbacks; see [*Pointwise tests*, §2](pointwise-k0-and-one-pullback.md). In particular the precision bound is sharp for these actual relative $K_0$ groups in every positive genus.

## 2. The square-zero ideal

We use the following two inputs.

* By [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md), restriction $\mathcal H_N\to\mathcal H_M$ is an isomorphism throughout $M\le N<pM$: both identify with the same maps of typical-curve modules modulo $V^{r+1}$ respecting $W(k)$ and $V$. We use actual smooth formal groups here.
* By [*All equivariant homomorphisms*, §§1–7](all-equivariant-maps-on-a-jet-algebra.md), denoted [E], the subgroup in (1) equals $G[I^{M+1}]$, and every equivariant map is the formal sum of an intrinsic map in $\mathcal H_N$ and a sum of the following terms. Write $\Delta=q^{n-1}(q-1)$ and let $C_i$ be the coefficients in

```math
\prod_{a\in k^n}(Z+a\cdot X)
                        =Z^{q^n}+\sum_{i=0}^{n-1}C_i(X)Z^{q^i}.
                                                               \tag{2}
```

  For a nonconstant monomial $B=\prod C_i^{b_i}$ put

```math
d=d(B)=\sum_i b_i(q^n-q^i),\quad
 s=s(B)=p^{\min_{b_i>0}v_p(b_i)},\quad h=N-d.
```

  A term is $B(X)u(z)$ for $h\ge1$, where

```math
u\in\mathcal H_h(G,\widehat{\mathbf G}_a^{g'}),
                                \quad \operatorname{ord}(u)>h-s .
                                                               \tag{3}
```

  Here $\operatorname{ord}$ is least total degree; these formulas use coordinates on the two formal groups. The evaluation of (3) takes values so deep that ordinary vector addition applies.

Let $\mathcal J_N$ be the subgroup of sums of (3). It does not depend on the chosen coordinates: a source coordinate change is precomposition, and on the output a target coordinate change acts by its linear part. Indeed a nonzero term starts in order at least $L=d+\operatorname{ord}(u)$, with

```math
N-L<s,\qquad L\ge\Delta s+1\ge2s+1.         \tag{4}
```

In particular $2L-1>N$. Composition on either side with an intrinsic map preserves the indicated form. Two terms of respective lower bounds $L,L'$ compose to zero, since the result has order at least $L+L'-1>N$. Thus $\mathcal J_N$ is a two-sided ideal with square zero. Its groups are elementary abelian $p$-groups.

## 3. Exactly where the intrinsic part meets the error

If a term in (3) can survive reduction at $M$, (4) gives $s\Delta<M$. When $M<q^n$ this is impossible, since $M\le q^n/p\le\Delta$. Otherwise set $s_0=M/q^n$. Since $s$ is a power of $p$ and $p\Delta\ge q^n$, the inequality forces $s\le s_0$. Consequently $N<L+s\le M+s_0$, proving that $\mathcal J_N$ disappears after reduction for $N\ge K$. The first input of §2 now proves the asserted split surjection, with section given by the unique intrinsic lift.

For $M\le N<K$ we have $s_0\ge1$. Choose any source coordinate and one target coordinate, both available in positive dimension. In that position consider

```math
z\longmapsto C_0(X)^{s_0} z^{s_0}.
                                                               \tag{5}
```

This term satisfies (3), since $d=M-s_0$ and $N-M<s_0$. In fact the input budget is $s_0+N-M<2s_0$, so a coordinate raised to $s_0$ is an additive map to that order on **any** source law. The term survives at order $M$, where its value on $X_1$ is not a polynomial in $X_1$ alone. A nonconstant invariant cannot depend on just one variable. For an endomorphism, adding (5) to the identity in the formal group law gives an extra automorphism, by the square-zero property. On a curve with a rational point this even extends to an automorphism of the absolute $K_0$ lambda-ring, acting as the identity on the reduced summand: use the rank, degree and Jacobian description cited in §1, and split the reduced Jacobian points by the coefficient field. This proves Theorem 1.

In fact, below $K$ the intrinsic intersection is exactly

```math
\mathcal H_N(G,G')\cap\mathcal J_N(G,G')
       =\{\,z\mapsto A z^{(M)}:\ A\in\operatorname{Mat}_{g'\times g}(k)\,\},
                                                               \tag{6}
```

where $z^{(M)}$ means entrywise $M$-th powers. To see necessity, the first degree of a nonzero intrinsic map is a power of $p$, and is seen on a single axis. By (4) any such map in the intersection starts strictly above $N/2$, leaving only degree $M$. Its leading term is additive. Since $N<2M$, that term alone is a morphism of buds, and after subtraction there is no further power of $p$ available.

Conversely, every linear form $v$ over $k$ in the $X_i$ satisfies (2) at $Z=v$. Raise this relation to $s_0$ and replace $v$ by any $z_i\in I$ with the same linear part. This gives

```math
z_i^M=-\sum_{j=0}^{n-1}
                               C_j(X)^{s_0}z_i^{s_0 q^j}
                                      \pmod {I^{N+1}} .
```

Indeed the nonlinear part first contributes at degree at least $M+s_0$. Each term on the right satisfies (3): its input budget is $s_0 q^j+(N-M)<2s_0 q^j$, so the indicated coordinate power is additive to that order even on a nonlinear source. This proves (6). Thus the ambiguity between the two parts in §2 over the whole interval is either zero or precisely the last tangent matrix space, never a proper nonzero part of it.

## 4. Counting the congruence kernel

For a formal group $G$ let $P_G$ denote its module of typical curves, with $V\gamma(T)=\gamma(T^p)$, and put

```math
\mu_G(a)=\dim_k P_G/(pP_G+V^aP_G)
                     \quad(a\ge0).
```

In particular $\mu_G(0)=0,\ \mu_G(1)=g$. These are finite since each $V$-graded piece has dimension $g$. For a connected Barsotti–Tate group they give the nullities of the powers of $V$ modulo $p$, by rank-nullity for the semilinear maps.

For each $B$ as in (3), put

```math
a_B=\#\{i\ge0:h-s<p^i\le h\}.
```

Let $D_j$ be the number of Dickson monomials of degree $j$, including the constant, zero for $j<0$. Equivalently $\sum_j D_j z^j=\prod_{i<n}(1-z^{q^n-q^i})^{-1}$. Following [E, §7] write

```math
s_L=\min\{p^b:b\ge0,\ p^b>N-L\},\qquad
 R(N)=\sum_{\substack{1\le L\le N\\s_L\mid L}}\ 
                 \sum_{j\ge fn} D_{L/s_L-p^j}.
```

**Theorem 2.** For every $N$ the error ideal has order given by

```math
\log_q |\mathcal J_N(G,G')|
             =g'\sum_B \mu_G(a_B)-gg'\big(R(N)-\mathbf1_{N<K}\big). \tag{7}
```

In particular for $K\le N<pM$ the number of lifts of each bud isomorphism to an equivariant isomorphism is the number in (7) exponentiated to base $q$. In the endomorphism case the subgroup of automorphisms acting identically on the quotient (1) is then $1+\mathcal J_N(G,G)$, with ordinary addition on the ideal as its group law.

To prove the count, let
$b=\#\{i\ge0:p^i\le h\}$ and $b_0=b-a_B$. By the typical-curve description cited in §2, each component of (3) corresponds to a $W(k),V$-linear map from $P_G$ to the $V$-string of length $b$ for the additive group, with image in the tail starting at position $b_0$ (positions start at zero). Indeed the order condition is just vanishing of the restriction through degree $h-s$, empty if nonpositive. The additive target consists of $k$-linear combinations of the string $T,T^p,\ldots,T^{p^{b-1}}$ with the $W(k)$-action through $k$ in this module basis; $V$ shifts with inverse Frobenius on its coefficients. This follows as well by the typical expansion in [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md) applied to the additive law.

The last coefficient of such a map is a $k$-linear functional $\lambda$ on $P_G/(p,V^{a_B})$, where the denominator abbreviates $pP_G+V^{a_B}P_G$. Conversely, fill position $b-1-i$ by

```math
\sigma^i\big(\lambda(V^i z)\big),
                       \qquad 0\le i<a_B ,
```

where $\sigma$ is the field Frobenius; this is linear in $z\bmod p$ and gives exactly the required map. Thus there are $q^{g'\mu_G(a_B)}$ choices.

By [E, §7] the kernel of the presentation by **both** intrinsic and extrinsic terms has order $q^{gg'R(N)}$. Its projection onto the intrinsic summand has image (6) for $N<K$, and zero for $N\ge K$. Therefore the kernel for the extrinsic terms alone has order $q^{gg'(R(N)-\mathbf1_{N<K})}$, as required. For the claim about isomorphisms use the split section of §3 and invert $1+j$ by $1-j$ for $j$ in the ideal.

## 5. The first appearance of each rank

For $a\ge1$ set

```math
N_a=(\Delta+1)p^{a-1}.              \tag{8}
```

The first time an $a_B$ can reach $a$ is at $N_a$, where exactly one monomial gives that value:

```math
B=C_{n-1}^{\,p^{a-1}} .
```

Indeed the interval $(h-s,h]$ must contain $a$ distinct powers of $p$, so $h\ge p^{a-1}$ and $s\ge p^{a-1}$ by the distance between the extreme powers. Now use $d\ge\Delta s$. Equality at the first time forces equality in both estimates, giving the unique monomial claimed.

The largest power of $p$ not exceeding $N_a$ is $M=p^{fn+a-2}$, since $q^n/p\le\Delta<\Delta+1<q^n$. Moreover $N_a-M\ge p^{a-1}$, so $N_a\ge K$. Thus the groups counted here really are the kernels of reduction on equivariant maps. Take $G'=G$, $g>0$; the dimension $g$ itself is read from the order-one quotient in (1). At $N_a$, formula (7) gives

```math
\mu_G(a)=\frac1g\log_q
   \left|\ker\bigl(\operatorname{Aut}_{\Gamma_{N_a}}(G[I])
               \longrightarrow
               \operatorname{Aut}(G[I]/G[I^{M+1}])\bigr)\right|
       +g R(N_a)-\sum_{B:\,a_B<a}\mu_G(a_B).
```

This reads the entire rank sequence successively from symmetry-congruence counts. It does not require counting intrinsic maps of the unknown law in advance.

For example $k=\mathbf F_2,\ n=3$ gives $N_a=5\cdot2^{a-1}$, with quotient order $M=4\cdot2^{a-1}$. The minimum test for just the clean image at $M=8$ is $N=9$; the count at $N=10$ is the first one that involves $\mu_G(2)$. These are two different questions.
