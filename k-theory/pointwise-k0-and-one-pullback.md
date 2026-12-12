# All finite pointwise $K_0$ tests coincide, but one pullback separates

> **导读**　两条曲线，在每一个有限交换代数上做基变换，再去看向量丛的 $K_0$。即使保留乘法、外幂，对每个固定底环还保留它全部有限 étale 扩张上的拉回和转移，这些数据仍可能分不出两条曲线的几何 $p$ 阶群概形。
>
> 下面的例子只需补一张箭头：在 $k[T]/T^{126}$ 上作 $T\mapsto T^{125}$。把相对 $K_0$ 中被 125 杀死的元素拉回，再模掉 5 的倍数，得到的像在两边分别有 $|k|^5$ 和 $|k|^4$ 个元素。本文给出计算和证明，未经同行评议。

## 1. The example

For $b=15,20$, let $C_b$ be the smooth projective model of

```math
y^{54}=x(x-1)^b
```

over $\mathbf F_5$ and let $J_b$ be its Jacobian. These are geometrically connected curves of genus 25. Put $k=\mathbf F_{5^{18}}$ and $q=|k|$. We use ordinary integral $K_0$ of vector bundles.

**Theorem.**

1. Over $k$, for every finite commutative $k$-algebra $R$, the two lambda-rings $K_0((C_b)_R)$ are isomorphic, preserving rank and degree. In fact, for **each fixed** $R$, they are isomorphic as systems on the category of all finite étale $R$-algebras, including pullbacks and additive transfers. The choice of isomorphism can depend on $R$.
2. The geometric group schemes $J_{15}[5]$ and $J_{20}[5]$ are not isomorphic. Over $\bar k$ the respective dimensions of $\ker F^3\cap\ker V^4$ on their contravariant Dieudonné modules modulo 5 are 40 and 39.
3. Let $R=k[T]/T^{126}$, $\tau(T)=T^{125}$, and

```math
H_b=\ker\{K_0((C_b)_R)\longrightarrow K_0((C_b)_k)\}.
```

Then

```math
\left|\operatorname{im}\left(
                H_b[125]\xrightarrow{\tau^*}H_b/5H_b
                           \right)\right|=
       \begin{cases} q^5,& b=15,\\ q^4,& b=20 .
       \end{cases}                                             \tag{1}
```

Here $\tau$ fixes $k$; the map means pullback followed by passage to the quotient. In particular, one endomorphism of one ring is enough to obstruct a natural identification over all finite $k$-algebras. This also distinguishes the **absolute** groups with their one pullback: $\tau^2$ is the constant-term projection, so its kernel recovers $H_b$.

For the relative groups the equality of all pointwise tests and the discrepancy in (1) hold even over the prime field, with $q=5$ in (1). We enlarge the field to include the prime-to-5 parts of the **absolute** groups as well.

The argument separates two phenomena. On a binary cycle, the distribution of the sums of consecutive bits of every given length does not detect reversal. A single pullback can instead count how a run of ones meets a run of zeros, with a prescribed orientation.

## 2. The invariant retained by the point groups

Let $C$ be a smooth projective geometrically connected curve over a finite field $k$ of size $q=p^f$, $J=\operatorname{Pic}^0(C)$. For a finite local $k$-algebra $R$ with residue field $\kappa$ put

```math
H_C(R)=\ker\{K_0(C_R)\to K_0(C_\kappa)\}
                  =\ker\{J(R)\to J(\kappa)\}.
 \tag{2}
```

We recall the facts we need from [*One infinitesimal test for the point groups of a Barsotti–Tate group*, §§2–3 and 7](universal-infinitesimal-probes-and-newton-inversion.md). The comparison in (2) is by determinant and the formal Picard functor. The groups are finite abelian $p$-groups. If $C$ has a rational point, then $K_0(C_R)$ is described by rank, degree and $J(R)$:

```math
K_0(C_R)\simeq\mathbf Z^2\oplus J(R).
 \tag{3}
```

A group isomorphism on the last summand preserving the first two gives a lambda-ring isomorphism. Indeed the rank-zero ideal has square zero, and any element is represented as an integer multiple of the trivial class plus a line bundle. This description uses the chosen point to split degree.

Write $N=D(J[p^\infty])$ for the **contravariant** Dieudonné module over $W=W(k)$, of rank $2g$. Write $a_i(t)$, $1\le i\le g$, for the exponents of the truncated polynomial algebra underlying $J[p^t]^0$, so that the coordinate corresponding to $i$ is killed by its $p^{a_i(t)}$-th power. No splitting of the group law is implicit. Then

```math
\begin{split}
       \log_q |H_C(R)[p^t]|&=g\dim_k R-\sum_i\dim_k R^{p^{a_i(t)}},\\
       \operatorname{length}_W N/(F^rN+p^tN)
                         &= \sum_i\min(r,a_i(t)).
 \end{split}                                                    \tag{4}
```

The first formula counts choices of coordinates; the second counts the order of a Frobenius kernel. Thus the Smith data of **all** $F^r$ determine every group in (2). Conversely all the point groups recover these data by the box tests of the cited paper, or simply by the following disk identity. Let

```math
L_D(t)=\log_q |H_C(k[T]/T^D)[p^t]|.
```

In (4) each Frobenius-image dimension is $\lceil D/p^{a_i(t)}\rceil$, so

```math
L_{p^r+1}(t)-L_{p^r}(t)
                         =\#\{i:a_i(t)>r\}\quad(r\ge0).
 \tag{5}
```

Successive differences of the second line of (4) in $t$ give the elementary divisors. Coordinates and dimensions in (4) are unchanged by finite extension of the field of constants in the sense that $a_i(t)$ and the Smith exponents stay unchanged; lengths over the new Witt ring retain their normalized values.

## 3. The disk with its substitution

The following elementary presentation will keep track of the map forgotten in (4). Set

```math
M_r=H^1(C,W_r\mathcal O_C),\qquad
 M=\varprojlim_r M_r,\qquad M_0=0
```

with $p$-typical Witt vectors. On this lattice $V$ is the Witt shift. We use $M$ only for the formal points and **do not need** an integral comparison of $M$ with $N$.

On $k[T]/T^D$, (2) is the first cohomology of the units with constant term one on $C$. On these sheaves there is an isomorphism

```math
\prod_{\substack{1\le u<D\\p\nmid u}} W_{h_u}\mathcal O_C
      \longrightarrow 1+T\mathcal O_C[T]/T^D,\quad
 (x_{u,i})\longmapsto\prod_{u,i} E_p(x_{u,i}T^{up^i}),
 \qquad h_u=\min\{j:up^j\ge D\},
 \tag{6}
```

where $E_p(Z)=\exp(\sum_{i\ge0} Z^{p^i}/p^i)$. Its coefficients are $p$-integral by the Euler product over $p\nmid n$ of $(1-Z^n)^{-\mu(n)/n}$, as one sees by taking logarithms. Triangularity in the power of $T$ proves bijectivity. The log coefficient of $T^{up^i}$ is the $i$-th Witt ghost coordinate divided by $p^i$; applying this in a torsion-free universal ring and then using integrality gives the additive law. In particular the substitution $T\mapsto T^p$ acts as $V$ in each factor.

The sequences

```math
0\longrightarrow M_{r-i}\xrightarrow{V^i}M_r
                   \longrightarrow M_i\longrightarrow 0
                   \quad(0\le i\le r)
```

are exact: global Witt sections truncate surjectively and $H^2$ vanishes by the filtration with coherent additive subquotients. The maps out of the limit onto each $M_r$ are surjective, $V$ acts injectively on $M$, and $M_r=M/V^rM$. Its $V$-adic topology is compact and separated. Here $FV=VF=p$ for Witt Frobenius $F$, and $F$ and $V$ on $M$ are semilinear in the two opposite directions. Thus (6) gives

```math
H_C(k[T]/T^D)\simeq
                  \bigoplus_{p\nmid u,\ 1\le u<D} M/V^{h_u}M .
 \tag{7}
```

For completeness, $M$ is torsion free and finite over $W$, with rank at most $2g$, directly from these formulas. A $p$-torsion class in $M$, inserted in the $u=1$ factor, gives a $p$-torsion formal arc on $J$ over $k[[T]]$. This arc is a map into a finite group scheme, so it is constant because $k[[T]]$ is reduced and local and the arc reduces to the identity. Here compatible arcs over all truncations are maps over $k[[T]]$, as is seen in an affine neighborhood of the identity.

When $D$ increases from $p^r$ to $p^r+1$, the only factor in (7) that changes is $u=1$, whose length index rises from $r$ to $r+1$; for $r=0$ this introduces the first factor. In a finite abelian group the order of its quotient by $p^t$ equals the order of its $p^t$-torsion. Summing (5) therefore yields

```math
\operatorname{length}_W M/(V^rM+p^t M)
                              =\sum_i\min(r,a_i(t)).
 \tag{8}
```

At $t=1$ the right side is bounded by $\log_p|J[p]^0|\le2g$, where order means scheme-theoretic order. Since $pM$ is compact and closed, $M/pM$ has dimension at most $2g$. Lift a basis and expand successively in powers of $p$; the remainders tend to zero since $p^i M\subset V^i M$. This proves the claim. Formulas (5) and (8) also explain why the Smith exponents of $V^r$ on the formal lattice and $F^r$ on the contravariant lattice agree once unit factors are ignored.

## 4. Reading a tame three-point cover

We give the calculation in its general form. Over an extension containing the relevant roots, let

```math
y^n=x^a(x-1)^b,\qquad
       1\le a,b<n,\quad p\nmid n,\quad \gcd(n,a,b)=1,\quad
       a,b,a+b\not\equiv0\pmod n .
```

Take the smooth projective model. This encompasses the geometric connected tame cyclic three-point covers: send the three branch points to $0,1,\infty$ and use the Kummer equation, removing $n$-th powers. A change by an extension of constants does not affect the geometric calculation in (4). Call $j\bmod n$ **active** if $aj,bj,(a+b)j$ are all nonzero modulo $n$. Write

```math
\epsilon_j=
              \begin{cases}
                  1,&[aj]_n+[bj]_n>n,\\
                  0,&\text{otherwise},
              \end{cases}
 \tag{9}
```

where brackets mean least nonnegative residues. Record these bits on each active orbit in the order $j,pj,p^2j,\ldots$. Opposite indices have complementary bits.

To justify (9), use the pullback action of $a_c:(x,y)\mapsto(x,cy)$, and call $c^{-j}$ character $j$. On regular differentials its multiplicity for $1\le j<n$ is

```math
\left\lceil\frac{(a+b)j}n\right\rceil-1
            -\left\lfloor\frac{aj}n\right\rfloor
            -\left\lfloor\frac{bj}n\right\rfloor=\epsilon_j.
```

Indeed the differentials are $f(x)\,dx/y^j$, where $f$ is a polynomial vanishing to orders at least the two floors at 0 and 1, with degree at most $\lceil (a+b)j/n\rceil-2$. These bounds follow by using tame ramification index $e$: the order of $dx$ is $e-1$ over a finite branch point and $-e-1$ over infinity. The invariant part vanishes. Thus the multiplicity in $H^1(\mathcal O_C)$ is $\epsilon_{-j}$, equal to $1-\epsilon_j$ at active indices and zero elsewhere. There are $2g$ active indices.

Here are the conventions for the two separate modules.

* **Contravariant $N$.** Let $N^{(l)}$ denote the character $[c]^{-l}$ space for the induced operator $D(a_c^*:J\to J)$. It is a direct summand since $n$ is a unit. Write $h_l=\dim H^1(\mathcal O_C)^{(l)}$. The cokernel of $F:N^{(l)}\to N^{(pl)}$ has length $h_{pl}$. Indeed $N/FN$ is dual to the tangent space by [Pink, Proposition 28.4](https://people.math.ethz.ch/~pink/ftp/FGS/CompleteNotes.pdf#page=77); for a **fixed** endomorphism the transpose has the same eigenvalues, without inverting the character. The cokernel of $V:N^{(pl)}\to N^{(l)}$ has length $h_{-pl}$, by duality: the canonical principal polarization is invariant under the curve automorphism, so opposite characters pair perfectly, and $V$ is adjoint to $F$ up to coefficient Frobenius ([Pink, §26 and Theorem 28.3](https://people.math.ethz.ch/~pink/ftp/FGS/CompleteNotes.pdf#page=68)). Equivalently this last length is the defect of $F:N^{(-l)}\to N^{(-pl)}$. Their sum is the rank of $N^{(l)}$, since $VF=p$. It is 1 at active indices, 0 elsewhere. Relabel the summand $N^{(l)}$ by $j=-pl$; then $F$ goes from $j$ to $pj$ with valuation $h_{pl}=\epsilon_j$.
* **Witt $M$.** Retain the actual pullback character $j$. Here $M/VM=H^1(\mathcal O_C)$, so $V:M^{(pj)}\to M^{(j)}$ has cokernel length $h_j$. Ranks are constant along orbits by $FV=p$. Every orbit containing a zero bit at an active index has rank at least one per index. An orbit with no such bit has $V$ surjective on the orbit sum and hence vanishes by separatedness. To see that all nonzero ranks are precisely one, (8) gives

```math
\operatorname{rank}M=\sum_i a_i(1)
                                   =\log_p|J[p]^0|.
```

The étale part of $J[p]$ has log-order the number of indices on all-zero orbits, by the description of $N$ and the invertible part of $F\bmod p$. This is also the number on all-one orbits by negation. Thus the rank bound is exhausted, and the assertion follows. In particular, on every mixed orbit the shift $V$ takes a basis vector at $pj$ to a unit times $p^{1-\epsilon_j}$ at $j$.

This proves the word description without identifying the two integral lattices. In $N$, the Smith exponents of $F^r$ on each orbit are exactly the sums of all cyclic windows of $r$ consecutive bits, one per starting position, allowing repeated turns. Reversal preserves the multiset at every length. Over the algebraic closure the units around a cycle can also be removed: transport a rescaling around the cycle and solve $\sigma^l z=u z$ for a unit, first modulo $p$, then by successive additive equations $x^{p^l}-x=c$ in the residue field. Here $\sigma$ denotes Witt Frobenius, $l$ is the orbit length.

For our pair the inactive residues are $0,18,27,36$; $5^9\equiv-1\bmod54$. The following table gives the words, rotated separately to their least cyclic representatives. They can be reproduced by starting at the row label, applying (9) with $a=1$, then multiplying the label by 5 until it returns.

| Orbit through | $b=15$ | $b=20$ |
|:--:|:--|:--|
| 1 | `000011100111100011` | `000001100111110011` |
| 2 | `000001100111110011` | `000011000111100111` |
| 3 | `000111` | `000111` |
| 6 | `000111` | `000111` |
| 9 | `01` | `01` |

After interchanging the first two orbits, exactly one word needs reversal, up to rotation. Thus (4) proves the equality of all relative tests. Each word is balanced, so all Newton slopes are $1/2$.

Modulo 5, a position belongs to $\ker F^3$ exactly when the next three bits include a one. It belongs to $\ker V^4$ when the previous four include a zero. The surviving basis vectors under either power have pairwise distinct target positions, so this counts the intersection of kernels, not merely individual vectors in it. In the row order above the counts are

```math
(15,13,5,5,2),\qquad (13,14,5,5,2).
```

They give 40 and 39, proving assertion 2.

## 5. What one substitution measures

In the general three-point calculation fix $m\ge1$ and put $D=p^m+1$. Let $\tau$ be $T\mapsto T^{p^m}$ on $k[T]/T^D$, fixing all constants, and write $H=H_C(k[T]/T^D)$. For a string $w$, write $\#(w)$ for its total number of cyclic occurrences in the words of §4, with repetitions when necessary. Then

```math
\boxed{\quad
   \log_q\left|\operatorname{im}\big(H[p^m]\xrightarrow{\tau^*}H/pH\big)\right|
                          =\#(1^m0)-\#(1^m0^{m+1}).
        \quad}                                                  \tag{10}
```

Here $1^m$ means $m$ consecutive ones.

In (7) the operator is $V^m$, so only $u=1$ contributes, with module $M/V^{m+1}M$. At a position $j$ the summand is cyclic over $W$ with exponent equal to the number of zeros in the next $m+1$ bits starting at $j$: this is the valuation of the incoming $V^{m+1}$. A basis vector contributes modulo $p$ after $V^m$ just when the preceding $m$ bits were all ones and the bit at $j$ is zero. Indeed these are exactly the conditions that the incoming path to the target has valuation zero for its $m$ steps but positive valuation for its $m+1$ steps. On the source side a unit multiple of this vector is killed by $p^m$ precisely when the $m+1$ bits starting at $j$ are not all zero. If they are all zero, only multiples of $p$ qualify and they map to zero modulo $p$. Distinct contributing positions have distinct targets, and the semilinear maps on residue coefficients are bijective. Constant words contribute zero. This proves (10).

The argument can be made after extending constants to split the characters. The exact sequences in §3 identify $M_r(k')$ with $W(k')\otimes_W M_r(k)$ for each finite extension $k'/k$. Indeed this follows by induction on the length from coherent base change in length one and the displayed $V$-sequences, allowing for the invertible coefficient Frobenius twist. Thus the normalized logarithm of the image is unchanged, even when the deck group is not split over the original field.

Take $m=3$. There are five occurrences of $1110$ for each curve. There is no $1110000$ on $C_{15}$ and exactly one on $C_{20}$. This is (1). The map is a non-étale endomorphism; it is not among the morphisms retained in assertion 1.

## 6. All finite étale changes of any fixed test

We now show why the equality of the pointwise relative tests is stronger than a list of unrelated point counts. The first part works for arbitrary Jacobians, or for arbitrary $p$-divisible groups in place of their formal points.

**Lemma.** Let $R$ be finite local over $k$ with residue field $\kappa$, and let $H$ denote the relative point group in (2). Write

```math
H(R)\simeq\bigoplus_{t\ge1}
                                    (\mathbf Z/p^t)^{b_t}.
```

For the degree-$m$ extension $\kappa_m/\kappa$ put $R_m=R\otimes_\kappa\kappa_m$, using the unique coefficient field. Write $\Gamma_m=\operatorname{Gal}(\kappa_m/\kappa)$ and $A=H(R_m)$. Then

```math
A\simeq\bigoplus_{t\ge1}
                 ((\mathbf Z/p^t)[\Gamma_m])^{b_t}
                 \quad\text{as a }\Gamma_m\text{-module}.
 \tag{11}
```

Consequently two such systems with isomorphic $H(R)$ are isomorphic on the entire finite étale site of $R$, including all restrictions and traces. The choice is not asserted to be canonical.

**Proof.** Fix $t$. Filter $A[p^t]$ by congruence to zero modulo successive powers $\mathfrak m^i R_m$. In the coordinates of (4) a point in this filtration is a tuple with coordinate $j$ in

```math
\mathfrak m^i R_m\cap
                    \ker(x\mapsto x^{p^{a_j(t)}}).
```

All these subspaces extend from $\kappa$ to $\kappa_m$, since the powering matrices are semilinear for automorphisms of the coefficient fields. The successive quotients are additive vector spaces: the higher terms of the formal group law have degree at least two, hence vanish modulo $\mathfrak m^{i+1}$ for $i\ge1$. Every coordinate tuple satisfying the displayed conditions is a point, so these are the actual quotient spaces, not just upper bounds. By the normal basis theorem they are free $\mathbf F_p[\Gamma_m]$-modules. The sum of their ranks is

```math
l_t=\log_p |H(R)[p^t]|,\qquad l_0=0.
```

We spell out the passage to (11) because $p$ can divide $m$. For any subgroup of $\Gamma_m$ the two-periodic Tate complex (alternating generator-minus-one and norm) is exact on a free group-ring module. Thus it is exact on every $A[p^t]$, and also on

```math
U_t=A[p^t]/A[p^{t-1}],\qquad
              B_t=U_t/pU_{t+1}.
```

Here $p:U_{t+1}\to U_t$ means the induced **injection**, and exactness follows by the two short exact sequences. Both $U_t$ and $B_t$ are killed by $p$.

For clarity, if $m=p^a m_0$ with $p\nmid m_0$, the group algebra is a product of rings $K_i[z]/z^{p^a}$, by factoring $X^{m_0}-1$ over $\mathbf F_p$ and taking $z$ to be a generator of the $p$-part minus one. On that part its norm is $z^{p^a-1}$. Exactness on the $p$-part forces every Jordan block for $z$ to have the full length $p^a$; for $a=0$ this is automatic. The number of blocks over each $K_i$ follows by counting simple factors in the displayed filtrations. For $U_t$ it is $l_t-l_{t-1}$, and for $B_t$ it is

```math
2l_t-l_{t-1}-l_{t+1}=b_t.
```

Thus $B_t$ is free of rank $b_t$ over $\mathbf F_p[\Gamma_m]$.

Lift these free bases to $A[p^t]$. Together they generate $A$ over the integral group ring: modulo $pA$, the definition of $B_t$ reduces every element of $A[p^t]$ to the chosen lifts and an element of $A[p^{t-1}]$. Induct in $t$, then lift through the finite $p$-power filtration. The resulting surjection from the right side of (11) is an isomorphism by order, since the same filtration gives $\log_p|A[p^t]|=m l_t$.

For two systems with matching $b_t$, the choices of equivariant isomorphisms at each level form nonempty finite sets. An isomorphism at a common multiple restricts to all divisor levels by taking fixed points, by ordinary Galois descent of the coordinates. Compactness of the product of the finite sets, or a diagonal argument along the factorial levels, gives compatible isomorphisms at all levels. Equivariance includes every embedding of the finite fields, not just a chosen tower. Additive traces are sums of conjugates after restriction to a splitting extension. Since restriction is injective, these traces are respected as well. Every finite étale algebra over $R$ is a product of these $R_m$, by nilpotent lifting of finite étale algebras. This proves the lemma.

**The constant groups.** Return to the two curves. Put $Q=5^9$, so $k=\mathbf F_{Q^2}$ and $54\mid Q+1$. The Hermitian curve

```math
U^{Q+1}+V^{Q+1}=W^{Q+1}
```

dominates both curves over $k$: on $W=1$ use

```math
x=U^{Q+1},\qquad
               y=\alpha U^{(Q+1)/54}V^{b(Q+1)/54},
                  \qquad \alpha^{54}=(-1)^b .
```

The constant exists since $108\mid Q^2-1$. These nonconstant maps extend to the smooth projective models.

On the Hermitian curve the tangent line at any geometric point $P$ cuts out

```math
QP+\operatorname{Fr}_{Q^2}P .
```

Indeed the tangent coefficients are the $Q$-th powers of the coordinates with the indicated signs. The expansion along the line has no terms of degrees 1 through $Q-1$, and $\operatorname{Fr}_{Q^2}P$ lies on it. If $P$ is rational, taking a rational direction on that line also kills the degree-$Q$ term by conjugating the tangent equation. Smoothness of the plane curve excludes line components. Subtract the tangent divisor at a rational point. The resulting principal divisor relation proves that Frobenius acts by $-Q$ on degree-zero classes. Pushing these relations through the two finite maps proves the same on each Jacobian, since every geometric point of the target has a preimage. Hence the two reduced point systems are isomorphic as discrete Galois modules:

```math
J_b(\bar k)\simeq
           \bigoplus_{\ell\ne5}(\mathbf Q_\ell/\mathbf Z_\ell)^{50},
                 \qquad \operatorname{Fr}_{Q^2}=[-Q].
 \tag{12}
```

Indeed all points over $\bar k$ have finite order prime to 5 by the scalar action, and for each $\ell\ne5$ their $\ell$-power torsion has the indicated standard form. Equivalently over the extension of degree $m$ the group is $(\mathbf Z/|(-Q)^m-1|)^{50}$.

**Assembly.** Over a finite local $R$ the coefficient field splits the $J(R)$ coordinate of (3) into reduced points and the group $H(R)$. The same splitting works at every finite étale level. Use (12) on reduced points, (11) on relative points, and the identity on rank and degree, choosing the rational point above $x=0$ in each curve. These choices produce a lambda-ring isomorphism compatible with the entire finite étale diagram. Additive transfers in $K_0$ agree after a finite étale splitting extension with sums over the sheets, by base change. Because pullback to that extension is injective in (3), the isomorphisms commute with transfers. Finally decompose any finite commutative base ring into its local factors. This proves assertion 1.

In contrast, the single infinitesimal substitution of §5 is outside every such étale comparison. The obstruction concerns precisely the extra functorial structure, not the size of the list of coefficient rings.
