# An octahedral ideal test and its first equality case
## How the two-adic valuation of one determinant selects the required multiple of a prime class

> **导读**　四次根相位不必从一个已知的二重覆盖开始寻找。对每个指定的全实八面体域，检查一个理想类的阶、一个符号和一个湮灭条件，就能判定该相位是否存在。这里的“有限”针对每个域，并没有给出遍历所有域的终止界。本文为研究稿，未经同行评议。

### 1. A characteristic test

Use [Three relations](three-relations.md) [T] and [One determinant](octahedral-determinant.md) [D]. We work with ordinary geometrically simple abelian varieties of dimension $g=24b$ and angle defect three in a fixed characteristic p, allowing arbitrary residue field size. The invariant $J_t$ is the source power for rational Tate classes on all powers after extension of degree t, with the operations of [T, §1]. The prime set in [An octahedral fourth root](octahedral-fourth-root.md) [O] will be enlarged to a set $\mathscr P_0$ characterized by a finite ideal test **per field**. The collection of fields to be considered is not bounded here.

**Theorem.** The following conditions on p are equivalent.

1. $p\in\mathscr P_0$, as defined in §4.
2. For some sufficiently large **even** b, the maximum of $J_t$ in characteristic p at $t\equiv2\bmod4$ is $10b^2-b$.
3. For every sufficiently large b and every $t\equiv2\bmod4$, that maximum is $10b^2-b$ and can be attained with a principal polarization.

The constants in these eventual assertions can be chosen uniformly in p and t. In particular $\mathscr P_0$ contains a positive-density set of primes and is contained in $p\equiv1\bmod4$.

We give a more general test for the fourth-root phase at **any** matrix with two equal rows and binary rank two. The distinction from [D] is that the characteristic can now be arbitrary and the determinant can be highly divisible by two. The test uses a sign, the order of one class, and one further annihilation condition. It does not presume a double cover of the Galois field.

### 2. The finite calculation

Let G be the signed coordinate permutations of sign product one in dimension three, with representation $\rho$, and use $s_j,s=s_3,\tau,r,C$ as in [O, §1]. Use $\rho'(h)=\det(\rho(h))\rho(h)$. Let E be totally real Galois with group G, $K=E(i)$ with $i^2=-1$, and let G act by fixing i. We use a prime $\mathfrak P$ above a rational prime p splitting completely in K.

Work over $O=\mathbf Z_{(2)}$, the integers localized at two, and write all module operations **additively**, including those on multiplicative groups. Put

```math
\begin{gathered}
    \mathcal U=\{u\in K^\times:u\bar u=1\}\otimes O,\qquad
    \mathcal D=\{A\in\operatorname{Div}K:\bar A=-A\}\otimes O,\\
    \mathcal M=\mathcal D/\operatorname{div}\mathcal U,\qquad
    A=\mathfrak P-\bar{\mathfrak P},\quad a=[A].
 \end{gathered}
```

Here divisors are finite divisors. This last module is a finite two-group, a quotient of the class group by the map $P\mapsto P-\bar P$. The kernel of the divisor on $\mathcal U$ is the two-primary root-of-unity group $\mu$, by Kronecker's theorem and exactness of localization. It need not be fixed by all of G, but is fixed by $A_4$, the commutator subgroup. We write $\mathbf s$ for the unique element of order two in $\mu$, thus the multiplicative sign $-1$.

Use the group ring $\mathcal R=O[G]$. Define

```math
\begin{gathered}
   e=-(1-\tau)r(1-C/3),\qquad
   D=(1-s_1)(1+s)e,\qquad H=\sum_{v\in V}v,\qquad
   V=\{1,s_1,s_2,s_3\},\\
   x=(1,-1,0)^\top,\qquad y=(1,0,-1)^\top,\qquad x'=(1,1,-2)^\top.
 \end{gathered}                                                       \tag{2}
```

On every $\tau$-anti-invariant vector e acts by $1-C/3$, since $\tau r=r^{-1}\tau$; in particular e is idempotent. By [O, (9)] its natural matrix is $xy^\top$.

Compute

```math
2^m=\operatorname{ord}(D a),\qquad
      \operatorname{div}t_0=2^m D A,\quad t_0\in\mathcal U,\qquad
      \eta(a)=(s-1)t_0 .                                             \tag{3}
```

The order of zero is one. The divisor on the right is fixed by s, so $\eta(a)$ is either zero or $\mathbf s$: s fixes $\mu$ and has order two. This sign is unchanged by the choice of generator or by replacing A by an equivalent divisor, since $(s-1)D=0$.

For $d\in\mathbf Z[G]$ write $f=d^\ast$, with $\ast$ inverting group elements. Suppose

```math
M=\rho(d)\ \text{has first two rows equal and rank two modulo }2,
 \qquad\det\rho'(d)\ne0 .
```

Take X a primitive right kernel of M, necessarily with two odd coordinates as in [D, §2]. For any column Y define

```math
Z(Y)=\sum_{h\in G}\tfrac12(1,1,1)\rho(h)Y\,h .
```

This has coefficients in O when Y has integral-at-two coordinates and even sum. It then annihilates $\mu$, since its coefficients sum to zero on each coset of V. We have $Z(Y)P=Z(\rho(P)^\top Y)$ and $Z(X)f=0$.

**Phase criterion.** A certificate consists of an integer $l>0$ and an actual $v\in K^\times$ with

```math
v\bar v=1,\qquad \operatorname{div}v=l f A,\qquad
               \prod_h h(v)^{Z(X)_h}=\pm i .                         \tag{4}
```

Such a certificate exists if and only if

```math
\boxed{
  q=v_2(\det\rho'(d))-2\ \le m,\qquad
           \eta(a)=\mathbf s,\qquad 2^{m-q} f a=0 .\ }               \tag{5}
```

The integer q is nonnegative. The last two tests in (5) are at the prime of K, not just in its rational residue characteristic.

### 3. Proof of the criterion

**One column of the group ring.** By the tetrahedral edge calculation [D, (3)], $fe=W_0(1+s)e$ for $W_0\in\mathbf Z[G]$. We normalize the other columns. Choose $g\in G$ such that $X^\top\rho(g)x$ is odd; modulo two both vectors have two nonzero places, which can be made to overlap in just one. Then

```math
U=f(1-e)+ge
```

is a unit in $\mathcal R$. Indeed $\rho(U)$ is invertible modulo two since $\rho(f)$ has kernel spanned by x and image the plane orthogonal to X over $\mathbf F_2$. Here is the ring justification. On any simple $\mathbf F_2[G]$-module the normal four-group V acts trivially: its fixed space is nonzero and G-stable. For the quotient $S_3$, the simple modules are the trivial line and the sum-zero plane of the three-letter action. To see this, the central idempotent C over $\mathbf F_2$ gives a two-dimensional group algebra summand for the quotient of order two; the other four-dimensional summand maps isomorphically onto the endomorphisms of the plane, since $1,r,\tau,r\tau$ are linearly independent there. These two simples occur in $\rho\bmod2$. Invertibility on all simples gives invertibility in the finite algebra (otherwise a proper left ideal lies in a maximal one), then over O by the determinant of multiplication on the free module.

Set

```math
f_1=U^{-1} f=1-e+W(1+s)e,\qquad W=U^{-1}W_0 .
```

Since $\rho((1+s)e)=0$, we have $\rho(f_1)=I-xy^\top$, and

```math
Z(y)U^{-1}=\lambda Z(X),\qquad \lambda\in O^\times .
                                                                        \tag{6}
```

In fact $\rho(U^{-1})^\top y$ is killed by M and is primitive at two.

We need only the following small corner of the algebra:

```math
eW(1+s)e=\alpha e(1+s)e+\beta H e,\qquad
                  \alpha,\beta\in O,\quad v_2(\alpha)=q .             \tag{7}
```

We verify the coefficients. Besides $\rho,\rho'$ there are only the three simple representations from the quotient $S_3$, as in [The exact quadratic laws, §2](three-relations-exact.md). On the two lines e vanishes. The natural matrix of both sides vanishes. In $\rho'$ the idempotent is $x'\ell$ with $\ell=(-1,2,-1)/3$. Thus the scalar on its image on the left is $-4\ell\rho'(W)e_3$, where $e_3$ is the third coordinate vector. This scalar is also $\det\rho'(f_1)$, since $f_1$ is identity on the kernel of the idempotent. On the right the scalar is $4\alpha/3$, giving $\alpha=-3\ell\rho'(W)e_3$ and the valuation in (7), because U is a unit.

On the sum-zero plane let P denote the ordinary unsigned permutation representation. The idempotent is the restriction of $xy^\top$, and the left scalar is $2k$ where $k=y^\top P(W)x$. On the right it is $2\alpha+4\beta$. Since $x\equiv(1,1,1)^\top+e_3\bmod2$, and $y^\top(1,1,1)^\top=0$, we have $k\equiv\alpha\bmod2$. This proves (7), with $\beta=(k-\alpha)/2$.

**The sign.** Suppose $j\ge0$ and $2^j f a=0$. Use the actual localized divisors

```math
A_1=2^j A,\qquad B=eA_1,\qquad Y=\alpha(1+s)B+\beta H B .
```

Choose $v\in\mathcal U$ with divisor $fA_1$. Then $eU^{-1}v$ has divisor $eY$ by (7). As $sY=Y,\ \tau Y=-Y$, it follows that $[Y]$ is fixed by r: $0=[eY]=(1-C/3)[Y]$. The group generated by r and s includes $s_1$. Consequently

```math
2[Y]=[(1+s_1)Y]=k[H B]=0 .                        \tag{8}
```

For the final equality, the left side is r-invariant while $CHB=HCeA_1=0$ and three is invertible. In particular **both** $(1+s_1)Y$ and $(1-s_1)Y$ are principal in our norm-one divisor group.

Take $t_+,t_-\in\mathcal U$ with those two divisors and $t=t_++t_-$, so $\operatorname{div}t=2Y$. Now $(s-1)t_+=0$. Indeed the divisor $kHB$ is V-invariant and negated by $\tau$. Thus $(s_1-1)t_+,(s_2-1)t_+$ are signs, equal since $\tau$ swaps the two involutions and sends $t_+$ to its negative up to an element of $\mu$. As $s=s_1s_2$ the assertion follows. On the other hand

```math
\operatorname{div}t_-=\alpha 2^j D A .
```

This forces $q+j\ge m$, and

```math
(s-1)t=(s-1)t_-=\alpha\,2^{j-m}\eta(a).             \tag{9}
```

Here the scalar $\alpha 2^{j-m}$ is in O even when $j<m$.

Finally $Z(y)=C(1+\tau)(s_1-s)$, and $Z(y)e=Z(y)$. Twice $eU^{-1}v$ differs from $e t$ by an element of $\mu$, so (6) gives

```math
2\lambda Z(X)v=Z(y)t=(s-1)t .               \tag{10}
```

For the last equality put $\epsilon=(s-1)t$, a sign, and $a_1=(s_1-1)t$. Since $\tau t+t\in\mu$ and $s_2=s_1s$, one has $\tau a_1=-a_1-\epsilon$. Hence $(1+\tau)(a_1-\epsilon)=-3\epsilon=\epsilon$, fixed by the further action of C on signs. This proves (10).

The element $Z(X)v$ has zero divisor and thus lies in $\mu$. By (9)–(10) it has order four if and only if $\eta(a)=\mathbf s$ and $q+j=m$. This gives precisely (5). To pass between this computation and (4), divide out the odd part of l in the localization, or clear all denominators by an odd multiplier in the reverse direction. One may also raise to an odd power killing any odd-order root of unity in an actual generator. None of these operations changes whether its two-primary phase has order four. This proves both directions.

### 4. The primitive determinant and the characteristic set

We spell out the special simplification for $q=0$. Let $a_*=2^m a$, with m from (3). Require

```math
e a_*=a_*,\qquad (1+s)a_*\in\mathcal M^G,\qquad
                              \eta(a)=\mathbf s .                    \tag{11}
```

Define $\mathscr P_0$ to be the primes splitting completely in some K as in §2 for which (11) holds for some prime above p and some identification of the Galois group with G.

**Claim.** For any d as in §2 with $q=0$, existence of (4) at some prime above p in K is equivalent to success of (11) there for some prime above p.

One may arrange the augmentation of $W_0$ even as in [D, §2], by replacing d by $-sd$ if needed. The criterion (4) is unchanged up to changing the prime: replace $\mathfrak P$ by $s\mathfrak P$ and v by its inverse. In a box one may also add $b\sum_h h$, multiplying v by $(\pi/\bar\pi)^{bl}$ with $\pi$ a Gaussian prime below the chosen prime. The augmentation of W is likewise even since U is a unit.

Suppose $f a_*=0$. In (8) take $j=m$. Now $\alpha,k$ are odd, so $[HB]=0$. Consequently $w=(1+s)e a_*$ is fixed by G and killed by two: indeed $[Y]=\alpha w$ is fixed by r and s, negated by $\tau$, and killed by two. Thus $W w=0$ by even augmentation, and
$0=f_1 a_*=(1-e)a_*+W w$
proves $e a_*=a_*$. Conversely the first two conditions in (11) imply
$2w=(1+s_1)w=H e a_*=0$
by the same r-invariant versus C-killed argument. Therefore $f_1 a_*=0$, proving the claim by (5).

For each field K this is a finite class-group test. In fact the characters of the two-primary roots have been used only through the sign (3), computed by principalization at a specified order. For fixed K take $S_K\subseteq\mathcal M$ to be the union of successful classes for all identifications, closed under all Galois translates. The natural density of primes splitting in K and succeeding there is

```math
|S_K|/(48|\mathcal M|).                 \tag{12}
```

Indeed the class-group map is onto and Galois equivariant. Take the inverse image of $S_K$ in the Galois group of the [Hilbert class field](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168) over K. It is a union of conjugacy classes over the rationals, as that field is Galois over the rationals by uniqueness. Apply [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148). We make no density assertion about the union over all fields.

### 5. Equality in the even-dimensional subfamily

We first recall why (4) is the relevant test for actual varieties. In the regular octahedral branch with phase order four the label field has group $G\times\langle\text{bar}\rangle$, and p splits completely by [The cost of d relations, §5](the-cost-of-d-relations.md). The phase of $Z(X)$ belongs to this field by equivariance. It is a primitive fourth root by [T, (6)]. G fixes it: on the parameter $(1,1,1)$ each permutation acts trivially, and even sign changes preserve the class modulo twice the even-sum lattice. Thus the field is exactly of the form $E(i)$ in §2. If the base field has size $p^l$, take the product of its b roots in one oriented block. This product is in K since the kernel on labels permutes the block. By ordinarity, at each prime over p its valuation is l times an integer. In the convention of [T, (4)] the valuation of its h-conjugate at $\mathfrak P$ is $l d_h$. Dividing the product by $\bar\pi^{bl}$ yields (4), since $Z(X)$ has augmentation zero. Left multiplication of d by $\pm h$, for row signs and permutations, corresponds to replacing A by $hA$ and v by $v^{\pm1}$; a common translation for complementary coefficients is handled as in §4.

Conversely for a box with a strict interior entry and all complementary components invertible, (4) gives the integral element $\bar\pi^{bl}v$ of norm $p^{bl}$ over the real field. Apply the [relative norm lemma](two-relations.md) of *Two relations*, §5, with initial field size $p^l$ and sufficiently large exponents one modulo four. The middle condition for even b is automatic by splitting. This realizes the prescribed order-four phase and widths with a principal polarization.

For $p\in\mathscr P_0$ the box in [D, §4] has $q=0$, so the claim of §4 gives equality in (1) of [D] for all sufficiently large b, without a parity condition. Conversely suppose equality is attained for some sufficiently large **even** b. By [D, §3] this requires the regular octahedral branch, original phase order four, two equal rows after signs and permutations, binary rank two, and X given by the cross product of the two different rows up to sign.

We show that $q=0$ is then necessary. Use the notation of [D, §3], where $N=2b$. We may permute and sign the columns and the rows so the maximizing minor is

```math
u'_1 w'_2-u'_2 w'_1,\qquad
         w'_2=t_0,\quad w'_1=r_0,\quad t_0\ge r_0\ge0 .
```

The two odd numbers $t_0,r_0$ and equality in the final estimate of that section force

```math
t_0=4b-1,\qquad r_0=2b+1 .
```

All the intermediate inequalities are therefore equalities. As $t_0>r_0>0$, with the signs just chosen the half-integers there must satisfy

```math
P=2b-\tfrac12,\qquad R=\tfrac12,\qquad
               H=-b+\tfrac12,\qquad K_*=-\tfrac12 .
```

For the two contributions to the first column of the first cyclic row we have $\{a_1,A_1\}=\{2b,2b-1\}$. After swapping the equal rows, which interchanges the two cyclic descriptions, take $a_1=2b$. The triple constraints then give $b'_2=c_3=0$ and $B'_2=-1,\ C'_3=\delta=\pm1$, since $C'_3$ is odd. The common row forces $b'_1=1,\ B'_1=0$. The second remaining-row entry then gives $c_2=2b-1,\ C'_2=2b$, forcing $A_3=0,\ a_3=\epsilon=\pm1$. Now $a_2=1-b,\ A_2=-b$ by the second entry of the common row. The first remaining-row entry gives $c_1=b+1,\ C'_1=b$. Writing $h=b'_3$, we have $B'_3=h-\epsilon$. Hence

```math
M_+=\begin{pmatrix}2b&1-b&\epsilon\\1&0&h\\b+1&2b-1&0\end{pmatrix},
   \quad
   M_-=\begin{pmatrix}0&-1&h-\epsilon\\2b-1&-b&0\\b&2b&\delta\end{pmatrix}.
```

These sign and permutation normalizations do not change the absolute twisted determinant: they are left and right group multiplications, possibly with a common sign, and the all-elements sum has zero twisted projection. Choose the third column sign so $\epsilon=1$. The number h has parity opposite to b, by the second cyclic triple. Directly,

```math
\det(M_+-M_-)=
          \begin{cases}
             -4(b-h),&\delta=1,\\
              4(2b+h-2),&\delta=-1 .
          \end{cases}
```

For even b these are both four modulo eight. We have proved $q=0$. Return to the original column labeling, retaining only the row operations needed for the repeated rows. Formula (4) and §4 now force $p\in\mathscr P_0$. The positive-density set of [O] is included by [D], and splitting in K implies $p\equiv1\bmod4$. This proves the theorem.
