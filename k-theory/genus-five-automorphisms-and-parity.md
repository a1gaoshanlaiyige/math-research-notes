# A disk that needs two automorphisms: parity, symmetry, and one inseparable substitution

> **导读**　对同一对亏格五的曲线，只改底环上的箭头，就能得到三种答案。长度 26 的五元域圆盘上，全部可逆换元可以同时匹配，非可逆的 $T\mapsto T^5$ 却能分开它们。允许扩充系数后，单独一个自同构仍然不够；最小的二次扩域上，两个五元域代数自同构已经够了。
>
> 这里有个反转：在二次扩域上，如果要求自同构固定**扩充后的系数**，所有箭头又都不够。更一般地，域扩张次数的奇偶性把截断加法律首次分开的阶数从 25 改到了 125。本文是未经同行评议的研究稿。

## 1. Statements

Let $k=\mathbf F_5$ and $\kappa=\mathbf F_{5^f}$, and write $R_N(\kappa)=\kappa[T]/T^{N+1}$. Use the curves $C,D$ of [*The first failure of pointwise absolute $K_0$ is in genus five*](genus-five-absolute-k0-minimum.md), denoted [A]. For reference, their affine equations are $ay^3+by^2+cy+d=0$, with coefficients in increasing powers of $x$:

```math
\begin{array}{c|cccc}
 &a&b&c&d\\\hline
 C&301&1100&04221&101314\\
 D&010&1001&13011&132214 .
\end{array}
```

Write $G_C,G_D$ for the formal completions of their Jacobians at zero. For a finite commutative $k$-algebra $R$, put $K_X(R)=K_0(X_R)$, the integral group of vector bundles. An identification *respecting* a family of maps is a simultaneous intertwiner of their pullbacks. All positive identifications below are isomorphisms of lambda-rings; even additive isomorphisms are impossible in the negative results.

**Theorem 1 (parity).** The first order $N$ at which the two formal group laws cease to be isomorphic up to total degree $N$ over $\kappa$ is

```math
 N_f=\begin{cases}
 25& f\ \text{odd},\\
 125& f\ \text{even}.
 \end{cases}
 \tag{1}
```

The absolute groups can be identified naturally for all pullbacks between finite commutative $\kappa$-algebras $R$ with $(\operatorname{rad}R)^{N_f}=0$. On $R_{N_f}(\kappa)$ no identification respects the single substitution $T\mapsto T^5$ fixing $\kappa$.

**Theorem 2 (invertible substitutions, at $N=25$).**

1. On $R_{25}(k)$ there is a single identification respecting **every** $k$-algebra automorphism.
2. On $R_{25}(\kappa)$, given any **one** $k$-algebra automorphism, there is an identification respecting it. The identification may depend on that automorphism.
3. If $f\ge2$, **two** $k$-algebra automorphisms suffice to obstruct any identification. In particular the minimal extension degree for this is two. On $R_{25}(\mathbf F_{25})$ one can use the scaling $T\mapsto aT$ for a generator of $\mathbf F_{25}^\times$, and
```math
        z\longmapsto z^5\quad(z\in\mathbf F_{25}),\qquad
        T\longmapsto T/(1-T).
```
   If both maps must fix $\kappa$, the smallest extension degree is three. For every odd $f>1$ scaling by a primitive element and $T\mapsto T/(1-T)$ work, both fixing coefficients.

There is also a restriction on other tests. For **any** finite commutative $k$-algebra $R$ with $(\operatorname{rad}R)^{26}=0$, every subgroup of $\operatorname{Aut}_k(R)$ of order not divisible by 25 admits a simultaneous identification. This is proved in §5 and does not assume a one-variable algebra.

We use the following inputs, all with respect to the same pair:

* [A, §§3–5] gives the Frobenius polynomial, a normal form modulo $5$ and an equivariant identification of reduced Jacobian points over $\bar k$.
* [*Sharp Verschiebung cutoffs*](linear-verschiebung-rigidity-and-two-pullbacks.md), denoted [V], §2 gives the decomposition of a disk. [*Sharp buds*](sharp-buds-for-supersingular-abelian-varieties.md), denoted [B], §2 identifies maps of buds with truncated Cartier maps.
* [*Two automorphisms*](two-automorphisms-recover-all-bud-maps.md), denoted [U], gives the fractional linear substitution calculation.

By [A, (17)–(18)], it suffices for a positive comparison to identify $G_C[I]$ and $G_D[I]$, the groups of formal points in $I=\operatorname{rad}R$. The reduced part is already identified over all finite reduced $k$-algebras, compatibly with all maps. The section of $R\to R/I$ by coefficient fields is canonical over finite fields, and the two integer coordinates (rank and degree on each component) can be left alone. Conversely, on a local test the formal subgroup is the $5$-primary torsion of the absolute group: the Jacobians have no nonzero geometric points of order 5. This allows us to work entirely with the formal subgroup, even when no reduction map is marked.

## 2. The order-25 presentation

Use the module $M$ of $p$-typical curves, $p=5$, with $V\gamma(T)=\gamma(T^p)$ and $VF=FV=p$. Over the prime field this is the Dieudonné lattice of [A] by principal polarization. Upon coefficient extension it suffices to extend the basis of curves, with $F$ semilinear for Witt Frobenius $\sigma$, $V$ semilinear for $\sigma^{-1}$. We first work over the prime field. Put $Q=M/VM$ and $H=F|_Q$.

There are elements $x,y$ such that $x,Fx,F^2x,y,Fy$ induce a basis of $Q$ and

```math
       F^3x\equiv V F y,\qquad F^2y\equiv e\,V F x \pmod {V^2M},
       \qquad e_C=2,\quad e_D=3 .
       \tag{2}
```

To prove this, start with the lifts in [A, (13)]:

```math
 F^3x=-V^j x+pR_1,\qquad F^2y=-V^l y+pR_2,
       \qquad (j,l)=(3,2)\text{ or }(2,3).
```

The five indicated vectors together with $Vx,\ldots,V^jx,Vy,\ldots,V^l y$ are a basis of $M$. Indeed modulo $p$ the five $V$-images form the two chains of lengths $j,l$ in $\operatorname{im}\bar V$: their endpoints $-\bar F^3x,-\bar F^2y$ are independent by [A, (9)], and $\bar V$ kills both endpoints. Write $\eta$ for the coefficient of $Fx$ in $R_1$ modulo $p$ and $d$ for that of $y$ in $R_2$. Then

```math
\operatorname{Tr}(F^2)\equiv 2p(\eta+d)\pmod {p^2}.
```

In fact the two $Fx,F^2x$ diagonal entries are $p\eta$ modulo $p^2$, and those of $y,Fy$ are $pd$. All others vanish modulo $p^2$, since $F^2V=pF$, $F^2V^2=p^2$ and both $j,l$ are at least two. The polynomial $Z^{10}+75 Z^5+3125$ gives trace zero, so $d=-\eta$ modulo $p$.

Now [A, (13)–(14)] gives, with coefficients in $\mathbf F_p$ inside the $V$-terms,

```math
 F^3x\equiv V(b Fy+\eta F^2x),\qquad
 F^2y\equiv V(c Fx-\eta Fy+zF^2x) \pmod {V^2M},
 \qquad bc=e .
```

Put $s=\eta/b$. Replace $y$ first by $y+s Fx-(z+s\eta)Vx$. In the second congruence $F^2Vx=VF^2x$ cancels the remaining coefficient of $F^2x$, and the $Fy$ coefficient disappears by $sb=\eta$. The first congruence becomes $F^3x\equiv b V F y$ with this new $y$. Finally multiply $y$ by $b$. This proves (2).

Here and below coefficients in $\mathbf F_p$ used as multipliers in the lattice may be lifted to integers; all congruences just used are independent of those lifts. Equations (2) present the whole $W(\kappa),V$-module $M/V^3M$. Explicitly take the five vectors $x,Fx,F^2x,y,Fy$ and their $V,V^2$ translates. The relations are $V^3=0$, semilinearity, and $pu=VFu$ for each of the five vectors, using (2) for the ends of the chains. They and their $V$-translates suffice: the successive $V$-graded pieces have at most five generators killed by $p$ and their actual dimensions are five.

## 3. The arithmetic obstruction and its disappearance

Take the two presentations (2) over $\kappa$. If $f$ is even choose a nonzero $\lambda\in\mathbf F_{25}$ with $\lambda^5=-\lambda$, using the same letter for its Teichmüller lift. On the $D$ side replace $x,y$ by $\lambda x,-\lambda y$, and form their successive $F$-images. The first relation in (2) is preserved since $\sigma^3\lambda=-\lambda$. In the second the scalar switches sign, since $\sigma^2(-\lambda)=-\lambda$ and $VF=p$ is linear. Thus $3$ becomes $2$ in $\kappa$. By the presentation, the two $M/V^3M$ are isomorphic with $W(\kappa),V$.

Conversely forget **all** scalar structure except the additive group and $V$. Solving $Vw=pu$ on $M/V^3M$ recovers $F$ on $M/V^2M$, since the ambiguity in $w$ is precisely $V^2M/V^3M$. On $Q$ we therefore know $H$ and

```math
                         D_0=V^{-1}F^3 .
```

Here $F^3M\subset VM$, $F^3VM\subset V^2M$, and the inverse is taken from $VM/V^2M$ to $Q$. As in [A, §6] there are intrinsic additive maps

```math
 Q/\ker H^2\ \xrightarrow{D_0}\
    (\ker H\cap HQ)/H^2Q\ \xrightarrow{Hw\mapsto D_0w}\ H^2Q.
 \tag{3}
```

For clarity, in the basis of (2), writing $X,Y$ for the reductions of $x,y$,

```math
 D_0 X=HY,\qquad D_0 Y=e H^2X,\qquad D_0(HQ)=0.
```

Thus the maps are well defined ($D_0$ kills $\ker H$ too). The first has semilinearity $\sigma^4$ and the second $\sigma^3$; $H^2$ identifies the outside terms with semilinearity $\sigma^2$. Following (3) by $(H^2)^{-1}$ gives the $\mathbf F_p$-linear endomorphism $t\mapsto e\,t^{5^5}$ on a copy of $\kappa$. The ratio of its two determinants is $(-1)^f$. Therefore odd $f$ distinguishes the two quotients even with only $V$.

For even $f$ the next level $M/V^4M$ always separates them. The same division recovers $F$ on $M/V^3M$. After further reduction modulo $p$, the image of $F^3$ vanishes on the $C$ side and not on the $D$ side: modulo $p$ its line is $\operatorname{im}\bar V^3$ in the first case and is distinct from it in the second, by [A, (9)].

Below level three the presentations coincide. By [B, (2)] the truncation for total order $p^{r-1}\le N<p^r$ is $M/V^rM$. This proves the bud assertions and all positive consequences of Theorem 1. On $R_{p^{r-1}}(\kappa)$ the single substitution $T\mapsto T^p$ recovers the additive group of $M/V^rM$ with $V$: apply the extraction argument of [V, §2] forgetting the scalar operator throughout. Explicitly the image of its $(r-j)$-th iterate has one length-$j$ summand, all others shorter; the shorter summands are known by induction and can be cancelled by Krull–Schmidt. This proves the remaining assertion of Theorem 1.

## 4. An equivariant comparison without a map of buds

The following lemma explains why invertible substitutions can see much less than all substitutions. We state it in any characteristic $p$, with formal groups defined over $\mathbf F_p$. Let $\gamma_1,\ldots,\gamma_d$ be $p$-typical curves giving a basis of the tangent space, and use primes for the second group. Suppose the two matrices of $F$ are of the form

```math
 F\gamma_i\equiv\sum_j h_{ji}\gamma_j+
                       \sum_j r_{ji}V\gamma_j\pmod {V^2M},
 \qquad
 F\gamma'_i\equiv\sum_j h_{ji}\gamma'_j+
                       \sum_j r'_{ji}V\gamma'_j\pmod {V^2M'}.
 \tag{4}
```

Take the $h_{ji}$ to be the **same integers** on both sides. Write $H=(h_{ji}\bmod p)$ and suppose

```math
                  (r_{ji}-r'_{ji})\bmod p=H S
 \tag{5}
```

for a matrix $S=(s_{ji})$ over $\mathbf F_p$. Our pair satisfies this: use the five curves of (2) as basis; the difference of the end columns lies in the image of $H$.

**Comparison lemma.** Let $I$ be a commutative nilpotent $\mathbf F_p$-algebra with $I^{p^2+1}=0$, not necessarily unital. Suppose a group $\Gamma$ of algebra automorphisms admits an equivariant additive map

```math
 D:I/I^p\longrightarrow I^p,\qquad D(f)\equiv f^p\pmod {I^{p+1}} .
 \tag{6}
```

We write $D(f)$ for its value on the class of $f$. Then there is a $\Gamma$-equivariant isomorphism of the two point groups. It is given on the curves by

```math
 \gamma_i(f)\ \longmapsto\
 \gamma'_i(f)+\sum_j s_{ji}\gamma'_j(D(f)).
 \tag{7}
```

Use any fixed integer lifts of $s_{ji}$. No scalar linearity or multiplicativity of $D$ is needed.

**Proof.** We give the details because multiplication by $p$ on $G[I^p]$ need not vanish. For each curve one has the universal addition rule [B, (4)]

```math
 \gamma_i(f)+\gamma_i(g)=\gamma_i(f+g)
       +(F\gamma_i)(S_1(f,g))+(F^2\gamma_i)(S_2(f,g)),
 \tag{8}
```

where $S_j$ is the $j$-th Witt coordinate of $[f]+[g]$, homogeneous of degree $p^j$. Higher terms vanish. Expand the last two curves using (4) at $S_1$ and the matrix $H^2$ at $S_2$. This is an exact equality because $S_1\in I^p$ and $S_2\in I^{p^2}$; the integer lifts in the last matrix do not matter.

These are defining relations if we use generators $\gamma_i(f)$ for every $i,f$, and $\gamma_i(0)=0$. Indeed, filter the presented group by the subgroups generated by arguments in $I^n$. On the $n$-th quotient, (8) makes these symbols additive in $I^n/I^{n+1}$, giving a surjection from $(I^n/I^{n+1})^d$. The composition to the actual associated graded group is an isomorphism by the tangent basis. The filtration is finite and the actual group is generated by the curves, proving the assertion.

On arguments in $I^p$ the proposed map is just replacement by the primed curve. Thus the right side of (8), apart from the term at $f+g$, differs from the primed correction by

```math
      \sum_j(r_{ji}-r'_{ji})\,\gamma'_j(S_1(f,g)^p).
```

On the left, the extra summands of (7) contribute exactly this discrepancy: $D$ is additive,

```math
                  S_1(D(f),D(g))=S_1(f,g)^p
```

by (6) and $I^{p^2+1}=0$, and at these arguments the matrix of $F$ is just $H$. Equation (5) proves agreement, as the discrepancy is in the last layer killed by $p$. Hence (7) defines a homomorphism. On all graded pieces it is the tangent identification: on the first the new terms are in $I^p$; for $n\ge2$, $D(I^n)\subset I^{p+1}$ and it vanishes for $n\ge p$. It is thus an isomorphism. Equivariance follows directly from (6). $\square$

## 5. Three ways to construct the correction

**All automorphisms over the prime field.** Let $I=(T)\subset\mathbf F_p[T]/T^{p^2+1}$. Put

```math
                    D(f)=f^p-T^{p^2-p}f .
 \tag{9}
```

It kills $I^p$: the only relevant coefficient is that of $T^p$ and it is fixed by Frobenius. Under any invertible substitution $T\mapsto z$, one has $z^{p^2-p}\equiv T^{p^2-p}\bmod T^{p^2}$, since the leading coefficient has $(p-1)$-st power 1 and the remaining factor is a $p$-th power. Multiplication by the argument supplies the last degree. Hence (9) is equivariant under the entire automorphism group, proving Theorem 2(1).

**Any one automorphism over any finite extension.** Now let $I=(T)\subset\kappa[T]/T^{p^2+1}$ and take a single $\mathbf F_p$-algebra automorphism $\tau$. Its action on $\kappa$ has order $n$; put $A=\tau^n$, which fixes coefficients, and let $a\in\kappa^\times$ be its linear coefficient on $T$.

In the $\kappa$-space $I/I^{p+1}$ there is a Frobenius-semilinear map $C$ satisfying

```math
                   C(T^p)=T^p,\qquad
                   CA=a^{p^2-p}AC.
 \tag{10}
```

Indeed on the generalized $a^p$-eigenspace of $A$ take a Jordan basis for $a^{-p}A-1$ containing $T^p$ as the end of a chain. Such a basis exists for any prescribed nonzero kernel vector: write the vector as a combination of bottom vectors, select a shortest chain with nonzero coefficient, and replace it by the corresponding combination of bottom segments of that length. Raise coefficients to the $p$-th power in this basis and set $C=0$ on the complementary primary part. This proves (10).

Use $D_0(f)=f^p-T^{p^2-p}C(f\bmod I^{p+1})$. The subtracted term is independent of the lift, and (10) shows that $D_0$ vanishes on $I^p$ and commutes with $A$. Specifically $A(T)^{p^2-p}\equiv a^{p^2-p}T^{p^2-p}\bmod I^{p^2}$. Choose $c\in\kappa$ of trace one over the fixed field of $\tau$ on $\kappa$. Then

```math
                D=\sum_{i=0}^{n-1}\tau^i(c D_0)\tau^{-i}
```

satisfies (6) for $\langle\tau\rangle$. Indeed the summands cycle and the leading terms add up by the trace. This argument works even if $p\mid n$, and proves Theorem 2(2).

**Small Sylow subgroups on arbitrary algebras.** Let $I^{p^2+1}=0$ and let $\Gamma$ be a finite group acting on the finite algebra $I$, with $p^2\nmid|\Gamma|$. It suffices to construct (6) for a Sylow $p$-subgroup, then average the conjugates over its cosets. A trivial Sylow subgroup needs only a vector-space lift. Otherwise write $P=C_p$ for that subgroup.

Set $U=I/I^p$. Decompose $U$ over $\mathbf F_p[P]$ into cyclic Jordan blocks $J_l$ of length $1\le l\le p$. For each summand take an equivariant lift $J_p\to I$ of the quotient $J_p\to J_l\subset U$, possible since $J_p$ is free. The map

```math
                 \operatorname{Sym}^p J_p\to\operatorname{Sym}^p J_l
 \tag{11}
```

has a $P$-equivariant section. To see this take the degree-$p$ piece of the Koszul resolution for the subspace $K=\ker(J_p\to J_l)$. The kernel of (11) has a finite resolution by

```math
 \bigwedge^i K\otimes\operatorname{Sym}^{p-i}J_p,\qquad
                        1\le i\le p-l .
```

All are free: in the regular permutation basis every monomial of positive degree less than $p$ has free orbit, and tensoring a regular representation with any representation, using diagonal action, gives a free representation. Free modules here are injective, by the perfect pairing of the group algebra from the coefficient of the identity in a product. Split the resolution successively from its left end; the kernel is injective and (11) splits.

Compose $v\mapsto v^p$ from $J_l$ to $\operatorname{Sym}^p J_l$ with this section, then apply the lift on the symmetric power and multiply in $I$. The sum over the blocks gives (6): replacing an input by another lift modulo $I^p$ changes a product of $p$ inputs by an element of $I^{2p-1}\subset I^{p+1}$. This proves the additional assertion after Theorem 2.

## 6. Two automorphisms at the first possible residue degree

Return to $p=5$. Let $f\ge2$ and choose $a\in\kappa^\times$ primitive. Let $A$ be scaling by $a$. In the decomposition [V, (2)] of the formal points on $R_{25}(\kappa)$ the summands are indexed by $1\le u\le25$ prime to 5, and $A$ acts on the $u$-th summand by $[a]^u$. The summand $u=1$, namely $M/V^3M$, is an intrinsic direct summand for $A$. Indeed no other admissible $u$ is congruent to $5^i$ modulo $5^f-1$ for $0\le i<f$. Even when $f=2$, the only additional representative congruent to 1 in the interval is 25, which is not admissible. As in [U, §2], the Chinese remainder theorem gives the projection $\pi$ as an integral polynomial in $A$, and $[a]$ generates the full scalar action on this summand.

Let $U_c$ denote $T\mapsto T/(1-cT)$ fixing coefficients. Put $U=U_1$. By [U, §3] on the first summand

```math
              \pi U\pi=1+d_1 V+d_2 V^2,\qquad
              d_i\in\mathbf Z_p,\qquad d_1\equiv1\bmod p .
```

Thus $V$ is a polynomial in this operator. When $f$ is odd this already suffices by (3), so the two coefficient-fixing automorphisms $A,U$ work.

For general $f$ let $\delta$ be coefficient Frobenius, choose $c$ with nonzero trace to $k$, and take $B=\delta U_c$. Then $B^f=U_{\operatorname{Tr}(c)}$, from which $U$ is obtained by a power. Also $U_c$ is conjugate to $U$ by scaling by $c$, itself a power of $A$. Thus $\delta$ is recovered as well. On the first summand its fixed subgroup is exactly the prime-field truncated module, by coefficient descent of the typical curve expansion. By (3) with $f=1$ no isomorphism can respect the two operators. For $f=2$ we may take $c=1$.

This proves Theorem 2(3). Together with (9) and Theorem 1, it shows why fixing the enlarged coefficient field, rather than just the prime field, changes the answer.
