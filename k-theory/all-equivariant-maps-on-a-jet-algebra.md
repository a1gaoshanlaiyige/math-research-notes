# All equivariant homomorphisms on a finite-field jet algebra

> **导读**　两个可逆换元什么时候能代替“对所有底环都自然”？先前的低阶判据在第一个 Dickson 不变式出现后失效，但失去的是同态的唯一来源，不是对象本身。本文在每一阶列出多出的同态和它们之间的全部关系。所有误差都落在一个平方零的高阶理想中，因而不能把两个不同构的截断形式群伪装成同构。
>
> 底域大于二元域时还有一个简便结论：只用两变量、两个可逆换元，把截断阶数在同一 Frobenius 层内稍作调整，就可以恢复全部同态，不必扩大剩余域。本文为未经同行评议的研究稿。

## 1. The answer at every order

Let $k=\mathbf F_q$, where $q=p^f$, and take $n\ge2,\ N\ge1$. Write

```math
R_N=k[X_1,\ldots,X_n]/(X_1,\ldots,X_n)^{N+1},\quad
 I=(X_1,\ldots,X_n),\quad \Gamma=\operatorname{Aut}_k R_N .
```

For commutative formal Lie groups $G,G'$ of dimensions $g,g'$ write $G[I]$ for the ordinary abelian group of points with coordinates in $I$. Put $\mathcal H_j(G,G')=\operatorname{Hom}_k(\operatorname{bud}_jG,\operatorname{bud}_jG')$: pointed series respecting the laws through total degree $j$. We consider

```math
\mathcal E_N(G,G')=\operatorname{Hom}_\Gamma(G[I],G'[I])
```

with **no** filtration, linearity or other compatibility required of the group homomorphisms. The classification itself works for commutative order-$N$ laws without requiring higher lifts. Choose coordinates for both laws.

Write $C_i$, $0\le i<n$, for the Dickson invariants with signs fixed by

```math
\prod_{a\in k^n}(Z+a\cdot X)=Z^{q^n}+\sum_{i=0}^{n-1} C_i(X)Z^{q^i}.
                                                               \tag{1}
```

For each nonconstant monomial $B=\prod_i C_i^{b_i}$ define

```math
d(B)=\sum_i b_i(q^n-q^i),\qquad
       s(B)=p^{\min_{b_i>0}v_p(b_i)},\qquad M_B=N-d(B).
```

Use only $B$ with $M_B\ge1$. Set

```math
\mathcal A_B=\{u\in\mathcal H_{M_B}(G,\widehat{\mathbf G}_a^{g'}):
                       \operatorname{ord}(u)>M_B-s(B)\}.
                                                               \tag{2}
```

The order is the least total degree present, or infinity at zero.

**Theorem 1.** There is a surjection

```math
\begin{split}
 \mathcal H_N(G,G')\oplus\bigoplus_B\mathcal A_B
     &\longrightarrow \mathcal E_N(G,G'),\\
       (h,(u_B))&\longmapsto
       \left(z\longmapsto h(z)+_{G'}\sum_B B(X)u_B(z)\right).
 \end{split}                                                    \tag{3}
```

The second summand takes values in a square-zero ideal, where addition is ordinary. The kernel consists exactly of the homogeneous Moore relations of §7. In particular:

* The equivariant groups are isomorphic if and only if the order-$N$ buds are isomorphic over $k$.
* Evaluation of buds is fully faithful at this order for **all** commutative formal Lie groups if and only if there is no nonconstant Dickson monomial $B$ and integer $j\ge0$ with

```math
d(B)+p^j\ \le N<d(B)+p^j+s(B).                \tag{4}
```

  Every failure has an additive one-dimensional witness.
* Throughout, $\Gamma$ can be replaced by the two operators of [*Two symmetries without enlarging the field*, §§4–5](two-symmetries-without-enlarging-the-field.md), except when $q=n=2$, where the three operators there suffice. In particular three **variables** always suffice with two operators for the isomorphism assertion.

The first obstruction in (4) occurs at $N=q^{n-1}(q-1)+1$. The distinction between morphisms and objects at that endpoint persists throughout the theorem.

## 2. Invariants and linear covariants

We record the algebra needed in the proof. Regard a linear substitution as $X\mapsto A X$, $X$ a column, and set $V=kX_1+\cdots+kX_n$ inside the polynomial ring $P=k[X_1,\ldots,X_n]$.

The invariant ring of the full linear group is $k[C_0,\ldots,C_{n-1}]$, a polynomial algebra. Indeed (1) is additive in $Z$: adjoining one more line to a subspace replaces the previous additive polynomial $L(Z)$ by $L(Z)^q-L(v)^{q-1}L(Z)$ for the new basis element $v$. All variables are integral over the indicated subring, so the $n$ coefficients are algebraically independent. The fraction field of $P$ is a splitting field of (1) over the field of these coefficients, with simple roots forming $V$. Its Galois group acts faithfully and linearly on $V$, and all linear substitutions occur. Integral closedness of a polynomial ring proves the claim. In particular an invariant is an $s$-th power in $P$, for $s$ a power of $p$, exactly when each of its Dickson monomials is such a power: the unique root is again invariant.

Every $\mathbf F_p$-linear, linear-group-equivariant map $V\to P$ is a unique sum

```math
v\longmapsto\sum_{a=0}^{fn-1}
                                  D_a(X)v^{p^a},              \tag{5}
```

where the $D_a$ are invariants. To check this, expand the value on $cX_i$ uniquely in the functions $c^{p^j}$, $0\le j<f$. These form a basis of the $\mathbf F_p$-linear functions $k\to k$ over $k$, by the root bound and dimension. For fixed $j$ the resulting column $Y$ satisfies
$Y(A X)=A^{(p^j)}Y(X)$, with entrywise powers. Its first component vanishes at $X_1=0$: use the substitution $X_2\mapsto X_2+X_1$ on the second component. Scaling $X_1$ then forces $X_1^{p^j}\mid Y_1$, including $q=2$.

Solve for $Y$ in the columns $X^{(p^j q^i)}$, $0\le i<n$. Their determinant is nonzero by distinct exponents and, up to a unit, is the product of all projective linear forms, each to power $p^j$: divisibility follows by changing rows by a linear substitution, and degrees agree. Every Cramer numerator has the same divisibility, by the preceding first-component check and linear changes. The coefficients are thus polynomials, and invariant by uniqueness. This proves (5).

We need a refinement. Suppose $Q:V\to P$ is such a covariant and

```math
Q(X_1)\in k[X_1,X_2^p,\ldots,X_n^p].
```

Then

```math
Q(v)=v J(X)^p+Q_0(v)^p                       \tag{6}
```

for an invariant $J$ and another such covariant $Q_0$. Indeed for every nonzero $v$, the differential of $Q(v)$ is a multiple $J_v\,dv$, by linear changes of variables. Applying additivity to any two independent linear forms shows their $J_v$'s agree; since $n\ge2$ all agree with one invariant. From $v=X_i$ this invariant lies in each $k[X_i,X_j^p:j\ne i]$, hence is a $p$-th power. Subtract $vJ^p$ and take $p$-th roots. All assertions respect homogeneity.

## 3. What nonlinear substitutions force

For $1\le L\le N$ put

```math
s_L=\min\{p^b:b\ge0,\ p^b>N-L\}.
```

A polynomial $a$ in $R_N$ fixed by every substitution fixing $x=X_1$ has its homogeneous part $a_L$ in

```math
k[x,X_2^{s_L},\ldots,X_n^{s_L}].    \tag{7}
```

Here it is important not to argue one homogeneous degree at a time without checking possible collisions.

Fix $y=X_j,\ j\ne1$. If $a_L$ depends on $y$, let $r_L$ be the largest power of $p$ dividing every positive $y$-exponent there. The first possible change under $y\mapsto y+H$ for a homogeneous quadratic $H$ is in degree $L+r_L$, and equals $b_L H^{r_L}$, with $b_L\ne0$ the formal derivative in $y^{r_L}$. Take the least such degree among all contributing $L$. If it is at most $N$, choose among the tied terms the smallest $r=r_L$; it occurs for a unique $L$. For $H=x^2$ and $H=xy$, the two leading sums must both vanish. Every other term is a polynomial in $y^{pr}$ over the field of the other variables. Thus both $b_L x^{2r}$ and $b_L(xy)^r$ are in that field extended by $y^{pr}$. Their ratio $(y/x)^r$ is not, a contradiction. This proves (7) for every transverse variable.

For each term in (3), with $s=s(B)$, any substitution $\sigma$ satisfies

```math
B(\sigma X)-B(X)\in I^{d(B)+s},
```

by linear invariance and the $s$-th power property. Thus (2) ensures equivariance. Additivity to order $M_B$ suffices after multiplication by $B$. If $L=d(B)+\operatorname{ord}(u_B)\le N$, then $N-L<s$ and $L\ge2s+1$, since $d(B)\ge q^{n-1}(q-1)s$. In particular $2L>N$. This proves well-definedness in (3).

A preliminary observation on any $\Phi\in\mathcal E_N$ is

```math
\Phi(G[I^a])\subset G'[I^a].         \tag{8}
```

For $a\ge2$, differences $\sigma z-_{G}z$ with $\sigma$ the identity modulo $I^a$ generate $G[I^a]$. Indeed take $z$ on a coordinate axis with entry $x$, and $x\mapsto x+w$, for $w$ of degree $b\ge a$. The difference starts with $w$ on that axis in degree $b$. Correcting successive degrees gives the assertion. Equivariance proves (8). Consequently $\Phi$ reduces to every lower order, equivariantly since all truncated substitutions lift.

## 4. A one-degree obstruction

Suppose a pointed map of commutative formal laws is additive through degree $b-1$, $b\ge2$. Lift its coefficients arbitrarily through degree $b$. Its defect of additivity in degree $b$ is a symmetric normalized homogeneous polynomial two-cocycle for ordinary addition: associativity gives the cocycle identity since only the linear parts act on a degree-$b$ error. Changing the lift changes it by a coboundary.

The obstruction to an additive lift vanishes unless $b=p^a$. In that case it is measured exactly by the coefficients in degree $b$ of

```math
h([p]_G z)-_{G'}[p]_{G'}h(z)
                     =\sum_i c_i z_i^{p^a}\quad
                                   \bmod\text{ higher terms}. \tag{9}
```

These coefficients do not depend on the lift. We recall the short proof. It suffices to restrict the cocycle to the axes: the extension it gives, with addition
$(u,x)+(v,y)=(u+v+C(x,y),x+y)$, splits if it splits on each axis, by adding the axis sections. The corrections remain homogeneous of degree $b$.

In one variable, put $c=[X^{b-1}Y]C(X,Y)$. Differentiating the cocycle identity gives

```math
\partial_Y C(X,Y)=c((X+Y)^{b-1}-Y^{b-1}).
```

If $p\nmid b$ subtract the coboundary with coefficient $c/b$; the remaining derivatives in both variables vanish, hence the remainder is zero. If $p\mid b,\ b>p$, the coefficient of $X^{b-p}Y^{p-1}$ on the left is zero, forcing $c=0$ since $\binom{b-1}{p-1}\equiv1\bmod p$. Descend by replacing $X^p,Y^p$ by $X,Y$. At $b=p$ the remaining possible class is a multiple of

```math
((X+Y)^p-X^p-Y^p)/p
```

computed over the integers and reduced. Its sum at $(jX,X)$, $1\le j<p$, is $-X^p$. This sum vanishes on coboundaries; applied to the defect it is exactly the difference in (9) for the convention $h(x+y)-h(x)-h(y)$. This proves the test, also for $p=2$.

## 5. Repairing a presentation before lifting it

We prove (3) by induction on $N$, starting with zero at order zero. Reduce $\Phi$ through $N-1$ using (8), and choose an expression (3) there. At this stage the old $u_B$'s are given through degree $M_B-1$; any present has $M_B\ge2$. They satisfy only

```math
\operatorname{ord}(u_B)\ge M_B-s(B).
```

We must arrange the **strict** inequality of (2) without changing the old homomorphism.

Group offending first terms by $s=s(B)$. They are in output degree $L=N-s$. The input degree $e=M_B-s$ is positive and the leading term is additive, hence a linear combination of coordinate powers $z_i^e$ with $e$ a power of $p$. Fix one input and output coordinate and write the offending sum on the corresponding linear input $v\in V$ as

```math
P_s(v)=\sum_B c_B B(X)v^{e_B},
             \qquad e_B=L-d(B).                              \tag{10}
```

We claim $P_s(x)$ lies in $k[x,X_2^{ps},\ldots,X_n^{ps}]$. In fact subtract the old intrinsic map from $\Phi$ in the target law, lifting that pointed series arbitrarily to order $N$. Its value on the axis with entry $x$ is fixed by the stabilizer of $x$. In degree $L\le N-1$ it is the ordinary sum of the old extrinsic terms. Apply (7), since $s_L=ps$. Terms with smaller $s(B)$ cannot occur there, and those with larger $s(B)$ already have the stated divisibility in the other variables. This proves the claim.

If $e_B<s$, separate the terms by their $x$-exponent modulo $s$. For a fixed such $e_B$ the sum $\sum c_B B$ has all transverse exponents divisible by $ps$. Invariance under coordinate permutations gives the same for every exponent. This is impossible for a nonzero combination of distinct Dickson monomials of exact depth $s$, by §2. Thus no offending term of this type remains.

For $e_B\ge s$, write $P_s(v)=Q(v)^s$. The root is a covariant as in (6). Apply (6) and then (5) to $Q_0$. We obtain a sum of terms

```math
c\, B'(X)v^{e'},\qquad
         e'\ge s\text{ a power of }p,\quad
         B'=1\ \text{or}\ s(B')\ge ps.                       \tag{11}
```

These replacements are valid on **all points at the old order**, not just on linear inputs. Every term of (10) still present and every term of (11) depends only on the linear part there, since $L+e_B,L+e'\ge N$.

Remove the offending input monomials in the old $u_B$'s and add (11) in their places. Removing or adding a power $z_i^{e'}$ here preserves old additivity: in the corresponding input budget $e'+s-1<2e'$ a nonlinear contribution to the source addition first occurs at $2e'$. The same holds for the terms removed. If $B'=1$, add this term to the intrinsic map by the target law: its degree $L$ satisfies $2L>N$, so it is itself an additive map through the old order. All extrinsic values here are in the square-zero range. The new nonconstant coefficients satisfy the required strict bound since $L+s(B')>N$. Performing the replacement for each $s$ proves the claim. In particular (10) was not assumed to have a unique monomial expression as a covariant.

## 6. The different obstruction levels cannot cancel

Lift the repaired expression to $N$, using arbitrary coefficients for the new degrees in $h$ and the $u_B$'s. Call the resulting function $H$. It intertwines all substitutions, by the strict bound just proved. Its defect is the sum in degree $N$ of the intrinsic defect and the defects of the $u_B$'s multiplied by $B$. Each vanishes if one argument lies in $G[I^2]$, since every involved input budget is at least two and the defect has positive degree in both arguments.

Now $Z=\Phi-_{G'}H$ takes values in the top degree $I^N$, and

```math
Z|_{G[I^2]}=0.                    \tag{12}
```

Indeed $Z$ is additive when either argument lies in that subgroup. For a substitution $\sigma$ tangent to the identity, $Z(\sigma z)=Z(z)$ since the top degree is fixed. Consequently $Z(\sigma z-_{G}z)=0$, and these differences generate by the proof of (8). This argument also applies when $N=1$ with the subgroup zero.

As $[p]_G z$ has no linear term and $I^N$ is killed by multiplication by $p$ in the group, the difference in (9) for $H$ vanishes on all points. Apply §4 on a single input axis at $x$. For each output coordinate this gives

```math
\sum_{a\ge0} x^{p^a}D_a(X)=0,           \tag{13}
```

where $D_a$ is the linear combination of the Dickson monomials with $M_B=p^a$ carrying the corresponding obstruction coefficients. Include $1$ for the intrinsic term if $N=p^a$. Only budgets at least two occur.

Crucially, $D_a$ is a $p^a$-th power. If such a $u_B$ has a nonzero obstruction it was nonzero through $p^a-1$, and its initial degree, being a power of $p$, is at most $p^{a-1}$. The strict bound implies

```math
s(B)>p^a-p^{a-1},\qquad s(B)\ge p^a.
```

The last implication also works for $p=2$. If $a$ is the least index in (13) with $D_a\ne0$, take $p^a$-th roots. Then $x D_a^{1/p^a}$ must be a $p$-th power. Exchanging $x$ and $X_2$ and taking the ratio would make $x/X_2$ a $p$-th power in the fraction field, impossible. Thus every $D_a$ vanishes, and independence of the Dickson monomials kills every individual obstruction.

By §4 we can therefore lift every summand additively by changing only its new degree. These changes respect (2). The remaining difference from $\Phi$ is an equivariant homomorphism into $I^N$ factoring through the linear input, by (12) or (8) applied to the difference as in (12). Use (5) in each matrix entry. Each resulting $B(X)v^{p^a}$ of degree $N$ with $B\ne1$ is the evaluation of $B(X)z_i^{p^a}$ at input budget $p^a$, an allowed term. A term with $B=1$ is itself a homomorphism of buds at the top degree. This completes the induction, including $N=1$.

## 7. All relations

Here is a precise kernel description, useful for counting as well as for deciding full faithfulness. Fix $L\le N$, put $s=s_L$, and use this degree only if $s\mid L$. Put $h=L/s$. Choose, independently in each input-output position, a polynomial relation

```math
\sum_{j\ge0} D_j(X) v^{p^j}=0\quad(v\in V),
 \qquad D_j\in k[C_0,\ldots,C_{n-1}]_{h-p^j}.                \tag{14}
```

Subscripts are ordinary polynomial degrees; negative degrees contribute zero. Raise (14) to the $s$-th power and interpret each monomial using (3), replacing $v^{sp^j}$ by the corresponding coordinate power $z_i^{sp^j}$. Constant coefficients belong to the intrinsic summand.

These are precisely the relations, added over $L$. More explicitly, the relation space in (14) is freely parametrized over $k$ by the coefficients $D_j$ for $j\ge fn$, the rest being uniquely determined by (5). They may be computed by reducing the higher powers on $V$ using (1). Any nonzero relation has $h\ge q^n$, hence $2L>N$. Since $sp^j>N-L$, the terms obtained are genuine additive maps in their respective input budgets, and evaluate only on the tangent space. This proves that the indicated relations are well-defined and lie in the kernel.

Conversely, in a kernel element take the least output degree $L$ of any nonzero presented term. The intrinsic map, if present at this degree, has additive leading term, and so does each $u_B$ contributing. A nonzero relation requires some extrinsic term, so $2L>N$. At an input axis with entry $x$, the relation thus reads

```math
\sum_{e} x^e P_e(X)=0,
```

where the $e$'s are powers of $p$, and the invariant $P_e$'s are $s$-th powers by (2). Terms with $e<s$ have distinct nonzero residues modulo $s$ and cannot occur. Taking $s$-th roots gives (14), first for $v=x$ and then for all $v$ by linear substitutions. Subtract this genuine relation, increasing the least degree. Repetition proves the assertion. The relations from different $L$'s are independent: their presented monomials have different output degrees and all lie in the square-zero range.

In particular the base-$q$ logarithm of the size of the kernel of (3) is

```math
gg'\sum_{\substack{1\le L\le N\\s_L\mid L}}
        \ \sum_{j\ge fn}\dim_k k[C_0,\ldots,C_{n-1}]_{L/s_L-p^j}.
```

There is no assertion that the whole intrinsic Hom group is a vector space.

## 8. Consequences

By (8) an equivariant isomorphism induces an isomorphism on tangent inputs. In (3) that map is exactly the linear part of $h$ on each variable; all extrinsic terms have higher order. The inverse function theorem for truncated series, or successive correction of homogeneous terms, makes $h$ an isomorphism of buds. The converse is immediate.

Evaluation of intrinsic maps is injective: any bud map is determined by its axis values in the coordinates of §2 of [*Two symmetries*](two-symmetries-without-enlarging-the-field.md), and these can be read on $X_1$. If (4) never occurs, no nonzero $u_B$ is possible, since its first degree would have to be a power of $p$. If (4) occurs take $z\mapsto B z^{p^j}$ on the additive group. Its value at $X_1$ is not a one-variable polynomial, since a nonconstant linear-group invariant cannot lie in $k[X_1]$. Thus (4) is exact. The extra endomorphism has square zero under composition: its image lies in order $L=d(B)+p^j$, and a second application has order at least $L+(L-1)>N$, since $N-L<s(B)$ and $L\ge2s(B)+1$. Consequently it can also be added to the identity to give an extra automorphism.

For $q>2$, every order $N=(q-1)p^b,\ b\ge0$, is fully faithful. Indeed a competing $B$ would have $s(B)\le p^b$, and $N-d(B)$ would be a positive multiple of $(q-1)s(B)$. The interval $[p^j,p^j+s(B))$ contains no such multiple: if $p^j<s(B)$ it ends before $2s(B)$, and otherwise its only multiple of $s(B)$ is $p^j$, not divisible by $q-1$.

Now suppose the laws come from smooth commutative formal Lie groups over $k$. In the notation of [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md), restriction on Hom groups is an isomorphism between orders in the same interval $[p^a,p^{a+1})$, since both identify with the same maps of typical-curve modules modulo $V^{a+1}$ respecting $W(k)$ and $V$. Thus for $q>2$ all bud Hom groups can be read with two variables and two fixed substitution formulas over the **original** field: use $N=(q-1)p^{a-f+1}$ for $a\ge f-1$, and $N=p^a$ otherwise. The small orders are below the first obstruction. Here one evaluates the actual formal groups at the chosen order; it is not necessary to select lifts of a given bare truncated law to apply Theorem 1 at its original order.

For example over $\mathbf F_5$, order $25$ already has the extra map $C_1 z^5$ in two variables. The equivariant group still determines the order-$25$ bud up to isomorphism. To obtain **all** and only the genuine maps at that order one can instead evaluate at order $100$ with two variables, or stay at order $25$ and use three variables. When the formal groups are formal Jacobians, all the evaluations here are kernels of reduction in ordinary $K_0$ with the corresponding pullbacks, as in [*Two symmetries*, §6](two-symmetries-without-enlarging-the-field.md).
