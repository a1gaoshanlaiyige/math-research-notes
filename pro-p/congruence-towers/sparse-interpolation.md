# Finite interpolation of commuting jets, with every prime retained

*Research manuscript.*

> **导读**　只给出若干个分散的观测点，不必从第一层开始，也不必给出矩形窗口。在这些点上要同时实现所有零特征域的关系空间，还可事先指定每个素数的全部幂商。判据只检查给出的观测值。一个观测点到另一个观测点的传播费用，有一个整数最小值公式；费用还剩多少，就必须容纳多少次连续求导。第一层尤其简单：任何由有限存在方程定义、在有理数上为零的子空间规则，都可由同一张整交换子表在全部域上实现；若还要求所有有限幂商上的相应群为零，恰好再要求每个有理局部域都给出满空间。

## 1. Sparse data

Fix a finitely generated abelian group A and $`U=A/A_{\rm tors}`$. For some finite set

```math
          \mathcal E\subseteq\{(s,a)\in\mathbf N^2:0\le a<s\},
                  \qquad \mathbf N=\{0,1,2,\dots\},
```

prescribe at each $`e=(s,a)\in\mathcal E`$ a subspace $`D_{e,k}\subseteq U_k=U\otimes k`$ for every field k of characteristic zero. There need be no inclusions in the index set, and one may observe only one cut. Put $`N=\max(\{1\}\cup\{s:(s,a)\in\mathcal E\})`$.

We seek a finitely generated torsion-free nilpotent H of class two with $`B(H)=A`$, where B means integral second homology modulo the classes from commuting pairs. For each k take the commutator on the exterior square of $`H/Z(H)`$ over $`k[t]/t^s`$. Its kernel modulo the span of decomposable elements of the kernel is the marked exterior commuting quotient. We prescribe exactly

```math
               D_{e,k}=\{v\in U_k:t^a v\text{ vanishes in this quotient}\},
```

using integral cycles for the marking, as in [U, §1](all-fields-all-powers.md). No values at unlisted cuts are prescribed. Optionally prescribe also all marked power diagrams of [F, §1](frobenius-profiles.md), namely

```math
        C_{p,m}=B(H/H^{p^{m+[p=2]}}),\qquad  m\ge0,
```

with reductions and maps from A; one may keep the indicated forward maps as well. Here powers generate the subgroup in the denominator.

The single-ticket cost of e is

```math
 \mu_e(m)=\min_{q\in\mathbf N}\{qa+(m-qs)_+\},
                    \qquad (x)_+=\max(x,0).                                    \tag{1}
```

It suffices to take the two integers bracketing $`m/s`$. This cost starts at zero, is nondecreasing with jumps at most one, satisfies $`\mu_e(jm)\le j\mu_e(m)`$, and translates by a after s. Its rate is $`a/s`$, attained at s. In particular $`\mu_e(s)=a`$.

## 2. The exact tests

**Theorem.** The following tests are necessary and sufficient.

1. Each assignment $`D_e`$ is **existential**: membership is given on all fields by existence of a solution of a finite system of polynomial equations over $`\mathbf Q`$, with the vector as free input. Equivalently it is preserved by field embeddings and commutes with ultraproducts, by [O, §2](intrinsic-all-fields.md). Require $`D_{(s,0),\mathbf Q}=0`$ whenever such a cut is listed.
2. For each $`e=(s,a),\,f=(m,h)`$ in the list and $`0\le i\le h-\mu_e(m)`$, require

```math
             \partial_i\cdots\partial_1 D_{e,k}\subseteq D_{f,k}                \tag{2}
```

over every k for arbitrary $`\mathbf Q`$-derivations of k acting on vector coordinates. At $`i=0`$ this means ordinary inclusion; a negative upper bound gives no test.

Without power data this is the entire criterion, and we may arrange $`H'=Z(H)`$. With power data add just the following:

3. The marked diagrams pass [F, §1](frobenius-profiles.md). Write $`W_C(m,h)`$ for their canonical Frobenius profile on the cyclic subgroups of the Galois group of a finite profile field K. At an unramified p, for a choice of place, let $`W_p(m,h)`$ denote the descent to $`\mathbf Q_p`$ of the space at its cyclic decomposition group. Require for almost every p

```math
                        D_{(s,a),\mathbf Q_p}=W_p(s,a)
                                         \qquad((s,a)\in\mathcal E).           \tag{3}
```

4. With $`M_{p,m}`$ the image of $`\ker(A_{\mathbf Z_p}\to C_{p,m})`$ in $`U_{\mathbf Z_p}`$, put

```math
 F_{p,\lambda}=\{v\in U_{\mathbf Q_p}:\exists c\in\mathbf N\
       \forall m\in\mathbf N,\quad p^{c+\lceil m\lambda\rceil}v\in M_{p,m}\}.
```

At **every** prime p require

```math
              F_{p,0}\subseteq D_{(s,a),\mathbf Q_p}
                            \subseteq F_{p,a/s}
                                    \qquad((s,a)\in\mathcal E).              \tag{4}
```

The minimum torsion Smith multiplicities of the abelianization remain those of [F](frobenius-profiles.md). Every permitted enlargement is possible.

In particular all the formal data outside the list, including every late slope, have been eliminated. The conditions need not constitute a decision algorithm. For (2) it is enough to test finitely generated fields: take a transcendence basis of the field generated over the rationals by the vector and its finite membership witnesses. On this smaller field any iterated derivative of order i is a k-linear combination of iterated partials of orders at most i by the product rule and separability. Apply (2) in the smaller field for all those orders and extend by test 1.

**Necessity.** By [O](intrinsic-all-fields.md) the full profile is existential, nested, stable under multiples and diagonal increases, and differentiating costs at most one. From $`(s,a)`$ we get $`(qs,qa)`$ for $`q>0`$, hence $`(m,qa+(m-qs)_+)`$ by truncation or diagonal increases. The $`q=0`$ cost is automatic. This proves (2). Over $`\mathbf Q`$ a true commuting pair clears denominators. For power data, at almost every prime the formal profile over $`\mathbf Q_p`$ is the descent of the canonical cyclic one, by [F, §2](frobenius-profiles.md) and the large-field description of [T, §1](large-field-jets.md). More explicitly each projective component label of [T](large-field-jets.md) having the required embedding is active at all sufficiently good places by Lang–Weil and smooth lifting. Dropping those point conditions therefore gives a Frobenius profile, and [U, (5)](all-fields-all-powers.md) and uniqueness in [F](frobenius-profiles.md) identify it with the canonical one after common inflation. The comparison [U, (6)](all-fields-all-powers.md) at every prime gives (4): any vector admitted at $`(s,a)`$ has rate at most $`a/s`$, and over the large field $`\mathbf Q_p`$ any rate-zero vector attains zero at a positive level, hence at all levels by truncation and multiples.

## 3. The unprescribed levels over all fields

We shall construct a full family V satisfying the intrinsic tests of [O](intrinsic-all-fields.md), then use that theorem. For any existential D let

```math
              \widetilde D_k=U_k\cap D_{k((u))}.
```

By [O, (12)](intrinsic-all-fields.md) this is existential, stable under Laurent extension with scalar extension understood, contains D and equals D over large fields. It is spanned by algebraic vectors, so is stable under every derivation. Recall that a field is large if rational points on a smooth geometrically integral variety with one rational point are Zariski dense.

### 3.1. Derivative spans that still have finite witnesses

For each e there exist existential subspace assignments

```math
       D_e=D_e^0\subseteq D_e^1\subseteq\cdots\subseteq D_e^N=\widetilde D_e
```

with, for every $`i<N`$,

```math
      \partial D_{e,k}^i\subseteq D_{e,k}^{i+1},\qquad
      D_{e,k}^i\subseteq D_{f,k}\quad\text{if } f=(m,h)\in\mathcal E,\
                                               \mu_e(m)+i\le h.                \tag{5}
```

One must not simply assume that the span of field derivatives is existential.

Take the affine polynomial witness scheme for $`D_e`$, with output vector g given by the free input. Its points over every k project onto exactly $`D_{e,k}`$. Partition the reduced scheme into smooth integral locally closed strata with étale coordinates. Refine the stratification so that each partial derivative of g of order $`j<N`$ on a stratum lies, at all k-points there, in every $`D_{f,k}`$ required by (5) at $`i=j`$. Indeed at the generic point of a smooth coordinate open of an integral component this holds by (2) in its function field. Choose witnesses for the finitely many memberships there. They are regular on a smaller dense open, giving all the required specializations. Continue on the reduced complement by Noetherian induction, using the new coordinate derivatives there.

For $`i<N`$ span all partial derivatives of orders $`0,\dots,i`$ on these strata at their k-points. These assignments are existential: each span needs at most $`\operatorname{rank}U`$ vectors, the functions are regular and finitely many affine charts suffice. They give (5) for the target cuts. Field differentiation at a point is computed by the chain rule on that same stratum, since an étale coordinate system gives a basis of the differentials. Include the derivative of the scalar coefficients in a linear combination. This gives the first assertion of (5) until the final step.

All these spans are in $`\widetilde D_{e,k}`$. Indeed at a k-point on a stratum take any formal arc whose étale coordinates are the center plus $`u`$ times an arbitrary vector over k. The output is in $`D_{e,k((u))}=\widetilde D_{e,k}\otimes_k k((u))`$. Contracting against k-linear forms and separating monomials in the arbitrary vector shows that every Taylor coefficient lies in $`\widetilde D_{e,k}`$; the field is infinite of characteristic zero. This proves the final step as well, by stability of this space under derivations.

### 3.2. A first extension

For $`0\le h<m`$ put

```math
                V_k^0(m,h)=
                    \sum_{\substack{e\in\mathcal E,\ 0\le i\le N\\
                                             \mu_e(m)+i\le h}}D_{e,k}^i.        \tag{6}
```

At $`h\ge m`$ always use the full space. At each prescribed cut (5) gives inclusion into the target, and the term e itself with $`i=0`$ gives equality. At $`(1,0)`$ only the zero-price tickets can appear, so the rational condition holds.

This satisfies [O, I–IV](intrinsic-all-fields.md). Indeed each price $`\mu_e+i`$ has the nesting and multiple inequalities, and we have (5). Finite spans preserve existentiality. Each directional cost is a minimum of maxima of the available prices and the automatic price m, by testing subsets whose subspaces span the vector. This gives a finite family of functions with translated tails: at a common period, functions of different rates are eventually ordered by their rates, and those of equal rate have a common translation.

For [O, V](intrinsic-all-fields.md), the slow subspace at rate at most $`\lambda<1`$ is exactly

```math
                  \sum_{e=(s,a):\,a/s\le\lambda}\widetilde D_{e,k}.
```

Indeed every summand at the indicated rates lies there, and each displayed space occurs with a delay of N at the same rate. Conversely a strictly higher rate cannot contribute to a lower slope in the finite minima of maxima. Thus slow flags commute with Laurent extension. Over a Laurent field the delay is unnecessary since $`D_e=\widetilde D_e`$; a common multiple of the ticket sizes attains all slopes there. This proves the theorem without power data.

## 4. Prescribing the entire Laurent saturation as well

An additional interpolation fact separates the field and prime issues. Write T for a **saturated family**: take a family satisfying I–V of [O](intrinsic-all-fields.md) except possibly the rational condition, and require $`T_k(m,h)`$ to extend by scalars to $`T_{k((u))}(m,h)`$ at every cut. Equivalently take a projective label list of [T, Theorem B](large-field-jets.md). For the reverse implication in that equivalence one may also argue as follows. For each of the finitely many directional costs r take

```math
               S_r(k)=\{v:v\in T_k(m,r(m))\text{ for every }m\}.
```

This is a finite intersection as there are only finitely many distinct cut relations by [O, §2](intrinsic-all-fields.md). It is existential and saturated, so by [O, (12)](intrinsic-all-fields.md) is generated by finitely many algebraic point labels. Assign these labels the price r. Each rate is attained since each cost of a vector is unchanged when extending it to the Laurent field. Thus [F, §3](frobenius-profiles.md) replaces the cost r by a finite minimum of ordinary ticket costs, duplicating the label. The formula gives exactly T, since every vector belongs to the space of its own cost. Conversely projective lists have these properties by [T](large-field-jets.md) and [O](intrinsic-all-fields.md); in particular their algebraic spans are stable under derivations.

**Saturated interpolation.** Under 1–2 of §2, a given saturated family T occurs as the Laurent saturation of an extension if and only if

```math
                      T_k(s,a)=\widetilde D_{(s,a),k}
                                 \qquad ((s,a)\in\mathcal E) .                 \tag{7}
```

With simultaneous power data require in addition the integral criterion and the two comparisons [U, (5),(6)](all-fields-all-powers.md) for T.

Necessity follows by passage to Laurent fields, since $`\mathbf Q_p`$ is large. For sufficiency start with (6). This is contained in T by (7) and the single-ticket inclusion of §2, including each derivative span by $`D_e^i\subseteq\widetilde D_e`$. At $`h\ge N`$ also add

```math
                                T_k(m,h-N).
```

These extra terms do not affect the observations and put every required slow direction into the profile with bounded loss.

Now use the finite list for T, with algebraic vectors v, prices r and projective point and embedding conditions. For each active embedding into k impose two more conditions before using v at its original price:
* $`v\in D_{(s,a),k}`$ whenever $`r(s)\le a`$ at a listed cut;
* k has a point on a fixed smooth open curve $`X^\circ`$ over $`\mathbf Q`$ with no rational points, but with points over every large field.

For the latter take the smooth projective genus-two curve of [V, §6](specialization-and-differentiation.md) with a rational point at infinity and remove its finitely many rational points. This auxiliary condition is needed only to avoid an unwanted rational zero-price label when no zero-price observation was supplied. It is existential, as are the other gates. Over every large field both conditions hold automatically for active labels by (7) and $`\widetilde D_e=D_e`$.

Take the sum of all the indicated contributions. It still agrees at every observed cut by the first gate. Each new vector added at its original price is algebraic, and whether it is active is a fixed existential test independent of the level. Its contribution is stable under differentiation of its scalar span. The delayed T-spaces are stable as well. Nesting, multiples, finite costs and existentiality follow as in (6), using the fixed finite lists. We have the rational condition by the second gate. This profile equals T over every large field. Everywhere it lies in T and contains the indicated delayed copy; hence its slow spaces equal those of T, proving test V of [O](intrinsic-all-fields.md). Applying [O](intrinsic-all-fields.md) proves the assertion, also in the mixed case since we have exact equality with T at the rational local fields.

### 4.1. A greatest extension of an initial window

If the input gives *all* cuts with $`1\le s\le N`$, the extension with a prescribed compatible T even has a greatest element, under inclusion cut by cut:

```math
             V_k^{\max}(m,h)=D_{(\min(m,N),\,h),k}\cap T_k(m,h).               \tag{8}
```

Use the full space for an automatic cut. Any extension must lie here by nesting and passage to Laurent fields. Conversely the first factor has all the nesting and diagonal inclusions. For multiples crossing N use (2) at order zero with $`m=N`$ in (1): if $`js\ge N`$, then $`\mu_{(s,a)}(N)\le ja`$. If the starting level is already at or above N then nesting in h suffices. Derivation follows from (2) at order one within each level, or is automatic upon reaching a full space. The finite range of the first factor gives finite costs there, constant beyond N; taking the intersection amounts to a maximum of two costs. The intersection has the required rational condition. Over large fields it equals T by (7) and nesting. At every field the costs differ from those in T by at most N since the first factor is full when $`h\ge N`$. Thus [O](intrinsic-all-fields.md) applies, proving (8).

## 5. Filling the prime requirements

We now construct a saturated family T satisfying (7) and [U, (5),(6)](all-fields-all-powers.md) whenever 1–4 hold. Start with

```math
               T^0_k(m,h)=\sum_{\mu_e(m)\le h}\widetilde D_{e,k}
                                      \quad(0\le h<m),                         \tag{9}
```

with full spaces at automatic cuts as usual. This is a saturated family by [O, (12)](intrinsic-all-fields.md) and the single-ticket prices. It gives (7) by (2) applied at order zero over Laurent fields. At every prime its slow spaces are contained in the corresponding $`F_{p,\lambda}`$ by (4). At a prime satisfying (3), it lies in the entire cyclic profile by the argument for (1).

In adding further algebraic labels of ordinary cost r we may impose the **prefix gate**

```math
            v\in\widetilde D_{(s,a),k}
                    \quad\text{at every listed cut with }r(s)\le a .          \tag{10}
```

The embedding into k is understood. This retains (7). The gate is existential and persists in both directions under passage to the Laurent field: embeddings of a number field into that field already land in k. Each added span is stable under derivations, by algebraicity. Thus with the usual projective point conditions the result is still a saturated family, either by the tests in §4 or by applying [O, (12)](intrinsic-all-fields.md) to each gated algebraic span. We next verify that these gates cost nothing at the places where a given label is needed.

### 5.1. Almost all primes

Take a finite set $`S_0`$ containing two, ramification of K, and all exceptions to (3) and [F, (4)](frobenius-profiles.md) including surjectivity. Outside it the cyclic slow spaces agree with $`F_{p,\lambda}`$: for a finite flag of algebraic spaces with costs at a fixed prime the weighted lattice formula gives exactly these slopes, as in [F, §1](frobenius-profiles.md). In detail, choose bases adapted to the flag of costs at each m, from finitely many possibilities; their changes of lattice have bounded denominators independent of m. Over $`\mathbf Q_p`$ taking the largest active cost in an adapted basis therefore computes the required growth exponent up to a bounded additive error. Equivalently bases adapted integrally to each nested sequence of saturated submodules give the same assertion, using the finite range.

Use the arithmetic labels of [F, §4](frobenius-profiles.md) for **all** subgroups of $`\operatorname{Gal}(K/\mathbf Q)`$, with the prescribed equivariant profile. In particular for any unramified prime their unrestricted embeddings give exactly $`W_p`$. Impose (10), and require also a point on a fixed smooth projective geometrically integral curve with no $`\mathbf Q_p`$-point at any $`p\in S_0`$, for example

```math
                          X^3+dY^3+d^2 Z^3=0,
                           \qquad d=\prod_{p\in S_0}p .
```

At such p the orders of the nonzero terms are distinct modulo three. At all but finitely many primes the curve has points by smooth good reduction and the Hasse bound, or by [N, §5](finite-field-prescriptions.md). At $`q\notin S_0`$, (10) is automatic for every active label by (3). Therefore the total still lies in the exact profile outside $`S_0`$ and attains it outside a finite $`S\supseteq S_0`$. At primes in S the slow spaces so far are contained in the prescribed ones.

### 5.2. The finitely many remaining primes

At $`p\in S`$ choose algebraic bases adapted to the flag $`F_{p,\lambda}`$ at rates $`\lambda<1`$, assigning each new vector v its first rate. Algebraicity and finiteness, including rationality and attainment of the breakpoints of this flag as a function of $`\lambda`$, are part of the integral criterion [F, §1](frobenius-profiles.md) and its local input. By [F, (5),(7)](frobenius-profiles.md) and the use of **all** subgroups in §5.1, v is a linear combination of the unrestricted arithmetic labels embedded at p of rates at most $`\lambda`$. Here we use the labels before the curve and gate restrictions. Choose the coefficients algebraic by linear algebra. Take a number field $`E\subseteq\mathbf Q_p`$ containing all entries of v, the embedded fields and the coefficients in this expression.

Enlarge E inside $`\mathbf Q_p`$ to a finite extension $`E'`$ such that $`E'`$ has no embedding into $`\mathbf Q_q`$ at any other q in S, and every embedding at p restricts to the given inclusion of E. This is the elementary separation used in [N, §6](finite-field-prescriptions.md). For clarity, a quadratic split simply modulo p and Eisenstein at q excludes that q by adjoining a root at p. For another embedding of E at p pick an element x integral under the first embedding and of negative order under the other (the two places differ, or continuity and density of the rationals would give identical embeddings). Adjoin the root at p of $`T^\ell=1+p x^\ell`$ with $`\ell=2`$ for odd p and 3 for $`p=2`$. Hensel gives that root; at the undesired embedding the valuation is $`1+\ell v_p(x)`$, not divisible by $`\ell`$. Take a compositum of finitely many such fields.

For this vector add a label on $`E'`$ with the single ticket $`(b,b\lambda)`$, where b clears the rate denominators and is divisible by all the sizes in the arithmetic lists. If $`\lambda>0`$, also make $`b\lambda\ge N`$. Impose (10), without the auxiliary curve of §5.1.

At p the inclusion is active. For positive rate the automatic unit price is optimal up to N and (10) asks nothing. At rate zero (10) holds by the **lower** inclusion in (4). No other prime in S receives this term. At $`q\notin S`$, each embedding transports the auxiliary linear expression into the unrestricted arithmetic labels of §5.1 at q. Every term in it of rate at most $`\lambda`$ has price at most $`b\lambda`$ at b, by divisibility of b. Thus v there is already admitted at $`(b,b\lambda)`$, hence at every price supplied by the single ticket by (1). This argument uses equality of field subspaces, so needs no exclusion of new primes to avoid denominators in the expression.

We have obtained (7), equality with the exact good-prime profile outside S, and the right slow flags at every prime. These give the two comparisons of [U](all-fields-all-powers.md). Section 4 proves the mixed converse.

## 6. Three consequences

### 6.1. The first relation space can be any existential subspace

Let $`k\mapsto D_k\subseteq U_k`$ be existential, with $`D_{\mathbf Q}=0`$. Then a single H with $`B(H)=A`$ realizes

```math
                             V_k(m,0)=D_k\qquad(m\ge1)
```

over all characteristic-zero fields. In fact it suffices to prescribe $`e=(1,0)`$; multiples and truncation make all these subspaces identical. The only test (2) is tautological. In particular the phenomenon is not restricted to subspaces spanned by algebraic vectors.

For fixed admissible powers the one additional requirement is exactly

```math
                              D_{\mathbf Q_p}=F_{p,0}\quad\text{at all p}.
```

Indeed this is (4), and (3) then follows automatically because the cyclic profile attains all its rates and has the required slow spaces at good primes. In particular one may prescribe $`B(H/H^n)=0`$ for every n if and only if $`D_{\mathbf Q_p}=U_{\mathbf Q_p}`$ at every prime. Here the zero diagrams meet [F](frobenius-profiles.md) for arbitrary A with the full cyclic profile, and arbitrary powers are recovered from prime powers by the Chinese remainder calculation of [A, §1](global-power-diagrams.md).

For example let X be any finite type variety over $`\mathbf Q`$ without rational points, and take $`A=\mathbf Z`$. There is a single integral table for which the first exterior quotient is zero exactly over the fields where X has a point, and one-dimensional otherwise: use the full D when X has a point and zero otherwise. Affine open covers make this an existential rule. The extra zero-power condition is exactly local solubility of X at every finite place. No real condition is needed for that conclusion. This is a realization statement, not an algorithm for deciding rational solubility.

### 6.2. Arbitrarily many unrelated observations in rank one

Take any positive N and the cuts

```math
                              (2j,j),\qquad N<j\le2N.
```

Between **distinct** cuts the implication in (2) never applies, since

```math
                 \mu_{(2j,j)}(2l)=l+\min_{q\ge0}|l-qj|
```

and no one of these indices divides another. Even at the same cut only order zero occurs. Thus arbitrary N existential subspace rules, with no rational restrictions, can be interpolated at once. If at every finite rational local field all the rules give the full space, the powers can again be taken zero. In rank one one can independently choose N polynomial solubility conditions, each activating the full space. The dimension of the common free marking is only one, not N.

### 6.3. The precise order at a rational slope

More generally choose coprime integers $`0<c<d`$, and a finite list of positive j. On cuts $`(dj,cj)`$, condition (2) says exactly that the subspaces increase along divisibility of the indices. Indeed the lower bound $`\mu_{(dj,cj)}(dl)\ge cl`$ is an equality exactly at multiples of j: a surplus of positive-price tickets or a positive number of unit tickets gives strict inequality. There is no differential condition beyond order zero. Hence, in the absence of prescribed powers, every such finite divisibility diagram of existential subspaces is realized.

**Dependencies.** [O](intrinsic-all-fields.md) for the intrinsic theorem and saturation of an existential subspace, [T](large-field-jets.md) for large fields and projective labels, [F](frobenius-profiles.md) for the cyclic profile, [U](all-fields-all-powers.md) for the mixed comparison, [N](finite-field-prescriptions.md) for the prime separation argument, and [V](specialization-and-differentiation.md) for the auxiliary curve.
