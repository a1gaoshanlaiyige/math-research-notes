# Prescribing finitely many fields without prescribing the other large fields

*Research manuscript.*

> **导读**　给出任意有限批的域，有的可以是数域或有限生成函数域，有的可以是任意大域。我们只知道这些域上要什么，不指定其余域的答案。下面把存在同一张整交换子表的条件直接写在给定数据上。域之间不必存在嵌入；代数常数的嵌入若保留所有光滑射影簇的有点性，就已足以传递信息。若还指定全部有限幂商，还有一条下界：代数常数的绝对 Galois 群由一个元素拓扑生成，且所有相关射影簇都有点时，Frobenius 数据会强迫每一阶的精确答案。其他域一般只有上界。

## 1. The finite prescription problem

As in [U](all-fields-all-powers.md) and [V](specialization-and-differentiation.md), the object to realize is a finitely generated torsion-free group H of nilpotency class two. Write $`A=B(H)`$ for its second integral homology modulo commuting pairs and $`U=A/A_{\rm tors}`$. For a characteristic-zero field L denote by $`V_L(m,h)`$ the subspace in $`U_L`$ of v for which $`t^h v`$ vanishes in the marked exterior commuting quotient over $`L[t]/t^m`$. The quotient is the kernel of the commutator on the exterior square over this ring, modulo its decomposable elements; see [U, §1](all-fields-all-powers.md). We prescribe:

* the finitely generated abelian group A;
* the subspaces for all $`m,h\in\mathbf N=\{0,1,\ldots\}`$ on two **finite** lists $`\mathscr K,\mathscr L`$. The fields in $`\mathscr K`$ are finitely generated over $`\mathbf Q`$, those in $`\mathscr L`$ are large, in the density sense of [T, §1](large-field-jets.md). Include $`\mathbf Q`$ in $`\mathscr K`$ for now; §8 allows omission;
* optionally, all the marked power diagrams $`C_{p,m}=B(H/H^{p^{m+[p=2]}})`$ with the maps of [U](all-fields-all-powers.md), meeting the integral criterion [F, §1](frobenius-profiles.md).

The two lists form $`\mathscr D=\mathscr K\cup\mathscr L`$. No data at the other fields are supplied or quantified over in the tests below, apart from the slow spaces at rational primes when the power diagrams are prescribed.

### 1.1. Individual rules

Each profile satisfies the cost rules of [V, (a)](specialization-and-differentiation.md): finite subspace range, decreasing in m and increasing in h, full for $`h\ge m`$, with

```math
      V_L(m,h)\subseteq V_L(m+1,h+1),\qquad
      V_L(m,h)\subseteq V_L(jm,jh)\quad(j\ge1).
```

For each nonzero vector the first h containing it at m, its cost $`r(m)`$, satisfies $`r(m+b)=r(m)+a`$ for all large m, with integers $`0\le a\le b,\ b\ge1`$. Its rate is $`\delta=a/b`$. Require $`V_{\mathbf Q}(1,0)=0`$.

Write $`E_L`$ for the field of elements of L algebraic over $`\mathbf Q`$. Denote by

```math
                 P_L(m,h)\subseteq U_{E_L}
```

the smallest subspace over $`E_L`$ whose scalar extension contains $`V_L(m,h)`$. Equivalently, take the annihilator of all $`E_L`$-linear forms vanishing on that space. Let $`P_L^{\le\lambda}`$ be the slow flag for these P's: the space of vectors of cost rate at most $`\lambda`$, including zero.

* On $`\mathscr L`$ require each $`V_L(m,h)`$ to be the scalar extension of $`P_L(m,h)`$, and every rate to be attained: $`r(s)=s\delta`$ for some positive s.
* On $`\mathscr K`$ impose (4),(5) of [V](specialization-and-differentiation.md): all derivations take $`V_L(m,h)`$ into $`V_L(m,h+1)`$, and on one dense open of a model of L prescribed basis vectors of each subspace specialize into the corresponding subspaces at **all** points over all fields of $`\mathscr K`$. There is no rate-attainment requirement here.

### 1.2. Transport by points

For any two of our fields let

```math
                       L\rightsquigarrow_\sigma M
```

mean that $`\sigma:E_L\hookrightarrow E_M`$ is an embedding with this property: for every number field $`E\subset E_L`$ and smooth projective geometrically integral variety Y over E,

```math
                  Y(L)\ne\varnothing\quad\Longrightarrow\quad
                                     Y^\sigma(M)\ne\varnothing .               \tag{1}
```

We use the included copy of E on the left and the given embedding on the right. No embedding of all of L is assumed. For each such arrow on $`\mathscr D`$ require

```math
 \begin{array}{ll}
     \sigma P_L(m,h)\subseteq P_M(m,h) \ \text{for every }m,h,
                                                  & M\in\mathscr L,\\
     \sigma P_L^{\le\lambda}\subseteq P_M^{\le\lambda}
                   \ \text{for every rational }0\le\lambda<1,
                                                  & M\in\mathscr K .
 \end{array}                                                                  \tag{2}
```

Inclusions after an embedding refer to linear span in the larger coefficient field. For source $`L\in\mathscr K`$, (1) is equivalent to the single point test $`X_L^\sigma(M)\ne\varnothing`$ on a smooth projective geometrically integral model of $`L/E_L`$; see §2.

If power data are prescribed, take the additional **slow** tests at each p. Write $`P_p^{\le\lambda}`$ for the descent to $`E_{\mathbf Q_p}`$ of $`F_{p,\lambda}`$ from [U, §1](all-fields-all-powers.md), the slow space of the local projected marking kernels. It exists by the integral criterion. Require

```math
 \begin{split}
    \sigma P_L^{\le\lambda}&\subseteq P_p^{\le\lambda}
                     &&(L\rightsquigarrow_\sigma\mathbf Q_p),\\
    \sigma P_p^{\le\lambda}&\subseteq P_L^{\le\lambda}
                     &&(\mathbf Q_p\rightsquigarrow_\sigma L)
 \end{split}                                                                  \tag{3}
```

for all $`L\in\mathscr D`$ and all such $`\lambda`$. In particular if $`\mathbf Q_p`$ itself is listed, its slow profile must agree. The same notation for a field in both roles does not identify the prescribed exact large profile with a mixed lattice at a bad prime.

### 1.3. The generic prime bound and when it is forced

This test is used only with power data. Let $`K/\mathbf Q`$ be the finite Galois profile field of [F](frobenius-profiles.md), with spaces $`W_C(m,h)`$ for cyclic subgroups C. Regard all algebraic data in $`\overline{\mathbf Q}`$, choosing an embedding of each $`E_L`$. Put

```math
       D(L)=\operatorname{Gal}(\overline{\mathbf Q}/E_L),\qquad
       \mathcal W_L(m,h)=
             \bigcap_{g\in D(L)}
                         W_{\langle g|_K\rangle}(m,h)_{\overline{\mathbf Q}} .
```

The following conditions do not depend on the chosen embeddings, by equivariance. Require at every cut

```math
                     P_L(m,h)_{\overline{\mathbf Q}}\subseteq
                                            \mathcal W_L(m,h).                 \tag{4}
```

Require **equality** when both of the following hold:

1. $`D(L)`$ is procyclic;
2. every smooth projective geometrically integral variety over every number field $`E\subseteq E_L`$ has a point over L via that inclusion.

The second property is equivalent to testing just varieties over $`\mathbf Q`$, by §2. The first concerns the entire closed group, not merely its image on K.

**Theorem.** The individual rules and (2)–(4), with the indicated equality clause, are necessary and sufficient for realization by one H. Without power data omit (3),(4). With power data the minimum torsion Smith multiplicities of [F](frobenius-profiles.md) and every allowed enlargement are unchanged; without them one can take $`H'=Z(H)`$.

This eliminates the unknown collection of large-field answers from [V](specialization-and-differentiation.md). It is not a finite-time decision algorithm for arbitrary fields. In particular the point implications, the density tests and the requirement at every p are mathematical criteria.

## 2. Preliminaries on constants, models and finite separation

**Algebraic spans.** The family P inherits the order and two diagonal inclusions. It has finite range. Choose finite bases of all V spaces. Each P-cut is the sum of the algebraic hulls of the chosen vectors present at that cut. Thus the directional costs in P are finite minima of maxima of finitely many individual V-costs. Each has an eventual translation: pass to a common period and compare the finitely many affine tails on each residue class, noting that the slope is independent of the residue class. A single common period works for all costs.

The V-slow space of rate at most $`\lambda`$ descends to $`E_L`$. For a listed large field this follows from the algebraic bases, since the slow space is the sum of the finitely many profile spaces it contains. Indeed for any vector of this rate some one space recurs infinitely often at its first cost, and that entire space has rate at most $`\lambda`$. For a finitely generated field, differentiation increases the cost by at most one, so this slow space is stable under all derivations. In a reduced echelon basis the derivative of each basis vector is in the space and zero in every pivot position; it is zero. The common kernel of the derivations is $`E_L`$. In either case the descended slow space is precisely $`P_L^{\le\lambda}`$. For one inclusion use the recurring spaces just noted. For the reverse, a P-vector of rate at most $`\lambda`$ lies along a subsequence in the hull of one recurring V-space of that rate, hence belongs to the descended slow space.

**Models and points.** When L is finitely generated, a smooth projective model $`X_L/E_L`$ exists by compactification and resolution as in [T, §3](large-field-jets.md). It is geometrically integral since $`E_L`$ is relatively algebraically closed in L. If (1) holds use the generic point of $`X_L`$. Conversely a witness over L gives a rational map from $`X_L`$ to the base change of Y to $`E_L`$. If $`X_L^\sigma(M)\ne\varnothing`$, then over $`M((u))`$ the points are dense by largeness, so one avoids the indeterminacy set. The resulting point of Y specializes to M by properness. This proves the promised single-model test. It does not require that the rational map be defined at the original M-point.

For the equivalence in §1.3 use restriction of scalars from E to $`\mathbf Q`$. For clarity, a smooth projective geometrically integral Y over E has a smooth projective geometrically integral restriction of scalars. Over a finite Galois splitting field take the product of all conjugates and its Segre embedding from conjugate embeddings of Y. Permuting tensor factors with the semilinear coefficient actions gives descent on the ambient vector space and on each homogeneous piece of the ideal, by finite Galois descent. This constructs the projective variety; after scalar extension to L a point projects in particular to a point of the conjugate indexed by any specified embedding $`E\hookrightarrow L`$. Thus a failure of property 2 in §1.3 gives a smooth projective geometrically integral variety over $`\mathbf Q`$ without an L-point.

**Finite separation lemma.** Fix a source L, a number field $`E\subseteq E_L`$, finitely many target fields M and, at each target, a set of allowed embeddings $`E\hookrightarrow M`$. Suppose every arrow (1) restricts to an allowed embedding. Then there exist a number field $`E\subseteq E'\subseteq E_L`$ and a smooth projective geometrically integral Y over $`E'`$ with an L-point such that for each target M

```math
      \tau:E'\hookrightarrow M,\quad Y^\tau(M)\ne\varnothing
                \quad\Longrightarrow\quad \tau|_E\text{ is allowed}.             \tag{5}
```

Indeed $`E_L`$ is a countable algebraic extension, and up to presentation there are countably many implication tests in (1). Exhaust it by number fields and test successively more of the varieties having L-points, enlarging the fields to include their coefficients. If a forbidden restriction at a target survives at every finite stage, the finitely branching tree of surviving embeddings has an infinite branch. It gives an arrow violating the assumption. Thus a finite stage excludes all forbidden restrictions at all the finite targets. Take the product of its tested varieties over the final field, with a point for an empty product. Each factor has an L-point; the product has precisely the required exclusion. We may add any finite number of specified elements of $`E_L`$ to $`E'`$ and base change this product.

## 3. Necessity of the transfer and prime tests

By [T](large-field-jets.md) a genuine table has one finite list of projective labels as in [V, (1),(2)](specialization-and-differentiation.md). Write $`T_L`$ for these saturated profiles descended to $`E_L`$. Thus $`P_L\subseteq T_L`$, with equality on large fields, and the slow spaces agree everywhere by [T, Theorem A](large-field-jets.md) and §2. Each arrow (1) transports each active label to one of the same cost. This proves (2) and, by [U, (6)](all-fields-all-powers.md), also (3). The individual rules follow from [V](specialization-and-differentiation.md) and [T](large-field-jets.md).

Assume power data are given. On any finite Galois field containing the label fields and K, the following identity holds for every g in its Galois group:

```math
       W_{\langle g|_K\rangle}(m,h)
          =\operatorname{span}\{\sigma(v):
               g\sigma=\sigma,\quad\mu(m)\le h\}\qquad(h<m),                   \tag{6}
```

with both sides extended to that field. Here each v is the vector of a projective label, $`\sigma`$ runs over embeddings of its number field, and the point condition has been **dropped**. Indeed away from finitely many primes every degree-one place of each label field gives a point, by good reduction, Lang–Weil and smooth lifting as in [U, §5](all-fields-all-powers.md). Thus at those primes the large profile on $`\mathbf Q_p`$ uses precisely the embeddings fixed by Frobenius. All flags are from finite lists of algebraic vectors. The integral comparison [U, (5)](all-fields-all-powers.md) then gives the label presentation of the good-prime lattices, excluding minors as in [F, §2](frobenius-profiles.md). Identity (6) follows by uniqueness of the cyclic profile [F, §5](frobenius-profiles.md), or by its common-extension formulation.

For any $`g\in D(L)`$ all label embeddings into $`E_L`$ are fixed by g. This proves (4). When $`D(L)`$ is procyclic, take a topological generator. Its fixed embeddings land in $`E_L`$, and property 2 of §1.3 supplies every point needed for those labels. The generator's cyclic space is exactly the intersection defining $`\mathcal W_L`$, by reversal of subgroup inclusion. A finitely generated L cannot have property 2: for example use the projective curve in §5 below, or choose a high-genus diagonal curve obstructed at a completely split place of $`E_L`$. Thus the equality clause applies to a large listed field, where $`P_L=T_L`$, proving necessity.

## 4. Labels supplied by the observed fields

For sufficiency we construct **one** finite projective list, to which [V](specialization-and-differentiation.md) can be applied. Its saturated answer T must give $`P_L`$ exactly for $`L\in\mathscr L`$, must contain $`P_L`$ with unchanged slow spaces for $`L\in\mathscr K`$, and in the mixed version must satisfy [U, (5),(6)](all-fields-all-powers.md). These requirements suffice by [V](specialization-and-differentiation.md) and §2.

For each listed source L choose $`E_L`$-bases of each space $`P_L(m,h)`$ in its finite range, and let E be a number field in $`E_L`$ containing all their coordinates. Call an embedding of E at a listed target M allowed if it sends all the P-spaces into the prescribed spaces in (2), meaning exact spaces at large targets and slow spaces at finitely generated targets. The slow spaces are spanned by subsets of the chosen vectors as in §2. Thus we can test this on the chosen vectors. By (2), the finite separation lemma will supply labels with exactly the required upper bounds, once their costs are chosen. Before using it, we give a finite preliminary choice for E in the mixed version.

**Preliminary fields and good primes.** In the mixed version choose a finite Galois extension N of $`\mathbf Q`$ containing K and the coordinates of the above bases in the chosen copies of $`E_L`$. Enlarge each preliminary E to $`N\cap E_L`$. The image of $`D(L)`$ on N is exactly $`\operatorname{Gal}(N/E)`$, by Galois correspondence. Therefore by (4), whenever an embedding $`\tau:E\to N`$ is fixed pointwise on its image by $`g\in\operatorname{Gal}(N/\mathbf Q)`$,

```math
             \tau P_L(m,h)\subseteq W_{\langle g|_K\rangle}(m,h)_N              \tag{7}
```

on the chosen basis vectors. Indeed extend $`\tau`$ to an automorphism of N and conjugate g back. Use the inclusion only on the bases over the finite extension E, not on an embedding of all of $`E_L`$.

Choose a finite set $`S_0`$ containing 2, 3, ramification of N and all exceptions to the good-prime requirement of [F, (4)](frobenius-profiles.md) and its surjectivity. Outside $`S_0`$ require the target saturated answer at $`\mathbf Q_q`$ to lie in the descended cyclic profile there. Equation (7) gives precisely this upper bound on the source vectors for every embedding of E into $`\mathbf Q_q`$, since the assigned place has cyclic decomposition group generated by Frobenius. Any extension of E used subsequently can only restrict the possible embeddings. In particular no further ramification exclusion for those later fields is needed for this bound.

At the primes p in $`S_0`$ add $`\mathbf Q_p`$ as a target to the finite separation lemma, imposing the slow upper bound from (3). This is allowed by the first inclusion of (3). Now choose $`E'`$ and Y in (5) for each source, retaining the preliminary E. Without power data use just the listed targets.

**Prices.** For each chosen nonzero basis vector v use its cost r in $`P_L`$, with slope $`\delta`$, and the ordinary one- and two-ticket lists of [F, §3](frobenius-profiles.md), **also when the slope is not attained**. To be precise, choose a period b with $`r(m+b)=r(m)+a`$ for $`m\ge M_0\ge1`$, $`a=b\delta`$. Enlarge b by a common multiple so it is an attaining level for every cost in the finitely many listed large profiles and in every cyclic profile of K when present. Such costs form a finite family and every multiple of an attaining level still attains by the multiple inequality and the slope lower bound. Use

```math
   \begin{array}{ll}
       (s,r(s)),                              &1\le s<M_0,\\
       (s,r(s)),\ (b,a),                      &M_0\le s<M_0+b .
   \end{array}                                                                  \tag{8}
```

Each row is one label with its own s, field $`E'`$, variety Y, vector v and the indicated optional tickets, in addition to the automatic ticket.

At the source all these labels are active, and their minimum cost is at most r. For any list using the s-ticket at least once its price is at least r at the desired level, by [V, §5.2](specialization-and-differentiation.md). The new option of using only the b-ticket is harmless at each **exact** target: there the vector has rate at most $`\delta`$, by containment at every cut, so already costs at most $`a=b\delta`$ at b by attainment. Hence at any multiple of b that extra option stays in the target spaces, and likewise after paying any deficit or discarding surplus. This applies also to (7). At **slow** targets only the rate matters, and every price in (8) has rate at least $`\delta`$ since $`r(s)\ge s\delta`$. This proves all required upper bounds.

Consequently the resulting list already has the desired containments and equalities at all listed fields. In the absence of power data the proof is complete. In their presence it remains to fill the generic prime profiles and the missing slow spaces at exceptional primes, without exceeding any bound that we have just proved.

## 5. Generic prime labels with controlled support

We need a smooth projective geometrically integral variety Z over $`\mathbf Q`$ with **no points** on the following finite collection of fields:

* the listed fields failing property 2 of §1.3;
* the finitely generated fields, and the $`\mathbf Q_p`$ for $`p\in S_0`$.

Take a product. For fields failing property 2 use §2. For the second requirement one can take a single projective diagonal curve

```math
                        X^n+dY^n+d^2 Z_1^n=0
```

where d is a squarefree positive multiple of the primes in $`S_0`$ and of a prime split completely in all the number fields $`E_L`$ for $`L\in\mathscr K`$. Such a split prime exists by Chebotarev on their common normal closure. Take $`n>2`$ so large that the genus exceeds all the one-variable genera in [V, §3](specialization-and-differentiation.md). At every prime dividing d the nonzero terms have distinct orders modulo n, excluding a local point. Hence no such number field has a point. A point over a listed finitely generated field would be constant by the same Riemann–Hurwitz argument as in [V, §3](specialization-and-differentiation.md). This also proves the assertion about property 2 used in §3 above. The diagonal plane curve is smooth in characteristic zero and geometrically integral, since two positive degree plane components would meet.

Enlarge N to a finite Galois field $`N'`$ such that the image of every **nonprocyclic** $`D(L)`$ from the finite lists is noncyclic on $`N'`$. This is possible: if every finite image were cyclic, the nonempty clopen sets of elements generating the respective images would have the finite intersection property by taking common refinements. A common element by compactness would be a topological generator.

Pull the cyclic profile of K to $`G'=\operatorname{Gal}(N'/\mathbf Q)`$ by restriction. For every cyclic subgroup C of $`G'`$ use the construction of [F, §§3–4](frobenius-profiles.md) on its fixed field $`(N')^C`$, using Z after base change for **each** label. Specifically, choose bases over the fixed field of the finitely many C-spaces by echelon descent and compile their costs by (8) with attained slopes. Use **only cyclic** subgroups in this construction. When the point condition on Z is dropped, these labels give exactly the indicated profile on every cyclic subgroup: one inclusion follows by equivariance and reversal of subgroup inclusion, the other by the labels for the subgroup itself. This is precisely the cyclic part of [F, §4](frobenius-profiles.md).

At a listed field failing property 2 these labels are inactive. When $`D(L)`$ has noncyclic image, no embedding of a cyclic fixed field into $`E_L`$ is possible: its existence would put that image in a conjugate cyclic subgroup. In the remaining case the equality clause of §1.3 puts every contribution within $`P_L`$ itself. This explains why the equality clause is stated for the full group: passing to a larger auxiliary field can remove spurious lower bounds.

For $`p\in S_0`$ the new terms are inactive. At $`q\notin S_0`$ their upper bound is still the descended cyclic profile on K. Indeed fix a place on $`N'`$ above q. An active embedding of a cyclic fixed field corresponds to a conjugate of that subgroup containing the decomposition group at this place. Its restriction to K therefore contains the cyclic decomposition group there. Reversal of inclusion gives the upper bound, even if $`N'`$ ramifies at q. Outside a finite set $`S\supseteq S_0`$ including this extra ramification, Z has a $`\mathbf Q_q`$-point by Lang–Weil and smooth lifting. Thus there the new terms give the full canonical cyclic profile. By [F, (4)](frobenius-profiles.md) this yields [U, (5)](all-fields-all-powers.md) and the required slow equality at all those primes. Increasing S finitely to retain all the standard good-prime rank and slope identifications does no harm.

## 6. Exceptional primes

Fix $`p\in S`$, including the newly exceptional primes. We supply precisely the remaining slow directions $`P_p^{\le\lambda}`$. Choose bases adapted to this finite algebraic flag, with each new vector v assigned its first rate $`\lambda<1`$. These are finitely many rational rates by the local dilation in [F](frobenius-profiles.md) and [M](marked-integral-diagrams.md).

We require an auxiliary expression for each such v. Use the **full** arithmetic label list of [F, §4](frobenius-profiles.md) on K, including all subgroup fixed fields, with no varieties. This is just a source of linear expressions, not the list in §5. By [F, (5),(7)](frobenius-profiles.md) the image of v lies in the span of those arithmetic labels which admit embeddings into $`\mathbf Q_p`$ and have rate at most $`\lambda`$. Indeed their spans after extension to the completion of K give the full intersection over elements of the decomposition group, including when it is not cyclic. Solve the linear equations over $`E_{\mathbf Q_p}`$ by row reduction. Choose a number field $`E\subseteq E_{\mathbf Q_p}`$ containing all chosen vector coordinates, embedded arithmetic label fields and expression coefficients.

Apply the finite separation lemma with source $`\mathbf Q_p`$, targets the listed fields and all $`\mathbf Q_r,\ r\in S`$. At listed targets impose the slow bounds from the second inclusion of (3) on each v. At r different from p forbid every embedding, and at p require the inclusion of E itself. These conditions on restrictions are legitimate:

* There is no embedding $`E_{\mathbf Q_p}\to E_{\mathbf Q_r}`$ for $`r\ne p`$: a monic quadratic reducing to $`T(T-1)`$ at p and Eisenstein at r has a root in the first and none in the second.
* Every self-embedding of $`E_{\mathbf Q_p}`$ is the identity. For an element x of this field, integrality at p is equivalent to existence of an $`\ell`$-th root there of $`1+p x^\ell`$, where $`\ell=2`$ for p odd and 3 for p even. Hensel lifting and the negative-order test prove this equivalence, the lifted root being algebraic. Thus an embedding preserves all congruences to rationals and fixes each element by density.

Take $`E'`$ and Y from (5), so that in particular the identity choice at p remains active. For each v take the single optional ticket of size b and price $`b\lambda`$, with b a common positive multiple clearing the rate denominators, divisible by all sizes in the arithmetic label list, and attaining all listed large-field rates. The automatic ticket is as usual.

The designated p gains exactly the required slow contributions; the other primes in S gain none. At listed small fields the slow bound suffices. At listed large fields each transported vector already costs at most $`b\lambda`$ at b by attainment and the slow bound, so the new terms respect **all** the cuts there.

Finally let $`q\notin S`$. Any active embedding of $`E'`$ transports the auxiliary expression for v to an expression in the arithmetic labels at q. These give exactly the canonical cyclic spaces at q. Each term of rate $`\delta\le\lambda`$ costs at most $`b\delta`$ at b since b is divisible by the ticket sizes. So the transported vector again contributes within the exact target at every cut. This argument needs no new prime exclusions: it concerns exact field subspaces, not a chosen lattice of expression coefficients.

Together the resulting projective labels meet every requirement at the start of §4. Applying [V](specialization-and-differentiation.md) completes the proof of the theorem.

## 7. Two distinctions

**A deleted point still matters for slopes.** Take just two finitely generated fields $`\mathbf Q`$ and $`L=\mathbf Q(X)`$, with X a smooth projective geometrically integral curve of genus at least two. Do not prescribe mixed data. Take $`A=\mathbf Z`$; at every cut $`h<m`$ prescribe zero relations over $`\mathbf Q`$ and the full relation space over L. The specialization test [V, (5)](specialization-and-differentiation.md) causes no problem: remove the finitely many rational points of X by Faltings. The other individual tests hold as well. But the rates are one over $`\mathbf Q`$ and zero over L, so (2) says these data are realizable **if and only if** $`X(\mathbf Q)`$ is empty. Indeed it is precisely an arrow $`L\rightsquigarrow\mathbf Q`$ that is forbidden, and §2 identifies it with a point on the proper model. In particular, deleting a point can remove a specialization obstruction at a finite cut without removing its limiting effect.

**Even the same rate can fail the equality clause.** Take $`A=\mathbf Z`$ and the mixed quotients

```math
              \mathbf Z_p/p^{\lceil m/2\rceil}\mathbf Z_p
```

at every prime, with the quotient markings and reductions. These meet [F](frobenius-profiles.md) with the trivial Galois field and cost $`\lceil m/2\rceil`$, from the ticket $`(2,1)`$. On both $`\mathbf Q`$ and $`\overline{\mathbf Q}`$ prescribe the cost of the ticket $`(4,2)`$, always retaining the automatic ticket. This costs two rather than one at level two, has the same rate $`1/2`$, and satisfies the upper bound (4). Thus (2),(3), all individual tests and the upper bound (4) hold. Yet $`\overline{\mathbf Q}`$ is a field of forced equality, and the answers cannot occur.

In contrast replace $`\overline{\mathbf Q}`$ by $`\mathbf Q((u))`$, keeping the rational prescription unchanged. The same data now occur. Both fields have $`\mathbf Q`$ as field of algebraic constants; they have the same points in the sense of (1) by proper specialization. There is no embedding of $`E_{\mathbf Q_p}`$ in $`\mathbf Q`$, and the other slow bounds are automatic. Neither field forces equality. Thus the distinction is between exact costs, not their rates or the abstract group A.

## 8. Omitting the rational field

If no rational profile is requested, run the tests just on the supplied lists with the following replacement for the rational level-one condition:

> For every $`L\in\mathscr K`$ having a model over $`\mathbf Q`$ with Zariski-dense rational points, require $`V_L(1,0)=0`$.

Here and in the specialization test a model over $`\mathbf Q`$ has function field L; one can use any smooth integral model since the density property is birational. Necessity follows from [V, (5)](specialization-and-differentiation.md) on adding the actual rational answer.

For sufficiency first construct the saturated list T as in §§4–6. If some L as in the replacement exists, $`E_L=\mathbf Q`$, and the specialization rule of [V](specialization-and-differentiation.md) from L to itself and to every other listed finitely generated M already forces

```math
                   P_L(m,h)\otimes_{\mathbf Q} M\subseteq V_M(m,h).
```

Indeed the rational points in the permitted open are dense, and the span over $`\mathbf Q`$ of the corresponding basis evaluations is the full rational hull, by testing rational linear forms. In particular $`V_L`$ itself descends to this hull. Set $`V_{\mathbf Q}=P_L`$, the same for all such L by mutual inclusion. Since every projective label active over L is active over $`\mathbf Q`$ by specialization at a rational point of the model away from the indeterminacies, $`T_L=T_{\mathbf Q}`$ in constant coordinates. Thus this rational choice has the required containment and slope equality with T. The new specialization rules hold in both directions: from $`\mathbf Q`$ by the displayed inclusion, and to $`\mathbf Q`$ by the common descent in the dense cases and by deleting the closure of rational points otherwise.

If there is no such L, take the cost of a rational vector v to be

```math
            r^*_v(m)=\min(m,r_{T_{\mathbf Q},v}(m)+D_0)
```

for nonzero v and a fixed sufficiently large $`D_0\ge1`$. Below m this means the profile of T shifted by $`D_0`$ in h, with zero space before that shift. These costs have the individual properties: the translation follows by the affine tails, and the multiple inequality uses $`D_0\le jD_0`$. The slopes are unchanged, and the first rational relation space is zero. The shift suffices for every listed small target at once: $`T_{\mathbf Q}`$ extends into $`T_M`$, and the costs of $`V_M`$ exceed the corresponding costs in $`T_M`$ by a bounded amount, by their equal rates and finitely many translated tails. No new specialization into $`\mathbf Q`$ is required after deleting the proper closures of the rational point sets. In either case [V](specialization-and-differentiation.md) now applies to the enlarged list, proving the replacement rule.

**Dependencies.** [V](specialization-and-differentiation.md) for specialization and differentiation with prescribed large profiles; [U](all-fields-all-powers.md) for the simultaneous chart theorem; [T](large-field-jets.md) for Laurent comparison; [F](frobenius-profiles.md) for the canonical cyclic profile and ticket calculations; [M](marked-integral-diagrams.md) for the local dilation. No assertion about computing a transcendence basis or point sets from a black-box field is intended.
