# Entire rational rays of commuting jets and projective inner approximation

*Research manuscript.*

> **导读**　给出一条斜线上的全部观测，甚至同时给出若干条，再加任意有限个散点。单条正斜率线上，不指定混合数据时，答案恰好是按整除递增、全域共用一个最终周期的存在性子空间序列。多条线上还会出现跨线导数和低斜率方向的强制进入。若要求保留每个素数的全部幂商，关键是把一般存在性检验从内部换成射影检验：在任何域上绝不多放一个点，在每个有理局部域上则一位不丢。第 3 节给出独立证明。

## 1. Starting with one line

Let $`0<c<d`$ be coprime integers. Fix a finitely generated abelian A and $`U=A/A_{\rm tors}`$. We use the notation of [R1](sparse-interpolation.md). In brief H is finitely generated torsion-free nilpotent of class two, with integral second homology modulo commuting pairs $`B(H)=A`$. Its subspace $`V_k(m,h)\subseteq U_k=U\otimes k`$ consists of v for which $`t^h v`$ dies in the kernel of the commutator on the exterior square over $`k[t]/t^m`$ modulo the span of decomposable elements of that kernel. We work over every characteristic-zero field.

**Single-ray theorem.** A sequence of subspace assignments $`D_{j,k}\subseteq U_k,\ j\ge1`$, occurs as

```math
                           D_{j,k}=V_k(dj,cj)
```

for one such H if and only if:

* each assignment is existential, i.e. given by existence of a solution of polynomial equations over $`\mathbf Q`$ with the vector as input;
* $`D_{j,k}\subseteq D_{l,k}`$ whenever $`j\mid l`$;
* there are $`M,b\ge1`$ such that $`D_{j+b,k}=D_{j,k}`$ for **every** k and $`j\ge M`$.

There is no rational vanishing requirement on this positive ray. One can arrange $`H'=Z(H)`$.

In particular, take any finite set of incomparable indices under divisibility and attach arbitrary existential subspace assignments to them. Extending by the sum over divisors from this set gives a periodic sequence with those values. A genuinely nonperiodic beginning is possible too. For instance a one-dimensional space can first appear exactly on the even indices at least ten, with no relation on the other indices.

In the rest of the paper we prove a simultaneous version, including the case where the complete integral towers have already been fixed.

## 2. Several rays, scattered observations and all primes

Use $`\mathbf N=\{0,1,\dots\}`$. Let $`\mathcal E`$ consist of a finite set of pairs $`e=(s,a)`$ with $`0\le a<s`$, together with all points

```math
            e_{i,j}=(d_i j,c_i j),\qquad j\ge1,\quad 1\le i\le r,
```

on finitely many distinct rays of reduced slopes $`\lambda_i=c_i/d_i`$ strictly between zero and one. Observing $`(1,0)`$ already prescribes the entire zero ray by truncation and multiples. Write $`D_{e,k}\subseteq U_k`$ for the target at e; write $`D_{i,j,k}=D_{e_{i,j},k}`$. Use

```math
 \begin{split}
   \rho_e&=a/s,\qquad
   \mu_e(m)=\min_{q\ge0}\big\{qa+(m-qs)_+\big\},\\
   \widetilde D_{e,k}&=U_k\cap D_{e,k((u))}.
 \end{split}                                                                  \tag{1}
```

All ticket counts are integers. By [O, (12)](intrinsic-all-fields.md), for an existential assignment the tilde is again existential, commutes with Laurent extension by scalars, and coincides with the original assignment on large fields. Large means that one rational point on a smooth geometrically integral variety implies Zariski-dense rational points.

**Theorem.** The full conditions for a single H realizing these observations are as follows.

**A. Field and index tests.** The $`D_e`$ are existential, $`D_{(s,0),\mathbf Q}=0`$ at each observed zero cut, and the sequences on the rays are uniformly eventually periodic as in §1. For every observed pair $`e,\ f=(m,h)`$ impose

```math
       \partial_l\cdots\partial_1D_{e,k}\subseteq D_{f,k}
                              \quad(0\le l\le h-\mu_e(m))                      \tag{2}
```

for arbitrary $`\mathbf Q`$-derivations of k, with order zero denoting inclusion. This includes divisibility on each ray.

**B. Strictly slower directions.** Take a common starting index M and period b as in §1, and set

```math
                  L_{i,k}=\bigcap_{j\ge M}D_{i,j,k},
                   \qquad E_{i,k}=\sum_{j\ge1}D_{i,j,k}.
```

These are finite operations and are unchanged by taking a later starting index. Whenever $`\rho_e<\lambda_i`$ require

```math
                            \widetilde D_{e,k}\subseteq L_{i,k}.                \tag{3}
```

The tilde cannot generally be dropped.

Without integral power data this completes the tests. If prescribing the power diagrams $`C_{p,m}=B(H/H^{p^{m+[p=2]}})`$ with their markings and reductions as in [F, §1](frobenius-profiles.md), add **C** and **D** below. Use the same notation as [R1, §2](sparse-interpolation.md): $`W_p`$ is the descent of the canonical cyclic profile at unramified primes, and $`F_{p,\lambda}\subseteq U_{\mathbf Q_p}`$ is the space of vectors v for which $`p^{u+\lceil\lambda m\rceil}v`$ lies at all m in the projected kernel of $`A_{\mathbf Z_p}\to C_{p,m}`$ for some fixed $`u\in\mathbf N`$. Put $`F_{p,<\lambda}=\sum_{0\le\eta<\lambda}F_{p,\eta}`$, using rational indices.

**C. The arithmetic profile.** Require [F, §1](frobenius-profiles.md) for the diagrams themselves, and

```math
                    D_{(s,a),\mathbf Q_p}=W_p(s,a)
           \qquad\text{for almost every p, at every observed pair}.           \tag{4}
```

The finite exceptional set is common to all observations.

**D. Every individual prime.** At every p require

```math
 \begin{split}
       F_{p,0}&\subseteq D_{e,\mathbf Q_p}\subseteq F_{p,\rho_e}
                                                   &&(e\in\mathcal E),\\
       F_{p,<\lambda_i}&\subseteq L_{i,\mathbf Q_p},\qquad
       F_{p,\lambda_i}=E_{i,\mathbf Q_p}            &&(1\le i\le r).
 \end{split}                                                                  \tag{5}
```

One may choose the least torsion Smith multiplicities in the abelianization from [F](frobenius-profiles.md), or any allowed enlargement; without power data $`H'=Z(H)`$ can be imposed.

A finite reduction of the formal part is useful. Choose $`H_0`$ a positive integer exceeding the levels of all the scattered observations and of all ray observations with $`j<M`$. Replace b by a multiple B large enough that $`c_i B\ge H_0`$ on every ray. **For sufficiency** in (2) it is enough to check divisibility on each ray and to take as sources the scattered observations and the ray points with $`j<M+B`$, and as targets only the scattered observations and ray points with $`j<M`$. It is enough to test (3) on the same sources. We prove this stronger assertion below. Divisibility itself is a finite set of implications between assignments: on the late block a multiple of an index j can have exactly those residues divisible by $`\gcd(j,b)`$; for early-to-late implications use the same observation with the early j fixed.

### 2.1. Necessity

Test A except periodicity and the prime tests C and the first line of (5) follow as in [R1, §2](sparse-interpolation.md) or by [O](intrinsic-all-fields.md). The finite cost functions from [O](intrinsic-all-fields.md) have translated tails. Comparing each one on $`(d_i j,c_i j)`$ gives an eventual constant if the rate differs from $`\lambda_i`$, and an eventual periodic predicate otherwise. There are only finitely many functions across all fields, giving the common period.

The rate of each direction in $`D_e`$ is at most $`\rho_e`$ by multiples. The slow flag commutes with Laurent extension by [O](intrinsic-all-fields.md), so this applies even to $`\widetilde D_e`$. At a strictly higher slope the direction is eventually admitted at every index. Periodicity then puts it in the entire late intersection, proving (3). Over $`\mathbf Q_p`$, rates are attained by [O](intrinsic-all-fields.md) and [T](large-field-jets.md). A direction of rate at most $`\lambda_i`$ therefore occurs at some multiple of the attaining index on ray i. Conversely occurrence forces rate at most $`\lambda_i`$. A strictly lower rate gives occurrence at every sufficiently late index, proving (5).

For the single ray without scattered observations, (2) imposes only divisibility: $`\mu_{(dj,cj)}(dl)\ge cl`$, with equality precisely if $`j\mid l`$ because surplus size and unit tickets both have positive excess above the slope line. Thus A and B specialize to the three tests in §1.

## 3. A projective approximation from inside

Here is the extra geometric step needed for the prime comparison. In general, delaying a relation by a fixed number of orders will not protect infinitely many later observations on a strictly higher ray.

**Lemma.** Let E be a number field and $`\Phi(k)`$ an existential polynomial condition over E on extension fields k of E. There is a finite list of finite extensions $`E_\nu/E`$ and smooth projective geometrically integral varieties $`Y_\nu/E_\nu`$ such that the condition

```math
             \Psi(k):\quad
                    \exists \nu,\ \exists\sigma:E_\nu\hookrightarrow_E k,\
                                         Y_\nu^\sigma(k)\ne\varnothing          \tag{6}
```

has the following properties:

* $`\Psi(k)`$ implies $`\Phi(k)`$ on **every** extension field;
* the two conditions are equivalent on every $`\mathbf Q_p`$ with every chosen embedding of E, simultaneously.

One may include all completions of E, and indeed completions of any fixed finite list of number fields extending E. The case of no conditions, or no solutions, allows the evident trivial lists.

### 3.1. Building a protected compactification

Stratify an affine witness scheme into smooth integral locally closed pieces, further covered by affine opens. As in [O, §6](intrinsic-all-fields.md) pass to the number field of constants of each piece, allowing all of its embeddings; the affine piece X over that field L is geometrically integral. It suffices first to construct a smooth projective geometrically integral Y over L such that

```math
                     Y(k)\ne\varnothing\ \Longrightarrow\
                                             X(k)\ne\varnothing                \tag{7}
```

over every extension of L. When X is zero dimensional the assertion is immediate. If X already has an L-point take a point for Y.

Otherwise fix a closed point of X and a monic primitive-element polynomial P over L of its residue field, of degree $`n>1`$. Write X as a closed subvariety of affine space with coordinates $`x_1,\dots,x_s`$. Successively for **every nonconstant** coordinate adjoin a variable $`y_i`$ with

```math
                     P(y_i)=\frac{1}{x_i-a_i},\qquad a_i\in L.                \tag{8}
```

We choose the constants so the resulting cover is geometrically integral. At step i, over an algebraic closure the previous integral cover still has nonconstant function $`x_i`$, since it dominates X. On a dense smooth open its differential is nonzero by characteristic zero. The image of this open contains an open of the affine line by [Chevalley's theorem](https://stacks.math.columbia.edu/tag/054K). Choose $`a_i\in L`$ in that open, which is possible since L is infinite. At a smooth geometric point there with $`x_i=a_i`$, the function $`x_i-a_i`$ is part of a regular parameter system. Hence a prime divisor in the geometric function field has order one on $`x_i-a_i`$. Over its discrete valuation ring

```math
                      T^n\big((x_i-a_i)P(1/T)-1\big)
```

is Eisenstein: leading coefficient a unit, other coefficients divisible by the uniformizer and constant term of order exactly one. This proves irreducibility in the geometric function field. On the open where the denominator is inverted the new monic algebra is free and embeds into its generic fiber, so the step is indeed geometrically integral and dominant.

Take the reduced projective closure in the product of the projective lines of all coordinates, and a smooth projective resolution with its morphism to the closure. At a point of the closure where all original coordinates are finite, they define a point of X, since X was closed in affine space. Constant coordinates stay finite. If some $`x_i=\infty`$, the equality in (8) still holds as a relation between morphisms to the projective line: P and $`x\mapsto1/(x-a_i)`$ both extend there. Thus $`P(y_i)=0`$, giving an embedding of the chosen residue field and hence a point of X, possibly a different point. This proves (7) for Y. Actual equivalence at arbitrary fields is not claimed.

### 3.2. Keeping every required local witness

Each Y has local points at almost every finite place of its number field by good reduction, Lang–Weil and lifting. Thus the finite list just obtained already gives the equivalence outside finitely many places, since each witness over a completion lies in a stratum with its specified constants embedded. At a remaining place having a witness take a smooth stratum through it. There is also a witness with coordinates algebraic over the number field inside that completion: choose étale coordinates at the point, perturb the parameters to nearby elements of the dense number field, and lift nearby by the local inverse function theorem (Hensel's lemma at a nonarchimedean place). The fiber of an étale map at those parameters is zero dimensional of finite type and its points are algebraic. For the complex place one can instead use a closed point. For an embedding of E not given by the inclusion into a chosen completion of a finite extension, the same argument uses the dense larger number field in the prescribed local field.

Adjoin the resulting finite witness fields as additional zero-dimensional labels, using a point over each such field. These new labels also imply $`\Phi`$ on all extension fields. There are only finitely many relevant embeddings at any given place. This proves the lemma. In particular (6) is unchanged on passing to $`k((u))`$, by proper specialization and invariance of algebraic constants.

There is a genuine distinction between this **inner** approximation and the Laurent enlargement $`\widetilde D`$. For example take the curve of [V, §6](specialization-and-differentiation.md) with all rational points removed. It has a point over its own function field, but no projective test (6) implying that condition can be true over the function field. The algebraic constants there are rational, and a point on a proper target would specialize at a rational point of the smooth projective curve to a rational point on that target. On the other hand the open curve does have points over every Laurent field in question, since the complete curve has a rational point and the Laurent fields are large.

## 4. The formal construction

Keep the constants $`M,b,B,H_0`$ of §2. Use a finite list of sources: all scattered observations, all ray points with $`j<M`$, and the single late block $`M\le j<M+B`$ for each ray. Every observed relation occurs as an assignment somewhere in this list.

### 4.1. The prices

For scattered and early sources use $`r_e=\mu_e`$. At the late source $`e=(d_i j,c_i j)`$ take the cost

```math
       r_e(m)=\min\left(m,\ 
       \min_{\substack{q\ge1\\ l\ge0}}
           \big\{c_i(qj+lB)+(m-d_i(qj+lB))_+\big\}\right).                     \tag{9}
```

Thus when not using the automatic price m we must take at least one j-ticket, with optional B-tickets. The prices have all the scalar properties in [O, I–II](intrinsic-all-fields.md). They are nondecreasing with jumps at most one, and multiplying q and l together by a common integer proves the multiple inequality. The rate is $`\lambda_i`$, attained at $`d_i j`$. For example, taking $`q=1`$ and varying l gives bounded excess over the rate, and every term lies on or above it. For translation, write $`g=\gcd(j,B)`$; the set of $`qj+lB`$ with $`q\ge1,l\ge0`$ contains all sufficiently large positive multiples of g and only multiples of g. Indeed choose q in $`1,\dots,B/g`$ representing the desired residue. For large m, in minimizing (9) take the two neighboring multiples of g about $`m/d_i`$, since below it the expression strictly decreases and above it it strictly increases. This proves eventual translation by $`c_i g`$ after $`d_i g`$.

We use three facts:
* At $`m<H_0`$, $`r_e(m)=\mu_e(m)`$ for all sources. Any use of a B-ticket already costs at least $`H_0`$.
* On its own ray the late source contributes at the exact line price precisely at indices $`qj+lB`$ with $`q\ge1,\ l\ge0`$. Its prescribed space is contained there by divisibility to $`qj`$ and then periodicity. For early sources on that ray just use divisibility.
* Every late index $`j'`$ is $`j+lB`$ for a unique j in the late block, with $`l\ge0`$. The corresponding source has the same assignment by periodicity and attains the exact price at $`j'`$.

### 4.2. Derivative terms

For each source e form

```math
                   D_e^0=D_e\subseteq\cdots\subseteq
                                D_e^{H_0}=\widetilde D_e
```

by the stratified derivative construction [R1, §3.1](sparse-interpolation.md). Use (2) only with targets f that are scattered or early. Explicitly take a witness scheme with output the input vector, and on each smooth stratum span the partial derivatives of that vector up to order l for $`D_e^l,\ l<H_0`$. Choose the strata by spreading the finitely many target memberships at generic points and repeating on the complement. The chain rule raises l by at most one; the final inclusion in the Laurent space follows by taking formal arcs through each point in étale coordinates. All these assignments are existential.

For $`h<m`$ put

```math
               V_k^0(m,h)=\sum_{\substack{\text{sources }e,\ 0\le l\le H_0\\
                                      r_e(m)+l\le h}}D_{e,k}^l,               \tag{10}
```

using full spaces at $`h\ge m`$. On scattered and early targets equality follows from (2), the first fact in §4.1 and the source itself. On a late target of ray i:
* a strictly higher-rate source cannot contribute;
* a strictly lower-rate source contributes only within $`L_{i,k}`$ by (3), even at the last derivative term;
* a source of the same rate is on that ray, and can contribute only with $`l=0`$. The last two facts in §4.1 give the desired inclusion and equality.

For (10) the intrinsic tests [O](intrinsic-all-fields.md) now follow just as for [R1, (6)](sparse-interpolation.md). More explicitly, the prices and their shifts give the order tests and finitely many costs with translated tails by finite minima of maxima. Only observed zero cuts can contribute at $`(1,0)`$, so rational vanishing holds. The derivative chain, with the last term stable, gives the one-step derivative test. The slow flag at $`\lambda<1`$ is the sum of the $`\widetilde D_e`$ for sources with $`\rho_e\le\lambda`$, by the bounded delay in (10). Over Laurent fields the spaces $`D_e^0`$ already equal these spaces, and a common multiple of all the attaining levels attains every rate. This proves the result without power data, including §1.

## 5. Preserving all the power diagrams

Assume C and D. At good primes (10) lies in the **entire** canonical cyclic profile. Indeed there $`D_e=\widetilde D_e`$, and (4) and the single-ticket rule suffice for scattered and early sources. At a late source, for each $`q\ge1,\ l\ge0`$ we have $`D_{i,j}\subseteq D_{i,qj+lB}`$ by divisibility and periodicity. Thus by (4) these vectors lie in the cyclic profile at $`(d_i(qj+lB),c_i(qj+lB))`$. Truncation or diagonal increase moves this inclusion to m at the corresponding price in (9); taking the minimum proves the assertion. At every prime its slow spaces lie in those required by (5). At the rates $`\lambda_i`$ we already have equality of slow spaces by the last equality in (5), since all assignments of each ray occur among the sources.

We will add algebraic vectors v over number fields E with ordinary ticket costs r, as in [F, §§3–4](frobenius-profiles.md). For an embedding of E into k consider the test

```math
            v\in D_{(s,a),k}
              \quad\text{for every observed }(s,a)\text{ with }r(s)\le a.       \tag{11}
```

This is **one finite existential condition over E**. The price determines a subset of the indices independent of the field, and among them there are only finitely many distinct assignments by periodicity. Apply §3 and impose the resulting projective test (6) instead. It is safe on all fields by implication into (11), and exactly as permissive as (11) at every $`\mathbf Q_p`$. Each such added label obeys the order and cost rules and gives a derivative-stable span. Its activation is existential and invariant under Laurent extension. Therefore the sum with (10) still obeys [O](intrinsic-all-fields.md), provided the rational zero cut is protected. In particular slow spaces add at each threshold by finite minima of maxima, and attainment holds on Laurent fields at a common multiple. No bounded-delay term is being used to hide a strictly lower-rate contribution on the late part of a higher ray.

### 5.1. Supplying the exact generic answers

Choose $`S_0`$ containing two, the ramification primes of a profile field K, the exceptions to (4), and the exceptional primes in [F, (4)](frobenius-profiles.md) including surjectivity. Use the unrestricted arithmetic labels of [F, §4](frobenius-profiles.md) for all subgroups of the Galois group of K. Impose the above projective tests, and also a point condition on

```math
                        X^3+aY^3+a^2 Z^3=0,\qquad a=\prod_{p\in S_0}p.
```

This curve has no rational point or point over any $`\mathbf Q_p`$ in $`S_0`$, by the term valuations modulo three. It has local points outside a finite set. By (4), at every $`q\notin S_0`$ the gate (11) holds automatically for each embedded label, since the unrestricted labels there give exactly the cyclic profile at every cut. Thus the total gives the full profile outside some finite $`S\supseteq S_0`$, and its slow spaces are still contained in the required ones at every prime.

### 5.2. Supplying the exceptional slow flags

For $`p\in S`$ choose algebraic basis vectors for successive jumps $`\rho<1`$ of $`F_{p,\rho}`$ as in [R1, §5.2](sparse-interpolation.md). Skip any jump with $`\rho=\lambda_i`$: the slow space there is already correct. For any remaining vector v express it over algebraic constants in the unrestricted arithmetic labels at p of rates at most $`\rho`$, possible by [F, (5),(7)](frobenius-profiles.md). Put the vector and this whole expression into a number field $`E\subseteq\mathbf Q_p`$. Enlarge it to a finite extension $`E'\subseteq\mathbf Q_p`$ whose embeddings at p restrict to the given one of E and with no embedding at other primes of S. This elementary separation was proved in [R1, §5.2](sparse-interpolation.md). Require also $`E'\ne\mathbf Q`$, by adjoining if necessary a quadratic root split at p and Eisenstein at another prime. This excludes the rational field from every such new term.

Choose a single ticket $`(b',b'\rho)`$ with $`b'`$ clearing denominators and divisible by all the unrestricted arithmetic ticket sizes. For positive $`\rho`$ take $`b'\rho\ge H_0`$. Use the projective inner test from (11) with this price. We verify that it preserves the given inclusion at p.
* For rate zero v lies in every observation by (5).
* For positive rate, no early or scattered cut can be reached below its automatic price. A late cut of a strictly lower slope is impossible by the rate bound. There is no equality of slopes since these jumps were skipped. On a strictly higher ray, v belongs to $`F_{p,<\lambda_i}`$, hence to the entire late intersection by (5).

Thus v is active at p and none of these terms reaches another prime of S. At $`q\notin S`$ each embedding transports the expression in the unrestricted arithmetic labels to a representation by vectors admitted at $`(b',b'\rho)`$ in the cyclic profile, by the divisibility of $`b'`$. The single-ticket rule therefore keeps every such addition in the required profile at every level. No further integrality exclusions are needed for this field-subspace argument.

The resulting profile obeys [O](intrinsic-all-fields.md), has the exact prescribed cuts, and gives the full cyclic profile away from S and the exact slow flags everywhere. The comparisons of [U, (5),(6)](all-fields-all-powers.md) follow by [F](frobenius-profiles.md). This proves the theorem.

## 6. Why the cross-ray test uses Laurent saturation

Let $`X^\circ`$ be the open genus-two curve of §3.2, and work in rank one. On each of two rays of distinct positive slopes prescribe the full space at all indices when $`X^\circ(k)`$ has a point, and zero at every index otherwise. This satisfies all of A: the rule is existential, constant in the index and stable under derivatives. It even satisfies the version of B omitting tildes. But the lower ray has full Laurent saturation over $`\mathbf Q`$, whereas the upper ray is everywhere zero over $`\mathbf Q`$. No joint table exists. Each ray separately can be realized even with all power diagrams zero, since the curve has points over every rational local field.

At a single ray, the two extra comparisons in the second line of (5) also have different meanings. Equality with the sum detects the directions at the boundary rate, which need not occur on all sufficiently large indices. The strict inequality detects directions that must occur on **all** sufficiently large indices. For instance a rate-$`c/d`$ ticket of size $`2d`$ and price $`2c`$ reaches the line only at even indices, whereas any ticket of strictly lower rate eventually reaches every index. The use of intersection in the strict case and sum in the equality case is therefore essential.

**Dependencies.** [O](intrinsic-all-fields.md) for the intrinsic criterion, [R1](sparse-interpolation.md) for the finite interpolation construction and prime separation, [F](frobenius-profiles.md) for cyclic and noncyclic arithmetic labels, [U](all-fields-all-powers.md) for the mixed comparison, [T](large-field-jets.md) for Laurent and large-field facts, [V](specialization-and-differentiation.md) for the auxiliary genus-two curve.
