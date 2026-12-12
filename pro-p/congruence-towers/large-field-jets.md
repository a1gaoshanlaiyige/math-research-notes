# Laurent saturation of marked commuting jets

*Research manuscript.*

> **导读**　对同一张整交换子表，把系数域 k 换成 Laurent 级数域 k((u))，喷射关系可能真的增多。本稿给出两个方向的结论。第一，这种变化只有一次；即使 k 未固定，每个方向首次出现的阶数也至多提前一个能从原表算出的常数。第二，放大以后的全部资料恰好由光滑射影簇上的点、有限个代数向量和整数计价给出。比较两张表在所有大域上的资料，可只在有限个泛点上比较，问题化为某些有理映射是否存在。反过来每一份这种几何资料都能由一张整表实现。

## 1. Jets, saturation and the theorems

Let H be a finitely generated torsion-free group of nilpotency class at most two. Write $`V=H/Z(H)`$, $`Z=Z(H)`$, $`M=\Lambda^2 V`$, $`\alpha:M\to Z`$ for the commutator and $`R=\ker\alpha`$. Let $`B(H)`$ be integral second homology modulo the classes of commuting pairs, and $`U=B(H)/B(H)_{\rm tors}`$. By [I, §2](finite-quotients-invisible.md), B is R modulo the span of its integral wedges. For a field k of characteristic zero let $`O=k[[t]]`$. As in [Z, §1](effective-compression.md) put

```math
 \begin{split}
 D_{k,m}&=\big\langle x\wedge y:x,y\in V_O,\
                             \alpha(x\wedge y)\in t^m Z_O\big\rangle_O,\\
 L_k(m,h)&=\{v\in M_k:t^h v\in D_{k,m}\},\\
 J_{k,m}&=(R_O+t^mM_O)/D_{k,m},\qquad m,h\ge0 .
 \end{split}                                                                   \tag{1}
```

The coefficient spaces $`L_k`$ are full when $`h\ge m`$. For $`h<m`$ they lie in $`R_k`$, contain the span of integral commuting wedges and are the full inverse images of their projections $`W_k(m,h)\subseteq U_k`$. Set $`W_k(m,h)=U_k`$ for $`h\ge m`$. Thus the marked quotient is

```math
          J_{k,m}=U_O\big/\sum_{h=0}^m t^h W_k(m,h)[[t]]
```

with reduction and multiplication by t, by [J, §1](formal-jets.md) or [Z, (6)](effective-compression.md). This is the exterior commuting quotient over $`k[t]/(t^m)`$; the notation does not refer to the integral homology of a group of k-points.

Fix another indeterminate u. The **Laurent saturation** is the contraction

```math
 \widetilde L_k(m,h)=M_k\cap L_{k((u))}(m,h),\qquad
 \widetilde W_k(m,h)=U_k\cap W_{k((u))}(m,h).
                                                                                \tag{2}
```

In fact the spaces on the right descend without loss. Recall that a field is **large** if every smooth geometrically integral variety over it with one rational point has Zariski-dense rational points. This is the usual equivalent definition by density; the curve formulation and the cases of complete fields are recalled [here, pp. 3–4](https://arxiv.org/pdf/1710.03183#page=4). In particular $`k((u)),\mathbf Q_p,\mathbf R,\mathbf C`$ are large.

**Theorem A (uniform loss).** There is an integer c computable from the original integer table alone such that, simultaneously for every k and every m,h,

```math
    L_k(m,h)\subseteq\widetilde L_k(m,h)\subseteq L_k(m,h+c),\qquad
    W_k(m,h)\subseteq\widetilde W_k(m,h)\subseteq W_k(m,h+c).
                                                                                \tag{3}
```

Thus the asymptotic slopes on each direction agree, even on directions with transcendental coordinates. Neither a rational point oracle nor an algorithm for $`B(H)`$ is required for c.

**Theorem B (exact form).** Each saturated profile $`\widetilde W`$ is given by the following finite kind of data. Conversely **any** such data on a finite free U occur, with $`H'=Z(H)`$, $`B(H)=U`$. One can also prescribe any finite torsion summand of B.

A list consists of:

* a number field $`E_i`$, a smooth projective geometrically integral variety $`Y_i/E_i`$ and a vector $`v_i\in U_{E_i}`$ for each index i;
* a cost

```math
             \mu_i(m)=\min_{\alpha_i\cdot n\ge m}\beta_i\cdot n,
                      \qquad n\in\mathbf N^{r_i},
                                                                                \tag{4}
```

where the sizes $`\alpha_{ij}\ge1`$ and prices $`\beta_{ij}\ge0`$ are integers. A size-one, price-one pair is always included. We use $`\mathbf N=\{0,1,\ldots\}`$.

For $`h<m`$ the rule is

```math
      \widetilde W_k(m,h)=
       \sum_{\substack{i,\ \sigma:E_i\hookrightarrow k\\
                     \mu_i(m)\le h,\quad Y_i^\sigma(k)\ne\varnothing}}
                         k\,\sigma(v_i),                                       \tag{5}
```

where $`Y_i^\sigma`$ denotes base change by $`\sigma`$. For $`h\ge m`$ use the full space. There is such a description also for the raw $`\widetilde L`$, with vectors in $`R_{E_i}\subseteq M_{E_i}`$ and full space $`M_k`$ for $`h\ge m`$; no unrestricted converse on a prescribed raw exterior space is intended.

Whenever k is large the two original profiles equal their saturations. Each saturation stays unchanged, apart from scalar extension, on passing to any Laurent series field over k. The same holds on adjoining any set of independent transcendentals. In particular one Laurent enlargement suffices, with no iterations required.

**Theorem C (generic tests).** For lists as in (5), comparison over all large fields needs only their finitely many generic fields $`E_i(Y_i)`$, evaluated by (5), or equivalently their one-step Laurent extensions evaluated by the original jets. A finite pattern test in §4 expresses the exact obstruction in terms of rational maps and linear spans. Universal equality of the marked kernels over all large fields, for input tables on specified lists of integral cycles, is computably enumerable complete. One can restrict the lower bound to the single varying entry and common integral generator of [P](beyond-all-algebraic-fields.md), and the field witnesses to complete discretely valued fields of equicharacteristic zero.

We separate the bounded discrepancy from the geometry. The basic uniformity argument only requires finite coefficient formulas and an elementary substitution.

## 2. Proof of Theorem A

For $`v\in M_k`$ let $`r_v(m)`$ be the least h with $`v\in L_k(m,h)`$; similarly write $`\widetilde r_v`$. Both are at most m, including when v is not a cycle. By [Z, §4](effective-compression.md) all such functions for **every** k and v belong to a single effectively given finite family $`\mathcal R`$. To see this, add the full space at cost m to the finite affine evaluation formula [Z, (7)](effective-compression.md). For a given vector take the minimum of the maximum costs of all subsets of indices whose evaluation spaces together contain the vector. Include zero for the empty subset. One can simply use all nonempty collections of subsets to get a finite overestimate, without deciding which subsets span a given vector over any k.

The costs in this procedure are m and functions

```math
                 |b|+\mu_b\big((m-|\alpha|)_+\big)
```

as in [Z, (9)](effective-compression.md), with fixed integer vectors $`b,\alpha`$ and ordinary costs (4). Each is eventually a rational slope times m plus a bounded periodic function. For (4) this follows by the elementary ticket calculation [F, §2](frobenius-profiles.md); it is also effective by searching for a translation on a tail and testing in Presburger arithmetic. The maximum and minimum of finitely many such functions have the same property: on each common residue class the eventual order is decided first by slopes, then by the constant on the class. The resulting slope is independent of the class. All properties used here are effective, since minima over nonnegative integers in (4) are Presburger definable. The same finite overestimate applies to $`\widetilde r_v`$ by using $`k((u))`$ as coefficient field and v as a constant vector there.

**Substitution lemma.** If $`v\in\widetilde L_k(m,h)`$, there is a number $`N\ge0`$ depending on one certificate for this membership such that

```math
                         r_v(jm)\le jh+3N
                                  \qquad(j\ge1).                               \tag{6}
```

For $`h\ge m`$ take $`N=0`$. Otherwise, modulo $`t^m`$, write

```math
      t^h v=\sum_\nu c_\nu(x_\nu\wedge y_\nu),\qquad
                         \alpha(x_\nu\wedge y_\nu)=0 .
```

Here there are finitely many terms over $`k((u))[t]/(t^m)`$, with the second equation imposed separately for each term. Lift each input and coefficient to a polynomial of degree less than m in t. Choose N so that every Laurent coefficient of every such input or coefficient belongs to $`u^{-N}k[[u]]`$.

In these finite polynomials substitute $`u\mapsto t,\ t\mapsto t^j`$, and multiply **each** $`x_\nu,y_\nu,c_\nu`$ by $`t^N`$. The resulting vectors and scalars are integral. Each bracket vanishes modulo $`t^{jm}`$: the original terms of degrees less than m in the bracket vanish identically over $`k((u))`$, and every higher coefficient has u-order at least $`-2N`$. Similarly the sum is $`t^{jh+3N}v`$ modulo $`t^{jm}`$, since the higher coefficients have u-order at least $`-3N`$. As all precision multiples belong to $`D_{k,jm}`$, this proves (6). No substitution on a ring of untruncated double series is involved.

By scalar extension $`\widetilde r_v\le r_v`$. On the other hand (6) implies

```math
              \lim_{s\to\infty}\frac{r_v(s)}s
                         \le \frac{\widetilde r_v(m)}m
                           \qquad\text{for each }m>0.
```

Letting m tend to infinity gives equality of slopes. To compute c take a bound for the absolute difference of any two members of $`\mathcal R`$ having the same slope. This is finite and computable by the periodic formulas, and proves (3) for the raw spaces. For the projected spaces choose a constant lift in $`R_k`$; at $`h<m`$ it lies in the raw space exactly when its image lies in the projected space, and the assertion at $`h\ge m`$ is automatic. This proves Theorem A.

## 3. Why only projective point conditions remain

We first prove the necessity in Theorem B. For any large field F the proof of [J, §3](formal-jets.md) applies word for word to the raw wedge $`G(x,y)=x\wedge y`$, using largeness in place of analytic neighborhoods. We recall why the costs have no shifts, since this is what can fail over k itself.

Principalize the bracket ideal on the affine space of pairs over $`\mathbf Q`$, using finitely many étale charts with divisor equation $`z_1^{a_1}\cdots z_s^{a_s}`$, $`a_i>0`$. For each nonempty subset I take the geometric components Y of the common zero set of its coordinates, **without removing the other divisors**. These are smooth and disjoint within that intersection. Each is defined over a number field E, the fixed field of its stabilizer. In the expansion of the raw wedge on the chart in the normal coordinates of I, keeping all other coordinates fixed, let $`V_b\subseteq M_E`$ be the descended geometric span on Y of the coefficient of $`z_I^b`$. A finite selected set of indices dominates all others, in the sense that $`V_b`$ is contained in the sum of the selected $`V_c`$ with $`c\le b`$; this is [J, (8)](formal-jets.md), or follows from the stronger pointwise argument [Z, (8)](effective-compression.md) by taking only normal derivatives.

A component containing an F-point descends through an embedding $`E\hookrightarrow F`$, since the components are disjoint. Conversely on each such component with an F-point the F-points are dense, so their coefficient values span the full $`V_b`$ over F. Give its basis vectors the cost

```math
        \mu_b(m)=\min_{n\in\mathbf N^I}
                    \big\{b\cdot n+(m-a_I\cdot n)_+\big\}.                    \tag{7}
```

This is exactly (4), including the unit ticket. A pair over $`F[[t]]`$ with bracket order at least m lifts to the resolution after perturbation beyond the required precision. At the special point take I to be the vanishing factors; then $`a_I\cdot n\ge m`$ for their orders. The expansion and the domination of coefficients give one inclusion in the sum of spaces with cost at most h, at each $`h<m`$.

Conversely set $`z_i=t^{n_i}u_i`$ at a point of Y, with $`n_i>0`$ and arbitrary $`u_i\in F`$. Étale lifting and interpolation at level $`a_I\cdot n`$ give $`t^{b\cdot n}V_{b,F}`$ at that level. If some orders are zero use the larger intersection component for the strictly positive orders containing Y, or the full module when all orders are zero. Indeed the normal coefficient on the larger component, expanded in the additional coordinates, has all its Taylor coefficients in its geometric span; the component is Galois-stable at the chosen point. This gives the same inclusion, then the automatic unit ticket follows by multiplication of one input by t. These are the two directions of [J, (9)](formal-jets.md) in the raw coordinates. If $`\mu_b(m)<m`$ for some m, the resulting vectors lie in $`R_E`$ by applying the argument over an algebraic closure. Other labels can be discarded. When the bracket is identically zero the full constant space can be recorded at cost zero.

Compactify each smooth component to a smooth projective geometrically integral variety over E by projective closure and [Włodarczyk, Theorem 1.0.2(b),(c)](https://arxiv.org/pdf/math/0401401#page=2). The original component is a dense open on it. Existence of an F-point is unchanged for large F, again by density. This proves the list formula on all large fields at once, with smooth projective labels.

Take $`F=k((u))`$. Every embedding of a number field into F lands in k: a nonzero algebraic constant has u-order zero, and its reduction is a simple root of its minimal polynomial, whose only lift with that residue is itself. For each resulting embedding a projective variety has an F-point if and only if it has a k-point. One direction is specialization over $`k[[u]]`$ by properness, the other extension of scalars. Thus the formula over F is already the scalar extension of the stated sum over k. This proves descent and (5), by projecting for the marked version. When k itself is large the same formula holds before saturation. The argument also proves invariance of saturation under Laurent extensions. For purely transcendental extensions, algebraic constants do not change and finitely many coordinates of a point can be specialized to k away from the denominators and a chosen nonzero coordinate, as k is infinite.

For later use, any of the costs (4) has slope

```math
                    \delta_i=\min_j \beta_{ij}/\alpha_{ij}
```

and attains that slope at multiples of the size of an optimal ticket. A vector in a span of active labels at cost at most h has directional cost given by a minimum of maxima, including the automatic full space at cost m. Thus the saturated slow subspace of slopes at most $`\lambda<1`$ is exactly the span of active labels with $`\delta_i\le\lambda`$. All saturated directional costs attain their slopes at a common positive level, independent of the field, by taking common multiples of optimal sizes. By Theorem A these **slow subspaces**, unlike the exact costs, are also the original ones.

## 4. Generic fields and rational maps

For two lists on the same vector space, to test containment of the first family of subspaces in the second it suffices to consider each left-hand label i. Its generic field is

```math
                              K_i=E_i(Y_i).
```

The precise test is the following, for $`h<m,\ \mu_i(m)\le h`$:

```math
 v_i\in
   \sum_{\substack{j\ {\rm on\ the\ right},\ \mu'_j(m)\le h\\
         \tau:E'_j\hookrightarrow E_i,\quad
          \exists\ E_i\text{-rational map }Y_i\dashrightarrow (Y'_j)^\tau}}
                            E_i\,\tau(v'_j).                                   \tag{8}
```

A rational map here need not be dominant. Only finitely many activation patterns of the costs occur, and their feasibility and examples realizing each pattern are found by Presburger arithmetic.

Necessity follows by evaluating at $`K_i`$, or at the large field $`K_i((u))`$. Indeed $`E_i`$ is algebraically closed in $`K_i`$ by geometric integrality, and a $`K_i`$-point of the indicated variety is precisely such a rational map. Linear spans descend to $`E_i`$ by ordinary row reduction. Conversely at an embedding of $`E_i`$ in a large field with a point of $`Y_i`$, choose a point in the common domain of the finitely many rational maps used in one expression (8). Density makes this possible, and that expression supplies the required inclusion. For arbitrary k pass to $`k((u))`$ and contract. This proves (8) and the generic test.

The same criterion covers a fixed linear list of marks rather than a full marking. Here is a useful detail. Suppose $`\psi:\mathbf Q^a\to R_{\mathbf Q}`$ is the mark map and we want the preimage of a raw list. Take all tuples of labels, allowing repetition to account for different embeddings, of length at most $`\operatorname{rank} M`$. For each field factor E of the tensor product of their number fields, take the product of their base-changed varieties over E and a basis of

```math
                      \psi_E^{-1}\Big(\sum E v_i\Big)
```

with the vectors transported by the factor maps. Use the maximum of their costs, and include the kernel with the empty tuple at zero cost. A tuple can only add vectors in the preimage. Conversely, for a given field and cut, a basis of the active span uses at most this many embedded labels, and the embeddings together choose a field factor. The tuple then supplies the whole preimage. Products used here are still smooth, projective and geometrically integral over their field of definition. The finite maxima are harmless for (8), or can be replaced by ordinary lists of tickets: the admissible pairs $`(m,h)`$ are the image of the nonnegative integral solutions, including all ticket counts, to the simultaneous homogeneous inequalities in (4) with price at most h. This is a finitely generated monoid by the integral cone lemma: write the rational cone using finitely many nonnegative integer ray vectors, and subtract integer multiples by flooring the coefficients. The integral remainders lie in a bounded set, and projection preserves finite generation. Discard size-zero generators, allow overshoot in size and include $`(1,1)`$; monotonicity and the one-step property give the same minimum price.

For the computability claim we give an argument not requiring an effective choice of compactifications. For the two given tables use [Z, §§4,6](effective-compression.md) to obtain a finite collection of index pairs $`(m,h)`$ testing equality of the marked kernels at every level. At each pair the comparison of the inverse images is a first-order field sentence. Largeness admits a recursive axiom scheme in characteristic zero, as one can see directly:

* take polynomial systems $`F(X,Y)=0`$ with as many equations as Y variables, allowing arbitrary coefficients as parameters;
* if there is a solution with $`\det(\partial F/\partial Y)\ne0`$, require a solution still with that property and with $`P(X)\ne0`$, for every nonzero polynomial P in X.

Degrees and numbers of variables can be enumerated. Over a large field use the smooth component through the point in the nonvanishing locus: it is geometrically integral since geometric components of the smooth locus are disjoint and the point is rational. The projection to X is étale there, hence dominant. Density gives the condition. Conversely use an étale presentation on a neighborhood of a rational point of a smooth geometrically integral variety, adding inverse variables for the open restrictions. The scheme gives a dense set of projections, so the original points are dense as well: the complement of any nonempty open has smaller dimension and cannot project densely. This proves the asserted axiomatization.

First-order completeness now gives a semidecision procedure for universal equality on large fields. Since Laurent fields are large and the original jets over a large field agree with their Laurent extensions after scalar extension, the comparison is equivalent to the one on all $`k((u))`$, or on all complete discretely valued fields of equicharacteristic zero. The lower bound follows from [P, (2)](beyond-all-algebraic-fields.md): that family has the same common integral generator across parameters, and one fixed field $`K((u))`$ already separates the negative cases. This proves Theorem C. In particular (8) is not a decision algorithm for rational maps.

## 5. Every geometric list occurs

We prove the converse of Theorem B. Take the given free lattice U. To include a prescribed finite torsion summand, choose a free lattice T and $`J_0\subseteq T`$ of finite index presenting it. Use output lattice $`\mathcal U=U\oplus T`$. For each generator w of $`J_0`$ give an unconstrained output $`w z^D`$ in its own variable, with common even degree D large enough for all blocks below. These outputs generate precisely $`J_0`$ integrally and all of T in every formal test.

For one label write $`E=\mathbf Q(\xi)`$ with $`\xi`$ integral of monic minimal polynomial H of degree f. Scale its vector by a nonzero integer to write it as $`v(\xi)`$ with v a vector of integral polynomials. Choose homogeneous equations

```math
                            F_j(\xi;\mathbf B)=0
```

for $`Y\subseteq\mathbf P^q_E`$, with integral polynomials $`F_j(T;\mathbf B)`$, homogeneous in $`\mathbf B`$ of degree $`s_j`$, and of degree $`e_j`$ in T. We use variables a, T and $`\mathbf B`$, writing T here for a scalar variable, unrelated to the torsion presentation. Take one copy for each chart l. Add variables X,Y and a tuple z of ticket variables. The equations and vector output in that copy are

```math
 \begin{split}
         a^fH(T/a)&=0,\qquad B_l=a,\qquad
                a^{e_j}F_j(T/a;\mathbf B)=0\quad(\text{all }j),\\
             z^\alpha&=0,\qquad X^4+Y^4=a^4,\\
                  Q&=a^d v(T/a)\,XY\,z^\beta,\qquad d=D-2-|\beta|.
 \end{split}                                                                  \tag{9}
```

The rational-looking expressions are expanded as polynomials; take

```math
                 d-\deg v\ \ge\ \max(1,f,\max_j(e_j+s_j)).
```

Here $`\deg v`$ is the maximum coordinate degree, and zero vectors can be discarded. Raise every lower degree equation by **all** complementary monomial multiples to D. Take the sum of all outputs with separate inputs. On exact inputs the equations before raising hold unless all variables are zero, in which case the output is zero. At finite precision remove the common content first, reducing precision by D times its order. At a primitive input complementary unit monomials recover the equations as displayed. Restoring content preserves the desired modulus since the relation spaces defined by the list satisfy $`tN_m\subseteq N_{m+1}`$: for (4) use the automatic unit ticket, and for the full-space convention use the diagonal inclusion. We may therefore use (9) at the precision under consideration.

For an exact rational input every such Q vanishes. For $`a=0`$ this follows from the strict degree bound; for $`a\ne0`$ it follows from [Fermat's fourth-power descent, Theorem 3.1](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/descent.pdf#page=4). Thus the integral output span is $`J_0`$ in the second summand, with no contribution in U.

Now take a large field k. At a solution modulo $`t^m`$ let $`A=\nu_t(a)`$ with $`\nu_t(0)=\infty`$. If $`(d-\deg v)A\ge m`$, the output already vanishes. Otherwise H being monic forces $`T/a`$ to be t-integral, since a smaller order of T would give a unique lowest term of order less than m. We have

```math
             T/a\equiv \xi'\pmod{t^{m-fA}}
```

for a constant root $`\xi'\in k`$ by separability. Hence $`a^d v(T/a)`$ can be replaced by $`a^d v(\xi')`$ modulo $`t^m`$. Put $`b'=\min_i\nu_t(B_i)\le A`$ by the chart equation. Since

```math
                         e_j A+s_j b'\le(e_j+s_j)A<m ,
```

reduction after normalizing $`\mathbf B`$ by $`t^{b'}`$ gives a projective point on $`Y^{\xi'}`$ over k, where the superscript denotes the embedding specified by the root. Finally the orders of the ticket variables give $`\nu_t(z^\beta)\ge\mu(m)`$ since $`z^\alpha\equiv0\bmod t^m`$. One may truncate infinite orders at m. Thus every output lies in the required formal lattice.

Conversely suppose a label is active over k. Set $`a=1,\ T=\xi'`$, normalize the projective point in one chart and take each $`z_i=t^{n_i}`$ for an optimal ticket selection at m. The Fermat quartic is smooth geometrically integral with a k-point $`(0:1:1)`$. By largeness it has an affine k-point with $`XY\ne0`$. Thus the output supplies a nonzero constant times $`t^{\mu(m)}v(\xi')`$. These witnesses and the precision multiples give the exact relation lattice over every large field, simultaneously.

Apply [E, §§1,6](integral-marker.md) to this system at the integer and indicated formal tests. Its nesting hypothesis holds as already checked. The resulting torsion-free class-two group has $`H'=Z(H)`$, $`B(H)=U\oplus(T/J_0)`$, and realizes precisely the prescribed large-field jets. Formula (2) then gives (5) at every k. In the degenerate case of an empty list and zero output rank one can use the ordinary integral Heisenberg group instead. This proves Theorem B.

## 6. Two consequences and a boundary

**Rational-map order.** For a nonempty smooth projective geometrically integral variety X over $`\mathbf Q`$, use one vector 1 in $`U=\mathbf Z`$ at cost zero with label X. Its saturation is full at $`h<m`$ exactly when $`X(k)\ne\varnothing`$. For two such varieties the inclusion of their saturated relations at the very first level over every field is equivalent to existence of a rational map from the first variety to the second. Taking the subgroup of marks which disappear, rather than the size of a quotient at one chosen completion, is essential to the general higher-dimensional formulation (8).

**Unbounded discrepancy across tables.** There is no universal c independent of H in (3). Replace the quartic factor XY in (9) by $`(XY)^N`$, use the one cost-zero label $`\operatorname{Spec}\mathbf Q`$, and adjust D so $`d=D-2N-|\beta|\ge4`$. Use only the optional ticket $`(1,1)`$ and a ticket $`(1,0)`$. At a rational formal solution with $`4A<m`$, both X and Y have order at least A, since $`-1`$ is not a rational fourth power. After division by a the constant terms give a rational point of the affine Fermat quartic, so XY has order at least one. If $`4A\ge m`$ the output vanishes to precision by the power of a. Conversely set $`a=1,\ X=t,\ Y=(1-t^4)^{1/4}`$, and take the variable of price zero to order m and the other to order zero. The rational relation ideal is therefore precisely $`(t^{\min(N,m)})`$, with the same one-step nesting. Over every large field the cost is still zero. Hence the difference in (3) can be exactly N. This example uses no high-genus field extension to measure the loss.

**Scope.** The Laurent list controls the original slow flags over all fields, but does not recover all unsaturated costs or the mixed-characteristic exceptional lattices. The converse in §5 only imposes the prescribed large-field jets and the abstract integral source. It does not prescribe an arbitrary diagram of finite power quotients.
