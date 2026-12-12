# Specialization, differentiation and the exact cost of a moving line

*Research manuscript.*

> **导读**　先指定全部大域上的数据，再问：能否额外指定有限多个数域、曲线函数域，甚至高维有限生成域上的每一级关系？普通的域嵌入相容不够。第一，函数域上的向量取一次导数，至多多付一阶；第二，一个在泛点成立的关系，在同一个稠密开集上必须能向其余指定域的所有点专化。加上费用条件和斜率相容，这两条就够了。最后给出一条不能再慢的密切旗：从一条随 x 移动的直线出发，每升一阶恰好多一个方向。

## 1. Statement

Use the setting of [U, §1](all-fields-all-powers.md). We prescribe $`A=B(H)`$, integral second homology modulo commuting pairs, for a finitely generated torsion-free class-two group H. Put $`U=A/A_{\rm tors}`$. For fields k of characteristic zero the data are **relation** subspaces in $`U_k`$:

```math
        V_k(m,h)=\{v:t^h v\mapsto0\text{ in }J_{k,m}(H)\},
                    \qquad m,h\in\mathbf N=\{0,1,\ldots\}.
```

Here $`J_{k,m}`$ is the exterior kernel of the commutator on $`H/Z(H)`$ over $`k[t]/t^m`$, modulo the span of its decomposable elements. Take $`J_{k,0}=0`$. These spaces determine the marked quotients, reductions and multiplication by t. If desired prescribe also **all** the marked finite power diagrams $`C_{p,m}=B(H/H^{p^{m+[p=2]}})`$ with the maps of [U](all-fields-all-powers.md).

A **large field** is one over which a smooth geometrically integral variety with a point has dense rational points. Fix the profiles on *every* large field by one list as in [T, Theorem B](large-field-jets.md). We recall the convention. A label has a number field E, a smooth projective geometrically integral variety Y over E, $`v\in U_E`$, and a cost

```math
           \mu(m)=\min_{n\in\mathbf N^r}
                    \{\beta\cdot n+(m-\alpha\cdot n)_+\},\qquad
                         \alpha_j>0,\quad\beta_j\ge0                            \tag{1}
```

with integer entries; the last term is the automatic ticket of size and price one. A harmless such ticket may always be added to make the list nonempty. On **any** k put

```math
     W_k(m,h)=
        \sum_{\substack{\text{labels},\ \sigma:E\hookrightarrow k\\
                  Y^\sigma(k)\ne\varnothing,\ \mu(m)\le h}}
                             k\,\sigma(v)\qquad(h<m),                         \tag{2}
```

and use the full space for $`h\ge m`$. On large fields this is the prescribed $`V_k`$; on the others it is the prescribed Laurent saturation, not necessarily the profile itself. It is unchanged up to scalar extension on passing to $`k((u))`$, by [T, §3](large-field-jets.md). If power diagrams are given, they must satisfy the integral test [A, §1](global-power-diagrams.md) and the comparisons [U, (5),(6)](all-fields-all-powers.md) with (2) at $`k=\mathbf Q_p`$. Assume these tests pass.

In addition prescribe profiles $`V_i=V_{K_i}`$ on a **finite family of arbitrary finitely generated fields over $`\mathbf Q`$**, including $`\mathbf Q`$. The following tests use only this family and (2).

**(a) Individual costs.** Require $`V_{\mathbf Q}(1,0)=0`$. Each $`V_i`$ has finite range, increases with h, decreases with m, is full for $`h\ge m`$, and satisfies

```math
     V_i(m,h)\subseteq V_i(m+1,h+1),\qquad
     V_i(m,h)\subseteq V_i(jm,jh)\quad(j\ge1).
```

For every nonzero $`v\in U_{K_i}`$ the least h admitting v, written $`r_{i,v}(m)`$, satisfies

```math
                   r_{i,v}(m+b)=r_{i,v}(m)+a\quad(m\gg0),\qquad
                   b\ge1,\quad 0\le a\le b                                    \tag{3}
```

for some integers a,b. Attainment of the limiting slope is **not** required.

**(b) Saturation.** At each pair m,h require

```math
              V_i(m,h)\subseteq W_{K_i}(m,h).
```

On every vector the two costs have the same slope, meaning the limit of cost divided by m as m tends to infinity.

**(c) Differentiation.** For every $`\mathbf Q`$-derivation $`\partial`$ of $`K_i`$ acting in constant coordinates on $`U_{K_i}`$,

```math
                      \partial V_i(m,h)\subseteq V_i(m,h+1).                   \tag{4}
```

It suffices to test the coordinate derivations for one transcendence basis and their action on bases of the subspaces.

**(d) Generic specialization.** Choose a smooth integral model $`X_i`$ over $`\mathbf Q`$ with function field $`K_i`$, and a $`K_i`$-basis $`B_L`$ for each subspace L in the range of $`V_i`$. The basis vectors are rational vector functions on the model. Require a single nonempty open $`\Omega_i\subseteq X_i`$ where they are regular, such that for every listed $`K_j`$, **including $`j=i`$**, and $`x\in\Omega_i(K_j)`$,

```math
                  B_{V_i(m,h)}(x)\subseteq V_j(m,h)
                       \qquad\text{at every }m,h .                             \tag{5}
```

This condition is independent of the chosen model and bases, by shrinking to a common open with regular change-of-basis coefficients. Equivalently remove poles and ask that the images in $`X_i`$ of the bad points for each distinct pair of subspaces $`V_i(m,h),V_j(m,h)`$ are not Zariski dense. There are only finitely many such pairs. This includes all field embeddings, but also points which are not generic. No algorithm for deciding the density tests is asserted.

**Theorem.** Conditions (a)–(d) are necessary and sufficient for one H to realize all these data simultaneously. The minimum torsion Smith multiplicities in the abelianization, and all the allowed enlargements in [U](all-fields-all-powers.md), are unchanged. Without prescribed power diagrams we can take $`H'=Z(H)`$.

For number fields, differentiation is vacuous and (5) tests precisely the field embeddings. For purely transcendental extensions the point condition can be much stronger than embeddings. The distinction is explicit in §6.

## 2. Necessity

The finite centered chart rule of [U, (1)–(3)](all-fields-all-powers.md) gives finite range and (3), as explained there in §2. The first diagonal inclusion is multiplication by t on one input and the second follows by $`t\mapsto t^j`$. The rational level-one assertion follows by clearing denominators. Condition (b) follows from [T, Theorems A,B](large-field-jets.md): scalar extension enlarges the relation spaces, but the extra cost before Laurent extension is bounded independently of m.

For (4) apply the substitution

```math
              c\longmapsto\sum_{\nu\ge0}\frac{\partial^\nu c}{\nu!}t^\nu,
                          \qquad t\longmapsto t
```

in the truncated ring; this is an automorphism over $`\mathbf Q`$ with inverse using $`-\partial`$. The commutation equations are integral and wedges are preserved. A relation $`t^h v`$ gives a new relation with next coefficient $`\partial v`$. The relation module splits coefficient by coefficient, by scaling $`t\mapsto u t`$ for distinct nonzero rational u and interpolating. This proves (4).

For (5), fix the finite list of selected centered coefficients from [U, §2](all-fields-all-powers.md). In the chart rule a term has a chart, an index and a vanishing pattern of the positive factors; its price depends only on this type and m. Group the pairs $`h<m`$ according to which types have price at most h. There are only finitely many groups. For each group and each vector of the basis of the resulting $`V_i(m,h)`$, express the vector as a finite linear combination over $`K_i`$ of evaluations at actual $`K_i`$-points of those types. All these points, coefficients, equalities and nonvanishings extend over one dense open in $`X_i`$. Every specialization into $`K_j`$ there is therefore an expression by allowed terms of the same price at **every** pair in its group. This proves (5).

## 3. One auxiliary curve for all the finitely generated fields

We need a smooth affine curve over $`\mathbf Q`$ with an étale coordinate u having the following properties:

* it has a rational point at $`u=0`$;
* every point over any of the listed $`K_i`$ has $`u=0`$;
* over any large field there is a point with $`u\ne0`$.

Here is a construction which avoids assuming that the points of a fixed small-genus curve over a function field are constant.

For each $`K_i`$ let $`E_i`$ be its number field of algebraic constants and take a transcendence basis $`x_1,\ldots,x_d`$. For each j let $`F_j`$ be the relative algebraic closure in $`K_i`$ of $`\mathbf Q(x_l:l\ne j)`$. Then $`K_i/F_j`$ is the function field of a smooth projective geometrically integral curve; let its genus be $`g_{ij}`$. Indeed $`K_i`$ is finite over $`\mathbf Q(x_1,\ldots,x_d)`$, and $`F_j(x_j)`$ is an intermediate field, so the constant extension defining $`F_j`$ has finite degree. The intersection of the $`F_j`$ is $`E_i`$: each corresponding partial derivation vanishes on $`F_j`$, and the common kernel of all derivations consists of algebraic constants, by extending any transcendental element to a transcendence basis. In dimension zero use $`K_i=E_i`$ directly.

Take a Fermat curve $`X^N+Y^N=Z^N`$ of genus $`(N-1)(N-2)/2`$ greater than one and than all the $`g_{ij}`$. Every $`K_i`$-point of this curve is constant over each $`F_j`$. Otherwise it gives a nonconstant rational map, hence a morphism, from the corresponding curve to the Fermat curve, impossible by [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B). Thus the point is over $`E_i`$, using coordinate ratios. By [Faltings, Theorem 7](https://pazuki.perso.math.cnrs.fr/index_fichiers/Faltings83b.pdf) the union of the resulting affine point sets for these number fields is finite up to the finitely many embeddings.

Let $`P_0\in\mathbf Q[X]`$ be the product of the distinct monic minimal polynomials of their affine X-coordinates. It is squarefree and has a simple zero at zero. On the affine Fermat curve take the open $`Y P_0'(X)\ne0`$ and put

```math
                                 u=P_0(X).
```

This is étale, the point $`(0,1)`$ remains, and the required properties follow, the last by density on the geometrically integral curve. Call this open curve C. On arcs in $`C(k[[t]])`$ the order of u can be any prescribed positive integer, by lifting at $`(0,1)`$. Its minimum finite order is either zero or one; denote this minimum by $`\eta_k`$.

## 4. Realizing the large profiles with a bounded delay

We construct chart data of [U](all-fields-all-powers.md), first for the labels (2) and then for the additional profiles. The chart calculation we will use is [U, (7)](all-fields-all-powers.md): a chart, regular output g and monomial M contribute the span of

```math
         w g(x),\qquad x\in X(k[[t]]),\quad w\in k[[t]],\qquad
                                  wM(x)\in(t^m),                               \tag{6}
```

together with the automatic precision module $`t^mU_{k[[t]]}`$. A finite cover by affine étale presentations always suffices. Localizations can be imposed by adjoining inverse variables, and a number field appearing as constants is an étale base over $`\mathbf Q`$. The products below use disjoint coordinates. Standard étale presentations on smaller opens give the square equations of [U, (1)](all-fields-all-powers.md); only the coordinates in the displayed monomials must be kept. Arcs centered in any one open factor through that open.

For a label of (2) use the variety Y over its number field E, the curve C and free coordinates $`z_1,\dots,z_r`$, with

```math
                      M=z^\alpha,\qquad g=u^D z^\beta v                       \tag{7}
```

for one large positive integer D. Cover **all** of Y, not just a dense open. For each embedding of E into k the label contributes nothing below m if there is no k-point on the corresponding Y. Otherwise it contributes precisely its vector at cost

```math
                              \min(m,\mu(m)+D\eta_k).
```

Each embedding into the arc ring is constant by separability. The lower bound on the price follows from the orders in (6); for equality take a constant point of Y, an arc realizing $`\eta_k`$, $`z_l=t^{n_l}`$ and w furnishing the automatic ticket. Thus the exact profile on large fields is W, and on **every** field the slow flags already agree with W. This last assertion follows either by taking slopes in a finite list of weighted spans or by the uniform delay D.

We may and do choose D so these contributions are contained in every prescribed $`V_i`$. Indeed for a contributing v over $`K_i`$ its slope in $`V_i`$ equals its slope in $`W_{K_i}`$ and hence is at most the slope of $`\mu`$. By (3) the excess of $`r_{i,v}`$ over $`\mu`$ is bounded above. There are finitely many such choices, and $`\eta_{K_i}=1`$.

## 5. Realizing the smaller profiles without changing the large ones

### 5.1. Regular bases and their derivatives

Fix i and work on $`\Omega_i`$ as in (5). Shrink to a nonempty affine open with étale coordinates $`x_1,\dots,x_d`$ for a transcendence basis. The partial derivatives $`\partial_l`$ are regular derivations there. Shrink again to ensure both of the following statements.

First, whenever $`L=V_i(m,h)`$ and $`L'=V_i(m,h+1)`$, each $`\partial_l B_L`$ is a regular linear combination of $`B_{L'}`$. This follows by (4) over the function field and clearing the finitely many denominators, as the pairs $`L,L'`$ have finite range. Iteration using the product rule shows that all iterated derivatives of a vector in $`B_L`$ of total order n are regular combinations of $`B_{V_i(m,h+n)}`$. In particular for an arc x over a listed $`K_j`$, and $`v\in B_L`$,

```math
                  [t^n]v(x)\in V_j(m,h+n).                                    \tag{8}
```

Indeed expand v in centered étale coordinates at the reduction of x. Only derivatives of order at most n enter this coefficient, evaluated at that point. Use (5) and nesting. In dimension zero this is just the assertion on the constant term.

Second, for **each** chosen basis vector v whenever $`v\in W_{K_i}(m,h)`$, express v over $`K_i`$ by the active label vectors of (2) at that cut. There are finitely many lists of active labels including their embeddings, since all embeddings land in the number field of constants. Include actual $`K_i`$-points of the corresponding Y's. Shrink so the expressions are regular and all those points extend to morphisms on the open. Then on any arc x over **any** k we have

```math
                       v(x)\in W_k(m,h)[[t]]                                  \tag{9}
```

for every such cut. In fact the embedding on each label field is constant, and reduction of the morphism gives the required k-point. Equation (9) controls the entire arc at the original cut, not merely with the loss n of (8). This uses the algebraic coefficient vectors in the large-field presentation.

### 5.2. Compulsory and optional tickets

For each vector v in the chosen bases, write $`r=r_{i,v}`$, of slope $`\delta`$. We recall the elementary calculation of [Q, §3](rational-jets.md), allowing $`r(1)=0`$. By (a) the cost starts at zero, jumps by zero or one and satisfies $`r(js)\le j r(s)`$, so $`r(s)\ge s\delta`$. Choose a period b in (3), enlarging by a multiple to make it divisible by all positive ticket sizes of (2), and put $`a=b\delta`$. Then

```math
                            v\in W_{K_i}(b,a).                                 \tag{10}
```

Indeed at level b each label attains its slope, using just an optimal ticket or the automatic ticket. The slow flag consists of the spans of labels of slope at most the indicated rate, with the full space at one. Now use (b).

Choose $`M_0\ge1`$ so $`r(m+b)=r(m)+a`$ for $`m\ge M_0`$. Use one list for each s as follows:

* $`1\le s<M_0`$: a compulsory ticket $`(s,r(s))`$;
* $`M_0\le s<M_0+b`$: the same compulsory ticket and an optional ticket $`(b,a)`$.

Compulsory means at least one use; the automatic ticket is always optional. With $`q\ge1`$ compulsory uses and l optional ones (zero for an early list), we have

```math
           r(qs+lb)=r(qs)+la\le q r(s)+la .
```

Surplus and automatic tickets preserve this inequality for the desired m, because the jumps are zero or one. Conversely every positive m has an attaining choice with $`q=1`$, using its own early list or the appropriate late residue. So the minimum across lists is exactly r.

If q can be zero, every individual list still costs at least the cost of v in $`W_{K_i}`$. The only new case uses the optional ticket alone, and (10), repeated by the multiple inclusion, gives exactly the needed inequality. The automatic ticket and surplus work as before. These elementary inequalities are also valid for the zero and unit slopes.

### 5.3. The additional charts

Use the shrunken open in $`X_i`$, the curve C, and in a late list a free variable z. The monomial and output for that list are

```math
              M=u^s z^b,\qquad g=u^{r(s)} z^a v(x),                             \tag{11}
```

omitting both z-factors for an early list. Here u is itself an étale coordinate, so the monomial is of the required kind.

At a listed $`K_j`$ every input arc has u of positive order. In (6), take $`q=\operatorname{ord}u`$, $`l=\operatorname{ord}z`$ and use the order of w to cover any remaining deficit. Infinite coordinate orders can be truncated at m, with the convention that a zeroth power is one. The scalar factor $`w u^{r(s)} z^a`$ has order at least $`r(m)`$. Apply (8) with the basis L containing v. More precisely, v may have come from a basis for **another** cut. For every pair consisting of a chosen v and any space $`V_i(m,h)`$ containing it, first express v as a regular linear combination of that space's basis after one further finite shrinking. The same derivative argument then proves (8) for v whenever it belongs to that space. Thus the whole output is in the required relation module over $`K_j`$, including when $`j=i`$.

Conversely at $`K_i`$ use the constant arc at the generic point of the open. This is a $`K_i`$-point and remains available after every shrinking. Set $`u=t`$, lift on C, and take $`z=t^l`$ when needed. The attaining choices of §5.2 give $`t^{r(m)}v`$ at each positive m. Taking all the finite bases gives the whole prescribed relation module.

At any other field k, we may only infer $`q\ge0`$. The last inequality of §5.2 still puts v in $`W_{K_i}(m,h)`$ for h the scalar order capped at m. Apply (9) to see that the additional charts contribute only within $`W_k`$, even if the center of x is not generic. In particular they do not change a single large-field cut.

Let the resulting chart profiles on all fields be $`V'_k`$. They satisfy

```math
              V'_k(m,h)\subseteq W_k(m,h)\subseteq V'_k(m,h+D)
```

by §4 and (9). They agree exactly with the listed profiles and the large profiles. Since (2) is unchanged under Laurent extension, the slow flags of $`V'`$ satisfy [U, (4)](all-fields-all-powers.md) on every field. Its rational level-one space is zero, and the prescribed mixed comparisons, if present, hold at the unchanged large fields $`\mathbf Q_p`$. The joint realization theorem [U](all-fields-all-powers.md) now gives the desired integral H with all the asserted Smith choices.

## 6. The two extra conditions are independent

In both examples prescribe the full relation spaces at all large fields (one label per ambient basis vector, over a rational point at price zero). All power diagrams may be taken zero, since the full large profile satisfies both comparisons and the zero diagrams pass the integral criterion with arbitrary free A. For $`h\ge m`$ always take the full space.

**Specialization cannot be replaced by embeddings.** Let $`A=\mathbf Z`$ and prescribe $`V_{\mathbf Q}(m,0)=0`$ at positive m, full spaces for $`h\ge1`$. Over $`\mathbf Q(x)`$ prescribe full spaces everywhere. All costs, slopes, derivations and embedding inclusions are allowed: there is no embedding $`\mathbf Q(x)\to\mathbf Q`$. But every open in the affine line contains rational points, so (5) fails at $`(1,0)`$. More generally when a model of K has dense rational points, (5) and inclusion under $`\mathbf Q\hookrightarrow K`$ force every specified K-cut to be extended from the rational one. Indeed rational linear forms killing the rational cut vanish on the specialized basis on a dense set, hence at the generic point.

**A moving line.** Let X be the smooth projective curve with affine equation

```math
                         y^2=x^5-x-1,\qquad K=\mathbf Q(X).
```

The polynomial is squarefree by reduction modulo 5, and the double cover has genus two by its six simple branch points. Every nonconstant K-point of X is given by a rational self-map over $`\mathbf Q`$; it is an automorphism by Riemann–Hurwitz and fixes the function x. To check the last assertion, the differential basis $`dx/y,x\,dx/y`$ gives the canonical map x. Both differentials are regular by the local parameters at branch points and infinity and are independent. Thus the automorphism descends to a rational fractional linear transformation preserving the branch set. Infinity is the only rational branch point by the rational root test. The transformation is therefore affine; the sum of the five finite roots forces translation zero, and their nonzero product forces the fifth power of the multiplier to equal one. Hence x is fixed. Remove the finitely many rational points, by Faltings, and the pole of x. A K-point on this open can only have the original x-coordinate.

Take $`d\ge2,\ A=\mathbf Z^{d+1}`$, and put

```math
             v=(1,x,\dots,x^d),\qquad
                L_h=\operatorname{span}_K\{v,\partial_x v,\dots,\partial_x^h v\}
                                    \qquad(0\le h\le d).
```

Here $`\partial_x`$ denotes the unique extension of ordinary differentiation to K. Prescribe, for $`h<m`$,

```math
  V_{\mathbf Q}(m,h)=
          \begin{cases}0&h<d,\\ U_{\mathbf Q}&h\ge d,\end{cases}
           \qquad V_K(m,h)=L_{\min(h,d)} .                                    \tag{12}
```

The rational cost is $`\min(m,d)`$ on nonzero vectors. On K each nonzero vector costs $`\min(m,l)`$ where l is its first index in the flag. All have slope zero. The derivative test holds by construction, and (5) follows from the open just chosen and the invariance of x; the rational-to-K inclusions hold as well. Thus (12) occurs on one integral table. The first $`h+1`$ columns of the derivative array give a triangular minor with nonzero factorial diagonal, so $`L_h`$ has dimension $`h+1`$. Moreover this is the **smallest** possible relation flag above the given moving line, because (4) forces each successive derivative.

In contrast take the identical data but keep only $`L_0`$ for every $`h<\min(m,d)`$ over K, using the full space from d onward. Each individual cost is still allowed and (5) is unchanged in substance. But at $`m=2`$ the derivative of v is missing at $`h=1`$. These data cannot be realized. Thus even in transcendence degree one, generic specialization by itself is not enough.

**Dependencies.** [U](all-fields-all-powers.md) for the joint chart theorem; [T](large-field-jets.md) for large fields and the Laurent saturation; [A](global-power-diagrams.md) for the integral criterion; [Q](rational-jets.md) for the compulsory ticket calculation.
