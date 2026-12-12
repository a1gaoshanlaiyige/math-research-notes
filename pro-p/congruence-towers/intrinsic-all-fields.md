# An intrinsic criterion for all fields: finite costs, ultraproducts and one derivative

*Research manuscript.*

> **导读**　现在对每个零特征域都给定每一级的答案。无需先猜一张交换子表，也无需预先提供任何代数簇或坐标图。充要条件直接说在这族答案上：全体向量只出现有限种费用曲线；关系随域嵌入传递，与超积相容；求一次导数至多多付一阶；放大至 Laurent 级数域后，斜率不变且能取到。证明的关键是把 Laurent 域里的一个证人变成一条过原域有理点的光滑曲线。曲线的中心和中心之外，恰好分别执行强制票和可选票。第 7 节给出拆开这些条件的例子。

## 1. The criterion

Let A be a finitely generated abelian group, $`U=A/A_{\rm tors}`$. For **every** characteristic-zero field k and all $`m,h\in\mathbf N=\{0,1,\dots\}`$, give a subspace

```math
                           V_k(m,h)\subseteq U_k .
```

Here $`U_k=U\otimes k`$. We ask for one finitely generated torsion-free class-two nilpotent H with $`A=B(H)`$, its second integral homology modulo classes from commuting pairs, realizing all these subspaces as follows. Use the commutator $`\gamma:\Lambda^2(H/Z(H))\to Z(H)`$. Over $`k[t]/t^m`$ take the kernel of this alternating map modulo the span of the decomposable elements in the kernel. Then $`V_k(m,h)`$ consists of the v for which $`t^h v`$ maps to zero in that quotient, using the marking from the integral cycles. It is a space of **relations**. This is the exterior commuting quotient of [U, §1](all-fields-all-powers.md), with the convention that the quotient at $`m=0`$ is zero.

For $`v\in U_k`$ write $`r_{k,v}(m)`$ for the least h containing v. Cost of zero is zero. Use the following five tests.

**I. Order and scaling.** Require $`V_{\mathbf Q}(1,0)=0`$. The spaces increase with h, decrease with m, are full for $`h\ge m`$, and satisfy

```math
     V_k(m,h)\subseteq V_k(m+1,h+1),\qquad
     V_k(m,h)\subseteq V_k(jm,jh)\quad(j\ge1).
                                                                                \tag{1}
```

**II. Finite costs with translated tails.** Across all k and v only finitely many different integer-valued functions $`r_{k,v}`$ occur. For each r there are integers $`b>0,\ 0\le a\le b`$ such that

```math
                r(m+b)=r(m)+a\quad(m\gg0),\qquad
                \delta(r)=\lim_{m\to\infty}r(m)/m=a/b .                        \tag{2}
```

This is finiteness of the *scalar functions*, not a finiteness assertion about fields of definition of individual subspaces.

**III. Field behavior.** Membership in a subspace is preserved by every field embedding. At each fixed cut $`m,h`$ it commutes with field ultraproducts: for any ultrafilter $`\mathscr U`$ on an index set, fields $`k_i`$ and vectors $`v_i`$,

```math
         [v_i]\in V_{\prod_{\mathscr U} k_i}(m,h)
              \ \Longleftrightarrow\
                      \{i:v_i\in V_{k_i}(m,h)\}\in\mathscr U.                   \tag{3}
```

Represent the vectors in any fixed integral basis. No variable-length truncation rings or nonstandard indices occur in (3).

**IV. Differentiation.** For every $`\mathbf Q`$-derivation $`\partial:k\to k`$, acting on coefficients in U,

```math
                    \partial V_k(m,h)\subseteq V_k(m,h+1).                     \tag{4}
```

**V. Laurent slopes.** Put $`V_k^{\le\lambda}=\{v:\delta(r_{k,v})\le\lambda\}`$, which is a subspace by I and II. Require

```math
               V_k^{\le\lambda}\otimes_k k((u))
                       = V_{k((u))}^{\le\lambda}
                 \quad(0\le\lambda<1,\ \lambda\in\mathbf Q).                   \tag{5}
```

Over every $`k((u))`$ each slope is attained: $`r(s)=s\delta(r)`$ for some positive s. No such attainment is imposed over k itself.

**Theorem.** Tests I–V are necessary and sufficient. One may take $`H'=Z(H)`$. Equivalently one may replace test III by the requirement that each cut be given over all fields by existence of a solution of a finite system of polynomial equations over $`\mathbf Q`$, with the vector as the free input.

If the marked diagrams of **all** finite power quotients are also prescribed, add exactly the integral and mixed comparison tests of [U, §1](all-fields-all-powers.md): the integral criterion of [F](frobenius-profiles.md), equality with the weighted integral flags at every level for almost every prime, and equality of the slow flags at every prime. These use only the given spaces at the rational local fields $`\mathbf Q_p`$ and the given marked diagrams. The Smith multiplicity conclusions of [U](all-fields-all-powers.md) remain unchanged.

The content is the converse without an input list of varieties, étale charts or weights. This does not give a procedure for recognizing a family specified by an arbitrary oracle.

### 1.1. Necessity

The diagonal conditions follow by multiplying one input by t and by the substitution $`t\mapsto t^j`$; a rational commuting pair clears denominators. Finite cost types and translation are [U, §2](all-fields-all-powers.md), from finite selection of centered Taylor coefficients. Field embeddings preserve the decomposable relations. At a fixed m one tests membership in a span over k in a fixed finite-dimensional space: expand over k in the t-coordinates, using all powers $`t^i`$, $`0\le i<m`$, of the allowed commuting wedges. One needs at most the ambient dimension many generators. The commutation equations and the prescribed linear combination are polynomial, so (3) follows also directly by combining solutions and choosing representatives.

Applying $`\exp(t\partial)`$ as a coefficient substitution in the truncated ring and separating coefficients by the scalings $`t\mapsto ct`$ for rational $`c\ne0`$ gives IV, as in [V, §2](specialization-and-differentiation.md). Finally [T, Theorems A,B](large-field-jets.md) gives V: a Laurent series field is large, so its costs have a finite ordinary ticket description. Every such cost attains its slope on a common multiple of the ticket sizes, and taking finite weighted spans preserves that property. Mixed necessity is [U](all-fields-all-powers.md).

## 2. An elementary finite-witness argument

We give the equivalence concerning III without needing an abstract preservation theorem. For a relation $`R(k)\subseteq k^d`$, suppose it is preserved under embeddings and satisfies (3). Take $`v\in R(k)`$. Name the elements of k by constant symbols and consider their field diagram: all valid polynomial equalities and inequalities with rational coefficients on these constants, specifying also the entries of v.

Some finite fragment already forces membership in R in every characteristic-zero field in which that fragment is satisfied. Otherwise, for each finite fragment choose an interpretation with the specified tuple outside R. Index by the finite fragments and take an ultrafilter containing each cone of fragments extending a given one, possible by the finite intersection property. Use arbitrary values for constants not mentioned. The map from k given by the interpreted constants in the ultraproduct is a field embedding, since every field identity, inverse and required inequality holds on a cone. Preservation forces membership there and the ultraproduct equivalence denies it.

Quantify the remaining finitely many constants in such a fragment, and turn each inequation into an equation by adding an inverse variable. The resulting existential polynomial condition, now over $`\mathbf Q`$, is sufficient for membership and holds at the original tuple. The set of all such sufficient formulas covers R. A finite subcollection covers: otherwise take tuples in R avoiding each finite subcollection and the same ultrafilter on finite subcollections. The product tuple is in R but avoids every formula, since truth of any one existential polynomial formula is equivalent to truth on a set in the ultrafilter. This last equivalence follows by combining witnesses in one direction and reading their coordinates in the other. A finite disjunction can be written by polynomial equations, for instance by zero-one selectors with sum one. This proves the desired representation; its converse is immediate.

By II only finitely many distinct cuts are needed **as relations on varying fields**. Indeed a cut is specified by the subset of the finite cost family lying at or below h at m. Thus we can work with a finite list of the polynomial conditions just obtained.

## 3. Generators with a specified upper cost

Let $`\mathscr R`$ be the finite family of nonzero-vector costs, including the identically zero cost if realized by a nonzero vector. For each $`r\in\mathscr R`$ define

```math
          S_r(k)=\{v\in U_k:r_{k,v}(m)\le r(m)\ \text{for every }m\}.
```

This is a finite intersection of cuts by §2, hence has a finite polynomial description. In particular there is an affine scheme $`X_r`$ of finite type over $`\mathbf Q`$ with a regular vector function v such that

```math
                            v(X_r(k))=S_r(k)                                   \tag{6}
```

for every k: include the witness variables. We do not claim that a projection of k-points is the set of k-points of its geometric image.

We will construct finitely many étale charts for each r that generate every vector of (6) by level $`r(m)`$ at every m, and never generate anything forbidden. This suffices since each actual vector belongs to its own $`S_r`$. If the slope is one, I gives $`r(m)=m`$ everywhere (see §5) and that cost adds nothing below the automatic precision.

### 3.1. Spreading a coefficient estimate

Let X be a smooth integral variety over $`\mathbf Q`$ with function field F, and q a regular vector on some open. On shrinking to a nonempty open there is an estimate **simultaneous in all fields and cuts**:

```math
 \begin{split}
 q_{\rm gen}\in V_F(m,h)\quad\Longrightarrow\quad
            [t^n]q(x(t))\in V_k(m,h+n)
       \quad(n\ge0,\ x(t)\in X(k[[t]])\text{ on that open}).                    \tag{7}
 \end{split}
```

To see it, choose étale coordinates, and bases of the finitely many $`V_F(m,h)`$. By §2 keep one set of actual polynomial witnesses for each membership of these basis vectors in the cuts of which they are bases. There are only finitely many different cut relations, even if different relations have the same value over F. These witnesses extend over a common open, so at any point over any k the basis columns specialize into the required spaces.

In the function field express q in the relevant bases for every cut containing it. By IV express the partial derivatives of each basis in the bases one level higher in h at the same m. Shrink so all these coefficients are regular, possible because there are finitely many pairs of bases. Since the coordinate derivations are regular on an étale chart, the product rule now puts **every** iterated derivative of order j of q into the regular span of the corresponding bases at $`h+j`$. Expand q in centered étale coordinates along the given arc. Its coefficient of order n uses only derivatives of orders at most n evaluated at the center; the characteristic is zero. The specialized bases and nesting give (7). No assumption about extending a derivation through the specialization is made.

## 4. Turning one Laurent witness into a switch

Here is the geometric part of the proof. Let X be a smooth integral variety over $`\mathbf Q`$ with function field F. Suppose a given vector $`v\in U_F`$ belongs, after extension, to $`V_{F((u))}(b,a)`$ for fixed $`b>0,\ 0\le a<b`$. Then, after shrinking to a smooth affine open of X where v is regular, there exist a smooth integral variety Y over that open, a section s and a regular coordinate z with the following properties:

1. $`Y\to X\times\mathbf A^1,\ y\mapsto(\pi(y),z(y))`$ is étale, and $`z(s(x))=0`$.
2. At the generic point of Y the pulled-back vector v belongs to $`V_{\mathbf Q(Y)}(b,a)`$.
3. Estimate (7) over X holds for v, and over Y it holds for the pulled-back v at every arc whose center has $`z\ne0`$.

The section is essential: a point only after extending the coefficient field would not allow arbitrary prescribed positive orders over the original field.

**The curve over F.** Take the witness scheme over F of the membership in (b,a), by §2 with the input v substituted. It has an $`F((u))`$-point. Take the reduced closure of the image of that point, so the induced point on this integral subvariety is generic. Choose a smooth projective model with a dense open mapping into the witness scheme, by projective closure and resolution in characteristic zero as in [T, §3](large-field-jets.md). The Laurent point at the generic point lifts to the model, and specializes by properness to an F-point y. In dimension zero this gives an actual F-witness, and one may use the affine line with the constant witness. Otherwise choose étale parameters centered at y.

There is a smooth integral curve through y, étale over a line near y, whose generic point is in the witness open. Indeed choose a nonzero regular function in a neighborhood of y vanishing on its complement, or the constant one when appropriate. In the completed regular local ring look at its first nonzero homogeneous term. Choose a direction over the infinite field F not killing this term. Pull back the line in that direction through the origin in the parameter space; the component at y is smooth of dimension one and the function is nonzero on its germ. Retain a smooth integral open of that curve containing y, étale over the line, with coordinate z vanishing there. The generic witness belongs to its function field. The argument used that the regular local ring injects into its completion. It did not require approximation of an arbitrary Laurent series by a rational function.

**Spreading with the section retained.** Spread this curve, its point, the étale map and the generic witness over a nonempty open of X. Concretely take an affine neighborhood of the distinguished point on the curve, spread its equations over a localization of the base and take the reduced scheme-theoretic closure of the curve in this ambient model, not its normalization. The resulting integral model has the same generic fiber. The point gives a section after shrinking the base. The étale locus contains the generic fiber after our choice of neighborhood; keep this open and the section. The witness at the generic point is unchanged, which proves 2. We may first arrange (7) on X by §3.1.

Over Y obtain a dense open for (7) by §3.1 again. From the closed complement remove from Y all its irreducible components **not contained in** $`z=0`$. This keeps the distinguished point of the generic fiber: on that integral curve the bad set is finite, and any horizontal bad component through the distinguished point generically is the closure of that point, necessarily contained in $`z=0`$. Vertical components miss the generic fiber. Shrink X further so the section remains, and use this resulting Y. Every arc centered where z is nonzero now satisfies (7) for the function field of Y. This proves the three properties. All these operations may be made on affine neighborhoods after shrinking the base, and finitely many ordinary affine étale presentations suffice.

## 5. Compiling the intrinsic data

### 5.1. One compulsory ticket, one optional ticket

By I,

```math
   r(0)=0,\quad r(m+1)-r(m)\in\{0,1\},\quad r(js)\le j r(s)
                                      \quad(j,s\ge1).                           \tag{8}
```

Taking the limit in the last inequality gives $`r(s)\ge s\delta(r)`$. This proves the assertion in §3 about slope one. Choose b a common multiple of all the translation periods in II, and also of one attaining index for every cost function in the family that attains its rate at any positive level. Attainment passes to all multiples by (8). For a fixed r of slope less than one let $`a=b\delta(r)`$ and take $`M_0\ge1`$ such that translation by $`(b,a)`$ holds starting at $`M_0`$.

Use the following finite alternatives, each with a compulsory ticket of size s and price $`r(s)`$:
* $`1\le s<M_0`$: no other ticket except the automatic unit at price one;
* $`M_0\le s<M_0+b`$: also allow a ticket of size b and price a.

With $`q\ge1`$ compulsory tickets and $`l\ge0`$ optional tickets (zero in the first case), (8) and translation give

```math
 r(m)\le r(qs+lb)+(m-qs-lb)_+
                \le q r(s)+la+(m-qs-lb)_+.                                   \tag{9}
```

If $`l>0`$, translation applies since $`qs\ge M_0`$. For each $`m>0`$ there is equality with $`q=1`$ and $`m=s+lb`$: for large m take the representative s in the second interval congruent to m modulo b.

Why not always allow $`q=0`$? An optional ticket used by itself could attain a rate that is not attained in the given field. This is the reason for the switch.

### 5.2. Charts on a dense open

Take an integral component of $`X_r`$ in (6), with reduced structure, and a dense smooth open X in it with étale coordinates. Write F for its function field. The regular vector v at the generic point has cost at most r. Over $`F((u))`$ its cost therefore has rate at most $`a/b`$, attained at b by V and the choice of b. Thus the hypothesis of §4 holds. Take X shrunk and Y, z, s as there; below denote the section by $`\iota`$, to keep s for a ticket size.

For each alternative of §5.1 use Y, with an extra free affine coordinate y in the second case. The monomial and output vector in [U, (7)](all-fields-all-powers.md) are

```math
           M=z^s y^b,\qquad
           g=z^{r(s)} y^a\,v\circ\pi,                                         \tag{10}
```

omitting both y-factors in the first case. The coordinates on X, the coordinate z, and y when present are étale coordinates on the chart. Use finitely many affine standard étale neighborhoods so that the section is still covered; restriction to an open containing the center of an arc retains the arc. Thus these are charts of the form [U, (1)](all-fields-all-powers.md).

At $`m>0`$ take any chart arc over $`k[[t]]`$ and any $`w\in k[[t]]`$ with $`wM\in t^m k[[t]]`$. Let q and l be the orders of z and y, truncated at m, putting l zero if y is absent. Then

```math
          \operatorname{ord}_t(w z^{r(s)}y^a)
                      \ge q r(s)+la+(m-qs-lb)_+.                               \tag{11}
```

This includes zero coordinates, with exponent zero interpreted as the constant one.

If $`q\ge1`$, the right side is at least $`r(m)`$ by (9). On the base X apply (7) to v at $`(m,r(m))`$. After multiplication by this scalar, every coefficient at order h belongs to $`V_k(m,h)`$.

If $`q=0`$ and y is absent, the scalar has order at least m. In the other case the center in Y has $`z\ne0`$, and its generic vector belongs to the cut $`(b,a)`$ over $`\mathbf Q(Y)`$. By I it belongs there also at

```math
                       (m,\,la+(m-lb)_+) .
```

For $`l=0`$ this is automatic. For positive l first apply the multiple rule, then nesting or the diagonal rule. Apply (7) on Y at **this last cut**, and use (11). The coefficient assertion follows again. The order of operations matters: multiplying the level *after* differentiating might multiply a derivative loss by l.

Conversely take any $`x\in X(k)`$. For each m choose s and l giving equality in §5.1. Use the constant base arc x and $`z=t`$, with the lift to Y centered at $`\iota(x)`$ given by formal étaleness. Use $`y=t^l`$ when present, and $`w=1`$. This gives exactly $`t^{r(m)}v(x)`$ with M of order m. In particular there is no enlargement of k in realizing the equality.

### 5.3. Completion

Repeat on the reduced closed complement of the dense opens used on the components, taking the opens away from component intersections if necessary. Noetherian induction gives finitely many charts. Every point over every k is covered by one of the resulting strata. The inclusions just proved give equality in [U, (7)](all-fields-all-powers.md) with the prescribed coefficient modules $`\sum_{h=0}^m t^h V_k(m,h)[[t]]`$, by (6). Thus [U, (3)](all-fields-all-powers.md) holds. Its other requirements are exactly I at the rational cut, (5), and the indicated additional mixed tests when prescribed. The theorem follows.

## 6. How few fields need testing?

Here is a useful supplementary fact that does not require any jets. Call a subspace assignment D **existential** if it has the polynomial description of §2. For every such D there is a finite list of smooth projective geometrically integral varieties $`Y_i`$ over number fields $`E_i`$, with vectors $`d_i\in U_{E_i}`$, giving

```math
 \begin{split}
 \widetilde D_k
   &=\sum_{\substack{i,\ \sigma:E_i\hookrightarrow k\\
                              Y_i^\sigma(k)\ne\varnothing}} k\,\sigma(d_i),\\
 D_{k((u))}&=\widetilde D_k\otimes_k k((u)).
 \end{split}                                                                  \tag{12}
```

Moreover $`D_k\subseteq\widetilde D_k`$, with equality over every large field k, and $`\widetilde D`$ is itself existential. Here a field is large in the sense of [T, §1](large-field-jets.md): rational points are Zariski dense on any smooth geometrically integral variety with a rational point.

Indeed, stratify the reduced affine witness scheme for D into smooth integral locally closed pieces. For such a piece use its field E of algebraic constants in the function field. This is a number field, the constants are regular by normality, and the piece over E is geometrically integral by regularity of the function field extension. Take a smooth projective model over E containing the piece as a dense open, by resolution away from the smooth locus. Use a basis over E for the linear span of the output on the piece, equivalently the space cut out by all constant linear forms vanishing identically there. These linear identities commute with base extension, by flatness on an affine open. Over any large extension field with the chosen embedding of E, a point on the projective model gives dense points of the open and hence the entire indicated span. The converse is immediate since each witnessed vector comes from such a piece. This argument applied to the large field $`k((u))`$ gives (12): its algebraic constants are those of k and points on a proper variety over k specialize to k-points. A finite list of point and span tests is existential, using affine charts and equations for the embeddings. Inclusion follows by extension to the Laurent field. This proves the fact.

Under I–III one need only test IV and V at **finitely generated** fields k (in V, comparing them with their Laurent extensions). For IV, place a vector and its finite witnesses in a finitely generated subfield F. A derivation of k restricts on F to a k-linear combination of the partial derivatives on F for a transcendence basis, by separability. Apply IV over F to the partial derivatives, and extend the resulting inclusions to k.

For V, the slope cut $`V^{\le\lambda}`$ itself equals a single finite cut, uniformly over all fields, by II: choose m so large that the costs of larger slopes are strictly separated from the costs of slopes at most $`\lambda`$, and choose a threshold between the two integer ranges. Empty sides can be handled by the zero or full subspace. Write D for this cut. By (12), (5) says exactly $`\widetilde D_k=D_k`$. It suffices to test the reverse inclusion over finitely generated subfields since every membership in $`\widetilde D_k`$ has a finite witness. Likewise take the common b of §5.1. For each possible rate $`\lambda`$, attainment on the Laurent field is exactly the collection of inclusions

```math
             \widetilde{(V^{\le\lambda})}_k
                          \subseteq \widetilde{V(b,b\lambda)}_k .
```

Both sides are existential, so again it suffices to test those fields. The slope one requires no test. In particular two families satisfying III and agreeing over all finitely generated fields agree everywhere, by descent of witnesses. This assertion uses all finitely generated fields, not a bound on their transcendence degrees.

## 7. Separating the tests

For rank one it suffices to give the cost r of nonzero vectors. Use the full space at and above $`r(m)`$ and zero below. Write $`\iota(m)=m`$ and $`o(m)=0`$. Each failure below leaves the other displayed tests in force.

* **No uniform finiteness.** In a field containing a square root of a rational prime, let p be the least such prime and take $`r(m)=m-\lfloor m/p\rfloor`$. In the remaining fields use $`\iota`$. Each fixed cut below m asks for a square root of some prime at most $`m/(m-h)`$, hence is existential. Laurent extension changes none of these roots. The costs obey (8) and attain their rates. Infinitely many occur, already over the quadratic fields $`\mathbf Q(\sqrt p)`$.
* **No translated tail.** In all fields take $`r(m)=\lceil m/2\rceil`$, except add one at $`m=2\cdot3^j,\ j\ge0`$. The jumps are zero or one. A nonexceptional even positive m has only nonexceptional multiples. For odd m the rounding surplus multiplied by any $`j\ge2`$ pays for the possible extra one at an even multiple. This proves (8), including the immediate exceptional case. The slope is attained at four. A translated tail would have an even period and make the exceptional set eventually periodic, contrary to its unbounded gaps.
* **Ultraproducts.** Use o if the field contains a square root of some rational prime and $`\iota`$ otherwise. The other tests hold, including preservation under embeddings, but a nonprincipal ultraproduct of the fields $`\mathbf Q(\sqrt p)`$ over the primes contains none of the required roots. Conversely using o exactly when the field contains $`\sqrt2`$ but does not contain a square root of $`-1`$ preserves the ultraproduct equivalence but fails preservation under embeddings.
* **Derivatives.** Let X be the genus-two curve $`y^2=x^5-x-1`$ of [V, §6](specialization-and-differentiation.md), let $`X^\circ`$ be the complement of its finitely many rational points in the smooth projective curve, and put

```math
                   L_k=\langle (1,x(P)):P\in X^\circ(k)\rangle_k .
```

Use $`U=\mathbf Z^2`$, the subspace $`L_k`$ for $`h<\min(2,m)`$ and the full space otherwise. This is existential. All rates are zero; over a Laurent field the curve has dense points since it has the rational point at infinity, so all directions have cost zero there. But over $`K=\mathbf Q(X)`$ the space $`L_K`$ is precisely the moving line through $`(1,x)`$, as proved in [V, §6](specialization-and-differentiation.md). Its derivative $`(0,1)`$ is missing at $`(2,1)`$.
* **Equality of slow flags.** With the same curve take rank one, cost o if $`X^\circ(k)\ne\varnothing`$ and $`\iota`$ otherwise. This is existential, but the rate goes from one to zero on passing from $`\mathbf Q`$ to $`\mathbf Q((u))`$.
* **Attainment.** Taking $`r(m)=\min(1,m)`$ in all fields preserves all slow flags but never attains rate zero on a positive level.
* **Multiples.** In fields containing $`\sqrt2`$ take $`r(m)=\lfloor m/2\rfloor`$, elsewhere $`\iota`$. This respects all the other conditions and attains the slope at two, but at $`(1,0)`$ in the former fields the implication to $`(2,0)`$ fails.

**Dependencies.** [U](all-fields-all-powers.md) gives the integral and formal realization theorem with chart data. [T](large-field-jets.md) gives the Laurent and large-field results. [V](specialization-and-differentiation.md) supplies the genus-two example and the derivative necessity. The compilation in §§3–5 needs no effectiveness of moving from an abstract family satisfying (3) to equations.
