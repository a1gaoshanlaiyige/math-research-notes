# Schur multipliers of scaled Lie modules with torsion

*Research manuscript, 12 December 2026. A free-source calculation rather than a logarithm of a Schur extension. No claim of priority.*

## 1. The statement

Let $`O=\mathbf Z_p,\ c=p^a`$, with $`a\ge1`$ at odd p and $`a\ge2`$ at two. Let L be a Lie algebra over O, finitely generated **as a module**. Arbitrary module torsion is allowed. Write $`L^{(c)}`$ for the same module with bracket $`c[-,-]`$. Write $`G=G_c(L)`$ for L with the integral power-series law

```math
                   g(X)g(Y)=g(\operatorname{BCH}(cX,cY)/c).
```

The division is performed on the universal coefficients before evaluation. In particular this is **not** the group on the image $`cL`$ if L has torsion.

Put

```math
 \begin{gathered}
 W=\bigwedge\nolimits_O^2 L,\qquad
 \partial(X\wedge Y)=[X,Y],\qquad Z_c=\ker(c\partial:W\to L),\\
 d(X\wedge Y\wedge T)=X\wedge[Y,T]+Y\wedge[T,X]+T\wedge[X,Y],
                 \qquad D=\operatorname{im}d .
 \end{gathered}
```

Use continuous homology for G. On the Lie side the convention is the ordinary exterior Chevalley–Eilenberg complex, not a derived replacement for nonflat modules. Write $`B`$ for the homological quotient by the closed span of commuting-pair classes on either side. Then:

**Theorem.** For all such L, without a nilpotency-class bound,

```math
 \boxed{\qquad H_2^{\rm cts}(G,O)\simeq Z_c/cD
                 =H_2^{\rm CE}(L^{(c)},O).\qquad}                       \tag{1}
```

At odd p the comparison is natural for Lie maps, takes each commuting symbol to its wedge, and induces the same comparison of B. At two the comparison depends on a basis of $`L/2L`$. Choose one given by cyclic summands of L, including free summands; let $`(b_i)`$ be its vectors. Over $`\mathbf F_2`$ set

```math
   Q(v)=\sum_{i<j<k}v_iv_jv_k\,b_i\wedge b_j\wedge b_k,\qquad
             \Omega(v,w)=Q(v+w)+Q(v)+Q(w).
```

Set $`e=c/2`$ at two and use $`e=0`$ for odd p in formulas with binary errors. Expressions $`e\,d\Omega`$ mean use arbitrary lifts of the exterior triples and reduce modulo $`cD`$. Do not compute the correction merely in $`W/2W`$.

The elements $`g(X),g(Y)`$ commute precisely when $`c[X,Y]=0`$. The commutator J of their lifts in the Hopf extension corresponds under (1) to

```math
         X\wedge Y+e\big((X+Y)\wedge[X,Y]+d\Omega(\bar X,\bar Y)\big)
                                                          \bmod cD .    \tag{2}
```

The first correction in parentheses need not be zero in (1). The formula for B simplifies:

```math
 \boxed{\quad
 B(G)=Z_c\big/\left(cD+
       \left\langle X\wedge Y+e\,d\Omega(\bar X,\bar Y):
                                     c[X,Y]=0\right\rangle_O\right).
 \quad}                                                               \tag{3}
```

In contrast, $`B(L^{(c)})`$ omits the binary correction. The precise naturality defect at two is given in §7.

For example, take a free lattice $`L_0`$ and $`L=L_0/p^jL_0`$. With $`W_0,D_0,\partial_0`$ on $`L_0`$ and $`m=(j-a)_+`$, (1) is

```math
 \frac{\{u\in W_0:\partial_0u\in p^m L_0\}}
             {p^j W_0+c D_0}.                                         \tag{4}
```

In (3) the commuting condition is now $`[X,Y]\in p^m L_0`$, not exact commutation. In particular these are formulas for the entire finite congruence tower and not just its inverse limit. If $`m>0`$, the span in (3) contains $`p^mW_0`$ modulo the denominator of (4). For $`m=0`$ both groups being compared in (3) are abelian and B is zero.

The main issue is that a Lie presentation kernel R may be nonsaturated, so a low wedge with one leg in R need not determine a relative bracket modulo $`c[\mathfrak f,R]`$. We instead construct the entire commutator group **before** taking the relative quotient.

## 2. Free variables and operations

Take a minimal list of cyclic generators of L and the restricted p-adic completion

```math
              \mathfrak f=\widehat{\bigoplus}_{j\ge1}
                                    {\rm Lie}_j(O^r)
```

of the ordinary free Lie algebra on that list. The completion is p-adic: coefficients tend to zero, and modulo p one gets the polynomial free Lie algebra, not formal series in bracket degree. This source is complete but generally not compact. It maps continuously onto L with kernel R. Write $`V=\widehat{\bigwedge}^2\mathfrak f`$ for the p-adically completed exterior square, $`\partial_f:V\to\mathfrak f'`$ for bracket, and $`D_f`$ for the closed span of Jacobi boundaries. The closed derived algebra $`\mathfrak f'`$ consists of degrees at least two. We shall use

```math
                V/D_f\simeq\mathfrak f',\qquad
                        D_f\cap cV=cD_f .                                \tag{5}
```

Indeed bracket is split surjective on modules by taking a bracket expression for each homogeneous Hall basis term, extended p-adically. Adjoin $`V/D_f`$ as a central summand to $`\mathfrak f`$ using the exterior bracket as second component. Jacobi holds by construction. Sending the free letters into this central extension and extending continuously gives the inverse on the derived algebra, by checking brackets and taking the closure. Torsion-freeness of $`\mathfrak f'`$ gives the second assertion. The identical argument works modulo p.

Here and below write $`g(X)`$ for an element in the appropriate scaled group and use commutator convention $`[x,y]=xyx^{-1}y^{-1}`$. In homogeneous degree n the p-denominators of the associative coefficients of the BCH logarithm and the commutator logarithm have valuations bounded respectively by

```math
                 \lfloor(n-1)/(p-1)\rfloor,\qquad
                 \lfloor(n-2)/(p-1)\rfloor .
```

Indeed use $`v_p(k!)\le(k-1)/(p-1)`$ for positive k and $`v_p(k)\le(k-1)/(p-1)`$ in the logarithm. For the latter estimate start with
$`(e^X e^Y-e^Y e^X)e^{-X}e^{-Y}`$, where the first factor contains only mixed terms. The bounds hold in Lie coordinates by the integral unit triangularity of Lyndon brackets. Thus $`g(X)g(Y)`$ has input $`X+Y\bmod p`$, and

```math
                   [g(X),g(Y)]=g(c\,T(X,Y)),\qquad
              T=[X,Y]+e[X+Y,[X,Y]]+\text{terms in }c                    \tag{6}
```

where the last terms are universal Lie monomials of length at least three with coefficients divisible by c, tending to zero p-adically. At two the displayed length-three term is the entire cubic contribution. At odd p it is included in the last terms. Similarly the product input is $`X+Y+e[X,Y]\bmod c`$. These assertions follow immediately from the bounds after scaling, with the quadratic and cubic coefficients computed by expanding $`\operatorname{BCH}(\exp(\operatorname{ad}X)Y,-Y)`$ for the commutator.

All universal identities evaluated here first hold over the free torsion-free completion and hence descend integrally, without dividing by an element of L. In particular the conjugation series on L gives
$`\operatorname{Ad}(g(X))Y=\exp(c\operatorname{ad}X)Y`$. The factor multiplying $`c\operatorname{ad} X`$ after subtracting one is the identity modulo p and invertible. This proves the commutation test. The quotients by $`g(p^jL)`$ are finite p-groups by the successive additive layers; the group is their inverse limit. The chosen generators generate it topologically by successive approximation, since powers multiply inputs.

Let $`G_f=G_c(\mathfrak f),\ G_{f,k}=g(p^k\mathfrak f)`$, and $`A_f=G_f/G_{f,a}`$. This last group is a discrete free module over $`O/c`$, with basis $`\bar g(B_i)`$ for any p-adic basis $`B_i`$ of $`\mathfrak f`$ of restricted-sum type: the bracket vanishes at that level, and successive reduction modulo p using the product and power laws proves spanning and independence. All vectors there have finite support. Use an upper triangular bilinear cocycle on $`A_f`$ with antisymmetrization wedge, forming the central test

```math
                  E^\#=G_f\times_B \bigwedge^2 A_f ,
```

with discrete second coordinate. The commutator above $`g(X),g(Y)`$ has second coordinate $`\bar g(X)\wedge\bar g(Y)`$.

## 3. The full derived group before imposing R

For a finite-rank free pro-p presentation $`F\twoheadrightarrow G`$ with kernel N write $`E=F/\overline{[F,N]},\ C=E'`$, using closed derived groups. The compact Hopf formula is
$`H_2^{\rm cts}(G,O)=\ker(C\to G')`$. One verification is to dualize by $`\mathbf Q_p/\mathbf Z_p`$: continuous cocycles have finite image and give finite-kernel central extensions, to which F lifts. Restrict the resulting character of $`N/\overline{[F,N]}`$ to the indicated kernel. Conversely extend a character of that kernel to the whole central relator group (pass to a finite quotient and use divisibility) and push out. A zero restriction extends from the closed image of N in the abelianization of F to that abelianization and so can be subtracted from the lifts. This proves the identification by duality, since finite-kernel profinite extensions have continuous set sections, obtained using an open subgroup meeting the kernel trivially. In this description a commuting pair maps to the commutator of its lifts, by evaluating an extension cocycle on the antisymmetric two-cycle of the pair. Maps of central extensions on the derived subgroup are determined by the images of lifted commutators.

Form the pullback

```math
                   \widetilde E=E^\#\times_G E.
```

This is a central extension of $`G_f`$. Denote commutators of arbitrary lifts by $`J_f(X,Y)`$. Define $`U_s`$ as the closed subgroup generated by $`J_f(p^iX,p^jY)`$ for $`i,j\ge0,\ i+j\ge s`$. It is normal, projects into $`g(cp^s\mathfrak f')`$, and
$`[\,\widetilde E,U_s\,]\subset U_{s+a}`$. Indeed the projection of the second entry already has input in $`p^{s+a}\mathfrak f`$. These groups tend uniformly to the identity. For the first coordinate use (6), and for the discrete wedge note that it is zero when $`i+j\ge a`$. For the compact E-coordinate an open normal subgroup projects onto an open subgroup of G, and one of the two indices tends uniformly to infinity; a sufficiently deep input can be lifted in that subgroup.

We record the deep-symbol argument to avoid assuming the kernel of the Hopf extension admits a logarithm. In $`U_s/U_{s+1}`$, the symbol with $`i+j=s`$ is biadditive in X,Y modulo p by the product formula and triviality of conjugation there. It is independent of the split of s. In fact for $`i>0`$ the symbols at $`(i,j)`$ and $`(i-1,j+1)`$ are both the p-th power of the symbol at $`(i-1,j)`$ modulo $`U_{s+1}`$. Expand the p conjugates: for $`a\ge2`$ the correction already vanishes, and for $`a=1`$ the correction is central there in $`U_s/U_{s+1}`$ and occurs with coefficient $`\binom p2`$, divisible by the odd p. Alternation follows by lifting powers of the same input.

For $`s\ge a`$, Hall–Witt on indices with sum $`s-a`$ gives the Jacobi relation on these symbols: the first commutator can be replaced by its leading term by (6), the extra p gives $`U_{s+1}`$ after the outer bracket, and conjugations disappear. Thus by (5) modulo p the graded piece receives a dense map from $`\mathfrak f'/p`$. Projection to $`G_f`$, dividing its **input** by $`cp^s`$ modulo p in $`\mathfrak f'`$, gives a continuous inverse. One composite is the identity on brackets and the other on a dense set, hence everywhere. Successive lifting of these digits, using completeness and the uniform convergence of $`U_s`$, shows that

```math
          U_a \ \xrightarrow{\sim}\ g(c^2\mathfrak f')                  \tag{7}
```

by projection to $`G_f`$, and likewise at all deeper indices with the respective scaling. These are topological isomorphisms.

Modulo $`U_a`$ all derived symbols are central and factor through $`\bigwedge^2 A_f`$, with the discrete wedge coordinate providing the inverse. As above, density suffices because the reverse map is continuous into the discrete group. It follows from (7) that projection to $`E^\#`$ identifies $`\widetilde E'`$ topologically with precisely the subgroup

```math
 C^\#=\left\{(g(ct),w):\ t\in\mathfrak f',\ w\in\bigwedge^2 A_f,\
                            t\bmod c\mathfrak f'=\beta_f(w)\right\},     \tag{8}
```

where $`\beta_f(\bar g(X)\wedge\bar g(Y))=T(X,Y)\bmod c\mathfrak f'`$. This map is well-defined because the normalized first input in the derived group adds modulo c by the BCH estimate, and (7) gives exactly the zero-wedge subgroup. In particular the image is closed and equals the closed derived group of $`E^\#`$. The topology assertion follows on each discrete wedge fibre from (7).

## 4. A single exterior coordinate

For odd p identify $`\bigwedge^2 A_f`$ with $`V/cV`$ by the basis in §2; the corresponding input map is additive modulo c. For p=2 use the isomorphism $`\Xi`$ given on ordered basis pairs by

```math
 \bar g(B_i)\wedge\bar g(B_j)\longmapsto
        B_i\wedge B_j+e(B_i+B_j)\wedge[B_i,B_j]\quad (i<j) .
```

The matrix is the identity modulo p and the correction squares to zero modulo c. The following formula holds in $`V/cV`$ in both conventions:

```math
 \Xi(\bar g(X)\wedge\bar g(Y))=
 X\wedge Y+e\big((X+Y)\wedge[X,Y]+d_f\Omega_f(\bar X,\bar Y)\big).       \tag{9}
```

At two, the coordinates of $`\bar g(X)`$ in the group basis are $`X+e\sum_{i<j}x_ix_j[B_i,B_j]`$ modulo c by the product formula (the sign of e is immaterial). On expanding the wedge, terms with a repeated input index reduce using $`x_i^2=x_i`$ over the binary field and give exactly the basis correction above after removing $`(X+Y)\wedge[X,Y]`$. For three distinct indices the leftover coefficient of a letter wedged with the bracket of the other two is

```math
 x_ix_jy_k+x_iy_jx_k+y_ix_jx_k+y_iy_jx_k+y_ix_jy_k+x_iy_jy_k .
```

It is symmetric in the three indices, giving the Jacobi term of (9). This computation uses ordinary finite support modulo c.

Equations (6) and (9) imply $`\partial_f\Xi=\beta_f\bmod c`$. Hence (5) identifies (8) **as a topological space** with $`V/cD_f`$ by taking the unique z satisfying

```math
                 \partial_f z=t,\qquad z\bmod cV=\Xi(w).               \tag{10}
```

Indeed lift $`\Xi(w)`$ arbitrarily and correct by c times a bracket section applied to the remaining bracket divided by c. Uniqueness follows from (5). In these coordinates the product is

```math
                 z*z'=z+z'+\mathcal P(\partial_f z,\partial_f z').
                                                                         \tag{11}
```

Here $`\mathcal P(r,s)`$ is the sum of the terms of degree at least two of $`\operatorname{BCH}(c^2r,c^2s)/c^2`$, replacing the outer bracket of each Lie monomial by a wedge. Its coefficients are divisible by c and tend to zero. Thus different Lie expansions change the result only by $`cD_f`$. Equation (11) follows by checking both requirements of (10); inverse is negation. In particular one need not assume the full derived group is abelian.

The coordinate of $`J_f(X,Y)`$ is the right side of (9), lifted to $`V/cD_f`$, plus the sum of the remaining terms of (6) with outer brackets replaced by wedges. This follows by the same two requirements. Every such additional term is a multiple of c and is a mixed bracket expression with outer wedge. The expression lies in the closed span of wedges with one factor in the ideal generated by $`[X,Y]`$: in two formal letters each nonzero bracket of length at least two lies in that ideal, and a term of length at least three has one nontrivial inner bracket. The same observation holds with an extra p-adic factor when the first input is so scaled.

## 5. Nonsaturated relations

Take the free basis of §2 to consist of the chosen letters followed by each higher Hall basis term minus a fixed linear lift of its image in L. The triangular change and its inverse are continuous in the restricted p-adic completion. In this basis R has coordinates consisting of all tail elements and the $`p^{s_i}`$-multiples of the first letters where their images have order $`p^{s_i}`$; write $`s_i=\infty`$ for a free summand. Thus

```math
       P_R:=\ker(V\longrightarrow W)=\overline{\mathfrak f\wedge R}.
```

In the exterior basis this is exactly the restricted module on the corresponding multiples of pairs (the minimum of the two exponents, with zero exponent on a tail). Its p-adic topology is the subspace topology because there are only finitely many non-tail pairs.

Let

```math
             T_R=\overline{[E^\#,(\pi^\#)^{-1}g(R)]}\subset C^\#,
                    \qquad \pi^\#:E^\#\to G_f .
```

We claim that its image in (10) is exactly $`(P_R+cD_f)/cD_f`$. This subset is closed, since the image of $`cD_f`$ in the finite type module W is the closed submodule $`cD`$. It is a normal subgroup for (11): upon projecting the chosen Lie expansion to $`W/cD`$ its terms depend only on the projected exterior inputs, and all elements in the subset project to zero. Here one can fix the expansion once and for all; the resulting law on $`W/cD`$ follows by projection and surjectivity, without any freeness assumption on W.

For $`r\in R,\ y\in\mathfrak f,\ n\ge0`$, (9) and the additional terms described after (11) give

```math
          J_f(p^n r,y)\ \longleftrightarrow\
                      p^n r\wedge y+p^{n+1}P_R\pmod {cD_f}.           \tag{12}
```

The estimate is in the indicated multiple of $`P_R`$, not merely in its intersection with $`p^{n+1}V`$. Indeed each higher mixed term has the factor $`p^n`$ and a coefficient divisible by p, with one leg in R. In the binary cubic correction there is nothing for $`n\ge1`$. At $`n=0`$, the only possible nonzero coefficients of $`\bar r`$ are on tail letters, so each triple has a tail entry. Its Jacobi boundary lies in $`P_R`$ since R is an ideal, and $`e`$ is divisible by p.

This proves containment of the generating commutators. Conversely the vectors $`r\wedge y`$ span $`P_R`$ modulo $`pP_R`$ by finite sums. At stage n the product law (11) is addition on $`p^nP_R`$ modulo $`p^{n+1}P_R+cD_f`$: the bracket inputs belong to $`p^nR`$ and the coefficients carry c. Use (12) successively to approximate any given element of $`P_R`$ to stage $`n+1`$. The residual tends to zero in $`V/cD_f`$; closedness gives equality of the subgroups. We have now shown

```math
                       C^\#/T_R\ \longleftrightarrow\ W/cD             \tag{13}
```

with product (11) interpreted on L. This is a homeomorphism: the map $`V\to W`$ admits a continuous set section by lifting the finitely many exterior coordinates, and its induced quotient map is open. In particular $`C^\#/T_R`$ is compact.

## 6. Returning to the actual Hopf extension

Projection of $`\widetilde E'`$ into E gives a map $`C^\#\to C`$ by §3, killing $`T_R`$ because its generating commutators have an input lifting the identity. It is onto after (13), by compactness and the dense generating symbols. Conversely $`E^\#/T_R\to G`$ is a central extension. Although its source need not be compact, the closure of any finitely generated subgroup upstairs in $`E^\#`$ is compact pro-p. Indeed $`G_{f,k}\times0,\ k\ge a`$, are open normal neighborhoods forming a basis. Their quotients are discrete nilpotent groups of finite class, by (6) and centrality of the wedge coordinate, and have bounded p-power exponent since base and kernel do. Each finitely generated subgroup there is finite p by the successive lower central factors. Completeness of $`E^\#`$ gives the asserted compact closure as the inverse limit of its finite images.

Take such lifts of a finite generating set of G and project this compact subgroup to $`E^\#/T_R`$. Lifting the free presentation to that subgroup gives a map $`C\to C^\#/T_R`$. Any lifts in the central extension give the same commutators, hence this map and the preceding one are inverse on the dense generating commutators and therefore everywhere. In (13), projection to G sends z to $`g(c\partial z)`$, so the Hopf kernel is exactly $`Z_c/cD`$. On this kernel (11) is addition since the higher coefficients are multiples of c and $`c\partial z=0`$. This proves (1).

For a commuting pair all terms after (9) vanish upon projection, since they have coefficient divisible by c and a factor in the ideal generated by $`[X,Y]`$, which is killed by c. Under our adjusted free basis the tail coordinates vanish in L, so the remaining Jacobi term is exactly that of (2). This proves the assertion for individual symbols.

To simplify to (3), put $`S=\operatorname{im}(L[c]\otimes L\to W)`$ where $`L[c]`$ is the submodule killed by c. At two let $`X\in L[c]`$. Its reduction modulo two uses only the cyclic summands killed by c. Thus every triple in $`\Omega(\bar X,\bar Y)`$ has a leg on one such summand and its boundary can be chosen in S. Also $`[X,Y]\in L[c]`$. Formula (2) on these inputs belongs to $`X\wedge Y+p S\bmod cD`$. By Nakayama, their span in $`W/cD`$ already contains the image of S. The same argument works for the proposed shorter generators even before we have established (3). For all commuting pairs the omitted term is in S. Hence both relation modules coincide. At odd p the assertion is immediate.

## 7. Maps and consequences

At odd p the coordinates commute with Lie maps for fixed c. At two, for a Lie map $`f:L\to L_1`$ between chosen cyclic bases the correction to $`\bigwedge^2 f`$ on the Schur multiplier is

```math
            e\sum_{i<j}\bar z_{ij}\,
                 d_1\Omega_1(\overline{f b_i},\overline{f b_j})
                                                       \pmod {cD_1}.    \tag{14}
```

Here $`b_i`$ in f denotes a chosen cyclic generator, $`\bar z_{ij}`$ is the corresponding coefficient of the class modulo two, and the same formula holds on the derived-group coordinates (13). To check it lift f to a continuous Lie substitution of the free sources. The t coordinate in (8) substitutes on the nose, and w maps by the induced low wedge. This follows for each commutator and hence for products, whose first coordinates have low class zero. Formula (9) on each source basis pair gives exactly the extra e times a Jacobi boundary when comparing the two choices of $`\Xi`$. Its bracket is zero, so (10) gives the equality modulo $`cD_f`$ on the target free source, not only modulo c. Tail images are zero after projecting to $`L_1`$, giving (14). In particular the operation induced by a change of basis is specified. The formula descends to the commuting quotient because the homomorphism sends commutators of lifts to commutators of lifts.

For the homomorphism $`G_{pc}(L)\to G_c(L)`$ with inputs $`X\mapsto pX`$, use the same basis at both scales. The normalized t-coordinate is multiplied by $`p^2`$; on low wedge basis inputs we obtain the corresponding $`p^2`$-multiple modulo c, since the binary terms vanish after scaling. By (10) the map is multiplication by $`p^2`$ on the indicated exterior representatives. No injectivity of this group homomorphism is assumed if L has torsion.

For $`L=L_0/p^jL_0`$ using one fixed basis of $`L_0`$, (14) gives the ordinary reductions as j decreases. Formula (4) and the corresponding commuting relation test follow directly. In general for finite L the exponent of the Schur multiplier divides the exponent of G, since powers on G are multiplication on L and (1) is a subquotient of the exterior square. The vanishing test for the group and Lie commuting quotients agrees: in (2) both corrections are zero **modulo $`pZ_c`$**: Jacobi boundaries are cycles, and $`(X+Y)\wedge[X,Y]\in Z_c`$ because $`c[X,Y]=0`$. Thus the two quotients agree modulo p and Nakayama applies.

**Boundary and context.** This concerns the specified scaled BCH law on an arbitrary finite type Lie module. We do not identify all finite powerful groups with such laws or apply logarithms to arbitrary central extensions. The central steps are the full coordinate (10) and the nonsaturated elimination (12). For the bounded-class comparison and the central-extension issue see [Jezernik–Sánchez, §§3.6–3.7](https://arxiv.org/abs/1811.01851); see also [Huber–Kings–Naumann](https://doi.org/10.1112/S0010437X10004884) for integral Lazard comparison in another framework. No literature priority is asserted.
