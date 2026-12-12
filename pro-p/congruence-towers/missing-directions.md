# Missing commutator directions and the exact range of finite-level discrepancies

*Research manuscript, 12 December 2026. A spectrum over all integral forms, and a classification in nilpotent dimensions at most ten without any finiteness assumption on the limit.*

## 1. The invariant

Fix $`K=\mathbf Q_p,\ O=\mathbf Z_p`$. For a finite-dimensional Lie algebra $`\mathfrak g/K`$, put

```math
     W=\mathfrak g',\qquad C=\overline{\{[x,y]:x,y\in\mathfrak g\}},
     \qquad
     \rho(\mathfrak g)=\max\{\dim_K U:U\subset W\text{ linear},\
                                              U\cap C=\{0\}\}.           \tag{1}
```

The closure is p-adic; C is a closed cone. For a full Lie lattice L in $`\mathfrak g`$, let

```math
    M=L\cap W,\qquad S=\sum_{x,y\in L}(K[x,y]\cap L),\qquad A(L)=M/S .
```

Here the summands are the saturations of individual bracket lines. In the notation of [F] this is the extra finite summand that can survive indefinitely at finite levels of the commuting-quotient tower but with transition map multiplication by p. The other summand is the image of the limiting commuting quotient. This interpretation works both for $`p^aL`$ and for $`\exp(p^aL)`$, with $`a\ge1`$ for odd p and $`a\ge2`$ at two.

**Theorem A.** For fixed $`\mathfrak g`$, without a nilpotency assumption, the groups $`A(L)`$ obtained by varying the Lie lattice L are **exactly all finite abelian p-groups with at most $`\rho(\mathfrak g)`$ cyclic factors**.

**Theorem B.** Suppose $`\mathfrak g`$ is nilpotent of dimension at most ten. The following list is exhaustive for $`\rho>0`$.

1. There is a succession, possibly empty, of central quotients as in §3 ending in

```math
  \mathfrak h_R=V\oplus(\Lambda^2 V/R),\quad \dim V=4,\qquad
       [x,y]=x\wedge y\bmod R,\quad \Lambda^2 V/R\text{ central},       \tag{2}
```

possibly with an additional abelian central direct summand. Here $`R`$ is anisotropic for the Pfaffian and $`k=\dim R\in\{0,1,2\}`$. Then $`\rho=3-k`$; the dimension of (2) is $`10-k`$.
2. There is one additional isomorphism type in dimension ten, of class three. It has lower central ranks $`3,2,5`$ and a twisted bracket $`[X,Y]=[Z,[X,Z]]`$, with the full table in §5. Its cone is given by a square-discriminant condition and $`\rho=1`$.

Consequently the minimum dimension for $`\rho>0`$ is **eight**, at every prime. At dimension eight the rational algebra must be (2) with $`k=2`$, the limiting commuting quotient equals $`O^2`$ for every lattice, and any single cyclic group can occur as the extra summand. At dimensions at most nine every nonzero extra summand requires a positive-rank limit, in agreement with [N]. In contrast, in the exceptional ten-dimensional class-three case the limit itself always has both a free summand and a nontrivial finite summand.

## 2. Proving Theorem A

We have

```math
                          S=\langle C\cap M\rangle_O.                  \tag{3}
```

Indeed a rational bracket in M belongs to S by clearing the input denominators; S is closed, and M is open in W. Conversely every point on a bracket line is itself a rational bracket. The quotient is finite since the brackets span W.

Let $`r=\dim_{\mathbf F_p}A(L)/pA(L)`$. Lift a basis of $`M/(pM+S)`$ to vectors $`v_1,\ldots,v_r\in M`$. Their reductions are independent modulo p in M. If their K-span meets C nontrivially, scale such an element so the coefficients on the $`v_i`$ are integral, not all in $`pO`$. This contradicts (3). Hence $`r\le\rho`$.

Conversely let U attain the maximum in (1), let $`P:W\to W/U`$, and fix a full lattice N in the latter space. The module

```math
                 S_0=\langle w\in C:P(w)\in N\rangle_O
```

is a full lattice. It spans W since C is a spanning cone. Boundedness follows by considering the compact set of norm-one members of C for a lattice norm on W: P is bounded away from zero there. The zero-dimensional case is immediate. Split $`S_0=E\oplus F`$, $`F=S_0\cap U`$, using freeness of the image. Enlarge F along its basis directions by arbitrary powers $`p^{-s_i}`$, $`s_i\ge0`$, to $`F^+`$; put $`M=E\oplus F^+`$. Then $`C\cap M=C\cap S_0`$, since P sends M into N. Thus (3) gives precisely $`F^+/F`$, with the requested elementary divisors.

It remains to realize the lattice without imposing any commutativity hypothesis. Take a full lattice $`L_0\subset\mathfrak g`$ with $`L_0\cap W=M`$, by adjoining a lattice in a vector-space complement. For b large, $`L=p^bL_0`$ is closed under the Lie bracket. Both sides of (3) scale by $`p^b`$; the quotient is unchanged. This proves Theorem A.

**Functorial observation.** If $`P:W\to W_1`$ is surjective and $`C=P^{-1}(C_1)`$, then the maxima (1) agree. Any avoiding subspace projects injectively and still avoids; conversely lift an avoiding subspace along a linear section.

## 3. Two-slot descent and the four-generator cone

Call a quotient **admissible here** when it is of the following concrete type:

```math
     \mathfrak g\to\mathfrak g/T,\qquad
     U\subset\mathfrak g\text{ abelian},\quad
     0\ne T=[U,\mathfrak g]\subset Z(\mathfrak g),\quad
                      [U,x]+[U,y]=T\text{ for some }x,y.               \tag{4}
```

By [N, §2], C is the inverse image of the quotient cone: the good pairs are dense and their values can be adjusted arbitrarily by T by varying the two inputs by U. Thus (4) preserves $`\rho`$. In particular one may quotient out the image of any noncentral element of central contraction rank one or two.

In (2) let $`Q(z)=z_{12}z_{34}-z_{13}z_{24}+z_{14}z_{23}`$ on $`\Lambda^2 V`$. The cone of single brackets upstairs in the free two-step algebra is exactly $`Q=0`$, a union of lines. If R contains a nonzero isotropic u, the projected cone is dense: for generic z replace z by $`z-Q(z)u/b(z,u)`$, with b the polar form, without changing its image. Otherwise the projection of $`Q=0`$ modulo R is already closed: on its norm-one vectors the quotient map is bounded away from zero by compactness, so bounded convergent images admit convergent subsequences of preimages.

For anisotropic R the avoiding subspaces downstairs correspond exactly by full inverse image to anisotropic spaces upstairs containing R. Every such space has dimension at most three by intersection with a totally isotropic three-space. Each R of dimension less than three extends to an anisotropic three-space. Here are details valid also at p=2. For an anisotropic subspace of dimension at most two its orthogonal complement has dimension at least four and intersects a fixed totally isotropic three-space nontrivially. The complement is nonsingular and therefore contains a hyperbolic plane, so represents every scalar. Start with any nonzero norm when needed; pass from a line to a plane by choosing the second orthogonal coefficient to make the negative ratio nonsquare. An anisotropic binary form is a scalar a times $`X^2-dY^2`$ for d nonsquare. Choose the next orthogonal coefficient $`-a z`$ with z a non-norm from $`K(\sqrt d)`$.

For completeness one can find z directly. Up to squares take $`v_p(d)\in\{0,1\}`$. At odd p, if d is a nonsquare unit then the nonzero norms have even valuation; if $`v_p(d)=1`$, unit norms have square residue. At two with odd d use its class modulo eight. For $`d\equiv5`$, after normalizing X,Y to be integral with at least one odd, the valuation of $`X^2-dY^2`$ is zero or two, hence always even before normalization as well. For $`d\equiv3,7`$, a primitive pair has valuation zero or one, and a unit norm is $`1\bmod4`$. Finally for $`d=2u`$ with u odd, unit norms are $`1`$ or $`1-2u\bmod8`$, since the two terms have distinct valuation parity. These tests all omit a nonzero scalar. This proves the extension assertion and

```math
                          \rho(\mathfrak h_R)=3-\dim R.                \tag{5}
```

A three-dimensional anisotropic R therefore gives no discrepancy.

## 4. Exhaustion in class two and reduction in higher class

We give the reductions independently of any vanishing assumption on the rational commuting quotient. Stop if the cone is full; whenever (4) applies we can pass to a smaller algebra.

In class two put $`d=\dim\mathfrak g/Z(\mathfrak g),\ w=\dim\mathfrak g'`$, so $`d+w\le10`$. Extra central direct summands can be retained during this argument. If $`d\le3`$ all bivectors are decomposable. If $`d=4`$ use §3, separating any extra central direct summands. Suppose then $`d\ge5,\ w\le4`$. If some contraction has rank one or two, use (4). Otherwise a surjective contraction suffices, so only rank three throughout with $`w=4`$ is left. Choose a commuting plane as in [N, §4]: each contraction kernel has dimension at least two. If the two images together span the target, the differential argument [N, (2)] gives density. Otherwise the two independent maps have the same three-dimensional image, and the pencil lemma [N, §3] gives (4).

The only remaining case is $`d=w=5`$. If there is a commuting plane, use (4) for a contraction of rank one or two when present. Otherwise each contraction from a nonzero vector on that plane has rank three. As in [N, §4], if the images together span five dimensions the differential suffices, and if they span three or four, the pencil lemma gives (4). If there is no commuting plane, every nonzero contraction has rank four. For any nonzero covector $`\ell`$ on the target, the alternating form $`\ell\circ[-,-]`$ on a five-space has a nonzero radical vector x. The contraction by x therefore has image exactly $`\ker\ell`$. Every hyperplane occurs; the set of single brackets is the whole target.

In higher class the proof of [N, §§5–6] uses only descent (4), full-image arguments and Jacobi, except at the critical type [N, (8)]. More explicitly set $`l\ge3`$ equal to the class, $`U=\gamma_{l-1}`$, $`T=\gamma_l`$, $`E=U/(U\cap Z)`$. A nonzero contraction from E of rank at most two gives (4). Otherwise $`\dim T\ge3`$. If $`\dim E\ge2`$, the two pencil lemmas give (4) for three or four outputs, and the dimension budget leaves only $`(3,2,5)`$ of class three for more outputs. The impossibility of $`\dim E=1`$ follows verbatim from [N, §6], where no rational commuting-quotient condition entered. Thus, apart from the critical type in §5, the only possible proper cones are full inverse images of those in §3.

The unused central summands in the class-two case are simply direct factors $`K^s`$ with zero bracket. They do not affect the derived cone. In item 1 of Theorem B the terminal algebra is accordingly allowed to be $`\mathfrak h_R\oplus K^s`$, with $`s\ge0`$, $`10-k+s\le10`$. There is no claim that killing an unused central summand meets (4).

## 5. A different cone: a discriminant

Let H be a two-space with alternating volume form $`\omega`$, and choose a vector $`w_0\in H`$. The critical algebra has the following table, with the last summand central:

```math
 \begin{split}
 \mathfrak g&=(H\oplus K Z)\oplus\widetilde H
                         \oplus(\operatorname{Sym}^2H\oplus H),\\
 [u,Z]&=\widetilde u,\qquad
 [u,\widetilde v]=(uv,0),\qquad
 [Z,\widetilde v]=(0,v),\qquad
 [u,v]=(0,\omega(u,v)w_0),                                           \tag{6}
 \end{split}
```

all unspecified brackets being zero up to skew symmetry. Jacobi follows from symmetry of $`uv`$; for instance the two contributions for $`u,v,Z`$ are $`uv`$ and $`-vu`$. Conversely [N, (9)] gives the first three brackets in suitable coordinates. The one remaining value on a volume-one basis X,Y of H belongs to the central layer. Its $`\operatorname{Sym}^2 H`$ component can be removed by adding suitable $`\widetilde H`$ terms to X,Y since $`XH+YH=\operatorname{Sym}^2H`$; then redefine $`\widetilde u=[u,Z]`$, which changes those lifts by central elements only. This proves (6). If $`w_0\ne0`$, a volume-one basis with $`X=w_0`$ gives the indicated normal form $`[X,Y]=[Z,[X,Z]]`$, so all nonzero twists are isomorphic.

Write a derived target as $`\widetilde u+(S,w)`$ and put

```math
       A_0=\omega(u,w_0),\qquad B_0=\omega(u,w),\qquad
                   C_0=(\omega(u,-))^{\otimes2}(S).
```

Thus $`C_0`$ on a product $`vw'`$ is $`\omega(u,v)\omega(u,w')`$. The exact closed cone is

```math
         \boxed{\qquad B_0^2-4 A_0 C_0\in\{z^2:z\in K\}.\qquad}         \tag{7}
```

Indeed for $`u\ne0`$, the first-layer projections of any representing pair can be put in the form $`u,\ Z+v`$ by a determinant-one change of the two inputs. To see this, if the original projections are $`x+aZ,y+bZ`$, use first row $`(b,-a)`$ and a second row $`(d,e)`$ with $`ad+be=1`$. Then $`u=bx-ay`$. Thus all such values arise as

```math
     [u-\widetilde w',Z+v+\widetilde h]
         =\widetilde u+(uh+vw',\ w'+\omega(u,v)w_0).
```

Writing $`\lambda=\omega(u,v)`$, the necessary and sufficient condition is

```math
                         C_0=\lambda B_0-\lambda^2 A_0.               \tag{8}
```

Sufficiency uses $`w'=w-\lambda w_0`$ and the fact that the kernel of evaluation by $`\omega(u,-)^{\otimes2}`$ is $`uH`$. For $`A_0\ne0`$ (8) is exactly (7). For $`A_0=0,\ u\ne0`$, perturb w to have $`B_0\ne0`$, where (8) is solvable. At $`u=0`$, approximate it by nonzero u with $`A_0=0`$ and again perturb w. Finally the set of squares including zero is closed: a convergent sequence of squares has bounded roots, hence a convergent subsequence of roots. This proves (7).

If $`w_0=0`$, (7) is automatic. Otherwise for fixed u with $`A_0\ne0`$, choose S to make the discriminant nonsquare. Its line lies off the cone except at zero, since the discriminant is homogeneous of degree four. Every avoiding subspace must inject under the scalar linear functional $`A_0`$, so $`\rho=1`$. In this case (4) is impossible: a subspace with central bracket lies in $`\gamma_2`$ since the horizontal bracket has zero radical. Modulo $`\gamma_3`$, an effective line has image dimension three and an effective plane image dimension five, both exceeding twice the respective input dimension. Thus the two types really are distinct. This completes the classification.

## 6. Actual limiting quotients at the first dimensions

For the class-two algebra (2), and also with unused central direct summands, take any full Lie lattice L. The quotient by its central lattice is free of rank four. Every rational commuting pair has dependent projections there, since R is anisotropic. The wedges with a central slot already vanish in the commuting quotient, and Jacobi boundaries have a central slot. Thus, for the group and Lie models,

```math
                              B_\infty\simeq O^k.                     \tag{9}
```

For the dyadic group use a basis adapted to the center: the central-slot wedges are killed by coordinate commuting pairs, whose binary correction is zero. The remaining binary corrections are in the Jacobi image and have central slots. The horizontal kernel is a rank k lattice. This proves in particular the assertion at dimension eight; existence at every p follows from the anisotropic extensions constructed in §3 and Theorem A.

Here is a useful addendum at dimension nine. If the class is greater than two and $`\rho>0`$, descent has lost exactly one dimension, leading to the eight-dimensional algebra (2), $`k=2`$. The quotient is by a central line $`T\subset\mathfrak g'`$, hence $`\gamma_3=T,\ \gamma_4=0`$. Put $`U=\mathfrak g'`$, abelian. The pairing

```math
           (\mathfrak g/U)\otimes(U/T)\longrightarrow T
```

is scalar-valued; its integral version uses the intersection lattices. Kill wedges with a T slot and wedges within U by coordinate commuting pairs. The remaining mixed kernel is generated by pure tensors of zero pairing: in Smith bases use all off-diagonal and zero-pivot tensors, and for nonzero diagonal entries $`d_i`$ with $`d_1\mid d_i`$, take

```math
               ((d_i/d_1)e_1+e_i)\otimes(f_1-f_i).
```

Modulo the off-diagonal terms these generate all diagonal relations. In the dyadic case their corrections belong to p times the mixed kernel, since the Jacobi image projects there and $`p\mid c/2`$. The corrected classes still span that kernel by Nakayama. Hence only the horizontal projection of the cycle lattice remains. It has rank two by the rational bracket condition modulo T and surjectivity of the mixed pairing over K, and no commuting relation projects nontrivially by anisotropy. Thus (9) holds with $`k=2`$ in this case too.

## 7. The twisted type always has genuine torsion

In (6) with $`w_0\ne0`$, let $`T=\gamma_3,\ U=\gamma_2`$, and write $`V_O=L/(L\cap U),\ W_O=(L\cap U)/(L\cap T)`$. Define

```math
       s=\max\{i\ge0:\alpha(\Lambda^2 V_O)\subset p^i W_O\},
             \qquad \alpha:\Lambda^2V_O\longrightarrow W_O
```

by the induced bracket. For every such lattice and every permitted scaling,

```math
                         B_\infty\simeq O\oplus O/p^{a+s}O             \tag{10}
```

for both group and Lie models.

To prove it, first kill all wedges with a T slot and all wedges inside U, again by basis commuting pairs. The two remaining blocks in the exterior square are $`\Lambda^2V_O`$ and $`V_O\otimes W_O`$. The mixed bracket over K has kernel exactly the line $`X\otimes\widetilde Y-Y\otimes\widetilde X`$ by (6); it contains no nonzero pure tensor. A pair commuting in the full algebra cannot have independent first-layer projections: its projected wedge would have to be a nonzero multiple of $`X\wedge Y`$, so both projections lie in H, and the second component $`\omega(X,Y)w_0`$ with the corresponding nonzero multiplier cannot be canceled by $`H\cdot H`$. If at least one first-layer projection is nonzero, dependence and absence of pure mixed kernel imply the pair is already dependent modulo T: subtract the proportional first input from the other and use injectivity of its contraction on $`\widetilde H`$. Thus ordinary commuting wedges impose no further relation.

At two, the binary correction contributes nothing further either. After discarding triples with a T slot (their Jacobi image has a T slot), any pair dependent modulo T has dependent reductions in an adapted basis; the polarization $`\Omega`$ vanishes on dependent pairs over $`\mathbf F_2`$. The remaining case has both inputs in U, and $`U/T`$ has rank two, so again no triple remains.

The integral mixed kernel is a primitive rank-one lattice. Projected Jacobi boundaries are generated by the image of a basis triple of $`V_O`$; in $`V_O\otimes W_O`$ its coordinates are precisely the entries of $`\alpha`$ up to order and signs. Triples containing an input from U contribute only discarded terms. Therefore this Jacobi image is $`p^s`$ times the primitive mixed kernel. The projection of the cycle lattice to $`\Lambda^2V_O`$ is free of rank one, since over K one can correct the horizontal kernel line by the surjective mixed bracket. The quotient by $`p^a`$ times the Jacobi image now gives (10), with a free rank-one quotient that splits over O. The finite cyclic factor in (10) belongs to the inverse limit itself; it is distinct from the possible extra finite-level factor of Theorem A.

**Companions.** [F] [Persistent finite-level classes with zero inverse limit](persistent-classes.md). [N] [Ten dimensions and only one rational nilpotent algebra](nilpotent-threshold.md). The topological closure in (1) is essential in §5: some limiting directions need not be actual single brackets.
