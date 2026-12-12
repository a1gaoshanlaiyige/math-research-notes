# Small fiber cones for constructive rank compression

**摘要。** 保持 $`180w`$ 个变量和无分解的确定性算法，把参数代价从 $`2^{O((w+1)^{10})}`$ 降到 $`w^{O(w^2)}`$。区别是回到子式形成的齐次整格，但不在其高维坐标中做消元。一次检测只要比较两个相邻次数的乘积格。为使方向搜索也达到这个界，每列只用一个整数参数。结尾给出三种下界：任意压缩的秩至少可达 w；对保持导出像的子格可达 $`w+1`$；若还保单楔匹配，则有无穷多例子至少需要 $`4w/3`$ 个变量。

## 1. The sharper parameter bound

In [R13, Theorem](effective-linear-compression.md) one may replace its parameter factor throughout by

```math
                       K=2^{O(n^2\log n)},\qquad n=w+1,\qquad w\ge1.           \tag{1}
```

In particular the deterministic bit-time bound is $`K N^{O(1)}`$ for explicit input of length N, with no integer factorization oracle. There is no change in what is preserved: a primitive sublattice of rank at most $`180w`$ and one integral inverse give all the simultaneous isomorphisms of [R12](linear-compression.md). The power-height bound $`A^K`$ for the inclusion, restricted table and inverse, and $`d^2 A^K`$ for transported marks, uses the improved K as well. As before, the absolute constant in K is allowed to increase. Rank zero is trivial.

We retain [R13, §§2,5](effective-linear-compression.md): first compress to $`O(n^4)`$ variables with the primitive intermediate lattice, and at the end compute an integral inverse by rational matches with coprime denominators. Their costs meet (1) directly: the first has bit-size factors $`n^{O(n)}`$, with a polynomial number of arithmetic operations in n and the input length apart from the carrier searches, which are polynomial in the bit lengths. **For the grid cost in the final matching step we will use sparse points**, as detailed in §5 below rather than enumerating the full Cartesian products there.

The new main step constructs B as in [R12, Theorem B](linear-compression.md). Retain the notation there:

```math
 H(c)\ \text{an integral }a\times b\text{ pencil},\quad
 m\le4w,\qquad s\le24w,\qquad a,b=O(n^4).
```

The number of columns of B is $`h=\lfloor9(s+2m-1)/2\rfloor`$. We consider the arrays of all minors of each size $`1\le j\le s`$, omitting zero arrays. Let $`X_j`$ be the projective closure of the corresponding generic parametrization over the integers as in [R12, §2](linear-compression.md). Goodness of B over a field means

```math
          (\Lambda^j B^{\mathsf t})\xi\ne0\qquad
              \text{on every geometric point of every }X_j
              \text{ on the given fiber}.                                    \tag{2}
```

Goodness over the rationals and all prime fields gives the required norming of the determinantal ideals over **all** valuation rings. We need no auxiliary matrix of indeterminates in the algorithm. It appears only in the proof of existence of small sample lists in §3.

## 2. The multiplication test

Fix j and put

```math
           g=\binom aj\binom bj,\qquad E=j^{m-1},\qquad D=g(E-1)+1 .
```

Write $`u_1,\ldots,u_g\in\mathbf Z[c]`$ for the full list of j-minors of H. Let $`C_d`$ be the **integral** span of the products of d of these polynomials, including repetitions, and $`C_0=\mathbf Z`$. Take the graded algebra with these pieces. Its fiber is obtained by tensoring these pieces, not by viewing the specialized polynomials in the residue field polynomial ring. In particular a nonzero class in $`C_d/pC_d`$ can be represented by a polynomial all of whose coefficients are divisible by p.

Let $`L_B\subset C_1`$ be spanned by the j-minors of $`B^{\mathsf t}H`$, written by Cauchy–Binet as combinations of the $`u_i`$. When B has coefficients in k we mean the corresponding span inside $`C_1\otimes k`$.

**Lemma.** Over the rationals or a prime field, condition (2) at size j holds if and only if

```math
                          L_B\cdot(C_{D-1}\otimes k)=C_D\otimes k.             \tag{3}
```

The same conclusion holds over any characteristic-zero extension field.

**Proof.** The reverse implication follows by evaluation at a putative projective zero. For the forward implication use an algebraically closed field in characteristic zero. In characteristic p work over $`\mathbf Z_{(p)}`$, lifting B arbitrarily, and make a flat extension of DVRs with finite residue extension as necessary.

Let l be the generic dimension of $`X_j`$. Its degree is at most $`j^l\le E`$. Indeed the parametrization by forms of degree j has a dominant restriction to an l-plane in characteristic zero: at a general point retain l independent tangent directions. Comparing the Hilbert function with $`\binom{jd+l}{l}`$ gives the bound. The special fiber has the same dimension by flatness of the graded pieces. By (2) one can take $`l+1`$ linear combinations of the compressed minor coordinates with no common zero on the geometric fiber. This follows by cutting dimension one at a time. In positive characteristic the finite residue extension supplying their coefficients can be lifted by a monic lift of an irreducible polynomial.

Adjoin **one original coordinate** $`u_i`$ to these forms, and project to $`\mathbf P^{l+1}`$. As in the support lemma of [R13, §3](effective-linear-compression.md), the projection is defined on the entire family. It has finite fibers, and its generic image is an integral hypersurface of degree $`e\le E`$. The primitive equation defines the closure, which is the whole image set by properness and density of the generic source. The last coordinate point is absent on the chosen fiber. Hence the leading coefficient of $`u_i^e`$ is a unit. Pulling the equation back gives a relation already in the graded algebra over the DVR: the polynomial vanishes generically and the algebra is torsion-free. On reducing we therefore get

```math
                          u_i^E\in L_B\cdot(C_{E-1}\otimes k)
```

after extending the residue field, hence over k by linear descent. This argument gives a power in the **ideal**, not just in its radical; nonreduced special fibers cause no loss. The same proof over a characteristic-zero field uses no specialization. Finally every product of D coordinates has at least E copies of some coordinate, proving (3). $`\square`$

Take bases of the two integral lattices in (3). The multiplication test is full row rank for a matrix $`P_j(B)`$ whose columns are the products of the compressed minors by the chosen basis of $`C_{D-1}`$, expressed in the basis of $`C_D`$. Its entries are integral polynomials of degree at most j in B. No reduction of a nonsaturated subspace inside a polynomial ring is involved in testing its rank.

## 3. Small lists over each field

The binary sampling in [R12, §2](linear-compression.md) need not enumerate $`2^{ah}`$ possibilities. A list of $`O(a^4)`$ vectors in the relevant ground field suffices for **one** column, provided that every nonzero linear functional over the geometric auxiliary field vanishes on at most a fraction $`0.505`$, counting multiplicities.

In characteristic zero or in characteristic greater than $`2a`$, take

```math
                        (1,v,\ldots,v^{a-1}),\qquad 0\le v<2a.
```

The assertion follows by the polynomial root bound. At primes $`p\le2a`$ take the smallest power $`Q=p^e\ge100a`$, so $`Q\le200a^2`$. Use all vectors

```math
              \big(\ell(1),\ell(v),\ldots,\ell(v^{a-1})\big),
                  \quad v\in\mathbf F_Q,\quad
                  \ell\in\operatorname{Hom}_{\mathbf F_p}(\mathbf F_Q,\mathbf F_p).
```

For a nonzero functional over $`\mathbf F_p`$ the probability is at most

```math
                           \frac1p+(1-1/p)\frac{a-1}{Q}<0.505,
```

by first evaluating a nonzero polynomial and then choosing a linear functional. For a functional over an extension field compose its values with a ground-field linear functional leaving at least one coefficient nonzero. This can only increase its zero set on the list. These finite fields and lists can be constructed by elementary enumeration: among $`Q`$ monic polynomials of degree e find an irreducible one by trial division through half the degree.

To verify that h choices suffice use the single auxiliary bilinear image Y of [R12, §2](linear-compression.md). Its components have total weight at most $`8^{s+2m-2}`$ with degree times $`4^{\dim}`$ as weight. A hyperplane cuts weight by a factor at most $`1/4`$ unless it contains the component. The expected factor is now at most $`0.505+0.495/4`$, and

```math
                         8^2(0.505+0.495/4)^9<1 .
```

Thus a successful list exists in the stated sample space. There are only $`2^{O(n\log n)}`$ ordered lists. We need only test (3), not construct Y.

As in [R13, §4](effective-linear-compression.md), take an initial integral list $`B_0`$ good over the rationals and let M be the product of the absolute values of one nonzero full row minor per multiplication test. Use one for an empty product. At the primes dividing M choose a second list $`B_1`$ good modulo those primes by the Chinese remainder theorem. The small primes $`p\le2a`$ can be removed from the carrier individually by trial division. At the remaining primes the integer sample space is common, and one uses the gcd carrier splitting of [R13, §2](effective-linear-compression.md) during modular pivoting. Thus these choices do not require factoring M. Entries of $`B_1`$ may be taken of size at most M.

## 4. One parameter per column

Let $`u=(u_1,\ldots,u_h)`$ now denote auxiliary direction parameters, distinct from the minor coordinates of §2. Let $`V(u)`$ have i-th column $`(u_i,u_i^2,\ldots,u_i^a)^{\mathsf t}`$. Use the family of lines

```math
                         B(\tau)=B_0+\tau(B_1-B_0+M V(u)).                     \tag{4}
```

**Grid bound.** There is an integer parameter choice from $`[0,J]^h`$ for which (4) is good at every finite value of $`\tau`$ over the algebraic closure of the rationals. One can take

```math
                   J=\sum_{j} j^{m-1}\big(j(a+1)+1\big)^{m+h+1},              \tag{5}
```

summing over the nonzero arrays, so $`J\le2^{O(n\log n)}`$.

For the proof fix a nonzero tensor $`\xi`$ of the affine cone of $`X_j`$ in characteristic zero and a nonzero $`\tau`$. Process the columns of (4) in order, contracting an output slot whenever the remaining tensor is nonzero after contraction. Until completion a skipped column lies in a proper linear subspace determined by the preceding columns. As a function of its own parameter the column is contained in no such subspace, since $`M\tau\ne0`$ and all powers one through a occur. Thus a skip allows only finitely many choices after fixing the preceding parameters. At a failure of (2) there have been at most $`j-1`$ successful contractions. The incidence of failures with $`\xi\ne0,\tau\ne0`$ therefore has dimension at most

```math
                              m+1+(j-1)<h,
```

by the bound on the cone dimension and successive fiber dimensions for each pattern.

Its closure has total component degree at most the j-th summand in (5). Indeed start with the affine cone times the parameter and $`\tau`$ spaces, of dimension at most $`m+h+1`$ and degree at most $`j^{m-1}`$. The equations in (2) for failure have degrees at most $`d_*=j(a+1)+1`$. Under each equation the total weight with component weight $`\deg(W)d_*^{\dim W}`$ does not increase. A component contained in the equation remains unchanged; on every other component use the hypersurface degree bound and the dimension drop. For that bound one can homogenize on the projective closure: multiplication by the equation of degree b is injective on the component ring when the equation is not identically zero, so differencing Hilbert polynomials gives degree b times the original degree before discarding multiplicities and components at infinity. Removing the forbidden coordinate loci and taking closure only discards components.

Each remaining irreducible component W maps into the zero set of a nonzero polynomial in u of degree at most $`\deg W`$. To verify this, take a maximal algebraically independent sublist of the u-coordinates on W, of length l, and one further coordinate (there is one since $`\dim W<h`$). The projected affine image closure in these $`l+1`$ coordinates is a hypersurface. If necessary cut W down to dimension l, preserving a component mapping dominantly: at a general smooth point retain l tangent directions of independent projection by linear sections transverse there. Characteristic zero gives the asserted differential rank. The resulting component has degree at most $`\deg W`$ by the same hyperplane bound, and the hypersurface has degree at most that by comparing the homogeneous coordinate rings on projective closure, using the projection coordinates and the homogenizing coordinate. This also covers $`l=0`$. Multiplying the equations over all components and all j gives one nonzero polynomial of degree at most J. The integer grid in (5) cannot consist of zeros. At $`\tau=0`$ we already have $`B_0`$. This proves the grid bound.

For each candidate u test the matrices $`P_j(B(\tau))`$ from (3) on the whole line. For a matrix with L rows, entries of degree at most j in $`\tau`$, full row rank everywhere over the algebraic closure is equivalent to a polynomial right inverse over the rationals of degree at most $`2jL`$. This is [R13, §4](effective-linear-compression.md) with minor degrees at most jL: use Bézout on the maximal minors and their adjugates, without having to enumerate them in the algorithm. The bounded inverse condition is solved as a rational linear system. Clear denominators in the successful identities and take E the product of the resulting positive integer multipliers. As there, choose $`\tau`$ equal to one modulo M and zero modulo the part of E coprime to M. At all primes outside E the right inverse certificates work; at primes of E the lists $`B_1`$ or $`B_0`$ apply. The resulting integral B passes (2) everywhere.

## 5. Arithmetic and sparse grids

We give details because computing the wrong lattice in §2 or enumerating the wrong grid could lose the bound.

For $`j\le24w`$ one has

```math
                g,E,D\le2^{O(n\log n)},\qquad
                \binom{jD+m-1}{m-1}\le K .
```

Let the current table entries have at most b bits. Each actual product of up to D original minors has coefficient bit sizes at most $`K(b+1)`$, by the product bound on sums of absolute coefficients. The number of such products can be far larger than K. Compute $`C_i`$ for $`1\le i\le D`$ recursively, multiplying a basis of $`C_{i-1}`$ by each original minor and taking an integral image basis. Use a basis that is in triangular Hermite form on a projection to independent coefficient rows. The basis at the end of **every** stage has bit sizes at most $`K(b+1)`$ with a uniform absolute constant, not obtained by iterating a bit-growth bound D times.

Indeed the projected index is bounded by a nonzero determinant of actual products at that stage, because these span the lattice. The triangular diagonal entries multiply to that index and the reduced entries are bounded by it. Recover the other rows by rational linear combinations of the independent rows, with coefficients bounded in bit size by minors of the same actual products. This proves the uniform bound. For computation use the thin image algorithm [R13, (2)](effective-linear-compression.md) on the current generators and then triangular reduction of the basis. The latter can be done column by column against the triangular pivots, recovering any unprojected rows by the rational comparison. More explicitly, from an already triangular basis as in [R10, §5](integral-compression.md), process each column against the later pivots in order below it. Each of at most a rank's worth of steps increases bit length by at most the preceding triangular matrix's maximum bit length plus a constant. Only the final reduced basis is retained. The number of current generators, ambient number of coefficients and all intermediate bit sizes are bounded by a polynomial in K and $`b+1`$, with an absolute exponent. This proves the claimed cost by ordinary polynomial multiplication, integer and rational linear algebra. It also gives the multiplication columns for $`P_j(B)`$: first find the integral coordinates of each original minor times each basis member of $`C_{D-1}`$ in $`C_D`$, then combine by Cauchy–Binet.

The sample space of §3 has size $`2^{O(n\log n)}`$. In §4 there are at most
$`(J+1)^h\le K`$ candidates. Each matrix and each right inverse system has dimensions bounded by K. Computing the full-rank certificates and the integers M and E uses bit sizes at most $`K(b+1)`$ by determinants. Only univariate polynomial arithmetic is needed on a given line, and the powers in $`V(u)`$ have polynomial bit sizes in n. No dense symbolic polynomial in all entries of B is used. The number of carrier branches is bounded by the bit length of M. All these operations take $`K(b+1)^{O(1)}`$ bit time per pencil, and (4) gives at most $`K(b+1)`$ bits per output entry. There are only two pencil compressions.

Finally in [R13, §5](effective-linear-compression.md) the grids on k generators with $`k=O(n^4)`$ need only contain points with at most w nonzero coordinates. Indeed the minors being normed have **total** degree at most w. For any point z, let $`z_S`$ retain just the coordinates in S, setting the others to zero. In the identity

```math
              f(z)=\sum_{S\subseteq\{1,\ldots,k\}}
                          \sum_{T\subseteq S}(-1)^{|S|-|T|}f(z_T)
```

the inner sum vanishes for $`|S|>w`$ by testing monomials. Thus the same bound on the full grid over any $`\mathbf Z_{(p)}`$ follows from the sparse grid. Its size is at most $`2^{O(n\log n)}`$. The pivot enumerations there involve only minors of order at most w, so are also of that size. All remaining image-basis, saturation, Bézout, projection and composition steps have the bounds in (1), giving the theorem.

## 6. Three linear lower bounds

We distinguish the tasks of preserving an abstract quotient, preserving a fixed image by restriction and matching single wedges. The upper construction solves all three; the lower bounds are not interchangeable.

**Abstract quotient and derived rank.** For every $`d\ge3`$ take a cyclic field extension $`K/\mathbf Q`$ of degree d with generator $`\sigma`$, and use its ring of integers as both input and target for

```math
                              (x,y)\longmapsto x\sigma(y)-y\sigma(x).
```

For example a subfield of a prime cyclotomic field works, taking a prime congruent to one modulo d. Such a prime is supplied by a prime divisor of $`\Phi_d(N)`$ for a sufficiently large multiple N of d: the value is one modulo N, and away from d the cyclotomic roots have exact order d. The image has rank $`w=d`$: after extending to an algebraic closure the coordinates are the $`d`$ distinct consecutive edge minors around a d-cycle. Over the rationals no independent pair commutes since a fixed ratio belongs to the ground field. Thus the rational quotient by commuting pairs in the kernel has dimension $`\binom d2-d`$. Any alternating table preserving this dimension and the image rank needs at least d variables.

**Restriction and fixed derived image.** For $`w\ge1`$ use

```math
                       ( (a,x),(b,y) )\longmapsto ay-bx
                     \quad\text{on }\mathbf Z\oplus\mathbf Z^w.
```

A subspace of dimension k meeting the complement of the hyperplane $`a=0`$ has image of dimension at most $`k-1`$, by taking a basis with only one vector off that hyperplane. A full-image restriction therefore needs all $`w+1`$ variables.

**Single-wedge matching.** For $`w=3b`$, take b independent copies of the table on four variables given on the six wedge coordinates by

```math
                         (z_{12}+z_{34},\ z_{13}-z_{24},\ z_{14}+z_{23}).
```

No nonzero rational decomposable lies in its kernel: the Plücker equation there is the vanishing of a sum of three squares up to sign. Consequently every commuting wedge in the direct sum projects to zero in the exterior square of **each** block. Matching a single wedge modulo the commuting span over the rationals requires equality of all these block projections.

Suppose a proper subspace W matched every wedge. Take a nonzero linear functional annihilating W, with restrictions $`\ell_i`$ to the blocks. In one block choose a plane on which $`\ell_i`$ is not identically zero. In each other block choose a plane contained in $`\ker\ell_i`$. Assemble the first and second basis vectors of all these planes into two global arms. Any matching pair in W would have to span the very same plane on each block since the corresponding bivectors are nonzero and fixed. The functional vanishes separately on all the other planes, so would have to vanish on the first one too, a contradiction. Thus all $`4b=4w/3`$ variables are necessary for this stronger assertion.
