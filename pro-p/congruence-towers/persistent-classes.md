# Persistent finite-level classes with zero inverse limit

*Research manuscript, 12 December 2026. A structure theorem for the commuting quotient in a fixed congruence tower.*

## 1. The phenomenon

Fix a prime p. There is a torsion-free class-two uniform pro-p group G of dimension ten for which the homological Bogomolov quotient B is zero, but the B of **every nonabelian power quotient** is nonzero. For any prescribed $`s\ge1`$, one can obtain

```math
 B(G)=0,\qquad B(G/G^{p^j})=O/p^{\min(s,(j-a)_+)}O,\quad O=\mathbf Z_p.   \tag{1}
```

Here $`c=p^a,\ a\ge1`$ at odd p and $`a\ge2`$ at two, and powers denote the closed power subgroup. Once $`j\ge a+s`$, the groups in (1) are all the same nonzero cyclic group, but the map from the next level is **multiplication by p**, not the identity. The inverse limit vanishes.

In fact every finite abelian p-group occurs as this persistent finite-level part, and the construction allows almost as many independent cyclic factors as the dimension. We first identify what can persist in an arbitrary fixed lattice.

## 2. A general theorem

Let L be a finite free Lie lattice over O, not necessarily nilpotent, and $`L_K=L\otimes_O K`$, $`K=\mathbf Q_p`$. Use either the uniform group $`G=\exp(cL)`$ or the Lie lattice $`cL`$. In each case write $`B_\infty`$ for its homological quotient modulo commuting classes and $`B_m`$ for that of the quotient at depth $`j=a+m,\ m\ge1`$, i.e. $`G/G^{p^{a+m}}`$ or $`cL/p^{a+m}cL`$. Put

```math
 \begin{split}
 Y&=[L,L],\qquad \bar Y=L\cap[L_K,L_K],\\
 S&=\sum_{x,y\in L}\big(K[x,y]\cap L\big),\qquad A=\bar Y/S .
 \end{split}                                                           \tag{2}
```

Here $`K[x,y]`$ means the **line** through the single bracket, zero for a zero bracket. The distinction between saturating the whole bracket image and first saturating each individual bracket line matters. We have $`Y\subseteq S\subseteq\bar Y`$, all of the same rank, so A is finite.

**Theorem.** There are open submodules $`N_m\subseteq B_\infty`$, defined as the kernels of reduction to $`B_m`$, with

```math
    N_{m+1}\subseteq N_m,\qquad pN_m\subseteq N_{m+1},\qquad
                    \bigcap_mN_m=0 .
```

For all sufficiently large m there are simultaneous isomorphisms

```math
             \boxed{\qquad B_m\simeq (B_\infty/N_m)\oplus A.\qquad}     \tag{3}
```

In these coordinates ordinary reduction $`m+1\to m`$ is reduction on the first factor and multiplication by p on the second. Multiplication by p on exterior representatives also defines **forward linear maps** $`B_m\to B_{m+1}`$, acting by multiplication by p on the first factor and the identity on the second. These forward maps are not asserted to be induced by group homomorphisms.

In particular, if $`B_\infty`$ is finite, then for all sufficiently large m

```math
                    B_m\simeq B_\infty\oplus A
```

with reduction $`(1,p)`$. The quotient A is canonical in (3); the compatible splitting need not be. The same A works for the Lie and group computations even when their genuine limiting commuting quotients differ.

## 3. Passing a divided bracket to the quotient

Write $`W=\bigwedge^2 L,\ \partial:W\to Y,\ Z=\ker\partial`$ and D for the integral Jacobi boundaries. By [T, (3)–(4)] we can compute either tower by

```math
 \begin{split}
 Z_m&=\{w\in W:\partial w\in p^m L\},\\
 B_m&=Z_m/
 \big(cD+\langle X\wedge Y_0+\eta(X,Y_0):
                            [X,Y_0]\in p^m L\rangle_O\big).              \tag{4}
 \end{split}
```

The subscript in $`Y_0`$ distinguishes an input from the bracket lattice Y. Use $`\eta=0`$ for Lie or odd p, and for the dyadic group $`\eta=(c/2)d\Omega(\bar X,\bar Y_0)\bmod cD`$ in a fixed basis as in [T]. We need only that $`\partial\eta=0,\ p\eta=0\bmod cD`$, and that $`\eta(pX,Y_0)=0\bmod cD`$. The relations include $`p^mW`$, by taking the first entry divisible by $`p^m`$, so the $`p^{a+m}W`$ in [T] is redundant. The limiting formula is (4) with exact commutation. Reduction is given by inclusion of numerators. Multiplication by p gives the claimed forward maps because for a defining relation it is represented at the next level by the pair $`pX,Y_0`$. This also proves the two inclusions on N. The kernels are open because the targets are finite. To see the zero intersection, let $`R_m\subset W`$ be the denominator of (4) and $`R_\infty`$ its exact-commutation counterpart. Fix any $`h\ge1`$. The generating pairs allowed at depth m form nested compact subsets of $`L^2`$, whose intersection consists of the commuting pairs. Their corrected wedges modulo $`p^hW`$, using fixed binary lifts, are continuous maps to a finite set. Hence the sets of attained residues stabilize to the residues from the intersection: otherwise some persistently represented residue would have nested nonempty compact fibres but no common preimage. The same holds after taking spans and adding $`cD`$. Thus $`\bigcap_mR_m=R_\infty`$ by closedness; intersect with Z and pass to the quotient to conclude.

Choose $`b\ge0`$ with $`p^b\bar Y\subset Y`$. For $`m\ge b`$, the map

```math
                 Z_m\longrightarrow\bar Y/Y,\qquad
                           w\longmapsto p^{-m}\partial w\bmod Y
```

is onto, with kernel $`Z+p^m W`$. Indeed every $`p^m t`$, $`t\in\bar Y`$, is an integral bracket sum; if the divided value is in Y, subtract $`p^m`$ times an integral bracket preimage. Under this map the relations have image

```math
       H_m=\langle p^{-m}[X,Y_0]\bmod Y:
                             [X,Y_0]\in p^m L\rangle
                     \ \subseteq\ S/Y .
```

They increase with m, by multiplying one input by p. Every integral element on any rational bracket line occurs at some stage: write it as $`p^{-m}u[X,Y_0]`$ with integral u and then absorb u into X. Consequently $`H_m=S/Y`$ eventually, by finiteness. Fix $`m_0\ge\max(1,b)`$ from which this holds. We get an exact sequence

```math
        0\longrightarrow B_\infty/N_m\longrightarrow
                  B_m\xrightarrow{\delta_m} A\longrightarrow0,
               \qquad \delta_m(w)=p^{-m}\partial w\bmod S .           \tag{5}
```

Reduction on A is p and the forward map is the identity. This part is independent of a splitting.

## 4. Compatible splitting by delayed scaling

Choose cyclic generators $`a_i`$ of a direct-sum decomposition of A, of orders $`p^{s_i}`$, and lifts $`t_i\in\bar Y`$. Since $`p^{s_i}t_i\in S`$, there is a linear combination $`v_i`$ of the near-commuting generators of (4) at $`m_0`$ with

```math
                       \partial v_i=p^{m_0+s_i}t_i .
```

Indeed we have the required equality modulo $`p^{m_0}Y`$ by the definition of $`m_0`$; add an element of $`p^{m_0}W`$, itself in the relations, to get equality. Choose any representatives of the dyadic correction terms inside D. For $`m\ge m_0+\max_i s_i`$ set

```math
                          w_{i,m}=p^{m-m_0-s_i}v_i .
```

These are **integral** exterior representatives in $`Z_m`$, of divided bracket $`t_i`$. Their multiples $`p^{s_i}w_{i,m}`$ are zero in $`B_m`$, by repeated application of the forward maps to the original relation $`v_i`$. Hence $`a_i\mapsto w_{i,m}\bmod\text{relations}`$ splits (5). Since $`w_{i,m+1}=p w_{i,m}`$, it has both compatibilities claimed in (3). An empty list of cyclic generators requires no delay.

If $`B_\infty`$ is finite, the descending submodules $`N_m`$ stabilize to their intersection, zero. More generally this sequence is cofinal among open neighborhoods of zero in $`B_\infty`$, by compactness and its zero intersection. Its consecutive kernels $`N_m/N_{m+1}`$ are elementary abelian; in particular lengths of the genuine-image factors can increase by at most the minimal number of O-generators of $`B_\infty`$ per step (use the elementary divisor theorem for submodules). None of this forces the second factor of (3) to disappear at any finite level.

## 5. Realizing arbitrary persistent torsion

Let $`V=O^d,\ d\ge4,\ W_0=\bigwedge^2V,\ n=\binom d2`$. Choose an r-dimensional binary or p-ary subspace $`H\subset W_0/pW_0`$ containing no nonzero decomposable bivector. Extend a lifted basis $`w_1,\dots,w_r`$ to an integral basis $`w_1,\dots,w_n`$ of $`W_0`$. Take a free central lattice $`T=O^n`$ with basis $`t_i`$, and prescribe positive integers $`s_1,\dots,s_r`$. Define $`L=V\oplus T`$ of class two by the alternating bracket map

```math
             \alpha(w_i)=p^{s_i}t_i\ (i\le r),\qquad
             \alpha(w_i)=t_i\ (i>r).
```

Jacobi is automatic. Over K the bracket map is an isomorphism, so $`B_\infty=0`$: after killing the central input wedges the bracket has zero kernel. The entire finite computation is already visible in $`W_0`$, for both the group and Lie rings, since central inputs commute and group commutators agree with the scaled central bracket. Explicitly

```math
                   B_m=\bigoplus_{i=1}^r O/p^{\min(m,s_i)}O .          \tag{6}
```

To prove it, the kernel modulo $`p^m`$ before taking the span of commuting wedges is generated integrally by $`p^{(m-s_i)_+}w_i`$ for $`i\le r`$ and $`p^m w_i`$ for $`i>r`$. Every decomposable vector in this kernel belongs to $`p^mW_0`$. Otherwise divide it by its content $`p^k`$ with $`k<m`$; the resulting reduction would be nonzero in H and decomposable. Division preserves decomposability by choosing a basis of the saturated rational plane and putting the scalar into one input. Conversely $`p^mW_0`$ lies in the commuting span. This proves (6). The reduction of the displayed i-th generator from $`m+1`$ to m multiplies its coefficient by

```math
                     p^{(m+1-s_i)_+-(m-s_i)_+}.
```

The formula also proves $`A=\bigoplus O/p^{s_i}O`$ directly: every integral vector on an individual bracket line lies in the original bracket lattice, since a primitive decomposable bivector has primitive image. With $`d=4,\ r=1`$ take $`H=\langle e_1\wedge e_2+e_3\wedge e_4\rangle`$, proving (1).

## 6. How many independent factors?

The largest possible dimension of a subspace H as above is

```math
                              r_{\max}=\binom d2-d                      \tag{7}
```

for $`d\ge3`$. The following direct proof is included to fix the field convention. On $`\mathbf F_{p^d}`$ use the alternating map

```math
                            (u,v)\longmapsto u v^p-u^p v .
```

It vanishes precisely on dependent pairs, by passing to $`v/u`$ when $`u\ne0`$. Its exterior kernel therefore has dimension at least (7).

Conversely, for a quotient of the exterior square with no independent pair mapping to zero, every fixed nonzero u induces an injection of the $`(d-1)`$-dimensional quotient by u into the target. If the target had dimension exactly $`d-1`$, these injections would all be isomorphisms. Every nonzero target functional would then give a nonsingular alternating form on the entire input. This is impossible for odd d. For even $`d\ge4`$ its Pfaffian is homogeneous of degree $`d/2<d-1`$ in the functional coordinates and must have a nonzero zero. Indeed summing $`1-F^{p-1}`$ over all inputs gives zero modulo p by expansion, since every monomial of $`F^{p-1}`$ has some exponent below $`p-1`$; the zero vector alone would give count one. This works in characteristic two as well. Hence (7) is exact. This finite-field fact is used as a construction tool, not claimed as a new extremal theorem.

For the class-two congruence problem the bound for **arbitrary integral lattices** can be one higher. Consider a lattice with $`d=\dim_K L_K/Z(L_K)\ge3`$. Write $`W'=[L_K,L_K]`$ and let $`K_0`$ be the rational kernel of $`\bigwedge^2 K^d\to W'`$, of dimension k. Put $`s=\dim_{\mathbf F_p}\operatorname{im}(S\to\bar Y/p\bar Y)`$. Then the desired number is $`\dim_K W'-s`$. For any fixed x the saturated lattice on $`[x,L_K]`$ lies in S, so s is at least its dimension.

If $`k>0`$, choose x with $`K_0\not\subset x\wedge K^d`$; there is such an x since the intersection of the stars of three independent vectors is zero. Thus $`[x,L_K]`$ has dimension at least $`d-1-(k-1)=d-k`$, giving (7) as an upper bound. If $`k=0`$, the preimage of $`\bar Y`$ in the rational exterior square is a full lattice, not necessarily the exterior square of an integral input lattice. In particular one must not assume the residue-field argument giving (7) still applies. The correct bound and the extra case are given in §7.

## 7. The extra factor and the rational alternating problem

For fixed $`d\ge3`$ the maximum number of generators of A among class-two lattices is

```math
                       \binom d2-d+\varepsilon_d ,
```

where $`\varepsilon_d=1`$ if and only if over K there is a linear map

```math
           P:\bigwedge^2 K^d\longrightarrow K^{d-1}
             \quad\text{with no nonzero decomposable in its kernel}.   \tag{8}
```

Otherwise it is zero. In particular $`\varepsilon_d=0`$ for odd d by the nonsingular alternating form argument of §6 over K. For $`d=4`$, $`\varepsilon_4=1`$ at **every** prime.

Indeed when $`k=0`$ each star has dimension $`d-1`$, so $`s\ge d-1`$. If equality holds choose an integral projection of $`\bar Y`$ onto $`O^{d-1}`$ inducing an isomorphism on the s-dimensional image of S modulo p. Every rational star intersects $`\bar Y`$ in a saturated lattice of rank $`d-1`$ inside S, so the projection restricts to an isomorphism on each such lattice. Composing with the rational bracket gives (8).

Conversely let (8) be given and identify the rational bracket with the identity onto its exterior square. Scale P to take the exterior square of the input lattice into $`O^{d-1}`$. Let $`S_0`$ be the span of all rational decomposable w with $`P(w)\in O^{d-1}`$. This is a full lattice. It contains all the integral input wedges, and is bounded since the compact set of primitive decomposable vectors in the input exterior lattice has image bounded away from zero. Compactness here follows from the closed Plücker equations or the finitely many unit-pivot charts. Moreover $`P(S_0)=O^{d-1}`$ since P is an isomorphism on every rational star. Split $`S_0=E\oplus F`$, with F the kernel of its projection. Take the target central lattice to be $`E\oplus F^+`$, enlarging each basis direction of F independently by a prescribed denominator $`p^{s_i}`$. A rational decomposable belongs to this target exactly when its projection is integral: one implication follows by construction, the other by the definition of $`S_0`$. Thus $`S=S_0,\ A=F^+/F`$. This realizes any positive exponents with the indicated maximum number of factors, and the limiting quotient is still zero. Formula (3) supplies the stabilized tower.

For $`d=4`$ take the unramified quadratic field E over K. In its quaternion algebra $`D=E+Ej`$, with $`j^2=p`$ and $`jx=\bar xj`$, the involution is $`\overline{x+yj}=\bar x-yj`$. The norm $`N_E(x)-pN_E(y)`$ has no nontrivial zero since nonzero norm valuations in the unramified extension are even. Thus every nonzero element is invertible. The map

```math
                          (u,v)\longmapsto\bar u v-\bar v u
```

takes values in the three-dimensional trace-zero subspace. If it vanishes, $`\bar u v`$ is scalar, so either u is zero or v is a scalar multiple of u. This proves (8) also at p=2, since this construction is over K of characteristic zero. Thus **three**, not two, independent persistent cyclic factors are possible already in total dimension ten. We do not decide (8) here for all even d.

## 8. Why dimension ten is minimal in class two for a finite limit

We prove that in class two, total dimension less than ten and $`B_\infty`$ finite imply $`A=0`$. Two linear facts give a short argument. In any rational target space, if single bracket values are p-adically dense, then $`S=\bar Y`$: approximate every integral vector by such values inside the lattice and use closedness. Here rational inputs are allowed since clearing denominators does not change the lines.

**Four input variables.** Write $`V=K^4,\ \alpha:\bigwedge^2 V\to W'`$ for the rational bracket. If the kernel contains a nonzero decomposable u, the set of single brackets is dense. Indeed the Pfaffian Q has nonsingular polar form. For any w with polar pairing $`b(w,u)\ne0`$, the vector $`w-Q(w)u/b(w,u)`$ has zero Pfaffian and projects to the same value. Such w are dense, proving the claim. In total dimension below ten the kernel is nonzero, since the center must contain $`W'`$ and $`\dim W'\le5`$. If $`B_\infty`$ is finite the kernel is rationally generated by decomposables, by the class-two bracket formula, so the claim applies. Three or fewer inputs require no argument since all bivectors are decomposable.

**At most four outputs.** Suppose now that $`\dim V=d\ge5,\ \dim W'=w\le4`$ and the rational alternating map $`\alpha`$ spans $`W'`$ with zero common radical. We prove that its single values are dense. Write $`[x,y]=\alpha(x\wedge y)`$. Choose x of maximal contraction rank r. Put $`U=[x,V],\ N=\ker[x,-]`$, and take $`e_1,\dots,e_r`$ with $`u_i=[x,e_i]`$ a basis of U. For every y and $`n\in N`$ we have $`[y,n]\in U`$. Indeed the columns of $`[x+t y,-]`$ on $`e_1,\dots,e_r,n`$ are dependent for all t; the linear term of their exterior product gives the assertion. Hence $`w\le r+\binom r2`$ by passing to V/N. If $`r=w`$ we are done.

If $`r=2,w=3`$, the induced form to $`W'/U`$ on $`V/N`$ is nondegenerate alternating. In an adapted basis, $`[y,n]=c_1(y)u_1+c_2(y)u_2`$. The quadratic term of the same column identity says that $`(c_1,c_2)`$ is proportional to the first two coordinates $`(y_1,y_2)`$ on $`V/N`$, identically as linear functions of y: $`y_1c_2-y_2c_1=0`$. Thus $`[y,n]=\lambda_n(y_1u_1+y_2u_2)`$ with a fixed scalar depending linearly on n. Since $`\lambda_x=-1`$, every n minus a suitable multiple of x is in the common radical, contrary to $`\dim N=d-2>1`$. This treats all remaining cases except $`r=3,w=4`$.

In that case the induced form on $`V/N`$ to $`W'/U=K`$ has rank two; arrange it to be the standard form in coordinates 1,2. Put $`C(y)`$ for the matrix of the U components of the three columns $`[y,e_i]`$, using a complement to U, and $`b(y)=(-y_2,y_1,0)`$ for their last row. Write $`c_n(y)`$ for the U column $`[y,n]`$. For a generic t the upper-left block $`I+tC(y)`$ is invertible. The rank-three condition says

```math
                       b(y)(I+tC(y))^{-1}c_n(y)=0.
```

This is a rational-function identity, by infinitude of K. At $`t=0`$ the first two entries of $`c_n(y)`$ are $`\lambda_n(y_1,y_2)`$ just as before. Put $`N_0=\ker(\lambda:N\to K)`$, so $`N=Kx+N_0`$ and $`[V,N_0]\subset Ku_3`$. Since $`d\ge5`$, $`N_0`$ is nonzero. Choose $`0\ne n\in N_0`$. Its third coefficient is a nonzero linear function by the zero common radical. The coefficient of t now implies $`b(y)C(y)e_3=0`$ as a polynomial identity (using $`e_3`$ here for the third coordinate column). Thus the first two entries of $`[y,e_3]`$ are also $`\mu(y_1,y_2)`$, while its last row is zero. Replacing $`e_3`$ by $`e_3+\mu x`$ gives

```math
                           [V,N_0+Ke_3]\subset Ku_3.
```

In particular the projected bracket on the three-dimensional quotient $`V/(N_0+Ke_3)`$ is an isomorphism of its exterior square onto $`W'/Ku_3`$. Choose a section containing x. For a dense open set of first inputs in that section the bracket with $`e_3`$ is nonzero, since $`[x,e_3]=u_3`$. The projected single values from those inputs and arbitrary second inputs are dense in the three-dimensional target: approximate each first member of a representing pair. Adding a scalar multiple of $`e_3`$ to the second input then adjusts the remaining coordinate arbitrarily, proving the claimed density in $`W'`$.

Finally $`d\ge5`$ in class two at total dimension at most nine forces $`w\le4`$, so the second fact applies. This proves minimality for a nonzero A in the stated finite-limit setting. We do not infer a minimum for unbounded nilpotency class or for arbitrary finite groups.

**Companion [T].** [Schur multipliers of scaled Lie modules with torsion](schur-comparison.md). The class-two lattice calculation in §5 can be read independently of the general comparison.
