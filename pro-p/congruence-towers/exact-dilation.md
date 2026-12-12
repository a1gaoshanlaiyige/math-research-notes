# Exact dilation and intrinsic slopes of commuting-quotient towers

*Research manuscript, 12 December 2026. From an analytic arc of bases to a single linear recurrence of lattices.*

## 1. What varies indefinitely?

Put $`K=\mathbf Q_p,\ O=\mathbf Z_p`$. Let L be a finite free Lie lattice over O, of arbitrary class or not nilpotent, $`\mathfrak g=L_K`$, and $`c=p^a`$, with $`a\ge1`$ for p odd and $`a\ge2`$ for p two. Use either $`G=\exp(cL)`$ or the Lie model $`cL`$. Write $`B_\infty`$ for the second homology modulo commuting classes, $`B_m`$ for the analogous quotient at power depth $`m+a`$, $`m\ge1`$, and $`N_m=\ker(B_\infty\to B_m)`$.

Two finite groups can affect the eventual tower. One is the torsion $`T\subset B_\infty`$. The other, described in [F], is

```math
             A=(L\cap\mathfrak g')\big/
                        \sum_{x,y\in L}(K[x,y]\cap L),
```

where the sum saturates individual bracket lines. They behave differently: reduction is the identity on T and multiplication by p on A. We now identify a rigid recurrence governing all the remaining variation.

Let

```math
   E=\mathcal B(\mathfrak g)=
    \ker(\partial:\Lambda^2_K\mathfrak g\longrightarrow\mathfrak g')
     \big/\big(d\Lambda^3_K\mathfrak g+
                \langle x\wedge y:[x,y]=0\rangle_K\big)
```

with $`\partial`$ the bracket and d the Jacobi differential. Let $`\pi`$ be projection from the rational cycle space to E, and $`\Lambda=\pi(\ker\partial\cap\Lambda^2_O L)`$. Define

```math
  \Gamma_m=\pi\left(
     \ker\partial\ \cap\
     \langle x\wedge y:x,y\in L,\ [x,y]\in p^m L\rangle_O\right).
                                                                    \tag{1}
```

The intersection is taken **after** spanning the near-commuting wedges.

**Theorem.**

1. The lattices $`\Gamma_m`$ are identical for the group and Lie towers, independently of the admissible scale c. There are simultaneous eventual isomorphisms

```math
       B_m\simeq T\oplus(\Lambda/\Gamma_m)\oplus A,
       \qquad\text{reduction}=(1,\text{quotient},p).                   \tag{2}
```

Only T in this description can depend on choosing the group or Lie model and on a for fixed L.
2. There are an integer $`P\ge1`$ and one K-linear automorphism D of E, diagonalizable over K with eigenvalues $`p^{d_i}`$, $`1\le d_i\le P`$, such that

```math
                          \Gamma_{m+P}=D\Gamma_m
                       \qquad\text{for every large }m.               \tag{3}
```

This is equality of sublattices of a fixed rational vector space, not just an equality of elementary divisors. No simultaneous diagonalizability of the individual lattices is assumed.
3. The rates $`d_i/P`$ counted with multiplicity are intrinsic to $`\mathfrak g`$. More precisely the growth of the least scalar exponent needed to put an individual nonzero v into the lattices,

```math
            s(v)=\lim_{m\to\infty}
                   \frac{1}{m}\min\{h\in\mathbf Z:p^h v\in\Gamma_m\},
                                                                    \tag{4}
```

exists. Its sublevel spaces (including 0) define an increasing rational-indexed filtration of E functorial for **all** K-Lie maps. Neither lattice nor comparison choices affect it.
4. Ordering the slopes increasingly with multiplicities, the Smith exponents of $`\Lambda/\Gamma_m`$, padded by zeros to $`\dim E`$, are eventually $`s_i m+b_{i,m\bmod P}`$, for constants $`b_{i,r}\in\mathbf Q`$. In particular the series $`\sum_{m\ge1}|B_m|t^m`$ is rational, with denominator dividing $`1-p^{\sum_i d_i}t^P`$.

The linear operator D itself need not be canonical. An important distinction in (3) is that D acts on the varying **kernel lattice**, not necessarily on the ambient integral lattice $`\Lambda`$.

## 2. Removing the finite parts

By [F, (3)–(4)], $`B_\infty`$ maps onto $`\Lambda`$ with torsion kernel T: tensoring with K kills the dyadic Jacobi correction, and commuting rational pairs can be scaled to integral ones. In the finite-level formula the denominator in $`\Lambda^2_O L`$ has generators $`c\,d\Lambda^3_O L`$ and

```math
                      x\wedge y+\eta(x,y),\qquad [x,y]\in p^m L,
```

where every $`\eta`$ lies in the integral Jacobi image. Removing each $`\eta`$ and each Jacobi generator changes neither the condition that a sum is a cycle nor its projection to E. Hence the image of $`N_m`$ in $`\Lambda`$ is exactly (1) **at each level**.

The $`N_m`$ descend with zero intersection and are cofinal among neighborhoods of zero in the compact module $`B_\infty`$, by [F, §§3–4]. Choose a free splitting over $`\Lambda`$. If $`p^bT=0`$, then for large m
$`N_m\subseteq p^b B_\infty`$, contained in this free summand. Thus (2) follows from the compatible splitting in [F]. We also have

```math
                 p^m\Lambda\subseteq\Gamma_m,\qquad
        p\Gamma_m\subseteq\Gamma_{m+1}\subseteq\Gamma_m,
                  \qquad\bigcap_m\Gamma_m=0.                          \tag{5}
```

The first two assertions follow directly from (1), the last from the preceding compactness argument. Alternatively the last follows by stabilization of residues of the nested compact sets of generating pairs, as in [F, §3].

We will use semialgebraicity in the following precise sense: the set of $`(t,v)`$ with $`t\in K^\times,\ v_p(t)=m\ge1,\ v\in\Gamma_m`$ is definable over K in the p-adic semialgebraic language. Indeed use (1). The linear quotient map has fixed K coefficients in chosen bases. The near-pair test amounts to $`[x,y]\in tL`$. A span of even an infinite subset of $`O^q`$ is generated by at most q members of that subset: use the submodule theorem over O, pass to the span modulo p times **itself**, choose a basis among the images, and use Nakayama. Thus (1) can be written with a bounded number of existentially quantified pairs and integral scalars, together with fixed linear and polynomial conditions. There is no need to choose a definable function $`m\mapsto p^m`$.

## 3. A lattice lemma and its analytic input

We prove (3) more generally for any descending sequence $`J_m`$ of full sublattices in $`O^r`$, with $`\bigcap_mJ_m=0`$, satisfying the same semialgebraicity condition as above. If $`pJ_m\subseteq J_{m+1}`$, the exponent bound in (3) follows; the other conclusions of the lemma do not require that bound. We may assume $`r>0`$.

The only analytic ingredients are the following two standard facts. We cite [Cluckers–Comte–Loeser, Lemma 1.4.4 and §1.4, pp. 968–969](https://rcluckers.perso.math.cnrs.fr/prints/CCL_Helv.pdf#page=7), for finite extensions of $`\mathbf Q_p`$, specialized here to K.

* At an accumulation point of a semialgebraic set there is a K-power-series arc through the point whose nonzero small parameters lie in the set. The power series converge near zero.
* For a semialgebraic $`X\subset K`$, membership of $`p^n`$ in X is ultimately periodic in n. Indeed by one-variable cell decomposition each cell imposes valuation bounds and a multiplicative power-coset condition on $`t-b`$. For nonzero b the conditions stabilize at $`t=p^n\to0`$, since each nonzero power coset is open. At $`b=0`$, the bounds stabilize and the coset condition is periodic along powers of p. Singleton cells cause no difficulty.

Consider all pairs $`(t,B)`$, $`v_p(t)=m\ge1`$, such that B is a matrix whose columns are an O-basis of $`J_m`$. This condition is semialgebraic by requiring nonzero determinant, membership of the columns, and containment of $`J_m`$ in $`BO^r`$ using a universal quantifier. Since the $`J_m`$ descend to zero in a compact module, all their elements tend uniformly to zero. Thus $`(0,0)`$ is an accumulation point of these pairs. The first fact gives an arc

```math
                    u\longmapsto\big(t(u),B(u)\big)
```

of convergent power series vanishing at zero. For every sufficiently small $`u\ne0`$ we have

```math
                B(u)O^r=J_{b+qv_p(u)}
                   \quad\text{for some }q\ge1,\ b\in\mathbf Z,        \tag{6}
```

by the leading term of $`t(u)`$. In particular the left lattice is unchanged when u is multiplied by any unit.

The ring of convergent power-series germs in u over K is a discrete valuation ring for the **u-adic** order: a nonzero germ is a power of u times a unit, by shrinking the convergence disc if necessary. Smith reduction over that ring gives

```math
       B(u)=U(u)\,u^{\mathbf e} V(u),\qquad
     u^{\mathbf e}=\operatorname{diag}(u^{e_1},\ldots,u^{e_r}),\qquad
       1\le e_1\le\cdots\le e_r,                                      \tag{7}
```

with U and V invertible at zero. The exponents are positive since $`B(0)=0`$. Since $`\mathrm{GL}_r(O)`$ is open, $`V(u)O^r=V(0)O^r=:M`$ for small u.

## 4. Shell invariance rules out moving poles

Put $`U_0=U(0)`$ and $`H(u)=U_0^{-1}U(u)`$. The critical assertion is that

```math
                  R(u)=u^{-\mathbf e}H(u)u^{\mathbf e}
                       \quad\text{extends invertibly at zero}.        \tag{8}
```

Without the unchanged lattice on each valuation shell this would be false for general analytic matrices.

For each $`z\in O^\times`$, comparing (6) at $`zu`$ and u shows that

```math
            u^{-\mathbf e}H(u)^{-1}H(zu)u^{\mathbf e} z^{\mathbf e}
```

preserves M and is therefore bounded as $`u\to0`$. Removing $`z^{\mathbf e}`$ on the right preserves boundedness. For entries i,j with $`e_i>e_j`$, the coefficient of $`u^k`$ in $`(H(u)^{-1}H(zu))_{ij}`$ vanishes whenever $`k<e_i-e_j`$: otherwise this entry after conjugation has a pole. Write $`H(u)=\sum H_k u^k,\ H_0=I`$. The coefficient in question is a polynomial in z whose $`z^k`$-term has coefficient $`(H_k)_{ij}`$. Since it vanishes for all units z, $`(H_k)_{ij}=0`$. This proves regularity in (8); the determinant is unchanged by conjugation and is one at zero, proving invertibility. In particular $`R(u)M=R(0)M=:M_0`$ for all small u.

On taking $`u=p^n`$, (6) now becomes

```math
               J_{b+qn}=U_0\,P_n\,M_0,\qquad
                          P_n=\operatorname{diag}(p^{n e_i}),         \tag{9}
```

for every sufficiently large n. This controls the sublattices themselves on one arithmetic progression.

## 5. Recovering all the intermediate steps

For $`0\le j<q`$, the lattices

```math
                   M_{n,j}=P_n^{-1}U_0^{-1}J_{b+qn+j}
```

are all contained between $`P_1M_0`$ and $`M_0`$, by nesting and (9). There are only finitely many such intermediate lattices. For each one M' and each j, the condition $`M_{n,j}=M'`$ amounts to membership of $`p^n`$ in the semialgebraic set

```math
           \{u\in K^\times:b+j+qv_p(u)\ge1,\quad
              J_{v_p(p^{b+j}u^q)}=U_0 u^{\mathbf e} M'\}.
```

This uses the same lattice equality test as in §3, with any fixed basis of M'. It follows by the second analytic fact that the $`M_{n,j}`$ are jointly eventually periodic in n, say with period l. Hence at **all** sufficiently large levels

```math
           J_{m+q l}=U_0P_l U_0^{-1}J_m.                               \tag{10}
```

If $`pJ_m\subseteq J_{m+1}`$, then $`p^q M_0\subseteq P_1M_0`$. Projecting onto each coordinate line gives $`e_i\le q`$. Take $`P=ql,\ d_i=l e_i`$, and the dilation $`U_0P_lU_0^{-1}`$. This proves (3), with no assertion that $`M_0`$ or the intermediate lattices are coordinatewise split.

## 6. The slope flag and its functoriality

For any one of the finitely many lattices $`M_{n,j}`$, there is a uniform constant h such that

```math
                    p^h O^r\subset M_{n,j}\subset p^{-h}O^r .
```

Consequently for $`v=U_0 w\ne0`$, the least exponent in (4) at $`m=b+qn+j`$ equals

```math
                   \max_{i:w_i\ne0}(ne_i-v_p(w_i))+O(1).
```

Its limiting ratio is $`\max_{i:w_i\ne0}e_i/q`$. In particular the sublevel spaces are the spans of the corresponding slow eigenvectors, and the dimension jumps recover the multiset of rates with multiplicities.

For a K-Lie map $`f:\mathfrak g\to\mathfrak h`$, the induced map $`f_*`$ on E is well-defined since Jacobi and commuting wedges map to the corresponding relations. Take full Lie lattices $`L,L'`$ and $`h\ge0`$ with $`p^h f(L)\subseteq L'`$. From (1),

```math
               p^{2h} f_*\Gamma_m(L)
                    \subseteq\Gamma_{m+h}(L')
                    \subseteq\Gamma_m(L').                            \tag{11}
```

Indeed replace each pair by $`p^hf(x),p^hf(y)`$; its bracket belongs to $`p^{m+h}L'`$, while any linear combination with zero total bracket still has zero total bracket after applying the scaled exterior map. This proves $`s(f_*v)\le s(v)`$ when the image is nonzero. Applying the two identity maps between any two lattices yields independence of the entire flag from the lattice. This proves assertion 3.

## 7. Smith exponents and the counting series

Write E in a basis of $`\Lambda`$, and fix a residue class of m modulo P; for $`m=h+nP`$ large the columns of

```math
                      U_0\operatorname{diag}(p^{n d_i})V_h
```

form a basis of $`\Gamma_m`$, for an invertible fixed K-matrix $`V_h`$, by (10). The minimum valuation of all k-minors is the minimum entry valuation of the kth exterior matrix. Expanding by weights, its lowest exponent of $`p^n`$ is $`\sum_{i\le k}d_i`$ and the coefficient matrix there is nonzero: it is the nonzero projection onto the lowest-weight exterior indices multiplied on both sides by invertible matrices. Thus for large n the minimum valuation is exactly $`n\sum_{i\le k}d_i`$ plus a constant depending on k and h. Subtract consecutive values to obtain the stated Smith formulas. In (2) the exponent sums increase by $`\sum d_i`$ at each P-step, proving the denominator statement. For $`E=0`$, take $`P=1`$ and an empty slope list throughout.

**Scope.** This is an exact eventual recurrence for a fixed rational Lie algebra and lattice, not an effective uniform bound on its starting level. It imposes no regularity beyond the displayed lattice conditions in the abstract lemma. The rational slope flag need not prescribe the finite groups T or A.

**References and dependencies.** [F] [*Persistent finite-level classes with zero inverse limit*](persistent-classes.md), §§2–4; [T] [*Schur multipliers of scaled Lie modules with torsion*](schur-comparison.md) for the group formula used there. For curve selection and one-variable cells see R. Cluckers, G. Comte and F. Loeser, [*Local metric properties and regular stratifications of p-adic definable sets*](https://rcluckers.perso.math.cnrs.fr/prints/CCL_Helv.pdf), §§1.4.1–1.4.4. These analytic facts, together with ordinary linear algebra over a discrete valuation ring, suffice for the abstract lattice assertion.
