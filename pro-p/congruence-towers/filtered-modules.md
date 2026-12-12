# Every eventually dilating filtered module occurs in class two

*Research manuscript, 12 December 2026. A classification of the image towers, including torsion, integral coupling of slopes and every exceptional level.*

## 1. The inverse problem

Fix a prime p and set $`O=\mathbf Z_p,\ K=\mathbf Q_p`$. Write B for second homology over O modulo the closed span of commuting torus classes; we use continuous homology for pro-p groups. The Lie version is the quotient of bracket cycles by Jacobi boundaries and wedges of commuting pairs.

Given a finite free O-Lie lattice L, take $`G=\exp(p^hL)`$ with $`h\ge1`$ at odd p and $`h\ge2`$ at two. Write $`B_\infty=B(G)`$, $`B_m=B(G/G^{p^{m+h}})`$ for $`m\ge1`$; in the Lie version take $`p^hL`$ and its quotients by $`p^{m+h}(p^hL)`$. The image tower consists of $`B_\infty`$ with the descending kernels of its maps to $`B_m`$. This retains the transition maps on the images, not just their orders or isomorphism types.

**Theorem.** Let B be a finitely generated O-module and $`N_0=B,\ N_1,N_2,\ldots`$ submodules. The following are equivalent.

1. This filtered module occurs as the image tower in one of the preceding models.
2. We have

```math
       pN_m\subseteq N_{m+1}\subseteq N_m\quad(m\ge0),\qquad
                    \bigcap_{m\ge0}N_m=0.                                      \tag{1}
```

Put $`\Lambda=B/B_{\rm tors}`$ and $`\Gamma_m`$ equal to the image of $`N_m`$ in $`\Lambda`$. There are $`P\ge1`$ and a K-linear automorphism D of $`\Lambda_K`$, diagonalizable over K with eigenvalues $`p^d`$, $`1\le d\le P`$, such that

```math
                        \Gamma_{m+P}=D\Gamma_m
                              \qquad\text{for all sufficiently large }m.         \tag{2}
```

For $`\Lambda=0`$ the last condition is empty.
3. There is a **class-two** O-Lie lattice L with saturated derived lattice, working simultaneously at every permitted scale and for both group and Lie homology, with compatible identifications

```math
             \boxed{\quad B_\infty=B,\qquad B_m=B/N_m
                    \quad(m\ge1),\quad\text{all maps ordinary quotients}.\quad} \tag{3}
```

Condition (2) concerns the actual embedded lattices, with one D on every sufficiently late level. No simultaneous integral splitting is assumed. In particular a given higher-class image tower can be reproduced in class two even if its slopes are integrally coupled, its limit has torsion or its first levels are exceptional. This does **not** classify the extra cokernels of $`B_\infty\to B_m`$ in the original tower.

The implication 1 to 2 is [D, §§1–5], including the compactness and p-step results of [F]. In fact, given (1), one may replace (2) by p-adic semialgebraicity of

```math
   \{(t,v):t\in K^\times,\ \nu(t)\ge1,\ v\in\Gamma_{\nu(t)}\},
                   \qquad \nu(p)=1,
```

by the lattice lemma of [D] in one direction and the realization plus [D, §2] in the other. The implication 3 to 1 is immediate. We prove 2 to 3 here; that construction is independent of the analytic inputs in [D] and of the general group comparison.

The proof has two main steps. We encode the lattice sequence by values of finitely many quadratic forms under quadratic congruence constraints. We then convert such a quadratic system to a single rectangular matrix space. Two auxiliary variables permit exact rank-one matrices to span all unwanted coordinates integrally. A small unramified extension is used only for interpolation and is removed at the end.

## 2. Lifting the filtration to a free module

Choose a splitting $`B=\Lambda\oplus T`$ with T finite. Take a free cover $`\widetilde T\to T`$ with kernel J. Set

```math
                U=\Lambda\oplus\widetilde T=O^r,\qquad
                M_m=\text{preimage of }N_m\text{ in }U,\qquad
                M_\infty=0\oplus J .
```

Thus $`pM_m\subseteq M_{m+1}\subseteq M_m,\ \bigcap M_m=M_\infty`$. In particular $`p^m U\subseteq M_m`$. By compactness the $`N_m`$ eventually lie in $`p^eB`$ for any fixed e: otherwise a nested family of compact sets outside $`p^eB`$ has a common point. Taking $`p^eT=0`$ shows

```math
                      M_m=\Gamma_m\oplus J\quad(m\gg0).                        \tag{4}
```

For each distinct eigenvalue $`p^d`$ of D denote its spectral projection by $`E_d`$. There is a common $`C\ge1`$ such that

```math
                  p^C E_d\Gamma_m\subseteq\Gamma_m
                         \qquad\text{for all large }m\text{ and all }d.         \tag{5}
```

Indeed choose it on one complete set of eventual residue classes and transport by D, which commutes with every $`E_d`$. Since $`\Gamma_m`$ shrink uniformly to zero, $`E_d\Gamma_m\subseteq\Lambda`$ at all sufficiently late levels, **without** the factor $`p^C`$. The uniform shrinking follows from (4) and compactness.

Choose the integers $`O'`$ of a finite unramified extension with $`|O'/p|>4`$, writing $`M'_m=O'\otimes_O M_m`$ and similarly for other submodules. Choose H a multiple of the exponent of the finite group $`(O'/p^C)^\times`$, large enough that $`b=HP\ge C`$. Choose a start S so that (2), (4), (5) and the integrality just proved hold for every $`m\ge S`$. If $`\Lambda=0`$, omit all spectral choices and all tail blocks below, choosing S for (4).

## 3. Quadratic systems for all levels at once

We construct finitely many homogeneous quadratic scalar forms $`P_j(z)`$ and one homogeneous quadratic vector $`F(z)\in U`$, all with coefficients in O. The desired properties, for every $`m\ge1`$, are

```math
 \begin{split}
  & z\text{ integral over }O',\quad P_j(z)\in p^m O'\ \forall j
                                       \ \Longrightarrow\ F(z)\in M'_m;         \tag{6}\\
  & M_m\text{ is generated over O by }p^m U\text{ and values }F(z)
          \text{ at }O\text{-inputs with }P_j(z)\in p^m O\ \forall j.             \tag{7}
 \end{split}
```

Use disjoint variables for each block, take the union of their constraints and the sum of their output vectors. A single block is activated by setting all other inputs to zero.

**Permanent relations.** For each generator $`v`$ of $`M_\infty`$, take output $`v Z^2`$ with no constraint.

**Exceptional levels.** For each $`1\le s<S`$ and each basis vector v of the lattice $`M_s`$, take output $`vZ^2`$ with constraint $`p^s Z^2\equiv0`$. If tested modulo $`p^m`$, the value lies in $`p^{(m-s)_+}M'_s\subseteq M'_m`$. The choice $`Z=1`$ realizes v at level s.

**Tail blocks.** For each $`S\le s<S+b`$ and each O-basis vector v of $`\Gamma_s`$, take variables $`Z_0,\ldots,Z_b`$ and impose

```math
 \begin{split}
 Z_i Z_j-Z_k Z_l&\equiv0\qquad(i+j=k+l),\\
       p^s Z_0 Z_b&\equiv0,\qquad p^s Z_b^2\equiv0.                             \tag{8}
 \end{split}
```

All indices run from 0 to b. The output in the $`\Lambda`$-part is

```math
                          \sum_d (E_d v)\, Z_0 Z_{Hd}.                            \tag{9}
```

It has integral coefficients by the choice of S. With $`Z_i=p^{ni}`$, $`n\ge0`$, these constraints hold at $`m=s+nb`$, giving precisely $`D^{Hn}v`$. Therefore the values at that level span $`\Gamma_m`$. Together with (4) and the previous blocks this proves the generation in (7), subject to the containment (6).

## 4. Why no unintended branch supplies a smaller value

We verify (6) for a tail block. Divide its variables by their common content $`p^l`$ if necessary: for $`2l\ge m`$ the assertion is automatic, and otherwise it suffices to solve the primitive problem at $`m-2l`$ since $`p^{2l}M'_{m-2l}\subseteq M'_m`$. Thus assume one $`Z_i`$ is a unit. Then $`Z_0`$ or $`Z_b`$ is a unit: the least index with unit value cannot be strictly between them by $`Z_i^2\equiv Z_{i-1}Z_{i+1}\bmod p`$.

If $`Z_0`$ is a unit, the first constraints of (8) give

```math
                       Z_i\equiv Z_0 t^i\bmod p^m,\qquad t=Z_1/Z_0 .
```

For $`t=0`$, the output vanishes modulo $`p^m`$. Otherwise write $`t=p^n u,\ u\in (O')^\times`$. Then $`s+nb\ge m`$, and modulo $`p^m`$ the output is

```math
           Z_0^2 D^{Hn}\left(v+\sum_d(u^{Hd}-1)E_d v\right).
```

The vector in parentheses lies in $`\Gamma'_s`$, since $`u^{Hd}\equiv1\bmod p^C`$ and (5) holds. Thus the value lies in $`\Gamma'_{s+nb}+p^mU'\subseteq M'_{s+nb}+p^mU'\subseteq M'_m`$, since $`s+nb\ge S`$, even when $`m<S`$. We use (5) rather than assuming the individual projections preserve the integral lattice.

If $`Z_0`$ is not a unit, $`Z_b`$ is one, so $`m\le s`$ by the last constraint in (8). Backward recurrence gives $`Z_i\equiv Z_b t^{b-i}\bmod p^m`$, where $`t=Z_{b-1}/Z_b`$ is a nonunit. Hence $`Z_0\in p^bO'+p^mO'`$. As $`b\ge C`$, each summand in (9) lies in $`\Gamma'_s+p^m\Lambda'\subseteq M'_s+p^mU'\subseteq M'_m`$, using $`s\ge S`$. This proves (6). In all these calculations the summands $`E_dv`$ themselves are integral, so replacing monomials modulo $`p^m`$ loses no precision.

**Adding unused linear directions.** We will need one additional property, concerning the formal coefficient slots of the quadratic forms, not their values on actual inputs. For $`1\le i\le r`$ add variables $`x_i,y_i`$, constraints $`x_i^2,y_i^2`$, and add $`x_i y_i`$ to output $`F_i`$. Properties (6)–(7) are unchanged: if both squares vanish modulo $`p^m`$, so does their product $`x_i y_i`$. However the formal slot $`x_i y_i`$ occurs with coefficient one in $`F_i`$, and occurs nowhere else. In particular on formal quadratic-coordinate vectors the output map, restricted to the common kernel of all constraints, is split surjective. 
Perform the same operation on every original constraint: replace $`P_j`$ by $`P_j+a_j b_j`$ with fresh variables $`a_j,b_j`$, and add $`a_j^2,b_j^2`$ to the list of constraints. The extra squares themselves already have private slots. This has no effect on (6) or (7), since the mixed product vanishes to the required precision whenever the two squares do, and the witnesses can take both new variables zero. Hence **each constraint and each output** has a private monomial with unit coefficient, absent from all the others. In particular the combined formal coefficient map to all constraint and output coordinates is split surjective. We continue to use $`P_j,F,z`$ for the enlarged system, adding an unused variable if necessary to make the list z nonempty.

## 5. The two auxiliary columns

Here we prove the reduction from the quadratic system (6)–(7) to integral rank-one matrices. All polynomial and matrix modules in this section are over $`O'`$ unless specified. Use column indices $`z_1,\ldots,z_n,A,B_*`$, with $`B_*`$ just a variable name distinct from the module B. Use as row indices the degree-three monomials in these variables **not** divisible by $`AB_*`$. A matrix entry has a row monomial and a column variable; call their product its label.

Call an entry pure if its label is not divisible by $`AB_*`$. Impose equality of all pure entries with the same label. Do not impose such an equality on the mixed entries. The latter form two independent columns of slots:
* column $`B_*`$ on rows divisible by A;
* column A on rows divisible by $`B_*`$.

For a homogeneous quadratic form $`Q=\sum_\alpha Q_\alpha z^\alpha`$, let

```math
   Q_+(M)=\sum_\alpha Q_\alpha M_{A z^\alpha,B_*},\qquad
   Q_-(M)=\sum_\alpha Q_\alpha M_{B_*z^\alpha,A}.
```

Impose the additional linear conditions

```math
         (P_j)_+(M)=(P_j)_-(M)=0\quad\text{for every }j,\qquad
                             F_+(M)=F_-(M).                                    \tag{10}
```

Let $`\mathcal R'`$ be the submodule of solutions of all these linear conditions including the pure equalities, and $`G(M)=F_+(M)`$. By the unused slots of §4 there is a section $`\mu:(O')^r\to\mathcal R'`$ for G: for coordinate i put 1 in both slots labeled by $`AB_*x_i y_i`$ and zero elsewhere. Set

```math
       R_0=\ker(G|_{\mathcal R'}),\qquad
                 R=R_0\oplus\mu(U)\subseteq\mathcal R' .                        \tag{11}
```

Here the last summand is over the ground ring O, not $`O'`$. The module R is saturated over O: $`\mathcal R'`$ is the kernel of a linear map to a free module, and $`(O')^r/O^r`$ is O-torsion-free. The auxiliary slots in §4 are essential to permit every vector in (11), even when no actual integral input gives it.

**The pure and invisible coordinates.** The full $`O'`$-module $`R_0`$ is spanned over $`O'`$ by integral rank-one matrices lying in $`R_0`$. Indeed its mixed part is the direct sum of the two kernels defined by the separate constraints and zero outputs in the respective columns. Every nonzero element of either kernel, with all other entries set to zero, is supported in a single column, hence rank one. For its pure part evaluate the row monomials and column variables at the same input $`(z,A,B_*)`$ with $`B_*=0`$ or $`A=0`$, and take the outer product. The mixed entries vanish and each pure label has precisely its corresponding degree-four monomial value. These integral matrices span every pure label vector: multivariate interpolation on five distinct residue representatives in each variable has unit Vandermonde determinants and extracts each coefficient, since each exponent is at most four. Each pure label occurs on at least one of the two axes. This proves the integral spanning assertion.

**Lower bound.** Suppose an integral rank-one matrix M belongs to $`R+p^m\mathrm{Mat}(O')`$. Write its factors as a row-index vector $`r_I`$ and primitive column-index vector $`c=(z,A,B_*)`$, moving all content into the row-index vector. At least one of $`(z,A)`$ and $`(z,B_*)`$ is primitive; suppose it is $`(z,A)`$. Choose a unit coordinate $`c_l`$ there. From the pure equalities modulo $`p^m`$,

```math
             r_I c_l\equiv r_{I-e_j+e_l}c_j\pmod{p^m}
```

for every degree-three index I supported on this side and every j occurring in I. Replacing one variable at a time proves

```math
             r_I\equiv w c^I\pmod{p^m},\qquad
                   w=r_{3e_l} c_l^{-3}\in O'
```

on that whole side. Consequently (10) implies

```math
                 G(M)\equiv wAB_* F(z),\qquad
                          wAB_*P_j(z)\equiv0\pmod{p^m}.                        \tag{12}
```

If only the other side is primitive use the minus slots and the equality of the two outputs. When $`\nu(wAB_*)=l<m`$, apply (6) at $`m-l`$. This gives $`G(M)\in p^l M'_{m-l}+p^m U'\subseteq M'_m`$; for $`l\ge m`$ or zero scalar this holds directly. Thus

```math
                 M\in R+p^m\mathrm{Mat}(O'),\ \operatorname{rank} M\le1
                           \quad\Longrightarrow\quad G(M)\in M'_m.              \tag{13}
```

**Upper bound.** Each $`O`$-input z from (7) supplies an integral rank-one matrix in $`\mu(F(z))+R_0+p^m\mathrm{Mat}(O')`$. Indeed evaluate the same monomials at $`(z,1,1)`$. Pure equalities hold, the two output slots give $`F(z)`$, and the two copies of each constraint give $`P_j(z)\equiv0`$. To justify the asserted congruence to an **integral** solution, one must ensure that reduction modulo $`p^m`$ of the constraints has no nonsaturated row-span defect. We arrange this explicitly in the next paragraph.

For each constraint subtract its actual evaluated value in its private slot on **each** side. This changes each entry by a multiple of $`p^m`$, enforces (10) exactly and does not change the outputs, since the private slots do not occur elsewhere. The corrected matrix, not required to have rank one, lies in $`\mu(F(z))+R_0`$. It is the original rank-one matrix that we use for the congruence. At the infinite level the permanent-relation witnesses satisfy the constraints exactly.

## 6. Realizing the matrix space by a Lie lattice

Let $`V'`$ be the sum of the free row- and column-index modules over $`O'`$, viewing the rectangular matrices as the cross block of $`\Lambda^2_{O'}V'`$. Let V be the underlying O-module. Use the natural epimorphism

```math
                         q:\Lambda^2_O V\to\Lambda^2_{O'}V' .
```

Its kernel is generated by the decomposable wedges $`z\wedge\alpha z`$, $`z\in V,\ \alpha\in O'`$. In fact expanding on $`x+y`$ modulo these wedges gives $`x\wedge\alpha y=\alpha x\wedge y`$. On an $`O'`$-basis of $`V'`$ this leaves only distinct basis pairs with a single coefficient in $`O'`$, mapping independently to the corresponding direct sum of copies of $`O'`$.

Put

```math
               L=V\oplus(\Lambda^2_{O'}V'/R),\qquad
                       [x,y]=q(x\wedge y)\bmod R
```

with the second summand central. This is a finite free O-Lie lattice by saturation, of class two with derived lattice equal to its second summand. For $`m\ge1`$ put

```math
       D_m=\langle x\wedge_{O'}y : x,y\in V',\
                   x\wedge_{O'}y\in R+p^m\Lambda^2_{O'}V'\rangle_O .
```

Use $`D_\infty`$ for membership in R itself. After killing wedges with central inputs and the decomposable kernel of q, the class-two formula is

```math
           B_\infty=R/D_\infty,\qquad
           B_m=R/(R\cap D_m),                                                   \tag{14}
```

with the ordinary reductions. For the Lie calculation, the condition on a cycle at depth $`m+h`$ is membership in $`R+p^m\Lambda^2_{O'}V'`$, since the bracket is scaled by $`p^h`$; all Jacobi terms have a central input, and $`p^m\Lambda^2_{O'}V'\subseteq D_m`$. The same calculation for groups is justified independently in §7.

By the integral spanning assertion in §5, $`R_0\subseteq D_\infty`$: every $`O'`$-multiple of an integral rank-one matrix of $`R_0`$ is itself represented by a wedge with two inputs in V. Also $`p^m\mu(U)\subseteq D_m`$. Hence (7) and the upper bound in §5 give

```math
                 R_0+\mu(M_m)\subseteq R\cap D_m,\qquad
                 R_0+\mu(M_\infty)\subseteq D_\infty .
```

For the reverse inclusion, extend G by zero on the two noncross blocks. If a generating near wedge has content $`p^l`$ with $`l<m`$, divide it by this content. The result belongs to $`R+p^{m-l}\Lambda^2_{O'}V'`$ by saturation over O. Both outside blocks vanish modulo $`p^{m-l}`$, so there is a cross unit pivot. Every two-by-two minor of the cross block lies in $`p^{2(m-l)}`$ by the four-index Plücker relation. The pivot column times the pivot row divided by the unit pivot thus replaces the cross block by an integral rank-one matrix modulo $`p^{m-l}`$. Formula (13) and multiplication back give $`G`$ of the original wedge in $`p^l M'_{m-l}\subseteq M'_m`$. Content at least m is automatic. The result persists under O-linear combinations; for elements of R we have $`G(R)=U`$, and $`U\cap M'_m=M_m`$ by scalar extension over a discrete valuation ring, or by a basis of $`O'`$ over O containing 1. We conclude

```math
                 R\cap D_m=R_0\oplus\mu(M_m),\qquad
                 D_\infty=R_0\oplus\mu(M_\infty).
```

For the second equality it suffices to intersect the upper bounds over all m. Equations (14) now give $`U/M_\infty=B`$ and $`U/M_m=B/N_m`$ simultaneously. Nothing in the construction depends on h.

## 7. Elementary group justification of the class-two formula

Here is a direct proof to clarify the integral and dyadic conventions. Let P be a finitely generated pro-p group with central closed subgroup Z and abelian quotient $`V_0=P/Z`$, all of finite O-module type on the abelian sides. Let $`\beta:\Lambda^2_O V_0\to Z`$ be its commutator map. Then naturally for maps respecting the central subgroups,

```math
                  B(P)=\ker\beta\big/
                      \langle x\wedge y:\beta(x,y)=0\rangle_O.                  \tag{15}
```

Take Pontryagin duals with $`I=\mathbf Q_p/\mathbf Z_p`$ discrete. The continuous bar complex with O coefficients dualizes to the continuous cochain complex with coefficients I, and the antisymmetric cycle for a commuting pair evaluates on a continuous two-cocycle as the difference of its two ordered values. Thus the dual of the left side consists of central extensions by I represented by continuous cocycles in which commuting pairs lift to commuting pairs. In each such extension E, the preimage of Z is central. The lifted commutator is an alternating biadditive map on $`V_0`$ with values there and restricts to an I-valued character on $`\ker\beta`$ killing its decomposable generators. More formally its range is in a compact abelian pro-p subgroup of the preimage: the normalized cocycle has finite image in a finite subgroup $`I_0\subset I`$, and $`I_0\times P`$ with the cocycle law is a compact pro-p representative containing all commutators. Continuous biadditivity is therefore O-bilinearity. Equivalent cocycles induce the same character, and addition gives addition of characters.

Every character on the right of (15) arises in this way. Extend it from $`\ker\beta`$ to $`\Lambda^2_O V_0`$ by divisibility of I, using the submodule theorem over O or injectivity over a principal ideal domain. It remains continuous since the module is of finite type and the images of generators have bounded order. In cyclic coordinates on $`V_0`$, if the extension is $`\chi`$, the continuous cocycle

```math
                  (x,y)\longmapsto
                     \sum_{i<j}x_i y_j\,\chi(e_i\wedge e_j)
```

has antisymmetrization $`\chi`$ and is well-defined also on torsion coordinates. Inflate to P. Its commuting-pair property follows from the prescribed vanishing.

Finally, if the lifted commutator character vanishes on $`\ker\beta`$, the lifted commutator factors through a continuous section $`s:\operatorname{im}\beta\to E`$ over the derived subgroup. The quotient $`E/s(\operatorname{im}\beta)`$ is an abelian extension of $`P/P'`$ by I. It splits continuously: lift the free generators of $`P/P'`$ inside the compact pro-p representative just described, and adjust lifts of the finitely many finite cyclic generators by elements of I to kill their prescribed powers, using divisibility. Each resulting cyclic lift is continuous, and there are only finitely many factors. The associated retraction to I gives a continuous retraction of E to I, so the original central extension is split. This proves (15) by duality. Naturality follows from the lifted-commutator description, not from a choice of cyclic coordinates.

Apply (15) to the class-two group on the module L with law $`X*Y=X+Y+(p^h/2)[X,Y]`$, taking Z to be the central second summand, and similarly modulo $`p^{m+h}`$. Powers by $`p^{m+h}`$ give precisely that submodule, and the commutator is $`p^h[X,Y]`$. This gives exactly (14) and the asserted maps, and finishes the proof of the theorem.

**References and dependencies.** [D] [*Exact dilation and intrinsic slopes of commuting-quotient towers*](exact-dilation.md), §§1–5; [F] [*Persistent finite-level classes with zero inverse limit*](persistent-classes.md), §§2–4. These supply necessity for general Lie lattices and their scaled groups. The inverse construction and its class-two group calculation are given above in full.
