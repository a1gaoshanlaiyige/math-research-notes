# The exact Smith cost of a congruence diagram

*Research manuscript, 12 December 2026. How much nonsaturation is forced by an observed tower?*

## 1. The formula

Let $`O=\mathbf Z_p,\ K=\mathbf Q_p`$. Fix a realizable reduction diagram as in [C],

```math
          0=C_0\xleftarrow{\rho_0} C_1
                   \xleftarrow{\rho_1} C_2\xleftarrow{}\cdots,
```

of homological Bogomolov quotients of scaled Lie lattices or their associated uniform groups. The scale is $`p^h`$, $`h\ge1`$ at odd p and $`h\ge2`$ at two; $`C_m`$ is taken at power depth $`h+m`$. For a realizing **unscaled** Lie lattice L define

```math
           T(L)=(L\cap[L_K,L_K])/[L,L]=(L/[L,L])_{\rm tors}.
```

This finite module measures the failure of the bracket image to be saturated. The result concerns its elementary divisors, not the number of unit Smith pivots in the bracket or the dimension of L.

**Theorem.** If the forward maps $`\tau_j:C_j\to C_{j+1}`$ are specified as part of the realizable diagram, put

```math
                     r_j=\dim_{\mathbf F_p}
            \frac{C_j}{\rho_j C_{j+1}+\tau_{j-1}C_{j-1}}\qquad(j\ge1).           \tag{1}
```

If only the reductions are specified, put

```math
 \begin{split}
  c_j&=\dim_{\mathbf F_p}(C_j/\rho_j C_{j+1})\qquad(j\ge0),\\
  d_j&=\dim_{\mathbf F_p}
        \frac{\rho_{j-1}C_j}
             {\rho_{j-1}\rho_j C_{j+1}+p C_{j-1}}\qquad(j\ge1),\\
  r_j&=\max\{c_j-c_{j-1},d_j\}.                                                 \tag{2}
 \end{split}
```

Then the $`r_j`$ vanish for all sufficiently large j. The possible $`T(L)`$ are **exactly**

```math
                \boxed{\quad\bigoplus_{j\ge1}(O/p^j)^{a_j},
                \qquad a_j\ge r_j,\quad \sum_j a_j<\infty.\quad}                 \tag{3}
```

All lower bounds can be attained at once in a single class-two lattice, and all allowed tuples occur in class two.

These formulas depend only on the diagram $`Q_j=C_j/I_j`$ of missing lifts, where $`I_j`$ is the image of the inverse limit at level j. Indeed $`I_j\subseteq\rho_j C_{j+1}`$ and $`I_{j-1}\subseteq\rho_{j-1}\rho_j C_{j+1}`$, and both arrows preserve the images. Hence (1) and (2) are unchanged after passing to Q. In particular, nonsplit extensions of Q by I at early levels impose no further cost.

## 2. A lower bound from the bracket

Use any realizing L. In the exterior description [F, §3], the numerator at level m is

```math
     Z_m=\{z\in\Lambda^2_O L:\partial z\in p^m L\},\qquad
                         \partial(x\wedge y)=[x,y].
```

The two maps on the quotient are induced by inclusion and multiplication by p, respectively. Write the nonzero Smith pivots of $`\partial`$ as $`p^{s_i}`$, $`s_i\ge0`$. Along a pivot direction the numerator is $`p^{(m-s_i)_+}O`$, while a permanent kernel direction contributes O at every level. Therefore

```math
          \dim_{\mathbf F_p}Z_j/(Z_{j+1}+p Z_{j-1})
                                      =\#\{i:s_i=j\}\quad(j\ge1).               \tag{4}
```

Only directions with $`s_i=j`$ contribute: below the breakpoint the next level still surjects, and above it p times the previous level already fills the direction. The quotient in (4) maps onto that in (1). This proves the componentwise lower bound when the two arrows are specified.

By the eventual splitting in [C, §4], on the tail the genuine images are covered from the next level by reduction and the missing lifts are covered from the previous level by the forward maps. Consequently (1) is eventually zero.

## 3. Why no further finite generators are necessary

For fixed arrows use the presentation of [C, §4]. Take $`U_\infty`$ as there: a finite free cover of $`B=\lim_\rho C_m`$, split into the identity on a free summand and a presentation of its torsion. At every $`j\ge1`$ take **only** $`U_j=O^{r_j}`$, with a map to $`C_j`$ lifting a basis of (1). These maps need not be surjective individually. They are zero past a finite level. Use

```math
    U=U_\infty\oplus\bigoplus_{j\ge1}U_j,\qquad
    Z_m^*=U_\infty\oplus\bigoplus_{j\ge1}p^{(m-j)_+}U_j.
```

Map these numerators to the given diagram, transporting the j-th generators backward by reductions and forward by the specified forward maps, as in [C, (5)–(6)]. These are maps of diagrams by $`\rho_m\tau_m=\tau_{m-1}\rho_{m-1}=p\,1_{C_m}`$ at positive m.

To check surjectivity let $`H_m`$ be the pointwise cokernel. It is a quotient of $`Q_m`$, since $`U_\infty`$ covers the inverse-limit images. We have $`H_0=0`$ and

```math
                     H_m=\rho_m H_{m+1}+\tau_{m-1} H_{m-1} .
```

Modulo p, iterate this equality along paths of length n ending at a fixed m. Any change of direction gives a factor p and hence zero. A purely forward path has vanished for $`n>m`$, since it would start before level zero. A purely backward path is zero modulo p for all sufficiently large n: it then passes through a tail reduction of Q with image p times the target, and the same holds for its quotient H. Thus $`H_m/pH_m=0`$. Finiteness gives $`H_m=0`$ at every m.

The rest of [C, §§4–5] now applies verbatim: the kernels in these numerators are a p-step filtration with eventual dilation modulo their intersection, by the fixed rational shear of [C, (7)]. The realization has central target $`(E/R)\oplus W`$, with $`W=\bigoplus U_j`$, and bracket

```math
                   z\longmapsto (z\bmod R,\ \psi(g(z))),
               \qquad \psi(u_\infty,(u_j))=(p^j u_j)_j .
```

Here the input exterior square surjects onto E and $`g(R)=U`$. Consequently the actual bracket image is

```math
                             (E/R)\oplus\psi(U).
```

Indeed varying z by any element of R leaves the first component unchanged and adjusts the second by an arbitrary element of $`\psi(U)`$. Its saturation is the full central target because $`\psi(U)`$ has finite index in W. Thus $`T(L)=\bigoplus_j(O/p^j)^{r_j}`$ exactly, proving attainability.

For each additional factor of order $`p^j`$ take a direct summand with basis $`x,y,z`$ and sole bracket $`[x,y]=p^j z`$. It contributes precisely that factor to $`T(L)`$ and nothing to the tower: the input exterior square modulo central inputs has only the direction $`x\wedge y`$, and every scalar multiple in the congruence kernel is already a commuting wedge. Direct sums preserve the diagrams by the class-two formula: all mixed wedges commute and a pair commutes exactly when its projections do. This proves (3) with fixed arrows.

## 4. Eliminating the forward arrows

Suppose only the reductions are given. At the step from j to $`j-1`$ put

```math
       X=C_j,\quad Y=C_{j-1},\quad R=\rho_{j-1},\quad
       D=\rho_j C_{j+1},\quad V=X/D,\quad W=Y/RX .
```

Here V and W are vector spaces over $`\mathbf F_p`$ of dimensions $`c_j,c_{j-1}`$. A reverse arrow $`T:Y\to X`$ with $`RT=TR=p`$ exists by [C, §2]. It induces $`t:W\to V`$ because $`T R X=pX\subseteq D`$. The quantity in (1) is $`\dim V-\operatorname{rank}t`$.

All choices of T differ by arbitrary maps $`W\to\ker R`$. Thus t can be modified by **any** linear map $`W\to K_0`$, where $`K_0=(D+\ker R)/D\subseteq V`$. In particular its projection $`\bar t:W\to V/K_0`$ is fixed. The cokernel of $`\bar t`$ has dimension $`d_j`$: identify $`V/K_0`$ with $`RX/RD`$ by R, where the induced image is $`(pY+RD)/RD`$.

The largest possible rank of t is

```math
        \operatorname{rank}\bar t+
                 \min(\dim\ker\bar t,\dim K_0).
```

Indeed lift a basis of the projected image and map $`\ker\bar t`$ into $`K_0`$ with maximal rank. Subtracting from $`\dim V`$ gives exactly (2). Each step involves a distinct reverse arrow, so these optima are independent. Start with the compatible tail from [C, §3], which already attains zero in (1) beyond a finite index. Change only the finitely many remaining reverse arrows to attain (2); the resulting two-arrow diagram still satisfies [C, Theorem B]. The fixed-arrow result proves the theorem.

## 5. Two consequences

* A realizable diagram can be realized with saturated derived lattice exactly when all reductions are surjective. In fact (2) forces $`c_j\le c_{j-1}`$ if all $`r_j=0`$, and $`c_0=0`$. Conversely if every $`c_j=0`$, then also $`d_j=0`$.
* A single isolated nonzero level $`C_s=\mathbf F_p^a`$, all others zero, forces and suffices for a summand $`(O/p^s)^a`$ of the unscaled abelianization torsion. Indeed (2) has precisely $`r_s=a`$. The order p at the observed level therefore does not bound the **exponent** forced in the underlying lattice as the position s varies.

**Dependencies.** [C] [*Reduction diagrams of congruence Bogomolov quotients*](reduction-diagrams.md), especially §§2–5 for the presentation, realization and choice of the reverse arrows. [F] [*Persistent finite-level classes with zero inverse limit*](persistent-classes.md), §3 for the necessary exterior numerator.
