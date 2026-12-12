# Reduction diagrams of congruence Bogomolov quotients

*Research manuscript, 12 December 2026. A class-two realization of the whole tower, including missing lifts and nonsplit exceptional levels.*

## 1. What the diagrams remember

Fix $`O=\mathbf Z_p,\ K=\mathbf Q_p`$. Use the homological Bogomolov quotient B, second homology over O modulo classes of commuting pairs, with continuous homology for pro-p groups. For a finite free O-Lie lattice L take $`G=\exp(p^hL)`$, $`h\ge1`$ at odd p and $`h\ge2`$ at two. At level $`m\ge0`$ use $`C_m=B(G/G^{p^{m+h}})`$; alternatively use the Lie quotient $`p^hL/p^{m+h}(p^hL)`$ and its exterior homology modulo commuting classes. The reduction maps go from $`m+1`$ to m. In particular $`C_0=0`$.

Consider any diagram of finite O-modules

```math
                 0=C_0\xleftarrow{\rho_0}C_1
                      \xleftarrow{\rho_1}C_2\xleftarrow{\rho_2}\cdots .
```

Define

```math
   B=\varprojlim_\rho C_m,\quad I_m=\operatorname{im}(B\to C_m),\quad
   N_m=\ker(B\to C_m),\quad Q_m=C_m/I_m .
```

For finitely generated B put $`\Lambda=B/B_{\rm tors}`$ and let $`\Gamma_m`$ be the image of $`N_m`$ there.

**Theorem A (only reductions).** Such a diagram occurs if and only if:

* At every step both $`\ker\rho_m`$ and $`\operatorname{coker}\rho_m`$ are killed by p.
* B is finitely generated, and the free kernel lattices admit an eventual dilation:

```math
     \Gamma_{m+P}=D\Gamma_m\quad(m\gg0),\qquad
        D\in\operatorname{GL}(\Lambda_K)
        \text{ diagonalizable over }K,\quad
      \operatorname{Spec}(D)\subseteq\{p,p^2,\ldots,p^P\}                        \tag{1}
```

for an integer $`P\ge1`$. This condition on the lattices is empty in rank zero.
* The orders of the $`Q_m`$ are eventually constant, and the maps they inherit satisfy

```math
                           \rho_m Q_{m+1}=p Q_m\qquad(m\gg0).                    \tag{2}
```

Every diagram satisfying these tests occurs integrally in **class two**. One L works for both group and Lie homology, at every allowed scale, with the same indexing convention. No splitting requirement is imposed at any exceptional level.

There is also a version with forward maps. In the exterior descriptions, multiplication of representatives by p gives O-linear $`\tau_m:C_m\to C_{m+1}`$. It is not asserted to come from group homomorphisms. Use one fixed exterior presentation throughout the tower in the group case.

**Theorem B (both arrows).** Given the reductions and specified forward maps, require

```math
          \rho_m\tau_m=p\,1_{C_m},\qquad
          \tau_m\rho_m=p\,1_{C_{m+1}}\qquad(m\ge0).                              \tag{3}
```

Require also B finitely generated and (1), and in place of the third condition of Theorem A require that $`\tau_m:Q_m\to Q_{m+1}`$ is eventually an isomorphism. These conditions are necessary and sufficient for the entire two-arrow system to occur, with the same class-two conclusion.

**Corollary (finite diagrams).** A finite initial diagram occurs precisely when every step has elementary kernel and cokernel. With both arrows specified the sole condition is (3). It can always be realized with $`B=0`$ and with all terms after a finite stage zero. More generally, one can place any admissible finite diagram before any realizable infinite diagram, separated by finitely many bridge levels and shifting the second diagram's indices.

The original class-two lattice need not have saturated derived submodule. Indeed that extra restriction would force $`Q_m=0`$ at every level. The present construction keeps the full groups $`C_m`$, not just the $`I_m`$.

## 2. Necessity and elementary facts

For the stated congruence towers the general exterior comparison [T] gives (3) as in [F, §3]. At two the correction is in the Jacobi image modulo the scaled boundaries, is killed by two in that quotient, and vanishes after doubling either input. Thus multiplication by p carries the relations one level forward. The kernels $`N_m`$ in the limiting homology descend with zero intersection, and [F, §§3–4] gives an eventual simultaneous splitting

```math
               C_m=I_m\oplus A,\qquad
          \rho_m=(\text{reduction},p),\qquad \tau_m=(p,1),                       \tag{4}
```

where A is a fixed finite module. Compactness or (4) identifies limiting homology with the inverse limit of the diagram: the kernels are cofinal in the open neighborhoods and the inverse limit of A under multiplication by p vanishes. Finiteness of the O-module type and (1) follow from [D, §§1–5]. This proves necessity. In (4), p on the first forward factor denotes multiplication followed by passage to the next quotient.

Here are two elementary observations for arbitrary diagrams.

First, for a single map $`\rho:X\to Y`$ of finite O-modules, an arrow $`\tau:Y\to X`$ with both compositions p exists precisely when the kernel and cokernel are killed by p. Necessity is immediate. Conversely prescribe $`\tau(\rho x)=px`$; this is well-defined. Choose lifts $`y_i`$ of a basis of $`Y/\rho X`$ over $`\mathbf F_p`$, and prescribe $`\tau(y_i)=z_i`$ with $`\rho z_i=py_i`$. These assignments respect all relations, as $`p z_i=\tau(py_i)`$ on the original image and the only relations modulo that image are generated by $`p y_i`$. This proves the assertion.

Second, when (3) holds, the $`\tau_m`$ always carry $`I_m`$ into $`I_{m+1}`$ and induce the p-map on $`B/N_m`$, by applying $`\tau_m\rho_m`$ to the next coordinate of a compatible sequence. Hence $`pN_m\subseteq N_{m+1}\subseteq N_m`$. The $`I_m`$ have surjective reductions and the $`N_m`$ are a neighborhood basis at zero in B. The latter follows from their nesting, compactness and zero intersection; a finitely generated profinite O-module has its ordinary module topology, by expressing it as a compact quotient of a finite free O-module.

## 3. From one arrow to two: an intrinsic splitting argument

Suppose the hypotheses of Theorem A hold. The projected maps on Q also have elementary kernels and cokernels: choose individual reverse arrows by §2 and pass (3) to Q. We first arrange that on all sufficiently late levels the Q's are one finite module A with reduction exactly p.

Indeed let $`r_m=\dim_{\mathbf F_p} Q_m[p]`$. By (2) and eventual equality of orders, the kernel of the map on Q has order $`p^{r_m}`$, so $`r_{m+1}\ge r_m`$. Thus the ranks stabilize, and then the kernel is exactly $`Q_{m+1}[p]`$. The map induces an isomorphism

```math
       pQ_{m+1}\longrightarrow pQ_m,\qquad px\longmapsto\rho_m x .
```

This isomorphism lifts to an isomorphism $`u:Q_{m+1}\to Q_m`$ with $`p u=\rho_m`$. In fact for every cyclic generator x of order $`p^s,\ s\ge2`$, choose a lift $`u x`$ of the image of $`px`$ under multiplication by p in the target. It is killed by $`p^s`$, and on the order-p elements of the long cyclic summands the resulting map is injective into $`pQ_m`$. Complete their images to a basis of $`Q_m[p]`$ by the generators of the summands of order p, using equality of ranks. This gives injectivity on p-torsion, hence an isomorphism by the equality of orders. Choosing the identifications successively now gives the assertion.

For each cyclic generator of A of order $`p^s`$, choose a lift $`v_m\in C_m`$ on every late level. The class

```math
                   e_m=p^s v_m\bmod p^s I_m\quad\in I_m/p^s I_m
```

is independent of this lift. It satisfies $`\rho_m e_{m+1}=p e_m`$, since $`\rho_m v_{m+1}-p v_m\in I_m`$. For large m the groups $`I_m/p^s I_m`$ are $`B/p^sB`$ with identity reduction, by cofinality of $`N_m`$. Thus the $`e_m`$ eventually vanish. Taking finitely many generators shows that all sufficiently late short exact sequences split as O-modules.

In any such splittings the reduction has the form

```math
                (x,a)\longmapsto (r_m x+d_m(a),\,pa),
```

where $`r_m:I_{m+1}\to I_m`$ is the ordinary surjection; the notation $`r_m`$ hereafter refers to this map. Each $`d_m:A\to I_m`$ lifts through $`r_m`$. Indeed, if a cyclic generator a has order $`p^s`$, choose any $`x\in I_{m+1}`$ over $`d_m(a)`$. Then $`(p^{s-1}x,-p^{s-1}a)`$ is killed by $`\rho_m`$, so $`p^s x=0`$ by the elementary-kernel hypothesis. Likewise $`p h_m`$ lifts for every $`h_m:A\to I_m`$: lift $`h_m(a)`$ arbitrarily to y, then $`p^s y\in\ker r_m`$, so $`py`$ has order dividing $`p^s`$.

Starting at a sufficiently late level, choose $`h_{m+1}`$ successively with $`r_m h_{m+1}=p h_m-d_m`$. Modifying the sections by $`h_m`$ therefore kills all off-diagonal terms at once. On this tail choose $`\tau_m`$ as in (4). At all other steps independently choose the reverse arrow by §2. This gives (3) everywhere and the required eventual isomorphisms on Q. Thus Theorem A follows from Theorem B.

## 4. A finite presentation of the entire two-arrow diagram

Assume the hypotheses of Theorem B. First recover (4) with the **specified** forward maps. Identify the Q's from some index j onward by their forward isomorphisms, so their reductions are p. For a cyclic generator of this common module A of order $`p^s`$, choose a lift $`v\in C_j`$, and choose $`z\in B`$ mapping to $`p^s v\in I_j`$. For $`m\ge j+s`$ put

```math
        v_m=\tau_{m-1}\cdots\tau_j v-p^{m-j-s} z_m ,
```

where $`z_m`$ is the image of z. Then $`p^s v_m=0,\ \tau_m v_m=v_{m+1},\ \rho_m v_{m+1}=p v_m`$. Doing this for all generators proves (4). Fix $`m_0\ge1`$ on this tail.

Choose a finite free presentation $`U_\infty\to B`$ split into the identity on a free summand $`\Lambda`$ and a presentation $`\widetilde T\to B_{\rm tors}`$ with kernel J. For each $`1\le j\le m_0`$ choose a finite free module $`U_j`$ and a surjection $`f_j:U_j\to C_j`$. Set

```math
 \begin{split}
 U&=U_\infty\oplus\bigoplus_{j=1}^{m_0} U_j,\qquad
        W=\bigoplus_{j=1}^{m_0}U_j ,\\
 Z_m&=U_\infty\oplus\bigoplus_{j=1}^{m_0}p^{(m-j)_+}U_j
           =\{u\in U:\psi(u)\in p^m W\},\qquad
        \psi(u)=\big(p^j u_j\big)_j .                                          \tag{5}
 \end{split}
```

Use inclusions $`Z_{m+1}\hookrightarrow Z_m`$ as reductions and multiplication by p as forward maps.

Define $`f_m^*:Z_m\to C_m`$ on $`U_\infty`$ by the limit map. On an element $`p^{(m-j)_+}u_j`$ of the j-th summand take $`f_j(u_j)`$ and transport it to m by reductions if $`m\le j`$, by forward maps if $`m\ge j`$. These maps commute with both arrows by (3): below j the basis elements go backward unchanged and forward with coefficient p, and above j the reverse happens. They are onto, using the j-th generators at each initial level and using $`U_\infty`$ and the eventual isomorphisms on Q from $`m_0`$ onward. Let

```math
                       M_m=\ker f_m^*\subseteq Z_m .
```

Then

```math
          M_0=U,\quad pM_m\subseteq M_{m+1}\subseteq M_m,\quad
                      p^m U\subseteq M_m,\quad C_m=Z_m/M_m.                    \tag{6}
```

These identities include the original exceptional extension data and both maps.

We need a dilation for these relation lattices after passing to the free quotient of $`U/M_\infty`$, where $`M_\infty=\bigcap M_m=J`$ in the infinite summand. The latter equality follows from (5) and separation in the limit. Identify $`Z_{m_0}=U_\infty\oplus W_0`$, $`W_0=\bigoplus_j p^{m_0-j}U_j`$. In (4) at $`m_0`$ write the image of $`w\in W_0`$ as

```math
                     (\bar l(w),\alpha(w))\in I_{m_0}\oplus A .
```

Lift $`\bar l`$ to $`l:W_0\to U_\infty`$ using freeness. At $`m=m_0+n`$, the element $`p^n w`$ has image $`(\overline{p^n l(w)},\alpha(w))`$. Thus

```math
 M_m=\{(x-p^n l(w),\,p^n w):
           x\in\ker(U_\infty\to I_m),\ w\in\ker\alpha\}.                        \tag{7}
```

The shear $`(x,y)\mapsto(x+l(y),y)`$ is a **fixed rational** automorphism after extending l from the full lattice $`W_0`$ to $`W_K`$; it fixes J. For all large m the kernel in (7) is $`\Gamma_m\oplus J`$ by cofinality of $`N_m`$. Consequently on the free quotient the sheared lattices are $`\Gamma_m\oplus p^{m-m_0}\ker\alpha`$, which have dilation $`D\oplus p^P 1`$. Undoing the shear proves the needed assertion. No integral change of basis between the two growth rates is assumed.

## 5. One additional central map realizes the numerator

We recall the linear output of the construction [R, §§2–6]. Given U and (6) with the dilation just proved, it supplies a finite free input module V, a finite free O-module E, an epimorphism $`q:\Lambda^2_O V\to E`$ whose kernel is spanned by decomposable wedges, and a saturated submodule

```math
                 R=R_0\oplus\mu(U)\subseteq E,
                 \qquad G:R\to U,\quad G(r_0+\mu(u))=u .
```

For every $`m\ge1`$,

```math
 \begin{split}
 D_m^0&=\langle q(x\wedge y):q(x\wedge y)\in R+p^m E\rangle_O,\\
 R\cap D_m^0&=R_0\oplus\mu(M_m).                                              \tag{8}
 \end{split}
```

These are statements about the actual relation lattices, not just isomorphism types of quotients. To use [R] exactly as written, take its free cover of $`U/J=(\Lambda\oplus W)\oplus(\widetilde T/J)`$ to be U, and its filtration to be $`M_m/J`$. The free kernel projections have the rational dilation proved in §4. Since R is saturated, extend G to an O-linear map $`g:E\to U`$. Then (8) implies $`g(D_m^0)\subseteq M_m`$: any member is in $`R+p^m E`$, and $`p^m E\subseteq D_m^0,\ p^m U\subseteq M_m`$.

Now take the class-two lattice on

```math
                       V\oplus(E/R)\oplus W
```

whose last two summands are central and whose bracket on V is

```math
          [x,y]=\big(z\bmod R,\ \psi(g(z))\big),
                            \qquad z=q(x\wedge y).                              \tag{9}
```

In the **linear** cycle condition at level m the first component requires $`z\in R+p^m E`$, and the second component requires $`g(z)\in Z_m`$. Hence the numerator in E is

```math
                          R_0+\mu(Z_m)+p^mE .
```

On **individual decomposable** wedges, the first component already forces $`g(z)\in M_m\subseteq Z_m`$ by (8). Thus the second condition imposes no new relations: their span is still $`D_m^0`$. Killing wedges with central entries and the decomposable kernel of q, the class-two formula [R, §§6–7] gives exactly

```math
                  \frac{R_0+\mu(Z_m)+p^m E}{D_m^0}
                           \simeq Z_m/M_m=C_m .
```

Both maps are the required ones, since they are induced by inclusion and multiplication by p on representatives. The exact level follows either by the same argument or by inverse limit. The special choice $`m=0`$ gives zero on both sides. This proves Theorems A and B.

## 6. Consequences and examples

For the finite-diagram corollary, start with any admissible finite diagram ending at X. Append $`pX,p^2X,\ldots,0`$ with reductions the inclusions and forward maps multiplication by p. These respect (3). Thereafter take the zero diagram or attach any admissible infinite diagram at its zero initial term. Neither a finite change of starting index nor the insertion of this finite bridge affects finite generation or the eventual dilation: at sufficiently late indices the inverse limit, image kernels and Q's are those of the appended diagram with a fixed shift. This proves the corollary.

For instance let $`X_m`$ be **any** finite string of finite-dimensional $`\mathbf F_p`$-spaces with arbitrary linear reduction maps, starting at zero. It appears as the initial segment of a class-two tower with trivial inverse limit; take the forward maps to be zero and append a single zero. There is no monotonicity restriction on this finite dimension string. In contrast, an infinite sequence of two-dimensional $`\mathbf F_p`$-spaces with a constant nonzero square-zero reduction endomorphism after the initial step cannot occur. It has elementary kernels and cokernels and zero inverse limit, but fails (2).

Even a nonsplit exceptional extension is possible. Take $`C_1=O/p,\ C_2=O/p^2,\ C_m=O/p`$ for $`m\ge3`$. Let $`\rho_1`$ be the quotient, $`\rho_2`$ multiplication by p from $`O/p`$ into $`O/p^2`$, and later reductions the identity. Here $`B=O/p,\ I_1=0,\ I_2=p C_2,\ I_m=C_m`$ from level three. Thus $`C_2`$ is a nonsplit extension of $`Q_2`$ by $`I_2`$. All the tests in Theorem A hold. This shows why exception-free splitting would give an incorrect classification.

**Dependencies.** [R] [*Every eventually dilating filtered module occurs in class two*](filtered-modules.md) gives the matrix compiler and the independent class-two group calculation. For necessity at arbitrary class use [F] [*Persistent finite-level classes with zero inverse limit*](persistent-classes.md), [D] [*Exact dilation and intrinsic slopes of commuting-quotient towers*](exact-dilation.md), and [T] [*Schur multipliers of scaled Lie modules with torsion*](schur-comparison.md). The finite-prefix assertion uses only the sufficiency construction.
