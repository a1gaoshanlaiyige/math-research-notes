# Equality with five derived directions is elliptic

*Research manuscript, 12 December 2026. Proposed proof. Not externally refereed. No priority claim is made.*

> **导读**　上一稿用一条椭圆曲线造出了极值例子。这里反过来证明：当交换子有五个独立方向，同调商恰有六个自由方向时，除了无关的中心变量，**所有**例子都来自那里。交换平面撑起一个内在的四维子空间；外边是否还藏有交换平面，由一个仿射三次方程决定。它只有一个有理无穷远点，迫使它变成椭圆曲线。这个结论还给出全部域扩张下的精确秩，以及每个极值类型可以怎样在全部有限幂商中消失。

## 1. Classification

Work over a field k of characteristic zero. For an onto map

```math
 \alpha:\Lambda^2 V\to W,\qquad \dim W=5,
 \qquad
 D=\langle x\wedge y:\alpha(x,y)=0\rangle,\quad
 B(\alpha)=\ker\alpha/D
```

use **k**-rational vectors in defining D. Take V finite-dimensional. Two tables are equivalent if there are linear isomorphisms in source and target intertwining the alternating maps. We may discard the common radical, since all wedges involving it belong to D.

By [R15, §§2–5](derived-rank-eight.md), $`\dim B(\alpha)\le6`$. The question is whether the elliptic construction there just supplies convenient examples.

**Theorem.** If $`\dim B(\alpha)=6`$, then, after discarding the common radical, $`\dim V=6`$, and the complete list of tables up to equivalence is as follows:

```math
 \mathcal E:\quad Y^2=f(X)=X^3+A X+B,\qquad
       \mathcal E(k)=\{O\},\qquad c\in k.                                   \tag{1}
```

Here $`\mathcal E`$ is nonsingular and O is its point at infinity. The data $`(A,B,c)`$ are taken modulo

```math
              (A,B,c)\longmapsto (r^4 A,r^6 B,r^2 c),\qquad r\in k^\times .
                                                                            \tag{2}
```

In particular a choice of c matters. The list includes only the tables of [R15, (14)](derived-rank-eight.md).

For **every** extension $`L/k`$, recomputing D over L, one has

```math
 \begin{array}{c|rrrrrr}
 \#\mathcal E(L)&1&2&3&4&5&\ge6\\ \hline
 \dim_L B(\alpha_L)&6&3&2&1&1&0.
 \end{array}                                                                \tag{3}
```

The quadratic algebra used to define the table is allowed to split over L.

Over the rationals, for every finitely generated torsion-free group H of class two with derived rank five and free rank six for the homological Bogomolov quotient of [R15, §1](derived-rank-eight.md), one has

```math
 \operatorname{rank}(H/Z(H))=6,\qquad B(H)\simeq\mathbf Z^6 .
```

For all maps from H to finite groups the induced maps on B factor through one fixed **finite** quotient of $`B(H)`$. Moreover, for each rational equivalence type (1), there is a group of Hirsch length eleven with that table, $`Z(H)=H'`$, and $`B(H/H^n)=0`$ for every n. We do not claim this integral vanishing for arbitrary choices of lattice.

Here is the table explicitly. Put $`\Delta=f(c)`$, $`a=3c`$, $`b=f'(c)`$; $`\Delta`$ is a nonsquare by (1). Use

```math
     K=k[\omega],\quad\omega^2=\Delta,\qquad
     v=v_1+v_2\omega,\quad \partial v=v_2,\quad
     [v,v']=v_1v'_2-v_2v'_1,\quad N(v)=v_1^2-\Delta v_2^2.
```

For inputs $`(e,u,v),(h,u',v')`$ in $`K^3`$, put $`J_0=e_2 v'_2-h_2 v_2`$. The outputs in $`K^2\oplus k`$ are

```math
            ev'-hv,\qquad
            eu'-hu+[v,v']+bJ_0,\qquad
            \partial(uv'-u'v)+aJ_0-[e,h].                                    \tag{4}
```

The proof occupies §§2–7. Section 8 treats base change and §9 deals with lattices.

## 2. The support of the commuting planes

First assume $`\dim V=6`$ and that some contraction $`\alpha_x=\alpha(x,-)`$ maps onto W. Then $`\dim D=4`$. We prove

```math
       \text{all commuting planes lie in a common four-space }H,\qquad
                         D=\ker(\alpha|_{\Lambda^2 H}).                      \tag{5}
```

The support of a bivector is the smallest subspace whose exterior square contains it. We use the notation

```math
              C(x)=\ker\alpha_x,\qquad S_x=\operatorname{Ann}\alpha(x,V).
```

For $`x\ne0`$, $`\dim S_x=\dim C(x)-1`$. In particular every radical vector of a nonzero scalar form $`\lambda\alpha`$ has a commuting partner independent of it. Conversely the union of those radicals is exactly the union of commuting planes.

By [R15, §5.1](derived-rank-eight.md), the projective commuting locus has dimension at least two, where dimension means that of the Zariski closure of the rational points. The proof in that paragraph uses only the assumed dimension at most one of the locus, not the bound on D in the surrounding argument.

### A linear three-space of planes is impossible

If all of D consists of decomposables, [R15, (9)](derived-rank-eight.md) gives $`D=t\wedge H_5`$ for a hyperplane $`H_5`$ containing $`0\ne t`$. As in [R15, §6](derived-rank-eight.md), choose z outside and identify W with $`H_5`$ by $`\alpha(z,-)`$. Modulo t we get

```math
       kz\oplus E\longrightarrow E,\qquad E=H_5/kt,\qquad
       \alpha'(z,x)=x,\quad \alpha'(x,y)=T(x,y)\quad(x,y\in E),
```

where the arrow denotes an alternating table, and $`\dim E=4`$. Every commuting plane for this table lies in E: if a vector $`z+x`$ commuted with $`0\ne y\in E`$, we could remove the original pairing in kt by correcting the lift of y by a multiple of t. Also $`\dim C'(x)\le2`$ for nonzero x in E, since the original pairing with x on $`H_5`$ has only the two-dimensional kernel spanned by x and t, and projection kills at most one more direction.

All scalar forms on the five variables are singular. In the incidence of projective scalar forms and their projective radical vectors the dimension is therefore at least three, whereas each vector lies in E and determines its scalar form uniquely since $`\dim S'_x\le1`$. The same pivot charts as in [R15, §3](derived-rank-eight.md) show that a dense set of $`x\in E`$ have $`\dim C'(x)=2`$, hence all nonzero x there do. Thus $`T_x:E\to E`$ has constant rank two off zero. Its total image has dimension at most three by [R15, (6)](derived-rank-eight.md). If two, a nonzero x in that image belongs to $`T(x,E)`$, giving a commuting plane outside E for $`\alpha'`$. If three, the kernel of T in $`\Lambda^2 E`$ has dimension three. It contains a two-dimensional projective family of commuting planes, since they cover $`\mathbf P(E)`$ and each projective line has dimension one. Thus the kernel consists entirely of decomposables. Both types in [R15, (9)](derived-rank-eight.md) give a vector with at least a three-dimensional centralizer in E, impossible.

### Quadric or plane

The remaining projective locus is a surface in $`\mathbf P(D)=\mathbf P^3`$, cut out on rational points by the quadrics $`z\wedge z=0`$. If it contains no rational projective plane, the quadrics are all proportional. Indeed a two-dimensional component of the rational closure is defined by an irreducible factor over k of a nonzero one of these quadrics, and this factor divides all of them. A linear factor would give a plane. Thus $`z\wedge z`$ stays in a fixed line of $`\Lambda^4 V`$. No z has rank six: then $`z\wedge-:\Lambda^2 V\to\Lambda^4 V`$ is invertible, whereas polarization maps D into that line. In a basis with z the sum of three disjoint basis pairs the assertion of invertibility is immediate: the mixed pairs go to distinct basis monomials up to sign, and the three pair coefficients go to their pairwise sums. All z with nonzero square therefore have rank four, with support the same four-space determined by the square. Density gives $`D\subset\Lambda^2H`$.

It remains to treat a rational plane of decomposables plus a further decomposable vector $`\rho`$, with support L. The existence of the latter follows because D is spanned by commuting wedges. If the rational plane comes from $`\Lambda^2 H_3`$ on a three-space, either (5)'s support condition holds, or L is disjoint from $`H_3`$. In the latter case all commuting planes are in $`H_3`$ or equal to L: take the square of a sum. For nonzero x in $`H_3`$ we have $`C(x)=H_3`$; every nonzero scalar form in $`S_x`$ has radical a plane in $`H_3`$, since the radical contains x and is contained in $`H_3\cup L`$. This is exactly the first contradiction of [R15, §5.2](derived-rank-eight.md): the rank-one pencil on $`H_3`$ either leaves an isotropic five-space for one member or gives a fixed radical plane, forcing the pencils at all vectors in $`H_3`$ to coincide.

Suppose instead that

```math
                     D=t\wedge H_4+k\rho,\qquad 0\ne t\in H_4.
```

We need only exclude $`L\not\subset H_4`$. We have $`t\notin L`$, since otherwise D is entirely decomposable. If L is disjoint from $`H_4`$, the union of commuting planes is $`H_4\cup L`$. If they meet in a line kw, it is $`H_4\cup(kt+L)`$: the extra family consists of the planes through kw in $`kt+L`$. These statements follow from $`t\wedge u\wedge\rho=0`$. Thus $`C(t)=H_4`$, $`\dim S_y\le2`$ for $`y\in H_4\setminus kt`$, and $`\dim S_y=1`$ at every nonzero vector of the union outside $`H_4`$.

Put $`S=S_t`$, of dimension three. A generic member has radical in $`H_4`$. Indeed a radical leaving $`H_4`$ must lie in $`kt+L`$, contain t, and have even dimension, hence be a plane. Such planes vary in at most one projective parameter, and each determines at most one projective member, by taking a vector outside $`H_4`$ and solving its one-dimensional annihilator on pivot charts. Every radical of dimension at least four is necessarily $`H_4`$.

For clarity we give the last step of the argument of [R15, §5.2](derived-rank-eight.md) with these weakened hypotheses. On $`U_3=H_4/kt`$ and a two-space complement F to $`H_4`$, write the scalar form in S using a volume form for its $`U_3`$-block $`L_0(\lambda)\in U_3`$ and let $`M(\lambda):U_3\to F^*`$ be its cross block. The map $`L_0`$ is nonzero since $`\Lambda^2 U_3\to W`$ is injective and $`S^\perp`$ has dimension two. The generic radical condition gives identically $`M(\lambda)L_0(\lambda)=0`$. Rank one for $`L_0`$ would put a fixed nonzero vector of $`U_3`$ in every radical, contradicting $`\dim S_y\le2`$ upstairs. Thus if $`L_0(\kappa)=0`$, polarization forces $`\operatorname{rank} M(\kappa)\le1`$; its radical upstairs has dimension at least four, so $`M(\kappa)=0`$. Hence M factors through $`L_0`$. For each vector in a basis of F the resulting pairing on $`\operatorname{im}L_0\times U_3`$ is alternating on $`\operatorname{im}L_0`$, so extends to an alternating pairing on $`U_3`$. Shifting that basis vector by an element of $`U_3`$ therefore kills its cross block by the volume-form identification. Some member with nonzero $`L_0`$ vanishes on the adjusted F, giving a radical of dimension four not equal to $`H_4`$. This contradiction proves the support condition.

Finally $`\alpha(\Lambda^2H)`$ has dimension at most two, and not less: the kernel of a single alternating form on H is spanned by its commuting wedges. For a rank-four form take a symplectic basis and use the cross pairs and the wedge of the sums of the first vectors with the difference of the second vectors of the two pairs. Smaller ranks are immediate. A kernel of dimension at least five would contradict $`\dim D=4`$. This proves (5). In particular H is intrinsic, the support of D.

## 3. No extra variables; no pencil made entirely of singular forms

For an arbitrary equality table let $`\beta:\Lambda^2 V\to\Lambda^2 V/D`$ be the quotient and take x with maximal contraction rank. By [R15, (6)–(7)](derived-rank-eight.md) this rank must be five. Write $`K_0=\ker\alpha_x`$, $`V=K_0\oplus E_5`$ and $`S=\beta(x,E_5)`$. The restriction to $`kx+E_5`$ still attains equality, because its lifted quotient maps onto the original one, of dimension eleven. Thus its commuting wedges are supported on a four-space by (5). For

```math
                  T:\Lambda^2 E_5\to(\Lambda^2 V/D)/S
```

the kernel has dimension four and is precisely the projection of those commuting directions from x. Indeed the projection is injective on the restricted kernel of $`\alpha`$, since $`E_5\cap K_0=0`$. Hence $`\ker T`$ is supported on a proper subspace of $`E_5`$.

For $`a\in K_0`$, write $`\beta(u,a)=\beta(x,M_a u)`$ with $`M_a u\in E_5`$. The linear and quadratic Schur complement identities of [R15, §2](derived-rank-eight.md) give this definition and $`T(\bar u,M_a u)=0`$, where $`\bar u`$ is projection onto $`E_5`$. For $`\bar u`$ outside the support just found, $`M_a u`$ must be proportional to $`\bar u`$. By variation in $`K_0`$, $`M_a K_0=0`$, and then linearity and density force $`M_a`$ to be a scalar times projection. So a belongs to kx modulo the common radical. This proves the assertion on dimension. From now on discard that radical and use (5).

Put

```math
      I=\alpha(\Lambda^2 H),\qquad G=W/I,\qquad E=V/H,\qquad
         \gamma:E\times H\to G,\quad \gamma(e,x)=\alpha(e,x)\bmod I.           \tag{6}
```

Lifts of e do not matter here. The dimensions are $`2,3,2`$ for $`I,G,E`$. For every nonzero e the following two observations are useful:

```math
 \begin{split}
 &0\ne x\in\ker\gamma_e
       \quad\Longrightarrow\quad
          \alpha(e,x)\in I\setminus\alpha(H,x),\\
 &\operatorname{rank}\gamma_e=3\ \text{for all such e, or }\
     \operatorname{im}\gamma_e=G_0\ \text{for all such e, for a fixed plane }G_0.
 \end{split}                                                                \tag{7}
```

The first is the absence of commuting planes leaving H. For the second, a nonzero functional on G killing $`\gamma(e,H)`$ gives a scalar form with an isotropic five-space $`H+ke`$, hence of rank two. Its radical must be H by (5). Thus it comes from $`\Lambda^2 E`$, and the space of such functionals has dimension at most one. This proves the dichotomy.

Consider the pencil $`I^*`$ of alternating forms on H. We rule out the possibility that all its members are singular. In that case the two independent forms are decomposable and share a factor. Consequently

```math
 H=kz\oplus H_3,\qquad
     \alpha(H_3,H_3)=0,\qquad
     P=\alpha(z,-):H_3\twoheadrightarrow I,\quad\ker P=kt.
```

By (7), $`\ker\gamma_e\subset H_3`$ for all nonzero e; in particular $`\gamma(e,z)`$ is never in $`\gamma(e,H_3)`$.

If every $`\gamma_e`$ has rank two, the restrictions to $`H_3`$ have rank one. A common row would give a common two-dimensional kernel. Taking x in it outside kt, (7) would force an injection $`E\to I/kP(x)`$, impossible. A common image line would make $`e\mapsto\gamma(e,z)`$ injective modulo that line in $`G_0`$, also impossible.

Now assume rank three. The three-by-three pencil $`\gamma_e|_{H_3}`$ has rank two. It cannot have a common image plane by the same z argument. A common kernel line could only be kt, by the same injection argument. But then for a basis e,h of E we can make their lifts commute: translate the lift of h in H to cancel the projection to G by surjectivity, then translate it further by a multiple of t and the lift of e also by a multiple of t. This cancels the remaining I component since $`E\to I,\ v\mapsto\alpha(v,t)`$ is invertible by (7), and t is central in H.

It follows that the kernel lines are represented by a linear injection $`j:E\to H_3`$. Indeed the adjugate matrix has homogeneous quadratic entries and rank one over the fraction field. Factor it as a column times a row over the polynomial ring by dividing a nonzero column by its gcd: the primitive column divides every column in this sense by unique factorization. The factors are homogeneous, and both degrees are positive because neither a common kernel nor a common image plane is possible. Thus their degrees are one. The column has rank two as a linear map, since otherwise the kernel line is constant.

We have $`\gamma(v,j(v))=0`$ identically, so $`\gamma(v,j(w))`$ is a fixed vector times the determinant of v and w. Fix lifts e,h of a basis and $`y\in H_3\setminus j(E)`$. For arbitrary scalars d and $`d'`$, form two vectors

```math
             e+dz+s y+j(u),\qquad h+d'z+s' y+j(u') .
```

One can solve their G equations by varying $`s,s',u,u'`$: the two directions $`\gamma(e,y),\gamma(h,y)`$ and the determinant direction span G, since $`\gamma_e|_{H_3}`$ and $`\gamma_h|_{H_3}`$ have distinct image planes. After this, vary $`u,u'`$ within the homogeneous constraint

```math
                   [e,u']-[h,u]=0
```

using the basis determinant of E. The resulting change in I is

```math
      \alpha(e,j(u'))-\alpha(h,j(u))+dPj(u')-d'Pj(u).                           \tag{8}
```

This linear map on the three-dimensional constraint space must have rank at most one for every $`d,d'`$, else we could solve the remaining two equations. Its leading coefficient in d therefore gives $`\operatorname{rank}Pj\le1`$, since $`u'`$ varies freely. Hence $`\operatorname{rank}Pj=1`$. The two maps coming from $`d,d'`$ are independent with the same image line: for a nonzero covector l on E the rows $`l(u),l(u')`$ remain independent under the single constraint, whose two rows on E are independent. The span of these maps and the constant part of (8) consists of matrices of rank at most one by homogenizing minors. Thus the constant part has that same image line or is zero. Taking $`u=0,u'=e`$ contradicts (7) when $`Pj(e)\ne0`$. We may choose e so that this holds. This excludes the entirely singular pencil.

## 4. Two regular bilinear products

The radical of a singular member of our pencil on H is a plane. Such planes are pairwise disjoint, since a nonsingular member exists. By (7), each $`\ker\gamma_e`$ is contained in one of the at most two such planes: every nonzero vector in it gives a drop of rank of the contraction on H. Thus there is at least one singular member over k. Choose its radical U so that $`\gamma_e|_U`$ has rank at most one for infinitely many projective e, hence for all e by its minors.

These restrictions have no common kernel, by (7): for each nonzero u in U the space $`\alpha(H,u)`$ is the same line in I, since a singular member vanishes on U and some member is nonsingular. We therefore have a fixed image line $`L_0\subset G`$, and the pairing
$`E\times U\to L_0`$ is perfect. In particular $`\ker\gamma_e`$ meets U in a line and must be contained in U. Hence $`\gamma_e`$ has rank three. The pairing

```math
                 E\times F\longrightarrow G/L_0,\qquad F=H/U
```

is invertible in the second argument for every nonzero first argument.

Take the two output rows in $`G/L_0`$ first, then a row giving the $`L_0`$-coordinate in G and a row restricting to the singular form on H with radical U. On $`E\times U`$ these middle two rows are also invertible in the second argument for every nonzero first argument. Indeed at a zero of the $`L_0`$-row there, (7) forces the singular-form row to be nonzero. Take the final row on H to give a nonsingular form $`\rho`$. Choose a complement to U in H representing F, a basis $`e,h`$ of E, and lifts to V. By shifting the lift of h in H, arrange that $`\alpha(e,h)`$ is zero in the first four rows. This is possible by the two invertible diagonal blocks.

Commuting planes projecting onto E would have unique basis vectors of the form $`e+u+v,\ h+u'+v'`$, with u in U and v in F. The first four equations are

```math
               v'=A_1 v,\qquad
               u'=J u+T v+t Q(v),\qquad Q(v)=[v,A_1 v],                       \tag{9}
```

where brackets on F use a fixed volume form, $`t\in U\setminus0`$, and $`A_1,J`$ have no eigenvalues in k. In fact both endomorphisms are obtained by dividing the h block by the e block on the left, and all their nontrivial scalar pencils are invertible. The middle equations on $`H\times H`$ consist of zero and a nonzero volume on F, explaining the quadratic term. In particular Q is anisotropic and nonsingular. By (5) the remaining scalar equation must have **no** solution in $`u,v`$.

If $`\rho|_U\ne0`$, choose the complement representing F orthogonal to U for $`\rho`$ before (9). Write $`u=\lambda u_0+y t`$ with $`\rho(u_0,t)=1`$. For fixed $`\lambda`$ the last equation is affine quadratic in $`y,v`$, with homogeneous quadratic part

```math
           a_0 y^2+y\,l(v)+(\lambda+d)Q(v),\qquad
                             a_0=\rho(t,Jt)\ne0.                             \tag{10}
```

This follows by expanding $`\rho(u,Ju+Tv+tQ(v))+\rho(v,A_1v)`$ and the linear terms in the four variables $`u,u',v,v'`$. Its determinant is a polynomial of degree two in $`\lambda`$ with nonzero leading coefficient. Choose any fixed nonzero v. Vary y and solve (10) equal to zero for $`\lambda`$; infinitely many values result. Use one with nonzero determinant. The homogeneous part then contains a hyperbolic plane, hence represents every scalar; after completing the square in all three variables this gives a solution, impossible.

Thus $`\rho|_U=0`$. The pairing $`\tau=\rho|_{U\times F}`$ is perfect, and (9) leaves an equation affine linear in u with coefficient

```math
                    \tau(u,A_1 v)-\tau(Ju,v)+l_0(u).
```

This must vanish for every u and v, else the equation is soluble. It follows that $`l_0=0`$ and $`J,A_1`$ are adjoint under $`\tau`$. This last identity is the source of the common quadratic field in (4).

## 5. What the last equation remembers

Replace h by h minus half the common trace times e; both endomorphisms in (9) become traceless, still adjoint. They now have square a common nonsquare $`\Delta`$ times the identity. Use $`K=k[\omega]`$, $`\omega^2=\Delta`$. In this section $`\Delta`$ is allowed to change under rescaling. Identify E with K by the basis $`1,\omega`$; identify F and U with K so both endomorphisms are multiplication by $`\omega`$.

Identify the first two output pairs with F and U by their e blocks. Their products on $`E\times F`$ and $`E\times U`$, respectively, become field multiplication. The middle pair on $`F\times F`$ is a nonzero K multiple of the determinant, so scale the U coordinate to make this multiplier one. Also arrange $`\tau(u,v)=\partial(uv)`$. Indeed adjunction makes $`\tau(u,v)`$ a functional of uv, expressible as $`\partial(\xi uv)`$ for some nonzero $`\xi\in K`$. Scaling the old v by $`\xi^{-1}`$ times the new v and the old u by $`N(\xi)^{-1}`$ times the new u preserves the determinant normalization after scaling the output, and a scalar multiple of the last row gives the required pairing.

Use the second pair of rows to kill the last row on $`1\times U`$. It is then zero also on $`\omega\times U`$ by $`l_0=0`$ in §4. Kill the middle pair and last row on $`1\times F`$ using the first pair. There are no changes on the last two slots from these latter operations. With new linear maps $`T:K\to K,\ l:K\to k`$ and scalars d,m the equations now read

```math
 \begin{split}
    &ev'-hv,\\
    &eu'-hu+[v,v']+h_2T(v)-e_2T(v'),\\
    &\partial(uv'-u'v)+d[v,v']+h_2 l(v)-e_2 l(v')+m[e,h].
 \end{split}                                                                \tag{11}
```

Thus on the projected basis $`1,\omega`$ the values of $`v',u'`$ forced by the first four rows are $`\omega v,\ \omega u-N(v)-T(v)`$, and the final equation is

```math
          \Phi(v)=v_2N(v)+\partial(T(v)v)+dN(v)+l(v)+m=0.                    \tag{12}
```

We need two facts relating (12) to equivalence of tables.

* **No lost coefficients.** For fixed $`\Delta`$, identical polynomials $`\Phi`$ give equivalent tables. To prove it, use the shear replacing the old u by $`u+R(v)`$ for a k-linear endomorphism R. Subtract R of the first pair from the second. This changes T by $`R\omega-\omega R`$ and d by the coefficient of $`\partial(R(v)v'-R(v')v)`$ against $`[v,v']`$. It fixes (12), as one sees by putting $`v'=\omega v`$. The map $`(T,d)\mapsto\partial(T(v)v)+dN(v)`$ onto binary quadratic forms is surjective already in T, by the perfect product pairing and characteristic zero. Its kernel therefore has dimension two. The commutator $`R\mapsto R\omega-\omega R`$ has rank two since the centralizer consists of the K-linear maps. So every discrepancy in the kernel is removed by such a shear.
* **Translations and scalings.** Any translation $`v\mapsto v+v_0`$ in (12) lifts. Add $`v_0`$ to the first basis lift of E and $`\omega v_0-N(v_0)-T(v_0)`$ to the second, where the $`\omega v_0`$ term is in F and the last two terms are in U. These lifts annihilate the first four rows. The two diagonal blocks and the restriction on $`H\times H`$ have not changed. Normalize the off-diagonal rows again as in (11); the new last polynomial is exactly $`\Phi(v+v_0)`$, since the first four rows vanish on the evaluated pair and the result was independent of u. For $`r,s\ne0`$, the transformation

```math
       \Phi_{\rm new}(x,y)=\frac{\Phi(rx,sy)}{r^2s},\qquad
                   \Delta_{\rm new}=(s/r)^2\Delta                             \tag{13}
```

also lifts. Replace $`\omega`$ by $`(s/r)\omega`$, including in the basis of E. In the same abstract field use $`v_{\rm old}=r v_{\rm new}`$, $`u_{\rm old}=rs\,u_{\rm new}`$. The determinant multiplier is $`rs`$, and the multiplier of the last product pairing is $`rs^2`$. After scaling the rows as required, evaluating on the new basis pair gives the factor $`(s/r)/(rs^2)=1/(r^2s)`$, as claimed.

## 6. From an empty affine cubic to a pointed elliptic curve

Write $`x=v_1,\ y=v_2`$. The high part $`y(x^2-\Delta y^2)`$ of (12) makes the normalization elementary. Translate y to remove the $`x^2`$ term and x to remove the xy term. On $`y=0`$ the result is linear in x. Since there is no affine point over k, the x coefficient is zero and the constant is nonzero. Use (13) to make that constant $`-1`$. We obtain

```math
                   y(x^2-\Delta y^2)-b y^2-a y-1=0                           \tag{14}
```

for some a,b. By the first fact of §5 we may take $`T(v)=-b v_2,\ d=0,\ l(v)=-a v_2,\ m=-1`$, giving exactly (4).

Set

```math
            c=a/3,\quad A=b-3c^2,\quad B=\Delta-c^3-Ac .
```

For $`y\ne0`$, $`X=c+1/y,\ Y=x/y`$ turn (14) into

```math
                 Y^2=\Delta+b/y+a/y^2+1/y^3=X^3+AX+B .
```

No k-point with $`X=c`$ exists, by nonsquareness, and every other affine k-point is excluded by (14). A singular short Weierstrass cubic would have a repeated root over k (the unique multiple root is fixed by Galois), giving an affine k-point. This proves (1).

Conversely, take any data (1) and (4). A commuting plane projecting with rank one onto the first slot cannot exist: in a basis with $`h=0,e\ne0`$ the first pair forces $`v'=0`$ and the second pair $`u'=0`$. A commuting plane projecting with rank two would solve (14). Within H given by $`e=0`$ we have the two outputs $`[v,v']`$, $`\partial(uv'-u'v)`$. Their kernel of dimension four is spanned by commuting wedges: the U-wedge, the two diagonal mixed tensors, and the pure mixed tensor $`(1,1)\otimes(1,-1)`$ in the indicated k-bases of U and F. Thus $`\dim B(\alpha)=6`$. The contraction with $`(1,0,0)`$ has kernel its own line and is onto, so the common radical is zero.

## 7. The invariant in the affine plane

The subspace H in (5) is canonical. So is U: the pencil on H for (4) has just one singular projective member, with radical U. Indeed any nonzero coefficient of the perfect U,F cross pairing gives a nonsingular form. There is therefore an intrinsic affine plane of candidate sections. Put $`E=V/H,\ F=H/U`$ as above and take linear sections of

```math
                        V/U\longrightarrow E
```

on which the induced pairing with values in $`W/\alpha(U,V)`$ vanishes. In (4) these are exactly the graphs over the basis $`1,\omega`$ with F components $`v,\omega v`$, since $`\alpha(U,V)`$ is the last three outputs. Every equivalence of tables acts by an affine isomorphism of these parameter planes. Over an algebraic closure the sections that lift to actual commuting planes are exactly the points of (14): the two middle equations determine $`u'`$ after u is chosen, leaving precisely (14). This is why no assumption about density of rational points is being made.

The projective closure of (14) is smooth: the affine piece is an open part of (1), and the three points at infinity are simple zeros of the leading binary cubic. Thus it is geometrically irreducible. Any table equivalence carries one cubic to the other up to a scalar. The unique rational point at infinity is $`[1:0:0]`$, and its tangent is $`y=0`$ in the affine plane. Hence the affine map has the form

```math
                          x'=r x+l y+t,\qquad y'=s y .
```

Comparison of the $`xy^2`$ and then xy coefficients forces $`l=t=0`$. The constants are both $`-1`$, so $`r^2s=1`$, and consequently

```math
                  \Delta'=r^6\Delta,\qquad a'=r^2 a,\qquad b'=r^4 b.
```

This is (2). Conversely these scalings lift by (13) and the first fact of §5. This proves the equivalence classification.

## 8. Exact ranks after field extension

For clarity we include the split case in (3). Over any L keep the four internal wedge directions. Modulo these, the kernel of (4) has dimension six. Linear coordinates are the e-slot wedge coefficient, the two F and two U coordinates taken from the negative of the second e column of the corresponding mixed tensors, and the first coordinate of $`\omega u-u'`$ on a normalized graph, extended linearly by the same mixed-column rule. In detail the mixed U columns are $`(u',-u)`$ on a normalized graph, and the final functional takes minus the first coordinate of their sum with weights $`1,\omega`$. These six coordinates are faithful since the first pair and the second coordinate of the middle pair determine the omitted mixed entries; with all e entries zero the kernel is internal.

On a graph with first e components $`1,\omega`$ the vectors obtained are, up to ordering,

```math
             (1,x,y,u_1,u_2,a+1/y),\qquad
                 X=c+1/y,\quad Y=x/y.                                       \tag{15}
```

Here u is free. If the quadratic algebra remains a field these are all new commuting directions. With at least one affine point we get the two u directions by subtraction; the remaining four columns, after multiplying each row by $`X-c`$, are equivalent to $`(1,X,Y,X^2)`$. Up to three distinct affine points give independent vectors by interpolation, using Y for opposite points. At least five give rank four, since a quadratic graph meets the Weierstrass cubic in at most four affine points, and at most two X-values can occur in a nontrivial relation without Y. With precisely four affine points they are two opposite pairs (the group has order five), giving rank three. These are the entries of (3) in the field case.

Now let $`K\otimes_k L=L\times L`$. For a plane of projection rank one choose the nonzero first arm e to be one of the two primitive idempotents, the other arm $`h=0`$. Indeed a unit for e is impossible as before. Denote the other idempotent by j. The first two pairs of equations require $`v',u'\in Lj`$, since the pure scalar $`[v,v']+b e_2 v'_2`$ in the second pair must vanish on the opposite component and is thus zero. The wedge and last coordinates in (15) are both zero for these planes, the latter because $`e u'=0`$. The four mixed coordinates are all spanned:
* take $`u'=j,v'=0,u=v=0`$ for the U direction;
* take $`v'=j,u'=0`$, solve the single equation $`[v,j]+b e_2 j_2=0`$ for v, then solve the last row for u using $`\partial(uj)\ne0`$ as a functional.

The second column coefficients are nonzero multiples of j since $`e_2\ne0`$; switch the idempotents to get both directions. It remains to count the span of $`(1,a+X-c)`$ for affine points with $`X\ne c`$. There are two opposite points at c. If there are no other affine points the dimension left is two. If there is just one further X-value it is one. With at least two further X-values it is zero. For a total of five points the other two must be opposite, and for six or more points there are at least two further X-values. This proves (3) also in the split case.

## 9. All lattices and one particularly strong lattice

Here k is $`\mathbf Q`$. Write L for any full lattice in V, $`R=\ker(\alpha:\Lambda^2 L\to W)`$, and $`L_H=H\cap L`$, using H now for the four-space, not the group. By [I, §2](finite-quotients-invisible.md), the integral quotient for a group with this table is R divided by the subgroup spanned by its integral commuting wedges. These wedges lie in $`\Lambda^2 L_H`$ by (5). In fact they span exactly $`R\cap\Lambda^2 L_H`$.

To see this, choose the primitive lattice $`U\cap L_H`$ and a free complement in $`L_H`$. On this splitting the first remaining equation is the determinant on the quotient, so the wedge coefficient on the complement is zero. The second remaining equation on mixed tensors is a perfect rational pairing. After clearing denominators choose separate integral bases in which it is diagonal with entries $`d_1,d_2\ne0`$ and $`d_1\mid d_2`$. Its integral kernel is generated by the two off-diagonals and $`(1,1)\otimes(-d_2/d_1,1)`$, all pure tensors. Include the U-wedge to finish. This leaves a torsion-free quotient of rank six.

Over every $`\mathbf Q_p`$, the elliptic curve has infinitely many points near infinity, so (3) gives vanishing. The integral span $`D_p`$ of exact commuting wedges in $`\Lambda^2(L\otimes\mathbf Z_p)`$ therefore has finite index in $`R\otimes\mathbf Z_p`$, by scaling each arm into the lattice. At all but finitely many primes this index is one: use the coordinates (4), avoiding primes of bad reduction, small primes below 17, and primes where any lattice, nonzero denominator, or $`\Delta`$ is not in standard integral unit position. By Hasse's bound and lifting as in [R15, §9](derived-rank-eight.md), at least five affine points with $`X\ne c`$ modulo p give six independent directions outside the four internal ones after reduction. Indeed the internal generators are primitive, and the projected directions are independent by (15) and the degree-four intersection test. Thus an integer M independent of p satisfies

```math
                         M(R\otimes\mathbf Z_p)\subset D_p
                           \quad\text{for every p}.
```

For every n reduce modulo its prime-power factors and combine the arms by the Chinese remainder theorem, using zero at the other factors. Hence each element of MR agrees modulo $`n\Lambda^2 L`$ with a sum of wedges whose pairings lie in n times the derived lattice. In the power quotient this gives zero, since nth powers vanish and the displayed wedge discrepancy is killed by n as well. Every map to a finite group factors through some power quotient, proving the uniform finite bound on the image of B.

Finally choose a representative (1) with $`A,B,c`$ integral, using (2), and let N be the product of all primes below 17, dividing $`\Delta`$, or of bad reduction for this equation. Use the lattice in the three slots

```math
       (1,N^{30}\omega),\qquad
       (N^{21},N^{-10}\omega/\Delta),\qquad
       (N^{-4},N^4\omega).                                                    \tag{16}
```

Take the image lattice of the alternating table as the full center and use the bilinear construction of [R15, §1](derived-rank-eight.md). For $`p\nmid N`$ the preceding argument already works. Here are details for $`p\mid N`$, to include even residual characteristic and possibly large $`v_p(\Delta)`$.

Near infinity set $`x_*=X/Y=p^j,\ z_*=1/Y`$. The equation

```math
                    z_*=x_*^3+A x_* z_*^2+B z_*^3
```

has a small root of valuation $`3j`$ for any positive j by Hensel at zero. Put

```math
                v=(Y+\omega)/(X-c),\qquad
                u=(a+X-c)\omega/\Delta .
```

Then $`v_p(X)=-2j,\ v_p(v_1)=-j,\ v_p(v_2)=2j`$ and $`u'=0`$ in the normalized commuting pair. Take its arms

```math
                          (1,u,v),\qquad N^{30}(\omega,0,\omega v).
```

For $`j=1,3,5,7`$ the second reduces to the second e vector. The negatives of the four finite valuations of the first arm, in the basis positions $`e_1,u_2,v_1,v_2`$ of (16), are

```math
                           0,\quad 2j-10,\quad j-4,\quad 4-2j.
```

Their respective unique maxima along these four choices of j occur in positions $`v_2,e_1,v_1,u_2`$. Multiply the first arm by p to the indicated maximal power. This yields four independent mixed or e-wedge directions modulo p. At $`j=3`$ add to u, separately, $`N^{21}`$ and $`N^{-9}\omega/\Delta`$, adding $`N^{30}\omega`$ times that increment in the second u slot. Modulo p the first variation adds precisely the first u vector to the first arm; the other adds precisely that same vector to the second arm. Subtract the unvaried wedge. The two resulting directions give independence of six after projection away from $`\Lambda^2 H`$. Together with the four primitive internal generators they show $`D_p=R\otimes\mathbf Z_p`$.

For completeness, in this last group the center is exactly the derived lattice, so its intersection with the nth power subgroup is $`gH'`$ with $`g=\gcd(n,\binom n2)`$ in group notation, by collection of products as in [R15, §9](derived-rank-eight.md). The exterior kernel in the power quotient is represented by $`R+g\Lambda^2L`$ modulo $`n\Lambda^2L`$. The second summand is generated by commuting wedges there and the first by the exact integral local argument just proved. Thus not only the images but the whole quotients $`B(H/H^n)`$ vanish, as asserted.
