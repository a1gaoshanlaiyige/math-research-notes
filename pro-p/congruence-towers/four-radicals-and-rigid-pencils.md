# One pencil through every initial torsion level

*Research manuscript, 12 December 2026. Proposed proofs, not externally refereed.*

> **导读**　在四个交换子方向上，若某素数真的需要四个整生成元，所有交换关系会同时挤到一个五维商中同一点的一束直线上。这不只是剩余域上的图像：只要四项挠还没少掉第一项，同一个图像逐层精确成立。反过来，看任何避开这点的四维切片，交换子核的 Pfaffian 都给出一个二次域；这条二次曲线的判别式必须高度退化。证明从一个有限域对偶不等式出发，最后用的是局部域上的所有真实交换对，而非交换同余式的任意解。

## 1. What the first levels must look like

Let G be a finitely generated torsion-free group of class two. Set

```math
     L=G/Z(G),\qquad W=G',\qquad
     \alpha:\Lambda^2 L\to W,\qquad R=\ker\alpha ,
```

where $`\alpha`$ is the commutator table. Write

```math
     D=\langle v\wedge w:\alpha(v,w)=0,\ v,w\in L\rangle,\qquad
     \Gamma=\Lambda^2 L/D,\qquad B=R/D .
```

Then B is second homology modulo images of commuting pairs [I, §2](finite-quotients-invisible.md), and $`\Gamma/B=W`$ is free. Assume

```math
        \operatorname{rank}W=4,\qquad \dim_{\mathbf F_p}B/pB=4                  \tag{1}
```

for some prime p. This is the largest possible dimension, attained at every input rank at least five [R23](four-integral-generators.md). Put $`O=\mathbf Z_p,\ F=\mathbf Q_p`$.

**Theorem A.** Under (1), B is finite, detected jointly by finite quotients, and its p-part can be written as

```math
  B_p=\bigoplus_{i=1}^4 C_{p^{e_i}},\qquad 1\le k=e_1\le e_2\le e_3\le e_4 .
```

There is a decomposition over $`A=O/p^k`$

```math
 L/p^kL=X\oplus U\oplus E\oplus Z,\qquad
 \operatorname{rank}(X,U,E)=(1,2,2)
```

into free summands for which the canonical alternating map to $`\Gamma/p^k\Gamma`$ is **exactly**

```math
 \Lambda^2(L/p^kL)\longrightarrow
 \Lambda^2(X\oplus U\oplus E)/(X\wedge U).                                   \tag{2}
```

The first step kills Z. The radical Z, the line X in the quotient by Z, and the three-space $`S=X+U`$ there are intrinsic. Reducing the same formula gives every smaller positive level. This is a statement about actual integral relations, not the kernel of $`\alpha`$ modulo a prime power.

Fix a rank-five summand M of $`L_O`$ lifting the first three summands. Use lifts giving

```math
        M=O x\oplus U_O\oplus E_O,\qquad S_O=Ox+U_O,
```

where x lifts a generator of X. Subscripts here denote chosen free lifts. In particular (2) restricts to M. The following gives a restriction on the table itself.

**Theorem B.** For every primitive covector $`a:M\to O`$ such that $`a(x)\notin p^kO`$, put $`H=\ker a`$, $`U_H=S_O\cap H`$ and $`m=v_p(a(S_O))`$ (the valuation of the image ideal). Write

```math
           N=\ker(\alpha:\Lambda^2H\to W_O).
```

Then the restricted table has rank four, N has rank two, and its binary Pfaffian is anisotropic over F. In particular it has a quadratic splitting field depending on H. If $`H=U_H\oplus E_H`$ and $`r=k-m`$, N contains an element

```math
 n=u_1\wedge u_2+p^r C+p^{2r-1}D_0,\qquad
        C\in U_H\wedge E_H,\quad D_0\in\Lambda^2E_H                         \tag{3}
```

for any basis $`u_1,u_2`$ of $`U_H`$. In any integral basis of N the binary Pfaffian has discriminant divisible by $`p^{2r-1}`$. For a hyperplane avoiding the distinguished point on reduction one has $`r=k`$.

We also give in §6 an explicit chart restriction from this family of binary tests. These necessary conditions are independent of the sufficient constructions in [R25](four-primary-factors-and-gluing.md); we do not assert a complete list of four-factor groups.

## 2. A finite-dimensional bound by duality

Let $`\gamma:\Lambda^2 V\to T`$ be onto over $`\mathbf F_p`$, every contraction having rank at most w. Write

```math
          \epsilon=\binom{w+1}2-\dim T.
```

We use the consequence of Skutin's theorem proved in [R23, §2](four-integral-generators.md): for a surjective alternating map with image dimension $`>\binom h2`$, the vectors whose contractions have rank at least h span the source. In particular $`\epsilon\ge0`$.

**Lemma.** If $`\binom{\epsilon+1}2<w`$, then $`\gamma`$ is already onto on a subspace of dimension $`w+1`$. More generally, if $`0\le\epsilon<w`$, the least possible dimension n of a subspace still mapping onto T satisfies

```math
                  \binom n2-\dim T\ \le\ \binom{n-w+\epsilon}2.               \tag{4}
```

Restrict to a minimal such subspace and call it V. For any hyperplane H the number
$`l=\dim T-\dim\gamma(\Lambda^2H)`$
is positive. The vectors of H contracting everything in V into $`\gamma(\Lambda^2H)`$ form a proper subspace of H: use one vector outside H and surjectivity onto the quotient of dimension l. On the complement of this proper subspace the contraction on H has rank at most $`w-1`$. By the cited consequence on H, $`\dim\gamma(\Lambda^2H)\le\binom w2`$, so $`l\ge w-\epsilon`$.

Now use the surjective alternating map

```math
    \Lambda^2 V^*\longrightarrow\Lambda^2 V^*/T^* ,
```

embedding $`T^*`$ by the dual of $`\gamma`$. If $`H=\ker\lambda`$ with $`\lambda\ne0`$, then $`T^*\cap(\lambda\wedge V^*)`$ has dimension l, since the second subspace consists of all forms vanishing on H. Hence every contraction has rank at most $`n-1-w+\epsilon`$. Applying the same bound proves (4). Here $`n\ge w+1`$ since $`\epsilon<w`$. At $`n=w+2`$, (4) requires $`w\le\binom{\epsilon+1}2`$, and each further step increases the left side by $`w-\epsilon`$ more than the right. This proves the lemma.

## 3. Lifting the pencil

First note that B is finite: every infinite B at four outputs has at most three generators by [R24](three-output-integral-classification.md). If the common kernel for finite quotients were nonzero, the finite case of [R20, Theorem A](four-outputs-all-dimensions.md) leaves only the five- and six-variable cases. But in both cases the entire finite B has at most two generators, by [the length-nine pair theorem](detection-pairs-nine.md) and [R22](skew-lines-and-integral-detection.md), respectively. Thus the common kernel vanishes. In particular

```math
 D\otimes O=\langle v\wedge w:\ v,w\in L_O,\ \alpha(v,w)=0\rangle_O.           \tag{5}
```

Indeed these spans have finite-index inclusion since B is finite, and the p-part of the common kernel is precisely their quotient [R20, (4)–(5)](four-outputs-all-dimensions.md). This use of finite detection avoids any assumption that arbitrary commuting congruences lift.

The map in (2) before identifying the target has a free target of rank eight. For every vector v modulo $`p^k`$, the image of its contraction is generated by at most four elements: lift v integrally and factor that contraction through the free abelian group $`\alpha(v,L)`$. In particular the hypotheses of §2 hold modulo p with $`w=4,\epsilon=2`$. We get a five-dimensional subspace generating the whole target. Lift a basis to L, and take the O-span of these five vectors inside $`L_O`$, a direct summand. The exterior square of this summand still surjects over A by Nakayama, with kernel free of rank two.

Here is a geometric observation on the resulting five-space over F. Every three-space P meets some commuting plane in at least a line. Indeed, either the table is not injective on $`\Lambda^2P`$, and every bivector there is simple, or the image has dimension three. In the latter case take a nonzero $`y\in P`$ whose brackets with two complementary basis vectors lie in that three-dimensional image: these are at most two scalar linear conditions. The contraction at y now has rank at most three, so y belongs to a commuting plane.

Passing to the residue field, every three-space still meets the reduction of a true commuting plane: lift the three-space, and reduce the saturated intersection lattices of the resulting plane and a common line. The plane gives a nonzero element of the rank-two kernel on reduction, by (5). At least two independent such elements occur, since one plane has a complementary three-space. Their supports must meet. Otherwise these would be the only two simple projective directions in their span (check the Plücker relation on the two disjoint pairs), and a common complementary three-space is obtained by taking the graph of an isomorphism between the planes and adding one external direction. Consequently the kernel on reduction is a pencil

```math
                  \bar x\wedge\langle\bar u_1,\bar u_2\rangle .
```

Every member of the pencil actually occurs. For each direction $`\bar u`$ in the indicated two-space use the three-space consisting of this direction and a complement of the three-space of the pencil. The only pencil member meeting it is supported on $`\langle\bar x,\bar u\rangle`$.

Take two lifted commuting planes reducing to the two coordinate members, and use their integral bases to write their bivectors as

```math
                      x\wedge u_1,\qquad (x+c)\wedge u_2,
```

where $`x,u_1,u_2`$ are independent modulo p and c is in p times their complementary two-space. In detail, start with $`x_0,u_1`$ on the first plane and $`x_2,u_2`$ on the second. Normalize the $`x_0`$ coefficient of $`x_2`$ to one, subtract its $`u_2`$ coefficient times $`u_2`$, and absorb its $`u_1`$ coefficient into $`x_0`$. The two displayed vectors form an A-basis of the kernel. A lift of the third pencil member corresponding to $`\bar u_1+\bar u_2`$ is a linear combination with both coefficients units modulo $`p^k`$. The Plücker relations on $`x,u_1,u_2`$ and each additional basis direction give $`c=0\bmod p^k`$, with no division by two. This gives (2) on the five-summand, with $`X=Ax`$ and $`U=Au_1+Au_2`$.

## 4. Eliminating the remaining variables

Write $`V_0=S\oplus E`$ for this free five-summand over A and $`\gamma`$ for the whole map to $`\Gamma/p^k\Gamma`$. For $`v=s+e`$ with $`e\in E`$ primitive, the contraction on $`V_0`$ has four independent columns modulo p, by (2) there. Its image on the whole module is the same as on $`V_0`$. Indeed the whole image has at most four generators, so the four columns already generate it by reduction and Nakayama.

For an additional vector z let $`g(v)=\gamma(v,z)`$ on $`V_0`$. Thus

```math
 g(s+e)\in\gamma(s+e,V_0)\quad\text{whenever e is primitive}.               \tag{6}
```

We show that g is inner on $`V_0`$, in the sense that one vector $`z_0\in V_0`$ gives all these values and also the others. Write the target on $`V_0`$ as

```math
            \Lambda^2U\ \oplus\ (S\otimes E)\ \oplus\ \Lambda^2E.
```

First subtract $`v\mapsto\gamma(v,z_E)`$ with $`z_E\in E`$ to make the last component on E zero, using the perfect exterior pairing on E. For e primitive the middle component of $`g(e)`$ is a tensor in $`S\otimes e`$. Applying this to a basis of E and its sum shows $`g(e)_{\rm mid}=a\otimes e`$ for one fixed a, by linearity. Subtract the inner map using $`-a`$ as well.

The remaining middle and last components at $`s+e`$ depend only on s; write them as $`M(s),\lambda(s)`$. For the vector $`\gamma(s+e,a'+b')`$ with $`a'\in S,\ b'\in E`$, these components are $`s\otimes b'-a'\otimes e`$ and $`e\wedge b'`$. Applying $`e\wedge-`$ on the second tensor factor in (6) gives

```math
                       (1\otimes(e\wedge-))M(s)=s\otimes\lambda(s).
```

The left side is linear in e and the right side constant, so both vanish by again using two basis vectors and their sum. This forces $`M=0`$ and $`\lambda=0`$ (use primitive s). A contraction with these two components zero has $`b'`$ proportional to e and $`a'`$ the same multiple of s, since e is primitive. Hence its first component is zero too. The tested vectors span $`V_0`$, proving the assertion.

Shift each extra basis element by its inner representative. The new complement Z then commutes with $`V_0`$ under $`\gamma`$. For $`z,z'\in Z`$, applying the same four-generator argument to $`s+e+z`$ puts $`\gamma(z,z')`$ in the intersection of all the images in (6). For the two basis vectors of E alone this intersection is contained in $`\Lambda^2 E`$; using one primitive s as well rules out a nonzero element there by the middle-component equation. Thus Z is in the radical. The radical on $`V_0`$ is zero, by contraction against both basis elements of E. In the quotient the kernel of the exterior map recovers S as the span of its contractions by covectors, and X as the vectors whose exterior product with all its members vanishes. This proves the intrinsic assertions of Theorem A.

Two useful consequences are immediate. A primitive integral commuting plane in M is, modulo $`p^k`$, generated by x and a primitive member of $`U_O`$, because its wedge in $`X\wedge U`$ is primitive. And for every $`v\in M`$ whose E-component is primitive,

```math
                     \alpha(v,L_O)=\alpha(v,M),\qquad
                     \operatorname{rank}\alpha_v=4 .                         \tag{7}
```

Indeed (5) gives factorization of $`\gamma_v`$ through the free O-module $`\alpha(v,L_O)`$, and the same four columns as above are independent even after mapping into $`\Gamma/p\Gamma`$.

## 5. The quadratic fields of hyperplane sections

We prove Theorem B. First observe that $`S_O\cap H=U_H`$ is a rank-two summand in H. No two independent vectors of $`H_F`$ commute: otherwise use their saturated plane inside M. Its reduction modulo $`p^k`$ contains x by Theorem A, contrary to $`a(x)\notin p^kO`$.

If the restricted table had rank less than four, it would have rank exactly three, since contraction at every nonzero vector in $`H_F`$ has kernel just its own line there. All those contractions would have the same image. Taking any $`x'\notin H_F`$, there is then a subspace of dimension at least three in $`H_F`$ consisting of y for which $`\alpha(x',y)`$ lies in this image. Every nonzero such y lies in a commuting plane, by adding a suitable vector of $`H_F`$ to $`x'`$. The saturated lattice of this subspace therefore projects modulo $`p^k`$ into S by Theorem A. Since the lattice is a direct summand in M of rank at least three, its reduction must be all of S by Nakayama. This again contradicts the assumption on a.

Thus N has rank two, and the binary Pfaffian is anisotropic since nonzero zeros in four variables are precisely nonzero decomposable bivectors. Write K for its quadratic splitting field. We recall the relevant geometry explicitly. Over K the two Pfaffian zeros span N and have complementary supporting planes: otherwise every member would be simple. They are exchanged by conjugation. This identifies $`H_F`$ with $`K^2`$ as an F-space, with the two supporting planes becoming its two embeddings after scalar extension. Equivalently, let K act by the two corresponding scalars on the two planes; this action is invariant under descent. In this description

```math
          N_F^\perp
               =\ker(\Lambda_F^2 H_F\to\Lambda_K^2 K^2),                    \tag{8}
```

where orthogonality is for exterior product in four variables. Both sides over K are exactly the mixed block.

For every K-line $`\ell`$ in $`H_F`$ the subspace $`\alpha(y,H_F)`$ is a fixed hyperplane of $`W_F`$ independent of $`0\ne y\in\ell`$. Indeed over K the map kills the two pure exterior squares and identifies the mixed block with the target. The images of y on the two summands span two fixed lines there, so the sum of the two resulting tensor subspaces is fixed. Thus $`\alpha(x',y)`$ lies in this hyperplane for some nonzero y of the F-plane $`\ell`$. As before, this y lies in a commuting plane. Take y primitive in H. Then

```math
                              y\in U_H+p^{k-m}H.                             \tag{9}
```

In fact $`y=s+p^k v`$ with $`s\in S_O`$. Since $`a(s)\in p^kO`$ and $`a(S_O)=p^mO`$, subtracting an element of $`p^{k-m}S_O`$ from s makes it belong to $`U_H`$; the remaining difference with y is in H and divisible by $`p^{k-m}`$ in M, hence in H.

It remains to turn this incidence property into (3), retaining the exponent on the last block. Put $`r=k-m`$ and replace H by the smaller lattice

```math
                           H'=U_H+p^{r-1}E_H .
```

The same y from (9) remains primitive there and now reduces modulo p into $`U_H`$. In particular every integral wedge in $`H'`$ with K-dependent arms projects to zero in $`\Lambda^2(E_H p^{r-1})`$ modulo p. Indeed the saturated plane of any such nonzero wedge contains the indicated primitive y. By the integral exterior-kernel lemma [R22, §2](skew-lines-and-integral-detection.md), those wedges generate the integral kernel in (8) on $`H'`$. The exterior pairing on $`\Lambda^2 H'`$ is perfect, and $`N_F\cap\Lambda^2 H'`$ is saturated, so this integral kernel reduces exactly to the orthogonal complement of the reduced N-lattice in $`H'`$. Pairing with $`u_1\wedge u_2`$ tests precisely the projection just shown to vanish. Double orthogonality yields an element of the N-lattice congruent to $`u_1\wedge u_2`$ modulo p in $`\Lambda^2 H'`$. Normalize its leading coordinate to one. Returning to H gives (3).

Finally n is primitive in N. In a basis beginning with n write the Pfaffian as $`a_0 X^2+b_0 XY+c_0Y^2`$. Formula (3) gives $`v_p(a_0)\ge2r-1`$. We must have $`v_p(b_0)\ge r`$, since otherwise Hensel's lemma applied at zero to the polynomial $`a_0+b_0 Y+c_0Y^2`$ gives a root. Hence $`p^{2r-1}`$ divides the discriminant (at two even $`2^{2r}`$ divides it). Integral changes of basis and choices of the volume generator only change this discriminant by units. This proves Theorem B.

## 6. A common chart for the hyperplanes

Retain M with the splitting $`S_O+E_O`$, and use coordinates

```math
          \omega + y_1\wedge f_1+y_2\wedge f_2 + z f_1\wedge f_2,
     \qquad y_i\in S_O,\quad \omega\in\Lambda^2 S_O,\quad z\in O ,
```

where $`f_1,f_2`$ is the basis of $`E_O`$. Let $`R_M=R_O\cap\Lambda^2 M`$. It is saturated of rank six by (7). The projection $`R_M\to\Lambda^2 S_O`$ is onto, with a linear section satisfying

```math
                         y_i\in p^k S_O,\qquad z\in p^{2k-1}O .              \tag{10}
```

Indeed take three independent primitive covectors s on $`S_O`$ all taking value one on x (use coordinates $`(1,0,0),(1,1,0),(1,0,1)`$). Extend each by zero on $`E_O`$ and use (3) with $`m=0`$; the three pure components form a basis under $`\Lambda^2S_O\simeq S_O^*`$ via a volume.

Write P for the rank-three kernel of this projection. Here is a further intrinsic test on P. For every primitive s with $`s(x)\notin p^kO`$ put

```math
             P_s=\{(y_1,y_2,z)\in P:s(y_1)=s(y_2)=0\} .
```

It is a line summand of P and

```math
                             z(P_s)\subset p^kO.                             \tag{11}
```

Indeed the corresponding N has rank two and contains an element as in (3), with pure component generating the exterior square of $`\ker s`$ in $`S_O`$. The remainder is exactly $`P_s`$. In the binary Pfaffian on this pair the cross coefficient is, up to a unit, the z-coordinate of the second member plus an element of $`p^k O`$ by (3). The last argument of §5 proves (11).

In particular, suppose on P modulo p the two mixed columns are linearly independent at each nonzero argument. Then $`z(P)\subset p^k O`$. For any nonzero residue covector s, the two conditions $`s(y_i)=0`$ have rank two on the residual P, because each nonzero linear combination of the column maps is invertible. Thus their joint kernel is a line. Distinct projective s give distinct such lines, since the two columns at a nonzero argument span a plane. For $`s(x)=1`$ the $`p^2`$ distinct lines span the residual P, since $`p^2>p+1`$. They lift to $`P_s`$ by the rank-two assertion. Now (11) proves the claim.

For comparison, when the input rank is exactly five there is always a bound without the extra column hypothesis:

```math
                  z(R_M)\subset p^{\max(0,2k-e_4)} O .
```

Indeed here $`M=L_O`$. Every primitive integral commuting plane has both arms projecting to zero modulo $`p^k`$ on $`E_O`$. Thus $`z(D\otimes O)\subset p^{2k}O`$ by (5) and saturation of the supporting planes. Finally $`p^{e_4}R_M\subset D\otimes O`$. We do not use this last argument on projections of dependent arm pairs from a larger lattice.

The distinction between the two quotients persists in this chart. Projection of the **true kernel** onto $`\Lambda^2 S_O`$ is onto by (10), but reduction of the **span of the true commuting wedges** in (2) gives only $`X\wedge U`$, not all of $`\Lambda^2 S`$.
