# A cubic pencil and four elementary divisors

*Research manuscript, 12 December 2026. Proposed proofs, not externally refereed.*

> **导读**　取五个输入、四个交换子方向。若一个素数上确实需要四个生成元，上篇把所有真实交换平面在剩余域上压成一束过同一点的直线。本篇研究铅笔外的三维混合项恰由一个不可约三次矩阵控制的情形。奇素数的四个指数只能是 $`1,a,a,a`$。二进情形正好多两行，来自两种不同现象：一个模二恒等式和一张模二有奇点却升不到模四的表。所有行都能整体实现，尤其可以同时得到四份二阶群或四份四阶群。

## 1. The list

For a finitely generated torsion-free group G of class two write

```math
 L=G/Z(G),\quad W=G',\quad R=\ker(\alpha:\Lambda^2L\to W),\quad
 B=R/\langle v\wedge w:\alpha(v,w)=0\rangle ,
```

where $`\alpha`$ is the commutator table. Thus B is the quotient of integral second homology by the images of commuting pairs [I, §2](finite-quotients-invisible.md). Assume

```math
     \operatorname{rank}L=5,\qquad
     \operatorname{rank}W=4,\qquad \dim_{\mathbf F_p} B/pB=4.                 \tag{1}
```

Let $`O=\mathbf Z_p,\ V=L\otimes O,\ R_O=R\otimes O`$ and let $`D_p`$ be the O-span of the **actual** decomposable bivectors in $`R_O`$. By [R26, §§1,3](four-radicals-and-rigid-pencils.md) B is finite and

```math
        R_O/D_p=B_p=\bigoplus_{i=1}^4 C_{p^{e_i}},\qquad
               1\le k=e_1\le e_2\le e_3\le e_4 .
```

Modulo $`p^k`$, $`D_p`$ has image $`x\wedge U`$ for a decomposition
$`V=Ox\oplus U\oplus E,\ \operatorname{rank} U=\operatorname{rank}E=2`$.
Put $`S=Ox+U`$. Let P be the kernel of the projection $`R_O\to\Lambda^2 S`$. This projection is onto by [R26, §6](four-radicals-and-rigid-pencils.md), so P is free of rank three.

**Cubic condition.** In a basis $`f_1,f_2`$ of E, for every nonzero element of $`P/pP`$ the two mixed columns in

```math
             Y\wedge f_1+Y'\wedge f_2+T f_1\wedge f_2
```

are linearly independent modulo p. Equivalently Y identifies P with S and $`Y'=B_0Y`$ on P for some matrix $`B_0`$ with irreducible cubic characteristic polynomial modulo p. Indeed both columns and every nonzero linear combination must be invertible on reduction. The condition will only be required in one such splitting.

**Theorem.** Under (1) and the cubic condition the complete list of exponent multisets is

```math
 \begin{array}{c|c}
 p\text{ odd} & (1,a,a,a)\\
 p=2 & (1,a,a,a),\quad (1,a,a,a+1),\quad (2,a,a,a)
 \end{array}
 \qquad (a\ge1).                                                        \tag{2}
```

The entries are to be sorted, and repetitions among the choices do no harm. Each choice can be attained. In fact at finitely many primes make any of these choices independently and at other prescribed primes use any local prescription of [R25, Theorem A](four-primary-factors-and-gluing.md). They are attained together, with no additional factors, by a single group with $`Z(G)=G'`$ and with the cubic condition at the primes designated for (2). All its classes are jointly detected by the power quotients. With the requirement of the cubic condition removed, the same groups B occur for every input rank at least five.

The statement does not classify pencils outside the cubic condition. The new dyadic possibilities include $`C_2^4`$ and $`C_4^4`$; the sufficient inequality of [R25](four-primary-factors-and-gluing.md) does not cover either.

## 2. Coordinates

Fix the splitting above. Write $`M=B_0`$, to distinguish the matrix from the group B. By adding the first mixed column to the second if necessary, at two we can assume that the characteristic polynomial modulo two is $`t^3+t+1`$: the two irreducible cubics are translates. Use the basis $`x,e_1=Mx,e_2=M^2x`$ of S, valid by irreducibility, and take U spanned by the last two. Write

```math
 M(y_0,y_1,y_2)=(a_0 y_2,\ y_0+b y_2,\ y_1+c y_2).
```

A general element of $`R_O`$ has pure component
$`\omega=x\wedge u+z e_1\wedge e_2,\ u=l e_1+j e_2`$
and other components $`Y,Y',T`$ as above. We can arrange

```math
 Y'=M Y+z W_0,\qquad T=\ell(Y)+fz+A(u),                                   \tag{3}
```

where $`\ell,A`$ are linear and

```math
   W_0,\ell\equiv0\bmod p^k,\qquad f,A\equiv0\bmod p^{2k-1}.
```

Here and below divisibility of a vector or linear form means divisibility of all its coordinates.

In fact [R26, §6](four-radicals-and-rigid-pencils.md) gives $`T(P)\subset p^kO`$, hence the bound on $`\ell`$. Its section gives (3) with $`zW_0`$ provisionally replaced by $`D(\omega)`$ divisible by $`p^k`$, with the indicated bounds on $`f,A`$ after eliminating the first mixed column of the section. Replace the lift of each $`s\in S`$ by $`s+t_1(s)f_1+t_2(s)f_2`$ for $`t_i`$ divisible by $`p^k`$. In the new coordinates the change in D is

```math
            \iota_{t_2}\omega-M\iota_{t_1}\omega,\qquad
            \iota_t(v\wedge w)=t(v)w-t(w)v .
```

On $`x\wedge u`$ this supplies arbitrary multiples of u and $`Mu`$, and arbitrary linear forms in u times x and $`Mx`$. The $`e_2`$-rows of u and $`Mu`$ are $`j,l+cj`$, a unimodular pair. Thus we can cancel all of $`D(x\wedge u)`$. The change in $`\ell`$ is divisible by $`p^k`$, and that in the pure coefficients of T by $`p^{2k}`$, by expansion. This proves (3) without changing the pencil modulo $`p^k`$.

Identify $`\omega`$ with $`s=(z,-j,l)`$ via the volume on S. When $`\omega`$ is primitive the simple bivectors in the chart satisfy precisely

```math
             s(Y)=s(Y')=0,\qquad Y\wedge Y'=T\omega .                        \tag{4}
```

These are the Plücker relations; the last equation is one scalar condition after the first two. An integral primitive bivector that is simple over $`\mathbf Q_p`$ has a basis of its saturated supporting plane as arms up to a unit. For a primitive solution of (4), the pencil gives

```math
                      u\text{ primitive},\qquad z,Y\equiv0\bmod p^k.       \tag{5}
```

In constructing examples from (3), before any pencil is known, we will still know that $`\omega`$ is primitive for every primitive simple relation. Otherwise reduction would give $`Y\wedge MY=0`$, forcing $`Y=0`$ modulo p and then all coordinates zero.

For primitive s the rows s and $`sM`$ are independent modulo p. On any chart given by a unit two-row minor, the first two equations are therefore solved by

```math
                 Y=\lambda J_s+zP_s,\qquad P_s\in p^{v(W_0)}S,
```

where $`v=v_p,\ v(0)=\infty`$, $`J_s`$ is their primitive cross product up to sign, and $`P_s`$ is linear in $`W_0`$ with coefficients regular on the chart. The equality
$`J_s\wedge M J_s=C_s\omega`$
has $`C_s`$ a unit by irreducibility. At $`z=0`$ choose the sign so that

```math
            J(u)=((l+cj)l-bj^2,\ lj,\ j^2).                              \tag{6}
```

This formula follows directly by annihilation by $`s,sM`$. At $`u=(1,0),(0,1),(1,1)`$ the three vectors form a basis. In all uses of lifting below we work on unit charts.

A solution at which the three scalar equations in (4) have independent derivatives on $`R_{\mathbf Q_p}`$ gives a regular plane in the sense of [R25, §2](four-primary-factors-and-gluing.md): the affine cone on the Grassmannian is cut out locally by these three Plücker coordinates, so this condition says exactly that its tangent space plus $`R_{\mathbf Q_p}`$ is the whole exterior square. Rescaling any coordinates by nonzero powers of p and dividing equations accordingly preserves this condition over $`\mathbf Q_p`$.

## 3. Excluding the opposite chart

Take the largest common scaling

```math
 m=\min\{v(W_0),v(\ell),\lfloor v(f)/2\rfloor,\lfloor v(A)/2\rfloor\},\qquad
 (W_0,\ell,f,A)=(p^m w,p^m \rho,p^{2m}g,p^{2m}h).
```

It is finite, since otherwise every pure $`\omega`$ would be allowed. Every primitive solution has $`Y\in p^m S`$. Indeed if $`d=v(Y)<m`$, then $`Y/p^d,Y'/p^d`$ are independent on reduction, whereas $`v(T)>2d`$. Thus $`Y=p^m y`$ gives integral equations with columns $`y,y'=My+zw`$ and scalar $`\rho(y)+gz+h(u)`$ after division.

Consider $`z=1`$ over the residue field. Write $`s=(1,s_1,s_2)`$ and $`H(s)=h(s_2,-s_1)`$. The following three equations in five variables have **no regular solution** over $`\mathbf F_p`$, where regular here means derivative of rank three:

```math
     s(y)=s(y')=0,\qquad
     q(y)=\rho(y)+g+H(s),\qquad
     q(y)=y_1 y'_2-y_2 y'_1,\qquad y'=My+w.                               \tag{7}
```

Otherwise the multi-variable Hensel lemma with a unit minor would lift a primitive solution with $`z=1`$, contradicting (5). We analyze solely this necessary test for now; a singular residue solution need not lift.

**First, $`h=0`$ on reduction.** Suppose not. If $`w=0`$ take $`y=0`$ and solve $`g+H(s)=0`$; the first two derivatives in y are independent and the last derivative in s is nonzero. If $`w\ne0`$, use

```math
            y=(t-M)^{-1}w,\quad y'=ty,\qquad
                    t\in\mathbf F_p ,
```

and the extra pair $`y=0,y'=w`$ at infinity. The directions of the nonzero columns form a nonsingular conic: the three coefficients of $`\operatorname{adj}(t-M)w`$ in descending order are triangular with diagonal one in the basis $`w,Mw,M^2w`$. Thus these $`p+1`$ directions cannot all lie on one projective line, even at two. Choose a pair whose nonzero direction lies outside the span of x and the vector representing H as a functional on s. We can then impose $`s(x)=1`$, annihilate both columns, and solve the last scalar equation by adjusting H. At finite t the first and last equations have independent derivatives in $`s_1,s_2`$; subtracting t times the first from the second leaves the nonzero derivative $`s(M-t)`$ in y. At infinity interchange the roles of the first two equations, using the nonzero derivative s. This contradicts (7).

**Odd p.** We claim all of $`w,\rho,g`$ vanish on reduction. Write $`\rho_i`$ for the entries of the row $`\rho`$ in this paragraph, indexed from zero. If $`\rho`$ as a row or g is nonzero, use

```math
 q(y)=y_1(y_1+c y_2+w_2)-y_2(y_0+b y_2+w_1).
```

Fix $`y_2\ne-\rho_0`$ and solve the last equation for $`y_0`$. If the first entry is nonzero, then $`\rho(y)+g`$ as a polynomial in $`y_1`$ has degree two with nonzero leading coefficient. If the first entry vanishes but $`\rho_1\ne0`$ the degree is one. Otherwise choose $`y_2\ne0`$ with $`\rho_2 y_2+g\ne0`$. Thus we can make $`q(y)\ne0`$ in every case. The first two equations determine $`s_1,s_2`$ by this same determinant, yielding a regular solution.

If the row and g vanish but $`w\ne0`$, choose finite t as above with y not parallel to x; at most one t must be avoided. Take $`s(x)=1,\ s(y)=0`$. The derivative of the first equation in $`s_1,s_2`$ is nonzero. The second minus t times the first and the last equation have y-derivatives

```math
         s(M-t),\qquad v\longmapsto\det_{12}(y,(M-t)v),
```

which are independent since the former row before composition takes value one on x and the latter zero. This also contradicts (7).

**At two.** With $`M y=(y_2,y_0+y_2,y_1)`$ on reduction, the possibilities remaining after the regular-solution test are exactly

```math
 \begin{array}{c|c|c|c|c}
 w&\rho&g&\#\text{ solutions of (7)}&
       \big(\rho J(1,0),\rho J(0,1),\rho J(1,1)\big)\\\hline
 000&000&0&4&000\\
 001&101&1&0&101\\
 011&001&1&0&011\\
 111&100&1&0&110\\
 101&110&1&1&111
 \end{array}                                                              \tag{8}
```

All triples here are ordered from coordinate zero. For reproducibility the following elementary finite check computes the first four columns. The first two derivative rows are always independent by irreducibility, so the last row just has to be tested against their span.

```python
from itertools import product
V = list(product(range(2),repeat=3))
def add(a,b): return tuple(x^y for x,y in zip(a,b))
def M(a): return a[2],a[0]^a[2],a[1]
def dot(a,b): return sum(x*y for x,y in zip(a,b))%2
def det(a,b): return a[1]*b[2]^a[2]*b[1]
for w,L,g in product(V,V,range(2)):
    n = reg = 0
    for s,y in product(V[4:],V):
        Y = add(M(y),w)
        if dot(s,y) or dot(s,Y) or (det(y,Y)^dot(L,y)^g): continue
        n += 1
        a = s+y[1:]
        b = (s[1],s[2],s[0]^s[1])+Y[1:]
        c = tuple(det(v,Y)^det(y,M(v))^dot(L,v)
                  for v in (V[4],V[2],V[1]))+(0,0)
        reg += c not in ((0,)*5,a,b,add(a,b))
    if not reg: print(w,L,g,n)
```

## 4. The four exceptional binary rows

Take any of the last four rows of (8). Then $`m\ge1`$, since $`v(\ell)\ge k`$. A primitive solution has z even, u primitive. On reduction $`y=\lambda J(u)`$ and the scalar equation is

```math
                   \lambda^2=\rho(J(u))\lambda .
```

This uses $`C_s=1`$ on the binary residue field. At each of the two or three directions with $`\rho(J(u))=1`$, either choice of $`\lambda`$ lifts to a regular solution for every lift of u and every even z: the scalar derivative in $`\lambda`$ is a unit. Indeed $`y=\lambda J_s+zP'_s`$ in the scaled equations, with $`P'_s`$ integral on the minor chart. We call these the supported directions.

Consider the lattice of the solutions in coordinates

```math
                          (u,\ z/2,\ y=Y/2^m).                              \tag{9}
```

Its reduction spans both u coordinates and the $`J(u)`$'s at the supported directions: take $`z=0`$ and the two roots. The $`z/2`$ coordinate is obtained by changing z to 2. When there are three supported directions this proves by Nakayama that the solution lattice is the full lattice in (9), hence gives $`(1,m,m,m)`$.

If only two directions are supported the solution lattice lies in the sublattice where y modulo two belongs to their span. To see that it fills this lattice take independent supported $`u,u'`$, fix $`z=0`$, and take odd-root solutions at u and $`u+2u'`$. Their difference is divisible by two in (9), but in its y-coordinate divided by two and reduced modulo two we get, up to adding a multiple of $`J(u)`$,

```math
                  (0,1,0)=J(1,0)+J(0,1)+J(1,1)\pmod 2 .
```

Indeed subtract the quadratic expressions in (6); the mixed derivative in the second coordinate is the determinant of the two directions modulo two, and $`c=0`$ modulo two. This vector lies outside the two supported directions in y-space. Thus the difference supplies the missing generator after reduction **in the sublattice**: it vanishes in the ambient reduction and has nonzero extra coordinate. This proves $`(1,m,m,m+1)`$.

Only regular solutions were used to generate these spans. Conversely, the three rows with no residue solution in the opposite chart already suffice to realize the second type in this section. For the last row, take the integral lift

```math
 M y=(y_2,y_0+y_2,y_1),\qquad
 w=(1,0,1),\quad \rho=(1,1,0),\quad g=1,\quad h=0 .
```

The sole residue solution of (7) is $`y=(0,0,1),s=(1,0,0)`$. It does not lift even modulo four: the expression

```math
                  y_1(y_1+1)-y_2(y_0+y_2)-y_0-y_1-1
```

equals $`-2`$ there and all its derivatives are even. Any unit z could have been scaled to one, so all primitive solutions have even z. This realizes $`(1,m,m,m)`$ for every $`m\ge1`$ by putting the scaling back into (3).

## 5. The zero row and the parity relation

Now take all $`w,\rho,g,h`$ zero on reduction. This includes all odd primes. Thus $`v(W_0),v(\ell)\ge m+1`$ and $`v(f),v(A)\ge2m+1`$, with equality for at least one of f and A by maximality of m.

Since z is divisible by p, the scaled first two equations on reduction give $`y=\lambda J(u)`$. The scalar equation gives $`\lambda^2=0`$ up to a unit; hence $`Y`$ is divisible by $`p^{m+1}`$. Thus $`Y'`$ also is, so that the scalar T is divisible by $`p^{2m+2}`$ because $`\omega`$ is primitive. Now (3) forces $`A(u)`$ divisible by $`p^{2m+2}`$ for each primitive solution. Such u span modulo p by [R26, §3](four-radicals-and-rigid-pencils.md), so the same holds for A. Writing $`a=m+1`$ gives

```math
  (W_0,\ell,f,A)=(p^a w_1,p^a\rho_1,p^{2a-1}g_1,p^{2a}h_1),
                   \qquad g_1\in O^\times.                                  \tag{10}
```

Here the subscripts refer to the new scaling, not individual entries.

Use coordinates

```math
                        (u,\ Z=z/p,\ v=Y/p^a).
```

For primitive u and any $`\lambda\in O`$, the first two equations give
$`v=\lambda J_s+pZP''_s`$
as before. In the last equation, divided by $`p^{2a}`$, the reduction is

```math
               g_1 Z=C_s\lambda^2-\rho_1(J(u))\lambda-h_1(u)\pmod p.          \tag{11}
```

The coefficient $`C_s`$ is taken at $`z=0`$ on reduction. The derivative of the scalar equation in Z is a unit, as all other occurrences of Z in the solution and coordinate chart come through $`pZ`$. Thus each choice lifts, with Z uniquely determined, and the solutions are regular.

For odd p the second difference at $`\lambda=0,1,2`$ gives a unit in the Z-coordinate and zero in the other coordinates modulo p. Taking the first differences and then $`\lambda=0`$ supplies all v and u by (6). Thus the normalized lattice is full and the exponents are $`(1,a,a,a)`$.

At two let F be the unique binary linear form with

```math
           F(J(u))=1-\rho_1(J(u))\qquad (u\ne0\text{ on reduction}).
```

Existence and uniqueness follow from the three basis vectors in (6). The reduction of the normalized solution lattice is exactly the graph

```math
                          Z=F(v)+h_1(u)\pmod 2 :                             \tag{12}
```

inclusion follows from (11), and the projections to $`(u,v)`$ span by using the two values of $`\lambda`$ at each direction.

To get the **full preimage** of this graph, keep u fixed and change $`\lambda`$ by two. Both Z and v change by multiples of two. Consequently $`s`$, $`J_s`$, and $`pZP''_s`$ are unchanged modulo four, so

```math
             \Delta v/2=J(u),\qquad
             \Delta Z/2=-\rho_1(J(u))\pmod2 .
```

For the second identity subtract the exact scalar equations modulo four: the quadratic term has zero difference there, since the two column changes divided by two are $`J(u),MJ(u)`$ modulo two and the original columns are the same pair times $`\lambda`$ modulo two. Hence the difference divided by two violates (12) by one. Equivalently the difference supplies the extra nonzero generator in the reduction of the index-two preimage, while projecting to zero in the ambient reduction. Nakayama again proves equality.

A shear eliminates $`h_1(u)`$ using the two unrestricted u coordinates. If $`F=0`$, the resulting exponents are $`2,a,a,a`$. If $`F\ne0`$, the block on z and one Y-coordinate has generators $`(4,0),(2,2^a)`$ after a choice of basis. Its Smith exponents are $`1,a+1`$; the remaining two are a. Both possibilities occur: take $`M`$ as in §4, and in (10) take $`h_1=w_1=0,\ g_1=1`$, with $`\rho_1=(1,1,0)`$ or zero respectively. At odd primes take any monic irreducible cubic on reduction and its companion matrix in the form of §2; take $`h_1=w_1=\rho_1=0,\ g_1=1`$.

For these examples the needed input $`z\equiv0\bmod p`$ follows directly. First all primitive simple relations have primitive $`\omega`$ as in §2. The comparison of valuations in §3 gives $`p^{a-1}\mid Y`$. Dividing by this scale gives the zero residue row, hence $`p^a\mid Y`$ by the unit leading coefficient $`C_s`$, even without first assuming z divisible by p. Comparing the two sides of the last equation of (4) now forces $`p\mid z`$ by (10). Thus the example calculations did not assume their conclusion.

## 6. Passing to one group

Each local model (3) is the kernel of a surjective four-output table: in the ten coordinates choose freely $`\omega,Y`$, and (3) specifies the remaining four. The preceding calculations show that regular commuting planes generate the local spans of finite index. For a finite list apply [R25, Theorem B](four-primary-factors-and-gluing.md), using its regular models for the other permitted prescriptions. It remains to check that in input rank five the cubic description is retained.

In each model the special-fibre kernel contains $`\Lambda^2\bar S`$, has zero last coordinate, and modulo $`\Lambda^2\bar S`$ is precisely the stated three-dimensional mixed subspace. The reduction of the actual commuting span is $`\bar x\wedge\bar U`$. These two reductions persist on a sufficiently small open of the local table, by the proof of [R25, §2](four-primary-factors-and-gluing.md). The pencil intrinsically recovers $`\bar S`$ by [R26, Theorem A](four-radicals-and-rigid-pencils.md). Upon replacing its complement by another, the mixed columns of the kernel modulo $`\Lambda^2\bar S`$ change only by the induced choice of basis of $`V/\bar S`$, since they have no exterior component in that quotient. The projection onto $`\Lambda^2\bar S`$ remains onto, so the residual mixed condition is exactly the one for P in §1. The rational gluing can be done in these opens. The assertion in larger ranks about the quotient groups alone is part of [R25, Theorem B](four-primary-factors-and-gluing.md). This proves the theorem.
