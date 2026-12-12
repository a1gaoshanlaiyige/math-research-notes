# Ten dimensions and only one rational nilpotent algebra

*Research manuscript, 12 December 2026. Why the first persistent finite-level discrepancy with finite limit has to come from the free class-two algebra on four generators.*

## 1. A criterion over the ground field

Write $`K=\mathbf Q_p,\ O=\mathbf Z_p`$, with p arbitrary. For a Lie algebra $`\mathfrak g`$ over K, write

```math
 \begin{split}
 \partial &: \Lambda^2\mathfrak g\longrightarrow\mathfrak g',
                  \quad x\wedge y\longmapsto [x,y],\\
 \mathcal B(\mathfrak g)&=
 \frac{\ker\partial}{d\Lambda^3\mathfrak g+
                 \langle x\wedge y:[x,y]=0\rangle_K},\qquad
 C(\mathfrak g)=\overline{\{[x,y]:x,y\in\mathfrak g\}}\subset\mathfrak g'.
 \end{split}
```

Here d is the Jacobi differential and closure is **p-adic**, not geometric. The last set is a cone, not necessarily closed under addition.

**Theorem.** If $`\mathfrak g`$ is nilpotent, $`\dim\mathfrak g\le10`$, and $`\mathcal B(\mathfrak g)=0`$, then $`C(\mathfrak g)=\mathfrak g'`$ with exactly one exception up to K-isomorphism:

```math
       \mathfrak g=V\oplus\Lambda^2 V,\qquad
       \dim V=4,\qquad [x,y]=x\wedge y,\quad\Lambda^2 V\text{ central}.
                                                                    \tag{1}
```

Here $`C`$ is the proper closed cone of decomposable bivectors.

The consequence for congruence towers is immediate from [F, §§2–4]. If L is any Lie lattice in $`\mathfrak g`$, consider $`G=\exp(p^aL)`$, $`a\ge1`$ for p odd and $`a\ge2`$ at two, or the Lie model $`p^aL`$. Let $`B_\infty`$ be the homological quotient modulo commuting classes, and $`B_m`$ its analogue at power depth $`a+m`$. Then $`B_\infty`$ is finite exactly when $`\mathcal B(\mathfrak g)=0`$: tensor the fixed-lattice formula in [F, §3] with K, noting that the dyadic correction belongs to the rational Jacobi image and that commuting rational pairs can be scaled down to integral pairs. Put

```math
  \bar Y=L\cap\mathfrak g',\qquad
  S=\sum_{x,y\in L}(K[x,y]\cap L),\qquad A=\bar Y/S
```

with $`K[x,y]`$ the line of the single bracket. If $`C=\mathfrak g'`$, every point of $`\bar Y`$ is approximated by single brackets inside $`\bar Y`$; all of these belong to S by clearing the two input denominators. Since S is closed, $`A=0`$. Thus:

* In every nilpotent dimension at most nine, **finite** $`B_\infty`$ implies $`B_\infty\to B_m`$ is an isomorphism for all sufficiently large m.
* In dimension ten with finite limit, only (1) can have a nonzero persistent discrepancy A. Such lattices exist at every prime, even with three independently prescribed nontrivial cyclic summands in A and $`B_\infty=0`$, by [F, §§5,7]. Other lattices in (1) can have $`A=0`$; the conclusion is about the rational algebra, not every integral model.

Everything after this point is an elementary proof of the rational theorem, independent of the comparison for groups.

## 2. Two ways to recover the whole bracket image

First, if $`[x,y]=0`$ and

```math
                 [x,\mathfrak g]+[y,\mathfrak g]=\mathfrak g',
```

the conclusion follows directly: for arbitrary u,v,

```math
         [t^{-1}(x+tu),y+tv]\ \longrightarrow\ [u,y]+[x,v]
                                                        \quad(t\to0).
                                                                    \tag{2}
```

This is the full differential at a commuting pair; no local inverse theorem is needed.

Second, suppose U is an abelian vector subalgebra such that

```math
            0\ne T=[U,\mathfrak g]\subset Z(\mathfrak g),\qquad
                 [U,x]+[U,y]=T\quad\text{for some }x,y.                \tag{3}
```

For $`\pi:\mathfrak g\to\mathfrak g/T`$ we have

```math
  C(\mathfrak g)=(\pi|_{\mathfrak g'})^{-1}C(\mathfrak g/T),
  \qquad
  \mathcal B(\mathfrak g)\twoheadrightarrow\mathcal B(\mathfrak g/T).
                                                                    \tag{4}
```

Indeed the pairs in (3) include a nonempty Zariski open, hence dense, set. Their projected values have closure $`C(\mathfrak g/T)`$, and for each such pair the entire fibre of its projected value consists of single brackets: replace the two inputs by $`x+u,y+v`$ with $`u,v\in U`$. Use any linear section on the derived spaces to lift convergence. For the second assertion lift a cycle downstairs to a bivector upstairs. Its bracket lies in T, so subtract a sum of terms $`u\wedge v`$, $`u\in U`$, to get a cycle. Downstairs each subtracted term is a commuting wedge, and both types of defining relations descend. This proves (4).

We work by induction on the total dimension, so any occurrence of (3) proves the theorem in that case: the quotient has dimension at most nine. In particular, we may impose

```math
 \operatorname{rank}(\operatorname{ad}x)\ge3
       \quad\text{whenever }0\ne[x,\mathfrak g]\subset Z(\mathfrak g),
                                                                    \tag{5}
```

by applying (3) with $`U=Kx`$ otherwise.

## 3. Two pencils of maps

We record when a pair of maps $`f,g:H\to T`$ has

```math
                   f(P)+g(P)=T
             \quad\text{for a two-plane }P\subset H.                   \tag{6}
```

Throughout they are linearly independent.

**Three outputs.** If $`\dim T=3`$ and both maps are onto, (6) holds. Otherwise the two image planes agree on a dense open of pairs of inputs. Fix generic x and vary y there. Then $`g(x)`$ belongs to every plane spanned by $`f(x),f(y)`$ on this open, hence to $`Kf(x)`$. By the polynomial identity it follows that $`f(x),g(x)`$ are dependent for all x. For any linear f of rank at least two this forces $`g=\lambda f`$: test two independent image vectors and their sum, then a third vector in combination with each, including vectors in the kernel. This is a contradiction.

**Four outputs.** Suppose $`\dim T=4,\ \dim H=3`$ or 4, the images together span T, and every nonzero pencil member has rank at least three. If some member f is invertible, take x with $`f(x),g(x)`$ independent. Failure of (6) implies that the two maps to $`T/\langle f(x),g(x)\rangle`$ take dependent values on each y. The first map is onto a plane, so $`g-\lambda f`$ has rank at most two, impossible.

Otherwise both ranks are three and their images are distinct hyperplanes. Restrict if necessary to a generic three-space on which both are injective. Put $`J=\operatorname{im} f\cap\operatorname{im}g`$, $`H_f=f^{-1}J,\ H_g=g^{-1}J`$ inside this three-space. For generic P, failure means the lines $`f(P\cap H_f)`$ and $`g(P\cap H_g)`$ agree, because any intersection of the two image planes lies in J. If $`H_f\ne H_g`$, take P spanned by one generic line in each; their images can be distinct, a contradiction. If $`H_f=H_g`$, the two isomorphisms from this plane to J agree on all projective lines, hence differ by a scalar. Then $`g-\lambda f`$ vanishes on a plane and has rank at most two even on the original H. This proves (6).

## 4. Class at most two

The abelian case is immediate. Put $`V=\mathfrak g/Z(\mathfrak g),\ d=\dim V,\ w=\dim\mathfrak g'`$; then $`d+w\le10`$. The bracket $`\alpha:\Lambda^2 V\to\mathfrak g'`$ has zero common radical. The hypothesis $`\mathcal B=0`$ implies its kernel is spanned by decomposable vectors there: project cycles to $`\Lambda^2 V`$ and note that Jacobi boundaries project to zero.

For $`d\le3`$ all bivectors are decomposable. For $`d=4`$, if the kernel is zero we have $`w=6,\ \dim\mathfrak g=10`$, giving (1) by taking a linear section. The split Pfaffian quadratic form Q in six variables vanishes precisely on decomposables; in coordinates it is $`z_{12}z_{34}-z_{13}z_{24}+z_{14}z_{23}`$. Thus (1) has the asserted cone, and its rational commuting quotient vanishes since all cycles have a central slot after linear expansion. Otherwise take a nonzero decomposable kernel member u. The polar form b of Q is nonsingular, and for generic z the bivector

```math
                           z-\frac{Q(z)}{b(z,u)}u
```

is decomposable with the same image. This gives density.

Suppose $`d\ge5,\ w\le4`$. By (5) all nonzero contractions have rank at least three. A contraction of rank w suffices, so the only remaining case is $`w=4`$ with all such ranks three. Choose $`0\ne x\in V`$, then $`y\notin Kx`$ commuting with x, possible since the kernel has dimension $`d-3\ge2`$. If the two images together have dimension four, use (2). Otherwise the two maps are onto the same three-space and independent by zero common radical. By §3 a lift of $`U=Kx+Ky`$ fulfils (3).

Finally $`d=w=5`$ is the only other possibility. The kernel of $`\alpha`$ has dimension five, hence contains a nonzero decomposable. Let U be the corresponding commuting plane. Each nonzero contraction from U has rank exactly three by (5), since it kills U. For $`T=[U,V]`$, dimension five is dealt with by (2). In dimensions three or four apply §3 with $`H=V/U`$ and the two contractions from a basis of U; every nonzero combination has rank three. This gives (3) and completes this case.

## 5. Higher class: the last two stages

Write l for the nilpotency class, $`l\ge3`$, and $`\gamma_i`$ for the lower central series. Put

```math
 \begin{gathered}
 V=\mathfrak g/\gamma_2,\quad W_i=\gamma_i/\gamma_{i+1},\
 T=W_l=\gamma_l,\quad U=\gamma_{l-1},\qquad
 E=U/(U\cap Z(\mathfrak g)),\\
 r=\dim V,\quad w_i=\dim W_i,\quad t=\dim T,\quad h=\dim E .
 \end{gathered}
```

Then U is abelian and $`[V,E]=T`$ via the induced pairing. By (5) each $`0\ne e\in E`$ has contraction $`b_e:v\mapsto[v,e]`$ of rank at least three. In particular

```math
               r,t\ge3,\qquad
               r+t+\sum_{i=2}^{l-1}w_i\le10,\qquad w_{l-1}\ge h\ge1 .
                                                                    \tag{7}
```

Suppose $`h\ge2`$. If $`t=3`$, use two independent contractions and §3 to get (3). If $`t=4`$, then $`r\le4`$. Choose two independent contractions whose images together span T: either there is a surjective one, or there are two distinct rank-three images. Again §3 gives (3). The only possibility left by (7) is

```math
                  l=3,\quad r=3,\quad w_2=h=2,\quad t=5 .
                                                                    \tag{8}
```

Here choose a basis $`X,Y,Z`$ in V with $`[X,Y]=0\bmod T`$; this is possible since the kernel of $`\Lambda^2V\to W_2`$ is a line, necessarily decomposable. Put $`H=KX+KY`$ and identify H with $`W_2`$ by $`u\mapsto [u,Z]\bmod T`$. Then

```math
      T=\operatorname{Sym}^2 H\oplus H,\qquad
       [u,\widetilde w]=(uw,0),\qquad [Z,\widetilde w]=(0,w)
                            \quad(u,w\in H),                          \tag{9}
```

where tildes denote lifts in $`\gamma_2`$ of the identified copies in $`W_2`$. Indeed $`V\otimes W_2\to T`$ is onto with one-dimensional kernel; Jacobi supplies $`X\otimes Y-Y\otimes X`$, proving (9).

Actual lifts of X,Y can be made commuting. To see this, their wedge can be completed to a cycle by subtracting a sum of terms with one slot in $`\gamma_2`$, because their bracket lies in T. Its projection to $`\Lambda^2V`$ is nonzero. Jacobi terms have zero projection, so $`\mathcal B=0`$ provides a commuting pair with nonzero projection. This projection spans $`K(X\wedge Y)`$, and therefore the pair projects to a basis of H. Taking linear combinations gives the desired commuting lifts. Fix them, choose a lift of Z, and now take $`\widetilde u=[u,Z]`$ in $`\mathfrak g`$; these choices split $`\gamma_2`$ as $`\widetilde H\oplus T`$.

For a generic target $`\widetilde u+(S,w)`$ with $`u,w`$ independent in H, fix $`v\notin Ku`$. Formula (9) gives

```math
           [u-\widetilde w,\ Z+\lambda v+\widetilde h_0]
                =\widetilde u+(u h_0+\lambda v w,w).
```

Since $`vw`$ is nonzero modulo $`uH`$ in $`\operatorname{Sym}^2 H`$, choose $`\lambda,h_0`$ to attain S. This proves density in (8).

## 6. A one-dimensional effective penultimate stage

Suppose now $`h=1`$. Choose a generator x of E. Write $`b(v)=[v,x]`$, a surjection onto T. In this section brackets may be taken in the associated graded Lie algebra for the lower central series, followed by $`W_{l-1}\to E`$ when indicated. This works because $`[V,W_{l-1}]`$ factors through E.

If $`l=3`$, the coefficient of $`[v,v']`$ in E is a nonzero alternating form $`\alpha`$. Jacobi gives $`\phi\wedge\alpha=0`$ for every $`\phi`$ in the row space of b. Three independent such $`\phi`$ force $`\alpha=0`$ by extending them to a basis, a contradiction.

For $`l\ge4`$, let $`\lambda(v,w)`$ be the coefficient of $`[v,w]`$ in E for $`w\in W_{l-2}`$. It is nonzero by lower central generation. Jacobi gives

```math
        [[v,v'],w]=\lambda(v',w)b(v)-\lambda(v,w)b(v').                 \tag{10}
```

Fix w with $`\lambda(-,w)\ne0`$. The right side spans $`b(\ker\lambda(-,w))`$ of dimension at least $`t-1`$. The left side factors through $`W_2`$ for this w, so $`w_2\ge t-1\ge2`$.

If $`l=4`$, take $`w=[v,v']`$ in (10). For generic v and $`v'`$, $`b(v),b(v')`$ are independent, hence

```math
                \lambda(v,[v,v'])=\lambda(v',[v,v'])=0
```

identically. Thus $`\lambda(u,[v,v'])`$ is alternating in all three inputs. Its cyclic sum is zero by Jacobi projected to E; in characteristic zero the form itself vanishes, contrary to generation of $`W_2`$.

If $`l\ge5`$, (7) and $`w_2\ge2`$ leave only

```math
              l=5,\quad r=t=3,\quad (w_2,w_3,w_4)=(2,1,1).
```

Choose $`0\ne z\in W_3`$. Here $`D:W_2\to T,\ P\mapsto[P,z]`$, is injective by (10), and $`W_4=E`$. Write $`[v,P]=\mu(v,P)z,\ [P,Q]=q(P,Q)x`$. Another Jacobi identity gives

```math
            q(P,Q)b(v)=-\mu(v,P)D(Q)+\mu(v,Q)D(P).
```

The right side lies in a two-dimensional subspace of T, whereas b is onto, so $`q=0`$. Taking P,Q independent now gives $`\mu=0`$, contrary to generation of $`W_3`$. This rules out the last possibility and proves the theorem.

**Companion [F].** [Persistent finite-level classes with zero inverse limit](persistent-classes.md), especially §§2–5 and §7. The density argument here uses the rational commuting quotient, not the stronger assertion that the integral commuting quotient is zero. It makes no statement about arbitrary, nonnilpotent Lie algebras, nor about minimal dimensions without the finite-limit condition.
