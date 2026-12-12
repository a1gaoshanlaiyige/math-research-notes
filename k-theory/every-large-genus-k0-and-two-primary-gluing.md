# Curves in every genus at least 49 with matching pointwise K-theory towers

> **导读**　对亏格至少 49 的每个整数，本文在特征 619 中构造两条光滑曲线。两条曲线的雅可比簇有不同的几何 $p$ 阶群概形，但每个有限代数各自给出的 $K_0$ 环仍相同。固定测试代数后，即使保留全部常数扩张、限制、转移与 Frobenius，仍可安排同构。不能要求这些同构同时与不同测试代数之间的映射交换。
>
> 困难在素数 2。把已知的一对小亏格例子放入四元群覆盖，会引入指数为 2 的幂的格粘合。我们计算这个粘合，并用四阶扭点上的分歧作用证明两个辅助雅可比簇的联合 2 进单值群足够大，因而能在某个有限域点上真正配平两张整格。本文是未经同行评议的研究稿。

## 1. Statement

Let $p=619$. For each $g\ge49$ there is a finite field $k$ of characteristic $p$ and a pair $D_A,D_B$ of smooth projective geometrically connected curves of genus $g$ over $k$ such that:

* Their Jacobians have nonisomorphic $p$-torsion group schemes even over $\bar k$.
* For every prime $\ell\ne p$ their integral Tate modules are isomorphic as polarized Galois modules.
* For each finite commutative $k$-algebra $R$, the systems
```math
      K_0((D_A)_{R\otimes_k k_m}),\qquad
      K_0((D_B)_{R\otimes_k k_m}),\qquad k_m=\mathbf F_{|k|^m},
```
are isomorphic as families of $\lambda$-rings with constant-field restriction, additive transfer and Galois action. The isomorphism may depend on $R$.

We use the [genus-sixteen example](genus-sixteen-three-point-minimum.md), and the [point-group and tower criteria](pointwise-k0-and-one-pullback.md) for $K_0$. The new issue is not an isogeny calculation away from two. The degree of the isogeny below is a power of two, and the gluing of the three factors at two has to be respected.

For a finite even subset $A$ of the geometric projective line write $C_A$ for the smooth double cover branched there and $J_A$ for its Jacobian. We work over finite extensions when choosing coordinates and square roots of constants. All branch sets in the geometric construction are defined pointwise over some finite field. The two genus-sixteen curves in the cited example are hyperelliptic. Indeed, on $y^{64}=x(x-1)^{31}$ put $z=y^2/(x-1)$; then $z^{32}=x/(x-1)$ and $(y(z^{32}-1))^2=z(z^{32}-1)$. On $y^{34}=x(x-1)$ use $(2x-1)^2=1+4y^{34}$. We therefore start with two branch sets of size 34, projectively equivalent respectively to
```math
                       \{0,\infty\}\cup\mu_{32},\qquad \mu_{34}.
```
We will call these $A,B$. Their Jacobians have equal Smith data for every Frobenius power but different values of $\dim(\ker F^2\cap\ker V^3)$ on the geometric Dieudonné modules modulo $p$, differing by two. Over $\mathbf F_{p^{32}}$ the endomorphism Frobenius on each Jacobian is multiplication by $p^{16}$. After any necessary finite extension to realize our chosen models, we retain this last property with the corresponding power.

## 2. A pair of four-group covers

Each branch set separately admits an involution acting freely on it. After scaling the group of roots to the solutions of $z^m=-1$, with $m=32,34$ respectively, use $z\mapsto1/z$. Conjugate the two involutions separately to $\iota:x\mapsto-x$. Thus $A,B$ consist of 17 pairs each, away from zero and infinity. We can still scale $B$ with any nonzero scalar.

For an even target genus choose a scaling with no common pair. For an odd target genus choose one with an odd number $k_0$ of common pairs. Such a scaling exists: in the coordinate $x^2$ on pairs, the sum of the intersection sizes over all scalings is $17^2$, an odd integer. In either case $k_0<17$ because projectively equivalent branch sets would give isomorphic geometric Jacobians. Put $n=17-k_0$ and let $U=A\cap B$. Write $A\setminus U=\{\pm a_i:1\le i\le n\}$ and $B\setminus U=\{\pm b_i:1\le i\le n\}$.

Choose
```math
                h=(g-48+k_0)/2\ge1 .
```
Let $E$ consist of $h$ additional distinct pairs disjoint from $A,B$, also away from zero and infinity. Keep $h-1$ of them fixed and let the last pair $\{z,-z\}$ move over the open line excluding zero and the fixed branch coordinates. Define
```math
 \begin{split}
 C &= \{a_i,b_i:1\le i\le n\}\cup E,\\
 S &= A\mathbin{\triangle} C=U\cup\{-a_i,b_i:1\le i\le n\}\cup E,\\
 C'&= B\mathbin{\triangle} S=\iota C .
 \end{split}
```
Consider the smooth projective models of the two composita of quadratic covers with branch sets $(A,S)$ and $(B,S)$. They are connected four-group covers with third quotients $C_C,C_{C'}$, respectively. All three quadratic quotient maps are nontrivial. The base has genus zero and inertia at every branch point has order two. The genus of either compositum is the sum of the three quotient genera,
```math
               16+(16+h)+(16-k_0+h)=g.
```
We will choose a finite-field specialization of $z$ in §6.

Here and below these letters denote branch sets; in particular $J_C$ is the Jacobian of the curve $C_C$. Choose monic squarefree equations for the quadratic covers. Since all degrees are even, $\iota$ identifies $C_C$ with $C_{C'}$ over the field of definition. The third equations from either compositum agree with the stated equations after removing square factors.

## 3. Exactly which two-torsion is glued?

We recall two elementary facts with explicit conventions. Over an algebraically closed field of characteristic different from two, for a finite even branch set $W$ in the affine line put
```math
       V(W)=\{v\in\mathbf F_2^W:\textstyle\sum v_i=0\}/
                                        \langle\mathbf1\rangle .
```
Then $J_W[2]=V(W)$ with the dot product as Weil pairing in additive notation. Indeed, send an even subset to the corresponding sum of ramification points minus half its size times the fibre over infinity. The only relation besides doubling is the full subset: a product of distinct $x-i$ is a square in the quadratic function field only for the empty or full subset, by squaring $a+b y$. The dimensions agree. On two disjoint pairs the pairing is zero by the divisor formula for the Weil pairing. For a fixed pair the disjoint pairs span its orthogonal hyperplane for the dot product. Nondegeneracy then forces exactly the indicated pairing. We use $e_{ij}$ for the vector supported on the pair $i,j$.

Consider three disjoint nonempty sets $X,Y,Z$ with pairwise unions even, and the four-group cover with quotient branch sets $X\cup Y,X\cup Z,Y\cup Z$. The sum of pullbacks is an isogeny
```math
     \Phi:J_{X\cup Y}\times J_{X\cup Z}\times J_{Y\cup Z}\longrightarrow J_D,
             \qquad \Phi^\dagger\Phi=2I ,
```
where the adjoint uses the usual principal polarizations. The diagonal compositions are pullback followed by norm; the cross terms vanish, since the involution fixing one quotient acts by minus one on the other, and a homomorphism of abelian varieties killed by two is zero. The dimensions agree. Thus the kernel lies in the two-torsion and has order $2^{g(D)}$.

Explicitly the kernel is the image of
```math
 \{T\subseteq X\cup Y\cup Z:
    |T\cap X|\equiv|T\cap Y|\equiv|T\cap Z|\pmod2\}
```
by restriction to the three pairwise unions, viewed in their spaces $V$. Each branch point selected appears on two quotients, with equal pullback of the corresponding ramification points. Their sum is the full fibre of the four-group map, giving zero after the infinity corrections. Only the empty and full subsets map to zero since $X,Y,Z$ are nonempty. The image has dimension $|X|+|Y|+|Z|-3=g(D)$, proving equality.

For $D_A$, the three sets $X,Y,Z$ are respectively
```math
       U\cup\{-a_i\},\quad \{a_i\},\quad \{b_i\}\cup E .
```
For $D_B$ the corresponding sets are
```math
       U\cup\{b_i\},\quad\{-b_i\},\quad\{-a_i\}\cup E .
```
Use the bijections given by these displays, fixing $U,E$ and matching equal indices. Their restrictions give symplectic identifications on the three two-torsion spaces carrying one gluing kernel to the other. Under the identity on $S$, the required permutation on that set exchanges $-a_i$ with $b_i$. Under the identification $C'\to C$ by $\iota$, the required permutation exchanges $a_i$ with $b_i$ and negates the points of $E$. In particular the required maps on $J_S[2]$ and $J_C[2]$ are involutions. They are permutations of labels only; we have not assumed automorphisms of these curves.

We will arrange that both involutions lift to symplectic automorphisms commuting with Frobenius on the respective integral 2-adic Tate modules. On $J_A,J_B$ a symplectic lift of the given identification exists by lifting symplectic bases, and automatically respects common scalar Frobenius.

## 4. Joint geometric monodromy from branch-point collisions

We prove that the connected open parameter line above has geometric monodromy open in
```math
                  \operatorname{Sp}(T_2J_S)\times\operatorname{Sp}(T_2J_C).
                                                               \tag{1}
```
These modules refer to a geometric generic fibre. Choose a basis of the Tate twist over the geometric base, so the symplectic pairings have ordinary 2-adic values. We need openness, not the full integral group. The argument uses only the inertia action modulo four and ordinary matrix algebra.

### 4.1. An elementary inertia calculation

In a labelled hyperelliptic family with finite branch coordinates $b_i$, consider a place of the parameter line over the algebraic closure of the constant field where one or more disjoint pairs collide. Assume the differences along these pairs vanish to order one and all other differences are units. Choose an inertia element $\gamma$ that negates a square root of a uniformizer. Write
```math
           N_v(x)=\langle x,v\rangle v,\qquad
           N=\sum_{\{i,j\}\ \mathrm{colliding}} N_{e_{ij}}
                  \quad\text{on }V(W).
```
Then
```math
         \gamma\equiv I\bmod2,\qquad
              \frac{\log(\gamma^2)}4\equiv N\bmod2 .                 \tag{2}
```
In this formula $\gamma$ denotes its action on the Tate module. In particular $\gamma^2\in I+4\operatorname{End}(T_2J_W)$.

Here is a proof including the scalar ambiguity in the first congruence layer. Labels trivialize the two-torsion. Write $A=(\gamma-I)/2\bmod2$. For disjoint pairs $\{i,j\},\{k,l\}$, the Kummer pairing gives
```math
      \langle A e_{ij},e_{kl}\rangle=
        \operatorname{ord}
           \frac{(b_i-b_k)(b_j-b_l)}{(b_i-b_l)(b_j-b_k)}\pmod2.       \tag{3}
```
Indeed, write $P_i$ for a branch point, $D=P_i-P_j,\ E'=P_k-P_l$. With $f=(x-b_k)/(x-b_l)$ one has $\operatorname{div}(f)=2E'$. Over a separable closure choose a degree-zero representative $Q$ of a half of $D$, away from the support of $E'$, and a function $a$ with $\operatorname{div}(a)=2Q-D$. By Weil reciprocity $f(Q)/a(E')$ is a square root of $f(D)$. The quotient of its conjugate by itself is the Weil pairing of $\gamma Q-Q$ with $E'$, up to inversion which is immaterial here. This is the [divisor description of the Weil pairing](https://arxiv.org/pdf/0709.0175#page=10). A unit has an unramified square root, proving (3).

The right side of (3) equals $\langle N e_{ij},e_{kl}\rangle$. Disjoint pairs span $e_{ij}^\perp$, so $A-N$ carries each pair line into itself. Since $e_{ij}+e_{jk}=e_{ik}$, this forces $A-N$ to be a scalar. All branch sets here have more than four elements. Now $N^2=0$ by disjointness, and both scalars in $\mathbf F_2$ equal their own squares. Thus
```math
              (\gamma^2-I)/4\equiv A+A^2=N\pmod2 .
```
Taking the logarithm gives (2). The same element $\gamma$ works in both families at a common place.

### 4.2. Each projection is full at the Lie algebra level

Let $\mathfrak h$ be the $\mathbf Q_2$-span of logarithms of elements of the joint geometric image congruent to $I$ modulo four. It is a Lie algebra: divide the logarithm of the commutator of sufficiently high powers by the product of the exponents and pass to the limit to get the bracket. Logarithms lie in the symplectic Lie algebras since the adjoint of a symplectic matrix is its inverse.

Take either projection $\mathfrak h_i$. Work with the **saturated** lattice
$\mathfrak l_i=\mathfrak h_i\cap\mathfrak{sp}(T_2J_i)$ and its reduction $\overline{\mathfrak l}_i$ in the symplectic Lie algebra modulo two. This saturation is only taken for proving surjectivity over the rational field; it is not an inference about integral monodromy. Define
```math
     E_{v,w}(x)=\langle x,v\rangle w+\langle x,w\rangle v.
```
In characteristic two we have
```math
 [N_v,N_w]=\langle v,w\rangle E_{v,w},
 \qquad N_{v+w}=N_v+N_w+E_{v,w}.
```

In each family take the core of labels consisting of the moving pair and the fixed labels whose negatives do **not** belong to that family. There are at least two such fixed labels, since $n\ge1$. Each edge from a moving label to one of these fixed labels gives $N_{e_{ij}}\in\overline{\mathfrak l}_i$ by a single collision. These edges form a connected graph. Successive edges meeting at a vertex pair to one, so the displayed identities give $N_{e_{ij}}$ for **all** pairs in the core by taking paths. Thus all $E_{v,w}$ for $v,w$ in the span of core pairs occur as well: take the spanning pairs from one fixed vertex, whose pairwise sums are again pairs.

There may also be complete fixed pairs $\alpha,-\alpha$. Denote the moving labels by $z,-z$. The simultaneous collision at $z=\alpha$ gives
```math
             N_x+N_{x'},\qquad x=e_{z,\alpha},\quad
                                              x'=e_{-z,-\alpha}.
```
Let $v=e_{z,j}$ with $j$ a single fixed label of the core. Then $\langle v,x\rangle=1,\ \langle v,x'\rangle=0$, giving $E_{x,v}$ by a bracket. Commuting this with $N_y$ for a core pair $y$ meeting $v$ gives $E_{x,y}$ up to a known core term. Connectivity of the graph on core pairs meeting at one vertex gives every $E_{x,y}$ for $y$ in the core span. The collision at $z=-\alpha$ deals with the other endpoint too. Finally, for two additional links $x,w$, the bracket of $E_{x,v}$ with $E_{w,y}$, where $v,y$ are core pairs with $\langle v,y\rangle=1$, gives $E_{x,w}$ up to known terms. The links and core pairs span the full space. This proves that the reduction contains every alternating tensor $E_{v,w}$.

The diagonal directions require a separate step at two. For any nonzero $v$ choose $a,b\in v^\perp$ with $\langle a,b\rangle=1$, and lift $E_{v,a},E_{v,b}$ to $X,Y\in\mathfrak l_i$. Their bracket vanishes modulo two. Hence $[X,Y]/2$ belongs to $\mathfrak l_i$ by its definition. Modulo two,
```math
       \left\langle \tfrac12[X,Y]z,z\right\rangle
                 =\langle Xz,Yz\rangle=\langle z,v\rangle^2 .
```
Under the symplectic form the Lie algebra identifies with symmetric bilinear forms, and the already obtained $E_{v,w}$ span precisely those with zero diagonal. The last display supplies all diagonals. The reduction is therefore full and both rational projections of $\mathfrak h$ are surjective.

### 4.3. The projections are independent

For clarity, the symplectic Lie algebras over $\mathbf Q_2$ are simple: given a nonzero ideal element $X$, pick $v$ with $\langle Xv,v\rangle\ne0$. Bracketing twice with $N_v$ gives a nonzero multiple of $N_v$. The same procedure gives $N_w$ for each $w$ not orthogonal to $v$, and these span by polynomiality. It follows by taking the kernels of the two projections that $\mathfrak h$ is the full product or the graph of an isomorphism. The latter requires equal dimensions.

Suppose the dimensions agree. Use the two collision points $z=a_1$ and $z=b_1$. In the family $C$ their pair vectors are $e_{z,a_1},e_{z,b_1}$, with pairing one. In the family $S$ the vectors are $e_{-z,-a_1},e_{z,b_1}$, with pairing zero. Take the two simultaneous elements of $\mathfrak h$ given by (2). Thus the trace of the product of their projections is odd for $C$ and even for $S$, since $\operatorname{tr}(N_v N_w)\bmod2=\langle v,w\rangle^2$. An isomorphism of the Lie algebras must preserve the Killing forms, equal to $(d+2)\operatorname{tr}(XY)$ in both projections for a symplectic space of dimension $d$. This identity follows by identifying the adjoint representation with the symmetric square and taking traces on it. The mismatch rules out a graph.

For completeness, rational fullness implies the openness in (1). Choose finitely many logarithms in the definition of $\mathfrak h$ forming a basis. For small 2-adic parameters take the product of the exponentials of those logarithms times the respective parameters, then the logarithm. The derivative at zero is an isomorphism. The 2-adic inverse function theorem gives a neighborhood of zero, and all those products belong to the closed image by continuity from integral powers. Logarithm and exponential are inverse on sufficiently small neighborhoods. This proves (1).

## 5. A centralizer condition that is open, not an equality of Frobenius matrices

Let $T$ be a free symplectic $\mathbf Z_2$-module and let $j$ be a symplectic involution on $T/2T$, permitting the identity. In every neighborhood of $I$ in $\operatorname{Sp}(T)$ there exists a matrix $D_0$ such that **all sufficiently close symplectic similitudes** commute with some integral symplectic lift of $j$. The lift may depend on the similitude. Multiplying $D_0$ by a 2-adic unit scalar gives the analogous assertion around that scalar multiple.

To prove this, put $N=j-I$. It is self-adjoint with square zero, so its image is isotropic and its kernel is the orthogonal complement of its image. In a suitable symplectic basis, on the block spanned by a basis of the image and dual vectors,
```math
             j=\begin{pmatrix} I&\bar H\\0&I\end{pmatrix},
```
with $\bar H$ a symmetric invertible matrix; on the remaining symplectic summand $j=I$. Lift the basis symplectically over $\mathbf Z_2$ and take a symmetric integral invertible lift $H$ of $\bar H$. On the displayed block use
```math
               J=\begin{pmatrix} I&H\\-2H^{-1}&-I\end{pmatrix}.
```
It is symplectic and squares to $-I$. Extend it by the identity on the remaining summand. This is a semisimple lift of $j$.

There exists $Z\in\mathfrak{sp}(T\otimes\mathbf Q_2)$ commuting with $J$ and having pairwise distinct eigenvalues. Over an algebraic closure choose a symplectic eigenbasis for $J$ and use a diagonal Lie algebra element with eigenvalues in opposite pairs and no repetitions. The discriminant polynomial is consequently nonzero on the rational centralizer subspace, so a rational choice exists since $\mathbf Q_2$ is infinite. For sufficiently large $a$, $D_0=\exp(2^a Z)$ is arbitrarily close to $I$ and has simple spectrum. Thus its matrix centralizer over $\mathbf Q_2$ is $\mathbf Q_2[D_0]$, and $J=P(D_0)$ for a polynomial $P$ over $\mathbf Q_2$.

If $D$ is a sufficiently close similitude, $W=P(D)$ is integral invertible, congruent to $J$ modulo two and arbitrarily close to it. Its symplectic adjoint $W^\dagger$ also commutes with $D$, since $D^\dagger$ is a scalar times $D^{-1}$. Hence
```math
                      W(W^\dagger W)^{-1/2}
```
is a symplectic element commuting with $D$ and lifting $j$. Indeed $W^\dagger W$ can be taken congruent to $I$ modulo eight, where the binomial inverse square root converges, is self-adjoint and congruent to $I$ modulo two. This proves the claim. It also explains why prescribing one congruence for Frobenius merely to match the orders of rational point groups would not suffice.

## 6. Specialization and assembly

Choose an initial finite field over which all constants and isomorphisms above are defined, with degree over $\mathbf F_p$ divisible by 32. Let its cardinality be $c^2$. Choose an arithmetic Frobenius lift in the fundamental group of the open parameter line. Its matrix on the joint module is $cD$, with $D$ in the product of the two symplectic groups, since the multiplier is $c^2$. By (1) some power $D^m$ belongs to the geometric image. Pass to the extension of degree $m$. Multiplying the chosen lift to the $m$-th power by a suitable geometric element then gives an arithmetic lift with matrix the scalar $c^m I$ on both modules.

Consequently we can choose another arithmetic lift with matrix $c^m(D_{0,S},D_{0,C})$ for the two near-identity matrices furnished by §5, because the joint geometric image contains a product neighborhood of the identity. On $J_A,J_B$ the action is scalar as before. Take a finite quotient recording sufficiently many 2-adic digits to force the two open centralizer conditions. By [Chebotarev in the finite-quotient form, Illusie, p. 15](https://www.imo.universite-paris-saclay.fr/~luc.illusie/wolfson2.pdf#page=15), applied to the inverse element if using geometric Frobenius, some finite-field point has the desired class for arithmetic Frobenius. The base is a nonempty open of a line over a finite field, hence normal and integral. Conjugacy does not affect the conditions: all branch labels are defined on this line and the arithmetic representation is trivial modulo two. We henceforth use this specialization. Enlarging its finite field further preserves the commuting lifts, since Frobenius is then replaced by a power. Do so if needed to obtain rational points on both four-group covers.

We check that this really gives a polarized **integral** comparison at two. Inside the product of the three rational Tate spaces, write $L$ for the direct sum of their integral lattices. Via $\Phi^{-1}$ the Tate lattice of the four-group Jacobian is exactly the inverse image of the gluing kernel of §3 in
```math
               \tfrac12 L\longrightarrow (\tfrac12 L)/L
                                    \simeq L/2L.
```
Indeed a class represented by $x/2$ maps integrally if and only if its two-torsion image is killed by $\Phi$; containment in $\tfrac12 L$ follows from $\Phi^\dagger\Phi=2I$. The three integral symplectic identifications constructed above preserve this kernel. Thus they induce a Frobenius-equivariant identification of the enlarged lattices. They preserve the polarization, since the pairing on each side pulls back to twice the direct sum pairing. At every odd prime $\ell\ne p$ there is no gluing, and one uses the common factors and any symplectic identification of the two genus-sixteen Tate modules with common scalar Frobenius.

At $p$ the four-group isogeny induces an actual isomorphism on the $p$-divisible groups. Thus the Smith exponents at every Frobenius power agree on the two products, while the difference of two in the simultaneous kernel dimension persists by additivity. This proves the first assertion and equality of all relative point tests. On reduced geometric points the $p$-primary systems agree as well: the two genus-sixteen factors contribute none, by their scalar Frobenius, and the other factors are common. The prime-to-$p$ systems agree by the integral Tate comparison. These identifications respect the action of the full constant-field Galois group.

Finally fix a finite commutative algebra $R$, first local. Its coefficient field splits reduction. The [finite étale tower lemma in the companion, §6](pointwise-k0-and-one-pullback.md) identifies the relative point systems, including restriction, transfer and conjugacy, from the individual abstract relative groups. The preceding geometric-point comparison handles the reduced terms. Together with the chosen rational points splitting degree, this gives the asserted $\lambda$-ring isomorphisms by rank and determinant. The same argument works on all finite étale algebras over this fixed $R$, and products of local factors give the general case.

For a concrete failure of naturality outside those sites, take $k[T]/T^{p^2+1}$ and the substitution $T\mapsto T^{p^2}$. The relative image from $p^2$-torsion to the quotient modulo $p$ acquires the same extra summands from the common Jacobians on both sides, since the four-group isogeny is prime to $p$. Thus the ratio of the two image orders is still $|k|^2$, as in the genus-sixteen example. The pointwise and finite étale conclusions cannot be extended to arbitrary changes of the test ring.
