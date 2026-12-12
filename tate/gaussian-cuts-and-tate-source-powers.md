# Gaussian cuts and the cost of generating Tate classes
## A sharp counterexample in dimension three and an exact test with one extra symbol

> **导读**　同一个模数上，能生成的关系从 5 个增至 25 个，每一道自然切割却都没变。本文给出最小维普通反例、一个无扩域碰撞的显式例子，以及每次只复制一个符号的精确补救办法。本文为研究稿，未经同行评议。

What survives if a lattice of Frobenius relations is reduced modulo an integer and replaced by the cut ranks of its code tensor? There are two separate losses. The full relation code forgets when a word first becomes available. Even if we keep this filtration, cutting the original coordinates can lose information about how many words have been generated.

We give two examples and a repair.

* Over $\mathbf F_{13}$ two ordinary principally polarized threefolds have identical cut ranks **at every source power, every modulus and every cut**, but their generation thresholds are 2 and 3. This is the smallest possible dimension among ordinary varieties with simple Frobenius spectrum, using the coordinates below. Here we work over the base field; some roots collide on extension.
* Over $\mathbf F_5$ two ordinary principally polarized eightfolds have distinct thresholds 3 and 4, while **every coordinate projection of the full code** has the same size at every modulus and over every finite extension. In these examples no two roots collide under any positive power. The filtration distinguishes them by a single ordinary cut.
* The filtered cut test becomes exact in general with **one extra coordinate at a time**. For transitive labels of defect at most half the dimension, no extra coordinate is needed. The test is finite, and in full rank it computes the missing integral index, not just a lower bound.

The examples are products, not asserted to be simple. The positive result applies in particular to ordinary geometrically simple varieties. We use the Gaussian cut formula of [*Arithmetic Tensor Geometry*, Appendix A](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6481-L6533). The argument below concerns rational Tate **classes**, not a claim that they are algebraic cycles.

### 1. What the operations actually preserve

Let X have dimension g over a finite field of size Q, and take rational $\ell$-adic cohomology, with $\ell$ different from the characteristic. Assume first that all eigenvalues on first cohomology are nonreal and distinct; this assumption is for the field at which the test is made. Choose one $\alpha_i$ of each conjugate pair, $1\le i\le g$. Write

```math
\Gamma=\{z\in\mathbf Z^g:\ \sum z_i\equiv0\bmod2,\
                      \prod_i(\alpha_i/\sqrt Q)^{z_i}=1\},
 \quad L_j=\langle z\in\Gamma:\|z\|_\infty\le j\rangle_{\mathbf Z},
 \quad L_\infty=\Gamma .                                                 \tag{1}
```

The parity condition is automatic in the ordinary case by the valuations over the characteristic prime. One must impose the phase condition **before** taking residues. In particular replacing $\Gamma$ by its saturation W can change the question.

The number $J(X)$ is the least positive integer j for which arithmetic Tate classes on $X,\ldots,X^j$ generate those on all powers under linear combinations, cup products, and pullbacks and pushforwards along homomorphisms defined over the base field. Arbitrary intermediate powers are allowed, but there are no extra correspondences. We recall the [signed-count criterion](quadratic-extension-amplification.md), §1:

```math
J(X)\le j\quad\Longleftrightarrow\quad
                                     L_j=\Gamma .                        \tag{2}
```

Indeed, extend coefficients to a splitting field. The exterior eigenmonomials are graded by the number of occurrences at each $\alpha_i$ minus that at its conjugate. The arithmetic Tate condition on a monomial is exactly (1). Every vector of width at most j can be represented on the j-th power using only its indicated excesses. Pullback preserves the grading because it commutes with Frobenius. Pushforward preserves it as well: the duality pairing pairs z with $-z$ since the top monomial has grade zero, and pushforward is adjoint to pullback. Cups add grades when the product is nonzero. Linear combinations can lose grades but introduce none outside the union. This proves necessity.

For sufficiency, all placements of the wedge factors within their eigenvalue spaces can be used in the linear span of actual pullbacks. In fact [Tate's homomorphism theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1) gives the entire space of equivariant maps on first cohomology after linear extension. The integral homomorphisms are Zariski dense in that space, and exterior pullback is polynomial. Any linear functional vanishing on the span of the actual pullbacks therefore vanishes on the pullback by each such block map. Decompose a target grade as a sum of available grades, negatives included. Place the corresponding factors in disjoint slots on a large power and multiply. For all labels, add balanced pairs from the first power until the two unsigned counts equal those of the target plus the top counts of the same number of extra copies. This is possible because the signed differences already agree. Permute the slots by the preceding argument, then integrate over the extra copies by projection. This realizes the target up to a nonzero scalar. All spans descend by linear algebra, since the finite-dimensional Tate spaces and the allowed operations commute with coefficient extension.

The same test works for repeated nonreal eigenvalues if one keeps **one** coordinate per distinct pair and replaces the width by $\max_i |z_i|/b_i$ for the multiplicities $b_i$. We will not use that convention to remove any coordinates in our examples.

### 2. The Gaussian test and its limitation

Let N be a positive integer, independent of the coefficient prime. For each j use the ambient code

```math
C_{j,N}=\operatorname{image}(L_j\longrightarrow(\mathbf Z/N)^g).
```

In general this is not $L_j/NL_j$. Write $E=\{1,\dots,g\}$ for the coordinate set. For any finite abelian subgroup code C on E form its indicator tensor

```math
T_C=\sum_{c\in C}\bigotimes_{i\in E}e_{c_i}.
```

For a cut $A\mid E\setminus A$, its matrix rank is

```math
r_C(A)=\frac{|\pi_A C|\ |\pi_{E\setminus A} C|}{|C|}.              \tag{3}
```

Indeed the matrix, after dropping unused symbols, is a disjoint union of all-ones rectangles indexed by the quotient of C by the two subcodes supported on opposite sides. This computation works over every field. By the Gaussian cut theorem cited above, for any ordinary spectral system on a whole Euclidean flat, the common spectral value is

```math
H_C(x)=\frac{\sqrt{2\pi}}{2}\,\mathbf E_h
       \int_{\mathbf R}\log_2 r_C(\{i:h\cdot x_i>t\})\,dt,
                         \qquad h\sim N(0,I).
```

In particular placing the two parts at 0 and 1 reads $\log_2 r_C(A)$. Equality at all cuts is equivalent to equality at all placements. We will evaluate only these two-point placements.

The tensor is an encoding of a **subgroup of possible grades**. It is not a cohomology class, nor is the map from classes to such encodings linear. For example on group codes the addition map in each coordinate sends $T_C\otimes T_D$ to $|C\cap D|\,T_{C+D}$, so over characteristic zero the log cut rank is subadditive for this operation. But an individual cup may vanish, and support in a subgroup is weaker than being the uniform sum over the subgroup. Even inclusion is not a monotonicity principle for (3): a diagonal subgroup has higher cut rank than the full product. Section 1, not the tensor addition rule alone, justifies the use of the cumulative groups $C_{j,N}$.

### 3. Two threefolds with the same entire filtered cut profile

Put $\zeta_n=\exp(2\pi i/n)$ and take

```math
\pi_4=3+2i,\qquad \pi_6=3+\zeta_6 .
```

For $n=4,6$ let $X(n)$ be a product of three elliptic curves over $\mathbf F_{13}$ with chosen roots $\pi_n,\zeta_n\pi_n,\zeta_n^2\pi_n$, respectively. Both norms are 13. The traces are $(6,-4,-6)$ and $(7,2,-5)$; they prove distinctness and give ordinary elliptic isogeny classes by [Honda–Tate, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5). Use product principal polarizations. All claims in this section concern the original base field.

The common non-torsion part of the three normalized roots forces $x+y+z=0$; the phase condition is $y+2z=z-x\equiv0\bmod n$. Hence

```math
\Gamma(n)=\mathbf Z(1,-2,1)+\mathbf Z(n/2,0,-n/2),\qquad
  J(X(4))=2,\quad J(X(6))=3.                                           \tag{4}
```

Indeed a difference $z-x\ne0$ costs width at least $n/2$; a nonzero vector with $z=x$ costs at least two.

For $j=1$ both codes are zero. For every $j\ge2$ the first generator of (4) is present, and the middle coordinate is always even. The three singleton projections therefore have sizes

```math
N,\quad N/\gcd(N,2),\quad N .
```

Any two coordinates determine the third, so these are also the three cut ranks. There are no other nontrivial cuts up to complementation. Thus **all** the original cut ranks at every j and N agree, even though (4) gives different answers. In particular for $n=6,N=5$ the generated code grows from 5 words at width 2 to 25 words at width 3 with no change of any cut rank. The expansion of a code need not be visible even when there is no reduction error in its rank.

This dimension is minimal in the stated ordinary simple-spectrum setting. In dimension one the ordinary slope equation leaves no nonzero relation. In dimension two a slope equation with coefficients $\pm1$ makes either coordinate determine the other modulo every N. Hence the nontrivial cut reads the size of the whole code, which detects generation using §5 below.

**Ranks can also move in opposite directions.** Over $\mathbf F_{13}$ use all four roots $i^k\pi_4,\ 0\le k\le3$, and their conjugates on a product of four elliptic curves. Here the equations are sum zero and $\sum k z_k\equiv0\bmod4$. At width one the only nonzero vectors, up to sign, are

```math
u=(1,1,-1,-1),\qquad v=(1,-1,-1,1).
```

At width two add $w=(1,-2,1,0)$. The determinant of the three vectors on their first three coordinates has absolute value 4, the phase index in the sum-zero lattice. Thus $J=2$. Modulo 3 the first code is $\{(a,b,-a,-b)\}$; the second is the full sum-zero code. Across $01\mid23$ the rank goes from 9 to 3, while across $02\mid13$ it goes from 1 to 3. These are changes in the actual source filtration, not only in unrelated abstract codes.

### 4. An eight-dimensional example without collisions

The next example separates all *unfiltered* projection sizes from the answer, even if all field extensions are tested. Its arithmetic data are explicit. Work over $\mathbf F_5$, set $\pi=2+i$, and consider

```math
\begin{aligned}
 f_3(X)&=X^3+X^2+(1-2i)X+5-10i,\\
 f_4(X)&=X^4+X^3+(-3+i)X^2+(4-3i)X+20-15i.
 \end{aligned}                                                         \tag{5}
```

For $X_+$ take the roots $\pi$, the three roots of $f_3$, the four of $f_4$, and all their conjugates. For $X_-$ negate just the cubic roots and their conjugates.

**Verification of the Weil data.** For each $f_b$ with constant C one has

```math
f_b(X)=C\,5^{-b} X^b\bar f_b(5/X),\qquad |C|=5^{b/2}.
```

On $X=\sqrt5\,e^{i\theta}$, remove the factor $5^{b/2}e^{i(b\theta+\arg C)/2}$, leaving a real function. The endpoint terms give $2\cos((b\theta-\arg C)/2)$; the remaining terms are bounded by $2/\sqrt5$ and $2/\sqrt5+\sqrt{10}/5$, respectively, both less than 2. Alternating signs at consecutive extrema give b distinct roots on the circle. At the two primes over 5, the reductions at $i=2$ are $X(X^2+X+2)$, $X(X^3+X^2-X-2)$; at $i=3$ they are $X^2(X+1)$, $X^3(X+1)$. Reciprocity and integrality bound each root valuation between 0 and 1, and the constant valuations are 1 and $b-1$ at the two primes. Thus the positive valuations are all 1.

Over $\mathbf Q(i)$ both polynomials are irreducible: reduce at $41,\ i=9$ to

```math
X^3+X^2-17X-3,\qquad X^4+X^3+6X^2+18X+8.
```

The remainders of $X^{41}$ for the cubic and $X^{41^2}$ for the quartic are $4X^2+11X-16$ and $15X^3+17X^2+13X+4$. In each case subtracting X gives gcd 1 with the respective polynomial, excluding all possible proper factorizations. The conjugate polynomials differ, so each polynomial times its conjugate is irreducible over the rationals. By ordinary Honda–Tate they give simple classes.

Each has a principally polarized representative. This follows for the odd dimensions from [Howe, Theorem (1.2)](https://arxiv.org/pdf/2001.05111#page=2). For the quartic use $f_4(4)=308-11i$ and $f'_4(4)=284+5i$. The simple root 4 modulo 11 lifts to a root $\alpha$ in $\mathbf Q_{11}(i)$. By reciprocity $5/\bar\alpha$ lifts the same residue, so it equals $\alpha$. The root field contains $\mathbf Q(i)$ by the degrees just proved. Its completion at this place is exactly $\mathbf Q_{11}(i)$, with the local involution inducing complex conjugation. Thus a prime of the real subfield is inert and divides $\alpha-\bar\alpha$; apply [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2).

At 41 the Frobenius of the joint splitting field over $\mathbf Q(i)$ acts on the two oriented blocks by a 3-cycle and a 4-cycle. The reductions are individually squarefree and the two polynomials generate an unramified local compositum. By taking powers, the two rotations act independently. A valuation row over 5 has a unique exceptional position in each block. Subtracting all its rotations within either block forces any relation, even one allowing a root of unity on the right, to be constant there. Thus its entries are

```math
(x,y,y,y,z,z,z,z).
```

The normalized products over the three blocks are $a,\ \pm ia,\ -ia^2$, respectively, with $a=\pi/\sqrt5$ of infinite order. Consequently the saturated equation is $x+y+2z=0$. No nonzero member can be supported on just one or two positions. This rules out all collisions of positive powers of distinct roots, including collisions with conjugates, and proves geometric simplicity of each factor and pairwise geometric nonisogeny.

**The cut data.** After extension of degree t put $m=4/\gcd(4,t)$. The two lattices are given by

```math
x=-y-2z,\qquad y\mp z\equiv0\bmod m.                        \tag{6}
```

The even-degree condition holds since $x+3y+4z=2(y+z)$. In the full code modulo N replace m by $h=\gcd(m,N)$: a congruence modulo h lifts to one modulo m by adjusting y by an integral multiple of N and then resetting x. Each code therefore has order $N^2/h$.

Any coordinate projection is determined in size by which blocks it meets. Each single block gives all N symbols: for x use $y=\pm z+hu$ and note that the coefficient of z in x is odd whereas h divides 4. The pairs $x,z$ and $y,z$ both give the entire code size. The pair $x,y$ can have a kernel; it is parametrized by

```math
2z=0\bmod N,\qquad z=0\bmod h ,
```

the same for either sign. These checks prove equality of all unfiltered projection sizes, hence of all cut ranks, at all t and N.

**Different thresholds.** At $t=1$, on $X_+$ put $r=y-z\in4\mathbf Z$. The width is $|r+2z|+|z|$. At width at most two, z must be even and $r=-2z$; at width three the pairs $(r,z)=(4,-2),(0,1)$ give a basis. On $X_-$ put $r=y+z\in4\mathbf Z$; the width is $|r|+|z|$. Thus $J(X_+)=3,\ J(X_-)=4$. In (6) for even t both signs use the latter formula with r a multiple of m, so both thresholds are 2 for $t\equiv2\bmod4$ and 1 for $4\mid t$.

On the other hand the filtered test works immediately here. Separate one y and one z from the other six coordinates. Each side determines a word. For $N=3,\ t=1$, the ranks for $j=1,2,3,4$ are respectively

```math
(1,3,9,9),\qquad (3,3,3,9).
```

The first sequence distinguishes a late first nonzero count from a late last generator in the second. The answer cannot be inferred from the final 9 alone.

### 5. One movable copy gives an exact finite test

Given $A\subset E,\ i\notin A$, put the coordinates in A at 0 and the others at 1. Make a second measurement, retaining all coordinates and adding just one copy of symbol i at 0. It is the same symbol, not an independent variable. Write $H_C(A)$ and $H_C(A;i)$ for the two values. By (3),

```math
\begin{aligned}
 D_C(A;i)&=H_C(A;i)-H_C(A)\\
         &=\log_2\frac{|\pi_{A\cup\{i\}} C|}{|\pi_A C|}
           =\log_2|\{c_i:c\in C,\ c|_A=0\}|.                            \tag{7}
 \end{aligned}
```

The second identity follows by taking a kernel in the projected code. In particular **each difference is nonnegative and monotone under inclusion** of codes. For any ordering of the coordinates, take A to be the predecessors of i and sum (7):

```math
M(C):=\sum_i D_C(A;i)=\log_2|C|.                     \tag{8}
```

The sum is independent of the ordering. Only one additional symbol is present at a time; the measurement can be repeated at different positions. If a signed permutation group acts transitively and preserves C, relabel the coordinates in each experiment so that even the copied coordinate is fixed. This differs from simultaneously copying all coordinates across one cut, which would also give (8) immediately.

In §3 the original cuts alone cannot distinguish the codes. Copying the first symbol onto the side of the second across the cut $2\mid1,3$ makes both sides injective by the sum-zero equation. For $N=5,\ j=2$ the copied ranks are then 25 and 5; both full codes have copied rank 25. This gives the strict lower bound $J(X(6))>2$ and shows that one extra symbol is optimal as a uniform worst-case bound, if the only readouts are cuts of the original coordinates with optional copies.

For a family of input classes one may form the subgroup generated modulo N by the grades in their supports. Pullback and pushforward cannot increase (8), and a cup or linear combination has value at most the sum of the two values, since its subgroup is contained in the subgroup sum. More importantly, all subsequent classes starting in a common subgroup stay there, however often one reuses the inputs. This is why (7)–(8) apply to the unrestricted process, not just to a bounded-depth circuit. We do not claim separate subadditivity for each conditional term in (7).

**Finite decision.** For $d=\operatorname{rank} W>0$, set $n=[W:\Gamma]$. The index is finite by definition of saturation. Then

```math
J(X)>j\quad\Longleftrightarrow\quad
       M(C_{j,N})<M(C_{\infty,N})\ \text{for some prime power }N.         \tag{9}
```

More precisely:

1. If $L_j$ has rank less than d, take a prime not dividing n. Then $\Gamma$ has image of dimension d, since W is saturated, while $L_j$ does not.
2. Otherwise choose d independent available vectors. Take D the absolute value of **any nonzero d-row minor** of the matrix whose columns are these vectors. Cramer's rule gives $D W\subset L_j$; indeed every element of W is a rational combination of the columns and restricting to those rows clears its denominators by D. Thus $\Gamma\cap D\mathbf Z^g\subset L_j$, and

```math
M(C_{\infty,D})-M(C_{j,D})
                              =\log_2[\Gamma:L_j].                     \tag{10}
```

If $D=1$ generation already holds. In the simple-spectrum case one has $D\le(\sqrt d\,j)^d$ by Hadamard. Reduction modulo D splits into prime-power reductions by the Chinese remainder theorem, including for the images of every subgroup: integer multipliers isolate the separate components. Thus a positive gap occurs on at least one prime power.

This proves (9) by (2). For $d=0$ the answer is 1. These are finite certificates, not an assertion that enumerating all small vectors is efficient. One can also work in a chosen basis of the **internal** lattice $\Gamma$ modulo primes rather than using ambient prime powers. For a proper subgroup $L_j$ of $\Gamma$, the nonzero finitely generated quotient has a quotient of prime order. This internal test changes the coordinates and need not agree with ambient reduction modulo the same prime.

### 6. When copying is unnecessary

Suppose a signed permutation group is transitive on the g coordinates and preserves W. This holds for ordinary geometrically simple X by Galois conjugation. For a fixed prime p, let $\mathcal M$ be the vector matroid of the coordinate functions on $W/pW$. This space has dimension d and embeds in $\mathbf F_p^g$ by saturation. The rank of any subset A satisfies

```math
r(A)\ge |A|d/g .                            \tag{11}
```

Indeed average the size of its intersection with a uniformly translated basis. The same argument applies to the dual matroid, of rank $g-d$.

**If $2d\le g$**, the dual rank on every A is at least $|A|/2$. By [Edmonds, Theorem 1](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p67_A1b.pdf#page=3), partition E into two independent sets in the dual. Their complements span the original matroid. Thus both sides of this cut contain a coordinate basis. Its corresponding minor in an integral basis of W is a p-adic unit, so each side is injective on $W/p^aW$ for every $a\ge1$. At this one cut

```math
r_C(A)=|C|
       \quad\text{for every } C\le W\bmod p^a,                         \tag{12}
```

in particular for every $C_{j,p^a}$ and the full code. There is no need for the signed permutation action to stabilize the individual subgroups in (12). The cut may depend on p but not on a or j. Equivalently the maximum over all unaugmented cuts is $|C|$. Thus (9) in this range can be read directly from natural cuts.

**If $2d>g$**, a single cut can still be made injective on both sides by copying exactly $2d-g$ symbols. Apply (11) and Edmonds to the original matroid; partition the coordinates into two independent sets and extend each to a basis. Copy across the cut precisely the added basis elements. The two bases together cover E, so the number copied is $2d-g$. Fewer copies could not give two injective sides on $W/pW$ since each side needs at least d symbols. This last optimality statement concerns a *single cut injective on the entire saturated code*, not the number of measurements in (7).

### 7. What is being measured

The information added by (7) is a conditional projection size. Formula (8) recovers an arithmetic index because the operations in §1 generate precisely a lattice of signed grades. It is not a new height on individual cycle classes. In particular the full cut geometry without the source filtration, and in general even the unaugmented geometry with that filtration, do not determine the threshold. Conversely, one does not need an approximation theorem or a choice of spectral system to implement the test: two-point cuts and finite group arithmetic suffice.
