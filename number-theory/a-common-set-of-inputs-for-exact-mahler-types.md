# A common set of inputs for exact Mahler types
## Every algebraic branch, all finite tuples and simultaneous approximation

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　给一个超越数贴上标号 3，意思是可以用三次代数数以任意高的幂次逼近它。我们可以同时选出无穷多这样的数，让它们的和、积、代数函数值，甚至由这些数生成的整个代数闭包里的超越数，都有预先给出的精确逼近次数。
>
> 一个例子：有一个实 Cantor 集，其中每个数都是三次型。任取两个不同的数，它们的和是九次型，和的平方根是十八次型。这里的“精确”还排除了任意**更高的固定次数**反复给出无限指数的逼近。若把“3”换成同一个三次数域，答案变成三和六；区别在于高精度的逼近是否共用同一个域。

### 1. One choice, all functions

For an algebraic number use the maximum absolute coefficient of its primitive minimal polynomial over the integers as height H. For an algebraic vector take the maximum of 2 and the coordinate heights. Absolute values at the chosen embedding in $`\mathbb C`$ are used, with maximum norm for vectors.

For a complex vector v with at least one transcendental coordinate, and a number field $`L\subset\mathbb C`$, define $`\mathscr D_L(v)`$ to be the set of positive integers d for which there are algebraic vectors b with

```math
[L(\mathbf b):L]=d,\qquad H(\mathbf b)\longrightarrow\infty,\qquad
 \frac{-\log\|\mathbf v-\mathbf b\|}{\log H(\mathbf b)}
                                              \longrightarrow\infty .       \tag{1}
```

For real v all positive results below allow b real. For a single transcendental number and $`L=\mathbb Q`$, the minimum, if finite, is its Mahler U-type. We also check the polynomial formulation below. **Exact degree** in (1) is essential if one wants more than the minimum.

Here is a first version. Write $`\overline{E}`$ for the elements of $`\mathbb C`$ algebraic over E.

**Theorem 1.** There are dense sets $`S_m\subset\mathbb R`$, one for every positive integer m, each containing a Cantor set in every open interval. They are pairwise disjoint and their union S is algebraically independent over $`\mathbb Q`$. For any finite vector $`\mathbf v\in\overline{\mathbb Q(S)}^{\,b}`$ with at least one transcendental entry, let $`U=(u_1,\ldots,u_s)`$ list its support: the smallest subset of S over which v is algebraic, allowing algebraic constants. For $`u_j\in S_{m_j}`$, simultaneously over all number fields L,

```math
\mathscr D_L(\mathbf v)=
                \left\{\left(\prod_{j=1}^s m_j\right)
                   [L(U,\mathbf v):L(U)]\right\}.                 \tag{2}
```

Support exists and is unique. Indeed use a finite set of variables over which the vector is algebraic and take the monic minimal polynomial of each coordinate over the rational function field with constants $`\overline{\mathbb Q}`$. Its coefficients have uniquely determined sets of variables on which they depend, for instance by partial derivatives. Take the union. Enlarging the finite set leaves the minimal polynomials unchanged by pure transcendence, which proves the assertion.

In particular for every nonconstant rational function R with real algebraic coefficients, of minimal coefficient field E (normalize the denominator), and **every** $`u\in S_m`$,

```math
\operatorname{type}(R(u))=m[E:\mathbb Q].
                                                                    \tag{3}
```

Indeed the conjugate rational functions are distinct for distinct embeddings of E; u is transcendental. More generally an algebraic function of degree d over $`\mathbb Q(X)`$, not an algebraic constant, has type md on $`S_m`$, for every branch. This includes all roots of all such minimal polynomials; evaluation at u identifies the rational function fields. For $`m=1`$, every transcendental element algebraic over $`\mathbb Q(S_1)`$ has type precisely its degree over that field. There are no conditions on genus or Galois group in these assertions.

Some context for the quantifiers:

* [Bilu and Marques, *Values of algebraic functions at Liouville numbers*, Theorems 1.2–1.4](https://arxiv.org/pdf/2604.08818) give conclusions for specified classes of functions on **all** inputs in certain classes. The present statement selects the inputs instead. Even the square root need not have type two at an arbitrary positive Liouville number.
* [Marques, *On Mahler U-numbers under rational maps*, Theorem 1.1](https://arxiv.org/pdf/2610.03988) gives the complete range of image types for a **fixed** real algebraic-coefficient rational map of degree d on type m, from $`\lceil m/(d[E:\mathbb Q])\rceil`$ through $`m[E:\mathbb Q]`$. We prescribe the upper end simultaneously in (3), not arbitrary independent choices of types for different functions. For example compositional identities can preclude independent choices. The separation of conjugates followed by Hilbert specialization used there is particularly relevant here.
* See also [Kumar, *Fields of Mahler's U-numbers and Schanuel's conjecture*](https://doi.org/10.1016/j.jnt.2015.02.017) on fields generated using approximation in a fixed number field. Our next statement allows fixed fields, new fields, and mixtures. The approximation step is the gap principle of [Bilu, Marques and Moreira, Theorem 3.1](https://arxiv.org/pdf/2505.20530), for which we include the simultaneous argument. No priority assertion is intended.

### 2. The field version

An option is a pair $`(K,m)`$ with $`K\subset\mathbb R`$ a number field, and m a positive integer. A label is a nonempty **finite set** of options. There are countably many labels.

**Theorem 2.** One can choose disjoint dense sets of real numbers, one for each label, with the same Cantor and independence properties as in Theorem 1. Let S now be their union and define U from v as there. Choose one option $`(K_j,m_j)`$ from the label of each $`u_j`$, independently. Write K for the compositum of the chosen $`K_j`$. Then

```math
\boxed{\displaystyle
   \mathscr D_L(\mathbf v)=
   \left\{ \left(\prod_{j=1}^s m_j\right)[LK:L]\,
                    [LK(U,\mathbf v):LK(U)]:
                        \text{all these choices}\right\}.}          \tag{4}
```

For any bound D on the absolute degree of the approximating vector, all approximations beyond a sufficiently high fixed power of their height, of sufficiently large height, are members of one common sequence of specializations described in the proof. Thresholds can depend on D and v. The same sequence works simultaneously for every finite vector, not a separate choice of inputs for each v.

Theorem 1 is the restriction to singleton labels $`\{(\mathbb Q,m)\}`$. Taking the labels $`\{(\mathbb Q,m):m\in B\}`$ realizes any prescribed nonempty finite set B in (1) for the individual inputs. For a common singleton $`\{(K,1)\}`$ on a set A of inputs, every transcendental $`v\in\overline{K(A)}`$ has type

```math
[K:\mathbb Q]\,[K(A,v):K(A)] .
```

In particular the intersection of this algebraically closed field with $`\mathbb R`$ is real closed, and the types of its transcendental elements are exactly the positive multiples of $`[K:\mathbb Q]`$: take all positive integral roots of a positive input, using Eisenstein at that variable. For different fixed fields the sum of any distinct inputs with singleton options $`(K_j,1)`$ has type the degree of the compositum, not necessarily the product.

We give two specialization lemmas separately to distinguish the algebraic and approximation requirements.

### 3. Forcing irreducibility by finitely many residues

**Lemma 3.** Given a monic irreducible polynomial $`f(T)`$ over $`\mathbb Q(\mathbf X)`$, a finite list of nonzero rational functions in the parameters $`\mathbf X`$ and any forbidden finite set of primes, there are prescribed residue classes for the parameters modulo a squarefree integer M avoiding these primes, such that at **every rational specialization** in the classes, f is defined and irreducible of the same degree and the listed functions are defined and nonzero. Membership requires denominators prime to M.

We use two classical inputs only in their qualitative forms: Hilbert irreducibility over the rationals in several variables, and Chebotarev for finite Galois extensions of the rationals. For statements see [Zywina, §1.1](https://arxiv.org/pdf/1011.6465) and [Das, Kadiri and Ng, (1.1)](https://arxiv.org/pdf/2508.09480). We recall how to pass to residue classes; we do **not** require an irreducible reduction of f at a single prime.

*Proof.* A finite list of nonvanishings and exclusions of poles can be secured by one new prime: take a rational point of the open set and preserve its residues at a large enough prime. Include the discriminant of f. For each size between 1 and $`\deg f-1`$, form all monic products on subsets of that size of the distinct roots of f. Use a rational linear combination of their nonleading coefficients giving different values for different subsets, possible by avoiding finitely many proper linear conditions. The monic polynomial on this list of values has coefficients in $`\mathbb Q(\mathbf X)`$ by symmetry, and has no rational-function root: the transitive Galois action fixes no nonempty proper subset. Thus each monic irreducible factor has degree at least two. Include the denominators of these factorizations among the pole exclusions. Existence of a proper monic factor of specialized f over the rationals would give a rational root of at least one such specialized factor by the same symmetric construction.

For each irreducible factor separately, Hilbert irreducibility supplies a rational point where it stays irreducible and separable with its coefficients defined. A transitive group on at least two roots has an element fixing none: the average number of fixed points is one and the identity fixes more. Apply Chebotarev in the splitting field at this point, avoiding all primes used so far and all bad reductions. At an unramified prime with this Frobenius class the reduced polynomial has no root, since its distinct roots reduce with the indicated permutation. Prescribe the residues of the parameters at that point, choosing the prime also to avoid the point's denominators and all coefficient denominators there. A rational root would be integral at this prime by monicity, impossible after reduction. Combine the conditions by the Chinese remainder theorem. $`\square`$

**Lemma 4.** Let $`\gamma_j`$ be algebraic numbers, $`K'=\mathbb Q(\gamma_1,\ldots,\gamma_s)`$. Let $`F(\mathbf U,T)`$ be monic irreducible over $`K'(\mathbf U)`$, and suppose the list of its coefficients uses **each** $`U_j`$. For independent parameters $`X_j,Y_j`$ put $`U_j=X_j+\gamma_j Y_j`$. Then

```math
\prod_{\sigma:K'\hookrightarrow\overline{\mathbb Q}}
                  F^\sigma(\mathbf X+\boldsymbol\gamma^\sigma
                                           \mathbf Y,T)               \tag{5}
```

is irreducible over $`\mathbb Q(\mathbf X,\mathbf Y)`$, with coordinatewise substitution.

*Proof.* Over the field with constants $`K'`$ the substitution preserves irreducibility by pure transcendence. Factor the original F further over $`\overline{\mathbb Q}(\mathbf U)`$. Every monic irreducible factor there uses every variable. Indeed these factors are conjugate over $`K'`$ by the action on constants, as seen from the invariant product on any orbit.

For two distinct embeddings choose j where the two images of $`\gamma_j`$ differ. Over the field with all other parameter pairs adjoined and algebraically closed constants, the two linear forms in $`X_j,Y_j`$ are independent variables. The monic irreducible factors for the two embeddings remain irreducible after adjoining the remaining independent variables. None can coincide: the rational function fields in the two forms intersect in the field omitting that pair, whereas some coefficient of each factor uses its own form. The conjugate polynomials are therefore pairwise coprime. A rational factorization of (5) puts the entire identity-embedding polynomial in one of the factors by its irreducibility over $`K'(\mathbf X,\mathbf Y)`$. Then this same factor contains every conjugate and hence their product. $`\square`$

The following elementary choice of fields will be useful. Given finitely many options, one per index j, and a finite normal number field E containing all the $`K_j`$, one can choose positive real radicals

```math
\delta_j=p_j^{1/m_j},\qquad
             [E(\delta_1,\ldots,\delta_s):E]=\prod_j m_j .          \tag{6}
```

Inductively use a rational prime unramified in the preceding compositum. Then $`T^{m_j}-p_j`$ is Eisenstein at a prime above it. We may omit adjoining a radical for $`m_j=1`$. The same full degree holds after restriction to **any subset** of indices with any intermediate base field between the rationals and E, since the corresponding monomials are linearly independent even over E. For a subset with compositum K of its fixed fields, put $`K'=K(\delta_j:j\text{ in subset})`$. Then $`K'\cap E=K`$, by the same monomial basis.

In particular a finite list of irreducible polynomials over $`K(\mathbf U)`$ stays irreducible over $`K'(\mathbf U)`$ if E is first chosen to contain the constants of their monic factorizations over $`\overline{\mathbb Q}(\mathbf U)`$. A monic factor over $`K'(\mathbf U)`$ would already have its coefficients in the intersection with $`E(\mathbf U)`$, namely $`K(\mathbf U)`$; use normalized reduced fractions. All these choices are finite and may be made for many subsets simultaneously.

### 4. A common sequence of specializations

Enumerate all pairs of a label and a bounded nonempty open interval with rational endpoints. For each pair we construct a binary tree whose limit set lies in the interval. At round n retain the first n trees, at depth n (or depth $`n-j+1`$ for tree j). Within the round keep the nodes fixed as names, but visit **every assignment of one of its options to each current node**, in a finite list. Number all visits by a single increasing integer i. The key point is that distinct branches, even from the same tree, eventually have distinct nodes. Thus any assignment to any fixed finite list of distinct branches recurs infinitely often.

Here and in the construction use a formal list of variables for a tuple, distinguishing them from their eventual values. We enumerate the following countable tests on ordered tuples:

1. Nonvanishing of a nonzero rational-coefficient polynomial in the tuple.
2. For each ordered list of options with fixed compositum K, and each monic irreducible $`F(\mathbf U,T)`$ over $`K(\mathbf U)`$ using every variable, a test requiring (5) at the visit to be defined and irreducible over the rationals, with degree

```math
[K:\mathbb Q]\left(\prod_j m_j\right)\deg_T F.      \tag{7}
```

At visit i perform the first i tests on **all** ordered tuples of distinct current nodes for which they apply. For this finite task first choose E as after (6), large enough for all nodes and tests, and choose the radicals for the full node set. For each node j choose a real primitive generator $`\gamma_j`$ of $`K_j(\delta_j)`$, using 0 for the rational field if desired. On every tested tuple their joint field is exactly $`K'`$ for that tuple. By (6) and Lemma 4 each proposed norm in the second test is generically irreducible of degree (7). The first tests are generically nonzero after substitution. Apply Lemma 3 to all tests, choosing disjoint prime sets; nonzero conditions with algebraic coefficients can be imposed via their norms. Include the denominators of the original coefficients at every substitution. This leaves just residue classes of every $`X_j,Y_j`$ modulo a common integer $`M_i`$, using arbitrary residues when unconstrained.

Choose a positive integer $`A_i\equiv1\bmod M_i`$, as large as needed, with

```math
A_i>A_{i-1}^{\,i+1},\qquad A_0=2 .                 \tag{8}
```

We use $`X_j,Y_j`$ with denominator $`A_i`$. Given a real target for $`X_j+\gamma_jY_j`$, take a numerator of $`Y_j`$ of magnitude at most $`M_i`$ in its class, then choose the numerator of $`X_j`$ in its class nearest to the adjusted target times $`A_i`$. Thus the visit value differs from its target by at most $`M_i/A_i`$. We may require this less than $`A_i^{-1/2}`$, and, for **all** nodes, that each numerator be at most $`A_i^2`$ in absolute value and the height of every $`\gamma_j`$ be at most $`A_i`$: the finite field choices and moduli are made first.

Use the previous visit value as target, with the following exceptions at the first visit of each round. Start the new tree at the midpoint of its assigned interval; for each binary split take the two targets at displacements $`\pm 2 A_i^{-1/3}`$ from the parent (also at the new midpoint). Increase $`A_i`$ so the later total motions cannot destroy these separations or leave the assigned interval. Explicitly one can require $`A_i^{-1/3}<A_{i-1}^{-1/3}/100`$, and for new trees less than a hundredth of the interval length. Then the tail after visit i has size at most $`4 A_{i+1}^{-1/3}`$. Each tree gives a continuous injection from the binary Cantor space and hence a Cantor set.

For a branch u let $`u[i]`$ denote its visit value, arbitrarily set to zero before the tree starts. For each fixed finite tuple of distinct branches, even in different trees, we have eventually

```math
\|\mathbf U-\mathbf U[i]\|\le4 A_{i+1}^{-1/3},\qquad
       H(\mathbf U[i])\le A_i^{C},\qquad
       [\mathbb Q(\mathbf U[i]):\mathbb Q]\le C .                   \tag{9}
```

Here and below C may depend on the fixed tuple. The last bound uses finiteness of each label; the middle follows from the height and numerator bounds. For clarity, in bounded degree, numbers of height at most $`A^C`$ have all conjugates of size at most $`A^{C'}`$ and become integral after multiplication by a positive integer at most $`A^C`$, by the root bound and leading coefficient. Conversely such bounds on denominators and conjugates bound the height by another power. Fixed rational operations with nonzero denominators preserve these bounds by taking norms, and a nonzero result has magnitude at least an inverse power.

Consequently every first test persists at the limit: its value at visit i is eventually nonzero, hence at least $`A_i^{-C'}`$ in absolute value, whereas the discrepancy is $`O(A_{i+1}^{-1/3})`$. This proves algebraic independence, in particular disjointness between trees. Group the Cantor sets by their labels. Tests of the second kind hold for each fixed tuple and fixed applicable polynomial on all sufficiently late visits having the specified options.

### 5. Specializing the algebraic closure

Write $`\mathcal E=\overline{\mathbb Q(S)}`$. The sequence on S canonically gives eventual values $`v[i]`$ for every $`v\in\mathcal E`$: on algebraic constants use the constant sequence. Otherwise continue the root v of its minimal polynomial in its support variables to a local analytic branch and use its value at the visit tuple. This is possible since the discriminant and denominators are nonzero at algebraically independent inputs. Use arbitrary values before the definition applies. In particular the construction preserves reality, by conjugation.

Every polynomial identity over algebraic constants between finitely many elements is respected at all sufficiently late visits. Indeed work in the union of the supports. A nonzero algebraic analytic germ over the rational function field in these variables cannot vanish at this tuple: clearing the denominators of its minimal equation, its constant coefficient is a nonzero polynomial over algebraic constants. Hence an identity at the tuple holds on the local branches. Nonidentities persist by continuity. These are eventual assertions for each finite list, **not** field homomorphisms into $`\overline{\mathbb Q}`$ at a fixed visit.

Consider a fixed vector v and base L as in Theorem 2, and restrict for now to visits with given options on its support. We prove

```math
\begin{split}
 [L(\mathbf v[i]):L]
      &=\left(\prod_jm_j\right)[LK:L]\,[LK(U,\mathbf v):LK(U)],\\
 \|\mathbf v-\mathbf v[i]\|&\le C A_{i+1}^{-1/3},\qquad
                       H(\mathbf v[i])\le A_i^C                       \tag{10}
 \end{split}
```

for all sufficiently late such visits.

Take a primitive generator of L and adjoin it as one more entry of v, giving a vector w. Over $`K(U)`$ a **rational** linear combination z of the entries of w can be chosen primitive for $`K(U,\mathbf w)`$. Indeed separate the finitely many embeddings by avoiding finitely many linear conditions. Choose z also of full support U. For each variable the combinations algebraic over the remaining variables with algebraic constants form a proper rational subspace of the coefficient space: at least one entry requires that variable. A finite union of proper subspaces does not exhaust rational space. In particular the monic minimal equation F of z over $`K(U)`$ uses all its inputs. Its degree is

```math
[LK:K]\,[LK(U,\mathbf v):LK(U)] .
```

Here pure transcendence preserves the degree of the constant extension.

By the second test, $`z[i]`$ is a root of an irreducible rational polynomial of degree (7), because the identity-embedding factor vanishes by the eventual identity property. In particular

```math
[\mathbb Q(z[i]):\mathbb Q]
        =[K':\mathbb Q]\deg_T F,\qquad
         K'=K(\delta_1,\ldots,\delta_s)
```

at this visit. But $`\mathbf U[i]`$ already lies in $`K'`$, so $`z[i]`$ has degree at most $`\deg_T F`$ over $`K'`$. Thus $`\mathbb Q(z[i])`$ contains $`K'`$. Each entry of w is a rational expression in z over $`K(U)`$; all of these expressions are valid at the visits. It follows that

```math
L(\mathbf v[i])=\mathbb Q(\mathbf w[i])=\mathbb Q(z[i]).
```

Division by $`[L:\mathbb Q]`$ gives the first line of (10). The error is the local analytic bound from (9). The height bound follows either from the same rational expressions or from each entry's fixed algebraic equation: its monic coefficients have bounded degree and denominators and conjugates of polynomial size in $`A_i`$. Clearing by a common integer gives the same bounds, with a new power, on the roots. This proves (10), and the bounds are uniform over the finitely many assignments on U.

Two aspects of this reasoning will be useful elsewhere. First, for a **fixed** tuple with all variables in one field K at each visit, the same argument needs only the polynomial nonvanishings and the specialized degree statement (7) with all $`m_j=1`$, not a particular parametrization of the approximating tuple. Second, (8)–(9) are needed only in the form

```math
\log A_{i+1}/\log A_i\longrightarrow\infty,\qquad
        \|\mathbf U-\mathbf U[i]\|\le C A_{i+1}^{-a},
                              \quad a>0,                            \tag{11}
```

with the same bounded-degree and height requirements. In this case use a in place of $`1/3`$ throughout.

### 6. Excluding all other degrees

Every assignment in (4) occurs infinitely often on the support. On these visits the heights of the vector in (10) tend to infinity because a coordinate is transcendental, and the degrees are bounded. Hence (8) and (10) give the inclusion of the displayed degrees in $`\mathscr D_L`$.

We give the converse in the setting (11). Fix D and take any algebraic vector b with $`[\mathbb Q(\mathbf b):\mathbb Q]\le D`$, of height H sufficiently large. If $`\mathbf b\ne\mathbf v[i]`$, then

```math
\|\mathbf b-\mathbf v[i]\|
                                 \ge (H A_i)^{-C_0}                   \tag{12}
```

for all sufficiently late i with that inequality of vectors. This is the norm estimate of §4 on a nonzero coordinate difference, with $`C_0`$ fixed independently of i and H. Choose a constant $`B>4(C_0+1)/a`$ and take the **first** i with $`A_{i+1}\ge H^B`$. Then $`A_i<H^B`$ and i tends to infinity. By (11), $`C A_{i+1}^{-a}`$ is smaller than half the right side of (12): both $`C_0\log H`$ and $`C_0\log A_i`$ are eventually at most $`(a/4)\log A_{i+1}`$. Thus unless $`\mathbf b=\mathbf v[i]`$,

```math
\|\mathbf b-\mathbf v\|
                       \ge \tfrac12 H^{-(B+1)C_0} .
```

This proves the common-sequence assertion. Apply it with $`D=d[L:\mathbb Q]`$ to any d in (1) to conclude (4). $`\square`$

For completeness let v be scalar transcendental and let d be the least degree in (4) over the rationals. The integer polynomial exponent at degree d is infinite: along visits of this degree take the primitive minimal polynomial of $`v[i]`$ and use the derivative bound on a bounded disk containing v and $`v[i]`$. Its value at v is nonzero and $`O(H(v[i])\,|v-v[i]|)`$, hence smaller than every fixed negative power of its height eventually. Conversely if integer polynomials of degree at most $`d-1`$ had infinite exponent at v, one could choose a root within $`|P(v)|^{1/\deg P}`$ of v by factorization. Its height is at most a fixed power of $`H(P)`$: the primitive factor's leading coefficient divides the given leading coefficient and all roots satisfy the elementary root bound. This contradicts (4). In fact the same argument on **irreducible** polynomials of any fixed degree shows that their degrees giving infinite exponent are precisely the set (4) over the rationals.

In particular the phenomenon is not just exclusion of lower degree. For the two different inputs of type three in the opening example (the set $`S_3`$ of Theorem 1), no sequence of algebraic numbers of any fixed degree other than nine can approximate their sum with exponents tending to infinity. For their square root of the sum, irreducibility follows from the simple divisor $`X+Y=0`$, giving eighteen. The change to three and six for one fixed cubic field follows from (4), with exactly the same two-variable divisor.
