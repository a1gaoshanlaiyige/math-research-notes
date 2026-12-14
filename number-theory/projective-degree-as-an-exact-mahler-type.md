# Projective degree as an exact Mahler type
## Every real function field, and the arithmetic of saturated interpolation

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　在一条光滑三次曲线上选一个实点，可以让这个点上的**每一个**非恒定有理系数有理函数值都恰好是三次型；在它上面再开一个在函数域中不可约的平方根，得到的就恰好是六次型。这里的“恰好”不仅排除更低的次数，还排除其他一切固定次数给出任意高指数的逼近。三次曲线不需要有有理点。
>
> 一般地，任意有光滑实点的不可约有理系数仿射簇都可以这样做，三换成该簇的射影次数。这个数也出现在另一个问题里：一条代数曲线在极短的取样窗内反复接近整数点，次数达到系数的超越次数时，所有代数函数值的逼近次数便同时有了上界。下面的构造把两件事放在同一列整数上，逐个取到这些上界。

### 1. A field of one type

Use complex numbers with their indicated embeddings. For algebraic b use the height $`H(b)`$ equal to the maximum of 2 and the absolute coefficients of its primitive minimal polynomial over the integers. Take maximum heights and maximum norms for finite vectors. For a vector v with at least one transcendental coordinate and a number field L, write

```math
\mathscr D_L(\mathbf v)=\left\{d\ge1:
 \begin{array}{l}
 \text{there are algebraic vectors b with }[L(\mathbf b):L]=d,\\
 H(\mathbf b)\to\infty,\quad
       -\log\|\mathbf v-\mathbf b\|/\log H(\mathbf b)\to\infty
 \end{array}\right\}.                                                 \tag{1}
```

For a scalar and $`L=\mathbb Q`$, the minimum, if finite, is its Mahler U-type. We specify **all** recurring exact degrees. Write $`\overline E`$ for the elements of $`\mathbb C`$ algebraic over E.

Let V be a positive-dimensional irreducible affine variety over $`\mathbb Q`$, embedded in m-space, with a smooth real point. Write $`s=\dim V`$, and $`\Delta=\deg V`$ for the degree of its projective closure. Geometric irreducibility is not required. For a point a generic over $`\mathbb Q`$ on V (i.e. with no further rational polynomial relations), set

```math
E=\mathbb Q(\mathbf a),\qquad K=E\cap\overline{\mathbb Q},
 \qquad
       \Delta_L=\frac{\Delta}{[K:\mathbb Q]}[LK:L].                 \tag{2}
```

Thus $`\Delta_L`$ is the degree of the L-locus of a, the closure defined by all polynomial relations over L. Indeed K is a number field and $`E/K`$ is regular. The geometric components are indexed by the embeddings of K, are conjugate and have the same degree. Over L the ones belonging to a are indexed by the embeddings of LK over L. Equivalently,

```math
\Delta_L=\Delta\,[L(\mathbf a):E]/[L:\mathbb Q].
```

These facts follow by tensoring E with the algebraic constants: the factors are domains since E is linearly disjoint over K from every finite Galois extension of K, by intersection and separability. Finiteness of the constant field follows by taking a transcendence basis and bounding all its finite constant subdegrees by the degree over the resulting rational function field.

**Theorem 1.** In every relatively open neighborhood of a smooth real point of V there is a Cantor set of real generic points a such that, simultaneously for all number fields L and all finite vectors $`\mathbf v`$ in $`\overline E`$ with at least one transcendental entry,

```math
\boxed{\displaystyle
             \mathscr D_L(\mathbf v)=
               \{\Delta_L\,[L(\mathbf a,\mathbf v):L(\mathbf a)]\}.} \tag{3}
```

For real vectors the same holds if the approximations must be real.

There is an additional integer condition. Permute the m coordinates once so the last s give local parameters at the initial smooth point. For **every** fixed $`\omega>0`$ the Cantor set may be chosen using one common increasing sequence of positive integers $`x_i`$, with

```math
\begin{aligned}
  P_{\mathbf a}(X)&=\sum_{j=1}^m a_j X^j,\\
  y_i-P_{\mathbf a}(x_i)&=(1+o(1)) e^{-\omega x_i},
                         \qquad y_i=y_i(\mathbf a)\in\mathbb Z,\\
  \log x_{i+s}&=\frac{\omega}{m}x_i+x_i^{2/3}+O(1),\qquad
       \log x_{i+1}/\log x_i\longrightarrow\infty .
 \end{aligned}                                                        \tag{4}
```

The coefficient $`\omega/m`$ here is a construction parameter, not a claim of an optimal lower bound for every V.

In particular **every finitely generated field over the rationals of positive transcendence degree admitting a real embedding** can be embedded as follows. In its algebraic closure inside the complex numbers, it consists exactly of its algebraic constants and all the transcendental numbers whose set (1) over the rationals is $`\{\Delta\}`$. Indeed take the rational locus of any finite generating tuple in a real embedding. The tuple is a smooth point since it is generic and the characteristic is zero. At the new embedding all transcendental elements outside the field have minimum type at least $`2\Delta`$, by (3). The choice of generating tuple can change $`\Delta`$. For example, for a geometrically integral plane cubic with a smooth real point use any rational affine chart meeting the smooth real locus. The field and all its algebraic extensions are measured relative to three as in the introduction.

The proof will use the congruence test in [A common set of inputs for exact Mahler types](a-common-set-of-inputs-for-exact-mahler-types.md), Lemma 3, denoted [U]. The additional mechanism is geometric: a generic intersection of linear conditions will have to keep **all** its points distinguishable after evaluating even one nonconstant algebraic function. A fixed finite map to a rational variety would in general have nonconstant functions that identify different sheets.

### 2. What saturation forces

Here is an upper bound explaining (3). Let $`F_{\mathbf a}(X,Y)`$ be an irreducible polynomial over the reals with a fixed normalizing coefficient 1 and other coefficients a. Record distinct monomials; zero coefficients may be included. Suppose
$`F_{\mathbf a}(x,P(x))=0`$ for a real convergent Puiseux germ P at positive infinity. Let V now be the rational locus of a, and keep the notation (2), $`s\ge1`$.

Take infinitely many blocks indexed by i, each consisting of s pairs of positive integers x and rational y, satisfying

```math
\begin{split}
   &X_i=x_{i1}<\cdots<x_{is},\qquad X_i\longrightarrow\infty,\\
   &A_i=\max_{j}\{2,x_{ij},H(y_{ij})\},\qquad \log A_i=o(X_i),\\
   &|y_{ij}-P(x_{ij})|\le e^{-\epsilon X_i},\qquad \epsilon>0 .
 \end{split}                                                         \tag{5}
```

The blocks may overlap. We call this saturation because the number of pairs equals the transcendence degree of the coefficients. For context, in the special case of a common nonzero first exponential term, Theorem 1 of *Transcendence degree and the spacing of marked-length samples* rules out one more such pair. We do not require that term or even nonzero errors for the next result.

**Theorem 2.** In (5), for each L and v as in Theorem 1,

```math
\mathscr D_L(\mathbf v)\ \text{contains a degree at most}\
                    \Delta_L [L(\mathbf a,\mathbf v):L(\mathbf a)]. \tag{6}
```

If additionally $`\log A_{i+1}=O(X_i)`$, the set is nonempty and finite, and **every** degree in it satisfies this bound. If also

```math
\log x_{ij}=o(\log x_{i,j+1})\quad(1\le j<s),                    \tag{7}
```

then

```math
\begin{split}
  \mathscr D_L(\mathbf v)
      &\subseteq\bigcup_{d\in\mathscr D_L(\mathbf a)}
                       d\{1,\ldots,[L(\mathbf a,\mathbf v):L(\mathbf a)]\},\\
  \mathscr D_L(\mathbf v)&=\mathscr D_L(\mathbf a)
                         \qquad(\mathbf v\text{ in }L(\mathbf a)).
 \end{split}                                                         \tag{8}
```

In the first line each recurring d of the coefficients contributes at least one of its indicated multiples. All conclusions remain true with real approximation to real targets.

For example, (8) says that under the extra spacing conditions, taking **any** nonconstant rational expression over L in the coefficients, even a single one of them which is transcendental, preserves every recurring exact relative degree. There need be no algebraic recovery of all the coefficients from this one value at the transcendental point itself.

### 3. A common sequence of exact sections

We prove the interpolation facts, including those needed for the construction. We use the usual affine Bézout inequality in the form that the number of isolated points of a linear section is at most the degree, even with excess components; see [Krick, Pardo and Sombra, §1.2.1](https://mate.dm.uba.ar/~krick/KrPaSo01.pdf#page=13). For linear cuts this also follows by processing one hyperplane at a time on each reduced irreducible component. A contained component retains its degree; for a proper cut the sum of component degrees is at most the old degree, by the hyperplane-section formula with multiplicities.

Use the smooth local chart $`\mathbf a(u)`$ on V around a, with u any subset of s free coordinates, based at $`u_0`$. One can choose a transcendence basis of coordinates and for each remaining one take a polynomial equation over it cleared to rational coefficients, with nonzero partial derivative in that remaining variable. The resulting chart agrees locally with V by smoothness and equality of dimension. Any polynomial over algebraic constants nonzero at a remains nonzero on a sufficiently small chart. Algebraic relations over such constants that hold at a hold on the local component by genericity after adjoining algebraic constants.

The s columns obtained by differentiating $`F_{\mathbf a(u)}(x,P(x))`$ at $`u_0`$ are independent Laurent-Puiseux series. A relation would give a polynomial vanishing on this branch, hence divisible by $`F_{\mathbf a}`$ by irreducibility and primitivity. It has no higher total degree, and the normalizing coefficient is zero. If zero coefficient slots of higher degree were included they are identically zero on V. Thus this polynomial vanishes, impossible for a nonzero tangent direction.

The evaluation determinant on s distinct large integer nodes therefore has absolute value at least $`(\max_j x_{ij})^{-C}`$. Here are details for nodes of arbitrary relative size. With $`t=x^{-1/l}`$ for a common denominator l, extract a common power of t from each row and change columns by a constant matrix to get power series with initial terms $`t^{d_j}`$ of distinct descending nonnegative degrees. Then uniformly on $`t_1>\cdots>t_s>0`$ small,

```math
\det(f_j(t_i))=(1+O(t_1))\det(t_i^{d_j}).          \tag{9}
```

Indeed the alternant for descending distinct exponents $`a_j`$, divided by $`\prod_{i<j}(t_i-t_j)`$, is a Schur polynomial of partition $`a_j-s+j`$. It has nonnegative coefficients, includes the dominant monomial $`\prod t_j^{a_j-s+j}`$, and is at most that monomial times $`(1+a_1)^{s^2}`$ on these ordered arguments, by the tableau formula (the counts in each row determine the tableau). The weight in the first j letters cannot exceed the size of the first j rows, giving the dominance. In the determinant expansion any nonzero term after sorting exponents has $`a_j\ge d_j`$. Terms of total excess b have coefficient sums at most a polynomial in b times $`C^b`$. Relative to the leading alternant they contribute at most another such bound times $`t_1^b`$, proving (9). Each t and each t-difference is bounded below by an inverse power of the largest integer node. This proves the asserted determinant bound.

The s equations $`F_{\mathbf a(u)}(x_{ij},y_{ij})=0`$ at $`u_0`$ have residuals $`O(A_i^C e^{-\epsilon X_i})`$ and the same bound on changes from the preceding derivative matrix. The inverse and second derivatives are bounded by powers of $`A_i`$. Thus by iteration with the inverse at $`u_0`$ we obtain exact section points $`\mathbf a[i]\in V`$ with

```math
\|\mathbf a[i]-\mathbf a\|\le e^{-\epsilon X_i/2},\qquad
       [L(\mathbf a[i]):L]\le\Delta_L,\qquad H(\mathbf a[i])\le A_i^C . \tag{10}
```

Indeed the iteration is contracting on a ball twice the size of the linear step since $`\log A_i=o(X_i)`$; a zero initial step needs no iteration. At this point the system remains nonsingular. It is a section of the L-locus by s rational affine hyperplanes, so all L-conjugates are isolated points in this section, giving the degree bound. For fixed L this holds for all sufficiently large i.

For the height bound take the s linear equations together with the fixed chart equations. They give a square integer system with heights at most a power of $`A_i`$ and fixed degrees. For clarity, for equations $`p_j=0`$ of degree less than D deform to $`p_j+\lambda Z_j^D=0`$ in the coordinate variables Z. Our point continues by nonsingularity. Multiply the monomials with all exponents below D by any one coordinate and reduce via $`Z_j^D=-p_j/\lambda`$ in a fixed order. Total degrees decrease, giving a bounded square matrix with entries integer polynomials in $`1/\lambda`$ of bounded degree and heights at most $`A_i^{O(1)}`$. By evaluation the coordinate is an eigenvalue. The highest nonzero $`1/\lambda`$-coefficient in the characteristic polynomial therefore vanishes on the limiting coordinate. This gives algebraicity and the height bound, since any primitive factor also has polynomially bounded height by the leading coefficient and root bounds.

For any fixed vector v as in the theorem, its branch $`\mathbf v[i]`$ at $`\mathbf a[i]`$ is obtained by ordinary analytic continuation in this chart. One can take a primitive element over $`L(\mathbf a)`$, specialize its separable monic equation near a, and use rational expressions. Every fixed finite set of relations specializes consistently, by genericity at a. The errors in (10) change by a constant factor at most. Heights remain at most a fixed power of $`A_i`$, using the norm bound for inverses and clearing the equations on roots; in particular

```math
[L(\mathbf a[i],\mathbf v[i]):L(\mathbf a[i])]
                                   \le[L(\mathbf a,\mathbf v):L(\mathbf a)] .
                                                                    \tag{11}
```

Real entries specialize to real values by conjugation of the local branches over real constants. The degree bound, finiteness at bounded height and degree, and $`\log A_i=o(X_i)`$ prove (6).

If $`\log A_{i+1}=O(X_i)`$ then for a fixed $`c>0`$ the errors are also $`O(A_{i+1}^{-c})`$. We record explicitly that no extra log separation is needed for the next conclusion:

```math
\mathscr D_L(\mathbf v)
          =\{d:[L(\mathbf v[i]):L]=d\ \text{infinitely often}\}.    \tag{12}
```

Indeed a vector b of bounded degree and height H different from $`\mathbf v[i]`$ is separated from it by at least $`(HA_i)^{-C_0}`$, by taking the norm of a nonzero difference after clearing leading coefficients. For fixed $`D>4(C_0+1)/c`$, take the first i with $`A_{i+1}\ge H^D`$. Then $`A_i<H^D`$, and half the exponential error exponent pays for $`C_0\log H`$ while the other half pays for $`C_0\log A_i=o(X_i)`$, increasing D if necessary. Consequently b is not closer to v than $`\tfrac12 H^{-(D+1)C_0}`$ for large H unless it equals that specialization. This proves (12) for any fixed degree in (1), and the second assertion of Theorem 2. 

### 4. Why no two generic sheets have the same value

We prove a field identity. Regard $`F_{\mathbf a}`$ as a polynomial over $`E=\mathbb Q(\mathbf a)`$; it is absolutely irreducible since a real irreducible polynomial splitting over the complex numbers could have only finitely many real zeros, by intersecting two distinct conjugate factors. Take a finite extension $`E'`$ of E and take s independent generic pairs

```math
\mathbf Z=((X_1,Y_1),\ldots,(X_s,Y_s)),
                  \qquad F_{\mathbf a}(X_j,Y_j)=0
```

over $`E'`$. This means the generic point of the s-fold product of that curve, integral by geometric irreducibility.

**Lemma 3.** The $`2s`$ entries of $`\mathbf Z`$ are algebraically independent over the rationals. One has

```math
[E'(\mathbf Z):\mathbb Q(\mathbf Z)]=\Delta [E':E].
                                                                    \tag{13}
```

Moreover for every $`v\in E'`$ transcendental over the rationals,

```math
\mathbb Q(\mathbf Z,v)= E(v)(\mathbf Z).
                                                                    \tag{14}
```

In particular (14) does not require v to be a primitive element of $`E'/E`$.

*Proof.* Start in the opposite direction, with $`2s`$ independent indeterminates $`\mathbf Z`$ over the rationals. In the projective closure of V, use the s hyperplanes

```math
F_{\mathbf b}(X_j,Y_j)=0,\quad 1\le j\le s
```

in the coefficient point b, using the homogenizing coordinate in the normalizing slot. Their common intersection with this closure is nonempty by dimension. At every such point the polynomial in the two plane variables is nonzero because the monomials in the record are distinct. Thus $`\mathbf Z`$ has transcendence degree at most s over the coordinates of b. This forces b to have transcendence degree at least s over the rationals. In particular there is no point at infinity and every intersection point is generic over $`\mathbb Q`$ on V. There are only finitely many: we can apply the same transcendence degree count to a generic point of any purported positive-dimensional component over $`\overline{\mathbb Q(\mathbf Z)}`$. At each b the pairs are independent generic points of its curve over $`\mathbb Q(\mathbf b)`$.

The intersection is transverse. At a generic b choose a basis of tangent directions over its field. The associated changes of polynomial are independent on the curve by the normalizing coefficient argument of §3. Evaluation at s independent generic points has full rank: over the algebraic closure one can choose one point at a time increasing the rank, since a nonzero function cannot vanish on the entire curve. This proves transversality at all intersection points, as these are smooth points of V. There are exactly $`\Delta`$ of them. For example embed the generic data in the complex numbers and perturb the hyperplanes to general ones. Each simple intersection persists uniquely and none can enter from outside their neighborhoods, by projective compactness.

Thus this construction gives precisely the generic situation of the lemma: sending a to any b identifies the function fields with their generic s-tuples over them. In particular $`\mathbf Z`$ has the claimed independence, and the $`\Delta`$ choices for b are exactly the embeddings of $`E(\mathbf Z)`$ fixing $`\mathbb Q(\mathbf Z)`$. Adjoining $`E'`$ multiplies the degree by $`[E':E]`$ by geometric integrality. This proves (13).

Suppose now two embeddings give b and $`\mathbf b'`$ distinct but assign v the same value. That common transcendental value is algebraic over both coefficient fields; hence the pair $`\mathbf b,\mathbf b'`$ has transcendence degree at most $`2s-1`$ over the rationals. Yet the two plane curves are distinct by normalization and absolutely irreducible. Their intersection is finite, so the $`2s`$ independent entries of $`\mathbf Z`$ are algebraic over the pair. This contradiction shows that fixing v fixes all coefficient coordinates and gives (14) by separability. $`\square`$

We spell out the specialization of these statements. In (14) we can express each coefficient $`a_j`$ as a polynomial in v with coefficients in $`\mathbb Q(\mathbf Z)`$ because the extension is finite. Clear a common nonzero denominator $`D(\mathbf Z)`$. The resulting identities are polynomial identities over $`E(v)`$ on the product of curves: the vanishing polynomials belong to the ideal generated by the s curve equations. Use any such representations, involving only finitely many elements of $`E(v)`$. They specialize on the branches in §3 for all large i. Thus

```math
D((x_{ij},y_{ij})_j)\ne0\quad\Longrightarrow\quad
                    \mathbf a[i]\in\mathbb Q(v[i])^m                \tag{15}
```

when the coefficient record has length m; the pairs are rational. The same argument applies to a cleared monic equation of v over $`\mathbb Q(\mathbf Z)`$. Here and below a branch is fixed by the original element in the chosen embedding of $`\overline E`$; the assertions need not be uniform over infinitely many elements at once.

### 5. Automatic nonvanishing in separated blocks

For every fixed nonzero polynomial D over the rationals the expression

```math
D((X_j,P(X_j))_{j=1}^s)
```

is a nonzero multivariate Laurent-Puiseux series. In fact these pairs are generic on the product of the curves over E since their first coordinates are independent variables. Apply Lemma 3. After extracting powers, the remaining series converges near zero in $`t_j=X_j^{-1/l}`$.

Under (7) the absolute value at the true nodes is bounded below by $`x_{is}^{-C}`$ for some fixed C. To verify this for a nonzero convergent power series, expand in the last t-variable and retain its lowest power with nonzero coefficient series in the other variables. By induction that coefficient has value of modulus at least $`x_{i,s-1}^{-C'}`$; after removing the retained power the tail is $`O(x_{is}^{-1/l})`$, smaller by (7). The one-variable assertion is immediate. Extracted Laurent powers only change the bound by a fixed power. Substitution of the measured y's changes the evaluation by at most $`O(A_i^C e^{-\epsilon X_i})`$, negligible by (5).

Consequently (15) applies for all sufficiently large i to any fixed transcendental entry of v. We have

```math
L(\mathbf v[i])=L(\mathbf a[i],\mathbf v[i]).
```

Now (11) and (12) give (8), including the assertion about each d, by passing to a constant relative-degree subsequence for each recurring d. This proves Theorem 2.

### 6. Arithmetic tests and a sliding system

We construct Theorem 1. Fix a small real chart on V about the given smooth point; reduce its size so all points used lie inside the requested neighborhood. The coefficients of the highest s powers in (4) are the local coordinates u; the remaining coordinates $`c_j(u)`$ are analytic with bounded first derivatives on a slightly smaller closed ball. Denote the polynomial in (4) by $`P_u`$. Its graph equation is $`F_{\mathbf a}=Y-P_u(X)`$ with normalizing coefficient one. Use the abstract field of V for E in the next paragraph.

**Congruences.** Enumerate the monic irreducibles in one variable over $`E`$ whose roots are transcendental over the rationals. For a root v use its monic minimal equation $`f_v`$ over $`\mathbb Q(\mathbf Z)`$ in Lemma 3 with $`E'=E(v)`$. Its degree is exactly $`\Delta[E(v):E]`$. By [U, Lemma 3], we may prescribe the $`2s`$ integer entries of $`\mathbf Z`$ in residue classes modulo some integer so that at **every** such tuple $`f_v`$ specializes with its full degree and remains irreducible. Include all denominators, and avoid the primes of all preceding tests. For clarity, [U] uses Hilbert irreducibility on each irreducible factor encoding a possible proper subset of the roots, then a Chebotarev prime for a derangement on that factor, combining the separate local exclusions. No full cycle in the permutation group is required.

Order each such list of s residue pairs by the index of the sample modulo s. The equations $`f_v`$ are unchanged under any permutation of pairs, by permuting the factors of the product of curves over $`E(v)`$ and using monicity. Equivalently we can always reorder a measured block by its indices modulo s when specializing. For the ith pair use an initial segment of at most i tests with combined modulus $`M_i\le e^i`$, retaining an increasing number tending to infinity by taking the longest such segment (with the empty segment allowed). Thus every sufficiently late consecutive block of s pairs meets any fixed test.

**Sizes.** Choose large increasing positive integers $`x_i`$ in the prescribed classes. Start with $`x_1`$ large and place the first s near the scales $`x_1^{D^{j-1}}`$, $`1\le j\le s`$, for fixed $`D>30`$, allowing at most the modulus in rounding. Thereafter choose $`x_{i+s}`$ within the modulus of

```math
\exp\big((\omega/m)x_i+x_i^{2/3}\big).
```

The advertised spacing follows, with

```math
x_{i+1}\ge x_i^{20},\qquad
       \log x_{i+s-1}=o(x_i^{2/3}),\qquad
       \log x_{i+s}\asymp x_i .                                    \tag{16}
```

Indeed the first generated term dominates every power of the seeds, and each subsequent pair of logarithms has main terms proportional to the older consecutive x's. The power gaps propagate by induction, making the cost $`i+s`$ in the log of the modulus negligible. The middle estimate uses $`\log x_{i+s-1}=O(x_{i-1})`$ after the seeds, and the first generated gap is handled directly. All estimates can be taken uniformly strong by increasing $`x_1`$.

**Local adjustment.** For nodes $`z_1<\cdots<z_s`$ in any such block set $`k=m-s+1`$. Dividing $`P_u(z)`$ by $`z^k`$ gives the polynomial with coefficients u in degrees 0 to $`s-1`$, plus $`\sum_{j<k}c_j(u) z^{j-k}`$ starting at $`j=1`$. Interpolate these s divided values in degrees 0 through $`s-1`$. The resulting vector of coefficients is

```math
u+R(u),\qquad \|DR\|\le C/z_1.             \tag{17}
```

Indeed the coefficient norms of the Lagrange polynomials are uniformly bounded since successive nodes at least double: bound each numerator by $`\prod_{\ell\ne j}(1+z_\ell)`$ and use $`|z_j-z_\ell|\ge\max(z_j,z_\ell)/2`$. For the last basis polynomial the better bound is $`C z_s^{1-s}\prod_{\ell<s} z_\ell`$. To change only the last prescribed **undivided** value by $`\delta`$, the required change in u is therefore at most

```math
C|\delta|\,z_s^{-m}\prod_{\ell<s} z_\ell        \tag{18}
```

as long as the resulting small ball stays in the chart. To see existence, solve (17) by contraction about the current u on twice the ball required by the change of interpolated coefficients. The first s values may all be changed at once by bounded amounts at a cost $`O_s(z_1^{-k})`$ in u.

Choose the first s integers $`y_i`$ in their prescribed residue classes near the current polynomial values at the center of the chart, and change u so that

```math
P_u(x_j)=y_j-e^{-\omega x_j}                 \tag{19}
```

for these s nodes. At a subsequent step retain the last $`s-1`$ equations and choose the next y in its classes, using either of two consecutive allowed integers near the current value. The change $`\delta`$ needed is at most $`3M_{i+s}`$ when introducing node $`i+s`$; the old equation i has just been dropped. Thus (16) and (18) bound the change in parameters by

```math
\exp\{-\omega x_i-m x_i^{2/3}+o(x_i^{2/3})\}.             \tag{20}
```

The same estimates hold for $`s=1`$, with an empty product. All changes are summable, staying strictly interior. Once equation i is dropped, the sum of subsequent errors at $`x_i`$ is at most a fixed multiple of $`x_i^m`$ times the tail starting at (20), which is $`o(e^{-\omega x_i})`$. This proves the approximation in (4).

The limit is on V. The map from the sequences of binary choices to the limits is continuous by uniform summability and injective by (19) with the eventual errors smaller than $`1/3`$ at the first different choice, uniformly by taking the seeds large. Thus we have a Cantor set.

### 7. Taking every upper bound exactly

Use (5) on consecutive blocks of s samples from (4), with $`X_i=x_i`$ and $`\log A_i\asymp\log x_{i+s-1}`$. Then (7) holds, as do $`\log A_i=o(x_i)`$ and $`\log A_{i+1}=O(x_i)`$.

First the limiting a is generic on V. Otherwise its rational locus has dimension $`s'<s`$. Apply §3 using this **smaller** locus, interpolating the last $`s'`$ measurements of each block exactly. The resulting algebraic tuple has degree bounded independently of i and height at most $`A_i^C`$. For $`s'=0`$ just take a itself. For $`s'>0`$ the change from a is $`O(e^{-\omega x_{i+1}/3})`$, since all the measurements used start no earlier than $`x_{i+1}`$. Consequently the residual at the first sample of the block is still
$`(1+o(1))e^{-\omega x_i}`$. This is a nonzero algebraic number of bounded degree and height at most $`A_i^{C'}`$, impossible by the norm bound since $`\log A_i=o(x_i)`$.

Fix any nonconstant v algebraic over E at this limiting point. The test on $`f_v`$ was included: the identification with the abstract field by a allows any chosen root, and all conjugate roots satisfy the same equation. By §4 the specializations $`v[i]`$ at the exact sections (10) satisfy the specialized $`f_v`$ on the measured pairs. Hence

```math
[\mathbb Q(v[i]):\mathbb Q]=\Delta[E(v):E]
                                                 \quad(i\gg1).      \tag{21}
```

In this argument the equations (19) chosen in the construction, containing exponentials, are **not** the exact algebraic sections: those use the integer y's themselves.

For the full assertion take a primitive element $`\delta`$ for L and choose a rational linear combination v of $`\delta`$ and the entries of the given vector $`\mathbf v`$ that generates $`L(\mathbf a,\mathbf v)`$ over E and is transcendental. This avoids finitely many proper rational subspaces, by separating the finitely many embeddings and avoiding algebraic values. Since $`v[i]\in L(\mathbf v[i])`$, (21) gives

```math
[L(\mathbf v[i]):L]
      \ge\Delta[L(\mathbf a,\mathbf v):E]/[L:\mathbb Q]
      =\Delta_L[L(\mathbf a,\mathbf v):L(\mathbf a)] .
```

The reverse inequality holds by (10)–(11). Apply (12) to obtain (3). This proves Theorem 1. $`\square`$

One further consequence illustrates why the embedding of the variety matters. For the given real function field one may replace the original projective closure by its lth Veronese embedding for any positive integer l, using the chart of the lth power of the old homogenizing coordinate. This keeps the field, since the affine coordinates include the old ones. The degree becomes $`l^s\Delta`$, as is seen by replacing n by $`ln`$ in the Hilbert polynomial. Thus the same abstract field admits the property of Theorem 1 at all of those degrees, in general at different real embeddings. No assertion of minimality among projective models is needed.
