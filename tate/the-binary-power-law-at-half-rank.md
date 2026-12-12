# The binary power law at half rank
## Equal ordinary tensor spectra with polynomially different source powers

> **导读**　相同的全部未过滤码谱点，能掩盖多大的源幂成本差？在二进 Walsh 格中，差距的幂指数恰为 ½log₂(5/4)。一种构造把整数奇偶障碍铺在整层频率上；反向上界来自三角格上的逐步取整。两边对数因子尚未吻合。本文为研究稿，未经同行评议。

Two questions about the same integer lattice have very different answers. How soon do short relations span its rational vector space? How soon do they generate the lattice over the integers? In the examples below the first answer is one on both sides. For the second, one answer is still one, but the other grows as a power of the dimension. The two sides have the same rank and agree on all ordinary tensor spectral points of the unfiltered relation codes.

### 1. Statement and scope

Write $g=2^m$. For $U\subset(\mathbf F_2^m)^\vee$ let

```math
\Lambda_U=\mathbf Z^{\mathbf F_2^m}\cap
     \operatorname{span}_{\mathbf Q}\{\chi:\chi\in U\},
 \qquad
 J(L)=\min\{j\ge1:\langle L\cap[-j,j]^g\rangle_{\mathbf Z}=L\}.
```

We call these saturated character lattices **Walsh lattices**; the characters take values in $\{1,-1\}$. Coordinate permutations and sign changes do not affect J. Put

```math
\alpha=\tfrac12\log_2(5/4)=0.160964\ldots .
```

**Theorem.** For every Walsh lattice, with no rank assumption,

```math
J(\Lambda_U)\le 2\sqrt{2\log(4g)}\,g^\alpha .
 \tag{1}
```

Here and below an unmarked logarithm is natural. Conversely, fix any prime p. For every sufficiently large m there are two ordinary geometrically simple principally polarized abelian varieties of dimension $g=2^m$ over a common finite field of characteristic p with the following properties.

1. Every positive power of either Frobenius element generates the same CM field K. The two varieties remain nonisogenous over every finite extension.
2. In a common labelling their signed relation lattices are complementary Walsh lattices $\Lambda_U,\Lambda_{U^c}$ of rank $g/2$ each. They do not change under any finite extension. Both have $g/2$ independent relations of width one.
3. At every modulus $N\ge2$ all labelled cut ranks of their unfiltered code tensors agree. So do all ordinary tensor spectral points over every characteristic-zero coefficient field.
4. For $n=m-5$ and $k=\lfloor n/5\rfloor$ the two source thresholds over every extension of degree t satisfy

```math
J'_t=1,\qquad
         J_t\ \ge\ 2^{-k-1}\sqrt{\binom n{k-1}}
                \ \gg\ \frac{g^\alpha}{(\log g)^{1/4}} .
 \tag{2}
```

Thus if one takes the largest ratio of the larger to the smaller threshold in such complementary half-rank Walsh pairs, its logarithm divided by $\log g$ tends to $\alpha$. This holds both abstractly and if one requires properties 1–3 in each fixed characteristic. The two estimates do **not** match the logarithmic factors. Nor is (1) an upper bound for arbitrary Frobenius relation lattices. A Walsh lattice here refers to its coordinate description, not to the whole Galois group being elementary abelian.

**What is compared.** Write Q for the cardinality of the ground field, which need not be fixed as g grows. Choose one root $\beta_i$ in each pair of reciprocal Frobenius roots of product Q. For integral $t\ge1$ we use

```math
\Gamma_t=\left\{a\in\mathbf Z^g:
            \prod_i(\beta_i/\sqrt Q)^{t a_i}=1\right\},
       \qquad J_t=J(\Gamma_t).
```

By [the signed-count criterion](quadratic-extension-amplification.md), §1, this is the least **source self-product power** bound for generating rational Tate classes by linear combinations, cups and homomorphism pullbacks and pushforwards over the indicated field, with unrestricted intermediate powers. It is not the extension degree t. No algebraicity assertion is made. The code tensor is the zero-one indicator of the image of the entire lattice in $(\mathbf Z/N)^g$, one leg per coordinate. It is not a source-filtered tensor or an extra choice of local metrics on cohomology.

The [earlier half-rank construction](half-rank-unbounded-thresholds-on-one-cm-field.md) obtained an unbounded gap by a lattice of odd quarters. We replace that single obstruction by many simultaneous small Fourier coefficients. A bounded number of extra binary coordinates suffices to realize the two resulting spaces by genuine conjugate sign tables.

### 2. A triangular rounding bound for every spectrum

Index the characters by subsets of $[m]$, with $\chi_S(x)=(-1)^{\sum_{i\in S}x_i}$. Work in coefficient space, in which a vector c is evaluated as $\sum_{S\in U}c_S\chi_S$. The coefficient lattice for $\Lambda_U$ is the dual of the row lattice

```math
M=\sum_x\mathbf Z(\chi_S(x))_{S\in U}
                     \ \subset\ \mathbf Z^{U}.
```

Orthogonality gives $g\mathbf Z^U\subset M$. Inclusion-exclusion applied to the rows gives precisely the generators

```math
2^{|I|}\big(\mathbf1_{I\subseteq S}\big)_{S\in U},
                       \qquad I\subseteq[m].
 \tag{3}
```

Indeed the evaluation row at the indicator of B is the sum of these vectors over $I\subseteq B$ with signs $(-1)^{|I|}$, and Boolean inversion gives the reverse inclusion.

Write $h=|U|$. Order the h columns adaptively and construct a triangular basis $v_1,\ldots,v_h$ of M. At step j restrict to the sublattice zero in the already chosen columns. Among its remaining entries choose a column with minimum 2-adic valuation $e_j$. The projected ideal in this column contains g, so it is exactly $2^{e_j}\mathbf Z$. Choose a row with this positive pivot, then pass to the kernel of that coordinate. This constructs a basis by integer division at each pivot. All entries of $v_j$ are divisible by $2^{e_j}$, and $0\le e_j\le m$.

For $0\le i\le m$, the rows $2^{i-e_j}v_j$ with $e_j\le i$ give independent elements of order two in the image of M modulo $2^{i+1}$: divide by $2^i$ and use their triangular pivots modulo two. But (3) shows that the image is generated by at most $\sum_{u\le i}\binom m u$ elements. By cyclic decomposition of a finite abelian 2-group, the dimension of its subgroup killed by two is at most the number of generators. Consequently

```math
\#\{j:e_j\le i\}\le\sum_{u=0}^i\binom m u,\qquad
             \sum_{j=1}^h4^{-e_j}\le\sum_{u=0}^m\binom m u4^{-u}
                      =(5/4)^m=g^{2\alpha}.
 \tag{4}
```

For the second inequality sort the two lists of exponents; each pivot exponent dominates the corresponding exponent on the right.

Given any real coefficient vector b, choose $c\in M^*$ backwards from column h to column one. Once later coordinates are fixed, the condition $v_j\cdot c\in\mathbf Z$ allows exactly a translate of $2^{-e_j}\mathbf Z$ for $c_j$. Round $b_j$ to its two bracketing grid points with probabilities making the conditional mean $b_j$. The error has absolute value at most $2^{-e_j}$. For each fixed x, the resulting error in evaluation is a sum of conditionally centered terms with these bounds. For a centered variable bounded in absolute value by a, convexity bounds its exponential moment at u by $\cosh(ua)\le\exp(u^2a^2/2)$; apply this conditionally and iterate. By (4) the two-sided tail at R is at most $2\exp(-R^2/(2g^{2\alpha}))$. A union bound over g positions gives covering radius in evaluation maximum norm at most

```math
R=g^\alpha\sqrt{2\log(4g)} .
```

Subdivide the segment from zero to any lattice vector into pieces of maximum norm at most $\varepsilon$, rounding each intermediate point and retaining the endpoints. Successive differences have width at most $2R+\varepsilon$. Widths are integral, so taking $\varepsilon$ sufficiently small proves (1). The zero lattice causes no exception.

### 3. One top coefficient forces an entire layer

From here use the n and k of (2), with n large. Identify $X=\mathbf F_2^n$ with the Boolean cube and $X^\vee$ with the subsets of $[n]$. Addition of frequency sets means symmetric difference. Define

```math
A=\{S:|S|<k\}\cup\{[n]\}.
```

Write $x_I=\prod_{i\in I}x_i$ with entries $x_i\in\{0,1\}$. A multilinear polynomial on this cube is integer-valued exactly when all its monomial coefficients are integers, by Boolean inversion. Expand $\chi_S=\prod_{i\in S}(1-2x_i)$.

If $f=\sum_{S\in A}c_S\chi_S$ lies in $\Lambda_A$, the degree k terms show that $2^k c_{[n]}$ is integral. This functional maps onto $\mathbf Z$, since

```math
2^{-k}\left(\chi_{[n]}-
                    \sum_{|I|<k}(-2)^{|I|}x_I\right)
```

is integral and has value one under the functional. When it has odd value on f, each coefficient of degree $k-1$ gives

```math
2^{k-1}(c_S+c_{[n]})\in\mathbf Z,\qquad
                   |c_S|\ge 2^{-k}\quad (|S|=k-1).
```

Normalized Parseval now forces $\|f\|_\infty\ge2^{-k}\sqrt{\binom n{k-1}}$. Any integral generating set must contain such an f. To estimate the bound, $\binom n{k-1}4^{-(k-1)}(5/4)^{-n}$ is the mass of a binomial random variable with parameters $n,1/5$ at $k-1$, of order $n^{-1/2}$ by Stirling's formula.

In contrast $\Lambda_{A^c}$ is generated in width one. Multiplication by $\chi_{[n]}$ translates its frequencies to $1\le|S|\le n-k$. These are the polynomials of degree at most $n-k$ with zero mean. For integral monomial coefficients the mean condition is

```math
\sum_I a_I 2^{-|I|}=0 .
```

Differences of monomials of equal degree have width one and reduce the problem to the nested monomials $x_{[j]}$. At the highest degree $j>0$ left, the coefficient is even by the mean condition. Eliminate it using $2x_{[j]}-x_{[j-1]}$, of width one and zero mean. The final constant vanishes.

We also use that a downward closed family of frequencies has an integral basis of monomials on that family, again by expansion and inversion. Both that family and its complement give width-one generation: translating the complement by $[n]$ makes it downward closed. Any frequency translation just multiplies evaluations by coordinate signs.

### 4. Stitching to exactly half rank

Partition $[n]$ into three blocks $I_1,I_2,I_3$ of sizes $k,k,n-2k$. Set

```math
\begin{aligned}
 w&=I_1\cup I_2,\quad
 \mathcal I=\{S:|S|<k\}\cup\{I_1\},\\
 D&=w+\mathcal I,\quad B=D^c .
 \end{aligned}
```

Here $\mathcal I$ is downward closed; $D$ and B therefore both have width-one generation. The translate by w of the low part has weights between $k+1$ and $3k-1<n$, while $w+I_1=I_2$. Hence D is disjoint from A and $|D|=|A|$.

On $Y=X\times\mathbf F_2$ take the two frequency families

```math
U_0=(A\times\{0\})\cup(B\times\{1\}),\qquad
       U_0^c=(A^c\times\{0\})\cup(D\times\{1\}).
 \tag{5}
```

Both occupy exactly half the frequencies. In terms of the two integer slices $(f_0,f_1)$ of a function on Y, we have

```math
\begin{aligned}
 (f_0,f_1)\in\Lambda_{U_0}
  &\iff f_i\in\Lambda_B,\quad f_0+f_1\in\Lambda_A,\\
 (f_0,f_1)\in\Lambda_{U_0^c}
  &\iff f_i\in\Lambda_{A^c},\quad f_0-f_1\in\Lambda_D .
 \end{aligned}                                                        \tag{6}
```

Indeed the sum and difference test the two rational Fourier spaces, and $A\subset B,\ D\subset A^c$; the slices are already integral. No half-sum is asserted integral. In the first line the sum is onto by $f\mapsto(f,0)$ and increases width by at most a factor of two. This proves the bound in (2). In the second line the difference has the same section, and its kernel consists of $(f,f)$ for $f\in\Lambda_{A^c}$. Thus the second line gives width-one generation **over the integers**.

Both frequency families affinely span $Y^\vee$: each has one layer of size strictly larger than half of $|X|$, and a nonempty opposite layer. This will separate the two orientations of every coordinate in the arithmetic realization.

### 5. Realizing both frequency families using four extra bits

A general Fourier space need not be the translate span of a sign table for the translation group alone. We enlarge the group by permutations within each block:

```math
P=S_k\times S_k\times S_{n-2k}.
```

It suffices to meet each intended orbit, rather than every individual frequency. The P-orbits in $X^\vee$ are indexed by triples $s_j=|S\cap I_j|$, $1\le j\le3$.

Let $Z=\mathbf F_2^4$ and $\Omega=Y\times Z$, so $|\Omega|=g$. We build two functions on $\Omega$ with values $\pm1$ whose rational orbit spans under translations and P have respective frequencies

```math
U=U_0\times Z^\vee,\qquad
              U^c=U_0^c\times Z^\vee.                                  \tag{7}
```

The integer lattices for (7) consist of sixteen independent slices of those in (5). Indeed all frequencies on Z are allowed in each case. Hence (6) and (2) are unchanged.

**A four-function cover.** The basic region in $X^\vee$ will have one of three forms:

```math
\begin{array}{ll}
 \mathcal R_1:& |S|\le k-1,\\
 \mathcal R_2:& |S|\le n-k,\quad S\ne\varnothing,\\
 \mathcal R_3:& |S|\le n-k,\quad S\ne[n]\setminus I_1 .
 \end{array}
```

Each exclusion is a single orbit. For any one region four sign functions suffice to meet every orbit, never leaving the region. Moreover their nonzero **normalized** Walsh coefficients have separate 2-adic valuations, constant within each function.

To see this, let $q=\lceil\log_2((n+1)^3)\rceil,\ Q_*=q+3$. Assume $q\ge2$ and $4Q_*+2\le k-1$, as holds for all sufficiently large n. Use address lengths $q,q+1,q+2,q+3$. In a function with $a$ address bits, let each of the $2^a$ addresses select a sign character on the remaining bits. If each selected residual character occurs an odd number of times, then every Fourier coefficient above its frequency, with any subset of the address bits, is an odd integer divided by $2^a$. This follows by summing the address signs. All other coefficients vanish.

* For the first function, use q address bits in $I_1$. For each allowed triple of total at most $3Q_*$, select once a distinct residual frequency with precisely those counts. There is enough room even in the first block since $k-q>3Q_*$. Fill unused addresses by one residual frequency of total $3Q_*+1$ if the number left is odd, or two distinct such frequencies, one once and one the rest, if it is positive even. There are fewer possible triples than $2^q$. Every resulting total is at most $4Q_*+1<k-1$; zero cannot occur if forbidden. Taking no address frequencies reaches every assigned triple.
* Assign each remaining triple to the first block j with $s_j>Q_*$. For that block's function use $a=q+j$ address bits inside $I_j$. Choose the residual frequency with counts $s-a e_j$ once. This fits, and has total greater than $2Q_*$. Fill any leftover slots as before, now with residuals of weight one. Taking all address frequencies reaches the intended triple. Any smaller address subset strictly lowers the weight, so it cannot produce the forbidden top-weight point of $\mathcal R_3$. Weight zero is impossible here. The fillers have total at most $1+Q_*$.

This proves the cover, with valuations $-q,-q-1,-q-2,-q-3$.

**Combining the layers.** The frequency families in (5) use exactly these regions up to translations:

```math
A=\mathcal R_1\cup\{[n]\},\quad
 D=w+(\mathcal R_1\cup\{I_1\}),\quad
 A^c=[n]+\mathcal R_2,\quad
 B=(w+[n])+\mathcal R_3 .
```

For either side of (5) take the four functions per region, using the prescribed frequency translations and the sign of the extra Y bit if in layer one. Add its single exceptional character from A or D. This gives nine sign functions. Add a tenth, supported in frequency on the low region $\mathcal R_1$ after the same translation and layer placement: use the function of two bits equal to $+1$ except at the origin. Its four coefficients have valuation $-1$.

Place these ten functions on ten different slices of Z. Fill the six other slices with the exceptional character, giving it seven occurrences in total. At each fixed Y frequency the nonzero contributions from distinct functions have distinct 2-adic valuations, since the layers are disjoint. Even after arbitrary signs from a Z frequency, the seven copies of the exceptional character have odd total coefficient. The contribution of smallest valuation cannot cancel. Thus the Fourier support on $\Omega$ is the union of the contributing Y supports times the whole of $Z^\vee$. Translation isolates each such character by rational averaging. Applying P gives exactly (7).

### 6. One CM field in any prescribed characteristic

We give the arithmetic details because the rank and sign calculations alone would not ensure either geometric simplicity or principal polarizability. The desired Galois group and stabilizer are

```math
G=(\Omega\rtimes P)\times\langle c\rangle,\qquad
                c^2=1,\quad H=P.
```

The cosets $G/H$ have representatives $(v,c^\epsilon)$ with $v\in\Omega$, $\epsilon=0,1$. For either table F of §5 extend it to the cosets by
$f(v,c^\epsilon)=(-1)^\epsilon F(v)$.

**Field construction.** Fix an odd prime $\eta\ne p$. First realize P as the Galois group of a totally real field L in which p and $\eta$ split completely. For each successive block size d construct a monic integral polynomial of degree d split over both local fields. It suffices to approximate $\prod_{j=1}^d(T-j)$ sufficiently closely at each prime: the distinct local roots persist by Hensel's lemma, even when some have the same residue. At three further large primes prescribe squarefree factorization types

```math
(d),\qquad (d-1,1),\qquad (2,1,\ldots,1).
```

Choose the last prime split in the compositum already constructed, by [Chebotarev, Milne 8.31](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148). All the congruences are compatible by CRT. Start with $\prod_{j=1}^d(T-jM)$ for large positive M, and impose them by adding bounded corrections to its lower coefficients. Rescaling $T=Mx$ and dividing by $M^d$ preserves d distinct real roots for M large.

By [Dedekind, Milne 8.23](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=146) the group is transitive and contains a $(d-1)$-cycle, hence is doubly transitive. The transposition therefore forces the full symmetric group. Its restriction to the intersection with the preceding compositum is trivial, by the splitting condition at the last prime. Its normal closure is the full symmetric group, so the intersection is trivial. This proves the direct-product assertion.

In the degree-d point field of each block choose a totally positive element, of valuation one at exactly one place above a dedicated fresh rational prime split in L, and a unit at the other places over it. Require units at the dedicated primes of all other blocks and at six more fresh split primes. Require local square units at every place over p and $\eta$. These are simultaneous open conditions by weak approximation. Take all d conjugates of each such element. Add six rational radicands with their own distinct fresh primes from the six just reserved, each of valuation one at its own prime and a unit at the others and at the block primes. Five are positive and square units at $\eta$; the last is negative and has valuation one at $\eta$. All six are local square units at p, which is possible also for $p=2$.

The square classes are independent over L: above each block prime the conjugate parity patterns have nonempty disjoint supports, since the prime is completely split and the chosen place is unique. The six other primes isolate the rational radicands. Adjoining the square roots gives a field E with group G: the lifts of P permute the conjugate radicals and fix the six others, with no further relations because of independence. The n block bits give X, the five positive rational bits give the extra bit of Y and Z, and the last flip is complex conjugation c. Thus E is CM, p is completely split, and inertia at $\eta$ is precisely $\langle c\rangle$.

**Frobenius and its powers.** Choose a prime $\mathfrak p$ of E above p and a principal power $(\gamma)=\mathfrak p^a$ with $a>0$. Put $Q=p^a$, $K=E^H$, and use the same data for both tables:

```math
\pi_f=\prod_{\substack{u\in G\\f(u^{-1}H)=1}}u\gamma .
 \tag{8}
```

Left multiplication by H preserves the index set, so $\pi_f\in K$. Multiplication by c exchanges the selected and unselected factors. Hence $\pi_f\bar\pi_f=N_{E/\mathbf Q}\gamma=Q$ by positivity of the CM norm and the residue degree one. At $s\mathfrak p$, normalizing $v(Q)=1$, we have

```math
2v_{s\mathfrak p}(h\pi_f)-1=f(s^{-1}hH).
 \tag{9}
```

Indeed the only factor of $h\pi_f$ that can contribute is $s\gamma$, selected exactly when $u=h^{-1}s$ occurs in (8).

Choose the positive orientation of each coordinate. The rational span of the rows in (9) is the orbit space computed in §5. Every integral annihilator of these rows has even coordinate sum, by reducing a sign row modulo two. In the product of the corresponding conjugates to the given integer exponents each $s\gamma$ occurs exactly half the total sum times. Thus the normalized product is **one**, not just a root of unity. Conversely any relation after a positive power annihilates the rows by valuation. This gives the two relation lattices of (7) in reverse order, for all extension degrees.

Distinct oriented labels give distinct valuation columns. In fact equality would give equal evaluations up to the prescribed orientation signs on every translated and permuted table, hence on all its character frequencies in (7). The differences of those frequencies span the full dual by §4 and the unrestricted tag frequencies. Taking ratios of evaluations forces equal positions in $\Omega$; then the signs also agree. This includes the check for opposite orientations. It follows that $\mathbf Q(\pi_f^t)=K$ for every $t\ge1$. Nor can powers from the two tables at the same t be conjugate. Restricting s in (9) just to translations would identify a signed translate of one table with a translate of the other, whereas their Fourier supports are disjoint and nonempty.

**Actual isogeny classes.** The monic minimal polynomial of each $\pi_f$ is integral of degree $2g$, with paired roots of product Q and complex absolute values $\sqrt Q$. Its middle coefficient is a p-unit: in the elementary symmetric sum there is a unique term using precisely the g unit roots. Thus the [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) applies in dimension g over $\mathbf F_Q$. Irreducibility persists after every positive power, so the two classes are geometrically simple. Their nonconjugacy in each power excludes isogeny over every finite extension.

Since c is central and outside H, K is CM with $K^+=E^{\langle H,c\rangle}$. Inertia at $\eta$ intersects H trivially and $\langle H,c\rangle$ in order two. The relative ramification index in $K/K^+$ is therefore two. By [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2), a simple isogeny class with CM Frobenius field ramified at a finite prime over its real subfield has a principally polarized representative over the given base field. We impose no prescribed endomorphism order.

### 7. Why the ordinary comparisons cannot see the gap

For completeness, let C be the reduction of one lattice modulo N. Each lattice is saturated, being an intersection of a rational subspace with $\mathbf Z^g$. Each is therefore a direct summand of the ambient free group. Reduction preserves their ranks and gives mutually orthogonal subgroups whose orders multiply to $N^g$. Hence the other code is exactly the annihilator $C^\perp$, also for composite N.

For a coordinate cut S, the indicator matrix is a union of disjoint constant rectangles with disjoint row and column sets. Their number, and thus the rank, is

```math
\frac{|\operatorname{pr}_S C|\,|\operatorname{pr}_{S^c} C|}{|C|}.
```

Indeed rows with the same nonempty fibre coincide, while distinct fibres are disjoint cosets. The annihilator has the same cut ranks by Fourier inversion. For ordinary spectral systems on a whole Euclidean flat this gives the same two-point Gaussian cut values in [Arithmetic Tensor Geometry, Appendix A](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6481-L6533).

More generally, the tensor product of the Fourier maps on the individual legs takes the indicator of C to $|C|$ times the indicator of $C^\perp$ over a field with a primitive N-th root of unity. To descend the comparison to any characteristic-zero field, pass to a finite extension of degree d containing the root. In any tensor power, expand the g local maps in a fixed extension basis containing one and take the coefficient of one. This expresses the target power as a sum of at most $d^g$ local images of the source power over the ground field. The cost in direct sums is independent of the power. Apply any ordinary tensor spectral point, take roots, and use the inverse maps for the reverse inequality. See also [A single modulus and the duality obstruction](a-single-modulus-and-the-duality-obstruction.md), §2.

The polynomial gap comes instead from the odd top coefficient in §3, a condition on integral generation at bounded coordinate width. Neither the total rank nor the width needed for independent relations detects it.
