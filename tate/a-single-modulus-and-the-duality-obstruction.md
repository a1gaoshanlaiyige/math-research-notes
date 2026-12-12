# A single modulus and the duality obstruction
## When cuts of a Frobenius code recover the lattice, and when even ordinary spectra cannot

> **导读**　切矩阵的整数秩比模素数的维数更细。若角秩缺陷和角秩中较小者为 r，维数大于 r² 且格饱和，一个合数上所有带标号切秩就能恢复一对互为正交补的整格。不过两个方向不能自行分辨：任意特征下可在同一有限域、同一 Frobenius 域做出普通、几何单、主极化的例子，各次扩域中每个模数的所有普通张量谱点都一致，源幂阈值之比却无界。本文为研究稿，未经同行评议。

The unfiltered code tensor keeps the residue classes of all integral relations, with one leg per conjugate pair of Frobenius roots. We ask what its **labelled cut ranks** know without changing the tests, introducing weights, or recording the stage at which a relation first becomes available.

There are two sides to the answer. With a small enough defect and no residual phase, one sufficiently divisible modulus recovers the embedded lattice up to coordinate signs. But if we are not told which side of an orthogonal pair is the relation space, the cost of generating Tate classes can be ambiguous by an unbounded factor. This happens for ordinary geometrically simple principally polarized varieties over the same finite field, even with the same Frobenius field in all extensions.

### 1. The statements

Let X be ordinary and geometrically simple of dimension g over a finite field of size Q and characteristic p. Choose one Frobenius root $\alpha_i$ per conjugate pair on first cohomology. There are g pairs, remaining distinct and nonreal under every positive power; see [The sharp gap between independent and integral Tate generation](sharp-gap-independent-to-integral.md), §1. Over a field extension of degree t set

```math
\Gamma_t=\left\{z\in\mathbf Z^g:\prod_i(\alpha_i/\sqrt Q)^{t z_i}=1\right\},
 \qquad
 J_t=\min\{j\ge1:\langle \Gamma_t\cap[-j,j]^g\rangle_{\mathbf Z}=\Gamma_t\}.
 \tag{1}
```

The slopes zero and one imply that every such z has even coordinate sum. By the [signed-count criterion](quadratic-extension-amplification.md), §1, $J_t$ is the least bound on source **self-product powers** needed to generate rational Tate classes in all powers, using linear combinations, cups and homomorphism pullbacks and pushforwards over the extended field, allowing arbitrary intermediate powers. We do not assert algebraicity of the classes. In particular j is not the extension degree t.

Write $d=\operatorname{rank}\Gamma_t$, the angle defect, and $r=\min(d,g-d)$. For $N\ge2$ form the code $C_N$ by reducing the lattice modulo N inside $(\mathbf Z/N)^g$. For each subset S of the g labels let $R_N(S)$ be the matrix rank across $S\mid S^c$ of the zero-one indicator tensor of $C_N$. The label correspondence across the cuts is part of the data.

**Theorem A.** Suppose $\Gamma_t$ is saturated in $\mathbf Z^g$, and $g>r^2$. Set $H=g^g$. At the single modulus

```math
N=(H+1)!
```

the labelled cut ranks determine r and the unordered pair $\{\Gamma_t,\Gamma_t^\perp\}$ up to independent coordinate signs. If told which side is the smaller one, we recover $\Gamma_t$ itself up to these signs and hence (1) and the entire width filtration. When r is supplied it suffices to take the cuts with $|S|=r$. Alternatively one can take a single power $l^e>H$ of each prime $l\le\max(2,H)$. We use actual image **cardinalities** at composite moduli or high prime powers, not merely dimensions of code projections over prime fields.

Here orthogonality uses the ordinary dot product on the original coordinates; the orthogonal lattice consists of **all** integral vectors orthogonal to the given one. The statement is about cuts of the full code, not cuts of short relations. The [filtered test](gaussian-cuts-and-tate-source-powers.md) and the [zero-grade tests on actual diagonals](zero-grade-reconstruction.md) use different information.

**Theorem B.** Fix any characteristic p and any even $d\ge8$. There are two ordinary geometrically simple principally polarized abelian varieties over one finite field of characteristic p and dimension

```math
g=2^{d-2}
```

with one common Frobenius field in every positive extension. In common labelled coordinates their saturated lattices in (1) are orthogonal complements of ranks $d,g-d$, respectively. For every $t\ge1$ the two thresholds are

```math
\lfloor d/4\rfloor \qquad\text{and}\qquad 1.
 \tag{2}
```

At every t and every modulus N, even composite, all the labelled cut ranks agree. In fact all ordinary tensor spectral points of the two code tensors agree in characteristic zero. Neither this stronger agreement nor the common field specifies which lattice is the small one.

For $d=8$ the dimensions and ranks are $64;8,56$, with thresholds 2 and 1. For $d=10$ they are $256;10,246$, again with thresholds 2 and 1. For all even $d\ge10$ these examples fall strictly inside $g>r^2$. Thus in that range the missing bit in Theorem A can matter.

### 2. Cut ranks and exact annihilators

For any subgroup $C\subset(\mathbf Z/N)^g$, write $\pi_S$ for projection to S. The support matrix on the cut is a disjoint union of all-one rectangles, with disjoint row sets and disjoint column sets. Indeed two rows with a common occupied column differ by a codeword supported on S and have identical supports. Each occupied row has $|C|/|\pi_S C|$ occupied columns. Consequently over any field

```math
R_N(S)=\frac{|\pi_S C|\,|\pi_{S^c} C|}{|C|}.
 \tag{3}
```

In the ordinary two-site Gaussian cut formula of [Arithmetic Tensor Geometry, Appendix A](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6481-L6533), the associated logarithmic cut quantity is $\log_2 R_N(S)$, using an ordinary spectral system on a whole Euclidean flat. No integral or local metric identification is assumed here.

Let D be the **actual annihilator** of C for the perfect pairing $\exp(2\pi i\langle x,y\rangle/N)$. Summing the pairing over C and the ambient module in the two orders gives $|D|=N^g/|C|$. The subgroup of D supported on $S^c$ annihilates exactly $\pi_{S^c}C$ in those coordinates. Thus

```math
|\pi_S D|=N^{|S|}\frac{|\pi_{S^c} C|}{|C|},
          \qquad R_N(S;D)=R_N(S;C).
 \tag{4}
```

If C comes from a saturated lattice L, D is precisely the reduction of $L^\perp$. In fact L and $L^\perp$ are each a direct summand of the ambient integral module, so their reductions have sizes $N^{\operatorname{rank} L}$ and $N^{g-\operatorname{rank} L}$, and containment suffices. This does **not** say the reductions are complementary submodules: the reductions of the lines generated by $(1,1)$ and $(1,-1)$ even coincide modulo two. Without saturation one cannot pass from a rational orthogonal complement to an annihilator by this argument.

For characteristic-zero tensors there is more. Over a field containing a primitive N-th root of unity, applying the invertible Fourier matrix separately on every leg sends the indicator of C to $|C|$ times the indicator of D. This gives equality for all ordinary tensor spectral points even over the original field k. Indeed let h be the degree over k after adjoining the root. In each tensor power m, expand each of the g local maps in a fixed k-basis of the extension containing one, absorbing the scalar in one map. Extract the coefficient of one on the output. The target power is a sum of at most $h^g$ restrictions of the source power over k, hence a restriction of that many direct summands. For a restriction-monotone additive multiplicative point take m-th roots, let m tend to infinity and reverse the two tensors. The overhead is independent of m; compare [the three-leg calculation](zero-grade-reconstruction.md), §9. This is not an equality of arbitrarily metrized tensors or of the physical cohomology classes.

### 3. From divisible moduli to integer minors

The proof works for a saturated lattice stable under a signed permutation group transitive on the coordinates, provided the primitive maximal minors have the indicated bound. Both the relations and their orthogonal lattice are stable in this sense. Galois acts transitively on pairs; a change of orientation negates that coordinate in a relation. The possible sign on $\sqrt Q$ is harmless by the even sum.

Here is the minor bound for the Frobenius problem. In a common normal field take all places above p. With each valuation v normalized by $v(Q)=1$, form the rows $(2v(\alpha_i)-1)_i$, with entries $1,-1$. Their common rational kernel is $\Gamma_t\otimes\mathbf Q$: an integral vector in the kernel has normalized product a unit at every finite place, since each root divides Q and the equations take care of p. All its conjugates have absolute value one, so it is a root of unity. For example, the powers have bounded-degree monic integral characteristic polynomials with uniformly bounded coefficients, hence take only finitely many values. A multiple therefore lies in $\Gamma_t$.

Choose $g-d$ independent rows. The exterior product of a basis of their saturated row lattice is primitive (extend the basis integrally), and the product of the chosen rows differs from it by an integral index. The maximal minors of the rows are bounded by $g^{(g-d)/2}$ by the Euclidean determinant bound. Taking the orthogonal exterior dual exchanges complementary minors up to signs and preserves primitivity. Thus the maximal minors of bases of both saturated lattices are bounded in absolute value by H. This is the point where an unsaturated relation lattice could carry extra phase information not included in the rational-kernel calculation.

Let L be the lattice of smaller rank r. By (4) we can work with it even without knowing which lattice was given. Every nonzero vector in its reduction modulo a prime l has support at least $g/r$ if $r>0$. Choose a basis from the translates of the vector for the span of its orbit. At most r translates are needed, and their supports must cover every coordinate: the full orbit does, and the basis spans it. Thus, for $g>r^2$, no nonzero vector is supported on any r labels. This also holds modulo any N. A counterexample would yield one of order a prime l dividing N by taking a multiple. Since L is a direct summand, its order-l subgroup modulo N is obtained from reduction modulo l by multiplying by $N/l$, without changing supports.

Write A for a $g\times r$ integral basis matrix of L, and $\Delta_S=\det A_S$ for $|S|=r$, using rows in increasing order. Projection to $S^c$ is injective on the code just considered, so (3) reads

```math
R_N(S)=|\pi_S C_N(L)|=
                  \frac{N^r}{\prod_{i=1}^r\gcd(N,s_i)} ,
 \tag{5}
```

where $s_i$ are the Smith factors of $A_S$, including zeros. If $\Delta_S=0$, the result is at most $N^{r-1}$. Otherwise each factor divides $|\Delta_S|\le H$ and hence divides the factorial N. Thus

```math
R_N(S)>N^{r-1}\quad\Longleftrightarrow\quad\Delta_S\ne0,
 \qquad |\Delta_S|=N^r/R_N(S)\quad\text{in that case}.
```

At $N=l^e>H$ the same threshold works and the last quotient is $l^{v_l(\Delta_S)}$, enough as l varies. Merely using first powers of primes would not justify that recovery of valuations.

Every cut rank is at most $N^r$, and some r-row minor is nonzero. Hence $r=\lceil\log_N\max_S R_N(S)\rceil$, without assuming that some integral minor has absolute value one. If $r=0$ all the cuts have rank one and the recovered pair is $0,\mathbf Z^g$.

### 4. From absolute minors to the embedded lattice

Let $P=A(A^{\mathsf T}A)^{-1}A^{\mathsf T}$. For any subset T the principal minor is

```math
\det P_{T,T}=
     \frac{\sum_{S\supset T,\ |S|=r}\Delta_S^2}
          {\sum_{|S|=r}\Delta_S^2}.
 \tag{6}
```

Indeed expand $\det(A^{\mathsf T}(I+\operatorname{diag}x)A)/\det(A^{\mathsf T}A)$ by Cauchy–Binet. It is also $\det(I+\operatorname{diag}(x)P)$, and comparison of squarefree coefficients gives (6).

For completeness, the principal minors of a real symmetric matrix determine it up to conjugation by a diagonal matrix of signs. Singletons and pairs give diagonal entries and absolute values. Form the graph with edges where off-diagonal entries are nonzero. On an induced chordless cycle, the only terms of its determinant not obtained from fixed points and transpositions are the two orientations of the cycle, giving twice the signed cycle product with the known permutation sign. This includes triangles. Longer cycles with chords split into shorter ones, using the squared chord entry. Consequently two choices have identical cycle products. The ratios of the edge signs are vertex-sign products: propagate along a spanning forest and use the cycle relations on all remaining edges.

Thus we recover the real image of P up to coordinate signs, and intersect it with $\mathbf Z^g$ to recover L by saturation. This proves Theorem A. The remaining ambiguity is not a change of bases in a fixed lattice; it is the exchange with an orthogonal lattice.

### 5. A dual pair with unequal generation costs

Fix even $d\ge8$, and put

```math
\Omega=\{x\in\{1,-1\}^d:\prod_i x_i=1\},\qquad
   g=|\Omega/\{\pm1\}|=2^{d-2}.
```

Identify rational coordinate vectors on one choice of representatives with odd functions on $\Omega$ by prescribing $f(-x)=-f(x)$. The usual dot product on the g coordinates differs from summation on $\Omega$ only by the factor two. Let W be the span of the d coordinate functions $x_i$; they are orthogonal. Write $L=W\cap\mathbf Z^g$, with the intersection taken in the representative coordinates.

**The cost for L.** A function $\sum q_i x_i$ is integral just when

```math
\sum q_i\in\mathbf Z,\qquad
            2(q_i+q_j)\in\mathbf Z\quad(i\ne j).
 \tag{7}
```

Indeed start at the all-positive point and flip an arbitrary even set of signs in disjoint pairs. Subtracting two pair equations shows that the classes of $2q_i$ modulo one are identical and killed by two. Thus the possibilities are all $q_i\in\frac12\mathbf Z$, or all $4q_i$ odd, in either case with integral sum. The former sublattice is generated at width one by the $x_i$ and $(x_i\pm x_j)/2$; equivalently the doubled coefficient vectors form the even-sum lattice. The remaining vectors constitute one coset.

In that coset put $a=\min|q_i|\ge1/4$. One can align every sign, except possibly one at a smallest coefficient. The width is therefore at least $\sum|q_i|-2a\ge(d-2)/4$, hence at least $\lfloor d/4\rfloor$ by integrality for even d. For $4\mid d$ take all coefficients $1/4$; otherwise negate exactly one of them. These choices have integral sum and attain the stated bound.

**The cost for $L^\perp$.** Choose representatives with $x_d=1$ and index them by the even subsets A of $\{1,\ldots,d-1\}$ of flipped positions. Orthogonality means

```math
\sum_A z_A=0,\qquad \sum_{A\ni i}z_A=0
                          \quad(1\le i<d).
```

For $|A|\ge4$ and a two-element subset P of A the vector

```math
e_A+e_\varnothing-e_P-e_{A\setminus P}
```

is a relation of width one. These reduce any vector integrally to pairs and the empty set. Summing incidences now forces the total pair coefficient to vanish, hence the empty coefficient too. For pairs we need the kernel of the unsigned incidence map. Remove each edge $ij$ with $i,j\ge3$ by the width-one relation $e_{ij}+e_{12}-e_{1i}-e_{2j}$. In the remainder the coefficients at $1i,2i$ are $a_i,-a_i$, the coefficient at 12 is zero and $\sum a_i=0$. Pair differences of these contributions are again alternating four-cycles. This proves integral generation at width one, not only rational spanning.

Both lattices contain enough independent vectors of width one to attain their respective ranks. Neither rational space contains a nonzero vector of support at most two: for W apply the orbit argument of §3 over the rationals, using transitivity of even sign flips and $g/d>2$; for its orthogonal space the columns with entries $x_i$ are nonzero and pairwise nonproportional on the representatives.

### 6. Two sign tables for the same action

Use $G=\Omega\rtimes S_d$ with $\Omega$ acting by sign changes and $S_d$ permuting coordinates. Let $H_0=S_d$ be the stabilizer of the all-positive vector, so the oriented labels are $G/H_0$; c denotes simultaneous sign change. We need two odd functions with values $1,-1$ whose translates span the two rational spaces above.

The translates of $f_1(x)=x_1$ span W. For the other table use

```math
f_2(x)=x_1 x_2 F(x_3,\ldots,x_{d-2}),
```

where on $m=d-4$ signs F is the first sign except that we negate its value at the two constant tuples. Its Walsh coefficient at each odd subset I of the m indices is

```math
{\bf1}_{I=\{1\}}-4/2^m\ne0 .
```

Even coefficients vanish. Before restriction to $\Omega$, the resulting monomials of $f_2$ contain the first two indices and omit the last two, and realize all odd sizes from 3 to $d-3$. On $\Omega$ two Walsh characters coincide just when their index sets agree or are complementary. No two displayed terms can therefore cancel. Sign translations project onto each individual character by averaging against it. Permutations give all odd index sets other than the singletons and their complements. Thus the translates of $f_2$ span precisely the orthogonal space to W inside the odd functions.

### 7. The common splitting field

We construct a totally real splitting field E of degree-d polynomial roots $\theta_i>0$ with group $S_d$, in such a way that adjoining $\sqrt{-\eta\theta_i}$ gives exactly even sign changes. The local details will also ensure ordinary slopes and a principal polarization. Choose distinct large odd primes $\eta,u$, both different from the prescribed p.

Use a monic polynomial with **square constant term**. At the three indicated places prescribe its roots locally to be sufficiently close to the following distinct lists:

```math
\begin{array}{c|l}
 p   & -\eta\,i^2\quad(1\le i\le d)\\
 \eta & i^2\quad(1\le i\le d)\\
 u   & u,\ 4u,\ 3^2,\ldots,d^2 .
 \end{array}
```

Each product is a square because d is even. Congruences on the coefficients to sufficiently high powers suffice. For example at each simple local root take precision larger than twice the derivative valuation, then enlarge it to keep the Hensel lifts in disjoint balls of fixed square class. This works even when several roots coincide modulo the prime, including at $p=2$.

At three other sufficiently large primes impose squarefree factorization types

```math
(d),\quad(d-1,1),\quad(2,1,\ldots,1)
```

with square nonzero constant term. A generator of the multiplicative group of the degree-k extension, squared, has full field degree k for $k\ge2$ and sufficiently large residue prime l: its order $(l^k-1)/2$ exceeds the multiplicative order of every proper subfield. Take its minimal polynomial together with distinct linear factors at nonzero square residues. The product of all roots is a square by norm.

Combine these prescriptions by the Chinese remainder theorem on the nonconstant coefficients below the leading one and on the **square root** of the constant term separately. Starting at $\prod_{i=1}^d(X-Mi^2)$, adjust those coefficients and the square root $M^{d/2}d!$ by bounded representatives. After the substitution $X=MY$ and division by $M^d$, the limit still has d distinct positive roots. Hence all the actual roots are positive for sufficiently large M. [Dedekind's theorem](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=146) gives transitivity, a cycle on all but one point and a transposition. This gives double transitivity and then all of $S_d$.

Set

```math
F_0=E(\sqrt{-\eta\theta_i}:1\le i\le d).
```

The product of all radicands is a rational square. At a chosen prime above u exactly two of the radicands have odd valuation; by permuting we obtain every pair. Therefore each square-class relation over E has equal coefficients at every pair of positions, and the full product gives the only nontrivial relation. The subgroup over E is exactly the even sign group. For instance, a proper subgroup of that group would admit an extra trivial sign character, giving an additional product of radicals lying in E. The product of all chosen radicals is rational, so every automorphism has an even number of sign flips after permuting the radicals. Counting degrees now identifies $\operatorname{Gal}(F_0/\mathbf Q)$ with G.

All radicals are imaginary at every real embedding of E; conjugation is c and $F_0$ is CM. The prime p splits completely in $F_0$, since E splits there and the radicands are local squares. At $\eta$ the radicands all define the same ramified quadratic extension of $\mathbf Q_\eta$, because all the $\theta_i$ are local squares. Inertia is exactly $\langle c\rangle$.

### 8. The two Frobenius elements and principal polarization

Fix a prime $\mathfrak p$ of $F_0$ over p. By class-group finiteness choose $(\gamma)=\mathfrak p^a$ with $a>0$. Use the **same** $\gamma$ and $Q=p^a$ for both tables. For either f define

```math
\pi_f=\prod_{\substack{u'\in G\\f((u')^{-1}H_0)=1}}u'\gamma .
 \tag{8}
```

Left multiplication by $H_0$ preserves the selection, so $\pi_f$ lies in $K=F_0^{H_0}$. Oddness under c gives

```math
\pi_f\bar\pi_f=N_{F_0/\mathbf Q}\gamma=Q
```

by complete splitting and positivity of norms in the CM field. At $w\mathfrak p$ with Q assigned value one, the valuation of $h\pi_f$ is

```math
\frac{1+f(w^{-1}hH_0)}2 .
 \tag{9}
```

Indeed precisely $w\gamma$ has nonzero valuation there among all the factors available in (8).

The relations of positive powers annihilate the centered rows of (9). Conversely an integral vector z annihilating them on one representative of each pair has even sum. In the product of the $h\pi_f$ raised to these signed exponents, the exponent of **each** $w\gamma$ in (8) is $\sum z_i/2$ by (9). The product is exactly $Q^{\sum z_i/2}$, with no residual root of unity. Orthogonality on the representatives is equivalent to orthogonality of the odd extensions. Thus $f_2$ gives L and $f_1$ gives $L^\perp$, integrally, for every t.

An equality between different oriented roots raised to the same positive power would give a relation of support at most two, using coefficient 2 in the opposite-pair case. This is impossible by §5. The $2g$ labels are consequently distinct in every power. This proves, not just an inclusion but

```math
\mathbf Q(\pi_{f_1}^t)=K=\mathbf Q(\pi_{f_2}^t)
                              \qquad(t\ge1).
```

Each minimal polynomial is monic integral with conjugate pairs having product Q, all complex absolute values $\sqrt Q$, and exactly g unit roots at p by (9). Its middle coefficient is a p-unit, since the product of the unit roots is its unique unit term. The [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) realizes it as the characteristic polynomial of a g-dimensional ordinary abelian variety over $\mathbf F_Q$. Irreducibility after every positive power implies geometric simplicity.

Finally K is CM with $K^+=F_0^{\langle H_0,c\rangle}$. The inertia at $\eta$ lies in $\langle H_0,c\rangle$ and intersects $H_0$ trivially; hence $K/K^+$ ramifies at a finite place with index two. By [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) a simple finite-field isogeny class with this CM Frobenius field and finite ramification admits a principally polarized representative over the same field. This requires no specified order and does not say that every representative has such a polarization. Taking these two representatives preserves all the calculations. Equations (4) and (7) and the width-one elimination in §5 now give Theorem B.

The ambiguity is intrinsic to the unfiltered code test: the same field and the same Galois action on the labels can support two different choices of the relations. This is not a counterexample at fixed defect, nor does it imply equal spectra for the source-filtered or physical diagonal probes.
