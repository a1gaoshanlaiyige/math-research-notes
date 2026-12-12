# The square-root exponent at half rank
## A stable quotient on the easy side of a complementary Fourier pair

> **导读**　同一 CM 域、相同维数、每次扩域都不变，两边的关系格各自都有满秩的宽一向量，而且所有模数下的普通张量谱都相同。即便如此，若要在整数上生成全部关系，一边所需的源自乘次数与另一边之比，在维数预算 D 下可以达到 D 的 1/2 减去任意小量次方。这里证的是最优幂指数，不是常数倍的等价式。本文为研究稿，未经同行评议。

The [binary](the-binary-power-law-at-half-rank.md), [ternary](the-exponent-six-power-law-at-half-rank.md) and [quintic](the-fifth-root-power-law-at-half-rank.md) examples use small explicit words to generate one of two integral lattices. Here the prime can be **arbitrarily large**. We do not claim that the easier lattice still has a width-one generating set. Instead all its Euclidean quotients have bounded determinant root at fixed prime, after separating off one elementary auxiliary piece. A reverse Minkowski theorem then gives a polylogarithmic width bound. The other lattice can require a power arbitrarily close to the square root of the ambient dimension.

### 1. What is maximized

For $L\subset\mathbf Z^g$ put

```math
J(L)=\min\{j\ge1:\ \langle L\cap[-j,j]^g\rangle_{\mathbf Z}=L\}.
```

For an ordinary geometrically simple abelian variety of dimension g over a field of size Q, take one Frobenius root from each conjugate pair, and divide by the positive square root of Q. Denote by $L_t$ the integral multiplicative relation lattice of the t-th powers of these normalized roots. Here $J_t=J(L_t)$ is the **source self-product threshold**, by the [signed-count criterion](quadratic-extension-amplification.md), §1: one allows rational Tate classes, linear combinations, cup products and pullbacks and pushforwards along homomorphisms, with unrestricted intermediate powers, over the extension of degree t. No claim on the algebraicity of the classes is needed.

Fix a characteristic p. Let $R_p(D)$ be the supremum, adjoining 1, of $J_1/J'_1$ for pairs of ordinary geometrically simple principally polarized varieties in dimension $g\le D$ over a common finite field of characteristic p, subject to:

* Their positive Frobenius powers all generate one and the same CM field, and the varieties are not isogenous over the algebraic closure.
* In some labelled coordinates $L_1,L'_1$ are saturated orthogonal complements, each of rank $g/2$.

Saturation ensures the lattices and the ratio are unchanged over every finite extension. These hypotheses are deliberate: the upper bound below is not a claim about arbitrary non-saturated relation lattices.

**Theorem.** Uniformly in p,

```math
\log R_p(D)=(\tfrac12+o(1))\log D .
  \tag{1}
```

More precisely, with $L=\log D,\ W=\log L$, as D tends to infinity,

```math
\frac L2-\frac{L}{2W}\big(\log W+\log 2+o(1)\big)
 \ \le\ \log R_p(D)\ \le\ \frac L2+O(1).
 \tag{2}
```

Only the exponent in (1) is asserted sharp. Both lattices in each example have full rank already on the vectors of width one. At **every** modulus the unfiltered tensors of their relation codes agree on every labelled cut rank and every ordinary tensor spectral point over a characteristic-zero coefficient field. The tensors here are indicators of the reductions of the whole lattices, not priced or filtered tensors.

There is also a fixed-alphabet assertion. Restrict the labelled lattices to be invariant under the regular translation action of an abelian group of exponent dividing $2\ell$, for a fixed odd prime $\ell$. Call the corresponding supremum $R_{p,\ell}(D)$. Set

```math
d=\ell-1,\qquad a=\ell^{-2/d},\qquad
 Z_\ell=\sum_{j=0}^d a^j,\qquad
 \alpha_\ell=\tfrac12\log_\ell Z_\ell.
```

Then

```math
\alpha_\ell L-O_\ell(W^2)
  \ \le\ \log R_{p,\ell}(D)\ \le\
  \max(\alpha_2,\alpha_\ell)L+O_\ell(W),
  \qquad \alpha_2=\tfrac12\log_2(5/4).
  \tag{3}
```

In fact $\alpha_\ell>\alpha_2$ for all odd primes; we give the check below. The restriction is on the translation action on the coordinates, not the exponent of the Galois closure.

### 2. A general upper bound

For an ordinary variety the rational span of its signed relation lattice is the annihilator of the rows $2v(\pi_i)-1$, where $\pi_i$ are unnormalized roots and v runs over the primes above p in a common normal field, normalized by $v(Q)=1$. Indeed a product with zero normalized valuations is a unit with every archimedean absolute value one, hence torsion: the monic polynomials for its powers have bounded coefficients and degrees. Each row has entries $\pm1$. Thus in an orthogonal saturated pair each lattice contains a full independent system of width one, by using the rows belonging to the other side.

Here is the needed [Spencer-type entropy argument](https://doi.org/10.2307/2000258), included to specify the rounding norm. Put such a system in the columns of a matrix. On any m remaining columns, take independent random signs and round the g row sums to the nearest multiple of $10\sqrt{m u}$, $u=\log(2g/m)$. For each rounded index Y,

```math
\Pr(|Y|\ge j)\le2e^{-50(j-1/2)^2u}\quad(j\ge1),\qquad
 \mathbf E|Y|\le3e^{-12u}.
```

The first bound follows by multiplying the moment bounds $\cosh(x)\le e^{x^2/2}$. Comparison to probabilities proportional to $e^{-8u|j|}$ bounds the entropy of Y in nats by $3e^{-8u}+24u e^{-12u}$. The joint entropy is at most the sum, less than $m/20$ since $u\ge\log2$. Some fibre therefore has more than $\exp((\log2-1/20)m)$ sign patterns. A Hamming ball of radius $m/4$ has at most $\exp(mH(1/4))$, with $H(x)=-x\log x-(1-x)\log(1-x)$, strictly smaller. Half the difference of two patterns in the fibre signs at least a quarter of these columns at row cost at most $5\sqrt{mu}$. Iterate on the rest. The geometric decay in m gives total row cost $O(\sqrt g)$, for every subset of columns: after j rounds $m\le g(3/4)^j$ and $m\log(2g/m)\ll g(3/4)^j(j+1)$.

Round dyadic column coefficients backwards to integers, signing the odd numerators at each denominator $2^j$ at cost $O(2^{-j}\sqrt g)$. Approximation gives the same $O(\sqrt g)$ bound for all real coefficients. This is a covering bound in the ambient maximum norm by a sublattice. To generate the **whole** lattice, subdivide each segment from zero to a lattice point into steps of norm at most one, move the interior vertices to lattice points within the covering bound and difference successive vertices. This proves the upper bound in (2).

For (3) a saturated translation-invariant lattice is the intersection of the integer lattice with a Galois-stable character space, since translations have multiplicity one. Apply [the quintic paper, §2](the-fifth-root-power-law-at-half-rank.md), whose pure-prime argument works for every fixed prime. Its mixed-group argument is unchanged: for each primary part expand on the coprime factor in traces of characters, using integral coefficients in the cyclotomic power basis. The fibre is the same for all conjugates of a character of the coprime factor by the Chinese remainder theorem. Multiplication by the order of that factor clears the denominator; the two multipliers are coprime, so the two families of generators together suffice. The pure-prime upper bound is $O_\ell(\sqrt{\log(4g)}Z_\ell^{m/2})$ on m coordinates of order $\ell$.

### 3. The obstructed character space

We allow any odd prime $\ell\le n$, n sufficiently large, with absolute constants unless indicated otherwise. Use

```math
X=\mathbf F_\ell^n,\qquad \zeta=e^{2\pi i/\ell},\quad
 K_0=\mathbf Q(\zeta),\quad O=\mathbf Z[\zeta],\quad \varpi=1-\zeta .
```

For $U\subset X$, **without** a Galois condition, write $L_U$ for the O-valued functions on X with Fourier support in U, using $\chi_v(x)=\zeta^{v\cdot x}$. The norm used for small generators is

```math
\|f\|_{\infty,*}=\max_{\sigma,x}|\sigma f(x)|
```

over all embeddings of $K_0$. Write $|v|$ for the sum of the digits represented in $[0,d]$.

Choose k so that $k-1$ is a likely weight for n independent digits of law $a^j/Z_\ell$. Precisely, with $\mu=\sum_j j a^j/Z_\ell$,

```math
|k-1-n\mu|\le 2d\sqrt n,\qquad
 \Pr(\text{weight}=k-1)\gg 1/(d\sqrt n).
 \tag{4}
```

This is possible by Chebyshev's inequality and pigeonholing the integer weights in that interval. Let

```math
I=\{v:|v|<k\},\qquad \tau=(d,\ldots,d),
                  \qquad A=I\cup\{\tau\}.
```

We record numerical slack for later use. Put $h=\log_\ell Z_\ell+2\mu/d$. Then

```math
\log_\ell Z_\ell>1/3,\qquad
    \mu/d\le 1/5,\qquad
    h+\mu/d\le 1-c/\log\ell                                     \tag{5}
```

for an absolute $c>0$. Indeed

```math
(1-\ell^{-2})\,d/(2\log\ell)\le Z_\ell\le1+d/(2\log\ell),
 \qquad \mu\le d/(2\log\ell).
```

Use the geometric series, compare the mean with its infinite version, and use $e^x-1\ge x$. At $\ell\ge19$ the lower bound exceeds $\ell^{1/3}$ by monotonicity of $(1-\ell^{-2})(1-1/\ell)\ell^{2/3}/(2\log\ell)$, and $\log(1/\ell+1/(2\log\ell))+3/2$ is strictly negative already at 19. For the remaining primes the rows $(\ell,b,u,v)$ are

```math
(3,334,20,34),\ (5,448,18,36),\ (7,523,18,38),\
 (11,620,16,41),\ (13,653,16,42),\ (17,702,15,43).
```

For a direct integer check put $S(z)=\sum_{j=0}^d z^j$. Then $(b-1)/1000<a<b/1000$ by taking d-th powers, $S((b-1)/1000)^3>\ell$, and at $z=b/1000$, $100zS'(z)<u d S(z),\ S(z)^{100}<\ell^v$, with $v+3u<100$. The mean increases with z by the variance formula. This also verifies $\alpha_\ell>1/6>\alpha_2$. In particular $1\le k\le nd/4$ for large n; for the lower end one can also use $\mu=1/(e^{2\log\ell/d}-1)-\ell/(\ell^{2\ell/d}-1)\gg d/\log(2\ell)$.

Consider the product Newton polynomials, viewed as functions on X:

```math
B_v(x)=\prod_i\prod_{0\le b<v_i}
              \frac{\zeta^{x_i}-\zeta^b}{\zeta^{v_i}-\zeta^b}.
```

They are integral because the nonzero differences are associates of $\varpi$; they give a unitriangular basis by evaluation. Their spectra are triangular for the digitwise order, with coefficient at v a unit times $\varpi^{-|v|}$. Hence $L_I$ has basis $B_v$ for v in I.

For $f=\sum_{v\in A} c_v\chi_v$ the map

```math
f\longmapsto \varpi^k c_\tau
                       \quad\text{maps } L_A\text{ onto }O.         \tag{6}
```

Indeed the coefficient of $B_v$ in $\chi_\tau$ is a unit times $\varpi^{|v|}$: in each variable use the divided difference of the reciprocal on the first $j+1$ nodes, equal to $(-1)^j/\prod_{b=0}^j\zeta^b$, and multiply by the Newton denominator. A v of weight k therefore bounds the denominator of $c_\tau$. Conversely delete the terms indexed by I from this Newton expansion and divide the remainder by $\varpi^k$.

If (6) is nonzero modulo $\varpi$, then for **every** v of weight $k-1$ we have $\varpi^k c_v\in O$ nonzero modulo $\varpi$. Indeed the $B_v$ coefficient in f is integral and comes only from v and $\tau$, with both multipliers units times $\varpi^{k-1}$. Since the absolute norm of $\varpi$ is $\ell$, the arithmetic-geometric mean inequality on the d embeddings and Parseval in each give

```math
\|f\|_{\infty,*}^2
    \ge \#\{v:|v|=k-1\}\,\ell^{-2k/d}
    \gg Z_\ell^n/(d\sqrt n),                                      \tag{7}
```

by (4) and $a\ge1/3$. This tests integral generation, not independence.

### 4. Why every quotient on the other side is small

Equip the simultaneous embedding space of $O^X$ with the Euclidean square norm $\sum_{\sigma,x}|\sigma f(x)|^2$, keeping conjugate coordinates conjugate. Write $\det$ for covolume in the relevant real span and put $\delta=(\det O)^{1/d}\le\sqrt d$ by the power basis. Let $M_U$ be the O-span of the rows $(\zeta^{x\cdot v})_{v\in U}$, and put

```math
e(U)=\log_\ell[O^U:M_U].
```

Only $(\varpi)$ contributes since $M_U\supset\ell^nO^U$, and $\ell O=\varpi^dO$. The Fourier coefficients for $L_U$ form the O-linear dual of $M_U$ under the ordinary row pairing. It contains $O^U$ with index $\ell^{e(U)}$ by elementary divisors locally at $\varpi$. At each embedding the Fourier evaluation scales Euclidean length by $\ell^{n/2}$. Consequently

```math
\Delta(U):=\frac{\det L_U}{\delta^{d|U|}}
                   =\ell^{nd|U|/2-e(U)},\qquad
                   \Delta(U)=\Delta(U^c).
 \tag{8}
```

For the second identity, the Euclidean dual of O is the trace-dual lattice $\omega O$, $\omega=1/\Phi_\ell'(\zeta)$, as conjugation preserves O. This power-basis formula follows by interpolating monomials at the conjugate roots and reading the leading coefficient: the pairings of the two power bases with factor $\omega$ are zero below the antidiagonal, one on it and integral above it. In particular $|N\omega|=\delta^{-2d}$. The orthogonal complement of the real span of $L_U$ is the real span of $L_{U^c}$, since each embedding merely permutes the characters. Its section of the dual of $\Lambda=O^X$ is $\omega L_{U^c}$. The primitive section formula

```math
\det L_U=\det\Lambda\cdot\det(\omega L_{U^c})
```

follows by projecting a basis completing the section basis and dualizing that projection. Multiplication by $\omega$ contributes $|N\omega|^{|U^c|}$. This proves (8); no principal ideal assumption on the class group occurs.

**The worst quotient is equivariant.** Set $L_0=L_{A^c}$. Among nonzero sublattices of its Euclidean dual $L_0^*$ minimize $(\det H)^{1/\operatorname{rk}H}$, taking a minimizer of largest rank. The minima exist by discreteness in the exterior lattices. This H is primitive and unique. Indeed

```math
\det(H_1\cap H_2)\det\big(\operatorname{sat}(H_1+H_2)\big)
                    \le\det H_1\det H_2,
```

by projecting off the intersection and bounding the volume of concatenated bases by the product of their volumes, with determinant one in rank zero. By the rank identity, two minimizers force their saturated sum to attain the minimum too.

Translations of X and multiplication by $\zeta$ are isometries preserving $L_0$, hence H. The kernel of the orthogonal projection on the span of H cuts out in $L_0$ a primitive sublattice invariant under both actions. Its rational span is $K_0$-linear by $\zeta$-invariance, and over $K_0$ the translations split into distinct character lines. The kernel lattice is therefore $L_{A^c\setminus B}$ for some nonempty $B\subset A^c$. By projection duality, the reciprocal of the minimum equals

```math
\left(\frac{\det L_{A^c}}{\det L_{A^c\setminus B}}\right)^{1/(d|B|)}
       =\delta\,\ell^{-n/2+(e(A\cup B)-e(A))/(d|B|)}.
 \tag{9}
```

This argument concerns the actual Euclidean dual, not just quotients already known to be Fourier spaces.

**Controlling the increment.** By the triangular basis on I and (6),

```math
e(A)=\sum_{v\in I}|v|+k .
```

For $A\cup B$ take the greedy independent monomial evaluations over $\mathbf F_\ell$ in degree-lexicographic order, with digits at most d. Their indices form a downward set C of cardinality $|A|+|B|$: all monomials span by interpolation, and a dependency on earlier monomials propagates under multiplication, since reducing $x_i^\ell=x_i$ only lowers degree. All of I occurs, by triangular binomial interpolation on I itself. For $v\in C$ take the following rows of $M_{A\cup B}$:

```math
\left(\prod_i(\zeta^{s_i}-1)^{v_i}\right)_{s\in A\cup B}.
```

After dividing each by $\varpi^{|v|}$ they are independent modulo $\varpi$ by the defining monomial test. Thus $e(A\cup B)\le\sum_{v\in C}|v|$.

We need the **average** weight on $C\setminus I$. For a downward set in the digit box the fraction selected on each weight layer is nonincreasing. Here is a proof. The layer sizes for any number of digits are log-concave with interval support: convolution preserves this property, since the Toeplitz matrices have nonnegative minors of size two by the ratio test and these minors remain nonnegative under matrix multiplication. Start with the uniform one-digit list. Inductively couple uniform points on consecutive layers h and $h+1$ in coordinatewise order. The sum R of all but the last digit has mass proportional to the shorter layer sizes $c_i$ restricted to $[h-d,h]$, so it increases stochastically as the window shifts. The last digit has masses proportional to $c_{h-j}$, $0\le j\le d$, and also increases stochastically by the monotone likelihood ratio from log-concavity, with endpoints moving to the right. Thus the common quantile coupling of R and its successor satisfies $R\le R'\le R+1$; conditional on these values use the induction coupling or identical points. The base case is one digit. This proves the fraction assertion.

Consequently the mean on $C\setminus I$ is at most the mean of the uniform digit sum conditional on being at least k: reweighting by a nonincreasing function cannot increase the mean. This is at most $nd/2+O(1)$, uniformly for $\ell\le n$, since $k\le nd/4$ and the excluded probability is at most $e^{-n/8}$ by the bounded-variable exponential moment bound. Write $b=|B|$. For $b\ge nd/8$ the loss of one extra entry among the $b+1$ entries of $C\setminus I$ costs $O(1)$ per entry. For $1\le b< nd/8$, downward closure gives a sharper bound: no entry can have weight above $k+b$, by following a chain down to weight k. In the latter case $(b+1)(k+b)-k=b(k+b+1)$. In both cases

```math
e(A\cup B)-e(A)\le b(nd/2+O(1)).
 \tag{10}
```

Since $\ell^{1/d}$ is bounded, (9) is at most $C_0\sqrt\ell$ for an absolute constant $C_0$.

### 5. From covolumes to simultaneous small entries

Let $m_0=d|A^c|$, the real dimension of the lattice in (9). By (10) all sublattices of $C_0\sqrt\ell L_0^*$ have covolume at least one. The [reverse Minkowski theorem of Regev and Stephens-Davidowitz, Theorem 1.2](https://arxiv.org/pdf/1611.05979#page=2), gives

```math
\sum_{u\in L_0^*} e^{-\pi s^2\|u\|_2^2}\le3/2,\qquad
         s=10C_0\sqrt\ell\,(\log m_0+2).
```

We need a maximum norm, **not** a bound on Euclidean distance. On any translate of $L_0$ in its span the sum of $e^{-\pi\|x\|_2^2/s^2}$ lies between $1/2$ and $3/2$ times $s^{m_0}/\det L_0$ by the Gaussian Poisson formula: all nonconstant Fourier coefficients together have absolute mass at most half the constant coefficient. Under the normalized weights on that translate, any real linear functional T of Euclidean norm at most one satisfies

```math
\mathbf E e^{uT(x)}\le3e^{s^2u^2/(4\pi)},\qquad
      \Pr(|T(x)|\ge t)\le6e^{-\pi t^2/s^2}.
```

Complete the square for the first inequality, then optimize over u for the second. Apply this to the real and imaginary parts in all embeddings and at all points: the union bound has only $2d\ell^n$ tests, each of norm at most one. Every translate thus contains an element of simultaneous maximum norm $O(\sqrt\ell(n\log\ell)^{3/2})$. By segment subdivision as in §2, the **additive** group $L_{A^c}$ is generated within the same order of width. No archimedean coordinate was discarded.

### 6. Balancing the dimensions

We construct a list $D_0\subset A^c$ of cardinality $|A|$ with a second easy module. Put

```math
m=\lceil nh+4\sqrt n+4\rceil,\qquad
             q=\lceil\log_\ell((\ell-1)(m+1))\rceil .
```

Then $|A|\le1+a^{-k}Z_\ell^n<\ell^m$ by (4), and $d(n-m-q)-1>k$ by (5), since $n/\log n\gg\sqrt n+\log n$ with ratio tending to infinity. Partition the coordinates into m payload positions, q markers and the remaining fixed positions. Divide the payload into $O(\log n)$ blocks whose subunions achieve all sizes $0,\ldots,m$: use $1,2,4,\ldots$ as long as possible and the remaining size if nonzero. Fix a subunion $S_i$ of size i for each i.

Expand $|A|=\sum_i c_i\ell^i$ in base $\ell$. Use $c_i$ distinct marker words for each i, different across all i. Each marker word gives one frequency cylinder: arbitrary entries on $S_i$, zero on the other payload coordinates, and constant digit d in the fixed positions except for a distinguished position of digit $d-1$. The union is $D_0$. It has the required size, misses $\tau$, and all its weights exceed k.

To see small generation of $L_{D_0}$, remove the common character on the fixed positions. In each payload coordinate use the arithmetic basis consisting of 1 and the point indicators at all nonzero entries. It has integral inverse by evaluation and subtraction. Their tensor products $b_J$, with J also encoding the nonzero values, have width one. For each marker frequency the allowed physical functions depend only on the corresponding $S_i$, exactly the span of those basis functions whose nonconstant positions are in $S_i$. Thus the coefficient function of $b_J$ on the marker group may have precisely the marker frequencies allowing J, independently for each J. For an arbitrary list on the marker group the relevant lattice contains the listed characters times $1,\zeta,\ldots,\zeta^{d-1}$. These are a real basis in the simultaneous embedding space of the lattice, each of width one. Ordinary coefficient rounding and subdivision give generating width at most $d\ell^q+1$, polynomial in $n,\ell$. This proves the assertion for $L_{D_0}$.

Let P be the product of symmetric groups permuting each payload block and the undistinguished fixed positions, with all other positions fixed individually. The lists A and $D_0$ are P-invariant. Including singleton blocks there are $O(\log n)$ blocks, so the number of P-orbits on X is at most $(n+1)^{O(\ell\log n)}$ by digit histograms. The constants here are absolute.

### 7. Integer lifts, sign tables and all orientations

On $X\times\mathbf F_2$ with binary variable y use

```math
V=(A\times\{0\})\cup(D_0^c\times\{1\}),\qquad
 V^c=(A^c\times\{0\})\cup(D_0\times\{1\}).
```

Each has half the frequencies. For $L_V$ summing the two y-slices maps onto $L_A$, with section $h\mapsto(h,0)$, since $A\subset D_0^c$. Membership in $L_{V^c}$ is equivalent to both slices belonging to $L_{A^c}$ and their difference to $L_{D_0}$: the sum has spectrum in $A^c$ and the difference in $D_0\subset A^c$. Use the diagonal for the kernel of the difference and $(h,0)$ for its section. This gives small additive generators without dividing by two.

Adjoin $r\in\mathbf F_\ell$ and $s\in\mathbf F_2$. At nonzero r-frequency j use $jV$ with both s-frequencies, where j scales only the X entry. At zero r-frequency take all X and y frequencies with s-frequency zero. Denote the resulting list by U. Its complement uses $jV^c$ and s-frequency one at zero r-frequency. Both are Galois-stable, closed under negation and half-sized. For integer f define

```math
h_s(x,y)=\sum_{r=0}^{\ell-1}f(x,y,r,s)\zeta^{-r},\qquad
 d_s(x,y)=\sum_{r=0}^{\ell-1}f(x,y,r,s).
```

The integer lattice $\Lambda_U$ consists of those f with $h_s\in L_V$ and $d_0=d_1$, by Galois conjugacy. For $\Lambda_{U^c}$ first multiply by $(-1)^s$, then use the same criterion with $V^c$.

For $\Lambda_U$, take $h_0$, sum on y and apply (6). This maps onto O: lift any O-valued section pointwise by $\ell$ integers and repeat the lift on both s-slices. Any additive generating family has an element nonzero under this map modulo $\varpi$. The first two operations enlarge the maximum norm at every embedding by at most $2\ell$. By (7) this forces large width.

For the other side, after the sign change, $h_1-h_0\in\varpi L_{V^c}$ pointwise and spectrally. Generate $(h_1-h_0)/\varpi$ by the small generators u already constructed. Realize $(h_0,h_1)=(\zeta u,u)$ by cyclically permuting the same integer lifts, so the sums match. The remaining equal h functions use identical lifts. A value z in O has a lift of width at most $2\max_\sigma|\sigma z|$: choose one coefficient zero by subtracting a constant from all $\ell$ integer coefficients, and use Fourier inversion on the differences. The remaining kernel has constant values in r and s, and is generated by point indicators in the other variables.

Finally adjoin $Z=\mathbf F_2^b$, admitting every Z-frequency above every allowed character. This just takes independent physical copies and changes neither J. Let b be minimal with $2^b$ at least two more than the larger number of P-orbits on V and $V^c$. Then on

```math
G=X\times\mathbf F_2\times\mathbf F_\ell\times\mathbf F_2\times Z,\qquad
     g=4\ell^{n+1}2^b,\qquad b=O(\ell(\log n)^2)
```

the two lattices, still denoted by $\Lambda_U,\Lambda_{U^c}$, satisfy

```math
J(\Lambda_U)\gg\frac{Z_\ell^{n/2}}{\ell\sqrt d\,n^{1/4}},
          \qquad
          J(\Lambda_{U^c})\le (n\ell)^{O(1)} .
 \tag{11}
```

All constants are absolute.

**Sign tables.** For $e=0,1$ use the list V or $V^c$, respectively. For every P-orbit in that list choose one representative $(v,j)$ and dedicate one physical Z-slice to the sign

```math
(-1)^{jy+es}\left(2\,\mathbf1_{\{r=-v\cdot x-s\}}-1\right)
 \tag{12}
```

with s interpreted as 0 or 1 in the equation. At r-frequency one this supplies exactly $(v,j)$ with both s-frequencies, since $1\pm\zeta\ne0$. This contribution is unique among the slices there, hence nonzero at every Z-frequency. All other nonzero r-frequencies follow by conjugacy. Use two more slices

```math
(-1)^{jy+es}(1-2\mathbf1_{\{x=0\}}),\qquad j=0,1,
```

and fill leftovers with $(-1)^{es}$. The r-average lies at s-frequency e throughout. For each j the dedicated slice supplies every nonzero X-frequency uniquely. At X-frequency zero its coefficient $1-2/\ell^n$ cannot cancel with terms with denominators dividing $\ell$, even after weighting the slices by any binary character. Translation idempotents isolate each frequency, and P supplies its orbit. The translates and permutations of the two signs thus span precisely the two complementary character spaces.

For either sign the differences of the frequencies in this orbit span generate the full dual of G. At zero r-frequency one gets all differences on X, y and Z. At r-frequency one the two s-frequencies give the s direction, and comparison with zero r-frequency then gives r. In particular any two distinct oriented columns of the translate and permutation tables differ: equality would force agreement of all character evaluations up to a common sign, so their ratios would force equality of the underlying labels and then of the signs.

### 8. A common arithmetic realization, including the prime $\ell=p$

We recall the construction with its varying number of blocks to make the field requirements explicit. We need a Galois CM field E of group

```math
\mathcal G=(G\rtimes P)\times\langle c\rangle,\qquad
               c^2=1,\quad H_0=P,
```

with p completely split and c complex conjugation. Choose an odd auxiliary prime $\eta\ne p,\ell$. Take a totally real P-extension F with $p,\eta,\ell$ completely split. For each nontrivial symmetric factor use weak approximation for a monic polynomial split with distinct roots over the reals and the indicated local fields. At fresh primes impose squarefree cycle patterns of a full cycle, a cycle fixing just one letter, and a transposition; for degree two only a transposition is needed. Transitivity and the second pattern give double transitivity, so the conjugates of the transposition generate the full symmetric group. Require the transposition prime to split in the preceding compositum: the normal intersection kills that transposition and hence is trivial. See [Milne 8.23](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=146) and [8.31](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148). Since $\ell$ is totally ramified in $K_0$, $F'=F(\zeta)$ has group $P\times\Delta$, with $\omega:\Delta\to\mathbf F_\ell^\times$ the cyclotomic character.

For each point block, singletons included, and separately for r, take its point field M in F, using $\mathbf Q$ for a singleton, and a fresh rational prime split completely in $F'$. Choose $z\in M(\zeta)$ with valuation one at one place over its dedicated prime and zero at every other place above all dedicated primes. At all places over p and $\eta$ require local $\ell$-th powers, by taking z sufficiently close to one, even when $p=\ell$. Put

```math
a_z=\prod_{\sigma\in\Delta}
                         (\sigma z)^{[\omega(\sigma)^{-1}]}
```

using representatives 1 through d. Then $\tau a_z\equiv a_z^{\omega(\tau)}$ modulo $\ell$-th powers for $\tau\in\Delta$. The point conjugates of these elements are independent modulo $\ell$-th powers in $F'$: at each dedicated prime the point conjugates of z occupy disjoint nonempty sets of places, and the product fills the cyclotomic fibres with nonzero exponents without mixing points.

Adjoin their $\ell$-th roots. The field is Galois over the rationals by the transformation law. Its group over $F'$ is the full $W_0=\mathbf F_\ell^{n+1}$: any proper subspace would fix a nontrivial monomial in the roots, contradicting independence. P lifts by permuting the roots, since their monomials of exponents below $\ell$ form a basis. The preimage of $\Delta$ centralizes $W_0$, because the power in the transformation law cancels the action on roots of unity. This preimage is abelian and has a unique complement to $W_0$ of order d: a lift of a generator has a unique correction to order d since d is invertible on $W_0$. The complement is normalized by the lifted P. Its fixed field is a Galois $W_0\rtimes P$-extension. It is totally real, since complex conjugation belongs to the preimage and has order at most two. Both p and $\eta$ split completely: their decomposition groups in the radical field map into $\Delta$ and meet $W_0$ trivially by the local splitting conditions, hence are contained in this same complement.

Adjoin $b+2$ positive rational square roots and one square root of a negative rational number. Choose radicands with isolated odd valuations at fresh primes split in F, ensuring independence over F; make all local squares at p, the positive ones also local squares at $\eta$, and the negative radicand of valuation one at $\eta$. This is possible by weak approximation, including at 2. The quadratic compositum over F is disjoint from the odd-degree extension over F just constructed. This gives E, with inertia exactly $\langle c\rangle$ at $\eta$.

Let $K=E^{H_0}$, choose $\mathfrak p\mid p$ in E and $\mathfrak p^a=(\gamma)$ with positive integer a, using finiteness of the ideal class group. Here a is a new exponent, unrelated to the digit weight of §1. Set $Q=p^a$. Make each table (12), with its additional slices, an odd sign f on $\mathcal G/H_0$ by extending under c. Form

```math
\Pi_f=\prod_{u\in\mathcal G:\ f(u^{-1}H_0)=1}u\gamma .
```

This algebraic integer is $H_0$-fixed. The complementary selections under c give $\Pi_f\overline{\Pi_f}=N_{E/\mathbf Q}\gamma=Q$, because the CM norm is positive and the prime has residue degree one. With $v_{w\mathfrak p}(Q)=1$, complete splitting gives

```math
2v_{w\mathfrak p}(h\Pi_f)-1=f(w^{-1}hH_0).
 \tag{13}
```

Indeed $u=h^{-1}w$ supplies that prime. With h ranging over G the rows span the prescribed orbit space by §7. Every integral annihilator has even coordinate sum and uses each $w\gamma$ in the unnormalized product exactly half that sum times, so the normalized product is exactly one. Conversely every positive-power relation annihilates these rows. Thus the two signed lattices are $\Lambda_U,\Lambda_{U^c}$ in reverse order, with no residual phase.

The column separation in §7 applies unchanged after powering by (13). Hence every positive power generates K of degree $2g$. Nor can the two positive powers at the same exponent be conjugate: taking w among translations in (13) would identify signed translates of tables with disjoint nonempty spectra. The monic integral minimal polynomials have roots paired to product Q and complex absolute value $\sqrt Q$; at p the product of the g unit roots is the only unit term in the middle coefficient. The [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives the two ordinary isogeny classes over $\mathbf F_Q$, irreducible in every power, hence geometrically simple and never isogenous to one another. Inertia at $\eta$ meets $H_0$ trivially and $\langle H_0,c\rangle$ in order two. Thus the common CM extension $K/K^+$ ramifies over a finite prime. [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) guarantees a principal polarization on a representative of **each** simple class over that same finite field. No endomorphism order is specified.

For any modulus N, saturation and the complementary ranks show that the reduced lattices are mutual annihilators: they pair to zero and their orders multiply to $N^g$. The legwise Fourier transform interchanges the two indicators up to a nonzero scalar. Every labelled flattening therefore has the same rank. For ordinary spectral points, descend the transform over any characteristic-zero ground field exactly as in [the binary paper, §7](the-binary-power-law-at-half-rank.md): in any tensor power expand each local map in a fixed extension basis containing one, then project to the coefficient of one. The number of summands is bounded by the degree of the cyclotomic extension to the power g, independent of the tensor power. Taking roots and repeating with the inverse gives equality. In particular the ordinary two-point Gaussian cut tests on a whole Euclidean flat agree. These are not assertions of integral local isometry at the primes dividing N.

### 9. The two scales

For fixed $\ell$, (11) gives

```math
\log g=n\log\ell+O_\ell((\log n)^2),\qquad
       \log(J_1/J'_1)\ge \tfrac n2\log Z_\ell-O_\ell(\log n)
```

after ordering the pair as in §1. For a dimension budget D take $n=\lfloor L/\log\ell-C_\ell W^2\rfloor$ with sufficiently large fixed $C_\ell$. This proves (3).

For (2), take a prime $\ell$ between $L/W^6$ and $2L/W^6$, possible for large L by Bertrand's postulate, and let $n=\lfloor L/\log\ell-L/W^4\rfloor$. Then $\ell\le n$, the log-dimension overhead in (11) is $O(\ell(\log n)^2+\log\ell)=O(L/W^4)$, and

```math
\log g\le L,\qquad n\log\ell=L-O(L/W^3).
```

All the errors in the log-ratio from (11) are $O(\log(n\ell))=O(W)$. Now $\log\ell=W-6\log W+O(1)$ and the geometric sum gives

```math
\log Z_\ell=\log\ell-\log(2\log\ell)+o(1).
```

Substitution proves the lower bound in (2). This is an envelope up to D, not a statement about every exact dimension. The finite extension needed to principalize $\mathfrak p$ is unrestricted; it does not enter g or the source power.
