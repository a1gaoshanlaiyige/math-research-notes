# The logarithmic loss for abelian translation pairs
## A box of multiplicative orbits and a symmetric first-failure partition

> **导读**　两个关系格如果同时允许同一个有限阿贝尔群在坐标上作正则平移，源幂阈值的最大比值还能离维数的平方根有多近？在维数不超过 $D$ 的同域、同维、正交互补的算术例子中，其对数距离恰是 $\sqrt{\log D\,\log\log D}$ 这个量级。证明给出首常数在 $1/\sqrt2$ 与 $1$ 之间，还不能把它们合为一个。这里的平移对称性是对关系格的假设，不是要求实现它们的整个伽罗瓦群交换。本文为研究稿，未经同行评议。

Write $L=\log D,\ W=\log L$. The [square-root exponent paper](the-square-root-exponent-at-half-rank.md) [H] gave the leading exponent for the largest ratio between source self-product thresholds of two abelian varieties with complementary half-rank relation lattices. Here we determine the **order of the loss in the logarithm** if the lattices admit regular abelian translations. The Galois groups realizing the lower bound need **not** be abelian.

### 1. Statement

Use the hypotheses of [H, §1]: two ordinary geometrically simple principally polarized abelian varieties over a common finite field of characteristic p, dimension $g\le D$, not geometrically isogenous, whose Frobenius powers all generate the same CM field. Orient and label their Frobenius pairs so that the saturated signed relation lattices are mutual orthogonal complements of rank $g/2$. Impose the additional condition that the lattices are invariant under the regular translation action of a finite abelian group of order g on the coordinates. Call the supremum of the ordered ratios $J_1/J'_1$, adjoining 1, $B_p(D)$. Here J is integral generation width in the maximum norm, equivalently the source power for arithmetic Tate generation with linear combinations, cup products and homomorphism pullbacks and pushforwards, as in [H]. The ratio is unchanged by finite field extension.

**Theorem.** Uniformly in p,

```math
\left(\frac1{\sqrt2}+o(1)\right)\sqrt{LW}
       \ \le\ \frac L2-\log B_p(D)\
       \le\ (1+o(1))\sqrt{LW}.
 \tag{1}
```

The right-hand inequality already holds when the translation group has exponent $2\ell$ for an odd prime $\ell$ allowed to vary. In particular **both** inequalities hold with this restriction. We do not identify the leading constant. Both lattices have full rank on the vectors of width one, and the unfiltered relation-code tensors at every modulus have identical labelled cut ranks and ordinary spectral values over characteristic-zero fields, by [H, §§2,8].

Three costs must be controlled together. The narrow box is a Cartesian power of a multiplicative subgroup, so that a permutation group can reach every required frequency from few representatives. The complementary generator bound is proved for **differences of integral coefficients**, not for the raw complex values. Finally, disjoint tagging balances the rank without choosing an ordering of the coordinates that would destroy the symmetry.

### 2. The upper bound on the ratio

Here is the Fourier input, isolating the use of the abelian translation group from any assertion on a splitting field. For a subset U of characters of an abelian group G, stable under Galois action, write $\Lambda_U=\mathbf Z^G\cap\operatorname{span}_{\mathbf C}U$. All saturated translation lattices take this form. By [cyclic primary reduction, §3](cyclic-primary-reduction.md) the maximum of the widths for arbitrary Galois-stable lists on the Sylow subgroups bounds $J(\Lambda_U)$. Indeed at each prime one can separate the coprime factor by integral rational-orbit projectors there; each such orbit has an integral basis of width one on its cyclic quotient. The products of the generators, for all primes, generate integrally since they do so locally everywhere.

For completeness we record a slightly coarser version of the lattice bound that suffices, using only §§4–5 of [Repairing a clipped Gaussian](clipped-gaussian-repair.md) [C] and the reverse Minkowski theorem in [H]. For a primary group $\prod_{i=1}^r C_{P_i}$ with $P_i=q^{a_i}$ decreasing weakly, put

```math
w_a(j)=\frac{\sum_{s=1}^j q^{v_q(s)}}{\varphi(q^a)},
       \quad Z_{q^a}=\sum_{0\le j<q^a} q^{-2w_a(j)},\quad Z_1=1.
```

Then, for group order at most D,

```math
J(\Lambda_U)\le (2+L)^{O(1)}
                             \sqrt{\prod_{i=2}^r Z_{P_i}}.          \tag{2}
```

To verify how (2) follows, group the rational orbits as in [C, §4], by order $q^u$ and first pivot i of that order. Set $v_h=\min(a_h,u-\mathbf1_{h<i})$ for $h\ne i$. The coefficient lattice in each group of orbits, normalized by the column determinant roots $\Delta_j$ of [C, (8)], is stable and has stable dual, in the direct sum of the Euclidean primitive-function spaces of length $q^u$. The spatial evaluation is the sum of one translated entry per column, weighted by $\Delta_j$. Its functional norm in the normalized coordinates is therefore at most

```math
\left(\sum_j\Delta_j^2\right)^{1/2}
                 \le\left(2\prod_{h\ne i}Z_{q^{v_h}}\right)^{1/2}
```

by [C, (9)]. When i is not 1 the factor from h equal to 1 has $v_1\le a_i$, so this is at most $(2\prod_{h\ge2}Z_{P_h})^{1/2}$ by monotonicity in [C, (10)]. Apply the Gaussian translate argument of [H, §5] with dual determinant root at least one, normalizing each of the at most D spatial tests by that functional norm. Both the Gaussian parameter and the square of the extra union-bound factor are $O(2+L)$, since the rank too is at most D. Summing the covering bounds over $O((2+L)^2)$ groups of orbits, including the possible constant, covers the full real space by a sublattice. Subdivision gives (2); there is no integral direct-sum assumption across the groups of orbits.

By [C, (10)], $Z_Q/Q=(1+O(\log t/t))/(2t)$ uniformly for prime powers with $t=\log Q$ large; for each bounded Q greater than one the ratio is strictly less than one. If $T=\log P_1\to\infty$, the maximum of $\log Z_Q/\log Q$ for $1<Q\le e^T$ is at most $1-(1-o(1))\log T/T$, by eventual decrease of $\log t/t$, separating bounded t first. Thus the deficit in the logarithm of the product in (2) compared with L is at least

```math
T+(1-o(1))(L-T)\log T/T .
```

For bounded T the deficit is linear in L. When $T\le\sqrt L/W$ and unbounded the second term dominates $\sqrt{LW}$, and when $T\ge\sqrt L\,W$ the first does. Between them $\log T\sim W/2$ and $T=o(L)$, so the arithmetic-geometric mean inequality gives a deficit at least $(\sqrt2-o(1))\sqrt{LW}$. The polynomial in (2) is negligible and $J'_1\ge1$, proving the left side of (1).

### 3. A narrow box over a large prime

For the construction let $\ell$ be odd, $m\mid\ell-1$, and

```math
d=\ell-1,\qquad K=d/m,\qquad m\sim 2\log\ell,\qquad
    S\subset\mathbf F_\ell^\times\quad\text{the subgroup of order }K.
```

We use $X=\mathbf F_\ell^n,\ A=S^n$, with n tending to infinity. Use the notation of [H] for $O=\mathbf Z[\zeta]$, $\zeta=e^{2\pi i/\ell}$, $\varpi=1-\zeta$, and the O-valued functions $L_U$ with allowed spectrum U. Set

```math
B=n(K-1).
```

The following statements concern O-valued intermediate lattices, not yet the integer examples.

**Obstruction.** There is a surjection $L_A\to O$ such that any h whose image is nonzero modulo $\varpi$ satisfies

```math
\frac1{d|X|}\sum_{\sigma,x} |\sigma h(x)|^2\ \ge\
                              K^n\ell^{-2B/d}.
 \tag{3}
```

Here $\sigma$ ranges over all embeddings. To prove it, write $h=\sum_{v\in A} c_v\chi_v$. In one coordinate order the nodes $\zeta^s,\ s\in S$ arbitrarily. Replace the value rows $z^j$, $0\le j<\ell$, at these nodes by the monic Newton polynomials, using an arbitrary completion of the node order. This is unitriangular; rows of degree at least K vanish on the selected nodes. The row of degree i below K has $\varpi^i$ as a common factor up to a unit, and after division its diagonal is a unit. Thus in one dimension the dual column for the last row has entries

```math
\frac1{\prod_{s'\in S,\ s'\ne s}
                                        (\zeta^s-\zeta^{s'})},
```

by Lagrange interpolation. The earlier dual columns have denominators dividing $\varpi^i$ for their respective degrees i, by the triangular calculation. Tensor the bases over n coordinates. Use as the map the last row pairing of the tensor evaluation matrix with the vector c of Fourier coefficients. Integral values of h mean precisely integral pairings with all these rows, so the map is onto. When the last pairing is a unit at $\varpi$, every $\varpi^B c_v$ is nonzero modulo $\varpi$: only the all-last column can contribute and its entries all have the exact denominator. Taking the arithmetic-geometric mean over embeddings, then summing over v by Parseval, proves (3).

**Small complementary generators.** For $z\in O$ use the coefficient-difference norm

```math
|z|_{\rm c}=\max_{j\in\mathbf F_\ell}|T_j(z)|,\qquad
       T_j(z)=\frac1\ell\operatorname{Tr}((\zeta^j-1)z).
 \tag{4}
```

If $z=\sum_r b_r\zeta^{-r}$, the integers $T_j(z)=b_j-b_0$ give another lift of z. In particular this is a norm on the real simultaneous embedding space, and multiplying by a power of $\zeta$ enlarges it by at most a factor of two. In the Euclidean metric summing over all d embeddings each $T_j$ has norm at most $2\sqrt d/\ell$. We use the maximum of (4) over physical entries.

Consider any box $U=\prod_i U_i$ with $1\le |U_i|\le K$, allowing also additional unrestricted coordinates. The lattice $L_{U^c}$ is generated in this norm within

```math
O\big((n\log\ell)^{3/2}\big).
 \tag{5}
```

Drop unrestricted frequency coordinates for this assertion: they give independent physical copies. Write N for the number of restricted coordinates and $C_0=\prod_i[0,|U_i|-1]$ for their digit box. Recall $e(U)=\log_\ell[O^U:M_U]$ for the span of Fourier evaluation rows. The triangular argument just given yields $e(U)=\sum_{v\in C_0}|v|$, using digit sum. For any nonempty $B_0\subset U^c$, form the standard monomial set C on $U\cup B_0$ as in [H, §4] by greedy degree-lexicographic independence over $\mathbf F_\ell$. It contains all of $C_0$: on U reduce using the monic vanishing polynomial in each coordinate, strictly lowering degree on every necessary reduction; the monomials in $C_0$ are independent there. Also C is downward closed, and the difference-row bound gives $e(U\cup B_0)\le\sum_{v\in C}|v|$.

Partition $C\setminus C_0$ according to the first coordinate i outside its interval in $C_0$. Each part is a downward set within a rectangular grid: previous digits are restricted to their original intervals, the i-th lies in $[|U_i|,d]$, and subsequent digits are unrestricted. In each coordinate the mean cannot exceed the corresponding grid mean, by averaging over lines parallel to that coordinate, since each nonempty line is an initial segment. Thus every part has mean digit sum at most $Nd/2+K/2$. It follows that

```math
e(U\cup B_0)-e(U)\le |B_0|(Nd/2+K/2).
```

By the worst-quotient identity [H, (9)], every sublattice of the Euclidean dual of $L_{U^c}$ has determinant root at least $1/(\sqrt d\,\ell^{K/(2d)})\gg1/\sqrt\ell$. The implied constant is absolute for $m\sim2\log\ell$. Apply [H, §5] with the real tests (4). The loss $\sqrt\ell$ in the Gaussian parameter is cancelled by their norms, and the logarithms of both the rank and the number of tests are $O(n\log\ell)$. Subdivision proves (5).

### 4. A symmetric partition with integral multiplicities

Put

```math
H=\operatorname{lcm}(1,\ldots,n).
```

Then $\log H=O(n)$: for even arguments $H(2t)/H(t)$ divides $\binom{2t}t$, by the carry at any prime power in $(t,2t]$, of which there is at most one for each prime. Iterate at powers of two. For $0\le j<n$ we have

```math
(n-j)\binom nj=n\binom{n-1}j\mid H.
```

Indeed for a prime q, the floor sum for $v_q\binom{n-1}j$ has at most one unit per power $q^a\le n$, and none when $q^a\mid n$, since $n-1\equiv-1\bmod q^a$.

Use binary marker frequencies consisting of two n-bit vectors and q extra bits, where $q=\lceil\log_2((m+2)H+1)\rceil$. Let M be the binary marker group with its usual self-identification. In $X\times\widehat M$ make a list $\mathcal A$ by assigning different markers to the following boxes:

1. H copies of A, with both n-bit words zero.
2. Choose a subset Y of j positions, a position $i\notin Y$, and one of the m sets partitioning $\mathbf F_\ell\setminus S$: the singleton zero or one of the other multiplicative cosets of S. Require values in S on Y, in that chosen set at i and arbitrary values elsewhere. Include $H/((n-j)\binom nj)$ copies, with n-bit words $\mathbf1_Y$ and $\mathbf1_{\{i\}}$. Use the extra bits to encode the chosen set and copy index independently of the named positions.

Take another list $\mathcal D$ with H copies of the whole X at distinct unused markers with both n-bit words zero. All tags fit by the definition of q. Then

```math
\mathcal A\cap\mathcal D=\varnothing,\qquad
                  |\mathcal A|=|\mathcal D|=H\ell^n.              \tag{6}
```

Indeed in each ordering of the n coordinates, a point of X either belongs to A or first fails membership in S at some i, with earlier set Y. A uniform ordering gives that particular $(Y,i)$ probability $1/((n-j)\binom nj)$. Average the partition and multiply by H. Ordering once and keeping the resulting partition would not have the symmetry used below.

The two lists are invariant under $P=S^n\rtimes\mathfrak S_n$, with independent coordinate multiplications by S and simultaneous permutation of the coordinates of X and both n-bit words; the extra bits stay fixed. The contragredient action on physical variables gives the same available group of scalings and permutations. On $X\times\widehat M$ the number of orbits is at most

```math
2^q\binom{n+4(m+1)}{n}.
 \tag{7}
```

Each coordinate contributes a coset or zero and two marker bits; only their histogram matters once the extra bits are fixed.

**Integrality across markers.** The O-valued lattices for $\mathcal A^c$ and $\mathcal D$ are generated in (4) at width $O(|M|+(n\log\ell)^{3/2})$. For the former, each marker frequency has an X-list either full or complementary to one of the boxes of §3. For the latter it is full or empty. Multiplying a function by $|M|$ separates the marker frequencies into integral O-valued pieces by binary Fourier inversion, allowing (5) or point indicators with coefficients from the cyclotomic power basis. Conversely multiplying by $|X|$ separates the X-frequencies. Each then allows an arbitrary binary list on M. Expand its O-valued coefficient function in the cyclotomic power basis over the integers. Each integer coefficient function has this same binary restriction because the binary Fourier sums are rational linear combinations. On M the allowed characters themselves span the real space, so coefficient rounding and subdivision give integer generators of width at most $|M|+1$. Multiplying each by a power of $\zeta$ at any entry still has (4) bounded by that width. The two constructions together generate, since $|X|$ and $|M|$ are coprime. The Bézout coefficients are not part of the width.

### 5. The two integer lattices

On $X\times M$ add a binary variable y and use

```math
V=(\mathcal A\times\{0\})\cup(\mathcal D^c\times\{1\}).
```

It has half the frequencies by (6). Its complement uses $\mathcal A^c,\mathcal D$. As in [H, §7], summing the two physical y-slices maps $L_V$ onto $L_{\mathcal A}$, with section $h\mapsto(h,0)$. On the opposite side the two slices belong to $L_{\mathcal A^c}$ and their difference belongs to $L_{\mathcal D}$, which suffices by (6). The section for the difference and the diagonal for the kernel preserve the preceding bound exactly.

Add $r\in\mathbf F_\ell$, $s\in\mathbf F_2$. At r-frequency $j\ne0$ the new list U allows $jV$ with both s-frequencies, scaling just the X entries; at r-frequency zero take all X, marker and y frequencies with s-frequency zero. Its complement uses $jV^c$ and s-frequency one at zero r-frequency. Both half-sized lists are Galois-stable. For an integer function f put

```math
h_s=\sum_r f(\cdot,r,s)\zeta^{-r},\qquad
           d_s=\sum_r f(\cdot,r,s).
```

Membership in $\Lambda_U$ is exactly $h_s\in L_V,\ d_0=d_1$, and for $\Lambda_{U^c}$ use $V^c$ after multiplying by $(-1)^s$.

Apply to $h_0$ the sum on y and the **unnormalized** projection to one of the H markers for A, then the test modulo $\varpi$ of §3. This composite is nonzero: place the last dual column there, multiplied in the physical marker variable by the corresponding marker character; use the y-section and lift pointwise by integers in r, identically for both s. The projection factor $|M|$ is a unit at $\varpi$. So in any additive generating family some f passes this test. For each fixed x, if the lifted integer coefficients after the two sums are $b_r$, then $|b_r|\le2|M|\|f\|_\infty$. By omitting the trivial frequency in Parseval on the r variable,

```math
\frac1d\sum_{\sigma}\left|\sum_r b_r\sigma(\zeta^{-r})\right|^2
                           \le\frac{\ell^2}{d}(2|M|\|f\|_\infty)^2 .
```

By (3),

```math
J(\Lambda_U)\gg \frac{K^{n/2}\ell^{-B/d}}{|M|\sqrt\ell}.
 \tag{8}
```

The square root in the denominator, rather than $\ell$, uses the embedding average.

On the other side $(h_1-h_0)/\varpi$ is integral and in $L_{V^c}$. Use the generators u just constructed for this quotient; pairs $(\zeta u,u)$ are realized by cyclically permuting the lifts (4) between the s-slices, preserving the sums. Remaining equal h functions are generated by identical lifts, and the kernel is constant in r and s, hence generated by point indicators in the other variables. Undoing the sign gives

```math
J(\Lambda_{U^c})\ll |M|+(n\log\ell)^{3/2}.
 \tag{9}
```

### 6. Signs and the common CM field

Use a last binary group Z, with order the smallest power of two at least $1+2^{q+1}\binom{n+4(m+1)}n$. Use every Z-frequency over each of the two preceding lists, simply taking independent copies in the physical coordinates. The thresholds do not change. The translation group is now

```math
G=X\times M\times\mathbf F_2\times\mathbf F_\ell
                                  \times\mathbf F_2\times Z ,
       \qquad g=4\ell^{n+1}|M||Z| .
```

Take $e=0,1$ and the corresponding V or $V^c$. For each P-orbit in that list use one Z-slice with representative $(v,\beta,j)$ and sign

```math
(-1)^{\beta\cdot w+jy+es}
                     \left(2\mathbf1_{\{r=-v\cdot x-s\}}-1\right),
             \qquad w\in M,
```

interpreting s in the equation as 0 or 1. There are enough slices by (7). One more slice uses

```math
(-1)^{es}\left(1-2\mathbf1_{\{(x,w,y)=(0,0,0)\}}\right).
```

Fill leftovers with $(-1)^{es}$. At r-frequency one each chosen representative occurs uniquely with both s-frequencies since $1\pm\zeta\ne0$, and hence occurs at every Z-frequency. Conjugacy and P give all required nonzero r-frequencies. At r-frequency zero the extra slice gives every $(x,w,y)$-frequency at s-frequency e; its coefficients have $\ell$-valuation $-n$, whereas all other contributions have valuation at least $-1$. Thus no binary Z-transform cancels them. The orbit spans under translations and P are the prescribed complementary character spaces. Their frequency differences generate the full dual group separately: use the zero r-frequency slice for X, M, y and Z, then the two s-frequencies over one nonzero r-frequency and comparison with zero. This separates the oriented columns in all powers as in [H, §7].

For clarity we give the group realization, as its order can be much greater than the dimension. Fix an odd prime $\eta\ne p,\ell$. Start with a totally real $\mathfrak S_n$-extension of the rationals split at p and $\eta$, by the polynomial approximation argument in [H, §8]. We use [Fehm–Legrand, Theorem 1.2 and §2.3](https://arxiv.org/pdf/2011.07536#page=1) twice, at primes $p,\eta,\infty$:

1. Solve the split embedding problem $P\to\mathfrak S_n$, whose kernel is the abelian group $S^n$.
2. Solve $G\rtimes P\to P$, again split with abelian kernel G.

Here P acts as in §4 on the first two factors of G and trivially on the others. Both steps keep the prescribed primes split, including the real place. The theorem does not require that p be coprime to the group order. Adjoin a square root of a negative rational number locally square at p and of valuation one at $\eta$, possible by weak approximation even at $p=2$. The resulting Galois CM field E has group $\mathcal G=(G\rtimes P)\times\langle c\rangle$, with c complex conjugation, p completely split and inertia at $\eta$ equal to $\langle c\rangle$.

To spell out the passage to varieties, principalize one positive power $\mathfrak p^a=(\gamma)$ of a prime above p in E. Extend each sign f oddly under c from G to $\mathcal G/P$. Use $Q=p^a$ and

```math
\Pi_f=\prod_{u\in\mathcal G:\ f(u^{-1}P)=1}u\gamma.
```

As in [H, (13)], the conjugate slope signs are $f(w^{-1}hP)$ at $w\mathfrak p$ on $h\Pi_f$. The product with its complex conjugate is Q. Every integral annihilator has even sum and uses each conjugate of $\gamma$ half that sum times, so no torsion phase intervenes. The two signed lattices in reverse order are exactly the complementary lattices above. The column test implies that every positive power generates $E^P$ of degree **$2g$**, independent of $|P|$ and a. The disjoint nonempty Fourier supports prohibit conjugacy between the two tables even after such powering. The unique unit term of the middle coefficient gives the [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5). Hence both isogeny classes are geometrically simple and never isogenous to each other. Inertia c is nontrivial on $E^P$ but trivial on $E^{\langle P,c\rangle}$, giving finite ramification over the maximal real subfield. [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) therefore gives principal polarizations on representatives of both classes over the same field.

### 7. The dimension budget

For large D set

```math
n=\left\lfloor 2\sqrt{L/W}\right\rfloor,\qquad
 T=\frac{L-n\sqrt W}{n+1},\qquad m=\lceil2T\rceil .
```

Take a prime $\ell\equiv1\bmod m$ between $e^T/2$ and $e^T$. This follows by subtracting the two estimates in [Thorner–Zaman, §1.2, Siegel–Walfisz range](https://arxiv.org/pdf/2108.10878#page=3), with modulus bounded by the square of the logarithm. We use no effective threshold. Then $\log\ell=T+O(1)$, $T\sim\tfrac12\sqrt{LW}$, $m/n\asymp W$, and

```math
\log|M|=O(n+\log m),\qquad
  \log|Z|=O(n+\log m+n\log(1+m/n))=O(n\log W).
```

In particular $\log g\le L$ for all sufficiently large D, and $L-\log g=O(n\sqrt W)=o(\sqrt{LW})$. Choosing n first avoids an uncontrolled loss of one full factor $\ell$.

Finally $B/d\le n/m$, $\log K=\log\ell-\log m+O(1/\ell)$, and $\log J(\Lambda_{U^c})=O(n+\log(n\log\ell))$. By (8) and (9) the logarithmic deficit in our ordered ratio is at most

```math
\begin{aligned}
 \frac L2-\log\frac{J(\Lambda_U)}{J(\Lambda_{U^c})}
   &\le \tfrac12\big(L-(n+1)\log\ell\big)
          +\log\ell+\tfrac n2\log m+O(n+\log m)\\
   &=(1+o(1))\sqrt{LW},
 \end{aligned}
```

since $\log m\sim W/2$. This proves (1). The loss from the extra r-coordinate and the lifting factor in (8) together contributes one $\log\ell$; dropping either without a different integrality argument would give an unjustified stronger constant.
