# Quartic characters at half rank
## A non-squarefree translation group and the exponent for divisors of 420

> **导读**　四次根的局部差分权从等步进改成 0、1、3、4。由此，平移标签群指数整除 420 的互补半秩格，最大源幂比的精确幂指数为 ½log₄(27/16)≈0.188722。下界只用指数四；即使在任意指定特征下同时要求普通、几何单、主极化、同域和所有正幂，也能保住这个指数。本文为研究稿，未经同行评议。

For complementary translation lattices, powers of a prime change not only the size of the alphabet but the costs of adjacent Fourier levels. For the cyclic group of order four those costs are $1,2,1$, and integral lifting has to treat the two nonprimitive layers simultaneously. This gives a larger exponent than for all squarefree translation exponents dividing 210, even though four is a smaller alphabet than five or seven.

### 1. Statement

Use [The fifth-root power law](the-fifth-root-power-law-at-half-rank.md) [F], §1 for notation. Thus $\Lambda_U$ is the saturated lattice of integer functions on a finite abelian group G with spectrum in the Galois-stable set U. The threshold J is the least positive integer j such that functions of maximum norm at most j generate the lattice over the integers. For a signed Frobenius relation lattice at extension degree t, this is the source self-product threshold $J_t$ of [the signed-count criterion](quadratic-extension-amplification.md), §1. It is distinct from t.

For primes l let $\alpha_l=\tfrac12\log_l\sum_{i=0}^{l-1}l^{-2i/(l-1)}$, and set

```math
\alpha_4=\tfrac12\log_4(1+1/2+1/8+1/16)
          =\tfrac12\log_4(27/16)=0.188721\ldots.
```

In increasing order the values for $2,3,5,7$ lie respectively in $(0.160,0.161),(0.167,0.168),(0.178,0.179),(0.187,0.188)$.

**Theorem.** For any abelian G of order g and exponent dividing 420, one has

```math
J(\Lambda_U)\ll\sqrt{\log(4g)}\,g^{\alpha_4}.
 \tag{1}
```

For every prime p and all sufficiently large n take

```math
G=(\mathbf Z/4)^{n+1}\times\mathbf F_2^7,\qquad
           g=128\cdot4^{n+1},\qquad k=3\lfloor 2n/9\rfloor.
```

Over a common finite field of characteristic p there are two ordinary geometrically simple principally polarized abelian varieties of dimension g with all the following properties.

* Every positive power of each Frobenius generates the same CM field, and the varieties are not isogenous after any extension.
* Their signed relation lattices are complementary lattices $\Lambda_U,\Lambda_{U^c}$ of rank $g/2$, unchanged under all extensions. Each has a full independent set of width-one relations.
* At every modulus the indicators of the whole reduced relation lattices have identical labelled cut ranks and identical ordinary tensor spectral points in characteristic zero.
* For every extension degree t their source thresholds satisfy

```math
J'_t=1,\qquad J_t\gg g^{\alpha_4}/(\log g)^{1/4}.
 \tag{2}
```

It follows as in [F] that the maximum ratio for complementary half-rank lattices in dimensions at most D has logarithm $\alpha_4\log D+O(\log\log D)$, also with the indicated arithmetic restrictions at any fixed p. The lower bound in fact uses exponent four only. The exponent restriction in (1) is on the group indexing the characters, not on a Galois closure.

### 2. Weighted differences and the upper bound

Write $i=\sqrt{-1},\ \pi=1-i,\ O=\mathbf Z[i]$. On quartic digits define

```math
w(0)=0,\qquad w(1)=1,\qquad w(2)=3,\qquad w(3)=4.
```

For $0\le j\le3$, put $P_j(z)=\prod_{a=0}^{j-1}(z-i^a)$. At any fourth root the value is divisible by $\pi^{w(j)}$ and $P_j(i^j)$ is that power times a unit. Indeed a nonzero difference between fourth roots has valuation one for an odd exponent gap and two for a gap of two, and a pair of consecutive nodes includes both parities.

For $G_2=(\mathbf Z/4)^a\times\mathbf F_2^b$ use the row module of [F, §2]. In each quartic coordinate, replace the evaluations of $1,z,z^2,z^3$ by those of $P_0,P_1,P_2,P_3$, a unitriangular change. In each binary coordinate use $1,z-1$, of weights zero and two. Row weights add and give lower bounds on divisibility. Consequently the pivot exponents satisfy

```math
\sum_j 2^{-e_j}\le (27/16)^a(5/4)^b .
```

Indeed the module contains $|G_2|O^U$; modulo $\pi^{h+1}$ the scaled pivots of exponent at most h are independent in the subspace killed by $\pi$, while only the product rows of weight at most h are needed to generate. This gives the same counting inequality as [F, (3)]. Backwards unbiased rounding in the dual cosets of $\pi^{-e_j}O$, followed by twice the real part as in [The exponent-six power law](the-exponent-six-power-law-at-half-rank.md), §2, gives the bound

```math
J(\Lambda_U)\ll \sqrt{\log(4|G_2|)}
                        (27/16)^{a/2}(5/4)^{b/2}.
```

For the odd primary groups use the fixed-prime argument of [F, §2], also at seven. Their contributions combine by the same maximum argument: multiply by the size of the complementary primary factors, expand there in characters, use the coprime-conductor splitting of allowed fibres and apply Bézout. All conductors divide 420. This proves (1).

### 3. The missing boundary layer

Take $X=(\mathbf Z/4)^n$, write $\chi_v(x)=i^{v\cdot x}$, and put $w(v)=\sum_j w(v_j)$ with each digit read in $\{0,1,2,3\}$. Write $\mathbf j$ for a constant digit vector. Addition of frequencies is modulo four. Let

```math
q=\lceil\log_2((n+1)^6)\rceil,\quad Q_*=q+6,\quad L=20Q_* .
```

Assume $k>200Q_*$ and $n-k>100Q_*$. Partition the coordinates into blocks of sizes $k/3,n-k/3$, acted upon by their product P of symmetric groups. Use the vectors a and u having respective pairs of constant digits $(2,0)$ and $(1,2)$ on these blocks. Set

```math
\begin{aligned}
    I&=\{v:w(v)<k\text{ or }\#\{j:v_j\ge2\}\le L\},\\
    A&=I\cup\{\mathbf3\},\qquad D=u+(I\cup\{a\}),\qquad B=D^c.
 \end{aligned}                                                       \tag{3}
```

Both I and $I\cup\{a\}$ are downward closed. A and D are disjoint with equal size. In fact in the second block a vector in $I\cup\{a\}$ has at most $k/3$ digits at least two. Adding two there gives at least $n-2k/3>L$ such digits, hence weight at least $3n-2k>k$. The unique preimage $\mathbf3-u$ has two on the first block and one on the second. It is neither in I nor equal to a.

For an arbitrary list F write $L_F$ for the O-valued functions on X with spectrum F or a subset thereof. The normalized products

```math
B_v(x)=\prod_j\frac{P_{v_j}(i^{x_j})}{P_{v_j}(i^{v_j})}
```

are an integral basis by triangular evaluation. Their leading coefficients at v are units times $\pi^{-w(v)}$. The expansion of $\chi_{\mathbf3}$ has coefficient a unit times $\pi^{w(v)}$ at each $B_v$, by the reciprocal divided-difference identity in [F, §4], since $i^{3x}=1/i^x$. For $h=\sum c_v\chi_v\in L_A$ this gives a surjection

```math
h\longmapsto\pi^k c_{\mathbf3}\in O.       \tag{4}
```

Indeed the coefficient at $B_a$ sees only the exceptional frequency. Conversely remove all terms indexed by I from the product expansion of $\chi_{\mathbf3}$ and divide by $\pi^k$.

If (4) is nonzero modulo $\pi$, then $\pi^k c_v$ is integral and nonzero at every $v$ with $w(v)=k-1$ and more than L digits at least two. The only contributions at $B_v$ are then the two terms indexed by v and $\mathbf3$, both times $\pi^{k-1}$ and units. By Parseval

```math
\|h\|_\infty^2\ge
       2^{-k}\#\{v:w(v)=k-1,\ \#\{j:v_j\ge2\}>L\}
                   \gg (27/16)^n/\sqrt n .                         \tag{5}
```

The probabilities proportional to $2^{-w(j)}$ are $(16,8,2,1)/27$ with mean weight $2/3$. Choosing counts of two and three within $\sqrt n$ of their expectations, the counts of one and zero are forced within $O(\sqrt n)$ of theirs. Each such multinomial probability is $\gg n^{-3/2}$ by Stirling, and there are $\gg n$ choices, all outside the cap.

### 4. Small Gaussian integers on the complementary side

Call a Gaussian integer small if its real and imaginary parts both have absolute value at most two. This is exactly the condition for an expression $\sum_{r=0}^3 t_ri^{-r}$ with every $t_r=0,\pm1$.

On a downward closed list use the following basis. At digits two and three use the normalized one-variable Newton functions, with values

```math
(0,0,1,i),\qquad (0,0,0,1)
```

in order of the inputs. Their means are units times $\pi^{-3},\pi^{-4}$, respectively. At all the positions with digit one use **one alternating word** as in [F, (4)–(6)], now with $\zeta=i$. For clarity the matrices and form are

```math
R=\begin{pmatrix}i&1\\0&1\end{pmatrix},\qquad
       S=\begin{pmatrix}1&0\\-i&i\end{pmatrix},\qquad
       H=\begin{pmatrix}1&(i-1)^{-1}\$-i-1)^{-1}&1\end{pmatrix}.
```

 Read these positions in any order as the exponents of \(R,S,R,S,\dots$. Take row one, column two for final R or column one for final S; use one for the empty word. Both matrices preserve H, so every entry of a product has absolute value at most $\sqrt2$ by Cauchy–Schwarz since the diagonal of $H^{-1}$ is two. If there are t letters, the constant and leading coefficients are each units times $\pi^{-t}$: use
$M^x=1+(i^x-1)(M-1)/(i-1)$ with 1 the identity. As in [F], the alternating products of the rank-one differences have the chosen cross entry a unit, while the constant matrices have just one nonzero column each.

Multiply the word and the remaining factors and normalize by a Gaussian unit to make the mean $\pi^{-w(v)}$. Call the result $b_v$. Each has real and imaginary parts at most one in absolute value. Its frequencies are coordinatewise at most v, and the ratio to the leading Newton coefficient at v is a unit. Triangular change of basis therefore gives an O-basis of any downward closed list. This proves small generation of $L_D$ by the shift in (3).

To treat $A^c$, reflect and translate frequencies by $v\mapsto\mathbf3-v$, preserving smallness. Since $w(3-j)=4-w(j)$, this gives $J_0\setminus\{0\}$ for

```math
J_0=\{v:w(v)\le4n-k,\ \#\{j:v_j\le1\}\ge L+1\}.
```

On this downward closed list before removal of zero, mean zero means that coefficients of the $b_v$ satisfy the single equation $\sum_v a_v\pi^{-w(v)}=0$. Eliminate the highest weight j, whose coefficients have sum divisible by $\pi$. Differences at the same weight are small without any adjacency restriction. For a remaining $\pi$-multiple at that weight we need only **one** representative v having some digit one. Such a representative always exists: use $j=4r+s,\ 0\le s<4$, with r threes and s ones, replacing one three by four ones if $s=0,\ j>0$. At most $r+3\le n-k/4+3$ positions are occupied.

Change just the last exponent of this representative's alternating word from x to $x+1$, keeping the same normalization. The original minus the altered function has zero mean, with top coefficient $\pi$ times the original top coefficient. Its values are small by the triangle inequality on each real and imaginary component. Lower terms have strictly lower weight. This finishes the descent to zero. Multiples by powers of i preserve smallness, so the generators are additive as well as O-linear.

### 5. Matching both nonprimitive layers

As in [F, §5] take the list

```math
V=(A\times\{0\})\cup(B\times\{1\})
```

on X and a binary variable y. It occupies half the frequencies there. $L_V$ maps onto $L_A$ by summing both y-slices, with section $h\mapsto(h,0)$ since $A\subset B$. On the complementary side both slices lie in $L_{A^c}$ with difference in $L_D$. The diagonal and the section for that difference give small-valued generation by §4. This is an integral decomposition.

Adjoin a quartic variable r and a bit s. Use the following frequencies for U before the final replication:

```math
\begin{array}{c|cc}
   r\text{-frequency}&(x,y)\text{-frequencies}&s\text{-frequencies}\\\hline
          1 &V&0,1\\
          3 &-V&0,1\\
          0,\ 2 &\text{all}&0 .
 \end{array}
```

The complementary list uses $V^c,-V^c$ and s-frequency one only on the last row. The two lists are Galois-stable and each takes half the space. For an integral function f put

```math
h_s=\sum_{r=0}^3 f(x,y,r,s)i^{-r},\qquad
 d_{a,s}=f(x,y,a,s)+f(x,y,a+2,s),\qquad a=0,1 .
```

Membership on the first side means $h_s\in L_V$ and

```math
d_{0,0}=d_{0,1},\qquad d_{1,0}=d_{1,1}.    \tag{6}
```

Indeed the equalities of sum and difference of the two d values are equivalent to the two equalities in (6) over the integers. For the complementary side multiply f by $(-1)^s$, and use $L_{V^c}$ in the same test.

On the hard side take $h_0$, sum in y and apply (4). The image contains one, by the section followed by arbitrary integral lifts repeated identically for both s. Thus every generating set must include a vector giving a nonzero output modulo $\pi$. The maximum norm in (5) is at most eight times its input width, giving (2).

On the easy side (6) means that both real and imaginary parts of $h_1-h_0$ are even. Thus $(h_1-h_0)/2$ is in $L_{V^c}$. Generate it by small-valued functions u; lift each pair $(-u,u)$ by a width-one lift of u and the permutation $r\mapsto r+2$ in the other slice. Both constraints (6) hold. The remaining equal h functions have identical width-one lifts on the two slices for each small generator. Finally a residual with both h functions zero has its values constant within each parity of r and identical between the two s-slices, hence is generated by point indicators on $(x,y,r\bmod2)$. This proves $J'=1$.

For independence alone, real characters and the real and imaginary parts of one character per nonreal pair suffice. Their values are zero or $\pm1$.

### 6. Sign tables on 32 additional labels

Adjoin $Z=\mathbf F_2^5$ with all frequencies on both sides. This simply replicates both lattices as direct sums, preserving J. We give signs whose translates and P-orbits span precisely the two spectra, still denoted by U and $U^c$.

The three regions needed up to shifts, reflections and extra singletons are

```math
I,\qquad J_0\setminus\{0\},\qquad
                   J_0\setminus\{\mathbf3-a\}.
```

The second gives $A^c$ after reflection about $\mathbf3$; the third gives B after that reflection and translation by u. Each region is covered up to P by at most six fourth-root-valued functions of x, with distinct coefficient valuations as follows.

An orbit is specified by six counts, those of each nonzero digit in each of the two blocks. Assign it to one of six types; give them distinct address lengths $l=q+1,\ldots,q+6$. If a count of threes or twos in either block exceeds $2Q_*$, use the first such digit and block in a fixed order (four types). Otherwise there are at most $8Q_*$ digits at least two, so either zero or one occurs more than $2Q_*$ times in the first block; choose the first such digit (two further types).

Fix l individual positions in that block for the type. Each representative of an assigned orbit is chosen with that digit on all addressed positions. Use their **parities** as address map $T:X\to\mathbf F_2^l$. Its dual shifts the addressed digits independently by two. In the first four types this weakly decreases both w and the count of digits at least two. In the last two types the new count is at most $9Q_*$ and the weight at most $n+27Q_*$, satisfying the requirements of I and $J_0$. The excluded points are blockwise constant, and an unaddressed occurrence of the chosen digit remains. Hence a coset cannot hit an excluded point: if its addressed pattern originally disagrees the unaddressed occurrence still disagrees, and if it agrees the original mismatch must be off the addresses.

The selected cosets are disjoint within the type, since representatives agree on the addressed positions. For a nonempty type, if the number of representatives is odd, add one filler: flip the required parity at the first address relative to the pattern, choosing zero or one there, put zeros on all other addresses and a single one outside. This coset is new, misses zero, and has weight at most $4Q_*+1$ throughout. Assign the $2^l$ addresses to these representatives with positive odd multiplicities. There is room by the definition of q. Evaluate $\chi_{v(w)}(x)$ where $Tx=w$. The normalized coefficient at $v+T^*\tau$ is

```math
2^{-l}\sum_{w:v(w)=v}(-1)^{\tau\cdot w},
```

of valuation $-2l$ at $\pi$. Reflections and character translations implement the required changes to the lists.

For side $e=0,1$ corresponding to $U,U^c$, target y-frequency j with an addressed function $i^{L(x)}$. Use two signs, one for each $\delta=0,1$:

```math
(-1)^{jy+es}\big(2\mathbf1_{r=-L(x)+2\delta s}-1\big).
 \tag{7}
```

At r-frequency one the coefficient is $i^{L(x)}/2$ times the binary character with frequencies $j,e+\delta$. At three it is the conjugate. At r-frequency zero or two the s-frequency is e, as required. Use these two signs also for the isolated character of A or D. With at most six addressed functions per y-frequency this costs at most 26 slices. Add four signs

```math
(-1)^{jy+es+br}(1-2\mathbf1_{x=0}),\qquad j,b\in\{0,1\}.
```

These supply the two nonprimitive frequencies $0,2$. Fill all remaining Z-slices with copies of a sign (7) based on a **single character already covered** by a nonempty addressed support, not the isolated point.

The Z-transform cannot cancel the addressed primitive coefficients: before the common factor $1/2$, distinct address lengths have distinct negative valuations, and the fillers have valuation zero. The isolated point has one channel per s-frequency. For the nonprimitive layers a separate check is needed. At r-frequency zero (7) is constant in x. At two its dependence on x is $(-1)^{L(x)}/2$, which uses only the parities of x, even after the shifts and reflections, since all address maps use only those parities. Thus denominators in its normalized x-transform divide $2^{n+1}$. The added point signs have x-coefficients $-2/4^n$ at every nonzero frequency and $1-2/4^n$ at zero, of strictly larger denominator $2^{2n-1}$. This proves noncancellation on **both** layers for every Z-frequency. Translation averages isolate all individual characters and P fills their orbits, proving the claimed spans.

### 7. A real quartic descent

We explain how to replace the quintic extension in [F, §7]. It is important that inversion of the fourth roots of unity has even order, so the coprime complement used there is not available.

Fix an odd prime $\eta\ne p$, and a totally real P-extension L split at p and $\eta$, as constructed in [The binary power law](the-binary-power-law-at-half-rank.md), §6. Use $L'=L(i)$. Take three distinct fresh rational primes split in $L'$, one for each block and one for r. For either block take its degree-equal-to-block-size point field $M\subset L$; for r take $M=\mathbf Q$. Choose $b\in M(i)$ having valuation one at exactly one place over its assigned prime, and valuation zero at all other places over the three primes. Also require b a local fourth power at every place above p and $\eta$. This is possible by weak approximation, including at two by taking b sufficiently close to one.

Take $b/\bar b$ and all P-conjugates, for $n+1$ radicands. The corresponding classes have independent signed valuation patterns modulo four: the dedicated primes split completely, so each point label has disjoint nonempty support with valuation one on one cyclotomic side and negative one on the other. Adjoin their fourth roots, chosen in the complex numbers. The Galois group over $L'$ is the full $(\mathbf Z/4)^{n+1}$. Otherwise a nontrivial character trivial on the translation subgroup would give a product of the chosen radicals in $L'$, contradicting those valuations. P lifts by permuting the roots because monomials with exponents below four are a basis.

All radicands have complex absolute value one. Complex conjugation therefore inverts each chosen fourth root as well as i. It commutes with every translation and permutation, and supplies a direct complement over the quadratic part. The fixed field of this conjugation is totally real and Galois with group $(\mathbf Z/4)^{n+1}\rtimes P$.

We check splitting of p and $\eta$ there. All local fourth roots exist over $L'$ at those places by construction. If i is already local over the rational prime the extension splits. Otherwise the local conjugation sends any fourth root of $b/\bar b$ to its inverse: take the ratio of a local fourth root of b and its conjugate, and note that the same holds after multiplication by a power of i. Thus the decomposition group in the full extension is generated by the global conjugation, not by a twisted lift of it. The fixed field is split here too.

Adjoin seven positive and one negative rational square root as in [F], using fresh independent valuations at primes now required to split completely in this **whole real field**. All eight radicands are local squares at p; the positive ones are local squares at $\eta$ and the negative one has valuation one there. This gives a CM Galois field E with group $\mathcal G=(G\rtimes P)\times\langle c\rangle$, c the new conjugation, p split completely and inertia at $\eta$ precisely $\langle c\rangle$.

### 8. The common Frobenius field

Use $K=E^P$ and the exact-product construction of [F, §8]. More explicitly, choose $\mathfrak p\mid p$ and $\mathfrak p^b=(\gamma)$, $b>0$, for both signs. For the odd extension f of either sign to $\mathcal G/P$, put

```math
\Pi_f=\prod_{u:\ f(u^{-1}P)=1}u\gamma,\qquad Q=p^b.
```

Then $\Pi_f\in K,\ \Pi_f\overline{\Pi_f}=Q$, and at $s\mathfrak p$ with $v(Q)=1$ the normalized valuation $2v(h\Pi_f)-1$ is $f(s^{-1}hP)$. The rows span the chosen character space by §6. The annihilating signed relations use each conjugate of $\gamma$ with exponent equal to half the total exponent, which is integral by parity. Hence the normalized product is exactly one; conversely every relation at a positive power annihilates the valuation rows. This realizes the two complementary integral lattices, in reverse order.

For each spectrum the character differences generate the full dual: the zero r-frequency part gives all x, y and Z differences, a single primitive layer gives both s frequencies over one point, and comparing r-frequency one to zero gives a **generator** of the cyclic group of order four. Thus no two translation labels have proportional character evaluations. Opposite orientations at one label have opposite signs. The valuation columns remain distinct at every positive power, so all these powers generate K. Conjugacy between the two tables at any common power would identify signed translates of functions with disjoint nonempty supports by restriction to the translation rows, which is impossible.

The degree-$2g$ minimal polynomials are monic integral, have paired roots of product Q and complex modulus $\sqrt Q$, and have p-unit middle coefficient from the unique product of the g unit roots. The [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives the desired ordinary classes, geometrically simple and nonisogenous even after extension by the preceding power checks. Inertia at $\eta$ meets P trivially and $\langle P,c\rangle$ in order two. Therefore $K/K^+$ ramifies at a finite prime, and [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives principally polarized representatives over the common field. Finally the two lattices are saturated orthogonal complements, hence their reduced codes are actual annihilators also at even and composite moduli. The Fourier comparison and descent in [The binary power law](the-binary-power-law-at-half-rank.md), §7, apply at every modulus. The cost separation instead comes from (4) and the integral two-layer lift (6).
