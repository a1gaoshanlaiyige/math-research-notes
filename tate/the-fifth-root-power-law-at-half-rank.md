# The fifth-root power law at half rank
## An alternating matrix word keeps one integral threshold equal to one

> **导读**　从二次、三次根走到五次根，指数整除 30 的阿贝尔平移格，互补半秩两侧源幂成本最大比的幂指数升至 0.178550…。交替使用两个保正定形式的矩阵，让每一层的易侧都能用宽一整数函数生成。难侧靠一个顶端频率强制整层非零；两侧在任意给定特征下可同时实现为同维、同有限域、同 Frobenius 域的普通几何单主极化例。本文为研究稿，未经同行评议。

The [binary](the-binary-power-law-at-half-rank.md) and [exponent-six](the-exponent-six-power-law-at-half-rank.md) laws, denoted by [W] and [T], concern the cost of generating an integral relation lattice, not just spanning it over a field. This note gives the exponent for abelian translation groups of exponent dividing thirty. The new prime is five. The main additional ingredient is a two-dimensional Hermitian form: alternating two upper and lower triangular matrices gives a bounded integral basis even though tensoring the one-variable basis gives exponentially large entries.

### 1. Statement

For a finite abelian group G of order g and a Galois-stable set of characters U, put

```math
\Lambda_U=\mathbf Z^G\cap\operatorname{span}_{\mathbf C}U,
 \qquad J(L)=\min\{j\ge1:\langle L\cap[-j,j]^g\rangle_{\mathbf Z}=L\}.
```

These are precisely the saturated translation-invariant lattices: the characters diagonalize the regular action with multiplicity one. For a prime l write

```math
a_l=l^{-2/(l-1)},\qquad Z_l=\sum_{j=0}^{l-1}a_l^j,
 \qquad \alpha_l=\tfrac12\log_l Z_l .
```

Thus $\alpha_2=0.160964\ldots,\ \alpha_3=0.167358\ldots$ and

```math
\alpha_5=\tfrac12\log_5(1+1/\sqrt5+1/5+1/(5\sqrt5)+1/25)
           =0.178550\ldots .
```

**Theorem.** If $G=\prod_{l=2,3,5}\mathbf F_l^{m_l}$, then

```math
J(\Lambda_U)\ll\sqrt{\log(4g)}\max_{l=2,3,5}l^{m_l\alpha_l}.
 \tag{1}
```

The implied constant is absolute. For every prime p and all sufficiently large n put

```math
\mu=\frac{\sum_{j=0}^4 j\,5^{-j/2}}{Z_5}=0.717945\ldots,\quad
 k=2\lfloor n\mu/2\rfloor,\quad
 G=\mathbf F_5^{n+1}\times\mathbf F_2^7,\qquad g=128\cdot5^{n+1}.
```

There are ordinary geometrically simple principally polarized abelian varieties of dimension g over one finite field of characteristic p with the following properties:

* All positive powers of both Frobenius elements generate the same CM field. The varieties are not isogenous even after extension.
* The signed relation lattices for every extension degree t are a complementary pair $\Lambda_U,\Lambda_{U^c}$ of rank $g/2$ each. Each lattice has $g/2$ independent relations of width one.
* At every modulus the two unfiltered relation-code tensors agree on all labelled cut ranks and all ordinary tensor spectral points over any characteristic-zero coefficient field.
* For all $t\ge1$, after naming the pair in the appropriate order,

```math
J'_t=1,\qquad J_t\gg\frac{g^{\alpha_5}}{(\log g)^{1/4}} .
 \tag{2}
```

In particular the maximum ratio up to dimension D has logarithm $\alpha_5\log D+O(\log\log D)$. This holds for complementary half-rank lattices in the displayed translation class and also with the stated arithmetic restrictions in any fixed characteristic. The lower-bound dimensions grow by a factor of five. In fact the lower bound needs only exponent ten. No exponent restriction on the full Galois group is being imposed.

Here $J_t$ is J of the lattice of exponents whose products on the t-th powers of the normalized roots are one, taking one root per conjugate pair and dividing by the positive square root of the field size before powering. By the [signed-count criterion](quadratic-extension-amplification.md), §1, this is the source **self-product** threshold for rational Tate generation under linear combinations, cup products, and homomorphism pullbacks and pushforwards, not the extension degree. We compare indicators of the reductions of the entire signed lattice, not filtered tensors, not locally priced tensors and not actual cohomology classes.

### 2. The upper bound

Take the pure l-part first. The argument works for any fixed prime l, with a constant depending on l. Set $m=m_l,\ \zeta=\exp(2\pi i/l),\ \pi=1-\zeta,\ O=\mathbf Z[\zeta],\ d=l-1$. We use $O/(\pi)=\mathbf F_l$ and $lO=\pi^dO$, both immediate from the cyclotomic polynomial and the fact that $1-\zeta^a$ is associated to $\pi$ for $a\not\equiv0\bmod l$.

Let M be the O-module spanned by the rows of the character table restricted to U, with columns indexed by the allowed frequencies. It contains $l^mO^U$ by orthogonality. The difference rows

```math
\left(\prod_{i=1}^m(\zeta^{s_i}-1)^{v_i}\right)_{s\in U},
                   \qquad v\in\{0,\ldots,l-1\}^m
```

generate M by a unitriangular change of generators. Each row is divisible by $\pi^{|v|}$, writing $|v|$ for the digit sum. Pivot as in [T, §2], choosing the column of least valuation in the remaining module, taking a row with entry $\pi^{e_j}$ there, and continuing on the kernel of that column. Each column ideal contains $l^m$, so its only prime is $(\pi)$ if it is proper. The pivots give a triangular basis; every entry in a pivot row is divisible by its pivot. Modulo $\pi^{h+1}$ the rows with $e_j\le h$, scaled by $\pi^{h-e_j}$, are independent in the subspace killed by $\pi$. Its dimension is at most the number of generators of the image, by the elementary divisor theorem over the local principal ideal ring. The difference rows thus give

```math
\#\{j:e_j\le h\}\le\#\{v:|v|\le h\},\qquad
 \sum_j l^{-2e_j/d}\le Z_l^m .
 \tag{3}
```

We make the simultaneous-embedding issue explicit. Given a real target f in the character space, write it as $\sum_{s\in U} b_s\chi_s$. In the archimedean product of the coefficient field, prescribe the target for coefficient s at embedding $\sigma:\zeta\mapsto\zeta^a$ to be $b_{as}/d$. These values have the required conjugacy and at each embedding their evaluations give $f/d$. Round the columns backwards into the O-dual of M for the ordinary row pairing. Given the later columns, the admissible values at j form a translate of $\pi^{-e_j}O$. This contains a translate of $l^{-\lfloor e_j/d\rfloor}O$. Use its scaled integral basis $1,\zeta,\ldots,\zeta^{d-1}$ in the archimedean product, rounding each real basis coordinate to one of the bracketing integers with conditional mean the target. At every embedding the error is at most $dl\cdot l^{-e_j/d}$.

Take the field trace of the rounded evaluations. This gives an integral function in the allowed character space. At each point the errors by columns are conditionally centered and bounded by $d^2l\cdot l^{-e_j/d}$. The exponential-moment bound for a centered variable in $[-u,u]$ is $\exp(s^2u^2/2)$ at s; iterating conditionally and using (3), a union bound gives a rounding with uniform error at most

```math
d^2l\sqrt{2\log(4l^m)}\, Z_l^{m/2}.
```

Subdivide the segment from zero to any integral target into arbitrarily short pieces, round the interior subdivision points and difference successive rounded values. The resulting generators have width at most twice the displayed cost plus one.

For the mixed group fix one prime l and write $G=A\times\mathbf F_l^m$ with $|A|$ prime to l. Multiply an integral f by $|A|$, expand in A, and group its characters by Galois orbits. For an orbit representative $\psi$ of order h its contribution is

```math
\operatorname{Tr}_{\mathbf Q(\zeta_h)/\mathbf Q}
        \big(\psi(x)\,b_\psi(y)\big),\qquad
 b_\psi(y)=\sum_{a\in A}\overline{\psi(a)}f(a,y).
```

Expand $b_\psi$ in the power basis of $\mathbf Z[\zeta_h]$. Its integer coefficient functions have the allowed l-spectrum for $\psi$. Indeed all conjugates of $\psi$ have the same allowed fibre since one can fix the l-th roots and act arbitrarily on the h-th roots by CRT. Inverting the embedding matrix expresses those integer coefficient functions as linear combinations of the conjugate functions with that fibre. Apply the pure bound and multiply each generator by the relevant trace of a root of unity, bounded by $\varphi(h)$. Finally the integers $|A|$ as l varies over the primary factors have gcd one. Bézout gives (1); the coefficients used in an integral generating expression do not enter its width.

### 3. An alternating word over the fifth roots

Henceforth $l=5$, retaining $\zeta,\pi,O$. Let $X=\mathbf F_5^n$. Use integer representatives $0,\ldots,4$ for digits, ordinary addition for the weight $|v|=\sum v_i$, and addition modulo five for frequency shifts. For a list F, possibly not Galois-stable, define

```math
L_F=O^X\cap\operatorname{span}_{\mathbf C}\{\chi_v:v\in F\},
 \qquad\chi_v(x)=\zeta^{v\cdot x}.
```

Call a value small if it can be expressed as $\sum_{j=0}^4 t_j\zeta^j$ with all $t_j\in\{-1,0,1\}$. This property is preserved by multiplication by $\pm\zeta^a$.

Start with the tensor Newton basis built from

```math
B_j(x)=\prod_{a=0}^{j-1}\frac{\zeta^x-\zeta^a}{\zeta^j-\zeta^a},
                   \qquad 0\le j\le4 .
```

It is an integral basis by the triangular evaluation matrix with diagonal one. Its product $B_v$ has frequencies coordinatewise at most v, with leading coefficient a unit times $\pi^{-|v|}$. Any downward closed list therefore gives an integral basis on restriction to its own indices: the corresponding columns span the required space and are part of the full integral basis.

The values of these products are not uniformly bounded. Instead consider

```math
R=\begin{pmatrix}\zeta&1\\0&1\end{pmatrix},\qquad
 S=\begin{pmatrix}1&0\\-\zeta&\zeta\end{pmatrix},\qquad
 H=\begin{pmatrix}1&1/(\zeta-1)\\1/(\bar\zeta-1)&1\end{pmatrix}.
 \tag{4}
```

Then $R^*HR=S^*HS=H$. At **every** embedding $\sigma$, H is positive definite since $|1-\sigma\zeta|\ge2\sin(\pi/5)>1$. If a is an entry of any product of the two matrices, Cauchy–Schwarz in this form applied to a column and a coordinate functional gives

```math
|\sigma a|^2\le(1-|1-\sigma\zeta|^{-2})^{-1},\qquad
                   \sum_\sigma|\sigma a|^2\le10 .
```

For the last sum use $|1-\sigma\zeta|^2=(5\pm\sqrt5)/2$, each twice. Write $a=\sum_{i=0}^4 c_i\zeta^i$ with integer coefficients, subtracting their common minimum. The sum on the left equals
$\sum_{i<j}(c_i-c_j)^2$ by Parseval. A maximum of at least three is impossible. If the maximum is two, the only possibility is a permutation of $0,1,1,1,2$: the extreme pair costs four, and each other entry costs at least two against the extremes. Thus a is a difference of two fifth roots in this case. Otherwise the coefficients are zero or one.

It follows that both a and

```math
a\,\frac{\zeta^x-\zeta^y}{\zeta-1}          \tag{5}
```

are small. In fact the quotient is zero or a signed translate by a fifth root of 1 or $1+\zeta$. With zero-one coefficients, multiplication by $1+\zeta$ gives coefficients between zero and two, from which one can subtract the constant all-one vector. With a difference of two roots it gives the difference of two zero-one lists.

Here is our replacement basis. For a digit vector v of weight j, list the indices i with repetitions $v_i$ in any order. Use j alternating letters $R,S,R,S,\ldots$ starting with R. At a letter L carrying index i insert $L^{x_i}$. Take the first row and column two if the last letter is R, column one if it is S. Each matrix has order five and

```math
L^x=I+\frac{\zeta^x-1}{\zeta-1}(L-I).
```

The resulting function has frequencies at most v. The leading term comes from choosing every positive-frequency part. Since

```math
R-I=e_1(\zeta-1,1),\qquad S-I=e_2(-\zeta,\zeta-1),
```

its leading coefficient is $u_j\pi^{-j}$, $u_j=(-1)^{\lceil j/2\rceil}\zeta^{\lfloor j/2\rfloor}$. Its constant coefficient differs by $(-1)^j$: the constant matrices for R and S have only column two and column one respectively nonzero, with first-row or second-row cross entries $-1/(\zeta-1)$ and $\zeta/(\zeta-1)$. More explicitly the leading coefficient before normalization is $(-\zeta)^{\lfloor j/2\rfloor}/(\zeta-1)^j$, and the constant is $(-1)^{\lceil j/2\rceil}\zeta^{\lfloor j/2\rfloor}/(\zeta-1)^j$. Their ratio is $(-1)^j$. No wrap-around term occurs because $v_i\le4$.

Normalize by the signed fifth root that makes the constant coefficient $\pi^{-j}$; denote the result by $b_v$ and take $b_0=1$. Thus

```math
\widehat b_v(0)=\pi^{-j},\qquad
               \widehat b_v(v)=(-1)^j\pi^{-j}.                    \tag{6}
```

For a fixed v the ordering does not affect these two coefficients. All values are small. On any downward closed set I the words form an O-basis of $L_I$ by triangular comparison with the Newton basis, since the ratios of leading terms are units.

**Deleting the constant.** Suppose that for every positive j the vectors of weight j in I, if present, are connected by single transfers of one unit from one digit to another inside that layer. Then $L_{I\setminus\{0\}}$ also has small-valued additive generators.

Indeed, take a zero-mean function and write it in the word basis. At its top weight j the coefficients have sum divisible by $\pi$, by (6). Such lists are generated by edge differences and individual $\pi$-multiples. For an edge use the same ordered prefix for the two words of length j and change only the index at the last letter. Their difference has mean zero and exactly the desired top terms. All its values are small by (5): the last difference is a multiple of $L-I$, giving just one prefix entry times (5)'s quotient and a signed root of unity. For an individual multiple replace the exponent at that last occurrence only by $x_i+1$, and subtract this altered word from the original. The mean again cancels, the top coefficient is multiplied by $1-\zeta=\pi$, and (5) applies just as before, including when index i occurs earlier. Subtract these corrections and descend in weight. At zero only the zero function remains. To generate additively, use also the multiples of the generators by powers of $\zeta$.

### 4. A ball with one extra cap

Set

```math
q=\lceil\log_5((n+1)^8)\rceil,\qquad Q_*=q+8,\qquad L=20Q_*.
```

Take n large enough that $k>200Q_*$, $n-k>100Q_*$, and $k<4n/5$. Split the indices into two blocks of sizes $k/2,n-k/2$, and let P permute each block arbitrarily. Write $\mathbf j$ for the constant vector of digit j, and let a be two on the first block and zero elsewhere. Define

```math
\begin{aligned}
   H(v)&=\#\{i:v_i\ge2\},\\
   I&=\{v: |v|<k\ \text{or}\ H(v)\le L\},\\
   A&= I\cup\{\mathbf4\},\qquad
   D=\mathbf2+(I\cup\{a\}),\qquad B=D^c .
 \end{aligned}                                                      \tag{7}
```

The cap $H(v)\le L$ is for the sign construction in §6. It leaves typical boundary vectors untouched. Both I and $I\cup\{a\}$ are downward closed. A and D have equal size and are disjoint. Indeed a translate by $\mathbf2$ of a vector of weight at most k has weight at least $2n-2k/3$, since a wrap uses a digit of at least three. It has at least $n-k/3$ digits at least two. For a vector in the cap, at least $n-L$ translated digits are two or three. The unique vector translating to $\mathbf4$ is $\mathbf2$, not in $I\cup\{a\}$.

**The obstruction in A.** Expand $h=\sum c_v\chi_v\in L_A$. There is a surjection

```math
h\longmapsto \pi^k c_{\mathbf4}
                         \quad\text{onto }O.                        \tag{8}
```

In fact the expansion of $\chi_{\mathbf4}$ in the product Newton basis has coefficient $\pi^{|v|}$ times a unit at every v. In one variable $\zeta^{4x}$ is the reciprocal of the interpolation variable at the nodes $1,\zeta,\ldots,\zeta^4$. The divided difference of $1/z$ on the first $j+1$ nodes is $(-1)^j/\prod_{i=0}^j\zeta^i$ by induction. Multiplying by the Newton denominator gives the claim. Now the coefficient at $B_a$ in h tests exactly the top frequency, because $a\notin I$ and I is downward closed. Conversely delete all terms indexed by I from the Newton expansion of $\chi_{\mathbf4}$, then divide by $\pi^k$. The deleted part has spectrum in I and the remaining entries are integral, proving (8).

If (8) is nonzero modulo $\pi$, then at every v of weight $k-1$ and $H(v)>L$ we have $\pi^k c_v$ integral and nonzero. Indeed the only possible contributions at $B_v$ are $c_v$ and the top coefficient, multiplied respectively by units times $\pi^{k-1}$. No strictly larger index in I dominates v. The absolute norm of $c_v$ is thus at least $5^{-k}$. By the arithmetic-geometric mean inequality on its four conjugates, then Parseval at each embedding (which permutes frequencies),

```math
\max_\sigma\|\sigma h\|_\infty^2\ \ge\
             5^{-k/2}\#\{v:|v|=k-1,\ H(v)>L\}
                       \gg Z_5^n/\sqrt n .                         \tag{9}
```

For the last step draw n independent digits with probabilities $5^{-j/2}/Z_5$. Take the counts of digits two, three and four each within $\sqrt n$ of its expectation and solve for the other two counts from n and $k-1$. All five counts are within $O(\sqrt n)$ of their positive linear expectations; the cap is excluded. Each such multinomial probability is $\gg n^{-2}$ by Stirling's formula, because the linear terms in the logarithmic deviation cancel. There are $\gg n^{3/2}$ choices, giving (9).

**The easy modules.** The generators of $L_D$ are small-valued by §3 and a character shift. For $A^c$, reflect and shift by $v\mapsto\mathbf4-v$. This preserves smallness and gives the list $J_0\setminus\{0\}$, where

```math
J_0=\{v:|v|\le4n-k,\ \#\{i:v_i\le2\}\ge L+1\}.
```

This is downward closed before deleting zero. We verify its layer connectivity for the transfer argument of §3.

* At weight at most $2n$ move units from digits above two to those below two until all digits are at most two. This never increases the number above two. The resulting layer is connected by direct transfers between excesses and deficits.
* At weight above $2n$ make the same moves until all digits are at least two. Subtract two from each digit. The resulting digits are $0,1,2$, of total $w\le2n-k$ and support at most $n-L-1$. Pair off ones by transfers $1,1\mapsto2,0$, leaving at most one singleton. These packed states have support $\lceil w/2\rceil\le n-L-2$. They can be permuted: move a two to an empty position by two transfers using at most one spare slot; swaps of a two with a one, or a one with a zero, are single transfers.

Thus $L_{A^c}$ has small-valued additive generators too.

### 5. Two integral lifts

On $X\times\mathbf F_2$, with binary variable y, take

```math
V=(A\times\{0\})\cup(B\times\{1\}),\qquad
             V^c=(A^c\times\{0\})\cup(D\times\{1\}).
```

Each contains $5^n$ frequencies. The module $L_V$ maps onto $L_A$ by summing its two y-slices, with section $h\mapsto(h,0)$, since $A\subset B$. On the other side both slices belong to $L_{A^c}$ and their difference belongs to $L_D$, which is also sufficient since $D\subset A^c$. Use the analogous section for the difference and the diagonal for its kernel. This proves small-valued generation of $L_{V^c}$ without dividing an integral function by two.

Adjoin a fifth-root variable $r\in\mathbf F_5$ and a binary variable s. For nonzero r-frequency j take the list jV with both s frequencies allowed, where j scales the X frequency and leaves the y frequency unchanged. At zero r-frequency allow all X and y frequencies but only s-frequency zero. This is U before replication. Its complement uses $jV^c$ and at zero r-frequency only s-frequency one. Both lists are Galois-stable and have half the ambient size.

For an integer function f put

```math
h_s(x,y)=\sum_{r=0}^4 f(x,y,r,s)\zeta^{-r},\qquad
    d_s(x,y)=\sum_{r=0}^4 f(x,y,r,s).
 \tag{10}
```

The condition for $\Lambda_U$ is $h_s\in L_V,\ d_0=d_1$; all other nonzero r-frequencies are conjugate to one. For the complement multiply f by $(-1)^s$ and use the same condition with $L_{V^c}$.

On the first side take $h_0$, sum both y-slices, and apply (8). The image contains one: use the section above, lift arbitrary O-values by five integers, and repeat the lifts in both s-slices. Thus any additive generating set has a vector nonzero under this map modulo $\pi$. At every embedding the first two maps enlarge the maximum norm by at most ten. By (9) the resulting lower bound on J is $\gg Z_5^{n/2}/n^{1/4}$.

On the other side $h_1-h_0\in\pi L_{V^c}$, as (10) gives pointwise divisibility and division by a scalar preserves the spectrum. Generate $(h_1-h_0)/\pi$ using small-valued functions u and realize every needed pair $(\zeta u,u)$ by cyclically permuting the same five small integers, so the two sums agree. Subtracting these pairs leaves equal h functions, realized by identical small lifts on both sides. The remaining function is constant in r and s, since a five-term expression for zero has all coefficients equal. Point indicators on the remaining variables finish the integral generation at width one.

The independent width-one assertion holds on either side. Each real character gives one generator. A nonreal orbit consists of the four nontrivial fifth-root characters on some nonzero linear form, multiplied by a common binary sign character. Use the four differences of consecutive level-set indicators of the form, multiplied by that sign. They span the orbit and take values zero or $\pm1$.

### 6. A fixed number of sign channels

Adjoin $Z=\mathbf F_2^5$, allowing all its frequencies on both sides. The resulting lists are again denoted U and $U^c$. This takes 32 independent copies of each integral lattice, leaving J unchanged by the two maps of restriction to and insertion in one copy. We will produce a sign function for each list whose orbit under translations and P spans exactly its rational space.

**Fifth-root addresses.** The three regions needed, before translations and reflections, are

```math
I,\qquad J_0\setminus\{0\},\qquad
                 J_0\setminus\{\mathbf4-a\}.
 \tag{11}
```

Indeed $A^c=\mathbf4-(J_0\setminus\{0\})$ and $B=\mathbf2+\mathbf4-(J_0\setminus\{\mathbf4-a\})$. The other two lists A and D use I and one isolated point. For each region in (11) we give at most eight functions of x with values in fifth roots, with Fourier supports inside the region and meeting every P-orbit collectively. All nonzero Fourier coefficients within each function have the same $\pi$-valuation and these valuations are distinct across the functions.

An orbit is determined by the counts of each of digits one through four in each of two blocks, hence there are at most $(n+1)^8$ orbits. Assign the orbits to eight types as follows, with one address length $l=q+1,\ldots,q+8$ per type. Here $Q_*=q+8$ as in §4.

* If either block has more than $2Q_*$ digits equal to four, three or two, choose the first such digit and block, prioritizing four, then three, then two. These are six types. For four use l individual coordinates of its block, with representative digits four. For three or two use l disjoint pairs in the chosen block, with both representative digits equal to the chosen digit. Use the coordinate differences of the pairs as addresses.
* Otherwise there are at most $12Q_*$ digits at least two. One of zero and one occurs more than $2Q_*$ times in the first block. Take the first such digit and use l individual coordinates in that block with that digit. These are the last two types.

For each type the address map $T:X\to\mathbf F_5^l$ is surjective. The addressed coordinates and their pattern are fixed for that type. Choose one representative v of every assigned orbit with the required pattern. We check its entire coset $v+T^*\mathbf F_5^l$, where $T^*$ is the transpose.

For the first six types the weight cannot increase. A four only decreases; a pair of twos changes by $(t,-t)$ to a pair of total four, and a pair of threes changes to total six or one. The count of digits at least two cannot increase either. Hence I is respected. In $J_0$ the number of digits at most two cannot decrease when the chosen digit is four or three. For chosen digit two there were at most $8Q_*$ larger digits before the shift, and at most $2Q_*$ addressed positions, so the required count remains available.

For the last two types the count of digits at least two stays at most $13Q_*$, and the total weight stays below $n+40Q_*$. Thus we remain in I by the **cap**, and in $J_0$ by its two inequalities. This is why no linear address of large size through a low-weight tuple of mostly ones on an exact ball boundary is needed.

For each region with an excluded point, that point is constant on each block. If it agrees with the prescribed digit on the addressed block, the original representative already differs somewhere off the addressed coordinates. If it disagrees, an unaddressed occurrence of the prescribed digit still exists. In either case the coset misses the excluded point. Also the selected cosets in a given type are disjoint because representatives agree on the addressed positions and differ elsewhere.

Omit empty types. If a type has just one selected coset, add a second: take a digit one or two at a single position outside the addresses, with zeros elsewhere, choosing a different coset. These two alternatives have distinct cosets, avoid zero, and their shifted weights are at most $5Q_*+2$ (a nonzero shift of a zero pair has total five), so are valid in any of the three regions. Assign the $5^l$ address values to the chosen representatives, with positive multiplicities none divisible by five. There is room by the choice of q. Start with one apiece and add any leftover to the first, except when this gives a multiple of five; then give one of the extras to the second.

Write the function as $\chi_{v(w)}(x)$ on $Tx=w$. The contribution at $v+T^*\tau$ is

```math
5^{-l}\sum_{w:v(w)=v}\zeta^{-\tau\cdot w}.
```

Its valuation is exactly $-4l$, by reduction of the numerator modulo $\pi$. This proves the assertions after (11). Reflection and multiplication by a character give the required shifted or reversed regions.

**From these functions to signs.** Use $e=0$ on side U and $e=1$ on its complement. For an addressed function $\zeta^{L(x)}$ as just constructed, targeting y-frequency j, take the sign

```math
(-1)^{jy+es}
                         (2\mathbf1_{r=-L(x)-s}-1).                 \tag{12}
```

The binary value s in the subscript is read as zero or one in $\mathbf F_5$. At r-frequency one its coefficient is $2(-1)^{jy+es}\zeta^{L(x)+s}/5$; projecting onto either s frequency gives a nonzero common multiplier $(1\pm\zeta)/5$, in the order specified by e. The other nonzero r-frequencies are conjugate. The r-average is $-3(-1)^{jy+es}/5$.

Use at most eight channels per y-frequency. Add one channel (12) for the isolated character in A or D and two independent of r:

```math
(-1)^{jy+es}(1-2\mathbf1_{x=0}),\qquad j=0,1 .
```

Put them on separate Z-slices. Fill any remaining slices with repeats of one unaddressed character channel of the form (12) whose target frequency in the relevant y-layer is already present in an addressed support.

At nonzero r-frequency, the negative valuations $-4l$ are distinct within each y-layer before its common multiplier. Therefore adding the Z-character signs cannot cancel any frequency supplied by an address, even with the repeats of valuation zero. The isolated point occurs on a single slice outside the addressed supports in its layer. At zero r-frequency each nonzero x-frequency comes from the independent channel of its y-layer alone, and at zero x-frequency that channel contributes $1-2/5^n$, of strictly lower valuation than all the r-averages in (12). Thus every intended orbit occurs for every Z-frequency with no extraneous terms. Translations isolate the characters over $\mathbf C$, and P completes their orbits. The orbit matrices have rational entries, so their rational ranks agree with these complex ranks.

### 7. Quintic translations, also in characteristic five

To realize both signs arithmetically we need a CM Galois field with group

```math
\mathcal G=(G\rtimes P)\times\langle c\rangle,\qquad
             H_0=P,\qquad c^2=1 ,
```

where P acts by coordinate permutations on X alone. Fix an odd prime $\eta\ne p,5$. As in [W, §6], take a totally real P-extension L of the rationals with $p,\eta,5$ split completely. The same proof with the extra split condition works: approximate a polynomial with distinct roots over each specified local field, impose three squarefree factorization patterns at fresh primes for each symmetric group, and require the transposition prime to split in the preceding field. See [Milne 8.23](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=146) and [8.31](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148) for the factorization and split-prime inputs. The field L is disjoint from $\mathbf Q(\zeta)$, since five is totally ramified there. Write $L'=L(\zeta)$, with group $P\times\Delta$, where $\Delta$ acts on $\zeta$ by $\omega:\Delta\to\mathbf F_5^\times$.

Choose three fresh rational primes split completely in $L'$, one for each block and one for the r variable. For each block let M be the point field of L for that block; for r take $M=\mathbf Q$. In $M(\zeta)$ choose b by weak approximation with valuation one at exactly one place over its dedicated prime and valuation zero at all other places over these three primes. Require local fifth powers at all places above p and $\eta$, possible by choosing sufficiently close to one even over five. Set

```math
a_b=\prod_{\sigma\in\Delta}
                   (\sigma b)^{[\omega(\sigma)^{-1}]},
 \tag{13}
```

with representatives one through four. Then $\tau a_b\equiv a_b^{\omega(\tau)}$ modulo fifth powers for $\tau\in\Delta$. Take all P-conjugates, giving $n+1$ entries. Their classes are independent modulo fifth powers in $L'$: before the product the conjugates occupy distinct places at the split prime, and taking the product fills the four cyclotomic places over each one with nonzero exponents, without overlap between distinct point labels.

Adjoin their fifth roots to $L'$. This gives a Galois extension over $\mathbf Q$ by the transformation rule above, with group over $L'$ exactly $W=\mathbf F_5^{n+1}$. Indeed a proper subgroup of the coordinate translations would fix a nontrivial product of powers of the chosen radicals, contradicting independence. P lifts by permuting the chosen radicals: all monomials of exponents below five are a basis over $L'$, so these assignments are consistent. The action on W is the prescribed permutation action.

The preimage of $\Delta$ centralizes W: in conjugation the action on the fifth roots of unity cancels the same power in (13). It is abelian, being generated by W and a lift of a cyclic generator. Exactly one such lift of the chosen generator has order four, since multiplication by four is invertible on W. Thus the resulting complement $\widetilde\Delta$ is normalized and centralized by the lifted P. Its fixed field is a Galois $W\rtimes P$-extension. It is totally real: complex conjugation is an involution over $\Delta$, hence lies in $\widetilde\Delta$. Moreover p and $\eta$ split completely in this field. Their decomposition groups before taking invariants lie over $\Delta$ and meet W trivially by local fifth-power splitting. Their orders divide four and they are contained in $\widetilde\Delta$. This includes $p=5$.

Adjoin seven positive and one negative rational square roots, independent over L by their respective isolated odd valuations at fresh split primes, as in [W, §6]. Require local squares at p for all eight radicands, and at $\eta$ for the first seven, with valuation one for the last at $\eta$. The resulting quadratic compositum over L is disjoint from the odd-degree extension over L just constructed. This gives the required CM field E with group $\mathcal G$, with p split completely and inertia exactly $\langle c\rangle$ at $\eta$.

### 8. Frobenius and all its powers

As in [W, §6], let $K=E^{H_0}$, and choose a prime $\mathfrak p\mid p$ in E with $\mathfrak p^b=(\gamma)$ for a positive integer b, setting $Q=p^b$. The same choices work for both signs. Extend each table of §6 oddly under c to $f:\mathcal G/H_0\to\{1,-1\}$ and form

```math
\Pi_f=\prod_{u\in\mathcal G:\ f(u^{-1}H_0)=1}u\gamma .
```

This is integral and $H_0$-fixed. The two complementary selections under c give $\Pi_f\overline{\Pi_f}=N_{E/\mathbf Q}\gamma=Q$, since the CM norm is positive and the prime has residue degree one. For $v_{s\mathfrak p}(Q)=1$,

```math
2v_{s\mathfrak p}(h\Pi_f)-1=f(s^{-1}hH_0).              \tag{14}
```

In fact the relevant factor has $u=h^{-1}s$. With h ranging through representatives of G alone, the rows of (14) span the indicated space by §6. An integral row annihilator has even coordinate sum, and uses every $s\gamma$ in the product of conjugates precisely half that sum times. The normalized product is exactly one, with no residual phase. Conversely a relation at any positive power annihilates these rows by valuation. Since each list is closed under negation, the signed lattices are exactly $\Lambda_U,\Lambda_{U^c}$ in reverse order, unchanged under extension.

For either table the differences of the characters in its orbit span generate the full dual of G. Zero r-frequency supplies all differences in x, y and Z. At r-frequency one we have both s-frequencies at one point, giving the s direction. Comparison to zero r-frequency now gives r as well. If two oriented columns coincided then the character evaluations would agree up to a common sign; taking ratios forces equal translation labels by this test, and then equal orientation signs. This separates all conjugates in every power. Nor can the positive powers at the same exponent from the two tables be conjugate: restricting s in (14) to translations would identify signed translates of functions with disjoint nonempty Fourier supports.

Each positive power thus generates K of degree $2g$. The minimal polynomial of each $\Pi_f$ is monic integral, with complex roots of modulus $\sqrt Q$ paired to product Q. In its middle coefficient the product of the g unit roots is the unique unit term at p. The [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives the two isogeny classes over $\mathbf F_Q$. Irreducibility in all powers implies geometric simplicity, and nonconjugacy rules out isogeny after extension. Inertia at $\eta$ meets $H_0$ trivially and $\langle H_0,c\rangle$ in order two, so $K/K^+$ is ramified over a finite prime. [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized representative of each simple class over the same field, with no prescribed endomorphism order.

Finally the saturated orthogonal lattices reduce to exact annihilators at every modulus by their complementary orders. The legwise Fourier comparison and finite-extension descent in [W, §7] give the equality of all stated ordinary tensor spectral values. The separation in (2) is a different test: it uses the integral top-frequency map (8) on one side and integer lifts of the bounded matrix-word differences on the other.
