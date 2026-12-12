# The exponent-six power law at half rank
## A ternary obstruction larger than every binary Walsh gap

> **导读**　从二进推广到指数整除六的平移群，最大差距的幂指数升为 ½log₃(13/9)。低层加上一个顶频，迫使整层同时付费；互补侧却能靠一次三元循环把整数生成成本留在 1。两侧仍是同一有限域、同一 CM 域的几何单主极化实例。本文为研究稿，未经同行评议。

The [binary power law](the-binary-power-law-at-half-rank.md) [W] gives an exact power exponent for a pair of complementary binary character lattices. Here the index group may have exponent dividing six. The extremal exponent increases. The obstruction is carried by a single ternary frequency, but in order to lift it one must pay for an entire degree layer. On the other side a three-cycle of actual integer values keeps the generation threshold equal to one.

### 1. Results

Let $G_0=\mathbf F_2^b\times\mathbf F_3^m$, $g=|G_0|$. For a set U of characters closed under complex conjugation write

```math
\Lambda_U=\mathbf Z^{G_0}\cap\operatorname{span}_{\mathbf C}
              \{\chi:\chi\in U\},\qquad
 J(L)=\min\{j\ge1:\langle L\cap[-j,j]^g\rangle_{\mathbf Z}=L\}.
```

These are precisely the saturated translation-invariant lattices in $\mathbf Z^{G_0}$: translations are diagonal in the character basis, and an integral lattice spans a rational space. Write

```math
\alpha_2=\tfrac12\log_2(5/4),\qquad
 \alpha_3=\tfrac12\log_3(13/9)=0.167358\ldots>\alpha_2 .
```

**Theorem.** For every such U,

```math
J(\Lambda_U)\le8\sqrt{2\log(4g)}
         \max\big(2^{b\alpha_2},3^{m\alpha_3}\big).
 \tag{1}
```

The exponent $\alpha_3$ is attained up to logarithmic factors even for complementary lattices of equal rank realized by ordinary geometrically simple principally polarized abelian varieties. More precisely, fix any prime p and take

```math
g=64\cdot3^{n+1},\qquad k=\lfloor5n/13\rfloor,
                 \qquad n\text{ sufficiently large}.
```

Over a common finite field of characteristic p there is a pair of dimension-g varieties as above with the following properties.

* All positive powers of both Frobenius elements generate the same CM field. No extension makes the two varieties isogenous.
* Their signed relation lattices are $\Lambda_U,\Lambda_{U^c}$ in a common labelling, of rank $g/2$ each, unchanged under every field extension. Each lattice has $g/2$ independent width-one relations.
* At every modulus the unfiltered code tensors have identical labelled cut ranks and identical ordinary tensor spectral points over any characteristic-zero coefficient field.
* For every extension degree t the two integral source thresholds satisfy

```math
J'_t=1,\qquad
 J_t\ge \frac{3^{-k/2}}{6}
                \sqrt{[z^{k-1}](1+z+z^2)^n}
           \gg\frac{g^{\alpha_3}}{(\log g)^{1/4}} .
 \tag{2}
```

Thus, taking the maximum ratio of the two thresholds in dimensions at most D, the logarithm of this maximum divided by $\log D$ tends to $\alpha_3$. Here the class consists of complementary half-rank character lattices on groups of exponent dividing six, either abstractly or under the preceding arithmetic conditions in any fixed characteristic. The lower-bound dimensions grow by a factor of three. No assumption of exponent six on the full Galois group is intended. Neither a sharp logarithmic factor nor an upper bound outside the indicated class is asserted.

We use [W, §1] for the conventions: the signed lattice for extension degree t consists of the exponents giving product one among the t-th powers of the normalized Frobenius roots, one root per pair. The threshold $J_t$ is J of that lattice. By [the signed-count criterion](quadratic-extension-amplification.md), §1, this bounds the **source self-product powers** for rational Tate generation by linear combinations, cup products, and homomorphism pullbacks and pushforwards, not the field extension degree. The unfiltered code is the reduction of the whole lattice, and the tensor its indicator. We do not identify it with a cohomology tensor or impose local prices.

### 2. The primary bounds combine by a maximum

Put $\zeta=e^{2\pi i/3}$, $\mathcal O=\mathbf Z[\zeta]$, $\varpi=1-\zeta$. Thus $\varpi^2=-3\zeta$, $\mathcal O/(\varpi)=\mathbf F_3$. First take only m ternary variables. On the coefficient space of the allowed characters, consider the $\mathcal O$-span M of the character evaluation rows. By orthogonality it contains $3^m\mathcal O^U$. Taking products of one-variable differences gives a generating set

```math
v_d=\left(\prod_{i=1}^m(\zeta^{s_i}-1)^{d_i}\right)_{s\in U},
                  \qquad d\in\{0,1,2\}^m .
```

Indeed the powers $1,z,z^2$ and $1,z-1,(z-1)^2$ are related by an integral unitriangular transformation. Every entry of $v_d$ is divisible by $\varpi^{|d|}$ for $|d|=\sum d_i$.

As in [W, §2], choose pivot columns in order of smallest valuation remaining in the row module after setting previous columns to zero. The projection onto each new column is an ideal containing $3^m$, hence is exactly $\varpi^{e_j}\mathcal O$ for the chosen minimum $e_j$. Choose that pivot and pass to its kernel. The triangular basis rows have all entries divisible by their pivots. In the image of M modulo $\varpi^{i+1}$, the rows with $e_j\le i$, multiplied by $\varpi^{i-e_j}$, are independent in the subspace killed by $\varpi$. The dimension of that subspace is the number of cyclic factors over the local principal ideal ring, at most the number of generators needed. Only the displayed generators with $|d|\le i$ contribute. Sorting exponents therefore gives

```math
\#\{j:e_j\le i\}\le\#\{d:|d|\le i\},\qquad
       \sum_j 3^{-e_j}\le(1+1/3+1/9)^m=(13/9)^m .
 \tag{3}
```

The dual here means integrality of the ordinary coefficient-row pairing in $\mathcal O$. Round a real target function in the indicated character space by first taking its **half**, and rounding those complex coefficients backwards into the dual. In column j the constraint is a translate of $\varpi^{-e_j}\mathcal O$. Round independently in the two real directions of its scaled basis $1,\zeta$ to bracketing integers, conditionally unbiased given the later coordinates. The absolute error is at most $2\cdot3^{-e_j/2}$. Take twice the real part of the rounded evaluations. These are integers, and conjugation preserves the spectrum. At each position we have conditionally centered errors bounded by $4\cdot3^{-e_j/2}$. The exponential-moment estimate and segment subdivision of [W, §2] give

```math
J(\Lambda_U)\le 8\sqrt{2\log(4\cdot3^m)}\,3^{m\alpha_3}.
 \tag{4}
```

For the mixed group write the variables as x binary and y ternary. First multiply an integral f by $2^b$ and expand in x. The unnormalized coefficients are integer functions of y supported on the allowed fibres. Bound (4) and multiplication by binary signs generate all such multiples at the ternary cost. Next multiply f by $3^m$ and expand in y. At zero frequency the coefficient is an integer Walsh function of x. For each pair $s,-s\ne0$, the contribution is

```math
\operatorname{Tr}_{\mathbf Q(\zeta)/\mathbf Q}
             \big(\zeta^{s\cdot y}(u_s(x)+\zeta v_s(x))\big),
```

where $u_s,v_s$ are integer Walsh functions on the allowed binary fibre: the two conjugate fibres agree, and the character coefficients in x use rational signs. Thus [W, (1)] generates these multiples at at most twice the binary cost. The two multipliers are coprime. Bézout's identity now gives (1); no cost is paid for the size of integer coefficients in a generating expression.

### 3. A ternary top coefficient

Use $X=\mathbf F_3^n$, writing frequency entries as integers $0,1,2$ and using their ordinary sum for the weight. Vector addition and subtraction of frequencies are still in $\mathbf F_3$. For a possibly asymmetric list A let $L_A$ be the $\mathcal O$-valued functions with frequencies in A, with no real-part condition. On one variable define

```math
b_0=1,\qquad b_1(x)=\frac{1-\zeta^x}{\varpi},
                   \qquad b_2(x)=-\zeta^2\mathbf1_{x=0}.
```

The values of $b_1$ are $0,1,-\zeta^2$. The three evaluation columns have unit determinant. The tensor products $b_d=\prod b_{d_i}$ therefore give an integral basis on X. They have mean $\varpi^{-|d|}$, take only unit or zero values, and are triangular in the coordinatewise frequency order, with leading coefficients $\pm\varpi^{-|d|}$. In particular a downward closed list has these products as an integral basis.

Write $\mathbf2=(2,\ldots,2)$, $R=\{s:|s|<k\}$ and put $A=R\cup\{\mathbf2\}$. Expand $h\in L_A$ as $\sum c_s\chi_s$, $\chi_s(x)=\zeta^{s\cdot x}$. The identity

```math
\chi_{\mathbf2}=\prod_{i=1}^n
                     \big(\varpi^2 b_2(x_i)+\varpi b_1(x_i)-2\big)
 \tag{5}
```

shows that

```math
h\longmapsto \varpi^k c_{\mathbf2}
 \tag{6}
```

is an integral surjection onto $\mathcal O$. Indeed $\varpi^{2n}c_{\mathbf2}$ is integral by the top term. Any degree-k term then bounds the remaining denominator by $\varpi^k$, since $-2$ is a unit at $\varpi$. Conversely remove all terms of degree below k from (5) and divide by $\varpi^k$. This is integral, still supported in A, and maps to one.

When (6) is nonzero modulo $\varpi$, compare the coefficient of $b_s$ at any $|s|=k-1$. Only $\chi_s$ and $\chi_{\mathbf2}$ can contribute. Thus

```math
\varpi^{k-1}\big(\pm c_s+(-2)^{\#\{i:s_i=0\}}c_{\mathbf2}\big)
                    \in\mathcal O .
```

It follows that $\varpi^k c_s$ is a nonzero Eisenstein integer. In the given complex embedding its absolute value is at least one. By normalized Parseval,

```math
\|h\|_\infty\ge 3^{-k/2}
                        \sqrt{[z^{k-1}](1+z+z^2)^n}.
 \tag{7}
```

For the asymptotic, the probability distribution on $0,1,2$ with masses $(9,3,1)/13$ has mean $5/13$. The probability that n independent draws sum to $k-1$ is

```math
\frac{3^{-(k-1)}[z^{k-1}](1+z+z^2)^n}{(13/9)^n}
                      \gg n^{-1/2}.
```

For example, use all counts of twos within $\sqrt n$ of $n/13$, taking the counts of ones and zeros fixed by the sum and total. Each such multinomial probability is $\gg1/n$ by Stirling's formula: all counts lie within $O(\sqrt n)$ of their expected values, so the linear terms cancel and the logarithmic loss from the deviation is bounded.

### 4. Integral ternary lifts

Call an Eisenstein integer **small** if it has a representation $a_0+a_1\zeta+a_2\zeta^2$ with all $a_i\in\{0,1,-1\}$. Zero, each unit, a difference of two units, and $\varpi$ times a unit are small. In the difference, if the two terms use the same power of $\zeta$ and have equal sign after subtraction, use $2=1-\zeta-\zeta^2$. Smallness is preserved by unit multiplication.

**Lemma.** The module $L_{A^c}$ is generated additively by functions with small values.

To prove this, translate and negate frequencies by $s\mapsto\mathbf2-s$. On functions this is a character multiplication and reflection of the argument, preserving smallness. The new spectrum is $1\le |s|\le 2n-k$. In the product basis of §3 this is the mean-zero part of weight at most $2n-k$. The integral coefficients satisfy

```math
\sum_d a_d \varpi^{-|d|}=0.
```

Differences $b_d-b_{d'}$ of equal degree have small values and permit reduction to one nested chain of monomials, increasing a single digit by one at each step. The highest coefficient is divisible by $\varpi$ whenever its degree j is positive, so use $\varpi b_{d(j)}-b_{d(j-1)}$ to remove it. The adjacent difference in one variable is either $-\zeta^x$ or $\varpi b_2-b_1$, which is a unit or $\varpi$ times a unit since the two supports are disjoint. Multiplication by the other monomial factors preserves smallness. The final constant vanishes. For additive rather than module generation simply include each generator and its $\zeta$-multiple.

Now split the n coordinates into blocks $I_1,I_2$ of sizes $k,n-k$, let $a=\mathbf1_{I_1}$, $w=(1,\ldots,1)$, and set

```math
D=w+(R\cup\{a\}),\qquad B=D^c .
```

The set $R\cup\{a\}$ is downward closed, so $L_D$ also has small-valued additive generators. The two lists A and D are disjoint and of equal size. Indeed frequencies in $w+R$ have weights between $n-(k-1)/2$ and $n+k-1$, and $w+a$ has weight $n+k$; these are all strictly between $k-1$ and $2n$.

On $X\times\mathbf F_2$, with binary variable y, take

```math
V=(A\times\{0\})\cup(B\times\{1\}),\qquad
      V^c=(A^c\times\{0\})\cup(D\times\{1\}).
 \tag{8}
```

Both lists have size $3^n$. The module $L_V$ maps onto $L_A$ by the sum of its two slices, with section $h\mapsto(h,0)$. On the other hand $L_{V^c}$ consists of pairs from $L_{A^c}$ whose difference lies in $L_D$. The section for this difference is again $h\mapsto(h,0)$. The kernel consists of equal slices from $L_{A^c}$. All statements follow by the rational two-point transform and the inclusions $A\subset B,\ D\subset A^c$. In the second case both section and kernel have small-valued generators by the lemma. Division by two in the integer lattice was not used.

### 5. Making a real pair of exactly equal rank

Adjoin one ternary variable r and one binary variable s. We specify frequencies in r and s, leaving the first variables $(x,y)$ as in §4. For $r$-frequency one take V, with both s frequencies allowed. For $r$-frequency two take $-V$, also with both s frequencies. At $r$-frequency zero take all $(x,y)$-frequencies with s-frequency zero only. Denote this list by U before replication. Its complement uses $V^c,-V^c$, and s-frequency one only at $r$-frequency zero. Each occupies exactly half the frequencies.

For an integer function f on this product, put

```math
h_s(x,y)=\sum_{r=0}^2 f(x,y,r,s)\zeta^{-r},\qquad
       d_s(x,y)=\sum_{r=0}^2 f(x,y,r,s).
 \tag{9}
```

Thus $f\in\Lambda_U$ exactly if $h_s\in L_V$ and $d_0=d_1$. On the complement multiply f by $(-1)^s$ to obtain the same test with $L_{V^c}$ replacing $L_V$.

On the first side use $h_0$, then sum the two y-slices, then apply (6). The image contains one: take the section in §4 of a witness for (6), lift its values by arbitrary integer triples in (9), and repeat identically for both s. Hence some member of every generating set maps to a nonzero element modulo $\varpi$. The first two maps increase maximum norm by at most six, so (7) proves (2).

On the second side, equality of the two d functions implies $h_1-h_0\in\varpi L_{V^c}$. Indeed the values are divisible by $\varpi$ by (9), and division by that scalar preserves the allowed frequencies. Write $u=(h_1-h_0)/\varpi$. For each small-valued generator u of $L_{V^c}$, realize the pair

```math
(h_0,h_1)=(\zeta u,u).
```

Lift u by triples with entries zero or $\pm1$ and take the corresponding cyclic permutation in the other slice. The sums agree, and the difference is precisely $\varpi u$. After such subtractions we have equal h functions. Generate them with identical width-one lifts in both slices. What remains has zero h and equal d: it is constant in r and s, and is generated at width one by point indicators in $(x,y)$. This proves $J'=1$ over the integers.

Both lists admit full ranks of independent width-one functions. Real characters have this property individually. For a nonreal pair take $(\chi-\bar\chi)/(\zeta-\bar\zeta)$ and the same expression with $\chi$ replaced by $\zeta\chi$. These two integer functions have values zero or $\pm1$ and span the pair over $\mathbf C$.

### 6. A bounded number of sign channels

The arithmetic construction needs actual signs, not arbitrary small-valued functions. Take $Z=\mathbf F_2^4$, and include all Z frequencies for both lists. We retain the letters $U,U^c$ after this replication. The 16 slices are independent as integer lattices, so the thresholds do not change. We show each list is the frequency set of the rational span of a sign function under translations and $P=S_k\times S_{n-k}$ permuting the two blocks of X internally.

**Ternary addresses.** In the first n ternary variables we need the following regions:

```math
R,\qquad R_2=\{d:1\le|d|\le 2n-k\},\qquad
    R_3=\{d:|d|\le2n-k\}\setminus\{\mathbf2-a\}.
```

Indeed $A^c=\mathbf2-R_2,\ B=w+\mathbf2-R_3$, and A and D use a translate of R and one isolated frequency. Reflections and character multiplications act on cube-root-valued functions by permuting their frequencies accordingly.

Each region is covered up to P by five functions with values in $\{1,\zeta,\zeta^2\}$: their supports are contained in the region and meet every P-orbit there. All nonzero normalized Fourier coefficients within one function have the same $\varpi$-adic valuation, different for the five functions.

Here are the details. An orbit is specified by the four counts of digits one and two in the two blocks. Let $q=\lceil\log_3((n+1)^4)\rceil,\ Q_*=q+4$. Assume $q\ge2,\ 14Q_*+2\le k-1$, as holds for all sufficiently large n. Use address lengths $l=q,\ldots,q+4$. An address is a surjective linear map $L:X\to\mathbf F_3^l$. For each address value v choose a character $\chi_{d(v)}$ and evaluate it on the fibre $Lx=v$. On the whole cube the resulting function is cube-root-valued. A representative d used $h_d$ times contributes on its coset $d+L^*\mathbf F_3^l$ the coefficients

```math
3^{-l}\sum_{v:d(v)=d}\zeta^{-\tau\cdot v},
                         \qquad \tau\in\mathbf F_3^l .
 \tag{10}
```

If the distinct representatives have distinct cosets and no $h_d$ is divisible by three, each such coefficient has valuation exactly $-2l$: reduce the numerator modulo $\varpi$.

* First handle every allowed count quadruple of total **weight** at most $12Q_*$. Use q individual coordinates of the first block as addresses. Choose a representative of each desired quadruple with zeros there. The remaining coordinates suffice in both blocks. A frequency in its address coset has weight at most $14Q_*$. It cannot become zero if that is forbidden.
* For each remaining quadruple, one of the four counts exceeds $2Q_*$, since two blocks with at most $2Q_*$ of each digit have weight at most $12Q_*$. Assign to the first such count, using a different length $l=q+1,\ldots,q+4$ for each possibility. If it counts twos, take l individual coordinates of its block as addresses, fixing their representative digits at two. Every nontrivial address shift lowers weight. If it counts ones, take l disjoint pairs in its block and use their differences as address coordinates. Fix both representative digits of each pair at one. Adding $\tau(1,-1)$ changes $(1,1)$ to $(2,0)$ or $(0,2)$ when $\tau\ne0$, preserving weight. The excluded point $\mathbf2-a$ has no zero digits, so cannot be newly introduced. In both cases zero is avoided. Complete the representatives on the remaining coordinates to realize the desired counts.
* Within each function all representatives selected so far have disjoint cosets: the addressed coordinates have the same fixed pattern, and distinct quadruples differ outside them. Use one address per quadruple. There are fewer quadruples than $3^q$. For unused addresses use one filler if their number is not divisible by three, otherwise two fillers with multiplicities one and the number left minus one. In the small-weight function take distinct representatives of weight $12Q_*+1$ off the address coordinates and zero on them. Their cosets are still below $k-1$. In each large-weight function take separate weight-one representatives off the addressed coordinates, zero on them. These cosets have total at most $1+2Q_*$, whereas the assigned large cosets have total greater than or equal to $12Q_*+1-2Q_*$. There is room for every such choice by the bound on k.

This proves the cover and its valuation statement, including all orbits near the boundary.

**Conversion to signs.** For the desired table let $e=0$ for U and $e=1$ for $U^c$. Write a cube-root-valued function from the cover, after the needed reflection or translation, as $\zeta^{L(x)}$. To target the y-frequency j use the sign

```math
(-1)^{jy+es}\big(2\mathbf1_{r=-L(x)-s}-1\big),
 \tag{11}
```

where the binary value s is read as zero or one in $\mathbf F_3$. The coefficient in r at frequency one is $2(-1)^{jy+es}\zeta^{L(x)+s}/3$. Both s frequencies therefore occur: their multipliers are $(1+\zeta)/3$ and $(1-\zeta)/3$, interchanged according to e. At frequency two we get the conjugate. The r-average is $-(-1)^{jy+es}/3$, allowed on the indicated side.

Use ten such channels, five for each of the two regions in (8) or its complement. Add two channels of the same form, one for the isolated character of A or D and one for the translate of the zero frequency inside the low ball. The two characters are distinct and have valuation zero before applying (11). Finally include two signs independent of r,

```math
(-1)^{jy+es}(1-2\mathbf1_{x=0}),\qquad j=0,1 .
 \tag{12}
```

Put these fourteen signs on fourteen Z-slices and repeat the isolated-character channel on both remaining slices.

At nonzero r-frequency, the five address valuations in each y layer are distinct, and strictly below zero before the common s multiplier. The isolated frequency is outside the low ball, so only its own channel and its two repeats contribute there, with sum of three signs nonzero for every Z character. The added zero-frequency channel within the translated ball cannot cancel a lower valuation. At zero r-frequency, (12) alone covers all nonzero x-frequencies in its y layer. At zero x-frequency its normalized coefficient $1-2/3^n$ has valuation $-2n$, strictly less than any contribution of (11). Thus every intended s and Z frequency occurs over the selected orbit representatives, and no other frequency can occur. Taking P and all translations yields exactly the two asserted spaces. To see this last step one may first work over $\mathbf C$, where translation averages isolate each character; the orbit matrices have real integer entries, so their rational ranks are the same.

### 7. Ternary translations in the common arithmetic realization

We must realize

```math
G=\big((\mathbf F_3^{n+1}\times\mathbf F_2^6)\rtimes P\big)
           \times\langle c\rangle,\qquad c^2=1,\qquad H=P ,
```

where P acts by coordinate permutations just on X. Fix distinct primes p and $\eta$, with $\eta$ odd. As in [W, §6], take a totally real Galois field L with group P and both primes split completely. We give the additional step for the ternary translations so that p need not avoid three.

For a parameter T use the cubic

```math
F_T(W)=W^3-TW^2-(T+3)W-1,\qquad
          D_T=T^2+3T+9 .
```

Its discriminant is $D_T^2$, and

```math
F_T(V+T/3)=V^3-\frac{D_T}{3}V-\frac{(2T+3)D_T}{27}.
```

Three local observations will suffice.

1. At any fixed finite place take T of sufficiently negative valuation. Then $F_T/T$ approaches $-W(W+1)$; the two simple roots lift and the remaining root is also local. This works at two and three.
2. At a prime above a rational prime $u>3$ split in $L(\zeta)$, choose $D_T$ of valuation exactly one. This is possible because the discriminant of $T^2+3T+9$ is $-27$ and the roots are simple modulo u. The shifted polynomial is Eisenstein and gives a totally ramified degree-three extension.
3. All roots are real at every real embedding. In the irreducible case the extension is cyclic Galois since the discriminant is a square. Its root transformation $W\mapsto-1/(W+1)$ cycles the three roots, directly by substitution.

Take a distinct such rational prime u for each of the two blocks and one more for the r coordinate; they exist by [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148). In the point field of each block choose T by weak approximation to give condition 2 at exactly one place over its designated u, and condition 1 at every other place above the three special primes, p and $\eta$. Take all conjugates in L. For r do the same with a rational T and the third prime. Because the primes are split in L, each conjugate cubic has a ramification witness where all the others split. The compositum over L therefore has full product group $\mathbf F_3^{n+1}$: each coordinate's inertia supplies that factor alone. P acts by permuting the chosen roots with their conjugate polynomials and fixing the r root. This splits the group extension since the field is the tensor product of these independent fields over L. The rational root transformation in 3 ensures that the lifted action on the cyclic factors is the desired permutation action, without a sign twist.

Use six positive rational radicands and one negative rational radicand to supply respectively the six binary translations and c. Choose independent square classes over L by isolated odd valuations at fresh split primes as in [W, §6]. Require all to be local squares at p, the first six squares at $\eta$ and the last of valuation one there. Their quadratic compositum over L is disjoint from the preceding odd-degree extension. In the resulting field E the group is G, p splits completely, c is complex conjugation, and inertia at $\eta$ is precisely $\langle c\rangle$.

### 8. Exact relations, no collisions and principal polarizations

Identify $G/H$ with the translation labels and an orientation bit. Extend each sign from §6 oddly under c, calling the extended table f. Choose a prime $\mathfrak p$ of E above p, $(\gamma)=\mathfrak p^l$ for some $l>0$, and $Q=p^l$, the same for the two tables. In $K=E^H$ use

```math
\pi_f=\prod_{u\in G:\ f(u^{-1}H)=1}u\gamma,\qquad
           2v_{s\mathfrak p}(h\pi_f)-1=f(s^{-1}hH),
              \quad v_{s\mathfrak p}(Q)=1.
 \tag{13}
```

The sign condition gives H-invariance and $\pi_f\bar\pi_f=Q$ by the positive CM norm. The valuation formula follows from the term $u=h^{-1}s$. An integral annihilator of the rows has even sum and uses each $s\gamma$ to precisely half that sum in its product of conjugates. Thus its normalized product equals one. Conversely any relation in any positive power annihilates the rows. Since each list is closed under negation, the two lattices are the complementary integer lattices from §5 with the sixteen copies of §6, in reverse order.

For either spectrum its pairwise frequency differences generate the full dual of the translation group. Indeed the zero r-frequency part supplies all differences in x, y and Z. At r-frequency one both s frequencies occur above a common point, giving the s direction. Comparing this layer with r-frequency zero gives the missing ternary r direction. If two oriented columns agreed in (13), the corresponding evaluations on every character of the orbit span would agree up to the relative orientation sign. Taking ratios forces the translation labels equal by the difference test; then their orientations coincide. This excludes collisions, including opposite orientations, in every positive power. The two tables cannot have conjugate powers at the same extension degree either. Restricting the valuation rows to translations would identify signed translates of functions having disjoint nonempty Fourier supports.

Hence every positive power generates K. Each monic minimal polynomial is integral of degree $2g$, with all roots of absolute value $\sqrt Q$ paired to product Q. Exactly g unit roots at p give a unique unit term in the middle coefficient. The [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) realizes both polynomials over $\mathbf F_Q$, and irreducibility of all positive powers gives geometric simplicity. Nonconjugacy excludes any isogeny after extension. Inertia at $\eta$ meets H trivially and $\langle H,c\rangle$ in order two, so $K/K^+$ ramifies at a finite prime. Therefore [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized member in each isogeny class over the same field.

Finally, both lattices are saturated and complementary under the integral pairing. Their reductions are actual annihilators at every modulus, including composite moduli. The Fourier and bounded-extension descent argument in [W, §7] gives equality of all the asserted ordinary spectral points. In contrast, (6) and (9) detect a ternary obstruction to low-width integral generation. It persists over every extension because (13) has no residual phase.
