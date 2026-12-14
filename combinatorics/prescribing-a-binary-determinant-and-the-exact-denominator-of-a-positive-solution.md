# Prescribing a binary determinant and the exact denominator of a positive solution

*Research draft (v2). The proposed proof in v1 received three independent internal reviews. It has not been externally reviewed or formally verified. No claim of priority is made.*

Theorem 1 applies at **every** integer order above a sufficiently large absolute threshold. We do not specify that threshold. Finite checks on small instances of the construction do not verify the asymptotic bounds.

## 1. Two inverse problems

Write $`\log=\log_2`$ and $`F(x)=\tfrac12 x\log x-x`$. A binary matrix has entries 0 or 1, with arithmetic over the integers unless otherwise indicated. The vector of ones is denoted by $`\mathbf1`$.

**Theorem 1.** For every sufficiently large integer $`n`$ and every integer

```math
1\le M\le 2^{F(n)-n^{9/10}},                         \tag{1}
```

there is a binary matrix $`D`$ of order $`n`$ with

```math
\det D=M,\qquad D^{-1}\mathbf1=\frac{w}{M},
       \qquad w\in\mathbb Z_{>0}^n,\qquad w_1=1 .                       \tag{2}
```

Moreover every class of $`\mathbb Z^n/D\mathbb Z^n`$ has a representative in $`\{0,1,\ldots,3n\}^n`$. This quotient is cyclic with generator $`\mathbf1`$. If one wants instead a determinant $`M`$ with a minor of order $`n-1`$ equal to 1, that is also possible, with a possibly different matrix.

Thus neither the denominator nor any multiple of it needs to be rounded. The usual determinant upper bound, obtained by bordering with ones and converting to a sign matrix, is

```math
B_n=(n+1)^{(n+1)/2}2^{-n},\qquad
               \log B_n=F(n)+O(\log n).                               \tag{3}
```

Let $`t(M)`$ be the least order of an invertible binary matrix whose solution on $`\mathbf1`$ is nonnegative and has least common denominator $`M`$. Then

```math
F(t(M))=\log M+O(t(M)^{9/10}),\qquad
                 t(M)\sim\frac{2\log M}{\log\log M}.                  \tag{4}
```

Indeed the denominator divides the determinant, and at one order below the minimum (1) must fail. The same statement holds if the solution is required positive, or if a rectangular binary matrix with a unique nonnegative solution is allowed and one counts rows: the columns at its positive components are linearly independent, so one can select a square subsystem there.

Here is an application in which knowing the full range of determinants alone would not give the conclusion. For positive even $`N`$ put

```math
s=\min\{j\ge1:j\nmid N/2\}.
```

Write $`f(N)`$ for the least number of edges in an $`N`$-uniform hypergraph admitting no two-colouring that bisects every edge.

**Theorem 2.** As $`s\to\infty`$, uniformly in the even integer $`N`$,

```math
F(f(N))=\log s+O(f(N)^{9/10}),\qquad
                  f(N)\sim\frac{2\log s}{\log\log s}.                \tag{5}
```

In particular there is no requirement that $`\lfloor N/s\rfloor`$ be odd.

### Context

[Alon and Vũ](https://web.math.princeton.edu/~nalon/PDFS/av1.pdf), §§3.5 and 4, obtained the leading upper estimate on $`t(M)`$ on an infinite sequence and raised the question of an $`O(\log M)`$ bound for all $`M`$. For determinants alone see [Shah](https://arxiv.org/abs/2006.04701) and [Shitov](https://www.researchgate.net/publication/397595060_The_range_of_0-1_determinants_is_large), *The range of 0–1 determinants is large*, November 14, 2025 preprint, Theorem 1, which gives the interval through $`\lfloor\exp(\tfrac12 n\ln n-7n\ln\ln n)\rfloor`$ for every sufficiently large order. The comparison here is to that specific statement. We do not use it as an input. The endpoint of the determinant interval is the sequence [OEIS A051236](https://oeis.org/A051236).

For (5) see [Alon, Kleitman, Pomerance, Saks and Seymour](https://math.dartmouth.edu/~carlp/alonetal.pdf), especially §4, and [Cherkashin and Petrov](https://arxiv.org/abs/1706.05539v2), Theorem 1.2 and concluding remarks. The latter give a logarithmic upper bound in the smallest non-divisor of $`N`$ and propose the order of magnitude corresponding to (5). The smallest non-divisor of $`N`$ lies between $`s`$ and $`2s`$ since $`2s\nmid N`$. These are comparisons, not claims of priority.

Our starting point is the anti-Hadamard construction of Alon and Vũ, §2.1. Its order is a power of two. We use a second Hadamard matrix inside each Walsh level, with different roles for its orthogonal rows and a basis of an integral flag. This keeps the binary system unimodular and recovers the linear term in (3) at **all** orders. The conversion to (2) uses the mass of the negative coordinates, not the largest minor. Finally the same triangular system, read in reverse, gives the small representatives used in (5).

## 2. The two factors of the order

We first give the sizes; all the remaining arguments will be elementary. Reserve $`\lceil(\log n)^3\rceil`$ positions and put

```math
m=\lfloor (25/32)\log n\rfloor,\quad L=2^m,\quad
 x=\frac{n-\lceil(\log n)^3\rceil}{2L}-1 .
```

Choose a prime $`p\in[x-x^{0.525},x]`$ by [Baker, Harman and Pintz, Theorem 1](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf). Put $`q=2(p+1),\ b=qL`$. Then

```math
q\asymp n^{7/32},\qquad
 \lceil(\log n)^3\rceil\le n-b=O(n^{(25+7\cdot0.525)/32})
                    =o(n^{9/10}/\log n).                             \tag{6}
```

In particular size rounding costs $`o(n^{9/10})`$ even after multiplication by $`\log n`$.

Use a Hadamard matrix $`H`$ of order $`q`$, with rows $`h_1,\ldots,h_q`$ and $`h_1=\mathbf1^t`$. For completeness, the Paley construction works for either residue class of the odd prime $`p`$. The quadratic character matrix $`(\chi(i-j))_{i,j\in\mathbb F_p}`$, with $`\chi(0)=0`$, has row sums zero and Gram matrix $`pI-J`$, where $`J`$ is all ones: in the off-diagonal sum the ratio $`(i-j)/(k-j)`$ takes all values except 1 as $`j\ne k`$ varies. Border the matrix with a zero corner, a top row of ones and a first column of $`\chi(-1)`$'s, obtaining $`C`$ with $`CC^t=pI,\ C^t=\chi(-1)C`$. In the skew case double $`I+C`$ by the order-two Hadamard tensor factor. In the symmetric case use

```math
\begin{pmatrix}C+I&C-I\\ C-I&-C-I\end{pmatrix}.
```

Change column signs to normalize the first row.

Write $`\Lambda_i=\mathbb Z^q\cap\operatorname{span}_{\mathbb R}(h_1,\ldots,h_i)`$. There is a unimodular row basis $`v_1,\ldots,v_q`$ of $`\mathbb Z^q`$, adapted to this flag, with

```math
v_i=p_i^{-1}h_i+\sum_{j<i}\theta_{ij}h_j,\qquad
     p_i\mid q,\quad p_i\ge1,\quad |\theta_{ij}|\le\tfrac12,\qquad
                  \prod_i p_i=q^{q/2}.                              \tag{7}
```

In fact the $`h_i`$-coordinate on $`\Lambda_i`$ is a subgroup of $`q^{-1}\mathbb Z`$ containing 1; take a lift of its positive generator, and subtract integer multiples of the earlier $`h_j`$. These lifts generate by induction. The product follows by determinants. In particular $`v_1=h_1,\ p_1=1`$, and all entries of the $`v_i`$ have absolute value at most $`q`$.

## 3. A binary triangular system

Use $`b`$ columns labelled by $`(y,j)\in\{0,1\}^m\times[ q ]`$, with variables $`X_{yj}`$. For $`S\subseteq[m]`$ set

```math
\chi_S(y)=(-1)^{\sum_{i\in S}y_i},\qquad
 Z_{S,j}=\sum_y\chi_S(y)X_{yj},\qquad u_{S,i}=h_i Z_S ,
```

with $`Z_S`$ a column. Set $`a=\lceil\log q\rceil+10`$. Order the sets by increasing size, with consecutive sets of the same size exchanging one element and the first set of each new size containing the last of the preceding size. Such a list exists: within a size the reflected binary Gray list restricted to that weight works, and coordinates in the new size can be permuted to prescribe its first set. For the Gray assertion, concatenate the list of weight $`j`$ on $`m-1`$ bits with the reversed list of weight $`j-1`$ carrying the new bit. Its endpoints for $`0<j<m`$ are $`[j]`$ and $`[j-1]\cup\{m\}`$; these endpoint formulas also verify the join, including the singleton sublists.

We specify a square binary matrix $`A`$ on the $`X`$'s. Its rows are equations with zero right side, to which a source will be added later. A row that uses a subset of columns means the sum of those variables.

* For $`s=|S|<a`$, take one row per $`j`$, using precisely column index $`j`$ and the points with $`y|_S=0`$. In Walsh coordinates this is $`2^{-s}\sum_{T\subseteq S} Z_{T,j}`$. Thus these levels use $`Z_{S,j}`$ as triangular coordinates. On any solution of these homogeneous rows they are all zero.

* For $`s\ge a`$, called active, use the triangular coordinates $`u_{S,i}`$ in increasing order of $`i`$ within $`S`$. For the first active row, $`i=1`$ at the first active set, use all indices $`j`$ and $`y|_S\ne0`$. Modulo earlier rows this is $`-2^{-s}u_{S,1}`$.

* Within an active set, for row $`i>1`$, start with signs $`\chi_S(y)h_{i-1,j}`$. For each $`j`$ flip these signs at precisely

```math
q+h_{i-1,j}v_{i,j}
```

patterns of $`y|_S`$, chosen arbitrarily. This number lies between 0 and $`2q<2^s`$. Use the positive signs of the resulting array as the binary row, i.e. replace each final sign $`u`$ by $`(1+u)/2`$. On multiplying the row by $`2^s`$ its contribution at $`S`$ is

```math
(2^{s-1}-q)u_{S,i-1}-v_i Z_S.                  \tag{8}
```

Indeed each flip on a pattern subtracts $`h_{i-1,j}`$ from the scaled coefficient at $`S,j`$. All other Walsh terms have proper subset indices.

* At a new active set $`S`$ after an active set $`B`$, the row for $`i=1`$ starts with signs $`\chi_B(y)h_{q,j}`$. For each $`j`$ flip on the single cell

```math
y|_{B\cap S}=0,\qquad \chi_{B\triangle S}(y)=h_{q,j},
```

of measure $`2^{-s}`$. Again take the positive signs. After scaling by $`2^s`$ the contribution at the two sets is

```math
(2^{s-1}-1)u_{B,q}-u_{S,1}.                       \tag{9}
```

In the exchange case the indices from the flip are $`T\cup (B\setminus S)`$ and $`T\cup (S\setminus B)`$ for $`T\subseteq B\cap S`$; in the nested case they are subsets of $`S`$. Thus except for $`B,S`$ they are earlier. The coefficient at $`S,j`$ is $`-1`$ because the extra character on the cell equals $`h_{q,j}`$.

Let $`R`$ take $`X`$ to the indicated coordinates, $`Z`$ at the low levels and $`u`$ at the active ones. Every column of $`R^{-1}`$ has absolute sum one, by Walsh inversion and $`H^{-1}=H^t/q`$. We have just shown that $`A R^{-1}`$ is lower triangular with diagonal $`2^{-s}`$ on low rows and $`-2^{-s}/p_i`$ on active rows. Consequently

```math
|\det A|
 =L^{b/2}\prod_{S\ {\rm active}} q^{q/2}\,
      \prod_{S}2^{-q|S|}\prod_{S\ {\rm active}}\prod_i p_i^{-1}=1.     \tag{10}
```

Here $`\sum_S |S|=mL/2`$. This is the point of using the saturated flag; orthogonality alone would not give (10).

## 4. Starting the growth at any row

Abbreviate the active coordinates in their order by $`u_1,\ldots,u_J`$, and their set sizes and divisors by $`s_l,P_l`$ (so $`P_l=p_i`$). Add a variable $`\tau`$ with coefficient 1 to the binary row of index $`j`$ in this active list, leaving all other rows unchanged. Set $`\tau=1`$. By (10) the solution is integral. It has

```math
u_l=0\quad(l<j),\qquad u_j=2^{s_j}P_j .
```

For $`l>j`$, (7)–(9) give

```math
u_l=P_l(2^{s_l-1}u_{l-1}+e_l),\qquad
                       |e_l|\le 3q\sum_{i<l}|u_i|.                   \tag{11}
```

To see the error bound, the constant mode is zero; at every earlier set other than the main contribution, the vector of coefficients of $`Z_T`$ coming from flips has entries of size at most $`2q`$, and $`\|Z_T\|_1\le\sum_i|u_{T,i}|`$. In (8) the predecessor loses $`q`$, and the earlier terms of $`v_i`$ cost at most $`1/2`$ each in $`u`$-coordinates. In (9) the predecessor loses 1. These estimates concern the actual linear homogeneous recurrence after the source; (11) holds also for linear combinations on any common source-free tail.

If $`u_{l-1}>0`$ and $`\sum_{i<l-1}|u_i|\le u_{l-1}`$, then

```math
2^{s_l-2}P_l\le u_l/u_{l-1}\le 2^{s_l}P_l\le b,
 \qquad
 \log(u_l/u_{l-1})=s_l-1+\log P_l+O(q2^{-s_l}).                       \tag{12}
```

The premise persists to the next step. In particular all terms starting at the source are positive, and the last, denoted by $`T_j`$, exceeds the sum of its predecessors by at least a factor two.

The largest scale $`T_1`$ satisfies

```math
\log T_1=F(b)+O(q^2(3/2)^m\log n)=F(n)+o(n^{9/10}).                 \tag{13}
```

Indeed over **all** sets, the main sum in (12) is
$`\sum_S q(|S|-1+\tfrac12\log q)=F(b)`$ by (7). The first active row changes it by 1 after the inactive levels are removed. There are at most $`2^a(3/2)^m`$ inactive sets, by summing $`2^{-|S|}`$; the accumulated error on active sets is $`O(q^2(3/2)^m)`$. Finally $`(14+25\log(3/2))/32<0.895`$; use (6).

Starting one step later cannot leave large holes:

```math
T_{j+1}\le T_j\le 2b T_{j+1},\qquad T_J\le b .       \tag{14}
```

For the first inequality subtract the solution starting at $`j+1`$ from the one starting at $`j`$. At $`j+1`$ the new coordinate is at least
$`P_{j+1}2^{s_{j+1}-2}(u_j-4)\ge u_j`$, where $`u_j=2^{s_j}P_j`$. For the other inequality subtract the earlier solution from $`2b`$ times the later one: at $`j+1`$ the difference is at least $`P_{j+1}2^{s_{j+1}}(2b-u_j)\ge u_j`$. Both differences now satisfy the premise of (12) despite the possible negative earlier coordinate. This proves (14) without comparing two accumulated asymptotic errors.

By inversion,

```math
X_{yj'}=\frac1b\sum_{S\ {\rm active},i}\chi_S(y)h_{i,j'}u_{S,i},
 \qquad \frac{T_j}{2b}\le |X_{yj'}|\le \frac{2T_j}b .               \tag{15}
```

In particular there are no zero entries. Both signs occur, since the constant Walsh mode vanishes in every column group. As a byproduct, if $`\chi(n)`$ is the largest absolute entry of the inverse of a nonsingular binary matrix of order $`n`$, then

```math
\log\chi(n)=F(n)+O(n^{9/10}).                   \tag{16}
```

Use the source at 1 in (15), pad $`A`$ by an identity, and use cofactors and (3) in the other direction.

## 5. Paying exactly the negative mass

Consider a binary system of $`d-1`$ homogeneous equations in $`d`$ variables, the first called $`\tau`$, with determinant $`\pm1`$ on deletion of $`\tau`$. Let $`y`$ be its solution at $`\tau=1`$, assumed to have no zero entries. Its negative mass is $`W=\sum_{y_i<0}|y_i|`$. Every new variable below is specified by a row with a unit pivot on that variable and binary entries in earlier positions. This preserves the deleted-column property.

**Lemma 3.** If $`W>0`$, for any nonnegative integers $`c_i`$ we can increase the negative mass to

```math
W+\sum_i c_i |y_i|                               \tag{17}
```

using $`O(1+\log^2(2+\max_i c_i))`$ new variables, none zero.

First introduce the positive variable with value $`W`$ by summing all the negative coordinates and negating. For each binary place $`l\ge0`$ with at least one set bit among the $`c_i`$, denote the bits by $`\epsilon_i`$ and form a new variable with value

```math
v=-\left(W+\sum_{y_i>0}\epsilon_i y_i+
                       \sum_{y_i<0}(1-\epsilon_i)y_i\right)
        =-\sum_i\epsilon_i |y_i|<0 .
```

For $`l=0`$ stop this branch. For $`l>0`$, build the negative multiples up to $`2^{l-1}v`$ by successive doublings: from a negative value make two fresh positive copies of its opposite and negate their sum. Thus keep the negative values $`v,2v,\ldots,2^{l-1}v`$, and make one more copy of $`v`$ using a fresh opposite and its negative. Their total contribution is $`2^l|v|`$. All branches together give (17). $`\square`$

We now apply the lemma to obtain **each** $`M`$ in (1). If $`M<n^{20}`$, start from $`(1,-1)`$, with one equation summing the two entries, and use $`c_1=M-1,\ c_2=0`$. This costs $`O(1+\log^2 n)`$ positions, also when $`M=1`$.

Otherwise choose $`j`$ in §4 so that, writing $`T=T_j`$,

```math
M/(2bn^5)\le T\le M/n^5 .                            \tag{18}
```

This is possible by (13)–(14), taking the first index at or below the upper threshold. The starting vector $`y=(1,X)`$ has $`\sum|y_i|\le 1+2T`$. Set $`B=n^3`$. The integer

```math
M-W-B\sum_i|y_i|
```

is nonnegative by (18). Divide it by a largest $`|y_k|`$, writing quotient $`Q`$ and remainder $`R_0`$. By (15) and (18), $`Q\le 4b^2n^5`$, and $`0\le R_0<|y_k|\le T`$.

The increasing list $`1,u_j,\ldots,u_J=T`$ has successive ratios at most $`b`$ by (12) and the starting value. By greedy division from the top, $`R_0`$ is a sum of these weights with nonnegative integer coefficients at most $`b`$. Each $`u_l`$ is a signed sum of the original $`X`$'s, with coefficients $`\pm1`$. Therefore

```math
R_0=\sum_i a_i |y_i|,\qquad |a_i|\le b(b+1)\le B .
```

Taking $`c_i=B+a_i+Q\mathbf1_{i=k}`$ in (17) gives precisely $`M`$, with $`\max_i c_i=O(n^7)`$. There are $`1+b+O(\log^2 n)\le n`$ positions in use. The shift by $`B`$ pays for signed digits; **only the quotient** is put directly on the largest coordinate.

## 6. Taking the difference of two binary rows

Let the system now have $`d\le n`$ variables, matrix $`G=[a_0\ A_0]`$ with $`|\det A_0|=1`$, and null vector $`y=(1,y')`$ of negative mass $`M`$. Put $`c_i=\mathbf1_{y_i<0}`$, with $`c`$ a row, and $`\Sigma=\operatorname{diag}(\operatorname{sign}y_i)`$. Use the square matrix

```math
D_0=\begin{pmatrix}c\\ \mathbf1 c+G\Sigma\end{pmatrix}.    \tag{19}
```

It is binary because a column with negative sign is complemented. Its product with $`|y|`$ is $`M\mathbf1`$. Subtract the top row from all others and undo the column signs. The bottom rows then give $`G`$, and the first row evaluated on $`y`$ gives $`M`$. Since the minor omitting the first row and column is now $`\pm1`$, this proves $`|\det D_0|=M`$. The coordinate $`|y_1|=1`$ proves exact denominator, not merely divisibility. Padding by an identity keeps all solution coordinates strictly positive. Permute rows if necessary for positive determinant. For the alternative unit-minor assertion use $`\begin{pmatrix}c\\G\end{pmatrix}`$ instead; the top row now gives $`-M`$ on $`y`$. With $`c`$ on top and $`\tau`$ first the determinant has sign opposite to that of the bottom right minor; swap two bottom rows to make that minor positive if needed and then swap the first two rows, keeping the same minor on the remaining rows in their original order.

We record a dual property of (19). Before padding and row permutations, write $`c=(0,c')`$, $`\Sigma=1\oplus\Sigma'`$, and set

```math
l=c'\Sigma' A_0^{-1}\in\mathbb Z^{1\times(d-1)} .
```

Then $`l a_0=-M`$. For any integral $`v=(v_0,v')`$, subtracting the first equation from the rest gives

```math
M (D_0^{-1}v)_1=v_0-l(v'-v_0\mathbf1).                     \tag{20}
```

Moreover all coordinates are integral if and only if this expression is zero modulo $`M`$, by unimodularity of $`A_0`$. In particular $`\mathbf1`$ represents 1 modulo $`M`$.

In the order used to construct $`G`$, there is an invertible real matrix $`R_*`$ such that each column of its inverse has absolute sum at most 1, and $`A_0(R_*)^{-1}`$ is lower triangular with diagonal entries of magnitude at least $`1/n`$. Use $`R`$ from §3 extended by the identity on the new variables; in the small case use just the identity. Indeed $`2^{s_l}P_l\le b`$, and each new row has unit pivot. Consequently all entries of $`A_0(R_*)^{-1}`$ and $`c'\Sigma'(R_*)^{-1}`$ have magnitude at most 1. Reading their identity with multiplier $`l`$ column by column gives

```math
|l_j|\le n\left(1+\sum_{i>j}|l_i|\right),\qquad
                                \sum_i|l_i|\ge M.                    \tag{21}
```

The second inequality uses the binary column $`a_0`$. Thus the weights $`1,|l_{d-1}|,\ldots,|l_1|`$ with digits from 0 to $`n`$ realize every integer from 0 through $`M`$. Indeed each positive new weight is at most one beyond the running maximum, so there are no gaps. For residue $`r`$, choose $`0\le s_0,b_j\le n`$ with $`s_0+\sum_j |l_j|b_j`$ the least nonnegative residue of $`r-n`$. Use

```math
v_0=n+s_0,\qquad v'_j=v_0-\operatorname{sign}(l_j)b_j .
```

This proves the asserted representative bound, also after padding and the same row permutation. Theorem 1 follows. $`\square`$

For the regular multihypergraph interpretation, take the supports of the columns of $`D`$ with multiplicities $`w_i`$ from (2). The degree is $`M`$. Any regular submultihypergraph has multiplicity vector $`(M'/M)w`$ by uniqueness, so the first coordinate rules out every proper nonempty one. This concerns regularity of vertex degrees, as distinct from the uniformity of edges in Theorem 2.

## 7. Bisecting every edge: the upper bound

Let $`N`$ be even and $`s`$ large. Then $`N/2`$ is divisible by $`L_{s-1}=\operatorname{lcm}(1,\ldots,s-1)`$. We will use

```math
L_k\ge 2^k/(k+1).                                \tag{22}
```

Each binomial coefficient $`\binom kj`$ divides $`L_k`$, since for any prime $`p`$ its valuation by the factorial formula is a sum of at most $`\lfloor\log_p k\rfloor`$ zeros or ones. Take the largest coefficient.

Choose $`n`$ least, above the constant threshold of Theorem 1, with $`F(n)-n^{9/10}\ge\log s`$, and take $`D`$ in that theorem for $`M=s`$. Thus $`n\sim2\log s/\log\log s`$ and $`F(n)=\log s+O(n^{9/10})`$. By the representative bound take an integer column $`v\in[0,3n]^n`$ with

```math
v\equiv N\mathbf1\pmod{D\mathbb Z^n},\qquad
                   x=D^{-1}(N\mathbf1-v)\in\mathbb Z^n.              \tag{23}
```

All entries of $`x`$ are positive: those of $`ND^{-1}\mathbf1`$ are at least $`N/s`$, and by cofactors the subtracted entries have magnitude at most $`3n^2 B_{n-1}/s`$. Now $`N\ge 2^s/s`$ by (22), while $`n\log n=O(\log s)`$.

Take disjoint sets of $`x_i`$ vertices for the columns of $`D`$, and additional disjoint sets $`Z_j`$ of size $`2^j`$ for $`0\le j\le\lfloor\log(3n)\rfloor`$. In each of the first $`n`$ edges take the sets indicated by the corresponding row of $`D`$ and the sets $`Z_j`$ indicated by the bits in the corresponding entry of $`v`$. This gives size $`N`$ by (23).

Force the red counts in the $`Z_j`$'s to equal $`2^j z`$, with $`z\in\{0,1\}`$, in any bisection. To do so, two disjoint groups of equal size $`h\le N`$ can be required to have equal red counts by appending the same fresh $`N-h`$ vertices to each, using two more edges. At step $`j\ge1`$ make a fresh group of the size of $`Z_{j-1}`$, impose equality with it, then equality of their union with $`Z_j`$. This costs four edges per step.

If $`y`$ counts the reds in the original column groups, we would have

```math
Dy+zv=(N/2)\mathbf1.
```

But (23) would then give $`s\mid (N/2-zN)`$, impossible for both values of $`z`$. The number of edges is at most $`n+O(\log n)`$; any duplicate edge may just be discarded. This proves $`F(f(N))\le \log s+O(n^{9/10})`$ for $`s`$ large. The extra groups are what allow the actual smallest non-divisor, rather than an enlarged modulus chosen for the parity of a quotient.

## 8. Bisecting every edge: the lower bound

Suppose a hypergraph with $`h`$ edges of size $`N`$ cannot be bisected. Discard isolated vertices, and group vertices by their nonzero binary columns of incidences. For the matrix $`A'`$ of distinct columns and their counts $`x`$, we have $`A'x=N\mathbf1`$, with at most $`2^h-1`$ columns.

Let $`K=\lfloor B_h\rfloor,\ L=L_K`$. Suppose for a contradiction that

```math
s> 10(K+2)(1+\log(K+2))^2 .                 \tag{24}
```

Then $`K<s`$, so $`d=N/(2L)`$ is integral. Moreover $`d\ge 2^h`$: by (22) and $`L\le K^K`$,

```math
\log d\ge s-1-\log s-K\log K .
```

Under (24) the right side exceeds $`h`$ for all large $`h`$, by (3); for any bounded $`h`$ this too holds as $`s\to\infty`$. Only the asymptotic assertion is needed.

The bounded polytope $`\{z\ge0:A'z=L\mathbf1\}`$ has integral vertices. Its columns on the positive support of any vertex must be independent. A square subsystem there has nonzero determinant of magnitude at most $`K`$ by (3) and monotonicity of $`B_h`$; the determinant divides $`L`$. Write $`x/(2d)`$ as a convex combination of at most $`2^h`$ vertices by Carathéodory. Upon rescaling, $`x=\sum_i a_i z_i`$ with $`\sum_i a_i=2d`$ and $`a_i\ge0`$. Then $`\sum_i\lfloor a_i\rfloor\ge d`$. Taking integers $`0\le b_i\le a_i`$ with sum $`d`$ gives

```math
0\le y=\sum_i b_i z_i\le x,\qquad
               A'y=(N/2)\mathbf1,\qquad y\in\mathbb Z^{\#\mathrm{columns}},
```

a bisection. Hence (24) fails for $`h=f(N)`$ as $`s\to\infty`$, and $`\log s\le F(h)+O(\log(h+2))`$. Combined with §7 this gives $`h\sim n`$ and (5). $`\square`$

The power $`9/10`$ is only a convenient common error exponent. Neither a sharp error term in the determinant problem nor a pointwise exact formula for $`f(N)`$ is asserted.
