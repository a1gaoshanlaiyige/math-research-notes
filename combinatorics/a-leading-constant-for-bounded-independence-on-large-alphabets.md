# A leading constant for bounded independence on large alphabets

*内部研究稿。未经外部评审或形式化，不作优先性主张。*

把均匀的 $`b`$ 位值放在 $`2^m`$ 个键上，要求任意 $`k`$ 行都像完全随机的表。若只考察同一组 $`k`$ 行，描述它们本来就需要 $`kb`$ 位。用每道门大约能带进来的接线信息量去除，这给出了一个门数下界。能否在**每一组** $`k`$ 行上都精确独立，却只为一组付费？

在下面的范围内，可以，而且首常数是一。一个例子是等长输入输出、$`k=\lfloor 2^m/m\rfloor`$，此时最坏支撑成员的最小门数等价于 $`k`$。还有更稀的例子：取 $`m\sim(\log k)^2`$ 和 $`b=m\log\log m`$ 取整，这次门数等价于 $`kb/\log k`$。我们不要求一张电路读入随机种子。构造中可以另行限制支撑的大小，但这不是采样算法。

## 1. Parameters

Write $`\log=\log_2`$, and use arbitrary Boolean gates of fan-in at most two, with free wiring, constants and fan-out. Let $`s(m,b,k)`$ be the minimum possible worst circuit size among the members of the support of a law on maps from $`m`$ bits to $`b`$ bits, with exactly uniform independent outputs at every $`k`$ distinct keys. We allow separate circuits. Set

```math
n=2^m,\qquad p=1+\log(n/k),\qquad \ell=\log(kb).
```

**Theorem 1.** Let $`2\le k\le n`$, $`k\to\infty`$. Suppose

```math
p=o(b),\qquad \ell=o(k),\qquad \log p=o(\ell).
                                                               \tag{1}
```

Then

```math
s(m,b,k)\ \sim\ \frac{kb}{\ell}.              \tag{2}
```

One can at the same time use a law supported on at most $`2^{(1+o(1))kb}`$ functions.

Thus, for instance, all three assumptions hold if $`p=k^{o(1)}`$, $`b/p\to\infty`$ and $`\log b=o(k)`$. When the output length is large, the last condition in (1) allows much larger universes as well. Our proof gives a comparison even without it:

**Theorem 2.** Under only $`p=o(b)`$, $`\ell=o(k)`$, $`k\to\infty`$,

```math
(1-o(1))\frac{kb}{\ell}
       \ \le\ s(m,b,k)
       \le (1+o(1))\frac{kb}{\log(kb/p)} .                    \tag{3}
```

The assertion on support still holds at the displayed upper bound. We are not claiming the two constants agree here.

The only manuscript input is the upper-bound construction of [S, *The cost of short outputs at the last orders of independence*](the-cost-of-short-outputs-at-the-last-orders-of-independence.md), Theorem 1 and the paragraph after (3) there. For order $`j\ge2`$ and width $`w\ge1`$ it costs

```math
O\left(m+w+\frac{j(w+1+\log(n/j))}{\log(2+m+w+j)}\right).       \tag{4}
```

The upper bound there does not need the restriction on output length used for the matching lower bound. We will use (4) for auxiliary bits and for a low-order correction only. It is important not to charge an unspecified constant on the main tables.

The ingredients below are related to the Shannon–Lupanov counting and synthesis methods, fast codes using accumulators (compare [Brehm, Ishai and Resch](https://arxiv.org/pdf/2606.07009)), and expander walks. We give the details we need. In particular our code will be the union of four **bases**. This keeps every set of its columns from losing too much rank, not just large sets of columns. A walk economizes on auxiliary bits, since we shall want a fresh trajectory for each of $`k`$ keys in an arbitrary test. Its initial vertex will not be random.

## 2. Counting, and one lookup with many outputs

A function realizable with at most $`s`$ gates has a circuit with $`u\le s`$ gates computing pairwise distinct functions, by choosing a shortest circuit. Label these gates in all $`u!`$ ways. No nontrivial relabeling stabilizes the description, since a relabeling preserving the designated inputs and gate data also preserves the Boolean function on each wire. Even allowing gate inputs from anywhere, the number of such functions is bounded by

```math
\sum_{u=0}^s \frac{(C(u+m+2)^2)^u}{u!}(s+m+2)^b
  \ \le\ 2^{(s+b)\log(s+m+2)+O(s+m+1)} .
```

For the inequality use $`u!\ge(u/e)^u`$ and $`u\log(1+(m+2)/u)=O(m+2)`$. At least $`2^{kb}`$ functions are needed by looking at one set of $`k`$ inputs. Since $`m\le\log k+p`$ and $`\ell=o(k)`$, comparing with $`s\le kb/\ell`$ gives the lower bound in (3).

**Table lemma.** An arbitrary table on $`t`$ addresses with $`B`$ bits per entry, $`t`$ a power of two, costs at most

```math
(1+o(1))tB/\log(tB)
```

when $`L=\log(tB)\to\infty`$ and $`L=o(t)`$.

Split the input into a block index and a position in a block of size $`v`$, a power of two comparable to $`\min(L^2,\sqrt{tL})`$. Thus $`L=o(v)`$ and $`v=o(t)`$. Compute both sets of singleton indicators in $`O(v+t/v+\log t)`$ gates by successive prefix extension. Break the $`v`$ positions into consecutive intervals of length $`l=\lfloor L-5\log L\rfloor`$, with possibly a shorter last interval. On each build all subset sums of singleton indicators, by doubling, at cost $`O(2^l)`$ per interval. The total preparation cost is $`o(tB/L)`$. For each block and each output join one such sum per interval by XOR, gate by the block indicator, and combine the blocks by XOR. At most $`\lceil v/l\rceil+1`$ gates per block and output suffice, as claimed.

## 3. A short code with an exact rank inequality

There is an absolute $`\rho>0`$ such that for every positive $`d`$, putting $`h=4d`$, we can take vectors $`v_i\in\mathbb F_2^d`$, $`1\le i\le h`$, satisfying

```math
\begin{split}
  &\#\{i:v_i\cdot z=1\}\ge\rho h\quad(0\ne z\in\mathbb F_2^d),\\
  &\operatorname{rank}\{v_i:i\in I\}\ge d|I|/h
                                        \quad(I\subseteq[h]).
 \end{split}                                                     \tag{5}
```

The map $`(z_i)_{i\le h}\mapsto\sum_i z_i v_i`$ costs $`O(h)`$ gates.

Take the four blocks of $`d`$ forms independently, each acting on $`z`$ by uniform permutation, prefix XOR, a second independent uniform permutation and a second prefix XOR. All blocks are invertible, so the second estimate is immediate by taking the largest intersection with one block. Their transposes need just suffix XORs and permutations, followed by addition of four vectors.

For the first estimate, a word of weight $`w\ge1`$ after one permutation and prefix XOR has weight $`U`$ distributed as

```math
\Pr(U=u)=\binom{u-1}{r-1}\binom{d-u}{w-r}\Big/\binom dw,
                   \qquad r=\lceil w/2\rceil .
```

Indeed there are $`w`$ transitions counting from initial bit zero, and $`r`$ runs of ones. Impossible binomial coefficients are zero. The ratio $`\binom d{w-r}/\binom dw`$ is at most $`(Cw/d)^r`$ by the elementary binomial estimates; for instance use $`(d/w)^w`$ in the denominator and $`(ed/(w-r))^{w-r}`$ in the numerator when $`w>1`$. Summing the first binomial factor gives

```math
\Pr(U\le\mu d)\le(C\sqrt\mu)^w,\qquad
  E z^U\le \left(\frac{Cwz}{d(1-z)}\right)^r
                                   \quad(0<z<1).
```

Apply the first estimate to the second round with input weight U and then the second estimate at $`z=C\sqrt\mu`$, for small fixed $`\mu`$. The chance a block has final weight at most $`\mu d`$ is at most $`(C\mu^{1/4}\sqrt{w/d})^w`$. Over all inputs the probability all four blocks have this property for some nonzero input is bounded by
$`\sum_{w=1}^d(C\mu\, w/d)^w<1`$
for sufficiently small $`\mu`$. Take $`\rho=\mu/4`$.

## 4. A supply of addresses

Fix $`0<\delta,\eta<1/4`$. Let $`d=\lceil C_0p\rceil`$, $`h=4d`$ and $`t`$ a power of two with $`c_1 k\le t\le c_2 k`$. First choose $`c_2>0`$ sufficiently small in terms of $`\delta,\eta`$, then take any smaller fixed $`c_1>0`$, and finally $`C_0`$ sufficiently large. There exist maps $`H_i:[n]\to[t]`$, $`1\le i\le h`$, such that simultaneously for every $`J\subseteq[n]`$ with $`\delta k\le |J|\le k`$ and $`Z\subseteq[h]\times[t]`$,

```math
\left|\frac1{h|J|}\sum_{x\in J}\sum_{i=1}^h {\bf1}_{(i,H_i(x))\in Z}
                   -\frac{|Z|}{ht}\right|\le\eta .                \tag{6}
```

Here and below domains that are powers of two are given their ordinary binary addresses. The cost of computing the entire list is

```math
O_{\delta,\eta,c_1,c_2,C_0}
       \left(m+\frac{kp}{\log(2+k+p)}+p\sqrt k\log(2k)\right).
                                                               \tag{7}
```

**Walk.** Use the first $`\log t`$ bits of the key as the initial vertex, and run $`h`$ steps of a symmetric stochastic matrix $`P`$ on the vertices, with uniform stationary law and
$`\|P-{\bf J}\|_{2\to2}\le\eta^3/100`$, where $`{\bf J}`$ averages the coordinates. Record the successive vertices as $`H_i(x)`$. We describe a matrix with a constant number of fair bits per step at the end of this section. Draw the bits for all steps at a key by a single order-$`k`$ law on $`O_\eta(h)`$ output bits using (4); this costs the first two terms in (7), up to constants. Thus on keys in one test all walks use independent bits.

For a prescribed $`Z`$, write $`\alpha_i`$ for the proportion of marked vertices at step $`i`$, and take $`D_i`$ diagonal with entries $`\exp(\theta{\bf1}_{(i,y)\in Z})`$. Use natural exponentials here. Starting from a uniform initial vertex, the moment generating function of the total count is
$`\langle1,D_1 P D_2 P\cdots P D_h 1\rangle`$
in the uniform inner product. For $`0<\theta\le1`$ set $`u_i=1+\alpha_i(e^\theta-1)`$. Since

```math
\|D_i^{1/2}P D_{i+1}^{1/2}\|\le
              \sqrt{u_i u_{i+1}}+e^\theta\eta^3/100 ,
```

splitting all diagonal factors gives the bound

```math
\exp\big\{\theta\sum_i\alpha_i+
                              h(\theta^2+\eta^3/20)\big\}.
```

Indeed the two end norms are $`\sqrt{u_1},\sqrt{u_h}`$, and $`\log_e u_i\le\alpha_i\theta+\theta^2`$.

**Fixed initial vertices.** For the tests with $`s=|J|`$ keys, each initial vertex occurs at most $`n/t`$ times. The average of the single-walk moment generating functions for these starts is at most $`n/s`$ times the uniform-start bound, by positivity. Independence and the arithmetic-geometric mean inequality bound the product by this enlarged estimate to power $`s`$. With $`\theta=\eta/2`$ the upper-deviation probability in (6) is at most

```math
(n/s)^s\exp(-\eta^2 hs/5).
```

Use the complement for the lower deviation. Sum over $`2^{ht}`$ choices of $`Z`$, at most $`(en/s)^s`$ choices of $`J`$ at size s, and the sizes. This is less than one: $`t/s\le c_2/\delta`$ can be taken arbitrarily small, while $`\log(n/s)\le p+\log(1/\delta)`$ is absorbed by taking $`C_0`$ large. This fixes the address circuit. No simultaneous independence on more than k keys was used.

**A small step circuit.** Here are elementary details to specify the walk. On $`a`$ vertices, choose $`D`$ independent uniform permutations, where $`D`$ is a sufficiently large constant power of two. For each set of $`s\le a/2`$ vertices, the probability that at least $`99Ds/100`$ of its outgoing edges stay inside it is at most

```math
2^{H_2(.01)Ds}(s/a)^{.99Ds}
```

where $`H_2`$ denotes binary entropy. Indeed choose the exceptional positions; the remaining images of distinct vertices under any one permutation are sampled without replacement. The bound on the number of exceptional sets follows by expanding $`(.01+.99)^{Ds}`$. A union bound using $`\binom as\le(ea/s)^s`$, $`s\ge1`$, gives lists with no such set.

Use the average of the permutations and their inverses, then make the step lazy with holding probability $`1/2`$. The resulting $`P_0`$ is positive semidefinite, and every set of size $`s\le a/2`$ has at least $`c s`$ outgoing weight for an absolute $`c>0`$. For any nonnegative $`f`$ supported on at most half the vertices, integrating cuts of $`f^2`$ yields

```math
\sum_{x,y}P_0(x,y)|f(x)^2-f(y)^2|\ge 2c\sum_x f(x)^2.
```

Cauchy–Schwarz after factoring the difference gives
$`\sum P_0(x,y)(f(x)-f(y))^2\ge c^2\sum f(x)^2`$.
For a general real function use the positive and negative parts after subtracting a median; the left side dominates the sum for the parts, and squared deviation from the median dominates that from the mean. Thus the norm off constants is at most $`1-c^2/2`$. A singleton causes no difficulty.

Split the address into two nearly equal halves and use the product of these chains on the two halves. The same bound off constants follows by taking tensor products of eigenvectors. A fixed number of iterations achieves the required norm. The laziness and choice of permutation, including its direction, use a constant number of bits. Each permutation on a half is a fixed lookup with $`O(\sqrt t)`$ entries and $`O(\log(2t))`$ output bits. Direct synthesis by singleton indicators on both halves and constant-size selection gives the last term of (7).

## 5. Full rank on every large support

Fix $`0<\epsilon<1/4`$, and choose $`\eta`$ sufficiently small in comparison with $`\epsilon\rho`$. Keep $`\delta>0`$ fixed for now. Use the preceding parameters with $`c_2`$ small enough, $`c_1=c_2/2`$, and take $`t`$ to be the largest power of two not exceeding $`c_2k`$. Choose a positive integer $`K`$ such that

```math
1+\epsilon\le\frac{Kht}{kd}
                                     \le1+2\epsilon .            \tag{8}
```

This is possible since $`h/d=4`$, with $`K`$ bounded independently of $`k,m,b`$. We can and do make $`c_2`$ smaller and $`C_0`$ larger if necessary so

```math
ht + k\log(en/k)\le \epsilon\rho kd/8,\quad
                         \eta<\epsilon\rho/8 .
                                                                 \tag{9}
```

Use the vectors from (5) and the fixed maps from (6).

There are fixed binary functions $`G_{ir}(x)`$, $`1\le i\le h`$, $`1\le r\le K`$, of total cost $`O(m+kp/\log(2+k+p))`$ with the following property. For independent uniform table bits $`D_{iry}`$, $`1\le y\le t`$, put

```math
F(x)=\sum_{i=1}^h v_i\sum_{r=1}^K G_{ir}(x)D_{ir,H_i(x)}
                                 \quad\text{in }\mathbb F_2^d .    \tag{10}
```

For every $`k`$-set $`T`$ of keys and every row mask $`X:T\to\mathbb F_2^d`$ nonzero on at least $`\delta k`$ keys, the bit $`\sum_{x\in T} X(x)\cdot F(x)`$ is uniform.

**Proof.** Draw the $`hK`$ bits of $`G`$ by (4) with order k, independently of the table bits. Given $`T,X`$, put

```math
Z=\{(i,y): X(x)\cdot v_i=0\text{ for every }x\in T
                                  \text{ with }H_i(x)=y\},
               \qquad \alpha=|Z|/(ht).
```

Empty buckets are included. By (5) a key in the support of X visits at least $`\rho h`$ unmarked buckets. Apply (6) to that support to see

```math
1-\alpha\ge\rho-\eta.                \tag{11}
```

Each unmarked bucket gives K independent fair coefficients of the corresponding table bits in the masked sum, under the random choice of G. Indeed a coefficient is the XOR of $`G_{ir}(x)`$ on the nonempty set of active keys in that bucket, and these sets of bit positions $`(i,r,x)`$ are disjoint. Thus the probability of missing the mask altogether is $`2^{-Kht(1-\alpha)}`$.

Counting all masks by $`2^{kd}`$ here would cost a constant factor. Instead fix $`T,Z`$. For each $`x\in T`$ put $`I_x=\{i:(i,H_i(x))\in Z\}`$. The row $`X(x)`$ annihilates those columns. By (5) and (6) on the **whole** set T, the log number of possibilities for X is at most

```math
\sum_{x\in T}(d-d|I_x|/h)
                             \le kd(1-\alpha+\eta).
```

Multiplying by the failure estimate, the exponent left is at most
$`-kd(\epsilon(1-\alpha)-\eta)`$.
By (9) and (11) this covers both the choice of $`Z`$ and the choice of $`T`$, with room to spare. Fix one successful G. Every required test now sees a nonzero linear form in the independent table bits, proving the claim. $`\square`$

## 6. Completion of the law and gate cost

A detail about large b matters here. If we just juxtapose independent d-bit blocks, a character on many keys might use very few keys in **each** block. Correcting each block separately could cost too much, since the logarithm in the cost of each correction might see only $`k+d`$ instead of $`k+b`$.

**One common correction.** There is a binary linear map

```math
E:\mathbb F_2^b\to\mathbb F_2^{b+\lceil\epsilon b\rceil}
```

whose nonzero images have weight at least $`\tau b`$, with $`\tau>0`$ depending only on $`\epsilon`$, and whose transpose costs $`O(b)`$. Indeed keep the identity and append $`\lceil\epsilon b\rceil`$ coordinates sampled independently with replacement from the length-$`4b`$ code in §3 at dimension b. At a fixed nonzero word the new coordinates have success probability at least $`\rho`$. The chance of fewer than $`\rho\epsilon b/2`$ ones is at most $`\exp(-c\rho\epsilon b)`$ by the independent binomial tail bound. Only words of original weight at most $`\tau b`$ need to be checked; choose $`0<\tau<\rho\epsilon/2`$ sufficiently small and use $`2^{b H_2(\tau)}`$ for their number. This proves existence. Combine repeats by XOR and use §3 for the transpose.

Take $`B=\lceil(b+\lceil\epsilon b\rceil)/d\rceil`$. Extend E by zero rows to $`Bd`$ rows. Thus

```math
Bd=(1+\epsilon+o(1))b                     \tag{12}
```

since $`d=O(p)=o(b)`$. Choose $`0<\delta_0<1/4`$, then take $`\delta=\tau\delta_0/2`$ in §§4–5. All choices there are now made with $`\epsilon,\delta_0`$ fixed. Take B copies of (10), using the same $`G,H_i,v_i`$ and fresh independent tables. Apply $`E^{\mathsf t}`$ to their concatenation, and add by XOR one independent b-bit function of order $`j=\lceil\delta_0 k\rceil`$ from (4).

Test a nonzero joint character on any k keys, that is, the sign of a binary linear form on the kb bits. If its support has size at most j the correction gives zero expectation. Otherwise applying E to the row masks produces at least $`\tau b\delta_0 k`$ ones. By (12) some d-bit block has at least $`\delta kd`$ ones, hence at least $`\delta k`$ active keys. This is a test in §5; independence of the tables between blocks gives expectation zero. By finite Fourier inversion the output law has exact order k.

**Accounting.** Write $`L_*=\log(kb/p)`$. The main lookups for each fixed $`i,r`$ in (10) across all blocks use one common address and B output bits. Since $`t\asymp k`$, $`B\asymp b/p`$, and $`L_*\le\ell=o(k)`$, the table lemma costs in total

```math
\frac{(1+o(1))hKt B}{\log(tB)}
       \ \le\ \big((1+2\epsilon)(1+\epsilon)+o(1)\big)
                                                     \frac{kb}{L_*}
```

by (8) and (12). The other gates to apply (10), including forming the products and applying the transposes in §3 and the last transpose, cost $`O_{\epsilon,\delta_0}(b)=o(kb/L_*)`$.

The fixed G and address circuits (7) also cost $`o(kb/L_*)`$. In fact $`m=\log k+p-1`$; writing $`x=b/p\to\infty`$ one has

```math
\frac{p L_*}{b\log(2+k+p)}\le
                   \frac{1+\log x/\log k}{x}=o(1),\qquad
   \frac{p\log(2k)L_*}{b\sqrt k}=o(1).
```

The single correction costs at most

```math
(C\delta_0+o(1))\,\frac{kb}{\ell}
```

with C absolute. Indeed $`w=b`$, $`1+\log(n/j)\le p+\log(1/\delta_0)=o(b)`$ and $`\log(2+m+b+j)\ge \ell/2-O_{\delta_0}(1)`$ in (4). The last XOR costs just b gates.

**Support.** The main uniform bits number $`hKtB`$. The correction can be supported on at most

```math
1+\sum_{u=1}^j\binom nu (2^b-1)^u
```

functions of the same cost. Take the convex combination for their character expectations through order j, and remove redundant points by affine dependence until at most dimension plus one remain. The log of this count is at most
$`jb+j\log(en/j)=(\delta_0+o(1))kb`$.
This proves the support assertion together with the cost estimates by letting $`\epsilon,\delta_0`$ tend to zero after the size limit (or using a diagonal sequence). This finishes (3), and $`L_*\sim\ell`$ under (1) proves (2). $`\square`$

The loss of $`\log p`$ in the upper denominator of (3) comes from synthesizing separate tables at different addresses. The proof pays for only one correction, but the very large tables at the main step still share each address across about $`b/p`$, not b, outputs.
