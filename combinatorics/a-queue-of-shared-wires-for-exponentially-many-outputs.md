# A queue of shared wires for exponentially many outputs
## Worst truth tables, parity families, and independence near the last order

*内部研究稿。未经外部评审或机器形式化，不作优先性主张。*

一根输出线可以指向任意一个已经算好的函数。在输出位极多时，这个选择本身就装得下相当多的信息。对一张有 $`n`$ 行、$`b`$ 列的任意真值表，若 $`b`$ 约为 $`2^{2n/5}`$，下文的结果是平均每列只要 **一道半门**。把一列各自拆成三块再拼起来会要两道门。这里让前缀相同的列合用一根不断更新的线；它一次可以把几列各自的一小段都算好。前一列已用完的位置，下一次就可以覆盖。

这个常数还适用于精确独立问题，即使不要求看全表，只要求任意 $`n-o(n)`$ 行都完全均匀。另一个更稀的例子是只看任意四行：$`m`$ 位输入上，取 $`2^m`$ 个输出位，就能做到每个输出平均一道门，并且支撑中的每一张表都满足这个门数上界。这里算的是实现抽到的函数要用多少门，不算怎样抽出它。

## 1. Results

Write $`\log=\log_2`$, $`n=2^m`$, $`N=2^n`$. A circuit has arbitrary Boolean gates of fan-in at most two, with inputs, constants, fan-out and wires free. Output positions are labeled and may repeat. For $`m`$ inputs and $`b`$ outputs let $`S(m,b)`$ be the largest minimum gate count. Let $`s(m,b,k)`$ be the least possible worst gate count on the support of a probability law which gives independent uniform $`b`$-bit strings on each set of $`k`$ distinct inputs. Separate circuits are allowed. In particular $`s(m,b,n)=S(m,b)`$. Limits below are as $`m\to\infty`$.

Set

```math
\begin{split}
 B&=\min(b,N),\\
 W(n,b)&=B\max\left(1,\frac{n}{\log(nB)}-1\right).
 \end{split}                                                       \tag{1}
```

**Theorem 1 (all widths and the last orders).**

1. Uniformly over all positive integer widths,

```math
S(m,b)\sim W(n,b).                              \tag{2}
```

2. If $`k=n-o(n)`$ and $`b=o(N)`$, then

```math
s(m,b,k)\sim W(n,b).                            \tag{3}
```

In both statements one may impose depth at most $`(1+o(1))m`$ in the upper bound, and the corresponding worst depth must be at least $`(1-o(1))m`$ even without a size limit.

For example if $`\log b/n\to a\in(0,1)`$ and $`k=n-o(n)`$, the answer in (3) per output tends to

```math
\max(1,a^{-1}-1).
```

One unit is saved by the wiring term in comparison with $`a^{-1}`$ until the one-gate floor takes over. In (2), the same floor persists up to $`N`$ and then it is the number of **possible** columns that matters. The restriction $`b=o(N)`$ in (3) is deliberate: already at $`k=n-1,\ b=N`$, we may sample all columns independently from the even words and compute all of them for $`N/2+o(N)`$ gates.

We also give the corresponding exponential-width parity problem. Let $`S_\oplus(d,b)`$ denote the maximum minimum gate count for $`b`$ linear forms on $`d`$ independent bits using XOR gates and the free zero. Here $`d`$ need not be a power of two. Put $`B_d=\min(b,2^d)`$.

**Theorem 2 (parity lists).** Suppose $`d\to\infty,\ \liminf(\log b)/d>0`$. Then

```math
S_\oplus(d,b)\sim B_d\max\left(1,\frac{d}{\log B_d}-1\right).
                                                                    \tag{4}
```

Depth $`(1+o(1))\log d`$ suffices simultaneously, and a list containing the sum of all inputs requires depth at least $`\log d`$. The same asymptotic size lower bound holds even allowing arbitrary binary gates. 

There is another application where $`k`$ can be much smaller than $`n`$. For $`2\le k\le n`$, define

```math
\begin{split}
 D_k&=\sum_{i=0}^{\lfloor k/2\rfloor}\binom ni,\\
 d_k&=\min\left(n,\ \left\lceil\log\sum_{i=0}^k\binom ni\right\rceil,\
                1+m\lfloor k/2\rfloor\right).
 \end{split}
```

**Theorem 3 (one gate on thinner projections).** If

```math
b=o(D_k),\qquad d_k\le(2+o(1))\log b,                  \tag{5}
```

then $`s(m,b,k)\sim b`$.

For every fixed $`k\ge2`$, putting $`j=\lfloor k/2\rfloor`$, one can take any $`b=o(n^j)`$ with $`\liminf\log b/\log n\ge j/2`$, **including** $`b=\lfloor n^{j/2}\rfloor`$. Another regime is $`k/n\to\kappa\in(0,1/2)`$, $`\log b/n\to a`$ and

```math
H_2(\kappa)/2\le a<H_2(\kappa/2),              \tag{6}
```

where $`H_2(x)=-x\log x-(1-x)\log(1-x)`$. Indeed $`\log\sum_{i\le xn}\binom ni=nH_2(x)+O(\log n)`$ for fixed $`0<x<1/2`$ by the largest term and Stirling's formula. The interval has positive length by strict concavity. These are sufficient ranges, not a proposed converse to (5).

The paper gives elementary proofs. The background is the counting and synthesis method of Shannon and Lupanov, and the use of small circuits in bounded independence (compare [Brehm, Ishai and Resch](https://arxiv.org/pdf/2606.07009)). We make no claim of being first to obtain a synthesis formula. What matters here is the precise contribution of free output choices at nonintegral aspect ratios and its transfer to **worst support** under projection requirements.

## 2. An XOR list in a given basis

We start with the upper bound in Theorem 2. At most $`2^d`$ different vectors are ever needed, so take $`B=B_d`$ vectors of coefficients, padding if necessary. Write

```math
l=\lfloor\log B-4\log d\rfloor,\qquad
              h=\max(1,\lfloor\sqrt{\log d}\rfloor).
```

For large d, $`l\asymp d`$. A dictionary on any predetermined set of at most l coordinates consists of the sums of all subsets of those basis vectors. It can be prepared in $`O(2^l)`$ gates at depth at most $`\lceil\log l\rceil`$ relative to the supplied inputs. Split the set into two nearly equal halves recursively and form each union by at most one XOR. The cost bound follows by summing the recursion, or induction with a sufficiently large constant. In particular we may afford $`O(d^2)`$ such dictionaries at total cost $`o(B)`$.

If $`d\le 2l`$, split into two sets of size at most l and join one entry from each per requested vector. Assume from now on

```math
d=rl+L,\qquad r\ge2,\quad 0\le L<l .
```

Divide the coordinate list into a prefix of length l, a middle of length $`l+L`$, and $`r-2`$ final pieces of length l. Sort the requests by their first l coefficients. Each class is divided into batches of size h except possibly the last batch. The number of nonempty batches is at most

```math
B/h+2^l=o(B).                            \tag{7}
```

This is a decision for the circuit designer, not a sort performed by the circuit. All labels are returned to their requested positions by wiring.

The prefix alone is a dictionary entry. The $`r-2`$ final pieces will each take at most one gate per request once its prefix and middle have been combined. For a batch of $`t\le h`$ requests with the same prefix, the remaining task of providing all $`t`$ prefix-and-middle sums costs at most

```math
t+\lceil tL/l\rceil                      \tag{8}
```

gates. If $`L=0`$, use one middle dictionary and the fixed prefix, at cost t. For $`L>0`$, here is the construction.

Arrange the middle coordinates cyclically, indexed from zero. Imagine an infinite tape with positions $`a\ge0`$, cell $`a`$ addressing coordinate $`a\bmod(l+L)`$. For request $`i=0,\ldots,t-1`$, prescribe the coefficients of its middle word at the L coordinates addressed by

```math
iL\le a<(i+1)L .
```

This gives $`tL`$ prescribed tape bits; pad the tape to the next multiple of l with arbitrary bits. Start one wire U at the common prefix, zero on the middle. In one update, write the next l tape bits to the corresponding l middle coordinates of U. This means adding **one** dictionary entry by XOR, for the difference between old and desired coefficients there. The wired entry is known during design. The l addresses in an update are all distinct.

After each update, discharge all requests whose tape intervals have just been completed. No bit still needed for these requests has been overwritten. Indeed the undispatched part just before an update had length strictly less than L, hence together with the new l cells occupies fewer than $`l+L`$ consecutive cells. Their addresses are distinct, including in the final padded update. For each completed request U thus agrees with its prefix and L prescribed middle coordinates. One further XOR with a dictionary entry on the other l middle coordinates supplies the full requested prefix-and-middle sum. Use fan-out; this last operation does not change U. This proves (8).

The necessary dictionaries, besides the prefix and final pieces, are cyclic l-intervals and complements of cyclic L-intervals in the middle. There are $`O(d)`$ of them. Combining (7) and (8), the number of gates is at most

```math
(r-1)B+BL/l+o(B)
               = (d/l-1)B+o(B).
```

Together the two cases give the upper bound in (4), since replacing l by $`\log B`$ changes the ratio by $`o(1)`$. The longest dependency after preparing the dictionaries uses at most $`h+1+r`$ gates. This is $`o(\log d)`$. 

For instance when $`d=5a`$ and $`l=2a`$, every pair in a common-prefix batch takes three gates after preparation. The update sets two disjoint a-bit parts of the middle, one for each of the two requests. The other two gates fill their respective complements. Formula (8) keeps the same accounting with an arbitrarily long period in the fractional part of $`d/l`$, without ever paying for that period as a depth.

## 3. Completion for truth tables

A list of n-bit coefficient vectors yields truth columns by taking the singleton indicators on $`m`$ input bits as basis. They cost $`O(n)`$ gates at depth $`O(\log(m+1))`$: complement the bits, split into two nearly equal sets recursively, and at each step form all indicators by conjunctions across the split. Since $`n=2^m`$, this extra depth is $`o(\log n)`$. Thus §2 gives the required upper bound whenever $`\liminf\log B/n>0`$. It also proves the even-column example after Theorem 1, or one can obtain that example by the dictionary construction on a basis of the even subspace followed by §2: take the sums of each singleton except the last with the last one as that basis.

Here is the elementary block synthesis in the other range. Suppose $`L=\log(nB)=o(n)`$ and choose a power of two v within a factor of two below $`\min(L^2,\sqrt{nL})`$. Then $`L=o(v),\ v=o(n)`$. Split the input into a block address and a position among v. Compute the indicators on the two parts at cost $`O(v+n/v+m)`$, at depth $`O(\log(m+1))`$. Break the positions into intervals of length $`l=\lfloor L-5\log L\rfloor`$ except for a possible short last one. On each interval prepare a dictionary of all subsets of its position indicators, as in §2. The total preparation cost is

```math
O\left(v+n/v+m+\lceil v/l\rceil\,2^l\right)=o(nB/L).
```

Here $`v\le L^2`$, $`2^l\le nB/L^5`$ and $`v/L\to\infty`$. For each block and output, join by balanced XOR one entry per interval, and gate by the block indicator. Combine the blocks by balanced XOR for each output. This costs at most

```math
(n/v)B\big(\lceil v/l\rceil+1\big)\sim nB/L .
```

The depth after the indicators is at most

```math
\lceil\log l\rceil+\lceil\log\lceil v/l\rceil\rceil
                              +1+\log(n/v)\le\log n+O(1).
```

This proves the upper bounds in (2) and (3) also in this case. The two ranges suffice by passing to subsequences of $`\log B/n`$.

## 4. The term from the output pins

We give the counting details to keep the second term when the answers are only a bounded number of gates per output.

With p input bits, the number of different maps to b labeled bits of minimum size at most s is at most

```math
\sum_{u=0}^s\frac{(C(p+u+2)^2)^u}{u!}(p+s+2)^b
        \le 2^{(s+b)\log(p+s+2)+O(s+p+1)}.                         \tag{9}
```

Indeed a shortest circuit has no two gates computing the same function: replace the later wire by the earlier one in any topological order. Number the gates arbitrarily, not necessarily in topological order. Every labeling gives a different description, since an automorphism fixing the inputs would have to fix the function at each gate. Allowing input pins to refer even to later gates overcounts. Use $`u!\ge (u/e)^u`$ for $`u\ge1`$, and $`u\log(1+(p+2)/u)=O(p+2)`$ to obtain the second inequality. The exponent b from the labeled output choices cannot be dropped.

Take $`p=d`$ in Theorem 2. We may use just $`B_d`$ outputs and repeat if needed. There are $`2^{d B_d}`$ different lists. Using the upper bound already proved, $`s=O(B_d)`$ for the worst list, so (9) gives

```math
s/B_d\ge d/\log B_d-1-o(1).
```

A list of different vectors requires $`s\ge B_d-d-2`$. The same two arguments cover arbitrary gates. In addition any gate of depth h depends on at most $`2^h`$ inputs, proving the depth requirement. This completes Theorem 2.

For Theorem 1 we may use just B outputs. In the case of (3) eventually $`B=b`$; for (2) set $`k=n`$. There are at least $`2^{kB}`$ different maps required, since a single prescribed k-set of rows must see every possible subtable. Write s for the relevant worst cost. When $`\liminf\log B/n>0`$, the already proved upper bound and (9) give

```math
s/B\ge n/\log B-1-o(1).                       \tag{10}
```

When $`\log(nB)=o(n)`$, $`s=O(nB/\log(nB))`$, and (9) gives
$`s\ge(1-o(1))nB/\log(nB)`$, as required. In (2), $`B`$ different columns can be demanded, whence $`s\ge B-m-2`$. We supply the corresponding bound for (3) next.

For the depth assertion fix even a single output bit. All $`2^k`$ patterns on a specified k-set must occur. A fan-in two circuit of depth h at that output unfolds to a formula with at most $`2^h`$ leaves. Embed it in the complete tree of depth h, allowing identity operations to pad. The number of descriptions is at most $`(C(m+2))^{2^h}`$, so

```math
h\ge\log k-\log\log(C(m+2)).
```

This proves the claimed relative lower bound in both cases.

## 5. Two collision bounds

In an admissible table let the b columns be $`F_i\in\mathbb F_2^n`$. For $`i\ne j`$, the random vector $`Z=F_i+F_j`$ is uniform on each k-coordinate projection. Thus any nontrivial character of weight at most k has zero mean on Z. We use this in two different ways.

**Nearly all rows.** In this case use the empirical measure $`\mu`$ of all b columns and

```math
\widehat\mu(w)=b^{-1}\sum_i(-1)^{w\cdot F_i}.
```

We have $`E|\widehat\mu(w)|^2=1/b`$ for $`1\le |w|\le k`$. Averaging the agreement of $`\mu`$ with a translate by a single bit flip gives

```math
0\le \sum_w(1-2|w|/n) E|\widehat\mu(w)|^2 .
```

Indeed the right side is $`N/n`$ times the expectation of $`\sum_{a=1}^n\sum_v\mu(v)\mu(v+e_a)`$, by character orthogonality. The weights sum to zero. On $`|w|>k`$ they are at most $`-q`$, $`q=2k/n-1>0`$ eventually. Set $`H_*=\#\{w:|w|>k\}`$. The total high-frequency energy is at most $`(1-1/b+H_*/b)/q`$, using $`|1-2|w|/n|\le1`$ in the missing low-frequency sum. Thus

```math
N E\sum_v\mu(v)^2
       \le N/b+(1+q^{-1})(1-1/b)+(q^{-1}-1)H_*/b .                  \tag{11}
```

When $`k=n-o(n),\ b=o(N)`$, this is $`(1+o(1))N/b`$. Hence at least one table has at least $`(1-o(1))b`$ different columns by Cauchy–Schwarz. In the exponential-width range this costs at least $`(1-o(1))b`$ gates, counting the $`m+2`$ free wires. Together with (10) and §4 this proves Theorem 1.

Notice the inclusion of **diagonal** pairs. The assertion needed for (3) does not require a bound of $`O(1/N)`$ on the probability of agreement of each pair.

**Thinner projections.** Characters of weight at most $`\lfloor k/2\rfloor`$ are orthonormal under the law of Z, by the vanishing above. The sum of those characters has second moment $`D_k`$, and equals $`D_k`$ at zero. Thus $`\Pr(Z=0)\le1/D_k`$ for each distinct pair. The expected number of equal unordered pairs is at most $`\binom b2/D_k`$. Each repeated occurrence beyond the first contributes at least one such pair, so

```math
s(m,b,k)\ge b-\binom b2/D_k-m-2.              \tag{12}
```

This gives the lower bound of Theorem 3, since $`d_k\ge m`$ and (5) implies $`m=o(b)`$.

## 6. Coding the basis rather than the rows

A binary matrix $`G`$ with n rows and d columns, any k of whose rows are independent, gives an admissible law: independently in each output column take $`Gz`$ with z uniform on d bits. The d coefficient columns of G can be prepared once. Thereafter any table in the support is a list of b sums on that basis, allowing dependencies between the basis functions if necessary. Thus as soon as $`d\le(2+o(1))\log b`$, $`d\to\infty`$, the remaining cost is at most $`(1+o(1))b`$ by Theorem 2. It is not necessary that $`b/2^{d/2}\to\infty`$.

There are three choices realizing $`d=d_k`$.

* For $`d=n`$, take the identity.
* For $`d=\lceil\log\sum_{i=0}^k\binom ni\rceil`$, take random independent fair entries. A specified nonempty sum of rows vanishes with probability $`2^{-d}`$; there are fewer than $`2^d`$ tests.
* With $`j=\lfloor k/2\rfloor`$ use the usual odd-power check from binary coding. Identify the n inputs with the elements of a field of size $`2^m`$ by a fixed binary basis and take the coefficient list

```math
1,\quad x,\quad x^3,\ldots,x^{2j-1}         \tag{13}
```

with field entries expanded in bits. Its length is $`1+mj`$. A nonempty sum of at most k rows that vanishes must use an even number $`t\le 2j`$ of elements. The sums of all powers through $`t-1`$, including the constant, then vanish by repeated squaring. This contradicts the invertible Vandermonde matrix on the t distinct elements.

For the first two choices we may simply prepare the columns at cost $`O(nd)`$ by singleton indicators. For the first, $`n\le(2+o(1))\log b`$ makes this $`o(b)`$. For the second, if $`k\ge6`$, $`d\ge\log\binom n6=6m-O(1)`$, so $`b\ge n^{3-o(1)}`$ and $`nd\le n^2=o(b)`$. If $`k\le5`$, the second entry in the minimum is strictly larger than the third for all sufficiently large m, by comparing $`k m-O(1)`$ with $`1+mj`$. For (13) use successive multiplications in a fixed polynomial basis, each in $`O(m^2)`$ gates: form all pairwise bit products, add along like powers, and apply the fixed linear reduction. The total $`O(jm^2)`$ is $`o(b)`$, since $`jm\le(2+o(1))\log b`$ and $`m=O(\log b)`$. This proves Theorem 3.

The two kinds of saving in this argument are different. For (3) the order k is so high that using all truth tables is already sharp, despite the freedom to change the law. In (5) one may instead pay for a much shorter list of coefficient functions, and the fact that every k-row law is exact is checked on that list before the synthesis. No assertion is made that an optimal law in other aspect ratios must be a subspace law.
