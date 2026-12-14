# Three bit flips at half the order of independence

*内部研究稿。未经外部评审或形式化，不作优先性主张。*

有 $`m`$ 位输入、$`n=2^m`$ 个键。每个键输出 $`b`$ 位，任取 $`k`$ 个不同的键都要得到精确独立的均匀值。一旦 $`b`$ 特别大，电路可以反复用同一根线，因而每个输出位的平均门数可以趋于零。这个转折发生在哪里？

本文在 $`k`$ 靠近 $`n/2`$ 时给出两层答案。第一层针对真电路。举例说，恰在 $`n/2`$ 阶时，至少一直到 $`b=2^n/n^{3/2}`$，门数仍须按先前的公式增长；如果阶数再加 $`\lceil\sqrt n\rceil`$，就能确定任意长输出的门数量级。第二层针对一个放松：只看两根线的平均距离分布与傅里叶能量。这时连 $`n/2`$ 两边的过渡区也能算清。特别是 $`n^{3/2}`$ 对这个放松是对的，不能据此断言它也是真问题的分母。下界的检验只用到了翻动至多三位。相反方向要造出同时通过所有距离检验的数表。

## 1. Results for circuits

Use binary logarithms. Let $`s(m,b,k)`$ be the least possible maximum number of gates of a sampled map in the support of a law on maps from $`m`$ bits to $`b`$ bits, independent and uniform on every $`k`$ distinct keys. Gates are arbitrary Boolean functions of fan-in at most two; wires, constants and fan-out are free. This measures each deterministic member separately and does not charge for sampling. Throughout $`m\ge1,\ b\ge1,\ 2\le k\le n`$. Put

```math
n=2^m,\quad N=2^n,\quad u=k-n/2,\qquad
 F(b)=m+b+\frac{k(b+\log(n/k))}{\log(2+m+b+k)} .
```

An argument of $`F`$ may be real. Constants in $`\asymp`$ are absolute unless indicated otherwise.

**Theorem 1.** There is an absolute $`c_0>0`$ with the following properties.
* If $`u\ge-c_0\sqrt n`$, then

```math
s(m,b,k)\asymp F(b)\qquad (b\le N/n^{3/2}).              \tag{1}
```

* If $`u\ge\sqrt n`$, then at **every** width

```math
s(m,b,k)\asymp F(\min\{b,Nu/n\}).                        \tag{2}
```

* If $`0\le u\le\sqrt n,\ b\ge N/\sqrt n`$, then

```math
N(1+u)/n\ \ll\ s(m,b,k)\ \ll\ N(m+u)/n .                  \tag{3}
```

Thus the order in (3) is determined if $`u\ge m`$. At $`u=0`$ there is a remaining factor of $`m`$.

We give more detailed bounds and sharpness of the **two-point relaxation** below. In particular (1) is not a claim that the circuit cost necessarily changes regime immediately beyond this range.

We use [S, *The cost of short outputs at the last orders of independence*](the-cost-of-short-outputs-at-the-last-orders-of-independence.md), Theorem 1 and its upper bound: it gives $`s\asymp F(b)`$ through $`b=\sum_{j\le\lfloor k/2\rfloor}\binom nj`$, and $`s\ll F(b)`$ without that restriction. The previous result for all widths above half order required $`u\ge\epsilon n`$, with constants depending on $`\epsilon`$. The two-point analysis here is self-contained. The classical binary orthogonal array bounds are relevant for the limiting one-column problem; see [Bierbrauer](https://doi.org/10.1002/jcd.3180030304) and [Bierbrauer, Gopalakrishnan and Stinson](https://doi.org/10.1137/S0895480194270950). The distinction for finite $`b`$ will be the prescribed nonzero spectrum in (5).

## 2. A two-point relaxation

A sampled circuit has $`b`$ truth columns, each an element of $`\mathbb F_2^n`$. Write $`\mu`$ for their empirical law including repetitions, and $`\widehat\mu(a)=\sum_z(-1)^{a\cdot z}\mu(z)`$. Define

```math
w_j=\sum_{|a|=j}E|\widehat\mu(a)|^2,\quad x_j=1-2j/n,\quad
 P_d^{(n)}(j)= E_{|D|=d}(-1)^{|D\cap J|}\quad (|J|=j).                \tag{4}
```

Here $`|a|`$ is Hamming weight, D is a uniform subset of the n positions and J is fixed. We use the following relaxation:

```math
\begin{split}
 w_0&=1,\qquad 0\le w_j\le\binom nj,\qquad
                 w_j=b^{-1}\binom nj\quad(1\le j\le k),\\
 &\sum_{j=0}^n P_d^{(n)}(j)w_j\ge0\qquad(0\le d\le n).
 \end{split}                                                       \tag{5}
```

The equalities follow because any nonempty parity on at most k keys gives b independent fair bits. Each inequality is the nonnegativity of
$`N E\sum_z\mu(z)\mu(z+{\bf1}_D)`$, by Parseval. In particular (5) is necessary. We impose no higher-point conditions.

Denote the maximum of $`\sum_jw_j`$ in (5) by $`R=R(n,k,b)`$. Since

```math
E\sum_z\mu(z)^2\le R/N ,
```

some circuit has at least $`N/R`$ distinct truth columns by Cauchy–Schwarz. This gives

```math
s(m,b,k)\ge N/R-m-2 .                      \tag{6}
```

Write $`A=N/b`$ and define

```math
R_* = A+
 \begin{cases}
      n(1+|u|)+n^{3/4}\sqrt A, & -c_0\sqrt n\le u\le0,\\
      \min\left(n+n^{3/4}\sqrt A,\ (n+\sqrt n\, A)/(1+u)\right),
                                      & 0\le u\le n/2 .
 \end{cases}                                                        \tag{7}
```

The two expressions at zero are comparable; there use the first.

**Theorem 2.** For a sufficiently small absolute $`c_0>0`$, uniformly in $`u\ge-c_0\sqrt n`$,

```math
R\asymp R_* .                        \tag{8}
```

The upper bound uses only distances 1, 2 and 3. For instance at $`k=n/2`$, $`R\asymp A+n+n^{3/4}\sqrt A`$. At the same $`k=n/2`$, if $`b/(N/n^{3/2})\to\infty`$, then $`R/A\to\infty`$. Thus even optimizing over **all** distances in (5) would not give a constant fraction of b by (6) there. The lower witnesses in (8) are feasible spectra, not asserted laws on circuits. The order remains unchanged if for odd b we impose the elementary floor $`w_j\ge\binom nj/b^2`$ for $`j>k`$: mix in a proportion $`1/b`$ of (14) below, or use (14) alone for $`b=1`$.

It suffices to consider large n, since $`1\le R\le N`$ and all statements extend to bounded n by changing absolute constants. For circuits a zero-gate law is impossible: in the same output bit no available wire gives one at the all-zero key and zero at the all-one key.

## 3. The cubic test

First assume $`u\ge0`$. Then $`P_1^{(n)}(j)=x_j\le-2(u+1)/n`$ for $`j>k`$, and
$`\sum_{j\le k}\binom nj x_j=\binom{n-1}k`$, by telescoping. Thus

```math
R\le1+A+\frac{n}{2(u+1)}
          \left(1+\frac1b\binom{n-1}k\right)
   \ll A+(n+\sqrt n\,A)/(1+u).                                      \tag{9}
```

This can lose a growing factor. If $`u=0`$, the binomial term in parentheses has size of order $`A/\sqrt n`$.

For the second bound let $`v=\max(-u,0)\le c_0\sqrt n`$ and set

```math
r=2v/n,\qquad
 q=\min\left\{\frac1{8(1+v)},
                     \sqrt{\frac{1+A/n^{3/2}}{1+A/\sqrt n}}\right\},
 \qquad Q(x)=(x-r)(x+q)^2 .
```

For sufficiently small $`c_0`$ and large n we have $`q\ge n^{-1/2},\ q\ge2r,\ nrq\le1/4`$.
Averaging signs on two and three positions sampled with replacement gives, at $`x=x_j`$,

```math
x^2=\frac1n+\frac{n-1}n P_2^{(n)}(j),\qquad
 x^3=\frac{3n-2}{n^2}x+\frac{(n-1)(n-2)}{n^2}P_3^{(n)}(j).
```

Indeed duplicates of a coordinate cancel in pairs. In the expansion
$`Q(x)=x^3+(2q-r)x^2+(q^2-2rq)x-rq^2`$
the nonconstant flip coefficients are nonnegative, and the constant coefficient is at least $`q/n`$. Hence for maximizing weights

```math
\frac qn R\le\sum_j Q(x_j)w_j
           \ll 1+A n^{-3/2}+A q^2 n^{-1/2}.                        \tag{10}
```

To see the upper bound, $`Q\le0`$ for $`j>k`$; on the rest its positive part is at most $`2(|x|^3+q^2|x|)`$. A binomial index of bias $`1/2`$ gives an average of n independent signs for x, with second and fourth moments at most $`1/n,3/n^2`$.

Write $`D_1=1+A/n^{3/2},\ D_2=1+A/\sqrt n`$. Multiplying (10) by $`n/q`$ gives

```math
R\ll n(1+v)D_1+n\sqrt{D_1D_2}
      \ll n(1+v)+n^{3/4}\sqrt A+A .                                 \tag{11}
```

Together with (9) this proves the upper half of Theorem 2.

## 4. Masks that pass every flip

We construct spectra for the other half. The following elementary estimate controls the many unused constraints. If $`l`$ is large, $`x=1-2j/l`$, and $`|x|\le r_0`$ for a sufficiently small absolute $`r_0>0`$, then

```math
\max_{3\le d\le l-3}|P_d^{(l)}(j)|
                           \le C(|x|+l^{-1/2})^3 .                   \tag{12}
```

Complementing the d-set preserves absolute value, so suppose $`d\le l/2`$. For $`d\le l/1000`$, successive values obey

```math
(l-d)P_{d+1}=lx P_d-dP_{d-1}.
```

Multiply the d-coordinate average by the sum of all l signs to verify this identity. Starting with $`1,x`$, induction up to any fixed target degree d in this range yields

```math
|P_d|\le [2(|x|+\sqrt{d/l})]^d .
```

Indeed with $`a=2(|x|+\sqrt{d/l})`$, $`|x|/a+(d/l)/a^2\le3/4`$, allowing division by $`1-d/l`$. For $`d\ge3`$ take three factors out at cost $`O(d^{3/2}(|x|+l^{-1/2})^3)`$; the rest absorb $`d^{3/2}`$. For larger d, orthogonality gives

```math
E_{J\sim {\rm Bin}(l,1/2)} P_d^{(l)}(J)^2=1/\binom ld
```

by averaging first over the two d-sets. Stirling's formula now makes the pointwise bound exponentially small: $`H_2(1/1000)>1-H_2((1-r_0)/2)`$ for small $`r_0`$, where $`H_2`$ is binary entropy. This proves (12).

**Three extra random bits.** In the rest of this section let $`l=n-3`$. For any law of an index j on l coordinates, extend it by adding an independent $`{\rm Bin}(3,1/2)`$ to j. Its d-th flip mean in n coordinates becomes

```math
\frac{\binom ld}{\binom nd} E P_d^{(l)}(j),                    \tag{13}
```

zero for $`d>l`$, since a test touching a fresh coordinate has zero mean. In particular, for a point j as in (12) the extended law has first mean $`(l/n)x`$, second mean $`\frac{\binom l2}{\binom n2}(l x^2-1)/(l-1)`$, and all means of orders at least three bounded in absolute value by $`C(|x|+n^{-1/2})^3`$. Indeed the three terminal indices not covered by (12) on l positions have ratio in (13) of order $`O(n^{-3})`$. This prevents tests close to the full parity from distinguishing choices of parity of j.

The iid spectrum

```math
(1-1/b)\delta_0+A\,{\rm Bin}(n,1/2)                 \tag{14}
```

always works, giving $`R\gg1+A`$. Here a probability law on indices is its vector of masses. All new masses below will be polynomial in n and added on $`[n/4,3n/4]`$ strictly above k. Whenever needed we take $`b\ge2`$; otherwise (14) suffices. Thus the individual upper bounds in (5) will hold.

**A supply of first flips.** For $`0\le u\le c_0\sqrt n`$, replace (14) by

```math
(1-1/b)\delta_0+
      A\,\operatorname{Ext}\big({\rm Bin}(l,1/2)|_{[0,k]}\big),       \tag{15}
```

where the restriction is not renormalized and Ext is (13). This still has exactly the prescribed masses through k. Besides the contribution $`1-1/b`$, its first flip mean is at least $`c A/\sqrt n`$, its second has absolute value at most $`C A(u+1)/n^{3/2}`$, and its higher ones at most $`C A/n^{3/2}`$. For the first two estimates, before extension, the truncated binomial flip sums are

```math
2^{-l}\binom{l-1}k,\qquad
 2^{-l}\binom{l-1}k(1-2k/(l-1)).
```

Indeed the sum through k of the coefficients of $`(1-z)^d(1+z)^{l-d}`$ is the coefficient at k after canceling one $`1-z`$. Use Stirling for the first estimate. For $`3\le d\le l-3`$ use the second moment in the proof of (12), and for larger d use (13).

**Nonnegative u in the central band.** To (15) add mass H at the extension of $`j_0=k+1`$, with $`|x_{j_0}^{(l)}|=|1-2j_0/l|=(2u+5)/l`$. The possible losses in flip means one, two, and all higher ones are respectively

```math
C H(u+1)/n,\qquad C H/n,\qquad C H/n^{3/2}.           \tag{16}
```

If $`A\le\sqrt n`$, choose $`H=\epsilon n/(1+u)`$. For a sufficiently small absolute $`\epsilon>0`$, all losses including the second and higher ones in (15) are covered by the constant mass $`1-1/b`$. This gives the required lower bound. Also, if $`A\ge c_1 n^{3/2}`$ for any fixed positive $`c_1`$, (14) suffices on its own.

It remains to handle $`\sqrt n\le A\le c_1n^{3/2}`$. Use

```math
H=\epsilon\min\{n^{3/4}\sqrt A,\ A\sqrt n/(1+u)\},\qquad
 y=\kappa n^{1/4}/\sqrt A,\qquad
 D=H/n+A(u+1)/n^{3/2}.
```

Fix $`0<\kappa<r_0/4`$. Taking $`c_1`$ sufficiently small gives
$`10/\sqrt n\le y\le\kappa`$.
Use also an extension at an index with $`1-2j/l\in[-2y,-y]`$. Such an index exists above k. Its second mean is at least $`c y^2`$, and its first and higher means cost at most $`C y,Cy^3`$ respectively by (12)–(13). Give it mass

```math
G=C_1 D/y^2 ,
```

with a fixed absolute $`C_1`$ large enough to cover both second losses. The added first-mean cost is $`O(D/y)`$; the added cost for every higher mean is $`O(D y)`$. More explicitly,

```math
\frac{D/y}{A/\sqrt n}\ll\frac{\epsilon+c_0\sqrt{c_1}}{\kappa},
                 \qquad
        D y\ll\kappa(\epsilon+c_0\sqrt{c_1}) .
```

Thus (15) pays the first loss including (16), and $`1-1/b`$ pays all remaining losses. Choose $`\kappa`$ first, then $`c_1,\epsilon`$ sufficiently small, using $`c_0\le 1/100`$. This proves the desired lower bound for this band: $`H`$ times a constant and the separate bound from (14) cover (7).

**Below half.** If $`v=-u>0`$, monotonicity of the relaxation in k already gives the value at zero as a lower bound. For the additional $`n v`$ term we may therefore assume v exceeds a sufficiently large constant. Start with (14) and add $`H=\epsilon n v`$ at the extension of $`k+1`$. Its first mean adds at least $`H v/n`$ since $`2v-5\ge v`$, its second can lose at most $`C H/n`$ and its higher ones at most $`C H/n^{3/2}`$. Put $`y=K/v`$ for a large fixed K. Taking the lower cutoff for v large enough gives $`10/\sqrt n\le y\le r_0/4`$. As before, an extension with $`1-2j/l\in[-2y,-y]`$ and mass $`C_1 H/(ny^2)`$ compensates the second loss. The first loss is now at most $`C H v/(nK)`$, and the higher losses at most $`C H K/(nv)`$. Take K large and then $`\epsilon`$ small. This proves (8) below half.

**Above the central band.** For $`u\ge c_0\sqrt n`$ the desired value is comparable to $`A+n/(1+u)`$. The simple genuine construction in the next section gives the second term: taking b independent columns uniform on a set of $`O(N(1+u)/n)`$ truth tables with scalar k-wise independence gives collision at least the reciprocal of that size. This finishes the proof of Theorem 2 once the construction is given. $`\square`$

## 5. A common dictionary and its affine restriction

For all $`u\ge0`$ there is a linear subspace of the truth cube, of size

```math
O(N(m+u)/n),                            \tag{17}
```

on which a uniform point gives a scalar k-wise law. To see this, take the orthogonal complement of a binary code whose nonzero words have weight greater than k. It works by orthogonality, since every tested nonempty character is outside the code.

For the code, take $`2^r`$ the greatest power of two at most $`n/(100(m+u))`$; if this bound is less than two, use just the zero code. Otherwise put $`h=n/2^r`$, and use as generator columns h copies of all the nonzero r-bit vectors, followed by h more columns. Each nonzero linear form gives weight $`n/2`$ on the first part. Choose the remaining columns independently and uniformly on all r-bit vectors. Every nonzero form has expected further weight $`h/2`$, so the probability it gives at most u more ones is at most $`\exp(-h/8)`$ by the fair binomial tail bound, since $`u\le h/4`$. A union bound gives the code and proves (17).

Compute all the truth tables in that subspace together. For example first compute all singleton functions of the keys, then a basis as sums of these indicators at total cost $`O(n^2+mn)`$. Add each new basis function to the preceding list of all sums to double the list, at a cost of at most one gate per new function. Each of the b outputs can independently choose any table by its wire. This is an upper bound for every b.

We can now finish Theorem 1. For $`b\le N/n^{3/2}`$, (7) gives $`R\ll A`$ throughout the indicated range, hence (6) gives the column bound for large b. For $`u\ge\sqrt n`$, $`R\ll A+n/u`$, hence the column bound is $`\gg\min\{b,Nu/n\}`$ before subtracting $`m+2`$. For $`b\le2^{n/2}`$, use [S, Theorem 1]: its range includes the term of weight $`\lfloor n/5\rfloor`$ for large n, and the cap in (2) exceeds $`2^{n/2}`$. For larger b, $`F(b)\asymp b`$, and likewise for the capped width in (2). Combine the upper bound of [S] with (17). Finally, for $`b\ge N/\sqrt n`$ and $`0\le u\le\sqrt n`$, (9) gives $`R\ll n/(1+u)`$. This proves (3) with (17). $`\square`$

## 6. What happens at arbitrarily large width?

For fixed $`m,k`$, let $`D_*`$ be the minimum support size of a probability law on the truth cube uniform on every k coordinates. The masses need not be equal. Let $`s_\infty`$ be the eventual value of $`s(m,b,k)`$ as b grows; it exists by monotonicity and by precomputing all truth tables.

**Proposition 3.** The number $`s_\infty`$ equals the least cost to compute together the support of some such law. In particular

```math
D_*-m-2\le s_\infty\le D_*+O(2^{n/2}+mn).
```

In the range of (1), $`s_\infty=(1+o(1))D_*`$ as n grows.

**Proof.** One direction is independent choice of wires. Conversely, for each b choose a sampled circuit of cost at most $`s_\infty`$ minimizing the sum of squares of the empirical Fourier coefficients on nonempty masks of weight at most k. This sum is $`O_n(1/b)`$ by (5). Ignoring output wires, only finitely many networks occur. On a subsequence the network is fixed and the empirical laws converge on its finite set of computed tables. Their limit has all tested coefficients zero and hence works. For the quantitative upper bound, compute all sums separately on each of two halves of the n singleton indicators. Each desired truth table now costs at most one more gate to join its two halves. Finally (1) at $`b=\lfloor N/n^{3/2}\rfloor`$ gives the asymptotic equivalence. $`\square`$

If one insists that the support be an affine subspace, even allowing arbitrary weights on it, (17) is best possible in order. Indeed the dual of its direction space must have minimum nonzero weight at least $`k+1`$, since every dual mask has constant parity on the support. Let r be its dimension. The binary Griesmer inequality gives, for $`u\ge0`$,

```math
n\ge\sum_{i=0}^{r-1}\left\lceil\frac{n/2+u+1}{2^i}\right\rceil .
```

To recall the proof, a word of minimum nonzero weight d leaves, after puncturing its d positions, a code of dimension $`r-1`$ and minimum weight at least $`\lceil d/2\rceil`$ if nonzero. For each word outside its span, add that minimum word if necessary to leave at most $`d/2`$ ones on those d positions. Iterate. The inequality implies $`r\le m`$, since already the first m terms sum to at least $`n-1+m`$ for $`m\ge2`$. For $`1\le r\le m`$ it gives

```math
n/2^r\ge r+\sum_{i<r}\lfloor u/2^i\rfloor
                            \ge r+u .
```

If $`r\ge m/2`$ this is enough, and otherwise $`n/2^r\ge\sqrt n`$ as well. The case $`r=0`$ is immediate. Thus affine support needs size $`\gg N(m+u)/n`$. This does not prove the same for arbitrary laws.

Finally the upper and lower estimates give a leading constant on some sequences, even without an affine assumption. Take powers of two $`h\mid n`$ with $`m=o(h),\ h=o(n)`$, and

```math
u=\left\lfloor h/2-\sqrt{2hm}\right\rfloor,\qquad
         b\succ N/\sqrt n\quad\text{and}\quad b\succ Nh/n ,
```

where $`\succ`$ means the ratio tends to infinity. Then

```math
s(m,b,k)\sim Nh/n .                       \tag{18}
```

Indeed (9) gives $`R\le(1+o(1))n/h`$. Use the same construction as in §5, now with $`2^r=n/h`$. For each nonzero form the probability of failure on the final h columns is at most $`\exp(-4m)`$, still summable over the forms for a union bound. The cost is at most $`Nh/n+O(n^2+mn)`$. This proves (18).
