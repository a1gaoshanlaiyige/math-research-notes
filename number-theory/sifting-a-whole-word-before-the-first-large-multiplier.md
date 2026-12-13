# Sifting a whole word before the first large multiplier
## A square-root window for the weighted span of a Pratt tree

*Research draft. One-sided bounds on actual primes, without a distribution hypothesis in arithmetic progressions. No external verification or priority claim.*

> **导读**　以前要等一个足够大的乘子出现，才把它前面的路径一起筛。这次把许多乘子乘起来看：即使每个都小，乘积也能提供足够的变化。代价是必须同时控制不同前缀上的多个同余条件。把一个未知子段写成斜率和常数项，这些条件会迫使所有可能的系数对落在一条直线上。再分截距大小便能数出这条线最多容纳多少个词。这把可随输入增长的上尾窗口从对数字长的立方根附近推至平方根附近。这里的“跨度”是指定节点代价下的关键路径，不是实际分解时间，也不是串行总工作量。

### 1. Statement and idea

All logarithms are natural. Start at any prime dividing N and move from p to any prime dividing $`p-1`$ until 2. Include the starting and final vertices. For $`\alpha>0`$ put

```math
   S_\alpha(N)=\max_{\rm paths}\sum_{q\ {\rm on\ path}}(\log q)^\alpha,
       \qquad L=\log(2X),\quad T=\log L,\quad W=S_\alpha(N)/L^\alpha,
```

taking the empty maximum at 1 as zero. Use the uniform prime or integer sample through X or in $`(X,2X]`$. On primes one may also use the denominator $`(\log N)^\alpha`$.

**Theorem 1.** Fix $`\alpha>0`$. For sufficiently large X set

```math
             B_\alpha=\frac{L^{1/2}}{T^{66+300/\alpha}}.
```

Uniformly for $`3\le u\le B_\alpha`$, and for $`k\to\infty,\ k\le B_\alpha`$, respectively,

```math
 \Pr(W>u)\le\exp\{-u(\log u+\log\log u-O_\alpha(1))\},\qquad
 (\mathbb E W^k)^{1/k}\le(1+o(1))\frac{k}{e\log k}.                    \tag{1}
```

These estimates include every fixed power of L below $`1/2`$. Moments are uncut. Bit lengths may be used consistently in the costs and normalization. No matching lower bound is asserted.

We use [C, *A common power window for all positive costs*](a-common-power-window-for-all-positive-costs.md), Proposition 2, **only** as a height cutoff. In [W, *A growing window for the weighted span of a Pratt tree*](a-growing-window-for-the-weighted-span-of-a-pratt-tree.md), §§2–7, one fixes all small initial multipliers, uses a large last one to control the joint prime values and then sums the bounds. The proof here replaces that sieve. The final exponential tilt will use the elementary argument of [W], §7.

There are two changes. First, we count a whole box of multipliers at once for each terminal label. One short piece of the word has enough total logarithm to randomize all the retained forms. If it contains many multipliers, we may have to give up sifting a few forms. A real line bound (§3) ensures that several modular tests on the remaining forms cannot pin down a large fraction of the words. Second, the cost of transferring moments from independent residues to integers depends on the **largest** prime tested so far. We take high moments only where the cost is low, changing their order at each stage (§5).

### 2. A stopping test on boxes

Work on a prime dyad $`(x,2x]`$, $`x=2^d,\ t=\log x`$, with uniform expectation and probability denoted by $`\mathbb E_d,\Pr_d`$. Use $`d=0`$ for the dyad containing 2; the local estimates are only for large d. Set

```math
 \begin{split}
  J&=\log t,\qquad K=t^{1/2}/J^{20},\qquad h=\lfloor K/J^{40}\rfloor,\qquad
       D=K/J^5,\\
  w&=J^5,\qquad \lambda=K/J^{10},\qquad z=e^\lambda,\qquad Z=x^{.001},
       \qquad a_t=K J^{12}/t .
 \end{split}                                                         \tag{2}
```

For a downward edge $`p_{j-1}=1+m_j p_j`$ use the dyadic box
$`M_j\le m_j<2M_j`$ with $`M_j`$ a power of 2. All steps while the test is running have $`M_j\ge2`$, as verified below; set $`r_j=\log M_j`$.

Stop at the first $`1\le b\le h`$ for which a suffix of positions $`1,\ldots,b`$ of length

```math
               1\le l\le\max(1,b/J^2)
        \quad\text{has}\quad \sum_{j=b-l+1}^b r_j\ge D.              \tag{3}
```

Use the shortest such suffix. If there is no stop by h the test fails. On a path still running after i steps, $`\sum_{j\le i}r_j<K`$. Indeed partition $`1,\ldots,i`$ into intervals with endpoints b and lengths at most $`\max(1,b/J^2)`$, by repeatedly removing from the right an interval of length $`\max(1,\lfloor b/J^2\rfloor)`$. There are $`O(J^3)`$ intervals, by geometric decrease above $`2J^2`$. Each sum is less than D. Thus even the actual product before the next step is below $`e^{2K}`$. Since the additive terms in the composition have sum smaller than this product (the sum of reciprocal prefix products is below 1), the current prime is $`>xe^{-2K}-1`$. This proves inductively that the test can run and never needs $`m_j=1`$.

Write $`\mathcal B_{b-1}(p)`$ for the primes reached at a stop at b, counted with path multiplicity, and R for the maximum number of steps still running at their end (zero is allowed, and R is capped at h).

**Lemma 2.** In each large dyad there is a bad set containing all roots with $`R=h`$, with

```math
        \Pr_d({\rm bad})\le e^{-c hJ},\qquad
        \Pr_d(R\ge i)\ll a_t^i\quad(1\le i\le h).
```

For every nonnegative function f on primes, and $`1\le b\le h`$,

```math
  \mathbb E_d\!\left[{\bf1}_{\rm not\ bad}
       \sum_{q\in\mathcal B_{b-1}(p)} f(q)\right]
    \ \le\ C a_t^{b-1}\sum_{j<d}\frac{\mathbb E_j f}{j+1}.             \tag{4}
```

In particular no logarithm is lost on the first stop.

We recall the elementary square. For primes $`\ell>2a`$ on a list, choose a forbidden set of a residues with indicator $`I_\ell`$. At level Y write

```math
 Y_\ell=\frac{a-\ell I_\ell}{\ell-a},\quad
 G=\sum_{s\le Y}^{*}\prod_{\ell\mid s}\frac a{\ell-a},\qquad
 \mathscr S=G^{-2}\left(\sum_{s\le Y}^{*}\prod_{\ell\mid s}Y_\ell\right)^2 .
                                                                         \tag{5}
```

Indices are squarefree and supported on the list; 1 is included. On avoidance the square equals one. Its mean on uniform independent residues is $`1/G`$ by orthogonality. The sum on an interval of length H in one class modulo n coprime to the list is $`H/(nG)+O(Y^4)`$: there are at most $`Y^2`$ terms with absolute value at most one and period at most $`Y^2`$ in the progression index. By the mean log index in the unrestricted product, G is at least half of $`\prod(1-a/\ell)^{-1}`$ on any sublist with $`a\sum(\log\ell)/\ell\le(\log Y)/2`$.

For the bound on R fix i multipliers of product $`U\le e^{2K}`$. In the last prime itself there are $`i+1`$ prime forms including that prime, with nonzero slopes and nonzero pair determinants. In fact each earlier form is a positive multiple of a later one plus a positive constant. The product of slopes and determinants has log $`O(t^3)`$. Use (5) at level Z omitting the prime divisors of that product. Taking primes through $`Z^{1/(4a)}`$, with $`a=i+1`$, gives $`1/G\le(CaJ^2/t)^a`$ by Mertens: the primes through $`2a`$ and the omitted divisors cost at most $`CJ`$ each as product losses per form, the latter by splitting at $`t^4`$. The last prime has size $`\asymp x/U`$, so the discrepancy is negligible and genuine values avoid the sifting primes. Sum using

```math
        \sum_{m_1\cdots m_i\le e^{2K}}\frac1{m_1\cdots m_i}
                  \le e^i\left(1+\frac{2K}i\right)^i ,
```

by inserting the power $`i/(2K)`$. On dividing by the prime count $`\asymp x/t`$ this proves the bound on R.

For a stop at b fix the entire box and a terminal dyad $`Q<q\le2Q,\ Q=2^j,\ j<d`$, considering only choices admitting a genuine path. In particular
$`\mathcal M=\prod_{j'=1}^b M_{j'}\le2x/Q`$.
There are at most $`C^b (K/(b-1))^{b-1}`$ boxes for $`b\ge2`$ and $`O(1)`$ for $`b=1`$. Indeed the first $`b-1`$ dyadic indices are positive with sum at most $`K/\log2`$, and the last one has $`O(b)`$ choices since $`x/(2Q)\ll 2^b\mathcal M`$. Retain the forms for $`p_0,\ldots,p_{b-l}`$, thus
$`a=b-l+1\ge b-b/J^2`$.

**Column assertion.** For each box and Q, except for $`Q\exp(-c\lambda)`$ integers q in this dyad, the number of multiplier tuples giving a genuine path for a prime q is bounded by

```math
           \begin{cases}
               C\mathcal M/t & (b=1),\\
               \mathcal M(C b J^5/t)^a & (b>1).
           \end{cases}                                                \tag{6}
```

For $`Q\le x^{.2}`$ this holds without exceptions. In fact $`M_b\ge x^{.8-o(1)}`$ then. Fixing preceding multipliers, use (5) in $`m_b`$, omitting as before the determinant and slope divisors. All tested values exceed $`x^{.9}`$ since the preceding product is below $`e^{2K}`$. For $`b=1`$ omit only 2 and divisors of q, so $`G\gg t`$. This gives (6) for small Q.

Assuming (6), discard roots having any exceptional path, besides those with $`R=h`$. Per box and terminal dyad the former cost $`O(x\exp(-c\lambda))`$ even counting all tuples at exceptional q. The logarithm of the total number of choices is $`O(J+h\log J)=o(\lambda)`$, since $`s\log(CK/s)`$ is increasing up to h. This proves the bad-set bound. Multiply (6) by the number of boxes, use
$`t^{b-a}\le e^{b/J}`$, and divide by $`\asymp x/t`$. After summing f over primes in each terminal dyad this gives (4), since for $`b>1`$

```math
        t(C b J^5/t)^a C^b(K/(b-1))^{b-1}\le C a_t^{b-1}.
```

Hence only the column assertion at $`Q>x^{.2}`$ needs proof.

### 3. A simultaneous bound on residue classes of words

Reverse the box order, writing the upward multipliers as $`n_i=m_{b+1-i}`$, with lower endpoints $`N_i=M_{b+1-i}`$. Use uniform independent integers in these intervals; expectation over these choices is denoted by $`\mathbb E_*`$. In the upward direction the forms are

```math
 F_0(q)=q,\qquad F_i(q)=1+n_i F_{i-1}(q)=A_iq+B_i,\qquad
 R_i=\frac{B_i}{A_i}=\sum_{v=1}^i\frac1{A_v},
       \qquad A_i=n_1\cdots n_i.
```

Here $`A_0=1,\ B_0=0`$; the retained indices are $`i\ge l`$. Crucially the **common** initial part $`1,\ldots,l`$ has $`\sum\log N_i\ge D`$.

Restrict to the set $`\mathcal A`$ of words for which the affine map of **every** nonempty contiguous subword has coprime coefficients. This is necessary since in a genuine path its output is a prime larger than its slope. For a primitive map $`v\mapsto Av+B`$ of a fixed-length word the coefficients determine that word uniquely. Indeed the final multiplier is $`\gcd(A,B-1)`$ by primitivity of the preceding subword; then divide and repeat. This includes one-letter words.

Define

```math
        \Delta=\prod_{i=1}^b A_i\prod_{0\le i<j\le b}
                               |A_iB_j-A_jB_i|.
```

It is positive and $`\log\Delta\ll t^3`$ even on the enlarged boxes, by $`\mathcal M\le2x/Q`$ and strict increase of the $`R_i`$. A query at a prime $`\ell`$ specifies an index $`i\ge l`$ and a class for $`R_i\bmod\ell`$, requiring also $`\ell\nmid\Delta`$.

**Lemma 3.** Given queries at distinct primes with
$`w\le V=\sum\log\ell\le D/100`$,

```math
        \Pr_*(\mathcal A\ \text{and all queries})\le
                              \exp(-c_0 V/J)                          \tag{7}
```

for an absolute $`c_0>0`$. The indices need not be equal.

If some $`i\le l`$ has $`\log N_i\ge V/1000`$, fix every other letter. In each queried ratio $`R_j`$, the part beyond $`R_{i-1}`$ is a fixed nonzero multiple of $`1/n_i`$ modulo the queried prime: the slopes are units, and $`R_j-R_{i-1}`$ is nonzero by the determinant restriction. Thus if the system is possible it specifies one class for $`n_i`$ modulo $`e^V`$, proving (7).

Otherwise split $`1,\ldots,l`$ successively into intervals of lower-end log sum at least $`V/8`$, stopping each as soon as it reaches this and omitting the final incomplete interval. There is an interval with log sum

```math
           V/8\le S\le .127 V
```

whose letters with $`\log N_i<J^3`$ contribute at most $`S/J^3`$. Indeed the completed intervals carry at least $`D-V/8`$ while all the small letters together contribute at most $`hJ^3\ll D/J^6`$. Fix all letters outside such an interval. It has at most $`3S/J^3`$ letters and exactly $`e^S`$ choices. Its map is $`y\mapsto Ay+B`$ with

```math
                 e^S\le A\le e^{1.01S},\qquad 0<B<A .
```

Since each query tests at or after the end of this interval, each is a linear condition

```math
                     B\equiv c_\ell A+d_\ell\pmod\ell
```

for fixed residues. Indeed the ratio at that point is the ratio before the interval plus $`(B+c')/(A'A)`$, where $`A'`$ is the fixed slope before it and $`c'`$ is the fixed ratio of the remaining subword up to the tested position (zero for an empty subword). All denominators are units for admissible choices.

Consequently there is at most one B per A. The determinant made from any three points $`(A,B)`$ by adjoining a column of ones is a multiple of $`e^V`$, but its absolute value is at most $`6e^{2.02S}<e^V`$. By uniqueness of decoding we are done if there is at most one point. Otherwise they lie on a real line

```math
                            Ay+B=u
```

with y,u fixed. We count words, not all lattice points on the line.

*Large intercept.* If $`|u|\ge e^{S/3}`$, separate a final subword with lower-end log sum between $`.19S`$ and $`.20S`$, possible by the bound on single letters. Its coefficients $`a',b'`$ obey $`a'\le e^{.21S}`$, $`0<b'<a'`$. For each fixing of the earlier letters the line reads $`a'y'+b'=u`$, with fixed $`y'`$. Thus $`|y'|\ge e^{.12S}`$ for large t if there is a solution. There are $`O(1+e^{.09S})`$ possible slopes $`a'`$, since $`|a'y'-u|\le e^{.21S}`$, each determining the suffix. This saves an exponential fraction.

*Small intercept.* Otherwise $`B/A`$ lies within $`e^{-2S/3}`$ of $`-y`$. Take an initial part of lower-end log sum between $`.47S`$ and $`.49S`$. Among the letters in it of log size at least $`J^3`$, a dyadic range $`E\le\log N_i<2E`$ contains r letters with $`r E\gg S/J`$, by pigeonholing over $`O(J)`$ ranges. Freeze all other letters of the interval. Expose these r letters in order. After earlier choices and at the next such letter n, the full ratio of the interval has the form

```math
                  R'+\frac{C'+E'}{A'n},
              \qquad 1\le C'\le2,\quad 0\le E'\le 2e^{-E}.
```

Here $`R',A'`$ belong to the already exposed prefix; the contribution after the term $`1/(A'n)`$ and before the next unexposed letter is fixed and included in $`C'`$. Starting with the next unexposed letter the rest is bounded by the geometric series, giving the stated bound on $`E'`$. Also $`A'n\le e^{.51S}`$. Hence

```math
                      |(-y-R')A'n-C'|\le 2e^{-E}+e^{-.15S}.
```

For each prefix this permits at most $`O(N_i e^{-E})`$ choices, including the possible rounding term since $`N_i\ge e^E`$ and $`E\le V/1000`$. The fraction left is at most $`(C e^{-E})^r\le e^{-cS/J}`$. This proves the lemma.

### 4. Survival in the independent middle bands

Use independent uniform residues of q, first up to $`z=e^\lambda`$. At primes up to $`e^w`$ use weight $`U=1`$ when $`b>1`$. When $`b=1`$, use (5) in $`n_1`$ at odd primes through $`e^w`$, level $`e^{4w}`$, with the forbidden residue solving $`1+n_1q=0`$, using a fixed one if q is zero there. That convention does not affect a genuine q. Then $`G\gg w`$ and $`U\le e^{8w}`$. Set $`g=1`$ or $`g=1/w`$, respectively. For **every** fixing of those low residues the initial measure

```math
        \nu(F)=\mathbb E_*[{\bf1}_{\mathcal A}U{\bf1}_F]
```

satisfies $`\nu(\text{all})\ll g`$, and for a set F given by queries in Lemma 3,

```math
                        \nu(F)\le Cg\,e^{-c_0 V/J}.                  \tag{8}
```

Here and below the query primes exceed $`e^w`$; $`c_0`$ may be reduced. For $`b=1`$ the query system specifies at most one class modulo $`e^V`$ for $`n_1`$, so (5) in that class gives (8), using $`N_1\ge e^D`$. The empty query list is included by taking $`V=0`$.

On the middle list $`e^w<\ell\le z`$, test that q avoids $`-R_i`$ at all $`i\ge l`$, **skipping** primes dividing $`\Delta`$ of the word. Elsewhere these a classes are distinct. Split the list by $`A<\log\ell\le 2A`$ with $`A=w,2w,\ldots`$, clipping the last range. Divide each range successively into at most $`1+C b J^2/A`$ nonempty blocks B with

```math
          a\sum_{\ell\in B}1/\ell\le A/J^2,\qquad
           \mu_B=\prod_{\ell\in B}(1-a/\ell)\ge e^{-2A/J^2}.
```

Use greedy division and Mertens; single terms are negligible. One prime per block gives total log

```math
                 \le 4\lambda+O(bJ^3)<D/100,
```

as required by Lemma 3. Write $`\mu_j`$ for the product of the first j block factors, and $`I_j`$ for the indicator of surviving through those blocks. Take $`\mu_0=I_0=1`$. For the full list, suppressing j, Mertens gives

```math
                 e^{-C bJ}\le\mu\le(C w/\lambda)^a.                 \tag{9}
```

For any system F of at most one query per future block, keep the quantities

```math
                      S_j(F)=\nu({\bf1}_F I_j)/\mu_j
```

where $`\nu`$ also denotes integration. We claim that, except with independent probability at most $`\exp(-\exp(c J^4))`$, for every j and F,

```math
       |S_j(F)-S_{j-1}(F)|\le g\,e^{-c_0 V/J} e^{-3A/J^2},          \tag{10}
```

using the scale A of block j. The union has at most $`\exp(O(D))`$ choices: the primes are encoded by their product, the classes by at most that many possibilities, and positions cost at most $`O(J)`$ bits per queried prime, each of log at least w. There are polynomially many stages in t.

Suppose all previous assertions hold. All the previous normalized masses are at most $`C g e^{-c_0 V/J}`$ by (8), since the accumulated $`e^{-3A/J^2}`$ is negligible. Write $`H_F=g e^{-c_0 V/J}`$. With q now random in block j alone consider
$`Y=\mu_B S_j(F)`$.
Its conditional expectation differs from $`\mu_B S_{j-1}(F)`$ by at most $`C H_F\mu_B e^{-A/2}`$, since for each word the omitted prime divisors of $`\Delta`$ in B have $`a\sum 1/\ell\ll t^{O(1)}e^{-A}`$. Changing one new residue at $`\ell`$ changes Y by at most

```math
                     C b H_F e^{-c_0 A/J}.
```

Indeed at most $`2a`$ extra query classes at that prime are involved, and the previous bounds apply with that query added. We need the **average** change as well. Given any already exposed part of this block, comparing two independent choices at $`\ell`$ and averaging over any remaining coordinates costs at most

```math
                            C b H_F/\ell
```

in mean absolute difference: each previously surviving word is affected with probability at most $`2a/\ell`$. Multiply the two bounds to control the conditional variance in the martingale of successive conditional means of Y. More explicitly, the variance of a conditional mean as the new coordinate varies is half the mean square of its difference for two independent values, to which the two bounds apply.

Thus the martingale differences for $`Y/H_F`$ are bounded by $`C b e^{-c_0 A/J}`$ with sum of conditional variances bounded by $`C b^2 e^{-c_0 A/J}\sum_{\ell\in B}1/\ell`$. Both are at most $`e^{-c_0 A/(2J)}`$ for large t. With difference bound m and variance bound v, the two-sided probability of deviation y is at most $`2\exp(-c\min(y^2/v,y/m))`$: apply $`e^u\le1+u+2u^2`$ for $`|u|\le1`$ to conditional exponential moments and optimize over parameters of modulus at most $`1/m`$. Take $`y=\mu_B e^{-3A/J^2}/2`$. The resulting bound $`\exp(-\exp(c A/J))`$ handles the union and the bias above, proving (10). In particular individual stage estimates hold in the independent model without any assumption on the low residues.

### 5. Changing the moment at every stage

Average now over all integers $`Q<q\le2Q`$, where $`Q>x^{.2}`$. Keep only $`F=\text{all}`$ in the quantities of §4. We want

```math
                    \nu(I)\le Cg\mu                                  \tag{11}
```

except for a fraction $`\ll e^{-c\lambda}`$. We do not transfer the full simultaneous assertion (10).

For block j of scale A set $`r=\lceil K/A\rceil`$, and $`V_j=(S_j-S_{j-1})/g`$. In the independent model (10) gives

```math
                 \mathbb E_{\rm ind}|V_j|^{2r}\le e^{-5rA/J^2}.
```

On its failure event the bound $`C e^{C bJ}`$ on $`|V_j|`$ from (8)–(9) still suffices. We transfer the same estimate, up to a factor two, to consecutive integers.

Expand the difference and take the box expectations over $`2r`$ words. For each term the only middle test is simultaneous avoidance up to block j or the preceding block for the respective words. At a prime this excludes a union of at most $`2rb`$ residues. Truncate inclusion-exclusion above and below at consecutive degrees

```math
              d_0=\left\lceil (K+r b)J^2\right\rceil,\quad d_0+1
```

in the number of **primes** hit. These are pointwise bounds, by alternating truncation at an integer hit count, so can be multiplied by all the nonnegative low squares before expanding those. Use both bounds because of the signs in the difference.

The independent gap, before the low squares, is at most

```math
                   \frac{(C r b J)^{d_0+1}}{(d_0+1)!}\le e^{-c d_0}
```

by the elementary symmetric sum of the hit probabilities. After averaging the tuples the low factors with $`g^{-2r}`$ cost at most $`C^{2r}`$ by (8) with no queries. Together with signs and the normalization by $`\mu_j`$ the cost is $`\exp(O(rbJ))`$, absorbed by the gap.

For either truncation the interval error after all expansions and normalizations is at most

```math
                Q^{-1}\exp\{O(A d_0+r w+r b J)\}.                    \tag{12}
```

Indeed the subsets are named by distinct products of size at most $`\exp(2A(d_0+1))`$. For each, the period is bounded by the same number. Low squares in q expand into $`\exp(O(rw))`$ terms of at most that period by (5); the choice at a nonunit residue is a function of just that residue. Local factors are bounded by one, and each period average is the independent mean by the Chinese remainder theorem. In (12) we use only

```math
                  A d_0+r w+r b J\ll K^2 J^2=o(t).
```

This is the point of changing r. A single order sufficient for the earliest range, used also for the whole middle list, would be too expensive here.

This proves the transferred moment estimate. Thus $`|V_j|\le e^{-A/J^2}`$ outside a fraction $`\ll e^{-3K/J^2}`$. Sum the exceptions and telescope the differences, using $`w=J^5`$ and polynomially many stages. This proves (11).

### 6. High primes

For each word take the square (5) in q over $`z<\ell\le Z`$ at level Z with the a forbidden classes as before. For $`\ell\mid\Delta`$ set the factor $`Y_\ell`$ in the numerator to zero, **retaining** that prime in the common denominator $`G_+`$. Call the square $`H_{\boldsymbol n}`$, and its independent high-residue mean $`C_{\boldsymbol n}`$. Then

```math
  G_+\ge(c t/(a\lambda))^a,\qquad C_{\boldsymbol n}\le1/G_+,\qquad
                H_{\boldsymbol n}\ge 1/2\ \text{on genuine paths}.
```

For the first bound restrict the log test to $`Z^{1/(4a)}`$, which exceeds z by (2); apply Mertens. The second follows by orthogonality. On avoidance each suppressed divisor $`\ell`$ costs at most $`aG_+/(\ell-a)`$ in the unsquared numerator, by removing that prime from its index. The total loss is negligible since $`\log\Delta\ll t^3`$. Put

```math
                 V_+=\nu\big(I (H_{\boldsymbol n}-C_{\boldsymbol n})\big).
```

Uniformly in low and middle residues,

```math
                        \mathbb E_{\rm high} V_+^2\le e^{-c\lambda}.  \tag{13}
```

To see this, expand the high squares. On nonsuppressed primes use

```math
                   Y_\ell^2=\frac a{\ell-a}
                            -\frac{\ell-2a}{\ell-a}Y_\ell .
```

Active primes refer to the retained linear terms after this reduction, including a factor that was already linear. Centering removes exactly the empty active support, and independent averaging of the product requires matching supports in the two words. At each active prime the absolute mean of the pair of factors is bounded by

```math
         C\left(\frac{a^2}{\ell^2}
                 +\frac a\ell{\bf1}_{\ell\mid D_*}\right),\qquad
         D_*=\prod_{i,j\ge l}(B_i A'_j-B'_j A_i),
```

where the prime superscripts denote the second word. There are at most a coincidences among the two sets of roots and a coincidence implies the indicated divisibility. Suppressed factors do not participate. After taking absolute values and dropping the index cutoffs, there are at most nine active choices per prime; inactive choices cost at most $`(1+a/(\ell-a))^2`$. The product bound on the absolute expansion is therefore $`\exp(O(bJ))`$, even for uncentered products. If $`D_*\ne0`$, mark one necessary active prime in the covariance. The sum of its upper bounds is $`\ll t^{O(1)}/z`$, since $`\log|D_*|\ll t^3`$. The other factors still satisfy the product bound.

For $`D_*=0`$ some two ratios are equal as rationals. Both words are in $`\mathcal A`$. Fix one word and the two indices. The reduced fraction fixes the full prefix of the second word through its tested position by §3. That prefix has at least $`e^D`$ possible choices in the full box. Thus the fraction of these pairs is $`\le b^2 e^{-D}`$ before low weights. With $`U\le e^{8w}`$, the bound

```math
     e^{O(bJ+ w)}(t^{O(1)}/z+b^2e^{-D})
```

proves (13).

For the integral average of $`V_+^2`$, repeat the transfer in §5 using the full middle list and $`d_0=\lceil K J^2\rceil`$. In each of the four products after expanding the two centered factors, multiply the pointwise truncations by the **nonnegative** low and high factors or means. The independent gap is now $`\le e^{-c d_0}`$ times $`\exp(O(bJ+w))`$ by the uncentered product bound. The interval error is

```math
                       Q^{-1} Z^8\exp(O(\lambda d_0+w))=o(e^{-t/10}),
```

since there are only two high squares. Hence (13) holds also for integers, with c possibly smaller. By Markov, $`|V_+|\le g\mu/G_+`$ except for a fraction $`O(e^{-c\lambda})`$, since the reciprocal of this threshold is at most $`\exp(O(bJ))`$ by Mertens applied also to the unrestricted product for $`G_+`$.

On the remaining prime q satisfying (11), the sought fraction of genuine words is bounded by

```math
                  2\nu(I H_{\boldsymbol n})\ll g\mu/G_+ .
```

The path tests are valid because every retained prime exceeds $`x^{.9}`$. By (9) this proves (6): for $`b=1`$ the factors $`1/w,\ w/\lambda,\ \lambda/t`$ give $`1/t`$, and for higher dimensions the factor $`w^a`$ is allowed. This finishes Lemma 2.

### 7. Paths on the clean part

Let $`t_0`$ be a large lower cutoff on the base logs t of dyads and expose primes only on dyads with $`t\ge t_0`$. All estimates of Lemma 2 are used at the local scale. The probability in a prime dyad d that a path reaches any exposed bad label, including its start, is denoted by $`Z_d`$. It vanishes below the cutoff. For exposed dyads we have

```math
              Z_d\le e^{-c h(t)J}+C\sum_{j<d} Z_j/(j+1).             \tag{14}
```

Indeed in addition to the initial bad event, there may be a bad vertex reached strictly before the stop. At such a prefix the multiplier product U is at most $`e^{2K}`$. Given the prefix, the reached prime of size $`\asymp x/U`$ determines the initial prime. There are $`O(1)`$ dyads to use for each fixed prefix, with base logs $`t+O(K)`$, hence with $`h(t')\log t'\sim h(t)J`$. By the sum over $`1/U`$ in §2, all prefixes together cost $`\exp(O(J+h\log J))`$, absorbed by Lemma 2. The remaining case uses (4) with f the indicator of reaching a bad label, summing the geometric series. Iterating (14) and for integers using $`\Pr(p\mid N)\ll 1/p`$ gives the bound

```math
                    L^C e^{-c h(t_0)\log t_0}                       \tag{15}
```

for the exceptional probability in all four samples. Indeed the product of the iteration factors $`1+C/(j+1)`$ is polynomial in L; rounding h is harmless by monotonicity of the unrounded expression for large t.

On primes use the span restricted to exposed vertices, set to zero if any exposed bad label is reachable. On integers take the maximum of this auxiliary score $`S^\circ`$ over prime divisors. Let $`L'=L+O(1)`$ be the log of the upper endpoint of a dyad covering $`2X`$. For
$`1\le s\le(\log t_0)/2,\ v=s/(L')^\alpha`$ we have

```math
                  \log\mathbb E\exp(v S^\circ)\ll_\alpha e^s/s.     \tag{16}
```

Here are details to identify the use of the stopping rule. With $`s_d=v((d+1)\log2)^\alpha`$, Lemma 2 gives

```math
     \mathbb E_d(1+R)^k e^{R s_d}\ll_k 1,\qquad
               \sum_{i<h}(1+i)^k a_t^i e^{i s_d}\ll_k1
```

for each fixed integer $`k\ge0`$, since $`a_te^s\le J^{-8}`$. On a clean root the initial cost in units of v is at most $`(1+R)s_d`$, including a possible early cutoff, and at most $`(1+i)s_d`$ before the child on the i-th list. Every exposed continuation there is clean. Thus $`U_d=\mathbb E_d(e^{v S^\circ}-1)`$ satisfies

```math
                 U_d\le C(e^{s_d}-1)+C e^{s_d}\sum_{j<d}U_j/(j+1)
```

by taking the baseline $`e^{(1+R)s_d}-1`$ and bounding the increments by their sum on the lists in (4).

For $`s_d\le1`$ use $`R_k(x)=\sum_{i\ge k}x^i/i!`$. For nonnegative A,B,
$`R_k(A+B)\le e^A(C_k A^k+2R_k(B))`$:
the terms below degree k in B, after removing $`e^A`$, are bounded by a homogeneous polynomial of degree k with B-degree at most $`k-1`$, hence by $`C_k A^k+B^k/k!`$. Apply this to the maximizing path. The baseline and (4) now give

```math
  J_d=\mathbb E_d R_k(v S^\circ)\le C_k' s_d^k+C_0\sum_{j<d} J_j/(j+1)
```

with $`C_0`$ independent of k. Choose k with $`\alpha k>2C_0+1`$. Since $`\sum_{j<d}s_j^k/(j+1)\le s_d^k/(\alpha k)`$ by integral comparison, induction gives $`J_d\ll_k s_d^k`$. Hölder on the lower powers now gives $`U_d\ll_\alpha s_d`$, with sum against $`1/(d+1)`$ bounded over these dyads. For $`s_d\ge1`$ iterate the preceding inequality for $`U_d`$ on $`1+\sum_{j<d} U_j/(j+1)`$. Its log growth is at most

```math
              C\sum_{1\le s_d\le s}\frac{e^{s_d}}{d+1}
                    \ll_\alpha 1+\int_1^s\frac{e^y}y\,dy
                    \ll e^s/s ,
```

by comparison to the right, with the last term harmless. This proves (16) on each prime dyad. It applies also to the integer samples by summing $`e^{v S^\circ(p)}-1`$ with the divisor probabilities; on primes a cover by whole dyads suffices.

### 8. The bottom and uncut moments

Take

```math
 t_0=L/T^{600/\alpha},\quad 3\le u\le B_\alpha T,\quad
 s=\log u+\log\log u,\quad P=\max(T^{20},uT).
```

Then $`s\le(\log t_0)/2`$ for large X, and
$`h(t_0)\asymp_\alpha L^{1/2}/T^{60+300/\alpha}`$.
Thus (15) is negligible at the claimed probability scale. By [C], Proposition 2, in the **original sample** the maximum number of vertices on any path is at most $`C P T^{500}`$ except with probability at most $`e^{-P}`$. On removing both exceptional events every path loses at most

```math
                    O_\alpha(P T^{500} t_0^\alpha)
                               \ll_\alpha u L^\alpha/T
```

at the bottom. Markov in (16) gives the log upper bound $`-su+O_\alpha(su/T+e^s/s)`$, proving (1) for the probabilities with room to increase the window by any fixed factor. The same proof on complete prime dyads above $`\sqrt X`$, using their own upper log scales, permits the denominator $`(\log N)^\alpha`$ by a relative change $`O_\alpha(1/L)`$. Smaller primes have probability exponentially small in L.

For the moments use $`W\ll_\alpha L`$ beyond $`B_\alpha\sqrt T`$ together with the tail at this point. This part of the k-th moment is $`o(1)`$ uniformly up to $`k=B_\alpha`$. Up to $`k/(\log k)^2`$ the k-th root costs $`o(k/\log k)`$; above that and up to the truncation, integrate (1) with $`\log u+\log\log u-O_\alpha(1)\ge(1-o(1))\log k`$. The resulting integral is at most $`\Gamma(k+1)/((1-o(1))\log k)^k`$. This proves the second bound by Stirling.

Finally, bit lengths multiplied by $`\log 2`$ change path costs by $`O_\alpha(L^\alpha)`$, or the same bound using the individual prime's log. Indeed one sums $`O_\alpha((\log q)^{\alpha-1})`$ over labels separated by at least $`\log2`$ on the log scale except possibly for the final step. The resulting bounded shift and relative normalization error do not affect (1). As before, the prime factors are already specified by the tree; this is not an analysis of the time needed to discover them.
