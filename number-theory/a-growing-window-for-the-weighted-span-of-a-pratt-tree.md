# A growing window for the weighted span of a Pratt tree
## Sifting whole columns with a growing number of forms

*Research draft. No distribution hypothesis on primes in progressions is used. The estimates below are upper bounds, not tail equivalences. No external verification or priority claim.*

> **导读**　给每个素数节点按对数的固定正次幂计费。把最贵路径的总价除以一次根尺度的费用，超过 u 倍的概率有多大？这里的 u 可以与输入一起增大，直到对数字长本身的一段幂次。在这个窗口，上界的负对数至少是 $`u\log u+u\log\log u-O(u)`$。这不是先取输入极限再令门槛上升，也没有用随机模型替代真正的素数。关键是同时防住两种错误：忽略稀有的终点，或把同一个终点的昂贵后续在所有前缀上一再放大。这里估计的是指定代价下的并行关键路径，不是总工作量，也不是实际因数分解所需时间。

### 1. The window

From a prime p move to any prime divisor of $`p-1`$, stopping at 2. Include the starting and terminal vertices. For a positive integer N define

```math
 S_\alpha(N)=\max_{\text{paths starting at a prime dividing }N}
                \sum_{q\text{ on path}}(\log q)^\alpha,
 \qquad \alpha>0,
```

with $`S_\alpha(1)=0`$. All logs are natural. Sampling N uniformly among primes or among integers, either through X or in $`(X,2X]`$, put

```math
 L=\log(2X),\qquad W=S_\alpha(N)/L^\alpha .
```

On the prime samples we may instead use $`W=S_\alpha(N)/(\log N)^\alpha`$.

**Theorem 1.** Fix $`\alpha>0`$ and $`0<\delta<\alpha/(3\alpha+2)`$. For a constant $`C=C_{\alpha,\delta}`$, uniformly for $`3\le u\le L^\delta`$,

```math
       \Pr(W>u)\ \le\
         \exp\{-u(\log u+\log\log u-C)\}.                            \tag{1}
```

As $`k\to\infty`$ with $`k\le L^\delta`$, the **uncut** moments satisfy

```math
       (\mathbb E W^k)^{1/k}\le (1+o(1))\,\frac{k}{e\log k}.           \tag{2}
```

For example, for linear cost in bit length the window in (1) for the natural-log normalization extends to every power below $`1/5`$ of the bit length. The same statement with bit lengths in both numerator and denominator is justified at the end. Distinct children are used, and merging repeated labels anywhere preserves the maximum, since the continuation depends only on the current prime.

The comparison is with [The weighted span of a Pratt tree](the-weighted-span-of-a-pratt-tree.md), Theorem 1, where the error after fixed exponential decay can be made smaller than any fixed negative power of L. Such an error alone would not imply (1) or (2). We include all the necessary sieve and moment arguments here, using the prime number theorem and Mertens estimates. We do not obtain a matching lower bound or assert boundedness of uncut exponential moments.

Here is the proof strategy. Stop a path at the first large multiplier. A fixed list of preceding small multipliers gives a family of prime values in one variable. The number of forms, the threshold between small and large, and the required accuracy now all grow. The estimates must work column by column, that is, with an arbitrary nonnegative test on the terminal prime, once a sparse set of starts is excised. A single centered square at the end of the list is not enough for our proof. Between the low and high squares we insert a band of primes on which we propagate concentration on auxiliary residue classes. This gives the small exceptional sets needed for the exponential tilt.

### 2. Dimensions and columns

Use dyads $`(x,2x]`$, $`x=2^d,\ t=\log x`$, writing $`\mathbb E_d,\Pr_d`$ for the prime sample on this dyad. We use this notation also at $`d=0`$, but the local estimates are only for large d. Fix

```math
 \tfrac14<\eta<\tfrac13,\quad \beta=(1+\eta)/4,\quad
 \varepsilon=(\beta-\eta)/4,\quad h=\lfloor t^\eta\rfloor,
 \qquad Y=\exp(t^\beta).
```

In particular

```math
  \eta<\beta<2\eta,\qquad 2\beta+\eta<1,\qquad 3\eta+\varepsilon<1.
```

Implicit constants in the local estimates may depend on $`\eta`$. In $`p_j=m_jp_{j+1}+1`$ call $`m_j\le Y`$ small, with t held at its initial value throughout this test. For $`0\le i<h`$ let $`\mathcal B_i(p)`$ list all primes q reached by i small multipliers and then a non-small one, with multiplicity over paths. Write R for the maximum number of consecutive small multipliers at the start, capped at h.

**Lemma 2.** There is a set of bad starting primes in each large dyad, of relative size at most

```math
        \exp\{-(1-\eta-\beta-o(1))h\log t\},                         \tag{3}
```

including all primes with $`R=h`$. Set $`a_t=t^{\eta+\beta-1}(\log t)^5`$. Then $`\Pr_d(R\ge i)\ll a_t^i`$ for $`1\le i\le h`$; and for any nonnegative function f on the primes,

```math
 \mathbb E_d\left[{\bf1}_{\rm not\ bad}
              \sum_{q\in\mathcal B_i(p)} f(q)\right]
      \le C a_t^i\sum_{j<d}\frac{\mathbb E_j f}{j+1}
               \qquad (0\le i<h).                                  \tag{4}
```

The constant does not grow with i; in particular it pays no logarithmic factor for $`i=0`$.

Fix a vector $`a_0,\ldots,a_{i-1}`$ of preceding positive small multipliers, of product U (empty product 1). Take $`Q<q\le2Q,\ Q=2^j,\ 0\le j<d`$, and put $`M=x/(UQ)`$. Every first child is at most x for large d. With last multiplier m and $`b=i+1`$, the prime forms required before q are

```math
        u_vqm+c_v,\quad 0\le v\le i,\qquad
        (u_i,c_i)=(1,1),\quad
        (u_{v-1},c_{v-1})=(a_{v-1}u_v,a_{v-1}c_v+1).
```

The coefficients are positive and at most $`bU`$, with $`\log U\le ht^\beta=o(t)`$. Since the first form is $`Umq+c_0`$, necessarily $`M\ge Y/2,\ M/4\le m\le2M`$, and all b forms exceed $`x^{.9}`$ for large t. Put

```math
       \Delta=\prod_v u_v c_v
                       \prod_{v<w}(u_vc_w-u_wc_v).
```

It is nonzero since each earlier form is a positive multiple of each later one plus a strictly positive constant. We have $`\log|\Delta|\ll b^2\log(2bU)\ll t^3`$; for $`b=1`$ the product is 1.

**Column bound.** For each such vector and Q, except for at most $`Q\exp(-t^{\eta+\varepsilon/2})`$ integers q (none if $`Q\le x^{.2}`$), the number of m for a prime q is at most

```math
        \begin{cases}
            C M/t & (b=1),\\
            M(Cb(\log t)^2/t)^b & (b>1).
        \end{cases}                                                 \tag{5}
```

The exceptional sets can depend on the entire vector and Q. In particular we will not intersect the good sets for all vectors and then multiply the error by their number.

We recall the elementary square. On any list of primes $`\ell>2b`$, with b forbidden residues at each and indicator $`J_\ell`$ of that event, use level z and put

```math
 Y_\ell=\frac{b-\ell J_\ell}{\ell-b},\qquad
 G=\sum_{a\le z}^{*}\prod_{\ell\mid a}\frac b{\ell-b},\qquad
 \mathcal U=G^{-2}\left(\sum_{a\le z}^{*}\prod_{\ell\mid a}Y_\ell\right)^2. \tag{6}
```

The stars restrict to squarefree indices supported on the list, including 1. On avoidance $`\mathcal U=1`$, and everywhere $`0\le\mathcal U\le z^2`$. Under independent uniform residues the factors have mean zero and second moment $`b/(\ell-b)`$, so $`\mathbb E\mathcal U=1/G`$. On an interval of length H the sum in any given class modulo a positive integer m coprime to the list is

```math
                     H/(mG)+O(z^4).
```

Indeed on the progression each of at most $`z^2`$ terms has period at most $`z^2`$ in the progression index and absolute value at most 1.

To lower-bound G one can use any sublist with $`b\sum(\log\ell)/\ell\le(\log z)/2`$. By the mean log of the index in the unrestricted product this gives at least half of
$`\prod(1-b/\ell)^{-1}\ge\prod(1-1/\ell)^{-b}`$ on the sublist. For example, at level $`Z=x^{.001}`$, use primes up to $`Z^{1/(4b)}`$, above $`2b`$ and avoiding divisors of an integer D with $`0\le\log |D|\ll t^3`$. Mertens estimates give

```math
 G\ \ge\ \left(\frac{c t}{b(\log t)^2}\right)^b ;
```

one factor of $`\log t`$ covers the omission of the small primes, the other covers $`|D|/\varphi(|D|)`$ (split the divisors at $`t^4`$). For $`b=1`$ and D equal to 1 or a prime we have $`G\gg t`$. Thus for $`Q\le x^{.2}`$, taking $`D=q\Delta`$, applying (6) to m with these primes proves (5), since $`M\ge x^{.8-o(1)}`$.

The same argument counts a run of i small steps, $`1\le i\le h`$, now using $`i+1`$ forms in the **last prime itself**, including that prime. The final value lies between $`x/(2U)`$ and $`2x/U`$, and the coefficients, nonproportionality and determinant bound are as before (use only slopes and determinants since the last constant vanishes). The sum over vectors costs

```math
              \sum 1/U\le(1+t^\beta)^i.
```

Divide by the number of root primes, of order $`x/t`$, and use $`(i+1)^{i+1}\le C^i h^i`$. This proves the asserted run bound, also at $`i=h`$.

Once (5) is proved, discard the roots having any exceptional column for a path of the specified type. For fixed vector and Q the exception costs $`O(MQ\exp(-t^{\eta+\varepsilon/2}))`$ by counting m trivially. After summation and division by $`x/t`$, this is smaller than (3), since there are $`O(t)`$ dyads and we sum $`1/U`$ as above. Also discard the roots with $`R=h`$. On the remaining roots, sum (5) with weight f using
$`\sum_{Q<q\le2Q} f(q)\ll Q\mathbb E_j f/(j+1)`$ over primes. The same inequalities give (4), completing the deduction of Lemma 2.

### 3. The middle primes: concentration on progressions

For the rest of (5) assume $`Q>x^{.2}`$. Put

```math
   w=t^{\beta-\eta}/10^5,\qquad z_0=e^w,\qquad
   z=\exp(t^\beta/1000),\qquad Z=x^{.001}.
```

The three lists are the primes $`\ell>2b`$ not dividing $`\Delta`$, up to $`z_0`$, from there through z, and from there through Z, respectively. Start with a model of independent uniform residues of q. No independence of the actual prime labels is assumed.

On the low list use (6) in m at level z, with the b roots for the chosen q if $`q\ne0\bmod\ell`$, and any **fixed** b distinct forbidden residues otherwise. The artificial rule is not needed at a prime q of the dyad. Write $`U_m`$ for this weight, G for its denominator before squaring. For any fixing of all low residues of q,

```math
 G\ge \left(\frac{cw}{(\log t)^2}\right)^b,\qquad
 \frac1M\sum_{\substack{M/4\le m\le2M\\ m\equiv a\bmod d'}}U_m
       \ll \frac1{d'G} .                                            \tag{7}
```

Here $`d'\le\exp(t^\beta/10)`$ has only primes above $`z_0`$, and the first estimate improves to $`G\gg w`$ for $`b=1`$. Indeed the whole low list qualifies for the log test since $`bw\le t^\beta/10^5`$; the interval error $`O(z^4)`$ is negligible even against $`M/(d'G)`$, as $`1\le G\le z`$. In fact the unrestricted product gives $`G\le\exp(O(b\log t))`$ by Mertens.

On the middle list use the actual indicator $`I_m`$ of avoiding all b zero values modulo every prime of the list. For $`\ell\mid m`$ this test is automatic since $`\ell\nmid\Delta`$. Put

```math
      \mu=\prod_{\rm middle}(1-b/\ell).
```

It is at least $`\exp(-O(b\log t))`$, and at most $`(Cw/\log z)^b`$ by Mertens. We prove, for $`j_0=\lceil t^{2\eta-\beta+\varepsilon}\rceil`$, that

```math
  \mathbb E_{\rm ind}\left|
        \frac G{M\mu}\sum_m U_m(I_m-\mu)
                 \right|^{2j_0}\le \exp(-c j_0 w),                  \tag{8}
```

uniformly given the low residues. Here and below the m interval is that in (7). The normalization inside this moment matters: just bounding the unnormalized error at precision $`\exp(-c w)`$ would not suffice, since $`b\log t`$ can be much larger than w.

Partition the middle list by $`A<\log\ell\le2A`$ with $`A=w,2w,\ldots`$, clipping the last range. Subdivide each range into at most $`1+C b/A`$ successive nonempty blocks with $`b\sum1/\ell\le A/32`$ per block (omit empty ranges). This is possible by greedy subdivision and Mertens, since every summand is tiny. For a block B,
$`\mu_B=\prod_{\ell\in B}(1-b/\ell)\ge e^{-A/16}`$. Any product of at most one prime per block has log bounded by

```math
        \sum_A 2A(1+C b/A)\le 4\log z+O(b\log t)< t^\beta/10 .
```

In particular (7) applies to all such products.

Reveal the blocks in order. After j blocks let $`\mu^{(j)}`$ be their partial product, $`I_m^{(j)}`$ the test so far. Maintain, for **every** modulus $`d'`$ made of at most one prime per still unrevealed block and every class a,

```math
 \left|\sum_{m\equiv a\bmod d'} U_m(I_m^{(j)}-\mu^{(j)})\right|
      \le j e^{-w/100}\,\mu^{(j)}\,\frac M{d'G}.                      \tag{9}
```

There are only polynomially many blocks in t. Initially this is exact. For the next block take $`d'`$ involving only blocks after it, and suppose the previous assertions hold. The conditional expected surviving mass in that class equals the old surviving mass times $`\mu_B`$, with relative error $`O(e^{-w/2})`$: the omitted divisors of each m in B have total $`b\sum_{\ell\mid m,\,\ell\in B}1/\ell\ll b t e^{-A}`$. Use (7) and (9) to bound the old mass by $`C\mu^{(j)}M/(d'G)`$, where j is the number of previously revealed blocks.

Changing one residue $`q\bmod\ell`$ in B changes the new mass by at most

```math
            C b\,\mu^{(j)}\,M/(d'\ell G).
```

Indeed the two values of that residue affect at most $`2b`$ classes in m modulo $`\ell`$; the zero residue gives no roots since all constants are units. Apply the **previous** assertions at modulus $`d'\ell`$. The sum of squared change bounds is at most
$`C b^2 e^{-A}(\mu^{(j)}M/(d'G))^2`$. Thus a deviation from the conditional expectation exceeding

```math
     \tfrac12 e^{-w/100}\mu_B\mu^{(j)}M/(d'G)
```

has conditional probability $`\le\exp(-e^{c A})`$. Here we used the elementary bounded differences inequality: expose the independent coordinates in succession; each difference of the martingale of conditional means lies in an interval of length at most the change bound a. Its conditional log moment generating function is at most $`s^2a^2/8`$, by bounding the tilted variance by $`a^2/4`$ and integrating twice. Multiplying and optimizing gives the stated estimate. The allowed deviation and the expectation error together preserve (9) for the next step.

Even after a union bound over all stages, moduli and classes, at most $`\exp(O(t^\beta))`$ choices, failure has probability at most $`\exp(-e^{c' w})`$. At the end use $`d'=1`$. On failure the normalized variable in (8) is at most $`C/\mu`$ by (7). This proves (8).

### 4. The high square

Apply (6) in q on the high list at level Z, with b forbidden roots of the b forms. For $`\ell\mid m`$ set the centered factor $`Y_\ell`$ to zero in the numerator, retaining the prime in the common denominator $`G_+`$. Write $`H_m`$ for the square, $`C_m`$ for its independent mean. Then

```math
 G_+\ge\left(\frac{c\log Z}{b\log z}\right)^b,\qquad
 C_m\le 1/G_+,\qquad H_m\ge1/2\ \text{on the required prime values}.  \tag{10}
```

Indeed, restrict the unrestricted product to $`z<\ell\le Z^{1/(4b)}`$ for the log test. This range is nonempty at large t since $`\eta+\beta<1`$. The discarded prime divisors of $`\Delta`$ have $`b\sum1/\ell=o(1)`$ in this range. The bound on $`C_m`$ follows by orthogonality. On avoidance the denominator sum lost in the numerator by suppressing a divisor $`\ell\mid m`$ is at most $`bG_+/(\ell-b)`$, by removing that prime from the squarefree index. The sum of these relative losses is $`o(1)`$ as well.

For any fixed low and middle residues define

```math
             V_1=\frac1M\sum_m U_m I_m (H_m-C_m).
```

Over independent high residues we claim

```math
            \mathbb E_{\rm high} V_1^2\le e^{-c t^\beta}.          \tag{11}
```

Here are details to keep track of the growing b. Expand a high square. On $`\ell\nmid m`$ use

```math
    Y_\ell^2=\frac b{\ell-b}
              -\frac{\ell-2b}{\ell-b}\,Y_\ell .
```

After this reduction, centering removes exactly the empty support. In the covariance for $`m,m'`$, active supports must agree by independence and centering of each factor. Where both m and $`m'`$ are units, the absolute mean of their two factors at a single active prime is at most

```math
  C\left(\frac{b^2}{\ell^2}
       +\frac b\ell\,{\bf1}_{\ell\mid D(m,m')}\right),\qquad
  D(m,m')=\prod_{v,w'}(u_v m c_{w'}-u_{w'}m'c_v),
```

since a coincidence of roots implies the divisibility indicated, and at most b roots can coincide. Where one factor is suppressed there is no active contribution. After absolute values and dropping squarefree index cutoffs, there are at most nine active choices per prime across a pair of squares, while the total inactive factor is bounded by $`(1+b/(\ell-b))^2`$. Thus for *all* pairs, even those with $`D=0`$, the absolute covariance is at most $`\exp(O(b\log t))`$, by Mertens and $`\ell>2b`$. The same bound holds for the uncentered second products.

When D is nonzero we can mark a single active prime, necessary in the covariance. Its summed cost is $`\ll t^{O(1)}/z`$, since $`\log |D|\ll b^2t`$; the other factors have the preceding product bound. For $`D=0`$ there are only $`O(b^2 M)`$ pairs, since each pair of indices specifies one ratio. Use (7) for the unrestricted weighted sums and $`U_m\le z^2`$ on the latter pairs. This bounds the variance by

```math
     \exp(O(b\log t))
       \left(t^{O(1)}/z+b^2 z^4/M\right)
```

and proves (11).

### 5. Returning to consecutive integers

It remains essential to justify the two moment estimates over an interval of q. In particular the middle test is not a single short trigonometric polynomial. Average q over **all integers** in $`(Q,2Q]`$. Let $`V_0`$ be the normalized variable in (8). We will show

```math
       \mathbb E_{(Q,2Q]} V_0^{2j_0}\le e^{-c j_0 w},\qquad
       \mathbb E_{(Q,2Q]} V_1^2\le e^{-c j_0 w}.                      \tag{12}
```

Constants c may decrease. Put

```math
                D_0=\lceil j_0 h(\log t)^2\rceil .
```

We have $`j_0 w\gg t^{\eta+\varepsilon}`$, $`j_0 w=o(t^\beta)`$, $`D_0\gg j_0 w`$, and

```math
         (D_0+j_0)\log z=O(t^{3\eta+\varepsilon}(\log t)^2)=o(t).
```

In either moment expand the centered parentheses first. Each term has a product of low squares, possibly a product of high squares or their means, and a joint middle avoidance test for at most $`2j_0`$ values of m. For each middle prime this last test avoids the union of the forbidden residues, of size at most $`2j_0 b`$. Use the upper and lower inclusion-exclusion truncations of consecutive orders $`D_0,D_0+1`$ in the number of **primes** hit. Their independent expectations differ by at most

```math
           \frac{(Cj_0 b\log t)^{D_0+1}}{(D_0+1)!}
                        \le \exp(-c D_0).
```

Indeed the gap is a single elementary symmetric function of the individual probabilities. These are two-sided bounds before taking expectations: for a point hitting $`m'`$ primes this is just alternating truncation of $`(1-1)^{m'}`$, with $`0^0=1`$. Multiply by the **nonnegative** low and high factors before expanding those factors, using both bounds to handle signs.

For either truncation the average over integers differs from its independent value by at most

```math
             Q^{-1}\exp(o(t))\times
             \begin{cases}1&\text{for the first moment in (12)},\\
                           Z^8&\text{for the second}.
             \end{cases}                                            \tag{13}
```

For clarity, each low square has at most $`z^2`$ terms of period at most $`z^2`$; similarly each high square with Z. A product involving up to $`D_0+1`$ middle prime events has period at most $`z^{D_0+1}`$ and the number of possible subsets is also at most $`z^{D_0+1}`$, by their distinct products. Local factors have absolute value at most one before multiplying by common normalization factors. For each resulting term its period average equals the independent residue average by the Chinese remainder theorem. The interval error is bounded by the period times a constant divided by Q. There are at most two high squares and at most $`2j_0`$ low squares. Summation over m after the powers of $`1/M`$, the centered expansions and the factors $`(G/\mu)^{2j_0}`$ cost at most $`\exp(O(j_0 b\log t+j_0))=\exp(o(t))`$. This proves (13), a negative power of x.

For the independent truncation gap the factors from different lists separate. After summing tuple weights, (7) gives at most $`C^{2j_0}`$ from the low factors with their $`1/M`$'s, and the high factors cost at most $`\exp(O(b\log t))`$ even with coincidences, by §4. All additional normalization and signs together with these costs still contribute at most $`\exp(O(j_0 h\log t))`$, absorbed by $`\exp(-cD_0)`$. This proves (12) by (8) and (11).

In particular, except on the stated number of integers in the column bound,

```math
            |V_0|\le1,\qquad |V_1|\le\mu/(GG_+),
```

by Markov's inequality and $`GG_+/\mu\le\exp(O(b\log t))`$. By (7) and the first estimate, $`M^{-1}\sum_m U_m I_m\ll\mu/G`$. By (10) and the second estimate, the number sought is at most

```math
          2\sum_m U_m I_m H_m\ll M\mu/(GG_+).
```

This is (5): multiply the three estimates at (7), just after (7), and at (10). In dimension one the factors are $`O(1/w)`$, $`O(w/\log z)`$ and $`O((\log z)/t)`$, leaving just $`O(1/t)`$. This finishes Lemma 2.

### 6. Deleting a bad vertex anywhere on a path

Fix a large cutoff T in the **logarithm of the label**. A prime in dyad d is exposed if $`t=d\log 2\ge T`$. Treat non-exposed primes as terminal, of cost zero. Write $`Z_d`$ for the probability in dyad d that some path, possibly of zero length, reaches an exposed bad prime, using the local test of Lemma 2 afresh at each vertex. Then $`Z_d=0`$ below the cutoff. For exposed dyads we claim

```math
             Z_d\ll \exp(-cT^\eta\log T)
                         +\sum_{j<d} Z_j/(j+1).                       \tag{14}
```

Indeed if a bad prime is reached before the first non-small step of the initial test, we need account for fewer than h small multipliers, or else the initial prime is itself bad. For each such vector the reached label is $`\asymp x/U`$ and uniquely determines the starting label. Its possible dyads have base logs $`t+O(1+ht^\beta)=(1+o(1))t`$. By (3), after division by the number of starts and summing $`1/U`$ over the vectors, this alternative costs at most

```math
 \exp\{-(1-\eta-\beta-o(1))h\log t\}
      \sum_{0\le i<h}(1+t^\beta)^i
       \le \exp(-c t^\eta\log t),
```

since $`2\beta+\eta<1`$. Otherwise the initial prime is good and a column in (4) reaches a prime with some bad continuation, whose indicator can be used as f. Sum over i. This proves (14), without any independence or restrictions on repeated labels.

By induction or multiplication of the factors $`1+C/(j+1)`$, we get, for all four samples, a probability at most

```math
                        L^{C}\exp(-cT^\eta\log T)                      \tag{15}
```

that any exposed bad label is accessible. For an integer sample sum over its possible prime divisors p: divisibility has probability $`O(1/p)`$, so the union bound costs at most $`C\sum_{j\ll L} Z_j/(j+1)`$. For a prime sample cover by whole dyads; their total prime count is at most a constant times the sample size, even for partial last dyads.

### 7. The exponential tilt

Use an auxiliary score $`S^\circ(p)`$: the exposed part of the maximum, set to zero if any exposed bad label is accessible from p. For integers take the maximum of these auxiliary scores over prime divisors. For $`p\in(2^d,2^{d+1}]`$ put

```math
        l_d=(d+1)\log 2,\qquad
        v\ge0,\qquad s_d=v l_d^\alpha,\qquad
        U_d=\mathbb E_d\big(\exp(vS^\circ(p))-1\big).
```

The parameter v is common across all dyads under consideration. Fix $`0<\rho<\eta`$ and suppose $`s_d\le\rho\log T`$ throughout. In each exposed dyad, for any fixed integer $`k\ge0`$,

```math
    \mathbb E_d[(1+R)^k e^{R s_d}]\ll_k1,\qquad
    \sum_{i<h}(1+i)^k a_t^i e^{i s_d}\ll_k1 .                          \tag{16}
```

This uses Lemma 2 and $`a_t T^\rho=o(1)`$, since $`\eta+\beta+\rho<1`$.

On a clean root, the score before the first non-small step (excluding its terminal q) is at most $`(1+i)l_d^\alpha`$ for some $`i<h`$, with $`i\le R`$. A path cut off earlier costs at most $`(1+R)l_d^\alpha`$. Thus

```math
  U_d\le C(e^{s_d}-1)+C e^{s_d}\sum_{j<d}\frac{U_j}{j+1}.             \tag{17}
```

In detail, bound the baseline by $`e^{(1+R)s_d}-1`$; the increments are at most the sum over all terminal q in the lists of
$`e^{(1+i)s_d}(\exp(vS^\circ(q))-1)`$.
For any clean root every exposed continuation is clean. On a root set to zero the same upper bound with nonnegative increments multiplied by the indicator of a good start still holds. Apply (16), (4) and
$`e^{(1+R)s_d}-1\le(1+R)e^{R s_d}(e^{s_d}-1)`$.
The subtraction of one avoids paying a constant at each of potentially many small children.

For small $`s_d`$, (17) alone could accumulate an unwanted power of L. Put
$`R_k(y)=\sum_{\ell\ge k}y^\ell/\ell!`$.
For $`A,B\ge0`$ and fixed positive integer k,

```math
       R_k(A+B)\le e^A(C_k A^k+2R_k(B)).
```

In fact the terms with powers of B below k total at most $`e^A\sum_{j<k}B^j A^{k-j}/(j!(k-j)!)`$. This polynomial is at most $`C_k A^k+B^k/k!`$ by considering $`B/A`$, and the other terms equal $`e^A R_k(B)`$. The constant 2 on the last term is independent of k.

Use this inequality on the maximizing path, with $`A\le(1+R)s_d`$ and B the scaled remaining score (zero if truncated early). For $`s_d\le1`$, writing $`J_d=\mathbb E_d R_k(vS^\circ(p))`$, the same column argument gives

```math
       J_d\le C_k' s_d^k+C_0\sum_{j<d} J_j/(j+1),
```

where $`C_0`$ does not depend on k. Indeed, in the continuation term one uses the separate bound $`A\le(1+i)s_d`$ on the i-th list and (16) with exponent zero. Choose k with $`\alpha k>2C_0+1`$. Since

```math
    \sum_{j<d} \frac{s_j^k}{j+1}
     =s_d^k\sum_{j<d}\frac{(j+1)^{\alpha k-1}}{(d+1)^{\alpha k}}
     \le s_d^k/(\alpha k),
```

induction gives $`J_d\ll_k s_d^k`$. Lower moments follow by Hölder from the k-th term. Hence $`U_d\ll s_d`$ for $`s_d\le1`$, and the sum of $`U_d/(d+1)`$ over these dyads is bounded.

For $`s_d\ge1`$, iterate (17) on $`1+\sum_{j<d}U_j/(j+1)`$. Its growth factor on each dyad is at most $`1+C e^{s_d}/(d+1)`$. Over any range from the first exposed dyad with $`s_j\ge1`$ through d, we have

```math
       \sum_j\frac{e^{s_j}}{j+1}
        \ll_\alpha 1+\int_1^{s_d} \frac{e^w}w\,dw
        \ll_\alpha e^{s_d}/s_d .
```

Compare all but the final term with the integral to their right under $`w=v((j+1)\log2)^\alpha`$; the final term is harmless since $`s_d\ll\log T\ll d+1`$. Thus, allowing $`L'=L+O(1)`$ to be the upper log of a dyad covering $`2X`$, we obtain on all four samples

```math
      \log\mathbb E\exp(vS^\circ(N))\ll e^s/s,\qquad
               s=v(L')^\alpha,\quad 1\le s\le\rho\log T.             \tag{18}
```

For integers the bound uses the same partial sum, since the exponential of a maximum minus one is bounded by the sum of the corresponding nonnegative differences over prime divisors. All prime dyads can instead be covered as in §6.

### 8. Removing the cut and taking moments

Given $`\delta<\alpha/(3\alpha+2)`$, choose $`0<\rho<\eta<1/3`$, with $`\eta>1/4`$, so that

```math
               \delta<\frac{\alpha\rho}{1+\alpha-\rho}.
```

For $`3\le u\le L^\delta`$ set

```math
           T=\left(\frac{L^\alpha u}{\log L}\right)^{1/(1+\alpha)},
           \qquad s=\log u+\log\log u,\qquad v=s/(L')^\alpha .
```

Then $`1\le s\le\rho\log T`$ for large L: the margin at the upper endpoint follows from the strict inequality just imposed, and $`\rho\log T-\log u`$ decreases with u. Also $`T^\eta\log T`$ exceeds $`u\log u+\log L`$ by a positive power of L, uniformly. Thus (15) is smaller than needed in (1).

Except for this event, the discarded part of a path has cost at most

```math
         O_\alpha((1+T)^{1+\alpha})=O_\alpha(uL^\alpha/\log L).
```

Indeed prime labels at least 5 have children smaller than half the parent; the final step from 3 costs only a constant. Markov's inequality and (18) now give

```math
 \log\Pr\{S_\alpha(N)>uL^\alpha,\ \text{no exposed bad label}\}
        \le -su+O(su/\log L)+O(e^s/s)
        \le -u(\log u+\log\log u)+O(u).
```

This proves (1). On primes normalized instead by their own logs, first drop $`p\le\sqrt X`$, of probability exponentially small in L. Apply the dyad result on each remaining whole dyad with its local upper log and with u reduced by a relative $`O_\alpha(1/L)`$ (bounded u is trivial). Take the window exponent slightly larger if necessary; the log scales are comparable. Sum as before.

For (2) use (1) with a slightly larger admissible exponent $`\delta'`$. Beyond $`L^{\delta'}`$ the deterministic $`W\ll_\alpha L`$ makes the k-th moment there $`o(1)`$ for $`k\le L^\delta`$. Up to $`k/(\log k)^2`$ the k-th root of the moment is $`o(k/\log k)`$; in between, use the tail integral and
$`\log u+\log\log u-C\ge (1-o(1))\log k`$.
The integral is bounded by $`\Gamma(k+1)/((1-o(1))\log k)^k`$. Stirling gives (2).

Finally, replacing $`\log q`$ by $`(\log 2)\lfloor 1+\log_2 q\rfloor`$ changes each path sum by at most $`O_\alpha(L^\alpha)`$, by summing $`O_\alpha((\log q)^{\alpha-1})`$ over the separated log labels. With the denominator on the matching scale this changes u by a bounded additive amount and a relative $`O(1/L)`$, harmless in (1) and (2); for the prime normalization use the same argument with L replaced throughout this last comparison by $`\log p`$. This proves the bit-length interpretation. No assertion about the work of discovering the prime factors is involved.
