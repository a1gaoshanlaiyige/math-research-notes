# A common power window for all positive costs
## A height cutoff for very small labels in a Pratt tree

*Research draft. No distribution hypothesis on primes in progressions. We prove the auxiliary height bound directly and use the indicated sieve argument from [W] for the span. No external verification or priority claim.*

> **导读**　节点按自然对数的 α 次幂收费。即使 α 很小，最长路径的上尾估计也可以一直用到对数字长的立方根附近，只差一个对数幂。做法是先只看最大的节点。剩下的小节点虽然便宜，却可能在路径上出现很多次。我们给这些节点另做一次带可调例外概率的高度估计，不再用每走一步就至少减半的最坏界。两次筛法不同：第一种要控制每个终点，第二种只要求某个立足点以上的一整段路可以合并估计。

### 1. The statement

Use natural logs and put $`L=\log(2X),\ T=\log L`$. Start at any prime dividing N and pass from p to a prime dividing $`p-1`$, stopping at 2. Let $`H`$ be the maximum number of vertices on one path, and let $`S_\alpha`$ be the maximum sum along one path of $`(\log p)^\alpha`$, $`\alpha>0`$. Both maxima include the first vertex and are zero for $`N=1`$. Use N uniform among the primes or among the integers, through X or in $`(X,2X]`$. Write $`W_\alpha=S_\alpha/L^\alpha`$, or use the denominator $`(\log N)^\alpha`$ on prime samples.

**Theorem 1.** Fix $`\alpha>0`$. For all sufficiently large X put

```math
               A_\alpha=15+200/\alpha,\qquad
               B_\alpha=L^{1/3}/T^{A_\alpha}.
```

Uniformly for $`3\le u\le B_\alpha`$, and for $`k\to\infty,\ k\le B_\alpha`$, respectively,

```math
 \Pr(W_\alpha>u)
   \le\exp\{-u(\log u+\log\log u-O_\alpha(1))\},\qquad
 (\mathbb E W_\alpha^k)^{1/k}\le(1+o(1))\frac{k}{e\log k}.            \tag{1}
```

In particular **every** power below $`1/3`$ is available for each fixed $`\alpha>0`$. These are one-sided estimates on actual primes. They also hold with bit lengths used consistently. Identifying equal labels in the graph preserves the span, but a sum over the whole graph, the time for finding factorizations and a finite-processor running time are different quantities.

Our companion [W, *A growing window for the weighted span of a Pratt tree*](a-growing-window-for-the-weighted-span-of-a-pratt-tree.md) gives the two estimates for any power below $`\alpha/(3\alpha+2)`$. We will use the proof of [W], §§2–7, not substitute a varying parameter into an asymptotic asserted there for fixed parameters. The new height cutoff in the following proposition allows us to move the bottom of that proof much closer to the top.

**Proposition 2.** For any real $`P\ge T^{20}`$,

```math
                       \Pr(H> C P T^{500})\le e^{-P}.               \tag{2}
```

Here C is absolute. The aim is a uniform tail in P, not the right order of H. Only powers of T are at stake in this auxiliary result. The rather large 500 keeps the proof short.

The height argument is based on the centered-link method and the prefix records and tree moment in *A single extra logarithm for Pratt height: Prefix records and a tree moment in a short band*. We give a proof with narrower bands. They let us waste powers of T in the short-link moments and a factor T at each small multiplier in the long-link calculation. No result from that manuscript is assumed. The two directions of reading matter: paths are estimated **upwards** in §§2–6 and **downwards** in §7.

### 2. Upwards in a thin band

Assume $`P T^{500}< L`$, since otherwise (2) follows from $`H\ll L`$ deterministically. Put

```math
    \Delta=T^{-4},\qquad V=P T^{500},\qquad
    k_0=\lceil P/T^{10}\rceil,\qquad M=\lceil32 P\rceil .
```

For $`V\le w\le L`$ work with primes in the band

```math
                 e^w<q\le e^{(1+\Delta)w}.
```

On primes write $`\mu(E)=\sum_{q\in E}1/q`$. An upward path in the band has $`q_0=q,\ q_i=1+m_iq_{i-1}`$ with $`m_i\ge2`$. Its weight is $`q/q_h`$ for h edges. For $`k_0\le k\le M`$, temporarily fix k, and let

```math
  R=\Delta w/k,\quad U=R/T^{64},\quad z=e^{U/100},
   \qquad A=w/(1000 k),\quad Z=e^A.                                 \tag{3}
```

In particular $`U\gg T^{432}`$. Short links have $`\log m_i<U`$, others are long. Use this same test even on a segment shorter than k.

**Lemma 3.** There is an exceptional set of $`\mu`$-mass at most $`e^{-8P}`$ in the band. From any q outside it, simultaneously for all these k:

1. The total weight of k-edge paths with at least $`k/2`$ long links is at most $`e^{-k}`$.
2. For each integer $`k/3\le h\le k`$, the total weight of h-edge paths with at least a quarter of the links short in **every nonempty suffix** is at most $`2^{-h/2}`$.

Only the starting prime is tested here. To see the use of the lemma, call a path clean in this band if all its vertices avoid the exceptional set. For every q in the band, total clean weight at length $`0\le k\le M`$ is at most

```math
                       \exp(C k_0 T-k/10).                          \tag{4}
```

For $`k<k_0`$ use $`\sum_{m\le\exp(\Delta w)}1/m\le1+\Delta w`$ per step. For larger k, on paths not covered by part 1, maximize over prefix lengths j the number of short links so far minus $`j/4`$. At a maximizing h we have $`3h/4\ge k/4`$ and every suffix of this prefix has the required property. Apply part 2 and then induction on the remainder, with the classification allowed to change there. After dividing by the right side of (4), the total is at most

```math
                   e^{-.9 k}+\sum_{h\ge k/3} 2^{-h/2} e^{h/10}<1.
```

Requiring only a positive fraction short on the full prefix, without a suffix condition, would not suffice in the moment below.

### 3. The short-link moment

We recall a square sieve for use here and later. At each prime $`\ell>2b`$ on a chosen list let J indicate membership in b forbidden residues. At level D form

```math
 Y_\ell=(b-\ell J)/(\ell-b),\qquad
 G=\sum_{a\le D}^{*}\prod_{\ell\mid a} b/(\ell-b),\qquad
 \mathscr U=G^{-2}
      \left(\sum_{a\le D}^{*}\prod_{\ell\mid a}Y_\ell\right)^2 .        \tag{5}
```

The stars refer to squarefree integers on the list, including 1. The square is one on avoidance, has independent-residue mean $`1/G`$ by centering and orthogonality, and is a sum of at most $`D^2`$ terms of period at most $`D^2`$ and absolute value at most 1. Hence the sum over an interval is its length divided by G plus $`O(D^4)`$, also if the variable runs on a progression with step prime to the list and length counts positions. The product $`\prod(1-b/\ell)^{-1}`$ on any sublist with $`b\sum(\log\ell)/\ell\le(\log D)/2`$ gives a lower bound for G after division by two, by the mean log index.

For part 2 let $`P_h(q)`$ denote the weight there, and set $`s=\lceil64P/h\rceil`$; thus $`64P\le sh\le 98P,\ s\ll T^{10}`$. Expand the s-th moment against $`\mu`$. Every vertex in the band has at most one smaller predecessor in the band dividing it minus one, by size. The paths therefore form a tree. Given the preceding paths, a new path follows an old prefix and then adds a fresh suffix, possibly empty. Its last old vertex specifies the prefix, so there are at most $`(1+sh)^s`$ shapes for the whole tuple. With d fresh edges in total, $`h\le d\le sh`$, every nonempty fresh segment has at least a quarter short by the hypothesis in part 2. Also

```math
      \prod_{\rm paths} q/q_h\le 2^{-(sh-d)}\prod_{\rm fresh}1/m_i,
      \qquad \sum_{\rm fresh}\log m_i\le s\Delta w .                 \tag{6}
```

Fix a shape and fresh multipliers occurring in some such tuple. The $`b=d+1`$ distinct vertices are affine forms in q of positive slopes, including q itself. All are primitive, since at a genuine tuple their values are prime above $`e^w`$ and their slopes are at most $`e^{\Delta w}`$. Distinct vertices give distinct forms and hence no two are proportional. The product of the slopes and the pair determinants is a nonzero integer of log absolute value $`O(b^2w)`$, since along each path slopes and constants have logs $`O(w)`$ when nonzero. Use (5) with $`D=e^{w/1000}`$, at primes above $`2b`$ not dividing this product and up to $`D^{1/(4b)}`$. The log test and Mertens give

```math
                         1/G\le(C b T^2/w)^b .
```

Indeed the omission of the small primes costs $`O(T)`$ per form, as does omitting the prime divisors of the determinant product by splitting at $`w^4`$, since $`\log w\le T`$ and $`b\ll w`$. The discrepancy $`O(D^4)`$ divided by a dyad's lower endpoint $`\gg e^w`$ is absorbed: $`b T=o(w)`$. Thus even summing over the $`O(w)`$ dyads, the reciprocal mass of eligible q is at most

```math
                          e^{O(T)}(C d T^2/w)^d .
```

We may now enlarge the ranges of the multipliers. In (6) use
$`\sigma=d/(s\Delta w)\le1/R`$ to replace each $`1/m_i`$ by $`m_i^{-1-\sigma}`$ at a total factor $`e^d`$. Each sum is $`O(1/\sigma)`$, but at a short position it is $`O(U)`$, with $`\sigma U\le T^{-64}`$. Including flag choices, the contribution per shape is bounded by

```math
 e^{O(T)}2^{-(sh-d)}
       \big(C s\Delta T^2 T^{-16}\big)^d
              \le e^{O(T)}2^{-sh} .                                 \tag{7}
```

Here $`s\ll T^{10}`$ really is needed. Shape costs are $`\exp(O(sT))=\exp(o(P))`$. Markov's inequality at $`2^{-h/2}`$ leaves at most
$`\exp(o(P))2^{-sh/2}`$, enough even after summing over k and h.

### 4. Counting long links from most starting points

Fix a pattern of k flags with $`a\ge k/2`$ long positions, and write

```math
 f_0(q)=q,\quad f_i(q)=1+m_i f_{i-1}(q)=A_iq+B_i,\quad
 A_i=\prod_{j\le i}m_j,\qquad R_i=B_i/A_i=\sum_{j\le i}1/A_j .
```

The weights of actual paths are at most $`e^k\prod m_i^{-1-1/R}`$, by $`\sum\log m_i\le \Delta w`$. Enlarge each multiplier range to $`2\le m_i\le e^{\Delta w}`$ subject to its flag. All enlarged $`\log A_i`$ are $`O(w^2)`$; also $`0<R_i<1`$.

**Low tests.** At a long position use $`D=z`$ in (5) with $`b=1`$, taking odd primes through D. At a short position group multipliers by $`d'\le\log m_i<2d'`$, with $`d'`$ an integral power of two, and use $`D=e^{d'/100}`$ instead. Exclude the residue of $`m_i`$ making $`1+m_i f_{i-1}(q)`$ zero, with $`f_{i-1}`$ replaced by 1 at primes where it is a nonunit. This convention is never needed on genuine paths and makes the number of exclusions constant. Multiply these squares to get a nonnegative $`\mathscr U(q,\boldsymbol m)`$ equal to 1 on genuine paths. At fixed multipliers it expands into at most $`z^{2k}`$ terms, bounded by one, with periods in q at most $`z^{2k}`$, involving only primes at most z.

Uniformly in **every** integer q,

```math
 \sum_{\boldsymbol m}\mathscr U(q,\boldsymbol m)
                  \prod m_i^{-1-1/R}
           \le (CT)^{k-a}(CR/U)^a z^{-a_0},                         \tag{8}
```

also if any $`a_0`$ specified long positions must each lie in one prescribed class modulo a prime above z. The classes can depend on earlier multipliers. To prove it, sum backwards. For one short group (5) and partial summation give
$`O(d'/G+D^4 e^{-d'})=O(1)`$
since $`G\gg d'`$ by Mertens and the log test; there are $`O(T)`$ groups. At a long position $`G\gg U`$ and partial summation gives $`O(R/G+z^4 e^{-U})`$. On a restricted progression the main term has an extra factor at most $`1/z`$, and the same discrepancy is negligible. All constants in (8) are absolute. This proof works in succession across two copies of a path as well, if restrictions in the second can depend on the first.

**High tests.** At each long position sieve in q over $`z<\ell\le Z`$, at level Z, with

```math
 Y_{\ell,i}=\frac{1/\ell-{\bf1}_{\ell\nmid A_i,\ \ell\mid f_i(q)}}{1-1/\ell}.
```

Use the denominator $`G_+`$ in (5) on that list with $`b=1`$, even where the displayed factor is constant. The square $`\Lambda_i^2`$ is 1 on genuine paths. Write it $`C_i+V_i`$, with $`C_i`$ its independent high-residue mean at the given multipliers. Set

```math
             X_{\ell,i}={\bf1}_{\ell\nmid A_i}
                            ({\bf1}_{\ell\mid f_i(q)}-1/\ell).
```

We claim

```math
 \begin{split}
  0\le C_i&\ll U/A,\qquad |V_i(q)|\le\exp(C T^{69})\quad(1\le q\le e^{2w}),\\
  V_i&=\sum_{S\ne\varnothing} b_i(S)\prod_{\ell\in S}X_{\ell,i},
  \quad \prod_{\ell\in S}\ell\le Z^2,\quad
  |S|\le C T^{68},\quad |b_i(S)|\le \exp(C T^{68}).
 \end{split}                                                         \tag{9}
```

Indeed $`G_+\gg A/U`$ by restriction to $`\ell\le Z^{1/4}`$, Mertens and the log test. In the unsquared sum, first group by the part of the index avoiding divisors of $`A_i`$. The constant factors left on these divisors give at most
$`\prod_{\ell\mid A_i,\ \ell>z}(1+1/(\ell-1))=1+o(1)`$,
by the bound on $`\log A_i`$. Orthogonality on the other primes gives the claimed mean bound. In expanding the square, both $`Y_{\ell,i}`$ and its square have a constant part $`O(1/\ell)`$ and an $`O(1)`$ multiple of $`X_{\ell,i}`$, including at suppressed primes. There are at most three nonempty choices in the two indices at a prime. Products of constant contributions after absolute values are bounded by
$`\prod_{z<\ell\le Z}(1+C/\ell)\le\exp(O(T))`$.
Thus the coefficient bound follows from $`|S|\le2\log Z/\log z\ll T^{68}`$; centering deletes exactly the empty support. Finally, there are $`O(w^2)`$ primes dividing a positive $`f_i(q)`$ in the displayed q range. Sum over at most $`C T^{68}`$ of these hits and use $`\prod(1+1/\ell)`$ for all other factors. This gives the pointwise bound in (9).

For a subset I of the long indices, $`\ell_0=|I|`$, put

```math
 F_I(q)=\sum_{\boldsymbol m}\mathscr U(q,\boldsymbol m)
        \prod_i m_i^{-1-1/R}
        \prod_{i\in I}V_i(q)\!
        \prod_{\substack{i\ \mathrm{long}\\ i\notin I}} C_i .
```

The actual path weight on this pattern is at most $`e^k\sum_I F_I(q)`$ by positivity **before** expansion. If $`\ell_0\le k/T^{70}`$, (8) and (9) bound the absolute value by

```math
     (CT)^{k-a}(CR/A)^a\exp(O(\ell_0 T^{69})).
```

The omitted $`A/U`$ factors fit inside the exponential. Since $`R/A=1000\Delta`$ and $`a\ge k/2`$, this covers the tilt $`e^k`$, all $`4^k`$ pattern and subset choices, with a remainder at most $`e^{-2k}`$ for large T.

### 5. The centered part

Let $`\ell_0>k/T^{70}`$ and $`Q/2<q\le Q`$ be one of the dyads meeting the band. We show, on **integers**,

```math
                \frac1Q\sum_{Q/2<q\le Q}|F_I(q)|^2
                                    \le e^{-P T^2}.                \tag{10}
```

This spare precision is why very coarse polynomial factors in T are allowed.

First replace each term by a complete residue average, with the relative interval length. In two copies the joint choices of supports in (9) number at most $`Z^{4k}`$, by their products, and their total modulus is at most $`Z^{4k}`$. Low terms contribute at most $`z^{4k}`$ to each bound. The error is therefore at most

```math
        Q^{-1} Z^{8k} z^{8k}\exp(O(kT^{69}))\le e^{-w/2}.
```

Here $`Q\ge e^w`$, (3) fixes $`k\log Z=w/1000`$, and the exponential covers the coefficient bounds, the means, and even unrestricted harmonic lengths. By the Chinese remainder theorem low and high residues now separate. **Reconstitute** the nonnegative low weights so that we can use (8). Only the high expansion will be summed absolutely.

Order the $`2\ell_0`$ positions in the centered products first by copy and then in increasing index. A high prime in their supports must occur at $`a_\ell\ge2`$ positions, by centering at a single position. We can drop zero terms so all slopes at these occurrences are units. For this prime expand the product of the $`X_{\ell,i}`$'s by choosing a set of hits. If no hit is chosen, the absolute value is $`\ell^{-a_\ell}`$. For r positive hits at indices including the first hit $`i_0`$ in the order (indices retain their copy), the absolute value after averaging is at most

```math
        \ell^{-1}\ell^{-(a_\ell-r)}
           \prod_{\mathrm{hits}\ i\ne i_0}
                         {\bf1}_{R_i\equiv R_{i_0}\bmod\ell}.          \tag{11}
```

All hits must impose the same class on q. This is a calculation over the high root residues, not over the multipliers.

Consequently after extracting a factor $`1/\ell`$ for each used prime, there are $`a_\ell-1`$ additional charges. A charge either contributes another $`1/\ell`$ or imposes a congruence at a later position i. At a position with several congruences keep just one. Given earlier multipliers it restricts $`m_i`$ to at most one class modulo that prime, by $`R_i=R_{i-1}+1/(A_{i-1}m_i)`$ and the unit requirement. The right side of this congruence may use the first copy when the left side is in the second. Impossible choices can be dropped, and once the classes are obtained we may ignore remaining unit restrictions for an upper bound.

There are at least $`\ell_0`$ charges altogether, since each used prime occurs at least twice. Each charged position can receive at most $`C T^{68}`$ congruences. Using (8) on the two copies for each fixed set of low residues thus saves at least

```math
                           z^{\,\ell_0/(C T^{68})}
```

as a divisor, also counting the bare $`1/\ell`$'s, each at most $`1/z`$. It is enough to use any simultaneous integer representative for the low residues in (8): the new classes come from (11), not from the low weights.

There are at most $`C k T^{68}`$ incidences. Listing their position indices in groups of distinct primes, separators and hit bits costs at most $`\exp(O(kT^{69}))`$ choices, since $`\log(2+k)=O(T)`$. The sums on the retained prime reciprocals cost at most
$`(1+\sum_{\ell\le Z}1/\ell)^{C k T^{68}}`$,
absorbed by the same bound. Together with (8), (9) this bounds the complete average by

```math
       \exp\{O(kT^{69})-c\ell_0 U/T^{68}\}
                    \le \exp\{O(kT^{69})-c' w/T^{206}\}.
```

This proves (10), since $`w\ge P T^{500}`$ and $`k\le M`$.

Take the threshold $`e^{-5k}`$ in (10). Sum the exceptional reciprocal masses over $`O(w)`$ dyads, over k, patterns and subsets. The result is $`o(e^{-8P})`$, and outside these exceptions the large-subset contribution including tilt is at most $`e^k4^k e^{-5k}`$. Combined with §4 and §3 this proves Lemma 3.

### 6. The top segment

Cover the primes with $`V<\log p\le L`$ by the successive bands starting at $`w=V,(1+\Delta)V,\ldots`$, stopping as soon as the upper end covers L. There are $`O(T^5)`$ bands. Let E be the union of their exceptional sets.

For clean upward paths of $`m\le M`$ edges in this range from any specified q, the total weight is at most

```math
                         \exp(o(P)-m/10).                           \tag{12}
```

Indeed specify the occupied bands and the lengths of the internal pieces. There are $`\exp(O(T^6))`$ choices. Each crossing costs at most $`1+L`$, by counting multipliers, and there are at most $`O(T^5)`$ crossings. Use (4) for the internal pieces: $`T^5 k_0 T=o(P)`$. A path can skip any number of bands at a crossing; the crossing count and the bound on its cost do not assume consecutive bands. This proves (12).

For an M-edge path in this range with no exceptional vertex, multiply (12) by the available reciprocal mass at the initial end, at most $`1+L`$, to bound the reciprocal mass of its possible top primes by $`e^{-3P}`$. The telescoping identity is $`(1/q)(q/q_m)=1/q_m`$. For paths meeting E, take the **highest** exceptional vertex. Discard everything below it. Pay at most $`1+L`$ for a first step above it and use (12) for the clean remainder. Include the possibility that the exceptional vertex itself is the top. Summing over the at most $`M+1`$ lengths, this costs at most $`\mu(E)e^{o(P)}\le e^{-7P}`$. In particular we have not multiplied an exceptional probability by a separate loss at every possible height.

Any descending path with more than M vertices above $`e^V`$ gives such an M-edge segment at the top. At and below that threshold at most $`O(1+V)`$ vertices are possible deterministically by halving except for the last step. For a prime sample a bound on the reciprocal mass of top primes converts to a probability bound after multiplication by $`O(L)`$; for an integer sample sum their divisor probabilities, $`O(1/p)`$. This proves Proposition 2.

### 7. The top of the span argument, with parameters displayed

We now use [W], §§2–7. To keep a common power $`1/3`$ up to logarithms, the local exponents there must be replaced with explicit functions. Write $`t=\log x,\ x=2^d,\ b=i+1`$ as in [W], §2; T will continue to mean $`\log L`$ **here**. Use

```math
 \begin{split}
  h&=\lfloor t^{1/3}/(\log t)^{12}\rfloor,\qquad
  B=t^{1/3}/(\log t)^2,\qquad Y=e^B,\qquad
  a_t=t^{-1/3}/(\log t)^9,\\
  w_0&=(\log t)^{10}/10^5,\qquad
  z_0=e^{w_0},\qquad z=e^{B/1000},\qquad Z=x^{.001},\\
  j_0&=\lceil h/(\log t)^3\rceil,\qquad
  D_0=\lceil j_0 h(\log t)^2\rceil.
 \end{split}                                                        \tag{13}
```

Thus B and $`w_0`$ replace $`t^\beta`$ and w in [W], respectively. These local parameters are not those of §§2–6 above. We detail the uniformity of this substitution.

**Initial sieve.** In [W], §2, $`\log U\le h B=o(t)`$ for the product U of small multipliers; the determinant and log-index tests remain unchanged with $`b\le h+1`$. The costs in [W], (5) are $`O(M/t)`$ in dimension 1 and $`M(C b(\log t)^2/t)^b`$ otherwise. After the prime normalization and summation over the i small multipliers they cost at most $`C a_t^i`$ against the dyad sum of the test function. Indeed $`(i+1)^{i+1}\le C^i h^i`$ and $`h B(\log t)^4/t=t^{-1/3}(\log t)^{-10}`$ up to rounding. This also gives the small run bound $`O(a_t^i)`$ through $`i=h`$.

**Middle and high ranges.** To justify these column estimates at the large q dyads, [W], (7) uses $`h w_0\le B/10^5`$; the bound for all auxiliary moduli follows from $`4\log z+O(h\log t)< B/10`$. In [W], (9), the number of blocks is polynomial in t, so the union over blocks and classes costs $`\exp(O(B))`$, dominated by the failure bound $`\exp(-e^{c w_0})`$. Even the independent moment at $`2j_0`$ on this failure event is negligible since its extra factor is $`\exp(O(j_0 h\log t))`$. Thus the normalized middle moment is at most $`\exp(-c j_0 w_0)`$. In [W], §4, $`h\log t=o(B)`$, $`h B=o(t)`$; the high variance is at most $`\exp(-cB)`$.

**Integral residues.** The return to integers in [W], §5 has

```math
   j_0 w_0\asymp t^{1/3}/(\log t)^5,\qquad
   h\log t=o(j_0 w_0),\qquad j_0 w_0=o(B),\qquad
   D_0\log z\ll t/(\log t)^{27}.
```

The inclusion-exclusion gap $`\exp(-cD_0)`$ still absorbs $`\exp(O(j_0 h\log t))`$, and $`j_0 w_0=o(D_0)`$. The period costs are still $`\exp(o(t))`$ times at most $`Z^8`$. Thus the exceptional fraction of integers in a column is at most $`\exp(-c j_0 w_0)`$, including the loss $`\exp(O(h\log t))`$ in Markov's inequality. Even two summations over small prefixes, each costing $`O((1+B)^h)`$, can be made against this error.

**Reaching a bad start.** In particular, the set of bad starts used at [W], (4) has relative measure at most $`C a_t^h`$. The second summation in [W], §6, over an initial small run to such a bad vertex now requires **retaining the logs**. The new base log $`t'=t+O(1+hB)`$ gives $`h(t')=h(t)+O(1)`$, by differentiating the unrounded function, and $`\log a_{t'}=\log a_t+O((1+hB)/t)`$. Consequently the bound after that summation is

```math
   \exp\{h\log((1+B)a_t)+O(\log t+h^2 B/t)\}
                      \le \exp(-c h\log\log t),                    \tag{14}
```

since $`B a_t=(\log t)^{-11}`$. This replaces the first error in [W], (14). No constant proportional to $`h\log t`$ can be lost here.

Thus let $`T_0`$ be a large lower cutoff on the **base logs** t of the dyads. The chance of reaching any bad vertex above that cutoff is

```math
                   \le L^C\exp(-c h(T_0)\log\log T_0)               \tag{15}
```

by the same positive recurrence as [W], (14)–(15). Here $`h(t)\log\log t`$ can be bounded below by half its increasing unrounded version at large t. On removing bad roots and charging only the exposed vertices as in [W], §7, write $`S^\circ`$ for the resulting auxiliary score. Let $`L'=L+O(1)`$ be the upper log of the dyad containing $`2X`$. If $`1\le s\le(\log T_0)/3`$, then

```math
         \log\mathbb E\exp(s S^\circ/(L')^\alpha)
                         \ll_\alpha e^s/s.                        \tag{16}
```

Indeed the only local-smallness condition used in [W], (16)–(18) is that the geometric ratio $`a_t e^s`$ be bounded away from 1 on exposed dyads; this ratio is now $`O((\log T_0)^{-9})`$. The Taylor remainder degree and the coefficient in the small-tilt recursion are fixed independently of the local parameters, and $`s\ll\log T_0`$ is sufficient for the final integral comparison.

### 8. Paying for the omitted vertices

Use

```math
 T_0=L/T^{600/\alpha},\qquad
       3\le u\le B_\alpha T,\qquad
       s=\log u+\log\log u,\qquad P=\max(T^{20},uT).
```

The upper bound on u gives $`s\le(\log T_0)/3`$ for large L. In (15),

```math
       h(T_0)\asymp L^{1/3}/T^{12+200/\alpha},
```

so $`h(T_0)\log\log T_0`$ dominates both $`u\log u`$ and T uniformly. Outside (15) and the exception of (2), **every** path loses at most

```math
         O_\alpha(P T^{500} T_0^\alpha)
                      \ll_\alpha u L^\alpha/T
```

at the bottom, since every unexposed label has log at most $`T_0+\log2`$. Here (2) is applied at the original size, not to an independently sampled small prime. This distinction avoids assuming anything about which lower labels a long path reaches.

Markov's inequality applied to (16) gives the probability bound in (1), including the two exceptions, even on the stated slightly longer u interval. The change to each prime's own logarithm uses whole dyads above $`\sqrt X`$ as in [W], §8: these have comparable log scales, so any fixed constant factor of enlargement of $`B_\alpha`$ is available. Below $`\sqrt X`$ the prime sampling probability is exponentially small in L. For bit lengths the error along one path on the scale of its starting log l is $`O_\alpha(l^\alpha)`$ by summing the one-vertex errors $`O_\alpha((\log p)^{\alpha-1})`$ on separated log labels; the constant shift has no effect on (1).

Finally, beyond $`u=B_\alpha T^{1/2}`$ use the tail at that point and $`W_\alpha\ll L`$; the contribution to the k-th moment is $`o(1)`$ uniformly for $`k\le B_\alpha`$, since $`\log B_\alpha\sim T/3`$. Below that point split the moment integral at $`k/(\log k)^2`$. The upper part is at most
$`\Gamma(k+1)/((1-o(1))\log k)^k`$;
the lower part has k-th root $`o(k/\log k)`$. This proves (1). Neither a matching lower bound nor a conclusion on the normal order of height is implied.
