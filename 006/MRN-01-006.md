# Entropy loss on Pratt links
## Two sources, a centered sieve and a bounded-cost obstruction

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　对素数链 $`q'=mq+1`$，若把“避开每个固定小素数的零余数”一直保留到平稳极限，那么有限平均对数步长的乘子不能满熵。证明用彼此独立的两块信息做筛，再将真正轨道所需的互信息按素数带逐层相加。由紧性，固定任何 $`C`$，总对数代价不超过 $`Ch`$ 的可行路径的倒积质量指数衰减。配合高段估计，可把 Pratt 高度与 Carmichael 迭代次数的几乎处处上界由 $`O(T\log T)`$ 推至 $`o(T\log T)`$，其中 $`T=\log\log X`$。这里没有得到 $`O(T)`$；平均代价无界时，本文的熵论证不适用。

### 1. Three statements

Write $`\mathcal Z=\prod_p\mathbb F_p^\times`$, the product over primes. A transition consists of a multiplier $`m\in\{2,3,\ldots\}`$ and two states in $`\mathcal Z`$ satisfying

```math
                         z'=mz+1.                                      \tag{1}
```

All equations of states are coordinatewise; the displayed rule must keep every coordinate nonzero. We do not require the states to be reductions of rational integers. In a stationary process indexed by the integers, $`m_i`$ sends $`z_i`$ to $`z_{i+1}`$. No Markov or independence hypothesis is imposed. Entropies and logarithms are natural.

**Theorem 1 (strict entropy loss).** In every stationary process of (1) with
$`\chi=\mathbb E\log m_0<\infty`$, the entropy rate of the multipliers satisfies

```math
                h=\lim_{r\to\infty}r^{-1}H(m_0,\ldots,m_{r-1})<\chi.
                                                                         \tag{2}
```

For a finite word of h multipliers, say it is admissible to level y if there is a starting unit at each prime $`p\le y`$ such that this entire word can be read in nonzero states modulo p. The starting choices are not prescribed or counted. The product of the multipliers is denoted by A.

**Theorem 2 (uniform finite sieve).** For each fixed finite $`C>0`$ there are $`y,\delta>0`$ and $`h_0`$ such that, for $`h\ge h_0`$,

```math
         \sum_{\substack{\text{length }h,\ \log A\le Ch\\
                          \text{admissible to level }y}}
                       \frac1A\le e^{-\delta h}.                         \tag{3}
```

The parameters may depend on C. The restriction is on the sum of the costs, not on individual steps.

For primes put $`q\prec p`$ if $`q\mid p-1`$. The Pratt height $`H(p)`$ is the maximum number of vertices on a path down from p to 2. In this notation $`H(p)`$ is not an entropy. Write $`\mathcal L(n)`$ for the number of iterations of Carmichael's function needed to reach 1.

**Theorem 3 (height).** Put $`T=\log\log X`$. Given $`B>0`$, there is a function $`\epsilon_B(X)\to0`$ such that

```math
        H(p)\le\epsilon_B(X)T\log T,\qquad
        \mathcal L(n)\le\epsilon_B(X)T\log T                            \tag{4}
```

apart from proportions $`O_B(e^{-BT})`$ among the primes up to X and among the integers up to X respectively.

The first two statements are independent of the arithmetic manuscripts used for the third. The proof of (4) uses the high part of [A single extra logarithm for Pratt height](a-single-extra-logarithm-for-pratt-height.md), abbreviated [S], and the upward and integer transfers of [A nearly linear bound for Pratt height](a-nearly-linear-bound-for-pratt-trees.md), abbreviated [N]. It uses no hypothesis on primes in arithmetic progressions.

The issue in (2) is not a single missing residue. On a block of length r an entropy loss $`o(r)`$ is entirely consistent with equality of entropy rates. We obtain a loss on the order of $`r/\log r`$ as **conditional mutual information**, with a choice of conditioning data that allows those costs to be summed over geometrically growing r.

### 2. Words of full entropy

For a word $`w=(m_0,\ldots,m_{r-1})`$ let $`A(w)z+B(w)`$ be its affine map, composed in this order. Then $`0\le B<A`$, since one step replaces $`A,B`$ by $`mA,mB+1`$, starting at $`1,0`$. For any word seen on an actual trajectory,

```math
                        \gcd(A,B)=1.
```

Indeed at primes dividing A the terminal state equals B modulo that prime. Consequently the last multiplier is $`\gcd(A,B-1)`$, including the one-letter case. Dividing it out and iterating proves that $`(A,B)`$ identifies the word. This argument uses (1) at every prime; a finite-level word in Theorem 2 will not be assumed to have this property.

Denote the block of letters on $`[a,b)`$ by $`W_{a:b}`$, and $`W_{0:r}`$ by $`W_r`$. Finiteness of $`\chi`$ implies $`H(m_0)<\infty`$ by comparison with the probability proportional to $`m^{-2}`$. The entropy rate exists by subadditivity. We have

```math
                  H(A(W_r))=o(r),\qquad H(W_r)\le r\chi+o(r).          \tag{5}
```

To see the first assertion, for fixed y record only the sums of the prime exponents at primes up to y, and record the parts supported on larger primes in the original order. Each such sum has mean $`O(r)`$ and entropy $`O(\log(2r))`$ by comparison with a geometric law. The one-letter entropy of the larger part tends to zero as $`y\to\infty`$: it is bounded by the entropy of the letter with all values $`\le y`$ collapsed to one symbol. First let r tend to infinity. The second assertion follows by recording B in the A available places.

Suppose for contradiction that $`h=\chi`$. If $`C(t)`$ is any stationary finite-entropy state carried deterministically to $`C(t+1)`$ by $`m_t`$, then

```math
                      H(W_r\mid C(0))\ge r\chi.                         \tag{6}
```

Indeed the entropy of n consecutive blocks is at most $`H(C(0))+nH(W_r\mid C(0))`$, by adjoining the initial state and advancing it. Divide by n and let n grow. There is no restriction on the size of this state as a function of r.

For use below, recall a simple entropy-to-density observation. If U, conditional on a countable variable D, lives in $`M(D)`$ places, define its deficit
$`\mathbb E\log M(D)-H(U\mid D)`$. For $`b>0`$, the total probability of atoms with conditional mass $`>e^b/M(D)`$ is at most

```math
                  \frac{\mathrm{deficit}+\log 2}{b}.                  \tag{7}
```

This follows from relative entropy against the conditionally uniform law, grouping the specified atoms into one event of reference probability at most $`e^{-b}`$. In particular we may restrict to the remaining atoms **without renormalizing**; the upper density bound then holds at each value of D.

### 3. A two-source sieve

Here we give the analytic estimate, independently of any process. Take r large, $`P=r^4`$, and a set $`\mathcal P`$ of primes in $`[P,2P]`$ of size between $`P/(4\log P)`$ and $`2P/\log P`$. Let U be a probability distribution on the product of the residue spaces at these primes. Suppose for every subset S the largest atom of the projection of U to S has mass at most

```math
                            P^{-9|S|/10}.                              \tag{8}
```

Let V be an independent subprobability on $`\{0,\ldots,A-1\}`$, with $`A\ge2^r`$, whose maximum mass is at most $`e^{\epsilon r}/A`$. For each p fix a nonzero $`a_p`$ modulo p and an excluded set $`E_p\subset\mathbb F_p`$ with $`r/2\le|E_p|\le r`$.

**Lemma 4.** For some absolute $`\epsilon,c>0`$, with the above conventions,

```math
      \Pr\{a_p U_p+V\notin E_p\text{ for all }p\in\mathcal P\}
                           \le \exp(-c r/\log r).                       \tag{9}
```

The probability denotes product mass, not mass conditioned on V surviving.

*Proof.* Put $`I_p={\bf1}_{a_p U_p+V\in E_p}`$, $`\alpha_p=|E_p|/p`$, and
$`\mu=\sum\alpha_p\asymp r/\log r`$. For an even j, the largest even integer at most $`\eta r/\log r`$ for a sufficiently small absolute $`\eta>0`$, consider the elementary symmetric polynomial

```math
                     F=e_j\big((\alpha_p-I_p)_{p\in\mathcal P}\big).
```

If no exclusion is hit then $`F\ge(\mu/2)^j/j!`$: in choosing the ordered distinct positions one loses at most $`j\max\alpha_p`$ at any step. For all inputs,

```math
                            F\ge-(C\mu/j)^{j/2}.                       \tag{10}
```

Indeed put $`x_p=\alpha_p-I_p,\ S=\sum x_p,\ Q=\sum x_p^2`$. If $`|S|\ge4j`$ and $`S^2\ge8jQ`$, change all signs if needed to make S positive. Newton's identities imply inductively $`e_i\ge S e_{i-1}/(2i)`$ through $`i=j`$, starting at $`e_0=1`$. In

```math
      i e_i=S e_{i-1}+\sum_{k=2}^i(-1)^{k-1}
                          \left(\sum_p x_p^k\right)e_{i-k}
```

the error is at most $`Q e_{i-1}\sum_{l\ge1}(2j/S)^l\le4Qj e_{i-1}/S`$.
The even coefficient is unchanged by the sign choice. Otherwise $`S=\mu-\sum I_p`$ and $`Q\le\mu+\sum I_p`$ give $`|S|\ll\sqrt{j\mu}`$, $`Q\ll\mu`$. On the circle $`|z|=\sqrt{j/\mu}\le1/2`$, the product $`\prod_p(1+zx_p)`$ has modulus at most $`\exp(|z S|+2|z|^2 Q)\le e^{O(j)}`$. Cauchy's estimate proves (10).

Write $`e(t)=\exp(2\pi\mathrm i t)`$. The Fourier expansion of each centered factor has **no** constant term and its coefficients have modulus at most $`r/P`$. In the expansion of F a term uses exactly j distinct primes S with nonzero frequencies $`k_p\bmod p`$. The phase splits as

```math
        e\left(\sum_{p\in S} k_p a_p U_p/p\right)
        e\left(V\sum_{p\in S} k_p/p\right).
```

At fixed S, the squared absolute expectations of the U phases, summed over these frequencies, total at most
$`(2P)^j P^{-9j/10}`$ by Parseval and (8). The V frequencies from **all** S are distinct modulo one, with circular spacing at least $`(2P)^{-2j}`$: the reduced denominator recovers S, then each $`k_p`$ is recovered separately.

For completeness, for points of circular spacing $`\Delta`$ and $`f(t)=\sum_{v<A}\nu_v e(vt)`$, the sum of $`|f|^2`$ at the points is at most $`(\Delta^{-1}+4\pi A)\sum|\nu_v|^2`$. Integrate on disjoint intervals of length $`\Delta`$, add the integral of $`\big|(|f|^2)'\big|`$, and use Cauchy–Schwarz and Parseval. Here $`(2P)^{2j}\le2^r`$ if $`\eta`$ is small. Thus the total squared V sum is $`O(e^{\epsilon r})`$.

Cauchy–Schwarz now gives

```math
     |\mathbb E F|\ll (r/P)^j
       \left[\binom{|\mathcal P|}{j}(2P^{1/10})^j\right]^{1/2}
            e^{\epsilon r/2}.
```

Since $`|\mathcal P|/j\ll_\eta r^3`$, the exponent before the last factor is at most $`-1.3j\log r+O_\eta(j)`$. Take $`\eta`$ sufficiently small first, and then $`\epsilon`$ sufficiently small in terms of $`\eta`$. We get $`e^{-\Omega_\eta(r)}`$. By (10), dividing by the no-hit lower bound gives (9), since $`(C\mu/j)^{j/2}j!(2/\mu)^j\le (4Cj/\mu)^{j/2}`$ and $`\eta`$ can be chosen to make this exponentially small in j. $`\square`$

We give an extraction rule used with (8). Let $`\mathcal P_0`$ be all primes in $`[P,2P]`$ and $`M_P=\prod_{p\in\mathcal P_0}p`$. Suppose a subprobability on their residue vectors has maximum atom at most $`e^{\tau P}/M_P`$, for a small fixed $`\tau>0`$. It can be split into weighted probability laws and a remainder of mass at most $`e^{-\tau P}`$. In each law one set S of at most $`20\tau P/\log P`$ coordinates is fixed, and (8) holds on the rest.

Indeed, as long as the remaining mass exceeds $`e^{-\tau P}`$, take a cylinder on the largest possible number of coordinates S having mass at least $`e^{-\tau P}P^{-9|S|/10}`$. The empty set is allowed. The upper atom bound makes this mass at most $`e^{\tau P}P^{-|S|}`$, proving the size bound. Remove the cylinder's mass as one piece. By maximality its normalized law satisfies (8) on every subset of remaining coordinates. This finite procedure does not require independence among the original coordinates.

### 4. The price of consistency at one scale

Still assuming $`h=\chi`$, take $`r=r_j=K^j,\ P=P_j=r_j^4`$, with K a large integer fixed below. Let $`Z_{\le y,t}`$ denote the part of $`z_t`$ at primes up to y. Define

```math
 C_j(t)=(Z_{\le2P_j,t-3r_j},W_{t-3r_j:t}),\qquad
 C=C_{j-1}(0),\qquad U=(z_{0,p})_{p\in\mathcal P_0}.
```

Each $`C_j(t)`$ is a state as in (6). We will show, for all large j,

```math
                  I(W_{2r};U\mid C)\gg r/\log r.                      \tag{11}
```

**The first source.** We have $`H(U)\ge\log M_P-o(P)`$. To see this, use the old block $`[-s,0)`$ of length $`s=\lceil5P\rceil`$. Fixing its initial residues on $`\mathcal P_0`$ and its product $`A_0`$, the offset $`B_0`$ has entropy at least $`s\chi-o(s)`$ on average, by (5), (6) and word recovery. It has $`A_0\ge2^s\ge M_P`$ possible places, using the prime number theorem $`\log M_P\sim P`$. For any fixed U there are at most $`2A_0/M_P`$ possible offsets, since

```math
                 U_p=A_0 z_{-s,p}+B_0\pmod p .
```

No invertibility of $`A_0`$ is necessary. Subtracting the average log of this fiber bound proves the claim. By the prime number theorem and finiteness of the one-letter entropy,

```math
      \log M_P-H(U\mid C)\le o(P)+H(C)
                       \le (3/K^4)P+o(P).                              \tag{12}
```

Fix $`\tau=10^{-3}`$, say, and take $`K\ge4`$ so large that $`3/(K^4\tau)<1/20`$. By (7) we may then keep atoms of the laws of U given C with mass at most $`e^{\tau P}/M_P`$, losing less than $`1/10`$ in total. We will use the extraction rule on these subprobabilities separately for each C.

**The second source.** Write W for the word $`W_{2r}`$, decompose it as a first block of length r with data $`(A,V)=(A(W_r),B(W_r))`$, and a last block R of length r. The deficit of V in its A places given $`C,A,R`$ is $`o(r)`$. Indeed

```math
 \begin{split}
       H(V\mid C,A,R)
           &=H(W\mid C)-H(A,R\mid C)\\
           &\ge 2r\chi-H(R)-H(A)\ge r\chi-o(r)
 \end{split}
```

by (5)–(6). By (7), for $`\epsilon`$ of Lemma 4 keep just atoms of conditional mass at most $`e^{\epsilon r}/A`$, and also require $`\log A(W)\le r^2`$. This loses $`o(1)`$ in total, using Markov's inequality for the latter condition.

**Conditional independence as a comparison law.** Keep the genuine distribution of C but, given C, draw U and W independently from their respective genuine conditional marginals. Under this law consider the event that both kept-atom requirements above hold, including the log bound, and that starting from U all $`2r`$ steps keep the band coordinates nonzero. The **true** joint law gives this event probability at least $`1/2`$ for large j, by the union bound and (1). We show that its comparison probability is at most $`e^{-c' r/\log r}`$.

Fix C and each normalized U piece from the extraction rule. On the W side fix A and R, keeping V as a subprobability. These fixings preserve the product structure in the comparison law. Write $`A_i z+B_i`$ for the initial i-step map of R, $`1\le i\le r`$. Remove primes dividing $`A A_r`$; this costs $`O(r^2/\log P)`$ primes. The rational numbers $`B_i/A_i`$ strictly increase, with successive increments $`1/A_i`$. A pair determinant is a nonzero integer of log absolute value $`O(r^2)`$. Thus the total number of pair collisions of their reductions, summed over the remaining primes, is $`O(r^4/\log P)`$. Fewer than $`r/2`$ distinct residues would require at least $`r/2`$ collisions. Remove the $`O(r^3/\log P)`$ such primes as well. These bounds use only A and R and are uniform in the retained V.

The remaining primes not fixed by the U piece meet the cardinality requirements of Lemma 4, by the prime number theorem. On each of these primes, every admissible pair satisfies

```math
        A U_p+V\notin\{-B_i/A_i\bmod p:1\le i\le r\}.
```

Lemma 4 applies with $`a_p=A\bmod p`$. Averaging its bound and adding the discarded U remainder $`e^{-\tau P}`$ proves the comparison estimate. The relative entropy of the genuine joint law from this comparison law is $`I(W;U\mid C)`$. Grouping into the event and its complement gives (11).

### 5. The sum across scales

It matters here which past is conditioned upon. For $`0\le i<2r_j`$, with inclusions denoting information, we have

```math
     C_{j-1}(i)\ \subset\ (C,W_{0:i})\
       \subset\ (C,W_{0:i},U)\ \subset\ C_j(i).                        \tag{13}
```

The first follows by advancing the smaller state. For the last, $`i-3r_j\le -3r_{j-1}`$, and the larger state contains all the intermediate letters after that starting point. Thus the smaller starting state, the band at time zero, and the indicated words can all be computed in the forward direction. In particular there is no inversion at a prime which divides one of the multipliers.

Write $`b_j=H(m_0\mid C_j(0))`$. By stationarity, (13) and the chain rule give

```math
  2r_j(b_{j-1}-b_j)
       \ge \sum_{0\le i<2r_j} I(m_i;U\mid C,W_{0:i})
       = I(W_{2r_j};U\mid C) .
```

By (11) this implies $`b_{j-1}-b_j\gg1/\log r_j`$. The series on the right diverges since $`r_j=K^j`$, whereas these are nonnegative entropies bounded by $`H(m_0)<\infty`$. This proves Theorem 1. $`\square`$

### 6. From entropy to a finite uniform sieve

*Proof of Theorem 2.* Otherwise, for some finite C we can take $`y_j\to\infty,\ h_j\to\infty`$ and $`\delta_j\downarrow0`$ so that the sum in (3) is at least $`e^{-\delta_j h_j}`$. Give each of its words probability proportional to $`1/A`$. Its entropy is at least $`\mathbb E\log A-\delta_j h_j`$.

For each word choose a witnessing trajectory at all primes up to $`y_j`$, using one legal starting residue for each such prime. Fill larger-prime coordinates with the unit 1. Repeat the list of pairs (state before a step, multiplier) periodically, selecting the phase uniformly. This gives a stationary process, **not** necessarily one satisfying (1) over the wrap. For each fixed prime, when $`y_j`$ is large enough the failure probability at one step is at most $`1/h_j`$. Also $`\chi_j=\mathbb E\log m_0\le C`$. The state space is compact metrizable and the one-coordinate multiplier laws are tight by the log bound. A diagonal subsequence therefore converges in law on every finite window to a stationary process. Equivalently one can take the countable product, proving tightness by allotting summable error probabilities to its time coordinates. The transition constraints at any fixed prime are closed, so the limit satisfies (1) almost surely at all times and primes. Its mean log cost $`\chi`$ is at most C by lower semicontinuity.

For any fixed k and $`h_j\ge k`$, the length-k entropy under the shifted law satisfies

```math
                 H_j(W_k)-k\chi_j\ge-k\delta_j.                        \tag{14}
```

Indeed conditioning on the phase gives the average entropy of cyclic k-windows. Their sum is at least k times the original word entropy: expand a window in increasing order of its original indices and, for a lower bound, condition each letter on all its earlier letters in that order. Each index occurs k times.

For clarity, entropy alone is not being treated as upper semicontinuous on an arbitrary countable alphabet. Let $`\zeta_\epsilon=\sum_{m\ge2}m^{-1-\epsilon}`$ for $`\epsilon>0`$, and use product reference measure R with one-letter masses $`m^{-1-\epsilon}/\zeta_\epsilon`$. Then

```math
 H_j(W_k)-k\chi_j=k\log\zeta_\epsilon+\epsilon k\chi_j
                       -D_{\rm KL}(\mathcal L_j(W_k)\Vert R).
```

Here $`\mathcal L_j`$ denotes law. Relative entropy is lower semicontinuous, e.g. by taking the supremum over finite partitions which isolate successively more atoms. Thus the upper limit in (14) is at most $`H(W_k)-k\chi+\epsilon k(C-\chi)`$. Let $`\epsilon\downarrow0`$. We obtain $`H(W_k)\ge k\chi`$ for each k, contrary to Theorem 1. $`\square`$

### 7. The remaining part of a prime chain

*Proof of Theorem 3.* Set $`U=T\log T`$, and use reciprocal prime mass $`\mu(E)=\sum_{p\in E}1/p`$. We specify the inputs and the budget choices. By [S, §7, after (16)], there are fixed $`C_B,b_B`$ such that, apart from starting primes of reciprocal mass $`O_B(e^{-(B+3)T})`$, every path descending from a prime up to X has at most $`\lceil b_B T\rceil`$ vertices above $`e^{C_B U}`$. By [N, (3)], lifting any set through at most j upward edges with primes up to X costs a factor at most $`\exp(O(T+j))`$ in reciprocal mass, increasing the absolute constant to sum over the lengths.

Fix a sufficiently small $`\eta>0`$, and take $`h=\lceil\eta^2 U\rceil`$. Look at an h-edge path wholly in

```math
                          (e^{\eta U},e^{C_B U}].
```

In increasing order each step is $`q'=m q+1`$, with $`m\ge2`$. Its product A has log at most $`C_B U`$. Use (3) with $`C=C_B/\eta^2`$; **now** take X sufficiently large that $`h\ge h_0(C)`$ and $`e^{\eta U}>y(C)`$. Every such path gives a legal word for this fixed finite sieve by reading the actual prime residues. For each bottom prime q, the ratio of q to the top prime is at most $`1/A`$, and q and the word determine the path. Summing also over the bottom prime, the possible tops have reciprocal mass at most

```math
                          (1+C_B U)e^{-\delta(C) h}.
```

We have simply bounded the bottom-prime harmonic sum by the sum over integers. The first entrance from above into this interval requires at most $`\lceil b_B T\rceil+1`$ steps for the good primes of [S]. Lift the set of possible tops by this many steps. The resulting mass is $`O_B(e^{-(B+3)T})`$ for all sufficiently large X depending on $`B,\eta`$, since $`\delta(C)\eta^2 U/T\to\infty`$. No bound uniform as $`\eta\downarrow0`$ on $`\delta(C)`$ was used.

Consequently outside that same order of exceptional mass every path has at most

```math
                       j=\lceil b_B T\rceil+1+h
```

vertices above $`e^{\eta U}`$. At most $`2+\eta U/\log 2`$ more vertices are possible. Multiplying the mass bound by X and using the lower bound for the prime count gives the requisite prime exceptional proportion.

For integers apply [N, §7, (14)] with this j and log cutoff $`\eta U`$. Its additional exceptional proportion is at most

```math
                         \exp(O(T+j)-\eta U/2).
```

The implied constant in the exponent is absolute; with $`\eta`$ sufficiently small the negative term wins, since $`j=\eta^2 U+O_B(T)`$. The transfer excludes integers with bad prime factors, large repeated factors in the predecessor forest and large prime powers at the initial or predecessor steps. For the remaining integers, after j pure Carmichael iterations every prime-power component is at most $`e^{\eta U}`$. Since the operation preserves least common multiples, at most $`2+\eta U/\log 2`$ additional steps suffice. This is why the h-edge and log-cutoff budgets were taken with **different** powers of $`\eta`$.

For each fixed sufficiently small $`\eta`$, the two bounds are therefore at most $`(\eta^2+\eta/\log 2+o_B(1))U`$, with exceptional proportions bounded by a constant depending only on B times $`e^{-BT}`$ once X is large enough in terms of $`B,\eta`$. Taking a decreasing sequence of $`\eta`$'s and increasing their X thresholds gives (4). $`\square`$
