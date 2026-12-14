# Counting real Walsh sums without recording their amplitudes
## Common equations, local errors and a two-sided support bound

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　把一个稀疏 Walsh 和的非零输入全标出来，再把每个标记往上涂满。按给定偏率独立抽一行，若它落在涂色范围内的概率很小，频谱与非零图案的组合一共能有多少种？在固定小素数域上，逐项写下少量样本的值可以给出一个界。可换成实数，一个样本的值就已经写不完了。
>
> 下面把“值”换成“候选之间的关系”。每个临时读数可以引入新变量，但用完必须丢掉。难点是丢掉变量会不会让早先的错误失控。我们用两本账：局部只付独立的候选，永久信息只为真正消去一维自由度付费。这样能同时控制两个空间上的精确零集，甚至所有实数正负号。界里也不需要给特征另留一个参数。

### 1. Statement

Identify the binary cube with the subsets of $`[b]`$; vector addition is symmetric difference. Let K be a field of characteristic different from two and write

```math
F(x)=\sum_{\xi\in A} c_\xi(-1)^{\xi\cdot x},\qquad c_\xi\in K^\times.
```

We allow the empty sum. Write $`E=\{x:F(x)\ne0\}`$. The activation set $`\mathcal I=\{X:\exists Y\subseteq X,\ Y\in E\}`$ is the upward closure of E. Put $`Q_r=\Pr_r(\mathcal I)`$, where each coordinate is taken independently with probability r.

**Theorem 1.** Let $`b\ge2,\ 1\le m\le 2^b,\ d=\lfloor\log_2 m\rfloor,\ W\ge1`$. Fix $`0<r<1/2`$. Among all sums satisfying

```math
|A|\le m,\qquad Q_r\le W r^d,                 \tag{1}
```

the number of pairs $`(A,E)`$, **even taking the union over all such fields**, is at most

```math
2^{C_r W b}.                      \tag{2}
```

Over the reals the same bound, with an adjusted constant, counts all joint sign patterns, zeros included, of F and its Walsh coefficients. Over any given finite field K the number of functions, with exact coefficients, is at most

```math
2^{C_r W b}|K|^{2W}.              \tag{3}
```

We do not assert this result at $`r=1/2`$. For $`m=2^d,\ d\le b/2`$ take the indicator of containment of a given d-set and multiply it by any character on the complementary coordinates. Then $`W=1`$ suffices, and there are at least $`2^{b/2}`$ different spectra. Also, if $`d=b,\ W=r^{-b}`$, every function is allowed. We do not claim optimality in W across all regimes.

The precursor [N: Nearby witnesses and the sublinear Walsh window](nearby-witnesses-and-the-sublinear-walsh-window.md) proves an $`O_r(Wb\log |K|)`$ bit bound for values over prime fields, removing logarithmic losses in b from [D: Deleting one bit in a sparse Walsh sum](deleting-one-bit-in-a-sparse-walsh-sum.md). We give the details of the short witness argument of [N], the translation trick of [I: Iterated folds for a Walsh sum and its zero set](iterated-folds-for-a-walsh-sum-and-its-zero-set.md), and the propagation argument of [D]. Our problem is to get rid of **all** value costs in the support count, without a dimension factor for every value comparison. In particular one cannot partition functions into classes with exactly the same initial amplitudes and charge a bounded number of bits for this partition.

All logarithms below are binary. Constants can depend on r. Our encodings bound cardinalities; their computational complexity is immaterial.

### 2. Two kinds of equations

Here is the bookkeeping we will use. Public variables in this description are called **core** variables. Their values are hidden; only their names and certain true homogeneous linear equations on them are known. New core variables may be introduced. The only permanent price for linear equations will be one explicit address per independent reduction of the core dimension.

In a block one may also introduce D **local** variables with hidden values. At each of a fixed ordered list of addresses h one wants the value of a vector $`g_h`$, linear in the core and local variables. One has a list of at most L candidate vectors $`v_{hj}`$, linear in the core alone. The vectors at a given address have the same length, with no bound on this length. Suppose that, except at most e times, the true vector is on the list. The nonnegative bound e may be real.

**Lemma 2.** Using independent public randomness and with probability at least $`1/2`$, one can select candidates (or report no candidate) at every address so as to select the true value at every on-list address except at most $`8e`$. The cost is

* $`O(D\log(2L))`$ bits;
* explicit addresses with a candidate index, each charged to at least one new independent equation on the core.

At the end only equations on the core and the outputs, which use no local variables, need be retained. For $`D=0`$ there is no random failure or on-list error.

**Proof.** Keep the span of the initial equations and the rows of all accepted equalities $`g_h=v_{hj}`$. Test entire vector equalities, not their coordinates separately. At an address where any candidate equality is implied, use it for free. Otherwise consider the matrix of local coefficients of $`g_h`$. If every row is in the projection of the current span onto the local columns, then, when a candidate is true, explicitly record the address and index and accept the equality. In the absence of such a record do nothing. Indeed, accepting adds a row not in the span, but the projection onto the local columns stays the same. Therefore the dimension of the subspace of **pure core equations** increases. This case handles everything if $`D=0`$.

In the remaining case, sample the address independently with probability

```math
p=\min(1,D/e)
```

with $`p=1`$ for $`e=0`$. At a sampled address record a true index if available and accept the equality; otherwise write a miss. Do nothing at the unsampled addresses. In the end use the first candidate whose equality is implied by the final span, if any, at each address. Every implied answer is correct. Project the constraints back by retaining the intersection of the span with the pure core rows.

There are at most D sampled acceptances, by local rank. The expected number of sampled misses is at most $`pe\le D`$. The decision to sample in this last case is taken with fresh randomness, after its eligibility is known. Hence the expected number of unsampled eligible on-list addresses is at most $`D(1-p)/p\le e`$, by comparison with the sampled acceptances. Applying Markov at eight times the two bounds proves the claim, including the exact zero cases. The decoder knows when a sampled symbol is due: the test for eligibility uses only the current span and the public matrices. The explicit addresses can be supplied as a separate list in order. $`\square`$

A test whether a specified linear form in the core is zero can be answered **exactly** in this way: take the single candidate zero and $`D=0`$. This applies to any whole collection of zero tests, however large. The projected pure core equations are retained from block to block. If w core variables were introduced altogether there can be at most w explicit addresses in the entire construction. It is essential that the local rank in the sampling probability is D, not $`D+w`$.

### 3. Witnesses and addresses

A minimal member S of $`\mathcal I`$ has size at most d: setting all other bits to zero leaves a nonzero multiple of a point mass, with $`2^{|S|}`$ different frequencies. Order the minimal members. Write $`a_S(u)`$ for the conditional probability that S is the first contained member under parameter u, given its containment. This is a decreasing event in the remaining bits. Thus

```math
u^{-d}Q_u=\sum_S u^{|S|-d}a_S(u)            \tag{4}
```

is nonincreasing. In particular with $`q=W/m`$, $`Q_{1/2}\le 2q`$.

**Lemma 3** ([N], witness list). One can specify, in $`O_r(Wb)`$ bits, a set $`\mathcal B\subseteq\mathcal I`$ such that

```math
2^{-b}|\mathcal I\setminus\mathcal B|
                                  \le C q b^{-c},\quad c=c(r)>0.     \tag{5}
```

The cost can in fact be taken to be $`O_r(W(1+d\log(2b/d)+b^{17/20}\log b))`$, omitting the middle term at $`d=0`$.

**Proof.** Keep the witnesses with $`a_S(1/2)\ge b^{-1/20}`$ and $`|S|\ge d-C'\log b`$; let $`\mathcal B`$ be their upward closure. For the short ones discarded, (4) bounds their fair first-witness mass by $`2^{-d}W(2r)^{C'\log b}`$. For the remaining discarded ones,
$`a_S(1/2)\le b^{-c}a_S(r)`$. Indeed, a decreasing event of probability a under parameter u has

```math
a\log(1/a)\le (1-u)\log(1/(1-u))(-a'(u)).
```

For the indicator, entropy is bounded by the sum of its one-bit conditional entropies (successive conditioning and convexity of $`E f\log f-Ef\log Ef`$); each bit contributes the displayed one-bit entropy factor times its pivotal probability. Integrating gives $`\log(1/a(r))\le c'\log(1/a(1/2))`$ for a constant $`c'<1`$; constant events are immediate. This proves (5).

The list has length at most $`Wb^{1/20}`$ by (4). Take a maximal sublist with pair distances greater than $`b^{4/5}`$. We claim its length is at most $`2W`$ for b large. Plant a sublist member S and take the other bits fair, obtaining X. The distance in these other bits to the event that S is first is one-Lipschitz per bit, and vanishes with probability at least $`b^{-1/20}`$. The bounded differences inequality, first for the lower tail down to zero and then for the upper tail, shows that with probability $`1-o(1)`$ this distance is $`O(\sqrt{b\log b})`$. List the first witnesses throughout the corresponding ball in **all** bits about X. This list has length $`2^{o(b^{4/5})}`$, and includes S with probability $`1-o(1)`$.

Generate X instead by planting S, taking the other bits with probability r to obtain Y, and independently filling each zero with probability $`(1/2-r)/(1-r)`$. The filling rule does not need S. Given X and S, the bits in $`X\setminus S`$ are retained in Y independently with probability $`2r`$. Any other sublist member T has $`|T\setminus S|\ge b^{4/5}/3`$. Thus with probability $`1-o(1)`$ the only sublist member on the ball list and contained in Y is S. Run this reporting rule on unplanted Y of parameter r, reporting only in case of uniqueness. It may know F. Its disjoint reports imply activation, and conditioned on containing S it reports S with probability at least $`1/2`$. This gives $`\sum_{S\ {\rm in\ sublist}}r^{|S|}/2\le Q_r`$, proving the claim.

Write the sublist at $`O(1+d\log(2b/d))`$ bits per member, cluster sizes in unary, and all other members by their differences from assigned centers at $`O(b^{4/5}\log b)`$ bits each. $`\square`$

The zero function needs no witnesses. We henceforth take b large, $`W<m`$ and d large enough that $`2(2r)^d<1`$. Thus $`F(0)=0`$ by (1) and $`m<2^{d+1}`$. The easy remaining ranges are treated at the end.

### 4. A main round and its short tables

Keep an estimated sum B whose frequencies are known and whose coefficients are linear forms in the core. Initially it is zero. Suppose the residual $`T=F-B`$ has at most s terms, starting at $`s=m`$. We will add a new estimate so that the residual has at most

```math
\lfloor s b^{-5}\rfloor             \tag{6}
```

terms. All physical samples will be of the **original** F or its deletions. There is no activation hypothesis on T.

Let $`F_i`$ denote F after setting bit i to zero, $`1\le i\le b`$, and $`F_0=F`$. The same notation applies to B and T. For a uniform binary matrix P with b columns and

```math
k=\lceil\log(s b^{150})\rceil
```

rows, use large labels $`u=P\xi`$. There is no full rank condition on P. Put

```math
H_i(x)=F_i(P^\top x),\qquad
 a_i(u)=\sum_{\xi:P\xi=u}\widehat {T_i}(\xi),\qquad x,u\in\mathbb F_2^k .
                                                                    \tag{7}
```

The tables $`H_i`$ all vanish off $`\mathcal E=\{x:P^\top x\in\mathcal I\}`$. The known subset $`\mathcal B_P=\{x:P^\top x\in\mathcal B\}`$ comes for free. With probability at least $`1/2`$ both of the following hold:

1. In the actual spectrum of T at most $`s b^{-110}`$ frequencies are bad. Mark all repeated-label frequencies. Also mark both frequencies $`\xi,\eta`$, possibly identical, whenever $`P(\xi+e_i)=P\eta`$ but $`\xi+e_i\ne\eta`$ for some standard unit vector $`e_i`$.
2. The fractions of the large table belonging to $`\mathcal E,\mathcal E\setminus\mathcal B_P`$ are at most $`Cq,Cq b^{-c}`$, respectively.

Indeed the expected bad count is at most $`C(b+1)s^2 2^{-k}`$. Each nonzero row label x produces a uniform physical input; the origin does not activate. Use (4), (5) and Markov's inequality.

For a short table with inputs $`x=R^\top y+z`$, where R has l rows and k columns, the normalized Walsh coefficient at h of the corresponding **residual** table is

```math
\sum_{u:Ru=h}(-1)^{u\cdot z}a_i(u).                      \tag{8}
```

This is linear in the values of $`H_i`$ on the short table and in the already available core variables: subtract the contribution of B. No rank assumption on R is needed for (8). The same applies if further known terms are subtracted. All addresses of $`\mathcal E`$ on such a table are known once we write the exceptional ones in $`\mathcal E\setminus\mathcal B_P`$. In a batch of short tables of total size $`O(s\log b)`$, each exceptional location takes $`O(b)`$ bits including its table number. Repeated inputs can simply be counted repeatedly. We shall ensure that the total number of exceptional locations in a round is

```math
O(s q b^{-c}\log b).                 \tag{9}
```

Thus their aggregate price, including a unary length, is $`O(1+s q b)`$ bits. The hidden values at the indicated locations of $`\mathcal E`$, including $`\mathcal B_P`$, can be treated as separate variables on different tables, even at the same input.

### 5. A short-lived family of signs

We first obtain a table $`\widetilde a_0`$ of linear forms in the core agreeing in actual value with $`a_0`$ apart from at most $`s b^{-100}`$ labels. Its entire zero pattern will be known. To see why the next truncation matters, a full scan of k-bit labels would be too expensive, while introducing a permanent variable for every shifted sample could cost an extra factor $`\log b`$.

Run at most $`H=\lceil100\log b\rceil`$ folds, with $`s_j=\lfloor s/2^j\rfloor`$ for $`0\le j<H`$, stopping if $`s_j=0`$. At step j we have subtracted a known estimate from $`a_0`$, leaving a vector supported on at most $`s_j`$ labels. Take a fresh uniform full row rank R with

```math
l=\min(k,\lceil\log(4096 s_j)\rceil)
```

rows. Complete its rows to a basis with $`w_1,\ldots,w_{k-l}`$ by a deterministic rule. Write $`w_0=0`$, take a fresh uniform z, and use the short tables for $`H_0`$ with translations $`z+w_a,\ 0\le a\le k-l`$. Here $`k-l=O(\log b)`$ because of H. Require:

* at most $`s_j/256`$ residual labels are in nonsingleton bins of R;
* at most $`C s_j q`$ positions of table zero are in $`\mathcal E`$;
* among all these tables the numbers of positions in $`\mathcal E`$ and in $`\mathcal E\setminus\mathcal B_P`$ are at most $`C s_j q(1+k-l)`$ and $`C s_j q b^{-c}(1+k-l)`$, respectively.

Conditionally on any successful past the requirements hold with probability at least $`1/2`$: pair collisions have probability at most $`2^{-l}`$, or zero when $`l=k`$, and for the other estimates every sample is uniform by translation. We always bound failure by the sum of the unconditional failure probabilities given the past, not by assuming independence within a fold.

Use (8) on the current residual after subtracting the earlier estimates. Denote the resulting coefficients by $`g_a(h)`$. Introduce **core** variables for the original values on $`\mathcal E`$ in table zero, and only **local** variables for the original values on $`\mathcal E`$ in the other tables. Determine exactly the h with $`g_0(h)\ne0`$, using pure core tests. At these h apply Lemma 2 once to the entire vector

```math
(g_1(h),\ldots,g_{k-l}(h)),\qquad
          v_{h,\sigma}=(\sigma_1,\ldots,\sigma_{k-l})g_0(h),
          \quad \sigma_a\in\{-1,1\}.                                \tag{10}
```

For $`k=l`$ take the empty vector automatically. The error allowance in the lemma is $`e=s_j/256`$: every singleton bin is on the list. Crucially this is **one vector query per bin**, not one error allowance per sign.

At a reported candidate, $`Ru=h`$ and $`(-1)^{u\cdot w_a}=\sigma_a`$ determine u. Subtract the proposed term with coefficient $`(-1)^{u\cdot z}g_0(h)`$ at u. Skip unreported bins and those with $`g_0(h)=0`$. There are no subtractions in empty bins. Singletons are subtracted correctly except for at most $`8s_j/256`$ missed bins. Nonsingletons contribute at most $`3s_j/(2\cdot256)`$ residual labels, since there is at most one new term per bin. Thus we meet $`s_{j+1}`$. Every term retained in the running estimate uses **only** core variables. No local values need to survive that step.

This gives the claimed $`\widetilde a_0`$, including its zero pattern by core tests. Its support has size at most $`2s`$. The total table sizes are $`O(s\log b)`$, the count in (9) is respected, and we have introduced $`O(s q)`$ core variables. The local variables number $`O(s q\log b)`$ in aggregate. Since a sign vector index costs $`O(\log b)`$, the ordinary symbols in Lemma 2 cost $`O(s q\log^2 b)`$ bits. The explicit core charges will be counted only at the end.

### 6. A four-value list for each deletion

For each $`i>0`$ put $`p_i=Pe_i`$ and let the dictionary be

```math
D_i=\operatorname{supp}\widetilde a_0
                    \ \cup\ (\operatorname{supp}\widetilde a_0+p_i).
```

It contains at most $`4s`$ labels. At h the following list will be used:

```math
0,\qquad \widetilde a_0(h),\qquad
              \widetilde a_0(h+p_i),\qquad
              \widetilde a_0(h)+\widetilde a_0(h+p_i).              \tag{11}
```

Only frequencies with original label h or $`h+p_i`$ can contribute to $`a_i(h)`$. If neither label is bad or wrongly estimated, each has at most one term and its value is known as a core expression. The true value at h is then on (11). Consequently for each i there are at most

```math
\eta=4s b^{-100}
```

exceptions over the **whole** label space, including any nonzero coefficients outside $`D_i`$. Such coefficients are possible, for instance if a bin of $`a_0`$ vanishes through cancellation.

We explain how to use only $`O(s q b)`$ local variables altogether for the deletion lookups. Follow the dictionary thinning of [N]. At each of $`J=\lceil12\log b\rceil`$ scales, starting at $`j=0`$, use $`n_j=\lfloor4s/2^j\rfloor`$, stopping when zero. For each scale prepare $`\lceil C_1\log b\rceil`$ public candidate matrices R with $`\lceil\log(128 n_j)\rceil`$ rows and k columns, independently uniform, with no translation. For each i use the first candidate meeting both conditions:

1. at most $`\lfloor n_j/2\rfloor`$ of its still unresolved labels are not alone among unresolved labels in their bin;
2. the short table contains at most $`C_2 n_j q`$ positions of $`\mathcal E`$.

Remove the singletons from the unresolved set, starting with $`D_i`$. Given previous scales, this choice succeeds simultaneously for all i at all scales with probability at least $`7/8`$ for suitable constants. Indeed the first failure probability for one candidate and i is at most $`2/128`$ by pair counting, and the second is at most $`1/8`$ by the uniformity of each nonzero sample and the exclusion of the origin. Use the independent retries and a union bound. The total size of all candidates is $`O(s\log b)`$; (9) for all of them holds with probability at least $`7/8`$, by the same uniformity, before any selection. Write all the exceptional positions but use variables only for **selected** tables. The choices themselves are determined by the dictionaries and the positions. In particular the total number of local variables is bounded by

```math
C_2 b q\sum_j n_j=O(s q b).           \tag{12}
```

Fix i and process scales in order. For each new singleton h the short coefficient at $`Rh`$ in (8), minus all earlier estimates in this bin, is a linear form in current local variables and the core. If there were at most a prior errors on resolved labels, this expression equals $`a_i(h)`$ apart from at most $`a+\eta`$ new singletons. Each prior error and each nonzero coefficient outside the dictionary can spoil at most one such bin. Use Lemma 2 with (11) to estimate the current expressions. Fill missing reports by zero. If

```math
a\le A_j=s b^{-96}16^j,
```

we can take $`e=A_j+2\eta`$, allowing also for the failures of (11). The new cumulative error is at most

```math
A_j+(A_j+\eta)+8(A_j+2\eta)\le A_{j+1}
```

for b large. This deterministic allowance avoids having to transmit actual error counts. Fill the unresolved tail and the complement of the dictionary with zero. For all i the estimates $`\widetilde a_i`$ now differ from $`a_i`$ on at most

```math
A_J+\lfloor4s/2^J\rfloor+\eta\le s b^{-11}   \tag{13}
```

labels per i. Test their zero patterns by pure core equations. Each estimate again uses only the core: it is a member of (11), not the local expression that selected it. The ordinary symbols cost $`O(s q b)`$ bits, by (12).

### 7. Lifting despite errors

Here we use only the estimated zero patterns. Search for a set Z of at most $`s b^{-9}`$ exceptional large labels and a partial lift as follows. Off Z, call h occupied precisely when $`\widetilde a_0(h)\ne0`$. Assign one frequency $`\xi_h`$ with $`P\xi_h=h`$ to each occupied h. Require $`p_i\ne0`$ whenever there is such an h. If h is occupied and $`h+p_i`$ is also off Z, impose:

* if the latter is occupied, its lift is $`\xi_h+e_i`$;
* otherwise, $`\widetilde a_i(h)=0`$ if and only if $`(\xi_h)_i=1`$.

The actual support provides such a lift. Indeed take Z to contain the labels of all bad frequencies and all estimation errors in all $`b+1`$ tables, using (13) and §5. If there is no neighboring term, deleting the bit either leaves the whole coefficient at h or moves it away. If the neighbor exists, the bad-frequency test forces it to be the true neighbor. This second case does not use the value of their sum.

Take the first valid choice by a fixed ordering and add to B its lifted terms with coefficients $`\widetilde a_0(h)`$. We verify (6). Delete the union $`Z_*`$ of the exceptional sets of this choice and the actual lift. At most $`O(s b^{-9})`$ labels are deleted. The actual frequencies lost there also number $`O(s b^{-9})`$, since repeated labels were charged by frequencies.

For each remaining occupied label compare the two lifts, writing $`v\in\ker P`$ for their difference. Group the actual lifted frequencies by v in sets $`B_v`$. If $`v_i=1`$ and $`\xi\in B_v`$, then either its neighbor's label belongs to $`Z_*`$ or $`\xi+e_i\in B_v`$. In fact, if that neighbor's label were outside $`Z_*`$ and empty, the two bit values would be forced equal. Distinct $`\xi`$ give distinct neighbor labels for fixed i. Thus

```math
\sum_{v:v_i=1}|B_v\setminus(B_v+e_i)|\le |Z_*|.
```

For $`v\ne0`$ the sets $`B_v`$ and $`B_v+v`$ are disjoint by uniqueness at each large label. Translate one bit at a time and use the triangle inequality for sizes of one-sided differences to get

```math
\sum_{v\ne0}|B_v|\le
       \sum_i\sum_{v:v_i=1}|B_v\setminus(B_v+e_i)|\le b|Z_*|.       \tag{14}
```

Every matching lift outside $`Z_*`$ is subtracted with the correct amplitude. Even counting both lifts at every discrepancy and all discarded terms, the new residual therefore has at most $`O(s b^{-8})`$ terms. This proves (6). In particular we need no bits for the choices of Z or of the partial lift. The decoder uses the revealed zero patterns and may search exhaustively.

### 8. Completing the count, including characteristic

Starting with $`s=m`$, repeat (6) down to zero. There are $`O(1+d/\log b)`$ main rounds, with $`\sum s q\le 2W`$. The output B is then F; test exactly which coefficients and which physical values are zero. Thus the address and symbol stream determines the required pair for a known characteristic. All the following bounds have constants uniform in that characteristic:

* The total cost for the witness list and the exceptional positions (9) is $`O_r(W b)`$, using $`b^{-c}\log b=O_r(1)`$. Lengths can be written in unary. The number of collections of positions, even if separated by fold, is $`O(b)`$.
* The ordinary symbols cost $`O_r(Wb)`$ by §§5–6. There are $`O_r(W)`$ core variables altogether. Hence at most $`O_r(W)`$ explicit addresses are needed, including for all pure core tests. Each takes $`O(b)`$ bits: specify a round, block, label and candidate. The sign vectors in (10) have length $`O(\log b)`$. Fixed orders cover all loops; explicit addresses may be listed at the start with a unary count. No independent flags need to be written per deletion and scale.
* For each F, the probability of a successful history is at least $`2^{-O_r(W b)}`$. Indeed the geometric and table-size conditions cost a factor at most two per main round and per fold, $`O(b)`$ factors. Each positive-local-dimension call of Lemma 2 costs at most a further factor two. On a successful prefix the total number of these calls is bounded by the total local dimension $`O_r(W b)`$; zero-dimensional calls always succeed. One can pad the success trials by dummy ones up to this deterministic bound and multiply conditional lower bounds. Public independent tapes indexed by round, block and address suffice. For every attainable pair take one representative function in one field. Averaging over the tapes gives a common choice successful for at least $`2^{-O_r(W b)}`$ of these representatives. We count this subfamily and absorb the loss; the tapes are not transmitted.

For clarity, one can even use a common tape for mixed characteristics without recording a large prime. For a fixed bit stream run the decoder first in characteristic zero, with definite bounds on loop lengths and a rejection convention for malformed streams. Its only tests depending on the characteristic are row-span tests, including the equivalent rank tests for pure core constraints. Linear forms originate from sample variables, Walsh sums and normalized transforms, sums and differences of earlier estimates, and changes of sign. Every estimate kept for use at later blocks is obtained by these operations, **not** by inserting coefficients from a solved system. Rank tests can always be performed on the full collection of retained rows, with all earlier local columns still present and zero in new rows. Indeed membership of a new row then uses old rows only through the pure core equations they imply. Keeping the old columns for this purpose does not count them as local variables in the next sampling decision.

Along this run there are at most $`2^{O_r(b)}`$ rank or membership tests: labels and sampled addresses have $`O(b)`$ bits; successful candidate lists for sign tests have $`2^{O(\log b)}`$ entries. Even the exhaustive lift search need not do any field operations. Row lengths and the bit lengths of their dyadic entries are at most $`2^{O_r(b)}`$. To check the latter bound, before row reduction there are at most $`2^{O_r(b)}`$ elementary additions, subtractions, and divisions by powers of two of exponent $`O(b)`$ in the construction of all queried forms; use a common power-of-two denominator and charge the exponent and one addition bit at each operation. Loop caps of these sizes do not reject genuine successful runs. For every tested matrix of positive rational rank, clear powers of two and choose one nonzero minor of this rank. Its bit length is $`2^{O_r(b)}`$ by the determinant bound. All larger minors vanish identically. Outside the odd prime divisors of these chosen integers the entire characteristic-zero path is unchanged, by induction over the tests, including rejection. There are at most $`2^{O_r(b)}`$ exceptional primes. For each one the stream has at most one decoded pair, since all tests then take place over the prime field regardless of extension. Thus allowing all fields costs only $`O_r(b)`$ additional bits. This proves (2) in the main range.

If $`W\ge m`$ or d is bounded in terms of r, write the frequency set and a basis of the Walsh evaluation rows at all vanishing physical inputs, using $`O_r(Wb)`$ bits. The span gives exactly those vanishing labels. For these $`0,\pm1`$ matrices every minor has absolute value at most $`m^{m/2}`$, so recording the prime if it is at most this bound, otherwise treating ranks as rational, still fits. Bounded b is covered by changing constants.

Finally, fix a pair $`(A,E)`$ and a field. The subspace of all functions supported in E with spectrum contained in A has dimension at most

```math
|A|\,|E|/2^b\le 2W .                      \tag{15}
```

Indeed choose $`|A|`$ evaluation points of full rank on the character span of A. Every translate still has full rank, by multiplying columns by signs. Thus the intersection size of every translate with E bounds the dimension from above; average. This proves (3). For real signs, the physical and frequency values give at most $`2^{b+1}`$ linear forms in dimension at most $`2W`$. Their sign patterns, allowing zero, number $`2^{O(W b)}`$: the zero rows can be specified by a basis and on the remaining subspace the number of strict sign regions for N hyperplanes in dimension h is at most $`\sum_{j\le h}\binom Nj`$, by adding one hyperplane at a time and restricting to it. Combining with (2) finishes the proof. $`\square`$
