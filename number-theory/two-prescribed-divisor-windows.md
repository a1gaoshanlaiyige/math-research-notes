# Two prescribed divisor windows
## Local joint laws and all the strict improvements in between

> **导读。** 约数的两组等和第一次出现、一个约数等于其余若干约数之和第一次出现，分别记在素数刻度 $\log_2\log p$ 上。即使把两次都钉在各自指定的一格内，也能算到同阶。在临界独立素数模型下，代价是两个等候时长各付一次 $3/2$ 次幂，并非把总时长付两次。还可以同时管住中间所有「等式较短的一侧又少了一项」的时刻。上界把指定时刻切进严格阶梯块；下界在两条停车桥的接合处造第一次碰撞，再抽走接头，重新利用两边的素数。研究稿，未经外部同行评议。

### 1. Results

Use natural logarithms except where a base is given. Choose the set of all positive integers, of squarefree integers, or of odd squarefree integers. Independently at each prime $p$, let the exponent $a_p$ have weight 1 at zero and weight $z/p^a$ at each allowed $a\ge1$, normalized at that prime. Set
$$
 \delta=\log 2,\quad z_*=\delta^{-1},\quad
 \mu=\delta z,\quad I(\mu)=\mu-1-\log\mu,\qquad
 a(t)=(1+t)^{-3/2}\quad(t\ge0).
$$
We consider $0<z\le z_*$; bounds are uniform on compact subintervals of this range. The time of $p$ is $\ell(p)=\log_2\log p$, and $M(t)$ is the product of the powers through time $t$.

For a positive integer $m$, let $b(m)$ be the minimum of
$$
      \min(|A|,|B|),\qquad \sum_{a\in A}a=\sum_{a\in B}a,
$$
over disjoint nonempty sets of positive divisors (on the right sum the elements of $B$). Use $\infty$ for the empty minimum. Thus $b=\infty$ is property $P$, and $b>1$ is property $P'$ in the terminology of [Benkoski–Erdős, pp. 619–620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=3). A **record** is a strict decrease of $b(M(t))$. Write $L$ for the first record and $T$ for the first time the value is 1, using $\infty$ when there is no such time. Both events can occur at one prime. Write $R$ for the total number of records and $R(v)$ for the number in $(v,v+1]$. All records are at positive times, since $2^a$ has property $P$.

**Theorem 1 (two local stops).** As $v,u\to\infty$ with **no relative growth condition**,
$$
 \begin{split}
 \Pr_z\big(v<L\le v+1,\quad v+u<T\le v+u+1\big)
       &\asymp e^{-I(\mu)(v+u)}a(v)a(u),\\
 \Pr_z\big(v<L=T\le v+1\big)
       &\asymp e^{-I(\mu)v}a(v).
 \end{split}                                                     \tag{1}
$$
Both lower bounds can require that $M(L)$ be odd squarefree and **all its proper divisors pass $P$**, and that the product through the end of the last window be odd squarefree. There is no claim that $M(T)$ in the first line is minimal for failure of $P'$.

**Theorem 2 (the record process).** For some $c,\epsilon>0$ and all integers $s\ge1$, if $0\le v_1<\cdots<v_s$ with gaps at least 3, $v_0=0$, then
$$
 \mathbb E_z\left[e^{cR^\epsilon}
             \prod_{i=1}^s R(v_i)\right]
      \le (Cs)^{Cs}\,e^{-I(\mu)v_s}
                       \prod_{i=1}^s a(v_i-v_{i-1}).                \tag{2}
$$
In particular $R$ has a stretched exponential moment, uniformly even conditional on either event of (1) for sufficiently large v and u. At criticality there are constants with
$$
 \Pr_*(L>v,\ T-L>u)\asymp (vu)^{-1/2}
                  \qquad(v,u\to\infty).                            \tag{3}
$$
Here and below $*$ refers to $z=z_*$. Both times are finite almost surely at criticality by [Critical count, Theorem 2][C].

The delay on the scale in (3) has a tail law under the different, exact-count initialization of [Harmonic bias][H]. That law does not give the probability of two particular unit windows. Conversely (1) is an order result, not an equivalent, and the product on its right does not assert independence.

For an arithmetic formulation put $x(t)=\exp(2^t)$ and $\alpha=(1+\log\delta)/\delta$. Among integers $m$ in the chosen set supported on primes through $x(v+u+1)$, take those whose increasing prime-power prefixes have the two first failures in the windows of the first line of (1). Their reciprocal sum has order
$$
              (\log x(v+u))^\alpha\,a(v)a(u).                       \tag{4}
$$
This follows at $z=1$ by multiplying by the local normalizers, of product $\asymp\log x(v+u)$ by [Mertens][M]. The upper limit is on **prime factors**, not on $m$.

### 2. A walk estimate with prescribed visits

Use the labelled walk from [The last logarithm, §§2–5][L]. For a sufficiently large fixed $C_*$ write
$$
     x_i=\exp(C_*2^i),\qquad I_i=(x_{i-1},x_i]\quad(i\ge1).
$$
Let $Z_i$ be independent mean-one Poisson counts. Given these, take independent prime labels proportional to $1/p$ in their respective bins, with replacement. Write
$$
 S_j=\sum_{i=1}^j (Z_i-1),\qquad
 A_j=\{P'\text{ on the product of the labels through bin }j\}.
$$
In particular $S_0=0$. We prove the following uniform version of a parking estimate. For integers $0=t_0\le t_1\le\cdots\le t_s=n$, any $B\ge0$, and $w_i\ge0$ with $\sum_{i\le n} w_i\le C'$ fixed,
$$
 \mathbb E_*\left[
      e^{\sum_{i\le n}w_i Z_i};\ A_n,\quad S_{t_i}\ge-B
                                    \ (1\le i\le s)\right]
 \le \{C(s+1+B)\}^{Cs}\prod_{i=1}^s a(t_i-t_{i-1}).
                                                                    \tag{5}
$$
Here $\mathbb E_*$ denotes the mean-one walk calculation. Constants may depend on $C'$ and $C_*$. We keep the dependence on the number of visits.

**Barrier accounting.** Start without the exponential weight, fixing the maximum $M=\max_{j\le n}S_j$. We show a bound
$$
      \{C(s+1+M+B)\}^{Cs}\,e^{-c M^{1/4}}
                           \prod_{i=1}^s a(t_i-t_{i-1}).           \tag{6}
$$
Repeated visit times may be dropped. We will allow a different fixed power Cs each time on the right of (6). Call such a factor an overhead.

On a walk segment of length $j$ starting at zero the estimate [Error of the clock, (7)][E] gives
$$
 \Pr(\max S\le r,\ S_j=r-h)\le C(1+r)^3(1+h)a(j)\qquad(r,h\ge0).
                                                                    \tag{7}
$$
Consequently, cutting the walk at visits with prescribed or summed heights in $[-B,M]$, demanding just the barrier M, costs at most the product of the $a$'s of the lengths, times an overhead. In fact one can use the relative barrier $M+B$ and endpoint in $[-M-B,M+B]$ separately on each segment. The same bound holds with the extra factor $e^{Z_j}$ for the last count on any such segment of positive length: prescribe this count z, use (7) up to the penultimate step with the endpoint shifted by $1-z$, and sum the Poisson exponential moment with a polynomial weight.

A bounded number of extra cuts, summed over all their locations, is harmless: $\sum_{i=0}^j a(i)a(j-i)\ll a(j)$, and we may sum over the choices of which visit intervals to cut. A bounded number of extra heights as low as $-h-B$ at such cuts costs at most an additional fixed power of $1+h$; apply (7) only on the affected segments with this enlarged range. These rules prove (6) for bounded M without the test $A_n$. We explain how to keep the factor involving M for large M.

### 3. Trials on a walk with visits

Let j be the first time attaining $M>0$. Through j we have a concatenation of m complete strict ascending ladder blocks, $1\le m\le M$; a block ends at the first strict increase above its own starting height. Use
$$
                  u=\lceil M^{3/4}\rceil .
$$
We use the trial and disjoint-chunk proof of [L, §5][L], giving the visit accounting in detail. The following are its inputs from [L, §§2–4][L].

* At a strict record k of height r, discard the first r positions, retaining the last k. Through bin $i\le k$ the retained count is $\max(0,i+S_i-r)$. A good record has reversed bounds $S_k-S_{k-v}\le C_0(v+1)^{2/3}$, squarefree retained product passing $P$, the modular test in [L, §2][L], and at most $C_3 2^k$ ordered distinct retained divisor-index pairs with log difference of absolute value at most one. At a good late record, with next block a certain fixed word, fresh labels yield failure of $P'$ by the end of the word with probability at least $\epsilon_0>0$. The word consists of $K-1$ zeros and one count $J+1$, for fixed $J\ge K$.
* For given occupancies satisfying the reversed bounds, the cost of failure of the modular test **while squarefree and passing $P$** is $O(e^{-ck})$ over the original independent labels. For any k as above, the expected number of near pairs with last differing position in bin i, divided by $2^k$, is $O(2^{S_i-S_k})$, even conditionally on all preceding labels. Indeed for retained position l there are at most $2^{k+l}$ pairs, and the probability for its prime to hit a specified log interval of length two is $O(2^{-i})$ by Mertens; sum geometrically to $l=i+S_i-S_k$ in an occupied bin.
* In the ordinary iid sequence of blocks, a chunk of $u+1$ blocks is **available** with probability bounded below, uniformly in u. This asks for the last block to be the specified word and for the preceding u blocks, of total length U, to have reversed heights $D_v$ from their endpoint satisfying
$$
     D_v\le C_0(v+1)^{2/3}\quad(0\le v\le U),\qquad
                  \sum_{v=0}^{U-1}2^{-D_v}\le C_6
$$
for fixed constants. The constants can be chosen as in [L], with $C_3$ large after $C_6$. In particular increasing $C_0$ for finitely many fixed requirements, before the other choices, does not hurt.

**Accounting for the number and availability of blocks.** Take a small constant $\lambda>0$. We can exclude $m<\lambda M$ at the cost (6). Also if $m\ge\lambda M$, take consecutive disjoint chunks in its last half, dropping a remainder. We may exclude having fewer than $c_1 M^{1/4}$ available chunks for some $c_1>0$, again at the cost (6).

To see both assertions, first fix j and m. The part after j is handled by (7), with the remaining visits. For the part through j, cut at the prescribed visits and j. Specify which block contains each internal visit, using the block ending there for a visit on a boundary. Split these marked blocks into pieces at the specified visits. In each interval between successive cuts designate a longest piece, counting whole unsplit blocks as pieces. Designate by **index** in this list of pieces, with at most $m+s$ choices per interval. Thus there are $O(s+1)$ marked or designated blocks and choices costing at most an overhead.

Hold the unmarked, undesignated blocks fixed. Within the exceptional blocks sum over all lengths of nondesignated pieces. Each designated length is then forced by the total length of its own interval and must be at least the interval length divided by $m+s$. On exceptional pieces the barrier estimate (7) applies separately, since their endpoints are visits or strict record heights in $[-B,M]$. Use the relative version, which does not ask for the absolute starting height. Sum over the free lengths using $\sum a(i)<\infty$; the forced lengths give precisely the interval factors up to an overhead. This argument is an upper bound on independent count words: the split blocks have only been relaxed by dropping their first-passage requirements. A visit on a block boundary does not require an empty piece or an extra step.

If using the weight exponential in the total advance M of the blocks, each exceptional block incurs just the last-count weight already allowed by (7), since its advance is at most its final count. The other blocks each have a fixed finite exponential moment for their advance by [L, (13)][L]. We gain $e^{-M}C_7^m$, giving the first exclusion on choosing $\lambda$ sufficiently small. For the second exclusion use no exponential weight. Ignore every chunk meeting an exceptional block. As long as $s+1\le c_2 M^{1/4}$ for sufficiently small $c_2$, a fixed fraction of all chunks remain and their availability tests are independent in the unconstrained sequence of the other blocks. The binomial lower tail gives the claimed saving. When $s+1>c_2 M^{1/4}$, the factor $e^{-c M^{1/4}}$ can already be inserted into (7) by increasing the overhead. Finally sum m, and sum j by the extra-cut rule after (7).

**Exclusions for long histories.** In the preceding available chunks, consider the trial at the end k of the first u blocks. Its height r is at least $\theta M$ for $\theta=\lambda/4$. The following exclusions, made over all candidate records of these heights, cost at most (6) in all.

1. The first $\lfloor\theta M/4\rfloor$ bins must contain fewer than $\theta M$ positions, counting only through n if necessary. Failure costs $e^{-cM}$ by the Poisson tail. For visit accounting drop the constraints through this short segment, losing at most $(1+M)^{O(s)}$ in the interval factors; from its endpoint continue by (7), as the height is between $-M$ and M. For the straddling interval of length l, dropping at most M steps from its start loses at most $(1+M)^{3/2}$ in $a(l)$. Thus k lies past the cutoff and no label is retained from the first bins just described.
2. At every such k the reversed bound must hold for $v>u$. For a violation add cuts at $k-v,k$, prescribing $h=S_k-S_{k-v}>C_0(v+1)^{2/3}$. Through these v steps use only the Poisson bound $e^{-c\min(h^2/v,h)}$, dropping the internal visit restrictions there. To restore all their interval factors costs at most $(1+v)^{3(s+1)/2}$, since each piece dropped has length at most v. The neighboring segments by (7) incur only a fixed power of $1+h$ beyond an overhead. Now $\min(h^2/v,h)\gg v^{1/3}+\sqrt h$. Absorbing the loss in v into half the exponential costs $(C(s+1))^{Cs}$ by maximization. Sum h and use the extra-cut rule, gaining $e^{-c u^{1/3}}$.
3. At each of these k require that the near pairs with last differing bin i satisfying $S_k-S_i\ge u$ number at most $(C_3/2)2^k$. By the second input above, insert cuts at i and k, and sum the gap $h=S_k-S_i\ge u$ with weight $O(2^{-h})$ and the polynomial losses from (7). Markov's inequality gives a gain $O(2^{-u/2})$ up to an overhead.
4. At all these records satisfying the full reversed bounds, require squarefreeness, $P$ and the modular test on the retained labels. Conditional on counts, the cost of a repetition or a signed relation is
$$
      \ll \sum_{i>\lfloor\theta M/4\rfloor}
                    (i^2+3^{2^i})e^{-C_*2^{i-1}} .
$$
This is [L, §5(iv)][L]: through bin i at most i positions are retained, and in a signed relation on divisor indices with earliest possible last position, the coefficient of this variable is nonzero. The modular exception costs $O(e^{-ck})$ as above. Use $C_*$ large; summing over at most M records for each fixed count word and using (7) gives the claimed saving.

**Fresh trials.** Fix the count word, subject only to the count conditions, not the label tests. For each available chunk all bins before it have gap from k at least u, since the beginning was a record and each new block raises the record by at least one. Given the labels before the chunk, the expected contribution from the remaining bins through k to the normalized near-pair count is $O(C_6)$. It is at most $C_3/2$ with probability at least $1/2$ on choosing $C_3$ large. Count a modified success if this last bound holds and either the record is not good, or the last block gives a representation by the trial. Its conditional probability is at least $\epsilon_0/2$ regardless of the earlier labels, since goodness is evaluated before using the last block. Outside the exclusions every modified success contradicts $A_n$. Absence of modified successes costs $e^{-c M^{1/4}}$ on the count words kept, to which we apply (7). This completes (6).

Sum M, using
$$
 \sum_{M\ge0}(1+M)^{Cs}e^{-cM^{1/4}}\le (C_8 s)^{C_8 s}.
$$
To restore the exponential weight in (5), expand each $e^{w_i Z_i}=(1+(e^{w_i}-1))^{Z_i}$, deleting all marked positions. The remaining product still passes $P'$, and all visit requirements hold with B increased by the total number deleted. By the Poisson formula their multiplicative costs are $(e^{w_i}-1)^j/j!$ for j deletions in bin i. Summing amounts, up to a bounded factor, to increasing B by a Poisson variable of bounded mean, whose moments of order Cs are at most $(C_9s)^{C_9s}$. This proves (5).

### 4. From visits to actual records

We prove a moment bound first for full prime bins, using $I_i$ now for actual primes, and writing $R_i$ for the number of records in bin i. For $1\le j_1<\cdots<j_s$, $j_0=0$, and positive integers $q_i$ of sum q we claim
$$
 \mathbb E_z\prod_{i=1}^s R_{j_i}^{q_i}
       \le (Cq)^{Cq}e^{-I(\mu)j_s}
                   \prod_{i=1}^s a(j_i-j_{i-1}).                    \tag{8}
$$
We call bins at the specified indices marked. Take exponents only through bin $j_s$. Separate into D, comprising **all** selected prime powers through $x_0$ and those of exponent at least two above $x_0$, and the remaining singleton primes. Denote the distinct and total prime counts of D by $\omega(D),\Omega(D)$.

Use first the critical law. Given the specified D as part of an outcome, represent the remaining singleton choices by the labelled mean-one walk through bin $j_s$. On distinct labels coprime to D, with order in each bin forgotten, the original joint masses are bounded above by the walk masses multiplied by
$$
            C\frac{z_*^{\omega(D)}}D\,e^{W},\qquad
                   W=\sum_{i\le j_s} C'2^{-i} Z_i .                 \tag{9}
$$
Indeed each bin reciprocal mass is $\delta+O(2^{-i})$ by Mertens, and the logarithm of the ratio of the zero-exponent normalizer to $e^{-1}$ has the same error. The factors from the initial primes cost a fixed constant. This is an unnormalized upper comparison; we need not condition the walk on avoiding repetitions or D. In particular
$$
            \sum_D \frac{z_*^{\omega(D)}}D e^{c_0\Omega(D)}<\infty
                                                                    \tag{10}
$$
over the enlarged class of such products, for sufficiently small $c_0>0$, by the convergent product on powers of exponent at least two.

Let K count all singleton positions in the marked bins. Omit those bins' labels, but keep the steps of the walk, putting zero counts there. Write $S_i$ for the resulting excess walk, and set
$$
          t_l=j_l-1,\quad n=t_s,\qquad B=C_0'+\Omega(D)+K
$$
with $C_0'$ fixed large. Any outcome counted on the left of (8) passes $P'$ before the last marked bin, since there must be a strict drop in that bin. Thus $A_n$ holds for the remaining labels, by inheritance. Also $\prod R_{j_i}^{q_i}\le(K+\Omega(D))^q$.

We justify the visit requirements for the omitted walk. At a record prime p the previous product has some shortest side b, possibly infinite, and a new identity has shorter side $b'<b$. Divide out the least p-power on either side. The terms not containing p now give a **nonzero** signed sum of old divisors divisible by p. Indeed a zero involving both signs would be an old identity with shorter side at most $b'$, and one sign alone cannot give zero. Distinctness is preserved after dividing out the common power. This works even if p arrives to exponent greater than one.

If $S_{t_l}<-B$, the number of divisors of the product immediately before a record in bin $j_l$ is at most
$$
      \tau(D)2^{K+t_l+S_{t_l}}\le 2^{t_l-C_0'} .                   \tag{11}
$$
Here $2^{\Omega(D)}\ge\tau(D)$ also covers the initial primes. Call such a visit bad. Its index is determined by counts and D alone, not by the remaining random labels. Let j be the **last** marked bin with a bad visit, using $j=0$ if none. Then every marked visit has $S_{t_l}\ge-(B+j)$, since $S_i\ge-i$.

For $j>0$ we charge just this last bad visit. If D contains a prime in bin j, (10) restricted to such D has the saving $O(e^{-c2^j})$ by summing over primes above $x_{j-1}$ with exponent at least two. Otherwise the record prime in that bin is a singleton. Conditional on all labels except a specified candidate in this bin, there are at most $K+1$ possibilities for where it fits in the sorted order there. The old signed sum for each such choice has at most $3^{2^{j-1-C_0'}}$ possibilities by (11), each nonzero integer having at most $O(1+j+K+\Omega(D))$ prime divisors in the bin. For this use that the product before that choice has at most $j+K+\Omega(D)$ prime factors with multiplicities, all at most $x_j$, and that the sum of divisors is bounded by the square of the product. Each candidate label has point masses $O(e^{-C_*2^{j-1}})$. Thus even after summing over the K candidates the conditional cost is at most
$$
                      C(1+j+K+\Omega(D))^3 e^{-c2^j}.                \tag{12}
$$
The conditioning is on the original independent labels and the omitted walk event does not use any label of this bin. No arithmetic error is being subtracted at a fixed early time before imposing an arbitrarily distant last visit.

For $\mu<1$ the density up to the end of the last marked bin relative to criticality is at most
$$
              C e^{-I(\mu)j_s}\mu^{\,\omega(M(\ell(x_{j_s})))-j_s}.
$$
This follows by the same prime-product calculation using Mertens. The exponent of $\mu$ is at least $-B-j-1$ on our events, by the visit at n. To sum this cost use $B_0=C_0'+\log_2\tau(D)+K$ **instead of B throughout the visit test**. All the arguments for (11)–(12) still hold since $B_0\le B$ and the first inequality of (11) is unchanged. Now $\mu^{-B_0}$ costs only a fixed power of $\tau(D)$ times an exponential in K. The extra factor $\mu^{-j}$ is absorbed by (12) or its D counterpart. The product (10) still converges with any fixed power of $\tau(D)$ inserted, and the same restricted saving holds with a smaller c.

To finish the calculation, fix D and the marked counts in (9). Their exponential factor from W is at most $e^{C'K}$. For the unmarked positions use (5) with visits at the $t_l$ and barrier allowance $B_0+j$. Forcing the s omitted counts to be zero costs a comparison factor at most $e^s$ (the final omitted bin lies after n). For this upper bound we keep the walk events only on these remaining labels. Since $K$ before the weighting is Poisson of mean s, it can take any fixed exponential weight. Thus (5), (9)–(12), summing over $j\ge0$, give (8): the extra factors to be absorbed, besides the interval costs and $e^{-I(\mu)j_s}$, are bounded by fixed powers $O(q)$ of
$$
                    C(q+1+K+\Omega(D)+j),
$$
with the just described exponentially summable weights. Their sum is at most $(Cq)^{Cq}$ by the exponential moment bound, allowing $e^{O(s)}$ for K. The first walk length $j_1-1$ in place of $j_1$ changes the answer by a bounded factor.

**All records.** Inserting p further factors of $R$ on the left of (8), for any integer $p\ge0$, gives the same upper bound with q replaced by $p+q$ in the overhead. Indeed the number of records through $x_0$ is bounded by a fixed constant. Expand the other factors, order their bin indices and group coincidences, at a cost at most $(C(p+q))^{C(p+q)}$. Apply (8). Each insertion between prescribed times, or before the first, can be summed by convolution, and the sum over gaps after the last is bounded by powers of $\sum a(i)$. The exponential factor only improves with a later last time. This reasoning also gives $\mathbb E_z R^p\le (Cp)^{Cp}$ with no prescribed times, for $p\ge1$. Infinite sums are justified by positivity.

Any unit interval meets at most two consecutive bins (with the half-open convention). Visits before the range of the bins are accounted for by a fixed constant; the time shift $\log_2 C_*$ is fixed. The gap condition ensures that the remaining marked bins are distinct, and replacing each time by its bin index costs at most $C^s$ in the gap weights and exponential. Thus
$$
      \mathbb E_z\left[R^p\prod_i R(v_i)\right]
       \le \{C(p+s)\}^{C(p+s)}e^{-I(\mu)v_s}
                        \prod_i a(v_i-v_{i-1}).                      \tag{13}
$$
For $p\ge s$ absorb the overhead into $(C'p)^{C'p}$, and apply Markov's inequality with $p$ of order $t^{1/C''}$, $C''$ large, to the weighted tail $R>t$. For $t\le (C's)^{C''}$ instead use (13) with $p=0$. This gives (2) with small enough $\epsilon$ and c, for example by integrating the resulting stretched exponential tail. The upper bounds of (1) follow too.

### 5. Two bridges and the first failure

We give the lower construction at criticality. All constants and all shifts of the time origin made in this construction are fixed independently of v and u, except that a scale can vary in a specified compact interval. Ultimately two bridges of lengths $l=v+O(1)$ and $m=u+O(1)$ will be used. For the simultaneous failure only the first is needed.

**The bridge.** For a sufficiently large fixed $C_0$, a reference Poisson count word of length n satisfying
$$
 \begin{gathered}
 h_0=h_n=0,\quad h_i=i-\sum_{t\le i} Z_t,\qquad
     0\le h_i\le C_0(1+\min(i,n-i))^{2/3},\\
       \sum_{i=0}^n2^{-h_i}\le C_0
 \end{gathered}                                                     \tag{14}
$$
has total probability $\gg a(n)$. Indeed the zero-endpoint nonpositive bridge for S has probability $\asymp a(n)$ by [L, (11)][L]. On it the last sum has bounded conditional mean by (7), splitting at i and summing over $h_i$ with weight $2^{-h_i}$. For $i\le n/2$ use the ordinary Poisson lower deviation on the first i bins, and (7) at barrier $h_i$ on the suffix. For $i>n/2$ use the Poisson upper deviation on the suffix and (7) on the prefix. After dividing by the bridge probability the two tails above the envelope in (14) are summably small for large $C_0$: at height H and shorter length j they cost at most
$$
          C(1+H)^4\exp(-c\min(H^2/j,H)),
$$
with zero-length pieces omitted. Increase $C_0$ for all three tests. In particular $Z_i\le 1+h_{i-1}$.

For reference bins with log endpoints $C_1 2^{i-1}, C_1 2^i$ and labels proportional to $1/p$, the mean-one Poisson mass on distinct labels with order forgotten is comparable to the true critical prime mass on **exactly** those singleton primes. The log ratio per bin is $O((1+Z_i)2^{-i}/C_1)$ by Mertens and the higher powers as in (9). This is summable on (14). The assertion also holds on an independently shifted second bridge, with larger initial log cutoff. In any interval of bounded time length, asking for exactly a bounded number of specified singleton primes has probability comparable to the reciprocal of their product. These lower comparisons remain true throughout the three ambient conventions when only odd squarefree outcomes are specified.

**First stop.** We describe precisely the input from [Two clocks, §§4–6][S]. Use its alphabet of size $h=2$ for a simultaneous failure, or $h=3$ for a separated one. There are fixed constants $a_0,J_0,L_0$, an odd squarefree seed with $a_0$ primes, and a fixed $C_1$ sufficiently large. Prescribe exactly the seed through $\exp(C_1)$ and use (14) for l bins at this scale, with independently sampled labels. Set
$$
             B_1=2^{a_0+J_0+L_0},\qquad t=B_1 2^l .
$$
After the bridge use $J_0+L_0$ further primes and a last triple, all above $\exp(C_1 2^l)$ and through $\exp(2.84t)$, with **no other selections** there. With probability bounded below conditional on any allowed counts, this can be done so that:

* The final product is odd squarefree, fails $P$, and all its proper divisors pass $P$. The largest prime is in the triple. In the binary case the product also fails $P'$.
* We can demand
$$
              \left|\frac{\log q}{t}-\lambda\right|<.0002           \tag{15}
$$
for all three final primes q, for some $\lambda$ in any one of finitely many preassigned fixed positive-length subintervals of $[1.927,1.929]$ or $[2.80,2.81]$, respectively.

Here $C_1=CR$ in the notation of [S], with the seed length R there. To check the change from the stopped bridge used in that paper, (14) gives [S, (2)][S] with $\rho=0$ and no mark, including the weighted sum of counts by the bound on $Z_i$. In [S, Lemma 2][S] and its proof only those occupancy bounds, total l, and the independent label laws are used: they give the log-product bound by geometric summation, the near-pair bound in expectation by $\sum 2^{-h_i}$, the prefix bound for the first nontrivial digit relation, and both sets of position counts for the modular estimate. Thus that lemma gives a fixed success probability also here. Its spreading and grid labels have densities bounded by constants times $1/p$ per prime, and at most a fixed factorial of orderings are involved. The triple estimate [S, §5][S] gives total reciprocal weight bounded below for each successful core. Restricting $\lambda$ to the indicated subinterval still leaves $\gg t$ dyadic product scales; see also [Two primitive sequences, §§7–8][U] for the binary construction. These steps give the stated lower bound, by the interval comparison just made. In particular we have **not** conditioned those label estimates on any purity test.

Choose l so that
$$
                  2^v\le \lambda_0 t<2^{v+1}
$$
with $\lambda_0=1.928$ or $2.805$. In the binary case, if $2^v\le1.927t$ take $\lambda\in[1.9273,1.9276]$, and otherwise take $\lambda\in[1.9284,1.9287]$. In the ternary case use the split $2^v\le2.802t$ and take $[2.803,2.804]$ or $[2.806,2.807]$, respectively. By (15) the entire triple is in $(v,v+1]$ in time. The minimality therefore gives $v<L\le v+1$. Require no other primes through the larger of time $v+1$ and the time of $\exp(2.84t)$, costing only a fixed factor. This proves the simultaneous lower bound at criticality.

In the ternary case almost all the above mass **does not yet fail** $P'$. Here is a direct uniform bound. For any squarefree prefix of the required $M(L)$ before its final prime, if there are $d_0$ divisors then the possible signed sums not involving that prime in a one-target identity number at most $2(1+d_0)2^{d_0}$. Choose a possible target among those divisors or no target. The sum is nonzero by the purity of the preceding product. At the final prime we have $d_0=4t$; thus even on the whole last log window
$$
            4t\log 2<2.7998t\le\log q .
$$
To see the unconditional cost, restrict to squarefree outcomes in which the preceding product has $a_0+l+J_0+L_0+2$ primes. Each such sum for a given prefix has $O(1+l)$ possible prime divisors in the triple range. The mass of that prefix followed by any particular last prime q and no more selections through the prescribed cutoff equals $z_*/q$ times the mass of just the prefix at that same cutoff. Summing gives $O(e^{-c t})$, negligible compared to $a(l)$. This subtraction concerns the first stage alone, not a probability of order $a(l)a(m)$ with m unrestricted.

### 6. Deleting the joint and making a second stop

Continue from the ternary first stage. Choose a fixed $C_2$ very large relative to $C_1,B_1$. A scale $C_3\in[C_2,2C_2)$ will be set below. Require no more selections through $\exp(C_3 2^l)$ at a fixed-factor cost, and then use an independent bridge (14) of length m in bins with log endpoints
$$
                     C_3 2^{l+i-1},\quad C_3 2^{l+i},
                                \qquad 1\le i\le m .
$$
Given the counts of both bridges, the following estimates hold.

First the whole product can be kept squarefree and passing $P'$ throughout the second bridge. Indeed given success through the first stage (including $P'$), in bin i of the second bridge the old divisor count is at most $8B_1 2^{l+i}$ by (14). At a first new violation, a nonzero signed sum of old divisors is divisible by the triggering prime, as in §4. Exposing the labels in their sampling order suffices: passing $P'$ at the end implies passing at every preceding numerical prefix. Along this order the same count bound applies. Each such sum has at most $O(1+l+i)$ possible prime divisors in the bin. Since the number of sums is at most $3^{8B_1 2^{l+i}}$ and the largest label mass is $O(\exp(-C_2 2^{l+i-1}))$, choosing $C_2$ large gives total cost $O(\exp(-c2^l))$ over all second-bridge bins, uniformly in m. Repeats cost that little as well.

Now remove the seed, the $J_0+L_0$ intermediate primes and the triple, leaving just the two bridges. This removal is **only** to obtain a subproduct for use in a representation; all tests on the original product remain in force. Let $k=l+m$ and let b denote this subproduct. It has exactly k primes. It can also be taken to pass $P$: through l it does so by minimality of the first stop, and on the second bridge apply the preceding union bound to this subproduct and a first signed relation.

We verify the good-record hypotheses of [L, §§2–3][L] for this b, in their deterministic form without an earlier strict record requirement. Indeed, combining (14) on the two bridges gives
$$
 \begin{gathered}
 h_i=i-\sum_{s\le i} Z_s\ge0,\quad h_k=0,\qquad
 h_i\le C_0(1+k-i)^{2/3},\qquad
                         \sum_{i=0}^k2^{-h_i}\le2C_0 .
 \end{gathered}                                                     \tag{16}
$$
Here $Z_s$ counts **only retained labels**, with the second bridge indexed after the first. The two scales differ, but all bins have log lower endpoints at least $C_1 2^{i-1}$ and upper endpoints at most $C_3 2^i$. The last bin is occupied because $h_k=0$. In particular [L, (6)][L] holds with scale $C_3$ and a fixed geometric-sum constant.

For clarity, two further tests are needed for the trial.

* The expected number of distinct ordered divisor-index pairs with log distance at most one is at most $C_4 2^k$ by the last-differing-bin bound in §3 and (16). Here we use the **original independent** label probabilities on the two bridges, conditional on the counts, ignoring the first-stop success event. Alternatively under the true prime masses this estimate, restricted to distinct labels, follows with a further bounded factor by the two bridge comparisons. Any first-stage restrictions can be dropped for this upper bound. Thus by Markov we can enforce the required near-pair bound by choosing its constant large after the fixed first-stage lower probability.
* With the original labels and given counts, failure of the modular requirement while squarefree and passing $P$ still costs $O(e^{-ck})$. Here are the details for the two scales in [L, §3][L]. One needs $\gg\log D$ divisors from the first $k-H_0$ bins whose subset sums are distinct modulo D, for each sufficiently large $D\le b^3$ and fixed large $H_0$. At $j=\lfloor\log_2\log D\rfloor\le k/500$ use disjoint groups of $j-8$ positions from the middle third, numbering at least $k/(5j)$ groups by (16). For $k/500<j\le k-J_1$, with $w=\lceil C_5(k-j+1)^{2/3}\rceil$, use $j-2w$ low positions through bin $j-w$ and ten disjoint groups of $2w-8$ high positions in bins $j+6$ through $j+40w$. Inequality (16) gives these counts when $C_5$ and then $J_1$ are large. The square of the low product is at most $D^{1/10}$ by (16) and the upper scale $2C_2$; all high primes exceed $D^{10}$ by the lower scale $C_1$. The independent group failure estimates [L, (9)–(10) and §3][L], conditioning just on the low labels when present, are therefore unchanged: at most $D^{-7/20}$ per group when the low product passes its own checks. The failures summed over D cost $O(e^{-ck})$. For $j>k-J_1$ use all positions through bin $k-J_2$ for sufficiently large fixed $J_2$: their product squared is less than D and (16) gives $\gg 2^k\gg\log D$ divisor indices. These arguments permit returns to $h_i=0$ before k. As in the near-pair estimate we bound the intersection with the planted event by dropping the event itself.

Thus we retain mass $\gg a(l)a(m)$ on which the core b has all deterministic trial properties. More explicitly, before the two additional tests the two bridges and the first-stop rules give this lower bound, with loss $O(e^{-ct})O(a(m))$ for the ternary exception and $O(e^{-c2^l})O(a(l)a(m))$ for second-bridge failures. The additional tests each cost at most an arbitrarily small constant times $a(l)a(m)$ by the upper comparisons. The bridges have mass $O(a(l))$ and $O(a(m))$ by (7). This is why even a second window far beyond any function of the first is covered.

**The second stop.** Choose $K$ large, then J large, in the deterministic trial of [L, §2][L]. These constants work uniformly over the interval for $C_3$: the product bounds there have scale $C_3$ on both sides, and the near-pair and modular constants are uniform. More explicitly, $C_3 2^{k-1}\le\log b\le C_6' C_3 2^k$, with the upper bound from (16), so the powers P in the trial with
$$
               .65 C_3 2^{k+K}\le\log P\le .75 C_3 2^{k+K}
$$
are in $[b^{1000},b^{A_0}]$ with a single fixed $A_0$ on choosing K large. The separated divisor scales, residue and interval bounds in [L, §2][L] use only the two tests above, the size estimates and the presence of a last-bin prime. Thus after $K-1$ empty bins, exactly $J+1$ fresh primes in bin $k+K$ give a representation on a multiple of b with probability bounded below. In fact the displayed scales give $\gg\log b$ choices of dyadic P, and the disjoint boxes of [L, (8)][L] have total reciprocal weight bounded below. This is the ordinary critical continuation, with only a fixed number of bins and fresh labels beyond k. A representation on the subproduct suffices.

Set m and $C_3$ by
$$
                         C_3 2^{l+m+K}=2^{v+u+1},
           \qquad C_2\le C_3<2C_2 .
$$
This has an integer $m=u+O(1)$ tending to infinity. The trial bin is exactly the second window. No prime since the second bridge and before the trial bin is selected. Thus the first $P'$ failure occurs in that window as required, proving the first lower bound of (1) at criticality.

At the end of the last window the total distinct count in either construction equals the time plus $O(1)$, since each bridge contributes exactly its length and all other counts and gaps are bounded. By Mertens the likelihood of the z law relative to criticality is therefore comparable to $e^{-I(\mu)(v+u)}$ or $e^{-I(\mu)v}$ respectively. This proves both lower bounds throughout the indicated range.

Lastly, summing (1) over integer pairs of unit windows gives (3). For instance for the upper bound use first-window left endpoints from $\lfloor v\rfloor$ onwards and gaps of integer left endpoints from $\lfloor u\rfloor-1$ onwards. For the lower bound shift both thresholds up by two; these disjoint events can still require minimality at L. This completes the proofs. $\square$

[C]: the-critical-prime-count-for-divisor-sums.md
[E]: the-error-of-the-prime-count-clock.md
[H]: the-harmonic-bias-of-a-long-gap.md
[L]: the-last-logarithm-for-one-divisor.md
[M]: https://arxiv.org/pdf/math/0504289#page=3
[S]: when-the-two-divisor-clocks-separate.md
[U]: the-two-primitive-sequences-meet-at-full-order.md
