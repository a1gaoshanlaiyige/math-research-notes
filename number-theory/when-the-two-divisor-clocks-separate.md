# When the two divisor clocks separate
## A positive mass at zero and a sharp tail for the difference of the actual hitting times

> **导读。** 约数的两个禁令，一是不许出现两组不同的约数子集和相等，二是不许出现一个约数等于若干其他不同约数之和。它们第一次失效的时刻，在布朗尺度下相同，在不缩放的双对数时间上却有两面：以不消失的概率，同一个新素数同时打破两道禁令；也以不消失的概率，先有较一般的碰撞，还要等很久才有单个约数被表示。后一个等待时间超过 $u$ 的尾概率是 $u^{-1/2}$ 量级。两种事件都能由具有足够多素因子的普通整数继续随机添素得到。关键是给同一组三素数方程换一套数字，平衡三进制允许的熵超过二进制，而单项表示仍受二进制限制。本文为研究稿，未经外部同行评议。

### 1. The two clocks

Use the setting of [The error of the prime-count clock][E], **conditioning initially on $P$**. For clarity, let $P$ denote distinctness of all subset sums of positive divisors, and $P'$ absence of a representation of any positive divisor by a sum of distinct other divisors. Use all integers, squarefree integers, or odd squarefree integers throughout. With natural logs except for the indicated base, let
$$
 \delta=\log 2,\quad z_*=\delta^{-1},\qquad N=\log_2\log x,\qquad
                       d=N-k\to\infty,\quad d=o(N).
$$
Choose the initial integer uniformly up to $x$ in this set, conditional on $P$ and exactly k distinct prime factors. Alternatively take independent prime exponents up to x with weights $1$ at zero, $z/p^a$ at each allowed positive exponent a, then condition on the same tests. This second sample does not depend on $z>0$. For **either** initial law, continue at primes above x by independent exponents with parameter $z'=z_*(1+\theta/d)$, where $\theta$ is fixed or tends to a finite real number.

Let $m_s$ be the product after all primes through $\exp(2^s\log x)$ have been examined, $s\ge0$. Write
$$
 H(s)=\omega(m_s)-N-s,\qquad
 L_F=\inf\{s\ge0:F(m_s)\text{ fails}\},\qquad F=P,P',
$$
with empty infimum infinity; $\omega$ counts distinct primes. In particular $L_P\le L_{P'}$. Put $G=L_{P'}-L_P$, with $G=0$ on joint infinities.

**Theorem.** For constants $c,C>0$,
$$
 \begin{split}
  &\liminf_{x\to\infty}\Pr(L_P=L_{P'}<\infty)\ge c,\\
  &\frac c{\sqrt u}\le
      \liminf_{x\to\infty}\Pr(L_P+u<L_{P'}<\infty)
      \le \limsup_{x\to\infty}\Pr(G>u)
      \le\frac C{\sqrt u}\qquad(u\ge1).
 \end{split}                                                        \tag{1}
$$
These constants may be chosen locally uniformly in $\theta$. Both lower bounds still hold if we additionally require that **every proper divisor of the product at time $L_P$ passes $P$**.

The upper bound and negligible probability of mixed finiteness follow from [E, (2)][E]. They would not by themselves give either lower bound: even two clocks always ringing together could each have a large error relative to an external alarm. Our assertions refer to the original time coordinate, with no division by $d^2$. We do not claim a limiting distribution or a sharp tail constant.

We give a stopped construction with two versions. A last group of three prime variables is taken from [The two primitive sequences][U]. For simultaneous ringing we use the binary coefficients of that paper. For separate ringing we replace the coefficient bits by balanced ternary digits and bound premature single-divisor representations by the **binary** digit count. The labelled bridge needed to realize these constructions at positive conditional probability is the same in both cases.

### 2. Making a long prefix available

Let $D_a$ be a fixed squarefree seed with $a$ distinct odd primes; its choices are specified below. Let R be its fixed log block length. For a sufficiently large constant C put
$$
    x_i=\exp(CR2^i),\quad I_i=(x_{i-1},x_i],\quad
    n_0=1+\lfloor N-\log_2(CR)\rfloor,\qquad n=n_0-1-g,
$$
where g is a sufficiently large fixed positive integer. In particular $x_{n_0}>x\ge x_{n_0-1}$ and $x_n\le x^{2^{-g}}$. Require exactly the seed through $x_0$.

Here is a reference count experiment, before choosing the actual primes. Use $e=0$ for the prime sample, $e=1$ for integers. In the first n bins use Poisson counts $Z_i$ of mean $\mu=(k-e)/N$ and set
$$
             h_i=i-\sum_{t\le i}Z_t,\qquad h_0=0.
$$
We use $\mu$ only for the first n bins. Require $h_i\ge0$ there and
$$
                 h_n=B=n-k+e+a=d+O(1).
$$
Give the skipped bins through $n_0$ zero counts except for e at $n_0$, reserving this last position for a mark. Thus $h_{n_0}=b_0=n_0-k+a=d+O(1)$. Continue with iid Poisson counts of mean one and stop the first time the deficit is zero, requiring it to stay strictly positive before then. Use only times
$$
          l=n_0+q,\qquad \lceil d^2\rceil\le q\le\lfloor2d^2\rfloor .
$$
In particular the total number of positions through l is l. Write $\rho=B/n=o(1)$, $\nu_i=1+\min(i,l-i)$.

**Lemma 1.** For a sufficiently large absolute $C_0$, the events just described, with the additional restrictions
$$
 \begin{gathered}
   h_i\le C_0(\nu_i^{2/3}+\rho\nu_i)\qquad(0\le i\le l),\\
   \sum_{i=1}^n2^{i-n}Z_i+\sum_{i=1}^l2^{-h_i}\le C_0 ,
 \end{gathered}                                                     \tag{2}
$$
have total probability $\gg d n^{-3/2}$ under the reference count experiment. We take x sufficiently large for any fixed earlier and skipped bins. In particular the constants in (2) can be taken before g, C and the seed are fixed.

**Proof.** Put $a_j=(1+j)^{-3/2}$. By [Critical count, §2][C] the initial walk requirement has probability $\asymp B a_n$: the ordinary ballot expression in (6) there applies since $n(1-\mu)=B+O(1)$. The conditional expectation of the weighted initial count sum in (2) is bounded: deleting a marked position in any bin costs a factor $\mu$ by Poisson sampling and leaves an admissible path with endpoint $B+1$. Also $\mathbb E\sum_{i\le n}2^{-h_i}=O(1)$ conditionally, by [E, (10)][E] at barrier zero.

We can require, outside arbitrarily small conditional probability,
$$
 \begin{array}{ll}
 h_i\le \rho i+C_1(1+i)^{2/3} & (i\le n/2),\\
 h_i\le B+C_1(1+n-i)^{2/3} & (n/2<i\le n).
 \end{array}                                                       \tag{3}
$$
For the first bound split at i and use [E, (7)][E] on the suffix, with upper barrier $h_i$ for the count-minus-time walk and endpoint $h_i-B$. After division by the initial probability we need only multiply the unrestricted Poisson tail probabilities at a specified $h_i$ by $O((1+h_i)^3)$. For the second bound split at i, pay $O((1+h_i)a_n)$ on the prefix and the ordinary Poisson upper tail on the last $n-i$ steps with excess $h_i-B$. The tails in both estimates are summable uniformly as $C_1\to\infty$, by the bound $\exp(-c\min(y^2/j,y))$ at deviation y over j steps. Since $B\asymp d\le\sqrt q+O(1)$, (3) gives the first bound in (2) on this segment. In fact for $i>n/2$ either $\rho i\ge B/2$ or we may use $B\ll(l-i)^{1/2}$ when $\nu_i=1+l-i$. On the fixed skipped segment $h_i=d+O(1)$; its contribution to the negative exponential sum tends to zero.

For the last q steps, reverse the increments $Z_i-1$. Their partial sums must be strictly positive, ending at $b_0$. Write $S_j$ for ordinary partial sums of these mean-zero increments. We shall use
$$
 \Pr(\min_{t\le j}S_t\ge-h,\ S_j=m)\ll (1+h)/(1+j)
          \qquad(h\ge0,\ m\in\mathbb Z).                            \tag{4}
$$
The first passage to $-h-1$ for integer h has probability $(h+1)\Pr(S_t=-h-1)/t$ at t. Indeed the downward skip is at most one: reverse the word and negate, so the cyclic count is $h+1$ strictly positive rotations out of t by the ballot lemma for steps at most one. To see this count, extend the word periodically with height gain $h+1$; the starts followed by strictly higher levels are the last visits to the integer levels, one per level since upward jumps are at most one. Passage is almost sure, as the central limit theorem and the tail zero-one law give $\liminf S_j=-\infty$ almost surely. Sum over $t>j$ using the $O(t^{-1/2})$ maximum atom. Apply this survival bound on the first half and the maximum atom on the second half to obtain (4).

We next need the **opposite** inequality for a positive word, when the upward jumps are not bounded:
$$
                \Pr(S_i>0\ (1\le i\le q),\ S_q=b_0)\gg1/q .
 \tag{5}
$$
On any word of sum $b_0>0$ the sum of the first increments of all strictly positive rotations, counted by starting position, is at least $b_0$. Indeed in the periodically extended walk take the successive starts followed by strictly higher levels. They exist as the last minima on forward tails. The gain to the next start is positive and no greater than the first jump from the current one, since that next start is the last minimum on the remaining tail. The gains telescope to $b_0$ in a period. Thus by cyclic symmetry
$$
 q\,\mathbb E[Z_1-1;\ S_i>0\ (1\le i\le q),\, S_q=b_0]
                              \ge b_0\Pr(S_q=b_0)\gg1 ,
$$
where $Z_1$ here is the first Poisson count in the reversed segment. The contribution on the left from first jumps $j>J$ is $O(\sum_{j>J}j(1+j)\Pr(Z_1-1=j))$ by (4). Taking J fixed sufficiently large gives (5).

On this positive bridge, for $w\le q/2$ we may bound the reversed height at w by $C_1(1+w)^{2/3}$: use (4) on the suffix after that height to pay at most a constant times one plus the height after division by (5), and sum ordinary tails as above. For $w>q/2$ use instead $b_0+C_1(1+q-w)^{2/3}$, using (4) on the prefix and a lower deviation on the last $q-w$ steps. This costs arbitrarily small conditional probability and gives (2) on this segment since $h_{l-w}=S_w$, $b_0=O(\sqrt q)$ and $\rho n=B$.

To bound the conditional sum of $2^{-h_i}$ here, for $w\le q/2$ bound the prefix ending at height h by $O((1+h)^2 a_w)$ by [The last logarithm, (11)][L], and the suffix by (4). For $w>q/2$ bound the prefix by $O(1/q)$ and the suffix ending at $b_0$ from h while staying positive by $O((1+h)/\sqrt{1+q-w})$ for survival alone. For this latter range a better summation is needed: reverse the **suffix** and majorize it by the probability of an ordinary walk ending at $b_0-h$ and never exceeding $b_0$. For $h\le b_0/2$, sum these probabilities over all lengths by splitting at the first maximum between $b_0-h$ and $b_0$. Each possible record height costs at most one after summing over record times, and the nonpositive remainder costs $O(1+h)$ summed over lengths by [C, (6)][C]. This is $O((1+h)^2)$ in total. Heights above $b_0/2$ contribute at most $q2^{-b_0/2}$. Thus the expectation is bounded, as required.

Choose the constants for the preceding restrictions large and use Markov. The positive bridge events are disjoint over q by the strict positivity condition before the first return. Their total probability is bounded below by (5). Independence from the initial segment proves the lemma. $\square$

### 3. Labelling and transfer to the original samples

Condition on any of the occupancies in Lemma 1. Give all positions except the mark independent prime labels, with replacement and proportional to $1/p$ in their bins. For the product w of the seed and the labels through n, take g large enough using (2) that
$$
                w\le x^{.05}.
$$
In the integer sample draw a marked prime with weights $\log p$ in $(x/(2w),x/w]$. It need not lie in $I_{n_0}$ literally. This label exceeds $x^{.94}$ and will never be used as a source of random residues. Let $u_0$ be the product of all l labels, including any mark but excluding the seed. With $U=R2^l$,
$$
       \sum_{i\le l} Z_i2^{-i}\ll1,\qquad \log u_0\le D_0 U,
 \tag{6}
$$
where $D_0$ depends just on $C_0,C$. This follows by bounding $Z_i\le1+h_{i-1}$ from either end in (2).

After these labels we will specify a fixed number of further primes above $x_l$, all with exponent one and requiring no other selections through
$$
                y_l=\exp(2.84t),\qquad t=2^{a+l+J+L},
$$
where $J,L$ are fixed below. For any event using only distinct labels, with initial $P$ true, its conditional probability in the original model is bounded **below** by a positive constant times the following mass:
* use the reference counts and labels above, restricted by Lemma 1, dividing by $dn^{-3/2}$;
* for the further primes sum over unordered sets, with weights the reciprocal of their product.

Here the event in such a sum is a test on the actual integers and primes, so that arbitrary orderings used to estimate the sum must not be counted as different outcomes.

Indeed, use the prime law with $z_0=(k-e)/\log\log x$ up to x and with $z_*$ above x at first. The mass of a specified distinct squarefree set in a full bin, relative to the Poisson count and independent reciprocal labels with order forgotten, is between
$$
                 \exp\{\pm O((1+Z_i)/(CR2^i))\}.
$$
This follows by expanding the product of zero-exponent probabilities and using the bin reciprocal sum $\delta+O(1/(CR2^i))$ by Mertens, as in [C, (11)][C]. The likelihood product is bounded on both sides by (6). The seed, the omitted intervals through $x_{n_0}$ and the zero-exponent product above $x_l$ through $y_l$ cost only fixed factors since $\log y_l/\log x_l$ is fixed. Thus we obtain precisely the asserted comparison for the unconditioned masses in the prime law. For integers the law up to x here is applied to the cofactor w. In the marked formula [T, (9)][T] the factor multiplying the law of w for our permitted marked prime, summed before further tests, is
$$
                  \frac wx\sum_{x/(2w)<p\le x/w}\log p
                           =\tfrac12+o(1)
$$
uniformly by the prime number theorem; the marked distribution within this interval is exactly as specified.

The change from $z_*$ to $z'$ above x is bounded in both directions on this experiment. Up to $y_l$ the time is $q+O(1)$ and the new count is $q+d+O(1)$; the log likelihood is
$$
     (q+d+O(1))\log(1+\theta/d)-(q+O(1))\theta/d+o(1)=O(1).
$$
This uses $q\asymp d^2$ and Mertens again. Different l are disjoint since the first zero of the deficit after $n_0$ is read from the counts, also with the mark: the initial count is always k and only the count through $n_0$ and subsequent bins is needed. Thus stopping at l causes no extra likelihood cost. The normalizers for the initial test and count are $\asymp dn^{-3/2}$ by [C, §§4–5][C], in the integer case after removing $z_0 x Z_{z_0}(x)$ from the mass weighted by $z_0^k\log m$ as in [T, (9)][T]. The logarithmic weighting costs $o(1)$ in total variation by [T, §3][T], or one may bound $\log m\le\log x$ in the numerator and use [C, (17)][C] directly. This proves the comparison.

### 4. Two versions of a stopping core

We need [U, §§2–3][U] with two changes: the positions come from a stopped rather than an ordinary bridge, and in one application all subsequent random coefficients use a different alphabet. We give the details of the adaptations. Call a product admissible for an alphabet if all assignments of its digits to the divisors give distinct sums. The alphabets and their sizes h are
$$
                 \{0,1\}\quad(h=2),\qquad \{-1,0,1\}\quad(h=3).
$$
Admissibility for either implies $P$; only the first is equivalent to $P$. Write $S_i=\sigma(D_i)$ for the sum of divisors of the successive seeds. Put
$$
 r=2^a,\quad R=\log(2(h-1)S_a+1),\qquad A=R/r,\qquad
             \gamma=\log(h)/A,\quad \beta=\gamma-.001 .
$$

For $h=2$ use exactly the seed of [U, §2][U], with $.823<A<.8341$. For $h=3$ start with $D_4=3\cdot11\cdot97\cdot9413$ (trial division through 97 suffices). Each prime exceeds twice the preceding divisor sum; $S_3=4704$. Thereafter adjoin a prime in $(2.001S_i,4.004S_i)$, possible by Bertrand's postulate. This preserves ternary admissibility by separation and gives $1.14<A<1.19$ for sufficiently large a: use
$$
 \log(2S_3)/8>1.14,\quad S_{i+1}<4.005 S_i^2\quad(i\ge4),
       \qquad \log(4.005S_4)/16<1.188.
$$
In both cases $S_a/D_a<1.7$ and $\beta>.829$.

**Lemma 2.** For every occupancy list in Lemma 1 the following construction succeeds with probability bounded below, uniformly for large x. Starting from $D_a u_0$, choose $J+L$ further labels in $(x_l,y_l)$ as below. The resulting product b is squarefree and admissible, and, for $\eta=10^{-7}$,
$$
   \tau(b)=t,\qquad At\le\log b\le(1+4\eta)At,\qquad \sigma(b)<1.8b .
 \tag{7}
$$
There are $\gg\log b$ divisors $T\in[b^{.9999},b]$ separated by ratios at least two. Write $U_*$ for the random sum on b with independent uniform digits. Each T has a specified set of divisors of sum at most $.01T$, containing all up to $b^{.96}$ but not T. Write $U_T$ for the corresponding random sum. Then
$$
\begin{array}{ll}
 \text{atom of either law} &\le b^{-\beta},\\
 \text{atom modulo }m,\quad 2\le m\le b^{.97} &\ll m^{-.76},\\
 \Pr(U_T\in I),\quad |I|\le C'Te^{-v},\quad 0\le v\le .97\log b
                 &\ll_{C'} e^{-.505v}.
\end{array}                                                        \tag{8}
$$
The modular estimate holds even given all digits above $\max(b^{.02},m^{.98})$.

**Proof.** We first retain the near-pair test of [U, (6)][U]:
$$
        \#\{d_1\ne d_2:d_i\mid u_0,\ |\log(d_1/d_2)|\le2R\}
                      \le10^{-4}2^l .
$$
For each possible last differing label at position j in bin i the probability is $O(1/(C2^i))$, by the reciprocal weights in the bin, bounding a log interval of length $4R$ by Mertens. There are at most $2^{l+j}$ ordered pairs to test for that position, and $\sum_{j\text{ in bin }i}2^{j-i}\le 2^{1-h_i}$. The mark cannot be a last differing label by size. When it cancels, the test on earlier positions is independent of its value. Thus (2) gives expected count $O(2^l/C)$. Also require squarefreeness and admissibility of $D_a u_0$. At a first failure with a fresh prime the old nonzero digit difference must be divisible by this prime. The number of possible values is at most $\exp(R2^{i-1})$ in bin i, by grouping all divisors of the seed together for each outside subset and using the prefix bound. Each nonzero value has $O(1+i)$ possible prime factors there by size, the point probabilities are $O(1/p)$ and there are at most i draws. The mark is harmless since $p_*>(h-1)\sigma(w)$, using $\sigma(w)\le w^2$. These tests, including repeats, cost at most .03 on taking C large.

Put $K=2^J,\ W=KU,\ M=2^L$, so $MW=At$. Take $K>100(D_0+C+1)$ and then $\Lambda$ large. Independently choose J spreading labels with logs in $[\Lambda W,2\Lambda W]$ and L grid labels with logs in
$$
    [2^{i-1}(1+\eta)W,\,2^{i-1}(1+\eta)W+\eta W/L],
                       \qquad 1\le i\le L .
$$
Use weights $(\log p)/p$, hence point probabilities $O(1/p)$. As in [U], choose L large with $(2\Lambda J+D_0+10)/M<\eta/100$. The choices lie above $x_l$ and below $y_l$ and give (7), on excluding repeats and losses of admissibility of additional probability $o(1)$. Indeed, in the indicated order (not necessarily numerical order) the respective counts of old differences are bounded by $\exp(2^{i-1}U)$ and $\exp(2^{i-1}W)$ at their i-th steps. For the divisor-sum ratio the early labels cost at most $\prod_{i\ge1}(1+e^{-CR2^{i-1}})^i$ apart from the mark, and all late labels cost $1+o(1)$.

**Modular estimates.** The divisor count [U, (7)][U] holds with $\log h$ on the left in place of $\delta$, using our $\gamma$ on the right: each grid product gives $r2^lK$ divisors. For $\log m\ge K_1 W$, with $D_1=2\Lambda J+D_0+5,\ K_1=10^5(D_1+2)$, the digits through $m^{.98}$ have combined range of length at most $2tm^{.98}<m$. They are distinct as integer sums and their entropy is at least $.76\log m$.

For smaller m let $j=\lfloor\log_2(\log m/R)\rfloor$. As in [U], ignore $j<J_0$ by the constant. For $J_0\le j\le l-J_0$ take
$$
                v=\lceil C_2(\nu_j^{2/3}+\rho\nu_j)\rceil .
$$
Choosing $C_2$ large, then $J_0$ large and sending x to infinity, we have $1000v<\nu_j-1$, and $h_i<v-1$ for $j-v\le i\le j+1000v$ by (2). Omit the mark from **all** choices in this paragraph. There are at least $j-2v$ low positions through bin $j-v$; choose that many, with product $B_0\le m^{.001}$ by (2) and geometric summation as in [Binary cores, (8)][B]. Choose 100 disjoint groups of $3v$ high positions each in bins $j+3$ through $j+1000v$; all these primes exceed $m^2$. For $j>l-J_0$ take all low positions through $l-J_1$ with $J_1$ sufficiently large depending on $J_0$. Their product still satisfies this bound and there are at least $l-2J_1$ of them. Take each group from the grid with $2^{i-1}>3K_1$ and $i\le L-7$, using $2J_1+J+\lceil\log_2K_1\rceil+2$ positions per group. Increase L as needed. This gives the same number and size requirements as in [U]: each group with the low positions gives at least $n_m=\lceil .94\log m/R\rceil$ outside-seed subset products, all below $b^{.02}$ even with the seed included.

For a group use $n_m$ such indices and their full seed digits. There are at most $\exp(Rn_m)\le m^{.945}$ nontrivial patterns of differences, grouping by index. Each is a nonzero multiaffine polynomial in the high primes whenever the retained low product with the seed is admissible, with coefficients bounded by $(h-1) S_a B_0^2\le m^{.005}$. The probability of vanishing modulo m for any fixed pattern is at most $m^{-.98}$ by the composite-modulus peeling estimate [B, (9)][B]. Indeed in the middle range use $K_m=O_C(R2^{j+1000v})$ in that estimate; the loss in the exponent from the $3v$ variables is $O(v/(j+\log R))=O(j^{-1/3}+\rho)$, arbitrarily small in our order of choices. In the top range both the group size and all implicit constants are fixed while m tends to infinity. These estimates condition only on occupancies and the low labels, **not** the mark or any other tests: the law of the unmarked labels is still independent. Thus the 100 groups all fail with probability at most $m^{-3.5}$, summably costing below $10^{-4}$ for all tests. One good group suffices since $.94\gamma>.76$.

**Intervals.** Apply the coverage argument [U, §3, (8)–(9)][U] with $u_0$ in place of the initial product there. It uses only its log bound, the near-pair test, and the independent spreading and grid laws. With probability at least .002 it covers length at least $.625N_0 W$ in the short grid period, $N_0=2^{L_0}$ as there. This is before imposing the tests on the later labels, so the remaining probability is bounded below.

Here are explicitly the changes in turning this into a spacing estimate. With $i_*$ large and a sufficiently large afterwards, put $s_*=\log S_{i_*}$. Within each R-interval the optional primes in $D_a/D_{i_*}$ now give starts spaced between $s_*+\log(h-1+.001)$ and $s_*+2$: the ratio at a reset is $pD_{i_*}/D_i$ and $S_i/D_i$ is nondecreasing and below 1.7. The total span is $R-s_*+O(1)$. The trimming, right-to-left deletion and shortening of the artificial periods in [U, §3][U] thus still give $\gg\log b$ starts $\log T$ as there. Use the same selected divisors: full copies at starts $y\le\log T-s_*-10$, together with all divisors up to $T/(1000t)$. They give the required total and the atom bound by the grid count, since their independent digits have entropy at least
$\gamma((\log T-\log(1000t))/(1+2\eta)-(D_1+2)W)\ge\beta\log b$,
with distinct sums by admissibility. The residue tests above involve only digits belonging to these sets.

For $v_0\le v\le .97\log b$ the chosen starts in $[\log T-v,\log T-s_*-10]$ number at least $.617v/s_*$, taking $v_0$ sufficiently large. In each copy the digit sums have spacing at least the starting divisor. Relative to a last different start, the total range from earlier ones is at most
$$
               \frac{(h-1)e^{s_*}}{(h-1+.001)e^{s_*}-1}<.9999 .
$$
Thus, fixing all other digits, the spacing is $\gg Te^{-v}$. The probability of any specified assignment in the chosen copies is at most $\exp(-.617v\,2^{i_*}\log(h)/s_*)\ll e^{-.505v}$ in both alphabets. This gives (8), including bounded v after changing the constant.

The choices are in the order $C_0,g,C$, then $J,\Lambda$, the position constants, $L_0,L$, then $i_*,a$ before taking x to infinity, just as in [U] with the additional fixed skipped segment. $\square$

### 5. Three final primes

We claim that for each successful b, distinct unordered triples of further primes through $y_l$ of total reciprocal weight $\gg1$ can be chosen so that
$$
         m=bq_1q_2q_3
$$
fails $P$, **every** proper divisor passes $P$, and for the binary alphabet m also fails $P'$. In the ternary case we require
$$
           2.7998<t^{-1}\log q_i<2.8102\qquad(1\le i\le3).
 \tag{9}
$$
In both cases the new primes exceed every prime of b.

For $h=2$ this is [U, §§4–8][U] applied to the fixed b: those sections use (7)–(8), the binary seed grouping and $\lambda\in[1.927,1.929]$, where $(\log X)/t=A+3\lambda$. In particular they do not require the initial occupancy law of [U]. The summation giving reciprocal weight is recalled below for both cases.

For $h=3$ use instead $2.80\le\lambda\le 2.81$ and still $(\log X)/t=A+3\lambda$. For any three scales $T_i$, with repetitions allowed, put
$$
 P_0=\left(\frac{X T_1 T_2 T_3}{3b}\right)^{1/3},\quad
 Y_1=2P_0/T_1,\qquad Y_i=P_0/T_i\ (i=2,3),\quad V=\prod Y_i=2X/(3b).
$$
In the box $q_1/Y_1\in[.9,1.1],\ q_i/Y_i\in[1,1.01]$ for $i=2,3$, (7) and $T_i\ge b^{.9999}$ give
$$
 \left|t^{-1}\log q_i-\lambda\right|<.0002,\quad
 b^{2.30}<Y_i<b^{2.50},\quad
 b^{3.29}<P_0\le e^{(A+2.811)t},\quad .59X<m<.76X.
$$
Take independently
$$
       x_0=U_*,\qquad x_1=T_1-U_{T_1},\qquad
       x_i=T_i+U_{T_i}\quad(i=2,3).
$$
Write $Z(q)$ for the probability of $x_0-x_1q_1+x_2q_2+x_3q_3=0$. This gives a signed collision for distinct primes: there are four disjoint groups of divisors and the digit of $T_1q_1$ is exactly $-1$. It need **not** give a target.

Here we detail why the moment estimates [U, (11)][U] continue to apply:
$$
 \sum_{q\ {\rm prime}} P_0 Z(q)\gg V/(\log b)^3,\qquad
 \sum_{q\ {\rm prime}} (P_0 Z(q))^2\ll V/(\log b)^3.                \tag{10}
$$
* The three coefficient laws for prime variables are still supported in $[.99T_i,1.01T_i]$. The estimates [U, (12)–(15)][U] use only the atom and modular bounds, $\beta>.829$, $Y_i>b^{2.30}$ with $\log Y_i\asymp\log b$, $P_0\gg b^{3.29}$ and $P_0/Y_i\asymp T_i$. The signed intercept has $|x_0|\le1.8b$; neither orthogonality nor the estimates on the absolute Fourier products require its positivity. For each fixed denominator $r'>1$ at a reduced fraction the coprime digits in $U_*$ now supply factors with modulus bounded by
$$
          \max_{1\le a'<r'} |1+2\cos(2\pi a'/r')|/3<1 .
$$
Their number grows at least as $2^{l-O_{r'}(1)}$ by squarefreeness. Thus the elimination of the bounded nontrivial denominators is unchanged, the offset $v/P_0$ costing $O(b|v|/P_0)$. At denominator one the forced value of $q_1/Y_1$ in the real integral still lies strictly between .9 and 1.1 even with the above symmetric coefficient ranges. This gives the first estimate.
* For two independent rows, the reciprocal-angle estimate [U, (16)–(17)][U] uses the three bounds in (8) and the same conditional cutoff. The change from reserved digits is at most twice the previous bound, still $o(h'\min T_i)$ when the angle scale is $h'$ and the modulus is at most $h'b^{.965}$. The lattice counts there already use absolute values. In [U, §6][U] a zero minor involving the intercept is still bounded by one atom since a variable entry is nonzero. For positive angle, the integral projection, sieve and exceptional-minor estimates require $Y_i>b^{2.30}$ and no sign conditions on the constant column. At angle zero the compatibility and two-row atom bound there cost, relative to $V/P_0^2$, at most $b^{o(1)}P_0 b^{-4\beta}$. Here
$$
      \log(P_0 b^{-4\beta})\le(A+2.811-4\log3+.004A)t<-.38t .
$$
This verifies the second estimate.

As in [U, §7][U], Cauchy–Schwarz gives $\gg V/(\log b)^3$ good tuples in the box. Repetitions cost $O(V/b^{2.30})$. To ensure minimality under divisibility, delete any one prime and consider an ordinary signed collision. Group by the remaining prime variables and pass to a minimal vanishing subcollection of the nonzero terms, removing common and absent variables. The core remains clean, so there must be at least two terms. The full monomial on the active variables is impossible by size. The budgets per coefficient when deleting one final prime or one core prime, respectively, are
$$
            (2S_a+1)^{t/r}\le e^{At},\qquad 3^{t/2}.
$$
Indeed the tested digits are just ordinary signs and zeros, including when the deleted prime lies inside the seed. In a linear collision, fixing all but one active prime makes it a divisor of a nonzero sum with at most two or three terms respectively. There are at most $\exp(\max(2A,1.5\log3)t)$ such sums per deletion and choice of variables, each giving boundedly many primes in (9). For a nonlinear collision all three prime variables remain; at most $3^{7t/2}$ patterns occur. Fix a variable so the remaining two occur together. Then [U, (23)][U] gives a nonzero integer to factor: the grouped terms containing both variables, and those divisible by either specified one, are nonempty proper subcollections, each with nonzero value. This costs $\exp(o(t))$ possibilities for the two variables. Thus the fraction discarded relative to V is at most
$$
     e^{(2.38-2.7998)t+o(t)}
       +e^{(3.5\log3-2\cdot2.7998)t+o(t)}=o((\log b)^{-3}).
$$
Every remaining tuple has the claimed minimality.

Finally in either case the $\gg(\log b)^3$ choices of scales give $\gg V$ incidences. For fixed $T_1$ the ratios $q_i/q_1$ determine $T_i$ by the scale separation, so each ordered tuple occurs at most $O(\log b)$ times. Thus each X yields $\gg V/\log b$ tuples. Sum over $\gg t$ choices of X with successive ratios two in the indicated $\lambda$-interval. Since $.59X<m<.76X$ these are disjoint, each tuple has reciprocal weight $\asymp1/V$ and forgetting order costs at most six. This proves the claim.

### 6. Stopping and restarting

The event through $y_l$ in §5, including the core, has probability bounded below in either original conditional sample. Indeed Lemma 1 supplies the reference mass; Lemma 2 keeps a fixed fraction after labelling. The spreading and grid laws cost at most a constant times the reciprocal of the label product, and the triples above supply reciprocal weight bounded below for each success. There are at most $(J+L+3)!$ ways to order or designate the primes beyond $x_l$. Thus §3 applies, including the requirement of **no other primes** through $y_l$. The product changes to m at the largest prime of its triple, and minimality proves that this prime gives the first $P$ failure. The binary experiment therefore proves the first assertion of (1).

For the ternary experiment, in the original continuation we have
$$
 \Pr\{\tau(m_0)=2^k,\ L_{P'}<\infty,\ H(L_{P'})\le1.52\}=o(1).
 \tag{11}
$$
Indeed at the first $P'$ violation write the relation as $A_0+pB_1=0$ with $A_0\ne0$, ignoring any repeated future prime powers as in [E, §2][E]. The number of possible old parts with j old divisors is at most $2(1+j)2^j$: choose a target among the old divisors or none. Under the restriction in (11), $j\le 2^{.52}\log p$. Since $2^{.52}\log2<1$, the same geometric-window union bound as in [E, (4)–(5)][E] applies. It uses only that no **target** has yet appeared, not that there have been no other collisions.

Our event is squarefree, with $2^{H(s)}$ the divisor count divided by the current log cutoff. Through $x_l$ this ratio is at most $2/(CA)$ after each new selection by the prefix bound, and starts at $2^{-d}$. Through the spreading and grid labels, in whatever numerical order, it is at most $1/(\Lambda A)$ until the first grid prime, and thereafter at most $2/A$ before the final triple: use the largest grid index i so far and at most $J+i$ new labels. In the final triple it is at most $8/2.7998<2^{1.52}$. These inequalities cover all times through $s_l=\log_2\log y_l-N$.

Now require no new selection in two more time units, and then at most j selections through each integer time $j=1,\ldots,\lceil u\rceil$ from that new origin. This keeps $H\le1.52$ through $s_l+u$: the extra unit between observations is absorbed by the preceding empty interval. For each fixed u the conditional probability of these fresh tests has liminf $\gg u^{-1/2}$ by the fresh Poisson comparison and the zero-barrier estimate in [E, §6][E], uniformly in l. The event through $y_l$ is measurable there on each disjoint choice of l. Thus (11) shows, after a loss $o(1)$, that $L_P\le s_l$ while $L_{P'}>s_l+u$. The mixed-infinity estimate quoted in §1 lets us demand $L_{P'}<\infty$, proving (1). $\square$

[C]: the-critical-prime-count-for-divisor-sums.md
[L]: the-last-logarithm-for-one-divisor.md
[T]: the-three-scales-of-a-critical-integer.md
[E]: the-error-of-the-prime-count-clock.md
[U]: the-two-primitive-sequences-meet-at-full-order.md
[B]: binary-cores-for-a-one-divisor-identity.md
