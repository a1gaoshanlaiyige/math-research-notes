# Odd squarefree minimal witnesses on every scale, in every reduced class
## Dense value sets in a seed with no one-divisor identity

> **导读**　把第二原始列的下界从一批指定尺度推进到每个充分大的 X，且可同时要求奇无方、落在给定的既约剩余类、约数和与自身的比值任意接近 1。关键是不必让种子中的所有子集和都不同：先挑一个靠同余保证没有单项表示、不同和值又足够多的种子，再以和值为数字。最后可能失去种子因子，故区间是固定 (cX,X]，不主张任意短窗。本文为研究稿，未经同行评议。

### 1. The counting result

An integer is represented if one of its positive divisors is a sum of distinct other positive divisors. Denote the represented integers with **no represented proper divisor** by $\mathcal V$; these are the second primitive sequence of [Benkoski–Erdős, p. 620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). Write $\mathcal V_o$ for the odd squarefree members. There is no requirement that the represented divisor be the integer itself.

For natural logarithms put

```math
\delta=\log 2,\qquad\alpha=(1+\log\delta)/\delta,\qquad
 H(X)=\frac{(\log X)^\alpha}{(\log\log X)^{3/2}},\qquad
                              D(X)=H(X)/\log X .
```

**Theorem.** Fix a positive integer $Q$, a reduced class $a\bmod Q$, and $\epsilon>0$. There is $c=c(Q,\epsilon)>0$ such that for **every** sufficiently large X

```math
\#\{m\in\mathcal V_o:\ cX<m\le X,\ m\equiv a\bmod Q,\
                             \sigma(m)<(1+\epsilon)m\}
                       \asymp_{Q,\epsilon} X D(X).                 \tag{1}
```

One may impose simultaneously that

* $\omega(m)=\log_2\log X+O_{Q,\epsilon}(1)$, with $\omega$ counting the distinct prime factors;
* exactly four prime factors exceed $m^{.2}$, all in $(m^{.23},m^{.24})$.

Here $\sigma$ sums the positive divisors. The divisor-sum condition implies avoidance of **any prescribed finite set of primes** on making $\epsilon$ small enough. Partial summation gives reciprocal sum $\asymp_{Q,\epsilon} H(X)$ up to X with the class, divisor-sum and size-of-factors constraints (and the count condition with X replaced by m). The upper bounds need only the unrestricted result [U, (1)]. We make no priority claim.

The earlier [four-prime construction][Q] varies a power of two in order to fit all X. The [odd squarefree construction][O] avoids it but its pointwise bound is restricted to a range of the fractional part of $\log_2\log X$. Here we separate two roles of the initial product:

1. to prevent a one-divisor identity;
2. to supply a set of distinct digit **values**, with logarithmic size almost the logarithm of the product.

There can be very many arbitrary subset collisions in this initial product. We use them rather than trying to force its divisor count, a power of two, to parametrize a continuous scale. At the end we can lose some of its prime factors. This is why (1) has a fixed lower cutoff c, not a promised interval $(X/2,X]$.

### 2. The seed

Write $\mathcal S(n)$ for the set of distinct subset sums of divisors, including zero. We prove the following more general observation.

**Seed lemma.** Given any fixed $0<\xi<1/10$ and Q, take a sufficiently large integer s. For any Y with

```math
2^{\xi s/8}\le\log Y\le 3\cdot 2^{\xi s/8}
```

there is a product d of s different primes in $[Y,2Y]$, all $1\bmod Q2^s$, such that d is not represented and

```math
\log|\mathcal S(d)|\ge (1-\xi)\log\sigma(d),\qquad
       \log\sigma(d)=s\log Y+O(s).                                  \tag{2}
```

Every divisor of d is one modulo $2^s$, and there are $2^s$ divisors. A putative right side would have between 2 and $2^s-1$ terms. So the first assertion holds for any choice of these primes.

By [Siegel–Walfisz in Thorner–Zaman, §1.2 p. 3](https://arxiv.org/pdf/2108.10878#page=3) the number of primes available at each step, even excluding those already used, is at least $H_0=Y^{1-o(1)}$, uniformly in the specified range: $Q2^s\le(\log Y)^{10/\xi}$ for s large. No effectiveness of the cutoff s is needed.

Suppose A is the current set of sums, of size m. Then $A\subset [0,(2Y+1)^s]$, and the next set for a new prime p is $A+pA$. If H primes are available, let $E_p$ count quadruples in A satisfying
$x+p y=x'+p y'$. Then

```math
\sum_p E_p\le Hm^2+2s m^3 .
```

Indeed the case $x=x'$ gives $m^2$ per prime. For each $x\ne x'$, the difference has at most $2s$ prime factors at least Y; after choosing p and y, the value $y'$ is determined. Thus Cauchy–Schwarz allows one to choose a prime with

```math
|A+pA|\ \ge\ \frac{m^2}{1+m/T},
                  \qquad T=H_0/(2s)=Y^{1-o(1)}.                     \tag{3}
```

Start with $A=\{0,1\}$. While $m\le T$, the next size is at least $m^2/2$. After the first step it is 4, so the log of $m/2$ at least doubles at each subsequent step before crossing. This costs at most
$\log_2\log T+O(1)\le \xi s/8+O(1)$ steps. From then on the multiplicative gain is at least $T/2$ each step. Hence $\log|\mathcal S(d)|\ge(1-\xi)s\log(2Y+1)$ for s sufficiently large, proving (2).

**Copies inside a fixed seed.** Fix $\xi=10^{-6}$. Starting with d adjoin a fixed number h of additional primes, each chosen in

```math
(1.1\sigma(n),\,2\sigma(n)),\qquad
                              p\equiv1\bmod Q
```

for the current n, by the same prime number theorem. Write F for the enlarged seed, $s_*=\log\sigma(d)$, $R=\log(2\sigma(F)+1)$. At each step the sum set is a disjoint union of translates because $p>\sigma(n)$. The expansion in the original d-digits is unique: a sum on F is specified by an independent digit from $\mathcal S(d)$ on each index $g\mid F/d$, with value multiplied by g. It follows also that F is not represented; in an identity all digits except the target's own index would vanish, leaving an identity on d. We have

```math
R=2^h(s_*+O(1)),\quad
 \Gamma=\log|\mathcal S(F)|/R>.99999,\qquad \sigma(F)/F=1+o(1)      \tag{4}
```

as s tends to infinity. Indeed each log divisor sum is twice the last plus $O(1)$. Fix a representative subset of d's divisors for each value; the choices for 0 and for any single divisor are forced. In what follows a random digit means a **uniform value** with this representative, not an unbiased bit vector.

### 3. Products outside the seed

A product $b=Fv$ with v squarefree and coprime to F will be called admissible here if the sums

```math
\sum_{j\mid v} j a_j,\qquad a_j\in\mathcal S(F) \tag{5}
```

are all distinct as **value vectors** vary. This implies b is not represented, by the same digit argument as for F. In contrast, it does not say that b is dissociated. The same condition holds on passing to any subproduct outside F.

With a fixed sufficiently large L and $k\to\infty$ write

```math
z=2^k,\quad M=2^L,\quad U=R z,\quad W=MU,\qquad \eta=10^{-7}.
```

We use the prime construction of [B, §§2–4] and [O, §3] with the following details about replacing binary digits. It supplies distinct admissible b with all outside primes odd and larger than Q, such that

```math
\begin{split}
     &\omega(v)=k+L,\qquad W\le\log b\le(1+4\eta)W,\qquad
                       \sigma(b)/b<1+\min(\epsilon/2,.1),\\
     &\sum_b1/b\gg H(\exp W).
 \end{split}                                                       \tag{6}
```

All constants may depend on the finite choices of seeds used below.

For clarity, take the k initial prime positions with bin log ranges $(CR2^{i-1},CR2^i]$ and sample with weights $1/p$ in each bin. Use the occupancy weights $1/\prod a_i!$, total k, $\sum_{i\le j}a_i\le j$, as in [B]. Call their product u. Take C sufficiently large and $D=C_0 C$ as there. The occupancy and near-pair estimates [B, (4)–(5)] concern only these k positions, including $\log u\le DU$, and hold outside a set of probability at most .02 with the stated constants. In applying (5) of [B] here only its **two pair bounds** are needed.

There is a short direct check of (5) of this paper. Expose the labels in bin order. Before any position in bin i there are at most $i-1$ preceding positions. A first failure of injectivity at p would force p to divide a nonzero difference of preceding values. Indeed split the two expansions according to whether p occurs; if the difference without p vanished then so would the difference with p removed from the other group, contradicting earlier injectivity. The number of possible differences is at most $\exp(R2^{i-1})$, since the possible differences in one digit lie between $-\sigma(F)$ and $\sigma(F)$. Each has at most $O(i+1)$ distinct prime factors with log exceeding $CR2^{i-1}$ by size. The point mass of p in the bin is $O(1/p)$. Sum the resulting

```math
O\big(i(i+1)\exp(-(C-1)R2^{i-1})\big)
```

over i, also allowing repeated primes at this cost. The loss is arbitrarily small.

Independently choose a mesh B uniformly in $[(1+\eta)U,(1+2\eta)U]$ and, given B, take L independent primes $\pi_i$ with log ranges
$[2^{i-1}B,2^{i-1}B+\eta U/L]$ and weights $(\log p)/p$. Put $v=u\prod_i\pi_i$. At step i the same difference count is now at most $\exp(U2^{i-1})$; the log of each new prime exceeds $(1+\eta)U2^{i-1}$, and each has probability $O_L(1/p)$. The number of possible such prime factors of each difference is $O_{C,L}(1)$. Thus the additional losses including repeats are $o(1)$.

The size and reciprocal bounds in (6) now follow from [B, §3] for any further tests leaving fixed positive probability. In fact $D/M<\eta/100$ suffices for the size estimate. The occupancy normalizer $(k+1)^{k-1}/k!$ and bin masses $\delta+O((CR2^i)^{-1})$ give each successful u probability $O(k^{3/2}/((e\delta)^k u))$; the tail labels cost $O_L(\prod 1/\pi_i)$ and admit boundedly many designations. The fixed seed is absorbed by the constant. The outside primes' reciprocal sum can be made arbitrarily small by taking R large since $a_i\le i$; use (4) for the seed.

For a real cutoff x between zero and $\log b$, the number of **complete** F-groups satisfies

```math
R\,\#\{j\mid v:\ jF\le e^x\}\ge
                    x/(1+2\eta)-(D+3)U .                           \tag{7}
```

Indeed a subset of the tail primes of binary index i costs at most $i(1+2\eta)U+\eta U$ in log, and all its $2^k$ initial groups fit once we allow another $DU+R$. This is the value version of [B, (7)].

### 4. Real and modular laws

The coefficients we need will be sums of independent uniform **d-digits** on specified indices of $b/d$; each digit is multiplied by its index. Equivalently, for whole F-groups we can take independent uniform $\mathcal S(F)$ values by §2. Any such choices realize actual subsets by the fixed representatives. We need a full sum $U_*$ using all indices, and for each of $\gg\log b$ distinct scales $T\mid b$, separated by ratios at least two with $T\ge b^{.9999}$, a sum $U_T$ avoiding T and bounded by $.01T$. They have the following properties.

```math
\begin{array}{ll}
 \text{every atom} &\le b^{-.999};\\
 \text{maximal residue mass modulo }m &\ll m^{-.90}\quad(2\le m\le b^{.05});\\
 \Pr(U_T\in I),\quad |I|=C'Te^{-w}
               &\ll_{C'}e^{-.38w}\quad(0\le w\le .4\log b).
\end{array}                                                        \tag{8}
```

The residue bound comes from common full groups of total possible weight $O(b^{.2})$, even conditional on all digits outside those groups.

**Residues.** Take as common the groups $jF\le b^{.1}$, which have the stated weight bound by summing all integers up to this value. If $\log m\ge K_1 U$, $K_1=10^4(D+3)$, take the groups through $m^{.96}$. Their possible total is at most $\tau(b)m^{.96}<m$, since $\tau(b)=2^{s+h+k+L}=O_F(\log b)$. Their total log cardinality is $\ge .90\log m$ by (4), (7); apply (5) and condition on the other digits.

Below this threshold use the group selection of [B, §4]. We give the changes to the modular test to make clear that it uses no uniqueness of subset representations inside d. Put
$j_0=\lfloor\log_2(\log m/R)\rfloor$, ignoring $j_0<J_0$ by the fixed constant, and
$n_m=\lceil .91\log m/R\rceil$. As in [B, (8)] choose low positions with product $B_0\le m^{.001}$ and 40 disjoint high groups, each with primes above $m^2$, disjoint also from the low positions. Together with the low positions each gives at least $n_m$ outside indices with $jF\le b^{.1}$: indeed $n_m\le2^{j_0+1}$, and [B] uses at least $j_0+1$ positions in the middle range. At the top it uses at least $k+\lceil\log_2 K_1\rceil+1$ positions, through tail index at most $L-6$. These size bounds use only $F\le e^R$, the occupancies and the core log ranges.

A nonzero pattern of integer digit differences on $n_m$ indices gives a multiaffine polynomial in those high labels with coefficients bounded by $\sigma(F)B_0^2\le m^{.005}$. At least one coefficient is nonzero by (5) for the low positions, which can be required when bounding exceptions on retained products. The number of patterns is at most $\exp(Rn_m)\le m^{.92}$. For each pattern the conditional probability of zero modulo m is at most $m^{-.98}$ by [B, (9)], using just the high label laws, the coefficient bound and the same number of positions. The failure bound across all groups is therefore $m^{-2.4}$ using independence given occupancies, low labels and mesh, **before** testing the high labels for admissibility or any other condition. Its sum is less than $10^{-4}$ for $J_0$ large. One successful group gives (8) since $.91\Gamma>.90$.

**A chain.** Apply [O, §4] with the small seed $D_{i_*}$ there replaced by d, the larger seed by F, and the starts at the divisors of $F/d$. In detail the consecutive starts have log gaps in
$[s_*+\log 1.1,s_*+2]$ by the quotient $p d/n$ upon resetting all earlier optional primes, as $\sigma(n)/n$ is increasing along the chain and below 2. The last start has log $R-s_*+O(1)$. Take h large so $R/s_*$ is sufficiently large. For fixed J with $N=2^J$ as in [O], take $N/M<10^{-6}$. Intervals of length R over the first N tail indices and initial divisors of u have the very same overlap bound [B, (10)] used there, since the two near-pair counts, mesh and quantile construction are unchanged. In particular with probability at least $1-2.05/2.10$ conditional on successful initial positions, they cover length at least $NU/2.10$. This leaves positive probability after the preceding losses.

The start selection, artificial period $NB+\eta U$ and translation argument of [O, (7)–(8)] therefore give the required scales in the last period. These estimates concern starts only. In particular for large fixed $w_0$ and $w_0\le w\le .4\log b$ there are at least $.43w/s_*$ earlier starts y with $\log T-w\le y\le\log T-s_*-10$. At a start y the available sum has one uniform d-digit times $\exp y$.

Use for $U_T$ the union of the d-digit copies at starts $y\le\log T-s_*-10$ and all F-groups with $jF\le T/(1000\tau(b))$. The total weight is at most $(2e^{-10}+.001)T$; this excludes T itself. All common groups are included. By (7) the latter cutoff supplies log cardinality at least

```math
\Gamma\left(\frac{\log T-O(\log\log b)}{1+2\eta}
                                      -(D+3)U\right)>.999\log b .
```

This and (5) give the atom bound, also for $U_*$. For the interval bound condition on all except the indicated $.43w/s_*$ or more copies. Different digit values differ by at least one, while all earlier starts contribute at most

```math
e^y\,\frac{e^{s_*}}{1.1e^{s_*}-1}<.92e^y
```

at a last different start y. The separated sums at spacing $.08T e^{-w}$ each have probability at most $\exp(-.43 w\log|\mathcal S(d)|/s_*)$. Use (2); bounded w costs just a constant. This proves (8).

The parameter order is consistent: choose occupancy constants and C, the position constants $J_0,J_1,J$ in [B] and [O], then L, h and s sufficiently large, before taking $k\to\infty$.

### 5. Fitting every scale and imposing congruences

Fix sufficiently large s and make a **finite** list of seeds by taking

```math
\log Y=(1+i/2000)\,2^{\xi s/8},\qquad 0\le i\le2000 .
```

By (2), (4), their R values differ from $2^h s\log Y$ by a relative $O(2^{-\xi s/8})$, uniformly. For every sufficiently large X choose a seed and an integer k with

```math
16.42\le \log X/W\le16.46.                  \tag{9}
```

Indeed divide $(\log X)/16.44$ by $2^{h+L}s2^{\xi s/8}$ and a further $2^k$ to land in $[1,2)$, and round down to the displayed grid. Its relative error at most $1/2000$, plus the seed error, suffices. All estimates apply uniformly to this list as $k\to\infty$.

Take a b in (6). Fix a first scale $T_1$ and vary $T_2,T_3,T_4$ independently over the supplied scales. Put

```math
P=(X T_1T_2T_3T_4/(4b))^{1/4},\qquad
 Y_1=3P/T_1,\quad Y_i=P/T_i\ (i>1),\quad V=\prod_iY_i=3X/(4b).
```

Seek primes $q_1\in Y_1[.9,1.1]$, $q_i\in Y_i[1,1.01]$ for $i>1$. By (6), (9) as in [Q, (4)] we have

```math
b^{3.84}<Y_i<b^{3.88},\quad b^{4.83}<P<b^{4.89},\qquad
                   .67X<b\prod_i q_i<.86X.                         \tag{10}
```

The ordered boxes are disjoint since $q_i/q_1$ recovers $T_i/T_1$ within a multiplicative range of ratio less than two.

For independent choices

```math
x_0=U_*,\qquad x_1=T_1-U_{T_1},\qquad x_i=T_i+U_{T_i}\quad(i>1),
```

let $Z(q)$ be the probability of

```math
x_0-x_1q_1+\sum_{i=2}^4 x_i q_i=0.
```

For distinct primes this gives a representation of $T_1q_1$, because the five columns are disjoint as sets of divisors and the optional digits exclude each fixed $T_i$. For any prescribed reduced residues $c_i\bmod Q$ the needed estimates are

```math
\sum_{\substack{q\ {\rm prime}\\q_i\equiv c_i\bmod Q}}Z(q)
                        \gg_Q \frac{V}{P(\log b)^4},
        \qquad
        \sum_{q\ {\rm prime}}Z(q)^2\ll\frac{V}{P^2(\log b)^4}.        \tag{11}
```

**Second moment.** This is [Q, §§4–5] without the congruence restriction. Its hypotheses are (10), (8), the independence of the five entries and their size and centering, not that the b-divisors themselves are dissociated. More explicitly [Q, (6)] follows by counting $O(1+b/m)$ integer representatives above modulus $b^{.05}$ and using (8) below. For the joint bound [Q, (12)] varying all low groups together changes each coefficient by $O(b^{.2})=o(b^{-.4}\min_i T_i)$, so the same angle enlargement is valid. The lattice, atom and affine sieve estimates [Q, (13)–(16)] use exactly these hypotheses. For dependent rows the five-atom saving is $b^{-4.995}$ against $P<b^{4.89}$. Thus the stated upper bound holds.

**First moment.** We give the progression adjustment to [Q, §3]. Write $e(u)=\exp(2\pi i u)$. In that proof a normalized prime sum $S_i(\theta)$ with weight $\log q_i$, divided by $Y_i$, is now replaced by

```math
Q^{-1}\sum_{\ell\bmod Q}e(-\ell c_i/Q)
                                      S_i(\theta+\ell/Q).
```

For the arc of denominator j and $\theta=a'/j+w/P$, $(a',j)=1$, $j(1+|w|)\le b^{1.2}$, the unshifted center for column i has reduced denominator $j_i=j/(j,x_i)$, with the appropriate sign. Its shifted center has reduced denominator between $j_i/Q$ and $Q j_i$: cancel the shift in either direction to see this. Thus [Q, (10)] and its narrow-arc analogue still hold with constants depending on Q. Indeed the squared-denominator error there is $O_Q(b^{2.4}/Y_i)=o(1)$, and the oscillating real displacement is unchanged. Off the arcs, Dirichlet approximation to a shifted frequency with parameter $\lfloor Y_i b^{-.1}\rfloor$ cannot have denominator below $b^{.1}$, since removing the shift then dividing by the column gives $j(1+|w|)\ll_Q b^{1.1}$. Hence the [Vaughan estimate W, (5)][W] and the identical squared integral argument of [Q, (9)] control the complement.

On the arcs the absolute integrand summed over reduced numerators is therefore bounded as in [Q] by
$O_Q((\log b)^{20} j^{-1.36}(1+|w|)^{-2})$, using (8). For $j,|w|\le(\log b)^{200}$ the same [Siegel–Walfisz theorem](https://arxiv.org/pdf/2108.10878#page=3) applies at the shifted denominators. The main terms have summable majorant $O_Q(j^{-1.36}(1+|w|)^{-4})$ and the total integrated error is $o(1/P)$.

For each fixed $j>1$ the intercept transform tends to zero at each fixed w. The law of a full F-group includes 0 and 1 with positive probabilities as digit values before multiplying by its index. There are at least $2^{k-O_j(1)}$ independent groups with index coprime to j, each giving a factor with modulus bounded away from one at $a'/j$; here the seed is fixed. The perturbation $w/P$ costs $O(b|w|/P)$. Thus these denominators drop out by dominated convergence. At $j=1$ each progression contributes $1/\varphi(Q)$ times the interval transform by equidistribution in the fixed reduced class. The real integral has the same positive lower bound as in [Q] apart from this fourth power: for the last three normalized coordinates between 1 and 1.01, the first one forced by the homogeneous real equation is strictly in $(.9,1.1)$. Removing the log weights proves (11).

### 6. Minimality and the class after division

Choose $c_1\equiv ab^{-1}\pmod Q$, $c_i\equiv1$ otherwise. By Cauchy–Schwarz and (11) there are $\gg_Q V/(\log b)^4$ ordered prime tuples with a representation in each box. Repeated primes cost $O(V/b^{3.84})$. We exclude **every** tuple for which deleting one prime outside F from
$N=bq_1q_2q_3q_4$ leaves a represented integer.

Here the upper bound on the number of **different** sums matters as much as the lower bound. For the whole b it is at most

```math
|\mathcal S(F)|^{2^{k+L}}\le e^W\le b ;
```

after deleting any prime of $b/F$ it is at most $e^{W/2}\le b^{1/2}$. These are bounds on the actual unrestricted sums, not only those used in (8). The remaining core has no target by (5).

To verify the deletion estimate, use [Q, §6] after grouping terms by large-prime part. Remove any common large primes and ignore those absent from the identity. With l active large primes and J the target's index set, the result is

```math
-A'q_J+\sum_{S\ne J}B_S q_S=0,\qquad
          q_S=\prod_{i\in S}q_i,\quad A'>0,\ B_S\ge0 .
```

At least one $B_S$ is positive and all coefficients are $\le3b$. The only alternative would give a target on the remaining core. The size gaps in (10) give $1\le|J|<l$ and $B_S=0$ when $|S|>|J|$. Write $u=1$ after deleting a large prime and $u=1/2$ after deleting a prime of $b/F$, so $l\le3$ or $l\le4$, respectively. Each $B_S$ has at most $b^u$ values and $A'$ has at most $\tau(b)b^u$.

For a singleton J the target prime divides a positive sum from the constant and the other singleton columns, at most $b^{lu}\le b^3$ choices after fixing all other primes, each with boundedly many eligible prime factors. For $|J|\ge2$ fix two target prime positions. At most
$\tau(b)b^{(2^l-1)u}\le \tau(b)b^{7.5}$ coefficient patterns arise because the full index set cannot occur. Once the other entries are fixed, [Q, (18)] leaves $b^{o(1)}$ possibilities for the pair: the product of two integral linear factors is a nonzero integer of size $b^{O(1)}$. Nonvanishing follows from the negative target coefficient, nonnegative remaining coefficients and the removal of common primes, as in that calculation. Counting all unrestricted entries even if removed or inactive, the cost relative to V is thus

```math
O\left(b^{3-3.83+o(1)}
                              +b^{7.5-2\cdot3.83+o(1)}\right),
```

including the $O_F(\log b)$ bound on $\tau(b)$ and the deletion choices. This is negligible even with the fixed congruences.

Choose a represented divisor m of any surviving N minimal under divisibility. Since representation persists under taking multiples, no outside prime can be absent. Thus $N/m\mid F$. All primes of F are $1\bmod Q$, so $m\equiv N\equiv a\bmod Q$, and $m>.67X/F$. The seed list is finite; a common c works. Oddness and squarefreeness hold already on N. The divisor-sum ratio is $<1+\epsilon$ by (6) and the size of the four added primes. Those primes remain identifiable as the four above $m^{.2}$, of log ratios between .23 and .24 by (9)–(10); the fixed factor lost changes the log of m by only $O(1)$. The distinct prime count is $k+O(1)=\log_2\log X+O(1)$.

For fixed X each m gives at most $\tau(F)$ possibilities for N, each giving b, an ordering up to $4!$, and at most one scale triple for that ordering. Summing over $\gg(\log b)^3$ boxes per core and using (6) yields

```math
\gg\sum_b\frac{X}{b\log b}\gg X D(X).
```

This proves (1).

[B]: binary-cores-for-a-one-divisor-identity.md
[O]: odd-squarefree-cores.md
[Q]: four-primes-and-pointwise-counting-for-one-divisor.md
[W]: a-narrow-window-for-a-single-divisor.md
[U, (1)]: the-last-logarithm-for-one-divisor.md
