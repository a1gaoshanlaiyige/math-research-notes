# The two primitive divisor sequences meet at full order
## Three large primes, coverage by subset translates, and deletion of every signed relation

> **导读**　两列原始整数不仅各自的倒数和发散，它们的交集即使只取奇无方整数也达到完整数量级。所取整数的每个真约数，所有约数子集和都不同；但整数本身有正比例的约数各有至少 $m^{0.0004}$ 个表示。关键是把四枚大素数减为三枚，用随机平移覆盖与中段行列式约数计数补上损失。这给出全部尺度的倒数和及两种首次失败重合的概率界，逐点计数下界则限于一批正下对数密度尺度。本文为研究稿，未经同行评议。

### 1. The intersection

Say an integer is **clean** when all subset sums of its positive divisors are distinct. Call a divisor a **target** when it equals a sum of distinct other divisors. Use $\mathcal U$ for integers that are not clean but have every proper divisor clean, and $\mathcal V$ for integers with a target but none on any proper divisor. These are the two primitive sequences on [p. 620 of Benkoski and Erdős](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). Their intersection consists exactly of integers with a target for which every proper divisor is clean. In particular, showing that no proper divisor has a target would not suffice.

The two sequences have far more than a few terms in common. We work with the stronger subfamily below. Write $\tau,\sigma,P^+$ for the number, sum of divisors and largest prime factor respectively, and set

```math
\delta=\log 2,\quad \alpha=(1+\log\delta)/\delta,\quad
 H(X)=(\log X)^\alpha(\log\log X)^{-3/2},\qquad D(X)=H(X)/\log X.
```

For an absolute constant $c>0$, let $\mathcal I$ consist of the odd squarefree $m\in\mathcal U\cap\mathcal V$ having the following properties:

* Exactly three primes dividing m exceed $m^{.2}$, all in $(m^{.28},m^{.30})$.
* At least $c\tau(m)$ distinct divisors in $(m^{.41},m^{.42})$ are targets. Each has at least $m^{.0004}$ different representations, counted as subsets.

**Theorem.** One can choose $c>0$ so that, for all sufficiently large X and y,

```math
\begin{split}
 \sum_{\substack{m\in\mathcal I,\ m\le X\\P^+(m)>X^{.1}}}\frac1m
    &\asymp H(X),&
 \sum_{\substack{m\in\mathcal I\\y<P^+(m)\le y^2}}\frac1m
    &\asymp H(y).
 \end{split}                                                        \tag{1}
```

In fact, for a fixed $.823<A<.8341$, for all sufficiently large integers j, $t=2^j$, and every X in

```math
A+3\cdot1.927\le(\log X)/t\le A+3\cdot1.929 ,
```

one has

```math
\#\{m\in\mathcal I:\ .59X<m<.76X,\ \tau(m)=8t\}
                            \asymp X D(X).                         \tag{2}
```

This pointwise result is on scales of positive lower logarithmic density, not asserted at every X.

Let $n_{\le z}$ be the factor of n supported on primes at most z, with their full exponents. The first primes at which $n_{\le z}$ ceases to be clean and acquires a target, respectively, may differ. Nevertheless

```math
\Pr\{n_{\le y^2}\in\mathcal I,\
                 \#\{p\mid n:y<p\le y^2\}=3\}\asymp D(y)         \tag{3}
```

both in natural density and relative density among odd squarefree integers. On this event both first primes are the **same**, in $(y,y^2]$. All upper bounds here follow from [Parking, (2)][P], just using membership in $\mathcal U$. We make no claim of priority. This concerns a divisor as target, not necessarily the integer itself; the examples below are deficient.

The earlier [four-prime proof][O] has room to rule out targets on proper divisors, but not arbitrary signed relations. Reducing to three primes changes both sides of that calculation. For a core b with $t$ divisors and log size about $At$, let the three primes have log size about $\lambda t$. Four subset sums can hit a single linear constraint while $A+\lambda<4\log 2$. Deleting a core prime leaves at most seven relevant monomials with at most $3^{t/2}$ coefficient choices each. Nonlinear relations determine two primes up to a divisor bound. The inequalities

```math
\tfrac72\log 3<2\lambda,\qquad A+\lambda<4\log 2
```

are compatible, just barely. But three variable columns leave only two real comparisons and a one-dimensional lattice after two equations. Sections 2–6 give new estimates for that regime. Section 7 carries out the simultaneous deletion.

### 2. A core with interval exponent above one half

We use the initial prime bins and modular tests of [Binary cores][B] and [Odd squarefree cores][O]. Details of the changes follow. Fix $\eta=10^{-7}$. Our core conclusion, for $t=2^j$ and all large j, is a family of distinct clean odd squarefree integers b such that

```math
\tau(b)=t,\quad At\le\log b\le(1+4\eta)At,\quad
  \sigma(b)<1.8b,\qquad \sum_b1/b\gg H(e^t).                       \tag{4}
```

There are $\gg\log b$ scales T, divisors of b in $[b^{.9999},b]$ separated by ratios at least two. Let $U_*$ be the random subset sum on b with independent fair bits. Each scale admits a law $U_T$ of the same kind using a specified set of divisors of sum at most $.01T$, including all up to $b^{.96}$ but not T itself. With
$\gamma=\delta/A,\ \beta=\gamma-.001>.829$, the following bounds hold:

```math
\begin{array}{ll}
 \text{each atom of either law}&\le b^{-\beta},\\
 \text{each residue probability modulo }d,\quad 2\le d\le b^{.97}
       &\ll d^{-.76},\\
 \Pr(U_T\in I),\quad |I|\le C'Te^{-v},\quad 0\le v\le .97\log b
       &\ll_{C'} e^{-.505v}.
 \end{array}                                                       \tag{5}
```

The residue assertion holds even given the bits above
$\max(b^{.02},d^{.98})$.

**Seed.** Start with $D_5=3\cdot5\cdot29\cdot727\cdot524171$ from [O, §2], with $S_i=\sigma(D_i)$, $S_5=274749995520$. Put $D_6=275299495519D_5$. Both of the last large primes in these products can be checked by trial division. Thereafter adjoin one prime in $(1.001S_i,2.004S_i)$ to obtain $D_{i+1}$, by [Bertrand's postulate](https://math.stanford.edu/~ksound/Math155W10/Bertrand.pdf) applied at $\lceil1.001S_i\rceil$. As in [O] each addition exceeds the preceding divisor sum and preserves cleanliness, and $S_i/D_i<1.7$. With a sufficiently large fixed a let

```math
r=2^a,\qquad R=\log(2S_a+1),\qquad A=R/r .
```

The stated bounds on A follow from

```math
.823<\frac{\log S_5}{32},\qquad
 \frac{\log S_6+\log 2.005}{64}<.8340,\qquad S_{i+1}<2.005 S_i^2.
```

**Prime labels.** We use k initial positions, J spreading positions, then L grid positions, where $j=a+k+J+L$. Set

```math
z=2^k,\quad U=Rz,\quad K=2^J,\quad W=KU,\quad M=2^L,
             \qquad MW=At .
```

Use the k initial positions of [B, §2] with block length R: the bin i has $CR2^{i-1}<\log p\le CR2^i$. Occupancies $a_i$ have weights $1/\prod a_i!$, total k and prefix sums at most the prefix lengths. Conditionally draw independent primes of weights $1/p$ within each bin; call their product u. Take $C_0,C$ as there, $D_0=C_0 C$. Require

```math
\begin{gathered}
  0\le i-\sum_{j'\le i}a_{j'}\le C_0(1+\min(i,k-i))^{2/3},
       \quad \sum_i a_i2^{-i}\le C_0,\quad \log u\le D_0 U,\\
  \#\{d\ne d':d,d'\mid u,\ |\log(d/d')|\le 2R\}\le10^{-4}z ,
 \end{gathered}                                                     \tag{6}
```

and that $D_a u$ be squarefree and clean. These requirements cost probability at most .03 after increasing C: the proof of [B, (4)–(5)] bounds the expected near-pair count by $O(z/C)$, and [O, §3] applies to this seed as $A>.82$. Alternatively, at the first failure of cleanliness a new prime in bin i must divide a nonzero signed value on the previous product. There are at most $\exp(R2^{i-1})$ such values by grouping each seed copy into an integer in $[-S_a,S_a]$. Each has $O(i+1)$ prime divisors in the bin by size. The pointwise sampling bound $O(1/p)$ and at most i draws give a summable loss tending to zero with C; repeats are excluded at the same cost.

Choose J with $K>100(D_0+1)$, sufficiently large below, then a large constant $\Lambda$. At the J spreading positions take independent primes whose logs are in $[\Lambda W,2\Lambda W]$. With $B=(1+\eta)W$, take independent grid primes $\pi_i$ whose logs lie in

```math
[2^{i-1}B,2^{i-1}B+\eta W/L],\qquad 1\le i\le L .
```

At both types of positions use weights $(\log p)/p$, independently of u. Their point probabilities are $O_{J,L,\Lambda}(1/p)$, and by [B, (6)] their logs admit independent couplings with the continuous uniform variables on the same intervals up to an absolute $O(1)$ error. This uses $\sum_{p\le x}(\log p)/p=\log x+O(1)$.

Take L large enough that $(2\Lambda J+D_0+10)/M<\eta/100$, with further fixed requirements below. Let b be $D_a u$ times the J and L new labels. Repeated labels and failures of cleanliness cost $o(1)$ additional probability: at spreading step i the signed-value count is at most $\exp(2^{i-1}U)$ versus prime log at least $\Lambda W$; at grid step i it is at most $\exp(2^{i-1}W)$ versus prime log at least $2^{i-1}B$. Each nonzero value admits only boundedly many primes in the respective range. The size and divisor-sum bounds of (4) now follow by addition of logs, and the convergence of $\sum_i i\exp(-CR2^{i-1})$ with arbitrarily small sum for R large.

As in [B, §3], any further tests retaining fixed positive probability yield (4). The initial occupancy normalizer $(k+1)^{k-1}/k!$, bin masses $\delta+O((CR2^i)^{-1})$ and (6) give probability $O(k^{3/2}/((e\delta)^k u))$ per successful u, after permutations. The remaining positions cost a constant times the reciprocal of their product and can be designated in boundedly many ways since they have log at least W. The fixed seed is absorbed in the constants.

**Residue tests.** Write $D_1=2\Lambda J+D_0+5$. Each grid index (in binary order) gives $r z K$ divisors before the optional grid product. Just as in [O, (5)], for $0\le x\le\log b$,

```math
\delta\#\{d'\mid b:\log d'\le x\}
          \ge\gamma\{x/(1+2\eta)-(D_1+2)W\}.                       \tag{7}
```

Indeed index i costs at most $iB+\eta W$ in log and all other factors at most $D_1W$. For $\log d\ge K_1W,\ K_1=10^5(D_1+2)$, use the bits through $d^{.98}$. Their total possible sum is less than d and (7) gives at least $.76\log d/\delta$ bits.

For $\log d<K_1 W$ we specify the slight adjustment to [O, §3]. Set $j_0=\lfloor\log_2(\log d/R)\rfloor$ and ignore $j_0<J_0$ by the implied constant. For each d select low positions with product $B_0\le d^{.001}$ and 100 mutually disjoint groups of high positions, also disjoint from the low positions, with primes above $d^2$. We use only the initial and grid positions, not the spreading ones.

* For $J_0\le j_0\le k-J_0$ take the same positions as in [O]: with $w=\lceil C_1(1+\min(j_0,k-j_0))^{2/3}\rceil$, take $j_0-2w$ low positions through bin $j_0-w$, and $3w$ high ones per group between $j_0+3$ and $j_0+1000w$. As in [B, (8)] use (6), first taking $C_1$ large, then $J_0$ sufficiently large.
* Above this range take the low positions through bin $k-J_1$, with $J_1$ large depending on $J_0$, and take $2J_1+J+\lceil\log_2K_1\rceil+1$ grid positions per group with $2^{i-1}>3K_1,\ i\le L-7$. These fixed requirements are met on increasing L. There are at least $k-2J_1$ low positions by (6).

In either range each group together with the low positions has at least $n_d=\lceil .94\log d/R\rceil$ outside-seed subset products. Use this many, each times all r divisors of $D_a$. They are below $b^{.02}$ by the size bound on the initial product and grid cutoff $L-7$. The signed test has at most $\exp(Rn_d)\le d^{.945}$ possible nontrivial patterns, taking $J_0$ large. Indeed each seed-digit difference lies in $[-S_a,S_a]$ and never vanishes for two distinct bit vectors. A nonzero pattern is a nonzero multiaffine polynomial in the high primes, since the low product times the seed is clean on every retained sample. Coefficient magnitudes are at most $S_a B_0^2\le d^{.005}$.

Conditional on occupancies and low labels, the probability that a fixed pattern vanishes modulo d is $\le d^{-.98}$ by [B, (9)]: each high prime gives mass $O(R2^{j_0+1000w}/l)$ per class modulo $l\mid d$ in the middle range, and $O_{L,J,J_0}((\log d)/l)$ at the top. The latter uses $W\ll_{J,J_0}\log d$. The bound follows by iterating the gcd expectation in [B] for the variables of a maximal nonzero monomial. The exponent loss is $O(j_0^{2/3}/(j_0+\log R))$ in the first range, and $o(1)$ in the second. These bounds are for the original independent draws, before conditioning on any test of the high positions. Thus all 100 groups failing costs at most $d^{-3.5}$; the sum can be made below $10^{-4}$. One successful group gives the residue bound since $.94\gamma>.76$. The proof uses bits only up to the indicated conditional cutoff, always below $b^{.96}$.

### 3. Coverage by subset translates

Here we need the real exponent in (5) to exceed one half. An overlap estimate using only a second moment, as in [O], would not give enough. We show that six terms of inclusion-exclusion suffice with the J spreading positions.

Choose a power of two $N_0=2^{L_0}$ with

```math
(10\Lambda J+D_0+100)/N_0<10^{-5},\qquad
                         N_0/M<10^{-6},
```

increasing L as needed. Use only the first $L_0$ grid positions for a short period; the logs of their subset products are $v_i\in[iB,iB+\eta W]$, $0\le i<N_0$. Fix these and u satisfying (6). The set

```math
E=\bigcup_{d'\mid u}[\log d',\log d'+R]
               \subset[0,D_0 U+R]
```

has length between $.9999 U$ and U by the near-pair bound. Let $Z=(Z_1,\ldots,Z_J)$ be the log vector of spreading primes. We claim that with probability at least .002 the union

```math
\bigcup_{\varnothing\ne S\subseteq[J],\ 0\le i<N_0}
                          (v_i+\mathbf1_S\cdot Z+E)                 \tag{8}
```

covers length at least $.625N_0 W$ inside $[2W,N_0B-2W]$.

Here is a verification with uniform errors. Fix x in
$[(2\Lambda J+4)W,N_0B-3W]$.
Say a nonempty subset S hits when
$\mathbf1_S\cdot Z\in x-\bigcup_i(v_i+E)$.
For any $\ell\le6$ linearly independent indicator rows, the joint hit probability can be made arbitrarily close, in relative error, to

```math
\left(\frac{|E|}{B}\right)^\ell.           \tag{9}
```

This uniform approximation is in the order: J fixed, $\Lambda$ sufficiently large, R sufficiently large and k tending to infinity. To prove it, couple Z to continuous independent uniforms, enlarging or shrinking each of the z component intervals used in E at both ends by $O(J)$ for upper and lower estimates. The change of length is $O(Jz)$, a relative $O(J/R)$. Choose $\ell$ columns making a nonsingular square matrix and fix the other continuous variables. The vector of row sums is uniform on a translate of the image of a cube of side $\Lambda W$ by this square matrix. Only finitely many such matrices occur for $\ell\le6$. In each dimension the sets $v_i+E$, even after enlargement, fit inside disjoint cells of length B starting at $iB-W/10$, one per cell. The bounds on x ensure that no missing cells at the ends enter the count. After reflection and translation the product cells inside the image therefore give exactly the claimed volume fraction (with the adjusted E). Boundary cells occupy a fraction $O(1/\Lambda)$, by the bounded inverse matrices. This can be made as small as desired even **relative** to $K^{-6}$, since J is fixed.

Among ordered lists of $\ell$ distinct nonempty rows of rank $h<\ell$, there are at most $O_\ell((2^h-1)^J)$ possibilities. Indeed choose h basis rows. They cannot display all $2^h$ columns: a real linear form taking only values 0 and 1 on the entire Boolean cube is zero or a coordinate, contradicting distinctness of an extra row. Given the basis, an extra row has at most $2^h$ choices by restriction to independent columns. Each such list has joint probability $O(K^{-h})$ by (9) on its basis rows. Hence the total contribution of dependent lists tends to zero as J grows. For the independent lists the $\ell$-th inclusion-exclusion sum can be made arbitrarily close to
$(K|E|/B)^\ell/\ell!$ by the stated choices.

Now $K|E|/B\in[.9999/(1+\eta),1]$, and the alternating sum through order six exceeds .631 on this interval. Bonferroni therefore gives hit probability at least .630. Integrating over the indicated x gives expected covered length at least $.629N_0W$ inside the claim's interval. Its length is at most $(1+\eta)N_0 W$, giving the asserted positive probability. This calculation conditions only on initial and grid choices, not on cleanliness or the modular tests involving the remaining labels. The previous losses for tests beyond (6) are at most $10^{-4}+o(1)$, leaving positive probability.

**From coverage to separated bits.** Choose $6<i_*<a$, with $i_*$ large, and a large enough afterwards. Put $s_*=\log S_{i_*}$. In every R-interval in (8), the divisors of $D_a/D_{i_*}$ give starts, measured from its left endpoint, ranging from 0 to $R-s_*+O(1)$ with gaps between $s_*+\log1.001$ and $s_*+2$. Indeed, resetting all earlier optional seed primes at the step adjoining p to $D_i$ gives ratio $p D_{i_*}/D_i$, and $S_i/D_i$ increases to at most 1.7. Each start y in log coordinates supports a full copy $e^y\{d:d\mid D_{i_*}\}$ with distinct subset sums at spacing at least $e^y$. The start itself is the log of a divisor.

As in [O, (7)], assign consecutive pieces of the covered set to a minimal subcover of the original intervals, then intersect with $[2W,N_0B-2W]$. There are $O(N_0W/R)$ pieces since alternate intervals have disjoint interiors in each component and the whole union is contained in an interval of length $O(N_0W)$. In each piece of length u' keep its assigned starts at distance at least $2s_*$ from its ends, at least $u'/(s_*+2)-10$ of them. This leaves at least $.623N_0W/s_*$ starts with the lower spacing above.

Extend the starts by an artificial period $N_0B+\eta W$ in both directions. The density is at least $.622/s_*$. By the backwards deletion in [O, (8)], there are $\gg N_0W/s_*$ starts x per period at which every interval $[x-v,x)$, $v_0\le v\le .97\log b$, contains at least $.619v/s_*$ starts. Indeed greedily remove the rightmost failure and all failures in one offending interval. The disjoint intervals cost at most $.619/s_*+1/v_0$ per unit length averaged over arbitrarily many periods. Take $v_0$ sufficiently large. In the true log coordinates replace the shift of period h by $v_{hN_0}$, the subset-product log on the remaining grid positions indexed by $hN_0$, for $0\le h<M/N_0$. These shifts lie between $hN_0B$ and $hN_0B+\eta W$. They only shorten cross-period distances; the end strips retain the lower spacing and order. Keep the good starts $x=\log T$ in the last period. They lie above $.9999\log b$ and need no negative-index periods.

For $U_T$ take the union of the copies starting at $y\le x-s_*-10$ and all divisors up to $T/(1000t)$. The total is at most $(2e^{-10}+.001)T$ by the spacing. The latter cutoff includes all divisors up to $b^{.96}$, and gives the atom bound by (7) and cleanliness. For $v_0\le v\le .97\log b$ there are at least $.617v/s_*$ of the above copies with $y\ge x-v$, increasing $v_0$ if needed. Condition on all other bits. For a last different start y the earlier contributions total at most

```math
e^y\frac{e^{s_*}}{1.001e^{s_*}-1}<.9991 e^y .
```

So the possible sums have spacing $\gg T e^{-v}$; each has mass at most
$\exp(-.617v\,2^{i_*}\delta/s_*)\ll e^{-.505v}$
since $s_*/2^{i_*}<.8341$. Bounded v is harmless. This proves (5). The constants can be fixed in the order of (6), then J, $\Lambda$, the modular position constants, $L_0,L$, then $i_*,a$, before sending k to infinity.

### 4. Three prime sums

In (2) write $(\log X)/t=A+3\lambda$. Take three scales $T_i$, allowing repetitions, and put

```math
\begin{gathered}
 P=\left(\frac{X T_1T_2T_3}{3b}\right)^{1/3},\qquad
 Y_1=2P/T_1,\quad Y_i=P/T_i\ (i=2,3),\qquad V=\prod_iY_i=2X/(3b),\\
 I_1=[.9,1.1],\qquad I_2=I_3=[1,1.01].
 \end{gathered}
```

For prime $q_i\in Y_i I_i$ we have

```math
|t^{-1}\log q_i-\lambda|<.0002,\quad
 b^{2.30}<Y_i<b^{2.36},\quad
 P\le e^{(A+1.930)t},\qquad .59X<b\prod_i q_i<.76X .             \tag{10}
```

Indeed only a deviation of $\log(T_i/b)$ from the mean of the three, the core size error in (4) and bounded terms enter the first bound.

Independently take

```math
x_0=U_*,\quad x_1=T_1-U_{T_1},\quad
       x_i=T_i+U_{T_i}\quad(i=2,3)
```

and let $Z(q)$ be the probability of $x_0-x_1q_1+x_2q_2+x_3q_3=0$. We prove

```math
\sum_{q\ {\rm prime}}PZ(q)\gg \frac V{(\log b)^3},\qquad
   \sum_{q\ {\rm prime}}(PZ(q))^2\ll \frac V{(\log b)^3}.          \tag{11}
```

With distinct entries the relation gives an actual representation of $T_1q_1$. The four columns use disjoint divisors, and the optional bits in each prime column exclude its designated $T_i$.

Here is the first estimate. Write $e(y)=\exp(2\pi i y)$,

```math
S_i(\theta)=Y_i^{-1}\sum_{p\in Y_i I_i,\ p\ {\rm prime}}
                         (\log p)e(p\theta),\quad
 F_i(\theta)=\mathbb E S_i(\epsilon_i x_i\theta),\quad
 F_0(\theta)=\mathbb E e(x_0\theta),
```

with $\epsilon_1=-1,\epsilon_2=\epsilon_3=1$. We show the integral over the circle of $\prod_{i=0}^3 F_i$ is $\gg1/P$; orthogonality and removal of log weights then suffice. Each $i>0$ satisfies

```math
\int |F_i|^2\ll(\log b)^2 b^{1-\beta}/P,
```

since $x_i p$ determines the two factors by size and the atom bound applies.

Use disjoint arcs
$\theta=a'/d+v/P,\ (a',d)=1,\ d(1+|v|)\le b^{.70}$
around reduced fractions. Disjointness follows by fraction spacing and $P\gg b^{3.29}$.

**Off the arcs.** Dirichlet approximation with parameter
$\lfloor4P b^{-.70}\rfloor$ supplies a reduced denominator r with
$b^{.70}/2\le r\le4P b^{-.70}$
and error at most $1/r^2$; a smaller denominator would lie on an arc. Use the averaging in the coefficient before any prime estimate. Cauchy–Schwarz over the prime index and extension of the squared sum to all integers in its interval give

```math
\begin{split}
 |F_i|^2&\ll\frac{(\log b)^2 b^{-\beta}}{Y_i}
       \sum_{|j'|\le3b}\min(Y_i,\|j'\theta\|^{-1})\\
   &\ll (\log b)^3 b^{-\beta}(1+b/r+b/Y_i+r/Y_i)
           \ll (\log b)^3 b^{-.529}.
 \end{split}                                                       \tag{12}
```

Here the difference of two independent coefficients has atoms $\le b^{-\beta}$; split the j' range into blocks of length at most $r/2$, with spacing at least $1/(2r)$ on the circle in each. Also $r/Y_i\ll b^{.30}$. Use one supremum and two squared integrals by Cauchy–Schwarz. Since $1-\beta<.171$, this part is $o(1/P)$.

**On the arcs.** For fixed $x_i$ write $r_i=d/(d,x_i)$ and $\lambda_i=\epsilon_i x_iY_i/P$, so $|\lambda_i|\asymp1$. The elementary estimate [W, (5)–(6)] gives

```math
|S_i(\epsilon_i x_i\theta)|
        \ll(\log b)^5\{r_i(1+|v|)\}^{-1/2}.                       \tag{13}
```

Indeed the displacement $\lambda_i v/Y_i$ times $r_i^2$ is $O(b^{1.4}/Y_i)=o(1)$. For $|v|>1$ the second approximation has denominator comparable to $Y_i/(r_i |v|)$, as in [Q, (10)]. The $Y_i^{-1/5}$ term is absorbed since $r_i(1+|v|)\le b^{.70}$. Thus by (5)

```math
|F_i|\ll(\log b)^5d^{-.495}(1+|v|)^{-1/2},\qquad
 \sum_{a'\bmod d}|F_0(a'/d+v/P)|^2\ll d^{.24}.                    \tag{14}
```

Use $\mathbb E(d,x_i)^{1/2}\ll\sum_{l\mid d} l^{-.26}\ll d^{.005}$, and orthogonality for the second estimate. In particular the absolute sum for $F_0$ is $O(d^{.62})$.

Three individual estimates (14) do not save a power after summing the denominators. Fix $D\le d<2D$, dyadic, and v. For each i split $F_i$ according as $(d,x_i)$ is larger than $D^{1/4}$ or not. On the large part the first estimate in (14) saves an extra $D^{-.065}$ by the restricted divisor sum. When all three parts are large the sum of the absolute products, including $F_0$, over this block and the reduced numerators is

```math
\ll(\log b)^{15}D^{1+.62-3(.495+.065)}
                         (1+|v|)^{-3/2}
             =(\log b)^{15}O(D^{-.06})(1+|v|)^{-3/2}.
```

For a small part use instead

```math
\sum_{d\sim D}\sum_{a'\bmod d}^{*}
      |F_i^{\rm small}(a'/d+v/P)|^2
                    \ll(\log b)^2 D^{.31},                         \tag{15}
```

where the star restricts to reduced fractions and only arcs in the specified range are counted. To see this, move the square inside the expectation. For each fixed value $x_i$ and $l=(d,x_i)\le D^{1/4}$, the reduced fractions after multiplication have denominator $d/l$; each occurs at most l times. All are translated by the same number $\epsilon_i x_i v/P$. Their distinct positions have spacing $\ge1/(4D^2)$. The sum of squares of $S_i$ on distinct positions is $O((\log b)^2)$: on disjoint intervals of length $1/(8D^2)$ bound each sampled square by its mean plus the integral of its absolute derivative. Summing gives at most $8D^2\int|S_i|^2+2\|S_i\|_2\|S'_i\|_2$, and use Parseval with $D^2\le b^{1.4}\ll Y_i$. Finally sum
$\sum_{l\le D^{1/4}} l\Pr(l\mid x_i)\ll D^{1.24/4}$, proving (15).

Use Cauchy–Schwarz on this small part and $F_0$, and (14) on the other two parts (valid also for restrictions). This gives

```math
\ll(\log b)^{11} D^{.155+.62-.99}(1+|v|)^{-1}.
```

Consequently the total integral from $d>(\log b)^{600}$ is $o(1/P)$, even allowing one log for the v integral. For smaller d and $|v|>(\log b)^{600}$ use just (14), with dyadic cost $O((\log b)^{15}D^{.135}(1+|v|)^{-3/2})$, again sufficient.

**Bounded and slowly growing denominators.** In the remaining range replace each prime sum by

```math
\frac{\mu(r_i)}{\varphi(r_i)}
                   \int_{I_i}e(\lambda_i v u)\,du
```

up to $O((\log b)^{-5000})$ by [Siegel–Walfisz, Thorner–Zaman §1.2](https://arxiv.org/pdf/2108.10878#page=3) and partial summation. After scaling the integral by P the total error tends to zero. For the main term the elementary $\varphi(r)\gg_\epsilon r^{1-\epsilon}$ gives
$\mathbb E[1/\varphi(r_i)]\ll d^{-.75}$
by summing over $l\mid d$ with $\Pr(l\mid x_i)\ll l^{-.76}$ and using $\tau(d)\ll_\epsilon d^\epsilon$. Thus the integrated sum over the numerators is dominated pointwise by
$O(d^{.62-3\cdot .75}(1+|v|)^{-3})$.
For each fixed $d>1$ the intercept transform $F_0$ tends to zero at the reduced fraction plus fixed $v/P$ by the $2^{k-O_d(1)}$ or more independent bits coprime to d, each with Fourier modulus $\le\cos(\pi/d)$ at the fraction; the perturbation costs $O(b|v|/P)$. This removes these denominators by dominated convergence. For $d=1$, the intercept can similarly be replaced by 1. The real integral of the three transforms equals $.01^2/|\lambda_1|$ by Fourier inversion: the first variable forced by the last two is always strictly inside $[.9,1.1]$. This proves the first estimate in (11).

### 5. The three ranges of the reciprocal angle

Take an independent copy $x'$ of the four coefficients and put

```math
D_{ij}=x_i x'_j-x_jx'_i,\quad
 \rho=\max_{1\le i<j\le3}\frac{|D_{ij}|}{T_iT_j}.
```

For $\rho>0$, write G for the gcd of **all six** minors, including the constant column. We prove

```math
\mathbb E[(G/\rho)^{1+\nu};\rho>0]\ll1,
                              \qquad \nu=.003 .                    \tag{16}
```

Write $a_0=.76,\ r_0=.505$. The residue bound $O(m^{-a_0})$ holds up to $3b$, since beyond $b^{.97}$ we can use $O((1+b/m)b^{-\beta})$. Above $3b$ one may always use $O(b^{-a_0})$.

Bound the expectation by summing $O((m/h)^{1+\nu})$ times the probability of $m\mid G,\ h/2<\rho\le h$, over all positive m and dyadic $h\le1$. It suffices to take $m\ll b^2,\ h\gg b^{-2}$ by integrality. We split by **the ratio** $m/h$.

**Small ratio, $m/h\le b^{.965}$.** As in [O, (13)] we have

```math
\Pr(m\mid G,\ 0<\rho\le h)
                     \ll\tau(m)m^{1-4a_0}h^{2r_0}.
```

The first row and $x'_1$ force $x'_2,x'_3$ into intervals of relative length $O(h)$, giving the h power by (5). If we reserve all bits up to $\max(b^{.02},m^{.98})$, changing them affects a column by at most
$t\max(b^{.02},m^{.98})\ll th b^{.985}=o(h\min T_i)$.
Thus high bits allowing some realization of the event have cost $O(h^{2r_0})$, using threshold $2h$. Given those bits, divisibility of the first row by $d\mid m$ costs $O(d^{-4a_0})$. For d the exact gcd of m and the first row, the second row must be a scalar multiple of the first divided by d modulo $m/d$, by the minor identities and primitivity there. This gives at most $m/d$ choices each of probability $O((m/d)^{-4a_0})$; the conditional bound in (5) suffices for all these divisors. Sum over d. After weighting, the m exponent is $-1.037$ before $\tau(m)$, and the h exponent is .007, so the sum converges.

**Large ratio, $m/h\ge b^{1.47}$.** As in [Q, (13)], the four points $(x_i,x'_i)$ lie in one of at most $m\tau(m)$ lattices of covolume m, specified by
$d\mid z,\ z'\equiv c(z/d)\bmod m/d$
using d as above. Cover $x'_1/x_1$ by $O(1/h)$ bins of length h. In one bin the three variable points are in a parallelogram $|z|\le3b,\ |z'-wz|\ll hb$ with some common w. This contains two independent lattice points, so it contains $O(hb^2/m)$ points in all, by triangulating their convex hull with all points as vertices. The intercept point has $O(b^2/m)$ possibilities by the same argument in a square. By eight atom bounds the probability is

```math
O\left(b^{8(1-\beta)}\tau(m)m^{-3}h^2\right).
```

On dyadic m and h blocks the weighted sum is therefore
$O(b^{1.368+o(1)}(m/h)^{-1+\nu})$, negligible even after the logarithmically many choices of blocks.

**Intermediate ratio.** The previous bound alone has too large a loss from the eight atoms. Instead freeze two variable columns with $D_{12}\ne0$, renumbering as necessary. This leaves only $b^{o(1)}$ candidate m, the divisors of $|D_{12}|$. For a dyadic block $M'\le m<2M'$ and fixed h write

```math
M'=b^x,\qquad h=b^{-y},\qquad w=x+y .
```

We need only $.965-o(1)\le w\le1.47$. Put

```math
d=(m,x_1,x_2),\qquad g=(d,x'_1,x'_2),\qquad e=d/g,\qquad
                        \widehat m=\min(m,b).
```

For $i=0,3$, the two minor congruences with columns 1 and 2 imply $e\mid x_i$. Given $x_i$, the value of $x'_i$ is restricted to at most one residue modulo $m/d$ by the same congruences. These facts hold over composite m: reduce modulo d first, and then apply a Bézout combination of $x_1,x_2,m$ giving d.

The chance that the two remaining pairs fit these requirements and the angular constraint, **given the frozen columns**, is thus bounded by

```math
\begin{aligned}
   &\ll e^{-2a_0}(d/\widehat m)^{a_0}\,
            b^{-\beta}(1+b h d/m)\\
   &\ll b^{-\beta}\widehat m^{-a_0}(g/e)^{a_0}
                           (1+b^{1-w}g e).                         \tag{17}
 \end{aligned}
```

Indeed use the residue estimate on $x_0,x_3,x'_0$. The last entry $x'_3$ also has to lie in an interval of length $O(bh)$ from the first column, so count the representatives there using the atom bound.

For clarity, average (17) while retaining the necessary angular test on $x'_2$. Given $x_1,x_2,x'_1$, this costs $O(b^{-r_0y})$ by (5) up to $y=.97$; after that use the interval count $O(b^{-\beta}(1+b^{1-y}))$, still sufficient as $y\le1.47$. For fixed $x_1$, there are only $b^{o(1)}$ pairs $g,e$ with $ge\mid x_1$. For each, require $ge\mid x_2,\ g\mid x'_1$, costing $O((ge)^{-a_0}g^{-a_0})$. This step drops the other divisibility requirements on the frozen columns. It is legitimate even though the candidate moduli depend on $x'_2$: first bound their **number** by the uniform divisor estimate for each realization with $D_{12}\ne0$, and use (17) with m replaced up to constants by $M'$ throughout their block.

Multiplying by $(g/e)^{a_0}$, the two resulting factors for the constant and the $ge$ term of the parenthesis in (17) are at most

```math
g^{-a_0}e^{-2a_0}\le1,\qquad
              g^{1-a_0}e^{1-2a_0}\ll b^{1-a_0}.
```

Including the weight, the bound per block is

```math
b^{(1+\nu)w-\beta-a_0\min(x,1)-r_0 y+o(1)}
                         (1+b^{2-a_0-w}).
```

Since $a_0\min(x,1)\ge r_0 x$ on $0\le x\le1.47$, the two exponents before $o(1)$ are bounded by

```math
.498\cdot1.47-.829,\qquad
               1.24-.829-.502\cdot .965+o(1)
```

respectively. Both are below $-.06$. This completes the proof of (16).

### 6. Affine lines and prime tuples

We prove the second estimate of (11). The probability of any zero minor (including the intercept ones) is $O(b^{-\beta})$, by fixing three entries and prescribing an entry with nonzero multiplier. For the product F of the absolute nonzero minors,

```math
\mathbb E(F/\varphi(F))^C\ll_C1           \tag{18}
```

for every fixed C. Indeed (5) and the atom bound give residue cost $O(m^{-.24})$ for all $m\le b^3$. Use the proof of [Q, (14)] on one minor: partition the primes of squarefree m according as they do not divide $x_i$, divide $x_i$ but not $x_j$, or divide both. The largest of the three part-products gives a prescribed residue modulo at least $m^{1/3}$ on one entry. Hence $\Pr(m\mid D_{ij})\ll3^{\omega(m)}m^{-.08}$. Expanding the Euler product for the moment on a nonzero minor and applying Hölder over the six pairs gives (18).

Suppose first $\rho>0$. If the two affine equations have an integral solution, the constant column lies in the signed variable columns' integral span. The gcd of the variable minors is then G. Solve for two variables attaining the maximum in $\rho$; write $\Delta$ for the absolute minor there. The projections of all integral solutions to the remaining coordinate form an arithmetic progression of step $\Delta/G$: modulo the solved columns the remaining column generates a cyclic group of that order by the index formula. Since $\Delta\ll b^2$ and every $Y_i>b^{2.30}$, ignoring the interval tests on the solved coordinates gives an upper bound on the integer tuples of

```math
O(VG/(P^2\rho)).                       \tag{19}
```

If all six minors are nonzero, we may multiply (19) by
$O((F/\varphi(F))^3(\log b)^{-3})$
when counting prime tuples. Here the affine line requires using the **constant** minors too. At each prime $l>6,\ l\nmid F$, all three variable coordinates are nonconstant on the line, since each complementary variable minor is nonzero modulo l. No two coordinates vanish at the same point, by the nonzero minor between the remaining column and the intercept. The integral parametrization covers the line modulo l since its projected step divides $\Delta$. Hence exactly three residue classes of the parameter are forbidden.

For the sieve use such primes up to $b^{.06/S}$, with S fixed sufficiently large as in the upper sieve of [V, §5] or [Q, §5]. In brief, their model avoidance product is $O((F/\varphi(F))^3(\log b)^{-3})$ by Mertens. Split the primes into blocks by successively halving the upper log endpoint. In block j starting at zero truncate inclusion-exclusion after $2(R_0+j)$ factors, for fixed large $R_0$, and multiply the nonnegative upper bounds. The model excess in each block is summably small relative to that block's product, by the factorial bound with bounded sum of local densities there. The resulting squarefree moduli are at most $b^{.06}$ with coefficients of absolute value at most one, taking $S=4R_0+6$. Each modulus m has relative residue-counting error $O(m\Delta/b^{2.30})$ on the projected interval, so the total error relative to (19) is $O(b^{.12+2-2.30})$, negligible. All additional interval restrictions are only dropped, as in (19).

Average using (16), (18) and Hölder. For the exceptional pairs with $\rho>0$ and a zero minor, use (19) alone and their power-saving probability in Hölder.

For $\rho=0$, write $h_0=(x_1,x_2,x_3)$. A solution requires $h_0\mid x_0$. This intercept condition is important with just three variables: it gives

```math
\mathbb E[h_0^2\mathbf1_{h_0\mid x_0}]
       \ll\mathbb E_{x_1}\sum_{d\mid x_1}d^{2-3a_0}\ll b^{o(1)}
```

by (5) extended through $3b$. Given the first row, compatibility forces the full second row to be a rational multiple in a bounded range with denominator dividing $h_0$, at cost $O(h_0 b^{-4\beta})$ by four atoms. A single equation has $O(Vh_0/P)$ integer tuples by the same one-row grid count as [Q, §5]: the two free coordinates work modulo $x_1$ with fraction $h_0/x_1$ if solvable. Hence the relative cost compared to $V/P^2$ is $O(b^{o(1)} P b^{-4\beta})$, negligible since

```math
\log(P b^{-4\beta})
               \le(A+1.930-4\delta+.004 A)t<-.005t .              \tag{20}
```

This proves (11).

### 7. Deleting all proper collisions

In one box (11) gives $\gg V/(\log b)^3$ prime tuples with $PZ(q)\ge c_0$ for some constant $c_0>0$. Indeed there are $O(V/(\log b)^3)$ tuples; discard the smaller values before Cauchy–Schwarz. Repeated entries cost $O(V/b^{2.30})$. We now discard any tuple for which deleting **any one prime** of $m=bq_1q_2q_3$ leaves an arbitrary subset collision. Unlike in the second primitive sequence alone, neither side of this collision is restricted in length.

For a fixed deletion, group a putative signed equality by the subset of remaining large primes. Each nonzero original group has nonzero signed coefficient by cleanliness of the surviving core. Choose an inclusion-minimal nonempty subcollection of these **monomials** having zero total at the prime tuple, and strip out common and absent large primes. Relabeling, this leaves

```math
\sum_{S\subseteq[l]} c_S q_S=0,\qquad
       q_S=\prod_{i\in S}q_i,\quad |c_S|\le 2b .                   \tag{21}
```

There are at least two terms. Every variable occurs in some but not all nonzero terms. The full set cannot occur: by (10) it would dominate all the other terms even after the coefficient bound. In particular $2\le l\le3$.

There are two different budgets per coefficient:

```math
\begin{array}{c|c|c}
  \text{deleted prime}&l&\#\text{choices of } c_S\\ \hline
  \text{one of the three large primes}&\le2&
                   (2S_a+1)^{t/r}=e^{At}\\
  \text{a prime of } b&\le3&3^{t/2}.
 \end{array}                                                        \tag{22}
```

For the first count group the divisors of b by their part outside the seed. For the second, deleting any prime of b, **even one inside the seed**, halves the number of divisors. These counts include zero, and omitting whole groups in taking the minimal subcollection does not enlarge them.

If (21) is linear, fix one active index i and all other primes, including unused or removed ones. The prime $q_i$ divides a nonzero sum of at most l other terms. There are at most

```math
\exp(\max(2A,\tfrac32\log3)t)
```

possible sums by (22), each with a bounded number of prime factors of log at least $1.926t$. The exponent coefficient is less than 1.67.

Otherwise pick two indices i and j occurring in a common term, and fix all other primes and all coefficients. The equation becomes

```math
A' q_i q_j+B' q_i+C' q_j+D'=0,\qquad
         (A' q_i+C')(A' q_j+B')=B'C'-A'D'.                         \tag{23}
```

Here $A'\ne0$: the terms containing both primes form a nonempty proper subcollection, and their sum cannot vanish by minimality. The same reasoning with the terms divisible by a specified one of the two variables (including those divisible by both), shows each factor on the left of the second equality is nonzero. Thus (23) has at most $\exp(o(t))$ possible pairs, by the divisor bound on a nonzero integer of size $\exp(O(t))$. No assumption about signs was used. The number of patterns with nonlinear terms is at most

```math
(3^{t/2})^7
```

since the case $l\le2$ was linear and the full set is absent.

Count every unrestricted entry over its entire integer interval. Dividing the total loss by V, including all deletion and support choices, gives at most

```math
\exp\{(1.67-1.926)t+o(t)\}
            +\exp\{(\tfrac72\log3-2\cdot1.926)t+o(t)\}.
```

Both exponents are negative at linear order. The remaining tuples with $PZ(q)\ge c_0$ therefore still number $\gg V/(\log b)^3$. Since a collision persists under taking multiples, **every proper divisor** of a remaining m is clean.

### 8. Many targets and the two windows

For each surviving tuple, $T_1q_1$ lies between $m^{.41}$ and $m^{.42}$ by (4), (10). Different bit assignments giving the equation are different representations, by the disjoint prime columns. Their individual probabilities are at most $b^{-4\beta}$, and hence (20) gives at least $c_0 e^{.005t}>m^{.0004}$ representations for large t.

Let all three scales vary. For fixed $T_1$, the ordered boxes are disjoint as $(T_2,T_3)$ vary: the ratios $q_i/q_1$ determine $T_i/T_1$ up to a range of ratio less than two. Over all scales there are $\gg V$ incidences of a tuple with a distinct successful $T_1$. Yet the union contains only $O(V/\log b)$ ordered prime tuples. Indeed sum over $q_1,q_2$ in $[b^{2.30},b^{2.36}]$, allowing a fixed constant enlargement at both ends, using their bounded reciprocal sums. For the last prime the upper bound up to $O(V/(q_1 q_2))$ saves a factor $\log b$ whenever the range contributes. Since the multiplicity is $O(\log b)$, at least $\gg V/\log b$ tuples each have $\gg\log b$ distinct good $T_1$'s. Thus the targets give a fixed positive proportion of all $8t$ divisors of m.

By (4) and (10) all three primes are between $m^{.28}$ and $m^{.30}$, while the entire core is below $m^{.2}$. Consequently b is recovered from the product and there are at most six orderings. Summing over b gives

```math
\gg\sum_b\frac{X}{b\log b}\gg X D(X).
```

This proves (2). The ratio $\sigma(m)/m<2$ follows from (4) and the three large primes.

To pass to (1), every fixed subinterval of positive length in $[1.927,1.929]$ for $\lambda$ supplies reciprocal weight $\gg H(e^t)$: sum over $\gg t$ successive values of X in it with ratio two, for disjoint counting intervals. In the first sum of (1) take the largest dyadic t with
$(A+3\cdot1.929)t\le\log X$; the primes exceed $X^{.1}$. For the second take $s=\log y$ and choose $s\le1.928t<2s$ with t dyadic. If $s\le1.927t$, use $\lambda\in[1.9273,1.9276]$; otherwise use $[1.9284,1.9287]$. By (10) all three primes lie in $(y,y^2]$, with b below y. Prescribing the entire factor $n_{\le y^2}$ to equal each such m gives disjoint events of probabilities $\asymp1/(m\log y)$ by [P, §5] and Mertens, also under the odd squarefree convention. This gives (3), as claimed.

[B]: binary-cores-for-a-one-divisor-identity.md
[O]: odd-squarefree-cores.md
[Q]: four-primes-and-pointwise-counting-for-one-divisor.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
[W]: a-narrow-window-for-a-single-divisor.md
[P]: parking-upper-bound.md
[P, §5]: parking-upper-bound.md
