# Counting the distinct primes in a Pratt tree
## The order without a distribution hypothesis, and a leading constant with two weighted estimates

> **导读**　把 Pratt 树中同一个素数的所有出现合并，得到的有向无环图通常有多少个顶点？这里提出的无分布假设论证给出 $\log X/\log\log X$ 的同阶上下界；若另用 Plasma AI 的一、二素数加权估计，则首项常数为 1。两部分均依赖尚未经外部审定的配套收缩稿，不以树高估计为前提。本文为研究稿，未经同行评议。

### 1. Roots, trees and graphs

Start with a prime $p$; each vertex $v$ has one child for each **distinct** prime dividing $v-1$. Count

```math
D(p)=\#\{q:\ q\text{ is a prime vertex label anywhere in this tree}\}.
```

A prime seen at several depths or on several branches counts only once, including in the statement below. This is the number of vertices of the directed acyclic graph obtained by identifying equal labels in the Pratt tree. For example at $p=43$ the tree has the three first children $2,3,7$, two children $2,3$ of 7, and one child 2 of each occurrence of 3. There are eight vertices in the tree but just four labels.

Put $L=\log X,\ T=\log L$, and take a prime uniformly in $(X,2X]$.

**Theorem 1 (no distribution hypothesis).** For absolute $0<c<C$, with probability tending to one,

```math
c L/T\le D(p)\le C L/T .          \tag{1}
```

The expectation has this same order of magnitude.

**Theorem 2 (conditional on P).** We have

```math
\mathbb E_X\big|\,TD(p)/L-1\,\big|
                              \ll(\log T)^{-5/2}.           \tag{2}
```

In particular, on this input, the leading constant is one in probability and in the mean.

**Dependencies.** These are research claims. Both proofs use the sieve and moment argument of the companion manuscript [Contraction of logarithmic prime averages][F], abbreviated F, itself a proposed proof. We give the modifications for growing labels and a moving starting scale; a direct appeal to its fixed-function theorem would not justify this application. Neither proof uses an estimate for the height of the tree, a stationary-chain obstruction, or an iterated Carmichael estimate. Theorem 2 uses in addition the weighted one- and two-prime estimates P from [Plasma AI, Proposition 3.2][P], in the precise form and with the consequences proved in [The prime mass of a long totient word, §§3 and 5][W], abbreviated W. We do not verify the preprint input here. The size counted with repetitions in [Ford, Konyagin and Luca, (1.4)][FKL] is a different statistic. No priority claim is made.

The geometric scale comes from two opposite considerations. We cannot fill $L/T$ different slots with primes substantially below $L$. Above a sufficiently large power of $L$ we can keep almost all path probability while arranging that each retained label occurs only once. This last property does not require that all labels in the original tree be distinct. In the weighted model, we can bring the cutoff down to $L T^{100}$. The main analytic issue is counting visits, rather than just controlling events on a sampled path. A set of paths of small probability can otherwise contain most of the visits.

### 2. Two relative-scale estimates

Use a random path down the arithmetic tree, assigning a child $q$ of $v$ probability $(\log q)/\log v$, and killing the path with the missing probability. Write $\mathbb E^p$ for the path expectation given $p$. For $t\to\infty$ put

```math
A_t=\sum_{\substack{v\ {\rm visited}\\\log v>t}}
                     \frac t{\log v},\qquad
   g_t(p)=\mathbb E^p A_t,\qquad h_t(p)=\mathbb E^p A_t^2.
```

In a sum over all occurrences, each occurrence of $v$ has probability $(\log v)/\log p$ to be visited. Thus

```math
g_t(p)=\frac{t}{\log p}C_t(p),\quad
 C_t(p)=\#\{\text{vertices of log size above }t
                                   \text{ with repetitions}\}.      \tag{3}
```

We shall use

```math
\begin{split}
          &\mathbb E_X g_t^k+\mathbb E_X h_t^k\ll1,\\
          &\mathbb E_X |g_t-c_t|^k\ll(t/L)^\delta
                  \quad (L\ge2t),\qquad |c_t|\ll1 ,              \tag{4}
 \end{split}
```

with the integer $k$ and exponent $\delta>0$ in F. The first line holds for all $X$; $c_t$ is independent of $X$. Write $P_0$ for the prime averaging operator $P$ of F, to avoid confusion with the distribution hypothesis P.

Here is a second consequence of exactly the same induction. Fix a starting scale $t_0\to\infty$. Let $0\le f\le1$ vanish for $\log p\le t_0$, and suppose on the dyads $X=2^n,\ n\ge N_0=\lfloor t_0/\log 2\rfloor$ we have

```math
\mathbb E_X |f-P_0 f|^k\le \epsilon_0^k (t_0/L)^{1/2}. \tag{5}
```

For each fixed $0<r_0\le1$ and $\epsilon_0$ sufficiently small in terms of $r_0$, the conclusion is

```math
\mathbb E_X |f-c_*|^k\ll_{r_0} (t_0/L)^\delta
                 \quad (L\ge2t_0),\qquad |c_*|\le S r_0 ,         \tag{6}
```

where $S$ is the absolute center-shift constant of F, §6.

Indeed repeat F, §6 with initial center zero, radius $r_0$, and this $N_0$. Nothing changes in the proof of the two budgets except the normalized error. Its $k$-th moment is bounded by

```math
\ll r_0^{-k}(L/t_0)^{2/R}
           \big(\epsilon_0^k(t_0/L)^{1/2}+(S r_0)^k/L\big).
```

Here $R\ge100$ is fixed in F and we used F (16) for the constant shift; constants may depend on the fixed $k$. This is uniformly as small as required by first reducing $\epsilon_0$, then increasing $t_0$. All earlier dyads have zero signal, and the bound for the maximum normalized label to the $k$-th power is $O_{r_0}((L/t_0)^{2/R})$. As $N_i\le e^{i(R+1)} N_0$, the convergence estimate gives (6). As in F two adjacent dyads handle real $X$.

For (4), first note the recursions on $\log p>t$, putting $a_p=t/\log p$:

```math
g_t=P_0 g_t+a_p,\qquad h_t=P_0 h_t+2a_p g_t-a_p^2.           \tag{7}
```

Both functions vanish below or at the cutoff. Moreover $0\le g_t\ll t,\ g_t^2\le h_t\ll t^2$ deterministically: use (3) and the linear-in-log tree bound [FKL, (1.5)][FKL], and then sum the second toll in (7) over all occurrences weighted by their path probabilities.

Work first with $f=g_t$, then with $f=h_t$, using the first conclusion for $g_t$. On every dyad starting at $N_0=\lfloor t/\log 2\rfloor$,

```math
\|f-P_0f\|_k\ll t/L .
```

Thus the same induction as for (6) works with a sufficiently **large** constant initial radius. It gives the bounded moments of $f$ on every dyad and the convergence estimate for $g_t$, provided the maximum-label issue can be addressed. Indeed all centers are bounded by $S r_0$. The remaining argument to prove (4) occupies §§3–4.

### 3. A two-form version of the centered square

We spell out the needed extension of F (8); constants in this and the next section may depend on any fixed parameters. Fix

```math
J=10k+100,\qquad A=10^8(k+1)^2,\qquad B=L^A.
```

Suppose $X^{.2}/2\le Q\le X$, $B/4\le M\le 4X^{.8}$. Let $a,b$ be positive integers $\le B^{2J}$. Outside at most $O(Q L^{-20k-200})$ integers $Q<s\le2Q$, when $s$ is prime we have

```math
\#\{M/4\le m\le 4M: sm+1,\ a(sm+1)+b\text{ both prime}\}
             \ll\frac{M(\log L)^{C_1}}{L\log M}.             \tag{8}
```

Here and below $C_1$ may increase by fixed amounts. The same statement for just $sm+1$ has bound $O(M/L)$.

Use the two squares of F, §3 with low level $z=M^{.0001}$, high level $Z=X^{.001}$. For the low square take primes $3<\ell\le z$ not dividing $a b(a+b)$, and two forbidden classes for $m$, the zeros of the two forms. They are distinct and nonzero for invertible $s$. If $s\equiv0\bmod\ell$ take the artificial classes 1, 2. The average over the $m$ interval of the low square $U_m$, for every setting of the low residues of $s$, is now

```math
\ll (\log L)^{C_1}/(\log M)^2+z^4/M
```

by F (4)–(5), since $a b(a+b)\le B^{7J}$; the bad-prime product costs at most a power of $\log L$ by Mertens, even using all primes up to $B^{7J}$. For the one-form version omit the second form and use all low primes above 3, without the exclusion involving $a b(a+b)$. Use the **first** form alone in the high square. Its mean is $O(\log M/L)$, and the centered covariance on the high residues is unchanged. Thus the variance of the average of $U_m$ times the centered high square is $O(L^{100}/z+z^8 Z^8/Q)$, exactly as in F, including the comparison with integer $s$. The low square satisfies $U_m\le z^2$ here also. This gives (8) by Chebyshev with threshold $L^{-2}$ since $z\ge L^{.00009 A}$. The two forms at an actual prime $s$ have prime values larger than the sieving primes whenever both are prime.

We will also use the one-form estimate on **composite** $s$ which are products of two primes, to count partners $sm+1$. An artificial forbidden class at $\ell\mid s$ could miss a true prime value. Use instead this modification, uniformly for *all* integer $s$: when $\ell\mid s$, take $Y_\ell=0$ in the low numerator, with denominator unchanged. In this version consider only low settings with at most two vanishing prime coordinates. Conditional covariance estimates still hold on such settings, as the low square is just missing the corresponding indices: its complete mean in $m$ is at most $1/G$, with the same interval error. To take the integer average without a large-period restriction on the low settings, use the same estimate on **every** setting; deleting even more indices only decreases the complete mean. At a true prime value and with at most two exceptions in the low list, the inner sum divided by $G$ is at least $1/4$: split the full sum by divisibility by these primes and bound it by their product of factors $(1+1/(\ell-1))$ times the restricted sum. This proves the one-form claim with $O(M/L)$ also for the stated composite inputs, on a common exceptional set of the same size.

### 4. The uncapped part: a first nontiny cofactor

Complete the proof of (4). Use the $x_q,\gamma_q$ of F, §6 for the current signal $f$ and the corresponding centers and radii. The induction gives the same moment and multiplier bounds as there; deterministically $\max x_q^k\ll L^{2k+1}$, using $t\le L+\log2$ when the signal is active. If $t\le L^{1/(100k)}$ the bound is actually $O(L^{1/8})$, so all of F applies. From now on let $t>L^{1/(100k)}$. In particular $e^t>B^{2J}$, and all primes up to $B^2$ have zero signal, hence $x_q^k\ll L^{2/R}$ there.

Call the dyad root $p$ thin if $p-1=mq$ with $q$ prime and $m\le B$. First make the estimates of F for the part of the expectation on **nonthin** primes, keeping the normalization by all primes. Only F (14) needs checking.

* In F (10), when $q>X^{.2}$, a contributing dyad of lower endpoint $Q$ now has $M=X/Q\ge B/2$. In the proof of F (8) the variance already shown is $O(L^{100}/M^{.0001}+X^{-.1})$, so the exceptional count is $O(Q L^{-20k-200})$. This absorbs the larger maximum, and no small-cofactor error is needed. For smaller $q$, only dyadic first moments of $x_q^k$ were used.
* In F (11) use $B$ instead of the earlier polylogarithmic endpoint. For pairs of labels exceeding $\rho v$, with $v$ the integration variable of F, §5, use the full estimate (11) while $v^k\le L^{1/8}$. Constants on the $o(1)$ terms may depend on $k,A$; the leading constants do not. Above that height no primes $\le B^2$ can occur. Then the error in (11) can be replaced by $O(L^{-20k-200})$: for the two small dyads no error is required, and otherwise the only remaining error before Hölder is the sum of $O(L/\sqrt{R'})$ over $O(L^2)$ pairs with $R'\ge B$, in the notation of F, §4. This pays even for integration to the full maximum.

This proves F (14) on nonthin roots. Bounding the rest of that proof on a subset only makes the upper bounds easier, including the estimates of the absolute probabilities of missing the sets of small primes. The small prime sets used there are defined by the previous dyadic budgets on **all** roots.

For the thin part we prove, during the induction,

```math
\mathbb E_X {\bf1}_{\rm thin}(1+f(p)^k)
                          \ll L^{-1}(\log L)^{O_k(1)} .       \tag{9}
```

This makes every root contribution on this part negligible even after normalizing by the current radius, since its inverse $k$-th power is $O(L^{2/R})$. Previous dyads have $\mathbb E f^k\ll1$ by their already proved budgets (absolute constants depending on $k$ and the initial radius are harmless).

Start from $p$, descending along a prime child with cofactor $m\le B$ whenever possible, with $B$ fixed at the original scale. This child is unique for the first $J$ steps, since the current prime is still $\gg X/B^J$. Other children are below the signal cutoff. With $j$ steps fixed, $1\le j\le J$, write the endpoint as $r$, so

```math
p=a r+b,\qquad a=m_1\cdots m_j,\quad 0<b<a .
```

The inequality follows by expansion, since all the multipliers are at least two. The path of length $J$ costs $O(L^{-J}(\log L)^{O_k(1)})$ in probability: for fixed multipliers impose the $J+1$ linear primes in $r$, including $r$, by F (5) with this fixed number of forms. The same argument proves that bound with the constant depending on the number: reduce the list cutoff to $H^{.01/(J+1)}$ and omit the primes $\le2(J+1)$. The intercept-to-slope ratios are distinct by successive positive additions, the determinant product is polylogarithmic in $X$, and $\sum 1/a\le(1+\log B)^J$. All values exceed the sieve cutoff. This already suffices by the deterministic bound on $f$. The same count for $j=1$ bounds the total thin probability by $L^{-1}(\log L)^{O(1)}$.

Suppose instead we stop after $1\le j<J$ steps. Then

```math
f(p)^k\ll_k 1+f(r)^k
       \ll_k 1+\sum_{\substack{s\mid r-1,\ s\ \mathrm{prime}\\ (r-1)/s>B}} \frac{\log s}{L}\, f(s)^k.   \tag{10}
```

In fact the first $j$ visited rewards are at most $j$ in total, with no further reward unless the path follows the specified children. At $r$ use the first step of the path and Jensen; for the second moment use $(1+x)^2\le 2+2x^2$. This argument includes $r\le e^t$.

For fixed multipliers, write $r=ms+1$ and impose just $r,p$ prime. When $s\le X^{.2}$, the ordinary two-form sieve in $m$ gives

```math
\ll \frac X{a s L^2}(\log L)^{O_k(1)}
```

choices: the bad primes divide $s a b(a+b)$, with $s$ prime. The earlier dyadic bounds give
$\sum_{s\le X^{.2}}(\log s)f(s)^k/s\ll L$.
Otherwise fix a dyad with $s\asymp Q$, and set $M=X/(aQ)$; the cofactor restriction ensures $M\ge B/4$, and $m\in[M/4,4M]$. Indeed $m=(p-b-a)/(as)$, with $a,b$ polylogarithmic. The bound (8), the previous-dyad moment of $f(s)$ and $f(s)^k\ll_k L^{2k}$ on exceptional labels give, before normalizing by the root count, a cost at most

```math
\ll_k \frac{X(\log L)^{C_1}}{a L^2 \log M}
                              +\frac Xa L^{-100}.
```

Here $s\le X$ and the dyadic bound concerns only completed dyads. For each prefix, $\sum_Q1/\log M\ll\log L$. Summing over prefixes with weight $1/a$ and dividing by the root count proves (9). This closes the induction in (4), with no appeal to a bound for the longest chain.

### 5. Keeping the labels of large vertices apart

Use ordinary dyadic cells of prime values $(y,2y]$, and put $w=\log y$. The following statement is uniform for all sufficiently large $w$. One can select edges from every parent in this cell such that, writing $\Pr$ for a uniform parent in the cell,

```math
\begin{split}
 \Pr\{q\text{ is selected}\}&\le C_2/q,\\
 \Pr\{q,r\text{ are both selected}\}&\le C_2/(qr)\qquad(q\ne r),\\
 \mathbb E\sum_{\substack{q\mid p-1\\q\ \mathrm{not\ selected}}}
                    \frac{\log q}{\log p}&\ll w^{-1/2}.           \tag{11}
 \end{split}
```

All constants are absolute. We use the following rule: delete any child failing its one-label probability bound **before** selection, and for every pair failing its original joint bound delete the smaller member. These are simultaneous decisions using the original cell.

Here are the estimates. For a single label $s=q$ or product $s=qr\le (2y)$ of two distinct primes, the probability of $s\mid p-1$ is $\ll1/s$ if $s\le y^{.2}$ by F (5). On larger dyads with $M=y/Q\ge w^A$ apply the one-form conclusion of §3, also to composite $s$. In each dyad the exceptional label products have total incidence probability $O(w^{-20k-199})$, by the trivial integer count; each product arises from at most one unordered pair. All other products have the required bound after increasing $C_2$.

The remaining labels have $p-1=ms$ with $m\le 2 w^A$, and the number of roots counted with either kind of representation has proportion $\ll w^{-1}(\log w)^{O(1)}$. This was proved in §4 for the single case (or use F, §3). For pairs take $r\le q$; then $q\gg y^{.49}$. For fixed $m,r$, apply F (5) in $q$ to $q,mrq+1$, with cost
$\ll y(m/\varphi(m))^2/(mrw^2)$.
Sum over $m$ and $r\le\sqrt{2y}$ by Mertens and the bounded mean of the bad-prime factor. This proves (11). In fact the argument bounds the probability of any deletion by $O(w^{-1/2})$.

For a floor $t$ at a cell boundary in log coordinates, retain the root and follow the selected edges while log size stays above $t$. Let $b_t(p)$ be the probability that a mass path takes a deleted edge to a prime of log size **above** $t$ before the first visit to log size at most $t$ or death. This function vanishes for $\log p\le t$. Its defect $|b_t-P_0 b_t|$ is at most the sum of the deleted weights at $p$, since the path can only differ on its first edge. By (11) it satisfies (5) for any fixed $\epsilon_0>0$ once $t$ is sufficiently large. Equation (6) gives

```math
\mathbb E_X b_t=o(1)
                           \quad(t\to\infty,\ t/L\to0).           \tag{12}
```

Indeed $r_0$ can be made arbitrarily small before taking the limit.

We next bound coincident labels in the selected tree. It is enough here to work at dyadic $X$. For any fixed prime $q>e^t$, let $R_H(q)$ sum $1/p$ over all upward selected chains from $q$ ending at primes $p$ of log size at most $H$, including $1/q$ if applicable. We have for some fixed $C_3$

```math
R_H(q)\ll H^{C_3}/q,\qquad H\ge t .         \tag{13}
```

In fact, from a vertex $v$, all possible parents in a cell of lower log endpoint $w$ have total reciprocal weight at most $C/(vw)$ by the first part of (11). Parent cells are strictly increasing along the chain, since $p\ge2v+1$. For each increasing sequence of cells iterate that bound; summing gives an upper bound
$q^{-1}\prod_{t\le w\le H}(1+C/w)$.
Here $w$ is spaced by $\log2$. The bound applies as well with all smaller-side restrictions on a selection forgotten, as long as the individual cell tests are kept.

At a given fork cell of lower log $w$, fix two upward arms from $q$ to distinct children $a,c$. The sum of $1/v$ over eligible forks $v$ in that cell is $\ll1/(wac)$ by (11). All upward trunks to roots of log size $\le H=L+2$ now cost at most another $O(H^{C_3})$ times this, by (13). Sum over the two arms independently as an upper bound, using (13) twice. Summing the cells and converting the reciprocal root bound to uniform roots gives, for the selected count $Z_q$,

```math
\mathbb E_X Z_q(Z_q-1)\ll L^{C_4}/q^2          \tag{14}
```

with an absolute $C_4$. This includes forks at the root and zero-length arms. Counting arms independently only enlarges the count: the two occurrences have a unique first separation and neither can be an ancestor of the other. No independence of primes is presumed.

### 6. Proof of the order bounds

We first show that a random path usually cannot jump over a sufficiently broad band. Let $B_0>2$ be a large fixed constant, and consider the probability $f(p)$ that a path which starts with $\log p>B_0t$ fails to visit any log size in $(t,B_0t]$. Define $f$ to be zero on the entire lower region $\log p\le B_0t$. For a higher root its defect is exactly

```math
1-P_0 1+\sum_{\substack{q\mid p-1\\\log q\le t}}
                                      \frac{\log q}{\log p}.
```

Its mean (including any lower roots on the first dyad) is $\ll t/L$ by F (16), F (5) on $q\le e^t$ and Mertens. Hence (5) holds with $t_0=B_0t$ and a prescribed small $\epsilon_0$ by taking $B_0$ large. Equations (5)–(6) with $S r_0<1/10$ show that with probability tending to one over the root the path hits this band with conditional probability at least $3/4$, whenever $t\to\infty,\ t/L\to0$.

Take $t$ just above $(C_4+3)T$, rounded to a cell boundary. By (12), with probability tending to one, a path hits the band on retained edges with conditional probability at least $1/2$. By (14) and summation over $q>e^t$, with probability tending to one there are no repeated labels above the cutoff in the selected tree. Each retained band vertex has path probability at most $B_0t/L$. Thus $D(p)\ge L/(2B_0t)$ with probability tending to one.

For the upper bound instead take $t=T/2$. There are at most $e^t$ small labels and all other labels are counted by $C_t$, which by (3)–(4) is $O(L/T)$ with probability tending to one, and in expectation. This proves (1), initially for dyadic roots. The assertion on arbitrary real intervals follows from covering them by two dyads and using the prime number theorem. This completes the part of the proof not requiring P.

### 7. The leading constant under P

We include details of the passage from the two sampled path estimates to an unrestricted vertex count. **Assume P in this section only.** In the notation of W, §3, for a uniform prime $v\in(y,2y]$, $M=\log y,\ u=\log M$, and $j=1,2$, the input is

```math
\sum_{(q_1,\ldots,q_j)}
              \left|\Pr\left\{\prod_{i=1}^j q_i\mid v-1\right\}
                                  -\frac1{\prod_{i=1}^j q_i}\right|
                          \ll u^{-7}.                        \tag{15}
```

Use ordered distinct primes with $\log q_i\ge2M u^{-6}$ and $\sum\log q_i\le M(1-2u^{-6})$. We take the estimate for all real $y$; its harmonic version within a cell follows by partial summation as in W. We use dyadic $X$ at first.

For a single path stopped just below a log cutoff $t\asymp T$ at a cell boundary, the sequence of visited cells, with an initial root at $L$, differs in total variation by $O((\log t)^{-5})$ from this model: the log sizes visited below the root form a Poisson process on $(t,L)$ with intensity $da/a$, recorded by cells. This is W, §3, (8). It applies to our distinct children since the local comparison there uses the first occurrence of each prime, discarding extra copies in the error. The comparison concerns *cells*, not a history in which the parent prime's exact name has already been disclosed. At each replacement, ideal past and cell are fixed, and the current parent name is still averaged in the cell.

In the ideal model the reward $A_t$, now evaluated at continuous log sizes, has

```math
\mathbb E A_t=\frac tL+\int_t^L\frac{t}{a}\frac{da}{a}
                              =1,\qquad
             \operatorname{Var} A_t=\int_t^L\frac{t^2}{a^2}\frac{da}{a}
                              \le1/2 .
```

Rounding a log size within a cell of width $\log 2$ changes its reward by a relative $O(1/t)$, including at the root. Use a maximal coupling of the two recorded cell sequences and Cauchy on failure, with (4) for the arithmetic second moment. We obtain

```math
\mathbb E_X g_t=1+O((\log T)^{-5/2}),\qquad
    \mathbb E_X |g_t-1|\ll(\log T)^{-5/2},                  \tag{16}
```

the second estimate using concentration in (4) to replace the mean. This step needs more than comparison in total variation for stopped paths: the reward is not bounded uniformly in the cutoff.

For the lower estimate take $t$ to be $T+100\log T$ rounded up to a cell boundary. We recall the sharper selection in W, §5. For a parent of lower cell log $M$, keep children meeting the single range in (15) and the upper bound $(1+1/u)/q$ on their divisibility probability. Test pairs in the pair range with bound $2/(qr)$, deleting the smaller child on failure of the range or bound. At nonroot cells these tests use harmonic prime probabilities, and at the root they use its actual distribution. As in W one can insist on multiplicity one.
The probability that the path loses any such edge before stopping is $O((\log t)^{-5})$. Indeed the expected log mass lost locally is $O(u^{-6})$ by (15): multiply a single upper-bound violation by $1+u$ times its discrepancy, and a pair violation by twice its discrepancy. For excluded pairs near the sum boundary the larger weight is at least $1/3$; the lost smaller weight is at most three times the product. The sum of the products omitted by the inner pair range is $O(u^{-6})$ in expectation by nonnegativity, subtracting both the diagonal and retained distinct-child masses as in W, §3. The single-path replacement, charging up to the first failed edge, sums the local errors by (8) of W. No fixed depth limit is required: truncate at finite depth and use the ideal marginal intensity before passing to the limit.

We also need the pair estimate with arbitrary depth. For a label $q>e^t$, $v=\log q$, the sum of reciprocal endpoint weights on all its retained upward arms excluding the special root is at most

```math
\frac{H}{qv}\left(\frac{\log H}{\log v}\right)^4
                   \quad(v\le H\le L+O(1))                    \tag{17}
```

up to an absolute factor, by W (10). This argument has no depth cutoff: in the descending induction, $f(a)=(\log H/\log a)^4$ provides an allowance $1+4/\log a$ in the integral of $- (f(a)/a)'$ for the local $1+1/\log M$ and $O(1/M)$ cell errors. Use $H$ at cell boundaries. For a fork at a nonroot prime $p'$ of log size in the cell starting at $M$, all trunks from the root cost $O(T^4 L/(p'M))$ by the root single-label bound and (17). For any two distinct fork children $a,c$, the sum of $1/p'$ over eligible forks in that cell is $O(1/(Mac))$ by the pair test. The two arm sums cost at most $O(T^4 M/(qv))$ each by (17). A root fork uses just the pair test and the two arms. As in W (11) this gives, for counts in this sharper tree,

```math
\mathbb E_X Z_q(Z_q-1)
                      \ll T^{12}\frac{L^2}{(qv)^2}.
```

The count applies to every depth at once by the arm sums; equivalently one can pass up through finite depth limits in this estimate. Thus the expected number of excess occurrences for labels above $e^t$, multiplied by $t/L$, is $O(T^{12}Le^{-t}/t)$.

The expected reward of the part of the tree missed by deleting edges is $O((\log T)^{-5/2})$, again by (4) and Cauchy on the event of losing an edge. Therefore (3), (16) and the excess estimate give

```math
\mathbb E_X (1-TD(p)/L)_+\ll (\log T)^{-5/2};
```

the change from $t$ to $T$ costs only $O((\log T)/T)$. For the opposite side use $t=T-100\log T$ rounded down, and count all small labels trivially by $e^t$. Apply (3), (16) without any pruning. This proves (2). Again two dyads suffice, since their normalizations change by a relative $O(1/L)$.

[F]: contraction-of-logarithmic-prime-averages.md
[W]: the-prime-mass-of-a-long-totient-word.md
[P]: https://github.com/plasma-ai/erdos-408/blob/8ff35f2226e581306b082f30f383afe92e04b4a2/paper/totient_iterates.tex#L123-L233
[FKL]: https://arxiv.org/pdf/0904.0473#page=3
