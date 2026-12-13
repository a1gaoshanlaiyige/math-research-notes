# Two first failures in the same multiplicative window
## Full parking order in fixed logarithmic windows, with a uniform narrowing bound

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** 本文同时问两件事：约数的两个子集第一次出现等和，及一个约数第一次等于其他不同约数之和。我们沿素数从小到大加入一个整数的素数幂部分。两个门槛都落在 $(y,y^{1+\lambda}]$ 的密度，对每个固定正 $\lambda$ 都达到停车上界的量级，连 $(\log\log y)^{-3/2}$ 也不损失。把窗口一直缩到 $(y,(1+\epsilon)y]$，仍有对数幂下界。两种门槛不要求在同一个素数处。关键是允许左边取小核的**一块约数**，而不必使用整个小核。

### 1. The window law

A positive integer is **dissociated** if all sums over subsets of its divisors are distinct, and **represented** if one positive divisor equals a sum of distinct other positive divisors. In the latter definition the target need not be the integer itself. Let $n_{\le t}$ denote the part of $n$ supported at primes at most $t$, with full exponents. Set
$$
 R(n)=\inf\{t:n_{\le t}\text{ is not dissociated}\},\qquad
 R'(n)=\inf\{t:n_{\le t}\text{ is represented}\},
$$
with the empty infimum infinite. Thus $R\le R'$. These are the two obstructions of [Benkoski and Erdős, pp. 619–620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=3), measured at their first appearance. Write $\mathcal V$ for their **second** primitive sequence: represented positive integers with no represented proper divisor.

Let $s=\log y$, $w=\log s$, $\alpha=(1+\log\log 2)/\log2$ and
$$
                  H(y)=s^\alpha w^{-3/2},\qquad D(y)=H(y)/s .
$$
All logarithms are natural except for explicit bases. Throughout, probabilities on integers can be taken in natural density, or in relative natural density among odd squarefree integers.

**Theorem.** Fix $\lambda>0$. There is an integer $M>0$ such that, uniformly for $\lambda\le u\le s$ and all sufficiently large $y$,
$$
       D(y)(u/s)^M
           \ll \mathbb P\{y<R\le R'\le ye^u\}
           \ll D(y)\,u/s .                                           \tag{1}
$$
In particular, for every fixed $\delta>0$,
$$
                  \mathbb P\{y<R\le R'\le y^{1+\delta}\}
                                      \asymp_\delta D(y).             \tag{2}
$$
No equality of the two first primes is asserted, nor matching exponents of $u/s$ as it tends to zero.

One may prescribe $\gamma,\eta>0$, an integer $j_0\ge1$ and finitely many excluded primes in the lower bound. More precisely, this bound still holds requiring the entire part $N=n_{\le ye^u}$ to be odd, squarefree, avoiding the excluded primes, and to satisfy
$$
                N_{\le y}\le y^\gamma,\qquad \sigma(N)/N<1+\eta .
$$
Here $\sigma$ is the sum of divisors. It has at most $M$ primes in the window, and **each** $m\in\mathcal V$ dividing $N$ has at least $j_0$ primes in the window. For suitable $c>0$, every such $m$ and each of its primes $p>y$ have the following properties:

* The least support size of a nonzero signed relation modulo $p$, with coefficients in $\{0,1,-1\}$ on the divisors of $m/p$, lies in $[cs,c^{-1}s]$.
* In every representation on $m$, at least $cs$ divisors of $m/p$ occur on the right and at least $cs$ are unused on either side.

With these additional conditions on $m$ and its prime factors, for some fixed $J$ we obtain
$$
        \sum_{\substack{m\in\mathcal V,\ m\le y^{2M+\gamma}\\
                         y<P^+(m)\le ye^u}}\frac1m
                   \gg H(y)(u/s)^M w^{-J},                           \tag{3}
$$
where $P^+$ denotes the largest prime factor. All constants, including $M,J$, can depend on the fixed data.

We use four companion proofs: [the parking upper bound][P] (P), [parking and one divisor][S] (S), [the narrow-window prime estimate][W] (W), and [one divisor against a sum of other divisors][V] (V). W treats shrinking windows with a growing number of required large primes. Here the required number is fixed. It is the **range of allowed scales** in S and the **prime count** in W together that give (1). The support assertions follow by the deletion argument of W, which we include in this bounded-column case. The only elementary prime estimates used besides those proofs are [Mertens's estimates with error, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3).

### 2. The upper bound

A primitive represented divisor $m$ with $P^+(m)>y$ and $\tau(m)\le s/10$ costs at most $O(y^{-1/2})$ in density by [V, (4)], where $\tau$ denotes the divisor count. Otherwise $v=n_{\le ye^u}$ has $\tau(v)>s/10$, $v_{\le y}$ dissociated, and a prime in $(y,ye^u]$. The finite-prime laws [P, §5] bound the density of each $v$ by $O(1/(vs))$. We have
$$
  \sum_{\substack{v=v_{\le ye^u},\ v_{\le y}\ \mathrm{dissociated}\\
         \tau(v)>s/10,\ P^+(v)>y}}\frac1v\ll H(y)\,u/s .              \tag{4}
$$
In fact split off $t$, the full part on primes in the window. The proof of [P, §3, (5)] on the smaller primes gives a bound $O(H(y)\tau(t)^B)$ for their reciprocal mass, for some fixed $B$. To see the dependence, use the same maximum-barrier estimate [P, (4)] with terminal allowance $\lceil 2+\log_2 10+\log_2(\tau(t)\tau(D_0))\rceil$, where $D_0$ is the powerful part below $y$. All costs exponential in the allowance are bounded by a power of $\tau(t)\tau(D_0)$; the sum over $D_0$ still converges. Finally
$$
     \sum_{\substack{t>1\\p\mid t\Rightarrow y<p\le ye^u}}
        \tau(t)^B/t
      \le \exp\left(C_B\sum_{y<p\le ye^u}1/p\right)-1
      \ll_{B,\lambda}u/s ,
$$
by Mertens since $u\ge\lambda$. This proves (4) and the upper bound. The relevant densities exist by finite-prime truncation. For (2) when $\delta>1$, use [P, (2)] to bound $\mathbb P\{y<R<\infty\}$.

### 3. Choosing the target and the right-hand scales

For the lower bound we may reduce $u$ to $\min(u,s/1000)$ since this changes $u/s$ by at most a constant factor. We will prescribe **no** further primes up to the original endpoint.

Use the cores $b$ and separated sets $\mathcal T_*$ from [S, §§2–4, (2), (4)–(9)]. Choose their starting constant $C$ sufficiently large to exclude the prescribed primes and guarantee $\sigma(b)/b<1+\eta/2$; indeed at most $j$ primes occur in bin $j$ and each exceeds $\exp(C2^{j-1})$. Take $k$ maximal with $C_0 C 2^k\le a s$ for a sufficiently small fixed
$$
                  0<a<\min(\gamma,1/2000,2^{-j_0}/20).
$$
We use $C_0 C\ge1$. Thus the cores are odd squarefree, dissociated and satisfy
$$
 \sum_b1/b\gg H(y),\qquad
    2^k\asymp s,\qquad \omega(b)=k,\qquad b\le y^a,\qquad
 \#\mathcal T_*\gg s,\quad y^{a'}\le T\le b\quad(T\in\mathcal T_*),   \tag{5}
$$
with a fixed $a'>0$. Here $\omega$ counts distinct prime factors. The logs of the scales are separated by at least nine.

Fix $\xi=\min(.001,\lambda/100)$. For each $T\in\mathcal T_*$ the random divisor subset sum $s(T)$ of [S, (6)] can be chosen to satisfy
$$
        T\le s(T)\le(1+\xi)T,
$$
while retaining the two small-ball estimates [S, (7), (9)], with altered fixed constants. Indeed set to zero a fixed number, depending on $\xi$, of the largest bits indexed by scales below $T$ (or all such bits if fewer). The geometric tail gives the required bound since the entire modular block has sum $o(T)$ by [S, §4]. Conditioning on these bits costs at most a constant in the real estimate, and the modular block is unchanged.

We shall seek prime tuples satisfying
$$
                      A q_0=\sum_{i=1}^L s(T_i)q_i                    \tag{6}
$$
for a divisor $A$ of $b$ from $\mathcal T_*$, with independent choices of the sums, even at repeated scales. Let $L_0\ge10000$ be any sufficiently large fixed integer, to meet the conditions of §4 and $L_0>10/\xi$. All lower requirements on $L_0$ depend on (5), the small-ball constants and fixed data, not on an eventual upper bound for $L$. We will have $L_0\le L\le L_1$ for another fixed $L_1$.

**Wide case, $u\ge u_0$.** Take $L=L_0$ and $u_0$ a sufficiently large constant compared to $1+\log L_0$. Some interval of length $u/8$ in log scale contains $\gg u$ members of $\mathcal T_*$, by (5). Let $A$ be the largest of these and choose each $T_i$ freely among these members. Use all powers of two $P$ in $[ye^{u/8},ye^{u/4}]$. Use the intervals
$$
        LP\le q_0\le1.05LP,\qquad
       PA/T_i\le q_i\le1.01 PA/T_i .                               \tag{7}
$$
They lie in the window. There are $\gg u^{L+1}$ disjoint boxes: the zeroth intervals distinguish the powers of two and the other scales are separated by log distance at least nine.

**Bounded case, $\lambda\le u<u_0$.** There are $T<A$ in $\mathcal T_*$ with
$2L_0\le A/T\le C_*$ for some fixed $C_*$. Indeed take pairs at a fixed distance $h$ in the sorted list, with $9h\ge\log(2L_0)$. The sum of all such log gaps is at most $h\log b$, so at least one gap is bounded. Take $L$ the nearest integer to $A/T$ and all $T_i=T$. With $Y=ye^{4\xi}$ use the single box
$$
     (1-2\xi)Y\le q_0\le(1+5\xi)Y,\qquad
                           Y\le q_i\le(1+\xi)Y .                     \tag{8}
$$
This lies in the window. For any real choices of the last $L$ coordinates in their intervals, (6) puts $q_0$ strictly inside its interval: $|LT/A-1|<\xi/10$. A single box here is still $\gg u^{L+1}$ boxes with a constant depending only on the fixed data.

### 4. Price of a box

Write $d=L+1$, $Z_i=PA/T_i$ in (7) and $Z_i=Y$ in (8), and put $P=Y$ when using (8). Write $V=P\prod_{i=1}^L Z_i$. In the second case $Z_iT_i\asymp PA$ as well. We claim that each box supplies
$$
                    \gg V/s^d                                      \tag{9}
$$
ordered tuples of **distinct** primes solving (6) for some choice of the sums.

Put $s_i=s(T_i)$. Retain rows $(-A,s_1,\ldots,s_L)$ for which $\sum_i s_i$ is odd and at least $L/4$ of the positive entries are nonzero modulo every prime. This has probability at least $1/4$ for $L_0$ sufficiently large by [W, §4]: the bit at 1 gives fair parity, the individual divisibility bound is $\min(1/2,C_2 m^{-c_2})$ at every modulus $2\le m\le b^3$, and the coordinates are independent before retention.

A retained row has $\gg V/(AP s^d)$ prime solutions. In (7) this is exactly [W, §§2–3], with $A$ as its left coefficient. In (8) the same proof applies with the following rescaling. Use all prime sums normalized by $Y$, with macroscopic intervals $[1-2\xi,1+5\xi]$ and $[1,1+\xi]$, in place of $[1,1+h_i]$. Take the arc variable $\theta=a_0/q+t/(AY)$ and slopes $-1,s_i/A$. Their absolute values are between fixed positive constants; the slope magnitudes are allowed to be below one. Consequently dividing by a slope in the Dirichlet approximation still bounds the scaled error by $O_{\xi,L_1}(y^{.005})$ for denominators $<y^{.005}$; the estimates [W, (5)–(6)] and both truncations remain valid with fixed implied constants. The series is unchanged in form with coefficients $-A,s_i$ and retains its positive lower bound. The new singular integral is $\xi^L$ by integrating in the zeroth coordinate, using the strict inclusion after (8). This proves the asserted one-row bound for both boxes.

For two distinct retained rows from the same box use the notation of [S, §5], namely $\rho=\max_i|s_i-s'_i|/T_i$, $G$ the gcd of the two-row minors, and $F$ the absolute product of all nonzero minors avoiding the zeroth column. Call the pair exceptional if deleting two positive columns leaves rank below two on the positive columns. The proofs [S, (13)–(14)] apply verbatim with the common first entry $-A$ instead of $-b$: all minors are still $\le b^3$, the first row is primitive, and the last columns have the same estimates. With indicators of distinct retained rows, $\mathbb E G^4,\ \mathbb E\rho^{-4},\ \mathbb E(F/\varphi(F))^{2d}$ are bounded; the exceptional probability is $O(b^{-c})$. We may require coincidence probability $\le y^{-5}$: by the congruence estimate modulo $b^3$ it is at most $(C_2 b^{-3c_2})^L$, and $b\ge y^{a'}$.

The two-row bound without sieving is $O(VG/(A^2P^2\rho))$. For nonexceptional pairs a further factor $O(s^{-d}(F/\varphi(F))^d)$ applies for prime solutions. Indeed use the projected grid of [V, §5] as in [S, §5]: solving in columns $0,j$ maximizing $|s_j-s'_j|/T_j$ has determinant magnitude $\Delta=A|s_j-s_j'|$, and $Z_jT_j\asymp PA$. Grid progressions at squarefree moduli $m\le b$ have step $m\Delta$ with $\Delta\ll b^2$ and relative counting error $O(m\Delta/P)$ since all free lengths are $\gg P$. This costs $O(b^4/P)$ in the sieve expansion, negligible compared with $s^{-d}$ because $b\le y^a$, $P\ge y$ and $d$ is bounded. Use the same fixed sifting parameter as there; $\log b\asymp s$. The primes counted in (7) and (8) are above the sifting limit. For a single row the unsieved bound is $O(V/(AP))$ by the same projection onto the last $L$ coordinates.

For a prime tuple $q$ let $Z(q)$ be the probability of a retained row solving (6). We have proved
$$
 \sum_q Z(q)\gg \frac{V}{AP s^d},\qquad
 \sum_q Z(q)^2\ll\frac{V}{A^2P^2s^d}.
$$
For the second estimate use Hölder with exponents $4,4,2$ on $G,\rho^{-1}$ and the exceptional-prime factor $(F/\varphi(F))^d$, or the exceptional-pair indicator when using the unsieved bound. Equal rows cost $O(y^{-5} V/(AP))$, which is negligible. Cauchy–Schwarz now yields (9), as repetitions cost $O(V/P)$ even among integer points.

### 5. Reading the first failures

For a tuple counted in (9) take $N=b\prod_{i=0}^L q_i$. All terms in (6) expand into distinct divisors on the right and none equals $Aq_0$, since each column has a private prime and uses distinct divisors of $b$. The core is determined by $N$ as $N_{\le y}$; choose the scales and boxes once per core as in §3. Thus a product has multiplicity at most $d!$ as boxes for the same core are disjoint. Each tuple has reciprocal product $\gg1/(bV)$. Summing over the boxes and then (5), with $M=L_1+1$ enlarged to an integer, yields
$$
                      \sum_{\text{distinct }N}1/N
                             \gg H(y)(u/s)^M.                        \tag{10}
$$
The bound also holds if $u$ in the right side is restored to its original value. The prime support restrictions on $N$ are automatic, and the extra primes contribute at most $(1+1/y)^M$ to $\sigma(N)/N$.

The right side of (10) is bounded below by a fixed negative power of $s$. Thus we may make the following deletions as in [W, §6]. Products admitting a primitive represented divisor $m$ with $\tau(m)\le s/10$ cost $O(sy^{-1/2})$ by [V, (4)] and the Euler product up to $y^2$ for the cofactor, since the core is dissociated. Thereafter
$$
           s/10<\tau(m)\le2^{k+M}\le 2^M as .
$$
As $2^k\le as$, our choice of $a$ forces at least $j_0$ primes above $y$ in $m$.

For $p>y$ dividing $N$ and $v\mid N/p$, test all expressions
$$
 \sum_{r\mid v} e_r r,\quad e_r\in\{0,\pm1\},\qquad
 \sigma(v)-\sum_{r\mid v} a_r r,\quad a_r\in\{0,1,2\},
$$
with at most $c_0s$ nonzero coefficients in each displayed sum. Discard $N$ if any tested expression is nonzero and divisible by $p$. For each $v$ the number of tests is at most $y^{1/3}$ by $\tau(v)\le2^M as$ and $\binom{n}{j}\le(en/j)^j$, choosing $c_0$ sufficiently small. Every nonzero expression is bounded by $\sigma(v)\le y^{2(2M+\gamma)}$ and therefore allows only $O(1)$ such primes. Summing over $v$ and the remaining cofactor with primes up to $y^2$ gives cost $O(s^2 y^{-2/3})$.

Now a short signed relation modulo $p$ on divisors of $m/p$ cannot hold even with integer sum zero. Otherwise take a minimal nonempty zero subsum. A window prime must divide some but not all of its terms, since otherwise a common factor can be removed, giving a signed relation on the dissociated core. The terms without this prime give a forbidden nonzero multiple of it. In every representation, the signed subtotal without $p$ is nonzero by minimality of $m$ and is divisible by $p$. The first test forces at least $c_0s-1$ right-hand terms there. The second test forces at least $c_0s-1$ unused terms there by subtracting unused divisors and twice the target, if present, from $\sigma(m/p)$. The same subtotal gives the matching upper support bound by $\tau(m)=O(s)$.

For each surviving $N$, prescribe that $n_{\le ye^u}=N$ at the original endpoint. The disjoint event has probability $\asymp1/(Ns)$ under either convention by [P, §5]. The smaller core is dissociated and $N$ is represented. This proves (1) with all asserted restrictions, and then (2). To prove (3) choose one $m$ dividing each $N$. We have $\omega(m)\ge k-O(1)$ while $\omega(N)\le k+M$. Thus as in [S, §6] the reciprocal cofactor cost is $O(w^J)$ for a fixed $J$ by Mertens. This proves (3) and completes the argument.

[P]: parking-upper-bound.md
[S]: parking-and-one-divisor.md
[W]: a-narrow-window-for-a-single-divisor.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
