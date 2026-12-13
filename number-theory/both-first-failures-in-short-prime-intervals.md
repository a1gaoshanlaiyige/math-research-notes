# Both first failures in short prime intervals
## A dissociated integer with a balanced high-multiplicity certificate

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**导读。** 把整数按素数从小到大分解。第一次有两个不同的约数子集等和，第一次有一个约数等于其余某些不同约数之和，这两件事能否一起挤进很短的素数区间？本文在任意长度至少 $y^{3/5+\epsilon}$ 的区间 $(y,y+X]$ 上给出下界。关键不在于先让较弱的等和发生。我们先构造一个两种现象都**没有**的核，却在允许大重数时存在精确等式。把重数拆成互补的零一列，乘上区间内不同的素数，得到对所有素数同时平移不变的方程。短区间素数部分明确依赖已有解析估计。本文不声称两个门槛在同一个素数处，也不声称关于窗口宽度的幂最优。

### 1. Results

Say that $B$ is **dissociated** if the sums over all subsets of its positive divisors are distinct; call it **represented** if one divisor equals the sum of a set of distinct other divisors. These are property P and failure of property P', respectively, of [Benkoski and Erdős, pp. 619–620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=3). The primitive represented numbers, minimal for divisibility, form their second sequence $\mathcal V$. For each integer $n$ let $n_{\le t}$ be its full part on primes up to $t$, and let $R(n),R'(n)$ be the first primes at which $n_{\le t}$ ceases to be dissociated, respectively becomes represented. Absent such a prime put the corresponding threshold equal to infinity. Thus $R\le R'$.

Write $s=\log y,\ w=\log s$,
$$
             \alpha=\frac{1+\log\log 2}{\log 2},\qquad
             H(y)=s^\alpha w^{-3/2},\qquad D(y)=H(y)/s.
$$
All logarithms are natural unless indicated otherwise. Fix $\epsilon,\eta,\gamma>0$, a finite set of forbidden primes, and $j_0\ge1$. Assume
$$
                       y^{3/5+\epsilon}\le X\le y.                   \tag{1}
$$

**Theorem.** There are fixed positive integers $d,J$ such that for all sufficiently large $y$, there is a family of odd squarefree dissociated integers $B\le y^\gamma$ with
$$
                     \sum_B 1/B\gg H(y)                             \tag{2}
$$
having the following property. For **each** such $B$, at least a fixed positive proportion of the $d$-subsets of primes in $(y,y+X]$ give a represented integer
$$
                       N=B\prod_{i=0}^{d-1}q_i .
$$
We may require that $B\le y^{1/1000}$, that $N$ avoids the forbidden primes and satisfies $\sigma(N)/N<1+\eta$, and that every divisibility-minimal failure of either property dividing $N$ uses at least $j_0$ of the new primes. For every $m\in\mathcal V$ dividing $N$ and every new prime $p\mid m$, **each** representation uses $\gg s$ summands prime to $p$ and leaves $\gg s$ divisors prime to $p$ unused. Here $\sigma$ denotes the divisor sum. Moreover
$$
 \begin{split}
   \mathbb P\{y<R\le R'\le y+X\}&\gg D(y)
                              \left(\frac{X}{ys}\right)^d,\\
   \sum_{\substack{m\in\mathcal V,\ m\le y^{2d+\gamma}\\
                             y<P^+(m)\le y+X}}\frac1m
         &\gg H(y)w^{-J}\left(\frac{X}{ys}\right)^d .                \tag{3}
 \end{split}
$$
Here $P^+$ is largest prime factor. The first estimate holds in natural density or relative natural density on the odd squarefree integers. The second can use only the indicated primitive divisors of the products $N$, in particular odd squarefree numbers avoiding the forbidden primes. The constants do not depend on $X$ or $y$. The family in (2) works for **all** lengths in (1), with the subsets tested at each length.

The companion [joint-window law][J] concerns fixed ratios and larger windows. For the new short-window estimate we use the following published or preprint inputs, with their precise roles described below:

* [Matomäki, Pandey, Pliego, Teräväinen and Wang, Corollary 1.3, (1.6)–(1.7)](https://arxiv.org/pdf/2610.09567#page=2) in degree one;
* [Thorner and Zaman, §1.2, p. 3](https://arxiv.org/pdf/2108.10878#page=3) on primes in short intervals and small progressions.

Using [Matomäki, Shao, Tao and Teräväinen, Corollary 1.3(ii)](https://arxiv.org/pdf/2204.03754#page=4) in place of the first input gives the same conclusions with $5/8$ in place of $3/5$. We do not reprove these analytic inputs. We refer to the companion proofs [parking and one divisor][S], [the narrow-window estimate][W], [one divisor against a sum][V] and [the forced prime core][F] by the letters S, W, V and F.

### 2. A prime estimate with coefficients of power size

Set $I=(y,y+X]$, $e(t)=\exp(2\pi i t)$ and
$$
        S(\theta)=X^{-1}\sum_{p\in I}(\log p)e(\theta(p-y)).
$$
For each fixed $A>0$ we have
$$
 |S(\theta)|\ll s^{-A}\quad\text{unless}\quad
 \theta=a/r+\beta,\quad 1\le r\le s^{C_A},\quad
                       |\beta|\le s^{C_A}/X .                        \tag{4}
$$
In this section $p$ always runs over primes. For $X\le y^{1-\epsilon'}$ this is the cited degree-one estimate, taking $0<\epsilon'<\min(\epsilon/4,1/100)$; prime powers of exponent at least two cost $O(\sqrt y\,s^2/X)$. Integer endpoint changes cost $O(s/X)$, so real endpoints are harmless.

Here are the details for longer $X$ and the major-arc approximation we will use. In any interval of length $U\ge y^{7/12+1/200}$ inside $[y,2y]$, for $(a,r)=1$, $r\le s^C$ with fixed $C$, the weighted count in the residue class $a\bmod r$ is
$$
                 U/\varphi(r)+O_{C,K}(Us^{-K})                       \tag{5}
$$
for every fixed $K$, by the cited progression bound; $\varphi$ is Euler's totient. Modulus one follows from modulus two. If $X>y^{1-\epsilon'}$ and $S$ is larger than the bound in (4), partition $I$ into comparable intervals of length $\asymp y^{1-2\epsilon'}$. On at least one the normalized sum is as large. Thus we have $\theta=a/r+\beta$ with $r\le s^{C'}$ and $|\beta|\le s^{C'}y^{-1+2\epsilon'}$, using the first argument with a smaller fixed parameter if needed. For such frequencies subdivide instead into intervals of length $\asymp y^{1-3\epsilon'}$. The factor $e(\beta(p-y))$ varies by $O(s^{C'}y^{-\epsilon'})$ in each. Applying (5), summing the unit classes by the Ramanujan sum and then integrating gives
$$
 S(a/r+\beta)
  = e(-ay/r)\frac{\mu(r)}{\varphi(r)}
                   \int_0^1 e(X\beta v)\,dv+O_{C',K}(s^{-K})         \tag{6}
$$
for every fixed $K$; here $\mu$ is Möbius. The integral is $O((1+X|\beta|)^{-1})$, giving (4) throughout. For arbitrary $X$ in (1), (6) holds on the arcs of (4) with any fixed exponent there: subdivide into intervals of length $\asymp Xs^{-C_A-K-3}$ and use (5) with a sufficiently large error exponent. These lengths are still above the stated threshold.

**Prime lemma.** Let $d$ be fixed. Suppose $c_0=-D<0$, $c_i>0$ for $1\le i<d$ are integers satisfying
$$
       1\le D\le y^{1/1000},\qquad \sum_i c_i=0,\qquad c_i\asymp D
                                     \quad(i>0).
$$
Assume the positive indices contain three disjoint blocks each with gcd of its coefficients equal to one. Uniformly with fixed comparison constants, the number of ordered prime solutions
$$
                   q_i\in I,\qquad\sum_i c_i q_i=0
$$
is $\gg X^{d-1}/(D s^d)$, allowing repetitions at this stage.

*Proof.* Integrate $\prod_i S(c_i\theta)$ on the unit circle. The shifts by $y$ cancel identically. Take as major arcs the reduced fractions of denominator at most $s^K$, with radius $s^K/(DX)$, for a sufficiently large fixed $K$. They are disjoint for large $y$. For each block $U$ we have
$$
                    \int_0^1\prod_{i\in U}|S(c_i\theta)|^2d\theta
                             \ll s^{2|U|}/(DX).                       \tag{7}
$$
Indeed the integer differences $h_i$ must satisfy $\sum_{i\in U}c_i h_i=0$ with $|h_i|\le X$. Solve in one column $j$. The remaining coordinates satisfy one congruence modulo $c_j$, with exactly a $1/c_j$ proportion of residue tuples since the gcd on the block is one. As $X\ge c_j$, there are $O(X^{|U|-1}/c_j)$ choices; at each difference vector at most $O(X^{|U|})$ pairs suffice. The same estimate includes singleton blocks ($c_j=1$).

Off the major arcs at least one slot of the first block satisfies $|S(c_i\theta)|\ll s^{-3d}$. Otherwise (4) gives, for each member, a rational approximation to $\theta$ of denominator dividing $c_i r_i$ with $r_i\le s^{C_{3d}}$ and error $O(s^{C_{3d}}/(DX))$. These rationals must be identical since $X/D$ dominates every fixed power of $s$. The common reduced denominator divides $\prod r_i$ by the block gcd condition, putting $\theta$ on a major arc on choosing $K$ large. The trivial bound $|S|\ll1$ follows from (5). Use Cauchy–Schwarz and (7) for the other two blocks. The off-arc integral is $o(1/(DX))$. The factor $1/D$ in (7) is necessary here: a logarithmic saving by itself would not pay for the coefficient height.

On the arc $\theta=a/r+t/(DX)$ apply (6) with reduced denominators $r_i=r/\gcd(r,c_i)$. The phase prefactors cancel. The integrated errors are $o(1/(DX))$ by choosing their exponents after $K$. Extending the $t$-integral and the $r$-sum gives, after multiplication by $DX$, a main term
$$
 \int_{\mathbb R}\prod_{i=0}^{d-1}
                \left(\int_0^1 e((c_i/D)t v)\,dv\right)dt
 \ \prod_\ell\left(1+\frac{(-1)^{m_\ell}}{(\ell-1)^{m_\ell-1}}\right),
         \qquad m_\ell=\#\{i:\ell\nmid c_i\},                         \tag{8}
$$
where $\ell$ runs over primes. In fact the series is $\sum_r\varphi(r)\prod_i\mu(r_i)/\varphi(r_i)$; only squarefree $r$ contribute, giving the displayed factors. In (6) use the full rational $c_i a/r$ after reduction, without changing it by an integer, to keep the shifts consistent. We have $m_\ell\ge3$ by the three blocks and $m_2$ even by the zero sum. Thus the product is bounded below by a positive constant, and the absolute series with extra weight $\sqrt r$ is uniformly bounded. The integrand is $O((1+|t|)^{-d})$. This proves both extensions with uniform $o(1)$ errors. The integral equals one by Fourier inversion: solving in the zeroth slot gives the convex average of the other variables in $[0,1]$, in the interior almost everywhere. Hence the weighted integral is $\gg1/(DX)$. Removing the normalizations and logarithm weights proves the lemma.

### 3. A core with two alphabets of coefficients

The parameter order matters. We will choose a first number of new primes **before** making the initial prime bins very large. The next lemma provides estimates in which that is possible.

Let $C$ be sufficiently large, $k$ sufficiently large depending on $C$, and set
$$
                  h=4\lfloor e^{C/1000}/4\rfloor.
$$
We use primes in bins $C2^{j-1}<\log p\le C2^j$ for $1\le j\le k$. There is a family of odd squarefree products $b$ of $k$ such primes with
$$
 \frac C2\,2^k<\log b\le C_0 C2^k,\qquad
               \sum_b1/b\gg_C (e\log2)^k/k^{3/2},                   \tag{9}
$$
where $C_0$ is absolute. The divisors of $b$ admit no nonzero signed relation with integral coefficients of magnitude at most $h$. Also $\sup_b\sigma(b)/b\to1$ as $C\to\infty$.

For each $b$ there is a set of $\gg 2^k$ divisors $T\le b/h$, with logs separated by at least $9C$. For each $T$ there is a set $\mathcal B_T$ of distinct smaller divisors including 1, with $\sum_{r\in\mathcal B_T}r\le T/100$. Put
$$
             U_g(T)=gT+\sum_{r\in\mathcal B_T}\epsilon_r r,
                                   \qquad g\in\{1,h\},                \tag{10}
$$
with independent digits uniform in $\{0,1\}$ for $g=1$, or in $[h/4,3h/4)\cap\mathbb Z$ for $g=h$. For absolute constants $c,C_1>0$ we have, writing $\beta_h=c,\ \beta_1=c/C$,
$$
 \begin{split}
  \max_z\Pr(U_g(T)\equiv z\bmod m)
       &\le\min(1/2,C_1m^{-\beta_g}) 
                                      &&(2\le m\le b^3),\\
  \sup_v\Pr(|U_g(T)-v|\le gT e^{-u})
       &\ll_C e^{-\beta_g u}          &&(0\le u\le\log b).
 \end{split}                                                         \tag{11}
$$
In particular the modular constant, not just the exponent, is independent of $C$ on the large alphabet.

*Proof.* We give the changes to [S, §§2–4] in detail. Use the occupancy law there, proportional to $\prod_j1/a_j!$ on the nonnegative bridges $h_j=j-\sum_{i\le j}a_i\ge0$, $h_k=0$, and sample primes independently with reciprocal weights in each bin. The results there give with arbitrarily high fixed probability, $t_j=1+\min(j,k-j)$,
$$
 h_j\le C_0 t_j^{2/3},\quad a_j\le C_0 t_j,\quad
           \sum_j a_j2^{-j}\le C_0,\quad
 \#\{(r,r'): r,r'\mid b,\ |\log(r/r')|\le C\}\le C_0 2^k,             \tag{12}
$$
and the log bounds of (9), with $C_0$ independent of $C$. The only change in (12) from [S, (2)] is that the allowed log difference is now $C$. Indeed at the last differing position the log of a prime in bin $j$ has probability $O(2^{-j})$ of lying in any interval of length $2C$, uniformly by [Mertens, Theorem 2](https://arxiv.org/pdf/math/0504289#page=3). Thus exactly the same sum $\ll 2^k(1+\sum_j\mathbb E\,2^{-h_j})$ applies, initially to divisor indices. As in S, repeats among primes cost $o_C(1)$ uniformly in $k$.

If the large-alphabet assertion fails on a squarefree product, take a minimal divisor $v$ where it fails and write $v=pv'$ with $p=P^+(v)$. Then $\tau(v)\le 2\log p/C$ by the prefix condition, where $\tau$ counts divisors. On $Z<p\le2Z$ the number of signed patterns for fixed $v'$ is at most $(2h+1)^{\tau(v)}\le(2Z)^{1/100}$. Each determines at most one $p$, since grouping by divisibility by $p$ gives two nonzero coefficients by minimality. By the parking deletion estimate [F, (9)] as applied in [S, §2], the probability of containing a fixed $v$ is at most $(1+\omega(v))(2/\log2)^{\omega(v)}/v$, with $\omega$ the number of prime factors without multiplicity. The extra weight in the numerator is at most a fixed power of $\log(2Z)$, since $\tau(v)=2^{\omega(v)}$. Summing over $v'$ costs $O(\log(2Z))$ in reciprocal weight by Mertens. Thus the total exclusion cost, summed on dyadic scales above $e^C$, tends to zero. The bound on $\sigma(b)/b$ follows from $\sum_{j\ge1} j e^{-C2^{j-1}}=o_C(1)$. As in [S, (4)], any surviving family of positive fixed probability satisfying (12) has the mass in (9).

Apply [S, §3] to the logs **divided by $C$**. There is a set $\mathcal T$ of $\gg2^k$ divisors, all using a prescribed last-bin prime, with logs separated by $9C$. At $\gg 2^k$ members $T$, uniformly for $u_* C\le u\le\log b$, there are $\gg u/C$ smaller $r\in\mathcal T$ with $\log(T/r)\le u/4$, where $u_*$ is absolute. This is the same disjoint-interval deletion argument as in S. Discard from the possible targets $T$ the at most one member exceeding $b/h$. For the remaining targets take $\mathcal B_T$ to consist of all smaller $r\in\mathcal T$ and all divisors of $b_{\le k-H_0}$, the product up to bin $k-H_0$. With $H_0$ a sufficiently large absolute constant the latter set has sum $\le \exp((C/16)2^k)$ by [S, (8)], whereas $T>\exp((C/2)2^k)$. This proves the size and disjointness assertions. For the real estimate condition on everything except the indicated $\gg u/C$ digits. The contribution at the largest different divisor $r$ separates sums by at least $r(1-g/(e^{9C}-1))>0.99r$, exceeding $2gT e^{-u}$ for $u\ge u_* C$. There are at least two choices per digit, and for the large alphabet at least $\exp(C/2000)$. This gives the second line of (11), including smaller $u$ by the implied constant.

For the modular estimate the bit or digit at 1 gives $1/2$ directly. For $\log m\ge C2^{J_0}$ we construct in the common small-divisor block a set of $\gg(\log m)/C$ terms whose sums with coefficients in $\{0,\ldots,h\}$ are all distinct modulo $m$. Here $J_0$ is sufficiently large **absolute**. This proves the required power estimates on conditioning outside that set. For $\log m<C2^{J_0}$ one obtains the same bounds by decreasing the absolute $c$: in the binary case use $1/2$, and in the other case use $1/m+2/h$ from the digit at 1. In particular $C_1$ need not grow with $C$.

For the construction put $j=\lfloor\log_2((\log m)/C)\rfloor$. When $j>k-J_0$ take all divisors of $b_{\le k-J_1}$ with $J_1$ a fixed sufficiently large constant after $J_0$. Their number is $\gg2^k$ by (12), and even $h b_{\le k-J_1}^2<m$ by the geometric bound
$$
          \log b_{\le j-v}\ll C_0 C(t_j+v+1)2^{j-v}
                          \quad(0\le v\le j\le k).
$$
Use the signed-relation exclusion above.

Otherwise $J_0\le j\le k-J_0$. As in [S, §4], set $w_0=\lceil K t_j^{2/3}\rceil$ for a large absolute $K$; enlarge $J_0$ to ensure $40w_0+H_0<t_j-1$ and $C_0(t_j+40w_0)^{2/3}<w_0$. Take $j-2w_0$ positions through bin $j-w_0$ with product $b'$, so $h(b')^2<m^{1/10}$. Select ten disjoint groups of $2w_0-8$ positions each in bins $j+3$ through $j+40w_0$. There are enough by (12); choices of positions use only the occupancies. Each group together with the low positions supplies $2^{j-8}$ terms.

Condition on the occupancies and the low primes, assuming their product is squarefree with no forbidden signed relation, but do **not** otherwise condition on the success of the sample. For a group, a nonzero signed combination of these terms with coefficients of magnitude $\le h$ gives a nonzero multiaffine polynomial in the high primes, with coefficients of magnitude $<m^{1/10}$. Each high variable $X'$ has probability at most $K_m/d'$ of any specified residue modulo any $d'\mid m$, with $K_m\ll C2^{j+40w_0}$ by summing over the progression in the bin above $m^2$. By [S, (11)],
$$
  \mathbb E\sqrt{\gcd(aX'+b'',m)}
               \le K_m\tau(m)\sqrt{\gcd(a,m)}.
$$
Peel the variables of an inclusion-maximal nonzero monomial. The probability of divisibility by $m$ is at most $m^{-1/2+1/20}(K_m\tau(m))^{2w_0}\le m^{-2/5}$ uniformly for $C$ large and $J_0$ sufficiently large: $w_0=O(j^{2/3})$ and $\log\tau(m)\ll\log m/\log\log m$ as in S. The number of signed tests is at most $(2h+1)^{2^{j-8}}\le m^{1/100}$. Hence joint failure of all ten groups costs at most $m^{-7/2}$ by conditional independence. The sum over all such moduli is negligible. Outside this further exclusion at least one group works for each modulus. This proves (9)–(11).

### 4. First lifting: an exact equality with multiplicities but no signed relation

Set $A=2048$. Fix $L\ge10000$ sufficiently large in terms of **only** $A,c,C_1$ in (11). In particular require $cL>A+10$. Put $E=1+(A+3)(L+1)$, and fix
$$
       0<a<\min(\gamma,1/1000,2^{-j_0}/20),\qquad
                    a'=a/(4EC_0).
$$
Choose $C$ sufficiently large after these parameters, including for the conditions in §5. We can require
$$
                 3^{2^{k+L+1}}\le b,\qquad
                 2^{k+L+1}\le \log b                               \tag{13}
$$
by (9). Choose $k$ maximal with $EC_0 C2^k\le as$. Thus $\log b\ge a's$. The bounds on $C$ are all independent of $y$.

For each $b$ in (9) choose any ordered $L$-tuple of the allowed targets $T_i$, with repetitions permitted. Set $H_i=hT_i$, and use independent $s_i=U_h(T_i)$ as in (10). For each power of two $P\in[b^A,b^{A+1}]$, put $X_i=Pb/H_i,\ V_0=P\prod_{i=1}^L X_i$. Seek prime solutions
$$
 \begin{split}
       &LP\le p_0\le1.05LP,\qquad X_i\le p_i\le1.01X_i,\\
       &bp_0=\sum_{i=1}^L s_i p_i.                                  \tag{14}
 \end{split}
$$
For each such box there are
$$
                        \gg V_0/(\log b)^{L+1}                       \tag{15}
$$
distinct tuples solving (14) for at least one choice of the digits.

Here are the details. Retain the row $(-b,s_1,\ldots,s_L)$ if the sum of the positive entries is odd and for every prime at least $L/4$ of those entries are units. The parity is fair by the digit at 1. For any fixed finite list of primes the second condition fails with probability $o_L(1)$ by independence, the $1/2$ bound and Chebyshev. For larger primes use (11), as $s_i\le1.01b$. The remaining probability of failure is bounded by $2^L\sum_{m\ge m_0}(C_1m^{-c})^{3L/4}=o_L(1)$ for sufficiently large fixed $m_0$. Thus at least $1/4$ of the rows are retained. In particular they are primitive.

Each retained row has $\gg V_0/(bP(\log b)^{L+1})$ prime solutions by [W, §§2–3], applied with base parameter $P$ and scales $H_i$. Indeed $b\le P^{.001}$, $1\le H_i\le b$, $1\le s_i/H_i\le1.01$, and $L$ is fixed. We record the second-moment details, also for use in the second lift.

Take two independent rows in this box. For distinct rows write
$$
                \rho=\max_i |s_i-s_i'|/H_i,\qquad
        G=\gcd\{\text{all two-column minors of the pair}\}.
$$
Let $F$ be the absolute product of the nonzero two-column minors on the positive indices, with empty product one. Call a distinct pair exceptional if deleting two positive indices can leave the positive columns of rank less than two. With expectations restricted by indicators of distinct retained rows, we have
$$
           \mathbb E G^4+\mathbb E\rho^{-4}
                      +\mathbb E(F/\varphi(F))^{2(L+1)}\ll1.          \tag{16}
$$
The exceptional probability is $O(b^{-\delta})$ for some fixed $\delta>0$, and the coincidence probability is $\le b^{-A-5}$.

Indeed all minors are $\le b^3$ in absolute value. If the first row is primitive and $m\mid G$, the second is a scalar multiple of it modulo $m$. Sum $m^5(C_1m^{-c})^L$ using (11). For $\rho$, (11) gives probability $\ll_C e^{-cLu}$ for $\rho\le e^{-u}$ up to $u=\log b$, and distinct rows have $\rho\ge1/b$. For coincidence use (11) at $m=b^3$ in every column. For exceptionality the surviving columns have fixed ratio once the first row and one surviving entry of the second are known; use that same modulus in the other $L-3$ columns. For the last expectation in (16), use [S, (14)]: for each single minor $Z=s_i s_j'-s_j s_i'$ and squarefree $m\le b^3$ the probability of $m\mid Z$ is $\le C_1 3^{\omega(m)}m^{-c/3}$. Indeed split prime factors according as $s_i$ is a unit, only $s_j$ is a unit among these two, or neither is; for a part of product at least $m^{1/3}$ one of $s_j',s_i',s_i$, respectively, is prescribed conditionally on the requisite other entries. Sum over partitions before imposing retention. The divisor expansion for the totient ratio for nonzero $Z$ and Hölder give the assertion.

The one-row integer bound is $O(V_0/(bP))$. For distinct retained rows use the two-row upper bounds of [V, §5] as in [S, §5]:
$$
    \ll \frac{V_0G}{b^2P^2\rho}
       \begin{cases}
        1 &\text{without sieving},\\
        (F/\varphi(F))^{L+1}(\log b)^{-(L+1)}
                            &\text{for primes, pair nonexceptional}.
       \end{cases}                                                    \tag{17}
$$
To see the uniformity, solve in column zero and a column attaining $\rho$. The determinant has absolute value $\Delta=b|s_j-s_j'|$, and the projected lattice on the free coordinates has index $\Delta/G$. Its free volume divided by this index has the stated order since $X_j H_j=Pb$. For squarefree sieve moduli $m\le b$ the grid of step $m\Delta$ in the free coordinates gives relative error $O(m\Delta/P)$ in each class; thus the total relative remainder in the block sieve of [V, (15)] is $O(b^4/P)$. For the prime upper bound sieve outside the primes dividing $F$ and $\ell\le2(L+1)$. The two-row reduction retains rank two after deletion of any two columns, giving sieve dimension $L+1$ and the indicated cost for skipped factors. The same proof works for any larger $P$, not just the interval of [V]. For one row the projected index is $b$.

For each prime tuple let $Z$ be the probability of a retained row solving (14). The first moment is $\gg V_0/(bP(\log b)^{L+1})$. By (16)–(17), the second is $\ll V_0/(b^2P^2(\log b)^{L+1})$: use Hölder exponents $4,4,2$ for $G,\rho^{-1}$ and the final factor or the exceptional indicator; the coincidence contribution is negligible since $P\le b^{A+1}$. Cauchy–Schwarz proves (15).

Now discard tuples with repeated primes or for which
$$
                       B=b\prod_{i=0}^L p_i
$$
is not dissociated. Each prescribed nonzero signed pattern on the divisors gives a nonzero multiaffine polynomial in the $p_i$: some coefficient is a nonempty signed sum of divisors of the dissociated $b$. A nonzero polynomial of bounded total degree vanishes at $O(V_0/P)$ integer points of the box by induction in the variables, treating the exceptional zeros of its leading coefficient first. Repetition has the same cost. By (13) these exclusions together cost $O(bV_0/P)$, negligible in (15).

The boxes for a fixed $b$ are disjoint by $p_0$ and the log spacing. There are $\gg(\log b)^{L+1}$ of them. Each tuple has $1/B\gg1/(bV_0)$, and each product determines $b$ by its $k$ smallest prime factors, leaving multiplicity at most $(L+1)!$. Summing proves (2) by (9), since $(e\log2)^k/k^{3/2}\asymp H(y)$. Moreover, for each retained $B$ choose one certificate (14) and put $D=bp_0$. Then
$$
  y^{a'}\le b\le D\le B\le b^E\le y^a,\qquad
                       \tau(B)=2^{k+L+1}\le as .                    \tag{18}
$$
All primes avoid the forbidden set, and we may make $\sigma(B)/B<1+\eta/2$. This completes the first lift.

### 5. Complementary columns

For each $B$ in (18) use its fixed (14), writing $\mathcal B_i=\mathcal B_{T_i}$,
$$
 s_i=hT_i+\sum_{r\in\mathcal B_i}a_{ir}r,\qquad
                          h/4\le a_{ir}<3h/4.
$$
Set $d=1+Lh$. We form a random row with entry $c_0=-D$ and $Lh$ positive entries
$$
       c_{it}=p_i\left(T_i+\sum_{r\in\mathcal B_i}e_{itr}r\right),
                          \qquad 1\le i\le L,\quad 1\le t\le h,       \tag{19}
$$
where the $e_{itr}$ are bits. For each $i,r$ take the first $h/2$ bits in $h/4$ complementary pairs $(e,1-e)$ with independent fair first bits, independently over all pairs and all $i,r$. Among the last $h/2$ bits take the first $a_{ir}-h/4$ equal to one and the others zero. Then
$$
               \sum c_{it}=D,\qquad c_{it}\asymp D/(Lh)
$$
by (14), including the box constraints. The entries first in each complementary pair are independent with laws $p_i U_1(T_i)$. Call these the free entries. No independence of the **other** entries is needed.

Put $M=\lfloor h/12\rfloor$. Form three disjoint blocks of free entries, each using $M$ entries of index $i=1$ and $M$ of index $i=2$. For every block, for $2\le m\le D^3$, the probability of prescribing its full residue vector modulo $m$ is at most
$$
                      \min(1/2,C_1 m^{-c'/C})^M,\qquad
                      c'=c\min(1/2,1/E).                             \tag{20}
$$
In fact for one of the two distinct primes $p_i$ the quotient $m'=m/\gcd(m,p_i)$ is at least $\sqrt m$. For that index each free entry requires one residue of $U_1$ modulo $m'$. If $m'\le b^3$, use (11); otherwise at most one value of $U_1$ is possible because $U_1\le1.01b$, and we can apply (11) at $b^3$, using $m\le b^{3E}$. This proves (20).

Retain only rows where each of the three blocks has gcd one. Such rows have probability at least $1/2$ by increasing $C$. To see this without a circular choice of constants, sum (20) up to $e^{CK}$ using $2^{-M}$, then above this threshold using $m^{-c'M/(2C)}$, where $K>2\log(2+2C_1)/c'$ is fixed. The resulting bound tends to zero since $M$ grows exponentially in $C$.

For two independent rows from the same certificate put
$$
 \rho=\max_{i,t}|c_{it}-c'_{it}|/D,\qquad
      G=\gcd\{\text{all two-column minors}\}\quad(\rho>0).
$$
Define $F$ this time using only the nonzero minors among free entries of index $i=1$. Call a distinct pair exceptional if deletion of two of these entries can leave this submatrix of rank below two. The following bounds have constants independent of $B,y,X$:
$$
 \begin{split}
  \mathbb E\big[G^4+\rho^{-4}+(F/\varphi(F))^{2d};
                       \ \text{distinct retained rows}\big]&\ll1,\\
     \Pr(\text{exceptional})&\ll b^{-\delta},\qquad
     \Pr(\text{equal rows})\le y^{-5},                                \tag{21}
 \end{split}
$$
with some $\delta>0$.

Indeed use (20) for the scalar-multiple test modulo every $m\le D^3$ and sum $m^5\min(1/2,C_1m^{-c'/C})^M$. For equality use the same estimate at $m=D^3$ and require $3a' c'M/C>6$. For $\rho\le e^{-u}$ up to $u=\log b$, the $M$ independent first-index entries in one block must each satisfy the second estimate in (11) with $u$ shifted by a bounded constant depending only on $L,h$, since $p_1 T_1\asymp D/(Lh)$. This gives probability $\ll_C e^{-cMu/C}$. For $\log b<u\le\log D$ use the bound at $\log b$ and $D\le b^E$. Taking $cM/C>4E+1$ suffices for the negative fourth moment; distinct rows have $\rho\ge1/D$.

Each minor in $F$ is $p_1^2$ times a minor of independent unscaled entries of the form $U_1(T_1)$. Remove $p_1$ at a cost at most two in the totient ratio for the whole product. The argument for (16) now applies with $c/C$ instead of $c$, still a positive constant. It also gives the exceptional probability since a fixed ratio prescribes all remaining unscaled entries after one has been specified. Use (11) modulo $b^3$. All estimates are made before conditioning on retention, except for using primitivity of the fixed first row in the scalar-multiple test. This proves (21) and finishes the choice of the constants.

### 6. Second lifting and the primitive products

For each retained row use the prime lemma in §2. Each has $\gg X^{d-1}/(Ds^d)$ prime solutions in $I^d$, and $O(X^{d-1}/D)$ integer solutions by projection off the zeroth column. For two distinct retained rows the joint count is
$$
 \ll \frac{X^{d-2}G}{D^2\rho}
        \begin{cases}
             1 &\text{without sieving},\\
             (F/\varphi(F))^d s^{-d}
                           &\text{for primes, pair nonexceptional}.
        \end{cases}
$$
Indeed solve in column zero and a column attaining $\rho$, so that $\Delta=D^2\rho$. The proof of (17) applies with free intervals of length $X$, irrespective of their starting points. Use sieve moduli at most $D$, relative remainder $O(D^4/X)$, and $\log D\asymp s$ by (18). The reduced set of minors defining $F$ suffices because even after deletion of any two columns of the full matrix one of these minors survives for a nonexceptional pair.

Thus for prime tuples $q$ in $I^d$ and $Z(q)$ the chance of a retained row annihilating the tuple,
$$
      \sum_q Z(q)\gg\frac{X^{d-1}}{Ds^d},\qquad
      \sum_q Z(q)^2\ll\frac{X^{d-2}}{D^2s^d}.
$$
Use (21) with the same Hölder estimate as in §4; the relative diagonal cost is $O(y^{-5} X D s^d)=o(1)$. By Cauchy–Schwarz at least $\gg(X/s)^d$ prime tuples work. Repetitions cost $O(X^{d-1})$ even among all integer tuples. Since the total number of primes in $I$ is $\asymp X/s$ by (5), this proves the required positive proportion on passing to subsets. For such a tuple
$$
                bp_0 q_0=\sum_{i,t}q_{it}c_{it}
$$
is an actual representation on $N$: expand (19), using distinct divisors within each slot and distinguishing the slots by their new primes. No right-hand term contains $q_0$.

We can impose the following further exclusions **at each fixed $B$**. This is important since the reciprocal mass at the shortest lengths need not dominate a global thin-exception estimate. For each window coordinate $p$ fix all the other new primes first. Among $v\mid B\prod_{q\ne p}q$ there are $O(s)$ choices by (18). Test
$$
     \sum_{r\mid v}e_r r,\qquad
     \sigma(v)-\sum_{r\mid v}a_r r,\qquad
          e_r\in\{0,\pm1\},\quad a_r\in\{0,1,2\}.                    \tag{22}
$$
Discard if a tested integer is nonzero and divisible by $p$. For $\tau(v)\le s/10$ test all patterns, and otherwise test those with at most $\kappa s$ nonzero coefficients in the displayed sums. For sufficiently small fixed $\kappa>0$, the number per $v$ is $\le y^{1/4}$: use $3^{s/10}$ in the first case, and $\tau(v)\le2^d a s$ with the binomial bound in the second. Each nonzero integer has size $\le \sigma(v)\le y^{O_d(1)}$, hence allows only $O_d(1)$ window primes. The cost is
$$
                     O(s y^{1/4}X^{d-1})=o((X/s)^d).
$$

Let $m$ be any divisibility-minimal failure of either property on $N$. Such an $m$ uses a window prime $p$ since $B$ is dissociated. Split any witnessing signed equality according as the terms are or are not divisible by $p$. The subtotal away from $p$ must be a **nonzero** multiple of $p$: if it vanished, one nonempty side would give the same kind of failure on $m/p$, dividing by $p$ on the other side when appropriate. The first test on $v=m/p$ now forces $\tau(m/p)>s/10$, hence at least $j_0$ window primes by (18). For $m\in\mathcal V$, in each representation there must be at least $\kappa s-1$ terms of the sum not divisible by $p$. There must also be at least $\kappa s-1$ unused divisors not divisible by $p$: take the second test, subtracting the unused terms and twice the target if it occurs away from $p$. These assertions hold for every window prime in $m$. The upper bound for all these counts is $O(s)$.

Finally each product is uniquely indexed by $B$ and its unordered set of new primes since $B=N_{\le y}$. The estimates just proved and (2) give
$$
                   \sum_N1/N\gg H(y)(X/(ys))^d .
$$
All products satisfy the size, avoidance and divisor-sum restrictions by (18) and $(1+1/y)^d=1+o(1)$. Prescribe $n_{\le y+X}=N$; the disjoint events have individual densities $\asymp1/(Ns)$ in either convention as in [S, §6], and force both thresholds into $I$. For each $N$ take one $m\in\mathcal V$ dividing it. Since $\tau(m)>s/10$ and $\tau(N)\le 2^d a s$, $\omega(N/m)\le J$ for some fixed $J$. At a given $m$ the sum of reciprocal cofactors is at most $\sum_{i=0}^J(\sum_{\ell\le2y,\ \ell\ \mathrm{prime}}1/\ell)^i/i!\ll w^J$ by Mertens. Dividing by this bound proves the remaining assertion of (3).

[J]: joint-first-windows.md
[S]: parking-and-one-divisor.md
[W]: a-narrow-window-for-a-single-divisor.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
[F]: forced-prime-core.md
