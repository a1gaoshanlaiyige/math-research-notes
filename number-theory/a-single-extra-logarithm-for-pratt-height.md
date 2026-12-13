# A single extra logarithm for Pratt height
## Prefix records and a tree moment in a short band

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　记 $T=\log\log X$。对几乎所有素数，沿任一 Pratt 路径走 $O(T)$ 步后，剩余素数的对数已至多 $O(T\log T)$。这同时给出完整高度与整数的 Carmichael 迭代次数的无条件 $O(T\log T)$ 上界。例外比例可以是对数的任意固定负次幂。关键是在每一尺度都只丢弃一小批起点，不再逐层损失例外集的指数。若短乘子多，就在短乘子超额达到峰值处截断，保证多条路径相交后留下的每条新尾巴仍含足量短乘子。本文未将全高压至 $O(T)$，也未给出正常阶常数。

### 1. The theorem

For primes write $q\prec p$ if $q\mid p-1$. A descending path goes from $p$ to such a $q$, and continues to 2. Let $H(p)$ be the maximum number of vertices on a descending path from $p$, and $H_{>z}(p)$ the maximum count restricted to vertices above $z$. Let $\mathcal L(n)$ count the iterations of Carmichael's function $\lambda$ to reach 1. Logs are natural unless a base is indicated. Put
$$
       L=\log X,\qquad T=\log L,\qquad W=T^{500}.
$$

**Theorem 1.** Given $B>0$, there is $C_B$ such that with $V=C_B T\log T$,
$$
  H_{>\exp V}(p)\ll_B T,\qquad H(p)\ll_B T\log T,\qquad
  \mathcal L(n)\ll_B T\log T.                                      \tag{1}
$$
The exceptions have proportion $O_B(e^{-BT})$ among primes up to $X$ and among integers up to $X$, respectively. On the same good integers every word in Euler's $\varphi$ and Carmichael's $\lambda$ of length at least $C'_B T$ has output with no prime factor above $e^V$.

For the reference problems see [Ford, Konyagin and Luca, Theorem 4](https://arxiv.org/pdf/0904.0473#page=5) and [Harland, Corollary 4](https://arxiv.org/pdf/1203.4791#page=3). We use [A nearly linear bound for Pratt height](a-nearly-linear-bound-for-pratt-trees.md), denoted by [N], only for (3), (8) and (14) there, not its low-range interpolation. These are a pointwise upward bound, a height bound above $e^W$, and an integer transfer. Write $\mu(E)=\sum_{q\in E}1/q$ on primes. In particular, for any fixed $A_0>0$ and some $b_0=b_0(A_0)$,
$$
        \mu\{p\le X:H_{>\exp W}(p)>\lceil b_0T\rceil\}
                                      \ll_{A_0} e^{-A_0 T}.          \tag{2}
$$

This leaves the stretch from $W$ to $V$ on the log-prime axis. We adapt the high-prime expansion in [Centering a sieve separately on each link](centering-a-sieve-on-each-pratt-link.md), denoted by [C], and the rooted moment in [Two thirds for the height of a Pratt tree](two-thirds-for-the-height-of-a-pratt-tree.md). We give the estimates for this stretch in full. In particular the modulus for the high-prime expansion is **not** multiplied over branches of the moment tree.

### 2. Two alternatives and an upward bound

Take a large absolute constant $A$ and put $\delta=1/(100A)$. For fixed $b,N\ge1$ let
$$
 \mathcal I=\{q\text{ prime}:e^w<q\le e^{(1+\delta)w}\},\qquad
 t=\log w,\quad Y=\frac{w}{Tt},\quad K=Y^{1/100},\quad
 j_w=\lceil T/K^{1/8}\rceil .
$$
Use $T\le w\le W$ and require $Y\ge Y_0$, where $Y_0$ may be as large as needed in terms of $A,b,N$. Finally take $X$ sufficiently large in terms of the fixed choices. Throughout, $j_w\ge T^{1-499/800}$, so in particular $j_w/t\to\infty$ uniformly.

For $q\in\mathcal I$ give an upward path
$q=q_0\prec q_1\prec\cdots\prec q_h$ in $\mathcal I$ weight $q/q_h$. For an integer $j_w\le k\le bT$, classify links, even on shorter paths, with the parameters
$$
 R=\delta w/k,\qquad \rho=1/R,\qquad
 U=2^J\le R/K<2^{J+1},\qquad z=\exp(U/100).
$$
Call the link $q_i=m_i q_{i-1}+1$ short if $\log m_i<U$, and long otherwise. Note $R/t\ge\delta K^{100}/b$. In particular $z>w^{20}$ by a sufficiently large choice of $Y_0$. Such inequalities will not need $Y$ to tend to infinity.

**Lemma 2.** Outside a set of starting primes of mass at most $e^{-NT}$ in this band, the following hold simultaneously for every such $k$:

* The sum of weights of length $k$ paths having at least $k/2$ long links is at most $e^{-k}$.
* For every integer $k/3\le h\le k$, the sum for length $h$ paths on which **every nonempty suffix** has at least one quarter of its links short is at most $2^{-h/2}$.

Here and below length counts edges. Only the starting prime is tested in the lemma. Its two parts are proved in §§4–5 and §6 respectively.

Call a path good for this band if it avoids the exceptional set at every vertex. For every $q\in\mathcal I$ and integer $0\le k\le bT$,
$$
      \sum_{\text{good paths of length }k\text{ from }q}q/q_k
                        \le \exp(C(t+j_w)-c k)                       \tag{3}
$$
with absolute $C,c>0$. For $k<j_w$ this follows by [N, (3)] with ambient endpoint $e^{(1+\delta)w}$. Otherwise consider paths not counted by the first part of the lemma. Set $S_i$ equal to the number of short links through index $i$ minus $i/4$, with $S_0=0$. At any maximizing index $h$, one has $3h/4\ge S_h\ge S_k\ge k/4$, and $S_h-S_i\ge0$ for all $i\le h$. Thus the prefix of length $h$ satisfies the second test. Path weights multiply at the split. Apply induction with the classification recomputed for the remaining $k-h$ links, since all length tests hold. After division by the right hand side of (3) the bound is at most
$$
          e^{-(1-c)k}+\sum_{k/3\le h\le k}e^{ch}2^{-h/2}<1
$$
for $c=1/10$ and $X$ large. This is why the local estimates do not require an interpolation loss on sets of small measure.

### 3. Two low-prime estimates

Write
$$
   f_0(q)=q,\quad f_i(q)=m_i f_{i-1}(q)+1=A_iq+B_i,\quad
   A_i=\prod_{a\le i}m_a,\qquad R_i=B_i/A_i=\sum_{a=1}^i1/A_a .       \tag{4}
$$
Multipliers are at least 2. On an actual path $\sum\log m_i\le\delta w$ and $q/q_h\le\prod m_i^{-1}$. We use independent ranges up to $e^{\delta w}$ after a tilt. Constants $C$ below can change, and are absolute unless dependence is indicated.

**Low majorant.** Prescribe a word of long and short flags of length $r\le k$, with $a$ long positions. There is a nonnegative test $\mathscr U(q,\boldsymbol m)$ equal to 1 on actual paths. For fixed multipliers this test is a sum of at most $\exp(2rU/100)$ terms of magnitude at most 1, each periodic in $q$ with period at most $\exp(2rU/100)$ supported on primes $\le z$. Uniformly for every integer root,
$$
 \sum_{\boldsymbol m}
      \mathscr U(q,\boldsymbol m)\prod_{i=1}^r m_i^{-1-\rho}
             \le e^{O(t)} C^r (R/U)^a z^{-a_0}.                     \tag{5}
$$
Here $a_0$ specified long positions may each be restricted to one residue class modulo a prime $>z$, with the class allowed to depend on earlier multipliers. The restrictions are independent of the low root residues in our application.

We detail the construction. Group by $j=\lfloor\log_2\log m\rfloor$, clipping at $J$ so that long positions have group $J$ and $-1\le j\le J$. Split into the initial run of short positions and blocks each starting with a long position followed by the short positions until the next block. Within each block, including the initial run, choose the parity of disjoint adjacent descents $j>j'$ that captures at least half the total downward variation in that block, breaking ties in a fixed way. Use tests on these pairs and on the remaining singles.

For a single $m$, or a pair $m,n$ with the second multiplier fixed, put $D=2^j$ for the group of $m$ and $Z=e^{D/100}$. Use the primes $2<p\le Z$, omitting $p\mid n$ for a pair. Exclude the classes of $m$ making
$$
                 mF+1,\qquad n(mF+1)+1
$$
zero modulo $p$, with just the first form in the single case. Here $F$ is the parent in (4), **replaced by 1 modulo $p$ if it is a nonunit there**. Thus the number of classes $v$ is exactly 1 or 2 as appropriate, independent of the earlier multipliers. No replacement occurs on solutions. For $I_p$ the indicator of exclusion, use the square
$$
 \left(\frac1G\sum_d\prod_{p\mid d}\frac{v/p-I_p}{1-v/p}\right)^2,
       \qquad G=\sum_d\prod_{p\mid d}\frac v{p-v},                    \tag{6}
$$
with squarefree $d\le Z$ supported on the retained primes. Take their product for $\mathscr U$.

The square has complete mean $1/G$ in $m$ by orthogonality. In the unsquared expression the coefficient of the exclusion product indexed by $l$ has modulus at most 1: each admissible $d'\le Z/l$ coprime to $l$ in that coefficient can be multiplied by all divisors of $l$ in $G$. Thus the square has at most $Z^2$ terms with period at most $Z^2$, as claimed also in the root variable. Its summed discrepancy on any $m$-interval is $O(Z^4)$, including on a specified class modulo a prime $p_0>z$, where the main density becomes $1/(p_0G)$ by CRT. Indeed each exclusion product has at most $Z^2$ classes modulo its own squarefree modulus. By Mertens' bounds
$$
                G\gg D^v\left(\frac{\varphi(n)}n\right)^2
$$
for pairs, omitting the last factor for singles: restrict to primes below $e^{D/1000}$, use the Euler product and note that its normalized mean log divisor is at most $2D/1000+O(1)$. At least half the product survives the cap for large $D$; bounded $D$ is harmless.

Partial summation on the group now costs at most
$C M D^{-v}(n/\varphi(n))^2$ for the $m$ sum, with $M=D$ on a short group and $M=R$ on a long one; omit the arithmetic factor on a single. A restricted long position gains an extra factor $C/z$, since the discrepancy contributes at most $O(e^{-U+4U/100})$. The second position of a pair is always short; summing it costs $O(2^{j'})$ including the arithmetic factor by $\sum_{n\le x}(n/\varphi(n))^2\ll x$ (expand over squarefree divisors). Sum in reverse block and pair order. This works because the only extra classes are at long positions, and never depend on the second member of a pair. Each chosen descent thus pays $2^{j'-j}$ on top of the single-position factors.

If the sum of all drops in a block is $D_-$, the discount is at most $2^{-D_-/2}$ and total variation is at most $2D_-$ since the first group is $J$. In the initial run it is at most $2D_-+J+1$ and there are at most $J+2$ choices of the first group. A geometric sum over each signed difference proves (5), paying $e^{O(t)}$ only once.

**Auxiliary unit tests.** Put $z'=w^{10}$ and $W'=\prod_{p\le z'}(1-1/p)$. On a fresh segment of $r$ links from any parent that is a unit at all these primes, require each new vertex to be a unit there and divide each test by $W'$. For any $0<\sigma\le1/R$ the sum with weight $\prod m_i^{-1-\sigma}$ and a prescribed flag word is at most
$$
                       e^{O(t)}C^r U^{r-a}\sigma^{-a}.               \tag{7}
$$

Indeed clip the groups instead at a power of two $D_*\in[t,2t)$ in log size. Mark a short position as tiny if its log size is below $D_*$; otherwise its range is $[D_*,U)$ in log size and its clipped group is the same as a long position. Pay at most $2^r$ choices of the extra marks. Repeat the preceding construction at that clipped group or below, using only primes up to $e^{D_*/100}<z'$. It majorizes the unnormalized tests because the parents on a surviving segment are units. The available harmonic lengths $M$ in the top group are now $U$ and $1/\sigma$, respectively, and $1/W'\ll t\ll D_*$. Thus after normalization the single-position costs are $O(U)$ and $O(1/\sigma)$; even the tiny groups cost $O(t)\ll U$ apiece. The disjoint descents and summation over tiny group profiles give (7) with the same one-time initial cost.

### 4. Paths with many long links

Fix a word with $a\ge k/2$ long links. Use (5) and pay $e^k$ for the tilt, since $\sum\log m_i\le kR$ on a solution. At each long position use in addition a high sieve with squarefree divisors $d\le e^{AR}$ supported on primes $p>z$. Put
$$
 G_+=\sum_d1/\varphi(d),\qquad
 Y_{p,i}=\frac{1/p-{\bf1}_{p\nmid A_i,\ p\mid f_i(q)}}{1-1/p},
 \qquad \Lambda_i=G_+^{-1}\sum_d\prod_{p\mid d}Y_{p,i}.
$$
This equals 1 on solutions since $AR\le w/100$. Write $\Lambda_i^2=C_i+V_i$, where $C_i$ is its complete mean in the root given the multipliers. The following are the elementary estimates of [C, §3] with our new cutoff:
$$
  C_i\le C U/(A R),\quad |V_i|\le e^{O_A(Kt)}\quad(1\le q\le e^{2w}),
       \qquad
  V_i=\sum_{S\ne\varnothing}b_i(S)\prod_{p\in S}X_{p,i},              \tag{8}
$$
where $C$ is absolute, $X_{p,i}={\bf1}_{p\nmid A_i}({\bf1}_{p\mid f_i(q)}-1/p)$ and
$$
         \prod_{p\in S}p\le e^{2AR},\qquad
         |S|\le C_A K,\qquad |b_i(S)|\le e^{O_A(K+t)} .
$$

For completeness, $G_+\gg AR/U$ by restricting Euler factors to $z<p\le e^{AR/4}$ and using the mean log divisor bound $AR/4+O(1)$. For $p\nmid A_i$ the local variable $Y_{p,i}$ is centered with second moment $1/(p-1)$. The other primes give constants $1/(p-1)$, so grouping by nonsuppressed support gives
$$
 C_i\le G_+^{-1}\prod_{p\mid A_i,\ p>z}(1+1/(p-1))^2
                                  \le (1+o(1))/G_+ .
$$
Here $\log A_i=O(w^2)$ even on the enlarged independent ranges, and $z>w^{20}$. There are $O(w^2)$ possible hitting primes at a given positive integer root, since the same log bound holds for $f_i(q)$. Choosing $O_A(K)$ hits and summing the other factors by the unrestricted product gives the pointwise estimate. Both $Y_{p,i}$ and its square are constants of size $O(1/p)$ plus $O(1)$ times $X_{p,i}$. On expanding the two divisors the local support has at most three choices for a specified occurring prime, and the unused primes cost at most $\prod_{z<p\le e^{AR}}(1+O(1/p))$. The empty term is exactly the mean. This proves (8).

For $I$ a subset of the long positions and $l=|I|$, define
$$
 F_I(q)=\sum_{\boldsymbol m}\mathscr U(q,\boldsymbol m)
      \prod_i m_i^{-1-\rho}\prod_{i\in I}V_i
                  \prod_{\substack{i\notin I\\i\ {\rm long}}} C_i .
$$
On a root the actual path weight sum is at most $e^k\sum_I F_I(q)$. For $l\le c_A k/(Kt)$, (5) and (8) give
$$
              |F_I(q)|\le e^{O(t)} C^k (C/A)^a e^{O_A(lKt)}.         \tag{9}
$$
Indeed each long position not in $I$ cancels the factor $R/U$ from (5) and pays $C/A$; on the others even the missing factors $AR/U$ fit in the last exponential. Take $A$ large enough absolutely and then $c_A>0$ small enough that (9), summed with the $e^k$ tilt and at most $4^k$ choices of flags and subsets, is at most $e^{-2k}$ for large $X$. This uses $k/t\to\infty$.

### 5. The remaining centered subsets

For $l>c_A k/(Kt)$ and a dyad $Q/2<q\le Q$ with $e^w\le Q\le e^{(1+\delta)w}$ we show
$$
      \frac1Q\sum_{Q/2<q\le Q}|F_I(q)|^2
            \le e^{-w/2}+\exp(-c'_A T Y^{97/100})                    \tag{10}
$$
for some $c'_A>0$. Here the roots are **all integers**. The essential change from [C] is to keep the low-prime mean inside the multiplier sums.

Expand the two copies, with separate multipliers. For the high terms in (8) there are at most $e^{4AkR}$ choices of all supports together, since each is specified by its product. Their joint modulus is also at most $e^{4AkR}$. The low terms contribute to each of these two bounds a further factor at most $e^{4kU/100}$ by §3. Complete averaging at each term, with the relative interval length factor, thus incurs discrepancy at most
$$
      \exp(-w+8AkR+8kU/100+O_A(k(K+t)))\le e^{-w/2}.
$$
The last cost includes the coefficients and unrestricted harmonic lengths. The inequality follows from $A\delta=1/100$ and $R/t\ge\delta Y/b$, by taking $Y_0$ large. The complete average separates the low primes from all high primes. Recombine the entire low factor: it is nonnegative, without any absolute expansion cost.

Order the $2l$ labels in the centered positions first by copy and then by increasing index. A high prime $p$ must occur at $s_p\ge2$ labels since $X_{p,i}$ is centered. Reject zero slopes modulo $p$ at involved positions. For a subset of $r_p>0$ hits in expanding these centered variables, the absolute local contribution is bounded by
$$
       \frac1p\, p^{-(s_p-r_p)}
       \prod_{\text{hits }i\ne i_0}{\bf1}_{R_i\equiv R_{i_0}\pmod p},   \tag{11}
$$
where $i_0$ is the first hit in the order and the ratios in (4) belong to the appropriate paths. Indeed all hits must force the same root class. No hit gives $p^{-s_p}$. Thus after the extracted $1/p$ there are always $s_p-1$ charges, either a further $1/p$ or a congruence at a later label.

At a label charged with congruences keep just one. Given the earlier multipliers it allows at most one class of $m_i$ modulo its prime, since $R_i=R_{i-1}+1/(A_{i-1}m_i)$ with unit denominators. In particular this is still true across the two copies at the same depth. Now bound the coefficients and the uncentered $C_i$ by (8). At each fixed configuration of **low** root residues the two paths can be summed in reverse by (5), including the restrictions just found. One can use any simultaneous integral representative of the low residues. There are at most $C_AK$ congruences charged at any label, and $\sum_p(s_p-1)\ge l$. The additional reciprocal factors save $1/z$ each. Consequently the cost with specified incidences, hits and primes is at most
$$
         e^{O_A(k+t+l(K+t))} z^{-l/(C_A K)}
                            \prod_{p\ {\rm used}}\frac1p .
$$
In particular the uncanceled factors $R/U$ from (5) occur at most $2l$ times, not $2k$ times.

The listing of incidences in increasing order of distinct primes, with separators and hit bits, costs $\exp(O_A(lKt))$, since there are $O_A(lK)$ incidences and $\log(2+k)=O(t)$. The reciprocal sums cost at most $(1+\sum_{p\le e^{AR}}1/p)^{O_A(lK)}$, absorbed in that bound. The total complete-average contribution is thus
$$
           \exp\big(O_A(k+t+lKt)-c''_A lR/K^2\big).
$$
The saving dominates $lKt$ since $R/t\ge\delta K^{100}/b$. Also
$$
                lR/K^2>c_A\delta\, w/(K^3 t)
                          =c_A\delta\, T Y^{97/100}.
$$
Increase $Y_0$ as needed. This proves (10). By Chebyshev at threshold $e^{-5k}$, even summing over $O(w)$ dyads, all $k$ and $4^k$ choices, the bad reciprocal mass is at most $\tfrac12 e^{-NT}$ by a further increase of $Y_0$. Outside it these terms cost at most $e^k4^ke^{-5k}$, proving the first assertion of Lemma 2 with (9).

### 6. The moment on a prefix with short links

Fix $k/3\le h\le k$ and denote by $P(q)$ the sum in the second assertion of Lemma 2. Put
$$
             s=\lceil B_1T/h\rceil,\qquad
             B_1T\le sh\le (B_1+b)T,\qquad
             s\le 1+3B_1 K^{1/8},
$$
with $B_1$ sufficiently large depending on $N,b$, chosen before the final $Y_0$. We estimate the $s$-th moment with respect to $1/q$.

A prime in the band has at most one smaller predecessor in the band dividing it minus 1, since two distinct ones have product above $e^{2w}$. Thus an ordered tuple of $s$ paths from the same root forms a tree. Expose one path at a time: it follows an old prefix, then adds a fresh segment of $r$ edges, possibly zero. The prefix is specified by its terminal vertex, giving at most $(1+sh)^s$ shapes in all. Let $d$ be the total number of fresh edges, $h\le d\le sh$. The product of the $s$ path weights is at most
$$
                         2^{-(sh-d)}\prod_{\rm fresh} m_i^{-1}.     \tag{12}
$$
Each nonempty fresh segment is a suffix with at least a quarter of its links short. In particular there are at least $d/4$ short fresh edges.

We record the root sieve bound used here. At fixed fresh multipliers the $d+1$ vertex forms, including the root, have log slopes and log sizes of coefficients $O(w)$ (use $\log(2+|\cdot|)$). Indeed restrict initially to tuples satisfying the log budget $\delta w$ along each path. Ignore nonprimitive or proportional cases: vertex values are primes above $e^w$ whereas slopes are at most $e^{\delta w}$, and distinct primitive forms of positive slope cannot be proportional. The product $\Delta$ of slopes and absolute pair determinants has $\log\Delta=O((d+1)^2 w)$. Write $\xi(p)$ for the number of forbidden root classes at $p$. Let
$$
     S_{z'}=\prod_{p\le z'}(1-\xi(p)/p)(1-1/p)^{-(d+1)}.
$$
Uniformly on a dyad as in §5 the reciprocal mass of admissible roots is at most
$$
                S_{z'}(C d/w)^{d+1}+e^{-w/2}.                       \tag{13}
$$
Indeed take $y=\exp(w/(100(d+1)))\ge z'=w^{10}$, using $d\le(B_1+b)T$ and $Y_0$ large. If any $\xi(p)=p$ below $y$ there is no solution. Otherwise use (6) in the root with variable $v=\xi(p)$ at $p\le y$ and cap $e^{w/10}$, omitting primes with $\xi(p)=0$. The same coefficient and discrepancy proofs work since only the number of classes matters. The unrestricted product has mean log divisor at most $(d+1)(\log y+O(1))$, so at least half survives. Beyond $z'$ use $1-\xi(p)/p\le(1-1/p)^{d+1}$ except at primes dividing $\Delta$, whose loss is at most $\exp(O((d+1)\log\Delta/z'))=O(1)$. Mertens' product up to $y$, and the discrepancy $O(e^{4w/10}/Q)$, prove (13).

The additive term of (13) summed with the harmonic weights costs at most $e^{-w/2}(1+\delta w)^d\le e^{-w/3}$ per shape and dyad. In the main term tilt with
$$
        \sigma=\frac{d}{s\delta w}\le \frac{h}{\delta w}\le 1/R .
$$
The tilt costs at most $e^d$ since the total fresh log budget is at most $s\delta w$. Now enlarge the multiplier ranges independently. The factor $S_{z'}$ is exactly the complete expectation of the normalized unit tests, including the root. This interpretation remains a nonnegative majorant on enlargement (use the test product on every tuple). Sum fresh segments in reverse exposure order, using (7) on a surviving parent. If an earlier vertex fails a unit test the product is zero. The normalized root test left at the end has mean 1.

There are at most $2^d$ flag patterns. Since $U\sigma\le1/K$, the main contribution per shape and dyad is bounded by
$$
 e^{O(st)}2^{-(sh-d)}
       \left(\frac{C d}{w\sigma} K^{-1/4}\right)^d
     =e^{O(st)}2^{-(sh-d)}\big(C s\delta K^{-1/4}\big)^d.            \tag{14}
$$
Choose $Y_0$ so large that the parenthesis on the right is at most $1/2$. The dyad and shape counts fit in $e^{O(st)}$; $st=o(sh)$ uniformly. It follows that
$$
          \sum_{q\in\mathcal I}P(q)^s/q
             \le e^{O(st)}\big(2^{-sh}+e^{-w/3}\big).
$$
Markov at $2^{-h/2}$ gives the second assertion with exceptional mass at most $\tfrac12 e^{-NT}$ even after summing over $k,h$, on choosing $B_1$ large and then $Y_0$ large. This completes Lemma 2.

### 7. Joining the bands

Take $A_0=B+5$ in (2) and write $h_0=\lceil b_0 T\rceil$. Partition below log size $W$ into bands with
$$
                   w_i=W/(1+\delta)^{i+1},\qquad i=0,1,\ldots,
$$
including through the first $w_i\le V=C_B T\log T$. There are $O(\log T)$ of them, and $Y_i=w_i/(T\log w_i)\ge Y_0$ for sufficiently large $C_B$ chosen last. Since the $Y_i$ in reverse increase by factors at least $1+\delta/2$ for large $T$,
$$
             \sum_i j_{w_i}\le T,\qquad
             \sum_i t_i=O((\log T)^2)=o(T),                          \tag{15}
$$
where the first inequality uses a sufficiently large absolute lower bound on $Y_0$.

Consider an upward path of $m=\lfloor bT\rfloor$ edges within these bands, avoiding all exceptional vertices there. Specify the occupied bands and the lengths of the internal pieces. There are $\exp(O_b((\log T)^2))$ choices. For each crossing to a new band the weight sum is at most $1+W$ by counting multipliers; skipped bands cause no problem. The initial reciprocal mass is at most $1+W$. By (3) and (15), the reciprocal mass of possible **top** primes, summing weights from below, is at most
$$
                         \exp(C T-c bT+o_b(T)) .                    \tag{16}
$$
Here $C,c>0$ are absolute. There are only $O(\log T)$ crossing edges. In particular (16) uses a single length budget for all the bands together, not a separate allowance of order $T$ on each one.

A prime not already discarded in (2), with more than $h_0+m$ vertices above $e^V$, has a descending segment of $m$ edges in the covered bands immediately after its at most $h_0$ high vertices. Either its segment meets an exceptional vertex or it is accounted for in (16). By [N, (3)] a set of reciprocal mass $E$ has ancestors through $r$ upward links of mass at most $E\exp(O(T+r))$, including all shorter distances. Apply this with $r=h_0$ to (16), and with $r=h_0+m$ to the exceptional vertices of Lemma 2. First take $b$ large in terms of $B,b_0$, then $N$ large in terms of all these parameters, and finally $Y_0,C_B$ large as stipulated. The total exceptional mass including (2) is $O_B(e^{-(B+3)T})$. Multiplication by $X$ and the elementary lower bound for the prime count suffice for the prime exceptional proportion in (1). Below $e^V$ one has at most $2+V/\log 2$ further vertices deterministically.

For integers apply [N, (14)] with $j=h_0+m$ and floor $e^V$. The additional exception is at most $\exp(O(j+T)-V/2)$ in proportion. The transfer removes repeated large primes in the predecessor forest and prime powers above $e^V$ with exponent at least two. Every word then loses all primes above $e^V$ after $j$ steps; for $\lambda$ alone the least common multiple rule also bounds each remaining prime power by $e^V$, so at most $2+V/\log 2$ further steps suffice. This proves (1). $\square$
