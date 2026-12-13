# Visible prime labels in a prime predecessor
## Total variation at a fixed power cutoff from the marked-correlation inputs

> **导读**　固定 δ>0，把 p−1 中超过 x^δ 的素因子按原值连同重数全部记录。这个名录与同区间均匀整数的相应名录在总变差下趋同，包括可按尺度任意改换的联合检验。Bansemer–Breyer 的双线性假设 T1(1) 下已有带速率的推论，§1 写出对照及推导。本文另从 OpenAI 预印本的图估计和带标记的 Type II 等输入直接证明无速率版，非对输入的重证，不主张优先权。本文为研究稿，未经同行评议。

### 1. The distinction between sizes and names

Let $p$ be uniform on the primes $x<p\le2x$, with $x$ real, and $U$ uniform on the integers $x<U\le2x$. We compare distributions, not a prescribed joint sampling of $p,U$. For a fixed $0<\delta<1$ set

```math
D_x=\{n\le2x:P^-(n)>x^\delta\},\qquad
 R_x(u)=\prod_{\substack{q\ \mathrm{prime}\\ q>x^\delta}}q^{v_q(u)} .
```

We include 1 and put $P^-(1)=\infty$. By unique factorization, observing $R_x$ means observing the full list of primes above the threshold, **with their integer values and multiplicities**. One does not observe the complementary factor $u/R_x(u)$, or $u$ itself.

**Theorem 1 (implication of preprint inputs).** With the analytic inputs specified below,

```math
\begin{split}
 \sum_{n\in D_x}\left|
      \frac{\pi(2x;n,1)-\pi(x;n,1)}{\pi(2x)-\pi(x)}
                           -\frac1{\varphi(n)}\right|&=o_\delta(1),\\
 d_{\rm TV}\big(\mathcal L(R_x(p-1)),\mathcal L(R_x(U))\big)
                                               &=o_\delta(1).
 \end{split}                                                   \tag{1}
```

Here TV is half the sum of absolute discrepancies. The second assertion compares to a uniform **integer**, not an independent family of geometric random variables. It controls every event on the indicated integer labels, including a worst event chosen anew at each scale. The first assertion concerns one residue and only rough moduli, not unrestricted level-one distribution. There is no rate asserted, nor any prescribed $\delta(x)\to0$.

**Inputs and scope.** We take as inputs the following parts of OpenAI, *The Poisson–Dirichlet law for prime predecessors* (24 September 2026), denoted by [O]. Links below point to the source at one fixed commit.

* The [one-sided marked Type II theorem][T] and the [two general graph inputs][G] as formulated there. The latter incorporate results of its companion on weighted dilation graphs. We use the endpoint-independent reduction in [O, §6][R] with those inputs.
* The [elementary and analytic lemmas of §2][E], notably the logarithmic phase bound on progressions and the block sieve, and the local Mellin and divisor-model lemmas in §6.

This is a deduction from those preprint estimates, **not** an independent validation of them. The [stated two-sided theorem][C] in O has unweighted long slots; it is **not** being quoted with arbitrary coefficients. We prove the needed change in §§3–4 and check the extraction in §§5–6. The main law in O is about normalized logarithms. Weak convergence of sizes alone would not justify (1).

For comparison, [Ford, Theorem 1][F] studies the small-prime range and an independent model. [Plasma AI, Theorem 2.1 and §3][P] uses a quantitative rectangle estimate with up to three slots, weights independent of the final slot and a shrinking margin; an auxiliary prime then permits weights on one or two slots. Here we keep fixed positive margins during extraction, allow an arbitrary bounded weight on **all** labels at once and use no spare long prime. Our argument gives no substitute for their rate. No priority claim is made.

**Overlap with Bansemer–Breyer.** The conclusion (1) also follows, with a rate, from a different stated input. In their two 8 December 2026 preprints, Bansemer and Breyer assume their bilinear hypothesis T1(1). See [the main paper, Theorem 4.1][BB4] on progressions and [Theorem 9.8][BB9] on total variation, the latter comparing to a Hardy–Littlewood weighted model and retaining even more information outside a window of primes. In particular it would be misleading to present the observation of integer labels as new. We give a direct route from the specified estimates in O, not a verification of T1(1) or an assertion that the two sets of hypotheses are equivalent.

For clarity, here is the deduction from [their companion, Proposition 3.9][BB3], which does not require passing through the weighted model. Use shift $a=-1$ at both endpoints $z=x,2x$, and $t=\delta\log x/\log z$. Put $L=\log x$. For fixed $\delta$ and large x, $t\ge(\log z)^{-1/4}$. Their arbitrary real weights of modulus at most one on squarefree rough d give, by testing signs, an absolute discrepancy sum at each endpoint

```math
\sum_{\substack{d\le 2x\\d\ {\rm squarefree}\\P^-(d)>x^\delta}}
 \left|\pi(z;d,1)-
  \frac{\operatorname{li}(z)}{\varphi(d)}
  {\bf1}_{d\le z\exp(-\sqrt{\log z})}\right|
 \ll_{\delta,\epsilon}\pi(x)L^{-1/2+\epsilon}.
```

Extending the sum beyond $z+1$ adds zeros. Restoring the main term up to $2x$ costs $O_\delta(\pi(x)L^{-1/2})$, by the reciprocal tail calculation after (5) below. The nonsquarefree d cost $O_\delta(x^{1-\delta})$ in the count, by the bound $K_\delta$ below and the union bound for $q^2\mid p-1$, $q>x^\delta$; their reciprocal mass is $O_\delta(x^{-\delta})$ by the same divisor sum with Euler products. Subtract, normalize using the classical prime number theorem with logarithmic saving, and apply the inversion in §2. The integer rounding cost there is $O_\delta(1/L)$: to count $d>1$, write $d=vq$ with q prime, and sum $O_\delta(x/(vL))$ over rough v. This gives $O_{\delta,\epsilon}(L^{-1/2+\epsilon})$ in both lines of (1) **on their stated input**; we do not claim that rate in our proof from O.

The point of the proof is that the exceptional Mellin times can be treated by the **remaining integer** after the prescribed large factors have been removed. A mean-square error must first be put back at the long scale. Taking its mean square separately at each short remaining length would lose the required estimate.

### 2. From an interior estimate to the exact lists

Put $L=\log x$. We shall prove the following statement.

**Proposition 2.** Fix $0<\eta<1/4$. For every array $0\le a_n\le1$ on $D_x\cap[1,x^{1-\eta}]$ define

```math
f(u)=\sum_{n\mid u}a_n,\qquad C=\sum_n a_n/n,                 \tag{2}
```

extending the array by zero. Then for any fixed nonnegative smooth $\Phi$ compactly supported in $(0,\infty)$,

```math
\sum_{p\ \mathrm{prime}}\Phi((p-1)/x)\{f(p-1)-C\}=o(x/L),        \tag{3}
```

uniformly over the arrays. No multiplicativity or regularity is assumed. For example, an arbitrary joint test on a tuple of prime factors listed in decreasing order is allowed.

On $1\le u\le x^B$, $|f(u)|\le2^{B/\delta}$ for fixed B, since there are at most $B/\delta$ visible factors counted with multiplicity. Also

```math
\sum_{n\in D_x}\frac1n
       \le \prod_{x^\delta<q\le2x}(1-1/q)^{-1}\ll_\delta1
```

by Mertens, with $q$ prime throughout. These bounds include the case $C=0$ and are independent of the chosen array. In (3), approximating the sharp interval $(1,2]$ by a fixed smooth cutoff with transition width $\epsilon$ costs $O_\delta(\epsilon x/L)+o_\epsilon(x/L)$ by the prime number theorem, including the unit shift of endpoints. Let $\epsilon\downarrow0$ after $x\to\infty$. For $b_p(n)=\Pr(n\mid p-1)$, apply the resulting estimate to the positive-discrepancy and negative-discrepancy subsets separately to get

```math
\sum_{\substack{n\in D_x\\ n\le x^{1-\eta}}}
                    |b_p(n)-1/n|=o_{\delta,\eta}(1).                \tag{4}
```

The arrays used here generally are not sums of a bounded number of rectangle tests.

Here is an independent endpoint bound, to avoid using any limiting law to discard the wall. For $n>x^{1-\eta}$ with $n\mid p-1$ write $p=mn+1$, $m\le 2x^\eta$. Fix m. Count $n\le2x/m$ for which neither $n$ nor $mn+1$ is divisible by any prime in

```math
5\le q\le z_0=x^{\min(\delta/2,1/50)} .
```

All the desired n are included. The bad density is $2/q$ if $q\nmid m$, $1/q$ otherwise; CRT gives remainder $O(2^{\omega(d)})$ at squarefree d. The [block upper sieve][S] with depth 2 applies since the densities are at most $2/5$ with bounded mass on $(w,w^2]$. The surviving count is

```math
\ll_\delta \frac{x}{mL^2}\frac m{\varphi(m)}
                  +z_0^{10}\log(2z_0).
```

Indeed the Euler product is at most a constant times
$\prod_{5\le q\le z_0}(1-1/q)^2\prod_{q\mid m}(1-1/q)^{-1}$;
the remainder uses $2^{\omega(d)}\le\tau(d)$. Since
$\sum_{m\le y}1/\varphi(m)\ll\log(2y)$, by expanding
$m/\varphi(m)=\sum_{d\mid m}\mu^2(d)/\varphi(d)$, we have

```math
\sum_{\substack{n\in D_x\\ n>x^{1-\eta}}}b_p(n)
                         \ll_\delta\eta+L^{-1}.                    \tag{5}
```

The same estimate holds for $\sum 1/n$ over this tail: write $n=vq$, overcounting if necessary. For each v the prime q ranges above $x^\delta$ in an interval of endpoint ratio at most $2x^\eta$, of reciprocal mass $O_\delta(\eta+L^{-1})$ by Mertens. Sum $1/v$ as before. Thus we may take the limit superior in (4) with the tail restored and then let $\eta\downarrow0$. Replacing $1/n$ by $1/\varphi(n)$ costs $O_\delta(x^{-\delta})$ in total, since $n/\varphi(n)=1+O_\delta(x^{-\delta})$ on $D_x$.

Finally $b_U(n)=\Pr(n\mid U)=1/n+O(1/x)$, and $|D_x|=o(x)$ by sieving out any fixed finite initial set of primes, then enlarging the set. To see the precise comparison, put
$\Delta(v)=\Pr(R_x(p-1)=v)-\Pr(R_x(U)=v)$.
For $n\in D_x$, $b_p(n)-b_U(n)=\sum_{v\in D_x:n\mid v}\Delta(v)$. Its inverse at n is the sum over the same multiples with coefficients $\mu(v/n)$. Since every $v\in D_x$ has at most $K_\delta=2^{\lceil2/\delta\rceil}$ divisors for large x, both transforms have column sums in absolute value at most $K_\delta$. Hence

```math
\frac{2}{K_\delta}d_{\rm TV}\ \le\
     \sum_{n\in D_x}|b_p(n)-b_U(n)|
                     \ \le\ 2K_\delta d_{\rm TV}.                  \tag{6}
```

This proves Theorem 1 from Proposition 2, with no squarefree restriction.

### 3. The two-sided interface

Here and below $L^{O(1)}$ may depend on the fixed data and the requested precision but never on the array in (2). We spell out which parts of [O, §6][C] are unchanged and where an additional estimate is needed.

Use the following marking scheme from O. The inert bands are the primes between $\exp(L^{a_i})$ and $\exp(2L^{a_i})$, with $K$ fixed distinct exponents $a_i\in(.1,.2)$. In any group g of primes write $\omega_g(u)$ for the number of distinct divisors from the group and $V_g=\sum_{r\in g}1/r$. Fix $q_0=q_1=1/2$ as damping parameters. Put

```math
{\cal W}(u)=\prod_{g\ \mathrm{inert}}
          q_1^{\omega_g(u)-1}\omega_g(u)/V_g .
```

The active groups consist of $\asymp\log L$ disjoint small groups with log primes in $[L^{.27},L^{.36}]$, and $\asymp\log L$ disjoint big groups with log primes in $[L^{.39},L^{.46}]$, the latter full prime intervals. Use all the fixed bounds of [O, §6, lines 10–53][M], in particular $V_g\asymp1$. Delete all active prime powers in u to form $u_*$.

For prescribed nonnegative integers $t_g=O(1)$, represent $t_g$ ordered distinct divisor primes from each active group g. Define

```math
W_{\bf t}^{b}(u)=
     \prod_g\left(q_0^{\omega_g(u)-t_g}V_g^{-t_g}\right)
                \sum_{\rm lists} b({\rm lists}),\qquad |b|\le1 .
```

The product here is only over active groups. Empty sets of choices give zero. Use $W_1$ for all $t_g=1,\ b=1$. All such weights are $O(L^{O(1)})$, since the exponential damping absorbs the falling factorials in each group.

**Lemma 3.** Let $G(v)=G(v_*)$, $|G(v)|\le L^B\tau(v_*)^B$ for fixed B. Uniformly under the above hypotheses, for every fixed smooth compactly supported $\Psi$ on $(0,\infty)$ and $A>0$,

```math
\sum_{w\ge1}\frac{\Psi(w/x)}w
       {\cal W}(w)(f(w)-C)G(w+1)W_1(w)W_1(w+1)
                                      \ll_A L^{-A}.                  \tag{7}
```

**Reduction used in the proof.** Apply the [general graph transference and residual ideal family inputs][G] with final mark count and shift both one. The reduction in [O, §6, lines 260–553][R] applies to
$F(w)={\cal W}(w)(f(w)-C)$ for the following reasons.

1. At all position scales in the reduction $w=x^{1+o(1)}$, F is bounded independently of the active family, and $F(rw)=F(w)$ for every active prime r, even with multiplicity. The fixed inert factor is disjoint from the active groups. In particular, for a represented list with product P the squared endpoint norms summed over multiples of P in a position dyad of length X are $O((X/P)L^{O(1)})$, using $v_*\mid v/P$ on the G side. Summing over lists with the graph normalization costs at most one in harmonic mass. The extra half-damping at either end is at most one. Thus the norm exponents used **before** choosing the determinant parameter J are independent of J, and the first vector is independent of the actual list choices. The source's cutoff separation at $|\zeta|\le L$ costs the same.
2. Dividing out the common labels preserves F and G. The estimates there restoring excluded shared or free collisions use only these bounds and divisor moments, not any slot restriction. The raw term is exactly (7), and comparison terms have free shift a product of two independent big-group products. Their kernels separate at a fixed log-power cost into bounded tests on those products and the two sets of big marks. This leaves the first endpoint in the form

```math
{\cal U}(w)=\psi(w/Y)w^{i\sigma}(f(w)-C)H_1(w),\qquad
 H_1={\cal W}W_{\bf t}^{b},                                      \tag{8}
```

with $t_g=1$ on all small groups, b depending only on big marks, and $|\sigma|$ and the needed derivatives of the compactly supported cutoff bounded by fixed log powers. Here

```math
Y=xH',\qquad
 e^{2L^{.39}-O(1)}\le H'\le \exp(O(L^{.46}\log L)).
```

3. The global squared norms in comparison sums are $O(YL^{O(1)})$ by the same bounds. The bilinear multiplier estimate, independent of the endpoint, removes the complement of the arcs of width $H^{-1}$ at fractions $h/k,\ k\le L^B$, with $H=H'/L^B$ and B a sufficiently large fixed exponent (enlarge the earlier B if needed). Parseval on the second endpoint and the [local Mellin lemma][LM] on the first, with the high tail bounded by the ordinary Dirichlet mean square, therefore reduce (7) to

```math
\int_{|t|\le T}\left|\frac1Y\sum_w
       {\cal U}(w)e(hw/k)w^{it}\right|^2\,dt\ll_A L^{-A},
 \qquad T=LY/H=xL^{B+1},\qquad e(v)=e^{2\pi i v},                  \tag{9}
```

for every fixed precision, chosen after the comparison costs. These are exactly the scales in [O, §6, lines 538–553][LM]. The only properties of (2) used so far are boundedness at fixed powers and invariance under deletion of marks. No uniformity in a growing number of long factors has been assumed.

### 4. Mellin energy without a free long prime

We now prove (9). We use the [truncated divisor model of O][DM]: for either $H_1$ in (8) or the weight $H_2$ obtained by setting $t_g=0$ in one small group, there is an approximation

```math
H_0(v)=\sum_{d\mid v} A_d,\qquad
 d\le\exp(O(L^{.47})),\qquad \sum_d |A_d|/d\ll L^{O(1)},
 \qquad
 \sum_{v\asymp R}|H_i(v)-H_0(v)|^2\ll_N R L^{-N}.                 \tag{10}
```

Here $i=1$ or 2, the model can differ in the two uses, the error holds on every dyad for every fixed N, and d has only active and inert prime factors. That lemma allows all the bounded big-mark tests b in (8). In particular both d and any n in (2) are coprime to k for large x, and $(n,d)=1$.

Combine the subtraction in (2) with its coefficients: $c_n=a_n-C{\bf1}_{n=1}$. On the indicated support

```math
\sum c_n/n=0,\quad \sum |c_n|/n\ll1,\quad
 \sum |c_n|\ll x^{1-\eta},\quad \sup_{v\le x^2}\sum_{n\mid v}|c_n|\ll1.       \tag{11}
```

At $|t|\le L^{B'}$ with any fixed $B'$, expand $w=nv$, $H_1(nv)=H_1(v)$, and use (10) on scale $Y/n$. The total normalized error is $O_N(L^{-N})$ by Cauchy and (11), renaming N. After $v=dm$, smooth summation on the k progressions gives for each $n,d$ the main term

```math
\frac1{nd}\left(\frac1k\sum_{a\bmod k}e(ha/k)\right)
        \int\psi(z)(Yz)^{i(t+\sigma)}\,dz .
```

The normalized error per pair is $O(Y^{-1}L^{O_{B'}(1)})$ by total variation, and $Y/(nd)\ge x^{\eta-o(1)}$. Thus the summed error is $O(x^{-\eta+o(1)})$. The main terms cancel by (11). This proves (9) on the low range, with arbitrary fixed $B'$.

For large t, extract one represented prime r of one small group g. Off the integers divisible by the square of a prime in g, one has exactly

```math
H_1(w)(f(w)-C)
       =\frac1{V_g}\sum_{\substack{r\in g\\r\mid w}}
           H_2(w/r)\sum_{n\mid w/r}c_n .                            \tag{12}
```

Indeed the removed prime does not occur in n, the damping is unchanged and the list test does not use its value. The exceptional set has relative count $O(\exp(-cL^{.27}))$, with both sides bounded by fixed log powers. The [coefficient-independent mean squares][MS] on scales Y and $T=o(Y)$ make this error negligible in (9).

Split $w=rv$ into dyadic ranges $r\asymp P,\ v\asymp R,\ PR\asymp Y$, and separate the residue classes of r and v modulo k. Fourier inversion of the cutoff in logarithmic size separates the two variables with a common translation of t. There are only $L^{O(1)}$ cases. To justify the Fourier tails, recombine the uncut product in each box: the coefficients after normalization have squared sum $\ll L^{O(1)}/Y$, since each w has $O(L)$ prime divisors. The mean square on every translated time interval of length $2T$ is then at most $L^{O(1)}$. The Fourier density has log-power $L^1$ cost by two integrations by parts, and tails beyond a sufficiently large fixed log power give any required saving by smoothness (the separated cutoffs in [R] are fixed smooth cutoffs with log-power twists). Choose the low-time exponent $B'$ after these shifts and $\sigma$. It suffices to estimate products

```math
P_g(t)D_R(t),\quad
 P_g(t)=P^{-1}\sum_{\substack{r\asymp P\\ r\in g}}b_r r^{it},\quad
 D_R(t)=R^{-1}\sum_{\substack{v\asymp R\\v\equiv a\bmod k}}
          v^{it}\sum_{n\mid v} c_n H_2(v/n),                        \tag{13}
```

in integrated square on $L^{B''}\le |t|\le 2T$, with $B''$ as large as needed then $B'$ larger. We used $H_2(v/n)=H_2(v)$; $|b_r|\ll L^{O(1)}$ includes the class restriction. No slot prime has been separated.

Here $\log P\in[cL^{.27},L^{.36}]$ and $R/T\asymp H/(LP)\to\infty$. Therefore $D_R$ has integrated square at most $L^{O(1)}$ on this range. This disposes of the region $|P_g|\le L^{-B_0}$ on choosing $B_0$ large. The exceptional region fits inside

```math
\exp(O(L^{.9}))\quad\text{unit intervals}.        \tag{14}
```

For completeness, as in [O, §6, lines 774–801][EX], take $Z=8T+8,\ j=\lfloor\log Z/\log(2P)\rfloor$. The squared coefficient norm of $P_g^j$ is at most $j!(L^{O(1)}/P)^j$ by unique factorization. Sample an exceptional time in each occupied integer unit interval, splitting into three classes to ensure spacing. The [spaced mean square][MS] bounds the number by $ZL^{O(1)}j!(L^{O(1)+2B_0}/P)^j$, giving (14) since $ZP^{-j}\le2P\,2^j$ and $j=O(L^{.73})$.

**Recombine before taking the mean square.** Use (10) with $i=2$ in (13). If $E=H_2-H_0$, then

```math
\sum_{v\asymp R}\left|\sum_{n\mid v} c_n E(v/n)\right|^2
   \ll\sum_n |c_n|\sum_{m\asymp R/n}|E(m)|^2
   \ll_N R L^{-N}.                                                 \tag{15}
```

The first bound uses the final bound in (11). Apply the Dirichlet mean square **at scale R**, not $R/n$. Since $R\gg T$, this error, including the bounded log-power cost of $P_g$, is negligible even on the full time interval. Thus no factor $T/(R/n)$ has been paid.

The model part is a sum over $n,d$ with weights $c_n A_d(nd)^{it}/(nd)$ of normalized sums of $m^{it}$ at lengths $R/(nd)\ge x^{\eta-o(1)}$, on the class $a(nd)^{-1}\bmod k$. Absolute coefficient mass is $L^{O(1)}$. Up to $|t|=\exp(L/(\log L)^2)$, integral comparison on progressions bounds the result by

```math
L^{O(1)}(|t|^{-1}+x^{-c_\eta}).
```

Its square integrates to an arbitrarily small log power from $L^{B''}$ up to that cutoff on taking $B''$ large, even with the trivial bound for $P_g$. Above the cutoff, [O, §2, logarithmic phases on progressions][LP] applies: the lengths lie between $\exp(L/(\log L)^2)$ and $2x^5$, and $2T\le4x^3$. The result is

```math
\ll L^{O(1)}\exp(-L/(\log L)^{C_3})
```

for fixed $C_3$. This pays for all the intervals in (14). This proves (9) and Lemma 3. The exponents $B_0,B''$ may be selected after the fixed case count and Fourier $L^1$ loss; the low range is enlarged last. In particular the proof never needs a pointwise exponential-sum estimate for primes weighted by the array.

### 5. Extraction with the array retained

We check the passage to primes, using the sieve and allocation argument of [O, §7][E7]. This check matters: a log-power loss multiplying a qualitative term would not be harmless. Fix

```math
0<c_0<\min(\eta,\delta)/2,\qquad
       W=\exp(L^{.24}),\quad V=\prod_{r\le W}(1-1/r),
```

where products over r in sieve formulas are over primes. For any fixed collection of disjoint inert arrays, write $M(H)$ for expectation replacing their divisor hits by independent Bernoulli variables of means $1/r$. For a single K-band array, $m_{\cal W}=M({\cal W})\asymp_K1$ and $M({\cal W}^2)\ll_K1$, independently of the fixed exponents for sufficiently large x. Indeed each band has harmonic mass tending to $\log2$, and exactly one hit has probability bounded below.

For H a product of at most two array weights, repetitions allowed, use the [summed progression argument][PR] to obtain

```math
\sum_{d\le x^{c_0}}\left|
     \sum_{d\mid u+1}\Phi(u/x)H(u)f(u)
       -\frac{x}{d}\left(\int\Phi\right) M(H) C
          \right|\ll_A x L^{-A}.                                   \tag{16}
```

This includes $f=C=1$. To check the uniformity, expand one or two ordered hits per band, taking their union in a repeated band. The remaining damping is a product of $1-(1-q_1^j){\bf1}_{r\mid u}$, with j the band multiplicity. Truncate at $\lfloor L^{.01}\rfloor$ additional hits. The represented unions have bounded reciprocal coefficient mass; the next-degree nonnegative Bonferroni majorant has reciprocal mass $O_A(L^{-A})$ by the factorial denominator. All the divisors used are $x^{o(1)}$ with ordinary total absolute coefficient mass $x^{o(1)}$. In $u=nv$ all n in (2) are coprime to d and the band primes. CRT gives the model with primes dividing d forced absent, plus $O_\Phi(1)$ per progression. The total rounding cost is at most
$x^{c_0+o(1)}\sum a_n\ll x^{1-\eta+c_0+o(1)}$;
the missing Bernoulli hits cost $O(L\exp(-L^{.1}))$ per model average. This proves (16), also for bounded fixed linear combinations of H.

Fix a sufficiently large even h, let $\gamma=c_0/(4h+3)$, $z=x^\gamma$. The [block sieve][S] at depth h on $u+1$, applied separately to the positive weights $\Phi{\cal W} f,\Phi{\cal W}$, uses moduli at most $z^{4h+2}<x^{c_0}$. Subtraction cancels the main terms and gives

```math
\limsup_{x\to\infty}\frac{L}{x m_{\cal W}}
  \left|\sum_{P^-(u+1)>z}\Phi(u/x){\cal W}(u)(f(u)-C)\right|
                    \ll_{\delta,\eta,\Phi} e^{-h}/\gamma .         \tag{17}
```

The bound is independent of the array and K since both principal errors carry $m_{\cal W}$, and (16) disappears before any parameters change.

For composites $u+1$ the ordered prime factorizations have $2\le j\le2/\gamma$ factors exceeding z. We may count with $1/j!$, since square exceptions cost $O_{j,K,\delta}(x/z)$. As in [O, §7, lines 249–315][TY], replace each prime slot by

```math
a(m)={\bf1}_{m>z}{\bf1}_{P^-(m)>W}/(V\log m).
```

For clarity, telescope one slot at a time with the others multiplied into v. On each product dyad both variables exceed $x^{\gamma/2}$. The rough-supported coefficient of v is bounded by $L^{O_j(1)}\tau_j(v)$, where $\tau_j$ counts ordered j-fold factorizations. Fixed divisor moments permit truncation at a fixed log power with any desired log saving in mass. Replace $\Phi((mv-1)/x)$ by $\Phi(mv/x)$ at cost $O(x^{-1})$ per weight and Fourier-separate the cutoff in log size. Clip $f-C$ globally and normalize to modulus at most 1, leaving its values on the working range unchanged apart from that fixed normalization. Its invariance under multiplying by any inert prime holds globally. These are exactly the hypotheses of [the one-sided estimate][T]. All truncation exponents, dyadic costs and precision targets can be fixed in terms of the j range, $\Phi,\delta,\eta$ before K, because $\mathcal W$ is bounded for fixed K and costs no power of L. Choose K sufficient for all j, independently of the particular exponents. The total replacement error is $o(x/L)$.

We recall why the remaining j-fold sum is covered by (7). Use the candidate groups of [O, §7, lines 319–385][AL]: consecutive bands of primes with log in $[y,2y)$ starting at $L^{.28}$ up to $L^{.35}$, and likewise from $L^{.40}$ up to $L^{.45}$, doubling y and using only complete bands. Remove all candidate prime powers in m to form $\bar m$, and replace the coefficient by

```math
\widetilde a(m)={\bf1}_{P^-(m)>W}{\bf1}_{\bar m>z}/(V\log\bar m)
```

with zero understood below threshold. This costs $o(x/L)$ absolutely. Indeed each product dyad has positive mass $O(x/L^j)$ by the rough counts; there are $O(L^{j-1})$ such dyads. On an unrestricted dyad for one variable the mean of $\log(m/\bar m)$ is $O(L^{.45})$, so values exceeding $L^{.9}$ cost a relative upper bound $O(L^{-.45}/V)=O(L^{-.21})$. The threshold strip of width $L^{.9}$ in log size meets $O(L^{j-1-.1})$ dyads since $j\ge2$. Elsewhere the relative logarithm error is $O_\gamma(L^{-.1})$. The bounded factor $\Phi\mathcal W(f-C)$ does not affect these absolute estimates.

Put $v=\prod m_i,\ u=v-1$. For each candidate group independently, conditionally on the tuple, use a success probability

```math
s_g=c\,q_0^{\omega_g(u)-1}\frac{\omega_g(u)}{V_g}
          (q_0/j)^{\omega_g(v)-1}\frac{\omega_g(v)}{V_g},
```

with c a sufficiently small fixed positive constant. The [full-box success calculation][SU] is independent of f. Specifically, for independent rough integers on full factor dyads, CRT with a depth $C'\log L$ Bonferroni truncation among primes $\le W$ gives relative $o(1)$ error for every residue at any fixed number of candidate primes: all counting moduli are $x^{o(1)}$. The two disjoint hit probabilities at r in the residue model are $(r-1)^{j-1}/r^j$ and $1-(1-1/r)^j$. The group means are $V_g+o(1),jV_g+o(1)$; every fixed factorial moment for one or two groups has the model value up to uniform $o(1)$. The factorial moments in the model at order t are bounded by $C_j^t$ for the combined counts. Thus truncating counts at a large fixed value and using Bonferroni for each bounded count, then sending the truncations to infinity, transfers the one- and two-group success expectations. Exactly one of each hit has uniformly positive model probability. Success means are consequently bounded below, with pairwise covariance $o(1)$. Chebyshev removes outcomes having fewer than $c'\log L$ successes of either kind, for sufficiently small fixed $c'>0$. Their total absolute cost is $o(x/L)$ by the full-dyad bound, **before** any signed expansion.

Expand the failure factors $1-s_g$ only on the retained outcomes. This gives at most $3^{O(\log L)}$ terms, each using an active set of both kinds of the sizes required in §3. Ignore candidate prime squares in v temporarily; their total count $O(x\exp(-c''L^{.28}))$ absorbs all log powers and fixed divisor moments by Cauchy. For a given active set, write $v_*$ as in §3 and set

```math
G(v)=\sum_{e_1\cdots e_j=v_*}\prod_i\widetilde a(e_i).
```

This depends only on $v_*$ and satisfies the bound for G in Lemma 3. Active primes may be assigned to any of the j factors without changing the stripped coefficients. If there are m active hits in v in total and s active groups, the resulting $j^m$ changes $(q_0/j)^{m-s}$ into $j^s q_0^{m-s}$. Hence, after restoring the square exceptions, each term is precisely (7) times x and a log-power bounded constant, with $\Psi(t)=t\Phi(t)$. This is the [allocation identity of O][AC]. Take the precision there after the signed costs. This proves that every composite contribution in (17) is $o(x/L)$, uniformly in (2).

### 6. Removing the inert weight

After subtracting the composites we obtain (17) for primes alone. At fixed h and sufficient K take b disjoint inert arrays with K bands each, for arbitrary fixed b. Their normalized average minus one has square

```math
Z(u)=\left(b^{-1}\sum_{i=1}^b
                       {\cal W}_i(u)/m_{{\cal W}_i}-1\right)^2 .
```

Independence in the divisor model gives $M(Z)\ll_K 1/b$. Apply (16) without f and the nonnegative upper sieve at depth 2 and threshold $x^{c_0/20}$ to $\Phi Z$, as in [O, §7, lines 617–693][DE]. The limit superior of its prime sum times $L/x$ is $O_K(1/b)$ with the fixed cutoff and sieve data. By Cauchy, the limit superior of the absolute value in (3) times $L/x$ is at most

```math
C_{\delta,\eta,\Phi}\,e^{-h}/\gamma+
                           C_{K,\delta,\eta,\Phi}\,b^{-1/2}.
```

All estimates were uniform in the array, including if it is chosen after x. First let b grow with h and K fixed in this last bound; then let h grow with a new sufficient fixed K at each step. This proves Proposition 2 and hence (1).

**An observation on what can be marked.** If $M_x$ is any deterministic map of the complete visible list, its laws in the two experiments also differ by $o_\delta(1)$ in TV, simply by taking inverse images. The map can use all the siblings jointly or factor their predecessors recursively. This assertion does not replace subtrees by independent samples in TV. Even the next child list of a known prime is a deterministic function of that prime. A separate limiting argument is needed to obtain independence after passage to log sizes.

[O]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/01-introduction.tex#L1-L48
[T]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/03-determinant.tex#L36-L65
[G]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L99-L258
[R]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L260-L553
[E]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/02-preliminaries.tex#L36-L271
[C]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L55-L97
[S]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/02-preliminaries.tex#L237-L271
[M]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L10-L53
[LM]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L488-L553
[DM]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L563-L633
[MS]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/02-preliminaries.tex#L73-L114
[EX]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L774-L801
[LP]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/02-preliminaries.tex#L144-L173
[E7]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L1-L55
[PR]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L56-L192
[TY]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L249-L315
[AL]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L319-L386
[SU]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L388-L515
[AC]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L516-L615
[DE]: https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L617-L693
[F]: https://arxiv.org/pdf/2408.03803#page=3
[P]: https://github.com/plasma-ai/erdos-408/blob/main/paper/totient_iterates.tex#L103-L147

[BB4]: https://zenodo.org/records/24986033/files/Bansemer-Breyer_Multiplicative-functions-on-shifted-primes.pdf?download=1#page=30
[BB9]: https://zenodo.org/records/24986033/files/Bansemer-Breyer_Multiplicative-functions-on-shifted-primes.pdf?download=1#page=72
[BB3]: https://zenodo.org/records/24986379/files/Bansemer-Breyer_Shifted-primes-further-consequences.pdf?download=1#page=29
