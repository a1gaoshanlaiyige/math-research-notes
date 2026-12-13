# Dyadic log windows for hereditary prime sets
## A self-contained sieve for the lower tails of Pratt height and Carmichael iteration

*Research draft. No distribution hypothesis, results on entropy, or other manuscript of this project are needed. No external verification or priority claim.*

> **导读**　设保留素数 p 就必须保留 $`p-1`$ 的所有素因子，B 是所留素数的欧拉积。我们从一个两类初筛出发。追踪最大子素数时，粗处理每个乘子的损失会沿整条链相乘。这里在嵌套的小素数模上分别计算整条链的费用，再用 Hölder 合并，保留大维数筛给出的节约。结果给出一个随 B 指数增长的窗口。在更远的尺度上，若同一对数壳内的链长有上界，还能把整个模数的代价只付一次。高度有界的素数集自动适用。这说明两种高度都有内禀坐标上的双指数左尾，但没有确定正常阶。

### 1. Results

Call a proper subset S of the primes hereditary if
$`p\in S`$ implies $`q\in S`$ for every prime $`q\mid p-1`$.
Write

```math
 \mathcal S=\{n\ge1:p\mid n\Rightarrow p\in S\},\quad
 B=\prod_{p\in S}(1-1/p)^{-1}=\sum_{n\in\mathcal S}1/n,\quad
 v_x=(\log x)/B .
```

The letters $`p,q,\ell`$ in divisibility conditions and prime sums denote primes. Use natural logarithms. Finiteness of B is recalled below.

[Ford, Theorem 1](https://arxiv.org/pdf/1212.3498v2#page=1) gives $`O_{p_0}(X^{1-\delta(p_0)})`$ for the number of members of S through X when a prime $`p_0`$ is missing. Our concern is an estimate with absolute constants expressed through B, including a region where S varies with X. Our unrestricted estimate does **not** give a power saving in X as $`X\to\infty`$ for fixed S. The stronger estimate below has a separate chain hypothesis.

Take N uniform in the integers or in the primes, either through X or in $`(X,2X]`$, with $`X\ge3`$. Set

```math
 K=v_X,\quad J(v)=\max(1,\log(2+Bv)/(100B)),\quad f(v)=v/J(v)
                       \qquad(v\ge0).
```

**Theorem 1.** Uniformly over hereditary S, for absolute $`a,C>0`$,

```math
 \Pr(N\in\mathcal S)\le C e^{-a f(K)},\qquad
 \sum_{p\in S}\frac{e^{a f(v_p)}-1}p
       +\frac1B\sum_{m\in\mathcal S}\frac{e^{a f(v_m)}}m\le C.          \tag{1}
```

Thus for each fixed $`A>0`$ the probability bound has exponent $`a_A K`$ throughout $`0\le K\le e^{AB}`$. The scale B cannot uniformly be replaced by $`o(B)`$ in a bound with a fixed unbounded increasing exponent: take all primes through z and $`X=z/2`$, so $`B\asymp\log z`$, with probability one.

For $`y>1`$ let $`R_S(y)`$ count the maximum number of **edges** in a chain

```math
   e^y<p_l<\cdots<p_0\le e^{2y},\quad
        p_i\in S,\quad p_{i+1}\mid p_i-1 \quad(0\le i<l).
```

Take zero for an empty shell. A parent can have at most one child in this shell.

**Theorem 2.** Suppose for fixed $`A,C_*>0`$ that

```math
       R_S(y)\le \exp(AB)+C_*\,y/(\log y)^2
                              \qquad (y\ge\exp(AB),\ y\ge 3).           \tag{2}
```

Then (1) holds with the identity in place of f on the whole half-line. The constants now depend only on $`A,C_*`$. In particular this applies if every chain in S has length at most $`\exp(AB)`$. No claim that (2) holds for arbitrary S is used.

At a prime p, let $`H(p)`$ count **vertices** on a longest descending chain, each next prime dividing the current prime minus one. At an integer $`n>1`$ set $`H(n)=\max_{p\mid n} H(p)`$. Let $`J_\lambda(n)`$ be the number of iterations of Carmichael's function to reach 1. Both statistics vanish at 1.

**Corollary 3.** Fix $`Z=H`$ or $`J_\lambda`$. Put

```math
  S_h=\{p:Z(p)\le h\},\quad u_h=\log B(S_h),\quad T=\log\log X .
```

On the four samples, uniformly for all integers $`h\ge0`$,

```math
                 \Pr(Z(N)\le h)\le C\exp(-c e^{T-u_h}).              \tag{3}
```

The sequences $`u_h`$ need not be the same. No estimate of an explicit normal order is asserted. A further consequence, assuming a regular lower comparison on a positive proportion of primes as in [Ford–Konyagin–Luca, Theorem 6](https://arxiv.org/pdf/0904.0473#page=6) (FKL), is given in §8.

The proof of (1) links two calculations. A logarithmic derivative bound is possible because the child chosen at a split is the largest prime factor, even when it is far below the square root. On a whole path, the row sum in the residue calculation of [FKL, §2](https://arxiv.org/pdf/0904.0473#page=6) has an exact unweighted cancellation. We distribute the weight over several moduli to keep that cancellation. In (2) a second interpolation makes the **log** cost per step small.

### 2. The starting bound

Here and below, unindexed constants in the proof of Theorem 1 are absolute. We give the upper sieve calculation to keep track of variable dimension. In an interval of length at most $`3U`$, $`U\ge2`$, avoid $`\nu_\ell`$ assigned classes at each prime in a finite set, where $`1\le\nu_\ell\le h`$ and $`\nu_\ell\le\ell^{1/8}`$. Suppose all these primes are at most $`U^{c_0/h}`$ with $`c_0`$ sufficiently small. The number of survivors is at most

```math
       6U\prod_\ell(1-\nu_\ell/\ell)+O(U^{1/3}).                       \tag{4}
```

Indeed on squarefree products of the primes put $`g(r)=\prod_{\ell\mid r}\nu_\ell/\ell`$, $`b(r)=\prod_{\ell\mid r}\nu_\ell/(\ell-\nu_\ell)`$, including 1. With support $`d\le U^{1/8}`$ put $`G=\sum_{r\le U^{1/8}}b(r)`$, and solve
$`\sum_{r\mid d} g(d)\lambda_d=\mu(r)b(r)/G`$
by inversion. Then $`\lambda_1=1,\ |\lambda_d|\le1`$: for the latter, multiply the sum of $`b(s)`$ over $`s\le U^{1/8}/d,\ (s,d)=1`$ by $`\prod_{\ell\mid d}(1+b(\ell))`$ and compare with G. The form $`\sum_{d,e}\lambda_d\lambda_e g([d,e])`$ equals $`1/G`$ on expanding $`1/g((d,e))=\sum_{r\mid(d,e)}1/b(r)`$. Sum the square of $`\sum_d\lambda_d`$ restricted at each integer to d for which all prime factors hit the assigned classes. This majorizes the survivor indicator, with main term at most $`3U/G`$ and error $`O(U^{1/4}U^{1/32})`$ by counting classes modulo $`[d,e]`$. Under the unrestricted normalized b-weights the mean of $`\log r`$ is at most $`h\sum_{\ell\le U^{c_0/h}}\log\ell/\ell\ll c_0\log U`$. So at least half the product remains in G. This proves (4).

Let $`B(x)`$ be the product for B restricted to $`p\le x`$. At a prime $`p\in S\cap(x,2x]`$, sieve $`p\not\equiv0\bmod\ell`$ and additionally $`p\not\equiv1\bmod\ell`$ for each omitted prime $`\ell`$. Apply (4) with $`h=2,\ U=x`$, using $`\ell\le x^{c_0/2}`$ above a fixed bound. By Mertens, with $`y=\log x`$,

```math
 \#\{p\in S:x<p\le2x\}\ll\frac{x}{y}
          \min(1,B(x)/y)\qquad(x\ge3).                              \tag{5}
```

In fact the extra factor is at most $`\prod_{\ell\notin S,\ \ell\le x^{c_0/2}}(1-1/\ell)`$ times a constant. The error in (4) is harmless.

For completeness, $`B(x)=o(\log x)`$: missing a prime r removes all primes $`1\bmod r`$, whose reciprocals have divergent sum by Dirichlet's theorem in its reciprocal form. By (5),

```math
 B(2x)-B(x)\ll B(x)^2/(\log x)^2 .
```

Here the product over a dyad minus 1 is bounded by a constant times the reciprocal sum there. Thus $`1/B(x)-1/B(2x)\ll1/(\log x)^2`$; summing over dyadic multiples would give $`1/B(x)\ll1/\log x`$ if B were infinite. This proves finiteness without the power-saving theorem. In particular (5) gives

```math
                      \sum_{p\in S,\ \log p>y}1/p\ll B/y
                                        \qquad(y\ge B).             \tag{6}
```

### 3. Absolute parameters and induction

In §§3–6 let $`x_0`$ be the scale of the outer induction and now write $`K=v_{x_0}`$, $`J=J(K)`$. For $`t>0`$ put $`Q(t)=\prod_{\log\ell\le t}\ell`$. At large K use

```math
 D=\min(B,\tfrac1{100}\log(2+BK)),\quad Q=Q(D),\quad
 R=(2BK)^{100},\quad DJ=\tfrac1{100}\log(2+BK).
```

Then $`D\ge1`$, $`\log Q\ll e^D\le(2+BK)^{1/100}`$.

A family of h tests consists of primitive pairwise nonproportional affine forms $`a_i n+b_i`$ including n, with $`1\le a_i\le x_0,\ 0\le b_i\le h x_0`$ integral and $`1\le h\le K`$. Write
$`\Delta=Q^{-1}\#\{b\bmod Q:(\prod_i(a_i b+b_i),Q)=1\}`$.
For $`p=1+dt\in(x,2x]`$, $`1\le d\le x\le x_0`$, suppose that
$`\log(x/d)\ge B\max(K^{1/25},M h J)`$, $`M\ge1`$.
The number of t passing all the primality tests at p is at most

```math
       \frac{x}{d}(d,Q)\Delta
                     \left(\frac{C_1 h DJ}{\log(x/d)}\right)^h .       \tag{7}
```

In fact all tested primes exceed x. Each allowed p residue accounts for at most $`(d,Q)`$ residues of t. In one such class the interval length $`U=x/(dQ)`$ has $`\log U\ge\tfrac12\log(x/d)`$ for K large. Above R omit the primes dividing d, a slope or any pair determinant $`a_i b_j-a_j b_i`$. The log of the absolute product of these integers is $`O(h^2BK)`$; thus h times the reciprocal sum omitted above R is $`O(h^3BK/R)=O(1)`$. The other primes above R have h forbidden residues. Apply (4) up to $`U^{c_0/h}`$. Mertens and $`h^2\sum_{\ell>R}\ell^{-2}\ll1`$ give the upper bound $`U(C h\log R/\log U)^h`$; if the upper sifting limit is below R use the trivial estimate. The error is absorbed since $`(C h/\log U)^h\ge U^{-1/(Ce)}`$. This proves (7).

Fix a sufficiently large absolute number V, to be chosen **last**. Put

```math
 \alpha=\tfrac13,\quad \rho=\tfrac{19}{50},\quad
 a=\frac{\log V}{20V},\quad b=\frac{19\log V}{10V^{1/3}},\qquad
 F_J(u)=a u/J+b u^\alpha,\qquad G_J(u)=a u/J+\rho b u^\alpha .
```

The parameter a is local to the proof. Set $`W(m)=\prod_{\ell^r\parallel m}\exp(rG_J(v_\ell))`$.

The inductive bound is

```math
     \#\{p\in S:x_0<p\le2x_0\}
      \le C_0\frac{x_0}B\exp(-F_J(K)+F_J(K^{1/5}))
                         \qquad(K\ge1).                             \tag{8}
```

First take $`C_0\ge1`$ absolute covering (5), also on bounded x. For $`e^3\le K\le V`$, $`F_J(K)\le1.95\log K`$, by monotonicity of $`s^\alpha/\log s`$ and $`s/\log s`$. So (5) suffices in this range, and a fixed increase of $`C_0`$ covers $`1\le K\le e^3`$, independently of V. Work by dyadic ranges of $`x_0`$; at $`K>V`$ assume (8) at all $`x'\le x_0/2`$ with $`v_{x'}\ge1`$, each at its own J.

For the frozen J we then have

```math
   \sum_{\substack{p\in S\\p\le 2\sqrt{x_0}}}\frac{W(p)-1}p\ll1,\qquad
   \sum_{\substack{p\in S\\e^B<p\le 2\sqrt{x_0}}}\frac{W(p)}p\ll1 .    \tag{9}
```

For $`v_p\le 2e^3`$ use $`(W(p)-1)\ll v_p^\alpha`$ and Mertens by partial summation for the first sum, and Mertens directly on $`1<v_p\le2e^3`$ for the second. For larger v use dyads with lower endpoint $`e^{Bu}`$, $`u\ge e^3`$, having reciprocal mass, by (5) and (8),

```math
    \ll B^{-1}\min(u^{-2},\exp(-F_{J(u)}(u)+F_{J(u)}(u^{1/5}))).
```

Here $`2\sqrt{x_0}\le x_0/2`$ and the weight on that dyad is $`\le\exp(G_J(u)+O(1))`$. For $`u\le V`$, $`G_J(u)\le(0.05+1.9\rho)\log u<0.78\log u`$. For $`u\ge V`$,

```math
 \begin{split}
 F_{J(u)}(u)-G_J(u)-F_{J(u)}(u^{1/5})
   &\ge(1-\rho)b u^\alpha-a u^{1/5}-b u^{\alpha/5}\\
   &\ge1.1\log u .
 \end{split}
```

Indeed $`J(u)\le J`$, $`(1-\rho)1.9=1.178`$, and both subtractions are $`o(bu^\alpha)`$ uniformly as V grows. Thus summing $`O(B^{-1}u^{-1.1})`$ with step $`(\log2)/B`$ proves (9), with constants independent of how large V is taken.

### 4. A weighted average over complete paths

We give the argument also for later use. Let $`\mathcal P`$ be any finite subset of S, $`\mathcal M`$ the semigroup of integers supported on those primes. For $`l\ge0,\ \mathbf m\in\mathcal M^l`$ define

```math
  b_{i-1}=1+m_i b_i\quad(1\le i\le l),\qquad
  \Delta_t(\mathbf m)=\frac1{Q(t)}
       \sum_{b_l\bmod Q(t)}\prod_{i=0}^l 1_{(b_i,Q(t))=1}.
```

For $`t'\ge t`$ we have $`\Delta_{t'}\le\Delta_t`$.

**Path estimate.** Suppose W is completely multiplicative and on $`\mathcal P`$

```math
 \begin{gathered}
       1\le W(p)\le\sqrt p,\qquad \log W(p)\le c_1 v_p^\alpha
                                      \quad(v_p\le1),\\
       \sum_{p\in\mathcal P}(W(p)-1)/p
                   +\sum_{p\in\mathcal P,\ v_p>1}1/p\le C_2 .
 \end{gathered}
```

For $`c_1>0`$ sufficiently small and $`C_2`$ fixed, for $`1\le D\le B`$,

```math
  \sum_{\mathbf m\in\mathcal M^l}
          \Delta_D(\mathbf m)\prod_{i=1}^l\frac{W(m_i)}{m_i}
                   \le\frac{C_3}D\left(\frac{C_3 B}D\right)^l,         \tag{10}
```

where $`C_3`$ depends only on $`C_2`$. In (8) use $`\mathcal P=S\cap[2,2\sqrt{x_0}]`$, by (9) and $`a+b=o(1)`$.

For a completely multiplicative weight w equal to 1 on $`\log p\le t`$, take a unit $`r\bmod Q'=Q(t)`$, and $`d=(r-1,Q')`$. For $`1\le w(p)\le\sqrt p`$ on $`\mathcal P`$,

```math
 \sum_{m\in\mathcal M}\frac{w(m)}m
  \#\{y\bmod Q':(y,Q')=1,\ 1+my\equiv r\bmod Q'\}
 =1_{\{d\in\mathcal M\}}
           \prod_{\substack{p\in\mathcal P\\\log p>t}}
                                  (1-w(p)/p)^{-1}.                 \tag{11}
```

Indeed the residue count is $`\phi(d)`$ when $`(m,Q')=d`$, zero otherwise. In $`m=dn`$ all powers of primes dividing d are allowed in n; $`(\phi(d)/d)\prod_{p\mid d}(1-1/p)^{-1}=1`$. This includes $`Q'=1`$. If $`t\le B,\ \sum_{\mathcal P}(w(p)-1)/p\ll1`$, the product is $`O(B/(1+t))`$, using (6) beyond $`e^B`$ and Mertens on all primes below. Summing first from $`b_0`$ and then over each successor gives

```math
       \sum_{\mathbf m}\Delta_t(\mathbf m)
          \prod_i w(m_i)/m_i\le \frac{C}{1+t}
                              \left(\frac{C B}{1+t}\right)^l .       \tag{12}
```

The initial $`\phi(Q')/Q'`$ supplies the first factor.

Let $`t_j=D2^{-j-1}`$, ending at the first $`j_*`$ with $`t_{j_*}<\log 2`$. Put $`\lambda_j=(1-2^{-1/6})2^{-j/6}`$ for $`j<j_*`$, $`\lambda_{j_*}=2^{-j_*/6}`$, so $`\sum\lambda_j=1,\ \sum(j+1)\lambda_j\ll1`$. At cutoff $`t_j`$ take

```math
 w_j(p)=
 \begin{cases}
 W(p),&\log p>D,\\
 W(p)^{1/\lambda_j},&t_j<\log p\le2t_j,\\
 1,&\text{otherwise}.
 \end{cases}
```

On the middle band $`\log w_j(p)\ll c_1 2^{-j/6}`$, since $`D\le B`$, and its reciprocal mass is bounded by Mertens. Thus (12) applies uniformly. The weighted geometric mean of the $`w_j`$ is W. Apply Hölder to the sum over **whole words**, increasing $`\Delta_D`$ to $`\Delta_{t_j}`$ on the j-th factor. Since $`1+t_j\ge D2^{-j-1}`$, the additional loss in (10) before enlarging the constant is $`\le 2^{(l+1)\sum(j+1)\lambda_j}`$. This proves (10).

### 5. Descending with the sieve

At a node with h tests count $`p\in S\cap(x,2x]`$ passing all the tests. Require

```math
  k=v_x,\qquad \max(K^{1/25},M h J)\le k\le K,\qquad
  a_i x\le x_0,\qquad b_i\le h x_0 .
```

Begin with the single test n at $`x_0`$. Stop the entire node if

```math
                      F_J(k)\le F_J(K^{1/5})+h .                      \tag{13}
```

Otherwise $`k>K^{1/5}`$ and $`h<F_J(k)\le(a+b)k/J`$ for V large, since $`J\ll\log(2K)`$. Put

```math
                    \eta=\frac{2K^{1/25}+2M(h+1)J}{k}.
```

First take M large in terms of absolute constants below; then V sufficiently large. Since $`h+1\le2h`$, we have $`0<\eta<1/20`$.

**Termination at a node.** The portion stopped at this node is bounded by

```math
          x\Delta\left(\frac{C_4D}{MB}\right)^h
                                e^{-F_J(k)+F_J(K^{1/5})}.           \tag{14}
```

For (13) this follows from (7) with $`d=1`$, absorbing $`e^h`$. At an active node stop only the primes with $`P^+(p-1)\le x^\eta`$, writing $`P^+`$ for the largest prime factor. Successive multiplication gives a divisor in $`[x^{1-2\eta},x^{1-\eta}]`$. For

```math
     \sigma=(a/J+b k^{\alpha-1})/B,\qquad
     L_\sigma(d)=d^\sigma\prod_{\ell\mid d}(1-\ell^{-\sigma}),
```

we have $`\sum_{d\mid n} L_\sigma(d)=n^\sigma`$ with nonnegative terms. The total over $`d\mid p-1,\ d\le x^{1-\eta}`$ is at least $`e^{(1-2\eta)F_J(k)}`$, using all divisors of the divisor just found. Apply (7) for each d supported on $`S\cap[2,x^\eta]`$. The log denominator is at least $`\eta Bk`$. Summing $`L_\sigma(d)(d,Q)/d`$ gives at most

```math
  \prod_{\ell\in S,\ \ell\le x^\eta}
        \left(1+\frac{(\ell,Q)(\ell^\sigma-1)}
                          {\ell(1-\ell^{-1+\sigma})}\right)
              \ll \exp\left(O((a+b) K^{1/100})\right).
```

Indeed for $`\ell\nmid Q`$ use (9) and
$`\sigma\log\ell\le a v_\ell/J+\eta^{1-\alpha}b v_\ell^\alpha\le G_J(v_\ell)`$.
At primes dividing Q, $`\log\ell\le B,\ \sigma\le(a+b)/B`$, so the log cost is $`O((a+b)e^D/B)`$ using $`\sum_{\ell\le z}\log\ell\ll z`$. Finally

```math
    2\eta F_J(k)\le4(a+b)K^{1/25}+8(a+b)M h
                   \le4(a+b)K^{1/25}+h .
```

The term in h is absorbed in $`C_4^h`$; the remaining losses fit in $`F_J(K^{1/5})\ge b K^{1/15}`$. This proves (14).

**Continuation and the largest-child inequality.** For a remaining prime put $`q=P^+(p-1)>x^\eta,\ p=1+m q`$. Then $`m\in\mathcal S,\ m\le2x^{1-\eta}`$, and $`P^+(m)\le\min(m,q)\le\sqrt{2x}`$ with $`P^+(1)=1`$. Use the two dyads for q with lower endpoints $`x'=x/m,\ x/(2m)`$; they cover the possibilities since $`p-1>x/2`$. Retain $`P^+(m)\le2x'`$ for the dyad in use. The new family in y is

```math
                \{y\}\cup\{a_i m y+a_i+b_i:i\le h\}.
```

Drop nonprimitive cases since $`y>1`$. Nonproportionality is preserved, $`a_i m x'\le x_0`$, and $`a_i+b_i\le(h+1)x_0`$. We have

```math
 k'=v_{x'}\ge\eta k-(\log4)/B\ge\max(K^{1/25},M(h+1)J).
```

Thus one can continue; the number of tests strictly increases and stays bounded by K.

By concavity, with $`k-k'\le v_m+(\log2)/B`$,

```math
 \begin{split}
 k^\alpha-(k')^\alpha
    &\le\alpha(k')^{\alpha-1}(k-k')\\
    &\le\alpha(1+(\log2)/(B k'))^{1-\alpha}
                   \sum_{\ell^r\parallel m} r v_\ell^\alpha+O(1)
     \le\rho\sum_{\ell^r\parallel m} r v_\ell^\alpha+O(1). 
 \end{split}
```

The second line uses $`v_\ell\le k'+(\log2)/B`$, not just $`v_\ell\le k/2+O(1)`$. This yields

```math
                 e^{F_J(k)-F_J(k')}\le C_5 W(m).                    \tag{15}
```

**Summation.** At termination with $`h=l+1`$, fix the word $`\mathbf m`$ of prior multipliers. The family in (14) has density $`\Delta_D(\mathbf m)`$, independently of at most $`2^l`$ dyad choices; $`x\le x_0/\prod_i m_i`$. Divide (14) by $`x_0 e^{-F_J(K)+F_J(K^{1/5})}`$, apply (15) at every step, and only then enlarge the sums. The contribution at this l is at most

```math
 \left(\frac{C_4D}{M B}\right)^{l+1}
         (2C_5)^l\sum_{\mathbf m\in\mathcal M^l}
                 \Delta_D(\mathbf m)\prod_i\frac{W(m_i)}{m_i}
                 \le\frac1B(C_6/M)^{l+1}
```

by (10) with the alphabet specified there. All $`C_i`$ here are bounded independently of M and V for V sufficiently large after M, with $`C_0`$ chosen first. Taking $`M>2 C_6`$ and fixing V proves (8).

### 6. The four samples

As $`J(K)\ll\log(2K)`$ for $`K\ge1`$, (8) pays for the allowance $`F_J(K^{1/5})\ll K^{1/5}`$ as well as for a factor K converting $`x_0/B`$ to $`x_0/\log x_0`$, with a decrease of the exponential constant. This proves the prime dyadic estimate in (1) by the prime number theorem. Summing over dyads, for some fixed $`0<c<1/4`$ we obtain

```math
       \sum_{p\in S}(e^{c f(v_p)}-1)/p\ll1,\qquad
       \sum_{p\in S,\ v_p>1} e^{c f(v_p)}/p\ll1 .                     \tag{16}
```

Use Mertens by partial summation up to $`v=2`$, $`f(v)\gg v/\log(2v)`$ thereafter, and $`f(v+1)\le f(v)+1`$. In fact f is increasing and subadditive, the latter because $`f(v)/v`$ is nonincreasing. Hence the Euler product with factors $`(1-e^{c f(v_p)}/p)^{-1}`$ majorizes the moment numerator in (1); division by B and (16) bound the ratio.

On an integer dyad, for K large a prime factor in S exceeding $`X^{1/4}`$ costs $`O(e^{-c f(K/4)})`$ by (16). Otherwise, if all prime factors lie in S, there is a divisor in $`[X^{1/4},X^{1/2}]`$. Use the divisor argument of §5 with $`\sigma=c/(B J(K))`$ and the elementary divisibility bound $`O(1/d)`$. The sum of $`L_\sigma(d)`$ over divisors up to $`X^{1/2}`$ is at least $`e^{c f(K)/4}`$. Its expected value restricted to d supported on $`p\in S,\ p\le X^{1/4}`$ is bounded by a constant, from the product in §5 without the gcd factor and $`\sigma\log p\le c f(v_p)`$. This proves the integer dyadic bound as $`f(K/4)\ge f(K)/4`$. In either sample sum dyads down to $`\sqrt X`$, bounding the rest trivially. This proves Theorem 1.

### 7. A shell argument: pay the modulus once

We prove Theorem 2. The parameter c is now fixed by (16). Fix a sufficiently large constant d depending on $`A,C_*`$, and put

```math
  T_0=\sqrt d,\quad Q_0=Q(BT_0),\quad \eta_0=d^{-2},\quad
  K_i=2^i e^{dB}\quad(i\ge0),\qquad
  a_0=\frac{c}{4(d+2)},\quad
  \beta_0=\frac{c}{4(2+\log d)} .
```

Here $`\log Q_0\ll e^{BT_0}`$, independently of i. By (16) and $`J(v)\le d+2`$ through $`K_0`$,

```math
          \sum_{\substack{p\in S\\T_0<v_p\le K_0}}
                    p^{-1+a_0/B}\le\eta_0/2 .                       \tag{17}
```

Indeed the extra saving is at least $`e^{-c f(T_0)/2}`$, with $`f(T_0)\gg\sqrt d/\log d`$. For $`v\le T_0`$ we have $`J(v)\le 2+\log d`$, so $`\beta_0 v\le c f(v)`$.

We construct nonincreasing $`a_i\ge a_0/2`$ keeping (17) with $`K_i,a_i`$ in place of $`K_0,a_0`$ and right side $`(1-2^{-i-1})\eta_0`$. Suppose this holds for i. Set

```math
   \mathcal P_i=\{p\in S:v_p\le K_i\},\qquad
   \mathcal M_i=\{m\ge1:p\mid m\Rightarrow p\in\mathcal P_i\}.
```

Then

```math
                       \sum_{m\in\mathcal M_i}m^{-1+a_i/B}\ll B       \tag{18}
```

by Euler products, (16) through $`T_0`$, and the induction hypothesis beyond. All constants in (18) and the next two estimates are absolute.

For this alphabet let

```math
                 P_l=\sum_{\mathbf m\in\mathcal M_i^l}
                       \Delta_{B T_0}(\mathbf m)
                          \prod_{\nu=1}^l m_\nu^{-1+a_i/B}.
```

We claim

```math
                      P_l\le C_7\exp(C_7 l(\log d)/d).               \tag{19}
```

To see why the exponent per step can be made small, keep the weight $`w(p)=p^{a_i/B}`$ unchanged above $`v_p=T_0`$. Below or at $`T_0`$, use first $`w(p)=1`$, then $`w(p)=p^{\beta_0/B}`$. At the first endpoint the product in (11) at $`t=B T_0`$ is at most $`e^{3\eta_0}`$ by (17) at stage i. The corresponding path sum is at most $`e^{3\eta_0 l}`$. At the second endpoint decrease the cutoff of $`\Delta`$ to B and use (10), which gives at most $`C_8^{l+1}`$. All its weight hypotheses follow from (16), (17) at stage i, and $`\beta_0\to0`$; the constant is uniform in d. Hölder with second weight $`a_i/\beta_0\ll(\log d)/d`$ proves (19).

Write $`y_i=B K_i`$, and $`r_i=\lceil e^{AB}+C_* y_i/(\log y_i)^2\rceil`$.
For a prime $`p_0\in S`$ in $`e^{y_i}<p_0\le e^{2y_i}`$, descend while there is a child in this same shell, stopping at $`p_l`$. That child is unique; $`l\le r_i`$. At each step $`p_{\nu-1}=1+m_\nu p_\nu`$, all factors of $`m_\nu`$ lie in $`\mathcal P_i`$, since $`m_\nu<e^{y_i}`$. At the terminal vertex $`p_l-1\in\mathcal M_i`$ as well. For every word actually used **all** $`p_\nu`$ are units modulo $`Q_0`$. Thus $`1\le Q_0\Delta_{BT_0}(\mathbf m)`$ on these words. This very crude loss is paid only once per path, not once per step. The word and $`p_l`$ recover the starting prime, and

```math
        p_0^{-1+a_i/B}\le
                    (p_l-1)^{-1+a_i/B}\prod_{\nu=1}^l m_\nu^{-1+a_i/B}.
```

Sum over terminal integers by (18), now allowing every word with the density weight. By (19),

```math
     \sum_{\substack{p\in S\\ K_i<v_p\le 2K_i}}p^{-1+a_i/B}
          \le C_9 B Q_0(r_i+1)\exp(C_7 r_i(\log d)/d).
```

Choose $`C_9\ge1`$ and put

```math
   \epsilon_i=
   \frac{\log(2^{i+2} C_9 B Q_0(r_i+1)/\eta_0)+C_7 r_i(\log d)/d}{K_i},
                  \qquad a_{i+1}=a_i-\epsilon_i .
```

This charges the shell at most $`2^{-i-2}\eta_0`$ at the new parameter. The total loss is less than $`a_0/2`$ for sufficiently large d. Indeed

```math
 \sum_{i\ge0}\frac{r_i}{K_i}
      \ll e^{-(d-A)B}+C_*B\sum_{i\ge0}(dB+i\log2)^{-2}
      \ll e^{-(d-A)B}+C_*/d.
```

Also $`\log(r_i+1)\ll_{A,C_*}dB+i`$ for large d. The logarithmic numerator terms in $`\epsilon_i`$ sum after division by $`K_i`$ to $`O_{A,C_*}((dB+e^{\sqrt d B})e^{-dB})`$. Together these bounds are $`o(1/d)`$ uniformly in $`B\ge1`$. This is why a fixed exponential growth factor per step in place of (19) would not suffice for arbitrary $`C_*`$.

Induction proves (18) for all i. Passage to the limit at the fixed exponent $`a_0/2`$ gives the Euler moment for the identity. Its ratio to B also bounds the corresponding prime sum in (1), since

```math
    \log\frac{1-1/p}{1-p^{-1+a_0/(2B)}}
                       \ge(p^{a_0/(2B)}-1)/p .
```

For $`K\le K_0`$ use Theorem 1. Above this range the moment gives at most $`O(B e^{-a_0 K/2})`$ for the integer dyadic probability by counting with weight $`1/n`$; the prime dyad costs an additional $`O(\log X)`$. Both losses are absorbed for $`K>e^{dB}`$, and dyadic summation finishes Theorem 2.

### 8. Heights and a slow lower comparison

Carmichael's function preserves least common multiples by its prime-power formula. Hence $`J_\lambda`$ is the maximum over prime powers in an integer, and $`H\le J_\lambda`$ by descent. At primes both statistics satisfy $`Z(p)=1+Z(p-1)`$. Thus $`S_h`$ is hereditary and proper: arbitrarily long increasing prime chains exist by Dirichlet's theorem. Also $`J_\lambda(n)\le1+\log n/\log2`$, since the image is even or 1 and each subsequent step from an even input at least halves it. Mertens on primes through $`2^{h-1}`$ gives $`B_h=B(S_h)\gg1+h`$. As every prime in $`S_h`$ has H at most h, (2) holds with absolute constants. The event $`Z(N)\le h`$ requires $`N`$ to be supported on $`S_h`$; for $`J_\lambda`$ this need not be sufficient (consider powers of 2). This proves (3).

We finish by giving a formulation not involving the unknown $`u_h`$.

**Corollary 4.** Suppose g is nonnegative and nondecreasing on $`[2,\infty)`$, $`g(x^2)-g(x)\le D_0`$ there for some $`D_0>0`$. Assume for every sufficiently large z that a fixed positive proportion of primes $`p\le z`$ satisfy $`Z(p)\ge g(p)`$. Then on all four samples, with constants depending on these data,

```math
       \Pr\{Z(N)\le g(X)-w\}\le C\exp(-c\,2^{w/D_0})\qquad(w\ge0).      \tag{20}
```

If w is replaced inside the event by a moving deviation from the value of g at N, the following version holds. For nonnegative nondecreasing d with $`d(x^2)-d(x)\le D_0`$, the event $`Z(N)\le g(N)-d(N)`$ has probability $`O(\exp(-c' 2^{d(X)/D_0}))`$. One may give g and d fixed finite values at 1. Thus under the slow-growth and proportion premises of [FKL, Theorem 6, p. 6](https://arxiv.org/pdf/0904.0473#page=6), for H on primes through X the single-exponential upper bound in the deviation can be replaced by a double-exponential one.

Indeed (6) and Mertens give for **any** hereditary S

```math
      \sum_{p\notin S,\ \log p\le B}1/p=O(1).
```

For $`h\ge0`$, whenever $`g(Y)>h,\ Y\ge Y_0`$ sufficiently large, this forces $`B_h\ll\log Y`$. To see this, write $`M(z)=\#\{p\le z:p\notin S_h\}`$. For $`z\ge Y^2`$ the proportion premise gives $`M(z)\gg z/\log z`$, after discarding primes through Y. If $`B_h\ge2\log Y`$, partial summation up to $`e^{B_h}`$ gives missing reciprocal sum $`\gg\log(B_h/(2\log Y))`$ using the integral of $`M(z)/z^2`$ alone from $`Y^2`$ onwards. This proves the claim.

Take $`h=\lfloor g(X)-w\rfloor`$, ignoring negative h. For $`w\ge1`$ put $`j=\lfloor(w-1)/D_0\rfloor`$ and $`Y=\max(Y_0,X^{2^{-j}})`$. Iterating the increment bound gives $`g(Y)\ge g(X)-jD_0>h`$. Consequently

```math
   \frac{\log X}{B_h}\gg \min(2^j,\log X/\log Y_0)\gg 2^{w/D_0},
```

as $`w\le g(X)\le D_0\log\log X/\log2+O(1)`$. Apply (3), treating $`0\le w<1`$ trivially. For the moving threshold use (20) above $`\sqrt X`$, losing at most $`2D_0`$ in the deviation by monotonicity and the increment bounds for g and d, including the top dyad. The samples through X have probability $`O(X^{-1/3})`$ below $`\sqrt X`$, which suffices since $`2^{d(X)/D_0}\ll\log X`$. This proves Corollary 4. $`\square`$

None of these arguments establishes that a specified median obeys the increment bound, or gives the constant or secondary term in a normal order for either statistic.
