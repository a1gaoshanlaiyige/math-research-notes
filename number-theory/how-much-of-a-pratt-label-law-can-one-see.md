# How much of a Pratt label law can one see?
## From one certificate to independent forests, through the last occupancy window

*Research draft. No distribution hypothesis on shifted primes. We use the companion estimates specified in §2. No external verification or priority claim.*

> **导读**　把许多棵独立的 Pratt 树拼起来，每个节点都保留，然后均匀抽一个。它的素数标签有一张经验分布。只看一棵树时，分布和极限的总变差，几乎就是这棵树中不同标签占全部节点的比例。两者的首项还能写成同一个确定尾和。合并 m 棵树后，分界从输入的对数移到其 m 倍。继续增大样本，直到抽到的素数和可以抽的素数一样多，最后一点误差有了不同的来源：根本身重复。此时总变差与不同标签比例出现两条不同的曲线。下面给出从 m 等于一到任意大的统一估计。我们不把未知的极限权重替换成随机整数模型的预测。

### 1. The two ends of the sample-size range

Use natural logarithms. In a Pratt tree a vertex p has one child for each distinct prime dividing $`p-1`$. Start one such tree at each **distinct** prime dividing N. Prime inputs thus give a single tree, including the prime itself. Write $`C_q(N)`$ for the number of occurrences of the prime q, and $`B(N)=\sum_q C_q(N)`$.

Let N be uniform among primes or positive integers, either through X or in $`(X,2X]`$. Put

```math
        a_q=\log q,\quad L=\log(2X),\quad T=\log L,\qquad
        c_X=\mathbb EB(N)/L,\quad \mu(q)=\mathbb E C_q(N)/(c_X L).
```

Thus $`\mu`$ is the finite-scale law obtained by normalizing **after** taking expectations. Draw m independent inputs from the same experiment, with replacement. Use

```math
 \begin{split}
    Z_q&=\sum_{i=1}^m C_q(N_i),\quad Z=\sum_q Z_q,\quad
          \Pi(q)=Z_q/Z,\\
    V&=\#\{q:Z_q>0\},\qquad
          D=\sum_q a_q(Z_q-1)_+,\qquad s=\min(\log(mL),L).
 \end{split}
```

At $`Z=0`$ take $`\Pi`$ to be unit mass at 2 and $`V/Z=0`$. D is the log work saved by retaining each label only once. For any nonnegative measure $`\nu`$ on the primes, abbreviate

```math
   \nu_{>y}=\sum_{a_q>y}\nu(q),\qquad
   H_{\le y}(\nu)=\sum_{a_q\le y}\nu(q)\log(1/\nu(q)),\qquad
   H=H_{\le\infty}.
```

A zero summand contributes zero. Total variation TV between probability laws means half their $`\ell^1`$ distance. Write $`O_k^*(b)`$ for a random error of kth moment norm at most $`C_k b`$, allowing every fixed $`1\le k<\infty`$. All estimates as X grows are uniform over the indicated m, not estimates on a supremum over m inside the norm.

Use the deterministic weights

```math
 d_q=\lim_{y\to\infty}\frac{a_q}y\sum_{\substack{p\ {\rm prime}\\a_p\le y}}
              \frac{C_q(p)}p,\qquad A(y)=\sum_{a_q\le y}d_q,\qquad
 c=\sum_q d_q/a_q,\qquad \pi(q)=d_q/(a_q c).
```

Here $`0<c<\infty,\ \pi_{>y}\asymp1/y,\ A(y)\asymp\log y`$ for large y. Define the absolutely convergent correction

```math
                         h_*=\sum_q\pi(q)\log(1/(q\pi(q))).
```

**Theorem 1.** Fix $`0<\epsilon<1`$. In all four experiments, if $`s\le L^{1-\epsilon}`$, for some $`\delta>0`$ depending only on k and $`\epsilon`$,

```math
 \begin{split}
     s\,\operatorname{TV}(\Pi,\mu)&=s\pi_{>s}+O_k^*(s^{-\delta}),\\
     s\,\operatorname{TV}(\Pi,\pi)&=s\,\operatorname{TV}(\mu,\pi)
                                    +s\pi_{>s}+O_k^*(s^{-\delta}),\\
     s V/Z&=s\pi_{>s}+O_k^*(s^{-\delta}),\\
     D/(mL)&=A(s)+O_k^*(s^{-\delta}),\\
     H(\Pi)&=A(s)/c+h_*+s\pi_{>s}+O_k^*(s^{-\delta})
             =(D+s V)/Z+h_*+O_k^*(s^{-\delta}).
 \end{split}                                                       \tag{1}
```

Use value zero for the last ratio at $`Z=0`$. In particular the middle TV estimate includes a deterministic bias. We have $`\operatorname{TV}(\mu,\pi)\ll L^{-\rho}`$ for some absolute $`\rho>0`$; the bias term can be discarded for $`s\le L^{\rho/2}`$, on reducing $`\delta`$. In particular at $`m=1`$ both comparisons in TV and $`V/Z`$ equal $`\pi_{>T}`$ with errors $`O_k^*(T^{-1-\delta})`$. This is a relative asymptotic without an evaluation of $`T\pi_{>T}`$. Moreover at one draw the empirical law is within $`O_k^*(T^{-1-\delta})`$ in TV loss of the **best possible** approximation to $`\pi`$ by a list of Z equally weighted entries, chosen with full knowledge of $`\pi`$.

For the other end let $`\iota=1`$ for the two prime samples and zero otherwise. Only when $`\iota=1`$, write P for the number of prime inputs available, $`\lambda=m/P`$, and

```math
        G(\lambda)=\frac{1-e^{-\lambda}}{\lambda},\qquad
        J(\lambda)=\Pr\{\operatorname{Pois}(\lambda)=\lfloor\lambda\rfloor\}.
```

Terms carrying $`\iota=0`$ are read as zero.

**Theorem 2.** For every fixed $`K>0`$, uniformly for $`m\ge e^L/L^K`$,

```math
       L\,\operatorname{TV}(\Pi,\mu)=\iota J(\lambda)/c+O_k^*(L^{-\delta}),
        \qquad L V/Z=\iota G(\lambda)/c+O_k^*(L^{-\delta}).          \tag{2}
```

The saving D divided by mL here is the expected full work divided by L minus $`\iota G(\lambda)`$, to $`O_k^*(L^{-\delta})`$. For example at one draw per available prime the two main terms in (2) are $`e^{-1}/c`$ and $`(1-e^{-1})/c`$. For very large m, (2) asserts absolute accuracy, not relative accuracy on a vanishing curve.

The precursor *The label law of a Pratt tree* gives the prime-dyad orders of TV and entropy without a distribution hypothesis, and evaluates their leading coefficients with an additional weighted prime-distribution input. Its fixed-label constants are $`d_q/a_q`$ here. We deal instead with the error relative to the unevaluated tail, the bounded term in entropy and the full range of independent pooling. A key difficulty even for one draw is that tests selected **after** seeing the whole list of labels are needed. Deterministic signed tests alone do not give this. In §3 we first merge locally, applying a contraction to a different cutoff for each prime. Section 4 then uses genuine independence **between inputs**, not between siblings.

### 2. All sample sizes and the estimates we use

In a prime experiment remove just the initial prime from each tree to define $`C'_q`$; for integer experiments set $`C'_q=C_q`$, even when an observed integer is prime. Use

```math
        \nu(q)=\frac{\mathbb E C'_q}{c_X L},\qquad
        A_X(v)=c_X\sum_{a_q\le v} a_q\nu(q).
```

This subprobability law allows a uniform result, retaining the initial prime as a separate term.

**Theorem 3.** For every $`m\ge1`$, with some $`\delta=\delta_k>0`$,

```math
 \begin{split}
   \operatorname{TV}(\Pi,\mu)
           &=\nu_{>s}+\frac{\iota J(\lambda)}{c_X L}
                                      +O_k^*(s^{-1-\delta}),\\
   V/Z     &=\nu_{>s}+\frac{\iota G(\lambda)}{c_X L}
                                      +O_k^*(s^{-1-\delta}),\\
   D/(mL)  &=A_X(s)+\iota(1-G(\lambda))+O_k^*(s^{-\delta}),\\
   H(\Pi)  &=H_{\le s}(\nu)+s\nu_{>s}
                   +\frac{\iota s}{c_X L}+O_k^*(s^{-\delta}).
 \end{split}                                                         \tag{3}
```

The same cutoff has quite different meanings at the two ends. For one input almost all names past it are used only once; for m near P almost all the work **away from the sampled roots** has already become redundant.

Here and below we decrease positive exponents whenever needed. Use these two companion papers only:

* [R, *Where repeated work ends in a Pratt certificate*](where-repeated-work-ends-in-a-pratt-certificate.md), (1), (2), (14)–(19), (21) and the prime-dyad bounds there;
* [S, *Serial work and the savings from merging a Pratt tree*](serial-work-and-the-savings-from-merging-a-pratt-tree.md), (13).

We record precise consequences. For $`b=\log2,\ b/2\le u\le L,\ I_u=\{q:u<a_q\le2u\}`$ and deterministic complex $`|z_q|\le1`$, R gives

```math
 \begin{split}
 \left\|\sum_{q\in I_u} z_q(a_q C_q/L-d_q)\right\|_k
                &\ll_k (u/L)^\rho,\\
 \sum_{q\in E}d_q&\ll h^{c_1},\qquad
      h=\sum_{q\in E}1/q+u^{-1/4},\qquad E\subseteq I_u               \tag{4}
 \end{split}
```

with $`\rho=\rho_k>0,\ c_1>0`$. The second bound holds for all $`u\ge b/2`$. The d-mass of $`I_u`$ is bounded, and that of $`u<a_q\le C u`$ is bounded below for some fixed $`C>2`$, by R (21). This proves the claimed size estimates for c, A and the tail of $`\pi`$.

Use (4) with weights $`u/a_q`$, summing on doubling bands and adding the limit tail beyond L. We obtain, taking $`\rho<1`$,

```math
 \| B/L-c\|_k\ll_k L^{-\rho},\qquad
  \sum_{q\in I_u}|\mathbb E(a_q C_q/L)-d_q|
               \ll (u/L)^{\rho_1},\qquad
  \operatorname{TV}(\mu,\pi)\ll L^{-\rho_1}.                         \tag{5}
```

For the middle bound choose the signs of the **expectations**; for the last apply the middle bound on each band with a factor $`1/u`$ and normalize. We also have $`B(N)\le2\log N/b`$ deterministically. Indeed the leaves of a prime tree are exactly the occurrences of 2; their number is at most $`\log p/b`$ by induction and the product bound for children. For odd p the total number of nodes is twice the number of leaves since 2 itself is a direct child. Sum over the initial primes. Thus $`\pi(2)=1/2`$ by taking limits on the prime samples.

Here is a finite-scale sparsity bound:

```math
              c_X\sum_{q\in E}a_q\nu(q)\ll h^{c_2}
                       \quad(E\subseteq I_u,\ u\le L).              \tag{6}
```

It is important that the sampled root was removed on the prime experiments. To see this, use prime dyads $`2^{n-1}<p\le2^n`$ with averages $`E_n`$ and norms $`\|\cdot\|_{k,n}`$. Write $`f_E(p)=\sum_{q\in E} a_q C_q(p)/a_p,\ z_n=E_n f_E`$. By R §§4–5, for $`n\ge u`$,

```math
 z_n\le E_n{\bf1}_E+(C/n)\sum_{j<n} z_j+O(n^{-1/2}),\qquad
       \sum_{j\le v}z_j\ll u h(v/u)^{C'}\quad(v\ge2u),
```

and $`|z_n-\sum_Ed_q|\ll(u/n)^\rho`$. For $`n<u`$, $`z_n=0`$. If h is small, split at $`u h^{-1/(2C')}`$: up to there the sum bound gives $`z_n-E_n{\bf1}_E\ll\sqrt h`$, and beyond it (4) and the convergence bound give $`O(h^{c_2})`$. For bounded u or larger h just use boundedness. On prime samples sum whole dyads with their prime proportions, costing a bounded factor. For integer samples use $`\Pr(p\mid N)\ll1/p`$ and sum with weights $`a_p/(pL)`$: the terms from the indicator itself cost $`O(\sum_E1/q)`$. This proves (6).

In particular (6) applies to **any realized set** of names when measuring its deterministic $`\nu`$-mass. We can also apply it to a fresh independent input. For later use all fixed moment norms of the full log weight on $`I_u`$ divided by L are bounded, by (4).

### 3. Learning the whole list up to L from one input

We prove the adaptive estimate

```math
        \left\|\sum_{a_q\le T} a_q
                   | C_q/L-d_q/a_q|\right\|_k
                           \ll_k T^{-\delta}.                       \tag{7}
```

For $`a_q\le\xi T`$ use (4) one q at a time with a fixed $`\xi<\rho/2`$. The error here is even $`O_k(e^{-c_k T})`$. On the strip $`T-D_0\log T<a_q\le T`$, for any fixed $`D_0`$, (4) bounds both masses by $`O_k(T^{-\delta})`$ in norm: the reciprocal prime mass is $`O_{D_0}((\log T)/T)`$ by Mertens. The constant $`D_0`$ will be chosen last.

Cover the middle by a bounded number of full or partial $`I_u`$ with $`u\asymp_k T`$. By R (17) we can remove from each a set of reciprocal mass $`O(T^{-9})`$, leaving names q on a list F for which

```math
              w_q(y)=\sum_{a_p\le y}\frac{C_q(p)}p
                    \le\frac{T^{10}y}{u q}\qquad(0<y\le2L).
                                                                    \tag{8}
```

By (4) the removed names are harmless. For each $`q\in F`$ put

```math
                  K_q=q a_q,\qquad m_q=\lfloor K_q/T^A\rfloor
```

with A a sufficiently large fixed integer. These indices grow faster than any fixed power of T and are at most $`LT^{1-D_0-A}`$.

Define $`C_q^*(p)`$ to be the indicator of $`C_q(p)>0`$ for prime dyad indices $`n\le m_q`$; for $`n>m_q`$ take the sum of $`C_q^*(r)`$ over the children r. In this latter case $`p\ne q`$ for large X. For integer inputs sum the clipped counts over the initial primes. We claim

```math
             \left\|\sum_{q\in F} a_q(C_q-C_q^*)/L\right\|_k
                           \ll_k T^{-\delta}.                        \tag{9}
```

Indeed let $`\mathcal P f(p)=\sum_{r\mid p-1}(a_r/a_p)f(r)`$, summing over distinct prime divisors. On primes the function
$`f=(u/a_p)\sum_F(C_q-C_q^*)`$ has source

```math
       (1-\mathcal P)f(p)=
         \frac u{a_p}\sum_{q\in F:\,n\le m_q}
                  \big(\#\{r\mid p-1:C_q(r)>0\}-1\big)_+ .
```

This is exact, including at $`p=q`$, by subtracting the excesses in the individual children. In R (18)–(19) activate q just at these indices. By (8), $`w_q(nb)\le2T^{10-A}`$ there. Thus the kth norm on every prime dyad is
$`O_k(T(2T^{10-A})^{c_k}+u^{-c_k})`$. Choose A so this saves a power of T. Use $`a_q\le2u`$, whole dyads for primes and for integers Jensen with weights $`a_p/L`$ over $`p\mid N`$ and $`\Pr(p\mid N)\ll1/p`$. There is no extra split at the formal integer root, by our convention for $`C_q^*`$. This proves (9).

**The individual costs above their own cutoffs.** For $`q\in F`$ put

```math
 f_q(p)={\bf1}_{n>m_q} K_q C_q^*(p)/a_p,\qquad
 g_q(p)=(1-\mathcal P)f_q(p)
 ={\bf1}_{n>m_q}\frac{K_q}{a_p}
    \sum_{\substack{r\mid p-1\\j(r)\le m_q}}
                      {\bf1}_{C_q(r)>0},                              \tag{10}
```

where $`j(r)`$ is the prime dyad index. Uniformly for $`n>m_q`$,

```math
                     \|g_q\|_{2k,n}\ll_k T^A m_q/n.                 \tag{11}
```

To check this take a sufficiently large integer k, as we may throughout. There are at most $`8k`$ divisors r with $`a_r>(n-1)b/(4k)`$. For the smaller ones the product d of any at most $`2k`$ distinct r is at most $`x^{1/2},\ x=2^{n-1}`$. The probability that $`d\mid p-1`$ is $`O_k(1/d)`$. For instance sieve $`1+d v,\ x<1+dv\le2x`$, omitting primes dividing d, as in the square in R §2 (5) with one forbidden residue at each remaining prime. The interval has length $`x/d\ge\sqrt x`$, and $`d/\varphi(d)`$ is bounded in terms of k. Therefore the factorial moments through $`2k`$ of the smaller-divisor count are bounded by constants times the corresponding powers of $`w_q(bm_q)`$, which is at most one. This proves (11). The functions also have fixed polynomial envelopes in n: $`K_q/n\ll T^A\le m_q`$ when needed and there are $`O(n)`$ possible divisors being counted.

Split $`g_q`$ into blocks $`v\le n<2v,\ v=2^j(m_q+1),\ j\ge0`$. After dividing by $`C_k T^A`$, (11) gives the parameter $`m_q/v`$ in R (14); it lies between $`1/v`$ and one. Thus for the solution with just this source block there is a limiting constant bounded by $`O_k(T^A m_q/v)`$, with kth norm of the error on dyad n at most

```math
                         C_k T^A(m_q/v)(v/n)^\rho .
```

For $`n<v`$ the solution is zero so the same bound holds. Sum geometrically with $`\rho<1/k`$. This gives a number $`\beta_q=O_k(T^A)`$ with

```math
                      \|f_q-\beta_q\|_{k,n}
                          \ll_k T^A(m_q/n)^\rho.                   \tag{12}
```

No uniformity assertion about an arbitrary source of bounded kth norm alone is needed: we used both a higher moment and the polynomial bound.

Transfer (12) to the sum of $`a_p f_q(p)/L`$ over initial primes. For an integer, Jensen and prime divisibility give kth power cost

```math
                 \ll_k T^{Ak} L^{-1}\sum_{n\le1+L/b}(m_q/n)^{k\rho}
                   \ll_k T^{Ak}(m_q/L)^{k\rho}.
```

For a prime use whole dyads above $`\sqrt X`$, and the polynomial bound and exponentially small probability below. In either case the missing weight has kth power cost $`O_k(T^{Ak}/L)`$ by S (2) and $`0\le 1-(\log\operatorname{rad}N)/L\le1`$. Divide by q and sum over F, using $`\sum_F 1/q\ll1`$. The only initial terms still missing are those at $`n\le m_q`$ omitted in (10). For each such q they cost at most $`T/L`$ times the number of initial primes, whose kth norm is $`O_k(T)`$ by the elementary factorial moment estimate $`\Pr(d\mid N)\ll 1/d`$ on integers, or by counting just one on primes. There are at most $`L/T^{D_0}`$ names. Altogether

```math
 \left\|\sum_{q\in F}\left|\frac{a_q C_q^*}L-\frac{\beta_q}q\right|\right\|_k
         \ll_k T^A(T^{1-D_0-A})^\rho+T^{2-D_0}.
```

Choose $`D_0`$ sufficiently large. By (9) we can replace $`C_q^*`$ by $`C_q`$. Finally, taking expectations and using (5) on F shows that $`\sum_F|\beta_q/q-d_q|\ll_k T^{-\delta}`$. This proves (7) without estimating an individual $`\beta_q`$.

### 4. The cutoff for an arbitrary number of inputs

Write $`Z'_q=\sum_i C'_q(N_i)`$ and $`u_q=\mathbb E C'_q/L=c_X\nu(q)`$. The estimates to be proved are

```math
 \begin{split}
  \left\|\sum_{a_q\le s}(s+a_q)
                 |Z'_q/(mL)-u_q|\right\|_k &\ll_k s^{-\delta},\\
  \left\|\sum_{a_q>s}a_q (Z'_q-1)_+/(mL)\right\|_k
                                         &\ll_k s^{-\delta}.       \tag{13}
 \end{split}
```

The corresponding signed tail count satisfies

```math
      \left\|\sum_{a_q>s} (Z'_q/(mL)-u_q)\right\|_k
                                              \ll_k s^{-1-\delta}. \tag{14}
```

Indeed the full count normalized by mL differs from $`c_X`$ in kth norm by $`O_k(m^{-1/2}L^{-\rho})`$, by (5) and independence. The number of removed roots is deterministic. Since $`s\le T+\log m`$, the count error is smaller than every fixed inverse power of s. Subtract the low count using (13). The independence estimate here follows, for example, by expanding an even moment with all singleton indices zero, increasing the order if necessary.

**Low names.** Fix a large constant H, say 12. The strip $`|a_q-s|\le H\log s`$ has reciprocal mass $`O_H((\log s)/s)`$. By (6) its normalized nonroot log mass is small in expectation; it is bounded in any fixed higher norm by (4) and the triangle inequality over inputs. Interpolation thus makes the strip negligible in (13). Here and below at a boundary we truncate a strip or a doubling band if needed; one containing band of comparable scale or two such bands suffice.

For independent identically distributed vectors $`Y_i`$ supported on at most D **possible** coordinates, the elementary estimate

```math
 \left\|\left\|m^{-1}\sum_i(Y_i-\mathbb E Y_i)\right\|_1\right\|_k
       \ll_k \sqrt{D/m}\ \big\|\|Y_1\|_2\big\|_k                    \tag{15}
```

uses outer moment norms and inner vector norms. Take $`k\ge2`$, subtract independent copies by Jensen, insert independent signs, use Cauchy on the coordinates, and use the scalar sign moment bound and the triangle inequality in moment order $`k/2`$ on the sum of squares. The scalar bound follows by expanding an even moment.

First suppose $`s\le C_* T`$, where $`C_*`$ is any sufficiently large fixed constant. On $`a_q\le T`$ use (7) for each input and then its expectation, subtracting the possible sampled root below this cutoff, which costs an exponentially small probability. To gain the factor s in (13) use the exponentially small estimate at $`a_q\le\xi T`$, and $`s/a_q\le C_*/\xi`$ elsewhere. Between T and $`s-H\log s`$ replace each $`C'_q`$ by $`{\bf1}_{C'_q>0}`$. The normalized log cost of this replacement is small in kth norm for each input by R (1), and so also on average and in expectation. Again $`s/a_q\le C_*`$. Apply (15) to these indicator vectors divided by L. The possible coordinate count is at most $`e^s s^{-H}`$ and the Euclidean norm at most $`C/\sqrt L`$ by the deterministic node bound. Thus the cost **including** the factor s is at most $`O_k(s^{1-H/2})`$, since $`e^s\le mL`$.

If $`s>C_* T`$, use (15) directly on $`a_q\le s/2`$ with vectors $`C'_q/L`$ of Euclidean norm $`O(1)`$. The cost is $`O_k(s e^{s/4}/\sqrt m)`$, exponentially small for $`C_*>4`$. Between $`s/2`$ and $`s-H\log s`$ use the same indicator argument, now replacing repeated uses within one input by S (13) at $`s/2`$, choosing $`C_*`$ large enough for the order k and a saving of at least $`s^{-2}`$. This proves the first bound of (13).

**High names.** Intra-input excess on $`a_q>s`$ is covered by R (1) for $`s\le C_*T`$, and otherwise by S (13) applied on doubling bands above s, using $`a_q\le2v`$ in a band $`I_v`$. It remains to count collisions between inputs. Above $`s+H\log s`$ we may assume $`s=\log(mL)<L`$, or the range is empty. For each i condition on the support of all the other lists; at most $`C mL=C e^s`$ labels occur in their union. In a band $`I_v,\ v\ge s+H\log s`$, the intersection E with that union has reciprocal mass $`O(e^{s-v})`$. By (6), in the fresh i-th sample the normalized nonroot log cost of E has conditional mean $`O(v^{-c_3})`$, and its conditional kth norm saves a power of v by (4) at a higher order. Sum on doubling bands, average over i, and restore the strip as before. This proves (13), since the sum of the contributions from inputs meeting another list covers all cross-input excess. We have not required independence of these collision events.

We will also use the deterministic bound for s below L

```math
                   \sum_{a_q>s:\,Z'_q>0} u_q
                                      \ll s^{-1-\delta}.            \tag{16}
```

Use (6) with the actual support, the strip and the same doubling sum. At $`s=L`$ it is trivial. No independent second list is needed to measure this overlap with a fixed law.

### 5. The last names to become common

First normalize by $`mL c_X`$ instead of Z. The total scaled mass $`b_0=Z/(mL c_X)`$ differs from one in every fixed norm by $`O_k(m^{-1/2}L^{-\rho})`$, as in (14). Passing back to Z changes an $`\ell^1`$ comparison by at most $`|b_0-1|`$, also at zero. For entropy the cost is $`O((1+s)|b_0-1|)`$, since the support size is $`O(\min(e^L,mL))`$ and
$`H(b_0\Pi)=b_0 H(\Pi)-b_0\log b_0`$ with $`b_0`$ bounded. These changes are smaller in norm than every inverse power of s.

On the list without the sampled prime roots, (13), (14) and (16) give

```math
 \begin{split}
 \tfrac12\sum_q |Z'_q/(mL c_X)-\nu(q)|
               &=\nu_{>s}+O_k^*(s^{-1-\delta}),\\
 \#\{Z'_q>0\}/(mL c_X)&=\nu_{>s}+O_k^*(s^{-1-\delta}),\\
 \sum_q a_q(Z'_q-1)_+/(mL)&=A_X(s)+O_k^*(s^{-\delta}).              \tag{17}
 \end{split}
```

For the first identity the high masses agree up to the error and their overlap is negligible. For the other two the high excess is negligible; low **distinct** log mass divided by mL is negligible as well. Indeed below $`s-H\log s`$ sum log primes using $`\sum_{q\le y}\log q\ll y`$ and $`mL\ge e^s`$. In the strip use (6) and interpolation as in §4. The normalized low distinct count similarly saves a power beyond $`1/s`$.

For entropy on $`a_q\le s`$ the $`\ell^1`$ error d between the scaled empirical list and $`\nu`$ costs
$`O(d(1+s)+\sqrt d)`$, by concavity applied to the modulus $`O(x\log(eC/x))`$ of $`-u\log u`$ on $`[0,C]`$, with at most $`e^s`$ coordinates. This is $`O_k^*(s^{-\delta})`$ by (13). Above s, if nonempty, $`\log(mL)=s`$; by (14) and $`\nu_{>s}\ll 1/s`$ the entropy is

```math
              s\nu_{>s}-\frac{1}{mL c_X}\sum_{a_q>s}Z'_q\log Z'_q
                          +O_k^*(s^{-\delta})
                     =s\nu_{>s}+O_k^*(s^{-\delta}),
```

because $`Z'_q\log Z'_q\ll (1+s)(Z'_q-1)_+`$. Here and below zero times a logarithm is read as zero. This proves the entropy formula without the last root term.

For the prime experiments let $`R_q=Z_q-Z'_q`$ count the sampled roots. They give the occupancy experiment of m balls in P bins. In (17) one can simply add the analogous three terms for the root list, within the displayed errors. To see this split at $`a_q=L-H\log L`$. The empirical and expected root masses below this point as **fractions of all draws** have kth norms $`O_k(L^{-c_k})`$ by the prime number theorem and interpolation. Above it the nonroot normalized log masses are $`O_k^*(L^{-c_k})`$ by (6) and interpolation, and the counts divided by mL are $`O_k^*(L^{-1-c_k})`$. This controls the interaction in each identity: at a common label one extra occurrence becomes redundant, and cancellation in the absolute values is at most twice the smaller absolute value. For entropy the nonadditivity costs at most $`O((\log L)/L)`$: summing the binary entropy of the split weighted by the combined masses and using concavity gives this since the scaled root mass is $`1/(c_X L)`$.

Here are the elementary occupancy estimates:

```math
  \frac1m\#\{q:R_q>0\}=G(\lambda)+O_k^*(P^{-c_k}),\qquad
  \frac1{2m}\sum_{q\ {\rm available}}|R_q-\lambda|
                         =J(\lambda)+O_k^*(P^{-c_k}).               \tag{18}
```

The first expectation is $`(1-(1-1/P)^m)/\lambda`$. For the second take $`Y\sim\operatorname{Bin}(m,1/P)`$; the expectation is $`\mathbb E(Y-\lambda)_+/\lambda`$, equal by splitting off one trial to

```math
          (1-1/P)\Pr\{\operatorname{Bin}(m-1,1/P)
                                        =\lfloor\lambda\rfloor\}.
```

If $`\lambda\le P^{1/4}`$ both expectations have the indicated approximations: expand the log for the first, and couple each trial to $`\operatorname{Pois}(1/P)`$ with mismatch $`O(P^{-2})`$, adding one missing trial for the second. Above this range the distinct fractions are at most $`1/\lambda`$, and both deviation terms are $`O(\lambda^{-1/2})`$ by variance and Stirling. For $`m\ge P^{1/4}`$ each statistic has fluctuations $`O_k^*(1/\sqrt m)`$ by bounded differences, as one draw changes it by at most $`1/m`$. For smaller m a collision has probability $`O(m^2/P)`$; without collisions both statistics are deterministic. This proves (18). In the log saving, replacing each root's $`a_q`$ by L costs $`O_k^*(1/L)`$ after normalization by mL, by the bounded fixed moments of $`L-a_q`$ for one uniform prime. Thus the root contributions are exactly the terms in the first three lines of (3), to the stated accuracy.

Finally $`H((R_q/m)_q)=\log\min(m,P)+O_k^*(1)`$. Indeed its upper bound is immediate and its lower bound is $`-\log\sum (R_q/m)^2`$, with
$`\mathbb E\sum(R_q/m)^2\le 1/m+1/P`$; use Markov on the exponential of the deficit. Since $`\log P=L-T+O(1)`$, the scaled root list has entropy

```math
          \frac{\log(c_X L)+\log\min(m,P)+O_k^*(1)}{c_X L}
                           =\frac{s+O_k^*(1)}{c_X L}.
```

This finishes (3), including the return to the random denominator in TV, entropy and $`V/Z`$.

If $`m\ge e^L/L^K`$, then $`s\ge L-O_K(\log L)`$; the entire nonroot tail above s has log mass $`O_K(L^{-c_2'})`$ by (6), for some $`c_2'>0`$. Its normalized count is smaller by a factor of order L. Moreover $`A_X(s)`$ differs from the expected full work divided by L by $`-\iota+O_K(L^{-c_2'})`$, decreasing the exponent if necessary. This proves Theorem 2 by (3) and (5).

### 6. The infinite law and its entropy correction

Assume $`s\le L^{1-\epsilon}`$. By doubling sums of (4)–(5), using exponents less than one,

```math
 \begin{split}
   \sum_{a_q\le s}a_q|\nu(q)-\pi(q)|&\ll s^{-\delta},\\
   \sum_{a_q>s}|\mu(q)-\pi(q)|+|\nu_{>s}-\pi_{>s}|
                                          &\ll s^{-1-\delta}.        \tag{19}
 \end{split}
```

In detail, on $`I_u`$ the log mass discrepancy for $`\mu,\pi`$ is $`O((u/L)^{\rho_1}+L^{-\rho_1})`$; in the second sum divide by u, and beyond L use the limiting tail. For the removed prime, the log cost below s is exponentially small in L and its count above s costs $`O(1/L)`$. This proves (19). In particular $`A_X(s)=A(s)+O(s^{-\delta})`$, using $`A(s)\ll \log(2+s)`$ to change the normalizer. Also

```math
                 H_{\le s}(\nu)=H_{\le s}(\pi)+O(s^{-\delta}).
```

Indeed on $`I_u`$ apply the entropy modulus of §5 with at most $`e^{2u}`$ coordinates. The linear costs sum by the first bound in (19); the square root terms sum by $`\operatorname{TV}(\mu,\pi)\ll L^{-\rho_1}`$ and the $`O(\log(2+s))`$ bands.

For the TV comparison with $`\pi`$, the low empirical list is within $`O_k^*(s^{-1-\delta})`$ of $`\mu`$ in $`\ell^1`$, by (13), the normalization and negligible low root term. On the high side (19) permits interchanging $`\pi,\mu`$. Thus

```math
    \operatorname{TV}(\Pi,\pi)=
         \operatorname{TV}(\Pi,\mu)+\operatorname{TV}(\mu,\pi)
                                    +O_k^*(s^{-1-\delta}),
```

where the error is nonpositive by the triangle inequality. This gives the first three claims in (1) from (3). The log saving claim follows too, since $`\lambda`$ is exponentially small on prime samples.

For the optimal-list assertion at $`m=1`$, **any** probability law with support size $`O(L)`$ is at TV distance at least $`\pi_{>T}-O(T^{-1-\delta})`$ from $`\pi`$. Indeed the limiting mass of such a support above T is $`O(T^{-1-\delta})`$ by (4), using a strip of width $`H\log T`$ and then doubling bands as in (16). This is a deterministic lower bound at the actually observed length $`Z\le C L`$. The empirical list itself gives the asserted upper bound. At length zero use the convention for $`\Pi`$.

We justify the bounded correction $`h_*`$. In a band $`I_u`$ of large u the mass $`v=\sum_{I_u}\pi(q)`$ is $`O(1/u)`$. On $`q\pi(q)<1`$ the sum of $`\pi(q)\log(1/(q\pi(q)))`$ is $`O((\log u)/u)`$, by concavity or the log-sum inequality using $`\sum_{I_u}1/q\ll1`$. On $`1\le q\pi(q)\le u^2`$ the absolute sum has the same bound. The remaining set has reciprocal mass at most $`v/u^2`$; its contribution is at most $`2u`$ times its $`\pi`$-mass, hence $`O(u^{-\delta})`$ by (4). The absolute sums converge over doubling bands and

```math
                H_{\le s}(\pi)=A(s)/c+h_*+O(s^{-\delta}).          \tag{20}
```

This is why no unknown bounded remainder has to be attached to the partial entropy. It diverges, though $`h_*`$ converges absolutely. Combining (19)–(20) with (3) gives the first expression for entropy in (1).

### 7. Dividing the saving by the observed number of vertices

To finish (1) we need

```math
                        D/Z=A(s)/c+O_k^*(s^{-\delta}).             \tag{21}
```

A small-denominator event deserves attention: $`D/Z\le L`$ alone is not sufficient for using a small power saving in the count. On $`Z\ge m L c_X/2`$ use the estimate for $`D/(mL)`$, multiply by $`mL/Z`$, and use (5), (14) and $`A(s)\ll\log(2+s)`$. If $`m\ge L^6`$, the complementary probability to the power $`1/k`$ is $`O_k(m^{-1/2})`$, again sufficient.

For $`m<L^6`$, put $`v=L^\eta`$ with $`0<\eta<\rho_k/2`$, using the exponent in (5). The part of $`D/Z`$ through v is at most v. This suffices on the complementary event by (5). We claim even the **unnormalized** excess log work above v is $`O_k^*(L^{-1})`$. For one input this follows from S (13) with arbitrarily large fixed saving, using $`a_q\le L`$. For several inputs the total excess at each q is bounded by summing the excess over all pairs of input trees or forests, since for nonnegative integers $`z_i`$ and $`m\ge2`$

```math
        \left(\sum_i z_i-1\right)_+
                          \le\sum_{i<j}(z_i+z_j-1)_+ .
```

Indeed one may use just the pairs through a positive $`z_i`$.

For one pair the probability the two inputs share an initial prime exceeding $`e^v`$ is $`O(e^{-v}+L e^{-L})`$ by independence, prime divisibility on integers and uniform prime sampling. On this event even the deterministic $`O(L^2)`$ bound suffices. Otherwise, at names above v, the pair counts are exactly the counts for the integer $`N_iN_j`$. The probability of any product n is at most

```math
                     C L^2\,\tau(n)/(2X)^2 ,
```

where $`\tau`$ is the number of positive divisors. Its second moment on integers through $`(2X)^2`$ is $`O(L^3)`$ since $`\tau^2`$ is bounded by the fourfold divisor function, whose mean is bounded by three harmonic sums. By Cauchy–Schwarz and S (13) on this larger integer sample at v, the kth norm of the pair excess log work is $`O_k(L^{-20})`$, on taking its saving sufficiently large in terms of k and $`\eta`$. Summing at most $`L^{12}`$ pairs proves the claim. This establishes (21), and the expression using D and V in (1).

The last two terms in that expression distinguish an occurrence from a name. At one draw almost every occurrence is a repeat in the counting sense, yet the entropy contribution from the scarcely repeated large names stays of order one. At the other end of the range the law in (2) is a statement about the roots, not a hypothesis of independent branching. None of these estimates assigns an actual time to factoring the inputs.
