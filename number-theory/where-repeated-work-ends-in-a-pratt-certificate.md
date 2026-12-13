# Where repeated work ends in a Pratt certificate
## A moving-source contraction and a deterministic centre without a distribution hypothesis

*Research draft. No assumption on the distribution of shifted primes. The companion estimates used are specified below. No external verification or priority claim.*

> **导读**　按每个素数的对数收费，比较把同一节点算很多次和只算一次的两笔工作。合并省下的部分，几乎等于把全部不超过输入对数的素数出现都删去。这里的“几乎”不是相对两笔原账而言：两种删法即使逐个名字算错账再取绝对值相加，误差也比输入位长小一个二次对数幂。两笔原账各自扣掉确定中心后都有位长尺度的有界矩，而且在这个尺度上它们的波动相同。中心由固定名字的极限权重构造，不把这些权重当成随机整数模型给出的猜测值。

### 1. Work, names and deterministic weights

All logs are natural. Start at each **distinct** prime dividing N and give each occurrence of p one child for each distinct prime divisor of $`p-1`$. Count initial roots and leaves. Write $`C_q(N)`$ for the number of occurrences of q, $`a_q=\log q`$, and

```math
           W=\sum_q a_q C_q,\quad U=\sum_q a_q{\bf1}_{C_q>0},
                  \quad D=W-U .
```

Take N uniform among primes or integers, through X or in $`(X,2X]`$, and put $`L=\log(2X),\ T=\log L`$. At 1 all counts vanish. Let $`\|\cdot\|_k`$ denote the kth moment norm.

**Theorem 1.** There are nonnegative weights

```math
        d_q=\lim_{y\to\infty}\frac{a_q}y
                  \sum_{\substack{p\ {\rm prime}\\a_p\le y}}
                         \frac{C_q(p)}p,\qquad
        A(y)=\sum_{a_q\le y}d_q,\qquad A(y)\asymp\log y
                       \quad(y\to\infty).
```

For each fixed $`1\le k<\infty`$ there is a $`\delta>0`$ such that in all four samples

```math
 \begin{split}
   \left\|\frac1L\sum_q a_q
          \big|(C_q-1)_+-{\bf1}_{a_q\le T}C_q\big|\right\|_k
          &\ll_k T^{-\delta},\\
   \|D/L-A(T)\|_k&\ll_k T^{-\delta},\\
   \|W/L-A(L)\|_k+\|U/L-A(L)+A(T)\|_k&\ll_k 1 .
 \end{split}                                                        \tag{1}
```

In particular the difference of the two **mean-centred** work totals divided by L tends to zero in every fixed moment norm. This does not identify the limiting fluctuation law or assert $`A(y)\sim\log y`$. The charges here are on the specified graph, not the time to discover a factorization.

Here are more precise estimates for later use. For $`b=\log 2,\ b/2\le u\le L`$ and arbitrary deterministic complex coefficients $`|z_q|\le1`$ on $`I_u=\{q:u<a_q\le2u\}`$,

```math
 \left\|\sum_{q\in I_u} z_q
             \left(\frac{a_q C_q(N)}L-d_q\right)\right\|_k
          \ll_k(u/L)^\delta,\qquad
 \sum_{q\in E} d_q\ll
          \left(\sum_{q\in E}1/q+u^{-1/4}\right)^{c}
                      \quad(E\subseteq I_u) .                       \tag{2}
```

Here c is absolute. The first estimate in (2) is for **one** test inside the norm, uniform in the choice of that test. The first estimate in (1) is stronger as regards order of quantifiers: there one may sign the errors after seeing N.

The convergence mechanism is related to the two budgets in *Contraction of logarithmic prime averages*, §6, and the moving scales in *Counting the distinct primes in a Pratt tree*, §§2–4. We give a version with a pair of expanding endpoints and a one-sided jump. It permits arbitrary polynomial envelopes, arbitrary fixed high moment orders and moving sources on a whole band. The weights $`d_q/a_q`$ are the fixed-name constants of *The label law of a Pratt tree*. The proof here does not require their prior existence. The argument with a collision toll is related to the conditional treatment in *A recursive-tree limit for the work of a Pratt certificate*. Here we give up an evaluation of the weights but obtain a quantitative crossover without that paper's visible-label input.

We use only the following companion estimates:

* [S, *Serial work and the savings from merging a Pratt tree*](serial-work-and-the-savings-from-merging-a-pratt-tree.md), §§2–5, including (7), (8), (12), (13);
* [M, *When a named prime enters a Pratt graph*](when-a-named-prime-enters-a-pratt-graph.md), §3, (6).

The elementary omission sieve needed for the jump is recalled in §2. The rest of the argument is given here.

### 2. Two estimates for the descent

Index prime dyads by $`2^{n-1}<p\le2^n,\ n\ge1`$; the index of 2 is 1. Denote dyad averages and norms by $`E_n,\|\cdot\|_{k,n}`$. All child indices j are smaller than the parent index n. Define

```math
     Pf(p)=\sum_{q\mid p-1}\theta_q f(q),\qquad
     \theta_q=a_q/a_p .
```

Sums over q or r as divisors are over distinct primes. We have $`P1\le1`$.

Here is the stopping operator from S with its indices shifted by one. Call a multiplier $`(p-1)/q`$ small when it is at most $`((n-1)b)^J`$, with n the **starting index** throughout. Fix a large integer h and then a sufficiently large fixed J. Let $`S_i z`$ use paths with i initial small multipliers followed by one non-small multiplier, summing z on their terminals with weight terminal log divided by starting log. Put $`S=\sum_{i<h}S_i`$ in operator expressions. For large n,

```math
 \begin{split}
     S1&\le1,\qquad E_n(1-S1)\ll n^{-1+o(1)},\\
     E_n S_0 z&\le(C/n)\sum_{j<n}E_j z+O(n^{-H}),\\
     E_n(S-S_0)z&\ll
         \frac{(1+\log n)^{C'}}n\sum_{j<n}\frac{E_j z}{1+n-j}
                    +O(n^{-H}).                                     \tag{3}
 \end{split}
```

The chance of any h-small path is $`O(n^{-h+o(1)})`$, and of a small first step $`O(n^{-1+o(1)})`$. The estimates hold for nonnegative tests with any prescribed fixed polynomial envelope and any fixed H on taking J sufficiently large. C in the second line is absolute. We may use different tests on different parent dyads.

By S (8), for every sufficiently large fixed integer k, there exist $`B\ge1,\ 0<\epsilon<1/10,\ 0<\gamma<1/(10k)`$ such that

```math
        \left\|\left(S[(n/j)^\gamma v]-B\right)_+\right\|_{k,n}
                            \le1-5\epsilon                           \tag{4}
```

for nonnegative v with $`\|v\|_{k,j}\le1`$ on each earlier dyad and the chosen polynomial envelope. Take the scale in that estimate below the first dyad, so there is no clipping of the power ratio. We may take h large and choose J for (3) on all needed powers. The constants in (4) are fixed before the starting index, which can be increased for the envelope.

The second estimate is

```math
   \Pr_n(\text{no }q\in E\text{ divides }p-1)
            \ll\exp\left(-\sum_{q\in E}1/q\right)
          \quad(E\subset\{\text{primes in }(3,2^{.001(n-1)}]\}).
                                                                        \tag{5}
```

For completeness put $`x=2^{n-1}`$. On primes $`\ell`$ in $`(3,x^{.001}]`$ forbid 0 and, on E, also 1. Let $`\nu_\ell`$ be the number of forbidden residues and $`Y_\ell=(\nu_\ell-\ell{\bf1}_{\rm forbidden})/(\ell-\nu_\ell)`$. Sum $`\prod_{\ell\mid d}Y_\ell`$ over squarefree $`d\le x^{.01}`$ on these primes. Its value G on avoidance equals its mean square over independent residues by orthogonality. Over the interval the mean square differs by $`O(x^{.04-1})`$, by counting periods of pairs of terms. In the unrestricted product for G the mean log index is $`\sum\nu_\ell\log\ell/\ell\le.002\log x+O(1)`$ by Mertens, so at least half the product is retained. Dividing by $`G^2`$ and by the prime density proves (5).

One further consequence of (3) will be useful:

```math
       \|S{\bf1}_{j<m}\|_{k,n}\le C_1(m/n)^{1/k}
                         \quad(1\le m\le n/2),\qquad
       E_n S{\bf1}_{j>(1-\nu)n}\le C_2\nu+o(1)                    \tag{6}
```

for fixed $`0<\nu<1/2`$. Use Jensen and $`H\ge2`$; the last line of (3) is $`O(m(1+\log n)^{C'}/n^2)+O(n^{-H})`$ in the first case. The constants can be chosen before h and J by increasing the starting index.

### 3. Contracting a polynomial envelope

**Lemma 2.** Fix a sufficiently large integer k, and fixed polynomial bounds $`|f(p)|\le C_3 n^a`$ on dyad n. Let m be sufficiently large. Suppose the real function f satisfies

```math
           f=Pf\quad(n\ge m/2),\qquad \|f\|_{k,j}\le1\quad(j<m).
```

Then there is a constant $`c_f`$, bounded absolutely for fixed k, with

```math
                \|f-c_f\|_{k,n}\ll_k(m/n)^\rho\quad(n\ge m)           \tag{7}
```

for some $`\rho>0`$ depending only on k. The starting threshold for m may depend on the polynomial bounds.

Choose $`h>k(a+3)`$, then J. Since a segment of at most h small steps stays within $`O_{h,J}(\log n)`$ indices of n, for $`n\ge m`$,

```math
                    \|f-Sf\|_{k,n}\ll n^{a-h/k+o(1)}.              \tag{8}
```

This follows by expanding the identity until a stop, using the h-small exceptional event in §2 and the polynomial bound. The assumed buffer suffices. We use (4) for an envelope of degree $`a+2`$.

Here are the moving intervals. Use integer $`\Gamma>2`$, a small positive $`\lambda`$, and

```math
       m_i=m\Gamma^i,\quad r=1-\lambda/2,\quad
       W_i=W_0 r^i,\quad \rho=-\log r/\log\Gamma,\quad
       w=(4\log\Gamma)^{-1}.
```

An epoch means $`m_i\le n<m_{i+1}`$. For each sign $`\sigma\in\{-1,1\}`$ an endpoint is an upper bound for $`\sigma f`$, subject to a small error in kth norm. Take $`A_0^+=A_0^-=W_0/2`$, and inductively $`A_i^++A_i^-=W_i`$. At each epoch choose a sign $`\sigma_i`$ and define

```math
 \begin{split}
  U_n^\sigma&=A_i^\sigma-\lambda W_i{\bf1}_{\sigma=\sigma_i}
                + w\lambda W_i\log(n/m_i),\\
  A_{i+1}^\sigma&=A_i^\sigma-\lambda W_i{\bf1}_{\sigma=\sigma_i}
                +\lambda W_i/4 .
 \end{split}                                                        \tag{9}
```

For indices $`j<m`$ put $`U_j^\sigma=A_0^\sigma-\lambda W_0`$. Take $`\lambda<1/10`$, $`\rho\le\gamma`$, and $`r^{-1}\le1+\epsilon`$. All endpoints are bounded in absolute value by $`4W_0`$, as $`\sum_i\lambda W_i=2W_0`$.

At the start of epoch i, fix a small $`\tau>0`$ and consider the primes

```math
                        2^{\tau m_i}<q\le 2^{.0001m_i}.
```

Choose $`\sigma_i`$ so that the primes here satisfying
$`\sigma_i f(q)\le A_i^{\sigma_i}-W_i/2`$ carry at least half the reciprocal mass of this range. Such a sign exists because the inequalities for the two signs meet at the midpoint. By Mertens and (5) the probability of missing this selected set can be made as small as desired, uniformly in the epoch, by choosing $`\tau`$ small and then m large. A hit in $`p-1`$ belongs to the **first** stopping list $`S_0`$ and has weight at least $`\tau/\Gamma`$.

We prove on every dyad of epoch i

```math
                   \|(\sigma f-U_n^\sigma)_+\|_{k,n}
                                     \le\zeta W_i                   \tag{10}
```

for both signs, with a fixed small $`\zeta`$. It holds at earlier indices $`j<m`$ with $`W_0`$ in place of $`W_i`$ by taking $`W_0\ge 1/\zeta`$. Assume it for all earlier dyads. Write $`W(j)`$ for their epoch width, $`W_0`$ below m. Then $`W(j)/W_i\le r^{-1}(n/j)^\rho`$. For the normalized positive errors $`v=(\sigma f-U_j^\sigma)_+/(\zeta W(j))`$, (4) gives

```math
       \left\|\left(S[(\sigma f-U_j^\sigma)_+]
                           -2B\zeta W_i\right)_+\right\|_{k,n}
                              \le(1-3\epsilon)\zeta W_i .            \tag{11}
```

Indeed $`r^{-1}(1-5\epsilon)\le1-3\epsilon`$; v has the required polynomial envelope independently of m for fixed parameters.

To compare endpoints set $`Y=S{\bf1}_{j>(1-\nu)n}`$ with fixed small $`\nu>0`$, and define the nonnegative old-jump cost

```math
                   E_{\rm old}=\lambda\sum_{\ell<i}
                               W_\ell S{\bf1}_{j<m_\ell}.
```

For $`j<n`$, (9) gives

```math
 U_j^\sigma-U_n^\sigma
   \le -w\nu\lambda W_i{\bf1}_{j\le(1-\nu)n}
        +\lambda W_i{\bf1}_{\sigma=\sigma_i}
        +\lambda\sum_{\ell<i}W_\ell{\bf1}_{j<m_\ell}.                \tag{12}
```

Indeed all continuous expansions from j to n have slope at least $`w\lambda W_i`$ in the log index, and only jumps **after** j can worsen this inequality. For $`j<m`$ the initial allowance $`\lambda W_0`$ pays even if the expansion from m is too short.

On the chosen side, on a hit we may subtract a further $`W_i/4`$ from the right of (12) at one hit label when bounding $`\sigma f(q)-U_n^\sigma`$ by that side plus its positive error: directly $`\sigma f(q)-U_n^\sigma\le -(1/2-\lambda)W_i`$ there. Take $`\lambda\le\tau/(8\Gamma)`$, so this pays the entire current jump on a hit. On the other side there was no current jump. Thus, for either sign, with $`E_{\rm miss}`$ the event of no hit,

```math
 \begin{split}
 \sigma f-U_n^\sigma \le{}&
       S[(\sigma f-U_j^\sigma)_+]+ E_{\rm old}
             - w\nu\lambda W_i(S1-Y)+\lambda W_i{\bf1}_{E_{\rm miss}}\\
        &+|f-Sf|+4W_0(1-S1).
 \end{split}                                                         \tag{13}
```

This comparison does not use independence of the hit, high children or errors.

Choose $`\zeta=w\nu\lambda/(8B)`$. Except on $`Y>1/4`$ or $`S1<3/4`$, the negative term in (13) pays $`2B\zeta W_i`$. On their union add back this amount. By (6),

```math
           \|E_{\rm old}\|_{k,n}
                \le C_1\lambda W_i\sum_{a'\ge1}r^{-a'}\Gamma^{-a'/k}.
```

Here are choices in order. First choose $`\nu`$ sufficiently small that $`2B(C_4\nu)^{1/k}<\epsilon/2`$ for the exceptional Y bound by (6); the small $`S1`$ probability is $`o(1)`$. Next choose $`\Gamma`$ large enough that the last geometric sum times $`C_1`$ is below $`\epsilon w\nu/(16B)`$, using $`r^{-1}\le2`$. This is possible since w decays only logarithmically. Next choose $`\tau`$ small enough that $`\Pr_n(E_{\rm miss})^{1/k}<\epsilon w\nu/(16B)`$ for large m. Finally choose $`\lambda`$ to meet the preceding constraints, then $`W_0`$, then m. The last two terms in (13) cost $`o(\zeta W_i)`$ uniformly as m increases by (3), (8) and $`\rho<1/(10k)`$. The triangle inequality with (11) proves (10). The two endpoint limits are opposite numbers by their width and their absolute changes sum from epoch i to at most $`2W_i`$. Taking $`c_f=\lim_i A_i^+`$ proves (7).

### 4. Local forcing and signed labels

Suppose g on the primes is supported on $`m\le n<2m`$, has a fixed polynomial bound and satisfies $`\sup_n\|g\|_{2k,n}\le v`$, with $`m^{-a}\le v\le1`$ for any fixed $`a>0`$. Then the solution $`f=g+Pf`$, defined inductively, satisfies

```math
 \sup_n\|f\|_{k,n}\ll v,\qquad
       \|f-c_f\|_{k,n}\ll v(m/n)^\rho\quad(n\ge m)                    \tag{14}
```

for a constant $`c_f=O(v)`$. The constants may depend on the polynomial bounds and a. We detail the use of (7), as an unbounded g need not propagate pointwise.

Divide by v. The new functions still have fixed polynomial bounds, since $`f`$ vanishes below m, the weight sum never exceeds one and indices strictly decrease. For $`m\le n<5m`$ expand to the first stopping step or h steps. The remainder on h-small paths is negligible as in (8), and the initial toll has kth norm at most one. For a toll reached after $`1\le i<h`$ small steps, the $`2k`$-th moment is at most $`O((1+\log n)^{O(1)})`$. Indeed by Jensen we may sum that power with path weights. For a fixed list of i multipliers of product A the reached prime determines the start and is in $`O(1)`$ dyads at size $`\asymp 2^n/A`$, with prime counts costing $`O(1/A)`$ times the initial one. Sum $`1/A`$ over the lists, each multiplier at most $`((n-1)b)^J`$. The rare first small step and Cauchy–Schwarz now give bounded kth norm. Thus by Jensen and (3) the normalized $`z_n=E_n|f/v|^k`$ satisfy

```math
         z_n\le C_k+(C_k/n)\sum_{j<n}z_j+o(1)\max_{j<n}z_j .
```

Taking a running maximum absorbs the last term, and iteration over a factor of five in n bounds it by a constant. Use (7) after division by a fixed further constant with starting index $`5m`$. This proves (14), enlarging constants for bounded m by taking the starting index still larger if necessary. Real and imaginary parts may be treated separately.

Now put $`f(p)=\sum_{q\in I_u}z_q a_q C_q(p)/a_p`$. It satisfies $`f-Pf=z_p{\bf1}_{p\in I_u}`$, extending the coefficients by zero. Thus (14), splitting into a bounded number of dyad-index blocks, gives $`c_f`$ and

```math
                 \|f-c_f\|_{k,n}\ll_k(u/n)^\rho
```

for all n, after adjusting for $`n<u`$. By partial summation the limit of
$`y^{-1}\sum_{a_p\le y}a_p f(p)/p`$ is $`c_f`$: the sum with $`f-c_f`$ is $`O(\sum_{n\le 1+y/b}(u/n)^\rho)`$ before division by y, and $`\sum_{a_p\le y}a_p/p=y+O(1)`$. Single coefficients give the limits $`d_q`$ in §1, and hence $`c_f=\sum_{q\in I_u}z_q d_q`$ by linearity.

For integers use Jensen with weights $`a_p/L`$ over $`p\mid N`$, and $`\Pr(p\mid N)\ll1/p`$. The kth power cost of the errors is

```math
             O\left(L^{-1}\sum_{n\le1+L/b}(u/n)^{k\rho}\right)
                           =O((u/L)^{k\rho}).
```

The missing weight costs $`O(1/L)`$ by S (2). For primes use whole dyads for the errors above $`\sqrt X`$, counting their contribution with their sampling weights; below this cutoff use the polynomial bound and the exponentially small probability. The missing weight again costs $`O(1/L)`$. This proves the first assertion of (2), using a larger integer moment order for smaller k. In particular the mass $`\sum_{I_u}d_q`$ is bounded absolutely.

### 5. Small sets of names

Let $`E\subseteq I_u`$, $`w_E=\sum_{q\in E}1/q`$, and

```math
          f_E(p)=\sum_{q\in E}a_q C_q(p)/a_p,\qquad z_n=E_n f_E .
```

All fixed norms of $`f_E`$ are bounded uniformly by §4. For $`n\ge u`$ we have

```math
      z_n\le E_n{\bf1}_E+(C/n)\sum_{j<n}z_j+O(n^{-1/2}).             \tag{15}
```

Indeed expand $`f_E={\bf1}_E+P f_E`$ to the stopping step or h steps. Further tolls before the stop cost $`O_h(n^{-1+o(1)})`$ by the small first-step probability. Apply (3) with bounded dyad means for the last line, whose cost is $`O((1+\log n)^{C'+1}/n)`$. For the h-small remainder use the polynomial bound and h sufficiently large. On $`n<u`$ the means vanish.

Since $`\sum_n E_n{\bf1}_E\ll u w_E`$ for large u, iteration or summation with $`\prod_{u\le j\le m}(1+C/j)`$ gives

```math
             \sum_{n\le m}z_n\ll u(w_E+u^{-1/4})(m/u)^{C_5}
                             \quad(m\ge2u)
```

with $`C_5\ge2`$. Put $`h_0=w_E+u^{-1/4}`$. When small, take $`m=\lceil 2u h_0^{-1/(2C_5)}\rceil`$. The average over indices $`m/2\le n\le m`$ is then $`O(\sqrt{h_0})`$. By (7) as applied in §4 it differs from $`\sum_{q\in E}d_q`$ by $`O((u/m)^\rho)`$. This proves the second estimate of (2) with one fixed k, the rest of its range following by boundedness.

We also record the uniform reciprocal estimate, **before** taking limits:

```math
      \sum_{q\in I_u} w_q(y)\ll y/u,\qquad
      w_q(y)=\sum_{a_p\le y}\frac{C_q(p)}p
                       \qquad(y\ge u).                              \tag{16}
```

Sum $`(a_p/p) f_{I_u}(p)`$ on dyads and divide by u. For all $`b/2\le u\le L`$ one may therefore remove $`E\subseteq I_u`$ of reciprocal mass $`O(T^{-9})`$ such that on the remaining set $`G=I_u\setminus E`$

```math
             w_q(y)\le \frac{T^{10}y}{uq}
                   \quad(q\in G,\quad 0<y\le 2L).                  \tag{17}
```

Indeed test y doubling from u up to the first such point above $`2L`$, with half the displayed right side, and sum the exceptional reciprocal weights. There are $`O(T)`$ tests and below u there is no mass. We need (17) only for a power margin, not a precise law near the cutoff.

### 6. A source at the split of two paths

The following form will also be useful when different names are stopped at different heights. Here $`u\ge1,\ u\le L`$; take any $`G\subseteq I_u`$. For each $`q\in G`$ choose an arbitrary subset of **active indices** $`n\le 1+L/b`$, subject to

```math
                       w_q(nb)\le\kappa\le1                         \tag{18}
```

whenever n is active for q. At a parent p on dyad n define

```math
       J_q(p)=\#\{r\mid p-1:C_q(r)>0\},\qquad
       g(p)=\frac u{a_p}\sum_{\substack{q\in G\\n\ {\rm active\ for}\ q}}
                               (J_q(p)-1)_+ .
```

**Lemma 3.** The solution $`f=g+P f`$ satisfies, for every fixed k,

```math
                 \sup_n\|f\|_{k,n}\ll_k T\kappa^{c_k}+u^{-c_k}       \tag{19}
```

for some $`c_k>0`$. The constants do not depend on the subsets of active indices or on X, u or G.

In fact for each q the function $`u(C_q-1)_+/a_p`$ has exactly the toll $`u(J_q-1)_+/a_p`$ under $`1-P`$: below a split add the individual excesses, then count one fewer than the number of occupied branches, if any. At $`p=q`$ there is no occupied branch and the singleton creates no excess. Thus

```math
                      0\le g\le f\le f_{I_u}
```

pointwise. This accounts even for branches meeting again after the split. The functions have a common polynomial envelope and uniformly bounded fixed moments by §4.

Apply M (6) on dyad n to the set of possible r hitting a fixed active q. Its reciprocal mass is at most $`w_q(nb)`$. By taking the smaller of $`1/10`$ and $`\sqrt{w_q(nb)}/10`$ for the parameter there (omitting zero terms), we have

```math
                  E_n\binom{J_q}2\ll w_q(nb)^{3/2}+w_q(nb)/n .
```

Use (16), (18) and $`a_p\gg n`$. This gives $`E_n g\ll\sqrt{\kappa}+1/n`$. There is no source for $`nb\le u`$. On each block $`m\le n<2m`$ interpolate the last estimate with the uniform $`4k`$-norm bound to get

```math
             \|g\|_{2k,n}\ll_k(\sqrt{\kappa}+1/m)^{1/(4k-1)}.
```

Use any sufficiently large integer k first. Apply (14) to this block alone, allowing a floor $`m^{-2}`$ and absorbing bounded constant factors by scaling. There are $`O(T)`$ doubling blocks from $`m\asymp u`$ to $`O(L)`$; the inverse powers of m sum geometrically. Linearity and the triangle inequality give (19).

We apply this first for $`u\ge T+H\log T`$, with H a sufficiently large **fixed** number depending on k. Use the list G in (17), all indices to $`1+L/b`$ active. Then $`\kappa=2T^{10-H}`$ works for large X. Hence (19) gives a power saving in T after choosing H. On primes up to $`2X`$, f is precisely $`u/a_p`$ times the number of excess occurrences for names in G. We can use $`a_q`$ in place of u for an upper bound at cost two. The removed names have full log weight divided by $`a_p`$ of kth norm at most

```math
                      O_k\big(T^{-c}+(u/n)^\rho\big)
```

on prime dyad n by §§4–5 and $`u\ge T`$, decreasing c if necessary. We use this last estimate only for $`u\le C_6 T`$, with $`C_6`$ fixed.

Pass to the four samples with denominator L. For the removed list use (2); for f use whole dyads on primes, or on integers Jensen with the weights $`a_p/L`$ on the initial primes. In the latter case $`\Pr(p\mid N)\ll1/p`$ and $`\sum_{p\le2X}a_p/(pL)\ll1`$. Extra collisions between different initial primes for the names in G have expected normalized weight

```math
       \ll \frac uL\sum_{q\in G} w_q(L)^2
                                      \ll \kappa
```

by divisibility by two distinct primes and (16). Interpolate this bound with the fixed higher moments of their full normalized weight from (2). Thus for some $`\delta_k>0`$, uniformly on $`T+H\log T\le u\le C_6 T`$,

```math
                \left\|\frac1L\sum_{q\in I_u}a_q(C_q-1)_+\right\|_k
                         \ll_{k,C_6} T^{-\delta_k}.                  \tag{20}
```

The collision identity in this section uses individual names, not an assertion about hitting an entire set at most once.

### 7. Assembling the two sides of the cutoff

The distinct weight through $`a_q\le T-H\log T`$ divided by L is $`O(T^{-H})`$ deterministically by the elementary prime sum. In the strip $`T-H\log T<a_q\le T+H\log T`$ even the full normalized weight has kth norm $`O_k(T^{-\delta})`$ by (2): its reciprocal mass is $`O_H((\log T)/T)`$ by dyadic prime counts, and the strip lies in one $`I_u`$ with $`u\asymp T`$. Above this strip, (20) covers the range through $`C_6 T`$ with finitely many intervals. Finally take $`C_6`$ large in terms of k and use S (13), which on a shell $`v<a_q\le2v,\ v\ge C_6T`$, bounds the normalized excess log mass in kth norm by $`O_k(v^{-2})`$. Indeed bound the log by $`2v`$ and count all excess occurrences above v. Sum on the doubling grid. Together these estimates prove the first line of (1).

Summing (2) over doubling bands through T costs $`O_k((T/L)^\delta)`$ for the difference between full normalized weight below T and $`A(T)`$, taking a final partial band if needed. This proves the second line; the same argument through L gives a bounded error, proving the last line. The errors are upper bounds on moment norms; in particular subtracting expectations preserves the estimates up to a factor two.

For completeness, bounded weight per doubling band gives $`A(y)\ll\log y`$. For a lower bound let $`N_v`$ count all occurrences with $`a_q>v`$. S (12) gives, for fixed $`v\ge b/2`$, as $`X\to\infty`$,

```math
           c-o(1)\le \mathbb E(vN_v/L)\le C+o(1)
```

with absolute positive constants. Fix $`M>2C/c`$. Apply this also at $`Mv`$ and use (2) on $`v<a_q\le Mv`$ with fixed v; the full normalized log mass there dominates $`v(N_v-N_{Mv})/L`$. We obtain

```math
                     \sum_{v<a_q\le Mv} d_q\ge c/2.                 \tag{21}
```

The lower bound for A follows by summation. Only the named constants in (1)–(2) are used, not an identification of $`d_q`$ with $`1/q`$.
