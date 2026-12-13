# A sieve carried down the largest child
## Stretched exponential decay at every exponent below one, uniformly over hereditary sets of primes

*Research draft. The proof below does not use results from the other manuscripts of this project or any unproved distribution hypothesis. No external review or priority claim.*

> **导读**　若留下素数 p 就必须留下 $`p-1`$ 的全部素因子，如何从这个集合自己的欧拉积 B 看出它的素数在 $`e^B`$ 以后迅速减少？本文不数完整的树，也不作平稳化。只沿一条边向下走，把父节点的素性要求也带走。筛的维数每走一步加一，补偿来自小乘子的倒数和。最重要的是记录下一步会在哪里产生新的剩余类重合，而不是每步重新付清所有旧的重合。任意固定的指数 $`\gamma<1`$ 都适用，不含端点 1。

### 1. Statement

Call a set S of primes hereditary if $`p\in S`$ implies that every prime factor of $`p-1`$ belongs to S. Let S be proper and put

```math
 \mathcal S=\{n\ge1:p\mid n\Rightarrow p\in S\},\qquad
 B=\sum_{m\in\mathcal S}\frac1m
            =\prod_{p\in S}(1-1/p)^{-1}.
```

Here and below p as a divisor denotes a prime. We use [Ford, Theorem 1](https://arxiv.org/pdf/1212.3498#page=1) only for $`B<\infty`$. That theorem gives a power saving with exponent depending on an omitted prime; the question here is different, namely uniform decay expressed using B, including the range of transition. Use natural logs.

**Theorem 1.** For every fixed $`0<\gamma<1`$ there are constants $`c,C>0`$, independent of S, such that a uniform prime or integer N, sampled through X or in $`(X,2X]`$, satisfies

```math
             \Pr\{N\in\mathcal S\}\le C\exp(-c(\log X/B)^\gamma).
                                                                        \tag{1}
```

Take $`X\ge3`$ and samples that are nonempty. In particular, after decreasing c,

```math
      \sum_{\substack{p\in S\\ \log p>B}}
              \frac{\exp(c(\log p/B)^\gamma)}p\le C,\qquad
      \sum_{\substack{p\notin S\\ \log p\le B}}\frac1p=O(1).             \tag{2}
```

The first assertion of (2) follows by summing (1) over dyads, using
$`\int_1^\infty e^{-c v^\gamma}\,dv/v<\infty`$; the second then follows by Mertens' theorem. One may take a single fixed $`\gamma`$ in the second assertion. We describe a height consequence in §7. In the proof it is **not** necessary to assume either a height estimate or an entropy theorem.

Here is the issue with peeling just one prime. If $`p=1+mq\in S`$, then $`q\in S,\ m\in\mathcal S`$, but one cannot treat the primality of $`1+mq`$ as independent of the event $`q\in S`$. We retain it in the next test, increasing the dimension of the sieve. In a system of h tests the one-step cost will be essentially h times a logarithm, not a new exponential in h. We also keep track of a possible collision with the **next** primality test. Omitting all the small primes in the sieve is affordable, but using a separate worst-case bound on all the larger exceptional divisors at every step would not be.

### 2. A sieve and a starting estimate

We record the needed upper sieve. For h distinct, pairwise nonproportional affine forms $`a_i n+b_i`$ with positive integer slopes and nonnegative integer constants, let $`\nu_\ell`$ be the number of roots of their product modulo a prime $`\ell`$. Assume primitive forms, i.e. $`(a_i,b_i)=1`$. In our applications the variables are larger than 1, so a nonprimitive form cannot give a prime and can be discarded along with its entire case. Take

```math
 R_h=(10(h+1))^{D},\qquad
 \Sigma_h=\prod_{\ell>R_h}
             (1-\nu_\ell/\ell)(1-1/\ell)^{-h},\qquad
 P_h=\prod_{\substack{\ell>R_h\\\ell\mid\prod_i(a_i+b_i)}}(1-1/\ell)^{-1},
 \qquad \Gamma_h=\Sigma_h P_h.                                        \tag{3}
```

Here D is a sufficiently large fixed integer chosen in §4. At all but finitely many primes $`\nu_\ell=h`$, so $`\Sigma_h`$ is well defined. It and every subproduct are bounded below by an absolute positive constant: at $`\ell>R_h`$ the log factor is bounded below by $`-O(h^2/\ell^2)`$. Write

```math
                  \Lambda_h(d)=
                \prod_{\ell\mid d,\ \ell>R_h}(1-h/\ell)^{-1}.
```

For a real $`x\ge3`$, write $`L=\log x`$. On an interval of length at most $`3x/d`$, $`1\le d\le x^{1/3}`$, count integers t for which all the forms evaluated at $`n=1+dt`$ are primes exceeding x. The bound is

```math
          \left(\frac{C_D h\log(2h)}L\right)^h
                    \Sigma_h\Lambda_h(d)\,\frac{x}{d}.               \tag{4}
```

The same holds at $`n=t`$ with $`d=1`$. We recall the elementary proof to specify the dependence on h. Put $`U=x/d,\ z=U^{c_0/h}`$ for sufficiently small absolute $`c_0>0`$. At $`R_h<\ell\le z`$ omit primes dividing d, and sieve $`\nu_\ell`$ classes at every other prime; primes with zero classes need not be used. On squarefree products of the sieve primes put

```math
 g(r)=\prod_{\ell\mid r}\nu_\ell/\ell,\qquad
 b(r)=\prod_{\ell\mid r}\frac{\nu_\ell}{\ell-\nu_\ell},
 \qquad G=\sum_{r\le U^{1/8}}b(r).
```

Sums include 1. In the square $`(\sum_d\lambda_d 1_{\{\text{bad at all primes of }d\}})^2`$ use temporarily d as a sieve index, restricted like r. Choose

```math
       \sum_{r\mid d}g(d)\lambda_d=\mu(r)b(r)/G
```

by inversion, where $`\mu`$ denotes the Möbius function. This gives $`\lambda_1=1,\ |\lambda_d|\le1`$: the latter follows by multiplying the sum over $`s\le U^{1/8}/d,\ (s,d)=1`$ of $`b(s)`$ by $`\prod_{\ell\mid d}(1+b(\ell))`$ and comparing with G. The main quadratic form with entries $`g([d,e])`$ equals $`1/G`$ by expanding $`1/g((d,e))=\sum_{r\mid(d,e)}1/b(r)`$. Counting by classes gives the upper bound $`3U/G+O(U^{1/3})`$, since $`\prod_{\ell\mid[d,e]}\nu_\ell\le[d,e]^{1/8}`$ for $`D\ge8`$.

The full Euler product for G has mean $`\log r`$ at most $`O(h\log z)`$ under its normalized weights, by $`\sum_{\ell\le z}\log\ell/\ell\ll\log z`$ (the empty case costs zero). Hence $`G\ge\frac12\prod(1-\nu_\ell/\ell)^{-1}`$ by choice of $`c_0`$. Mertens' theorem and the lower bounds on subproducts in (3) give (4), with the omitted divisors of d charged by $`\Lambda_h(d)`$; if $`z<R_h`$ use the trivial bound. The error is harmless uniformly: $`(C h/L)^h\ge \exp(-L/(Ce))`$ for $`C>0`$, and $`U\ge x^{2/3}`$.

We need an initial estimate even before the main induction. For $`x\ge3`$,

```math
  \#\{p\in S:x<p\le2x\}\ll \frac{x}{L}\min(1,B/L),
  \qquad
  \sum_{\substack{p\in S\\\log p>y}}\frac1p\ll B/y\quad(y\ge B).
                                                                        \tag{5}
```

Indeed sieve $`p=1+n`$ for primality and forbid $`n=0\bmod\ell`$ at every omitted prime $`\ell`$, in both cases for $`3\le\ell\le x^{c_0/2}`$. The proof of (4) with at most two classes applies, omitting a bounded initial segment. Compared with one class the reciprocal of G gains a factor at most

```math
            C\prod_{\substack{\ell\le x^{c_0/2}\\\ell\notin S}}
                             (1-1/\ell)\ll B/L.
```

Sum over dyads for the second assertion. In particular for the probability measure

```math
                      \mathbf P(m)=\frac{1_{\mathcal S}(m)}{B m}
```

we have

```math
                     \mathbf E\sqrt{\log m/B}\ll1.                    \tag{6}
```

In fact the prime exponents are independent geometric variables on S, of means $`1/(p-1)`$. Use subadditivity of the square root, then $`\sum_{p\in S}\sqrt{\log p}/(p-1)\ll\sqrt B`$, by Mertens below $`e^B`$ and the tail in (5) above it.

### 3. Passing the old tests to a new variable

A family $`\mathcal F`$ will always include the form n itself. At $`n=1+mq`$ with positive integer m pass to the family in q

```math
       \mathcal F'_m=\{q\}\cup\{a_i m q+(a_i+b_i):1\le i\le h\}.
```

It has $`h+1`$ pairwise nonproportional forms. Ignore values of m giving a nonprimitive form. Define

```math
       D_{\mathcal F}(m)=\prod_{i=1}^h(a_i m+a_i+b_i),\qquad
       V_h(m)=\prod_{\ell>R_h,\ \ell\mid D_{\mathcal F}(m)}
                                                  (1-1/\ell)^{-1}.
```

Then

```math
       \Gamma_{h+1}(\mathcal F'_m)
          \ll \Gamma_h(\mathcal F)\Lambda_h(m)V_h(m).                 \tag{7}
```

To verify it use $`\ell>R_{h+1}`$. If $`\ell\nmid m`$, all old roots are moved bijectively. Adding the test q adds one root unless zero is already among the moved roots. With an added root the local $`\Sigma`$ ratio is

```math
       \frac{1-(\nu_\ell+1)/\ell}{(1-\nu_\ell/\ell)(1-1/\ell)}
                           \le1.
```

Without one it is $`1/(1-1/\ell)`$, but precisely then $`\ell\mid\prod_i(a_i+b_i)`$ so it was reserved in $`P_h`$. If $`\ell\mid m`$, at least one root is present, so the ratio is at most $`(1-h/\ell)^{-1}`$. The next reserve costs at most $`V_h(m)`$. Removing the old primes up to the new threshold costs a bounded factor by (3). This proves (7).

### 4. Paying for the new reserve

Fix for now a large outer scale $`x_0`$, $`L_0=\log x_0,\ K=L_0/B\ge2`$. Take

```math
          1\le h\le K+1,\qquad
          a_i\le x_0,\quad b_i\le h x_0 .
```

For every fixed $`w\ge2`$, if D in (3) is sufficiently large in terms of w, uniformly in these choices,

```math
   \left(\mathbf E\left[1_{m\le 2x_0}
                        (\Lambda_h(m)V_h(m))^w\right]\right)^{1/w}
                                   \ll_w 1+\log K .                  \tag{8}
```

All constants may depend on the fixed choice of D. For $`\Lambda_h`$, even without the restriction on m, the $`2w`$-th moment is bounded by

```math
                       \exp\left(O_w(h)\sum_{\ell>R_h}\ell^{-2}\right)
```

using independence in (6). It suffices to bound the $`2w`$-th moment of $`V_h`$.

On $`m\le2x_0`$, $`\log D_{\mathcal F}(m)\ll K^2 B`$. The part of $`V_h`$ from primes $`\ell>B`$ is pointwise $`O(1+\log K)`$: use Mertens up to $`2+K^2B`$, and above this point the sum of reciprocals of divisors that are prime is bounded by comparing with $`\log D_{\mathcal F}(m)`$. This step uses **one** factor per prime, regardless of how many forms meet.

For the part $`V_{\rm sm}`$ from $`\ell\le B`$ use any squarefree d supported on $`R_h<\ell\le B`$. By primitivity the condition $`d\mid D_{\mathcal F}(m)`$ is covered by at most $`h^{\omega(d)}`$ classes. In each class the sum of $`1/m`$ up to $`\exp(B\sqrt d)`$, even without the support condition, is at most $`1+O(B/\sqrt d)`$ by the spacing d. For larger m use (6), giving

```math
      \mathbf P(d\mid D_{\mathcal F}(m))
                         \ll h^{\omega(d)}(d^{-1/4}+1/B).
```

Expansion now gives

```math
 \mathbf E V_{\rm sm}^{2w}
 \le 1+C_w\prod_{\ell>R_h}(1+C_w h/\ell^{5/4})
       +C_w B^{-1}\exp\!\big(C_w h\log\log(3B)\big).
```

The first product is bounded. If $`\log B\ge(h+1)^3`$ so is the last term. Otherwise use instead

```math
 V_{\rm sm}^{2w}-1
       \ll_w (\log(3B))^{2w}\!
          \sum_{\substack{\ell>R_h\\\ell\le B,\ \ell\mid D_{\mathcal F}(m)}}
                                                              \frac1\ell .
```

The expected sum is $`\ll h(R_h^{-1/4}+\log\log(3B)/B)`$; if it is nonempty $`B>R_h`$. Taking, for example, $`D\ge100(w+1)`$ gives a bounded expectation in this range as well. This proves (8) by Cauchy–Schwarz.

### 5. The induction and its exponential budget

We prove the following outer dyadic estimate, for all proper hereditary S and all $`x_0`$ with $`K\ge1`$:

```math
  \#\{p\in S:x_0<p\le2x_0\}
       \le D_1\,\frac{x_0}{L_0}
                     \exp\{-c K^\gamma+c(1+\log K)^d\}.               \tag{9}
```

The letter d here is a fixed positive integer, not a divisor. The polylogarithmic allowance is used only inside the induction, and will be absorbed by reducing the final c in (1). We specify the constants to avoid dependence on unknown uniformity in (9).

First take $`0<\delta<1/24`$ so small that $`8\delta^{1-\gamma}<1/4`$. Choose

```math
 \sup_{0<z\le1-\delta/2}
           \frac{1-(1-z)^\gamma}{z^\gamma}<\rho<\rho'<1 .
```

The strict margin follows from $`z^\gamma+(1-z)^\gamma>1`$ in the interior and the zero limit of the quotient at zero. Fix $`w\ge2`$ with $`\rho' w/(w-1)<1`$, then D for (8). Take d so large that

```math
                             \gamma/d<(1-\gamma)/2 .
```

Let $`H_0>1`$ be a large constant depending on $`\delta,\rho,\rho'`$, to be made precise below, and use

```math
                          D_h=(A h\log(2h))^h
```

with A large enough that (4) holds with factor $`e^{-2H_0h}D_h`$ in place of its dimensional constant. In particular $`D_{h+1}/D_h\ll_A h\log(2h)`$. Only after fixing these constants take $`0<c\le1`$ small.

Induct by dyadic ranges of $`x_0`$, assuming (9) at every scale $`x'\le x_0/2`$ with $`\log x'\ge B`$. Below that threshold the elementary bound in (5) will suffice. When $`K^\gamma\le(1+\log K)^d`$ or $`c K^\gamma\le H_0`$ the conclusion follows directly from (4) for one form n, enlarging A to include any bounded initial cases; $`\Gamma_1=1`$. Thus we can and will require K sufficiently large in the other cases by decreasing c.

Here is the needed consequence of the outer induction hypothesis. For any one fixed $`0<b<1`$, uniformly in the scale and in S,

```math
  \sum_{\substack{p\in S\\p\le x_0^{1-\delta/2}}}
       \frac{\exp(b c(\log p/B)^\gamma)-1}{p}=o_{c\downarrow0}(1).    \tag{10}
```

For $`\log p\le 2B`$ this follows by partial summation or summing the powers of $`\log p`$ with Mertens' bound. For the other primes group by dyad with lower endpoint $`e^y`$ and $`u=y/B\ge1`$. By (5) and (9) their reciprocal mass is

```math
       \ll \frac1y\min\left(u^{-1},
                    D_1 e^{-c u^\gamma+c(1+\log u)^d}\right).
```

The hypothesis is applicable since the largest lower endpoint is less than $`x_0/2`$. Any harmless first boundary dyad can be included in the small-prime bound. The maximum exponential weight on the dyad is at most $`\exp(b c u^\gamma+O(c))`$. Interpolate the minimum with exponent $`(1+b)/2`$ on the second term. Even after the maximum weight this gives $`\ll_b u^{-(1-b)/2}/y`$, since the remaining exponent is bounded above uniformly for $`c\le1`$. The sum over $`u>U`$ is therefore $`O_b(U^{-(1-b)/2})`$, and on bounded u the weight minus one tends uniformly to zero. This proves (10).

For $`m\in\mathcal S`$, subadditivity gives
$`(\log m/B)^\gamma\le\sum_{p^a\parallel m}a(\log p/B)^\gamma`$. For c sufficiently small $`e^{bc(\log p/B)^\gamma}\le \sqrt p`$ for all primes. Thus the Euler product and (10) imply

```math
 \frac1B\sum_{\substack{m\in\mathcal S\\m\le x_0^{1-\delta/2}}}
                \frac{\exp(b c(\log m/B)^\gamma)}m\le 2.              \tag{11}
```

Indeed the log ratio at each prime is $`\ll (e^{bc(\log p/B)^\gamma}-1)/p`$; remove the upper bound on m after retaining the prime cutoff. We use (10)–(11) only for finitely many choices of b made before c.

### 6. The descending step

Keep $`x_0,K`$ fixed. For $`1\le k=L/B\le K,\ L=\log x`$, and a primitive family as in §3 with $`a_i x\le x_0,\ b_i\le h x_0`$, we claim

```math
 \begin{split}
 N_h(x;\mathcal F)
    &:=\#\{p\in S:x<p\le2x,\ a_i p+b_i\ \text{prime for all }i\}\\
    &\le D_h \Gamma_h(\mathcal F)\frac{x}{L^h}
                    \exp\{-c k^\gamma+c(1+\log K)^d\}.               \tag{12}
 \end{split}
```

It is enough to use $`1\le h\le\lceil K^\gamma\rceil+1`$, proving this claim by **descending** induction on h. The family $`\{n\}`$ at $`x=x_0`$ gives (9). The saving in (12) is relative to the local scale k but the allowance is at the fixed outer scale K.

If

```math
                  c k^\gamma\le c(1+\log K)^d+H_0 h,                 \tag{13}
```

use (4) and the choice of A. For $`e\le x<3`$ the same bound holds trivially by enlarging A. This includes the start at the largest h. In the remaining case

```math
              h<c k^\gamma/H_0,\qquad 1+\log K<k^{\gamma/d}.
```

In particular k is as large as needed in the arguments below, by making c small independently of $`x,x_0,h`$.

**Small children only.** First let all prime factors of $`p-1`$ be at most $`x^\delta`$. They belong to S. Multiplying factors with multiplicity gives a divisor in $`[x^{1/4},x^{1/3}]`$. Write

```math
       \sigma=8c k^\gamma/L,\qquad
       J_\sigma(D')=(D')^\sigma
                         \prod_{\ell\mid D'}(1-\ell^{-\sigma}) .
```

This Jordan weight is nonnegative and its sum over divisors of n is $`n^\sigma`$. Thus the sum of $`J_\sigma(D')`$ over divisors of $`p-1`$ up to $`x^{1/3}`$ is at least $`\exp(2c k^\gamma)`$. Apply (4) to $`p=1+D't`$. After division by $`D_h\Gamma_h x/L^h`$ the resulting upper bound is at most

```math
   e^{-2H_0 h-2c k^\gamma}
       \prod_{\substack{\ell\in S\\\ell\le x^\delta}}
       \left(1+\frac{\Lambda_h(\ell)(\ell^\sigma-1)}
                         {\ell(1-\ell^{-1+\sigma})}\right).
```

Indeed the admissible interval for t has length $`x/D'`$; we extended the positive divisor sum to all products with the indicated prime factors. Now $`\Lambda_h(\ell)\le2,\ \sigma\le1/2`$ and

```math
      \sigma\log\ell\le8c\delta^{1-\gamma}(\log\ell/B)^\gamma
                         \le(c/4)(\log\ell/B)^\gamma .
```

By (10) the product is at most 2 for small c. This part is less than half the bound in (12).

**A large child.** Otherwise take the largest prime divisor $`q>x^\delta`$ of $`p-1`$. Write $`p=1+mq`$. Then $`q\in S,\ m\in\mathcal S,\ 2\le m\le 2x^{1-\delta}`$. Keeping the primality of p as one of the tests, the contribution at this m is bounded by

```math
                       \sum_{x'=x/m,\,x/(2m)}
                                 N_{h+1}(x';\mathcal F'_m).
```

The two dyads cover the possible q. We need not insist that q be largest in this upper bound. The new slopes satisfy $`a_i m x'\le x_0`$; the new constants satisfy $`a_i+b_i\le(h+1)x_0`$. Also $`k'=(\log x')/B\ge(\delta/2)k\ge1`$ for large k. Hence the induction at $`h+1`$ applies.

Let $`z=1-k'/k`$, so $`0\le z\le1-\delta/2`$, $`zk\le\log(2m)/B`$. Then

```math
 c(k^\gamma-(k')^\gamma)+(h+1)\log(k/k')
 \le c\rho (zk)^\gamma+C_\delta h z
 \le c\rho'(zk)^\gamma
 \le c\rho'(\log m/B)^\gamma+O(1).                                  \tag{14}
```

Here take $`H_0>C_\delta/(\rho'-\rho)`$, with $`C_\delta`$ covering both the factor $`h+1\le2h`$ and the maximum of $`-\log(1-z)/z`$; this is the promised choice. The strict inequality in the choice of $`\rho`$ is the use of $`\gamma<1`$.

By (7), (12) at $`h+1`$, and (14), division by the **full** proposed bound in (12) now gives a ratio at most

```math
    \ll_A\frac{h\log(2h)}L
     \sum_{\substack{m\in\mathcal S\\m\le x_0^{1-\delta/2}}}
             \frac{\Lambda_h(m)V_h(m)}m
                         \exp(c\rho'(\log m/B)^\gamma).
```

We used $`2x^{1-\delta}\le x_0^{1-\delta/2}`$ for the large scales at issue. Hölder's inequality with (8) and (11) at $`b=\rho'w/(w-1)`$ bounds this by

```math
            \ll \frac{h\log(2h)}{k}(1+\log K)
                   \ll k^{\gamma-1+\gamma/d}\log(2k).
```

It is below $`1/2`$ for sufficiently large k. The constants here no longer depend on c, so c can indeed be fixed once for all scales. The two cases prove (12), completing both inductions.

Absorbing the polylogarithmic allowance in (9) proves the prime dyadic bound of (1). For an integer in $`(X,2X]`$ with all prime factors in S, a prime factor above $`X^\delta`$ costs at most a constant times the sum of reciprocals of primes of S above this point. By the prime dyadic result this is $`O(\exp(-c'(\log X/B)^\gamma))`$ for large $`\log X/B`$. Otherwise apply the same Jordan divisor test to the integer itself, using the probability bound $`O(1/D')`$ for divisibility by $`D'\le X^{1/3}`$. The Euler cost is bounded as in (10), now using the proved (9). For either population the through-X assertion follows by summing dyads down to $`\sqrt X`$ and bounding the remainder trivially. This finishes Theorem 1. $`\square`$

### 7. An arithmetic application

Let $`H(p)`$ be the number of vertices in a longest descending prime chain from p, proceeding to any prime dividing the previous prime minus one. On integers take the maximum among the prime factors. Let $`J(n)`$ count iterations of Carmichael's function needed to reach 1, with both functions zero at 1. For $`Z=H`$ or J, the sets $`S_h=\{p:Z(p)\le h\}`$ are hereditary: $`J`$ is a maximum over prime powers dividing n by preservation of lcm, and $`J(p)=1+J(p-1)`$ for odd p. The sets are proper, for instance by constructing arbitrarily long ascending prime chains by Dirichlet's theorem. Write

```math
            u_h=\log B(S_h),\qquad T=\log\log X .
```

The necessary condition that every prime divisor of a sample of height at most h belong to $`S_h`$ and (1) give, on all four populations,

```math
            \Pr\{Z(N)\le h\}
                    \le C_\gamma\exp(-c_\gamma e^{\gamma(T-u_h)})
                         \qquad(0<\gamma<1).                          \tag{15}
```

Thus there is a double exponential in this **inverse** coordinate using only the sieve route. The endpoint $`\gamma=1`$ in (15) does not follow by taking a limit of (1). Neither the growth of $`u_h`$ to within bounded error nor a normal order for either height is asserted.
