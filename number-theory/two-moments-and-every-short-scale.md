# Two moments and every short scale
## A reduction for the de Bruijn–Erdős–Turán prime-distance sum

> **导读**　把比 $n$ 小的素数到 $n$ 的距离逐个取倒数相加。在全部整数上、只在素数上，这个和的二次矩趋近 1 是两道表面不同的问题。本文给出一对精确正核，证明两者都等价于每个固定 $0<\theta<1$ 上长度 $X^\theta$ 的几乎处处短区间素数定理。末节单独定位一处需要额外估计的代换。这里证明的是等价性，并未证明这些命题成立。本文为研究稿，未经同行评议。

### 1. What is equivalent to what?

Write

```math
f(n)=\sum_{\substack{p<n\\ p\ {\rm prime}}}\frac1{n-p}.
```

Here p and q always denote primes. On [pp. 62–63 of his 1977 paper][Er], Erdős records an integer first and second moment in (2), then singles out the second moment sampled at primes just before (6). These statements have different labels in [the formal-conjectures catalogue][FC]. We prove that **the two second moments stand or fall together**. More precisely each is equivalent to a short-interval assertion at every fixed positive power scale. We do not prove that assertion.

Take integer $X\to\infty$ and $L=\log X$. Define

```math
A_X=\frac L X\sum_{p\le X} f(p),\quad
     B_X=\frac1X\sum_{n\le X}f(n)^2,\quad
     C_X=\frac L X\sum_{p\le X} f(p)^2 .
```

The prime number theorem, abbreviated PNT, gives $L\pi(X)/X\to1$, so either normalization at the primes gives the same limit.

**Theorem.** The following assertions are equivalent.

1. $B_X\to1$.
2. $A_X\to1$.
3. $C_X\to1$.
4. For **every fixed** $0<\theta<1$, with $h=\lfloor X^\theta\rfloor$,

```math
\frac1X\sum_{n=1}^X
             \left|\frac{L}{h}\big(\pi(n+h)-\pi(n)\big)-1\right|^2
                         \longrightarrow0 .                       \tag{1}
```

5. For each fixed $s>0$, both

```math
\frac1X\sum_{n\le X}|f(n)-1|^s,\qquad
        \frac L X\sum_{p\le X}|f(p)-1|^s
```

tend to zero.

In 1–3 it suffices to assume a limit superior at most one. In (1) it suffices to require convergence in probability on the same integers, or to check a sequence of fixed exponents tending to zero. In particular, **the proposed pointwise $\liminf f(n)=1$ would imply (1)**. No assertion here gives the converse for that pointwise question, or answers the other two pointwise questions in [Problem 950][FC].

The main device is a pair of nonnegative scale mixtures, one for each of $A_X,B_X$. The weights on the logarithmic scale turn out to be $1,2\theta$ respectively. This also clarifies how much is needed for the first asymptotic substitution in the argument for Lemma 3 of [an answer by Gorodetsky][MO]. Section 6 treats that step separately. This is a research draft; no priority claim is made.

### 2. Two elementary sieve bounds

For clarity we give the sieve details. For a fixed $j\ge1$, different integer shifts $b_1,\ldots,b_j$, and n in an interval of length Y, the count with every $n-b_i$ prime is

```math
\ll_j \frac{Y}{\log^j Y}\,F_j\left(\left|\prod_{i<k}(b_i-b_k)\right|\right),
       \qquad F_j(m)=\prod_{p\mid m}(1+C_j/p),                    \tag{2}
```

for $Y\ge3$ and a sufficiently large constant $C_j$. A small prime among the values, at most $Z=Y^{1/20}$, costs $O_j(Z)$ exceptions. For primes $p\le Z$ let $\nu(p)$ be the number of residues hit by the shifts. If $\nu(p)=p$ for some p, only these exceptions are possible. Otherwise put

```math
g(p)=\nu(p)/p,\qquad u(p)=g(p)/(1-g(p))
```

and extend by multiplication to squarefree indices. All subsequent divisor indices are squarefree. For $d\le Z$ put

```math
G=\sum_{r\le Z}u(r),\quad y_r=\mu(r)u(r)/G,\qquad
        \lambda_d g(d)=\sum_{\substack{r\le Z\\d\mid r}}\mu(r/d)y_r,
```

where $\mu$ is the Möbius function. Then $\lambda_1=1,\ |\lambda_d|\le d$ and

```math
\sum_{d,e\le Z}\lambda_d\lambda_e\,g([d,e])
    =\sum_{r\le Z}\frac1{u(r)}
           \left(\sum_{r\mid d,\ d\le Z}\lambda_d g(d)\right)^2=1/G.
```

Here $[d,e]$ denotes least common multiple; the identity follows by expanding $1/g((d,e))$ as a divisor sum. Majorize by the square of the sum of $\lambda_d$ over d dividing $\prod_i(n-b_i)$. Each divisibility count for modulus m has main term $Yg(m)$ and error $O(m)$ by residue classes. The result is $Y/G+O(Z^6)$.

To bound G below, form $\prod_{p\le Z^\eta}(1+u(p))$ with a sufficiently small fixed $\eta>0$ depending only on j. In its expansion weighted by $u(r)$, the average of $\log r$ is
$\sum_{p\le Z^\eta}g(p)\log p\le C j\eta\log Z$ by partial summation and $\pi(t)\ll t/\log t$. Hence at least half the weight has $r\le Z$. Off the prime divisors of the difference product,
$1+u(p)=(1-j/p)^{-1}\ge(1-1/p)^{-j}$.
At each remaining prime a loss factor $1+C_j/p$ suffices. Finally $\prod_{p\le T}(1-1/p)^{-1}\ge\sum_{n\le T}1/n$. This proves (2), absorbing bounded Y.

We record how the factors in (2) average. Write $H_d=\sum_{j\le d}1/j$. For any fixed power K, $F_j(m)^K$ on $m\ge1$ is bounded by a sum over squarefree $a\mid m$ of $C^{\omega(a)}/a$, for a constant depending on $j,K$; $\omega$ counts distinct prime factors. Thus it has bounded mean on $1\le m\le D$, also for the probability weights $1/(m H_D)$, by $\sum_a C^{\omega(a)}/a^2<\infty$. The same bound holds on nonzero differences of two independent samples with these harmonic weights: indeed

```math
\sum_{\substack{x,y\le D\\x\ne y,\ a\mid x-y}}\frac1{xy}
        \le 2\sum_{x\le D}\frac1x\sum_{k\le D/a}\frac1{ka}
        \le 2H_D^2/a .
```

By Hölder one may multiply any fixed number of such factors on distinct shifts, including their differences from the fixed shift zero. No independence between different pairs is needed.

Use $\mathbb E_0$ for $X^{-1}\sum_{n\le X}$ and $\mathbb E_1$ for $LX^{-1}\sum_{p\le X}$, the latter of mass tending to one. For $1\le D\le X$ set

```math
f_{\le D}(n)=\sum_{1\le d\le D}\frac{1_{\{n-d\ {\rm prime}\}}}{d}.
```

For $a=0,1$ and each positive integer m, expansion gives

```math
\mathbb E_a f_{\le D}^m
                \ll_m (H_D/L)^m+1/L.                              \tag{3}
```

Indeed for r distinct positive shifts use (2) with $j=r+a$, adjoining zero if $a=1$. For $r=m$ the weighted mean bound just proved applies. If shifts repeat, at least one weight is $1/d^b$ with $b\ge2$. To see the saving directly, each distinct variable contributes at most $H_D$ by domination by $1/d$; retain $1/d^2$ on one repeated variable. For the latter use the normalized weights proportional to $1/d^2$. Their divisibility probabilities are $O(1/a_0^2)$ for modulus $a_0$, and for a difference with a harmonic variable the larger coordinate is either the harmonic one, giving the previous bound, or the squared-weight one, giving
$\sum_{x\le D} x^{-1}\sum_{k\ge1}(k a_0)^{-2}\ll H_D/a_0^2$
before normalizing. Thus Hölder still applies. The cost is $O_m(H_D^{r-1}/L^r)$, as required. In particular all fixed moments are uniformly bounded for both measures.

### 3. Two exact kernels

Set $\lambda_n=L\,1_{\{1\le n\le X,\ n\ {\rm prime}\}}$ on the integers, $\mu_X=L\pi(X)/X$. Define for every integer $h\ge1$

```math
\begin{split}
   T_h(d)&=(h-|d|)_+/h^2,\qquad
   Z_h(n)=\frac1h\sum_{j=1}^h\lambda_{n+j},\\
   E_h&=\frac1X\sum_{n\in\mathbb Z}Z_h(n)^2
         =\frac{L^2}{X}\sum_{p,q\le X}T_h(q-p),\\
   D_h&=\frac{L^2\pi(X)}{Xh},\qquad
   V_h=E_h-\mu_X^2\frac X{X+h}\ \ge0 .
 \end{split}                                                       \tag{4}
```

In the last line apply Cauchy to the $X+h$ positions $1-h\le n\le X$, which include the support. Thus $D_h$ is the diagonal, whereas $V_h$ subtracts the constant-density contribution. They must not be interchanged.

For $h\ge2$ put

```math
w_h=\frac h{h^2-1},\qquad v_h=w_h(2H_h-3+2/(h+1)).
```

Both are positive and for every integer $d\ge1$,

```math
\sum_{h\ge2}w_h T_h(d)=\frac1{2d},\qquad
             \sum_{h\ge2}v_h T_h(d)=\frac{H_d}{d}.                 \tag{5}
```

Indeed the coefficients are $h^2$ times the centered second differences of the right sides at h. Summation twice recovers each sequence, since its value and h times its first difference tend to zero.

It follows that

```math
\begin{split}
         A_X&=\frac1L\sum_{h\ge2}w_h(E_h-D_h),\\
         B_X&=\frac1{L^2}\sum_{h\ge2}v_h(E_h-D_h)+O(1/L).
 \end{split}                                                       \tag{6}
```

For the first identity, count ordered pairs; the factor two is already in (5). For the second, replace $f$ by the function using only primes through X and sum its square over **all** positive n. The contribution after X is $O(\pi(X))$ before dividing by X: at $X+j$ the truncated function is at most
$\sum_{a=0}^{\pi(X)-1}1/(j+a)$. The sum of the squares of these bounds is $O(\pi(X))$ by splitting at $j=\pi(X)$ and using integrability of $(1+\log(1/t))^2$ on $(0,1)$. The equal-prime terms also cost $O(\pi(X))$. For a pair at distance d the inner sum is exactly

```math
\sum_{j\ge1}1/(j(j+d))=H_d/d .
```

This gives the second identity up to the indicated error.

### 4. The scale profile

Uniformly for $2\le h\le X$ we have $0\le E_h-D_h\ll1$. In fact at a fixed positive separation d the pair count is $\ll X F_2(d)/L^2$ by (2), and $T_h(d)\le1/h$ with $\sum_{d\le h}F_2(d)\ll h$. For $h>X$ use $E_h\le\mu_X^2 X/h$. In particular $V_h\ll1$ uniformly for $L\le h\le X$.

On $0\le t\le1$ put

```math
\mathcal V_X(t)=
            \begin{cases}
               V_{\lfloor X^t\rfloor},&\lfloor X^t\rfloor\ge L,\\
               0,&\text{otherwise}.
            \end{cases}
```

This is nonnegative and absolutely bounded. We obtain the two profiles

```math
\begin{split}
        A_X&=\mu_X^2+\int_0^1 \mathcal V_X(t)\,dt+O(\log L/L),\\
        B_X&=\mu_X^2+\int_0^1 2t\,\mathcal V_X(t)\,dt+O(1/L).
 \end{split}                                                       \tag{7}
```

Here are the errors explicitly. Terms with $h<L$ in (6) cost $O((\log L)/L)$ and $O((\log L)^2/L^2)$ respectively; those above X cost $O(1/L)$ for each. In the remaining range $D_h\ll L/h$, contributing $O(1/L)$ in each after summation, and replacing $X/(X+h)$ by one costs $O(1/L)$. Finally

```math
w_h=\log(1+1/h)+O(h^{-2}),\qquad
       v_h=\log^2(h+1)-\log^2 h+O(1/h).
```

The lengths in t and the integrals of $2t$ over the corresponding steps give (7); the last endpoint and the deleted initial constant portion are within the indicated errors.

Either limit superior in assertions 1–2 now forces both integrals to tend to zero, by boundedness and nonnegativity. In particular these two moments have unconditional lower limits at least one. To avoid any issue about exceptional scales, for $h\le H$ use

```math
E_H\le(1+h/H)^2 E_h.                               \tag{8}
```

Indeed cover each H-window by $\lceil H/h\rceil$ consecutive h-windows, use nonnegativity and then the triangle inequality in the square norm on the integers. Thus for any fixed $0<\theta<1$ the vanishing integrals supply a scale $h=\lfloor X^t\rfloor$ with $\theta/3\le t\le2\theta/3$ and $E_h=1+o(1)$. By (8) and (4), $E_{\lfloor X^\theta\rfloor}\to1$.

For this last scale, $V_h\to0$ is equivalent to (1). Indeed on all but $O(h)$ positions the summand in (1) equals $|Z_h(n)-1|^2$, and the omitted or altered positions cost $O(h L^2/X)=o(1)$ by the trivial bound. Also $\sum_n Z_h(n)=X\mu_X$. This proves the implication to (1). Conversely, (1) implies both integrals vanish by bounded convergence for every fixed $t\in(0,1)$. The same conclusion follows from (1) only on a sequence of fixed exponents tending to zero, by (8). The $j=1$ case of (2) bounds the normalized short count at fixed $\theta$ by $O(1/\theta)$, showing that convergence in probability suffices.

One can equivalently take just the integers $X\le n\le2X$ in (1), with the same $h=\lfloor X^\theta\rfloor$ and every fixed exponent required. From (1) use a shorter exponent on $[1,2X]$, then (8) with that cutoff, or its proof on the whole integers, to pass to h. In the reverse direction cover $[\delta X,X]$ by a fixed finite number of dyadic pieces for any fixed $\delta>0$. To pass from a shorter scale to h on each piece, partition the h-window into shorter windows plus a remainder, taking the short exponent $\theta/2$ at that piece's scale. The square norm of the averaged errors is bounded by the average of their square norms; shifts of the starting point by at most h cost $O(h L^2/X)=o(1)$ in normalized mean square at the ends, and the remainder costs $o(1)$ even pointwise. The two logarithmic normalizations have ratio tending to one. The part below $\delta X$ costs $O_\theta(\delta)$ by (2), so one may let $\delta$ decrease to zero.

### 5. Sampling at primes

The first moment over the integers tends to one: expanding it gives $X^{-1}\sum_{p<X}H_{X-p}$, and primes through $X-X/L^2$ have $H_{X-p}=L+O(\log L)$; the remainder is negligible. Consequently assertion 1 is equivalent to
$\mathbb E_0|f-1|^2\to0$. The transfer to the much thinner prime sample needs care with the short distances.

Fix $0<\eta<1/2$. Take $D=\lfloor X^\eta\rfloor$, $J=\lfloor\sqrt D\rfloor$ and $T=f-f_{\le D}$. For two integers in an interval of length $2J$,

```math
|T(n)-T(n')|\ll J/D.                         \tag{9}
```

For common terms sum the change of reciprocal weights, bounded in total by $2J\sum_{d>D}d^{-2}$; at most $2J$ terms enter or leave at the cutoff. Partition $[1,X]$ into blocks of lengths between J and $2J$. Each contains $O(J/(\eta L))$ primes by (2), with an absolute implied constant for X sufficiently large depending on $\eta$. Compare $|T(p)-1|^2$ with twice its integer average in the block plus $O((J/D)^2)$, by (9). Thus

```math
\begin{split}
       \mathbb E_1 |T-1|^2
          &\ll \eta^{-1}\mathbb E_0 |T-1|^2+O((J/D)^2),\\
       \mathbb E_1 |f-1|^2
          &\ll \eta^{-1}\mathbb E_0 |f-1|^2+\eta+o_\eta(1),
 \end{split}                                                       \tag{10}
```

where (3) with $m=2$ was used for both measures. The constants multiplying $\eta^{-1}$ and $\eta$ are absolute. First take $X\to\infty$, then $\eta\downarrow0$. This proves assertion 3 from 1. Conversely $A_X^2\le \mu_X C_X$, so the upper limit assumption in 3 suffices by (7). The higher moments in 5 follow by interpolation with (3) at $D=X$; the converse is immediate.

Finally if $\liminf f(n)\ge1$, the integer mean of $(1-f)_+$ tends to zero. The mean of $f-1$ tends to zero, so the integer mean of $|f-1|$ does too. By (3) and interpolation this implies assertion 1. This proves the theorem. $\square$

### 6. Locating the short-interval input

The public [MathOverflow answer 508499][MO] reduces the integer second moment to

```math
\sum_{p<q\le X}\frac{\log(q-p)}{q-p}\sim X/2.              \tag{11}
```

Its proof of Lemma 3 makes as its **first** asymptotic substitution the replacement of the inner prime-counting measure by $dt/\log t$, in the sum of translated integrals. This is distinct from simplifying the two slowly varying logarithms later on. We refer to [revision 3 of that answer][Rev], the version consulted; we have not verified a separate justification of this substitution. Our observation concerns the required estimate, not the truth or falsity of (11).

With the endpoints taken through integer X and empty intervals interpreted as zero, the proposed smooth expression is

```math
\sum_{p\le X-2}\int_2^{X-p}\frac{\log u}{u\log(p+u)}\,du
                     \sim X/2 .                                  \tag{12}
```

Indeed for $X/L^2\le p\le X-X/L^2$ each integral is $(1+o(1))L/2$ uniformly, and elsewhere it is at most L. The PNT and the lengths of the discarded intervals suffice. By §3, replacing $\log(q-p)$ by $H_{q-p}$ in (11) costs $O(X/L)$, since $A_X\ll1$ by (7). Thus **the substitution (11) to (12) for primes is equivalent to (1) at every fixed exponent**, not merely a step needed to remove the two variable logarithms. The reduction to (11) itself also follows directly from the exact calculation after (6).

Here is a check on what can be inferred from ordinary counting asymptotics alone. There is a set $\mathcal A$ of integers with

```math
\mathcal A(x)=\int_2^x\frac{dt}{\log t}+O(x^{1/3})
```

for which (12) holds with the outer prime replaced by elements of the set, yet (11) fails with both primes so replaced.

On every sufficiently large dyadic block $[Y,2Y)$ split into consecutive pairs of intervals of length $m=\lfloor Y^{1/3}\rfloor$, with one leftover piece shorter than $2m$. In each full pair $[a,b)$ put

```math
\left\lfloor\int_2^b\frac{dt}{\log t}\right\rfloor
          -\left\lfloor\int_2^a\frac{dt}{\log t}\right\rfloor
```

elements evenly spaced in the **first** half and none in the second. For example round the midpoints of equal subdivisions to the nearest integers. Leave the leftover piece empty. The rounding counts telescope and the omitted lengths sum to $O(x^{1/3})$, proving the stated bound. The proof of (12) is unchanged.

Along dyadic X and for $X^{1/10}\le h\le X^{1/5}$, a proportion at least $1/5$ of the X possible starting positions yield empty windows solely from the second halves in $[X/2,X)$. Thus $V_h\gg1$ by (4) (the constant against which the variance is taken tends to one). The exact kernels (5)–(6) still apply, since only the total count was used for their errors. Retain just $L\le h\le X$ in the nonnegative sum for $B_X$. Its constant-density term is $1+o(1)$, and the diagonal subtraction on this range is $o(1)$, as in §4. The extra contribution on the above polynomial range is bounded below by an absolute positive constant. Therefore this set's integer second moment has limit superior greater than one.

For this set the cost of simplifying $H_d$ to $\log d$ is still $o(X)$. Indeed in $[\sqrt X,X]$ its successive elements have spacing $\gg L$ by the midpoint construction, including across pairs and dyadic boundaries. For each such first element, the sum of reciprocal distances to later elements is $O(1)$. For first elements below $\sqrt X$ one can use the trivial $O(L)$. This proves the failure of (11) for $\mathcal A$. It is a counterexample **only to deducing the substitution from a global counting estimate**, not a counterexample for primes.

[Er]: https://www.renyi.hu/~p_erdos/1977-27.pdf#page=20
[FC]: https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/950.lean
[MO]: https://mathoverflow.net/questions/508491/proof-for-the-de-bruijn-erd%C5%91s-tur%C3%A1n-second-moment-asymptotic-for-fn/508499#508499
[Rev]: https://mathoverflow.net/posts/508499/revisions
