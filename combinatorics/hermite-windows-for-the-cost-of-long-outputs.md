# Hermite windows for the cost of long outputs

*内部研究稿。只区分真电路与二点约束，不作优先性主张。未经外部评审或形式化。*

随机取一张表，$`n`$ 行是不同的键，$`b`$ 列是各个输出位，任取 $`k`$ 行要精确均匀。把一整列当作真值表，它可以由一根线给出，甚至被别的输出复用。我们的二点问题是：只看两列之间的平均距离分布和已知的低阶傅里叶系数，至少能逼出多少种不同的列？

本文算出 $`k=n/2+O(\sqrt n)`$ 时这一线性规划的逐窗首项。临界点是 Hermite 多项式的最右根。远离根时，答案是一列严格下降的有限矩阵阈值；靠近根时，同一局部公式匹配相邻的两种次数；离根只差有界多个格点时，还要把两种奇偶性拆开。最后这一步不能只保留有界距离的不等式，几乎翻动全部坐标的测试会使常数严格改变。

对真电路，一个推论是：只要 $`k\ge n/2-O(\sqrt n)`$，在远宽于 $`2^{n/2}`$ 而比 $`2^n`$ 小超多项式倍的整个范围，每一位平均恰需一门，误差趋于零。我们还在更宽的输出上得到正确量级。反方向构造的数表只证明二点方法本身的极限，**不**当作随机电路。

## 1. Three scales and the circuit consequence

Use binary logarithms. There are $`m`$ input bits, $`n=2^m`$ possible keys, $`N=2^n`$ possible truth columns and $`b\ge1`$ output bits. On every $`2\le k\le n`$ distinct keys the sampled outputs must be independent uniform strings. Write $`{\cal S}(m,b,k)`$ for the least possible maximum gate count of a member of the support of such a law. Boolean gates have fan-in at most two; wires, fan-out and constants are free. No sampling cost or linearity is imposed.

We study the relaxation in [T, *Three bit flips at half the order of independence*, (5)](three-bit-flips-at-half-the-order-of-independence.md). Define

```math
x_j=(n-2j)/\sqrt n,\quad a_n=x_k,\quad A=N/b,\qquad
 P_d(j)=\binom nd^{-1}[z^d](1-z)^j(1+z)^{n-j}.
```

Let $`R`$ be the maximum of $`\sum_j w_j`$ subject to

```math
\begin{split}
 &w_0=1,\qquad 0\le w_j\le\binom nj,\qquad
               w_j=\binom nj/b\quad(1\le j\le k),\\
 &\sum_{j=0}^n P_d(j)w_j\ge0\qquad(0\le d\le n).                       \tag{1}
\end{split}
```

In particular $`R\ge A+1-1/b`$: take $`(1-1/b)\delta_0+A\,{\rm Bin}(n,1/2)`$. The finite-width prescription matters, including the small mass per mask in the first line.

Indeed, given a sampled map let $`\mu`$ be its empirical measure on truth columns and set $`w_j=\sum_{|u|=j}E|\widehat\mu(u)|^2`$, with $`\widehat\mu(u)=\sum_v\mu(v)(-1)^{u\cdot v}`$. At each prescribed nonzero mask the b signs are independent fair signs. The last line of (1) follows by Parseval from the nonnegative overlap with a translate by a random mask of weight d. The average collision probability is at most $`R/N`$; at least one sample therefore has at least $`N/R`$ different columns. Thus

```math
{\cal S}(m,b,k)\ \ge\ N/R-m-2.                                      \tag{2}
```

There is no converse asserted for (1).

Let $`\gamma`$ denote standard normal law, $`\phi`$ its density,
$`H_i`$ the monic probabilists' Hermite polynomials, and $`\rho_i`$ the largest zero of $`H_i`$ for $`i\ge1`$; put $`\rho_0=-\infty`$. Thus $`\rho_1=0,\rho_2=1,\rho_3=\sqrt3`$. In limits below $`n\to\infty`$, and $`a_n\to a`$ finite, unless otherwise specified. Define s by

```math
\rho_s\le a<\rho_{s+1}.
```

For $`r\ge s,\ \lambda,\theta\ge0`$ write $`Z_r(a,\lambda,\theta)`$ for the largest $`z\ge\lambda`$ such that on the space of real polynomials of degree at most r,

```math
B_z(p,p):= z\!\int(a-x)p^2\,d\gamma+
      \lambda\!\int(x-a)_+p^2\,d\gamma+
                  \theta([x^r]p)^2\ \ge0.                             \tag{3}
```

We also use $`B_z`$ for the polarized form.

**Theorem 1 (bulk).** The following limits hold.

1. If $`A/n^{s+1/2}\to\lambda<\infty`$, then

```math
R/n^{s+1/2}\longrightarrow Z_s(a,\lambda,1).
                                                                         \tag{4}
```

For $`\lambda=0`$ this number is $`-H_s(a)/(s!\,H_{s+1}(a))`$, zero just at a finite left endpoint. That case is resolved to relative precision in Theorems 2 and 3.
2. If $`r\ge s`$ is fixed, $`n^{r-1/2}=o(A)`$, $`A=o(n^{r+3/2})`$ and $`n^{r+1/2}/A\to\theta<\infty`$, then

```math
R/A\longrightarrow Z_r(a,1,\theta).        \tag{5}
```

In particular throughout $`n^{r+1/2}=o(A),\ A=o(n^{r+3/2})`$, the limit is the same number $`Z_r(a,1,0)>1`$. These numbers decrease strictly to one with r.
3. If $`\log_n A\to\infty`$, then $`R\sim A`$, uniformly for bounded $`a_n`$.

For example if $`0<a<1,\ A=o(n^{3/2})`$, then $`R\sim n^{3/2}a/(1-a^2)`$. Increasing a through one changes the generic exponent from $`3/2`$ to $`5/2`$. The jumps in (5) are in a different variable: they occur as the width is changed at a fixed limiting a.

**Theorem 2 (approaching a root).** Suppose $`a=\rho_s,\ s\ge1,\ A=o(V)`$, where

```math
V=n^{s+1/2},\quad U=V/n,\quad g=H_s/(x-a),\quad
 f=(x-a)g^2,\quad C=\int_a^\infty f\,d\gamma>0.
```

Put

```math
\delta=a_n-a,\quad h=\frac{\delta+\sqrt{\delta^2+4(U+AC)/V}}2,
                       \qquad v=h-\delta.
```

If $`\sqrt n(h+v)\to\infty`$, then

```math
R\sim Vh/s!.                            \tag{6}
```

Equivalently this covers $`\sqrt n|\delta|+\sqrt{A/U}\to\infty`$.

**Theorem 3 (bounded lattice offsets).** Keep the root notation. Suppose $`A/U\to\alpha\ge0`$ finite. For $`i=e,o`$ let $`j_i`$ be the first even, respectively odd, integer strictly greater than k. Suppose

```math
\sqrt n(x_{j_i}-a)\longrightarrow t_i\in\mathbb R.
```

Write $`{\cal K}=\{(u_e,u_o):u_e\ge|u_o|\}`$, $`{\bf e}=(1,0)`$, $`{\bf 1}=(1,1)`$; products of pairs are componentwise. Then

```math
\frac{s!\,R}{n^s}\longrightarrow
      \max (X_e+X_o),                                                  \tag{7}
```

where the maximum runs over nonnegative pairs $`X,L,Z,P`$ satisfying

```math
\begin{gathered}
 X_e\ge X_o,\quad L_i\ge Z_i\ge P_i,\quad Z_i^2\le L_i P_i,\qquad P_e+P_o\le1,\\
 {\bf e}+\tfrac12\alpha C{\bf 1}+t X-L\in{\cal K},
                       \qquad {\bf e}-X+Z\in{\cal K}.                 \tag{8}
 \end{gathered}
```

It is finite and positive. Thus in both Theorems 2 and 3, and also for sequences oscillating between the two ranges, $`R\asymp_s Vh`$. These results describe arbitrary sequences with bounded $`a_n`$ by subsequence extraction.

**Corollary 4 (circuits).** Put

```math
F(b)=m+b+\frac{k(b+\log(n/k))}{\log(2+m+b+k)} .
```

For every fixed integer $`r\ge0`$ and $`\epsilon>0`$,

```math
{\cal S}(m,b,k)\asymp_{r,\epsilon} F(b)
 \quad\left(a_n\le\rho_{r+1}-\epsilon,\quad b\le N/n^{r+1/2}\right).
                                                                         \tag{9}
```

If $`a_n`$ is bounded above, $`2^{n/2}=o(b)`$ and $`\log_n (N/b)\to\infty`$, then

```math
{\cal S}(m,b,k)\sim b.                   \tag{10}
```

In particular the small absolute constant in [T, (1)] may be replaced by any fixed number below $`1/2`$, changing the implied constants. For $`\rho_r<a<\rho_{r+1}`$ the exponent of n in (9) cannot be reduced by using (2) alone: $`R/A\to\infty`$ if $`A=o(n^{r+1/2})`$.

We use [S, *The cost of short outputs at the last orders of independence*, Theorem 1](the-cost-of-short-outputs-at-the-last-orders-of-independence.md) only for (9). It gives the upper bound without a width restriction and the lower bound through $`b=\sum_{j\le\lfloor k/2\rfloor}\binom nj`$, covering $`b\le 2^{n/2}`$ for large n here by Stirling at $`\lfloor n/5\rfloor`$. Since $`R`$ is nonincreasing in k, we may use the smallest allowed k for its upper bounds. Theorem 1 gives $`R=O_{r,\epsilon}(A)`$ in (9) by subsequences. For larger b in that range $`F(b)\asymp b`$, so (2) suffices; bounded n are harmless since the zero-gate law cannot realize a reversed pair of bits at the all-zero and all-one keys. Part 3 gives the lower bound in (10). Compute all singleton indicators in $`O(mn)`$ gates, then all sums separately on two equal halves by doubling the lists, and join the two halves of each requested truth column in one gate. This works for every map and costs at most $`b+O(2^{n/2}+mn)`$, proving (10).

**Relation to coding theory.** The endpoint times a square and the associated quadrature belong to the classical linear-programming method; see e.g. [Boyvalenkov et al., (9)–(10)](https://arxiv.org/pdf/1804.07462#page=7). Here the prescribed spectrum produces a Gaussian density with a jump, a variable mass, and a last-diagonal correction in the compressed multiplication operator. We will prove the sign conditions and the finite-cube realization of the relaxed witnesses, rather than assuming that quadrature alone solves (1). For orthogonal arrays compare [Bierbrauer, Gopalakrishnan and Stinson](https://doi.org/10.1137/S0895480194270950); neither the quadratures nor (8) assert the existence of an array.

## 2. Transferring moment tests to the cube

Regard $`K_d^{[n]}(x_j)=n^{d/2}P_d(j)`$ as polynomials in x, and omit the superscript when clear. Averaging products of d distinct signs from a population of n signs of sum $`\sqrt n x`$ gives

```math
K_0=1,\quad K_1=x,\quad (1-d/n)K_{d+1}=xK_d-dK_{d-1}.
```

For each fixed d this gives $`K_d=H_d+O_d(1/n)`$ coefficientwise. With $`J\sim{\rm Bin}(n,1/2)`$, averaging two sign products gives $`E P_d(J)P_i(J)={\bf1}_{d=i}/\binom nd`$. In particular the constant coefficient in the K basis is binomial expectation. The laws of $`x_J`$ tend to $`\gamma`$ with all moments, by the central limit theorem and the moment generating function bound $`\cosh(t/\sqrt n)^n\le e^{t^2/2}`$. The same integrals restricted to either parity tend to **half** the Gaussian integrals; condition first on the initial $`n-1`$ fair bits and use the last one for parity, changing x by $`O(1/\sqrt n)`$. Polynomial tests cut at any convergent threshold are allowed since $`\gamma`$ has no atom there.

Here are two uniform estimates for unused distances. For any fixed positive integer L, when $`|x_j|\le c\sqrt n`$ for an absolute sufficiently small c,

```math
\max_{L\le d\le n-L}|P_d(j)|
          \le C_L ((1+|x_j|)/\sqrt n)^L .                            \tag{11}
```

Indeed it suffices to take $`d\le n/2`$ by $`P_{n-d}(j)=(-1)^jP_d(j)`$. For $`d\le n/1000`$, apply the recurrence up to d with the common bound $`[2(|x_j|+\sqrt d)/\sqrt n]^i`$ at step i: the two recurrence terms divided by the next bound sum to at most $`3/4`$ before division by $`1-i/n`$. Retain L factors and use geometric decay to absorb $`d^{L/2}`$. In the remaining range, more generally for $`j/n`$ bounded away from zero and one,

```math
|P_d(j)|\le C e^{-c' d}\qquad(1\le d\le n/2).         \tag{12}
```

Take d uniformly sampled disjoint pairs of positions and then choose independently a member of each pair. The conditional mean vanishes if any pair has opposite signs. For the first $`\min(d,\lfloor c''n\rfloor)`$ pairs, with $`c''>0`$ sufficiently small, both signs still have positive density, proving the bound. In particular if $`x_j/\sqrt n\to-y,\ 0<y<1`$, the limsup of the maximum of $`|P_d(j)|`$ over $`L\le d\le n/2`$ is at most $`y^L`$, by first taking a finite range and using the recurrence there.

Except in the lattice calculation we use $`l=n-L`$ coordinates and extend an index j by adding an independent $`{\rm Bin}(L,1/2)`$. The linear map on mass vectors is denoted by Ext. The resulting d-flip mean is the old one multiplied by $`\binom ld/\binom nd`$, interpreted as zero for $`d>l`$. This follows by conditioning on whether the d positions touch the last L. In scaled $`K_d`$ units, the multiplier also includes $`(n/l)^{d/2}`$, giving $`1+O_L(1/n)`$ at fixed d. For $`d>l-L`$ the unscaled ratio is $`O_L(n^{-L})`$. Thus (11) in l coordinates, followed by extension, pays all $`d\ge L`$. The same assertion with bound $`O_L(n^{-L/2})`$ holds for the unnormalized restriction of $`{\rm Bin}(l,1/2)`$ to any event, by Cauchy–Schwarz and orthogonality in the middle range. Our starting vector is

```math
(1-1/b)\delta_0+
        A\,{\rm Ext}\left({\rm Bin}(l,1/2)|_{[0,k]}\right).          \tag{13}
```

It has exactly the prescribed entries through k. All additions to it below are extensions of masses on $`j>k`$. Whenever (13) is used, $`A`$ and all added masses are polynomially bounded in n and the added indices stay a positive fraction away from the ends. Hence the individual caps in (1) hold for large n, since (13) is bounded by the iid witness entrywise.

## 3. The matrix threshold yields a positive test

We prove a polynomial fact needed for both bounds in Theorem 1. Recall that the Hermites have squared norms $`i!`$ and satisfy $`H_i'=iH_{i-1}`$, as follows from their generating function $`e^{tx-t^2/2}`$. Multiplication by x compressed to degrees at most r in the normalized Hermite basis is tridiagonal with zero diagonal and positive successive entries $`\sqrt i`$; the characteristic polynomial is $`H_{r+1}`$. Its largest eigenvalue strictly increases by interlacing and the nonzero off-diagonals, and tends to infinity. These facts justify the root indexing and finiteness of (3).

Consider first either $`\lambda>0,\ r\ge s,\ \theta\ge0`$, or $`\lambda=0,\ r=s,\ \theta>0,\ a>\rho_s`$. At $`z=Z_r(a,\lambda,\theta)`$ we have $`z>\lambda`$ and the form is singular. Indeed for $`\lambda>0`$ it is positive definite already at $`\lambda`$. In the second case the leading block in degrees below r is positive definite after division by z; the last diagonal then has the extra term $`\theta/z`$, so small positive z work. An empty leading block is allowed.

Set

```math
d\nu=(z-\lambda{\bf1}_{[a,\infty)})d\gamma .
```

The leading block is still positive definite at the threshold: a vector p of degree below r in its kernel would be in the whole kernel by positivity, and testing against $`(a-x)p`$ would force $`\int(a-x)^2p^2\,d\nu=0`$. Let g denote the monic kernel vector of degree r and put $`l_0=(x-a)g`$. Then

```math
\int l_0 p\,d\nu=\theta[x^r]p\qquad(\deg p\le r).
                                                                         \tag{14}
```

In the orthonormal polynomial basis for $`\nu`$, compress multiplication by x through degree r and reduce the last diagonal by $`\theta/\|p_r\|_\nu^2`$, where $`p_i`$ are the **monic** orthogonal polynomials. Call this self-adjoint matrix J. By (3) its top eigenvalue is a, with eigenvector g. Again it is tridiagonal with positive off-diagonals. The monic characteristic polynomials of its proper leading blocks are $`p_i,\ i\le r`$ by the three-term recurrence. All their roots are strictly below a. In particular $`p_i(a)>0`$.

The spectral measure $`\mu`$ of J at the polynomial 1, **not** normalized to unit mass, is positive on $`r+1`$ distinct nodes at or below a. It agrees with $`\nu`$ on all moments through $`2r`$ and has moment $`2r+1`$ smaller by $`\theta`$. Indeed $`J^i1=x^i`$ for $`i\le r`$, so inner products of such vectors suffice, followed by $`\langle Jx^r,x^r\rangle`$ in the last case. When $`\lambda=0`$, the characteristic polynomial is $`H_{r+1}+\theta H_r/(z r!)`$; this gives the stated formula in (4). At $`r=s\ge1,\ a=\rho_s,\lambda=0`$, no $`z>0`$ is feasible by the unreduced coupling of the leading block's null vector to the last coordinate, so that the same formula gives zero.

**Lemma 5.** In the nondegenerate cases above, the polynomial

```math
Q=(x-a)g^2
```

has strictly positive coefficients in the Hermite basis, in every degree $`0,\ldots,2r+1`$.

**Proof.** For $`r=0`$, $`a<0`$ and the assertion is direct. Otherwise (14) implies $`\int g p\,d\nu=p(a)\int g\,d\nu`$ for $`\deg p\le r`$. At $`p=p_r`$ the left side is $`\|p_r\|_\nu^2>0`$. Consequently every coefficient of g in $`p_0,\ldots,p_r`$ is positive.

For $`j<i\le r`$, integration by parts on the two sides of the jump gives

```math
\int p_i' p_j\,d\nu
       ={\bf1}_{j=i-1}\|p_i\|_\nu^2+
                       \lambda\phi(a)p_i(a)p_j(a).
```

Also $`\int p_i\,d\gamma=(\lambda/z)\int_a^\infty p_i\,d\gamma\ge0`$ for $`i\ge1`$, since their roots are below a. By iterating the derivative formula all Gaussian averages of derivatives of each $`p_i`$ are nonnegative. They are the Hermite coefficients times the corresponding factorials. Hence g has strictly positive Hermite coefficients in every degree.

Likewise $`l_0(a)=0`$ and (14) give

```math
l_0'=(r+1)p_r+\theta\,p_{r-1}/\|p_{r-1}\|_\nu^2.
```

Indeed against $`p_j,\ j<r`$, integrate by parts and use (14) on $`xp_j-p'_j`$. Also $`\int l_0\,d\gamma=(\lambda/z)\int_a^\infty l_0\,d\gamma\ge0`$ by the expansion of g above. Hence all Hermite coefficients of $`l_0`$ are nonnegative and the two highest are positive. For the penultimate one, either $`\theta>0`$, or $`\lambda>0`$ and $`\int p_r H_{r-1}\,d\gamma>0`$: in the latter case $`p_r`$ has all strictly positive Hermite coefficients by the derivative formula and its positive Gaussian mean.

The Hermite product formula obtained by multiplying generating functions has only positive linearization coefficients in degrees $`i+j-2l,\ 0\le l\le\min(i,j)`$, with all other coefficients zero. In $`l_0g`$, products $`H_r H_i`$ for $`0\le i\le r`$ alone supply every degree through $`2r`$; the top degree is monic. $`\square`$

For later comparison, $`Z_r(a,1,0)`$ is strictly decreasing in $`r\ge s`$: the singular form at its threshold cannot remain positive semidefinite one degree higher, by the very same test against $`(a-x)g`$. It tends to one. For each $`z>1`$, the measure $`(z-{\bf1}_{[a,\infty)})\gamma`$ integrated against $`(a-x)e^{tx}`$ gives a negative result at sufficiently large fixed t, by normal translation. Approximate $`e^{tx/2}`$ by its Taylor polynomials, dominated by $`e^{t|x|/2}`$, to disprove feasibility of z at a fixed large r.

## 4. Proof of Theorem 1

Use scale D equal to $`n^{s+1/2}`$ in (4) and A in (5), with $`r=s`$ in (4). In both cases

```math
A/D\to\lambda,\quad n^{r+1/2}/D\to\theta,\qquad
 n^{r-1/2}=o(D),\qquad D=o(n^{r+3/2}).
```

Here $`\theta=1`$ in (4), $`\lambda=1`$ in (5).

**Upper bound.** In the nondegenerate cases of §3 use $`Q_n=(x-a_n)g^2`$. By Lemma 5 its K coefficients are positive for large n. Its sign on $`j>k`$ is nonpositive. The flip inequalities and the prescribed spectrum therefore imply

```math
R\,E_{\rm bin}Q_n
 \le\sum_j Q_n(x_j)w_j
 \le (1-1/b)Q_n(\sqrt n)+A E_{\rm bin}\big[{\bf1}_{j\le k}Q_n\big].
                                                                         \tag{15}
```

Divide by D. The limsup on the right is at most
$`\theta+\lambda\int_a^\infty Q\,d\gamma=z\int Q\,d\gamma`$, by (14), proving the bound. For the degenerate case one may first increase a slightly, decreasing k, and let it decrease to $`\rho_s`$ in the formula of (4). Also the upper argument needs **no** condition $`D=o(n^{r+3/2})`$. Applying it with $`D=A,\theta=0`$ and then sending r to infinity proves part 3 by the iid witness. Compactness gives the stated uniformity.

**Lower bound.** We detail the passage from the quadrature to simultaneous feasibility, since matching a list of moments at a limit need not preserve even their weak inequalities after rounding. For any fixed tolerance we can take a positive finite atomic measure $`\mu_*`$ supported strictly below a, with

```math
\sigma=\mu_*+\lambda\gamma|_{[a,\infty)},\qquad
 \int H_d\,d\sigma>-\theta{\bf1}_{d=2r+1}
                  \quad(1\le d\le2r+2),                              \tag{16}
```

and total mass of $`\sigma`$ arbitrarily close to z. Here is the construction.

Start with the spectral measure of §3 in place of $`\mu_*`$; then through degree $`2r+1`$ the inequalities are equalities. If $`\lambda>0`$, mix in a small proportion of the measure $`\lambda\gamma|_{(-\infty,a)}`$ in place of that spectral measure. This preserves weak feasibility through $`2r+1`$. On $`2r+2`$ small disjoint intervals strictly below a, the density just introduced allows small signed changes of the mass and all the moments through $`2r+1`$ in arbitrary directions: use normalized restrictions of the density on those intervals and invert the matrix, nonsingular for small intervals by Vandermonde. Obtain strict inequalities through $`2r+1`$.

If $`\lambda=0`$ then $`r=s,\ a>\rho_s,\theta>0`$, the zero-threshold case needing no construction. Use the ordinary Hermite Jacobi matrix through degree s with its last diagonal made sufficiently negative. All eigenvalues are strictly below a by the Schur complement or, for $`s=0`$, directly. Its spectral law at 1 matches $`\gamma`$ through $`2s`$ on $`s+1`$ distinct nodes. For $`s\ge1`$ the origin is interior to the convex hull of the vectors $`(H_1(x),\ldots,H_{2s}(x))`$ for x in a compact interval strictly below a containing those nodes in its interior. Otherwise a nonzero supporting polynomial of degree at most $`2s`$ would be nonnegative on that interval and vanish at the $`s+1`$ nodes, requiring at least $`2s+2`$ zeros counted with multiplicity. Thus we can obtain strictly positive first $`2s`$ Hermite moments, a vacuous demand at $`s=0`$. Scale this law down to have last odd moment strictly greater than $`-\theta`$, and mix a small proportion of it into the original spectral measure.

In either construction move support at a slightly inwards, and truncate and discretize if necessary, keeping the strict inequalities. Finally add an atom at $`-M`$ of mass $`c M^{-2r-2}`$ with c a sufficiently large fixed constant and M then sufficiently large. This ensures the positive last even moment in (16) without losing the other strict inequalities.

Now use (13) with $`L=2r+3`$. Add $`D\,{\rm Ext}(\mu_*)`$, rounding each node to the nearest l-coordinate scaled index $`(l-2j)/\sqrt l`$; these satisfy $`j>k`$ eventually. Scaled $`K_d`$ sums divided by D tend for $`1\le d\le2r+2`$ to the moments in (16), with the extra $`\theta`$ at $`2r+1`$ and a nonnegative, possibly unbounded, spike at $`2r+2`$. This follows from §2 and $`1/b\to0`$. For $`d\ge L`$ the possible loss in unscaled units is $`O((D+A)n^{-L/2})=o(1)`$, covered by the spike. This proves the lower bounds.

**Uniqueness at the macroscopic scale.** In these nondegenerate cases a sequence attaining the limit z has a unique limiting free spectrum after division by D. Indeed equality asymptotically in (15) implies, by the strict coefficients, convergence of all the scaled flip sums through $`2r+1`$, except the constant, to zero after division by D. On the free side the integral of $`(a_n-x)g^2`$ tends to zero, controlling the tails through order $`2r+1`$ and forcing support in the zeros of $`(x-a)g`$. These are precisely the $`r+1`$ quadrature nodes: (14) and the last moment correction give zero integral of $`(x-a)g p`$ against the quadrature for every p of degree at most r. The weights are determined by Vandermonde. The forced mass through k tends, after removing the spike, to the truncated Gaussian in (16).

## 5. At a root but off the lattice scale

We now prove Theorem 2. The notation g returns to $`H_s/(x-a)`$. It has strictly positive Hermite coefficients in degrees $`0,\ldots,s-1`$. Indeed for p of degree below s,
$`\int gp\,d\gamma=p(a)\int g\,d\gamma`$, and $`H_i(a)>0`$ for $`i<s`$. Testing at $`H_{s-1}`$ gives $`\int g\,d\gamma=(s-1)!/H_{s-1}(a)`$. Taking $`p=g`$ and using $`g(a)=H_s'(a)`$ gives

```math
E_\gamma g^2=s!,\qquad E_\gamma f=0,\qquad E_\gamma xf=s!.
```

The last identity uses $`xg=H_s+ag`$. Writing $`f=\sum_{d=1}^{2s-1} f_d H_d`$, all $`f_d>0`$ by the Hermite product formula on $`H_s g`$. Recall

```math
hv=(U+AC)/V,\qquad h-v=\delta,\qquad h+v=o(1).
```

**A moving test.** Put $`M=1/h`$, and take

```math
Q_n=(x-a_n)(x+M)^2 g^2 .
```

The nonconstant K coefficients are positive for large n: in degrees through $`2s-1`$ divide by $`M^2`$ to get limits $`f_d`$; the last two are asymptotic to $`2M`$ and 1. The constant coefficient is

```math
s!(2M-\delta M^2)+O_s(1+|\delta|M+M^2/n)
                \sim s!(h+v)/h^2.
```

Here $`h+v\ge2/\sqrt n`$. The right side in (15) is at most

```math
V(1+M/\sqrt n)^2(1+o(1))+ A M^2(C+o(1)).
```

Under the hypothesis of (6), the cross term $`2VM/\sqrt n`$ is negligible compared with $`V(h+v)/h`$; the other terms sum to $`(1+o(1))V(h+v)/h`$. This proves the upper bound. Without that hypothesis we still have $`R=O_s(Vh)`$.

**Supplying the even moment.** Fix $`0<\epsilon<1/4`$. We seek bulk mass H at s near-Gaussian nodes and place one further mass G far out on the negative side. Take, redefining M,

```math
H=(1-\epsilon)Vh/s!,\qquad M=\frac{1+\epsilon/4}{h+\epsilon^2 v},
 \qquad G=(1+\epsilon/8)s!H/M^{2s}.                                 \tag{17}
```

Thus $`M\to\infty,\ M=o(\sqrt n)`$ and $`A+U=O_s(Hv)`$. Use (13) with $`L=2s+2`$, adding mass G at the extension of the l-coordinate index nearest to $`-M`$ in scaled units. Denote by $`C_d`$ the total $`K_d`$ sum of these known masses, including (13). For $`1\le d\le2s-1`$, we have

```math
\begin{split}
 C_d&=O_{s,\epsilon}(H(h+v)),\\
 \sum f_d C_d&=U+AC-(1+\epsilon/8)s!H/M+o_{s,\epsilon}(H(h+v)).
                                                                    \tag{18}
 \end{split}
```

Indeed the spike contributes asymptotically U to the combination since f is monic, the cut binomial gives $`A(C+o(1))`$, and the last atom gives $`-(1+o(1))G M^{2s-1}`$ by the fixed-degree recurrence and the extension factor.

We recall a local moment calculation also used below. The s-node Gaussian quadrature (the unmodified compression through $`s-1`$) has positive weights at the distinct zeros of $`H_s`$, including a. Its first $`2s-1`$ Hermite moments are zero. Nearby vectors $`m_d`$ of these moments, with total mass fixed at one, are attained smoothly by varying the nodes and weights. Indeed if a polynomial through degree $`2s-1`$ annihilates all the first variations with the mass coordinate included, it vanishes with its derivative at s distinct nodes, hence is zero. The inverse function theorem applies. For the rightmost node the displacement is

```math
\Delta=\frac1{s!}\sum f_d m_d+O_s(\|m\|^2).         \tag{19}
```

Only that node contributes to the first variation of the integral of f; its weight times $`f'(a)=g(a)^2`$ is $`s!`$, by exactness on $`g^2`$.

Prescribe

```math
m_d=-C_d/H+\eta(h+v)
```

with $`\eta>0`$ sufficiently small depending on $`s,\epsilon`$. By (18)–(19),

```math
\Delta=-\frac{v}{1-\epsilon}+\frac{1+\epsilon/8}{M}
                       +O_s(\eta(h+v))+o_{s,\epsilon}(h+v)
             \le\delta-c_\epsilon(h+v).
```

This leaves much more than a lattice step below $`a_n`$. Round each node in l coordinates by splitting between adjacent points to preserve its mean, then extend, assigning total mass H. All indices before extension are strictly above k. The errors in the first $`2s-1`$ moments per unit mass are $`O_s(1/n)`$ on the bounded bulk, including the change of polynomial and the extension. Hence all those tests pass.

At $`2s`$ the bulk $`K_{2s}`$ sum is $`(-s!+o(1))H`$, since the Gaussian quadrature misses $`H_s^2`$ by $`s!`$. The last atom contributes $`(1+\epsilon/8+o(1))s!H`$; the cut-binomial error is $`O(A)=o(H)`$. At $`2s+1`$ the unscaled bulk and binomial terms are $`o(1)`$ and the last atom costs at most

```math
(1+\epsilon/8+o(1))s! H M/V <1-\epsilon/2
```

for large n. All higher unscaled costs excluding the spike are

```math
O_s\big((H+A)n^{-s-1}+G(M/\sqrt n)^{2s+2}\big)=o(1)
```

by (11) and extension. The spike pays both ranges, so (17) and then $`\epsilon\downarrow0`$ prove (6).

## 6. The parity cone at bounded offsets

In Theorem 3, the upper estimate in §5 gives $`R=O_s(n^s)`$ on each bounded window of the parameters, with the constant also depending on the window. Here we do **not** extend. Because $`P_{n-d}(j)=(-1)^jP_d(j)`$, constraints d and $`n-d`$ together say that the pair of even and odd d-flip sums, in that order, belongs to $`{\cal K}`$. This is **not** separate nonnegativity on both parities. The odd sum may be negative.

For each parity i define the free measure

```math
\xi_i=\frac1{n^s}\sum_{\substack{j>k\\j\ {\rm of\ parity}\ i}}
                                        w_j\delta_{x_j}.
```

Pass to a subsequence on which its mass tends to $`X_i/s!`$. Write $`a_i=x_{j_i}`$. We first justify the limits needed to identify the fluctuations of these measures.

For each parity the nonnegative integral

```math
\int (a_i-x)g^2\,d\xi_i
```

is $`O(n^{-1/2})`$. To see this, use first the common $`a_n\ge a_i`$. The polynomial $`(x-a_n)g^2`$ has strictly positive nonconstant K coefficients and constant term $`O(n^{-1/2})`$. Its prescribed contribution, divided by $`n^s`$, is $`O(n^{-1/2})`$ by the spike and $`A=O(U)`$. Hence the **sum** of the two nonnegative integrals with $`a_n`$ is $`O(n^{-1/2})`$. This proves the assertion and bounds the tails of moments through degree $`2s-1`$ outside a sufficiently large fixed interval by $`O(n^{-1/2})`$. All weak limits are supported on the s roots of $`H_s`$. For $`1\le d\le2s-1`$ the limiting pairs of Hermite moments are in $`{\cal K}`$, since the prescribed contributions tend to zero at this scale. Taking the even member of the sum with the strictly positive coefficients $`f_d`$ gives zero, by support. Thus every such pair is zero. The limiting measures are the Gaussian quadrature scaled to their respective masses. In particular

```math
\int g^2\,d\xi_i\to X_i.
```

To keep track of the escaping moments, push
$`\sqrt n\,(a_i-x)g(x)^2\,d\xi_i(x)`$ forward by $`x\mapsto -x/\sqrt n`$. Along a further subsequence these finite positive measures converge weakly on $`[-1,1]`$ to measures supported on $`[0,1]`$. Denote their moments of orders 0, 1, 2 by $`L_i,Z_i,P_i`$, respectively. Then

```math
\begin{split}
 \sqrt n\sum_{d=1}^{2s-1} f_d\int K_d\,d\xi_i&\to t_iX_i-L_i,\\
                       \int K_{2s}\,d\xi_i&\to Z_i-X_i,\\
              n^{-1/2}\int K_{2s+1}\,d\xi_i&\to -P_i .                \tag{20}
 \end{split}
```

For the first line use $`f=(x-a_i)g^2+(a_i-a)g^2`$ and the coefficientwise $`O(1/n)`$ errors. For the second, $`x(x-a_i)g^2`$ integrates to the first pushed moment; on subtracting $`H_{2s}`$ the remaining polynomial has degree at most $`2s-1`$ and limiting Gaussian mean $`s!`$. Absolute moments of degree $`2s`$ are now bounded by the first pushed moment and the lower ones. For the last line use $`-x^2(x-a_i)g^2/\sqrt n`$, whose integral is the second pushed moment, and the lower-degree bounds. The $`O(1/n)`$ errors in the two highest degrees are harmless since $`|x|\le\sqrt n`$.

The spike at index zero contributes one in the even coordinate in each line at the displayed scale, meaning that the corresponding sums of the original weights are divided by $`U,n^s,V`$, respectively. The remaining prescribed binomial masses contribute $`\alpha C/2`$ on both parities in the first line and nothing in the limit in the other two. The mass pair at distances zero and n gives $`X_e\ge X_o`$. The cone and (20) give the other flip conditions in (8); in the last line $`{\bf e}-P\in{\cal K}`$ just says $`P_e+P_o\le1`$. The remaining inequalities in (8) follow by support and Cauchy–Schwarz. This proves the upper bound.

The feasible region in (8) is compact. In fact, with $`X_*=X_e+X_o`$,

```math
(X_*-1)_+\le Z_e+Z_o\le\sqrt{L_e+L_o},
 \qquad L_e+L_o\le1+\alpha C+\max(t_e,t_o)X_* .
```

This bounds all variables. Strict feasible points with every coordinate positive exist: take very small $`X_e=2X_o>0`$, then still smaller $`L_i>0,\ Z_i=L_i/2,\ P_i=L_i/3`$. This uses the strict gap one created by the even spike in each cone inequality. By convexity we may approach the optimum by such strict points.

## 7. Building witnesses without extra bits

Fix any one of those strictly feasible points. Start with

```math
(1-1/b)\delta_0+A\,{\rm Bin}(n,1/2)|_{[0,k]} .
```

For each parity i put $`y_i=Z_i/L_i\in(0,1)`$ and add a single atom of mass $`L_i/y_i^{2s-1}`$ at the nearest index of that parity to $`x_j=-y_i\sqrt n`$. This is a fixed mass, not of order $`n^s`$. Its three limits in (20), using the same normalization, are

```math
-L_i,\qquad Z_i,\qquad -Z_i^2/L_i.
```

Decreasing $`P_i`$ to $`Z_i^2/L_i`$ does not hurt the last constraint.

It remains to place $`X_i n^s/s!`$ units at s bounded nodes for each parity. Denote by $`C_{i,d}`$ the $`K_d`$ sum already present, in parity i, divided by U for $`1\le d\le2s-1`$. These are bounded and

```math
\sum f_d C_{i,d}\ \longrightarrow\
                 {\bf1}_{i=e}+\alpha C/2-L_i=:b_i .
```

Choose a fixed pair D strictly inside $`{\cal K}`$ with $`D_i<b_i+t_i X_i`$ on both coordinates. This is possible by strict feasibility. Choose positive numbers $`c_d`$ with $`\sum f_d c_d=1`$. In the local quadrature (19) prescribe moments

```math
m_{i,d}=\frac{s!}{X_i\sqrt n}(D_i c_d-C_{i,d}).
```

The rightmost node in parity i then moves by

```math
\frac{D_i-b_i+o(1)}{X_i\sqrt n}
                           < \frac{t_i-c}{\sqrt n}
```

for some fixed $`c>0`$. It is thus strictly below the last permitted lattice point $`a_i`$, even though possibly less than one lattice step below it. Split each node between adjacent points **of the chosen parity** to preserve its mean. Both points are allowed. Each bounded moment per unit mass changes by $`O(1/n)`$, including the passage to the K basis. Consequently the first $`2s-1`$ paired sums after division by U are $`D c_d+o(1)`$, strictly in $`{\cal K}`$.

The pair at $`2s`$ after division by $`n^s`$ tends to $`{\bf e}-X+Z`$, strictly inside the cone. For all $`2s+1\le d\le n/2`$, the two remote atoms together have unscaled absolute cost at most
$`\sum_i Z_i^2/L_i+o(1)<1`$ by (12) and its consequence. The bounded bulk has unscaled cost $`O(n^{-1/2})`$ by (11); for each prescribed parity use Cauchy–Schwarz with the full binomial law, giving $`O(A/\sqrt{\binom n{2s+1}})=o(1)`$. The even spike covers these costs. At $`d=0,n`$ we still need the **mass pair** to lie in $`{\cal K}`$. This holds because we took $`X_e>X_o`$. As the added indices stay a positive fraction away from both ends, all individual caps hold. Letting the strict points approach the optimum proves Theorem 3.

The strict point argument also yields positive lower bounds on compact parameter windows by subsequence extraction, so the uniform comparison after (8) follows from (6)–(7). In particular there is no additional vanishing scale between these two regimes.

## 8. An explicit lattice law and a parity obstruction

When $`\alpha=0`$, the optimization in (7) simplifies. Write

```math
t_*=\max\{t_e,(t_e+t_o)/2\}.
```

Then the limit in (7) is exactly

```math
{\cal L}(t_*)=
 \begin{cases}
    -1/t_* & t_*\le-1,\\
    2/(1-t_*) & -1\le t_*\le0,\\
    2+t_* & t_*\ge0 .
 \end{cases}                                                        \tag{21}
```

Indeed put $`X_*=X_e+X_o`$ and $`z=(X_*-1)_+`$. By the mass condition, $`L_e+L_o\le 1+t_*X_*`$. The latter must be at least $`\max(z,z^2)`$ by (8). Solving gives (21) as an upper bound.

For equality let $`X_*={\cal L}(t_*)`$, $`L_*=1+t_*X_*=\max(z,z^2)`$. If $`t_e>t_o`$, put the entire masses $`X_*,L_*,z`$ on the even coordinate for $`X,L,Z`$, respectively. Otherwise $`t_e=t_*-1,\ t_o=t_*+1`$. Put $`X_e=X_o=X_*/2`$ and $`Z_e=(X_*/2-1)_+,\ Z_o=z-Z_e`$. Split $`L_*`$ proportionally to Z, using zero if $`z=0`$. This gives $`L_e\le1+t_e X_e`$, with equality for $`X_*\ge1`$: for $`1\le X_*\le2`$ both sides are zero, and for $`X_*\ge2`$ both are $`(X_*/2-1)(X_*-1)`$. Thus the first cone constraint holds, and the second follows by substitution. In both cases take $`P_i=Z_i^2/L_i`$ with $`0/0=0`$, giving all the conditions.

At $`s=1,\ k=n/2,\ A=o(\sqrt n)`$, the offsets are $`-4,-2`$, so

```math
R\sim n/3 .
```

For comparison, if one keeps only $`0\le d\le n/2`$ in the second line of (1), the answer here is $`\sim n/2`$. The upper bound follows from the first flip since $`x_j\le-2/\sqrt n`$ on the free side. For the lower bound, use the spike and the truncated binomial as in §7, and put mass $`(1-\epsilon)n/2`$ at $`j=k+1`$. The first two unscaled losses from the atom are at most $`1-\epsilon`$ and $`1/2+o(1)`$, and (11) gives $`o(1)`$ for all the remaining retained flips. The prescribed binomial costs $`o(1)`$ there and at the first two flips by orthogonality. It is therefore essential to keep a test near the far end when computing the constant.

For $`s=1,\ k=n/2-1,\ A=o(\sqrt n)`$, the offsets are $`0,-2`$; here $`R\sim 2n`$, and this order and constant can also be met by a genuine dictionary. Take as a code all affine functions on the m-bit keys; it has $`2n`$ words and minimum nonzero weight $`n/2`$. Its orthogonal complement has $`N/(2n)`$ words and its uniform law is independent on every $`n/2-1`$ keys by character orthogonality. Independently sample b columns from that one dictionary. Computing it costs at most $`N/(2n)+O(2^{n/2}+mn)`$ gates by the two-half construction of §1. Together with (2),

```math
{\cal S}(m,b,n/2-1)\sim N/(2n)
                       \qquad (A=o(\sqrt n)).                        \tag{22}
```

This last inference uses an actual law. In contrast the $`n/3`$ above only gives a lower bound $`(3-o(1))N/n`$ on the circuit size in its stated range, not a matching construction.