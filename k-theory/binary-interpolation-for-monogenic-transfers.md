# Binary interpolation for monogenic transfers

> **导读**　第一层只用单生成的有限平坦推前，已知厚度至少约为 $1.5p^{2/3}$。这里给出上界 $(3(8/3)^{1/3}+o(1))p^{2/3}(\log p)^{1/3}$，把原先的对数指数从 $2/3$ 降到 $1/3$。同一个改进适用于第二层的单生成情形。这不是任意秩、任意推前的最优厚度。
>
> 以前每个辅助变量都须备很多选项，才能把一整张单项式表插值出来。实际只要「取」和「不取」。另添一个短变量，先读出一小段连续的除幂；沿二元立方体的边比较，就能把各点的低阶 Taylor 多项式拼成同一个多项式。最后只用一个带重数的多项式零点界。本文为研究稿，未经同行评议。

## 1. The statement

Let $k$ be a finite field of characteristic $p$, put $N=p^r,\ m=p^{r-1}$, and consider the layer $m<D\le N$. At thickness $D$ use finite commutative $k$-algebras $A$ with $(\operatorname{rad}A)^D=0$. The test objects are the abelian groups $G[\operatorname{rad}A]$ of smooth commutative formal Lie groups. Keep all pullbacks. The resulting additive natural maps are the maps commuting with $W(k),V$ on $M/V^r M$, for the module $M$ of typical curves. As in [*Cubic transfers*](cubic-transfers-recover-frobenius.md), we call a finite free map **sufficient** if retaining its transfer in addition leaves precisely the maps commuting also with $F$, for all pairs of such formal groups. For formal Jacobians these transfers are ordinary finite flat direct images on the kernels of reduction in $K_0$.

**Theorem.** For $r=1,2$ and $p\to\infty$, there is a sufficient monogenic transfer $A\to B$ between local rings of residue field $k$, at thickness

```math
D\ \le\ \left(3(8/3)^{1/3}+o(1)\right)
                         N^{2/3}(\log N)^{1/3}.               \tag{1}
```

Its rank is $\left((1/3)^{1/3}+o(1)\right)N^{2/3}(\log N)^{1/3}$.

This improves the logarithm in [*A common denominator*](a-common-denominator-for-transfer-tests.md), denoted [C]. The restriction on the type of transfer matters: at the first layer the lower bound for monogenic special fibres is $(3/2-o(1))p^{2/3}$ by [*Rank and thickness*](rank-and-thickness-cannot-both-be-small.md), while general transfers achieve order $\sqrt p$ by [*Square-root thickness*](square-root-thickness-for-one-finite-flat-transfer.md). We do not close the remaining logarithmic gap.

## 2. Parameters and a fixed algebra

Choose integers $2\le u\le p,\ c\ge2,\ L\ge1,\ H\ge m$, and $0\le b<c/2$ integral. Use the middle belt of the Boolean cube

```math
\mathcal B=\{a\in\{0,1\}^c:b\le |a|\le c-b\},
       \qquad \beta=2^{-c}|\mathcal B|>1/2 ,
```

where $|a|$ counts ones. Set

```math
\begin{split}
 K&=\lfloor H/m\rfloor<p,\qquad H_0=m(K+1)-1,\qquad
 d=(u-1)(c-b+1),\\
 L'&=L+H_0+(c-b)(u-1),\\
 D&=d+\left\lfloor\frac{N+(u-1)(L'-1)}u\right\rfloor,\qquad
 T=m\left\lceil\frac{4\beta p}{2\beta-1}\right\rceil+c(m-1).
 \end{split}                                                     \tag{2}
```

Here $K<p$ and $\beta>1/2$ are hypotheses. Assume $D\le N$; note $H,H_0<N$ and $D>m$. With

```math
b_i=[t^i](1+t+\cdots+t^H)^c,\qquad b_i=0\ (i<0),
```

the finite numerical hypothesis for our construction is

```math
\sum_{s\ge L} b_{T-s}<b_T .              \tag{3}
```

Use the rank-$d$ construction of [C, §2]. In the polynomial algebra on $e_u,\ldots,e_d$, of weights equal to their indices, set the missing $e_1,\ldots,e_{u-1}$ to zero. Put

```math
E(z)=1+\sum_{i=1}^d(-1)^i e_i z^i,\qquad H_s(E)=[z^s]E(z)^{-1}.
```

Kill all weights above $N$ and impose the relations

```math
e_\lambda H_s(E)=0\quad(s+\ell(\lambda)>D-d),    \tag{4}
```

where $e_\lambda$ ranges over monomials with $\ell(\lambda)$ factors. The resulting algebra is $A$; put $B=A[x]/x^dE(1/x)$. The coefficient of $x^{d-1}$ on products gives a perfect pairing, and takes $x^{d-1+s}$ to $H_s(E)$. Thus the radical at each end is killed by its $D$-th power.

Let $S_j(E)$ be the $j$-th Witt coordinate of the sum of Teichmüller lifts of the formal roots of $x^d E(1/x)$. The sufficiency criterion in [*One finite flat transfer*](finite-flat-transfer-and-nonliftable-rings.md) asks for $S_1(E)^m\ne0$ and $S_j(E)^m=0$ for $j\ge2$; the latter follow by weight. Assume for a contradiction that the first coordinate to be tested vanishes. Then in the **full** polynomial ring

```math
S_1(E)^m\in (e_1,\ldots,e_{u-1})
               +\operatorname{span}_k\{e_\lambda H_s(E)\},      \tag{5}
```

using only rows of (4) with $|\lambda|+s=N$ and all parts at least $u$. This follows by absorbing extra monomial factors into $e_\lambda$. Each such row has

```math
(u-1)s+N\ge u(s+\ell(\lambda))
     \ge u(D-d+1)>N+(u-1)(L'-1),
```

so $s\ge L'$.

## 3. Obtaining a band of divided powers

In the graded algebra

```math
R=k[y_1,\ldots,y_c]/(y_i^{H+1})_i
```

with ordinary degrees, use

```math
P(t)=\sum_{j=0}^{u-1}(-t)^j/j!,\qquad
 E_*(z)=\prod_{i=1}^c P(y_i z),\qquad
 J=(H_s(E_*):s\ge L).
```

The degree-$T$ part of $R/J$ is nonzero by (3), since each of these generators has degree $s$. Adjoin one temporary variable $y_0$, truncated by $y_0^{H_0+1}=0$, and let $a$ run through $\mathcal B$. In (5) substitute the coefficients of

```math
E_a(z)=P(y_0 z)\prod_{i:a_i=1}P(y_i z),\qquad
             U=y_0+\sum_i a_i y_i .
```

Pad with zero coefficients to degree $d$. The low $e_i$ become $U^i/i!$ for $i<u$. Modulo $J$, the inverse of $E_a$ is the product of the inverse of $E_*$, the omitted factors and $P(y_0 z)^{-1}$. The three factors have degrees at most $L-1,\ d-(u-1),\ H_0$, respectively.

Their sum is $L'-1$, so all the rows used in (5) vanish modulo $J$. Also $U^N=0$, by the separate truncations. Multiplying (5) by $U^{N-1}$ therefore gives

```math
U^{N-1} S_1(E_a)^m=0
            \quad\text{in }(R/J)[y_0]/y_0^{H_0+1}.              \tag{6}
```

Before passage to $J$, in the individually truncated ring we have

```math
U^{N-1} S_1(E_a)^m=
 -\frac{(2p-1)!}{p}\ U^{m-1}
  \sum_{\substack{|\alpha|=2p-1\\0\le\alpha_i<p}}
        \frac{y_0^{m\alpha_0}\prod_{i=1}^c(a_i y_i^m)^{\alpha_i}}
             {\prod_{i=0}^c\alpha_i!}.                         \tag{7}
```

The scalar is a unit. To check the division, after a finite extension split the formal roots of $E_a$, each a scalar times one variable, and lift the scalars to Witt vectors. Keep the individual truncations, which give a flat lift, and write $\widetilde U$ for the sum of the lifted roots. As their $N$-th powers vanish, $S_1(E_a)^m$ is the reduction of $-\widetilde U^N/p$: replacing $\widetilde U^m$ by the sum of the individual $m$-th powers changes a $p$-th power only modulo $p^2$, and we use $S_1(\alpha_i^m)=S_1(\alpha_i)^m$ in characteristic $p$. After multiplying, expand $-\widetilde U^{m-1}(\widetilde U^m)^{2p-1}/p$. In the parentheses one can again substitute the sum of the $m$-th powers: the first possible error before division is a multiple of $p$ times the $(2p-2)$-nd power of that sum, hence zero modulo $p^2$. Grouping terms by variable gives (7), as in [C, §4].

For $j\ge0$ denote by

```math
\Gamma_j(a)=\sum_{\substack{|\alpha|=j\\
                            0\le\alpha_i\le K}}
                  \prod_{i=1}^c\frac{(a_i y_i^m)^{\alpha_i}}{\alpha_i!}
```

the divided powers **without** the temporary variable. For $0\le l\le K$, extract the coefficient of $y_0^{ml+m-1}$ in (6)–(7). The factor $U^{m-1}$ must contribute $y_0^{m-1}$, so the result is

```math
\Gamma_j(a)\in J\qquad
              (2p-1-K\le j\le2p-1,\quad a\in\mathcal B).          \tag{8}
```

It is the width of this band, not interpolation in a large number of scalars, that matters.

## 4. Patching Taylor polynomials along edges

Let $\lambda$ be a nonzero linear functional on $(R/J)_T$. Choose a remainder vector $0\le \rho_i<m$ such that $\lambda$ is nonzero on some monomial $y^{m\alpha+\rho}$ of degree $T$. Form

```math
F(X)=\sum_\alpha
    \lambda(y^{m\alpha+\rho})\frac{X^\alpha}{\prod_i\alpha_i!},
 \qquad
 t=\frac{T-|\rho|}{m}
      \ge\left\lceil\frac{4\beta p}{2\beta-1}\right\rceil .
```

Sum over $|\alpha|=t,\ 0\le\alpha_i\le K$, omitting terms killed by the truncations. Thus $F\ne0$ is homogeneous of degree $t$, of degree at most $K$ in each variable. In the expansion $F(a+Z)$, the coefficient of $Z^\nu$ for $|\nu|=t-j,\ 0\le\nu_i\le K$ is

```math
\lambda(y^{m\nu+\rho}\Gamma_j(a))/\prod_i\nu_i!.
```

Consequently the Taylor terms in total degrees $M,\ldots,M+K$ vanish at every point of the belt, with $M=t-2p+1$. All of these are polynomial coefficients, with no factorial of the total degree required.

At $a$ let $P_a(X)$ be the Taylor polynomial of $F$ through degree $M-1$, centered at $a$. If $a,a'$ are neighbors in the belt, then

```math
P_a=P_{a'}.                       \tag{9}
```

Indeed the terms of $F-P_a$ at $a$ start at degree $M+K+1$; translating a single coordinate lowers the total degree by at most $K$, so none enters the Taylor polynomial through degree $M-1$ at $a'$. The belt is connected by such edges: descend to its bottom layer and perform swaps there through the next layer. Hence there is one common polynomial $P$ of degree $<M$.

The nonzero polynomial $F-P$ has degree $t$ and multiplicity at least $M$ on the belt. On the full Boolean cube the sum of the multiplicities of a nonzero polynomial of degree $t$ is at most $t2^{c-1}$. Here is the short induction: write the polynomial in the last variable with degree $l$ and leading coefficient $C$. At a point of the first $c-1$ coordinates let $e$ be the multiplicity of $C$. Taking a nonzero order-$e$ Taylor coefficient in those variables gives a univariate polynomial of degree $l$. The two multiplicities above this point sum to at most $2e+l$, and $\deg C\le t-l$. The univariate case starts the induction. We obtain

```math
\beta(t-2p+1)\le t/2,
```

contrary to the choice of $t$. This proves sufficiency under (2)–(3).

## 5. The asymptotic choice

Write $X=\log N,\ \theta=(8/3)^{1/3}$, and take

```math
\begin{split}
   c&\sim\theta^2 N^{1/3}X^{2/3},\qquad
   u\sim\theta^{-1} N^{1/3}X^{-1/3},\qquad
   b=\lfloor c/2-c^{2/3}\rfloor,\\
   W&=T/c,\qquad H=\lceil W\sqrt X\rceil,\qquad
   L=\lceil(1+X^{-1/4}) W\log W\rceil .
 \end{split}                                                    \tag{10}
```

The fraction $\beta$ tends to one by the variance bound $c/4$ for the number of ones. In both layers $u\le p$ eventually, $cm=o(N)$, hence $W\sim4N/c$, $m=o(W)$, and $m\le H<N$.

For clarity we check (3) also with the individual cutoffs, rather than counting in an untruncated ring. For $0\le n<T$ let $P_n$ be the probability that the first coordinate equals $H$ in a uniformly chosen bounded composition of $n$ into $c$ parts between $0$ and $H$. For large $N$ these compositions exist. Since $T\le(c-1)H/2$, the probabilities of the separate first-coordinate values decrease weakly as that coordinate increases. Indeed the counting sequence for the remaining $c-1$ coordinates is symmetric unimodal about its midpoint; this follows by induction, since convolution with the indicator of $[0,H]$ has successive differences given by subtracting two entries $H+1$ apart. By the mean $n/c\le W$,

```math
P_n\le4W/H^2 .
```

Count the ways to increment a part, weighting the increment by the new value. This gives

```math
(n+1)b_{n+1}=(n+c-(H+1)cP_n)b_n .
```

It follows uniformly that $b_{n+1}/b_n\ge 1+(1-O(X^{-1/2}))/W$ for $n<T$. With $\delta=1-O(X^{-1/2})$ chosen for this lower bound,

```math
\frac{\sum_{s\ge L} b_{T-s}}{b_T}
   \le\frac{W+\delta}{\delta}(1+\delta/W)^{-L}
     =o(1),
```

as required.

Finally the three terms $2(c-b)(u-1),\ N/u,\ L$ are each asymptotic to $\theta N^{2/3}X^{1/3}$; $H_0$, rounding, and the remaining terms are smaller order. Thus $D\le N$ eventually and we obtain (1), with rank asymptotic to half of the first term. All choices of subsets were made only in the proof of nonvanishing, not in the transfer diagram.
