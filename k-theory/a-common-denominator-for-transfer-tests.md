# A common denominator for transfer tests

> **导读**　只问一次有限平坦推前能否补出最后一位 Frobenius。本文把第一、第二层所需的幂零厚度从 $O(N^{3/4})$ 降到 $O((N\log N)^{2/3})$，第三层降到 $O(N^{2/3}\log N)$。代价是推前的秩变大。构造只用一张箭头：变化的是证明中用于测试这张箭头的辅助代入，不是输入数据。
>
> 关键是同一个盒子里挑出许多等大的子集。每种选法都有自己的生成函数，但所有分母都整除同一个多项式。若这张箭头看不见 Frobenius，一个由少数高次多项式生成的理想就会吞掉整个齐次分量；直接数维数可排除这一点。本文为未经同行评议的研究稿。

## 1. Statement

Fix a finite field $k$ of characteristic $p$. Put $N=p^r,\ m=p^{r-1}$, where $r\ge1$. At a cutoff $m<D\le N$ use finite commutative $k$-algebras $A$ with $I_A^D=0$, where $I_A=\operatorname{rad}(A)$. For a smooth commutative formal Lie group $G/k$, consider the abelian groups $H_G(A)=G[I_A]$ with all pullbacks. As in [*Cubic transfers*](cubic-transfers-recover-frobenius.md), if $M$ is the module of typical curves with $V\gamma(t)=\gamma(t^p)$ and $FV=VF=p$, write $M_r=M/V^r M$. Additive natural maps for the pullbacks are precisely the $W(k),V$-maps on $M_r$. A finite free map $A\to B$ with both rings in the category is called **sufficient** if adding its transfer $H_G(B)\to H_G(A)$ cuts these maps out exactly by the additional requirement of commuting with $F$, for every source and target. For formal Jacobians of smooth projective geometrically connected curves this is actual direct image on the kernels of reduction in $K_0$.

**Theorem.** For $r=1,2,3$ and $p$ sufficiently large there is a sufficient monogenic transfer of rank $O((N\log N)^{2/3})$. Both rings are local with residue field $k$. With natural logarithms and $p\to\infty$, its cutoff satisfies

```math
D\le
 \begin{cases}
   \big(3(4/(3\log 2))^{1/3}+o(1)\big)(N\log N)^{2/3},
                                    & r=1,2,\\[2pt]
   (2/3+o(1))\,N^{2/3}\log N, &r=3.
 \end{cases}                                                   \tag{1}
```

This improves the order of the **cutoff**, not of the rank, compared with [*A sublinear nilpotence bound*](sublinear-nilpotence-for-one-transfer.md), which has rank $O(\sqrt N)$. That paper also proves the obstruction $D\ge 2\sqrt N$ for visibility at any rank. The gap at the first layer remains open.

Here is a finite version, valid for any $r$. Choose integers

```math
\begin{gathered}
  2\le u\le p,\qquad c\ge2,\qquad 1\le h\le b,\qquad
                   \binom{b}{h}\ge N,\qquad L\ge1,\\
 d=(u-1)ch,\qquad d_*=(u-1)cb,\qquad
 T=2N-1+(c-1)(m-1),\\
 D=d_*+\left\lfloor\frac{N+(u-1)(L-1)}{u}\right\rfloor.
 \end{gathered}                                                 \tag{2}
```

Suppose that $D\le N$ and

```math
\binom{T-L+c}{c}-\binom{T-L-d_*+c}{c}
                      <\binom{T+c-1}{c-1},                     \tag{3}
```

using zero if the top is less than the bottom. Then the explicit **rank $d$** map of §2 is sufficient at $D$. In particular, $d_*$ is an auxiliary count, not the rank. The bound $m<D$ follows from $u\le p$. We will use $L+d_*-1\le N$, which follows from $D\le N$: if $L-1>N$ then the floor in (2) is at least $N$, impossible, and otherwise that floor is at least $L-1$.

## 2. The transfer, fixed before choosing any subsets

For formal variables $e_u,\ldots,e_d$ of weights $u,\ldots,d$, set $e_i=0$ for $1\le i<u$ and write

```math
E(z)=1+\sum_{i=u}^d(-1)^i e_i z^i,\qquad
                  H_s=[z^s]E(z)^{-1}.
```

In the polynomial algebra over $k$ kill weights greater than $N$, and impose

```math
e_\lambda H_s=0\qquad
                    \text{if }\ \ell(\lambda)+s>D-d .          \tag{4}
```

Here $e_\lambda$ runs over monomials, including $1$, its length $\ell(\lambda)$ counts factors and $|\lambda|$ denotes weight. Call the resulting ring $A$, and put $B=A[x]/(x^d E(1/x))$. This algebra is free of rank $d$; both rings are local with residue $k$. The coefficient of $x^{d-1}$ in the standard basis gives a perfect product pairing and takes $x^{d-1+s}$ to $H_s$. By pairing $e_\lambda x^v$, $\ell(\lambda)+v\ge D$, with every basis element, (4) shows $I_B^D=0$, hence $I_A^D=0$.

Recall the transfer criterion of [*One finite flat transfer*, §§2 and 4](finite-flat-transfer-and-nonliftable-rings.md). Let $S_j$ be the $j$-th Witt coordinate of the sum of the Teichmüller vectors of the formal roots $\alpha_i$ of the polynomial of $x$; in particular

```math
S_1=\frac{\sum_i\alpha_i^p-(\sum_i\alpha_i)^p}{p}.
```

This is an integral symmetric polynomial, divided before reduction. Since $S_j^m$ has weight $mp^j>N$ for $j\ge2$, it suffices that $S_1^m\ne0$ in $A$. The weight-$N$ part of the ideal (4) is spanned by exactly the rows in (4) with $|\lambda|+s=N$, absorbing extra factors into $e_\lambda$.

Suppose, towards a contradiction, that $S_1^m=0$ there. We get an identity expressing it as a linear combination of those rows, modulo $(e_1,\ldots,e_{u-1})$ in the full polynomial ring. For each row used,

```math
(u-1)s+N\ \ge\ u(s+\ell(\lambda))
                   \ \ge\ u(D-d+1),
         \qquad s\ge L+d_*-d.                                \tag{5}
```

Indeed $u(D-d_*+1)>N+(u-1)(L-1)$, by (2).

## 3. One ideal for every substitution

Work over an algebraic closure $K$ of $k$, only to test this identity. Choose $b$ scalars $\eta_j\in K$ linearly independent over the prime field. The set $\mathcal S$ of their $h$-term subset sums has size $\binom{b}{h}$. In $R=K[y_1,\ldots,y_c]$, with ordinary homogeneous degree, form the polynomial

```math
P(t)=\sum_{i=0}^{u-1}(-t)^i/i!,\qquad
 E_*(z)=\prod_{v=1}^c\prod_{j=1}^b P(\eta_j y_v z),\qquad
 H_{*,s}=[z^s]E_*(z)^{-1}.
```

Define the common homogeneous ideal

```math
J=(H_{*,s}:L\le s<L+d_*)\subset R.
```

The order-$d_*$ recurrence gives $H_{*,s}\in J$ for every $s\ge L$. Moreover $y_v^N\in J$ for each $v$. Indeed modulo $J$ we have the polynomial identity

```math
E_*(z)\left(\sum_{s=0}^{L-1}H_{*,s}z^s\right)=1 .
```

Reversing with degrees $d_*,L-1$, we see that the reverse of $E_*$ divides $t^{L+d_*-1}$. Each $v$ supplies a root equal to a nonzero scalar times $y_v$, since $K$ is algebraically closed. Now use $L+d_*-1\le N$.

For $\mathbf a\in\mathcal S^c$ choose, separately for each $v$, the $h$ factors with $\eta_j$ summing to $a_v$, taking their product over all $v$ to obtain $E_{\mathbf a}$. It has degree $d$ and divides $E_*$. Substitute its signed coefficients for $e_i$ in the identity of §2, including the formerly omitted low ones. The substituted $H_s$ in (5) lies in $J$, by

```math
\frac1{E_{\mathbf a}}=\frac{E_*/E_{\mathbf a}}{E_*},
                        \qquad \deg(E_*/E_{\mathbf a})=d_*-d .
```

Write $U=\sum_v a_v y_v$. Up to degree $u-1$, $E_{\mathbf a}$ is the truncated exponential of $-Uz$, so the low $e_i$ become $U^i/i!$. Multiplying the identity by $U^{N-1}$ kills their ideal modulo $J$, since $U^N=0$ there. Consequently

```math
U^{N-1} S_1(E_{\mathbf a})^m\in J
                   \qquad(\mathbf a\in\mathcal S^c).           \tag{6}
```

No map out of $A$ is asserted: (6) results from testing a homogeneous linear dependence.

## 4. Interpolation after dividing

We explain the division carefully. Work first in $R/(y_v^N)_v$, which maps onto $R/J$. Each formal root of the substituted polynomial is a scalar times one $y_v$; the sum of the roots is $U$. We have

```math
U^{N-1} S_1(E_{\mathbf a})^m
 = -U^{m-1}
   \sum_{\substack{|\alpha|=2p-1\\0\le\alpha_v<p}}
    \frac{(2p-1)!}{p\prod_v\alpha_v!}
                          \prod_v(a_v y_v)^{m\alpha_v}.        \tag{7}
```

The scalar in every summand is a unit modulo $p$.

To see (7), lift the individual root scalars arbitrarily to Witt vectors of $K$, and let $\widetilde U$ be their sum with variables, grouping it as $\sum_v\widetilde a_v y_v$. In the lifted ring still kill $y_v^N$; this ring is flat over $W(K)$. The polynomial

```math
\frac{\sum_i\widetilde\alpha_i^N-\widetilde U^N}{p}
```

reduces to $S_1(\alpha_i^m)=S_1(\alpha_i)^m$: before division we can replace $\widetilde U^N$ by $(\sum_i\widetilde\alpha_i^m)^p$ modulo $p^2$. The individual $N$-th powers vanish. After multiplying by $\widetilde U^{N-1}$, use

```math
\widetilde U^{2N-1}
   =\widetilde U^{m-1}(\widetilde U^m)^{2p-1}
   \equiv\widetilde U^{m-1}\left(\sum_v(\widetilde a_v y_v)^m\right)^{2p-1}
                                                       \pmod{p^2}.
```

In fact the first correction is divisible by $p$ times the $(2p-2)$-th power of the sum, whose $p$-th power is zero modulo $p$. This works also at $p=2$. Expanding gives (7); importantly, no division in $R/J$ was used.

All exponents of the parameters in (7) are $<N$, including the factor $U^{m-1}$. Thus (6) and ordinary interpolation on $\mathcal S^c$, of width at least $N$, give membership in $J$ separately for every coefficient in those parameters. In particular, for every coordinate vector $\mathbf e_v$,

```math
y^{m\alpha+(m-1)\mathbf e_v}\in J
             \quad (|\alpha|=2p-1,\ 0\le\alpha_i<p).          \tag{8}
```

Indeed the remainder modulo $m$ of every exponent in a surviving summand specifies the monomial taken from $U^{m-1}$. For these choices its coefficient is $1$. If $m=1$ there is simply no remainder to specify.

We claim (8) forces $J_T=R_T$. Let $|\beta|=T$; we may assume every $\beta_i<N$. Write $\beta_i=m t_i+s_i$, $0\le s_i<m$. Since

```math
T=m(2p-1)+c(m-1),
```

we have $\sum t_i\ge 2p-1$. In the equality case all $s_i=m-1$, so (8) gives a divisor of $y^\beta$. Otherwise reserve one of the positive $t_v$'s for the remainder $m-1$ in that slot and select $2p-1$ of the remaining units for $\alpha$. This again produces a divisor in (8).

On the other hand, $J_T$ has dimension at most

```math
\sum_{s=L}^{L+d_*-1}\dim_K R_{T-s}
       =\binom{T-L+c}{c}-\binom{T-L-d_*+c}{c},
```

strictly smaller than $\dim_K R_T$ by (3). This contradiction proves the finite version.

## 5. Optimizing the cutoff

Write $X=\log N$ and $W=1+T/c$. One convenient sufficient condition for (3) is

```math
L> W\log W .                       \tag{9}
```

Indeed if $L\le T$ the ratio obtained by retaining only the first term on the left of (3) is

```math
W\prod_{j=1}^c(1-L/(T+j))\le W\exp(-L/W).
```

If $L>T$ there is nothing to check.

Take $b$ the least positive even integer with $\binom b{b/2}\ge N$ and $h=b/2$. The largest binomial coefficient is at least $2^b/(b+1)$, so $b=(1+o(1))X/\log 2$. Choose

```math
\theta=(4/(3\log 2))^{1/3},\qquad
 u\sim\frac1\theta (N/X^2)^{1/3},\qquad
 c\sim\frac4{3\theta}(NX)^{1/3},\qquad L=\lfloor W\log W\rfloor+1 ,
```

rounding to integers. In each of the three layers $u\le p$ eventually. If $Y=(NX)^{2/3}$, we get

```math
d_*\sim\theta Y,\qquad N/u\sim\theta Y.
```

Also $W=m+(2N-m)/c$. For $r=1,2$ the second term dominates, $\log W\sim(2/3)X$, and $L\sim\theta Y$. For $r=3$ we have $W\sim m$ and $L\sim m\log m$, dominating $Y$. Formula (2) now gives (1), including $D\le N$ for sufficiently large $p$.

For an arithmetic example take $p=4\,294\,967\,291,\ r=2$. The primality can be checked by trial division through $65\,535$. Use

```math
\begin{array}{c|r}
  (u,c,b,h)&(170\,000,\ 10\,000\,000,\ 68,\ 34)\\
  L&111\,000\,000\,000\,000\\
  d&57\,799\,660\,000\,000\\
  D&335\,108\,926\,063\,292 .
 \end{array}
```

One integer check for (9), avoiding logarithm precision, is

```math
c\big(4096(T+c)+cL\big)^{4096}>(T+c)\big(4096(T+c)\big)^{4096},
```

using $(1+x/4096)^{4096}\le\exp(x)$. These are parameters for a **single** explicitly presented algebra map over the original field. Neither construction of the large extension for interpolation nor enumeration of subsets is required to specify that map.
