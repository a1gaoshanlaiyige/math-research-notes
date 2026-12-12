# A sublinear nilpotence bound for a single finite flat transfer

> **导读**　要从形式群的短截断中恢复最后一层 Frobenius，允许所有换底，再加一次有限平坦推前。若只问第一层，原来可用的幂零上界约为特征 $p$ 的一半。本文把它降到 $O(p^{3/4})$，而任何秩都至少需要 $2\sqrt p$。对第二、第三层也得到次线性上界。构造使用同一个截断指数多项式的若干次缩放，再把非消失性归结为一次受次数约束的插值。
>
> 这里的上、下界尚有差距。本文为未经同行评议的研究稿。

## 1. What is being recovered?

Fix a finite field $k$ of characteristic $p$, and set

```math
r\ge1,\qquad N=p^r,\qquad m=N/p.
```

For $m<D\le N$ take all finite commutative $k$-algebras with $I_A^D=0$, writing $I_A=\operatorname{rad}A$. Given a smooth commutative formal Lie group $G$, observe $H_G(A)=G[I_A]$ with all pullbacks and **one** transfer along a finite free algebra $A\to B$, both rings in the category.

For clarity we recall the input from [*Cubic transfers*, §§1–3](cubic-transfers-recover-frobenius.md) and [*One finite flat transfer*, §§1–4](finite-flat-transfer-and-nonliftable-rings.md), abbreviated [C] and [T]. With $M$ the module of $p$-typical curves, $V\gamma(T)=\gamma(T^p)$, $FV=VF=p$, put $M_r=M/V^r M$. The additive natural maps for pullbacks alone are exactly the $W(k),V$-maps of $M_r$'s. We call the transfer **sufficient** if, for all $G,G'$, the maps respecting it are exactly the $W(k),V,F$-maps. It is **invisible** if it imposes no condition on any pullback map. For formal Jacobians these data use actual pullbacks and finite flat direct images on the kernels of reduction on $K_0$ of the curves [C, §2].

**Theorem A.** For $N\ge16$ there is a sufficient monogenic transfer of rank $O(\sqrt N)$ with

```math
D=O(N^{3/4}+m) .                   \tag{1}
```

The constants are absolute. For each of $r=1,2,3$ as $p\to\infty$ one can take

```math
D\le \big(4(2/3)^{1/4}+o(1)\big)N^{3/4}.
                                                               \tag{2}
```

For $r\ge5$ one can take rank $2p(p-1)$ and

```math
D=(2-1/p)m+O(p^3).                     \tag{3}
```

In particular (3) trades the additive error in [T, Theorem A] against lower rank and an explicit starting layer. It does **not** give $o(N)$ for fixed $p$ and growing $r$.

**Theorem B.** Every transfer of arbitrary rank with $D<2\sqrt N$ is invisible. More precisely, for a local split component of special-fibre Loewy length $h$, a necessary condition for visibility is

```math
N\le
  \begin{cases}
       h(D-h)       &\text{if the special fibre is monogenic},\\
       (h-1)(D-h)   &\text{otherwise}.
  \end{cases}                                                 \tag{4}
```

For a product, some component must pass this test. In particular, when $r=1$, even allowing arbitrary rank leaves a gap between the lower bound $2\sqrt p$ and (2). When $r$ is large, the small-gap obstruction above $m$ in [T, Theorem B] is more relevant.

By [T, Theorem B], for $r\le3$ and $p$ sufficiently large the two rings in (2) each fail to admit any embedding into a product of finite algebras flatly liftable to $\mathbf Z/p^2$. This is a consequence, not an assumption.

## 2. The weight test and an arbitrary-rank bound

For $x\in I_B$, write $X$ for its multiplication matrix over a local factor of $A$, and $e_i$ for the elementary symmetric functions of the formal characteristic roots $x_i$. Let $S_j$ be the $j$-th Witt coordinate of $\sum_i[x_i]$, an integral symmetric polynomial of weight $p^j$ when $\operatorname{wt}(e_i)=i$. In particular

```math
S_1=\big(\sum_i x_i^p-(\sum_i x_i)^p\big)/p.
```

The division is before reduction. By [T, §2], if $S_j^m=0$ for all $j\ge1$ and all $x$, the transfer is invisible. If for one $x$ we have

```math
S_1^m\ne0,\qquad S_j^m=0\ (j\ge2),        \tag{5}
```

it is sufficient.

Here is a proof of (4). Finite separable scalar extension preserves radical powers and detects zero. It also makes it possible to split the residue fields, and the transfer from a product is the sum of the component transfers. Thus we may work with local $A,B$, $\mathfrak n=I_A$, and special fibre $B_0=B/\mathfrak n B$ local with the same residue field as $A$. Write $\mathfrak b=\operatorname{rad}B_0$ and let $h$ be least with $\mathfrak b^h=0$. A lifted nonzero product of $h-1$ radical elements of $B_0$ belongs to some $A$-basis of $B$, so

```math
\mathfrak n^{D-h+1}=0 .
```

The empty product covers $h=1$. Lift a basis adapted to the powers of $\mathfrak b$, taking 1 as the first vector and lifting each vector of level $w$ into $I_B^w$ by lifting sums of products. Denote the levels by $w_i\in[0,h-1]$. If $X_{ij}$ is a unit, then $w_i\ge w_j+1$. Thus an entry in $\mathfrak n^v$ of exact order $v$ always satisfies

```math
h v+w_i-w_j\ge1                       \tag{6}
```

(zero entries need not be considered).

If $B_0$ is not monogenic, then even $I_B^h\subset\mathfrak n I_B$. Indeed $\dim\mathfrak b/\mathfrak b^2\ge2$; for $b_1,\ldots,b_h\in I_B$ choose $y\in I_B$ whose tangent class is outside the span of that of $b_1$. In

```math
\mathfrak nB/\mathfrak n^2 B
     =(\mathfrak n/\mathfrak n^2)\otimes_{A/\mathfrak n} B_0
```

compare $(b_1\cdots b_h)y=b_1(b_2\cdots b_h y)$ and project the special radical to its tangent space. The left side is the constant component of $b_1\cdots b_h$ times the tangent class of $y$; the right side is in the span of the class of $b_1$ with coefficients in $\mathfrak n/\mathfrak n^2$. The constant component is therefore zero, proving the inclusion. Consequently in (6) we can replace $h$ by $h-1$: the only problematic entry would have $v=1$, $w_j=h-1$, $w_i=0$, which the inclusion excludes.

Write $h_*$ for the resulting coefficient of $v$. In a principal minor all level differences cancel. Hence $e_i\in\mathfrak n^{\lceil i/h_*\rceil}$, and $S_j^m\in\mathfrak n^{\lceil p^jm/h_*\rceil}$. This proves (4) and Theorem B.

## 3. A linear test for the upper bound

Choose integers

```math
2\le u\le p,\qquad n=u-1,\quad c\ge3,\quad
          d=nc,\qquad d\le D\le N .
```

Use polynomial variables $e_u,\ldots,e_d$, putting earlier $e_i=0$, and write

```math
\sum_{s\ge0}H_s z^s=(1+\sum_{i=u}^d(-1)^i e_i z^i)^{-1}.
```

As in [T, §4], kill weights $>N$ and impose $e_\lambda H_s=0$ whenever $s+\ell(\lambda)>D-d$, where $e_\lambda$ is a monomial and $\ell$ counts its factors. This defines $A$. Adjoin a root $x$ of $t^d+\sum_i(-1)^ie_i t^{d-i}$ to obtain $B$. The coefficient of $x^{d-1}$ gives a perfect product pairing on the free algebra and sends $x^{s+d-1}$ to $H_s$. Pairing with every basis vector therefore shows $I_B^D=0$; $I_A^D=0$ follows. The two rings are local with residue $k$, and the higher digits in (5) vanish by weight.

To prove the first part of (5), we may temporarily work over an algebraic closure and substitute $d$ formal roots $x_i$ in an auxiliary algebra with $x_i^L=0$. Let $\Delta=\prod_{i<j}(x_j-x_i)$. It suffices to find a multiplier $\Phi$ with

```math
\Phi e_j=0\ (1\le j<u),\qquad
 \Phi\Delta S_1^m\ne0,\qquad
             uD\ge N+d-1+(u-1)L .                         \tag{7}
```

Indeed the weight-$N$ relations are spanned by $e_\lambda H_s$ with $s+|\lambda|=N$, $s+\ell(\lambda)>D-d$. Since $|\lambda|\ge u\ell(\lambda)$, the last inequality of (7) gives $s+d-1\ge L$. The alternant identity

```math
\Delta H_s=\sum_i\pm x_i^{s+d-1}\Delta_{\widehat i}
```

then annihilates these rows after multiplication by $\Phi$, which lets us set the low $e_j$ to zero. This is a linear test on weight $N$; the substituted roots need not realize a ring map out of $A$.

### Identical blocks of scaled roots

Choose nonzero distinct $\lambda_1,\ldots,\lambda_n$ by

```math
\prod_b(1-\lambda_b z)
                         =\sum_{j=0}^n\frac{(-z)^j}{j!}.
```

The two consecutive truncations have no common root; thus the derivative has no common root with the polynomial. The logarithmic derivative gives $\sum_b\lambda_b=1$, $\sum_b\lambda_b^j=0$ for $2\le j\le n$. Take

```math
x_{vb}=\lambda_b y_v,\qquad 0\le v<c,\qquad
    U=\sum_v y_v,\quad C(y)=\Delta((x_{vb})),\quad \Phi=U^{N-1}.
```

Use the auxiliary ring modulo all $y_v^L$, with $L\le N$. Then $U^N=0$, so $\Phi e_j=0$ for $1\le j<u$ by Newton's identities. Record the degrees

```math
B_*=\tbinom d2=\deg C,\qquad
 A_*=\tbinom n2+n^2(c-1)=\deg_{y_v} C .                      \tag{8}
```

Crucially $C$ is not divisible by $U$. Each linear factor is nonzero and involves at most two variables, whereas $U$ uses at least three.

### The divided power

In the indicated truncated ring,

```math
\Phi\Delta S_1^m
           =- C(y)\,U^{m-1}\,
                         \frac{(\sum_v y_v^m)^{2p-1}}{p}.    \tag{9}
```

The right hand division means reduce by $y_v^L=0$ first and then divide coefficients before reduction modulo $p$. To see this, use a flat lift of the auxiliary truncated polynomial ring to Witt vectors, lifting the $\lambda_b$ with sum 1. The integral polynomial

```math
\frac{\sum_i x_i^N-(\sum_i x_i)^N}{p}
```

reduces to $S_1(x_i^m)=S_1(x_i)^m$, because $U^m\equiv\sum_i x_i^m\bmod p$ and taking the $p$-th power improves this congruence to modulo $p^2$. Since $x_i^N=0$, multiplication by $\Phi$ gives $-U^{2N-1}/p$. Write $U^{2N-1}=U^{m-1}(U^m)^{2p-1}$, replace $U^m$ by $\sum_v y_v^m$, and note that the correction modulo $p^2$ vanishes: it has a factor $p(\sum_v y_v^m)^{2p-2}$, zero modulo $p^2$ as $2p-2\ge p$ and $y_v^{pm}=0$. This proves (9), also at 2.

## 4. A bounded-exponent coefficient lemma

Let $R(z_0,\ldots,z_{c-1})$ be a homogeneous polynomial of degree $b$ over a field of characteristic $p$, of individual degrees at most $Q$, and not divisible by $Z=\sum_i z_i$. Suppose

```math
4Q\le H<p,\qquad 2p-1+2b\le cH .
```

Then

```math
R(z)\frac{Z^{2p-1}}p\ne0
                    \pmod{(z_i^{H+1})_i}.                  \tag{10}
```

As in (9), the divided polynomial is taken in the indicated truncated ring.

Write $R=\sum_\alpha r_\alpha z^\alpha$, and define

```math
R^\flat(t)=\sum_\alpha r_\alpha\prod_i
                                (t_i)_{\underline{\alpha_i}},
       \qquad (t)_{\underline h}=t(t-1)\cdots(t-h+1).
```

For integers $0\le t_i\le H$ summing to $2p-1+b$, the coefficient at $z^t$ in (10) is

```math
\frac{(2p-1)!}{p\,\prod_i t_i!}\ R^\flat(t).
```

The scalar is a unit. Negative would-be exponents contribute zero precisely as the falling factorial prescribes.

To find such a $t$, put $w_0=w_c=0$ and use

```math
t_i=t_i^0+w_{i+1}-w_i,\qquad 0\le i<c .
```

The top homogeneous part of $R^\flat(t)$ in the $w$'s is $R((w_{i+1}-w_i)_i)$, nonzero since the differences parameterize $Z=0$. Choose a nonzero monomial $w^a$ there. We have $\sum a_i=b$ and $a_i\le2Q$ since each $w_i$ occurs in only two slots. Put $a_0=a_c=0$. Choose integers

```math
a_i\le t_i^0\le H-a_{i+1},\qquad
                        \sum_{i=0}^{c-1} t_i^0=2p-1+b .
```

Each interval is nonempty and the sums of its lower and upper endpoints are $b$ and $cH-b$, respectively. Thus the choice is possible. On the product of grids $w_i=0,\ldots,a_i$, all $t_i$ stay in the allowed intervals $0,\ldots,H$. The polynomial cannot vanish on this grid: take the $a_i$-th forward difference in every variable. By total degree this gives just the chosen coefficient times $\prod a_i!$, which is nonzero. This proves (10).

## 5. A finite recipe and the sublinear range

With the integers of §§3–4 take

```math
\begin{aligned}
 Q&=\lceil A_*/m\rceil,\qquad B'=\lceil B_*/m\rceil,\\
 H&=\max\!\left(4Q,\left\lceil\frac{2p-1+2B'}{c}\right\rceil\right),
       &L&=m(H+1),\\
 D&=\left\lceil\frac{N+d-1+nL}{n+1}\right\rceil .
 \end{aligned}                                                \tag{11}
```

Whenever $H<p,\ d\le D\le N$, this gives a sufficient rank-$d$ transfer. In particular $m<D$, since $n+1\le p$.

To prove this, decompose the **untruncated** polynomial uniquely by the exponents modulo $m$:

```math
C(y)U^{m-1}=\sum_{0\le a_i<m} y^a R_a(y_i^m).
```

At least one $R_a$ is not divisible by $Z=\sum z_i$; otherwise $U^m=\sum y_i^m$ would divide the left side, contradicting (8) and the nondivisibility there. This $R_a$ is homogeneous of degree $b\le B'$, with individual degrees at most $Q$. Apply (10). After $z_i=y_i^m$ and multiplication by $y^a$, the nonzero coefficient has each exponent at most $mH+m-1=L-1$. Other residue classes cannot interfere. Thus (9) is nonzero, proving (7) and the claim.

For example the following are direct substitutions into (11), not optimality claims:

```math
\begin{array}{r|r|r|r|r|r|r|r}
 p&r& N& n&c&d&H&D\\\hline
 1009&1&1009&2&13&26&206&483\\
 65537&1&65537&8&26&208&6698&13260\\
 101&2&10201&5&16&80&17&3229\\
 101&3&1030301&14&50&700&5&125859
 \end{array}
```

For $r\in\{1,2,3\}$ set

```math
\alpha=\sqrt{2/3},\qquad \beta=(4\alpha)^{-1/2},
       \qquad n\sim\beta N^{1/4},\qquad
                       c\sim(\alpha/\beta)N^{1/4},
```

for example by rounding. Then $d\sim\alpha\sqrt N$, $n+1\le p$ eventually, and $m=o(N^{3/4})$. Equations (8) and (11) give

```math
\begin{aligned}
     L&=\big(\beta\max(4\alpha,2/\alpha+\alpha)+o(1)\big)N^{3/4},\\
     D&=\big(1/\beta+4\alpha\beta+o(1)\big)N^{3/4}.
 \end{aligned}
```

In particular $L=o(N)$, so $H<p$; all other conditions hold for $p$ sufficiently large. This proves (2).

For $r=4$ use $n=p-1,\ c=2p$, giving $A_*<2p^3,\ B_*<2p^4$. Thus $H\le8$, $L\le9m$, and $D\le10m$, valid for sufficiently large $p$.

## 6. Keeping the rank down at high layers

For $r\ge5$ again take $n=p-1,\ c=2p$. The following refinement avoids the rounding loss from $L$ being a multiple of $m$. Put

```math
L=m+2A_*+1,\qquad
              D=\left\lceil\frac{N+d-1+(p-1)L}{p}\right\rceil .
                                                               \tag{12}
```

Here $2A_*<m$: for $p\ge5$ use $2A_*<4p^3\le p^4$; at $p=2,3$ the values of $A_*$ are 3 and 21. Hence $L\le2m\le N$. Also $d\le D\le N$, using $d\le m$ for $p\ge3$ and directly $D=(3m+10)/2$ at $p=2$.

Choose a nonzero coefficient at $y^\beta$ of $C(-\sum_{i>0} y_i,y_1,\ldots,y_{c-1})$. This is possible by §3; every $\beta_i\le2A_*<m$. Extract from (9) the term with exponents

```math
m-1,\quad m+\beta_1,\ldots,m+\beta_{c-1}.
```

In $(\sum y_i^m)^{2p-1}/p$ no exponent $2m$ is allowed, and the first slot cannot occur. Hence the exponents must be $0,m,\ldots,m$, with coefficient $(2p-1)!/p$, a unit. In $CU^{m-1}$ the remaining coefficient is precisely the one chosen above: for a term of degree $j$ in $y_0$ in $C$, use $\binom{m-1}{j}=(-1)^j\bmod p$. This proves (9) is nonzero and gives (3) by (12).

These constructions prove (1) except for a finite list of prime powers. For the remaining $N\ge16$ the sufficient rank-three transfer of [C, Theorem A] exists at some $D\le N$, so the absolute constants in (1) may be enlarged to include the finite exceptions. This concludes Theorem A.
