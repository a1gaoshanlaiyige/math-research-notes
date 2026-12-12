# A logarithmic saving for moving nilpotence bounds

> **导读**　设一张矩阵模根基以后所有约当块等长。固定矩阵的幂零指数，再固定系数环的幂零指数，这两个预算相加，第一次看见 Witt 迹要花 $4\sqrt p+O(1)$。若允许两者互相折抵，只要求“矩阵幂数加根基幂数”的上限，则可以恰好省去 $\tfrac12\log_2p+O(1)$。一边来自反复二分，每一层只付一次；另一边来自有理函数在两个点的极点和一个点的零点之间的竞争。
>
> 本文也给出允许多种块长的判据。一个多项式旁边再放若干根基因子以后，它的有效次数上界会变小。要分辨这些变化，记住颜色、外面的因子数和一个一阶导数就够了。这里求解的是矩阵问题，不假定任意这样的矩阵都是某个有限自由代数上的乘法矩阵。本文为未经同行评议的研究稿。

## 1. Interchanging the two budgets

Work over a field $k$ of odd prime characteristic $p$. Allow any commutative local Artin $k$-algebra $A$ of residue field $k$, with maximal ideal $\mathfrak n$, and any square matrix $X$ over it. Write

```math
S(X)=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p}
```

for the integral polynomial evaluated after division. Ask for $S(X)\ne0$. As in [U: *One Jordan length and two unequal nilpotence bounds*](one-jordan-length-and-two-unequal-nilpotence-bounds.md), insist for now that all Jordan blocks of $X\bmod\mathfrak n$ have **one common length** $h$, which we are free to choose. Their number is unrestricted.

For separate bounds $X^H=0,\ \mathfrak n^{l+1}=0$, the minimum of $H+l$ is $4\sqrt p+O(1)$: use [U, Theorem A] and minimize in $h,H-h$. The cases $H=h$ or $H\ge p$ do not improve the asymptotic: in the former case the lifts of starting vectors and their iterates already give a pure shift. Instead let $d_{\rm eq}(p)$ be the minimum $d$ permitting

```math
\mathfrak n^u X^v=0
                   \quad\text{whenever }u+v\ge d,\qquad u,v\ge0 . \tag{1}
```

The convention is entrywise annihilation. This is, in particular, a condition obeyed by the multiplication matrix of any radical element in a local finite free extension of thickness $d$. Compare [*Two consecutive candidate thicknesses*](two-consecutive-candidate-thicknesses.md), §2. We do **not** require a multiplication matrix.

**Theorem A.** Uniformly in the ground field,

```math
\boxed{\displaystyle d_{\rm eq}(p)=
          4\sqrt p-\tfrac12\log_2 p+O(1).}                         \tag{2}
```

For all sufficiently large primes the error lies between $-6$ and $3$. In the upper bound take

```math
h=\lceil\sqrt p\rceil,\quad l=2\lfloor p/h\rfloor+2,\quad
                d=2h+l-1-\lfloor\log_2 h\rfloor .                 \tag{3}
```

It is enough to use $l$ blocks of length $h$ over an algebra defined over the prime field.

We give first an exact criterion with many lengths. Besides its use in the proof of (2), it permits an arbitrary sequence of bounds, not just the line $u+v=d$.

## 2. The flag with outside factors

Fix $1\le l<p$, a nonempty finite set $C$ of positive integers with maximum $h$, and

```math
H_0\ge H_1\ge\cdots\ge H_{l-1}>h .
```

We ask for a matrix as above with nonzero $S$, all residual lengths in $C$, and

```math
\mathfrak n^{l+1}=0,\qquad
                  \mathfrak n^u X^{H_u}=0\quad(0\le u<l).          \tag{4}
```

For (1), if $l=d-h<p$, take $H_u=d-u$. Indeed $X^{h-1}$ has a unit entry, forcing $\mathfrak n^{l+1}=0$, and $\mathfrak n^l X^h=0$ follows from the special fibre. For this equivalence take $h$ to be the actual largest length.

Use the path algebra from [J: *A first-jet test for colored Witt traces*](a-first-jet-test-for-colored-witt-traces.md), §1. It has vertex set $C$, one arrow $Q_{ij}$ from $i$ to $j$ for each ordered pair, and all paths of length greater than $l$ killed. Write $J$ for its arrow ideal, and use matrix notation for composable products, read from left to right:

```math
R=Q+\cdots+Q^l.
```

All subspaces below are direct sums by endpoints. Define $F_b^u\subset J$, for $b\ge0,\ 0\le u<l$, in **decreasing** order of $u$. It is the span of:

* $J^{l+1-u}$;
* $Q_{ij}$ if $i\le b$, and $R_{ij}$ if $H_u-j\le b$;
* the products

```math
(J^r\cap F_a^{u+s})(J^s\cap F_e^{u+r}),
   \qquad r,s\ge1,\quad u+r+s\le l,\quad a+e\le b.               \tag{5}
```

Set $F_b^l=J$ and $F_{-1}^u=0$. These spaces increase in each index: raising $u$ in (5) either invokes the induction or puts the product in the first bullet. Also $F_0^u=J^{l+1-u}$, by the same induction. The untruncated definition becomes exhaustive in $b$, by factoring ordinary paths. For the algorithm one need only compute the finite list of breakpoints.

**Theorem B.** A matrix for (4) exists if and only if there are linear functionals $\tau,\phi:J\to k$, supported on closed paths, with $\tau$ cyclic and

```math
\begin{split}
      \tau(F_{p-1}^0)&=0,\qquad
           \sum_{i=1}^l\tau(\operatorname{tr} Q^i)/i=1,\\
      \phi(xy)-\phi(yx)&=a\,\tau(xy)\\
      &\quad(x\in J^r\cap F_a^s,\ y\in J^s\cap F_e^r,\
                  r,s\ge1,\ r+s\le l,\ a+e\le p).
 \end{split}                                                    \tag{6}
```

One may work over the prime field and use $l$ blocks per color. For fixed $|C|,l$, decision is polynomial in the binary input length.

Indeed every new breakpoint is either zero, a displayed generator cost or a sum of two previously computed breakpoints. One can store just the values where the subspace jumps. In (6) use the smallest available costs in an adapted basis of each intersection flag: if one cost is raised within the inequality, the old total is below $p$ and $\tau(xy)=0$ by (5). The numbers of subspaces and arithmetic operations are bounded in terms of $|C|,l$, and all resulting integers have polynomial bit length. This last assertion is about the **decision**, with primality promised.

### Necessity

In the companion coordinates of [J, (4)], $Q(z)$ has zero constant term, all coefficients radical, and row degrees bounded by the row lengths. Write $R(z)=(1-Q(z))^{-1}-1$. The inverse condition in these coordinates is now

```math
\mathfrak n^u[z^t]R_{ij}(z)=0
                 \quad(t>H_u-j,\ 0\le u<l).                    \tag{7}
```

Indeed its columns record last coordinates after $j-1+t$ steps from the starting vectors. The converse follows as well: after multiplying by an element of $\mathfrak n^u$, all subsequent last coordinates of the $H_u$-th image vanish; the shift rows then recover every coordinate as zero. See also [*A colored circle for arbitrary Jordan lengths*](a-colored-circle-for-arbitrary-jordan-lengths.md), §2.

If $x\in F_b^u$, its evaluation $x(z)$ has coefficients above $b$ killed by $\mathfrak n^u$. For (5) a coefficient above $a+e$ uses a degree above one bound, while its partner already supplies at least the extra $s$ or $r$ radical factors. Now take coefficient $p$ of the trace followed by a scalar functional sending $S(X)$ to one, and call this operation $\mathcal L$. Set $\tau(x)=\mathcal L(x(z))$. By [J, §2],

```math
\mathcal L(z x'(z)y(z))=\phi(xy)-\phi(yx)
```

for a linear $\phi$: on a path of length $m$ weight the Euler derivative of letter $i$ by $(m-i)/m$ and sum. Only the two top degrees can contribute for the pair in (6), giving that equation. The logarithm formula in [J, (4)] gives the normalization.

## 3. Why the interpolation still works

For sufficiency we construct cyclic, multilinear homogeneous polynomials $f_m$ of total degree $p$ in $m$ scalar variables, evaluated on $m$ arguments in $J$, and zero off closed composable tuples. As in [J, §3], putting adjacent variables equal, including the cyclic pair, must merge the corresponding arguments by multiplication in order. Set $f_1(x;z)=z^p\tau(x)$. For $f_2(x,y)$ also prescribe at $(1,1)$ the first partial

```math
D(x,y)=\phi(xy)-\phi(yx).
```

The new condition is that **if the other arguments have total order at least $u$** in the $J$-adic filtration, the degree on a slot in $F_b^u$ is at most $b$. Require zero at total order greater than $l$.

Here one cannot simply pick a single basis adapted to all the flags. We give the two changes of basis explicitly. Put

```math
\mathcal J^L=\sum_{\sum n_i\ge L}J^{n_1}\otimes\cdots\otimes J^{n_m},
                         \qquad n_i\ge1 .
```

Use the same notation with a hat to omit a specified slot. For a monomial of exponent vector $\mathbf t$ the forbidden coefficient space in the input is

```math
W(\mathbf t)=\sum_{i,u}
        (F_{t_i-1}^u)_i\otimes\mathcal J_{\widehat i}^{u},
                    \quad 0\le u\le l .                        \tag{8}
```

On $\operatorname{gr}^L$ the initial subspace of (8) in multidegree $\mathbf n$, $\sum n_i=L\le l$, is the sum, in the respective slots, of

```math
\operatorname{im}\left(J^{n_i}\cap F_{t_i-1}^{L-n_i}
                               \to J^{n_i}/J^{n_i+1}\right),  \tag{9}
```

tensored with unrestricted graded pieces in the other positions. To prove this fix $\mathbf t$ and use on slot $i$ a simultaneous basis of the two flags $J^n$ and $F_{t_i-1}^{u}$ as **$u$ varies**. Every summand in (8) becomes coordinate, as does $\mathcal J^L$; take the largest eligible $u=L-n_i$. This proves (9), including the absence of cancellation across multidegrees.

For each $m=2,\ldots,l$, proceed in descending total orders $L=l,\ldots,m$, starting with zero on $\mathcal J^{l+1}$. Suppose the polynomials are prescribed on $\mathcal J^{L+1}$. At each $\mathbf t$ of total degree $p$, extend the coefficient arbitrarily to $\mathcal J^L$ killing $W(\mathbf t)\cap\mathcal J^L$. This is ordinary linear extension since the previous coefficient kills the intersection on the smaller domain. The corrections available are precisely functionals annihilating (9) on the new graded layer.

Now fix $\mathbf n$ and in slot $i$ choose a basis of $J^{n_i}/J^{n_i+1}$ adapted to the images in (9) **as the cost varies**, with outside index $L-n_i$ fixed. Lift a basis element in the intersection at its least cost $b_i$. Each $b_i$ is positive, by the formula for $F_0^u$. Both the initial extension on the tuple of lifts and the corrections allowed by (9) have separate degree bounds $b_i$; in these bounds every correction is available. The prescribed polynomial on a merging face has the same other bounds and bound $b_i+b_{i+1}$ in the merged variable, by (5).

For two slots, (6) realizes the value and derivative: both are zero below total capacity $p$, equality permits the unique monomial of the specified bidegree, and above it there are two consecutive exponents. For at least three slots use the face extension of [J, §3]. To recall the argument, on each successive face divide the remaining discrepancy by the product of the previous face differences restricted there. These factors are distinct for $m\ge4$; in the triangle the last discrepancy has a double zero since

```math
D(xy,z)+D(yz,x)+D(zx,y)=0 .
```

After division, each endpoint being merged has lost at most one unit of capacity; split the merged powers within the remaining allowances and multiply back by the differences. This provides a polynomial on the lifts. Subtract the initial extension there to obtain the available correction, without changing any higher-order value. Average over cyclic rotations at each layer; this preserves all requirements since $m<p$. This finishes the induction.

Realize the coefficient functional on generic arrows of degrees $0,\ldots,i$ out of color $i$ as in [J, §4]. In the commuting quotient kill ordinary degrees $>l$, weights $>p$, and **every** entry of (7) times any monomial of ordinary degree $u$. To check the ideal, give all the arrows internal to an inverse entry the same variable. The merge identities combine them to the single input $R_{ij}$, and the other arrows supply the $u$ required outside factors. Thus (8) gives the vanishing. The distinct-label argument is unchanged: keep only simple directed cycles and divide by $\prod_{i\in C}(l)_{n_i}$ with $n_i$ the number of labels used in color $i$, using falling factorials. Fixing the outside path and summing over unused inside labels leaves precisely the common outside denominator. On a trace the entire denominator cancels. Hence the normalized logarithm coefficient survives. Finally normalize $1-Q(z)$ by right multiplying by its inverse at zero. This preserves row bounds, (7) by constant left multiplication of the inverse, and the positive-degree logarithm coefficient. The companion construction therefore gives (4), proving Theorem B.

## 4. The cost of a balanced product

We now prove the lower bound in Theorem A. The single-color path algebra has variable $q$, with $R=q/(1-q)$; here $q$ is a formal symbol, not the field size. Its matrix substitutions $Q(z),R(z)$ commute. Assume $d\le4\sqrt p$, since otherwise the claim is automatic. Take $p$ sufficiently large that $d<p$. Write $L$ for the largest index with

```math
[z^p]\operatorname{tr} Q(z)^L\ne0 .
```

There is such an index by the logarithm formula, and $1\le L\le d-h$. Put

```math
k_0=d-h-L+1 .
```

For every $a+b=L$, the coefficient of the trace on $Q^aR^b$ is the same nonzero value: terms of higher order are powers of $Q$ with larger exponent. In particular

```math
Lh\ge p,\qquad Lk_0\ge p .                 \tag{10}
```

For the second inequality each of the $L$ inverse factors has $L-1$ outside factors in (7).

We give an upper bound for the effective degree of $P_{a,b}=Q^aR^b$ in this calculation. At a node with $a+b$ factors and $u$ outside radical factors, measure the unused allowance by $L-u-a-b$. For a product of two nodes the siblings count as outside factors of each other; thus the allowance stays the same in either child. The identity

```math
P_{a,b}=P_{a-1,b}-P_{a,b-1}               \tag{11}
```

when $a,b>0$ **increases** the allowance by one in either child. The effective degree of a leaf $Q$ is bounded by $h$; for $R$ it is at most $k_0$ plus the current allowance. Here effective degree at outside index $u$ means a degree bound modulo $\operatorname{ann}(\mathfrak n^u)$. Bounds add at products by the argument for (5) and take their maximum at (11). Pure powers can be split into leaves without (11).

Let $b_0=1+\lceil\log_2 L\rceil$. For a positive integer $m$ set $K=k_0+m b_0$. We claim that at the root

```math
\deg P_{a,b}\le\max(ah,bK)
   \quad\text{if }\ \max(h/K,K/h)\le m
   \quad\text{or if }m=1,\ \max(h/K,K/h)\le2.                \tag{12}
```

In the first case take up to $m$ successive expansions (11), stopping on a pure power. At a remaining term $(a',b')$, split each exponent into its floor and ceiling halves, pairing the two floors and the two ceilings. For weights $h,K$, let the cost of a pair be the maximum in (12). When different coordinates dominate the two children, their cost sum is at most

```math
\frac{a'h+b'K+| (a'\bmod2)h-(b'\bmod2)K |}{2}
       \le\frac{ah+bK}{2}.
```

Indeed the decrease was at least $m\min(h,K)$. If the same coordinate dominates, the cost sum is immediately bounded by the parent cost. After at most $b_0-1$ rounds both coordinates are at most one, since each child coordinate is at most the ceiling half of the corresponding parent coordinate. Use (11) once more if $(1,1)$ is reached. An empty pair in a split denotes the identity and can be discarded. Each inverse leaf has paid at most $m b_0$ in allowance, proving the claim in this case.

Here are details for the sharper case $m=1$. Interchange coordinates if necessary so $h\ge K$, for the splitting argument only. Stop at $(1,1)$ with the final application of (11) as above. Otherwise splitting the parent directly into aligned halves works whenever both coordinates are odd and

```math
|ah-bK|\ge h-K ,
```

and when both are even. If both are odd and this inequality fails, then $b>a$, in particular $b\ge3$. Use (11). For $(a-1,b)$ the usual aligned halves work, since the cost removed is $h$. For $(a,b-1)$ use

```math
((a-1)/2,(b-3)/2),\qquad ((a+1)/2,(b+1)/2).
```

Both are dominated by their first coordinate: for the former,

```math
(a-1)h-(b-3)K> -2h+4K\ge0,
```

and the latter uses $ah-bK>-(h-K)$. If the parities differ, apply (11) once and use the aligned split on both terms. Removing $h$ suffices as before, and after removing $K$ both parities agree, so the error is at most $h-K\le K$.

In this sharper argument the ceiling-half bound on each coordinate is unchanged. There is at most one expansion per round, with the reserved last expansion for $(1,1)$. This proves (12).

If

```math
L\le\lfloor(p-1)/h\rfloor+\lfloor(p-1)/K\rfloor,
```

choose $a+b=L$ with both weighted coordinates below $p$, contradicting (12) and the nonzero coefficient. Consequently

```math
\begin{aligned}
 d&=h+k_0+L-1\\
  &\ge (h+p/h)+(K+p/K)-m b_0-2 .                              \tag{13}
 \end{aligned}
```

Here for large $p$ both $h,K$ are less than $p$ and $\lfloor(p-1)/h\rfloor\ge p/h-1$, and similarly for $K$.

First use $m=32$, which is available for all sufficiently large $p$ by (10) and $d\le4\sqrt p$: $h,k_0$ both lie between $\sqrt p/4$ and $4\sqrt p$. Since $b_0=O(\log p)$, (13) forces $h/\sqrt p$ and $k_0/\sqrt p$ to tend to one, using $x+1/x-2=(x-1)^2/x$. Now take $m=1$, redefining $K$ accordingly. The sharper case applies, and $b_0\le\tfrac12\log_2 p+4$. This proves the claimed lower bound.

## 5. The pole obstruction

Here we prove the reverse estimate. Work with parameters $l,h,k_0$ and

```math
d=h+k_0+l-1,\qquad H_u=d-u,\qquad
                 k_0=h-t,\quad 0\le t\le\lfloor\log_2 h\rfloor .
```

Assume $k_0>0,\ l<p$. With one color, identify $J$ with the ideal of $q$ modulo $q^{l+1}$. At outside index $u=l-N$ the first bullet defining $F$ lets us work modulo $q^{N+1}$. Denote the resulting subspace of $F_c^{l-N}$ by $V(N,c)$. It is spanned by $q$ at cost $h$, $q/(1-q)$ at cost $k_0+N-1$, and products from (5). More precisely the two factors of a product of budgets $c_1,c_2$, $c_1+c_2\le c$, have the form

```math
\begin{array}{lll}
 x\in V(N-s,c_1),&\operatorname{ord}_0 x\ge r,\\
 y\in V(N-r,c_2),&\operatorname{ord}_0 y\ge s,
 \end{array}
 \qquad r,s\ge1,\quad r+s\le N.                              \tag{14}
```

Their product is well defined modulo $q^{N+1}$. The order of one nonzero factor in (14) can be increased to its actual order, truncating its partner accordingly, by monotonicity in the outside index.

For $N\ge1$ and $c\ge0$ write $n=n(N,c)$ for the largest order at zero of a nonzero element of $V(N,c)$. Define $j=j(N,c)$ as the **least** integer such that all elements have representatives

```math
\frac{P(q)}{(1-q)^j},\qquad
               \deg P\le j+\lfloor c/h\rfloor,\quad P(0)=0 .  \tag{15}
```

Take $n=j=0$ for the zero space. These are bounds on pole orders at one and infinity. The minimum exists since truncated polynomials are allowed and, for example, $j=N$ suffices by clearing denominators and truncating the numerator. We have $n\le j+\lfloor c/h\rfloor$.

**Pole lemma.** For all these spaces

```math
jh-c\le 2^{\,t-1-N+n}(2j-n).                            \tag{16}
```

Proof. Use induction in $N$. Set $g(w)=2^{t-1-N+w}$, so $g(w)\le h/2$ for $w\le N$. When $2j-n\le0$ the stronger $jh-c\le h(2j-n)$ follows from (15) and the bound on $n$. Thus assume $2j-n>0$, in particular $j>0$.

By linearity at least one nonzero generator of the span requires pole bound $j$ at budget $c$; otherwise bound $j-1$ suffices for the whole space. It cannot be $q$. For $q/(1-q)$ we have $j=1$, so $n=1$. The assertion is $h-c\le 2^{t-N}$, true since $h-c\le t-N+1\le 2^{t-N}$.

Suppose the generator is a nonzero product. Use the actual two orders $r,s$ in (14); moving from smaller orders to these cannot erase the product. Let $n_i,j_i$ be the two pairs for the spaces in (14), in the indicated order. Then

```math
j\le j_1+j_2,\qquad n\ge w:=\max(n_1+s,n_2+r),
                  \qquad w\le n_1+n_2.                         \tag{17}
```

The first follows by multiplication of representatives (15), including the degree bound at infinity. For the middle inequality use an element of maximal order from the first space and the original second factor, and then the reverse choice. Each product is nonzero: $n_1\le N-s,\ n_2\le N-r$. We make **no** assertion that elements of both maximal orders can be multiplied without vanishing.

Apply the two induction bounds, increasing their factors to $g(w)$ since $w\ge n_1+s,n_2+r$. For a negative $2j_i-n_i$ this replacement is justified instead by the stronger elementary bound with factor $h$. Adding gives

```math
(j_1+j_2)h-c\le g(w)(2(j_1+j_2)-n_1-n_2)
                       \le g(w)(2(j_1+j_2)-w).
```

We can replace $j_1+j_2$ by $j$ because $h-2g(w)\ge0$. Finally put $a=n-w\ge0$. Since $2j-n$ is a positive integer,

```math
2j-w\le (a+1)(2j-n)\le 2^a(2j-n).
```

This proves (16).

### Applying the obstruction

Take (3), with $t=\lfloor\log_2h\rfloor$, and set $N=l,\ c=p,\ A=\lfloor p/h\rfloor$. We claim $j+A<l$. Otherwise $j\ge A+2$ since $l=2A+2$. Put $b=2j-l\ge2,\ a=l-n\ge0$. By (16),

```math
h b/2 < jh-p\le (h/2)2^{-a}(b+a)\le h b/2 ,
```

a contradiction.

The truncated series $\sum_{r=1}^l q^r/r$ is not in $V(l,p)$: after multiplication by $(1-q)^j$ its coefficient at $q^l$ is

```math
\sum_{i=0}^j\frac{(-1)^i\binom ji}{l-i}
                 =\frac{(-1)^j j!}{l(l-1)\cdots(l-j)}\ne0 .
```

This follows from partial fractions and $j<l<p$. It contradicts the numerator bound in (15) for any putative representative. Choose a functional killing $F_p^0$ and sending that series to one. It is cyclic since the one-variable algebra is commutative, and (5) gives (6) with $\phi=0$. Theorem B supplies the desired matrix. In (3) the hypotheses $l<p,\ k_0>0$ hold for all sufficiently large $p$; moreover

```math
d\le4\sqrt p+\frac{2(h-\sqrt p)^2}{h}
                          +1-\lfloor\log_2 h\rfloor .
```

This finishes Theorem A.

The logarithm in (2) comes from two matching operations. To force vanishing, the expansion (11) can be performed while halving the exponents, paying one extra unit per level. To preserve a trace, the pole estimate permits just a doubling of the deficit each time a higher order at zero is obtained by cancellation. Neither argument identifies a matrix satisfying (1) with a finite free algebra carrying that matrix as multiplication.
